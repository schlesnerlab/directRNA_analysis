"""
Hierarchically clustered heat maps of the genes (CPM) or transcripts (TPM) significant in all
three KO-versus-control comparisons (thesis Section 2.4.4; Figures 21 and 23 with 3'-bias
covariate, Figures S10 and S11 without).

Values are log2(x + 1e-4) of the per-sample counts, standardised to a z-score per row. Rows and
samples are clustered (Euclidean distance, average linkage); a colour bar marks the genotype of
each sample. Transcripts are labelled "<transcript> (<gene>)".

Input: a table of build_gene_heatmap_data.py (genes) or truncate_heatmap_data_top_n.py
(transcripts), already limited to the top 50 rows.

Usage:
  python scripts/make_de_heatmaps_clustered.py --input <data_for_gene_heatmap_with_cpm.tsv> \
      --output $ONT_OUTPUT_DIR/heatmaps/heatmap_genes_hier_clustered.png --level gene
  python scripts/make_de_heatmaps_clustered.py --input <data_for_transcripts_heatmap_with_tpm_top50.tsv> \
      --output $ONT_OUTPUT_DIR/heatmaps/heatmap_transcripts_hier_clustered.png --level transcript
A .png and a .pdf are written next to --output.
"""

import argparse
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist

GENOTYPE_PREFIXES = {
    "ctl": "Control",
    "fmr1": "FMR1 KO",
    "fxr1": "FXR1 KO",
    "fxr2": "FXR2 KO",
}
GENOTYPE_COLORS = {
    "Control": "#4c72b0",
    "FMR1 KO": "#dd8452",
    "FXR1 KO": "#55a868",
    "FXR2 KO": "#c44e52",
}


def genotype_of(sample_col):
    for prefix, label in GENOTYPE_PREFIXES.items():
        if sample_col.startswith(prefix):
            return label
    raise ValueError(f"Could not infer genotype for column '{sample_col}'")


def genotype_safe(col):
    try:
        genotype_of(col)
        return True
    except ValueError:
        return False


def build_matrix(result_df, level):
    sample_cols = sorted(c for c in result_df.columns if genotype_safe(c))
    if level == "transcript" and "transcript_name" in result_df.columns:
        labels = result_df["transcript_name"].astype(str) + " (" + result_df["gene_name"].astype(str) + ")"
    else:
        labels = result_df["gene_name"].astype(str)
    data = result_df[sample_cols].copy()
    data.index = labels
    return data


def savefig_both(fig, output_path):
    base, _ext = os.path.splitext(output_path)
    for ext in (".png", ".pdf"):
        path = base + ext
        fig.savefig(path, dpi=300, bbox_inches="tight")
        print(f"Saved {path}")


def plot_heatmap(data_zscore, row_linked, col_linked, col_colors, level, output_path):
    n_rows = data_zscore.shape[0]
    fig_width = 8 if level == "gene" else 9.5
    fig_height = max(6, 0.15 * n_rows + 1.8)
    row_fontsize = 10 if n_rows <= 20 else (9 if n_rows <= 35 else 8)

    sns.set(font_scale=1)
    g = sns.clustermap(
        data_zscore,
        row_linkage=row_linked,
        col_linkage=col_linked,
        row_cluster=True,
        col_cluster=True,
        col_colors=col_colors,
        cmap="vlag",
        center=0,
        figsize=(fig_width, fig_height),
        cbar_pos=None,  # placed manually in the right margin, see below
    )

    g.ax_heatmap.set_yticks(np.arange(g.data2d.shape[0]) + 0.5)
    g.ax_heatmap.set_yticklabels(g.data2d.index, fontsize=row_fontsize)
    g.ax_heatmap.set_xlabel("Samples")
    ylabel = "Genes" if level == "gene" else "Transcripts"
    g.ax_heatmap.set_ylabel(ylabel)

    handles = [
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=color, markersize=10)
        for color in GENOTYPE_COLORS.values()
    ]
    # Place the legends just right of the longest rendered row label.
    g.figure.canvas.draw()
    renderer = g.figure.canvas.get_renderer()
    heat_bbox = g.ax_heatmap.get_window_extent(renderer)
    max_label_x1 = max(t.get_window_extent(renderer).x1 for t in g.ax_heatmap.get_yticklabels())
    legend_x = (max_label_x1 - heat_bbox.x0) / heat_bbox.width + 0.09
    heat_pos = g.ax_heatmap.get_position()
    fig_x = heat_pos.x0 + legend_x * heat_pos.width

    # Colour bar and genotype legend are stacked in the right margin, centred vertically.
    cbar_h, gap, legend_h = 0.16, 0.03, 0.22
    block_top = 0.5 + (cbar_h + gap + legend_h) / 2

    # Place the legend first, then centre the colour bar on the legend's horizontal midpoint.
    legend = g.figure.legend(
        handles, GENOTYPE_COLORS.keys(), title="Genotype",
        loc="upper left", bbox_to_anchor=(fig_x, block_top - cbar_h - gap),
        bbox_transform=g.figure.transFigure, frameon=False,
    )
    g.figure.canvas.draw()
    legend_bbox = legend.get_window_extent(g.figure.canvas.get_renderer())
    center_x = (legend_bbox.x0 + legend_bbox.x1) / 2 / g.figure.bbox.width

    cbar_w = 0.015
    cbar_ax = g.figure.add_axes([center_x - cbar_w / 2, block_top - cbar_h, cbar_w, cbar_h])
    unit = "CPM" if level == "gene" else "TPM"
    g.figure.colorbar(g.ax_heatmap.collections[0], cax=cbar_ax, label=f"row z-score of\nlog2({unit} + 1e-4)")

    savefig_both(g.figure, output_path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="data_for_*_heatmap_with_*.tsv")
    parser.add_argument("--output", required=True, help="output path (extension is ignored; .png and .pdf are both written)")
    parser.add_argument("--level", choices=["gene", "transcript"], default="gene")
    args = parser.parse_args()
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    result_df = pd.read_csv(args.input, sep="\t")
    heatmap_data = build_matrix(result_df, args.level)

    data_log = np.log2(heatmap_data + 0.0001)
    data_zscore = data_log.apply(lambda x: (x - x.mean()) / x.std(), axis=1)

    row_linked = linkage(pdist(data_zscore, metric="euclidean"), method="average")
    col_linked = linkage(pdist(data_zscore.T, metric="euclidean"), method="average")

    col_colors = pd.Series(
        [GENOTYPE_COLORS[genotype_of(c)] for c in data_zscore.columns],
        index=data_zscore.columns, name="Genotype",
    )

    plot_heatmap(data_zscore, row_linked, col_linked, col_colors, args.level, args.output)


if __name__ == "__main__":
    main()
