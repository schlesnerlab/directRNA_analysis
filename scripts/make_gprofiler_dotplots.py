#!/usr/bin/env python3
"""
Dot plots of the 20 most significant g:Profiler terms per KO (thesis Section 2.4.4; Figure 18 for
FMR1 KO with 3'-bias covariate, Figures S7-S9 without covariate).

Gene sets and enrichment tables come from make_de_gene_sets_and_gprofiler.py (FDR < 0.05).
Marker position: -log10(P) of the term; marker area: number of DE genes annotated to the term
(scaled per panel, see the legend); marker colour: mean log2FC of these genes. The gene-level term
membership is obtained by querying g:Profiler again with the same gene list (no_evidences=False);
the two results are joined on the term ID ('native'), and the P-values of the enrichment table are
plotted.

With 3'-bias covariate only FMR1 KO is plotted (FXR1 and FXR2 KO yield too few enriched terms).

Output ($ONT_OUTPUT_DIR/gprofiler_dotplots/):
  gprofiler_<ko>_dotplot{,_3bias}.png and the plotted data as gprofiler_<ko>_dotplot{,_3bias}_data.tsv

Usage:
  python scripts/make_gprofiler_dotplots.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from gprofiler import GProfiler
from matplotlib.colors import TwoSlopeNorm

from make_volcano_plots import load_dge

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

TOP_N = 20
OUTDIR = os.path.join(OUTPUT_DIR, "gprofiler_dotplots")
TABLES = os.path.join(OUTPUT_DIR, "gprofiler_tables")

# Marker area is proportional to the number of DE genes in the term, normalised per panel so that
# the largest term of a panel is drawn at SIZE_MAX; each panel has its own size legend, so equal
# disc sizes in different panels do not mean equal gene counts. SIZE_FLOOR only keeps very small
# counts visible.
SIZE_MAX = 1400.0
SIZE_FLOOR = 45.0

# (KO, suffix, dge_path); the g:Profiler table and the gene list are derived from KO and suffix
CONFIGS = [
    ("FMR1", "", f"{PROJECT_DIR}/results_ctl_FMR1/dge_results_complete.tsv"),
    ("FXR1", "", f"{PROJECT_DIR}/results_ctl_FXR1/dge_results_complete.tsv"),
    ("FXR2", "", f"{PROJECT_DIR}/results_ctl_FXR2/dge_results_complete.tsv"),
    ("FMR1", "_3bias", f"{PROJECT_DIR}/results_ctl_FMR1/de_3bias/dge_results_complete.tsv"),
]


def fetch_intersections(gene_list_path):
    genes = [l.strip() for l in open(gene_list_path) if l.strip()]
    gp = GProfiler(return_dataframe=True)
    return gp.profile(organism="hsapiens", query=genes, ordered=False, no_evidences=False)


def term_direction(genes, gene2logfc):
    lfcs = [gene2logfc[g] for g in genes if g in gene2logfc]
    n_up = sum(1 for x in lfcs if x > 0)
    n_down = sum(1 for x in lfcs if x < 0)
    mean_lfc = float(np.mean(lfcs)) if lfcs else np.nan
    return n_up, n_down, mean_lfc, len(lfcs)


def sort_terms(table):
    """Enriched terms sorted by P-value (the 20 smallest are plotted)."""
    return table.sort_values("p_value")


def size_for(n, n_max):
    """Marker area proportional to gene count, with the panel max at SIZE_MAX."""
    n = np.asarray(n, dtype=float)
    if n_max <= 0:
        return np.full(n.shape, SIZE_FLOOR)
    return np.maximum(SIZE_MAX * np.clip(n, 0, None) / n_max, SIZE_FLOOR)


def legend_ticks(n_min, n_max):
    """The smallest and largest disc actually drawn, plus a rounded midpoint.

    Anchoring on the observed range keeps every legend entry representative of
    a disc present in the panel.
    """
    n_min, n_max = int(n_min), int(n_max)
    if n_max <= 0:
        return []
    if n_min >= n_max:
        return [n_max]
    mid = (n_min + n_max) / 2
    mag = 10 ** int(np.floor(np.log10(mid)))
    mid = int(round(mid / mag) * mag)
    return sorted({n_min, n_max} | ({mid} if n_min < mid < n_max else set()))


def add_size_legend(ax, n_min, n_max, font_text, font_title):
    """Per-panel size legend, scaled like the panel's own markers."""
    ticks = legend_ticks(n_min, n_max)
    handles = [
        ax.scatter([], [], s=size_for(t, n_max), facecolor="0.65",
                   edgecolor="black", linewidth=0.5)
        for t in ticks
    ]
    # labelspacing is in font-size units; make it at least the diameter of the
    # largest legend marker so legend entries can never touch (unlike the
    # markers inside the axes, where overlap is acceptable).
    max_diameter_pt = 2 * np.sqrt(SIZE_MAX / np.pi)
    labelspacing = max_diameter_pt / font_text + 0.9
    ax.legend(
        handles,
        [f"{t:,}" for t in ticks],
        title="DE genes in term\n(FDR < 0.05)",
        loc="lower left",
        bbox_to_anchor=(1.02, 0.0),
        borderaxespad=0,
        frameon=False,
        fontsize=font_text,
        title_fontsize=font_title,
        labelspacing=labelspacing,
        handletextpad=2.6,
        borderpad=1.2,
        scatteryoffsets=[0.5],
    )


def make_dotplot(df, ko, suffix, out_path):
    df = df.sort_values("p_value", ascending=False).reset_index(drop=True)  # bottom = most sig.
    df["label"] = df["name"] + " [" + df["source"] + "]"
    df["neglog10p"] = -np.log10(df["p_value"])

    max_abs_lfc = np.nanmax(np.abs(df["mean_logfc"])) or 1.0
    norm = TwoSlopeNorm(vmin=-max_abs_lfc, vcenter=0, vmax=max_abs_lfc)

    FONT = {"axis_label": 18, "tick": 15, "legend_title": 16, "legend_text": 14}

    fig, ax = plt.subplots(figsize=(13, 0.62 * len(df) + 2.5))
    n_min = float(df["n_matched"].min())
    n_max = float(df["n_matched"].max())
    sc = ax.scatter(
        df["neglog10p"],
        df["label"],
        c=df["mean_logfc"],
        s=size_for(df["n_matched"], n_max),
        cmap="RdBu_r",
        norm=norm,
        edgecolor="black",
        linewidth=0.5,
        zorder=3,
    )

    ax.set_xlabel("-log10(p-value)", fontsize=FONT["axis_label"])
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.tick_params(axis="both", labelsize=FONT["tick"])
    ax.margins(x=0.16, y=0.035)  # keep the largest marker clear of the frame

    # Colour bar in the upper right margin, size legend in the lower right, so
    # the two never overlap.
    cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04, shrink=0.45, anchor=(0.0, 1.0))
    cbar.set_label("mean log2FC of DE genes in term\n(KO vs. control)", fontsize=FONT["axis_label"])
    cbar.ax.tick_params(labelsize=FONT["tick"])

    add_size_legend(ax, n_min, n_max, FONT["legend_text"], FONT["legend_title"])

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_path}")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for ko, suffix, dge_path in CONFIGS:
        table = pd.read_csv(os.path.join(TABLES, f"{ko}-gprofiler{suffix}.tsv"), sep="\t")
        eligible = sort_terms(table)
        print(f"[{ko}{suffix}] {len(table)} enriched terms, plotting top {min(TOP_N, len(eligible))}")
        top = eligible.head(TOP_N).copy()

        gene_list_path = os.path.join(TABLES, f"{ko}_genes_fdr_005{suffix}.txt")
        fresh = fetch_intersections(gene_list_path)

        merged = top.merge(fresh[["native", "intersections"]], on="native", how="left")
        n_missing = merged["intersections"].isna().sum()
        if n_missing:
            print(f"WARNING [{ko}{suffix}]: {n_missing}/{len(merged)} terms not found on re-query")

        dge = load_dge(dge_path)
        gene2logfc = dict(zip(dge["gene_name"], dge["logFC"]))

        stats = merged["intersections"].apply(
            lambda genes: term_direction(genes if isinstance(genes, list) else [], gene2logfc)
        )
        merged[["n_up", "n_down", "mean_logfc", "n_matched"]] = pd.DataFrame(
            stats.tolist(), index=merged.index
        )

        # n_matched is the number of DE genes of this KO annotated to the term (query-term
        # intersection); it is compared with intersection_size of the enrichment table.
        mismatch = (merged["n_matched"] != merged["intersection_size"]).sum()
        if mismatch:
            print(
                f"  note [{ko}{suffix}]: {mismatch}/{len(merged)} terms where the "
                f"intersection of the second query differs from intersection_size"
            )

        out_path = os.path.join(OUTDIR, f"gprofiler_{ko.lower()}_dotplot{suffix}.png")
        make_dotplot(merged, ko, suffix, out_path)

        cols = ["source", "native", "name", "p_value", "term_size",
                "intersection_size", "n_matched", "n_up", "n_down", "mean_logfc"]
        data_path = os.path.join(OUTDIR, f"gprofiler_{ko.lower()}_dotplot{suffix}_data.tsv")
        merged[cols].to_csv(data_path, sep="\t", index=False)
        print(f"Wrote {data_path}")


if __name__ == "__main__":
    main()
