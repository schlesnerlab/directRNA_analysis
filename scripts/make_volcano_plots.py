#!/usr/bin/env python3
"""
Volcano plots of the gene-level DGE results of FMR1, FXR1 and FXR2 KO versus control, without and
with 3'-bias covariate (thesis Section 2.4.4; Figure 17 with covariate, Figure S6 without).

Colours: FDR < 0.05 and log2FC > 1 (up) or < -1 (down). Gene symbols are drawn for the 25 genes
with the smallest FDR on each side among these, for genes with |log2FC| > 8 (without covariate)
or > 20 (with covariate), and for the KO gene, which is highlighted with an enlarged yellow marker.

Input : $ONT_PROJECT_DIR/results_ctl_<KO>/dge_results_complete.tsv and
        $ONT_PROJECT_DIR/results_ctl_<KO>/de_3bias/dge_results_complete.tsv (DE notebooks)
Output: $ONT_OUTPUT_DIR/volcano_plots/genes_<ko>_volcano{,_3bias}.png

Usage:
  python scripts/make_volcano_plots.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
from matplotlib import patheffects as pe

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

KOS = ["FMR1", "FXR1", "FXR2"]
OUTDIR = os.path.join(OUTPUT_DIR, "volcano_plots")

VARIANTS = {
    "": {
        "path_template": os.path.join(PROJECT_DIR, "results_ctl_{ko}/dge_results_complete.tsv"),
        "dotsize": 50,
        "label_fontsize": 16,
        "xlim": (-12.5, 12.5),
        "ylim": (0, 17.5),
        "extra_extremes": 8,
    },
    "_3bias": {
        "path_template": os.path.join(PROJECT_DIR, "results_ctl_{ko}/de_3bias/dge_results_complete.tsv"),
        "dotsize": 100,
        "label_fontsize": 18,
        "xlim": (-15, 15),
        "ylim": (0, 11),
        "extra_extremes": 20,
    },
}

TOP_N_SIDE = 25
HIGHLIGHT_SIZE_MULTIPLIER = 3
PVALUE_THRESHOLD = 0.05
LOG2FC_THRESHOLD = 1


def load_dge(path):
    dge = pd.read_csv(path, sep="\t")
    if "gene_name.1" in dge.columns:
        # some inputs carry a duplicated gene_name/gene_id/gene_name triple;
        # the second gene_name is the real one
        dge = dge.drop(columns=["gene_name"]).rename(columns={"gene_name.1": "gene_name"})
    return dge


def plot_volcano(dge, ko, dotsize, label_fontsize, xlim, ylim, extra_extremes, out_path):
    dge = dge.copy()
    dge["-log10(FDR)"] = -np.log10(dge["FDR"])

    dge["Significance"] = "Not Significant"
    dge.loc[
        (dge["FDR"] < PVALUE_THRESHOLD) & (dge["logFC"] > LOG2FC_THRESHOLD), "Significance"
    ] = "Upregulated"
    dge.loc[
        (dge["FDR"] < PVALUE_THRESHOLD) & (dge["logFC"] < -LOG2FC_THRESHOLD), "Significance"
    ] = "Downregulated"

    plt.figure(figsize=(20, 16))
    sns.set_theme(style="white")
    ax = sns.scatterplot(
        data=dge,
        x="logFC",
        y="-log10(FDR)",
        hue="Significance",
        palette={"Not Significant": "grey", "Upregulated": "red", "Downregulated": "blue"},
        alpha=0.7,
        s=dotsize,
    )

    leg = ax.get_legend()
    if leg is not None:
        leg.set_title("Significance")
        leg.get_title().set_fontsize(20)
        for txt in leg.get_texts():
            txt.set_fontsize(18)

    plt.axhline(y=-np.log10(PVALUE_THRESHOLD), color="black", linestyle="--")
    plt.axvline(x=LOG2FC_THRESHOLD, color="black", linestyle="--")
    plt.axvline(x=-LOG2FC_THRESHOLD, color="black", linestyle="--")

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)

    highlight = dge[dge["gene_name"] == ko]
    if not highlight.empty:
        plt.scatter(
            highlight["logFC"],
            highlight["-log10(FDR)"],
            color="yellow",
            edgecolor="black",
            s=dotsize * HIGHLIGHT_SIZE_MULTIPLIER,
            zorder=6,
        )

    sig = dge.query("FDR < @PVALUE_THRESHOLD and abs(logFC) > @LOG2FC_THRESHOLD").copy()
    up = sig[sig["logFC"] > 0].sort_values("FDR").head(TOP_N_SIDE)
    down = sig[sig["logFC"] < 0].sort_values("FDR").head(TOP_N_SIDE)
    ext_up = dge[dge["logFC"] > extra_extremes]
    ext_down = dge[dge["logFC"] < -extra_extremes]

    label_df = pd.concat([up, down, ext_up, ext_down], ignore_index=True).drop_duplicates(
        subset=["gene_name"]
    )
    if ko in set(dge["gene_name"]):
        label_df = pd.concat(
            [label_df, dge[dge["gene_name"] == ko]], ignore_index=True
        ).drop_duplicates("gene_name")

    texts = []
    for _, r in label_df.iterrows():
        t = ax.annotate(
            r["gene_name"],
            xy=(r["logFC"], r["-log10(FDR)"]),
            ha="center",
            va="center",
            fontsize=label_fontsize,
        )
        t.set_path_effects([pe.withStroke(linewidth=3, foreground="white")])
        t.set_zorder(10)
        texts.append(t)

    adjust_text(
        texts,
        ax=ax,
        expand_points=(1.2, 1.4),
        expand_text=(1.2, 1.5),
        force_points=0.3,
        force_text=0.5,
        lim=1000,
    )

    plt.xlabel("Log2 Fold Change (logFC)", fontsize=20)
    plt.ylabel("-Log10(FDR)", fontsize=20)
    ax.tick_params(axis="both", labelsize=18)

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Wrote {out_path}")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for suffix, cfg in VARIANTS.items():
        for ko in KOS:
            path = cfg["path_template"].format(ko=ko)
            dge = load_dge(path)
            out_path = os.path.join(OUTDIR, f"genes_{ko.lower()}_volcano{suffix}.png")
            plot_volcano(
                dge,
                ko,
                cfg["dotsize"],
                cfg["label_fontsize"],
                cfg["xlim"],
                cfg["ylim"],
                cfg["extra_extremes"],
                out_path,
            )


if __name__ == "__main__":
    main()
