#!/usr/bin/env python3
"""
Dot plot of the 20 most significant g:Profiler terms for the genes differentially expressed in all
three KOs (FDR < 0.05 in each KO-versus-control comparison, model without 3'-bias covariate;
thesis Section 2.4.4, Figure 19).

As in make_gprofiler_dotplots.py, term significance comes from the enrichment table written by
make_de_gene_sets_and_gprofiler.py, and the gene-level term membership from a second
g:Profiler query with the same gene list. Marker colour: mean log2FC of the term's genes, with each
gene's log2FC averaged over the three KOs first.

Output: $ONT_OUTPUT_DIR/gprofiler_dotplots/gprofiler_genes_across_conditions_dotplot.png
        and the plotted data (..._data.tsv)

Usage:
  python scripts/make_gprofiler_across_conditions_dotplot.py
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
from make_gprofiler_dotplots import (
    add_size_legend,
    sort_terms,
    size_for,
)

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

TOP_N = 20
KOS = ["FMR1", "FXR1", "FXR2"]
GPROFILER_DIR = os.path.join(OUTPUT_DIR, "gprofiler_tables")
GPROFILER_TSV = "genes_across_conditions-gprofiler.tsv"
OUT_PATH = os.path.join(OUTPUT_DIR, "gprofiler_dotplots/gprofiler_genes_across_conditions_dotplot.png")


def common_genes_and_mean_logfc():
    dges = {ko: load_dge(f"{PROJECT_DIR}/results_ctl_{ko}/dge_results_complete.tsv") for ko in KOS}
    sig_sets = {ko: set(df[df["FDR"] < 0.05]["gene_name"]) for ko, df in dges.items()}
    common = sig_sets["FMR1"] & sig_sets["FXR1"] & sig_sets["FXR2"]

    gene2logfc = {}
    for gene in common:
        vals = []
        for df in dges.values():
            hit = df.loc[df["gene_name"] == gene, "logFC"]
            if not hit.empty:
                vals.append(hit.iloc[0])
        gene2logfc[gene] = float(np.mean(vals))
    return common, gene2logfc


def term_direction(genes, gene2logfc):
    lfcs = [gene2logfc[g] for g in genes if g in gene2logfc]
    mean_lfc = float(np.mean(lfcs)) if lfcs else np.nan
    return mean_lfc, len(lfcs)


def make_dotplot(df, out_path):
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
    ax.margins(x=0.16, y=0.035)

    cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04, shrink=0.45, anchor=(0.0, 1.0))
    cbar.set_label("mean log2FC across KOs\nof DE genes in term", fontsize=FONT["axis_label"])
    cbar.ax.tick_params(labelsize=FONT["tick"])

    add_size_legend(ax, n_min, n_max, FONT["legend_text"], FONT["legend_title"])

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_path}")


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)

    common, gene2logfc = common_genes_and_mean_logfc()
    print(f"Genes differentially expressed across all three KOs (FDR<0.05): {len(common)}")

    table = pd.read_csv(os.path.join(GPROFILER_DIR, GPROFILER_TSV), sep="\t")
    eligible = sort_terms(table)
    print(f"{len(table)} enriched terms; plotting top {min(TOP_N, len(eligible))}")
    top = eligible.head(TOP_N).copy()

    gp = GProfiler(return_dataframe=True)
    fresh = gp.profile(organism="hsapiens", query=sorted(common), ordered=False, no_evidences=False)

    merged = top.merge(fresh[["native", "intersections"]], on="native", how="left")
    n_missing = merged["intersections"].isna().sum()
    if n_missing:
        print(f"WARNING: {n_missing}/{len(merged)} terms not found on re-query")

    stats = merged["intersections"].apply(
        lambda genes: term_direction(genes if isinstance(genes, list) else [], gene2logfc)
    )
    merged[["mean_logfc", "n_matched"]] = pd.DataFrame(stats.tolist(), index=merged.index)

    make_dotplot(merged, OUT_PATH)

    cols = ["source", "native", "name", "p_value", "term_size",
            "intersection_size", "n_matched", "mean_logfc"]
    data_path = OUT_PATH.replace(".png", "_data.tsv")
    merged[cols].to_csv(data_path, sep="\t", index=False)
    print(f"Wrote {data_path}")


if __name__ == "__main__":
    main()
