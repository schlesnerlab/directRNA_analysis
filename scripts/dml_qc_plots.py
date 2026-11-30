#!/usr/bin/env python3
"""
MA plots and raw P-value distributions of the differential modification (DML) tests, and the
number of tested and significant loci per modification and KO (thesis Section 2.4.6;
Figure 30, Figure S15, Table 19 "Tested"/"Sig." and Table 20, min. 10 reads).

Input (DSS DMLtest results with minimum coverage 10, Snakefile_modification), one row per locus and KO:
  m6A, 5mC, Inosine : $ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_10/aggregated_<mod>_dml_all.tsv
                      (both strands, KO column, annotated in dss_result_consolidation.ipynb)
  Pseudouridine     : the per-KO, per-strand files Pseudouridine_<ko>_<strand>.dml_all.tsv,
                      concatenated here

FDR: the raw P-values of both strands are pooled per modification and KO and adjusted once with
the BH procedure (statsmodels fdr_bh). The per-strand 'fdr' column of DSS is kept as
'fdr_per_strand' and not used.

mu1 = mean modification level in control, mu2 = in the KO; diff = mu1 - mu2, so diff < 0 means
hypermodification in the KO.

Output ($ONT_OUTPUT_DIR/dml_qc/):
  dml_loci_tested_summary.tsv        n_tested and n_significant (FDR < 0.05) per modification and KO
  dml_qc_<modification>.{pdf,png}    MA plot (top) and P-value histogram (bottom), one column per KO

Usage:
  python scripts/dml_qc_plots.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from statsmodels.stats.multitest import multipletests

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

MOD_DIR = os.path.join(PROJECT_DIR, "final_output/mod/dss_output_min_cov_10")
OUTDIR = os.path.join(OUTPUT_DIR, "dml_qc")

MODIFICATIONS = ["m6A", "5mC", "Inosine", "Pseudouridine"]
KOS = ["fmr1", "fxr1", "fxr2"]
KO_LABELS = {"fmr1": "FMR1 KO", "fxr1": "FXR1 KO", "fxr2": "FXR2 KO"}
COLS = ["mu1", "mu2", "diff", "pval", "fdr"]

# Okabe-Ito colour-blind-safe colours
COL_DENSITY_HUE = "#0072B2"  # blue -- MA-plot point-density ramp (surface -> hue)
COL_SIG = "#D55E00"          # vermillion -- FDR < 0.05 loci highlighted on the MA plot
COL_HIST = "#0072B2"
SURFACE = "#ffffff"
TEXT_MUTED = "#52514e"

GRIDSIZE = 90

# Single-hue light-to-dark ramp (Okabe-Ito blue extended towards near-black), so that the
# locus counts per hexagon, which span several orders of magnitude, remain distinguishable;
# the pale end keeps hexagons with a single locus visible on a white page.
DENSITY_CMAP = LinearSegmentedColormap.from_list(
    "density", ["#E8F1F8", "#9CC7E4", "#4A94C8", COL_DENSITY_HUE, "#08436B", "#04202F"])


def _combine_strand_fdr(d):
    """Rename DSS's per-strand 'fdr' to 'fdr_per_strand' and overwrite 'fdr'
    with a single BH adjustment over 'pval' pooled across both strands."""
    d = d.rename(columns={"fdr": "fdr_per_strand"})
    d["fdr"] = multipletests(d["pval"].values, method="fdr_bh")[1]
    return d


def load_modification(modification):
    """Return {ko: DataFrame[mu1, mu2, diff, pval, fdr, fdr_per_strand]} for
    one modification, one row per distinct (Chromosome, Start) locus. 'fdr'
    is BH-adjusted jointly across both strands (see module docstring);
    'fdr_per_strand' retains DSS::DMLtest's original within-strand value."""
    if modification == "Pseudouridine":
        out = {}
        for ko in KOS:
            parts = [
                pd.read_csv(f"{MOD_DIR}/Pseudouridine_{ko}_{strand}.dml_all.tsv",
                            sep="\t", usecols=COLS)
                for strand in ("plus", "minus")
            ]
            out[ko] = _combine_strand_fdr(pd.concat(parts, ignore_index=True))
        return out

    # The aggregated m6A/5mC/Inosine files were joined against a transcript annotation, so a
    # locus overlapping several isoforms appears once per isoform with identical statistics.
    # Duplicates are dropped on all loaded columns, i.e. only identical rows are removed.
    df = pd.read_csv(f"{MOD_DIR}/aggregated_{modification}_dml_all.tsv", sep="\t",
                      usecols=["KO", "Chromosome", "Start"] + COLS)
    df = df.drop_duplicates()
    return {ko: _combine_strand_fdr(df.loc[df["KO"] == ko, COLS].copy()) for ko in KOS}


def ma_plot(ax, d):
    a = (d["mu1"] + d["mu2"]) / 2
    m = d["diff"]
    # Raw counts here rather than bins="log": the log mapping is applied
    # afterwards as a LogNorm shared across all three KO panels, so one shade
    # means the same locus count in every panel and the colorbar carries real
    # counts instead of log10 units.
    hb = ax.hexbin(a, m, gridsize=GRIDSIZE, cmap=DENSITY_CMAP, mincnt=1,
                   extent=(0, 1, -1, 1), linewidths=0.0)
    sig = d[d["fdr"] < 0.05]
    if len(sig):
        a_sig = (sig["mu1"] + sig["mu2"]) / 2
        ax.scatter(a_sig, sig["diff"], s=14, facecolors="none",
                   edgecolors=COL_SIG, linewidths=1.0, zorder=3)
    ax.axhline(0, color=TEXT_MUTED, linewidth=0.6, zorder=1)
    ax.set_xlim(0, 1)
    ax.set_ylim(-1, 1)
    return hb


def p_hist(ax, d):
    ax.hist(d["pval"], bins=50, range=(0, 1), color=COL_HIST, edgecolor="none")


def make_figure(modification, data):
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.2))
    fig.patch.set_facecolor(SURFACE)
    hbs = []

    for col, ko in enumerate(KOS):
        d = data[ko]
        ax_ma, ax_p = axes[0, col], axes[1, col]
        for ax in (ax_ma, ax_p):
            ax.set_facecolor(SURFACE)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.spines["left"].set_color(TEXT_MUTED)
            ax.spines["bottom"].set_color(TEXT_MUTED)
            ax.tick_params(colors=TEXT_MUTED, labelsize=12)

        hbs.append(ma_plot(ax_ma, d))
        p_hist(ax_p, d)

        n_tested = len(d)
        n_sig = int((d["fdr"] < 0.05).sum())
        ax_ma.set_title(f"{KO_LABELS[ko]}\nn tested = {n_tested:,}  |  n FDR<0.05 = {n_sig}",
                        fontsize=13, color="#0b0b0b")

        if col == 0:
            ax_ma.set_ylabel("Mean control − mean KO modification level", fontsize=13, color=TEXT_MUTED)
            ax_p.set_ylabel("Locus count", fontsize=13, color=TEXT_MUTED)
        ax_ma.set_xlabel("A = mean modification level", fontsize=12.5, color=TEXT_MUTED)
        ax_p.set_xlabel("raw p-value", fontsize=12.5, color=TEXT_MUTED)

    fig.subplots_adjust(left=0.07, right=0.90, top=0.88, bottom=0.1, wspace=0.32, hspace=0.85)

    # One log colour scale shared by all three KO panels. Left to themselves the
    # three hexbins each autoscale to their own maximum, so an identical shade
    # would stand for a different locus count in each panel and the columns
    # could not be compared.
    vmax = max(hb.get_array().max() for hb in hbs)
    shared_norm = LogNorm(vmin=1, vmax=vmax)
    for hb in hbs:
        hb.set_norm(shared_norm)

    ma_pos = axes[0, 0].get_position()
    cax = fig.add_axes([0.925, ma_pos.y0, 0.013, ma_pos.height])
    cb = fig.colorbar(hbs[-1], cax=cax)
    decades = range(int(np.floor(np.log10(vmax))) + 1)
    cb.set_ticks([10 ** k for k in decades])
    cb.set_ticklabels([f"$10^{{{k}}}$" for k in decades])
    cb.set_label("Loci per hexagon", fontsize=12, color=TEXT_MUTED)
    cb.ax.tick_params(colors=TEXT_MUTED, labelsize=10)
    cb.outline.set_visible(False)

    pos_top = axes[0, 0].get_position()
    pos_bottom = axes[1, 0].get_position()
    mid_y = (pos_top.y0 + pos_bottom.y1) / 2

    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="none", markerfacecolor="none",
                   markeredgecolor=COL_SIG, markersize=7, label="FDR < 0.05"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, mid_y),
               ncol=1, frameon=False, fontsize=12.5)

    for ext in ("pdf", "png"):
        fig.savefig(f"{OUTDIR}/dml_qc_{modification}.{ext}", dpi=300, facecolor=SURFACE)
    plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    rows = []
    for modification in MODIFICATIONS:
        print(f"Loading {modification} ...")
        data = load_modification(modification)
        for ko in KOS:
            d = data[ko]
            rows.append({
                "modification": modification, "KO": KO_LABELS[ko], "n_tested": len(d),
                "n_significant_fdr05": int((d["fdr"] < 0.05).sum()),
            })
        make_figure(modification, data)
        print(f"  wrote dml_qc_{modification}.{{pdf,png}}")

    summary = pd.DataFrame(rows)
    summary.to_csv(f"{OUTDIR}/dml_loci_tested_summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"\nWrote table and figures to {OUTDIR}")


if __name__ == "__main__":
    main()
