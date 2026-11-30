#!/usr/bin/env python3
"""
Volcano plots of the differential modification (DML) tests, one figure per modification, one
column per KO (thesis Section 2.4.6; Figure 31 for m6A).

x-axis: diff = mu1 (control) - mu2 (KO); diff < 0 means hypermodification in the KO.
y-axis: -log10(raw P-value), drawn as a hexagonal-binned density with one logarithmic colour scale
shared by the three KO panels. Loci with FDR < 0.05 are circled; the dashed line marks the largest
raw P-value among the significant loci of a KO and is omitted where a KO has none.

FDR: as in dml_qc_plots.py, the raw P-values of both strands are pooled per modification and KO
and adjusted once with the BH procedure.

Input: same files as dml_qc_plots.py
Output: $ONT_OUTPUT_DIR/dml_qc/dml_volcano_<modification>.{pdf,png}

Usage:
  python scripts/dml_volcano_plots.py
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

COL_DENSITY_HUE = "#0072B2"
COL_SIG = "#D55E00"
SURFACE = "#ffffff"
TEXT_MUTED = "#52514e"

GRIDSIZE = 90

# Same single-hue light-to-dark ramp as in dml_qc_plots.py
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
    is BH-adjusted jointly across both strands (see module docstring)."""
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

    df = pd.read_csv(f"{MOD_DIR}/aggregated_{modification}_dml_all.tsv", sep="\t",
                      usecols=["KO", "Chromosome", "Start"] + COLS)
    df = df.drop_duplicates()
    return {ko: _combine_strand_fdr(df.loc[df["KO"] == ko, COLS].copy()) for ko in KOS}


def fmt_n(n):
    """Thousands-separated with thin spaces instead of commas, e.g. 3 354 201."""
    return f"{n:,}".replace(",", " ")


def volcano(ax, d, y_max):
    x = d["diff"]
    y = -np.log10(d["pval"].clip(lower=1e-300))
    # Raw counts here rather than bins="log": the log mapping is applied
    # afterwards as a LogNorm shared across all three KO panels, so one shade
    # means the same locus count in every panel and the colorbar carries real
    # counts instead of log10 units.
    hb = ax.hexbin(x, y, gridsize=GRIDSIZE, cmap=DENSITY_CMAP, mincnt=1,
                   extent=(-1, 1, 0, y_max), linewidths=0.0)

    sig = d[d["fdr"] < 0.05]
    if len(sig):
        y_sig = -np.log10(sig["pval"].clip(lower=1e-300))
        ax.scatter(sig["diff"], y_sig, s=14, facecolors="none",
                   edgecolors=COL_SIG, linewidths=1.0, zorder=3)
        p_thresh = sig["pval"].max()
        ax.axhline(-np.log10(p_thresh), color=COL_SIG, linewidth=0.8,
                   linestyle="--", zorder=2)

    ax.axvline(0, color=TEXT_MUTED, linewidth=0.6, zorder=1)
    ax.set_xlim(-1, 1)
    ax.set_ylim(0, y_max)
    return hb


def make_figure(modification, data):
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.6))
    fig.patch.set_facecolor(SURFACE)
    hbs = []

    y_max = max(
        (-np.log10(data[ko]["pval"].clip(lower=1e-300))).max() * 1.05 if len(data[ko]) else 1.0
        for ko in KOS
    )

    for col, ko in enumerate(KOS):
        d = data[ko]
        ax = axes[col]
        ax.set_facecolor(SURFACE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color(TEXT_MUTED)
        ax.spines["bottom"].set_color(TEXT_MUTED)
        ax.tick_params(colors=TEXT_MUTED, labelsize=12)

        hbs.append(volcano(ax, d, y_max))

        n_tested = len(d)
        ax.set_title(f"{KO_LABELS[ko]}\nn tested = {fmt_n(n_tested)}",
                     fontsize=12, color="#0b0b0b")

        ax.set_xlabel("Mean control − mean KO modification level", fontsize=12.5,
                      color=TEXT_MUTED)
        if col == 0:
            ax.set_ylabel("−log10(raw p-value)", fontsize=13, color=TEXT_MUTED)

    fig.subplots_adjust(left=0.06, right=0.90, top=0.74, bottom=0.16, wspace=0.4)

    # One log colour scale shared by all three KO panels. Left to themselves the
    # three hexbins each autoscale to their own maximum, so an identical shade
    # would stand for a different locus count in each panel and the columns
    # could not be compared.
    vmax = max(hb.get_array().max() for hb in hbs)
    shared_norm = LogNorm(vmin=1, vmax=vmax)
    for hb in hbs:
        hb.set_norm(shared_norm)

    ax_pos = axes[0].get_position()
    cax = fig.add_axes([0.925, ax_pos.y0, 0.013, ax_pos.height])
    cb = fig.colorbar(hbs[-1], cax=cax)
    decades = range(int(np.floor(np.log10(vmax))) + 1)
    cb.set_ticks([10 ** k for k in decades])
    cb.set_ticklabels([f"$10^{{{k}}}$" for k in decades])
    cb.set_label("Loci per hexagon", fontsize=12, color=TEXT_MUTED)
    cb.ax.tick_params(colors=TEXT_MUTED, labelsize=10)
    cb.outline.set_visible(False)

    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="none", markerfacecolor="none",
                   markeredgecolor=COL_SIG, markersize=7, label="FDR < 0.05"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.99),
               ncol=1, frameon=False, fontsize=12.5)

    for ext in ("pdf", "png"):
        fig.savefig(f"{OUTDIR}/dml_volcano_{modification}.{ext}", dpi=300, facecolor=SURFACE)
    plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for modification in MODIFICATIONS:
        print(f"Loading {modification} ...")
        data = load_modification(modification)
        make_figure(modification, data)
        for ko in KOS:
            d = data[ko]
            n_hyper = int(((d["fdr"] < 0.05) & (d["diff"] < 0)).sum())
            n_hypo = int(((d["fdr"] < 0.05) & (d["diff"] > 0)).sum())
            print(f"  {ko}: {n_hyper} hyper, {n_hypo} hypo (FDR<0.05)")
        print(f"  wrote dml_volcano_{modification}.{{pdf,png}}")

    print(f"\nWrote figures to {OUTDIR}")


if __name__ == "__main__":
    main()
