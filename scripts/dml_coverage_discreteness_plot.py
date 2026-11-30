"""
Relation between per-locus coverage and the DSS test statistic for one modification and KO
(Pseudouridine, FMR1 KO), as a diagnostic for the secondary accumulation of P-values near
P = 0.4 in the DML P-value histograms (dml_qc_plots.py; thesis Figure 30 and Figure S15).

At low coverage the modified fraction X/N can only take few distinct values, so many loci near the
coverage threshold share the same test statistic and therefore the same P-value.

Input:
  mean coverage per locus over the eight samples, from the DSS input files
    $ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_10/bed_files_Pseudouridine/<sample>_<strand>.bed
  test statistic and P-value
    $ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_10/Pseudouridine_fmr1_{plus,minus}.dml_all.tsv
Output: $ONT_OUTPUT_DIR/dml_qc/dml_coverage_discreteness.{pdf,png}
  (A) DSS test statistic against mean coverage (log x-axis, hexagonal-binned density)
  (B) share of distinct test-statistic values per coverage bin

Usage:
  python scripts/dml_coverage_discreteness_plot.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

BASE = os.path.join(PROJECT_DIR, "final_output/mod/dss_output_min_cov_10")
OUTDIR = os.path.join(OUTPUT_DIR, "dml_qc")

MODIFICATION = "Pseudouridine"
KO = "fmr1"
SAMPLES = ["ctl_X30724", "ctl_X30728", "ctl_X30732", "ctl_X30736",
           "fmr1_X30725", "fmr1_X30729", "fmr1_X30733", "fmr1_X30737"]

COL_POINTS = "#0072B2"   # Okabe-Ito blue
COL_LINE = "#D55E00"     # vermillion
SURFACE = "#ffffff"
TEXT_MUTED = "#52514e"

# log-spaced coverage bin edges: dense near the floor (where the effect is
# strongest and changes fastest), coarser at high coverage
BIN_EDGES = np.array([10, 11, 12, 13, 14, 16, 18, 20, 25, 30, 40, 50, 75, 100, 150, 250, 500, 1000])


def load_mean_coverage():
    parts = []
    for s in SAMPLES:
        for strand in ["plus", "minus"]:
            df = pd.read_csv(f"{BASE}/bed_files_{MODIFICATION}/{s}_{strand}.bed",
                              sep="\t", usecols=["chr", "pos", "N"])
            parts.append(df)
    cov = pd.concat(parts, ignore_index=True)
    return cov.groupby(["chr", "pos"])["N"].mean().reset_index().rename(columns={"N": "mean_cov"})


def load_dml():
    parts = [pd.read_csv(f"{BASE}/{MODIFICATION}_{KO}_{s}.dml_all.tsv", sep="\t")
              for s in ["plus", "minus"]]
    return pd.concat(parts, ignore_index=True)


def make_figure(merged):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2))
    for ax in (ax1, ax2):
        ax.set_facecolor(SURFACE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color(TEXT_MUTED)
        ax.spines["bottom"].set_color(TEXT_MUTED)
        ax.tick_params(colors=TEXT_MUTED, labelsize=11)

    # Panel A: stat vs. coverage, log-x hexbin (density, since millions of loci)
    ax1.hexbin(merged["mean_cov"], merged["stat"], xscale="log", gridsize=90,
               cmap="Blues", mincnt=1, bins="log", linewidths=0.0)
    ax1.axhline(0, color=TEXT_MUTED, linewidth=0.6)
    ax1.axvline(10, color=COL_LINE, linewidth=1.2, linestyle="--")
    ax1.text(10, ax1.get_ylim()[1] * 0.92, " min. coverage = 10", color=COL_LINE, fontsize=10, va="top")
    ax1.set_xlabel("Mean per-locus coverage (log scale)", fontsize=13, color=TEXT_MUTED)
    ax1.set_ylabel("DSS test statistic", fontsize=13, color=TEXT_MUTED)
    ax1.set_title("A. Test statistic collapses onto discrete\nbands near the coverage floor",
                  fontsize=12.5, color="#0b0b0b")

    # Panel B: uniqueness ratio per coverage bin
    merged["cov_bin"] = pd.cut(merged["mean_cov"], BIN_EDGES, right=False)
    grp = merged.groupby("cov_bin", observed=True)["stat"].agg(n_loci="size", n_unique="nunique")
    grp["ratio"] = grp["n_unique"] / grp["n_loci"]
    bin_mid = np.sqrt(BIN_EDGES[:-1] * BIN_EDGES[1:])  # geometric mean for log-spaced bins

    ax2.plot(bin_mid, grp["ratio"].values, marker="o", color=COL_POINTS,
             markeredgecolor="black", markeredgewidth=0.5, markersize=7, linewidth=1.5)
    ax2.axvline(10, color=COL_LINE, linewidth=1.2, linestyle="--")
    ax2.set_xscale("log")
    ax2.set_ylim(0, 1.05)
    ax2.set_xlabel("Mean per-locus coverage (log scale)", fontsize=13, color=TEXT_MUTED)
    ax2.set_ylabel("Unique test-statistic values / loci in bin", fontsize=13, color=TEXT_MUTED)
    ax2.set_title("B. Distinct test-statistic values per locus,\nby coverage",
                  fontsize=12.5, color="#0b0b0b")
    ax2.grid(True, axis="y", linestyle=":", linewidth=0.6, alpha=0.6)

    fig.suptitle(f"{MODIFICATION} / {KO.upper()}-KO: low-coverage loci converge on repeated test statistics",
                 fontsize=14, y=1.02)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUTDIR}/dml_coverage_discreteness.{ext}", dpi=300, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    print("Loading per-locus mean coverage from DSS input beds...")
    mean_cov = load_mean_coverage()
    print(f"  {len(mean_cov):,} loci with coverage data")

    print("Loading DSS test results...")
    dml = load_dml()
    print(f"  {len(dml):,} tested loci")

    merged = dml.merge(mean_cov, on=["chr", "pos"], how="inner")
    print(f"Merged: {len(merged):,} loci")

    low = merged[(merged["mean_cov"] >= 10) & (merged["mean_cov"] < 11)]
    high = merged[(merged["mean_cov"] >= 40) & (merged["mean_cov"] < 45)]
    print(f"Coverage 10-11: {len(low):,} loci, {low['stat'].nunique():,} unique stat values "
          f"({low['stat'].nunique()/len(low):.4f} unique ratio)")
    print(f"Coverage 40-45: {len(high):,} loci, {high['stat'].nunique():,} unique stat values "
          f"({high['stat'].nunique()/len(high):.4f} unique ratio)")

    make_figure(merged)
    print(f"\nSaved: {OUTDIR}/dml_coverage_discreteness.{{png,pdf}}")


if __name__ == "__main__":
    main()
