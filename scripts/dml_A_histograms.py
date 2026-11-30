#!/usr/bin/env python3
"""
Distribution of the mean modification level A = (mu1 + mu2) / 2 across all loci tested for
differential modification (thesis Section 2.4.6; Figure 32 for m6A).

One figure per modification, one column per KO, 50 equal-width A-bins:
  top row    : number of tested loci per bin (logarithmic count axis)
  bottom row : percentage of loci hypermodified (diff < 0) versus hypomodified (diff > 0) in the
               KO for the same bins, as a 100 %-stacked bar; diff = mu1 (control) - mu2 (KO)

Input (DSS results with minimum coverage 10, Snakefile_modification and dss_result_consolidation.ipynb):
  m6A, 5mC, Inosine : $ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_10/aggregated_<mod>_dml_all.tsv
  Pseudouridine     : the per-KO, per-strand files Pseudouridine_<ko>_<strand>.dml_all.tsv
Output: $ONT_OUTPUT_DIR/dml_qc/dml_A_hist_<modification>.{pdf,png}

Usage:
  python scripts/dml_A_histograms.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

MOD_DIR = os.path.join(PROJECT_DIR, "final_output/mod/dss_output_min_cov_10")
OUTDIR = os.path.join(OUTPUT_DIR, "dml_qc")

MODIFICATIONS = ["m6A", "5mC", "Inosine", "Pseudouridine"]
KOS = ["fmr1", "fxr1", "fxr2"]
KO_LABELS = {"fmr1": "FMR1 KO", "fxr1": "FXR1 KO", "fxr2": "FXR2 KO"}
COLS = ["mu1", "mu2", "diff"]
N_BINS = 50

# Okabe-Ito colour-blind-safe colours
COL_TOTAL = "#56B4E9"  # sky blue -- total locus count (top row; distinct from
                       # the hyper/hypo hues below to avoid a color-meaning clash)
COL_HYPER = "#D55E00"  # vermillion -- diff<0, higher modification in KO
COL_HYPO = "#0072B2"   # blue -- diff>0, lower modification in KO
SURFACE = "#ffffff"
TEXT_MUTED = "#52514e"


def fmt_n(n):
    """Thousands-separated with thin spaces instead of commas, e.g. 3 354 201."""
    return f"{n:,}".replace(",", " ")


def load_modification(modification):
    """Return {ko: DataFrame[mu1, mu2, diff]} for one modification, one row
    per distinct (Chromosome, Start) locus."""
    if modification == "Pseudouridine":
        out = {}
        for ko in KOS:
            parts = [
                pd.read_csv(f"{MOD_DIR}/Pseudouridine_{ko}_{strand}.dml_all.tsv",
                            sep="\t", usecols=COLS)
                for strand in ("plus", "minus")
            ]
            out[ko] = pd.concat(parts, ignore_index=True)
        return out

    df = pd.read_csv(f"{MOD_DIR}/aggregated_{modification}_dml_all.tsv", sep="\t",
                      usecols=["KO", "Chromosome", "Start"] + COLS)
    df = df.drop_duplicates()
    return {ko: df.loc[df["KO"] == ko, COLS] for ko in KOS}


def make_figure(modification, data):
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.2))
    fig.patch.set_facecolor(SURFACE)

    for col, ko in enumerate(KOS):
        d = data[ko]
        A = (d["mu1"] + d["mu2"]) / 2
        ax_count, ax_prop = axes[0, col], axes[1, col]
        for ax in (ax_count, ax_prop):
            ax.set_facecolor(SURFACE)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.spines["left"].set_color(TEXT_MUTED)
            ax.spines["bottom"].set_color(TEXT_MUTED)
            ax.tick_params(colors=TEXT_MUTED, labelsize=12)

        _, bin_edges, _ = ax_count.hist(A, bins=N_BINS, range=(0, 1),
                                        color=COL_TOTAL, edgecolor="none")
        ax_count.set_yscale("log")
        ax_count.set_xlim(0, 1)
        ax_count.set_title(f"{KO_LABELS[ko]}\nn tested = {fmt_n(len(d))}",
                           fontsize=12, color="#0b0b0b")
        ax_count.set_xlabel("A = mean modification level", fontsize=12.5, color=TEXT_MUTED)
        if col == 0:
            ax_count.set_ylabel("Locus count (log scale)", fontsize=13, color=TEXT_MUTED)

        # Loci with diff == 0 would be missing from this row but counted in the top row;
        # the assertion makes sure there are none.
        n_tied = int((d["diff"] == 0).sum())
        assert n_tied == 0, (
            f"{modification}/{ko}: {n_tied} loci have diff==0 and are being "
            "silently excluded from the proportion row; handle explicitly."
        )
        hyper_n, _ = np.histogram(A[d["diff"] < 0], bins=bin_edges)
        hypo_n, _ = np.histogram(A[d["diff"] > 0], bins=bin_edges)
        total_n = hyper_n + hypo_n
        with np.errstate(divide="ignore", invalid="ignore"):
            pct_hyper = np.where(total_n > 0, 100 * hyper_n / total_n, np.nan)
            pct_hypo = np.where(total_n > 0, 100 * hypo_n / total_n, np.nan)
        bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
        bin_width = bin_edges[1] - bin_edges[0]

        ax_prop.bar(bin_centers, pct_hyper, width=bin_width * 0.95, color=COL_HYPER)
        ax_prop.bar(bin_centers, pct_hypo, width=bin_width * 0.95, bottom=pct_hyper,
                    color=COL_HYPO)
        ax_prop.axhline(50, color=TEXT_MUTED, linewidth=0.8, linestyle="--", zorder=3)
        ax_prop.set_ylim(0, 100)
        ax_prop.set_xlim(0, 1)
        ax_prop.set_xlabel("A = mean modification level", fontsize=12.5, color=TEXT_MUTED)
        if col == 0:
            ax_prop.set_ylabel("% of loci in bin", fontsize=13, color=TEXT_MUTED)

    handles = [
        plt.Rectangle((0, 0), 1, 1, color=COL_HYPER, label="Hypermodified in KO"),
        plt.Rectangle((0, 0), 1, 1, color=COL_HYPO, label="Hypomodified in KO"),
    ]
    fig.subplots_adjust(left=0.06, right=0.98, top=0.88, bottom=0.1, wspace=0.3, hspace=0.85)

    pos_top = axes[0, 0].get_position()
    pos_bottom = axes[1, 0].get_position()
    mid_y = (pos_top.y0 + pos_bottom.y1) / 2
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, mid_y),
               ncol=2, frameon=False, fontsize=12.5)

    for ext in ("pdf", "png"):
        fig.savefig(f"{OUTDIR}/dml_A_hist_{modification}.{ext}", dpi=300, facecolor=SURFACE)
    plt.close(fig)


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for modification in MODIFICATIONS:
        print(f"Loading {modification} ...")
        data = load_modification(modification)
        make_figure(modification, data)
        print(f"  wrote dml_A_hist_{modification}.{{pdf,png}}")

    print(f"\nWrote figures to {OUTDIR}")


if __name__ == "__main__":
    main()
