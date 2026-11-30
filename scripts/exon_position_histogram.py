#!/usr/bin/env python3
"""
Positions of the differentially used exons within their transcripts (thesis Section 2.4.4; Figure 15).

Input: $ONT_PROJECT_DIR/final_output/differential_expression/dexseq.tsv, the DEXSeq exon results of
the three KOs joined with the BestRefSeq exon numbering (dexseq_downstream.ipynb).
Steps:
  1. Drop gene IDs with a numeric suffix (e.g. "VARS_2") if the gene is also present without suffix.
  2. Collapse to one row per unique exon (gene, chromosome, start, end); exons overlapping several
     annotated transcripts of the same gene are counted once.
  3. Drop the remaining gene IDs with a numeric suffix.
  4. Normalised exon rank, (exon rank - 1) / (number of exons - 1), as a value in [0, 1].
  5. Drop exonic parts without a matching BestRefSeq exon.
  6. Keep exons with FDR < 0.05 in all three KO-versus-control comparisons.
The normalised ranks are drawn as a histogram with 30 equal-width bins.

Usage:
  python scripts/exon_position_histogram.py
Output: $ONT_OUTPUT_DIR/exon_position_histogram/exon_position_hist_30bins.png
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

DEXSEQ_PATH = os.path.join(PROJECT_DIR, "final_output", "differential_expression", "dexseq.tsv")
OUTDIR = os.path.join(OUTPUT_DIR, "exon_position_histogram")

BAR_COLOR = "#2a78d6"
COL = "position_in_transcript_from_0_to_1"


def load_positions():
    df = pd.read_csv(DEXSEQ_PATH, sep="\t")

    m = df["groupID"].astype(str).str.extract(r"^(?P<base>.+?)(?:_(?P<num>\d+))?$")
    bases_with_main = set(df.loc[m["num"].isna(), "groupID"])
    keep_mask = m["num"].isna() | ~m["base"].isin(bases_with_main)
    df_no_alts = df.loc[keep_mask].copy()

    df_unique_exons = (
        df_no_alts.sort_values(["Chromosome", "Start", "End"])
        .drop_duplicates(subset=["groupID", "Chromosome", "Start", "End"])
    )

    suffix_mask = df_unique_exons["groupID"].astype(str).str.contains(r"_\d+$", na=False)
    df_no_suffix = df_unique_exons.loc[~suffix_mask].copy()

    s = df_no_suffix[COL].astype(str).str.strip()
    is_percent = s.str.endswith("%")
    vals = pd.to_numeric(s.str.rstrip("%"), errors="coerce")
    vals = np.where(is_percent, vals / 100.0, vals)
    vals = np.where(~is_percent & (vals > 1), vals / 100.0, vals)
    df_no_suffix[COL] = pd.Series(vals, index=df_no_suffix.index).round(2)

    df_no_suffix = df_no_suffix[df_no_suffix["exon_number"] != "no BestRefSeq exon"]

    for cond in ["FMR1", "FXR1", "FXR2"]:
        n = df_no_suffix[df_no_suffix[f"padj_{cond}"] < 0.05]["groupID"].nunique()
        print(f"{cond}: {n} genes with >=1 significant exon")

    df_and = df_no_suffix[
        (df_no_suffix["padj_FMR1"] < 0.05)
        & (df_no_suffix["padj_FXR1"] < 0.05)
        & (df_no_suffix["padj_FXR2"] < 0.05)
    ]
    print(f"genes with >=1 exon significant in all 3 KOs: {df_and['groupID'].nunique()}")

    pos = df_and[COL].dropna()
    print(f"{len(pos)} exons significant in all 3 KOs with a position")
    n_short = int((df_and["max_exon_number"] < 3).sum())
    print(f"{n_short} of {len(df_and)} of these exons are from transcripts with fewer than three exons "
          f"({100 * n_short / len(df_and):.1f} %)")
    return pos


def make_plot(pos, n_bins, out_path):
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(pos, bins=n_bins, range=(0, 1), color=BAR_COLOR, edgecolor="white", linewidth=0.6)

    ax.set_xlabel("Normalised exon rank (0 = 5′-most; 1 = 3′-most)", fontsize=11)
    ax.set_ylabel("Number of differentially used exons\n(shared across all 3 KOs)", fontsize=11)
    ax.set_xlim(0, 1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="0.88", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    pos = load_positions()
    make_plot(pos, n_bins=30, out_path=os.path.join(OUTDIR, "exon_position_hist_30bins.png"))


if __name__ == "__main__":
    main()
