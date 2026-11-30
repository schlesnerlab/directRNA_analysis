"""
Position of the significant m6A DML within their transcripts (thesis Section 2.4.6; Figure 33).

Input ($ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_10/, dss_result_consolidation.ipynb):
  aggregated_m6A_dml.tsv      m6A loci joined with the BestRefSeq exon numbering
                              (column position_in_transcript_from_0_to_1)
  aggregated_m6A_dml_all.tsv  all tested m6A loci

Significance: the raw P-values of all tested loci of both strands are pooled per KO and adjusted
once with the BH procedure (as in dml_qc_plots.py); this FDR is joined to the loci by
(KO, Chromosome, Start), and loci with FDR < 0.05 are kept.

Position is the relative rank of the exon containing the locus, (exon_number - 1) /
(max_exon_number - 1), not a base-pair position: 1 means the last annotated exon of the BestRefSeq
transcript. Loci overlapping several isoforms are collapsed to one point (mean position).

Output ($ONT_OUTPUT_DIR/m6a_dml_position/):
  m6a_dml_position.png        horizontal dot plot, one row per locus, coloured by KO
  m6a_dml_position_data.tsv   the plotted loci

Usage:
  python scripts/m6a_dml_position_plot.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from statsmodels.stats.multitest import multipletests

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

MOD_DIR = os.path.join(PROJECT_DIR, "final_output/mod/dss_output_min_cov_10")
DML_PATH = f"{MOD_DIR}/aggregated_m6A_dml.tsv"
ALL_PATH = f"{MOD_DIR}/aggregated_m6A_dml_all.tsv"
OUTDIR = os.path.join(OUTPUT_DIR, "m6a_dml_position")

SIG_THRESHOLD = 0.05
KOS = ["fmr1", "fxr1", "fxr2"]

KO_LABELS = {"fmr1": "FMR1-KO", "fxr1": "FXR1-KO", "fxr2": "FXR2-KO"}
# colour-blind-safe categorical colours
KO_COLORS = {"fmr1": "#2a78d6", "fxr1": "#eb6834", "fxr2": "#1baf7a"}


def combined_strand_fdr():
    """BH-adjust pval pooled across both strands, once per KO, over all tested loci;
    returns DataFrame[KO, Chromosome, Start, fdr_combined]."""
    big = pd.read_csv(ALL_PATH, sep="\t", usecols=["KO", "Chromosome", "Start", "pval"])
    big = big.drop_duplicates()
    parts = []
    for ko in KOS:
        sub = big.loc[big["KO"] == ko].copy()
        sub["fdr_combined"] = multipletests(sub["pval"].values, method="fdr_bh")[1]
        parts.append(sub[["KO", "Chromosome", "Start", "fdr_combined"]])
    return pd.concat(parts, ignore_index=True)


def load_significant_loci():
    df = pd.read_csv(DML_PATH, sep="\t")
    lookup = combined_strand_fdr()
    df = df.merge(lookup, on=["KO", "Chromosome", "Start"], how="left")
    n_missing = df["fdr_combined"].isna().sum()
    assert n_missing == 0, (
        f"{n_missing} rows in {DML_PATH} had no match in {ALL_PATH} -- the "
        "loci of the candidate file are expected to be a subset of all tested loci."
    )

    sig = df[df["fdr_combined"] < SIG_THRESHOLD].copy()
    # rows without a matched BestRefSeq exon have no position
    sig = sig[sig["position_in_transcript_from_0_to_1"].str.contains("%", na=False)]
    sig["pos"] = sig["position_in_transcript_from_0_to_1"].str.rstrip("%").astype(float) / 100
    loci = sig.groupby(["Chromosome", "Start", "gene", "KO"], as_index=False)["pos"].mean()
    return loci.sort_values("pos").reset_index(drop=True)


def make_plot(loci, out_path):
    fig, ax = plt.subplots(figsize=(8, 0.45 * len(loci) + 1.5))

    y = range(len(loci))
    colors = [KO_COLORS[ko] for ko in loci["KO"]]
    ax.scatter(loci["pos"], y, c=colors, s=90, edgecolor="black", linewidth=0.6, zorder=3)

    ax.set_yticks(list(y))
    ax.set_yticklabels(loci["gene"], fontsize=11)
    ax.set_xlim(-0.03, 1.05)
    ax.set_ylim(-0.7, len(loci) - 0.3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["5′ end", "3′ end"], fontsize=11)
    ax.set_xlabel("Relative position along transcript", fontsize=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", color=KO_COLORS[ko],
                   markeredgecolor="black", markeredgewidth=0.6, label=KO_LABELS[ko], markersize=9)
        for ko in ["fmr1", "fxr1", "fxr2"] if ko in loci["KO"].unique()
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0),
              borderaxespad=0, frameon=False, fontsize=11)

    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    loci = load_significant_loci()
    print(f"{len(loci)} significant m6A DMLs (FDR < {SIG_THRESHOLD})")
    print(f"{int((loci['pos'] == 1).sum())} of {len(loci)} in the last annotated exon")

    out_path = f"{OUTDIR}/m6a_dml_position.png"
    make_plot(loci, out_path)

    data_path = f"{OUTDIR}/m6a_dml_position_data.tsv"
    loci.to_csv(data_path, sep="\t", index=False)
    print(f"Saved: {data_path}")


if __name__ == "__main__":
    main()
