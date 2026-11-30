#!/usr/bin/env python3
"""
Venn diagram of the transcripts with significant differential transcript usage (stageR-adjusted
transcript-level P < 0.05, overall FDR 0.05) in FMR1, FXR1 and FXR2 KO versus control
(thesis Section 2.4.4; Figure 22).

Reads results_dtu_stageR_ofdr05.tsv per KO (stageR_ofdr.R; columns geneID, txID, gene, transcript,
where 'gene' and 'transcript' are the stageR-adjusted P-values). Sets are built on txID.

Usage:
  with 3'-bias covariate (Figure 22A):
    python scripts/make_de_transcript_venn.py --results-subdir de_3bias --out $ONT_OUTPUT_DIR/venn_diagrams/de_transcripts_venn_3bias.png
  without covariate (Figure 22B):
    python scripts/make_de_transcript_venn.py --results-subdir de_analysis --out $ONT_OUTPUT_DIR/venn_diagrams/de_transcripts_venn.png
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn3

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

OUTDIR = os.path.join(OUTPUT_DIR, "venn_diagrams")
KOS = ["FMR1", "FXR1", "FXR2"]
REGION_FONTSIZE = 24
SET_LABEL_FONTSIZE = 26


def load_transcripts(results_subdir, ko):
    path = f"{PROJECT_DIR}/results_ctl_{ko}/{results_subdir}/results_dtu_stageR_ofdr05.tsv"
    df = pd.read_csv(path, sep="\t")
    return set(df[df["transcript"] < 0.05]["txID"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--results-subdir",
        default="de_3bias",
        help="subfolder under results_ctl_{KO}/ holding results_dtu_stageR_ofdr05.tsv "
        "('de_3bias' for 3'-bias corrected, 'de_analysis' for uncorrected)",
    )
    ap.add_argument("--out", default=os.path.join(OUTDIR, "de_transcripts_venn_3bias.png"))
    args = ap.parse_args()

    os.makedirs(OUTDIR, exist_ok=True)
    sets = {ko: load_transcripts(args.results_subdir, ko) for ko in KOS}
    for ko, txs in sets.items():
        print(f"{ko}: {len(txs)} significant transcripts (p<0.05)")

    A, B, C = sets["FMR1"], sets["FXR1"], sets["FXR2"]
    triple = A & B & C
    print(f"Intersection of all three: {len(triple)} transcripts")

    fig, ax = plt.subplots(figsize=(12, 11))
    v = venn3([A, B, C], set_labels=("FMR1 KO", "FXR1 KO", "FXR2 KO"), ax=ax)

    for region_id in ["100", "010", "001", "110", "101", "011", "111"]:
        label = v.get_label_by_id(region_id)
        if label is not None:
            label.set_fontsize(REGION_FONTSIZE)

    for set_label in v.set_labels:
        if set_label is not None:
            set_label.set_fontsize(SET_LABEL_FONTSIZE)

    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
