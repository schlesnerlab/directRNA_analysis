#!/usr/bin/env python3
"""
Rename the samples of the 3'-bias score table (3bias_metric.py) from the BAM file names to the
sample aliases of the wf-transcriptomes sample sheets (ctl1-4, fmr1_1-4, fxr1_1-4, fxr2_1-4), which
de_analysis_with_3bias_adjustment.R uses to match the scores to the samples.

The alias is derived from input.csv of 3bias_calc.py (columns bam_file, condition, replicate):
condition "control" gives ctl<replicate>, any other condition <condition>_<replicate>.

Usage:
  python scripts/rename_3bias_samples.py --scores 3bias.tsv --bam_list input.csv --out 3bias.tsv
"""
import argparse
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True, help="output of 3bias_metric.py (sample_id, threeprime_bias)")
    ap.add_argument("--bam_list", required=True, help="input.csv of 3bias_calc.py (bam_file, condition, replicate)")
    ap.add_argument("--out", required=True, help="output TSV with the renamed sample_id column")
    args = ap.parse_args()

    bams = pd.read_csv(args.bam_list)
    alias = {}
    for _, row in bams.iterrows():
        name = os.path.basename(row["bam_file"])
        alias[name] = f"ctl{row['replicate']}" if row["condition"] == "control" else f"{row['condition']}_{row['replicate']}"

    scores = pd.read_csv(args.scores, sep="\t")
    missing = sorted(set(scores["sample_id"]) - set(alias))
    if missing:
        raise SystemExit(f"No entry in {args.bam_list} for: {missing}")
    scores["sample_id"] = scores["sample_id"].map(alias)
    scores.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with {len(scores)} samples.")


if __name__ == "__main__":
    main()
