#!/usr/bin/env python3
"""
Sample-specific 3'-bias score (thesis Section 2.4.4): for each sample, the median of the per-gene
log2 ratios of the 3' to the 5' half of the exons (fold_changes.tsv of 3bias_calc.py) over the
genes with a mean exon count of at least --min_mean (5) in that sample.

The sample names are the BAM file names; rename_3bias_samples.py converts them to the sample
aliases used by de_analysis_with_3bias_adjustment.R.

Usage:
  python scripts/3bias_metric.py --fold_changes $ONT_PROJECT_DIR/3biascalculation/fold_changes.tsv \
      --min_mean 5 --out $ONT_PROJECT_DIR/3biascalculation/3bias.tsv
"""
import argparse, re
import pandas as pd
import numpy as np

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold_changes", required=True, help="fold_changes.tsv of 3bias_calc.py")
    ap.add_argument("--min_mean", type=float, default=5.0, help="min per-sample mean exon count to include a gene for that sample")
    ap.add_argument("--out", default="threeprime_bias.tsv", help="output TSV with columns: sample_id, threeprime_bias")
    args = ap.parse_args()

    df = pd.read_csv(args.fold_changes, sep="\t")
    # identify sample columns
    log2fc_cols = [c for c in df.columns if c.endswith("_log2FC")]
    mean_cols   = [c for c in df.columns if c.endswith("_mean")]

    # map sample_id from column names like "<basename>_log2FC"
    sample_ids = [re.sub(r"_log2FC$", "", c) for c in log2fc_cols]

    rows = []
    for log2fc_col, sample in zip(log2fc_cols, sample_ids):
        # keep genes with a mean exon count of at least min_mean in this sample
        mean_col = f"{sample}_mean"
        if mean_col in mean_cols:
            mask = (df[mean_col] >= args.min_mean) & (~df[log2fc_col].isna())
        else:
            mask = ~df[log2fc_col].isna()

        vals = df.loc[mask, log2fc_col].to_numpy()
        if vals.size == 0:
            b = np.nan
        else:
            b = np.nanmedian(vals)   # robust 3' bias score for this sample

        rows.append({"sample_id": sample, "threeprime_bias": float(b)})

    out = pd.DataFrame(rows)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {args.out} with {len(out)} samples.")

if __name__ == "__main__":
    main()
