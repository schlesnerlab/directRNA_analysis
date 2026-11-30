#!/usr/bin/env python3
"""
Number of loci tested and of significant DML per modification and KO for the coverage sensitivity
analysis (thesis Section 2.4.6; Table 20).

Reads the per-strand DSS results (<mod>_<ko>_{plus,minus}.dml_all.tsv, written by dss.R) of one
coverage threshold and counts, over both strands, the tested loci and the loci with FDR < 0.05. As in
dml_qc_plots.py, the raw P-values of both strands are pooled per modification and KO and adjusted once
with the BH procedure.

Usage:
  python scripts/dml_coverage_sensitivity_summary.py --min-cov 20
Input : $ONT_PROJECT_DIR/final_output/mod/dss_output_min_cov_<min-cov>/
Output: $ONT_OUTPUT_DIR/dml_qc/dml_loci_tested_summary_min_cov_<min-cov>.tsv
        (modification, KO, min_cov, n_tested, n_sig_fdr05)
"""
import argparse
import os

import pandas as pd
from statsmodels.stats.multitest import multipletests

PROJECT_DIR = os.environ["ONT_PROJECT_DIR"]  # data and results of the ONT analysis (see config.sh)
OUTPUT_DIR = os.environ["ONT_OUTPUT_DIR"]    # figures and tables

MODIFICATIONS = ["m6A", "Inosine", "Pseudouridine", "5mC"]
KOS = ["fmr1", "fxr1", "fxr2"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--min-cov", type=int, default=20, help="Coverage threshold of the DSS run (default 20)")
    args = parser.parse_args()

    dss_dir = os.path.join(PROJECT_DIR, "final_output", "mod", f"dss_output_min_cov_{args.min_cov}")
    rows = []
    for modification in MODIFICATIONS:
        for ko in KOS:
            df = pd.concat(
                [pd.read_csv(os.path.join(dss_dir, f"{modification}_{ko}_{strand}.dml_all.tsv"), sep="\t",
                             usecols=["pval"])
                 for strand in ("plus", "minus")],
                ignore_index=True,
            )
            fdr = multipletests(df["pval"], method="fdr_bh")[1]
            rows.append({"modification": modification, "KO": ko, "min_cov": args.min_cov,
                         "n_tested": len(df), "n_sig_fdr05": int((fdr < 0.05).sum())})
            print(rows[-1])

    out_dir = os.path.join(OUTPUT_DIR, "dml_qc")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.join(out_dir, f"dml_loci_tested_summary_min_cov_{args.min_cov}.tsv")
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
