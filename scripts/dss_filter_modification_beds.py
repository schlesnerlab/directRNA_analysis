"""
Quality filter of one modkit pileup BED file (thesis Section 2.4.6; Snakefile_modification).

A position is kept if
  (N_valid_cov + N_fail) / (N_valid_cov + N_fail + N_diff + N_nocall) > base_specific_coverage_threshold
      (share of reads carrying the canonical base of the modification; 0.5 in the Snakefile)
  N_fail / (N_fail + N_valid_cov) < failed_call_ratio_threshold
      (share of failed modification calls; 0.3 in the Snakefile)

Usage:
  python scripts/dss_filter_modification_beds.py <input.bed> <output.bed> 0.5 0.3
"""
import pandas as pd
import numpy as np
from pathlib import Path
import argparse

def parse_arguments():
    """
    Parses command-line arguments.

    Returns:
        args: Parsed arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    
    parser.add_argument('input_file', type=str, help='Path to the input bed file with modification calls.')
    parser.add_argument('output_file', type=str, help='Path to the output bed file with filtered modification calls.')
    parser.add_argument('base_specific_coverage_threshold', type=float, help='Minimum share of reads carrying the canonical base of the modification.')
    parser.add_argument('failed_call_ratio_threshold', type=float, help='Maximum allowed share of failed base modification calls.')

    return parser.parse_args()



def process_file(input_file, output_file, base_specific_coverage_threshold, failed_call_ratio_threshold):
    if Path(input_file).is_file():

        df = pd.read_csv(input_file, sep='\t', names=['chrom', 'start', 'end', 'mod BC', 'score', 'strand', 'start pos', 'end pos', 'color', 'N_valid_cov', 'percent mod', 'N_mod', 'N_canon', 'N_other_mod', 'N_delete', 'N_fail', 'N_diff', 'N_nocall'], header=None)

        # Filtering steps
        df = df[((df['N_valid_cov'] + df['N_fail']) / (df['N_diff'] + df['N_valid_cov'] + df['N_fail']+ df['N_nocall']) > base_specific_coverage_threshold)]
        df = df[(df['N_fail'] / (df['N_fail'] + df['N_valid_cov']) < failed_call_ratio_threshold)]

        # Drop duplicates
        df.drop_duplicates(inplace=True)

        # Write to file
        df.to_csv(output_file, sep='\t', index=False)

if __name__ == '__main__':
    args = parse_arguments()

    input_file = args.input_file
    output_file = args.output_file
    base_specific_coverage_threshold = args.base_specific_coverage_threshold
    failed_call_ratio_threshold = args.failed_call_ratio_threshold

    process_file(input_file, output_file, base_specific_coverage_threshold, failed_call_ratio_threshold)
