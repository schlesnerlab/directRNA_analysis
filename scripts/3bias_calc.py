#!/usr/bin/env python3
"""
3'-bias per gene (thesis Section 2.4.4; Table 15). Run with submit_3bias.sh.

This script processes 16 BAM files (4 conditions × 4 replicates) along with a BED file
describing exons. For each gene, it counts reads covering each exon and computes two values:
    - The log₂ fold change, defined as log₂((mean of 3' end exons)/(mean of 5' end exons)).
      (For genes with an odd number of exons, the middle exon is included in both halves.)
    - The mean read count over all exons.
These values are computed per replicate.
Then, for each gene, a t-test is performed comparing the control replicates with those from each
knockout condition using the log₂ fold change values. Finally, p-values are adjusted using the
Benjamini-Hochberg method.

Input files:
  - A BED file with columns:
      Chromosome, Start, End, exon_number, gene_id, transcript_id, max_exon_number, strand
  - A CSV file listing the BAM files and their conditions/replicates. The CSV should have the
    following columns: bam_file, condition, replicate

Output:
  - A TSV file with fold change values and mean read counts for each replicate.
    (Columns: gene_id, then for each replicate: <basename>_log2FC, <basename>_mean and <basename>_max)
  - A TSV file with statistics for each gene with these columns:
      gene_id, p_value_FMR1, adj_p_value_FMR1, p_value_FXR1, adj_p_value_FXR1, p_value_FXR2, adj_p_value_FXR2
"""

import argparse
import pandas as pd
import pysam
import numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import os
from concurrent.futures import ProcessPoolExecutor, as_completed

# Global variables
gene_exons = {}
epsilon = 1e-6
min_read_threshold = 10

def process_bam(bam_path):
    """
    Process a single BAM file in parallel, using the shared gene_exons dictionary.
    For each gene, count reads for each exon and compute:
      - log₂ fold change (using the first half vs. second half of exons)
      - mean and maximum read count over all exons.
    Returns a tuple: (bam_path, (fc_results, mean_results, max_results))
    with dictionaries keyed by gene.
    """
    global gene_exons
    fc_results = {}
    mean_results = {}
    max_results = {}
    print(f"Processing: {bam_path}")
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for gene, exons in gene_exons.items():
            # Assuming exons are in the proper transcription order
            sorted_exons = sorted(exons, key=lambda x: x['exon_number'])
            strand = exons[0]['strand']  # Get the strand of the gene
            
            exon_counts = []
            for exon in sorted_exons:
                count = 0
                for read in bam.fetch(exon['chrom'], exon['start'], exon['end']):
                    # Check strand:
                    if (strand == '+' and not read.is_reverse) or (strand == '-' and read.is_reverse):
                        count += 1
                exon_counts.append(count)
    
    
            fc_results[gene] = compute_fold_change(exon_counts)
            mean_results[gene] = np.mean(exon_counts) if exon_counts else np.nan
            max_results[gene] = np.max(exon_counts) if exon_counts else np.nan
    return bam_path, (fc_results, mean_results, max_results)

def compute_fold_change(exon_counts):
    """
    Compute log₂ fold change as log₂((mean of 3' end exons)/(mean of 5' end exons)).
    For an odd number of exons, the middle exon is included in both halves.
    """
    n = len(exon_counts)
    if n == 0:
        return np.nan
    mid = n // 2
    if n % 2:  # odd number: include middle exon in both halves
        first_half = exon_counts[:mid+1]
        second_half = exon_counts[mid:]
    else:
        first_half = exon_counts[:mid]
        second_half = exon_counts[mid:]
    mean_first = np.mean(first_half)
    mean_second = np.mean(second_half)
    if mean_first > min_read_threshold or mean_second > min_read_threshold:
        fold_change = (mean_second + epsilon) / (mean_first + epsilon)
        return np.log2(fold_change)
    else:
        return np.nan
    

def multipletests_with_nan(pvals, method="fdr_bh"):
    """
    Adjust p-values with multiple testing correction while preserving NaN positions.
    
    Parameters:
      pvals : array-like of p-values (may contain np.nan)
      method: adjustment method (default "fdr_bh")
      
    Returns:
      An array of adjusted p-values with the same order and length as the input.
    """
    pvals = np.array(pvals)
    # Create a mask for NaN values.
    nan_mask = np.isnan(pvals)
    
    # Run multipletests on the non-NaN p-values.
    if np.all(nan_mask):
        # If all values are NaN, just return the array.
        return pvals
    non_nan_pvals = pvals[~nan_mask]
    _, non_nan_adj, _, _ = multipletests(non_nan_pvals, method=method)
    
    # Create an empty array for adjusted p-values.
    adj_pvals = np.empty_like(pvals)
    # Place NaN values where they were originally.
    adj_pvals[nan_mask] = np.nan
    # Fill in the adjusted values for non-NaN indices.
    adj_pvals[~nan_mask] = non_nan_adj
    return adj_pvals

def main():
    parser = argparse.ArgumentParser(description="Calculate fold changes and mean read counts for exons, and perform statistics.")
    parser.add_argument("--bed", required=True, help="Path to BED file with exon annotations.")
    parser.add_argument("--bam_list", required=True,
                        help=("CSV file with columns: bam_file, condition, replicate. "
                              "Each row should specify one BAM file and its condition/replicate."))
    parser.add_argument("--output_fc", required=True,
                        help="Path to output TSV file with fold change and mean read count values for each replicate.")
    parser.add_argument("--output_stats", required=True,
                        help="Path to output TSV file with adjusted p-values for each gene.")
    args = parser.parse_args()

    # Read the BED file.
    bed_df = pd.read_csv(args.bed, sep="\t", header=0)
    bed_df.rename(columns={"Chromosome": "chrom", "Start": "start", "End": "end"}, inplace=True)
    bed_df['exon_number'] = bed_df['exon_number'].astype(int)
    bed_df['max_exon_number'] = bed_df['max_exon_number'].astype(int)

    # Group exons by gene.
    global gene_exons
    for gene, group in bed_df.groupby("gene_id"):
        exons = []
        for _, row in group.iterrows():
            exons.append({
                'chrom': row['chrom'],
                'start': int(row['start']),
                'end': int(row['end']),
                'exon_number': int(row['exon_number']),
                'strand': row['strand']
            })
        gene_exons[gene] = exons

    # Read the BAM list.
    bam_list_df = pd.read_csv(args.bam_list)
    # Expected columns: bam_file, condition, replicate

    # Build a mapping from BAM file basename to condition.
    basename_to_condition = {}
    for _, row in bam_list_df.iterrows():
        basename = os.path.basename(row['bam_file'])
        # We use lower-case for comparison later.
        basename_to_condition[basename] = row['condition'].lower()

    # Process each BAM file in parallel.
    fc_dict = {}   # Will hold log2 fold changes: gene -> { "basename_log2FC": value, ... }
    mean_dict = {} # Will hold mean read counts: gene -> { "basename_mean": value, ... }
    max_dict = {}  # Will hold max read counts: gene -> { "basename_max": value, ... }
    with ProcessPoolExecutor(max_workers=16) as executor:
        futures = {executor.submit(process_bam, row['bam_file']): row for _, row in bam_list_df.iterrows()}
        for future in as_completed(futures):
            bam_path, (fc_results, mean_results, max_results) = future.result()
            basename = os.path.basename(bam_path)
            col_fc = f"{basename}_log2FC"
            col_mean = f"{basename}_mean"
            col_max = f"{basename}_max"
            print(f"Completed: {basename}")
            for gene, fc in fc_results.items():
                if gene not in fc_dict:
                    fc_dict[gene] = {}
                fc_dict[gene][col_fc] = fc
            for gene, mean_val in mean_results.items():
                if gene not in mean_dict:
                    mean_dict[gene] = {}
                mean_dict[gene][col_mean] = mean_val
            for gene, max_val in max_results.items():
                if gene not in max_dict:
                    max_dict[gene] = {}
                max_dict[gene][col_max] = max_val

    # Merge the dictionaries into a single DataFrame.
    # First, create DataFrames from each dictionary.
    fc_df = pd.DataFrame.from_dict(fc_dict, orient="index")
    mean_df = pd.DataFrame.from_dict(mean_dict, orient="index")
    max_df = pd.DataFrame.from_dict(max_dict, orient="index")
    # Merge them side-by-side.
    combined_df = pd.concat([fc_df, mean_df, max_df], axis=1)
    combined_df.index.name = "gene_id"
    combined_df.to_csv(args.output_fc, sep="\t")

    # Statistical testing: compare control vs. each knockout condition.
    # Use only the log2FC columns for statistics.
    fc_columns = [col for col in combined_df.columns if col.endswith("_log2FC")]
    # Determine the knockout conditions (all except "control")
    all_conditions = set(basename_to_condition.values())
    knockout_conditions = [c for c in all_conditions if c != "control"]

    stats_data = {}
    # For each gene, gather the log2FC values from the relevant columns.
    for gene, row in combined_df.iterrows():
        stats_data[gene] = {}
        # Extract log2FC values along with their replicate names.
        gene_fc = {col: row[col] for col in fc_columns}
        # Identify control replicates.
        control_vals = [val for col, val in gene_fc.items()
                        if basename_to_condition.get(col.replace("_log2FC", ""), "") == "control"]
        # For each knockout condition, gather values.
        for ko in knockout_conditions:
            ko_vals = [val for col, val in gene_fc.items()
                       if basename_to_condition.get(col.replace("_log2FC", ""), "") == ko]
            if len(control_vals) == 0 or len(ko_vals) == 0:
                pval = np.nan
            else:
                _, pval = ttest_ind(control_vals, ko_vals, nan_policy='omit')
            stats_data[gene][f"p_value_{ko.upper()}"] = pval

    # Adjust p-values for each knockout condition across all genes.
    for ko in knockout_conditions:
        genes = list(stats_data.keys())
        pvals = [stats_data[gene].get(f"p_value_{ko.upper()}", np.nan) for gene in genes]
        adj_pvals = multipletests_with_nan(pvals, method="fdr_bh")
        for i, gene in enumerate(genes):
            stats_data[gene][f"adj_p_value_{ko.upper()}"] = adj_pvals[i]

    # Build a DataFrame for statistics.
    stats_rows = []
    for gene, values in stats_data.items():
        row = {"gene_id": gene}
        for ko in sorted([ko.upper() for ko in knockout_conditions]):
            row[f"p_value_{ko}"] = values.get(f"p_value_{ko}", np.nan)
            row[f"adj_p_value_{ko}"] = values.get(f"adj_p_value_{ko}", np.nan)
        stats_rows.append(row)
    stats_df = pd.DataFrame(stats_rows)
    # Reorder columns so that gene_id comes first.
    cols = list(stats_df.columns)
    cols.remove("gene_id")
    stats_df = stats_df[["gene_id"] + cols]
    stats_df.to_csv(args.output_stats, index=False, sep="\t")

if __name__ == "__main__":
    main()
