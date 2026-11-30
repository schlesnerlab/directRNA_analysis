#!/bin/bash
# Library size of every replicate: read count of the genome-aligned BAM with samtools view -c
# (thesis Section 2.4.3; Table 14). The same count is passed to iread as -t (loop_iread.sh).
# Input: $ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod/barcode<NN>/<sample>_sorted.bam
# Output: $ONT_OUTPUT_DIR/library_sizes.tsv (sample, condition, n_reads); the mean per condition is
#         printed.
# Requires samtools and the variables of config.sh.
set -euo pipefail

out="$ONT_OUTPUT_DIR/library_sizes.tsv"
mkdir -p "$ONT_OUTPUT_DIR"
printf "sample\tcondition\tn_reads\n" > "$out"

for bam in "$ONT_PROJECT_DIR"/aligned_to_genome_bams_w_mod/barcode*/*_sorted.bam; do
    sample=$(basename "$bam" _sorted.bam)
    printf "%s\t%s\t%s\n" "$sample" "${sample%%_*}" "$(samtools view -c "$bam")" >> "$out"
done

echo "Wrote $out"
awk -F'\t' 'NR > 1 { sum[$2] += $3; n[$2]++ }
    END { for (c in sum) printf "mean %s: %.0f\n", c, sum[c] / n[c] }' "$out" | sort
