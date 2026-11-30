#!/bin/bash
# Sashimi plots of HSP90AB1 (NC_000006.12:44246166-44253888) with ggsashimi for every genome-aligned
# BAM (thesis Section 2.4.5; Figure S5). Junctions are drawn if supported by at least 10 reads (-M 10).
# Output: $ONT_PROJECT_DIR/intron_retention/sashimi_plots_HSP90AB1_min_10_reads/<sample>_sorted.bam.pdf
# Run inside the ggsashimi container (submit_sashimi.sh).
set -euo pipefail

BASE_DIR="$ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod"
OUT_DIR="$ONT_PROJECT_DIR/intron_retention/sashimi_plots_HSP90AB1_min_10_reads"
mkdir -p "$OUT_DIR"

for folder in "$BASE_DIR"/*/; do
    for bam_file in "$folder"*.bam; do
        if [ -e "$bam_file" ]; then
            file_name=$(basename "$bam_file")
            echo "Processing $bam_file"
            python "$GGSASHIMI" -b "$bam_file" -M 10 -c NC_000006.12:44246166-44253888 -o "$OUT_DIR/$file_name"
        fi
    done
done
