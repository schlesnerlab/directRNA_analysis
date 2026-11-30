#!/usr/bin/bash
# Intron retention with iread (thesis Section 2.4.5) for every genome-aligned BAM
# ($ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod/barcode<NN>/*_sorted.bam): -q 30 (minimum mapping
# quality), -t the read count of the BAM (samtools view -c), default iread thresholds.
# Introns: $ONT_PROJECT_DIR/intron_retention/introns.bed (get_introns_bed.sh).
# Output: $ONT_PROJECT_DIR/intron_retention/iread/<sample>_sorted.ir.txt
# Requires samtools, iread ($IREAD) and the variables of config.sh.
set -euo pipefail

BASE_DIR="$ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod"
WORK_DIR="$ONT_PROJECT_DIR/intron_retention"
cd "$WORK_DIR"

for folder in "$BASE_DIR"/*/; do
    folder_name=$(basename "$folder")
    for bam_file in "$folder"*.bam; do
        if [ -e "$bam_file" ]; then
            file_name=$(basename "$bam_file")
            echo "Folder: $folder_name, File: $file_name"
            count=$(samtools view -c "$bam_file")
            echo "Count: $count"
            # -q: minimum mapping quality (MAPQ), -s and -k: threads
            "$IREAD" "$bam_file" introns.bed -o ./iread -t "$count" -q 30 -s 7 -k 7
        fi
    done
done
