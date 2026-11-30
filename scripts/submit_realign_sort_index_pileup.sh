#!/bin/bash
# Submit realign_sort_index_pileup.sh for every replicate.
# Input: $ONT_PROJECT_DIR/fastq/barcode<NN>/<sample>.fastq.gz (sorted into barcode folders by
#        submit_wf_transcriptome.sh) and $ONT_PROJECT_DIR/additional_references/NCBI.fna.gz
# Output: $ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod/barcode<NN>/<sample>_sorted.bam and
#         $ONT_PROJECT_DIR/dorado_modification/modification_pileup_beds_with_threshold/<sample>.bed
# Requires the variables of config.sh (source config.sh).
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
genome="$ONT_PROJECT_DIR/additional_references/NCBI.fna.gz"
bed_dir="$ONT_PROJECT_DIR/dorado_modification/modification_pileup_beds_with_threshold"

for reads in "$ONT_PROJECT_DIR"/fastq/barcode*/*.fastq.gz; do
    barcode=$(basename "$(dirname "$reads")")
    sbatch "$script_dir/realign_sort_index_pileup.sh" "$reads" \
        "$ONT_PROJECT_DIR/aligned_to_genome_bams_w_mod/$barcode" "$bed_dir" "$genome"
done
