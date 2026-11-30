#!/bin/bash
# Differential gene expression and transcript usage with epi2me-labs/wf-transcriptomes v1.2.0
# (thesis Section 2.4.4; software of the workflow: Table S3), one run per KO against the shared controls.
#
# The FASTQ files written by sort_index_fastq.sh ($ONT_PROJECT_DIR/aligned_to_genome/<group>/) are
# moved into one barcode folder per replicate ($ONT_PROJECT_DIR/fastq/barcode<NN>/), the input layout
# of the workflow. Reference files in $ONT_PROJECT_DIR/additional_references/: NCBI_rna.fna.gz
# (RefSeq transcript sequences) and NCBI.gtf.gz (RefSeq annotation).
#
# Usage: bash submit_wf_transcriptome.sh [extra Nextflow options, e.g. -c cluster.config]
# Output: $ONT_PROJECT_DIR/results_ctl_<KO>/ (de_analysis/ with the DGE and DTU results)
# Requires Nextflow (23.04.4), Singularity/Apptainer and the variables of config.sh.
set -euo pipefail

SOURCE_DIR="$ONT_PROJECT_DIR/aligned_to_genome"
TARGET_DIR="$ONT_PROJECT_DIR/fastq"
REF_DIR="$ONT_PROJECT_DIR/additional_references"

# Map each group to a set of barcodes
declare -A group_barcodes=(
  [control]="01 02 03 04"
  [FMR1]="05 06 07 08"
  [FXR1]="09 10 11 12"
  [FXR2]="13 14 15 16"
)

for group in control FMR1 FXR1 FXR2; do
  [ -d "$SOURCE_DIR/$group" ] || continue
  i=0
  for fq in "$SOURCE_DIR/$group"/*.fastq.gz; do
    [ -e "$fq" ] || continue
    read -ra barcodes <<< "${group_barcodes[$group]}"
    bc="${barcodes[$((i % ${#barcodes[@]}))]}"
    mkdir -p "$TARGET_DIR/barcode$bc"
    mv "$fq" "$TARGET_DIR/barcode$bc/"
    ((i++)) || true
  done
done

declare -A ko_barcodes=( [FMR1]="05 06 07 08" [FXR1]="09 10 11 12" [FXR2]="13 14 15 16" )

for ko in FMR1 FXR1 FXR2; do
  out_dir="$ONT_PROJECT_DIR/results_ctl_$ko"
  mkdir -p "$out_dir"
  sample_sheet="$out_dir/sample_sheet.csv"
  ko_lower=$(echo "$ko" | tr '[:upper:]' '[:lower:]')
  {
    echo "barcode,sample_id,alias,condition"
    for n in 1 2 3 4; do echo "barcode0$n,ctl$n,ctl$n,control"; done
    n=1
    for bc in ${ko_barcodes[$ko]}; do echo "barcode$bc,${ko_lower}_$n,${ko_lower}_$n,treated"; n=$((n + 1)); done
  } > "$sample_sheet"

  nextflow run epi2me-labs/wf-transcriptomes -r v1.2.0 \
      --fastq "$TARGET_DIR" \
      --de_analysis \
      --transcriptome_source precomputed \
      --ref_transcriptome "$REF_DIR/NCBI_rna.fna.gz" \
      --ref_annotation "$REF_DIR/NCBI.gtf.gz" \
      --direct_rna True \
      -profile singularity \
      --out_dir "$out_dir" \
      --sample_sheet "$sample_sheet" \
      --minimap2_index_opts '-k 14' \
      --minimap2_opts '-uf -y' \
      "$@"
done
