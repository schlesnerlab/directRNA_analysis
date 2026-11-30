#!/bin/bash
# Submit one Dorado basecalling job (dorado.sh) per replicate.
# Input: $ONT_POD5_DIR/<condition>-*/pod5/<replicate>/ (POD5 files)
# Output: $ONT_PROJECT_DIR/aligned_to_genome/<condition>/<replicate>.bam
# Requires the variables of config.sh (source config.sh). Sorting and indexing are done
# separately (sort_index_fastq.sh), so that the GPU jobs only run the basecaller.
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
bam_path="$ONT_PROJECT_DIR/aligned_to_genome"

for dir in "$ONT_POD5_DIR"/*/; do
    dirname=$(basename "$dir")
    condition="${dirname%%-*}"
    for folder in "$dir"pod5/*; do
        replicate=$(basename "$folder")
        sbatch "$script_dir/dorado.sh" "$DORADO" "$folder" "$DORADO_MODELS" "$DORADO_REFERENCE" \
            "$bam_path" "$condition" "$replicate"
    done
done
