#!/bin/bash
# Submit sort_index_fastq.sh for every Dorado BAM in $ONT_PROJECT_DIR/aligned_to_genome/<condition>/.
# Requires the variables of config.sh (source config.sh).
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)

for file in "$ONT_PROJECT_DIR"/aligned_to_genome/*/*.bam; do
    sbatch "$script_dir/sort_index_fastq.sh" "$file"
done
