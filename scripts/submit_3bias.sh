#!/bin/bash
#SBATCH --job-name=3bias
#SBATCH --nodes=1
#SBATCH --cpus-per-task=5
#SBATCH --time=05:00:00
#SBATCH --mem=20000M
#SBATCH --output=job_output_%j.out
#SBATCH --error=job_output_%j.err
# (resources as used for the thesis; add partition/account for your cluster)

# Per-gene exon read counts in the 5' and 3' halves of each gene and their log2 ratio for every
# replicate, compared between each KO and the controls (3bias_calc.py; thesis Section 2.4.4).
# Input in $ONT_PROJECT_DIR/3biascalculation/: exons.bed (create_exon_file.py) and input.csv
# (columns bam_file, condition, replicate; one row per genome-aligned BAM, conditions control,
# fmr1, fxr1, fxr2). Output there: fold_changes.tsv and stats.tsv.
# Requires the variables of config.sh and the environment of conda_ont.yaml.
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)

cd "$ONT_PROJECT_DIR/3biascalculation"
python "$script_dir/3bias_calc.py" --bed exons.bed --bam_list input.csv \
    --output_fc fold_changes.tsv --output_stats stats.tsv
