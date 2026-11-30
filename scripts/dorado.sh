#!/bin/bash
#SBATCH --job-name=dorado
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --time=48:00:00
#SBATCH --mem=100000M
#SBATCH --gres=gpu:1
#SBATCH --output=job_output_%j.out
#SBATCH --error=job_output_%j.err
# (resources as used for the thesis; add partition/account for your cluster)

# Basecalling with Dorado (thesis Section 2.4.3): super-accuracy RNA004 model with the m5C,
# inosine_m6A and pseU modification models, aligned to the reference during basecalling.
# Called by submit_dorado.sh; needs a GPU.
#
# Usage: dorado.sh <dorado> <pod5_dir> <models_dir> <reference.fasta> <bam_dir> <condition> <replicate>
# Output: <bam_dir>/<condition>/<replicate>.bam
set -euo pipefail

mkdir -p "$5/$6"
"$1" basecaller sup,m5C,inosine_m6A,pseU "$2" --models-directory "$3" --reference "$4" > "$5/$6/$7.bam"
