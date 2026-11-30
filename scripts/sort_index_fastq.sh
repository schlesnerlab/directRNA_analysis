#!/bin/bash
#SBATCH --job-name=sort_index_fastq
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --time=16:00:00
#SBATCH --mem=40000M
#SBATCH --output=job_output_%j.out
#SBATCH --error=job_output_%j.err
# (resources as used for the thesis; add partition/account for your cluster)

# Sort and index one Dorado BAM with samtools and export its reads, including the base-modification
# tags (MM/ML), as FASTQ for wf-transcriptomes and the genome alignment (thesis Section 2.4.3).
#
# Usage: sort_index_fastq.sh <dorado.bam>
# Output (next to the input): <replicate>_sorted.bam(.bai) and <replicate>.fastq.gz; the unsorted
# BAM is removed. Requires samtools on the PATH.
set -euo pipefail

replicate=$(basename "$1" .bam)
dir=$(dirname "$1")
samtools sort -@ 8 -o "${dir}/${replicate}_sorted.bam" "${dir}/${replicate}.bam"
samtools index -@ 8 -o "${dir}/${replicate}_sorted.bam.bai" "${dir}/${replicate}_sorted.bam"
rm "${dir}/${replicate}.bam"
samtools fastq -@ 8 -T "*" "${dir}/${replicate}_sorted.bam" > "${dir}/${replicate}.fastq"
gzip "${dir}/${replicate}.fastq"
