#!/bin/bash
#SBATCH --job-name=realign_pileup
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --time=16:00:00
#SBATCH --mem=40000M
#SBATCH --output=job_output_%j.out
#SBATCH --error=job_output_%j.err
# (resources as used for the thesis; add partition/account for your cluster)

# Spliced alignment of one replicate's reads to the GRCh38.p14 genome with minimap2 (-y keeps the
# base-modification tags), sorting and indexing with samtools, and the modification pileup with
# modkit (--filter-threshold 0.9) (thesis Section 2.4.3). The sorted BAMs are the input of all
# genome-based analyses (DEXSeq exon usage, 3'-bias, intron retention, Sashimi plots), the bed files
# that of the modification analyses.
#
# Usage: realign_sort_index_pileup.sh <reads.fastq.gz> <bam_dir> <bed_dir> <genome.fna.gz>
# Output: <bam_dir>/<sample>_sorted.bam(.bai), <bed_dir>/<sample>.bed
# Requires minimap2 (2.28), samtools and modkit (0.3.2) on the PATH.
set -euo pipefail

reads=$1
bam_dir=$2
bed_dir=$3
genome=$4
sample=$(basename "$reads")
sample=${sample%%.fastq*}
mkdir -p "$bam_dir" "$bed_dir"

minimap2 -t 8 -ax splice -uf -k 14 -y "$genome" "$reads" | samtools view -Sb > "${bam_dir}/${sample}.bam"
samtools sort -@ 8 -o "${bam_dir}/${sample}_sorted.bam" "${bam_dir}/${sample}.bam"
samtools index -@ 8 -o "${bam_dir}/${sample}_sorted.bam.bai" "${bam_dir}/${sample}_sorted.bam"
rm "${bam_dir}/${sample}.bam"
modkit pileup "${bam_dir}/${sample}_sorted.bam" "${bed_dir}/${sample}.bed" --threads 8 --filter-threshold 0.9
