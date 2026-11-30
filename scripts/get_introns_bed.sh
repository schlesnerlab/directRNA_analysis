#!/bin/bash
# Intron coordinates for iread (thesis Section 2.4.5): all annotated exons of the RefSeq annotation are
# subtracted from the gene spans with bedtools subtract.
# Input: $ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz; output: $ONT_PROJECT_DIR/intron_retention/introns.bed
# Requires awk, bedtools and the variables of config.sh.
set -euo pipefail
mkdir -p "$ONT_PROJECT_DIR/intron_retention"
cd "$ONT_PROJECT_DIR/intron_retention"

# Define input GTF file
GTF_FILE_gz="$ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz"
GTF_FILE="NCBI.gtf"
zcat $GTF_FILE_gz > $GTF_FILE
OUTPUT_INTRONS="introns.bed"

# 1. Extract exons and keep transcript info
awk '$3 == "exon"' $GTF_FILE | bedtools sort -i - > exons.bed

# 2. Extract genes with gene_id and convert to BED format
awk '$3 == "gene"' $GTF_FILE | \
awk -F'\t' '{
    match($9, /gene_id "([^"]+)"/, name);   # Extract gene_id
    if (name[1] != "") gene=name[1]; else gene="NA";  # If gene_id is missing, set NA
    print $1, $4, $5, gene, ".", $7  # Output BED format
}' OFS='\t' | bedtools sort -i - > genes.bed

# 3. Subtract exons from genes to get introns
bedtools subtract -a genes.bed -b exons.bed | \
awk -F'\t' '{print $1, $2, $3, $4, $3-$2}' OFS='\t' > $OUTPUT_INTRONS

# Cleanup intermediate files
rm genes.bed exons.bed $GTF_FILE

echo "Introns saved in: $OUTPUT_INTRONS"
