#!/bin/bash
# One 3'UTR interval per gene (from the three_prime_utr records of source ensembl_havana; the last record
# of a gene in the GTF, GTF coordinates) and protein-coding genes without these 3'UTRs, the regional
# subsets of the transcriptome-wide modification rates (thesis Section 2.4.6).
# Input: $ONT_PROJECT_DIR/additional_references/Homo_sapiens.GRCh38.112.chr.gtf.gz and
#        $ONT_PROJECT_DIR/protein_coding_genes.bed (chromosome, start, end, gene symbol)
# Output: $ONT_PROJECT_DIR/3UTRs.bed, $ONT_PROJECT_DIR/protein_coding_genes_no3UTR.bed
# Requires awk (GNU awk) and bedtools.
set -euo pipefail

zcat $ONT_PROJECT_DIR/additional_references/Homo_sapiens.GRCh38.112.chr.gtf.gz | 
grep three_prime_utr | 
awk 'BEGIN { FS="\t"; OFS="\t" } 
$0 !~ /^#/ && $2 == "ensembl_havana" { 
    gene_name = "."; 

    # Extract gene_name
    match($9, /gene_name[ \t]*"[ \t]*([^"]+)[ \t]*"/, a); 
    if (a[1] != "") gene_name = a[1];

    # If the gene has been seen before, update its region
    if (gene_name in genes) {
        # Update start to be the minimum of existing start and current start
        if ($4 < genes[gene_name "_start"]) {
            genes[gene_name "_start"] = $4;
        }
        # Update end to be the maximum of existing end and current end
        if ($5 > genes[gene_name "_end"]) {
            genes[gene_name "_end"] = $5;
        }
    } else {
        # If gene is new, store its start and end positions
        genes[gene_name "_start"] = $4;
        genes[gene_name "_end"] = $5;
        chromosomes[gene_name] = "chr" $1;
    }
}

END {
    # Output the combined regions for each gene
    for (gene in genes) {
        if (gene ~ /_start$/) {
            gene_name = substr(gene, 1, length(gene) - 6); # Remove "_start" suffix
            print chromosomes[gene_name], genes[gene_name "_start"], genes[gene_name "_end"], gene_name;
        }
    }
}' > $ONT_PROJECT_DIR/3UTRs.bed

bedtools subtract -a $ONT_PROJECT_DIR/protein_coding_genes.bed -b $ONT_PROJECT_DIR/3UTRs.bed > $ONT_PROJECT_DIR/protein_coding_genes_no3UTR.bed