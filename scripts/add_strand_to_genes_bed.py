#!/usr/bin/env python3
"""
Add the strand of each gene (from the RefSeq annotation, matched by gene symbol) to a 4-column gene BED
file; genes without a match get ".". Used for the strand-specific gene-level modification analysis
(modification_gene_GLM.py; thesis Section 2.4.6).

Usage:
  python scripts/add_strand_to_genes_bed.py $ONT_PROJECT_DIR/protein_coding_genes.bed \
      $ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz $ONT_PROJECT_DIR/protein_coding_genes_with_strand.bed
"""

import sys
import gzip
import re

def usage():
    print(f"Usage: {sys.argv[0]} <input.bed> <input.gtf.gz> <output.bed>")
    sys.exit(1)

if len(sys.argv) != 4:
    usage()

bed_path = sys.argv[1]
gtf_path = sys.argv[2]
out_path = sys.argv[3]

# 1) Build a mapping: gene symbol -> strand
gene2strand = {}

# Regex for the gene "<symbol>" attribute in the 9th column
pattern = re.compile(r'gene\s*"([^"]+)"')

# Open gzipped GTF
with gzip.open(gtf_path, mode='rt', encoding='utf-8') as gtf_in:
    for line in gtf_in:
        # Skip comments
        if line.startswith('#'):
            continue

        fields = line.strip().split('\t')
        if len(fields) < 9:
            continue

        # We only look at lines where feature is "gene" 
        # (adjust if you want transcript-level or other features).
        ftype = fields[2]
        if ftype != 'gene':
            continue

        strand = fields[6]
        attrs = fields[8]

        # Extract the gene symbol
        m = pattern.search(attrs)
        if not m:
            continue

        gname = m.group(1)

        # Several records of the same gene: the last one is kept
        gene2strand[gname] = strand

# 2) Read the BED, match the gene symbol, and write output
with open(bed_path, 'r') as bed_in, open(out_path, 'w') as bed_out:
    for line in bed_in:
        if not line.strip():
            continue  # skip empty lines

        chrom, start, end, gene_name = line.strip().split('\t')
        
        # Lookup the strand in the dictionary
        strand = gene2strand.get(gene_name, ".")

        # Write out a 5-column BED
        # If not found in GTF, a '.' is used instead.
        bed_out.write(f"{chrom}\t{start}\t{end}\t{gene_name}\t{strand}\n")
