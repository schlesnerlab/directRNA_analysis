#!/usr/bin/env python3
"""
Exon BED file for the 3'-bias calculation (3bias_calc.py; thesis Section 2.4.4).

Usage:
  python scripts/create_exon_file.py --gtf $ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz \
      --out $ONT_PROJECT_DIR/3biascalculation/exons.bed
"""
import argparse
import gzip
import re

def parse_attributes(attr_str):
    """
    Parse the attribute column of a GTF line.
    Expected format example: gene_id "DDX11L1"; transcript_id "NR_046018.2"; exon_number "1";
    Returns a dictionary with keys (e.g., gene_id, transcript_id, exon_number) and their values.
    """
    attrs = {}
    for field in attr_str.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        m = re.match(r'(\S+)\s+"([^"]+)"', field)
        if m:
            key, value = m.groups()
            attrs[key] = value
    return attrs

def main():
    parser = argparse.ArgumentParser(
        description=("Generate a BED file from a gzipped GTF file. "
                     "Only rows with 'BestRefSeq' in column 2 and 'exon' in column 3 are processed. "
                     "For duplicate gene_id and exon_number, choose the entry with tag 'MANE Select' or 'RefSeq Select'. "
                     "Output columns: Chromosome, Start, End, exon_number, gene_id, transcript_id, max_exon_number, strand.")
    )
    parser.add_argument("--gtf", required=True, help="Input GTF.gz file")
    parser.add_argument("--out", required=True, help="Output BED file")
    args = parser.parse_args()

    # Use a dictionary keyed by (gene_id, exon_number)
    exon_dict = {}
    
    with gzip.open(args.gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            # Filter for BestRefSeq source and exon feature.
            if parts[1] != "BestRefSeq" or parts[2] != "exon":
                continue

            chrom = parts[0]
            start = parts[3]   # GTF coordinates as they are
            end = parts[4]
            strand = parts[6]
            attr_str = parts[8]

            attrs = parse_attributes(attr_str)
            gene_id = attrs.get("gene_id", "")
            transcript_id = attrs.get("transcript_id", "")
            exon_number_str = attrs.get("exon_number", "")
            tag = attrs.get("tag", "")

            # Skip if required attributes are missing.
            if not (gene_id and transcript_id and exon_number_str):
                continue
            try:
                exon_number = int(exon_number_str)
            except ValueError:
                continue

            key = (gene_id, exon_number)
            new_row = {
                "chrom": chrom,
                "start": start,
                "end": end,
                "exon_number": exon_number,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "strand": strand,
                "tag": tag
            }
            # If duplicate exists, choose the one with "MANE Select" or "RefSeq Select"
            if key in exon_dict:
                current_tag = exon_dict[key]["tag"]
                new_has_select = ("MANE Select" in tag) or ("RefSeq Select" in tag)
                current_has_select = ("MANE Select" in current_tag) or ("RefSeq Select" in current_tag)
                # Replace only if the new row has one of the desired tags and the current one doesn't.
                if new_has_select and not current_has_select:
                    exon_dict[key] = new_row
            else:
                exon_dict[key] = new_row

    # Now compute the max exon number per gene.
    max_exon_per_gene = {}
    for (gene_id, exon_number), row in exon_dict.items():
        if gene_id in max_exon_per_gene:
            if exon_number > max_exon_per_gene[gene_id]:
                max_exon_per_gene[gene_id] = exon_number
        else:
            max_exon_per_gene[gene_id] = exon_number

    # Write the output file.
    with open(args.out, "w") as out_f:
        header = "\t".join(["Chromosome", "Start", "End", "exon_number", "gene_id", "transcript_id", "max_exon_number", "strand"])
        out_f.write(header + "\n")
        # Sorted by gene_id and exon_number
        for key in sorted(exon_dict.keys(), key=lambda x: (x[0], x[1])):
            row = exon_dict[key]
            gene_id = row["gene_id"]
            max_exon = max_exon_per_gene.get(gene_id, row["exon_number"])
            out_line = "\t".join([
                row["chrom"],
                row["start"],
                row["end"],
                str(row["exon_number"]),
                gene_id,
                row["transcript_id"],
                str(max_exon),
                row["strand"]
            ])
            out_f.write(out_line + "\n")

if __name__ == "__main__":
    main()
