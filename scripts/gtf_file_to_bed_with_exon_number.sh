#!/bin/bash
# Exon numbering of the BestRefSeq transcripts (chromosome, start, end, exon number, gene, transcript,
# number of exons of the transcript, strand), used to place exons and loci within their transcripts
# (thesis Sections 2.4.4 and 2.4.6).
# Input: $ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz
# Output: $ONT_PROJECT_DIR/additional_references/NCBI_exons.bed
set -euo pipefail

input_file="$ONT_PROJECT_DIR/additional_references/NCBI.gtf.gz"

# Process the GTF file
zcat $input_file | awk -F'\t' '
    BEGIN { OFS="\t" }
    {
        # Skip lines starting with #
        if ($0 ~ /^#/) next

        # Trim whitespace from the second and third columns
        gsub(/^[ \t]+|[ \t]+$/, "", $2)
        gsub(/^[ \t]+|[ \t]+$/, "", $3)

        # Check if the second column starts with "BestRefSeq" and third column is "exon"
        if ($2 ~ /^BestRefSeq/ && $3 == "exon") {
            # Initialize exon_number, gene_id, transcript_id as empty
            exon_number = ""
            gene_id = ""
            transcript_id = ""

            # Split the ninth column by semicolon
            n = split($9, attrs, ";")
            for (i = 1; i <= n; i++) {
                # Trim leading and trailing whitespace
                gsub(/^[ \t]+|[ \t]+$/, "", attrs[i])

                # Extract exon_number
                if (attrs[i] ~ /^exon_number[ \t]+/) {
                    match(attrs[i], /exon_number[ \t]+"([^"]+)"/, arr)
                    exon_number = arr[1]
                }

                # Extract gene_id
                if (attrs[i] ~ /^gene_id[ \t]+/) {
                    match(attrs[i], /gene_id[ \t]+"([^"]+)"/, arr)
                    gene_id = arr[1]
                }

                # Extract transcript_id
                if (attrs[i] ~ /^transcript_id[ \t]+/) {
                    match(attrs[i], /transcript_id[ \t]+"([^"]+)"/, arr)
                    transcript_id = arr[1]
                }
            }

            # Only proceed if exon_number, gene_id, and transcript_id were found
            if (exon_number != "" && gene_id != "" && transcript_id != "") {
                # Convert exon_number to numeric for comparison
                exon_num = exon_number + 0

                # Update maximum exon_number for the transcript_id
                if (transcript_id in max_exon) {
                    if (exon_num > max_exon[transcript_id]) {
                        max_exon[transcript_id] = exon_num
                    }
                } else {
                    max_exon[transcript_id] = exon_num
                }

                # Store line data including the strand ($7)
                line_num = NR
                line_data[line_num] = $1 "\t" $4 "\t" $5 "\t" exon_number "\t" gene_id "\t" transcript_id "\t" $7
            }
        }
    }
    END {
        # Print header with 'strand' as the last column
        print "Chromosome", "Start", "End", "exon_number", "gene_id", "transcript_id", "max_exon_number", "strand"

        # Iterate through stored lines and print with max exon_number per transcript_id
        for (i = 1; i <= NR; i++) {
            if (line_data[i] != "") {
                split(line_data[i], fields, "\t")
                # fields[6] is transcript_id, fields[7] is strand
                print fields[1], fields[2], fields[3], fields[4], fields[5], fields[6], max_exon[fields[6]], fields[7]
            }
        }
    }
' > "$ONT_PROJECT_DIR/additional_references/NCBI_exons.bed"
