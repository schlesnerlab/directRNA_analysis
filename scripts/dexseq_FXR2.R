# Differential exon usage of FXR2 KO versus control with DEXSeq on the genome-aligned BAM files
# (thesis Section 2.4.4). Exonic parts from the RefSeq annotation (exonicParts, linked to a single gene
# only), strand-specific single-end counting with summarizeOverlaps (inter.feature = FALSE),
# design ~ sample + exon + condition:exon.
# Run in the container of containers/dexseq.def (R 4.3.0, Bioconductor 3.18):
#   Rscript scripts/dexseq_FXR2.R
# Output: $ONT_PROJECT_DIR/results_ctl_FXR2/DEXSeq_results.tsv (used by dexseq_downstream.ipynb)

library(DEXSeq)
library(GenomicFeatures)  # makeTxDbFromGFF() and exonicParts()
library(Rsamtools)
library(GenomicAlignments)

# Project folder (see config.sh)
project_dir <- Sys.getenv("ONT_PROJECT_DIR")
if (project_dir == "") stop("ONT_PROJECT_DIR is not set (source config.sh)")


txdb = makeTxDbFromGFF(file.path(project_dir, "additional_references/NCBI.gtf.gz"))

flattenedAnnotation = exonicParts( txdb, linked.to.single.gene.only=TRUE )
names(flattenedAnnotation) = sprintf("%s:E%0.3d", flattenedAnnotation$gene_id, flattenedAnnotation$exonic_part)


bamFiles = c( file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode01/ctl_X30724_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode02/ctl_X30728_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode03/ctl_X30732_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode04/ctl_X30736_sorted.bam"),
              file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode13/fxr2_X30727_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode14/fxr2_X30731_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode15/fxr2_X30735_sorted.bam"), file.path(project_dir, "aligned_to_genome_bams_w_mod/barcode16/fxr2_X30739_sorted.bam"))
bamFiles = BamFileList( bamFiles )
se = summarizeOverlaps(
    flattenedAnnotation, BamFileList(bamFiles), singleEnd=TRUE,
    ignore.strand=FALSE, inter.feature=FALSE )

colData(se)$sample = factor(c("ctl_X30724", "ctl_X30728", "ctl_X30732", "ctl_X30736", "fxr2_X30727", "fxr2_X30731", "fxr2_X30735", "fxr2_X30739"))
colData(se)$condition = factor(c("control", "control","control", "control","FXR2-KO", "FXR2-KO", "FXR2-KO", "FXR2-KO"))
colData(se)$libType = factor(c("single-end", "single-end","single-end","single-end","single-end","single-end","single-end","single-end"))
dxd = DEXSeqDataSetFromSE( se, design= ~ sample + exon + condition:exon )

dxd = estimateSizeFactors( dxd )
dxd = estimateDispersions( dxd )
dxd = testForDEU( dxd )
dxd = estimateExonFoldChanges( dxd, fitExpToVar="condition")
dxr = DEXSeqResults( dxd )

# Convert dxr to data frame
results_df <- as.data.frame(dxr)

# Identify columns that are of type 'list'
list_cols <- sapply(results_df, is.list)
list_col_names <- names(results_df)[list_cols]

for (col_name in list_col_names) {
  # Extract the column
  col <- results_df[[col_name]]
  
  # Convert each element in the column
  new_col <- sapply(col, function(element) {
    if (is.null(element) || length(element) == 0) {
      NA  # Handle NULL or empty elements
    } else if (length(element) == 1) {
      as.character(element)
    } else {
      # Concatenate multiple elements with a semicolon
      paste(as.character(element), collapse = ";")
    }
  })
  
  # Assign the processed column back to the data frame
  results_df[[col_name]] <- new_col
}

# Write the cleaned data frame to a TSV file
write.table(
  results_df,
  file = file.path(project_dir, "results_ctl_FXR2/DEXSeq_results.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
