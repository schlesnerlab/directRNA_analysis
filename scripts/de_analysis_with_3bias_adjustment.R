#!/usr/bin/env Rscript
# DGE (edgeR) and DTU (DEXSeq + stageR) of one KO versus control with the sample-specific 3'-bias
# score as additional covariate (thesis Section 2.4.4). The score is standardised to a z-score (Bz).
#   DGE: edgeR quasi-likelihood GLM, design ~ condition + Bz; the condition coefficient is tested.
#   DTU: DEXSeq, full model ~ sample + exon + Bz:exon + condition:exon against
#        reduced model ~ sample + exon + Bz:exon; stageR at a target overall FDR (default 0.05).
# Input: the wf-transcriptomes sample sheet (columns alias, condition), the 3'-bias scores
# (3bias_metric.py, renamed with rename_3bias_samples.py), the gene counts and the DRIMSeq-filtered
# transcript counts of the wf-transcriptomes run (results_ctl_<KO>/de_analysis/).
# Run in the wf-transcriptomes v1.2.0 container (edgeR, DEXSeq, stageR as used by the workflow).
#
# Usage:
#   Rscript scripts/de_analysis_with_3bias_adjustment.R $ONT_PROJECT_DIR/results_ctl_FMR1/sample_sheet.csv \
#       $ONT_PROJECT_DIR/3biascalculation/3bias.tsv \
#       $ONT_PROJECT_DIR/results_ctl_FMR1/de_analysis/all_gene_counts.tsv \
#       $ONT_PROJECT_DIR/results_ctl_FMR1/de_analysis/filtered_transcript_counts_with_genes.tsv \
#       $ONT_PROJECT_DIR/results_ctl_FMR1/de_3bias
# Afterwards, stageR_ofdr.R is run on the output folder.

suppressMessages({
  library(edgeR)
  library(DEXSeq)
  library(stageR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: Rscript de_analysis_with_3bias_adjustment.R <sample_sheet.csv> <threeprime_bias.tsv> <all_gene_counts.tsv> <filtered_tx_counts.tsv> <out_dir> [ofdr_alpha=0.05]")
}
SAMPLE_SHEET <- args[1]
BIAS_FILE    <- args[2]
GENE_COUNTS  <- args[3]  # raw integer gene counts (one column per sample)
TX_COUNTS    <- args[4]  # filtered transcript counts with columns: gene_id, feature_id, samples...
OUT_DIR      <- args[5]
OFDR_ALPHA   <- ifelse(length(args) >= 6, as.numeric(args[6]), 0.05)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cat("Loading metadata and bias covariate...\n")
coldata <- read.csv(SAMPLE_SHEET, row.names = "alias", sep = ",", stringsAsFactors = FALSE)
coldata$sample_id <- rownames(coldata)
bias <- read.table(BIAS_FILE, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

# Join bias without reordering samples
idx <- match(coldata$sample_id, bias$sample_id)
if (any(is.na(idx))) {
  stop("Some sample_ids in sample_sheet.csv are missing from threeprime_bias.tsv")
}
coldata$threeprime_bias <- bias$threeprime_bias[idx]
coldata$Bz <- as.numeric(scale(coldata$threeprime_bias))

# Factors
if (!"control" %in% unique(coldata$condition)) {
  stop("sample_sheet.csv must contain a 'control' level in 'condition'")
}
coldata$condition <- relevel(factor(coldata$condition), ref = "control")
coldata$sample    <- factor(coldata$sample_id)

# Keep rownames = sample_id for DEXSeq
rownames(coldata) <- coldata$sample_id

#### DGE (edgeR) ####
cat("Running edgeR DGE with bias covariate...\n")
gene_cts <- read.table(GENE_COUNTS, sep = "\t", header = TRUE, check.names = FALSE)
# Expect first column to be gene_id
if (!"gene_id" %in% colnames(gene_cts)) {
  # If first column is unnamed gene id, handle it
  colnames(gene_cts)[1] <- "gene_id"
}
rownames(gene_cts) <- gene_cts$gene_id
gene_cts$gene_id <- NULL

colnames(gene_cts) <- sub("_sum$", "", colnames(gene_cts))

# Ensure same samples/order
if (!all(coldata$sample_id %in% colnames(gene_cts))) {
  stop("Not all sample_id columns from sample_sheet.csv are present in all_gene_counts.tsv")
}
gene_cts <- gene_cts[, coldata$sample_id]

design <- model.matrix(~ condition + Bz, data = coldata)

y <- DGEList(gene_cts)
y <- calcNormFactors(y)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

# Test each condition coefficient vs control (do NOT test Bz here)
cond_cols <- grep("^condition", colnames(design), value = TRUE)
for (cc in cond_cols) {
  cat("  Testing coefficient:", cc, "\n")
  qlf <- glmQLFTest(fit, coef = which(colnames(design) == cc))
  res <- topTags(qlf, n = nrow(y), sort.by = "PValue")[[1]]
  out_file <- file.path(OUT_DIR,
                        paste0("results_dge_", gsub("^condition", "", cc), ".tsv"))
  write.table(as.data.frame(res), file = out_file, sep = "\t", quote = FALSE)
}

#### DTU (DEXSeq) ####
cat("Running DEXSeq DTU with bias covariate...\n")
trs_cts <- read.table(TX_COUNTS, sep = "\t", header = TRUE, check.names = FALSE)
needed <- c("gene_id", "feature_id", coldata$sample_id)
if (!all(needed %in% colnames(trs_cts))) {
  stop("filtered_tx_counts.tsv must contain 'gene_id', 'feature_id', and all sample columns")
}
trs_cts <- trs_cts[, needed]

count.data <- as.matrix(round(trs_cts[, -(1:2)]))
# Alignment checks
if (!identical(colnames(count.data), rownames(coldata))) {
  stop("Column order of counts does not match rownames of coldata (sample_id).")
}

dxd <- DEXSeqDataSet(
  countData = count.data,
  sampleData = coldata,
  design     = ~ sample + exon + Bz:exon + condition:exon,
  featureID  = trs_cts$feature_id,
  groupID    = trs_cts$gene_id
)

dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd)
dxd <- testForDEU(dxd, reducedModel = ~ sample + exon + Bz:exon)
dxd <- estimateExonFoldChanges(dxd, fitExpToVar = "condition")
dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)

# Save DEXSeq tables
dxr_out <- as.data.frame(dxr[, c("featureID", "groupID", "pvalue", "padj")])
dxr_out <- dxr_out[order(dxr_out$pvalue), ]
write.table(dxr_out,
            file = file.path(OUT_DIR, "results_dtu_transcript.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Per-gene q-values (screening stage for stageR)
qval <- perGeneQValue(dxr)
dxr.g <- data.frame(gene = names(qval), qval = as.numeric(qval))
dxr.g <- dxr.g[order(dxr.g$qval), ]
write.table(dxr.g,
            file = file.path(OUT_DIR, "results_dtu_gene.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

#### stageR ####
cat("Running stageR...\n")
pConfirmation <- matrix(dxr$pvalue, ncol = 1)
dimnames(pConfirmation) <- list(dxr$featureID, "transcript")

tx2gene <- as.data.frame(dxr[, c("featureID", "groupID")])
stageRObj <- stageRTx(
  pScreen            = qval,
  pConfirmation      = pConfirmation,
  pScreenAdjusted    = TRUE,
  tx2gene            = tx2gene
)
stageRObj <- stageWiseAdjustment(stageRObj, method = "dtu", alpha = OFDR_ALPHA)
dex.padj <- getAdjustedPValues(stageRObj, order = FALSE, onlySignificantGenes = FALSE)

write.table(dex.padj,
            file = file.path(OUT_DIR, "results_dtu_stageR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("All done.\n")
