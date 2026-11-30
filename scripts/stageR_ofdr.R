#!/usr/bin/env Rscript
# Stage-wise adjustment (stageR) of the DEXSeq differential transcript usage results at a target
# overall FDR (OFDR) of 0.05 (thesis Section 2.4.4).
#
# Input: a DE results folder with the DEXSeq per-gene q-values (results_dtu_gene.tsv, screening
# stage) and per-transcript p-values (results_dtu_transcript.tsv, confirmation stage), as written by
# wf-transcriptomes (results_ctl_<KO>/de_analysis/) and by de_analysis_with_3bias_adjustment.R
# (results_ctl_<KO>/de_3bias/).
# Output: <de_dir>/results_dtu_stageR_ofdr05.tsv (stageR-adjusted gene and transcript p-values).
#
# Usage: Rscript stageR_ofdr.R <de_dir> [alpha=0.05]
# Run in the wf-transcriptomes v1.2.0 container (stageR 1.16.0), e.g.
#   for ko in FMR1 FXR1 FXR2; do for m in de_analysis de_3bias; do
#     Rscript scripts/stageR_ofdr.R "$ONT_PROJECT_DIR/results_ctl_$ko/$m"; done; done

suppressMessages(library(stageR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript stageR_ofdr.R <de_dir> [alpha=0.05]")
de_dir <- args[1]
alpha <- ifelse(length(args) >= 2, as.numeric(args[2]), 0.05)

genes <- read.table(file.path(de_dir, "results_dtu_gene.tsv"), header = TRUE, sep = "\t")
tx <- read.table(file.path(de_dir, "results_dtu_transcript.tsv"), header = TRUE, sep = "\t")

pScreen <- setNames(genes$qval, genes$gene)
pConfirmation <- matrix(tx$pvalue, ncol = 1, dimnames = list(tx$featureID, "transcript"))
tx2gene <- data.frame(featureID = tx$featureID, groupID = tx$groupID)

stageRObj <- stageRTx(pScreen = pScreen, pConfirmation = pConfirmation,
                      pScreenAdjusted = TRUE, tx2gene = tx2gene)
stageRObj <- stageWiseAdjustment(stageRObj, method = "dtu", alpha = alpha)
dex.padj <- getAdjustedPValues(stageRObj, order = FALSE, onlySignificantGenes = FALSE)

out <- file.path(de_dir, sprintf("results_dtu_stageR_ofdr%02d.tsv", round(alpha * 100)))
write.table(dex.padj, file = out, sep = "\t")
cat("Wrote", out, "\n")
