# Differential modification analysis with DSS (thesis Section 2.4.6), called by Snakefile_modification
# in the container of containers/dss.def.
# For each modification, KO and strand, a BSseq object is built from the four control and four KO
# DSS input files (dss_prepare_input.py) and tested with DMLtest (no smoothing). Written per
# modification, KO and strand:
#   <output_raw_data><ko>_<modification>_<strand>.bed      DMLtest result
#   <output_dir><modification>_<ko>_<strand>.dml_all.tsv  callDML, all loci (delta = 0, p.threshold = 1)
#   <output_dir><modification>_<ko>_<strand>.dml.tsv      callDML, p.threshold = 0.05
#   <output_dir><modification>_<ko>_<strand>.dmr.tsv      callDMR, p.threshold = 0.05
# Usage: Rscript dss.R <modifications, comma-separated> <dss_input_prefix> <output_dir/> <output_raw_data/>

library(DSS)
require(bsseq)
require(data.table)

args <- commandArgs(trailingOnly = TRUE)

modifications_str <- args[1]
# Use strsplit to split the string into a list
modifications_list <- strsplit(modifications_str, split = ",")
# Since strsplit returns a list, extract the first element to get the vector
modifications <- modifications_list[[1]]

input_dir <- args[2]
output_dir <- args[3]
output_dir_raw <- args[4]

kos <- c("fmr1", "fxr1", "fxr2")
strand <- c("plus", "minus")

ctl <- c("ctl_X30724", "ctl_X30728", "ctl_X30732", "ctl_X30736")
fmr1 <- c("fmr1_X30725", "fmr1_X30729", "fmr1_X30733", "fmr1_X30737")
fxr1 <- c("fxr1_X30726", "fxr1_X30730", "fxr1_X30734", "fxr1_X30738")
fxr2 <- c("fxr2_X30727", "fxr2_X30731", "fxr2_X30735", "fxr2_X30739")

for (modification in modifications) {
    # Import data and create input structure
    for (ko in kos) {

        if (ko == "fmr1") {
                important_list <- fmr1
            } else if (ko == "fxr1") {
                important_list <- fxr1
            } else if (ko == "fxr2") {
                important_list <- fxr2
        }

        for (plus_minus in strand) {
            
            error_occurred <- FALSE

            tryCatch({

                BSobj <- makeBSseqData( 
                    list(
                        fread(paste0(input_dir,'_',modification,"/",ctl[1],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",ctl[2],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",ctl[3],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",ctl[4],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",important_list[1],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",important_list[2],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",important_list[3],"_",plus_minus,".bed"), sep = '\t', header = T),
                        fread(paste0(input_dir,'_',modification,"/",important_list[4],"_",plus_minus,".bed"), sep = '\t', header = T)
                    ), c("C1", "C2", "C3", "C4", "KO1", "KO2", "KO3", "KO4")
                )




                # DML testing
                dmlTest = DMLtest(BSobj, 
                    group1=c("C1", "C2", "C3", "C4"), 
                    group2=c("KO1", "KO2", "KO3", "KO4"),
                    ncores=10,)

                # DMLtest result
                write.table(dmlTest, file = paste0(output_dir_raw,ko,"_",modification,"_",plus_minus,".bed"), sep = "\t", row.names = FALSE, quote = FALSE)

                # Compute DMLs
                dmls = callDML(dmlTest,
                    p.threshold=0.05)
                dmls_all = callDML(dmlTest, 
                    delta = 0,           # No minimum difference threshold
                    p.threshold = 1) 
                # Compute DMRs (DSS defaults otherwise)
                dmrs = callDMR(dmlTest,
                    p.threshold=0.05)
                # Write output files

                write.table(dmls, paste0(output_dir,modification,'_',ko,'_',plus_minus,'.dml.tsv'), sep='\t', quote=F, col.names=T, row.names=F)
                write.table(dmls_all, paste0(output_dir,modification,'_',ko,'_',plus_minus,'.dml_all.tsv'), sep='\t', quote=F, col.names=T, row.names=F)
                write.table(dmrs, paste0(output_dir,modification,'_',ko,'_',plus_minus,'.dmr.tsv'), sep='\t', quote=F, col.names=T, row.names=F)
            }, error = function(e) {
                # Set the error flag
                error_occurred <<- TRUE
                # Print the error message
                message("Error: ", e$message, "\n", "Error in ", modification, " ", ko, " ", plus_minus, " - skipping to the next")
            })

            # Check if an error occurred and skip to the next iteration
            if (error_occurred) {
                next
            }
        }
    }

}