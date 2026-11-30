# Paths used by all scripts of this repository. Edit, then load before running any step:
#   source config.sh

# Project folder: all intermediate files and results are written below it (layout: see README.md).
# The reference files are expected in $ONT_PROJECT_DIR/additional_references/.
export ONT_PROJECT_DIR=/path/to/ont_project
# Figures and tables
export ONT_OUTPUT_DIR="$ONT_PROJECT_DIR/figures_and_tables"

# Raw data: one folder per condition (<condition>-...), each with pod5/<replicate>/ subfolders
export ONT_POD5_DIR=/path/to/pod5

# Dorado 0.8.0 executable, folder with the downloaded models (rna004_130bps_sup@v5.1.0 and its m5C@v1,
# inosine_m6A@v1 and pseU@v1 modification models) and reference FASTA for --reference
export DORADO=/path/to/dorado-0.8.0-linux-x64/bin/dorado
export DORADO_MODELS=/path/to/dorado_models
export DORADO_REFERENCE=/path/to/reference.fasta

# iread 0.8.9 (iread.py) and ggsashimi 1.1.5 (ggsashimi.py and its container image)
export IREAD=/path/to/iread/iread.py
export GGSASHIMI=/path/to/ggsashimi.py
export GGSASHIMI_SIF=/path/to/ggsashimi.sif

# Container images (see containers/): DSS for the differential modification analysis
export DSS_SIF=/path/to/dss.sif

# Optional: ALS/FTD gene panel (thesis Table S5); defaults to references/als_ftd_genes.txt
# export ONT_ALS_GENE_LIST=/path/to/als_ftd_genes.txt
