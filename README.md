# directRNA_analysis

[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg?style=flat-square)](LICENSE)

Analysis code for **Oxford Nanopore (ONT) direct RNA sequencing of FMR1, FXR1 and FXR2 knockout (KO)
HAP1 cells** (four replicates each, compared with four wild-type control replicates). Starting from
the raw POD5 files, it covers

- basecalling with RNA modification calling (m6A, A-to-I, 5mC, Ψ) and genome alignment,
- differential gene expression (DGE) and differential transcript usage (DTU), with and without a
  sample-level 3′-bias covariate,
- differential exon usage and 3′-bias quantification,
- intron retention and Sashimi plots,
- transcriptome-wide, gene-level and locus-level (DML/DMR) RNA modification analyses,
- the figures and tables of the thesis chapter.

The code was written for the author's PhD thesis (unpublished), which describes the methods in
detail (Sections 2.4 and 3.2). Software versions follow the thesis (Supplementary Table S1).

---

## Contents

- [Requirements](#requirements)
- [Configuration](#configuration)
- [Input and reference data](#input-and-reference-data)
- [Running the analysis](#running-the-analysis)
- [Figures and tables](#figures-and-tables)
- [Output layout](#output-layout)
- [Repository layout](#repository-layout)
- [License and citation](#license-and-citation)

## Requirements

- Linux with SLURM. The `submit_*.sh` scripts call `sbatch`. Their `#SBATCH` resources are the ones
  used for the thesis; add the partition and account of your cluster.
- Singularity/Apptainer
- Conda/Mamba. The Python environment for all Python scripts and notebooks, and for minimap2,
  samtools and modkit, is in [`scripts/conda_ont.yaml`](scripts/conda_ont.yaml):
  `mamba env create -f scripts/conda_ont.yaml`
- [Dorado](https://github.com/nanoporetech/dorado) 0.8.0 with the models `rna004_130bps_sup@v5.1.0`,
  `m5C@v1`, `inosine_m6A@v1` and `pseU@v1` (GPU)
- [Nextflow](https://www.nextflow.io) 23.04.4 for
  [epi2me-labs/wf-transcriptomes](https://github.com/epi2me-labs/wf-transcriptomes) v1.2.0
- Snakemake 7.32.4 for `scripts/Snakefile_modification`
- [iread](https://github.com/genemine/iread) 0.8.9 and [ggsashimi](https://github.com/guigolab/ggsashimi) 1.1.5
- awk (GNU awk) and bedtools for the reference scripts

### Containers

| Definition | Used by | Content |
|---|---|---|
| [`containers/dexseq.def`](containers/dexseq.def) | `dexseq_<KO>.R` | R 4.3.0, Bioconductor 3.18 (DEXSeq, GenomicFeatures, Rsamtools, GenomicAlignments) |
| [`containers/dss.def`](containers/dss.def) | `dss.R` (via `Snakefile_modification`) | DSS 2.48.0, bsseq 1.36.0 |
| [`containers/ggsashimi.def`](containers/ggsashimi.def) | `sashimi.sh` | ggsashimi |

Build them with `apptainer build dexseq.sif containers/dexseq.def` (and likewise for the others).
`de_analysis_with_3bias_adjustment.R` and `stageR_ofdr.R` run in the container of
wf-transcriptomes v1.2.0 (edgeR, DEXSeq, stageR as used by the workflow).

## Configuration

All paths are set in [`config.sh`](config.sh). Edit it and load it before running any step:

```bash
source config.sh
```

| Variable | Meaning |
|---|---|
| `ONT_PROJECT_DIR` | Project folder: reference files, intermediate files and results (layout below) |
| `ONT_OUTPUT_DIR` | Folder for the figures and tables of the plotting scripts (default `$ONT_PROJECT_DIR/figures_and_tables`) |
| `ONT_POD5_DIR` | Raw data: one folder per condition (`control-...`, `FMR1-...`, `FXR1-...`, `FXR2-...`), each with `pod5/<replicate>/` |
| `DORADO`, `DORADO_MODELS`, `DORADO_REFERENCE` | Dorado executable, model folder and reference FASTA |
| `IREAD`, `GGSASHIMI`, `GGSASHIMI_SIF` | iread, ggsashimi and its container image |
| `DSS_SIF` | DSS container image |
| `ONT_ALS_GENE_LIST` | Optional ALS/FTD gene panel; default [`references/als_ftd_genes.txt`](references/als_ftd_genes.txt) (thesis Table S5) |

Replicate (sample) names follow the pattern `<condition>_<id>` with the prefixes `ctl`, `fmr1`,
`fxr1` and `fxr2`. Several scripts derive the condition from this prefix.

## Input and reference data

Raw data are not part of this repository. Expected in `$ONT_PROJECT_DIR`:

| File | Content |
|---|---|
| `additional_references/NCBI.fna.gz` | GRCh38.p14 genome (NCBI RefSeq) |
| `additional_references/NCBI.gtf.gz` | RefSeq annotation of GRCh38.p14 |
| `additional_references/NCBI_rna.fna.gz` | RefSeq transcript sequences (wf-transcriptomes) |
| `additional_references/Homo_sapiens.GRCh38.112.chr.gtf.gz` | Ensembl GRCh38 release 112 annotation (3′UTR coordinates) |
| `protein_coding_genes.bed` | Protein-coding genes: chromosome, 0-based start, end, gene symbol (no header) |
| `final_output/differential_expression_protein/total_proteins_analysis.tsv` | LFQ proteomics results of the same cell lines (columns `Gene names`, `p-value (<KO> vs C)`, `FC (<KO> vs C)`) |

Derived reference files are built with the scripts in `scripts/`:

| Script | Output |
|---|---|
| `gtf_file_to_bed_with_exon_number.sh` | `additional_references/NCBI_exons.bed`: BestRefSeq exons with exon number and number of exons per transcript |
| `get_introns_bed.sh` | `intron_retention/introns.bed` |
| `create_exon_file.py` | `3biascalculation/exons.bed` |
| `create_3UTRbed.sh` | `3UTRs.bed`, `protein_coding_genes_no3UTR.bed` |
| `add_strand_to_genes_bed.py` | `protein_coding_genes_with_strand.bed` |

## Running the analysis

Each script describes its input, output and usage in its header. The steps in order
(thesis Sections 2.4.3–2.4.6):

**1. Basecalling, modification calling and alignment** (Section 2.4.3)

```bash
bash scripts/submit_dorado.sh                    # dorado.sh per replicate (GPU)
bash scripts/submit_sort_index_fastq.sh          # sort, index, FASTQ with modification tags
bash scripts/submit_wf_transcriptome.sh          # moves the FASTQs to fastq/barcode<NN>/ and runs step 2
bash scripts/submit_realign_sort_index_pileup.sh # genome alignment (minimap2), sorting, modkit pileup
bash scripts/library_sizes.sh                    # read count per genome-aligned BAM
```

**2. DGE and DTU** (Section 2.4.4)

- `submit_wf_transcriptome.sh` runs wf-transcriptomes once per KO against the controls, with
  output in `results_ctl_<KO>/`.
- `stageR_ofdr.R` repeats the stage-wise adjustment at an overall FDR of 0.05 and writes
  `results_dtu_stageR_ofdr05.tsv`.
- 3′-bias:
  1. `create_exon_file.py`
  2. `submit_3bias.sh` (per-gene 3′/5′ ratio and KO-versus-control tests, `3bias_calc.py`)
  3. `3bias_metric.py --min_mean 5` (sample score)
  4. `rename_3bias_samples.py`
- `de_analysis_with_3bias_adjustment.R` runs DGE and DTU with the 3′-bias covariate into
  `results_ctl_<KO>/de_3bias/`, followed by `stageR_ofdr.R` on that folder.
- `DE_analysis_wf_transcriptomes.ipynb` and `DE_analysis_wf_transcriptomes_3bias_correction.ipynb`
  combine the results of the three KOs (`dge_results_complete.tsv`, `stageR_results_complete.tsv`,
  heat-map tables).
- `3bias_analysis.ipynb`: per-gene 3′-bias summary.
- `dexseq_<KO>.R` (DEXSeq container) for differential exon usage, then `dexseq_downstream.ipynb`.

**3. Intron retention** (Section 2.4.5)

`get_introns_bed.sh`, `loop_iread.sh`, `intron_retention_analysis.py`. Sashimi plots:
`submit_sashimi.sh`, `crop_sashimi_panels.py`, `combine_sashimi_panels.py`.

**4. RNA modifications** (Section 2.4.6)

```bash
snakemake -s scripts/Snakefile_modification --cores 10 --use-singularity                     # min. coverage 10
snakemake -s scripts/Snakefile_modification --cores 10 --use-singularity --config min_cov=20 # sensitivity analysis
```

The Snakefile filters the modkit pileup files (`dss_filter_modification_beds.py`), prepares the DSS
input (`dss_prepare_input.py`) and tests each modification, KO and strand with DSS (`dss.R`).
`dss_result_consolidation.ipynb` combines and annotates the results. Two more analyses use the
filtered pileup files: `modification_transcriptome_wide.ipynb` (transcriptome-wide and regional
modification rates) and `modification_gene_GLM.py` (gene-level beta-binomial GLM).

**5. Figures and tables:** see the next section. The plotting scripts write to `$ONT_OUTPUT_DIR`.

## Figures and tables

| Thesis | Script or notebook |
|---|---|
| Table 14 | `library_sizes.sh` |
| Figure 15 | `exon_position_histogram.py` (input from `dexseq_downstream.ipynb`) |
| Table 15 | `3bias_analysis.ipynb` |
| Figure S4 | `make_3bias_score_plot.py` |
| Table 16, Figure 16 | `intron_retention_analysis.py --plot` |
| Figure S5 | `sashimi.sh`, `crop_sashimi_panels.py`, `combine_sashimi_panels.py` |
| Figure 17, Figure S6 | `make_volcano_plots.py` |
| Figure 18, Figures S7–S9 | `make_de_gene_sets_and_gprofiler.py`, `make_gprofiler_dotplots.py` |
| Figure 19 | `make_gprofiler_across_conditions_dotplot.py` |
| Figure 20 | `make_de_gene_venn.py` |
| Figure 21, Figure S10 | `build_gene_heatmap_data.py`, `make_de_heatmaps_clustered.py` |
| Figure 22 | `make_de_transcript_venn.py` |
| Figure 23, Figure S11 | DE notebooks, `truncate_heatmap_data_top_n.py`, `make_de_heatmaps_clustered.py` |
| Figure 24, Table 17, Table S9 | `make_als_gene_venns.py` |
| Figure 25, Figure 26, Figures S12–S14 | `modification_transcriptome_wide.ipynb`, `modification_dotplots.py` |
| Table 18 | `modification_gene_GLM.py`, `modification_gene.ipynb` |
| Figure 27 | `modification_directionality_analysis.py` |
| Figure 28 | `make_als_gene_venns_modification.py` |
| Figure 29 | `modification_protein_concordance.py` |
| Table 19, Figure 30, Figure S15 | `dml_qc_plots.py`; DMRs and loci in `dss_result_consolidation.ipynb` |
| Figure 31 | `dml_volcano_plots.py` |
| Figure 32 | `dml_A_histograms.py` |
| Figure 33 | `m6a_dml_position_plot.py` |
| Table 20 | `dml_qc_plots.py` (min. 10 reads), `dml_coverage_sensitivity_summary.py --min-cov 20` |
| Table S3 | software of wf-transcriptomes v1.2.0 (`submit_wf_transcriptome.sh`) |
| Table S5 | [`references/als_ftd_genes.txt`](references/als_ftd_genes.txt) |

`dml_coverage_discreteness_plot.py` shows the relation between coverage and the DSS test statistic
underlying the P-value distributions of Figure 30 and Figure S15.

## Output layout

Below `$ONT_PROJECT_DIR`:

```
aligned_to_genome/<condition>/          Dorado BAMs, sorted BAMs, FASTQs (step 1)
fastq/barcode<NN>/                      FASTQs, input of wf-transcriptomes and of the genome alignment
aligned_to_genome_bams_w_mod/barcode<NN>/<sample>_sorted.bam   genome-aligned BAMs with modification tags
dorado_modification/modification_pileup_beds_with_threshold/   modkit pileup and filtered pileup files
results_ctl_<KO>/                       wf-transcriptomes output (de_analysis/), DGE/DTU with 3'-bias
                                        covariate (de_3bias/), DEXSeq exon usage, combined result tables
3biascalculation/                       exons.bed, input.csv, fold_changes.tsv, stats.tsv, 3bias.tsv
intron_retention/                       introns.bed, iread/, Sashimi plots
final_output/differential_expression/                 DEXSeq exon table and heat-map tables (no covariate)
final_output/differential_expression_3bias_corrected/ combined tables with 3'-bias covariate
final_output/mod/                       modification rates, mod_genes_GLM/, dss_output_min_cov_<n>/
de_final_files/                         combined DGE/DTU tables without covariate
```

Below `$ONT_OUTPUT_DIR`, one folder per figure type, e.g. `volcano_plots/`, `gprofiler_tables/`,
`gprofiler_dotplots/`, `venn_diagrams/`, `heatmaps/`, `als_gene_venns/`, `intron_retention/`,
`dml_qc/`, `m6a_dml_position/`, `modification_dotplots/`, `modification_directionality/`,
`modification_protein_concordance/`, `3bias_scores/`, `exon_position_histogram/`.

## Repository layout

```
config.sh             paths (see Configuration)
containers/           Apptainer definitions (DEXSeq, DSS, ggsashimi)
references/           ALS/FTD gene panel (thesis Table S5)
scripts/              shell, R and Python scripts, notebooks, Snakefile_modification, conda_ont.yaml
```

## License and citation

MIT, see [LICENSE](LICENSE). If you use this code, please cite it as described in
[CITATION.cff](CITATION.cff).
