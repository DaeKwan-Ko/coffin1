# coffin1: Whole-genome sequencing and RNA-seq analysis scripts

This repository contains computational analysis scripts associated with the study of MORG1-mediated cell death during unresolved endoplasmic reticulum (ER) stress in *Arabidopsis thaliana*.

## Associated study

*The MAP kinase scaffold MORG1 shapes cell death in unresolved ER stress in Arabidopsis.*

Preprint: [bioRxiv](https://doi.org/10.1101/2025.01.08.632046).

## Repository contents

| Directory | Description |
| --- | --- |
| [`bsa/`](bsa/) | Whole-genome sequencing read quality control, alignment, variant calling and bulked segregant analysis (BSA). |
| [`RNAseq/`](RNAseq/) | RNA-seq read quality control, alignment, quantification, differential gene expression analysis and visualization. |

## Software and versions

The version numbers below are retained from the original repository documentation. They have not been independently verified against execution logs. Additional dependencies identified in the scripts are listed without version numbers where these were not documented.

### Whole-genome sequencing and bulked segregant analysis

| Software | Version |
| --- | --- |
| FastQC | 0.11.5 |
| Cutadapt | 1.8.1 |
| Bowtie 2 | 2.2.3 |
| SAMtools | 1.8 |
| BCFtools | 1.9.64 |
| SHOREmap | 3.6 |
| MultiQC | Not documented |
| Perl (including Getopt::Long) | Not documented |

### RNA-seq analysis

| Software | Version |
| --- | --- |
| FastQC | 0.11.5 |
| Cutadapt | 1.8.1 |
| Bowtie 2 | 2.2.4 (original documentation); mapping script references a 2.2.3 index |
| TopHat | 2.0.14 |
| Cufflinks | 1.3.0 |
| R | 3.4.0 |
| Integrative Genome Browser | 2.5.0 (original documentation) |
| SAMtools | Not documented for RNA-seq |
| HTSeq (`htseq-count`) | Not documented |
| IGVTools (`igvtools`) | Not documented |
| R packages | See below; versions not documented |

The differential expression script loads `limma`, `edgeR`, `DESeq2`, `RColorBrewer`, `gplots`, `ggplot2`, `apeglm`, `FactoMineR`, `factoextra`, `digest`, `dplyr` and `EnhancedVolcano`. The R version in the original documentation is not a verified package-compatible environment for all of these commands.

## Usage

Clone the repository:

```bash
git clone https://github.com/DaeKwan-Ko/coffin1.git
cd coffin1
```

Consult the scripts in the appropriate analysis directory and the Methods of the associated study for details of the analyses. Install the required software and review the scripts for input files, reference genome and annotation files, file paths and any computing environment requirements before running them.

These are study-specific analysis scripts and command excerpts rather than an independently packaged, automated workflow. Shell placeholders (e.g., `${INPUT}` and `${OUTPUT}`) must be supplied, and historical absolute paths must be adapted to the local environment. The scripts use the Arabidopsis TAIR10 reference genome and associated annotation files.

### BSA workflow

Run or adapt the commands in the three numbered files under `bsa/` in order. The mapping/filtering file includes a Perl code block that filters SAM records using exact flag values and an instrument-specific read-name prefix (`A01488`). This prefix must match the original reads or be adapted and validated for other inputs. The variant calling and annotation file also requires the relevant chromosome sizes, marker, consensus and background variant files for SHOREmap.

### RNA-seq workflow

Run or adapt the commands in the three numbered files under `RNAseq/` in order. The preprocessing header describes paired-end reads, whereas the mapping header describes single-end reads; the TopHat command takes two input variables. Check the sequencing layout and input arguments against the original sample metadata before executing the commands.

The DESeq2 file contains R Markdown-style code for 18 samples (three genotypes, two treatments and three replicates per combination). The code assigns sample labels according to the order returned by `list.files()` and assumes the same gene-row ordering in all input count files. Verify the file-to-sample mapping and gene identifiers before execution. The original script retains the first 28,775 count-file rows, then filters genes by a summed count greater than 100 within each genotype; these assumptions should be checked against the original count files. The original analysis commands and thresholds are preserved.

## Data availability

Consult the Data Availability statement of the associated study for sequencing data accession numbers and other supporting datasets.

## Citation

If you use these scripts, please cite both the software archive and the associated study. Software citation metadata are provided in [`CITATION.cff`](CITATION.cff). The permanent DOI for the archived release will be added when available.
