# coffin1: Whole-genome sequencing and RNA-seq analysis scripts

This repository contains computational analysis scripts associated with the study of MORG1-mediated cell death during unresolved endoplasmic reticulum (ER) stress in *Arabidopsis thaliana*.

## Associated study

*The MAP kinase scaffold MORG1 shapes cell death in unresolved ER stress in Arabidopsis.*

Preprint: [bioRxiv](https://doi.org/10.1101/2025.01.08.632046).

## Repository contents

| Directory | Description |
| --- | --- |
| [`bsa/`](bsa/) | Whole-genome sequencing read quality control, alignment, variant calling and bulked segregant analysis (BSA). |
| [`RNAseq/`](RNAseq/) | RNA-seq read quality control and alignment scripts. |

## Software and versions

The versions below are those documented for the original analyses. They are retained to support reproducibility of the study.

### Whole-genome sequencing and bulked segregant analysis

| Software | Version |
| --- | --- |
| FastQC | 0.11.5 |
| Cutadapt | 1.8.1 |
| Bowtie 2 | 2.2.3 |
| SAMtools | 1.8 |
| BCFtools | 1.9.64 |
| SHOREmap | 3.6 |

### RNA-seq analysis

| Software | Version |
| --- | --- |
| FastQC | 0.11.5 |
| Cutadapt | 1.8.1 |
| Bowtie 2 | 2.2.4 |
| TopHat | 2.0.14 |
| Cufflinks | 1.3.0 |
| R | 3.4.0 |
| Integrative Genome Browser | 2.5.0 |

## Usage

Clone the repository:

```bash
git clone https://github.com/DaeKwan-Ko/coffin1.git
cd coffin1
```

Consult the scripts in the appropriate analysis directory and the Methods of the associated study for details of the analyses. Install the required software and review the scripts for input files, reference genome and annotation files, file paths and any computing environment requirements before running them.

These are study-specific analysis scripts rather than an independently packaged, automated workflow.

## Data availability

Consult the Data Availability statement of the associated study for sequencing data accession numbers and other supporting datasets.

## Citation

If you use these scripts, please cite both the software archive and the associated study. Software citation metadata are provided in [`CITATION.cff`](CITATION.cff). The permanent DOI for the archived release will be added when available.
