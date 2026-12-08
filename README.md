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

The original differential expression script loaded `limma`, `edgeR`, `DESeq2`, `RColorBrewer`, `gplots`, `ggplot2`, `apeglm`, `FactoMineR`, `factoextra`, `digest`, `dplyr` and `EnhancedVolcano`. The R version in the original documentation is not a verified package-compatible environment for all of these commands.

## Usage

Clone the repository:

```bash
git clone https://github.com/DaeKwan-Ko/coffin1.git
cd coffin1
```

The scripts are publication-prepared reconstructions of the original study-specific command excerpts, not a newly benchmarked pipeline. The original analytical commands and thresholds are retained where specified. The scripts have been reorganized to accept explicit input arguments and write results to new output directories. The original commands remain available in Git history. Historical software versions are listed above; compatibility with current software releases is not established. Python 3 is additionally required for the paired RNA-seq FASTQ check. Bash, standard Unix tools and Perl (BSA filter) are required. The revised R script requires `limma`, `edgeR`, `DESeq2`, `apeglm`, `EnhancedVolcano` and `S4Vectors`; their dependencies must also be installed.

Before running, provide the original TAIR10 chromosome FASTA, Bowtie 2 index, annotation files, sequencing inputs and sample metadata. Use the same reference and annotation versions as in the study. All `NEW_OUTDIR` arguments must refer to a directory that does not yet exist; its parent must exist. Do not reuse a partial output directory after a failed run. Paths in the examples below are illustrative, not supplied study data.

### Bulked segregant analysis

Run the first two scripts for each applicable sample/bulk. If multiple sequencing lanes must be merged, do so using the original lane/sample assignments before preprocessing; lane merge commands and inputs were not specified in the source excerpts.

```bash
bash bsa/1_BSA_preprocessing.sh raw_R1.fastq.gz raw_R2.fastq.gz bsa_trim
bash bsa/2_BSA_mapping_and_filtering.sh index TAIR10_chr_all.fa TAIR10_chr_all
bash bsa/2_BSA_mapping_and_filtering.sh map TAIR10_chr_all bsa_trim/trimmed/R1.fastq.gz bsa_trim/trimmed/R2.fastq.gz bsa_map
bash bsa/3_BSA_variant_calling_and_annotation.sh call TAIR10_chr_all.fa bsa_map/deduplicated.bam bsa_call
bash bsa/3_BSA_variant_calling_and_annotation.sh convert bsa_call/variants.vcf shore_convert
```

The mapping script retains exact SAM flags 99, 147, 83 and 163 and the original read-name prefix `A01488`. It reports the number of matching and retained alignments. For the original study, leave `READ_PREFIX` unchanged unless the original data and workflow demonstrate otherwise. MAPQ >=10, Bowtie 2 maximum insert size 1000, and historical SAMtools `rmdup` are retained. Modern duplicate removal or variant calling tools are not interchangeable without validation.

The remaining SHOREmap stages require original study-specific intermediate files. The source excerpts do not establish their precise filenames or provenance, so these inputs must be supplied explicitly rather than inferred from the preceding stage:

```bash
bash bsa/3_BSA_variant_calling_and_annotation.sh extract CHR_SIZES MARKER CONSENSUS shore_extract
bash bsa/3_BSA_variant_calling_and_annotation.sh backcross CHR_SIZES MARKER CONSENSUS BACKGROUND shore_backcross
bash bsa/3_BSA_variant_calling_and_annotation.sh annotate CHR_SIZES SNP REF.fa GFF shore_annotate
```

Confirm the marker, consensus, background and SNP files and their relationships against the original analysis records before execution. The original SHOREmap settings and chromosome 5 interval (1–26,975,502) are retained. The variant calling script takes one BAM as in the original command excerpt; it does not infer whether any biological pools were combined.

### RNA-seq

The original preprocessing header described paired-end reads, but its Cutadapt command processed one input at a time; the mapping header described single-end reads while the original TopHat command contained two input arguments. Confirm the actual library layout and historical input handling using sequencing records before running. The revised preprocessing script deliberately retains the original single-input trimming command and never modifies raw FASTQs. If used on paired reads, independent trimming may desynchronize mates. The mapping script refuses to proceed with paired files whose IDs or record counts do not match; it does not repair or discard reads automatically. Do not infer that the study used paired-end or single-end data from the examples.

```bash
# Single-input preprocessing (one invocation per original input FASTQ)
bash RNAseq/1_RNAseq_preprocessing.sh raw_R1.fastq.gz rna_trim_R1
bash RNAseq/2_RNAseq_mapping.sh index TAIR10_chr_all.fa TAIR10_chr_all
# Single-end example, only if supported by original library metadata:
bash RNAseq/2_RNAseq_mapping.sh map TAIR10_chr_all TOPHAT_GFF CUFFLINKS_GFF REF.fa HTSEQ_GFF rna_map single rna_trim_R1/cleaned.fastq.gz
# Paired-end example, using verified synchronized cleaned mates:
bash RNAseq/2_RNAseq_mapping.sh map TAIR10_chr_all TOPHAT_GFF CUFFLINKS_GFF REF.fa HTSEQ_GFF rna_map_pair paired CLEAN_R1 CLEAN_R2
```

The mapping script preserves TopHat, Cufflinks and HTSeq parameters and uses the coordinate-sorted BAM for quantification and coverage. The original command excerpts did not explicitly specify the actual BAM passed to every tool; verify that this matches the original analysis. The output `counts_htseq.txt` is generated separately for each sample.

### Differential expression analysis

Copy `RNAseq/sample_manifest.template.tsv` to a working manifest and fill in all 18 `count_file` fields using the verified original sample identities. Relative paths are resolved relative to the manifest itself. The IDs and design are taken from the original DESeq2 script (`c`: Col-0; `m`: bzip28/60; `s`: coffin1; `D6`: ctrl; `T6`: stress). Do not assume alphabetical file ordering.

```bash
Rscript RNAseq/3_RNAseq_deseq2.R sample_manifest.tsv deseq2_results
```

The script retains the first 28,775 gene rows of each HTSeq file and requires identical gene identifiers/order across inputs. If extra non-summary features are present, the script stops rather than silently altering the original gene universe. Within each genotype, genes with summed counts strictly greater than 100 are retained. Separate DESeq2 models (`~ treatments`), the stress-versus-control coefficient, default `results()` settings, apeglm shrinkage and DEG export with adjusted P < 0.05 are preserved. The volcano plots retain a log2 fold-change display threshold of 1; the exported DEG list does not apply a fold-change cutoff. Adjusted P values are not adjusted again.

Results include the original genotype-specific DEG tables, full unshrunken and shrunken result tables, MDS/dispersion/MA/volcano plots, normalized counts, size factors, fitted objects, resolved manifest, input checksums and R session information. The original comments report 20,370, 20,366 and 19,954 retained genes for Col-0, bzip28/60 and coffin1, respectively; the summary compares these historical counts to rerun counts, which is a diagnostic, not proof of identical results.

## Validation status

These revisions are intended to improve portability, readability and traceability without changing the biological analysis. The shell scripts were syntax-checked; a full analysis rerun and numerical equivalence check against original results have not been performed. The exact software environments, RNA-seq layout, sample-to-file assignments, and SHOREmap intermediate files must be verified from the original study records. See `REVISION_NOTES.md` for a record of the changes.

## Data availability

Consult the Data Availability statement of the associated study for sequencing data accession numbers and other supporting datasets.

## Citation

If you use these scripts, please cite both the software archive and the associated study. Software citation metadata are provided in [`CITATION.cff`](CITATION.cff). The permanent DOI for the archived release will be added when available.
