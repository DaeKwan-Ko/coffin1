# Publication preparation notes

Prepared 2026-12-08 from the supplied repository snapshot (commit `00f5b713854697904a46a9768c5a5901bf0070ea`). The original code is attributable to Dae Kwan Ko. This is a proposed revision, not a validated reanalysis or a statement of identical results.

## Replacement map

| Original file | Revised file |
| --- | --- |
| `bsa/1_BSA_preprocessing.txt` | `bsa/1_BSA_preprocessing.sh` |
| `bsa/2_BSA_mapping and filtering.txt` | `bsa/2_BSA_mapping_and_filtering.sh` |
| `bsa/3_BSA_variant calling and annotation` | `bsa/3_BSA_variant_calling_and_annotation.sh` |
| `RNAseq/1_RNAseq_preprocessing.txt` | `RNAseq/1_RNAseq_preprocessing.sh` |
| `RNAseq/2_RNAseq_mapping` | `RNAseq/2_RNAseq_mapping.sh` |
| `RNAseq/3_RNAseq_deseq2` | `RNAseq/3_RNAseq_deseq2.R` |

Added `RNAseq/sample_manifest.template.tsv`, this note, and an updated README. `LICENSE` and `CITATION.cff` are copied unchanged from the supplied snapshot. The template contains original sample IDs but no invented filenames. No data or results are included.

## Changes and scientific safeguards

- Shell command excerpts are now Bash entry points with quoted paths, explicit arguments, dependency checks, fail-fast behavior and fresh output directories. Index creation is separate from sample processing. Filenames and QC output organization have changed. Raw files are not modified. No lane-merge strategy was invented.
- BSA: adapters, quality/minimum-length settings, Bowtie 2 options, exact SAM flags, default prefix, MAPQ, duplicate removal and variant-calling options are retained. The embedded Perl checks the number of records retained and warns if the original prefix does not match. The SHOREmap stages keep all original options, requiring explicitly supplied intermediate files. No automatic inference of marker/background provenance is attempted.
- RNA-seq: original single-input Cutadapt command retained. Read counts now report both lines and reads. Explicit single/paired mapping mode and a Python 3 paired-read synchronization guard were added; the guard does not alter data. The original layout and exact trimming workflow remain to be confirmed. Coordinate-sorted BAM is explicitly used for downstream tools; compare to the original input records.
- DESeq2: explicit 18-sample manifest replaces positional file assignment. Gene order and first 28,775 gene rows are checked rather than changed; additional non-summary rows trigger a stop. Original genotype-specific `rowSums > 100`, `~ treatments`, coefficient, default results settings, apeglm method and adjusted-P-value-only DEG selection remain. Plot labels are corrected, plots saved explicitly, and complete result tables, diagnostic counts, checksums and session information exported. Unused package imports and exploratory console inspection calls were removed. No change to fold-change filtering or adjustment method was introduced.
- Legacy tools have not been upgraded. Version numbers were retained as documented in the original repository, not verified against logs. The refactoring changes execution assumptions and adds checks: it may stop on inputs that the historical code accepted. Verify the original commands, inputs and outputs before presenting it as a reproducible implementation.

## Before publication

1. Confirm original RNA-seq layout and synchronized inputs, reference/annotation versions, original BAM inputs, sample manifest and SHOREmap intermediate files.
2. If original input files and outputs are available, compare the revised workflow against them (filtered BAM records, variants, count matrices, retained-gene counts, adjusted P values and DEG tables). Preserve the exact historical commit in Git. If equivalence cannot be established, archive the historical scripts alongside the refactored version or use the historical commit for the paper's DOI and clearly label the revised version.
3. Check licensing authority independently. The supplied license has not been altered or independently verified.

## Local checks completed

- All five shell scripts passed `bash -n` and missing-argument usage checks.
- The extracted Perl filter passed syntax checking and a synthetic SAM test retaining exactly the four historical flags and required read prefix.
- The embedded Python FASTQ guard passed synthetic matching-mate and mismatched-mate tests.
- The manifest contains 18 unique original sample IDs; the license and CFF are byte-identical to the input snapshot.
- R/Rscript and the historical sequencing toolchain were not available for execution in the review environment. The R script has been reviewed statically only; numerical equivalence and historical tool compatibility remain untested.
