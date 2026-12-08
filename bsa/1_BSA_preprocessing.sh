#!/usr/bin/env bash
# Author: Dae Kwan Ko (Michigan State University)
# Publication preparation: 2026-12-08. Original parameters retained.
# Usage: bash 1_BSA_preprocessing.sh R1.fastq.gz R2.fastq.gz NEW_OUTDIR
# One sample (paired FASTQs); merge lanes separately if required.
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 R1 R2 NEW_OUTDIR" >&2; exit 2; }
r1=$1; r2=$2; out=$3
for f in "$r1" "$r2"; do [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }; done
[[ "$r1" != "$r2" && ! "$r1" -ef "$r2" ]] || { echo 'Mate files must differ' >&2; exit 1; }
for cmd in fastqc cutadapt multiqc md5sum gzip; do command -v "$cmd" >/dev/null || { echo "Missing command: $cmd" >&2; exit 1; }; done
mkdir -- "$out" # Refuse to overwrite existing results.
mkdir -- "$out/raw_qc" "$out/clean_qc" "$out/trimmed"
md5sum -- "$r1" "$r2" > "$out/raw_md5sum.txt"
fastqc -o "$out/raw_qc" -f fastq "$r1" "$r2"
# Historical Cutadapt 1.8.1 paired-end command and adapters.
cutadapt -f fastq -q 20 -m 30 \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT \
  -o "$out/trimmed/R1.fastq" -p "$out/trimmed/R2.fastq" \
  "$r1" "$r2" > "$out/cutadapt.log" 2>&1
fastqc -o "$out/clean_qc" -f fastq "$out/trimmed/R1.fastq" "$out/trimmed/R2.fastq"
multiqc "$out/raw_qc" "$out/clean_qc" -o "$out/multiqc"
gzip -- "$out/trimmed/R1.fastq" "$out/trimmed/R2.fastq"
