#!/usr/bin/env bash
# Author: Dae Kwan Ko (Michigan State University)
# One FASTQ per invocation, preserving the original single-input Cutadapt
# command. The original descriptions disagree about library layout. Confirm
# original sequencing metadata before use. Independently trimming paired mates
# can remove different reads; this script does NOT repair or resynchronize pairs.
# Usage: bash 1_RNAseq_preprocessing.sh INPUT.fastq[.gz] NEW_OUTDIR
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 INPUT.fastq[.gz] NEW_OUTDIR" >&2; exit 2; }
input=$1; out=$2
[[ -s "$input" ]] || { echo "Missing input: $input" >&2; exit 1; }
for cmd in fastqc cutadapt gzip awk; do command -v "$cmd" >/dev/null || { echo "Missing command: $cmd" >&2; exit 1; }; done
mkdir -- "$out"
mkdir -- "$out/raw_qc" "$out/clean_qc"
count_reads() {
  if [[ "$1" == *.gz ]]; then gzip -cd -- "$1"; else cat -- "$1"; fi | \
    awk 'END { if (NR % 4 != 0) { print "Invalid FASTQ line count" > "/dev/stderr"; exit 1 }; printf "lines\t%d\nreads\t%d\n", NR, NR/4 }'
}
# Do not modify or compress the original input in place.
count_reads "$input" > "$out/raw_read_counts.tsv"
fastqc -o "$out/raw_qc" -f fastq "$input"
cutadapt -q 20,20 -u 2 -m 20 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
  -g AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT \
  -o "$out/cleaned.fastq" "$input" > "$out/cutadapt.log" 2>&1
count_reads "$out/cleaned.fastq" > "$out/cleaned_read_counts.tsv"
fastqc -o "$out/clean_qc" -f fastq "$out/cleaned.fastq"
gzip -- "$out/cleaned.fastq"
