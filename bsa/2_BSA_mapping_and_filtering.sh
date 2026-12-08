#!/usr/bin/env bash
# Author: Dae Kwan Ko (Michigan State University)
# Historical Bowtie 2 / SAMtools / exact SAM flag and read-prefix filter.
# Usage: bash 2_BSA_mapping_and_filtering.sh index REF.fa INDEX_PREFIX
#        bash 2_BSA_mapping_and_filtering.sh map INDEX_PREFIX R1 R2 NEW_OUTDIR
# Requires historical SAMtools with rmdup (1.8); do not substitute markdup
# without validating equivalence. READ_PREFIX defaults to original A01488.
set -euo pipefail
usage() { echo "Usage: $0 index REF.fa INDEX_PREFIX | map INDEX_PREFIX R1 R2 NEW_OUTDIR" >&2; exit 2; }
need() { command -v "$1" >/dev/null || { echo "Missing command: $1" >&2; exit 1; }; }
[[ $# -ge 1 ]] || usage
case "$1" in
 index)
   [[ $# == 3 && -s "$2" ]] || usage
   need bowtie2-build
   compgen -G "$3.*.bt2*" >/dev/null && { echo 'Index already exists; choose a new prefix' >&2; exit 1; }
   bowtie2-build -f "$2" "$3"
   ;;
 map)
   [[ $# == 5 ]] || usage
   index=$2; r1=$3; r2=$4; out=$5
   [[ -s "$r1" && -s "$r2" && ! "$r1" -ef "$r2" ]] || { echo 'Missing or identical mate inputs' >&2; exit 1; }
   for cmd in bowtie2 samtools perl; do need "$cmd"; done
   prefix=${READ_PREFIX-A01488}
   [[ -n "$prefix" ]] || { echo 'READ_PREFIX must not be empty' >&2; exit 1; }
   mkdir -- "$out"
   bowtie2 -x "$index" -1 "$r1" -2 "$r2" -S "$out/aligned.sam" --threads 10 -X 1000 2> "$out/bowtie2.log"
   samtools flagstat "$out/aligned.sam" > "$out/aligned.flagstat.txt"
   # Retain exactly the four original flag values AND the original literal
   # read-name prefix. Do not replace with a generic proper-pair bitmask.
   perl - "$out/aligned.sam" "$out/filtered.sam" "$prefix" <<'PERL'
use strict;
use warnings;
my ($input, $output, $prefix) = @ARGV;
open my $in, '<', $input or die "$input: $!";
open my $out, '>', $output or die "$output: $!";
my ($total, $prefix_hits, $kept) = (0, 0, 0);
my %allowed = map { $_ => 1 } (99, 147, 83, 163);
while (my $line = <$in>) {
    if ($line =~ /^\@/) { print {$out} $line; next; }
    ++$total;
    my ($name, $flag) = split /\t/, $line, 3;
    die "Malformed SAM record\n" unless defined($flag) && $flag =~ /^\d+$/;
    next unless index($name, $prefix) == 0;
    ++$prefix_hits;
    if ($allowed{0+$flag}) { print {$out} $line; ++$kept; }
}
close $out or die "$output: $!";
close $in;
warn "SAM records=$total, prefix matches=$prefix_hits, retained=$kept\n";
die "No records retained: verify prefix and alignment\n" unless $kept;
warn "Some read names did not match the historical prefix; verify against original data\n" if $prefix_hits != $total;
PERL
   samtools view -S "$out/filtered.sam" -q 10 -b -h -o "$out/filtered.bam" -@ 5
   samtools flagstat "$out/filtered.bam" > "$out/filtered.flagstat.txt"
   samtools sort -o "$out/sorted.bam" "$out/filtered.bam" -@ 5
   samtools rmdup "$out/sorted.bam" "$out/deduplicated.bam" 2> "$out/rmdup.log"
   samtools flagstat "$out/deduplicated.bam" > "$out/deduplicated.flagstat.txt"
   samtools index "$out/deduplicated.bam"
   ;;
 *) usage ;;
esac
