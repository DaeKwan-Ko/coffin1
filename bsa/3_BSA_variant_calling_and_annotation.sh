#!/usr/bin/env bash
# Author: Dae Kwan Ko (Michigan State University)
# Historical SAMtools 1.8 / BCFtools / SHOREmap 3.6 commands.
# Run individual stages after verifying the study-specific inputs. The original
# excerpts did not specify the provenance of all SHOREmap intermediate files.
set -euo pipefail
usage() { cat >&2 <<USAGE
Usage:
  $0 call REF.fa DEDUP.bam NEW_OUTDIR
  $0 convert VARIANTS.vcf NEW_OUTDIR
  $0 extract CHR_SIZES MARKER CONSENSUS NEW_OUTDIR
  $0 backcross CHR_SIZES MARKER CONSENSUS BACKGROUND NEW_OUTDIR
  $0 annotate CHR_SIZES SNP REF.fa GFF NEW_OUTDIR
USAGE
exit 2; }
need() { command -v "$1" >/dev/null || { echo "Missing command: $1" >&2; exit 1; }; }
file() { [[ -s "$1" ]] || { echo "Missing input: $1" >&2; exit 1; }; }
[[ $# -ge 1 ]] || usage
case "$1" in
 call)
   [[ $# == 4 ]] || usage
   need samtools; need bcftools; file "$2"; file "$3"
   mkdir -- "$4"
   # Keep historical mpileup rather than switching to a modern caller.
   samtools mpileup -u -t AD,DP -f "$2" "$3" > "$4/pileup.bcf"
   bcftools call --skip-variants indels --multiallelic-caller --variants-only -O v "$4/pileup.bcf" -o "$4/variants.vcf"
   ;;
 convert)
   [[ $# == 3 ]] || usage
   need SHOREmap; file "$2"; mkdir -- "$3"
   SHOREmap convert --marker "$2" --folder "$3" -runid 1
   ;;
 extract)
   [[ $# == 5 ]] || usage
   need SHOREmap; file "$2"; file "$3"; file "$4"; mkdir -- "$5"
   SHOREmap extract --chrsizes "$2" --folder "$5" --marker "$3" --consen "$4" -verbose
   ;;
 backcross)
   [[ $# == 6 ]] || usage
   need SHOREmap; for f in "$2" "$3" "$4" "$5"; do file "$f"; done; mkdir -- "$6"
   SHOREmap backcross --chrsizes "$2" --marker "$3" --consen "$4" --folder "$6" \
     -plot-bc --marker-score 25 --marker-freq 0.0 --min-coverage 10 --max-coverage 200 \
     --bg "$5" --bg-cov 1 --bg-freq 0.4 --bg-score 1 -non-EMS --cluster 1 --marker-hit 1 -verbose
   ;;
 annotate)
   [[ $# == 6 ]] || usage
   need SHOREmap; for f in "$2" "$3" "$4" "$5"; do file "$f"; done; mkdir -- "$6"
   SHOREmap annotate --chrsizes "$2" --snp "$3" --chrom 5 --start 1 --end 26975502 \
     --genome "$4" --gff "$5" --folder "$6"
   ;;
 *) usage ;;
esac
