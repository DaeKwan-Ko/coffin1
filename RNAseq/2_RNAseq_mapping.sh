#!/usr/bin/env bash
# Author: Dae Kwan Ko (Michigan State University)
# TAIR10 alignment, FPKM, gene counts, coverage. Original parameters retained.
# Explicit layout is required because original headers were inconsistent.
# For paired-end data, validate mate synchronization before TopHat.
set -euo pipefail
usage() { cat >&2 <<USAGE
Usage:
  $0 index REF.fa INDEX_PREFIX
  $0 map INDEX_PREFIX TOPHAT_GFF CUFFLINKS_GFF CUFFLINKS_REF.fa HTSEQ_GFF NEW_OUTDIR single R1
  $0 map INDEX_PREFIX TOPHAT_GFF CUFFLINKS_GFF CUFFLINKS_REF.fa HTSEQ_GFF NEW_OUTDIR paired R1 R2
USAGE
exit 2; }
need() { command -v "$1" >/dev/null || { echo "Missing command: $1" >&2; exit 1; }; }
file() { [[ -s "$1" ]] || { echo "Missing input: $1" >&2; exit 1; }; }
[[ $# -ge 1 ]] || usage
case "$1" in
 index)
   [[ $# == 3 ]] || usage; need bowtie2-build; file "$2"
   compgen -G "$3.*.bt2*" >/dev/null && { echo 'Index already exists; choose a new prefix' >&2; exit 1; }
   bowtie2-build -f "$2" "$3"
   ;;
 map)
   [[ $# == 9 || $# == 10 ]] || usage
   index=$2; top_gff=$3; cuff_gff=$4; ref=$5; htseq_gff=$6; out=$7; layout=$8
   shift 8
   for f in "$top_gff" "$cuff_gff" "$ref" "$htseq_gff" "$@"; do file "$f"; done
   for cmd in tophat2 samtools cufflinks htseq-count igvtools; do need "$cmd"; done
   case "$layout" in
     single) [[ $# == 1 ]] || usage ;;
     paired)
       [[ $# == 2 && ! "$1" -ef "$2" ]] || usage; need python3
       # Safety check only: no reads are altered. Compare first-token IDs,
       # ignoring conventional /1 and /2 suffixes (CASAVA mate field ignored).
       python3 - "$1" "$2" <<'PY'
import gzip, sys
from itertools import zip_longest

def records(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            h = handle.readline()
            if not h: break
            s, p, q = (handle.readline() for _ in range(3))
            if not h.startswith('@') or not p.startswith('+') or not s or not q or len(s.rstrip('\r\n')) != len(q.rstrip('\r\n')):
                raise SystemExit('Malformed FASTQ: ' + path)
            name = h.split()[0][1:]
            yield name[:-2] if name.endswith(('/1', '/2')) else name
n = 0
for n, (a, b) in enumerate(zip_longest(records(sys.argv[1]), records(sys.argv[2])), 1):
    if a is None or b is None or a != b:
        raise SystemExit('Mates not synchronized at record %d; verify original trimming, do not silently repair' % n)
if not n: raise SystemExit('No reads')
print('Validated %d paired FASTQ records' % n, file=sys.stderr)
PY
       ;;
     *) usage ;;
   esac
   mkdir -- "$out"
   tophat2 -o "$out/tophat" -I 15000 -i 10 -p 8 -G "$top_gff" \
     --library-type fr-firststrand "$index" "$@"
   samtools sort -o "$out/accepted_hits.sort.bam" -@ 5 "$out/tophat/accepted_hits.bam"
   samtools index "$out/accepted_hits.sort.bam"
   cufflinks -G "$cuff_gff" -b "$ref" --library-type fr-firststrand -q -I 15000 \
     -o "$out/cufflinks" "$out/accepted_hits.sort.bam"
   htseq-count --format=bam --idattr=ID --order=pos --stranded=reverse \
     --minaqual=10 --mode=union --type=gene "$out/accepted_hits.sort.bam" "$htseq_gff" > "$out/counts_htseq.txt"
   igvtools count -w 5 "$out/accepted_hits.sort.bam" "$out/coverage.tdf" tair10
   ;;
 *) usage ;;
esac
