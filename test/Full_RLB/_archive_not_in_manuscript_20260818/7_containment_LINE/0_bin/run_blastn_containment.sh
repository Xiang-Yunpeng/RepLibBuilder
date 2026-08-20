#!/usr/bin/env bash
# Query the EDTA/RM2 LINEs against the HiTE LINE library, for the 80-80-80 containment decision.
# The blastn parameters are byte-for-byte identical to 5_check_LINE/0_bin/run_blastn.sh (task/evalue/word_size/outfmt),
# which keeps the convention comparable with the existing analyses. Headers contain '#' and '/', so makeblastdb is run without -parse_seqids.
#
# Usage: run_blastn_containment.sh <query.fa> <subject.fa> <output_dir>
set -euo pipefail

QUERY=$1
SUBJECT=$2
OUT=$3

BLASTN=/usr/bin/blastn
MAKEBLASTDB=/usr/bin/makeblastdb
THREADS=8
FMT="6 qseqid sseqid pident nident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

mkdir -p "$OUT/db"

echo "[1/2] build db: HiTE LINE"
$MAKEBLASTDB \
    -in "$SUBJECT" \
    -dbtype nucl \
    -out "$OUT/db/hite_line"

echo "[2/2] blastn: EDTA/RM2 LINE -> HiTE LINE"
$BLASTN \
    -query "$QUERY" \
    -db "$OUT/db/hite_line" \
    -task blastn \
    -evalue 1e-5 \
    -word_size 11 \
    -num_threads $THREADS \
    -outfmt "$FMT" \
    -out "$OUT/query_vs_HiTE.m6"

echo "$FMT" | tr ' ' '\n' | tail -n +2 > "$OUT/columns.txt"

echo "OK: done"
wc -l "$OUT/query_vs_HiTE.m6"
