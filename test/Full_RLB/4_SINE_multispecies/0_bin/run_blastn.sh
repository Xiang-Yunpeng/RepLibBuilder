#!/usr/bin/env bash
# Bidirectional blastn between the SINE query set and the gold standard library (parameterised version, for cross-species reuse in 4_SINE_multispecies).
# The only difference from 2_check_SINE/1_blastn/run_blastn.sh: the three paths become command line arguments;
# the parameter lines and variable names of blastn / makeblastdb are byte-for-byte identical (verifiable with check_blastn_params.sh).
# Headers contain '#' and '/', so makeblastdb is run without -parse_seqids.
#
# Usage: run_blastn.sh <gold.fa> <SINE_query.fa> <output_dir>
set -euo pipefail

GOLD=$1
QUERY=$2
OUT=$3

BLASTN=/usr/bin/blastn
MAKEBLASTDB=/usr/bin/makeblastdb
THREADS=8
FMT="6 qseqid sseqid pident nident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

mkdir -p "$OUT/db"

echo "[1/4] build db: gold"
$MAKEBLASTDB \
    -in "$GOLD" \
    -dbtype nucl \
    -out "$OUT/db/gold"

echo "[2/4] build db: sine_query"
$MAKEBLASTDB \
    -in "$QUERY" \
    -dbtype nucl \
    -out "$OUT/db/sine_query"

echo "[3/4] blastn: SINE -> gold"
$BLASTN \
    -query "$QUERY" \
    -db "$OUT/db/gold" \
    -task blastn \
    -evalue 1e-5 \
    -word_size 11 \
    -num_threads $THREADS \
    -outfmt "$FMT" \
    -out "$OUT/SINE_vs_gold.m6"

echo "[4/4] blastn: gold -> SINE"
$BLASTN \
    -query "$GOLD" \
    -db "$OUT/db/sine_query" \
    -task blastn \
    -evalue 1e-5 \
    -word_size 11 \
    -num_threads $THREADS \
    -outfmt "$FMT" \
    -out "$OUT/gold_vs_SINE.m6"

echo "$FMT" | tr ' ' '\n' | tail -n +2 > "$OUT/columns.txt"

echo "OK: done"
wc -l "$OUT/SINE_vs_gold.m6" "$OUT/gold_vs_SINE.m6"
