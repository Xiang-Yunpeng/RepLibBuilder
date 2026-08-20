#!/usr/bin/env bash
# Bidirectional blastn between the SINE query set and the zebrafish gold standard library.
# Parameter conventions follow 2_eval/3_evalC (BM_RLB), so the results sit side by side with the benchmarks already in the manuscript.
# Headers contain '#' and '/', so makeblastdb is run without -parse_seqids.
set -euo pipefail

BASE=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/2_check_SINE
GOLD=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Danio_rerio/TE_lib/Public/Repbase_zebra_fixed.normalized.fa
QUERY=$BASE/0_extract/SINE_query.fa
OUT=$BASE/1_blastn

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
