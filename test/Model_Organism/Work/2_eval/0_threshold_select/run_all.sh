#!/bin/bash
# =============================================================================
# End-to-end driver for threshold selection (S0→S4). S1 (RM) is the long pole;
# everything else is quick. Every step is idempotent and safe to re-run:
# RM skips existing .out; cd-hit skips existing .clstr; score/inform/crosstable
# simply overwrite.
# Run with: nohup bash run_all.sh > run_all.log 2>&1 &
# =============================================================================
set -uo pipefail
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate repeat
echo "[env] $CONDA_DEFAULT_ENV  RM=$(command -v RepeatMasker)  $(date)"

TS=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/2_eval/0_threshold_select
BASE=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism
BIN=$TS/bin
MF=$TS/lib_manifest.tsv
SPECIES=(Arabidopsis_thaliana Danio_rerio Drosophila_melanogaster Oryza_sativa Zea_mays)
rm -f "$TS/DONE_ALL"

# ---- S0: build the manifest (①②③ + de novo) --------------------------------
echo "=========== [S0] $(date) build lib_manifest.tsv ==========="
printf "species\tlabel\tcategory\tfasta\n" > "$MF"
for sp in "${SPECIES[@]}"; do
  b=$BASE/$sp/TE_lib/RLB/step2/with_repair
  printf "%s\tno_cluster\tRLB\t%s\n"     "$sp" "$b/no_cluster/step1_combined_raw.fa"            >> "$MF"
  printf "%s\tstrat_80-80-80\tRLB\t%s\n" "$sp" "$b/strat_80-80-80/02.cluster/step2_clustered_final.fa" >> "$MF"
  printf "%s\tstrat_80-95-95\tRLB\t%s\n" "$sp" "$b/strat_80-95-95/02.cluster/step2_clustered_final.fa" >> "$MF"
  for pair in EDTA:3_EDTA HiTE:2_HiTE RM2:4_RM2; do
    lab=${pair%%:*}; dir=${pair##*:}
    f=$(ls "$BASE/Work/1_TE_lib/$dir/$sp/"*.normalized.fa 2>/dev/null | head -1)
    [ -n "$f" ] && printf "%s\t%s\tdenovo\t%s\n" "$sp" "$lab" "$f" >> "$MF"
  done
done
echo "manifest rows: $(($(wc -l < "$MF")-1))"

# ---- S1: dimension A RepeatMasker (RLB ①②③, the long pole) -----------------
echo "=========== [S1] $(date) dimension A RepeatMasker (RLB ①②③) ==========="
bash "$BIN/run_dimA_RM.sh"

# ---- S2: dimension A scoring -----------------------------------------------
echo "=========== [S2] $(date) dimension A scoring ==========="
python "$BIN/score_dimA_threshold.py"

# ---- S3: dimension D (library-level inform + cd-hit redundancy) ------------
echo "=========== [S3a] $(date) dimension D inform (library-level, no coverage) ==========="
python "$BIN/dimD_inform_libonly.py" --manifest "$MF" --out "$TS/2_dimD/1_inform/inform_all.tsv"
echo "=========== [S3b] $(date) dimension D redundancy, cd-hit ==========="
python "$BIN/redun_threshold.py" --manifest "$MF" --redun_root "$TS/2_dimD/2_redun" \
       --out "$TS/2_dimD/2_redun/redun_all.tsv" --threads 4

# ---- S4: merge the master table --------------------------------------------
echo "=========== [S4] $(date) merge the A+D master table ==========="
python "$BIN/build_crosstable.py"

touch "$TS/DONE_ALL"
echo "=========== [ALL DONE] $(date) ==========="
