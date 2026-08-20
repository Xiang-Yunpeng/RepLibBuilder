# Step 5 · Dimension E — BM_HiTE benchmark (recovery stratified by reciprocal length coverage)

> Purpose: complete the third widely accepted TE-library benchmark, **BM_HiTE**, measuring at the **element/fragment level** the bidirectional (recall + precision) quality of "annotation boundaries and full-length recovery"; orthogonal to dimension A (BM_RM2, family reconstruction) and dimension B (BM_EDTA, base level). It directly forestalls the reviewer's question "you list HiTE as a comparison tool, yet you do not use HiTE's own benchmark". **With this, the three sets A=BM_RM2 / B=BM_EDTA / E=BM_HiTE are all in place.**
> Created 2026-07-13 · Location `Work/2_eval/5_evalE/` · Environment `conda activate repeat` (python3.12/numpy/matplotlib)

## Method

- **Criterion (reciprocal length coverage)**: for a pair of fragments (query `Q`, reference `R`) with overlap `O=|Q∩R|`,
  `r = O / max(|Q|,|R|)`. This is **equivalent to** the original HiTE formulation `O/|S|≥t and O/|T|≥t` (bidirectional, "respectively"; the two are algebraically identical). Dividing by the larger of the two means **both fragmentation (too short) and over-extension/chimerism (too long) are penalised**.
- **Three thresholds** `t = 0.80 / 0.95 / 0.99` (traditional / rough-perfect / precise-perfect; BM_HiTE defaults to 0.95). **No sequence-identity cutoff** (identity is implicit in the RM alignment) — this is the key difference between BM_HiTE and BM_RM2 (RM2's Perfect requires >95% identity / <5% divergence).
- **A fragment = one raw `.out` line, unmerged** (as in HiTE's `lib_evaluation.py`); grouped **by chromosome**, compared **across classes** (not isolated by family); filtered by an **8-class TE whitelist** (DNA/LINE/LTR/SINE/PLE/RC/RETROPOSON/UNKNOWN), with satellite/simple_repeat/low_complexity/RNA and the like discarded on both sides and folded into the audit.
- **Both sides (the core design, = recall vs precision)**:
  - **gold side (recall/Sensitivity)**: each **gold** fragment queries the **test** grid for its best r and falls into a tier; `Missed` = a gold element with no test coverage at all = **missed detection (FN)**. Denominator = the number of gold fragments (hence the four libraries of one species share the same n on the gold side).
  - **test side (precision/Precision)**: each **test** fragment queries the **gold** grid for its best r; `Missed` = a test fragment with no gold coverage at all = **false positive or novel** (asymmetric, the two cannot be told apart). Denominator = that library's own fragment count (the larger the library, the larger n).
  - Intuition: the typical shape for a large integrated library (RLB) is **a small grey (Missed) block on the gold side** (nothing is missed, recall is high) and **a large grey block on the test side** (the extra annotations have no counterpart, precision is low) — exactly the recall-precision tradeoff, and the asymmetry between the upper and lower rows of the figure is precisely this.
- **Two kinds of output**: (1) counts in 5 **mutually exclusive** tiers (Perfect99≥.99 / Perfect95≥.95 / Good80≥.80 / Partial>0 / Missed); (2) **length-weighted** Sens/Prec/F1 at the three thresholds (Sens = recovered gold bp / total gold bp; Prec = matched test bp / total test bp).
- **Provenance verified**: Hu et al. 2024, *Nat Commun* 15:5573 + (GitHub CSU-KangHu/HiTE) `module/lib_evaluation.py`. All three names BM_RM2/BM_EDTA/BM_HiTE come from the original HiTE paper, so **BM_HiTE (Hu 2024)** can be cited legitimately; A cites Flynn 2020, B cites Ou 2019.
- **Indexing**: fixed grid `BIN=1000` (see "Pitfalls" — it replaces the source code's maxlen window).

## Input → script → output

- **Input**: the **genome `.out` files** already produced for dimension B (RepeatMasker is not re-run):
  `Work/1_TE_lib/{1_Public(gold), 2_HiTE, 3_EDTA, 4_RM2, 5_repair_cluster, 6_repair_nocluster, 7_norepair_cluster, 8_norepair_nocluster}/<sp>/<G>.fa.out`.
  Five species (Arabidopsis/zebrafish/fruit fly/rice/maize); the basename is always `<sp>.fa.out`, **with maize as the exception = `Zea_mays_normalized.fa.out`** (the `*.fa.out` glob resolves it automatically; do not hard-code it).
- **`evalE.py`** (engine + plotting + CLI):
  - compute mode (`--gold --test KEY=out... --outdir`) → 3 TSVs per species.
  - plot mode (`--plot-multi LABEL=DIR... --libs --display [--no-strict] --out`) → two figures, reading only the existing TSVs.
- **`run_evalE.sh`**: batch over 5 species × 7 libraries →
  - ★`1_data/<sp>/evalE_recovery_tiers.tsv` (columns: library, side, Perfect99, Perfect95, Good80, Partial, Missed, total; two rows, gold/test, per library)
  - `1_data/<sp>/evalE_bmhite_metrics.tsv` (library, threshold(0.80/0.95/0.99), Sensitivity, Precision, F1; length-weighted)
  - `1_data/<sp>/evalE_nonTE_filter_audit.tsv`
  - ★`2_plotting/Fig_moduleE_core_allspecies.{png,pdf}` (HiTE/EDTA/RM2/**RLB**; upper row recall, lower row precision, 5 tiers stacked, each segment labelled with % and each bar topped with its sequence count n)
  - `2_plotting/Fig_moduleE_ablation_allspecies.{png,pdf}` (full/rep/clu/raw)
- **How to run**: `source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat; cd 5_evalE; bash run_evalE.sh` (a few minutes; zebrafish is the heaviest).
- **Replot without recomputing**: just run `evalE.py --plot-multi ...` against the existing TSVs.

## Key results (2026-07-13, all 5 species finished)

- **Missed%↓ (gold side, gold elements missed) — RLB is lowest in 5/5 species**: Arabidopsis 43.6 (single tools 56–63), rice 1.3 (3–9), maize 0.5 (1–5), fruit fly 10.9 (15–30), zebrafish 2.7 (5–9). → **best element-level completeness**; the hardest evidence for the advantage of integration.
- **BM_HiTE Sens@0.95↑ (length-weighted recall) — RLB leads in 3/5**: Arabidopsis .132, maize .369, zebrafish .594; **rice loses to HiTE** (.442 vs .499) and **fruit fly ≈ RM2** (.391 vs .395). An honest, non-sweeping result.
- **Precision@0.95**: the single tools (HiTE especially) run high — the recall-precision tradeoff, consistent with dimension B (BM_EDTA).
- **EDTA is again the weakest** (lowest full-length recall in most species, only .089 in maize) — **an independent confirmation, by a completely different method, of the "EDTA fragmentation" conclusion from dimension A (BM_RM2)** (cross-method consistency).
- **The four ablation variants (full/rep/clu/raw) nearly coincide** (≤~1pp) — **the third confirmation that "the recovery gain comes from integration itself, not from repair/cluster"**, self-consistent with the narrowed claim in manuscript brief §1.
- Recommendation: **use it as a supplementary figure** (BM_HiTE is not a sweep, but it strengthens both honesty and benchmark completeness).

## Pitfalls

- ★**O(n²) performance (fixed; do not revert)**: the BM_HiTE section of the source `RepLib_Builder/evalB.py` finds overlaps with a **maxlen window** (bisect + leftward scan); at genome scale (**3.72 million** whitelisted fragments in zebrafish, in dense repeat regions) this degenerates to O(n²) and **hung for >11 minutes without finishing**. The pitfall stayed hidden because BM_HiTE was split out of dimension B back then and had never been run at genome scale. It was changed to a **fixed grid `BIN=1000`**: every fragment is registered into each bin it spans, so a query only touches true near neighbours. **Verification: on Arabidopsis the grid version reproduces a pure-Python count cell by cell (byte-identical)**; the full run (zebrafish 3.72 M + maize 1.24 M fragments) finishes in a few minutes. The gold grid is **built once and reused** across the 7 libraries. `BIN` is a constant at the top of the file and can be tuned.
- **Ultra-long satellite fragments** (e.g. the single 1.69 Mb array of `Repbase_SAT-1_DR` in zebrafish) are **real data, not a parsing bug**; class=Satellite is not in the 8-class whitelist, so it is correctly discarded and never enters the index.
- **Low absolute values mean "strict", not "wrong"**: we use raw `.out` lines (RepeatMasker often splits one element across several lines) and the reciprocal criterion is severe; but **both sides and all libraries are treated the same way, so the comparison is fair** (RLB still has the lowest Missed on the gold side). If a closer fit to "full-length elements" is wanted later, an element mode that "merges lines into elements by the RM ID column" can be added (TIER_BREAKS/BIN are both constants at the top of the file and easy to adjust); the original HiTE works on raw fragments, so the current behaviour is faithful.
- **Difference in the Sens definition (must be stated in Methods)**: our Sens is gold-side recall, `recovered_gold_bp/total_gold_bp`; **Precision is exactly as in HiTE**. The original HiTE Sens mixes test-bp and unmatched gold-bp in the denominator (slightly odd), so we take the more standard gold-side recall. A byte-for-byte replica of HiTE's TP/FN can be added later if needed.
- **The STRICT guard is on by default**: if a species is missing any library listed in `--libs`, plotting stops with `[ABORT]`; it will **never silently draw one bar fewer**. Use `--no-strict` to downgrade for previewing.
- **DISPLAY only changes the x-axis display names** (repair_cluster→RLB/full etc.); the internal keys leave paths and enumerations untouched; `HERO_KEYS` no longer draws a black frame (removed per the user's feedback on 2026-07-13).
- **Numbers have been added to the figure**: each tier is labelled with its percentage (only if ≥3%) and each bar is topped with its sequence count `n` (the same n for the four libraries on the gold side, different per library on the test side).

---
Related: the main writing thread lives locally at `~/Claude_Project/RLB_manuscript/` (brief §3 already covers this dimension); together with A/B/C/D it belongs to the `2_eval` evaluation line; cross-dimension main results are in `2_eval/MAIN_RESULTS.md`. Further details on method and provenance are in the `README.md` in this directory.
