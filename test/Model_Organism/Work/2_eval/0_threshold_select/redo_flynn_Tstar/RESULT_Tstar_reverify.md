# Clustering threshold T\* — re-verification under the new Flynn convention

- Date: 2026-07-18  Re-verified by: Claude (main loop)
- Data: `redo_flynn_Tstar/2_score/<sp>/dimA_summary.tsv`
- Convention: RepeatMasker in the Flynn direction (-lib gold, query = candidate-library consensus, -nolow, default sensitivity) + `score_dimA_flynn.py`, `FLYNN_EXACT_LENGTH=False`, i.e. **the same convention as** `BM_RM2_validation_log.md §5`.
- Candidates: ① `no_cluster` (no clustering) · ② `strat_80-80-80` (= the current T\* / main library) · ③ `strat_80-95-95`

---

## Conclusion (VERDICT)

**Under the new, strict Flynn convention, T\* = ② strat_80-80-80 can no longer claim its original "PerfGood is neutral / free" justification.**

In the original decision (2026-06-04, old loose convention) the PerfGood retention of ② relative to no clustering was ~100%, apparently lossless. Under the strict Flynn convention, clustering carries a **measurable cost** to family recovery, and **② (80-80-80, aggressive) is below ③ (80-95-95, mild) on both Perfect and Perfect+Good in all 5 species**.

- A monotone pattern: **no clustering ≥ ③(80-95-95) ≥ ②(80-80-80)** — the more aggressive the clustering, the lower Perfect/PerfGood (without a single exception across species).
- ② can now only be defended as a **deliberate "parsimony first" tradeoff** (smallest library + lowest residual redundancy); it can **no longer** be written up as "free/neutral".
- **No impact on the main conclusions**: the headline is RLB(②) vs the single tools (HiTE/EDTA/RM2), and §5 shows ② still has the highest Perfect and lowest Not_found in 5/5 species. This re-verification only affects the wording of the threshold choice and the ablation narrative.

---

## Four-tier table (Perfect / Good / Present / Not_found; PerfGood = Perfect+Good)

| Species (gold) | Candidate | Perfect | Good | Present | Not_found | PerfGood |
|---|---|--:|--:|--:|--:|--:|
| Arabidopsis (31189)\* | ① no_cluster | 128 | 788 | 438 | 29835 | 916 |
|  | ② 80-80-80 (T\*, =§5) | 119 | 755 | 432 | 29883 | 874 |
|  | ③ 80-95-95 | 120 | 764 | 432 | 29873 | 884 |
| Danio (2641) | ① no_cluster | 1238 | 175 | 423 | 806 | 1413 |
|  | ② 80-80-80 (=§5) | 1175 | 201 | 453 | 813 | 1376 |
|  | ③ 80-95-95 | 1205 | 184 | 442 | 811 | 1389 |
| Drosophila (165) | ① no_cluster | 36 | 29 | 39 | 62 | 65 |
|  | ② 80-80-80 (rerun≡§5) | 36 | 25 | 42 | 63 | 61 |
|  | ③ 80-95-95 | 36 | 27 | 40 | 63 | 63 |
| Oryza (2627) | ① no_cluster | 898 | 252 | 630 | 847 | 1150 |
|  | ② 80-80-80 (=§5) | 836 | 269 | 663 | 859 | 1105 |
|  | ③ 80-95-95 | 859 | 261 | 654 | 853 | 1120 |
| Zea (1477) | ① no_cluster | 335 | 138 | 545 | 459 | 473 |
|  | ② 80-80-80 (=§5) | 291 | 131 | 578 | 477 | 422 |
|  | ③ 80-95-95 | 309 | 126 | 574 | 468 | 435 |

\* Arabidopsis gold = the TAIR10 copy-by-copy annotation; the ~96% Not_found is a property of that gold standard, so it is only used for within-species comparison.

## PerfGood retention relative to no clustering (①), under the new convention

| Species | ② 80-80-80 | ③ 80-95-95 |
|---|--:|--:|
| Arabidopsis | 95.4% | 96.5% |
| Danio | 97.4% | 98.3% |
| Drosophila | 93.8% | 96.9% |
| Oryza | 96.1% | 97.4% |
| Zea | **89.2%** | 92.0% |

→ Both fall below the "≥99%, no substantive drop" gate used in the original decision; and **③ is higher than ② in every species**. (For contrast: under the old loose convention the retention of ② was ~100.1%, because the old "Good" criterion was lax and effectively counted what is now Present as well.)

---

## Cross-validation (both the pipeline and the library version verified)

Drosophila ② `strat_80-80-80` was **re-run directly** and gives **36/25/42/63**, agreeing **cell for cell** with RLB(repair_cluster) in `BM_RM2_validation_log.md §5` → the scoring pipeline is correct, and the ② candidate library == the current main library (not some outdated pre-refactor library). The ② column for the other 4 species is quoted directly from §5.

## Parsimony (from the old decision's AD_crosstable, unchanged)

② compresses the library by ~14.8% with ~2.2% residual redundancy; ③ gives ~10.2% / ~7.2%. **② still beats ③ outright on parsimony (residual redundancy is about 1/3 of ③'s).**

---

## Decision points (awaiting the user's call)

1. **Keep ② 80-80-80** (recommended, pragmatic): best parsimony; but the main text / SI must **honestly report its family-recovery cost relative to ③** (1–4% lower PerfGood per species, 0–30 fewer Perfect families). The main library and all downstream A/B/C/D/E already use ②, so keeping it means **zero cascade**.
2. **Switch to ③ 80-95-95**: better family recovery, but ~3.3× the residual redundancy and a larger library, which weakens RLB's de-redundancy selling point; it would also require **rebuilding the main library and re-running every dimension** (a large cascade).
3. **The gate convention**: if one insists on "PerfGood ≥99% vs no clustering", neither ② nor ③ passes → the gate threshold itself must be redefined for the strict convention. Fundamentally, clustering always carries a small cost, so the T\* decision is better **recast as an explicit "parsimony vs quality" tradeoff** rather than a "pass/free" gate.

## Note for the ablation narrative (needs checking)

Under the new convention, cluster on/off can differ by ~10% in PerfGood (maize: no clustering 473 vs ② 422) — it is **no longer "nearly coincident"**. If the dimension A ablation figure has already been regenerated from the new data, its cluster axis needs checking; the more accurate statement is "**the value of clustering lies in parsimony (D) and classification quality (C), at a small cost to family recovery (A)**", rather than "clustering has no effect on A".
