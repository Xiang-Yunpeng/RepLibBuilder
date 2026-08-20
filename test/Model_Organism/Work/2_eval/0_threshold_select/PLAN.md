# Selecting the clustering threshold T\* — work plan and progress (read this first when taking over)

> Purpose: using the three candidate libraries ①②③ produced by RLB Step2, run **dimension A + dimension D (library level only)** on the **5 model species**,
> and pick **one common clustering threshold T\***. This file is the sole authoritative record for resuming after a break; if the window is closed, restore from here.
> For the wider background see `test/Model_Organism/README.md` (overall project overview); the original benchmark design document is not distributed here.
> Handover authors: Claude + Xiangyun Peng, 2026-06-03.

---

## 0. Environment (switch first, always!)
```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat
# the repeat environment holds RepeatMasker / cd-hit-est / python3.12; every driver script must activate it at the top
```
Server: `ssh qtp` (passwordless). Note that the machine load is chronically high (~60), so run RM sequentially with `-pa 8`; do not bombard it with parallel jobs.

---

## 1. Conventions already locked in (confirmed by the user)
1. **Candidates = the three existing settings**, with no finer grid:
   - **① no_cluster** = `…/step2/with_repair/no_cluster/step1_combined_raw.fa` (unclustered; the ceiling / denominator)
   - **② strat_80-80-80** = `…/step2/with_repair/strat_80-80-80/02.cluster/step2_clustered_final.fa` (c0.8 aL0.8 aS0.8, the most aggressive compression)
   - **③ strat_80-95-95** = `…/step2/with_repair/strat_80-95-95/02.cluster/step2_clustered_final.fa` (c0.8 aL0.95 aS0.95, more conservative)
2. **Dimension D at library level only**: report just `Seq_count / Total_Mb / Unknown%(count+bp) / within-library redundancy% (cd-hit c0.8, cov 0.80/0.90/0.95)`.
   **No genome masking**, and **no** `Genome_cov_pct` / `Cov_efficiency` (unlike the previous de novo evaluation round: that round's inform carried coverage columns because it reused existing genome masks; ①②③ have no ready masks here, so per the user's decision none are produced).
3. **Public does not enter the comparison**: Public is the gold/reference, and masking with itself would necessarily be all Perfect, which is meaningless; the earlier de novo A/B/C/D visualisations never plotted Public either.
   - Dimension A columns: ①②③ + references EDTA / HiTE / RM2 (**no Public**).
   - Dimension D columns: ①②③ + references EDTA / HiTE / RM2 (**no Public**).
4. **Reference baselines**: the EDTA/HiTE/RM2 results for A are **reused directly** from what has already been computed (`../1_evalA/`), not recomputed; the library-level metrics of D for the de novo libraries are likewise reused or cheaply recomputed.

---

## 2. Path quick-reference for the five species
Base path `BASE=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism`

| Species | gold (under `Work/1_TE_lib/1_Public/<sp>/`) | TEsorter kingdom | gold quality |
|---|---|---|---|
| Arabidopsis_thaliana | TAIR10_TE_renamed.normalized.fa | plant | strong |
| Oryza_sativa | rice7.0.0.liban.normalized.fa | plant | strong |
| Zea_mays | Corn_TE02052020.normalized.fa | plant | strong |
| Drosophila_melanogaster | MCTE_renamed.normalized.fa | animal | strong |
| Danio_rerio | Repbase_zebra_fixed.normalized.fa | animal | **weak** → down-weight its A when choosing T\* |

Template for ①②③ (substitute `<sp>`): `$BASE/<sp>/TE_lib/RLB/step2/with_repair/{no_cluster/step1_combined_raw.fa, strat_80-80-80/02.cluster/step2_clustered_final.fa, strat_80-95-95/02.cluster/step2_clustered_final.fa}`

de novo reference libraries + existing genome .out files: `$BASE/Work/1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<sp>/`
Existing de novo dimension A results: `$BASE/Work/2_eval/1_evalA/{1_RM,2_score}/<sp>/`

Sequence counts of ①②③ (already tallied, confirming ①>③>②):
| Species | ①raw | ②80-80 | ③80-95 |
|---|---|---|---|
| Arabidopsis | 2052 | 1739 | 1800 |
| Danio | 14726 | 12512 | 13348 |
| Drosophila | 1246 | 1026 | 1099 |
| Oryza | 14655 | 12924 | 13469 |
| Zea_mays | 26938 | 23118 | 24379 |

---

## 3. Directory layout (this directory, `Work/2_eval/0_threshold_select/`)
```
0_threshold_select/
├── PLAN.md                      # this file
├── lib_manifest.tsv             # label\tspecies\tfasta_path (①②③ + the three de novo)
├── 1_dimA/
│   ├── 1_RM/<sp>/{lib1,lib2,lib3}_RM/<gold>.out   # 15 new RM runs (①②③ × 5 species, masking gold)
│   └── 2_score/<sp>/dimA_summary.tsv               # Perfect/Good/Present/Not_found (de novo references included)
├── 2_dimD/
│   ├── 1_inform/<sp>.inform.tsv                    # Seq/Total_Mb/Unknown% (no coverage columns)
│   └── 2_redun/<sp>/redun_summary.tsv              # within-library redundancy% from cd-hit
└── 3_select/
    ├── AD_crosstable.tsv        # the merged A+D table, 5 species × three settings
    └── T_star_decision.md       # threshold decision + rationale
```

## 4. Methodology reused (strictly the same convention as the previous round)
- **Dimension A**: the RM parameters are taken verbatim from `../1_evalA/1_RM/run_dimA_RM.sh`,
  `-engine ncbi -pa 8 -lib <test> -s -no_is -norna -nolow -div 40 -cutoff 225 -gff -a -xsmall`,
  with query=gold FASTA; scoring is taken verbatim from `../1_evalA/2_score/score_dimA.py` (single-consensus rule:
  Perfect ≥95%cov & <5%div / Good ≥80%cov & <20%div / Present / Not_found).
- **Dimension D**: library-level statistics follow `../4_evalD/dimD_inform.py` (**with the two coverage columns cut**); redundancy is taken verbatim from `../4_evalD/redun_eval.py`
  (cd-hit-est c0.80 fixed, aS=aL swept over 0.80/0.90/0.95, redundancy% = (n_clustered−n_clusters)/n_clustered).

## 5. Criteria for choosing T\* (memory §2.3 / §10.8)
1. **A is the gate**: in every species, ② and ③ must not lose Perfect/Good relative to ① (the unclustered ceiling); a noise-level dip is tolerated.
2. **D picks the winner**: among the settings that pass A, take the one that compresses sequence count and redundancy hardest, consistently across all 5 species.
3. **One common threshold**: a single setting that is Pareto-optimal for all species; **per-species tuning is forbidden**; zebrafish A is down-weighted (weak gold).
4. Expectation: ② compresses harder; if ② does not lose to ③ on A, choose ②; if ② loses Perfect/Good in some species, ③ is the safer choice.
5. Once the conclusion lands, validate it with a multi-perspective and adversarial re-check, then write it into `3_select/T_star_decision.md`.

---

## 6. Execution steps (checklist — work through this when taking over)
- [ ] S0  Write `lib_manifest.tsv` (①②③ × 5 species + three de novo × 5 species)
- [ ] S1  Write and run `run_dimA_threshold.sh`: ①②③ × 5 species = 15 RM runs (gold is small, a few minutes each, `-pa 8` sequentially, nohup)
- [ ] S2  Run `score_dimA` (①②③) + pull in the de novo references → `1_dimA/2_score/<sp>/dimA_summary.tsv`
- [ ] S3  Run dimension D: inform (no coverage) + redun (cd-hit) on ①②③ + de novo → `2_dimD/...`
- [ ] S4  Merge → `3_select/AD_crosstable.tsv` (A+D over 5 species × three settings)
- [ ] S5  Choose T\* by the criteria in §5; multi-perspective / adversarial re-check; write `3_select/T_star_decision.md`
- [ ] S6  (Optional) Plot: stacked bars for A + a multi-metric matrix for D, comparing the three settings with de novo as reference, **without plotting Public**

## 7. Current status
- 2026-06-03: directory skeleton + 6 scripts built, fruit-fly smoke test all green; conventions locked (§1); full run_all.sh launched.
- 2026-06-04 09:01: **S0–S4 all finished** ([ALL DONE], failure count = 0; cd-hit ground on until the morning because of machine load).
  Products: `AD_crosstable.tsv` / `selection_view.tsv` / `1_dimA/2_score/*` / `2_dimD/*`.
- 2026-06-04: **S5, choosing T\*, finished** (3 multi-perspective defences + 4 adversarial re-checks + 1 combined adjudication).
  **Recommendation T\* = ② strat_80-80-80 (c0.8/aL0.8/aS0.8), medium confidence.** See `3_select/T_star_decision.md`.
  Key re-check points: the quality-gate convention, PerfGood (→②) vs Perfect-only (→③); and whether maize Perfect 91.9% is acceptable.
- 2026-06-04: **the user has confirmed T\* = ② 80-80-80** (c0.8/aL0.8/aS0.8).
- 2026-06-04: **S6 visualisation finished** → `4_plotting/`:
  `FigS_Tstar_selection.{png,pdf}` (2×2: PerfGood retention / Perfect retention / library compression / residual redundancy) +
  `FigS_Tstar_tradeoff.{png,pdf}` (quality-efficiency tradeoff scatter, ② landing in the optimal corner) + `FigS_Tstar_values.tsv`. For the paper supplement.
  **▶ Next: enter Stage-2 (hero-FP/hero-raw/④no_stratify/⑤no_repair/⑥naive @aL=aS=0.80) + full-dimension evaluation.**

## 8. Visualisation (supplement figures) quick-reference
> For the full "how it is drawn / how to read it" see `4_plotting/README.md`. To redraw: `conda activate repeat && python 4_plotting/plot_tstar.py`.
- **Sole data source**: the three RLB rows of `3_select/AD_crosstable.tsv`, using 4 columns: PerfGood / Perfect / Seq_count / Redun_c80cov80_pct. The plotted values are also saved to `4_plotting/FigS_Tstar_values.tsv`.
- **Colours**: ① grey `#B6B6B6` | **② red `#C44E52` (the chosen setting, highlighted throughout with a dark-red outline)** | ③ blue `#4C72B0`.
- **Figure 1, `FigS_Tstar_selection` (2×2, x = 5 species, grouped bars = ①②③)**:
  - (a) PerfGood retention % = `PerfGood/①×100` (**the quality gate**; ② and ③ hug the 100% dashed line = pass)
  - (b) Perfect retention % = `Perfect/①×100` (**the cost**: ② is slightly lower, maize 91.9%, but this is only a Perfect→Good demotion, not a loss)
  - (c) Library compression % = `(1−Seq/①)×100` (② highest)
  - (d) Residual redundancy % = `Redun_c80cov80_pct` (① highest / ② lowest / ③ in between)
  - ⚠ The y axes of (a) and (b) are truncated (starting at 90/88) to magnify differences near 100%, as is conventional for retention plots.
- **Figure 2, `FigS_Tstar_tradeoff` (two scatter panels, y = PerfGood retention %)**: left x = compression % (optimum = top right), right x = residual redundancy % (optimum = top left); small points = individual species, large markers = the mean (a diamond for ②). **② lands in the optimal corner of both panels.**
- **How to read it, in summary**: (a) quality is preserved → (c) compression is strongest and (d) redundancy is lowest → choose ②; (b) is the only cost, and it is not a substantive one. The final caption text is in README §5.
