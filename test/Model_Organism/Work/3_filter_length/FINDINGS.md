# RLB Length-Threshold Study — Conclusions and Progress (FINDINGS)

**Last updated: 2026-07-02**
Companion documents: `PLAN.md` (the overall plan) · **`EVALUATION_REPORT.md` (the detailed report, written for the manuscript: methods / formulas / exact numeric tables / figure-by-figure caption notes / reproduction)** · `1_FPTE/` (Axis 1, FP) · `2_shortfrag/` (Axis 2, short fragments)

## Overall framework (the two-layer principle)
At study time the value is fixed offline on 5 model organisms using **multi-signal ground truth** (entirely from existing `.out` / GFF / TEsorter output; zero new masking) → at deployment time it lands as a **user-adjustable length parameter plus a recommended default**. The criteria use only the two poles (confident real / confident false) and discard the middle. See `PLAN.md` for details.

---

## Axis 1, the FP criterion — conclusion: length-based FP filtering does net harm and should be removed [decided 2026-07-02]

### How it was tested
- **Multi-signal features for every RLB-full consensus** (`1_FPTE/build_features.py`, 5 species, adversarially verified, zero violations over 51k rows):
  `copy_number` / `n_chroms` (RLB-full `.out` grouped by consensus), `cds_frac` (copies ∩ GFF CDS), `public_frac` (copies ∩ Public `.out`), `has_domain` (the tag in the consensus header, i.e. tag∈{Confirmed,Corrected,Recovered}).
- **Provisional labelling** (the qualitative conclusion is unchanged across 12 sensitivity-sweep settings):
  - `confident_FP  = copy_number≤2  and cds_frac≥0.5 and public_frac≤0.1`
  - `confident_real = copy_number≥10 and n_chroms≥3  and cds_frac≤0.1`
  - everything else = ambiguous (takes no part in fitting the threshold)

### Key results
- **Length has no discriminative power for FP**: AUC=0.39 in pool P1 (domain-bearing class, no domain) and AUC=0.24 in pool P2 (Unknown, no domain) — both <0.5, i.e. worse than random; confident_FP entries are in fact **shorter** (P1 median 690bp vs 1274bp for real elements).
- Across the 5 species the current **4kb rule** tags **3793 entries as Suspected_FP**: of these, **~60% are confident_real, 40% ambiguous, and only 0.1% (4 entries) are confident_FP**; the `>4kb` population is **61% real / 0% FP**.
- True FPs are **rare (only 81 entries in the whole library set), short (median ~680bp), dominated by EDTA (74/81), and sit on CDS (gene-derived)**.
- At 4kb: FP recall 0.054 **<** real elements wrongly killed 0.091 (**it removes more real entries than the FPs it catches**).

### Implications
1. **RLB's 4kb length-based FP rule should be relaxed or removed** (`modules/rating_module/tesorter_scorer.py:399`, `Suspected_FP = no domain + self-reported class ∈ {LTR,LINE,DNA,RC,PLE} + len>4000`).
2. **Do not extend it to Unknown/P2**: long Unknown entries >4kb contain 0 confident_FP and 116 confident_real.
3. **A hero-FP library is most likely harmful**: `RLB-full minus Suspected_FP` would delete mostly real elements → evalB would very likely get worse, which **overturns the premise of Phase C in `STAGE2_PLAN.md`**.
4. **There is no good deployment-time length rule for FP**: the signals that really discriminate (copy number / CDS / Public) require a genome plus annotation, and RLB usually runs before gene annotation, so they are out of reach at deployment time.

### Caveat
The `confident_FP` definition includes `cds_frac≥0.5`, which structurally favours short sequences (a short fragment more easily falls entirely inside a CDS); but the finding that "60% of what the 4kb cut removes is real" is **independent of that definition** (it rests on copy number). There may be an untested "long chimeric artefact" FP mode hiding among the ~12,000 ambiguous entries in P1 (median copy number 85, leaning real; the expected yield is small).

### Outputs (`1_FPTE/`)
- `build_features.py` (feature extraction, re-runnable) · `<sp>/<sp>.features.tsv` (full table) · `<sp>/<sp>.labeled.tsv` (with pole_label)
- `_summary/`: `hist_P1.{png,pdf}`, `hist_P2.{png,pdf}` (length distributions; red = FP, blue = real; the 4kb / Youden / C lines are marked), `dotplot_t_perspecies.{png,pdf}` (per-species fitted thresholds — erratic and far below 4kb), `fp_threshold_summary.tsv`, `sensitivity_sweep.tsv`, `README.md` (methods + cutoffs + how to re-run)

---

## Axis 2, short-fragment noise (short EDTA DNA/MITE) — in progress [started 2026-07-02]

**Motivation**: Axis 1 showed that the real FP/noise is concentrated in **short, gene-derived EDTA fragments**, so that is where the action moved.
**Method**: reuse the `1_FPTE` feature table and add a **containment signal** — for every **short** consensus (seq_len<2000), compute what fraction of its genomic copies lie ≥80% inside some **TE annotation from another source** that is ≥1.5× longer (= fragmentation), together with the number of **independent copies**. Label per **software × class** (fragment noise = high contained_frac + no independent copies; real short element = many dispersed copies + low contained_frac), then run the A length separation → a `--filter_length <sw>:<class>:min:X` recommendation per software:class; **and test, in the same way, whether length is a usable axis for short fragments at all** (it may be as useless as it was for FP).
**Results (completed 2026-07-02; adversarial verification returned PASS_WITH_NITS)**:
- **Length is just as unusable a filtering axis for short fragments** (the same verdict as for FP): what separates noise from real is **containment + copy number**, not length; most short consensus sequences are genuinely independent, multi-chromosome, high-copy **MITE-like elements**, so a blanket `--filter_length min` kills far more real entries than noise (real-like : noise-like ≈ 2:1 to 15:1 across the species).
- **Length AUC per software × class** (how well length separates noise from real): EDTA DNA/MITE **0.758** (weakly usable, and extremely unstable across species: Youden t=229/374/434/915bp; noise median 228 vs 716bp for real), EDTA LTR **0.583** (unusable), EDTA RC 0.829 / EDTA Unknown 0.813 / HiTE Unknown 0.911 (separable, but the noise pool is very small), and most RM2/HiTE cells have zero noise or only weak separation. Stable across the 5 sensitivity scenarios.
- **Implication**: RLB **must not ship length-based short-fragment filtering as a default**; `--filter_length` stays opt-in; if short noise really has to be filtered, filter on **containment / copy number** (which needs annotation and is unavailable at deployment time) rather than on length; short EDTA DNA is the only borderline candidate, and even it is species-unstable, so at most it can be a soft, optional guard.
- **Caveat (to be refined)**: containment is overestimated because self-exclusion failed — `consensus_id` carries the prefix `<software>_<tag>_<id>` while the tool masks use the bare name → longer copies of the same family were wrongly counted as "contained" (~18.6% of short sequences affected in Arabidopsis). The bias runs **conservative with respect to this conclusion** (true containment is lower → even less reason to filter by length); pinning down the exact AUC for EDTA DNA would require fixing this bug and re-running (which would not change the conclusion).
- **Outputs**: `2_shortfrag/{build_containment.py, <sp>/<sp>.sf_features.tsv, _summary/{shortfrag_summary.tsv, shortfrag_perspecies_stability.tsv, lenhist_{EDTA,HiTE,RM2}.{png,pdf}, scatter_cf_cn_*.{png,pdf}, recommended_min_dotplot.{png,pdf}, sf_analyze.py, README.md}}`.

---

## Overall conclusion (both axes, 2026-07-02)
**Length is not a good filtering axis — neither for FP nor for short fragments.** The signals that genuinely distinguish "keep" from "drop" (containment, copy number, CDS, Public coverage) all **require a genome plus annotation**, and RLB usually runs before gene annotation, so none of them is available at deployment time. Therefore:
1. **Remove or relax** the hard-coded 4kb length-based FP rule (`tesorter_scorer.py:399`);
2. **Ship no default length-based filtering** of FP or short fragments; `--filter_tag` / `--filter_length` stay **opt-in**, with the documentation noting that length is a weak axis;
3. Quality filtering, if wanted, should rest on genomic evidence (copy number / CDS / containment) and be done **after annotation**, not by length during library construction.
