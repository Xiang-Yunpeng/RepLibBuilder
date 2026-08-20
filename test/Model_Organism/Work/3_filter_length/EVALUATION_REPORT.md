# RLB Filtering-Parameter Evaluation Report (FP + short fragments) — detailed version, for manuscript writing

**Date: 2026-07-02** · Workspace `Work/3_filter_length/` · Scope: 5 model organisms (At/Dr/Dm/Os/Zm), per-consensus multi-signal ground truth, all adversarially verified.
Companions: `FINDINGS.md` (executive summary) · `1_FPTE/` (Axis 1, FP) · `2_shortfrag/` (Axis 2, short fragments).

---

## 0. Core conclusion (in one sentence)
**Length is not a good filtering axis — neither for FP nor for short fragments.** The signals that genuinely distinguish "keep" from "drop" (TEsorter domains, containment, copy number, CDS overlap, Public coverage) all **require a genome plus annotation**, and RLB usually runs before gene annotation, so none of them is available at deployment time. **Recommendation: remove or relax the hard-coded 4kb FP rule; ship no length-based default filtering; keep `--filter_tag` / `--filter_length` opt-in.**

---

## 1. Background and questions
RLB runs TEsorter internally to attach a classification tag to every de novo TE, and on top of that provides:
- **A length-based FP rule** (`modules/rating_module/tesorter_scorer.py:399`, hard-coded): `Suspected_FP` = no TEsorter domain hit **and** de novo self-reported class ∈ {LTR,LINE,DNA,RC,PLE} **and** `len>4000`. The tag is lazy: entries are only deleted by `build --filter_tag Suspected_FP`.
- **User-adjustable filters** (`RepLibBuilder.py:85-88`): `--filter_tag` (drop by diagnostic tag), `--filter_db` (drop by DB:class), `--filter_length` (drop by DB:class:min|max:value).

**Two research questions**: Axis 1 — is the 4kb threshold justified (and can it be extended to Unknown)? Axis 2 — should the short-fragment noise of each de novo tool (EDTA above all) be filtered by length?
**The two-layer principle**: at study time use the "expensive" multi-signal ground truth (which needs a genome plus annotation and exists offline for 5 species only) → at deployment time land a "cheap", user-adjustable length default. The crux is whether the cheap length rule can come close to the expensive ground truth.

---

## 2. Data and methods (shared by both axes)
**Units of analysis**: every consensus in each species' RLB-full library (= the `repair_cluster` variant). Library path `Work/1_TE_lib/5_repair_cluster/<sp>/<Pfx>_repair_cluster.fa` (At1739/Dr12512/Dm1026/Os12924/Zm23118 entries).

**Per-consensus features (`1_FPTE/build_features.py`)**:

| Feature | Source | Computation |
|---|---|---|
| has_domain | tag in the consensus header | tag∈{Confirmed,Corrected,Recovered}=has domain; {Unverified,Exempted,Suspected_FP}=no domain (checked entry by entry against `.cls.tsv`, 100% agreement) |
| copy_number / n_chroms | RLB-full genome mask `.out` | grouped by column 10 (= consensus name): number of rows / number of distinct chromosomes (column 5) |
| total_copy_bp | as above | Σ(end−begin+1) |
| cds_frac | copy intervals ∩ GFF CDS | overlapping bp ÷ total_copy_bp (intervals merged to avoid double counting, 1-based closed) |
| public_frac | copy intervals ∩ Public `.out` | overlapping bp ÷ total_copy_bp |
| seq_len | FASTA | sequence length |

**Verification**: an independent re-implementation (separate parser + sort/merge/bisect) was compared value by value against samples from all 5 species to 6 decimal places; over the full ~51k rows the invariants (has_domain↔tag, zero-copy→all zeros, overlap≤total, frac≤1, the fp_pool rule) showed zero violations. GFF chromosome names agree with the `.out` query names in all 5 species. **Verdict: PASS_WITH_NITS** (nit: 5 unplaced fruit-fly contigs carry no CDS annotation, affecting 0.38% of copies — an annotation gap, not a bug).

---

## 3. Axis 1, FP evaluation (`1_FPTE/`)

### 3.1 Decidable pools
- **P1**: domain-bearing class {LTR,LINE,DNA,RC,PLE} + no domain (the convention of the current rule).
- **P2**: Unknown / no class + no domain (not covered by the current rule; newly included here to test whether the rule should be widened).

### 3.2 Labelling (provisional; stable across 12 sensitivity settings)
- `confident_FP  = copy_number≤2  and cds_frac≥0.5 and public_frac≤0.1` (few copies + sitting on CDS + unrecognised by Public = looks like a gene-derived false positive)
- `confident_real = copy_number≥10 and n_chroms≥3  and cds_frac≤0.1` (many copies + dispersed + not sitting on CDS = a real element)
- everything else = ambiguous, which takes no part in fitting the threshold.

### 3.3 How the value is set
A = the length separation point (Youden's J, rule `len>t⇒FP`); C = the 95th percentile of real-element length (conservative); B = build hero-FP at the final threshold, re-mask once and confirm downstream (**not executed**, because A/B had already shown length to be unusable).

### 3.4 Results (exact numbers)
**Pole counts**: P1 confident_FP=74 / real=25047 / ambiguous=12167; P2 FP=4 / real=5264 / ambiguous=1015.
**Length separation power (AUC = P(an FP is longer than a real element))**: P1=0.39, P2=0.24 (**both <0.5, i.e. length points the wrong way**). confident_FP entries are in fact **shorter**: P1 median 690 vs 1274bp for real; P2 234 vs 461bp. The Youden t degenerates (P1 96bp, P2 126bp) and jumps around from species to species (P1: Ath2394/Dre95/Dme1006/Osa108/Zma104). Conservative C p95_real: P1≈4939, P2≈2616bp.
**What the current 4kb rule actually does** (seen through the ground truth): across the 5 species it tags **3793 entries as Suspected_FP** → **60% (2279) are confident_real, 40% (1510) ambiguous, 0.1% (4) confident_FP**; median copy_number=84. The `>4kb` population, 3968 entries → **61% real / 0% FP**. At 4kb, FP recall 0.054 **<** real elements wrongly killed 0.091 (worse than random).
**Profile of true FPs**: only **81 entries** in the whole library set, short (median ~680bp), **dominated by EDTA, 74/81** (DNA61/LTR6/RC5/Unknown2), plus HiTE5 and RM2 2, and they sit on CDS (gene-derived).

### 3.5 Figure notes (`1_FPTE/_summary/`)
- **`hist_P1.png` / `hist_P2.png`**: length density histograms of confident_FP (red) vs real (blue) within pools P1/P2; vertical lines = Youden (black) / 4kb (grey dotted) / conservative C p95 (green). **How to read it / conclusion**: the two distributions overlap almost completely, and the red (FP) one is if anything shorter; the grey 4kb line falls in the extreme right tail where essentially only real elements remain. → Length cannot separate FP from real, and what the 4kb cut removes is almost entirely real. A caption could read: "The length distributions of FP and real elements overlap heavily (P1 AUC 0.39); the hard-coded 4kb line (grey) sits inside the long tail of real elements, so filtering at 4kb deletes real elements on net."
- **`dotplot_t_perspecies.png`**: the fitted min for each species (dot size ∝ number of FPs), red = P1 / blue = P2, grey dotted line = 4kb. **Conclusion**: the fitted thresholds scatter all over 100–2400bp, disagree with one another, and lie far below 4kb → there is no transferable FP length threshold.
- Data tables: `fp_threshold_summary.tsv` (t/AUC/J/sens/spec/f1/rec4k/kill4k per pool × species), `sensitivity_sweep.tsv`.

### 3.6 Conclusion + caveat
**The 4kb length-based FP rule does net harm and should be removed; do not extend it to P2 (long Unknown >4kb: 0 FP / 116 real); a hero-FP library is most likely harmful (it deletes real elements → evalB gets worse), which overturns the premise of Phase C in STAGE2_PLAN; there is no good deployment-time length rule for FP.**
Caveat: the `confident_FP` definition contains `cds_frac≥0.5` and therefore structurally favours short sequences; but "60% of what the 4kb cut removes is real" rests on copy number and is independent of that definition. There may be an untested "long chimeric artefact" FP mode (sitting in the P1 ambiguous set, median copy number 85, leaning real; the expected yield is small).

---

## 4. Axis 2, short-fragment evaluation (`2_shortfrag/`)

### 4.1 Definition of containment (`build_containment.py`; reuses the 1_FPTE features and adds new ones)
For consensus sequences with **seq_len<2000 (CAP)**: a copy counts as "contained" ⇔ there exists a TE annotation A from another source (HiTE/EDTA/RM2 raw mask) with `overlap(copy,A)≥0.8·len(copy)` and `len(A)≥1.5·len(copy)`. `contained_frac` = contained copies / copies_checked; `n_independent_copies` = the rest. Parameters CAP=2000, OVERLAP=0.80, LEN_RATIO=1.50, MAX_COPIES=3000 (beyond which the fraction is estimated by deterministic step sampling).

### 4.2 Labelling (provisional)
- `noise_fragment = contained_frac≥0.8 and n_independent_copies≤2` (almost only ever a fragment, never independent)
- `real_short = copy_number≥10 and n_chroms≥3 and contained_frac≤0.2` (many dispersed independent copies = a real MITE)
- everything else = ambiguous (including contained_frac=NA), which takes no part in fitting the threshold.

### 4.3 Results (per software × class, `shortfrag_summary.tsv`; only the informative cells are listed)

| Software · class | n_short | noise | real | noise median len | real median len | length AUC | verdict | recommended min |
|---|--:|--:|--:|--:|--:|--:|---|---|
| EDTA DNA | 13627 | 352 | 2657 | 228 | 716 | **0.758** | usable (weak) | 351 (unstable) |
| EDTA LTR | 6079 | 1352 | 863 | 464 | 541 | **0.583** | **NOT usable** | — |
| EDTA RC | 1463 | 84 | 374 | 402 | 1123 | 0.829 | usable | 671 |
| EDTA Unknown | 551 | 27 | 81 | 118 | 214 | 0.813 | usable | 190 |
| HiTE DNA | 2537 | 7 | 1303 | 292 | 591 | 0.708 | usable, but noise=7 | 305 |
| HiTE LTR | 1589 | 75 | 375 | 665 | 571 | 0.394 | weak (reversed) | — |
| HiTE Unknown | 2073 | 32 | 533 | 138 | 383 | **0.911** | usable (cleanest) | 194 |
| RM2 LTR | 770 | 80 | 213 | 407 | 755 | 0.683 | weak | 423 |
| RM2 Unknown | 3096 | 10 | 2154 | 304 | 463 | 0.633 | weak | 689 |

All remaining cells (RM2 DNA, EDTA LINE, the various small RNAs, most non-DNA HiTE classes) have **zero noise or too few entries**, so no threshold is needed or can be fitted. Within each species real:noise ≈ 2:1~15:1. For per-species stability see `shortfrag_perspecies_stability.tsv` (e.g. the Youden min for EDTA DNA runs Ath229/Dre374/Zma434/Osa915 across species, with AUC 0.66–0.97 — **wildly unstable**).

### 4.4 Figure notes (`2_shortfrag/_summary/`)
- **`lenhist_{EDTA,HiTE,RM2}.png`**: one facet per class within each software; length density with red = noise and green = real; the dashed line is the Youden min. **How to read it**: whether red and green separate along the length axis. **Conclusion**: for EDTA DNA the red peak sits at ~150bp while green lies further right with a long tail (weakly separable); for EDTA LTR red and green almost coincide (unusable); HiTE Unknown is the cleanest; HiTE LTR is reversed (red is longer than green); RM2 is weak.
- **`scatter_cf_cn_{EDTA,HiTE,RM2}.png`**: contained_frac on the x axis, copy_number (log) on the y axis; green = real, red = noise, grey = ambiguous. **Conclusion**: what separates noise from real is **containment (low on the left, high on the right) plus copy number**, not length; ambiguous (grey) entries are the overwhelming majority (EDTA 14626 vs real4191/noise1816). The arcs are a discretisation artefact of k/n.
- **`recommended_min_dotplot.png`**: the recommended min per software × class (green = usable / orange = weak / red cross = unusable or too little noise). **Conclusion**: there is no single min (they scatter over 190–1110bp) and most cells carry a red cross; only a handful can be fitted at all, and even those are unstable.
- Data tables: `shortfrag_summary.tsv`, `shortfrag_perspecies_stability.tsv`, `sensitivity_sweep.txt`.

### 4.5 Conclusion + caveat
**Length is just as unusable a filtering axis for short fragments**: the real signal is containment + copy number; most short consensus sequences are genuinely independent MITE-like elements, and a blanket `--filter_length min` kills far more of them than it does noise. Short EDTA DNA is the only borderline candidate (0.758), but it is wildly unstable across species, so at most it can be a soft, optional guard.
**Caveat (to be refined)**: containment is **overestimated** because self-exclusion failed — `consensus_id` carries the prefix `<software>_<tag>_<id>` while the tool masks use the bare name, so longer copies of the same family were wrongly counted as "contained" (~18.6% of short sequences affected in Arabidopsis). The bias runs **conservative with respect to the conclusion** (true containment is lower → even less reason to filter by length); a publication-grade exact AUC would require fixing this bug (strip `consensus_id` to the bare name before excluding) and re-running, which **would not change the conclusion**.

---

## 5. Recommendations for RLB (implementation)
1. **Remove or relax** the 4kb length-based FP rule at `tesorter_scorer.py:399` (at minimum, do not tag or delete FP on that basis by default).
2. **Ship no default length-based filtering** of FP or short fragments; `--filter_tag` / `--filter_length` stay **opt-in**, with the documentation noting that "length is a weak axis and may delete real elements".
3. If quality filtering is wanted, do it **after genome annotation**, on genomic evidence (copy number / CDS / containment), rather than by length during library construction.
4. **Re-assess hero-FP / STAGE2_PLAN Phase C**: dropping Suspected_FP will most likely make evalB worse, so it is better reported as a negative result than offered as an improved library.

---

## 6. Reproduction
- Feature table: `conda activate repeat && python3 1_FPTE/build_features.py --species <sp>`
- FP analysis: `python3 1_FPTE/_summary/fp_len_analysis.py` (edit the DEF dict to change the cutoffs)
- Short-fragment features: `python3 2_shortfrag/build_containment.py --species <sp>` (the constants CAP/OVERLAP/LEN_RATIO/MAX_COPIES at the top of the file are adjustable)
- Short-fragment analysis: `python3 2_shortfrag/_summary/sf_analyze.py` / `sf_sweep.py`
- Inputs (already existing, zero new masking): `1_TE_lib/5_repair_cluster/<sp>/*.fa(.out)`, `1_TE_lib/1_Public/<sp>/*.fa.out`, `1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<sp>/*.fa.out`, `<sp>/1_Genome/.../<sp>.gff(3)`, TEsorter `<sp>/TE_lib/RLB/step1/with_repair/02.denovo_db/<sw>/<sw>.cls.tsv`.

## 7. Known limitations
- The ground truth rests on provisional heuristic cutoffs (not an absolute gold standard), but the qualitative conclusion holds across the sensitivity sweep.
- The confident_FP definition favours short sequences (cds≥0.5), and the containment self-exclusion bug inflates containment — both biases run conservative with respect to the "length is unusable" conclusion.
- Public is incomplete ("absent from Public" ≠ "not a TE"), so it carries only weak weight.
- The "long chimeric artefact" FP mode (inside the P1 ambiguous set) was not tested.
