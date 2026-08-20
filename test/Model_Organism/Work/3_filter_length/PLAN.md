# RLB Length-Threshold Study Plan (filter_length / FP criteria)

**Goal**: use data to replace RLB's currently hard-coded 4kb FP threshold with an evidence-based recommended default, and to derive a recommended length-filter default for the short-fragment noise of each de novo tool (EDTA above all); both are to be exposed as **user-adjustable parameters** (not hard-wired, because taxa differ widely). The work should also yield the hero-FP supplement for the paper plus a noise profile for each tool.

Workspace: `/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/3_filter_length/`
Upstream context: see `../STAGE2_PLAN.md` (the FP-"discovery" rationale behind Phase B/C).

---

## 1. Guiding principle: study-time ground truth != deployment-time rule (keep the two layers apart)

| | Purpose | Signals available |
|---|---|---|
| **Study-time ground truth** (us, 5 species, offline) | Attach a "real/false" gold-standard label to each sequence as a supervision target | CDS overlap + Public/Repbase homology + genomic copy number / dispersal + cross-tool containment (expensive, but available during the study) |
| **Deployment-time rule** (shipped inside RLB as a default) | Let the user's run decide FP / noise | Only what exists at run time: length + the de novo tool's self-reported class + TEsorter domain status (**CDS is off-limits** — RLB usually runs before gene annotation) |

In essence: use the "expensive" multi-signal ground truth to find a "cheap", user-adjustable recommended length value, then state exactly why that value and where a pure length rule stops working.

---

## 2. FP-decidable pools and populations

The current RLB rule (`modules/rating_module/tesorter_scorer.py:399-407`, verified line by line): `Suspected_FP` = no TEsorter domain hit **and** de novo self-reported class ∈ `{LTR,LINE,DNA,RC,PLE}` **and** len>4000. Long sequences that are `Unknown` / carry no class are currently only tagged `Unverified`.

This study widens the FP-decidable pool into two pools:

- **P1 (the current-rule pool)**: domain-bearing class {LTR,LINE,DNA,RC,PLE} + no domain + long → only the length threshold is re-tuned.
- **P2 (newly included)**: `Unknown` / no class + no domain + long → test whether these should be called FP at all. ⚠️Long Unknown entries may well be genuinely new TEs, so **never apply a blanket cut**; let the multi-signal ground truth arbitrate. If they turn out to be mostly low-copy + high-CDS + absent from Public → that supports relaxing the rule to take P2 in; otherwise P2 stays excluded.
- **Axis 2 (short-fragment noise)**: short fragments per software × per class (especially EDTA `DNA/DT*` and `MITE`).

---

## 3. Ground-truth signals and labelling

| Signal | Axis 1 (P1/P2) | Axis 2 short fragments | Points to "false positive / noise" when… | Source |
|---|:--:|:--:|---|---|
| Copy number + dispersal | primary | primary (positive signal) | few copies, not dispersed | RLB-full `.out` |
| CDS overlap fraction | primary | secondary | most copies fall inside CDS | genome GFF |
| Public coverage fraction | secondary (weak weight) | secondary (weak) | consistently absent from Public | Public `.out` |
| Contained in a longer TE from another source + no independent copy | — | primary | only ever a fragment, never independent | cross-tool `.out` |
| TEsorter domain status | gate (no domain) | secondary | no domain at all | `.cls.tsv` |

**Labelling (poles only; the middle is discarded)**:
- True FP / noise = few copies **and** (high CDS or high containment) **and** low Public **and** no domain;
- True element = many dispersed copies **and** (has a domain, or high Public, or low CDS); even when contained inside a longer element, an entry with its own high copy number still counts as a real short element.
- Ambiguous, middle-ground entries take no part in fitting the threshold.
- Note: signals such as "no independent copy" and "Public coverage" are knowable only after masking, so they are **used at study time only and never enter the deployment rule**.

---

## 4. Criteria for setting the value

- **A (primary, zero new masking)**: within each pool / each software × class, find the **length separation point** between confident true FP and confident true elements (length classifier, max-F1 / Youden's J).
- **C (conservative fallback)**: a high quantile of the true-element length distribution (e.g. 95%), erring towards killing fewer real elements.
- **B (one confirmation run, not a sweep)**: build the hero library at the final threshold, **re-mask each species once, for real**, and compare `evalB(hero)` against `evalB(RLB-full)`: Precision must go up while Sensitivity essentially holds. This step automatically includes the "gap-filling" effect of RepeatMasker's overlap arbitration, which makes it strict; the cost is the 5 hero maskings that were planned anyway.
- Check stability species by species to avoid overfitting to a single species; the final deliverable is a narrow interval spanning "recommended value (A/B) ~ conservative value (C)".

---

## 5. Data and paths (5 species; `<sp>`∈{Arabidopsis_thaliana, Danio_rerio, Drosophila_melanogaster, Oryza_sativa, Zea_mays}; the maize genome basename is Zea_mays_normalized)

| Data | Path |
|---|---|
| RLB-full library (consensus) | `Work/1_TE_lib/5_repair_cluster/<sp>/*.fa` |
| RLB-full genome mask | `<sp>/RM/5_repair_cluster_RM/result/<G>.fa.out` |
| Public mask | `Work/1_TE_lib/1_Public/<sp>/<G>.fa.out` (or `<sp>/RM/1_Public_RM/result/`) |
| Per-tool masks | `Work/1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<sp>/<G>.fa.out` |
| CDS (GFF) | `<sp>/1_Genome/normalized/<sp>.gff` (Danio: `1_Genome/Danio_rerio.gff`; Zea: `1_Genome/Zea_mays.gff3`) |
| TEsorter classification | `<sp>/TE_lib/RLB/step1/with_repair/02.denovo_db/{EDTA,HiTE,RM2}/<SW>.cls.tsv` |

**Confirmed: everything is already-existing data; Steps 1–4 require zero new masking.**

---

## 6. Execution pipeline

- **Step 1, build the feature table**: one row per RLB-full consensus; columns = length / software / self-reported class / TEsorter domain status / current FP tag, copy_number, n_scaffold (dispersal), cds_frac, public_frac, contained_frac, independent_copies. Output `3_filter_length/1_features/<sp>.consensus_features.tsv`.
- **Step 2, assign pole labels**: label every entry {confident_FP, confident_real, ambiguous} by the rules in §3; short fragments on Axis 2 additionally get {fragment_noise, real_short, ambiguous}. Output `2_labels/<sp>.labels.tsv`.
- **Step 3, A: length separation**: produce a length separation point plus a separation-quality measure (AUC/F1) for P1, for P2, and for Axis 2 (each software × class). Output `3_separation/`.
- **Step 4, stability + fixing the value**: aggregate across the 5 species and report the recommended value (A) + the conservative value (C) + a per-species table. Output `4_threshold/recommended.tsv`.
- **Step 5, B: one confirmation run**: build hero (drop FP above the threshold [+ Axis 2]) → mask each species once → evalB(hero) vs evalB(full). Output `5_confirm/`.
- **Step 6, land the parameters**: fix `--fp_min_length` (replacing 4kb) [+ widening the pool to P2 / `--fp_exempt_classes`] and the `--filter_length` default; patch the RLB source (small: argparse + pass-through).
- **Step 7, figures**: length-separation plots, per-software noise profiles (length × class), and the evalB gain plot for hero vs full. Output `6_plots/`.

---

## 7. Source-code changes (once the study has fixed the values)

- `RepLibBuilder.py`, `evaluate` subcommand: add `--fp_min_length` (default = the value from this study) [+ `--fp_exempt_classes`]; `evaluator.py` passes it through to `diagnose_score_and_repair`, replacing the `4000` at `tesorter_scorer.py:399`; if P2 is taken in, relax the class gate on line 399 (or add a parallel branch).
- `--filter_length` already exists; we only supply the recommended default derived here (documentation / examples).

---

## 8. Known risks and mitigations

1. **Public is incomplete** → "absent from Public" is used only as a weak corroborating signal, never as a conviction on its own (this protects the value of de novo discovery of genuinely new TEs).
2. **Collateral damage to RC/Helitron** (~80% of what the current rule catches is effectively a Helitron filter) → treat this as a hypothesis to test; the data decide whether `--fp_exempt_classes RC` is warranted.
3. **Long Unknown entries killing genuinely new TEs** → P2 must be adjudicated by the multi-signal ground truth, not by length alone.
4. **Subtractive re-annotation underestimates coverage** (RepeatMasker fills the gap) → do not fit the value with a subtractive sweep; approach B confirms it with one genuine re-masking run.
5. **Overfitting to 5 species** → per-species stability checks plus the conservative value as a fallback.
