# FP length-separation analysis (Step 2 labeling + Step 3 A/C)

**Status: PROVISIONAL.** All pole cutoffs below are adjustable and were chosen by
hand for a first pass; a sensitivity sweep is included so the conclusions can be
judged for robustness. Re-run instructions at the bottom.

## Question
For the two FP-candidate pools —
- **P1** = domain-bearing *class* (LTR/LINE/DNA/RC/PLE) but **no domain detected**
- **P2** = **Unknown / no-class** and **no domain**

— find the consensus-length threshold `t` (rule: `seq_len > t  =>  FP`) that best
separates true FPs from true elements, where the FP/real poles are defined by **multi-signal
ground truth, NOT by length** (so length stays an independent test variable).

## STEP 2 — confident poles (PROVISIONAL cutoffs)
Eligible rows = `fp_pool in {P1,P2}` (pool==none excluded).

```
confident_FP   = copy_number <= 2   AND cds_frac >= 0.5  AND public_frac <= 0.1
confident_real = copy_number >= 10  AND n_chroms >= 3    AND cds_frac  <= 0.1
else           = ambiguous   (excluded from threshold fitting)
```
Rationale: a true FP (e.g. a gene/CDS-derived or single-locus artifact) is expected to
have few genomic copies, high CDS overlap, and low overlap with the public TE mask;
a true element recurs in many copies across many chromosomes and does not sit on CDS.

Pole counts (eligible):

| pool | confident_FP | confident_real | ambiguous |
|------|-------------:|---------------:|----------:|
| P1   | 74           | 25047          | 12167     |
| P2   | 4            | 5264           | 1015      |

The confident_FP pole is small (strict definition); confident_real dominates.

## STEP 3A — length as an FP classifier (Youden's J), per-species + combined
`t_youden` maximizes J = TPR + TNR − 1 for the rule `len>t => FP`; `t_f1` maximizes
F1; `auc` = Mann-Whitney probability that a confident_FP is *longer* than a
confident_real. See `fp_threshold_summary.tsv`.

**Headline result — length does NOT separate FP from real in the assumed direction.**
- AUC is **below 0.5 in every pool and species** (P1 combined AUC=0.39, P2=0.24).
  i.e. confident_real elements are on average **longer**, not shorter, than
  confident_FP. Length carries essentially *reverse* signal for "long => FP".
- Length medians confirm it: P1 confident_FP median **690 bp** vs confident_real
  **1274 bp**; P2 confident_FP median **234 bp** vs confident_real **461 bp**.
  Only 4 / 78 confident_FP genome-wide exceed 4000 bp.
- Because of this the Youden-optimal `t` collapses to a tiny value (~95–125 bp,
  TPR≈1, TNR≈0) — a degenerate "call everything long => FP" that has no real
  discriminative power. Per-species `t` is therefore unstable (95–2394 bp in P1),
  which is itself a symptom that length is not a usable FP axis here.

The multi-signal confident_FP pole is dominated by **short, gene/CDS-derived**
false positives. A high-length cut targets a *different* (long chimeric/concatenated)
FP mode that this pole does not contain — so the two signals are largely orthogonal.

## STEP 3C — conservative length (95th pct of confident_real)
`t_p95_real` = length below which 95% of confident_real fall (keep-most-real cut):
- **P1 combined ≈ 4939 bp**, **P2 combined ≈ 2616 bp** (per-species P1 range
  3173–5713 bp). A conservative real-preserving P1 cut is therefore *above* 4000,
  ~5000 bp — but it would catch almost no additional FP.

## Current hardcoded 4000 bp line — how it splits the confident poles
| pool | FP-recall @4kb (good) | real-kill @4kb (bad) |
|------|----------------------:|---------------------:|
| P1   | **0.054**             | **0.091**            |
| P2   | **0.000**             | **0.022**            |

In both pools the 4 kb line **removes more true elements than it catches true FPs**
(real-kill > FP-recall) — a worse-than-random trade on the confident poles.

## P2 FOCUS — is long-Unknown a true FP or a true element?
Confident-labeled P2 by length band:

| length band | confident_FP | confident_real |
|-------------|-------------:|---------------:|
| all         | 4            | 5264           |
| > 2000 bp   | 0            | 427            |
| > 3000 bp   | 0            | 202            |
| > 4000 bp   | 0            | 116            |
| > 6000 bp   | 0            | 46             |

**Long Unknown consensus are essentially all true elements.** All 4 confident_FP in P2 are
short (126–401 bp). **=> Widening the length rule to P2 is NOT warranted**: it would
delete real (as-yet-unclassified) elements and catch no confident FP.

## Sensitivity
See `sensitivity_sweep.tsv` — each pole cutoff perturbed one at a time.
The qualitative conclusion is robust: P1 AUC stays 0.37–0.42 and P2 AUC 0.16–0.26
(both < 0.5) across every perturbation. The only variant that pushes P1 `t_youden`
up to ~3482 bp is `CN_FP=1` (confident_FP requires copy_number<=1) — but that AUC is
still 0.42 < 0.5, i.e. the "high t" there is fit on 50 mostly-short FPs against a
longer-real background and remains non-discriminative. No cutoff choice makes length
a good FP separator or justifies the 4 kb rule.

## Recommendation (PROVISIONAL — for user review)
- The current global 4000 bp length filter is **not supported** by the confident
  poles: in P1 and P2 it kills more real than FP. Do **not** extend it to P2.
- If a length guard is kept at all, use the conservative C value (P1 ~5000 bp) whose
  only job is to trim the extreme-length tail while preserving ≥95% of real; do not
  treat length as a primary FP filter for these pools.
- Better FP discrimination for P1/P2 comes from the multi-signal axes themselves
  (copy_number, cds_frac, public_frac), not length.

## Outputs
- `fp_threshold_summary.tsv` — pool, species, n_FP, n_real, t_youden, t_f1,
  t_p95_real, auc, J, tpr, tnr, f1, rec4k(FP-recall@4kb), kill4k(real-kill@4kb)
- `sensitivity_sweep.tsv` — combined t/auc per pool under perturbed cutoffs
- `hist_P1.{png,pdf}`, `hist_P2.{png,pdf}` — overlaid confident_FP vs confident_real
  length histograms with t_Youden, 4 kb, and C(p95_real) marked
- `dotplot_t_perspecies.{png,pdf}` — per-species fitted t (dot size ~ n_FP)
- `<species>/<species>.labeled.tsv` — feature table + `pole_label` column

## Re-run with different cutoffs
```
ssh qtp
source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat
cd .../3_filter_length/1_FPTE/_summary
# edit the DEF dict at the top of fp_len_analysis.py:
#   DEF = dict(CN_FP=..., CDS_FP=..., PUB_FP=..., CN_R=..., NCHR_R=..., CDS_R=...)
python fp_len_analysis.py      # regenerates all TSV/PNG/PDF + labeled.tsv
```
Env note: `repeat` has numpy+matplotlib only (no pandas/scipy); the script is
pure-numpy by design.
