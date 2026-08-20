# 2_shortfrag/_summary — short-fragment labeling + length-separation (RLB axis-2)

**STATUS: PROVISIONAL.** Cutoffs below are working defaults, sensitivity-swept
(see `sensitivity_sweep.txt`); the verdicts are robust to the sweep but the
labels themselves are heuristic, not ground truth.

## Question
Among SHORT consensus (`is_short==True`, i.e. `seq_len < 2000`), is **length**
a usable filtering axis to tell *noise fragments* (a short consensus that is
really a contained piece of a longer element) from *real short elements*
(MITE-like, many independent copies)?  Focus: **EDTA DNA / MITE**, but all
software x class covered.  We mirror the FP study's honesty rule: length is only
declared usable if the data show it, via the AUC of length separating the two
confident label sets.

## PROVISIONAL cutoffs (confident labels; ambiguous rows excluded from fitting)
```
noise_fragment := contained_frac >= 0.80  AND  n_independent_copies <= 2
real_short     := copy_number   >= 10     AND  n_chroms >= 3  AND  contained_frac <= 0.20
ambiguous      := everything else (incl. contained_frac == NA)   -> EXCLUDED
```
The two rules are mutually exclusive (contained_frac >=0.8 vs <=0.2).

## Method
- Pool the 5 species' `<sp>.sf_features.tsv`, keep `is_short==True`.
- Label each row noise / real / ambiguous by the cutoffs above.
- Per **software x class**: count noise vs real.
- A (length-as-classifier): rule `len < t => noise`. Scan every observed length
  as candidate `t`, pick the MIN-length `t` maximizing **Youden's J**
  (=sens+spec-1). Report J, F1, sens, spec.
- **length-usability = AUC** that length separates noise from real
  (Mann-Whitney; AUC = P(len_noise < len_real)). Verdict:
  `|AUC-0.5| < 0.10` -> **length NOT usable** (recommended_min_len = "length not usable");
  `0.10-0.20` -> weak; `>=0.20` -> usable.
- Per-species stability of `t` and AUC (`shortfrag_perspecies_stability.tsv`).
- Cutoff sensitivity sweep on EDTA DNA & EDTA LTR (`sensitivity_sweep.txt`).

## VERDICT — is length a usable axis? (honest, per the FP rule)
**Mostly NO / at best weak-and-unstable. A hard-coded `--filter_length` default
is NOT justified.** The noise-vs-real difference is driven by
**containment + copy number, not length.**

- **EDTA LTR: length NOT usable** (AUC 0.583 pooled; 0.48-0.72 per species).
  Noise and real short LTR consensuses overlap almost completely in length; the
  discriminator is containment (see scatter). Do NOT length-filter EDTA LTR.
- **EDTA DNA / MITE (focus): AUC 0.758 pooled ("usable"), but this is
  MODEST and NOT species-stable and F1 is poor (0.35).** The Youden min-length
  is wildly species-dependent: Arabidopsis 229, Danio 374, Zea 434, Oryza 915 bp
  (AUC 0.66-0.97). Confident noise pool is small (352) vs real (2657). So even
  where length "helps", it helps weakly and a single global cutoff would either
  leak noise or discard real MITEs in some species. Treat the pooled
  `recommended_min_len=351` as an illustrative UPPER-soft-bound only, never a
  hard default; containment/copy filters are the correct tool.
- HiTE Unknown (AUC 0.911) and EDTA RC/Unknown (0.83/0.81) are the only
  reasonably clean length-separable cells, but noise counts are small.
- Most other software x class cells have **0 confident noise** (RM2 DNA, EDTA
  LINE, all rRNA/tRNA/snRNA, most HiTE non-DNA) -> length question is moot;
  short calls there are essentially all "real"-labeled.
- Sweep: EDTA DNA AUC stays 0.72-0.78 and EDTA LTR 0.56-0.62 across all 5
  cutoff scenarios -> the verdict is robust to cutoff choice.

Bottom line: **filter short fragments by containment/copy-number, not by a
length threshold.** Length is only a soft tie-breaker for EDTA DNA/RC/Unknown
and HiTE Unknown, and even there must be species-aware.

## Files
- `shortfrag_summary.tsv`          — per software x class: counts, medians, AUC, verdict, Youden t, J/F1/sens/spec, recommended_min_len
- `shortfrag_perspecies_stability.tsv` — per-species Youden t + AUC (cells with both classes)
- `sensitivity_sweep.txt`          — EDTA DNA/LTR AUC across 5 cutoff scenarios
- `lenhist_<sw>.{png,pdf}`         — overlaid noise-vs-real length histograms (dashed = recommended_min_len)
- `scatter_cf_cn_<sw>.{png,pdf}`   — contained_frac vs copy_number colored by label (dotted = cutoff lines)
- `recommended_min_dotplot.{png,pdf}` — per software x class recommended_min_len (x = length not usable)
- `sf_analyze.py`, `sf_sweep.py`   — generators (re-runnable, read-only inputs)

## Re-run
```
source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat
cd /data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work/3_filter_length/2_shortfrag/_summary
python3 sf_analyze.py     # summary + stability + all plots
python3 sf_sweep.py       # cutoff sensitivity sweep
```
To change cutoffs edit the `NOISE`/`REAL` dicts at the top of `sf_analyze.py`.
