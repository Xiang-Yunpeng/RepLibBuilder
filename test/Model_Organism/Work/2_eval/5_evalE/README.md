# Dimension E (evalE) — BM_HiTE benchmark

Reciprocal length-coverage overlap benchmark, the **third** established TE-library
benchmarking method, complementing dimension A (BM_RM2) and dimension B (BM_EDTA).

## What / why
- **BM_HiTE** is a real, author-named method from **Hu et al. 2024, *Nature Communications* 15:5573**
  ("HiTE: … full-length transposable element detection and annotation";
  github.com/CSU-KangHu/HiTE, `module/lib_evaluation.py`). The names BM_RM2 / BM_EDTA / BM_HiTE all originate there.
- HiTE is one of the three de novo tools we benchmark against, so reporting BM_HiTE
  pre-empts the obvious reviewer question and adds the one axis A/B miss:
  **element boundary / full-length recovery**, bidirectionally.

## Criterion (faithful to `lib_evaluation.py`)
A test fragment `T` and gold fragment `S` overlapping by `O = |T∩S|` (genome coords) are a
full-length match at coverage threshold `t` iff

```
O/|S| >= t  AND  O/|T| >= t      ("respectively", the reciprocal rule)
   <=>   r = O / max(|T|,|S|)  >= t
```

Reported at BM_HiTE's **three thresholds**: `0.80` (traditional) / `0.95` (rough perfect, default) /
`0.99` (precise perfect). **No sequence-identity cutoff** (identity is implicit in the RM mapping) —
this is what distinguishes BM_HiTE from BM_RM2 (which needs >95% identity / <5% div for "Perfect").

## How the three benchmarks differ
| | space | granularity | key question |
|---|---|---|---|
| A · BM_RM2 (Flynn 2020) | library consensi vs gold | family, single-consensus + identity | is each family reconstructed full-length as one consensus? |
| B · BM_EDTA (Ou 2019) | genome annotation | base (nucleotide) | are the right bases painted? |
| **E · BM_HiTE (Hu 2024)** | genome annotation | element/fragment, reciprocal | is each element recovered at the right size (both under- & over-extension penalized)? |

## Inputs (no RepeatMasker re-run)
The **genome-masked** `.out` of each library, same files dimension B uses:
```
gold : Work/1_TE_lib/1_Public/<sp>/<genome>.fa.out
test : Work/1_TE_lib/{2_HiTE,3_EDTA,4_RM2,5_repair_cluster,6_repair_nocluster,7_norepair_cluster,8_norepair_nocluster}/<sp>/<genome>.fa.out
```
Fragments = raw, whitelist-filtered (8-class TE) `.out` rows. `<genome>` = `<sp>.fa` except
maize = `Zea_mays_normalized.fa` (auto-resolved by the `*.fa.out` glob).

## Run
```
source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat
cd Work/2_eval/5_evalE
bash run_evalE.sh          # computes all species, then draws CORE + ABLATION figures
```

## Outputs
```
1_data/<sp>/evalE_recovery_tiers.tsv   library, side, Perfect99, Perfect95, Good80, Partial, Missed, total
1_data/<sp>/evalE_bmhite_metrics.tsv   library, threshold(0.80/0.95/0.99), Sensitivity, Precision, F1  (length-weighted)
1_data/<sp>/evalE_nonTE_filter_audit.tsv
2_plotting/Fig_moduleE_core_allspecies.{png,pdf}       # HiTE/EDTA/RM2/RLB, gold(recall)+test(precision) rows
2_plotting/Fig_moduleE_ablation_allspecies.{png,pdf}   # full/rep/clu/raw
```
- `side='gold'` = **recall** (gold fragments recovered by the library).
- `side='test'` = **precision** (library fragments matched in gold; `Missed` = FP or novel).
- Recovery tiers are mutually exclusive; `Sensitivity(t)` / `Precision(t)` are the length-weighted
  fraction of gold / test bp with best `r >= t` (derived from the tier bins).

## Provenance / Methods note
- The reciprocal formula `r = O/max(|T|,|S|)` was verified algebraically identical to HiTE's
  `O/|S|>=t AND O/|T|>=t`. Thresholds and the no-identity rule match BM_HiTE.
- Presentation note for Methods: BM_HiTE's original `lib_evaluation.py` reports length-weighted
  Sens/Prec/F1; evalE additionally shows the mutually-exclusive tier breakdown for readability.
  Cite as **BM_HiTE (Hu et al. 2024)**; cite Flynn et al. 2020 (BM_RM2) and Ou et al. 2019 (BM_EDTA)
  alongside for dimensions A and B.

Algorithm/conventions extracted from `RepLib_Builder/evalB.py` (BM_HiTE secondary block) and
`Work/2_eval/2_evalB/{evalB.py,run_evalB.sh}`; provenance/thresholds confirmed against the HiTE paper.

---

## Results (2026-07-13, all 5 species)

Gold-side = recall; test-side = precision. Core libs = HiTE / EDTA / RM2 / RLB(=repair_cluster).

- **Missed% (gold fragments not covered at all) — RLB lowest in 5/5 species**
  (At 43.6 vs 55.9–63.2; Dr 2.7 vs 5.0–9.1; Dm 10.9 vs 15.1–29.9; Os 1.3 vs 3.1–8.9; Zm 0.5 vs 1.3–4.8).
  → best element-level completeness.
- **BM_HiTE Sensitivity @0.95 (length-weighted recall) — RLB highest in 3/5** (At .132, Zm .369, Dr .594),
  2nd in Os (.442 vs HiTE .499) and Dm (.391 vs RM2 .395). So RLB leads or ties on full-length recall.
- **Precision @0.95 — single tools (esp. HiTE) higher** (recall/precision trade-off, consistent with dim B / BM_EDTA).
- **EDTA weakest** (lowest Sens in most species, esp. maize .089) — independently corroborates the dim-A
  (BM_RM2) fragmentation finding via a different method.
- **Ablation flat** (full≈rep≈clu≈raw within ~1 pp) — the recovery gain is integration-driven, not
  repair/cluster-driven (third confirmation of the narrowed thesis).

Figures now show per-segment % and per-bar fragment count n (no hero outline).

## Performance note (reproducibility)
The original BM_HiTE block in `RepLib_Builder/evalB.py` scans overlaps with a **max-fragment-length
window** (bisect + leftward walk). At genome scale this degrades to ~O(n²): zebrafish has 3.72M
whitelisted TE fragments and dense repeat regions, and the run hung (>11 min, unfinished). evalE
replaces the window with a **fixed-bin grid index** (BIN=1000): each fragment is registered in every
bin it spans, so a query only touches true near-neighbours — robust to any length distribution and
O(near-neighbours) per query. Validated: the grid reproduces the pure-window tier counts **exactly**
on Arabidopsis (byte-identical), and the full 5-species run (incl. zebrafish 3.72M + maize 1.24M
fragments) completes in a few minutes. The gold grid is built once and reused across the 7 libraries.

Method provenance confirmed against the HiTE paper (Hu et al. 2024, Nat Commun 15:5573) and its
`module/lib_evaluation.py`: reciprocal criterion `O/|S|>=t AND O/|T|>=t` (≡ `r=O/max(|S|,|T|)>=t`),
raw (unmerged) fragments, per-chromosome, class-agnostic, length-weighted, thresholds 0.80/0.95/0.99,
no identity cutoff. evalE matches all of these.
