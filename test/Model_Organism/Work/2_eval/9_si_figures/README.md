# Supplementary ablation figures (S7 / S8 / S10) — step notes

This directory does exactly one thing: it takes the four hand-laid-out supplementary figures that used to stack
"core figure + ablation figure" on top of each other, and rebuilds them programmatically as **ablation-only** versions.
The core parts have moved into main-text Figure 4 and are no longer duplicated in the SI.

Outputs (all PNGs at 300 dpi):

| SI number | File | Dimension / benchmark | Metric plotted | Bar structure |
|---------|------|-------------|----------|----------|
| S7 | `FigS7_BM_RM2_ablation.{pdf,png}` | Dimension A / BM_RM2 | Gold-standard families counted by recovery tier | 5 species x 4 variants, each bar a 4-segment stack |
| S8 | `FigS8_BM_EDTA_ablation.{pdf,png}` | Dimension B / BM_EDTA | Base-level Sensitivity / Precision / F1 | 5 species x (3 metric groups x 4 variants) = 12 bars |
| S10 | `FigS10_BM_RLB_ablation.{pdf,png}` | Dimension C / BM_RLB | Matched gold-standard families counted by classification outcome | 5 species x 4 variants, each bar a 6-segment stack |

S9 (the remaining three BM_HiTE panels) is **not in this directory**; it was finished in the previous round:
`../5_evalE/9_si_figure/Fig_SI_BM_HiTE_remaining3.{pdf,png}`.

The four variants (a 2x2 factorial) are always:

| Display name | Internal key (= RM output directory name) | Meaning |
|--------|---------------------------|------|
| full | `repair_cluster` | +TEsorter repair +80-80-80 stratified clustering = RLB-full |
| rep | `repair_nocluster` | +repair -clustering |
| clu | `norepair_cluster` | -repair +clustering |
| raw | `norepair_nocluster` | -repair -clustering = naive merge |

The figures print only full / rep / clu / raw; **the meanings go in the figure caption**, never on the figure itself.

---

## 1. Data sources (absolute paths)

`WORK = /data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval`

- **S7**: `WORK/1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv`
  ★★ It must be the `redo_flynn` set (the **new version** produced after realigning to the Flynn criteria).
  The identically named old version lives at `WORK/1_evalA/2_score/<species>/dimA_long.tsv` and is **obsolete**.
  The two differ widely; the easiest tell is rice Perfect:
  new full/clu = **836 / 834**, old = 1096 / 1089.
- **S8**: `WORK/2_evalB/1_data/<species>/evalB_baselevel_summary.tsv` (7 libraries in one table; this figure takes the 4 variants)
- **S10**: `WORK/3_evalC/2_classify/<species>/80/<variant>.pairs.tsv` (tier 80)

## 2. What was reused (nothing was rebuilt from scratch)

Data are always read by importing each dimension's **own source module**; no parsing logic is transcribed a second time:

- S7 → `collect() / CATEGORIES / COLORS / TXT_COLOR / DISPLAY / LIB_ORDER`
  from `WORK/1_evalA/redo_flynn/plot_dimA_v1_ablation.py`
- S8 → `_bar_panel / _build_color_map / _strict_check / METRICS_PLOT`
  from `WORK/2_evalB/evalB.py`;
  the variant keys and display names are taken verbatim from `ABLA_LIBS / ABLA_DISPLAY` in `WORK/2_evalB/run_evalB.sh`
- S10 → `read_pairs / BUCKETS / VARIANT_SETS["ablation"] / text_color / strict_guard`
  from `WORK/3_evalC/evalC_composition_all_species.py`

The layout always reuses `apply_rc / new_row / row_tag / sp_title / tidy / intfmt / save`
from `WORK/9_main_figure/fig4_style.py`,
so every SI figure is **point-for-point the same specification** as one row of Figure 4:
text block width 170 mm, row height 2.10 in, font sizes (species name 6 pt italic / axis label 6 pt / ticks 5.5 pt /
in-bar counts 5 pt / legend 5.5 pt / row tag 9 pt bold), Liberation Sans, `pdf.fonttype=42`.

The only difference from the corresponding main-text row is that **the bars become the 4 variants**, plus the row tag changing from `(A) BM_RM2` to
`BM_RM2 (RLB ablation)` (each SI figure stands alone, so it needs no panel letter).
The display thresholds for in-bar counts are carried over from the main-text rows as well: S7 >= 4% of the bar, S10 >= 4.5% (this only affects whether a number is printed, never bar height).

## 3. Reproduction

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base
cd WORK/9_si_figures

python make_si_S7.py       # -> FigS7_BM_RM2_ablation.pdf/.png
python make_si_S8.py       # -> FigS8_BM_EDTA_ablation.pdf/.png
python make_si_S10.py      # -> FigS10_BM_RLB_ablation.pdf/.png
python verify_si_figs.py   # check every bar height back against the source TSVs, diff must be 0
```

## 4. Verification (actually run in this round)

- `pdfinfo` → all three are **481.89 x 151.2 pt = 170.00 x 53.34 mm**, single page.
- `pdffonts` → all three contain only `LiberationSans / -Bold / -Italic`, **no DejaVu**.
- PNG → all three are **2007 x 630 px @ 300 dpi**, aspect ratio **3.1857** (identical across the three).
- `verify_si_figs.py` → a total of **260** bar-height values (S7 80 + S8 60 + S10 120)
  compared one by one against an independent re-read of the source TSVs, **diff = 0**.
  The script parses the source files itself with csv (it does not call the plotting modules' read functions),
  and it reimplements the bucketing rules for S10's pairs.tsv from scratch, so it counts as an independent recomputation.
- The Perfect counts in S7 (full / rep / clu / raw), confirming these are the new redo_flynn values:

  | Species | full | rep | clu | raw |
  |------|------|-----|-----|-----|
  | A. thaliana | 119 | 111 | 119 | 111 |
  | D. rerio | 1175 | 1140 | 1176 | 1140 |
  | D. melanogaster | 36 | 36 | 36 | 36 |
  | O. sativa | **836** | 792 | **834** | 787 |
  | Z. mays | 291 | 274 | 287 | 271 |

## 5. Pitfalls

- **Never import `1_evalA/3_plotting/plot_dimA_combined.py` for S7**: that module is hard-wired to the old
  `1_evalA/2_score`. The new version is reachable only via `redo_flynn/plot_dimA_v1_ablation.py`
  (or by reading `redo_flynn/2_score` yourself).
- Both `plot_dimA_v1_ablation.py` and `evalC_composition_all_species.py` modify
  `rcParams` **at module level** (the former pins the font to DejaVu Sans). So `fig4_style.apply_rc()` must be called
  **after** the source modules are imported, or DejaVu will show up in the `pdffonts` check.
- `savefig` inside `S.save()` carries **no** `bbox_inches="tight"`: the page size equals figsize exactly,
  which is the only way the three SI figures end up truly the same width and height as one row of Figure 4. Adding tight breaks the alignment.
- The source script `plot_dimA_v1_ablation.py` has an Arabidopsis footnote at the bottom (the TAIR10 gold standard is a
  copy-by-copy annotation rather than family consensus, so Not_found is always high — an artefact of the yardstick, not a quality signal).
  This figure **does not draw it** (no method or caveat text on the figure itself); that sentence belongs in the SI figure caption or in Methods.
