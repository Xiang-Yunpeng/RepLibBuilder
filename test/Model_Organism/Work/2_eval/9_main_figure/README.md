# Main-text Figure 4 — four-row benchmark composite (step notes)

Outputs: `Fig4_benchmark.pdf` / `Fig4_benchmark.png` (300 dpi)
Final page size: **481.89 x 626.06 pt = 170.00 x 220.86 mm** (text block width 170 mm, height <= 225 mm)
Embedded fonts: LiberationSans / -Bold / -Italic (`pdffonts` reports no DejaVu)

The four rows, top to bottom:

| Row | Dimension | Benchmark | Metric plotted | Layout |
|----|------|--------|----------|------|
| (A) | Dimension A | BM_RM2 | Gold-standard families counted by recovery tier (Perfect / Good / Present / Not_found) | 5 species x 4 bars, each a 4-segment stack |
| (B) | Dimension B | BM_EDTA | Base-level Sensitivity / Precision / F1 | 5 species x (3 metric groups x 4 libraries) = 12 bars |
| (C) | Dimension E | BM_HiTE | Gold-standard fragments counted by reciprocal-coverage stratum (r>=0.99 / 0.95 / 0.80 / <0.80 / Missed) | 5 species x 4 bars, each a 5-segment stack |
| (D) | Dimension C | BM_RLB | Matched gold-standard families counted by classification outcome (6 buckets) | 5 species x 4 bars, each a 6-segment stack |

The five species are always A. thaliana / D. rerio / D. melanogaster / O. sativa / Z. mays;
the four bars are always HiTE / EDTA / RM2 / **RLB** (= `repair_cluster` = RLB-full).
In all four dimensions the Public library serves as the **gold standard**, not as a bar, so it never appears in the figure.
The four 2x2 ablation variants of RLB (full / rep / clu / raw) **never enter the main-text figure**; they stay in each dimension's own ablation figure.

---

## 1. Source script and source data for each row (absolute paths)

Root shorthand `WORK = /data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval`

### (A) BM_RM2
- Source plotting script: `WORK/1_evalA/redo_flynn/plot_dimA_v1.py`
- Reference output: `WORK/1_evalA/redo_flynn/figures/A_v1_countstack.pdf`
- Source data: `WORK/1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv`
  — **the Flynn-aligned redo, the only correct set for dimension A; the set under `1_evalA/2_score` is obsolete, see section 9**
- Row structure: this reference output **already contains only the core row** (5 species x 4 libraries); the ablation is a separate figure,
  `redo_flynn/figures/A_v1_ablation.pdf` (script `plot_dimA_v1_ablation.py`). So here we
  import the source module, call its `collect()` directly, and reuse `CATEGORIES / COLORS / TXT_COLOR / DISPLAY`.
- **Correction, 2026-08-19**: this row originally imported `3_plotting/plot_dimA_combined.py` by mistake (which reads the old
  `1_evalA/2_score`); it now uses redo_flynn. Kept for the record (delete none of these):
  `make_panel_A_olddata.py`, `Fig4_benchmark_olddataA.{pdf,png}`,
  `panels/panel_A_BM_RM2_core_olddata.{pdf,png}`, `verify_fig4.py.bak_20260819`.

### (B) BM_EDTA
- Source plotting script: `WORK/2_evalB/evalB.py` (plotting lives in `_bar_panel` / `plot_bars`;
  batch entry point `WORK/2_evalB/run_evalB.sh`)
- Reference output: `WORK/2_evalB/2_plotting/Fig_moduleB_core_allspecies.pdf`
- Source data: `WORK/2_evalB/1_data/<species>/evalB_baselevel_summary.tsv`
- Row structure: core and ablation are **two independent figures**, and core itself is a single row. Here we import
  `evalB`, reuse `_bar_panel / _build_color_map / METHOD_COLORS`, and follow the CORE settings of run_evalB.sh
  by passing `--libs HiTE,EDTA,RM2,repair_cluster` + `repair_cluster=RLB`.
  Before plotting we call `evalB._strict_check(..., strict=True)`, so a missing library aborts outright instead of silently drawing a short bar.

### (C) BM_HiTE
- Source plotting script: `WORK/5_evalE/plot_moduleE_byside.py`
- Reference output: `WORK/5_evalE/2_plotting/Fig_moduleE_combined_allspecies.pdf`
- Source data: `WORK/5_evalE/1_data/<species>/evalE_recovery_tiers.tsv`
- Row structure: **the only one that is genuinely multi-row**. The combined figure = {gold side, test side} x {de novo + RLB core row,
  2x2 ablation row}, four blocks in total. The main text takes only the "**gold side, de novo + RLB core row**",
  by importing the module and calling nothing but `_draw_panel(..., side="gold", ROW_CORE)`;
  `ymax` still comes from its `_col_ymax` so the y-axis ceiling matches the source figure.
  The other three blocks have been re-laid out as an SI figure: `WORK/5_evalE/9_si_figure/Fig_SI_BM_HiTE_remaining3.pdf`.

### (D) BM_RLB
- Source plotting script: `WORK/3_evalC/evalC_composition_all_species.py`
- Reference output: `WORK/3_evalC/3_plotting/evalC_composition_all_species_core.pdf`
- Source data: `WORK/3_evalC/2_classify/<species>/80/<tool>.pairs.tsv` (tier 80)
- Row structure: core and ablation are two independent figures, and core is a single row. After importing the source module we reuse
  `read_pairs / BUCKETS / VARIANT_SETS["core"] / text_color / strict_guard`.

---

## 2. Why (D) uses composition rather than confusion

The headline conclusion for BM_RLB in the main text is that "RLB matches the most gold-standard families in 5/5 species while still holding
74–98% classification accuracy and a 0–3.7% misclassification rate over that larger matched set". A single composition figure in counts mode
plots all three of those quantities at once:

- **Bar height** = the number of matched families that library can adjudicate, n_judge → "matches the most" is immediately visible
  (RLB 505 / 2837 / 114 / 2069 / 1262, the tallest bar in all five species);
- **Everything outside the grey and dark-red segments** = the fraction assigned to the correct class → 74.3 / 74.1 / 98.2 / 76.9 / 85.9 %,
  i.e. the 74–98% quoted in the main text;
- **The dark-red segment (Misclassified, wrong class)** = the misclassification rate → 2.6 / 3.7 / 0.0 / 1.4 / 2.6 %,
  i.e. the 0–3.7% quoted in the main text.

The confusion figure (`evalC_confusion_all_species_core.pdf`) plots a class x class confusion matrix and answers
"misclassified into what", which supports that conclusion rather than carrying it — **it belongs in the SI**.

---

## 3. How the panel letters were handled (where they would otherwise collide)

None of the four source figures carries panel letters internally; each panel only has a centred species sub-title above it.
So the row letters cannot clash with letters baked into the source figures, but they do compete for space with the leftmost species title:
the row tag `(B)  BM_EDTA` starts further right than the left edge of `A. thaliana`, and the first version simply overprinted it.

The fix: give every row a **dedicated title band** across its top (`fig4_style.TOP` lowered from 0.905 to 0.868),
draw the row tag inside that band with `fig.text(0.004, 0.992, ..., va="top")`, and let the species titles sit on the line below.
Row tags are written as "letter + benchmark name", e.g. `(A)  BM_RM2`, in Liberation Sans Bold 9 pt.
The metric name is not put in the row tag (it would be longer and more likely to collide) but on the y-axis label at the far left of each row.

---

## 4. How the composite was assembled (no fitz on this machine)

None of qtp's four environments — base / repeat / genome_analysis / phylogeny — has PyMuPDF,
pypdf, or pikepdf; the system offers only `pdfunite` (which can concatenate pages but not compose them onto one page) and `gs`.
So the "stitch four finished PDFs with fitz" route was abandoned in favour of:

open a single 170 x 220.9 mm Figure, cut it with `add_gridspec(4,1)` + `add_subfigure` into 4
equal-height SubFigures, and let the `draw(host)` of each `make_panel_{A,B,C,D}.py` render its own row
into the corresponding SubFigure. Everything stays vector matplotlib output, with no raster intermediate.

`fig4_style.new_row(nsp, bottom, host)` is the key: with `host=None` it opens a standalone single-row Figure of
`ROW_W_IN x ROW_H_IN` (used for `panels/panel_*.pdf`),
and with `host=SubFigure` it draws into the composite using **the same gridspec parameters**. As a result
the "single-row PDF" and "that row inside the composite" are point-for-point identical, and font sizes are strictly consistent across the four rows.

Row height 2.10 in, row gap 2.5 mm: `4*2.10 + 3*2.5mm = 8.695 in = 220.9 mm`, so no global rescaling is needed.

---

## 5. What was changed relative to the source figures (all to fit 170 mm; not a single value was touched)

1. **Font sizes** uniformly reduced: row tag 9 pt bold / species name 6 pt italic / axis label 6 pt /
   ticks 5.5 pt / in-bar counts 5 pt / legend 5.5 pt.
2. **Font** switched from DejaVu Sans to **Liberation Sans** (journal requirement, and the verification step forbids DejaVu).
3. In row (B) the x tick labels `Sensitivity / Precision / F1-score` are shortened to **`Sens. / Prec. / F1`**
   — at 170 mm width the full names of three groups overprint each other. The value labels remain the source script's 4 decimals.
4. In row (C) the x ticks go from 45 degrees to **horizontal** (saves height, and the short labels do not overlap);
   the y axis switches to k / M notation, avoiding the source figure's `1e6` offset text (which at small size collides with the species title).
5. **The display threshold for in-bar counts** was raised: (A) from 2% to 4% of the bar, (C) from 3% to 4.5%,
   (D) from 3% to 4.5% — at this size, smaller segments cannot hold a 5 pt number.
   This only affects whether a number is printed, never the height of any segment.
6. Row (C) drops the row label `de novo + RLB` from the source figure's y-axis label (the main text has only the core row, with nothing to contrast against)
   and uses `Gold fragments (count)` instead.
7. The per-row suptitles (two-line method blurbs such as `Dimension E — BM_HiTE | Recall (gold side) ...`)
   are **all removed**; the method narrative belongs in Methods, and the figure keeps only row tags, axis labels and legend.

---

## 6. Reproduction

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base
cd WORK/9_main_figure

python make_panel_A.py     # -> panels/panel_A_BM_RM2_core.pdf/.png
python make_panel_B.py     # -> panels/panel_B_BM_EDTA_core.pdf/.png
python make_panel_C.py     # -> panels/panel_C_BM_HiTE_gold_core.pdf/.png
python make_panel_D.py     # -> panels/panel_D_BM_RLB_core.pdf/.png
python make_fig4.py        # -> Fig4_benchmark.pdf
pdftoppm -r 300 -png -singlefile Fig4_benchmark.pdf Fig4_benchmark

python verify_fig4.py      # check every bar height back against the source data, diff must be 0
```

`make_fig4.py` does not depend on `panels/*.pdf`; it calls the `draw()` of the four modules directly.
The single-row PDFs exist only for looking at one row on its own or submitting it separately.

## 7. Verification (actually run in this session)

- `pdfinfo Fig4_benchmark.pdf` → `481.89 x 626.06 pts` = 170.00 x 220.86 mm.
- `pdffonts Fig4_benchmark.pdf` → LiberationSans / -Bold / -Italic only, no DejaVu.
- `python verify_fig4.py` → extracts the height of every bar in the 4 rows x 5 species of the composite and
  compares it, value by value, against numbers re-read independently from
  `redo_flynn/2_score/*/dimA_long.tsv` / evalB_baselevel_summary.tsv /
  evalE_recovery_tiers.tsv / *.pairs.tsv:
  16 values for A, 12 for B, 20 for C, 24 for D (per species), **diff = 0**.
  (Re-run 2026-08-19: all four rows diff = 0; row A additionally got a reverse control — the plotted bar heights were compared against the
  **old** `1_evalA/2_score`, and all 80 values disagreed, proving the old data really had been swapped out.)
- The 300 dpi PNG was inspected row by row after cutting it into four: no overlap between rows, no clipped elements, 5 species per row,
  and bar counts matching the reference source figures.

## 8. Pitfalls

- **This machine has no PyMuPDF/pypdf/pikepdf**; do not go back to writing a fitz-based composition script (see section 4).
- Both `redo_flynn/plot_dimA_v1.py` and `evalC_composition_all_species.py` modify
  `rcParams` **at module level** (the former pins the font to DejaVu Sans). So `fig4_style.apply_rc()` must be called
  **after** those source modules are imported, otherwise they will set the font back to DejaVu and the `pdffonts` check will fail.
- **Do not** add `bbox_inches="tight"` to `savefig`: with it the page size no longer equals figsize,
  the four rows can no longer be guaranteed equal in width, and font sizes end up inconsistently scaled once assembled.
- The `add_gridspec(left=..., top=...)` coordinates on a SubFigure are **relative to that SubFigure**
  (verified empirically), which is why the single-row and composite versions can share one set of parameters.
- `panels/panel_C_BM_HiTE_gold_core.{pdf,png}` is **the new version redrawn in this round** (170 mm / Liberation Sans).
  The previous version was 13.5 x 4.4 in with DejaVu; it neither fits the text block nor passes the font check, and has been overwritten.
  Its original script is kept as `make_panel_C_v1.py`, with output `panels/panel_C_BM_HiTE_gold_core_v1.pdf`.

---

## 9. ★ Dimension A has two `dimA_long.tsv` sets, old and new — the redo_flynn one is mandatory

This is **the easiest trap in this directory**, and it was already sprung once on 2026-08-19 (row (A) of Fig4 came out wrong and had to be redone).

Dimension A (BM_RM2) has been scored **twice** historically, and the two rounds write out a file with the same name, `dimA_long.tsv`,
differing by one directory level — extremely easy to mistake at a glance:

| | Path | Status |
|---|---|---|
| Old | `WORK/1_evalA/2_score/<species>/dimA_long.tsv` | **Obsolete; must not be used by any figure or table** |
| New | `WORK/1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv` | **The only correct one** (redone against the original Flynn 2020 criteria) |

The two sets differ substantially — not by decimal places. Measured values in the rice `Perfect` column:

| Library | Old | New (redo_flynn) |
|---|---|---|
| HiTE | 735 | **603** |
| RLB (`repair_cluster`) | 1096 | **836** |
| RLB ablation `norepair_cluster` | — | 834 |

**The main text and Table S2 cite the new version** (main text [0030][0031] states exactly 836 and 603).
So the figure must show 603 / 836; if you see 735 / 1096, the old data has been read back in.

Two related entry points to watch:

1. `1_evalA/3_plotting/plot_dimA_combined.py` is the **old** plotting script
   (`SCORE_ROOT = 1_evalA/2_score`); **do not import it**.
   Its new-version counterpart is `1_evalA/redo_flynn/plot_dimA_v1.py`
   (`SCORE_ROOT = 1_evalA/redo_flynn/2_score`), and the two agree exactly on
   `CATEGORIES / COLORS / TXT_COLOR / DISPLAY / LIB_ORDER`,
   so switching the import changes nothing about the layout — only the data.
2. `expect_A()` in `verify_fig4.py` must read redo_flynn as well,
   otherwise "diff = 0" merely compares wrong data against wrong data and catches nothing.

The one-line criterion: **if you see `1_evalA/2_score` it is wrong; the path must contain `redo_flynn`.**
