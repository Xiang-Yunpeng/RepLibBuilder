# 3_plot — zebrafish briefing composite + SINE health-check figure

**What this does**: turns the zebrafish RLB evaluation briefing and the SINE health check into main figures.
One set of panel functions assembles three deliverables; both the combined and the split versions are produced, and the user picks.

**Date**: 2026-08-18 (revision round 6 = that evening: panel (E) drops the legend totals, the row-right `n`
and the row-right per-bucket count string; the right-hand margin is reclaimed along with them and the bars
now fill the axes frame, leaving only **in-segment counts** on the panel. This round is §3.6, round 5 is §3.5,
round 4 is §3.4, and the first three rounds are §3.1–3.3)
　**Environment**: conda base (python 3.12.2 / matplotlib 3.9.2)

**★ Guiding principle for this round**: the main figure carries only graphical elements and short numbers;
every sentence or explanation is cleared off the figure and written into the caption. Round 6 pushes this to
its conclusion — even the totals and row-right numbers whose "meaning was unclear" are gone, leaving only
in-segment counts on the panel, with the cell-by-cell counts now carried by the top-level
`table_six_bucket_counts_20260818.{md,tsv}`.

---

## 0. ★ The premise: this is a health check, not a scoreboard

**For zebrafish the gold standard *is* the Repbase zebrafish library itself** (2613 of the 2641 entries share IDs), so:

- those 18 Repbase entries are self-hits — that 100% is an identity, not a measurement;
- 10 of the 15 Dfam entries are near-identical to Repbase entries (8 of them equal in length entry for entry),
  so that 93% is contaminated by the same identity.

**Conclusion: this zebrafish figure has no clean external yardstick — public libraries never enter the zebrafish bars, and no public-library reference line is drawn.**

Here the gold standard's role is to **supply a length prior and an identity call, not a ranking score**. The narrative is:
SINEs are short elements by definition, the gold standard gives the empirical range **164–590 bp**, and under this health check HiTE passes while EDTA/RM2 fail.

This has to be spelled out in the caption and the main text; D–F must not be written up as a "ranking" or as "validation of method effectiveness".

## 1. How to reproduce

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

B=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/3_plot

# Prepare data (two scripts; both read upstream only, neither reruns blastn nor recomputes any criterion)
python3 $B/0_data/make_data.py           $B/0_data   # p1..p8 (the old five-bucket set; p7 pinned to strict)
python3 $B/0_data/make_scatter2d_sine.py $B/0_data   # p9 + p10 (six buckets; panels (E) and (G) both feed on this)

# Draw (all three deliverables in one go)
cd $B/1_figure && python3 plot_figures.py $B/0_data $B/1_figure

# Verification (run after every figure change, see §6)
python3 $B/0_data/check_scatter2d_sine.py $B/0_data                 # data side: p9/p10 vs upstream
python3 $B/1_figure/check_panelE_data.py    $B/0_data               # (E) points and counts share one source
python3 $B/1_figure/check_panelE_stacked.py $B/0_data               # (E) in-segment numbers (the two row-right lines are gone)
python3 $B/1_figure/check_fig.py   $B/1_figure/Fig_zebrafish_combined.png
python3 $B/1_figure/crop_panels.py $B/1_figure/Fig_zebrafish_combined.png
python3 $B/1_figure/check_panelG_render.py $B/1_figure/Fig_zebrafish_SINE.png \
        $B/0_data/p10_buckets6_sine.tsv                             # back-compute (G) from the rendered figure
```

★ The `Fig_zebrafish_SINE.png` that `check_panelG_render.py` consumes is, per the standing decision, moved back into
`_archive_not_in_manuscript_20260818/3_plot/1_figure/` (not in the manuscript) as soon as it is produced — so either run this step before it is moved, or take the file from the archive directory.

★ If only the drawing changes and the data does not, the two `0_data` steps can be skipped; but **if an upstream criterion changed, both steps must be run**,
otherwise p1–p8 and p9/p10 end up frozen at two different points in time (this is exactly how (E)(G) came to contradict (C)(D), see §3.5).

## 2. Deliverables

| File | Size | Panels |
|---|---|---|
| `Fig_zebrafish_combined.{png,pdf}` | **170.0 × 201.4 mm** | A–G, briefing + health check on one page |
| `Fig_zebrafish_brief.{png,pdf}` | 170.0 × 95.2 mm | A–C, briefing only |
| `Fig_zebrafish_SINE.{png,pdf}` | 170.0 × 109.7 mm | A–D, health check only; **panel letters are renumbered**: D/E/F/G of the combined version are printed here as (A)/(B)/(C)/(D) |

Embedded fonts measure as `LiberationSans` / `-Bold` / `-Italic`, **with no DejaVu fallback**, consistent with the Sankey figure.
(The brief version has no italic species names, so it embeds only two — that is normal.)

**Width is locked at 170 mm, height is not.** All three are shorter than the previous version: once the text was cleared the layout
tightened, and forcing it to fill 225 mm would leave holes. Round 6's removal of the two row-right lines only reclaimed whitespace
inside the axes — **not one of the three deliverables changed its outer dimensions** (the combined version is still 170.0 × 201.4 mm).

★ **Only the combined version stays in `1_figure/`**: `Fig_zebrafish_brief` / `Fig_zebrafish_SINE` have been moved into
`_archive_not_in_manuscript_20260818/3_plot/1_figure/` per the standing decision (not in the manuscript). The plotting script still
emits all three at once, so **after every rerun these two must be moved back into the archive directory**.

## 3. How the panels map onto the RLB evaluation report

A–C are the foundation of the argument — **they are simply a visualization of the HTML report RLB ships with, so any user who runs the tool
sees the same thing** — and need no gold standard. Only D–G use the gold standard.

| Panel | What it draws | Sources shown | File read | Corresponding report section / upstream |
|---|---|---|---|---|
| A | Five-source sequence composition: evaluation pool 19,327 → final library 12,420, two stacked bars | all five sources | `0_data/p1_source_composition.tsv` | Report 1. Global Pool Summary |
| B | Composition of five diagnostic tags across three tools (confidence index and repair rate moved off the figure) | HiTE / EDTA / RM2 | `0_data/p2_diag_tags.tsv` | Report 2. Active Repair & Tag Distribution |
| C | Length-distribution boxplots per TE class, five sources side by side, SINE group highlighted, **carries its own source legend** | all five sources | `0_data/p4_length_by_class.tsv` | Report 3. Key Structural Elements table |
| D | Per-entry SINE length scatter + gold-standard length band + 600 bp prior line, group medians printed at the top inside the axes | HiTE / EDTA / RM2 | `0_data/p5_sine_lengths.tsv` | 2_check_SINE |
| E | Triage as a **six-segment** horizontal stacked bar, each row scaled to 100%; **only in-segment counts on the panel** (printed only where they fit), bars fill the axes frame | HiTE / EDTA / RM2 | `0_data/p10_buckets6_sine.tsv` | 2_check_SINE (gold convention) |
| F | Benefit (how many false SINEs are removed) versus cost (how many true SINEs are destroyed) for five filtering rules | EDTA+RM2 pooled into one sample | `0_data/p8_filter_scenarios.tsv` | 2_check_SINE |
| G | **Cross-species SINE accuracy**: bar height = `A_true_SINE` as a fraction of that source's six-bucket total, n above the bar = the six-bucket total | Dfam / HiTE / EDTA / RM2 × three species | `0_data/p10_buckets6_sine.tsv` | 4_SINE_multispecies |

**Prepared data currently consumed by no panel**: `p3_class_composition.tsv` (never used),
`p6_base_fate.tsv` (the `bases` column of the old (E); no longer plotted after this round's switch to stacked bars),
`p7_buckets.tsv` (the old five-bucket long table, kept for comparison) and `p9_scatter2d_sine.tsv` (used by the
alternative scatter version and by `check_panelE_data.py`). **Delete none of them** — they are the raw material for comparisons and alternative renderings.

C is the hinge: it is both part of the briefing and the point where the anomaly surfaces — in the SINE cell, Repbase/Dfam/HiTE
crowd around 300 bp while EDTA/RM2 shoot up to 2–3 kb. D onward takes up that question.

~~**(G)'s data bypasses 0_data**: `plot_panels.py` reads `summary_by_species.tsv` directly~~ —
**obsolete as of 2026-08-18**. (G) now feeds on `0_data/p10_buckets6_sine.tsv` together with (E), and
the `XS_TSV` constant and `d["xs"]` in `load()` have been deleted. Rationale and cell-by-cell differences in §3.5.

### ★ Figure caption

**The caption is now a document of its own and this README no longer duplicates its content**: the figure-caption document (Chinese; kept with the manuscript, not distributed here)
(the seven main-figure panels (A)–(G) plus the four companion-figure panels; Chinese version, English version pending). The accompanying
six-bucket count table is `Full_RLB/table_six_bucket_counts_20260818.md` (machine-readable long table `.tsv`, generator `_make_table_buckets6.py`).

All the README keeps is one **interface contract**: every sentence cleared off the figure this round (what the diagnostic tags mean,
the value of the green band, the full definitions of the six buckets, the reasons behind `omitted` / `no output`, that n < 20 is
indicative only, that four segments of companion panel (B) are invisible at print size) must have a matching entry in the caption file.
Whenever a graphical element is deleted from the figure, go and synchronise that file.

★ The evening of 2026-08-18 (round 6) was exactly such an occasion: the legend totals, the row-right `n` and the row-right per-bucket
count string were cleared off the figure together, and the caption document has been synchronised. **From now on the cell-by-cell counts
live only in `table_six_bucket_counts_20260818.{md,tsv}`**; the main text and SI must cite that table (see §3.6 and pitfall 16).

### 3.1 Differences from the old version (2026-08-14)

- Dropped the two block labels ("Library briefing" / "SINE case study") and the grey divider between them.
- **D drops the Repbase / Dfam columns** (in zebrafish they are not independent yardsticks); the gold-standard length band and the 600 bp line stay.
- **The old panel_E (three-way decomposition of base fate) is deleted outright** and no longer gets a panel of its own; the one number
  still in use from it (`frac_gold_SINE` in `p6_base_fate.tsv`) became the "bases" column on the right of the new E.
- Old F (five triage buckets) → new E, old G (filtering rules) → new F; both keep only the three de novo sources and are otherwise unchanged.
- **G is new** (cross-species) and is the only panel in the figure with a clean external yardstick: for Arabidopsis and rice the gold standard
  and the Repbase source of the merged library are separate files (different ID systems, intersection 0).

### 3.2 Differences from the previous version (2026-08-15, round 1)

Two things: **softening panel B's palette** and **clearing the descriptive text off the figure**.

**Panel B's palette**: `TAG_COLOR` used to copy the Tailwind colours of the RLB report verbatim, one saturation notch above the
softened Tableau colours used elsewhere in the figure, so side by side they jumped out. **Hue and order are unchanged**
(emerald/blue/violet/amber/slate, still in one-to-one correspondence with the report); only the values were swapped for this figure's uniform soft palette:

| Tag | Old (Tailwind) | New (soft palette) | Taken from |
|---|---|---|---|
| Confirmed | `#10b981` | `#59A14F` | = `SRC_COLOR["Dfam"]` |
| Corrected | `#3b82f6` | `#4C78A8` | = `SRC_COLOR["Repbase"]` |
| Recovered | `#8b5cf6` | `#B279A2` | = `CLS_COLOR["LINE"]` |
| Exempted | `#f59e0b` | `#E8A33D` | soft amber |
| Unverified | `#cbd5e1` | `#C7CBCE` | soft grey |

**Clearing text** (panel by panel):

| Panel | What was deleted | What was kept / changed to |
|---|---|---|
| B | the two text blocks on the right, `CI 33.0` and `corrected + recovered 2.71%`, deleted outright | xlim pulled back to 0–1, no whitespace left on the right |
| D | the two lines of text `gold-standard SINE / 164-590 bp` | **the green reference band stays** (a graphical element); `600 bp` stays (a tick, not a description) |
| E | the ` bp` suffix on the numbers (`77% bp` → `77%`; the unit is stated by the column header) | the `entries` / `bases` headers stay; legend keys shortened, see below |
| F | the two-line prose xlabel; `(gain)` and `(cost)` in the legend | xlabel = `Filtering rule`; ticks changed to `none` / `drop all` / `≤1000 bp` / `≤800 bp` / `≤600 bp` |
| G | the two footer lines at the very bottom of the figure (Dfam omitted… and Z. mays…) | the vertical in-panel labels shortened: `no SINE output` → `no output`, `omitted (self-hit)` → `omitted` |

E's legend keys (`BUCKET_LABEL`): `fragment, flanks unassigned` → `fragment only`,
`fragment in another element` → `fragment in TE`, `no SINE content` → `no SINE`,
`no gold match` → `no match`. With the keys shortened, the legend collapses from 2 columns × 3 rows to **3 columns × 2 rows**, saving a row of height.

**Layout**: with the text gone, all three deliverables were rebalanced and their total heights came down (combined 225.0 → **201.4 mm**,
brief 109.2 → 95.2 mm, SINE 134.6 → 109.7 mm). Width is still locked at 170 mm.

### 3.3 Differences from the previous version (2026-08-15, round 2) — panel G only

The user's request: no semi-transparent bars; move the species labels above the bar group; label the source under each individual bar
with a 45° slanted tick and drop the colour legend that way. All three were implemented, and **not a character of the other six panels changed**
(pixel-level regression evidence below).

| Item | Old | New |
|---|---|---|
| Small-sample bars | pale bars at `alpha=0.42` (n < 20), with the legend key `n < 20 (pale)` | **all fully opaque**; the constants `XS_SMALL_N` / `XS_PALE` have been deleted from `plot_style.py` |
| x-axis ticks | 3 slots, labelled with the three italic species names | **12 slots, one per bar**, 45° slanted labels `Dfam/HiTE/EDTA/RM2` (`rotation_mode="anchor"` + `ha="right"`) |
| Species names | below the axis as tick labels | **moved directly above each bar group**, inside the axes at the top (`get_xaxis_transform()` + `va="top"`, 7.5 pt) |
| Colour legend | a single row of 5 keys inside the axes at the top | **deleted outright** (each bar already carries its source, so the legend was pure duplication) |
| `ylim` | 0–1.30 (headroom for the legend) | 0–1.18 (species names are shorter than the legend, so the headroom shrinks with them) |

**The two vertical labels `omitted` / `no output` at the blank positions are kept exactly as they were**, unmoved — only the pale-bar
encoding was retired, and the other two hard constraints of pitfall 8 are untouched. If anything, the new slanted labels state
"which source was left blank" directly beneath the gap, which is clearer than before.

**★ One loss of information the caption must make up for**: the n < 20 criterion used to be conveyed by the pale bars, and there is now
no visual encoding of it on the figure at all, only the n printed above the bar (three cells: 6 / 7 / 16). The caption sentence
"n < 20 is indicative only" goes from "best written" to **"must be written"**; see the G row of the table in §3.

**Regression check** (compare the images, not your memory): subtracting the old and new combined PNGs pixel by pixel, every differing
pixel falls inside the block `y 0.800–0.975 × x 0.592–0.966` (i.e. panel G), and **differing pixels outside the G region = 0**,
proving the six panels A–F were not dragged along. Command:

```python
import numpy as np; from PIL import Image
a = np.array(Image.open('1_figure.bak_20260815c/Fig_zebrafish_combined.png').convert('RGB')).astype(int)
b = np.array(Image.open('1_figure/Fig_zebrafish_combined.png').convert('RGB')).astype(int)
d = np.abs(a - b).sum(axis=2) > 0
h, w = d.shape
mask_G = np.zeros_like(d); mask_G[int(0.755 * h):, int(0.43 * w):] = True
print(d.sum(), int((d & ~mask_G).sum()))     # -> 58518 0
```

### 3.4 Differences from the previous version (2026-08-17 → 18, round 4) — triage buckets expanded from five to six

Upstream, `2_check_SINE/2_classify/classify_sine.py` gained a **gold-side frame of reference** (previously the denominator of every ratio
was the query's own length, which is structurally blind to "too short / truncated"), so an `E_truncated` bucket was inserted ahead of
`A_true_SINE` (element identity is right, but it covers less than half of the gold-standard entry = built too short). The criteria and the
two side-by-side conventions are in `2_check_SINE/README.md` §2.

On the figure side, two things follow:

- Added `0_data/make_scatter2d_sine.py`, which emits `p9_scatter2d_sine.tsv` (per-entry 2-D coordinates) and
  `p10_buckets6_sine.tsv` (six-bucket count long table). **It recomputes no criterion**; it only pulls the `bucket_gold`
  column out of `coverage.tsv`, renames and counts.
- Panel (E) changed from a five-segment to a **six-segment** stacked bar. A 2-D scatter version was tried along the way (`x` = how much of
  the entry itself is SINE, `y` = the largest fraction of a true SINE it covers), but the user's final choice remained the stacked bar — the
  scatter version is kept as-is as an alternative; see `plot_panel_E_alt_scatter.py` / `plot_panel_E_alt.py` and their `panel_E_alt_*.png`
  (★ on 2026-08-18 these were moved, together with their outputs, into `_archive_not_in_manuscript_20260818/3_plot/1_figure/`; moved, not deleted, see §8).
  Companion panel (B) was synchronised at the same time, see `6_plot_LINE/README.md`.

`p7_buckets.tsv` is still the **old five-bucket** set, and `panel7()` in `make_data.py` is now pinned to `judgement=strict`
(since 2026-08-17 the first column of the upstream `buckets.tsv` has been `judgement`, and without filtering both conventions land in one
table and the row count doubles). With the pin in place, p7 is byte-for-byte identical to what it was before.

### 3.5 Differences from the previous version (2026-08-18, round 5) — four figure changes plus three downstream repairs

(This section was written during round 5, so **"this round" below always means round 5**; for the current round see §3.6)

**Four figure changes** (three of them touch shared files, so the companion figure follows along via the symlink):

| # | What changed | Why | Where it lands |
|---|---|---|---|
| 1 | `BUCKET_COLOR["E_truncated"]` changed from the pale blue `#7EB7C9` to the **soft purple `#B279A2`** | measured CIEDE2000 between that pale blue and `SRC_COLOR["RM2"]` `#76B7B2` is only **10.1**, and companion panels (A)(D) are coloured by source — where RM2 *is* that teal — while (B) is coloured by bucket, so one colour carried two meanings in the same figure | `plot_style.py` (the only place); colours are checked by `check_bucket_colors.py`, where the new colour's minimum dE00 against the other ten is **22.08** (against EDTA red), measured live this round |
| 2 | Panel (G)'s data source switched to `p10`; `XS_TSV` and `d["xs"]` deleted | the old source `summary_by_species.tsv` was the **five-bucket** version, so within one figure (G) printed 83.9% while (E) printed 77.4% — the figure contradicted itself | `panel_G` in `plot_panels.py` |
| 3 | The separator on the second row-right line of (E) unified to the middle dot `·` (shared constant `CELL_SEP`) | with a single space, EDTA's `21 11` reads as `2111` | `plot_style.py` + `panel_E`; companion panel (B) uses the same value |
| 4 | Medians now go through `fmt_med()` (integers as-is, half-integers to one decimal) | `"%d" % int(med)` printed 3322.5 as 3322, which did not match the main text | `plot_style.py` + `panel_D`; same for companion panel (A) |

★ **Row 3 of the table above was superseded on the evening of 2026-08-18 (round 6)**: the two row-right lines of (E) and of companion
panel (B) were deleted outright, so neither panel uses `CELL_SEP` any more (the constant itself remains in `plot_style.py`, see §4.2);
the measured fact that "a single space reads as `2111`" still stands, these two panels simply have no use for it right now.
Rows 1, 2 and 4 remain in force. Details in §3.6.

**Cell-by-cell impact of (G)'s change of data source** (the new values were computed live from `p10` this round; `n` = the six-bucket total):

| Species | Source | n | Old frac (five buckets) | New frac (six buckets) | Status on the figure |
|---|---|---|---|---|---|
| *A. thaliana* | Dfam | 6 | 0.667 | 0.6667 | bar drawn (simply no longer truncated to the old table's three decimals) |
| *A. thaliana* | HiTE | 7 | 0.857 | 0.8571 | bar drawn |
| *O. sativa* | Dfam | 16 | 0.750 | 0.7500 | bar drawn |
| *O. sativa* | HiTE | 30 | 0.733 | 0.7333 | bar drawn |
| *D. rerio* | HiTE | 31 | 0.839 | **0.7742** | bar drawn, ★ substantive change (the difference = 2 `E_truncated` entries) |
| *D. rerio* | EDTA | 40 | 0.100 | 0.1000 | bar drawn |
| *D. rerio* | RM2 | 48 | 0.062 | **0.0417** | bar drawn, ★ substantive change (the difference = 1 `E_truncated` entry) |
| *D. rerio* | Dfam | 15 | 0.933 | (0.8667) | `omitted`, never drawn in the first place (self-hit) |
| EDTA and RM2 in Arabidopsis / rice | | 0 | — | — | four `no output` cells, never drawn in the first place |

**Not one of the twelve n values changed** (the six-bucket total is identically equal to the old table's `n_sine_seqs`), so every number
above a bar stays put; (G)'s 77.4% and (E)'s 24/31 now come from the same source.

**Three repairs downstream in the pipeline** (all done in the same batch this round, otherwise the README and the deliverables would tell different stories):

1. Check 5 of `2_check_SINE/3_verify/verify_sine.py` (reconciling the `buckets.tsv` totals against `coverage.tsv`) used to take the source
   **by column position** (`src = f[0]`) with the five bucket names hard-coded. Once upstream added `judgement` as the first column of
   `buckets.tsv`, `f[0]` returned `strict`/`gold` instead of the source name. It now takes columns by header, reads the bucket names live
   from the `n_*` headers, and validates the strict and gold blocks **separately**. On zebrafish it checked 120 numbers with 0 mismatches.
2. `4_SINE_multispecies/0_bin/summarize.py` switches the main table to the gold six-bucket convention: `n_A_true_SINE` /
   `frac_A_true_SINE` are now counted from `bucket_gold`, with `n_E_truncated` / `frac_E_truncated` added, and the old five-bucket
   convention retained as the new columns `n_A_strict` / `frac_A_strict` (the difference between the two is the number of entries judged
   too short / truncated). `summary_by_species.tsv` goes from 20 to 24 columns; the only values that change are three zebrafish cells
   (Dfam 14→13, HiTE 26→24, RM2 3→2). **Panel (G) no longer reads this table** — it was changed so that the source itself would stop contradicting the figure.
3. `panel7()` in `0_data/make_data.py` pinned to `judgement=strict` (see §3.4).

**Regression evidence**: `check_pixel_regression.py` slices the ink blocks automatically and compares pixel by pixel; in the combined
version every difference falls inside the (D)(E)(G) blocks, with 0 differences in (A)(B)(C)(F) and outside the blocks; the brief version
shows 0 differences across the whole image. Method in §6.

### 3.6 Differences from the previous version (evening of 2026-08-18, round 6 = this round) — (E) keeps only in-segment counts

The user's ruling: the totals after the legend keys, the row-right `n` and the row-right per-bucket count string are "numbers whose meaning
is unclear" — delete them all and leave only the **in-segment counts** on the panel. Main panel (E) and companion panel (B) are treated
identically (shared file; the companion follows via the symlink).

**Three deletions** (identical in both panels):

| # | What was deleted | Example |
|---|---|---|
| 1 | the whole-panel total after each legend key | `full-length  365` → `full-length` |
| 2 | the upper of the two row-right / row-end lines, `n = NN` | whole line deleted |
| 3 | the lower row-right / row-end line, the per-bucket count string (middle-dot separated) | `274·23·1·2·32·0`, whole line deleted |

**The layout tightens accordingly**: that strip of whitespace on the right existed only for those two lines of text, so with the text gone
the whitespace is reclaimed too — `E_XMAX` in `plot_panels.py` goes **1.29 → 1.0** and `SB_XMAX` in `style_line.py` goes **1.33 → 1.0**,
and the bars therefore fill the axes frame. **The outer dimensions of the figures are unchanged**: main figure 170.0 × 201.4 mm,
companion figure 170.0 × 121.9 mm.

**Constants and imports removed**:

- `plot_panels.py`: `E_ROW_FS` and `E_CELL_FS` deleted; `CELL_SEP` no longer imported from `plot_style`
- `style_line.py`: `SB_N_FS`, `SB_CELL_FS`, `SB_ROW_DY_N`, `SB_ROW_DY_CELL`, `SB_ROW_X` deleted
- `plot_figure.py`: `CELL_SEP` and the five `SB_*` above dropped from the imports
- ★ `CELL_SEP = "·"` itself **remains in `plot_style.py`** (a shared constant, not deleted); these two panels simply no longer use it, see §4.2

**Two verification scripts were updated to match** (both touch only assertions and printouts, never the figure):

- Part two of `6_plot_LINE/1_figure/check_panelB.py`: it used to assert "the two row-end lines must exist and must equal q7"; that is now
  inverted to `ok(not got_stray, "no row-end n / per-bucket count string on the panel")`; the legend assertion changed from
  `"%s  %d" % (label, allb[k])` to `label` (no count after the key).
- `check_panelE_stacked.py`: that printout changed from "row-right lines: …" to
  "data-side reference (not printed on the panel): n = NN  /  per-bucket string" — **a printout only, not an assertion**.

**Side effect (a welcome one): the data area is 33% wider, so more numbers fit inside the segments**

| Figure | Bar area / data area | Old | New |
|---|---|---|---|
| Main figure (E) | bar area | 129.08 pt | **166.51 pt** |
| Companion figure (B) | data area | 129.5 pt | **172.25 pt = 60.77 mm** |

- Main figure (E): in the RM2 row the segments too narrow to hold their count drop **from 5 to 3** (`truncated` / `no SINE` / `no match`,
  1 entry and 3.47 pt each), and `true SINE` = 2 now fits as well; the HiTE row prints `true SINE` 24 /
  `truncated` 2 / `no SINE` 4 but not `no match` 1; the EDTA row fits all six.
- Companion figure (B): **8** counts are printed inside segments — HiTE `full-length` 274, HiTE `truncated` **23** (new),
  HiTE `no LINE` 32, EDTA `full-length` 46, EDTA `truncated` 181, RM2 `full-length` 45,
  RM2 `truncated` 200, RM2 `fragment in TE` **16** (new).

**★ One loss of information the table must make up for**: counts that do not fit inside their segment now **have no carrier on the figure
at all** — the second row-right line used to be their only carrier and it is gone. The cell-by-cell counts are now carried by the top-level
`table_six_bucket_counts_20260818.{md,tsv}`; the main text and SI must cite that table, and the caption must state this. See pitfall 16.

**Verification this round (all actually run)**:

| Script | Result |
|---|---|
| `6_plot_LINE/1_figure/check_panelB.py <old png> <new png> <0_data>` | pixel regression: **0 pixels** differ in the (A) region and in the (C)(D) region, while the (B) region differs by 100729 px (3.49% of the whole image); part two passes all 20 checks, including "no row-end n / per-bucket count string on the panel (stray items found: none)" and "six legend keys (order = bucket order, no counts after the keys)". Exit code 0 |
| `check_panelE_data.py` | all 5 checks pass, exit code 0 |
| `check_panelE_stacked.py` | all 4 checks pass, exit code 0 |
| `check_panelG_render.py` | all 12 cells checked: the 7 bars are all within ±0.6%, the other 5 cells confirmed blank (no output / omitted), exit code 0 |
| `check_fig.py`, main figure | 0 non-white pixels in the 3 px band on all four edges; ink bounding-box margins top 3.22 / bottom 3.30 / left 2.03 / right 2.20 mm. Exit code 0 |
| `check_fig.py`, companion figure | all four edges PASS; margins top 2.71 / bottom 4.15 / left 2.88 / **right 1.35** mm (★ the previously recorded 3.13 mm is void — once the bars fill the frame the rightmost ink is the bar itself). Exit code 0 |
| `6_plot_LINE/1_figure/measure_rowgap.py` | 39 px = **3.30 mm**, the same value as before the change, not compressed |
| `check_bucket_colors.py` | exit code 1, with 3 colour pairs below the threshold of 10 (`A_true_SINE` vs Dfam 3.57, `B2_overextended` vs HiTE 4.45, `C_mislabeled` vs EDTA 9.95). ★ **Pre-existing state**: not a byte of `plot_style.py` changed this round, so it has nothing to do with this revision, see pitfall 14 |

★ The plotting script emits all three deliverables at once, so `Fig_zebrafish_brief` / `Fig_zebrafish_SINE` were regenerated by the rerun
and have been moved back into `_archive_not_in_manuscript_20260818/3_plot/1_figure/` per the standing decision (see §2 and §8).

## 4. Style conventions (inherited from the parent figure; do not change)

- **Palette**: the five source colours and the TE class colours are **taken verbatim from `1_Sankey_diagram/3_figure/draw_sankey.py`**.
  The diagnostic-tag colours and the triage-bucket colours are new here (the parent figure has none).
  ★ The diagnostic-tag colours (`TAG_COLOR`) inherit the **hues and the order** of the RLB report (emerald/blue/violet/amber/slate),
  but **their values come from this figure's uniform soft palette — do not switch them back to the Tailwind originals**
  (one saturation notch higher, they clash with every other colour in the figure).
- **Fonts**: `font.sans-serif = ["Liberation Sans", "DejaVu Sans"]`.
  ★ Liberation Sans must be written out explicitly; writing "Arial" silently falls back to DejaVu Sans (there is no Arial on qtp).
- **Italic species names go through mathtext**, so `mathtext.fontset` must be set to `custom` and
  **all six** of `rm/it/bf/cal/sf/tt` pointed at Liberation. Leaving `cal`/`sf`/`tt` unset sends matplotlib looking for
  cursive/monospace and silently pulls DejaVu into the PDF (see pitfall 8).
- **Do not use `bbox_inches="tight"`**: measured, it inflates the canvas to 195.8 mm wide, past the 170 mm text block width.
  Use a fixed figsize plus hand-set margins instead, so the delivered size is exactly the figsize.
- No grid, no top/right spines, `axes.linewidth=0.7`, `pdf.fonttype=42`, png dpi=300.
- Panel letters are uppercase (A)(B)…, consistent with Figures 2–6 of the current manuscript (Figure 1 uses lowercase; this must be unified when the manuscript is finalised).

### 4.1 ★ The six triage buckets: bucket order and key mapping (shared by both figures; do not change one without the other)

**The bucket order is always A → E → B2 → B1 → C → D** ("the right ones" on the far left, "the most spectacularly wrong" on the far right),
defined by `BUCKET_ORDER` in `plot_style.py`; the companion figure uses the constant of the same name in `style_line.py`, with only the key
names changed SINE → LINE, and **its colour values are taken from the main figure's `BUCKET_COLOR`, not copied out by hand**.
★ Do not re-sort by the magnitudes within each row: after re-sorting, same-coloured segments no longer line up across the three rows and the horizontal comparison is lost.

| Order | Key in the data | Short legend key (main / companion) | Meaning | Colour |
|---|---|---|---|---|
| 1 | `A_true_SINE` / `A_true_LINE` | `true SINE` / `full-length` | complete | `#4E9E5B` green |
| 2 | `E_truncated` | `truncated` | truncated | `#B279A2` soft purple (recoloured 2026-08-18, see §3.5) |
| 3 | `B2_overextended` | `fragment only` | fragment only (flanks unassigned) | `#F2C14E` yellow |
| 4 | `B1_chimeric` | `fragment in TE` | fragment within another element | `#E8743B` orange |
| 5 | `C_mislabeled` | `no SINE` / `no LINE` | misclassified | `#C0453A` red |
| 6 | `D_unresolved` | `no match` | unresolved | `#C2C2C2` grey |

★ The first bucket reading `true SINE` in the main figure and `full-length` in the companion is **deliberately not unified**: writing
"true LINE" there would clash with the fact that the truncated ones are true LINEs too (see pitfall 7 in `6_plot_LINE/README.md`).

★ **The table's row order is not the bucket order** (pitfall 15): the rows of `p10_buckets6_sine.tsv` and `q7_buckets6.tsv` run
A, E, **B1, B2**, C, D (inherited from the write order of the classification script), whereas segments 3 and 4 on the figure are **B2 first**.
Both plotting and verification must take values by `BUCKET_ORDER`, never by the table's row order.

### 4.2 Two shared helpers (`plot_style.py`, used by both figures)

- `CELL_SEP = "·"` (U+00B7): once the separator of the row-right per-bucket count string. **Since the evening of 2026-08-18 neither main
  panel (E) nor companion panel (B) uses it** (both lines were deleted outright, see §3.6), but **the constant itself is still in
  `plot_style.py` and was not removed**. ★ Should a per-bucket count string ever be printed somewhere else, use this value again and do
  not revert to a single space — with a single space the EDTA row of main panel (E), `21 11`, reads as `2111` (that measured fact still stands).
  Liberation Sans has been verified to carry the glyph, and `pdffonts` shows no DejaVu creeping in.
- `fmt_med(v)`: median formatting — integers as-is, half-integers to one decimal. ★ Do not revert to `"%d" % int(v)`;
  that prints 3322.5 as 3322 and the companion figure's 4106.5 as 4106.

## 5. Pitfalls

1. **★ The length prior line is drawn only in the SINE cell, never across the whole panel** (`panel_C`). The 600 bp ceiling holds for
   SINEs alone; drawn across the figure it reads as "every class should be shorter than 600 bp", which is flatly wrong.
2. **★ The threshold for Panel A's in-segment numbers is "does this segment have room for these digits", not "what fraction of the row is it"**.
   The threshold is `MIN_SEG_FRAC = 0.085` (an older README said 0.095, which did not match the code; corrected on 2026-08-18 to the value
   actually used in `plot_panels.py`): four digits at 6.2 pt are about 14 pt wide, and A's axis width measures 166 pt.
   The old value of 0.062 was too permissive — the final library's 1816 / 1918 pressed against the y-axis line and the neighbouring segment
   and read as "18161918". If it does not fit, do not print it; the legend carries the colour. ★ (E) and companion panel (B) use the same
   "does it fit" criterion; since the two row-right lines were deleted on the evening of 2026-08-18, segments too narrow to print
   **have no count carrier left on the figure**, and the only recourse is `table_six_bucket_counts_20260818.{md,tsv}` (see pitfall 16).
3. ~~Panel B's annotations are written inside the grey segment~~ — **obsolete**: both annotation blocks on B (CI and repair rate) were
   deleted outright this round, and B now carries no text annotation at all. If they are ever put back, remember that at a fixed figure size
   anything written outside the axes gets clipped.
4. **★ C's own legend must stay inside the axes** (achieved by raising ylim for headroom + `spines.set_bounds`
   to pull the spine back to the data region + `NullLocator` to switch off the minor ticks that stick out).
   - putting C's legend outside the axes (`bbox_to_anchor` y > 1) overlaps the second row of B's legend;
   - C's SINE highlight block must be pulled back to the top of the spine with `axvspan(..., ymax=0.822)`, otherwise it slides under the legend.
   - **G's legend was deleted outright in round 3** (sources are now slanted per-bar labels), and that headroom now holds the species names,
     using the same "inside the axes" recipe (`ylim` raised to 1.18 + `spines.set_bounds(0, 1.0)`). The old hazard that
     "G's legend placed outside the axes butts up against E's legend on the row above" disappeared along with the legend, see pitfall 11.
5. **★ Those 18 Repbase entries are entries of the gold standard itself**, and 10 of the 15 Dfam entries are near-identical to them.
   D and E have already dropped both columns; **do not add them back, and do not draw a public-library reference band** (see §0).
6. **An unresolved colour collision**: `SRC_COLOR["Repbase"]` and `CLS_COLOR["DNA"]` are both `#4C78A8` (inherited from the parent figure).
   This figure works around it by keeping "source" and "class" in separate regions, each with its own legend, and leaves the colour alone.
   Any fix would have to be confined to this figure — **the six Sankey diagrams are final, their backups have been deleted, and they must under no circumstances be regenerated**.
7. In Panel C, tRNA has only two boxes, Repbase and RM2 (the other three sources have no tRNA entries); the gaps are the real situation, not a bug.
8. **★★ Panel G's two honesty constraints are hard; do not touch them when editing the figure** (both are commented in `panel_G`):
   1. **A position with n = 0 must never be drawn as a 0% bar**, which would read as "accuracy is zero". Leave it blank with the vertical
      label `no output`. Zero output (a difference in classification schemes — EDTA files non-autonomous elements under MITE) and low accuracy
      are two different things. This covers 4 cells: EDTA/RM2 in Arabidopsis and rice.
   2. **Dfam is not drawn for zebrafish** (self-hit contamination); the position is left blank with the vertical label `omitted`.
   ★ The vertical labels **have only ever been shortened, never removed** — a blank must be labelled, or the reader assumes something was
   left out by mistake. The full reasons behind `omitted` / `no output`, and the fact that maize and fruit fly have 0 gold-standard SINE
   entries and cannot be assessed, were moved from the footer into the caption in round 2 (see the "must appear in the caption" table in §3)
   and must not be dropped when the caption is written.

   ~~3. Bars with n < 20 are drawn pale (`alpha=0.42`) with the legend key `n < 20 (pale)`~~ — **retired in round 3 at the user's
   request; all bars are fully opaque**. This covers three cells: Dfam Arabidopsis n=6, HiTE Arabidopsis n=7, Dfam rice n=16.
   ★ With it gone, the only carrier left for small samples is **the n printed above the bar**, so the caption must add "n < 20 is indicative only"
   (see §3.3). If the warning is ever put back on the figure without using transparency, consider bracketing the n in those three cells
   or adding a superscript mark above the bar — **but do not go back to alpha**.
9. **The layout uses two stacked GridSpecs, not a single 4×2.** One uniform hspace leaves a big hole between C and D:
   the A/B row needs a legend underneath it, the C row needs only tick labels, and the two demands differ by a factor of two.
10. ~~F's xlabel is two lines and so is the footer~~ — **obsolete**: F's xlabel was compressed to the single phrase
    `Filtering rule` and the footer was deleted outright, so `gs_bot`'s `bottom` has come down to 0.0535.
11. **★ `gs_bot`'s `hspace` cannot be squeezed any further (currently 0.68)**. In the right-hand column, (E)'s legend sits immediately above
    the top of (G): before round 3 that space held G's **legend**, which was exactly the "two legends read as one" situation of pitfall 4;
    it now holds G's **species names** (italic binomials, visually nothing like a swatch legend), so the misreading risk is a notch lower —
    but the spacing still must not be squeezed. 0.68 corresponds to about 9 mm between the two (with the bold `(G)` letter in between),
    which is the measured comfortable minimum; at 0.62 only 4 mm are left and it visibly crowds. The same applies to `hspace` in
    `Fig_zebrafish_SINE` (currently 0.64). ★ Also note: G's 45° slanted labels take about 1.5 mm more vertical space than the old
    horizontal species labels, and this still measures within `gs_bot`'s `bottom=0.0535` (bottom margin 3.30 mm, unchanged from before the revision) —
    **no layout parameter was touched**.
12. **★ F's tick labels use `≤` (U+2264), not `<=`**. It has been verified that the cmap of `LiberationSans-Regular.ttf`
    contains 0x2264 and that after plotting `pdffonts` still lists only the three Liberation faces and **no DejaVu**.
    Both checks must be redone before changing the font or switching to any other mathematical symbol, otherwise DejaVu is silently pulled into the PDF
    (mechanism in the font bullet of §4: a missing glyph falls back without raising an error).

13. **★ Deriving the key from the first two characters of the filename in `load()` collides**: `k[:2]` of `p10_buckets6_sine` is
    `"p1"`, which overwrites the whole `p1_source_composition` table (or is overwritten by it, depending on loop order), and
    panel (A) inexplicably ends up drawing six-bucket counts. `p9` and `p10` now have **explicit keys**, and the loop covers
    only p1–p8. The same applies to `p11` and beyond — do not take the shortcut. The companion figure's `load()` in `plot_figure.py`
    still uses `k[:2]` (q1–q7 do not collide), and **the day a `q10` is added it must be changed to match**.
14. **At its default threshold of 10, `check_bucket_colors.py` will always report "error: 3 pairs below the threshold"**, exit code 1.
    Those three pairs are old debts of the parent palette, **not introduced this round**, and none of them involves `E_truncated`:
    `A_true_SINE` green vs Dfam green dE00 = 3.57, `B2_overextended` yellow vs HiTE yellow 4.45,
    `C_mislabeled` red vs EDTA red 9.95 (measured live this time). They are closer still than the pair that was replaced (pale blue vs RM2, 10.12),
    and are worked around by "appearing in separate panel regions, each with its own legend" (the same nature as pitfall 6). ★ Cleaning them up is
    a separate decision; before starting, think through whether it would drag in the already-finalised Sankey diagrams. When reading this script's
    output, **look only at whether it reports any new pair below the threshold**.
    ★ Rerun in round 6 on the evening of 2026-08-18: still the same three pairs, still exit code 1; not a byte of `plot_style.py` changed this round,
    so it has nothing to do with that revision.
15. **★ The row order of the six-bucket table is not the bucket order on the figure**: in the table B1 comes before B2, on the figure B2 comes before B1.
    Details in §4.1. Drawing in table order makes segments 3 and 4 of (E) and (B) disagree with the legend, which is very hard to catch by eye.
16. **★ The counts in narrow segments have no carrier on the figure any more and can only be looked up in the table**.
    ~~so both figures must keep the second row-right line~~ —
    **on the evening of 2026-08-18 (round 6) both row-right lines were deleted outright at the user's request**, which does not make this pitfall
    go away but makes it more pressing: counts that do not fit inside their segment **have no carrier on the figure at all**
    (the second row-right line used to be their only one).
    ★ **The cell-by-cell counts live only in `table_six_bucket_counts_20260818.{md,tsv}`** (top level, generator
    `_make_table_buckets6.py`); the main text and SI must cite that table, and the caption must state this.

    With the bars filling the axes frame the data area is 33% wider and more segments have room (the segments that do not fit drop from 5 to 3
    in main panel (E), and companion panel (B) prints 8 counts inside segments, see §3.6), but the narrowest few still do not fit. **Newly measured values**
    (the old values at SB_XMAX=1.33 — 0.14 / 0.28 / 0.17 / 0.17 mm — are void):

    | Figure | Source | Segment | Entries | Segment width |
    |---|---|---|---|---|
    | Main figure (E) | RM2 | `truncated` / `no SINE` / `no match`, one segment each | 1 each | **3.47 pt** each — still visible, just too narrow to hold a number |
    | Companion figure (B) | HiTE | `fragment only` | 1 | **0.18 mm** |
    | Companion figure (B) | HiTE | `fragment in TE` | 2 | **0.37 mm** |
    | Companion figure (B) | RM2 | `fragment only` | 1 | **0.22 mm** |
    | Companion figure (B) | RM2 | `no LINE` | 1 | **0.22 mm** |

    All four segments in the companion figure remain **below 0.4 mm** and are invisible to the eye at print size. ★ HiTE's `no match` has 0 entries,
    so that segment does not exist on the figure at all and does not belong to the "invisible" category.
17. **Two regression scripts carry assertions from the previous round; a "FAIL" from them does not mean the figure is wrong**:
    `check_panelE_regression.py` hard-codes "only panel (E) may change", yet (D) and (G) also changed this round as requested;
    part one of `6_plot_LINE/1_figure/check_panelB.py` hard-codes "not a single pixel of the (A) region may move", yet (A)'s medians were
    reformatted this round as requested. ★ Whether to relax the criteria or keep them as "a snapshot of the previous round" is the user's call;
    until then, **use `check_pixel_regression.py` instead** (no hard-coded coordinates; it locates differences by ink blocks sliced automatically).
    ★ Note added on the evening of 2026-08-18: round 6 reran `check_panelB.py` against "the deliverable as it stood before this round's changes"
    as the baseline, giving 0 differences in the (A) region and the (C)(D) region and exit code 0 — but that is only because the baseline was
    swapped for the pre-change image of the same round, and it **does not mean that hard assertion has been fixed**; against any earlier baseline
    it still reports failure. Part two of the same script had its assertions inverted to match the new figure in the same round (see §3.6).
18. **The historical backup directories named in this README have been cleaned up and none of those paths exists any more**:
    `1_figure.bak_20260815{,b,c}/`, `1_figure.bak_20260817/` and `2_check_SINE.bak_20260814/`
    are still referenced in §3.3 / §8 and in the comments of `plot_figure.py` (an `ls` this time confirms none of them is on disk).
    ★ The record is kept to preserve "what was changed at the time", **but do not go there to retrieve old code**.
    **No backups are kept in this directory either** (a standing requirement from the user): the baseline snapshot taken before editing a figure
    lives outside this directory and is discarded once verification passes — so do not expect to find any `*.bak_*` here.
19. **★ If an upstream criterion changes, both `0_data` scripts must be run together** (`make_data.py` and
    `make_scatter2d_sine.py`). They cover one half each: p1–p8 is the old five-bucket set, p9/p10 the six-bucket set.
    Run only one and (C)(D) and (E)(G) freeze at two different points in time — this round's clash between (G) and (E) (83.9% vs 77.4%)
    is another form of the same disease.

## 6. Verification (rerun after every figure change)

### 6.1 The verification scripts that exist (all read-only; none modifies a file)

| Script | What it checks | Actually run this time (2026-08-18) |
|---|---|---|
| `1_figure/check_fig.py <png>` | non-white pixels in the 3 px band on each of the four edges + ink bounding-box margins + whitespace bands | run this round on both the main and the companion figure: 0 non-white pixels in the 3 px band on all four edges, both **PASS**, exit code 0 (margins in §6.2) |
| `1_figure/crop_panels.py <png>` | crops the figure panel by panel for block-by-block visual inspection | edge checks cannot detect overlap inside a panel, so this step must not be skipped |
| `0_data/check_scatter2d_sine.py [datadir]` | reconciles p9 / p10 against the upstream `coverage.tsv` row by row | — |
| `1_figure/check_panelE_data.py <0_data>` | (E)'s points and counts share one source: the six buckets counted entry by entry from p9 == p10; rows with `has_gold_hit=NO` must have y = NA | all 5 checks pass, exit code 0; six-bucket totals 30 / 3 / 4 / 62 / 16 / 4 (★ since the evening of 2026-08-18 these totals **are no longer printed in the legend** and serve only for data-side verification) |
| `1_figure/check_panelE_stacked.py <0_data>` | whether every number printed on the figure is a p10 number; recomputes "does it fit" segment by segment | all 4 checks pass, exit code 0; bar area **166.51 pt** (was 129.08 pt); the RM2 row still has 3 segments too narrow (1 entry = 3.47 pt each); **the two row-right lines are gone from the panel**, and that line of the script now only prints "data-side reference (not printed on the panel)" |
| `1_figure/check_panelG_render.py <SINE.png> <p10.tsv>` | back-computes each bar's percentage in (G) from the rendered figure (taking the scale from the length of the left spine, `set_bounds(0,1.0)`) and compares it against p10 cell by cell | run this round, all 12 cells checked: the 7 bars are all within ±0.6%, the other 5 cells confirmed blank (no output / omitted), exit code 0 |
| `1_figure/check_bucket_colors.py [threshold]` | pairwise CIEDE2000 / CIE76 between the six bucket colours and the five source colours | the new `E_truncated` colour's minimum dE00 is **22.08** (against EDTA red); three old-debt pairs will always trigger an error, see pitfall 14 |
| `1_figure/check_pixel_regression.py <baseline png> <new png> [white-gap px]` | pixel-by-pixel regression; differences are located within ink blocks sliced automatically at all-white rows/columns, with no hard-coded coordinates | round 5 used it to confirm that only the (D)(E)(G) blocks changed with 0 differences outside them; round 6's pixel regression used `6_plot_LINE/1_figure/check_panelB.py` instead (see §3.6) |
| `1_figure/check_panelE_regression.py` | the previous round's hard assertion "only panel (E) may change" — **obsolete**, see pitfall 17 | will report "things outside panel E changed too" |

Before using a regression script, `cp -a` the current deliverable to serve as the baseline. ★ Keep the baseline **outside this directory**
(a standing requirement from the user: no backups in the directory) and discard it once verification passes.
★ The baseline must have been rendered in **the same python environment**: font rasterisation differs by thousands of pixels between
environments, so an old image from another environment used as the baseline mixes glyph jitter unrelated to your change into the differences.

### 6.2 Measurements this time (four deliverables; commands `check_fig.py` / `pdffonts` / `pdfinfo`)

| Deliverable | PNG | 3 px band, four edges | Ink margins top/bottom/left/right (mm) | PDF page | Embedded fonts |
|---|---|---|---|---|---|
| `Fig_zebrafish_combined` | 2007 × 2379 px = 169.9 × 201.4 mm | 0/0/0/0 PASS | 3.22 / 3.30 / 2.03 / 2.20 | 481.896 × 570.96 pts = 170.0 × 201.4 mm | Liberation Sans / -Bold / -Italic |
| `Fig_zebrafish_brief` (archived, not in the manuscript) | 2007 × 1125 px = 169.9 × 95.2 mm | 0/0/0/0 PASS | 3.47 / 3.30 / 2.03 / 2.20 | 481.896 × 270 pts | Liberation Sans / -Bold (no italic species names) |
| `Fig_zebrafish_SINE` (archived, not in the manuscript) | 2007 × 1296 px = 169.9 × 109.7 mm | 0/0/0/0 PASS | **4.32** / 2.96 / **10.75** / 3.98 | 481.896 × 311.04 pts | Liberation Sans / -Bold / -Italic |
| `Fig_LINE_truncation` (companion figure, same scripts) | 2007 × 1440 px = 169.9 × 121.9 mm | 0/0/0/0 PASS | 2.71 / 4.15 / 2.88 / **1.35** | 481.896 × 345.6 pts | Liberation Sans / -Bold / -Italic |

The brief and SINE rows above are the previous round's measurements (both are archived and not in the manuscript, and round 6 did not re-measure them);
the combined and companion rows were measured this round, on the evening of 2026-08-18. The companion figure's right margin going 3.13 → **1.35 mm**
is a product of this round: once the bars fill the axes frame the rightmost ink is the bar itself rather than the row-end text —
**the layout was not squeezed**, and all four edges still PASS.

All four PDFs show **no DejaVu fallback** and are `emb=yes sub=yes` throughout.
The SINE version's left margin of 10.75 mm is on the large side because the room `left=0.125` reserves for panel (A)'s long y labels goes unused there;
**this is an old problem, not something any round introduced**, and fixing it means adjusting `left` for `fig_sine` alone.

### 6.3 Two old tricks worth keeping

- **Count the horizontal whitespace runs across the whole figure** (runs of consecutive rows with 0 non-white pixels): this measures directly
  how many holes are left in the layout and how wide each is, and it balances a layout far more accurately than the eye.
  In the combined version the largest whitespace run is 5.33 mm (between row C and rows D/E) and the second largest 4.23 mm
  (between rows D/E and rows F/G), with top and bottom margins of 3.22 / 3.30 mm — already balanced (re-measured this time, same values).
- **When editing a single panel, subtract the before and after PNGs pixel by pixel** and confirm that every difference lies inside the panel you
  touched and that everything outside it is 0. Round 3 used this to prove "only G was touched" (code in §3.3); this round
  `check_pixel_regression.py` does the same job, with the advantage that no rectangle has to be written out by hand.

## 7. To do

- [x] ~~Figure caption~~ written up as a separate document (Chinese version; seven main-figure panels + four companion panels)
- [ ] English version of the caption
- [ ] Figure numbers undecided; the main text uses placeholders throughout (the caption file likewise uses placeholders for the figure numbers)
- [ ] If the "two figures" option is taken, decide whether the SINE health-check figure is a main figure or SI
- [ ] Whether Panel C should add classes beyond tRNA (7 are drawn at present: DNA/LTR/LINE/SINE/RC/tRNA/Unknown)
- [ ] **Whether to clean up the parent palette's three colliding pairs** (pitfall 14) — this touches the finalised Sankey diagrams and needs the user's decision
- [ ] **What to do with the two regression scripts carrying outdated assertions** (pitfall 17): relax the criteria, or keep them as "a snapshot of the previous round"
- [x] ~~The legend totals, the row-right `n` and the row-right per-bucket count string of (E) / companion (B)~~ deleted at the user's request on the evening of 2026-08-18 (§3.6)
- [ ] Whenever the main text or SI cites a cell-by-cell count, always point to `table_six_bucket_counts_20260818.{md,tsv}` (the figure no longer carries them, pitfall 16)

## 8. Directory

```
3_plot/
├── README.md              this file
├── 0_data/
│   ├── make_data.py             emits p1..p8, reads upstream only, rerunnable (panel7 pinned to strict)
│   ├── make_scatter2d_sine.py   emits p9 + p10 (six buckets), pulls columns only, recomputes no criterion
│   ├── check_scatter2d_sine.py  data-side verification: p9/p10 vs coverage.tsv
│   ├── p1..p8 *.tsv             the old five-bucket panel data (only p1/p2/p4/p5/p8 are plotted now)
│   ├── p9_scatter2d_sine.tsv    per-entry 2-D coordinates (used by the alternative scatter version and check_panelE_data.py)
│   └── p10_buckets6_sine.tsv    ★ six-bucket count long table, panels (E) and (G) both feed on it
└── 1_figure/
    ├── plot_style.py       rcParams + palette + six-bucket constants + CELL_SEP / fmt_med (shared with the companion via symlink)
    │                       ★ CELL_SEP is still there, but (E) and companion (B) stopped using it on the evening of 2026-08-18
    ├── plot_panels.py      the seven panel functions (E_XMAX is now 1.0, bars fill the axes frame)
    ├── plot_figures.py     assembles the three deliverables (brief / SINE must be moved back to the archive once produced)
    ├── check_fig.py / crop_panels.py                       general verification on the plotting side
    ├── check_panelE_data.py / check_panelE_stacked.py      reconciles panel (E)'s data against its printed text
    ├── check_panelG_render.py                              back-computes (G) from the rendered figure
    ├── check_bucket_colors.py                              colour-difference verification (CIEDE2000)
    ├── check_pixel_regression.py                           pixel-by-pixel regression (automatic block slicing)
    ├── check_panelE_regression.py                          ★ assertions are obsolete, see pitfall 17
    └── Fig_zebrafish_combined.{png,pdf}                     ★ only the combined version is kept, the other two see below
```

**Moved into the archive on 2026-08-18 (moved, not deleted; with `restore.sh` and `archive_manifest.tsv`)**:
`_archive_not_in_manuscript_20260818/3_plot/1_figure/` took in `plot_panel_E_alt.py` /
`plot_panel_E_alt_scatter.py` and `panel_E_alt_*.{pdf,png}` (the two alternative renderings of panel (E), **do not delete**),
`Fig_zebrafish_brief.{png,pdf}`, `Fig_zebrafish_SINE.{png,pdf}`, `_crop/` and `__pycache__`;
`_archive_not_in_manuscript_20260818/3_plot/0_data/` took in the old `__pycache__`.
The same batch also archived `7_containment_LINE/`, `4_SINE_multispecies/2_figure/`,
the `plot_panel_B_alt*.py` and `panel_B_alt_*.{pdf,png}` of `6_plot_LINE/1_figure/`,
`2_check_SINE/1_blastn/gold_vs_SINE.m6`, and the large step-2 files of the five species.

Historical version record (**the directories themselves have been cleaned up and the paths no longer exist, see pitfall 18**):
`1_figure.bak_20260815/` (before round 1), `1_figure.bak_20260815b/` (before round 2, "clear the text + soften panel B's
palette"), `1_figure.bak_20260815c/` (before round 3, "make panel G opaque + slanted per-bar labels").
★ **No backups are kept in this directory** (a standing requirement from the user): the baseline snapshot taken before editing a figure lives
outside this directory and is discarded once verification passes, so there is neither a `*.bak_*` snapshot of a deliverable nor a `README.md.bak_*` here.
To trace "what was changed at the time", read the round-by-round record in §3.1–§3.6 of this file.
