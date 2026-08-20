# 6_plot_LINE — LINE truncation companion figure

**What this does**: turns the results of `5_check_LINE` into a four-panel companion figure. The main
figure (`3_plot`) tells the complete **SINE story** (EDTA/RM2 make short elements long); this figure
tells the **LINE story** (the same two tools make long elements short).

**Date**: 2026-08-20 (**the gold standard in panel (A) changed from a dashed median line into a box placed
alongside the three de novo boxes**, four boxes per group, see §8.6; later that evening the Arabidopsis gold
standard was **reduced family-wise** to 12 representatives, see §8.7).
Before that, 2026-08-19 (**panel (A) changed from "per-entry scatter of the three zebrafish sources" to
"length boxplots across five species"**, see §8.5).
Before that, 2026-08-18 (panel (B) went strict/gold side by side → 2-D scatter → **six-bucket stacked bars**,
final version in §8.2; palette and median formatting changed in step, see §8.3; that same evening the legend
counts and the two lines of row-end text were deleted and the bars made to fill the axes frame, see §8.4)
**Environment**: conda base (python 3.12.2 / matplotlib 3.9.2)

**Output**: `1_figure/Fig_LINE_truncation.{png,pdf}`, **170.0 × 121.9 mm**

**Conclusion in one sentence**: the entries EDTA/RM2 label `LINE` have the class right but the boundaries
wrong — their length is only 0.281 / 0.292 of the homologous gold-standard entries, and only 4.3% of
gold-standard LINEs can be recovered end to end by a single fragment (HiTE 74.3%);
**this too-short direction is consistent across all five species** ((A), the cross-species evidence added on 2026-08-19).

---

## 0. Why this is a separate figure, and how it joins the main figure

Main-figure panels A–G already form a closed-loop SINE story (library composition → diagnostic labels →
per-class lengths → SINE audit → the ledger of the filtering scheme → cross-species). The four LINE panels
do not fit in, and should not: **the LINE failure runs in the opposite direction from SINE, and the criteria
differ as well** (see `5_check_LINE/README.md` §0); mixing them into one figure would make readers assume the
same set of criteria simply carries over.

**The hook between the two figures is panel (C) of the main figure.** That panel draws the five-source length
distribution per TE class, where:

| class | median of the reference group (Repbase/Dfam/HiTE) | EDTA | RM2 | direction |
|---|---|---|---|---|
| SINE | 277–360 bp | 2,321 | 3,322 | **7–10× too long** |
| LINE | 4,106.5–4,678 bp | 757 | 770 | **5–6× too short** |

Two adjacent cells, the same two tools, and the boxes run in opposite directions; whereas in the DNA / LTR
cells to the left all five sources sit at roughly the same level, a natural negative control (showing that
EDTA/RM2 are not simply "bad at everything"). Both numbers are already on the existing main figure; this
figure picks up the LINE cell from there.

★ **Since 2026-08-19 panel (A) is itself cross-species**: main-figure (C) draws zebrafish only, so the sentence
"the too-short direction is consistent across five species" had no carrier anywhere on the figure (of the four
panels only (D) was cross-species, and (D) plots the truncation rate, not length); panel (A) now carries it,
see §2.2 and §8.5.

★ **The main figure currently highlights only the SINE cell.** To highlight the LINE cell as a "second
detection point", the change goes into `panel_C` of `3_plot/1_figure/plot_panels.py` (add an `axvspan`) —
**the main figure was not touched in this round**, not a single character of it, and this is left for the user to decide.

---

## 1. How to reproduce

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

P=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/6_plot_LINE

# Prepare the data (two scripts; both read 5_check_LINE only, neither recomputes criteria nor re-runs blastn)
python3 $P/0_data/make_data.py      $P/0_data   # q1..q5
python3 $P/0_data/make_scatter2d.py $P/0_data   # q6 + q7 (six buckets; panel (B) consumes q7)

# Draw the figure
cd $P/1_figure && python3 plot_figure.py $P/0_data $P/1_figure

# Verification
python3 $P/0_data/check_scatter2d.py $P/0_data                          # data side: q6/q7 vs upstream
python3 $P/1_figure/check_fig.py     $P/1_figure/Fig_LINE_truncation.png
python3 $P/1_figure/measure_rowgap.py $P/1_figure/Fig_LINE_truncation.png   # clear gap between the two rows
```

★ If the upstream criteria change, **run both data-prep scripts**: q1–q5 and q6/q7 each cover half, so running
only one leaves (A)(C)(D) and (B) frozen at two different points in time (this exact thing happened on the main
figure, see `3_plot/README.md` pitfall 19).

`plot_style.py` and `check_fig.py` are **symlinks** to the same files under `3_plot/1_figure/` — palette,
rcParams and font settings are character-for-character identical to the main figure, so editing the main figure
propagates here (which is exactly the intent).
Constants specific to LINE live in `1_figure/style_line.py`, which **only adds; it never overrides any
main-figure colour value**.

---

## 2. The four panels

| Panel | What it plots | Sources present | File it reads | Counterpart in the main figure |
|---|---|---|---|---|
| A | LINE length boxplots, **five species** x **four items** (box = IQR, centre line = median, whiskers = 5th–95th percentile, no outliers drawn, log axis); n printed vertically directly under each box | **that species' own gold-standard library** + HiTE / EDTA / RM2 | `q8_gold_lengths.tsv` (gold standard, per entry) + `q6_scatter2d.tsv` (de novo per-entry qlen) | corresponds to (D), but the prior direction is reversed; both panels have four items per group and are geometrically isomorphic |
| B | triage **six-bucket** horizontal stacked bars, each row stretched to 100%; **only the in-segment counts remain on the panel** (printed only where they fit), no n at the row end, no per-segment count string | HiTE / EDTA / RM2 | `q7_buckets6.tsv` | corresponds to (E), same design item by item |
| C | end-to-end recovery on the gold side (can one real LINE be pushed back in full by a single library sequence?) | **all five sources** (Repbase serves as the "fully recovered" yardstick) | `q3_gold_restore.tsv` | **replaces (F)**, see §2.1 |
| D | cross-species truncation rate, five species × four sources | Dfam / HiTE / EDTA / RM2 (**no Repbase**) | `q4_xspecies.tsv` | corresponds to (G) |

★ The source sets of the four panels are **deliberately different** ((A)(B) three sources, (C) five, (D) four);
this is not an omission, and the caption must say so.
★ The species sets differ too: **(A)(D) are five species, (B)(C) are zebrafish only** (before 2026-08-19 all
three of (A)(B)(C) were zebrafish only).
★ **(A) and (D) both have four items per group in one-to-one positional correspondence, but the first item is
not the same thing**: in (A) it is each species' own **gold-standard library**, in (D) it is **Dfam**. This has
to be clear before reading one panel against the other; the caption says so.

`q2_buckets.tsv` (the old strict/gold side-by-side pair of five-bucket + six-bucket counts) is not plotted; it
was the raw material for the side-by-side version of (B), and **must not be deleted**.
`q1_line_lengths.tsv` (zebrafish, per entry) and `q5_gold_stats.tsv` (zebrafish gold-standard five-number
summary) have also been off the figure since 2026-08-19 — they were the raw material of the old panel (A) and
**must likewise not be deleted**: `q5` is the only ready-made five-number summary of gold-standard lengths, and
`q1` carries columns such as `bucket_strict` / `gold_len_ratio` that `q6` lacks.
`q6_scatter2d.tsv` went the other way, **from "not plotted" to being the data source of panel (A)** (only its
`species`/`source`/`qlen` columns; the two coordinate columns are now used only by the archived scatter variant).
`q8_gold_lengths.tsv` was added on 2026-08-20 (`0_data/make_gold_lengths.py` pulls `gold_len` out of the
`3_gold_side/gold_side.tsv` of the five species and concatenates them, 2006 rows) — once the gold standard in
(A) turned from a single median into a box, `gold_line_med_len` from `q4` was no longer enough: a box needs a
five-number summary.

### 2.1 Why (C) is not a transplant of main-figure (F)

Main-figure (F) plots "how many false SINEs a length ceiling removes, and how many true SINEs it destroys in
the process". **That panel does not hold for LINE**: SINEs suffer from being too long, so a length ceiling is a
genuinely workable remedy; LINEs suffer from being too short, and filtering out the short ones only discards
data, it does not make elements complete — the remedy for truncation is extension/reconstruction, not filtering.
So this cell asks about "degree of recovery" instead: given one real LINE, can your library push it back in one
piece? That is where truncation actually lands.

### 2.2 Why (A) became five-species boxplots, and why Arabidopsis gets a box but no reference line

**The reason for the change is that a sentence in the running text had no carrier on the figure.** The last
sentence of the text section ("standardised within-library comparison exposes boundary errors running in
opposite directions") reads "the direction of the deviation on the LINE side is consistent across the five
species", yet before 2026-08-19 only (D) among the four panels was cross-species, and it plotted the truncation
rate, not length. The old panel (A) plotted per-entry scatter for a single species, zebrafish, from which the
reader could see nothing about the other four.

**Median lengths for three sources across five species (the centre line of the boxes in this panel; all
reconciled against the upstream `coverage.tsv`)**:

| Species | HiTE | EDTA | RM2 | gold-standard LINE median | EDTA/HiTE | RM2/HiTE |
|---|---|---|---|---|---|---|
| *A. thaliana* | 5,524.5 | 1,400 | 1,520 | (302, not usable) | 0.25 | 0.28 |
| *O. sativa* | 4,571 | 1,125 | 1,299 | 1,991 | 0.25 | 0.28 |
| *D. rerio* | 4,106.5 | 757 | 770 | 4,196 | 0.18 | 0.19 |
| *Z. mays* | 5,825 | 1,686 | 1,629 | 6,587.5 | 0.29 | 0.28 |
| *Drosophila melanogaster* | 4,360 | 1,750 | 3,372 | 4,662 | 0.40 | **0.77** |

★ **The direction is consistent, the magnitude is far from it** — do not turn "consistent" into "equally severe"
when writing conclusions: in fruit fly the RM2 median of 3,372 bp is already close to HiTE's 4,360 bp (0.77×),
which is a different animal from zebrafish's 0.19×. This is the same fact as the cross-species spread of the
truncation rates in (D), 21.7%–68.3% (EDTA) / 28.1%–73.8% (RM2), measured two ways.

**Why the gold standard is drawn as a box too** (the user's call, 2026-08-20): to align with main-figure (C) —
that panel already places five sources side by side as boxes, and the reference frame is not expressed through a
different line style. A single dashed median gives one point only, from which the reader cannot see how
dispersed the gold standard itself is; drawn as a box, "how much shorter the tested library's box is than the
gold-standard box, and how far their spreads differ" is readable at a glance, and no separate symbol key is
needed for a dashed line.
The colour of the gold-standard box was **changed on 2026-08-20 (the user's call) to the Repbase blue
`#4C78A8`** (= `SRC_COLOR["Repbase"]`, i.e. the blue of the Repbase bar in main-figure (C) and in panel (C) of
this figure); the neutral grey of the first version is retired.
The benefit is that the gold-standard box here echoes the blue Repbase bar in (C) — for zebrafish the gold
standard is Repbase anyway.
★ **The cost has to be caught by the caption**: the "gold standard" in this panel is **each species' own public
library** (zebrafish Repbase / Arabidopsis TAIR10 / rice rice7.0.0 / maize Corn_TE02052020 / fruit fly MCTE), so
borrowing the Repbase blue will tempt readers into assuming all five groups are Repbase. The caption names the
library for every species, and **that sentence must not be deleted when the caption is edited**.
(The other option ruled out was the Dfam green, which would collide with the genuine Dfam green in (C) and (D).)

**The Arabidopsis gold standard is first reduced family-wise, then drawn like the rest, with a white hatched
fill and a vertical `longest copy` label.**

★ **Why the reduction is unavoidable** (cross-library comparison measured on 2026-08-20; the difference in
convention between the five libraries is clean-cut):

| LINE only | Arabidopsis | rice | zebrafish | maize | fruit fly |
|---|---|---|---|---|---|
| entries | 1447 | 90 | 393 | 32 | 44 |
| **families** | **12** | 90 | 393 | 32 | 44 |
| **mean entries per family** | **120.583** | **1.000** | **1.000** | **1.000** | **1.000** |
| median of within-family max/min (whole-library convention) | **154.44** | 11.11 | 8.56 | 1.22 | not applicable |
| sequence headers carrying `loc=`/`strand=` | **all 31189 entries** | 0 | 0 | 0 | 0 |

The other four libraries are **one consensus sequence per family**; those 1447 Arabidopsis entries are
**genomic copies of the same 12 families** — the most extreme, family `ATLINE1_5`, has 91 entries ranging from
21 bp to 6843 bp, one near-full-length element plus 90 degraded fragments.
Drawn directly as a box, what gets measured is the "fragment length distribution" (median 302 bp), which is not
the same quantity as the "complete element length" of the other four boxes.

**Reduction rule**: each family is represented by **its longest copy in the genome**, n = 12.
Taking the longest rather than the median or P90 was settled by measurement — under the three choices the median
of the 12 representative values is **5466 / 2274 / 353 bp** respectively, and only "longest" is on the same order
as the 1991–6588 bp of the other four species; the median-copy option is still fragment length, i.e. it solves
nothing. It also matches the biology: genomic LINE copies are mostly 5′-truncated, so the longest one is closest
to full length.
The rule lives in `0_data/make_gold_lengths.py` (the data layer, where it can be verified), not on the plotting side.

★ **This is a lower-bound estimate**, and the caption/Methods must say so: if a family simply has no
near-full-length copy anywhere in the genome, its representative underestimates. Three families are measured to
be in that situation — TA12 (only 2 copies, longest 345 bp), ATLINE1_3A (160 copies, none ≥ 1 kb, longest
896 bp) and TSCL (longest 1226 bp); the representatives of the other nine families lie between 4031 and 6843 bp.

**The white hatched fill and the label are kept even after the reduction**, and this is the one difference
between this panel and (D) that is easiest to read backwards:

- the truncation rate in (D) **depends** on the coverage-side criterion, which cannot be measured at all for
  Arabidopsis (TAIR10 is copy-level annotation, its gold-standard LINE median is only 302 bp, and 67% are
  shorter than 500 bp), so that whole group is left blank and marked `gold side N/A`;
- this panel plots **the length of the entries themselves**, which depends on no criterion at all and holds for
  all five species — after the reduction the Arabidopsis gold-standard box (12 family representatives,
  Q1 3330 / median 5466 / Q3 5924 bp) is on the same order as the other four species and can be read alongside
  them; it is simply that it takes **the longest copy in the genome** rather than a curated consensus, hence a
  lower-bound estimate. That is what the hatching says.
- The sentence in the running text is itself about "comparison among the sources within a library alone", so the
  within-group contrast for Arabidopsis, HiTE 5,524.5 vs EDTA 1,400 / RM2 1,520, does not depend on the gold
  standard and holds regardless.
- The two encodings are deliberately different: (D) uses `gold side N/A` (the metric cannot be evaluated for the
  whole group, no bars drawn), this panel uses `copy-level` (the box is drawn, only the nature of the reference
  differs). **Do not unify the two when editing the figure.**

★ The before/after of the reduction is itself telling: without it the median of the Arabidopsis gold-standard box
is **302 bp**, an order of magnitude from the other four species (1,991 / 4,196 / 6,587.5 / 4,662 bp);
after it the median is **5,466 bp**, almost level with HiTE's 5,524.5 bp in the same group — the latter is the
comparable quantity.

**Historical record (none of these graphical elements are on the figure any more)**: the first version of (A)
used per-entry scatter + a green IQR band for the gold standard + a dashed green median line.
The band took the IQR rather than the full range because the green band in main-figure (D) is the **full range**
of gold-standard SINEs, 164–590 bp (only 18 entries, so the full range is meaningful), whereas gold-standard
LINEs number 393 with a full range of 414–9,661 bp, too wide to resolve anything — hence
**IQR 2,449–5,484 bp** with the green line at the median **4,196 bp**. After the switch to five species on
2026-08-19 five such bands would have smeared into one, so only the median line was kept; on 2026-08-20 even the
median line became a box.

### 2.3 The hard invariant of (B) (now only in the data; no corresponding element on the figure)

**strict's green segment == gold's green segment + purple segment**, because `E_truncated` is carved out of
`A_true_LINE`. Measured for the three zebrafish de novo tools in this round (`n_A_true_LINE` / `n_E_truncated`
of `q2_buckets.tsv`):

| Source | strict A | = gold A | + gold E | share of that source's n |
|---|---|---|---|---|
| HiTE | 297 | 274 | 23 | 297/332 = 89.5% |
| EDTA | 227 | 46 | 181 | 227/265 = 85.7% |
| RM2 | 245 | 45 | 200 | 245/271 = 90.4% |

★ **Since 2026-08-18 there is no graphical element for this invariant on the figure**: once (B) became
six-bucket stacked bars only the gold block is drawn, and the vertical dotted line that used to mark the shared
x was withdrawn together with the side-by-side version (see §8.2).
`5_check_LINE/0_bin/verify_line.py` still checks it as a verification item (0 violations across five species);
the causal chain "truncated sequences get counted as full-length when the SINE criteria are carried over
verbatim" can now **only go into the running text**, not the caption (a caption describes the figure, and what
is not on the figure does not go in).

---

## 3. Figure caption

**The caption is now a document of its own and this README no longer duplicates its content**:
the figure-caption document (Chinese; kept with the manuscript, not distributed here) (the four companion-figure panels (A)-(D) are in its second section; the seven
main-figure panels are in the first).
The accompanying six-bucket count table: `Full_RLB/table_six_bucket_counts_20260818.md` (`.tsv` is the
machine-readable long form).

The README keeps only the **interface contract** — none of the following has a carrier on the figure, so the
caption file must contain a matching entry, and whenever a graphical element is dropped from the figure that
file must be updated in step:

- **(B) and (C) rest on zebrafish alone; (A) and (D) are five species** (before 2026-08-19 all three of
  (A)(B)(C) were zebrafish only);
- the statistical convention of the (A) boxplots (box = IQR, centre line = median, whiskers = 5th–95th
  percentile, no outliers drawn, log y-axis), word for word the same as main-figure (C); the number printed
  vertically directly under each box is the number of entries n for that item in that species (**not a length**);
- the first box in each (A) group (grey) is **that species' own gold-standard library** (zebrafish Repbase /
  Arabidopsis TAIR10 / rice rice7.0.0 / maize Corn_TE02052020 / fruit fly MCTE), with 1447 / 90 / 393 / 32 / 44
  entries respectively — **not the Dfam that occupies the same position in (D)**, and not one library applied to
  five species;
- the Arabidopsis gold-standard box in (A) is **the 12 representatives left after family-wise reduction** (the
  longest genomic copy of each family), not all 1447 entries of that species' gold standard; why it carries a
  white hatched fill and a `longest copy` label, why this quantity is a lower-bound estimate, and how it is
  **not the same thing** as `gold side N/A` in (D) (see §2.2);
  the gold-standard LINEs of maize and fruit fly number only 32 / 44, i.e. a thin reference set;
- the full definition and order of the six buckets in (B), that in-segment counts are printed **only where they
  fit** (not in every segment), that **four segments are invisible at print size and the figure no longer
  carries any count for them** (pitfall 9; the per-cell counts live only in
  `Full_RLB/table_six_bucket_counts_20260818.{md,tsv}`), and why the first segment reads `full-length` rather
  than `true LINE` (pitfall 7);
- that Repbase 393/393 in (C) is a self-hit identity, whose direction and denominator both differ from (B)'s;
- the reason the whole Arabidopsis group in (D) is `gold side N/A`, that zebrafish Dfam is a **true 0%** and not
  missing data, that the gold-standard LINEs of maize/fruit fly number only 32/44 (a thin reference set), and
  that the number on top of each bar is n, not a percentage;
- for the figure as a whole: the differing source sets between panels are by design, not by omission; and the
  two genus names beginning with D (*D. rerio* and *Drosophila melanogaster*) must be kept apart.

## 4. Pitfalls

1. **★ "true 0%" and "left blank" in (D) must use different encodings.** Dfam in *D. rerio* is a genuine 0%
   (not one of its 282 entries is truncated), drawn as a **zero-value stub sitting on the baseline** (same width
   and colour as the bars, about 1% high) + the n on top; for *A. thaliana* the whole group has no bars at all,
   its tick label is greyed out and a vertical grey `gold side N/A` is added.
   ★ In the first version both were simply blank, which an independent review judged a blocker — that group is
   precisely the most important negative control of this figure, and reading it as "missing data" would directly
   weaken the conclusion. This is the same principle as distinguishing "zero output" from "omitted" in main-figure (G).
2. **★ Repbase in (C) is an identity**, and must not be read as "Repbase is the best". See §3.
3. **★ Two Latin names beginning with D**: (D) contains both *D. rerio* and *Drosophila melanogaster*, and the
   genus of the latter is **spelled out in full and broken over two lines** precisely so that it cannot be
   confused with the former (writing *D. melanogaster* would be ambiguous, and on one line it would push past
   the right edge of the text block — measured).
4. **★ The legend has to stay inside the axes of (B), and this is the one place where this panel must differ
   from main-figure (E)**. This panel is in the top row, so a legend below the axes would drop straight onto (D)
   in the bottom row — which is exactly what the first version did. How it is done: `SB_YLIM = (2.45, -0.95)`
   lifts out some head room (and, incidentally, is given in reverse order so that "the first row is on top", so
   `invert_yaxis` is no longer needed) + `spines.set_bounds` pulls the left and right spines back to the block
   the plotted elements actually occupy; the legend hangs at `bbox_to_anchor=(0.5/SB_XMAX, 1.005)`, inside the
   axes at the top (after `SB_XMAX` went back to 1.0 on the evening of 2026-08-18 that expression is simply
   `(0.5, 1.005)`; the code was left as written).
   Main-figure (E) is in the bottom row, and only there does the legend hang below the axes (`(-0.02, -0.26)`) —
   **do not copy the legend parameters from one side to the other when reworking the layout**. This is the same
   pitfall as pitfall 4 in the main-figure README.
5. **`plot_style.py` is a symlink**, not a copy. To change the palette of this figure, edit `style_line.py`, and
   **do not edit the file the symlink points at** (that one belongs to the main figure and is final).

6. **★ Some triage-bucket colours are close to source colours; this is a known problem inherited from the main
   figure**: `full-length` green `#4E9E5B` ≈ Dfam green `#59A14F`, `fragment only` yellow `#F2C14E` ≈ HiTE
   yellow `#EDC948`.
   This is exactly the situation when main-figure (E) coexists with (A)(C)(G) (pitfall 6 in the main-figure
   README records Repbase clashing with DNA, the same in kind); it is avoided by **having them appear in
   separate panels, each with its own legend**, and this figure follows suit.
   ★ The newly added `truncated` first took `#7EB7C9`, which clashed with the RM2 teal `#76B7B2` (RGB
   126,183,201 vs 118,183,178, **a CIEDE2000 of only 10.12**). In between, the main-figure round of 2026-08-17
   wrote `#7EB7C9` into the shared `plot_style.py`, so this figure had no choice but to inherit it;
   **on 2026-08-18 the user ruled it back to the soft purple `#B279A2`** (= the parent `CLS_COLOR["LINE"]`), the
   change being made in that one place in the shared file so that both figures follow along and "same bucket,
   same colour across figures" still holds. The minimum dE00 of the new colour against the other five segment
   colours and the five source colours is **22.08** (against EDTA red), computed live in this round by
   `3_plot/1_figure/check_bucket_colors.py`.
   **Before adding or changing a segment colour you must run that script; do not go by colour names alone, and
   do not go by RGB differences alone.**
   ★ Note that at its default threshold of 10 the script **inevitably reports "Error: 3 pairs below the
   threshold"**; those are the three legacy pairs of the parent listed above (green vs Dfam 3.57, yellow vs HiTE
   4.45, red vs EDTA 9.95), not introduced in this round — only check whether it reports **new** pairs below the
   threshold.

7. **★ The term "full-length" denotes two different quantities in (B) and in (C)**, which is why the axis title
   of (C) deliberately reads `recovered end-to-end`. (B): query side, threshold 0.50, denominator = the number of
   sequences in the library; (C): gold side, threshold 0.80, denominator = the 393 gold-standard LINEs. EDTA
   scores 17.4% in one panel and 4.3% in the other, **which is not a contradiction**. Think this through before
   rewording anything.
8. All nine pitfalls of `5_check_LINE/README.md` **carry over** (the Arabidopsis copy-level gold standard, the
   thin reference sets of maize and fruit fly, tier-80 giving `has_partner=NO` across the board for LINE, the
   tie-breaking rules, and so on); read that file before starting.

9. **★ Four segments of (B) are invisible to the eye at print size, and since the evening of 2026-08-18 the
   figure carries no count for them at all**. The width of the data area, measured from the axes frame:
   **45.69 mm** at `SB_XMAX`=1.33 → **60.77 mm** now (at 1.0) (= 172.25 pt).
   The four segments widened with it but **all remain below 0.4 mm** (before the arrow is the old value at 1.33,
   now void; after it is this round's measurement):
   HiTE's `fragment only`, 1 entry, 0.14 → **0.18 mm**, and `fragment in TE`, 2 entries, 0.28 → **0.37 mm**;
   RM2's `fragment only`, 1 entry, 0.17 → **0.22 mm**, and `no LINE`, 1 entry, 0.17 → **0.22 mm**.
   (HiTE's `no match` has 0 entries, so that segment is not on the figure at all and does not count as "invisible".)
   ★ **This pitfall did not go away in this round, it became more pressing**: the second row-end line used to be
   the only carrier of those four numbers and has been deleted at the user's request (§8.4), while the segments
   themselves are too narrow to print into — **the per-cell counts now live only in
   `Full_RLB/table_six_bucket_counts_20260818.{md,tsv}`**, running text and SI must cite that table, and the
   caption must state as much.
   For comparison: main-figure (E) has no invisible segment anywhere (at `E_XMAX`=1.29 the narrowest segment is
   0.95 mm; after the change to 1.0 the bar area grew from 129.08 pt to 166.51 pt and the narrowest segment
   widened with it — the new value has **not been measured**).
10. **★ `SB_XMAX` used to be the valve dividing "data area vs. row-end white space"; after all row-end text was
    deleted on the evening of 2026-08-18 the white space was given up, so `SB_XMAX = 1.0` now and the bars fill
    the axes frame**. Both changes really happened, so do not read only the current value:
    **1.19 → 1.33 during the day of 08-18**, in order to fit the longest string of the second row-end line,
    `274·23·1·2·32·0` (measured at 40.9 pt at 5.6 pt type, against only 27.5 pt of old white space); the cost was
    the data area shrinking 144.7 → 129.5 pt, which took HiTE's `truncated` segment (6.93%) from 10.03 pt down to
    8.97 pt, below the 9.72 pt threshold of `seg_fits`, so **that `23` no longer fitted inside the segment**.
    **1.33 → 1.0 on the evening of 08-18**: the user ruled that the two row-end lines and the legend counts be
    deleted, the white space was no longer needed, and the data area went 129.5 → **172.25 pt** (+33%); the payoff
    is that more counts now fit inside the segments — **that `23` came back**, and RM2's `fragment in TE` `16`
    newly fits as well (8 on the panel in total, see §8.4).
    ★ The earlier comment in `style_line.py` about a "feasible interval [1.156, 1.227]" was written precisely to
    preserve that `23`, and has been rewritten along with the two changes. ★ If white space at the row end is ever
    wanted again, first work out where the counts of the four invisible segments of pitfall 9 will go; and if the
    data area really has to be widened beyond 1.0, the only lever left is pushing `wspace` of `gs_top` below 0.42,
    which would also change the geometry of panel (A) — **that is a layout decision, do not make it casually**.
11. **★ The row order of table q7 is not the segment order on the figure**: the rows of `q7_buckets6.tsv` run
    A, E, **B1, B2**, C, D (following the write order of `classify_line.py`), whereas segments 3 and 4 on the
    figure are **B2 first** (`BUCKET_ORDER`).
    Plotting and verification must always take values by `BUCKET_ORDER`; following the table's row order makes
    segments 3 and 4 of (B) and (E) disagree with the legend.
    The full mapping between segment order and the six bucket keys (Chinese and English) is in
    `3_plot/README.md` §4.1 (both figures share that one table; do not keep separate copies).
12. **`load()` takes its keys with `k[:2]`, which will collide on the day `q10` is added.** Right now q1–q7 have
    no conflict so nothing breaks; the main figure already stepped on it: `k[:2]` of `p10_buckets6_sine` is
    `"p1"`, which overwrites the whole of `p1_source_composition`, and what panel (A) then draws mysteriously
    turns into six-bucket counts. The main figure now passes keys explicitly; this figure **must be changed in
    step before a tenth table is added** (see pitfall 13 in `3_plot/README.md`).
13. **`check_panelB.py` hard-codes coordinates in its first part; a reported failure does not necessarily mean
    the figure is wrong, and whether it fires depends on which version the baseline is.**
    It asserts "not one pixel of region (A) may move": **during the day of 2026-08-18** the median in (A) was
    changed as requested from `4106` to `4106.5` (`fmt_med`), so it reported one failing item with a difference
    of 851 px — and that number is precisely the evidence that the change took effect (regions (C) and (D) still
    reported 0 difference in the same script).
    ★ **It does not fire in the evening round of 2026-08-18**: the baseline is the daytime version and only (B)
    was touched in that round, so regions (A) and (C)(D) both differ by **0 pixels** and the first part passes in
    full, while region (B) differs by 100729 px (3.49% of the whole figure), exit code 0.
    ★ Whether the criterion should be changed so that it no longer hard-codes coordinates is still for the user
    to decide; until then the main figure's `check_pixel_regression.py` (which hard-codes nothing and registers
    automatically segmented ink blocks) can be used instead.
14. **Median formatting goes through the shared `fmt_med()`; do not revert to `"%d" % int(med)`.** ★ After panel
    (A) was reworked on 2026-08-19 **this figure no longer prints any median at all** (the centre line of a box
    is the median, and the reader takes it off the y-axis), so this item applies only to the main figure and the
    other call sites of `fmt_med`; the value 4106.5 now appears only in the running text.
17. **★ The first x-axis slot of (A) reads `gold`, the first slot of (D) is `Dfam`, and the two are not the same
    thing**. The geometry of the two panels was made isomorphic on purpose (five species x four items, same
    step/width, 45° slanted labels) exactly so that they can be read against each other, but the first item
    within a group is "that species' gold-standard library" in one and the specific source Dfam in the other.
    The caption has to spell this out, otherwise the isomorphic layout will actively mislead readers into taking
    the two for the same column.

16. **★ Do not merge the `longest copy` of (A) and the `gold side N/A` of (D) into a single encoding.**
    Their scopes differ: an unusable coverage side (Arabidopsis) only affects **quantities that depend on the
    gold standard** (six-bucket classification, truncation rate, coverage, length ratio), not **the length of the
    entries themselves**. That is why Arabidopsis is left blank for the whole group in (D) yet still gets its box
    in (A) (only that the box must first be reduced family-wise, and then hatched on white to signal that it
    takes the longest copy in the genome rather than a curated consensus).
    ★ This is a criterion boundary newly introduced during the 2026-08-19 rework, and the caption must carry a
    matching entry, otherwise readers will take the Arabidopsis box in (A) for "a plot made from unusable data".

15. **The historical backup directories referenced in the README and in code comments have been cleaned up, and
    those paths no longer exist**: the docstring of `plot_figure.py` mentions that "the earlier strict/gold
    side-by-side version is in `1_figure.bak_20260817/`", and there are a few `1_figure.bak_20260815*` over in
    `3_plot`; an `ls` in this round confirms that none of them is on disk.
    ★ The record is kept in order to preserve "what was changed at the time"; **do not go back to them for old
    code**. ★ The batch of `*.bak_20260818` from the evening of 2026-08-18 has likewise been removed under the
    "no backups inside the directory" rule, so **this directory now has no rollback point at all**.
    The only two places from which old material can still be retrieved are the alternative plotting scripts
    (`plot_panel_B_alt*.py` and `panel_B_alt_*.{pdf,png}`) in
    `Full_RLB/_archive_not_in_manuscript_20260818/` (moved, not deleted, with `restore.sh` and a manifest), and
    the pre-rework figure baseline kept locally on the main line.

---

## 5. Verification

| Script | What it checks | Actually run this round (2026-08-18) |
|---|---|---|
| `1_figure/check_fig.py <png>` (symlink to the main figure) | the 3 px band on all four edges + the margin of the ink bounding box + blank bands | see the table below, edge check **PASS** |
| `1_figure/measure_rowgap.py <png>` | the clear gap between the top and bottom rows of panels | **39 px = 3.30 mm** (measured three times, at `SB_XMAX` 1.19 / 1.33 / 1.0, the same value each time, not compressed) |
| `0_data/check_scatter2d.py [datadir]` | row-by-row reconciliation of q6 / q7 against the upstream `coverage.tsv` | — |
| `1_figure/check_panelA.py [datadir]` | reads the body/median/whiskers/n, fill colour and hatch encoding of all 20 boxes back off the ax built by `build()` and, **bypassing q6/q8**, reconciles them directly against `5_check_LINE/*/2_classify/coverage.tsv` and `*/3_gold_side/gold_side.tsv`; ★ the Arabidopsis family-wise reduction is **independently reimplemented on the verification side** (it does not read the `is_rep` column of q8), so a mismatch between the two means the reduction rule has been changed | **all passed on 2026-08-20** (20 boxes x 4 geometric items + 20 fill-colour items + 5 hatch/label items + 5 layout/reduction invariants), exit code 0 |
| `1_figure/check_panelB.py <before.png> <after.png> <0_data>` | part one, pixel-by-pixel regression; part two, reads the bar segments and the text back off the ax built by `build()` and reconciles them item by item against q7/q6 | **all 20 items of part two OK** (including "no row-end n / per-bucket count string on the panel (residue found: none)" and "six legend keys, order = segment order, no count after the key"); in part one regions (A) and (C)(D) differ by 0 and region (B) by 100729 px (3.49%), **exit code 0**, see pitfall 13 |
| `3_plot/1_figure/check_bucket_colors.py` | pairwise colour differences between the six segment colours and the five source colours | minimum dE00 of the new `E_truncated` colour = 22.08; three legacy parent pairs inevitably raise an error (**exit code 1**), see pitfall 6. ★ Not one byte of `plot_style.py` was touched in the evening round of 2026-08-18, so those 3 pairs are a pre-existing state, unrelated to the rework |

`check_fig.py` / `pdffonts` / `pdfinfo` measurements (2026-08-18; the edge bands and ink margins were **re-run
after the rework that evening**):

| Item | Measured |
|---|---|
| PNG size | 2007 × 1440 px = 169.9 × 121.9 mm |
| non-white pixels in the 3 px band on each edge | top 0 / bottom 0 / left 0 / right 0 — **PASS** |
| margin of the ink bounding box | top 2.71 / bottom 4.15 / left 2.88 / **right 1.35** mm (★ the 3.13 mm recorded in the old README is void, see below) |
| PDF page | 481.896 × 345.6 pts = **170.0 × 121.9 mm** |
| fonts embedded in the PDF | LiberationSans / -Bold / -Italic, **no DejaVu** (measured during the day of 2026-08-18; `pdffonts` was not re-run that evening after the middot strings were deleted, so **not measured**, but there is no middot `·` left on the panel) |

★ The right margin swings back and forth between the three settings, and although both ends are 1.35 mm the
cause differs: at `SB_XMAX`=1.19 it is 1.35 mm (the rightmost ink is the overflow of the x-axis title) → after
the change to 1.33 it is **3.13 mm** (the data area narrows, so the rightmost ink is no longer the title, and
the row-end count strings added at the time did not eat into the right margin) → after going back to 1.0 on the
evening of 2026-08-18 it is **1.35 mm** again: the bars fill the axes frame, so **the rightmost ink is now the
bars themselves**. ★ The 3.13 mm recorded in the old README is void.
The four panel letters are placed in whole-figure coordinates (not the axes-relative coordinates of
`panel_letter`), otherwise the left edges of the letters in the two rows would be nearly 1 cm apart.

★ Before using part one of `check_panelB.py` or the main figure's `check_pixel_regression.py`, save the current
output as a baseline with `cp -a`, and the baseline must have been rendered by **the same python environment**
(font rasterisation alone differs by thousands of pixels between environments).
★ Keep the baseline **outside this directory** (the user has ruled that no backups are kept inside it, see
pitfall 15), and do not forget where you put it.

---

## 6. Directory

```
6_plot_LINE/
├── README.md              this file (no backups kept in the directory, baseline snapshots live locally on the main line)
├── 0_data/
│   ├── make_data.py           read-only column extraction from 5_check_LINE, recomputes no criterion
│   ├── make_scatter2d.py      writes q6 + q7 (six buckets), likewise extraction only, no recomputation
│   ├── make_gold_lengths.py   writes q8: per-entry gold-standard LINE lengths for five species, extraction only
│   ├── check_scatter2d.py     data-side verification: q6/q7 vs coverage.tsv
│   ├── q1_line_lengths.tsv    zebrafish, per entry (1543 rows)       raw material of the old (A), off the figure now, do not delete
│   ├── q2_buckets.tsv         zebrafish strict/gold bucket pair (10 rows)   off the figure now, kept for comparison
│   ├── q3_gold_restore.tsv    zebrafish gold-side recovery (5 rows)  -> (C)
│   ├── q4_xspecies.tsv        five species x five sources (25 rows)  -> (D), and the gold median line of (A)
│   ├── q5_gold_stats.tsv      five-number summary of zebrafish gold-standard LINE lengths   raw material of the old (A), off the figure now, do not delete
│   ├── q6_scatter2d.tsv       per entry (1488 rows, five species x three sources)   -> the boxplots of (A) (qlen column only)
│   ├── q7_buckets6.tsv        ★ six-bucket count long table (five species)   -> (B)
│   └── q8_gold_lengths.tsv    gold-standard LINE, per entry (2006 rows, with the family/is_rep columns)
│                               -> the gold-standard box of (A) takes only the 571 rows with is_rep=YES
└── 1_figure/
    ├── plot_style.py -> ../../3_plot/1_figure/plot_style.py   (symlink, do not edit)
    ├── check_fig.py  -> ../../3_plot/1_figure/check_fig.py    (symlink)
    ├── style_line.py          constants specific to LINE (additions only, no main-figure colour value overridden)
    ├── plot_figure.py         the four panels + build() + assembly
    ├── check_panelA.py        verification of the (A) rework (bypasses q6/q4, reconciles directly against 5_check_LINE)
    ├── check_panelB.py        verification of the (B) rework (part one hard-codes coordinates, see pitfall 13)
    ├── measure_rowgap.py      measures the clear gap between the two rows
    └── Fig_LINE_truncation.{png,pdf}   (no *.bak kept in the directory, cleaned on 2026-08-18)
```

★ The two alternative renderings of panel (B) (`plot_panel_B_alt.py` / `plot_panel_B_alt_scatter.py` and
`panel_B_alt_*.{pdf,png}`) were moved into `Full_RLB/_archive_not_in_manuscript_20260818/` on 2026-08-18 —
**moved, not deleted**, with `restore.sh` and a manifest; go there for the old renderings.

## 7. To do

- [x] ~~figure caption~~ now a document: the figure-caption document (Chinese; kept with the manuscript, not distributed here) (the four companion panels are in the second section)
- [ ] English version of the caption
- [ ] figure number not settled; the running text uses a placeholder throughout
- [ ] whether to add the LINE-cell highlight to main-figure (C) (see the end of §0) — **undecided, needs the user's call**
- [ ] HiTE module attribution (`5_check_LINE/6_summary/hite_by_module.tsv` has been produced) is not on the figure;
      the finding of the SINE round was "all the mislabelling comes from the TIR module", and if the LINE round
      can likewise be pinned to a module, a small extra panel could be considered.
      ★ But that table **cannot be used as it stands**: the regex in `hite_module()` does not fire on
      coordinate-style names (`HiTE_Recovered_Chr8:...`) or on names of the `..._93-LTR#LINE/Unknown` kind, so
      the whole leftover string is taken for a module name, and 60 of the 74 rows are pseudo-modules.
      The fix and its verification results are recorded on the `5_check_LINE` side; fix the regex before starting
      (the SINE version is an identical independent copy and must be changed in step)
- [x] ~~whether to keep that HiTE `23` inside its segment or leave things as they were (pitfall 10)~~ after
      `SB_XMAX` went back to 1.0 on the evening of 2026-08-18 the data area widened by 33% and the `23` returned
      to the segment by itself; this item is void (see §8.4)
- [ ] what to do about the assertions in part one of `check_panelB.py` (pitfall 13)
- [ ] `check_panelA.py` currently only reconciles and does no pixel-by-pixel regression (the pixel regressions of
      both reworks were run by hand: for the 2026-08-20 version all differences fall inside the (A) bounding box
      x 159–954 / y 64–682, with 0 difference in the (B) column and in the bottom row).
      Whether to give it a part one as in `check_panelB.py` is undecided
- [ ] the first x-axis slot of (A) currently reads `gold`. If the running text/SI standardise on the word
      "Public", the figure has to follow (as it stands: the running text and the (C) axis title use
      "Gold-standard", while the SI tables use "Public, curated reference library", so the two wordings coexist).
      **Undecided, needs the user's call**
- [x] ~~backup cleanup: this round left a batch of `*.bak_20260818` next to the originals~~ all removed on the
      evening of 2026-08-18 once verification passed; no backups are kept in the directory (pitfall 15)

---

## 8. Revision history

### 8.1 2026-08-15 (the fixes made after the independent review)

★ **This section describes the strict/gold side-by-side version of (B)** (two bars per tool, six stacked bars in
all), a version superseded by the six-bucket stacked bars on 2026-08-18 (see §8.2); the wording below is kept
exactly as it was written for the figure at the time.
★ The `4,106` of item 3 has since become **`4106.5`** with `fmt_med()` (see item 4 of §8.3); the inline
annotations `gold 4196` / `IQR 2449-5484` on the green line are still there.

Once the figure was produced, two independent checks were dispatched (a review of the figure itself + a
number-by-number reconciliation). **The reconciliation raised no blocker** — the reviewer verified by
back-solving pixels: the pixel position of the green band in (A) back-solves to 2,416–5,617 bp and the green
line to 4,174 bp, matching q5's 2,449 / 4,196 / 5,484 to within ±1 px; every segment of the six stacked bars in
(B) matches the `q2` counts segment by segment (largest deviation 0.003, all of it from anti-aliasing), and the
hard invariant holds strictly both in the data and in the rendering; every bar height and number of (C) and (D)
checks out cell by cell.

The review of the figure raised 2 blockers + 4 should-fixes, all of them dealt with:

| # | Problem | Fix |
|---|---|---|
| 1 (blocker) | a true 0% (*D. rerio* Dfam) and "not evaluable" (Arabidopsis) in (D) were both blank — one encoding, two meanings | added the **zero-value stub**; greyed out the tick label of the Arabidopsis group |
| 2 (blocker) | an isolated `282` sat only 0.4 mm from the HiTE yellow bar, which already carried `332` on top, so it read as two labels on one bar | solved along with the zero-value stub (the number now has something to attach to) |
| 3 | the gold-standard median line in (A) fell on the same pixel row as the median line of the HiTE group (4,196 vs 4,106, 2% apart), the green line was covered along its whole length by the solid black one, and the only number printed on the figure was 4,106 | the reference line became **dashed**, with inline `gold 4196` / `IQR 2449-5484` annotations at its right end |
| 4 | the `truncated` colour `#7EB7C9` measured as almost identical to the RM2 teal `#76B7B2`, while (B) and (D) sit side by side | switched to the soft purple `#B279A2` (see pitfall 6) |
| 5 | the hard invariant of (B) was left for the reader to measure | added a vertical dotted line between the two bars marking the shared x |
| 6 | "full-length" denotes two different quantities in (B) and (C) | the (C) axis title became `recovered end-to-end`, with the difference spelled out in pitfall 7 and in the caption |

One further nit fixed: the panel letters were moved to whole-figure coordinates (the two rows used to be nearly
1 cm apart).
**Two suggestions were not adopted**: no `n =` prefix on top of the (D) bars (kept consistent with the existing
style of main-figure (G), with the caption explaining instead); and no separate colour system for the triage
buckets (that would disconnect them from main-figure (E); the "separate panels + own legend" workaround is used
instead, see pitfall 6).

### 8.2 2026-08-17 → 18: panel (B) was reworked twice

| Date | What (B) looked like | Why it changed | Where the code is |
|---|---|---|---|
| first version – 08-17 | **strict vs gold, two bars side by side**, with a vertical dotted line between them marking "strict's green segment = gold's green segment + purple segment" | to draw out the causal chain "carrying the SINE criteria over verbatim counts truncated entries as full-length" | cleaned up together with `1_figure.bak_20260817/`, **no longer on disk** (pitfall 15) |
| night of 08-17 – 08-18 | **2-D scatter** (x = how much of the sequence is LINE, y = how much of a real LINE it covers at most, with two 0.50 cutoffs dividing four quadrants) | a version tried in parallel with main-figure (E) | `plot_panel_B_alt_scatter.py` (+ `panel_B_alt_scatter.{png,pdf}`) ★ moved into `Full_RLB/_archive_not_in_manuscript_20260818/` on 2026-08-18 (moved, not deleted); the constants are still in the "2-D scatter only" block of `style_line.py` |
| **08-18, final** | **six-bucket stacked bars**, one per de novo tool, stretched to 100% | the user's call: stacking is clearer | `panel_B` of `plot_figure.py`; the equivalent standalone script `plot_panel_B_alt.py` was archived with it |

The rework had two knock-on consequences, both recorded in the pitfalls: the vertical dotted line went away with
the side-by-side version (§2.3), and the new problem of "four segments invisible at print size" (pitfall 9).
★ The latter became more pressing on the evening of 2026-08-18: once the row-end counts were deleted, those four
segments no longer have any count carrier on the figure (pitfall 9 has been rewritten for the new state; the
per-cell counts live only in `Full_RLB/table_six_bucket_counts_20260818.{md,tsv}`).

### 8.3 During the day of 2026-08-18: four changes, each matching the main figure

1. **Palette**: `E_truncated` went from the pale blue `#7EB7C9` to the soft purple `#B279A2`. ★ Change only that
   one place in the shared `plot_style.py`, which this figure inherits through the symlink — **do not write a
   second colour value into `style_line.py`**, which would give the same segment two colours across the two
   figures. The rationale and the verification numbers are in pitfall 6.
2. **A second row-end line added to (B)**: the upper line is `n = NN` (offset −0.17), the lower one the complete
   set of six counts for that row (offset +0.19, 5.6 pt, `#8A8A8A`, middot-separated); offset, type size, colour
   and order all follow main-figure (E).
   The new constants `SB_CELL_FS` / `SB_ROW_DY_N` / `SB_ROW_DY_CELL` / `SB_ROW_X` live in `style_line.py`.
   The three zebrafish rows were measured to print `274·23·1·2·32·0` / `46·181·7·14·9·8` / `45·200·1·16·1·8`
   (extracted from the PDF with `pdftotext -layout` in this round, identical value by value to `q7`).
   ★ **Superseded by the rework on the evening of 2026-08-18**: both row-end lines were deleted wholesale, and
   the four constants above plus `SB_N_FS` were removed with them (five in total); the per-cell counts are now
   carried by `Full_RLB/table_six_bucket_counts_20260818.{md,tsv}` (see §8.4).
3. **Layout**: to fit the longest string, `SB_XMAX` 1.19 → 1.33 (the cost is in pitfall 10). The gap between the
   two rows was untouched (`measure_rowgap.py` gives 39 px = 3.30 mm before and after).
   ★ **Superseded by the rework on the evening of 2026-08-18**: the white space was given up and `SB_XMAX` went
   from 1.33 back to **1.0** (see §8.4); the third measurement of the gap between the rows is still
   39 px = 3.30 mm.
4. **Median**: the group median of (A) now uses the shared `fmt_med()`, `4106` → **`4106.5`** (pitfall 14).
   The `gold 4196` and `IQR 2449-5484` on the green line were untouched (those values were integers to begin with).

**Legend counts** (the same segment summed over the three rows; extracted from the PDF and reconciled with `q7`
in both directions in this round):
`full-length 365` / `truncated 404` / `fragment only 9` / `fragment in TE 32` /
`no LINE 42` / `no match 16`.
★ **Superseded by the rework on the evening of 2026-08-18**: the legend keys no longer carry counts, only the
segment name (see §8.4); these panel-wide totals can still be taken from
`table_six_bucket_counts_20260818.{md,tsv}`.

**Regression**: all 18 items of part two of `check_panelB.py` OK; the pixel comparison gives 0 difference for
panels (C) and (D), only those 851 px in (A) from the median, and (B) is the three things (recolouring, second
line, `SB_XMAX`) stacked together.

### 8.4 Evening of 2026-08-18: only in-segment counts left on the panel, bars filling the axes frame

The user's call: **the numbers on main-figure (E) and companion-figure (B) are of unclear meaning — delete them,
keep only the numbers inside the stacked bars**. Both panels were changed **in step and identically**; for the
main figure see `3_plot/README.md`.

1. **Three pieces of text deleted** (only in-segment counts remain on the panel):
   - the panel-wide total after each legend key (`full-length  365` → `full-length`);
   - the `n = NN` on the upper row-end line;
   - the per-segment count string on the lower row-end line (middot-separated, e.g. `274·23·1·2·32·0`).
2. **Layout**: the strip of white space on the right existed only for those two lines of text, so with the text
   gone it was reclaimed — `SB_XMAX` in `style_line.py` **1.33 → 1.0** (`E_XMAX` in the main figure's
   `plot_panels.py` **1.29 → 1.0**). The bars therefore fill the axes frame. **The outer dimensions of the
   figures did not change**: companion figure 170.0 × 121.9 mm, main figure 170.0 × 201.4 mm.
3. **Constants and imports deleted**: `style_line.py` drops `SB_N_FS` / `SB_CELL_FS` / `SB_ROW_DY_N` /
   `SB_ROW_DY_CELL` / `SB_ROW_X`; the imports of `plot_figure.py` drop `CELL_SEP` and the five above.
   ★ `CELL_SEP = "·"` **itself remains in `plot_style.py`** (a shared constant, not deleted); it is simply no
   longer used by these two panels.
4. **The verification scripts were inverted in step**: part two of `check_panelB.py` used to assert "the two
   row-end lines must exist and must equal q7", and now reads
   `ok(not got_stray, "no row-end n / per-bucket count string on the panel")`; the legend assertion changed from
   comparing `"%s  %d" % (label, allb[k])` to comparing `label` alone (no count after the key).

**A positive side effect: the data area is 33% wider, so more numbers fit inside the segments.** The data area of
companion panel (B) goes 129.5 → **172.25 pt = 60.77 mm**, and **8** counts are printed inside segments:

| Source | counts printed inside segments |
|---|---|
| HiTE | `full-length` 274, `truncated` **23** (newly fits this round), `no LINE` 32 |
| EDTA | `full-length` 46, `truncated` 181 |
| RM2 | `full-length` 45, `truncated` 200, `fragment in TE` **16** (newly fits this round) |

Main-figure (E) benefits as well: the bar area goes 129.08 → **166.51 pt**, and the number of segments in the RM2
row too narrow to print into drops from 5 to **3** (`truncated` / `no SINE` / `no match`, 1 entry and 3.47 pt
each), while `true SINE` 2 newly fits inside its segment; the HiTE row prints `true SINE` 24 / `truncated` 2 /
`no SINE` 4 inside segments, with the 1 entry of `no match` not fitting; the EDTA row fits all six.

★ **The whole cost lands on pitfall 9**: the segments that still do not fit (above all the four invisible at
print size) now have **no count carrier at all on the figure**; the per-cell counts live only in
`Full_RLB/table_six_bucket_counts_20260818.{md,tsv}`, and running text / SI must cite that table.

**Regression** (all run in this round):

| Script | Result |
|---|---|
| `check_panelB.py <old.png> <new.png> <0_data>` | regions (A) and (C)(D) differ by **0 pixels**, region (B) by 100729 px (3.49% of the whole figure); all 20 items of part two pass; exit code 0 |
| `check_fig.py` (companion figure) | all four edges PASS; ink margins top 2.71 / bottom 4.15 / left 2.88 / **right 1.35** mm; exit code 0 |
| `measure_rowgap.py` | 39 px = **3.30 mm**, the same value as before the change, not compressed |
| `check_bucket_colors.py` | exit code 1 (three legacy parent pairs: green vs Dfam 3.57, yellow vs HiTE 4.45, red vs EDTA 9.95) — **a pre-existing state**; not one byte of `plot_style.py` was touched in this round |
| main-figure side `check_panelE_data.py` / `check_panelE_stacked.py` / `check_panelG_render.py` | 5 items and 4 items respectively, all passing; all 12 cells of panel (G) checked (all 7 bars within ±0.6%, the other 5 cells confirmed blank), all exit code 0 |

★ The plotting script on the main-figure side produces three outputs in one go, so re-running it regenerated
`Fig_zebrafish_brief` / `Fig_zebrafish_SINE`; per the standing decision they were moved back into
`Full_RLB/_archive_not_in_manuscript_20260818/` (that directory was created on 2026-08-18 to hold material not
going into the manuscript).

### 8.5 2026-08-19: panel (A) went from per-entry zebrafish scatter to five-species length boxplots

**Trigger**: while reading the draft the user noticed that the last sentence of the text section "standardised
within-library comparison exposes boundary errors running in opposite directions" — "the direction of the
deviation on the LINE side is consistent across the five species" — had no carrier on the figure: of the four
panels only (D) was cross-species, and (D) plots the truncation rate, not length. The user's call: **turn panel
(A) straight into a five-species length boxplot** (rather than adding a fifth panel), keeping the panels at four,
A–D, and the layout size unchanged, so that none of the four (Figure S5A)–(S5D) references in the running text
needs renumbering.

**What it plots**: five species x three de novo sources (HiTE / EDTA / RM2) = 15 boxes, plus a reference line at
the median gold-standard LINE of each species (dashed green, spanning the group).
The boxplot convention is copied from `plot_panels.py:panel_C` of the main figure:
`patch_artist=True, showfliers=False, whis=(5, 95)`, `medianprops` dark grey `#222222`, box edge `#555555`,
whiskers and caps `#777777`, log y-axis.

**The data source changed, but no data file was added**: both things the new panel needs already existed — the
per-entry `qlen` in `q6_scatter2d.tsv` (five species x three sources, 1488 rows), and the median gold-standard
LINE length per species in the `gold_line_med_len` column of `q4_xspecies.tsv`.
**Not one byte of `make_data.py` / `make_scatter2d.py` was changed, and not one of the seven TSVs under
`0_data/` was regenerated.**
`q1` / `q5`, used by the old panel, thereby left the figure, but both are kept (reasons in §2).

**Code changes (three files)**:

| File | What changed |
|---|---|
| `style_line.py` | a new block of constants at the end: `XA_STEP` 0.26 / `XA_WIDTH` 0.23 / `XA_YLIM` (60, 4e4) / `XA_SPINE_TOP` 2e4 / `XA_GOLD_LW` 0.9 / `XA_N_FS` 4.6 / `XA_SRC_FS` 5.8 / `XA_GOLD_NA_TXT` / `XA_GOLD_KEY`. **No existing colour value or constant was overridden.** |
| `plot_figure.py` | the (A) line of the module header comment, the `style_line` import list, and the body of `panel_A`. **The other three panels and `build()` were untouched, character for character.** |
| `check_panelA.py` | new. See below. |

**The layout geometry is deliberately isomorphic to panel (D)**: species names above each group (reusing
`XS_LATIN`, with fruit fly still broken over two lines), sources labelled per box at 45°, group spacing 1.0.
Read one above the other, the species line up one to one.
Three things were iterated away during layout (recorded so that they are not stepped on again): the symbol key
for the gold median line was first placed inside the axes at the upper left, `y=0.905`, where it overlapped the
`no gold ref` of Arabidopsis; moving `no gold ref` to `y=0.79` then put it right up against the symbol key, where
it read as a second legend line — it finally landed at `y=0.20` (the lowest whisker of that group is at 372 bp,
so below that height the whole group is empty). `XA_N_FS` came down from 5.0 to 4.6, because the three
three-digit numbers 332/265/271 of the zebrafish group would otherwise run together at a 170 mm text block width
(3.1 mm between boxes within a group).

**Verification** (all run in this round, all exit code 0):

| Item | Result |
|---|---|
| `check_panelA.py ../0_data` | **all passed**. The body (IQR)/median/whiskers/n of all 15 boxes reconcile one by one against `5_check_LINE/*/2_classify/coverage.tsv`, the 4 reference lines against `*/3_gold_side/gold_side.tsv`, and Arabidopsis is confirmed to draw no line and to be marked `no gold ref`; 0 differences |
| pixel-by-pixel regression (run by hand) | 131,794 px differ, bounding box x 228–954 / y 64–682, **all inside panel (A)**; the (B) column (x>=1249) and the bottom row (y>=774) differ by **0** |
| `pdffonts` | LiberationSans / -Bold / -Italic, all three subset-embedded, no DejaVu |
| PDF page | 481.896 x 345.6 pts = **170.0 x 121.9 mm**, the same as before the rework |

★ **The whisker convention**: with `whis=(5, 95)` matplotlib first computes the 5th and 95th percentiles and then
draws the whiskers to **the most extreme actual observation lying inside that interval**
(`max(x[x <= hival])` / `min(x[x >= loval])`), so a whisker end is almost always a real sequence length rather
than an interpolated decimal. `check_panelA.py` reproduces that convention — the first version compared against
P5/P95 directly and all 15 boxes failed, which was **a wrong convention on the verification side, not a wrong
figure**; do not go and "fix" the plotting code to match.

**Downstream updates**: the companion-figure (A) paragraph in section 2 of the figure-caption document (Chinese; kept with the manuscript, not distributed here), the
Figure S5 caption of the manuscript SI, and the local copy of Figure S5 in the manuscript folder (the old file
backed up as `.bak_20260819`).
The pre-rework code and figure baseline are in the pre-rework baseline archive on the author's server (moved, not deleted),
with a second copy kept locally alongside the manuscript
(this directory keeps no backups, per the standing rule, see pitfall 15).

### 8.6 2026-08-20: the gold standard of (A) went from a dashed median line to a box placed alongside

**Trigger**: after seeing the version of §8.5 the user ruled — "let the gold-standard library be a box too
(aligned with Figure 3); then no line is needed, and it is clearer". Main-figure (C) already places five sources
side by side as boxes, and the reference frame is not expressed through a different line style; a single dashed
median gives one point only, shows nothing of the gold standard's own spread, and needs a symbol key of its own.

**What it became**: four boxes per species — **that species' gold-standard library** + HiTE + EDTA + RM2.
The dashed line, its symbol key and `no gold ref` were all withdrawn together. The layout geometry is therefore
**fully isomorphic** to panel (D) (four items per group, `XA_STEP`/`XA_WIDTH` the same as (D), species name above
the group, sources at 45°), so the two panels line up bar by bar — but the first item within a group is not the
same thing (the gold-standard library here, Dfam in (D)), see pitfall 17.

**The new data file `q8_gold_lengths.tsv`** (`0_data/make_gold_lengths.py`): once the gold standard turned from a
median into a box it needed a five-number summary, and `gold_line_med_len` of `q4` was no longer enough.
The script only reads the `3_gold_side/gold_side.tsv` of the five species, extracts `gold_len` and concatenates
them, 2006 rows (1447 / 90 / 393 / 32 / 44), recomputing no criterion; it checks row by row that
`gold_class == LINE` and that the entry counts match expectation, aborting on any mismatch.
**The other seven TSVs and the two older data-prep scripts were not touched, not one byte.**

**Verification of the gold-standard libraries** (requested by the user, actually carried out this round):

| Species | gold-standard library file (**the only file** under `Model_Organism/*/TE_lib/Public/`) | entries in the library | LINE entries |
|---|---|---|---|
| *A. thaliana* | `TAIR10_TE_renamed.normalized.fa` | 31,189 | 1,447 |
| *O. sativa* | `rice7.0.0.liban.normalized.fa` | 2,627 | 90 |
| *D. rerio* | `Repbase_zebra_fixed.normalized.fa` | 2,641 | 393 |
| *Z. mays* | `Corn_TE02052020.normalized.fa` | 1,477 | 32 |
| *Drosophila melanogaster* | `MCTE_renamed.normalized.fa` | 165 | 44 |

All five directories were `ls`-ed one by one; each holds exactly one file, character for character identical to
the `gold` column of `5_check_LINE/0_bin/species.tsv` (so picking the wrong library is impossible). The five
fastas were also **independently recounted** by the rule "the text after `#` and before `/` == `LINE`", and the
entry counts and length multisets are **identical value by value** to `q8` (True for all five species).

**Code changes**: the (A) block of `style_line.py` was rewritten wholesale (new `XA_ORDER` / `XA_GOLD_COLOR` /
`XA_GOLD_EDGE` / `XA_COPY_*` / `XA_YTICKS`; `XA_STEP` 0.26→**0.215** and `XA_WIDTH` 0.23→**0.19** to align with
panel (D); `XA_N_FS` 4.6→**4.4**); `plot_figure.py` changed `panel_A`, added `q8` to the key list of `load()`,
and changed the import list. **The other three panels and `build()` are still untouched, character for character.**

**Three layout decisions** (all settled by measurement; read before changing them):

1. **Lower bound of the y-axis 60 → 20.** The shortest Arabidopsis gold-standard LINE is 10 bp and its P5 is
   only 42 bp, so a lower bound of 60 would cut that box's whisker off entirely (clipping a whisker misrepresents
   a boxplot). Nor is the bound set to 10 — that would leave everything between 10 and 40 empty apart from this
   one whisker, wasting a quarter of the drawing height. 20 is the intersection of "whiskers drawn in full + not
   too much emptiness below + still room for n under the boxes".
   The cost: the vertical range stretches from 2.82 orders of magnitude to 3.30, flattening every box by about 15%.
2. **n switched from horizontal to vertical.** In the four-box layout the boxes are only 2.6 mm apart, while the
   Arabidopsis gold standard has a four-digit n = 1447; set horizontally (4.6 pt) it needs 3.6 mm and would
   inevitably press onto its neighbour, whereas vertically it takes 1.6 mm. The type size came down further to
   4.4 so that the four vertical digits do not touch the lower whisker of that box (whisker bottom 43 bp is at
   axis fraction 0.101, n occupies 0.012–0.087).
3. **The vertical `copy-level` label starts at 0.730.** Below 0.698 it would sit on the whisker of the
   Arabidopsis gold-standard box; any higher and it would run into the species name (whose bottom edge is at 0.945).

**Verification** (all run in this round, all exit code 0):

| Item | Result |
|---|---|
| `check_panelA.py ../0_data` | **all passed**: the body (IQR)/median/whiskers/n of all 20 boxes reconcile one by one against `coverage.tsv` and `gold_side.tsv`; 20 fill-colour items, 5 hatch and `copy-level` label items and 4 layout invariants (including "the y-axis lower bound of 20 lies below the lowest whisker end of all 20 boxes, 43 bp") all agree; 0 differences |
| pixel-by-pixel regression (run by hand, baseline = the original version before the 08-19 rework) | 128,454 px differ, bounding box x 159–954 / y 64–682, **all inside panel (A)**; the (B) column (x>=1249) and the bottom row (y>=774) differ by **0** |
| `pdffonts` / PyMuPDF | LiberationSans / -Bold / -Italic, all three subset-embedded; page **170.0 x 121.9 mm**; the panel letters are still bare `A B C D` |

**Downstream updates**: the companion-figure (A) paragraph of the figure-caption document (Chinese; kept with the manuscript, not distributed here), the Figure S5 caption
and embedded figure of the manuscript SI, and the local copy of Figure S5 in the manuscript folder
(md5 `00cf603e761975e7661b968a9d2102cc`).
The `(Figure S5A)` reference in the last sentence of paragraph 27 of the running text was added in the §8.5
round, so **the running text needs no further change this round**.

### 8.7 Evening of 2026-08-20: the Arabidopsis gold standard reduced family-wise; the gold-standard box recoloured Repbase blue

Two changes, both the user's call after seeing the version of §8.6.

#### 1. Palette: neutral grey → Repbase blue `#4C78A8`

The user's words were "use that blue of Repbase in Figure 4". ★ One point of fact needs clearing up:
**Figure 4 contains neither Repbase nor Public** (it draws only the four tested libraries HiTE / EDTA / RM2 /
RLB; a full-text search for `Repbase` / `Public` returns 0 hits in it). That blue in fact comes from
**main-figure (C)** and **panel (C) of this figure**, i.e. the Repbase bars,
`SRC_COLOR["Repbase"] = "#4C78A8"` in `plot_style.py`, and that is the colour adopted in this round.
The benefit is that the gold-standard box of (A) echoes the blue Repbase bar of (C); the cost and the resulting
obligation on the caption are in §2.2.

#### 2. The Arabidopsis gold standard reduced family-wise (trigger: the user's suspicion that "there seems to be something wrong with the Arabidopsis gold-standard library")

**Finding: the suspicion is correct, and the difference in convention between the five libraries is clean-cut.**
Measured this round:

| LINE only | Arabidopsis | rice | zebrafish | maize | fruit fly |
|---|---|---|---|---|---|
| entries / families | 1447 / **12** | 90 / 90 | 393 / 393 | 32 / 32 | 44 / 44 |
| mean entries per family | **120.583** | 1.000 | 1.000 | 1.000 | 1.000 |
| sequence headers carrying `loc=` / `strand=` | **all 31189 entries** | 0 | 0 | 0 | 0 |
| shortest LINE entry | **10 bp** | 326 | 414 | 1964 | 759 |
| LINE entries < 100 bp | **258** | 0 | 0 | 0 | 0 |

The sequence headers side by side:

```
A. thaliana : AT1TE42110_ATLINE1A#LINE/L1 strand=- loc=12918637-12918772 len=136 bp
O. sativa   : Os0044#LINE/Unknown
D. rerio    : Repbase_Crack-3_DR#LINE/Unknown
Z. mays     : RIL_afeda_AC208414_0#LINE/L1
D. melanog. : con2_BS4#LINE/I-Jockey
```

That is, TAIR10 is **a sequence per TE copy on the genome** (each carrying chromosomal coordinates and strand;
all 31189 entries of the library come from just 320 families, an average of 97.5 per family), whereas the other
four libraries are **family consensus sequences**.
The most extreme case, family `ATLINE1_5`, has 91 entries ranging from 21 bp to 6843 bp — one near-full-length
element plus 90 degraded fragments.

**Resolution: reduce family-wise, each family being represented by its longest copy in the genome (n = 12).**
The choice of "longest" rests on measurement (the medians of the 12 representative values under the three choices
are 5466 / 2274 / 353 bp, and only the longest is on the same order as the 1991–6588 bp of the other four
species) and also fits the biology (LINE copies are mostly 5′-truncated).
The 12 representative values: 345 (TA12), 896 (ATLINE1_3A), 1226 (TSCL), 4031 (ATLINE1A), 5318 (ATLINE2),
5408 (ATLINEIII), 5524 (ATLINE1_6), 5814 (ATLINE1_2), 5859 (ATLINE1_1), 6119 (TA11),
6712 (ATLINE1_4), 6843 (ATLINE1_5). The first three are families that genuinely have no near-full-length copy in
the genome, i.e. **lower-bound estimates**, which the caption and Methods must state.

**Where it is implemented**: the reduction sits in the **data layer**, `0_data/make_gold_lengths.py` —
`q8_gold_lengths.tsv` gains a `family` and an `is_rep` column and **all 2006 rows are written out as they are,
none deleted** (the 1435 non-representative Arabidopsis rows are marked `is_rep=NO` for traceability), while the
plotting side takes only the 571 rows with `is_rep == YES`. The script has three built-in guards: `gold_class`
must be LINE throughout, the entry counts must equal expectation, and the Arabidopsis family count must be
exactly 12; any mismatch aborts.
`check_panelA.py` **reimplements the reduction independently on the verification side** (grouping by its own
`AT<n>TE<n>_<family>` regex and taking the longest), without reading the `is_rep` column — copying that column
would amount to checking a thing against itself.

**Knock-on**: the y-axis lower bound goes from 20 **back to 60** (the lower whisker of the Arabidopsis
gold-standard box rises from 43 bp to 896 bp, so the axis no longer has to be lowered for it), and the other 19
boxes regain their original visual amplitude; the vertical label below the box changes from `copy-level` to
`longest copy` and moves from above the box (0.730) into the empty space below it (0.120).

**Verification** (all run in this round, all exit code 0):

| Item | Result |
|---|---|
| `check_panelA.py ../0_data` | **all passed**. Arabidopsis gold-standard box: body 3329.8–5924.0, median 5466.0, whiskers 896/6712, n = 12, identical value by value to the reduction independently reimplemented on the verification side; the other 19 boxes and every fill/hatch/label encoding agree; "the y-axis lower bound of 60 lies below the lowest whisker end of all 20 boxes, 234 bp" |
| pixel-by-pixel regression (baseline = the original scatter version) | 131,695 px differ, bounding box x 227–954 / y 64–682, all inside panel (A); the (B) column and the bottom row differ by **0** |
| verification of the gold-standard libraries | each of the five `Model_Organism/*/TE_lib/Public/` directories holds exactly one file, character for character identical to the `gold` column of `species.tsv`; the LINE entry counts and length multisets independently recomputed from the five fastas are **identical value by value** to `q8` |

Output md5: `Fig_LINE_truncation.pdf` = `a52df8c9e3174eeebdd7f7860549a586`.

#### 3. Methods updated (2026-08-20, the user's call to "put it into the Methods")

**A new paragraph** was added to the Chinese running text in the section
`Methods` > "Bidirectional alignment triage of SINE and LINE entries" (inserted after the original triage-criteria paragraph and before the
"Benchmarking" subheading; the draft goes from 123 to 124 paragraphs, the other 123 untouched word for word).
The paragraph states four things:

1. **The five gold-standard libraries follow different conventions**: rice/zebrafish/maize/fruit fly are family
   consensus sequences (entries per LINE family = 1.000 in each), whereas Arabidopsis TAIR10 is copy-level
   annotation (all 31,189 entries carry genomic coordinates and strand; the 1,447 LINE entries come from only 12
   families, averaging 120.6 entries per family, median 302 bp, shortest 10 bp, 258 entries shorter than 100 bp,
   median within-family longest/shortest ratio 247.3).
   ★ **247.3 is the LINE-only figure**; do not mix it with the whole-library figure of 154.44 (the row in the
   §2.2 table of this README is whole-library).
2. **The reduction rule**: each LINE family is represented by its longest copy in the genome (n = 12).
3. **Why the longest**: the medians of the 12 representative values under the three choices are
   5,466 / 2,274 / 353 bp, and only the longest is on the same order as the range of median gold-standard LINE
   lengths of the other four species (1,991–6,587.5 bp); biologically, LINE copies are mostly truncated at the 5′ end.
4. **Limitations and scope**: the representative values are lower-bound estimates (the three families TA12 345 /
   ATLINE1_3A 896 / TSCL 1,226 bp come out low, the other nine lying between 4,031 and 6,843 bp);
   **the reduction is used only for the length profile of Figure S5A**, while the bidirectional comparison, the
   six-bucket assignment and end-to-end recovery all take every entry of the gold standard.

★ The clause "the reduction is used only for the length profile" of item 4 is a guard that must be kept — the
blastn library upstream in `5_check_LINE` is always the full 31,189-entry TAIR10, `q8` likewise writes out all
2,006 rows with nothing deleted, and only panel (A) takes `is_rep == YES`.
If anyone later extends the reduction to the criteria side, this sentence and the comments in
`make_gold_lengths.py` must be updated in step.
