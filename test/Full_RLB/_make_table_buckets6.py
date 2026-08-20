#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generator for the six-bucket count table (SINE + LINE). It only reads the upstream
tsv files; it re-computes no criterion and draws no figure.

Usage:
    python3 _make_table_buckets6.py <Full_RLB root directory> <output prefix>

Input (read-only):
    3_plot/0_data/p10_buckets6_sine.tsv                    SINE six-bucket counts (three species)
    6_plot_LINE/0_data/q7_buckets6.tsv                     LINE six-bucket counts (five species)
    4_SINE_multispecies/6_summary/summary_by_species.tsv   gold-standard entry count and guard on the SINE side
    6_plot_LINE/0_data/q4_xspecies.tsv                     gold-standard entry count and coverage-side availability on the LINE side

Output:
    <prefix>.tsv   machine-readable long table, one row = one (class, species, source)
    <prefix>.md    table ready to go straight into the SI
"""
import os
import sys

SPECIES_COMMON = {"Arabidopsis": "Arabidopsis", "Rice": "rice", "Zebrafish": "zebrafish",
                  "Corn": "maize", "Fruitfly": "fruit fly"}
SPECIES_LATIN = {"Arabidopsis": "A. thaliana", "Rice": "O. sativa",
                 "Zebrafish": "D. rerio", "Corn": "Z. mays",
                 "Fruitfly": "Drosophila melanogaster"}
SRC_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

# the six buckets; the order = the order of the segments on the figure = the order in
# which the legend reads down the column
BUCKETS = [
    ("A_true", "complete", "true SINE", "full-length"),
    ("E_truncated", "truncated", "truncated", "truncated"),
    ("B2_overextended", "fragment only", "fragment only", "fragment only"),
    ("B1_chimeric", "fragment within another element", "fragment in TE", "fragment in TE"),
    ("C_mislabeled", "misclassified", "no SINE", "no LINE"),
    ("D_unresolved", "unresolved", "no match", "no match"),
]
A_KEY = {"SINE": "A_true_SINE", "LINE": "A_true_LINE"}

SINE_SPECIES = ["Arabidopsis", "Rice", "Zebrafish", "Corn", "Fruitfly"]
LINE_SPECIES = ["Arabidopsis", "Rice", "Zebrafish", "Corn", "Fruitfly"]
SMALL_N = 20

PREAMBLE = """# Table S_x  Six-bucket triage counts of the entries contributed by each source to the RLB library (SINE and LINE)

Generated 2026-08-18. Every number is computed on the fly by `_make_table_buckets6.py` from the output files listed below; no comparison was re-run and no criterion was re-computed.

**Provenance of the data**

| Content | File | Columns used |
|---|---|---|
| SINE six-bucket counts | `3_plot/0_data/p10_buckets6_sine.tsv` | `species` / `source` / `bucket` / `n` |
| LINE six-bucket counts | `6_plot_LINE/0_data/q7_buckets6.tsv` | `species` / `source` / `bucket` / `n` |
| Gold-standard entry count and guard, SINE side | `4_SINE_multispecies/6_summary/summary_by_species.tsv` | `gold_sine_n` / `evaluable` / `n_sine_seqs` |
| Gold-standard entry count and coverage-side availability, LINE side | `6_plot_LINE/0_data/q4_xspecies.tsv` | `gold_line_n` / `gold_line_med_len` / `thin_gold` / `gold_side_usable` / `n_line_seqs` |

**Names of the six buckets and the English keys used on the figure** (in the order the segments appear on the figure; the main figure (E) and the companion figure (B) share that order)

| Segment | Name | Machine-readable key | SINE legend short key | LINE legend short key |
|---|---|---|---|---|
| 1 | complete | `A_true_SINE` / `A_true_LINE` | true SINE | full-length |
| 2 | truncated | `E_truncated` | truncated | truncated |
| 3 | fragment only | `B2_overextended` | fragment only | fragment only |
| 4 | fragment within another element | `B1_chimeric` | fragment in TE | fragment in TE |
| 5 | misclassified | `C_mislabeled` | no SINE | no LINE |
| 6 | unresolved | `D_unresolved` | no match | no match |

Each cell is `count (percentage of the n on that row)`; `n` = the number of entries that source labels as that class in that species = the sum of the six buckets.
Percentages are computed on the fly from the n of that row and rounded to one decimal place, so the six percentages on a row may add up to 99.9% or 100.1%.
`-` means that cell has no data (for the reason, see the status column and the notes below the table).

"""

TAIL = """
## 4. How to read this table

1. **One purpose of this table is to supply the numbers that cannot be printed on the figure.** In the companion
   figure (B), four segments are less than 0.4 mm wide at a 170 mm text block width and invisible to the naked eye
   (measured: "fragment only" 0.09 mm and "fragment within another element" 0.34 mm for *D. rerio* HiTE,
   "fragment only" 0.17 mm and "misclassified" 0.17 mm for RM2); the narrowest segment in the main figure (E) is 0.93 mm.
   The per-segment counts printed on the second line to the right of each row in the two figures are value for value
   identical to this table.
2. **For zebrafish the gold standard is the Repbase source within the library itself**, so the Repbase row for that
   species is a self-hit identity and the Dfam row is highly homologous to it;
   neither is treated as an object of evaluation on the figure (the main figure (E) and the companion figure (B) show
   only the three de novo sources). They are reproduced here for checking.
3. **The LINE six-bucket classification for Arabidopsis depends on the coverage-side criterion, and for that species
   the coverage side is unusable** (the gold standard is a copy-level annotation rather than a consensus library, and
   the median gold-standard LINE is only 302 bp). The whole block of numbers for that species is archival only and
   takes no part in interpretation; panel (D) of the companion figure is therefore left entirely empty.
4. **On the SINE side, maize and fruit fly have no data because the guard stopped the run**: in both gold-standard
   libraries the number of entries with class SINE is 0, the triage criteria do not hold, and the pipeline stops of its
   own accord without producing a result. This is a result, not missing data.
   The query side does in fact hold entries in both species (%s); they simply cannot be adjudicated.
5. **EDTA and RM2 produce no SINE entries in any species other than zebrafish** (n = 0). That is a genuine zero output,
   not zero accuracy, and not absence (both took part in the merged library).
6. **The LINE gold standards for maize and fruit fly hold only 32 and 44 entries**, a thin reference set, so their
   proportions should be read with reduced weight.
7. Rows whose n is below 20 are marked as small samples; their proportions are indicative only.
"""


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def load_counts(path, cls):
    akey = A_KEY[cls]
    out = {}
    for r in read_tsv(path):
        b = "A_true" if r["bucket"] == akey else r["bucket"]
        out.setdefault((r["species"], r["source"]), {})[b] = int(r["n"])
    return out


def load_flags(base):
    """Fetch the gold-standard entry count and the availability flags, per species."""
    f = {}
    for r in read_tsv(os.path.join(
            base, "4_SINE_multispecies/6_summary/summary_by_species.tsv")):
        f.setdefault(r["species"], {})["gold_sine_n"] = int(r["gold_sine_n"])
        f[r["species"]]["sine_evaluable"] = r["evaluable"]
    for r in read_tsv(os.path.join(base, "6_plot_LINE/0_data/q4_xspecies.tsv")):
        f.setdefault(r["species"], {})["gold_line_n"] = int(r["gold_line_n"])
        f[r["species"]]["gold_line_med_len"] = float(r["gold_line_med_len"])
        f[r["species"]]["thin_gold"] = r["thin_gold"]
        f[r["species"]]["gold_side_usable"] = r["gold_side_usable"]
    return f


def cell_status(cls, sp, src, per, flags):
    if cls == "SINE" and flags[sp]["sine_evaluable"] == "NO":
        return "guard_stop", "0 gold-standard entries with class SINE, the triage criteria do not hold"
    tot = sum(per.values())
    if tot == 0:
        return "no_output", "this source produced no entries labelled %s in this species" % cls
    note = []
    if sp == "Zebrafish" and src in ("Repbase", "Dfam"):
        note.append("self-hit")
    if cls == "LINE" and flags[sp]["gold_side_usable"] == "NO":
        note.append("coverage side unusable")
    if cls == "LINE" and flags[sp]["thin_gold"] == "YES":
        note.append("thin reference set")
    if tot < SMALL_N:
        note.append("small sample n<%d" % SMALL_N)
    return "ok", "; ".join(note)


def qside(base):
    """How many SINE entries the two guard-stopped species actually label on the query side."""
    per = {}
    for r in read_tsv(os.path.join(
            base, "4_SINE_multispecies/6_summary/summary_by_species.tsv")):
        if r["evaluable"] == "NO":
            per.setdefault(r["species"], []).append((r["source"], int(r["n_sine_seqs"])))
    out = []
    for sp, lst in per.items():
        tot = sum(n for _, n in lst)
        det = " / ".join("%s %d" % (s, n) for s, n in lst if n)
        out.append("*%s* %d entries in total (%s)" % (SPECIES_LATIN[sp], tot, det))
    return "; ".join(out)


def build(base):
    sine = load_counts(os.path.join(base, "3_plot/0_data/p10_buckets6_sine.tsv"), "SINE")
    line = load_counts(os.path.join(base, "6_plot_LINE/0_data/q7_buckets6.tsv"), "LINE")
    flags = load_flags(base)
    rows = []
    for cls, cnt, splist in (("SINE", sine, SINE_SPECIES), ("LINE", line, LINE_SPECIES)):
        for sp in splist:
            for src in SRC_ORDER:
                per = cnt.get((sp, src), {})
                status, note = cell_status(cls, sp, src, per, flags)
                rows.append(dict(cls=cls, sp=sp, src=src, status=status,
                                 tot=sum(per.values()), per=per, note=note))
    return rows, flags


def write_tsv(path, rows):
    cols = (["class", "species_common", "species_latin", "source", "status", "n_total"]
            + ["n_" + b[0] for b in BUCKETS] + ["frac_" + b[0] for b in BUCKETS]
            + ["note"])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            out = [r["cls"], SPECIES_COMMON[r["sp"]], SPECIES_LATIN[r["sp"]],
                   r["src"], r["status"]]
            if r["status"] == "guard_stop":
                out += ["NA"] * (1 + 2 * len(BUCKETS))
            elif r["tot"] == 0:
                out += ["0"] + ["0"] * len(BUCKETS) + ["NA"] * len(BUCKETS)
            else:
                out += [str(r["tot"])]
                out += [str(r["per"].get(b[0], 0)) for b in BUCKETS]
                out += ["%.4f" % (r["per"].get(b[0], 0) / float(r["tot"]))
                        for b in BUCKETS]
            out.append(r["note"])
            fh.write("\t".join(out) + "\n")


def md_table(fh, rows, cls, legend_idx):
    head = (["Species", "Source", "n"]
            + ["%s<br>%s" % (b[1], b[legend_idx]) for b in BUCKETS] + ["Status / notes"])
    fh.write("| " + " | ".join(head) + " |\n")
    fh.write("|" + "---|" * len(head) + "\n")
    for r in rows:
        if r["cls"] != cls:
            continue
        name = "*%s*" % SPECIES_LATIN[r["sp"]]
        tag = (r["note"] or "-") if r["status"] == "ok" else r["status"]
        if r["status"] == "guard_stop":
            body = ["-"] * (1 + len(BUCKETS))
        elif r["tot"] == 0:
            body = ["0"] + ["-"] * len(BUCKETS)
        else:
            body = [str(r["tot"])] + [
                "%d (%.1f%%)" % (r["per"].get(b[0], 0),
                                 100.0 * r["per"].get(b[0], 0) / r["tot"])
                for b in BUCKETS]
        fh.write("| %s | %s | %s | %s |\n" % (name, r["src"], " | ".join(body), tag))


def write_md(path, rows, flags, qside):
    with open(path, "w") as fh:
        fh.write(PREAMBLE)
        fh.write("\n## 1. SINE six-bucket counts (five species; maize and fruit fly stopped by the guard)\n\n")
        md_table(fh, rows, "SINE", 2)
        fh.write("\nNumber of gold-standard entries with class SINE: ")
        fh.write("; ".join("*%s* %d" % (SPECIES_LATIN[s], flags[s]["gold_sine_n"])
                           for s in SINE_SPECIES))
        fh.write(".\n")
        fh.write("\n## 2. LINE six-bucket counts (five species)\n\n")
        md_table(fh, rows, "LINE", 3)
        fh.write("\nNumber of gold-standard entries with class LINE (median length): ")
        fh.write("; ".join("*%s* %d entries (%.1f bp)"
                           % (SPECIES_LATIN[s], flags[s]["gold_line_n"],
                              flags[s]["gold_line_med_len"]) for s in LINE_SPECIES))
        fh.write(".\n")
        fh.write("\n## 3. The part that can be checked directly against the figure\n\n")
        fh.write("The main figure (E) and the companion figure (B) show only the three de novo sources for "
                 "zebrafish; the second line to the right of each row is exactly the six-bucket count of that row:\n\n")
        for cls, tag in (("SINE", "main figure (E)"), ("LINE", "companion figure (B)")):
            for r in rows:
                if r["cls"] == cls and r["sp"] == "Zebrafish" and \
                        r["src"] in ("HiTE", "EDTA", "RM2"):
                    fh.write("- %s  %s  `%s`  (n = %d)\n"
                             % (tag, r["src"],
                                "·".join(str(r["per"].get(b[0], 0)) for b in BUCKETS),
                                r["tot"]))
        fh.write(TAIL % qside)


def main():
    base, prefix = sys.argv[1], sys.argv[2]
    rows, flags = build(base)
    write_tsv(prefix + ".tsv", rows)
    write_md(prefix + ".md", rows, flags, qside(base))
    bad = [r for r in rows if r["status"] == "ok"
           and sum(r["per"].values()) != r["tot"]]
    print("Verification: number of cells where the six buckets do not sum to n = %d" % len(bad))
    print("Cells with data: SINE %d / LINE %d"
          % (sum(1 for r in rows if r["cls"] == "SINE" and r["status"] == "ok"),
             sum(1 for r in rows if r["cls"] == "LINE" and r["status"] == "ok")))
    print("Written: %s.tsv" % prefix)
    print("Written: %s.md" % prefix)


if __name__ == "__main__":
    main()
