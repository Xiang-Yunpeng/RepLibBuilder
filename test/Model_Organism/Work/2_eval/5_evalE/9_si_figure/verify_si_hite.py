#!/usr/bin/env python3
"""Independent check: the three kept blocks must be bar-for-bar identical to the
corresponding blocks of Fig_moduleE_combined_allspecies.

Compares, per species and per kept block: bar order, per-tier values, bar
totals, the column y-max, and the exact set of in-bar count labels.
Source of truth = the untouched ../plot_moduleE_byside.py imported as a module.
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


SRC = _load("src_byside", os.path.join(PARENT, "plot_moduleE_byside.py"))
NEW = _load("new_si", os.path.join(HERE, "make_si_hite.py"))

# source block index -> new panel letter (block 0 = gold/core goes to main Fig 4)
MAP = [(1, "A"), (2, "B"), (3, "C")]
SRC_PANELS = [("gold", SRC.ROW_CORE), ("gold", SRC.ROW_ABL),
              ("test", SRC.ROW_CORE), ("test", SRC.ROW_ABL)]

species_src = []
species_new = []
for s in SRC.SPECIES:
    species_src.append((s, SRC._read_species_tsv(os.path.join(SRC.DATADIR, s))))
for s in NEW.SPECIES:
    species_new.append((s, NEW._read_species_tsv(os.path.join(NEW.DATADIR, s))))

assert [n for n, _ in species_src] == [n for n, _ in species_new], "species lists differ"

ymax_src = {sd: SRC._col_ymax(species_src, sd) for sd in ("gold", "test")}
ymax_new = {sd: NEW._col_ymax(species_new, sd) for sd in ("gold", "test")}


def panel_spec(mod, rows, side, libs_order, display, seg_min):
    by = {(r["library"], r["side"]): r for r in rows}
    xs = [l for l in libs_order if (l, side) in by]
    out = {"bars": [display.get(l, l) for l in xs], "vals": [], "totals": [],
           "labels": []}
    for l in xs:
        tot = int(by[(l, side)].get("total", 0))
        out["totals"].append(tot)
        v = [float(by[(l, side)][t]) for t in mod.TIER_NAMES]
        out["vals"].append(v)
        out["labels"].append([mod._fmt_count(x) for x in v
                              if x > 0 and x >= seg_min * (tot or 1)])
    return out


bad = 0
nblocks = 0
for si, letter in MAP:
    side, (rlabel, libs, disp) = SRC_PANELS[si]
    nblocks += 1
    nsp_src = nsp_new = 0
    for ci in range(len(species_src)):
        name, rows_s = species_src[ci]
        _, rows_n = species_new[ci]
        a = panel_spec(SRC, rows_s, side, libs, disp, 0.03)
        b = panel_spec(NEW, rows_n, side, libs, disp, NEW.SEG_MIN_FRAC)
        nsp_src += 1
        nsp_new += 1
        for k in ("bars", "vals", "totals", "labels"):
            if a[k] != b[k]:
                bad += 1
                print("MISMATCH: panel(%s) %s field=%s" % (letter, name, k))
                print("   source :", a[k])
                print("   new    :", b[k])
        if ymax_src[side][ci] != ymax_new[side][ci]:
            bad += 1
            print("MISMATCH: panel(%s) %s y-axis upper limit source=%d new=%d"
                  % (letter, name, ymax_src[side][ci], ymax_new[side][ci]))
    print("panel(%s) <- source block %d (%s . %s): n_species source=%d new=%d"
          % (letter, si + 1, side, rlabel, nsp_src, nsp_new))

print("block removed = source block 1 (gold . %s) -> main-text Figure 4" % SRC.ROW_CORE[0])
print("blocks kept = %d" % nblocks)
print("total mismatches = %d" % bad)
if bad:
    raise SystemExit("ERROR: mismatches present")
print("OK the three blocks are bar-for-bar identical to the source figure")
