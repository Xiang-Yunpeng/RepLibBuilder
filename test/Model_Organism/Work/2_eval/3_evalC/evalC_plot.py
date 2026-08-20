#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module C - Step 3: figures from 02.classify outputs.

Produces in <out_dir>:
  evalC_composition.{pdf,png}   stacked bars of classification outcome, tools x
                                tier facets, normalized to the judgeable set.
                                L3 is split into:
                                  L3a = class right, superfamily WRONG (both known)
                                  L3b = class right, superfamily not attempted (a side Unknown)
  evalC_confusion_<tier>.{pdf,png}  gold x test class heatmaps, one panel per tool,
                                row-normalized (where does each gold class go?).

Reads only standard outputs (pairs.tsv, confusion_class.tsv); tools are auto-
detected, so re-running after adding the RLB library needs no edits.
Depends on matplotlib only.
"""
import argparse, glob, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

UNK = {"", "unknown", "unclassified", "unspecified", "na", "none"}
# bucket order bottom->top (best -> worst) + colors
BUCKETS = [
    ("L1_perfect",            "Perfect (class+superfamily)",        "#1a7d3a"),
    ("L2_near_perfect",       "Near-perfect (same superfamily lineage)", "#6fbf73"),
    ("L3b_super_unattempted", "Class right, superfamily not given", "#f0c14b"),
    ("L3a_super_mismatch",    "Class right, superfamily wrong",     "#e8883a"),
    ("L4_misclass",           "Misclassified (wrong class)",        "#c0392b"),
    ("L5a_unclassified",      "Unclassified (test = Unknown)",      "#9aa0a6"),
]
CLASS_AXIS = ["LTR", "LINE", "SINE", "DNA", "RC", "PLE", "Retroposon", "Unknown"]

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def is_unk(s):
    return s.strip().lower() in UNK

def read_pairs(path):
    """ return dict bucket->count using the fine (L3 split) scheme. """
    counts = {b[0]: 0 for b in BUCKETS}
    n_judge = 0
    if not os.path.exists(path):
        return counts, 0
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            b = f[idx["bucket"]]
            if b == "L5b_gold_unjudgeable":
                continue                      # excluded from judgeable denominator
            if b == "L3_superfam":
                ts, gs = f[idx["test_super"]], f[idx["gold_super"]]
                b = "L3b_super_unattempted" if (is_unk(ts) or is_unk(gs)) else "L3a_super_mismatch"
            if b in counts:
                counts[b] += 1
                n_judge += 1
    return counts, n_judge

def read_confusion(path):
    if not os.path.exists(path):
        return None
    rows = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = {hdr[i]: int(v) for i, v in enumerate(f[1:])}
    return hdr, rows

def detect_tools(classify_dir, tier):
    d = os.path.join(classify_dir, tier)
    tools = sorted(os.path.basename(p).split(".pairs.tsv")[0]
                   for p in glob.glob(os.path.join(d, "*.pairs.tsv")))
    return tools

# ---------------------------------------------------------------- composition
def plot_composition(classify_dir, tiers, tools, out_dir):
    ntier = len(tiers)
    fig, axes = plt.subplots(1, ntier, figsize=(3.6 * ntier, 4.6), sharey=True)
    if ntier == 1:
        axes = [axes]
    x = np.arange(len(tools))
    for ax, tier in zip(axes, tiers):
        # gather fractions
        data = {b[0]: [] for b in BUCKETS}
        njudge = []
        for t in tools:
            c, nj = read_pairs(os.path.join(classify_dir, tier, f"{t}.pairs.tsv"))
            njudge.append(nj)
            for b, _, _ in BUCKETS:
                data[b].append(100.0 * c[b] / nj if nj else 0.0)
        bottom = np.zeros(len(tools))
        for b, lab, col in BUCKETS:
            vals = np.array(data[b])
            ax.bar(x, vals, bottom=bottom, color=col, width=0.7,
                   label=lab, edgecolor="white", linewidth=0.5)
            bottom += vals
        for xi, nj in zip(x, njudge):
            ax.text(xi, 101.5, f"n={nj}", ha="center", va="bottom", fontsize=8, color="#333")
        ax.set_xticks(x); ax.set_xticklabels(tools)
        ax.set_ylim(0, 108); ax.set_title(f"tier {tier}", fontsize=11)
        ax.set_ylabel("% of judgeable matched seqs") if tier == tiers[0] else None
        ax.tick_params(length=0)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="lower center", ncol=3,
               frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("Module C  ·  classification outcome composition", fontsize=12, y=0.99)
    fig.tight_layout(rect=[0, 0.10, 1, 0.97])
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"evalC_composition.{ext}"),
                    bbox_inches="tight", dpi=300)
    plt.close(fig)

# ------------------------------------------------------------------- heatmaps
def plot_confusion(classify_dir, tier, tools, out_dir):
    mats = {}
    present = set()
    for t in tools:
        r = read_confusion(os.path.join(classify_dir, tier, f"{t}.confusion_class.tsv"))
        if r is None:
            continue
        hdr, rows = r
        mats[t] = (hdr, rows)
        for g in rows:
            for tc in hdr:
                if rows[g][tc] > 0:
                    present.add(g); present.add(tc)
    if not mats:
        return
    axis = [c for c in CLASS_AXIS if c in present] or CLASS_AXIS
    ntool = len(mats)
    fig, axes = plt.subplots(1, ntool, figsize=(3.4 * ntool, 3.6), squeeze=False)
    axes = axes[0]
    for ax, (t, (hdr, rows)) in zip(axes, mats.items()):
        M = np.array([[rows.get(g, {}).get(tc, 0) for tc in axis] for g in axis], float)
        rowsum = M.sum(1, keepdims=True)
        frac = np.divide(M, rowsum, out=np.zeros_like(M), where=rowsum > 0)
        im = ax.imshow(frac, cmap="Blues", vmin=0, vmax=1, aspect="auto")
        ax.set_xticks(range(len(axis))); ax.set_xticklabels(axis, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(axis))); ax.set_yticklabels(axis, fontsize=8)
        ax.set_title(t, fontsize=11)
        ax.set_xlabel("test class"); 
        if t == list(mats)[0]:
            ax.set_ylabel("gold class")
        for i in range(len(axis)):
            for j in range(len(axis)):
                if M[i, j] > 0:
                    ax.text(j, i, int(M[i, j]), ha="center", va="center", fontsize=7,
                            color="white" if frac[i, j] > 0.55 else "#222")
    fig.suptitle(f"Module C  ·  class confusion (gold→test, row-normalized)  ·  tier {tier}",
                 fontsize=11, y=1.02)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"evalC_confusion_{tier}.{ext}"),
                    bbox_inches="tight", dpi=300)
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classify_dir", required=True, help="02.classify dir")
    ap.add_argument("--out_dir", required=True, help="03.plotting dir")
    ap.add_argument("--tiers", nargs="+", default=["80", "90", "95"])
    ap.add_argument("--headline_tier", default="80", help="tier used for the confusion heatmaps")
    ap.add_argument("--tools", nargs="+", default=None, help="default: auto-detect")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    tools = a.tools or detect_tools(a.classify_dir, a.headline_tier)
    if not tools:
        raise SystemExit(f"No *.pairs.tsv found under {a.classify_dir}/{a.headline_tier}")
    print("tools:", tools, "| tiers:", a.tiers, "| headline:", a.headline_tier)
    plot_composition(a.classify_dir, a.tiers, tools, a.out_dir)
    plot_confusion(a.classify_dir, a.headline_tier, tools, a.out_dir)
    print(f"Wrote figures to {a.out_dir}/  (evalC_composition.* , evalC_confusion_{a.headline_tier}.*)")

if __name__ == "__main__":
    main()
