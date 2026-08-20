#!/usr/bin/env python3
"""T* re-verification figures (NEW Flynn convention). Two figures:
   Fig1  per-species recovered-family composition (Perfect/Good/Present) x 3 candidates
   Fig2  recovery-vs-parsimony tradeoff (PerfGood retention vs residual redundancy)
House style: tier colors green/yellow/orange/gray, absolute counts, per-species y-axis,
no grid, no top/right spine, white 0.8 seg edges, no circled numbers, dpi300, png+pdf, fonttype42.
"""
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt

OUT = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work/2_eval/0_threshold_select/redo_flynn_Tstar/figs"
import os; os.makedirs(OUT, exist_ok=True)

GREEN, YELLOW, ORANGE, GRAY = "#4E9E5B", "#F2C14E", "#E8743B", "#C2C2C2"
CANDS = ["no_cluster", "strat_80-95-95", "strat_80-80-80"]
CAND_LBL = ["no-cluster", "80-95-95", "80-80-80"]

# species -> (display, gold_total, {cand:(Perfect,Good,Present)})  [NEW Flynn convention; ②=validation_log §5]
SP = [
    ("A. thaliana", 31189, {"no_cluster":(128,788,438), "strat_80-80-80":(119,755,432), "strat_80-95-95":(120,764,432)}),
    ("D. rerio",     2641, {"no_cluster":(1238,175,423), "strat_80-80-80":(1175,201,453), "strat_80-95-95":(1205,184,442)}),
    ("D. melanogaster",165,{"no_cluster":(36,29,39),     "strat_80-80-80":(36,25,42),     "strat_80-95-95":(36,27,40)}),
    ("O. sativa",    2627, {"no_cluster":(898,252,630),  "strat_80-80-80":(836,269,663),  "strat_80-95-95":(859,261,654)}),
    ("Z. mays",      1477, {"no_cluster":(335,138,545),  "strat_80-80-80":(291,131,578),  "strat_80-95-95":(309,126,574)}),
]
# residual redundancy % per candidate per species (convention-independent library property; AD_crosstable / decision doc)
REDUN = {
    "A. thaliana":    {"no_cluster":17.06, "strat_80-80-80":2.13, "strat_80-95-95":5.56},
    "D. rerio":       {"no_cluster":17.83, "strat_80-80-80":3.58, "strat_80-95-95":9.57},
    "D. melanogaster":{"no_cluster":18.30, "strat_80-80-80":0.78, "strat_80-95-95":7.37},
    "O. sativa":      {"no_cluster":14.38, "strat_80-80-80":3.13, "strat_80-95-95":7.03},
    "Z. mays":        {"no_cluster":15.32, "strat_80-80-80":1.41, "strat_80-95-95":6.66},
}

def clean_ax(ax):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color("#888"); ax.spines[s].set_linewidth(0.8)
    ax.grid(False); ax.tick_params(labelsize=8, color="#888")

# ---------------- Fig 1: recovered-family composition ----------------
fig, axes = plt.subplots(1, 5, figsize=(15, 4.7))
tiers = [("Perfect", GREEN, "white"), ("Good", YELLOW, "#333"), ("Present", ORANGE, "#333")]
for ax, (disp, tot, d) in zip(axes, SP):
    x = range(len(CANDS))
    for xi, c in zip(x, CANDS):
        vals = d[c]; bottom = 0
        for (name, col, tc), v in zip(tiers, vals):
            ax.bar(xi, v, bottom=bottom, color=col, edgecolor="white", linewidth=0.8, width=0.72)
            if v >= max(6, 0.04 * sum(vals)):
                ax.text(xi, bottom + v/2, str(v), ha="center", va="center", fontsize=7.5, color=tc)
            bottom += v
        ax.text(xi, bottom + 0.015*max(sum(dd) for dd in d.values()), str(sum(vals)),
                ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#333")
    ax.set_xticks(list(x)); ax.set_xticklabels(CAND_LBL, fontsize=7.5)
    ax.set_title(f"{disp}\n(gold {tot})", fontsize=9)
    clean_ax(ax)
    if ax is axes[0]: ax.set_ylabel("recovered gold families (count)", fontsize=9)
handles = [plt.Rectangle((0,0),1,1, color=c, ec="white") for _,c,_ in tiers]
fig.legend(handles, [t[0] for t in tiers], ncol=3, fontsize=8.5, loc="upper center",
           frameon=False, bbox_to_anchor=(0.5, 1.005))
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(f"{OUT}/Fig_Tstar_recovery_new.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{OUT}/Fig_Tstar_recovery_new.pdf", bbox_inches="tight")
plt.close(fig)

# ---------------- Fig 2: recovery vs parsimony tradeoff ----------------
CCOL = {"no_cluster":"#8C8C8C", "strat_80-80-80":GREEN, "strat_80-95-95":ORANGE}
CNAME = {"no_cluster":"no-cluster", "strat_80-80-80":"80-80-80 (T*)", "strat_80-95-95":"80-95-95"}
fig2, ax = plt.subplots(figsize=(6.6, 5.2))
# per species: PerfGood retention (% of no_cluster) vs residual redundancy %
for disp, tot, d in SP:
    ncl_pg = sum(d["no_cluster"][:2])
    for c in CANDS:
        pg = sum(d[c][:2]); ret = 100.0 * pg / ncl_pg
        ax.scatter(REDUN[disp][c], ret, s=28, color=CCOL[c], alpha=0.5,
                   edgecolor="none", linewidth=0, zorder=3)
# candidate means (circles)
for c in CANDS:
    xs = [REDUN[disp][c] for disp,_,_ in SP]
    ys = [100.0*sum(d[c][:2])/sum(d["no_cluster"][:2]) for disp,tot,d in SP]
    mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
    ax.scatter(mx, my, s=150, marker="o", color=CCOL[c], edgecolor="white",
               linewidth=1.2, zorder=5)
    ax.annotate(CNAME[c], (mx, my), textcoords="offset points", xytext=(8, 8),
                fontsize=9, fontweight="bold", color="#333")
ax.set_xlabel("residual in-library redundancy %  (lower = leaner)", fontsize=9.5)
ax.set_ylabel("Perfect+Good retention vs no-cluster %  (higher = better recovery)", fontsize=9.5)
clean_ax(ax)
ax.tick_params(labelsize=8.5)
fig2.tight_layout()
fig2.savefig(f"{OUT}/Fig_Tstar_tradeoff_new.png", dpi=300, bbox_inches="tight")
fig2.savefig(f"{OUT}/Fig_Tstar_tradeoff_new.pdf", bbox_inches="tight")
plt.close(fig2)
print("wrote:", OUT, "->", os.listdir(OUT))
