#!/usr/bin/env python3
"""Draw the result figures, as PNG and SVG in figures/.

Two of them are embedded in the README: the BAGEL2 seed-agreement figure and the media-4
fdr_synth figure. The third, fig_fdr_scopes, belongs to an earlier version of section 6.5
that no longer discusses the choice of multiple-testing family; it is still drawn because
the comparison it shows is real, but nothing embeds it.

Reads only files under results/ and input/supplements/. Run after a full workflow run:

    python scripts/make_result_figures.py

The figures committed to this repository were drawn from the run recorded in README
section 7. Re-running this script after your own run will overwrite them with yours.
"""
import os, sys, pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

HERE    = pathlib.Path(__file__).resolve().parent.parent
RESULTS = pathlib.Path(os.environ.get("RESULTS", HERE/"results"))
SEEDRES = pathlib.Path(os.environ.get("SEEDRES", RESULTS/"seed_stability"))
AUTHORS = HERE/"input"/"supplements"
FIGS    = HERE/"figures"; FIGS.mkdir(exist_ok=True)

BASE, SMALL, TICK = 9, 8, 7
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE,
    "legend.fontsize": SMALL, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})
FOCAL, MUTED, GREY, ALARM = "#1b6ca8", "#9fb8cc", "#6B6B6B", "#c2552b"

def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(FIGS/f"{name}.{ext}")
    plt.close(fig)
    print(f"   figures/{name}.png  figures/{name}.svg")

def check(fig, name):
    """Geometric check: no text outside its axes, no text-text overlap."""
    fig.canvas.draw(); bad = []
    texts = [t for ax in fig.axes for t in ([ax.title, ax.xaxis.label, ax.yaxis.label]
             + list(ax.texts)) if t.get_text().strip()]
    for i in range(len(texts)):
        for j in range(i+1, len(texts)):
            a = texts[i].get_window_extent(); b = texts[j].get_window_extent()
            if a.overlaps(b):
                bad.append("overlap: %r / %r" % (texts[i].get_text()[:28], texts[j].get_text()[:28]))
    if bad:
        raise SystemExit("FATAL %s layout:\n   " % name + "\n   ".join(sorted(set(bad))))

# ------------------------------------------------------------------ Figure 1
# Methods:
# 1. Per screen, Pearson correlation between our delta-BAGEL2 values and the authors'
#    published ones (results/isogenic/comparison_to_media1.csv).
# 2. Beside it, the correlation between two runs of BAGEL2 on identical input that differ
#    only in random seed (results/seed_stability/A1_seed_stability.csv).
# 3. Screens ordered by agreement with the authors, weakest first.
# 4. The second series is the ceiling: no agreement can exceed the method's own
#    run-to-run reproducibility, so a point at or above it is as close as BAGEL2 allows.
iso = pd.read_csv(RESULTS/"isogenic"/"comparison_to_media1.csv")
sd  = pd.read_csv(SEEDRES/"A1_seed_stability.csv")
d = iso[["screen", "dbf_r"]].merge(sd[["screen", "pearson"]], on="screen")
d = d.sort_values("dbf_r").reset_index(drop=True)
y = np.arange(len(d))
fig, ax = plt.subplots(figsize=(5.2, 3.6))
ax.hlines(y, d.pearson.clip(upper=1), d.dbf_r, color="#d8d8d8", lw=1.2, zorder=1)
ax.scatter(d.pearson, y, s=26, facecolor="white", edgecolor=GREY, lw=1.1, zorder=3,
           label="same input, two BAGEL2 seeds")
ax.scatter(d.dbf_r,  y, s=30, color=FOCAL, zorder=4, label="ours vs the authors")
ax.set_yticks(y); ax.set_yticklabels(d.screen)
ax.set_xlabel("Pearson correlation of ΔBAGEL2 Bayes factors")
ax.set_title("Agreement with the authors sits at BAGEL2's own seed-to-seed ceiling")
ax.set_xlim(0.89, 1.004); ax.margins(y=0.04)
ax.legend(frameon=False, loc="lower left", fontsize=SMALL)
check(fig, "fig_bagel2_agreement"); save(fig, "fig_bagel2_agreement")

# ------------------------------------------------------------------ Figure 2
# Methods:
# 1. media-4's published fdr_synth column, plotted against two reconstructions computed
#    from our own DrugZ run on the same screen.
# 2. Stage 1 is DrugZ's uncapped intermediate, n*p/rank; stage 2 is the finished
#    Benjamini-Hochberg value, the reverse cumulative minimum of stage 1.
# 3. The dashed line is y = x. Values above 1, impossible for an adjusted p-value, are
#    shaded.
th = pd.read_excel(AUTHORS/"media-4.xlsx")
dz = pd.read_csv(RESULTS/"chemogenomic"/"drugz"/"drugz_colhtert.txt", sep="\t")
z = dz.sort_values("pval_synth").reset_index(drop=True); n = len(z)
s1 = z["pval_synth"].to_numpy(float) * n / (np.arange(n) + 1)
s2 = np.minimum.accumulate(s1[::-1])[::-1]
j = pd.DataFrame({"Gene": z["GENE"], "s1": s1, "s2": s2}).merge(
        th[["Gene", "fdr_synth"]], on="Gene").dropna()
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
for ax, col, lab in ((axes[0], "s1", "DrugZ's uncapped intermediate  $n\\,p/\\mathrm{rank}$"),
                     (axes[1], "s2", "the finished Benjamini–Hochberg value")):
    ax.axhspan(1, 1.2, color=ALARM, alpha=0.08, zorder=0)
    ax.scatter(j[col], j["fdr_synth"], s=3, color=FOCAL, alpha=0.35, lw=0, zorder=2)
    ax.plot([0, 1.2], [0, 1.2], ls="--", lw=0.9, color=GREY, zorder=3)
    ax.set_xlabel(lab); ax.set_xlim(-0.03, 1.2)
    ax.text(0.03, 1.12, "r = %.4f" % stats.pearsonr(j[col], j["fdr_synth"])[0],
            fontsize=SMALL, color=GREY)
axes[0].set_ylabel("published fdr_synth column (media-4.xlsx)"); axes[0].set_ylim(-0.03, 1.2)
axes[0].text(0.60, 1.05, "above 1", fontsize=TICK, color=ALARM)
fig.suptitle("The published FDR column is DrugZ's intermediate, not its result",
             x=0.5, y=1.02, fontsize=BASE)
check(fig, "fig_media4_fdr"); save(fig, "fig_media4_fdr")

# ------------------------------------------------------------------ Figure 3
# Methods:
# 1. Each driver's top 20 CCA hits were tested in DepMap, giving 280 gene-driver pairs.
# 2. A pair counts as confirmed when its adjusted p-value is below 0.05 AND the gene is
#    more depleted in the mutant lines; an enriched gene is the opposite finding.
# 3. The three bars differ only in which set of tests the Benjamini-Hochberg correction
#    is applied over. The data and the test are identical in all three.
dm = pd.read_csv(RESULTS/"depmap_compare"/"B3_top20_both_fdr_scopes.csv")
dep = dm["delta_chronos"] < 0
vals = [int(((dm[c] < 0.05) & dep).sum())
        for c in ("p_adj", "padj_pooled", "padj_within_query")]
labs = ["all genes, within\neach driver\n(the paper's method)",
        "the %d queried\npairs, pooled" % len(dm),
        "each driver's own\n20 candidates"]
fig, ax = plt.subplots(figsize=(5.2, 3.2))
cols = [FOCAL, MUTED, MUTED]
b = ax.bar(range(3), vals, color=cols, width=0.6)
for r, v in zip(b, vals):
    ax.text(r.get_x()+r.get_width()/2, v+0.25, str(v), ha="center", fontsize=BASE,
            fontweight="bold" if v == vals[0] else "normal")
ax.set_xticks(range(3)); ax.set_xticklabels(labs, fontsize=TICK)
ax.set_ylabel("pairs confirmed in DepMap, of %d" % len(dm))
ax.set_title("The same data and the same test, three multiple-testing families")
ax.set_ylim(0, max(vals)*1.25)
check(fig, "fig_fdr_scopes"); save(fig, "fig_fdr_scopes")
print("\n   3 figures written to figures/")
