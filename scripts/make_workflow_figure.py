#!/usr/bin/env python3
"""Draws the workflow of the whole reproduction (the three deposits, the four job stages,
the analyses and the comparison with the authors; the step files are named in the boxes)
as figures/fig_workflow.png.

One data unit is one inch, so a box's size on the page is the size written here.
Two assertions at the end check what a collision test cannot: that every label sits
inside its own box, and that no two boxes overlap.

Run:  $PY scripts/make_workflow_figure.py     (matplotlib required)
"""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = pathlib.Path(__file__).resolve().parent.parent / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})

C = {"data": "#E8E8E8", "prep": "#CFE3F3", "run": "#FFE3B3",
     "ana": "#BFE5D5", "cmp": "#DCD3EC"}
STEPCOL = "#1F4E79"

fig, ax = plt.subplots(figsize=(12, 9.3))
ax.set_xlim(0, 12.4); ax.set_ylim(0, 9.6); ax.axis("off")
fig.canvas.draw()
inv = ax.transData.inverted()
boxes, labels = [], []

def _ext(t):
    bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
    (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
    return x0, y0, x1, y1

def box(x, y, w, h, text, col, fs=8, bold=False, steps=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=C[col], ec="#444444", lw=0.9))
    if steps:
        t = ax.text(x + w / 2, y + h - 0.12, text, ha="center", va="top", fontsize=fs,
                    fontweight="bold" if bold else "normal", linespacing=1.3)
        s = ax.text(x + w / 2, y + 0.1, steps, ha="center", va="bottom", fontsize=6.6,
                    family="monospace", color=STEPCOL, linespacing=1.2)
        labels.extend([(text, t), (text, s)])
    else:
        t = ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
                    fontweight="bold" if bold else "normal", linespacing=1.3)
        labels.append((text, t))
    boxes.append((text, x, y, x + w, y + h))

def arrow(x1, y1, x2, y2, color="#333333", ls="-"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, ls=ls, shrinkA=1, shrinkB=1))

def band(y, text):
    ax.text(0.07, y, text, rotation=90, ha="center", va="center",
            fontsize=8.5, fontweight="bold", color="#444444")

# ---- what is downloaded ------------------------------------------------------
band(8.78, "Data")
box(0.45, 8.30, 3.40, 0.95, "the authors' read counts\n17 workbooks, Mendeley", "data", fs=8)
box(4.15, 8.30, 3.40, 0.95, "the paper's supplements\n9 tables, bioRxiv", "data", fs=8)
box(7.85, 8.30, 3.40, 0.95, "DepMap 24Q2\n4 tables, 1.5 GB", "data", fs=8)

# ---- getting it and preparing it ---------------------------------------------
band(6.95, "Preparation")
box(0.45, 6.30, 5.30, 1.30,
    "Stage 1   get the data and check it\nevery file against its recorded checksum:\n"
    "17 SHA-256, 4 MD5, 9 supplements present",
    "prep", steps="01_fetch_and_verify.sbatch")
box(5.95, 6.30, 5.30, 1.30,
    "Stage 2   put the counts in order\n15 isogenic screens, the drug screen, and base editing,\n"
    "one validated count table per screen",
    "prep", steps="00_prepare.sbatch: 01, 02")
# Collector bus from all three deposits into Stage 1
ax.plot([2.15, 2.15], [8.30, 7.95], color="#333333", lw=1.1)
ax.plot([5.40, 5.40], [8.30, 7.95], color="#333333", lw=1.1)
ax.plot([9.55, 9.55], [8.30, 7.95], color="#333333", lw=1.1)
ax.plot([2.15, 9.55], [7.95, 7.95], color="#333333", lw=1.1)
arrow(3.10, 7.95, 3.10, 7.60)
arrow(5.75, 6.95, 5.95, 6.95)

# ---- the screens themselves --------------------------------------------------
band(5.30, "Screens")
box(0.45, 4.65, 10.80, 1.30,
    "Stage 3   score every gene in each of the 15 isogenic screens, in parallel\n"
    "BAGEL2 Bayes factors (seed declared, not left to the clock)  +  CCA scores "
    "(MAX_CONTROL_RATIO = 0)\na screen is recorded as finished only once both tools have succeeded",
    "run", steps="03_isogenic_array.sbatch")
arrow(8.60, 6.30, 8.60, 5.95)

# ---- the analyses ------------------------------------------------------------
band(3.05, "Analyses")
ax.text(5.85, 4.35,
        "Stage 4 refuses to start unless every screen came from this same run",
        ha="center", va="center", fontsize=8, style="italic", color="#444444")
an = [("how good is\neach screen", 0.45, "04"),
      ("which genes are\nhits, and which\nrecur across screens", 2.63, "05, 06"),
      ("do the controls\nbehave, and how do\nthe curves compare", 4.81, "07, 08"),
      ("do the hits hold up\nin DepMap tumour\ncell lines", 6.99, "09, 10, 11,\n12, 13"),
      ("the drug screen,\nbase editing, and\nthe paper's claims", 9.17, "14, 15,\n16, 17")]
for t, x, s in an:
    box(x, 2.15, 2.08, 1.95, t, "ana", fs=7.8, steps=s)
arrow(5.85, 4.65, 5.85, 4.10)

# ---- the comparison ----------------------------------------------------------
band(1.05, "Comparison")
box(0.45, 0.45, 10.80, 1.20,
    "finally, compare what we computed with what the authors published\n"
    "the isogenic screens against media-1, the drug screen against media-4,\n"
    "the base-editing screen against media-5 (enforced inside step 16)\n"
    "every check exits non-zero on a difference, so a pass is a result and not a formality",
    "cmp", fs=7.9, steps="checks/  (isogenic & drug)   |   steps/16_deseq2.R  (base editing)")
for x in (1.49, 3.67, 5.85, 8.03, 10.21):
    arrow(x, 2.15, x, 1.65)

# ---- where the authors' tables enter -----------------------------------------
# From the SUPPLEMENTS box, which is where media-1, -3, -4 and -5 live. Routed at y=8.12
# above the Stage 1 collector bus (y=7.95) so lines stay cleanly separated.
ax.plot([6.30, 6.30, 11.88, 11.88], [8.30, 8.12, 8.12, 3.12],
        color="#9A5410", lw=1.0, ls=(0, (4, 3)))
ax.annotate("", xy=(11.25, 3.12), xytext=(11.88, 3.12),
            arrowprops=dict(arrowstyle="-|>", color="#9A5410", lw=1.0, ls=(0, (4, 3))))
ax.plot([11.88, 11.88], [3.12, 1.05], color="#9A5410", lw=1.0, ls=(0, (4, 3)))
ax.annotate("", xy=(11.25, 1.05), xytext=(11.88, 1.05),
            arrowprops=dict(arrowstyle="-|>", color="#9A5410", lw=1.0, ls=(0, (4, 3))))
ax.text(12.18, 5.6,
        "media-3 defines the DepMap groups and is read by the analysis;\n"
        "media-1, media-4 and media-5 are the authors' results, compared against at the end",
        rotation=90, fontsize=7, color="#9A5410", va="center", ha="center", linespacing=1.5)

# ---- the checks this figure needs --------------------------------------------
fig.canvas.draw()
bad = []
for name, t in labels:
    tx0, ty0, tx1, ty1 = _ext(t)
    bx0, by0, bx1, by1 = next(b[1:] for b in boxes if b[0] == name)
    if tx0 < bx0 - 0.02 or tx1 > bx1 + 0.02 or ty0 < by0 - 0.02 or ty1 > by1 + 0.02:
        bad.append("text leaves its box: %r" % name.split("\n")[0])
for i in range(len(boxes)):
    for j in range(i + 1, len(boxes)):
        n1, a0, b0, a1, b1 = boxes[i]; n2, c0, d0, c1, d1 = boxes[j]
        if a0 < c1 and c0 < a1 and b0 < d1 and d0 < b1:
            bad.append("boxes overlap: %r / %r" % (n1.split("\n")[0], n2.split("\n")[0]))
if bad:
    raise SystemExit("FATAL: layout problems\n   " + "\n   ".join(sorted(set(bad))))

fig.savefig(OUT / "fig_workflow.png", dpi=200, bbox_inches="tight")
fig.savefig(OUT / "fig_workflow.svg", bbox_inches="tight")
print("wrote fig_workflow.png and .svg: %d boxes, every label inside its box, none overlapping"
      % len(boxes))
