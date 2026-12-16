"""A5 - how often a gene appears in the top 50 of a screen.  Corresponds to Figure S5E.

The S5E legend reads: "Boxplot showing the number of times a given gene appeared in the
top 50 hits across all screens. Boxes are colored by lesion category, and only genes
appearing in the top hits of at least 2 screens are shown."

That leaves one thing undetermined: a gene recurring in screens of two different lesion
categories has no single category. The reading taken here is that such a gene appears in
the box of every category it was found in, so it is counted once per category. The
alternative - assigning each gene to the category of its strongest screen - would drop
cross-category recurrence, which is the interesting case. The per-gene table is written
out so either grouping can be rebuilt without re-running anything.

Both metrics are reported. CCA is the paper's primary score and is deterministic;
delta-BAGEL2 top-50 membership is seed-dependent (about 5 of 50 on a typical screen),
so its recurrence counts carry that uncertainty.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    TOP_N, CONTROLS, out, need)
import pandas as pd, numpy as np, sys, os
from lesion_categories import LESION_CATEGORY, CATEGORY_ORDER

OUT = os.path.join(RESULTS, "recurrence")
os.makedirs(OUT, exist_ok=True)
big = pd.read_csv(os.path.join(RESULTS, "hits", "all_screens_hits.csv.gz"))
big = big[~big["Gene"].isin(CONTROLS)].copy()   # F6: apply the declared control list

TOPN = TOP_N                # from settings.yaml
for metric, col, asc in (("cca", "cca_rank", True), ("dbf", "dbf_rank", True)):
    top = (big.sort_values([col, "Gene"]).groupby("screen", group_keys=False).head(TOPN)
              [["screen", "Gene", col]].copy())
    top["lesion_category"] = top["screen"].map(LESION_CATEGORY)
    assert top["lesion_category"].notna().all(), "unmapped screen"

    per_gene = (top.groupby("Gene")
                   .agg(n_screens=("screen", "nunique"),
                        screens=("screen", lambda s: ";".join(sorted(s))),
                        categories=("lesion_category", lambda s: ";".join(sorted(set(s)))))
                   .reset_index().sort_values(["n_screens", "Gene"], ascending=[False, True]))
    per_gene.to_csv("%s/A5_%s_recurrence_per_gene.csv" % (OUT, metric), index=False)

    rec = per_gene[per_gene["n_screens"] >= 2]
    print("=== %s: top %d per screen" % (metric.upper(), TOPN))
    print("   genes in >=1 screen : %d" % len(per_gene))
    print("   genes in >=2 screens: %d" % len(rec))
    print("   max recurrence      : %d screens" % per_gene["n_screens"].max())
    print("   most recurrent      : %s" % ", ".join(
        "%s(%d)" % (r.Gene, r.n_screens) for r in rec.head(8).itertuples()))

    # one row per (gene, category) it was found in, restricted to recurrent genes
    long = top[top["Gene"].isin(rec["Gene"])].merge(
        per_gene[["Gene", "n_screens"]], on="Gene")
    box = long[["Gene", "lesion_category", "n_screens"]].drop_duplicates()
    box.to_csv("%s/A5_%s_box_input.csv" % (OUT, metric), index=False)
    print("   by category (genes, median recurrence):")
    for c in CATEGORY_ORDER:
        g = box[box["lesion_category"] == c]
        print("      %-28s n=%3d  median %.1f  max %d" %
              (c, len(g), g["n_screens"].median() if len(g) else np.nan,
               g["n_screens"].max() if len(g) else 0))
    print()
