"""A6 - distribution of median log2 fold change by gene class.  Figure S5D.

Legend: "Density plots showing the distributions of median log2 fold-change values for the
top 20 SL hits, all essential genes, all non-essential genes, and the remainder of all genes
across screens."

Classes, in the legend's order:
  top 20 SL hits  - the 20 best-ranked genes of that screen by CCA score. CCA is used, not
                    delta-BAGEL2, because CCA is the paper's primary metric, is deterministic,
                    and does not place non-targeting controls among its top hits
                    (see A5_recurrence/CONTROL_GUIDE_ARTEFACT.md).
  essential       - CEGv2 core essentials, as shipped with BAGEL2
  non-essential   - NEGv1, likewise
  remainder       - every other gene

Fold change is taken from the TEST arm, each arm being computed against its own T0, and
reduced to one value per gene by the median over its sgRNAs. The three non-targeting control
labels are excluded from every class.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    CONTROLS, out, need)
import pandas as pd, numpy as np, os, sys
from lesion_categories import LESION_CATEGORY

OUT = os.path.join(RESULTS, "densities")
os.makedirs(OUT, exist_ok=True)
# TOOLS comes from settings.sh via _paths
CTRL = set(CONTROLS)        # from settings.yaml, not a second copy

ess = set(pd.read_csv("%s/bagel/CEGv2.txt" % TOOLS, sep="\t")["GENE"])
non = set(pd.read_csv("%s/bagel/NEGv1.txt" % TOOLS, sep="\t")["GENE"])
print("   CEGv2 %d genes, NEGv1 %d genes" % (len(ess), len(non)))

hits = pd.read_csv(os.path.join(RESULTS, "hits", "all_screens_hits.csv.gz"))
hits = hits[~hits["Gene"].isin(CTRL)]

rows = []
for screen in sorted(LESION_CATEGORY):
    fc = pd.read_csv(os.path.join(RESULTS, "isogenic", screen, "bagel2", "test.foldchange"), sep="\t")
    val = fc.columns[2:]
    g = fc.groupby("GENE")[list(val)].median().median(axis=1).rename("median_log2fc")
    g = g[~g.index.isin(CTRL)]

    top20 = set(hits[hits.screen == screen].nsmallest(20, "cca_rank")["Gene"])  # 20 is Figure S5D's own class, not TOP_N
    cls = pd.Series("remainder", index=g.index)
    cls[g.index.isin(non)] = "non-essential"
    cls[g.index.isin(ess)] = "essential"
    cls[g.index.isin(top20)] = "top 20 SL hits"

    # gene_class is exclusive, so an essential gene that is also a top-20 hit leaves the
    # essential density. Figure S5D's legend reads "the top 20 SL hits, ALL essential genes,
    # ALL non-essential genes, and the remainder", which is inclusive. Both are kept: the
    # exclusive label for the four-way split, and membership flags so the inclusive
    # densities the legend describes can be drawn. (Review F14, 15 Dec 2026.)
    d = pd.DataFrame({"gene": g.index, "median_log2fc": g.values, "gene_class": cls.values,
                      "is_essential": g.index.isin(ess), "is_non_essential": g.index.isin(non),
                      "is_top20": g.index.isin(top20)})
    d["screen"] = screen
    d["lesion_category"] = LESION_CATEGORY[screen]
    rows.append(d)

all_d = pd.concat(rows, ignore_index=True)
all_d.to_csv("%s/A6_median_log2fc_by_class.csv.gz" % OUT, index=False, compression={"method": "gzip", "mtime": 0})

print("\n=== pooled across the 15 screens")
print("   %-16s %8s %9s %9s %9s" % ("class", "n", "median", "q25", "q75"))
for c in ("top 20 SL hits", "essential", "non-essential", "remainder"):
    s = all_d[all_d.gene_class == c]["median_log2fc"]
    print("   %-16s %8d %9.3f %9.3f %9.3f" % (c, len(s), s.median(), s.quantile(.25), s.quantile(.75)))

print("\n=== per screen (exclusive gene_class; the inclusive is_* flags are in the saved table), median log2FC of each class")
piv = all_d.pivot_table(index="screen", columns="gene_class", values="median_log2fc", aggfunc="median")
print(piv[["top 20 SL hits", "essential", "non-essential", "remainder"]].round(3).to_string())

sep = piv["non-essential"] - piv["essential"]
print("\n   essential-vs-nonessential separation: median %.3f, min %.3f (%s)"
      % (sep.median(), sep.min(), sep.idxmin()))

print("\n=== inclusive classes, as Figure S5D's legend defines them")
for lab, sel in (("all essential", all_d.is_essential), ("all non-essential", all_d.is_non_essential),
                 ("top 20 SL hits", all_d.is_top20), ("remainder", ~(all_d.is_essential | all_d.is_non_essential | all_d.is_top20))):
    s = all_d.loc[sel, "median_log2fc"]
    print("   %-18s n=%6d  median %+.3f" % (lab, len(s), s.median()))
overlap = int((all_d.is_top20 & (all_d.is_essential | all_d.is_non_essential)).sum())
print("   top-20 hits that are also essential or non-essential: %d" % overlap)
print("   (these leave the essential/non-essential densities under the exclusive labelling)")

# Each screen must really have contributed 20 distinct top-20 genes; the exclusive/inclusive
# distinction itself is now stated in the per-screen heading above, and the overlap count is
# already printed.
_gcol = "Gene" if "Gene" in all_d.columns else ("gene" if "gene" in all_d.columns else None)
if _gcol is None:
    raise SystemExit("FATAL: no gene column in the densities table; columns are %s"
                     % list(all_d.columns))
_per = all_d[all_d.is_top20].groupby("screen")[_gcol].nunique()
_bad = _per[_per != 20]
if len(_bad):
    raise SystemExit("FATAL: %d screen(s) did not contribute 20 distinct top-20 genes: %s"
                     % (len(_bad), _bad.to_dict()))
print("   every screen contributed exactly 20 distinct top-20 genes")
