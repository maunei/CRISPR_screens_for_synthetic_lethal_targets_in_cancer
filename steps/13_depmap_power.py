"""Is B3's low DepMap confirmation rate biology, or just power?

Each context's DepMap test group is a different size (5 cell lines for CDK12 and IDH1, 213
for Chr18q). A Mann-Whitney test with n_test = 5 against ~1000 controls, Benjamini-Hochberg
corrected across ~17,000 genes, has very little power regardless of effect. If the number of
significant genes tracks n_test, the confirmation rate is largely a power statement and must
not be reported as evidence that isogenic hits are absent from DepMap.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
import pandas as pd, numpy as np, os
from scipy import stats

dep = pd.read_csv(os.path.join(RESULTS, "chronos", "chronos_authors_groups.csv.gz"))
dep = dep[dep.grouping == "authors_groups"]

rows = []
for c in sorted(dep.context.unique()):
    d = dep[dep.context == c]
    rows.append(dict(context=c, n_test=int(d.n_test.iloc[0]), n_control=int(d.n_control.iloc[0]),
                     genes=len(d),
                     sig=int((d.p_adj < 0.05).sum()),
                     sig_depleted=int(((d.p_adj < 0.05) & (d.median_diff < 0)).sum()),
                     min_p=float(d.p.min()), min_padj=float(d.p_adj.min())))
t = pd.DataFrame(rows).sort_values("n_test")
t.to_csv(out("depmap_compare", "B3_power_check.csv"), index=False)
print("=== DepMap significance by test-group size")
print(t.to_string(index=False))

rho, p = stats.spearmanr(t.n_test, t.sig)
print("\n   Spearman(n_test, number of significant genes) = %.3f  p = %.4f" % (rho, p))
rho2, p2 = stats.spearmanr(t.n_test, t.min_padj)
print("   Spearman(n_test, smallest adjusted p)         = %.3f  p = %.4f" % (rho2, p2))

print("\n=== how many contexts could confirm ANYTHING at p_adj<0.05?")
none = t[t.sig == 0]
print("   contexts with zero significant genes genome-wide: %d of %d  -> %s"
      % (len(none), len(t), ", ".join("%s(n=%d)" % (r.context, r.n_test) for r in none.itertuples())))
print("   in those contexts a top hit CANNOT be confirmed, whatever its biology.")

ok = t[t.sig > 0]
print("\n=== restricting the confirmation rate to contexts with any power")
iso = pd.read_csv(os.path.join(RESULTS, "depmap_compare", "B3_isogenic_vs_depmap.csv.gz"))
tot_top, tot_conf = 0, 0
for c in ok.context:
    d = iso[iso.context == c].nsmallest(20, "cca_rank")
    conf = d[(d.p_adj < 0.05) & (d.delta_chronos < 0)]
    tot_top += len(d); tot_conf += len(conf)
    print("   %-8s n_test=%3d  sig genome-wide=%5d  top20 confirmed=%d  %s"
          % (c, int(ok[ok.context == c].n_test.iloc[0]),
             int(ok[ok.context == c].sig.iloc[0]), len(conf), ", ".join(sorted(conf.Gene)) or "-"))
print("\n   %d of %d (%.0f%%) among contexts with any detectable signal"
      % (tot_conf, tot_top, 100 * tot_conf / tot_top if tot_top else 0))
