import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
#!/usr/bin/env python3
"""B2c: concordance between the Chronos results computed on the authors' groups
(B2a) and on the groups derived from their criteria (B2b)."""
import pandas as pd, numpy as np
from scipy import stats
O = os.path.join(RESULTS, "chronos")
A = pd.read_csv(O + "/chronos_authors_groups.csv.gz")
B = pd.read_csv(O + "/chronos_derived_groups.csv.gz")
rows = []
for ctx in A["context"].unique():
    a = A[A["context"] == ctx].set_index("Gene")
    b = B[B["context"] == ctx].set_index("Gene")
    j = a[["median_diff", "p_adj"]].join(b[["median_diff", "p_adj"]], lsuffix="_a", rsuffix="_b", how="inner").dropna()
    if len(j) < 100: continue
    sa = set(j.index[j["p_adj_a"] < 0.05]); sb = set(j.index[j["p_adj_b"] < 0.05])
    rows.append(dict(context=ctx, genes=len(j),
        r_median_diff=round(stats.pearsonr(j["median_diff_a"], j["median_diff_b"])[0], 4),
        sig_authors=len(sa), sig_derived=len(sb), sig_shared=len(sa & sb),
        only_authors=len(sa - sb), only_derived=len(sb - sa),
        jaccard=round(len(sa & sb) / max(len(sa | sb), 1), 3)))
res = pd.DataFrame(rows).sort_values("jaccard")
res.to_csv(O + "/B2c_concordance.csv", index=False)
print(res.to_string(index=False))
print("\n=== genes whose call depends on the grouping (either direction), per context")
chg = []
for ctx in A["context"].unique():
    a = A[A["context"] == ctx].set_index("Gene"); b = B[B["context"] == ctx].set_index("Gene")
    j = a[["p_adj"]].join(b[["p_adj"]], lsuffix="_a", rsuffix="_b", how="inner").dropna()
    flip = j[(j["p_adj_a"] < 0.05) != (j["p_adj_b"] < 0.05)]
    for g, r in flip.iterrows():
        chg.append(dict(context=ctx, Gene=g, p_adj_authors=r["p_adj_a"], p_adj_derived=r["p_adj_b"],
                        called_by="authors_groups" if r["p_adj_a"] < 0.05 else "derived_groups"))
c = pd.DataFrame(chg); c.to_csv(O + "/B2c_genes_sensitive_to_grouping.csv", index=False)
print(c.groupby(["context", "called_by"]).size().to_string())
print("\ntotal genes whose significance flips:", len(c))
