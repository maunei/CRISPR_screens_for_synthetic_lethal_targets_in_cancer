import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (GZIP, RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
#!/usr/bin/env python3
"""B2a/B2b/B2c: Wilcoxon rank-sum on Chronos gene-effect scores between
lesion-positive and lesion-wild-type groups, Benjamini-Hochberg adjusted.

B2a uses the authors' published groups  -> reproduces media-1
B2b uses the groups derived in B1       -> sensitivity to the classification
B2c compares the two.
Every output names its grouping in the filename and in a `grouping` column.
"""
import os, sys, pandas as pd, numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
D = DEPMAP
OUT = os.path.join(RESULTS, "chronos"); os.makedirs(OUT, exist_ok=True)
M3 = os.path.join(AUTHORS, "media-3.xlsx")

print("loading Chronos matrix ...")
ce = pd.read_csv(D + "/CRISPRGeneEffect.csv")
ce = ce.rename(columns={ce.columns[0]: "ModelID"}).set_index("ModelID")
ce.columns = [c.split(" (")[0] for c in ce.columns]
print("  %d lines x %d genes" % ce.shape)
names = pd.read_csv(D + "/Model.csv", usecols=["ModelID", "StrippedCellLineName"])
name2id = {str(n): i for i, n in zip(names["ModelID"], names["StrippedCellLineName"])}

ours = pd.read_csv(os.path.join(RESULTS, "depmap_groups") + "/discordant_cell_lines.csv")
sizes = pd.read_csv(os.path.join(RESULTS, "depmap_groups") + "/group_size_comparison.csv")
mem = pd.read_csv(os.path.join(RESULTS, "depmap_groups") + "/derived_groups_membership.csv")
contexts = list(sizes["context"])

def test_groups(t_ids, c_ids, tag, ctx):
    t = ce.loc[ce.index.intersection(t_ids)]
    c = ce.loc[ce.index.intersection(c_ids)]
    if len(t) < 3: return None
    res = []
    tv, cv = t.to_numpy(), c.to_numpy()
    for j, g in enumerate(ce.columns):
        a = tv[:, j]; b = cv[:, j]
        a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
        if len(a) < 3 or len(b) < 3: continue
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        res.append((g, float(np.median(a) - np.median(b)), float(np.median(a)), float(np.median(b)), p))
    r = pd.DataFrame(res, columns=["Gene", "median_diff", "median_test", "median_control", "p"])
    r["p_adj"] = multipletests(r["p"], method="fdr_bh")[1]
    r["context"] = ctx; r["grouping"] = tag
    r["n_test"], r["n_control"] = len(t), len(c)
    return r

all_a, all_b = [], []
for ctx in contexts:
    th = pd.read_excel(M3, sheet_name=ctx)
    th_t = [name2id[str(x)] for x in th["Test"].dropna().astype(str) if str(x) in name2id]
    th_c = [name2id[str(x)] for x in th["Control"].dropna().astype(str) if str(x) in name2id]
    ra = test_groups(th_t, th_c, "authors_groups", ctx)
    # ours = theirs minus their-only plus our-only, from B1's discordance list
    d = ours[ours["context"] == ctx]
    only_th = {name2id[n] for n in d.loc[d["status"] == "test_only_theirs", "cell_line"].astype(str) if n in name2id}
    only_us = {name2id[n] for n in d.loc[d["status"] == "test_only_ours", "cell_line"].astype(str) if n in name2id}
    # Use step 09's own group membership, not the authors' groups patched by the
    # discordance list. The patched version kept the authors' control set, so the
    # "derived" comparison tested only the test-side difference (review finding F02).
    mem_c = mem[mem["context"] == ctx]
    our_t = set(mem_c.loc[mem_c["group"] == "TEST", "ModelID"])
    our_c = set(mem_c.loc[mem_c["group"] == "CONTROL", "ModelID"])
    if not our_t or not our_c:
        raise SystemExit("step 09 wrote no membership for %s; re-run 09_depmap_groups.py" % ctx)
    rb = test_groups(sorted(our_t), sorted(our_c), "derived_groups", ctx)
    if ra is not None: all_a.append(ra)
    if rb is not None: all_b.append(rb)
    sa = (ra["p_adj"] < 0.05).sum() if ra is not None else 0
    sb = (rb["p_adj"] < 0.05).sum() if rb is not None else 0
    print("  %-7s authors n=%4d/%4d sig=%5d | derived n=%4d/%4d sig=%5d"
          % (ctx, len(ce.index.intersection(th_t)), len(ce.index.intersection(th_c)), sa,
             len(ce.index.intersection(our_t)), len(ce.index.intersection(our_c)), sb))
A = pd.concat(all_a, ignore_index=True); B = pd.concat(all_b, ignore_index=True)
A.to_csv(OUT + "/chronos_authors_groups.csv.gz", index=False, compression=GZIP)
B.to_csv(OUT + "/chronos_derived_groups.csv.gz", index=False, compression=GZIP)
print("\n=== B2a against media-1 (Median Chronos Score Test-Control)")
for ctx in contexts:
    th = pd.read_excel(os.path.join(AUTHORS, "media-1.xlsx"), sheet_name=ctx)
    col = "Median Chronos Score (Test-Control)"
    if col not in th: continue
    m = th[["Gene", col]].merge(A[A["context"] == ctx][["Gene", "median_diff"]], on="Gene")
    x = m[col].to_numpy(float); y = m["median_diff"].to_numpy(float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 10: print("  %-7s too few" % ctx); continue
    print("  %-7s n=%5d  r=%.6f  max|d|=%.4f" % (ctx, ok.sum(),
          stats.pearsonr(x[ok], y[ok])[0], np.abs(x[ok] - y[ok]).max()))
