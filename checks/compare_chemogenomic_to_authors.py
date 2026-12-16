import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "steps"))   # _paths lives in steps/, not checks/
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    BAGEL_SEED, TOP_N, CONTROLS, out, need)
#!/usr/bin/env python3
"""C1/C2 against media-4, plus a check that the P1 gene-symbol repair worked."""
import pandas as pd, numpy as np
from scipy import stats
C = os.path.join(RESULTS, "chemogenomic")
th = pd.read_excel(os.path.join(AUTHORS, "media-4.xlsx"))
dz = pd.read_csv(C + "/drugz/drugz_colhtert.txt", sep="\t")
cc = pd.read_csv(C + "/cca/cca_files/CG1.cca.tsv.full.do_not_use", sep="\t", low_memory=False)

jobs = [("DrugZ normZ", dz[["GENE", "normZ"]].rename(columns={"GENE": "Gene", "normZ": "ours"}),
         th[["Gene", "normZ"]].rename(columns={"normZ": "theirs"})),
        ("DrugZ sumZ",  dz[["GENE", "sumZ"]].rename(columns={"GENE": "Gene", "sumZ": "ours"}),
         th[["Gene", "sumZ (additive inverse)"]]
           .rename(columns={"sumZ (additive inverse)": "theirs"})
           # the authors publish the additive inverse, so negate before any error is
           # computed; comparing raw values of opposite sign is meaningless (F12)
           .assign(theirs=lambda d: -d["theirs"])),
        ("CCA score",   cc[["Gene", "Score"]].rename(columns={"Score": "ours"}),
         th[["Gene", "CCA Score"]].rename(columns={"CCA Score": "theirs"}))]
METRICS = {}
for lab, a, b in jobs:
    m = a.merge(b, on="Gene")
    x = m["ours"].to_numpy(float); y = m["theirs"].to_numpy(float)
    ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    d = x - y
    _r, _maxd = stats.pearsonr(x, y)[0], float(np.abs(d).max())
    METRICS[lab] = dict(n=len(x), r=_r, maxd=_maxd)
    print("%-12s n=%5d  r=%.6f  rho=%.6f  mean %+.5f  sd %.5f  max|d| %.5f"
          % (lab, len(x), _r, stats.spearmanr(x, y)[0],
             d.mean(), d.std(), _maxd))

print("\n=== P1 symbol repair: genes the deposit stored as dates")
for g in ("DEC1", "MARC1", "MARC2"):
    o = cc.loc[cc["Gene"] == g, "Score"]; t = th.loc[th["Gene"] == g, "CCA Score"]
    print("   %-7s ours %-10s theirs %-10s %s" % (g,
        ("%.4f" % o.iloc[0]) if len(o) else "ABSENT", ("%.4f" % t.iloc[0]) if len(t) else "ABSENT",
        "match" if len(o) and len(t) and abs(o.iloc[0] - t.iloc[0]) < 1e-9 else ""))

print("\n=== strongest DrugZ hits, ours beside theirs")
mm = dz[["GENE", "normZ"]].rename(columns={"GENE": "Gene", "normZ": "ours"}).merge(
     th[["Gene", "normZ"]].rename(columns={"normZ": "theirs"}), on="Gene")
for _, r in mm.nsmallest(10, "ours").iterrows():
    print("   %-10s ours %8.3f   theirs %8.3f" % (r["Gene"], r["ours"], r["theirs"]))

# Until now this check printed its diagnostics and always exited 0, so the downstream job
# could not tell agreement from disagreement - the same fail-open class as the isogenic
# check and the linter.
#
# The thresholds come from the observed run, not from taste:
#   CCA score   max|d| 0.00000  -> required exact; CCA is deterministic given the inputs
#                                  and reproduces the authors' table to the last decimal
#   DrugZ normZ max|d| 0.02000  -> tolerated; the authors publish normZ rounded, and
#   DrugZ sumZ  max|d| 0.05000     DrugZ's own row-order sensitivity moves normZ by about
#                                  0.02. Both maxima are exactly one rounding unit, which
#                                  is what rounding looks like and not a disagreement.
LIMITS = {"CCA score":   dict(min_r=0.9999999, max_d=1e-9),
          "DrugZ normZ": dict(min_r=0.9999,    max_d=0.05),
          "DrugZ sumZ":  dict(min_r=0.9999,    max_d=0.10)}
problems = []
for _lab, _lim in LIMITS.items():
    _m = METRICS.get(_lab)
    if _m is None:
        problems.append("%s was never compared" % _lab); continue
    if not _m["n"]:
        problems.append("%s compared 0 genes" % _lab); continue
    if not np.isfinite(_m["r"]) or _m["r"] < _lim["min_r"]:
        problems.append("%s r=%.7f below %.7f" % (_lab, _m["r"], _lim["min_r"]))
    if not np.isfinite(_m["maxd"]) or _m["maxd"] > _lim["max_d"]:
        problems.append("%s max|d|=%.3g exceeds its limit of %.3g"
                        % (_lab, _m["maxd"], _lim["max_d"]))
for _lab in METRICS:
    if _lab not in LIMITS:
        problems.append("%s has no declared limit" % _lab)
if problems:
    print("\nFAIL: " + "; ".join(problems))
    raise SystemExit(1)
print("\nOK: all %d chemogenomic comparisons within their declared limits" % len(LIMITS))
