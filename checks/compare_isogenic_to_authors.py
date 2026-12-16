import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "steps"))   # _paths lives in steps/, not checks/
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    BAGEL_SEED, TOP_N, CONTROLS, out, need)
#!/usr/bin/env python3
"""A2/A3 against media-1, every screen, every gene."""
import pandas as pd, numpy as np
from scipy import stats
A = os.path.join(RESULTS, "isogenic")
screens = [s.strip() for s in open(os.path.join(RESULTS, "prepared", "screens.txt")) if s.strip()]
SHEET = {"Chr13q": "Chr13q", "Chr18q": "Chr18q"}
rows, allm = [], []
for s in screens:
    th = pd.read_excel(os.path.join(AUTHORS, "media-1.xlsx"), sheet_name=SHEET.get(s, s))
    db = pd.read_csv("%s/%s/bagel2/delta_bagel2.tsv" % (A, s), sep="\t")
    cc = pd.read_csv("%s/%s/cca/cca_files/%s.cca.tsv.full.do_not_use" % (A, s, s), sep="\t", low_memory=False)
    # COVERAGE BEFORE THE JOIN. Both merges are inner, so a gene missing from our output
    # simply leaves the comparison: truncating both CCA files to 17,001 rows removed 610
    # genes and the check still reported exit 0, 50/50, max error 8.999e-18. Coverage has
    # to be measured against the authors' own gene list before anything is joined away.
    _th_genes = set(th["Gene"].dropna())
    r_cov = dict(n_authors=len(_th_genes),
                 missing_from_dbf=len(_th_genes - set(db["GENE"].dropna())),
                 missing_from_cca=len(_th_genes - set(cc["Gene"].dropna())),
                 dbf_keys_unique=bool(db["GENE"].is_unique),
                 cca_keys_unique=bool(cc["Gene"].is_unique))
    _miss = sorted(_th_genes - set(cc["Gene"].dropna()))[:5]
    if _miss:
        print("   %s: %d published gene(s) absent from our CCA table, e.g. %s"
              % (s, r_cov["missing_from_cca"], ", ".join(_miss)))

    m = (th.merge(db[["GENE", "delta_BAGEL2"]], left_on="Gene", right_on="GENE")
           .merge(cc[["Gene", "Score"]], on="Gene"))
    m["screen"] = s
    allm.append(m[["screen", "Gene", "Score", "CCA", "delta_BAGEL2", "BAGEL2 BFS (Test-Control)"]])
    r = dict(screen=s, n=len(m), **r_cov)
    for ours, theirs, tag in (("Score", "CCA", "cca"), ("delta_BAGEL2", "BAGEL2 BFS (Test-Control)", "dbf")):
        a = m[ours].to_numpy(float); b = m[theirs].to_numpy(float)
        ok = np.isfinite(a) & np.isfinite(b); x, y = a[ok], b[ok]
        r["%s_r" % tag]   = stats.pearsonr(x, y)[0]
        r["%s_rho" % tag] = stats.spearmanr(x, y)[0]
        r["%s_maxd" % tag] = float(np.abs(x - y).max())
    # The all-gene Pearson r is near 1 by construction: CCA subtracts 10,000 from every
    # gene with negative median test depletion, so the correlation measures that gap and
    # read 1.000000 for all 15 screens while MAX_CONTROL_RATIO was wrong and single-gene
    # errors reached 2.27. Test the genes that carry signal, and the hit list itself.
    a = m["Score"].to_numpy(float); b = m["CCA"].to_numpy(float)
    fin = np.isfinite(a) & np.isfinite(b)
    # The reference mask comes from the AUTHORS' scores alone. Masking on ours too let a
    # corrupted score escape the test: pushing one below -100 removed it from the subset,
    # and a CCNE1 score wrong by 10,000.741 still reported exact reproduction.
    pos = fin & (b > -100)
    r["cca_n_nonfinite"] = int((~fin).sum())
    r["cca_maxd_all"] = float(np.abs(a[fin] - b[fin]).max()) if fin.any() else float("nan")
    r["cca_n_pos"]  = int(pos.sum())
    r["cca_r_pos"]  = stats.pearsonr(a[pos], b[pos])[0]
    r["cca_maxd_pos"] = float(np.abs(a[pos] - b[pos]).max())
    r["cca_top_overlap"] = len(set(th.sort_values("CCA", ascending=False).head(TOP_N)["Gene"])
                               & set(cc.sort_values("Score", ascending=False).head(TOP_N)["Gene"]))
    rows.append(r)
res = pd.DataFrame(rows)
res.to_csv(A + "/comparison_to_media1.csv", index=False)
pd.concat(allm).to_csv(A + "/per_gene_ours_vs_theirs.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
print("%-8s %6s | %-9s %-9s %-8s | %-9s %-9s %-8s" % ("screen","n","CCA r","CCA rho","CCA max","dBF r","dBF rho","dBF max"))
for _, r in res.iterrows():
    print("%-8s %6d | %9.6f %9.6f %8.3f | %9.6f %9.6f %8.2f" %
          (r["screen"], r["n"], r["cca_r"], r["cca_rho"], r["cca_maxd"], r["dbf_r"], r["dbf_rho"], r["dbf_maxd"]))
print("\nmedian across screens:  CCA r=%.6f   dBAGEL2 r=%.6f" % (res["cca_r"].median(), res["dbf_r"].median()))
print("\n=== the paper's named hits, our rank by CCA score in their own screen")
CLAIMS = [("ARID1A","GFPT1"),("STK11","MARK2"),("FBXW7","PKMYT1"),
          ("CCNE1","UBE2C"),("CCNE1","UBE2S"),("CCNE1","ANAPC7"),("CCNE1","ANAPC15")]
big = pd.concat(allm)
for scr, gene in CLAIMS:
    d = big[big["screen"] == scr].sort_values("Score", ascending=False).reset_index(drop=True)
    hit = d.index[d["Gene"] == gene]
    if len(hit) == 0: print("   %-7s %-8s not found" % (scr, gene)); continue
    i = int(hit[0]); row = d.loc[i]
    tr = (d.sort_values("CCA", ascending=False).reset_index(drop=True)["Gene"] == gene).idxmax() + 1
    print("   %-7s %-8s ours rank %5d/%d (score %7.4f)   theirs rank %5d (score %7.4f)"
          % (scr, gene, i + 1, len(d), row["Score"], tr, row["CCA"]))

# Fail loudly. Without this the script printed a perfect all-gene correlation and exited
# 0 on scores that missed up to 12 of the authors' top 50 per screen.
# NaN fails none of these comparisons, so test for it explicitly.
# The BAGEL2 side had no failure criterion at all. The threshold is derived, not
# chosen: BAGEL2 seeds itself from the clock and the authors publish no seed, so
# agreement with them is bounded below by seed noise. Measured on this tree, our
# own seed 42 vs seed 99 gives Pearson 0.905478 on CCNE1 (the least determined
# screen) and a median of 0.998151; agreement with the authors is 0.915418 and
# 0.998359 - at or just above our own seed-to-seed ceiling on every screen. A gate
# tighter than seed noise would fail on correct data, so the floor sits just below
# the measured worst case. See results/seed_stability/A1_seed_stability.csv and
# steps/18_seed_stability.py.
DBF_FLOOR = 0.90
bad = res[(res.missing_from_cca > 0) | (res.missing_from_dbf > 0)   # truncation
          | (~res.cca_keys_unique) | (~res.dbf_keys_unique)         # duplicate keys
          | (~np.isfinite(res.dbf_r)) | (res.dbf_r < DBF_FLOOR)
          | (~np.isfinite(res.cca_r_pos)) | (res.cca_r_pos < 0.9999)
          | (~np.isfinite(res.cca_maxd_pos)) | (res.cca_maxd_pos > 1e-6)
          | (res.cca_maxd_all > 1e-6)          # every published row, not just the subset
          | (res.cca_n_nonfinite > 0)          # a dropped row is a failure, not an exemption
          | (res.cca_top_overlap < TOP_N)]
print("\n%-8s %7s %10s %12s %8s" % ("screen", "n_pos", "r_pos", "max|d|_pos", "top%d" % TOP_N))
for _, r in res.iterrows():
    print("%-8s %7d %10.6f %12.3e %5d/%d"
          % (r["screen"], r["cca_n_pos"], r["cca_r_pos"], r["cca_maxd_pos"],
             r["cca_top_overlap"], TOP_N))
if len(bad):
    print("\nFAIL: %d screen(s) disagree with media-1 on the genes that carry signal:" % len(bad))
    print(bad[["screen", "cca_r_pos", "cca_maxd_pos", "cca_top_overlap"]].to_string(index=False))
    raise SystemExit(1)
print("\nOK: all %d screens reproduce media-1 exactly on positive-depletion genes and top-%d hits"
      % (len(res), TOP_N))
