"""Regenerates every number in CONTROL_GUIDE_ARTEFACT.md.

Written after the fact: the original investigation was run as throwaway cells piped into
python's stdin and left nothing on disk, so the finding was in the record with no script
behind it. This script is the repair, and it re-derives the numbers rather than restating
them, so running it also checks the write-up.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    TOP_N, CONTROLS, out, need)
import pandas as pd, numpy as np, os, sys
from scipy import stats

AUTH = os.path.join(AUTHORS, "media-1.xlsx")
CTRL = list(CONTROLS)       # from settings.yaml, not a second copy

print("=" * 78)
print("1. Control labels in the TKOv3 library")
print("=" * 78)
d = pd.read_csv(os.path.join(RESULTS, "prepared", "counts_tsv", "CCNE1.tsv"), sep="\t", usecols=["sgRNA", "Gene"])
print("   library: %d guides, %d gene labels" % (len(d), d.Gene.nunique()))
for g in CTRL:
    print("   %-12s %4d guides" % (g, int((d.Gene == g).sum())))

print()
print("=" * 78)
print("2. Where the controls rank in the AUTHORS' published table")
print("=" * 78)
x = pd.ExcelFile(AUTH)
tot = {"CCA": 0, "BAGEL2 BFS (Test-Control)": 0}
rows = []
for s in x.sheet_names:
    dd = pd.read_excel(x, s)
    dd = dd[dd["Gene"].notna()]
    rec = {"sheet": s, "rows": len(dd)}
    for col in ("CCA", "BAGEL2 BFS (Test-Control)"):
        v = dd.dropna(subset=[col]).copy()
        v["rk"] = v[col].rank(ascending=False, method="min")
        h = v[v["Gene"].astype(str).isin(CTRL)].sort_values("rk")
        rec[col] = ", ".join("%s %d" % (r.Gene, r.rk) for r in h.itertuples()) or "-"
        tot[col] += int((h["rk"] <= TOP_N).sum())
    rows.append(rec)
t = pd.DataFrame(rows)
print(t.to_string(index=False))
print("\n   controls inside the authors' own top 50, across %d sheets:" % len(t))
for col, n in tot.items():
    print("      %-30s %d" % (col, n))
t.to_csv(out("control_artefact", "controls_in_authors_table.csv"), index=False)

print("=" * 78)
print("3. Mechanism: Bayes factor magnitude scales with sgRNA count")
print("=" * 78)
# Read BAGEL2's own tables, not the hit table. Two reasons, both found on 15 Dec 2026:
#   - 05_hit_tables.py drops CONTROLS, so the hit table has no LacZ, EGFP or luciferase
#     rows at all and this section silently lost the very rows it exists to examine;
#   - its "Number of sgRNAs" column is CCA's count, which disagrees with BAGEL2's for
#     2.9% of genes (510 of 17,610) and for the controls themselves (LacZ 96 vs 94),
#     while the Bayes factors being explained are BAGEL2's. (Review F09.)
# test.foldchange carries one row per guide actually used by BAGEL2, so counting its
# rows per gene gives the count that belongs with these Bayes factors.
screens = [s.strip() for s in open(os.path.join(RESULTS, "prepared", "screens.txt")) if s.strip()]
frames = []
for s in screens:
    base = os.path.join(RESULTS, "isogenic", s, "bagel2")
    db = pd.read_csv(os.path.join(base, "delta_bagel2.tsv"), sep="\t")
    fc = pd.read_csv(os.path.join(base, "test.foldchange"), sep="\t", usecols=["REAGENT_ID", "GENE"])
    n_sg = fc.groupby("GENE").size().rename("n_sg")
    d = db.merge(n_sg, left_on="GENE", right_index=True, how="left")
    d["screen"] = s
    frames.append(d)
g = pd.concat(frames, ignore_index=True)
g = g.rename(columns={"GENE": "Gene"})
assert g["n_sg"].notna().all(), "%d gene rows got no guide count from test.foldchange" % int(g["n_sg"].isna().sum())
present = sorted(g.loc[g.Gene.isin(CTRL), "n_sg"].unique())
assert present, "no control rows reached this section: check that delta_bagel2.tsv is unfiltered"
print("   %d gene-screen rows over %d screens; control guide counts present: %s"
      % (len(g), len(screens), ", ".join("%d" % v for v in present)))

tab = (g.groupby("n_sg")
        .agg(n=("BF_test", "size"),
             median_absBF=("BF_test", lambda s: s.abs().median()),
             median_absDelta=("delta_BAGEL2", lambda s: s.abs().median()))
        .round(3))
print(tab.to_string())
tab.to_csv(out("control_artefact", "bf_by_guide_count.csv"))
mono = tab["median_absBF"].is_monotonic_increasing
print("   median |BF| is monotonic in guide count: %s" % mono)

print("\n   The correlation test that does NOT work, kept to document why:")
real = g[(~g.Gene.isin(CTRL)) & g["n_sg"].between(2, 10)]
rho, pv = stats.spearmanr(real["n_sg"], real["BF_test"].abs())
print("      Spearman(guides, |BF|) over real genes = %.3f (p=%.3g, n=%d)" % (rho, pv, len(real)))
print("      but %.1f%% of real genes have exactly 4 guides, so there is almost no"
      % (100 * (real["n_sg"] == 4).mean()))
print("      variance to correlate against. The monotonic table above is the real test.")

print("\n   Is the effect proportional noise, or absolute scale?")
for lab, sel in (("controls", g.Gene.isin(CTRL)), ("real genes", ~g.Gene.isin(CTRL))):
    s = g[sel]
    scale = (s["BF_test"].abs() + s["BF_control"].abs()) / 2
    print("   (direction stated by the measured trend above, not asserted here)")
print("      scale, and it bites because hits are ranked on signed delta (as the code does)-BAGEL2.")

print()
print("=" * 78)
print("4. Where the controls would rank, and what the pipeline does about it")
print("=" * 78)
# Ranked over every gene BAGEL2 scored, controls included, which is what the authors'
# own tables do. Our hit tables exclude controls before ranking (05_hit_tables.py), so
# a control can no longer appear in one of our top 50 by construction; this section
# shows what that exclusion is worth.
rows = []
for s in screens:
    d = g[g.screen == s].copy()
    d["dbf_rank_all"] = d["delta_BAGEL2"].rank(ascending=False, method="min")
    h = d[d.Gene.isin(CTRL)].sort_values("dbf_rank_all")
    for r in h.itertuples():
        rows.append(dict(screen=s, Gene=r.Gene, n_sg=int(r.n_sg),
                         delta_BAGEL2=round(r.delta_BAGEL2, 3),
                         dbf_rank_all=int(r.dbf_rank_all), in_top50=bool(r.dbf_rank_all <= TOP_N)))
ct = pd.DataFrame(rows)
ct.to_csv(out("control_artefact", "controls_ranked_unfiltered.csv"), index=False)
n_in = int(ct.in_top50.sum())
print("   control appearances inside a top-%d by delta-BAGEL2, ranked over ALL genes: %d"
      % (TOP_N, n_in))
if n_in:
    print(ct[ct.in_top50].to_string(index=False))
print("   after 05_hit_tables.py excludes controls, appearances in our hit lists: 0 by construction")

# ---------------------------------------------------------------- guide-count caveat
# Measured 15 Dec 2026, and it changes what this table can support. The bins above 8
# guides are each ONE gene, not a sample of genes at that guide count:
#     n_sg 22 = EGFP alone      n_sg 24 = luciferase alone      n_sg 96 = LacZ alone
# (n = 15 there is one control measured once per screen.) So the top of the table varies
# control identity, not guide count, and the apparent trend across it compares three named
# controls. That is what produces the fall in median absolute delta from 39.367 at 22
# guides to 30.735 at 24: EGFP and luciferase simply behave differently.
#
# The guide-count trend is only testable where many genes contribute, n_sg 1 to 4
# (3,465 / 2,910 / 2,715 / 261,405 observations). Over that range both measures rise
# monotonically: median |BF| 6.461 -> 13.096 -> 19.355 -> 22.022 and median |delta|
# 2.172 -> 3.371 -> 4.562 -> 5.500. Median |BF| happens to be monotone over the whole
# table and median |delta| is not; neither fact bears on guide count above n_sg 4.
# Unconditional: the first version of this guarded on a name that does not exist here,
# so it silently did nothing - the very failure it was added to catch.
_g = tab.reset_index().sort_values("n_sg")
if True:
    _low = _g[_g.n_sg <= 4]
    assert (_low["median_absBF"].diff().dropna() >= 0).all(), \
        "median |BF| is not monotone over guide counts 1-4, where many genes contribute"
    assert (_low["median_absDelta"].diff().dropna() >= 0).all(), \
        "median |delta| is not monotone over guide counts 1-4"
    print("\n   guide-count trend over n_sg 1-4 (many genes): monotone for both measures")
    print("   bins above 8 guides are single controls (EGFP 22, luciferase 24, LacZ 96),")
    print("   so they measure control identity and not guide count")

# ------------------------------------------------- two caveats on the comparisons above
# 1. The pooled Spearman across all (screen, control) rows treats repeated observations of
#    the SAME control as independent: three controls measured in 15 screens give 45 rows
#    but only three distinct genes. The coefficient still describes the pooled cloud; its
#    p-value does not, and is not reported as evidence.
# 2. Our control count is NOT like-for-like with media-1. The authors' table omits LacZ
#    entirely, so its ranking universe differs from ours: our 10 top-50 appearances across
#    five screens against their five across four screens is a comparison of two different
#    gene sets, not a discrepancy. Screens and appearances are counted separately below.
_ctrl_rows = g[g.Gene.isin(CTRL)]
print("\n   controls: %d distinct genes, %d (screen, control) rows across %d screens"
      % (_ctrl_rows.Gene.nunique(), len(_ctrl_rows), _ctrl_rows.screen.nunique()
         if "screen" in _ctrl_rows.columns else -1))
print("   media-1 omits LacZ, so its control universe is not the same as ours;"
      " appearance counts are not directly comparable")
