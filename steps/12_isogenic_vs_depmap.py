"""B3 - isogenic screens against DepMap dependency.  Figure 1B.

Joins, per gene per driver context, our isogenic delta-BAGEL2 (A2, the seed declared in settings.yaml) and CCA score (A3)
against the DepMap Chronos test-minus-control median difference computed on the AUTHORS' cell
line groups (B2a), which is the comparison the paper's Figure 1B makes.

SRSF2 has no DepMap arm (no lesion-positive lines), so 14 contexts are compared, not 15.

The paper's own point is that the two systems agree only partly. Reproducing that discordance
is the result. Nothing here is computed as a pass/fail.

Non-targeting controls (LacZ, EGFP, luciferase) are excluded: see
../A5_recurrence/CONTROL_GUIDE_ARTEFACT.md.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    CONTROLS, out, need)
import pandas as pd, numpy as np, os, sys
from scipy import stats
from lesion_categories import LESION_CATEGORY, CATEGORY_ORDER

OUT = os.path.join(RESULTS, "depmap_compare")
os.makedirs(OUT, exist_ok=True)
CTRL = set(CONTROLS)        # from settings.yaml, not a second copy

iso = pd.read_csv(os.path.join(RESULTS, "hits", "all_screens_hits.csv.gz"))
iso = iso[~iso["Gene"].isin(CONTROLS)].copy()   # F6
iso = iso[~iso["Gene"].isin(CTRL)][
    ["screen", "Gene", "Score", "cca_rank", "delta_BAGEL2", "dbf_rank"]].rename(
    columns={"screen": "context", "Score": "cca_score"})

dep = pd.read_csv(os.path.join(RESULTS, "chronos", "chronos_authors_groups.csv.gz"))
dep = dep[dep["grouping"] == "authors_groups"][
    ["context", "Gene", "median_diff", "p", "p_adj", "n_test", "n_control"]].rename(
    columns={"median_diff": "delta_chronos", "p": "p_raw"})

# The candidate set is "each context's top 20 CCA hits", which is a property of the
# ISOGENIC ranking alone. Selecting it after an inner join with DepMap silently promoted
# rank-21 genes wherever a top-20 gene was absent from DepMap - Chr13q CXorf56 was
# replaced by MAP2K7, DNMT3A C7orf26 by ZNF609. Freeze the table first, then LEFT join,
# so a gene DepMap does not test is visible as untested instead of being swapped out.
assert not iso.duplicated(["context", "Gene"]).any(), "isogenic table has duplicate context/gene keys"
assert not dep.duplicated(["context", "Gene"]).any(), "DepMap table has duplicate context/gene keys"
_ctxs = sorted(set(iso.context) & set(dep.context))
cand = (iso[iso.context.isin(_ctxs)]
        .sort_values(["context", "cca_rank"])
        .groupby("context", group_keys=False).head(20)
        .copy())
q = cand.merge(dep, on=["context", "Gene"], how="left")
assert len(q) == len(cand), "the left join duplicated candidate rows"
_missing = q[q.p_raw.isna()]
print("=== frozen candidate set: %d contexts x 20 = %d genes; %d not tested by DepMap"
      % (len(_ctxs), len(q), len(_missing)))
if len(_missing):
    for _, _r in _missing.iterrows():
        print("   untested in DepMap: %-8s %s (CCA rank %d)" % (_r.context, _r.Gene, _r.cca_rank))

m = iso.merge(dep, on=["context", "Gene"], how="inner")
m["lesion_category"] = m["context"].map(LESION_CATEGORY)
m.to_csv("%s/B3_isogenic_vs_depmap.csv.gz" % OUT, index=False, compression={"method": "gzip", "mtime": 0})

print("=== contexts compared: %d  (SRSF2 absent from DepMap as expected: %s)"
      % (m.context.nunique(), "SRSF2" not in set(m.context)))
print("   genes per context: median %d" % m.groupby("context").size().median())

print("\n=== per context: do the two systems agree?")
print("   %-8s %6s %10s %10s %10s %8s" % ("context", "genes", "r(CCA)", "r(dBF)", "rho(dBF)", "n_test"))
rows = []
for c in sorted(m.context.unique()):
    d = m[m.context == c]
    # finite pairs only. Step 05 now coalesces gene names, so the hit table carries
    # genes BAGEL2 scored and CCA did not; their cca_score is NaN and an unmasked
    # pearsonr returned NaN for every context (14 of 14 blank). delta_BAGEL2 is
    # present on those rows, which is why only the CCA column went blank.
    ok_cca = np.isfinite(d.cca_score) & np.isfinite(d.delta_chronos)
    ok_dbf = np.isfinite(d.delta_BAGEL2) & np.isfinite(d.delta_chronos)
    assert ok_cca.sum() > 1000, "only %d finite CCA/Chronos pairs for %s" % (int(ok_cca.sum()), c)
    r_cca = stats.pearsonr(d.cca_score[ok_cca], d.delta_chronos[ok_cca])[0]
    # CCA subtracts 10,000 from genes with negative median test depletion, so a correlation
    # over all genes is dominated by that binary step rather than by the scores. Report the
    # genes that carry signal as well.
    ok_pos = ok_cca & (d.cca_score > -100)
    r_cca_pos = (stats.pearsonr(d.cca_score[ok_pos], d.delta_chronos[ok_pos])[0]
                 if ok_pos.sum() > 100 else float("nan"))
    r_dbf = stats.pearsonr(d.delta_BAGEL2[ok_dbf], d.delta_chronos[ok_dbf])[0]
    rho = stats.spearmanr(d.delta_BAGEL2[ok_dbf], d.delta_chronos[ok_dbf])[0]
    rows.append(dict(context=c, lesion_category=LESION_CATEGORY[c], genes=len(d), genes_with_cca=int(ok_cca.sum()),
                     r_cca_chronos=r_cca, r_cca_chronos_pos=r_cca_pos, r_dbf_chronos=r_dbf, rho_dbf_chronos=rho,
                     n_test=int(d.n_test.iloc[0])))
    print("   %-8s %6d %10.4f %10.4f %10.4f %8d" % (c, len(d), r_cca, r_dbf, rho, d.n_test.iloc[0]))
summ = pd.DataFrame(rows)
summ.to_csv("%s/B3_per_context_agreement.csv" % OUT, index=False)
print("\n   median r(CCA, Chronos)  = %.4f" % summ.r_cca_chronos.median())
print("   median r(dBF, Chronos)  = %.4f" % summ.r_dbf_chronos.median())

print("\n=== the paper's claim: isogenic hits often absent from DepMap")
print("   of each context's top 20 CCA hits, how many are DepMap-significant (p_adj<0.05")
print("   and depleted in the test group)?")
hit_rows = []
for c in sorted(m.context.unique()):
    d = q[q.context == c]          # the frozen candidates, not a post-join top-20
    conf = d[(d.p_adj < 0.05) & (d.delta_chronos < 0)]
    hit_rows.append(dict(context=c, lesion_category=LESION_CATEGORY[c],
                         top20=len(d), depmap_confirmed=len(conf),
                         genes=";".join(sorted(conf.Gene))))
    print("   %-8s %2d / %2d   %s" % (c, len(conf), len(d), ", ".join(sorted(conf.Gene)) or "-"))
h = pd.DataFrame(hit_rows)
h.to_csv("%s/B3_top20_depmap_confirmation.csv" % OUT, index=False)
print("\n   total %d of %d top-CCA hits confirmed in DepMap (%.0f%%)"
      % (h.depmap_confirmed.sum(), h.top20.sum(), 100 * h.depmap_confirmed.sum() / h.top20.sum()))
print("\n   by lesion category:")
for cat in CATEGORY_ORDER:
    g = h[h.lesion_category == cat]
    if len(g):
        print("      %-28s %2d / %2d" % (cat, g.depmap_confirmed.sum(), g.top20.sum()))

# --- the same question under a correction matched to it ----------------------------
# p_adj above is Benjamini-Hochberg across ~17,900 genes. The question asked of it
# concerns 20 genes per context, so the genome-wide correction penalises a targeted
# NOTE: the paper's Methods say BH was applied "across all genes", so the genome-wide
# scope IS the method under reproduction and the primary number is 3 of 280. The two
# narrower scopes below are our own sensitivity analysis, not corrections:
# 3 of 280 genome-wide against 6 pooled and 10 of 280
# under the authors' groups. No named partner of the paper's is among the extra seven;
# an earlier version of this comment claimed 8 of 280 "including STK11:MARK2", which
# came from a separate run on the DERIVED groups and conflated the two. Under the
# authors' groups MARK2 reaches padj_within_query = 0.138 and is not confirmed.
# BH is applied to the RAW p-values here. An earlier version of this block re-adjusted
# p_adj, which is meaningless - adjusting an adjustment - and gave 1 of 280; the
# assertion below is what caught it., 15 Dec 2026.)
from statsmodels.stats.multitest import multipletests
_rows = []
for _ctx, _g in q.groupby("context"):
    _top = _g.copy()
    # A gene DepMap does not test has no p-value; it stays in the candidate table, labelled
    # untested, and is left out of the adjustment rather than counted as a non-finding.
    _ok = _top["p_raw"].notna()
    _top["padj_within_query"] = float("nan")
    _top.loc[_ok, "padj_within_query"] = multipletests(_top.loc[_ok, "p_raw"], method="fdr_bh")[1]
    _rows.append(_top)
_q = pd.concat(_rows, ignore_index=True)
# Three scopes, reported side by side. This follows from
# separately: BH at 5% inside each of 14 groups of 20 does NOT bound the FDR of the
# pooled list of 280. If all 280 were null, fourteen independent BH procedures give
# roughly a 51% chance of at least one false discovery, against 5% for pooled BH. The
# within-context scope answers "for THIS driver, which of its 20 confirm?"; the pooled
# scope answers the cross-driver question that the headline number actually asks.
_q["padj_pooled"] = float("nan")
_okp = _q["p_raw"].notna()
_q.loc[_okp, "padj_pooled"] = multipletests(_q.loc[_okp, "p_raw"], method="fdr_bh")[1]
_gw = int(((_q.p_adj < 0.05) & (_q.delta_chronos < 0)).sum())
_lq = int(((_q.padj_within_query < 0.05) & (_q.delta_chronos < 0)).sum())
_pl = int(((_q.padj_pooled < 0.05) & (_q.delta_chronos < 0)).sum())
# Written only once all three scopes are present. It used to be saved before the pooled
# column was computed, so the file on disk lacked padj_pooled while the printed summary
# reported it.
for _c in ("p_raw", "p_adj", "padj_within_query", "padj_pooled"):
    assert _c in _q.columns, "%s missing from the scope table before saving" % _c
_q.to_csv("%s/B3_top20_both_fdr_scopes.csv" % OUT, index=False)
print("\n=== multiple-testing scope, same %d queried genes" % len(_q))
print("   genome-wide BH   (m ~ 17,900): %d confirmed   <- the authors'"
      " stated method: BH across all genes, per context (Methods, DepMap section)" % _gw)
print("   pooled over the 280 queried : %d confirmed   %s"
      % (_pl, ", ".join("%s:%s" % (r.context, r.Gene) for r in
         _q[(_q.padj_pooled < 0.05) & (_q.delta_chronos < 0)]
         .sort_values(["context", "Gene"]).itertuples())))
print("   BH within each context's 20 : %d confirmed   %s"
      % (_lq, ", ".join("%s:%s" % (r.context, r.Gene) for r in
                        _q[(_q.padj_within_query < 0.05) & (_q.delta_chronos < 0)].itertuples())))
# The earlier assertion here was `_lq >= _gw`, which the round-3 review showed is not a
# sound invariant - a narrower BH can legitimately confirm fewer. Test instead the property
# that was actually meant: that BH ran on RAW p-values, not on already-adjusted ones.
# Checking raw provenance BY KEY against step 10's own output. The inequality tests below
# cannot do it: setting p_raw := p_adj passes "p_raw <= p_adj" by equality, and a second BH
# over those inputs still satisfies both bounds, so a doubly-adjusted column would pass.
# WHAT THIS CHECK DOES AND DOES NOT COVER. It re-reads step 10's output and compares by
# key, so it catches any substitution or re-adjustment of the raw column INSIDE this step:
# verified by setting p_raw := p_adj, which fails with max difference 0.981. It CANNOT
# detect corruption of chronos_authors_groups.csv.gz itself, because p_raw is read from
# that same file - perturbing a queried gene's p there moves both sides together and the
# comparison stays at 0 (tested: ARID1A/GFPT1). Integrity of the upstream file is the job
# of its own provenance record, not of this assertion.
_src = pd.read_csv(os.path.join(RESULTS, "chronos", "chronos_authors_groups.csv.gz"))
_src = _src[_src["grouping"] == "authors_groups"][["context", "Gene", "p"]]
_chk = _q[["context", "Gene", "p_raw"]].merge(_src, on=["context", "Gene"], how="left")
_both = _chk["p_raw"].notna() & _chk["p"].notna()
assert _both.sum() > 0, "no queried pair could be matched back to step 10's output"
assert (_chk.loc[_both, "p_raw"] - _chk.loc[_both, "p"]).abs().max() < 1e-12, (
    "p_raw does not match step 10's nominal p by key: max difference %.3g"
    % float((_chk.loc[_both, "p_raw"] - _chk.loc[_both, "p"]).abs().max()))
assert int(_chk["p_raw"].notna().sum()) == int(_both.sum()), (
    "%d queried pairs carry a p_raw with no counterpart upstream"
    % int(_chk["p_raw"].notna().sum() - _both.sum()))
print("   raw p-values verified against step 10 by key: %d pairs, max difference %.3g"
      % (int(_both.sum()), float((_chk.loc[_both, "p_raw"] - _chk.loc[_both, "p"]).abs().max())))

_fin = _q["p_raw"].notna() & _q["p_adj"].notna()
assert (_q.loc[_fin, "p_raw"] <= _q.loc[_fin, "p_adj"] + 1e-12).all(), \
    "p_raw exceeds p_adj: the 'raw' column is already adjusted"
assert (_q.loc[_fin, "padj_within_query"] >= _q.loc[_fin, "p_raw"] - 1e-12).all(), \
    "an adjusted p is below its raw p"
assert (_q.loc[_fin, "padj_within_query"] <= 20 * _q.loc[_fin, "p_raw"] + 1e-12).all(), \
    "adjusted p exceeds n/rank times the raw p: BH was applied over the wrong set size"
