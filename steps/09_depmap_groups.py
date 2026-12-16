import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
#!/usr/bin/env python3
"""B1: rebuild the DepMap test/control groups from the criteria published in
Supplementary Table 2 (media-3), and compare against the authors' own lists.

Criteria are transcribed per context from media-3. Two things the published text
does not pin down, recorded as deviations:
  (a) The third test criterion is an OncoKB classification: "oncogenic mutation
      categorized as loss-of-function (LOF), likely LOF, switch-of-function (SOF), or
      likely SOF by OncoKB" (media-3, near-identical wording (U2AF1 explicitly also includes GOF and likely GOF) in every mutation-based sheet).
      OncoKB is not in the DepMap 24Q2 public files and `LikelyLoF` is used in its place,
      which covers truncating variants and flags no missense variant at all.

      This cannot be closed with the public data, and substituting a missense
      pathogenicity predictor makes it worse. AlphaMissense (`AMClass`) was tried:
      KEAP1 improves markedly (Jaccard 0.410 -> 0.780, 16 of 39 shared lines -> 32) but
      CDK12 collapses from an exact match to 0.455, SF3B1 halves to 0.333, and DNMT3A,
      KMT2D and FBXW7 all fall; mean Jaccard across 14 contexts drops 0.829 -> 0.745.
      The reason is that the criterion is a FUNCTIONAL classification (LOF/SOF), not a
      pathogenicity prediction. For a tumour suppressor like KEAP1 pathogenic missense
      usually is loss-of-function and the two coincide; for CDK12 and SF3B1 many
      pathogenic missense variants are not classified LOF or SOF by OncoKB, so the
      predictor over-recruits. AlphaMissense is therefore not used.

      Consequence: test groups are under-called wherever the authors admitted OncoKB
      missense LOF/SOF calls, worst at KEAP1 (16 of their 39 lines).

      Checked against OncoKB itself on 15 Dec 2026, and the annotation does NOT close it.
      Of the 25 KEAP1 variants carried by the 23 lines we do not call, exactly one (R135L,
      in NCIH1915) is curated by OncoKB as loss-of-function. The other 24 are uncurated;
      OncoKB returns "has not specifically been reviewed ... biological significance is
      unknown" with Oncogenicity "Unknown Oncogenic Effect" (checked on G462W). OncoKB
      infers effects by rule only for truncating variants, deletions and hotspots, so a
      licensed token would return Unknown for these too - the licence was never the
      obstacle.

      So the published criterion ("truncating OR hotspot OR oncogenic mutation categorized
      as LOF/likely LOF/SOF/likely SOF by OncoKB") does not admit 22 of the authors' own
      KEAP1 test lines: not truncating, not hotspots, not DepMap LikelyLoF, and Unknown to
      OncoKB. There is an unstated step in their classification. This is a finding about the
      paper's reproducibility, not a gap in this workflow, and no amount of access closes
      it; only the authors can say what the additional rule was.
  (b) "No copy number alterations" is not defined. A neutral band is taken from
      the authors' own threshold language (half ploidy 0.58, 2x ploidy 1.58).
  (c) The criteria never say that only CRISPR-screened lines are eligible, but the
      authors' group totals (940-1096) match the 1150 lines in CRISPRGeneEffect,
      not the 1788 with copy number or the 1959 in Model.csv. Restricting to lines
      with Chronos data is therefore applied: a line that was never screened has
      no dependency score to compare.
"""
import os, pandas as pd, numpy as np
D = DEPMAP
OUT = os.path.join(RESULTS, "depmap_groups"); os.makedirs(OUT, exist_ok=True)

# context -> (gene tested, allele-frequency threshold, cnv rule, use_mutations)
CFG = {
 "CCNE1":  ("CCNE1",  None, (">", 2.32), False),
 "FBXW7":  ("FBXW7",  0.45, None,        True),
 "CDK12":  ("CDK12",  0.45, ("<", 0.05), True),
 "ARID1A": ("ARID1A", 0.90, ("<", 0.05), True),
 "KMT2D":  ("KMT2D",  0.45, ("<", 0.05), True),
 "DNMT3A": ("DNMT3A", 0.45, ("<", 0.05), True),
 "TET2":   ("TET2",   0.45, ("<", 0.05), True),
 "KEAP1":  ("KEAP1",  0.90, ("<", 0.05), True),
 "STK11":  ("STK11",  0.45, ("<", 0.05), True),
 "IDH1":   ("IDH1",   0.45, ("<", 0.05), True),
 "SF3B1":  ("SF3B1",  0.45, ("<", 0.05), True),
 "U2AF1":  ("U2AF1",  0.45, (">", 1.58), True),
 # Arm-level loss is HEMIZYGOUS: a line whose SMAD4 or RB1 copy number is near zero has
 # lost the gene outright and is not modelling 18q/13q arm loss. The floor is this
 # workflow's own deletion threshold, 0.05, used by every gene-level context above - so
 # below it a line is a deletion, not an arm-level event, by our own convention. Without
 # the floor, 18 of our 25 extra Chr18q test lines (median SMAD4 CN 0.0015) and 4 of 6 for
 # Chr13q were deletions admitted as arm-level loss.
 # The UPPER bound stays at 0.58 deliberately. The authors' own test lines reach 0.6902
 # (SMAD4) and 0.6993 (RB1), so widening to match would recover 32 and 16 of their lines -
 # but tuning our threshold to their membership would make these groups no longer an
 # independent check of it. The divergence is reported instead.
 "Chr18q": ("SMAD4",  None, ("range", 0.05, 0.58), False),
 "Chr13q": ("RB1",    None, ("range", 0.05, 0.58), False),
}
NEUTRAL = (0.58, 1.58)          # deviation (b)
TRUNC = ("stop_gained", "frameshift_variant", "splice_acceptor_variant",
         "splice_donor_variant", "start_lost")
GENES = sorted({g for g, *_ in CFG.values()})

print("reading mutations for %d genes ..." % len(GENES))
cols = ["ModelID", "HugoSymbol", "AF", "VariantInfo", "Hotspot", "LikelyLoF"]
mut = pd.concat([c[c["HugoSymbol"].isin(GENES)] for c in
                 pd.read_csv(D + "/OmicsSomaticMutations.csv", usecols=cols,
                             chunksize=400000, low_memory=False)], ignore_index=True)
mut["AF"] = pd.to_numeric(mut["AF"], errors="coerce")
mut["is_trunc"] = mut["VariantInfo"].fillna("").str.contains("|".join(TRUNC))
mut["is_hot"]   = mut["Hotspot"].fillna(False).astype(bool)
mut["is_lof"]   = mut["LikelyLoF"].fillna(False).astype(bool)
# AlphaMissense. The authors used OncoKB oncogenicity, which is not in the public DepMap
# files; LikelyLoF alone was substituted at first and flags no missense variant, so 23 of
# the authors' 39 KEAP1 test lines - all high-allele-frequency missense - were lost.
# AMClass recovers 16 of those 23. It is a model prediction where OncoKB is curated, so
# the two are not equivalent; see deviation (a).
print("  mutation rows in those genes:", len(mut))

print("reading copy number ...")
hdr = pd.read_csv(D + "/OmicsCNGene.csv", nrows=0).columns
cnmap = {g: c for g in GENES for c in hdr if c.split(" (")[0] == g}
cn = pd.read_csv(D + "/OmicsCNGene.csv", usecols=[hdr[0]] + list(cnmap.values()))
cn = cn.rename(columns={hdr[0]: "ModelID", **{v: k for k, v in cnmap.items()}})
screened = set(pd.read_csv(D + "/CRISPRGeneEffect.csv", usecols=[0]).iloc[:, 0])   # deviation (c)
names = pd.read_csv(D + "/Model.csv", usecols=["ModelID", "StrippedCellLineName"])
id2name = dict(zip(names["ModelID"], names["StrippedCellLineName"].astype(str)))
cn = cn[cn["ModelID"].isin(screened)]
mut = mut[mut["ModelID"].isin(screened)]
print("  restricted to %d CRISPR-screened lines" % len(screened))
print("  models with CN after restriction: %d" % len(cn))

rows, detail, membership = [], [], []
for ctx, (gene, af, cnv, use_mut) in CFG.items():
    th = pd.read_excel(os.path.join(AUTHORS, "media-3.xlsx"), sheet_name=ctx)
    th_test = set(th["Test"].dropna().astype(str)); th_ctrl = set(th["Control"].dropna().astype(str))
    g_cn = cn[["ModelID", gene]].dropna() if gene in cn else pd.DataFrame(columns=["ModelID", gene])
    cnv_hit = set()
    if cnv:
        if cnv[0] == "range":
            _, lo, hi = cnv
            cnv_hit = set(g_cn.loc[(g_cn[gene] >= lo) & (g_cn[gene] < hi), "ModelID"])
        else:
            op, thr = cnv
            cnv_hit = set(g_cn.loc[g_cn[gene] < thr, "ModelID"] if op == "<"
                          else g_cn.loc[g_cn[gene] > thr, "ModelID"])
    mut_hit = set()
    if use_mut and af is not None:
        m = mut[(mut["HugoSymbol"] == gene) & (mut["AF"] > af)]
        mut_hit = set(m.loc[m["is_trunc"] | m["is_hot"] | m["is_lof"], "ModelID"])
    test = mut_hit | cnv_hit
    any_mut = set(mut.loc[mut["HugoSymbol"] == gene, "ModelID"])
    neutral = set(g_cn.loc[g_cn[gene].between(*NEUTRAL), "ModelID"])
    ctrl = neutral - any_mut - test
    ours_test_n = {id2name.get(m, m) for m in test}
    ours_ctrl_n = {id2name.get(m, m) for m in ctrl}
    shared_t = ours_test_n & th_test; only_us_t = ours_test_n - th_test; only_th_t = th_test - ours_test_n
    shared_c = ours_ctrl_n & th_ctrl
    rows.append(dict(context=ctx, gene=gene,
                     ours_test=len(test), theirs_test=len(th_test), test_shared=len(shared_t),
                     test_only_ours=len(only_us_t), test_only_theirs=len(only_th_t),
                     test_jaccard=round(len(shared_t) / max(len(ours_test_n | th_test), 1), 3),
                     ours_control=len(ctrl), theirs_control=len(th_ctrl), control_shared=len(shared_c)))
    # Persist the actual membership of both groups, after the screened-line filter.
    # Until 15 Dec 2026 only the SIZES were written, so step 10 could not use these
    # groups and patched the authors' instead (review finding F02): the "derived"
    # comparison was therefore our test sets against the authors' controls.
    for m in sorted(test): membership.append(dict(context=ctx, ModelID=m, group="TEST"))
    for m in sorted(ctrl): membership.append(dict(context=ctx, ModelID=m, group="CONTROL"))
    for n in sorted(only_us_t): detail.append(dict(context=ctx, cell_line=n, status="test_only_ours"))
    for n in sorted(only_th_t): detail.append(dict(context=ctx, cell_line=n, status="test_only_theirs"))
    print("  %-7s test: ours %4d theirs %4d shared %4d (only ours %3d, only theirs %3d) J=%.2f | control shared %4d/%4d"
          % (ctx, len(test), len(th_test), len(shared_t), len(only_us_t), len(only_th_t),
             len(shared_t) / max(len(ours_test_n | th_test), 1), len(shared_c), len(th_ctrl)))

res = pd.DataFrame(rows); res.to_csv(OUT + "/group_size_comparison.csv", index=False)
pd.DataFrame(detail).to_csv(OUT + "/discordant_cell_lines.csv", index=False)
pd.DataFrame(membership).to_csv(OUT + "/derived_groups_membership.csv", index=False)
print("\nwrote", OUT)

# AlphaMissense (AMClass) was read from the ~1 GB OmicsSomaticMutations.csv and never
# used - the docstring already says AlphaMissense is not used. Removed. (Review r3.)
