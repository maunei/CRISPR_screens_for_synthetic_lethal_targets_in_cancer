"""E1 - the paper's named synthetic-lethal claims, checked in our own output.

The paper names four interactions and devotes a figure to each. This asks one narrow question
of each: in our independently computed screen output, where does the named partner rank?

It is a check of the screen evidence only. The paper supports each claim with clonogenic
assays, immunoblots and in vivo work that no reanalysis of read counts can speak to.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS, out, need, TOP_N)
import pandas as pd, numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__))
A = os.path.dirname(HERE)

# The figure reference is per GENE, not per claim: the paper names all four APC/C
# subunits as top hits in Table 1 and Figure 1A, but only UBE2C and UBE2S are carried
# into the validation of Figure 6. Citing Figure 6 for ANAPC7 and ANAPC15 sends a reader
# to a figure they do not appear in. (Checked against the paper, 15 Dec 2026.)
CLAIMS = [
    ("ARID1A loss -> GFPT1",         "ARID1A", [("GFPT1",   "Fig 2, S6")]),
    ("STK11 loss -> MARK2",          "STK11",  [("MARK2",   "Fig 3, S7")]),
    ("FBXW7 loss -> PKMYT1",         "FBXW7",  [("PKMYT1",  "Fig 4, 5")]),
    ("CCNE1 amplification -> APC/C", "CCNE1",  [("UBE2C",   "Table 1, Fig 1A, Fig 6"),
                                                ("UBE2S",   "Table 1, Fig 1A, Fig 6"),
                                                ("ANAPC7",  "Table 1, Fig 1A"),
                                                ("ANAPC15", "Table 1, Fig 1A")]),
]

big = pd.read_csv(os.path.join(RESULTS, "hits", "all_screens_hits.csv.gz"))
n_per = big.groupby("screen").size()
# Each metric has its own finite population: CCNE1 carries 17,607 CCA scores against
# 18,043 delta scores, so one shared denominator misstates both ranks.
_n_cca = big[big["Score"].notna()].groupby("screen").size()
_n_dbf = big[big["delta_BAGEL2"].notna()].groupby("screen").size()

rows = []
print("=== the paper's named claims in our isogenic screens")
print("   %-34s %-9s %9s %9s %11s" % ("claim / gene", "screen", "CCA rank", "dBF rank", "of n genes"))
for claim, screen, genes in CLAIMS:
    for g, fig in genes:
        d = big[(big.screen == screen) & (big.Gene == g)]
        if len(d) > 1:
            raise SystemExit("FATAL: %s/%s appears %d times in the hit table" % (screen, g, len(d)))
        if d.empty:
            print("   %-34s %-9s %9s %9s %11s" % (claim if g == genes[0] else "", screen, "absent", "absent", n_per.get(screen, 0)))
            rows.append(dict(claim=claim, screen=screen, gene=g, cca_rank=np.nan, dbf_rank=np.nan,
                             n_genes=int(n_per.get(screen, 0)), figure=fig, found=False))
            continue
        r = d.iloc[0]
        label = ("%s / %s" % (claim.split(" -> ")[0], g)) if len(genes) > 1 else claim
        print("   %-34s %-9s %9.0f %9.0f %11d" % (label, screen, r.cca_rank, r.dbf_rank, n_per[screen]))
        rows.append(dict(claim=claim, screen=screen, gene=g, cca_rank=float(r.cca_rank),
                         dbf_rank=float(r.dbf_rank), cca_score=float(r.Score),
                         delta_BAGEL2=float(r.delta_BAGEL2),
                         n_cca=int(_n_cca.get(screen, 0)), n_dbf=int(_n_dbf.get(screen, 0)),
                         n_genes=int(n_per[screen]), figure=fig, found=True))
out = pd.DataFrame(rows)
OUTDIR = os.path.join(RESULTS, "claim_check")   # not HERE: steps/ is code, not output (review F07)
os.makedirs(OUTDIR, exist_ok=True)
out.to_csv(os.path.join(OUTDIR, "E1_named_claims.csv"), index=False)

# FBXW7 is the claim here, not PKMYT1. The paper's second line of evidence for
# FBXW7 loss -> PKMYT1 is a chemogenomic screen in COL-hTERT cells treated with the
# PKMYT1 inhibitor RP-6175 (p. 12, Fig. 4A): FBXW7 comes out as a hit, so losing
# FBXW7 sensitises cells to PKMYT1 inactivation. This step used to look up PKMYT1,
# the drug's own target, whose depletion in its own inhibitor's screen says little
# about the interaction, and reported its fdr_synth = 0.048 as the claim's support.
# FBXW7 is rank 8 at fdr_synth = 2.5e-07. The three genes below FBXW7 in the list are the
# other genes the authors label in Figure 4A itself (LCMT1, PTPA, TIPRL), checked against
# the figure. WEE1 used to sit here as "the figure's positive control": it appears nowhere
# in the paper, in that figure or in its text, so the label was ours and wrong.
print("\n=== the chemogenomic screen (C), the paper's second line of evidence for FBXW7 -> PKMYT1")
cg = []
cca_f = os.path.join(RESULTS, "chemogenomic", "cca", "CG1.cca.tsv")
dz_f = os.path.join(RESULTS, "chemogenomic", "drugz", "drugz_colhtert.txt")
ROLE = [("FBXW7",  "the claim: loss sensitises to the drug"),
        ("PKMYT1", "the drug's own target, for contrast"),
        ("LCMT1",  "labelled in the paper's Figure 4A"),
        ("PTPA",   "labelled in the paper's Figure 4A"),
        ("TIPRL",  "labelled in the paper's Figure 4A")]

cca = pd.read_csv(cca_f, sep="\t", usecols=["Gene", "Score"])
cca["rank"] = cca["Score"].rank(ascending=False, method="min")
dz = pd.read_csv(dz_f, sep="\t")
dz["rank"] = dz["normZ"].rank(ascending=True, method="min")   # synthetic lethal = most negative

# `if len(h):` skipped a missing gene silently, and the assert below accepted FBXW7 in
# EITHER source: deleting only its DrugZ row left the CCA row and the step exited 0.
# Every expected partner is verified present in the deposit and in media-1/media-4, so a
# missing one here is always a pipeline fault, never an untested gene - unlike step 12,
# where DepMap genuinely lacks ~1,100 TKOv3 symbols. SystemExit rather than assert, so the
# gate survives python -O.
_problems = []
for _g, _ in ROLE:
    for _src, _col, _lab in ((cca, "Gene", "CCA"), (dz, "GENE", "DrugZ")):
        _n = int((_src[_col] == _g).sum())
        if _n != 1:
            _problems.append("%s appears %d times in the %s table (expected exactly 1)"
                             % (_g, _n, _lab))
if _problems:
    raise SystemExit("FATAL: " + "; ".join(_problems))

for gene, role in ROLE:
    h = cca[cca.Gene == gene]
    if len(h):
        print("   CCA     %-7s rank %5.0f of %d   Score %.4f   [%s]"
              % (gene, h["rank"].iloc[0], len(cca), h["Score"].iloc[0], role))
        cg.append(dict(metric="CCA", gene=gene, role=role, rank=float(h["rank"].iloc[0]),
                       n=len(cca), value=float(h["Score"].iloc[0]), fdr_synth=float("nan")))
    h = dz[dz.GENE == gene]
    if len(h):
        print("   DrugZ   %-7s rank %5.0f of %d   normZ %.4f   fdr_synth %.3g   [%s]"
              % (gene, h["rank"].iloc[0], len(dz), h["normZ"].iloc[0], h["fdr_synth"].iloc[0], role))
        cg.append(dict(metric="DrugZ", gene=gene, role=role, rank=float(h["rank"].iloc[0]),
                       n=len(dz), value=float(h["normZ"].iloc[0]), fdr_synth=float(h["fdr_synth"].iloc[0])))
_need = {(m, g) for g, _ in ROLE for m in ("CCA", "DrugZ")}
_have = {(r["metric"], r["gene"]) for r in cg}
if _need - _have:
    raise SystemExit("FATAL: missing from the chemogenomic outputs: %s"
                     % ", ".join("%s/%s" % x for x in sorted(_need - _have)))
for _r in cg:
    if not np.isfinite(_r["value"]) or not np.isfinite(_r["rank"]):
        raise SystemExit("FATAL: %s/%s has a non-finite value or rank" % (_r["metric"], _r["gene"]))
    if _r["metric"] == "DrugZ" and not (0.0 <= _r["fdr_synth"] <= 1.0):
        raise SystemExit("FATAL: %s fdr_synth %.4g outside [0, 1]" % (_r["gene"], _r["fdr_synth"]))
pd.DataFrame(cg).to_csv(os.path.join(OUTDIR, "E1_chemogenomic_screen.csv"), index=False)

print("\n=== summary")
got = out[out.found]
print("   %d of %d named partners present in the screen they belong to" % (len(got), len(out)))
if len(got) != len(out):
    raise SystemExit("FATAL: %d named partner(s) absent from their own screen: %s"
                     % (len(out) - len(got),
                        ", ".join("%s/%s" % (r.screen, r.gene) for r in
                                  out[~out.found].itertuples())))
print("   CCA rank: best %.0f, worst %.0f, median %.0f"
      % (got.cca_rank.min(), got.cca_rank.max(), got.cca_rank.median()))
print("   all within the top %d by CCA: %s" % (TOP_N, bool((got.cca_rank <= TOP_N).all())))
print("   all within the top %d by dBAGEL2: %s" % (TOP_N, bool((got.dbf_rank <= TOP_N).all())))
