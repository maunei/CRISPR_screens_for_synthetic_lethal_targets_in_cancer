import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
#!/usr/bin/env python3
"""Stage P for the two chemical-genetic screens (long format, so they are pivoted).
P1 applies here: the COL-hTERT file is the one with date-corrupted gene symbols."""
import datetime, hashlib, os
import pandas as pd

SRC  = COUNTS
OUT  = os.path.join(RESULTS, "prepared")
TSV, CCA = OUT + "/counts_tsv", OUT + "/cca_inputs"
DATE_FIX = {(12, 1): "DEC1", (3, 1): "MARC1", (3, 2): "MARC2"}
log = []
def say(m): print(m); log.append(m)

def repair(series, tag):
    seen, n = {}, 0
    def f(v):
        nonlocal n
        if isinstance(v, (pd.Timestamp, datetime.datetime, datetime.date)):
            k = (v.month, v.day)
            if k not in DATE_FIX: raise SystemExit("P1: unmapped date %r in %s" % (v, tag))
            n += 1; seen[str(v)[:10]] = DATE_FIX[k]; return DATE_FIX[k]
        return v
    out = series.map(f)
    say("P1  %-22s repaired %d cells  %s" % (tag, n, seen if seen else ""))
    return out

JOBS = [
 dict(tag="COLhTERT", sub="PKMYT1i chemical genetic screen_readcounts",
      fn="PKMYT1i_COLhTERT_sgRNA_readcounts.xlsx", screen="CG1", cell="COLhTERT",
      ren={"COL-hTERT.Cas9.dPAC T0":           ("DMSO","WT","0","T0"),
           "COL-hTERT.Cas9.dPAC DMSO T18A":    ("DMSO","WT","0","T18A"),
           "COL-hTERT.Cas9.dPAC DMSO T18B":    ("DMSO","WT","0","T18B"),
           "COL-hTERT.Cas9.dPAC PKMYT1i T18A": ("PKMYT1i","WT","0","T18A"),
           "COL-hTERT.Cas9.dPAC PKMYT1i T18B": ("PKMYT1i","WT","0","T18B")},
      pairs={"T18A":"T18A","T18B":"T18B"}),
 dict(tag="BE_FBXW7", sub="PKMYT1i FBXW7 base editing screen_readcounts",
      fn="PKMYT1i_DLD1_FNLS_FBXW7_sgRNA_readcounts.xlsx", screen="BE1", cell="DLD1.FNLS.CBE3",
      ren={"DLD-1 FNLS CBE3 DMSO T0":          ("DMSO","WT","0","T0"),
           "DLD-1 FNLS CBE3 DMSO T18A":        ("DMSO","WT","0","T18A"),
           "DLD-1 FNLS CBE3 DMSO T18B":        ("DMSO","WT","0","T18B"),
           "DLD-1 FNLS CBE3 DMSO T18C":        ("DMSO","WT","0","T18C"),
           "DLD-1 FNLS CBE3 lunresertib T18A": ("lunresertib","WT","0","T18A"),
           "DLD-1 FNLS CBE3 lunresertib T18B": ("lunresertib","WT","0","T18B"),
           "DLD-1 FNLS CBE3 lunresertib T18C": ("lunresertib","WT","0","T18C")},
      pairs={"T18A":"T18A","T18B":"T18B","T18C":"T18C"}),
]
for j in JOBS:
    d = pd.read_excel("%s/%s/%s" % (SRC, j["sub"], j["fn"]))
    d["Gene"] = repair(d["Gene"], j["tag"])
    # aggfunc="first" silently picks one row of a duplicate and ignores missing cells -
    # the same failure mode as an aggregating pivot in step 15.
    _k = ["sgRNA", "Gene", "Sample ID"]
    _dp = d[d.duplicated(_k, keep=False)]
    if len(_dp):
        raise SystemExit("FATAL: %s has %d duplicate (sgRNA, Gene, Sample ID) row(s)"
                         % (j["fn"], len(_dp)))
    w = d.pivot(index=["sgRNA", "Gene"], columns="Sample ID", values="readcounts")
    if w.isna().any().any():
        raise SystemExit("FATAL: %s has %d missing (guide, sample) cell(s)"
                         % (j["fn"], int(w.isna().sum().sum())))
    w = w.reset_index()
    # DrugZ is sensitive to input row order: reversing the rows moved normZ by up to 0.02
    # on 3,524 of 18,043 genes (no FDR membership changed, FBXW7 stayed rank 8). The order
    # came from pivot_table's sorted keys, which is deterministic but incidental. Pin it
    # explicitly so the input is reproducible by construction rather than by accident.
    w = w.sort_values(["sgRNA", "Gene"], kind="mergesort").reset_index(drop=True)
    w.columns.name = None
    names = {}
    for orig, (cond, lesion, clone, tp) in j["ren"].items():
        names[orig] = "_".join([j["screen"], "TKOv3" if j["tag"]=="COLhTERT" else "FBXW7tiling",
                                j["cell"], cond, lesion, clone, tp])
    w = w.rename(columns=names)[["sgRNA","Gene"] + list(names.values())]
    w.to_csv("%s/%s.tsv" % (TSV, j["tag"]), sep="\t", index=False, lineterminator="\n")
    w.to_csv("%s/%s.txt" % (CCA, j["screen"]), sep="\t", index=False, lineterminator="\n")
    # paired chemogenomic repmap: TEST rows name the CTRL replicate they pair with
    t0 = [v for k, v in names.items() if v.endswith("_T0")][0]
    with open("%s/%s.repmap" % (CCA, j["screen"]), "w", newline="") as f:
        f.write("Replicate\tSample\tT0\tControl_Pair\n")
        for orig, (cond, lesion, clone, tp) in j["ren"].items():
            n = names[orig]
            if tp == "T0":
                f.write("%s\tCTRL\t%s\t\n" % (n, n))
            elif cond == "DMSO":
                f.write("%s\tCTRL\t%s\t\n" % (n, t0))
            else:
                ctrl = [names[o] for o, (c, l, cl, t) in j["ren"].items() if c == "DMSO" and t == tp][0]
                f.write("%s\tTEST\t%s\t%s\n" % (n, t0, ctrl))
    say("P2/P3 %-22s %6d guides %5d genes %d samples" % (j["tag"], len(w), w["Gene"].nunique(), len(names)))
open(OUT + "/prepare_chemogenomic.log", "w").write("\n".join(log) + "\n")
