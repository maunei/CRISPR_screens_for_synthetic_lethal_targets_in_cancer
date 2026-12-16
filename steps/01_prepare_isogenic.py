import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
#!/usr/bin/env python3
"""Stage P for paper 790 (DCx): P1 symbol repair, P2 count matrices, P3 CCA inputs,
P4 the Chr13q unpaired arm. Writes everything under results/prepared/.
Run with the python of the workflow environment ($PY from settings.sh)."""
import datetime, hashlib, json, os, sys
import pandas as pd

SRC  = COUNTS
OUT  = os.path.join(RESULTS, "prepared")
TSV  = OUT + "/counts_tsv"; CCA = OUT + "/cca_inputs"
for d in (TSV, CCA): os.makedirs(d, exist_ok=True)
log = []
def say(m):
    print(m); log.append(m)

# ---------------------------------------------------------------- P1
# Excel turned three gene symbols into dates at deposition. The mapping is fixed
# by (month, day); the authors' own result table carries the correct symbols.
DATE_FIX = {(12, 1): "DEC1", (3, 1): "MARC1", (3, 2): "MARC2"}
def repair_symbols(df, tag):
    col = df.columns[1]
    fixed = 0; seen = {}
    def f(v):
        nonlocal fixed
        if isinstance(v, (pd.Timestamp, datetime.datetime, datetime.date)):
            key = (v.month, v.day)
            if key in DATE_FIX:
                fixed += 1; seen[str(v)[:10]] = DATE_FIX[key]
                return DATE_FIX[key]
            raise SystemExit("P1: unmapped date-valued gene symbol %r in %s" % (v, tag))
        return v
    df[col] = df[col].map(f)
    if fixed: say("P1  %-28s repaired %d cells: %s" % (tag, fixed, seen))
    return df, fixed

# --------------------------------------------- per-screen test/control mapping
# Direction taken from Supplementary Table 1 (media-2), NOT inferred from headers.
# KEAP1 is inverted: A549 is natively KEAP1-mutant and the engineered clone is an
# exogenous wild-type KEAP1 rescue, so parental is the lesion-positive arm.
# Chr13q: Supp. Table 1 names clone 1.A2 as the screen clone; clone1.H11 has a T0
# and no day-18 sample, so it cannot yield a fold change and is dropped (P4).
SCREENS = {
 "ARID1A": dict(file="ARID1A_BEAS2B",  cell="BEAS2B",                      test_key="ARID1A -/- cloneV9A6",            clone="cloneV9A6"),
 "CCNE1":  dict(file="CCNE1_FT282",    cell="FT282",                       test_key="CCNE1 overexpressing cloneC3",    clone="cloneC3"),
 "CDK12":  dict(file="CDK12_RPE1",     cell="RPE1.hTERT.Cas9.dTP53",       test_key="CDK12 -/- clone4.3",              clone="clone4.3"),
 "Chr13q": dict(file="Chr13q_FT282",   cell="FT282",                       test_key="Chr13q +/- clone1.A2",            clone="clone1.A2",
                drop=["FT282 Chr13q +/- clone1.H11 T0"]),
 "Chr18q": dict(file="Chr18q_RPE1",    cell="RPE1.hTERT.Cas9.dTP53.dPAC",  test_key="Chr18q +/- clone46",              clone="clone46"),
 "DNMT3A": dict(file="DNMT3A_K562",    cell="K562",                        test_key="DNMT3A p.R882H +/- clone16",      clone="clone16"),
 "FBXW7":  dict(file="FBXW7_RPE1",     cell="RPE1.hTERT.Cas9.dTP53.dPAC",  test_key="FBXW7 -/- cloneAK2.9",            clone="cloneAK2.9"),
 "IDH1":   dict(file="IDH1_RPE1",      cell="RPE1.hTERT.Cas9.dTP53.dPAC",  test_key="IDH1 p.R132H -/- cloneHO3.31",    clone="cloneHO3.31"),
 "KEAP1":  dict(file="KEAP1_A549",     cell="A549",                        test_key="parental",                        clone="0",
                control_key="KEAP1 rescue clone4A1", control_clone="clone4A1", inverted=True),
 "KMT2D":  dict(file="KMT2D_BEAS2B",   cell="BEAS2B",                      test_key="KMT2D -/- clone5.32",             clone="clone5.32"),
 "SF3B1":  dict(file="SF3B1_K562",     cell="K562",                        test_key="SF3B1 p.K666N +/- clone6",        clone="clone6"),
 "SRSF2":  dict(file="SRSF2_K562",     cell="K562",                        test_key="SRSF2 p.P95H +/- clone6",         clone="clone6"),
 "STK11":  dict(file="STK11_RPE1",     cell="RPE1.hTERT.Cas9.dTP53.dPAC",  test_key="STK11 -/- cloneT2.19",            clone="cloneT2.19"),
 "TET2":   dict(file="TET2_RPE1",      cell="RPE1.hTERT.Cas9.dTP53.dPAC",  test_key="TET2 -/- cloneHE1.8",             clone="cloneHE1.8"),
 "U2AF1":  dict(file="U2AF1_K562",     cell="K562",                        test_key="U2AF1 p.Q157R +/- clone11",       clone="clone11"),
}

def cca_name(screen, cell, lesion, clone, tp):
    """ScreenID_Library_CellLine_ScreenCondition_CellLineCondition_clone_TtimeReplicate"""
    return "_".join([screen, "TKOv3", cell, screen, lesion, clone, tp])

def classify(col, spec, screen):
    """Return (arm, timepoint) for a deposited column header."""
    tp = col.rsplit(" ", 1)[-1]                       # T0 / T18A / T18B
    body = col.rsplit(" ", 1)[0]
    if spec.get("inverted"):
        arm = "test" if body.endswith("parental") else "control"
    else:
        arm = "control" if body.endswith("parental") else "test"
    return arm, tp

manifest = []
for screen, spec in SCREENS.items():
    src = "%s/Isogenic CRISPR screens_readcounts/%s_sgRNA_readcounts.xlsx" % (SRC, spec["file"])
    d = pd.read_excel(src)
    d, _ = repair_symbols(d, screen)
    sample_cols = [c for c in d.columns[2:]]
    dropped = []
    for c in spec.get("drop", []):
        if c in sample_cols:
            sample_cols.remove(c); dropped.append(c)
    if dropped: say("P4  %-28s dropped unpaired column(s): %s" % (screen, dropped))

    rename, rows = {}, []
    for c in sample_cols:
        arm, tp = classify(c, spec, screen)
        if arm == "test":
            lesion = "d" + screen if not spec.get("inverted") else "d" + screen
            clone  = spec["clone"]
        else:
            lesion = "WT"
            clone  = spec.get("control_clone", "0")
        rename[c] = cca_name(screen, spec["cell"], lesion, clone, tp)
        rows.append((rename[c], arm, tp))
    out = d[[d.columns[0], d.columns[1]] + sample_cols].rename(columns=rename)
    out.columns = ["sgRNA", "Gene"] + [rename[c] for c in sample_cols]

    # P2: plain TSV for BAGEL2
    p_tsv = "%s/%s.tsv" % (TSV, screen)
    out.to_csv(p_tsv, sep="\t", index=False, lineterminator="\n")
    # P3: CCA counts + repmap
    p_cca = "%s/%s.txt" % (CCA, screen)
    out.to_csv(p_cca, sep="\t", index=False, lineterminator="\n")
    t0 = {a: n for n, a, tp in rows if tp == "T0" for a in [a]}
    with open("%s/%s.repmap" % (CCA, screen), "w", newline="") as f:
        f.write("Replicate\tSample\tT0\n")
        for n, arm, tp in rows:
            label = "CTRL" if (tp == "T0" or arm == "control") else "TEST"
            f.write("%s\t%s\t%s\n" % (n, label, t0[arm]))
    h = hashlib.sha256(open(p_tsv, "rb").read()).hexdigest()[:16]
    manifest.append(dict(screen=screen, guides=len(out), genes=int(out["Gene"].nunique()),
                         samples=len(sample_cols), dropped=dropped,
                         inverted=bool(spec.get("inverted")), sha256_16=h,
                         columns={k: v for k, v in rename.items()}))
    say("P2/P3 %-26s %6d guides %5d genes %d samples%s" %
        (screen, len(out), out["Gene"].nunique(), len(sample_cols),
         "   [TEST=parental, inverted]" if spec.get("inverted") else ""))

json.dump(manifest, open(OUT + "/manifest_isogenic.json", "w"), indent=1)
pd.DataFrame([{k: v for k, v in m.items() if k != "columns"} for m in manifest]).to_csv(
    OUT + "/manifest_isogenic.csv", index=False)
rows = [dict(screen=m["screen"], original=k, cca_name=v) for m in manifest for k, v in m["columns"].items()]
pd.DataFrame(rows).to_csv(OUT + "/sample_name_mapping.csv", index=False)
open(OUT + "/prepare_inputs.log", "w").write("\n".join(log) + "\n")
say("\nwrote %d screens to %s and %s" % (len(manifest), TSV, CCA))

# The canonical screen list, written once here so the array job and step 05 cannot
# disagree with what was actually prepared. (The replicate run found step 05 reading a
# screens.txt that nothing in the workflow created.)
_sl = os.path.join(OUT, "screens.txt")
with open(_sl, "w") as _f:
    _f.write("\n".join(sorted(SCREENS)) + "\n")
print("wrote screen list to %s" % _sl)
