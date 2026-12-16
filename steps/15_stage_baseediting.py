"""Stage the base-editing inputs as CSV for the R step.

The r environment has no readxl, and adding one would put it out of step with its recipe in
01_setup/envs/recipes/. Reading the workbooks here and writing CSV keeps the environment as
built and makes the R step's input explicit.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    out, need)
import pandas as pd, os
HERE = os.path.dirname(os.path.abspath(__file__))
# Staged inputs are outputs, not code: they belong under RESULTS, where
# checks/full_comparison.py can see them.
OUTDIR = os.path.join(RESULTS, "baseediting")
os.makedirs(OUTDIR, exist_ok=True)
raw = pd.read_excel(os.path.join(COUNTS,
                                 "PKMYT1i FBXW7 base editing screen_readcounts",
                                 "PKMYT1i_DLD1_FNLS_FBXW7_sgRNA_readcounts.xlsx"))
# The workbook is long format: 27,587 rows = 3,941 guides x 7 samples, so each sgRNA
# legitimately appears seven times and asserting sgRNA uniqueness would reject the intact
# deposit. The real key is (sgRNA, Sample ID). aggfunc="sum" silently doubled a duplicated
# pair and left a missing pair as NaN, and the rectangularity assert passed that exact
# case: with A/1 twice, A/2 absent, B/1 and B/2 once, the product still matched. Both
# the deposit contains zero duplicate pairs; the paper describes guide-level
# counts per replicate (Methods) and the workbook has no lane key, so summation has no
# justification here. pivot() raises on any duplicate instead of aggregating.
_key = ["sgRNA", "Sample ID"]
_dups = raw[raw.duplicated(_key, keep=False)]
if len(_dups):
    raise SystemExit("FATAL: %d duplicate (sgRNA, Sample ID) row(s), e.g.\n%s"
                     % (len(_dups), _dups.head(6).to_string(index=False)))
for _c in _key + ["readcounts"]:
    if raw[_c].isna().any():
        raise SystemExit("FATAL: %d blank value(s) in column %s" % (int(raw[_c].isna().sum()), _c))
if (raw["readcounts"] < 0).any():
    raise SystemExit("FATAL: negative read counts present")
if not (raw["readcounts"] % 1 == 0).all():
    raise SystemExit("FATAL: non-integer read counts present")
wide = raw.pivot(index="sgRNA", columns="Sample ID", values="readcounts")
_holes = wide.isna()
if _holes.any().any():
    _w = _holes.stack()
    raise SystemExit("FATAL: %d missing (guide, sample) cell(s), e.g. %s"
                     % (int(_holes.sum().sum()),
                        ", ".join("%s/%s" % ix for ix in _w[_w].index[:5])))
print("   staged a complete %d x %d grid (%d rows, no duplicate or missing cells)"
      % (wide.shape[0], wide.shape[1], len(raw)))
wide = wide.sort_index(axis=1)
wide.to_csv(os.path.join(OUTDIR, "counts_wide.csv"))
print("counts_wide.csv: %d guides x %d samples" % wide.shape)
for c in wide.columns: print("   %s" % c)

m5 = pd.read_excel(os.path.join(AUTHORS, "media-5.xlsx"))
_f6 = ["DESeq2 baseMean", "DESeq2 log2FoldChange", "DESeq2 lfcSE",
       "DESeq2 stat", "DESeq2 pvalue", "DESeq2 padj"]
if not m5["sgRNA"].is_unique:
    raise SystemExit("FATAL: media-5 lists a guide more than once")
_absent = sorted(set(m5["sgRNA"]) - set(wide.index))
if _absent:
    raise SystemExit("FATAL: %d published guide(s) absent from the deposit, e.g. %s"
                     % (len(_absent), ", ".join(_absent[:5])))
for _c in _f6:
    if m5[_c].isna().any():
        raise SystemExit("FATAL: media-5 column %s has %d blank value(s)"
                         % (_c, int(m5[_c].isna().sum())))
print("   media-5: %d guides, all present in the deposit, all six fields populated"
      % len(m5))
# 4,015 is deliberately NOT asserted here: it appears in neither workbook. It is a BH
# family size inferred from padj/pvalue, and that inference is not
# identifiable from a published subset - duplicating every p-value in a complete family
# leaves all original BH values intact while doubling the family. (Round 4.)

m5[["sgRNA"] + _f6].to_csv(
    os.path.join(OUTDIR, "media5_targets.csv"), index=False)
print("media5_targets.csv: %d published guides" % len(m5))
