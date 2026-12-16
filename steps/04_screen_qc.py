"""A1 - screen quality control.  Figures S5A, test-arm PCA (NOT the paper's S5B), S5C.

S5A  clustering of samples by Pearson correlation of normalised sgRNA read counts
test-arm PCA (NOT the paper's S5B)  PCA on median gene-level log2 fold change
S5C  dropout of essential vs non-essential sgRNAs across screens

The authors publish these as figures and not as matrices, so agreement is qualitative: we
compare shape, not numbers. The per-screen QC table written here is ours, for the report.

Counts are normalised to 10 million reads per sample, matching CCA's own normalisation, then
log2(x+1) transformed before correlation.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    CONTROLS, out, need)
import pandas as pd, numpy as np, os, sys
from lesion_categories import LESION_CATEGORY

OUT = os.path.join(RESULTS, "qc")
os.makedirs(OUT, exist_ok=True)
CT = os.path.join(RESULTS, "prepared", "counts_tsv")
# TOOLS comes from settings.sh via _paths
CTRL = set(CONTROLS)        # from settings.yaml, not a second copy

ess = set(pd.read_csv("%s/bagel/CEGv2.txt" % TOOLS, sep="\t")["GENE"])
non = set(pd.read_csv("%s/bagel/NEGv1.txt" % TOOLS, sep="\t")["GENE"])

def mad(s):
    """Median absolute deviation, the robust SSMD's scale term."""
    return float((s - s.median()).abs().median())

# "pca_rows" held separation statistics, not principal components; the test-arm PCA (NOT the paper's S5B) PCA it
# was named for was never computed. Renamed, and the PCA added below. (Review F12.)
qc, corr_long, sep_rows, gene_fc = [], [], [], {}
gene_fc_ctrl = {}
for screen in sorted(LESION_CATEGORY):
    d = pd.read_csv("%s/%s.tsv" % (CT, screen), sep="\t")
    samples = list(d.columns[2:])
    cnt = d[samples].astype(float)

    # S5A: normalise to 10M, log2, Pearson between samples
    cpm = cnt / cnt.sum(axis=0) * 1e7
    lg = np.log2(cpm + 1)
    c = lg.corr(method="pearson")
    for i, a in enumerate(samples):
        for b in samples[i + 1:]:
            t0a, t0b = a.endswith("T0"), b.endswith("T0")
            corr_long.append(dict(screen=screen, a=a, b=b, r=c.loc[a, b],
                                  pair="T0-T0" if (t0a and t0b) else
                                       "endpoint-endpoint" if not (t0a or t0b) else "T0-endpoint"))

    # per-sample depth
    for s in samples:
        qc.append(dict(screen=screen, sample=s, guides=int(len(cnt)),  # was hardcoded 71090
                       total_reads=int(cnt[s].sum()),
                       zero_guides=int((cnt[s] == 0).sum()),
                       # Not a Gini coefficient: this is the share of reads held by the top decile of
                       # guides. Named gini_top10pct until 15 Dec 2026, which invited the
                       # reader to interpret it on the Gini scale. (Review F12.)
                       top10pct_read_share=float(cnt[s].nlargest(int(len(cnt) * .1)).sum() / cnt[s].sum())))

    # S5C: gene-level median log2FC of the test arm, essentials vs non-essentials
    fc = pd.read_csv(os.path.join(RESULTS, "isogenic", screen, "bagel2", "test.foldchange"), sep="\t")
    fcc = pd.read_csv(os.path.join(RESULTS, "isogenic", screen, "bagel2",
                                   "control.foldchange"), sep="\t")
    _gc = fcc.groupby("GENE")[[c for c in fcc.columns if c not in ("REAGENT_ID", "GENE")]] \
             .mean().mean(axis=1)
    gene_fc_ctrl[screen] = _gc
    g = fc.groupby("GENE")[list(fc.columns[2:])].median().median(axis=1)
    g = g[~g.index.isin(CTRL)]
    gene_fc[screen] = g
    e, n = g[g.index.isin(ess)], g[g.index.isin(non)]
    sep_rows.append(dict(screen=screen, lesion_category=LESION_CATEGORY[screen],
                         ess_median=e.median(), non_median=n.median(),
                         separation=n.median() - e.median(),
                         ess_n=len(e), non_n=len(n),
                         # Two SSMDs, each internally consistent. The previous single value
                         # divided a difference of MEDIANS by a standard deviation built from
                         # VARIANCES about the means, which belongs to neither definition.
                         # (Review F12.)
                         ssmd_mean=(n.mean() - e.mean()) / np.sqrt(e.var() + n.var()),
                         ssmd_robust=(n.median() - e.median())
                                     / (1.4826 * np.sqrt(mad(e) ** 2 + mad(n) ** 2))))

pd.DataFrame(qc).to_csv("%s/A1_sample_depth.csv" % OUT, index=False)
pd.DataFrame(corr_long).to_csv("%s/A1_sample_correlations.csv" % OUT, index=False)
sep = pd.DataFrame(sep_rows)
sep.to_csv("%s/A1_essential_separation.csv" % OUT, index=False)

cl = pd.DataFrame(corr_long)
print("=== S5A  sample correlation by pair type (all screens pooled)")
print(cl.groupby("pair")["r"].agg(n="size", median="median", min="min").round(4).to_string())
print("\n   lowest correlations seen:")
print(cl.nsmallest(4, "r")[["screen", "a", "b", "r"]].to_string(index=False))

print("\n=== S5C  essential vs non-essential separation, per screen")
print(sep[["screen", "ess_median", "non_median", "separation", "ssmd_mean", "ssmd_robust"]]
      .sort_values("separation").round(3).to_string(index=False))

q = pd.DataFrame(qc)
print("\n=== depth: %d samples, median %.1fM reads (min %.1fM), median %.1f%% guides at zero"
      % (len(q), q.total_reads.median() / 1e6, q.total_reads.min() / 1e6,
         100 * q.zero_guides.median() / q.guides.median()))

# --- test-arm PCA (NOT the paper's S5B): PCA on median gene-level log2 fold change, across screens ------------------
# Promised by the docstring and by ANALYSIS_PLAN.md and never computed (review F12).
# Saved as coordinates rather than a figure: figures are not part of this workflow.
M = pd.DataFrame(gene_fc).dropna()
Z = M.sub(M.mean(axis=1), axis=0)
U, S, Vt = np.linalg.svd(Z.to_numpy(), full_matrices=False)
var = (S ** 2) / (S ** 2).sum()
pcs = pd.DataFrame(Vt[:4].T * S[:4], index=M.columns,
                   columns=["PC%d" % (i + 1) for i in range(4)])
pcs.insert(0, "lesion_category", [LESION_CATEGORY[s] for s in pcs.index])
pcs.to_csv("%s/A1_pca_screens.csv" % OUT, index_label="screen")
print("\n=== test-arm PCA (NOT the paper's S5B)  PCA of median gene-level log2FC (%d genes shared by all %d screens)"
      % (len(M), M.shape[1]))
print("   variance explained: " + ", ".join("PC%d %.1f%%" % (i + 1, 100 * v)
                                            for i, v in enumerate(var[:4])))
print(pcs.round(2).to_string())

# NOTE (15 Dec 2026): this PCA is computed on the 15 TEST-arm gene profiles only.
# It is NOT a reproduction of the paper's Figure S5B, which includes WT and lesion
# labels and reports 30.9% / 15.8%. This analysis gives 38.9% / 22.9%; an independent
# recomputation gives 40.3% / 20.5% from 30 arm summaries and 33.9% / 17.3% from 60
# endpoint profiles using the same fold-change files. None of these establishes the
# paper's preprocessing, so the output is labelled test-only and the explained
# variance is saved rather than compared. PC signs are arbitrary.

# --------------------------------------------------------------- PCA over BOTH arms
# The test-only PCA above cannot show what the paper's Figure S5B describes: it clusters
# cell-line backgrounds across samples, and without the parental arms a mutant/parental
# pair cannot be seen to sit together. This block builds the 30-arm matrix (15 mutant
# test arms + 15 parental control arms) and reports whether the two arms of a screen are
# closer to each other than to other screens. It is still not a byte-level reproduction
# of S5B - the paper reports 30.9% / 15.8% and the preprocessing is not stated - so the
# output is labelled as our own 30-arm analysis.
_cols, _lab = {}, []
for _s in sorted(gene_fc):
    if _s in gene_fc_ctrl:
        _cols["%s|test" % _s] = gene_fc[_s]
        _cols["%s|control" % _s] = gene_fc_ctrl[_s]
        _lab += [(_s, "test"), (_s, "control")]
MA = pd.DataFrame(_cols).dropna()
assert MA.shape[1] == 2 * len(gene_fc), (
    "expected both arms for all %d screens, got %d columns" % (len(gene_fc), MA.shape[1]))
ZA = MA.sub(MA.mean(axis=1), axis=0)
UA, SA, VtA = np.linalg.svd(ZA.to_numpy(), full_matrices=False)
_var = SA ** 2 / (SA ** 2).sum()
pa = pd.DataFrame(VtA[:4].T * SA[:4], index=MA.columns,
                  columns=["PC%d" % (i + 1) for i in range(4)])
pa["screen"] = [s for s, _ in _lab]
pa["arm"] = [a for _, a in _lab]
pa.to_csv("%s/A1_pca_arms.csv" % OUT, index_label="sample")
print("\n=== PCA over both arms (%d genes x %d arms), our own analysis, not Fig S5B"
      % MA.shape)
print("   explained variance: " + ", ".join("PC%d %.1f%%" % (i + 1, 100 * _var[i])
                                            for i in range(4)))
# do the two arms of one screen sit together?
import itertools
_P = pa[["PC1", "PC2"]].to_numpy()
_same = [float(np.hypot(*(_P[i] - _P[j]))) for i, j in itertools.combinations(range(len(pa)), 2)
         if pa.screen.iloc[i] == pa.screen.iloc[j]]
_diff = [float(np.hypot(*(_P[i] - _P[j]))) for i, j in itertools.combinations(range(len(pa)), 2)
         if pa.screen.iloc[i] != pa.screen.iloc[j]]
print("   PC1-PC2 distance, same screen's two arms : median %.3f (n=%d)"
      % (float(np.median(_same)), len(_same)))
print("   PC1-PC2 distance, different screens      : median %.3f (n=%d)"
      % (float(np.median(_diff)), len(_diff)))
print("   -> arms of one screen are %s than arms of different screens"
      % ("CLOSER" if np.median(_same) < np.median(_diff) else "NOT closer"))
