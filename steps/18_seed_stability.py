"""How far does the BAGEL2 seed move the result, and does screen quality predict it?

Measures how far BAGEL2's Bayes factors move between two seeds (42 and 99) on the
same input, so that agreement with the authors' delta-BF values can be read against
the method's own seed-to-seed ceiling rather than against zero. BAGEL2 seeds itself
from the clock unless --seed is given, so an unseeded run is not reproducible by
design; settings.yaml pins the seed and this step quantifies what pinning buys.
historical record.
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from scipy import stats
from _paths import RESULTS, TOP_N

OUT = os.path.join(RESULTS, "seed_stability")
os.makedirs(OUT, exist_ok=True)
SEED42 = os.path.join(RESULTS, "isogenic")
SEED99 = os.path.join(RESULTS, "isogenic_seed99")
assert os.path.isdir(SEED99), (
    "results/isogenic_seed99/ is absent. Produce it with:\n"
    "  sbatch --export=ALL,SEED_OVERRIDE=99,OUTBASE_OVERRIDE=$RESULTS/isogenic_seed99 \\\n"
    "         jobs/03_isogenic_array.sbatch")

rows = []
for f in sorted(glob.glob("%s/*/bagel2/delta_bagel2.tsv" % SEED42)):
    s = f.split(os.sep)[-3]
    g = "%s/%s/bagel2/delta_bagel2.tsv" % (SEED99, s)
    if not os.path.exists(g):
        continue                      # counted and then required below, never ignored
    a = pd.read_csv(f, sep="\t").set_index("GENE")["delta_BAGEL2"]
    b = pd.read_csv(g, sep="\t").set_index("GENE")["delta_BAGEL2"]
    a, b = a.align(b, join="inner")
    ra = a.rank(ascending=False); rb = b.rank(ascending=False)
    rows.append(dict(
        screen=s, genes=len(a),
        pearson=stats.pearsonr(a, b)[0], spearman=stats.spearmanr(a, b)[0],
        max_abs_delta=(a - b).abs().max(),
        top20_overlap=len(set(ra.nsmallest(20).index) & set(rb.nsmallest(20).index)),
        topN_overlap=len(set(ra.nsmallest(TOP_N).index) & set(rb.nsmallest(TOP_N).index))))
# The first run of this step silently analysed 7 screens because the seed-99 array was
# still going, and reported a correlation over them as if complete. A step must refuse
# partial input rather than describe it. The expected set is the workflow's own screen
# list, not whatever happens to be on disk. (15 Dec 2026.)
_expected = [x.strip() for x in open(os.path.join(RESULTS, "prepared", "screens.txt"))
             if x.strip()]
_have = sorted(r["screen"] for r in rows)
_missing = sorted(set(_expected) - set(_have))
assert not _missing, (
    "seed-99 results are incomplete: %d of %d screens present, missing %s.\n"
    "   Wait for the seed-99 array to finish before running this step."
    % (len(_have), len(_expected), ", ".join(_missing)))
assert len(_have) == len(_expected), (
    "screen set mismatch: %d compared vs %d expected" % (len(_have), len(_expected)))
d = pd.DataFrame(rows)
d.to_csv("%s/A1_seed_stability.csv" % OUT, index=False)

print("=== BAGEL2 seed 42 vs seed 99, per screen (%d screens)" % len(d))
print(d.round(4).to_string(index=False))
print("\n   median Pearson %.6f   median top-20 overlap %.1f/20"
      % (d.pearson.median(), d.top20_overlap.median()))

# does any quality metric predict stability? The earlier script read a column named
# "ssmd", which step 04 now emits as ssmd_mean and ssmd_robust - a naive port would
# have failed here, which is part of why this was never ported.
sep = pd.read_csv(os.path.join(RESULTS, "qc", "A1_essential_separation.csv"))
cl = pd.read_csv(os.path.join(RESULTS, "qc", "A1_sample_correlations.csv"))
rep = (cl[cl.pair == "endpoint-endpoint"].groupby("screen")["r"]
       .median().rename("replicate_r").reset_index())
q = d.merge(sep, on="screen").merge(rep, on="screen")
metrics = [m for m in ("separation", "ssmd_mean", "ssmd_robust", "replicate_r", "ess_median")
           if m in q.columns]
assert metrics, "no quality metric column survived the merge"
print("\n=== does any quality metric predict seed stability? (n = %d screens)" % len(q))
print("   %-16s %9s %9s" % ("metric", "Spearman", "p"))
srows = []
for m in metrics:
    rho, p = stats.spearmanr(q[m], q["pearson"])
    srows.append(dict(metric=m, spearman=rho, p=p))
    print("   %-16s %9.3f %9.3f%s" % (m, rho, p, "  *" if p < 0.05 else ""))
pd.DataFrame(srows).to_csv("%s/A1_quality_vs_seed_stability.csv" % OUT, index=False)
print("\n   With n = %d only a strong association could reach significance; a null here"
      "\n   is weak evidence, not evidence of no effect." % len(q))
