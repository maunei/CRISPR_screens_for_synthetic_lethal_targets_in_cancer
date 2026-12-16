"""Replicate against the original run, file by file.

The question is not "do they correlate" but "are they identical". Everything here is
deterministic given the declared seed, so anything other than bit-identity is a fault
to be explained, not a tolerance to be widened.
"""
import hashlib, os, sys, glob
import pandas as pd
from scipy import stats

ORIG = os.environ.get("ORIGINAL_ANALYSIS") or sys.exit(
    "set ORIGINAL_ANALYSIS to the directory of the earlier run to compare against")
REPL = os.environ["RESULTS"]

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

print("=== delta-BAGEL2 per screen  (seeded: expect bit-identical)")
same = differ = 0
rows = []
for f in sorted(glob.glob("%s/isogenic/*/bagel2/delta_bagel2.tsv" % REPL)):
    s = f.split("/isogenic/")[1].split("/")[0]
    o = "%s/A_isogenic/%s/bagel2/delta_bagel2.tsv" % (ORIG, s)
    if not os.path.exists(o):
        print("   %-8s no original" % s); continue
    if sha(f) == sha(o):
        same += 1; rows.append((s, "identical", 1.0, 0.0))
    else:
        differ += 1
        a = pd.read_csv(f, sep="\t").set_index("GENE")["delta_BAGEL2"]
        b = pd.read_csv(o, sep="\t").set_index("GENE")["delta_BAGEL2"]
        a, b = a.align(b, join="inner")
        r = stats.pearsonr(a, b)[0]; m = (a - b).abs().max()
        rows.append((s, "DIFFERS", r, m))
        print("   %-8s DIFFERS   r=%.6f  max|d|=%.4f" % (s, r, m))
print("   identical: %d   differing: %d" % (same, differ))

print("\n=== CCA per screen  (deterministic: expect bit-identical)")
s2 = d2 = 0
for f in sorted(glob.glob("%s/isogenic/*/cca/*.cca.tsv" % REPL)):
    s = f.split("/isogenic/")[1].split("/")[0]
    o = "%s/A_isogenic/%s/cca/%s.cca.tsv" % (ORIG, s, s)
    if not os.path.exists(o):
        print("   %-8s no original" % s); continue
    if sha(f) == sha(o): s2 += 1
    else:
        d2 += 1
        a = pd.read_csv(f, sep="\t", usecols=["Gene", "Score"]).set_index("Gene")["Score"]
        b = pd.read_csv(o, sep="\t", usecols=["Gene", "Score"]).set_index("Gene")["Score"]
        a, b = a.align(b, join="inner")
        print("   %-8s DIFFERS   r=%.8f  max|d|=%.8f"
              % (s, stats.pearsonr(a, b)[0], (a - b).abs().max()))
print("   identical: %d   differing: %d" % (s2, d2))

pd.DataFrame(rows, columns=["screen", "verdict", "r", "max_abs_diff"]).to_csv(
    os.path.join(REPL, "replication_delta_bagel2.csv"), index=False)
