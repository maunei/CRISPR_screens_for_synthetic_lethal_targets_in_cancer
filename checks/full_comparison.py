"""Every result file of the replicate against its counterpart in the original run.

Deterministic given the declared seed, so the expected verdict is bit-identity.
Where a file differs, the numeric comparison says by how much; where it is absent on
one side, that is reported as a structural difference, not glossed over.

This script used to print "BIT-IDENTICAL on every compared file" and exit 0 when it had
compared nothing at all - on an empty tree, or for a pattern that matched no files, such
as claim_check/*.csv while steps 15-17 were writing into steps/ instead of RESULTS. A
comparison that cannot fail is not evidence, so every pattern below now declares whether
it must match, and the script exits non-zero on a difference, a missing counterpart, or a
required pattern that matched nothing.
"""
import fnmatch, gzip, hashlib, os, sys, glob
import pandas as pd

REPL = os.environ["RESULTS"]
ORIG = os.environ.get("ORIGINAL_ANALYSIS")
if not ORIG:
    sys.exit("set ORIGINAL_ANALYSIS to the directory of the earlier run")
if not os.path.isdir(REPL):
    sys.exit("RESULTS is not a directory: %s" % REPL)
if not os.path.isdir(ORIG):
    sys.exit("ORIGINAL_ANALYSIS is not a directory: %s" % ORIG)

# replicate path (relative to RESULTS) -> original path (relative to ORIG), must_match
PAIRS = [
    ("prepared/counts_tsv/*.tsv",            "P_data_preparation/counts_tsv/{name}",   True),
    ("prepared/cca_inputs/*",                "P_data_preparation/cca_inputs/{name}",   True),
    ("isogenic/*/bagel2/delta_bagel2.tsv",   "A_isogenic/{p2}/bagel2/delta_bagel2.tsv", True),
    ("isogenic/*/bagel2/*.bf",               "A_isogenic/{p2}/bagel2/{name}",          True),
    ("isogenic/*/cca/*.cca.tsv",             "A_isogenic/{p2}/cca/{name}",             True),
    ("hits/*.csv*",                          "A4_hit_tables/{name}",                   True),
    ("qc/*.csv",                             "A1_qc/{name}",                           True),
    ("recurrence/*.csv",                     "A5_recurrence/{name}",                   True),
    ("densities/*.csv.gz",                   "A6_densities/{name}",                    True),
    ("depmap_groups/*.csv",                  "B1_depmap_groups/{name}",                True),
    ("chronos/*.csv*",                       "B2_chronos/{name}",                      True),
    ("depmap_compare/*.csv*",                "B3_isogenic_vs_depmap/{name}",           True),
    ("chemogenomic/drugz/*.txt",             "C_chemogenomic/drugz/{name}",            True),
    ("chemogenomic/cca/*.cca.tsv",           "C_chemogenomic/cca/{name}",              True),
    ("claim_check/*.csv",                    "E1_claim_check/{name}",                  True),
    ("baseediting/*.csv",                    "D1_baseediting/{name}",                  True),
    ("control_artefact/*.csv",               "A5_recurrence/{name}",                   True),
]

def sha(p):
    """Hash the file's CONTENT. For .gz this means the decompressed bytes: gzip stores
    the compression time in its header, so comparing container bytes would report a
    difference whenever two runs happened at different moments, which says nothing
    about the data. Steps now pin mtime=0 so new files are byte-stable too, but files
    written before that change still carry a timestamp."""
    h = hashlib.sha256()
    opener = gzip.open if p.endswith(".gz") else open
    with opener(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

ident = differ = missing = 0
diffs, absent, empty_patterns, only_orig = [], [], [], []
matched_orig = set()
for pat, otmpl, must in PAIRS:
    hits = sorted(glob.glob(os.path.join(REPL, pat)))
    if not hits and must:
        empty_patterns.append(pat)
    for f in hits:
        rel = os.path.relpath(f, REPL)
        name = os.path.basename(f)
        p2 = rel.split(os.sep)[1] if len(rel.split(os.sep)) > 2 else ""
        o = os.path.join(ORIG, otmpl.format(name=name, p2=p2))
        matched_orig.add(os.path.realpath(o))
        if not os.path.exists(o):
            missing += 1; absent.append((rel, "no counterpart")); continue
        if sha(f) == sha(o):
            ident += 1
        else:
            differ += 1
            try:
                a = pd.read_csv(f, sep="\t" if f.endswith((".tsv", ".bf", ".txt")) else ",")
                b = pd.read_csv(o, sep="\t" if o.endswith((".tsv", ".bf", ".txt")) else ",")
                note = "shape %s vs %s" % (a.shape, b.shape)
                if a.shape == b.shape:
                    num = a.select_dtypes("number")
                    if not num.empty:
                        d = (num - b[num.columns]).abs().max().max()
                        note = "same shape, max abs diff %.6g" % d
            except KeyError as e:
                # Renamed columns (ssmd -> ssmd_mean, gini_top10pct -> top10pct_read_share)
                # raise KeyError here, which used to be reported as "unreadable" - a
                # schema change read as an I/O problem. (Review round 3.)
                note = "column set changed: %s missing" % e
            except Exception as e:
                note = "unreadable: %s" % type(e).__name__
            diffs.append((rel, note))

compared = ident + differ
print("=== replicate vs original, by file")
print("   compared      : %d" % compared)
print("   identical     : %d" % ident)
# Iterating the replicate's files alone meant a tree with one file per pattern passed:
# a single screen was reported BIT-IDENTICAL. Walk the ORIGINAL side as well, so a file
# the replicate never produced is a failure rather than a silent absence.
# Two corrections to a first version of this scan, both found by running it: substituting
# "*" for the file name swept up the original analysis's own scripts and write-ups, which
# live beside its outputs and are not outputs (so apply the pattern's own basename glob);
# and one original directory serves two replicate patterns, so a file the forward pass
# matched under one pattern was reported missing under the other (so trust the forward
# pass's record). What is left is an output the original has and the replicate never made.
for pat, otmpl, must in PAIRS:
    name_glob = os.path.basename(pat)
    for o in sorted(glob.glob(os.path.join(ORIG, otmpl.format(name="*", p2="*")))):
        if os.path.realpath(o) in matched_orig:
            continue                       # the forward pass already compared this file
        if not fnmatch.fnmatch(os.path.basename(o), name_glob):
            continue                       # not the kind of file this pattern covers
        only_orig.append(os.path.relpath(o, ORIG))
only_orig = sorted(set(only_orig))

print("   differing     : %d" % differ)
print("   no counterpart: %d" % missing)
if diffs:
    print("\n   differing files:")
    for r, n in diffs: print("      %-58s %s" % (r, n))
if absent:
    print("\n   present only in the replicate:")
    for r, n in absent: print("      %s" % r)
if only_orig:
    print("\n   in the original but NOT produced by the replicate (%d):" % len(only_orig))
    for r in only_orig[:40]: print("      %s" % r)
    if len(only_orig) > 40: print("      ... and %d more" % (len(only_orig) - 40))
if empty_patterns:
    print("\n   patterns that matched NO files (nothing was compared for these):")
    for p in empty_patterns: print("      %s" % p)

pd.DataFrame(diffs or [("none", "")], columns=["file", "note"]).to_csv(
    os.path.join(REPL, "replication_differences.csv"), index=False)

problems = []
if compared == 0:      problems.append("compared no files at all")
if differ:             problems.append("%d file(s) differ" % differ)
if missing:            problems.append("%d file(s) have no counterpart" % missing)
if empty_patterns:     problems.append("%d pattern(s) matched nothing" % len(empty_patterns))
if only_orig:          problems.append("%d original file(s) missing from the replicate" % len(only_orig))
if problems:
    print("\n   verdict: FAIL - %s" % "; ".join(problems))
    raise SystemExit(1)
print("\n   verdict: BIT-IDENTICAL on all %d compared files" % compared)
