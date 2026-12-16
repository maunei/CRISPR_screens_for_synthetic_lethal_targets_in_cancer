"""Are the five differing .csv.gz files identical once decompressed?

If so the difference is the gzip header's mtime, not the data. Checked rather than
assumed, and the header is then read directly to confirm the cause.
"""
import gzip, hashlib, os, struct, sys
REPL = os.environ["RESULTS"]; ORIG = os.environ["ORIGINAL_ANALYSIS"]
FILES = [
    ("hits/all_screens_hits.csv.gz",                "A4_hit_tables/all_screens_hits.csv.gz"),
    ("densities/A6_median_log2fc_by_class.csv.gz",  "A6_densities/A6_median_log2fc_by_class.csv.gz"),
    ("chronos/chronos_authors_groups.csv.gz",       "B2_chronos/chronos_authors_groups.csv.gz"),
    ("chronos/chronos_derived_groups.csv.gz",       "B2_chronos/chronos_derived_groups.csv.gz"),
    ("depmap_compare/B3_isogenic_vs_depmap.csv.gz", "B3_isogenic_vs_depmap/B3_isogenic_vs_depmap.csv.gz"),
]
def inner_sha(p):
    h = hashlib.sha256()
    with gzip.open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()
def mtime(p):
    with open(p, "rb") as f:
        head = f.read(10)
    return struct.unpack("<I", head[4:8])[0]

print("   %-46s %-12s %s" % ("file", "content", "gzip mtime (replicate vs original)"))
allsame = True
for r, o in FILES:
    rp, op = os.path.join(REPL, r), os.path.join(ORIG, o)
    same = inner_sha(rp) == inner_sha(op)
    allsame &= same
    print("   %-46s %-12s %d vs %d" % (os.path.basename(r),
          "IDENTICAL" if same else "DIFFERS", mtime(rp), mtime(op)))
print("\n   decompressed content identical on all five: %s" % allsame)
print("   cause: gzip stores the compression time in its header, so the compressed")
print("          bytes differ while the data does not.")
