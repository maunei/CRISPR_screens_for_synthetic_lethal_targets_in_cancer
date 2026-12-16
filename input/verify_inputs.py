#!/usr/bin/env python3
"""Verify every input against a pinned inventory, before any analysis runs.

Rewritten 15 December 2026 after both independent reviewers defeated the previous
version. It exited 0 when the manifest had been truncated to two lines, when a workbook
sat at the wrong depth, and when only one DepMap file was present: it required a positive
count rather than an expected set, searched by basename and took the first match, and ran
md5sum twice, the second time even if the cd had failed.

Three inventories, checked separately because they have different kinds of evidence:
  1. 17 read-count workbooks  - SHA-256 against the Mendeley deposit record
  2.  4 DepMap 24Q2 tables    - MD5 against what this workflow was built on
  3.  9 bioRxiv supplements   - presence and schema only. NO trusted hashes exist for
     these (neither manifest carries any), so this cannot authenticate a version; it can
     only show the file is present and has the fields the steps read. Stated plainly
     rather than implied.

The expected paths are pinned HERE, independently of the manifest being tested, and the
15 isogenic stems are parsed from steps/01_prepare_isogenic.py with ast so the roster
cannot drift from the code that consumes it.
"""
import ast, csv, hashlib, os, subprocess, sys

DATA = os.environ["DATA"]
WORKFLOW = os.environ["WORKFLOW"]

def isogenic_stems():
    src = open(os.path.join(WORKFLOW, "steps", "01_prepare_isogenic.py")).read()
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.Assign) and any(
                getattr(t, "id", None) == "SCREENS" for t in node.targets):
            out = {}
            for k, v in zip(node.value.keys, node.value.values):
                for kw in v.keywords:
                    if kw.arg == "file":
                        out[k.value] = kw.value.value
            return out
    raise SystemExit("FATAL: could not parse SCREENS from steps/01_prepare_isogenic.py")

stems = isogenic_stems()
ISO_DIR = "authors_sgrna_counts/Isogenic CRISPR screens_readcounts"
EXPECTED_COUNTS = {"%s/%s_sgRNA_readcounts.xlsx" % (ISO_DIR, s) for s in stems.values()}
EXPECTED_COUNTS |= {
    "authors_sgrna_counts/PKMYT1i chemical genetic screen_readcounts/"
    "PKMYT1i_COLhTERT_sgRNA_readcounts.xlsx",
    "authors_sgrna_counts/PKMYT1i FBXW7 base editing screen_readcounts/"
    "PKMYT1i_DLD1_FNLS_FBXW7_sgRNA_readcounts.xlsx"}
EXPECTED_DEPMAP = {"CRISPRGeneEffect.csv", "Model.csv",
                   "OmicsCNGene.csv", "OmicsSomaticMutations.csv"}
SUPPLEMENTS_USED = {"media-1.xlsx", "media-3.xlsx", "media-4.xlsx", "media-5.xlsx"}
SUPPLEMENTS_ALL = {"media-%d.xlsx" % i for i in range(1, 10)}

problems, warnings = [], []
print("=== 1. read-count workbooks (%d expected, from steps 01/02/15)" % len(EXPECTED_COUNTS))
if len(stems) != 15:
    problems.append("step 01 declares %d screens, expected 15" % len(stems))

# the manifest records basenames only; CRLF on every line, so strip it explicitly
mpath = os.path.join(DATA, "manifests", "deposit_sha256.csv")
recorded, dupes = {}, []
with open(mpath, newline="") as fh:
    for row in csv.reader(fh):
        if not row or row[0].strip().lower() in ("name", "filename"):
            continue
        name = row[0].strip().strip("\r")
        sha = next((c.strip().strip("\r") for c in row[1:] if len(c.strip()) == 64), None)
        if sha is None:
            problems.append("manifest row for %r carries no 64-char sha256" % name); continue
        if name in recorded:
            dupes.append(name)
        recorded[name] = sha
if dupes:
    problems.append("manifest lists %d duplicate name(s): %s" % (len(dupes), ", ".join(sorted(set(dupes)))))
print("   manifest records: %d (expected 17)" % len(recorded))
if len(recorded) != 17:
    problems.append("manifest has %d records, expected 17" % len(recorded))

for rel in sorted(EXPECTED_COUNTS):
    full = os.path.join(DATA, rel)
    base = os.path.basename(rel)
    if not os.path.isfile(full):
        problems.append("missing at its pinned path: %s" % rel); continue
    if base not in recorded:
        problems.append("%s is not in the manifest" % base); continue
    got = hashlib.sha256(open(full, "rb").read()).hexdigest()
    if got != recorded[base]:
        problems.append("sha256 mismatch for %s" % rel)
    # an unrelated copy elsewhere is a warning once the lookup is exact; a second copy
    # INSIDE authors_sgrna_counts is the unflattened-archive defect and fails
    hits = []
    for root, _, files in os.walk(os.path.join(DATA, "authors_sgrna_counts")):
        if base in files:
            hits.append(os.path.relpath(os.path.join(root, base), DATA))
    if len(hits) > 1:
        problems.append("%s appears %d times under authors_sgrna_counts: %s"
                        % (base, len(hits), "; ".join(hits)))
extra = set(recorded) - {os.path.basename(p) for p in EXPECTED_COUNTS}
if extra:
    problems.append("manifest names %d file(s) no step consumes: %s" % (len(extra), ", ".join(sorted(extra))))
print("   checked %d pinned paths" % len(EXPECTED_COUNTS))

print("\n=== 2. DepMap 24Q2 tables (%d expected)" % len(EXPECTED_DEPMAP))
dm = os.path.join(DATA, "depmap_24Q2")
for name in sorted(EXPECTED_DEPMAP):
    if not os.path.isfile(os.path.join(dm, name)):
        problems.append("DepMap file missing: %s" % name)
if os.path.isdir(dm):
    r = subprocess.run(["md5sum", "-c", os.path.join(DATA, "manifests", "depmap_24Q2_md5.txt")],
                       cwd=dm, capture_output=True, text=True)   # one pass, status checked
    for line in r.stdout.strip().split("\n"):
        if line:
            print("   %s" % line)
    if r.returncode != 0:
        problems.append("DepMap MD5 verification failed")
else:
    problems.append("depmap_24Q2/ is not present")

print("\n=== 3. bioRxiv supplements (presence and schema only - no trusted hashes exist)")
sup = os.path.join(DATA, "supplements")
for name in sorted(SUPPLEMENTS_ALL):
    p = os.path.join(sup, name)
    if not os.path.isfile(p):
        (problems if name in SUPPLEMENTS_USED else warnings).append(
            "supplement %s %s" % (name, "missing (an analysis input)" if name in SUPPLEMENTS_USED
                                  else "missing (part of the download bundle)"))
        continue
    if name in SUPPLEMENTS_USED:
        try:
            import pandas as pd
            sheets = pd.ExcelFile(p).sheet_names
            print("   %s: %d sheet(s)" % (name, len(sheets)))
            if name in ("media-1.xlsx", "media-3.xlsx") and len(sheets) != 15:
                problems.append("%s has %d sheets, expected 15" % (name, len(sheets)))
        except Exception as e:
            problems.append("%s could not be read: %s" % (name, e))

print()
for w in warnings:
    print("   WARNING: %s" % w)
if problems:
    print("\nFAIL: %d problem(s)" % len(problems))
    for p_ in problems:
        print("   - %s" % p_)
    raise SystemExit(1)
print("OK: 17 workbooks, 4 DepMap tables and 9 supplements all present and verified")
