#!/usr/bin/env python3
"""Per-screen completion records, so a complete run can be told from a complete STALE one.

No row count, column
check, file count or timestamp distinguishes a fresh run from a stale one whose outputs
happen to be well-formed, and a content hash proves only compatibility, not that THIS
execution produced the files. Identical stale and fresh tables are
indistinguishable from their contents.

So the run identity comes from OUTSIDE the outputs. submit.sh issues a RUN_ID, every stage
is given it explicitly, the array writes a record only after its tools have succeeded, and
the downstream job is told the expected RUN_ID at submission rather than reading it back
from the outputs it is meant to be judging.

  write  - called at the end of one array task, after BAGEL2 and CCA both succeeded
  verify - called at the start of the downstream job, before anything is read
"""
import hashlib, json, os, sys

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

OUTPUTS = ("bagel2/delta_bagel2.tsv", "bagel2/test.foldchange")

def cca_full(outdir, screen):
    return os.path.join(outdir, "cca", "cca_files", "%s.cca.tsv.full.do_not_use" % screen)

def write(screen, outdir, prep_tsv, run_id, seed, mcr, array_job, task_id):
    rec = dict(run_id=run_id, screen=screen, bagel_seed=str(seed),
               max_control_ratio=str(mcr), slurm_array_job_id=str(array_job),
               slurm_array_task_id=str(task_id),
               input_tsv_sha256=sha(prep_tsv), outputs={})
    for rel in OUTPUTS:
        p = os.path.join(outdir, rel)
        if not os.path.isfile(p):
            raise SystemExit("FATAL: %s absent, refusing to write a completion record" % rel)
        rec["outputs"][rel] = sha(p)
    full = cca_full(outdir, screen)
    if not os.path.isfile(full):
        raise SystemExit("FATAL: the full CCA table is absent, refusing to write a record")
    rec["outputs"]["cca/cca_files/%s.cca.tsv.full.do_not_use" % screen] = sha(full)
    dest = os.path.join(outdir, "provenance.json")
    tmp = dest + ".tmp.%d" % os.getpid()
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=2, sort_keys=True)
    os.replace(tmp, dest)            # atomic: a reader never sees a half-written record
    print("   wrote provenance for %s (run %s)" % (screen, run_id))

def verify(screens_file, outbase, prep_dir, run_id, seed, mcr):
    screens = [l.strip() for l in open(screens_file) if l.strip()]
    if not screens:
        raise SystemExit("FATAL: %s lists no screens" % screens_file)
    problems = []
    for s in screens:
        outdir = os.path.join(outbase, s)
        rp = os.path.join(outdir, "provenance.json")
        if not os.path.isfile(rp):
            problems.append("%s: no completion record - the array task did not finish" % s); continue
        try:
            rec = json.load(open(rp))
        except Exception as e:
            problems.append("%s: unreadable completion record (%s)" % (s, e)); continue
        if rec.get("run_id") != run_id:
            problems.append("%s: record is from run %s, this is run %s (STALE)"
                            % (s, rec.get("run_id"), run_id)); continue
        if str(rec.get("bagel_seed")) != str(seed):
            problems.append("%s: record seed %s, current %s" % (s, rec.get("bagel_seed"), seed))
        if str(rec.get("max_control_ratio")) != str(mcr):
            problems.append("%s: record max_control_ratio %s, current %s"
                            % (s, rec.get("max_control_ratio"), mcr))
        prep = os.path.join(prep_dir, "counts_tsv", "%s.tsv" % s)
        if not os.path.isfile(prep):
            problems.append("%s: prepared input missing" % s)
        elif sha(prep) != rec.get("input_tsv_sha256"):
            problems.append("%s: prepared input has changed since the array ran" % s)
        for rel, want in (rec.get("outputs") or {}).items():
            p = os.path.join(outdir, rel)
            if not os.path.isfile(p):
                problems.append("%s: output %s is gone" % (s, rel))
            elif sha(p) != want:
                problems.append("%s: output %s has changed since the record was written" % (s, rel))
    if problems:
        print("FAIL: %d provenance problem(s)" % len(problems))
        for p_ in problems:
            print("   - %s" % p_)
        raise SystemExit(1)
    print("   provenance verified for %d screen(s), all from run %s" % (len(screens), run_id))

if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(*sys.argv[2:])
    elif sys.argv[1] == "verify":
        verify(*sys.argv[2:])
    else:
        raise SystemExit("usage: provenance.py write|verify ...")
