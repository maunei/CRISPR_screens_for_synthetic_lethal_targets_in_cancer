#!/bin/bash
# Each check in checks/ is meant to go red on a damaged result. This script proves it.
#
#   bash tests/run_damage_tests.sh
#
# For every case it makes two hard-linked copies of results/ (instant, no extra space):
# one left alone, one with a single file damaged. The check must exit 0 on the first and
# non-zero on the second. The control copy matters: a check that fails for an unrelated
# reason - a missing file, a broken path - would otherwise look like a check that works.
#
# Nothing here writes into results/ or input/, and the script checks that for itself: it
# fingerprints results/ before and after and fails the run if a single file changed.
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WORKFLOW="$(dirname "$HERE")"
source "$WORKFLOW/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
SRC="$RESULTS"
[ -d "$SRC/isogenic" ] || { echo "FATAL: no results to damage: run the workflow first" >&2; exit 1; }

# The sandbox goes beside results/ when that is writable: on the same filesystem the
# copies are hard links, which is instant and costs no space. Anywhere else they are real
# copies of a few GB, so that is only the fallback.
for base in "$(dirname "$SRC")" "${SCRATCH:-}" "${SLURM_TMPDIR:-}" "${TMPDIR:-}" /tmp; do
  [ -n "$base" ] && [ -d "$base" ] && [ -w "$base" ] && { SANDBOX="$(mktemp -d "$base/.p790_damage_XXXXXX")" && break; }
done
[ -n "${SANDBOX:-}" ] && [ -d "$SANDBOX" ] || { echo "FATAL: no writable place for the sandbox" >&2; exit 1; }
trap 'rm -rf "$SANDBOX"' EXIT
pass=0; fail=0

# Files the checks themselves rewrite. On a hard-linked copy, a writer that opens one of
# these in place writes THROUGH the link and alters the real results/. The damage functions
# rename into place, but these writers are not ours to change, so the copy gets its own
# inode for each of them. Keep this list in step with the checks; the guard at the end of
# this script fails the run if anything under results/ changes, which is how drift shows up.
REGEN="isogenic/comparison_to_media1.csv
isogenic/per_gene_ours_vs_theirs.csv.gz
claim_check/E1_named_claims.csv
claim_check/E1_chemogenomic_screen.csv"

unlink_regen() {        # give the copy its own inode for every file a check rewrites
  local dest="$1" rel p
  while IFS= read -r rel; do
    [ -n "$rel" ] || continue
    p="$dest/$rel"
    [ -e "$p" ] || continue
    cp -p "$p" "$p.unlinked" && mv "$p.unlinked" "$p" || return 1
  done <<< "$REGEN"
}

copy_results() {        # hard-link copy, falling back to a real copy across filesystems.
  # Both forms need the destination NOT to exist: with it already there, cp would put the
  # copy INSIDE it and every later path would be wrong by one level.
  rm -rf "$1"
  if cp -al "$SRC" "$1" 2>/dev/null; then unlink_regen "$1"; return $?; fi
  rm -rf "$1"
  cp -a "$SRC" "$1" || return 1
}

run_case() {            # run_case NAME DAMAGE_FN COMMAND...
  local name="$1" damage="$2"; shift 2
  local box="$SANDBOX/$name"
  mkdir -p "$box" || { echo "   ERROR $name: cannot make $box"; fail=$((fail+1)); return; }
  copy_results "$box/clean"   || { echo "   ERROR $name: cannot copy results"; fail=$((fail+1)); return; }
  copy_results "$box/damaged" || { echo "   ERROR $name: cannot copy results"; fail=$((fail+1)); return; }
  # the control: the same command on an untouched copy must succeed
  if ! RESULTS="$box/clean" "$@" > "$box/clean.log" 2>&1; then
    printf '   ERROR %-26s the check already fails on UNDAMAGED results; nothing is proven\n' "$name"
    tail -3 "$box/clean.log" | sed 's/^/         /'; fail=$((fail+1)); rm -rf "$box"; return
  fi
  "$damage" "$box/damaged" || { printf '   ERROR %-26s could not apply the damage\n' "$name"; fail=$((fail+1)); rm -rf "$box"; return; }
  local rc
  RESULTS="$box/damaged" "$@" > "$box/damaged.log" 2>&1; rc=$?
  if [ "$rc" -ne 0 ]; then
    pass=$((pass+1)); printf '   PASS  %-26s clean 0, damaged %d\n' "$name" "$rc"
  else
    fail=$((fail+1)); printf '   FAIL  %-26s the check exited 0 on damaged input\n' "$name"
  fi
  rm -rf "$box"
}

# ---------------------------------------------------------------- the damages
# RULE, and it is not optional: a damage function writes a NEW file and renames it over
# the target. It never writes into the target itself - no append, no sed -i, no pandas
# to_csv onto the same path. The sandbox copies are hard links (cp -al), so writing into
# a file here would write through the link and corrupt the real results/ that the link
# shares its data with. An earlier version of d_score did exactly that and altered a file
# in the test tree. Renaming replaces the directory entry and leaves the original alone.
# The isogenic check reads the FULL CCA table, cca/cca_files/<screen>.cca.tsv.full.do_not_use,
# not the trimmed cca/<screen>.cca.tsv beside it. Damaging the trimmed one proves nothing:
# the check never opens it, exits 0, and the test would have called that a failure of the
# check rather than of itself. (Found by this suite on 16 Dec 2026.)
_full_cca() { ls "$1"/isogenic/*/cca/cca_files/*.cca.tsv.full.do_not_use | head -1; }

d_score() {             # one gene's CCA Score altered by 1.0, column found by name
  local f; f="$(_full_cca "$1")" || return 1
  "$PY" - "$f" <<'PY'
import os, sys, pandas as pd
f = sys.argv[1]
d = pd.read_csv(f, sep="\t", low_memory=False)
d.loc[d.index[0], "Score"] = float(d.loc[d.index[0], "Score"]) + 1.0
d.to_csv(f + ".new", sep="\t", index=False)
os.replace(f + ".new", f)          # rename: the sandbox's hard link is broken, not followed
PY
}
d_truncate() {          # 600 genes cut from the end of one screen's score table
  local f; f="$(_full_cca "$1")" || return 1
  local n; n=$(wc -l < "$f"); head -n $((n - 600)) "$f" > "$f.new" && mv "$f.new" "$f"
}
d_normz() {             # one DrugZ score shifted far above the declared tolerance
  local f="$1/chemogenomic/drugz/drugz_colhtert.txt"
  awk -F'\t' -v OFS='\t' 'NR==2 {$4 = $4 + 5} {print}' "$f" > "$f.new" && mv "$f.new" "$f"
}
d_claim_gene() {        # the gene a named claim is about, deleted from the hit table
  local f="$1/hits/all_screens_hits.csv.gz"
  zcat "$f" | grep -v '^GFPT1,' | gzip > "$f.new" && mv "$f.new" "$f"
}
d_provenance() {        # one screen recorded as belonging to a different run
  local f; f="$(ls "$1"/isogenic/*/provenance.json | head -1)" || return 1
  sed 's/"run_id": "[^"]*"/"run_id": "some-other-run"/' "$f" > "$f.new" && mv "$f.new" "$f"
}
d_prep_hash() {         # the prepared count table edited after it was recorded
  local f; f="$(ls "$1"/prepared/counts_tsv/*.tsv | head -1)" || return 1
  cp -p "$f" "$f.new" || return 1
  printf 'TKOv3_PLANTED_1\tPLANTED\t1\t1\t1\t1\n' >> "$f.new" && mv "$f.new" "$f"
}

# the provenance gate reads its paths from arguments, so it gets a wrapper that puts
# them inside whichever copy RESULTS points at
prov_check() {
  local rid
  rid="$("$PY" - "$RESULTS" <<'PY'
import json, glob, sys
print(json.load(open(sorted(glob.glob(sys.argv[1] + "/isogenic/*/provenance.json"))[0]))["run_id"])
PY
)" || return 1
  "$PY" "$WORKFLOW/jobs/provenance.py" verify \
        "$RESULTS/prepared/screens.txt" "$RESULTS/isogenic" "$RESULTS/prepared" \
        "$rid" "$BAGEL_SEED" 0
}

echo "=== damaged-input tests, $(date -I)"
echo "    results under test: $SRC"
# fingerprint results/ now; nothing in this script may change it (see the note above)
FP_BEFORE="$SANDBOX/results_before.txt"; FP_AFTER="$SANDBOX/results_after.txt"
find "$SRC/" -type f -printf '%P\t%s\t%T@\n' | sort > "$FP_BEFORE"
run_case altered_score      d_score       "$PY" "$WORKFLOW/checks/compare_isogenic_to_authors.py"
run_case truncated_table    d_truncate    "$PY" "$WORKFLOW/checks/compare_isogenic_to_authors.py"
run_case shifted_normZ      d_normz       "$PY" "$WORKFLOW/checks/compare_chemogenomic_to_authors.py"
run_case deleted_claim_gene d_claim_gene  "$PY" "$WORKFLOW/steps/17_claim_check.py"
run_case wrong_run_identifier d_provenance  prov_check
run_case edited_prepared_input d_prep_hash   prov_check
echo
find "$SRC/" -type f -printf '%P\t%s\t%T@\n' | sort > "$FP_AFTER"
if ! diff -q "$FP_BEFORE" "$FP_AFTER" > /dev/null; then
  fail=$((fail+1))
  echo "   FAIL  results/ was modified by this run; it must not be. Changed:"
  diff "$FP_BEFORE" "$FP_AFTER" | grep '^[<>]' | awk -F'\t' '{print "         " $1}' | sort -u | head -20
fi
echo "   $pass passed, $fail failed"
[ "$fail" -eq 0 ] || exit 1
echo "   every check went red on damaged input, and passed on an undamaged copy"
