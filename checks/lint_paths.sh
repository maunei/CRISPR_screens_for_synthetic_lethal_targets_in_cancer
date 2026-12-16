#!/bin/bash
# Fails if any step, job or check contains an absolute filesystem path.
#
# This is the check that matters. The runtime guard in settings.sh cannot catch a
# step that ignores RESULTS entirely and writes to a path of its own - which is
# exactly what happened on 14 Dec 2026, when a replicate run wrote into the
# original project tree. Only reading the code catches that, so it is read here.
set -u
W="$(cd "$(dirname "$(dirname "${BASH_SOURCE[0]}")")" && pwd)"
bad=0
while IFS= read -r hit; do
  echo "   $hit"; bad=$((bad+1))
done < <(grep -nE '(^|[^A-Za-z0-9_])/(project|scratch|home|mnt)/' \
           "$W"/steps/* "$W"/jobs/* "$W"/checks/*.py 2>/dev/null \
         | grep -vE ':\s*#' | grep -vE '^\S+:[0-9]+:\s*(#|--)' \
         | sed "s|$W/||")
if [ "$bad" -gt 0 ]; then
  echo "   FAIL: $bad absolute path(s) in workflow code. Paths must come from settings.sh."
  exit 1
fi
echo "   ok: no absolute paths in steps, jobs or checks"

# Undefined-root check: repath left some steps referring to a removed `A` variable.
# A NameError at runtime is a poor way to find that, so it is found here instead.
undef=0
for f in "$W"/steps/*.py "$W"/checks/*.py; do
  grep -qE 'os\.path\.join\(A,|% A\b|\bA \+ "' "$f" 2>/dev/null || continue
  grep -qE '^A = ' "$f" && continue
  echo "   undefined root 'A' used in $(basename "$f")"; undef=$((undef+1))
done
[ "$undef" -gt 0 ] && { echo "   FAIL: $undef file(s) use an undefined path root"; exit 1; }
echo "   ok: no undefined path roots"

# A setting that is imported and never used is false documentation: it reads as though
# settings.yaml is honoured. CONTROLS was imported by four steps and used by none until
# 15 Dec 2026 (review finding F6).
# Parsed with python's ast, not grep: the import is written over two lines, so a
# single-line `grep "import.*CONTROLS"` never matched and this rule silently passed
# everything, printing "ok: every imported setting is used" without having checked one.
unused=$("${PY:-python3}" - "$W" <<'PYLINT'
import ast, pathlib, sys
bad = 0
for f in sorted((pathlib.Path(sys.argv[1]) / "steps").glob("*.py")):
    try:
        tree = ast.parse(f.read_text())
    except SyntaxError as e:
        # A file that will not parse is a failure, not something to skip: skipping
        # it let a comment-inside-an-expression pass this check. (Review round 3.)
        print("   %s does not parse: %s" % (f.name, e), file=sys.stderr)
        bad += 1
        continue
    imported = {a.asname or a.name
                for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module == "_paths"
                for a in n.names}
    used = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
    used |= {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    for sym in sorted(imported & {"CONTROLS", "TOP_N", "BAGEL_SEED"}):
        # an import binds the name too, so count real uses only
        if sum(1 for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == sym) == 0:
            print("   %s imported but never used in %s" % (sym, f.name), file=sys.stderr)
            bad += 1
print(bad)
PYLINT
)
# An empty or non-numeric $unused means the python above did not run. That used to
# fall through to the "ok" line below. (Review round 3.)
case "$unused" in
  ""|*[!0-9]*) echo "   FAIL: the unused-setting check did not run (got: '$unused')"; exit 1 ;;
esac
[ "$unused" -gt 0 ] && { echo "   FAIL: $unused imported-but-unused setting(s)"; exit 1; }
echo "   ok: every imported setting is used"

# Rule 4: every step file must be named by some job file. steps/18_seed_stability.py was
# written on 15 Dec 2026 and wired into nothing: the workflow looked complete while that
# step contributed no output at all. Shell line-continuations are joined before matching -
# a first version of this audit stopped at the first newline and wrongly reported five
# steps as unwired.
unwired=$("$PY" - <<'PYEOF'
import glob, os, re
flat = ""
for j in sorted(glob.glob("jobs/*.sbatch")) + sorted(glob.glob("jobs/*.sh")):
    flat += re.sub(r"\\\s*\n\s*", " ", open(j).read()) + "\n"
listed = set(re.findall(r"\b(\d\d_[a-z_0-9]+)", flat))
have = {os.path.basename(p).rsplit(".", 1)[0] for p in glob.glob("steps/[0-9]*")}
print(" ".join(sorted(have - listed)))
PYEOF
)
if [ -n "$unwired" ]; then
  echo "   FAIL: step(s) run by no job: $unwired"
  exit 1
fi
echo "   ok: every step file is named by a job"
