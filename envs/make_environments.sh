#!/bin/bash
# Builds every environment the workflow needs. About 25 minutes, ~8 GB, ~146,000 files.
# Run once; rerun after a scratch purge. Needs conda (or micromamba) and a compiler.
#
# Three environments, not one, and the reason matters:
#   py    modern Python for OUR analysis code
#   py21  2021-era Python for the AUTHORS' tools. On pandas 3, DrugZ's chained
#         assignment at drugz.py:183 becomes a silent no-op under copy-on-write,
#         so the empirical-Bayes smoothing would vanish with no error. Pinning
#         the era leaves the authors' code untouched, which patching would not.
#   r     R 4.4 with DESeq2 for the base-editing arm
#
# Each conda solve gets its OWN package cache. Two solves sharing one cache
# corrupted it on the first attempt (InvalidArchiveError), which is why these run
# sequentially with separate CONDA_PKGS_DIRS.
set -u
source "$(dirname "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)")/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
mkdir -p "$ENVS"

echo "### $(date -u +%H:%M:%S)  R 4.4 + DESeq2"
CONDA_PKGS_DIRS="$ENVS/.pkgs_r" "$CONDA" create -y -p "$ENVS/r" -c conda-forge -c bioconda \
  r-base=4.4 bioconductor-deseq2 bioconductor-complexheatmap \
  r-ggplot2 r-fitdistrplus r-classint r-actuar r-stringr r-dplyr r-prroc \
  && "$ENVS/r/bin/Rscript" -e 'cat(R.version.string, "\n")' \
  || { echo "R ENVIRONMENT FAILED"; exit 1; }

echo "### $(date -u +%H:%M:%S)  modern Python"
CONDA_PKGS_DIRS="$ENVS/.pkgs_py" "$CONDA" create -y -p "$ENVS/py" -c conda-forge \
  python=3.11 numpy pandas scipy statsmodels scikit-learn click \
  matplotlib-base seaborn openpyxl pypdfium2 \
  && "$ENVS/py/bin/python" -c "import sys; print('python', sys.version.split()[0])" \
  || { echo "PYTHON ENVIRONMENT FAILED"; exit 1; }

echo "### $(date -u +%H:%M:%S)  2021-era Python for the authors' tools"
CONDA_PKGS_DIRS="$ENVS/.pkgs_py21" "$CONDA" create -y -p "$ENVS/py21" -c conda-forge \
  python=3.9 'pandas=1.3' 'numpy=1.21' 'scipy=1.7' 'scikit-learn=1.0' click six \
  || { echo "PY21 ENVIRONMENT FAILED"; exit 1; }
"$ENVS/py21/bin/python" -c "
import sys, pandas, numpy, scipy, sklearn
print('python %s  pandas %s  numpy %s  scipy %s  sklearn %s' %
      (sys.version.split()[0], pandas.__version__, numpy.__version__,
       scipy.__version__, sklearn.__version__))"

echo "### $(date -u +%H:%M:%S)  screen-analysis tools"
mkdir -p "$TOOLS"; cd "$TOOLS" || exit 1
# Pin to the commits recorded in envs/lockfiles/tools_*.txt rather than cloning HEAD.
# All three repositories happen to be dormant - CCA's HEAD has been e7769c4 since
# 2021-01-13 - so today HEAD and the pin coincide. That is luck, not reproducibility:
# a commit pushed tomorrow would silently change every result. (Review finding, 15 Dec 2026.)
LOCK="$(ls -1 "$WORKFLOW"/envs/lockfiles/tools_*.txt 2>/dev/null | sort | tail -1)"
[ -s "$LOCK" ] || { echo "FATAL: no tools lockfile in envs/lockfiles/" >&2; exit 1; }
clone_pinned() {   # repo url  -> clone and check out the commit the lockfile names
  local name="$1" url="$2" sha
  sha=$(awk -v n="$name" '$1 == n {print $2}' "$LOCK")
  [ -n "$sha" ] || { echo "FATAL: $name not in $LOCK" >&2; exit 1; }
  if [ ! -d "$name" ]; then
    git clone -q "$url" "$name" || { echo "FATAL: clone of $name failed" >&2; exit 1; }
  fi
  ( cd "$name" && git checkout -q "$sha" 2>/dev/null ) || {
      echo "FATAL: $name has no commit $sha (lockfile and repository disagree)" >&2; exit 1; }
  local got; got=$(cd "$name" && git rev-parse HEAD)
  [ "$got" = "$sha" ] || { echo "FATAL: $name is at $got, expected $sha" >&2; exit 1; }
}
clone_pinned bagel https://github.com/hart-lab/bagel.git
clone_pinned drugz https://github.com/hart-lab/drugz.git
clone_pinned cca   https://github.com/tohsumi-repare/cca.git
for r in bagel drugz cca; do
  printf "   %-8s %s\n" "$r" "$(cd "$r" && git log -1 --format='%H %ci')"
done
# CCA is GPL-3 C++ and ships no binary. Three programs are needed, not one:
# ccaGatherQC and cleanUpCca must be on PATH or the main program exits with usage.
cd "$TOOLS/cca" && mkdir -p bin
for prog in crisprCountsAnalysis ccaGatherQC cleanUpCca; do
  printf "   compile %-24s " "$prog"
  g++ -Wall -std=c++17 -I src/alglib_include -O3 -DDEBUG -I . -pthread \
    "src/Projects/Repare/${prog}.cpp" -lz -o "bin/$prog" 2> "bin/${prog}.buildlog" \
    && echo OK || { echo FAILED; tail -3 "bin/${prog}.buildlog"; exit 1; }
done
echo "### $(date -u +%H:%M:%S)  done"
echo "Versions actually built are recorded by checks/00_environments.sh"
