#!/bin/bash
#SBATCH --job-name=p790r2_downstream
#SBATCH --account=<ACCOUNT>       # replaced at submission by jobs/submit.sh
#SBATCH --time=03:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=<ADDRESS>     # replaced at submission by jobs/submit.sh

# Clean run, stage 3: every analysis step after the isogenic array, then the checks.
source "${WORKFLOW:?must be exported by jobs/submit.sh}/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
module --force purge
module load StdEnv/2023
unset PYTHONPATH

LOGS_BASE="${LOGS}"
timestamp="$(date +'%Y-%m-%d_%H-%M-%S')"
LOGDIR="${LOGS_BASE}/${SLURM_JOB_ID}_p790r2_downstream_${timestamp}"
mkdir -p "$LOGDIR"
cp "${BASH_SOURCE[0]}" "$LOGDIR/" 2>/dev/null || true

echo "[$(date)] Starting p790r2_downstream"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "LOGDIR: ${LOGDIR}"

# Freshness, before anything is read. The expected RUN_ID is given at submission, not read
# back from the outputs being judged: a complete stale run leaves outputs whose own hashes
# verify perfectly.
: "${RUN_ID:?submit.sh must issue RUN_ID; run the stages through jobs/submit.sh}"
echo "[$(date)] verifying provenance for run ${RUN_ID}"
"$PY" "${WORKFLOW}/jobs/provenance.py" verify \
    "${RESULTS}/prepared/screens.txt" "${RESULTS}/isogenic" "${RESULTS}/prepared" \
    "${RUN_ID}" "${BAGEL_SEED}" 0 \
  || { echo "FATAL: provenance verification failed - the isogenic outputs are not from this run" >&2; exit 1; }
cd "$WORKFLOW" || exit 1

# the array must have produced all 15 screens before anything here runs
got=$(ls -d "${RESULTS}"/isogenic/*/cca/*.cca.tsv 2>/dev/null | wc -l)
[ "$got" -eq 15 ] || { echo "FATAL: ${got} CCA tables, expected 15 - did the array finish?" >&2; exit 1; }
echo "   array output present: ${got}/15 CCA tables"

run () {   # run <label> <command...>
  echo "[$(date)] $1"
  shift
  "$@" 2>&1 | tee "${LOGDIR}/$(printf '%s' "$1" | tr -c 'A-Za-z0-9_.-' '_').log"
  rc=${PIPESTATUS[0]}
  [ "$rc" -eq 0 ] || { echo "FATAL: exited $rc" >&2; exit 1; }
}

for s in 04_screen_qc 05_hit_tables 06_recurrence 07_control_artefact 08_densities \
         09_depmap_groups 10_chronos 11_concordance 12_isogenic_vs_depmap 13_depmap_power; do
  echo "[$(date)] ${s}"
  "$PY" "steps/${s}.py" > "${LOGDIR}/${s}.log" 2>&1 \
    || { echo "FATAL: ${s} failed, see ${LOGDIR}/${s}.log" >&2; tail -5 "${LOGDIR}/${s}.log" >&2; exit 1; }
done

echo "[$(date)] 14_chemogenomic"
bash steps/14_chemogenomic.sh > "${LOGDIR}/14_chemogenomic.log" 2>&1 \
  || { echo "FATAL: step 14 failed" >&2; tail -5 "${LOGDIR}/14_chemogenomic.log" >&2; exit 1; }

echo "[$(date)] 15_stage_baseediting"
"$PY" steps/15_stage_baseediting.py > "${LOGDIR}/15_stage_baseediting.log" 2>&1 \
  || { echo "FATAL: step 15 failed" >&2; exit 1; }

echo "[$(date)] 16_deseq2"
"$RSCRIPT" steps/16_deseq2.R > "${LOGDIR}/16_deseq2.log" 2>&1 \
  || { echo "FATAL: step 16 failed" >&2; tail -5 "${LOGDIR}/16_deseq2.log" >&2; exit 1; }

echo "[$(date)] 17_claim_check"
"$PY" steps/17_claim_check.py > "${LOGDIR}/17_claim_check.log" 2>&1 \
  || { echo "FATAL: step 17 failed" >&2; exit 1; }

echo "[$(date)] === checks ==="
# The exit codes are the point of the checks: printing and discarding them made this
# job report success even when every check failed.
fails=0
for chk in "bash checks/lint_paths.sh" \
           "$PY checks/compare_isogenic_to_authors.py" \
           "$PY checks/compare_chemogenomic_to_authors.py"; do
  name=$(printf '%s' "$chk" | awk '{print $NF}' | xargs basename)
  $chk > "${LOGDIR}/${name}.log" 2>&1
  rc=$?
  if [ "$rc" -eq 0 ]; then echo "   ${name}: ok"
  else echo "   ${name}: FAILED (exit $rc)"; tail -6 "${LOGDIR}/${name}.log" | sed 's/^/      /'; fails=$((fails+1)); fi
done
tail -4 "${LOGDIR}/compare_isogenic_to_authors.py.log" 2>/dev/null
if [ "$fails" -gt 0 ]; then
  echo "[$(date)] FATAL: ${fails} check(s) failed" >&2
  exit 1
fi

echo "[$(date)] Finished p790r2_downstream"
