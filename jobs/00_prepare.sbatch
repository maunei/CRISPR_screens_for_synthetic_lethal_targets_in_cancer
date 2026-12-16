#!/bin/bash
#SBATCH --job-name=p790r2_prepare
#SBATCH --account=<ACCOUNT>       # replaced at submission by jobs/submit.sh
#SBATCH --time=01:30:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=<ADDRESS>     # replaced at submission by jobs/submit.sh

# Clean run, stage 1: verify the inputs, then prepare the count matrices.
source "${WORKFLOW:?must be exported by jobs/submit.sh}/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
module --force purge
module load StdEnv/2023
unset PYTHONPATH

LOGS_BASE="${LOGS}"
timestamp="$(date +'%Y-%m-%d_%H-%M-%S')"
LOGDIR="${LOGS_BASE}/${SLURM_JOB_ID}_p790r2_prepare_${timestamp}"
mkdir -p "$LOGDIR"
cp "${BASH_SOURCE[0]}" "$LOGDIR/" 2>/dev/null || true

echo "[$(date)] Starting p790r2_prepare"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "LOGDIR: ${LOGDIR}"
cd "$WORKFLOW" || exit 1

echo "[$(date)] verify_inputs"
bash input/verify_inputs.sh 2>&1 | tee "${LOGDIR}/verify_inputs.log"
vrc=${PIPESTATUS[0]}
[ "$vrc" -eq 0 ] || { echo "FATAL: verify_inputs.sh exited $vrc" >&2; exit 1; }

echo "[$(date)] 01_prepare_isogenic"
"$PY" steps/01_prepare_isogenic.py 2>&1 | tee "${LOGDIR}/01_prepare_isogenic.log"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "FATAL: step 01 failed" >&2; exit 1; }

echo "[$(date)] 02_prepare_chemogenomic"
"$PY" steps/02_prepare_chemogenomic.py 2>&1 | tee "${LOGDIR}/02_prepare_chemogenomic.log"
[ "${PIPESTATUS[0]}" -eq 0 ] || { echo "FATAL: step 02 failed" >&2; exit 1; }

n=$(wc -l < "${RESULTS}/prepared/screens.txt")
[ "$n" -eq 15 ] || { echo "FATAL: screens.txt has $n lines, expected 15" >&2; exit 1; }
echo "[$(date)] Finished p790r2_prepare: $n screens prepared"
