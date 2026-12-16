#!/bin/bash
#SBATCH --job-name=p790_fetch
#SBATCH --account=<ACCOUNT>       # replaced at submission by jobs/submit.sh
#SBATCH --time=03:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=<ADDRESS>     # replaced at submission by jobs/submit.sh

# Stage 1 of the workflow: fetch every input, then verify it against the recorded
# checksums. About 2.2 GB from three sources (Mendeley, bioRxiv, figshare) and 20-40
# minutes. Both scripts are idempotent: a file already present and non-empty is left
# alone, so an interrupted fetch resumes where it stopped.
#
# This runs as a batch job rather than interactively because the download outlives a
# typical interactive session, and because the fetch must be part of the recorded
# workflow: it is the first thing a new clone does, and the step most likely to break
# as the deposits age.

set -u
module --force purge
module load StdEnv/2023
source "${WORKFLOW:?must be exported by submit.sh}/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }

timestamp="$(date +'%Y-%m-%d_%H-%M-%S')"
LOGDIR="${LOGS}/${SLURM_JOB_ID}_p790_fetch_${timestamp}"
mkdir -p "$LOGDIR"
cp "${BASH_SOURCE[0]}" "$LOGDIR/" 2>/dev/null || true

echo "[$(date)] Starting p790_fetch"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "LOGDIR: ${LOGDIR}"
echo "DATA: ${DATA}"

cd "$WORKFLOW" || exit 1

echo "[$(date)] fetching"
bash input/fetch_data.sh 2>&1 | tee "${LOGDIR}/fetch_data.log"
rc=${PIPESTATUS[0]}
[ "$rc" -eq 0 ] || { echo "FATAL: fetch_data.sh exited $rc" >&2; exit 1; }

echo "[$(date)] verifying"
bash input/verify_inputs.sh 2>&1 | tee "${LOGDIR}/verify_inputs.log"
rc=${PIPESTATUS[0]}
[ "$rc" -eq 0 ] || { echo "FATAL: verify_inputs.sh exited $rc - inputs are not as recorded" >&2; exit 1; }

echo "[$(date)] Finished p790_fetch"
