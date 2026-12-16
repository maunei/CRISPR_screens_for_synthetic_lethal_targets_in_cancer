#!/bin/bash
#SBATCH --job-name=p790_seed_stability
#SBATCH --account=<ACCOUNT>       # replaced at submission by jobs/submit.sh
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/%x_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=<ADDRESS>     # replaced at submission by jobs/submit.sh

# Optional stage: how far the BAGEL2 seed moves the result, and whether screen quality
# predicts it. Writes the seed-comparison figures and table under results/seed_stability/, which
# until 15 Dec 2026 came from a one-off script with no counterpart in any workflow tree.
#
# It needs a second pass of the isogenic array under a different seed. Run in this order:
#   sbatch --export=ALL,SEED_OVERRIDE=99,OUTBASE_OVERRIDE=$RESULTS/isogenic_seed99 \
#          jobs/03_isogenic_array.sbatch
#   jobs/submit.sh jobs/05_seed_stability.sbatch        # once that array has finished
#
# steps/18 refuses to run on a partial seed-99 tree, so a premature launch fails loudly
# rather than reporting a correlation over however many screens happen to be present.

set -u
module --force purge
module load StdEnv/2023
source "${WORKFLOW:?must be exported by submit.sh}/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }

timestamp="$(date +'%Y-%m-%d_%H-%M-%S')"
LOGDIR="${LOGS}/${SLURM_JOB_ID}_p790_seed_stability_${timestamp}"
mkdir -p "$LOGDIR"
cp "${BASH_SOURCE[0]}" "$LOGDIR/" 2>/dev/null || true

echo "[$(date)] Starting p790_seed_stability"
echo "Node: ${SLURMD_NODENAME:-$(hostname)}"
echo "Job ID: ${SLURM_JOB_ID}"
echo "LOGDIR: ${LOGDIR}"

cd "$WORKFLOW" || exit 1
"$PY" steps/18_seed_stability.py > "${LOGDIR}/18_seed_stability.log" 2>&1 \
  || { echo "FATAL: 18_seed_stability failed" >&2; tail -8 "${LOGDIR}/18_seed_stability.log" >&2; exit 1; }
tail -20 "${LOGDIR}/18_seed_stability.log"

echo "[$(date)] Finished p790_seed_stability"
