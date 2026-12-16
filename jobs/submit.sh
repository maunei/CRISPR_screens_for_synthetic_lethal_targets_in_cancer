#!/bin/bash
# Submits a job file with the account and notification address from settings.sh.
# #SBATCH directives cannot contain shell variables, so the job files hold only the
# placeholders <ACCOUNT> and <ADDRESS>; these flags supply the real values. Use this rather than
# editing the job files on another system.
#   usage:  jobs/submit.sh jobs/03_isogenic_array.sbatch
set -u
W="$(cd "$(dirname "$(dirname "${BASH_SOURCE[0]}")")" && pwd)"
export WORKFLOW="$W"
source "$W/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
job="${1:?usage: jobs/submit.sh <job file> [extra sbatch options...]}"
shift                       # anything further is passed to sbatch, e.g. --dependency
# One run identity per launch, issued here and passed to every stage. It cannot come from
# the outputs: a stale run leaves well-formed outputs whose hashes verify, so only an
# identifier minted outside them distinguishes this execution. Export RUN_ID yourself to
# attach a later stage to an earlier run.
RUN_ID="${RUN_ID:-$(date -u +%Y%m%dT%H%M%SZ)-$(hostname -s)-$$}"
echo "RUN_ID=${RUN_ID}"
# Some environments (the Claude Science service among them) do not carry the scheduler on
# PATH, where bash reports only "sbatch: command not found" from inside this script.
SBATCH_BIN="$(command -v sbatch || true)"
[ -n "$SBATCH_BIN" ] || SBATCH_BIN=/opt/software/slurm/bin/sbatch
[ -x "$SBATCH_BIN" ] || { echo "FATAL: sbatch not found on PATH or at $SBATCH_BIN" >&2; exit 1; }

cd "$W" || exit 1
if [ -n "${NOTIFY_EMAIL:-}" ]; then
  "$SBATCH_BIN" --account="$SLURM_ACCOUNT" --mail-user="$NOTIFY_EMAIL" \
         --export=ALL,WORKFLOW="$W",RUN_ID="$RUN_ID" "$@" "$job"
else
  # No address, no notices. Some sites refuse any --mail-user that is not a full address,
  # even with --mail-type=NONE, so the job is submitted without its two mail lines.
  sed '/^#SBATCH --mail-/d' "$job" | \
  "$SBATCH_BIN" --account="$SLURM_ACCOUNT" \
         --export=ALL,WORKFLOW="$W",RUN_ID="$RUN_ID" "$@"
fi
