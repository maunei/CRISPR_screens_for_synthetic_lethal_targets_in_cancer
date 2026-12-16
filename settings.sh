#!/bin/bash
# Settings for the paper-790 reproduction workflow.
# Every script sources this file. These are the only values that should need changing
# on another HPC system.

# This folder, found from the script that sources this file. Must be set before
# the settings.yaml reader below, which looks for the file inside it.
WORKFLOW="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# $USER is unset in non-login shells (sbatch, cron, some MCP/agent shells), which
# silently expanded scratch_root to /scratch//p790. Set it once, here, so both the
# yaml reader and every step see a real value.
USER="${USER:-$(id -un)}"; export USER

# --- read settings.yaml ----------------------------------------------------
# Flat "key: value" pairs. No YAML library: this handles exactly the subset the
# file uses, and fails loudly if a key is missing.
# settings.local.yaml, if present, is read first: it holds the values of one person on one
# computer (account, notification address) and is not part of the repository.
_yaml_get() {
  local key="$1" val f
  val=""
  for f in "$WORKFLOW/settings.local.yaml" "$WORKFLOW/settings.yaml"; do
    # the first file that names the key decides, even with an empty value
    [ -f "$f" ] && grep -qE "^[[:space:]]*${key}[[:space:]]*:" "$f" || continue
    val=$(sed -nE "s/^[[:space:]]*${key}[[:space:]]*:[[:space:]]*(.*[^[:space:]])[[:space:]]*$/\\1/p" "$f" | head -1)
    break
  done
  [ -n "$val" ] || { echo "FATAL: '${key}' missing from settings.yaml" >&2; return 1; }
  # Substitute $USER without eval: eval would execute anything a settings.yaml value
  # contained, including command substitution. (Review F13.)
  printf '%s\n' "${val//\$USER/$USER}"
}

# --- scheduler -------------------------------------------------------------
SLURM_ACCOUNT="$(_yaml_get slurm_account)" || return 1 2>/dev/null || exit 1
NOTIFY_EMAIL="$(_yaml_get notify_email 2>/dev/null)"   # empty: no job notices
case "$SLURM_ACCOUNT" in *yourgroup*)
  echo "FATAL: slurm_account is still the sample value; set it in settings.local.yaml or settings.yaml" >&2
  return 1 2>/dev/null || exit 1 ;; esac
case "$NOTIFY_EMAIL" in *example.org)
  echo "FATAL: notify_email is still the sample value; set it (or leave it empty) in settings.local.yaml or settings.yaml" >&2
  return 1 2>/dev/null || exit 1 ;; esac

# --- where things live -----------------------------------------------------

# Large, rebuildable: environments, compiled tools, intermediates.
# On this system /scratch is purged after 60 days of no access, which is fine:
# envs/make_environments.sh rebuilds all of it.
SCRATCH="${SCRATCH_OVERRIDE:-$(_yaml_get scratch_root)}"

# Inputs and results. Results are small (tables); inputs are ~700 MB.
DATA="${DATA:-$WORKFLOW/input}"
RESULTS="${RESULTS:-$WORKFLOW/results}"
LOGS="${LOGS:-$WORKFLOW/logs}"

# --- environments (created by envs/make_environments.sh) -------------------
ENVS="${ENVS:-$SCRATCH/envs}"
# PY, PY21, RSCRIPT and TOOLS are derived AFTER settings.local.sh is sourced, further
# down: derived here they would be fixed before an override could change ENVS, so a
# settings.local.sh that set ENVS alone left every tool path pointing at the default
# tree. Deriving them earlier makes a build pick up the wrong interpreter while
# reporting the right ENVS. (15 Dec 2026.)
CONDA="${CONDA:-$HOME/miniconda3/bin/conda}"

# --- analysis parameters ---------------------------------------------------
# BAGEL2 seeds itself from the clock by default, so an unseeded run is not
# reproducible: same seed gives identical Bayes factors, a different seed moves
# a noisy screen by r = 0.91 and swaps a third of its top 50. Declared, never defaulted.
BAGEL_SEED="$(_yaml_get bagel_seed)" || return 1 2>/dev/null || exit 1

# Non-targeting controls in TKOv3. Excluded from every hit list: in the
# delta-BAGEL2 metric they rank 1 and 2 in some screens because the Bayes factor
# scales with guide count and these carry 22-96 guides against a typical 4.
CONTROL_LABELS="$(_yaml_get control_labels)" || return 1 2>/dev/null || exit 1

TOP_N="$(_yaml_get top_n)" || return 1 2>/dev/null || exit 1
export SLURM_ACCOUNT NOTIFY_EMAIL WORKFLOW SCRATCH DATA RESULTS LOGS \
       ENVS PY PY21 RSCRIPT TOOLS CONDA BAGEL_SEED CONTROL_LABELS TOP_N
# --- safety ----------------------------------------------------------------
# Every step writes under RESULTS. A step that loses its configuration must fail
# loudly, not write somewhere plausible. On 14 Dec 2026 a replicate run wrote into
# the original project directory because step 01 still held a hard-coded path;
# nothing was lost (the step is deterministic and the bytes matched) but the next
# steps would have overwritten the seeded BAGEL2 results. Hence this check.
# Canonicalise first. A lexical prefix test accepts "$WORKFLOW/../../anywhere", which is
# how this guard was shown to be ineffective (independent review, finding F19, 15 Dec 2026).
# realpath -m resolves .. without requiring the path to exist yet.
# Optional local overrides: reused environments, site tweaks. Sourced BEFORE the
# RESULTS guard below, so an override of RESULTS or LOGS is guarded too, and in
# `if` form rather than `[ -f ] && source`: as the last command of this file that
# form returns 1 when the file is absent, and `source settings.sh` under set -e
# then aborts the caller. That broke step 14 in any tree without a local override.
if [ -f "$WORKFLOW/settings.local.sh" ]; then
  source "$WORKFLOW/settings.local.sh"
fi

# Derived from the effective ENVS, so overriding ENVS alone is enough; a local override
# may still name an interpreter explicitly and it is respected.
PY="${PY:-$ENVS/py/bin/python}"            # modern: our analysis code
PY21="${PY21:-$ENVS/py21/bin/python}"      # 2021-era: the authors' BAGEL2 and DrugZ
RSCRIPT="${RSCRIPT:-$ENVS/r/bin/Rscript}"  # R 4.4 with DESeq2
TOOLS="${TOOLS:-$ENVS/tools}"              # bagel/, drugz/, cca/

_RESULTS_CANON="$(realpath -m "$RESULTS")"
_WORKFLOW_CANON="$(realpath -m "$WORKFLOW")"
case "$_RESULTS_CANON" in
  "$_WORKFLOW_CANON"/*) : ;;
  *) echo "FATAL: RESULTS ($RESULTS -> $_RESULTS_CANON) is not inside WORKFLOW ($_WORKFLOW_CANON)." >&2
     echo "       Refusing to run: a step could write outside this workflow." >&2
     return 1 2>/dev/null || exit 1 ;;
esac

mkdir -p "$RESULTS" "$LOGS"

# Every required setting, checked once here so the callers cannot drift. Until today this
# file printed "FATAL: '<key>' missing from settings.yaml" and still RETURNED 0, because
# only slurm_account had `|| return 1`: a caller could not tell a working configuration
# from a broken one, and `source settings.sh || exit 1` did not help. Reproduced by
# removing bagel_seed from a copy of settings.yaml (rc=0, BAGEL_SEED unset) and fixed
# here. notify_email is deliberately NOT required - README.md:58 documents blanking it to
# silence job mail.
_REQUIRED="WORKFLOW DATA RESULTS LOGS ENVS PY PY21 RSCRIPT TOOLS BAGEL_SEED CONTROL_LABELS TOP_N SCRATCH"
_missing=""
for _v in $_REQUIRED; do
  eval "_val=\${$_v:-}"
  [ -n "$_val" ] || _missing="$_missing $_v"
done
if [ -n "$_missing" ]; then
  echo "FATAL: settings.sh produced empty required setting(s):$_missing" >&2
  return 1 2>/dev/null || exit 1
fi
unset _v _val _missing _REQUIRED
