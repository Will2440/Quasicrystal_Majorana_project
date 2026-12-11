#!/bin/bash

set -euo pipefail

HYBRID_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$HYBRID_DIR/../boundary_search" && pwd)"
PLANNER="$HYBRID_DIR/analysis/rho_array_campaign.jl"
CONFIG="$HYBRID_DIR/config/n500_full_compute_base.jl"
ARRAY_SCRIPT="$HYBRID_DIR/runscripts/full_compute_rho_array.sbatch"

usage() {
    echo "Usage: $0 start|resume|status <campaign-directory>" >&2
    exit 2
}

[[ $# -eq 2 ]] || usage
ACTION="$1"
CAMPAIGN_ROOT="$2"
[[ "$ACTION" == "start" || "$ACTION" == "resume" || "$ACTION" == "status" ]] || usage

export HYBRID_KAPPA_MODE="${HYBRID_KAPPA_MODE:-mu0_surface}"
export HYBRID_KAPPA_FIXED="${HYBRID_KAPPA_FIXED:-1e-5}"

if [[ "$ACTION" == "start" ]]; then
    mkdir -p "$CAMPAIGN_ROOT"
elif [[ ! -d "$CAMPAIGN_ROOT" ]]; then
    echo "Campaign directory does not exist: $CAMPAIGN_ROOT" >&2
    exit 2
fi
CAMPAIGN_ROOT="$(cd "$CAMPAIGN_ROOT" && pwd)"

mkdir -p "$HYBRID_DIR/logs"
cd "$HYBRID_DIR"
if ! type module >/dev/null 2>&1; then
    echo "Lmod's module command is unavailable in this shell; initialize the cluster environment first." >&2
    exit 1
fi
module load languages/julia/1.10.3

if [[ "$ACTION" == "resume" && -f "$CAMPAIGN_ROOT/.active_job" ]]; then
    ACTIVE_JOB="$(cat "$CAMPAIGN_ROOT/.active_job")"
    if [[ -n "$ACTIVE_JOB" ]]; then
        [[ "$ACTIVE_JOB" =~ ^[0-9]+$ ]] ||
            { echo "Invalid job ID recorded in $CAMPAIGN_ROOT/.active_job: $ACTIVE_JOB" >&2; exit 1; }
        QUEUE_ROWS="$(squeue --me -h -o '%A')" || {
            echo "Could not query your Slurm queue; refusing to risk duplicate tasks" >&2
            exit 1
        }
        if printf '%s\n' "$QUEUE_ROWS" | grep -Eq "^${ACTIVE_JOB}(_|$)"; then
            echo "Campaign array $ACTIVE_JOB is still queued or running; resume after it finishes." >&2
            exit 1
        fi
    fi
fi

RESULT="$(julia --project="$BOUNDARY_DIR" "$PLANNER" "$ACTION" "$CONFIG" "$CAMPAIGN_ROOT")"
if [[ "$ACTION" == "status" ]]; then
    printf '%s\n' "$RESULT"
    exit 0
fi

IFS=$'\t' read -r RESULT_KIND ROUND_INDEX TASKS_CSV TASK_COUNT <<< "$RESULT"
if [[ "$RESULT_KIND" == "COMPLETE" ]]; then
    printf '%s\n' "$RESULT"
    exit 0
fi
[[ "$RESULT_KIND" == "SUBMIT" ]] ||
    { echo "Unexpected campaign planner response: $RESULT" >&2; exit 1; }
[[ "$TASK_COUNT" =~ ^[1-9][0-9]*$ ]] ||
    { echo "Planner returned an invalid task count: $TASK_COUNT" >&2; exit 1; }
CONCURRENCY="${HYBRID_ARRAY_CONCURRENCY:-$TASK_COUNT}"
[[ "$CONCURRENCY" =~ ^[1-9][0-9]*$ ]] ||
    { echo "HYBRID_ARRAY_CONCURRENCY must be a positive integer" >&2; exit 2; }

EXPORTS="ALL,HYBRID_SEARCH_DIR=$HYBRID_DIR,HYBRID_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,HYBRID_TASKS_CSV=$TASKS_CSV,HYBRID_ROUND_INDEX=$ROUND_INDEX,HYBRID_KAPPA_MODE=$HYBRID_KAPPA_MODE,HYBRID_KAPPA_FIXED=$HYBRID_KAPPA_FIXED"
JOB_REFERENCE="$(sbatch --parsable --array="1-${TASK_COUNT}%${CONCURRENCY}" \
    --export="$EXPORTS" "$ARRAY_SCRIPT")"
JOB_ID="${JOB_REFERENCE%%;*}"
printf '%s\n' "$JOB_ID" > "$CAMPAIGN_ROOT/.active_job"
printf 'Submitted round %s: %s rho tasks, array job %s (concurrency %s)\n' \
    "$ROUND_INDEX" "$TASK_COUNT" "$JOB_ID" "$CONCURRENCY"
