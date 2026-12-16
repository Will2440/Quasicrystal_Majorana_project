#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/n1000_rho_array.sbatch"
RHO_CONFIG="$FORWARD_DIR/config/rho_array_N1000.csv"
TASK_COUNT="$(awk 'NR > 1 && $1 != "" { count++ } END { print count + 0 }' "$RHO_CONFIG")"

usage() {
    echo "Usage: $0 [campaign-directory] [max-concurrent-tasks]" >&2
    exit 2
}

[[ $# -le 2 ]] || usage
CONCURRENCY="${2:-5}"
[[ "$CONCURRENCY" =~ ^[1-9][0-9]*$ ]] ||
    { echo "Concurrency must be a positive integer." >&2; exit 2; }
(( CONCURRENCY <= TASK_COUNT )) ||
    { echo "Concurrency cannot exceed the $TASK_COUNT rho tasks." >&2; exit 2; }

if [[ $# -ge 1 ]]; then
    CAMPAIGN_ROOT="$1"
    if [[ "$CAMPAIGN_ROOT" != /* ]]; then
        CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
    fi
else
    STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho_interpolation_N1000_$STAMP"
fi
mkdir -p "$CAMPAIGN_ROOT/logs"
CAMPAIGN_ROOT="$(cd "$CAMPAIGN_ROOT" && pwd)"

if ! type module >/dev/null 2>&1; then
    set +u
    source /etc/profile
    set -u
fi
if ! type module >/dev/null 2>&1; then
    echo "Lmod's module command is unavailable; initialize the cluster environment first." >&2
    exit 1
fi
module load languages/julia/1.10.3
julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"

cd "$FORWARD_DIR"
JOB_ID="$(sbatch --parsable \
    --array="1-${TASK_COUNT}%${CONCURRENCY}" \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT" \
    --output="$CAMPAIGN_ROOT/logs/n1000_%A_%a.out" \
    --error="$CAMPAIGN_ROOT/logs/n1000_%A_%a.err" \
    "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted N=1000 rho array: job %s, %s tasks, concurrency %s\n' \
    "$JOB_ID" "$TASK_COUNT" "$CONCURRENCY"
printf 'Campaign output: %s\n' "$CAMPAIGN_ROOT"
