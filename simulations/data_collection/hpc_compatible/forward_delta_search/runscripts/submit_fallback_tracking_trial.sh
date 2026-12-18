#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/fallback_tracking_trial.sbatch"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/fallback_tracking_trial/run_fallback_trial.jl"
CONFIG="$FORWARD_DIR/config/fallback_tracking_trial.jl"

usage() {
    echo "Usage: $0 [campaign-directory] [system-size]" >&2
    exit 2
}

[[ $# -le 2 ]] || usage

if [[ $# -ge 1 ]]; then
    CAMPAIGN_ROOT="$1"
    if [[ "$CAMPAIGN_ROOT" != /* ]]; then
        CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
    fi
else
    STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/fallback_tracking_N500_$STAMP"
fi

N="${2:-500}"
[[ "$N" =~ ^[1-9][0-9]*$ ]] ||
    { echo "System size must be a positive integer." >&2; exit 2; }
(( N % 2 == 0 )) || { echo "System size must be even." >&2; exit 2; }
[[ -f "$CONFIG" && -f "$TASK_SCRIPT" && -f "$SBATCH_SCRIPT" ]] || {
    echo "Fallback trial configuration or runner is missing." >&2
    exit 1
}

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

FDS_SYSTEM_SIZE="$N" julia --startup-file=no --history-file=no \
    --project="$BOUNDARY_DIR" "$TASK_SCRIPT" --validate-only
julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"

cd "$FORWARD_DIR"
JOB_ID="$(sbatch --parsable \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_SYSTEM_SIZE=$N" \
    --output="$CAMPAIGN_ROOT/logs/fallback_%j.out" \
    --error="$CAMPAIGN_ROOT/logs/fallback_%j.err" \
    "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted fallback tracking trial: job %s, N=%s\n' "$JOB_ID" "$N"
printf 'Campaign output: %s\n' "$CAMPAIGN_ROOT"
