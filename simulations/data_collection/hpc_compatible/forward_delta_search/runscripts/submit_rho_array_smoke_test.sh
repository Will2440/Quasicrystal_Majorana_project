#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/rho_array_smoke_test.sbatch"
ARRAY_CONFIG="$FORWARD_DIR/config/rho_array_smoke_test.jl"
MAX_CONCURRENCY=5

usage() {
    echo "Usage: $0 [campaign-directory] [max-concurrent-tasks (1-5)]" >&2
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
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho_array_smoke_N64_$STAMP"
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
TASK_COUNT="$(julia --startup-file=no --history-file=no \
    --project="$BOUNDARY_DIR" -e '
        cfg = include(ARGS[1])
        haskey(cfg, :rho_values) || error("Config is missing :rho_values")
        println(length(cfg[:rho_values]))
    ' "$ARRAY_CONFIG")"
[[ "$TASK_COUNT" =~ ^[1-9][0-9]*$ ]] ||
    { echo "Could not read a positive rho_values count from $ARRAY_CONFIG." >&2; exit 1; }
(( TASK_COUNT <= MAX_CONCURRENCY )) ||
    { echo "Smoke-test config has $TASK_COUNT tasks; the test-partition cap is $MAX_CONCURRENCY." >&2; exit 1; }
CONCURRENCY="${2:-$TASK_COUNT}"
[[ "$CONCURRENCY" =~ ^[1-9][0-9]*$ ]] ||
    { echo "Concurrency must be a positive integer." >&2; exit 2; }
(( CONCURRENCY <= TASK_COUNT && CONCURRENCY <= MAX_CONCURRENCY )) ||
    { echo "Concurrency must not exceed $TASK_COUNT tasks or the cap of $MAX_CONCURRENCY." >&2; exit 2; }

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
cd "$FORWARD_DIR"
JOB_ID="$(sbatch --parsable \
    --array="1-${TASK_COUNT}%${CONCURRENCY}" \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_ARRAY_CONFIG=$ARRAY_CONFIG" \
    --output="$CAMPAIGN_ROOT/logs/smoke_%A_%a.out" \
    --error="$CAMPAIGN_ROOT/logs/smoke_%A_%a.err" \
    "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted rho smoke-test array: job %s, %s tasks, concurrency %s\n' \
    "$JOB_ID" "$TASK_COUNT" "$CONCURRENCY"
printf 'Test-partition campaign output: %s\n' "$CAMPAIGN_ROOT"
