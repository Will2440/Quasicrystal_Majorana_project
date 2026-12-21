#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/rho3_size_sweep.sbatch"
CONFIG="$FORWARD_DIR/config/rho3_size_scaling.jl"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/rho3_size_scaling/run_rho3_size_task.jl"

usage() {
    echo "Usage: $0 N [campaign-directory] [sbatch options...]" >&2
    exit 2
}

[[ $# -ge 1 ]] || usage
N="$1"
shift
[[ "$N" =~ ^[1-9][0-9]*$ ]] ||
    { echo "N must be a positive integer." >&2; exit 2; }
(( N % 2 == 0 )) || { echo "N must be even." >&2; exit 2; }

if [[ $# -ge 1 && "$1" != --* ]]; then
    CAMPAIGN_ROOT="$1"
    shift
    if [[ "$CAMPAIGN_ROOT" != /* ]]; then
        CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
    fi
else
    STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho3_size_scaling_$STAMP"
fi
mkdir -p "$CAMPAIGN_ROOT/logs" "$CAMPAIGN_ROOT/N$N"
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
CONFIG_VALUES="$(FDS_SYSTEM_SIZE="$N" julia --startup-file=no --history-file=no \
    --project="$BOUNDARY_DIR" -e '
        include(ARGS[1])
        N = parse(Int, ENV["FDS_SYSTEM_SIZE"])
        settings = rho3_size_scaling_config(N)
        settings[:rho] == 3.0 || error("Unexpected rho")
        println("$(settings[:delta_count]) $(rho3_size_walltime_minutes(N, settings))")
    ' "$CONFIG")"
read -r DELTA_COUNT WALLTIME_MINUTES <<< "$CONFIG_VALUES"
[[ "$DELTA_COUNT" =~ ^[1-9][0-9]*$ &&
   "$WALLTIME_MINUTES" =~ ^[1-9][0-9]*$ ]] || {
    echo "Could not determine rho=3 campaign settings for N=$N." >&2
    exit 1
}
julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"

SBATCH_ARGS=("$@")
TIME_OVERRIDE=false
for option in "${SBATCH_ARGS[@]}"; do
    case "$option" in
        --time|--time=*) TIME_OVERRIDE=true ;;
    esac
done
if [[ "$TIME_OVERRIDE" == false ]]; then
    HOURS=$((WALLTIME_MINUTES / 60))
    MINUTES=$((WALLTIME_MINUTES % 60))
    SBATCH_ARGS+=("--time=$(printf '%02d:%02d:00' "$HOURS" "$MINUTES")")
fi

JOB_ID="$(sbatch --parsable \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_SYSTEM_SIZE=$N" \
    --output="$CAMPAIGN_ROOT/logs/rho3_N${N}_%j.out" \
    --error="$CAMPAIGN_ROOT/logs/rho3_N${N}_%j.err" \
    "${SBATCH_ARGS[@]}" "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted rho=3 size diagnostic: N=%s job=%s delta_frontiers=%s time_limit=%s min\n' \
    "$N" "$JOB_ID" "$DELTA_COUNT" "$WALLTIME_MINUTES"
printf 'Campaign output: %s\n' "$CAMPAIGN_ROOT"
