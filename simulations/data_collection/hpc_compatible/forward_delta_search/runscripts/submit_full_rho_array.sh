#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/rho_array_full.sbatch"
ARRAY_CONFIG="$FORWARD_DIR/config/rho_array_full.jl"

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
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho_interpolation_N${N}_$STAMP"
fi
TIME_SET=false
MEM_SET=false
for option in "$@"; do
    case "$option" in
        --time|--time=*) TIME_SET=true ;;
        --mem|--mem=*|--mem-per-cpu|--mem-per-cpu=*) MEM_SET=true ;;
    esac
done
if (( N >= 5000 )) && [[ "$TIME_SET" == false ]]; then
    echo "For N >= 5000, provide an explicit Slurm --time option." >&2
    exit 2
fi
if (( N >= 10000 )) && [[ "$MEM_SET" == false ]]; then
    echo "For N >= 10000, provide an explicit Slurm --mem option." >&2
    exit 2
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
TASK_COUNT="$(FDS_SYSTEM_SIZE="$N" julia --startup-file=no --history-file=no \
    --project="$BOUNDARY_DIR" -e '
        cfg = include(ARGS[1])
        cfg[:N] == parse(Int, ENV["FDS_SYSTEM_SIZE"]) ||
            error("Array config N does not match FDS_SYSTEM_SIZE")
        haskey(cfg, :rho_values) || error("Config is missing :rho_values")
        println(length(cfg[:rho_values]))
    ' "$ARRAY_CONFIG")"
[[ "$TASK_COUNT" =~ ^[1-9][0-9]*$ ]] ||
    { echo "Could not read a positive rho_values count from $ARRAY_CONFIG." >&2; exit 1; }

CONCURRENCY="${FDS_ARRAY_CONCURRENCY:-$TASK_COUNT}"
[[ "$CONCURRENCY" =~ ^[1-9][0-9]*$ ]] ||
    { echo "FDS_ARRAY_CONCURRENCY must be a positive integer." >&2; exit 2; }
(( CONCURRENCY <= TASK_COUNT )) ||
    { echo "Concurrency cannot exceed the $TASK_COUNT rho tasks." >&2; exit 2; }

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
cd "$FORWARD_DIR"
JOB_ID="$(sbatch --parsable \
    --array="1-${TASK_COUNT}%${CONCURRENCY}" \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_ARRAY_CONFIG=$ARRAY_CONFIG,FDS_SYSTEM_SIZE=$N" \
    --output="$CAMPAIGN_ROOT/logs/rho_N${N}_%A_%a.out" \
    --error="$CAMPAIGN_ROOT/logs/rho_N${N}_%A_%a.err" \
    "$@" "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted full rho array: N=%s job=%s tasks=%s concurrency=%s\n' \
    "$N" "$JOB_ID" "$TASK_COUNT" "$CONCURRENCY"
printf 'Campaign output: %s\n' "$CAMPAIGN_ROOT"
