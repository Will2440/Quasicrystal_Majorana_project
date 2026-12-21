#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/rho3_dense_peak_reference.sbatch"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/rho3_size_scaling/run_dense_peak_reference.jl"

usage() {
    echo "Usage: $0 N campaign-directory [sbatch options...]" >&2
    exit 2
}

[[ $# -ge 2 ]] || usage
N="$1"
CAMPAIGN_ROOT="$2"
shift 2
[[ "$N" =~ ^[1-9][0-9]*$ ]] ||
    { echo "N must be a positive integer." >&2; exit 2; }
(( N % 2 == 0 )) || { echo "N must be even." >&2; exit 2; }
if [[ "$CAMPAIGN_ROOT" != /* ]]; then
    CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
fi
[[ -f "$CAMPAIGN_ROOT/N$N/transition_curve.csv" &&
   -f "$CAMPAIGN_ROOT/N$N/size_manifest.csv" ]] || {
    echo "Completed N=$N rho=3 size data is missing from $CAMPAIGN_ROOT." >&2
    exit 1
}

OUTPUT_ROOT="$CAMPAIGN_ROOT/N$N/dense_peak_reference"
mkdir -p "$OUTPUT_ROOT/runs" "$CAMPAIGN_ROOT/logs"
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

ESTIMATE_OUTPUT="$(FDS_SYSTEM_SIZE="$N" FDS_CAMPAIGN_ROOT="$CAMPAIGN_ROOT" \
    julia --startup-file=no --history-file=no --project="$BOUNDARY_DIR" \
    "$TASK_SCRIPT" --estimate-only)"
printf '%s\n' "$ESTIMATE_OUTPUT"
ESTIMATED_MINUTES="$(printf '%s\n' "$ESTIMATE_OUTPUT" |
    sed -n 's/^Estimated Slurm walltime minutes (1.5x safety): //p')"
[[ "$ESTIMATED_MINUTES" =~ ^[1-9][0-9]*$ ]] || {
    echo "Could not estimate the N=$N dense-reference walltime." >&2
    exit 1
}

SBATCH_ARGS=("$@")
TIME_OVERRIDE=false
for option in "${SBATCH_ARGS[@]}"; do
    case "$option" in
        --time|--time=*) TIME_OVERRIDE=true ;;
    esac
done
if [[ "$TIME_OVERRIDE" == false ]]; then
    TOTAL_SECONDS=$((ESTIMATED_MINUTES * 60))
    DAYS=$((TOTAL_SECONDS / 86400))
    HOURS=$(((TOTAL_SECONDS % 86400) / 3600))
    MINUTES=$(((TOTAL_SECONDS % 3600) / 60))
    REMAINING_SECONDS=$((TOTAL_SECONDS % 60))
    if (( DAYS > 0 )); then
        TIME_LIMIT="$(printf '%d-%02d:%02d:%02d' \
            "$DAYS" "$HOURS" "$MINUTES" "$REMAINING_SECONDS")"
    else
        TIME_LIMIT="$(printf '%02d:%02d:%02d' \
            "$HOURS" "$MINUTES" "$REMAINING_SECONDS")"
    fi
    SBATCH_ARGS+=("--time=$TIME_LIMIT")
fi

JOB_ID="$(sbatch --parsable \
    --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_SYSTEM_SIZE=$N" \
    --output="$CAMPAIGN_ROOT/logs/dense_reference_N${N}_%j.out" \
    --error="$CAMPAIGN_ROOT/logs/dense_reference_N${N}_%j.err" \
    "${SBATCH_ARGS[@]}" "$SBATCH_SCRIPT")"
JOB_ID="${JOB_ID%%;*}"
printf 'Submitted dense rho=3 reference scan: N=%s job=%s time_limit=%s\n' \
    "$N" "$JOB_ID" "${TIME_LIMIT:-user-specified}"
printf 'Output directory: %s\n' "$OUTPUT_ROOT"
