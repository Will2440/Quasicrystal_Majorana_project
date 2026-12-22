#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
SBATCH_SCRIPT="$FORWARD_DIR/runscripts/rho3_peak_scaling_stress.sbatch"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/rho3_size_scaling/run_rho3_peak_scaling_stress.jl"
SIZES=(1250 1500)

usage() {
    cat >&2 <<EOF
Usage:
  $0 step1 [campaign-directory] [sbatch options...]
  $0 step2 campaign-directory [sbatch options...]

Step 1 creates a fine targeted-Delta map. Run step 2 only after both step-1
jobs complete; it adds full-mu references around the selected local peaks.
EOF
    exit 2
}

[[ $# -ge 1 ]] || usage
STEP="$1"
shift
[[ "$STEP" == "step1" || "$STEP" == "step2" ]] || usage

if [[ "$STEP" == "step1" ]]; then
    if [[ $# -ge 1 && "$1" != --* ]]; then
        CAMPAIGN_ROOT="$1"
        shift
        if [[ "$CAMPAIGN_ROOT" != /* ]]; then
            CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
        fi
    else
        STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
        CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho3_peak_scaling_stress_$STAMP"
    fi
else
    [[ $# -ge 1 && "$1" != --* ]] || usage
    CAMPAIGN_ROOT="$1"
    shift
    if [[ "$CAMPAIGN_ROOT" != /* ]]; then
        CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
    fi
    [[ -d "$CAMPAIGN_ROOT" ]] || {
        echo "Step 2 requires an existing campaign directory: $CAMPAIGN_ROOT" >&2
        exit 1
    }
fi

mkdir -p "$CAMPAIGN_ROOT/logs"
for N in "${SIZES[@]}"; do
    mkdir -p "$CAMPAIGN_ROOT/N$N"
    if [[ "$STEP" == "step1" &&
          -e "$CAMPAIGN_ROOT/N$N/step1_fine_delta/fine_delta_curve.csv" ]]; then
        echo "Step 1 output already exists for N=$N; choose a fresh campaign directory." >&2
        exit 1
    fi
done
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

for N in "${SIZES[@]}"; do
    export FDS_SYSTEM_SIZE="$N"
    export FDS_CAMPAIGN_ROOT="$CAMPAIGN_ROOT"
    if [[ "$STEP" == "step1" ]]; then
        julia --startup-file=no --history-file=no \
            --project="$BOUNDARY_DIR" "$TASK_SCRIPT" step1 --validate-only
    else
        julia --startup-file=no --history-file=no \
            --project="$BOUNDARY_DIR" "$TASK_SCRIPT" step2 --plan-only
        julia --startup-file=no --history-file=no \
            --project="$BOUNDARY_DIR" "$TASK_SCRIPT" step2 --validate-only
    fi
done

SBATCH_ARGS=("$@")
TIME_OVERRIDE=false
TIME_LIMIT="36:00:00"
for ((index=0; index<${#SBATCH_ARGS[@]}; index++)); do
    case "${SBATCH_ARGS[index]}" in
        --time)
            TIME_OVERRIDE=true
            if (( index + 1 < ${#SBATCH_ARGS[@]} )); then
                TIME_LIMIT="${SBATCH_ARGS[index + 1]}"
            fi
            ;;
        --time=*)
            TIME_OVERRIDE=true
            TIME_LIMIT="${SBATCH_ARGS[index]#--time=}"
            ;;
    esac
done
if [[ "$TIME_OVERRIDE" == false ]]; then
    SBATCH_ARGS+=("--time=$TIME_LIMIT")
fi

for N in "${SIZES[@]}"; do
    JOB_ID="$(sbatch --parsable \
        --job-name="rho3-stress-${STEP}-N${N}" \
        --export="ALL,FDS_FORWARD_DIR=$FORWARD_DIR,FDS_CAMPAIGN_ROOT=$CAMPAIGN_ROOT,FDS_SYSTEM_SIZE=$N,FDS_STRESS_STEP=$STEP" \
        --output="$CAMPAIGN_ROOT/logs/${STEP}_N${N}_%j.out" \
        --error="$CAMPAIGN_ROOT/logs/${STEP}_N${N}_%j.err" \
        "${SBATCH_ARGS[@]}" "$SBATCH_SCRIPT")"
    JOB_ID="${JOB_ID%%;*}"
    printf 'Submitted rho=3 peak stress: step=%s N=%s job=%s time_limit=%s\n' \
        "$STEP" "$N" "$JOB_ID" "$TIME_LIMIT"
done
printf 'Campaign output: %s\n' "$CAMPAIGN_ROOT"
