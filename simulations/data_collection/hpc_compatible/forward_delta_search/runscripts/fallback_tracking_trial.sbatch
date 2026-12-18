#!/bin/bash
#SBATCH --job-name=fds-fallback
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=test
#SBATCH --account=phys030424

set -euo pipefail

FORWARD_DIR="${FDS_FORWARD_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
FORWARD_DIR="$(cd "$FORWARD_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/fallback_tracking_trial/run_fallback_trial.jl"

[[ -f "$TASK_SCRIPT" && -f "$BOUNDARY_DIR/Project.toml" ]] || {
    echo "Fallback trial script or boundary-search project is missing." >&2
    exit 1
}
[[ -n "${FDS_CAMPAIGN_ROOT:-}" && -d "$FDS_CAMPAIGN_ROOT" ]] || {
    echo "FDS_CAMPAIGN_ROOT must name an existing campaign directory." >&2
    exit 1
}

set +u
source /etc/profile
set -u
module load languages/julia/1.10.3

export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

cd "$FORWARD_DIR"
echo "[fallback_trial] N=${FDS_SYSTEM_SIZE:-500} job=${SLURM_JOB_ID:-unknown}"
echo "[fallback_trial] campaign=$FDS_CAMPAIGN_ROOT"
echo "[fallback_trial] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"

exec julia --project="$BOUNDARY_DIR" "$TASK_SCRIPT"
