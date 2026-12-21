#!/bin/bash
#SBATCH --job-name=rho3-dense-ref
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=18:00:00
#SBATCH --partition=compute
#SBATCH --account=phys030424

set -euo pipefail

FORWARD_DIR="${FDS_FORWARD_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
FORWARD_DIR="$(cd "$FORWARD_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/rho3_size_scaling/run_dense_peak_reference.jl"

[[ -f "$TASK_SCRIPT" && -f "$BOUNDARY_DIR/Project.toml" ]] || {
    echo "Dense reference task script or boundary-search project is missing." >&2
    exit 1
}
[[ -n "${FDS_CAMPAIGN_ROOT:-}" && -d "$FDS_CAMPAIGN_ROOT" ]] || {
    echo "FDS_CAMPAIGN_ROOT must name an existing campaign directory." >&2
    exit 1
}
[[ "${FDS_SYSTEM_SIZE:-}" =~ ^[1-9][0-9]*$ ]] || {
    echo "FDS_SYSTEM_SIZE must be a positive integer." >&2
    exit 1
}

set +u
source /etc/profile
set -u
module load languages/julia/1.10.3

export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-12}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

cd "$FORWARD_DIR"
echo "[rho3_dense_peak_reference] N=$FDS_SYSTEM_SIZE job=${SLURM_JOB_ID:-unknown}"
echo "[rho3_dense_peak_reference] campaign=$FDS_CAMPAIGN_ROOT"
echo "[rho3_dense_peak_reference] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"

exec julia --project="$BOUNDARY_DIR" "$TASK_SCRIPT"
