#!/bin/bash
#SBATCH --job-name=fds-N1000
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --partition=compute
#SBATCH --account=phys030424

set -euo pipefail

FORWARD_DIR="${FDS_FORWARD_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
FORWARD_DIR="$(cd "$FORWARD_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/uniform_chain_transition_curve/run_n1000_rho_array_task.jl"

[[ -f "$FORWARD_DIR/master.jl" ]] || {
    echo "Forward-Delta search directory not found: $FORWARD_DIR" >&2
    exit 1
}
[[ -f "$TASK_SCRIPT" && -f "$BOUNDARY_DIR/Project.toml" ]] || {
    echo "Array task script or boundary-search project is missing." >&2
    exit 1
}
[[ -n "${FDS_CAMPAIGN_ROOT:-}" ]] || {
    echo "FDS_CAMPAIGN_ROOT must be set by the submission wrapper." >&2
    exit 1
}
[[ -n "${FDS_ARRAY_CONFIG:-}" && -f "$FDS_ARRAY_CONFIG" ]] || {
    echo "FDS_ARRAY_CONFIG must name the rho-array Julia config." >&2
    exit 1
}
[[ -n "${SLURM_ARRAY_TASK_ID:-}" ]] || {
    echo "This script must be submitted as a Slurm array." >&2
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
echo "[n1000_rho_array] job=${SLURM_ARRAY_JOB_ID:-unknown} task=$SLURM_ARRAY_TASK_ID"
echo "[n1000_rho_array] campaign=$FDS_CAMPAIGN_ROOT"
echo "[n1000_rho_array] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"

exec julia --project="$BOUNDARY_DIR" "$TASK_SCRIPT"
