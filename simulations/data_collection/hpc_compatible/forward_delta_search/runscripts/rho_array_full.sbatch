#!/bin/bash
#SBATCH --job-name=fds-rho-full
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
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/uniform_chain_transition_curve/run_n1000_rho_array_task.jl"

[[ -f "$FORWARD_DIR/master.jl" ]] || {
    echo "Forward-Delta search directory not found: $FORWARD_DIR" >&2
    exit 1
}
[[ -f "$TASK_SCRIPT" && -f "$BOUNDARY_DIR/Project.toml" ]] || {
    echo "Array task script or boundary-search project is missing." >&2
    exit 1
}
[[ -n "${FDS_CAMPAIGN_ROOT:-}" && -d "$FDS_CAMPAIGN_ROOT" ]] || {
    echo "FDS_CAMPAIGN_ROOT must name an existing campaign directory." >&2
    exit 1
}
[[ -n "${FDS_ARRAY_CONFIG:-}" && -f "$FDS_ARRAY_CONFIG" ]] || {
    echo "FDS_ARRAY_CONFIG must name the Julia array config." >&2
    exit 1
}
[[ "${FDS_SYSTEM_SIZE:-}" =~ ^[1-9][0-9]*$ ]] || {
    echo "FDS_SYSTEM_SIZE must be a positive integer." >&2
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
echo "[rho_array_full] N=$FDS_SYSTEM_SIZE job=${SLURM_ARRAY_JOB_ID:-unknown} task=$SLURM_ARRAY_TASK_ID"
echo "[rho_array_full] campaign=$FDS_CAMPAIGN_ROOT"
echo "[rho_array_full] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"

exec julia --project="$BOUNDARY_DIR" "$TASK_SCRIPT"
