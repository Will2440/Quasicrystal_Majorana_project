#!/bin/bash
#SBATCH --job-name=forward_delta
#SBATCH --output=logs/forward_delta_%j.out
#SBATCH --error=logs/forward_delta_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=18:00:00
#SBATCH --mem=64G
#SBATCH --partition=compute
#SBATCH --account=phys030424

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
WORKSPACE="${FORWARD_DELTA_SEARCH_DIR:-$SUBMIT_DIR}"
WORKSPACE="$(cd "$WORKSPACE" && pwd)"
BOUNDARY_DIR="$(cd "$WORKSPACE/../boundary_search" && pwd)"
CONFIG_PATH="${1:-$WORKSPACE/config/n500_rho15.jl}"
if [[ "$CONFIG_PATH" != /* ]]; then
    CONFIG_PATH="$SUBMIT_DIR/$CONFIG_PATH"
fi

[[ -f "$WORKSPACE/master.jl" ]] || {
    echo "Forward-Delta workspace not found: $WORKSPACE" >&2
    exit 1
}
[[ -f "$CONFIG_PATH" ]] || {
    echo "Configuration not found: $CONFIG_PATH" >&2
    exit 1
}

set +u
source /etc/profile
set -u
module load languages/julia/1.10.3

export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
echo "[forward-delta] Config: $CONFIG_PATH"
echo "[forward-delta] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"
julia --project="$BOUNDARY_DIR" "$WORKSPACE/master.jl" "$CONFIG_PATH"
