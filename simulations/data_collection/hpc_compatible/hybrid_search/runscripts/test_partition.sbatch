#!/bin/bash
#SBATCH --job-name=hybrid_boundary_test
#SBATCH --output=logs/hybrid_boundary_test_%j.out
#SBATCH --error=logs/hybrid_boundary_test_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH --mem=12G
#SBATCH --partition=test
#SBATCH --account=phys030424

set -euo pipefail

if [[ $# -gt 1 ]]; then
  echo "Usage: sbatch runscripts/test_partition.sbatch [config_path]" >&2
  exit 1
fi

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
HYBRID_DIR="${HYBRID_SEARCH_DIR:-$SUBMIT_DIR}"
HYBRID_DIR="$(cd "$HYBRID_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$HYBRID_DIR/../boundary_search" && pwd)"
CONFIG_PATH="${1:-$HYBRID_DIR/config/test_partition.jl}"
if [[ "$CONFIG_PATH" != /* ]]; then
  CONFIG_PATH="$SUBMIT_DIR/$CONFIG_PATH"
fi

if [[ ! -f "$BOUNDARY_DIR/Project.toml" || ! -f "$HYBRID_DIR/master.jl" ]]; then
  echo "Expected hybrid_search and boundary_search directories; submit from hybrid_search or set HYBRID_SEARCH_DIR." >&2
  exit 1
fi
if [[ ! -f "$CONFIG_PATH" ]]; then
  echo "Configuration not found: $CONFIG_PATH" >&2
  exit 1
fi

set +u
source /etc/profile
set -u
module load languages/julia/1.10.3

export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
echo "[hybrid test] Config: $CONFIG_PATH"
echo "[hybrid test] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"
julia --project="$BOUNDARY_DIR" "$HYBRID_DIR/master.jl" "$CONFIG_PATH"
