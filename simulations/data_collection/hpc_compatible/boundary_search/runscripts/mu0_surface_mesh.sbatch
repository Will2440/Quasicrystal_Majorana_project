#!/bin/bash
#SBATCH --job-name=mu0_surface_mesh
#SBATCH --output=logs/mu0_surface_mesh_%A_%a.out
#SBATCH --error=logs/mu0_surface_mesh_%A_%a.err
#SBATCH --array=1-61%1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH --mem=16G

set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
BOUNDARY_DIR="$(cd "${BOUNDARY_SEARCH_DIR:-$SUBMIT_DIR}" && pwd)"
if [[ ! -f "$BOUNDARY_DIR/Project.toml" || ! -f "$BOUNDARY_DIR/master.jl" ]]; then
  echo "Expected Project.toml and master.jl in $BOUNDARY_DIR; submit from boundary_search or set BOUNDARY_SEARCH_DIR." >&2
  exit 1
fi

set +u
source /etc/profile
set -u
module load languages/julia/1.10.3

export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$JULIA_NUM_THREADS"
export MKL_NUM_THREADS="$JULIA_NUM_THREADS"
export OMP_NUM_THREADS="$JULIA_NUM_THREADS"
export BOUNDARY_SEARCH_DIR="$BOUNDARY_DIR"

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
exec julia --project="$BOUNDARY_DIR" \
  "$BOUNDARY_DIR/optimisation_notes/mu0_surface_mesh.jl" "$@"
