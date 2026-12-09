#!/bin/bash
#SBATCH --job-name=mu0_kappa_probe
#SBATCH --output=logs/mu0_kappa_probe_%j.out
#SBATCH --error=logs/mu0_kappa_probe_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --mem=8G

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

export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export BOUNDARY_SEARCH_DIR="$BOUNDARY_DIR"

julia --project="$BOUNDARY_DIR" "$BOUNDARY_DIR/setup_env.jl"
exec julia --project="$BOUNDARY_DIR" \
  "$BOUNDARY_DIR/optimisation_notes/mu0_kappa_epsilon_probe.jl"
