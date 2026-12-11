#!/bin/bash
#SBATCH --job-name=hybrid-rho
#SBATCH --ntasks=1
#SBATCH --partition=compute
#SBATCH --account=phys030424
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --time=18:00:00
#SBATCH --output=logs/hybrid_full_%A_%a.out
#SBATCH --error=logs/hybrid_full_%A_%a.err

set -euo pipefail

HYBRID_DIR="${HYBRID_SEARCH_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [[ ! -d "$HYBRID_DIR" ]]; then
    echo "Hybrid search directory not found: $HYBRID_DIR" >&2
    exit 1
fi
HYBRID_DIR="$(cd "$HYBRID_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$HYBRID_DIR/../boundary_search" && pwd)"
if [[ ! -f "$HYBRID_DIR/master.jl" || ! -f "$BOUNDARY_DIR/Project.toml" ]]; then
    echo "Expected hybrid_search and boundary_search directories under $HYBRID_DIR" >&2
    exit 1
fi
cd "$HYBRID_DIR"

if ! type module >/dev/null 2>&1; then
    echo "Lmod's module command is unavailable in this Slurm shell." >&2
    exit 1
fi
module load languages/julia/1.10.3
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-24}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1

exec julia --project="$BOUNDARY_DIR" "$HYBRID_DIR/master.jl" \
    "$HYBRID_DIR/config/n500_full_array_task.jl"
