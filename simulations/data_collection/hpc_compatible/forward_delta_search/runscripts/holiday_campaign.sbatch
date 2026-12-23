#!/bin/bash
#SBATCH --job-name=holiday-gap
#SBATCH --partition=compute
#SBATCH --account=phys030424
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=128G
#SBATCH --time=14-00:00:00
#SBATCH --requeue

set -euo pipefail

[[ $# == 5 ]] || { echo "Expected FORWARD_DIR ROOT RATIO METHOD POLICY" >&2; exit 1; }
forward_dir="$1"
root="$2"
ratio="$3"
method="$4"
policy="$5"
boundary_dir="$forward_dir/../boundary_search"
[[ -f "$forward_dir/holiday_campaign.jl" && -f "$boundary_dir/Project.toml" ]] || {
    echo "Missing campaign runner or Julia project" >&2; exit 1;
}
[[ -d "$root" && -n "${SLURM_ARRAY_TASK_ID:-}" ]] || {
    echo "Campaign root and array task ID are required" >&2; exit 1;
}

set +u
source /etc/profile
module load languages/julia/1.10.3
set -u

export JULIA_NUM_THREADS=12
export OPENBLAS_NUM_THREADS=2
export MKL_NUM_THREADS=2
export OMP_NUM_THREADS=2
export JULIA_NUM_PRECOMPILE_TASKS=1

cd "$forward_dir"
echo "Starting $ratio $method $policy task=$SLURM_ARRAY_TASK_ID root=$root"
exec julia --project="$boundary_dir" "$forward_dir/holiday_campaign.jl" \
    "$ratio" "$method" "$policy" "$root"
