#!/bin/bash
#SBATCH --job-name=rho3-peak-stress
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=36:00:00
#SBATCH --partition=compute
#SBATCH --account=phys030424

set -euo pipefail

FORWARD_DIR="${FDS_FORWARD_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
FORWARD_DIR="$(cd "$FORWARD_DIR" && pwd)"
BOUNDARY_DIR="$(cd "$FORWARD_DIR/../boundary_search" && pwd)"
TASK_SCRIPT="$FORWARD_DIR/local_diagnostics/rho3_size_scaling/run_rho3_peak_scaling_stress.jl"

[[ -f "$TASK_SCRIPT" && -f "$BOUNDARY_DIR/Project.toml" ]] || {
    echo "Rho=3 peak stress task or boundary-search project is missing." >&2
    exit 1
}
[[ -n "${FDS_CAMPAIGN_ROOT:-}" && -d "$FDS_CAMPAIGN_ROOT" ]] || {
    echo "FDS_CAMPAIGN_ROOT must name an existing campaign directory." >&2
    exit 1
}
[[ "${FDS_SYSTEM_SIZE:-}" =~ ^(1250|1500)$ ]] || {
    echo "FDS_SYSTEM_SIZE must be 1250 or 1500." >&2
    exit 1
}
[[ "${FDS_STRESS_STEP:-}" =~ ^step[12]$ ]] || {
    echo "FDS_STRESS_STEP must be step1 or step2." >&2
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
echo "[rho3_peak_stress] step=$FDS_STRESS_STEP N=$FDS_SYSTEM_SIZE job=${SLURM_JOB_ID:-unknown}"
echo "[rho3_peak_stress] campaign=$FDS_CAMPAIGN_ROOT"
echo "[rho3_peak_stress] JULIA_NUM_THREADS=$JULIA_NUM_THREADS"

exec julia --project="$BOUNDARY_DIR" "$TASK_SCRIPT" "$FDS_STRESS_STEP"
