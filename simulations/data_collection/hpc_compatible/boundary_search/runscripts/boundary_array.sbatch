#!/bin/bash
#SBATCH --job-name=uVarLTolCompL500boundArr
#SBATCH --output=logs/boundary_array_%A_%a.out
#SBATCH --error=logs/boundary_array_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --array=1-3
#SBATCH --time=10:00:00
#SBATCH --mem=100G

set -euo pipefail

if [[ $# -gt 1 || -z ${SLURM_ARRAY_TASK_ID:-} || -z ${SLURM_ARRAY_JOB_ID:-} ]]; then
  echo "Usage: sbatch runscripts/boundary_array.sbatch [array_config_path]" >&2
  exit 1
fi
SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
BOUNDARY_DIR="$(cd "${BOUNDARY_SEARCH_DIR:-$SUBMIT_DIR}" && pwd)"
ARRAY_CONFIG="${1:-$BOUNDARY_DIR/config/array_task_config.jl}"
if [[ "$ARRAY_CONFIG" != /* ]]; then
  ARRAY_CONFIG="$SUBMIT_DIR/$ARRAY_CONFIG"
fi
if [[ ! -f "$ARRAY_CONFIG" ]]; then
  echo "Configuration not found: $ARRAY_CONFIG" >&2
  exit 1
fi
export BOUNDARY_SEARCH_DIR="$BOUNDARY_DIR"
echo "[boundary_array.sbatch] Array $SLURM_ARRAY_JOB_ID, task $SLURM_ARRAY_TASK_ID; config: $ARRAY_CONFIG"
exec bash "$BOUNDARY_DIR/runscripts/boundary_master.sbatch" "$ARRAY_CONFIG"