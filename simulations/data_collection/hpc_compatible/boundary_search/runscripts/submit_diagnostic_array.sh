#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: runscripts/submit_diagnostic_array.sh config/diagnostics/array_config.jl [sbatch_options...]" >&2
  exit 1
fi

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$PWD}"
BOUNDARY_DIR="${BOUNDARY_SEARCH_DIR:-$SUBMIT_DIR}"
BOUNDARY_DIR="$(cd "$BOUNDARY_DIR" && pwd)"
CONFIG_PATH="$1"
shift
SBATCH_OPTIONS=("$@")
if [[ "$CONFIG_PATH" != /* ]]; then
  CONFIG_PATH="$SUBMIT_DIR/$CONFIG_PATH"
fi

if [[ ! -f "$CONFIG_PATH" ]]; then
  echo "Configuration not found: $CONFIG_PATH" >&2
  exit 1
fi
if [[ "$CONFIG_PATH" != "$BOUNDARY_DIR"/config/diagnostics/*.jl ]]; then
  echo "Automatic array sizing is supported only for config/diagnostics/*.jl files." >&2
  exit 1
fi
if ! command -v julia >/dev/null 2>&1; then
  echo "Load Julia 1.10.3 before submitting diagnostic arrays." >&2
  exit 1
fi
if ! command -v sbatch >/dev/null 2>&1; then
  echo "sbatch is not available in PATH." >&2
  exit 1
fi

COUNT_OUTPUT="$(
  BOUNDARY_ARRAY_COUNT_ONLY=1 julia --startup-file=no --history-file=no \
    --project="$BOUNDARY_DIR" -e 'include(ARGS[1])' "$CONFIG_PATH" 2>&1
)"
ARRAY_COUNT="$(printf '%s\n' "$COUNT_OUTPUT" |
  awk -F= '/^BOUNDARY_ARRAY_TASK_COUNT=/ { count = $2 } END { print count }')"
if [[ ! "$ARRAY_COUNT" =~ ^[1-9][0-9]*$ ]]; then
  printf '%s\n' "$COUNT_OUTPUT" >&2
  echo "Could not read a positive fixed_values count from $CONFIG_PATH." >&2
  exit 1
fi

cd "$BOUNDARY_DIR"
mkdir -p logs
export BOUNDARY_SEARCH_DIR="$BOUNDARY_DIR"
echo "Submitting $CONFIG_PATH with Slurm array 1-$ARRAY_COUNT"
exec sbatch --array="1-$ARRAY_COUNT" "${SBATCH_OPTIONS[@]}" \
  "$BOUNDARY_DIR/runscripts/boundary_diagnostic_array.sbatch" "$CONFIG_PATH"
