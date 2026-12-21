#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SUBMIT_SCRIPT="$FORWARD_DIR/runscripts/submit_rho3_dense_peak_reference.sh"
DEFAULT_SIZES=(500 750 1000 1250)
CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho3_size_scaling_full_delta"

usage() {
    echo "Usage: $0 [campaign-directory] [N ...]" >&2
    echo "Default N values: ${DEFAULT_SIZES[*]}" >&2
    exit 2
}

if [[ $# -gt 0 && "$1" != --* && ! "$1" =~ ^[1-9][0-9]*$ ]]; then
    CAMPAIGN_ROOT="$1"
    shift
    [[ "$CAMPAIGN_ROOT" != /* ]] && CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
fi
if [[ $# -eq 0 ]]; then
    SIZES=("${DEFAULT_SIZES[@]}")
else
    SIZES=("$@")
fi

(( ${#SIZES[@]} > 0 )) || usage
for ((index = 0; index < ${#SIZES[@]}; index++)); do
    N="${SIZES[index]}"
    [[ "$N" =~ ^[1-9][0-9]*$ ]] ||
        { echo "N must be a positive integer: $N" >&2; exit 2; }
    (( N % 2 == 0 )) || { echo "N must be even: $N" >&2; exit 2; }
    [[ -f "$CAMPAIGN_ROOT/N$N/transition_curve.csv" ]] || {
        echo "Missing completed transition curve for N=$N in $CAMPAIGN_ROOT." >&2
        exit 1
    }
    for ((previous = 0; previous < index; previous++)); do
        [[ "${SIZES[previous]}" != "$N" ]] ||
            { echo "N values must be unique: $N" >&2; exit 2; }
    done
done

printf 'Submitting dense rho=3 peak reference scans from %s\n' "$CAMPAIGN_ROOT"
printf 'System sizes: %s\n' "${SIZES[*]}"
for N in "${SIZES[@]}"; do
    bash "$SUBMIT_SCRIPT" "$N" "$CAMPAIGN_ROOT"
done
