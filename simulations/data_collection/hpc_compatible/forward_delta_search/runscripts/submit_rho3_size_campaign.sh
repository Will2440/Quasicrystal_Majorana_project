#!/bin/bash

set -euo pipefail

FORWARD_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SUBMIT_SCRIPT="$FORWARD_DIR/runscripts/submit_rho3_size_sweep.sh"
DEFAULT_SIZES=(500 750 1000 1250 1500 1750 2000)

usage() {
    echo "Usage: $0 [campaign-directory] [N ...]" >&2
    echo "Default N values: ${DEFAULT_SIZES[*]} (each must satisfy 500 <= N <= 2000)" >&2
    exit 2
}

if [[ $# -eq 0 ]]; then
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho3_size_scaling_$(date +%Y-%m-%d_%H-%M-%S)"
    SIZES=("${DEFAULT_SIZES[@]}")
elif [[ "$1" =~ ^[1-9][0-9]*$ ]]; then
    CAMPAIGN_ROOT="$FORWARD_DIR/runs/rho3_size_scaling_$(date +%Y-%m-%d_%H-%M-%S)"
    SIZES=("$@")
else
    CAMPAIGN_ROOT="$1"
    shift
    [[ "$CAMPAIGN_ROOT" != --* ]] || usage
    if [[ "$CAMPAIGN_ROOT" != /* ]]; then
        CAMPAIGN_ROOT="$FORWARD_DIR/$CAMPAIGN_ROOT"
    fi
    if [[ $# -eq 0 ]]; then
        SIZES=("${DEFAULT_SIZES[@]}")
    else
        SIZES=("$@")
    fi
fi

(( ${#SIZES[@]} > 0 )) || usage
for ((index = 0; index < ${#SIZES[@]}; index++)); do
    N="${SIZES[index]}"
    [[ "$N" =~ ^[1-9][0-9]*$ ]] ||
        { echo "N must be a positive integer: $N" >&2; exit 2; }
    (( N % 2 == 0 )) || { echo "N must be even: $N" >&2; exit 2; }
    (( N >= 500 && N <= 2000 )) ||
        { echo "N must satisfy 500 <= N <= 2000: $N" >&2; exit 2; }
    for ((previous = 0; previous < index; previous++)); do
        [[ "${SIZES[previous]}" != "$N" ]] ||
            { echo "N values must be unique: $N" >&2; exit 2; }
    done
done

mkdir -p "$CAMPAIGN_ROOT/logs"
CAMPAIGN_ROOT="$(cd "$CAMPAIGN_ROOT" && pwd)"
for N in "${SIZES[@]}"; do
    if [[ -e "$CAMPAIGN_ROOT/N$N" ]]; then
        echo "Refusing to overwrite existing size directory: $CAMPAIGN_ROOT/N$N" >&2
        exit 1
    fi
done

printf 'Submitting rho=3 size campaign: %s\n' "$CAMPAIGN_ROOT"
printf 'System sizes: %s\n' "${SIZES[*]}"
for N in "${SIZES[@]}"; do
    bash "$SUBMIT_SCRIPT" "$N" "$CAMPAIGN_ROOT"
done
