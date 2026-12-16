#!/usr/bin/env bash

set -euo pipefail

usage() {
    cat >&2 <<'EOF'
Usage: package_campaign_summary.sh <campaign-directory> [output-prefix]

Creates <output-prefix>/ and <output-prefix>.tar.gz beside the campaign.
By default, output-prefix is <campaign-directory>_analysis_bundle.
The bundle contains campaign/task metadata, compact result CSVs, spectral
guide CSVs, extracted per-slice gap/transition summaries, and hybrid Slurm
logs. Large slices/slice_data.jld2 files are read in place and excluded.

The extractor reads every saved JLD2 slice sequentially, so run this from a
compute allocation if the cluster restricts substantial filesystem work on
login nodes. The original campaign is never modified.
EOF
    exit 2
}

[[ $# -ge 1 && $# -le 2 ]] || usage

CAMPAIGN_DIR="$1"
[[ -d "$CAMPAIGN_DIR" ]] || {
    echo "Campaign directory not found: $CAMPAIGN_DIR" >&2
    exit 2
}
CAMPAIGN_DIR="$(cd "$CAMPAIGN_DIR" && pwd -P)"
CAMPAIGN_NAME="$(basename "$CAMPAIGN_DIR")"
HYBRID_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
BOUNDARY_DIR="$(cd "$HYBRID_DIR/../boundary_search" && pwd -P)"

if [[ $# -eq 2 ]]; then
    OUTPUT_PREFIX="$2"
else
    OUTPUT_PREFIX="${CAMPAIGN_DIR}_analysis_bundle"
fi

OUTPUT_PARENT="$(dirname "$OUTPUT_PREFIX")"
OUTPUT_NAME="$(basename "$OUTPUT_PREFIX")"
[[ "$OUTPUT_NAME" != "." && "$OUTPUT_NAME" != "/" ]] || {
    echo "Invalid output prefix: $OUTPUT_PREFIX" >&2
    exit 2
}
mkdir -p "$OUTPUT_PARENT"
OUTPUT_PARENT="$(cd "$OUTPUT_PARENT" && pwd -P)"
OUTPUT_DIR="$OUTPUT_PARENT/$OUTPUT_NAME"
ARCHIVE="$OUTPUT_DIR.tar.gz"

case "$OUTPUT_DIR/" in
    "$CAMPAIGN_DIR/"*)
        echo "Output must be outside the campaign directory." >&2
        exit 2
        ;;
esac
[[ ! -e "$OUTPUT_DIR" && ! -e "$ARCHIVE" ]] || {
    echo "Output already exists; choose a new output prefix: $OUTPUT_PREFIX" >&2
    exit 2
}

TMP_ARCHIVE="$ARCHIVE.tmp.$$"
mkdir -p "$OUTPUT_DIR/$CAMPAIGN_NAME"
cleanup() {
    rm -f -- "$TMP_ARCHIVE"
    rm -rf -- "$OUTPUT_DIR"
}
trap cleanup EXIT

CAMPAIGN_COPY="$OUTPUT_DIR/$CAMPAIGN_NAME"
LOG_DIR="$HYBRID_DIR/logs"

if type module >/dev/null 2>&1 &&
    { ! command -v julia >/dev/null 2>&1 ||
        [[ "$(julia --version 2>&1)" != "julia version 1.10.3" ]]; }; then
    module load languages/julia/1.10.3
fi
command -v julia >/dev/null 2>&1 || {
    echo "Julia is unavailable; load Julia 1.10.3 before running this packager." >&2
    exit 1
}
[[ "$(julia --version 2>&1)" == "julia version 1.10.3" ]] || {
    echo "Julia 1.10.3 is required; load languages/julia/1.10.3 first." >&2
    exit 1
}

julia --project="$BOUNDARY_DIR" \
    "$HYBRID_DIR/useful/summarize_campaign_slices.jl" \
    "$CAMPAIGN_DIR" "$OUTPUT_DIR" "$LOG_DIR"

copy_campaign_file() {
    local source="$1"
    local relative="${source#"$CAMPAIGN_DIR"/}"
    local target="$CAMPAIGN_COPY/$relative"
    mkdir -p "$(dirname "$target")"
    cp -p "$source" "$target"
}

find "$CAMPAIGN_DIR" -type f \( \
    -name campaign_manifest.csv -o \
    -name campaign_status.txt -o \
    -name tasks.csv -o \
    -name retry_tasks.csv -o \
    -name stage_status.txt -o \
    -name rho_refinement_round.csv -o \
    -name point_summary.csv -o \
    -name resolved_delta_onsets.csv -o \
    -name pending_delta_onsets.csv -o \
    -name rho_refinement.csv -o \
    -name effective_config.csv -o \
    -name run_status.txt -o \
    -name latest_run_root.txt -o \
    -name normal_spectrum_rho_*.csv -o \
    -name spectral_gap_labels_rho_*.csv \
    \) -print0 |
while IFS= read -r -d '' source; do
    copy_campaign_file "$source"
done

for metadata in .active_job STOP_REQUESTED; do
    if [[ -f "$CAMPAIGN_DIR/$metadata" ]]; then
        copy_campaign_file "$CAMPAIGN_DIR/$metadata"
    fi
done

if [[ -d "$LOG_DIR" ]]; then
    mkdir -p "$OUTPUT_DIR/slurm_logs"
    find "$LOG_DIR" -maxdepth 1 -type f \( \
        -name 'hybrid_full_*.out' -o -name 'hybrid_full_*.err' \
        \) -print0 |
    while IFS= read -r -d '' source; do
        cp -p "$source" "$OUTPUT_DIR/slurm_logs/"
    done
fi

mkdir -p "$OUTPUT_DIR/provenance"
for source in \
    "$HYBRID_DIR/config/n500_full_compute_base.jl" \
    "$HYBRID_DIR/config/n500_full_array_task.jl" \
    "$HYBRID_DIR/../boundary_search/data/kappa_mu0_surface_N500.csv"; do
    if [[ -f "$source" ]]; then
        cp -p "$source" "$OUTPUT_DIR/provenance/"
    fi
done

cat > "$OUTPUT_DIR/README.txt" <<EOF
Hybrid campaign analysis bundle

Campaign: $CAMPAIGN_NAME

Included:
- campaign and per-round manifests/status, including task manifests
- point summaries, resolved/pending Delta onset tables, and rho refinement tables
- normal-state spectra and IDOS spectral-gap labels
- per-run effective configurations and run status
- reconstructed per-slice gap counts, transition brackets, and bounded trivial intervals
- per-slice comparison with scan-complete stdout records where available
- hybrid Slurm stdout/stderr logs (all hybrid_full_* logs in the repository logs directory)
- campaign config files and, if present, the N=500 mu=0 kappa surface

Excluded:
- slices/slice_data.jld2 and other raw per-mu scan data, which account for most
  of the campaign storage. The JLD2 files are read sequentially in place to
  create compact scan summaries; no source files are changed or deleted.

The original campaign directory was not modified.
EOF

{
    printf 'Bundle file inventory (relative paths):\n'
    find "$OUTPUT_DIR" -type f ! -name BUNDLE_CONTENTS.txt -print |
        LC_ALL=C sort
} > "$OUTPUT_DIR/BUNDLE_CONTENTS.txt"

tar -czf "$TMP_ARCHIVE" -C "$OUTPUT_PARENT" "$OUTPUT_NAME"
mv "$TMP_ARCHIVE" "$ARCHIVE"
trap - EXIT

printf 'Bundle directory: %s\n' "$OUTPUT_DIR"
printf 'Archive: %s\n' "$ARCHIVE"
du -sh "$OUTPUT_DIR" "$ARCHIVE"
