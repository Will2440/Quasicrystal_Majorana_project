#!/bin/bash
set -euo pipefail

forward_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[[ $# -le 1 ]] || { echo "Usage: $0 [new-campaign-directory]" >&2; exit 1; }
command -v sbatch >/dev/null || { echo "sbatch is not available" >&2; exit 1; }
job_script="$forward_dir/runscripts/holiday_campaign.sbatch"
[[ -f "$job_script" && -f "$forward_dir/holiday_campaign.jl" ]] || {
    echo "Campaign scripts are missing" >&2; exit 1;
}

root="${1:-$forward_dir/runs/holiday_N10000_$(date +%Y-%m-%d_%H-%M-%S)}"
if [[ -e "$root" ]]; then
    echo "Campaign path already exists; choose a new directory: $root" >&2
    exit 1
fi
mkdir -p "$root/logs"
root="$(cd "$root" && pwd)"
printf 'ratio\tmethod\tpolicy\tattempt\tjob_id\n' > "$root/submitted.tsv"
echo "Campaign root: $root"

for ratio in gold silver; do
    for method in dense predictive; do
        for policy in fixed delta mu0; do
            name="${ratio}_${method}_${policy}"
            for attempt in 1 2; do
                options=(--parsable --array=0-40)
                if [[ "$attempt" == 2 ]]; then
                    options+=(--dependency="afterany:${parent_job%%;*}")
                fi
                if job_id="$(sbatch "${options[@]}" \
                    --output="$root/logs/${name}_attempt${attempt}_%A_%a.out" \
                    --error="$root/logs/${name}_attempt${attempt}_%A_%a.err" \
                    "$job_script" "$forward_dir" "$root" "$ratio" "$method" "$policy")"; then
                    printf '%s\t%s\t%s\t%s\t%s\n' "$ratio" "$method" "$policy" "$attempt" "$job_id" \
                        >> "$root/submitted.tsv"
                    echo "Submitted $name attempt $attempt: $job_id"
                    parent_job="$job_id"
                else
                    echo "Submission failed for $name attempt $attempt; earlier submissions remain active." >&2
                    echo "See $root/submitted.tsv before submitting anything else." >&2
                    exit 1
                fi
            done
        done
    done
done

echo "Submitted 12 primary arrays and 12 dependent retry arrays, 41 tasks each."
echo "Results and logs: $root"
