#!/usr/bin/env bash

# Source this file to define boundary_gapcount_copy and boundary_tar_gz.

boundary_gapcount_copy() (
    if (( $# < 1 || $# > 2 )); then
        printf 'Usage: boundary_gapcount_copy RUN_OR_BATCH_DIR [DESTINATION_DIR]\n' >&2
        return 2
    fi

    local source_dir destination project_dir project_candidate helper_dir staging_dir
    source_dir=$(cd -- "$1" && pwd -P) || {
        printf 'Source directory not found: %s\n' "$1" >&2
        return 1
    }

    destination=${2:-"${source_dir}_gap_counts_minimal"}
    if [[ "$destination" != /* ]]; then
        destination="$PWD/$destination"
    fi
    [[ ! -e "$destination" ]] || {
        printf 'Destination already exists: %s\n' "$destination" >&2
        return 1
    }
    case "$destination/" in
        "$source_dir/"*)
            printf 'Destination must not be inside the source directory.\n' >&2
            return 2
            ;;
    esac

    helper_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P) || return 1
    if [[ -n ${BOUNDARY_SEARCH_DIR:-} ]]; then
        project_candidate=$BOUNDARY_SEARCH_DIR
    else
        for project_candidate in \
            "$helper_dir" \
            "$helper_dir/.." \
            "$helper_dir/../simulations/data_collection/hpc_compatible/boundary_search"; do
            if [[ -f "$project_candidate/Project.toml" && -f "$project_candidate/core/storage.jl" ]]; then
                break
            fi
        done
    fi
    if [[ ! -f "$project_candidate/Project.toml" || ! -f "$project_candidate/core/storage.jl" ]]; then
        printf 'Boundary-search project not found at: %s\n' "$project_candidate" >&2
        return 1
    fi
    project_dir=$(cd -- "$project_candidate" && pwd -P) || {
        printf 'Cannot resolve boundary-search project directory: %s\n' "$project_candidate" >&2
        return 1
    }
    command -v julia >/dev/null 2>&1 || {
        printf 'Julia is required; load the cluster Julia module and try again.\n' >&2
        return 1
    }

    local destination_parent
    destination_parent=$(dirname -- "$destination")
    mkdir -p -- "$destination_parent" || return 1
    destination_parent=$(cd -- "$destination_parent" && pwd -P) || return 1
    destination="$destination_parent/$(basename -- "$destination")"
    [[ ! -e "$destination" ]] || {
        printf 'Destination already exists: %s\n' "$destination" >&2
        return 1
    }
    case "$destination/" in
        "$source_dir/"*)
            printf 'Destination must not be inside the source directory.\n' >&2
            return 2
            ;;
    esac

    staging_dir=$(mktemp -d "${destination}.tmp.XXXXXX") || return 1
    trap 'rm -rf -- "$staging_dir"' EXIT

    BOUNDARY_SEARCH_DIR="$project_dir" julia --project="$project_dir" -e '
        using CSV, DataFrames, JLD2

        source_root, output_root = ARGS
        has_snapshot(path) = isfile(joinpath(path, "run_summary.jld2")) ||
            isfile(joinpath(path, "run_checkpoint.jld2"))
        run_dirs = if has_snapshot(source_root)
            [source_root]
        else
            sort(filter(path -> isdir(path) && has_snapshot(path),
                [joinpath(source_root, name) for name in readdir(source_root)]))
        end
        isempty(run_dirs) && error("No run_summary.jld2 or run_checkpoint.jld2 found")

        function write_gap_counts(run_dir, output_dir)
            snapshot = joinpath(run_dir, "run_summary.jld2")
            isfile(snapshot) || (snapshot = joinpath(run_dir, "run_checkpoint.jld2"))
            results = JLD2.load(snapshot, "results")
            table = DataFrame(
                sequence_index=Int[],
                execution_id=Int[],
                rho=Float64[],
                Delta=Float64[],
                gap_count=Int[],
            )
            for (index, row) in enumerate(results)
                push!(table, (index, Int(row.execution_id), Float64(row.rho),
                    Float64(row.Delta), Int(row.gap_count)))
            end
            mkpath(output_dir)
            CSV.write(joinpath(output_dir, "gap_counts.csv"), table)
            provenance = joinpath(run_dir, "array_values.txt")
            isfile(provenance) && cp(provenance, joinpath(output_dir, "array_values.txt"))
        end

        for run_dir in run_dirs
            output_dir = run_dir == source_root ? output_root :
                joinpath(output_root, basename(run_dir))
            write_gap_counts(run_dir, output_dir)
        end
        open(joinpath(output_root, "README.txt"), "w") do file
            write(file, "gap_counts.csv contains one row per completed slice: sequence_index, execution_id, rho, Delta, and gap_count.\n")
            write(file, "gap_count is the number of phase-0 runs along the localizer search coordinate, not a spectral eigenvalue-gap count.\n")
            write(file, "Only run-level results and optional array_values.txt were retained; per-point slice data was omitted.\n")
        end
    ' "$source_dir" "$staging_dir" || return 1

    [[ ! -e "$destination" ]] || {
        printf 'Destination appeared during processing: %s\n' "$destination" >&2
        return 1
    }
    mv -T -- "$staging_dir" "$destination" || return 1
    printf 'Minimal gap-count copy created: %s\n' "$destination"
)