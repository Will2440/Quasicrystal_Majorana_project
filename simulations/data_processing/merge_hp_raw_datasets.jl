#!/usr/bin/env julia

using JLD2
using DataFrames
using Printf

const FIRST_DELTA_COUNT = 6
const FIRST_DELTA_CUTOFF = 0.088

function usage()
    println("Usage: julia merge_hp_raw_datasets.jl <dense-first-source> <full-second-source> [output_directory]")
end

function load_results_dataframe(path::AbstractString)
    data = JLD2.load(path)
    key = haskey(data, "results_df") ? "results_df" : haskey(data, :results_df) ? :results_df : nothing
    isnothing(key) && error("Missing results_df in $path")
    return DataFrame(data[key])
end

function value_tag(value::Real)
    text = replace(@sprintf("%.12g", value), "." => "p")
    text = replace(text, "e+" => "e")
    text = replace(text, "e-" => "emin")
    return text
end

function save_results_dataframe(path::AbstractString, df::DataFrame)
    JLD2.save(path, Dict("results_df" => df))
end

function unique_deltas(folder::AbstractString)
    files = sort(filter(name -> endswith(name, ".jld2") || endswith(name, ".bson"), readdir(folder)))
    isempty(files) && error("No JLD2 or BSON files found in $folder")

    deltas = Set{Float64}()
    for filename in files
        if endswith(filename, ".jld2")
            df = load_results_dataframe(joinpath(folder, filename))
        else
            error("BSON source support requires results_df conversion; source is not JLD2: $(joinpath(folder, filename))")
        end
        for value in df.Delta
            push!(deltas, Float64(value))
        end
    end
    return sort(collect(deltas))
end

function common_name_prefix(name::AbstractString)
    index = findfirst("_Delta(", name)
    isnothing(index) && return name
    return name[1:(first(index) - 1)]
end

function suffix_after_delta(name::AbstractString)
    index = findfirst("_Delta(", name)
    isnothing(index) && return ""
    close_index = findnext('_', name, last(index) + 1)
    isnothing(close_index) && return ""
    return name[close_index:end]
end

function default_output_name(dense_path::AbstractString, full_path::AbstractString,
                             retained_deltas::Vector{Float64}, full_deltas::Vector{Float64})
    dense_name = basename(dense_path)
    prefix = common_name_prefix(dense_name)
    suffix = suffix_after_delta(dense_name)
    first_tag = "first$(FIRST_DELTA_COUNT)_through_$(replace(@sprintf("%.12g", maximum(retained_deltas)), "." => "p"))"
    full_tag = "plus_full_$(replace(@sprintf("%.12g", minimum(full_deltas)), "." => "p"))_to_$(replace(@sprintf("%.12g", maximum(full_deltas)), "." => "p"))"
    return "$(prefix)_Delta($(first_tag)_$(full_tag))$(suffix)_merged"
end

function merge_datasets(dense_path::AbstractString, full_path::AbstractString,
                        output_path::AbstractString)
    dense_path = abspath(dense_path)
    full_path = abspath(full_path)
    output_path = abspath(output_path)

    isdir(dense_path) || error("Dense source directory not found: $dense_path")
    isdir(full_path) || error("Full source directory not found: $full_path")
    output_path == dense_path && error("Output directory cannot be the dense source")
    output_path == full_path && error("Output directory cannot be the full source")
    ispath(output_path) && error("Output path already exists: $output_path")

    all_deltas = unique_deltas(dense_path)
    length(all_deltas) >= FIRST_DELTA_COUNT || error("Dense source has fewer than $FIRST_DELTA_COUNT unique Delta values")
    retained_deltas = all_deltas[1:FIRST_DELTA_COUNT]
    all(delta <= FIRST_DELTA_CUTOFF || isapprox(delta, FIRST_DELTA_CUTOFF; atol=1e-4, rtol=0.0) for delta in retained_deltas) || error(
        "Retained Delta values exceed the cutoff $FIRST_DELTA_CUTOFF: $(retained_deltas)"
    )
    full_deltas = unique_deltas(full_path)

    duplicates = intersect(Set(retained_deltas), Set(full_deltas))
    isempty(duplicates) || error("Source datasets overlap at Delta values: $(sort(collect(duplicates)))")

    mktempdir(dirname(output_path); prefix=".hp_merge_") do staging
        dense_files = sort(filter(name -> endswith(name, ".jld2"), readdir(dense_path)))
        full_files = sort(filter(name -> endswith(name, ".jld2"), readdir(full_path)))

        kept_files = 0
        kept_rows = 0
        dense_rows = 0

        for (source_tag, source_folder, source_files, selected_deltas) in (
                ("dense", dense_path, dense_files, retained_deltas),
                ("full", full_path, full_files, full_deltas),
            )
            for filename in source_files
                source_path = joinpath(source_folder, filename)
                df = load_results_dataframe(source_path)
                required = ("N", "t_n", "mu", "Delta", "sequence_id", "mp")
                missing_columns = filter(column -> !(column in names(df)), required)
                isempty(missing_columns) || error("Missing required columns $missing_columns in $source_path")

                selected_df = filter(row -> Float64(row.Delta) in Set(Float64.(selected_deltas)), df)
                source_tag == "dense" && (dense_rows += nrow(df))
                isempty(selected_df) && continue

                target_name = "$(source_tag)_$(filename)"
                save_results_dataframe(joinpath(staging, target_name), selected_df)
                kept_files += 1
                kept_rows += nrow(selected_df)
            end
        end

        combined_delta_values = sort(vcat(retained_deltas, full_deltas))
        open(joinpath(staging, "merge_info.md"), "w") do io
            println(io, "# Merged HP raw dataset")
            println(io)
            println(io, "- Dense source: `$(dense_path)`")
            println(io, "- Retained from dense source: first $(FIRST_DELTA_COUNT) Delta values")
            println(io, "- Dense Delta cutoff: $(FIRST_DELTA_CUTOFF)")
            println(io, "- Retained dense Delta values: $(join([@sprintf("%.12g", value) for value in retained_deltas], ", "))")
            println(io, "- Full source Delta values: $(join([@sprintf("%.12g", value) for value in full_deltas], ", "))")
            println(io, "- Combined Delta values: $(join([@sprintf("%.12g", value) for value in combined_delta_values], ", "))")
            println(io, "- Files written: $(kept_files)")
            println(io, "- Rows written: $(kept_rows)")
            println(io)
            println(io, "The merge copies/filters JLD2 `results_df` tables without recomputing measurements. Each output file retains the original DataFrame schema and only has the selected rows.")
        end

        mkpath(dirname(output_path))
        mv(staging, output_path)
    end

    println("Created merged raw dataset: $output_path")
    println("Dense source Delta values retained: $(join([@sprintf("%.12g", value) for value in retained_deltas], ", "))")
    println("Full source Delta values retained: $(join([@sprintf("%.12g", value) for value in full_deltas], ", "))")
    println("Combined Delta values: $(join([@sprintf("%.12g", value) for value in sort(vcat(retained_deltas, full_deltas))], ", "))")
    return output_path
end

function main()
    length(ARGS) in (2, 3) || begin
        usage()
        error("Two source directories and an optional output directory are required")
    end

    dense_path, full_path = ARGS[1], ARGS[2]
    if length(ARGS) == 3
        output_path = ARGS[3]
    else
        retained = unique_deltas(dense_path)[1:FIRST_DELTA_COUNT]
        full = unique_deltas(full_path)
        output_path = joinpath(
            dirname(abspath(dense_path)),
            default_output_name(dense_path, full_path, retained, full),
        )
    end

    merge_datasets(dense_path, full_path, output_path)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
