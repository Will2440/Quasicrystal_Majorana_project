module SliceBoundaryData

using CSV
using DataFrames
using JLD2
include(joinpath(@__DIR__, "..", "..", "..", "data_collection", "hpc_compatible",
    "boundary_search", "core", "storage.jl"))
using .BoundaryStorage: unpack_table

export load_transitions, load_slice_summary, load_samples, available_slices, sweep_axis,
    load_exclusions, load_onset_brackets, has_run_data, has_run_table, trivial_gap_counts,
    leading_step_edge_indices

function sweep_axis(summary)
    :sweep_parameter in propertynames(summary) || return :rho
    parameters = unique(collect(skipmissing(summary.sweep_parameter)))
    isempty(parameters) && return :rho
    length(parameters) == 1 || error("Mixed sweep parameters in slice summary")
    parameter = only(parameters)
    parameter in ("rho", "Delta") || error("Unknown sweep parameter: $parameter")
    axis = Symbol(parameter)
    axis in propertynames(summary) || error("Missing sweep column: $axis")
    return axis
end

function require_run_dir(run_dir::AbstractString)
    isdir(run_dir) || error("Run directory not found: $run_dir")
    return String(run_dir)
end

function has_run_data(run_dir::AbstractString)
    root = require_run_dir(run_dir)
    return isfile(joinpath(root, "gap_counts.csv")) ||
        has_run_table(root, "slice_summary.csv", "slice_summary_table")
end

function has_run_table(run_dir::AbstractString, csv_name::AbstractString, jld2_key::AbstractString)
    root = require_run_dir(run_dir)
    isfile(joinpath(root, csv_name)) && return true
    for snapshot_name in ("run_summary.jld2", "run_checkpoint.jld2")
        snapshot_path = joinpath(root, snapshot_name)
        isfile(snapshot_path) || continue
        found = JLD2.jldopen(snapshot_path, "r") do file
            haskey(file, jld2_key)
        end
        found && return true
    end
    return false
end

function read_root_table(run_dir::AbstractString, csv_name::AbstractString, jld2_key::AbstractString)
    root = require_run_dir(run_dir)
    csv_path = joinpath(root, csv_name)
    isfile(csv_path) && return CSV.read(csv_path, DataFrame)

    for snapshot_name in ("run_summary.jld2", "run_checkpoint.jld2")
        snapshot_path = joinpath(root, snapshot_name)
        isfile(snapshot_path) || continue
        table = JLD2.jldopen(snapshot_path, "r") do file
            haskey(file, jld2_key) ? unpack_table(read(file, jld2_key)) : nothing
        end
        table === nothing || return table
    end
    error("Neither $csv_name nor JLD2 table '$jld2_key' was found in $root")
end

function load_transitions(run_dir::AbstractString)
    path = joinpath(require_run_dir(run_dir), "transition_boundaries.csv")
    df = read_root_table(run_dir, basename(path), "transition_boundaries_table")
    if !(:slice_index in propertynames(df)) && :sequence_index in propertynames(df)
        rename!(df, :sequence_index => :slice_index)
    end
    required = (:slice_index, :rho, :track_id, :mu, :mu_lo, :mu_hi, :phase_lo, :phase_hi)
    all(name -> name in propertynames(df), required) || error("Unexpected transition table columns in $path")
    sort!(df, [:slice_index, :mu])
    return df
end

function load_slice_summary(run_dir::AbstractString)
    root = require_run_dir(run_dir)
    path = joinpath(root, "slice_summary.csv")
    compact_path = joinpath(root, "gap_counts.csv")
    df = if isfile(path)
        read_root_table(root, basename(path), "slice_summary_table")
    elseif isfile(compact_path)
        CSV.read(compact_path, DataFrame)
    else
        read_root_table(root, basename(path), "slice_summary_table")
    end
    if !(:slice_index in propertynames(df)) && :sequence_index in propertynames(df)
        rename!(df, :sequence_index => :slice_index)
    end
    required = (:slice_index, :rho, :gap_count)
    if !(:n_points in propertynames(df))
        df.n_points = fill(missing, nrow(df))
    end
    all(name -> name in propertynames(df), required) || error("Unexpected slice summary columns in $path")
    sort!(df, :slice_index)
    return df
end

function load_onset_brackets(run_dir::AbstractString; required::Bool=true)
    root = require_run_dir(run_dir)
    csv_path = joinpath(root, "onset_brackets.csv")
    isfile(csv_path) && return CSV.read(csv_path, DataFrame)
    for snapshot_name in ("run_summary.jld2", "run_checkpoint.jld2")
        snapshot_path = joinpath(root, snapshot_name)
        isfile(snapshot_path) || continue
        table = JLD2.jldopen(snapshot_path, "r") do file
            haskey(file, "onset_brackets_table") ?
                unpack_table(read(file, "onset_brackets_table")) : nothing
        end
        table === nothing || return table
    end
    required && error("Onset-bracket data not found in $root")
    return DataFrame()
end

function trivial_gap_counts(summary::AbstractDataFrame)
    counts = Int[]
    for (row_index, value) in enumerate(summary.gap_count)
        ismissing(value) && error("Missing boundary count at slice-summary row $row_index")
        count = try
            Float64(value)
        catch
            error("Invalid boundary count at slice-summary row $row_index: $value")
        end
        isfinite(count) || error("Non-finite boundary count at slice-summary row $row_index: $value")
        rounded = round(count)
        isapprox(count, rounded; atol=1e-6, rtol=1e-8) ||
            error("Boundary count at slice-summary row $row_index is not an integer: $value")
        push!(counts, Int(rounded) - 1)
    end
    return counts
end

function leading_step_edge_indices(counts::AbstractVector{<:Integer})
    isempty(counts) && return Int[]
    indices = Int[1]
    for index in 2:length(counts)
        counts[index] > counts[index - 1] && push!(indices, index)
    end
    return indices
end

function available_slices(run_dir::AbstractString)
    slices_dir = joinpath(require_run_dir(run_dir), "slices")
    isdir(slices_dir) || error("Slices directory not found: $slices_dir")
    execution_to_sequence = Dict{Int,Int}()
    if has_run_data(run_dir)
        summary = load_slice_summary(run_dir)
        if :execution_id in propertynames(summary) && :sequence_index in propertynames(summary)
            execution_to_sequence = Dict(Int(row.execution_id) => Int(row.sequence_index) for row in eachrow(summary))
        end
    end
    found = Tuple{Int,String}[]
    for path in readdir(slices_dir; join=true)
        isdir(path) || continue
        matched = match(r"^slice_(\d+)$", basename(path))
        matched === nothing && continue
        folder_index = parse(Int, matched.captures[1])
        if isempty(execution_to_sequence)
            push!(found, (folder_index, path))
        elseif haskey(execution_to_sequence, folder_index)
            push!(found, (execution_to_sequence[folder_index], path))
        end
    end
    sort!(found; by=first)
    return found
end

function load_samples(run_dir::AbstractString; max_slice_index::Union{Nothing,Int}=nothing)
    frames = DataFrame[]
    for (slice_index, path) in available_slices(run_dir)
        max_slice_index !== nothing && slice_index > max_slice_index && continue
        results_path = joinpath(path, "point_results.csv")
        compact_path = joinpath(path, "slice_data.jld2")
        if isfile(results_path)
            frame = CSV.read(results_path, DataFrame)
        elseif isfile(compact_path)
            frame = unpack_table(JLD2.load(compact_path, "point_results"))
        else
            continue
        end
        isempty(frame) && continue
        if !(:slice_index in propertynames(frame))
            frame.slice_index = fill(slice_index, nrow(frame))
        end
        push!(frames, frame)
    end
    isempty(frames) && return DataFrame(
        slice_index=Int[], rho=Float64[], Delta=Float64[], mu=Float64[], u=Float64[],
        phase_label=Int[], topo_fraction=Float64[], gap_min=Float64[])
    return vcat(frames...; cols=:union)
end

function load_exclusions(run_dir::AbstractString)
    summaries = load_slice_summary(run_dir)
    axis = sweep_axis(summaries)
    values_by_slice = Dict(Int(row.slice_index) => Float64(row[axis]) for row in eachrow(summaries))
    rows = NamedTuple[]
    for (slice_index, path) in available_slices(run_dir)
        exclusions_path = joinpath(path, "excluded_intervals.csv")
        compact_path = joinpath(path, "slice_data.jld2")
        if isfile(exclusions_path)
            frame = CSV.read(exclusions_path, DataFrame)
        elseif isfile(compact_path)
            frame = unpack_table(JLD2.load(compact_path, "excluded_intervals"))
        else
            continue
        end
        for row in eachrow(frame)
            push!(rows, (slice_index=slice_index, sweep_value=values_by_slice[slice_index],
                mu_lo=Float64(row.mu_lo), mu_hi=Float64(row.mu_hi)))
        end
    end
    return isempty(rows) ? DataFrame(slice_index=Int[], sweep_value=Float64[], mu_lo=Float64[], mu_hi=Float64[]) : DataFrame(rows)
end

end # module