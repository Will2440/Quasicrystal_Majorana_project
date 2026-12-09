#!/usr/bin/env julia

using CSV
using DataFrames
using Printf
using Plots
include(joinpath(@__DIR__, "slice_data.jl"))
using .SliceBoundaryData

function usage()
    println("Usage: julia plot_delta_gap_plateaus.jl <array_dataset_directory> [--rho all|VALUE] [--max-gap-index N] [--output-dir PATH]")
end

function parse_args(args)
    if any(argument -> argument in ("--help", "-h"), args)
        usage()
        exit(0)
    end
    isempty(args) && (usage(); error("Array dataset directory required"))
    dataset_dir = abspath(args[1])
    rho_selection = "all"
    max_gap_index = 20
    output_dir = nothing
    index = 2
    while index <= length(args)
        argument = args[index]
        if argument == "--rho"
            index += 1
            index <= length(args) || error("--rho requires 'all' or a numeric rho value")
            rho_selection = lowercase(args[index]) == "all" ? "all" : args[index]
            if rho_selection != "all"
                parsed_rho = tryparse(Float64, rho_selection)
                parsed_rho !== nothing && isfinite(parsed_rho) ||
                    error("--rho requires 'all' or a finite numeric rho value")
            end
        elseif startswith(argument, "--rho=")
            value = split(argument, "="; limit=2)[2]
            rho_selection = lowercase(value) == "all" ? "all" : value
            if rho_selection != "all"
                parsed_rho = tryparse(Float64, rho_selection)
                parsed_rho !== nothing && isfinite(parsed_rho) ||
                    error("--rho requires 'all' or a finite numeric rho value")
            end
        elseif argument == "--max-gap-index"
            index += 1
            index <= length(args) || error("--max-gap-index requires a positive integer")
            max_gap_index = something(tryparse(Int, args[index]), 0)
            max_gap_index > 0 || error("--max-gap-index requires a positive integer")
        elseif startswith(argument, "--max-gap-index=")
            max_gap_index = something(tryparse(Int, split(argument, "="; limit=2)[2]), 0)
            max_gap_index > 0 || error("--max-gap-index requires a positive integer")
        elseif argument == "--output-dir"
            index += 1
            index <= length(args) || error("--output-dir requires a path")
            output_dir = abspath(args[index])
        elseif startswith(argument, "--output-dir=")
            output_dir = abspath(split(argument, "="; limit=2)[2])
        else
            error("Unknown option: $argument")
        end
        index += 1
    end
    output_dir === nothing && (output_dir = joinpath(dataset_dir, "staircase"))
    return dataset_dir, rho_selection, max_gap_index, output_dir
end

function load_delta_tasks(dataset_dir::AbstractString)
    isdir(dataset_dir) || error("Array dataset directory not found: $dataset_dir")
    tasks = NamedTuple[]
    for path in filter(isdir, readdir(dataset_dir; join=true))
        SliceBoundaryData.has_run_table(path, "slice_summary.csv", "slice_summary_table") || continue
        SliceBoundaryData.has_run_table(path, "transition_boundaries.csv", "transition_boundaries_table") || continue
        summary = load_slice_summary(path)
        sweep_axis(summary) == :Delta || continue
        isempty(summary) && continue
        rho_values = Float64.(summary.rho)
        all(isfinite, rho_values) || error("Non-finite rho values in $summary_path")
        all(value -> isapprox(value, first(rho_values); atol=1e-10, rtol=1e-9), rho_values) ||
            error("Task contains more than one rho value: $path")
        push!(tasks, (rho=first(rho_values), path=path))
    end
    isempty(tasks) && error("No fixed-rho Delta-sweep task directories found in $dataset_dir")
    sort!(tasks; by=task -> task.rho)
    for index in 2:length(tasks)
        isapprox(tasks[index - 1].rho, tasks[index].rho; atol=1e-10, rtol=1e-9) &&
            error("More than one task directory found for rho=$(tasks[index].rho)")
    end
    return tasks
end

function select_delta_tasks(tasks, rho_selection::AbstractString)
    rho_selection == "all" && return collect(enumerate(tasks))
    rho = something(tryparse(Float64, rho_selection), NaN)
    isfinite(rho) || error("Invalid rho selection: $rho_selection")
    index = findfirst(task -> isapprox(task.rho, rho; atol=1e-10, rtol=1e-8), tasks)
    index === nothing && error("rho=$rho is not in the dataset. Available rho values: $(join((task.rho for task in tasks), ", "))")
    return [(index, tasks[index])]
end

function trivial_intervals(transitions::AbstractDataFrame, slice_index::Integer)
    rows = sort(filter(row -> row.slice_index == slice_index, transitions), :mu)
    intervals = NamedTuple[]
    for index in 1:(nrow(rows) - 1)
        values = (rows.mu[index], rows.phase_hi[index], rows.mu[index + 1], rows.phase_lo[index + 1])
        any(ismissing, values) && continue
        if rows.phase_hi[index] == 0 && rows.phase_lo[index + 1] == 0
            push!(intervals, (mu_center=(Float64(rows.mu[index]) + Float64(rows.mu[index + 1])) / 2,))
        end
    end
    return intervals
end

function unmatched_interval_indices(previous, current)
    old_count, current_count = length(previous), length(current)
    current_count >= old_count || error("Bounded trivial interval count decreased unexpectedly")
    old_count == 0 && return collect(1:current_count)

    costs = fill(Inf, old_count + 1, current_count + 1)
    matched = falses(old_count + 1, current_count + 1)
    costs[1, :] .= 0.0
    for old_index in 1:old_count, current_index in 1:current_count
        skip_cost = costs[old_index + 1, current_index]
        match_cost = costs[old_index, current_index] +
            abs(previous[old_index].mu_center - current[current_index].mu_center)
        if match_cost <= skip_cost
            costs[old_index + 1, current_index + 1] = match_cost
            matched[old_index + 1, current_index + 1] = true
        else
            costs[old_index + 1, current_index + 1] = skip_cost
        end
    end

    matched_current = Int[]
    old_index, current_index = old_count, current_count
    while old_index > 0
        if matched[old_index + 1, current_index + 1]
            push!(matched_current, current_index)
            old_index -= 1
            current_index -= 1
        else
            current_index -= 1
        end
        current_index >= 0 || error("Could not match trivial intervals across Delta slices")
    end
    return setdiff(1:current_count, matched_current)
end

function extract_delta_gap_births(summary::AbstractDataFrame, transitions::AbstractDataFrame, max_gap_index::Int)
    ordered = sort(summary, :slice_index)
    intervals_by_slice = [trivial_intervals(transitions, index) for index in ordered.slice_index]
    counts = length.(intervals_by_slice)
    stop_index = findfirst(index -> index > 1 && counts[index] < counts[index - 1], eachindex(counts))
    last_index = stop_index === nothing ? length(counts) : stop_index - 1

    births = NamedTuple[]
    previous_count = 0
    for slice_position in 1:last_index
        count = counts[slice_position]
        count <= previous_count && continue
        new_indices = slice_position == 1 ? collect(1:count) :
            unmatched_interval_indices(intervals_by_slice[slice_position - 1], intervals_by_slice[slice_position])
        count_delta = count - previous_count
        length(new_indices) == count_delta || error(
            "Bounded interval count rose by $count_delta at Delta=$(ordered.Delta[slice_position]), but interval matching found $(length(new_indices)) new gaps")

        plateau_end_position = slice_position
        while plateau_end_position < last_index && counts[plateau_end_position + 1] == count
            plateau_end_position += 1
        end
        for (offset, interval_index) in enumerate(new_indices)
            push!(births, (
                gap_index=previous_count + offset,
                mu_center=intervals_by_slice[slice_position][interval_index].mu_center,
                slice_index=Int(ordered.slice_index[slice_position]),
                delta_onset=Float64(ordered.Delta[slice_position]),
                delta_plateau_end=Float64(ordered.Delta[plateau_end_position]),
                delta_plateau_width=abs(Float64(ordered.Delta[plateau_end_position]) - Float64(ordered.Delta[slice_position])),
                count_plateau=count,
            ))
        end
        previous_count = count
    end
    filter!(birth -> birth.gap_index <= max_gap_index, births)
    return births, last_index
end

function boundary_mu_scales(transitions::AbstractDataFrame)
    scales = Dict{Int,Float64}()
    for group in groupby(transitions, :slice_index)
        values = Float64[value for value in skipmissing(group.mu)]
        isempty(values) && continue
        scale = maximum(abs.(values))
        scale > 0 || error("Cannot normalize boundary mu values at slice $(group.slice_index[1]): outermost boundary is zero")
        scales[Int(group.slice_index[1])] = scale
    end
    return scales
end

function make_gap_table(births, scales)
    rows = NamedTuple[]
    for birth in births
        haskey(scales, birth.slice_index) || error("No transition-boundary scale for birth at slice $(birth.slice_index)")
        scale = scales[birth.slice_index]
        for (sign, center) in (("-", -birth.mu_center), ("+", birth.mu_center))
            push!(rows, (
                gap_index=birth.gap_index,
                symmetry=sign,
                mu_center=center,
                mu_center_normalised=center / scale,
                mu_normalisation_scale=scale,
                delta_onset=birth.delta_onset,
                delta_plateau_end=birth.delta_plateau_end,
                delta_plateau_width=birth.delta_plateau_width,
                count_plateau=birth.count_plateau,
            ))
        end
    end
    sort!(rows; by=row -> row.mu_center_normalised)
    table = DataFrame(rows)
    gap_count = length(births)
    table.normalised_gap_rank = gap_count == 1 ? fill(0.5, nrow(table)) :
        collect(range(0.0, 1.0; length=nrow(table)))
    return table
end

function make_gap_plot(table::AbstractDataFrame, rho::Float64)
    max_gap_index = maximum(table.gap_index)
    colors = palette(:default, max_gap_index)
    p = plot(
        xlabel="Normalised μ′ centre (μ / outer boundary at birth Δ)",
        ylabel="Normalised gap rank (ordered by μ′)",
        title="Gap centres versus normalized rank at ρ=$(round(rho; sigdigits=6))",
        legend=false,
        size=(1100, 750),
        dpi=150,
        xlims=(-1.05, 1.05),
        ylims=(-0.04, 1.04),
        yticks=0.0:0.1:1.0,
    )
    for row in eachrow(table)
        color = colors[row.gap_index]
        scatter!(p, [row.mu_center_normalised], [row.normalised_gap_rank];
            color, markersize=4, label="")
        annotate!(p, row.mu_center_normalised, row.normalised_gap_rank + 0.018,
            text("$(row.gap_index)$(row.symmetry)", 7, color, :center))
    end
    return p
end

function rho_tag(rho::Real)
    return replace(@sprintf("%.8g", rho), "." => "p", "-" => "m")
end

function process_task(task, rho_index::Int, output_dir::AbstractString, max_gap_index::Int)
    summary = load_slice_summary(task.path)
    transitions = load_transitions(task.path)
    births, analyzed_slices = extract_delta_gap_births(summary, transitions, max_gap_index)
    isempty(births) && return false
    table = make_gap_table(births, boundary_mu_scales(transitions))
    stem = "rho_$(lpad(rho_index, 4, '0'))_$(rho_tag(task.rho))_gap_centres"
    csv_path = joinpath(output_dir, stem * ".csv")
    plot_path = joinpath(output_dir, stem * ".png")
    CSV.write(csv_path, table)
    savefig(make_gap_plot(table, task.rho), plot_path)
    println("rho=$(task.rho): saved $(length(births)) gap births from $analyzed_slices leading slices")
    println("  $csv_path")
    println("  $plot_path")
    return true
end

function main(args=ARGS)
    dataset_dir, rho_selection, max_gap_index, output_dir = parse_args(args)
    tasks = load_delta_tasks(dataset_dir)
    selected = select_delta_tasks(tasks, rho_selection)
    mkpath(output_dir)
    saved = 0
    for (rho_index, task) in selected
        if process_task(task, rho_index, output_dir, max_gap_index)
            saved += 1
        else
            println("rho=$(task.rho): no bounded gap births found; skipped")
        end
    end
    println("Saved $saved of $(length(selected)) selected rho plots to $output_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end