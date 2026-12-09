#!/usr/bin/env julia

using CSV
using DataFrames
using Plots
using Statistics
include(joinpath(@__DIR__, "slice_boundary_processing", "slice_data.jl"))
using .SliceBoundaryData

const DEFAULT_DATASET = normpath(joinpath(
    @__DIR__, "..", "..", "data_collection", "hpc_compatible", "boundary_search",
    "runs", "boundary_search_array_26-11-30-12-34-38_20516671_no_slices"))
const GOLDEN_RATIO = (1 + sqrt(5)) / 2

function usage()
    println("Usage: julia process_boundary_array.jl [dataset_directory] [log_x_axis] [log_y_axis] [log_z_axis] [n_slopes] [--type cartesian|polar] [--z-max VALUE] [--log-base VALUE] [--log-input VALUE] [--harmonic-scale A] [--no-lines] [--skip-run-plots]")
    println("Log VALUE may be a positive number, e, phi, or 1/phi. Defaults: rho=lin, Delta=log, N_gaps=lin, n_slopes=5, log_base=10, log_input=phi.")
    println("--type polar plots Delta as the angle in radians and rho as the radius; cartesian is the default.")
    println("--z-max VALUE sets the N_gaps color scale maximum; larger values use the top color.")
    println("Slope overlays are disabled unless a slope option is supplied; --no-lines always disables them.")
    println("--harmonic-scale A adds slopes A/k for k=1:n_slopes; both slope families can be plotted together.")
end

function parse_log_value(value::AbstractString, option::AbstractString)
    normalized = lowercase(value)
    parsed = if normalized == "e"
        exp(1.0)
    elseif normalized in ("phi", "golden_ratio", "golden-ratio")
        GOLDEN_RATIO
    elseif normalized in ("1/phi", "phi^-1", "inv_phi", "inverse_phi", "inverse-golden-ratio")
        inv(GOLDEN_RATIO)
    else
        something(tryparse(Float64, value), NaN)
    end
    isfinite(parsed) && parsed > 0 ||
        error("$option requires a positive number, e, phi, or 1/phi")
    return parsed
end

function parse_args(args)
    dataset_dir = DEFAULT_DATASET
    x_axis = "lin"
    y_axis = "log"
    z_axis = "lin"
    n_slopes = 5
    log_base = 10.0
    log_input = GOLDEN_RATIO
    harmonic_scale = nothing
    z_max = nothing
    plot_type = "cartesian"
    skip_run_plots = false
    no_lines = false
    line_options_specified = false
    positional = String[]
    index = 1
    while index <= length(args)
        arg = args[index]
        if arg == "--help" || arg == "-h"
            usage()
            exit(0)
        elseif arg == "--skip-run-plots"
            skip_run_plots = true
        elseif arg == "--no-lines"
            no_lines = true
        elseif arg == "--type"
            index += 1
            index <= length(args) || error("--type requires cartesian or polar")
            plot_type = lowercase(args[index])
            plot_type in ("cartesian", "polar") || error("--type must be 'cartesian' or 'polar'")
        elseif arg == "--z-max"
            index += 1
            index <= length(args) || error("--z-max requires a value")
            z_max = tryparse(Float64, args[index])
            z_max !== nothing && isfinite(z_max) && z_max > 0 ||
                error("--z-max requires a positive finite number")
        elseif arg in ("--log-base", "--log-input", "--basis", "--harmonic-scale")
            option = arg
            line_options_specified = true
            index += 1
            index <= length(args) || error("$option requires a value")
            if option == "--harmonic-scale"
                harmonic_scale = tryparse(Float64, args[index])
                harmonic_scale !== nothing && isfinite(harmonic_scale) ||
                    error("--harmonic-scale requires a finite number")
            else
                parsed = parse_log_value(args[index], option)
                if option == "--log-base"
                    isapprox(parsed, 1.0; atol=eps()) && error("--log-base cannot be 1")
                    log_base = parsed
                else
                    log_input = parsed
                end
            end
        elseif startswith(arg, "-")
            error("Unknown option: $arg")
        else
            push!(positional, arg)
        end
        index += 1
    end

    if !isempty(positional) && !(lowercase(first(positional)) in ("log", "lin"))
        dataset_dir = abspath(popfirst!(positional))
    end
    length(positional) <= 4 || error("Expected three axis choices and optional n_slopes")
    if !isempty(positional)
        x_axis = lowercase(positional[1])
        x_axis in ("log", "lin") || error("log_x_axis must be 'log' or 'lin'")
    end
    if length(positional) >= 2
        y_axis = lowercase(positional[2])
        y_axis in ("log", "lin") || error("log_y_axis must be 'log' or 'lin'")
    end
    if length(positional) >= 3
        z_axis = lowercase(positional[3])
        z_axis in ("log", "lin") || error("log_z_axis must be 'log' or 'lin'")
    end
    if length(positional) >= 4
        n_slopes = tryparse(Int, positional[4])
        n_slopes === nothing && error("n_slopes must be a positive integer")
        n_slopes >= 1 || error("n_slopes must be a positive integer")
        line_options_specified = true
    end
    show_lines = line_options_specified && !no_lines
    return dataset_dir, x_axis, y_axis, z_axis, n_slopes, log_base, log_input,
        harmonic_scale, z_max, show_lines, no_lines, skip_run_plots, plot_type
end

function task_directories(dataset_dir)
    isdir(dataset_dir) || error("Dataset directory not found: $dataset_dir")
    return sort(filter(SliceBoundaryData.has_run_data,
        filter(isdir, readdir(dataset_dir; join=true))))
end

function load_task_data(task_dir)
    summary = load_slice_summary(task_dir)
    required = (:rho, :Delta, :gap_count)
    all(name -> name in propertynames(summary), required) ||
        error("Missing required boundary summary columns in $task_dir: $(collect(required))")
    isempty(summary) && error("No slice rows in $task_dir")

    rho = Float64.(summary.rho)
    delta = Float64.(summary.Delta)
    raw_counts = Float64.(summary.gap_count)
    all(isfinite, rho) && all(isfinite, delta) && all(isfinite, raw_counts) ||
        error("Non-finite rho, Delta, or gap_count in $summary_path")
    all(>(0), delta) || error("Delta values must be positive in $summary_path")
    rounded_counts = round.(Int, raw_counts)
    all(isapprox.(raw_counts, rounded_counts; atol=1e-6, rtol=1e-8)) ||
        error("Non-integer gap_count values in $summary_path")

    summary[!, :rho] = rho
    summary[!, :Delta] = delta
    summary[!, :N_gaps] = rounded_counts
    transitions = SliceBoundaryData.has_run_table(task_dir, "transition_boundaries.csv",
        "transition_boundaries_table") ? load_transitions(task_dir) : DataFrame()
    return summary, transitions
end

function make_boundary_plot(summary, transitions; log_delta=false)
    ordered = sort(summary, :Delta)
    scale = log_delta ? :log10 : :identity
    xlabel = log_delta ? "Delta (log10 scale)" : "Delta"
    title = log_delta ? "Boundary search by Delta (log scale)" : "Boundary search by Delta"
    p = plot(; xlabel, ylabel="mu", title, xscale=scale, legend=:topleft,
        size=(1000, 650), dpi=150)

    if !isempty(transitions) && all(name -> name in propertynames(transitions),
            (:Delta, :mu, :mu_lo, :mu_hi, :track_id))
        colors = [:black, :orange, :green, :purple, :brown, :cyan, :magenta, :gray]
        for (index, track_id) in enumerate(sort(unique(Int.(transitions.track_id))))
            points = sort(filter(row -> Int(row.track_id) == track_id, transitions), :Delta)
            color = track_id == 0 ? :black : colors[mod1(index, length(colors))]
            label = track_id == 0 ? "Onset-refinement transitions" : "Transition track $track_id"
            yerr = (Float64.(points.mu .- points.mu_lo), Float64.(points.mu_hi .- points.mu))
            scatter!(p, points.Delta, points.mu; yerror=yerr, label, color, markersize=3)
            if track_id != 0 && nrow(points) > 1
                plot!(p, points.Delta, points.mu; color, alpha=0.65, label="")
            end
        end
    end

    gap_ticks = sort(unique(Int.(ordered.N_gaps)))
    gap_plot = plot(ordered.Delta, ordered.N_gaps;
        xlabel, ylabel="N_gaps", title="Observed trivial-gap count", label="N_gaps",
        color=:darkgreen, linewidth=2, marker=:diamond, markersize=3,
        yticks=gap_ticks, xscale=scale, legend=:topright,
        size=(1000, 300), dpi=150)
    return plot(p, gap_plot; layout=(2, 1), link=:x, size=(1000, 900))
end

function make_inverse_delta_plot(summary)
    ordered = sort(summary, :Delta)
    inverse_delta = 1.0 ./ Float64.(ordered.Delta)
    gaps = Int.(ordered.N_gaps)
    plot(inverse_delta, gaps;
        xlabel="1/Delta", ylabel="N_gaps", title="N_gaps versus inverse Delta",
        label="Observed slices", color=:darkgreen, linewidth=2,
        marker=:diamond, markersize=4, yticks=sort(unique(gaps)),
        size=(1000, 600), dpi=150)
end

function make_loglog_plot(summary)
    positive = filter(row -> row.N_gaps > 0, summary)
    isempty(positive) && error("No positive N_gaps values for a log-log plot")
    p = plot(; xlabel="Delta (log10 axis)", ylabel="N_gaps (log10 axis)",
        title="N_gaps versus Delta (log-log)", xscale=:log10, yscale=:log10,
        size=(1000, 600), dpi=150)
    scatter!(p, positive.Delta, positive.N_gaps; label="Positive-count slices",
        color=:darkorange, markersize=4)

    fit_data = filter(row -> row.Delta > 10.0^-2.5, positive)
    if nrow(fit_data) >= 2 && length(unique(fit_data.Delta)) >= 2
        log_delta = log10.(Float64.(fit_data.Delta))
        log_gaps = log10.(Float64.(fit_data.N_gaps))
        centered_delta = log_delta .- mean(log_delta)
        slope = sum(centered_delta .* (log_gaps .- mean(log_gaps))) / sum(abs2, centered_delta)
        intercept = mean(log_gaps) - slope * mean(log_delta)
        fitted = intercept .+ slope .* log_delta
        r_squared = 1 - sum(abs2, log_gaps .- fitted) / sum(abs2, log_gaps .- mean(log_gaps))
        line_delta = 10.0 .^ collect(range(minimum(log_delta), maximum(log_delta); length=200))
        line_gaps = 10.0 .^ (intercept .+ slope .* log10.(line_delta))
        label = "Fit: log10(N_gaps) = $(round(intercept; digits=3)) + $(round(slope; digits=3)) log10(Delta), R2=$(round(r_squared; digits=4))"
        plot!(p, line_delta, line_gaps; label, color=:black, linewidth=2)
    end
    return p
end

function make_rho_gap_plot(points, delta_axis::String, gap_axis::String)
    ordered = sort(points, :Delta)
    rho = first(ordered.rho)
    gap_axis == "log" && any(<=(0), ordered.N_gaps) &&
        error("Logarithmic N_gaps plotting requires positive gap counts at rho=$rho")
    p = plot(ordered.Delta, ordered.N_gaps;
        xlabel=delta_axis == "log" ? "Delta (log10 scale)" : "Delta",
        xscale=delta_axis == "log" ? :log10 : :identity,
        ylabel=gap_axis == "log" ? "N_gaps (log10 scale)" : "N_gaps",
        yscale=gap_axis == "log" ? :log10 : :identity,
        title="N_gaps versus Delta at rho=$rho",
        label="Gap-count curve", color=:darkgreen, linewidth=2,
        size=(1000, 600), dpi=150)
    for (status, color, label) in (
            ("unbracketed", :gray, "No onset bracket"),
            ("resolved", :blue, "Resolved bracket endpoint"),
            ("pending", :darkorange, "Pending bracket endpoint"))
        subset = filter(row -> row.status == status, ordered)
        isempty(subset) && continue
        scatter!(p, subset.Delta, subset.N_gaps; color, label,
            marker=:diamond, markersize=4, markerstrokewidth=0.5)
    end
    return p
end

function save_rho_gap_plots(grid, dataset_dir, delta_axis::String, gap_axis::String)
    output_dir = joinpath(dataset_dir, "plots", "N_gaps_vs_Delta_by_rho")
    mkpath(output_dir)
    rho_values = sort(unique(Float64.(grid.rho)))
    for (index, rho) in enumerate(rho_values)
        points = filter(row -> row.rho == rho, grid)
        rho_tag = replace(string(rho), "." => "p", "-" => "m")
        output_path = joinpath(output_dir, "rho_$(lpad(index, 4, '0'))_$(rho_tag).svg")
        savefig(make_rho_gap_plot(points, delta_axis, gap_axis), output_path)
    end
    println("Saved $(length(rho_values)) per-rho gap-count plots to $output_dir")
    return output_dir
end

function save_task_plots(task_dir, summary, transitions)
    stem = joinpath(task_dir, "boundary_overview")
    savefig(make_boundary_plot(summary, transitions), stem * ".svg")
    savefig(make_boundary_plot(summary, transitions; log_delta=true), stem * "_log.svg")
    savefig(make_inverse_delta_plot(summary), stem * "_inverse_delta.svg")
    savefig(make_loglog_plot(summary), stem * "_loglog.svg")
end

function onset_endpoint_status(summary, task_dir)
    statuses = fill("unbracketed", nrow(summary))
    brackets = load_onset_brackets(task_dir; required=false)
    isempty(brackets) && return statuses
    required = (:value_lo, :value_hi, :gap_count_lo, :gap_count_hi, :status)
    all(name -> name in propertynames(brackets), required) || return statuses

    for bracket in eachrow(brackets)
        :sweep_parameter in propertynames(brackets) && bracket.sweep_parameter != "Delta" && continue
        status = lowercase(string(bracket.status))
        status in ("resolved", "pending") || continue
        for (value, count) in ((bracket.value_lo, bracket.gap_count_lo),
                               (bracket.value_hi, bracket.gap_count_hi))
            for index in eachindex(statuses)
                matches_delta = isapprox(Float64(summary.Delta[index]), Float64(value);
                    atol=1e-12, rtol=1e-10)
                matches_count = Int(summary.N_gaps[index]) == Int(count)
                if matches_delta && matches_count &&
                        (status == "pending" || statuses[index] == "unbracketed")
                    statuses[index] = status
                end
            end
        end
    end
    return statuses
end

function collect_grid_data(task_dirs)
    rows = DataFrame(task=String[], slice_index=Int[], rho=Float64[], Delta=Float64[], N_gaps=Int[], status=String[])
    for task_dir in task_dirs
        summary, _ = load_task_data(task_dir)
        index_column = :sequence_index in propertynames(summary) ? :sequence_index :
            :slice_index in propertynames(summary) ? :slice_index : nothing
        slice_indices = index_column === nothing ? collect(1:nrow(summary)) : Int.(summary[!, index_column])
        statuses = onset_endpoint_status(summary, task_dir)
        append!(rows, DataFrame(task=fill(basename(task_dir), nrow(summary)),
            slice_index=slice_indices, rho=summary.rho, Delta=summary.Delta,
            N_gaps=summary.N_gaps, status=statuses))
    end

    grouped = groupby(rows, [:rho, :Delta])
    for group in grouped
        length(unique(group.N_gaps)) == 1 ||
            error("Conflicting N_gaps values at rho=$(group.rho[1]), Delta=$(group.Delta[1])")
    end
    unique!(rows, [:rho, :Delta])
    sort!(rows, [:rho, :Delta])
    return rows
end

function make_ratio_scale_plot(grid, log_z_axis::String, z_max::Union{Nothing, Float64})
    rho = Float64.(grid.rho)
    delta = Float64.(grid.Delta)
    all(>(0), rho) ||
        error("Ratio-scale plotting requires positive rho values for logarithmic axes")

    gap_levels = sort(unique(Int.(grid.N_gaps)))
    log_z_axis == "log" && any(<=(0), gap_levels) &&
        error("Logarithmic N_gaps color scaling requires all gap counts to be positive")
    transformed_gaps = log_z_axis == "log" ? log10.(Float64.(gap_levels)) : Float64.(gap_levels)
    z_max_raw = z_max === nothing ? last(gap_levels) : z_max
    z_max_raw > first(gap_levels) ||
        error("--z-max must be greater than the minimum N_gaps value ($(first(gap_levels)))")
    color_max = log_z_axis == "log" ? log10(z_max_raw) : z_max_raw
    color_min = first(transformed_gaps)
    tick_indices = findall(<=(z_max_raw), gap_levels)
    tick_indices = unique(vcat(
        tick_indices[1:max(1, cld(length(tick_indices), 10)):end], last(tick_indices)))
    tick_positions = transformed_gaps[tick_indices]
    tick_labels = string.(gap_levels[tick_indices])
    if z_max !== nothing && z_max_raw != gap_levels[last(tick_indices)]
        push!(tick_positions, color_max)
        push!(tick_labels, string(z_max_raw))
    end
    color_limits = color_max == color_min ?
        (color_min - 0.5, color_max + 0.5) : (color_min, color_max)

    marker_colors = log_z_axis == "log" ?
        log10.(Float64.(grid.N_gaps)) : Float64.(grid.N_gaps)
    scatter(rho ./ delta, sqrt.(rho .* delta);
        xscale=:log10, yscale=:log10,
        xlabel="rho / Delta (dimensionless; log10 axis)",
        ylabel="sqrt(rho * Delta) (dimensionless; log10 axis)",
        title="Trivial-gap count in ratio-scale coordinates",
        marker_z=marker_colors, color=cgrad(:prism), clims=color_limits,
        colorbar=true,
        colorbar_title=log_z_axis == "log" ? "N_gaps (log10 scale)" : "N_gaps",
        colorbar_ticks=(tick_positions, tick_labels),
        markersize=clamp(900 / sqrt(nrow(grid)), 1.5, 6.0),
        markerstrokewidth=0, label="Measured samples",
        size=(1100, 850), dpi=180)
end

function axis_edges(values, axis_mode::String, axis_name::String; extend_ends=true)
    ordered = sort(Float64.(values))
    if axis_mode == "log"
        all(>(0), ordered) || error("Log-$axis_name plotting requires positive values")
    end
    if length(ordered) == 1
        width = axis_mode == "log" ? 0.01 * log(10.0) : max(abs(ordered[1]) * 0.01, eps())
        return [ordered[1] / exp(width), ordered[1] * exp(width)]
    end
    midpoints = axis_mode == "log" ?
        sqrt.(ordered[1:end-1] .* ordered[2:end]) :
        (ordered[1:end-1] .+ ordered[2:end]) ./ 2
    extend_ends || return vcat(first(ordered), midpoints, last(ordered))
    if axis_mode == "log"
        return vcat(ordered[1]^2 / first(midpoints), midpoints,
            ordered[end]^2 / last(midpoints))
    end
    return vcat(ordered[1] - (first(midpoints) - ordered[1]), midpoints,
        ordered[end] + (ordered[end] - last(midpoints)))
end

function make_nearest_gap_raster(grid, rho_values, x_bounds, y_bounds,
                                 log_x_axis::String, log_y_axis::String)
    rho_axis_values = log_x_axis == "log" ? log10.(rho_values) : Float64.(rho_values)
    rho_rows = [sort(filter(point -> point.rho == rho, grid), :Delta) for rho in rho_values]
    delta_axis_values = [log_y_axis == "log" ? log10.(Float64.(row.Delta)) : Float64.(row.Delta)
        for row in rho_rows]
    x_bins = clamp(8 * length(rho_values), 240, 600)
    y_bins = clamp(3 * maximum(nrow, rho_rows), 360, 720)
    x_edges = collect(range(first(x_bounds), last(x_bounds); length=x_bins + 1))
    y_edges = collect(range(first(y_bounds), last(y_bounds); length=y_bins + 1))
    x_centers = (x_edges[1:end-1] .+ x_edges[2:end]) ./ 2
    y_centers = (y_edges[1:end-1] .+ y_edges[2:end]) ./ 2
    gap_counts = fill(NaN, y_bins, x_bins)

    for (x_index, x_value) in enumerate(x_centers)
        rho_index = argmin(abs.(rho_axis_values .- x_value))
        delta_values = delta_axis_values[rho_index]
        row = rho_rows[rho_index]
        for (y_index, y_value) in enumerate(y_centers)
            first(delta_values) <= y_value <= last(delta_values) || continue
            delta_index = argmin(abs.(delta_values .- y_value))
            gap_counts[y_index, x_index] = row.N_gaps[delta_index]
        end
    end

    inverse_x(value) = log_x_axis == "log" ? 10.0^value : value
    inverse_y(value) = log_y_axis == "log" ? 10.0^value : value
    return inverse_x.(x_centers), inverse_y.(y_centers), gap_counts,
        inverse_x.(x_edges), inverse_y.(y_edges)
end

function gap_boundary_segments(gap_counts, x_edges, y_edges; adjacent_only=false)
    line_x = Float64[]
    line_y = Float64[]
    rows, columns = size(gap_counts)
    for row in 1:rows, column in 1:columns-1
        left, right = gap_counts[row, column], gap_counts[row, column + 1]
        if isfinite(left) && isfinite(right) && left != right &&
                (!adjacent_only || abs(left - right) == 1)
            append!(line_x, (x_edges[column + 1], x_edges[column + 1], NaN))
            append!(line_y, (y_edges[row], y_edges[row + 1], NaN))
        end
    end
    for row in 1:rows-1, column in 1:columns
        lower, upper = gap_counts[row, column], gap_counts[row + 1, column]
        if isfinite(lower) && isfinite(upper) && lower != upper &&
                (!adjacent_only || abs(lower - upper) == 1)
            append!(line_x, (x_edges[column], x_edges[column + 1], NaN))
            append!(line_y, (y_edges[row + 1], y_edges[row + 1], NaN))
        end
    end
    return line_x, line_y
end

function make_array_heatmap(grid, log_x_axis::String, log_y_axis::String, log_z_axis::String,
                            n_slopes::Int, log_base::Float64, log_input::Float64,
                            harmonic_scale::Union{Nothing, Float64}, z_max::Union{Nothing, Float64};
                            homogeneous=false, show_points=false, show_boundaries=false,
                            show_lines=false)
    gap_levels = sort(unique(Int.(grid.N_gaps)))
    log_z_axis == "log" && any(<=(0), gap_levels) &&
        error("Logarithmic N_gaps color scaling requires all gap counts to be positive")
    transformed_gaps = log_z_axis == "log" ? log10.(Float64.(gap_levels)) : Float64.(gap_levels)
    gap_min_count = first(gap_levels)
    gap_min = first(transformed_gaps)
    z_max_raw = z_max === nothing ? last(gap_levels) : z_max
    z_max_raw > first(gap_levels) || error("--z-max must be greater than the minimum N_gaps value ($(first(gap_levels)))")
    color_max = log_z_axis == "log" ? log10(z_max_raw) : z_max_raw
    gap_max = z_max === nothing ? last(transformed_gaps) : color_max
    gap_span = gap_max - gap_min
    color_levels = collect(gap_min_count:max(gap_min_count, floor(Int, z_max_raw)))
    color_palette = palette(:prism, 256)
    count_colors = [color_palette[mod1(count + 1, length(color_palette))]
        for count in color_levels]
    color_limits = gap_span == 0 ? (gap_min - 0.5, gap_max + 0.5) : (gap_min, gap_max)
    color_boundaries = [first(color_limits)]
    transform_count(count) = log_z_axis == "log" ? log10(Float64(count)) : Float64(count)
    for count in first(color_levels):(last(color_levels) - 1)
        push!(color_boundaries, (transform_count(count) + transform_count(count + 1)) / 2)
    end
    push!(color_boundaries, last(color_limits))
    color_positions = (color_boundaries .- first(color_limits)) ./
        (last(color_limits) - first(color_limits))
    count_colormap = cgrad(count_colors, color_positions; categorical=true)
    visible_tick_indices = findall(<=(z_max_raw), gap_levels)
    tick_indices = unique(vcat(visible_tick_indices[1:max(1, cld(length(visible_tick_indices), 10)):end],
        last(visible_tick_indices)))
    tick_positions = transformed_gaps[tick_indices]
    tick_labels = string.(gap_levels[tick_indices])
    if z_max !== nothing && z_max_raw != gap_levels[last(tick_indices)]
        push!(tick_positions, color_max)
        push!(tick_labels, string(z_max_raw))
    end
    rho_values = sort(unique(Float64.(grid.rho)))
    rho_edges = axis_edges(rho_values, log_x_axis, "rho")
    delta_edge_min = Inf
    delta_edge_max = -Inf
    for rho in rho_values
        row = filter(point -> point.rho == rho, grid)
        delta_edges = axis_edges(row.Delta, log_y_axis, "Delta"; extend_ends=false)
        delta_edge_min = min(delta_edge_min, first(delta_edges))
        delta_edge_max = max(delta_edge_max, last(delta_edges))
    end
    x_bounds = log_x_axis == "log" ? log10.((first(rho_edges), last(rho_edges))) :
        (first(rho_edges), last(rho_edges))
    y_bounds = log_y_axis == "log" ? log10.((delta_edge_min, delta_edge_max)) :
        (delta_edge_min, delta_edge_max)
    plot_title = show_boundaries ? "Boundary-search array: N_gaps change boundaries" :
        show_points ? "Boundary-search array: measured rho-Delta samples" :
        homogeneous ? "Boundary-search array: nearest-sample N_gaps map" :
        log_z_axis == "log" ? "Boundary-search array: log-scaled N_gaps" :
        "Boundary-search array: N_gaps on the rho-Delta grid"
    p = plot(; xlabel=log_x_axis == "log" ? "rho (log10 scale)" : "rho",
        ylabel=log_y_axis == "log" ? "Delta (log10 scale)" : "Delta",
        xscale=log_x_axis == "log" ? :log10 : :identity,
        yscale=log_y_axis == "log" ? :log10 : :identity,
        title=plot_title,
        size=(1400, 900), dpi=180,
        xlims=(first(rho_edges), last(rho_edges)),
        ylims=(delta_edge_min, delta_edge_max),
        colorbar_title=log_z_axis == "log" ? "N_gaps (log scale)" : "N_gaps",
        colorbar_ticks=(tick_positions, tick_labels))

    raster = nothing
    if homogeneous || show_boundaries
        raster = make_nearest_gap_raster(grid, rho_values, x_bounds, y_bounds,
            log_x_axis, log_y_axis)
        raster_rho, raster_delta, raster_counts = raster[1], raster[2], raster[3]
        raster_z = log_z_axis == "log" ? log10.(raster_counts) : raster_counts
        heatmap!(p, raster_rho, raster_delta, raster_z;
            color=count_colormap,
            clims=color_limits,
            colorbar=true, colorbar_title=log_z_axis == "log" ? "N_gaps (log scale)" : "N_gaps",
            colorbar_ticks=(tick_positions, tick_labels), label="")
    else
        for (rho_index, rho) in enumerate(rho_values)
            row = sort(filter(point -> point.rho == rho, grid), :Delta)
            delta_values = Float64.(row.Delta)
            delta_edges = axis_edges(delta_values, log_y_axis, "Delta"; extend_ends=false)
            x_lo, x_hi = rho_edges[rho_index], rho_edges[rho_index + 1]
            for index in eachindex(delta_values)
                count = min(Int(row.N_gaps[index]), last(color_levels))
                cell_color = color_palette[mod1(count + 1, length(color_palette))]
                cell = Shape(
                    [x_lo, x_hi, x_hi, x_lo],
                    [delta_edges[index], delta_edges[index], delta_edges[index + 1], delta_edges[index + 1]])
                plot!(p, cell; fillcolor=cell_color, fillalpha=1,
                    linecolor=cell_color, linewidth=0, label="")
            end
        end
    end

    # Keep a continuous color scale for the stepped cell colors.
    gap_z = log_z_axis == "log" ? log10.(Float64.(grid.N_gaps)) : Float64.(grid.N_gaps)
    scatter!(p, grid.rho, grid.Delta; marker_z=gap_z,
        color=count_colormap,
        clims=color_limits,
        colorbar_title=log_z_axis == "log" ? "N_gaps (log scale)" : "N_gaps",
        colorbar_ticks=(tick_positions, tick_labels),
        markersize=0.01,
        markeralpha=0, markerstrokewidth=0, label="")

    if show_boundaries
        line_x, line_y = gap_boundary_segments(raster[3], raster[4], raster[5])
        plot!(p, line_x, line_y; color=:red, linewidth=1.1,
            label="N_gaps change boundaries", legend=:topright)
    end

    if show_lines
        # Define reference slopes in the plotted axis coordinates, regardless of scale mode.
        slope_base = log(log_input) / log(log_base)
        x_origin, y_origin = if slope_base < 0
            ((first(x_bounds) + last(x_bounds)) / 2,
                (first(y_bounds) + last(y_bounds)) / 2)
        else
            (min(first(x_bounds) + 0.1, last(x_bounds)), first(y_bounds))
        end
        line_colors = palette(:plasma, n_slopes)
        for exponent in 1:n_slopes
            slope = slope_base^exponent
            if iszero(slope)
                first(y_bounds) <= y_origin <= last(y_bounds) || continue
                x_lo, x_hi = first(x_bounds), last(x_bounds)
            else
                y_crossings = (x_origin + (first(y_bounds) - y_origin) / slope,
                    x_origin + (last(y_bounds) - y_origin) / slope)
                x_lo = max(first(x_bounds), min(y_crossings...))
                x_hi = min(last(x_bounds), max(y_crossings...))
            end
            x_lo < x_hi || continue
            x_line = collect(range(x_lo, x_hi; length=200))
            y_line = y_origin .+ slope .* (x_line .- x_origin)
            rho_line = log_x_axis == "log" ? 10.0 .^ x_line : x_line
            delta_line = log_y_axis == "log" ? 10.0 .^ y_line : y_line
            plot!(p, rho_line, delta_line; color=:white, linewidth=3, label="")
            plot!(p, rho_line, delta_line; color=line_colors[exponent], linewidth=1.8,
                linestyle=:dash,
                label="slope = log_$(round(log_base; digits=6))($(round(log_input; digits=6)))^$exponent = $(round(slope; digits=4))",
                legend=:topright)
        end

        if harmonic_scale !== nothing
            harmonic_colors = palette(:turbo, n_slopes)
            for k in 1:n_slopes
                slope = harmonic_scale / k
                x_origin, y_origin = if slope < 0
                    ((first(x_bounds) + last(x_bounds)) / 2,
                        (first(y_bounds) + last(y_bounds)) / 2)
                else
                    (min(first(x_bounds) + 0.1, last(x_bounds)), first(y_bounds))
                end
                if iszero(slope)
                    x_lo, x_hi = first(x_bounds), last(x_bounds)
                else
                    y_crossings = (x_origin + (first(y_bounds) - y_origin) / slope,
                        x_origin + (last(y_bounds) - y_origin) / slope)
                    x_lo = max(first(x_bounds), min(y_crossings...))
                    x_hi = min(last(x_bounds), max(y_crossings...))
                end
                x_lo < x_hi || continue
                x_line = collect(range(x_lo, x_hi; length=200))
                y_line = y_origin .+ slope .* (x_line .- x_origin)
                rho_line = log_x_axis == "log" ? 10.0 .^ x_line : x_line
                delta_line = log_y_axis == "log" ? 10.0 .^ y_line : y_line
                plot!(p, rho_line, delta_line; color=:white, linewidth=3, label="")
                plot!(p, rho_line, delta_line; color=harmonic_colors[k], linewidth=1.8,
                    linestyle=:dot, label="slope = $harmonic_scale/$k = $(round(slope; digits=4))",
                    legend=:topright)
            end
        end
    end
    if show_points
        scatter!(p, grid.rho, grid.Delta; color=:red, markerstrokewidth=0,
            markersize=2.8, label="Measured values", legend=:topright)
    end
    return p
end

function normalized_polar_angles(delta_values, delta_axis::String)
    delta_axis in ("lin", "log") || error("Delta axis must be 'lin' or 'log'")
    values = Float64.(delta_values)
    if delta_axis == "log"
        all(>(0), values) || error("Logarithmic Delta-angle scaling requires positive values")
        values = log10.(values)
    end
    delta_min, delta_max = extrema(values)
    delta_max > delta_min || error("Polar plotting requires at least two distinct Delta values to normalize a full rotation")
    return 2pi .* (values .- delta_min) ./ (delta_max - delta_min)
end

function make_polar_gap_plot(grid, log_y_axis::String, log_z_axis::String,
                             z_max::Union{Nothing, Float64})
    gap_levels = sort(unique(Int.(grid.N_gaps)))
    log_z_axis == "log" && any(<=(0), gap_levels) &&
        error("Logarithmic N_gaps color scaling requires all gap counts to be positive")
    transformed_gaps = log_z_axis == "log" ? log10.(Float64.(gap_levels)) : Float64.(gap_levels)
    z_max_raw = z_max === nothing ? last(gap_levels) : z_max
    z_max_raw > first(gap_levels) || error("--z-max must be greater than the minimum N_gaps value ($(first(gap_levels)))")
    color_max = log_z_axis == "log" ? log10(z_max_raw) : z_max_raw
    color_min = first(transformed_gaps)
    color_limits = color_max == color_min ? (color_min - 0.5, color_max + 0.5) : (color_min, color_max)
    gap_colors = log_z_axis == "log" ? log10.(Float64.(grid.N_gaps)) : Float64.(grid.N_gaps)
    angles = normalized_polar_angles(grid.Delta, log_y_axis)
    angle_label = log_y_axis == "log" ? "Delta (log-scaled to 0-360 degrees)" :
        "Delta (linearly scaled to 0-360 degrees)"
    p = scatter(angles, Float64.(grid.rho);
        projection=:polar,
        marker_z=gap_colors,
        color=cgrad(:prism),
        clims=color_limits,
        colorbar=true,
        colorbar_title=log_z_axis == "log" ? "N_gaps (log scale)" : "N_gaps",
        xlabel=angle_label, ylabel="rho",
        title="Boundary-search array: N_gaps in polar coordinates",
        markersize=clamp(900 / sqrt(nrow(grid)), 1.5, 6.0),
        markerstrokewidth=0,
        label="Measured samples",
        size=(1100, 900), dpi=180)
    return p
end

function make_polar_gap_boundary_plot(grid)
    rho_values = sort(unique(Float64.(grid.rho)))
    rho_edges = axis_edges(rho_values, "lin", "rho")
    delta_edge_min = Inf
    delta_edge_max = -Inf
    for rho in rho_values
        row = filter(point -> point.rho == rho, grid)
        delta_edges = axis_edges(row.Delta, "lin", "Delta"; extend_ends=false)
        delta_edge_min = min(delta_edge_min, first(delta_edges))
        delta_edge_max = max(delta_edge_max, last(delta_edges))
    end
    raster = make_nearest_gap_raster(grid, rho_values,
        (first(rho_edges), last(rho_edges)), (delta_edge_min, delta_edge_max), "lin", "lin")
    boundary_rho, boundary_delta = gap_boundary_segments(
        raster[3], raster[4], raster[5]; adjacent_only=true)

    delta_min, delta_max = extrema(Float64.(grid.Delta))
    delta_max > delta_min ||
        error("Polar boundary plotting requires at least two distinct Delta values")
    boundary_angles = similar(boundary_delta)
    for index in eachindex(boundary_delta)
        delta = boundary_delta[index]
        boundary_angles[index] = isfinite(delta) ?
            clamp(2pi * (delta - delta_min) / (delta_max - delta_min), 0.0, 2pi) : NaN
    end

    return plot(boundary_angles, boundary_rho;
        projection=:polar,
        color=:red,
        linewidth=1.2,
        label="N_gaps = n / n+1 boundaries",
        xlabel="Delta (linearly scaled to 0-360 degrees)",
        ylabel="rho",
        title="Adjacent trivial-gap-count boundaries in polar coordinates",
        legend=:topright,
        size=(1100, 900), dpi=180)
end

function main()
    dataset_dir, log_x_axis, log_y_axis, log_z_axis, n_slopes, log_base, log_input,
        harmonic_scale, z_max, show_lines, no_lines, skip_run_plots, plot_type = parse_args(ARGS)
    task_dirs = task_directories(dataset_dir)
    isempty(task_dirs) && error("No boundary-search task directories found in $dataset_dir")

    println("Processing $(length(task_dirs)) task runs in $dataset_dir")
    for task_dir in task_dirs
        summary, transitions = load_task_data(task_dir)
        if !skip_run_plots
            save_task_plots(task_dir, summary, transitions)
        end
        println("  $(basename(task_dir)): $(nrow(summary)) slices, rho=$(round(first(summary.rho); digits=4))")
    end

    grid = collect_grid_data(task_dirs)
    save_rho_gap_plots(grid, dataset_dir, log_y_axis, log_z_axis)
    csv_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta.csv")
    CSV.write(csv_path, grid)
    ratio_scale_path = joinpath(dataset_dir, "array_N_gaps_ratio_scale.svg")
    savefig(make_ratio_scale_plot(grid, log_z_axis, z_max), ratio_scale_path)
    println("Saved ratio-scale N_gaps map to $ratio_scale_path")
    if plot_type == "polar"
        plot_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta_polar.svg")
        savefig(make_polar_gap_plot(grid, log_y_axis, log_z_axis, z_max), plot_path)
        println("Saved polar N_gaps map (Delta=$log_y_axis angle scaling, rho radius, N_gaps=$log_z_axis) to $plot_path")
        boundary_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta_polar_gap_boundaries.svg")
        savefig(make_polar_gap_boundary_plot(grid), boundary_path)
        println("Saved adjacent N_gaps boundaries in linear polar coordinates to $boundary_path")
    else
        plot_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta.svg")
        homogeneous_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta_homogeneous.svg")
        points_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta_data_points.svg")
        boundaries_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta_gap_boundaries.svg")
        plot_args = (grid, log_x_axis, log_y_axis, log_z_axis,
            n_slopes, log_base, log_input, harmonic_scale, z_max)
        plot_options = (; show_lines)
        savefig(make_array_heatmap(plot_args...; plot_options...), plot_path)
        savefig(make_array_heatmap(plot_args...; homogeneous=true, plot_options...), homogeneous_path)
        savefig(make_array_heatmap(plot_args...; show_points=true, plot_options...), points_path)
        savefig(make_array_heatmap(plot_args...; show_boundaries=true, plot_options...), boundaries_path)
        harmonic_summary = harmonic_scale === nothing ? "disabled" : "a=$harmonic_scale, k=1:$n_slopes"
        line_summary = show_lines ? "enabled" : "disabled"
        no_lines && (line_summary *= " (--no-lines)")
        z_max_summary = z_max === nothing ? "data maximum" : string(z_max)
        println("Saved discrete N_gaps maps (rho=$log_x_axis, Delta=$log_y_axis, N_gaps=$log_z_axis, z_max=$z_max_summary, lines=$line_summary, slopes=1:$n_slopes, log_base=$(round(log_base; digits=8)), log_input=$(round(log_input; digits=8)), harmonic=$harmonic_summary) to:")
        println("  $plot_path")
        println("  $homogeneous_path")
        println("  $points_path")
        println("  $boundaries_path")
    end
    println("Saved $(nrow(grid)) unique rho-Delta samples to $csv_path")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end