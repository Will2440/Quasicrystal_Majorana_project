#!/usr/bin/env julia

using DataFrames
using Plots
include(joinpath(@__DIR__, "slice_data.jl"))
using .SliceBoundaryData

function usage()
    println("Usage: julia plot_slice_progression.jl <run_directory> [--save output_dir] [--interval N] [--max-slice N]")
end

function add_exclusion_regions!(p, exclusions, summary, axis)
    isempty(exclusions) && return p
    positions = sort(unique(Float64.(summary[!, axis])))
    for (index, row) in enumerate(eachrow(exclusions))
        x = Float64(row.sweep_value)
        position = searchsortedfirst(positions, x)
        left_width = position > 1 ? x - positions[position - 1] : Inf
        right_width = position < length(positions) ? positions[position + 1] - x : Inf
        half_width = 0.35 * min(left_width, right_width)
        isfinite(half_width) || (half_width = 0.005 * max(maximum(positions) - minimum(positions), 1.0))
        shape = Shape([x-half_width, x+half_width, x+half_width, x-half_width],
            [row.mu_lo, row.mu_lo, row.mu_hi, row.mu_hi])
        plot!(p, shape; color=:gray, alpha=0.3, linecolor=:gray,
            label=index == 1 ? "Skipped predicted-trivial interval" : "")
    end
    return p
end

function make_frame(samples, transitions, summary, exclusions, slice_index::Int; show_transition_labels::Bool=false)
    axis = sweep_axis(summary)
    current_summary = filter(row -> row.slice_index <= slice_index, summary)
    current_transitions = filter(row -> row.slice_index <= slice_index, transitions)
    current_exclusions = filter(row -> row.slice_index <= slice_index, exclusions)
    p = plot(
        xlabel=axis == :Delta ? "Δ" : "ρ = t₂/t₁",
        ylabel="μ",
        title="Slice search progression: through slice $slice_index",
        legend=:topleft,
        size=(950, 650),
        dpi=110,
    )
    add_exclusion_regions!(p, current_exclusions, summary, axis)

    visible_samples = filter(row -> row.slice_index <= slice_index, samples)
    for (phase, color, label) in ((0, :blue, "Trivial"), (1, :red, "Topological"))
        subset = filter(row -> row.phase_label == phase, visible_samples)
        scatter!(p, subset[!, axis], subset.mu; label=label, color=color, alpha=0.35, markersize=2)
    end

    track_colors = [:orange, :green, :purple, :brown, :cyan, :magenta, :gray, :black]
    for track_id in sort(unique(Int.(current_transitions.track_id)))
        subset = sort(filter(row -> row.track_id == track_id, current_transitions), axis)
        color = track_id == 0 ? :black : track_colors[mod1(track_id, length(track_colors))]
        label = track_id == 0 ? "Onset probes" : "Boundary track $track_id"
        visible_label = show_transition_labels || track_id == 0 ? label : ""
        if nrow(subset) > 1 && track_id != 0
            plot!(p, subset[!, axis], subset.mu; color=color, linewidth=1.5, label=visible_label)
        else
            scatter!(p, subset[!, axis], subset.mu; color=color, markersize=3, label=visible_label)
        end
    end

    if !isempty(current_summary) && !isempty(visible_samples)
        latest = argmax(current_summary.slice_index)
        latest_gap_count = trivial_gap_counts(current_summary)[latest]
        annotate!(p,
            minimum(current_summary[!, axis]), maximum(visible_samples.mu),
            text("latest trivial gap count: $latest_gap_count", 9, :left))
    end
    return p
end

function main()
    isempty(ARGS) && (usage(); error("Run directory required"))
    run_dir = abspath(ARGS[1])
    save_dir = nothing
    interval = 1
    max_slice = typemax(Int)
    show_transition_labels = false
    i = 2
    while i <= length(ARGS)
        if ARGS[i] == "--save"
            i += 1
            i <= length(ARGS) || error("--save requires a directory")
            save_dir = abspath(ARGS[i])
        elseif ARGS[i] == "--interval"
            i += 1
            i <= length(ARGS) || error("--interval requires an integer")
            interval = parse(Int, ARGS[i])
            interval >= 1 || error("--interval must be positive")
        elseif ARGS[i] == "--max-slice"
            i += 1
            i <= length(ARGS) || error("--max-slice requires an integer")
            max_slice = parse(Int, ARGS[i])
        elseif ARGS[i] == "--show-transition-labels"
            show_transition_labels = true
        else
            error("Unknown option: $(ARGS[i])")
        end
        i += 1
    end

    slices = filter(pair -> pair[1] <= max_slice, available_slices(run_dir))
    isempty(slices) && error("No slice directories found in $run_dir")
    samples = load_samples(run_dir)
    transitions = load_transitions(run_dir)
    summary = load_slice_summary(run_dir)
    exclusions = load_exclusions(run_dir)
    save_dir === nothing || mkpath(save_dir)

    for (position, (slice_index, _)) in enumerate(slices)
        if mod(position - 1, interval) != 0 && position != length(slices)
            continue
        end
        p = make_frame(samples, transitions, summary, exclusions, slice_index; show_transition_labels=show_transition_labels)
        if save_dir === nothing
            display(p)
        else
            path = joinpath(save_dir, "slice_progress_$(lpad(slice_index, 4, '0')).png")
            savefig(p, path)
            println("Saved $path")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end