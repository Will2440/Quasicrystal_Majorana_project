#!/usr/bin/env julia

using DataFrames
using Plots
using Statistics
include(joinpath(@__DIR__, "slice_data.jl"))
using .SliceBoundaryData

function usage()
    println("Usage: julia plot_slice_boundary.jl <run_directory> [--save output.png] [--points]")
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

function make_boundary_plot(run_dir, transitions, summary, axis; show_points=false,
                            show_transition_labels=false, log_delta=false)
    if log_delta
        axis == :Delta || error("Log-Delta plotting is only available for Delta sweeps")
        all(>(0), summary.Delta) || error("Log-Delta plotting requires all Delta values to be positive")
    end
    xlabel = log_delta ? "Δ (log₁₀ scale)" : axis == :Delta ? "Δ" : "ρ = t₂/t₁"
    xscale = log_delta ? :log10 : :identity
    plot_title = log_delta ? "Slice-search phase boundaries (log Δ)" : "Slice-search phase boundaries"
    sort!(summary, axis)
    p = plot(
        xlabel=xlabel,
        ylabel="μ",
        title=plot_title,
        xscale=xscale,
        legend=:topleft,
        size=(1000, 700),
        dpi=150,
    )

    exclusions = load_exclusions(run_dir)
    add_exclusion_regions!(p, exclusions, summary, axis)

    if show_points
        samples = load_samples(run_dir)
        for (phase, color, label) in ((0, :blue, "Trivial samples"), (1, :red, "Topological samples"))
            subset = filter(row -> row.phase_label == phase, samples)
            scatter!(p, subset[!, axis], subset.mu; label=label, color=color, alpha=0.25, markersize=2)
        end
    end

    track_ids = sort(unique(Int.(transitions.track_id)))
    colors = [:black, :orange, :green, :purple, :brown, :cyan, :magenta, :gray]
    for (idx, track_id) in enumerate(track_ids)
        subset = sort(filter(row -> row.track_id == track_id, transitions), axis)
        label = track_id == 0 ? "Onset-refinement transitions" : "Transition track $track_id"
        color = track_id == 0 ? :black : colors[mod1(idx, length(colors))]
        yerr = (subset.mu .- subset.mu_lo, subset.mu_hi .- subset.mu)
        visible_label = show_transition_labels || track_id == 0 ? label : ""
        scatter!(p, subset[!, axis], subset.mu; yerror=yerr, label=visible_label, color=color, markersize=3)
        if track_id != 0 && nrow(subset) > 1
            plot!(p, subset[!, axis], subset.mu; color=color, alpha=0.65, label="")
        end
    end

    trivial_gaps = trivial_gap_counts(summary)
    gap_ticks = isempty(trivial_gaps) ? [0, 1] : minimum(trivial_gaps):maximum(trivial_gaps)
    gap_plot = plot(
        summary[!, axis], trivial_gaps;
        xlabel=xlabel,
        ylabel="Trivial gap count",
        label="Trivial gap count",
        color=:darkgreen,
        linewidth=2,
        marker=:diamond,
        markersize=3,
        legend=:topright,
        yticks=gap_ticks,
        xscale=xscale,
        size=(1000, 300),
        dpi=150,
    )
    return plot(p, gap_plot; layout=(2, 1), link=:x, size=(1000, 900))
end

function make_inverse_delta_gap_plot(summary, axis)
    axis == :Delta || error("Inverse-Delta gap plotting is only available for Delta sweeps")
    all(>(0), summary.Delta) || error("Inverse-Delta plotting requires all Delta values to be positive")
    inverse_delta = 1.0 ./ Float64.(summary.Delta)
    gaps = trivial_gap_counts(summary)
    order = sortperm(inverse_delta)
    tick_step = max(1, cld(maximum(gaps) - minimum(gaps), 8))
    gap_ticks = unique(vcat(collect(minimum(gaps):tick_step:maximum(gaps)), maximum(gaps)))
    plot(
        inverse_delta[order], gaps[order];
        xlabel="1/Δ",
        ylabel="Trivial gap count",
        title="Trivial gap count versus inverse Δ",
        label="Observed slices",
        color=:darkgreen,
        linewidth=2,
        marker=:diamond,
        markersize=4,
        yticks=gap_ticks,
        size=(1000, 600),
        dpi=150,
    )
end

function make_loglog_delta_gap_plot(summary, axis)
    axis == :Delta || error("Log-log gap plotting is only available for Delta sweeps")
    all(>(0), summary.Delta) || error("Log-log plotting requires all Delta values to be positive")
    gaps = trivial_gap_counts(summary)
    positive = gaps .> 0
    any(positive) || error("Log-log plotting requires at least one positive gap count")
    delta_all = Float64.(summary.Delta)
    gap_all = Float64.(gaps)
    fit_mask = positive .& (delta_all .> 10.0^-2.5)
    fit_count = count(fit_mask)
    fit_count >= 2 || error("Log-log linear fit requires at least two positive-count points with Delta > 10^-2.5")
    log_delta_fit = log10.(delta_all[fit_mask])
    log_gap_fit = log10.(gap_all[fit_mask])
    log_delta_center = mean(log_delta_fit)
    log_gap_center = mean(log_gap_fit)
    slope = sum((log_delta_fit .- log_delta_center) .* (log_gap_fit .- log_gap_center)) /
        sum(abs2, log_delta_fit .- log_delta_center)
    intercept = log_gap_center - slope * log_delta_center
    fitted_log_gap = intercept .+ slope .* log_delta_fit
    r_squared = 1 - sum(abs2, log_gap_fit .- fitted_log_gap) /
        sum(abs2, log_gap_fit .- log_gap_center)
    fit_line_log_delta = collect(range(minimum(log_delta_fit), maximum(log_delta_fit); length=200))
    fit_line_delta = 10.0 .^ fit_line_log_delta
    fit_line_gaps = 10.0 .^ (intercept .+ slope .* fit_line_log_delta)
    fit_label = "Fit: log10(gaps) = $(round(intercept; digits=3)) + $(round(slope; digits=3)) log10(Δ), R²=$(round(r_squared; digits=4))"
    fit_order = sortperm(delta_all[fit_mask])
    excluded_mask = positive .& .!fit_mask
    omitted_zeros = count(!, positive)
    p = plot(
        xlabel="Δ (log₁₀ axis)",
        ylabel="Trivial gap count (log₁₀ axis)",
        title="Gap count versus Δ (base-10 log-log; fit for Δ > 10^-2.5; $omitted_zeros zero-count samples omitted)",
        xscale=:log10,
        yscale=:log10,
        size=(1000, 600),
        dpi=150,
    )
    if any(excluded_mask)
        scatter!(p, delta_all[excluded_mask], gap_all[excluded_mask];
            label="Excluded from fit", color=:gray, alpha=0.75, markersize=4)
    end
    scatter!(p, delta_all[fit_mask], gap_all[fit_mask];
        label="Included in fit (n=$fit_count)", color=:darkorange, markersize=4)
    plot!(p, fit_line_delta, fit_line_gaps; label=fit_label, color=:black, linewidth=2)
    return p
end

function main()
    isempty(ARGS) && (usage(); error("Run directory required"))
    run_dir = abspath(ARGS[1])
    save_path = nothing
    show_points = false
    show_transition_labels = false
    i = 2
    while i <= length(ARGS)
        if ARGS[i] == "--save"
            i += 1
            i <= length(ARGS) || error("--save requires a path")
            save_path = abspath(ARGS[i])
        elseif ARGS[i] == "--points"
            show_points = true
        elseif ARGS[i] == "--show-transition-labels"
            show_transition_labels = true
        else
            error("Unknown option: $(ARGS[i])")
        end
        i += 1
    end

    transitions = load_transitions(run_dir)
    summary = load_slice_summary(run_dir)
    axis = sweep_axis(summary)
    xlabel = axis == :Delta ? "Δ" : "ρ = t₂/t₁"
    sort!(summary, axis)
    p = make_boundary_plot(run_dir, transitions, summary, axis;
        show_points, show_transition_labels)

    if save_path !== nothing
        mkpath(dirname(save_path))
        savefig(p, save_path)
        println("Saved plot to $save_path")
        if axis == :Delta
            stem, extension = splitext(save_path)
            log_path = stem * "_log" * extension
            log_plot = make_boundary_plot(run_dir, transitions, summary, axis;
                show_points, show_transition_labels, log_delta=true)
            savefig(log_plot, log_path)
            println("Saved log-Delta plot to $log_path")
            inverse_delta_path = stem * "_inverse_delta" * extension
            savefig(make_inverse_delta_gap_plot(summary, axis), inverse_delta_path)
            println("Saved inverse-Delta gap-count plot to $inverse_delta_path")
            loglog_delta_path = stem * "_loglog" * extension
            savefig(make_loglog_delta_gap_plot(summary, axis), loglog_delta_path)
            println("Saved log-log Delta gap-count plot to $loglog_delta_path")
        end
    else
        display(p)
        if axis == :Delta
            display(make_boundary_plot(run_dir, transitions, summary, axis;
                show_points, show_transition_labels, log_delta=true))
            display(make_inverse_delta_gap_plot(summary, axis))
            display(make_loglog_delta_gap_plot(summary, axis))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end