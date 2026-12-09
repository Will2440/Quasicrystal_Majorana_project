#!/usr/bin/env julia

using Statistics

include(joinpath(@__DIR__, "plot_transition_mu_region_by_gradient.jl"))

const DEFAULT_BOUNDARY_TOLERANCE = 1e-6
const MIN_LOGODDS_POINTS = 3

function logodds_trend(mu_rows::AbstractDataFrame; boundary_tolerance::Float64=DEFAULT_BOUNDARY_TOLERANCE)
    0 < boundary_tolerance < 0.5 || error("Boundary tolerance must be between 0 and 0.5")
    all(name -> name in propertynames(mu_rows), (:mu, :N, :mp)) ||
        error("Curve data must contain mu, N, and mp columns")
    isempty(mu_rows) && error("Cannot analyze an empty mu group")
    mu = Float64(first(mu_rows.mu))
    all(row -> Float64(row.mu) == mu, eachrow(mu_rows)) || error("Expected one mu value per group")
    sizes = Int.(mu_rows.N)
    length(unique(sizes)) == length(sizes) || error("Duplicate L values at mu=$mu")

    observations = Tuple{Float64,Float64}[]
    nonfinite = 0
    outside = 0
    near_boundary = 0
    for row in eachrow(mu_rows)
        mp = Float64(row.mp)
        if !isfinite(mp)
            nonfinite += 1
        elseif mp < -1.0 || mp > 0.0
            outside += 1
        elseif mp <= -1.0 + boundary_tolerance || mp >= -boundary_tolerance
            near_boundary += 1
        else
            push!(observations, (Float64(row.N), log1p(mp) - log(-mp)))
        end
    end
    sort!(observations; by=first)
    slopes = Float64[]
    for i in 1:(length(observations) - 1), j in (i + 1):length(observations)
        n1, z1 = observations[i]
        n2, z2 = observations[j]
        push!(slopes, (z2 - z1) / (n2 - n1))
    end
    slope = length(observations) >= MIN_LOGODDS_POINTS ? median(slopes) : missing
    phase = ismissing(slope) || iszero(slope) ? missing : slope < 0 ? 1 : 0
    comparable = count(!iszero, slopes)
    agreement = ismissing(phase) || comparable == 0 ? missing :
        count(value -> phase == 1 ? value < 0 : value > 0, slopes) / comparable
    return (
        mu=mu,
        logodds_slope_dz_dL=slope,
        logodds_phase=phase,
        logodds_direction_agreement=agreement,
        n_total=nrow(mu_rows),
        n_usable=length(observations),
        n_near_boundary=near_boundary,
        n_outside_bounds=outside,
        n_nonfinite=nonfinite,
        usable_min_L=isempty(observations) ? missing : Int(first(observations)[1]),
        usable_max_L=isempty(observations) ? missing : Int(last(observations)[1]),
        boundary_tolerance=boundary_tolerance,
    )
end

function compare_logodds_trends(curves::AbstractDataFrame, original::AbstractDataFrame;
                                boundary_tolerance::Float64=DEFAULT_BOUNDARY_TOLERANCE)
    all(name -> name in propertynames(original), (:mu, :phase, :robust_slope_dMP_dL)) ||
        error("Original diagnostics must contain mu, phase, and robust_slope_dMP_dL")
    trends = DataFrame([
        logodds_trend(group; boundary_tolerance=boundary_tolerance)
        for group in groupby(curves, :mu)
    ])
    nrow(trends) > 0 || error("No curves found")
    original_mu = Float64.(original.mu)
    length(unique(original_mu)) == nrow(original) || error("Duplicate mu values in original diagnostics")
    Set(Float64.(trends.mu)) == Set(original_mu) ||
        error("Curve and original-diagnostic mu grids differ")
    original_columns = select(original, :mu, :phase => :original_phase,
        :robust_slope_dMP_dL => :original_slope_dMP_dL)
    comparison = leftjoin(trends, original_columns; on=:mu)
    sort!(comparison, :mu)
    comparison.comparison = [
        ismissing(row.original_phase) || ismissing(row.logodds_phase) ? "unclassified" :
        row.original_phase == row.logodds_phase ? "agree" : "disagree"
        for row in eachrow(comparison)
    ]
    return comparison
end

function phase_transition_brackets(comparison::AbstractDataFrame)
    brackets = NamedTuple[]
    for (method, column) in (
        ("original", :original_phase),
        ("logodds", :logodds_phase),
    )
        previous = nothing
        for index in 1:nrow(comparison)
            phase = comparison[index, column]
            ismissing(phase) && continue
            phase in (0, 1) || error("Invalid phase $phase for $method at mu=$(comparison.mu[index])")
            if previous !== nothing && phase != comparison[previous, column]
                push!(brackets, (
                    method=method,
                    mu_low=Float64(comparison.mu[previous]),
                    mu_high=Float64(comparison.mu[index]),
                    phase_low=Int(comparison[previous, column]),
                    phase_high=Int(phase),
                    unclassified_between=index - previous - 1,
                ))
            end
            previous = index
        end
    end
    return isempty(brackets) ? DataFrame(
        method=String[], mu_low=Float64[], mu_high=Float64[], phase_low=Int[],
        phase_high=Int[], unclassified_between=Int[],
    ) : DataFrame(brackets)
end

function boundary_tolerance_sensitivity(curves::AbstractDataFrame, original::AbstractDataFrame,
                                        primary::AbstractDataFrame, tolerance::Float64)
    comparisons = DataFrame[]
    summaries = NamedTuple[]
    for cutoff in sort(unique([1e-8, tolerance, 1e-4, 1e-3]))
        result = cutoff == tolerance ? primary :
            compare_logodds_trends(curves, original; boundary_tolerance=cutoff)
        push!(comparisons, select(result, :mu, :boundary_tolerance, :logodds_slope_dz_dL,
            :logodds_phase, :original_phase, :comparison, :n_usable))
        brackets = phase_transition_brackets(result)
        push!(summaries, (
            boundary_tolerance=cutoff,
            agree=count(==("agree"), result.comparison),
            disagree=count(==("disagree"), result.comparison),
            unclassified=count(==("unclassified"), result.comparison),
            logodds_transition_brackets=count(==("logodds"), brackets.method),
            minimum_usable_L=minimum(result.n_usable),
        ))
    end
    return DataFrame(summaries), vcat(comparisons...)
end

function plot_logodds_comparison(comparison::AbstractDataFrame, output_path::AbstractString)
    mu = Float64.(comparison.mu)
    slopes = [ismissing(value) ? NaN : Float64(value) for value in comparison.logodds_slope_dz_dL]
    trend_plot = plot(
        mu, slopes;
        color=:black, linewidth=1.2, label="",
        xlabel="Chemical potential μ",
        ylabel="Log-odds slope dz/dL",
        title="Signed log-odds trend vs μ",
        xlims=extrema(mu), grid=true, gridalpha=0.2,
        legend=false,
    )
    hline!(trend_plot, [0.0]; color=:black, linestyle=:dash, linewidth=1, label="")
    for (phase, color) in ((1, :darkred), (0, :darkgreen))
        indices = findall(index -> !ismissing(comparison.logodds_phase[index]) &&
            comparison.logodds_phase[index] == phase, eachindex(mu))
        scatter!(trend_plot, mu[indices], slopes[indices];
            color=color, markersize=1.5, markerstrokewidth=0, label="")
    end

    phase_grid = Matrix{Int}(undef, 2, length(mu))
    for (index, row) in enumerate(eachrow(comparison))
        phase_grid[1, index] = ismissing(row.original_phase) ? -1 : Int(row.original_phase)
        phase_grid[2, index] = ismissing(row.logodds_phase) ? -1 : Int(row.logodds_phase)
    end
    phase_plot = heatmap(
        mu, [1, 2], phase_grid;
        color=cgrad([:gray, :darkgreen, :darkred], 3; categorical=true),
        clims=(-1.5, 1.5), colorbar=false,
        xlims=extrema(mu), ylims=(0.5, 2.5),
        yticks=([1, 2], ["Original", "Log-odds"]),
        xlabel="Chemical potential μ",
        title="Phase comparison: red = negative; green = positive; gray = unclassified",
        titlefontsize=9, grid=false,
    )
    figure = plot(trend_plot, phase_plot;
        layout=grid(2, 1, heights=[0.78, 0.22]), size=(1400, 850))
    savefig(figure, output_path)
    return output_path
end

function run_logodds_analysis(args=ARGS)
    length(args) <= 3 ||
        error("Usage: analyze_mp_logodds_trends.jl [analysis_dir] [output_dir] [boundary_tolerance]")
    analysis_dir = isempty(args) ? DEFAULT_ANALYSIS_DIR : abspath(args[1])
    output_dir = length(args) < 2 ? joinpath(analysis_dir, "logodds_trend_analysis") : abspath(args[2])
    tolerance = length(args) < 3 ? DEFAULT_BOUNDARY_TOLERANCE :
        something(tryparse(Float64, args[3]), NaN)
    0 < tolerance < 0.5 || error("Boundary tolerance must be between 0 and 0.5")
    curves_path = joinpath(analysis_dir, "mp_averaged_by_mu_and_L.csv")
    original_path = joinpath(analysis_dir, "mp_size_trend_diagnostics.csv")
    isfile(curves_path) || error("Averaged MP curves not found: $curves_path")
    isfile(original_path) || error("Original trend diagnostics not found: $original_path")
    curves = CSV.read(curves_path, DataFrame)
    original = CSV.read(original_path, DataFrame)
    comparison = compare_logodds_trends(curves, original; boundary_tolerance=tolerance)
    brackets = phase_transition_brackets(comparison)
    sensitivity, sensitivity_details =
        boundary_tolerance_sensitivity(curves, original, comparison, tolerance)
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "logodds_phase_comparison.csv"), comparison)
    CSV.write(joinpath(output_dir, "phase_transition_brackets.csv"), brackets)
    CSV.write(joinpath(output_dir, "boundary_tolerance_sensitivity.csv"), sensitivity)
    CSV.write(joinpath(output_dir, "boundary_tolerance_phase_details.csv"), sensitivity_details)
    plot_logodds_comparison(comparison, joinpath(output_dir, "logodds_slope_and_phase_comparison.svg"))

    transition_summary = select(comparison, :mu, :logodds_slope_dz_dL,
        :logodds_phase => :phase)
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.84, 1.90,
        joinpath(output_dir, "mu_1p84_to_1p9_transition_region_logodds_gradient_fixed_clims.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 3.5e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 1.0e-3, 2.5e-3, 3.5e-3],
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.84, 1.90,
        joinpath(output_dir, "mu_1p84_to_1p9_transition_region_logodds_gradient_fixed_clims_linear_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 3.5e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 1.0e-3, 2.5e-3, 3.5e-3],
        x_scale=:identity,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.84, 1.90,
        joinpath(output_dir, "mu_1p84_to_1p9_transition_region_logodds_gradient_balanced_colorbar.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 3.5e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 1.0e-3, 2.5e-3, 3.5e-3],
        balance_colorbar_halves=true,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.84, 1.90,
        joinpath(output_dir, "mu_1p84_to_1p9_transition_region_logodds_gradient_balanced_colorbar_linear_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 3.5e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 1.0e-3, 2.5e-3, 3.5e-3],
        x_scale=:identity,
        balance_colorbar_halves=true,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.85, 1.90,
        joinpath(output_dir, "mu_1p85_to_1p9_transition_region_logodds_gradient_balanced_colorbar_mu_gradient_track_log_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 4.0e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 2.0e-3, 4.0e-3],
        balance_colorbar_halves=true,
        mu_gradient_track=true,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.85, 1.90,
        joinpath(output_dir, "mu_1p85_to_1p9_transition_region_logodds_gradient_balanced_colorbar_mu_gradient_track_linear_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 4.0e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 2.0e-3, 4.0e-3],
        x_scale=:identity,
        balance_colorbar_halves=true,
        mu_gradient_track=true,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.85, 1.90,
        joinpath(output_dir, "mu_1p85_to_1p9_transition_region_logodds_gradient_asymmetric_colorbar_mu_gradient_track_log_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 4.0e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 2.0e-3, 4.0e-3],
        x_scale=:log10,
        mu_gradient_track=true,
    )
    plot_transition_mu_region_by_gradient(
        curves, transition_summary, 1.85, 1.90,
        joinpath(output_dir, "mu_1p85_to_1p9_transition_region_logodds_gradient_asymmetric_colorbar_mu_gradient_track_linear_x.svg");
        omit_L_ranks=OMIT_L_RANKS,
        slope_column=:logodds_slope_dz_dL,
        gradient_label="Log-odds slope dz/dL",
        fixed_color_limits=(-4.5e-2, 4.0e-3),
        fixed_colorbar_ticks=[-4.5e-2, -3.0e-2, -1.5e-2, 0.0, 2.0e-3, 4.0e-3],
        x_scale=:identity,
        mu_gradient_track=true,
    )
    println("Boundary tolerance: $tolerance; minimum usable L values: $MIN_LOGODDS_POINTS")
    println("Phase comparison: $(count(==("agree"), comparison.comparison)) agree, " *
        "$(count(==("disagree"), comparison.comparison)) disagree, " *
        "$(count(==("unclassified"), comparison.comparison)) unclassified")
    println("Transition brackets (phase 1 = negative, phase 0 = positive):")
    show(stdout, MIME("text/plain"), brackets; allrows=true, allcols=true)
    println()
    println("Boundary-tolerance sensitivity:")
    show(stdout, MIME("text/plain"), sensitivity; allrows=true, allcols=true)
    println()
    println("Saved outputs to $output_dir")
    return comparison, brackets
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_logodds_analysis()
end
