#!/usr/bin/env julia

using CSV
using DataFrames
using Plots
using Printf

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "../../.."))
const DATASET_NAME = "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(2-1597-55)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(0p875-1p125-5)_kappa(0p0001-0p0001-1)"
const DEFAULT_ANALYSIS_DIR = joinpath(
    PROJECT_ROOT,
    "simulations", "results", "NsNPMid", DATASET_NAME,
    "mp_size_trend_analysis", "N_100_1000",
)
const OMIT_L_RANKS = [2, 5, 7, 9, 13, 16]

function gradient_color_map(lower::Float64, upper::Float64)
    lower < 0.0 < upper || error("Gradient range must contain both negative and positive values")
    return cgrad([:darkred, :white, :darkgreen], [0.0, 0.5, 1.0])
end

function gradient_color_position(value::Float64, lower::Float64, upper::Float64;
                                 negative_exponent::Float64=0.4,
                                 positive_exponent::Float64=0.8)
    0.0 < negative_exponent <= 1.0 ||
        error("Negative color-stretch exponent must be in (0, 1]")
    0.0 < positive_exponent <= 1.0 ||
        error("Positive color-stretch exponent must be in (0, 1]")
    if value < 0.0
        return 0.5 * (1.0 - (abs(value) / abs(lower))^negative_exponent)
    elseif value > 0.0
        return 0.5 + 0.5 * (value / upper)^positive_exponent
    end
    return 0.5
end

function plot_transition_mu_region_by_gradient(
    curves::AbstractDataFrame,
    summary::AbstractDataFrame,
    lower_mu::Float64,
    upper_mu::Float64,
    output_path::AbstractString;
    omit_L_ranks::AbstractVector{<:Integer}=Int[],
    slope_column::Symbol=:robust_slope_dMP_dL,
    gradient_label::AbstractString="Gradient dMP/dL",
    negative_color_exponent::Float64=0.4,
    positive_color_exponent::Float64=0.8,
    fixed_color_limits::Union{Nothing,Tuple{Float64,Float64}}=nothing,
    fixed_colorbar_ticks::Union{Nothing,Vector{Float64}}=nothing,
    x_scale::Symbol=:log10,
    balance_colorbar_halves::Bool=false,
    mu_gradient_track::Bool=false,
)
    x_scale in (:log10, :identity) ||
        error("Unsupported x-axis scale $x_scale; expected :log10 or :identity")
    0.0 < negative_color_exponent <= 1.0 ||
        error("Negative color-stretch exponent must be in (0, 1]")
    0.0 < positive_color_exponent <= 1.0 ||
        error("Positive color-stretch exponent must be in (0, 1]")
    required_curves = (:mu, :N, :mp)
    required_summary = (:mu, slope_column, :phase)
    all(name -> name in propertynames(curves), required_curves) ||
        error("Curve data must contain columns $(collect(required_curves))")
    all(name -> name in propertynames(summary), required_summary) ||
        error("Trend diagnostics must contain columns $(collect(required_summary))")

    available_L = sort(unique(Int.(curves.N)))
    x_ticks = collect(
        ceil(Int, minimum(available_L) / 100) * 100:
        100:
        floor(Int, maximum(available_L) / 100) * 100,
    )
    all(rank -> 1 <= rank <= length(available_L), omit_L_ranks) ||
        error("L-rank positions must be between 1 and $(length(available_L))")
    omitted_L = Set(available_L[Int(rank)] for rank in omit_L_ranks)
    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    slope_by_mu = Dict(
        Float64(row.mu) => ismissing(row[slope_column]) ? NaN : Float64(row[slope_column])
        for row in eachrow(summary)
    )
    available_mu = sort(unique(Float64.(curves.mu)))
    region_mus = filter(mu -> lower_mu - 1e-10 <= mu <= upper_mu + 1e-10, available_mu)
    isempty(region_mus) && error("No mu values found in requested range [$lower_mu, $upper_mu]")
    all(mu -> haskey(slope_by_mu, mu) && isfinite(slope_by_mu[mu]), region_mus) ||
        error("Missing finite trend gradients for one or more mu values in the requested region")
    all(mu -> !ismissing(get(phase_by_mu, mu, missing)), region_mus) ||
        error("Unclassified mu values in the requested region cannot be assigned a fill color")

    negative_mus = filter(mu -> get(phase_by_mu, mu, missing) == 1, region_mus)
    positive_mus = filter(mu -> get(phase_by_mu, mu, missing) == 0, region_mus)
    isempty(negative_mus) && error("No negative-trend mu values in [$lower_mu, $upper_mu]")
    isempty(positive_mus) && error("No positive-trend mu values in [$lower_mu, $upper_mu]")

    slopes = [slope_by_mu[mu] for mu in region_mus]
    minimum(slopes) < 0.0 < maximum(slopes) ||
        error("The requested region must contain both negative and positive gradients")
    color_limits = fixed_color_limits === nothing ?
        (minimum(slopes), maximum(slopes)) : fixed_color_limits
    color_limits[1] < 0.0 < color_limits[2] ||
        error("Color limits must contain zero")
    color_limits[1] <= minimum(slopes) && maximum(slopes) <= color_limits[2] ||
        error("Color limits $color_limits do not include the full gradient range $(extrema(slopes))")
    if fixed_colorbar_ticks !== nothing
        all(tick -> color_limits[1] <= tick <= color_limits[2], fixed_colorbar_ticks) ||
            error("Colorbar ticks must lie within the color limits")
    end
    color_map = gradient_color_map(color_limits...)
    color_by_mu = Dict(
        mu => get(color_map, gradient_color_position(
            slope_by_mu[mu], color_limits...;
            negative_exponent=negative_color_exponent,
            positive_exponent=positive_color_exponent))
        for mu in region_mus
    )

    rows_at_mu(mu) = sort(
        filter(
            row -> isapprox(Float64(row.mu), mu; atol=1e-10) &&
                   isfinite(row.mp) &&
                   !(Int(row.N) in omitted_L),
            curves,
        ),
        :N,
    )
    transition_plot = plot(
        xlabel="System length L",
        ylabel="Majorana polarization MP",
        title=@sprintf("MP vs L near sign transition, mu=%.4g-%.4g", lower_mu, upper_mu),
        xscale=x_scale,
        xlims=extrema(Float64.(curves.N)),
        xticks=(x_ticks, string.(x_ticks)),
        ylims=(-1.0, 0.0),
        framestyle=:box,
        tick_direction=:out,
        grid=false,
        legend=false,
    )
    for (phase_mus, fill_boundary, boundary_index, neighbor_offset) in (
        (negative_mus, -1.0, 1, -1),
        (positive_mus, 0.0, length(positive_mus), 1),
    )
        for (index, mu) in enumerate(phase_mus)
            rows = rows_at_mu(mu)
            if index == boundary_index
                fill_rows = rows
                fill_range = fill_boundary
            else
                adjacent_mp_by_L = Dict(
                    Int(row.N) => Float64(row.mp)
                    for row in eachrow(rows_at_mu(phase_mus[index + neighbor_offset]))
                )
                fill_rows = filter(row -> haskey(adjacent_mp_by_L, Int(row.N)), rows)
                isempty(fill_rows) &&
                    error("No shared finite L values for mu=$mu and its adjacent mu")
                fill_range = [adjacent_mp_by_L[Int(L)] for L in fill_rows.N]
            end
            plot!(
                transition_plot,
                fill_rows.N,
                fill_rows.mp;
                fillrange=fill_range,
                fillcolor=color_by_mu[mu],
                fillalpha=1.0,
                linealpha=0.0,
                label="",
            )
        end
    end
    for mu in region_mus
        phase = get(phase_by_mu, mu, missing)
        ismissing(phase) && continue
        rows = rows_at_mu(mu)
        plot!(
            transition_plot,
            rows.N,
            rows.mp;
            color=color_by_mu[mu],
            linewidth=1.5,
            label="",
        )
    end

    ordered_mus = sort(region_mus; by=mu -> (slope_by_mu[mu], mu))
    colorbar_coordinate(value) = balance_colorbar_halves ?
        (value < 0.0 ? value / abs(color_limits[1]) : value / color_limits[2]) : value
    colorbar_limits = balance_colorbar_halves ? (-1.0, 1.0) : color_limits
    label_positions = collect(range(colorbar_limits[1], colorbar_limits[2];
        length=length(ordered_mus)))
    colorbar_positions = collect(range(colorbar_limits[1], colorbar_limits[2]; length=256))
    gradient_values = balance_colorbar_halves ?
        [position < 0.0 ? position * abs(color_limits[1]) : position * color_limits[2]
         for position in colorbar_positions] :
        colorbar_positions
    gradient_matrix = repeat(reshape(
        gradient_color_position.(gradient_values, color_limits[1], color_limits[2];
            negative_exponent=negative_color_exponent,
            positive_exponent=positive_color_exponent), :, 1), 1, 2)
    gradient_ticks = fixed_colorbar_ticks === nothing ?
        sort(unique(vcat(collect(range(color_limits[1], color_limits[2]; length=5)), [0.0]))) :
        fixed_colorbar_ticks
    gradient_tick_labels = mu_gradient_track ?
        [@sprintf("%.3g", value) for value in gradient_ticks] :
        [@sprintf("%.2e", value) for value in gradient_ticks]
    color_key = heatmap(
        mu_gradient_track ? [-0.5, 0.5] : [0.0, 0.2],
        colorbar_positions,
        gradient_matrix;
        color=color_map,
        clims=(0.0, 1.0),
        colorbar=false,
        xlims=mu_gradient_track ? (-1.0, 1.0) : (-0.15, 2.2),
        ylims=colorbar_limits,
        xticks=false,
        yticks=([colorbar_coordinate(value) for value in gradient_ticks],
            gradient_tick_labels),
        minorticks=mu_gradient_track ? 2 : false,
        tick_direction=:out,
        ylabel=mu_gradient_track ? "Gradient dz/dL" :
            balance_colorbar_halves ?
            "$gradient_label (equal sign halves; nonlinear color stretch)" :
            "$gradient_label (nonlinear color stretch)",
        title=mu_gradient_track ? "gradient color key" : "mu at each gradient",
        framestyle=:box,
        grid=false,
        legend=false,
        tickfontsize=7,
        guidefontsize=8,
        titlefontsize=9,
    )
    if !mu_gradient_track
        for (mu, label_y) in zip(ordered_mus, label_positions)
            slope = slope_by_mu[mu]
            marker_y = colorbar_coordinate(slope)
            color = color_by_mu[mu]
            plot!(color_key, [0.2, 0.48], [marker_y, label_y];
                color=color, linewidth=0.8, label="")
            scatter!(color_key, [0.2], [marker_y];
                color=color, markersize=2.5, markerstrokewidth=0, label="")
            annotate!(color_key, 0.55, label_y,
                text(@sprintf("mu=%.4f", mu), 7, :left, :black))
        end
    end

    figure = if mu_gradient_track
        mu_ticks = collect(ceil(Int, lower_mu * 100):floor(Int, upper_mu * 100)) ./ 100
        mu_padding = 0.04 * (upper_mu - lower_mu)
        track_ticks = sort(unique(vcat(
            colorbar_coordinate.(gradient_ticks),
            [colorbar_coordinate(0.0)],
        )))
        track_tick_values = balance_colorbar_halves ?
            [value < 0.0 ? value * abs(color_limits[1]) : value * color_limits[2]
             for value in track_ticks] :
            track_ticks
        track_tick_labels = [@sprintf("%.3g", value) for value in track_tick_values]
        ordered_mu = sort(region_mus)
        track_x = [colorbar_coordinate(slope_by_mu[mu]) for mu in ordered_mu]
        track = plot(
            xlabel=balance_colorbar_halves ?
                "$gradient_label (balanced sign scale)" : gradient_label,
            ylabel="Chemical potential mu",
            title=@sprintf("mu progression, %.2f-%.2f", lower_mu, upper_mu),
            xlims=colorbar_limits,
            ylims=(lower_mu - mu_padding, upper_mu + mu_padding),
            xticks=(track_ticks, track_tick_labels),
            yticks=(mu_ticks, [@sprintf("%.2f", value) for value in mu_ticks]),
            minorticks=2,
            framestyle=:box,
            tick_direction=:out,
            grid=false,
            legend=false,
            tickfontsize=8,
            guidefontsize=9,
            titlefontsize=10,
        )
        plot!(track, track_x, ordered_mu;
            color=:gray55, linewidth=1.2, label="")
        vline!(track, [0.0];
            color=:gray35, linestyle=:dash, linewidth=1.0, label="")
        scatter!(track, track_x, ordered_mu;
            color=[color_by_mu[mu] for mu in ordered_mu],
            markersize=balance_colorbar_halves ? 4.5 : 3.0,
            markerstrokewidth=0.3, markerstrokecolor=:white,
            label="")
        layout_widths = balance_colorbar_halves ?
            [0.68, 0.08, 0.24] : [0.62, 0.08, 0.30]
        plot(
            transition_plot,
            color_key,
            track;
            layout=grid(1, 3, widths=layout_widths),
            size=(1900, 900),
        )
    else
        plot(
            transition_plot,
            color_key;
            layout=grid(1, 2, widths=[0.78, 0.22]),
            size=(1700, 900),
        )
    end
    mkpath(dirname(output_path))
    savefig(figure, output_path)
    omitted_text = isempty(omitted_L) ? "none" : join(sort!(collect(omitted_L)), ", ")
    println("Saved $output_path")
    println("  mu values: $(length(region_mus)); gradient range: $(color_limits)")
    println("  omitted L: $omitted_text")
    return output_path
end

function main(args=ARGS)
    length(args) <= 2 || error("Usage: plot_transition_mu_region_by_gradient.jl [analysis_dir] [output.svg]")
    analysis_dir = isempty(args) ? DEFAULT_ANALYSIS_DIR : abspath(args[1])
    output_path = length(args) < 2 ?
        joinpath(
            analysis_dir,
            "selected_mu_and_transition_plots",
            "mu_1p84_to_1p9_transition_region_omitting_L_ranks_2_5_7_9_13_16_gradient_asymmetric_green.svg",
        ) : abspath(args[2])
    curves_path = joinpath(analysis_dir, "mp_averaged_by_mu_and_L.csv")
    summary_path = joinpath(analysis_dir, "mp_size_trend_diagnostics.csv")
    isfile(curves_path) || error("Averaged MP curves not found: $curves_path")
    isfile(summary_path) || error("Trend diagnostics not found: $summary_path")
    curves = CSV.read(curves_path, DataFrame)
    summary = CSV.read(summary_path, DataFrame)
    return plot_transition_mu_region_by_gradient(
        curves,
        summary,
        1.84,
        1.90,
        output_path;
        omit_L_ranks=OMIT_L_RANKS,
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
