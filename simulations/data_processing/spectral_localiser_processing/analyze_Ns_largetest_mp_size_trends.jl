using CSV
using DataFrames
using Glob
using JLD2
using Plots
using Printf
using Statistics

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "../../.."))
const DATA_ROOT = joinpath(PROJECT_ROOT, "simulations", "raw_data", "Ns_largetest")
const DATASET_NAME = "hp_slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(2-5000-64)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-31)_Delta(0p05-0p05-1)_x0(0p875-1p125-5)_kappa(0p0001-0p0001-1)"
const INPUT_DIR = joinpath(DATA_ROOT, DATASET_NAME)
const OUTPUT_DIR = joinpath(
    PROJECT_ROOT,
    "simulations", "results", "Ns_largetest", DATASET_NAME, "mp_size_trend_analysis",
)
const MU_PLOT_DIR = joinpath(OUTPUT_DIR, "mp_vs_L_by_mu")
const L_PLOT_DIR = joinpath(OUTPUT_DIR, "mp_vs_mu_by_L")

const FIBONACCI_SIZES = [2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987, 1597, 2584, 4181]
const MIN_POINTS_FOR_TREND = 3
const MP_Y_LIMITS = (-1.02, 0.02)
const MP_PLUS_ONE_LOG_FLOOR = 1e-16
const POSITIVE_COLOR = :seagreen
const NEGATIVE_COLOR = :indianred
const UNCLASSIFIED_COLOR = :gray50

function load_results(folder::AbstractString)
    isdir(folder) || error("Input directory not found: $folder")
    paths = sort(glob("*.jld2", folder))
    isempty(paths) && error("No JLD2 files found in $folder")

    frames = DataFrame[]
    for path in paths
        data = JLD2.load(path)
        haskey(data, "results_df") || error("Missing results_df in $path")
        push!(frames, DataFrame(data["results_df"]))
    end

    df = vcat(frames...; cols=:union)
    required = ("N", "mu", "mp", "t_n", "Delta")
    missing_columns = filter(column -> !(column in names(df)), required)
    isempty(missing_columns) || error("Missing required columns: $(join(missing_columns, ", "))")
    isempty(df) && error("No data rows found in $folder")
    return df
end

function finite_mean(values)
    finite_values = filter(isfinite, Float64.(values))
    return isempty(finite_values) ? NaN : mean(finite_values)
end

function mean_size_curves(df::AbstractDataFrame)
    averaged = combine(
        groupby(df, [:mu, :N]),
        :mp => finite_mean => :mp,
        nrow => :n_observations,
    )
    sort!(averaged, [:mu, :N])
    return averaged
end

function size_trend_for_mu(mu_rows::AbstractDataFrame)
    finite_rows = filter(row -> isfinite(row.mp), mu_rows)
    sort!(finite_rows, :N)
    sizes = Float64.(finite_rows.N)
    mp_values = Float64.(finite_rows.mp)
    n_sizes = length(sizes)

    pair_slopes = Float64[]
    concordant = 0
    discordant = 0
    for first_index in 1:(n_sizes - 1), second_index in (first_index + 1):n_sizes
        push!(pair_slopes,
              (mp_values[second_index] - mp_values[first_index]) /
              (sizes[second_index] - sizes[first_index]))
        if mp_values[second_index] > mp_values[first_index]
            concordant += 1
        elseif mp_values[second_index] < mp_values[first_index]
            discordant += 1
        end
    end

    slope = n_sizes >= MIN_POINTS_FOR_TREND ? median(pair_slopes) : NaN
    comparable_pairs = concordant + discordant
    tau = comparable_pairs == 0 ? NaN : (concordant - discordant) / comparable_pairs
    agreement = comparable_pairs == 0 || !isfinite(slope) || iszero(slope) ? NaN :
                (slope > 0.0 ? concordant : discordant) / comparable_pairs
    phase = !isfinite(slope) || iszero(slope) ? missing : (slope > 0.0 ? 0 : 1)
    intercept = isfinite(slope) ? median(mp_values .- slope .* sizes) : NaN

    return (
        mu=Float64(first(mu_rows.mu)),
        robust_slope_dMP_dL=slope,
        theil_sen_intercept=intercept,
        kendall_tau=tau,
        direction_agreement=agreement,
        n_sizes=n_sizes,
        min_L=n_sizes == 0 ? missing : Int(minimum(sizes)),
        max_L=n_sizes == 0 ? missing : Int(maximum(sizes)),
        n_nonfinite=nrow(mu_rows) - n_sizes,
        phase=phase,
        trend_sign=ismissing(phase) ? "unclassified" : phase == 0 ? "positive" : "negative",
        finite_rows=finite_rows,
    )
end

function analyze_trends(curves::AbstractDataFrame)
    results = [size_trend_for_mu(group) for group in groupby(curves, :mu)]
    sort!(results; by=result -> result.mu)
    summary = DataFrame(
        mu=getproperty.(results, :mu),
        robust_slope_dMP_dL=getproperty.(results, :robust_slope_dMP_dL),
        theil_sen_intercept=getproperty.(results, :theil_sen_intercept),
        kendall_tau=getproperty.(results, :kendall_tau),
        direction_agreement=getproperty.(results, :direction_agreement),
        n_sizes=getproperty.(results, :n_sizes),
        min_L=getproperty.(results, :min_L),
        max_L=getproperty.(results, :max_L),
        n_nonfinite=getproperty.(results, :n_nonfinite),
        phase=getproperty.(results, :phase),
        trend_sign=getproperty.(results, :trend_sign),
    )
    return results, summary
end

function analyze_fibonacci_trends(curves::AbstractDataFrame)
    fibonacci_curves = filter(row -> Int(row.N) in FIBONACCI_SIZES, curves)
    isempty(fibonacci_curves) && return fibonacci_curves, nothing
    return fibonacci_curves, analyze_trends(fibonacci_curves)
end

function sign_color(phase)
    ismissing(phase) && return UNCLASSIFIED_COLOR
    return phase == 0 ? POSITIVE_COLOR : NEGATIVE_COLOR
end

function safe_label(value::Real)
    return replace(string(value), "." => "p", "-" => "m")
end

function colorbar_scale_ticks(lower::Float64, upper::Float64, logarithmic::Bool)
    if !logarithmic
        if lower == -1.0 && upper == 0.0
            return [-1.0, -0.5, 0.0], ["-1", "-0.5", "0"]
        end
        ticks = collect(range(lower, upper; length=3))
        return ticks, [@sprintf("%.3g", value) for value in ticks]
    end
    ticks = sort(unique(vcat(
        [lower],
        filter(value -> lower < value < upper, [-12.0, -9.0, -6.0, -3.0, -2.0, -1.0]),
        [upper],
    )))
    return ticks, [@sprintf("%.3g", value) for value in ticks]
end

function color_scale_limits(values::AbstractVector{<:Real},
                            fixed_limits::Tuple{Float64,Float64},
                            use_natural_range::Bool)
    use_natural_range && isempty(values) && return fixed_limits
    use_natural_range || return fixed_limits
    lower, upper = extrema(values)
    if lower == upper
        padding = max(abs(lower), 1.0) * sqrt(eps(Float64))
        return lower - padding, upper + padding
    end
    return lower, upper
end

function plot_mp_vs_L(result; dpi::Int=170)
    curve = result.finite_rows
    lower_L, upper_L = extrema(Float64.(curve.N))
    slope_text = isfinite(result.robust_slope_dMP_dL) ?
                 @sprintf("%.4e", result.robust_slope_dMP_dL) : "unavailable"
    agreement_text = isfinite(result.direction_agreement) ?
                     @sprintf("%.3f", result.direction_agreement) : "unavailable"
    p = plot(
        xlabel="System length L",
        ylabel="Majorana polarization MP",
        title="MP vs L at mu=$(result.mu)",
        xscale=:log10,
        xlims=(lower_L, upper_L),
        ylims=MP_Y_LIMITS,
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:bottomright,
        legendfontsize=8,
        size=(900, 600),
        dpi=dpi,
    )
    plot!(
        p,
        curve.N,
        curve.mp;
        color=sign_color(result.phase),
        linewidth=1.5,
        marker=:circle,
        markersize=3,
        label="Observed MP ($(result.n_sizes) L values)",
    )
    if isfinite(result.robust_slope_dMP_dL)
        fitted_L = [lower_L, upper_L]
        fitted_mp = result.theil_sen_intercept .+ result.robust_slope_dMP_dL .* fitted_L
        plot!(
            p,
            fitted_L,
            fitted_mp;
            color=:black,
            linestyle=:dash,
            linewidth=1.3,
            label="Theil-Sen slope=$(slope_text)",
        )
    end
    annotate!(
        p,
        lower_L * 1.15,
        MP_Y_LIMITS[2] - 0.06,
        text("sign=$(result.trend_sign), agreement=$(agreement_text), tau=$(round(result.kendall_tau; digits=3))", 8, :left),
    )
    return p
end

function plot_individual_mu_curves(curves::AbstractDataFrame, summary::AbstractDataFrame,
                                   output_dir::AbstractString; dpi::Int=140)
    mkpath(output_dir)
    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    mu_values = sort(unique(Float64.(curves.mu)))
    saved = 0
    for (mu_index, mu) in enumerate(mu_values)
        rows = sort(
            filter(row -> Float64(row.mu) == mu && isfinite(row.mp), curves),
            :N,
        )
        isempty(rows) && continue
        phase = get(phase_by_mu, mu, missing)
        p = plot(
            xlabel="System length L",
            ylabel="Majorana polarization MP",
            title="MP vs L at mu=$(mu) ($(ismissing(phase) ? "unclassified" : phase == 0 ? "positive trend" : "negative trend"))",
            xscale=:log10,
            xlims=extrema(Float64.(rows.N)),
            ylims=MP_Y_LIMITS,
            framestyle=:box,
            grid=true,
            gridalpha=0.25,
            legend=false,
            size=(850, 600),
            dpi=dpi,
        )
        plot!(
            p,
            rows.N,
            rows.mp;
            color=sign_color(phase),
            linewidth=1.6,
            marker=:circle,
            markersize=3,
            label="",
        )
        path = joinpath(
            output_dir,
            "mp_vs_L_mu_$(lpad(string(mu_index), 4, '0'))_$(safe_label(mu)).svg",
        )
        savefig(p, path)
        saved += 1
    end
    println("Saved $saved per-mu plots to $output_dir")
    return saved
end

function save_transition_mu_region_plot(
    curves::AbstractDataFrame,
    summary::AbstractDataFrame,
    lower_mu::Float64,
    upper_mu::Float64,
    output_path::AbstractString;
    omit_L_ranks::AbstractVector{<:Integer}=Int[],
)
    available_L = sort(unique(Int.(curves.N)))
    all(rank -> 1 <= rank <= length(available_L), omit_L_ranks) ||
        error("L-rank positions must be between 1 and $(length(available_L))")
    omitted_L = Set(available_L[Int(rank)] for rank in omit_L_ranks)
    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    available_mu = sort(unique(Float64.(curves.mu)))
    region_mus = filter(mu -> lower_mu - 1e-10 <= mu <= upper_mu + 1e-10, available_mu)
    isempty(region_mus) && error("No mu values found in requested range [$lower_mu, $upper_mu]")
    negative_mus = filter(mu -> get(phase_by_mu, mu, missing) == 1, region_mus)
    positive_mus = filter(mu -> get(phase_by_mu, mu, missing) == 0, region_mus)
    isempty(negative_mus) && error("No negative-trend mu values in [$lower_mu, $upper_mu]")
    isempty(positive_mus) && error("No positive-trend mu values in [$lower_mu, $upper_mu]")

    negative_palette = cgrad(:Reds, length(negative_mus); categorical=true)
    positive_palette = cgrad(:Greens, length(positive_mus); categorical=true)
    color_by_mu = Dict{Float64,Any}()
    for (index, mu) in enumerate(negative_mus)
        color_by_mu[mu] = negative_palette[length(negative_mus) - index + 1]
    end
    for (index, mu) in enumerate(positive_mus)
        color_by_mu[mu] = positive_palette[index]
    end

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
        xscale=:log10,
        xlims=extrema(Float64.(curves.N)),
        ylims=(-1.0, 0.0),
        framestyle=:box,
        grid=false,
        legend=false,
        size=(1250, 900),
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
            label=@sprintf("mu=%.4f (%s)", mu, phase == 1 ? "negative" : "positive"),
        )
    end

    colorbar_mus = filter(mu -> !ismissing(get(phase_by_mu, mu, missing)), region_mus)
    colorbar_plot = plot(
        xlims=(0.0, 1.0),
        ylims=(0.5, length(colorbar_mus) + 0.5),
        xticks=false,
        yticks=(collect(eachindex(colorbar_mus)), [@sprintf("%.4f", mu) for mu in colorbar_mus]),
        ylabel="mu",
        framestyle=:box,
        grid=false,
        legend=false,
        tickfontsize=7,
    )
    for (index, mu) in enumerate(colorbar_mus)
        plot!(
            colorbar_plot,
            Shape(
                [0.0, 1.0, 1.0, 0.0],
                [index - 0.5, index - 0.5, index + 0.5, index + 0.5],
            );
            fillcolor=color_by_mu[mu],
            linecolor=color_by_mu[mu],
            linewidth=0.5,
            label="",
        )
    end
    transition_figure = plot(
        transition_plot,
        colorbar_plot;
        layout=grid(1, 2, widths=[0.88, 0.12]),
        size=(1500, 900),
    )

    mkpath(dirname(output_path))
    savefig(transition_figure, output_path)
    omitted_text = isempty(omitted_L) ? "none" : join(sort!(collect(omitted_L)), ", ")
    println("Saved $output_path; omitted L=$omitted_text")
    return output_path
end

function log10_mp_plus_one_values(values::AbstractVector{<:Real})
    transformed = Float64[]
    n_floored = 0
    for value in values
        argument = Float64(value) + 1.0
        if argument <= 0.0
            argument >= -8 * eps(Float64) ||
                error("MP=$value is too far below -1 to compute log10(MP + 1)")
            argument = MP_PLUS_ONE_LOG_FLOOR
            n_floored += 1
        end
        push!(transformed, log10(argument))
    end
    return transformed, n_floored
end

function save_mu_zero_log_plus_one_plot(
    curves::AbstractDataFrame,
    summary::AbstractDataFrame,
    output_path::AbstractString;
    omit_L_ranks::AbstractVector{<:Integer}=Int[],
)
    available_L = sort(unique(Int.(curves.N)))
    all(rank -> 1 <= rank <= length(available_L), omit_L_ranks) ||
        error("L-rank positions must be between 1 and $(length(available_L))")
    omitted_L = Set(available_L[Int(rank)] for rank in omit_L_ranks)
    rows = sort(
        filter(
            row -> isapprox(Float64(row.mu), 0.0; atol=1e-10) &&
                   isfinite(row.mp) &&
                   !(Int(row.N) in omitted_L),
            curves,
        ),
        :N,
    )
    isempty(rows) && error("No finite MP rows found for mu=0.0 after omitting the selected L values")

    transformed, n_floored = log10_mp_plus_one_values(Float64.(rows.mp))

    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    p = plot(
        rows.N,
        transformed;
        xlabel="System length L",
        ylabel="log10(MP + 1)",
        title="MP vs L at mu=0",
        xscale=:log10,
        xlims=extrema(Float64.(rows.N)),
        color=sign_color(get(phase_by_mu, 0.0, missing)),
        linewidth=1.7,
        marker=:circle,
        markersize=3,
        label="mu=0",
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=false,
        size=(900, 600),
    )
    mkpath(dirname(output_path))
    savefig(p, output_path)
    omitted_text = isempty(omitted_L) ? "none" : join(sort!(collect(omitted_L)), ", ")
    floor_text = n_floored == 0 ? "" :
                 "; floored $n_floored MP+1 values at $MP_PLUS_ONE_LOG_FLOOR"
    println("Saved $output_path; omitted L=$omitted_text$floor_text")
    return output_path
end

function save_mu_zero_and_mu_point_two_log_plus_one_plot(
    curves::AbstractDataFrame,
    summary::AbstractDataFrame,
    output_path::AbstractString;
    omit_mu_zero_L_ranks::AbstractVector{<:Integer},
)
    available_L = sort(unique(Int.(curves.N)))
    all(rank -> 1 <= rank <= length(available_L), omit_mu_zero_L_ranks) ||
        error("L-rank positions must be between 1 and $(length(available_L))")
    omitted_mu_zero_L = Set(available_L[Int(rank)] for rank in omit_mu_zero_L_ranks)
    rows_at_mu(mu, omitted_L) = sort(
        filter(
            row -> isapprox(Float64(row.mu), mu; atol=1e-10) &&
                   isfinite(row.mp) &&
                   !(Int(row.N) in omitted_L),
            curves,
        ),
        :N,
    )
    mu_zero_rows = rows_at_mu(0.0, omitted_mu_zero_L)
    mu_point_two_rows = rows_at_mu(0.2, Set{Int}())
    isempty(mu_zero_rows) && error("No finite MP rows found for mu=0.0")
    isempty(mu_point_two_rows) && error("No finite MP rows found for mu=0.2")
    mu_zero_values, zero_floored = log10_mp_plus_one_values(Float64.(mu_zero_rows.mp))
    mu_point_two_values, point_two_floored =
        log10_mp_plus_one_values(Float64.(mu_point_two_rows.mp))

    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    figure = plot(
        xlabel="System length L",
        ylabel="log10(MP + 1)",
        title="MP vs L at mu=0 and 0.2",
        xscale=:log10,
        xlims=extrema(Float64.(curves.N)),
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:best,
        size=(1000, 650),
    )
    plot!(
        figure,
        mu_zero_rows.N,
        mu_zero_values;
        color=sign_color(get(phase_by_mu, 0.0, missing)),
        linewidth=1.7,
        marker=:circle,
        markersize=4,
        label="mu=0.0",
    )
    plot!(
        figure,
        mu_point_two_rows.N,
        mu_point_two_values;
        color=sign_color(get(phase_by_mu, 0.2, missing)),
        linewidth=1.7,
        marker=:square,
        markersize=4,
        label="mu=0.2",
    )

    mkpath(dirname(output_path))
    savefig(figure, output_path)
    omitted_text = isempty(omitted_mu_zero_L) ? "none" :
                   join(sort!(collect(omitted_mu_zero_L)), ", ")
    n_floored = zero_floored + point_two_floored
    floor_text = n_floored == 0 ? "" :
                 "; floored $n_floored MP+1 values at $MP_PLUS_ONE_LOG_FLOOR"
    println("Saved $output_path; omitted mu=0 L=$omitted_text; omitted mu=0.2 L=none$floor_text")
    return output_path
end

function plot_selected_mu_and_transition_examples(
    curves::AbstractDataFrame,
    summary::AbstractDataFrame,
    output_dir::AbstractString,
)
    mkpath(output_dir)
    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    available_mu = sort(unique(Float64.(curves.mu)))
    rows_at_mu(mu) = sort(
        filter(row -> isapprox(Float64(row.mu), mu; atol=1e-10) && isfinite(row.mp), curves),
        :N,
    )
    saved_paths = String[]

    mu_zero_path = joinpath(output_dir, "mu_0p0_log10_mp_plus_1.svg")
    save_mu_zero_log_plus_one_plot(curves, summary, mu_zero_path)
    push!(saved_paths, mu_zero_path)

    for (mu, transform, ylabel, filename) in (
        (1.0, abs, "log10|MP|", "mu_1p0_log10_abs_mp.svg"),
        (2.65, abs, "log10|MP|", "mu_2p65_log10_abs_mp.svg"),
    )
        mu in available_mu || error("Requested mu=$mu is not present in the curve data")
        rows = rows_at_mu(mu)
        transformed = [
            begin
                argument = transform(Float64(value))
                argument > 0.0 ? log10(argument) : NaN
            end for value in rows.mp
        ]
        phase = get(phase_by_mu, mu, missing)
        p = plot(
            rows.N,
            transformed;
            xlabel="System length L",
            ylabel=ylabel,
            title=@sprintf("MP vs L at mu=%.4g", mu),
            xscale=:log10,
            xlims=extrema(Float64.(rows.N)),
            color=sign_color(phase),
            linewidth=1.7,
            marker=:circle,
            markersize=3,
            label="mu=$(@sprintf("%.4g", mu))",
            framestyle=:box,
            grid=true,
            gridalpha=0.25,
            legend=false,
            size=(900, 600),
        )
        path = joinpath(output_dir, filename)
        savefig(p, path)
        push!(saved_paths, path)
    end

    normal_mus = (0.2, 2.37)
    normal_rows = map(rows_at_mu, normal_mus)
    normal_plot = plot(
        xlabel="System length L",
        ylabel="Majorana polarization MP",
        title="MP vs L at selected mu values",
        xscale=:log10,
        xlims=extrema(Float64.(curves.N)),
        ylims=(-1.0, 0.0),
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:best,
        size=(900, 600),
    )
    for (mu, rows) in zip(normal_mus, normal_rows)
        mu in available_mu || error("Requested mu=$mu is not present in the curve data")
        plot!(
            normal_plot,
            rows.N,
            rows.mp;
            color=sign_color(get(phase_by_mu, mu, missing)),
            linewidth=1.7,
            marker=:circle,
            markersize=3,
            label=@sprintf("mu=%.4g", mu),
        )
    end
    normal_path = joinpath(output_dir, "mu_0p2_and_2p37_linear_mp.svg")
    savefig(normal_plot, normal_path)
    push!(saved_paths, normal_path)

    for (lower_mu, upper_mu) in ((1.84, 1.90), (0.67, 0.70))
        path = joinpath(
            output_dir,
            "mu_$(safe_label(lower_mu))_to_$(safe_label(upper_mu))_transition_region.svg",
        )
        save_transition_mu_region_plot(curves, summary, lower_mu, upper_mu, path)
        push!(saved_paths, path)
    end

    println("Saved $(length(saved_paths)) selected-mu and transition plots to $output_dir")
    return saved_paths
end

function plot_log_abs_mp_mu_comparison(
    curves::AbstractDataFrame,
    output_dir::AbstractString;
    reference_mu::Float64=1.0,
    comparison_mu::Float64=2.65,
    additional_mu::Float64=3.0,
    omit_lowest::Int=4,
)
    omit_lowest >= 0 || error("omit_lowest must be nonnegative")
    length(Set((reference_mu, comparison_mu, additional_mu))) == 3 ||
        error("The three mu values must be distinct")
    mkpath(output_dir)
    rows_at_mu(mu) = sort(
        filter(row -> isapprox(Float64(row.mu), mu; atol=1e-10) && isfinite(row.mp), curves),
        :N,
    )
    reference_rows = rows_at_mu(reference_mu)
    comparison_rows = rows_at_mu(comparison_mu)
    additional_rows = rows_at_mu(additional_mu)
    isempty(reference_rows) && error("No finite MP rows found for mu=$reference_mu")
    isempty(comparison_rows) && error("No finite MP rows found for mu=$comparison_mu")
    isempty(additional_rows) && error("No finite MP rows found for mu=$additional_mu")

    reference_log_mp = [
        iszero(row.mp) ? -Inf : log10(abs(Float64(row.mp)))
        for row in eachrow(reference_rows)
    ]
    ordered_indices = sortperm(eachindex(reference_log_mp); by=index -> reference_log_mp[index])
    n_omitted = min(omit_lowest, length(ordered_indices))
    omitted_L = Set(Int(reference_rows.N[index]) for index in ordered_indices[1:n_omitted])
    filtered_reference = filter(row -> !(Int(row.N) in omitted_L), reference_rows)
    filtered_comparison = filter(row -> !(Int(row.N) in omitted_L), comparison_rows)
    filtered_additional = filter(row -> !(Int(row.N) in omitted_L), additional_rows)
    omitted_text = isempty(omitted_L) ? "none" : join(sort!(collect(omitted_L)), ", ")

    figure = plot(
        xlabel="System length L",
        ylabel="log10|MP|",
        title=@sprintf(
            "log10|MP| vs L at mu=%.4g, %.4g, and %.4g (omit %d lowest from first curve)",
            reference_mu,
            comparison_mu,
            additional_mu,
            n_omitted,
        ) * "; omitted L=$omitted_text",
        xscale=:log10,
        xlims=extrema(Float64.(curves.N)),
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:best,
        size=(1000, 650),
    )
    for (mu, rows, color, marker) in (
        (reference_mu, filtered_reference, :green, :circle),
        (comparison_mu, filtered_comparison, :green, :square),
        (additional_mu, filtered_additional, :green, :diamond),
    )
        transformed = [
            iszero(row.mp) ? NaN : log10(abs(Float64(row.mp)))
            for row in eachrow(rows)
        ]
        plot!(
            figure,
            rows.N,
            transformed;
            color=color,
            linewidth=1.7,
            marker=marker,
            markersize=4,
            label=@sprintf("mu=%.4g", mu),
        )
    end
    path = joinpath(
        output_dir,
        "mu_$(safe_label(reference_mu))_and_$(safe_label(comparison_mu))_log10_abs_mp_omit_lowest$(n_omitted)_shared_L.svg",
    )
    savefig(figure, path)
    println("Saved $path; omitted L=$omitted_text")
    return path, sort!(collect(omitted_L))
end

function plot_slope_summary(summary::AbstractDataFrame, path::AbstractString;
                            title::AbstractString="MP size trend across the full L range")
    p = plot(
        xlabel="Chemical potential mu",
        ylabel="Theil-Sen slope dMP/dL",
        title=title,
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        yscale=:symlog,
        legend=false,
        size=(1100, 620),
        dpi=180,
    )
    hline!(p, [0.0]; color=:black, linestyle=:dash, linewidth=1.0, label="")
    for phase in (1, 0)
        rows = filter(:phase => ==(phase), summary)
        isempty(rows) && continue
        plot!(
            p,
            rows.mu,
            rows.robust_slope_dMP_dL;
            seriestype=:scatter,
            markersize=4,
            color=sign_color(phase),
            label=phase == 0 ? "Positive slope" : "Negative slope",
        )
    end
    unclassified = filter(row -> ismissing(row.phase), summary)
    if !isempty(unclassified)
        scatter!(p, unclassified.mu, unclassified.robust_slope_dMP_dL;
                 markersize=4, color=UNCLASSIFIED_COLOR, label="Unclassified")
    end
    savefig(p, path)
    println("Saved $path")
end

function plot_mp_vs_mu_by_L(curves::AbstractDataFrame, output_dir::AbstractString)
    mkpath(output_dir)
    L_values = sort(unique(Int.(curves.N)))
    colors = cgrad(:viridis, length(L_values); categorical=true)
    for (index, L_value) in enumerate(L_values)
        rows = sort(filter(:N => ==(L_value), curves), :mu)
        finite_rows = filter(row -> isfinite(row.mp), rows)
        isempty(finite_rows) && continue
        p = plot(
            finite_rows.mu,
            finite_rows.mp;
            xlabel="Chemical potential mu",
            ylabel="Majorana polarization MP",
            title="MP vs mu at L=$L_value",
            xlims=(minimum(curves.mu), maximum(curves.mu)),
            ylims=:auto,
            color=colors[index],
            linewidth=1.6,
            marker=:circle,
            markersize=3,
            label="L=$L_value ($(nrow(finite_rows))/$(nrow(rows)) finite)",
            framestyle=:box,
            grid=true,
            gridalpha=0.25,
            legend=:best,
            size=(850, 560),
            dpi=160,
        )
        path = joinpath(output_dir, "mp_vs_mu_L_$(L_value).svg")
        savefig(p, path)
        println("Saved $path")
    end
end

function plot_sign_overviews(curves::AbstractDataFrame, summary::AbstractDataFrame,
                             output_dir::AbstractString;
                             nrange::Union{Nothing,Tuple{Int,Int}}=nothing,
                             combined_only::Bool=false,
                             log_x::Bool=false,
                             log_red_scale::Bool=false,
                             log_green_scale::Bool=false,
                             natural_color_ranges::Bool=false,
                             heatmap_only::Bool=false)
    mkpath(output_dir)
    L_values = sort(unique(Float64.(curves.N)))
    mu_values = sort(unique(Float64.(curves.mu)))
    phase_by_mu = Dict(Float64(row.mu) => row.phase for row in eachrow(summary))
    range_label = isnothing(nrange) ? "" : " (N=$(nrange[1])-$(nrange[2]))"
    x_scale_label = log_x ? " (log10 L)" : ""

    line_panels = map((1, 0)) do phase
        title = (phase == 1 ? "Negative MP-vs-L trend" : "Positive MP-vs-L trend") * range_label
        panel = plot(
            xlabel="System length L",
            ylabel="Majorana polarization MP",
            title=title,
            xscale=:log10,
            xlims=extrema(L_values),
            ylims=MP_Y_LIMITS,
            framestyle=:box,
            grid=true,
            gridalpha=0.25,
            legend=false,
            size=(850, 600),
        )
        for mu in mu_values
            mu_phase = get(phase_by_mu, mu, missing)
            (ismissing(mu_phase) || mu_phase != phase) && continue
            rows = sort(filter(row -> Float64(row.mu) == mu && isfinite(row.mp), curves), :N)
            isempty(rows) && continue
            plot!(panel, rows.N, rows.mp; color=sign_color(phase), linewidth=1.0, linealpha=0.5, label="")
        end
        panel
    end
    line_figure = plot(line_panels...; layout=(1, 2), size=(1700, 620), dpi=180)
    line_path = joinpath(output_dir, "mp_vs_L_by_trend_sign.svg")
    if !combined_only
        savefig(line_figure, line_path)
        println("Saved $line_path")
    end

    combined_line = plot(
        xlabel=log_x ? "System length L (log10 axis)" : "System length L",
        ylabel="Majorana polarization MP",
        title="MP vs L by trend sign" * range_label * x_scale_label,
        xscale=log_x ? :log10 : :identity,
        xlims=extrema(L_values),
        ylims=MP_Y_LIMITS,
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:topright,
        size=(1100, 650),
        dpi=180,
    )
    for phase in (1, 0)
        first_curve = true
        for mu in mu_values
            mu_phase = get(phase_by_mu, mu, missing)
            (ismissing(mu_phase) || mu_phase != phase) && continue
            rows = sort(filter(row -> Float64(row.mu) == mu && isfinite(row.mp), curves), :N)
            isempty(rows) && continue
            label = first_curve ? (phase == 1 ? "Negative trend" : "Positive trend") : ""
            plot!(
                combined_line,
                rows.N,
                rows.mp;
                color=sign_color(phase),
                linewidth=1.0,
                linealpha=0.5,
                label=label,
            )
            first_curve = false
        end
    end
    line_tag = log_x ? "_xlog10" : ""
    combined_line_path = joinpath(output_dir, "mp_vs_L_by_trend_sign$(line_tag)_combined.svg")
    if !heatmap_only
        savefig(combined_line, combined_line_path)
        println("Saved $combined_line_path")
    end

    heatmap_values = Dict(
        (Float64(row.mu), Float64(row.N)) => Float64(row.mp)
        for row in eachrow(curves) if isfinite(row.mp)
    )
    sign_grids = map((1, 0)) do phase
        grid = fill(NaN, length(mu_values), length(L_values))
        for (mu_index, mu) in enumerate(mu_values)
            mu_phase = get(phase_by_mu, mu, missing)
            (ismissing(mu_phase) || mu_phase != phase) && continue
            for (L_index, L_value) in enumerate(L_values)
                grid[mu_index, L_index] = get(heatmap_values, (mu, L_value), NaN)
            end
        end
        grid
    end

    surface_panels = map(((1, NEGATIVE_COLOR), (0, POSITIVE_COLOR))) do (phase, color)
        title = (phase == 1 ? "Negative MP-vs-L trend" : "Positive MP-vs-L trend") * range_label
        panel = plot(
            xlabel="System length L",
            ylabel="Chemical potential mu",
            zlabel="Majorana polarization MP",
            title=title,
            zlims=MP_Y_LIMITS,
            framestyle=:box,
            legend=false,
            colorbar=false,
            background_color=:white,
            size=(850, 650),
        )
        surface!(
            panel,
            L_values,
            mu_values,
            sign_grids[phase == 1 ? 1 : 2];
            color=color,
            linecolor=color,
            linewidth=0.35,
            fillalpha=0.75,
            label="",
        )
        panel
    end
    surface_figure = plot(surface_panels...; layout=(1, 2), size=(1700, 700), dpi=180)
    surface_path = joinpath(output_dir, "mp_L_mu_trend_sign_surfaces.svg")
    if !combined_only
        savefig(surface_figure, surface_path)
        println("Saved $surface_path")
    end

    tick_indices = unique(round.(Int, range(1, length(L_values); length=min(8, length(L_values)))))
    heatmap_x_values = log_x ? log10.(L_values) : L_values
    heatmap_tick_positions = heatmap_x_values[tick_indices]
    heatmap_panels = map(((1, "Negative MP-vs-L trend"), (0, "Positive MP-vs-L trend"))) do (phase, title)
        phase_grid = sign_grids[phase == 1 ? 1 : 2]
        panel = heatmap(
            1:length(L_values),
            mu_values,
            phase_grid;
            xlabel="System length L",
            ylabel="Chemical potential mu",
            title=title * range_label,
            xticks=(tick_indices, string.(Int.(L_values[tick_indices]))),
            clims=MP_Y_LIMITS,
            color=:viridis,
            colorbar_title="MP",
            nan_color=:white,
            background_color_inside=:white,
            framestyle=:box,
            grid=false,
            size=(850, 600),
        )
        panel
    end
    heatmap_figure = plot(heatmap_panels...; layout=(1, 2), size=(1700, 620), dpi=180)
    heatmap_path = joinpath(output_dir, "mp_L_mu_trend_sign_heatmaps.svg")
    if !combined_only
        savefig(heatmap_figure, heatmap_path)
        println("Saved $heatmap_path")
    end

    negative_colors = collect(cgrad(:Reds, 128))
    positive_colors = collect(cgrad(:Greens, 128))
    combined_colors = cgrad(vcat(negative_colors, positive_colors))
    combined_grid = fill(NaN, size(sign_grids[1]))
    negative_mps = clamp.(filter(isfinite, vec(sign_grids[1])), -1.0, 0.0)
    positive_mps = clamp.(filter(isfinite, vec(sign_grids[2])), -1.0, 0.0)
    negative_offsets = filter(value -> value > 0.0, negative_mps .+ 1.0)
    positive_magnitudes = filter(value -> value > 0.0, abs.(positive_mps))
    negative_floor = isempty(negative_offsets) ? eps(Float64) : minimum(negative_offsets)
    positive_floor = isempty(positive_magnitudes) ? eps(Float64) : minimum(positive_magnitudes)
    negative_transformed = log_red_scale ?
                           log10.(max.(negative_mps .+ 1.0, negative_floor)) : negative_mps
    positive_transformed = log_green_scale ?
                           log10.(max.(abs.(positive_mps), positive_floor)) : positive_mps
    negative_fixed_limits = log_red_scale ?
                            (min(log10(negative_floor), -eps(Float64)), 0.0) : (-1.0, 0.0)
    positive_fixed_limits = log_green_scale ?
                            (min(log10(positive_floor), -eps(Float64)), 0.0) : (-1.0, 0.0)
    negative_scale_min, negative_scale_max = color_scale_limits(
        negative_transformed,
        negative_fixed_limits,
        natural_color_ranges,
    )
    positive_scale_min, positive_scale_max = color_scale_limits(
        positive_transformed,
        positive_fixed_limits,
        natural_color_ranges,
    )
    for index in eachindex(combined_grid)
        negative_mp = clamp(sign_grids[1][index], -1.0, 0.0)
        positive_mp = clamp(sign_grids[2][index], -1.0, 0.0)
        if isfinite(negative_mp)
            transformed_mp = log_red_scale ?
                             log10(max(negative_mp + 1.0, negative_floor)) : negative_mp
            normalized_mp = clamp(
                (transformed_mp - negative_scale_min) /
                (negative_scale_max - negative_scale_min),
                0.0,
                1.0,
            )
            combined_grid[index] = 0.49 * normalized_mp
        elseif isfinite(positive_mp)
            transformed_mp = log_green_scale ?
                             log10(max(abs(positive_mp), positive_floor)) : positive_mp
            normalized_mp = clamp(
                (transformed_mp - positive_scale_min) /
                (positive_scale_max - positive_scale_min),
                0.0,
                1.0,
            )
            combined_grid[index] = 0.51 + 0.49 * normalized_mp
        end
    end
    heatmap_scale_labels = String[]
    log_x && push!(heatmap_scale_labels, "x=log10(L)")
    log_red_scale && push!(heatmap_scale_labels, "red=log10(MP+1)")
    log_green_scale && push!(heatmap_scale_labels, "green=log10|MP|")
    natural_color_ranges && push!(heatmap_scale_labels, "natural color ranges")
    heatmap_scale_label = isempty(heatmap_scale_labels) ? "" :
                          "; " * join(heatmap_scale_labels, ", ")
    combined_heatmap = heatmap(
        heatmap_x_values,
        mu_values,
        combined_grid;
        xlabel=log_x ? "System length L (log10 axis)" : "System length L",
        ylabel="Chemical potential mu",
        title="MP heatmap by trend sign" * range_label * heatmap_scale_label,
        xticks=(heatmap_tick_positions, string.(Int.(L_values[tick_indices]))),
        clims=(0.0, 1.0),
        color=combined_colors,
        colorbar=false,
        nan_color=:white,
        background_color_inside=:white,
        framestyle=:box,
        grid=false,
        size=(1100, 650),
        dpi=180,
    )
    negative_axis = collect(range(negative_scale_min, negative_scale_max; length=256))
    positive_axis = collect(range(positive_scale_min, positive_scale_max; length=256))
    negative_colorbar_values = repeat(reshape(negative_axis, :, 1), 1, 8)
    positive_colorbar_values = repeat(reshape(positive_axis, :, 1), 1, 8)
    negative_ticks = colorbar_scale_ticks(
        negative_scale_min,
        negative_scale_max,
        log_red_scale,
    )
    positive_ticks = colorbar_scale_ticks(
        positive_scale_min,
        positive_scale_max,
        log_green_scale,
    )
    negative_colorbar = heatmap(
        1:8,
        negative_axis,
        negative_colorbar_values;
        title="Negative trend",
        ylabel=log_red_scale ? "log10(MP+1)" : "MP",
        ylims=(negative_scale_min, negative_scale_max),
        yticks=negative_ticks,
        xaxis=false,
        clims=(negative_scale_min, negative_scale_max),
        color=:Reds,
        colorbar=false,
        framestyle=:box,
        grid=false,
        background_color_inside=:white,
        titlefontsize=9,
        tickfontsize=8,
        size=(180, 650),
    )
    positive_colorbar = heatmap(
        1:8,
        positive_axis,
        positive_colorbar_values;
        title="Positive trend",
        ylabel=log_green_scale ? "log10|MP|" : "MP",
        ylims=(positive_scale_min, positive_scale_max),
        yticks=positive_ticks,
        xaxis=false,
        clims=(positive_scale_min, positive_scale_max),
        color=:Greens,
        colorbar=false,
        framestyle=:box,
        grid=false,
        background_color_inside=:white,
        titlefontsize=9,
        tickfontsize=8,
        size=(180, 650),
    )
    combined_layout = @layout [a{0.78w} b{0.11w} c{0.11w}]
    combined_heatmap_figure = plot(
        combined_heatmap,
        negative_colorbar,
        positive_colorbar;
        layout=combined_layout,
        size=(1650, 700),
        dpi=180,
    )
    heatmap_tags = String[]
    log_x && push!(heatmap_tags, "xlog10")
    log_red_scale && push!(heatmap_tags, "redlog10")
    log_green_scale && push!(heatmap_tags, "greenlog10")
    if natural_color_ranges
        empty!(heatmap_tags)
        push!(heatmap_tags, log_x ? "xlog10" : "xlinear")
        push!(heatmap_tags, log_red_scale ? "redlog10" : "redlinear")
        push!(heatmap_tags, log_green_scale ? "greenlog10" : "greenlinear")
        push!(heatmap_tags, "naturalranges")
    end
    heatmap_tag = isempty(heatmap_tags) ? "" : "_" * join(heatmap_tags, "_")
    combined_heatmap_path = joinpath(
        output_dir,
        "mp_L_mu_trend_sign_heatmaps$(heatmap_tag)_combined.svg",
    )
    savefig(combined_heatmap_figure, combined_heatmap_path)
    println("Saved $combined_heatmap_path")
end

function plot_mp_L_mu_all_signs_heatmap(curves::AbstractDataFrame, output_path::AbstractString)
    L_values = sort(unique(Float64.(curves.N)))
    mu_values = sort(unique(Float64.(curves.mu)))
    mp_values = Dict(
        (Float64(row.mu), Float64(row.N)) => Float64(row.mp)
        for row in eachrow(curves) if isfinite(row.mp)
    )
    grid = fill(NaN, length(mu_values), length(L_values))
    for (mu_index, mu) in enumerate(mu_values), (L_index, L_value) in enumerate(L_values)
        grid[mu_index, L_index] = get(mp_values, (mu, L_value), NaN)
    end
    tick_indices = unique(round.(Int, range(1, length(L_values); length=min(8, length(L_values)))))
    mu_lower = first(mu_values) - (mu_values[2] - mu_values[1]) / 2
    mu_upper = last(mu_values) + (mu_values[end] - mu_values[end - 1]) / 2
    figure = heatmap(
        1:length(L_values),
        mu_values,
        grid;
        xlabel="System length L",
        ylabel="Chemical potential mu",
        title="MP heatmap, all trend signs",
        xticks=(tick_indices, string.(Int.(L_values[tick_indices]))),
        xlims=(0.5, length(L_values) + 0.5),
        ylims=(mu_lower, mu_upper),
        clims=MP_Y_LIMITS,
        color=:viridis,
        colorbar_title="MP",
        nan_color=:white,
        background_color_inside=:white,
        framestyle=:box,
        grid=false,
        size=(1200, 700),
        dpi=180,
    )
    hspan!(figure, [1.84, 1.90]; color=:orange, fillalpha=0.18, label="")
    hline!(figure, [0.0, 0.2]; color=:red, linestyle=:dash, linewidth=1.5, label="")
    hline!(figure, [1.0, 2.65, 3.0]; color=:green, linestyle=:dash, linewidth=1.5, label="")
    mkpath(dirname(output_path))
    savefig(figure, output_path)
    println("Saved $output_path")
end

function main()
    length(ARGS) <= 1 || error("Usage: julia analyze_Ns_largetest_mp_size_trends.jl [output_directory]")
    output_dir = isempty(ARGS) ? OUTPUT_DIR : abspath(only(ARGS))
    mu_plot_dir = joinpath(output_dir, "mp_vs_L_by_mu")
    L_plot_dir = joinpath(output_dir, "mp_vs_mu_by_L")

    println("Loading JLD2 chunks from $INPUT_DIR")
    raw = load_results(INPUT_DIR)
    unique_hoppings = unique(raw.t_n)
    length(unique_hoppings) == 1 || error("Expected one hopping tuple, found $unique_hoppings")
    unique_deltas = unique(Float64.(raw.Delta))
    length(unique_deltas) == 1 || error("Expected one Delta value, found $unique_deltas")
    curves = mean_size_curves(raw)
    results, summary = analyze_trends(curves)

    mkpath(mu_plot_dir)
    mkpath(L_plot_dir)
    CSV.write(joinpath(output_dir, "mp_size_trend_diagnostics.csv"), summary)
    CSV.write(joinpath(output_dir, "mp_averaged_by_mu_and_L.csv"), curves)
    println("Loaded $(nrow(raw)) rows: $(length(unique(curves.N))) L values, $(length(unique(curves.mu))) mu values")
    println("Finite MP measurements: $(count(isfinite, raw.mp)) / $(nrow(raw))")
    plot_sign_overviews(curves, summary, output_dir)
    plot_mp_L_mu_all_signs_heatmap(
        curves,
        joinpath(output_dir, "mp_L_mu_heatmap_all_signs_combined.svg"),
    )
    println("Saving per-mu MP-vs-L plots to $mu_plot_dir")
    for result in results
        path = joinpath(mu_plot_dir, "mp_vs_L_mu_$(safe_label(result.mu)).svg")
        savefig(plot_mp_vs_L(result), path)
    end

    plot_slope_summary(summary, joinpath(output_dir, "theil_sen_slope_vs_mu.svg"))
    println("Saving per-L MP-vs-mu inspection plots to $L_plot_dir")
    plot_mp_vs_mu_by_L(curves, L_plot_dir)

    fibonacci_output_dir = joinpath(output_dir, "fibonacci_only")
    fibonacci_mu_plot_dir = joinpath(fibonacci_output_dir, "mp_vs_L_by_mu")
    fibonacci_L_plot_dir = joinpath(fibonacci_output_dir, "mp_vs_mu_by_L")
    fibonacci_curves, fibonacci_analysis = analyze_fibonacci_trends(curves)
    found_fibonacci_sizes = sort(unique(Int.(fibonacci_curves.N)))
    missing_fibonacci_sizes = setdiff(FIBONACCI_SIZES, found_fibonacci_sizes)
    if isnothing(fibonacci_analysis)
        println("Skipping Fibonacci-only analysis: no Fibonacci L values found in the dataset")
    else
        fibonacci_results, fibonacci_summary = fibonacci_analysis
        mkpath(fibonacci_mu_plot_dir)
        mkpath(fibonacci_L_plot_dir)
        println("Analyzing available Fibonacci L values $found_fibonacci_sizes across $(length(fibonacci_results)) mu values")
        isempty(missing_fibonacci_sizes) || println("Fibonacci L values absent from dataset: $missing_fibonacci_sizes")
        CSV.write(joinpath(fibonacci_output_dir, "mp_size_trend_diagnostics.csv"), fibonacci_summary)
        CSV.write(joinpath(fibonacci_output_dir, "mp_averaged_by_mu_and_L.csv"), fibonacci_curves)
        plot_sign_overviews(fibonacci_curves, fibonacci_summary, fibonacci_output_dir)
        plot_mp_L_mu_all_signs_heatmap(
            fibonacci_curves,
            joinpath(fibonacci_output_dir, "mp_L_mu_heatmap_all_signs_combined.svg"),
        )
        for result in fibonacci_results
            path = joinpath(fibonacci_mu_plot_dir, "mp_vs_L_mu_$(safe_label(result.mu)).svg")
            savefig(plot_mp_vs_L(result), path)
        end
        plot_slope_summary(
            fibonacci_summary,
            joinpath(fibonacci_output_dir, "theil_sen_slope_vs_mu.svg");
            title="MP size trend using available Fibonacci L values",
        )
        plot_mp_vs_mu_by_L(fibonacci_curves, fibonacci_L_plot_dir)
    end
    println("Analysis complete: $output_dir")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end