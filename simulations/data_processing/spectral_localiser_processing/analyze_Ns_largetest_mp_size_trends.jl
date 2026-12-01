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