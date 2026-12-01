using BSON
using CSV
using DataFrames
using Glob
using JLD2
using Plots
using Printf
using Statistics

const PROJECT_ROOT = normpath(joinpath(@__DIR__, "../../.."))
const NEW_DATA_DIR = joinpath(
    PROJECT_ROOT,
    "simulations/raw_data/large_Ns_range/hof_style_slopes_N10000_target_0.61803_tol_0.0001_phason_0.0-1-0.0_nbins1000_npb1_N(5-10000-8)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-601)_Delta(0p05-0p05-1)",
)
const OLD_DATA_DIR = joinpath(
    PROJECT_ROOT,
    "simulations/raw_data/N_range_data/hof_style_slopes_N1000_target_0.61803_tol_0.001_phason_0.0-1-0.0_nbins1000_npb1_N(100-1000-10)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)",
)
const RESULT_DIR = joinpath(
    PROJECT_ROOT,
    "simulations/results/large_Ns_range/hof_style_slopes_N10000_target_0.61803_tol_0.0001_phason_0.0-1-0.0_nbins1000_npb1_N(5-10000-8)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-601)_Delta(0p05-0p05-1)",
)
const OUTPUT_DIR = joinpath(RESULT_DIR, "mp_vs_L_sampled_mu")
const TREND_DIAGNOSTICS_PATH = joinpath(RESULT_DIR, "mp_vs_mu_N100_1000_theilsen_diagnostics.csv")

const TARGET_MUS = collect(0.0:0.1:3.0)
const MAX_L = 1000
const TARGET_T_N = (1.0, 1.5)
const TARGET_DELTA = 0.05

function load_jld2_results(folder::AbstractString)
    isdir(folder) || error("JLD2 input folder not found: $folder")
    paths = sort(glob("*.jld2", folder))
    isempty(paths) && error("No JLD2 files found in $folder")
    frames = DataFrame[]
    for path in paths
        data = JLD2.load(path)
        haskey(data, "results_df") || error("Missing results_df in $path")
        push!(frames, DataFrame(data["results_df"]))
    end
    return vcat(frames...; cols=:union)
end

function load_bson_results(folder::AbstractString)
    isdir(folder) || error("BSON input folder not found: $folder")
    paths = sort(glob("*.bson", folder))
    isempty(paths) && error("No BSON files found in $folder")
    frames = DataFrame[]
    for path in paths
        data = BSON.load(path)
        haskey(data, :results_df) || error("Missing :results_df in $path")
        push!(frames, DataFrame(data[:results_df]))
    end
    return vcat(frames...; cols=:union)
end

function same_hoppings(value, target; atol::Float64=1e-10)
    return value isa AbstractVector && length(value) == length(target) &&
           all(isapprox(Float64(actual), expected; atol=atol, rtol=0.0)
               for (actual, expected) in zip(value, target))
end

function mp_ymin(values)
    minimum_value = minimum(Float64.(values))
    padding = max(0.06 * abs(minimum_value), 1e-6)
    return minimum_value - padding
end

function load_trend_diagnostics(path::AbstractString)
    isfile(path) || error("Theil-Sen diagnostics CSV not found: $path")
    diagnostics = CSV.read(path, DataFrame)
    required = ("mu", "robust_slope_dMP_dN", "direction_agreement", "phase", "min_N", "max_N")
    missing_columns = filter(column -> !(column in names(diagnostics)), required)
    isempty(missing_columns) || error("Missing diagnostics columns: $(join(missing_columns, ", "))")
    all(row -> row.min_N >= 100 && row.max_N <= 1000, eachrow(diagnostics)) ||
        error("Expected trend diagnostics computed only for 100 <= L <= 1000")
    return diagnostics
end

function trend_for_mu(diagnostics::AbstractDataFrame, mu::Real)
    matches = filter(row -> isapprox(row.mu, mu; atol=1e-8, rtol=0.0), diagnostics)
    nrow(matches) == 1 || error("Expected exactly one Theil-Sen diagnostic for mu=$mu, found $(nrow(matches))")
    diagnostic = first(matches)
    slope = Float64(diagnostic.robust_slope_dMP_dN)
    phase = diagnostic.phase
    expected_phase = slope > 0.0 ? 0 : slope < 0.0 ? 1 : missing
    isequal(phase, expected_phase) || error("Inconsistent slope and phase in diagnostics at mu=$mu")
    sign = slope > 0.0 ? "positive" : slope < 0.0 ? "negative" : "zero_or_unclassified"
    color = slope > 0.0 ? :seagreen : slope < 0.0 ? :indianred : :gray50
    return (
        slope=slope,
        phase=phase,
        sign=sign,
        color=color,
        direction_agreement=Float64(diagnostic.direction_agreement),
    )
end

function merged_results()
    new_data = load_jld2_results(NEW_DATA_DIR)
    old_data = load_bson_results(OLD_DATA_DIR)
    new_sizes = unique(new_data.N)
    old_data = filter(row -> !(row.N in new_sizes), old_data)
    return vcat(new_data, old_data; cols=:union)
end

function select_sampled_curves(df::AbstractDataFrame, diagnostics::AbstractDataFrame)
    required = ("N", "t_n", "mu", "Delta", "mp")
    missing_columns = filter(column -> !(column in names(df)), required)
    isempty(missing_columns) || error("Missing required columns: $(join(missing_columns, ", "))")

    selected = filter(df) do row
        row.N <= MAX_L &&
        same_hoppings(row.t_n, TARGET_T_N) &&
        isapprox(row.Delta, TARGET_DELTA; atol=1e-10, rtol=0.0)
    end
    isempty(selected) && error("No data matched L <= $MAX_L, t_n=$TARGET_T_N, Delta=$TARGET_DELTA")

    averaged = combine(groupby(selected, [:mu, :N]), :mp => mean => :mp)
    available_mus = sort(unique(Float64.(averaged.mu)))
    sampled = DataFrame(
        mu_target=Float64[],
        mu=Float64[],
        N=Int[],
        mp=Float64[],
        theil_sen_slope_dMP_dL=Float64[],
        phase=Union{Missing,Int}[],
        trend_sign=String[],
        direction_agreement=Float64[],
    )
    for target_mu in TARGET_MUS
        index = argmin(abs.(available_mus .- target_mu))
        actual_mu = available_mus[index]
        isapprox(actual_mu, target_mu; atol=1e-8, rtol=0.0) ||
            error("No sampled mu sufficiently close to target $target_mu; nearest is $actual_mu")
        curve = filter(:mu => ==(actual_mu), averaged)
        sort!(curve, :N)
        sizes = Int.(curve.N)
        length(sizes) >= 2 || error("Need at least two observed L values at mu=$actual_mu")
        trend = trend_for_mu(diagnostics, actual_mu)
        append!(sampled, DataFrame(
            mu_target=fill(target_mu, nrow(curve)),
            mu=fill(actual_mu, nrow(curve)),
            N=sizes,
            mp=Float64.(curve.mp),
            theil_sen_slope_dMP_dL=fill(trend.slope, nrow(curve)),
            phase=fill(trend.phase, nrow(curve)),
            trend_sign=fill(trend.sign, nrow(curve)),
            direction_agreement=fill(trend.direction_agreement, nrow(curve)),
        ))
    end
    return sampled
end

function single_mu_plot(curve::AbstractDataFrame, target_mu::Real)
    actual_mu = first(curve.mu)
    trend_sign = String(first(curve.trend_sign))
    color = trend_sign == "positive" ? :seagreen :
            trend_sign == "negative" ? :indianred : :gray50
    return plot(
        curve.N,
        curve.mp;
        xlabel="Chain length L (sites)",
        ylabel="Majorana polarization MP",
        title="MP vs L at mu=$(round(actual_mu; digits=3)); dMP/dL $trend_sign for L=100-1000",
        xscale=:log10,
        xlims=(minimum(curve.N), MAX_L),
        ylims=(mp_ymin(curve.mp), 0.0),
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        label="Theil-Sen sign: $trend_sign (100 <= L <= 1000)",
        color=color,
        linewidth=1.8,
        marker=:circle,
        markersize=5,
        size=(850, 560),
        dpi=180,
    )
end

function combined_plot(sampled::AbstractDataFrame)
    mus = sort(unique(sampled.mu))
    p = plot(
        xlabel="Chain length L (sites)",
        ylabel="Majorana polarization MP",
        title="MP vs L at sampled chemical potentials",
        xscale=:log10,
        xlims=(minimum(sampled.N), MAX_L),
        ylims=(mp_ymin(sampled.mp), 0.0),
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=:outerright,
        legendtitle="Theil-Sen sign (L=100-1000)",
        legendfontsize=9,
        size=(1050, 620),
        dpi=180,
    )
    seen_signs = Set{String}()
    for mu_value in mus
        curve = sort(filter(:mu => ==(mu_value), sampled), :N)
        trend_sign = String(first(curve.trend_sign))
        color = trend_sign == "positive" ? :seagreen :
                trend_sign == "negative" ? :indianred : :gray50
        legend_label = trend_sign in seen_signs ? "" : trend_sign
        plot!(
            p,
            curve.N,
            curve.mp;
            color=color,
            linewidth=1.4,
            marker=:circle,
            markersize=2,
            label=legend_label,
        )
        push!(seen_signs, trend_sign)
    end
    return p
end

function main()
    length(ARGS) <= 1 || error("Usage: julia plot_mp_vs_L_sampled_mu.jl [output_directory]")
    output_dir = isempty(ARGS) ? OUTPUT_DIR : abspath(only(ARGS))
    diagnostics = load_trend_diagnostics(TREND_DIAGNOSTICS_PATH)
    sampled = select_sampled_curves(merged_results(), diagnostics)
    mkpath(output_dir)

    csv_path = joinpath(output_dir, "mp_vs_L_sampled_mu.csv")
    CSV.write(csv_path, sampled)
    println("Saved sampled points to $csv_path")
    println("Observed L values: $(join(sort(unique(sampled.N)), ", "))")

    for target_mu in TARGET_MUS
        curve = filter(:mu_target => ==(target_mu), sampled)
        figure = single_mu_plot(curve, target_mu)
        filename = "mp_vs_L_mu_$(replace(@sprintf("%.1f", target_mu), "." => "p")).svg"
        path = joinpath(output_dir, filename)
        savefig(figure, path)
        println("Saved $path")
    end

    combined_path = joinpath(output_dir, "mp_vs_L_sampled_mu_combined.svg")
    savefig(combined_plot(sampled), combined_path)
    println("Saved $combined_path")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end