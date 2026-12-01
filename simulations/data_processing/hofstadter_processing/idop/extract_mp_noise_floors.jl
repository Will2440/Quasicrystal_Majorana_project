using BSON
using CSV
using DataFrames
using JLD2
using Statistics

const FLOOR_QUANTILE = 0.05
const MP_LOG_SIGMA_DEFAULT = 1e-19
const DELTA_SWEEP_MP_LOG_SIGMA = 1e-16
const CHAIN_REFERENCE_N = 1000
const CHAIN_MAX_PLOT_N = 800
const CHAIN_MP_ZERO_TOL = 1e-3
const GRADIENT_EPSILON = 0.065
const FIXED_DELTA = 0.05
const FIXED_RHO = 1.5

const SIMULATIONS_DIR = normpath(joinpath(@__DIR__, "..", "..", ".."))
const CHAIN_DATASET = "hof_style_slopes_N1000_target_0.61803_tol_0.001_phason_0.0-1-0.0_nbins1000_npb1_N(100-1000-10)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)"
const RHO_DATASET = "slopes_N1000_literal_0.61803_phason_0.61803-1-0.61803_mapto[2,1]_N(500-500-1)_t1(1p0-1p0-1)_t2(1p0-2p0-10)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(218p75-281p25-5)_kappa(0p0001-0p0001-1)"
const DELTA_DATASET = "hp_slopes_N1000_literal_0.61803_phason_0.61803-1-0.61803_mapto[2,1]_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-301)_Delta(first6_through_0p087876393444_plus_full_0p13572088083_to_0p5)_x0(218p75-281p25-5)_kappa(0p0001-0p0001-1)_merged"

const CHAIN_DATA_DIR = joinpath(SIMULATIONS_DIR, "raw_data", "Ns100-1000_for_mp_tol_plots", CHAIN_DATASET)
const MP_RERUN_ROOT = joinpath(SIMULATIONS_DIR, "raw_data", "MP-QC-SC_rerun")
const RHO_DATA_DIR = joinpath(MP_RERUN_ROOT, RHO_DATASET)
const DELTA_DATA_DIR = joinpath(MP_RERUN_ROOT, DELTA_DATASET)
const DEFAULT_OUTPUT = joinpath(SIMULATIONS_DIR, "results", "mp_noise_floor_summary.csv")

function load_results(folder::AbstractString)
    isdir(folder) || error("Data directory not found: $folder")
    files = sort(filter(name -> endswith(name, ".bson") || endswith(name, ".jld2"), readdir(folder)))
    isempty(files) && error("No BSON or JLD2 files found in $folder")

    frames = DataFrame[]
    for filename in files
        path = joinpath(folder, filename)
        data = endswith(filename, ".bson") ? BSON.load(path) : JLD2.load(path)
        key = endswith(filename, ".bson") ? :results_df : "results_df"
        haskey(data, key) || error("Missing results_df in $filename")
        push!(frames, DataFrame(data[key]))
    end

    return vcat(frames...; cols=:union)
end

function require_columns(df::AbstractDataFrame, required)
    missing_columns = filter(column -> !(column in names(df)), required)
    isempty(missing_columns) || error("Missing required columns: $(join(missing_columns, ", "))")
end

function unique_parameter(values, name::AbstractString; atol::Float64=1e-10)
    numeric_values = Float64.(values)
    isempty(numeric_values) && error("No values found for $name")
    reference = first(numeric_values)
    all(value -> isapprox(value, reference; atol=atol, rtol=0.0), numeric_values) ||
        error("Expected one $name value, found $(unique(numeric_values))")
    return reference
end

function sustained_zero_mu(mu_values, mp_values)
    order = sortperm(mu_values)
    mus = Float64.(mu_values[order])
    mps = Float64.(mp_values[order])
    last_outside = findlast(mp -> !isfinite(mp) || abs(mp) > CHAIN_MP_ZERO_TOL, mps)
    candidate = isnothing(last_outside) ? 1 : last_outside + 1
    candidate <= length(mus) || error("Chain-size reference MP does not settle within tolerance")
    all(mp -> isfinite(mp) && abs(mp) <= CHAIN_MP_ZERO_TOL, @view mps[candidate:end]) ||
        error("Chain-size reference MP is not continuously within tolerance above candidate mu")
    return mus[candidate]
end

function floor_from_samples(log_values, visible_mask, context::AbstractString)
    samples = log_values[visible_mask]
    isempty(samples) && error("No finite floor samples for $context")
    floor_value = quantile(samples, FLOOR_QUANTILE)
    isfinite(floor_value) && floor_value < 0.0 ||
        error("Expected a finite negative floor for $context, got $floor_value")
    return floor_value, length(samples)
end

function summary_row(; dataset_name, sweep, varied_parameter, varied_value, N,
                     rho, Delta, slope, mu_c, mp_log_sigma, floor_value, sample_count)
    return (
        dataset_name=dataset_name,
        sweep=sweep,
        varied_parameter=varied_parameter,
        varied_value=varied_value,
        N=N,
        rho=rho,
        Delta=Delta,
        slope=slope,
        mu_c=mu_c,
        mu_c_method=sweep == "chain_length" ? "sustained_zero_at_N1000" : "analytic_gradient",
        gradient_epsilon=sweep == "chain_length" ? missing : GRADIENT_EPSILON,
        mp_log_sigma=mp_log_sigma,
        floor_quantile=FLOOR_QUANTILE,
        floor_sample_count=sample_count,
        noise_floor_log10=floor_value,
        vertical_normalization_scale=-floor_value,
        noise_floor_mp_equivalent=10.0^floor_value - 1.0 - mp_log_sigma,
    )
end

function extract_chain_length_floors()
    df = load_results(CHAIN_DATA_DIR)
    require_columns(df, ("N", "t_n", "mu", "sequence_id", "mp"))
    isempty(df) && error("No rows found in $CHAIN_DATA_DIR")

    slope = unique_parameter(getindex.(df.sequence_id, 1), "slope")
    t1 = unique_parameter(getindex.(df.t_n, 1), "t1")
    t2 = unique_parameter(getindex.(df.t_n, 2), "t2")
    rho = t2 / t1

    reference_rows = filter(:N => ==(CHAIN_REFERENCE_N), df)
    isempty(reference_rows) && error("Reference size N=$CHAIN_REFERENCE_N not found")
    reference_curve = combine(groupby(reference_rows, :mu), :mp => mean => :mp)
    sort!(reference_curve, :mu)
    mu_c = sustained_zero_mu(reference_curve.mu, reference_curve.mp)
    isfinite(mu_c) && mu_c > 0.0 || error("Invalid chain-size reference mu_c=$mu_c")

    rows = NamedTuple[]
    n_values = sort(filter(n_value -> n_value <= CHAIN_MAX_PLOT_N, unique(Int.(df.N))))
    isempty(n_values) && error("No chain sizes at or below N=$CHAIN_MAX_PLOT_N")
    for n_value in n_values
        n_rows = filter(:N => ==(n_value), df)
        curve = combine(groupby(n_rows, :mu), :mp => mean => :mp)
        sort!(curve, :mu)
        log_values = [
            isfinite(mp) && 1.0 + mp > 0.0 ? log10(1.0 + mp) : NaN for mp in curve.mp
        ]
        mu_normalized = Float64.(curve.mu) ./ mu_c
        visible = (mu_normalized .>= 0.0) .& (mu_normalized .<= 1.0) .& isfinite.(log_values)
        floor_value, sample_count = floor_from_samples(
            log_values, visible, "N=$n_value in chain-length dataset",
        )
        push!(rows, summary_row(
            dataset_name=CHAIN_DATASET,
            sweep="chain_length",
            varied_parameter="N",
            varied_value=Float64(n_value),
            N=n_value,
            rho=rho,
            Delta=0.05,
            slope=slope,
            mu_c=mu_c,
            mp_log_sigma=0.0,
            floor_value=floor_value,
            sample_count=sample_count,
        ))
    end
    return rows
end

analytic_gradient_mu_c(slope::Real, t1::Real, t2::Real) =
    2.0 * ((1.0 - slope) * t1 + (slope + GRADIENT_EPSILON) * t2)

function extract_parameter_sweep_floors(folder::AbstractString, dataset_name::AbstractString,
                                        sweep::AbstractString, mp_log_sigma::Float64)
    df = load_results(folder)
    require_columns(df, ("N", "t_n", "mu", "Delta", "sequence_id", "mp"))
    isempty(df) && error("No rows found in $folder")

    n_values = unique(Int.(df.N))
    length(n_values) == 1 || error("Expected fixed N for $sweep sweep, found $(sort(n_values))")
    n_value = only(n_values)
    df.t1 = getindex.(df.t_n, 1)
    df.t2 = getindex.(df.t_n, 2)
    df.rho = df.t2 ./ df.t1

    fixed_parameter = sweep == "rho" ? :Delta : :rho
    fixed_value = sweep == "rho" ? FIXED_DELTA : FIXED_RHO
    varying_parameter = sweep == "rho" ? :rho : :Delta
    df = filter(
        fixed_parameter => value -> isapprox(value, fixed_value; atol=1e-10, rtol=0.0),
        df,
    )
    isempty(df) && error("No rows found for fixed $fixed_parameter=$fixed_value in $dataset_name")
    slope = unique_parameter(getindex.(df.sequence_id, 1), "slope")

    grouped = combine(
        groupby(df, [:Delta, :rho, :mu]),
        :mp => mean => :mp,
        :t1 => first => :t1,
        :t2 => first => :t2,
    )
    rows = NamedTuple[]
    for curve in groupby(grouped, [:Delta, :rho])
        sort!(curve, :mu)
        t1 = Float64(first(curve.t1))
        t2 = Float64(first(curve.t2))
        mu_c = analytic_gradient_mu_c(slope, t1, t2)
        isfinite(mu_c) && mu_c > 0.0 || error("Invalid gradient-adjusted mu_c=$mu_c")
        mu_normalized = Float64.(curve.mu) ./ mu_c
        log_values = [
            isfinite(mp) && 1.0 + mp + mp_log_sigma > 0.0 ?
                log10(1.0 + mp + mp_log_sigma) : NaN for mp in curve.mp
        ]
        visible = (mu_normalized .>= 0.0) .& (mu_normalized .<= 1.0) .& isfinite.(log_values)
        delta_value = Float64(first(curve.Delta))
        rho_value = Float64(first(curve.rho))
        floor_value, sample_count = floor_from_samples(
            log_values, visible, "rho=$rho_value, Delta=$delta_value in $sweep dataset",
        )
        varied_value = Float64(getproperty(first(curve), varying_parameter))
        push!(rows, summary_row(
            dataset_name=dataset_name,
            sweep=sweep == "rho" ? "rho" : "Delta",
            varied_parameter=String(varying_parameter),
            varied_value=varied_value,
            N=n_value,
            rho=rho_value,
            Delta=delta_value,
            slope=slope,
            mu_c=mu_c,
            mp_log_sigma=mp_log_sigma,
            floor_value=floor_value,
            sample_count=sample_count,
        ))
    end
    return rows
end

function main()
    length(ARGS) <= 1 || error("Usage: julia extract_mp_noise_floors.jl [output.csv]")
    output_path = isempty(ARGS) ? DEFAULT_OUTPUT : abspath(only(ARGS))

    rows = vcat(
        extract_chain_length_floors(),
        extract_parameter_sweep_floors(RHO_DATA_DIR, RHO_DATASET, "rho", MP_LOG_SIGMA_DEFAULT),
        extract_parameter_sweep_floors(DELTA_DATA_DIR, DELTA_DATASET, "delta", DELTA_SWEEP_MP_LOG_SIGMA),
    )
    sort!(rows; by=row -> (row.sweep, row.varied_value))
    mkpath(dirname(output_path))
    CSV.write(output_path, DataFrame(rows))

    println("Wrote $(length(rows)) noise-floor rows to $output_path")
    for sweep in unique(getproperty.(rows, :sweep))
        curve_count = count(row -> row.sweep == sweep, rows)
        println("  $sweep: $curve_count curves")
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end