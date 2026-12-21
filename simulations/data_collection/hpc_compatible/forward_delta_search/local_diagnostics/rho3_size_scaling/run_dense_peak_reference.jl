#!/usr/bin/env julia

module Rho3DensePeakReference

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "..", "uniform_chain_transition_curve",
    "run_transition_curve.jl"))

const DELTA_TOLERANCE = 1e-5
const MU_SPACING = 5e-5

function peak_bracket(curve::DataFrame, N::Integer)
    rows = sort(filter(row -> Int(row.N) == N &&
        isapprox(Float64(row.rho), 3.0; atol=1e-12, rtol=0.0), curve), :Delta)
    isempty(rows) && error("No rho=3 transition curve found for N=$N")
    counts = Int.(rows.transitions)
    peak_count = maximum(counts)
    peak_indices = findall(==(peak_count), counts)
    first_peak = first(peak_indices)
    last_peak = last(peak_indices)
    lower_index = max(first_peak - 1, 1)
    upper_index = min(last_peak + 1, nrow(rows))
    lower = Float64(rows[lower_index, :Delta])
    upper = Float64(rows[upper_index, :Delta])
    lower < upper || error("Cannot bracket the observed peak for N=$N")
    return (
        lower=lower,
        upper=upper,
        peak_count=peak_count,
        peak_delta_min=Float64(rows[first_peak, :Delta]),
        peak_delta_max=Float64(rows[last_peak, :Delta]),
    )
end

function delta_refinement_grid(lower::Real, upper::Real, tolerance::Real)
    isfinite(lower) && lower > 0 ||
        throw(ArgumentError("lower Delta must be finite and positive"))
    isfinite(upper) && upper > lower ||
        throw(ArgumentError("upper Delta must be finite and greater than lower Delta"))
    isfinite(tolerance) && tolerance > 0 ||
        throw(ArgumentError("Delta tolerance must be finite and positive"))
    count = ceil(Int, (upper - lower) / tolerance) + 1
    return collect(range(Float64(lower), Float64(upper); length=count))
end

function size_inputs(campaign_root::AbstractString, N::Integer)
    size_root = joinpath(campaign_root, "N$(N)")
    manifest_path = joinpath(size_root, "size_manifest.csv")
    curve_path = joinpath(size_root, "transition_curve.csv")
    isfile(manifest_path) ||
        error("Missing completed size manifest: $manifest_path")
    isfile(curve_path) ||
        error("Missing transition curve: $curve_path")
    manifest = CSV.read(manifest_path, DataFrame)
    nrow(manifest) == 1 || error("Expected one size manifest row for N=$N")
    only(manifest.status) == "completed" ||
        error("N=$N campaign status is not completed")
    curve = CSV.read(curve_path, DataFrame)
    return size_root, peak_bracket(curve, N), only(eachrow(manifest))
end

function make_dense_config(campaign_root, N, bracket, delta_count)
    output_root = joinpath(campaign_root, "N$(N)", "dense_peak_reference")
    cfg = make_config(output_root, N)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "rho3_N$(N)_dense_reference_peak",
        :run_root_pointer_file => joinpath(output_root, "latest_run_root.txt"),
        :global_stop_file => joinpath(output_root, "STOP_REQUESTED"),
        :N => N,
        :rho => 3.0,
        :t1_fixed => 1.0,
        :t2_fixed => 3.0,
        :Delta => bracket.lower,
        :Delta_min => bracket.lower,
        :Delta_max => bracket.upper,
        :Delta_start => bracket.lower,
        :Delta_seed_count => delta_count,
        :Delta_spacing_mode => :linear,
        :kappa_mode => :two_delta_over_N,
        :skip_mu0_localizer => true,
        :reference_stride => 1,
        :reference_u_baseline_points => 101,
        :reference_mu_spacing_max => MU_SPACING,
        :seed_points_per_window => 9,
        :n_eval_workers => min(12, Threads.nthreads()),
        :max_points_per_slice => 500_000,
        :max_total_points => max(5_000_000,
            delta_count * (500_000 + 20 * N + 10_000)),
        :onset_probe_budget => 0,
        :quiet_scan_logs => true,
    ))
    return cfg
end

function estimate(cfg, delta_count, size_manifest)
    ctx = BS.make_context(cfg)
    mu_critical = BS.DynamicBandwidth.mu_critical_estimate(
        ctx.gamma, cfg[:t1_fixed], cfg[:t2_fixed])
    reference_points = BS.baseline_point_count(cfg[:u_range],
        cfg[:reference_u_baseline_points], mu_critical, MU_SPACING)
    expected_points = delta_count *
        (reference_points + 20 * Int(cfg[:N]) + 10_000)
    measured_rate = Float64(size_manifest.total_localizer_points) /
        Float64(size_manifest.wall_seconds)
    estimated_wall_seconds = 1.5 * expected_points / measured_rate
    return reference_points, expected_points, estimated_wall_seconds
end

function write_summary(output_root, N, bracket, cfg, result)
    comparisons = DataFrame(result.comparisons)
    isempty(comparisons) && error("Dense reference run produced no comparisons")
    CSV.write(joinpath(output_root, "dense_peak_reference_curve.csv"),
        select(comparisons, :Delta, :targeted_transitions,
            :reference_transitions, :targeted_points, :reference_points,
            :matched_transitions, :targeted_unmatched_transitions,
            :reference_unmatched_transitions))

    reference_counts = Int.(comparisons.reference_transitions)
    peak_count = maximum(reference_counts)
    peak_deltas = Float64.(comparisons.Delta[reference_counts .== peak_count])
    CSV.write(joinpath(output_root, "dense_peak_reference_summary.csv"),
        DataFrame([(
            N=N,
            rho=3.0,
            status=result.status,
            initial_peak_count=bracket.peak_count,
            initial_peak_delta_min=bracket.peak_delta_min,
            initial_peak_delta_max=bracket.peak_delta_max,
            scanned_delta_min=bracket.lower,
            scanned_delta_max=bracket.upper,
            delta_tolerance=DELTA_TOLERANCE,
            delta_samples=nrow(comparisons),
            mu_spacing_max=MU_SPACING,
            maximum_reference_transitions=peak_count,
            maximum_delta_min=minimum(peak_deltas),
            maximum_delta_max=maximum(peak_deltas),
            total_localizer_points=result.total_points,
            wall_seconds=result.wall_seconds,
            run_root=result.run_root,
            kappa_mode=String(cfg[:kappa_mode]),
        )]))
end

function main(args=ARGS)
    estimate_only = "--estimate-only" in args
    positional = filter(!=("--estimate-only"), args)
    campaign_root = get(ENV, "FDS_CAMPAIGN_ROOT",
        isempty(positional) ? "" : abspath(positional[1]))
    isempty(campaign_root) && error("Set FDS_CAMPAIGN_ROOT or pass a campaign path")
    size_text = get(ENV, "FDS_SYSTEM_SIZE",
        length(positional) >= 2 ? positional[2] : "")
    isempty(size_text) && error("Set FDS_SYSTEM_SIZE or pass N after the campaign path")
    N = parse(Int, size_text)
    N > 0 && iseven(N) || error("N must be a positive even integer")

    _, bracket, size_manifest = size_inputs(campaign_root, N)
    deltas = delta_refinement_grid(
        bracket.lower, bracket.upper, DELTA_TOLERANCE)
    cfg = make_dense_config(campaign_root, N, bracket, length(deltas))
    cfg[:Delta_seed_count] == length(deltas) ||
        error("Delta frontier count does not match the refinement grid")
    reference_points, expected_points, estimated_wall_seconds =
        estimate(cfg, length(deltas), size_manifest)
    println("rho=3 N=$N dense unseeded peak scan")
    println("Existing peak: $(bracket.peak_count) transitions near " *
        "$(bracket.peak_delta_min)..$(bracket.peak_delta_max)")
    println("Delta bracket: $(bracket.lower)..$(bracket.upper) " *
        "with $(length(deltas)) frontiers (max spacing $DELTA_TOLERANCE)")
    println("Full-mu reference spacing: $MU_SPACING; " *
        "approximately $reference_points reference points per Delta")
    println("Estimated total localizer points including targeted comparisons: " *
        "$expected_points")
    estimated_wall_minutes = ceil(Int, estimated_wall_seconds / 60)
    println("Estimated Slurm walltime minutes (1.5x safety): " *
        "$estimated_wall_minutes")
    println("Kappa policy: two_delta_over_N; exact mu=0 remains skipped")
    estimate_only && return nothing

    result = run_with_progress(cfg, "rho=3 N=$N dense reference")
    result.status == "completed" ||
        error("Dense peak reference run did not complete: $(result.status)")
    write_summary(joinpath(campaign_root, "N$(N)", "dense_peak_reference"),
        N, bracket, cfg, result)
    summary = CSV.read(joinpath(campaign_root, "N$(N)",
        "dense_peak_reference", "dense_peak_reference_summary.csv"), DataFrame)
    row = only(eachrow(summary))
    println("Completed N=$N: maximum reference count=" *
        "$(row.maximum_reference_transitions), Delta interval=" *
        "$(row.maximum_delta_min)..$(row.maximum_delta_max)")
    println("Outputs: $(dirname(result.run_root))")
    return result.run_root
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    Rho3DensePeakReference.main()
end
