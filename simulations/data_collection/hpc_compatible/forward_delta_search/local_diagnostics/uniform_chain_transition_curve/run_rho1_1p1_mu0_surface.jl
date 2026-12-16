#!/usr/bin/env julia

using CSV
using DataFrames
using Dates
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const PAIR_RHOS = [1.0, 1.1]
const PAIR_DELTA_MIN = 1e-5
const PAIR_DELTA_MAX = 0.02
const PAIR_DELTA_COUNT = 61
const PAIR_SEED_POINTS = 9
const DENSE_SEED_POINTS = 105
const EXTENDED_SURFACE = joinpath(FORWARD_DIR, "..", "boundary_search",
    "data", "kappa_mu0_surface_N500_rho1_1p1_extended.csv")

function pair_config(study_root, rho, name)
    cfg = make_config(study_root, 500)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => name,
        :run_root_pointer_file => joinpath(study_root, "$(name)_latest.txt"),
        :N => 500,
        :rho => rho,
        :sweep_parameter => :Delta,
        :sweep_mode => :vary_t2,
        :t1_fixed => 1.0,
        :t2_fixed => rho,
        :Delta => PAIR_DELTA_MIN,
        :Delta_min => PAIR_DELTA_MIN,
        :Delta_max => PAIR_DELTA_MAX,
        :Delta_start => PAIR_DELTA_MIN,
        :Delta_seed_count => PAIR_DELTA_COUNT,
        :Delta_spacing_mode => :log,
        :kappa_mode => :mu0_surface,
        :kappa_surface_path => EXTENDED_SURFACE,
        :x0_count => 3,
        :u_baseline_points => 61,
        :seed_window_factor => 2.0,
        :seed_min_window => 1e-5,
        :seed_points_per_window => PAIR_SEED_POINTS,
        :reference_stride => 0,
        :n_eval_workers => 10,
        :max_points_per_slice => 100_000,
        :max_total_points => 5_000_000,
    ))
    return cfg
end

function record_kappas!(rows, cfg, rho)
    ctx = BS.make_context(cfg)
    for delta in FDS.forward_delta_grid(cfg)
        kappas = BS.SliceSweep.kappas_for_parameters(
            cfg, rho, delta, 1.0; surface=ctx.kappa_surface)
        push!(rows, (rho=rho, N=500, Delta=delta, kappa=only(kappas),
            kappa_mode=String(cfg[:kappa_mode])))
    end
end

function run_dense_peak_check(study_root, cfg, rho, baseline_result)
    summary = CSV.read(joinpath(baseline_result.run_root, "point_summary.csv"),
        DataFrame)
    targeted = filter(row -> row.scan_role == "targeted", summary)
    nrow(targeted) > 0 || error("No targeted frontiers recorded for rho=$rho")
    peak_count = maximum(Int.(targeted.n_transitions))
    peak_deltas = sort(Float64.(targeted.Delta[
        Int.(targeted.n_transitions) .== peak_count]))
    peak_delta = peak_deltas[cld(length(peak_deltas), 2)]

    dense_cfg = copy(cfg)
    delta_epsilon = max(1e-12, peak_delta * 1e-9)
    dense_name = "rho$(replace(string(rho), "." => "p"))_N500_dense_peak"
    merge!(dense_cfg, Dict{Symbol,Any}(
        :run_name => dense_name,
        :run_root_pointer_file => joinpath(study_root, "$(dense_name)_latest.txt"),
        :Delta => peak_delta,
        :Delta_start => peak_delta,
        :Delta_min => peak_delta,
        :Delta_max => peak_delta + delta_epsilon,
        :Delta_seed_count => 2,
        :seed_points_per_window => DENSE_SEED_POINTS,
    ))
    dense_result = FDS.run_search(dense_cfg)
    dense_result.status == "completed" ||
        error("Dense peak check failed for rho=$rho: $(dense_result.status)")
    dense_summary = CSV.read(
        joinpath(dense_result.run_root, "point_summary.csv"), DataFrame)
    dense_counts = Int.(dense_summary.n_transitions)
    dense_ctx = BS.make_context(cfg)
    peak_kappa = only(BS.SliceSweep.kappas_for_parameters(
        cfg, rho, peak_delta, 1.0; surface=dense_ctx.kappa_surface))
    candidate_count = nrow(CSV.read(
        joinpath(baseline_result.run_root, "delta_zero_candidates.csv"),
        DataFrame))

    return (
        rho=rho,
        N=500,
        positive_delta_zero_candidates=candidate_count,
        transition_ceiling=2 * candidate_count,
        standard_seed_points=PAIR_SEED_POINTS,
        standard_peak_count=peak_count,
        peak_Delta=peak_delta,
        peak_kappa=peak_kappa,
        dense_seed_points=DENSE_SEED_POINTS,
        dense_peak_min_count=minimum(dense_counts),
        dense_peak_max_count=maximum(dense_counts),
        dense_total_points=dense_result.total_points,
        standard_run_root=baseline_result.run_root,
        dense_run_root=dense_result.run_root,
    )
end

function main()
    isfile(EXTENDED_SURFACE) ||
        error("Extended kappa surface not found: $EXTENDED_SURFACE")
    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    study_root = joinpath(@__DIR__, "runs",
        "rho1_1p1_mu0_surface_N500_$stamp")
    mkpath(study_root)

    manifest_rows = NamedTuple[]
    kappa_rows = NamedTuple[]
    peak_rows = NamedTuple[]
    for rho in PAIR_RHOS
        rho_name = "rho$(replace(string(rho), "." => "p"))_N500"
        cfg = pair_config(study_root, rho, rho_name)
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Curve run failed for rho=$rho: $(result.status)")
        candidates = CSV.read(
            joinpath(result.run_root, "delta_zero_candidates.csv"), DataFrame)
        push!(manifest_rows, (
            rho=rho,
            N=500,
            run_root=result.run_root,
            candidate_count=nrow(candidates),
            transition_ceiling=2 * nrow(candidates),
            Delta_min=PAIR_DELTA_MIN,
            Delta_max=PAIR_DELTA_MAX,
            Delta_count=PAIR_DELTA_COUNT,
            seed_points_per_window=PAIR_SEED_POINTS,
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_surface=EXTENDED_SURFACE,
        ))
        record_kappas!(kappa_rows, cfg, rho)
        push!(peak_rows,
            run_dense_peak_check(study_root, cfg, rho, result))
        CSV.write(joinpath(study_root, "run_manifest.csv"),
            DataFrame(manifest_rows))
        CSV.write(joinpath(study_root, "frontier_kappas.csv"),
            DataFrame(kappa_rows))
        CSV.write(joinpath(study_root, "dense_peak_checks.csv"),
            DataFrame(peak_rows))
    end
    println("rho=1/1.1 mu0-surface comparison complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
