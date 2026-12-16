#!/usr/bin/env julia

using CSV
using DataFrames
using Dates
using LinearAlgebra

const STUDY_DIR = @__DIR__
const FORWARD_DIR = normpath(joinpath(STUDY_DIR, "..", ".."))
include(joinpath(FORWARD_DIR, "master.jl"))

const FDS = ForwardDeltaSearch.ForwardDeltaSearchCore
const BS = ForwardDeltaSearch.BoundarySearch
const SIZE_VALUES = (64, 128, 256, 500)
const KAPPA_MODES = (:two_delta_over_reference_N, :two_delta_over_N)
const DELTA_MIN = 1e-5
const DELTA_MAX = 0.05
const DELTA_COUNT = 15
const ONSET_BISECTIONS = 8

function make_config(study_root, N, kappa_mode)
    boundary_dir = joinpath(FORWARD_DIR, "..", "boundary_search")
    cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
    mode_name = String(kappa_mode)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "uniform_rho1_N$(N)_$(mode_name)",
        :output_root => joinpath(study_root, "runs"),
        :run_root_pointer_file => joinpath(study_root, "latest_run_root.txt"),
        :global_stop_file => joinpath(study_root, "STOP_REQUESTED"),

        :N => N,
        :rho => 1.0,
        :sweep_parameter => :Delta,
        :sweep_mode => :vary_t2,
        :t1_fixed => 1.0,
        :t2_fixed => 1.0,
        :Delta => DELTA_MIN,
        :Delta_min => DELTA_MIN,
        :Delta_max => DELTA_MAX,
        :Delta_start => DELTA_MIN,
        :Delta_seed_count => DELTA_COUNT,
        :Delta_spacing_mode => :log,
        :u_range => (0.0, 1.2),

        :kappa_mode => kappa_mode,
        :kappa_reference_N => first(SIZE_VALUES),
        :x0_count => 3,
        :topological_fraction => 1.0,
        :calc_invariant => true,
        :calc_lowest_evals => false,
        :storage_mode => :compact,

        :u_baseline_points => 81,
        :u_refine_points_per_prediction => 9,
        :transition_u_tol => 5e-4,
        :transition_max_refine_iters => 32,
        :max_points_per_slice => 20_000,
        :max_total_points => 2_000_000,
        :audit_points_per_interval => 0,
        :skip_trivial_interiors => false,

        :seed_window_factor => 2.0,
        :seed_min_window => 1e-5,
        :seed_points_per_window => 5,
        :reference_stride => 4,
        :reference_u_baseline_points => 101,
        :reference_mu_spacing_max => 0.0025,
        :reference_match_tolerance_mu => 0.01,
        :onset_delta_tol => 1e-4,
        :onset_probe_budget => 0,

        :n_eval_workers => 10,
        :progress_log_every_points => 10_000,
    ))
    return cfg
end

function evaluate_mu0!(rows, cfg, ctx, delta; source, iteration=0)
    point_cfg = copy(cfg)
    point_cfg[:Delta] = Float64(delta)
    point = BS.evaluate_point(Float64(delta), 0.0, point_cfg, ctx)
    kappas = BS.SliceSweep.kappas_for_parameters(point_cfg, 1.0,
        Float64(delta), 1.0; surface=ctx.kappa_surface)
    push!(rows, (
        N=Int(cfg[:N]),
        kappa_mode=String(cfg[:kappa_mode]),
        Delta=Float64(delta),
        kappa=only(kappas),
        phase_label=Int(point.phase_label),
        topo_fraction=Float64(point.topo_fraction),
        invariant_min=Float64(point.invariant_min),
        invariant_max=Float64(point.invariant_max),
        source=String(source),
        iteration=Int(iteration),
    ))
    return last(rows)
end

function refine_mu0_onset!(rows, cfg, ctx, grid_rows)
    first_topological = findfirst(row -> row.phase_label == 1, grid_rows)
    if isnothing(first_topological)
        return (N=Int(cfg[:N]), kappa_mode=String(cfg[:kappa_mode]),
            status="not_topological_in_tested_range", Delta_lo=DELTA_MAX,
            Delta_hi=missing, iterations=0)
    elseif first_topological == 1
        return (N=Int(cfg[:N]), kappa_mode=String(cfg[:kappa_mode]),
            status="at_or_below_tested_minimum", Delta_lo=missing,
            Delta_hi=DELTA_MIN, iterations=0)
    end

    lo = Float64(grid_rows[first_topological - 1].Delta)
    hi = Float64(grid_rows[first_topological].Delta)
    for iteration in 1:ONSET_BISECTIONS
        midpoint = sqrt(lo * hi)
        row = evaluate_mu0!(rows, cfg, ctx, midpoint;
            source="onset_bisection", iteration)
        if row.phase_label == 1
            hi = midpoint
        else
            lo = midpoint
        end
    end
    return (N=Int(cfg[:N]), kappa_mode=String(cfg[:kappa_mode]),
        status="bracketed", Delta_lo=lo, Delta_hi=hi,
        iterations=ONSET_BISECTIONS)
end

function main()
    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    study_root = joinpath(STUDY_DIR, "runs", "uniform_rho1_size_scaling_$stamp")
    mkpath(study_root)
    manifest_rows = NamedTuple[]
    mu0_rows = NamedTuple[]
    onset_rows = NamedTuple[]

    for kappa_mode in KAPPA_MODES, N in SIZE_VALUES
        cfg = make_config(study_root, N, kappa_mode)
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Run did not complete: N=$N kappa_mode=$kappa_mode status=$(result.status)")
        push!(manifest_rows, (N=N, kappa_mode=String(kappa_mode),
            run_root=result.run_root, total_points=result.total_points,
            wall_seconds=result.wall_seconds))

        ctx = BS.make_context(cfg)
        grid_rows = NamedTuple[]
        for delta in FDS.forward_delta_grid(cfg)
            push!(grid_rows, evaluate_mu0!(mu0_rows, cfg, ctx, delta;
                source="frontier"))
        end
        push!(onset_rows, refine_mu0_onset!(mu0_rows, cfg, ctx, grid_rows))

        CSV.write(joinpath(study_root, "run_manifest.csv"),
            DataFrame(manifest_rows))
        CSV.write(joinpath(study_root, "mu0_frontiers.csv"),
            DataFrame(filter(row -> row.source == "frontier", mu0_rows)))
        CSV.write(joinpath(study_root, "mu0_onset_probes.csv"),
            DataFrame(filter(row -> row.source == "onset_bisection", mu0_rows)))
        CSV.write(joinpath(study_root, "mu0_onset_brackets.csv"),
            DataFrame(onset_rows))
    end

    println("Uniform-chain size-scaling study complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
