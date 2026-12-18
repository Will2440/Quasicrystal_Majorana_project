#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "..", "uniform_chain_transition_curve",
    "run_transition_curve.jl"))

const SIZE_CONFIG_PATH = joinpath(
    FORWARD_DIR, "config", "rho3_size_scaling.jl")
include(SIZE_CONFIG_PATH)

function task_context()
    N = parse(Int, get(ENV, "FDS_SYSTEM_SIZE", "0"))
    N > 0 && iseven(N) || error("FDS_SYSTEM_SIZE must be a positive even integer")
    campaign_value = get(ENV, "FDS_CAMPAIGN_ROOT", "")
    isempty(campaign_value) && error("FDS_CAMPAIGN_ROOT must be set")
    campaign_root = abspath(campaign_value)
    isdir(campaign_root) ||
        error("FDS_CAMPAIGN_ROOT must name an existing campaign directory")
    return N, campaign_root
end

function run_config(N, size_root, campaign_root, settings)
    cfg = make_config(size_root, N)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "rho3_size_diagnostic_N$(N)",
        :run_root_pointer_file => joinpath(size_root, "latest_run_root.txt"),
        :global_stop_file => joinpath(campaign_root, "STOP_REQUESTED"),
        :N => N,
        :rho => 3.0,
        :t1_fixed => 1.0,
        :t2_fixed => 3.0,
        :Delta => settings[:delta_min],
        :Delta_min => settings[:delta_min],
        :Delta_max => settings[:delta_max],
        :Delta_start => settings[:delta_min],
        :Delta_seed_count => settings[:delta_count],
        :Delta_spacing_mode => :log,
        :kappa_mode => :two_delta_over_N,
        :skip_mu0_localizer => settings[:skip_mu0_localizer],
        :n_eval_workers => min(settings[:workers], Threads.nthreads()),
        :seed_points_per_window => settings[:seed_points_per_window],
        :max_points_per_slice => settings[:max_points_per_slice],
        :max_total_points => settings[:max_total_points],
        :reference_stride => 0,
        :onset_probe_budget => 0,
        :quiet_scan_logs => true,
    ))
    return cfg
end

function write_size_outputs(size_root, result, N, settings)
    point_path = joinpath(result.run_root, "point_summary.csv")
    points = CSV.read(point_path, DataFrame)
    targeted = filter(row -> row.scan_role == "targeted", points)
    curve = DataFrame(
        N=fill(N, nrow(targeted)),
        rho=fill(3.0, nrow(targeted)),
        Delta=Float64.(targeted.Delta),
        kappa=2.0 .* Float64.(targeted.Delta) ./ N,
        transitions=Int.(targeted.n_transitions),
    )
    sort!(curve, :Delta)
    CSV.write(joinpath(size_root, "transition_curve.csv"), curve)
    CSV.write(joinpath(size_root, "size_manifest.csv"), DataFrame([(
        N=N,
        rho=3.0,
        status=result.status,
        run_root=result.run_root,
        delta_min=settings[:delta_min],
        delta_max=settings[:delta_max],
        delta_count=settings[:delta_count],
        kappa_mode="two_delta_over_N",
        mu0_localizer_skipped=Bool(settings[:skip_mu0_localizer]),
        seed_points_per_window=settings[:seed_points_per_window],
        targeted_frontiers=nrow(curve),
        total_localizer_points=result.total_points,
        wall_seconds=result.wall_seconds,
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
    )]))
end

function main(args=ARGS)
    N, campaign_root = task_context()
    settings = rho3_size_scaling_config(N)
    settings[:N] == N || error("Configured N does not match task N")
    size_root = joinpath(campaign_root, "N$(N)")
    mkpath(size_root)
    cfg = run_config(N, size_root, campaign_root, settings)

    if "--validate-only" in args
        FDS.validate_config(cfg)
        grid = FDS.forward_delta_grid(cfg)
        println("Validated rho=3.0 size diagnostic for N=$N")
        println("Delta range: $(settings[:delta_min]) to $(settings[:delta_max])")
        println("Delta samples: $(length(grid))")
        println("Effective evaluation workers: $(cfg[:n_eval_workers])")
        println("Kappa policy: two_delta_over_N")
        return nothing
    end

    println("Starting rho=3.0 size diagnostic at N=$N")
    result = run_with_progress(cfg, "rho=3.0 N=$N Δ sweep")
    write_size_outputs(size_root, result, N, settings)
    result.status == "completed" ||
        error("Rho=3.0 N=$N sweep did not complete: status=$(result.status)")
    curve = CSV.read(joinpath(size_root, "transition_curve.csv"), DataFrame)
    println("Completed rho=3.0 N=$N sweep: $(nrow(curve)) points")
    return size_root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
