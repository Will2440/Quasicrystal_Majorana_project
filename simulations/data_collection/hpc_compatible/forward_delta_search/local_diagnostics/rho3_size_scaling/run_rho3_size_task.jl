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

function write_size_outputs(size_root, stages, N, settings; status)
    curve = DataFrame(
        N=Int[], rho=Float64[], Delta=Float64[], kappa=Float64[],
        transitions=Int[])
    for stage in stages
        point_path = joinpath(stage.result.run_root, "point_summary.csv")
        points = CSV.read(point_path, DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", points)
        isempty(targeted) && error("Stage $(stage.name) returned no targeted points")

        if stage.override_delta !== nothing
            index = argmax(Int.(targeted.n_transitions))
            point = targeted[index, :]
            filter!(row -> row.Delta != stage.override_delta, curve)
            push!(curve, (
                N=N,
                rho=3.0,
                Delta=stage.override_delta,
                kappa=2.0 * stage.override_delta / N,
                transitions=Int(point.n_transitions),
            ))
            continue
        end

        if stage.lower !== nothing
            filter!(row -> stage.lower < Float64(row.Delta) < stage.upper,
                targeted)
        end
        for point in eachrow(targeted)
            delta = Float64(point.Delta)
            push!(curve, (
                N=N,
                rho=3.0,
                Delta=delta,
                kappa=2.0 * delta / N,
                transitions=Int(point.n_transitions),
            ))
        end
    end
    sort!(curve, :Delta)
    CSV.write(joinpath(size_root, "transition_curve.csv"), curve)
    latest = last(stages).result
    total_points = sum(stage.result.total_points for stage in stages)
    wall_seconds = sum(stage.result.wall_seconds for stage in stages)
    CSV.write(joinpath(size_root, "size_manifest.csv"), DataFrame([(
        N=N,
        rho=3.0,
        status=status,
        run_root=latest.run_root,
        delta_min=settings[:delta_min],
        delta_max=settings[:delta_max],
        delta_count=settings[:delta_count],
        delta_refinement_count=settings[:delta_refinement_count],
        high_mu_seed_points=settings[:high_mu_seed_points],
        kappa_mode="two_delta_over_N",
        mu0_localizer_skipped=Bool(settings[:skip_mu0_localizer]),
        seed_points_per_window=settings[:seed_points_per_window],
        coarse_frontiers=settings[:delta_count],
        refinement_frontiers=any(stage.name == "delta_refinement" for stage in stages) ?
            settings[:delta_refinement_count] : 0,
        high_mu_frontiers=any(stage.name == "high_mu_refinement" for stage in stages) ?
            2 : 0,
        targeted_frontiers=nrow(curve),
        total_localizer_points=total_points,
        wall_seconds=wall_seconds,
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
    )]))
end

function run_stage(cfg, label)
    result = run_with_progress(cfg, label)
    result.status == "completed" ||
        error("$label did not complete: status=$(result.status)")
    return result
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
        println("Peak refinement samples: $(settings[:delta_refinement_count])")
        println("Peak seed-window samples: $(settings[:high_mu_seed_points])")
        println("Effective evaluation workers: $(cfg[:n_eval_workers])")
        println("Estimated Slurm walltime: " *
            "$(rho3_size_walltime_minutes(N, settings)) minutes")
        println("Kappa policy: two_delta_over_N")
        return nothing
    end

    println("Starting rho=3.0 size diagnostic at N=$N")
    stages = NamedTuple[]
    coarse_result = run_stage(cfg, "rho=3.0 N=$N coarse Δ sweep")
    push!(stages, (
        name="coarse",
        result=coarse_result,
        lower=nothing,
        upper=nothing,
        override_delta=nothing,
    ))
    write_size_outputs(size_root, stages, N, settings; status="running")

    coarse_points = CSV.read(
        joinpath(coarse_result.run_root, "point_summary.csv"), DataFrame)
    coarse_points = sort(filter(row -> row.scan_role == "targeted",
        coarse_points), :Delta)
    isempty(coarse_points) && error("Coarse run returned no targeted points")
    coarse_counts = Int.(coarse_points.n_transitions)
    coarse_peak = maximum(coarse_counts)
    if coarse_peak == 0
        write_size_outputs(size_root, stages, N, settings; status="completed")
        println("Completed coarse rho=3.0 N=$N curve with no detected transitions; " *
            "peak-only refinements were not applicable")
        return size_root
    end
    peak_indices = findall(==(coarse_peak), coarse_counts)
    lower = Float64(coarse_points[max(first(peak_indices) - 1, 1), :Delta])
    upper = Float64(coarse_points[min(last(peak_indices) + 1,
        nrow(coarse_points)), :Delta])
    lower < upper || error("Could not bracket the coarse peak in Delta")

    refinement_cfg = run_config(N, size_root, campaign_root, settings)
    merge!(refinement_cfg, Dict{Symbol,Any}(
        :run_name => "rho3_size_diagnostic_N$(N)_delta_peak_refinement",
        :Delta => lower,
        :Delta_min => lower,
        :Delta_max => upper,
        :Delta_start => lower,
        :Delta_seed_count => settings[:delta_refinement_count],
    ))
    refinement_result = run_stage(refinement_cfg,
        "rho=3.0 N=$N peak Δ refinement")
    push!(stages, (
        name="delta_refinement",
        result=refinement_result,
        lower=lower,
        upper=upper,
        override_delta=nothing,
    ))
    write_size_outputs(size_root, stages, N, settings; status="running")

    current_curve = CSV.read(
        joinpath(size_root, "transition_curve.csv"), DataFrame)
    peak_count = maximum(Int.(current_curve.transitions))
    peak_deltas = sort(Float64[
        row.Delta for row in eachrow(current_curve)
        if row.transitions == peak_count
    ])
    delta = peak_deltas[cld(length(peak_deltas), 2)]
    delta_epsilon = max(1e-12, delta * 1e-9)
    high_mu_cfg = run_config(N, size_root, campaign_root, settings)
    merge!(high_mu_cfg, Dict{Symbol,Any}(
        :run_name => "rho3_size_diagnostic_N$(N)_peak_mu$(settings[:high_mu_seed_points])",
        :Delta => delta,
        :Delta_min => delta,
        :Delta_max => delta + delta_epsilon,
        :Delta_start => delta,
        :Delta_seed_count => 2,
        :seed_points_per_window => settings[:high_mu_seed_points],
    ))
    high_mu_result = run_stage(high_mu_cfg,
        "rho=3.0 N=$N peak μ-$(settings[:high_mu_seed_points])")
    high_mu_points = CSV.read(
        joinpath(high_mu_result.run_root, "point_summary.csv"), DataFrame)
    high_mu_points = filter(row -> row.scan_role == "targeted", high_mu_points)
    isempty(high_mu_points) &&
        error("High-resolution run returned no targeted points")
    high_mu_peak = maximum(Int.(high_mu_points.n_transitions))
    push!(stages, (
        name="high_mu_refinement",
        result=high_mu_result,
        lower=nothing,
        upper=nothing,
        override_delta=delta,
    ))
    write_size_outputs(size_root, stages, N, settings; status="running")
    write_size_outputs(size_root, stages, N, settings; status="completed")

    curve = CSV.read(joinpath(size_root, "transition_curve.csv"), DataFrame)
    println("Completed rho=3.0 N=$N sweep: $(nrow(curve)) points; " *
        "coarse peak=$coarse_peak, refined peak=$peak_count, " *
        "high-μ peak=$high_mu_peak")
    return size_root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
