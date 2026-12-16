#!/usr/bin/env julia

using CSV
using DataFrames
using Dates

const STUDY_DIR = @__DIR__
const FORWARD_DIR = normpath(joinpath(STUDY_DIR, "..", ".."))
include(joinpath(FORWARD_DIR, "master.jl"))

const FDS = ForwardDeltaSearch.ForwardDeltaSearchCore
const BS = ForwardDeltaSearch.BoundarySearch
const SIZE_VALUES = (200, 500)
const DELTA_MIN = 1e-5
const DELTA_MAX = 0.02
const DELTA_COUNT = 121

function make_config(study_root, N)
    boundary_dir = joinpath(FORWARD_DIR, "..", "boundary_search")
    cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "uniform_rho1_transition_curve_N$(N)",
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

        :kappa_mode => :two_delta_over_N,
        :x0_count => 3,
        :topological_fraction => 1.0,
        :calc_invariant => true,
        :calc_lowest_evals => false,
        :storage_mode => :compact,

        :u_baseline_points => 61,
        :u_refine_points_per_prediction => 9,
        :transition_u_tol => 5e-4,
        :transition_max_refine_iters => 32,
        :max_points_per_slice => 20_000,
        :max_total_points => 3_000_000,
        :audit_points_per_interval => 0,
        :skip_trivial_interiors => false,

        :seed_window_factor => 2.0,
        :seed_min_window => 1e-5,
        :seed_points_per_window => 9,
        :reference_stride => 0,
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

function run_with_progress(cfg, label)
    started = time()
    last_update = Ref(0)
    finished = Ref(false)
    callback = function(completed, total, delta, transitions)
        step = max(1, cld(total, 40))
        if completed == total || completed == 1 ||
           completed - last_update[] >= step
            width = 24
            filled = round(Int, width * completed / total)
            bar = repeat("#", filled) * repeat("-", width - filled)
            elapsed = time() - started
            eta = completed > 0 ? elapsed * (total - completed) / completed : 0.0
            eta_text = completed == total ||
                completed >= max(5, cld(total, 10)) ?
                "$(round(Int, eta))s" : "estimating"
            print(stdout, "\r", label, " [", bar, "] ",
                round(Int, 100 * completed / total), "% ",
                completed, "/", total, " Δ=", round(delta; sigdigits=4),
                " transitions=", transitions, " ETA=", eta_text)
            flush(stdout)
            last_update[] = completed
            if completed == total
                println()
                finished[] = true
            end
        end
    end
    try
        return FDS.run_search(cfg; progress_callback=callback)
    finally
        finished[] || println()
    end
end

function main(args=ARGS)
    sizes = isempty(args) ? SIZE_VALUES : parse.(Int, args)
    all(N -> N > 0 && iseven(N), sizes) ||
        error("System sizes must be positive even integers")
    length(unique(sizes)) == length(sizes) ||
        error("System sizes must not be repeated")
    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    study_root = joinpath(STUDY_DIR, "runs", "uniform_rho1_transition_curve_$stamp")
    mkpath(study_root)
    manifest_rows = NamedTuple[]
    mu0_rows = NamedTuple[]

    for N in sizes
        cfg = make_config(study_root, N)
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Run did not complete: N=$N status=$(result.status)")
        candidates = CSV.read(joinpath(result.run_root,
            "delta_zero_candidates.csv"), DataFrame)
        push!(manifest_rows, (
            N=N,
            run_root=result.run_root,
            positive_delta_zero_candidates=nrow(candidates),
            expected_pair_boundary_ceiling=2 * nrow(candidates),
            total_scan_points=result.total_points,
            wall_seconds=result.wall_seconds,
        ))

        ctx = BS.make_context(cfg)
        for delta in FDS.forward_delta_grid(cfg)
            point_cfg = copy(cfg)
            point_cfg[:Delta] = delta
            point = BS.evaluate_point(delta, 0.0, point_cfg, ctx)
            kappas = BS.SliceSweep.kappas_for_parameters(point_cfg,
                1.0, delta, 1.0; surface=ctx.kappa_surface)
            push!(mu0_rows, (
                N=N,
                Delta=delta,
                kappa=only(kappas),
                phase_label=Int(point.phase_label),
                topo_fraction=Float64(point.topo_fraction),
            ))
        end
        CSV.write(joinpath(study_root, "run_manifest.csv"),
            DataFrame(manifest_rows))
        CSV.write(joinpath(study_root, "mu0_frontiers.csv"),
            DataFrame(mu0_rows))
    end
    println("Uniform-chain transition-curve study complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
