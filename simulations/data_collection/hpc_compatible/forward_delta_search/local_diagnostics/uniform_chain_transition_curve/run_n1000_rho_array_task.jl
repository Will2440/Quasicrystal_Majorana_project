#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const FORWARD_DIR = normpath(joinpath(@__DIR__, "..", ".."))
const DEFAULT_ARRAY_CONFIG = joinpath(
    FORWARD_DIR, "config", "rho_array_N1000.jl")
const ARRAY_CONFIG_PATH = abspath(get(
    ENV, "FDS_ARRAY_CONFIG", DEFAULT_ARRAY_CONFIG))
const ARRAY_CONFIG = include(ARRAY_CONFIG_PATH)
const N = Int(ARRAY_CONFIG[:N])
const KAPPA_MODE = Symbol(get(ARRAY_CONFIG, :kappa_mode, :two_delta_over_N))
const KAPPA_DENOMINATOR_N = if KAPPA_MODE == :two_delta_over_N
    N
elseif KAPPA_MODE == :two_delta_over_reference_N
    reference_n = get(ARRAY_CONFIG, :kappa_reference_N, nothing)
    reference_n isa Integer && reference_n > 0 ||
        error("Reference-N kappa mode requires a positive :kappa_reference_N")
    Int(reference_n)
else
    error("Unsupported array kappa mode: $KAPPA_MODE")
end
const RHO_VALUES = Float64.(ARRAY_CONFIG[:rho_values])
const DELTA_MIN_TASK = Float64(get(ARRAY_CONFIG, :delta_min, DELTA_MIN))
const DELTA_MAX_TASK = Float64(get(ARRAY_CONFIG, :delta_max, DELTA_MAX))
const DELTA_COUNT_TASK = Int(get(ARRAY_CONFIG, :delta_count, DELTA_COUNT))
const SEED_POINTS = Int(get(ARRAY_CONFIG, :seed_points_per_window, 9))
const HIGH_MU_SEED_POINTS = Int(get(ARRAY_CONFIG, :high_mu_seed_points, 209))
const WORKERS = Int(get(ARRAY_CONFIG, :workers, 12))
const MAX_POINTS_PER_SLICE =
    Int(get(ARRAY_CONFIG, :max_points_per_slice, 250_000))
const MAX_TOTAL_POINTS =
    Int(get(ARRAY_CONFIG, :max_total_points, 10_000_000))

rho_tag(rho) = replace(string(rho), "." => "p")

function task_context()
    campaign_value = get(ENV, "FDS_CAMPAIGN_ROOT", "")
    isempty(campaign_value) && error("FDS_CAMPAIGN_ROOT must be set")
    campaign_root = abspath(campaign_value)
    isdir(campaign_root) ||
        error("FDS_CAMPAIGN_ROOT must name an existing campaign directory")
    task_id = parse(Int, get(
        ENV, "SLURM_ARRAY_TASK_ID", get(ENV, "FDS_ARRAY_TASK_ID", "0")))
    task_id > 0 || error("SLURM_ARRAY_TASK_ID must be a positive integer")
    all(rho -> 1.0 <= rho <= 1.1, RHO_VALUES) ||
        error("Every rho must be in [1.0, 1.1]")
    length(unique(RHO_VALUES)) == length(RHO_VALUES) ||
        error("Rho array values must be unique")
    1 <= task_id <= length(RHO_VALUES) ||
        error("Array task $task_id is outside 1:$(length(RHO_VALUES))")
    return campaign_root, task_id, RHO_VALUES[task_id]
end

function task_config(study_root, campaign_root, rho, run_name, pointer)
    cfg = make_config(study_root, N)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => run_name,
        :run_root_pointer_file => joinpath(study_root, pointer),
        :global_stop_file => joinpath(campaign_root, "STOP_REQUESTED"),
        :N => N,
        :rho => rho,
        :t1_fixed => 1.0,
        :t2_fixed => rho,
        :Delta => DELTA_MIN_TASK,
        :Delta_min => DELTA_MIN_TASK,
        :Delta_max => DELTA_MAX_TASK,
        :Delta_start => DELTA_MIN_TASK,
        :Delta_seed_count => DELTA_COUNT_TASK,
        :Delta_spacing_mode => :log,
        :kappa_mode => KAPPA_MODE,
        :kappa_reference_N => KAPPA_DENOMINATOR_N,
        :n_eval_workers => min(WORKERS, Threads.nthreads()),
        :seed_points_per_window => SEED_POINTS,
        :max_points_per_slice => MAX_POINTS_PER_SLICE,
        :max_total_points => MAX_TOTAL_POINTS,
        :u_baseline_points => Int(get(ARRAY_CONFIG, :u_baseline_points, 61)),
        :u_refine_points_per_prediction =>
            Int(get(ARRAY_CONFIG, :u_refine_points_per_prediction, 9)),
        :transition_u_tol =>
            Float64(get(ARRAY_CONFIG, :transition_u_tol, 5e-4)),
        :quiet_scan_logs => true,
    ))
    return cfg
end

function run_stage(cfg, label)
    result = run_with_progress(cfg, label)
    result.status == "completed" ||
        error("$label did not complete: status=$(result.status)")
    return result
end

function append_curve_rows!(rows, run_root, rho; lower=-Inf, upper=Inf)
    point_path = joinpath(run_root, "point_summary.csv")
    tracks_path = joinpath(run_root, "transition_tracks.csv")
    points = CSV.read(point_path, DataFrame)
    tracks = CSV.read(tracks_path, DataFrame)
    outer_by_delta = Dict{Float64,Bool}()
    for track in eachrow(tracks)
        if Int(track.phase_lo) == 1 && Int(track.phase_hi) == 0 &&
           abs(Float64(track.mu) - 2.0) <= 0.1
            outer_by_delta[Float64(track.Delta)] = true
        end
    end
    candidates = CSV.read(
        joinpath(run_root, "delta_zero_candidates.csv"), DataFrame)
    ceiling = 2 * nrow(candidates)
    for point in eachrow(points)
        point.scan_role == "targeted" || continue
        delta = Float64(point.Delta)
        lower < delta < upper || continue
        total = Int(point.n_transitions)
        push!(rows, (
            rho=rho,
            N=N,
            Delta=delta,
            kappa=2.0 * delta / KAPPA_DENOMINATOR_N,
            total_transitions=total,
            internal_transition_count=max(
                total - Int(get(outer_by_delta, delta, false)), 0),
            bounded_trivial_gaps=Int(point.gap_count),
            transition_ceiling=ceiling,
            source=run_root,
        ))
    end
    return ceiling
end

function write_curve(study_root, rows)
    sort!(rows; by=row -> row.Delta)
    CSV.write(joinpath(study_root, "combined_transition_curves.csv"),
        DataFrame(rows))
end

function main(args=ARGS)
    validate_only = "--validate-only" in args
    campaign_root, task_id, rho = task_context()
    study_root = joinpath(campaign_root, "rho_$(rho_tag(rho))")
    cfg = task_config(study_root, campaign_root, rho,
        "rho$(rho_tag(rho))_N$(N)_coarse", "coarse_latest.txt")
    if validate_only
        println("Validated N=$N rho=$rho task=$task_id")
        println("Campaign output: $campaign_root")
        println("Effective evaluation workers: $(cfg[:n_eval_workers])")
        println("Kappa policy: $KAPPA_MODE, denominator N=$KAPPA_DENOMINATOR_N")
        return nothing
    end

    mkpath(study_root)
    println("Starting N=$N rho=$rho array task=$task_id")
    sweep_result = run_stage(cfg, "rho=$rho coarse Δ sweep")
    candidates = CSV.read(
        joinpath(sweep_result.run_root, "delta_zero_candidates.csv"),
        DataFrame)
    coarse_rows = NamedTuple[]
    ceiling = append_curve_rows!(coarse_rows, sweep_result.run_root, rho)
    isempty(coarse_rows) && error("Coarse run has no targeted Delta points")
    sort!(coarse_rows; by=row -> row.Delta)
    coarse_counts = Int[row.total_transitions for row in coarse_rows]
    coarse_peak = maximum(coarse_counts)
    coarse_peak_deltas = sort(Float64[
        row.Delta for row in coarse_rows
        if row.total_transitions == coarse_peak
    ])
    CSV.write(joinpath(study_root, "sweep_manifest.csv"), DataFrame([(
        rho=rho,
        N=N,
        run_root=sweep_result.run_root,
        candidate_count=nrow(candidates),
        transition_ceiling=ceiling,
        Delta_min=DELTA_MIN_TASK,
        Delta_max=DELTA_MAX_TASK,
        Delta_count=DELTA_COUNT_TASK,
        seed_points_per_window=SEED_POINTS,
        peak_transition_count=coarse_peak,
        peak_Deltas=join(coarse_peak_deltas, ";"),
        total_points=sweep_result.total_points,
        wall_seconds=sweep_result.wall_seconds,
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        kappa_mode=string(KAPPA_MODE),
        kappa_denominator_N=KAPPA_DENOMINATOR_N,
    )]))
    write_curve(study_root, copy(coarse_rows))

    peak_indices = findall(==(coarse_peak), coarse_counts)
    ordered_coarse = sort(coarse_rows; by=row -> row.Delta)
    lower = ordered_coarse[max(first(peak_indices) - 1, 1)].Delta
    upper = ordered_coarse[min(last(peak_indices) + 1, length(ordered_coarse))].Delta
    lower < upper || error("Could not bracket the coarse peak at rho=$rho")

    refinement_cfg = task_config(study_root, campaign_root, rho,
        "rho$(rho_tag(rho))_N$(N)_delta_peak_refinement",
        "rho$(rho_tag(rho))_delta_peak_latest.txt")
    merge!(refinement_cfg, Dict{Symbol,Any}(
        :Delta_min => lower,
        :Delta_max => upper,
        :Delta_start => lower,
        :Delta_seed_count => 15,
    ))
    refinement_result = run_stage(refinement_cfg, "rho=$rho Δ refinement")
    refined_points = CSV.read(
        joinpath(refinement_result.run_root, "point_summary.csv"),
        DataFrame)
    refined_points = filter(row ->
        row.scan_role == "targeted" && lower < Float64(row.Delta) < upper,
        refined_points)
    isempty(refined_points) && error("Refinement returned no targeted points")
    refined_peak = maximum(Int.(refined_points.n_transitions))
    refinement_rows = NamedTuple[]
    ceiling = append_curve_rows!(refinement_rows,
        refinement_result.run_root, rho; lower=lower, upper=upper)
    CSV.write(joinpath(study_root, "peak_refinement_manifest.csv"),
        DataFrame([(
            rho=rho,
            N=N,
            Delta_lo=lower,
            Delta_hi=upper,
            coarse_peak_count=coarse_peak,
            refined_peak_count=refined_peak,
            seed_points_per_window=SEED_POINTS,
            run_root=refinement_result.run_root,
            transition_ceiling=ceiling,
            total_points=refinement_result.total_points,
            wall_seconds=refinement_result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode=string(KAPPA_MODE),
            kappa_denominator_N=KAPPA_DENOMINATOR_N,
        )]))

    combined_rows = vcat(coarse_rows, refinement_rows)
    write_curve(study_root, copy(combined_rows))
    peak_count = maximum(Int[row.total_transitions for row in combined_rows])
    peak_deltas = sort(Float64[
        row.Delta for row in combined_rows
        if row.total_transitions == peak_count
    ])
    delta = peak_deltas[cld(length(peak_deltas), 2)]
    delta_epsilon = max(1e-12, delta * 1e-9)
    high_mu_cfg = task_config(study_root, campaign_root, rho,
        "rho$(rho_tag(rho))_N$(N)_peak_mu$(HIGH_MU_SEED_POINTS)",
        "rho$(rho_tag(rho))_peak_high_mu_latest.txt")
    merge!(high_mu_cfg, Dict{Symbol,Any}(
        :Delta => delta,
        :Delta_min => delta,
        :Delta_max => delta + delta_epsilon,
        :Delta_start => delta,
        :Delta_seed_count => 2,
        :seed_points_per_window => HIGH_MU_SEED_POINTS,
        :max_points_per_slice => MAX_POINTS_PER_SLICE,
    ))
    high_mu_result = run_stage(high_mu_cfg,
        "rho=$rho peak μ-$HIGH_MU_SEED_POINTS")
    high_mu_points = CSV.read(
        joinpath(high_mu_result.run_root, "point_summary.csv"), DataFrame)
    high_mu_points = filter(row -> row.scan_role == "targeted", high_mu_points)
    isempty(high_mu_points) && error("High-resolution run returned no points")
    CSV.write(joinpath(study_root,
        "peak_mu_resolution_$(HIGH_MU_SEED_POINTS)_manifest.csv"),
        DataFrame([(
            rho=rho,
            N=N,
            Delta=delta,
            coarse_peak_count=peak_count,
            high_mu_transition_count=maximum(Int.(high_mu_points.n_transitions)),
            seed_points_per_window=HIGH_MU_SEED_POINTS,
            transition_ceiling=ceiling,
            run_root=high_mu_result.run_root,
            total_points=high_mu_result.total_points,
            wall_seconds=high_mu_result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode=string(KAPPA_MODE),
            kappa_denominator_N=KAPPA_DENOMINATOR_N,
        )]))
    append_curve_rows!(combined_rows, high_mu_result.run_root, rho;
        lower=delta - eps(delta), upper=delta + eps(delta))
    write_curve(study_root, combined_rows)
    println("Completed N=$N rho=$rho: coarse=$coarse_peak, " *
        "refined=$peak_count, " *
        "209-point=$(maximum(Int.(high_mu_points.n_transitions))), " *
        "kappa=$KAPPA_MODE/N$KAPPA_DENOMINATOR_N")
    return study_root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
