#!/usr/bin/env julia

module BoundarySearch

using CSV, DataFrames, Dates, JLD2, LinearAlgebra, Printf
using Base.Threads

const ROOT = @__DIR__
include(joinpath(ROOT, "core", "slice_search.jl"))
include(joinpath(ROOT, "core", "tracking.jl"))
include(joinpath(ROOT, "core", "coverage.jl"))
include(joinpath(ROOT, "core", "physics.jl"))
include(joinpath(ROOT, "core", "sequences.jl"))
include(joinpath(ROOT, "core", "bandwidth.jl"))
include(joinpath(ROOT, "core", "kappa_surface.jl"))
include(joinpath(ROOT, "core", "sweep.jl"))
include(joinpath(ROOT, "core", "io_utils.jl"))
include(joinpath(ROOT, "core", "array_metadata_io.jl"))
include(joinpath(ROOT, "core", "storage.jl"))

using .TransitionTracking: EdgeTrack, predict_edges, update_tracks!, predicted_exclusions
using .BoundaryCoverage: plan_grid, baseline_point_count, scaled_baseline_point_count
using .BoundaryStorage: validate_storage_mode, save_slice_data, save_run_snapshot

struct SearchStop <: Exception
    reason::String
end

function progress_log_interval(planned_points::Integer, configured_interval)
    if configured_interval !== nothing
        configured_interval isa Integer && configured_interval > 0 ||
            error("progress_log_every_points must be nothing or a positive integer")
        return Int(configured_interval)
    end
    return max(1, cld(max(planned_points, 1), 100))
end

function count_trivial_gaps(ordered_observations)
    gap_count = 0
    in_trivial_gap = false
    previous_label = nothing
    for observation in ordered_observations
        label = observation.phase_label
        if label == 0
            !in_trivial_gap && previous_label == 1 && (in_trivial_gap = true)
        else
            if in_trivial_gap
                gap_count += 1
                in_trivial_gap = false
            end
        end
        previous_label = label
    end
    return gap_count
end

function validate_config(cfg::Dict{Symbol,Any})
    values = SliceSweep.sweep_grid(cfg)
    for key in (:calc_invariant, :calc_lowest_evals)
        get(cfg, key, true) isa Bool || error("$key must be boolean")
    end
    get(cfg, :skip_mu0_localizer, true) isa Bool ||
        error("skip_mu0_localizer must be boolean")
    get(cfg, :save_point_data, true) isa Bool ||
        error("save_point_data must be boolean")
    get(cfg, :calc_invariant, true) || error("Boundary search requires calc_invariant=true to classify phases")
    bounds = Float64.(cfg[:u_range])
    length(bounds) == 2 && all(isfinite, bounds) && bounds[1] < bounds[2] || error("u_range must have finite increasing bounds")
    for key in (:N, :x0_count, :n_lowest_evals, :kk_maxiter, :max_points_per_slice,
                :max_total_points, :n_eval_workers, :blas_threads,
                :momentum_min_history, :confidence_min_history, :track_max_missed_slices)
        cfg[key] isa Integer && cfg[key] > 0 || error("$key must be a positive integer")
    end
    progress_log_interval(1, get(cfg, :progress_log_every_points, nothing))
    for key in (:transition_max_refine_iters, :audit_points_per_interval,
                :rho_onset_max_extra_slices, :Delta_onset_max_extra_slices)
        cfg[key] isa Integer && cfg[key] >= 0 || error("$key must be a nonnegative integer")
    end
    cfg[:u_baseline_points] isa Integer && cfg[:u_baseline_points] >= 3 || error("u_baseline_points must be at least 3")
    scale_parameter = get(cfg, :u_baseline_scale_parameter, nothing)
    if scale_parameter !== nothing
        scale_parameter in (:rho, :Delta) || error("u_baseline_scale_parameter must be :rho, :Delta, or nothing")
        scale_parameter == SliceSweep.sweep_parameter(cfg) ||
            error("u_baseline_scale_parameter must match the sweep parameter")
        factor = get(cfg, :u_baseline_scale_factor, nothing)
        factor isa Real && isfinite(factor) && factor >= 1 ||
            error("u_baseline_scale_factor must be finite and at least 1")
    end
    validate_storage_mode(get(cfg, :storage_mode, :verbose))
    spacing = get(cfg, :mu_baseline_spacing_max, nothing)
    spacing === nothing || (spacing isa Real && isfinite(spacing) && spacing > 0) || error("mu_baseline_spacing_max must be nothing or finite and positive")
    prediction_count = get(cfg, :u_refine_points_per_prediction, 0)
    prediction_count isa Integer && (prediction_count == 0 || prediction_count >= 3) || error("u_refine_points_per_prediction must be 0 or at least 3")
    for key in (:t1_fixed, :t2_fixed, :Delta, :transition_u_tol, :rho_onset_tol, :Delta_onset_tol, :kk_tol)
        isfinite(cfg[key]) && cfg[key] > 0 || error("$key must be finite and positive")
    end
    for key in (:x0_alpha, :slope_tolerance, :phason_tolerance, :confidence_max_residual,
                :boundary_padding_min, :boundary_padding_max, :momentum_damping,
                :momentum_max_shift_fraction, :track_match_base_tolerance_fraction,
                :track_match_max_tolerance_fraction, :track_match_step_scale, :track_unmatched_penalty)
        isfinite(cfg[key]) && cfg[key] >= 0 || error("$key must be finite and nonnegative")
    end
    cfg[:boundary_padding_min] <= cfg[:boundary_padding_max] || error("boundary padding min exceeds max")
    cfg[:track_match_base_tolerance_fraction] <= cfg[:track_match_max_tolerance_fraction] || error("track match base exceeds maximum")
    isfinite(cfg[:topological_threshold]) || error("topological_threshold must be finite")
    0 < cfg[:topological_fraction] <= 1 || error("topological_fraction must be in (0, 1]")
    for key in (:target_slope, :target_phason)
        cfg[key] === nothing || isfinite(cfg[key]) || error("$key must be finite or nothing")
    end
    cfg[:sequence_selection_mode] in (:first, :closest) || error("invalid sequence_selection_mode")
    cfg[:sweep_mode] in (:vary_t1, :vary_t2) || error("invalid sweep_mode")
    cfg[:skip_trivial_interiors] isa Bool && cfg[:momentum_enabled] isa Bool || error("skip and momentum settings must be boolean")
    !cfg[:skip_trivial_interiors] || cfg[:audit_points_per_interval] > 0 || error("skipping requires at least one audit point per interval")
    surface = if get(cfg, :kappa_mode, :fixed) == :mu0_surface
        path = get(cfg, :kappa_surface_path, nothing)
        path isa AbstractString && !isempty(path) ||
            error("kappa_mode=:mu0_surface requires :kappa_surface_path")
        KappaSurfaceLookup.load_surface(String(path))
    else
        nothing
    end
    for value in (first(values), last(values))
        if SliceSweep.sweep_parameter(cfg) == :rho
            rho = Float64(value)
            t1 = cfg[:sweep_mode] == :vary_t2 ? Float64(cfg[:t1_fixed]) :
                Float64(cfg[:t2_fixed]) / rho
            delta = Float64(cfg[:Delta])
        else
            t1 = Float64(cfg[:t1_fixed])
            rho = Float64(cfg[:t2_fixed]) / t1
            delta = Float64(value)
        end
        SliceSweep.kappas_for_parameters(cfg, rho, delta, t1; surface=surface)
    end
    return cfg
end

function make_context(cfg)
    sequences, slopes, phasons = DynamicSequences.load_sequences_from_bson(String(cfg[:sequence_bson_path]))
    _, sequence, gamma, phason = DynamicSequences.select_sequence(sequences, slopes, phasons;
        target_slope=isnothing(cfg[:target_slope]) ? nothing : Float64(cfg[:target_slope]), slope_tolerance=Float64(cfg[:slope_tolerance]),
        target_phason=isnothing(cfg[:target_phason]) ? nothing : Float64(cfg[:target_phason]), phason_tolerance=Float64(cfg[:phason_tolerance]),
        selection_mode=cfg[:sequence_selection_mode])
    isfinite(gamma) && 0 <= gamma <= 1 || error("selected sequence slope must be in [0, 1]")
    isfinite(phason) || error("selected phason must be finite")
    length(sequence) >= cfg[:N] || error("selected sequence is shorter than N")
    all(index -> index in (1, 2), sequence[1:cfg[:N]]) || error("sequence entries must be 1 or 2")
    surface = if get(cfg, :kappa_mode, :fixed) == :mu0_surface
        KappaSurfaceLookup.load_surface(String(cfg[:kappa_surface_path]))
    else
        nothing
    end
    if surface !== nothing
        surface.N == cfg[:N] ||
            error("Kappa surface N=$(surface.N) does not match configured N=$(cfg[:N])")
        isapprox(gamma, surface.sequence_slope; rtol=0.0, atol=1e-10) ||
            error("Selected sequence slope does not match the mu=0 kappa surface")
        isapprox(phason, surface.sequence_phason; rtol=0.0, atol=1e-10) ||
            error("Selected sequence phason does not match the mu=0 kappa surface")
        println("Loaded mu=0 kappa surface with $(surface.repaired_nodes) near-zero samples replaced using positive_3")
    end
    x0s = cfg[:x0_count] == 1 ? [Float64(cfg[:N] / 2)] :
        collect(range(cfg[:N] / 2 - cfg[:x0_alpha] * cfg[:N],
                      cfg[:N] / 2 + cfg[:x0_alpha] * cfg[:N]; length=cfg[:x0_count]))
    return (sequence=sequence, gamma=gamma, phason=phason, x0s=x0s,
            fixed_mu_critical=SliceSweep.fixed_mu_critical(cfg, gamma), kappa_surface=surface)
end

function evaluate_point(value::Float64, u::Float64, cfg, ctx)
    params = SliceSweep.physical_parameters(value, cfg, ctx.gamma, ctx.fixed_mu_critical)
    isfinite(params.mu_critical) && params.mu_critical > 0 || error("mu_critical must be finite and positive")
    mu = u * params.mu_critical
    kappas = SliceSweep.kappas_for_parameters(cfg, params.rho, params.Delta, params.t1;
        surface=ctx.kappa_surface)
    result = DynamicPhysics.evaluate_specloc_point(Int(cfg[:N]), [params.t1, params.t2], mu,
        params.Delta, ctx.sequence, ctx.x0s, kappas;
        calc_invariant=get(cfg, :calc_invariant, true), calc_lowest_evals=get(cfg, :calc_lowest_evals, true),
        n_lowest_evals=Int(cfg[:n_lowest_evals]),
        kk_tol=cfg[:kk_tol], kk_maxiter=Int(cfg[:kk_maxiter]),
        topological_threshold=Float64(cfg[:topological_threshold]), topological_fraction=Float64(cfg[:topological_fraction]))
    result.phase_label in (0, 1) || error("classifier must return phase 0 or 1")
    return merge((sweep_parameter=String(SliceSweep.sweep_parameter(cfg)), sweep_value=value,
        rho=params.rho, Delta=params.Delta, t1=params.t1, t2=params.t2, mu_critical=params.mu_critical,
        u=u, mu=mu, kappa_mode=String(cfg[:kappa_mode]), kappa_values=join(kappas, ";")), result)
end

function write_rows(path, rows, columns)
    frame = isempty(rows) ? DataFrame([name => Any[] for name in columns]) : DataFrame(rows)
    CSV.write(path, frame)
end

function check_stop(stop_files)
    any(isfile, stop_files) && throw(SearchStop("stop_requested"))
end

function create_run_root(output_root, run_name)
    timestamp = Dates.format(now(), "yy-mm-dd-HH-MM-SS")
    raw_job_id = get(ENV, "SLURM_JOB_ID", "local")
    job_id = occursin(r"^\d+$", raw_job_id) ? raw_job_id : "local"
    base = joinpath(output_root, "$(run_name)_$(timestamp)_$(job_id)")
    candidate = base
    suffix = 1
    while true
        try
            mkdir(candidate)
            return candidate
        catch error
            ispath(candidate) || rethrow(error)
            candidate = "$(base)_$(suffix)"
            suffix += 1
        end
    end
end

function scan_slice(value, execution_id, cfg, ctx, predictions, exclusions, total,
                    storage_total, stop_files, run_root; kind="frontier", progress_context="",
                    spectral_seed_points=Float64[])
    directory = joinpath(run_root, "slices", @sprintf("slice_%04d", execution_id))
    get(cfg, :save_point_data, true) && mkpath(directory)
    params = SliceSweep.physical_parameters(value, cfg, ctx.gamma, ctx.fixed_mu_critical)
    isfinite(params.mu_critical) && params.mu_critical > 0 || error("mu_critical must be finite and positive")
    baseline_target = cfg[:u_baseline_points]
    scale_parameter = get(cfg, :u_baseline_scale_parameter, nothing)
    if scale_parameter !== nothing
        scale_value = scale_parameter == :Delta ? params.Delta : params.rho
        reference = scale_parameter == :Delta ? cfg[:Delta_start] : cfg[:rho_start]
        baseline_target = scaled_baseline_point_count(baseline_target, scale_parameter,
            scale_value, reference, cfg[:u_baseline_scale_factor])
    end
    baseline_count = baseline_point_count(cfg[:u_range], baseline_target, params.mu_critical,
        get(cfg, :mu_baseline_spacing_max, nothing))
    plan = plan_grid(cfg[:u_range], baseline_count, exclusions, cfg[:audit_points_per_interval])
    skip_mu0_localizer = get(cfg, :skip_mu0_localizer, true)
    if skip_mu0_localizer
        filter!(point -> point != 0.0, plan.points)
    end
    samples = Dict{Float64,NamedTuple}()
    observations = NamedTuple[]
    fallback = ""
    active_exclusions = plan.exclusions
    started = time()
    storage_seconds = 0.0
    slice_result = nothing
    prediction_count = get(cfg, :u_refine_points_per_prediction, 0)
    predicted_points = Float64[]
    for prediction in predictions
        prediction_count == 0 && continue
        lower = max(cfg[:u_range][1], prediction.u - prediction.band_half_width)
        upper = min(cfg[:u_range][2], prediction.u + prediction.band_half_width)
        append!(predicted_points, range(lower, upper; length=prediction_count))
    end
    filter!(point ->
        (!skip_mu0_localizer || point != 0.0) &&
        !any(interval -> interval[1] < point < interval[2], active_exclusions),
        predicted_points)
    requested_seed_points = sort!(unique!(Float64[
        point for point in spectral_seed_points
        if isfinite(point) && cfg[:u_range][1] <= point <= cfg[:u_range][2] &&
            (!skip_mu0_localizer || point != 0.0)
    ]))
    seed_points = filter(point ->
        !any(interval -> interval[1] < point < interval[2], active_exclusions),
        requested_seed_points)
    prediction_rows = [(execution_id=execution_id, sweep_value=value, track_id=p.track_id, u=p.u,
        mu=p.u * params.mu_critical, phase_lo=p.orientation[1], phase_hi=p.orientation[2],
        band_half_width=p.band_half_width, confidence=p.confidence,
        source_last_seen=p.source_last_seen, source_history_length=p.source_history_length) for p in predictions]
    exclusion_rows = [(execution_id=execution_id, sweep_value=value, u_lo=interval[1], u_hi=interval[2],
        mu_lo=interval[1] * params.mu_critical, mu_hi=interval[2] * params.mu_critical) for interval in plan.exclusions]
    planned_progress_points = length(plan.points) + length(predicted_points) + length(seed_points)
    log_interval = progress_log_interval(planned_progress_points,
        get(cfg, :progress_log_every_points, nothing))
    context = isempty(progress_context) ? "" : " $progress_context"
    quiet_scan_logs = get(cfg, :quiet_scan_logs, false)
    if !quiet_scan_logs
        DynamicIO.logmsg("$kind scan started:$context execution_id=$execution_id " *
            "$(SliceSweep.sweep_parameter(cfg))=$value, baseline_points=$(length(plan.points)), " *
            "predicted_points=$(length(predicted_points)), planned_points=$planned_progress_points, " *
            "exclusions=$(length(active_exclusions)), workers=$(min(Int(cfg[:n_eval_workers]), Threads.nthreads()))")
    end

    function evaluate_many(points, stage; force=false)
        remaining = sort!(unique!(Float64[point for point in points if force || !haskey(samples, point)]))
        skip_mu0_localizer && filter!(point -> point != 0.0, remaining)
        workers = min(Int(cfg[:n_eval_workers]), Threads.nthreads())
        for offset in 1:workers:length(remaining)
            check_stop(stop_files)
            batch = remaining[offset:min(offset + workers - 1, end)]
            capacity = min(Int(cfg[:max_points_per_slice]) - length(observations), Int(cfg[:max_total_points]) - total[])
            capacity > 0 || throw(SearchStop("point_budget"))
            batch = batch[1:min(length(batch), capacity)]
            jobs = [Threads.@spawn try
                (result=evaluate_point(value, point, cfg, ctx), error=nothing)
            catch err
                (result=nothing, error=err)
            end for point in batch]
            failure = nothing
            for job in jobs
                outcome = fetch(job)
                if outcome.error === nothing
                    point_stage = stage == "planned" && any(interval -> interval[1] < outcome.result.u < interval[2], active_exclusions) ? "audit" : stage
                    row = merge(outcome.result, (execution_id=execution_id, stage=point_stage))
                    push!(observations, row)
                    total[] += 1
                    if haskey(samples, row.u) && samples[row.u].phase_label != row.phase_label
                        failure = SearchStop("inconsistent_measurement")
                    else
                        samples[row.u] = row
                    end
                    if !quiet_scan_logs &&
                       length(observations) % log_interval == 0
                        planned_points_completed = count(
                            observation -> observation.stage in ("planned", "audit"), observations)
                        progress = 100 * min(planned_points_completed, planned_progress_points) /
                            max(planned_progress_points, 1)
                        elapsed = max(time() - started, eps())
                        rate = planned_points_completed / elapsed
                        remaining_planned_points = max(planned_progress_points - planned_points_completed, 0)
                        eta = point_stage in ("planned", "audit") && rate > 0 ?
                            remaining_planned_points / rate : nothing
                        eta_text = eta === nothing ? "n/a" : string(round(eta; digits=1))
                        DynamicIO.logmsg("$kind scan progress:$context execution_id=$execution_id " *
                            "stage=$point_stage planned_points=$planned_points_completed/$planned_progress_points " *
                            "total_evaluations=$(length(observations)) " *
                            "($(round(progress; digits=1))%), elapsed_s=$(round(elapsed; digits=1)), " *
                            "rate_points_s=$(round(rate; digits=1)), planned_points_eta_s=$eta_text")
                    end
                else
                    failure = outcome.error
                end
            end
            failure === nothing || throw(failure)
            length(batch) < min(workers, length(remaining) - offset + 1) && throw(SearchStop("point_budget"))
        end
    end

    function coarse_transitions()
        ordered = sort!(collect(values(samples)); by=point -> point.u)
        return [(left, right) for (left, right) in zip(ordered[1:end-1], ordered[2:end]) if
            left.phase_label != right.phase_label && !any(interval -> left.u < interval[2] && right.u > interval[1], active_exclusions)]
    end

    try
        audit_points = [point for point in plan.points if any(interval -> interval[1] <= point <= interval[2], active_exclusions)]
        for point in audit_points
            evaluate_many([point], "planned")
            if samples[point].phase_label == 1
                fallback = "audit_phase_1"
                break
            end
        end
        if !isempty(fallback)
            active_exclusions = Tuple{Float64,Float64}[]
            fallback_points = plan_grid(cfg[:u_range], baseline_count, [], 0).points
            skip_mu0_localizer && filter!(point -> point != 0.0, fallback_points)
            evaluate_many(fallback_points, "fallback_baseline"; force=true)
            evaluate_many(predicted_points, "planned")
            evaluate_many(requested_seed_points, "spectral_seed")
        else
            evaluate_many(plan.points, "planned")
            evaluate_many(predicted_points, "planned")
            evaluate_many(seed_points, "spectral_seed")
        end
        if !isempty(active_exclusions)
            coarse = coarse_transitions()
            for (lower, upper) in active_exclusions
                left_predictions = filter(p -> p.confidence && p.orientation == (1, 0) && p.u <= lower, predictions)
                right_predictions = filter(p -> p.confidence && p.orientation == (0, 1) && p.u >= upper, predictions)
                left_prediction = isempty(left_predictions) ? nothing : left_predictions[argmax(p.u for p in left_predictions)]
                right_prediction = isempty(right_predictions) ? nothing : right_predictions[argmin(p.u for p in right_predictions)]
                left_ok = any(pair -> pair[1].phase_label == 1 && pair[2].phase_label == 0 &&
                    left_prediction !== nothing && pair[1].u >= left_prediction.u - left_prediction.band_half_width &&
                    pair[2].u <= left_prediction.u + left_prediction.band_half_width, coarse)
                right_ok = any(pair -> pair[1].phase_label == 0 && pair[2].phase_label == 1 &&
                    right_prediction !== nothing && pair[1].u >= right_prediction.u - right_prediction.band_half_width &&
                    pair[2].u <= right_prediction.u + right_prediction.band_half_width, coarse)
                if !(left_ok && right_ok)
                    fallback = "boundary_confirmation_failed"
                    break
                end
            end
            if !isempty(fallback)
                active_exclusions = Tuple{Float64,Float64}[]
                fallback_points = plan_grid(cfg[:u_range], baseline_count, [], 0).points
                skip_mu0_localizer && filter!(point -> point != 0.0, fallback_points)
                evaluate_many(fallback_points, "fallback_baseline"; force=true)
            end
        end
        transitions = NamedTuple[]
        for (left, right) in coarse_transitions()
            iterations = 0
            while right.u - left.u > cfg[:transition_u_tol] && iterations < cfg[:transition_max_refine_iters]
                midpoint = left.u + (right.u - left.u) / 2
                midpoint == left.u || midpoint == right.u ? break : nothing
                evaluate_many([midpoint], "transition_refinement")
                middle = samples[midpoint]
                if middle.phase_label == left.phase_label
                    left = middle
                else
                    right = middle
                end
                iterations += 1
            end
            center = (left.u + right.u) / 2
            push!(transitions, (u=center, u_lo=left.u, u_hi=right.u, mu=center * params.mu_critical,
                mu_lo=left.mu, mu_hi=right.mu, phase_lo=left.phase_label, phase_hi=right.phase_label,
                gap_min=min(left.gap_min, right.gap_min), refinement_iters=iterations,
                converged=right.u-left.u <= cfg[:transition_u_tol]))
        end
        ordered = sort!(collect(values(samples)); by=point -> point.u)
        gap_count = count_trivial_gaps(ordered)
        slice_result = (execution_id=execution_id, kind=kind, sweep_value=value, rho=params.rho, Delta=params.Delta,
            sweep_parameter=String(SliceSweep.sweep_parameter(cfg)), mu_critical=params.mu_critical,
            mu_min=cfg[:u_range][1] * params.mu_critical, mu_max=cfg[:u_range][2] * params.mu_critical,
            kappa_mode=String(cfg[:kappa_mode]),
            kappa_values=join(SliceSweep.kappas_for_parameters(cfg, params.rho, params.Delta,
                params.t1; surface=ctx.kappa_surface), ";"),
            gap_count=gap_count, transitions=transitions, n_points=length(observations),
            first_sample_mu=first(ordered).mu, first_sample_phase=first(ordered).phase_label,
            last_sample_mu=last(ordered).mu, last_sample_phase=last(ordered).phase_label,
            n_baseline=length(plan.points), n_predictions=length(predictions),
            n_spectral_seed_points=count(row -> row.stage == "spectral_seed", observations),
            n_exclusions=length(active_exclusions), fallback=fallback, elapsed_seconds=time()-started)
        slice_result = merge(slice_result,
            (mu0_localizer_skipped=skip_mu0_localizer,))
    finally
        storage_started = time()
        if get(cfg, :save_point_data, true)
            save_slice_data(directory, get(cfg, :storage_mode, :verbose),
                get(cfg, :calc_lowest_evals, true), observations, prediction_rows, exclusion_rows, fallback)
        end
        storage_seconds = time() - storage_started
        storage_total[] += storage_seconds
    end
    slice_result === nothing && error("Slice completed without producing a result")
    if !quiet_scan_logs
        DynamicIO.logmsg("$kind scan complete:$context execution_id=$execution_id " *
            "$(SliceSweep.sweep_parameter(cfg))=$value, gaps=$(slice_result.gap_count), " *
            "transitions=$(length(slice_result.transitions)), points=$(slice_result.n_points), " *
            "baseline_points=$(slice_result.n_baseline), predictions=$(slice_result.n_predictions), " *
            "spectral_seed_points=$(slice_result.n_spectral_seed_points), " *
            "exclusions=$(slice_result.n_exclusions), fallback=$(isempty(slice_result.fallback) ? "none" : slice_result.fallback), " *
            "wall_s=$(round(time() - started; digits=1)), storage_s=$(round(storage_seconds; digits=1))")
    end
    return merge(slice_result, (storage_seconds=storage_seconds, wall_seconds=time()-started))
end

function save_run(run_root, cfg, ctx, results, boundary_rows, tracks, onsets, pending, total, extra, status, config_path)
    save_started = time()
    summaries = [merge((sequence_index=index,), NamedTuple{Tuple(filter(!=(:transitions), collect(keys(row))))}(
        Tuple(getproperty(row, key) for key in keys(row) if key != :transitions)), (n_transitions=length(row.transitions),)) for (index, row) in enumerate(results)]
    onset_brackets = vcat(onsets, pending)
    metadata = (config=cfg, config_path=config_path, run_root=run_root, stop_reason=status,
        timestamp=string(now()), total_points=total, extra_slices=extra, sweep_parameter=SliceSweep.sweep_parameter(cfg),
        results=results, boundaries=boundary_rows, tracks=tracks, onset_brackets=onsets, pending_brackets=pending,
        gamma=ctx.gamma, phason=ctx.phason, julia_threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
        provenance="Point rows are actual evaluations; boundaries are brackets of measured samples. Exclusions are provisional, and equal gap counts do not exclude onsets.")
    if get(cfg, :storage_mode, :verbose) == :verbose
        write_rows(joinpath(run_root, "slice_summary.csv"), summaries,
            [:sequence_index, :execution_id, :sweep_value, :gap_count,
             :mu0_localizer_skipped])
        write_rows(joinpath(run_root, "transition_boundaries.csv"), boundary_rows, [:sequence_index, :execution_id, :track_id, :u, :mu])
        write_rows(joinpath(run_root, "onset_brackets.csv"), onset_brackets,
            [:sweep_parameter, :value_lo, :value_hi, :gap_count_lo, :gap_count_hi, :status])
        JLD2.jldsave(joinpath(run_root, "run_checkpoint.jld2"); metadata...)
        JLD2.jldsave(joinpath(run_root, "run_summary.jld2"); metadata...)
    else
        snapshot_path = joinpath(run_root, status == "in_progress" ? "run_checkpoint.jld2" : "run_summary.jld2")
        save_run_snapshot(snapshot_path, metadata, summaries, boundary_rows, onset_brackets)
    end
    return time() - save_started
end

function bracket_row(left, right, parameter, status)
    lower, upper = left.sweep_value <= right.sweep_value ? (left, right) : (right, left)
    return (sweep_parameter=String(parameter), value_lo=lower.sweep_value, value_hi=upper.sweep_value,
        gap_count_lo=lower.gap_count, gap_count_hi=upper.gap_count, status=status,
        execution_id_lo=lower.execution_id, execution_id_hi=upper.execution_id)
end

function run_search(cfg::Dict{Symbol,Any}; config_path="")
    validate_config(cfg)
    BLAS.set_num_threads(Int(cfg[:blas_threads]))
    ctx = make_context(cfg)
    mkpath(String(cfg[:output_root]))
    run_root = create_run_root(String(cfg[:output_root]), String(cfg[:run_name]))
    write_array_metadata(run_root, cfg)
    pointer = String(cfg[:run_root_pointer_file])
    mkpath(dirname(pointer))
    open(pointer, "w") do io
        println(io, run_root)
    end
    stop_files = [joinpath(run_root, "STOP_REQUESTED"), String(cfg[:global_stop_file])]
    parameter = SliceSweep.sweep_parameter(cfg)
    tolerance = Float64(cfg[parameter == :rho ? :rho_onset_tol : :Delta_onset_tol])
    budget = Int(cfg[parameter == :rho ? :rho_onset_max_extra_slices : :Delta_onset_max_extra_slices])
    onset_log_interval = max(1, cld(max(budget, 1), 100))
    tracks = EdgeTrack[]
    results, boundaries, onsets, pending = NamedTuple[], NamedTuple[], NamedTuple[], NamedTuple[]
    total, extra, execution_id = Ref(0), 0, 0
    storage_seconds = Ref(0.0)
    run_started = time()
    status = "completed"
    previous = nothing
    latest_ids = Int[]
    buffered = NamedTuple[]
    queue = Tuple{NamedTuple,NamedTuple}[]

    function replay!(row)
        sequence_index = length(results) + 1
        predictions = predict_edges(tracks, row.sweep_value, sequence_index, cfg[:u_range], cfg)
        ids = update_tracks!(tracks, row.transitions, row.sweep_value, sequence_index, cfg[:u_range], cfg; predictions=predictions)
        push!(results, row)
        for (index, transition) in enumerate(row.transitions)
            push!(boundaries, merge((sequence_index=sequence_index, execution_id=row.execution_id,
                sweep_parameter=row.sweep_parameter, sweep_value=row.sweep_value, rho=row.rho,
                Delta=row.Delta, track_id=ids[index], transition_index=index), transition))
        end
        return ids
    end

    try
        planned_values = SliceSweep.sweep_grid(cfg)
        DynamicIO.logmsg("sweep started: parameter=$parameter, frontier_values=$(length(planned_values)), " *
            "range=$(first(planned_values))..$(last(planned_values)), onset_tolerance=$tolerance, " *
            "onset_probe_budget=$budget, mu_baseline_spacing_max=$(get(cfg, :mu_baseline_spacing_max, nothing)), " *
            "transition_u_tol=$(cfg[:transition_u_tol])")
        for (planned_index, value) in enumerate(planned_values)
            check_stop(stop_files)
            execution_id += 1
            frontier_started = time()
            extra_before_frontier = extra
            frontier_context = "frontier=$planned_index/$(length(planned_values))"
            predictions = predict_edges(tracks, value, length(results) + 1, cfg[:u_range], cfg)
            exclusions = previous !== nothing && cfg[:skip_trivial_interiors] ?
                predicted_exclusions(predictions, previous.transitions, latest_ids, cfg, cfg[:u_range]) : []
            previous_gap_count = previous === nothing ? "none" : string(previous.gap_count)
            DynamicIO.logmsg("frontier started: $frontier_context execution_id=$execution_id " *
                "$parameter=$value, previous_gaps=$previous_gap_count, predictions=$(length(predictions)), " *
                "onset_probes_so_far=$extra/$budget")
            endpoint = scan_slice(value, execution_id, cfg, ctx, predictions, exclusions, total,
                storage_seconds, stop_files, run_root; progress_context=frontier_context)
            empty!(buffered)
            push!(buffered, endpoint)
            empty!(queue)
            if previous !== nothing && previous.gap_count != endpoint.gap_count
                push!(queue, (previous, endpoint))
                DynamicIO.logmsg("onset bracket detected: values=$(previous.sweep_value)..$(endpoint.sweep_value), " *
                    "gap_count_change=$(previous.gap_count)->$(endpoint.gap_count), " *
                    "width=$(abs(endpoint.sweep_value - previous.sweep_value)), tolerance=$tolerance")
            end
            while !isempty(queue)
                check_stop(stop_files)
                left, right = first(queue)
                bracket_width = abs(right.sweep_value - left.sweep_value)
                gap_count_change = abs(right.gap_count - left.gap_count)
                if bracket_width <= tolerance && gap_count_change == 1
                    push!(onsets, bracket_row(left, right, parameter, "resolved"))
                    DynamicIO.logmsg("onset bracket resolved: width=$bracket_width, tolerance=$tolerance, " *
                        "gap_count_change=$gap_count_change, resolved=$(length(onsets))")
                    popfirst!(queue)
                    continue
                end
                extra < budget || throw(SearchStop("onset_refinement_limit"))
                midpoint = left.sweep_value + (right.sweep_value - left.sweep_value) / 2
                midpoint != left.sweep_value && midpoint != right.sweep_value || throw(SearchStop("onset_refinement_limit"))
                execution_id += 1
                probe_index = extra + 1
                probe_started = time()
                DynamicIO.logmsg("onset probe started: probe=$probe_index/$budget execution_id=$execution_id " *
                    "$parameter=$midpoint, bracket=$(left.sweep_value)..$(right.sweep_value), " *
                    "width=$bracket_width, endpoint_gaps=$(left.gap_count)->$(right.gap_count), " *
                    "unresolved_before=$(length(queue))")
                probe_predictions = predict_edges(tracks, midpoint, length(results) + 1, cfg[:u_range], cfg)
                probe_exclusions = cfg[:skip_trivial_interiors] ?
                    predicted_exclusions(probe_predictions, previous.transitions, latest_ids, cfg, cfg[:u_range]) : []
                probe = scan_slice(midpoint, execution_id, cfg, ctx, probe_predictions,
                    probe_exclusions, total, storage_seconds, stop_files, run_root;
                    kind="onset_probe", progress_context="probe=$probe_index/$budget")
                extra += 1
                push!(buffered, probe)
                popfirst!(queue)
                left_changed = left.gap_count != probe.gap_count
                right_changed = probe.gap_count != right.gap_count
                left_changed && push!(queue, (left, probe))
                right_changed && push!(queue, (probe, right))
                widest_summary = if isempty(queue)
                    "none"
                else
                    widths = [abs(upper.sweep_value - lower.sweep_value) for (lower, upper) in queue]
                    widest_index = argmax(widths)
                    lower, upper = queue[widest_index]
                    "values=$(lower.sweep_value)..$(upper.sweep_value), " *
                        "gaps=$(lower.gap_count)->$(upper.gap_count), width=$(widths[widest_index])"
                end
                DynamicIO.logmsg("onset probe complete: probe=$probe_index/$budget execution_id=$execution_id " *
                    "$parameter=$midpoint, gaps=$(probe.gap_count), points=$(probe.n_points), " *
                    "branches_added=$(Int(left_changed) + Int(right_changed)), unresolved=$(length(queue)), " *
                    "widest_unresolved=[$widest_summary], elapsed_s=$(round(time() - probe_started; digits=1))")
                if extra % onset_log_interval == 0 || isempty(queue) || extra == budget
                    if isempty(queue)
                        bracket_status = "no unresolved brackets"
                    else
                        widths = [abs(upper.sweep_value - lower.sweep_value) for (lower, upper) in queue]
                        widest_index = argmax(widths)
                        lower, upper = queue[widest_index]
                        widest_width = widths[widest_index]
                        bracket_status = "unresolved=$(length(queue)), widest_width=$widest_width, " *
                            "width/tolerance=$(round(widest_width / tolerance; digits=3)), " *
                            "widest_gap_count_change=$(abs(upper.gap_count - lower.gap_count))"
                    end
                    DynamicIO.logmsg("onset refinement probes=$extra/$budget " *
                        "($(round(100 * extra / max(budget, 1); digits=1))%), " *
                        "resolved=$(length(onsets)), $bracket_status")
                end
            end
            sort!(buffered; by=row -> SliceSweep.sweep_progress(row.sweep_value, cfg))
            for row in buffered
                latest_ids = replay!(row)
            end
            previous = endpoint
            empty!(buffered)
            storage_seconds[] += save_run(run_root, cfg, ctx, results, boundaries, tracks, onsets,
                pending, total[], extra, "in_progress", config_path)
            DynamicIO.logmsg("frontier checkpoint saved: $frontier_context execution_id=$execution_id " *
                "$parameter=$value, gaps=$(endpoint.gap_count), transitions=$(length(endpoint.transitions)), " *
                "onset_probes_added=$(extra - extra_before_frontier), onset_probes_total=$extra/$budget, " *
                "completed_frontiers=$planned_index/$(length(planned_values)), total_points=$(total[]), " *
                "frontier_wall_s=$(round(time() - frontier_started; digits=1)), " *
                "storage_total_s=$(round(storage_seconds[]; digits=1))")
        end
    catch err
        if err isa SearchStop
            status = err.reason
        elseif err isa InterruptException
            status = "interrupt"
        else
            status = "error: " * sprint(showerror, err)
        end
        append!(pending, [bracket_row(left, right, parameter, "pending") for (left, right) in queue])
        if !isempty(queue)
            widths = [abs(right.sweep_value - left.sweep_value) for (left, right) in queue]
            widest_index = argmax(widths)
            left, right = queue[widest_index]
            widest_width = widths[widest_index]
            DynamicIO.logmsg("onset refinement stopped ($status): probes=$extra/$budget, " *
                "unresolved=$(length(queue)), widest_width=$widest_width, " *
                "width/tolerance=$(round(widest_width / tolerance; digits=3)), " *
                "widest_gap_count_change=$(abs(right.gap_count - left.gap_count))")
        end
        sort!(buffered; by=row -> SliceSweep.sweep_progress(row.sweep_value, cfg))
        for row in buffered
            replay!(row)
        end
        err isa SearchStop || err isa InterruptException || rethrow()
    end
    storage_seconds[] += save_run(run_root, cfg, ctx, results, boundaries, tracks, onsets,
        pending, total[], extra, status, config_path)
    return (run_root=run_root, stop_reason=status, results=results, boundaries=boundaries,
        tracks=tracks, onsets=onsets, pending=pending, total_points=total[], extra_slices=extra,
        storage_seconds=storage_seconds[], wall_seconds=time()-run_started)
end

function main(args=ARGS)
    Base.exit_on_sigint(false)
    length(args) <= 1 || error("Usage: julia --project=boundary_search boundary_search/master.jl [config.jl]")
    config_path = isempty(args) ? joinpath(ROOT, "config", "default_config.jl") : abspath(only(args))
    cfg = DynamicIO.read_config(config_path)
    mkpath(String(cfg[:output_root]))
    result = run_search(cfg; config_path=config_path)
    DynamicIO.logmsg("Finished: $(result.stop_reason), output=$(result.run_root), wall=$(round(result.wall_seconds; digits=2))s, storage=$(round(result.storage_seconds; digits=2))s")
    return result
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    BoundarySearch.main()
end