module ForwardDeltaSearchCore

using CSV
using DataFrames
using LinearAlgebra
using Statistics

using ..BoundarySearch
using ..HybridSpectralGuide

export validate_config, forward_delta_grid, candidate_seed_points,
    align_transition_sets, run_search

function validate_config(cfg::Dict{Symbol,Any})
    for key in (:rho, :Delta_min, :Delta_max)
        value = cfg[key]
        value isa Real && isfinite(value) && value > 0 ||
            error("$key must be finite and positive")
    end
    cfg[:Delta_min] < cfg[:Delta_max] ||
        error("Delta_min must be smaller than Delta_max; Delta=0 is reference-only")
    cfg[:Delta_seed_count] isa Integer && cfg[:Delta_seed_count] >= 2 ||
        error("Delta_seed_count must be an integer of at least two")
    cfg[:Delta_spacing_mode] in (:linear, :log) ||
        error("Delta_spacing_mode must be :linear or :log")
    cfg[:seed_window_factor] isa Real && isfinite(cfg[:seed_window_factor]) &&
        cfg[:seed_window_factor] >= 0 ||
        error("seed_window_factor must be finite and nonnegative")
    cfg[:seed_min_window] isa Real && isfinite(cfg[:seed_min_window]) &&
        cfg[:seed_min_window] >= 0 ||
        error("seed_min_window must be finite and nonnegative")
    cfg[:seed_points_per_window] isa Integer &&
        cfg[:seed_points_per_window] >= 3 &&
        isodd(cfg[:seed_points_per_window]) ||
        error("seed_points_per_window must be odd and at least three")
    cfg[:reference_stride] isa Integer && cfg[:reference_stride] >= 0 ||
        error("reference_stride must be a nonnegative integer")
    cfg[:reference_u_baseline_points] isa Integer &&
        cfg[:reference_u_baseline_points] >= 3 ||
        error("reference_u_baseline_points must be at least three")
    spacing = cfg[:reference_mu_spacing_max]
    spacing === nothing ||
        (spacing isa Real && isfinite(spacing) && spacing > 0) ||
        error("reference_mu_spacing_max must be nothing or finite and positive")
    cfg[:onset_probe_budget] isa Integer && cfg[:onset_probe_budget] >= 0 ||
        error("onset_probe_budget must be a nonnegative integer")
    cfg[:onset_delta_tol] isa Real && isfinite(cfg[:onset_delta_tol]) &&
        cfg[:onset_delta_tol] > 0 ||
        error("onset_delta_tol must be finite and positive")
    cfg[:reference_match_tolerance_mu] isa Real &&
        isfinite(cfg[:reference_match_tolerance_mu]) &&
        cfg[:reference_match_tolerance_mu] > 0 ||
        error("reference_match_tolerance_mu must be finite and positive")
    cfg[:n_eval_workers] isa Integer && cfg[:n_eval_workers] > 0 ||
        error("n_eval_workers must be a positive integer")
    return cfg
end

function forward_delta_grid(cfg::Dict{Symbol,Any})
    validate_config(cfg)
    lo, hi = Float64(cfg[:Delta_min]), Float64(cfg[:Delta_max])
    count = Int(cfg[:Delta_seed_count])
    grid = cfg[:Delta_spacing_mode] == :log ?
        exp.(range(log(lo), log(hi); length=count)) :
        collect(range(lo, hi; length=count))
    grid[1], grid[end] = lo, hi
    return unique!(Float64.(grid))
end

function candidate_seed_points(eigenvalues, mu_critical::Real, delta::Real,
                               u_bounds; window_factor::Real,
                               minimum_window::Real, points_per_window::Integer)
    isfinite(mu_critical) && mu_critical > 0 ||
        throw(ArgumentError("mu_critical must be finite and positive"))
    isfinite(delta) && delta > 0 ||
        throw(ArgumentError("Delta must be finite and positive"))
    isfinite(window_factor) && window_factor >= 0 ||
        throw(ArgumentError("window_factor must be finite and nonnegative"))
    isfinite(minimum_window) && minimum_window >= 0 ||
        throw(ArgumentError("minimum_window must be finite and nonnegative"))
    points_per_window >= 3 && isodd(points_per_window) ||
        throw(ArgumentError("points_per_window must be odd and at least three"))
    length(u_bounds) == 2 && u_bounds[1] < u_bounds[2] ||
        throw(ArgumentError("u_bounds must be finite and increasing"))
    all(isfinite, u_bounds) ||
        throw(ArgumentError("u_bounds must be finite and increasing"))

    lower_mu, upper_mu = Float64.(u_bounds) .* Float64(mu_critical)
    radius = max(Float64(minimum_window), Float64(window_factor) * Float64(delta))
    points = Float64[]
    for candidate in eigenvalues
        center = Float64(candidate)
        lower_mu <= center <= upper_mu || continue
        for mu in range(center - radius, center + radius;
                        length=points_per_window)
            lower_mu <= mu <= upper_mu && push!(points, mu / mu_critical)
        end
    end
    return sort!(unique!(points))
end

function candidate_rows(eigenvalues, mu_critical, u_bounds)
    lower_mu, upper_mu = Float64.(u_bounds) .* Float64(mu_critical)
    rows = NamedTuple[]
    for (rank, energy) in enumerate(sort(Float64.(eigenvalues)))
        lower_mu <= energy <= upper_mu || continue
        push!(rows, (candidate_rank=rank, predicted_mu=energy,
            predicted_u=energy / mu_critical))
    end
    return rows
end

function nearest_candidate_index(sorted_values, target)
    isempty(sorted_values) && return nothing
    index = searchsortedfirst(sorted_values, target)
    index == 1 && return 1
    index > length(sorted_values) && return length(sorted_values)
    return abs(sorted_values[index] - target) <
        abs(sorted_values[index - 1] - target) ? index : index - 1
end

function point_config(cfg, delta; reference=false)
    result = copy(cfg)
    result[:Delta] = Float64(delta)
    result[:Delta_start] = Float64(delta)
    result[:Delta_max] = Float64(delta)
    result[:n_Delta_slices] = 1
    if reference
        result[:u_baseline_points] = Int(cfg[:reference_u_baseline_points])
        result[:mu_baseline_spacing_max] = cfg[:reference_mu_spacing_max]
    end
    return result
end

function should_run_reference(index, count, stride)
    stride == 0 && return false
    return index == 1 || index == count || (index - 1) % stride == 0
end

function align_transition_sets(targeted, reference;
                               max_distance::Real=Inf)
    max_distance > 0 || throw(ArgumentError("max_distance must be positive"))
    n_targeted, n_reference = length(targeted), length(reference)
    matched_count = fill(-1, n_targeted + 1, n_reference + 1)
    total_error = fill(Inf, n_targeted + 1, n_reference + 1)
    action = fill(UInt8(0), n_targeted + 1, n_reference + 1)
    matched_count[1, 1], total_error[1, 1] = 0, 0.0

    function update!(i, j, count, error, next_action)
        old_count, old_error = matched_count[i + 1, j + 1],
            total_error[i + 1, j + 1]
        if count > old_count ||
           (count == old_count && error < old_error)
            matched_count[i + 1, j + 1] = count
            total_error[i + 1, j + 1] = error
            action[i + 1, j + 1] = next_action
        end
    end

    for i in 0:n_targeted, j in 0:n_reference
        count = matched_count[i + 1, j + 1]
        count < 0 && continue
        error = total_error[i + 1, j + 1]
        i < n_targeted && update!(i + 1, j, count, error, 0x01)
        j < n_reference && update!(i, j + 1, count, error, 0x02)
        if i < n_targeted && j < n_reference
            target, ref = targeted[i + 1], reference[j + 1]
            orientation = (target.phase_lo, target.phase_hi)
            orientation == (ref.phase_lo, ref.phase_hi) &&
                abs(target.mu - ref.mu) <= max_distance &&
                update!(i + 1, j + 1, count + 1,
                    error + abs(target.mu - ref.mu), 0x03)
        end
    end

    pairs = Tuple{Int,Int}[]
    i, j = n_targeted, n_reference
    while i > 0 || j > 0
        step = action[i + 1, j + 1]
        if step == 0x03
            push!(pairs, (i, j))
            i -= 1
            j -= 1
        elseif step == 0x01
            i -= 1
        elseif step == 0x02
            j -= 1
        else
            error("Could not reconstruct transition alignment")
        end
    end
    reverse!(pairs)
    targeted_matched = Set(first.(pairs))
    reference_matched = Set(last.(pairs))
    return (
        pairs=pairs,
        targeted_unmatched=setdiff(1:n_targeted, targeted_matched),
        reference_unmatched=setdiff(1:n_reference, reference_matched),
    )
end

function transition_match_rows(delta, targeted, reference, execution_id,
                               max_distance)
    alignment = align_transition_sets(targeted, reference;
        max_distance=max_distance)
    rows = NamedTuple[]
    errors = Float64[]
    for (target_index, reference_index) in alignment.pairs
        target, ref = targeted[target_index], reference[reference_index]
        signed_error = Float64(target.mu - ref.mu)
        push!(errors, abs(signed_error))
        push!(rows, (execution_id=execution_id, Delta=Float64(delta),
            match_status="matched", targeted_edge_index=target_index,
            reference_edge_index=reference_index, targeted_mu=Float64(target.mu),
            reference_mu=Float64(ref.mu), phase_lo=Int(target.phase_lo),
            phase_hi=Int(target.phase_hi), signed_error_mu=signed_error,
            absolute_error_mu=abs(signed_error)))
    end
    for target_index in alignment.targeted_unmatched
        target = targeted[target_index]
        push!(rows, (execution_id=execution_id, Delta=Float64(delta),
            match_status="targeted_only", targeted_edge_index=target_index,
            reference_edge_index=missing, targeted_mu=Float64(target.mu),
            reference_mu=missing, phase_lo=Int(target.phase_lo),
            phase_hi=Int(target.phase_hi), signed_error_mu=missing,
            absolute_error_mu=missing))
    end
    for reference_index in alignment.reference_unmatched
        ref = reference[reference_index]
        push!(rows, (execution_id=execution_id, Delta=Float64(delta),
            match_status="reference_only", targeted_edge_index=missing,
            reference_edge_index=reference_index, targeted_mu=missing,
            reference_mu=Float64(ref.mu), phase_lo=Int(ref.phase_lo),
            phase_hi=Int(ref.phase_hi), signed_error_mu=missing,
            absolute_error_mu=missing))
    end
    return rows, errors, alignment
end

function write_csv(path, rows, columns)
    frame = isempty(rows) ?
        DataFrame([column => Any[] for column in columns]) : DataFrame(rows)
    CSV.write(path, frame)
end

function output_columns()
    return (
        point=[:execution_id, :Delta, :rho, :gap_count, :n_transitions,
            :n_points, :n_baseline, :n_seed_points, :n_candidate_locations,
            :n_tracked_predictions, :fallback, :scan_role,
            :mu0_localizer_skipped],
        transition=[:execution_id, :Delta, :transition_index, :track_id,
            :mu, :mu_lo, :mu_hi, :phase_lo, :phase_hi, :converged,
            :predicted_mu, :prediction_residual_mu, :candidate_rank,
            :nearest_candidate_mu, :candidate_error_mu,
            :candidate_neighbor_gap, :candidate_error_over_neighbor_gap,
            :within_seed_window, :seed_window_radius],
        comparison=[:Delta, :frontier_index, :targeted_gap_count,
            :reference_gap_count, :gap_count_match, :targeted_transitions,
            :reference_transitions, :transition_count_difference,
            :matched_transitions, :targeted_unmatched_transitions,
            :reference_unmatched_transitions,
            :transition_match_tolerance_mu,
            :mean_matched_transition_error_mu,
            :max_matched_transition_error_mu, :targeted_points,
            :reference_points, :targeted_to_reference_point_ratio],
        transition_match=[:execution_id, :Delta, :match_status,
            :targeted_edge_index, :reference_edge_index, :targeted_mu,
            :reference_mu, :phase_lo, :phase_hi, :signed_error_mu,
            :absolute_error_mu],
        probe=[:execution_id, :Delta, :gap_count, :n_transitions, :n_points,
            :n_seed_points],
        onset=[:rho, :Delta_lo, :Delta_hi, :gap_count_lo, :gap_count_hi,
            :status, :execution_id_lo, :execution_id_hi],
    )
end

function save_results(run_root, points, transitions, comparisons,
                      transition_matches, onsets, pending, probe_rows, cfg,
                      ctx, status, total_points, wall_seconds)
    columns = output_columns()
    write_csv(joinpath(run_root, "point_summary.csv"), points, columns.point)
    write_csv(joinpath(run_root, "transition_tracks.csv"), transitions,
        columns.transition)
    write_csv(joinpath(run_root, "reference_comparison.csv"), comparisons,
        columns.comparison)
    write_csv(joinpath(run_root, "reference_transition_matches.csv"),
        transition_matches, columns.transition_match)
    write_csv(joinpath(run_root, "delta_onsets.csv"), onsets, columns.onset)
    write_csv(joinpath(run_root, "pending_delta_onsets.csv"), pending, columns.onset)
    write_csv(joinpath(run_root, "onset_probe_summary.csv"), probe_rows,
        columns.probe)
    config_rows = [(key=String(key), value=repr(value))
        for (key, value) in sort!(collect(cfg); by=pair -> String(first(pair)))]
    write_csv(joinpath(run_root, "effective_config.csv"), config_rows,
        [:key, :value])
    frontier_count = count(row -> row.scan_role == "targeted", points)
    reference_mismatches = count(row -> !row.gap_count_match, comparisons)
    open(joinpath(run_root, "run_status.txt"), "w") do io
        println(io, "status=$status")
        println(io, "rho=$(cfg[:rho])")
        println(io, "Delta_min=$(cfg[:Delta_min])")
        println(io, "Delta_max=$(cfg[:Delta_max])")
        println(io, "frontiers=$frontier_count")
        println(io, "reference_scans=$(length(comparisons))")
        println(io, "reference_gap_count_mismatches=$reference_mismatches")
        println(io, "resolved_delta_onsets=$(length(onsets))")
        println(io, "pending_delta_onsets=$(length(pending))")
        println(io, "onset_probe_scans=$(length(probe_rows))")
        println(io, "total_localizer_points=$total_points")
        println(io, "wall_seconds=$wall_seconds")
        println(io, "julia_threads=$(Threads.nthreads())")
        println(io, "blas_threads=$(BLAS.get_num_threads())")
        println(io, "kappa_mode=$(cfg[:kappa_mode])")
        println(io, "mu0_localizer_skipped=$(get(cfg, :skip_mu0_localizer, true))")
    end
end

function run_search(cfg::Dict{Symbol,Any}; progress_callback=nothing)
    validate_config(cfg)
    validation_cfg = copy(cfg)
    validation_cfg[:Delta_start] = Float64(cfg[:Delta_max])
    validation_cfg[:Delta_max] = Float64(cfg[:Delta_min])
    validation_cfg[:n_Delta_slices] = 2
    validation_cfg[:Delta_spacing_mode] = :linear
    BoundarySearch.validate_config(validation_cfg)

    ctx = BoundarySearch.make_context(cfg)
    rho = Float64(cfg[:rho])
    t1, t2 = BoundarySearch.DynamicBandwidth.tpair_from_rho(rho;
        sweep_mode=cfg[:sweep_mode], t1_fixed=Float64(cfg[:t1_fixed]),
        t2_fixed=Float64(cfg[:t2_fixed]))
    isapprox(t2 / t1, rho; rtol=1e-12, atol=1e-12) ||
        error("rho=$(cfg[:rho]) is inconsistent with t2_fixed/t1_fixed=$(t2 / t1)")
    eigenvalues = HybridSpectralGuide.normal_spectrum(
        Int(cfg[:N]), [t1, t2], ctx.sequence)
    candidates = candidate_rows(eigenvalues,
        BoundarySearch.DynamicBandwidth.mu_critical_estimate(ctx.gamma, t1, t2),
        cfg[:u_range])
    candidate_mus = Float64[candidate.predicted_mu for candidate in candidates]

    mkpath(String(cfg[:output_root]))
    run_root = BoundarySearch.create_run_root(
        String(cfg[:output_root]), String(cfg[:run_name]))
    candidate_path = joinpath(run_root, "delta_zero_candidates.csv")
    write_csv(candidate_path, candidates, [:candidate_rank, :predicted_mu,
        :predicted_u])
    pointer = String(cfg[:run_root_pointer_file])
    mkpath(dirname(pointer))
    open(pointer, "w") do io
        println(io, run_root)
    end

    stop_files = [joinpath(run_root, "STOP_REQUESTED"),
        String(cfg[:global_stop_file])]
    totals = (points=Ref(0), storage=Ref(0.0))
    delta_grid = forward_delta_grid(cfg)
    mu_critical = BoundarySearch.DynamicBandwidth.mu_critical_estimate(
        ctx.gamma, t1, t2)
    tracks = BoundarySearch.EdgeTrack[]
    previous_delta = nothing
    frontier_results = NamedTuple[]
    point_rows, transition_rows, comparisons = NamedTuple[], NamedTuple[], NamedTuple[]
    transition_matches = NamedTuple[]
    onset_rows, pending_rows = NamedTuple[], NamedTuple[]
    probe_rows = NamedTuple[]
    execution_id = 0
    started = time()
    status = "completed"
    try
        for (index, delta) in enumerate(delta_grid)
            BoundarySearch.check_stop(stop_files)
            predictions = previous_delta === nothing ? NamedTuple[] :
                BoundarySearch.predict_edges(tracks, delta, index,
                    cfg[:u_range], point_config(cfg, delta))
            seed_points = candidate_seed_points(eigenvalues, mu_critical, delta,
                cfg[:u_range]; window_factor=cfg[:seed_window_factor],
                minimum_window=cfg[:seed_min_window],
                points_per_window=cfg[:seed_points_per_window])
            execution_id += 1
            targeted = BoundarySearch.scan_slice(delta, execution_id,
                point_config(cfg, delta), ctx, predictions,
                Tuple{Float64,Float64}[], totals.points, totals.storage,
                stop_files, run_root; kind="forward_delta_targeted",
                progress_context="rho=$rho Delta=$delta",
                spectral_seed_points=seed_points)
            ids = BoundarySearch.update_tracks!(tracks, targeted.transitions,
                delta, index, cfg[:u_range], point_config(cfg, delta);
                predictions=predictions)
            predicted_by_id = Dict(prediction.track_id => prediction
                for prediction in predictions)
            radius = max(Float64(cfg[:seed_min_window]),
                Float64(cfg[:seed_window_factor]) * delta)
            append!(point_rows, [(execution_id=execution_id,
                Delta=delta, rho=rho, gap_count=targeted.gap_count,
                n_transitions=length(targeted.transitions),
                n_points=targeted.n_points, n_baseline=targeted.n_baseline,
                n_seed_points=targeted.n_spectral_seed_points,
                n_candidate_locations=length(candidates),
                n_tracked_predictions=length(predictions),
                fallback=targeted.fallback, scan_role="targeted",
                mu0_localizer_skipped=targeted.mu0_localizer_skipped)])
            for (transition_index, transition) in enumerate(targeted.transitions)
                track_id = ids[transition_index]
                prediction = get(predicted_by_id, track_id, nothing)
                candidate_index = nearest_candidate_index(candidate_mus,
                    transition.mu)
                nearest = candidate_index === nothing ? nothing :
                    candidates[candidate_index]
                candidate_gap = if candidate_index === nothing ||
                    length(candidate_mus) < 2
                    missing
                else
                    neighboring_gaps = Float64[]
                    candidate_index > 1 && push!(neighboring_gaps,
                        candidate_mus[candidate_index] -
                        candidate_mus[candidate_index - 1])
                    candidate_index < length(candidate_mus) &&
                        push!(neighboring_gaps,
                            candidate_mus[candidate_index + 1] -
                            candidate_mus[candidate_index])
                    minimum(neighboring_gaps)
                end
                candidate_error = nearest === nothing ? missing :
                    transition.mu - nearest.predicted_mu
                push!(transition_rows, (execution_id=execution_id,
                    Delta=delta, transition_index=transition_index,
                    track_id=track_id, mu=transition.mu, mu_lo=transition.mu_lo,
                    mu_hi=transition.mu_hi, phase_lo=transition.phase_lo,
                    phase_hi=transition.phase_hi, converged=transition.converged,
                    predicted_mu=prediction === nothing ? missing :
                        prediction.u * mu_critical,
                    prediction_residual_mu=prediction === nothing ? missing :
                        (transition.u - prediction.u) * mu_critical,
                    candidate_rank=nearest === nothing ? missing :
                        nearest.candidate_rank,
                    nearest_candidate_mu=nearest === nothing ? missing :
                        nearest.predicted_mu,
                    candidate_error_mu=candidate_error,
                    candidate_neighbor_gap=candidate_gap,
                    candidate_error_over_neighbor_gap=
                        candidate_gap === missing ? missing :
                        abs(candidate_error) / candidate_gap,
                    within_seed_window=nearest === nothing ? missing :
                        abs(candidate_error) <= radius,
                    seed_window_radius=radius))
            end
            push!(frontier_results, targeted)
            previous_delta = delta

            if should_run_reference(index, length(delta_grid),
                                    Int(cfg[:reference_stride]))
                execution_id += 1
                reference = BoundarySearch.scan_slice(delta, execution_id,
                    point_config(cfg, delta; reference=true), ctx,
                    NamedTuple[], Tuple{Float64,Float64}[], totals.points,
                    totals.storage, stop_files, run_root;
                    kind="forward_delta_full_reference",
                    progress_context="reference rho=$rho Delta=$delta")
                match_rows, matched_errors, alignment = transition_match_rows(
                    delta, targeted.transitions, reference.transitions,
                    execution_id, cfg[:reference_match_tolerance_mu])
                append!(transition_matches, match_rows)
                push!(comparisons, (Delta=delta, frontier_index=index,
                    targeted_gap_count=targeted.gap_count,
                    reference_gap_count=reference.gap_count,
                    gap_count_match=targeted.gap_count == reference.gap_count,
                    targeted_transitions=length(targeted.transitions),
                    reference_transitions=length(reference.transitions),
                    transition_count_difference=length(targeted.transitions) -
                        length(reference.transitions),
                    matched_transitions=length(alignment.pairs),
                    targeted_unmatched_transitions=
                        length(alignment.targeted_unmatched),
                    reference_unmatched_transitions=
                        length(alignment.reference_unmatched),
                    transition_match_tolerance_mu=
                        cfg[:reference_match_tolerance_mu],
                    mean_matched_transition_error_mu=isempty(matched_errors) ?
                        missing : mean(matched_errors),
                    max_matched_transition_error_mu=isempty(matched_errors) ?
                        missing : maximum(matched_errors),
                    targeted_points=targeted.n_points,
                    reference_points=reference.n_points,
                    targeted_to_reference_point_ratio=reference.n_points > 0 ?
                        targeted.n_points / reference.n_points : missing))
            end
            save_results(run_root, point_rows, transition_rows, comparisons,
                transition_matches, onset_rows, pending_rows, probe_rows, cfg, ctx,
                "in_progress", totals.points[], time() - started)
            progress_callback === nothing ||
                progress_callback(index, length(delta_grid), delta,
                    length(targeted.transitions))
        end

        onset_rows, pending_rows, execution_id = refine_onsets!(
            rho, frontier_results, execution_id, cfg, ctx, eigenvalues,
            totals, stop_files, run_root, probe_rows)
    catch err
        if err isa BoundarySearch.SearchStop
            status = err.reason
        elseif err isa InterruptException
            status = "interrupt"
        else
            status = "error: " * sprint(showerror, err)
        end
        save_results(run_root, point_rows, transition_rows, comparisons,
            transition_matches, onset_rows, pending_rows, probe_rows, cfg, ctx, status,
            totals.points[], time() - started)
        err isa BoundarySearch.SearchStop || err isa InterruptException || rethrow()
    end

    save_results(run_root, point_rows, transition_rows, comparisons,
        transition_matches, onset_rows, pending_rows, probe_rows, cfg, ctx, status,
        totals.points[], time() - started)
    println("Forward-Delta search $status: $(length(frontier_results)) " *
        "frontiers, $(totals.points[]) localizer points; output=$run_root")
    return (run_root=run_root, status=status, frontiers=frontier_results,
        comparisons=comparisons, onsets=onset_rows, pending=pending_rows,
        total_points=totals.points[], wall_seconds=time() - started)
end

function refine_onsets!(rho, frontier_results, execution_id, cfg, ctx,
                        eigenvalues, totals, stop_files, run_root, probe_rows)
    queue = Tuple{NamedTuple,NamedTuple}[]
    ordered = sort(frontier_results; by=result -> result.Delta)
    for (left, right) in zip(ordered[1:end-1], ordered[2:end])
        left.gap_count == right.gap_count || push!(queue, (left, right))
    end
    resolved, pending = NamedTuple[], NamedTuple[]
    probes = 0
    while !isempty(queue)
        left, right = popfirst!(queue)
        change = abs(left.gap_count - right.gap_count)
        if right.Delta - left.Delta <= cfg[:onset_delta_tol] && change == 1
            push!(resolved, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="resolved",
                execution_id_lo=left.execution_id,
                execution_id_hi=right.execution_id))
            continue
        end
        if probes >= cfg[:onset_probe_budget]
            push!(pending, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="pending",
                execution_id_lo=left.execution_id,
                execution_id_hi=right.execution_id))
            append!(pending, [(rho=Float64(rho), Delta_lo=lo.Delta,
                Delta_hi=hi.Delta, gap_count_lo=lo.gap_count,
                gap_count_hi=hi.gap_count, status="pending",
                execution_id_lo=lo.execution_id,
                execution_id_hi=hi.execution_id) for (lo, hi) in queue])
            break
        end
        midpoint = left.Delta + (right.Delta - left.Delta) / 2
        if midpoint == left.Delta || midpoint == right.Delta
            push!(pending, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="precision_limit",
                execution_id_lo=left.execution_id,
                execution_id_hi=right.execution_id))
            continue
        end
        BoundarySearch.check_stop(stop_files)
        execution_id += 1
        probes += 1
        point_cfg_at_mid = point_config(cfg, midpoint)
        seed_points = candidate_seed_points(eigenvalues,
            BoundarySearch.DynamicBandwidth.mu_critical_estimate(
                ctx.gamma, cfg[:t1_fixed], cfg[:t2_fixed]),
            midpoint, cfg[:u_range]; window_factor=cfg[:seed_window_factor],
            minimum_window=cfg[:seed_min_window],
            points_per_window=cfg[:seed_points_per_window])
        result = BoundarySearch.scan_slice(midpoint, execution_id,
            point_cfg_at_mid, ctx, NamedTuple[], Tuple{Float64,Float64}[],
            totals.points, totals.storage, stop_files, run_root;
            kind="forward_delta_onset_probe",
            progress_context="onset rho=$rho Delta=$midpoint",
            spectral_seed_points=seed_points)
        push!(probe_rows, (execution_id=execution_id, Delta=midpoint,
            gap_count=result.gap_count, n_transitions=length(result.transitions),
            n_points=result.n_points,
            n_seed_points=result.n_spectral_seed_points))
        if left.gap_count != result.gap_count
            push!(queue, (left, result))
        end
        if result.gap_count != right.gap_count
            push!(queue, (result, right))
        end
    end
    return resolved, pending, execution_id
end

end
