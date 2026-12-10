module HybridAdaptiveSearch

using CSV
using DataFrames
using LinearAlgebra
using Statistics

using ..HybridSpectralGuide
using ..BoundarySearch

export validate_config, run_search, make_delta_grid, make_rho_grid,
    plan_rho_refinement_round

const GOLDEN_RATIO = (1 + sqrt(5)) / 2
const FIBONACCI_COUNTS = (1, 1, 2, 3, 5, 8, 13, 21, 34)

function validate_config(cfg::Dict{Symbol,Any})
    get(cfg, :use_spectral_seeds, true) isa Bool ||
        error("use_spectral_seeds must be a Bool")
    for key in (:rho_range, :Delta_range)
        bounds = Float64.(cfg[key])
        length(bounds) == 2 && all(isfinite, bounds) && bounds[1] > 0 && bounds[2] > 0 ||
            error("$key must contain two finite positive endpoints")
        key == :rho_range && bounds[2] < bounds[1] && error("rho_range must increase")
        key == :Delta_range && bounds[2] > bounds[1] && error("Delta_range must decrease")
    end
    for key in (:rho_seed_count, :Delta_seed_count, :rho_max_refinement_depth,
                :max_rho_rows, :points_per_spectral_edge, :n_eval_workers)
        cfg[key] isa Integer && cfg[key] > 0 || error("$key must be a positive integer")
    end
    cfg[:delta_audit_subdivisions] isa Integer && cfg[:delta_audit_subdivisions] >= 0 ||
        error("delta_audit_subdivisions must be a nonnegative integer")
    cfg[:rho_seed_count] >= 2 || error("rho_seed_count must be at least two")
    cfg[:Delta_seed_count] >= 2 || error("Delta_seed_count must be at least two")
    cfg[:max_rho_rows] >= cfg[:rho_seed_count] ||
        error("max_rho_rows must be at least rho_seed_count")
    cfg[:points_per_spectral_edge] >= 3 && isodd(cfg[:points_per_spectral_edge]) ||
        error("points_per_spectral_edge must be an odd integer of at least three")
    cfg[:rho_min_refinement_depth] isa Integer && cfg[:rho_min_refinement_depth] >= 0 ||
        error("rho_min_refinement_depth must be a nonnegative integer")
    cfg[:delta_onset_budget] isa Integer && cfg[:delta_onset_budget] >= 0 ||
        error("delta_onset_budget must be a nonnegative integer")
    cfg[:rho_max_step] isa Real && isfinite(cfg[:rho_max_step]) && cfg[:rho_max_step] > 0 ||
        error("rho_max_step must be finite and positive")
    for key in (:rho_boundary_tolerance, :Delta_onset_tol,
                :spectral_seed_window_factor, :spectral_seed_min_window,
                :gap_label_tolerance, :q_skip_min_consecutive,
                :golden_ratio_priority_weight, :fibonacci_priority_weight)
        cfg[key] isa Real && isfinite(cfg[key]) && cfg[key] >= 0 ||
            error("$key must be finite and nonnegative")
    end
    cfg[:q_skip_min_consecutive] isa Integer && cfg[:q_skip_min_consecutive] >= 2 ||
        error("q_skip_min_consecutive must be an integer of at least two")
    cfg[:gap_label_q_max] isa Integer && cfg[:gap_label_q_max] > 0 ||
        error("gap_label_q_max must be positive")
    cfg[:skip_trivial_interiors] isa Bool || error("skip_trivial_interiors must be boolean")
    cfg[:skip_trivial_interiors] && cfg[:audit_points_per_interval] < 1 &&
        error("q-labelled exclusions require at least one audit point per interval")
    return cfg
end

function make_delta_grid(cfg)
    start, stop = Float64.(cfg[:Delta_range])
    count = Int(cfg[:Delta_seed_count])
    spacing = get(cfg, :Delta_spacing_mode, :log)
    base = if spacing == :log
        exp.(range(log(start), log(stop); length=count))
    elseif spacing == :linear
        collect(range(start, stop; length=count))
    elseif spacing == :exponential
        BoundarySearch.SliceSearch.build_delta_grid(start, stop, count, spacing;
            concentration=get(cfg, :Delta_exponential_concentration, 4.0))
    else
        error("Delta_spacing_mode must be :linear, :log, or :exponential")
    end
    subdivisions = Int(cfg[:delta_audit_subdivisions])
    audited = copy(base)
    for index in 1:(length(base) - 1)
        left, right = base[index], base[index + 1]
        for subindex in 1:subdivisions
            fraction = subindex / (subdivisions + 1)
            value = spacing == :log || spacing == :exponential ?
                exp(log(left) + fraction * (log(right) - log(left))) :
                left + fraction * (right - left)
            push!(audited, value)
        end
    end
    return sort!(unique!(audited); rev=true)
end

function make_rho_grid(cfg)
    if haskey(cfg, :array_metadata)
        metadata = cfg[:array_metadata]
        metadata.parameter == :rho ||
            error("Hybrid rho-array tasks require array_metadata.parameter=:rho")
        1 <= metadata.task_id <= length(metadata.values) ||
            error("Hybrid rho-array task ID is outside its planned values")
        return [Float64(metadata.values[metadata.task_id])]
    end
    lo, hi = Float64.(cfg[:rho_range])
    return collect(range(lo, hi; length=Int(cfg[:rho_seed_count])))
end

function hopping_pair(rho::Real, cfg)
    return BoundarySearch.DynamicBandwidth.tpair_from_rho(Float64(rho);
        sweep_mode=cfg[:sweep_mode], t1_fixed=Float64(cfg[:t1_fixed]),
        t2_fixed=Float64(cfg[:t2_fixed]))
end

function parameter_config(cfg, rho::Real, delta::Real)
    point_cfg = copy(cfg)
    point_cfg[:sweep_parameter] = :Delta
    point_cfg[:Delta] = Float64(delta)
    point_cfg[:Delta_start] = Float64(delta)
    point_cfg[:Delta_max] = Float64(delta)
    point_cfg[:n_Delta_slices] = 1
    t1, t2 = hopping_pair(rho, point_cfg)
    point_cfg[:t1_fixed] = t1
    point_cfg[:t2_fixed] = t2
    return point_cfg, t1, t2
end

function current_gap_labels(transitions, ids, spectral_gaps, mu_critical)
    labels = Dict{Tuple{Int,Int},NamedTuple}()
    length(transitions) == length(ids) || return labels
    order = sortperm(eachindex(transitions); by=index -> transitions[index].u)
    for index in 1:(length(order) - 1)
        left_index, right_index = order[index], order[index + 1]
        left, right = transitions[left_index], transitions[right_index]
        (left.phase_lo, left.phase_hi) == (1, 0) || continue
        (right.phase_lo, right.phase_hi) == (0, 1) || continue
        left_id, right_id = ids[left_index], ids[right_index]
        left_id > 0 && right_id > 0 && left_id != right_id || continue
        center_mu = (Float64(left.u) + Float64(right.u)) * mu_critical / 2
        matches = filter(gap -> gap.mu_low <= center_mu <= gap.mu_high, spectral_gaps)
        length(matches) == 1 || continue
        gap = only(matches)
        labels[(left_id, right_id)] = (
            q=gap.q, p=gap.p, residual=gap.label_residual,
            mu_center=center_mu, spectral_gap_center=gap.mu_center,
        )
    end
    return labels
end

function update_q_history!(history, labels, slice_index)
    for (pair, label) in labels
        previous = get(history, pair, nothing)
        count = previous !== nothing && previous.q == label.q &&
            previous.last_slice == slice_index - 1 ? previous.count + 1 : 1
        history[pair] = (q=label.q, count=count, last_slice=slice_index,
            residual=label.residual)
    end
end

function q_certified_exclusions(predictions, transitions, ids, history, cfg, bounds)
    cfg[:skip_trivial_interiors] || return Tuple{Float64,Float64}[]
    length(transitions) == length(ids) || return Tuple{Float64,Float64}[]
    order = sortperm(eachindex(transitions); by=index -> transitions[index].u)
    exclusions = Tuple{Float64,Float64}[]
    for index in 1:(length(order) - 1)
        left_index, right_index = order[index], order[index + 1]
        pair = (ids[left_index], ids[right_index])
        certified = get(history, pair, nothing)
        certified === nothing && continue
        certified.count >= cfg[:q_skip_min_consecutive] || continue
        left, right = transitions[left_index], transitions[right_index]
        pair_exclusions = BoundarySearch.predicted_exclusions(
            predictions, [left, right], [pair[1], pair[2]], cfg, bounds)
        append!(exclusions, pair_exclusions)
    end
    return exclusions
end

function save_spectral_reference(run_root, rho, eigenvalues, gaps)
    rho_tag = replace(string(Float64(rho)), "." => "p", "-" => "m")
    eigen_path = joinpath(run_root, "normal_spectrum_rho_$(rho_tag).csv")
    gap_path = joinpath(run_root, "spectral_gap_labels_rho_$(rho_tag).csv")
    eigen_rows = [(rho=Float64(rho), eigenvalue_index=index, energy=value)
        for (index, value) in enumerate(eigenvalues)]
    gap_rows = [(rho=Float64(rho), gap_index=gap.index,
        energy_low=gap.energy_low, energy_high=gap.energy_high,
        energy_center=gap.energy_center, gap_width=gap.width,
        idos_fraction=gap.idos_fraction, p=gap.p, q=gap.q,
        label_residual=gap.label_residual, labelled=gap.labelled)
        for gap in gaps]
    CSV.write(eigen_path, DataFrame(eigen_rows))
    CSV.write(gap_path, DataFrame(gap_rows))
end

function scan_point!(rho, delta, execution_id, cfg, ctx, eigenvalues,
                     spectral_gaps, predictions, exclusions, totals, stop_files, run_root)
    point_cfg, t1, t2 = parameter_config(cfg, rho, delta)
    mu_critical = BoundarySearch.DynamicBandwidth.mu_critical_estimate(ctx.gamma, t1, t2)
    seed_points = spectral_seed_points(cfg, eigenvalues, mu_critical, delta)
    return BoundarySearch.scan_slice(
        Float64(delta), execution_id, point_cfg, ctx, predictions, exclusions,
        totals.points, totals.storage, stop_files, run_root;
        kind="hybrid_grid",
        progress_context="rho=$rho Delta=$delta",
        spectral_seed_points=seed_points)
end

function spectral_seed_points(cfg, eigenvalues, mu_critical, delta)
    get(cfg, :use_spectral_seeds, true) || return Float64[]
    return HybridSpectralGuide.spectral_mu_seeds(
        eigenvalues, mu_critical, delta, cfg[:u_range];
        window_factor=cfg[:spectral_seed_window_factor],
        minimum_window=cfg[:spectral_seed_min_window],
        points_per_edge=cfg[:points_per_spectral_edge])
end

function onset_brackets_for_row(rho, results, initial_values, cfg, next_execution,
                                totals, stop_files, run_root, ctx, eigenvalues, gaps)
    ordered = sort!(collect(values(results)); by=row -> row.Delta, rev=true)
    queue = Tuple{NamedTuple,NamedTuple}[]
    for (higher_delta, lower_delta) in zip(ordered[1:end-1], ordered[2:end])
        higher_delta.gap_count == lower_delta.gap_count ||
            push!(queue, (lower_delta, higher_delta))
    end
    resolved, pending = NamedTuple[], NamedTuple[]
    probes = 0
    while !isempty(queue)
        left, right = popfirst!(queue)
        width = abs(right.Delta - left.Delta)
        change = abs(right.gap_count - left.gap_count)
        if width <= cfg[:Delta_onset_tol] && change == 1
            push!(resolved, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="resolved",
                execution_id_lo=left.execution_id, execution_id_hi=right.execution_id))
            continue
        end
        if probes >= cfg[:delta_onset_budget]
            push!(pending, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="pending",
                execution_id_lo=left.execution_id, execution_id_hi=right.execution_id))
            append!(pending, [(rho=Float64(rho), Delta_lo=other.Delta,
                Delta_hi=upper.Delta, gap_count_lo=other.gap_count,
                gap_count_hi=upper.gap_count, status="pending",
                execution_id_lo=other.execution_id, execution_id_hi=upper.execution_id)
                for (other, upper) in queue])
            break
        end
        midpoint = left.Delta + (right.Delta - left.Delta) / 2
        (midpoint != left.Delta && midpoint != right.Delta) || begin
            push!(pending, (rho=Float64(rho), Delta_lo=left.Delta,
                Delta_hi=right.Delta, gap_count_lo=left.gap_count,
                gap_count_hi=right.gap_count, status="precision_limit",
                execution_id_lo=left.execution_id, execution_id_hi=right.execution_id))
            continue
        end
        BoundarySearch.check_stop(stop_files)
        next_execution[] += 1
        probes += 1
        probe = scan_point!(rho, midpoint, next_execution[], cfg, ctx,
            eigenvalues, gaps, NamedTuple[], Tuple{Float64,Float64}[],
            totals, stop_files, run_root)
        results[midpoint] = probe
        left.gap_count != probe.gap_count && push!(queue, (left, probe))
        probe.gap_count != right.gap_count && push!(queue, (probe, right))
    end
    return resolved, pending
end

function count_at_delta(row, delta)
    observation = get(row.observations, Float64(delta), nothing)
    return observation === nothing ? nothing : observation.gap_count
end

function boundary_map(row)
    ordered = sort(row.onsets; by=onset -> onset.Delta_lo)
    counts = Dict{Tuple{Int,Int},Int}()
    mapped = Dict{Tuple{Int,Int,Int},Float64}()
    for onset in ordered
        key = (onset.gap_count_lo, onset.gap_count_hi)
        ordinal = get(counts, key, 0) + 1
        counts[key] = ordinal
        mapped[(key[1], key[2], ordinal)] = (onset.Delta_lo + onset.Delta_hi) / 2
    end
    return mapped
end

function boundary_curve_metrics(left, middle, right, base_deltas)
    profile_anomaly = false
    for delta in base_deltas
        low_count, middle_count, high_count =
            count_at_delta(left, delta), count_at_delta(middle, delta), count_at_delta(right, delta)
        (low_count === nothing || middle_count === nothing || high_count === nothing) && continue
        if (low_count == high_count && middle_count != low_count) ||
           (middle_count < min(low_count, high_count)) ||
           (middle_count > max(low_count, high_count))
            profile_anomaly = true
        end
    end

    left_map, middle_map, right_map =
        boundary_map(left), boundary_map(middle), boundary_map(right)
    all_keys = union(keys(left_map), keys(middle_map), keys(right_map))
    curve_error = 0.0
    if !isempty(all_keys) && !(all(haskey(left_map, key) && haskey(middle_map, key) &&
                                  haskey(right_map, key) for key in all_keys))
        curve_error = Inf
    else
        for key in all_keys
            predicted = (left_map[key] + right_map[key]) / 2
            curve_error = max(curve_error, abs(middle_map[key] - predicted))
        end
    end

    slopes = Float64[]
    if !isempty(all_keys) && isfinite(curve_error)
        for key in all_keys
            left_slope = (middle_map[key] - left_map[key]) / (middle.rho - left.rho)
            right_slope = (right_map[key] - middle_map[key]) / (right.rho - middle.rho)
            for slope in (left_slope, right_slope)
                abs(slope) > 1e-12 && push!(slopes, abs(slope))
            end
        end
    end
    sort!(slopes; rev=true)
    ratio_errors = Float64[]
    for (first_slope, second_slope) in zip(slopes[1:end-1], slopes[2:end])
        ratio = second_slope / first_slope
        ratio > 0 && push!(ratio_errors, abs(log(ratio * GOLDEN_RATIO)))
    end
    golden_error = isempty(ratio_errors) ? missing : median(ratio_errors)
    fibonacci_error = if isempty(all_keys)
        missing
    else
        bundle_count = length(all_keys)
        minimum(abs(bundle_count - fibonacci_count)
            for fibonacci_count in FIBONACCI_COUNTS) / max(bundle_count, 1)
    end
    return (profile_anomaly=profile_anomaly, curve_error=curve_error,
        golden_ratio_log_error=golden_error,
        fibonacci_bundle_size_error=fibonacci_error,
        n_boundary_families=length(all_keys))
end

function assess_rho_interval(left_rho, middle_rho, right_rho, depth,
                             rho_rows, cfg, initial_deltas)
    width = right_rho - left_rho
    metrics = boundary_curve_metrics(rho_rows[left_rho], rho_rows[middle_rho],
        rho_rows[right_rho], initial_deltas)
    needs_split = width > cfg[:rho_max_step] ||
        depth < cfg[:rho_min_refinement_depth] ||
        metrics.profile_anomaly ||
        metrics.curve_error > cfg[:rho_boundary_tolerance]
    golden_priority = ismissing(metrics.golden_ratio_log_error) ? 0.0 :
        cfg[:golden_ratio_priority_weight] * metrics.golden_ratio_log_error
    fibonacci_priority = ismissing(metrics.fibonacci_bundle_size_error) ? 0.0 :
        cfg[:fibonacci_priority_weight] * metrics.fibonacci_bundle_size_error
    priority = max(width / cfg[:rho_max_step], metrics.curve_error /
        max(cfg[:rho_boundary_tolerance], eps(Float64))) +
        golden_priority + fibonacci_priority
    decision = (rho_lo=left_rho, rho_mid=middle_rho, rho_hi=right_rho,
        depth=depth, width=width, profile_anomaly=metrics.profile_anomaly,
        boundary_curve_error=metrics.curve_error,
        golden_ratio_log_error=metrics.golden_ratio_log_error,
        fibonacci_bundle_size_error=metrics.fibonacci_bundle_size_error,
        boundary_families=metrics.n_boundary_families,
        action=needs_split ? "refine" : "accept", priority=priority)
    children = NamedTuple[]
    if needs_split && depth < cfg[:rho_max_refinement_depth]
        child_depth = depth + 1
        midpoint = middle_rho
        push!(children,
            (rho=left_rho + (midpoint - left_rho) / 2, depth=child_depth,
                rho_lo=left_rho, rho_hi=midpoint,
                priority=priority + (midpoint - left_rho) / cfg[:rho_max_step]),
            (rho=midpoint + (right_rho - midpoint) / 2, depth=child_depth,
                rho_lo=midpoint, rho_hi=right_rho,
                priority=priority + (right_rho - midpoint) / cfg[:rho_max_step]))
    elseif needs_split
        push!(children, (rho_lo=left_rho, rho_mid=middle_rho, rho_hi=right_rho,
            depth=depth, width=width, profile_anomaly=metrics.profile_anomaly,
            boundary_curve_error=metrics.curve_error,
            golden_ratio_log_error=metrics.golden_ratio_log_error,
            fibonacci_bundle_size_error=metrics.fibonacci_bundle_size_error,
            boundary_families=metrics.n_boundary_families,
            action="depth_limit", priority=priority))
    end
    return decision, children
end

function plan_rho_refinement_round(rho_rows, tasks, cfg, initial_deltas)
    decisions = NamedTuple[]
    next_tasks = NamedTuple[]
    ordered_tasks = sort!(collect(tasks); by=task -> task.priority, rev=true)
    for task in ordered_tasks
        all(haskey(rho_rows, rho) for rho in (task.rho_lo, task.rho, task.rho_hi)) ||
            error("Rho refinement task $(task.rho) is missing a completed parent row")
        decision, children = assess_rho_interval(task.rho_lo, task.rho,
            task.rho_hi, task.depth, rho_rows, cfg, initial_deltas)
        push!(decisions, decision)
        for child in children
            if haskey(child, :action)
                push!(decisions, child)
            else
                push!(next_tasks, child)
            end
        end
    end
    sort!(next_tasks; by=task -> task.priority, rev=true)
    return decisions, next_tasks
end

function refine_rho_grid!(rho_rows, cfg, initial_deltas, next_execution,
                          totals, stop_files, run_root, ctx, started)
    ordered_rhos = sort!(collect(keys(rho_rows)))
    queue = [(left=left, right=right, depth=0,
        priority=(right - left) / cfg[:rho_max_step] + 1.0)
        for (left, right) in zip(ordered_rhos[1:end-1], ordered_rhos[2:end])]
    decisions = NamedTuple[]
    while !isempty(queue)
        sort!(queue; by=item -> item.priority, rev=true)
        interval = popfirst!(queue)
        left_rho, right_rho = interval.left, interval.right
        width = right_rho - left_rho
        midpoint = left_rho + width / 2
        if midpoint == left_rho || midpoint == right_rho
            continue
        end
        BoundarySearch.check_stop(stop_files)
        if !haskey(rho_rows, midpoint)
            if length(rho_rows) >= cfg[:max_rho_rows]
                push!(decisions, (rho_lo=left_rho, rho_mid=midpoint, rho_hi=right_rho,
                    depth=interval.depth, width=width, profile_anomaly=missing,
                    boundary_curve_error=missing, golden_ratio_log_error=missing,
                    fibonacci_bundle_size_error=missing, boundary_families=missing,
                    action="rho_row_budget", priority=interval.priority))
                throw(BoundarySearch.SearchStop("rho_row_budget"))
            end
            row, next_execution[] = run_rho_row!(midpoint, cfg, initial_deltas,
                next_execution[], totals, stop_files, run_root, ctx)
            rho_rows[midpoint] = row
            write_results(run_root, rho_rows, decisions, "in_progress",
                totals.points[], time() - started)
        end
        decision, children = assess_rho_interval(left_rho, midpoint, right_rho,
            interval.depth, rho_rows, cfg, initial_deltas)
        push!(decisions, decision)
        for child in children
            if haskey(child, :action)
                push!(decisions, child)
            else
                push!(queue, (left=child.rho_lo, right=child.rho_hi,
                    depth=child.depth, priority=child.priority))
            end
        end
    end
    return decisions, next_execution[]
end

function run_rho_row!(rho, cfg, delta_grid, next_execution, totals,
                      stop_files, run_root, context)
    point_cfg, t1, t2 = parameter_config(cfg, rho, first(delta_grid))
    row_context = merge(context, (fixed_mu_critical=
        BoundarySearch.DynamicBandwidth.mu_critical_estimate(context.gamma, t1, t2),))
    eigenvalues = HybridSpectralGuide.normal_spectrum(
        cfg[:N], [t1, t2], context.sequence)
    spectral_gaps = HybridSpectralGuide.label_spectral_gaps(
        eigenvalues, context.gamma;
        p_range=get(cfg, :gap_label_p_range, -1:2),
        q_max=cfg[:gap_label_q_max],
        tie_tolerance=cfg[:gap_label_tolerance],
        min_gap_width=get(cfg, :gap_label_min_width, 0.0))
    save_spectral_reference(run_root, rho, eigenvalues, spectral_gaps)
    labelled_gaps = HybridSpectralGuide.labelled_mu_gaps(eigenvalues, spectral_gaps)

    tracks = BoundarySearch.EdgeTrack[]
    q_history = Dict{Tuple{Int,Int},NamedTuple}()
    observations = Dict{Float64,NamedTuple}()
    ids = Int[]
    previous = nothing
    storage_before = totals.storage[]
    for delta in delta_grid
        BoundarySearch.check_stop(stop_files)
        point_cfg, _, _ = parameter_config(cfg, rho, delta)
        slice_index = length(observations) + 1
        predictions = previous === nothing ? NamedTuple[] :
            BoundarySearch.predict_edges(tracks, delta, slice_index,
                cfg[:u_range], point_cfg)
        exclusions = previous === nothing ? Tuple{Float64,Float64}[] :
            q_certified_exclusions(predictions, previous.transitions, ids,
                q_history, point_cfg, cfg[:u_range])
        next_execution += 1
        result = scan_point!(rho, delta, next_execution, cfg, row_context,
            eigenvalues, spectral_gaps, predictions, exclusions, totals,
            stop_files, run_root)
        observations[Float64(delta)] = result
        ids = BoundarySearch.update_tracks!(tracks, result.transitions, delta,
            slice_index, cfg[:u_range], point_cfg; predictions=predictions)
        labels = current_gap_labels(result.transitions, ids, labelled_gaps,
            row_context.fixed_mu_critical)
        update_q_history!(q_history, labels, slice_index)
        previous = result
    end

    onset_rows, pending_rows = onset_brackets_for_row(
        rho, observations, delta_grid, cfg, Ref(next_execution), totals,
        stop_files, run_root, row_context, eigenvalues, spectral_gaps)
    row = (rho=Float64(rho), observations=observations,
        onsets=onset_rows, pending=pending_rows,
        n_points=sum(result.n_points for result in values(observations)),
        storage_seconds=totals.storage[] - storage_before)
    return row, maximum([result.execution_id for result in values(observations)])
end

function write_results(run_root, rho_rows, decisions, status, total_points, wall_seconds)
    all_rows = sort!(collect(values(rho_rows)); by=row -> row.rho)
    summaries = NamedTuple[]
    onsets = NamedTuple[]
    pending = NamedTuple[]
    point_counts = NamedTuple[]
    for row in all_rows
        for result in values(row.observations)
            push!(summaries, (rho=row.rho, Delta=result.Delta,
                gap_count=result.gap_count, n_points=result.n_points,
                n_spectral_seed_points=result.n_spectral_seed_points,
                n_exclusions=result.n_exclusions, fallback=result.fallback,
                transitions=length(result.transitions)))
        end
        append!(onsets, row.onsets)
        append!(pending, row.pending)
    end
    summary_columns = [:rho, :Delta, :gap_count, :n_points,
        :n_spectral_seed_points, :n_exclusions, :fallback, :transitions]
    onset_columns = [:rho, :Delta_lo, :Delta_hi, :gap_count_lo,
        :gap_count_hi, :status, :execution_id_lo, :execution_id_hi]
    refinement_columns = [:rho_lo, :rho_mid, :rho_hi, :depth, :width,
        :profile_anomaly, :boundary_curve_error, :golden_ratio_log_error,
        :fibonacci_bundle_size_error, :boundary_families, :action, :priority]
    as_frame(rows, columns) = isempty(rows) ?
        DataFrame([column => Any[] for column in columns]) : DataFrame(rows)
    CSV.write(joinpath(run_root, "point_summary.csv"),
        as_frame(summaries, summary_columns))
    CSV.write(joinpath(run_root, "resolved_delta_onsets.csv"),
        as_frame(onsets, onset_columns))
    CSV.write(joinpath(run_root, "pending_delta_onsets.csv"),
        as_frame(pending, onset_columns))
    CSV.write(joinpath(run_root, "rho_refinement.csv"),
        as_frame(decisions, refinement_columns))
    open(joinpath(run_root, "run_status.txt"), "w") do io
        println(io, "status=$status")
        println(io, "total_localizer_points=$total_points")
        println(io, "wall_seconds=$wall_seconds")
        println(io, "rho_rows=$(length(all_rows))")
        println(io, "resolved_delta_onsets=$(length(onsets))")
        println(io, "pending_delta_onsets=$(length(pending))")
    end
end

function run_search(cfg::Dict{Symbol,Any})
    validate_config(cfg)
    BoundarySearch.validate_config(cfg)
    BLAS.set_num_threads(Int(cfg[:blas_threads]))
    context = BoundarySearch.make_context(cfg)
    mkpath(String(cfg[:output_root]))
    run_root = BoundarySearch.create_run_root(
        String(cfg[:output_root]), String(cfg[:run_name]))
    pointer = String(cfg[:run_root_pointer_file])
    mkpath(dirname(pointer))
    open(pointer, "w") do io
        println(io, run_root)
    end
    config_rows = [(key=String(key), value=repr(value))
        for (key, value) in sort!(collect(cfg); by=pair -> String(first(pair)))]
    CSV.write(joinpath(run_root, "effective_config.csv"), DataFrame(config_rows))
    stop_files = [joinpath(run_root, "STOP_REQUESTED"), String(cfg[:global_stop_file])]
    totals = (points=Ref(0), storage=Ref(0.0))
    delta_grid, rho_grid = make_delta_grid(cfg), make_rho_grid(cfg)
    rho_rows = Dict{Float64,NamedTuple}()
    refinement_decisions = NamedTuple[]
    execution_ref = Ref(0)
    started = time()
    status = "completed"
    try
        for rho in rho_grid
            BoundarySearch.check_stop(stop_files)
            row, execution_ref[] = run_rho_row!(rho, cfg, delta_grid,
                execution_ref[], totals, stop_files, run_root, context)
            rho_rows[rho] = row
            write_results(run_root, rho_rows, refinement_decisions,
                "in_progress", totals.points[], time() - started)
        end
        refinement_decisions, execution_ref[] = refine_rho_grid!(
            rho_rows, cfg, delta_grid, execution_ref, totals, stop_files,
            run_root, context, started)
    catch err
        if err isa BoundarySearch.SearchStop
            status = err.reason
        elseif err isa InterruptException
            status = "interrupt"
        else
            status = "error: " * sprint(showerror, err)
        end
        write_results(run_root, rho_rows, refinement_decisions,
            status, totals.points[], time() - started)
        err isa BoundarySearch.SearchStop || err isa InterruptException || rethrow()
    end
    write_results(run_root, rho_rows, refinement_decisions,
        status, totals.points[], time() - started)
    println("Hybrid search $status: $(length(rho_rows)) rho rows, " *
        "$(totals.points[]) localizer points; output=$run_root")
    return (run_root=run_root, status=status, rho_rows=rho_rows,
        refinement=refinement_decisions, total_points=totals.points[],
        wall_seconds=time() - started)
end

end
