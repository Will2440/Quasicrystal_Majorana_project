#!/usr/bin/env julia

using CSV
using DataFrames
using JLD2

const HYBRID_DIR = normpath(joinpath(@__DIR__, ".."))
const BOUNDARY_DIR = normpath(joinpath(HYBRID_DIR, "..", "boundary_search"))
include(joinpath(BOUNDARY_DIR, "core", "storage.jl"))

const TASK_PATTERN = r"(?:^|_)task(\d+)_"
const LOG_TASK_PATTERN = r"hybrid_full_\d+_(\d+)\.out$"
const SCAN_COMPLETE_PATTERN = r"hybrid_grid scan complete: rho=([-\d.eE+]+) Delta=([-\d.eE+]+) execution_id=(\d+).*?gaps=(\d+), transitions=(\d+), points=(\d+), baseline_points=(\d+), predictions=(\d+), spectral_seed_points=(\d+), exclusions=(\d+), fallback=([^,]+), wall_s=([-\d.eE+]+), storage_s=([-\d.eE+]+)"

rounded(value) = round(Float64(value); sigdigits=14)
scan_key(task, rho, delta, execution) =
    (Int(task), rounded(rho), rounded(delta), Int(execution))

function usage()
    error("Usage: summarize_campaign_slices.jl <campaign-dir> <output-dir> <logs-dir>")
end

function task_index(path)
    for component in splitpath(path)
        matched = match(TASK_PATTERN, component)
        matched === nothing || return parse(Int, matched.captures[1])
    end
    return missing
end

function read_completed_logs(log_dir)
    scans = Dict{NTuple{4,Any},NamedTuple}()
    isdir(log_dir) || return scans
    for (directory, _, files) in walkdir(log_dir)
        for filename in files
            endswith(filename, ".out") || continue
            task_match = match(LOG_TASK_PATTERN, filename)
            task_match === nothing && continue
            task = parse(Int, task_match.captures[1])
            path = joinpath(directory, filename)
            for line in eachline(path)
                matched = match(SCAN_COMPLETE_PATTERN, line)
                matched === nothing && continue
                captures = matched.captures
                rho, delta = parse(Float64, captures[1]), parse(Float64, captures[2])
                execution = parse(Int, captures[3])
                value = (
                    gap_count=parse(Int, captures[4]),
                    transitions=parse(Int, captures[5]),
                    n_points=parse(Int, captures[6]),
                    baseline_points=parse(Int, captures[7]),
                    predictions=parse(Int, captures[8]),
                    spectral_seed_points=parse(Int, captures[9]),
                    n_exclusions=parse(Int, captures[10]),
                    fallback=captures[11],
                    wall_seconds=parse(Float64, captures[12]),
                    storage_seconds=parse(Float64, captures[13]),
                    log_file=path,
                )
                scans[scan_key(task, rho, delta, execution)] = value
            end
        end
    end
    return scans
end

function required_columns(table, names, path)
    all(name -> name in propertynames(table), names) ||
        error("Slice $path is missing one or more required point columns: $names")
end

function summarize_points(table, path, task, log_scans)
    required_columns(table, (:u, :mu, :phase_label, :rho, :Delta, :execution_id), path)
    nrow(table) > 0 || error("Slice $path has no saved point results")

    rhos = Float64.(table.rho)
    deltas = Float64.(table.Delta)
    executions = Int.(table.execution_id)
    all(==(first(rhos)), rhos) || error("Slice $path contains multiple rho values")
    all(==(first(deltas)), deltas) || error("Slice $path contains multiple Delta values")
    all(==(first(executions)), executions) ||
        error("Slice $path contains multiple execution IDs")
    rho, delta, execution = first(rhos), first(deltas), first(executions)
    key = scan_key(task, rho, delta, execution)
    log_scan = get(log_scans, key, nothing)

    order = sortperm(Float64.(table.u))
    unique_u, unique_mu, unique_labels = Float64[], Float64[], Int[]
    for index in order
        u = Float64(table.u[index])
        mu = Float64(table.mu[index])
        label = Int(table.phase_label[index])
        label in (0, 1) || error("Slice $path has invalid phase label $label")
        if !isempty(unique_u) && u == unique_u[end]
            label == unique_labels[end] ||
                error("Slice $path has conflicting phase labels at u=$u")
            continue
        end
        push!(unique_u, u)
        push!(unique_mu, mu)
        push!(unique_labels, label)
    end

    transitions = NamedTuple[]
    boundary_at_right_index = Dict{Int,NamedTuple}()
    for index in 2:length(unique_u)
        unique_labels[index - 1] == unique_labels[index] && continue
        row = (
            rho=rho,
            Delta=delta,
            execution_id=execution,
            task_id=task,
            transition_index=length(transitions) + 1,
            u_lo=unique_u[index - 1],
            u_hi=unique_u[index],
            u_mid=(unique_u[index - 1] + unique_u[index]) / 2,
            mu_lo=unique_mu[index - 1],
            mu_hi=unique_mu[index],
            mu_mid=(unique_mu[index - 1] + unique_mu[index]) / 2,
            phase_lo=unique_labels[index - 1],
            phase_hi=unique_labels[index],
            source_jld2=relpath(path, dirname(dirname(dirname(path)))),
        )
        push!(transitions, row)
        boundary_at_right_index[index] = row
    end

    gaps = NamedTuple[]
    gap_count = 0
    inside_bounded_gap = false
    start_boundary = nothing
    previous_label = nothing
    for index in eachindex(unique_labels)
        label = unique_labels[index]
        if label == 0
            if !inside_bounded_gap && previous_label == 1
                inside_bounded_gap = true
                start_boundary = boundary_at_right_index[index]
            end
        elseif inside_bounded_gap
            end_boundary = boundary_at_right_index[index]
            gap_count += 1
            push!(gaps, (
                rho=rho,
                Delta=delta,
                execution_id=execution,
                task_id=task,
                gap_index=gap_count,
                u_lo=start_boundary.u_mid,
                u_hi=end_boundary.u_mid,
                u_center=(start_boundary.u_mid + end_boundary.u_mid) / 2,
                mu_lo=start_boundary.mu_mid,
                mu_hi=end_boundary.mu_mid,
                mu_center=(start_boundary.mu_mid + end_boundary.mu_mid) / 2,
                source_jld2=relpath(path, dirname(dirname(dirname(path)))),
            ))
            inside_bounded_gap = false
            start_boundary = nothing
        end
        previous_label = label
    end

    logged_count = log_scan === nothing ? missing : log_scan.gap_count
    logged_transitions = log_scan === nothing ? missing : log_scan.transitions
    return (
        summary=(
            rho=rho,
            Delta=delta,
            execution_id=execution,
            task_id=task,
            gap_count_reconstructed=gap_count,
            transition_count_reconstructed=length(transitions),
            n_unique_mu=length(unique_u),
            mu_min=minimum(unique_mu),
            mu_max=maximum(unique_mu),
            logged_gap_count=logged_count,
            logged_transition_count=logged_transitions,
            count_matches_log=log_scan === nothing ? missing : gap_count == logged_count,
            transitions_match_log=log_scan === nothing ? missing :
                length(transitions) == logged_transitions,
            scan_status=log_scan === nothing ? "slice_file_only" : "scan_complete_in_log",
            log_points=log_scan === nothing ? missing : log_scan.n_points,
            log_baseline_points=log_scan === nothing ? missing : log_scan.baseline_points,
            log_spectral_seed_points=log_scan === nothing ? missing :
                log_scan.spectral_seed_points,
            log_exclusions=log_scan === nothing ? missing : log_scan.n_exclusions,
            log_fallback=log_scan === nothing ? missing : log_scan.fallback,
            log_wall_seconds=log_scan === nothing ? missing : log_scan.wall_seconds,
            source_jld2=relpath(path, dirname(dirname(dirname(path)))),
        ),
        transitions=transitions,
        gaps=gaps,
        key=key,
    )
end

function write_table(path, rows, columns)
    frame = isempty(rows) ?
        DataFrame([column => Any[] for column in columns]) : DataFrame(rows)
    CSV.write(path, frame)
end

function main(args=ARGS)
    length(args) == 3 || usage()
    campaign, output_dir, log_dir = abspath.(args)
    isdir(campaign) || error("Campaign directory does not exist: $campaign")
    mkpath(output_dir)
    log_scans = read_completed_logs(log_dir)
    summary_rows, transition_rows, gap_rows, error_rows = NamedTuple[], NamedTuple[],
        NamedTuple[], NamedTuple[]
    found_keys = Set{NTuple{4,Any}}()
    slice_files = String[]
    for (directory, _, files) in walkdir(campaign)
        "slice_data.jld2" in files &&
            push!(slice_files, joinpath(directory, "slice_data.jld2"))
    end
    sort!(slice_files)
    for path in slice_files
        task = task_index(path)
        if ismissing(task)
            push!(error_rows, (source_jld2=path, error="Could not infer array task ID from path"))
            continue
        end
        try
            stored = JLD2.load(path, "point_results")
            points = BoundaryStorage.unpack_table(stored)
            result = summarize_points(points, path, task, log_scans)
            push!(summary_rows, result.summary)
            append!(transition_rows, result.transitions)
            append!(gap_rows, result.gaps)
            push!(found_keys, result.key)
        catch err
            message = sprint(showerror, err)
            @warn "Could not summarize saved slice" path error=message
            push!(error_rows, (source_jld2=path, error=message))
        end
    end

    for (key, scan) in log_scans
        key in found_keys && continue
        task, rho, delta, execution = key
        push!(summary_rows, (
            rho=rho,
            Delta=delta,
            execution_id=execution,
            task_id=task,
            gap_count_reconstructed=missing,
            transition_count_reconstructed=missing,
            n_unique_mu=missing,
            mu_min=missing,
            mu_max=missing,
            logged_gap_count=scan.gap_count,
            logged_transition_count=scan.transitions,
            count_matches_log=missing,
            transitions_match_log=missing,
            scan_status="scan_complete_log_only",
            log_points=scan.n_points,
            log_baseline_points=scan.baseline_points,
            log_spectral_seed_points=scan.spectral_seed_points,
            log_exclusions=scan.n_exclusions,
            log_fallback=scan.fallback,
            log_wall_seconds=scan.wall_seconds,
            source_jld2=missing,
        ))
    end

    summary_columns = [
        :rho, :Delta, :execution_id, :task_id, :gap_count_reconstructed,
        :transition_count_reconstructed, :n_unique_mu, :mu_min, :mu_max,
        :logged_gap_count, :logged_transition_count, :count_matches_log,
        :transitions_match_log, :scan_status, :log_points, :log_baseline_points,
        :log_spectral_seed_points, :log_exclusions, :log_fallback,
        :log_wall_seconds, :source_jld2,
    ]
    transition_columns = [
        :rho, :Delta, :execution_id, :task_id, :transition_index, :u_lo, :u_hi,
        :u_mid, :mu_lo, :mu_hi, :mu_mid, :phase_lo, :phase_hi, :source_jld2,
    ]
    gap_columns = [
        :rho, :Delta, :execution_id, :task_id, :gap_index, :u_lo, :u_hi,
        :u_center, :mu_lo, :mu_hi, :mu_center, :source_jld2,
    ]
    sort!(summary_rows; by=row -> (row.rho, -row.Delta, row.execution_id))
    CSV.write(joinpath(output_dir, "slice_summaries.csv"),
        isempty(summary_rows) ?
            DataFrame([column => Any[] for column in summary_columns]) :
            DataFrame(summary_rows; copycols=false))
    CSV.write(joinpath(output_dir, "slice_transitions.csv"),
        isempty(transition_rows) ?
            DataFrame([column => Any[] for column in transition_columns]) :
            DataFrame(transition_rows; copycols=false))
    CSV.write(joinpath(output_dir, "bounded_trivial_intervals.csv"),
        isempty(gap_rows) ?
            DataFrame([column => Any[] for column in gap_columns]) :
            DataFrame(gap_rows; copycols=false))
    CSV.write(joinpath(output_dir, "slice_read_errors.csv"),
        isempty(error_rows) ?
            DataFrame(source_jld2=String[], error=String[]) :
            DataFrame(error_rows; copycols=false))

    println("Slices discovered: $(length(slice_files))")
    println("Slices summarized: $(length(found_keys))")
    println("Completed scan records found in logs: $(length(log_scans))")
    println("Slice read/path errors: $(length(error_rows))")
    println("Compact outputs: $output_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
