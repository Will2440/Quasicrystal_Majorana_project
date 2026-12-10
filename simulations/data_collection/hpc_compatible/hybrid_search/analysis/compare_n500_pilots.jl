#!/usr/bin/env julia

using CSV
using DataFrames
using Printf

function resolve_run(path)
    if isdir(path)
        return abspath(path)
    elseif isfile(path)
        pointed_root = strip(read(path, String))
        isdir(pointed_root) && return abspath(pointed_root)
        local_copy = joinpath(dirname(abspath(path)), basename(normpath(pointed_root)))
        isdir(local_copy) && return local_copy
        error("Run pointer does not resolve to a directory locally: $path")
    end
    error("Run directory or pointer file not found: $path")
end

function read_key_value_csv(path)
    frame = CSV.read(path, DataFrame; types=String)
    return Dict(String(row.key) => String(row.value) for row in eachrow(frame))
end

function read_run(path)
    root = resolve_run(path)
    status = Dict{String,String}()
    for line in eachline(joinpath(root, "run_status.txt"))
        parts = split(line, '='; limit=2)
        length(parts) == 2 && (status[parts[1]] = parts[2])
    end
    config = read_key_value_csv(joinpath(root, "effective_config.csv"))
    summary = CSV.read(joinpath(root, "point_summary.csv"), DataFrame)
    onsets = CSV.read(joinpath(root, "resolved_delta_onsets.csv"), DataFrame)
    pending = CSV.read(joinpath(root, "pending_delta_onsets.csv"), DataFrame)
    refinement = CSV.read(joinpath(root, "rho_refinement.csv"), DataFrame)
    points = Dict(
        (Float64(row.rho), Float64(row.Delta)) =>
            (gaps=Int(row.gap_count), transitions=Int(row.transitions))
        for row in eachrow(summary))

    return (root=root, status=status, config=config, points=points,
        onsets=onsets, pending=pending, refinement=refinement)
end

function print_run_summary(name, run)
    @printf("%s: status=%s N=%s rows=%s localizer_points=%s wall_seconds=%s resolved_onsets=%d pending_onsets=%d rho_depth_limits=%d\n",
        name, get(run.status, "status", "missing"),
        get(run.config, "N", "missing"), get(run.status, "rho_rows", "missing"),
        get(run.status, "total_localizer_points", "missing"),
        get(run.status, "wall_seconds", "missing"), nrow(run.onsets),
        nrow(run.pending), count(==("depth_limit"), run.refinement.action))
end

function compare_points(name_a, run_a, name_b, run_b)
    keys_a, keys_b = Set(keys(run_a.points)), Set(keys(run_b.points))
    common = sort!(collect(intersect(keys_a, keys_b)))
    mismatches = Tuple{Tuple{Float64,Float64},String}[]
    for key in common
        point_a, point_b = run_a.points[key], run_b.points[key]
        point_a.gaps == point_b.gaps ||
            push!(mismatches, (key, "gap count $(point_a.gaps) vs $(point_b.gaps)"))
        point_a.transitions == point_b.transitions ||
            push!(mismatches, (key,
                "transition count $(point_a.transitions) vs $(point_b.transitions)"))
    end
    @printf("%s vs %s: common_points=%d only_%s=%d only_%s=%d disagreements=%d\n",
        name_a, name_b, length(common), name_a, length(setdiff(keys_a, keys_b)),
        name_b, length(setdiff(keys_b, keys_a)), length(mismatches))
    for (key, message) in first(mismatches, min(length(mismatches), 8))
        println("  rho=$(key[1]) Delta=$(key[2]): $message")
    end
    return isempty(mismatches)
end

function onset_groups(run)
    groups = Dict{Float64,Vector{DataFrameRow}}()
    for row in eachrow(run.onsets)
        push!(get!(groups, Float64(row.rho), DataFrameRow[]), row)
    end
    foreach(rows -> sort!(rows; by=row -> Float64(row.Delta_lo)), values(groups))
    return groups
end

function compare_onsets(name_a, run_a, name_b, run_b)
    groups_a, groups_b = onset_groups(run_a), onset_groups(run_b)
    common_rhos = sort!(collect(intersect(Set(keys(groups_a)), Set(keys(groups_b)))))
    mismatches = 0
    for rho in common_rhos
        rows_a, rows_b = groups_a[rho], groups_b[rho]
        if length(rows_a) != length(rows_b)
            println("  rho=$rho onset bracket counts differ: $(length(rows_a)) vs $(length(rows_b))")
            mismatches += 1
            continue
        end
        for (row_a, row_b) in zip(rows_a, rows_b)
            counts_a = (Int(row_a.gap_count_lo), Int(row_a.gap_count_hi))
            counts_b = (Int(row_b.gap_count_lo), Int(row_b.gap_count_hi))
            overlap = max(Float64(row_a.Delta_lo), Float64(row_b.Delta_lo)) <=
                min(Float64(row_a.Delta_hi), Float64(row_b.Delta_hi))
            if counts_a != counts_b || !overlap
                println("  rho=$rho onset mismatch: counts $counts_a vs $counts_b, bracket_overlap=$overlap")
                mismatches += 1
            end
        end
    end
    @printf("%s vs %s: common_rhos_with_onsets=%d onset_disagreements=%d\n",
        name_a, name_b, length(common_rhos), mismatches)
    return mismatches == 0
end

function validate_run(name, run)
    failures = String[]
    get(run.status, "status", "") == "completed" ||
        push!(failures, "run status is not completed")
    get(run.config, "N", "") == "500" ||
        push!(failures, "effective config N is not 500")
    nrow(run.pending) == 0 || push!(failures, "run has pending Delta onsets")
    delta_tol = parse(Float64, run.config["Delta_onset_tol"])
    for row in eachrow(run.onsets)
        abs(Int(row.gap_count_lo) - Int(row.gap_count_hi)) == 1 ||
            push!(failures, "onset bracket is not a one-gap step")
        Float64(row.Delta_hi) - Float64(row.Delta_lo) <= delta_tol ||
            push!(failures, "onset bracket exceeds Delta_onset_tol")
    end
    if !isempty(failures)
        println("$name validation issues:")
        foreach(issue -> println("  $issue"), unique(failures))
    end
    return isempty(failures)
end

function main(args)
    length(args) == 3 || error(
        "Usage: julia --project=../boundary_search analysis/compare_n500_pilots.jl " *
        "<guided_run_or_pointer> <no_skip_run_or_pointer> <dense_reference_run_or_pointer>")
    names = ("guided", "no_skip", "dense_reference")
    runs = map(read_run, args)
    foreach(print_run_summary, names, runs)
    passed = all(validate_run(name, run) for (name, run) in zip(names, runs))
    for (left, right) in ((1, 2), (1, 3), (2, 3))
        passed &= compare_points(names[left], runs[left], names[right], runs[right])
        passed &= compare_onsets(names[left], runs[left], names[right], runs[right])
    end
    println(passed ?
        "Pilot comparison passed: common-point counts and onset brackets agree." :
        "Pilot comparison found discrepancies or incomplete run outputs.")
    return passed
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS) || exit(1)
end
