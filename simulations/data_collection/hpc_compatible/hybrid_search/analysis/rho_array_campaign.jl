using CSV
using DataFrames
using Printf: @sprintf
using SHA

include(joinpath(@__DIR__, "..", "master.jl"))

const Hybrid = HybridSearch
const Adaptive = Hybrid.HybridAdaptiveSearch
const TASK_COLUMNS = [:rho, :depth, :rho_lo, :rho_hi, :priority]
const CAMPAIGN_MANIFEST = "campaign_manifest.csv"

round_path(root, index) = joinpath(root, @sprintf("round_%03d", index))

function config_digest(path)
    return bytes2hex(sha256(read(path)))
end

function implementation_digest()
    hybrid_dir = normpath(joinpath(@__DIR__, ".."))
    boundary_dir = normpath(joinpath(hybrid_dir, "..", "boundary_search"))
    paths = String[
        joinpath(hybrid_dir, "master.jl"),
        joinpath(hybrid_dir, "config", "n500_full_array_task.jl"),
        joinpath(boundary_dir, "master.jl"),
        @__FILE__,
    ]
    for root in (joinpath(hybrid_dir, "core"), joinpath(boundary_dir, "core"))
        for (directory, _, files) in walkdir(root)
            append!(paths, [joinpath(directory, file) for file in files
                if endswith(file, ".jl")])
        end
    end
    sort!(unique!(paths))
    buffer = IOBuffer()
    for path in paths
        isfile(path) || error("Campaign implementation source is missing: $path")
        write(buffer, relpath(path, hybrid_dir), UInt8(0), read(path), UInt8(0))
    end
    return bytes2hex(sha256(take!(buffer)))
end

function load_config(path)
    isfile(path) || error("Configuration not found: $path")
    cfg = include(path)
    cfg isa Dict{Symbol,Any} || error("Configuration must return Dict{Symbol,Any}")
    Adaptive.validate_config(cfg)
    Hybrid.BoundarySearch.validate_config(cfg)
    return cfg
end

function write_tasks(path, tasks)
    mkpath(dirname(path))
    frame = DataFrame(
        rho=Float64[task.rho for task in tasks],
        depth=Int[task.depth for task in tasks],
        rho_lo=Float64[task.rho_lo for task in tasks],
        rho_hi=Float64[task.rho_hi for task in tasks],
        priority=Float64[task.priority for task in tasks],
    )
    temporary = "$path.tmp"
    CSV.write(temporary, frame)
    mv(temporary, path; force=true)
    return path
end

function read_tasks(path)
    frame = CSV.read(path, DataFrame)
    all(column -> column in propertynames(frame), TASK_COLUMNS) ||
        error("Task manifest $path must contain $(join(TASK_COLUMNS, ", "))")
    return [(rho=Float64(row.rho), depth=Int(row.depth),
        rho_lo=Float64(row.rho_lo), rho_hi=Float64(row.rho_hi),
        priority=Float64(row.priority)) for row in eachrow(frame)]
end

function write_manifest(root, cfg, config_path)
    path = joinpath(root, CAMPAIGN_MANIFEST)
    isfile(path) && error("Campaign already initialized: $path")
    keys = ("config_path", "config_sha256", "implementation_sha256",
        "N", "kappa_mode", "kappa_fixed",
        "rho_range", "rho_seed_count", "Delta_range", "Delta_seed_count",
        "mu_baseline_spacing_max", "rho_max_refinement_depth", "max_rho_rows")
    values = (abspath(config_path), config_digest(config_path),
        implementation_digest(), repr(cfg[:N]),
        repr(cfg[:kappa_mode]), repr(cfg[:kappa_fixed]), repr(cfg[:rho_range]),
        repr(cfg[:rho_seed_count]), repr(cfg[:Delta_range]),
        repr(cfg[:Delta_seed_count]), repr(cfg[:mu_baseline_spacing_max]),
        repr(cfg[:rho_max_refinement_depth]), repr(cfg[:max_rho_rows]))
    CSV.write(path, DataFrame(key=collect(keys), value=collect(values)))
    return path
end

function verify_manifest(root, cfg, config_path)
    path = joinpath(root, CAMPAIGN_MANIFEST)
    isfile(path) || error("Not a hybrid rho-array campaign: missing $path")
    frame = CSV.read(path, DataFrame)
    saved = Dict(String(row.key) => String(row.value) for row in eachrow(frame))
    expected = Dict(
        "config_path" => abspath(config_path),
        "config_sha256" => config_digest(config_path),
        "implementation_sha256" => implementation_digest(),
        "N" => repr(cfg[:N]),
        "kappa_mode" => repr(cfg[:kappa_mode]),
        "kappa_fixed" => repr(cfg[:kappa_fixed]),
        "rho_range" => repr(cfg[:rho_range]),
        "rho_seed_count" => repr(cfg[:rho_seed_count]),
        "Delta_range" => repr(cfg[:Delta_range]),
        "Delta_seed_count" => repr(cfg[:Delta_seed_count]),
        "mu_baseline_spacing_max" => repr(cfg[:mu_baseline_spacing_max]),
        "rho_max_refinement_depth" => repr(cfg[:rho_max_refinement_depth]),
        "max_rho_rows" => repr(cfg[:max_rho_rows]),
    )
    for (key, value) in expected
        get(saved, key, nothing) == value ||
            error("Campaign configuration mismatch for $key; do not resume with changed settings")
    end
    return nothing
end

function read_status(path)
    isfile(path) || return Dict{String,String}()
    status = Dict{String,String}()
    for line in eachline(path)
        parts = split(line, '='; limit=2)
        length(parts) == 2 && (status[parts[1]] = parts[2])
    end
    return status
end

function validate_effective_config(path, cfg)
    config_path = joinpath(path, "effective_config.csv")
    isfile(config_path) || error("Completed rho task is missing effective_config.csv: $path")
    frame = CSV.read(config_path, DataFrame)
    saved = Dict(String(row.key) => String(row.value) for row in eachrow(frame))
    for key in (:N, :kappa_mode, :kappa_fixed, :mu_baseline_spacing_max,
                :rho_range, :Delta_range, :Delta_seed_count)
        get(saved, String(key), nothing) == repr(cfg[key]) ||
            error("Completed rho task has mismatched $key in $path")
    end
end

function completed_row(path, cfg)
    status = read_status(joinpath(path, "run_status.txt"))
    get(status, "status", "") == "completed" || return nothing
    validate_effective_config(path, cfg)

    summary_path = joinpath(path, "point_summary.csv")
    resolved_path = joinpath(path, "resolved_delta_onsets.csv")
    pending_path = joinpath(path, "pending_delta_onsets.csv")
    all(isfile, (summary_path, resolved_path, pending_path)) ||
        error("Completed rho task is missing summary outputs: $path")
    summary = CSV.read(summary_path, DataFrame)
    nrow(summary) > 0 || error("Completed rho task has no point summaries: $path")
    rhos = unique(Float64.(summary.rho))
    length(rhos) == 1 || error("Array task must contain exactly one rho value: $path")
    rho = only(rhos)

    pending = CSV.read(pending_path, DataFrame)
    nrow(pending) == 0 ||
        error("Rho=$rho has pending Delta onsets; increase Delta onset budgets before continuing")
    resolved = CSV.read(resolved_path, DataFrame)
    if nrow(resolved) > 0
        all(abs.(Float64.(resolved.gap_count_lo) .-
            Float64.(resolved.gap_count_hi)) .== 1) ||
            error("Rho=$rho contains a resolved onset that is not a one-gap bracket")
        all(abs.(Float64.(resolved.Delta_hi) .-
            Float64.(resolved.Delta_lo)) .<= cfg[:Delta_onset_tol] + eps(Float64)) ||
            error("Rho=$rho contains a resolved onset wider than Delta_onset_tol")
    end

    observations = Dict{Float64,NamedTuple}()
    for row in eachrow(summary)
        observations[Float64(row.Delta)] = (Delta=Float64(row.Delta),
            gap_count=Int(row.gap_count))
    end
    onsets = [(Delta_lo=Float64(row.Delta_lo), Delta_hi=Float64(row.Delta_hi),
        gap_count_lo=Int(row.gap_count_lo), gap_count_hi=Int(row.gap_count_hi))
        for row in eachrow(resolved)]
    return (rho=rho, observations=observations, onsets=onsets)
end

function collect_round_rows(path, cfg)
    rows = Dict{Float64,NamedTuple}()
    isdir(path) || return rows
    for (directory, _, files) in walkdir(path)
        "point_summary.csv" in files || continue
        row = completed_row(directory, cfg)
        row === nothing && continue
        haskey(rows, row.rho) &&
            error("Multiple completed outputs for rho=$(row.rho) in $path; inspect the campaign before resuming")
        rows[row.rho] = row
    end
    return rows
end

function collect_campaign_rows(root, cfg)
    rows = Dict{Float64,NamedTuple}()
    indices = sort!(filter(index -> index !== nothing, [round_index(name)
        for name in readdir(root) if isdir(joinpath(root, name))]))
    for index in indices
        for (rho, row) in collect_round_rows(round_path(root, index), cfg)
            haskey(rows, rho) &&
                error("Rho=$rho has completed outputs in multiple rounds; inspect the campaign")
            rows[rho] = row
        end
    end
    return rows
end

function round_index(name)
    matched = match(r"^round_(\d{3})$", name)
    matched === nothing && return nothing
    return parse(Int, matched.captures[1])
end

function round_indices(root)
    indices = Int[]
    for name in readdir(root)
        index = round_index(name)
        index === nothing || push!(indices, index)
    end
    return sort!(indices)
end

function initial_tasks(cfg)
    rhos = Adaptive.make_rho_grid(cfg)
    return [(rho=rho, depth=-1, rho_lo=0.0, rho_hi=0.0, priority=0.0)
        for rho in rhos]
end

function midpoint_tasks(rhos, cfg)
    return [(rho=left + (right - left) / 2, depth=0, rho_lo=left,
        rho_hi=right, priority=(right - left) / cfg[:rho_max_step] + 1.0)
        for (left, right) in zip(rhos[1:end-1], rhos[2:end])]
end

function initialize_campaign(config_path, root)
    cfg = load_config(config_path)
    root = abspath(root)
    mkpath(root)
    write_manifest(root, cfg, config_path)
    tasks = initial_tasks(cfg)
    task_path = write_tasks(joinpath(round_path(root, 0), "tasks.csv"), tasks)
    println("SUBMIT\t0\t$task_path\t$(length(tasks))")
end

function save_round_status(path, status, expected, completed)
    open(joinpath(path, "stage_status.txt"), "w") do io
        println(io, "status=$status")
        println(io, "expected_tasks=$expected")
        println(io, "completed_tasks=$completed")
    end
end

function resume_campaign(config_path, root)
    cfg = load_config(config_path)
    root = abspath(root)
    verify_manifest(root, cfg, config_path)
    status_path = joinpath(root, "campaign_status.txt")
    if isfile(status_path) && startswith(strip(read(status_path, String)), "status=completed")
        println("COMPLETE\t$(strip(read(status_path, String)))")
        return
    end

    indices = round_indices(root)
    isempty(indices) && error("Campaign has no round task manifest")
    current_index = last(indices)
    current_path = round_path(root, current_index)
    manifest_path = joinpath(current_path, "tasks.csv")
    isfile(manifest_path) || error("Current campaign round is missing tasks.csv")
    tasks = read_tasks(manifest_path)
    isempty(tasks) && error("Current campaign round has no tasks")
    round_rows = collect_round_rows(current_path, cfg)
    all_rows = collect_campaign_rows(root, cfg)
    expected_rhos = Set(task.rho for task in tasks)
    unexpected = setdiff(Set(keys(round_rows)), expected_rhos)
    isempty(unexpected) ||
        error("Round $current_index contains unplanned rho outputs: $(sort!(collect(unexpected)))")
    missing = filter(task -> !haskey(round_rows, task.rho), tasks)
    if !isempty(missing)
        retry_path = write_tasks(joinpath(current_path, "retry_tasks.csv"), missing)
        save_round_status(current_path, "incomplete", length(tasks), length(round_rows))
        println("SUBMIT\t$current_index\t$retry_path\t$(length(missing))")
        return
    end

    save_round_status(current_path, "completed", length(tasks), length(round_rows))
    if current_index == 0
        rhos = sort!(collect(keys(all_rows)))
        next_tasks = midpoint_tasks(rhos, cfg)
        decisions = NamedTuple[]
    else
        plan_tasks = [(rho=task.rho, depth=task.depth, rho_lo=task.rho_lo,
            rho_hi=task.rho_hi, priority=task.priority) for task in tasks]
        decisions, next_tasks = Adaptive.plan_rho_refinement_round(
            all_rows, plan_tasks, cfg, Adaptive.make_delta_grid(cfg))
    end

    decision_frame = isempty(decisions) ?
        DataFrame(rho_lo=Float64[], rho_mid=Float64[], rho_hi=Float64[],
            depth=Int[], width=Float64[], profile_anomaly=Any[],
            boundary_curve_error=Float64[], golden_ratio_log_error=Any[],
            fibonacci_bundle_size_error=Any[], boundary_families=Int[],
            action=String[], priority=Float64[]) : DataFrame(decisions)
    CSV.write(joinpath(current_path, "rho_refinement_round.csv"), decision_frame)
    depth_limits = count(decision -> hasproperty(decision, :action) &&
        decision.action == "depth_limit", decisions)
    if isempty(next_tasks)
        final_status = depth_limits == 0 ? "completed" : "completed_with_depth_limits"
        open(status_path, "w") do io
            println(io, "status=$final_status")
            println(io, "rho_rows=$(length(all_rows))")
            println(io, "depth_limit_intervals=$depth_limits")
        end
        println("COMPLETE\tstatus=$final_status\trho_rows=$(length(all_rows))\tdepth_limit_intervals=$depth_limits")
        return
    end

    additional = count(task -> !haskey(all_rows, task.rho), next_tasks)
    length(all_rows) + additional <= cfg[:max_rho_rows] ||
        error("Planned rho refinement would exceed max_rho_rows=$(cfg[:max_rho_rows]); raise the budget in a new campaign")
    next_index = current_index + 1
    next_path = round_path(root, next_index)
    ispath(next_path) && error("Next round already exists: $next_path")
    task_path = write_tasks(joinpath(next_path, "tasks.csv"), next_tasks)
    println("SUBMIT\t$next_index\t$task_path\t$(length(next_tasks))")
end

function campaign_status(config_path, root)
    cfg = load_config(config_path)
    root = abspath(root)
    verify_manifest(root, cfg, config_path)
    println("campaign_root=$root")
    for index in round_indices(root)
        path = round_path(root, index)
        tasks_path = joinpath(path, "tasks.csv")
        tasks = isfile(tasks_path) ? read_tasks(tasks_path) : NamedTuple[]
        rows = collect_round_rows(path, cfg)
        println("round=$index expected=$(length(tasks)) completed=$(length(rows))")
    end
    isfile(joinpath(root, "campaign_status.txt")) &&
        print(read(joinpath(root, "campaign_status.txt"), String))
end

function main(args=ARGS)
    length(args) >= 1 ||
        error("Usage: rho_array_campaign.jl start|resume|status <config.jl> <campaign-dir>")
    command = args[1]
    if command in ("start", "init") && length(args) == 3
        initialize_campaign(abspath(args[2]), args[3])
    elseif command == "resume" && length(args) == 3
        resume_campaign(abspath(args[2]), args[3])
    elseif command == "status" && length(args) == 3
        campaign_status(abspath(args[2]), args[3])
    else
        error("Usage: rho_array_campaign.jl start|resume|status <config.jl> <campaign-dir>")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
