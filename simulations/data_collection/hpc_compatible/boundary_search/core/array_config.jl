using Dates
using Printf: @sprintf

function shared_array_output_root(output_root::AbstractString, run_name::AbstractString, array_id::AbstractString)
    root = abspath(output_root)
    mkpath(root)
    registry = joinpath(root, ".array_batches")
    mkpath(registry)
    record = joinpath(registry, "$array_id.root")
    lock_directory = "$record.lock"

    function read_root()
        batch_root = strip(read(record, String))
        isabspath(batch_root) && isdir(batch_root) ||
            error("Invalid shared output root recorded for Slurm array $array_id: $batch_root")
        return batch_root
    end

    isfile(record) && return read_root()
    deadline = time() + 300
    while time() < deadline
        isfile(record) && return read_root()
        acquired = false
        try
            mkdir(lock_directory)
            acquired = true
        catch error
            isdir(lock_directory) || rethrow(error)
        end
        if acquired
            temporary_record = ""
            batch_root = ""
            published = false
            try
                isfile(record) && return read_root()
                timestamp = Dates.format(now(), "yy-mm-dd-HH-MM-SS")
                base = joinpath(root, "$(run_name)_array_$(timestamp)_$(array_id)")
                batch_root = base
                suffix = 1
                while ispath(batch_root)
                    batch_root = "$(base)_$(suffix)"
                    suffix += 1
                end
                mkdir(batch_root)
                temporary_record = joinpath(registry, ".$array_id.$(getpid()).tmp")
                open(temporary_record, "w") do io
                    println(io, batch_root)
                end
                mv(temporary_record, record)
                published = true
                return batch_root
            finally
                !isempty(temporary_record) && isfile(temporary_record) && rm(temporary_record)
                !published && !isempty(batch_root) && isdir(batch_root) && !isfile(record) &&
                    rm(batch_root; recursive=true)
                rm(lock_directory)
            end
        end
        sleep(0.1)
    end
    error("Timed out waiting for the shared output root for Slurm array $array_id. " *
        "Check for a stale lock directory at $lock_directory before retrying.")
end

function configure_array_task(cfg::Dict{Symbol,Any}, parameter::Symbol, fixed_values, task_id::Int, array_id::AbstractString)
    values = Float64.(collect(fixed_values))
    !isempty(values) && all(value -> isfinite(value) && value > 0, values) ||
        error("Array fixed values must be nonempty, finite and positive")
    1 <= task_id <= length(values) || error("Array task ID $task_id is outside 1:$(length(values))")
    occursin(r"^\d+$", array_id) || error("Invalid Slurm array job ID: $array_id")
    parameter in (:rho, :Delta, :t1_fixed, :t2_fixed) || error("Unsupported array fixed parameter: $parameter")
    if cfg[:sweep_parameter] == :rho
        parameter == :Delta ||
            (parameter == :t1_fixed && cfg[:sweep_mode] == :vary_t2) ||
            (parameter == :t2_fixed && cfg[:sweep_mode] == :vary_t1) ||
            error("$parameter is not fixed in this rho sweep")
    elseif cfg[:sweep_parameter] == :Delta
        parameter in (:rho, :t1_fixed, :t2_fixed) || error("$parameter is not fixed in a Delta sweep")
    else
        error("Unsupported sweep parameter: $(cfg[:sweep_parameter])")
    end
    if haskey(cfg, :u_baseline_scale_factor)
        factor = cfg[:u_baseline_scale_factor]
        factor isa Real && isfinite(factor) && factor >= 1 ||
            error("u_baseline_scale_factor must be finite and at least 1")
        scale_parameter = parameter == :rho ? :Delta : parameter == :Delta ? :rho : nothing
        scale_parameter === nothing || scale_parameter == cfg[:sweep_parameter] ||
            error("u_baseline_scale_parameter must match the sweep parameter")
        cfg[:u_baseline_scale_parameter] = scale_parameter
    end
    if parameter == :rho
        rho = values[task_id]
        mode = cfg[:sweep_mode]
        if mode == :vary_t2
            t1 = cfg[:t1_fixed]
            t1 isa Real && isfinite(t1) && t1 > 0 || error("t1_fixed must be finite and positive")
            t2 = rho * t1
            isfinite(t2) && t2 > 0 || error("Derived t2_fixed must be finite and positive")
            cfg[:t2_fixed] = t2
        elseif mode == :vary_t1
            t2 = cfg[:t2_fixed]
            t2 isa Real && isfinite(t2) && t2 > 0 || error("t2_fixed must be finite and positive")
            t1 = t2 / rho
            isfinite(t1) && t1 > 0 || error("Derived t1_fixed must be finite and positive")
            cfg[:t1_fixed] = t1
        else
            error("Invalid sweep_mode: $mode")
        end
    else
        cfg[parameter] = values[task_id]
    end
    cfg[:array_metadata] = (parameter=parameter, values=values, task_id=task_id, array_id=String(array_id))
    range_label = "$(parameter)_$(@sprintf("%.6g", first(values)))-$(@sprintf("%.6g", last(values)))-$(length(values))"
    base_run_name = String(cfg[:run_name])
    cfg[:output_root] = shared_array_output_root(String(cfg[:output_root]), base_run_name, array_id)
    cfg[:run_name] = "$(cfg[:run_name])_array$(array_id)_$(range_label)_task$(task_id)"
    cfg[:run_root_pointer_file] = "$(cfg[:run_root_pointer_file]).array$(array_id)_task$(task_id)"
    return cfg
end