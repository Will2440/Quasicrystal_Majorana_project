using Printf: @sprintf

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
    cfg[:run_name] = "$(cfg[:run_name])_array$(array_id)_$(range_label)_task$(task_id)"
    cfg[:run_root_pointer_file] = "$(cfg[:run_root_pointer_file]).array$(array_id)_task$(task_id)"
    return cfg
end