function write_array_metadata(run_root, cfg)
    haskey(cfg, :array_metadata) || return nothing
    metadata = cfg[:array_metadata]
    open(joinpath(run_root, "array_values.txt"), "w") do io
        println(io, "Array job ID: ", metadata.array_id)
        println(io, "Task ID: ", metadata.task_id)
        println(io, "Fixed parameter: ", metadata.parameter)
        println(io, "This task's value: ", metadata.values[metadata.task_id])
        println(io, "Planned values (task ID, value):")
        for (index, value) in enumerate(metadata.values)
            println(io, index, "\t", value)
        end
        println(io, "\nEffective configuration (task-specific):")
        for key in sort!(collect(keys(cfg)); by=string)
            println(io, "  ", key, " = ", repr(cfg[key]))
        end
    end
    return nothing
end