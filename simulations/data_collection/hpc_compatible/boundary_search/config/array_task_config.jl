include(joinpath(@__DIR__, "..", "core", "array_config.jl"))

base_config = joinpath(@__DIR__, "default_config.jl")
fixed_parameter = :Delta
fixed_values = [0.01, 0.02, 0.05, 0.1]

cfg = include(base_config)
cfg isa Dict{Symbol,Any} || error("Base configuration must return a Dict{Symbol,Any}")
merge!(cfg, Dict{Symbol,Any}(
    :sweep_parameter => :rho,
    :rho_start => 1.0,
    :rho_max => 10.0,
    :n_rho_slices => 101,
))

task_id = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
array_id = ENV["SLURM_ARRAY_JOB_ID"]
configure_array_task(cfg, fixed_parameter, fixed_values, task_id, array_id)