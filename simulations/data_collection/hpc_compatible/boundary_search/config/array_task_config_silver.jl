include(joinpath(@__DIR__, "..", "core", "array_config.jl"))

base_config = joinpath(@__DIR__, "default_config.jl")
fixed_parameter = :rho
fixed_values = collect(1.0:0.05:4.0)    # [1.5, 2.0, 3.0] 

cfg = include(base_config)
cfg isa Dict{Symbol,Any} || error("Base configuration must return a Dict{Symbol,Any}")
merge!(cfg, Dict{Symbol,Any}(
    :sweep_parameter => :Delta,
    # :sweep_mode => :vary_t2,
    # :t1_fixed => 1.0,
    # :t2_fixed => 2.0,
    # :Delta => 0.05,
    # :rho_start => 1.0,
    # :rho_max => 10.0,
    # :n_rho_slices => 101,
    # :rho_spacing_mode => :log,  # :linear or :log
    # :rho_log_concentration => 4.0,
    :Delta_start => 1.0,
    :Delta_max => 0.001,
    :n_Delta_slices => 11,
    :Delta_spacing_mode => :exponential,  # :linear or :exponential
    :Delta_exponential_concentration => 4.0,
    :u_range => (0.0, 1.2),
    :u_baseline_points => 100_001,
    :u_baseline_scale_factor => 1.0, #2.5,
    :Delta_onset_tol => 0.001,
    :kappa_mode => :two_delta_over_N, # :fixed, :two_delta_over_N, :mu0_surface
    :kappas => [1e-5],
))

task_id = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
array_id = ENV["SLURM_ARRAY_JOB_ID"]
configure_array_task(cfg, fixed_parameter, fixed_values, task_id, array_id)