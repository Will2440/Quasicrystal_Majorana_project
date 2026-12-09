include(joinpath(@__DIR__, "..", "..", "core", "array_config.jl"))

const DIAGNOSTIC_RHO_VALUES = [3.4, 3.6, 3.8, 4.0]
const DIAGNOSTIC_DELTA = 0.02

function diagnostic_config(run_name::AbstractString, overrides::Dict{Symbol,Any}=Dict{Symbol,Any}())
    cfg = include(joinpath(@__DIR__, "..", "default_config.jl"))
    cfg isa Dict{Symbol,Any} || error("Base configuration must return a Dict{Symbol,Any}")
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => String(run_name),
        :sweep_parameter => :Delta,
        :Delta_start => DIAGNOSTIC_DELTA,
        :Delta_max => DIAGNOSTIC_DELTA,
        :n_Delta_slices => 1,
        :Delta_spacing_mode => :linear,
        :u_range => (0.0, 1.2),
        :u_baseline_points => 10_001,
        :mu_baseline_spacing_max => nothing,
        :skip_trivial_interiors => false,
        :kappa_mode => :user_defined,
        :kappas => [1e-5],
        :calc_invariant => true,
        :calc_lowest_evals => false,
        :storage_mode => :verbose,
    ))
    merge!(cfg, overrides)
    return cfg
end

function run_diagnostic_rho_array(cfg::Dict{Symbol,Any}, fixed_values)
    if get(ENV, "BOUNDARY_ARRAY_COUNT_ONLY", "") == "1"
        println("BOUNDARY_ARRAY_TASK_COUNT=", length(fixed_values))
        return cfg
    end
    task_id = parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
    array_id = ENV["SLURM_ARRAY_JOB_ID"]
    return configure_array_task(cfg, :rho, fixed_values, task_id, array_id)
end
