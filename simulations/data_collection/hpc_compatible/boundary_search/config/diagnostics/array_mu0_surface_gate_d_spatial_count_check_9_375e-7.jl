include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("gate_d_spatial_count_check_9_375e-7",
    Dict{Symbol,Any}(
        :Delta_start => 0.001,
        :Delta_max => 0.001,
        :n_Delta_slices => 1,
        :mu_baseline_spacing_max => 9.375e-7,
        :transition_u_tol => 1e-7,
        :kappa_mode => :mu0_surface,
        :skip_trivial_interiors => false,
        :storage_mode => :compact,
        :x0_count => 3,
        :x0_alpha => 0.125,
        :topological_fraction => 0.5,
        :n_eval_workers => 12,
    ))
run_diagnostic_rho_array(cfg, [3.6, 3.65])
