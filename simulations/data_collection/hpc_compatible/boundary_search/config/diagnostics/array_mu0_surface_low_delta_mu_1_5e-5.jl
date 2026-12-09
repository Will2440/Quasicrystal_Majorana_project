include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu0_surface_low_delta_mu_1_5e-5",
    Dict{Symbol,Any}(
        :Delta_start => 0.001,
        :Delta_max => 0.001,
        :n_Delta_slices => 1,
        :mu_baseline_spacing_max => 1.5e-5,
        :transition_u_tol => 1e-7,
        :kappa_mode => :mu0_surface,
        :n_eval_workers => 12,
    ))
run_diagnostic_rho_array(cfg, [3.4, 3.8, 4.0])
