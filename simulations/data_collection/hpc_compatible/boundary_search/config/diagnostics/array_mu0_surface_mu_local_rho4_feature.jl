include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu0_surface_mu_local_rho4_feature",
    Dict{Symbol,Any}(
        :u_range => (1.0536414029914594, 1.0538341080897720),
        :u_baseline_points => 501,
        :mu_baseline_spacing_max => 3e-6,
        :transition_u_tol => 1e-8,
        :kappa_mode => :mu0_surface,
        :n_eval_workers => 12,
    ))
run_diagnostic_rho_array(cfg, [4.0])
