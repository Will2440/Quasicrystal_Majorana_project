include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu0_surface_mu_6e-5",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 6e-5,
        :kappa_mode => :mu0_surface,
        :n_eval_workers => 12,
    ))
run_diagnostic_rho_array(cfg, [3.4, 3.8, 4.0])
