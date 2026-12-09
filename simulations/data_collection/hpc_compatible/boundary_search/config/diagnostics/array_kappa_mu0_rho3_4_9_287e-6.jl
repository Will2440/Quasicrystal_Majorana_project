include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_kappa_mu0_rho3_4_9_287e-6",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :user_defined,
        :kappas => [9.28734700e-6],
    ))
run_diagnostic_rho_array(cfg, [3.4])
