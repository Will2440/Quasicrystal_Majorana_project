include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_kappa_user_2e-5",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :user_defined,
        :kappas => [2e-5],
    ))
run_diagnostic_rho_array(cfg, [3.4, 4.0])
