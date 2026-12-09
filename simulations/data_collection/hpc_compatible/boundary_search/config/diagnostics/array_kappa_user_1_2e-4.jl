include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_kappa_user_1_2e-4",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :user_defined,
        :kappas => [1.2e-4],
    ))
run_diagnostic_rho_array(cfg, [3.4, 4.0])
