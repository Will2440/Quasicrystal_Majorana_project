include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_kappa_delta_over_L",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :two_delta_over_N,
    ))
run_diagnostic_rho_array(cfg, [3.4, 4.0])
