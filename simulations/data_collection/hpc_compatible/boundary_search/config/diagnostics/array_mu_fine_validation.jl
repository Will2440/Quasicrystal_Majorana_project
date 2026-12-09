include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu_fine_validation",
    Dict{Symbol,Any}(:mu_baseline_spacing_max => 1.2e-4))
run_diagnostic_rho_array(cfg, [3.4, 4.0])
