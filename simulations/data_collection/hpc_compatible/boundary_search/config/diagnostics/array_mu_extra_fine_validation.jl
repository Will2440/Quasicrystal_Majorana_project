include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu_extra_fine_validation",
    Dict{Symbol,Any}(:mu_baseline_spacing_max => 6e-5))
run_diagnostic_rho_array(cfg, [3.8, 4.0])
