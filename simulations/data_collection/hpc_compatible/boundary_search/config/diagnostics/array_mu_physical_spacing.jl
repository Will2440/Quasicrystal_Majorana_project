include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu_physical_spacing",
    Dict{Symbol,Any}(:mu_baseline_spacing_max => 2.4e-4))
run_diagnostic_rho_array(cfg, DIAGNOSTIC_RHO_VALUES)
