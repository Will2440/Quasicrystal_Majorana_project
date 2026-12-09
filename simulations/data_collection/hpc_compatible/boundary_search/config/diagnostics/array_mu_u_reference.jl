include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_mu_u_reference")
run_diagnostic_rho_array(cfg, DIAGNOSTIC_RHO_VALUES)
