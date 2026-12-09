include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_spatial_x0_rho3_6_5_positions_kappa_5_019e-6",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :user_defined,
        :kappas => [5.018688796324617e-6],
        :x0_count => 5,
        :x0_alpha => 0.125,
        :topological_fraction => 0.5,
    ))
run_diagnostic_rho_array(cfg, [3.6])
