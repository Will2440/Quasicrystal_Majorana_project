include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_spatial_center_rho3_8_kappa_3_832e-6",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 1.2e-4,
        :kappa_mode => :user_defined,
        :kappas => [3.831902411864497e-6],
        :x0_count => 1,
        :topological_fraction => 0.5,
    ))
run_diagnostic_rho_array(cfg, [3.8])
