include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_spatial_refine_gap_rho4_5_positions_kappa_midpoint",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 2.0e-5,
        :u_range => (1.0568, 1.0576),
        :u_baseline_points => 301,
        :kappa_mode => :user_defined,
        :kappas => [2.9520365875e-6],
        :x0_count => 5,
        :x0_alpha => 0.125,
        :topological_fraction => 0.5,
    ))
run_diagnostic_rho_array(cfg, [4.0])
