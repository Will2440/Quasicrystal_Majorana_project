include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_spatial_refine_gap_rho3_4_5_positions",
    Dict{Symbol,Any}(
        :mu_baseline_spacing_max => 2.0e-5,
        :u_range => (1.047467756614, 1.048267756614),
        :u_baseline_points => 301,
        :kappa_mode => :fixed,
        :kappas => [6.6338192842065075e-6],
        :x0_count => 5,
        :x0_alpha => 0.125,
        :topological_fraction => 0.5,
    ))
run_diagnostic_rho_array(cfg, [3.4])
