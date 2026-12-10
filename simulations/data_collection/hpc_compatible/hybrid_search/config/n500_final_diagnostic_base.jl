cfg = include(joinpath(@__DIR__, "n500_pilot_base.jl"))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "hybrid_n500_final_diagnostic",
    :rho_range => (2.099, 2.1),
    :rho_seed_count => 2,
    :rho_min_refinement_depth => 3,
    :rho_max_refinement_depth => 3,
    :max_rho_rows => 17,

    :Delta_range => (0.2, 0.1),
    :Delta_seed_count => 5,
    :delta_audit_subdivisions => 1,
    :delta_onset_budget => 32,

    :u_baseline_points => 121,
    :mu_baseline_spacing_max => 0.01,
    :max_total_points => 1_500_000,
))

cfg
