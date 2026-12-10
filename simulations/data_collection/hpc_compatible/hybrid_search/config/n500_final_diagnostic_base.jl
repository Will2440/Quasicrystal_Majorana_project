cfg = include(joinpath(@__DIR__, "n500_pilot_base.jl"))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "hybrid_n500_final_diagnostic",
    :rho_range => (2.099, 2.1),
    :rho_seed_count => 2,
    :rho_min_refinement_depth => 1,
    :rho_max_refinement_depth => 1,
    :max_rho_rows => 4,

    :Delta_range => (0.2, 0.1),
    :Delta_seed_count => 4,
    :delta_audit_subdivisions => 0,
    :delta_onset_budget => 6,

    :u_baseline_points => 121,
    :mu_baseline_spacing_max => 0.01,
    :max_total_points => 100_000,
))

cfg
