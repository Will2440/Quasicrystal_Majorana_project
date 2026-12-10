cfg = include(joinpath(@__DIR__, "test_partition.jl"))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "hybrid_n500_pilot",
    :run_root_pointer_file => joinpath(@__DIR__, "..", "runs", "latest_n500_pilot.txt"),

    :N => 500,
    :rho_range => (1.9, 2.1),
    :rho_seed_count => 2,
    :rho_min_refinement_depth => 1,
    :rho_max_refinement_depth => 1,
    :max_rho_rows => 4,
    :rho_max_step => 0.2,

    :Delta_range => (0.2, 0.1),
    :Delta_seed_count => 5,
    :delta_audit_subdivisions => 0,
    :delta_onset_budget => 8,
    :Delta_onset_tol => 0.005,

    :gap_label_tolerance => 1.5 / 500,
    :n_eval_workers => 2,
    :max_points_per_slice => 2_000,
    :max_total_points => 30_000,
))

cfg
