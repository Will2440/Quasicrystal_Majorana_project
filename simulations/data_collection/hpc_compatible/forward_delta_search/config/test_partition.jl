boundary_dir = normpath(joinpath(@__DIR__, "..", "..", "boundary_search"))
cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
workspace = normpath(joinpath(@__DIR__, ".."))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "forward_delta_test",
    :output_root => joinpath(workspace, "runs"),
    :run_root_pointer_file => joinpath(workspace, "runs", "latest_run_root.txt"),
    :global_stop_file => joinpath(workspace, "STOP_REQUESTED"),

    :N => 64,
    :rho => 1.5,
    :sweep_parameter => :Delta,
    :sweep_mode => :vary_t2,
    :t1_fixed => 1.0,
    :t2_fixed => 1.5,
    :Delta => 0.02,
    :Delta_min => 0.02,
    :Delta_max => 0.08,
    :Delta_start => 0.02,
    :Delta_seed_count => 3,
    :Delta_spacing_mode => :log,
    :u_range => (0.0, 1.2),

    :kappa_mode => :two_delta_over_N,
    :calc_invariant => true,
    :calc_lowest_evals => false,
    :storage_mode => :compact,

    :u_baseline_points => 17,
    :u_refine_points_per_prediction => 5,
    :transition_u_tol => 0.01,
    :transition_max_refine_iters => 12,
    :max_points_per_slice => 2_000,
    :max_total_points => 30_000,
    :audit_points_per_interval => 0,
    :skip_trivial_interiors => false,

    :seed_window_factor => 2.0,
    :seed_min_window => 0.001,
    :seed_points_per_window => 3,
    :reference_stride => 1,
    :reference_u_baseline_points => 41,
    :reference_mu_spacing_max => 0.05,
    :onset_delta_tol => 0.03,
    :onset_probe_budget => 2,
    :reference_match_tolerance_mu => 0.02,

    :n_eval_workers => 2,
    :blas_threads => 1,
    :progress_log_every_points => 1_000,
))

cfg
