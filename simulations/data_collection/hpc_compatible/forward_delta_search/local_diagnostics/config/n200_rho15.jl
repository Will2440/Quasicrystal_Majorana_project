boundary_dir = normpath(joinpath(@__DIR__, "..", "..", "..", "boundary_search"))
cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
local_root = normpath(joinpath(@__DIR__, ".."))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "forward_delta_local_N200_rho1p5",
    :output_root => joinpath(local_root, "runs"),
    :run_root_pointer_file => joinpath(local_root, "runs", "latest_run_root.txt"),
    :global_stop_file => joinpath(local_root, "STOP_REQUESTED"),

    :N => 200,
    :rho => 1.5,
    :sweep_parameter => :Delta,
    :sweep_mode => :vary_t2,
    :t1_fixed => 1.0,
    :t2_fixed => 1.5,
    :Delta => 1e-4,
    :Delta_min => 1e-4,
    :Delta_max => 0.02,
    :Delta_start => 1e-4,
    :Delta_seed_count => 7,
    :Delta_spacing_mode => :log,
    :u_range => (0.0, 1.2),

    :kappa_mode => :two_delta_over_N,
    :calc_invariant => true,
    :calc_lowest_evals => false,
    :storage_mode => :compact,

    :u_baseline_points => 41,
    :u_refine_points_per_prediction => 9,
    :transition_u_tol => 0.001,
    :transition_max_refine_iters => 24,
    :max_points_per_slice => 20_000,
    :max_total_points => 150_000,
    :audit_points_per_interval => 0,
    :skip_trivial_interiors => false,

    :seed_window_factor => 2.0,
    :seed_min_window => 1e-5,
    :seed_points_per_window => 5,
    :reference_stride => 1,
    :reference_u_baseline_points => 101,
    :reference_mu_spacing_max => 2.5e-4,
    :onset_delta_tol => 0.001,
    :onset_probe_budget => 6,
    :reference_match_tolerance_mu => 0.01,

    :n_eval_workers => 10,
    :progress_log_every_points => 5_000,
))

cfg
