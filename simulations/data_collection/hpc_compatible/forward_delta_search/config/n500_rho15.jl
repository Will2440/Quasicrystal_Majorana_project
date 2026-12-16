boundary_dir = normpath(joinpath(@__DIR__, "..", "..", "boundary_search"))
cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
workspace = normpath(joinpath(@__DIR__, ".."))

rho = 1.5
t1, t2 = BoundarySearch.DynamicBandwidth.tpair_from_rho(rho;
    sweep_mode=:vary_t2, t1_fixed=1.0, t2_fixed=rho)

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "forward_delta_N500_rho1p5",
    :output_root => joinpath(workspace, "runs"),
    :run_root_pointer_file => joinpath(workspace, "runs", "latest_run_root.txt"),
    :global_stop_file => joinpath(workspace, "STOP_REQUESTED"),

    :N => 500,
    :rho => rho,
    :sweep_parameter => :Delta,
    :sweep_mode => :vary_t2,
    :t1_fixed => t1,
    :t2_fixed => t2,
    :Delta => 0.001,
    :Delta_min => 0.001,
    :Delta_max => 0.3,
    :Delta_start => 0.001,
    :Delta_seed_count => 41,
    :Delta_spacing_mode => :log,
    :u_range => (0.0, 1.2),

    :kappa_mode => :mu0_surface,
    :kappa_surface_path => joinpath(boundary_dir, "data",
        "kappa_mu0_surface_N500.csv"),
    :x0_count => 1,
    :calc_invariant => true,
    :calc_lowest_evals => false,
    :storage_mode => :compact,

    :u_baseline_points => 81,
    :u_refine_points_per_prediction => 9,
    :transition_u_tol => 2e-4,
    :transition_max_refine_iters => 32,
    :max_points_per_slice => 20_000,
    :max_total_points => 2_000_000,
    :audit_points_per_interval => 0,
    :skip_trivial_interiors => false,

    :seed_window_factor => 2.0,
    :seed_min_window => 5e-4,
    :seed_points_per_window => 5,
    :reference_stride => 10,
    :reference_u_baseline_points => 101,
    :reference_mu_spacing_max => 0.001,
    :onset_delta_tol => 0.001,
    :onset_probe_budget => 32,
    :reference_match_tolerance_mu => 0.01,

    :n_eval_workers => 4,
    :blas_threads => 1,
    :progress_log_every_points => nothing,
))

cfg
