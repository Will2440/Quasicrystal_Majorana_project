boundary_dir = normpath(joinpath(@__DIR__, "..", "..", "boundary_search"))
hybrid_dir = normpath(joinpath(@__DIR__, ".."))
cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))

kappa_mode = Symbol(get(ENV, "HYBRID_KAPPA_MODE", "mu0_surface"))
kappa_mode in (:mu0_surface, :two_delta_over_N, :fixed) ||
    error("HYBRID_KAPPA_MODE must be mu0_surface, two_delta_over_N, or fixed")
kappa_fixed = parse(Float64, get(ENV, "HYBRID_KAPPA_FIXED", "1e-5"))
isfinite(kappa_fixed) && kappa_fixed > 0 ||
    error("HYBRID_KAPPA_FIXED must be finite and positive")

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "hybrid_n500_full_$(kappa_mode)",
    :output_root => joinpath(hybrid_dir, "runs", "full_compute_campaign"),
    :run_root_pointer_file => joinpath(hybrid_dir, "runs", "latest_full_compute_run.txt"),
    :global_stop_file => joinpath(hybrid_dir, "STOP_REQUESTED"),

    :N => 500,
    :sweep_parameter => :Delta,
    :sweep_mode => :vary_t2,
    :t1_fixed => 1.0,
    :t2_fixed => 2.0,
    :Delta => 0.05,
    :rho_start => 1.0,
    :rho_max => 4.0,
    :n_rho_slices => 61,
    :rho_spacing_mode => :linear,
    :Delta_start => 1.0,
    :Delta_max => 0.001,
    :n_Delta_slices => 21,
    :Delta_spacing_mode => :exponential,
    :Delta_exponential_concentration => 4.0,
    :rho_range => (1.0, 4.0),
    :rho_seed_count => 61,
    :Delta_range => (1.0, 0.001),
    :Delta_seed_count => 21,
    :delta_audit_subdivisions => 0,
    :rho_max_step => 0.05,
    :rho_boundary_tolerance => 0.01,
    :rho_min_refinement_depth => 1,
    :rho_max_refinement_depth => 3,
    :max_rho_rows => 1000,

    :u_range => (0.0, 1.2),
    :u_baseline_points => 10_001,
    :mu_baseline_spacing_max => 1.875e-6,
    :transition_u_tol => 1e-7,
    :transition_max_refine_iters => 40,
    :Delta_onset_tol => 0.001,
    :Delta_onset_max_extra_slices => 10_000,
    :delta_onset_budget => 10_000,
    :max_points_per_slice => 1_000_000_000,
    :max_total_points => 100_000_000_000,

    :kappa_mode => kappa_mode,
    :kappa_fixed => kappa_fixed,
    :kappa_surface_path => joinpath(boundary_dir, "data", "kappa_mu0_surface_N500.csv"),
    :x0_count => 1,
    :storage_mode => :compact,
    :skip_trivial_interiors => true,
    :audit_points_per_interval => 5,
    :q_skip_min_consecutive => 3,
    :spectral_seed_window_factor => 1.0,
    :spectral_seed_min_window => 1e-4,
    :points_per_spectral_edge => 5,
    :gap_label_p_range => -1:2,
    :gap_label_q_max => 50,
    :gap_label_tolerance => 1.5 / 500,
    :gap_label_min_width => 1e-8,
    :golden_ratio_priority_weight => 0.25,
    :fibonacci_priority_weight => 0.25,

    :n_eval_workers => 24,
    :blas_threads => 1,
    :progress_log_every_points => 1_000_000,
))

cfg
