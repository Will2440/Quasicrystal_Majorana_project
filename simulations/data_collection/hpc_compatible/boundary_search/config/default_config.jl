boundary_dir = normpath(joinpath(@__DIR__, ".."))
hpc_dir = normpath(joinpath(boundary_dir, ".."))

Dict{Symbol,Any}(
    :run_name => "boundary_search",
    :output_root => joinpath(boundary_dir, "runs"),
    :sequence_bson_path => joinpath(hpc_dir, "serial_batch", "batch_params", "sequences", "literal", "slopes_N10000_literal_0.41421_phason_0.41421-1-0.41421_mapto(2, 1).bson"),
    :target_slope => 2 / (1 + sqrt(5)),
    :slope_tolerance => 0.001,
    :target_phason => 2 / (1 + sqrt(5)),
    :phason_tolerance => 1e-4,
    :sequence_selection_mode => :closest,

    :N => 500,
    # Gap-appearance directions: rho >= 1 increasing, rho <= 1 decreasing, or Delta decreasing.
    # rho_max and Delta_max are final endpoints; rho and Delta must stay positive.
    :sweep_parameter => :rho,
    :sweep_mode => :vary_t2,
    :t1_fixed => 1.0,
    :t2_fixed => 2.0,
    :Delta => 0.05,
    :rho_start => 1.0,
    :rho_max => 10.0,
    :n_rho_slices => 101,
    :rho_spacing_mode => :log,  # :linear or :log
    :rho_log_concentration => 4.0,
    :Delta_start => 1.0,
    :Delta_max => 0.01,
    :n_Delta_slices => 11,
    :Delta_spacing_mode => :exponential,  # :linear or :exponential
    :Delta_exponential_concentration => 4.0,
    :u_range => (0.0, 1.2),

    :x0_alpha => 0.125 / 4,
    :x0_count => 1,
    :skip_mu0_localizer => true,
    :kappa_mode => :fixed, # :fixed, :two_delta_over_N, :mu0_surface
    :kappa_fixed => 1e-5,
    :kappa_surface_path => joinpath(boundary_dir, "data", "kappa_mu0_surface_N500.csv"),

    :calc_invariant => true,
    :calc_lowest_evals => false,
    :storage_mode => :compact, # :compact (JLD2) or :verbose (CSV and JLD2)

    :n_lowest_evals => 4,
    :kk_tol => 1e-8,
    :kk_maxiter => 300,
    :topological_threshold => 0.5,
    :topological_fraction => 0.5,

    :u_baseline_points => 10_001,
    :u_refine_points_per_prediction => 21,
    :transition_u_tol => 1e-4,
    :transition_max_refine_iters => 40,
    :rho_onset_tol => 0.01,
    :rho_onset_max_extra_slices => 1000,
    :Delta_onset_tol => 0.0001,
    :Delta_onset_max_extra_slices => 10_000,
    :max_points_per_slice => 1_000_000_000,
    :max_total_points => 100_000_000_000,

    :confidence_min_history => 3,
    :confidence_max_residual => 0.01,
    :boundary_padding_min => 0.01,
    :boundary_padding_max => 0.03,
    :audit_points_per_interval => 5,
    :skip_trivial_interiors => true, # skip interior points that are determined trivial by boundaries
    :momentum_enabled => true,
    :momentum_min_history => 3,
    :momentum_damping => 0.2,
    :momentum_max_shift_fraction => 0.02,
    :track_match_base_tolerance_fraction => 0.01,
    :track_match_max_tolerance_fraction => 0.05,
    :track_match_step_scale => 1.5,
    :track_unmatched_penalty => 0.75,
    :track_max_missed_slices => 1,

    :n_eval_workers => 24,
    :progress_log_every_points => nothing,
    :blas_threads => 1,
    :global_stop_file => joinpath(boundary_dir, "STOP_REQUESTED"),
    :run_root_pointer_file => joinpath(boundary_dir, "runs", "latest_run_root.txt"),
)