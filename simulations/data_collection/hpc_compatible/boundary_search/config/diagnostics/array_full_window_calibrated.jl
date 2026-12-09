include(joinpath(@__DIR__, "common.jl"))

fixed_values = collect(1.0:0.05:4.0)
cfg = diagnostic_config("clean_window_calibrated",
    Dict{Symbol,Any}(
        :Delta_start => 1.0,
        :Delta_max => 0.001,
        :n_Delta_slices => 11,
        :Delta_spacing_mode => :exponential,
        :Delta_exponential_concentration => 4.0,
        :Delta_onset_tol => 0.001,
        :Delta_onset_max_extra_slices => 10_000,
        :u_baseline_points => 10_001,
        :mu_baseline_spacing_max => 2.4e-4,
        :skip_trivial_interiors => true,
        :boundary_padding_min => 0.01,
        :boundary_padding_max => 0.03,
        :audit_points_per_interval => 5,
        :kappa_mode => :user_defined,
        :kappas => [1e-5],
        :storage_mode => :compact,
    ))
run_diagnostic_rho_array(cfg, fixed_values)
