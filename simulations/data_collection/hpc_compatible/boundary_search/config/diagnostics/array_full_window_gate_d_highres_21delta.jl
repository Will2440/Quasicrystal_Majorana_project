include(joinpath(@__DIR__, "common.jl"))

fixed_values = collect(4.0:-0.05:1.0)
cfg = diagnostic_config("full_window_gate_d_highres_21delta",
    Dict{Symbol,Any}(
        :Delta_start => 1.0,
        :Delta_max => 0.001,
        :n_Delta_slices => 21,
        :Delta_spacing_mode => :exponential,
        :Delta_exponential_concentration => 4.0,
        :Delta_onset_tol => 0.001,
        :Delta_onset_max_extra_slices => 10_000,
        :mu_baseline_spacing_max => 1.875e-6,
        :transition_u_tol => 1e-7,
        :kappa_mode => :mu0_surface,
        :skip_trivial_interiors => true,
        :x0_count => 1,
        :storage_mode => :compact,
        :n_eval_workers => 24,
    ))
run_diagnostic_rho_array(cfg, fixed_values)
