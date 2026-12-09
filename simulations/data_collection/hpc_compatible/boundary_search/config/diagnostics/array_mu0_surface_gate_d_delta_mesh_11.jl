include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("gate_d_delta_mesh_11",
    Dict{Symbol,Any}(
        :Delta_start => 0.02,
        :Delta_max => 0.001,
        :n_Delta_slices => 11,
        :Delta_spacing_mode => :exponential,
        :Delta_exponential_concentration => 4.0,
        :Delta_onset_tol => 0.001,
        :Delta_onset_max_extra_slices => 10_000,
        :mu_baseline_spacing_max => 7.5e-6,
        :transition_u_tol => 1e-7,
        :kappa_mode => :mu0_surface,
        :skip_trivial_interiors => false,
        :storage_mode => :compact,
        :n_eval_workers => 12,
    ))
run_diagnostic_rho_array(cfg, [3.4, 3.8, 4.0])
