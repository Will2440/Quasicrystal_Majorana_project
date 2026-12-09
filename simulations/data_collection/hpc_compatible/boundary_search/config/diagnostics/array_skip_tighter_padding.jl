include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_skip_tighter_padding",
    Dict{Symbol,Any}(
        :Delta_start => 0.03,
        :Delta_max => 0.02,
        :n_Delta_slices => 4,
        :Delta_spacing_mode => :linear,
        :Delta_onset_max_extra_slices => 1_000,
        :mu_baseline_spacing_max => 1.2e-4,
        :skip_trivial_interiors => true,
        :boundary_padding_min => 0.005,
        :boundary_padding_max => 0.02,
        :audit_points_per_interval => 5,
    ))
run_diagnostic_rho_array(cfg, DIAGNOSTIC_RHO_VALUES)
