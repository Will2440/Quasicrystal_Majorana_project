include(joinpath(@__DIR__, "common.jl"))

cfg = diagnostic_config("diag_skip_full_reference",
    Dict{Symbol,Any}(
        :Delta_start => 0.03,
        :Delta_max => 0.02,
        :n_Delta_slices => 4,
        :Delta_spacing_mode => :linear,
        :Delta_onset_max_extra_slices => 1_000,
        :mu_baseline_spacing_max => 1.2e-4,
    ))
run_diagnostic_rho_array(cfg, DIAGNOSTIC_RHO_VALUES)
