function rho3_size_scaling_config(N::Integer)
    N > 0 && iseven(N) || error("N must be a positive even integer")
    return Dict{Symbol,Any}(
        :N => Int(N),
        :rho => 3.0,
        :skip_mu0_localizer => true,
        :delta_min => 1e-5,
        :delta_max => 1.0,
        :delta_count => 121,
        :delta_refinement_count => 15,
        :seed_points_per_window => 9,
        :high_mu_seed_points => 209,
        :workers => 12,
        :max_points_per_slice => max(250_000, 250 * Int(N)),
        :max_total_points => max(10_000_000, 10_000 * Int(N)),
    )
end

function rho3_size_walltime_minutes(N::Integer, settings)
    N > 0 && iseven(N) || error("N must be a positive even integer")
    settings[:delta_count] > 0 ||
        error("delta_count must be positive for the walltime estimate")

    # Scale the slowest completed 33-frontier rho=3 run cubically in N.
    reference_seconds = 1508.3
    reference_N = 1500
    reference_frontiers = 33
    refinement_factor = 1.4
    safety_factor = 2.0
    estimate_seconds = reference_seconds * (N / reference_N)^3 *
        (settings[:delta_count] / reference_frontiers) *
        refinement_factor * safety_factor
    return clamp(ceil(Int, estimate_seconds / 60), 10, 18 * 60)
end
