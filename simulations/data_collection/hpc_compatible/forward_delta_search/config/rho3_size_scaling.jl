function rho3_size_scaling_config(N::Integer)
    N > 0 && iseven(N) || error("N must be a positive even integer")
    return Dict{Symbol,Any}(
        :N => Int(N),
        :rho => 3.0,
        :skip_mu0_localizer => true,
        :delta_min => 1e-4,
        :delta_max => 0.02,
        :delta_count => 33,
        :seed_points_per_window => 9,
        :workers => 12,
        :max_points_per_slice => max(250_000, 250 * Int(N)),
        :max_total_points => max(10_000_000, 10_000 * Int(N)),
    )
end
