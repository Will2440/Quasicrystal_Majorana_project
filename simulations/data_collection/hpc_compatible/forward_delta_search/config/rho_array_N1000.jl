Dict{Symbol,Any}(
    :N => 1000,
    :rho_values => [1.0, 1.005, 1.01, 1.025, 1.05, 1.075, 1.1],
    :delta_min => 1e-5,
    :delta_max => 0.02,
    :delta_count => 121,
    :seed_points_per_window => 9,
    :high_mu_seed_points => 209,
    :workers => 12,
    :max_points_per_slice => 250_000,
    :max_total_points => 10_000_000,
)
)
