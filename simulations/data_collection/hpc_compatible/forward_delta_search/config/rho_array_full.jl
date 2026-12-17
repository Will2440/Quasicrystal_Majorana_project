const FULL_RHO_VALUES = [1.0, 1.005, 1.01, 1.025, 1.05, 1.075, 1.1]

function full_rho_array_config(N::Integer)
    N > 0 && iseven(N) || error("N must be a positive even integer")
    return Dict{Symbol,Any}(
        :N => Int(N),
        :rho_values => copy(FULL_RHO_VALUES),
        :delta_min => 1e-5,
        :delta_max => 0.02,
        :delta_count => 121,
        :seed_points_per_window => 9,
        :high_mu_seed_points => 209,
        :workers => 12,
        :max_points_per_slice => max(250_000, 250 * Int(N)),
        :max_total_points => max(10_000_000, 10_000 * Int(N)),
    )
end

full_rho_array_config(parse(Int, get(ENV, "FDS_SYSTEM_SIZE", "1000")))
