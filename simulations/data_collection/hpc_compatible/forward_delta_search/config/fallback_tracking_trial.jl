function fallback_tracking_trial_config(N::Integer)
    N > 0 && iseven(N) || error("N must be a positive even integer")
    return Dict{Symbol,Any}(
        :N => Int(N),
        :rho_values => collect(range(1.0, 3.0; length=9)),
        :delta_min => 1e-5,
        :delta_max => 0.02,
        :delta_count => 9,
        :u_points => 31,
        :x0_count => 3,
    )
end

fallback_tracking_trial_config(
    parse(Int, get(ENV, "FDS_SYSTEM_SIZE", "500")))
