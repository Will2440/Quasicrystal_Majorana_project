config = include(joinpath(@__DIR__, "rho_array_full.jl"))
config[:kappa_mode] = :two_delta_over_reference_N
config[:kappa_reference_N] = 500
config
