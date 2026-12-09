using Test
using DataFrames

include(joinpath(@__DIR__, "..", "analyze_mp_logodds_trends.jl"))

@testset "Log-odds MP trends" begin
    sizes = [100, 200, 300, 400]
    for (rate, expected_phase) in ((-0.004, 1), (0.003, 0))
        mp = [-1 / (1 + exp(0.25 + rate * L)) for L in sizes]
        result = logodds_trend(DataFrame(mu=fill(1.0, length(sizes)), N=sizes, mp=mp))
        @test result.logodds_slope_dz_dL ≈ rate
        @test result.logodds_phase == expected_phase
        @test result.logodds_direction_agreement == 1.0
    end

    limited = DataFrame(
        mu=fill(2.0, 7), N=100:100:700,
        mp=[-1.0, -0.9999999, -0.5, -0.2, 0.0, 0.1, NaN],
    )
    result = logodds_trend(limited)
    @test ismissing(result.logodds_slope_dz_dL)
    @test ismissing(result.logodds_phase)
    @test (result.n_usable, result.n_near_boundary, result.n_outside_bounds, result.n_nonfinite) ==
          (2, 3, 1, 1)

    flat = DataFrame(mu=fill(3.0, 3), N=[100, 200, 300], mp=fill(-0.5, 3))
    @test ismissing(logodds_trend(flat).logodds_phase)

    comparison = DataFrame(
        mu=[0.0, 0.1, 0.2, 0.3],
        original_phase=[1, 1, 0, 0],
        logodds_phase=Union{Missing,Int}[1, missing, 0, 0],
    )
    brackets = phase_transition_brackets(comparison)
    @test nrow(brackets) == 2
    @test (brackets.mu_low[1], brackets.mu_high[1], brackets.unclassified_between[1]) ==
          (0.1, 0.2, 0)
    @test (brackets.mu_low[2], brackets.mu_high[2], brackets.unclassified_between[2]) ==
          (0.0, 0.2, 1)
end
