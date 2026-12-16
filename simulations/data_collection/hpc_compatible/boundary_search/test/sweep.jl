using Test, CSV, DataFrames

include(joinpath(@__DIR__, "..", "core", "kappa_surface.jl"))
include(joinpath(@__DIR__, "..", "core", "slice_search.jl"))
module DynamicBandwidth
end
include(joinpath(@__DIR__, "..", "core", "sweep.jl"))
using .SliceSearch
using .SliceSweep
using .KappaSurfaceLookup

@testset "rho grids" begin
    for (start, stop) in ((1.1, 4.0), (0.9, 0.1), (1.0, 4.0), (1.0, 0.1)), spacing in (:linear, :log)
        grid = build_rho_grid(start, stop, 11, spacing)
        @test length(grid) == 11
        @test first(grid) ≈ start
        @test last(grid) ≈ stop
        @test all(diff(grid) .* sign(stop - start) .> 0)
        @test build_rho_grid(start, start, 1, spacing) ≈ [start]
        @test build_rho_grid(start, stop, 1, spacing) ≈ [start]
    end
    @test build_rho_grid(0.9, 0.1, 5, :linear) ≈ [0.9, 0.7, 0.5, 0.3, 0.1]
    positions = range(0.0, 1.0; length=11)
    fractions = expm1.(4.0 .* positions) ./ expm1(4.0)
    expected_low = exp.(log(0.1) .+ (log(0.9) - log(0.1)) .* fractions)
    expected_high = exp.(log(1.1) .+ (log(4.0) - log(1.1)) .* (1 .- reverse(fractions)))
    @test build_rho_grid(0.9, 0.1, 11, :log) ≈ reverse(expected_low)
    @test build_rho_grid(1.1, 4.0, 11, :log) ≈ expected_high
    for (start, stop, count) in ((0.1, 0.9, 2), (4.0, 1.1, 2), (0.9, 1.1, 2),
                                  (1.1, 0.9, 2), (0.9, 1.0, 2),
                                  (0.1, 0.0, 2), (1.1, Inf, 2),
                                  (NaN, 2.0, 2), (1.1, 1.1, 2), (1.1, 2.0, 0))
        @test_throws ErrorException build_rho_grid(start, stop, count)
    end
    @test build_rho_grid(1.0, 1.0, 1) == [1.0]
    @test_throws ErrorException build_rho_grid(1.1, 2.0, 3, :log; concentration=0)
    @test_throws ErrorException build_rho_grid(1.1, 2.0, 3, :unknown)
    @test rho_progress(0.5, 0.9, 0.1) ≈ 0.5
    @test rho_progress(1.1, 1.1, 1.1) == 0.0
end

@testset "Delta grids" begin
    for spacing in (:linear, :log, :exponential)
        grid = build_delta_grid(1.0, 0.01, 11, spacing)
        @test length(grid) == 11
        @test first(grid) ≈ 1.0
        @test last(grid) ≈ 0.01
        @test all(diff(grid) .< 0)
        @test build_delta_grid(0.1, 0.1, 1, spacing) ≈ [0.1]
        @test build_delta_grid(1.0, 0.1, 1, spacing) ≈ [1.0]
    end
        @test build_delta_grid(1.0, 0.1, 5, :linear) ≈ collect(range(1.0, 0.1; length=5))
        @test build_delta_grid(1.0, 0.1, 5, :log) ≈ exp.(range(log(1.0), log(0.1); length=5))
        positions = range(1.0, 0.0; length=5)
        @test build_delta_grid(1.0, 0.1, 5, :exponential) ≈
                    0.1 .+ 0.9 .* expm1.(4.0 .* positions) ./ expm1(4.0)
    for (start, stop, count) in ((0.1, 1.0, 2), (1.0, 0.0, 2), (1.0, -0.1, 2),
                                  (Inf, 0.1, 2), (1.0, NaN, 2), (0.1, 0.1, 2), (1.0, 0.1, 0))
        @test_throws ErrorException build_delta_grid(start, stop, count)
    end
    @test_throws ErrorException build_delta_grid(1.0, 0.1, 3, :exponential; concentration=0)
    @test_throws ErrorException build_delta_grid(1.0, 0.1, 3, :unknown)
end

@testset "configuration and sweep dispatch" begin
    cfg = include(joinpath(@__DIR__, "..", "config", "default_config.jl"))
    @test isabspath(cfg[:sequence_bson_path])
    @test cfg[:skip_trivial_interiors] isa Bool
    @test sweep_grid(cfg) == build_rho_grid(cfg[:rho_start], cfg[:rho_max], cfg[:n_rho_slices], cfg[:rho_spacing_mode])
    @test sweep_progress(cfg[:rho_start], cfg) == 0.0
    @test sweep_progress(cfg[:rho_max], cfg) == 1.0
    cfg[:rho_start], cfg[:rho_max] = 0.9, 0.1
    @test sweep_progress(0.5, cfg) ≈ 0.5
    @test issorted(sweep_grid(cfg); rev=true)
    cfg[:sweep_parameter] = :Delta
    @test issorted(sweep_grid(cfg); rev=true)
    @test sweep_progress(cfg[:Delta_start], cfg) == 0.0
    @test sweep_progress(cfg[:Delta_max], cfg) == 1.0
    cfg[:sweep_parameter] = :unknown
    @test_throws ErrorException sweep_grid(cfg)
end

@testset "mu=0 kappa surface" begin
    packaged_surface = load_surface(joinpath(@__DIR__, "..", "data", "kappa_mu0_surface_N500.csv"))
    @test length(packaged_surface.rhos) == 61
    @test length(packaged_surface.deltas) == 12
    @test packaged_surface.repaired_nodes == 91
    @test estimate(packaged_surface, 3.4, 0.02) ≈ 5.307055427e-6 rtol=1e-8
    @test estimate(packaged_surface, 3.4, 0.0056234132519) ≈ 1.4684163e-6 rtol=0.012

    mktempdir() do directory
        path = joinpath(directory, "surface.csv")
        kappavalue(rho, delta) = 2e-4 * rho^2 * delta^1.5
        rows = NamedTuple[]
        for rho in (1.0, 2.0, 3.0), delta in (0.1, 0.2, 0.4, 0.8, 1.6)
            energy = kappavalue(rho, delta) * 10 / 2
            near_zero = rho == 1.0 && delta == 0.2
            push!(rows, (rho=rho, Delta=delta, mu=0.0, N=10, t1=1.0,
                sequence_slope=0.5, sequence_phason=0.0,
                positive_2=near_zero ? 1e-14 : energy,
                positive_3=near_zero ? energy : 2 * energy))
        end
        CSV.write(path, DataFrame(rows))
        surface = load_surface(path)
        @test surface.repaired_nodes == 1
        @test estimate(surface, 1.0, 0.2) ≈ kappavalue(1.0, 0.2)
        @test estimate(surface, 1.5, 0.4) ≈
            sqrt(kappavalue(1.0, 0.4) * kappavalue(2.0, 0.4))
        @test estimate(surface, 2.0, sqrt(0.2 * 0.4)) ≈
            kappavalue(2.0, sqrt(0.2 * 0.4))
        @test_throws ErrorException estimate(surface, 0.9, 0.4)
        @test_throws ErrorException estimate(surface, 2.0, 1.7)

        @test SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :fixed, :kappa_fixed => 3e-6, :N => 10),
            2.0, 0.2, 1.0) == [3e-6]
        @test_throws ErrorException SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :fixed, :kappas => [1e-6, 2e-6], :N => 10),
            2.0, 0.2, 1.0)
        @test SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :two_delta_over_N, :N => 10),
            2.0, 0.2, 1.0) == [0.04]
        @test SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :two_delta_over_reference_N,
                 :kappa_reference_N => 64, :N => 500),
            1.0, 0.2, 1.0) == [0.00625]
        @test_throws ErrorException SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :two_delta_over_reference_N, :N => 500),
            1.0, 0.2, 1.0)
        scaled = SliceSweep.kappas_for_parameters(
            Dict(:kappa_mode => :mu0_surface, :N => 10),
            2.0, 0.4, 2.0; surface)
        @test only(scaled) ≈ 2 * kappavalue(2.0, 0.2)
    end
end