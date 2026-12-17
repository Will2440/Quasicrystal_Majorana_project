using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "analysis", "spectral_crossing_offsets.jl"))
const CrossingOffsets = SpectralCrossingOffsets

@testset "Spectral crossing offsets" begin
    N = 20
    sequence = [isodd(index) ? 1 : 2 for index in 1:(N - 1)]
    hoppings = [1.0, 1.5]

    normal = CrossingOffsets.BoundarySearch.DynamicPhysics.np_create_bdg_hamiltonian(
        N, hoppings, 0.0, 0.0, sequence)
    normal_eigenvalues = eigvals(Symmetric(real.(normal)))
    zero_pairing = CrossingOffsets.analyze_delta(0.0, N, hoppings, sequence)

    @test length(zero_pairing.crossings) == 2N
    @test zero_pairing.n_complex_roots == 0
    @test zero_pairing.n_matched == 2N
    @test maximum(abs, zero_pairing.offsets) < 1e-10
    @test zero_pairing.mu0_energies ≈ normal_eigenvalues atol=1e-12

    finite_pairing = CrossingOffsets.analyze_delta(0.05, N, hoppings, sequence)
    @test finite_pairing.n_matched ==
        min(length(finite_pairing.mu0_energies), length(finite_pairing.crossings))
    @test finite_pairing.max_pencil_residual < 1e-10
    @test finite_pairing.max_direct_minimum < 1e-7
    N_large = 200
    sequence_large = [isodd(index) ? 1 : 2 for index in 1:(N_large - 1)]
    subcritical_pairing = CrossingOffsets.analyze_delta(
        0.25, N_large, hoppings, sequence_large)
    @test length(subcritical_pairing.unique_crossings) == N_large
    @test subcritical_pairing.n_complex_roots == 0
    @test subcritical_pairing.max_direct_minimum < 1e-7

    finite_bdg = CrossingOffsets.bdg_mu0(N, hoppings, 0.05, sequence)
    metric = Matrix(Diagonal(vcat(ones(N), -ones(N))))
    full_pencil_roots = eigen(finite_bdg, metric).values
    reduced = finite_bdg[1:N, 1:N] + finite_bdg[1:N, (N + 1):(2N)]
    reduced_roots = eigen(reduced).values
    @test sort(full_pencil_roots) ≈
        sort(repeat(reduced_roots; inner=2)) atol=1e-9

    matches = CrossingOffsets.ordered_spectral_match(
        [-2.0, -1.0, 1.0, 2.0], [-1.9, 1.9])
    @test length(matches) == 2
    @test matches == [(1, 1), (4, 2)]

    symmetric_matches = CrossingOffsets.particle_hole_spectral_match(
        [-2.0, -1.0, 1.0, 2.0], [-1.9, -1.9, 1.9, 1.9])
    matched_points = Set(
        ([ -2.0, -1.0, 1.0, 2.0][energy_index],
         [-1.9, -1.9, 1.9, 1.9][crossing_index])
        for (energy_index, crossing_index) in symmetric_matches)
    @test length(symmetric_matches) == 4
    @test all((-energy, -crossing) in matched_points
        for (energy, crossing) in matched_points)

    grid = CrossingOffsets.delta_grid(1e-9, 1.0, 91;
        refine_min=0.2, refine_max=0.25, refine_count=101)
    @test first(grid) == 0.0
    @test issorted(grid) && all(diff(grid) .> 0)
    @test 0.2 in grid && 0.25 in grid
    @test count(delta -> 0.2 <= delta <= 0.25, grid) == 101
end
