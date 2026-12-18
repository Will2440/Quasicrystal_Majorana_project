using Test, CSV, DataFrames, LinearAlgebra, SparseArrays

root = normpath(joinpath(@__DIR__, ".."))
include(joinpath(root, "master.jl"))

@testset "sparse invariant localizer" begin
    physics = BoundarySearch.DynamicPhysics
    for size in (1, 2, 4, 9), mu in (0.0, 0.7), delta in (0.0, 0.2)
        sequence = [isodd(index) ? 1 : 2 for index in 1:size]
        args = (size, [1.0, 1.5], mu, delta, sequence)
        sparse_hamiltonian = physics.sparse_real_bdg_hamiltonian(args...)
        reference_hamiltonian = sparse(real.(physics.np_create_bdg_hamiltonian(args...)))
        @test sparse_hamiltonian == reference_hamiltonian
        position, gamma = physics.build_operators_block_basis(size)
        for center in (0.5, size / 2), kappa in (0.0, 0.01)
            position_term = kappa .* (gamma * sparse(Diagonal(position.diag .- center)))
            actual = sparse_hamiltonian + position_term
            reference = reference_hamiltonian + position_term
            @test actual == reference
            @test physics.np_calc_specloc_signature_sparse_ldlt(actual) == physics.np_calc_specloc_signature_sparse_ldlt(reference)
        end
    end
    size = 5000
    hamiltonian = physics.sparse_real_bdg_hamiltonian(size, [1.0, 1.5], 0.7, 0.2, ones(Int, size))
    @test issparse(hamiltonian)
    @test Base.size(hamiltonian) == (2size, 2size)
    @test nnz(hamiltonian) <= 10size
    @test Base.summarysize(hamiltonian) < 5_000_000
end

@testset "unstable sparse LDLT pivots use dense inertia" begin
    physics = BoundarySearch.DynamicPhysics
    size = 10
    mu = 1e-30
    sequence = [isodd(index) ? 1 : 2 for index in 1:size]
    hamiltonian = physics.sparse_real_bdg_hamiltonian(
        size, [1.0, 4.0], mu, 0.001, sequence)
    position, gamma = physics.build_operators_block_basis(size)
    localizer = hamiltonian +
        1e-7 .* (gamma * sparse(Diagonal(position.diag .- size / 2)))
    dense_values = eigvals(Symmetric(Matrix(localizer)))
    dense_signature = count(>(0.0), dense_values) - count(<(0.0), dense_values)

    @test minimum(abs, dense_values) > 1e-6
    diagnostic = physics.np_calc_specloc_signature_sparse_ldlt_diagnostic(localizer)
    @test diagnostic.signature == dense_signature
    @test diagnostic.used_dense_fallback
    @test diagnostic.method == "dense_residual_fallback"
    @test diagnostic.reconstruction_residual > 1e-10
    @test isfinite(diagnostic.dense_minimum_abs_eigenvalue)
    @test diagnostic.dense_near_zero_count == 0
    @test physics.np_calc_specloc_signature_sparse_ldlt(localizer) == dense_signature
end

@testset "sparse LDLT diagnostics distinguish shifted and dense paths" begin
    physics = BoundarySearch.DynamicPhysics
    size = 6
    sequence = [isodd(index) ? 1 : 2 for index in 1:size]
    hamiltonian = physics.sparse_real_bdg_hamiltonian(
        size, [1.0, 1.5], 0.73, 0.12, sequence)
    position, gamma = physics.build_operators_block_basis(size)
    localizer = hamiltonian +
        0.03 .* (gamma * sparse(Diagonal(position.diag .- size / 2)))
    diagnostic = physics.np_calc_specloc_signature_sparse_ldlt_diagnostic(localizer)

    @test diagnostic.method in ("ldlt_unshifted", "ldlt_shifted")
    @test !diagnostic.used_dense_fallback
    @test diagnostic.attempt_count == diagnostic.retry_count + 1
    @test diagnostic.signature ==
        physics.np_calc_specloc_signature_sparse_ldlt(localizer)
    @test isfinite(diagnostic.minimum_abs_pivot)
    @test ismissing(diagnostic.dense_minimum_abs_eigenvalue)
end

@testset "localizer calculation modes" begin
    physics = BoundarySearch.DynamicPhysics
    args = (4, [1.0, 1.5], 0.7, 0.2, [1, 2, 1, 2], [2.0], [0.01])
    invariant = physics.evaluate_specloc_point(args...; calc_lowest_evals=false)
    eigenvalues = physics.evaluate_specloc_point(args...; calc_invariant=false, n_lowest_evals=2)
    both = physics.evaluate_specloc_point(args...; n_lowest_evals=2)
    @test invariant.phase_label == both.phase_label
    @test invariant.invariant_mean == both.invariant_mean
    @test ismissing(invariant.gap_min)
    @test ismissing(invariant.lowest_eigenvalues)
    @test ismissing(eigenvalues.phase_label)
    @test ismissing(eigenvalues.invariant_mean)
    @test isfinite(eigenvalues.gap_min)
    @test length(split(both.lowest_eigenvalues, ",")) == 2
    @test both.gap_min ≈ minimum(abs, parse.(Float64, split(both.lowest_eigenvalues, ",")))
    @test_throws ErrorException physics.evaluate_specloc_point(args...; calc_invariant=false, calc_lowest_evals=false)

    config = include(joinpath(root, "config", "default_config.jl"))
    BoundarySearch.validate_config(config)
    @test config[:calc_invariant] && !config[:calc_lowest_evals]
    config[:calc_invariant] = false
    @test_throws ErrorException BoundarySearch.validate_config(config)
    config[:calc_invariant] = true
    config[:calc_lowest_evals] = "false"
    @test_throws ErrorException BoundarySearch.validate_config(config)
    config[:N] = 4
    config[:calc_lowest_evals] = false
    context = (sequence=[1, 2, 1, 2], gamma=0.5, x0s=[2.0],
        fixed_mu_critical=nothing, kappa_surface=nothing)
    point = BoundarySearch.evaluate_point(1.5, 0.3, config, context)
    @test point.phase_label in (0, 1)
    @test ismissing(point.gap_min)
    config[:calc_lowest_evals] = true
    config[:n_lowest_evals] = 2
    point_with_eigenvalues = BoundarySearch.evaluate_point(1.5, 0.3, config, context)
    @test point_with_eigenvalues.invariant_mean == point.invariant_mean
    @test isfinite(point_with_eigenvalues.gap_min)

    mktempdir() do directory
        file = joinpath(directory, "point_results.csv")
        BoundarySearch.write_rows(file, [invariant], Symbol[])
        data = CSV.read(file, DataFrame)
        @test ismissing(only(data.gap_min))
        @test ismissing(only(data.lowest_eigenvalues))
    end
    @test ismissing(min(invariant.gap_min, invariant.gap_min))
end