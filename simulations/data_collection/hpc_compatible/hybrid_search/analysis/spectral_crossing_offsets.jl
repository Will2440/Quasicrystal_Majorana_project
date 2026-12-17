module SpectralCrossingOffsets

using CSV
using DataFrames
using Dates
using LinearAlgebra
using Printf
using TOML

const HYBRID_DIR = normpath(joinpath(@__DIR__, ".."))
const BOUNDARY_DIR = normpath(joinpath(HYBRID_DIR, "..", "boundary_search"))

include(joinpath(BOUNDARY_DIR, "master.jl"))

export analyze_delta, main, ordered_spectral_match,
    particle_hole_spectral_match

function selected_sequence(cfg::Dict{Symbol,Any}, N::Int)
    sequences, slopes, phasons =
        BoundarySearch.DynamicSequences.load_sequences_from_bson(
            String(cfg[:sequence_bson_path]))
    index, sequence, slope, phason =
        BoundarySearch.DynamicSequences.select_sequence(
            sequences, slopes, phasons;
            target_slope=Float64(cfg[:target_slope]),
            slope_tolerance=Float64(cfg[:slope_tolerance]),
            target_phason=Float64(cfg[:target_phason]),
            phason_tolerance=Float64(cfg[:phason_tolerance]),
            selection_mode=cfg[:sequence_selection_mode])
    length(sequence) >= N - 1 ||
        error("Selected sequence is shorter than N-1=$((N - 1))")
    all(value -> value in (1, 2), @view sequence[1:(N - 1)]) ||
        error("Selected sequence contains invalid hopping indices")
    return index, sequence[1:(N - 1)], slope, phason
end

function bdg_mu0(N::Int, hoppings::Vector{Float64}, delta::Float64,
                 sequence::Vector{Int})
    matrix = BoundarySearch.DynamicPhysics.np_create_bdg_hamiltonian(
        N, hoppings, 0.0, delta, sequence)
    maximum(abs, imag.(matrix)) <= 1e-13 ||
        error("Expected a real BdG matrix for this model")
    result = Matrix{Float64}(real.(matrix))
    isapprox(result, transpose(result); rtol=0.0, atol=1e-12) ||
        error("The mu=0 BdG matrix is not symmetric")
    return result
end

function ordered_spectral_match(energies::Vector{Float64},
                                crossings::Vector{Float64})
    n_energies, n_crossings = length(energies), length(crossings)
    n_matches = min(n_energies, n_crossings)
    n_matches == 0 && return Tuple{Int,Int}[]

    costs = fill(Inf, n_energies + 1, n_crossings + 1)
    actions = fill(UInt8(0), n_energies + 1, n_crossings + 1)

    if n_energies >= n_crossings
        costs[:, 1] .= 0.0
        actions[2:end, 1] .= 0x01
        for i in 1:n_energies, j in 1:min(i, n_crossings)
            skip_energy = costs[i, j + 1]
            match = costs[i, j] + abs(energies[i] - crossings[j])
            if match <= skip_energy
                costs[i + 1, j + 1] = match
                actions[i + 1, j + 1] = 0x00
            else
                costs[i + 1, j + 1] = skip_energy
                actions[i + 1, j + 1] = 0x01
            end
        end
    else
        costs[1, :] .= 0.0
        actions[1, 2:end] .= 0x02
        for i in 1:n_energies, j in 1:n_crossings
            skip_crossing = costs[i + 1, j]
            match = costs[i, j] + abs(energies[i] - crossings[j])
            if match <= skip_crossing
                costs[i + 1, j + 1] = match
                actions[i + 1, j + 1] = 0x00
            else
                costs[i + 1, j + 1] = skip_crossing
                actions[i + 1, j + 1] = 0x02
            end
        end
    end

    pairs = Tuple{Int,Int}[]
    i, j = n_energies, n_crossings
    while i > 0 && j > 0
        action = actions[i + 1, j + 1]
        if action == 0x01
            i -= 1
        elseif action == 0x02
            j -= 1
        else
            push!(pairs, (i, j))
            i -= 1
            j -= 1
        end
    end
    reverse!(pairs)
    length(pairs) == n_matches ||
        error("Could not match all members of the smaller spectrum")
    return pairs
end

function particle_hole_spectral_match(energies::Vector{Float64},
                                       crossings::Vector{Float64})
    if isempty(energies) || isempty(crossings)
        return Tuple{Int,Int}[]
    end
    scale = max(1.0, maximum(abs, energies), maximum(abs, crossings))
    tolerance = 1e-10 * scale
    maximum(abs(energies[index] + energies[end + 1 - index])
        for index in eachindex(energies)) <= 1e-8 * scale ||
        error("The mu=0 BdG spectrum does not satisfy particle-hole symmetry")
    maximum(abs(crossings[index] + crossings[end + 1 - index])
        for index in eachindex(crossings)) <= 1e-10 * scale ||
        error("The real crossing roots do not satisfy the model's signed symmetry")

    positive_energy_indices = findall(value -> value > tolerance, energies)
    positive_crossing_indices = findall(value -> value > tolerance, crossings)
    positive_matches = ordered_spectral_match(
        energies[positive_energy_indices], crossings[positive_crossing_indices])
    pairs = Tuple{Int,Int}[]
    for (energy_rank, crossing_rank) in positive_matches
        energy_index = positive_energy_indices[energy_rank]
        crossing_index = positive_crossing_indices[crossing_rank]
        push!(pairs, (energy_index, crossing_index))
        push!(pairs, (length(energies) + 1 - energy_index,
            length(crossings) + 1 - crossing_index))
    end

    zero_energy_indices = findall(value -> abs(value) <= tolerance, energies)
    zero_crossing_indices = findall(value -> abs(value) <= tolerance, crossings)
    for index in 1:min(length(zero_energy_indices), length(zero_crossing_indices))
        push!(pairs, (zero_energy_indices[index], zero_crossing_indices[index]))
    end
    return pairs
end

function normalized_reduced_residual(matrix, value, vector)
    residual = norm(matrix * vector - value * vector)
    scale = (opnorm(matrix, Inf) + abs(value)) * norm(vector)
    return residual / max(scale, eps(Float64))
end

function crossing_roots(matrix, N::Int, mu0_energies;
                        real_tolerance::Real=1e-8)
    normal_block = @view matrix[1:N, 1:N]
    pairing_block = @view matrix[1:N, (N + 1):(2N)]
    reduced = Matrix(normal_block + pairing_block)
    bond_products = diag(reduced, 1) .* diag(reduced, -1)
    off_diagonal = sqrt.(ComplexF64.(bond_products))
    crossing_matrix = if all(>=(0.0), bond_products)
        SymTridiagonal(zeros(N), real.(off_diagonal))
    else
        Tridiagonal(off_diagonal, zeros(ComplexF64, N), off_diagonal)
    end
    decomposition = eigen(crossing_matrix)
    all(isfinite, decomposition.values) ||
        error("The tridiagonal crossing problem returned non-finite roots")

    scale = max(1.0, maximum(abs, decomposition.values))
    real_indices = findall(value ->
        abs(imag(value)) <= real_tolerance * scale,
        decomposition.values)

    reduced_residual = 0.0
    roots = [real(decomposition.values[index]) for index in real_indices]
    sort!(roots)
    for index in real_indices
        value = real(decomposition.values[index])
        vector = decomposition.vectors[:, index]
        reduced_residual = max(reduced_residual,
            normalized_reduced_residual(crossing_matrix, value, vector))
    end

    crossings = repeat(roots; inner=2)
    metric = Diagonal(vcat(ones(N), -ones(N)))
    probe_indices = isempty(roots) ? Int[] :
        unique(round.(Int, range(1, length(roots); length=min(3, length(roots)))))
    max_direct_minimum = 0.0
    for probe_index in probe_indices
        value = roots[probe_index]
        direct_values = eigvals(Symmetric(matrix - value .* metric))
        max_direct_minimum = max(max_direct_minimum, minimum(abs, direct_values))
    end
    return (
        unique_crossings=roots,
        crossings=crossings,
        n_complex_roots=2N - length(crossings),
        max_reduced_residual=reduced_residual,
        max_direct_minimum=max_direct_minimum,
    )
end

function analyze_delta(delta::Real, N::Int, hoppings::Vector{Float64},
                       sequence::Vector{Int}; real_tolerance::Real=1e-8)
    isfinite(delta) && delta >= 0 ||
        throw(ArgumentError("Delta must be finite and nonnegative"))
    iseven(N) || throw(ArgumentError("N must be even for the bipartite crossing reduction"))
    length(sequence) == N - 1 ||
        throw(ArgumentError("sequence must have length N-1"))

    matrix = bdg_mu0(N, hoppings, Float64(delta), sequence)
    mu0_energies = eigvals(Symmetric(matrix))
    all(isfinite, mu0_energies) ||
        error("The mu=0 BdG spectrum contains non-finite values")

    roots = crossing_roots(matrix, N, mu0_energies;
        real_tolerance=real_tolerance)
    matched = particle_hole_spectral_match(
        Float64.(mu0_energies), roots.crossings)
    offsets = [mu0_energies[energy_index] - roots.crossings[crossing_index]
        for (energy_index, crossing_index) in matched]
    roots.max_reduced_residual <= 1e-8 ||
        error("Sublattice crossing eigenvectors failed residual checks: " *
              "$(roots.max_reduced_residual)")
    direct_tolerance = 1e-7 * max(1.0, opnorm(matrix, Inf))
    roots.max_direct_minimum <= direct_tolerance ||
        error("Generalized crossing roots failed direct BdG checks: " *
              "minimum |E|=$(roots.max_direct_minimum), tolerance=$direct_tolerance")

    return (
        Delta=Float64(delta),
        mu0_energies=Float64.(mu0_energies),
        crossings=roots.crossings,
        unique_crossings=roots.unique_crossings,
        n_complex_roots=roots.n_complex_roots,
        n_matched=length(matched),
        matched=matched,
        offsets=offsets,
        max_pencil_residual=roots.max_reduced_residual,
        max_direct_minimum=roots.max_direct_minimum,
    )
end

function delta_grid(delta_min::Float64, delta_max::Float64, count::Int;
                    refine_min::Union{Nothing,Float64}=nothing,
                    refine_max::Union{Nothing,Float64}=nothing,
                    refine_count::Int=0)
    isfinite(delta_min) && delta_min > 0 ||
        throw(ArgumentError("Delta_min must be finite and positive"))
    isfinite(delta_max) && delta_max >= delta_min ||
        throw(ArgumentError("Delta_max must be finite and >= Delta_min"))
    count >= 2 || throw(ArgumentError("n_positive_Delta must be at least two"))
    deltas = vcat(
        0.0,
        exp.(range(log(delta_min), log(delta_max); length=count)),
    )
    if refine_min !== nothing || refine_max !== nothing || refine_count != 0
        refine_min !== nothing && refine_max !== nothing ||
            throw(ArgumentError("Both refinement bounds must be provided"))
        refine_count >= 2 ||
            throw(ArgumentError("refine_count must be at least two"))
        isfinite(refine_min) && isfinite(refine_max) &&
            delta_min <= refine_min < refine_max <= delta_max ||
            throw(ArgumentError("Refinement bounds must lie within the Delta range"))
        append!(deltas, range(refine_min, refine_max; length=refine_count))
    end
    sort!(deltas)
    unique_deltas = Float64[]
    for delta in deltas
        if isempty(unique_deltas) ||
           !isapprox(delta, last(unique_deltas); rtol=1e-12, atol=1e-14)
            push!(unique_deltas, delta)
        end
    end
    return unique_deltas
end

function output_rows(result, rho::Float64, N::Int)
    return [
        (
            rho=rho,
            N=N,
            Delta=result.Delta,
            pair_index=index,
            energy_index=energy_index,
            crossing_index=crossing_index,
            E_mu0=result.mu0_energies[energy_index],
            mu_crossing=result.crossings[crossing_index],
            offset_E_minus_mu=result.offsets[index],
            n_real_crossings=length(result.unique_crossings),
            n_complex_pencil_roots=result.n_complex_roots,
            n_matched=result.n_matched,
        )
        for (index, (energy_index, crossing_index)) in enumerate(result.matched)
    ]
end

function summary_row(result, N::Int)
    return (
        Delta=result.Delta,
        n_mu0_eigenvalues=length(result.mu0_energies),
        n_real_crossings=length(result.unique_crossings),
        n_real_crossing_modes=length(result.crossings),
        n_complex_pencil_roots=result.n_complex_roots,
        n_matched=result.n_matched,
        max_abs_offset=isempty(result.offsets) ? missing : maximum(abs, result.offsets),
        rms_offset=isempty(result.offsets) ? missing :
            sqrt(sum(abs2, result.offsets) / length(result.offsets)),
        max_pencil_residual=result.max_pencil_residual,
        max_direct_minimum=result.max_direct_minimum,
        N=N,
    )
end

function main(args=ARGS)
    (length(args) <= 6 || length(args) == 9) ||
        error("Usage: spectral_crossing_offsets.jl [N=200] [rho=1.5] " *
              "[Delta_max=1.0] [n_positive_Delta=41] [Delta_min=1e-4] " *
              "[output_dir [refine_min refine_max refine_count]]")
    N = length(args) >= 1 ? parse(Int, args[1]) : 200
    rho = length(args) >= 2 ? parse(Float64, args[2]) : 1.5
    delta_max = length(args) >= 3 ? parse(Float64, args[3]) : 1.0
    n_delta = length(args) >= 4 ? parse(Int, args[4]) : 41
    delta_min = length(args) >= 5 ? parse(Float64, args[5]) : 1e-4
    refine_min = length(args) == 9 ? parse(Float64, args[7]) : nothing
    refine_max = length(args) == 9 ? parse(Float64, args[8]) : nothing
    refine_count = length(args) == 9 ? parse(Int, args[9]) : 0
    N >= 2 || error("N must be at least two")
    isfinite(rho) && rho > 0 || error("rho must be finite and positive")
    Threads.nthreads() <= 10 ||
        error("Use at most 10 Julia threads for this diagnostic")
    BLAS.set_num_threads(1)

    cfg = include(joinpath(BOUNDARY_DIR, "config", "default_config.jl"))
    sequence_index, sequence, slope, phason = selected_sequence(cfg, N)
    hoppings = [1.0, rho]
    deltas = delta_grid(delta_min, delta_max, n_delta;
        refine_min=refine_min, refine_max=refine_max,
        refine_count=refine_count)
    results = Vector{NamedTuple}(undef, length(deltas))

    Threads.@threads :static for index in eachindex(deltas)
        results[index] = analyze_delta(deltas[index], N, hoppings, sequence)
    end

    timestamp = Dates.format(now(), "yyyymmdd_HHMMSS")
    rho_tag = replace(@sprintf("%.4g", rho), "." => "p", "-" => "m")
    output_dir = if length(args) >= 6
        abspath(args[6])
    else
        joinpath(HYBRID_DIR, "runs",
            "spectral_crossing_offsets_rho$(rho_tag)_N$(N)_$(timestamp)")
    end
    mkpath(output_dir)

    offsets = reduce(vcat, (output_rows(result, rho, N) for result in results))
    summaries = [summary_row(result, N) for result in results]
    CSV.write(joinpath(output_dir, "crossing_offsets.csv"), DataFrame(offsets))
    CSV.write(joinpath(output_dir, "delta_summary.csv"), DataFrame(summaries))
    metadata = Dict{String,Any}(
        "N" => N,
        "rho" => rho,
        "t1" => 1.0,
        "t2" => rho,
        "Delta_min_positive" => delta_min,
        "Delta_max" => delta_max,
        "n_positive_Delta" => n_delta,
        "Delta_refinement_min" => refine_min,
        "Delta_refinement_max" => refine_max,
        "n_refined_Delta" => refine_count,
        "includes_Delta_zero" => true,
        "sequence_index" => sequence_index,
        "sequence_slope" => slope,
        "sequence_phason" => phason,
        "julia_version" => string(VERSION),
        "julia_threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "crossing_equation" => "real eigenvalues of the characteristic-equivalent symmetric tridiagonal, each occurring twice in BdG",
        "pairing_rule" => "order-preserving match on positive spectra, mirrored to enforce particle-hole symmetry",
    )
    open(joinpath(output_dir, "run_metadata.toml"), "w") do io
        TOML.print(io, metadata)
    end

    max_offset = maximum(abs, (row.offset_E_minus_mu for row in offsets))
    max_direct = maximum(row.max_direct_minimum for row in summaries)
    println("Completed $(length(deltas)) Delta values for N=$N, rho=$rho.")
    println("Julia threads: $(Threads.nthreads()); BLAS threads: $(BLAS.get_num_threads()).")
    println("Real crossing locations: $(minimum(row.n_real_crossings for row in summaries))–" *
            "$(maximum(row.n_real_crossings for row in summaries)) of $N.")
    println("Maximum |E(mu=0)-mu_cross|: $max_offset")
    println("Maximum sampled direct |E_BdG(mu_cross)|: $max_direct")
    println("Data: $output_dir")
    return output_dir
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    SpectralCrossingOffsets.main()
end
