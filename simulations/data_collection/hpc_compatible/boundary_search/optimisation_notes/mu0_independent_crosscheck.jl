#!/usr/bin/env julia

using CSV, DataFrames, Dates, LinearAlgebra, SparseArrays

const BOUNDARY_DIR = normpath(joinpath(@__DIR__, ".."))
include(joinpath(BOUNDARY_DIR, "master.jl"))
const PHYSICS = BoundarySearch.DynamicPhysics

const DELTA_VALUES = [1.0, 0.12008371910009545, 0.010166974469077696, 0.001]
const EPSILON_VALUES = vcat(
    0.0,
    10.0 .^ collect(-30:-10),
    [-1e-8, -1e-10, -1e-12, -1e-14, 1e-14, 1e-12, 1e-10, 1e-8],
)
const ALL_EPSILON_FACTORS = Dict(
    2.0 => [0.001, 0.1],
    3.0 => [0.001, 0.1, 0.31622776601683794],
    4.0 => [0.1, 0.31622776601683794, 1.0],
)

function exact_surface_node(axis, value, label)
    any(node -> isapprox(node, value; rtol=0.0, atol=1e-14), axis) ||
        error("$label=$value is not an exact calibrated surface node")
end

function load_probe_context()
    cfg = include(joinpath(BOUNDARY_DIR, "config", "default_config.jl"))
    cfg[:kappa_mode] = :mu0_surface
    context = BoundarySearch.make_context(cfg)
    context.kappa_surface === nothing && error("The calibrated mu=0 kappa surface was not loaded")
    all(rho -> exact_surface_node(context.kappa_surface.rhos, rho, "rho"), [1.0, 2.0, 3.0, 4.0])
    all(delta -> exact_surface_node(context.kappa_surface.deltas, delta, "Delta"), DELTA_VALUES)
    return cfg, context
end

function append_row(path, row)
    exists = isfile(path)
    CSV.write(path, DataFrame([row]); append=exists, writeheader=!exists)
end

function append_rows(path, rows)
    isempty(rows) && return
    exists = isfile(path)
    CSV.write(path, DataFrame(rows); append=exists, writeheader=!exists)
end

function run_root(suite)
    timestamp = Dates.format(now(), "yy-mm-dd-HH-MM-SS")
    raw_job_id = get(ENV, "SLURM_JOB_ID", "local")
    job_id = occursin(r"^\d+$", raw_job_id) ? raw_job_id : "local"
    parent = get(ENV, "MU0_CROSSCHECK_OUTPUT_ROOT",
        joinpath(BOUNDARY_DIR, "runs", "diag_mu0_independent_crosscheck"))
    mkpath(parent)
    root = joinpath(parent, "$(suite)_$(timestamp)_$(job_id)")
    ispath(root) && error("Cross-check output directory already exists: $root")
    mkdir(root)
    return root
end

function case_list(suite)
    if suite == "anchor"
        return vcat(case_list("signature"), case_list("physics"))
    elseif suite == "signature"
        return [
            (rho=rho, Delta=0.001, factor=factor, x0=250.0, mu=0.0,
                N=500, bdg=false, kappa_basis="surface")
            for rho in [2.0, 3.0, 4.0]
            for factor in [0.001, 0.1, 0.31622776601683794, 1.0, 10.0, 100.0]
        ]
    elseif suite == "physics"
        return [
            (rho=rho, Delta=delta, factor=1.0, x0=250.0, mu=0.0,
                N=500, bdg=true, kappa_basis="surface")
            for rho in [1.0, 2.0, 3.0, 4.0]
            for delta in DELTA_VALUES
        ]
    elseif suite == "spatial"
        return [
            (rho=rho, Delta=0.001, factor=factor, x0=x0, mu=0.0,
                N=500, bdg=false, kappa_basis="surface")
            for rho in [2.0, 3.0, 4.0]
            for factor in [0.1, 0.31622776601683794, 1.0, 10.0]
            for x0 in [125.0, 250.0, 375.0]
        ]
    elseif suite == "epsilon"
        return [
            (rho=rho, Delta=0.001, factor=factor, x0=250.0, mu=mu,
                N=500, bdg=false, kappa_basis="surface")
            for rho in [2.0, 3.0, 4.0]
            for factor in ALL_EPSILON_FACTORS[rho]
            for mu in EPSILON_VALUES
        ]
    elseif suite == "finite_size"
        return [
            (rho=rho, Delta=0.001, factor=1.0, x0=N / 2, mu=0.0,
                N=N, bdg=true, kappa_basis=basis)
            for rho in [2.0, 3.0, 4.0]
            for N in [250, 500, 1000, 2000]
            for basis in ["surface_scaled", "finite_N_bulk_proxy"]
        ]
    elseif suite == "smoke"
        return [(rho=4.0, Delta=0.001, factor=0.31622776601683794,
            x0=250.0, mu=0.0, N=500, bdg=true, kappa_basis="surface")]
    end
    error("Unknown suite '$suite'. Choose anchor, signature, physics, spatial, epsilon, finite_size, or smoke.")
end

function sparse_ldlt_diagnostics(L)
    shift = 0.0
    last_pivot_error = ""
    for attempt in 0:6
        try
            factorization = ldlt(Symmetric(L); shift=shift)
            diagonal = diag(sparse(factorization.LD))
            reconstruction_error = norm(
                sparse(factorization) - (L + shift * I), Inf) / max(norm(L, Inf), 1.0)
            positive = count(>(0.0), diagonal)
            negative = count(<(0.0), diagonal)
            zero = length(diagonal) - positive - negative
            return (
                status="sparse_ldlt",
                shift=shift,
                attempts=attempt + 1,
                positive_pivots=positive,
                negative_pivots=negative,
                zero_pivots=zero,
                signature=positive - negative,
                reconstruction_relative_residual=reconstruction_error,
                pivot_error=last_pivot_error,
            )
        catch err
            error_text = string(typeof(err), ": ", sprint(showerror, err))
            pivot_error = err isa LinearAlgebra.ZeroPivotException ||
                occursin("CHOLMOD", string(typeof(err))) ||
                occursin("Pivot", string(typeof(err)))
            pivot_error || rethrow(err)
            last_pivot_error = error_text
            shift = shift == 0.0 ? 1e-12 : shift * 10.0
        end
    end

    dense_values = eigvals(Symmetric(Matrix(L)))
    positive = count(>(0.0), dense_values)
    negative = count(<(0.0), dense_values)
    return (
        status="dense_fallback",
        shift=missing,
        attempts=7,
        positive_pivots=positive,
        negative_pivots=negative,
        zero_pivots=length(dense_values) - positive - negative,
        signature=positive - negative,
        reconstruction_relative_residual=missing,
        pivot_error=last_pivot_error,
    )
end

function write_metadata(path, suite, cfg, context, count)
    open(path, "w") do io
        println(io, "Suite: ", suite)
        println(io, "N: ", cfg[:N])
        println(io, "Model: real nearest-neighbor hopping and real p-wave pairing (theta=0)")
        println(io, "Sequence slope: ", context.gamma)
        println(io, "Sequence phason: ", context.phason)
        println(io, "x0 positions are chain-site coordinates in the existing boundary-search convention.")
        println(io, "Kappa factors multiply the calibrated mu=0 surface value at each exact rho-Delta node.")
        println(io, "Case count: ", count)
        println(io, "Each localizer spectrum uses dense LAPACK eigen decomposition of the same sparse matrix passed to sparse LDLT.")
        println(io, "Dense eigenpair residuals are recorded for the eight eigenvalues nearest zero.")
        println(io, "Sparse LDLT shift, pivot signs, pivot failures, and production invariant are recorded per case.")
        println(io, "The physics suite also stores the open-chain BdG spectrum and edge weight of its nearest-zero mode.")
        println(io, "The finite_size suite compares N=250, 500, 1000, and 2000 using both N-scaled surface kappa and direct 2*E_bulk_proxy(N)/N.")
        println(io, "This tests the mu=0 topology; it does not assume every rho-Delta point is topological.")
        println(io, "Kappa surface: ", cfg[:kappa_surface_path])
    end
end

function evaluate_case(cfg, context, case, case_id, root, suite, bdg_cache)
    N = case.N
    t1 = Float64(cfg[:t1_fixed])
    t_n = [t1, case.rho * t1]
    surface_kappa = only(BoundarySearch.SliceSweep.kappas_for_parameters(
        cfg, case.rho, case.Delta, t1; surface=context.kappa_surface))
    H = PHYSICS.sparse_real_bdg_hamiltonian(
        N, t_n, case.mu, case.Delta, context.sequence)
    cache_key = (case.rho, case.Delta, N, case.mu)
    bdg_dense = if !case.bdg
        nothing
    elseif suite == "finite_size" && haskey(bdg_cache, cache_key)
        bdg_cache[cache_key]
    else
        eigen(Symmetric(Matrix(H)))
    end
    suite == "finite_size" && case.kappa_basis == "surface_scaled" &&
        (bdg_cache[cache_key] = bdg_dense)
    bulk_proxy = missing
    if case.kappa_basis == "surface"
        kappa = surface_kappa * case.factor
    elseif case.kappa_basis == "surface_scaled"
        kappa = surface_kappa * (500 / N) * case.factor
    elseif case.kappa_basis == "finite_N_bulk_proxy"
        bdg_dense === nothing && error("Finite-N kappa needs the BdG spectrum")
        positive_values = filter(>(0.0), bdg_dense.values)
        proxy_index = length(positive_values) >= 3 && positive_values[2] < 1e-10 ? 3 : 2
        length(positive_values) >= proxy_index ||
            error("Insufficient positive BdG eigenvalues for case $case_id")
        bulk_proxy = positive_values[proxy_index]
        kappa = 2 * bulk_proxy / N * case.factor
    else
        error("Unknown kappa basis $(case.kappa_basis) for case $case_id")
    end
    isfinite(kappa) && kappa > 0.0 || error("Invalid kappa for case $case_id")

    position, gamma = PHYSICS.build_operators_block_basis(N)
    Xdiff = sparse(Diagonal(position.diag .- case.x0))
    L = H + kappa .* (gamma * Xdiff)
    matrix_scale = max(norm(L, Inf), 1.0)
    symmetry_error = norm(L - transpose(L), Inf) / matrix_scale
    symmetry_error <= 1e-12 || error("Localizer is not symmetric in case $case_id: $symmetry_error")

    dense = eigen(Symmetric(Matrix(L)))
    values = dense.values
    vectors = dense.vectors
    nearest = sortperm(abs.(values))[1:min(8, length(values))]
    residuals = [
        norm(L * vectors[:, index] - values[index] * vectors[:, index]) /
            max(matrix_scale, abs(values[index]), eps(Float64))
        for index in nearest
    ]
    dense_positive = count(>(0.0), values)
    dense_negative = count(<(0.0), values)
    tol_12 = 1e-12 * matrix_scale
    tol_10 = 1e-10 * matrix_scale
    sparse_diag = sparse_ldlt_diagnostics(L)
    production = PHYSICS.evaluate_specloc_point(
        N, t_n, case.mu, case.Delta, context.sequence, [case.x0], [kappa];
        calc_invariant=true,
        calc_lowest_evals=false,
        topological_threshold=Float64(cfg[:topological_threshold]),
        topological_fraction=Float64(cfg[:topological_fraction]),
    )

    row = (
        case_id=case_id,
        suite=suite,
        rho=case.rho,
        Delta=case.Delta,
        mu=case.mu,
        x0=case.x0,
        N=N,
        surface_kappa=surface_kappa,
        surface_kappa_scaled_to_N=surface_kappa * (500 / N),
        kappa_basis=case.kappa_basis,
        kappa_factor=case.factor,
        kappa=kappa,
        finite_N_bulk_proxy=bulk_proxy,
        localizer_symmetry_relative_error=symmetry_error,
        localizer_min_abs_eigenvalue=minimum(abs.(values)),
        localizer_mu_perturbation_operator_norm=abs(case.mu),
        localizer_mu_perturbation_frobenius_norm=sqrt(2N) * abs(case.mu),
        localizer_mu_perturbation_to_gap_ratio=iszero(minimum(abs.(values))) ?
            missing : abs(case.mu) / minimum(abs.(values)),
        localizer_dense_positive_count=dense_positive,
        localizer_dense_negative_count=dense_negative,
        localizer_dense_zero_count=length(values) - dense_positive - dense_negative,
        localizer_dense_signature=dense_positive - dense_negative,
        localizer_dense_signature_over_2=(dense_positive - dense_negative) / 2,
        localizer_signature_tol_1e12=count(>(tol_12), values) - count(<(-tol_12), values),
        localizer_signature_tol_1e10=count(>(tol_10), values) - count(<(-tol_10), values),
        localizer_near_zero_count_1e10=count(value -> abs(value) <= tol_10, values),
        nearest_eigenpair_max_relative_residual=maximum(residuals),
        sparse_ldlt_status=sparse_diag.status,
        sparse_ldlt_shift=sparse_diag.shift,
        sparse_ldlt_attempts=sparse_diag.attempts,
        sparse_ldlt_positive_pivots=sparse_diag.positive_pivots,
        sparse_ldlt_negative_pivots=sparse_diag.negative_pivots,
        sparse_ldlt_zero_pivots=sparse_diag.zero_pivots,
        sparse_ldlt_signature=sparse_diag.signature,
        sparse_ldlt_reconstruction_relative_residual=sparse_diag.reconstruction_relative_residual,
        sparse_ldlt_pivot_error=sparse_diag.pivot_error,
        production_invariant=production.invariant_mean,
        production_phase_label=production.phase_label,
        bdg_nearest_abs_eigenvalue=missing,
        bdg_first_positive_eigenvalue=missing,
        bdg_second_positive_eigenvalue=missing,
        bdg_near_zero_count_1e10=missing,
        bdg_nearest_mode_edge_weight_fraction=missing,
        bdg_nearest_mode_max_weight_site=missing,
    )

    spectrum_rows = [
        (
            case_id=case_id,
            eigenvalue_rank_by_abs=rank,
            eigenvalue=values[index],
            residual=rank <= length(residuals) ? residuals[rank] : missing,
        )
        for (rank, index) in enumerate(sortperm(abs.(values)))
    ]
    append_rows(joinpath(root, "localizer_spectrum.csv"), spectrum_rows)

    if case.bdg
        bdg_values = bdg_dense.values
        nearest_bdg_index = argmin(abs.(bdg_values))
        site_weights = [
            abs2(bdg_dense.vectors[site, nearest_bdg_index]) +
                abs2(bdg_dense.vectors[N + site, nearest_bdg_index])
            for site in 1:N
        ]
        edge_sites = min(20, N ÷ 2)
        edge_weight = sum(site_weights[1:edge_sites]) +
            sum(site_weights[(N - edge_sites + 1):N])
        bdg_spectrum_rows = NamedTuple[]
        for (rank, index) in enumerate(sortperm(abs.(bdg_values)))
            mode_weights = [
                abs2(bdg_dense.vectors[site, index]) +
                    abs2(bdg_dense.vectors[N + site, index])
                for site in 1:N
            ]
            mode_edge_weight = sum(mode_weights[1:edge_sites]) +
                sum(mode_weights[(N - edge_sites + 1):N])
            push!(bdg_spectrum_rows, (
                case_id=case_id,
                eigenvalue_rank_by_abs=rank,
                eigenvalue=bdg_values[index],
                edge_weight_fraction=mode_edge_weight / sum(mode_weights),
                max_weight_site=argmax(mode_weights),
            ))
        end
        positive_values = filter(>(0.0), bdg_values)
        row = merge(row, (
            bdg_nearest_abs_eigenvalue=abs(bdg_values[nearest_bdg_index]),
            bdg_first_positive_eigenvalue=isempty(positive_values) ? missing : first(positive_values),
            bdg_second_positive_eigenvalue=length(positive_values) < 2 ? missing : positive_values[2],
            bdg_near_zero_count_1e10=count(value -> abs(value) <= 1e-10, bdg_values),
            bdg_nearest_mode_edge_weight_fraction=edge_weight / sum(site_weights),
            bdg_nearest_mode_max_weight_site=argmax(site_weights),
        ))
        if suite != "finite_size" || case.kappa_basis == "surface_scaled"
            append_rows(joinpath(root, "bdg_spectrum.csv"), bdg_spectrum_rows)
        end
    end

    append_row(joinpath(root, "case_summary.csv"), row)
    suite == "finite_size" && case.kappa_basis == "finite_N_bulk_proxy" &&
        delete!(bdg_cache, cache_key)
    println("CASE $case_id ", row)
    flush(stdout)
    return row
end

function main(args=ARGS)
    length(args) == 1 || error(
        "Usage: julia optimisation_notes/mu0_independent_crosscheck.jl " *
        "anchor|signature|physics|spatial|epsilon|finite_size|smoke")
    suite = only(args)
    cases = case_list(suite)
    BLAS.set_num_threads(parse(Int, get(ENV, "JULIA_NUM_THREADS", "1")))
    cfg, context = load_probe_context()
    root = run_root(suite)
    write_metadata(joinpath(root, "metadata.txt"), suite, cfg, context, length(cases))
    println("Output root: $root")
    bdg_cache = Dict{Tuple{Float64,Float64,Int,Float64},Any}()
    for (case_id, case) in enumerate(cases)
        evaluate_case(cfg, context, case, case_id, root, suite, bdg_cache)
    end
    println("Completed ", length(cases), " cases. Summary: ", joinpath(root, "case_summary.csv"))
    return root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
