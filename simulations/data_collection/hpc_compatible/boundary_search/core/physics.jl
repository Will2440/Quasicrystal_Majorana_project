module DynamicPhysics

using LinearAlgebra
using SparseArrays
using KrylovKit
using Statistics

export evaluate_specloc_point,
       np_calc_specloc_signature_sparse_ldlt_diagnostic

function np_create_bdg_hamiltonian(
    N::Int,
    t_n::Vector,
    mu::Float64,
    Delta::Float64,
    sequence::Vector
)
    H0 = zeros(Complex{Float64}, N, N)
    for i in 1:N-1
        H0[i, i] = -mu
        hopping_index = sequence[i]
        H0[i, i+1] = -t_n[hopping_index]
        H0[i+1, i] = -t_n[hopping_index]
    end
    H0[N, N] = -mu

    Delta_matrix = zeros(Complex{Float64}, N, N)
    for i in 1:N-1
        Delta_matrix[i, i+1] = Delta
        Delta_matrix[i+1, i] = -Delta
    end

    BdG = zeros(Complex{Float64}, 2N, 2N)
    BdG[1:N, 1:N] = H0
    BdG[N+1:end, N+1:end] = -conj(H0)
    BdG[1:N, N+1:end] = Delta_matrix
    BdG[N+1:end, 1:N] = Delta_matrix'

    return BdG
end

function sparse_real_bdg_hamiltonian(N::Int, t_n::Vector{Float64}, mu::Float64, Delta::Float64, sequence::Vector{Int})
    hoppings = [-t_n[sequence[index]] for index in 1:N-1]
    H0 = spdiagm(-1 => hoppings, 0 => fill(-mu, N), 1 => hoppings)
    pairing = spdiagm(-1 => fill(-Delta, N - 1), 0 => zeros(N), 1 => fill(Delta, N - 1))
    dropzeros!(pairing)
    return [H0 pairing; transpose(pairing) -H0]
end

function build_operators_block_basis(N::Int)
    dim = 2 * N

    xvec = zeros(Float64, dim)
    for i in 1:N
        xvec[i] = i
        xvec[N + i] = i
    end
    X = Diagonal(xvec)

    Gamma = spzeros(Float64, dim, dim)
    for i in 1:N
        Gamma[i, N + i] = 1.0
        Gamma[N + i, i] = 1.0
    end

    return X, Gamma
end

function np_calc_specloc_signature_sparse_ldlt_diagnostic(
    L::SparseMatrixCSC{Float64, Int};
    max_shift_tries::Int=6,
    base_shift::Float64=1e-12
)
    M = Symmetric(L)
    shift = 0.0
    retry_count = 0
    last_retry_error = ""
    last_attempted_shift = shift

    for _ in 0:max_shift_tries
        last_attempted_shift = shift
        try
            F = ldlt(M; shift=shift)
            LDmat = sparse(F.LD)
            Dvals = diag(LDmat)
            pivot_scale = max(maximum(abs, Dvals), 1.0)
            minimum_abs_pivot = minimum(abs, Dvals)
            relative_residual = missing
            if minimum_abs_pivot <= sqrt(eps(Float64)) * pivot_scale
                reconstruction = sparse(F)
                relative_residual = norm(
                    reconstruction - (L + shift * I), Inf) / max(norm(L, Inf), 1.0)
                if !isfinite(relative_residual) || relative_residual > 1e-10
                    vals = eigvals(Symmetric(Matrix(L)))
                    dense_zero_threshold = sqrt(eps(Float64)) *
                        max(norm(L, Inf), 1.0)
                    return (
                        signature=count(vals .> 0.0) - count(vals .< 0.0),
                        method="dense_residual_fallback",
                        used_dense_fallback=true,
                        shift=shift,
                        attempt_count=retry_count + 1,
                        retry_count=retry_count,
                        last_retry_error=last_retry_error,
                        minimum_abs_pivot=minimum_abs_pivot,
                        pivot_scale=pivot_scale,
                        reconstruction_residual=relative_residual,
                        dense_minimum_abs_eigenvalue=minimum(abs, vals),
                        dense_zero_threshold=dense_zero_threshold,
                        dense_near_zero_count=count(
                            value -> abs(value) <= dense_zero_threshold, vals),
                    )
                end
            end
            n_pos = count(x -> x > 0.0, Dvals)
            n_neg = count(x -> x < 0.0, Dvals)
            return (
                signature=n_pos - n_neg,
                method=shift == 0.0 ? "ldlt_unshifted" : "ldlt_shifted",
                used_dense_fallback=false,
                shift=shift,
                attempt_count=retry_count + 1,
                retry_count=retry_count,
                last_retry_error=last_retry_error,
                minimum_abs_pivot=minimum_abs_pivot,
                pivot_scale=pivot_scale,
                reconstruction_residual=relative_residual,
                dense_minimum_abs_eigenvalue=missing,
                dense_zero_threshold=missing,
                dense_near_zero_count=missing,
            )
        catch err
            estr = string(typeof(err))
            if err isa LinearAlgebra.ZeroPivotException || occursin("CHOLMOD", estr) || occursin("Pivot", estr)
                retry_count += 1
                last_retry_error = estr
                shift = shift == 0.0 ? base_shift : shift * 10.0
                continue
            else
                rethrow(err)
            end
        end
    end

    vals = eigvals(Symmetric(Matrix(L)))
    dense_zero_threshold = sqrt(eps(Float64)) * max(norm(L, Inf), 1.0)
    return (
        signature=count(vals .> 0.0) - count(vals .< 0.0),
        method="dense_retry_exhaustion_fallback",
        used_dense_fallback=true,
        shift=last_attempted_shift,
        attempt_count=retry_count,
        retry_count=retry_count,
        last_retry_error=last_retry_error,
        minimum_abs_pivot=missing,
        pivot_scale=missing,
        reconstruction_residual=missing,
        dense_minimum_abs_eigenvalue=minimum(abs, vals),
        dense_zero_threshold=dense_zero_threshold,
        dense_near_zero_count=count(
            value -> abs(value) <= dense_zero_threshold, vals),
    )
end

function np_calc_specloc_signature_sparse_ldlt(
    L::SparseMatrixCSC{Float64, Int};
    max_shift_tries::Int=6,
    base_shift::Float64=1e-12
)::Int
    result = np_calc_specloc_signature_sparse_ldlt_diagnostic(
        L; max_shift_tries=max_shift_tries, base_shift=base_shift)
    if result.used_dense_fallback
        @warn "Sparse localizer LDLT used dense inertia fallback" method=result.method residual=result.reconstruction_residual shift=result.shift maxlog=5
    end
    return result.signature
end

function np_calc_specloc_low_lying_shift_invert(
    L::SparseMatrixCSC{Float64, Int};
    n_eigenpairs::Int=4,
    kk_tol::Real=1e-8,
    kk_maxiter::Int=300,
    regularization::Float64=1e-10
)::Vector{Float64}
    n = size(L, 1)

    try
        F = lu(L)
        L_inv_action(x) = F \ x
        evals_inv, _, _ = eigsolve(
            L_inv_action,
            rand(Float64, n),
            n_eigenpairs,
            :LM;
            ishermitian=true,
            tol=kk_tol,
            maxiter=kk_maxiter
        )

        low_vals = real.(1.0 ./ evals_inv)
        sort!(low_vals, by=abs)
        return low_vals[1:min(n_eigenpairs, length(low_vals))]
    catch
        L_reg = L + regularization * I(n)
        try
            F = lu(L_reg)
            L_inv_action(x) = F \ x
            evals_inv, _, _ = eigsolve(
                L_inv_action,
                rand(Float64, n),
                n_eigenpairs,
                :LM;
                ishermitian=true,
                tol=kk_tol,
                maxiter=kk_maxiter
            )

            low_vals = real.(1.0 ./ evals_inv) .- regularization
            sort!(low_vals, by=abs)
            return low_vals[1:min(n_eigenpairs, length(low_vals))]
        catch
            vals = eigvals(Symmetric(Matrix(L)))
            sort!(vals, by=abs)
            return vals[1:min(n_eigenpairs, length(vals))]
        end
    end
end

function evaluate_specloc_point(
    N::Int,
    t_n::Vector{Float64},
    mu::Float64,
    Delta::Float64,
    sequence::Vector{Int},
    x0s::Vector{Float64},
    kappas::Vector{Float64};
    calc_invariant::Bool=true,
    calc_lowest_evals::Bool=true,
    n_lowest_evals::Int=4,
    kk_tol::Real=1e-8,
    kk_maxiter::Int=300,
    topological_threshold::Float64=0.5,
    topological_fraction::Float64=0.5
)
    calc_invariant || calc_lowest_evals || error("At least one localizer calculation must be enabled")
    H_BdG = if calc_invariant && !calc_lowest_evals
        sparse_real_bdg_hamiltonian(N, t_n, mu, Delta, sequence)
    else
        sparse(real.(np_create_bdg_hamiltonian(N, t_n, mu, Delta, sequence)))
    end

    X, Gamma = build_operators_block_basis(N)

    invariants = Float64[]
    localiser_gaps = Float64[]
    eigenvalue_groups = String[]

    for x0 in x0s
        X_diff = sparse(Diagonal(X.diag .- x0))
        for kappa in kappas
            L = H_BdG + kappa .* (Gamma * X_diff)
            if calc_lowest_evals
                low_lying = np_calc_specloc_low_lying_shift_invert(
                    L;
                    n_eigenpairs=n_lowest_evals,
                    kk_tol=kk_tol,
                    kk_maxiter=kk_maxiter
                )
                push!(localiser_gaps, minimum(abs.(low_lying)))
                push!(eigenvalue_groups, join(low_lying, ","))
            end
            if calc_invariant
                sig = np_calc_specloc_signature_sparse_ldlt(L)
                push!(invariants, sig / 2.0)
            end
        end
    end

    topo_frac = calc_invariant ? count(inv -> inv > topological_threshold, invariants) / length(invariants) : missing
    phase_label = calc_invariant ? (topo_frac >= topological_fraction ? 1 : 0) : missing

    return (
        phase_label = phase_label,
        topo_fraction = topo_frac,
        invariant_mean = calc_invariant ? mean(invariants) : missing,
        invariant_min = calc_invariant ? minimum(invariants) : missing,
        invariant_max = calc_invariant ? maximum(invariants) : missing,
        gap_min = calc_lowest_evals ? minimum(localiser_gaps) : missing,
        gap_mean = calc_lowest_evals ? mean(localiser_gaps) : missing,
        gap_max = calc_lowest_evals ? maximum(localiser_gaps) : missing,
        lowest_eigenvalues = calc_lowest_evals ? join(eigenvalue_groups, ";") : missing,
        n_samples = length(x0s) * length(kappas),
    )
end

end # module
