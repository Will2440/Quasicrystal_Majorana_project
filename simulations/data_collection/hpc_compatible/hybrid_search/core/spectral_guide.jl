module HybridSpectralGuide

using LinearAlgebra

export normal_spectrum, label_spectral_gaps, spectral_mu_seeds, labelled_mu_gaps

function normal_spectrum(N::Integer, hoppings::AbstractVector{<:Real},
                         sequence::AbstractVector{<:Integer})
    N >= 2 || throw(ArgumentError("N must be at least 2"))
    length(sequence) >= N - 1 || throw(ArgumentError("sequence is shorter than N-1"))
    length(hoppings) == 2 || throw(ArgumentError("exactly two hopping amplitudes are required"))
    all(value -> isfinite(value) && value > 0, hoppings) ||
        throw(ArgumentError("hopping amplitudes must be finite and positive"))
    all(index -> index in (1, 2), @view sequence[1:(N - 1)]) ||
        throw(ArgumentError("sequence entries must be 1 or 2"))

    off_diagonal = [-Float64(hoppings[sequence[index]]) for index in 1:(N - 1)]
    return eigvals(SymTridiagonal(zeros(Float64, N), off_diagonal))
end

function best_gap_label(position::Float64, phi::Float64, p_range, q_max::Integer)
    isfinite(position) || throw(ArgumentError("IDOS position must be finite"))
    isfinite(phi) && abs(phi) > eps(Float64) ||
        throw(ArgumentError("sequence slope must be finite and nonzero"))
    q_max >= 0 || throw(ArgumentError("q_max must be nonnegative"))

    best = (p=0, q=0, position=0.0, residual=Inf)
    for p in p_range, q in -q_max:q_max
        predicted = p + q * phi
        residual = abs(position - predicted)
        if residual < best.residual - 1e-12 ||
           (abs(residual - best.residual) <= 1e-12 &&
            (abs(q), abs(p)) < (abs(best.q), abs(best.p)))
            best = (p=Int(p), q=Int(q), position=predicted, residual=residual)
        end
    end
    return best
end

function label_spectral_gaps(eigenvalues::AbstractVector{<:Real}, phi::Real;
                             p_range=-1:2, q_max::Integer=20,
                             tie_tolerance::Real=1.5 / length(eigenvalues),
                             min_gap_width::Real=0.0)
    values = sort(Float64.(eigenvalues))
    length(values) >= 2 || throw(ArgumentError("at least two eigenvalues are required"))
    all(isfinite, values) || throw(ArgumentError("eigenvalues must be finite"))
    isfinite(tie_tolerance) && tie_tolerance >= 0 ||
        throw(ArgumentError("tie_tolerance must be finite and nonnegative"))
    isfinite(min_gap_width) && min_gap_width >= 0 ||
        throw(ArgumentError("min_gap_width must be finite and nonnegative"))

    gaps = NamedTuple[]
    N = length(values)
    for index in 1:(N - 1)
        lower, upper = values[index], values[index + 1]
        width = upper - lower
        width >= min_gap_width || continue
        label = best_gap_label(index / N, Float64(phi), p_range, q_max)
        push!(gaps, (
            index=index, energy_low=lower, energy_high=upper,
            energy_center=(lower + upper) / 2, width=width,
            idos_fraction=index / N, p=label.p, q=label.q,
            label_fraction=label.position, label_residual=label.residual,
            labelled=label.residual <= tie_tolerance,
        ))
    end
    return gaps
end

function spectral_mu_seeds(eigenvalues::AbstractVector{<:Real}, mu_critical::Real,
                           delta::Real, u_bounds;
                           window_factor::Real=1.0,
                           minimum_window::Real=0.0,
                           points_per_edge::Integer=5)
    isfinite(mu_critical) && mu_critical > 0 ||
        throw(ArgumentError("mu_critical must be finite and positive"))
    isfinite(delta) && delta >= 0 || throw(ArgumentError("Delta must be finite and nonnegative"))
    isfinite(window_factor) && window_factor >= 0 ||
        throw(ArgumentError("window_factor must be finite and nonnegative"))
    isfinite(minimum_window) && minimum_window >= 0 ||
        throw(ArgumentError("minimum_window must be finite and nonnegative"))
    points_per_edge >= 3 && isodd(points_per_edge) ||
        throw(ArgumentError("points_per_edge must be an odd integer of at least three"))
    length(u_bounds) == 2 && isfinite(u_bounds[1]) && isfinite(u_bounds[2]) &&
        u_bounds[1] < u_bounds[2] ||
        throw(ArgumentError("u_bounds must be finite and increasing"))

    window = max(Float64(minimum_window), Float64(window_factor) * Float64(delta))
    mu_min, mu_max = Float64.(u_bounds) .* Float64(mu_critical)
    seeds = Float64[]
    for energy in eigenvalues
        candidate_mu = Float64(energy)
        mu_min <= candidate_mu <= mu_max || continue
        for mu in range(candidate_mu - window, candidate_mu + window; length=points_per_edge)
            mu_min <= mu <= mu_max && push!(seeds, mu / mu_critical)
        end
    end
    return sort!(unique!(seeds))
end

function labelled_mu_gaps(eigenvalues::AbstractVector{<:Real}, gaps)
    labelled = NamedTuple[]
    for gap in gaps
        gap.labelled || continue
        gap.energy_low > 0 || continue
        push!(labelled, (
            mu_low=gap.energy_low, mu_high=gap.energy_high,
            mu_center=gap.energy_center, p=gap.p, q=gap.q,
            label_residual=gap.label_residual, width=gap.width,
        ))
    end
    return labelled
end

end
