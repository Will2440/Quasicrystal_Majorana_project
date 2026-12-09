module KappaSurfaceLookup

using CSV, DataFrames

export KappaSurface, load_surface, estimate

const NEAR_ZERO_THRESHOLD = 1e-10
const DELTA_INTERPOLATION_POINTS = 5

struct KappaSurface
    rhos::Vector{Float64}
    deltas::Vector{Float64}
    log_kappas::Matrix{Float64}
    N::Int
    t1::Float64
    sequence_slope::Float64
    sequence_phason::Float64
    repaired_nodes::Int
    source_path::String
end

function consistent_value(values, label; atol=1e-12)
    result = Float64(first(values))
    all(value -> isapprox(Float64(value), result; rtol=1e-10, atol=atol), values) ||
        error("Kappa surface has inconsistent $label values")
    return result
end

function load_surface(path::AbstractString)
    isfile(path) || error("Kappa surface CSV not found: $path")
    table = CSV.read(path, DataFrame)
    required = (:rho, :Delta, :mu, :N, :t1, :sequence_slope, :sequence_phason,
                :positive_2, :positive_3)
    all(column -> column in propertynames(table), required) ||
        error("Kappa surface CSV is missing required columns: $(join(required, ", "))")
    nrow(table) > 0 || error("Kappa surface CSV contains no samples")

    rhos = sort!(unique(Float64.(table.rho)))
    deltas = sort!(unique(Float64.(table.Delta)))
    all(value -> isfinite(value) && value > 0, rhos) ||
        error("Kappa surface rho values must be finite and positive")
    all(value -> isfinite(value) && value > 0, deltas) ||
        error("Kappa surface Delta values must be finite and positive")

    N_values = Float64.(table.N)
    all(value -> isfinite(value) && isinteger(value) && value > 0, N_values) ||
        error("Kappa surface N values must be positive integers")
    N = Int(first(N_values))
    all(==(N), Int.(N_values)) || error("Kappa surface has inconsistent N values")
    t1 = consistent_value(table.t1, "t1")
    t1 > 0 || error("Kappa surface t1 must be positive")
    sequence_slope = consistent_value(table.sequence_slope, "sequence_slope")
    sequence_phason = consistent_value(table.sequence_phason, "sequence_phason")
    abs(consistent_value(table.mu, "mu")) <= 1e-12 ||
        error("Kappa surface must be calibrated at mu=0")

    values = fill(NaN, length(rhos), length(deltas))
    seen = Set{Tuple{Float64,Float64}}()
    repaired_nodes = 0
    for row in eachrow(table)
        rho, delta = Float64(row.rho), Float64(row.Delta)
        key = (rho, delta)
        key in seen && error("Duplicate kappa surface sample at rho=$rho, Delta=$delta")
        push!(seen, key)

        positive_2, positive_3 = Float64(row.positive_2), Float64(row.positive_3)
        isfinite(positive_2) && positive_2 >= 0 && isfinite(positive_3) && positive_3 > 0 ||
            error("Kappa surface eigenvalues must be finite at rho=$rho, Delta=$delta")
        energy_proxy = if positive_2 < NEAR_ZERO_THRESHOLD
            positive_3 >= NEAR_ZERO_THRESHOLD ||
                error("No reliable replacement eigenvalue at rho=$rho, Delta=$delta")
            repaired_nodes += 1
            positive_3
        else
            positive_2
        end
        kappa = 2 * energy_proxy / N
        isfinite(kappa) && kappa > 0 ||
            error("Invalid kappa estimate at rho=$rho, Delta=$delta")
        values[searchsortedfirst(rhos, rho), searchsortedfirst(deltas, delta)] = log(kappa)
    end

    expected_samples = length(rhos) * length(deltas)
    nrow(table) == expected_samples ||
        error("Kappa surface must cover a rectangular rho-Delta mesh; expected $expected_samples samples, found $(nrow(table))")
    all(isfinite, values) || error("Kappa surface has missing rho-Delta mesh cells")
    return KappaSurface(rhos, deltas, values, N, t1, sequence_slope,
        sequence_phason, repaired_nodes, abspath(path))
end

function checked_coordinate(axis, value::Real, label::AbstractString)
    coordinate = Float64(value)
    isfinite(coordinate) || error("$label query must be finite")
    lower, upper = first(axis), last(axis)
    tolerance = 1e-12 * max(abs(lower), abs(upper), 1.0)
    lower - tolerance <= coordinate <= upper + tolerance ||
        error("$label=$coordinate is outside the calibrated range [$lower, $upper]")
    return clamp(coordinate, lower, upper)
end

function exact_index(axis, value::Float64)
    index = searchsortedfirst(axis, value)
    for candidate in (index - 1, index)
        if 1 <= candidate <= length(axis) &&
                isapprox(axis[candidate], value; rtol=1e-12, atol=1e-14)
            return candidate
        end
    end
    return nothing
end

function bracket(axis, value::Float64, label::AbstractString)
    exact = exact_index(axis, value)
    exact !== nothing && return (exact, exact)
    length(axis) > 1 || error("$label interpolation requires more than one calibrated value")
    upper = searchsortedfirst(axis, value)
    return (upper - 1, upper)
end

function interpolate_rho(surface::KappaSurface, rho::Float64, delta_index::Int)
    lower, upper = bracket(surface.rhos, rho, "rho")
    lower == upper && return surface.log_kappas[lower, delta_index]
    fraction = (rho - surface.rhos[lower]) / (surface.rhos[upper] - surface.rhos[lower])
    return (1 - fraction) * surface.log_kappas[lower, delta_index] +
        fraction * surface.log_kappas[upper, delta_index]
end

function lagrange_value(x::Float64, xs::Vector{Float64}, ys::Vector{Float64})
    result = 0.0
    for i in eachindex(xs)
        term = ys[i]
        for j in eachindex(xs)
            i == j && continue
            term *= (x - xs[j]) / (xs[i] - xs[j])
        end
        result += term
    end
    isfinite(result) || error("Kappa surface interpolation produced a non-finite result")
    return result
end

function estimate(surface::KappaSurface, rho::Real, delta::Real)
    rho_value = checked_coordinate(surface.rhos, rho, "rho")
    delta_value = checked_coordinate(surface.deltas, delta, "Delta")

    delta_exact = exact_index(surface.deltas, delta_value)
    if delta_exact !== nothing
        return exp(interpolate_rho(surface, rho_value, delta_exact))
    end

    point_count = min(DELTA_INTERPOLATION_POINTS, length(surface.deltas))
    point_count > 1 || error("Delta interpolation requires at least two calibrated Delta values")
    upper = searchsortedfirst(surface.deltas, delta_value)
    start = clamp(upper - fld(point_count, 2), 1, length(surface.deltas) - point_count + 1)
    indices = collect(start:(start + point_count - 1))
    xs = log.(surface.deltas[indices])
    ys = [interpolate_rho(surface, rho_value, index) for index in indices]
    estimate = exp(lagrange_value(log(delta_value), xs, ys))
    isfinite(estimate) && estimate > 0 ||
        error("Kappa surface interpolation produced an invalid kappa")
    return estimate
end

end
