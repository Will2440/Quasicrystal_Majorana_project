module BoundaryCoverage

export plan_grid, baseline_point_count, scaled_baseline_point_count

function scaled_baseline_point_count(count::Integer, parameter::Symbol, value::Real,
                                     reference::Real, factor::Real)
    count >= 3 || error("u_baseline_points must be at least 3")
    parameter in (:rho, :Delta) || error("u_baseline_scale_parameter must be :rho or :Delta")
    isfinite(value) && value > 0 || error("Baseline scaling value must be finite and positive")
    isfinite(reference) && reference > 0 || error("Baseline scaling reference must be finite and positive")
    isfinite(factor) && factor >= 1 || error("u_baseline_scale_factor must be finite and at least 1")
    exponent = parameter == :Delta ?
        log10(reference) - log10(value) :
        log10(value) - log10(reference)
    parameter == :Delta && exponent < 0 &&
        error("Baseline scaling value moved opposite to the Delta sweep direction")
    (exponent == 0 || factor == 1) && return count
    log_scaled_count = log(Float64(count)) + exponent * log(Float64(factor))
    log_scaled_count < log(Float64(typemax(Int))) ||
        error("Scaled u_baseline_points exceeds the maximum supported integer")
    return max(3, round(Int, exp(log_scaled_count)))
end

function baseline_point_count(bounds, count::Integer, mu_critical::Real, max_mu_spacing)
    max_mu_spacing === nothing && return count
    isfinite(max_mu_spacing) && max_mu_spacing > 0 || error("mu_baseline_spacing_max must be finite and positive")
    isfinite(mu_critical) && mu_critical > 0 || error("mu_critical must be finite and positive")
    span = Float64(bounds[2] - bounds[1]) * Float64(mu_critical)
    return max(count, ceil(Int, span / max_mu_spacing) + 1)
end

function plan_grid(bounds, count::Integer, exclusions, audit_count::Integer)
    lo, hi = Float64.(bounds)
    isfinite(lo) && isfinite(hi) && lo < hi || error("u_range must have finite increasing bounds")
    count >= 3 || error("u_baseline_points must be at least 3")
    audit_count >= 0 || error("audit_points_per_interval cannot be negative")
    intervals = sort([(max(lo, Float64(interval[1])), min(hi, Float64(interval[2])))
                      for interval in exclusions if interval[1] < interval[2]]; by=first)
    merged = Tuple{Float64,Float64}[]
    for (left, right) in intervals
        left < right || continue
        if !isempty(merged) && left <= merged[end][2]
            merged[end] = (merged[end][1], max(merged[end][2], right))
        else
            push!(merged, (left, right))
        end
    end
    regions = Tuple{Float64,Float64}[]
    cursor = lo
    for (left, right) in merged
        left > cursor && push!(regions, (cursor, left))
        cursor = right
    end
    cursor < hi && push!(regions, (cursor, hi))
    lengths = [right - left for (left, right) in regions]
    total = sum(lengths)
    points = Float64[lo, hi]
    if total > 0
        for ((left, right), length_region) in zip(regions, lengths)
            intervals_for_region = max(1, ceil(Int, (count - 1) * length_region / total))
            append!(points, range(left, right; length=intervals_for_region + 1))
        end
    end
    for (left, right) in merged
        audit_count > 0 && append!(points, range(left, right; length=audit_count + 2)[2:end-1])
    end
    sort!(unique!(points))
    return (points=points, exclusions=merged, regions=regions)
end

end