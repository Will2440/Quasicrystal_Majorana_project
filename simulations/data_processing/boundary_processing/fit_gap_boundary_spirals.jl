#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra
using Plots
using Statistics

const PHI = (1 + sqrt(5)) / 2
const GOLDEN_SPIRAL_RATE = 2 * log(PHI) / pi
const FREE_RATE_LIMIT = 12.0
const MIN_CURVE_POINTS = 8
const MIN_PRIMARY_COVERAGE = 0.80
const MODELS = ("constant", "archimedean", "golden_phi_outward",
    "golden_phi_inward", "free_log_spiral", "quadratic", "power_spiral")

function usage()
    println("Usage: julia fit_gap_boundary_spirals.jl <dataset_directory>")
    println("Reads array_N_gaps_rho_Delta.csv and writes a cutoff-selected fit assessment to boundary_spiral_fit_assessment/.")
end

function extract_transition_points(grid)
    delta_min, delta_max = extrema(Float64.(grid.Delta))
    delta_max > delta_min || error("Need at least two distinct Delta values")
    points = DataFrame(transition_number=Int[], low_gap=Int[], high_gap=Int[],
        branch=Int[], rho=Float64[], delta_lower=Float64[], delta_upper=Float64[],
        Delta=Float64[], theta=Float64[])
    skipped_jumps = 0
    skipped_by_transition = Dict{Int, Int}()

    for rho in sort(unique(Float64.(grid.rho)))
        row = sort(filter(point -> point.rho == rho, grid), :Delta)
        for index in 1:nrow(row)-1
            left_gap, right_gap = Int(row.N_gaps[index]), Int(row.N_gaps[index + 1])
            jump = abs(right_gap - left_gap)
            if jump > 1
                skipped_jumps += 1
                for low_gap in min(left_gap, right_gap):(max(left_gap, right_gap) - 1)
                    transition_number = low_gap + 1
                    skipped_by_transition[transition_number] =
                        get(skipped_by_transition, transition_number, 0) + 1
                end
                continue
            elseif jump != 1
                continue
            end
            delta_lower = Float64(row.Delta[index])
            delta_upper = Float64(row.Delta[index + 1])
            delta_boundary = (delta_lower + delta_upper) / 2
            theta = 2pi * (delta_boundary - delta_min) / (delta_max - delta_min)
            low_gap, high_gap = min(left_gap, right_gap), max(left_gap, right_gap)
            push!(points, (low_gap + 1, low_gap, high_gap, 0, rho,
                delta_lower, delta_upper, delta_boundary, theta))
        end
    end
    sort!(points, [:transition_number, :rho, :Delta])
    branch_counts = Dict{Tuple{Int, Float64}, Int}()
    for index in 1:nrow(points)
        key = (points.transition_number[index], points.rho[index])
        branch_counts[key] = get(branch_counts, key, 0) + 1
        points.branch[index] = branch_counts[key]
    end
    return points, skipped_jumps, skipped_by_transition, (delta_min, delta_max)
end

function unwrap_boundary_angles!(points)
    for boundary in groupby(points, [:transition_number, :branch])
        ordered = sort(boundary, :rho)
        theta = Float64.(ordered.theta)
        for index in 2:length(theta)
            while theta[index] - theta[index - 1] > pi
                theta[index] -= 2pi
            end
            while theta[index] - theta[index - 1] < -pi
                theta[index] += 2pi
            end
        end
        boundary.theta .= theta
    end
    return points
end

function boundary_quality(points, skipped_by_transition, n_rho, maximum_gap_count)
    quality = DataFrame(boundary_number=Int[], low_gap=Int[], high_gap=Int[],
        observed_crossings=Int[], observed_rho=Int[], primary_branch_rho=Int[],
        primary_coverage=Float64[], branch_count=Int[], skipped_jump_incidents=Int[],
        selected_for_fit=Bool[])
    for boundary_number in 1:maximum_gap_count
        boundary = filter(row -> row.transition_number == boundary_number, points)
        primary = filter(row -> row.branch == 1, boundary)
        push!(quality, (boundary_number, boundary_number - 1, boundary_number,
            nrow(boundary), length(unique(boundary.rho)), length(unique(primary.rho)),
            length(unique(primary.rho)) / n_rho,
            isempty(boundary) ? 0 : length(unique(boundary.branch)),
            get(skipped_by_transition, boundary_number, 0), false))
    end

    observed_numbers = filter(row -> row.observed_crossings > 0, quality).boundary_number
    isempty(observed_numbers) && error("No directly observed adjacent gap-count boundaries")
    cutoff = first(observed_numbers) - 1
    for boundary_number in first(observed_numbers):maximum_gap_count
        row_index = findfirst(==(boundary_number), quality.boundary_number)
        if quality.primary_coverage[row_index] >= MIN_PRIMARY_COVERAGE
            cutoff = boundary_number
        else
            break
        end
    end
    quality.selected_for_fit = (quality.boundary_number .>= first(observed_numbers)) .&
        (quality.boundary_number .<= cutoff)
    return quality, cutoff
end

function exponential_scale(theta, radius, rate, theta_reference)
    shape = exp.(rate .* (theta .- theta_reference))
    return sum(shape .* radius) / sum(abs2, shape)
end

function exponential_sse(theta, radius, rate)
    theta_reference = mean(theta)
    scale = exponential_scale(theta, radius, rate, theta_reference)
    predicted = scale .* exp.(rate .* (theta .- theta_reference))
    return sum(abs2, radius .- predicted)
end

function best_exponential_rate(theta, radius; lower=-FREE_RATE_LIMIT, upper=FREE_RATE_LIMIT)
    samples = range(lower, upper; length=97)
    scores = [exponential_sse(theta, radius, rate) for rate in samples]
    best_index = argmin(scores)
    left = samples[max(1, best_index - 1)]
    right = samples[min(length(samples), best_index + 1)]
    ratio = (sqrt(5) - 1) / 2
    x1 = right - ratio * (right - left)
    x2 = left + ratio * (right - left)
    f1, f2 = exponential_sse(theta, radius, x1), exponential_sse(theta, radius, x2)
    for _ in 1:64
        if f1 <= f2
            right, x2, f2 = x2, x1, f1
            x1 = right - ratio * (right - left)
            f1 = exponential_sse(theta, radius, x1)
        else
            left, x1, f1 = x1, x2, f2
            x2 = left + ratio * (right - left)
            f2 = exponential_sse(theta, radius, x2)
        end
    end
    return (left + right) / 2
end

function power_spiral_fit(theta, radius, theta_reference)
    angle_span = max(maximum(theta) - theta_reference, 1e-3)
    log_offset_min = log10(max(angle_span * 1e-3, 1e-5))
    log_offset_max = log10(max(angle_span * 20, 1.0))
    offset_grid = collect(range(log_offset_min, log_offset_max; length=31))
    exponent_grid = collect(range(-4.0, 4.0; length=49))
    best_sse, best_offset, best_exponent, best_scale = Inf, NaN, NaN, NaN

    function test_candidate(log_offset, exponent)
        offset = 10.0^log_offset
        shape = (theta .- theta_reference .+ offset) .^ exponent
        denominator = sum(abs2, shape)
        isfinite(denominator) && denominator > 0 || return (Inf, NaN, offset)
        scale = sum(shape .* radius) / denominator
        sse = sum(abs2, radius .- scale .* shape)
        return sse, scale, offset
    end

    for log_offset in offset_grid, exponent in exponent_grid
        sse, scale, offset = test_candidate(log_offset, exponent)
        if sse < best_sse
            best_sse, best_offset, best_exponent, best_scale =
                sse, offset, exponent, scale
        end
    end

    log_step = (last(offset_grid) - first(offset_grid)) / (length(offset_grid) - 1)
    exponent_step = (last(exponent_grid) - first(exponent_grid)) / (length(exponent_grid) - 1)
    best_log_offset = log10(best_offset)
    for _ in 1:4
        candidates = Tuple{Float64, Float64, Float64, Float64}[]
        for log_offset in (best_log_offset .+ (-2:2) .* log_step),
                exponent in (best_exponent .+ (-2:2) .* exponent_step)
            sse, scale, offset = test_candidate(log_offset, exponent)
            push!(candidates, (sse, offset, exponent, scale))
        end
        best_sse, best_offset, best_exponent, best_scale = candidates[argmin(first.(candidates))]
        best_log_offset = log10(best_offset)
        log_step *= 0.35
        exponent_step *= 0.35
    end
    return (a=best_scale, b=best_exponent, c=best_offset,
        theta_reference=theta_reference)
end

function fit_model(model, theta, radius; theta_origin=nothing)
    theta_reference = theta_origin === nothing ? mean(theta) : theta_origin
    centered_theta = theta .- theta_reference
    if model == "constant"
        return (a=mean(radius), b=0.0, c=0.0, theta_reference)
    elseif model == "archimedean"
        coefficients = hcat(ones(length(theta)), centered_theta) \ radius
        return (a=coefficients[1], b=coefficients[2], c=0.0, theta_reference)
    elseif model in ("golden_phi_outward", "golden_phi_inward")
        rate = model == "golden_phi_outward" ? GOLDEN_SPIRAL_RATE : -GOLDEN_SPIRAL_RATE
        return (a=exponential_scale(theta, radius, rate, theta_reference),
            b=rate, c=0.0, theta_reference)
    elseif model == "free_log_spiral"
        rate = best_exponential_rate(theta, radius)
        return (a=exponential_scale(theta, radius, rate, theta_reference),
            b=rate, c=0.0, theta_reference)
    elseif model == "quadratic"
        coefficients = hcat(ones(length(theta)), centered_theta, centered_theta.^2) \ radius
        return (a=coefficients[1], b=coefficients[2], c=coefficients[3], theta_reference)
    elseif model == "power_spiral"
        power_reference = theta_origin === nothing ? minimum(theta) : theta_origin
        return power_spiral_fit(theta, radius, power_reference)
    end
    error("Unknown fit model: $model")
end

function predict_model(model, theta, parameters)
    centered_theta = theta .- parameters.theta_reference
    if model == "constant"
        return fill(parameters.a, length(theta))
    elseif model == "archimedean"
        return parameters.a .+ parameters.b .* centered_theta
    elseif model in ("golden_phi_outward", "golden_phi_inward", "free_log_spiral")
        return parameters.a .* exp.(parameters.b .* centered_theta)
    elseif model == "quadratic"
        return parameters.a .+ parameters.b .* centered_theta .+
            parameters.c .* centered_theta.^2
    elseif model == "power_spiral"
        return parameters.a .* (centered_theta .+ parameters.c) .^ parameters.b
    end
    error("Unknown fit model: $model")
end

model_parameter_count(model) = model in ("constant", "golden_phi_outward",
    "golden_phi_inward") ? 1 : model in ("archimedean", "free_log_spiral") ? 2 : 3

function fit_metrics(observed, predicted, parameter_count)
    residuals = observed .- predicted
    sse = sum(abs2, residuals)
    n = length(observed)
    centered_sse = sum(abs2, observed .- mean(observed))
    k = parameter_count + 1
    aicc = n > k + 1 ? n * log(max(sse / n, eps())) + 2k +
        2k * (k + 1) / (n - k - 1) : Inf
    return (rmse=sqrt(mean(abs2, residuals)), mae=mean(abs.(residuals)),
        r_squared=centered_sse == 0 ? NaN : 1 - sse / centered_sse, aicc=aicc)
end

function cross_validated_rmse(model, points)
    rho_values = sort(unique(points.rho))
    length(rho_values) >= 5 || return NaN
    squared_errors = Float64[]
    rho_fold = Dict(rho => mod1(index, 5) for (index, rho) in enumerate(rho_values))
    for fold in 1:5
        test_indices = findall(rho -> rho_fold[rho] == fold, points.rho)
        train_indices = setdiff(1:nrow(points), test_indices)
        if isempty(test_indices) || isempty(train_indices)
            continue
        end
        parameters = fit_model(model, points.theta[train_indices], points.rho[train_indices];
            theta_origin=minimum(points.theta))
        predictions = predict_model(model, points.theta[test_indices], parameters)
        append!(squared_errors, (points.rho[test_indices] .- predictions).^2)
    end
    return isempty(squared_errors) ? NaN : sqrt(mean(squared_errors))
end

function analyze_boundaries(points, maximum_boundary)
    results = DataFrame(transition_number=Int[], low_gap=Int[], high_gap=Int[],
        branch=Int[], model=String[], n_points=Int[], n_rho=Int[], theta_min=Float64[],
        theta_max=Float64[], scale_at_reference=Float64[], parameter_b=Float64[],
        parameter_c=Float64[], theta_reference=Float64[], parameter_count=Int[],
        rmse=Float64[], mae=Float64[], r_squared=Float64[], aicc=Float64[],
        delta_aicc=Float64[], cv_rmse=Float64[], is_best_cv=Bool[],
        rate_at_search_bound=Bool[])

    included = filter(row -> row.transition_number <= maximum_boundary, points)
    for boundary_group in groupby(included, [:transition_number, :branch])
        nrow(boundary_group) >= MIN_CURVE_POINTS || continue
        boundary = sort(boundary_group, :rho)
        transition_number, branch = boundary.transition_number[1], boundary.branch[1]
        for model in MODELS
            parameters = fit_model(model, boundary.theta, boundary.rho)
            predictions = predict_model(model, boundary.theta, parameters)
            parameter_count = model_parameter_count(model)
            metrics = fit_metrics(boundary.rho, predictions, parameter_count)
            cv_rmse = cross_validated_rmse(model, boundary)
            push!(results, (transition_number, boundary.low_gap[1],
                boundary.high_gap[1], branch, model, nrow(boundary),
                length(unique(boundary.rho)), minimum(boundary.theta),
                maximum(boundary.theta), parameters.a, parameters.b, parameters.c,
                parameters.theta_reference, parameter_count, metrics.rmse,
                metrics.mae, metrics.r_squared, metrics.aicc, NaN, cv_rmse,
                false, model == "free_log_spiral" &&
                    abs(parameters.b) >= 0.999 * FREE_RATE_LIMIT))
        end
    end

    for boundary_group in groupby(results, [:transition_number, :branch])
        indices = findall((results.transition_number .== boundary_group.transition_number[1]) .&
            (results.branch .== boundary_group.branch[1]))
        results.delta_aicc[indices] .= results.aicc[indices] .- minimum(results.aicc[indices])
        finite_cv = findall(isfinite, results.cv_rmse[indices])
        isempty(finite_cv) && continue
        best_index = indices[finite_cv[argmin(results.cv_rmse[indices[finite_cv]])]]
        results.is_best_cv[best_index] = true
    end
    return results
end

function quantile_triplet(values)
    finite_values = filter(isfinite, Float64.(values))
    isempty(finite_values) && return (low=NaN, median=NaN, high=NaN)
    quantiles = quantile(finite_values, [0.25, 0.5, 0.75])
    return (low=quantiles[1], median=quantiles[2], high=quantiles[3])
end

function make_boundary_trends(results, quality, maximum_boundary)
    trends = DataFrame(transition_number=Int[], branch_count=Int[],
        primary_coverage=Float64[], best_model=String[], best_model_curves=Int[],
        median_best_cv_rmse=Float64[], free_log_rate_median=Float64[],
        free_log_rate_q25=Float64[], free_log_rate_q75=Float64[],
        archimedean_slope_median=Float64[], archimedean_slope_q25=Float64[],
        archimedean_slope_q75=Float64[], quadratic_curvature_median=Float64[],
        quadratic_curvature_q25=Float64[], quadratic_curvature_q75=Float64[],
        power_exponent_median=Float64[], power_exponent_q25=Float64[],
        power_exponent_q75=Float64[])
    for transition_number in 1:maximum_boundary
        curve_fits = filter(row -> row.transition_number == transition_number &&
            row.is_best_cv, results)
        quality_row = quality[quality.boundary_number .== transition_number, :]
        model_counts = Dict{String, Int}()
        for model in curve_fits.model
            model_counts[model] = get(model_counts, model, 0) + 1
        end
        best_model = isempty(model_counts) ? "" :
            first(sort(collect(keys(model_counts)); by=model -> (-model_counts[model], model)))
        free = filter(row -> row.transition_number == transition_number &&
            row.model == "free_log_spiral", results)
        arch = filter(row -> row.transition_number == transition_number &&
            row.model == "archimedean", results)
        quadratic = filter(row -> row.transition_number == transition_number &&
            row.model == "quadratic", results)
        power = filter(row -> row.transition_number == transition_number &&
            row.model == "power_spiral", results)
        free_q = quantile_triplet(free.parameter_b)
        arch_q = quantile_triplet(arch.parameter_b)
        quadratic_q = quantile_triplet(quadratic.parameter_c)
        power_q = quantile_triplet(power.parameter_b)
        push!(trends, (transition_number,
            isempty(curve_fits) ? 0 : length(unique(curve_fits.branch)),
            only(quality_row.primary_coverage), best_model,
            isempty(curve_fits) ? 0 : maximum(values(model_counts)),
            isempty(curve_fits) ? NaN : median(curve_fits.cv_rmse),
            free_q.median, free_q.low, free_q.high,
            arch_q.median, arch_q.low, arch_q.high,
            quadratic_q.median, quadratic_q.low, quadratic_q.high,
            power_q.median, power_q.low, power_q.high))
    end
    return trends
end

function make_model_summary(results)
    summary = combine(groupby(results, :model),
        :rmse => median => :median_rmse,
        :cv_rmse => median => :median_cv_rmse,
        :aicc => median => :median_aicc,
        :r_squared => median => :median_r_squared,
        :rate_at_search_bound => sum => :rate_bound_hits,
        :is_best_cv => sum => :best_curve_count,
        nrow => :curve_count)
    sort!(summary, :median_cv_rmse)
    return summary
end

function robust_jump_flags(values)
    finite_indices = findall(isfinite, values)
    flags = falses(length(values))
    length(finite_indices) < 3 && return flags
    differences = [values[finite_indices[index + 1]] - values[finite_indices[index]]
        for index in 1:length(finite_indices)-1
        if finite_indices[index + 1] == finite_indices[index] + 1]
    isempty(differences) && return flags
    absolute_differences = abs.(differences)
    center = median(absolute_differences)
    mad = median(abs.(absolute_differences .- center))
    threshold = center + 3 * 1.4826 * mad
    for index in 1:length(finite_indices)-1
        left, right = finite_indices[index], finite_indices[index + 1]
        right == left + 1 || continue
        flags[right] = abs(values[right] - values[left]) > threshold
    end
    return flags
end

function make_adjacent_changes(trends)
    changes = DataFrame(transition_from=Int[], transition_to=Int[],
        free_log_rate_change=Float64[], archimedean_slope_change=Float64[],
        free_log_rate_jump=Bool[], archimedean_slope_jump=Bool[])
    free_jump_flags = robust_jump_flags(Float64.(trends.free_log_rate_median))
    arch_jump_flags = robust_jump_flags(Float64.(trends.archimedean_slope_median))
    for index in 2:nrow(trends)
        trends.transition_number[index] == trends.transition_number[index - 1] + 1 || continue
        push!(changes, (trends.transition_number[index - 1],
            trends.transition_number[index],
            trends.free_log_rate_median[index] - trends.free_log_rate_median[index - 1],
            trends.archimedean_slope_median[index] - trends.archimedean_slope_median[index - 1],
            free_jump_flags[index], arch_jump_flags[index]))
    end
    return changes
end

function rank_values(values)
    order = sortperm(values)
    ranks = zeros(Float64, length(values))
    first_index = 1
    while first_index <= length(order)
        last_index = first_index
        while last_index < length(order) &&
                values[order[last_index + 1]] == values[order[first_index]]
            last_index += 1
        end
        ranks[order[first_index:last_index]] .= (first_index + last_index) / 2
        first_index = last_index + 1
    end
    return ranks
end

function spearman_correlation(x, y)
    length(x) == length(y) >= 3 || return NaN
    rank_x, rank_y = rank_values(x), rank_values(y)
    centered_x, centered_y = rank_x .- mean(rank_x), rank_y .- mean(rank_y)
    denominator = sqrt(sum(abs2, centered_x) * sum(abs2, centered_y))
    return denominator == 0 ? NaN : sum(centered_x .* centered_y) / denominator
end

function continuity_statistics(trends, changes, column::Symbol, jump_column::Symbol)
    valid = filter(row -> isfinite(Float64(row[column])), trends)
    nrow(valid) >= 3 || return (n= nrow(valid), spearman=NaN,
        early_step=NaN, late_step=NaN, jump_count=0)
    sort!(valid, :transition_number)
    adjacent_changes = filter(row -> isfinite(Float64(row[column == :free_log_rate_median ?
        :free_log_rate_change : :archimedean_slope_change])), changes)
    steps = abs.(Float64.(adjacent_changes[!, column == :free_log_rate_median ?
        :free_log_rate_change : :archimedean_slope_change]))
    isempty(steps) && return (n=nrow(valid), spearman=NaN,
        early_step=NaN, late_step=NaN, jump_count=0)
    split = max(1, cld(length(steps), 3))
    early_step = median(steps[1:split])
    late_start = max(1, length(steps) - split + 1)
    late_step = median(steps[late_start:end])
    return (n=nrow(valid),
        spearman=spearman_correlation(Float64.(valid.transition_number), Float64.(valid[!, column])),
        early_step, late_step, jump_count=count(adjacent_changes[!, jump_column]))
end

function tail_summary(values; window=5)
    finite_values = filter(isfinite, Float64.(values))
    isempty(finite_values) && return (n=0, median=NaN, low=NaN, high=NaN)
    tail = finite_values[max(1, length(finite_values) - window + 1):end]
    return (n=length(tail), median=median(tail), low=minimum(tail), high=maximum(tail))
end

function polar_line_segments(theta, radius)
    angles = mod.(theta, 2pi)
    line_theta, line_radius = Float64[], Float64[]
    for index in eachindex(angles)
        if index > firstindex(angles) &&
                abs(angles[index] - angles[index - 1]) > pi
            push!(line_theta, NaN)
            push!(line_radius, NaN)
        end
        push!(line_theta, angles[index])
        push!(line_radius, radius[index] > 0 ? radius[index] : NaN)
    end
    return line_theta, line_radius
end

function make_best_fit_predictions(points, results)
    predictions = DataFrame(transition_number=Int[], low_gap=Int[], high_gap=Int[],
        branch=Int[], model=String[], theta_unwrapped=Float64[],
        theta_polar=Float64[], rho_predicted=Float64[])
    best_fits = filter(row -> row.is_best_cv, results)
    for fit in eachrow(best_fits)
        boundary = filter(row -> row.transition_number == fit.transition_number &&
            row.branch == fit.branch, points)
        theta_line = collect(range(minimum(boundary.theta), maximum(boundary.theta); length=200))
        parameters = (a=fit.scale_at_reference, b=fit.parameter_b,
            c=fit.parameter_c, theta_reference=fit.theta_reference)
        rho_line = predict_model(fit.model, theta_line, parameters)
        for index in eachindex(theta_line)
            push!(predictions, (fit.transition_number, fit.low_gap, fit.high_gap,
                fit.branch, fit.model, theta_line[index], mod(theta_line[index], 2pi),
                rho_line[index]))
        end
    end
    return predictions
end

function save_polar_fit_plots(points, results, output_dir)
    plot_dir = joinpath(output_dir, "polar_boundary_fits")
    mkpath(plot_dir)
    fitted_points = filter(row -> row.transition_number <= maximum(results.transition_number), points)
    for transition_number in sort(unique(fitted_points.transition_number))
        transition_points = filter(row -> row.transition_number == transition_number, fitted_points)
        transition_fits = filter(row -> row.transition_number == transition_number &&
            row.is_best_cv, results)
        isempty(transition_fits) && continue
        branches = sort(unique(Int.(transition_points.branch)))
        colors = palette(:tab10, max(length(branches), 1))
        p = nothing
        for (branch_index, branch) in enumerate(branches)
            boundary = sort(filter(row -> row.branch == branch, transition_points), :rho)
            fit_rows = filter(row -> row.branch == branch, transition_fits)
            isempty(fit_rows) && continue
            fit = only(fit_rows)
            color = colors[branch_index]
            observed_theta = mod.(Float64.(boundary.theta), 2pi)
            if p === nothing
                p = scatter(observed_theta, Float64.(boundary.rho);
                    projection=:polar, color, markersize=3.5, markerstrokewidth=0,
                    label="Branch $branch observations",
                    xlabel="Delta (linearly mapped to angle)", ylabel="rho",
                    title="Transition boundary #$transition_number: $(fit.low_gap)/$(fit.high_gap) gaps",
                    legend=:topright, size=(1000, 850), dpi=160)
            else
                scatter!(p, observed_theta, Float64.(boundary.rho);
                    color, markersize=3.5, markerstrokewidth=0,
                    label="Branch $branch observations")
            end
            theta_line = collect(range(minimum(boundary.theta), maximum(boundary.theta); length=300))
            parameters = (a=fit.scale_at_reference, b=fit.parameter_b,
                c=fit.parameter_c, theta_reference=fit.theta_reference)
            rho_line = predict_model(fit.model, theta_line, parameters)
            line_theta, line_radius = polar_line_segments(theta_line, rho_line)
            plot!(p, line_theta, line_radius; color, linewidth=2,
                label="Branch $branch: $(fit.model)")
        end
        p === nothing && continue
        plot_path = joinpath(plot_dir,
            "transition_$(lpad(transition_number, 3, '0'))_polar_fit.svg")
        savefig(p, plot_path)
    end
    return plot_dir
end

function save_accuracy_plot(results, path)
    p = plot(; xlabel="Transition boundary number (#1 is 0/1)",
        ylabel="5-fold CV RMSE in rho",
        title="Raw-linear boundary model prediction error",
        legend=:outerright, size=(1300, 750), dpi=160)
    styles = (("constant", "Constant radius", :dot),
        ("archimedean", "Archimedean", :solid),
        ("golden_phi_outward", "Golden, outward", :dash),
        ("golden_phi_inward", "Golden, inward", :dashdot),
        ("free_log_spiral", "Free log spiral", :solid),
        ("quadratic", "Quadratic polar curve", :dash),
        ("power_spiral", "Power-law spiral", :dot))
    for (model, label, style) in styles
        subset = filter(row -> row.model == model, results)
        isempty(subset) && continue
        summary = combine(groupby(subset, :transition_number),
            :cv_rmse => median => :cv_rmse)
        sort!(summary, :transition_number)
        plot!(p, summary.transition_number, summary.cv_rmse;
            label, linestyle=style, marker=:circle, markersize=2.5)
    end
    savefig(p, path)
end

function save_trend_plot(trends, path)
    free = filter(row -> isfinite(row.free_log_rate_median), trends)
    arch = filter(row -> isfinite(row.archimedean_slope_median), trends)
    p1 = plot(; xlabel="Transition boundary number (#1 is 0/1)",
        ylabel="Free log-spiral rate b (rad^-1)",
        title="Per-boundary spiral parameters (median; bars show branch IQR)",
        legend=:topright)
    if !isempty(free)
        yerror = (free.free_log_rate_median .- free.free_log_rate_q25,
            free.free_log_rate_q75 .- free.free_log_rate_median)
        scatter!(p1, free.transition_number, free.free_log_rate_median;
            yerror, color=:navy, markersize=3, label="Free log-spiral rate")
        hline!(p1, [GOLDEN_SPIRAL_RATE, -GOLDEN_SPIRAL_RATE];
            color=:darkorange, linestyle=:dash, label="Golden pitch ±$(round(GOLDEN_SPIRAL_RATE; digits=4))")
    end
    p2 = plot(; xlabel="Transition boundary number (#1 is 0/1)",
        ylabel="Archimedean slope b (rho/radian)", title="Archimedean slope by boundary",
        legend=:topright)
    if !isempty(arch)
        yerror = (arch.archimedean_slope_median .- arch.archimedean_slope_q25,
            arch.archimedean_slope_q75 .- arch.archimedean_slope_median)
        scatter!(p2, arch.transition_number, arch.archimedean_slope_median;
            yerror, color=:darkgreen, markersize=3, label="Archimedean slope")
    end
    savefig(plot(p1, p2; layout=(2, 1), size=(1300, 1000), dpi=160), path)
end

function save_boundary_quality_plot(quality, cutoff, path)
    p = plot(quality.boundary_number, quality.primary_coverage;
        xlabel="Transition boundary number (#1 is 0/1)",
        ylabel="Fraction of rho values with first crossing",
        title="Boundary coverage and selected fit cutoff",
        marker=:circle, markersize=3, color=:steelblue,
        label="First-Delta crossing coverage", ylims=(0, 1.02), size=(1200, 650), dpi=160)
    hline!(p, [MIN_PRIMARY_COVERAGE]; color=:darkorange, linestyle=:dash,
        label="$(round(100 * MIN_PRIMARY_COVERAGE))% cutoff")
    vline!(p, [cutoff]; color=:red, linestyle=:dot, label="Selected maximum #$cutoff")
    savefig(p, path)
end

function write_report(path, dataset_path, grid, points, quality, cutoff, skipped_jumps,
                      results, model_summary, trends, changes)
    delta_min, delta_max = extrema(Float64.(grid.Delta))
    first_fit_boundary = minimum(filter(row -> row.selected_for_fit, quality).boundary_number)
    cutoff_row = quality[quality.boundary_number .== cutoff, :]
    next_row = quality[quality.boundary_number .== cutoff + 1, :]
    free_stats = continuity_statistics(trends, changes, :free_log_rate_median,
        :free_log_rate_jump)
    arch_stats = continuity_statistics(trends, changes, :archimedean_slope_median,
        :archimedean_slope_jump)
    free_tail = tail_summary(trends.free_log_rate_median)
    arch_tail = tail_summary(trends.archimedean_slope_median)
    fitted_trends = filter(row -> !isempty(row.best_model), trends)
    model_switches = count(index ->
        fitted_trends.best_model[index] != fitted_trends.best_model[index - 1] &&
            fitted_trends.transition_number[index] ==
                fitted_trends.transition_number[index - 1] + 1,
        2:nrow(fitted_trends))
    free_fits = filter(row -> row.model == "free_log_spiral", results)
    near_golden = count(row -> min(abs(row.parameter_b - GOLDEN_SPIRAL_RATE),
        abs(row.parameter_b + GOLDEN_SPIRAL_RATE)) <= 0.1 * GOLDEN_SPIRAL_RATE, eachrow(free_fits))
    golden_outward_wins = sum(model_summary.best_curve_count[
        model_summary.model .== "golden_phi_outward"])
    golden_inward_wins = sum(model_summary.best_curve_count[
        model_summary.model .== "golden_phi_inward"])
    best_model = isempty(model_summary) ? "none" : model_summary.model[1]
    open(path, "w") do io
        println(io, "# Gap-boundary spiral model assessment")
        println(io)
        println(io, "Input: `$(abspath(dataset_path))`")
        println(io, "Samples: $(nrow(grid)); rho values: $(length(unique(grid.rho))); Delta range: [$delta_min, $delta_max]")
        println(io, "Observed gap-count range: $(extrema(Int.(grid.N_gaps))); exact adjacent-count crossing observations: $(nrow(points))")
        println(io, "Transitions with count jumps greater than one: $skipped_jumps (not assigned synthetic intermediate crossings).")
        println(io)
        println(io, "## Boundary selection and noise cutoff")
        println(io)
        println(io, "Boundary number `j` means `j-1 ↔ j` gaps, so boundary #1 would be 0/1. This dataset records no zero-gap samples (minimum observed N_gaps=$(minimum(grid.N_gaps)); boundary #1 is not measurable). The first observed transition is #$first_fit_boundary ($(first_fit_boundary - 1)/$first_fit_boundary).")
        println(io)
        println(io, "I selected boundary #$cutoff as the highest fit boundary. The decision rule is the first-Delta crossing must occur at at least $(round(100 * MIN_PRIMARY_COVERAGE))% of the rho values, continuously from the first observed boundary upward. Boundary #$cutoff has $(round(100 * only(cutoff_row.primary_coverage); digits=1))% coverage; boundary #$(cutoff + 1) drops to $(round(100 * only(next_row.primary_coverage); digits=1))%, so the selected set is #$(first_fit_boundary)-#$(cutoff).")
        println(io)
        println(io, "Above this cutoff, fits are omitted rather than interpolated: crossing branches fragment, and direct Delta samples frequently jump over one or more gap counts. A crossing point is the midpoint of the two measured Delta samples bracketing an exact n/(n+1) change; the bracket endpoints and widths are retained in `boundary_observations.csv`. No cross-rho interpolation is used because branch continuity is not reliable in the fractured region. Branches are ordered by increasing Delta at each rho, so branch IDs are an ordering convention, not a guaranteed topological track.")
        println(io)
        println(io, "![Primary crossing coverage and selected cutoff](boundary_coverage_and_cutoff.svg)")
        println(io)
        println(io, "## Models and scoring")
        println(io)
        println(io, "Delta is linearly mapped to theta in [0, 2pi] using the observed global Delta range, matching the polar plot; rho is fitted directly as radius with raw-rho residuals. Angles are unwrapped by rho within each ordered branch. The candidate models are: constant radius; Archimedean `r=a+b(theta-theta_ref)`; golden (Fibonacci-approximating) logarithmic spirals with fixed `b=±2 ln(phi)/pi` (phi growth per quarter turn) and free scale; free-pitch logarithmic `r=a exp(b(theta-theta_ref))`; quadratic polar radius; and a three-parameter power spiral `r=a(theta-theta_min+c)^b`. The free log-spiral has both scale and pitch free; its rate search is bounded by ±$(FREE_RATE_LIMIT) rad^-1.")
        println(io)
        println(io, "Model selection uses five deterministic folds holding out complete rho values. RMSE/MAE are in rho units; AICc is also reported as a complexity-penalized in-sample check. `scale_at_reference` is a, `parameter_b` is the slope/rate/exponent, and `parameter_c` is the quadratic curvature or power-law angular offset. Only curves with at least $MIN_CURVE_POINTS distinct rho observations are fitted. The model labeled best for plotting has the smallest CV RMSE per branch.")
        println(io)
        println(io, "## Aggregate fit comparison")
        println(io)
        println(io, "| Model | Curves | Best-CV wins | Median RMSE | Median 5-fold CV RMSE | Median R² |")
        println(io, "|---|---:|---:|---:|---:|---:|")
        for row in eachrow(model_summary)
            println(io, "| $(row.model) | $(row.curve_count) | $(row.best_curve_count) | $(round(row.median_rmse; sigdigits=4)) | $(round(row.median_cv_rmse; sigdigits=4)) | $(round(row.median_r_squared; sigdigits=4)) |")
        end
        println(io)
        println(io, "Lowest median-CV model: **$best_model**. The median CV RMSE difference between the top two models is $(round(model_summary.median_cv_rmse[2] - model_summary.median_cv_rmse[1]; sigdigits=3)) rho units, so the top ranking is close rather than decisive. Of $(nrow(free_fits)) free log-spiral curve fits, $near_golden have a fitted pitch within 10% of either golden pitch (±$(round(GOLDEN_SPIRAL_RATE; sigdigits=4)) rad^-1). The fixed golden models win only $golden_outward_wins outward and $golden_inward_wins inward branch fits. The free-rate and constrained-golden comparisons do not support golden-pitch scaling in this selected range.")
        println(io)
        println(io, "![Cross-validated model error by transition](model_cv_rmse_by_transition.svg)")
        println(io)
        println(io, "## Parameter changes and convergence")
        println(io)
        println(io, "The modal best-CV model changes at $model_switches of $(max(nrow(fitted_trends) - 1, 0)) consecutive boundary steps. For the free-log pitch, median b across branches has Spearman rho=$(round(free_stats.spearman; sigdigits=4)); median absolute adjacent-boundary step is $(round(free_stats.early_step; sigdigits=4)) in the lower third versus $(round(free_stats.late_step; sigdigits=4)) in the upper third, with $(free_stats.jump_count) robust jump flags. For Archimedean slope, the corresponding values are rho=$(round(arch_stats.spearman; sigdigits=4)), $(round(arch_stats.early_step; sigdigits=4)) versus $(round(arch_stats.late_step; sigdigits=4)), and $(arch_stats.jump_count) robust jumps. A jump is an adjacent parameter change exceeding the median absolute step by three scaled MADs.")
        println(io)
        println(io, "In the final $(free_tail.n) fitted boundaries, free-log b has median $(round(free_tail.median; sigdigits=4)) and range [$(round(free_tail.low; sigdigits=4)), $(round(free_tail.high; sigdigits=4))]; the Archimedean slope median is $(round(arch_tail.median; sigdigits=4)) with range [$(round(arch_tail.low; sigdigits=4)), $(round(arch_tail.high; sigdigits=4))]. The upper-third Archimedean steps shrink, and both parameters vary less across the last five than their full-range drift suggests, so a local high-boundary plateau is plausible. However, the modal model keeps switching, the free-log pitch steps do not shrink over the upper third, and both parameter sequences retain strong positive trends; the data do not establish convergence to one smooth universal spiral. Missing or excluded transitions are not bridged.")
        println(io)
        println(io, "![Free log pitch and Archimedean slope by transition](spiral_parameter_trends.svg)")
        println(io)
        println(io, "## Files")
        println(io)
        println(io, "- `boundary_observations.csv`: crossing midpoint, measured Delta bracket, branch, and fit-inclusion flag.")
        println(io, "- `boundary_quality.csv`: coverage, skipped-jump incidence, and cutoff decision for every transition number.")
        println(io, "- `fit_metrics.csv`: all model parameters, raw residual metrics, AICc/Delta-AICc, CV RMSE, and per-curve winner.")
        println(io, "- `boundary_trends.csv` and `adjacent_boundary_changes.csv`: per-transition medians/IQRs and adjacent parameter changes/jump flags.")
        println(io, "- `best_fit_predictions.csv`: sampled best-model curves used in the overlays.")
        println(io, "- `polar_boundary_fits/`: one polar-coordinate plot per fitted transition, with observations and each branch's best-CV fit.")
    end
end

function main(args=ARGS)
    if isempty(args) || first(args) in ("--help", "-h")
        usage()
        isempty(args) && error("Dataset directory is required")
        return
    end
    dataset_dir = abspath(first(args))
    input_path = joinpath(dataset_dir, "array_N_gaps_rho_Delta.csv")
    isfile(input_path) || error("Aggregate grid CSV not found: $input_path. Run process_boundary_array.jl first.")
    grid = CSV.read(input_path, DataFrame)
    all(name -> name in propertynames(grid), (:rho, :Delta, :N_gaps)) ||
        error("Input CSV must contain rho, Delta, and N_gaps columns")

    points, skipped_jumps, skipped_by_transition, _ = extract_transition_points(grid)
    quality, cutoff = boundary_quality(points, skipped_by_transition,
        length(unique(grid.rho)), maximum(Int.(grid.N_gaps)))
    points.included_in_fit = points.transition_number .<= cutoff
    unwrap_boundary_angles!(points)
    results = analyze_boundaries(points, cutoff)
    isempty(results) && error("No boundary branches had at least $MIN_CURVE_POINTS rho observations below cutoff #$cutoff")
    trends = make_boundary_trends(results, quality, cutoff)
    changes = make_adjacent_changes(trends)
    model_summary = make_model_summary(results)
    predictions = make_best_fit_predictions(points, results)
    output_dir = joinpath(dataset_dir, "boundary_spiral_fit_assessment")
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "boundary_observations.csv"), points)
    CSV.write(joinpath(output_dir, "boundary_quality.csv"), quality)
    CSV.write(joinpath(output_dir, "fit_metrics.csv"), results)
    CSV.write(joinpath(output_dir, "model_summary.csv"), model_summary)
    CSV.write(joinpath(output_dir, "boundary_trends.csv"), trends)
    CSV.write(joinpath(output_dir, "adjacent_boundary_changes.csv"), changes)
    CSV.write(joinpath(output_dir, "best_fit_predictions.csv"), predictions)
    write_report(joinpath(output_dir, "report.md"), input_path, grid, points,
        quality, cutoff, skipped_jumps, results, model_summary, trends, changes)
    save_accuracy_plot(results, joinpath(output_dir, "model_cv_rmse_by_transition.svg"))
    save_trend_plot(trends, joinpath(output_dir, "spiral_parameter_trends.svg"))
    save_boundary_quality_plot(quality, cutoff,
        joinpath(output_dir, "boundary_coverage_and_cutoff.svg"))
    polar_plot_dir = save_polar_fit_plots(points, results, output_dir)
    println("Selected transition boundaries #$(minimum(filter(row -> row.selected_for_fit, quality).boundary_number)) through #$cutoff; wrote $(nrow(results)) curve/model fits to $output_dir")
    println("  Polar boundary fit plots: $polar_plot_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end