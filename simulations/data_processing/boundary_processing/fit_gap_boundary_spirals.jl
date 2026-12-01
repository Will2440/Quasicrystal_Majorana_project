#!/usr/bin/env julia

using CSV
using DataFrames
using Plots
using Statistics

const PHI = (1 + sqrt(5)) / 2
const GOLDEN_SPIRAL_RATE = 2 * log(PHI) / pi
const FREE_RATE_LIMIT = 20.0
const MODELS = ("constant", "archimedean", "golden_phi_outward",
    "golden_phi_inward", "free_log_spiral")

function usage()
    println("Usage: julia fit_gap_boundary_spirals.jl <dataset_directory>")
    println("Reads array_N_gaps_rho_Delta.csv and writes raw-linear fit results to boundary_spiral_fits/.")
end

function extract_transition_points(grid)
    delta_min, delta_max = extrema(Float64.(grid.Delta))
    delta_max > delta_min || error("Need at least two distinct Delta values")
    points = DataFrame(low_gap=Int[], high_gap=Int[], branch=Int[], rho=Float64[], Delta=Float64[], theta=Float64[])
    skipped_jumps = 0

    for rho in sort(unique(Float64.(grid.rho)))
        row = sort(filter(point -> point.rho == rho, grid), :Delta)
        for index in 1:nrow(row)-1
            left_gap, right_gap = Int(row.N_gaps[index]), Int(row.N_gaps[index + 1])
            jump = abs(right_gap - left_gap)
            if jump > 1
                skipped_jumps += 1
                continue
            elseif jump != 1
                continue
            end
            delta_boundary = (Float64(row.Delta[index]) + Float64(row.Delta[index + 1])) / 2
            theta = 2pi * (delta_boundary - delta_min) / (delta_max - delta_min)
            push!(points, (min(left_gap, right_gap), max(left_gap, right_gap),
                0, rho, delta_boundary, theta))
        end
    end
    sort!(points, [:low_gap, :rho, :Delta])
    branch_counts = Dict{Tuple{Int, Float64}, Int}()
    for index in 1:nrow(points)
        key = (points.low_gap[index], points.rho[index])
        branch_counts[key] = get(branch_counts, key, 0) + 1
        points.branch[index] = branch_counts[key]
    end
    return points, skipped_jumps, (delta_min, delta_max)
end

function exponential_scale(theta, radius, rate)
    shape = exp.(rate .* theta)
    return sum(shape .* radius) / sum(abs2, shape)
end

function exponential_sse(theta, radius, rate)
    scale = exponential_scale(theta, radius, rate)
    return sum(abs2, radius .- scale .* exp.(rate .* theta))
end

function best_exponential_rate(theta, radius; lower=-FREE_RATE_LIMIT, upper=FREE_RATE_LIMIT)
    samples = range(lower, upper; length=81)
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

function fit_model(model, theta, radius)
    if model == "constant"
        return (a=mean(radius), b=0.0)
    elseif model == "archimedean"
        coefficients = hcat(ones(length(theta)), theta) \ radius
        return (a=coefficients[1], b=coefficients[2])
    elseif model == "golden_phi_outward"
        return (a=exponential_scale(theta, radius, GOLDEN_SPIRAL_RATE), b=GOLDEN_SPIRAL_RATE)
    elseif model == "golden_phi_inward"
        return (a=exponential_scale(theta, radius, -GOLDEN_SPIRAL_RATE), b=-GOLDEN_SPIRAL_RATE)
    elseif model == "free_log_spiral"
        rate = best_exponential_rate(theta, radius)
        return (a=exponential_scale(theta, radius, rate), b=rate)
    end
    error("Unknown fit model: $model")
end

function predict_model(model, theta, parameters)
    if model == "constant"
        return fill(parameters.a, length(theta))
    elseif model == "archimedean"
        return parameters.a .+ parameters.b .* theta
    end
    return parameters.a .* exp.(parameters.b .* theta)
end

function fit_metrics(observed, predicted)
    residuals = observed .- predicted
    sse = sum(abs2, residuals)
    centered_sse = sum(abs2, observed .- mean(observed))
    return (rmse=sqrt(mean(abs2, residuals)), mae=mean(abs.(residuals)),
        r_squared=centered_sse == 0 ? NaN : 1 - sse / centered_sse)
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
        parameters = fit_model(model, points.theta[train_indices], points.rho[train_indices])
        predictions = predict_model(model, points.theta[test_indices], parameters)
        append!(squared_errors, (points.rho[test_indices] .- predictions).^2)
    end
    return isempty(squared_errors) ? NaN : sqrt(mean(squared_errors))
end

function analyze_boundaries(points)
    results = DataFrame(low_gap=Int[], high_gap=Int[], branch=Int[], model=String[], n=Int[],
        n_rho=Int[], delta_min=Float64[], delta_max=Float64[], theta_min=Float64[],
        theta_max=Float64[], scale=Float64[], rate_per_radian=Float64[],
        rate_at_search_bound=Bool[], rmse=Float64[], mae=Float64[],
        r_squared=Float64[], cv_rmse=Float64[])

    for boundary_group in groupby(points, [:low_gap, :branch])
        low_gap = boundary_group.low_gap[1]
        branch = boundary_group.branch[1]
        boundary = sort(boundary_group, :rho)
        nrow(boundary) >= 8 || continue
        for model in MODELS
            parameters = fit_model(model, boundary.theta, boundary.rho)
            predictions = predict_model(model, boundary.theta, parameters)
            metrics = fit_metrics(boundary.rho, predictions)
            push!(results, (low_gap, low_gap + 1, branch, model, nrow(boundary),
                length(unique(boundary.rho)), minimum(boundary.Delta), maximum(boundary.Delta),
                minimum(boundary.theta), maximum(boundary.theta), parameters.a, parameters.b,
                model == "free_log_spiral" && abs(parameters.b) >= 0.999 * FREE_RATE_LIMIT,
                metrics.rmse, metrics.mae, metrics.r_squared,
                cross_validated_rmse(model, boundary)))
        end
    end
    return results
end

function write_report(path, dataset_path, grid, points, results, skipped_jumps, delta_range)
    open(path, "w") do io
        println(io, "# Gap-boundary spiral fit analysis")
        println(io)
        println(io, "Input: `$(abspath(dataset_path))`")
        println(io, "Samples: $(nrow(grid)); rho values: $(length(unique(grid.rho))); Delta range: $(delta_range)")
        println(io, "Recorded gap-count range: $(extrema(grid.N_gaps)); adjacent-count boundary observations: $(nrow(points))")
        println(io, "Observed count jumps larger than one, excluded from fitting: $(skipped_jumps)")
        println(io)
        println(io, "Angles use the linear Delta mapping theta = 2*pi*(Delta - Delta_min)/(Delta_max - Delta_min); fitted radii are the raw linear rho values. No log transform is applied to measured coordinates or residuals.")
        println(io)
        println(io, "The 0/1 interface is unavailable because the recorded minimum gap count is $(minimum(grid.N_gaps)).")
        println(io)
        println(io, "Models compared: constant-radius baseline; Archimedean r=a+b*theta; scaled golden spirals r=a*phi^(+/-2*theta/pi), with phi growth per 90 degrees; free-pitch logarithmic spiral r=a*exp(b*theta). The golden spiral uses its natural exponential form but is fitted by minimizing raw-rho squared error.")
        println(io)
        println(io, "Repeated crossings at a given rho are assigned branch numbers by increasing Delta. Fits are evaluated separately for each ordered branch with at least eight rho samples. Branch labels are geometric ordering, not a claim that branches cannot reconnect. `cv_rmse` holds out complete rho values in five deterministic folds.")
        println(io)
        println(io, "The free-pitch spiral search is bounded to |b| <= $(FREE_RATE_LIMIT) radians^-1. Fits reaching this bound are flagged in `fit_metrics.csv`; their preferred pitch is not resolved within the tested interval.")
        println(io)
        println(io, "## Aggregate model accuracy")
        println(io)
        if isempty(results)
            println(io, "No interfaces had enough observations for fitting.")
        else
            summary = combine(groupby(results, :model),
                :rmse => median => :median_rmse,
                :cv_rmse => median => :median_cv_rmse,
                :r_squared => median => :median_r_squared,
                :rate_at_search_bound => sum => :rate_bound_hits,
                nrow => :branches)
            sort!(summary, :median_cv_rmse)
            println(io, "| Model | Branches | Median raw RMSE | Median 5-fold CV RMSE | Median R^2 | Free-rate bound hits |")
            println(io, "|---|---:|---:|---:|---:|---:|")
            for row in eachrow(summary)
                println(io, "| $(row.model) | $(row.branches) | $(round(row.median_rmse; sigdigits=5)) | $(round(row.median_cv_rmse; sigdigits=5)) | $(round(row.median_r_squared; sigdigits=5)) | $(row.rate_bound_hits) |")
            end
            println(io)
            branch_winners = combine(groupby(results, [:low_gap, :branch])) do group
                (best_model=group.model[argmin(group.cv_rmse)],)
            end
            winner_counts = combine(groupby(branch_winners, :best_model), nrow => :branches)
            println(io, "Best 5-fold CV model counts by branch: ", join(
                ["$(row.best_model)=$(row.branches)" for row in eachrow(winner_counts)], ", "))
            free_rates = filter(row -> row.model == "free_log_spiral", results).rate_per_radian
            free_quantiles = quantile(free_rates, [0.25, 0.5, 0.75])
            println(io, "Free-pitch rate b (rad^-1), quartiles [25%, 50%, 75%]: ",
                join(round.(free_quantiles; sigdigits=5), ", "))
            println(io)
            println(io, "The lowest median cross-validated RMSE is the best aggregate predictor among these candidates; it does not by itself establish a Fibonacci mechanism. See the CSV for each interface and all fitted parameters.")
        end
    end
end

function save_accuracy_plot(results, path)
    p = plot(; xlabel="Lower gap count k for k/(k+1) boundary", ylabel="5-fold CV RMSE in rho",
        title="Raw-linear gap-boundary fit accuracy", legend=:outerright,
        size=(1200, 700), dpi=160)
    for (model, label, style) in (("constant", "Constant radius", :dot),
            ("archimedean", "Archimedean", :solid),
            ("golden_phi_outward", "Golden spiral, outward", :dash),
            ("golden_phi_inward", "Golden spiral, inward", :dashdot),
            ("free_log_spiral", "Free-pitch log spiral", :solid))
        subset = filter(row -> row.model == model, results)
        isempty(subset) && continue
        summary = combine(groupby(subset, :low_gap), :cv_rmse => median => :cv_rmse)
        sort!(summary, :low_gap)
        plot!(p, summary.low_gap, summary.cv_rmse; label, linestyle=style, marker=:circle, markersize=2)
    end
    savefig(p, path)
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

    points, skipped_jumps, delta_range = extract_transition_points(grid)
    results = analyze_boundaries(points)
    output_dir = joinpath(dataset_dir, "boundary_spiral_fits")
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "boundary_observations.csv"), points)
    CSV.write(joinpath(output_dir, "fit_metrics.csv"), results)
    write_report(joinpath(output_dir, "report.md"), input_path, grid,
        points, results, skipped_jumps, delta_range)
    save_accuracy_plot(results, joinpath(output_dir, "cv_rmse_by_boundary.svg"))
    println("Recorded $(nrow(points)) transition observations and $(nrow(results)) model/interface fits in $output_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end