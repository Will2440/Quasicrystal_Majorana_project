using Colors
using BSON
using DataFrames
using JLD2
using Plots
using Printf
using Statistics

const MP_FLOOR_QUANTILE = 0.05
const DEFAULT_MP_LOG_SIGMA = 1e-19
const DEFAULT_SHADE_ALPHA = 1.0
const TARGET_RHO = 1.5
const DATASET_GRADIENT_EPSILON = 0.065
const Y_AXIS_PADDING_BELOW = 0.05
const Y_AXIS_PADDING_ABOVE = 0.02
const DATA_ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "raw_data", "MP-QC-SC_rerun"))
const RESULTS_ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "results", "MP-QC-SC_rerun"))
const DATASET_MARKERS = Dict(
    "rho" => "_Delta(0p05-0p05-1)_",
    "delta" => "_Delta(",
)

function load_results(folder::AbstractString)
    files = sort(filter(name -> endswith(name, ".jld2") || endswith(name, ".bson"), readdir(folder)))
    isempty(files) && error("No JLD2 or BSON files found in $folder")

    frames = DataFrame[]
    for filename in files
        path = joinpath(folder, filename)
        data = endswith(filename, ".bson") ? BSON.load(path) : JLD2.load(path)
        key = endswith(filename, ".bson") ? :results_df : "results_df"
        haskey(data, key) || error("Missing results_df in $filename")
        push!(frames, DataFrame(data[key]))
    end

    df = vcat(frames...; cols=:union)
    required = ("N", "t_n", "mu", "Delta", "sequence_id", "mp")
    missing_columns = filter(column -> !(column in names(df)), required)
    isempty(missing_columns) || error("Missing required columns: $(join(missing_columns, ", "))")
    return df
end

analytic_mu_c(slope::Real, t1::Real, t2::Real) =
    2.0 * ((1.0 - slope) * t1 + slope * t2)

analytic_gradient_mu_c(slope::Real, t1::Real, t2::Real, epsilon::Real) =
    2.0 * ((1.0 - slope) * t1 + (slope + epsilon) * t2)

function gradient_colors(count::Int, start_color, end_color)
    count == 1 && return [start_color]
    return [RGB(
        (1 - fraction) * red(start_color) + fraction * red(end_color),
        (1 - fraction) * green(start_color) + fraction * green(end_color),
        (1 - fraction) * blue(start_color) + fraction * blue(end_color),
    ) for fraction in range(0.0, 1.0; length=count)]
end

format_value(value::Real) = @sprintf("%.3f", value)
format_optional_value(value) = isnothing(value) ? "not found" : format_value(value)
format_token(value::Real) = replace(replace(string(value), "." => "p"), "-" => "m")

function contiguous_true_ranges(mask)
    ranges = UnitRange{Int}[]
    range_start = nothing
    for index in eachindex(mask)
        if mask[index] && isnothing(range_start)
            range_start = index
        elseif !mask[index] && !isnothing(range_start)
            push!(ranges, range_start:(index - 1))
            range_start = nothing
        end
    end
    !isnothing(range_start) && push!(ranges, range_start:lastindex(mask))
    return ranges
end

function last_level_crossing(x_values, y_values, level::Real)
    crossing_mu = nothing
    for index in 1:(length(x_values) - 1)
        x1, x2 = x_values[index], x_values[index + 1]
        y1, y2 = y_values[index], y_values[index + 1]
        all(isfinite, (x1, x2, y1, y2)) || continue
        (y1 <= level <= y2 || y2 <= level <= y1) || continue

        crossing = if y1 == y2
            x2
        elseif y1 == level
            x1
        elseif y2 == level
            x2
        else
            x1 + (level - y1) * (x2 - x1) / (y2 - y1)
        end
        crossing_mu = isnothing(crossing_mu) ? crossing : max(crossing_mu, crossing)
    end
    return crossing_mu
end

function make_overlay(curve_group, fixed_parameter::Symbol, varying_parameter::Symbol,
                      colors, shade_alpha::Float64, output_path::AbstractString;
                      show_annotations::Bool, global_stretch::Float64,
                      delta_adjusted::Bool=false)
    sort!(curve_group; by=curve -> getproperty(curve, varying_parameter))
    normalized_curves = [merge(curve, (
        y_normalized=(curve.log_values .- curve.floor_value) ./ -curve.floor_value,
    )) for curve in curve_group]
    p = plot(
        xlabel=show_annotations ? (delta_adjusted ?
            "Delta-adjusted normalized chemical potential (global stretch * mu / adjusted mu_c)" :
            "Globally stretched normalized chemical potential (delta*mu/mu_c)") : "",
        ylabel=show_annotations ? "Normalized log10(MP + 1)" : "",
        title="",
        xlims=(0.0, 1.0 + Y_AXIS_PADDING_BELOW),
        ylims=(-Y_AXIS_PADDING_BELOW, 1.0 + Y_AXIS_PADDING_ABOVE),
        yticks=(collect(range(0.0, 1.0; length=6)), string.(collect(range(-1.0, 0.0; length=6)))),
        label="",
        size=show_annotations ? (1450, 760) : (1050, 680),
        dpi=170,
        framestyle=:box,
        grid=true,
        gridalpha=0.22,
        legend=show_annotations ? :outerright : false,
        legendfontsize=7,
    )

    draw_order = fixed_parameter == :Delta ? reverse(eachindex(normalized_curves)) : eachindex(normalized_curves)
    for index in draw_order
        curve = normalized_curves[index]
        color = colors[index]
        finite_curve = isfinite.(curve.y_normalized)
        for segment in contiguous_true_ranges(finite_curve)
            length(segment) < 2 && continue
            plot!(
                p,
                curve.mu_normalized[segment],
                curve.y_normalized[segment];
                fillrange=-Y_AXIS_PADDING_BELOW,
                fillcolor=color,
                fillalpha=shade_alpha,
                linealpha=0.0,
                linewidth=0,
                label="",
            )
        end
        plot!(
            p,
            curve.mu_normalized,
            curve.y_normalized;
            color=color,
            linewidth=1.8,
            label=show_annotations ? (delta_adjusted ?
                "$(varying_parameter)=$(format_value(getproperty(curve, varying_parameter))); noise floor=$(format_value(curve.floor_value)); mu_c analytic=$(format_value(curve.mu_c_analytic)); gradient-adjusted=$(format_optional_value(curve.mu_c_gradient)); mu_c factor=$(format_value(curve.delta_factor)); adjusted mu_c=$(format_value(curve.mu_c_adjusted)); effective scale=$(format_value(curve.mu_c_adjusted/global_stretch)); global stretch=$(format_value(global_stretch)); last y=-0.5=$(format_optional_value(curve.mu_c_last_half))" :
                "$(varying_parameter)=$(format_value(getproperty(curve, varying_parameter))); noise floor=$(format_value(curve.floor_value)); mu_c analytic=$(format_value(curve.mu_c_analytic)); gradient-adjusted=$(format_optional_value(curve.mu_c_gradient)); effective scale=$(format_value(curve.mu_c/global_stretch)); stretch delta=$(format_value(global_stretch)); last y=-0.5=$(format_optional_value(curve.mu_c_last_half))") : "",
        )
    end

    hline!(p, [0.0]; color=:gray35, linestyle=:dot, linewidth=0.9, label="")
    hline!(p, [1.0]; color=:black, linestyle=:dash, linewidth=1.0, label="")
    savefig(p, output_path)
    println("Saved $(output_path)")
end

function make_unnormalized_curve_plot(curve, color, output_path::AbstractString)
    finite_curve = isfinite.(curve.mu_values) .& isfinite.(curve.log_values)
    finite_log_values = curve.log_values[finite_curve]
    y_min = min(minimum(finite_log_values), curve.floor_value)
    y_max = maximum(finite_log_values)
    y_padding = 0.04 * max(y_max - y_min, 1.0)
    p = plot(
        xlabel="Chemical potential mu",
        ylabel="log10(MP + 1)",
        title="rho=$(format_value(curve.rho)), Delta=$(format_value(curve.Delta))",
        xlims=(minimum(curve.mu_values), maximum(curve.mu_values)),
        ylims=(y_min - y_padding, y_max + y_padding),
        size=(1450, 760),
        dpi=170,
        framestyle=:box,
        grid=true,
        gridalpha=0.22,
        legend=:outerright,
        legendfontsize=8,
    )

    plot!(
        p,
        curve.mu_values[finite_curve],
        finite_log_values;
        color=color,
        linewidth=1.8,
        label="log10(MP + 1)",
    )
    hline!(
        p,
        [curve.floor_value];
        color=color,
        linestyle=:dot,
        linewidth=1.0,
        label="noise floor=$(format_value(curve.floor_value))",
    )
        vline!(p, [curve.mu_c_adjusted]; color=:black, linestyle=:dash, linewidth=1.2,
            label="adjusted mu_c=$(format_value(curve.mu_c_adjusted))")
    scatter!(
        p,
        curve.mu_values[finite_curve],
        finite_log_values;
        color=color,
        markershape=:circle,
        markersize=3,
        markerstrokewidth=0,
        alpha=0.75,
        label="data points",
    )
    savefig(p, output_path)
    println("Saved $(output_path)")
end

function main()
    1 <= length(ARGS) <= 8 || error(
        "Usage: julia plot_mp_vs_normalized_mu_delta_rho.jl <rho|delta> [shade_alpha] [analytic|last_half|analytic_gradient|delta_adjusted] [epsilon] [delta] [mp_log_sigma] [dataset_name_or_substring]; delta_adjusted syntax: delta [shade_alpha] delta_adjusted <mu_c_Delta_coefficient> <global_stretch> [mp_log_sigma] [dataset_name_or_substring]"
    )
    mode = ARGS[1]
    haskey(DATASET_MARKERS, mode) || error("Dataset mode must be 'rho' or 'delta'")
    shade_alpha = DEFAULT_SHADE_ALPHA
    normalization_method = "analytic_gradient"
    epsilon = DATASET_GRADIENT_EPSILON
    global_stretch = 1.0
    mp_log_sigma = DEFAULT_MP_LOG_SIGMA
    optional_args = collect(ARGS[2:end])
    if !isempty(optional_args) && !isnothing(tryparse(Float64, first(optional_args)))
        shade_alpha = parse(Float64, popfirst!(optional_args))
    end
    if !isempty(optional_args)
        normalization_method = popfirst!(optional_args)
        normalization_method in ("analytic", "last_half", "analytic_gradient", "delta_adjusted") ||
            error("Normalization method must be 'analytic', 'last_half', 'analytic_gradient', or 'delta_adjusted'")
    end
    delta_mu_c_coefficient = nothing
    dataset_filter = nothing
    if normalization_method == "delta_adjusted"
        mode == "delta" || error("delta_adjusted normalization is only available for mode 'delta'")
        length(optional_args) in (2, 3, 4) || error(
            "delta_adjusted requires a mu_c Delta coefficient and global_stretch, followed optionally by mp_log_sigma and dataset filter"
        )
        delta_mu_c_coefficient = something(tryparse(Float64, popfirst!(optional_args)), NaN)
        isfinite(delta_mu_c_coefficient) || error("mu_c Delta coefficient must be finite")
        global_stretch = something(tryparse(Float64, popfirst!(optional_args)), NaN)
        if !isempty(optional_args) && !isnothing(tryparse(Float64, first(optional_args)))
            mp_log_sigma = something(tryparse(Float64, popfirst!(optional_args)), NaN)
            isfinite(mp_log_sigma) && mp_log_sigma > 0 || error("mp_log_sigma must be a finite positive number")
        end
        !isempty(optional_args) && (dataset_filter = popfirst!(optional_args))
        isempty(optional_args) || error("Unexpected delta_adjusted arguments: $(join(optional_args, ", "))")
        isfinite(global_stretch) && global_stretch > 0 ||
            error("global stretch must be finite and positive")
        epsilon = DATASET_GRADIENT_EPSILON
    else
        dataset_filter = length(ARGS) == 7 ? pop!(optional_args) : nothing
    end
    if normalization_method in ("analytic_gradient", "delta_adjusted")
        length(optional_args) <= 3 || error("analytic_gradient accepts epsilon, global stretch delta, and optionally mp_log_sigma")
        if normalization_method == "analytic_gradient" && length(optional_args) == 3
            mp_log_sigma = tryparse(Float64, optional_args[3])
            isnothing(mp_log_sigma) && error("mp_log_sigma must be a finite positive number")
            isfinite(mp_log_sigma) && mp_log_sigma > 0 || error("mp_log_sigma must be a finite positive number")
            epsilon = tryparse(Float64, optional_args[1])
            global_stretch = something(tryparse(Float64, optional_args[2]), NaN)
        elseif normalization_method == "analytic_gradient" && isempty(optional_args)
            epsilon = DATASET_GRADIENT_EPSILON
            global_stretch = epsilon + 1.0
        elseif normalization_method == "analytic_gradient" && length(optional_args) == 1
            epsilon = tryparse(Float64, only(optional_args))
            isnothing(epsilon) && error("epsilon must be a finite number")
            global_stretch = epsilon + 1.0
        elseif normalization_method == "analytic_gradient" && length(optional_args) == 2
            epsilon = tryparse(Float64, optional_args[1])
            global_stretch = something(tryparse(Float64, optional_args[2]), NaN)
        end
        if normalization_method == "analytic_gradient"
            isnothing(epsilon) && error("epsilon must be a finite number")
            isfinite(epsilon) || error("epsilon must be finite")
            isfinite(global_stretch) && global_stretch > 0 ||
                error("global stretch delta must be finite and positive")
        end
    elseif !isempty(optional_args)
        error("Unexpected optional arguments: $(join(optional_args, ", "))")
    else
        epsilon = nothing
    end
    isfinite(shade_alpha) && 0.0 <= shade_alpha <= 1.0 ||
        error("shade_alpha must be a finite value between 0 and 1")

    isdir(DATA_ROOT) || error("Raw data directory not found: $DATA_ROOT")
    matching_datasets = filter(
        name -> isdir(joinpath(DATA_ROOT, name)) &&
               occursin(DATASET_MARKERS[mode], name) &&
               (isnothing(dataset_filter) || occursin(dataset_filter, name)),
        readdir(DATA_ROOT),
    )
    length(matching_datasets) == 1 || error(
        "Expected one dataset matching mode '$mode'" *
        (isnothing(dataset_filter) ? "" : " and filter '$dataset_filter'") *
        ", found $(length(matching_datasets)): $(join(matching_datasets, ", "))"
    )
    dataset_name = only(matching_datasets)
    raw_data_dir = joinpath(DATA_ROOT, dataset_name)
    output_dir = joinpath(RESULTS_ROOT, dataset_name, "mp_vs_normalized_mu_delta_rho")

    df = load_results(raw_data_dir)
    isempty(df) && error("No rows found in $raw_data_dir")
    n_values = unique(Int.(df.N))
    length(n_values) == 1 || error("Expected fixed N, found $(sort(n_values))")
    n_value = only(n_values)
    df.t1 = getindex.(df.t_n, 1)
    df.t2 = getindex.(df.t_n, 2)
    df.rho = df.t2 ./ df.t1
    fixed_parameter = mode == "rho" ? :Delta : :rho
    fixed_value = mode == "rho" ? 0.05 : TARGET_RHO
    varying_parameter = mode == "rho" ? :rho : :Delta
    df = filter(
        fixed_parameter => value -> isapprox(value, fixed_value; atol=1e-10, rtol=0.0),
        df,
    )
    isempty(df) && error("No rows found for $fixed_parameter=$fixed_value")
    slope = only(unique(Float64.(getindex.(df.sequence_id, 1))))

    grouped = combine(
        groupby(df, [:Delta, :rho, :mu]),
        :mp => mean => :mp,
        :t1 => first => :t1,
        :t2 => first => :t2,
    )

    curves = NamedTuple[]
    for group in groupby(grouped, [:Delta, :rho])
        sort!(group, :mu)
        t1 = Float64(first(group.t1))
        t2 = Float64(first(group.t2))
        mu_c_analytic = analytic_mu_c(slope, t1, t2)
        isfinite(mu_c_analytic) && mu_c_analytic > 0 ||
            error("Computed invalid analytic mu_c=$mu_c_analytic for rho=$(first(group.rho))")
        mu_c_gradient = isnothing(epsilon) ? nothing :
            analytic_gradient_mu_c(slope, t1, t2, epsilon)
        delta_factor = normalization_method == "delta_adjusted" ?
            1.0 + delta_mu_c_coefficient * Float64(first(group.Delta)) : 1.0
        isfinite(delta_factor) && delta_factor > 0 || error(
            "Computed invalid mu_c factor=$delta_factor for Delta=$(first(group.Delta)); require 1 + coefficient*Delta > 0"
        )
        floor_reference_mu_c = normalization_method in ("analytic_gradient", "delta_adjusted") ?
            mu_c_gradient * delta_factor : mu_c_analytic
        isfinite(floor_reference_mu_c) && floor_reference_mu_c > 0 ||
            error("Computed invalid floor-reference mu_c=$floor_reference_mu_c")
        mu_values = Float64.(group.mu)
        mu_floor_reference_normalized = mu_values ./ floor_reference_mu_c
        log_values = [
            isfinite(mp) ? log10(1.0 + mp + mp_log_sigma) : NaN for mp in group.mp
        ]
        visible = (0.0 .<= mu_floor_reference_normalized .<= 1.0) .& isfinite.(log_values)
        floor_samples = log_values[visible]
        isempty(floor_samples) && error(
            "No finite floor samples for Delta=$(first(group.Delta)), rho=$(first(group.rho))"
        )
        floor_value = quantile(floor_samples, MP_FLOOR_QUANTILE)
        floor_value < 0.0 || error(
            "Estimated floor must be below zero for Delta=$(first(group.Delta)), rho=$(first(group.rho)); got $floor_value"
        )
        y_normalized = (log_values .- floor_value) ./ -floor_value
        mu_c_last_half = last_level_crossing(mu_values, y_normalized, 0.5)
        normalization_method == "last_half" && isnothing(mu_c_last_half) && error(
            "Curve does not cross normalized y=-0.5 for rho=$(first(group.rho)), Delta=$(first(group.Delta))"
        )
        mu_c = if normalization_method == "last_half"
            mu_c_last_half
        elseif normalization_method in ("analytic_gradient", "delta_adjusted")
            mu_c_gradient
        else
            mu_c_analytic
        end
        isfinite(mu_c) && mu_c > 0 || error("Computed invalid selected mu_c=$mu_c")
        mu_c_adjusted = mu_c * delta_factor
        isfinite(mu_c_adjusted) && mu_c_adjusted > 0 ||
            error("Computed invalid adjusted mu_c=$mu_c_adjusted for Delta=$(first(group.Delta))")
        push!(curves, (
            Delta=Float64(first(group.Delta)),
            rho=Float64(first(group.rho)),
            delta_factor=delta_factor,
            mu_c=mu_c,
            mu_c_adjusted=mu_c_adjusted,
            mu_c_analytic=mu_c_analytic,
            mu_c_gradient=mu_c_gradient,
            mu_c_last_half=mu_c_last_half,
            mu_values=mu_values,
            mu_normalized=global_stretch .* mu_values ./ mu_c_adjusted,
            floor_value=floor_value,
            log_values=log_values,
        ))
    end

    mkpath(output_dir)
    println("Loaded $(nrow(df)) rows; N=$n_value, $(length(curves)) Delta/rho curves")
    println("Dataset mode=$mode; fixed $fixed_parameter=$fixed_value; varying $varying_parameter")
    println("Horizontal normalization method=$normalization_method")
    !isnothing(epsilon) && println("Gradient-adjusted scale uses 2*((1-slope)*t1+(slope+epsilon)*t2) with epsilon=$epsilon")
    println("Global horizontal stretch delta=$global_stretch; default relation is delta=1+epsilon; normalized x=delta*mu/mu_c")
    !isnothing(delta_mu_c_coefficient) && println("mu_c Delta coefficient=$delta_mu_c_coefficient; per-Delta factors: $(join(["Delta=$(format_value(curve.Delta)): $(format_value(curve.delta_factor))" for curve in sort(curves; by=curve -> curve.Delta)], "; ")); adjusted mu_c=mu_c*(1+coefficient*Delta)")
    println("Varying values: $(join(format_value.(sort(unique(getproperty.(curves, varying_parameter)))), ", "))")
    println("Using slope=$slope and mu_c(rho)=2*((1-slope)*t1+slope*t2)")
    println("Critical-scale comparison: $(join(["rho=$(format_value(curve.rho)), Delta=$(format_value(curve.Delta)): analytic=$(format_value(curve.mu_c_analytic)), gradient-adjusted=$(format_optional_value(curve.mu_c_gradient)), last y=-0.5=$(format_optional_value(curve.mu_c_last_half))" for curve in curves], "; "))")
    println("Per-curve floor estimates use quantile=$MP_FLOOR_QUANTILE: $(join(["Delta=$(format_value(curve.Delta)), rho=$(format_value(curve.rho)): $(format_value(curve.floor_value))" for curve in curves], "; "))")
    println("Each curve is normalized from its own estimated floor to log10(MP + 1)=0")
    println("Saving plots to $output_dir")

    varying_values = sort(unique(getproperty.(curves, varying_parameter)))
    color_start, color_end = mode == "rho" ?
        (RGB(0.04, 0.18, 0.61), RGB(0.86, 0.91, 1.0)) :
        (RGB(1.0, 0.87, 0.83), RGB(0.61, 0.04, 0.08))
    colors = gradient_colors(length(varying_values), color_start, color_end)
    sorted_curves = sort(curves; by=curve -> getproperty(curve, varying_parameter))
    method_suffix = normalization_method == "analytic" ? "" :
        normalization_method == "analytic_gradient" ? "_analytic_gradient_eps_$(replace(format_value(epsilon), "." => "p"))_stretch_$(replace(format_value(global_stretch), "." => "p"))" :
        normalization_method == "delta_adjusted" ? "_delta_adjusted_k_$(format_token(delta_mu_c_coefficient))_stretch_$(format_token(global_stretch))" :
        "_$(normalization_method)"
    stem = "fixed_$(fixed_parameter)_$(replace(format_value(fixed_value), "." => "p"))_overlay$(method_suffix)"
    for (suffix, show_annotations) in (("annotated", true), ("clean", false))
        path = joinpath(output_dir, "$(stem)_$(suffix).svg")
        make_overlay(
            sorted_curves, fixed_parameter, varying_parameter, colors, shade_alpha, path;
            show_annotations=show_annotations, global_stretch=global_stretch,
            delta_adjusted=normalization_method == "delta_adjusted",
        )
    end

    if mode == "delta"
        for (index, curve) in enumerate(sorted_curves)
            rho_path = joinpath(
                output_dir,
                "fixed_rho_$(replace(format_value(curve.rho), "." => "p"))_Delta_$(replace(format_value(curve.Delta), "." => "p"))_unnormalized.svg",
            )
            make_unnormalized_curve_plot(curve, colors[index], rho_path)
        end
    end
end

main()