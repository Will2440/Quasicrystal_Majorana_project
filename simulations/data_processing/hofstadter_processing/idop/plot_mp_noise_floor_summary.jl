using CSV
using DataFrames
using Plots
using Printf

const SIMULATIONS_DIR = normpath(joinpath(@__DIR__, "..", "..", ".."))
const DEFAULT_CSV_PATH = joinpath(SIMULATIONS_DIR, "results", "mp_noise_floor_summary.csv")
const DEFAULT_OUTPUT_DIR = joinpath(SIMULATIONS_DIR, "results", "mp_noise_floor_plots")

const SWEEP_SETTINGS = (
    (
        name="chain_length",
        x_label="Chain length L (sites; stored as N)",
        title="Chain length",
        color=:steelblue,
    ),
    (
        name="rho",
        x_label="Hopping ratio rho = t2/t1",
        title="Rho sweep",
        color=:darkorange,
    ),
    (
        name="Delta",
        x_label="Pairing Delta",
        title="Delta sweep",
        color=:firebrick,
    ),
)

format_parameter(value::Real) = @sprintf("%.3g", value)

function parameter_range(values)
    sorted_values = sort(unique(Float64.(values)))
    return "$(format_parameter(first(sorted_values)))-$(format_parameter(last(sorted_values)))"
end

function panel_title(group::AbstractDataFrame, setting)
    range_text = parameter_range(group.varied_value)
    first_row = first(group)
    fixed_text = if setting.name == "chain_length"
        "rho=$(format_parameter(first_row.rho)), Delta=$(format_parameter(first_row.Delta))"
    elseif setting.name == "rho"
        "L=$(first_row.N), Delta=$(format_parameter(first_row.Delta))"
    else
        "L=$(first_row.N), rho=$(format_parameter(first_row.rho))"
    end
    return "$(setting.title): $(range_text)\n$(fixed_text)"
end

function make_sweep_plot(group::AbstractDataFrame, setting; shared_ylims=nothing,
                         combined::Bool=false)
    x_label = combined && setting.name != "chain_length" ? "" : setting.x_label
    y_label = combined && setting.name != "chain_length" ? "" :
              "5th-percentile floor, log10(MP + 1 + sigma)"
    delta_ticks = sort(unique(Float64.(group.varied_value)))
    x_ticks = setting.name == "Delta" ?
        (delta_ticks, map(value -> @sprintf("%.3g", value), delta_ticks)) : :auto
    plot_options = (
        xlabel=x_label,
        ylabel=y_label,
        title=panel_title(group, setting),
        label="",
        color=setting.color,
        linewidth=2.0,
        marker=:circle,
        markersize=4,
        framestyle=:box,
        grid=true,
        gridalpha=0.25,
        legend=false,
        xscale=:identity,
        xticks=x_ticks,
        ylims=isnothing(shared_ylims) ? :auto : shared_ylims,
        titlefontsize=combined ? 10 : 12,
        guidefontsize=combined ? 9 : 11,
        tickfontsize=combined ? 8 : 10,
    )
    return plot(group.varied_value, group.noise_floor_log10; plot_options...)
end

function main()
    length(ARGS) <= 2 || error(
        "Usage: julia plot_mp_noise_floor_summary.jl [summary.csv] [output_directory]",
    )
    csv_path = isempty(ARGS) ? DEFAULT_CSV_PATH : abspath(ARGS[1])
    output_dir = length(ARGS) < 2 ? DEFAULT_OUTPUT_DIR : abspath(ARGS[2])
    isfile(csv_path) || error("Noise-floor summary CSV not found: $csv_path")

    df = CSV.read(csv_path, DataFrame)
    required = ("sweep", "varied_value", "N", "rho", "Delta", "noise_floor_log10")
    missing_columns = filter(column -> !(column in names(df)), required)
    isempty(missing_columns) || error("Missing CSV columns: $(join(missing_columns, ", "))")
    all(isfinite, df.noise_floor_log10) || error("CSV contains non-finite noise-floor values")

    groups = Dict{String,DataFrame}()
    for setting in SWEEP_SETTINGS
        group = sort(filter(:sweep => ==(setting.name), df), :varied_value)
        isempty(group) && error("No rows found for sweep '$(setting.name)'")
        groups[setting.name] = group
    end

    floor_min = minimum(df.noise_floor_log10)
    floor_max = maximum(df.noise_floor_log10)
    y_padding = max(0.04 * (floor_max - floor_min), 0.15)
    shared_ylims = (floor_min - y_padding, floor_max + y_padding)
    mkpath(output_dir)

    for setting in SWEEP_SETTINGS
        group = groups[setting.name]
        plot_figure = make_sweep_plot(group, setting)
        path = joinpath(output_dir, "mp_noise_floor_$(setting.name).svg")
        savefig(plot_figure, path)
        println("Saved $path")
    end

    panels = [
        make_sweep_plot(groups[setting.name], setting; shared_ylims=shared_ylims, combined=true)
        for setting in SWEEP_SETTINGS
    ]
    combined = plot(
        panels...;
        layout=(1, length(panels)),
        size=(1650, 620),
        dpi=180,
        plot_title="Estimated MP noise floors across parameter sweeps",
        plot_titlefontsize=14,
    )
    combined_path = joinpath(output_dir, "mp_noise_floor_combined.svg")
    savefig(combined, combined_path)
    println("Saved $combined_path")
    println("Source CSV: $csv_path")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end