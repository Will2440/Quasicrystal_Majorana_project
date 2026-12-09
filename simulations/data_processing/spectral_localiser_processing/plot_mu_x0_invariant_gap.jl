using DataFrames
using Glob
using JLD2
using Plots

const project_root = normpath(joinpath(@__DIR__, "../../.."))
const raw_data_path = joinpath(project_root, "simulations/raw_data/specloc_app_data")
const default_data_path = joinpath(
    raw_data_path,
    "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(1p0-500p0-999)_kappa(0p0001-0p0001-1)"
)
const default_output_path = joinpath(
    project_root,
    "simulations/results/specloc_app_data",
    "mu_x0_kappa_1e-4"
)
const system_size = 500
const fixed_kappa = 1e-4
const mu_values = collect(range(0.0, 3.0; length=1201))
const x0_values = collect(range(1.0, 500.0; length=999))
const invariant_candidates = (:specloc_invariant, :specloc_winding)

function required_columns!(data::DataFrame, file_path::String, columns)
    missing_columns = filter(column -> !(column in propertynames(data)), columns)
    isempty(missing_columns) ||
        error("Missing columns $missing_columns in $file_path")
end

function parse_arguments(args)
    data_path = default_data_path
    output_path = default_output_path
    data_path_was_set = false
    index = 1

    while index <= length(args)
        argument = args[index]
        if argument == "--output"
            index < length(args) || error("--output requires a directory")
            output_path = abspath(args[index + 1])
            index += 2
        elseif startswith(argument, "--output=")
            output_path = abspath(split(argument, "="; limit=2)[2])
            index += 1
        elseif startswith(argument, "--")
            error("Unknown option: $argument")
        else
            data_path_was_set && error("Only one input data directory may be provided")
            data_path = abspath(argument)
            data_path_was_set = true
            index += 1
        end
    end

    return data_path, output_path
end

function aligned_grid_index(value, start, step, count, label, file_path)
    index = round(Int, (value - start) / step) + 1
    1 <= index <= count ||
        error("Unexpected $label=$value in $file_path")
    expected_value = start + (index - 1) * step
    isapprox(value, expected_value; atol=1e-10, rtol=0.0) ||
        error("Unexpected $label=$value in $file_path")
    return index
end

function validate_fixed_parameters(data, file_path, reference)
    all(==(reference.N), data.N) ||
        error("Input contains multiple N values in $file_path")
    all(value -> isapprox(value, reference.kappa; atol=1e-12, rtol=0.0), data.kappa) ||
        error("Input contains multiple kappa values in $file_path")
    all(value -> isapprox(value, reference.Delta; atol=1e-10, rtol=0.0), data.Delta) ||
        error("Input contains multiple Delta values in $file_path")
    all(value ->
        value isa AbstractVector &&
        length(value) == length(reference.t_n) &&
        all(isapprox(a, b; atol=1e-10, rtol=0.0) for (a, b) in zip(value, reference.t_n)),
        data.t_n
    ) || error("Input contains multiple hopping parameters in $file_path")
    all(==(reference.sequence_id), data.sequence_id) ||
        error("Input contains multiple sequence_id values in $file_path")
end

function main(args=ARGS)
    data_path, output_path = parse_arguments(args)
    isdir(data_path) || error("Data directory does not exist: $data_path")
    file_paths = sort(Glob.glob("*.jld2", data_path))
    isempty(file_paths) && error("No JLD2 files found in: $data_path")

    first_path = first(file_paths)
    first_data = load(first_path)
    haskey(first_data, "results_df") || error("Missing results_df in $first_path")
    first_chunk = DataFrame(first_data["results_df"])
    required_columns!(first_chunk, first_path, (:N, :t_n, :Delta, :sequence_id, :mu, :kappa, :x0, :specloc_gap))
    invariant_col = findfirst(column -> column in propertynames(first_chunk), invariant_candidates)
    invariant_col === nothing && error("No invariant column found; expected one of $invariant_candidates")
    invariant_col = invariant_candidates[invariant_col]
    required_columns!(first_chunk, first_path, (invariant_col,))

    reference = (
        N=first(first_chunk.N),
        t_n=copy(first(first_chunk.t_n)),
        Delta=first(first_chunk.Delta),
        sequence_id=first(first_chunk.sequence_id),
        kappa=fixed_kappa
    )
    reference.N == system_size ||
        error("Expected N=$system_size, found $(reference.N) in $first_path")
    invariant_grid = fill(NaN, length(x0_values), length(mu_values))
    gap_grid = fill(NaN, size(invariant_grid))
    cell_counts = zeros(UInt8, size(invariant_grid))
    source_row_count = 0

    println("Invariant column: $invariant_col")
    println("Loading $(length(file_paths)) chunks from: $data_path")
    for (file_index, file_path) in enumerate(file_paths)
        filesize(file_path) > 0 || error("Input data contains an empty JLD2 chunk: $file_path")
        chunk = if file_index == 1
            first_chunk
        else
            file_data = load(file_path)
            haskey(file_data, "results_df") || error("Missing results_df in $file_path")
            DataFrame(file_data["results_df"])
        end
        required_columns!(chunk, file_path, (:N, :t_n, :Delta, :sequence_id, :mu, :kappa, :x0, :specloc_gap, invariant_col))
        validate_fixed_parameters(chunk, file_path, reference)

        for row_index in 1:nrow(chunk)
            mu = Float64(chunk.mu[row_index])
            x0 = Float64(chunk.x0[row_index])
            mu_index = aligned_grid_index(mu, first(mu_values), 0.0025, length(mu_values), "mu", file_path)
            x0_index = aligned_grid_index(x0, first(x0_values), 0.5, length(x0_values), "x0", file_path)
            cell_counts[x0_index, mu_index] == 0 ||
                error("Duplicate observation for mu=$mu, x0=$x0 in $file_path")

            invariant = chunk[!, invariant_col][row_index]
            gap = chunk.specloc_gap[row_index]
            invariant isa Real && isfinite(invariant) ||
                error("Invalid invariant for mu=$mu, x0=$x0 in $file_path")
            gap isa Real && isfinite(gap) && gap >= 0 ||
                error("Invalid spectral-localiser gap for mu=$mu, x0=$x0 in $file_path")

            invariant_grid[x0_index, mu_index] = Float64(invariant)
            gap_grid[x0_index, mu_index] = Float64(gap)
            cell_counts[x0_index, mu_index] = 1
        end
        source_row_count += nrow(chunk)

        if file_index % 200 == 0 || file_index == length(file_paths)
            println("  Processed $file_index / $(length(file_paths)) chunks")
        end
    end

    missing_cells = count(==(0), cell_counts)
    missing_cells == 0 ||
        error("Dataset is missing $missing_cells of $(length(cell_counts)) expected (mu, x0) observations")

    gap_log_grid = fill(NaN, size(gap_grid))
    zero_gap_cells = 0
    for index in eachindex(gap_grid)
        gap = gap_grid[index]
        if gap == 0
            zero_gap_cells += 1
        else
            gap_log_grid[index] = log10(gap)
        end
    end
    zero_gap_cells > 0 &&
        @warn "$zero_gap_cells zero-gap cells are omitted because log10(0) is undefined"

    invariant_plot = heatmap(
        mu_values,
        x0_values,
        invariant_grid;
        xlabel="Chemical potential, mu",
        ylabel="Position, x0",
        title="Spectral-localiser invariant",
        colorbar_title="Invariant",
        color=cgrad([RGB(1.0, 1.0, 1.0), RGB(7 / 255, 47 / 255, 107 / 255)]),
        clims=(0.0, 1.0),
        framestyle=:box,
        grid=false
    )
    gap_plot = heatmap(
        mu_values,
        x0_values,
        gap_log_grid;
        xlabel="Chemical potential, mu",
        ylabel="Position, x0",
        title="log10(spectral-localiser gap)",
        colorbar_title="log10(gap)",
        color=:inferno,
        framestyle=:box,
        grid=false
    )
    figure = plot(
        invariant_plot,
        gap_plot;
        layout=(1, 2),
        size=(1800, 760),
        plot_title="N=$(reference.N), t_n=$(reference.t_n), Delta=$(reference.Delta), kappa=$fixed_kappa"
    )

    mkpath(output_path)
    output_file = joinpath(output_path, "specloc_invariant_gap_vs_mu_x0_kappa_1e-4.svg")
    savefig(figure, output_file)

    positive_gaps = filter(value -> isfinite(value) && value > 0, gap_grid)
    isempty(positive_gaps) && error("No positive spectral-localiser gaps available to plot")
    println("Rows processed: $source_row_count")
    println("Grid: $(length(mu_values)) mu values by $(length(x0_values)) x0 values")
    println("Invariant range: $(extrema(invariant_grid))")
    println("Gap range: $(extrema(positive_gaps)); log10 range: $(extrema(log10.(positive_gaps)))")
    println("Saved invariant and gap heatmaps to: $output_file")
end

main()
