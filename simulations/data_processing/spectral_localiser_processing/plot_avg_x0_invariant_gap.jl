using DataFrames
using Glob
using JLD2
using Plots
using Colors: RGB

const project_root = normpath(joinpath(@__DIR__, "../../.."))
const raw_data_path = joinpath(project_root, "simulations/raw_data/specloc_app_data")
const default_spectrum_data_path = joinpath(
    raw_data_path,
    "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1.0-1.0-1)_t2(1.5-1.5-1)_mu(0.0-3.0-1201)_Delta(0.05-0.05-1)_kappa(1.0e-7-1.0-101)_x0s(235.0-265.0-31)"
)
const spectrum_system_size = 500
const reference_kappa = 1e-4
const default_data_paths = [
    joinpath(raw_data_path, "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(235p0-265p0-31)_kappa(1p0e-9-1p0-151)"),
    joinpath(raw_data_path, "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(235p0-265p0-31)_kappa(1p0e-7-1p0-101)"),
    joinpath(raw_data_path, "specloc_app_data_wrong", "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(235p0-265p0-31)_kappa(0p0009118819655545162-1p0-101)"),
    joinpath(raw_data_path, "specloc_app_data_wrong", "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_N(500-500-1)_t1(1p0-1p0-1)_t2(1p5-1p5-1)_mu(0p0-3p0-1201)_Delta(0p05-0p05-1)_x0(235p0-265p0-31)_kappa(0p0009118819655545162-1p0-101)_threads_except_1")
]
const default_output_path = joinpath(
    project_root,
    "simulations/results/specloc_app_data",
    "MERGED_specloc_app_data_kappa_1e-9_to_1_nearest_neighbor"
)
const invariant_candidates = (:specloc_invariant, :specloc_winding)
const expected_mu_count = 1201

function required_columns!(data::DataFrame, file_path::String, columns)
    missing_columns = filter(column -> !(column in propertynames(data)), columns)
    isempty(missing_columns) ||
        error("Missing columns $missing_columns in $file_path")
end

function same_hoppings(values, target)
    return all(value ->
        value isa AbstractVector &&
        length(value) == length(target) &&
        all(isapprox(a, b; atol=1e-10, rtol=0.0) for (a, b) in zip(value, target)),
        values
    )
end

function validate_fixed_parameters(data, file_path, reference)
    all(==(reference.N), data.N) ||
        error("Input contains multiple N values; unexpected values in $file_path")
    same_hoppings(data.t_n, reference.t_n) ||
        error("Input contains multiple hopping parameters in $file_path")
    all(value -> isapprox(value, reference.Delta; atol=1e-10, rtol=0.0), data.Delta) ||
        error("Input contains multiple Delta values in $file_path")
    all(==(reference.sequence_id), data.sequence_id) ||
        error("Input contains multiple sequence_id values in $file_path")
end

function accumulate_metric!(accumulators, priorities, value, x0_index, sum_offset, count_offset, priority_offset, source_index)
    value isa Real && isfinite(value) || return
    slot = priority_offset + x0_index
    current_source = priorities[slot]
    if current_source == 0 || source_index < current_source
        priorities[slot] = source_index
        accumulators[sum_offset + x0_index] = Float64(value)
        accumulators[count_offset + x0_index] = 1
    elseif current_source == source_index
        accumulators[sum_offset + x0_index] += value
        accumulators[count_offset + x0_index] += 1
    end
end

function accumulate_chunk!(
    cell_accumulators,
    cell_priorities,
    source_masks,
    source_mu_values,
    source_kappa_values,
    data,
    file_path,
    x0_index,
    invariant_col,
    reference,
    source_index
)
    required_columns!(data, file_path, (:N, :t_n, :Delta, :sequence_id, :mu, :kappa, :x0, :specloc_gap, invariant_col))
    validate_fixed_parameters(data, file_path, reference)

    n_x0 = length(x0_index)

    for row_index in 1:nrow(data)
        mu = Float64(data.mu[row_index])
        kappa = Float64(data.kappa[row_index])
        kappa > 0 || error("Expected positive kappa, got $kappa in $file_path")
        x0 = Float64(data.x0[row_index])
        haskey(x0_index, x0) || error("Unexpected x0=$x0 in $file_path")
        x0_index_value = x0_index[x0]
        key = (mu, kappa)

        accumulators = get!(cell_accumulators, key) do
            zeros(4n_x0)
        end
        priorities = get!(cell_priorities, key) do
            zeros(UInt8, 2n_x0)
        end

        source_masks[source_index][key] =
            get(source_masks[source_index], key, UInt64(0)) | (UInt64(1) << (x0_index_value - 1))
        push!(source_mu_values[source_index], mu)
        push!(source_kappa_values[source_index], kappa)

        accumulate_metric!(accumulators, priorities, data.specloc_gap[row_index], x0_index_value, 0, n_x0, 0, UInt8(source_index))
        accumulate_metric!(accumulators, priorities, data[!, invariant_col][row_index], x0_index_value, 2n_x0, 3n_x0, n_x0, UInt8(source_index))
    end
end

function parse_arguments(args)
    data_paths = String[]
    output_path = nothing
    spectrum_data_path = default_spectrum_data_path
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
        elseif argument == "--spectrum-data"
            index < length(args) || error("--spectrum-data requires a directory")
            spectrum_data_path = abspath(args[index + 1])
            index += 2
        elseif startswith(argument, "--spectrum-data=")
            spectrum_data_path = abspath(split(argument, "="; limit=2)[2])
            index += 1
        elseif startswith(argument, "--")
            error("Unknown option: $argument")
        else
            push!(data_paths, abspath(argument))
            index += 1
        end
    end
    isempty(data_paths) && append!(data_paths, default_data_paths)
    return data_paths, output_path, spectrum_data_path
end

function critical_kappa_by_mu(data_path, expected_mu_values)
    isdir(data_path) || error("Spectrum data directory does not exist: $data_path")
    file_paths = sort(Glob.glob("*.jld2", data_path))
    isempty(file_paths) && error("No JLD2 spectrum files found in: $data_path")

    critical_kappa = Dict{Float64, Float64}()
    for file_path in file_paths
        filesize(file_path) > 0 || error("Spectrum data file is empty: $file_path")
        file_data = load(file_path)
        haskey(file_data, "results_df") || error("Missing results_df in $file_path")
        data = DataFrame(file_data["results_df"])
        required_columns!(data, file_path, (:N, :mu, :eigenvalues))
        all(==(spectrum_system_size), data.N) ||
            error("Expected N=$spectrum_system_size for spectrum data in $file_path")

        for row_index in 1:nrow(data)
            mu = Float64(data.mu[row_index])
            haskey(critical_kappa, mu) &&
                error("Multiple Hamiltonian spectra found for mu=$mu in $data_path")

            eigenvalues = data.eigenvalues[row_index]
            eigenvalues isa AbstractVector{<:Real} ||
                error("Expected a real eigenvalue vector for mu=$mu in $file_path")
            positive_eigenvalues = sort(filter(value -> isfinite(value) && value > 0, eigenvalues))
            length(positive_eigenvalues) >= 2 ||
                error("Fewer than two positive eigenvalues found for mu=$mu in $file_path")

            critical_kappa[mu] = 2 * positive_eigenvalues[2] / spectrum_system_size
        end
    end

    spectrum_mu_values = sort!(collect(keys(critical_kappa)))
    length(spectrum_mu_values) == length(expected_mu_values) ||
        error("Expected $(length(expected_mu_values)) Hamiltonian spectra, found $(length(spectrum_mu_values))")
    all(isapprox(spectrum_mu_values[index], expected_mu_values[index]; atol=1e-10, rtol=0.0) for index in eachindex(expected_mu_values)) ||
        error("Hamiltonian spectrum mu values do not match the plotted mu grid")

    return [critical_kappa[mu] for mu in spectrum_mu_values]
end

function mean_across_x0(accumulators, n_x0, sum_offset, count_offset)
    total = 0.0
    available_x0 = 0
    for x0_index in 1:n_x0
        count = accumulators[count_offset + x0_index]
        if count > 0
            total += accumulators[sum_offset + x0_index] / count
            available_x0 += 1
        end
    end
    return available_x0 == 0 ? NaN : total / available_x0, available_x0
end

function contiguous_ranges(indices)
    ranges = Tuple{Int, Int}[]
    for index in indices
        if isempty(ranges) || index > last(ranges)[2] + 1
            push!(ranges, (index, index))
        else
            first_index, _ = pop!(ranges)
            push!(ranges, (first_index, index))
        end
    end
    return ranges
end

function write_coverage_summary(io, label, masks, mu_values, kappa_values, n_x0)
    isempty(kappa_values) && return
    zero_cells = 0
    partial_cells = 0
    missing_x0 = 0
    missing_by_signature = Dict{String, Vector{Float64}}()

    for kappa in kappa_values
        missing_mu_indices = Int[]
        for (mu_index, mu) in enumerate(mu_values)
            count = count_ones(get(masks, (mu, kappa), UInt64(0)))
            missing_x0 += n_x0 - count
            if count == 0
                zero_cells += 1
                push!(missing_mu_indices, mu_index)
            elseif count < n_x0
                partial_cells += 1
            end
        end

        intervals = contiguous_ranges(missing_mu_indices)
        if !isempty(intervals)
            signature = join((
                "$(round(mu_values[first_index]; digits=4))-$(round(mu_values[last_index]; digits=4))"
                for (first_index, last_index) in intervals
            ), "; ")
            push!(get!(missing_by_signature, signature, Float64[]), kappa)
        end
    end

    expected_cells = length(mu_values) * length(kappa_values)
    println(io, "$label")
    println(io, "  kappa levels: $(length(kappa_values)); log10 range: $(log10(first(kappa_values))) to $(log10(last(kappa_values)))")
    println(io, "  cells with no x0 data: $zero_cells / $expected_cells; partially populated cells: $partial_cells; missing x0 observations: $missing_x0")
    for (signature, kappas) in sort!(collect(missing_by_signature); by=entry -> first(last(entry)))
        println(io, "  missing mu intervals $signature at log10(kappa) $(round(log10(first(kappas)); digits=5)) to $(round(log10(last(kappas)); digits=5)) ($(length(kappas)) levels)")
    end
    println(io)
end

function priority_source_mask(priorities, indices)
    mask = UInt64(0)
    for index in indices
        source = priorities[index]
        source > 0 && (mask |= UInt64(1) << (Int(source) - 1))
    end
    return mask
end

function build_donor_lookups(cell_accumulators, cell_priorities, n_x0)
    invariant_donors = Dict{Float64, Vector{Tuple{Float64, Float64, Int, UInt64}}}()
    gap_donors = Dict{Float64, Vector{Tuple{Float64, Float64, Int, UInt64}}}()

    for (key, accumulators) in cell_accumulators
        mu, kappa = key
        priorities = cell_priorities[key]
        invariant, invariant_count = mean_across_x0(accumulators, n_x0, 2n_x0, 3n_x0)
        gap, gap_count = mean_across_x0(accumulators, n_x0, 0, n_x0)

        if invariant_count > 0
            source_mask = priority_source_mask(priorities, (n_x0 + 1):(2n_x0))
            push!(get!(invariant_donors, mu, Tuple{Float64, Float64, Int, UInt64}[]), (kappa, invariant, invariant_count, source_mask))
        end
        if gap_count > 0
            source_mask = priority_source_mask(priorities, 1:n_x0)
            push!(get!(gap_donors, mu, Tuple{Float64, Float64, Int, UInt64}[]), (kappa, gap, gap_count, source_mask))
        end
    end

    for donors in values(invariant_donors)
        sort!(donors; by=first)
    end
    for donors in values(gap_donors)
        sort!(donors; by=first)
    end
    return invariant_donors, gap_donors
end

function nearest_donor(donors_by_mu, mu, target_kappa, max_logkappa_distance)
    candidates = get(donors_by_mu, mu, nothing)
    isnothing(candidates) && return nothing

    target_log_kappa = log10(target_kappa)
    nearest = nothing
    nearest_distance = Inf
    for candidate in candidates
        distance = abs(log10(candidate[1]) - target_log_kappa)
        if distance < nearest_distance
            nearest = candidate
            nearest_distance = distance
        end
    end
    return nearest_distance <= max_logkappa_distance ? (nearest, nearest_distance) : nothing
end

function main(args=ARGS)
    data_paths, requested_output_path, spectrum_data_path = parse_arguments(args)
    file_paths_by_source = Vector{Vector{String}}()
    for data_path in data_paths
        isdir(data_path) || error("Data directory does not exist: $data_path")
        file_paths = sort(Glob.glob("*.jld2", data_path))
        isempty(file_paths) && error("No JLD2 files found in: $data_path")
        push!(file_paths_by_source, file_paths)
    end

    first_path = first(first(file_paths_by_source))
    first_data = load(first_path)
    haskey(first_data, "results_df") || error("Missing results_df in $first_path")
    first_chunk = DataFrame(first_data["results_df"])
    required_columns!(first_chunk, first_path, (:N, :t_n, :Delta, :sequence_id, :mu, :kappa, :x0, :specloc_gap))
    invariant_col = findfirst(column -> column in propertynames(first_chunk), invariant_candidates)
    invariant_col === nothing && error("No invariant column found; expected one of $invariant_candidates")
    invariant_col = invariant_candidates[invariant_col]
    required_columns!(first_chunk, first_path, (invariant_col,))

    x0_values = sort!(unique(Float64.(first_chunk.x0)))
    length(x0_values) <= 63 || error("At most 63 x0 values are supported for coverage tracking")
    x0_index = Dict(value => index for (index, value) in enumerate(x0_values))
    reference = (
        N=first(first_chunk.N),
        t_n=copy(first(first_chunk.t_n)),
        Delta=first(first_chunk.Delta),
        sequence_id=first(first_chunk.sequence_id)
    )
    n_sources = length(data_paths)
    source_masks = [Dict{Tuple{Float64, Float64}, UInt64}() for _ in 1:n_sources]
    source_mu_values = [Set{Float64}() for _ in 1:n_sources]
    source_kappa_values = [Set{Float64}() for _ in 1:n_sources]
    source_row_counts = zeros(Int, n_sources)
    skipped_empty_files = String[]
    cell_accumulators = Dict{Tuple{Float64, Float64}, Vector{Float64}}()
    cell_priorities = Dict{Tuple{Float64, Float64}, Vector{UInt8}}()

    println("Invariant column: $invariant_col; x0 values: $(length(x0_values))")
    println("Data-source precedence: earlier directories win; later directories only fill absent x0 observations.")
    for (source_index, source_files) in enumerate(file_paths_by_source)
        println("Reading source $source_index / $n_sources ($(length(source_files)) chunks): $(data_paths[source_index])")
        for (file_index, file_path) in enumerate(source_files)
            if filesize(file_path) == 0
                source_index == 1 && error("Primary dataset contains an empty JLD2 chunk: $file_path")
                push!(skipped_empty_files, file_path)
                @warn "Skipping empty supplemental JLD2 chunk; it contains no recoverable rows" file=file_path source=data_paths[source_index]
                continue
            end

            chunk = if source_index == 1 && file_index == 1
                first_chunk
            else
                file_data = load(file_path)
                haskey(file_data, "results_df") || error("Missing results_df in $file_path")
                DataFrame(file_data["results_df"])
            end

            accumulate_chunk!(
                cell_accumulators,
                cell_priorities,
                source_masks,
                source_mu_values,
                source_kappa_values,
                chunk,
                file_path,
                x0_index,
                invariant_col,
                reference,
                source_index
            )
            source_row_counts[source_index] += nrow(chunk)

            if file_index % 1000 == 0 || file_index == length(source_files)
                println("  Processed $file_index / $(length(source_files)) chunks")
            end
        end
    end

    mu_values = sort!(collect(reduce(union, source_mu_values)))
    length(mu_values) == expected_mu_count ||
        error("Expected $expected_mu_count aligned mu values across sources, found $(length(mu_values))")
    expected_mu_values = range(first(mu_values), last(mu_values); length=expected_mu_count)
    all(isapprox(mu_values[index], expected_mu_values[index]; atol=1e-10, rtol=0.0) for index in eachindex(mu_values)) ||
        error("The merged mu axis is not a single aligned 1,201-point grid")

    critical_kappa_values = critical_kappa_by_mu(spectrum_data_path, mu_values)
    kappa_values = sort!(unique(key[2] for key in keys(cell_accumulators)))
    plot_kappa_values = sort!(collect(source_kappa_values[1]))
    isempty(plot_kappa_values) && error("Primary dataset contains no kappa values")
    max_logkappa_distance = length(plot_kappa_values) > 1 ?
        maximum(diff(log10.(plot_kappa_values))) :
        0.0
    invariant_grid = fill(NaN, length(plot_kappa_values), length(mu_values))
    gap_grid = fill(NaN, size(invariant_grid))
    invariant_x0_counts = zeros(Int, size(invariant_grid))
    gap_x0_counts = zeros(Int, size(gap_grid))
    merged_masks = Dict{Tuple{Float64, Float64}, UInt64}()

    observed_union_grid = DataFrame(
        mu=Float64[],
        kappa=Float64[],
        log10_kappa=Float64[],
        specloc_winding=Float64[],
        specloc_gap=Float64[],
        log10_specloc_gap=Float64[],
        n_x0_winding=Int[],
        n_x0_gap=Int[]
    )
    n_x0 = length(x0_values)
    sorted_keys = sort!(collect(keys(cell_accumulators)); by=key -> (key[2], key[1]))
    for key in sorted_keys
        mu, kappa = key
        accumulators = cell_accumulators[key]
        priorities = cell_priorities[key]
        invariant, invariant_count = mean_across_x0(accumulators, n_x0, 2n_x0, 3n_x0)
        gap, gap_count = mean_across_x0(accumulators, n_x0, 0, n_x0)

        mask = UInt64(0)
        for x0_value_index in 1:n_x0
            if priorities[x0_value_index] > 0 || priorities[n_x0 + x0_value_index] > 0
                mask |= UInt64(1) << (x0_value_index - 1)
            end
        end
        merged_masks[key] = mask

        log_gap = gap > 0 ? log10(gap) : NaN
        push!(observed_union_grid, (
            mu,
            kappa,
            log10(kappa),
            invariant,
            gap,
            log_gap,
            invariant_count,
            gap_count
        ))
    end

    invariant_donors, gap_donors = build_donor_lookups(cell_accumulators, cell_priorities, n_x0)
    patched_grid = DataFrame(
        mu=Float64[],
        kappa=Float64[],
        log10_kappa=Float64[],
        specloc_winding=Float64[],
        specloc_gap=Float64[],
        log10_specloc_gap=Float64[],
        n_x0_winding=Int[],
        n_x0_gap=Int[],
        winding_nearest_kappa=Float64[],
        gap_nearest_kappa=Float64[],
        winding_nearest_source_mask=Int[],
        gap_nearest_source_mask=Int[],
        winding_is_patched=Bool[],
        gap_is_patched=Bool[]
    )
    patched_winding_count = 0
    patched_gap_count = 0
    unresolved_winding_count = 0
    unresolved_gap_count = 0
    max_winding_logkappa_distance = 0.0
    max_gap_logkappa_distance = 0.0

    for (row, kappa) in enumerate(plot_kappa_values), (column, mu) in enumerate(mu_values)
        key = (mu, kappa)
        accumulators = get(cell_accumulators, key, nothing)
        if isnothing(accumulators)
            invariant, invariant_count = NaN, 0
            gap, gap_count = NaN, 0
        else
            invariant, invariant_count = mean_across_x0(accumulators, n_x0, 2n_x0, 3n_x0)
            gap, gap_count = mean_across_x0(accumulators, n_x0, 0, n_x0)
        end

        winding_nearest_kappa = NaN
        gap_nearest_kappa = NaN
        winding_nearest_source = 0
        gap_nearest_source = 0
        winding_is_patched = false
        gap_is_patched = false

        if invariant_count == 0
            donor_result = nearest_donor(invariant_donors, mu, kappa, max_logkappa_distance)
            if !isnothing(donor_result)
                donor, distance = donor_result
                invariant = donor[2]
                invariant_count = donor[3]
                winding_nearest_kappa = donor[1]
                winding_nearest_source = Int(donor[4])
                winding_is_patched = true
                patched_winding_count += 1
                max_winding_logkappa_distance = max(max_winding_logkappa_distance, distance)
            else
                unresolved_winding_count += 1
            end
        end
        if gap_count == 0
            donor_result = nearest_donor(gap_donors, mu, kappa, max_logkappa_distance)
            if !isnothing(donor_result)
                donor, distance = donor_result
                gap = donor[2]
                gap_count = donor[3]
                gap_nearest_kappa = donor[1]
                gap_nearest_source = Int(donor[4])
                gap_is_patched = true
                patched_gap_count += 1
                max_gap_logkappa_distance = max(max_gap_logkappa_distance, distance)
            else
                unresolved_gap_count += 1
            end
        end

        invariant_grid[row, column] = invariant
        gap_grid[row, column] = gap
        invariant_x0_counts[row, column] = invariant_count
        gap_x0_counts[row, column] = gap_count
        push!(patched_grid, (
            mu,
            kappa,
            log10(kappa),
            invariant,
            gap,
            gap > 0 ? log10(gap) : NaN,
            invariant_count,
            gap_count,
            winding_nearest_kappa,
            gap_nearest_kappa,
            winding_nearest_source,
            gap_nearest_source,
            winding_is_patched,
            gap_is_patched
        ))
    end

    gap_log_grid = fill(NaN, size(gap_grid))
    zero_gap_cells = 0
    for index in eachindex(gap_grid)
        gap = gap_grid[index]
        if isfinite(gap)
            gap < 0 && error("Found a negative mean spectral-localiser gap: $gap")
            if gap == 0
                zero_gap_cells += 1
            else
                gap_log_grid[index] = log10(gap)
            end
        end
    end
    zero_gap_cells > 0 &&
        @warn "$zero_gap_cells zero-gap cells are omitted because log10(0) is undefined"

    log10_kappa_min = log10(first(plot_kappa_values))
    log10_kappa_max = log10(last(plot_kappa_values))
    integer_log10_kappa_ticks = ceil(Int, log10_kappa_min):floor(Int, log10_kappa_max)

    invariant_plot = heatmap(
        mu_values,
        log10.(plot_kappa_values),
        invariant_grid;
        xlabel="Chemical potential, mu",
        ylabel="log10(kappa)",
        title="Mean spectral-localiser invariant",
        colorbar_title="Mean invariant",
        color=cgrad([RGB(1.0, 1.0, 1.0), RGB(7 / 255, 47 / 255, 107 / 255)]),
        clims=(0.0, 1.0),
        framestyle=:box,
        grid=false,
        xlims=(first(mu_values), last(mu_values)),
        ylims=(log10_kappa_min, log10_kappa_max),
        yticks=integer_log10_kappa_ticks
    )
    gap_plot = heatmap(
        mu_values,
        log10.(plot_kappa_values),
        gap_log_grid;
        xlabel="Chemical potential, mu",
        ylabel="",
        title="log10(mean spectral-localiser gap)",
        colorbar_title="log10(mean gap)",
        color=:inferno,
        framestyle=:box,
        grid=false,
        xlims=(first(mu_values), last(mu_values)),
        ylims=(log10_kappa_min, log10_kappa_max),
        yticks=integer_log10_kappa_ticks
    )
    critical_kappa_log_values = log10.(critical_kappa_values)
    plot!(
        invariant_plot,
        mu_values,
        critical_kappa_log_values;
        label="Critical kappa (E_gap/L)",
        color=:cyan,
        linewidth=2
    )
    plot!(
        gap_plot,
        mu_values,
        critical_kappa_log_values;
        label="Critical kappa (E_gap/L)",
        color=:cyan,
        linewidth=2
    )
    hline!(
        invariant_plot,
        [log10(reference_kappa)];
        label="kappa = 1e-4",
        color=:red,
        linestyle=:dash,
        linewidth=2
    )
    hline!(
        gap_plot,
        [log10(reference_kappa)];
        label="kappa = 1e-4",
        color=:red,
        linestyle=:dash,
        linewidth=2
    )
    figure = plot(
        invariant_plot,
        gap_plot;
        layout=(1, 2),
        size=(1800, 760),
        plot_title="N=$(reference.N), t_n=$(reference.t_n), Delta=$(reference.Delta); nearest-kappa patches for missing cells"
    )

    output_path = isnothing(requested_output_path) ? default_output_path : requested_output_path
    mkpath(output_path)
    output_file = joinpath(output_path, "specloc_invariant_gap_avg_over_x0s_mu_vs_log10_kappa.svg")
    savefig(figure, output_file)
    merged_data_file = joinpath(output_path, "merged_specloc_mean_grid.jld2")
    JLD2.save(merged_data_file, "results_df", patched_grid)
    observed_union_file = joinpath(output_path, "observed_specloc_union_grid.jld2")
    JLD2.save(observed_union_file, "results_df", observed_union_grid)

    coverage_report = joinpath(output_path, "coverage_report.txt")
    open(coverage_report, "w") do io
        println(io, "Aligned mu grid: $(length(mu_values)) points from $(first(mu_values)) to $(last(mu_values))")
        println(io, "x0 grid: $(length(x0_values)) points from $(first(x0_values)) to $(last(x0_values))")
        println(io, "Source precedence: earlier input directories take precedence at matching (mu, kappa, x0).")
        for source_index in 1:n_sources
            println(io, "  donor source bit $(source_index - 1): $(basename(data_paths[source_index]))")
        end
        println(io, "Plot grid: primary sweep's $(length(plot_kappa_values)) kappa levels.")
        println(io, "Critical-kappa line: E_gap/L from $spectrum_data_path, with E_gap=2*E_2 and L=$spectrum_system_size.")
        println(io, "Missing primary-grid cells are filled from the nearest observed kappa in log10 space, at the same mu, only when within one primary-grid step; donor kappa and source bitmask are recorded in merged_specloc_mean_grid.jld2.")
        println(io, "Empty supplemental chunks skipped: $(length(skipped_empty_files))")
        foreach(file_path -> println(io, "  $file_path"), skipped_empty_files)
        println(io)
        for source_index in 1:n_sources
            source_kappas = sort!(collect(source_kappa_values[source_index]))
            println(io, "Source $source_index: $(basename(data_paths[source_index])); rows=$(source_row_counts[source_index]), chunks=$(length(file_paths_by_source[source_index]))")
            write_coverage_summary(io, "  Source-grid coverage:", source_masks[source_index], mu_values, source_kappas, n_x0)
        end
        write_coverage_summary(io, "Merged-grid coverage:", merged_masks, mu_values, kappa_values, n_x0)
        println(io, "Merged kappa levels: $(length(kappa_values)); log10 range: $(log10(first(kappa_values))) to $(log10(last(kappa_values)))")
        println(io, "Nearest-kappa patched primary grid:")
        println(io, "  winding cells patched=$patched_winding_count; unresolved=$unresolved_winding_count; max log10(kappa) donor distance=$max_winding_logkappa_distance")
        println(io, "  gap cells patched=$patched_gap_count; unresolved=$unresolved_gap_count; max log10(kappa) donor distance=$max_gap_logkappa_distance")
        println(io, "  remaining cells with no winding data=$(count(==(0), invariant_x0_counts)); no gap data=$(count(==(0), gap_x0_counts))")
    end

    println(read(coverage_report, String))
    println("Rows processed by source: $source_row_counts")
    println("Invariant x0 coverage per plotted cell: $(extrema(invariant_x0_counts))")
    println("Gap x0 coverage per plotted cell: $(extrema(gap_x0_counts))")
    println("Critical kappa range: $(extrema(critical_kappa_values))")
    positive_gaps = filter(value -> isfinite(value) && value > 0, gap_grid)
    isempty(positive_gaps) && error("No positive mean spectral-localiser gaps available to plot")
    println("Mean gap range: $(extrema(positive_gaps)); log10 color range: $(extrema(log10.(positive_gaps)))")
    println("Nearest-kappa patched cells: winding=$patched_winding_count, gap=$patched_gap_count")
    println("Saved nearest-kappa patched side-by-side heatmaps to: $output_file")
    println("Saved patched x0-averaged grid to: $merged_data_file")
    println("Saved exact-coordinate union grid to: $observed_union_file")
    println("Saved missing-region report to: $coverage_report")
end

main()
