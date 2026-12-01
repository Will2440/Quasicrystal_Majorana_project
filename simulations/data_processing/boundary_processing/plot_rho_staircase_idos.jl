#!/usr/bin/env julia

using BSON
using CSV
using DataFrames
using LinearAlgebra
using Plots

const BOUNDARY_SEARCH_DIR = normpath(joinpath(
    @__DIR__, "..", "..", "data_collection", "hpc_compatible", "boundary_search"))
include(joinpath(BOUNDARY_SEARCH_DIR, "core", "physics.jl"))
include(joinpath(BOUNDARY_SEARCH_DIR, "core", "sequences.jl"))
using .DynamicPhysics
using .DynamicSequences

const DEFAULT_DATASET_DIR = "/Volumes/External Drive/Quasicrystal_Majorana_Project/old/INCOMPLETE_boundary_search_array_26-11-29-18-40-32_20504685"
const DEFAULT_SEQUENCE_FILE = normpath(joinpath(
    @__DIR__, "..", "..", "data_collection", "auxilliary", "local_mp_seq_sets",
    "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1).bson"))
const GOLDEN_RATIO_CONJUGATE = 2 / (1 + sqrt(5))
const MAX_WORKERS = 10

function usage()
    println("Usage: julia --threads 10 --project=<boundary_search_dir> plot_rho_staircase_idos.jl [dataset_directory] [options]")
    println("Options: --output-dir PATH --sequence-file PATH --rho all|VALUE --eta VALUE --plot-only")
    println("         --n-energy N --workers N --dos-threshold VALUE --min-gap-width ENERGY")
    println("         --p-max N --q-max N --tie-tolerance VALUE")
    println("Defaults: rho=all available staircase files, N=1000, t1=1, Delta=0, mu=0, eta=0.001, DOS threshold=0.02")
end

function parse_finite_float(value::AbstractString, option::AbstractString)
    parsed = tryparse(Float64, value)
    parsed !== nothing && isfinite(parsed) || error("$option requires a finite number")
    return parsed
end

function parse_args(args)
    dataset_dir = DEFAULT_DATASET_DIR
    output_dir = nothing
    sequence_file = DEFAULT_SEQUENCE_FILE
    rho_selection = "all"
    eta = 0.001
    n_energy = 4001
    workers = MAX_WORKERS
    dos_threshold = 0.02
    min_gap_width = 0.02
    p_max = 20
    q_max = 20
    tie_tolerance = nothing
    plot_only = false
    positional = String[]
    index = 1
    while index <= length(args)
        arg = args[index]
        if arg in ("--help", "-h")
            usage()
            exit(0)
        elseif arg == "--plot-only"
            plot_only = true
        elseif startswith(arg, "--")
            option, inline_value = if occursin("=", arg)
                parts = split(arg, "="; limit=2)
                parts[1], parts[2]
            else
                index += 1
                index <= length(args) || error("$arg requires a value")
                arg, args[index]
            end
            if option == "--output-dir"
                output_dir = abspath(inline_value)
            elseif option == "--sequence-file"
                sequence_file = abspath(inline_value)
            elseif option == "--rho"
                rho_selection = lowercase(inline_value) == "all" ? "all" : inline_value
                rho_selection == "all" || (parse_finite_float(rho_selection, option) > 0) ||
                    error("--rho must be 'all' or a positive number")
            elseif option == "--eta"
                eta = parse_finite_float(inline_value, option)
            elseif option == "--n-energy"
                n_energy = something(tryparse(Int, inline_value), 0)
            elseif option == "--workers"
                workers = something(tryparse(Int, inline_value), 0)
            elseif option == "--dos-threshold"
                dos_threshold = parse_finite_float(inline_value, option)
            elseif option == "--min-gap-width"
                min_gap_width = parse_finite_float(inline_value, option)
            elseif option == "--p-max"
                p_max = something(tryparse(Int, inline_value), 0)
            elseif option == "--q-max"
                q_max = something(tryparse(Int, inline_value), 0)
            elseif option == "--tie-tolerance"
                tie_tolerance = parse_finite_float(inline_value, option)
            else
                error("Unknown option: $option")
            end
        else
            push!(positional, arg)
        end
        index += 1
    end
    length(positional) <= 1 || error("Provide at most one dataset directory")
    isempty(positional) || (dataset_dir = abspath(first(positional)))
    output_dir === nothing && (output_dir = joinpath(dataset_dir, "staircase", "idos_comparison"))
    eta > 0 || error("--eta must be positive")
    n_energy >= 2 || error("--n-energy must be at least 2")
    1 <= workers <= MAX_WORKERS || error("--workers must be between 1 and $MAX_WORKERS")
    dos_threshold > 0 || error("--dos-threshold must be positive")
    min_gap_width > 0 || error("--min-gap-width must be positive")
    p_max > 0 && q_max > 0 || error("--p-max and --q-max must be positive")
    tie_tolerance === nothing || tie_tolerance >= 0 || error("--tie-tolerance must be nonnegative")
    return (; dataset_dir, output_dir, sequence_file, rho_selection, eta, n_energy,
        workers, dos_threshold, min_gap_width, p_max, q_max, tie_tolerance, plot_only)
end

function rho_from_staircase_filename(path::AbstractString)
    match_result = match(r"^rho_\d+_([^_]+)_gap_centres\.csv$", basename(path))
    match_result === nothing && error("Unexpected staircase filename: $path")
    rho_text = replace(match_result.captures[1], "p" => ".", "m" => "-")
    rho = something(tryparse(Float64, rho_text), NaN)
    isfinite(rho) && rho > 0 || error("Could not parse positive rho from $path")
    return rho
end

function load_staircases(settings)
    staircase_root = joinpath(settings.dataset_dir, "staircase")
    isdir(staircase_root) || error("Staircase directory not found: $staircase_root")
    staircase_dir = joinpath(staircase_root, "gap_centres")
    isdir(staircase_dir) || (staircase_dir = staircase_root)
    paths = sort(filter(path -> endswith(path, "_gap_centres.csv"), readdir(staircase_dir; join=true)))
    isempty(paths) && error("No *_gap_centres.csv files found in $staircase_dir")
    data = NamedTuple[]
    for path in paths
        rho = rho_from_staircase_filename(path)
        settings.rho_selection == "all" ||
            isapprox(rho, parse_finite_float(settings.rho_selection, "--rho"); atol=1e-10, rtol=1e-8) || continue
        table = CSV.read(path, DataFrame)
        required = (:mu_center_normalised, :normalised_gap_rank)
        all(name -> name in propertynames(table), required) ||
            error("Missing staircase columns $(collect(required)) in $path")
        all(isfinite, Float64.(table.mu_center_normalised)) || error("Non-finite normalized centers in $path")
        all(isfinite, Float64.(table.normalised_gap_rank)) || error("Non-finite normalized ranks in $path")
        push!(data, (rho=rho, table=table, path=path, stem=splitext(basename(path))[1]))
    end
    isempty(data) && error("No staircase file matched rho=$(settings.rho_selection)")
    sort!(data; by=row -> row.rho)
    return data
end

function intervals_from_transitions(transitions::AbstractDataFrame, slice_index::Integer)
    index_column = :slice_index in propertynames(transitions) ? :slice_index : :sequence_index
    rows = sort(filter(row -> Int(row[index_column]) == slice_index, transitions), :mu)
    intervals = NamedTuple[]
    for index in 1:(nrow(rows) - 1)
        if !ismissing(rows.phase_hi[index]) && !ismissing(rows.phase_lo[index + 1]) &&
                Int(rows.phase_hi[index]) == 0 && Int(rows.phase_lo[index + 1]) == 0
            mu_low = Float64(rows.mu[index])
            mu_high = Float64(rows.mu[index + 1])
            mu_high > mu_low || continue
            push!(intervals, (mu_low=mu_low, mu_high=mu_high,
                mu_center=(mu_low + mu_high) / 2, mu_width=mu_high - mu_low))
        end
    end
    return intervals
end

function match_interval_indices(previous, current)
    old_count, current_count = length(previous), length(current)
    current_count >= old_count || error("Bounded trivial interval count decreased unexpectedly")
    old_count == 0 && return Tuple{Int,Int}[], collect(1:current_count)

    costs = fill(Inf, old_count + 1, current_count + 1)
    matched = falses(old_count + 1, current_count + 1)
    costs[1, :] .= 0.0
    for old_index in 1:old_count, current_index in 1:current_count
        skip_cost = costs[old_index + 1, current_index]
        match_cost = costs[old_index, current_index] +
            abs(previous[old_index].mu_center - current[current_index].mu_center)
        if match_cost <= skip_cost
            costs[old_index + 1, current_index + 1] = match_cost
            matched[old_index + 1, current_index + 1] = true
        else
            costs[old_index + 1, current_index + 1] = skip_cost
        end
    end

    pairs = Tuple{Int,Int}[]
    old_index, current_index = old_count, current_count
    while old_index > 0
        if matched[old_index + 1, current_index + 1]
            push!(pairs, (old_index, current_index))
            old_index -= 1
            current_index -= 1
        else
            current_index -= 1
        end
        current_index >= 0 || error("Could not match trivial intervals across Delta slices")
    end
    reverse!(pairs)
    new_indices = setdiff(1:current_count, last.(pairs))
    return pairs, new_indices
end

function load_gap_width_history(dataset_dir::AbstractString, staircase_info)
    task_dirs = filter(isdir, readdir(dataset_dir; join=true))
    matching_tasks = String[]
    for task_dir in task_dirs
        summary_path = joinpath(task_dir, "slice_summary.csv")
        isfile(summary_path) || continue
        summary = CSV.read(summary_path, DataFrame)
        :rho in propertynames(summary) || continue
        isempty(summary) && continue
        rho_values = Float64.(summary.rho)
        all(value -> isapprox(value, staircase_info.rho; atol=1e-10, rtol=1e-9), rho_values) &&
            push!(matching_tasks, task_dir)
    end
    length(matching_tasks) == 1 || error(
        "Expected one boundary task for rho=$(staircase_info.rho), found $(length(matching_tasks))")
    task_dir = only(matching_tasks)
    summary = CSV.read(joinpath(task_dir, "slice_summary.csv"), DataFrame)
    index_column = :slice_index in propertynames(summary) ? :slice_index : :sequence_index
    sort!(summary, index_column)
    transitions_path = joinpath(task_dir, "transition_boundaries.csv")
    isfile(transitions_path) || error("Transition boundaries not found: $transitions_path")
    transitions = CSV.read(transitions_path, DataFrame)

    history = NamedTuple[]
    previous_intervals = NamedTuple[]
    previous_gap_ids = Int[]
    next_gap_id = 1
    previous_count = 0
    for row in eachrow(summary)
        slice_index = Int(row[index_column])
        current_intervals = intervals_from_transitions(transitions, slice_index)
        current_count = length(current_intervals)
        current_count < previous_count && break
        if isempty(previous_intervals)
            current_gap_ids = collect(next_gap_id:(next_gap_id + current_count - 1))
            next_gap_id += current_count
        else
            pairs, new_indices = match_interval_indices(previous_intervals, current_intervals)
            current_gap_ids = zeros(Int, current_count)
            for (old_index, current_index) in pairs
                current_gap_ids[current_index] = previous_gap_ids[old_index]
            end
            for current_index in new_indices
                current_gap_ids[current_index] = next_gap_id
                next_gap_id += 1
            end
        end
        for interval_index in eachindex(current_intervals)
            interval = current_intervals[interval_index]
            push!(history, (rho=staircase_info.rho,
                gap_index=current_gap_ids[interval_index], slice_index=slice_index,
                Delta=Float64(row.Delta), mu_low=interval.mu_low,
                mu_high=interval.mu_high, mu_center=interval.mu_center,
                mu_width=interval.mu_width))
        end
        previous_intervals = current_intervals
        previous_gap_ids = current_gap_ids
        previous_count = current_count
    end

    history_table = isempty(history) ? DataFrame(
        rho=Float64[], gap_index=Int[], slice_index=Int[], Delta=Float64[],
        mu_low=Float64[], mu_high=Float64[], mu_center=Float64[], mu_width=Float64[]) : DataFrame(history)
    final_widths = Dict{Int,NamedTuple}()
    for group in groupby(history_table, :gap_index)
        ordered = sort(group, :slice_index)
        final_widths[Int(ordered.gap_index[1])] = (
            Delta=Float64(ordered.Delta[end]), mu_width=Float64(ordered.mu_width[end]),
            mu_center=Float64(ordered.mu_center[end]))
    end
    return history_table, final_widths
end

function load_sequence(sequence_file::AbstractString)
    isfile(sequence_file) || error("Sequence BSON not found: $sequence_file")
    sequences, slopes, phasons = load_sequences_from_bson(sequence_file)
    index, sequence, slope, phason = select_sequence(sequences, slopes, phasons;
        target_slope=GOLDEN_RATIO_CONJUGATE, slope_tolerance=0.001,
        target_phason=GOLDEN_RATIO_CONJUGATE, phason_tolerance=1e-4,
        selection_mode=:closest)
    length(sequence) >= 1000 || error("Selected sequence length $(length(sequence)) is shorter than N=1000")
    all(value -> value in (1, 2), sequence) || error("Sequence symbols must be 1 or 2")
    return index, Vector{Int}(sequence[1:1000]), slope, phason
end

function calculate_dos_idos(eigenvalues::Vector{Float64}, energies::Vector{Float64}, eta::Float64, N::Int)
    dos = Vector{Float64}(undef, length(energies))
    idos = similar(dos)
    lorentzian_scale = eta / pi
    for (index, energy) in enumerate(energies)
        offsets = energy .- eigenvalues
        dos[index] = sum(lorentzian_scale ./ (offsets .^ 2 .+ eta^2)) / N
        idos[index] = sum(0.5 .+ atan.(offsets ./ eta) ./ pi) / N
    end
    return dos, idos
end

function best_gap_label(position::Float64, phi::Float64, p_max::Int, q_max::Int)
    best = (p=0, q=0, position=0.0, residual=Inf)
    for p in -p_max:p_max, q in -q_max:q_max
        candidate = p + q * phi
        residual = abs(position - candidate)
        if residual < best.residual - 1e-12 ||
                (abs(residual - best.residual) <= 1e-12 && (abs(q), abs(p)) < (abs(best.q), abs(best.p)))
            best = (p=p, q=q, position=candidate, residual=residual)
        end
    end
    return best
end

function interpolate_value(x::Float64, xs::Vector{Float64}, ys::Vector{Float64})
    index = searchsortedfirst(xs, x)
    index <= 1 && return ys[1]
    index > length(xs) && return ys[end]
    left = index - 1
    fraction = (x - xs[left]) / (xs[index] - xs[left])
    return muladd(fraction, ys[index] - ys[left], ys[left])
end

function analyze_idos(rho::Float64, sequence::Vector{Int}, sequence_index::Int,
                      slope::Float64, phason::Float64, settings)
    N = 1000
    hoppings = [1.0, rho]
    hamiltonian = DynamicPhysics.np_create_bdg_hamiltonian(N, hoppings, 0.0, 0.0, sequence)
    ishermitian(hamiltonian) || error("BdG Hamiltonian is not Hermitian at rho=$rho")
    eigenvalues = Float64.(eigvals(Hermitian(hamiltonian)))
    all(isfinite, eigenvalues) || error("Non-finite eigenvalues at rho=$rho")
    emax = maximum(abs, eigenvalues)
    emax > 0 || error("Maximum absolute eigenvalue is zero at rho=$rho")
    energy_normalized = collect(range(-1.0, 1.0; length=settings.n_energy))
    energies = emax .* energy_normalized
    dos, idos_per_site = calculate_dos_idos(eigenvalues, energies, settings.eta, N)
    idos_normalized = idos_per_site ./ 2
    tie_tolerance = settings.tie_tolerance === nothing ? 1.5 / N : settings.tie_tolerance

    low_dos = dos .<= settings.dos_threshold
    starts = findall(low_dos .& .!vcat(false, low_dos[1:end-1]))
    ends = findall(low_dos .& .!vcat(low_dos[2:end], false))
    labels = NamedTuple[]
    for (start, stop) in zip(starts, ends)
        (start == 1 || stop == length(energies)) && continue
        gap_width = energies[stop] - energies[start]
        gap_width >= settings.min_gap_width || continue
        energy_center = (energies[start] + energies[stop]) / 2
        normalized_idos = interpolate_value(energy_center, energies, idos_normalized)
        label = best_gap_label(normalized_idos, slope, settings.p_max, settings.q_max)
        push!(labels, (
            rho=rho, gap_index=length(labels) + 1,
            E_low=energies[start], E_high=energies[stop], energy_center=energy_center,
            Emax=emax, gap_width=gap_width, normalized_energy=energy_center / emax,
            idos_normalized=normalized_idos, p=label.p, q=label.q,
            label_idos_normalized=label.position, label_residual=label.residual,
            within_tie_tolerance=label.residual <= tie_tolerance,
            dos_threshold=settings.dos_threshold, min_gap_width=settings.min_gap_width,
            label_tie_tolerance=tie_tolerance,
        ))
    end
    idos_table = DataFrame(
        N=fill(N, length(energies)), t1=fill(1.0, length(energies)),
        t2=fill(rho, length(energies)), rho=fill(rho, length(energies)),
        Delta=fill(0.0, length(energies)), mu=fill(0.0, length(energies)),
        eta=fill(settings.eta, length(energies)), Emax=fill(emax, length(energies)),
        energy=energies, normalized_energy=energy_normalized,
        DOS=dos, IDOS_per_site=idos_per_site, IDOS_normalized=idos_normalized,
        sequence_index=fill(sequence_index, length(energies)),
        sequence_slope=fill(slope, length(energies)),
        sequence_phason=fill(phason, length(energies)),
    )
    return (rho=rho, slope=slope, emax=emax, energy_normalized=energy_normalized,
        idos_normalized=idos_normalized, dos=dos, labels=labels, idos_table=idos_table)
end

function label_pairs(labels, slope::Float64, tie_tolerance::Float64)
    pairs = unique((row.p, row.q) for row in labels if row.within_tie_tolerance)
    return sort(collect(pairs); by=pair -> (pair[2], pair[1]))
end

function draw_gap_label_lines!(plot_handle, energy_min::Float64, energy_max::Float64,
                               labels, slope::Float64, tie_tolerance::Float64)
    pairs = label_pairs(labels, slope, tie_tolerance)
    colors = palette(:tab10, max(length(pairs), 1))
    for (index, (p_value, q_value)) in enumerate(pairs)
        y = p_value + q_value * slope
        0.0 <= y <= 1.0 || continue
        color = colors[mod1(index, length(colors))]
        plot!(plot_handle, [energy_min, energy_max], [y, y];
            color, linestyle=:dash, linewidth=1.0, label="")
        annotate!(plot_handle, energy_max - 0.02, y,
            text("($p_value,$q_value)", 7, color, :right))
    end
    return plot_handle
end

function make_comparison_plots(staircase, idos_result, slope::Float64, settings, final_widths)
    rank_x = Float64.(staircase.mu_center_normalised)
    rank_y = Float64.(staircase.normalised_gap_rank)
    energy_x = idos_result.energy_normalized
    idos_y = idos_result.idos_normalized
    tie_tolerance = settings.tie_tolerance === nothing ? 1.5 / 1000 : settings.tie_tolerance
    common = (; xlims=(-1.0, 1.0), ylims=(0.0, 1.0),
        size=(760, 650), dpi=160, legend=:topleft)
    staircase_plot = plot(; 
        xlabel="Normalized gap centre, μ′", ylabel="Normalized gap rank",
        title="Staircase, ρ=$(round(idos_result.rho; sigdigits=6))",
        xlims=(-1.0, 1.0), ylims=(0.0, 1.0),
        size=(760, 650), dpi=160, legend=false)
    gap_colors = palette(:default, max(1, maximum(Int.(staircase.gap_index))))
    for row in eachrow(staircase)
        gap_index = Int(row.gap_index)
        color = gap_colors[gap_index]
        if haskey(final_widths, gap_index)
            scale = Float64(row.mu_normalisation_scale)
            normalized_width = final_widths[gap_index].mu_width / scale
            center = Float64(row.mu_center_normalised)
            plot!(staircase_plot,
                [center - normalized_width / 2, center + normalized_width / 2],
                [Float64(row.normalised_gap_rank), Float64(row.normalised_gap_rank)];
                color, linewidth=2.2, alpha=0.8, label="")
        end
        scatter!(staircase_plot, [row.mu_center_normalised], [row.normalised_gap_rank];
            color, markersize=4, markerstrokewidth=0, label="")
        annotate!(staircase_plot, row.mu_center_normalised,
            row.normalised_gap_rank + 0.018,
            text("$(gap_index)$(row.symmetry)", 7, color, :center))
    end
    idos_plot = plot(energy_x, idos_y; xlabel="Normalized energy, E/Emax",
        ylabel="Normalized IDOS, IDOS/2",
        title="Gap-labelled IDOS, ρ=$(round(idos_result.rho; sigdigits=6))",
        color=:steelblue, linewidth=1.5, label="IDOS", common...)
    draw_gap_label_lines!(idos_plot, -1.0, 1.0, idos_result.labels, slope, tie_tolerance)
    side_by_side = plot(staircase_plot, idos_plot; layout=(1, 2),
        size=(1500, 680), dpi=160, plot_title="Staircase and normalized IDOS at ρ=$(round(idos_result.rho; sigdigits=6))")

    overlay = plot(energy_x, idos_y; xlabel="Normalized energy / gap centre",
        ylabel="Normalized IDOS / gap rank",
        title="IDOS and staircase overlay, ρ=$(round(idos_result.rho; sigdigits=6))",
        color=:steelblue, linewidth=1.6, label="Normalized IDOS",
        xlims=(-1.0, 1.0), ylims=(0.0, 1.0), size=(1000, 750), dpi=170,
        legend=:topleft)
    draw_gap_label_lines!(overlay, -1.0, 1.0, idos_result.labels, slope, tie_tolerance)
    gap_colors = palette(:default, max(1, maximum(Int.(staircase.gap_index))))
    for row in eachrow(staircase)
        gap_index = Int(row.gap_index)
        color = gap_colors[gap_index]
        if haskey(final_widths, gap_index)
            normalized_width = final_widths[gap_index].mu_width / Float64(row.mu_normalisation_scale)
            center = Float64(row.mu_center_normalised)
            plot!(overlay, [center - normalized_width / 2, center + normalized_width / 2],
                [Float64(row.normalised_gap_rank), Float64(row.normalised_gap_rank)];
                color, linewidth=2.2, alpha=0.8, label="")
        end
        scatter!(overlay, [row.mu_center_normalised], [row.normalised_gap_rank];
            color, marker=:diamond, markersize=4, markerstrokewidth=0, label="")
        annotate!(overlay, row.mu_center_normalised,
            row.normalised_gap_rank + 0.018,
            text("$(gap_index)$(row.symmetry)", 7, color, :center))
    end
    return side_by_side, overlay
end

function make_gap_width_plot(history::AbstractDataFrame, rho::Float64)
    p = plot(; xlabel="Delta", ylabel="Gap width in μ-space",
        title="Boundary gap-width evolution, ρ=$(round(rho; sigdigits=6))",
        xscale=:log10, yscale=:log10, legend=:outerright,
        size=(1100, 750), dpi=160)
    for group in groupby(history, :gap_index)
        ordered = sort(group, :slice_index)
        plot!(p, ordered.Delta, ordered.mu_width; marker=:circle, markersize=2.5,
            linewidth=1.2, label="Gap $(ordered.gap_index[1])")
    end
    return p
end

function build_gap_idos_discrepancies(staircases, results)
    discrepancies = NamedTuple[]
    for (staircase_info, result) in zip(staircases, results)
        staircase = staircase_info.table
        for gap_index in sort(unique(Int.(staircase.gap_index)))
            staircase_rows = sort(filter(row -> Int(row.gap_index) == gap_index &&
                Float64(row.normalised_gap_rank) > 0.5, staircase),
                :normalised_gap_rank)
            idos_rows = filter(label -> label.within_tie_tolerance &&
                abs(Int(label.q)) == gap_index && Float64(label.idos_normalized) > 0.5,
                result.labels)
            sort!(idos_rows; by=label -> Float64(label.idos_normalized))
            for (staircase_row, idos_row) in zip(eachrow(staircase_rows), idos_rows)
                staircase_y = Float64(staircase_row.normalised_gap_rank)
                idos_y = Float64(idos_row.idos_normalized)
                discrepancy = abs(staircase_y - idos_y)
                push!(discrepancies, (
                    rho=result.rho,
                    gap_index=gap_index,
                    symmetry=ismissing(staircase_row.symmetry) ? "" : string(staircase_row.symmetry),
                    p=Int(idos_row.p),
                    q=Int(idos_row.q),
                    staircase_y=staircase_y,
                    idos_y=idos_y,
                    label_y=Float64(idos_row.p) + Float64(idos_row.q) * result.slope,
                    discrepancy=discrepancy,
                    log10_discrepancy=log10(max(discrepancy, eps(Float64))),
                ))
            end
        end
    end
    return isempty(discrepancies) ? DataFrame(
        rho=Float64[], gap_index=Int[], symmetry=String[], p=Int[], q=Int[],
        staircase_y=Float64[], idos_y=Float64[], label_y=Float64[],
        discrepancy=Float64[], log10_discrepancy=Float64[]) : DataFrame(discrepancies)
end

function make_gap_idos_discrepancy_plot(discrepancies::AbstractDataFrame)
    isempty(discrepancies) && error("No staircase/IDOS gaps matched by gap index and q label")
    gap_indices = sort(unique(Int.(discrepancies.gap_index)))
    p = plot(; xlabel="ρ", ylabel="log10(vertical y discrepancy)",
        title="Positive-half staircase–IDOS discrepancy across ρ",
        size=(1100, 750), dpi=160, legend=:outerright)
    for gap_index in gap_indices
        rows = sort(filter(row -> Int(row.gap_index) == gap_index, discrepancies), :rho)
        isempty(rows) && continue
        plot!(p, Float64.(rows.rho), Float64.(rows.log10_discrepancy);
            marker=:circle, markersize=3, linewidth=1.5,
            label="|q| = |rank| = $gap_index")
    end
    return p
end

function load_saved_idos_result(output_dir::AbstractString, staircase_info)
    stem = staircase_info.stem
    idos_path = joinpath(output_dir, stem * "_normalized_idos.csv")
    labels_path = joinpath(output_dir, stem * "_gap_labels.csv")
    isfile(idos_path) || error("Cached normalized IDOS not found: $idos_path; omit --plot-only to compute it")
    isfile(labels_path) || error("Cached gap labels not found: $labels_path; omit --plot-only to compute them")
    idos = CSV.read(idos_path, DataFrame)
    labels = CSV.read(labels_path, DataFrame)
    required_idos = (:rho, :Emax, :normalized_energy, :IDOS_normalized, :sequence_slope)
    all(name -> name in propertynames(idos), required_idos) ||
        error("Cached IDOS file has missing columns: $(collect(setdiff(required_idos, propertynames(idos))))")
    length(unique(idos.rho)) == 1 && isapprox(only(unique(idos.rho)), staircase_info.rho; atol=1e-10, rtol=1e-9) ||
        error("Cached IDOS rho does not match $(staircase_info.rho)")
    return (
        rho=staircase_info.rho,
        emax=only(unique(Float64.(idos.Emax))),
        energy_normalized=Float64.(idos.normalized_energy),
        idos_normalized=Float64.(idos.IDOS_normalized),
        labels=[NamedTuple(row) for row in eachrow(labels)],
        slope=only(unique(Float64.(idos.sequence_slope))),
    )
end

function save_comparison_outputs!(settings, staircase_info, result)
    history, all_final_widths = load_gap_width_history(settings.dataset_dir, staircase_info)
    staircase = staircase_info.table
    gap_ids = sort(unique(Int.(staircase.gap_index)))
    gap_id_set = Set(gap_ids)
    final_widths = Dict(gap_id => all_final_widths[gap_id] for gap_id in gap_ids if haskey(all_final_widths, gap_id))
    history = filter(row -> Int(row.gap_index) in gap_id_set, history)
    scales = Dict(Int(row.gap_index) => Float64(row.mu_normalisation_scale)
        for row in eachrow(staircase))
    history.normalized_mu_width = [row.mu_width / scales[Int(row.gap_index)] for row in eachrow(history)]
    history.final_observation = [
        row.slice_index == maximum(history.slice_index[history.gap_index .== row.gap_index])
        for row in eachrow(history)]

    final_width_rows = NamedTuple[]
    for gap_id in gap_ids
        haskey(final_widths, gap_id) || continue
        width = final_widths[gap_id]
        scale = scales[gap_id]
        push!(final_width_rows, (rho=result.rho, gap_index=gap_id,
            final_Delta=width.Delta, final_mu_width=width.mu_width,
            final_mu_center=width.mu_center, mu_normalisation_scale=scale,
            final_normalized_mu_width=width.mu_width / scale))
    end

    stem = staircase_info.stem
    CSV.write(joinpath(settings.output_dir, stem * "_gap_width_history.csv"), history)
    CSV.write(joinpath(settings.output_dir, stem * "_final_gap_widths.csv"), DataFrame(final_width_rows))
    staircase_widths = copy(staircase)
    staircase_widths.final_mu_width = [get(final_widths, Int(row.gap_index), (mu_width=missing,)).mu_width
        for row in eachrow(staircase)]
    staircase_widths.final_normalized_mu_width = [
        ismissing(staircase_widths.final_mu_width[index]) ? missing :
            staircase_widths.final_mu_width[index] / Float64(staircase_widths.mu_normalisation_scale[index])
        for index in 1:nrow(staircase_widths)]
    CSV.write(joinpath(settings.output_dir, stem * "_staircase_with_widths.csv"), staircase_widths)

    side_path = joinpath(settings.output_dir, stem * "_side_by_side.png")
    overlay_path = joinpath(settings.output_dir, stem * "_overlay.png")
    width_path = joinpath(settings.output_dir, stem * "_gap_width_vs_delta.png")
    side_plot, overlay_plot = make_comparison_plots(
        staircase, result, result.slope, settings, final_widths)
    savefig(side_plot, side_path)
    savefig(overlay_plot, overlay_path)
    savefig(make_gap_width_plot(history, result.rho), width_path)
    println("Saved rho=$(result.rho): $(count(row -> row.within_tie_tolerance, result.labels))/$(length(result.labels)) labelled plateaus; $(length(final_widths)) final gap widths")
end

function run_worker_group!(results, staircases, sequence, sequence_index, slope, phason,
                           settings, worker_index, worker_count)
    for index in worker_index:worker_count:length(staircases)
        staircase_info = staircases[index]
        results[index] = analyze_idos(staircase_info.rho, sequence, sequence_index,
            slope, phason, settings)
        println("Computed IDOS for rho=$(staircase_info.rho) ($(index)/$(length(staircases)))")
    end
end

function main(args=ARGS)
    settings = parse_args(args)
    staircases = load_staircases(settings)
    mkpath(settings.output_dir)
    println("Processing $(length(staircases)) rho staircases; rho range=$(first(staircases).rho):$(last(staircases).rho)")
    results = if settings.plot_only
        println("Plot-only mode: loading saved normalized IDOS and labels; no Hamiltonians will be diagonalized")
        [load_saved_idos_result(settings.output_dir, staircase) for staircase in staircases]
    else
        sequence_index, sequence, slope, phason = load_sequence(settings.sequence_file)
        maximum_rho_workers = min(settings.workers, MAX_WORKERS, length(staircases))
        active_workers = min(maximum_rho_workers, Threads.nthreads())
        if active_workers < maximum_rho_workers
            @warn "Julia has fewer threads than requested workers; start with --threads $(maximum_rho_workers) to use the requested concurrency" requested=maximum_rho_workers available=Threads.nthreads()
        end
        BLAS.set_num_threads(1)
        println("Computing N=1000, t1=1, Delta=0, mu=0, eta=$(settings.eta) with $active_workers worker(s)")
        computed = Vector{Any}(undef, length(staircases))
        if active_workers == 1
            run_worker_group!(computed, staircases, sequence, sequence_index, slope, phason,
                settings, 1, 1)
        else
            @sync for worker in 1:active_workers
                Threads.@spawn run_worker_group!(computed, staircases, sequence,
                    sequence_index, slope, phason, settings, worker, active_workers)
            end
        end
        computed
    end

    for index in eachindex(staircases)
        staircase_info = staircases[index]
        result = results[index]
        if !settings.plot_only
            CSV.write(joinpath(settings.output_dir, staircase_info.stem * "_normalized_idos.csv"), result.idos_table)
            label_table = isempty(result.labels) ? DataFrame(
                rho=Float64[], gap_index=Int[], E_low=Float64[], E_high=Float64[],
                energy_center=Float64[], Emax=Float64[], gap_width=Float64[],
                normalized_energy=Float64[], idos_normalized=Float64[], p=Int[], q=Int[],
                label_idos_normalized=Float64[], label_residual=Float64[],
                within_tie_tolerance=Bool[], dos_threshold=Float64[], min_gap_width=Float64[],
                label_tie_tolerance=Float64[]) : DataFrame(result.labels)
            CSV.write(joinpath(settings.output_dir, staircase_info.stem * "_gap_labels.csv"), label_table)
            result = merge(result, (slope=slope,))
        end
        save_comparison_outputs!(settings, staircase_info, result)
    end
    discrepancies = build_gap_idos_discrepancies(staircases, results)
    discrepancy_csv = joinpath(settings.output_dir, "gap_idos_vertical_discrepancy.csv")
    discrepancy_plot = joinpath(settings.output_dir, "gap_idos_log10_discrepancy.png")
    CSV.write(discrepancy_csv, discrepancies)
    savefig(make_gap_idos_discrepancy_plot(discrepancies), discrepancy_plot)
    println("Saved cross-rho staircase/IDOS discrepancy data and plot to $(settings.output_dir)")
    println("Saved staircase, gap-width, and IDOS comparison outputs to $(settings.output_dir)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end