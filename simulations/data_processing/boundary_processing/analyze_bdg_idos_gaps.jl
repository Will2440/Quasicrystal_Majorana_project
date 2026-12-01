#!/usr/bin/env julia

using CSV
using DataFrames
using Plots

function usage()
    println("Usage: julia analyze_bdg_idos_gaps.jl <idos_csv> [options]")
    println("Options: --dos-file PATH --output-dir PATH --dos-threshold VALUE --min-gap-width ENERGY")
    println("         --p-max N --q-max N --tie-tolerance VALUE")
    println("Defaults: DOS threshold=0.01, minimum gap width=0.02, p/q bounds=20")
    println("          label tie tolerance=1.5/N_sites")
end

function parse_args(args)
    if !isempty(args) && args[1] in ("--help", "-h")
        usage()
        exit(0)
    end
    isempty(args) && (usage(); error("IDOS CSV path required"))
    idos_path = abspath(args[1])
    settings = Dict{Symbol,Any}(
        :dos_path => nothing,
        :output_dir => dirname(idos_path),
        :dos_threshold => 0.01,
        :min_gap_width => 0.02,
        :p_max => 20,
        :q_max => 20,
        :tie_tolerance => nothing,
    )
    options = Dict(
        "--dos-file" => (:dos_path, :path),
        "--output-dir" => (:output_dir, :path),
        "--dos-threshold" => (:dos_threshold, :float),
        "--min-gap-width" => (:min_gap_width, :float),
        "--p-max" => (:p_max, :int),
        "--q-max" => (:q_max, :int),
        "--tie-tolerance" => (:tie_tolerance, :float),
    )
    index = 2
    while index <= length(args)
        option = args[index]
        if option in ("--help", "-h")
            usage()
            exit(0)
        end
        haskey(options, option) || error("Unknown option: $option")
        index += 1
        index <= length(args) || error("$option requires a value")
        key, kind = options[option]
        raw_value = args[index]
        if kind == :path
            settings[key] = abspath(raw_value)
        elseif kind == :int
            value = tryparse(Int, raw_value)
            value !== nothing && value >= 0 || error("$option requires a nonnegative integer")
            settings[key] = value
        else
            value = tryparse(Float64, raw_value)
            value !== nothing && isfinite(value) || error("$option requires a finite number")
            settings[key] = value
        end
        index += 1
    end
    settings[:dos_threshold] > 0 || error("--dos-threshold must be positive")
    settings[:min_gap_width] > 0 || error("--min-gap-width must be positive")
    settings[:tie_tolerance] === nothing || settings[:tie_tolerance] >= 0 ||
        error("--tie-tolerance must be nonnegative")
    settings[:p_max] > 0 && settings[:q_max] > 0 || error("--p-max and --q-max must be positive")
    return idos_path, settings
end

function inferred_dos_path(idos_path::AbstractString)
    filename = basename(idos_path)
    startswith(filename, "idos_") || error("IDOS file must use the generated idos_<parameters>.csv naming convention")
    return joinpath(dirname(idos_path), "dos_" * filename[6:end])
end

function best_gap_label(position::Float64, phi::Float64, p_max::Int, q_max::Int)
    best_label = nothing
    best_error = Inf
    for p in -p_max:p_max, q in -q_max:q_max
        predicted = p + q * phi
        residual = abs(position - predicted)
        if residual < best_error - 1e-12
            best_label = (p=p, q=q, position=predicted, residual=residual)
            best_error = residual
        elseif abs(residual - best_error) <= 1e-12 && best_label !== nothing
            if (abs(q), abs(p)) < (abs(best_label.q), abs(best_label.p))
                best_label = (p=p, q=q, position=predicted, residual=residual)
                best_error = residual
            end
        end
    end
    return best_label
end

function require_constant_column(frame::AbstractDataFrame, column::Symbol)
    column in propertynames(frame) || error("Missing required column '$column'")
    values = unique(frame[!, column])
    length(values) == 1 || error("Expected one parameter value in column '$column'")
    return only(values)
end

function validate_input(idos::DataFrame, dos::DataFrame)
    required_idos = (:N, :t1, :t2, :Delta, :mu, :eta, :energy, :IDOS, :sequence_slope)
    required_dos = (:N, :t1, :t2, :Delta, :mu, :energy, :DOS)
    all(column -> column in propertynames(idos), required_idos) ||
        error("IDOS CSV is missing required columns: $(collect(setdiff(required_idos, propertynames(idos))))")
    all(column -> column in propertynames(dos), required_dos) ||
        error("DOS CSV is missing required columns: $(collect(setdiff(required_dos, propertynames(dos))))")
    isempty(idos) && error("IDOS CSV contains no energy rows")
    isempty(dos) && error("DOS CSV contains no energy rows")
    N = Int(require_constant_column(idos, :N))
    N >= 2 || error("N must be at least 2")
    Int(require_constant_column(dos, :N)) == N || error("IDOS and DOS CSVs have different N values")
    issorted(Float64.(idos.energy)) || error("IDOS energy values must be sorted")
    issorted(Float64.(dos.energy)) || error("DOS energy values must be sorted")
    all(diff(Float64.(idos.IDOS)) .>= 0) || error("IDOS must be nondecreasing")
    all(value -> isfinite(value) && value >= 0, Float64.(dos.DOS)) ||
        error("DOS values must be finite and nonnegative")
    length(idos.energy) == length(dos.energy) || error("IDOS and DOS energy grids have different lengths")
    all(isapprox.(Float64.(idos.energy), Float64.(dos.energy); atol=1e-12, rtol=1e-12)) ||
        error("IDOS and DOS energy grids do not match")
    for column in (:t1, :t2, :Delta, :mu, :eta)
        isapprox(Float64(require_constant_column(idos, column)),
            Float64(require_constant_column(dos, column)); atol=1e-12, rtol=1e-10) ||
            error("IDOS and DOS CSVs disagree in parameter '$column'")
    end
    return N
end

function interpolate_idos(energy::Float64, energies::Vector{Float64}, idos_values::Vector{Float64})
    right_index = searchsortedfirst(energies, energy)
    right_index <= 1 && return idos_values[1]
    right_index > length(energies) && return idos_values[end]
    left_index = right_index - 1
    fraction = (energy - energies[left_index]) / (energies[right_index] - energies[left_index])
    return muladd(fraction, idos_values[right_index] - idos_values[left_index], idos_values[left_index])
end

function find_gap_labels(idos::DataFrame, dos::DataFrame, settings)
    N = validate_input(idos, dos)
    phi = Float64(require_constant_column(idos, :sequence_slope))
    isfinite(phi) && abs(phi) > eps(Float64) || error("Sequence slope must be finite and nonzero")
    tie_tolerance = settings[:tie_tolerance] === nothing ? 1.5 / N : settings[:tie_tolerance]
    energies = Float64.(idos.energy)
    idos_values = Float64.(idos.IDOS)
    dos_values = Float64.(dos.DOS)
    low_dos = dos_values .<= settings[:dos_threshold]
    run_starts = findall(low_dos .& .!vcat(false, low_dos[1:end-1]))
    run_ends = findall(low_dos .& .!vcat(low_dos[2:end], false))
    gap_rows = NamedTuple[]
    for (lower_index, upper_index) in zip(run_starts, run_ends)
        (lower_index == 1 || upper_index == length(energies)) && continue
        lower_energy = energies[lower_index]
        upper_energy = energies[upper_index]
        gap_width = upper_energy - lower_energy
        gap_width >= settings[:min_gap_width] || continue
        energy_center = (lower_energy + upper_energy) / 2
        idos_states_per_site = interpolate_idos(energy_center, energies, idos_values)
        normalized_idos = idos_states_per_site / 2
        label = best_gap_label(normalized_idos, phi, settings[:p_max], settings[:q_max])
        push!(gap_rows, (
            gap_index=length(gap_rows) + 1,
            E_low=lower_energy,
            E_high=upper_energy,
            energy_center=energy_center,
            gap_width=gap_width,
            idos_fraction=normalized_idos,
            idos_states_per_site=idos_states_per_site,
            p=label.p,
            q=label.q,
            label_idos_fraction=label.position,
            label_idos_states_per_site=2 * label.position,
            label_residual=label.residual,
            within_tie_tolerance=label.residual <= tie_tolerance,
        ))
    end
    return gap_rows, N, phi, tie_tolerance
end

function make_labeled_idos_plot(idos::DataFrame, gap_rows, phi::Float64, settings, tie_tolerance::Float64)
    energy = Float64.(idos.energy)
    idos_per_site = Float64.(idos.IDOS)
    energy_min, energy_max = extrema(energy)
    energy_span = energy_max - energy_min
    label_margin = energy_span == 0 ? 1.0 : 0.20 * energy_span
    title = "IDOS with gap labels: phi=$(round(phi; sigdigits=8))\n" *
        "DOS <= $(settings[:dos_threshold]); minimum width=$(settings[:min_gap_width]); label tolerance=$tie_tolerance"
    p = plot(energy, idos_per_site;
        xlabel="Energy", ylabel="IDOS (states/site)",
        title, label="", linewidth=1.5,
        xlims=(energy_min, energy_max + label_margin), ylims=(0.0, 2.0),
        size=(1250, 800), dpi=170, legend=false)

    labeled_gaps = filter(row -> row.within_tie_tolerance, gap_rows)
    label_pairs = sort(unique((row.p, row.q) for row in labeled_gaps); by=pair -> (pair[2], pair[1]))
    label_colors = palette(:tab10, max(length(label_pairs), 1))
    for (index, (p_value, q_value)) in enumerate(label_pairs)
        label_value = p_value + q_value * phi
        y_value = 2 * label_value
        0.0 <= y_value <= 2.0 || continue
        color = label_colors[mod1(index, length(label_colors))]
        plot!(p, [energy_min, energy_max], [y_value, y_value];
            color, linestyle=:dash, linewidth=1.0, label="")
        annotate!(p, energy_max + 0.015 * label_margin, y_value,
            text("($p_value,$q_value)", 8, color, :left))
    end
    return p
end

function main(args=ARGS)
    idos_path, settings = parse_args(args)
    isfile(idos_path) || error("IDOS CSV not found: $idos_path")
    dos_path = settings[:dos_path] === nothing ? inferred_dos_path(idos_path) : settings[:dos_path]
    isfile(dos_path) || error("DOS CSV not found: $dos_path")
    idos = CSV.read(idos_path, DataFrame)
    dos = CSV.read(dos_path, DataFrame)
    gap_rows, N, phi, tie_tolerance = find_gap_labels(idos, dos, settings)
    output_stem = splitext(basename(idos_path))[1]
    startswith(output_stem, "idos_") && (output_stem = output_stem[6:end])
    mkpath(settings[:output_dir])
    labels_path = joinpath(settings[:output_dir], "gap_labels_$(output_stem).csv")
    plot_path = joinpath(settings[:output_dir], "idos_gap_labels_$(output_stem).png")

    metadata_columns = (
        N=fill(N, length(gap_rows)),
        t1=fill(Float64(require_constant_column(idos, :t1)), length(gap_rows)),
        t2=fill(Float64(require_constant_column(idos, :t2)), length(gap_rows)),
        Delta=fill(Float64(require_constant_column(idos, :Delta)), length(gap_rows)),
        mu=fill(Float64(require_constant_column(idos, :mu)), length(gap_rows)),
        eta=fill(Float64(require_constant_column(idos, :eta)), length(gap_rows)),
        sequence_slope=fill(phi, length(gap_rows)),
        dos_threshold=fill(settings[:dos_threshold], length(gap_rows)),
        min_gap_width=fill(settings[:min_gap_width], length(gap_rows)),
        p_max=fill(settings[:p_max], length(gap_rows)),
        q_max=fill(settings[:q_max], length(gap_rows)),
        label_tie_tolerance=fill(tie_tolerance, length(gap_rows)),
    )
    labels = isempty(gap_rows) ? DataFrame(
        gap_index=Int[], E_low=Float64[], E_high=Float64[], energy_center=Float64[],
        gap_width=Float64[], idos_fraction=Float64[], idos_states_per_site=Float64[],
        p=Int[], q=Int[], label_idos_fraction=Float64[], label_idos_states_per_site=Float64[],
        label_residual=Float64[], within_tie_tolerance=Bool[]) : DataFrame(gap_rows)
    for (name, values) in pairs(metadata_columns)
        labels[!, name] = values
    end
    CSV.write(labels_path, labels)
    savefig(make_labeled_idos_plot(idos, gap_rows, phi, settings, tie_tolerance), plot_path)
    labeled_count = count(row -> row.within_tie_tolerance, gap_rows)
    println("Detected $(length(gap_rows)) internal low-DOS plateaus; $labeled_count match a (p,q) label within tolerance for N=$N")
    println("Saved gap labels: $labels_path")
    println("Saved labeled IDOS plot: $plot_path")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end