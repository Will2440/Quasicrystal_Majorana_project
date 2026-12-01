#!/usr/bin/env julia

using BSON
using CSV
using DataFrames
using LinearAlgebra
using Printf
using Plots

const BOUNDARY_SEARCH_DIR = normpath(joinpath(
    @__DIR__, "..", "..", "data_collection", "hpc_compatible", "boundary_search"))
include(joinpath(BOUNDARY_SEARCH_DIR, "core", "physics.jl"))
include(joinpath(BOUNDARY_SEARCH_DIR, "core", "sequences.jl"))
using .DynamicPhysics
using .DynamicSequences

const DEFAULT_SEQUENCE_FILE = normpath(joinpath(
    @__DIR__, "..", "..", "data_collection", "auxilliary", "local_mp_seq_sets",
    "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1).bson"))
const DEFAULT_OUTPUT_DIR = normpath(joinpath(@__DIR__, "..", "..", "results", "dos_idos"))
const DEFAULT_SLOPE = 2 / (1 + sqrt(5))

function usage()
    println("Usage: julia --project=<boundary_search_dir> generate_bdg_dos_idos.jl [options]")
    println("Options: --sequence-file PATH --output-dir PATH --Ns N1,N2 --t-ns T1,T2")
    println("         --Deltas D1,D2 --mus M1,M2 --eta VALUE --n-energy N")
    println("         --energy-padding-widths VALUE --slope VALUE --phason VALUE")
    println("         --slope-tolerance VALUE --phason-tolerance VALUE --blas-threads N")
    println("Defaults: Ns=1000, t-ns=1.0,1.5, Deltas=0.0, mus=0.0, eta=0.01, n-energy=4001")
end

function parse_float_list(value::AbstractString, option::AbstractString)
    entries = split(value, ',')
    parsed = [tryparse(Float64, strip(entry)) for entry in entries]
    all(entry -> entry !== nothing && isfinite(entry), parsed) ||
        error("$option requires a comma-separated list of finite numbers")
    return Float64[entry for entry in parsed]
end

function parse_integer_list(value::AbstractString, option::AbstractString)
    entries = split(value, ',')
    parsed = [tryparse(Int, strip(entry)) for entry in entries]
    all(entry -> entry !== nothing, parsed) || error("$option requires a comma-separated list of integers")
    return Int[entry for entry in parsed]
end

function parse_args(args)
    settings = Dict{Symbol,Any}(
        :sequence_file => DEFAULT_SEQUENCE_FILE,
        :output_dir => DEFAULT_OUTPUT_DIR,
        :Ns => [1000],
        :t_ns => [1.0, 1.5],
        :Deltas => [0.0],
        :mus => [0.0],
        :eta => 0.01,
        :n_energy => 4001,
        :energy_padding_widths => 50.0,
        :slope => DEFAULT_SLOPE,
        :phason => DEFAULT_SLOPE,
        :slope_tolerance => 0.001,
        :phason_tolerance => 1e-4,
        :blas_threads => 1,
    )
    options = Dict(
        "--sequence-file" => (:sequence_file, :path),
        "--output-dir" => (:output_dir, :path),
        "--Ns" => (:Ns, :integer_list),
        "--t-ns" => (:t_ns, :list),
        "--Deltas" => (:Deltas, :list),
        "--mus" => (:mus, :list),
        "--eta" => (:eta, :float),
        "--n-energy" => (:n_energy, :int),
        "--energy-padding-widths" => (:energy_padding_widths, :float),
        "--slope" => (:slope, :float),
        "--phason" => (:phason, :float),
        "--slope-tolerance" => (:slope_tolerance, :float),
        "--phason-tolerance" => (:phason_tolerance, :float),
        "--blas-threads" => (:blas_threads, :int),
    )

    index = 1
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
        value = args[index]
        settings[key] = if kind == :path
            abspath(value)
        elseif kind == :integer_list
            parse_integer_list(value, option)
        elseif kind == :list
            parse_float_list(value, option)
        elseif kind == :int
            parsed = tryparse(Int, value)
            parsed === nothing && error("$option requires an integer")
            parsed
        else
            parsed = tryparse(Float64, value)
            parsed !== nothing && isfinite(parsed) || error("$option requires a finite number")
            parsed
        end
        index += 1
    end

    all(>=(2), settings[:Ns]) || error("All Ns values must be integers of at least 2")
    all(>(0), settings[:t_ns]) || error("All hopping amplitudes must be positive")
    length(settings[:t_ns]) == 2 || error("--t-ns must provide exactly two hopping amplitudes for sequence symbols 1 and 2")
    all(>=(0), settings[:Deltas]) || error("All Delta values must be nonnegative")
    settings[:eta] > 0 || error("--eta must be positive")
    settings[:n_energy] >= 2 || error("--n-energy must be at least 2")
    settings[:energy_padding_widths] > 0 || error("--energy-padding-widths must be positive")
    settings[:slope_tolerance] >= 0 && settings[:phason_tolerance] >= 0 || error("Sequence tolerances must be nonnegative")
    settings[:blas_threads] >= 1 || error("--blas-threads must be positive")
    return settings
end

function load_selected_sequence(settings)
    sequence_file = settings[:sequence_file]
    isfile(sequence_file) || error("Sequence BSON not found: $sequence_file")
    sequences, slopes, phasons = load_sequences_from_bson(sequence_file)
    index, sequence, slope, phason = select_sequence(sequences, slopes, phasons;
        target_slope=settings[:slope], slope_tolerance=settings[:slope_tolerance],
        target_phason=settings[:phason], phason_tolerance=settings[:phason_tolerance],
        selection_mode=:closest)
    abs(slope - settings[:slope]) <= settings[:slope_tolerance] ||
        error("Selected sequence slope $slope is outside requested tolerance")
    abs(phason - settings[:phason]) <= settings[:phason_tolerance] ||
        error("Selected sequence phason $phason is outside requested tolerance")
    all(value -> value in (1, 2), sequence) || error("Sequence symbols must be 1 or 2")
    return index, sequence, slope, phason
end

function calculate_dos_idos(eigenvalues::AbstractVector{<:Real}, energy_grid::AbstractVector{<:Real},
                            eta::Real, N::Integer)
    levels = Float64.(eigenvalues)
    energies = Float64.(energy_grid)
    isfinite(eta) && eta > 0 || error("Lorentzian broadening eta must be finite and positive")
    length(levels) == 2N || error("Expected 2N=$(2N) BdG eigenvalues, got $(length(levels))")
    all(isfinite, levels) && all(isfinite, energies) || error("Eigenvalues and energy grid must be finite")

    dos = Vector{Float64}(undef, length(energies))
    idos = similar(dos)
    lorentzian_scale = Float64(eta) / pi
    for (index, energy) in enumerate(energies)
        offsets = energy .- levels
        dos[index] = sum(lorentzian_scale ./ (offsets .^ 2 .+ eta^2)) / N
        idos[index] = sum(0.5 .+ atan.(offsets ./ eta) ./ pi) / N
    end
    return dos, idos
end

function parameter_tag(value::Real)
    text = @sprintf("%.12g", value)
    return replace(text, "." => "p", "-" => "m", "+" => "")
end

function write_spectrum_files(settings, sequence_info, N, hoppings, Delta, mu, eigenvalues)
    sequence_index, _, slope, phason = sequence_info
    margin = settings[:energy_padding_widths] * settings[:eta]
    energy_min = minimum(eigenvalues) - margin
    energy_max = maximum(eigenvalues) + margin
    energy_grid = collect(range(energy_min, energy_max; length=settings[:n_energy]))
    dos, idos = calculate_dos_idos(eigenvalues, energy_grid, settings[:eta], N)
    t1, t2 = hoppings
    common_columns = (
        N=fill(N, length(energy_grid)),
        t1=fill(t1, length(energy_grid)),
        t2=fill(t2, length(energy_grid)),
        t_n=fill("[$t1, $t2]", length(energy_grid)),
        Delta=fill(Delta, length(energy_grid)),
        mu=fill(mu, length(energy_grid)),
        eta=fill(settings[:eta], length(energy_grid)),
        energy=energy_grid,
        sequence_index=fill(sequence_index, length(energy_grid)),
        sequence_slope=fill(slope, length(energy_grid)),
        sequence_phason=fill(phason, length(energy_grid)),
        sequence_file=fill(settings[:sequence_file], length(energy_grid)),
        energy_min=fill(energy_min, length(energy_grid)),
        energy_max=fill(energy_max, length(energy_grid)),
        n_energy=fill(settings[:n_energy], length(energy_grid)),
        dos_normalization=fill("states_per_site", length(energy_grid)),
    )
    stem = "N$(N)_t1$(parameter_tag(t1))_t2$(parameter_tag(t2))" *
        "_Delta$(parameter_tag(Delta))_mu$(parameter_tag(mu))_eta$(parameter_tag(settings[:eta]))" *
        "_seq$(sequence_index)_slope$(parameter_tag(slope))_phason$(parameter_tag(phason))"
    dos_path = joinpath(settings[:output_dir], "dos_$(stem).csv")
    idos_path = joinpath(settings[:output_dir], "idos_$(stem).csv")
    spectrum_path = joinpath(settings[:output_dir], "spectrum_$(stem).csv")
    dos_plot_path = joinpath(settings[:output_dir], "dos_$(stem).png")
    idos_plot_path = joinpath(settings[:output_dir], "idos_$(stem).png")
    CSV.write(dos_path, DataFrame(merge(common_columns, (DOS=dos,))))
    CSV.write(idos_path, DataFrame(merge(common_columns, (IDOS=idos,))))
    CSV.write(spectrum_path, DataFrame(
        N=fill(N, length(eigenvalues)),
        t1=fill(t1, length(eigenvalues)),
        t2=fill(t2, length(eigenvalues)),
        t_n=fill("[$t1, $t2]", length(eigenvalues)),
        Delta=fill(Delta, length(eigenvalues)),
        mu=fill(mu, length(eigenvalues)),
        eta=fill(settings[:eta], length(eigenvalues)),
        eigenvalue_index=collect(eachindex(eigenvalues)),
        eigenvalue=Float64.(eigenvalues),
        sequence_index=fill(sequence_index, length(eigenvalues)),
        sequence_slope=fill(slope, length(eigenvalues)),
        sequence_phason=fill(phason, length(eigenvalues)),
        sequence_file=fill(settings[:sequence_file], length(eigenvalues)),
    ))
    savefig(plot(energy_grid, dos;
        xlabel="Energy", ylabel="DOS (states/site/energy)",
        title="DOS: N=$N, t_n=[$t1, $t2], Delta=$Delta, mu=$mu, eta=$(settings[:eta])",
        label="Lorentzian-broadened DOS", linewidth=1.5, size=(1100, 700), dpi=160), dos_plot_path)
    savefig(plot(energy_grid, idos;
        xlabel="Energy", ylabel="IDOS (states/site)",
        title="IDOS: N=$N, t_n=[$t1, $t2], Delta=$Delta, mu=$mu, eta=$(settings[:eta])",
        label="Lorentzian-broadened IDOS", linewidth=1.5, size=(1100, 700), dpi=160), idos_plot_path)
    return dos_path, idos_path, spectrum_path, dos_plot_path, idos_plot_path, first(idos), last(idos)
end

function run_configuration(settings)
    sequence_info = load_selected_sequence(settings)
    sequence_index, sequence, slope, phason = sequence_info
    maximum(settings[:Ns]) <= length(sequence) ||
        error("Largest requested N=$(maximum(settings[:Ns])) exceeds sequence length $(length(sequence))")
    mkpath(settings[:output_dir])
    BLAS.set_num_threads(settings[:blas_threads])
    println("Sequence $sequence_index: slope=$slope phason=$phason length=$(length(sequence))")
    println("Saving DOS and IDOS CSVs to $(settings[:output_dir])")

    for N_value in settings[:Ns], Delta in settings[:Deltas], mu in settings[:mus]
        N = Int(N_value)
        truncated_sequence = Vector{Int}(sequence[1:N])
        hoppings = settings[:t_ns]
        println("Diagonalizing BdG Hamiltonian: N=$N t_n=$hoppings Delta=$Delta mu=$mu")
        hamiltonian = DynamicPhysics.np_create_bdg_hamiltonian(
            N, hoppings, mu, Delta, truncated_sequence)
        ishermitian(hamiltonian) || error("Constructed BdG Hamiltonian is not Hermitian")
        eigenvalues = eigvals(Hermitian(hamiltonian))
        all(isfinite, eigenvalues) || error("Non-finite BdG eigenvalues for N=$N, t_n=$hoppings, Delta=$Delta, mu=$mu")
        particle_hole_error = maximum(abs.(eigenvalues .+ reverse(eigenvalues)))
        spectrum_scale = max(maximum(abs, eigenvalues), 1.0)
        particle_hole_error <= 1e-9 * spectrum_scale || error(
            "BdG particle-hole symmetry check failed: max paired-eigenvalue error=$particle_hole_error")
        dos_path, idos_path, spectrum_path, dos_plot_path, idos_plot_path, idos_min, idos_max = write_spectrum_files(
            settings, sequence_info, N, hoppings, Delta, mu, eigenvalues)
        println("  DOS:  $dos_path")
        println("  IDOS: $idos_path")
        println("  Spectrum: $spectrum_path")
        println("  DOS plot: $dos_plot_path")
        println("  IDOS plot: $idos_plot_path")
        println("  IDOS spans $idos_min to $idos_max states/site across the saved energy window")
    end
end

function main(args=ARGS)
    settings = parse_args(args)
    run_configuration(settings)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end