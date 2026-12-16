#!/usr/bin/env julia

using CSV
using DataFrames
using Dates

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const DEFAULT_FINE_MU_STEP = 1e-6
const COARSE_MU_STEP = 1e-4
const EDGE_MU_MAX = 2.002
const LOWER_WINDOW_PADDING = 2e-4

function option_value(args, name, default, parse_value)
    prefix = "--$(name)="
    matches = filter(arg -> startswith(arg, prefix), args)
    length(matches) <= 1 || error("Option --$name must be specified once")
    isempty(matches) && return default
    return parse_value(split(only(matches), "="; limit=2)[2])
end

function uniform_grid(lower, upper, step)
    count = ceil(Int, (upper - lower) / step)
    return collect(range(Float64(lower), Float64(upper); length=count + 1))
end

function phase_transitions(samples)
    ordered = sort(samples; by=row -> row.mu)
    transitions = NamedTuple[]
    for index in 1:(length(ordered) - 1)
        left, right = ordered[index], ordered[index + 1]
        left.phase_label == right.phase_label && continue
        push!(transitions, (
            mu_lo=left.mu,
            mu_hi=right.mu,
            mu=0.5 * (left.mu + right.mu),
            phase_lo=left.phase_label,
            phase_hi=right.phase_label,
        ))
    end
    return transitions
end

function nearest_seed(mu, seeds)
    offsets = [abs(Float64(seed.predicted_mu) - mu) for seed in seeds]
    index = argmin(offsets)
    seed = seeds[index]
    return (rank=Int(seed.candidate_rank), mu=Float64(seed.predicted_mu))
end

function has_candidate_rank(value, rank)
    ismissing(value) && return false
    text = string(value)
    (isempty(text) || text == "missing") && return false
    return parse(Int, text) == rank
end

function main(args=ARGS)
    length(args) >= 1 ||
        error("Usage: julia edge_resolution_diagnostic.jl STUDY_DIR [N ...] " *
              "[--fine-step=VALUE] [--focus-seeds=COUNT] " *
              "[--lower-padding=VALUE] [--mu-max=VALUE]")
    positional = filter(arg -> !startswith(arg, "--"), args)
    length(positional) >= 1 ||
        error("A study directory is required")
    study_dir = abspath(positional[1])
    sizes = length(positional) == 1 ? [500] : parse.(Int, positional[2:end])
    fine_mu_step = option_value(
        args, "fine-step", DEFAULT_FINE_MU_STEP, value -> parse(Float64, value))
    focus_seed_count = option_value(
        args, "focus-seeds", 5, value -> parse(Int, value))
    lower_padding = option_value(
        args, "lower-padding", LOWER_WINDOW_PADDING,
        value -> parse(Float64, value))
    mu_max = option_value(
        args, "mu-max", EDGE_MU_MAX, value -> parse(Float64, value))
    all(N -> N > 0 && iseven(N), sizes) ||
        error("System sizes must be positive even integers")
    length(unique(sizes)) == length(sizes) ||
        error("System sizes must not be repeated")
    fine_mu_step > 0 || error("Fine μ step must be positive")
    focus_seed_count > 0 || error("Focus seed count must be positive")
    lower_padding >= 0 || error("Lower μ-window padding must be nonnegative")

    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    output_dir = joinpath(study_dir, "edge_resolution_diagnostic_$stamp")
    mkpath(output_dir)
    curve = CSV.read(joinpath(study_dir, "transition_curve.csv"), DataFrame)
    manifest = CSV.read(joinpath(study_dir, "run_manifest.csv"), DataFrame)
    sample_rows = NamedTuple[]
    transition_rows = NamedTuple[]
    report = [
        "Dense spectral-edge localiser diagnostic",
        "Fine μ step target: $fine_mu_step; coarse comparison step target: $COARSE_MU_STEP; upper μ: $mu_max.",
        "The original κ policy, three x₀ samples, and unanimous phase classification are retained.",
        "The fine grid includes the exact highest-μ spectral-seed positions in each focus window.",
        "",
    ]

    for N in sizes
        size_curve = filter(row -> row.N == N, curve)
        nrow(size_curve) > 0 || error("No transition curve found for N=$N")
        peak = size_curve[argmax(size_curve.total_transitions), :]
        peak_delta = Float64(peak.Delta)
        source_rows = filter(row -> row.N == N, manifest)
        nrow(source_rows) == 1 || error("Expected one base run for N=$N")
        source_root = String(only(source_rows.run_root))
        seeds_frame = CSV.read(joinpath(source_root, "delta_zero_candidates.csv"),
            DataFrame)
        sort!(seeds_frame, :candidate_rank)
        seeds = collect(eachrow(seeds_frame))
        length(seeds) >= focus_seed_count ||
            error("Expected at least $focus_seed_count spectral seeds for N=$N")
        edge_seeds = seeds[(end - focus_seed_count + 1):end]
        lower_mu = max(
            Float64(first(edge_seeds).predicted_mu) - lower_padding,
            1.9,
        )
        upper_mu = mu_max
        lower_mu < upper_mu || error("Invalid μ window for N=$N")

        fine_set = Set(uniform_grid(lower_mu, upper_mu, fine_mu_step))
        coarse_set = Set(uniform_grid(lower_mu, upper_mu, COARSE_MU_STEP))
        push!(fine_set, 2.0)
        for seed in edge_seeds
            push!(fine_set, Float64(seed.predicted_mu))
        end
        old_tracks = CSV.read(
            joinpath(String(peak.run_root), "transition_tracks.csv"),
            DataFrame,
        )
        old_tracks = filter(row ->
            isapprox(Float64(row.Delta), peak_delta; rtol=0.0, atol=1e-13) &&
            lower_mu <= Float64(row.mu) <= upper_mu, old_tracks)
        for transition in eachrow(old_tracks)
            push!(fine_set, Float64(transition.mu))
        end
        mus = sort!(collect(union(fine_set, coarse_set)))

        cfg = make_config(output_dir, N)
        cfg[:Delta] = peak_delta
        ctx = BS.make_context(cfg)
        physical = BS.SliceSweep.physical_parameters(
            peak_delta, cfg, ctx.gamma, ctx.fixed_mu_critical)
        kappas = BS.SliceSweep.kappas_for_parameters(
            cfg, physical.rho, peak_delta, physical.t1;
            surface=ctx.kappa_surface,
        )
        phases = Vector{Int}(undef, length(mus))
        fractions = Vector{Float64}(undef, length(mus))
        invariant_min = Vector{Float64}(undef, length(mus))
        invariant_max = Vector{Float64}(undef, length(mus))
        Threads.@threads for index in eachindex(mus)
            point = BS.evaluate_point(
                peak_delta, mus[index] / physical.mu_critical, cfg, ctx)
            phases[index] = Int(point.phase_label)
            fractions[index] = Float64(point.topo_fraction)
            invariant_min[index] = Float64(point.invariant_min)
            invariant_max[index] = Float64(point.invariant_max)
        end

        all_samples = [
            (
                N=N,
                Delta=peak_delta,
                mu=mus[index],
                phase_label=phases[index],
                topo_fraction=fractions[index],
                invariant_min=invariant_min[index],
                invariant_max=invariant_max[index],
                fine_sample=mus[index] in fine_set,
                coarse_sample=mus[index] in coarse_set,
            )
            for index in eachindex(mus)
        ]
        append!(sample_rows, all_samples)
        fine_transitions = phase_transitions(
            filter(row -> row.fine_sample, all_samples))
        coarse_transitions = phase_transitions(
            filter(row -> row.coarse_sample, all_samples))
        old_mu = Float64.(old_tracks.mu)

        report_entry = "N=$N, peak Δ=$peak_delta, μ-window=[$lower_mu, $upper_mu]"
        push!(report, report_entry)
        push!(report,
            "  κ=$(only(kappas)); μcritical=$(physical.mu_critical); " *
            "fine/coarse samples=$(count(row -> row.fine_sample, all_samples))/" *
            "$(count(row -> row.coarse_sample, all_samples)); " *
            "original/fine/coarse transitions=$(nrow(old_tracks))/" *
            "$(length(fine_transitions))/$(length(coarse_transitions))")
        push!(report, "  rank | seed μ | original edges | fine edges | coarse edges")
        for seed in edge_seeds
            rank = Int(seed.candidate_rank)
            fine_count = count(transition ->
                nearest_seed(transition.mu, edge_seeds).rank == rank,
                fine_transitions)
            coarse_count = count(transition ->
                nearest_seed(transition.mu, edge_seeds).rank == rank,
                coarse_transitions)
            old_count = count(row ->
                has_candidate_rank(row.candidate_rank, rank), eachrow(old_tracks))
            push!(report, "  $rank | $(seed.predicted_mu) | $old_count | " *
                "$fine_count | $coarse_count")
        end
        push!(report, "  fine-grid transitions:")
        for transition in fine_transitions
            seed = nearest_seed(transition.mu, edge_seeds)
            previous_distance = isempty(old_mu) ? Inf :
                minimum(abs.(old_mu .- transition.mu))
            coarse_match = !isempty(coarse_transitions) &&
                minimum(abs(coarse.mu - transition.mu)
                    for coarse in coarse_transitions) <= COARSE_MU_STEP / 2
            push!(report,
                "    μ=$(transition.mu) $(transition.phase_lo)→$(transition.phase_hi); " *
                "nearest rank=$(seed.rank), seed μ=$(seed.mu), " *
                "offset=$(transition.mu - seed.mu); " *
                "distance to original edge=$previous_distance; " *
                "seen on coarse grid=$coarse_match")
            push!(transition_rows, (
                N=N,
                Delta=peak_delta,
                mu_lo=transition.mu_lo,
                mu_hi=transition.mu_hi,
                mu=transition.mu,
                phase_lo=transition.phase_lo,
                phase_hi=transition.phase_hi,
                nearest_candidate_rank=seed.rank,
                predicted_mu=seed.mu,
                prediction_offset=transition.mu - seed.mu,
                distance_to_original_transition=previous_distance,
                detected_on_coarse_grid=coarse_match,
            ))
        end
        push!(report, "")
        println("Completed dense μ edge scan for N=$N: ",
            "$(length(fine_transitions)) fine transitions, ",
            "$(length(coarse_transitions)) coarse transitions")
    end

    CSV.write(joinpath(output_dir, "edge_resolution_samples.csv"),
        DataFrame(sample_rows))
    CSV.write(joinpath(output_dir, "edge_resolution_transitions.csv"),
        DataFrame(transition_rows))
    write(joinpath(output_dir, "edge_resolution_report.txt"),
        join(report, "\n") * "\n")
    println("Edge-resolution diagnostic complete: $output_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
