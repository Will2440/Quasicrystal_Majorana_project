#!/usr/bin/env julia

using CSV
using DataFrames
using Dates

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const N_SCAN = 200
const SCAN_DELTA_MIN = 0.001
const SCAN_DELTA_MAX = 0.0015
const SCAN_DELTA_COUNT = 51
const MU_MIN = 1.9955
const MU_MAX = 2.001
const MU_STEP = 1e-6
const COARSE_MU_STRIDE = 100
const EDGE_RANKS = 197:200

function uniform_grid(lower, upper, step)
    count = round(Int, (upper - lower) / step)
    isapprox(lower + count * step, upper; rtol=0.0, atol=1e-12) ||
        error("Requested μ interval must be an integer number of fine steps")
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

function main(args=ARGS)
    length(args) == 1 ||
        error("Usage: julia delta_mu_edge_scan.jl N200_STUDY_DIR")
    study_dir = abspath(args[1])
    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    output_dir = joinpath(study_dir, "delta_mu_edge_scan_$stamp")
    mkpath(output_dir)

    manifest = CSV.read(joinpath(study_dir, "run_manifest.csv"), DataFrame)
    source_rows = filter(row -> row.N == N_SCAN, manifest)
    nrow(source_rows) == 1 || error("Expected one base run for N=$N_SCAN")
    source_root = String(only(source_rows.run_root))
    seeds = CSV.read(joinpath(source_root, "delta_zero_candidates.csv"),
        DataFrame)
    sort!(seeds, :candidate_rank)
    edge_seeds = filter(row -> row.candidate_rank in EDGE_RANKS, seeds)
    nrow(edge_seeds) == length(EDGE_RANKS) ||
        error("Missing one or more requested high-μ spectral seeds")

    fine_mus = uniform_grid(MU_MIN, MU_MAX, MU_STEP)
    coarse_mus = Set(fine_mus[1:COARSE_MU_STRIDE:end])
    push!(coarse_mus, last(fine_mus))
    for seed in eachrow(edge_seeds)
        push!(fine_mus, Float64(seed.predicted_mu))
    end
    sort!(unique!(fine_mus))
    fine_mu_set = Set(fine_mus)
    deltas = collect(range(SCAN_DELTA_MIN, SCAN_DELTA_MAX;
        length=SCAN_DELTA_COUNT))

    cfg = make_config(output_dir, N_SCAN)
    ctx = BS.make_context(cfg)
    fine_samples = NamedTuple[]
    fine_transition_rows = NamedTuple[]
    coarse_transition_rows = NamedTuple[]
    summary_rows = NamedTuple[]

    for (delta_index, delta) in enumerate(deltas)
        physical = BS.SliceSweep.physical_parameters(
            delta, cfg, ctx.gamma, ctx.fixed_mu_critical)
        kappas = BS.SliceSweep.kappas_for_parameters(
            cfg, physical.rho, delta, physical.t1; surface=ctx.kappa_surface)
        phases = Vector{Int}(undef, length(fine_mus))
        fractions = Vector{Float64}(undef, length(fine_mus))
        Threads.@threads for index in eachindex(fine_mus)
            point = BS.evaluate_point(
                delta, fine_mus[index] / physical.mu_critical, cfg, ctx)
            phases[index] = Int(point.phase_label)
            fractions[index] = Float64(point.topo_fraction)
        end

        samples = [
            (
                N=N_SCAN,
                Delta=delta,
                mu=fine_mus[index],
                phase_label=phases[index],
                topo_fraction=fractions[index],
                fine_sample=fine_mus[index] in fine_mu_set,
                coarse_sample=fine_mus[index] in coarse_mus,
            )
            for index in eachindex(fine_mus)
        ]
        append!(fine_samples, samples)
        fine_transitions = phase_transitions(samples)
        coarse_transitions = phase_transitions(
            filter(row -> row.coarse_sample, samples))
        fine_rank_counts = Dict(rank => 0 for rank in EDGE_RANKS)
        coarse_rank_counts = Dict(rank => 0 for rank in EDGE_RANKS)

        for transition in fine_transitions
            rank = Int(edge_seeds.candidate_rank[argmin(
                abs.(Float64.(edge_seeds.predicted_mu) .- transition.mu))])
            rank in EDGE_RANKS && (fine_rank_counts[rank] += 1)
            coarse_match = !isempty(coarse_transitions) &&
                minimum(abs(row.mu - transition.mu)
                    for row in coarse_transitions) <= COARSE_MU_STRIDE * MU_STEP / 2
            push!(fine_transition_rows, (
                N=N_SCAN,
                Delta=delta,
                mu_lo=transition.mu_lo,
                mu_hi=transition.mu_hi,
                mu=transition.mu,
                phase_lo=transition.phase_lo,
                phase_hi=transition.phase_hi,
                nearest_candidate_rank=rank,
                predicted_mu=Float64(only(filter(
                    row -> row.candidate_rank == rank, edge_seeds)).predicted_mu),
                prediction_offset=transition.mu -
                    Float64(only(filter(
                        row -> row.candidate_rank == rank, edge_seeds)).predicted_mu),
                detected_on_coarse_grid=coarse_match,
            ))
        end
        for transition in coarse_transitions
            rank = Int(edge_seeds.candidate_rank[argmin(
                abs.(Float64.(edge_seeds.predicted_mu) .- transition.mu))])
            rank in EDGE_RANKS && (coarse_rank_counts[rank] += 1)
            push!(coarse_transition_rows, (
                N=N_SCAN,
                Delta=delta,
                mu_lo=transition.mu_lo,
                mu_hi=transition.mu_hi,
                mu=transition.mu,
                phase_lo=transition.phase_lo,
                phase_hi=transition.phase_hi,
                nearest_candidate_rank=rank,
            ))
        end

        push!(summary_rows, (
            N=N_SCAN,
            Delta=delta,
            kappa=only(kappas),
            fine_transition_count=length(fine_transitions),
            coarse_transition_count=length(coarse_transitions),
            rank197_edges=fine_rank_counts[197],
            rank198_edges=fine_rank_counts[198],
            rank199_edges=fine_rank_counts[199],
            rank200_edges=fine_rank_counts[200],
            coarse_rank197_edges=coarse_rank_counts[197],
            coarse_rank198_edges=coarse_rank_counts[198],
            coarse_rank199_edges=coarse_rank_counts[199],
            coarse_rank200_edges=coarse_rank_counts[200],
        ))
        println("Delta $delta_index/$(length(deltas)) : $delta: ",
            "$(length(fine_transitions)) fine, ",
            "$(length(coarse_transitions)) coarse transitions")
    end

    CSV.write(joinpath(output_dir, "delta_mu_edge_summary.csv"),
        DataFrame(summary_rows))
    CSV.write(joinpath(output_dir, "delta_mu_fine_transitions.csv"),
        DataFrame(fine_transition_rows))
    CSV.write(joinpath(output_dir, "delta_mu_coarse_transitions.csv"),
        DataFrame(coarse_transition_rows))
    CSV.write(joinpath(output_dir, "delta_mu_samples.csv"),
        DataFrame(fine_samples))

    max_edges = maximum(row.rank199_edges + row.rank200_edges
        for row in summary_rows)
    best = filter(row ->
        row.rank199_edges + row.rank200_edges == max_edges, summary_rows)
    report = [
        "N=200 joint Δ/μ resolution scan around the upper spectral seeds",
        "Δ range: [$SCAN_DELTA_MIN, $SCAN_DELTA_MAX] with $SCAN_DELTA_COUNT evenly spaced values.",
        "μ range: [$MU_MIN, $MU_MAX] with fine step $MU_STEP; every $COARSE_MU_STRIDE-th fine point forms the coarse comparison.",
        "The original kappa=2Δ/N policy, three x₀ samples, and unanimous phase classification are retained.",
        "Each transition is assigned to its nearest seed among ranks 197–200.",
        "",
        "Δ | fine transitions in μ-window | coarse transitions | edges by rank 197/198/199/200",
    ]
    for row in summary_rows
        push!(report, "$(row.Delta) | $(row.fine_transition_count) | " *
            "$(row.coarse_transition_count) | " *
            "$(row.rank197_edges)/$(row.rank198_edges)/" *
            "$(row.rank199_edges)/$(row.rank200_edges)")
    end
    push!(report, "")
    push!(report,
        "Maximum combined edge count for ranks 199+200: $max_edges")
    push!(report, "Δ values attaining that count: " *
        join(string.(getproperty.(best, :Delta)), ", "))
    write(joinpath(output_dir, "delta_mu_edge_report.txt"),
        join(report, "\n") * "\n")
    println("Joint Δ/μ edge scan complete: $output_dir")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
