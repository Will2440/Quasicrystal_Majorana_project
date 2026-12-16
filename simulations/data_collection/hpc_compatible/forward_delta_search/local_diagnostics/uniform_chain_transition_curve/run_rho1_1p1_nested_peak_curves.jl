#!/usr/bin/env julia

using CSV
using DataFrames

include(joinpath(@__DIR__, "run_rho1_1p1_mu0_surface.jl"))

const NESTED_DELTA_COUNT = 17
const NESTED_SEED_POINTS = 105

function peak_delta_bracket(rows)
    ordered = sort(rows, :Delta)
    peak_count = maximum(Int.(ordered.n_transitions))
    peak_indices = findall(==(peak_count), Int.(ordered.n_transitions))
    peak_index = peak_indices[cld(length(peak_indices), 2)]
    lower_index = max(1, peak_index - 1)
    upper_index = min(nrow(ordered), peak_index + 1)
    lower_index == upper_index &&
        error("Cannot bracket a peak at the edge of the Delta grid")
    return (lower=Float64(ordered.Delta[lower_index]),
        upper=Float64(ordered.Delta[upper_index]))
end

function main(args=ARGS)
    length(args) == 1 || error(
        "Usage: julia run_rho1_1p1_nested_peak_curves.jl STUDY_DIR")
    study_root = abspath(args[1])
    refined = CSV.read(joinpath(study_root, "refined_peak_summary.csv"),
        DataFrame)
    rows = NamedTuple[]

    for entry in eachrow(refined)
        rho = Float64(entry.rho)
        prior = CSV.read(joinpath(String(entry.run_root), "point_summary.csv"),
            DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", prior)
        bracket = peak_delta_bracket(targeted)
        name = "rho$(replace(string(rho), "." => "p"))_N500_nested_peak_curve"
        cfg = pair_config(study_root, rho, name)
        merge!(cfg, Dict{Symbol,Any}(
            :Delta => bracket.lower,
            :Delta_start => bracket.lower,
            :Delta_min => bracket.lower,
            :Delta_max => bracket.upper,
            :Delta_seed_count => NESTED_DELTA_COUNT,
            :seed_points_per_window => NESTED_SEED_POINTS,
        ))
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Nested peak curve failed for rho=$rho: $(result.status)")
        summary = CSV.read(joinpath(result.run_root, "point_summary.csv"),
            DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", summary)
        peak_count = maximum(Int.(targeted.n_transitions))
        peak_deltas = sort(Float64.(targeted.Delta[
            Int.(targeted.n_transitions) .== peak_count]))
        candidates = CSV.read(
            joinpath(result.run_root, "delta_zero_candidates.csv"), DataFrame)
        push!(rows, (
            rho=rho,
            N=500,
            positive_delta_zero_candidates=nrow(candidates),
            transition_ceiling=2 * nrow(candidates),
            seed_points_per_window=NESTED_SEED_POINTS,
            delta_count=NESTED_DELTA_COUNT,
            Delta_min=bracket.lower,
            Delta_max=bracket.upper,
            peak_transition_count=peak_count,
            peak_Delta_min=first(peak_deltas),
            peak_Delta_max=last(peak_deltas),
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            run_root=result.run_root,
        ))
        CSV.write(joinpath(study_root, "nested_peak_curve_summary.csv"),
            DataFrame(rows))
    end
    println("Nested peak curves complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
