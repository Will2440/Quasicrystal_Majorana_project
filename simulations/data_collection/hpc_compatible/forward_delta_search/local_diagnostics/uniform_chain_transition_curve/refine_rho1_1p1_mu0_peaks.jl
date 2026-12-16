#!/usr/bin/env julia

using CSV
using DataFrames

include(joinpath(@__DIR__, "run_rho1_1p1_mu0_surface.jl"))

const REFINED_DELTA_COUNT = 17

function peak_bracket(rows)
    ordered = sort(rows, :Delta)
    peak_count = maximum(Int.(ordered.n_transitions))
    peak_indices = findall(==(peak_count), Int.(ordered.n_transitions))
    peak_index = peak_indices[cld(length(peak_indices), 2)]
    lower_index = max(1, peak_index - 1)
    upper_index = min(nrow(ordered), peak_index + 1)
    lower_index == upper_index &&
        error("Cannot bracket a peak at the edge of the Delta grid")
    return (
        lower=Float64(ordered.Delta[lower_index]),
        upper=Float64(ordered.Delta[upper_index]),
        coarse_peak=peak_count,
    )
end

function main(args=ARGS)
    length(args) == 1 || error(
        "Usage: julia refine_rho1_1p1_mu0_peaks.jl STUDY_DIR")
    study_root = abspath(args[1])
    manifest = CSV.read(joinpath(study_root, "run_manifest.csv"), DataFrame)
    refined_rows = NamedTuple[]
    dense_rows = NamedTuple[]

    for row in eachrow(manifest)
        rho = Float64(row.rho)
        coarse_summary = CSV.read(
            joinpath(String(row.run_root), "point_summary.csv"), DataFrame)
        targeted = filter(sample -> sample.scan_role == "targeted",
            coarse_summary)
        bracket = peak_bracket(targeted)
        name = "rho$(replace(string(rho), "." => "p"))_N500_refined_peak"
        cfg = pair_config(study_root, rho, name)
        merge!(cfg, Dict{Symbol,Any}(
            :Delta => bracket.lower,
            :Delta_start => bracket.lower,
            :Delta_min => bracket.lower,
            :Delta_max => bracket.upper,
            :Delta_seed_count => REFINED_DELTA_COUNT,
        ))
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Delta refinement failed for rho=$rho: $(result.status)")
        refined_summary = CSV.read(
            joinpath(result.run_root, "point_summary.csv"), DataFrame)
        refined_targeted = filter(sample -> sample.scan_role == "targeted",
            refined_summary)
        refined_peak = maximum(Int.(refined_targeted.n_transitions))
        refined_peak_deltas = sort(Float64.(refined_targeted.Delta[
            Int.(refined_targeted.n_transitions) .== refined_peak]))
        refined_peak_delta =
            refined_peak_deltas[cld(length(refined_peak_deltas), 2)]
        push!(refined_rows, (
            rho=rho,
            N=500,
            coarse_peak_count=bracket.coarse_peak,
            refinement_Delta_min=bracket.lower,
            refinement_Delta_max=bracket.upper,
            refinement_points=REFINED_DELTA_COUNT,
            refined_peak_count=refined_peak,
            refined_peak_Delta=refined_peak_delta,
            run_root=result.run_root,
        ))
        push!(dense_rows,
            run_dense_peak_check(study_root, cfg, rho, result))
        CSV.write(joinpath(study_root, "refined_peak_summary.csv"),
            DataFrame(refined_rows))
        CSV.write(joinpath(study_root, "refined_dense_peak_checks.csv"),
            DataFrame(dense_rows))
    end
    println("Peak Delta refinements complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
