#!/usr/bin/env julia

using CSV
using DataFrames

include(joinpath(@__DIR__, "run_rho1_1p1_mu0_surface.jl"))

const ULTRADENSE_DELTA_COUNT = 3
const ULTRADENSE_SEED_POINTS = 209

function main(args=ARGS)
    length(args) == 1 || error(
        "Usage: julia run_rho1_1p1_ultradense_peaks.jl STUDY_DIR")
    study_root = abspath(args[1])
    nested = CSV.read(joinpath(study_root, "nested_peak_curve_summary.csv"),
        DataFrame)
    rows = NamedTuple[]

    for entry in eachrow(nested)
        rho = Float64(entry.rho)
        nested_summary = CSV.read(
            joinpath(String(entry.run_root), "point_summary.csv"), DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", nested_summary)
        peak_count = maximum(Int.(targeted.n_transitions))
        peak_deltas = sort(Float64.(targeted.Delta[
            Int.(targeted.n_transitions) .== peak_count]))
        lower, upper = first(peak_deltas), last(peak_deltas)
        lower < upper ||
            error("Peak plateau for rho=$rho does not span multiple Delta values")

        name = "rho$(replace(string(rho), "." => "p"))_N500_ultradense_peak"
        cfg = pair_config(study_root, rho, name)
        merge!(cfg, Dict{Symbol,Any}(
            :Delta => lower,
            :Delta_start => lower,
            :Delta_min => lower,
            :Delta_max => upper,
            :Delta_seed_count => ULTRADENSE_DELTA_COUNT,
            :seed_points_per_window => ULTRADENSE_SEED_POINTS,
        ))
        result = FDS.run_search(cfg)
        result.status == "completed" ||
            error("Ultradense peak scan failed for rho=$rho: $(result.status)")
        summary = CSV.read(joinpath(result.run_root, "point_summary.csv"),
            DataFrame)
        summary = filter(row -> row.scan_role == "targeted", summary)
        candidate_count = nrow(CSV.read(
            joinpath(result.run_root, "delta_zero_candidates.csv"), DataFrame))
        counts = Int.(summary.n_transitions)
        push!(rows, (
            rho=rho,
            N=500,
            candidate_count=candidate_count,
            transition_ceiling=2 * candidate_count,
            seed_points_per_window=ULTRADENSE_SEED_POINTS,
            Delta_min=lower,
            Delta_max=upper,
            peak_transition_count=maximum(counts),
            counts_by_Delta=join(
                ["$(summary.Delta[i]):$(counts[i])" for i in eachindex(counts)],
                ";"),
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            run_root=result.run_root,
        ))
        CSV.write(joinpath(study_root, "ultradense_peak_summary.csv"),
            DataFrame(rows))
    end
    println("Ultradense peak scans complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
