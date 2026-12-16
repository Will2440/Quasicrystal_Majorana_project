#!/usr/bin/env julia

using CSV
using DataFrames
using Dates
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const DEFAULT_RHO_VALUES = (1.005, 1.01, 1.025, 1.05, 1.075)

function main(args=ARGS)
    N = 500
    rho_args = args
    if !isempty(args)
        parsed_size = tryparse(Int, args[1])
        if parsed_size !== nothing
            N = parsed_size
            rho_args = args[2:end]
        end
    end
    N > 0 && iseven(N) || error("System size must be a positive even integer")
    rhos = isempty(rho_args) ? collect(DEFAULT_RHO_VALUES) :
        parse.(Float64, rho_args)
    all(rho -> 1.0 <= rho <= 1.1, rhos) ||
        error("Rho values must be between 1.0 and 1.1 inclusive")
    length(unique(rhos)) == length(rhos) ||
        error("Rho values must not be repeated")

    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    study_root = joinpath(@__DIR__, "runs",
        "rho_interpolation_N$(N)_$stamp")
    mkpath(study_root)
    manifest_rows = NamedTuple[]

    for (rho_index, rho) in enumerate(rhos)
        rho_tag = replace(string(rho), "." => "p")
        run_name = "rho$(rho_tag)_N$(N)_previous_kappa"
        cfg = make_config(study_root, N)
        merge!(cfg, Dict{Symbol,Any}(
            :run_name => run_name,
            :run_root_pointer_file =>
                joinpath(study_root, "$(run_name)_latest.txt"),
            :rho => rho,
            :t1_fixed => 1.0,
            :t2_fixed => rho,
            :kappa_mode => :two_delta_over_N,
            :quiet_scan_logs => true,
        ))

        println("Starting rho=$rho ($rho_index/$(length(rhos))), N=$N")
        result = run_with_progress(cfg, "rho=$rho ($rho_index/$(length(rhos)))")
        result.status == "completed" ||
            error("Sweep failed for rho=$rho: $(result.status)")
        candidates = CSV.read(
            joinpath(result.run_root, "delta_zero_candidates.csv"), DataFrame)
        points = CSV.read(joinpath(result.run_root, "point_summary.csv"),
            DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", points)
        peak_count = maximum(Int.(targeted.n_transitions))
        peak_deltas = sort(Float64.(targeted.Delta[
            Int.(targeted.n_transitions) .== peak_count]))
        push!(manifest_rows, (
            rho=rho,
            N=N,
            run_root=result.run_root,
            candidate_count=nrow(candidates),
            transition_ceiling=2 * nrow(candidates),
            Delta_min=DELTA_MIN,
            Delta_max=DELTA_MAX,
            Delta_count=DELTA_COUNT,
            seed_points_per_window=9,
            peak_transition_count=peak_count,
            peak_Deltas=join(peak_deltas, ";"),
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode=String(cfg[:kappa_mode]),
        ))
        CSV.write(joinpath(study_root, "sweep_manifest.csv"),
            DataFrame(manifest_rows))
    end
    println("Intermediate-rho sweeps complete: $study_root")
    return study_root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
