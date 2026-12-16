#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const HIGH_MU_SEED_POINTS = 105

function main(args=ARGS)
    length(args) >= 1 ||
        error("Usage: julia run_rho_peak_high_mu.jl STUDY_DIR " *
              "[--seed-points=N] [rho ...]")
    study_root = abspath(args[1])
    curve = CSV.read(joinpath(study_root, "combined_transition_curves.csv"),
        DataFrame)
    sizes = unique(Int.(curve.N))
    length(sizes) == 1 || error("Combined curve must contain exactly one system size")
    N = only(sizes)
    seed_points = HIGH_MU_SEED_POINTS
    delta_override = nothing
    rhos = Float64[]
    for arg in args[2:end]
        if startswith(arg, "--seed-points=")
            seed_points = parse(Int, split(arg, "=", limit=2)[2])
            seed_points > 0 || error("seed points must be positive")
        elseif startswith(arg, "--delta=")
            delta_override = parse(Float64, split(arg, "=", limit=2)[2])
            isfinite(delta_override) && delta_override > 0 ||
                error("Delta override must be finite and positive")
        else
            push!(rhos, parse(Float64, arg))
        end
    end
    isempty(rhos) && append!(rhos, sort(unique(Float64.(curve.rho))))
    all(rho -> rho in Float64.(curve.rho), rhos) ||
        error("Every rho must have an existing curve in the combined data")

    manifest_name = if delta_override !== nothing
        "peak_mu_resolution_$(seed_points)_targeted_manifest.csv"
    elseif seed_points == HIGH_MU_SEED_POINTS
        "peak_mu_resolution_manifest.csv"
    else
        "peak_mu_resolution_$(seed_points)_manifest.csv"
    end
    manifest_rows = NamedTuple[]
    for rho in rhos
        rows = sort(filter(row -> Float64(row.rho) == rho, curve), :Delta)
        counts = Int.(rows.total_transitions)
        peak_count = maximum(counts)
        peak_deltas = sort(Float64.(rows.Delta[counts .== peak_count]))
        delta = delta_override === nothing ?
            peak_deltas[cld(length(peak_deltas), 2)] : delta_override
        delta_epsilon = max(1e-12, delta * 1e-9)
        ceiling = maximum(Int.(rows.transition_ceiling))

        rho_tag = replace(string(rho), "." => "p")
        cfg = make_config(study_root, N)
        merge!(cfg, Dict{Symbol,Any}(
            :run_name => "rho$(rho_tag)_N$(N)_peak_mu$(seed_points)",
            :run_root_pointer_file =>
                joinpath(study_root, "rho$(rho_tag)_peak_high_mu_latest.txt"),
            :rho => rho,
            :t1_fixed => 1.0,
            :t2_fixed => rho,
            :kappa_mode => :two_delta_over_N,
            :Delta => delta,
            :Delta_min => delta,
            :Delta_max => delta + delta_epsilon,
            :Delta_start => delta,
            :Delta_seed_count => 2,
            :seed_points_per_window => seed_points,
            :max_points_per_slice => 100_000,
            :max_total_points => 5_000_000,
            :quiet_scan_logs => true,
        ))
        result = run_with_progress(cfg, "rho=$rho peak-μ-$seed_points")
        result.status == "completed" ||
            error("High-mu peak scan failed for rho=$rho")
        points = CSV.read(joinpath(result.run_root, "point_summary.csv"),
            DataFrame)
        targeted = filter(row -> row.scan_role == "targeted", points)
        push!(manifest_rows, (
            rho=rho,
            N=N,
            Delta=delta,
            coarse_peak_count=peak_count,
            high_mu_transition_count=maximum(Int.(targeted.n_transitions)),
            seed_points_per_window=seed_points,
            transition_ceiling=ceiling,
            run_root=result.run_root,
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode=String(cfg[:kappa_mode]),
        ))
        CSV.write(joinpath(study_root, manifest_name),
            DataFrame(manifest_rows))
    end
    println("High-mu rho peak checks complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
