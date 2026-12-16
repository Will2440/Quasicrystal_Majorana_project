#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const REFINEMENT_DELTA_COUNT = 15
const REFINEMENT_SEED_POINTS = 9

function main(args=ARGS)
    length(args) >= 1 ||
        error("Usage: julia refine_rho_peak_resolution.jl STUDY_DIR [rho ...]")
    study_root = abspath(args[1])
    curve = CSV.read(joinpath(study_root, "combined_transition_curves.csv"),
        DataFrame)
    sizes = unique(Int.(curve.N))
    length(sizes) == 1 || error("Combined curve must contain exactly one system size")
    N = only(sizes)
    rhos = length(args) > 1 ? parse.(Float64, args[2:end]) :
        sort(unique(Float64.(curve.rho)))
    all(rho -> rho in Float64.(curve.rho), rhos) ||
        error("Every rho must have an existing curve in the combined data")

    refinement_rows = NamedTuple[]
    mu0_rows = NamedTuple[]
    for rho in rhos
        rows = sort(filter(row -> Float64(row.rho) == rho, curve), :Delta)
        counts = Int.(rows.total_transitions)
        peak_count = maximum(counts)
        ceiling = maximum(Int.(rows.transition_ceiling))
        peak_indices = findall(==(peak_count), counts)
        lower_index = max(first(peak_indices) - 1, 1)
        upper_index = min(last(peak_indices) + 1, nrow(rows))
        lower = Float64(rows[lower_index, :Delta])
        upper = Float64(rows[upper_index, :Delta])
        lower < upper || error("Cannot bracket peak for rho=$rho")

        rho_tag = replace(string(rho), "." => "p")
        cfg = make_config(study_root, N)
        merge!(cfg, Dict{Symbol,Any}(
            :run_name => "rho$(rho_tag)_N$(N)_delta_peak_refinement",
            :run_root_pointer_file =>
                joinpath(study_root, "rho$(rho_tag)_delta_peak_latest.txt"),
            :rho => rho,
            :t1_fixed => 1.0,
            :t2_fixed => rho,
            :kappa_mode => :two_delta_over_N,
            :Delta_min => lower,
            :Delta_max => upper,
            :Delta_start => lower,
            :Delta_seed_count => REFINEMENT_DELTA_COUNT,
            :seed_points_per_window => REFINEMENT_SEED_POINTS,
            :max_points_per_slice => 100_000,
            :max_total_points => 5_000_000,
            :quiet_scan_logs => true,
        ))
        result = run_with_progress(cfg, "rho=$rho peak-refinement")
        result.status == "completed" ||
            error("High-resolution peak run failed for rho=$rho")

        refined = CSV.read(joinpath(result.run_root, "point_summary.csv"),
            DataFrame)
        refined = filter(row -> row.scan_role == "targeted", refined)
        refined_counts = Int.(refined.n_transitions)
        push!(refinement_rows, (
            rho=rho,
            N=N,
            Delta_lo=lower,
            Delta_hi=upper,
            coarse_peak_count=peak_count,
            refined_peak_count=maximum(refined_counts),
            seed_points_per_window=REFINEMENT_SEED_POINTS,
            run_root=result.run_root,
            transition_ceiling=ceiling,
            total_points=result.total_points,
            wall_seconds=result.wall_seconds,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode=String(cfg[:kappa_mode]),
        ))

        ctx = BS.make_context(cfg)
        for delta in FDS.forward_delta_grid(cfg)
            lower < delta < upper || continue
            point_cfg = copy(cfg)
            point_cfg[:Delta] = delta
            point = BS.evaluate_point(delta, 0.0, point_cfg, ctx)
            kappa = only(BS.SliceSweep.kappas_for_parameters(
                point_cfg, rho, delta, 1.0; surface=ctx.kappa_surface))
            push!(mu0_rows, (
                rho=rho,
                N=N,
                Delta=delta,
                kappa=kappa,
                phase_label=Int(point.phase_label),
                topo_fraction=Float64(point.topo_fraction),
            ))
        end
        CSV.write(joinpath(study_root, "peak_refinement_manifest.csv"),
            DataFrame(refinement_rows))
        CSV.write(joinpath(study_root, "mu0_peak_refinements.csv"),
            DataFrame(mu0_rows))
    end
    println("High-resolution rho peak scans complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
