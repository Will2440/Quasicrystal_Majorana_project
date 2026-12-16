#!/usr/bin/env julia

using CSV
using DataFrames
using Dates

include(joinpath(@__DIR__, "run_transition_curve.jl"))

function main()
    stamp = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
    study_root = joinpath(@__DIR__, "runs",
        "rho1p1_previous_kappa_N500_$stamp")
    mkpath(study_root)

    cfg = make_config(study_root, 500)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "rho1p1_previous_kappa_N500",
        :run_root_pointer_file => joinpath(study_root, "latest_run_root.txt"),
        :rho => 1.1,
        :t1_fixed => 1.0,
        :t2_fixed => 1.1,
        :kappa_mode => :two_delta_over_N,
    ))

    result = FDS.run_search(cfg)
    result.status == "completed" ||
        error("rho=1.1 previous-kappa run failed: $(result.status)")

    candidates = CSV.read(
        joinpath(result.run_root, "delta_zero_candidates.csv"), DataFrame)
    CSV.write(joinpath(study_root, "run_manifest.csv"), DataFrame([(
        N=500,
        run_root=result.run_root,
        positive_delta_zero_candidates=nrow(candidates),
        expected_pair_boundary_ceiling=2 * nrow(candidates),
        total_scan_points=result.total_points,
        wall_seconds=result.wall_seconds,
    )]))

    ctx = BS.make_context(cfg)
    mu0_rows = NamedTuple[]
    for delta in FDS.forward_delta_grid(cfg)
        point_cfg = copy(cfg)
        point_cfg[:Delta] = delta
        point = BS.evaluate_point(delta, 0.0, point_cfg, ctx)
        kappa = only(BS.SliceSweep.kappas_for_parameters(
            point_cfg, 1.1, delta, 1.0; surface=ctx.kappa_surface))
        push!(mu0_rows, (
            N=500,
            Delta=delta,
            kappa=kappa,
            phase_label=Int(point.phase_label),
            topo_fraction=Float64(point.topo_fraction),
        ))
    end
    CSV.write(joinpath(study_root, "mu0_frontiers.csv"), DataFrame(mu0_rows))
    println("rho=1.1 previous-kappa comparison complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
