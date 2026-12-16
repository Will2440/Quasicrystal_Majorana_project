#!/usr/bin/env julia

using CSV
using DataFrames

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const REFINEMENT_DELTA_COUNT = 15

function main(args=ARGS)
    length(args) == 1 ||
        error("Usage: julia refine_rho1p1_previous_kappa_peak.jl STUDY_DIR")
    study_root = abspath(args[1])
    curve = CSV.read(joinpath(study_root, "transition_curve.csv"), DataFrame)
    curve = sort(filter(row -> row.N == 500, curve), :Delta)
    nrow(curve) >= 3 || error("Need at least three N=500 curve points")
    peak_index = argmax(Int.(curve.total_transitions))
    1 < peak_index < nrow(curve) ||
        error("The observed peak must have neighboring Delta points")

    lower = Float64(curve[peak_index - 1, :Delta])
    upper = Float64(curve[peak_index + 1, :Delta])
    count_lo = Int(curve[peak_index - 1, :total_transitions])
    count_hi = Int(curve[peak_index + 1, :total_transitions])
    original_manifest = CSV.read(joinpath(study_root, "run_manifest.csv"),
        DataFrame)
    ceiling = Int(only(original_manifest.expected_pair_boundary_ceiling))

    cfg = make_config(study_root, 500)
    merge!(cfg, Dict{Symbol,Any}(
        :run_name => "rho1p1_previous_kappa_peak_refinement",
        :rho => 1.1,
        :t1_fixed => 1.0,
        :t2_fixed => 1.1,
        :kappa_mode => :two_delta_over_N,
        :Delta_min => lower,
        :Delta_max => upper,
        :Delta_start => lower,
        :Delta_seed_count => REFINEMENT_DELTA_COUNT,
    ))
    result = FDS.run_search(cfg)
    result.status == "completed" ||
        error("Peak refinement failed for interval=($lower,$upper)")

    CSV.write(joinpath(study_root, "refinement_manifest.csv"), DataFrame([(
        N=500,
        Delta_lo=lower,
        Delta_hi=upper,
        count_lo=count_lo,
        count_hi=count_hi,
        run_root=result.run_root,
        expected_pair_boundary_ceiling=ceiling,
        total_scan_points=result.total_points,
    )]))

    ctx = BS.make_context(cfg)
    mu0_rows = NamedTuple[]
    for delta in FDS.forward_delta_grid(cfg)
        lower < delta < upper || continue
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
    CSV.write(joinpath(study_root, "mu0_refinements.csv"), DataFrame(mu0_rows))
    println("rho=1.1 previous-kappa peak refinement complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
