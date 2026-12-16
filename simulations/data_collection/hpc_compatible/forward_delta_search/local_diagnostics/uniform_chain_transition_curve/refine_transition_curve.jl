#!/usr/bin/env julia

using CSV
using DataFrames

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const JUMP_THRESHOLD = 50
const REFINEMENT_DELTA_COUNT = 15

function main(args=ARGS)
    length(args) >= 1 ||
        error("Usage: julia refine_transition_curve.jl STUDY_DIR [N ...]")
    study_root = abspath(args[1])
    sizes = length(args) == 1 ? SIZE_VALUES : parse.(Int, args[2:end])
    initial_curve = CSV.read(joinpath(study_root, "transition_curve.csv"),
        DataFrame)
    original_manifest = CSV.read(joinpath(study_root, "run_manifest.csv"),
        DataFrame)
    refinements = NamedTuple[]
    mu0_refinements = NamedTuple[]
    sequence = 0

    for N in sizes
        rows = sort(filter(row -> row.N == N, initial_curve), :Delta)
        intervals = Tuple{Float64,Float64,Int,Int}[]
        for index in 1:(nrow(rows) - 1)
            left, right = rows[index, :], rows[index + 1, :]
            left_count, right_count = Int(left.total_transitions),
                Int(right.total_transitions)
            left_internal, right_internal = Int(left.internal_transition_count),
                Int(right.internal_transition_count)
            if abs(right_count - left_count) >= JUMP_THRESHOLD ||
                    ((left_internal == 0) != (right_internal == 0))
                push!(intervals, (Float64(left.Delta), Float64(right.Delta),
                    left_count, right_count))
            end
        end

        original_rows = filter(row -> row.N == N, original_manifest)
        nrow(original_rows) == 1 ||
            error("Expected one original run for N=$N")
        ceiling = Int(only(original_rows.expected_pair_boundary_ceiling))
        for (lower, upper, count_lo, count_hi) in intervals
            sequence += 1
            cfg = make_config(study_root, N)
            cfg[:run_name] = "uniform_rho1_transition_refine_N$(N)_$(sequence)"
            cfg[:Delta_min] = lower
            cfg[:Delta_max] = upper
            cfg[:Delta_start] = lower
            cfg[:Delta_seed_count] = REFINEMENT_DELTA_COUNT
            result = FDS.run_search(cfg)
            result.status == "completed" ||
                error("Refinement did not complete: N=$N interval=($lower,$upper)")
            push!(refinements, (
                N=N,
                Delta_lo=lower,
                Delta_hi=upper,
                count_lo=count_lo,
                count_hi=count_hi,
                run_root=result.run_root,
                expected_pair_boundary_ceiling=ceiling,
                total_scan_points=result.total_points,
            ))

            ctx = BS.make_context(cfg)
            for delta in FDS.forward_delta_grid(cfg)
                if lower < delta < upper
                    point_cfg = copy(cfg)
                    point_cfg[:Delta] = delta
                    point = BS.evaluate_point(delta, 0.0, point_cfg, ctx)
                    kappas = BS.SliceSweep.kappas_for_parameters(point_cfg,
                        1.0, delta, 1.0; surface=ctx.kappa_surface)
                    push!(mu0_refinements, (
                        N=N,
                        Delta=delta,
                        kappa=only(kappas),
                        phase_label=Int(point.phase_label),
                        topo_fraction=Float64(point.topo_fraction),
                    ))
                end
            end
            CSV.write(joinpath(study_root, "refinement_manifest.csv"),
                DataFrame(refinements))
            CSV.write(joinpath(study_root, "mu0_refinements.csv"),
                DataFrame(mu0_refinements))
        end
    end
    println("Transition-count refinement complete: $study_root")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
