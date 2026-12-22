#!/usr/bin/env julia

module Rho3PeakScalingStress

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "rho3_peak_stress_support.jl"))
const Support = Rho3PeakStressSupport

function step1_manifest_row(N, status, completed_bands, frontiers,
                            total_points, wall_seconds)
    return (
        N=N,
        rho=3.0,
        status=status,
        completed_bands=completed_bands,
        delta_frontiers=frontiers,
        delta_min=first(Support.DELTA_BANDS).lower,
        delta_max=last(Support.DELTA_BANDS).upper,
        low_delta_max_spacing=first(Support.DELTA_BANDS).max_spacing,
        other_max_spacing=5e-5,
        seed_points_per_window=9,
        total_localizer_points=total_points,
        wall_seconds=wall_seconds,
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        kappa_mode="two_delta_over_N",
        mu0_localizer_skipped=true,
    )
end

function write_step1_manifest(output_root, args...)
    CSV.write(joinpath(output_root, "fine_delta_manifest.csv"),
        DataFrame([step1_manifest_row(args...)]))
end

function run_step1(N, campaign_root; validate_only=false)
    output_root = joinpath(campaign_root, "N$(N)", "step1_fine_delta")
    if validate_only
        total_frontiers = 0
        for band in Support.DELTA_BANDS
            count = Support.delta_frontier_count(
                band.lower, band.upper, band.max_spacing)
            cfg = Support.stress_config(
                N, campaign_root, joinpath(output_root, band.name),
                "rho3_stress_N$(N)_$(band.name)",
                band.lower, band.upper, count)
            Support.FDS.validate_config(cfg)
            total_frontiers += length(Support.FDS.forward_delta_grid(cfg))
            println("$(band.name): Δ=$(band.lower)..$(band.upper), " *
                "max spacing=$(band.max_spacing), frontiers=$count")
        end
        println("Step 1 validates for N=$N with $total_frontiers total frontiers.")
        println("Targeted μ seeds remain at 9 points per window; κ=2Δ/N.")
        return nothing
    end

    mkpath(output_root)
    curve_path = joinpath(output_root, "fine_delta_curve.csv")
    manifest_path = joinpath(output_root, "fine_delta_manifest.csv")
    isfile(curve_path) &&
        error("Step 1 output already exists at $output_root; use a fresh campaign directory")

    curve_rows = NamedTuple[]
    completed_bands = 0
    total_frontiers = 0
    total_points = 0
    wall_seconds = 0.0
    write_step1_manifest(output_root, N, "running", 0, 0, 0, 0.0)

    try
        for band in Support.DELTA_BANDS
            count = Support.delta_frontier_count(
                band.lower, band.upper, band.max_spacing)
            band_root = joinpath(output_root, band.name)
            cfg = Support.stress_config(
                N, campaign_root, band_root,
                "rho3_stress_N$(N)_$(band.name)",
                band.lower, band.upper, count)
            result = Support.execute_search(
                cfg, "rho=3 N=$N fine-Δ $(band.name)")
            points = CSV.read(
                joinpath(result.run_root, "point_summary.csv"), DataFrame)
            targeted = filter(row -> row.scan_role == "targeted", points)
            nrow(targeted) == count ||
                error("$(band.name) returned $(nrow(targeted)) targeted rows; expected $count")

            for point in eachrow(targeted)
                delta = Float64(point.Delta)
                push!(curve_rows, (
                    N=N,
                    rho=3.0,
                    band=band.name,
                    Delta=delta,
                    kappa=2.0 * delta / N,
                    transitions=Int(point.n_transitions),
                    n_points=Int(point.n_points),
                    n_seed_points=Int(point.n_seed_points),
                    n_candidate_locations=Int(point.n_candidate_locations),
                    fallback=string(point.fallback),
                    mu0_localizer_skipped=Bool(point.mu0_localizer_skipped),
                ))
            end

            completed_bands += 1
            total_frontiers += count
            total_points += result.total_points
            wall_seconds += result.wall_seconds
            curve = sort(DataFrame(curve_rows), [:band, :Delta])
            CSV.write(curve_path, curve)
            write_step1_manifest(output_root, N, "running",
                completed_bands, total_frontiers, total_points, wall_seconds)
            println("Completed $(band.name): $(nrow(targeted)) frontiers, " *
                "$(result.total_points) localizer points")
        end

        curve = CSV.read(curve_path, DataFrame)
        candidates = Support.peak_candidates(curve)
        CSV.write(joinpath(output_root, "peak_candidates.csv"), candidates)
        write_step1_manifest(output_root, N, "completed",
            completed_bands, total_frontiers, total_points, wall_seconds)
        println("Step 1 complete: N=$N, $total_frontiers Δ frontiers, " *
            "$(nrow(candidates)) candidate peak neighborhoods")
        return output_root
    catch
        write_step1_manifest(output_root, N, "failed",
            completed_bands, total_frontiers, total_points, wall_seconds)
        rethrow()
    end
end

function step1_data(N, campaign_root)
    output_root = joinpath(campaign_root, "N$(N)", "step1_fine_delta")
    manifest_path = joinpath(output_root, "fine_delta_manifest.csv")
    curve_path = joinpath(output_root, "fine_delta_curve.csv")
    isfile(manifest_path) ||
        error("Missing Step 1 manifest: $manifest_path")
    isfile(curve_path) ||
        error("Missing Step 1 curve: $curve_path")
    manifest = CSV.read(manifest_path, DataFrame)
    nrow(manifest) == 1 || error("Expected one Step 1 manifest row for N=$N")
    only(manifest.status) == "completed" ||
        error("Step 1 for N=$N is not complete (status=$(only(manifest.status)))")
    return output_root, CSV.read(curve_path, DataFrame), only(eachrow(manifest))
end

function write_step2_manifest(output_root, N, status, candidate_count,
                              completed_candidates, frontiers, total_points,
                              wall_seconds)
    CSV.write(joinpath(output_root, "full_mu_manifest.csv"),
        DataFrame([(
            N=N,
            rho=3.0,
            status=status,
            candidate_count=candidate_count,
            completed_candidates=completed_candidates,
            reference_frontiers=frontiers,
            total_localizer_points=total_points,
            wall_seconds=wall_seconds,
            initial_mu_spacing=Support.INITIAL_MU_SPACING,
            confirmation_mu_spacing=Support.CONFIRM_MU_SPACING,
            reference_delta_spacing=Support.REFERENCE_DELTA_SPACING,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
            kappa_mode="two_delta_over_N",
            mu0_localizer_skipped=true,
        )]))
end

function comparison_needs_confirmation(comparisons::DataFrame)
    required = (
        :targeted_transitions, :reference_transitions,
        :targeted_unmatched_transitions, :reference_unmatched_transitions,
    )
    all(column -> column in propertynames(comparisons), required) ||
        error("Reference comparison output is missing transition-match fields")
    return any(eachrow(comparisons)) do row
        row.targeted_transitions != row.reference_transitions ||
            row.targeted_unmatched_transitions > 0 ||
            row.reference_unmatched_transitions > 0
    end
end

function run_reference_pass(N, campaign_root, output_root, candidate,
                            spacing, pass_name)
    count = Support.delta_frontier_count(
        candidate.delta_min, candidate.delta_max,
        Support.REFERENCE_DELTA_SPACING)
    candidate_root = joinpath(output_root, "runs",
        "$(candidate.band)_peak$(candidate.peak_rank)", pass_name)
    cfg = Support.stress_config(
        N, campaign_root, candidate_root,
        "rho3_stress_N$(N)_$(candidate.band)_peak$(candidate.peak_rank)_$(pass_name)",
        candidate.delta_min, candidate.delta_max, count;
        reference_stride=1, mu_spacing=spacing)
    result = Support.execute_search(
        cfg, "rho=3 N=$N full-μ $(candidate.band) peak $(candidate.peak_rank) " *
            "spacing=$spacing")
    comparisons = DataFrame(result.comparisons)
    isempty(comparisons) &&
        error("Full-μ reference produced no comparisons for $(candidate.band)")
    mismatch = comparison_needs_confirmation(comparisons)
    rows = NamedTuple[]
    for row in eachrow(comparisons)
        push!(rows, (
            N=N,
            band=String(candidate.band),
            peak_rank=Int(candidate.peak_rank),
            seeded_peak_count=Int(candidate.peak_count),
            seeded_peak_delta=Float64(candidate.peak_delta),
            pass=pass_name,
            mu_spacing_max=Float64(spacing),
            Delta=Float64(row.Delta),
            targeted_transitions=Int(row.targeted_transitions),
            reference_transitions=Int(row.reference_transitions),
            matched_transitions=Int(row.matched_transitions),
            targeted_unmatched_transitions=Int(row.targeted_unmatched_transitions),
            reference_unmatched_transitions=Int(row.reference_unmatched_transitions),
            targeted_points=Int(row.targeted_points),
            reference_points=Int(row.reference_points),
        ))
    end
    return (
        rows=rows,
        mismatch=mismatch,
        frontiers=nrow(comparisons),
        total_points=result.total_points,
        wall_seconds=result.wall_seconds,
        reference_peak=maximum(Int.(comparisons.reference_transitions)),
    )
end

function run_step2(N, campaign_root; plan_only=false, validate_only=false)
    step1_root, curve, step1_manifest = step1_data(N, campaign_root)
    output_root = joinpath(campaign_root, "N$(N)", "step2_full_mu_reference")
    mkpath(output_root)
    candidates = Support.reference_plan(curve)
    plan_path = joinpath(output_root, "peak_reference_plan.csv")
    CSV.write(plan_path, candidates)

    total_frontiers = sum(Int.(candidates.delta_frontiers))
    println("Step 2 plan: N=$N, $(nrow(candidates)) candidate peaks, " *
        "$total_frontiers dense-μ Δ frontiers at spacing ≤" *
        "$(Support.REFERENCE_DELTA_SPACING)")
    println("Initial full-μ spacing: $(Support.INITIAL_MU_SPACING); " *
        "will tighten to $(Support.CONFIRM_MU_SPACING) for the global peak " *
        "and any candidate with transition-count/location mismatches.")

    if plan_only
        return plan_path
    end

    if validate_only
        for candidate in eachrow(candidates)
            count = Int(candidate.delta_frontiers)
            cfg = Support.stress_config(
                N, campaign_root, output_root,
                "rho3_stress_validate_N$(N)",
                candidate.delta_min, candidate.delta_max, count;
                reference_stride=1,
                mu_spacing=Support.INITIAL_MU_SPACING)
            Support.FDS.validate_config(cfg)
        end
        println("Step 2 config validates for N=$N.")
        return nothing
    end

    isfile(joinpath(output_root, "full_mu_manifest.csv")) &&
        error("Step 2 manifest already exists at $output_root; use a fresh campaign")
    reference_rows = NamedTuple[]
    summary_rows = NamedTuple[]
    completed_candidates = 0
    completed_frontiers = 0
    total_points = 0
    wall_seconds = 0.0
    write_step2_manifest(output_root, N, "running",
        nrow(candidates), 0, 0, 0, 0.0)

    try
        for candidate in eachrow(candidates)
            initial = run_reference_pass(
                N, campaign_root, output_root, candidate,
                Support.INITIAL_MU_SPACING, "mu_2p5e-5")
            append!(reference_rows, initial.rows)
            completed_frontiers += initial.frontiers
            total_points += initial.total_points
            wall_seconds += initial.wall_seconds
            initial_mismatch = initial.mismatch
            needs_confirmation = initial_mismatch ||
                Bool(candidate.is_global_peak)
            confirmation_mismatch = missing
            confirmation_peak = missing
            final_status = "stable_at_2p5e-5"

            if needs_confirmation
                confirmation = run_reference_pass(
                    N, campaign_root, output_root, candidate,
                    Support.CONFIRM_MU_SPACING, "mu_1p25e-5")
                append!(reference_rows, confirmation.rows)
                completed_frontiers += confirmation.frontiers
                total_points += confirmation.total_points
                wall_seconds += confirmation.wall_seconds
                confirmation_mismatch = confirmation.mismatch
                confirmation_peak = confirmation.reference_peak
                final_status = confirmation.mismatch ?
                    "mismatch_at_1p25e-5" : "stable_at_1p25e-5"
            end

            push!(summary_rows, (
                N=N,
                band=String(candidate.band),
                peak_rank=Int(candidate.peak_rank),
                seeded_peak_count=Int(candidate.peak_count),
                seeded_peak_delta=Float64(candidate.peak_delta),
                initial_mismatch=initial_mismatch,
                confirmation_run=needs_confirmation,
                confirmation_mismatch=confirmation_mismatch,
                confirmation_reference_peak=confirmation_peak,
                resolution_status=final_status,
            ))
            completed_candidates += 1
            CSV.write(joinpath(output_root, "full_mu_reference_curve.csv"),
                DataFrame(reference_rows))
            CSV.write(joinpath(output_root, "peak_reference_summary.csv"),
                DataFrame(summary_rows))
            write_step2_manifest(output_root, N, "running",
                nrow(candidates), completed_candidates, completed_frontiers,
                total_points, wall_seconds)
        end

        write_step2_manifest(output_root, N, "completed",
            nrow(candidates), completed_candidates, completed_frontiers,
            total_points, wall_seconds)
        println("Step 2 complete: N=$N, $completed_frontiers reference frontiers, " *
            "$(total_points) localizer points")
        println("Outputs: $output_root")
        return output_root
    catch
        write_step2_manifest(output_root, N, "failed",
            nrow(candidates), completed_candidates, completed_frontiers,
            total_points, wall_seconds)
        rethrow()
    end
end

function main(args=ARGS)
    isempty(args) && error("Usage: run_rho3_peak_scaling_stress.jl step1|step2")
    step = first(args)
    flags = Set(args[2:end])
    N, campaign_root = Support.task_context()
    if step == "step1"
        "--plan-only" in flags &&
            error("--plan-only is supported only for step2")
        return run_step1(N, campaign_root;
            validate_only="--validate-only" in flags)
    elseif step == "step2"
        return run_step2(N, campaign_root;
            plan_only="--plan-only" in flags,
            validate_only="--validate-only" in flags)
    end
    error("Unknown stress-test step '$step'; expected step1 or step2")
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    Rho3PeakScalingStress.main()
end
