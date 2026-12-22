using Test
using CSV
using DataFrames

include(joinpath(@__DIR__, "..", "master.jl"))

const Search = ForwardDeltaSearch.ForwardDeltaSearchCore

module Rho3SizeTaskTest
include(joinpath(@__DIR__, "..", "local_diagnostics", "rho3_size_scaling",
    "run_rho3_size_task.jl"))
end

module Rho3DensePeakReferenceTest
include(joinpath(@__DIR__, "..", "local_diagnostics", "rho3_size_scaling",
    "run_dense_peak_reference.jl"))
end

module Rho3PeakScalingStressTest
include(joinpath(@__DIR__, "..", "local_diagnostics", "rho3_size_scaling",
    "run_rho3_peak_scaling_stress.jl"))
end

const DensePeakReference = Rho3DensePeakReferenceTest.Rho3DensePeakReference
const PeakStress = Rho3PeakScalingStressTest.Rho3PeakScalingStress
const PeakStressSupport = PeakStress.Rho3PeakStressSupport

@testset "rho=3 peak stress Delta grid and reference candidates" begin
    @test PeakStressSupport.delta_frontier_count(
        0.001, 0.008, 2.5e-5) == 281
    @test PeakStressSupport.delta_frontier_count(
        0.012, 0.022, 5e-5) == 201
    @test_throws ArgumentError PeakStressSupport.delta_frontier_count(
        0.02, 0.01, 1e-5)

    deltas = collect(range(0.001, 0.0012; length=9))
    curve = DataFrame(
        N=fill(1250, 9),
        band=fill("low_delta", 9),
        Delta=deltas,
        transitions=[0, 2, 5, 5, 5, 2, 1, 7, 0],
    )
    candidates = PeakStressSupport.peak_candidates(curve)
    @test nrow(candidates) == 2
    @test candidates.peak_count == [7, 5]
    @test candidates.peak_delta[1] == deltas[8]
    @test candidates.delta_min[1] == deltas[7]
    @test candidates.delta_max[1] == deltas[9]
    @test candidates.peak_delta[2] == deltas[4]
    @test all(candidates.N .== 1250)
    @test all(candidates.is_global_peak .== [true, false])

    plan = PeakStressSupport.reference_plan(curve)
    @test all(plan.delta_frontiers .>= 2)
    @test all(plan.initial_mu_spacing .== 2.5e-5)
    @test all(plan.confirm_mu_spacing .== 1.25e-5)

    mktempdir() do directory
        cfg = PeakStressSupport.stress_config(
            1250, directory, joinpath(directory, "reference"),
            "stress_config_test", 0.001, 0.0011, 3;
            reference_stride=1, mu_spacing=2.5e-5)
        @test cfg[:kappa_mode] == :two_delta_over_N
        @test cfg[:skip_mu0_localizer]
        @test cfg[:reference_stride] == 1
        @test cfg[:reference_mu_spacing_max] == 2.5e-5

        size_root = joinpath(directory, "N1250", "step1_fine_delta")
        mkpath(size_root)
        CSV.write(joinpath(size_root, "fine_delta_manifest.csv"),
            DataFrame(N=[1250], status=["completed"]))
        CSV.write(joinpath(size_root, "fine_delta_curve.csv"), curve)
        output = PeakStress.run_step2(1250, directory; plan_only=true)
        @test output == joinpath(directory, "N1250", "step2_full_mu_reference",
            "peak_reference_plan.csv")
        reference_plan = CSV.read(output, DataFrame)
        @test nrow(reference_plan) == 2
        @test all(reference_plan.delta_frontiers .> 1)
    end
end

@testset "Dense rho=3 peak reference refinement grid" begin
    curve = DataFrame(
        N=fill(500, 5),
        rho=fill(3.0, 5),
        Delta=[0.02, 0.03, 0.04, 0.05, 0.06],
        transitions=[12, 15, 15, 14, 11],
    )
    bracket = DensePeakReference.peak_bracket(curve, 500)
    @test bracket.lower == 0.02
    @test bracket.upper == 0.05
    @test bracket.peak_count == 15
    @test bracket.peak_delta_min == 0.03
    @test bracket.peak_delta_max == 0.04

    grid = DensePeakReference.delta_refinement_grid(0.02, 0.020025, 1e-5)
    @test first(grid) == 0.02
    @test last(grid) == 0.020025
    @test maximum(diff(grid)) <= 1e-5
    @test_throws ArgumentError DensePeakReference.delta_refinement_grid(
        0.02, 0.01, 1e-5)
end

@testset "Forward-Delta scheduling and spectral candidate windows" begin
    cfg = Dict{Symbol,Any}(
        :rho => 1.5,
        :Delta_min => 1e-4,
        :Delta_max => 1.0,
        :Delta_seed_count => 5,
        :Delta_spacing_mode => :log,
        :seed_window_factor => 1.0,
        :seed_min_window => 0.0,
        :seed_points_per_window => 5,
        :reference_stride => 2,
        :reference_u_baseline_points => 101,
        :reference_mu_spacing_max => 0.01,
        :onset_probe_budget => 2,
        :onset_delta_tol => 0.01,
        :reference_match_tolerance_mu => 0.01,
        :n_eval_workers => 1,
    )
    grid = Search.forward_delta_grid(cfg)
    @test length(grid) == 5
    @test issorted(grid)
    @test first(grid) == cfg[:Delta_min]
    @test last(grid) == cfg[:Delta_max]

    seeds = Search.candidate_seed_points(
        [-1.0, -0.5, 0.5, 1.0], 2.0, 0.1, (0.0, 1.0);
        window_factor=1.0, minimum_window=0.0, points_per_window=5)
    @test issorted(seeds)
    @test all(0.0 .<= seeds .<= 1.0)
    @test any(isapprox.(seeds, 0.25; atol=1e-12))
    @test any(isapprox.(seeds, 0.50; atol=1e-12))
    @test Search.nearest_candidate_index(Float64[], 0.5) === nothing
    @test Search.nearest_candidate_index([0.25, 0.75], 0.5) == 1
    @test Search.nearest_candidate_index([0.25, 0.75], 0.7) == 2
    targeted = [
        (mu=0.1, phase_lo=1, phase_hi=0),
        (mu=0.4, phase_lo=0, phase_hi=1),
        (mu=0.7, phase_lo=1, phase_hi=0),
    ]
    reference = [
        (mu=0.11, phase_lo=1, phase_hi=0),
        (mu=0.41, phase_lo=0, phase_hi=1),
    ]
    alignment = Search.align_transition_sets(targeted, reference)
    @test alignment.pairs == [(1, 1), (2, 2)]
    @test alignment.targeted_unmatched == [3]
    @test isempty(alignment.reference_unmatched)
    strict_alignment = Search.align_transition_sets(targeted, reference;
        max_distance=0.005)
    @test isempty(strict_alignment.pairs)
    @test strict_alignment.targeted_unmatched == [1, 2, 3]
    @test strict_alignment.reference_unmatched == [1, 2]
    @test_throws ArgumentError Search.candidate_seed_points(
        [0.5], 2.0, 0.1, (0.0, 1.0);
        window_factor=1.0, minimum_window=0.0, points_per_window=4)
end

@testset "Rho=3 size output manifest" begin
    mktempdir() do directory
        settings = Rho3SizeTaskTest.rho3_size_scaling_config(1500)
        @test settings[:delta_min] == 1e-5
        @test settings[:delta_max] == 1.0
        @test settings[:delta_count] == 121
        @test settings[:delta_refinement_count] == 15
        @test settings[:high_mu_seed_points] == 209
        estimates = [Rho3SizeTaskTest.rho3_size_walltime_minutes(N, settings)
            for N in (750, 1000, 1250, 1500, 1750)]
        @test issorted(estimates)
        @test all(10 .<= estimates .<= 18 * 60)
        @test Rho3SizeTaskTest.rho3_size_walltime_minutes(3000, settings) ==
            18 * 60

        make_stage(name, subdir, deltas, counts, total_points, wall_seconds;
            lower=nothing, upper=nothing, override_delta=nothing) = begin
            run_root = joinpath(directory, subdir)
            mkpath(run_root)
            CSV.write(joinpath(run_root, "point_summary.csv"), DataFrame(
                scan_role=fill("targeted", length(deltas)),
                Delta=deltas,
                n_transitions=counts,
            ))
            (
                name=name,
                result=(
                    run_root=run_root,
                    total_points=total_points,
                    wall_seconds=wall_seconds,
                ),
                lower=lower,
                upper=upper,
                override_delta=override_delta,
            )
        end
        stages = [
            make_stage("coarse", "coarse",
                [0.01, 0.02, 0.03], [2, 3, 3], 12, 4.5),
            make_stage("delta_refinement", "delta_refinement",
                [0.015, 0.02, 0.025], [4, 5, 4], 20, 6.0;
                lower=0.01, upper=0.03),
            make_stage("high_mu_refinement", "high_mu",
                [0.02, 0.020000000001], [7, 8], 30, 8.0;
                override_delta=0.02),
        ]

        Rho3SizeTaskTest.write_size_outputs(directory, stages, 1500, settings;
            status="running")

        curve = CSV.read(joinpath(directory, "transition_curve.csv"), DataFrame)
        @test curve.Delta == [0.01, 0.015, 0.02, 0.025, 0.03]
        @test curve.transitions == [2, 4, 8, 4, 3]
        manifest = CSV.read(joinpath(directory, "size_manifest.csv"), DataFrame)
        @test only(manifest.mu0_localizer_skipped)
        @test only(manifest.status) == "running"
        @test only(manifest.coarse_frontiers) == 121
        @test only(manifest.refinement_frontiers) == 15
        @test only(manifest.high_mu_frontiers) == 2
        @test only(manifest.targeted_frontiers) == 5
        @test only(manifest.total_localizer_points) == 62
    end
end

@testset "Small forward-Delta localiser run and reference diagnostics" begin
    mktempdir() do directory
        cfg = include(joinpath(@__DIR__, "..", "config", "test_partition.jl"))
        cfg[:Delta_min] = 0.02
        cfg[:Delta_max] = 0.03
        cfg[:Delta_seed_count] = 2
        cfg[:u_baseline_points] = 9
        cfg[:reference_u_baseline_points] = 21
        cfg[:reference_mu_spacing_max] = 0.1
        cfg[:reference_stride] = 1
        cfg[:seed_points_per_window] = 3
        cfg[:max_points_per_slice] = 1_000
        cfg[:max_total_points] = 8_000
        cfg[:onset_probe_budget] = 1
        cfg[:skip_mu0_localizer] = true
        cfg[:storage_mode] = :verbose
        cfg[:quiet_scan_logs] = true
        cfg[:output_root] = joinpath(directory, "runs")
        cfg[:run_root_pointer_file] = joinpath(directory, "latest_run.txt")
        cfg[:global_stop_file] = joinpath(directory, "STOP_REQUESTED")

        progress_events = Tuple{Int,Int,Float64,Int}[]
        callback = (index, count, delta, transitions) ->
            push!(progress_events, (index, count, delta, transitions))
        result = Search.run_search(cfg; progress_callback=callback)
        @test result.status == "completed"
        @test length(progress_events) == 2
        @test [event[1] for event in progress_events] == [1, 2]
        @test all(event[2] == 2 for event in progress_events)
        @test result.total_points > 0
        @test isfile(joinpath(result.run_root, "delta_zero_candidates.csv"))
        @test isfile(joinpath(result.run_root, "point_summary.csv"))
        @test isfile(joinpath(result.run_root, "transition_tracks.csv"))
        @test isfile(joinpath(result.run_root, "reference_comparison.csv"))
        @test isfile(joinpath(result.run_root, "reference_transition_matches.csv"))
        @test isfile(joinpath(result.run_root, "onset_probe_summary.csv"))
        @test isfile(joinpath(result.run_root, "run_status.txt"))

        points = CSV.read(joinpath(result.run_root, "point_summary.csv"), DataFrame)
        @test nrow(points) == 2
        @test issorted(points.Delta)
        @test all(points.n_seed_points .> 0)
        @test all(points.mu0_localizer_skipped)
        slice_dirs = readdir(joinpath(result.run_root, "slices"); join=true)
        for slice_dir in slice_dirs
            point_path = joinpath(slice_dir, "point_results.csv")
            isfile(point_path) || continue
            measured = CSV.read(point_path, DataFrame)
            @test all(Float64.(measured.u) .!= 0.0)
        end
        comparisons = CSV.read(
            joinpath(result.run_root, "reference_comparison.csv"), DataFrame)
        @test nrow(comparisons) == 2
        @test all(comparisons.reference_points .> 0)
        @test all(comparisons.targeted_to_reference_point_ratio .> 0)
        @test all(comparisons.matched_transitions .>= 0)
        probes = CSV.read(
            joinpath(result.run_root, "onset_probe_summary.csv"), DataFrame)
        @test nrow(probes) == 1
    end
end
