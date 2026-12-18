using Test
using CSV
using DataFrames

include(joinpath(@__DIR__, "..", "master.jl"))

const Search = ForwardDeltaSearch.ForwardDeltaSearchCore

module Rho3SizeTaskTest
include(joinpath(@__DIR__, "..", "local_diagnostics", "rho3_size_scaling",
    "run_rho3_size_task.jl"))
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
        run_root = joinpath(directory, "run")
        mkpath(run_root)
        CSV.write(joinpath(run_root, "point_summary.csv"), DataFrame(
            scan_role=["targeted", "reference", "targeted"],
            Delta=[0.02, 0.01, 0.03],
            n_transitions=[2, 1, 3],
        ))
        result = (
            run_root=run_root,
            status="completed",
            total_points=12,
            wall_seconds=4.5,
        )
        settings = Dict{Symbol,Any}(
            :delta_min => 0.01,
            :delta_max => 0.03,
            :delta_count => 3,
            :skip_mu0_localizer => true,
            :seed_points_per_window => 5,
        )

        Rho3SizeTaskTest.write_size_outputs(directory, result, 1500, settings)

        curve = CSV.read(joinpath(directory, "transition_curve.csv"), DataFrame)
        @test curve.Delta == [0.02, 0.03]
        @test curve.transitions == [2, 3]
        manifest = CSV.read(joinpath(directory, "size_manifest.csv"), DataFrame)
        @test only(manifest.mu0_localizer_skipped)
        @test only(manifest.targeted_frontiers) == 2
        @test only(manifest.total_localizer_points) == 12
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
