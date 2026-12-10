using Test
using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "..", "master.jl"))

const Hybrid = HybridSearch
const Spectral = Hybrid.HybridSpectralGuide

@testset "Normal-state spectral guide" begin
    N = 16
    sequence = [isodd(index) ? 1 : 2 for index in 1:N]
    hoppings = [1.0, 1.5]
    normal = Spectral.normal_spectrum(N, hoppings, sequence)
    bdg = Hybrid.BoundarySearch.DynamicPhysics.np_create_bdg_hamiltonian(
        N, hoppings, 0.0, 0.0, sequence)
    bdg_positive = sort(filter(>(0.0), eigvals(Hermitian(bdg))))
    @test bdg_positive ≈ sort(abs.(normal)) atol=1e-12

    gaps = Spectral.label_spectral_gaps(normal, 0.6180339887498948;
        p_range=-1:2, q_max=8, tie_tolerance=1.0)
    @test length(gaps) == N - 1
    @test all(gap -> isfinite(gap.label_residual), gaps)
    @test !isempty(Spectral.labelled_mu_gaps(normal, gaps))

    seeds = Spectral.spectral_mu_seeds(normal, 2.0, 0.05, (0.0, 1.0);
        window_factor=1.0, points_per_edge=5)
    @test !isempty(seeds)
    @test issorted(seeds)
    @test all(seed -> 0.0 <= seed <= 1.0, seeds)
    seed_cfg = Dict{Symbol,Any}(
        :use_spectral_seeds => true,
        :u_range => (0.0, 1.0),
        :spectral_seed_window_factor => 1.0,
        :spectral_seed_min_window => 0.0,
        :points_per_spectral_edge => 5,
    )
    @test !isempty(Hybrid.HybridAdaptiveSearch.spectral_seed_points(
        seed_cfg, normal, 2.0, 0.05))
    seed_cfg[:use_spectral_seeds] = false
    @test isempty(Hybrid.HybridAdaptiveSearch.spectral_seed_points(
        seed_cfg, normal, 2.0, 0.05))
    @test_throws ArgumentError Spectral.spectral_mu_seeds(
        normal, 2.0, 0.05, (0.0, 1.0); points_per_edge=4)
end

@testset "q-certified exclusions require repeated labels" begin
    cfg = Dict{Symbol,Any}(
        :skip_trivial_interiors => true,
        :q_skip_min_consecutive => 3,
        :boundary_padding_min => 0.01,
        :u_range => (0.0, 1.0),
    )
    left = (u=0.2, phase_lo=1, phase_hi=0, converged=true)
    right = (u=0.8, phase_lo=0, phase_hi=1, converged=true)
    predictions = [
        (track_id=11, u=0.2, orientation=(1, 0), band_half_width=0.05, confidence=true),
        (track_id=12, u=0.8, orientation=(0, 1), band_half_width=0.05, confidence=true),
    ]
    history = Dict((11, 12) => (q=3, count=3, last_slice=4, residual=0.0))
    exclusions = Hybrid.HybridAdaptiveSearch.q_certified_exclusions(
        predictions, [left, right], [11, 12], history, cfg, (0.0, 1.0))
    @test exclusions == [(0.25, 0.75)]

    history[(11, 12)] = (q=3, count=2, last_slice=4, residual=0.0)
    @test isempty(Hybrid.HybridAdaptiveSearch.q_certified_exclusions(
        predictions, [left, right], [11, 12], history, cfg, (0.0, 1.0)))
end

@testset "Small hybrid search smoke test" begin
    mktempdir() do directory
        cfg = include(joinpath(@__DIR__, "..", "config", "test_partition.jl"))
        for (config_name, skip, seeds, baseline_points) in (
            ("n500_pilot_guided.jl", true, true, 31),
            ("n500_pilot_no_skip.jl", false, true, 31),
            ("n500_pilot_dense_reference.jl", false, false, 121),
        )
            pilot_cfg = include(joinpath(@__DIR__, "..", "config", config_name))
            @test pilot_cfg[:N] == 500
            @test pilot_cfg[:skip_trivial_interiors] == skip
            @test pilot_cfg[:use_spectral_seeds] == seeds
            @test pilot_cfg[:u_baseline_points] == baseline_points
            @test pilot_cfg[:max_rho_rows] == 4
            @test Hybrid.HybridAdaptiveSearch.validate_config(pilot_cfg) == pilot_cfg
        end
        for config_name in (
            "n500_final_diagnostic_guided.jl",
            "n500_final_diagnostic_no_skip.jl",
            "n500_final_diagnostic_dense_reference.jl",
        )
            diagnostic_cfg = include(joinpath(@__DIR__, "..", "config", config_name))
            @test diagnostic_cfg[:N] == 500
            @test diagnostic_cfg[:rho_range] == (2.099, 2.1)
            @test diagnostic_cfg[:Delta_seed_count] == 4
            @test diagnostic_cfg[:mu_baseline_spacing_max] == 0.01
            @test diagnostic_cfg[:max_total_points] == 100_000
            @test Hybrid.HybridAdaptiveSearch.validate_config(diagnostic_cfg) == diagnostic_cfg
        end
        invalid_cfg = copy(cfg)
        invalid_cfg[:max_rho_rows] = invalid_cfg[:rho_seed_count] - 1
        @test_throws ErrorException Hybrid.HybridAdaptiveSearch.validate_config(invalid_cfg)
        invalid_cfg = copy(cfg)
        invalid_cfg[:use_spectral_seeds] = "true"
        @test_throws ErrorException Hybrid.HybridAdaptiveSearch.validate_config(invalid_cfg)
        cfg[:N] = 32
        cfg[:rho_range] = (1.99, 2.01)
        cfg[:rho_seed_count] = 2
        cfg[:rho_max_step] = 1.0
        cfg[:rho_min_refinement_depth] = 0
        cfg[:rho_max_refinement_depth] = 1
        cfg[:rho_boundary_tolerance] = 0.1
        cfg[:Delta_range] = (0.2, 0.1)
        cfg[:Delta_start] = 0.2
        cfg[:Delta_max] = 0.1
        cfg[:n_Delta_slices] = 2
        cfg[:Delta_seed_count] = 2
        cfg[:delta_audit_subdivisions] = 0
        cfg[:Delta_onset_tol] = 0.02
        cfg[:delta_onset_budget] = 4
        cfg[:u_range] = (0.0, 1.0)
        cfg[:u_baseline_points] = 11
        cfg[:mu_baseline_spacing_max] = 0.2
        cfg[:transition_u_tol] = 0.02
        cfg[:max_points_per_slice] = 500
        cfg[:max_total_points] = 10_000
        cfg[:kappa_mode] = :two_delta_over_N
        cfg[:skip_trivial_interiors] = false
        cfg[:spectral_seed_window_factor] = 0.25
        cfg[:spectral_seed_min_window] = 0.001
        cfg[:points_per_spectral_edge] = 3
        cfg[:gap_label_tolerance] = 1.5 / cfg[:N]
        cfg[:n_eval_workers] = 1
        cfg[:output_root] = joinpath(directory, "runs")
        cfg[:run_root_pointer_file] = joinpath(directory, "latest_run_root.txt")
        cfg[:global_stop_file] = joinpath(directory, "STOP_REQUESTED")

        result = Hybrid.HybridAdaptiveSearch.run_search(cfg)
        @test result.status == "completed"
        @test result.total_points > 0
        @test length(result.rho_rows) >= 2
        @test isfile(joinpath(result.run_root, "point_summary.csv"))
        @test isfile(joinpath(result.run_root, "spectral_gap_labels_rho_1p99.csv"))
        @test isfile(joinpath(result.run_root, "run_status.txt"))
        @test strip(read(joinpath(directory, "latest_run_root.txt"), String)) == result.run_root

        summary = CSV.read(joinpath(result.run_root, "point_summary.csv"), DataFrame)
        @test nrow(summary) >= 4
        @test all(>=(0), summary.gap_count)
        @test all(>(0), summary.n_spectral_seed_points)
        @test maximum(summary.gap_count) > 0
        onsets = CSV.read(joinpath(result.run_root, "resolved_delta_onsets.csv"), DataFrame)
        @test nrow(onsets) > 0
        @test all(abs.(onsets.gap_count_lo .- onsets.gap_count_hi) .== 1)
        @test all((onsets.Delta_hi .- onsets.Delta_lo) .<= cfg[:Delta_onset_tol])
    end
end
