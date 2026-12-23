using Test, LinearAlgebra, CSV, DataFrames

include(joinpath(@__DIR__, "..", "holiday_campaign.jl"))
const HC = HolidayCampaign

@testset "mu=0 tridiagonal proxy matches dense BdG" begin
    N = 12
    sequence = [isodd(i) || i % 3 == 0 ? 1 : 2 for i in 1:N]
    for rho in (1.2, 3.0), delta in (0.13, 0.41)
        H = HC.BS.DynamicPhysics.sparse_real_bdg_hamiltonian(
            N, [1.0, rho], 0.0, delta, sequence)
        positive = filter(>(0.0), eigvals(Symmetric(Matrix(H))))
        proxy = HC.mu0_proxy(N, rho, delta, sequence)
        @test [proxy.positive_1, proxy.positive_2, proxy.positive_3] ≈ positive[1:3] atol=1e-12
        @test proxy.kappa ≈ 2positive[2] / N atol=1e-12
    end
end

@testset "grid and twelve campaign variants" begin
    @test sort(HC.spread_order(121)) == 1:121
    @test HC.spread_order(121)[1:3] == [1, 121, 61]
    @test_throws ErrorException HC.sequence_parameters("other")
    mktempdir() do root
        for ratio in ("gold", "silver"), method in ("dense", "predictive"),
            policy in ("fixed", "delta", "mu0")
            directory = HC.run_task(ratio, method, policy, root, 40;
                N=12, deltas=[0.1, 0.2], mu_spacing=1.0, workers=1)
            @test !isdir(joinpath(directory, "slices"))
            for index in 1:2
                prefix = joinpath(directory, "delta_00$index")
                @test isfile(prefix * ".done")
                summary = only(eachrow(CSV.read(prefix * "_summary.csv", DataFrame)))
                @test summary.n_baseline > 0
                @test summary.first_sample_mu > 0
                @test summary.first_sample_phase in (0, 1)
                @test summary.last_sample_phase in (0, 1)
                @test summary.kappa > 0
                @test isfile(prefix * "_transitions.csv")
                @test policy != "fixed" || summary.kappa == 1e-4
                @test policy != "delta" || summary.kappa ≈ 2summary.Delta / 12
            end
            @test HC.run_task(ratio, method, policy, root, 40;
                N=12, deltas=[0.1, 0.2], mu_spacing=1.0, workers=1) == directory
            if ratio == "gold" && method == "dense" && policy == "fixed"
                first_summary = read(joinpath(directory, "delta_001_summary.csv"), String)
                rm(joinpath(directory, "delta_002.done"))
                HC.run_task(ratio, method, policy, root, 40;
                    N=12, deltas=[0.1, 0.2], mu_spacing=1.0, workers=1)
                @test read(joinpath(directory, "delta_001_summary.csv"), String) == first_summary
                @test isfile(joinpath(directory, "delta_002.done"))
            end
            @test_throws ErrorException HC.run_task(ratio, method, policy, root, 40;
                N=12, deltas=[0.1, 0.2], mu_spacing=0.5, workers=1)
        end
        limited = joinpath(root, "limited")
        @test_throws ErrorException HC.run_task("gold", "dense", "fixed", limited, 0;
            N=12, deltas=[0.1, 0.2], mu_spacing=1.0, workers=1, output_limit=1)
        task = joinpath(limited, "gold", "dense", "fixed", "rho_00")
        @test !isfile(joinpath(task, "delta_001.done"))
        @test !any(endswith(name, ".tmp") for name in readdir(task))
    end
end
