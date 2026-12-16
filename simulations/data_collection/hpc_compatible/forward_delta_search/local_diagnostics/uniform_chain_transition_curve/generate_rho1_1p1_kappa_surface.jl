#!/usr/bin/env julia

using CSV
using DataFrames
using LinearAlgebra

include(joinpath(@__DIR__, "run_transition_curve.jl"))

const SURFACE_RHOS = [1.0, 1.1]
const SURFACE_DELTAS = let
    deltas = collect(10.0 .^ range(-5.0, log10(0.02); length=61))
    deltas[end] = 0.02
    sort!(unique!(vcat(deltas, [0.001])))
end
const ORIGINAL_SURFACE = joinpath(FORWARD_DIR, "..", "boundary_search",
    "data", "kappa_mu0_surface_N500.csv")
const EXTENDED_SURFACE = joinpath(FORWARD_DIR, "..", "boundary_search",
    "data", "kappa_mu0_surface_N500_rho1_1p1_extended.csv")

function compute_surface_row(ctx, rho, delta)
    started = time()
    hamiltonian = BS.DynamicPhysics.sparse_real_bdg_hamiltonian(
        500, [1.0, rho], 0.0, delta, ctx.sequence)
    eigenvalues = eigvals(Symmetric(Matrix(hamiltonian)))
    positive = eigenvalues[eigenvalues .> 0.0]
    length(positive) >= 3 ||
        error("Fewer than three positive eigenvalues at rho=$rho, Delta=$delta")
    e_bulk_proxy = positive[2]
    return (
        rho=rho,
        Delta=delta,
        mu=0.0,
        N=500,
        t1=1.0,
        t2=rho,
        sequence_index=1,
        sequence_slope=ctx.gamma,
        sequence_phason=ctx.phason,
        n_positive=length(positive),
        positive_1=positive[1],
        positive_2=positive[2],
        positive_3=positive[3],
        kappa_bulk_estimate=2 * e_bulk_proxy / 500,
        kappa_delta_over_N=2 * delta / 500,
        bulk_to_delta_ratio=e_bulk_proxy / delta,
        elapsed_seconds=time() - started,
        source_run="low_delta_dense_extension",
    )
end

function main()
    cfg = make_config(@__DIR__, 500)
    ctx = BS.make_context(cfg)
    original = CSV.read(ORIGINAL_SURFACE, DataFrame)

    original_rows = filter(row ->
        row.rho in SURFACE_RHOS &&
        !(Float64(row.Delta) in SURFACE_DELTAS), original)
    new_rows = NamedTuple[]
    for rho in SURFACE_RHOS, delta in SURFACE_DELTAS
        push!(new_rows, compute_surface_row(ctx, rho, delta))
        println("Computed mu=0 kappa proxy at rho=$rho Delta=$delta")
    end

    combined = vcat(original_rows, DataFrame(new_rows))
    sort!(combined, [:rho, :Delta])
    CSV.write(EXTENDED_SURFACE, combined)

    surface = BS.KappaSurfaceLookup.load_surface(EXTENDED_SURFACE)
    for rho in SURFACE_RHOS, delta in SURFACE_DELTAS
        kappa = BS.KappaSurfaceLookup.estimate(surface, rho, delta)
        isfinite(kappa) && kappa > 0 ||
            error("Invalid extended kappa at rho=$rho, Delta=$delta")
    end
    println("Validated extended surface: $EXTENDED_SURFACE")
    println("rho range: $(first(surface.rhos)) to $(last(surface.rhos)); ",
        "Delta range: $(first(surface.deltas)) to $(last(surface.deltas)); ",
        "mesh: $(length(surface.rhos)) x $(length(surface.deltas))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
