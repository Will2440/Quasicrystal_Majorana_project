#!/usr/bin/env julia

using CSV, DataFrames, Dates, LinearAlgebra

const BOUNDARY_DIR = normpath(joinpath(@__DIR__, ".."))
include(joinpath(BOUNDARY_DIR, "master.jl"))

const RHO_VALUES = [1.0, 2.0, 3.0, 4.0]
const DELTA_VALUES = [1.0, 0.12008371910009545, 0.010166974469077696, 0.001]
const MU_VALUES = [0.0, 1e-10]
const KAPPA_FACTORS = [100.0, 10.0, 1.0, 0.1, 0.01, 0.001]

function exact_surface_node(axis, value, label)
    any(node -> isapprox(node, value; rtol=0.0, atol=1e-14), axis) ||
        error("$label=$value is not an exact calibrated surface node")
    return true
end

function load_probe_context()
    cfg = include(joinpath(BOUNDARY_DIR, "config", "default_config.jl"))
    cfg[:kappa_mode] = :mu0_surface
    context = BoundarySearch.make_context(cfg)
    context.kappa_surface === nothing && error("The calibrated mu=0 kappa surface was not loaded")
    all(rho -> exact_surface_node(context.kappa_surface.rhos, rho, "rho"), RHO_VALUES)
    all(delta -> exact_surface_node(context.kappa_surface.deltas, delta, "Delta"), DELTA_VALUES)
    length(context.x0s) == 1 && context.x0s[1] == cfg[:N] / 2 ||
        error("Probe must use the boundary search's single chain-center x0")
    return cfg, context
end

function evaluate_probe(cfg, context, rho, delta, mu, kappa_factor)
    t1 = Float64(cfg[:t1_fixed])
    t2 = rho * t1
    surface_kappa = only(BoundarySearch.SliceSweep.kappas_for_parameters(
        cfg, rho, delta, t1; surface=context.kappa_surface))
    kappa = surface_kappa * kappa_factor
    isfinite(kappa) && kappa > 0 || error("Scaled kappa is invalid at rho=$rho, Delta=$delta")

    result = BoundarySearch.DynamicPhysics.evaluate_specloc_point(
        Int(cfg[:N]), [t1, t2], mu, delta, context.sequence, context.x0s, [kappa];
        calc_invariant=true,
        calc_lowest_evals=false,
        n_lowest_evals=Int(cfg[:n_lowest_evals]),
        kk_tol=cfg[:kk_tol],
        kk_maxiter=Int(cfg[:kk_maxiter]),
        topological_threshold=Float64(cfg[:topological_threshold]),
        topological_fraction=Float64(cfg[:topological_fraction]),
    )
    return (
        rho=rho,
        Delta=delta,
        mu=mu,
        mu_case=mu == 0.0 ? "exact_zero" : "epsilon",
        N=Int(cfg[:N]),
        x0=only(context.x0s),
        sequence_slope=context.gamma,
        sequence_phason=context.phason,
        surface_kappa=surface_kappa,
        kappa_factor=kappa_factor,
        kappa=kappa,
        phase_label=result.phase_label,
        topo_fraction=result.topo_fraction,
        invariant_mean=result.invariant_mean,
        invariant_min=result.invariant_min,
        invariant_max=result.invariant_max,
        n_samples=result.n_samples,
    )
end

function output_root()
    timestamp = Dates.format(now(), "yy-mm-dd-HH-MM-SS")
    raw_job_id = get(ENV, "SLURM_JOB_ID", "local")
    job_id = occursin(r"^\d+$", raw_job_id) ? raw_job_id : "local"
    parent = joinpath(BOUNDARY_DIR, "runs", "diag_mu0_kappa_epsilon_probe")
    mkpath(parent)
    root = joinpath(parent, "probe_$(timestamp)_$(job_id)")
    ispath(root) && error("Probe output directory already exists: $root")
    mkdir(root)
    return root
end

function write_metadata(path, cfg, context)
    open(path, "w") do io
        println(io, "Physics core: BoundarySearch.DynamicPhysics.evaluate_specloc_point")
        println(io, "N: ", cfg[:N])
        println(io, "sequence_slope: ", context.gamma)
        println(io, "sequence_phason: ", context.phason)
        println(io, "x0: ", only(context.x0s))
        println(io, "rho_values: ", RHO_VALUES)
        println(io, "Delta_values: ", DELTA_VALUES)
        println(io, "mu_values: ", MU_VALUES)
        println(io, "kappa_factors_relative_to_mu0_surface: ", KAPPA_FACTORS)
        println(io, "topological_threshold: ", cfg[:topological_threshold])
        println(io, "topological_fraction: ", cfg[:topological_fraction])
        println(io, "kappa_surface_path: ", cfg[:kappa_surface_path])
        println(io, "Each kappa is evaluated independently; there is no cross-kappa voting.")
    end
end

function main(args=ARGS)
    mode = isempty(args) ? :full : args == ["--smoke"] ? :smoke :
        error("Usage: julia optimisation_notes/mu0_kappa_epsilon_probe.jl [--smoke]")
    BLAS.set_num_threads(1)
    cfg, context = load_probe_context()

    if mode == :smoke
        rows = [evaluate_probe(cfg, context, 3.6, 0.001, mu, 1.0) for mu in MU_VALUES]
        for row in rows
            println(row)
        end
        return rows
    end

    root = output_root()
    results_path = joinpath(root, "kappa_probe_results.csv")
    write_metadata(joinpath(root, "metadata.txt"), cfg, context)
    checkpoint_rows = NamedTuple[]
    condition_count = length(RHO_VALUES) * length(DELTA_VALUES) * length(MU_VALUES)
    condition_index = 0

    for rho in RHO_VALUES, delta in DELTA_VALUES, mu in MU_VALUES
        condition_index += 1
        empty!(checkpoint_rows)
        for factor in KAPPA_FACTORS
            push!(checkpoint_rows, evaluate_probe(cfg, context, rho, delta, mu, factor))
        end
        append = isfile(results_path)
        CSV.write(results_path, DataFrame(checkpoint_rows);
            append=append, writeheader=!append)
        positive_factors = [row.kappa_factor for row in checkpoint_rows if row.phase_label == 1]
        println("Condition $condition_index/$condition_count: rho=$rho Delta=$delta mu=$mu ",
            "topological kappa factors=$positive_factors")
        flush(stdout)
    end

    println("Completed ", length(RHO_VALUES) * length(DELTA_VALUES) *
        length(MU_VALUES) * length(KAPPA_FACTORS), " evaluations.")
    println("Results: ", results_path)
    return results_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
