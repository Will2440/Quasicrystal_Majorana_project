#!/usr/bin/env julia

using CSV, DataFrames, Dates, LinearAlgebra

const BOUNDARY_DIR = normpath(joinpath(@__DIR__, ".."))
include(joinpath(BOUNDARY_DIR, "master.jl"))

const RHO_VALUES = [1.0, 2.0, 3.0, 4.0]
const DELTA_VALUES = [1.0, 0.12008371910009545, 0.010166974469077696, 0.001]
const EPSILON_VALUES = 10.0 .^ collect(-30:1:-10)
const MU_VALUES = vcat(0.0, EPSILON_VALUES)
const KAPPA_FACTORS = 10.0 .^ collect(2.0:-0.5:-3.0)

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
        calc_lowest_evals=true,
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
        epsilon_order=mu == 0.0 ? missing : round(Int, log10(mu)),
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
        localiser_gap_min=result.gap_min,
        localiser_gap_mean=result.gap_mean,
        localiser_gap_max=result.gap_max,
        lowest_localiser_eigenvalues=result.lowest_eigenvalues,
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
        println(io, "epsilon_orders_of_magnitude: ", collect(-30:1:-10))
        println(io, "kappa_factors_relative_to_mu0_surface: ", KAPPA_FACTORS)
        println(io, "calc_lowest_evals: true")
        println(io, "n_lowest_evals: ", cfg[:n_lowest_evals])
        println(io, "Saved eigenvalues are the lowest localizer eigenvalues nearest zero.")
        println(io, "topological_threshold: ", cfg[:topological_threshold])
        println(io, "topological_fraction: ", cfg[:topological_fraction])
        println(io, "kappa_surface_path: ", cfg[:kappa_surface_path])
        println(io, "Each kappa is evaluated independently; there is no cross-kappa voting.")
    end
end

function epsilon_success_summary(rows)
    successful_epsilons = sort(unique([
        row.mu for row in rows if row.mu > 0 && row.phase_label == 1
    ]))
    minimum_epsilon = isempty(successful_epsilons) ? missing : first(successful_epsilons)
    minimum_order = ismissing(minimum_epsilon) ? missing :
        round(Int, log10(minimum_epsilon))
    return minimum_epsilon, minimum_order, join(string.(successful_epsilons), ";")
end

function write_threshold_summaries(root, rows)
    by_kappa = NamedTuple[]
    for rho in RHO_VALUES, delta in DELTA_VALUES, factor in KAPPA_FACTORS
        point_rows = filter(row ->
            row.rho == rho && row.Delta == delta && row.kappa_factor == factor, rows)
        zero_row = only(filter(row -> row.mu == 0.0, point_rows))
        minimum_epsilon, minimum_order, successful_epsilons =
            epsilon_success_summary(point_rows)
        push!(by_kappa, (
            rho=rho,
            Delta=delta,
            kappa_factor=factor,
            surface_kappa=zero_row.surface_kappa,
            kappa=zero_row.kappa,
            exact_zero_phase_label=zero_row.phase_label,
            epsilon_success_count=count(row -> row.mu > 0 && row.phase_label == 1, point_rows),
            minimum_success_epsilon=minimum_epsilon,
            minimum_success_order10=minimum_order,
            successful_epsilons=successful_epsilons,
        ))
    end
    CSV.write(joinpath(root, "epsilon_threshold_by_kappa.csv"), DataFrame(by_kappa))

    by_rho_delta = NamedTuple[]
    for rho in RHO_VALUES, delta in DELTA_VALUES
        point_rows = filter(row -> row.rho == rho && row.Delta == delta, rows)
        zero_rows = filter(row -> row.mu == 0.0, point_rows)
        minimum_epsilon, minimum_order, _ = epsilon_success_summary(point_rows)
        surface_rows = filter(row -> row.kappa_factor == 1.0, point_rows)
        surface_epsilon, surface_order, _ = epsilon_success_summary(surface_rows)
        best_epsilon_factors = if ismissing(minimum_epsilon)
            ""
        else
            join(sort(unique([
                row.kappa_factor for row in point_rows
                if row.mu == minimum_epsilon && row.phase_label == 1
            ])), ";")
        end
        best_epsilon_kappas = if ismissing(minimum_epsilon)
            ""
        else
            join(sort(unique([
                row.kappa for row in point_rows
                if row.mu == minimum_epsilon && row.phase_label == 1
            ])), ";")
        end
        exact_zero_factors = join(sort([
            row.kappa_factor for row in zero_rows if row.phase_label == 1
        ]; rev=true), ";")
        push!(by_rho_delta, (
            rho=rho,
            Delta=delta,
            exact_zero_topological_kappa_factors=exact_zero_factors,
            minimum_success_epsilon_any_kappa=minimum_epsilon,
            minimum_success_order10_any_kappa=minimum_order,
            kappa_factors_successful_at_minimum_epsilon=best_epsilon_factors,
            kappa_values_successful_at_minimum_epsilon=best_epsilon_kappas,
            minimum_success_epsilon_at_surface_kappa=surface_epsilon,
            minimum_success_order10_at_surface_kappa=surface_order,
        ))
    end
    CSV.write(joinpath(root, "epsilon_threshold_by_rho_delta.csv"), DataFrame(by_rho_delta))
end

function main(args=ARGS)
    mode = isempty(args) ? :full : args == ["--smoke"] ? :smoke :
        error("Usage: julia optimisation_notes/mu0_kappa_epsilon_probe.jl [--smoke]")
    BLAS.set_num_threads(1)
    cfg, context = load_probe_context()

    if mode == :smoke
        smoke_mus = [0.0, first(EPSILON_VALUES), last(EPSILON_VALUES)]
        rows = [evaluate_probe(cfg, context, 3.6, 0.001, mu, 1.0) for mu in smoke_mus]
        for row in rows
            println(row)
        end
        return rows
    end

    root = output_root()
    results_path = joinpath(root, "kappa_epsilon_results.csv")
    write_metadata(joinpath(root, "metadata.txt"), cfg, context)
    checkpoint_rows = NamedTuple[]
    all_rows = NamedTuple[]
    condition_count = length(RHO_VALUES) * length(DELTA_VALUES) * length(MU_VALUES)
    condition_index = 0

    for rho in RHO_VALUES, delta in DELTA_VALUES, mu in MU_VALUES
        condition_index += 1
        empty!(checkpoint_rows)
        for factor in KAPPA_FACTORS
            row = evaluate_probe(cfg, context, rho, delta, mu, factor)
            push!(checkpoint_rows, row)
            push!(all_rows, row)
        end
        append = isfile(results_path)
        CSV.write(results_path, DataFrame(checkpoint_rows);
            append=append, writeheader=!append)
        positive_rows = filter(row -> row.phase_label == 1, checkpoint_rows)
        positive_factors = [row.kappa_factor for row in positive_rows]
        positive_kappas = [row.kappa for row in positive_rows]
        println("Condition $condition_index/$condition_count: rho=$rho Delta=$delta mu=$mu ",
            "topological kappa factors=$positive_factors kappa values=$positive_kappas")
        flush(stdout)
    end

    write_threshold_summaries(root, all_rows)
    println("Completed ", length(RHO_VALUES) * length(DELTA_VALUES) *
        length(MU_VALUES) * length(KAPPA_FACTORS), " evaluations.")
    println("Detailed results: ", results_path)
    println("Threshold summaries: ", joinpath(root, "epsilon_threshold_by_kappa.csv"),
        " and ", joinpath(root, "epsilon_threshold_by_rho_delta.csv"))
    return results_path
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
