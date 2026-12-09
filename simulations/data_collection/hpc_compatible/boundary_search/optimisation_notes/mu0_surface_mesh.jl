#!/usr/bin/env julia

using CSV, DataFrames, Dates, LinearAlgebra, SparseArrays

const BOUNDARY_DIR = normpath(joinpath(@__DIR__, ".."))
include(joinpath(BOUNDARY_DIR, "master.jl"))

function delta_mesh(context, mode)
    if mode == "base"
        return sort(unique(Float64.(context.kappa_surface.deltas)))
    elseif mode == "dense"
        dense = 10.0 .^ range(-3.0, 0.0; length=51)
        return sort(unique(vcat(Float64.(context.kappa_surface.deltas), dense)))
    end
    error("Mesh mode must be 'base' or 'dense', got '$mode'")
end

function output_root(mode, task_id, rho)
    raw_array_id = get(ENV, "SLURM_ARRAY_JOB_ID", get(ENV, "SLURM_JOB_ID", "local"))
    array_id = occursin(r"^\d+$", raw_array_id) ? raw_array_id :
        Dates.format(now(), "yy-mm-dd-HH-MM-SS")
    parent = get(ENV, "MU0_SURFACE_MESH_OUTPUT_ROOT",
        joinpath(BOUNDARY_DIR, "runs", "diag_mu0_surface_mesh"))
    root = joinpath(parent,
        "$(mode)_$(array_id)", "task_$(task_id)_rho_$(replace(string(rho), "." => "_"))")
    mkpath(root)
    return root
end

function append_row(path, row)
    exists = isfile(path)
    CSV.write(path, DataFrame([row]); append=exists, writeheader=!exists)
end

function append_rows(path, rows)
    isempty(rows) && return
    exists = isfile(path)
    CSV.write(path, DataFrame(rows); append=exists, writeheader=!exists)
end

function phase_transitions(rows, field, rho)
    transitions = NamedTuple[]
    unresolved = NamedTuple[]
    for index in 2:length(rows)
        previous = rows[index - 1]
        current = rows[index]
        lower_label = getproperty(previous, field)
        upper_label = getproperty(current, field)
        if ismissing(lower_label) || ismissing(upper_label)
            push!(unresolved, (
                rho=rho,
                Delta_lower=previous.Delta,
                phase_lower=lower_label,
                Delta_upper=current.Delta,
                phase_upper=upper_label,
                bracket_width=current.Delta - previous.Delta,
            ))
        elseif lower_label != upper_label
            push!(transitions, (
                rho=rho,
                Delta_lower=previous.Delta,
                phase_lower=lower_label,
                Delta_upper=current.Delta,
                phase_upper=upper_label,
                transition_orientation="$(lower_label)->$(upper_label)",
                bracket_width=current.Delta - previous.Delta,
            ))
        end
    end
    return transitions, unresolved
end

function transition_bracket_text(rows)
    return join([
        "$(row.Delta_lower):$(row.Delta_upper):$(row.transition_orientation)"
        for row in rows
    ], ";")
end

function evaluate_rho(cfg, context, mode, task_id)
    rho_values = Float64.(context.kappa_surface.rhos)
    1 <= task_id <= length(rho_values) ||
        error("Array task id $task_id is outside 1:$(length(rho_values))")
    rho = rho_values[task_id]
    deltas = delta_mesh(context, mode)
    t1 = Float64(cfg[:t1_fixed])
    t_n = [t1, rho * t1]
    x0 = only(context.x0s)
    position, gamma = BoundarySearch.DynamicPhysics.build_operators_block_basis(Int(cfg[:N]))
    Xdiff = sparse(Diagonal(position.diag .- x0))
    root = output_root(mode, task_id, rho)
    results_path = joinpath(root, "point_results.csv")
    rows = NamedTuple[]

    open(joinpath(root, "metadata.txt"), "w") do io
        println(io, "Mesh mode: ", mode)
        println(io, "Array task id: ", task_id)
        println(io, "rho index/value: ", task_id, " / ", rho)
        println(io, "N: ", cfg[:N])
        println(io, "mu: 0.0")
        println(io, "x0: ", x0)
        println(io, "sequence_slope: ", context.gamma)
        println(io, "sequence_phason: ", context.phason)
        println(io, "Delta points: ", length(deltas))
        println(io, "Kappa policy: exact or interpolated mu0_surface, one kappa per rho-Delta point")
        println(io, "Each point stores both dense-LAPACK inertia and the existing sparse-LDLT production classification.")
        println(io, "Dense classification is unresolved when a localizer eigenvalue is within 1e-10*max(1, ||L||inf) of zero.")
    end

    for (delta_index, delta) in enumerate(deltas)
        kappas = BoundarySearch.SliceSweep.kappas_for_parameters(
            cfg, rho, delta, t1; surface=context.kappa_surface)
        length(kappas) == 1 || error("Expected one prescribed kappa at rho=$rho, Delta=$delta")
        kappa = only(kappas)
        H = BoundarySearch.DynamicPhysics.sparse_real_bdg_hamiltonian(
            Int(cfg[:N]), t_n, 0.0, delta, context.sequence)
        localizer = H + kappa .* (gamma * Xdiff)
        eigenvalues = eigvals(Symmetric(Matrix(localizer)))
        matrix_scale = max(norm(localizer, Inf), 1.0)
        zero_tolerance = 1e-10 * matrix_scale
        positive = count(>(0.0), eigenvalues)
        negative = count(<(0.0), eigenvalues)
        dense_invariant = (positive - negative) / 2
        near_zero_count = count(value -> abs(value) <= zero_tolerance, eigenvalues)
        dense_positive = count(>(zero_tolerance), eigenvalues)
        dense_negative = count(<(-zero_tolerance), eigenvalues)
        dense_phase = near_zero_count > 0 ? missing :
            (dense_invariant > Float64(cfg[:topological_threshold]) ? 1 : 0)
        nearest = sortperm(abs.(eigenvalues))[1:min(8, length(eigenvalues))]
        result = BoundarySearch.DynamicPhysics.evaluate_specloc_point(
            Int(cfg[:N]), t_n, 0.0, delta, context.sequence, [x0], [kappa];
            calc_invariant=true,
            calc_lowest_evals=false,
            topological_threshold=Float64(cfg[:topological_threshold]),
            topological_fraction=Float64(cfg[:topological_fraction]),
        )
        row = (
            rho_index=task_id,
            rho=rho,
            Delta_index=delta_index,
            Delta=delta,
            mu=0.0,
            N=Int(cfg[:N]),
            x0=x0,
            kappa=kappa,
            dense_localizer_min_abs_eigenvalue=minimum(abs.(eigenvalues)),
            dense_near_zero_count=near_zero_count,
            dense_signature_tol_1e10=dense_positive - dense_negative,
            dense_signature=positive - negative,
            dense_invariant=dense_invariant,
            dense_phase_label=dense_phase,
            localizer_eigenvalues_nearest_zero=join(eigenvalues[nearest], ";"),
            production_phase_label=result.phase_label,
            production_invariant=result.invariant_mean,
            topo_fraction=result.topo_fraction,
            invariant_mean=result.invariant_mean,
            invariant_min=result.invariant_min,
            invariant_max=result.invariant_max,
        )
        append_row(results_path, row)
        push!(rows, row)
        println("rho=$rho Delta=$delta kappa=$kappa dense_phase=$dense_phase ",
            "production_phase=$(result.phase_label) dense_gap=$(row.dense_localizer_min_abs_eigenvalue) ",
            "($delta_index/$(length(deltas)))")
        flush(stdout)
    end

    sort!(rows; by=row -> row.Delta)
    dense_transitions, dense_unresolved = phase_transitions(rows, :dense_phase_label, rho)
    production_transitions, _ = phase_transitions(rows, :production_phase_label, rho)
    append_rows(joinpath(root, "dense_delta_phase_transitions.csv"), dense_transitions)
    append_rows(joinpath(root, "production_delta_phase_transitions.csv"), production_transitions)
    append_rows(joinpath(root, "unresolved_dense_brackets.csv"), dense_unresolved)
    append_row(joinpath(root, "rho_summary.csv"), (
        rho=rho,
        N=Int(cfg[:N]),
        n_Delta_points=length(rows),
        dense_topological_samples=count(row -> row.dense_phase_label === 1, rows),
        dense_trivial_samples=count(row -> row.dense_phase_label === 0, rows),
        dense_unresolved_samples=count(ismissing(row.dense_phase_label) for row in rows),
        dense_n_phase_transitions=length(dense_transitions),
        dense_transition_brackets=transition_bracket_text(dense_transitions),
        production_topological_samples=count(row -> row.production_phase_label === 1, rows),
        production_trivial_samples=count(row -> row.production_phase_label === 0, rows),
        production_n_phase_transitions=length(production_transitions),
        production_transition_brackets=transition_bracket_text(production_transitions),
    ))

    println("Completed rho=$rho with $(length(rows)) Delta points, ",
        "$(length(dense_transitions)) dense and $(length(production_transitions)) production transitions. Output: $root")
    return root
end

function main(args=ARGS)
    length(args) in (1, 2) ||
        error("Usage: julia optimisation_notes/mu0_surface_mesh.jl base|dense [rho_task_id]")
    mode = args[1]
    cfg = include(joinpath(BOUNDARY_DIR, "config", "default_config.jl"))
    cfg[:kappa_mode] = :mu0_surface
    context = BoundarySearch.make_context(cfg)
    context.kappa_surface === nothing && error("The calibrated mu=0 kappa surface was not loaded")
    task_id = if length(args) == 2
        parse(Int, args[2])
    elseif haskey(ENV, "SLURM_ARRAY_TASK_ID")
        parse(Int, ENV["SLURM_ARRAY_TASK_ID"])
    else
        error("Provide rho_task_id locally or run as a Slurm array task")
    end
    BLAS.set_num_threads(Int(cfg[:blas_threads]))
    return evaluate_rho(cfg, context, mode, task_id)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
