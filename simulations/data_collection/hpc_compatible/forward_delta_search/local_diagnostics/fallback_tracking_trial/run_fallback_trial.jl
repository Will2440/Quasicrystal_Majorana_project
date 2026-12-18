#!/usr/bin/env julia

using CSV
using DataFrames
using Dates
using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "..", "uniform_chain_transition_curve",
    "run_transition_curve.jl"))

const TRIAL_CONFIG_PATH = joinpath(
    FORWARD_DIR, "config", "fallback_tracking_trial.jl")
const TRIAL_CONFIG = include(TRIAL_CONFIG_PATH)

function trial_context()
    N = Int(TRIAL_CONFIG[:N])
    N > 0 && iseven(N) || error("Configured N must be a positive even integer")
    env_n = parse(Int, get(ENV, "FDS_SYSTEM_SIZE", string(N)))
    N == env_n || error("FDS_SYSTEM_SIZE=$env_n does not match configured N=$N")
    rho_values = Float64.(TRIAL_CONFIG[:rho_values])
    length(rho_values) >= 2 && all(diff(rho_values) .> 0) ||
        error("rho_values must contain at least two increasing values")
    all(rho -> 1.0 <= rho <= 3.0, rho_values) ||
        error("Every rho must be in [1.0, 3.0]")
    all(isapprox.(diff(rho_values), diff(rho_values)[1]; rtol=1e-12, atol=1e-12)) ||
        error("rho_values must be evenly spaced")
    return N, rho_values
end

function make_physics_context(N)
    boundary_dir = normpath(joinpath(FORWARD_DIR, "..", "boundary_search"))
    cfg = include(joinpath(boundary_dir, "config", "default_config.jl"))
    merge!(cfg, Dict{Symbol,Any}(
        :N => N,
        :rho => 1.5,
        :sweep_parameter => :rho,
        :sweep_mode => :vary_t2,
        :t1_fixed => 1.0,
        :t2_fixed => 1.5,
        :x0_count => Int(TRIAL_CONFIG[:x0_count]),
        :kappa_mode => :two_delta_over_N,
    ))
    return BS.make_context(cfg)
end

function rho_tag(rho)
    return replace(string(rho), "." => "p")
end

function summarize_events(rows)
    isempty(rows) && return DataFrame()
    events = DataFrame(rows)
    summary_rows = NamedTuple[]
    for group in groupby(events, [:rho, :Delta])
        methods = String.(group.inertia_method)
        residuals = Float64[
            value for value in group.reconstruction_residual if !ismissing(value)]
        dense_minima = Float64[
            value for value in group.dense_minimum_abs_eigenvalue
            if !ismissing(value)]
        push!(summary_rows, (
            N=Int(only(unique(group.N))),
            rho=Float64(only(unique(group.rho))),
            Delta=Float64(only(unique(group.Delta))),
            kappa=Float64(only(unique(group.kappa))),
            localizer_count=nrow(group),
            unshifted_ldlt_count=count(==("ldlt_unshifted"), methods),
            shifted_ldlt_count=count(==("ldlt_shifted"), methods),
            dense_residual_fallback_count=
                count(==("dense_residual_fallback"), methods),
            dense_retry_exhaustion_fallback_count=
                count(==("dense_retry_exhaustion_fallback"), methods),
            fallback_fraction=count(group.used_dense_fallback) / nrow(group),
            max_reconstruction_residual=isempty(residuals) ?
                missing : maximum(residuals),
            minimum_dense_abs_eigenvalue=isempty(dense_minima) ?
                missing : minimum(dense_minima),
            max_dense_near_zero_count=maximum(
                Int[value for value in group.dense_near_zero_count
                    if !ismissing(value)]; init=0),
            max_retry_count=maximum(Int.(group.retry_count)),
        ))
    end
    result = DataFrame(summary_rows)
    sort!(result, [:rho, :Delta])
    return result
end

function diagnostic_rows_for_rho(N, rho, context, deltas, us, x0s)
    physics = BS.DynamicPhysics
    position, gamma = physics.build_operators_block_basis(N)
    position_terms = [
        gamma * sparse(Diagonal(position.diag .- x0)) for x0 in x0s
    ]
    mu_critical = BS.DynamicBandwidth.mu_critical_estimate(
        context.gamma, 1.0, rho)
    rows = NamedTuple[]

    for delta in deltas
        kappa = 2.0 * delta / N
        for u in us
            mu = u * mu_critical
            hamiltonian = physics.sparse_real_bdg_hamiltonian(
                N, [1.0, rho], mu, delta, context.sequence)
            for (x0_index, x0) in enumerate(x0s)
                localizer = hamiltonian + kappa .* position_terms[x0_index]
                result = physics.np_calc_specloc_signature_sparse_ldlt_diagnostic(
                    localizer)
                push!(rows, (
                    N=N,
                    rho=rho,
                    Delta=delta,
                    u=u,
                    mu=mu,
                    mu_critical=mu_critical,
                    x0_index=x0_index,
                    x0=x0,
                    kappa=kappa,
                    inertia_method=result.method,
                    used_dense_fallback=result.used_dense_fallback,
                    signature=result.signature,
                    shift=result.shift,
                    attempt_count=result.attempt_count,
                    retry_count=result.retry_count,
                    last_retry_error=result.last_retry_error,
                    minimum_abs_pivot=result.minimum_abs_pivot,
                    pivot_scale=result.pivot_scale,
                    reconstruction_residual=result.reconstruction_residual,
                    dense_minimum_abs_eigenvalue=
                        result.dense_minimum_abs_eigenvalue,
                    dense_zero_threshold=result.dense_zero_threshold,
                    dense_near_zero_count=result.dense_near_zero_count,
                ))
            end
        end
    end
    return rows
end

function write_manifest(campaign_root, N, rho_values, deltas, us, x0s,
                        completed_rhos, status, started)
    CSV.write(joinpath(campaign_root, "fallback_trial_manifest.csv"),
        DataFrame([(
            N=N,
            rho_values=join(rho_values, ";"),
            completed_rhos=join(completed_rhos, ";"),
            status=status,
            delta_min=first(deltas),
            delta_max=last(deltas),
            delta_count=length(deltas),
            u_min=first(us),
            u_max=last(us),
            u_count=length(us),
            x0_values=join(x0s, ";"),
            kappa_mode="two_delta_over_N",
            localizers_per_complete_campaign=
                length(rho_values) * length(deltas) * length(us) * length(x0s),
            elapsed_seconds=time() - started,
            julia_threads=Threads.nthreads(),
            blas_threads=BLAS.get_num_threads(),
        )]))
end

function main(args=ARGS)
    N, rho_values = trial_context()
    settings = TRIAL_CONFIG
    deltas = exp.(range(log(Float64(settings[:delta_min])),
        log(Float64(settings[:delta_max])); length=Int(settings[:delta_count])))
    deltas[1], deltas[end] = settings[:delta_min], settings[:delta_max]
    u_range = (0.0, 1.2)
    us = collect(range(u_range[1], u_range[2];
        length=Int(settings[:u_points])))
    context = make_physics_context(N)
    x0s = context.x0s
    estimated_localizers =
        length(rho_values) * length(deltas) * length(us) * length(x0s)

    if "--validate-only" in args
        println("Validated fallback diagnostic trial")
        println("N=$N, rho=$(first(rho_values)):$(rho_values[2]-rho_values[1]):$(last(rho_values))")
        println("Delta range: $(first(deltas)) to $(last(deltas)) ($(length(deltas)) log points)")
        println("u range: $(first(us)) to $(last(us)) ($(length(us)) points)")
        x0_text = join(x0s, ", ")
        println("x0 centers: $x0_text")
        println("kappa=2Delta/N; localizer evaluations=$estimated_localizers")
        return nothing
    end

    campaign_value = get(ENV, "FDS_CAMPAIGN_ROOT", "")
    isempty(campaign_value) && error("FDS_CAMPAIGN_ROOT must be set")
    campaign_root = abspath(campaign_value)
    isdir(campaign_root) ||
        error("FDS_CAMPAIGN_ROOT must name an existing campaign directory")

    started = time()
    all_rows = NamedTuple[]
    completed_rhos = Float64[]
    for rho in rho_values
        rho_started = time()
        rho_rows = diagnostic_rows_for_rho(
            N, rho, context, deltas, us, x0s)
        append!(all_rows, rho_rows)
        append!(completed_rhos, [rho])
        CSV.write(joinpath(campaign_root,
            "fallback_diagnostics_rho_$(rho_tag(rho)).csv"),
            DataFrame(rho_rows))
        CSV.write(joinpath(campaign_root, "fallback_diagnostics.csv"),
            DataFrame(all_rows))
        CSV.write(joinpath(campaign_root, "fallback_summary_by_rho_delta.csv"),
            summarize_events(all_rows))
        write_manifest(campaign_root, N, rho_values, deltas, us, x0s,
            completed_rhos, "in_progress", started)
        println("Completed rho=$rho: $(length(rho_rows)) localizers, " *
            "$(round(time() - rho_started; digits=1)) s")
        flush(stdout)
    end

    write_manifest(campaign_root, N, rho_values, deltas, us, x0s,
        completed_rhos, "completed", started)
    println("Fallback diagnostic trial complete: $campaign_root")
    return campaign_root
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
