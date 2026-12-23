#!/usr/bin/env julia

module HolidayCampaign

using CSV, DataFrames, LinearAlgebra, Printf, SHA

include(joinpath(@__DIR__, "master.jl"))
const BS = ForwardDeltaSearch.BoundarySearch
const FDS = ForwardDeltaSearch.ForwardDeltaSearchCore
const BOUNDARY = ForwardDeltaSearch.BOUNDARY_SEARCH_DIR
const SEQUENCES = normpath(joinpath(@__DIR__, "..", "serial_batch",
    "batch_params", "sequences", "literal"))
const N_DEFAULT = 10_000
const DELTAS = collect(10.0 .^ range(-3.0, 0.0; length=121))
const MU_SPACING = 2.5e-5
const TASK_OUTPUT_LIMIT = 512 * 1024^2

function sequence_parameters(ratio)
    if ratio == "gold"
        return (file="slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1).bson",
            slope=(sqrt(5) - 1) / 2)
    elseif ratio == "silver"
        return (file="slopes_N10000_literal_0.41421_phason_0.41421-1-0.41421_mapto(2, 1).bson",
            slope=sqrt(2) - 1)
    end
    error("ratio must be gold or silver")
end

function config(N, rho, ratio; mu_spacing=MU_SPACING, workers=12)
    seq = sequence_parameters(ratio)
    cfg = include(joinpath(BOUNDARY, "config", "default_config.jl"))
    merge!(cfg, Dict{Symbol,Any}(
        :N => N, :rho => rho, :t1_fixed => 1.0, :t2_fixed => rho,
        :sequence_bson_path => joinpath(SEQUENCES, seq.file),
        :target_slope => seq.slope, :target_phason => seq.slope,
        :sequence_selection_mode => :first,
        :sweep_parameter => :Delta, :sweep_mode => :vary_t2,
        :Delta => 0.001, :Delta_start => 1.0, :Delta_max => 0.001,
        :n_Delta_slices => 2, :Delta_spacing_mode => :linear,
        :u_range => (0.0, 1.2),
        :kappa_mode => :fixed, :kappa_fixed => 1e-4,
        :x0_count => 3, :topological_fraction => 1.0,
        :skip_mu0_localizer => true, :calc_invariant => true,
        :calc_lowest_evals => false, :save_point_data => false,
        :storage_mode => :compact, :u_baseline_points => 101,
        :mu_baseline_spacing_max => mu_spacing,
        :u_refine_points_per_prediction => 0,
        :transition_u_tol => 1e-7, :transition_max_refine_iters => 40,
        :skip_trivial_interiors => false, :audit_points_per_interval => 0,
        :max_points_per_slice => 2_000_000,
        :max_total_points => 1_000_000_000,
        :n_eval_workers => workers, :blas_threads => 2,
        :progress_log_every_points => 20_000,
    ))
    return cfg
end

# At mu=0 an orthogonal chiral transform splits the BdG matrix into two
# symmetric tridiagonal chains. Only eigenvalues nearest zero are needed.
function mu0_proxy(N, rho, delta, sequence)
    iseven(N) && N >= 8 || error("mu0 proxy requires even N >= 8")
    length(sequence) >= N - 1 || error("sequence is too short")
    hopping = Float64[sequence[i] == 1 ? 1.0 : rho for i in 1:N-1]
    all(x -> x in (1, 2), @view sequence[1:N-1]) ||
        error("sequence contains invalid hopping indices")
    diag = zeros(N)
    positive = Float64[]
    for sign in (-1.0, 1.0)
        offdiag = [-hopping[i] + sign * (isodd(i) ? delta : -delta)
            for i in 1:N-1]
        matrix = SymTridiagonal(diag, offdiag)
        vals = eigvals(matrix, (N ÷ 2 + 1):min(N, N ÷ 2 + 8))
        append!(positive, filter(>(0.0), vals))
    end
    sort!(positive)
    length(positive) >= 3 || error("Fewer than three positive mu=0 eigenvalues")
    proxy = positive[2] < BS.KappaSurfaceLookup.NEAR_ZERO_THRESHOLD ?
        positive[3] : positive[2]
    proxy >= BS.KappaSurfaceLookup.NEAR_ZERO_THRESHOLD ||
        error("No reliable mu=0 bulk proxy at rho=$rho Delta=$delta")
    return (positive_1=positive[1], positive_2=positive[2],
        positive_3=positive[3], energy=proxy, kappa=2 * proxy / N)
end

function spread_order(n)
    n >= 2 || error("At least two Delta values are required")
    order = [1, n]
    queue = [(1, n)]
    while !isempty(queue)
        lo, hi = popfirst!(queue)
        hi - lo <= 1 && continue
        mid = (lo + hi) ÷ 2
        push!(order, mid)
        push!(queue, (lo, mid), (mid, hi))
    end
    return order
end

function atomic_csv(path, table)
    temporary = path * ".tmp"
    CSV.write(temporary, table)
    mv(temporary, path; force=true)
end

function source_fingerprint()
    files = [@__FILE__, joinpath(@__DIR__, "master.jl"),
        joinpath(BOUNDARY, "master.jl"), joinpath(BOUNDARY, "Project.toml"),
        joinpath(BOUNDARY, "Manifest.toml")]
    for dir in (joinpath(BOUNDARY, "core"),
                joinpath(ForwardDeltaSearch.HYBRID_SEARCH_DIR, "core"),
                joinpath(@__DIR__, "core"))
        append!(files, filter(path -> endswith(path, ".jl"), readdir(dir; join=true)))
    end
    hashes = [basename(path) * ":" * bytes2hex(sha256(read(path)))
        for path in sort(files)]
    return bytes2hex(sha256(join(hashes, "\n")))
end

function run_task(ratio, method, policy, root, index;
                  N=N_DEFAULT, deltas=DELTAS, mu_spacing=MU_SPACING,
                  workers=12, output_limit=TASK_OUTPUT_LIMIT, validate_only=false)
    method in ("dense", "predictive") || error("method must be dense or predictive")
    policy in ("fixed", "delta", "mu0") || error("policy must be fixed, delta or mu0")
    0 <= index <= 40 || error("rho task index must be in 0:40")
    output_limit > 0 || error("output_limit must be positive")
    rho = 1.0 + index * 0.05
    cfg = config(N, rho, ratio; mu_spacing=mu_spacing, workers=workers)
    BS.validate_config(cfg)
    ctx = BS.make_context(cfg)
    seq = sequence_parameters(ratio)
    isapprox(ctx.gamma, seq.slope; atol=1e-10, rtol=0) ||
        error("Incorrect sequence slope")
    isapprox(ctx.phason, seq.slope; atol=1e-10, rtol=0) ||
        error("Incorrect sequence phason")
    all(x -> isfinite(x) && x > 0, deltas) || error("Invalid Delta grid")
    length(unique(deltas)) == length(deltas) || error("Duplicate Delta values")
    order = spread_order(length(deltas))
    if validate_only
        critical = ctx.fixed_mu_critical
        points = BS.BoundaryCoverage.baseline_point_count(
            cfg[:u_range], cfg[:u_baseline_points], critical, mu_spacing)
        println("$ratio $method $policy: N=$N rho=$rho Delta=$(length(deltas)), ",
            "baseline=$points/frontier, workers=$workers BLAS=$(cfg[:blas_threads])")
        return nothing
    end

    BLAS.set_num_threads(Int(cfg[:blas_threads]))
    task_root = joinpath(root, ratio, method, policy, @sprintf("rho_%02d", index))
    mkpath(task_root)
    config_text = join(["$key=$(repr(cfg[key]))" for key in
        sort!(collect(keys(cfg)); by=string)], "\n")
    provenance = DataFrame([(
        ratio=ratio, method=method, policy=policy, N=N, rho=rho,
        sequence_file=cfg[:sequence_bson_path], slope=ctx.gamma,
        phason=ctx.phason, mu_spacing=mu_spacing, delta_count=length(deltas),
        output_limit=output_limit,
        delta_min=minimum(deltas), delta_max=maximum(deltas),
        delta_grid_sha256=bytes2hex(sha256(join(repr.(deltas), ","))),
        sequence_sha256=bytes2hex(sha256(read(cfg[:sequence_bson_path]))),
        config_sha256=bytes2hex(sha256(config_text)),
        source_sha256=source_fingerprint(),
        julia_threads=Threads.nthreads(), workers=workers,
        blas_threads=BLAS.get_num_threads(), x0_count=cfg[:x0_count],
        skip_mu0_localizer=cfg[:skip_mu0_localizer],
    )])
    provenance_path = joinpath(task_root, "provenance.csv")
    if isfile(provenance_path)
        old = CSV.read(provenance_path, DataFrame)
        isequal(old, provenance) || error("Existing task provenance differs; refusing to resume")
    else
        atomic_csv(provenance_path, provenance)
    end
    all_complete = all(i -> begin
        prefix = joinpath(task_root, @sprintf("delta_%03d", i))
        isfile(prefix * ".done") && isfile(prefix * "_summary.csv") &&
            isfile(prefix * "_transitions.csv")
    end, eachindex(deltas))
    all_complete && return task_root
    eig = method == "predictive" ?
        ForwardDeltaSearch.HybridSpectralGuide.normal_spectrum(
            N, [1.0, rho], ctx.sequence) : Float64[]
    stored_bytes = sum(filesize(joinpath(task_root, name)) for name in readdir(task_root)
        if endswith(name, ".csv"); init=0)
    total, storage = Ref(0), Ref(0.0)
    for i in order
        delta = Float64(deltas[i])
        prefix = joinpath(task_root, @sprintf("delta_%03d", i))
        done = prefix * ".done"
        if isfile(done)
            isfile(prefix * "_summary.csv") && isfile(prefix * "_transitions.csv") ||
                error("Completed frontier is missing output: $prefix")
            continue
        end
        proxy = policy == "mu0" ? mu0_proxy(N, rho, delta, ctx.sequence) : nothing
        kappa = policy == "fixed" ? 1e-4 :
            policy == "delta" ? 2 * delta / N : proxy.kappa
        cfg[:kappa_fixed] = kappa
        seeds = method == "predictive" ? FDS.candidate_seed_points(
            eig, ctx.fixed_mu_critical, delta, cfg[:u_range];
            window_factor=2.0, minimum_window=1e-5,
            points_per_window=9) : Float64[]
        result = BS.scan_slice(delta, i, cfg, ctx, NamedTuple[],
            Tuple{Float64,Float64}[], total, storage,
            [joinpath(root, "STOP_REQUESTED")], task_root;
            kind=method, progress_context="rho=$rho Delta=$delta",
            spectral_seed_points=seeds)
        summary = DataFrame([(
            index=i, rho=rho, Delta=delta, kappa=kappa,
            gap_count=result.gap_count, n_transitions=length(result.transitions),
            n_points=result.n_points, n_baseline=result.n_baseline,
            first_sample_mu=result.first_sample_mu,
            first_sample_phase=result.first_sample_phase,
            last_sample_mu=result.last_sample_mu,
            last_sample_phase=result.last_sample_phase,
            n_seed_points=result.n_spectral_seed_points,
            wall_seconds=result.wall_seconds,
            positive_1=proxy === nothing ? missing : proxy.positive_1,
            positive_2=proxy === nothing ? missing : proxy.positive_2,
            positive_3=proxy === nothing ? missing : proxy.positive_3,
            proxy_energy=proxy === nothing ? missing : proxy.energy,
        )])
        boundaries = isempty(result.transitions) ?
            DataFrame(mu=Float64[], mu_lo=Float64[], mu_hi=Float64[],
                phase_lo=Int[], phase_hi=Int[], converged=Bool[]) :
            select(DataFrame(result.transitions),
                [:mu, :mu_lo, :mu_hi, :phase_lo, :phase_hi, :converged])
        summary_path, transitions_path = prefix * "_summary.csv", prefix * "_transitions.csv"
        previous_bytes = sum(isfile(path) ? filesize(path) : 0
            for path in (summary_path, transitions_path))
        summary_tmp, transitions_tmp = summary_path * ".tmp", transitions_path * ".tmp"
        CSV.write(summary_tmp, summary)
        CSV.write(transitions_tmp, boundaries)
        next_bytes = stored_bytes + filesize(summary_tmp) + filesize(transitions_tmp) - previous_bytes
        if next_bytes > output_limit
            rm(summary_tmp)
            rm(transitions_tmp)
            error("Per-task output limit exceeded at $prefix; frontier is not marked complete")
        end
        mv(summary_tmp, summary_path; force=true)
        mv(transitions_tmp, transitions_path; force=true)
        stored_bytes = next_bytes
        open(done * ".tmp", "w") do io
            println(io, "completed")
        end
        mv(done * ".tmp", done; force=true)
        println("Completed $ratio $method $policy rho=$rho Delta=$delta")
        flush(stdout)
    end
    return task_root
end

function main(args=ARGS)
    if args == ["--preflight"]
        for ratio in ("gold", "silver"), index in (0, 40)
            for method in ("dense", "predictive"), policy in ("fixed", "delta", "mu0")
                run_task(ratio, method, policy, ".", index; validate_only=true)
            end
            rho = 1.0 + index * 0.05
            cfg = config(N_DEFAULT, rho, ratio)
            ctx = BS.make_context(cfg)
            for delta in (0.001, sqrt(0.001), 1.0)
                proxy = mu0_proxy(N_DEFAULT, rho, delta, ctx.sequence)
                println("mu0 preflight: $ratio rho=$rho Delta=$delta kappa=$(proxy.kappa)")
            end
        end
        println("Preflight passed; no simulations submitted.")
        return nothing
    end
    length(args) in (4, 5) ||
        error("Usage: holiday_campaign.jl --preflight OR gold|silver dense|predictive fixed|delta|mu0 ROOT [--validate-only]")
    length(args) == 4 || args[5] == "--validate-only" || error("Unknown option $(args[5])")
    haskey(ENV, "SLURM_ARRAY_TASK_ID") || error("SLURM_ARRAY_TASK_ID is required")
    return run_task(args[1], args[2], args[3], abspath(args[4]),
        parse(Int, ENV["SLURM_ARRAY_TASK_ID"]); validate_only=length(args) == 5)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    HolidayCampaign.main()
end
