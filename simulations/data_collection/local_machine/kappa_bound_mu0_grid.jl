using Dates
using LinearAlgebra
using Printf

const BOUNDARY_DIR = joinpath(@__DIR__, "..", "hpc_compatible", "boundary_search")
const SEQUENCE_PATH = joinpath(
    BOUNDARY_DIR,
    "..",
    "serial_batch",
    "batch_params",
    "sequences",
    "literal",
    "slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1).bson",
)

include(joinpath(BOUNDARY_DIR, "core", "sequences.jl"))
include(joinpath(BOUNDARY_DIR, "core", "physics.jl"))
include(joinpath(BOUNDARY_DIR, "core", "slice_search.jl"))
using .DynamicSequences
using .DynamicPhysics
using .SliceSearch

const N = 500
const MU = 0.0
const T1 = 1.0
const RHO_VALUES = collect(1.0:0.05:4.0)
const DELTA_VALUES = SliceSearch.build_delta_grid(1.0, 0.001, 11, :exponential; concentration=4.0)
const TARGET_SLOPE = 2 / (1 + sqrt(5))
const TARGET_PHASON = TARGET_SLOPE

function selected_delta_values()
    delta_override = strip(get(ENV, "KAPPA_GRID_DELTA_ONLY", ""))
    isempty(delta_override) && return DELTA_VALUES
    delta = parse(Float64, delta_override)
    isfinite(delta) && delta > 0 || error("KAPPA_GRID_DELTA_ONLY must be finite and positive")
    return [delta]
end

function main()
    blas_threads = parse(Int, get(ENV, "KAPPA_BLAS_THREADS", "1"))
    1 <= blas_threads <= 10 || error("KAPPA_BLAS_THREADS must be between 1 and 10")
    BLAS.set_num_threads(blas_threads)
    delta_values = selected_delta_values()
    points = [(rho, delta) for rho in RHO_VALUES for delta in delta_values]
    samples = Vector{NamedTuple}(undef, length(points))

    isfile(SEQUENCE_PATH) || error("Sequence BSON not found: $SEQUENCE_PATH")
    sequences, phis, phasons = DynamicSequences.load_sequences_from_bson(SEQUENCE_PATH)
    sequence_index, sequence, selected_slope, selected_phason =
        DynamicSequences.select_sequence(
            sequences,
            phis,
            phasons;
            target_slope=TARGET_SLOPE,
            slope_tolerance=0.001,
            target_phason=TARGET_PHASON,
            phason_tolerance=1e-4,
            selection_mode=:closest,
        )
    length(sequence) >= N || error("Selected sequence is shorter than N=$N")

    timestamp = Dates.format(now(), "yyyy-mm-dd-HH-MM-SS")
    output_dir = joinpath(@__DIR__, "results", "kappa_bound_mu0_$timestamp")
    mkpath(output_dir)
    csv_path = joinpath(output_dir, "samples.csv")
    metadata_path = joinpath(output_dir, "metadata.txt")

    open(metadata_path, "w") do io
        println(io, "Method: dense eigenspectrum of the real symmetric BdG Hamiltonian.")
        println(io, "E_bulk proxy: second-lowest strictly positive eigenvalue at mu=0.")
        println(io, "kappa_bound_estimate = 2 * E_bulk_proxy / N.")
        println(io, "N=$N, mu=$MU, t1=$T1, BLAS threads=$blas_threads")
        println(io, "Julia threads=$(Threads.nthreads())")
        println(io, "Sequence BSON: $SEQUENCE_PATH")
        println(io, "Selected sequence index=$sequence_index, slope=$selected_slope, phason=$selected_phason")
        scope = isempty(strip(get(ENV, "KAPPA_GRID_DELTA_ONLY", ""))) ?
            "full configured base rho-Delta mesh" : "single Delta slice from KAPPA_GRID_DELTA_ONLY"
        println(io, "Grid scope: $scope; adaptive onset slices are not included.")
        println(io, "rho values: $(join(RHO_VALUES, ", "))")
        println(io, "Delta values: $(join(delta_values, ", "))")
    end

    println("Computing $(length(points)) points with $(Threads.nthreads()) Julia threads and $blas_threads BLAS thread(s)")
    Threads.@threads for index in eachindex(points)
        rho, delta = points[index]
        started = time()
        hamiltonian = DynamicPhysics.np_create_bdg_hamiltonian(
            N,
            [T1, rho],
            MU,
            delta,
            sequence,
        )
        real_hamiltonian = Matrix{Float64}(real.(hamiltonian))
        isapprox(real_hamiltonian, transpose(real_hamiltonian); atol=1e-12, rtol=0.0) ||
            error("BdG Hamiltonian is not symmetric at rho=$rho, Delta=$delta")

        eigenvalues = eigvals(Symmetric(real_hamiltonian))
        positive = eigenvalues[eigenvalues .> 0.0]
        length(positive) >= 3 ||
            error("Fewer than three positive eigenvalues at rho=$rho, Delta=$delta")

        e_bulk_proxy = positive[2]
        samples[index] = (
            rho=rho,
            Delta=delta,
            mu=MU,
            N=N,
            t1=T1,
            t2=rho,
            sequence_index=sequence_index,
            sequence_slope=selected_slope,
            sequence_phason=selected_phason,
            n_positive=length(positive),
            positive_1=positive[1],
            positive_2=positive[2],
            positive_3=positive[3],
            kappa_bulk_estimate=2 * e_bulk_proxy / N,
            kappa_delta_over_N=2 * delta / N,
            bulk_to_delta_ratio=e_bulk_proxy / delta,
            elapsed_seconds=time() - started,
        )
    end

    open(csv_path, "w") do io
        println(io, "rho,Delta,mu,N,t1,t2,sequence_index,sequence_slope,sequence_phason,n_positive,positive_1,positive_2,positive_3,kappa_bulk_estimate,kappa_delta_over_N,bulk_to_delta_ratio,elapsed_seconds")
        for sample in samples
            @printf(
                io,
                "%.17g,%.17g,%.17g,%d,%.17g,%.17g,%d,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.6f\n",
                sample.rho,
                sample.Delta,
                sample.mu,
                sample.N,
                sample.t1,
                sample.t2,
                sample.sequence_index,
                sample.sequence_slope,
                sample.sequence_phason,
                sample.n_positive,
                sample.positive_1,
                sample.positive_2,
                sample.positive_3,
                sample.kappa_bulk_estimate,
                sample.kappa_delta_over_N,
                sample.bulk_to_delta_ratio,
                sample.elapsed_seconds,
            )
        end
    end

    println("Saved samples: $csv_path")
    println("Saved metadata: $metadata_path")
end

main()
