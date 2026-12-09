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
using .DynamicSequences
using .DynamicPhysics

const N = 500
const MU = 0.0
const T1 = 1.0
const RHO_VALUES = [1.0, 2.0, 3.0, 3.4, 3.6, 3.8, 4.0]
const DELTA_VALUES = sort!(
    unique(vcat(10.0 .^ range(0.0, -3.0; length=5), 0.02, 0.0005));
    rev=true,
)
const TARGET_SLOPE = 2 / (1 + sqrt(5))
const TARGET_PHASON = TARGET_SLOPE

function main()
    blas_threads = parse(Int, get(ENV, "KAPPA_BLAS_THREADS", "10"))
    1 <= blas_threads <= 10 || error("KAPPA_BLAS_THREADS must be between 1 and 10")
    BLAS.set_num_threads(blas_threads)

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
        println(io, "Sequence BSON: $SEQUENCE_PATH")
        println(io, "Selected sequence index=$sequence_index, slope=$selected_slope, phason=$selected_phason")
        println(io, "rho values: $(join(RHO_VALUES, ", "))")
        println(io, "Delta values: $(join(DELTA_VALUES, ", "))")
    end

    open(csv_path, "w") do io
        println(io, "rho,Delta,mu,N,t1,t2,sequence_index,sequence_slope,sequence_phason,n_positive,positive_1,positive_2,positive_3,kappa_bulk_estimate,kappa_delta_over_N,bulk_to_delta_ratio,elapsed_seconds")
        for rho in RHO_VALUES
            t_n = [T1, rho]
            for delta in DELTA_VALUES
                started = time()
                hamiltonian = DynamicPhysics.np_create_bdg_hamiltonian(
                    N,
                    t_n,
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
                kappa_bulk = 2 * e_bulk_proxy / N
                kappa_delta = 2 * delta / N
                elapsed = time() - started

                @printf(
                    io,
                    "%.17g,%.17g,%.17g,%d,%.17g,%.17g,%d,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.6f\n",
                    rho,
                    delta,
                    MU,
                    N,
                    T1,
                    rho,
                    sequence_index,
                    selected_slope,
                    selected_phason,
                    length(positive),
                    positive[1],
                    positive[2],
                    positive[3],
                    kappa_bulk,
                    kappa_delta,
                    e_bulk_proxy / delta,
                    elapsed,
                )
                flush(io)
                @printf(
                    "rho=%.3g Delta=%.6g E_bulk~%.8g kappa_bound~%.8g (%.2fs)\n",
                    rho,
                    delta,
                    e_bulk_proxy,
                    kappa_bulk,
                    elapsed,
                )
            end
        end
    end

    println("Saved samples: $csv_path")
    println("Saved metadata: $metadata_path")
end

main()
