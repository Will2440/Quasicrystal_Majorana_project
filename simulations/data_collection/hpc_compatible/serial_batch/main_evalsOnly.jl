"""
    file name:   main.jl
    created:     25/09/2025
    last edited: 25/10/2025

    # file name:   main.jl
    # created:     25/09/2025
    # last edited: 30/09/2025

    # overview:
    #     The main script to execute simulations on a local machine. Define parameter ranges and decide on calculation and datasaving requirements to call on the correct functions.
    
    # structure:
    #     - Sec 1:  Parameter Choice
    #                 Generate all sequence types and define parameter ranges for N, t_n, mu and Delta
    #     - Sec 2:  Data Save Path  
    #                 Ddefine data save filepath
    #     - Sec 3:  Tailoring
    #                 Answer list of options relating to exactly what values should be calculated and saved, in what precision and using which solver type.
    #     - Sec 4:  Cut Parameters
    #                 (Optional) Define cutting rules to restrict parameter space for :restricted solver type
    #     - Sec 5:  Run
    #                 Call on the dispatch function to run the selected solver with all of the above parameters and options
    
    usage instructions:
        1) 
            a) If running in VSCode or other persistent Julia REPL: Ensure the local_machine environment is initialised by running simulations/data_collection/local_machine/__init__.jl ONCE per Julia session. Comment OUT the inclusion preamble below.
            b) If running directly from terminal command line ensure the inclusion preamble below is commented IN. Do not use __init__.jl
        2) Complete Sec 1 to define your desired parameter ranges
        3) Check Sec 2 to ensure the data save path is correct (it will typically self-generate a folder name based on the parameters chosen)
        4) Complete Sec 3 to choose what calculations to perform, in what precision and using which solver type (for more details on solver types see the lead comments in solvers.jl)
        (5) (Optional) Complete Sec 4 to define cutting rules to restrict parameter space for :restricted solver type for less expensive 2D param space solving.)
        6) Run this script with the code in Sec 5 to execute the simulations and save the data
    
    Latest edits:
        - Added sequence_id tracking and saving throughout the simulation pipeline to allow identification of different sequence chunks in the output data. (This is needed for Sturmian sequence sweeps.)
"""

project_root = @__DIR__
######################################################################################################################
# # Leave this in if running main.jl directly from the terminal commandline 
# # Comment this out and use __init__.jl if running in VSCode
include(joinpath(project_root, "../../hpc_compatible/serial_batch/solvers.jl"))
include(joinpath(project_root, "../../hpc_compatible/serial_batch/compute.jl"))
include(joinpath(project_root, "../../auxilliary/sequence_gen.jl"))
include(joinpath(project_root, "../../auxilliary/param_comb_gen.jl"))
######################################################################################################################

using .SeqGen
using .ParamCombGen
using .HPCSolv: UserOptions
using BSON: @save, @load
using BSON
using DelimitedFiles

row_index = parse(Int64, ARGS[1]);


###########################################################
################# Sec 1: Parameter Choice #################
###########################################################
"""
    Read all parameter rows from the latest param_prep .dat file
    .dat columns (tab-separated):
    Ns::Vector{Int}
    mus::Vector{Float64}
    Deltas::Vector{Float64}
    t1s::Vector{Float64}
    t2s::Vector{Float64}
    t3s::Vector{Float64}
    sequence_names::Vector{String}
    sequence_ids::Vector{Tuple{Float64,Float64}}
    sequences::Vector{Vector{Int}}
"""
function read_parameters(params_path::String)
    raw = DelimitedFiles.readdlm(params_path, '\t', String; header=true)
    data = raw[1]  # Matrix{String}

    # parse Julia literals safely (vectors/tuples)
    parse_lit(S::AbstractString) = Base.invokelatest(eval, Meta.parse(S))

    params = []
    for i in 1:size(data, 1)
        row = data[i, :]
        Ns              = Vector{Int}(parse_lit(row[1]))
        mus             = Vector{Float64}(parse_lit(row[2]))
        Deltas          = Vector{Float64}(parse_lit(row[3]))
        t1s             = Vector{Float64}(parse_lit(row[4]))
        t2s             = Vector{Float64}(parse_lit(row[5]))
        t3s             = Vector{Float64}(parse_lit(row[6]))
        sequence_nms    = Vector{String}(parse_lit(row[7]))
        seq_ids         = Vector{Tuple{Float64,Float64}}(parse_lit(row[8]))
        seqs            = Vector{Vector{Int}}(parse_lit(row[9]))

        push!(params, (
            Ns = Ns, mus = mus, Deltas = Deltas,
            t1s = t1s, t2s = t2s, t3s = t3s,
            sequence_names = sequence_nms, sequence_ids = seq_ids, sequences = seqs
        ))
    end
    return params
end

# Choose the .dat file and which row to run
params_filename = "params_slopes_N10000_literal_0.61803_phason_0.61803-1-0.61803_mapto(2, 1)_20261203140651_s0.6180339887498948_t0.001_Ns1_mu8_d1_t11_t21_slope1_p1_Ns500-500-1_mus0.0-3.0-1201_D0.05-0.05-1_t11.0-1.0-1_t21.5-1.5-1.dat"
params_dat_path = joinpath(project_root, "batch_params", "param_sets", params_filename)



# Read all parameters
all_params = read_parameters(params_dat_path)
p = all_params[row_index]

# Compute global ranges
global_Ns = unique(sort(vcat([param.Ns for param in all_params]...)))
global_mus = unique(sort(vcat([param.mus for param in all_params]...)))
global_Deltas = unique(sort(vcat([param.Deltas for param in all_params]...)))
global_t1s = unique(sort(vcat([param.t1s for param in all_params]...)))
global_t2s = unique(sort(vcat([param.t2s for param in all_params]...)))
global_t3s = unique(sort(vcat([param.t3s for param in all_params]...)))

# Map parsed params to variables used by run_selected_solver
N_range = p.Ns
mu_range = p.mus
Delta_range = p.Deltas

t1_range = p.t1s
t2_range = p.t2s
t3_range = p.t3s
t_ranges = isempty(t3_range) ? [t1_range, t2_range] : [t1_range, t2_range, t3_range]
t_combinations = ParamCombGen.t_ranges_combs(t_ranges)

sequences = p.sequences             # Vector{Vector{Int}}
sequence_ids = p.sequence_ids          # Vector{Tuple{Float64,Float64}}
sequence_name = p.sequence_names[1]

## Set Precision for hp calculations
BigFloat_precision = 256

## Set chunk size for data saving
chunk_size = 1000

## Set eta and omega_range for spectral function calculation
eta = 0.1
omega_range = collect(-3.0:0.1:3.0)

## For spectral localiser
alpha = 0.125 / 2
N = N_range[1]
# x0s = collect(range(N/2 - alpha * N, N/2 + alpha * N, length=5))
# x0s = [N/2]
# x0s = collect(235.0:1.0:265.0)
x0s = collect(1:0.5:500)

kappas = [1e-4] # 10 .^ range(log10(1e-9), log10(1e-0); length=151)
n_lowest_evals = 4



###########################################################
################# Sec 2: Cut Parameters ###################
###########################################################

# This is specific to a 2-phopping system, adjust as needed for other cases
rho_min = minimum(t2_range) / maximum(t1_range)
rho_max = maximum(t2_range) / minimum(t1_range)
rho_step = (rho_max - rho_min) / length(t2_range)
rho_range = collect(range(rho_min, rho_max, length(t2_range)))

xs = mu_range
ys = rho_range
grad1 = ParamCombGen.angle_to_gradient(35.0)
grad2 = ParamCombGen.angle_to_gradient(45.0)

include(joinpath(project_root, "../../auxilliary/param_restriction_cuts.jl"))
# cuts = TMQC_D20_cuts # see auxilliary/param_restriction_cuts.jl for predefined cutting rules
cuts = [
    Dict(
        :gradient => 0.0,
        :y_intercept => -0.1,
        :x_range => (2.75, maximum(xs)),
        :y_range => (minimum(ys), maximum(ys)),
        :cut_which_side => "above"
    )
]

mu_rho_restricted = ParamCombGen.restrict_range(xs, ys, cuts)



###########################################################
################ Sec 3: Sequence Scaling ##################
###########################################################

## Allow either t_1 or rho to be preserved when scaling hopping for each sequences
preserve_symbol = :rho  # options: :t1, :rho
rho_target = 1.5    # target rho value when preserve_symbol = :rho
tbar = 1.5         # target t_1 value when preserve_symbol = :t1




###########################################################
#################### Sec 4: Tailoring #####################
###########################################################


function get_user_options()
    return UserOptions(
        false,    # calc_mp
        false,   # calc_loc_mp_scales
        false,   # calc_ipr
        false,   # calc_mbs_energy_gap
        false,   # calc_loc_len
        false,    # calc_spec_func
        eta,     # spec_eta
        omega_range, # spec_omega_range
        :np,     # calc_precision: :hp, :np
        :none, # save_evecs: :all_np, :all_hp, :maj_np, :maj_hp, :none
        :all_np, # save_evals: :all_np, :all_hp, :maj_np, :maj_hp, :half_np, :half_hp, :none
        :generic, # solver_type: :generic, seq_scaled, :mu_loop, :N_loop, :restricted, :spec_loc, :spec_loc_optimised
        true,     # logging: print sweep progress, elapsed time, and ETA
        0         # logging_interval: 0 selects roughly 1% intervals
    )
end


###########################################################
################## Sec 5: Data Save Path ##################
###########################################################

# project_name = "sturmian_sweep_t1-t2_swap"

# root_path = joinpath(project_root, "../../../simulations/raw_data")
# if length(t_ranges) < 3
#     folder_name = "np/$project_name/$(sequence_name)_N($(N_range[1])-$(N_range[end])-$(length(N_range)))_t1($(t1_range[1])-$(t1_range[end])-$(length(t1_range))_t2($(t2_range[1])-$(t2_range[end])-$(length(t2_range)))_mu($(mu_range[1])-$(mu_range[end])-$(length(mu_range)))_Delta($(Delta_range[1])-$(Delta_range[end])-$(length(Delta_range)))/"
# else
#     folder_name = "np/$project_name/$(sequence_name)_N($(N_range[1])-$(N_range[end])-$(length(N_range)))_t1($(t1_range[1])-$(t1_range[end])-$(length(t1_range))_t2($(t2_range[1])-$(t2_range[end])-$(length(t2_range)))_t3($(t3_range[1])-$(t3_range[end])-$(length(t3_range)))_mu($(mu_range[1])-$(mu_range[end])-$(length(mu_range)))_Delta($(Delta_range[1])-$(Delta_range[end])-$(length(Delta_range)))/"
# end
# datasave_path = "$(root_path)/$(folder_name)/"

# # Create the folder if it doesn't exist
# datasave_path = normpath(datasave_path)
# isdir(datasave_path) || mkpath(datasave_path)
# println("Data will be saved to: $(datasave_path)")

float3(x) = replace(string(x), "." => "p")

function range_info(vec)
    isempty(vec) && return "none"
    if eltype(vec) <: Integer
        return "$(vec[1])-$(vec[end])-$(length(vec))"
    else
        return string(float3(vec[1]), "-", float3(vec[end]), "-", length(vec))
    end
end

# Decide precision label from options
opts = get_user_options()
precision_label = opts.calc_precision == :hp ? "hp" :
                  opts.calc_precision == :np ? "np" : "arpack"

project_name = "specloc_app_data"

# Save under serial_batch/results/
root_path = joinpath(project_root, "results", precision_label, project_name)

n_info   = range_info(global_Ns)
t1_info  = range_info(global_t1s)
t2_info  = range_info(global_t2s)
t3_info  = range_info(global_t3s)
mu_info  = range_info(global_mus)
d_info   = range_info(global_Deltas)
x0_info  = range_info(x0s)
kappa_info = range_info(kappas)

if isempty(t3_range)
    folder_name = "$(sequence_name)_N($n_info)_t1($t1_info)_t2($t2_info)_mu($mu_info)_Delta($d_info)_x0($x0_info)_kappa($kappa_info)/"
else
    folder_name = "$(sequence_name)_N($n_info)_t1($t1_info)_t2($t2_info)_t3($t3_info)_mu($mu_info)_Delta($d_info)_x0($x0_info)_kappa($kappa_info)/"
end

datasave_path = normpath(joinpath(root_path, folder_name))
isdir(datasave_path) || mkpath(datasave_path)
println("Data will be saved to: $(datasave_path)")




###########################################################
####################### Sec 6: Run ########################
###########################################################

# ------------------------------
# --------- Single run ---------
opts = get_user_options()
run_selected_solver(
    opts, 
    N_range, 
    t_combinations, 
    mu_range, 
    Delta_range, 
    sequences, 
    sequence_name, 
    datasave_path; 
    precision=BigFloat_precision, 
    chunk_size=chunk_size, 
    param_restrictions=mu_rho_restricted, 
    sequence_ids=sequence_ids,
    rho_target=rho_target,
    tbar=tbar,
    preserve_symbol=preserve_symbol,
    row_index=row_index,
    x0s=x0s,
    kappas=kappas
)
