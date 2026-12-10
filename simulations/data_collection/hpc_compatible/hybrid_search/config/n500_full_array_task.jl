using CSV
using DataFrames

hybrid_dir = normpath(joinpath(@__DIR__, ".."))
campaign_root = abspath(get(ENV, "HYBRID_CAMPAIGN_ROOT", ""))
tasks_path = abspath(get(ENV, "HYBRID_TASKS_CSV", ""))
round_index = parse(Int, get(ENV, "HYBRID_ROUND_INDEX", "-1"))
task_id = parse(Int, get(ENV, "SLURM_ARRAY_TASK_ID", "0"))
array_id = get(ENV, "SLURM_ARRAY_JOB_ID", "")

isdir(campaign_root) || error("HYBRID_CAMPAIGN_ROOT must name an existing campaign directory")
isfile(tasks_path) || error("HYBRID_TASKS_CSV must name an existing task manifest")
round_index >= 0 || error("HYBRID_ROUND_INDEX must be nonnegative")
task_id > 0 || error("SLURM_ARRAY_TASK_ID must be set by Slurm")
!isempty(array_id) || error("SLURM_ARRAY_JOB_ID must be set by Slurm")

tasks = CSV.read(tasks_path, DataFrame)
:rho in propertynames(tasks) || error("Task manifest is missing its rho column")
rho_values = Float64.(tasks.rho)

cfg = include(joinpath(@__DIR__, "n500_full_compute_base.jl"))
round_root = joinpath(campaign_root, "round_" * lpad(string(round_index), 3, '0'))
cfg[:output_root] = joinpath(round_root, "outputs")
cfg[:run_root_pointer_file] = joinpath(round_root, "latest_run_root.txt")
cfg[:global_stop_file] = joinpath(campaign_root, "STOP_REQUESTED")
cfg[:progress_log_every_points] = 1_000_000
HybridSearch.configure_array_task(cfg, :rho, rho_values, task_id, array_id)
