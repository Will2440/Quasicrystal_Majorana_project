using Test

root = normpath(joinpath(@__DIR__, ".."))
base_config = joinpath(root, "config", "default_config.jl")
task_config = joinpath(root, "config", "array_task_config.jl")
launcher = joinpath(root, "runscripts", "boundary_array.sbatch")
const ARRAY_TEST_OUTPUT_ROOT = mktempdir()
atexit(() -> rm(ARRAY_TEST_OUTPUT_ROOT; recursive=true, force=true))

include(joinpath(root, "core", "array_config.jl"))
include(joinpath(root, "core", "array_metadata_io.jl"))
include(joinpath(root, "core", "bandwidth.jl"))
include(joinpath(root, "core", "slice_search.jl"))
include(joinpath(root, "core", "kappa_surface.jl"))
include(joinpath(root, "core", "sweep.jl"))

function load_task(task)
    withenv("SLURM_ARRAY_JOB_ID" => "123", "SLURM_ARRAY_TASK_ID" => string(task)) do
        include(task_config)
    end
end

function config()
    cfg = include(base_config)
    cfg[:output_root] = ARRAY_TEST_OUTPUT_ROOT
    return cfg
end

@testset "array configuration" begin
    base = config()
    first_task = configure_array_task(copy(base), :Delta, [0.01, 0.02, 0.05, 0.1], 1, "123")
    second_task = configure_array_task(copy(base), :Delta, [0.01, 0.02, 0.05, 0.1], 2, "123")
    @test first_task[:Delta] == 0.01
    @test second_task[:Delta] == 0.02
    @test first_task[:array_metadata].values == [0.01, 0.02, 0.05, 0.1]
    @test SliceSweep.sweep_grid(first_task) == SliceSweep.sweep_grid(second_task)
    @test SliceSweep.physical_parameters(2.0, first_task, 0.5).Delta == 0.01
    @test occursin("array123_Delta_0.01-0.1-4_task1", first_task[:run_name])
    @test first_task[:output_root] == second_task[:output_root]
    @test occursin(r"^boundary_search_array_\d{2}-\d{2}-\d{2}-\d{2}-\d{2}-\d{2}_123$", basename(first_task[:output_root]))
    @test isdir(first_task[:output_root])
    @test configure_array_task(copy(base), :Delta, [0.01, 0.02, 0.05, 0.1], 1, "123")[:output_root] ==
        first_task[:output_root]
    other_array = configure_array_task(copy(base), :Delta, [0.01, 0.02, 0.05, 0.1], 1, "124")
    @test other_array[:output_root] != first_task[:output_root]
    @test first_task[:run_root_pointer_file] != second_task[:run_root_pointer_file]
    @test first_task[:global_stop_file] == base[:global_stop_file]
    @test_throws ErrorException configure_array_task(copy(base), :Delta, [0.1], 0, "123")
    @test_throws ErrorException configure_array_task(copy(base), :Delta, [0.1], 2, "123")

    @test configure_array_task(config(), :t1_fixed, [1.5], 1, "123")[:t1_fixed] == 1.5
    @test_throws ErrorException configure_array_task(config(), :t2_fixed, [1.5], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, Float64[], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, [0.0], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, [NaN], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :rho_max, [2.0], 1, "123")
    delta_config = config()
    delta_config[:sweep_parameter] = :Delta
    @test configure_array_task(delta_config, :t2_fixed, [3.0], 1, "123")[:t2_fixed] == 3.0
    delta_fixed_scale = config()
    delta_fixed_scale[:u_baseline_scale_factor] = 10.0
    @test configure_array_task(delta_fixed_scale, :Delta, [0.1], 1, "123")[:u_baseline_scale_parameter] == :rho
    rho_fixed_scale = config()
    rho_fixed_scale[:sweep_parameter] = :Delta
    rho_fixed_scale[:u_baseline_scale_factor] = 10.0
    @test configure_array_task(rho_fixed_scale, :rho, [1.5], 1, "123")[:u_baseline_scale_parameter] == :Delta
    @test_throws ErrorException configure_array_task(delta_config, :Delta, [0.1], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :rho, [2.0], 1, "123")
    delta_config[:t1_fixed] = 2.0
    delta_config[:sweep_mode] = :vary_t2
    rho_first = configure_array_task(copy(delta_config), :rho, [1.5, 3.0], 1, "123")
    rho_second = configure_array_task(copy(delta_config), :rho, [1.5, 3.0], 2, "123")
    @test rho_first[:t1_fixed] == 2.0
    @test rho_first[:t2_fixed] == 3.0
    @test SliceSweep.sweep_grid(rho_first) == SliceSweep.sweep_grid(rho_second)
    for delta in SliceSweep.sweep_grid(rho_first)
        @test SliceSweep.physical_parameters(delta, rho_first, 0.5).rho ≈ 1.5
        @test SliceSweep.physical_parameters(delta, rho_second, 0.5).rho ≈ 3.0
    end
    @test occursin("array123_rho_1.5-3-2_task1", rho_first[:run_name])
    @test rho_first[:array_metadata].parameter == :rho
    delta_config[:sweep_mode] = :vary_t1
    delta_config[:t2_fixed] = 6.0
    rho_fixed_t2 = configure_array_task(copy(delta_config), :rho, [3.0], 1, "123")
    @test rho_fixed_t2[:t2_fixed] == 6.0
    @test rho_fixed_t2[:t1_fixed] == 2.0
    @test SliceSweep.physical_parameters(0.1, rho_fixed_t2, 0.5).rho ≈ 3.0
    delta_config[:t2_fixed] = 0.0
    @test_throws ErrorException configure_array_task(copy(delta_config), :rho, [3.0], 1, "123")
    delta_config[:t2_fixed] = 1.0
    @test_throws ErrorException configure_array_task(copy(delta_config), :rho, [nextfloat(0.0)], 1, "123")
    delta_config[:sweep_mode] = :unknown
    @test_throws ErrorException configure_array_task(copy(delta_config), :rho, [3.0], 1, "123")
    vary_t1_config = config()
    vary_t1_config[:sweep_mode] = :vary_t1
    @test configure_array_task(vary_t1_config, :t2_fixed, [3.0], 1, "123")[:t2_fixed] == 3.0
    @test_throws ErrorException configure_array_task(vary_t1_config, :t1_fixed, [3.0], 1, "123")
    @test configure_array_task(config(), :Delta, range(0.01, 0.1; length=4), 4, "123")[:Delta] == 0.1
end

@testset "array metadata output" begin
    mktempdir() do directory
        write_array_metadata(directory, include(base_config))
        @test !isfile(joinpath(directory, "array_values.txt"))
        cfg = configure_array_task(config(), :Delta, [0.01, 0.02, 0.05, 0.1], 2, "123")
        cfg[:storage_mode] = :verbose
        write_array_metadata(directory, cfg)
        text = read(joinpath(directory, "array_values.txt"), String)
        @test occursin("Array job ID: 123\nTask ID: 2\nFixed parameter: Delta\nThis task's value: 0.02\n", text)
        @test occursin("Planned values (task ID, value):\n1\t0.01\n2\t0.02\n3\t0.05\n4\t0.1\n", text)
        @test occursin("Effective configuration (task-specific):", text)
        @test occursin("  Delta = 0.02\n", text)
        @test occursin("  storage_mode = :verbose\n", text)
        @test occursin("  u_baseline_points = 1000001\n", text)
        cfg = config()
        cfg[:sweep_parameter] = :Delta
        write_array_metadata(directory, configure_array_task(cfg, :rho, [1.0, 1.5], 2, "123"))
        text = read(joinpath(directory, "array_values.txt"), String)
        @test occursin("Fixed parameter: rho\nThis task's value: 1.5\n", text)
        @test occursin("1\t1.0\n2\t1.5\n", text)
    end
end

@testset "Slurm launcher" begin
    mktempdir() do directory
        mkpath(joinpath(directory, "runscripts"))
        master = joinpath(directory, "runscripts", "boundary_master.sbatch")
        config = joinpath(directory, "array_task_config.jl")
        write(master, "printf '%s %s\\n' \"\$SLURM_ARRAY_TASK_ID\" \"\$1\"\n")
        write(config, "nothing\n")
        withenv("BOUNDARY_SEARCH_DIR" => directory, "SLURM_SUBMIT_DIR" => root,
                "SLURM_ARRAY_JOB_ID" => "123", "SLURM_ARRAY_TASK_ID" => "2") do
            output = read(`bash $launcher $config`, String)
            @test occursin("2 $config", output)
        end
    end
end