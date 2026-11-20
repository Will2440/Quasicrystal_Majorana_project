using Test

root = normpath(joinpath(@__DIR__, ".."))
base_config = joinpath(root, "config", "default_config.jl")
task_config = joinpath(root, "config", "array_task_config.jl")
launcher = joinpath(root, "runscripts", "boundary_array.sbatch")

include(joinpath(root, "core", "array_config.jl"))
include(joinpath(root, "core", "array_metadata_io.jl"))

function load_task(task)
    withenv("SLURM_ARRAY_JOB_ID" => "123", "SLURM_ARRAY_TASK_ID" => string(task)) do
        include(task_config)
    end
end

@testset "array configuration" begin
    base = include(base_config)
    first_task = load_task(1)
    second_task = load_task(2)
    @test first_task[:Delta] == 0.01
    @test second_task[:Delta] == 0.02
    @test first_task[:array_metadata].values == [0.01, 0.02, 0.05, 0.1]
    @test first_task[:rho_start] == 1.0
    @test first_task[:rho_max] == 10.0
    @test occursin("array123_Delta_0.01-0.1-4_task1", first_task[:run_name])
    @test first_task[:run_root_pointer_file] != second_task[:run_root_pointer_file]
    @test first_task[:global_stop_file] == base[:global_stop_file]
    @test_throws LoadError load_task(0)
    @test_throws LoadError load_task(5)

    config() = include(base_config)
    @test configure_array_task(config(), :t1_fixed, [1.5], 1, "123")[:t1_fixed] == 1.5
    @test_throws ErrorException configure_array_task(config(), :t2_fixed, [1.5], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, Float64[], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, [0.0], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :Delta, [NaN], 1, "123")
    @test_throws ErrorException configure_array_task(config(), :rho_max, [2.0], 1, "123")
    delta_config = config()
    delta_config[:sweep_parameter] = :Delta
    @test configure_array_task(delta_config, :t2_fixed, [3.0], 1, "123")[:t2_fixed] == 3.0
    @test_throws ErrorException configure_array_task(delta_config, :Delta, [0.1], 1, "123")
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
        write_array_metadata(directory, load_task(2))
        text = read(joinpath(directory, "array_values.txt"), String)
        @test occursin("Array job ID: 123\nTask ID: 2\nFixed parameter: Delta\nThis task's value: 0.02\n", text)
        @test occursin("Planned values (task ID, value):\n1\t0.01\n2\t0.02\n3\t0.05\n4\t0.1\n", text)
    end
end

@testset "Slurm launcher" begin
    mktempdir() do directory
        mkpath(joinpath(directory, "runscripts"))
        master = joinpath(directory, "runscripts", "boundary_master.sbatch")
        write(master, "printf '%s %s\\n' \"\$SLURM_ARRAY_TASK_ID\" \"\$1\"\n")
        withenv("BOUNDARY_SEARCH_DIR" => directory, "SLURM_SUBMIT_DIR" => root,
                "SLURM_ARRAY_JOB_ID" => "123", "SLURM_ARRAY_TASK_ID" => "2") do
            output = read(`bash $launcher $task_config`, String)
            @test occursin("2 $task_config", output)
        end
    end
end