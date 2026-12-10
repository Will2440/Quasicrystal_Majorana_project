#!/usr/bin/env julia

module HybridSearch

using LinearAlgebra

const ROOT = @__DIR__
const BOUNDARY_SEARCH_DIR = normpath(joinpath(ROOT, "..", "boundary_search"))

include(joinpath(BOUNDARY_SEARCH_DIR, "master.jl"))
include(joinpath(BOUNDARY_SEARCH_DIR, "core", "array_config.jl"))
include(joinpath(ROOT, "core", "spectral_guide.jl"))
include(joinpath(ROOT, "core", "adaptive_search.jl"))

function main(args=ARGS)
    length(args) == 1 || error("Usage: julia --project=<boundary_search_dir> master.jl <config.jl>")
    config_path = abspath(args[1])
    isfile(config_path) || error("Configuration not found: $config_path")
    cfg = include(config_path)
    cfg isa Dict{Symbol,Any} || error("Configuration must return Dict{Symbol,Any}")
    result = HybridAdaptiveSearch.run_search(cfg)
    result.status == "completed" || error("Hybrid search stopped with status $(result.status)")
    return result
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    HybridSearch.main()
end
