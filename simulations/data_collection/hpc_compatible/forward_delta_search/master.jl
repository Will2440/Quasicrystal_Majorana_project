#!/usr/bin/env julia

module ForwardDeltaSearch

using LinearAlgebra

const ROOT = @__DIR__
const BOUNDARY_SEARCH_DIR = normpath(joinpath(ROOT, "..", "boundary_search"))
const HYBRID_SEARCH_DIR = normpath(joinpath(ROOT, "..", "hybrid_search"))

include(joinpath(BOUNDARY_SEARCH_DIR, "master.jl"))
include(joinpath(HYBRID_SEARCH_DIR, "core", "spectral_guide.jl"))
include(joinpath(ROOT, "core", "search.jl"))

function main(args=ARGS)
    length(args) == 1 ||
        error("Usage: julia --project=<boundary_search_dir> master.jl <config.jl>")
    config_path = abspath(args[1])
    isfile(config_path) || error("Configuration not found: $config_path")
    cfg = include(config_path)
    cfg isa Dict{Symbol,Any} ||
        error("Configuration must return Dict{Symbol,Any}")
    result = ForwardDeltaSearchCore.run_search(cfg)
    result.status == "completed" ||
        error("Forward-Delta search stopped with status $(result.status)")
    return result
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    ForwardDeltaSearch.main()
end
