cfg = include(joinpath(@__DIR__, "n500_final_diagnostic_base.jl"))

merge!(cfg, Dict{Symbol,Any}(
    :run_name => "hybrid_n500_final_dense_reference",
    :run_root_pointer_file => joinpath(@__DIR__, "..", "runs", "latest_n500_final_dense_reference.txt"),
    :skip_trivial_interiors => false,
    :use_spectral_seeds => false,
))

cfg
