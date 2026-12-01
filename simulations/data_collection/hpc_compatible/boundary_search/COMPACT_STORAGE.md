# Boundary-search storage formats

## What changed

New runs using the supplied configuration default to compact JLD2 storage.
This keeps numeric data in a binary representation and avoids writing the same
run-level checkpoint and summary snapshot after every sweep slice. Per-slice
data remains available when a run stops early.

The existing CSV-rich format remains available. Custom configuration files
that omit `storage_mode` use verbose mode for compatibility.

## Select a storage mode

Set `:storage_mode` in the configuration passed to the boundary-search master
or used as the base by an array-task configuration:

```julia
:storage_mode => :compact  # default; JLD2 data
```

For the previous CSV tables and JLD2 run metadata:

```julia
:storage_mode => :verbose
```

Only `:compact` and `:verbose` are accepted. Array tasks inherit the base
configuration setting unless they explicitly override it.

## Compact output layout

Each slice directory has one `slice_data.jld2` file with these keys:

- `point_results`: all evaluated points and their coordinates, phase labels,
  stage, invariant/gap diagnostics, and other point metadata.
- `predictions`: predicted transition positions, bands, confidence, and
  prediction provenance.
- `excluded_intervals`: proposed skipped regions, physical-mu bounds, and
  fallback reason.
- `storage_schema_version`: format version for future reader changes.

Tables are stored as typed column arrays and compressed with zlib. Repeated
string values use a per-column dictionary and small integer codes; processing
readers transparently restore them to ordinary DataFrames. The current compact
table encoding is schema version 2.

If `calc_lowest_evals = true`, point results include `lowest_eigenvalues`.
When it is false, that column is omitted rather than stored as all missing.
Other diagnostics remain available.

The run root has `run_checkpoint.jld2` during an active sweep and
`run_summary.jld2` for the final or stopped run. These preserve the existing
metadata keys and include compact-encoded tables under `slice_summary_table`,
`transition_boundaries_table`, and `onset_brackets_table`. The checkpoint is
updated after completed slices; the final summary is written once after the
run exits. Compact mode does not produce the duplicate root CSV tables.

Verbose mode keeps the established files:

- Root: `slice_summary.csv`, `transition_boundaries.csv`, and
  `onset_brackets.csv`.
- Per slice: `point_results.csv`, `predictions.csv`, and
  `excluded_intervals.csv`.
- Root JLD2 metadata: `run_checkpoint.jld2` and `run_summary.jld2`.

## Processing-script usage

The shared reader in `slice_boundary_processing/slice_data.jl` selects JLD2
tables for compact runs and CSV tables for verbose or older runs. If both are
present, CSV is preferred. The array processor, Delta gap-plateau processor,
rho staircase IDOS script, and slice-boundary scripts use this reader, so the
usual dataset/run directory argument is unchanged.

Run the processors with the boundary-search project active so JLD2 is
available. For example, from `slice_boundary_processing/`:

```bash
julia --project=../../../data_collection/hpc_compatible/boundary_search \
  plot_slice_boundary.jl <run_directory> --save boundary.png --points
```

Compact tables can also be decoded directly in Julia:

```julia
using JLD2
include("path/to/boundary_processing/slice_boundary_processing/slice_data.jl")
using .SliceBoundaryData
points = SliceBoundaryData.unpack_table(
    load("path/to/run/slices/slice_0001/slice_data.jld2", "point_results"))
summary = SliceBoundaryData.unpack_table(
    load("path/to/run/run_summary.jld2", "slice_summary_table"))
```

`JLD2.load` returns the compact column/dictionary representation itself;
`unpack_table` converts that representation back to a DataFrame.

## Timing and migration notes

Each slice summary distinguishes `elapsed_seconds` (evaluation time),
`storage_seconds` (the per-slice write), and `wall_seconds` (evaluation plus
per-slice write). The master’s final log reports total run storage and wall
time. Run-level checkpoint writes also block the search loop; measure wall
time on the target cluster filesystem to quantify the benefit for a specific
workload.

Existing CSV datasets remain readable without conversion. Compact runs require
the updated processing scripts; they do not emit shadow CSV copies. To give an
older, CSV-only external tool data from a compact run, load the JLD2 tables and
write CSV exports explicitly.
