
# Slice Boundary Processing

Post-processing tools for the `dynamic_slice_search` output format. These scripts use the physical `mu` values and refined transition brackets already saved by the search; they do not reconstruct coordinates from a config file.

## Scripts

### Export transition data

```bash
julia export_slice_boundaries.jl <run_directory> [output.csv]
```

Reads transition and summary tables from either legacy CSV runs or compact JLD2 runs, joins each transition to its slice gap count, and writes `boundary_data.csv` in the run directory by default. Rows include slice index, rho, tracked edge ID, transition position and bracket in mu, adjacent phase labels, localizer gap, and trivial-interval count.

### Plot the completed boundary and gap-count staircase

```bash
julia plot_slice_boundary.jl <run_directory> [--save output.png] [--points]
```

Plots refined transition positions and their mu bracket widths against the sweep parameter (rho or Delta), connects tracked boundaries, and shows the trivial-interval count in an aligned panel. Delta sweeps also produce a second boundary figure with a base-10 logarithmic Delta axis (`log10`), a trivial-gap-count versus `1/Delta` figure, and a log-log gap-count versus Delta figure with base-10 scales on both axes. The log-log figure fits a straight line in log space for positive-count points with `Delta > 10^-2.5`, greys out positive-count points excluded from the fit, and lists the fit equation and R-squared in the legend. Zero gap counts cannot be plotted logarithmically and are omitted; their number appears in the title. Logarithmic plots require positive Delta. When `--save output.png` is used, the additional figures are saved as `output_log.png`, `output_inverse_delta.png`, and `output_loglog.png` alongside the linear-axis figure. `--points` overlays all evaluated phase labels. Legacy files without a sweep parameter are treated as rho sweeps.

### Plot algorithm progression

```bash
julia plot_slice_progression.jl <run_directory> [--save output_dir] [--interval N] [--max-slice N]
```

Creates a frame through each selected completed slice. Frames show accumulated evaluated phase points, detected transition tracks, and the latest gap count. If `--save` is omitted, plots are displayed interactively.

### Fit the trivial gap-count curve

```bash
julia fit_slice_gap_count.jl <run_directory> <max_gap_count> <lin|exp|poly> [poly_order] [--plot-excluded true|false] [normalise=true|half_norm=true]
```

Fits the initial point and the first point at each upward step, omitting plateau samples. Those fit points are highlighted in orange; other points under the cutoff are green, and excluded points are grey by default. The fitted equation and parameters appear in the fit-line legend label. Set `normalise=true` to scale the y-axis to 0-1, or `half_norm=true` to scale it to 0-0.5. These options scale plotted and fitted values by the maximum dataset count; the cutoff remains in raw count units. The modes are mutually exclusive and normalized plots receive distinct filename suffixes. `--plot-excluded false` hides points above the cutoff. Polynomial fits require an order, for example `poly 2`. Gap counts are boundary counts minus one and are checked to be integer-valued.

### Extract and plot gap plateaus

```bash
julia plot_gap_plateaus.jl <run_directory> [max_gap_index]
```

Defaults to the first 20 gap births and stops at the first decrease in adjusted trivial gap count. It writes mirrored boundary and gap-plateau CSV/plot outputs. Adjacent phase-transition boundaries identify bounded trivial intervals; intervals are matched between rho slices so births are indexed in rho order. Each gap's rho plateau width is the observed span of rho samples at that count level. Gap centers and their mirrored partners are ranked by μ and assigned normalized y values.

Each rho slice is normalized independently by its own outermost absolute boundary μ, so mirrored boundary rows span ±1 at every rho. The normalized transition CSV contains normalized positions, brackets, and the per-slice scale. The plateau CSV includes `mu_center_normalised` and the onset-slice `mu_normalisation_scale`; `gap_plateau_normalised_mu_overview.png` plots centers normalized using their onset slice's scale and ranks them by normalized μ.

### Plot gap centres for a fixed-rho Delta-sweep array

```bash
julia plot_delta_gap_plateaus.jl <array_dataset_directory> [--rho all|VALUE] [--max-gap-index N]
```

Processes fixed-rho Delta-sweep task directories in an array dataset. `--rho VALUE` selects one rho; `--rho all` (the default) writes one plot and CSV per rho. The plots and CSVs are saved under `<array_dataset_directory>/staircase/`. Gap births are tracked in saved slice order through the leading segment where the bounded trivial-interval count does not decrease; incomplete tasks with no bounded gap births are skipped. The plotted μ′ centres are normalized by the outermost absolute transition μ at each birth Δ and assigned a 0-1 rank ordered by normalized μ′. The default is the first 20 gap births per rho.

For example, process every fixed-rho run or just rho=2.5:

```bash
julia plot_delta_gap_plateaus.jl <array_dataset_directory> --rho all
julia plot_delta_gap_plateaus.jl <array_dataset_directory> --rho 2.5
```

## Input layout

The run directory should contain:

```text
run_directory/
├── slice_summary.csv                 # legacy/verbose; compact data is in run_summary.jld2
├── transition_boundaries.csv         # legacy/verbose; compact data is in run_summary.jld2
├── run_summary.jld2                  # final compact tables and run metadata
└── slices/
    ├── slice_0001/point_results.csv  # legacy/verbose
    ├── slice_0001/slice_data.jld2    # compact points, predictions, and exclusions
    └── ...
```

Onset-refinement slices are included in progression in the order they were evaluated. Their transition `track_id` is zero because they were inserted after the initial sequential sweep and are not currently matched into the momentum tracks.

## Requirements

Julia with `CSV`, `DataFrames`, `JLD2`, and `Plots`. Run the processing scripts in an environment that provides all four packages. For example, from this directory:

```bash
julia --project=/path/to/processing/environment plot_slice_boundary.jl <run_directory> --save boundary.png
```

The shared reader prefers CSV when both formats exist, which preserves behavior for verbose and older runs. The boundary-search project includes JLD2; add it to a separate processing environment if needed.
