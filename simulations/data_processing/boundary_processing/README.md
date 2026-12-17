# Boundary Processing

Post-processing tools for visualizing topological phase boundaries from dynamic search results.

## Overview

These scripts extract and visualize the topological phase boundary from the adaptive refinement search pipeline. The boundary is plotted on a **mu vs rho** phase diagram, where:
- **ρ = t₂/t₁** (hopping ratio parameter)
- **μ** (chemical potential in meV or energy units)
- **Color**: Red = topological phase (ν=1), Blue = trivial phase (ν=0)

## Scripts

Slice-based search outputs have their own readers and plots in [`slice_boundary_processing/README.md`](slice_boundary_processing/README.md).

### Generate BdG DOS and IDOS data

`generate_bdg_dos_idos.jl` loads the selected sequence from BSON, builds the BdG Hamiltonian using `boundary_search/core/physics.jl`, and writes separate Lorentzian-broadened DOS and integrated DOS CSVs. Defaults are `N=[1000]`, `t_n=[1.0,1.5]`, `Delta=[0.0]`, `mu=[0.0]`, and `eta=0.01`. The full `2N` BdG spectrum is counted once; DOS and IDOS are normalized per lattice site, so the IDOS approaches 2 states/site across the full energy axis. The IDOS is evaluated as the analytic cumulative integral of the same Lorentzian kernels used for the DOS.
`generate_bdg_dos_idos.jl` loads the selected sequence from BSON, builds the BdG Hamiltonian using `boundary_search/core/physics.jl`, and writes separate Lorentzian-broadened DOS and integrated DOS CSVs and PNG plots, plus the sorted raw BdG spectrum CSV. Defaults are `Ns=[1000]`, `t_n=[1.0,1.5]`, `Delta=[0.0]`, `mu=[0.0]`, and `eta=0.01`. The full `2N` BdG spectrum is counted once; DOS and IDOS are normalized per lattice site, so the IDOS approaches 2 states/site across the full energy axis. The IDOS is evaluated as the analytic cumulative integral of the same Lorentzian kernels used for the DOS.
`generate_bdg_dos_idos.jl` loads the selected sequence from BSON, builds the BdG Hamiltonian using `boundary_search/core/physics.jl`, and writes separate Lorentzian-broadened DOS and integrated DOS CSVs and PNG plots, plus the sorted raw BdG spectrum CSV. Defaults are `Ns=[1000]`, `t_n=[1.0,1.5]`, `Delta=[0.0]`, `mu=[0.0]`, and `eta=0.01`. The full `2N` BdG spectrum is counted once; DOS and IDOS are normalized per lattice site, so the IDOS approaches 2 states/site across the full energy axis. The IDOS is evaluated as the analytic cumulative integral of the same Lorentzian kernels used for the DOS.

The boundary-search project manifest is pinned to Julia 1.10.3. With that Julia version, run:

```bash
julia --project=simulations/data_collection/hpc_compatible/boundary_search simulations/data_processing/boundary_processing/generate_bdg_dos_idos.jl
```

The sequence file defaults to the 10,000-site literal sequence used by the boundary-search configuration. The output defaults to `simulations/results/dos_idos/`; each parameter combination gets separate `dos_*.csv` and `idos_*.csv` files. Override sweep values with comma-separated lists, and the energy grid and broadening with options such as:
The sequence file defaults to the 10,000-site literal sequence used by the boundary-search configuration. The output defaults to `simulations/results/dos_idos/`; each parameter combination gets separate `dos_*.csv`, `idos_*.csv`, `spectrum_*.csv`, `dos_*.png`, and `idos_*.png` files. Override sweep values with comma-separated lists, and the energy grid and broadening with options such as:

```bash
julia simulations/data_processing/boundary_processing/generate_bdg_dos_idos.jl --Ns 500,1000 --t-ns 1.0,1.5 --Deltas 0.0,0.05 --mus 0.0,0.2 --eta 0.01 --n-energy 4001
```

### Analyze and plot IDOS gap labels

`analyze_bdg_idos_gaps.jl` reads a generated IDOS CSV and its matching DOS CSV, identifies internal low-DOS windows as broadened IDOS plateaus, and assigns the nearest bounded `p + q*phi` label to each plateau. Because Lorentzian broadening prevents perfectly flat plateaus, `--dos-threshold` and `--min-gap-width` control the window selection. Edge tails are excluded. The gap-label CSV records every detected window and its label residual; the annotated IDOS PNG draws dashed lines only for labels within the configured tolerance. The theorem coordinate is normalized to 0–1 (`IDOS/2`), while the figure uses states/site (0–2), so displayed label heights are `2*(p + q*phi)`.

```bash
julia simulations/data_processing/boundary_processing/analyze_bdg_idos_gaps.jl simulations/results/dos_idos/idos_N1000_t11_t21p5_Delta0_mu0_eta0p01_seq1_slope0p61803398875_phason0p61803398875.csv
```

Defaults are `--dos-threshold 0.01`, `--min-gap-width 0.02`, `--p-max 20`, `--q-max 20`, and label tolerance `1.5/N_sites`. Use `--dos-file PATH` if the paired DOS CSV does not follow the generated naming convention. The thresholds and label search bounds are configurable, for example:

```bash
julia simulations/data_processing/boundary_processing/analyze_bdg_idos_gaps.jl <idos.csv> --dos-threshold 0.05 --min-gap-width 0.01 --p-max 30 --q-max 30 --tie-tolerance 0.002
```

### Compare array gap staircases with normalized IDOS

`plot_rho_staircase_idos.jl` reads the existing `staircase/gap_centres/rho_*_gap_centres.csv` files (and falls back to CSVs directly under `staircase/` for older datasets), computes the BdG DOS/IDOS at `N=1000`, `t1=1`, `t2=rho`, `Delta=0`, and `mu=0`, and writes a normalized IDOS CSV, gap-label CSV, side-by-side figure, and overlay figure for each available rho. Energy is normalized by `Emax = maximum(abs, eigenvalues)` to span `[-1,1]`; IDOS is divided by two to span `[0,1]`. The staircase uses normalized gap centre and normalized rank on those same axis ranges. The overlay aligns normalized coordinates for comparison; energy/gap-centre and IDOS/rank remain distinct quantities.

For up to ten concurrent diagonalizations, start Julia with ten threads. The default output is `<dataset>/staircase/idos_comparison/`; rho values without an existing staircase file are skipped.

```bash
julia --threads 10 --project=simulations/data_collection/hpc_compatible/boundary_search \
   simulations/data_processing/boundary_processing/plot_rho_staircase_idos.jl \
   "/Volumes/External Drive/Quasicrystal_Majorana_Project/old/INCOMPLETE_boundary_search_array_26-11-29-18-40-32_20504685" \
   --eta 0.001
```

Defaults are `--eta 0.001`, `--n-energy 4001`, `--workers 10`, `--dos-threshold 0.02`, and `--min-gap-width 0.02`. The DOS threshold and minimum width determine candidate broadened plateaus; label lines are drawn only when the nearest `p + q*phi` approximation is within `1.5/N_sites` unless overridden with `--tie-tolerance`. Use `--rho VALUE` for one rho, `--output-dir PATH` to change the output location, or `--help` to list options. `--plot-only` loads the existing normalized IDOS and label CSVs and redraws figures without diagonalizing Hamiltonians.

The staircase panel retains the original gap number and symmetry annotations. Each point also gets a horizontal bar showing the gap's latest measured transition-boundary width in μ, scaled by that gap's original birth-boundary normalization so it shares the normalized horizontal axis. The script exports `<stem>_gap_width_history.csv`, `<stem>_final_gap_widths.csv`, `<stem>_staircase_with_widths.csv`, and `<stem>_gap_width_vs_delta.png`; widths come from paired phase transitions and their trends across Delta, not from the broadened DOS.

After processing all rho values, the script matches staircase gap rank `n` to accepted IDOS labels with `|q| = n`, retaining only the positive normalized-y half (`normalised_gap_rank > 0.5` and `idos_normalized > 0.5`) to avoid double-counting symmetric partners. The default comparison target is ranks 1–10 (`--max-target-gap-rank`); `gap_idos_vertical_discrepancy.csv` records both y coordinates, their absolute difference, and `log10(|Δy|)`, while `gap_idos_log10_discrepancy.png` plots the matched discrepancies against rho. The plot title identifies the maximum included staircase gap rank used.

The script also writes `gap_idos_log10_discrepancy_by_max_gap_rank/` with one rho plot for each maximum included gap rank 10, 20, …, 100 (up to `--max-included-gap-rank`). For each version, staircase ranks are recomputed using only gap indices up to that maximum; the title and filename identify the selected maximum. These comparisons run in `--discrepancy-only` mode using cached IDOS and labels, without diagonalizing Hamiltonians.

### Boundary-search array dataset

Run `process_boundary_array.jl` to make the standard Delta-sweep boundary, log-Delta, inverse-Delta, and log-log plots in every task directory, then combine the observed `N_gaps` values into a discrete rho-Delta plot and CSV. The default dataset is the array batch `boundary_search_array20272693_26-11-20-13-58-16` under `simulations/data_collection/hpc_compatible/boundary_search/runs/`.

The script also saves one `N_gaps` versus `Delta` SVG per rho value under `<dataset_directory>/plots/N_gaps_vs_Delta_by_rho/`. These plots use `log_y_axis` for Delta and `log_z_axis` for the `N_gaps` y-axis; logarithmic `N_gaps` plots require positive counts. Markers at resolved or pending onset-bracket endpoints are colored blue or orange, respectively; other measured samples are gray. These labels describe bracket resolution status, not whether the full sample itself is resolved or pending.

```bash
julia simulations/data_processing/boundary_processing/process_boundary_array.jl
```

Pass a different dataset directory to process another batch. The aggregate plot has rho on the horizontal axis and Delta on the vertical axis; its `N_gaps` colors are piecewise constant between observations and it does not extrapolate beyond each run's observed Delta range. The default scales are linear rho and logarithmic Delta. Each run also writes three companion SVGs: `_homogeneous.svg` uses a categorical nearest-sample raster to avoid thin seams between same-count regions, `_data_points.svg` overlays red markers at every measured rho-Delta pair, and `_gap_boundaries.svg` draws red interfaces wherever neighboring raster cells have different gap counts. The raster variants preserve each rho column's measured Delta extent. Supply optional `log_x_axis` and `log_y_axis` values (`log` or `lin`) to choose the rho and Delta scales independently, followed by optional `log_z_axis` and `n_slopes` values:

Compact minimal-output datasets containing a `gap_counts.csv` per task (columns `sequence_index`, `rho`, `Delta`, `gap_count`) are also accepted in place of `slice_summary.csv`. They can be aggregated and plotted without retained per-point slice data; use `--skip-run-plots` to avoid individual task-level overview plots.

```bash
julia simulations/data_processing/boundary_processing/process_boundary_array.jl <dataset_directory> log lin log 3
```

Axis values are `log` or `lin`; `n_slopes` is a positive integer and defaults to 5. Slope overlays are disabled unless you explicitly provide `n_slopes`, `--log-base`, `--log-input` (or its legacy alias `--basis`), or `--harmonic-scale`. Use `--no-lines` to suppress the slope overlays even when those settings are supplied. The red gap-count interfaces in `_gap_boundaries.svg` are unaffected. Slopes are $(\log_b(a))^k$ for `k=1:n_slopes`. Set the logarithm base `b` and input `a` independently with `--log-base` and `--log-input`; each accepts a positive integer/float, `e`, `phi`, or `1/phi`. The base must not equal 1. Both default to base-10 with the golden ratio input. Use `--log-base e` for natural logarithms. For example, to test $\log_{1/\phi}(\phi)$:

```bash
julia simulations/data_processing/boundary_processing/process_boundary_array.jl lin log log 5 --log-base 1/phi --log-input phi
```

### Visualize geometric boundary scaling

`plot_geometric_boundary_coordinates.py <dataset_directory>` writes coordinate-comparison plots and a transformed observation CSV to `<dataset_directory>/boundary_scaling_visualization/`. It compares linear and log-Delta views with two transforms motivated by the approximately linear boundaries, `Delta ~= g_n*(rho-rho_0)`: a log-log view where these boundaries are parallel and a phi-scaled ratio coordinate where geometric changes in slope become approximately unit vertical shifts. It also writes `_homogeneous` versions of the gap-count maps using the same nearest-rho, then nearest-Delta sample assignment as the Julia array plot, filling between measured samples only within each rho column's observed Delta range. `log_rho_log_delta_homogeneous.png` and `log_rho_log_delta_over_gref_homogeneous.png` compare `log_phi(rho)` against `log_phi(Delta)` and `log_phi(Delta/g_ref)` respectively. Here `g_ref` is the mean fitted Delta-versus-rho slope of the first selected transition plateau (n=4–6), used as a reference scale. The optional `phi_scaled_compressed_low_order_map.png` applies a documented display-only warp below the n=4–6 reference plateau to reduce the visually dominant one-gap region; use the unwarped plot for quantitative coordinate reading. The report in the output directory describes the transforms and their limitations.

```bash
python3 simulations/data_processing/boundary_processing/plot_geometric_boundary_coordinates.py <dataset_directory>
```

The legacy `--basis` option is retained as an alias for `--log-input`. Add `--harmonic-scale A` to overlay a second family with slopes $A/k$ for `k=1:n_slopes`; `A` is a finite numeric value and may be zero or negative. Both families share the same `n_slopes` range and can be displayed together. For example, this plots both the logarithmic family and harmonic lines with `A=2.5` and `k=1:5`:

```bash
julia simulations/data_processing/boundary_processing/process_boundary_array.jl lin log log 5 --log-base e --log-input phi --harmonic-scale 2.5
```

Omit `--harmonic-scale` to plot only the logarithmic family. To refresh the aggregate plots without slope overlays, run for example `julia simulations/data_processing/boundary_processing/process_boundary_array.jl lin lin log --no-lines --skip-run-plots`. Omit the dataset directory to use the configured batch. `--skip-run-plots` refreshes only the aggregate CSV and four aggregate SVG plots. The original plot remains `array_N_gaps_rho_Delta.svg`; the companion names are `array_N_gaps_rho_Delta_homogeneous.svg`, `array_N_gaps_rho_Delta_data_points.svg`, and `array_N_gaps_rho_Delta_gap_boundaries.svg`.

To also save a polar map and a boundary-only polar plot, use `--type polar`. The latter, `array_N_gaps_rho_Delta_polar_gap_boundaries.svg`, shows only interfaces between neighboring `N_gaps` values that differ by one, with rho as radius and Delta linearly mapped to angle. For linear rho and Delta:

```bash
julia simulations/data_processing/boundary_processing/process_boundary_array.jl <dataset_directory> lin lin lin --type polar --skip-run-plots
```

`fit_gap_boundary_spirals.jl` compares each observed `n ↔ n+1` transition against golden-pitch logarithmic, free-pitch logarithmic, Archimedean, quadratic-radius, power-law spiral, and constant-radius models. It uses five-fold rho holdouts and AICc, writes an assessment report and per-transition polar overlays to `<dataset_directory>/boundary_spiral_fit_assessment/`, and chooses the maximum transition from the observed coverage break (rather than fitting fragmented high-count boundaries). Crossing points are Delta-bracket midpoints; skipped count jumps and unobserved rho intervals are not interpolated.

```bash
julia --project=simulations/data_collection/hpc_compatible/boundary_search \
  simulations/data_processing/boundary_processing/fit_gap_boundary_spirals.jl <dataset_directory>
```

`analyze_cartesian_boundary_lines.py` (run after the Julia fit script; needs numpy/pandas/matplotlib) re-tracks the principal smooth boundary Δ_n(ρ) of each transition by continuity, fits straight lines Δ = c + gρ (equivalent to Archimedean spirals in the polar map), and analyses plateaus/steps of the slope g_n versus n. Output goes to `<dataset_directory>/boundary_cartesian_line_analysis/` (see its `report.md`).

```bash
python3 simulations/data_processing/boundary_processing/analyze_cartesian_boundary_lines.py <dataset_directory>
```

`analyze_gap_count_vs_delta.py` plots N_gaps against Delta with one line per rho, selects the decaying-branch data range, compares exponential, fixed-reciprocal (`n=A/Delta`), free-power and stretched forms per rho, and tests the rho-collapse and sawtooth link to the boundary-line analysis. Output goes to `<dataset_directory>/gap_count_vs_delta_analysis/` (see `report.md` and `reciprocal_fit_report.md`).

For the silver dataset, after the gap-count analysis and `analyze_rho_curve_shift.py`, run `python3 simulations/data_processing/boundary_processing/analyze_silver_boundary_scaling.py <dataset_directory>`. It uses that script's selected upper-decay crossings, compares fixed silver- and golden-quarter-turn pitch with free-pitch and Archimedean models, and writes slope-window sensitivity, a silver-period diagnostic, and silver-base coordinate plots to `silver_scaling_analysis/`. The quarter-turn convention is a visualization-dependent comparison, not a physical prediction; nearest-sample raster colors between measurements are not additional observations.

```bash
python3 simulations/data_processing/boundary_processing/analyze_gap_count_vs_delta.py <dataset_directory>
```

`analyze_rho_curve_shift.py` uses those survival-step CSVs to compare linear, logarithmic and curved shifts across rho, including higher-rho holdouts and shared-shape fits. It adds `rho_shift_*` tables and plots and `rho_curve_shift_report.md` to the same output directory. It requires numpy, pandas, matplotlib and scipy.

```bash
python3 simulations/data_processing/boundary_processing/analyze_rho_curve_shift.py <dataset_directory>
```

`analyze_linear_scale_exponential.py` fits the raw decaying-branch N_gaps(Delta) curves in linear count space to exponential and power-law forms, with contiguous-Delta cross-validation. See `linear_scale_exponential_report.md` in the analysis output directory.

```bash
python3 simulations/data_processing/boundary_processing/analyze_linear_scale_exponential.py <dataset_directory>
```

### 1. `plot_phase_boundary.jl` — Single Phase Diagram

Creates a complete phase diagram plot from all accumulated data in a run.

**Usage:**
```bash
julia plot_phase_boundary.jl <run_dir> [--iter N] [--save PATH] [--show]
```

**Arguments:**
- `<run_dir>` — Path to the dynamic search run output directory (contains `point_results_compact.csv`)
- `--iter N` — Use only data up to iteration N (default: all data)
- `--save PATH` — Save plot to file instead of displaying
- `--show` — Display plot interactively (default if no `--save`)

**Examples:**

View complete phase diagram:
```bash
julia plot_phase_boundary.jl ../../data_collection/hpc_compatible/dynamic_search_singlejob/runs/dynamic_mb_search_singlejob_20260920_171150 --show
```

Save after first 5 iterations:
```bash
julia plot_phase_boundary.jl ../../data_collection/hpc_compatible/dynamic_search_singlejob/runs/dynamic_mb_search_singlejob_20260920_171150 --iter 5 --save phase_iter5.png
```

### 2. `plot_phase_progression.jl` — Iteration Animation Frames

Creates individual plots for each iteration, showing how the boundary refines over time.

**Usage:**
```bash
julia plot_phase_progression.jl <run_dir> [--save OUTPUT_DIR] [--interval N]
```

**Arguments:**
- `<run_dir>` — Path to dynamic search run
- `--save OUTPUT_DIR` — Save all plots to directory (creates if needed)
- `--interval N` — Save every Nth iteration (default: 1, save all)

**Examples:**

Generate progression plots to directory:
```bash
julia plot_phase_progression.jl ../../data_collection/hpc_compatible/dynamic_search_singlejob/runs/dynamic_mb_search_singlejob_20260920_171150 --save ./phase_frames --interval 2
```

This creates `phase_iter_001.png`, `phase_iter_003.png`, etc., showing boundary refinement step-by-step.

## Data Format

### Input Files

The scripts read from the run directory structure:

```
run_directory/
├── point_results_compact.csv          # All evaluated points
├── iter_001/
│   ├── cells_input.csv               # Cells before refinement
│   ├── cells_next.csv                # Cells after refinement
│   └── cells_resolved.csv            # Fully resolved cells
├── iter_002/
│   ├── cells_resolved.csv
│   └── ...
└── ...
```

### `point_results_compact.csv` Format

| Column | Type | Description |
|--------|------|-------------|
| `point_key` | String | Format `rho\|u` (e.g., `1.5\|0.5`) |
| `phase_label` | Int | 0 = trivial, 1 = topological |
| `topo_fraction` | Float | Fraction of samples classified as topological |
| `invariant_mean` | Float | Mean spectral localiser invariant |
| `gap_min` | Float | Minimum gap across sampled positions |
| `...` | ... | Additional metrics |

## Coordinate Transformation

The scripts internally convert from (ρ, u) coordinates to (ρ, μ) by:

1. **From ρ to t₁, t₂:**
   - If `sweep_mode = :vary_t2`: `t₁ = 1.0`, `t₂ = ρ × t₁`
   - If `sweep_mode = :vary_t1`: `t₂ = 1.0`, `t₁ = t₂ / ρ`

2. **From u to μ:**
   ```
   μ_c(ρ) = 0.5 × 4 × t̄
   where t̄ = (1 - γ) × t₁ + γ × t₂
         γ = golden_ratio_conjugate ≈ 0.618
   μ = u × μ_c(ρ)
   ```

**Note:** To adjust these parameters (e.g., if the run used different settings), edit the constants at the top of each script:

```julia
const GAMMA = 2 / (1 + sqrt(5))  # From sequence
const T1_FIXED = 1.0              # From config
const T2_FIXED = 1.0
const SWEEP_MODE = :vary_t2
```

## Interpreting the Plots

### Boundary Location
- **Phase boundary** lies between red and blue point clouds
- Denser sampling near boundary = higher refinement resolution
- Sparse regions = low topological signal variability

### Point Density
- High density = algorithm identified complex region requiring refinement
- Low density = simple phase region, few boundary points needed

### Iteration Progression (with `plot_phase_progression.jl`)
- Early iterations: Coarse grid, large regions
- Later iterations: Dense boundary trace, coarse interiors
- Stable geometry = algorithm converged

## Requirements

Julia 1.7+ with packages:
- `CSV`
- `DataFrames`
- `Plots` (with compatible backend, e.g., GR or PyPlot)
- `Statistics` (stdlib)

Install if needed:
```julia
julia -e 'using Pkg; Pkg.add(["CSV", "DataFrames", "Plots"])'
```

## Customization

### Change Plot Style

Edit `create_plot()` function in either script to:
- Change colors: `color=:red` → any valid Plots.jl color
- Adjust transparency: `alpha=0.6` → `0.0` to `1.0`
- Modify marker: `markersize=3` → other values or `:circ`, `:square`, etc.
- Change plot size: `size=(900, 600)` → different dimensions

### Generate Contour Plot

To overlay a fitted surface instead of scatter:
```julia
# After loading data, fit a surface to the topological boundary
using Interpolations
# ... fit model
contour!(p, rhos_grid, mus_grid, boundary_surface)
```

(Example implementation available on request.)

## Troubleshooting

**"Results file not found"**
- Ensure `run_directory` is correct and contains `point_results_compact.csv`
- Run should be in progress or completed

**Plot appears empty**
- Check that `mu` values are being calculated correctly
- Verify constants match the actual run configuration

**Julia package not found**
- Install missing dependencies: `julia -e 'using Pkg; Pkg.add("PackageName")'`

## Contact

For modifications or new plotting needs, see the `standard_plotting.jl` utilities in the parent directory for common plotting helpers.
