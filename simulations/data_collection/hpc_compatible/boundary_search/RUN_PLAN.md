# Boundary-search rerun plan

This plan diagnoses the decrease in `N_gaps` with increasing rho at common Delta before committing to a full rerun. The diagnostic array configs use verbose storage and small rho sets; the two wider reruns use compact storage.

## Before submitting

Submit from `simulations/data_collection/hpc_compatible/boundary_search`. The array launcher has a default `--array=1-61`, so pass an explicit `sbatch --array=1-N` override matching each config's `fixed_values`. Create the log directory once:

```bash
mkdir -p logs
```

The commands below use the repository's example `compute` partition and `phys030424` account. Replace those with the allocation for your cluster if needed. Adjust the resources in `runscripts/boundary_array.sbatch` for the diagnostic or production workload. Do not edit a config after its Slurm array has been submitted.

Each task writes its effective config, planned fixed values, slice summaries, transition tables and onset brackets below `runs/`. Diagnostic configs also write per-slice `point_results.csv`, `predictions.csv` and `excluded_intervals.csv`. Compact production outputs keep equivalent tables in JLD2.

## 1. Check physical-mu resolution at a shared Delta

All three configs use Delta = 0.02, full baseline scans (`skip_trivial_interiors=false`) and the archived `user_defined` kappa of `1e-5`.

```bash
sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_mu_u_reference.jl

sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_mu_physical_spacing.jl

sbatch --partition=compute --account=phys030424 --array=1-2 \
  runscripts/boundary_array.sbatch config/diagnostics/array_mu_fine_validation.jl
```

The first run uses 10,001 points uniform in `u`. The second caps physical `mu` spacing at `2.4e-4`; the third uses `1.2e-4` at rho 3.4 and 4.0 as a denser check. These are comparison settings, not assumed final resolutions. Compare the gap counts and transition positions at each rho. If the fine check still changes the result, increase resolution for a further small check before moving on.

The spacing cap is useful here because the archived `mu_critical` range is about 2.0–5.71: a fixed `u` grid gives progressively coarser physical-`mu` spacing as rho rises. For the full array, the cap causes the baseline target to rise only as needed for this physical spacing, rather than starting at one million points everywhere.

## 2. Compare kappa after choosing a converged mu grid

The `array_mu_fine_validation.jl` output is the fixed-kappa reference. Compare it with the alternative prescription:

```bash
sbatch --partition=compute --account=phys030424 --array=1-2 \
  runscripts/boundary_array.sbatch config/diagnostics/array_kappa_delta_over_L.jl
```

Both use Delta = 0.02 and the same rho values and physical-mu spacing. The alternative uses `kappa_mode=:delta_over_L`, which gives `kappa=8e-5` for N = 500 at this Delta. Inspect whether counts and transition locations are stable. Do not combine multiple kappas into one `kappas` vector for this comparison: the classifier aggregates the invariant results across those samples.

## 3. Measure whether trivial-interior skipping helps

These runs sweep four linearly spaced Delta values from 0.03 to 0.02. The first three provide tracking history; the last reaches the common comparison point. The full-scan reference and skip-enabled runs use the same physical-mu spacing and kappa.

```bash
sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_skip_full_reference.jl

sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_skip_default.jl

sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_skip_tighter_padding.jl
```

Compare transition tables and `excluded_intervals.csv` against the full-scan reference. The tighter-padding variant tests whether slightly larger exclusions concentrate the baseline grid without losing transitions. Keep the default settings if it produces discrepancies or additional fallbacks.

Only after the skip-enabled results match the reference, test a lower baseline target to see whether skipping provides a runtime benefit:

```bash
sbatch --partition=compute --account=phys030424 --array=1-4 \
  runscripts/boundary_array.sbatch config/diagnostics/array_skip_reduced_budget.jl
```

This final variant uses 5,001 baseline points and tighter padding. Compare both its correctness and recorded `elapsed_seconds` with the full reference. Skipping redistributes the configured baseline target over retained regions; by itself it does not reduce that target.

## 4. Rerun the original parameter window

Do this after selecting the mu resolution, kappa, and skip settings from the diagnostic outputs. The supplied starting config uses the archived fixed kappa, 10,001 minimum baseline points, a `2.4e-4` physical-mu spacing cap, and the original rho/Delta window. If diagnostics support a different kappa or skip padding, update those values before submission.

```bash
sbatch --partition=compute --account=phys030424 --array=1-61 \
  runscripts/boundary_array.sbatch config/diagnostics/array_full_window_calibrated.jl
```

Monitor each task's `slice_summary.csv` and `onset_brackets.csv`; pending brackets mean the run did not fully resolve those frontiers. The `0.001` onset tolerance is retained because multi-count brackets continue to be refined to a single-count change by the search logic.

## 5. Optional lower-Delta continuation

Run this separately after the original window has passed the resolution and kappa checks. It samples seven rho anchors from 1.05 to 4.0 over Delta = 0.001 to 0.0005:

```bash
sbatch --partition=compute --account=phys030424 --array=1-7 \
  runscripts/boundary_array.sbatch config/diagnostics/array_lower_delta_continuation.jl
```

This is a pilot continuation, not a replacement for the full-rho dataset. Extend the rho list only if the resulting counts and onset brackets justify it.

## What to send back for analysis

Start with the run roots and, for the diagnostics, the per-task `array_values.txt`, `slice_summary.csv`, `transition_boundaries.csv`, `onset_brackets.csv`, and `point_results.csv`. Include `predictions.csv` and `excluded_intervals.csv` for the skip comparison. For compact full-window runs, the root summary/checkpoint JLD2 files and CSV tables are sufficient to start; there is no need to upload every slice file unless a specific slice needs investigation.
