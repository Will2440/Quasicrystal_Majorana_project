# Boundary-search rerun plan

This plan diagnoses the decrease in `N_gaps` with increasing rho at common Delta before committing to a full rerun. The diagnostic array configs use verbose storage and small rho sets; the two wider reruns use compact storage.

## Before submitting

The diagnostic configs are automatically submitted with the correct array bounds by `runscripts/submit_diagnostic_array.sh`: it evaluates each config in count-only mode, reads the length of its `fixed_values`, and submits `--array=1-N`. It does not launch a simulation during this count pass. This helper supports only configs under `config/diagnostics/`; other array configs still require a manual `--array` value. Optional arguments after the config path are forwarded to `sbatch`, so you can set the partition/account there. The lower-level `boundary_array.sbatch` launcher itself does not infer a range.

Diagnostic tasks use the dedicated `runscripts/boundary_diagnostic_array.sbatch` allocation:

| Resource | Default | Rationale |
| --- | ---: | --- |
| CPUs per task | 12 | Reduces per-task CPU demand for queue placement; Julia uses these as threads and the evaluator caps concurrent workers to the thread count. |
| Wall time | 15 minutes | Intended for the one-Delta and short skip-comparison diagnostics; longer continuation runs override it below. |
| Memory | 100 GB | Retains the existing conservative memory ceiling; the workload uses sparse matrices, but no diagnostic-run memory profile is available yet. |

The previous `array_task_config_uVarLTol.jl` run requested 32 CPUs and 24 hours. In the logs, planned slices of about 1,000,000 points took roughly 2–3 minutes, while slices of about 6,200,000 points took roughly 17–23 minutes. Thirteen available task logs ended with Slurm time-limit cancellations; task 14 was still progressing beyond 21 hours in the captured logs. That run used a 1,000,001-point baseline with scaling, whereas these diagnostic configs use 10,001 baseline points and a physical-mu spacing cap.

Step 1 measured actual per-task wall times of about 14–37 seconds, including storage, for 10,001–114,166 baseline points. This supports a 15-minute default for one-Delta and short comparison jobs. Allow **2 hours** for the full-window and lower-Delta continuation arrays to cover onset probes and task-to-task variation. Override the default by adding `--time=02:00:00` after the config path in those submit commands. These are conservative wall-time caps, not expected runtimes. Override resources if your scheduler/account requires it, and compare actual `elapsed_seconds` and progress logs before expanding the allocations.

Load Julia 1.10.3 and submit from `simulations/data_collection/hpc_compatible/boundary_search`:

```bash
module load languages/julia/1.10.3
```

The commands below use the repository's example `compute` partition and `phys030424` account. Replace those with the allocation for your cluster if needed. The helper creates `logs/` before submission. Do not edit a config after its Slurm array has been submitted.

Each task writes its effective config, planned fixed values, slice summaries, transition tables and onset brackets below `runs/`. Diagnostic configs also write per-slice `point_results.csv`, `predictions.csv` and `excluded_intervals.csv`. Compact production outputs keep equivalent tables in JLD2.

## 1. Check physical-mu resolution at a shared Delta

All three configs use Delta = 0.02, full baseline scans (`skip_trivial_interiors=false`) and the archived `user_defined` kappa of `1e-5`.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu_u_reference.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu_physical_spacing.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu_fine_validation.jl \
  --partition=test --account=phys030424
```

The first run uses 10,001 points uniform in `u`. The second caps physical `mu` spacing at `2.4e-4`; the third uses `1.2e-4` at rho 3.4 and 4.0 as a denser check.

Step 1 results:

| rho | Uniform `u`, 10,001 points | `mu` spacing <= `2.4e-4` | `mu` spacing <= `1.2e-4` | `mu` spacing <= `6e-5` |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | 46 | 47 | 47 | — |
| 3.6 | 40 | 44 | — | — |
| 3.8 | 32 | 38 | — | 38 |
| 4.0 | 25 | 31 | 32 | 32 |

The coarser uniform-`u` grid increasingly undercounts toward high rho. Physical-mu spacing recovers gaps, including one narrow interval at rho 4.0 near `mu=6.03272–6.03284`. The extra-fine run keeps the counts at 38 (rho 3.8) and 32 (rho 4.0). At rho 3.8, all 75 transition brackets overlap the `2.4e-4` result; at rho 4.0, all 63 overlap the `1.2e-4` result. Thus, the extra interval persists; counts are directly stable from `1.2e-4` to `6e-5` at rho 4.0 and from `2.4e-4` to `6e-5` at rho 3.8. Use `1.2e-4` as the working spacing for the next comparisons; no additional halving is indicated by these tests.

The completed extra-fine check was:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu_extra_fine_validation.jl \
  --partition=test --account=phys030424
```

Resolution explains some of the apparent dropoff, but the remaining decrease from 47 gaps at rho 3.4 to 32 at rho 4.0 persists at the tested resolutions. Step 2 can now test kappa without changing the mu spacing. The supplied kappa, full-window, and lower-Delta configs all use `1.2e-4`.

The spacing cap is useful here because the archived `mu_critical` range is about 2.0–5.71: a fixed `u` grid gives progressively coarser physical-`mu` spacing as rho rises. For the full array, the cap causes the baseline target to rise only as needed for this physical spacing, rather than starting at one million points everywhere.

## 2. Compare kappa after choosing a converged mu grid

Use the fixed-kappa `1.2e-4` results as the reference and compare them with the alternative prescription:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_delta_over_L.jl \
  --partition=test --account=phys030424
```

Both use Delta = 0.02 and the same rho values and physical-mu spacing. In the implementation, `kappa_mode=:delta_over_L` is exactly `2*Delta/N`, giving `kappa=8e-5` for N = 500 at this Delta. Do not combine multiple kappas into one `kappas` vector: the classifier aggregates the invariant results across those samples.

### Step 2 results and follow-up

The `delta_over_L` run completed without fallbacks or exclusions, but its results differ strongly from the fixed `kappa=1e-5` reference:

| rho | `kappa=1e-5` gaps / transitions | `kappa=8e-5` gaps / transitions |
| ---: | ---: | ---: |
| 3.4 | 47 / 93 | 20 / 38 |
| 4.0 | 32 / 63 | 13 / 24 |

Both use the same physical-mu resolution and the same rho/Delta points, so this change is not explained by the scan grid. The classification at the low-mu edge also flips, indicating a substantial change in the detected phase structure rather than small boundary shifts.

Do not treat the higher count at `kappa=1e-5` as better: a kappa below the spectral-localizer lower bound can create extra, spurious gaps. The physically motivated bound is approximately `2*E_bulk(mu)/L`; `2*Delta/L` is the current low-cost estimate for it. Here the code's `delta_over_L` mode already implements the estimate `2*Delta/N`, so `8e-5` is the bound-based candidate in this test, not a below-bound value. Because the critical bound varies with mu, a single kappa used across the full mu scan must be checked across that range (ideally against the most demanding relevant bulk gap). The large count difference shows the consequence of using the much smaller historical `1e-5` value; it does not establish that either count is correct by itself.

Check whether the candidate remains stable slightly above the estimate using separate single-kappa runs at the same two rho endpoints:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_user_1e-4.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_user_1_2e-4.jl \
  --partition=test --account=phys030424
```

These test `1e-4` and `1.2e-4`, 1.25x and 1.5x the `2*Delta/N` estimate. Look for stable counts and transition brackets between the `8e-5` candidate and these modestly larger values; do not seek the largest gap count by lowering kappa. If results keep changing above the estimate, estimate `E_bulk(mu)` on a small set of relevant mu values and refine the physically allowed range before proceeding.

Only after checking that the bound-based candidate is usable should Step 3 run. Set its full-scan and skip-enabled configs to the selected kappa so the skipping comparison remains controlled; also carry that kappa into the full-window config.

## 3. Measure whether trivial-interior skipping helps

These runs sweep four linearly spaced Delta values from 0.03 to 0.02. The first three provide tracking history; the last reaches the common comparison point. The full-scan reference and skip-enabled runs use the same physical-mu spacing and kappa.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_skip_full_reference.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_skip_default.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_skip_tighter_padding.jl \
  --partition=test --account=phys030424
```

Compare transition tables and `excluded_intervals.csv` against the full-scan reference. The tighter-padding variant tests whether slightly larger exclusions concentrate the baseline grid without losing transitions. Keep the default settings if it produces discrepancies or additional fallbacks.

Only after the skip-enabled results match the reference, test a lower baseline target to see whether skipping provides a runtime benefit:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_skip_reduced_budget.jl \
  --partition=compute --account=phys030424
```

This final variant uses 5,001 baseline points and tighter padding. Compare both its correctness and recorded `elapsed_seconds` with the full reference. Skipping redistributes the configured baseline target over retained regions; by itself it does not reduce that target.

## 4. Rerun the original parameter window

Do this after selecting the mu resolution, kappa, and skip settings from the diagnostic outputs. The supplied starting config uses the archived fixed kappa, 10,001 minimum baseline points, a `2.4e-4` physical-mu spacing cap, and the original rho/Delta window. If diagnostics support a different kappa or skip padding, update those values before submission.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_full_window_calibrated.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

Monitor each task's `slice_summary.csv` and `onset_brackets.csv`; pending brackets mean the run did not fully resolve those frontiers. The `0.001` onset tolerance is retained because multi-count brackets continue to be refined to a single-count change by the search logic.

## 5. Optional lower-Delta continuation

Run this separately after the original window has passed the resolution and kappa checks. It samples seven rho anchors from 1.05 to 4.0 over Delta = 0.001 to 0.0005:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_lower_delta_continuation.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

This is a pilot continuation, not a replacement for the full-rho dataset. Extend the rho list only if the resulting counts and onset brackets justify it.

## What to send back for analysis

Start with the run roots and, for the diagnostics, the per-task `array_values.txt`, `slice_summary.csv`, `transition_boundaries.csv`, `onset_brackets.csv`, and `point_results.csv`. Include `predictions.csv` and `excluded_intervals.csv` for the skip comparison. For compact full-window runs, the root summary/checkpoint JLD2 files and CSV tables are sufficient to start; there is no need to upload every slice file unless a specific slice needs investigation.
