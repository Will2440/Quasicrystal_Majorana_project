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

### Complete Step 2 results and follow-up

The full kappa sweep completed without fallbacks or exclusions; all listed transition refinements converged. Each task took about 22–26 seconds at the same physical-mu spacing.

| kappa | Basis | rho 3.4 gaps / transitions | rho 4.0 gaps / transitions |
| ---: | --- | ---: | ---: |
| `1e-5` | Historical fixed value | 47 / 93 | 32 / 63 |
| `2e-5` | Below `2*Delta/N` | 37 / 73 | 27 / 52 |
| `4e-5` | Below `2*Delta/N` | 27 / 53 | 22 / 42 |
| `8e-5` | `2*Delta/N` estimate | 20 / 38 | 13 / 24 |
| `8.5e-5` | 1.0625x estimate | 20 / 38 | 13 / 24 |
| `9e-5` | 1.125x estimate | 19 / 36 | 13 / 24 |
| `1e-4` | 1.25x estimate | 17 / 32 | 13 / 24 |
| `1.2e-4` | 1.5x estimate | 15 / 28 | 11 / 20 |

The downward count trend as kappa rises is consistent with the warning that very small kappa can overcount; it is not a reason to choose the smallest kappa. The below-estimate runs document that behavior but are not candidates for production.

The `8.5e-5` and `9e-5` follow-ups do **not** establish one stable topology across both rho endpoints:

- At rho 4.0, the count remains 13 gaps / 24 transitions from `8e-5` through `1e-4`. The physical-mu transition brackets match pairwise across `8e-5`, `8.5e-5`, and `9e-5` (24/24 at each adjacent comparison); their largest center shift is about `1.2e-4`, at the bracket-resolution scale. From `9e-5` to `1e-4`, only 20/24 brackets overlap, so equal counts alone do not establish boundary-position stability.
- At rho 3.4, `8e-5` and `8.5e-5` both report 20 gaps / 38 transitions, but only 32/38 transition brackets overlap. Raising kappa to `9e-5` changes the result to 19 gaps / 36 transitions; the pair near `mu=3.2920` and `3.2927` at `8.5e-5` is absent. Other transitions near `mu=3.52` and `4.70` also shift.

Here, bracket matching compares the closed physical-mu intervals in `transition_boundaries.csv`; endpoint-touching intervals count as overlap. This makes the rho-4 agreement just above the estimate encouraging, but the rho-3.4 sensitivity prevents selecting a common production kappa from these runs. At `1.2e-4`, counts decrease further at both endpoints. These results and the overall analysis aims are tracked in [FINDINGS.md](FINDINGS.md).

**Next run: continue Step 2 with mu=0-guided kappa values.** Use the sampled rho-Delta surface in [FINDINGS.md](FINDINGS.md) as the current guide; do not add a mu-resolved eigensolve at this stage. At Delta = 0.02, test approximately `5.31e-6` and `8.0e-6` at rho = 3.4, and `2.36e-6` and `3.54e-6` at rho = 4.0. Compare transition structure with the existing `1e-5` reference. Treat near-zero modes as possible mid-gap phason modes and smooth/interpolate those samples where appropriate. Do not choose kappa by maximizing counts or submit the skip/full-window comparisons until a physically credible kappa range is established.

The following four commands ran full baseline scans at one rho and one kappa, using Delta = 0.02 and the `1.2e-4` physical-mu spacing cap. They are retained for reproducibility. Each creates a single-task Slurm array; the diagnostic launcher uses its 12-CPU, 100-GB, 15-minute default allocation.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho3_4_5_307e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho3_4_7_96e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho4_2_362e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho4_3_542e-6.jl \
  --partition=test --account=phys030424
```

Step 2.1 results:

| rho | kappa proxy | Gaps / transitions | 1.5x proxy | Gaps / transitions | `1e-5` reference | Gaps / transitions |
|---:|---:|---:|---:|---:|---:|---:|
| 3.4 | `5.307e-6` | 49 / 97 | `7.961e-6` | 51 / 101 | `1e-5` | 47 / 93 |
| 4.0 | `2.362e-6` | 52 / 103 | `3.542e-6` | 49 / 97 | `1e-5` | 32 / 63 |

All four completed without fallbacks or exclusions, and all transition refinements converged (about 24–26 seconds per task). The count dropoff disappears at the proxy values, but the count responds non-monotonically to kappa between rho endpoints and transition structure still differs from the `1e-5` reference. See [FINDINGS.md](FINDINGS.md) for bracket-overlap analysis.

### Step 2.2 — refine the kappa bracket

These four next configs again use full baseline scans at Delta = 0.02 with physical-mu spacing capped at `1.2e-4`. They test 1.25x and 1.75x the proxy at rho = 3.4, and 2x and 3x at rho = 4.0, filling the kappa intervals toward the `1e-5` reference.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho3_4_6_634e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho3_4_9_287e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho4_4_723e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_kappa_mu0_rho4_7_085e-6.jl \
  --partition=test --account=phys030424
```

Step 2.2 results:

| rho | kappa | Gaps / transitions |
|---:|---:|---:|
| 3.4 | `6.634e-6` | 51 / 101 |
| 3.4 | `9.287e-6` | 49 / 97 |
| 4.0 | `4.723e-6` | 43 / 85 |
| 4.0 | `7.085e-6` | 38 / 75 |

All four runs completed with no fallbacks or exclusions, all sampled points were baseline points, and the transition rows report `converged = true`; wall times were 23–25 seconds. At rho = 3.4, `6.634e-6` and the Step 2.1 value `7.961e-6` both give 51 gaps and share 96/101 transition brackets. At rho = 4.0, counts decline as kappa rises, so the endpoint still needs a closer sample near its mu=0 proxy. Full interpretation is in [FINDINGS.md](FINDINGS.md).

### Step 2.3 — test spatial consistency at rho = 4.0

The current boundary-search config evaluates one localiser position at the chain midpoint. This diagnostic uses three x0 positions over the central quarter of the N = 500 chain (`x0_alpha = 0.125`), with the same full-scan mu spacing and the rho = 4.0 mu=0 kappa proxy used in Step 2.1. The default 0.5 `topological_fraction` makes the phase label a majority vote; inspect pointwise `topo_fraction` and invariant ranges to detect disagreements rather than relying on the resulting gap count alone.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_x0_rho4_3_positions.jl \
  --partition=test --account=phys030424
```

Step 2.3 result: the three-position run reports 53 gaps / 105 transitions, versus 52 / 103 for the center-only run. `topo_fraction` is fractional at 127/57,084 samples (45 at 1/3, 82 at 2/3), but the majority label differs from center-only at only four sampled mu values. All 103 center-only transition brackets match the spatial run. The two additional transitions form a single-grid-point topological island near mu = 6.03446; its brackets meet and it is not resolved at the current `1.2e-4` spacing. The task took 33.7 seconds.

Step 2.4 result: the rho = 4.0 center-only midpoint at `2.952e-6` gives 49 gaps / 97 transitions, matching the `3.542e-6` run at all 97 transition brackets. The `2.362e-6` proxy gives 52 gaps / 103 transitions, with 97 brackets shared with the midpoint. This suggests a candidate count-and-position plateau from `2.952e-6` to `3.542e-6`, but the spatially sensitive one-point feature still needs resolution. Full analysis is in [FINDINGS.md](FINDINGS.md).

### Step 2.5 results — fine local spatial scan

The three-position local scan covered mu = 6.03243–6.03700 with 301 baseline points, `2e-5` maximum mu spacing, no exclusions/fallbacks and a wall time of 11.4 seconds. It resolves two majority-topological intervals: mu = 6.032673–6.032902 (16 samples) and 6.034348–6.034470 (9 samples). Both have `topo_fraction = 2/3` throughout, so one of the three x0 positions disagrees. The second interval has width about `1.37e-4`; it is not just a single-grid-point artifact, but it is narrow and spatially nonuniform. See [FINDINGS.md](FINDINGS.md).

### Step 2.6 results — five-position vote stability

The five-position local scan has the same majority labels and all four transition brackets as the three-position scan. In the first island, the majority is 3/5 throughout all 16 samples. In the second, it is 3/5 for three samples and 4/5 for six; neither island is unanimous across positions. The task took 11.7 seconds, with no exclusions or fallbacks. This supports a stable majority classification under the added positions, but confirms spatially mixed localizer labels within the islands.

### Step 2.7 results — full-window five-position midpoint

At rho = 4.0 and kappa = `2.952e-6`, the five-position scan gives 50 gaps / 99 transitions, versus 49 / 97 center-only. All 97 center-only transition brackets overlap one-to-one; the extra pair creates a narrow majority-topological interval near mu = 6.03446. Only two point labels differ from center-only, and 185/57,084 points have mixed x0 classifications. The task used the full 57,084-point baseline with no fallbacks or exclusions and took 41.4 seconds. This is broadly consistent with center-only, but the high-mu feature appears at both proxy and midpoint kappa.

### Step 2.8–2.9 results — five-position midpoint and upper plateau

The fine local scan at kappa = `2.952e-6` resolves the second majority-topological interval over 7 samples (mu = 6.034363–6.034454; about `1.07e-4` wide), with 3/5 x0 positions supporting it throughout. The nearby interval spans 14 samples at 3/5. The full-window scan at kappa = `3.542e-6` also gives 50 gaps / 99 transitions, with all 99 brackets matching the midpoint five-position run. Relative to the center-only result at this kappa, 97/97 brackets match and the multi-position result adds the narrow high-mu island. There are 236 mixed-position samples, no fallbacks or exclusions, and the task took 43.4 seconds.

The five-position majority topology is stable across the candidate kappa interval `2.952e-6`–`3.542e-6`, although the high-mu island is majority-only rather than unanimous.

### Step 2.10 — map spatial behavior through intermediate rho values

At Delta = 0.02, sample the rho-dependent proxy at 1.25x using the existing mu=0 gap grid. The rho = 3.4 center-only result already exists at `6.634e-6`; add its five-position counterpart. At rho = 3.6 and 3.8, pair a center-only run with a five-position run using identical kappa so both spatial vote fractions and boundary shifts can be measured. The rho = 4.0 five-position result at `2.952e-6` is already available.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_x0_rho3_4_5_positions_kappa_6_634e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_center_rho3_6_kappa_5_019e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_x0_rho3_6_5_positions_kappa_5_019e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_center_rho3_8_kappa_3_832e-6.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_x0_rho3_8_5_positions_kappa_3_832e-6.jl \
  --partition=test --account=phys030424
```

These are five independent one-task arrays and may be submitted in parallel if queue capacity allows. Compare center and five-position counts, transition brackets and `topo_fraction` at each rho. Use the results to decide whether the rho = 4.0 spatial effect generalizes and whether to proceed with a five-position full-scan/skip comparison. Keep lower-Delta runs secondary until this rho profile is assessed.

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
