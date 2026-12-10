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

Step 1 measured actual per-task wall times of about 14–37 seconds, including storage, for 10,001–114,166 baseline points. This supports a 15-minute default for one-Delta and short comparison jobs. The overnight Gate D Delta meshes later showed that adaptive onset refinement can make a multi-Delta task exceed even 1–2 hours. Therefore, a 2-hour allocation is **not** a safe general estimate for full-window or lower-Delta arrays; benchmark the exact config and inspect its progress logs before submitting a broad array.

Load Julia 1.10.3 and submit from `simulations/data_collection/hpc_compatible/boundary_search`:

```bash
module load languages/julia/1.10.3
```

The commands below use the repository's example `compute` partition and `phys030424` account. Replace those with the allocation for your cluster if needed. The helper creates `logs/` before submission. Do not edit a config after its Slurm array has been submitted.

Each task writes its effective config, planned fixed values, slice summaries, transition tables and onset brackets below `runs/`. Diagnostic configs also write per-slice `point_results.csv`, `predictions.csv` and `excluded_intervals.csv`. Compact production outputs keep equivalent tables in JLD2.

Slurm stdout is flushed as progress is written. Logs distinguish requested `frontier=i/N` slices from adaptive `onset_probe=k/budget` scans, show progress/throughput and ETA for the known planned points of the current slice, and report each probe's parent bracket, endpoint gap counts, unresolved bracket count, and width. This ETA is **not** a whole-run estimate: the number of adaptive probes depends on the gap-count changes discovered during the run. A root checkpoint is saved after each frontier and its associated onset refinement finishes, so it can lag the latest per-slice output while a frontier is still being refined; use the live log to diagnose that interval.

## 1. Check physical-mu resolution at a shared Delta

All three configs use Delta = 0.02, full baseline scans (`skip_trivial_interiors=false`) and the archived fixed kappa of `1e-5`.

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

Both use Delta = 0.02 and the same rho values and physical-mu spacing. In the implementation, `kappa_mode=:two_delta_over_N` is exactly `2*Delta/N`, giving `kappa=8e-5` for N = 500 at this Delta. Do not combine multiple kappas into one `kappas` vector: the classifier aggregates the invariant results across those samples.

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

**Historical note:** The mu=0-guided fixed-kappa comparisons described here have been completed. The active next test is the surface-mode mu-resolution comparison under revised Gate C below; keep kappa prescribed by the surface rather than tuning it to maximize counts.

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

Step 2.10 result: all runs completed with no exclusions or fallbacks. At rho = 3.4, 3.6 and 3.8, five positions preserve all 101, 107 and 103 center-only transition brackets, respectively, and add exactly one gap (two transitions). Each added interval is a single coarse-grid sample with `topo_fraction = 0.6` (3/5 x0 positions). Its transition centers move from mu ≈ 5.20418/5.20442 to 5.48044/5.48056 to 5.75717/5.75729. Mixed-position classifications occur at 398/49,667, 273/52,139 and 218/54,611 samples (0.80%, 0.52% and 0.40%). Five-position scans take 37.6–43.2 s, about 1.6–1.7x the center-only time. The added high-mu island is systematic across rho but remains spatially mixed; see [FINDINGS.md](FINDINGS.md).

### Step 2.11 — refine the intermediate-rho majority islands (deferred)

Resolve each one-sample island from Step 2.10 with five x0 positions, the same kappa and a 2e-5 physical-mu spacing cap. These three local scans use ranges centered on the measured island and can be submitted independently:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_refine_gap_rho3_4_5_positions.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_refine_gap_rho3_6_5_positions.jl \
  --partition=test --account=phys030424

runscripts/submit_diagnostic_array.sh config/diagnostics/array_spatial_refine_gap_rho3_8_5_positions.jl \
  --partition=test --account=phys030424
```

These scans would check whether each interval persists over multiple fine-grid samples, its transition width, and whether support remains 3/5. The corresponding rho = 4.0 refinement already finds a narrow interval with 3/5 support. This is a secondary spatial-characterization question and does not resolve the main count-dropoff or kappa-surface questions; defer these commands for now.

## Revised diagnostic gates — fixed mu=0 kappa prescription

The working assumption is that `kappa = 2*E_bulk_proxy(mu=0)/N` is the lower-bound prescription at each `(rho, Delta)`. Kappa can move signature zero crossings in mu and move gap-onset locations in rho-Delta; those shifts are expected consequences of the prescription, not by themselves evidence of a search error. Future convergence comparisons should hold the prescribed kappa fixed and vary the search resolution/settings. Do not select kappa by maximizing counts or by requiring transition positions to coincide across different kappas.

### Gate A — quality-check the full base-mesh kappa surface

The 671-point mu=0 grid for the configured base mesh is complete. Its raw data are [`samples.csv`](../../local_machine/results/kappa_bound_mu0_2026-12-09-14-05-50/samples.csv), with method/grid details in [`metadata.txt`](../../local_machine/results/kappa_bound_mu0_2026-12-09-14-05-50/metadata.txt). Fourteen exact overlaps with the earlier pilot reproduce identically. However, 91 points have `positive_2 < 1e-10`, all at Delta >= 0.074679; preserve these as flagged mid-gap/near-zero samples and do not pass their raw near-zero kappa values to the search.

An exact Delta = 0.02 slice across all 61 rho anchors is also complete: [`samples.csv`](../../local_machine/results/kappa_bound_mu0_2026-12-09-15-11-49/samples.csv) and [`metadata.txt`](../../local_machine/results/kappa_bound_mu0_2026-12-09-15-11-49/metadata.txt). All second-positive values are nonzero above `1e-10`, and the seven prior overlapping samples reproduce to floating-point precision. The combined runtime surface is [`kappa_mu0_surface_N500.csv`](data/kappa_mu0_surface_N500.csv); it retains the raw flags and uses `positive_3` at the 91 near-zero cells. Its local log-Delta interpolation was checked against withheld direct samples. The full grid script is [`kappa_bound_mu0_grid.jl`](../../local_machine/kappa_bound_mu0_grid.jl).

### Gate B — provide per-`(rho, Delta)` kappa to the search

The runner now supports `:fixed`, `:two_delta_over_N`, and `:mu0_surface`. The surface lookup uses both rho and Delta, is cached for each run, records the selected value in point and slice outputs, and errors outside its calibrated domain. Keep one selected kappa per evaluated parameter point; the classifier aggregates entries passed together in a `kappas` vector.

### Gate C — establish mu-grid convergence at fixed kappa

**Completed exact-slice test:** the surface-mode arrays ran full baseline scans with `skip_trivial_interiors=false` at Delta = 0.02 and rho = 3.4, 3.8 and 4.0. This exact surface slice avoided Delta interpolation. All six tasks completed:

| rho | kappa | 1.2e-4 gaps / transitions | 6e-5 gaps / transitions | coarse brackets matched |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | `5.307055427e-6` | 48 / 97 | 49 / 99 | 97 / 97 |
| 3.8 | `3.065521930e-6` | 53 / 107 | 53 / 107 | 107 / 107 |
| 4.0 | `2.361629269e-6` | 51 / 103 | 53 / 107 | 103 / 103 |

Every coarse transition bracket persists at the finer cap. The finer scans add one transition pair at rho = 3.4 and two at rho = 4.0, each enclosing only one grid sample; do not treat these as resolved features. Rho = 3.8 is stable. The apparent count decline from 3.8 to 4.0 disappears at `6e-5`, but refine the two affected rho values once more before accepting convergence. Archived fixed-kappa summaries at rho = 3.4 and 4.0 are each one count higher than the bounded-interior count recomputed from their stored labels; the stored labels and transition brackets themselves match exactly.

**Completed refinement:** the `3e-5` full scans at rho = 3.4 and 4.0 reproduce the `6e-5` counts and all same-orientation transition brackets (99/99 and 107/107 overlaps). No points were predicted or excluded. The rho = 3.4 trivial-phase interval now has three adjacent samples, and the first rho = 4.0 topological island has two. Both are supported at this resolution. The second rho = 4.0 island near `mu = 6.014978` is confirmed as a finite-width feature by the targeted local scan below.

**Completed local refinement:** the targeted rho = 4.0 scan at `mu ~= 6.0144–6.0155` found two converged transitions at `6.0149511516` and `6.0149786516`, with disjoint brackets only `3.4375e-8` wide. The finite topological island between them is about `2.75e-5` wide and contains 13 baseline samples at the local `~2.2e-6` spacing. The cropped scan's `gap_count=0` is not a full-window gap count and does not contradict the island: its bounded-gap counter omits an interval that reaches the scan's upper endpoint. The task evaluated 513 points total and took 12.15 seconds.

**Completed lower-Delta comparison:** at Delta = 0.001, the `6e-5` and `3e-5` arrays ran full scans at rho = 3.4, 3.8 and 4.0 with exact surface kappas. Counts changed from 17/7/3 to 19/15/15 gaps as rho increases; the finer scans add 2/8/12 gaps. The rho = 3.8 and 4.0 coarse transition brackets all persist, but the additional fine-grid topological islands are each one baseline sample wide. At rho = 3.4, two coarse features disappear and four new one-sample islands appear. Thus the apparent high-rho drop is strongly resolution-sensitive, but counts are not yet converged.

The transition tables mark every edge `converged=true`, but each has `refinement_iters=0`: the default `transition_u_tol=1e-4` is too loose to refine a grid cell at these spacings. Do not treat the one-cell islands or counts as settled.

**Completed `1.5e-5` test:** the full-window scans used transition tolerance `1e-7` at all three rho values. Counts rose to 22/21/20 gaps at rho = 3.4/3.8/4.0. Every prior `3e-5` transition bracket persisted, and each finer task bisected all transitions to at most `4.69e-7` in physical mu. The new scan found 3/6/5 additional single-baseline-sample islands, so counts remain resolution-sensitive despite precise brackets. The apparent decline from rho = 3.4 to 4.0 is down to two gaps, but is not yet converged.

**Completed paired refinement:** the `7.5e-6` and `3.75e-6` full-window arrays agree:

| rho | gaps / transitions at both caps | brackets matched |
| ---: | ---: | ---: |
| 3.4 | 22 / 46 | 46 / 46 |
| 3.8 | 23 / 48 | 48 / 48 |
| 4.0 | 22 / 46 | 46 / 46 |

All boundaries were bisected to a maximum physical-mu bracket width of `4.69e-7`, and no features are unique to either grid. At rho = 3.8 and 4.0, each scan confirms two islands absent at `1.5e-5`; rho = 3.4 is unchanged. This passes the operational mu-convergence criterion at Delta = 0.001 for these representative rho values. The large count drop at high rho is not present at this resolution.

Use `mu_baseline_spacing_max=7.5e-6` and `transition_u_tol=1e-7` as the reference settings for Gate D. Do not blanket-refine further at these anchors unless the rho-Delta mesh test reveals new or inconsistent transitions.

### Gate D — establish rho-Delta mesh convergence at fixed kappa

Use the Gate C mu settings throughout (`7.5e-6` physical-mu cap, `1e-7` transition tolerance, `kappa_mode=:mu0_surface`, and `skip_trivial_interiors=false`). These compact-storage diagnostics do not omit the point results; the run summary and slice tables are stored in JLD2.

**Completed:** the production rho mesh from 3.4 to 4.0 at Delta = 0.001 returned 13/13 completed tasks. Counts range from 21 to 24 gaps and vary non-monotonically; see the Gate D table in [`FINDINGS.md`](FINDINGS.md). These single-slice jobs took about 3.5 minutes each. The test partition was a practical choice despite max-user-resource throttling: its queue was shorter, and all tasks were far below the one-hour limit.

At fixed Delta, the rho = 3.80 island is verified at both `1.875e-6` and `9.375e-7`; its 24-gap transition set is unchanged to floating-point precision. The remaining issue is spatial: center-only scans give 24→23 gaps from rho = 3.60→3.65, while the three-position majority scans give 6→6. Since `x0_count` changes the measured observable, neither result can silently replace the other as the full-sweep reference. See [`FINDINGS.md`](FINDINGS.md).

**Completed:** the deep-epsilon/localizer-spectrum probe ran all 3,872 center-site evaluations. At `Delta=0.001`, rho = 2–4 show isolated positive labels at epsilon powers around `1e-28`, but these labels switch back to trivial at neighboring epsilon values while the four reported localizer eigenvalues barely change. See [`FINDINGS.md`](FINDINGS.md). The minimum-epsilon summaries are not validated physical thresholds.

**Completed pointwise HPC validation; full-window map pending.** The attached Kitaev symmetry notebook identifies the real-hopping, real-pairing (`theta=0`) chain as BDI with an integer invariant, but does not state that every quasiperiodic `(rho, Delta)` point must be topological at `mu=0`. The existing findings' topological expectation is therefore treated as a hypothesis, not a premise. The completed diagnostics compare production results with dense same-matrix inertia, inspect the open-chain BdG spectrum and edge weights, test x0/kappa and epsilon sensitivity, and check finite-size trends. A separate rho-array is still needed to map the complete calibrated rho-Delta window at `mu=0`.

The pointwise script is [`mu0_independent_crosscheck.jl`](optimisation_notes/mu0_independent_crosscheck.jl); each case writes a checkpointed `case_summary.csv`, `localizer_spectrum.csv`, and, for the BdG suites, `bdg_spectrum.csv`, plus metadata. Its suites are:

- `anchor`: 18 low-Delta exact-zero cases across rho = 2, 3, 4 and six surface-relative kappas, plus 16 exact-zero BdG/localizer controls across rho = 1, 2, 3, 4 and four Delta values.
- `spatial`: 36 exact-zero cases at three x0 sites, four kappa factors, and rho = 2, 3, 4.
- `epsilon`: 240 exact-zero and signed-epsilon cases, including the previous `1e-30`–`1e-10` probe values and a physically resolvable signed ladder through `1e-8`.
- `finite_size`: 24 exact-zero cases at N = 250, 500, 1000, 2000, using both the N-scaled N=500 surface and the direct finite-N `2*E_bulk_proxy/N` prescription. Each BdG spectrum is computed once per `(rho,N)` and reused for both kappa choices.

The pointwise run commands are:

```bash
runscripts/mu0_independent_crosscheck.sbatch anchor
runscripts/mu0_independent_crosscheck.sbatch spatial
runscripts/mu0_independent_crosscheck.sbatch epsilon
runscripts/mu0_independent_crosscheck.sbatch finite_size
```

Submit those with the test allocation after loading Julia and creating `logs/`:

```bash
module load languages/julia/1.10.3
mkdir -p logs
sbatch --partition=test --account=phys030424 --time=01:00:00 \
  runscripts/mu0_independent_crosscheck.sbatch anchor
sbatch --partition=test --account=phys030424 --time=01:00:00 \
  runscripts/mu0_independent_crosscheck.sbatch spatial
sbatch --partition=test --account=phys030424 --time=01:00:00 \
  runscripts/mu0_independent_crosscheck.sbatch epsilon
sbatch --partition=test --account=phys030424 --time=01:00:00 \
  runscripts/mu0_independent_crosscheck.sbatch finite_size
```

The full calibrated surface mesh uses [`mu0_surface_mesh.jl`](optimisation_notes/mu0_surface_mesh.jl). Its `dense` mode scans the 61 calibrated rho anchors against the union of the 12 calibrated Delta nodes and 51 log-spaced values from `0.001` to `1.0` (61 Delta values per rho; 3,721 `(rho, Delta)` points total). Each task evaluates exact `mu=0` using the prescribed `:mu0_surface` kappa, writes per-rho point results and Delta transition brackets, and checkpoints each point. The array is serialized (`%1`) so it can be submitted alongside the four pointwise jobs without exceeding five concurrent test-partition tasks:

```bash
sbatch --partition=test --account=phys030424 --time=01:00:00 \
  --array=1-61%1 runscripts/mu0_surface_mesh.sbatch dense
```

The full array covers the base nodes, so a separate `base` mesh is not needed. If other test-partition jobs are already active, reduce the array concurrency or wait to submit until the total running tasks is at most five. Each array element has its own one-hour wall-time allowance; the 61 tasks run sequentially under the throttle and can continue overnight. For a local single-rho smoke test, run `julia --project=. optimisation_notes/mu0_surface_mesh.jl dense 61`.

The production localizer now validates sparse-factor reconstruction and falls back to dense inertia when the factorization is unstable. The downloaded HPC outputs are under `runs/diag_mu0_independent_crosscheck/`: `anchor_26-12-09-22-05-55_20761191`, `spatial_26-12-09-22-05-55_20761193`, `epsilon_26-12-09-22-06-52_20761194`, and `finite_size_26-12-09-22-06-52_20761195`. All 334 production invariants match the dense same-matrix results; the independent sparse-LDLT diagnostic still disagrees at 17 of 240 epsilon points. The completed tests support a robust trivial finite-chain classification at `Delta=0.001` over the sampled rho, x0, kappa, epsilon, and N values, but the decreasing low-energy BdG levels leave the thermodynamic gap unresolved. See [`FINDINGS.md`](FINDINGS.md) for the numerical results and prioritized follow-up tests. The full dense mesh is not included in these downloads and remains outstanding.

Read `case_summary.csv` first. The decisive comparisons are: dense inertia versus sparse-LDLT and production invariant; nearest-zero localizer eigenvalues/residuals; BdG positive levels and edge weights; repeatability across sites, kappa prescriptions, epsilon sign/scale, and N. The dense rho-Delta output is the broad map under the prescribed surface, not a proof of convergence in rho/Delta or of topology where the BdG gap is closing. Send back all five run roots, each task's `point_results.csv` and `rho_summary.csv`, plus the four pointwise `case_summary.csv` files and spectra for analysis. Do not resume the broader gap-boundary sweeps until the full rho-Delta map and finite-size trends are analyzed.

Once this pointwise issue is resolved, resume by refining the three-position majority scans at rho = 3.60 and 3.65 to `9.375e-7`; their prior `1.875e-6` jobs took 28.5–29.3 minutes, so use compute with margin:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu0_surface_gate_d_spatial_count_check_9_375e-7.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

Then select and verify the spatial convention for the reference dataset. If center-only remains the production choice, the 3.60→3.65 decrease still needs a physical/numerical explanation under the prescribed kappa policy. If the majority convention is selected, check that convention at additional rho nodes. Do not choose a convention or kappa solely because it restores monotonicity.

Only after the spatial reference and fixed-Delta counts are verified, run the 12 midpoint rho values (0.025 spacing) to map the rest of the profile:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu0_surface_gate_d_rho_mesh_half_step.jl \
  --partition=test --account=phys030424 --time=01:00:00
```

Then compare the 11-slice Delta mesh with a 21-slice refinement over Delta = 0.02 to 0.001 at rho = 3.4, 3.8, and 4.0. They have identical endpoints, rho values, mu settings, and onset tolerance, so differences isolate Delta sampling density. The 11-slice tasks are estimated near 40 minutes before adaptive onset work and may fit the one-hour test limit; monitor them closely. At roughly 3.5 minutes per slice, 21 slices alone exceed that limit, so use the compute partition and its two-hour limit for the refined array:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu0_surface_gate_d_delta_mesh_11.jl \
  --partition=test --account=phys030424 --time=01:00:00

runscripts/submit_diagnostic_array.sh config/diagnostics/array_mu0_surface_gate_d_delta_mesh_21.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

Compare bounded gap counts, transition tables, and onset brackets between the two Delta meshes; check for pending brackets and any newly appearing or disappearing islands. Use the fixed-Delta rho mesh to identify intervals needing a finer rho step, and refine only those intervals if the count or transition structure changes across adjacent production rho values. If the count decrease persists after both Gates C and D at the prescribed kappa, record it as the outcome under the accepted physical assumptions rather than introducing further kappa tuning.

### Gate E — optimize search behavior

After establishing the full-scan reference, test x0 sampling and then `skip_trivial_interiors` against otherwise identical runs. Require matching converged counts and transitions. Only after these gates should the broader full-window rerun and gradient-predictive efficiency work proceed.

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

Gate C has established a repeatable mu reference at the representative high-rho anchors: `kappa_mode=:mu0_surface`, `mu_baseline_spacing_max=7.5e-6`, and `transition_u_tol=1e-7` at Delta = 0.001. The Delta = 0.02 check is stable at `3e-5` for the tested rho values. The large low-Delta count drop does not persist at the finer grid.

The existing [`array_full_window_calibrated.jl`](config/diagnostics/array_full_window_calibrated.jl) is **not ready to submit unchanged**: it still uses fixed `kappa=1e-5`, `1.2e-4` mu spacing, and `skip_trivial_interiors=true`. First complete a focused Gate D rho-Delta mesh check around the high-rho/low-Delta region using the prescribed surface and the validated mu settings. Then compare spatial sampling and skip-enabled scans with an otherwise identical full-scan reference. A strict full-window reference can be run after Gate D with skipping disabled; the skip test is needed before an efficient production rerun, not before collecting an unskipped reference.

For an **early, provisional full-window dataset**, use [`array_full_window_gate_d_provisional.jl`](config/diagnostics/array_full_window_gate_d_provisional.jl). It preserves the original 61-rho window but uses the Gate C mu settings, surface kappa, center-only sampling for comparability, and disables skipping. This is useful for mapping the remaining irregularities, not a claim that the count profile is fully converged; the overnight Gate D results show a local count dip near `Delta=0.01825` and unresolved low-Delta rho variation. The spatial-majority result is a different observable and is not mixed into this center-only sweep.

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_full_window_gate_d_provisional.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

**Time-limit warning:** the overnight 11-slice Delta diagnostics hit the 1-hour limit, and the 21-slice diagnostics hit the 2-hour limit. Their tasks had processed only the first few frontier Delta values because adaptive onset probes substantially increased the slice count. Do not submit the 61-rho provisional array with a 2-hour limit on the assumption it will finish; first stage/partition the work or revise the scan design, then verify that any efficiency change preserves the intended onset-resolution criterion.

For a conservative reference, use compact storage, `kappa_mode=:mu0_surface`, and `skip_trivial_interiors=false`. A uniform `7.5e-6` spacing cap across every Delta slice is conservative but costly; benchmark a representative multi-Delta task before committing the full 61-rho array. Keep `Delta_onset_tol=0.001` and inspect pending onset brackets after the run. The original rho/Delta window and calibrated starting config are:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_full_window_calibrated.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

Monitor each task's `slice_summary.csv` and `onset_brackets.csv`; pending brackets mean the run did not fully resolve those frontiers. The `0.001` onset tolerance is retained because multi-count brackets continue to be refined to a single-count change by the search logic.

## 5. High-resolution 61-rho full-window run

The best-supported broad-sweep candidate is [`array_full_window_gate_d_highres_21delta.jl`](config/diagnostics/array_full_window_gate_d_highres_21delta.jl). It covers all 61 rho nodes from 4.0 down to 1.0 in steps of 0.05 and Delta from 1.0 to 0.001, with 21 requested exponential Delta frontiers. It keeps the prescribed `:mu0_surface` kappa, center-only observable (`x0_count=1`), enables `skip_trivial_interiors`, uses compact storage, `transition_u_tol=1e-7`, and `Delta_onset_tol=0.001`. It uses `mu_baseline_spacing_max=1.875e-6`: at the sampled Delta=0.001 anchors this matched the denser `9.375e-7` results, while resolving count changes missed at `7.5e-6`. This is the best tested cost/accuracy compromise so far, not a proof of convergence across the full rho-Delta plane; see [FINDINGS.md](FINDINGS.md).

The configuration keeps the 10,001-point `u_baseline_points` seed; the physical-mu spacing cap raises the actual grid count as needed. It requests 24 evaluation workers. Keep `max_points_per_slice` at its default 1,000,000,000; this is a safety budget, not the resolution setting. Skipping remains experimental: the configured five audit points per excluded interval can miss an island narrower than the audit spacing, so treat this as the user's chosen efficiency tradeoff, not a guarantee that skipping can only improve accuracy.

**Runtime estimate:** at 12 CPUs, a single Delta=0.001 full scan at the selected `1.875e-6` cap took about 15 minutes. At 24 CPUs, assuming a sublinear 1.6–1.8x speedup, that is roughly 8–10 minutes per comparable slice. The 21 requested frontiers alone therefore have a lower-bound cost of roughly 3–4 hours per rho task. Adaptive Delta-onset probes add substantial, data-dependent work: earlier 21-frontier tasks at the coarser `7.5e-6` cap already accumulated 21–39 extra probe slices while still incomplete at 2 hours. Skipping may reduce work, but its savings have not been benchmarked for this setup. Plan on roughly **8–18 hours per rho task** at 24 CPUs, with low confidence and some tasks potentially exceeding 24 hours.

With all 61 tasks eligible to run concurrently, the idealized completion time is governed by the slowest task rather than 13 five-task waves: plan on **about 8–18 hours of execution after tasks start**, plus queue delay. The array requests 1,464 CPUs and, at 100 GB per task, up to 6.1 TB of memory; site/account limits or compute-node availability may still stagger starts or reduce throughput. Request 24 hours per task on the compute partition. The test partition's one-hour limit is unsuitable. There is no automatic restart after time-limit termination, so watch progress and checkpoints as the high-rho tasks start.

From `boundary_search/`, verify the task count and submit the full array without a concurrency throttle. Descending rho order puts the most expensive high-rho tasks first (task 1 is rho=4.0; task 61 is rho=1.0):

```bash
module load languages/julia/1.10.3
BOUNDARY_ARRAY_COUNT_ONLY=1 julia --project=. -e 'include("config/diagnostics/array_full_window_gate_d_highres_21delta.jl")'
mkdir -p logs
sbatch --array=1-61 --cpus-per-task=24 --time=24:00:00 --mem=75G \
  --partition=compute --account=phys030424 \
  runscripts/boundary_diagnostic_array.sbatch \
  config/diagnostics/array_full_window_gate_d_highres_21delta.jl
```

Confirm that the compute partition and account can schedule the requested 61 × 24-CPU tasks and accept the 24-hour time and 100-GB-per-task memory request. If tasks run longer than 24 hours, they will be incomplete and cannot be resumed automatically.

## 6. Optional lower-Delta continuation

Run this separately after the original window has passed the resolution and kappa checks. It samples seven rho anchors from 1.05 to 4.0 over Delta = 0.001 to 0.0005:

```bash
runscripts/submit_diagnostic_array.sh config/diagnostics/array_lower_delta_continuation.jl \
  --partition=compute --account=phys030424 --time=02:00:00
```

This is a pilot continuation, not a replacement for the full-rho dataset. Extend the rho list only if the resulting counts and onset brackets justify it.

## What to send back for analysis

Start with the run roots and, for the diagnostics, the per-task `array_values.txt`, `slice_summary.csv`, `transition_boundaries.csv`, `onset_brackets.csv`, and `point_results.csv`. Include `predictions.csv` and `excluded_intervals.csv` for the skip comparison. For compact full-window runs, the root summary/checkpoint JLD2 files and CSV tables are sufficient to start; there is no need to upload every slice file unless a specific slice needs investigation.
