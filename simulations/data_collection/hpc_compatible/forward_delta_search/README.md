# Forward-Delta spectral-seeded SL search

This is a separate experimental stack for searching one fixed-rho chain while
increasing pairing strength from a positive `Delta_min`. It reuses the
boundary-search localiser, phase classifier, sparse storage, and transition
tracker, as well as hybrid-search's zero-pairing normal-state spectrum. The
existing boundary and hybrid runners are not modified.

## Search protocol

1. Calculate the exact normal-state spectrum at `Delta=0`. For the hopping
   chain, these signed normal eigenvalues are the exact zero-energy `mu`
   crossing locations at zero pairing. Save them as `delta_zero_candidates.csv`.
2. Do **not** evaluate the SL at `Delta=0`: the localiser's `kappa` prescription
   and topological classification are not meaningful there. Start at the
   positive `Delta_min`, using the zero-pairing locations only as search seeds.
3. At each increasing-Delta frontier, evaluate an inexpensive whole-`mu`
   baseline, sampled windows around each zero-pairing candidate, and local
   neighborhoods predicted from previously observed SL boundaries. Refine
   every observed phase-label transition using the boundary-search routines.
   The spectral roots seed points; they never assign a phase label.
4. At selected frontiers, run a separate unseeded, denser full-range scan.
   `reference_comparison.csv` compares gap counts, transition counts,
   ordered transition locations, and evaluation cost. This is the primary
   diagnostic for whether the seeded scan is missing SL features.
5. Bisect adjacent Delta frontiers whose bounded trivial-gap counts differ.
   Resolved and budget-limited intervals are written separately. The sweep
   direction is ascending Delta; a decreasing count is an expectation to test,
   not an algorithm assumption.
6. After the initial Delta sweep, refine the highest-count Delta window in
   both dimensions. Add Delta samples around the current maximum, and at each
   candidate frontier increase the density of the spectral-seed mu windows
   until the expected transition ceiling is reached or the configured
   resolution/evaluation budget is exhausted. Re-run the local mu refinement
   whenever a Delta refinement changes the count. Keep the refinement local to
   candidate and observed-boundary neighborhoods rather than densifying the
   whole mu range.

The initial candidate neighborhoods use
`max(seed_min_window, seed_window_factor * Delta)` in physical `mu`.
`seed_points_per_window` controls the odd number of equally spaced samples
inside each candidate window. These values must be calibrated against
unseeded reference scans. The baseline and candidate windows can both miss
features narrower than their sampling; agreement at a few reference frontiers
is evidence about performance, not proof of completeness.

### Adaptive mu-resolution convergence requirement

The fixed `seed_points_per_window` setting is only the first-pass grid; it is
not a completeness guarantee. The evolved search must refine candidate
windows at the Delta frontier(s) with the largest observed transition count,
using nested odd sample counts (for example 9, 17, 33, 65, 101) and recording
the count and newly detected boundary locations at every pass. Its Delta
refinement must follow any increase in transition count so the search does not
mistake a mu-resolution failure for the top of the Delta-count curve.

Use twice the number of in-range zero-pairing candidates as a working
transition ceiling when the one-bounded-feature-per-candidate hypothesis is
being tested. Reaching that ceiling is positive evidence that the sampled
frontier is resolved. If the count remains below it, a plateau across
successive mu grids is not proof of completeness: continue to the configured
resolution or evaluation cap, then mark the frontier unresolved and compare
against a sufficiently dense unseeded reference where feasible. Record
`rho`, `Delta`, candidate count, per-window spacing, refinement pass,
transition count, newly found edges, evaluation cost, ceiling, and stop reason
in the eventual resolution-refinement output.

Do not hard-code the N=200 uniform-chain result of 101 samples per window as
a universal setting. The observed feature widths and candidate spacings can
change with `rho`, `Delta`, and system size. The refinement controller should
use those local scales to choose where to spend additional mu samples, while
the ceiling and reference comparison provide cross-checks. This adaptive
refinement stage is an algorithm requirement for the evolved search; the
current `run_search` still uses its configured fixed per-window sample count.
The calibration motivating this requirement is `rho=1`, `N=200`,
`Delta=0.00105`: the standard 9-point windows found 198 transitions, while
101 points per window found all 200. The missed feature was about
`8.6e-5` wide, so the 9-point mesh spacing (`5.25e-4`) skipped it.

The current candidate-to-boundary error is a nearest-candidate set metric, not
physical eigenvalue-branch continuation. `transition_tracks.csv` separately
records the boundary track IDs, predictor residuals, nearest zero-pairing
candidate, signed and absolute candidate errors, neighboring-candidate spacing,
and whether each observed boundary landed inside its candidate window. The
two metrics should not be conflated.

The supplied production config starts at `Delta=0.001`, the lower edge of the
calibrated N=500 `:mu0_surface` kappa table. Lower-Delta SL runs require an
explicitly chosen kappa strategy; the kappa surface does not extrapolate below
its calibration range. The lowest-Delta signatures must be checked for
stability with increasing N and the chosen fixed kappa prescription. Do not
tune kappa to maximize the observed transition count.

For controlled size scaling, `:two_delta_over_reference_N` uses
`2*Delta/kappa_reference_N` at every system size, keeping kappa fixed across N
at each Delta. This is distinct from `:two_delta_over_N`, which changes kappa
with N.

## HPC run

First run the small integration check on the test partition:

```bash
mkdir -p logs
sbatch runscripts/forward_delta_test.sbatch
```

It requests four CPUs, 12 GB, and one hour. This workspace submits one job at a
time by default, within the test-partition concurrency cap of five jobs.
Its N=64 reference mesh is deliberately coarse and only smoke-tests the
comparison pipeline; disagreements there are expected and are not an
algorithm-performance result. Inspect the Slurm output for a completed run and
its output directory before scaling up. Then submit the N=500 rho=1.5 pilot to
the compute partition:

```bash
sbatch runscripts/forward_delta_compute.sbatch
```

The compute launcher requests eight CPUs, 64 GB, and 18 hours. Adjust its
account, partition, and allocation to match the cluster. Both launchers use
Julia 1.10.3, the boundary-search project, and one BLAS thread per worker.
Custom configs can be supplied as the first `sbatch` argument. They should
return a complete `Dict{Symbol,Any}` based on
`config/n500_rho15.jl` or `config/test_partition.jl`.

### N=1000 seven-rho array

The N=1000 campaign uses one Slurm array task per rho from the
`rho_values` list in `config/rho_array_N1000.jl`. Each task independently runs the 121-point
coarse Δ sweep, 15-point peak refinement, and 209-point μ-resolution check;
each writes to its own `rho_<value>/` directory so array tasks never race on
manifests. The submitter follows the array conventions used by
`boundary_search` and `hybrid_search`, prepares the Julia environment once,
then submits a compute-partition array with 12 CPUs, 64 GB, and a six-hour
limit per task. By default all seven rho tasks are eligible to run
concurrently. An optional concurrency argument can cap the number of active
tasks.

From the `forward_delta_search` directory on the cluster:

```bash
bash runscripts/submit_n1000_rho_array.sh
```

The script prints the campaign output path and Slurm job ID. To choose a
specific output directory and explicitly cap concurrency at five:

```bash
bash runscripts/submit_n1000_rho_array.sh \
  runs/rho_interpolation_N1000_my_run 5
```

After the array completes, combine the per-rho outputs and generate the
transition and candidate-survival plots:

```bash
python3 local_diagnostics/uniform_chain_transition_curve/plot_rho_transition_curves.py \
  /path/to/rho_interpolation_N1000_my_run
python3 local_diagnostics/uniform_chain_transition_curve/analyze_rho_peak_transition_locations.py \
  /path/to/rho_interpolation_N1000_my_run
```

The plot/analyzer commands may also be run on a local copy of the campaign
directory; only the array tasks require the cluster. Touching
`/path/to/rho_interpolation_N1000_my_run/STOP_REQUESTED` requests a graceful
stop across the campaign.

### N=1000 with the N=500 reference-kappa policy

For a controlled size comparison, `config/rho_array_N1000_kappa_ref500.jl`
runs the same seven-rho, fixed-grid pipeline while holding
`κ=2Δ/500` at every rho and Δ. This differs from the original N=1000 run's
`κ=2Δ/1000`; the new campaign is written to a separate directory and records
the kappa mode and denominator in each stage manifest.

From `forward_delta_search` on the cluster:

```bash
FDS_ARRAY_CONFIG=config/rho_array_N1000_kappa_ref500.jl \
  bash runscripts/submit_n1000_rho_array.sh \
  "runs/rho_interpolation_N1000_kappa_ref500_$(date +%Y-%m-%d_%H-%M-%S)"
```

This uses the N=1000 array's 12-CPU, 64-GB, six-hour task profile and defaults
to all seven rho tasks concurrently. The sweep/refinement/209-point sequence
is unchanged, so this is a fixed-kappa size-comparison run, not an adaptive
peak-convergence search.

### Test-partition rho-array smoke test

Before the production array, the same task runner can be exercised on the
test partition with the small `N=64` configuration in
`config/rho_array_smoke_test.jl`. It launches five rho tasks, each running a
short 9-point coarse sweep, the 15-point refinement, and a 209-point
candidate-window check. Each task requests four CPUs and 12 GB with a
55-minute walltime limit; the submission wrapper enforces a maximum of five
concurrent tasks.

From `forward_delta_search` on the cluster:

```bash
bash runscripts/submit_rho_array_smoke_test.sh
```

This tests the array mapping, per-rho output isolation, and end-to-end task
pipeline, but its N=64 physics results are only a smoke test, not a
finite-size comparison. The script prints the job ID and output directory;
inspect the per-task logs and manifests there before launching N=1000.

### Fixed-grid size scaling through N=10000

`config/rho_array_full.jl` keeps the seven-rho list and full-resolution
settings in one Julia config. Submit one size at a time with
`runscripts/submit_full_rho_array.sh N`; every array task runs the full 121-Δ,
15-point refinement, and 209-point μ-check workflow. The per-slice and total
evaluation budgets scale with N. By default all seven rho tasks are eligible
to run concurrently (12 CPUs each); set `FDS_ARRAY_CONCURRENCY=5` before the
command if you need to throttle the array.

This is the current fixed-grid protocol, **not an adaptive peak-convergence
search**. It finds the highest count in the 121-point coarse Δ scan, samples 15
Δ values around that coarse peak, and performs one 209-point-per-window μ
check at one selected Δ. If the μ check raises the count, the task does not
then refine Δ again; it also does not continue through nested μ grids until
the expected `2*candidate_count` ceiling is reached. Treat its reported peak
as the best observed on these grids, not a proof of the maximum. This matters
because the N=200 study found all 200 transitions at a nearby Δ that the
standard peak-centered check missed. A true convergence study needs to feed
any μ-resolution count increase back into Δ refinement and repeat until the
count stabilizes or reaches its ceiling.

Suggested sizes and initial resource requests are:

```bash
bash runscripts/submit_full_rho_array.sh 2000 --time=06:00:00 --mem=64G
bash runscripts/submit_full_rho_array.sh 3000 --time=12:00:00 --mem=64G
bash runscripts/submit_full_rho_array.sh 5000 --time=24:00:00 --mem=64G
bash runscripts/submit_full_rho_array.sh 10000 --time=4-00:00:00 --mem=128G
```

The N=5000 and N=10000 commands require explicit time limits; N=10000 also
requires explicit memory. These are starting requests, not guaranteed runtime
or evidence that the cluster permits those limits. The compute examples in
this repository use 18-hour limits, so check the partition/account maximum
before submitting the longer requests. Extrapolating the current N=1000
task timing and the earlier N=200/N=500 scaling suggests roughly 2.5–4 hours
per rho at N=2000, 5–9 hours at N=3000, 16–27 hours at N=5000, and 3–5 days
at N=10000. This is provisional: the N=1000 task shown in the live log was
still running, and the estimate should be updated from its completed stage
manifests. Localiser fallbacks and cluster contention can move these
substantially; N=10000 is not an overnight run at this resolution.

Each command prints a distinct campaign directory for postprocessing with the
same plotting and candidate-map commands above. If an array is too large for
the allocation, reduce concurrency with, for example:

```bash
FDS_ARRAY_CONCURRENCY=5 bash runscripts/submit_full_rho_array.sh \
  2000 --time=06:00:00 --mem=64G
```

To run locally from the repository root:

```bash
julia +1.10.3 --threads=2 \
  --project=simulations/data_collection/hpc_compatible/boundary_search \
  simulations/data_collection/hpc_compatible/forward_delta_search/master.jl \
  simulations/data_collection/hpc_compatible/forward_delta_search/config/test_partition.jl
```

The search writes to a unique run directory under `runs/` and updates
`runs/latest_run_root.txt`. An in-run `STOP_REQUESTED` file or the workspace
`STOP_REQUESTED` file stops the run after preserving completed scan data.

### Rho=3 power-law breakdown versus system size

The focused diagnostic in `local_diagnostics/rho3_size_scaling/` runs only
`rho=3.0`, using `kappa=2*Delta/N` and the same 33-point logarithmic Delta grid
from `1e-4` to `0.02` for every N. Search scans omit the exact `mu=0` point
without inserting a synthetic phase label; transition and gap counts therefore
use only measured nonzero-mu points. The run manifest records this omission.
It skips peak refinement, dense reference
scans, and onset bisection; those are not needed for this first-pass tail
comparison. The lower limit extends one decade below the `Delta=1e-3` target.
The analyzer fits a continuous two-slope model to the high-Delta flank only.
It uses the peak solely to select that flank, not as the reported diagnostic
or size-selection metric. A break is reported only when a two-slope model
improves BIC by at least 6; its bracketing Delta samples must both be below
`1e-3` to qualify. If the bracket straddles the target, the result is marked
for refinement. A detected break is provisional and should be refined in
Delta/mu before fixing the final N.

Run the sizes sequentially so the first size satisfying the target can be
selected without paying for larger runs unnecessarily. Reuse one campaign
directory for the size ladder:

```bash
bash runscripts/submit_rho3_size_sweep.sh 1000 runs/rho3_size_scaling_test
python3 local_diagnostics/rho3_size_scaling/analyze_rho3_size_scaling.py \
  runs/rho3_size_scaling_test
# If the break is not below 1e-3, submit the next size and analyze again:
bash runscripts/submit_rho3_size_sweep.sh 2000 runs/rho3_size_scaling_test
python3 local_diagnostics/rho3_size_scaling/analyze_rho3_size_scaling.py \
  runs/rho3_size_scaling_test
```

Repeat with N=2000, 3000, and larger only if needed. The submitter defaults to
12 CPUs, 64 GB, and an 18-hour limit; a permitted override can be passed after
the campaign path, for example `--time=36:00:00`. The campaign contains
`N<system-size>/transition_curve.csv`, a combined
`powerlaw_breakdown_summary.csv`, and `rho3_powerlaw_breakdown.png`. If Slurm
ends a task at its time limit, the search preserves completed Delta frontiers
and the analyzer marks the curve incomplete rather than treating it as a
resolved breakdown.

The previous N=3000 logs at rho=1.0–1.1 show ETA-based estimates of roughly
42–66 hours for the 121-frontier coarse sweep alone; the N=4000 logs reached
only 5/121 frontiers, before ETA estimation started. These are estimates, not
measured completion times, and are not directly transferable to rho=3. The
new 33-frontier sweep is substantially smaller, but N=3000 may still approach
the default 18-hour limit, and the available N=4000 logs do not support a
reliable standalone runtime estimate.

### Sparse-LDLT fallback tracking trial

`local_diagnostics/fallback_tracking_trial/` profiles the sparse inertia
calculation independently of transition detection. Its default N=500 trial
samples nine evenly spaced rho values from 1 to 3 (step 0.25), nine
logarithmic Delta values from `1e-5` to `0.02`, 31 uniformly spaced `u`
values across `[0, 1.2]`, and the usual three spatial centers. It holds
`kappa=2*Delta/N`, giving 7,533 localizer evaluations for the complete
campaign. This is a fixed-grid diagnostic, not a topology or transition-count
result. The system size can be overridden as the submitter's second argument.

The physics helper now distinguishes unshifted LDLT, shifted LDLT, dense
fallback after an unstable reconstruction, and dense fallback after exhausting
recognized pivot/CHOLMOD retries. For each localizer it records the attempted
shift, retry count and last error type, minimum LDLT pivot, reconstruction
residual, dense minimum-absolute eigenvalue, and near-zero count using the
reported scale-dependent threshold. Existing callers still receive the same
integer signature and retain a capped warning; this trial calls the diagnostic
helper directly so its event counts are not hidden by warning log limits.

On the cluster, from `forward_delta_search`:

```bash
bash runscripts/submit_fallback_tracking_trial.sh
# Optional campaign location and system size:
bash runscripts/submit_fallback_tracking_trial.sh \
  runs/fallback_tracking_N500_trial 500
```

The job requests one CPU, 16 GB, and one hour on the test partition. It runs
one job rather than an array, so it remains within the test-partition task
concurrency limit. Outputs include one `fallback_diagnostics_rho_*.csv` per
rho, the combined `fallback_diagnostics.csv`, and
`fallback_summary_by_rho_delta.csv` with exact counts and fallback fractions
for every sampled rho/Delta pair. The manifest records completed rho values
so partial output remains identifiable if the time limit is reached.

The sampled fallback fraction is specific to this N, kappa prescription, and
uniform mu grid. Use the event data to identify whether fallbacks cluster near
particular rho/Delta/mu regions and whether they are caused by unstable
reconstruction or pivot-retry exhaustion; then test a targeted sparse-LDLT
change against the same grid and compare signatures before changing production
search behavior.

## Outputs and performance diagnostics

- `delta_zero_candidates.csv`: signed zero-pairing normal eigenvalues in the
  configured `u_range`.
- `point_summary.csv`: per-frontier gap count, transition count, localiser
  evaluation count, baseline and seed counts, and tracked prediction count.
- `transition_tracks.csv`: measured SL boundaries, track IDs, predictor
  residuals, and nearest-candidate offset/spacing metrics.
- `reference_comparison.csv`: targeted versus unseeded dense-reference gap
  counts, transition counts, orientation-aware boundary-match errors within
  `reference_match_tolerance_mu` and unmatched-boundary counts, plus the
  localiser point ratio.
- `reference_transition_matches.csv`: the underlying matched and unmatched
  target/reference edge positions for each reference frontier.
- `delta_onsets.csv` and `pending_delta_onsets.csv`: bisected gap-count changes.
- `onset_probe_summary.csv`: extra scan counts and costs used while bisecting
  those changes.
- `slices/slice_NNNN/slice_data.jld2`: compact measured point data for every
  targeted frontier, reference scan, and onset probe.
- `effective_config.csv` and `run_status.txt`: resolved settings, execution
  size, status, and resource metadata.

After a run, generate a three-panel overview and concise comparison report:

```bash
python3 analysis/summarize_run.py /path/to/run_directory
```

The script writes `forward_delta_diagnostics.png` and
`algorithm_diagnostics.txt`. A productive first assessment is to check that
reference gap counts agree, ordered transition errors are below the intended
`transition_u_tol * mu_critical`, and the targeted/reference point ratio is
materially below one. Any mismatch calls for denser candidate windows or
references and should block scaling to a broad rho campaign.

## Tests

```bash
julia +1.10.3 --threads=2 \
  --project=../boundary_search test/runtests.jl
python3 -m py_compile analysis/summarize_run.py
```
