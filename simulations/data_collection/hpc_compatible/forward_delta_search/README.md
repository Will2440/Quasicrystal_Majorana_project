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

The full rho=3 size campaign uses `kappa=2*Delta/N` and mirrors the rho≈1
coarse/refinement strategy: 121 logarithmic Delta frontiers from `1e-5` to
`1.0`, 15 logarithmic samples around the coarse transition-count peak, then a
focused peak scan with 209 samples per spectral-seed window. It retains the
standard nine samples per seed window elsewhere, omits exact `mu=0` without
adding a synthetic phase, and disables full reference scans and onset
bisection. Each completed stage updates the combined curve and manifest so a
later-stage failure does not discard earlier-stage results.

The campaign launcher defaults to even sizes `500 750 1000 1250 1500 1750 2000`
(within `500 <= N <= 2000`); custom even N values in that range can be
provided. Each size is a separate Slurm job. Its walltime is estimated from
the slowest measured rho=3 33-frontier run, scaled cubically with N and
linearly with the coarse frontier count, then multiplied by 1.4 for the
refinement stages and a 2x safety factor. The estimate is rounded up to
minutes and clamped to 10 minutes–18 hours. This is a conservative planning
estimate, not a runtime guarantee; `--time` can override it when submitting an
individual size.

```bash
bash runscripts/submit_rho3_size_campaign.sh
# Or specify a campaign directory and a custom size ladder:
bash runscripts/submit_rho3_size_campaign.sh \
  runs/rho3_size_scaling_full_delta 750 1000 1250 1500 1750
python3 local_diagnostics/rho3_size_scaling/analyze_rho3_size_scaling.py \
  runs/rho3_size_scaling_full_delta
```

The single-size submitter remains available for an individual run:

```bash
bash runscripts/submit_rho3_size_sweep.sh 1500 \
  runs/rho3_size_scaling_full_delta --time=06:00:00
```

Jobs request 12 CPUs and 64 GB by default. The campaign contains
`N<system-size>/transition_curve.csv`, a combined
`powerlaw_breakdown_summary.csv`, and `rho3_powerlaw_breakdown.png`. A break
is reported only when a continuous two-slope model improves BIC by at least 6;
both bracketing Delta samples must be below `1e-3` to qualify. A bracket
straddling the target is marked for refinement. A detected break is
provisional and should be checked in Delta/mu before selecting the final N.

The previous N=3000 logs at rho=1.0–1.1 show ETA-based estimates of roughly
42–66 hours for the 121-frontier coarse sweep alone; the N=4000 logs reached
only 5/121 frontiers, before ETA estimation started. These are estimates, not
measured completion times, and are not directly transferable to rho=3. The
new 33-frontier sweep is substantially smaller, but N=3000 may still approach
the default 18-hour limit, and the available N=4000 logs do not support a
reliable standalone runtime estimate.

### Dense rho=3 peak references for completed sizes

`local_diagnostics/rho3_size_scaling/run_dense_peak_reference.jl` validates
the current peak for each completed N=500, 750, 1000, and 1250 run. It reads
the existing curve, brackets the observed maximum by its neighboring sampled
Delta values, and scans that interval with Delta spacing no larger than
`1e-5`. At every Delta, it runs both the ordinary seeded scan and an unseeded
full-mu reference with maximum physical-mu spacing `5e-5`; the reference
transition count is used to report the refined maximum. Exact `mu=0` remains
skipped and kappa remains `2*Delta/N`.

Submit one independent compute job per completed size:

```bash
bash runscripts/submit_rho3_dense_peak_campaign.sh
# Or select sizes or an alternate campaign directory:
bash runscripts/submit_rho3_dense_peak_campaign.sh \
  runs/rho3_size_scaling_full_delta 500 750 1000 1250
# Override the default 18-hour job limit for an individual size if needed:
bash runscripts/submit_rho3_dense_peak_reference.sh \
  1250 runs/rho3_size_scaling_full_delta --time=36:00:00
```

Each job requests 12 CPUs and 64 GB on the compute partition by default. The
submitter prints a per-size estimate of Delta frontiers, reference points,
total localizer evaluations, and walltime before submitting. Its default
walltime uses the completed size run's measured evaluation rate with a 1.5x
safety factor; `--time` can override it, subject to the partition/account
limit. Per-size outputs are written under
`N<system-size>/dense_peak_reference/`, including the full run directory, a
reference-count curve, and a summary with the maximum count and its Delta
interval. This is a grid-validated maximum to the stated Delta/mu resolution,
not a guarantee against features narrower than either resolution.

### N=1250/1500 Delta and full-mu peak stress test

This two-phase diagnostic checks whether the low N=1250/1500 peak counts came
from coarse Delta sampling, targeted-mu omissions, or both. It writes to a new
campaign directory and does not alter the original size-scaling campaign.
Both sizes use the existing `kappa=2*Delta/N`, skip exact `mu=0`, and retain
the standard nine spectral-seed points per window during targeted scans.

Step 1 scans four overlapping-at-boundaries Delta bands with 824 targeted
frontiers per size: `0.001–0.008` at maximum spacing `2.5e-5`,
`0.008–0.012`, `0.012–0.022`, and `0.022–0.035` at maximum spacing `5e-5`.
It reports every sampled count and selects up to five local peak plateaus in
each band. Step 2 scans the peak neighborhoods and flanks with Delta spacing
no larger than `1e-5`, using an unseeded full-mu reference at maximum physical
mu spacing `2.5e-5`. It automatically repeats the global peak and any
candidate with count or transition-location mismatches at `1.25e-5`.

Submit Step 1, then wait for both N jobs to finish before submitting Step 2:

```bash
bash runscripts/submit_rho3_peak_scaling_stress.sh step1
# Save the campaign path printed by Step 1. After both jobs complete:
bash runscripts/submit_rho3_peak_scaling_stress.sh step2 \
  runs/rho3_peak_scaling_stress_YYYY-MM-DD_HH-MM-SS
```

Each phase submits two independent compute jobs (N=1250 and 1500), each
requesting 12 CPUs, 64 GB, and a generous 36-hour walltime by default. A
`--time=...` argument can override the default subject to the cluster limit.
The Step 1 curve and selected candidates are written under
`N<system-size>/step1_fine_delta/`; Step 2's plan, reference curves, summary,
and per-run outputs are under `N<system-size>/step2_full_mu_reference/`.
Inspect the Step 1 manifests before launching Step 2; the latter refuses to
run unless Step 1 completed for that size.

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
# Holiday N=10,000 gold/silver campaign

This is an experimental, unattended comparison, **not a guarantee of complete
or converged gap counts**. It submits 12 arrays: gold/silver sequences,
dense/predictive scans, and fixed/`2Delta/N`/mu=0-proxy kappa. Each array has
41 independent tasks, rho=1.00:0.05:3.00; there are 492 tasks in total.

Each task scans 121 logarithmic Delta values from 0.001 to 1.0, visiting the
endpoints and then progressively filling the range so partial runs cover it
broadly. Both scan types use a full positive-mu baseline with maximum spacing
2.5e-5 over `u=mu/mu_critical` in [0,1.2]. Predictive scans additionally
evaluate nine points around each Delta=0 spectral candidate, using the existing
window rule `max(2Delta, 1e-5)`; they are therefore more expensive, not a
replacement for the unseeded baseline. Both use three localizer centers and
the existing policy of skipping exactly mu=0, so each mu evaluation normally
requires three localizer signatures. They store both the number of detected
transition boundaries and the count of bounded trivial gaps.

Fixed kappa is 1e-4. The Delta policy is `2Delta/N`. The mu=0 policy computes
the N=10,000, sequence-specific BdG energies at every requested rho and Delta
and uses `2*positive_2/N`, substituting `positive_3` if `positive_2 < 1e-10`,
matching the existing surface loader's proxy rule. A chiral transformation
reduces this calculation to two tridiagonal eigenproblems. This is a
**finite-size proxy**, not a proved lower bound throughout mu-space; likewise
the fixed 1e-4 value is not guaranteed valid everywhere.

Every task requests 24 CPUs, 128 GiB and 14 days on the compute partition,
using 12 Julia evaluation workers and two BLAS threads. This is an unbenchmarked
compromise: sparse LDLT is normally dominant, but dense fallbacks require
substantial memory and can be very slow. Prior N=3,000 jobs estimated tens of
hours with 13,561 samples per frontier; this scan requires roughly 96,000 to
215,000 baseline samples per frontier, plus refinement, at N=10,000. Individual
frontiers and tasks may time out or fail; completing by January 5 is unlikely
to be assured. Across all 12 variants the planned baselines alone require at
least 17 billion localizer signatures, before predictive seeds or transition
refinement. All 492 primary tasks running simultaneously would request
11,808 CPUs and 61.5 TiB of memory, more than the stated partition totals;
queueing may be substantial. Confirm that
the cluster scheduler, compute nodes and shared filesystem remain available
during the login-node closure before submitting.

The task writes a small provenance record, one summary and one boundary table
per completed frontier, plus a `.done` marker written last; raw per-mu samples
and matrices are not saved. A 512 MiB CSV limit per task bounds these outputs
to approximately 246 GiB across all tasks, excluding temporary files, logs,
filesystem overhead and other jobs. Exceeding the limit is an explicit task
failure. Transition brackets, convergence flags, first/last sampled phase
labels, and mu=0 proxy energies are retained, but discarded individual samples
cannot be recovered for later audits. The run is checkpointed **only between
complete frontiers**, not within a frontier. A Slurm requeue of the same task
resumes completed frontiers after
checking the stored configuration, grid, sequence and code fingerprints. Each
primary array has one automatic `afterany` retry array; it starts only after
all tasks in its primary array finish, including failures and timeouts. Its
successful tasks exit after checking their completed outputs. A failed
frontier is restarted from the beginning, and there is no further automatic
retry. These dependent arrays may not start until after January 5. Do not edit
the campaign code, project/manifest or sequences while it runs. If stopping a
campaign manually, cancel both job IDs for each variant: `afterany` also
releases the retry when its primary array is cancelled.

From `forward_delta_search/` on the cluster, first copy all changed files,
including `../boundary_search/master.jl`, to the shared filesystem. Verify the
Julia environment and inputs without submitting jobs:

```bash
module load languages/julia/1.10.3
JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 julia --project=../boundary_search \
  holiday_campaign.jl --preflight
```

Preflight checks both N=10,000 sequences, configurations and a few mu=0 proxy
points. It does **not** benchmark a full-size localizer or validate all grid
points. Then submit once:

```bash
bash runscripts/submit_holiday_campaign.sh
```

The printed campaign directory contains `submitted.tsv` (two array job IDs per
variant), `logs/`, and `gold|silver/dense|predictive/fixed|delta|mu0/rho_XX/`.
If submission fails partway, already-submitted arrays continue; consult
`submitted.tsv` rather than rerunning the whole launcher blindly. Check the
queue using `squeue -u "$USER"`. On return, aggregate only completed frontier
summaries without copying the larger boundary files:

```bash
python3 analysis/collect_holiday_campaign.py runs/holiday_N10000_YYYY-MM-DD_HH-MM-SS
```

Finite mu spacing can miss pairs of boundaries within one sampling interval,
and skipping mu=0 can affect the central-region interpretation. The predictive
and unseeded counts should be compared rather than assumed correct, and
unconverged boundary flags, solver warnings and incomplete tasks inspected.
