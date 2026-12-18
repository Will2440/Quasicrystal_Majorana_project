# Boundary search

This standalone, experimental program searches phase boundaries in slices of a rho or Delta sweep. It maintains independent copies of the localizer and sequence-selection routines from `../dynamic_slice_search`.

## Coordinates and sweeps

The search coordinate is `u = mu / mu_critical`, where `mu_critical = 2 * ((1 - gamma) * t1 + gamma * t2)` is a bandwidth estimate, not a measured critical point. Tracking, prediction, padding and transition tolerances are in u; the localizer evaluates physical `mu = u * mu_critical`. `u_range` sets the search bounds and may extend above 1. Boundaries outside it cannot be detected.

Search scans omit the exact `u=0` (`mu=0`) point by default and do not insert
an inferred phase label there. Phase and gap counts are therefore based only
on measured nonzero-mu points. This setting does not affect explicit
`evaluate_point` or `evaluate_specloc_point` calls used by standalone
`mu=0` diagnostics.

The intended gap-appearance directions are increasing rho above 1, decreasing rho below 1 and decreasing Delta. Trivial regions and their boundaries may move in u; a fixed u is not assumed to remain trivial. The current predictor uses damped, capped linear extrapolation from recent motion, not a quadratic-well fit.

Set `sweep_parameter` to `:rho` or `:Delta`. Despite their historical names, `rho_max` and `Delta_max` are the final endpoints, not necessarily numerical maxima. Both endpoints must be finite and positive:

- For rho above 1: `1 <= rho_start <= rho_max`; for rho below 1: `0 < rho_max <= rho_start <= 1`. A sweep cannot cross 1.
- For Delta: `0 < Delta_max <= Delta_start`.
- Equal endpoints are allowed only with one slice. With one slice and unequal endpoints, the grid contains the start value only.
- Rho spacing is `:linear` or `:log`; the latter retains the legacy endpoint bias, controlled by `rho_log_concentration`. Delta spacing is `:linear`, `:log`, or `:exponential`; `Delta_exponential_concentration` controls the last mode. Concentrations must be finite and in `(0, 700]` when used.

## Configuration

The default [configuration](config/default_config.jl) returns a `Dict{Symbol,Any}` and resolves paths relative to this directory. The supplied sequence path points to the shared `serial_batch` data; ensure that file exists on the execution host. Custom configurations should likewise return a dictionary and resolve their own paths explicitly.

- `run_name`, `output_root`, `global_stop_file`, `run_root_pointer_file`: run naming, output and stop locations.
- `sequence_bson_path`, `target_slope`, `slope_tolerance`, `target_phason`, `phason_tolerance`, `sequence_selection_mode`: sequence input and selection.
- `N`, `sweep_parameter`, `sweep_mode`, `t1_fixed`, `t2_fixed`, `Delta`: system size and physics. For rho, `:vary_t2` fixes `t1` and `:vary_t1` fixes `t2`; for Delta, both hoppings are fixed.
- `rho_start`, `rho_max`, `n_rho_slices`, `rho_spacing_mode`, `rho_log_concentration`, `Delta_start`, `Delta_max`, `n_Delta_slices`, `Delta_spacing_mode`, `Delta_exponential_concentration`, `u_range`: sweep and search grids.
- `x0_alpha`, `x0_count`, `kappa_mode`, `kappa_fixed`, `kappa_surface_path`, `n_lowest_evals`, `kk_tol`, `kk_maxiter`, `topological_threshold`, `topological_fraction`: localiser sampling, solver and phase classification.
- `skip_mu0_localizer` (default `true`): omit the exact `u=0` point from baseline, predicted, spectral-seed and fallback scans. Set `false` only when a scan explicitly needs the origin evaluated.
- `calc_invariant`, `calc_lowest_evals`: calculation switches. Boundary searches require `calc_invariant = true` because phase labels and boundaries depend on it. Set `calc_lowest_evals = false` for invariant-only searches (the supplied default), or `true` for both. Configurations without these keys retain the previous behavior of computing both. Eigenvalues-only point calculations are available through `DynamicPhysics.evaluate_specloc_point` with `calc_invariant=false, calc_lowest_evals=true`, but cannot be used for boundary searches.
- `storage_mode`: `:compact` writes JLD2 and is the supplied default; `:verbose` retains the CSV tables alongside JLD2 metadata. Custom configurations that omit the key keep the legacy verbose behavior.
- `u_baseline_points`, `u_refine_points_per_prediction`, `transition_u_tol`, `transition_max_refine_iters`: baseline sampling target, samples per predicted boundary band (0 disables them; otherwise at least 3), and transition refinement in u. Audits, band points and bisection points are additional, so the baseline count is not a hard budget. Array configs may set `u_baseline_scale_factor` to scale the target per sweep slice relative to its start: with fixed rho, it scales up as Delta decreases; with fixed Delta, it scales up as rho increases (and down as rho decreases). A factor of 10 gives 10 times as many points per tenfold parameter change, with a minimum target of 3. Other fixed parameters leave the target unchanged.
- Optional `mu_baseline_spacing_max` (default `nothing`): finite positive maximum baseline spacing in physical mu for a full-range grid. It increases, but never decreases, the baseline point target as `mu_critical` changes. With exclusions, the same target is distributed over the retained regions; audits inside exclusions have their own spacing. It does not guarantee discovery of features narrower than the sampling spacing and can substantially increase runtime and exhaust point budgets.
- `rho_onset_tol`, `rho_onset_max_extra_slices`, `Delta_onset_tol`, `Delta_onset_max_extra_slices`: onset resolution and global extra-slice budgets. Budget exhaustion stops frontier advancement with pending brackets recorded.
- `max_points_per_slice`, `max_total_points`: evaluation budgets.
- `confidence_min_history`, `confidence_max_residual`, `boundary_padding_min`, `boundary_padding_max`, `audit_points_per_interval`, `skip_trivial_interiors`: confidence, boundary padding and coverage controls. Residual and padding are absolute u distances. Enabling skipping requires at least one audit point per excluded interval.
- `momentum_enabled`, `momentum_min_history`, `momentum_damping`, `momentum_max_shift_fraction`, `track_match_base_tolerance_fraction`, `track_match_max_tolerance_fraction`, `track_match_step_scale`, `track_unmatched_penalty`, `track_max_missed_slices`: tracking prediction and matching controls.
- `n_eval_workers`, `progress_log_every_points`, `blas_threads`: execution and logging controls. When `progress_log_every_points` is `nothing` (the default), each slice logs evaluation progress at roughly 1% intervals, up to about 100 updates per slice. Set it to a positive integer to use that fixed point interval instead. Onset refinement also reports probe progress at roughly 1% of its configured slice budget, including the widest unresolved bracket relative to the onset tolerance and its gap-count difference; the final slice summary reports planned-slice and cumulative onset-probe counts.

### Kappa selection

Set `kappa_mode` to one of three modes:

- `:fixed` uses the single finite nonnegative value in `kappa_fixed`.
- `:two_delta_over_N` uses `kappa = 2*Delta/N`.
- `:mu0_surface` looks up the rho-Delta-dependent estimate in `kappa_surface_path`. The supplied [surface CSV](data/kappa_mu0_surface_N500.csv) combines the 671-point production mesh with the exact Delta = 0.02 slice, covering `1 <= rho <= 4` and `0.001 <= Delta <= 1`. Exact mesh nodes are used directly. Between nodes, log(kappa) is interpolated linearly in rho and by a local polynomial using up to five Delta samples in log(Delta). It does not extrapolate; queries outside the calibrated rho or Delta ranges fail explicitly.

The surface is calibrated for N=500 and the sequence slope and phason recorded in the CSV; the runner verifies those against the selected sequence. It rescales Delta and kappa by t1, so changing the overall hopping scale is supported while preserving rho and Delta/t1. At the 91 samples where `positive_2 < 1e-10`, the lookup uses `positive_3` as the bulk proxy (`kappa = 2*positive_3/N`) while retaining the raw eigenvalues and flags in the CSV. All such samples have a finite third-positive eigenvalue; at 87 points with valid adjacent-rho comparisons it agrees with the neighboring proxy within about 5.1%. The interpolation was checked against withheld direct points, but it remains an estimate between sampled Delta slices.

For compatibility, the old symbols `:user_defined` and `:delta_over_L` still map to `:fixed` and `:two_delta_over_N`. The legacy `kappas` vector is also accepted for fixed mode only when it contains exactly one value; new configs should use `kappa_fixed`. Kappa is passed as one value per evaluated `(rho, Delta)` point, not as multiple alternative values to aggregate.

## Search method

The first slice scans the whole u range. Every later nominal grid slice uses predictions based on previously incorporated observations. Phase 1 is topological and phase 0 is trivial. The stored `gap_count` is the number of phase-0 intervals bounded on both sides by phase 1; leading or trailing phase-0 regions, including the outer trivial region beyond the topological phase, are not counted as gaps. If the trivial-gap count changes, midpoint probes immediately refine the interval between frontiers. An onset is marked resolved only when its sweep-parameter width is within the configured onset tolerance and its endpoint gap counts differ by exactly one; multi-count brackets continue to be bisected even below that tolerance. If the global probe budget is exhausted before a one-count bracket is isolated, the remaining bracket is recorded as pending and frontier advancement stops. Probes are evaluated out of order but incorporated into tracking in sweep order before the next frontier. Track IDs are assigned to probe boundaries as well as frontier boundaries.

When all topological regions are represented in the scanned u range, the trivial-gap count equals the number of topological regions minus one. This identity reflects the alternating sequence of topological regions and the trivial gaps between them; as with other scan results, missed or unresolved features can make the measured count incomplete.

The tracker matches ordered transitions by orientation and predicted u, allowing unmatched edges and new IDs. Confidence requires consecutive converged, unambiguous matches with residuals below `confidence_max_residual`; misses, ambiguity or large residuals reset it. Boundaries are bisected from actual phase-label changes. Predictions get two-sided sampling bands. A single `x0` is at the chain midpoint; multiple positions span `N/2 +/- x0_alpha*N`.

With `skip_trivial_interiors = true`, the padded interior between two confident predicted boundaries of an observed phase-0 interval may be excluded. The candidate interval is recomputed from moving predictions and clipped to the previously observed interval, not kept as a permanent mask. Each exclusion receives audit samples, and both bounding phase transitions must be found in their predicted bands. A phase-1 audit or failed boundary confirmation triggers a full-baseline rescan. The first slice always uses a full baseline. Onset probes may also use exclusions, predicted for each probe from the last committed frontier's tracks; new boundaries observed during bisection become eligible only after the probes are replayed in sweep order. Point rows are actual evaluations, not inferred labels.

Skipping is experimental: an audit can miss a narrow topological region, and a confident extrapolation can still be wrong. Even a full baseline is finite and can miss narrow features. Equal endpoint gap counts can hide appearance, disappearance or merger events between slices. A resolved onset bracket is an observed gap-count change, not proof of the exact physical critical point. Compare against full-scan runs at increasing u and sweep resolutions before relying on skipping.

## Outputs

Each run gets a unique directory. In compact mode, each `slices/slice_NNNN/` contains `slice_data.jld2` with actual point results, predictions and proposed excluded intervals. The root `run_checkpoint.jld2` contains progress tables between slices; `run_summary.jld2` contains the final tables and metadata. Both include the config, tracks, counts, pending brackets and stop reason. In verbose mode, the same tables are written as `slice_summary.csv`, `transition_boundaries.csv`, `onset_brackets.csv`, and per-slice `point_results.csv`, `predictions.csv`, and `excluded_intervals.csv`, alongside the legacy JLD2 metadata files. Partial slice data is saved on stop or budget exhaustion; automatic restart is not implemented.

Boundary-processing scripts read compact JLD2 and legacy CSV runs transparently. See [COMPACT_STORAGE.md](COMPACT_STORAGE.md) for the JLD2 keys, reader compatibility, and usage examples.

When low-lying eigenvalues are disabled, gap fields are missing, not zero, and compact storage omits the `lowest_eigenvalues` column. When enabled, `gap_min`, `gap_mean` and `gap_max` summarize the smallest absolute eigenvalue at each localizer sample. `lowest_eigenvalues` in each point row records signed eigenvalues ordered by absolute value: comma-separated values within each sample, semicolon-separated samples in x0-major, kappa-minor order. Older runs computed low-lying eigenvalues but only saved gap summaries. Per-slice `elapsed_seconds` covers evaluation, `storage_seconds` measures slice serialization, and `wall_seconds` includes both; the final log also reports total run storage and wall times.

## Threading and memory

`blas_threads` sets Julia's BLAS thread count at the start of a run; the launcher initially sets BLAS environment variables to 1, but the configured value is applied by the master. `n_eval_workers` controls concurrent point evaluations, capped by Julia's threads (`SLURM_CPUS_PER_TASK` in the launcher). Avoid oversubscription when testing BLAS parallelism, for example use fewer evaluation workers when increasing BLAS threads. The dominant normal paths use sparse factorization and sparse solves, so BLAS scaling is workload- and library-dependent; a speedup at N=5000 is not guaranteed. Compare throughput and memory on allocated compute nodes, keeping the total CPU allocation fixed.

Invariant-only mode constructs the real BdG Hamiltonian and localizer directly as sparse matrices, without first allocating a dense BdG matrix. Sparse factorization still requires additional memory, and its fill-in depends on the system. The eigenvalue-enabled modes currently construct dense complex matrices before converting to sparse form: at N=5000 the 10000-by-10000 BdG matrix alone is about 1.6 GB, excluding temporary matrices and factorization memory. Both modes can fall back to a dense eigensolve if sparse methods fail; this can be very expensive. Benchmark representative jobs with conservative worker counts and inspect peak memory.

## Launch and tests

Submit from this directory with `sbatch --partition=compute --account=phys030424 runscripts/boundary_master.sbatch config/default_config.jl`, adjusting account, partition, time, memory and CPUs for the system. The launcher loads Julia 1.10.3 and instantiates this project. Relative config paths are resolved from the submission directory; for submission from elsewhere, set `BOUNDARY_SEARCH_DIR` to this directory's absolute path. Slurm logs are written in the submission directory.

### Array of independent runs

Use [the array launcher](runscripts/boundary_array.sbatch) to run the same sweep with one fixed parameter value per Slurm task. No parameter-preparation step is needed. For example, to sweep rho for four fixed Delta values:

For the staged resolution, kappa, skip-efficiency, full-window and lower-Delta rerun configs, see [RUN_PLAN.md](RUN_PLAN.md). The accumulating scientific aims, findings and decisions are recorded in [FINDINGS.md](FINDINGS.md). Those diagnostic configs can be submitted through [the diagnostic array submitter](runscripts/submit_diagnostic_array.sh), which derives the Slurm array length from each config's `fixed_values` and forwards further options to `sbatch`. It uses [a dedicated diagnostic launcher](runscripts/boundary_diagnostic_array.sbatch) requesting 12 CPUs per task, 15 minutes, and 100 GB of memory by default. The submitter supports only `config/diagnostics/*.jl`; for other configs, set `--array=1-N` manually.

1. In [the array configuration](config/array_task_config.jl), set `fixed_parameter = :Delta` and `fixed_values = [0.01, 0.02, 0.05, 0.1]`, or use a Julia range such as `range(0.01, 0.1; length=4)`. Values must be finite and positive. The configuration loads [the base configuration](config/default_config.jl), then overrides the sweep settings in its `merge!` block; adjust `:sweep_parameter`, `:rho_start`, `:rho_max`, `:n_rho_slices`, and other desired settings there. All other settings come from the base configuration.
2. In the array launcher, set `#SBATCH --array=1-4` to match the **one-based** Julia indices of the four values. For a different count, set the last index to `length(fixed_values)`. Too many tasks fail validation; too few leave values unrun. You can limit simultaneous tasks with, for example, `#SBATCH --array=1-4%2`; an `sbatch --array=...` option overrides the directive.
3. From this directory, create the log directory and submit:

```bash
mkdir -p logs
sbatch --partition=compute --account=phys030424 runscripts/boundary_array.sbatch
```

The optional argument selects the array config and defaults to `config/array_task_config.jl`; a custom array config should return a complete configuration dictionary. Resolve its own base-config and helper paths explicitly. Relative command-line paths are resolved from the submission directory; when submitting from elsewhere, set `BOUNDARY_SEARCH_DIR` to this directory's absolute path and create `logs` in the submission directory. Adjust the script's time, memory and CPUs for each task; `n_eval_workers` should match the allocated CPUs. Each task uses the existing single-run master and its own independent evaluation budgets. Slurm snapshots the launch script on submission, but Julia config files are read when each task starts, so do not edit them while tasks are queued or running.

To sweep Delta at fixed rho, set `fixed_parameter = :rho` and, for example, `fixed_values = collect(1.0:0.1:4.0)`. In the `merge!` block set `:sweep_parameter => :Delta` and the desired `:Delta_start`, `:Delta_max`, `:n_Delta_slices`, and Delta spacing. Set `:sweep_mode => :vary_t2` and `:t1_fixed => 1.0` to keep t1 fixed and calculate t2 = rho * t1, or set `:sweep_mode => :vary_t1` and a positive `:t2_fixed` to keep t2 fixed and calculate t1 = t2 / rho. Each task then sweeps the same Delta grid with its chosen rho. For this 31-value example use `#SBATCH --array=1-31`.

For rho sweeps, the fixed parameter can also be `:t1_fixed` with `:vary_t2`, or `:t2_fixed` with `:vary_t1`. For Delta sweeps, `:t1_fixed` or `:t2_fixed` can also be selected; varying the sweep parameter itself is rejected. At startup, all tasks use one shared batch directory under `runs/`, named `boundary_search_array_<timestamp>_<array-job-id>`. Its timestamp is initialized once by the first task to start and shared with the rest, even when tasks start at different times. Each task's run directory remains separate inside that batch directory; its name includes the array job ID, fixed parameter, first and last values, count, task ID, timestamp and individual Slurm job ID. Each task keeps its own `latest_run_root.txt.array<job>_task<index>` pointer. The first and last values in the name are compact, rounded labels, not necessarily minimum and maximum; each task's `array_values.txt` contains the actual Float64 values, full planned list, and a sorted snapshot of every effective configuration value after task-specific overrides. The list describes planned values, not proof that all tasks ran. The base configuration's global stop file remains shared and stops all tasks; each individual run also has its own `STOP_REQUESTED` file. The original single-job submission remains unchanged.

Run the lightweight grid, coverage, tracking and integration tests, including synthetic sweeps in all three directions and a tiny real-localizer smoke test:

```bash
module load languages/julia/1.10.3
julia --project=. test/sweep.jl
julia --project=. test/coverage.jl
julia --project=. test/tracking.jl
julia --project=. test/array.jl
julia --project=. test/physics_modes.jl
JULIA_NUM_THREADS=2 julia --project=. test/integration.jl
```