# Hybrid rho-Delta boundary search

This is a new, experimental search driver alongside `boundary_search/`. It reuses that runner's sequence selection, BdG/localiser physics, phase classifier, transition tracking, boundary refinement, audited exclusions, and compact JLD2 slice storage. The existing runner remains unchanged in its default mode; the only shared extension is an optional spectral-seed list accepted by its slice scanner.

The hybrid search has two levels:

1. **At each `(rho, Delta)` point**, calculate the exact normal-state spectrum at `Delta=0, mu=0`. Use positive eigenvalues as candidate positive-`mu` transition locations. The localiser still classifies every evaluated point and locates/refines actual finite-`Delta` transitions. The normal spectrum never supplies a phase label.
2. **Across `(rho, Delta)`**, scan coarse Delta frontiers at rho rows, audit the Delta intervals, and bisect observed count changes until they are one-gap brackets or the configured onset budget is reached. Refine rho intervals when count profiles disagree, boundary curves depart from their linear midpoint prediction, or the maximum rho spacing requires it.

The search is intentionally conservative about claims of completeness. A finite audit mesh cannot prove that equal-count endpoints hide no narrow pair of transitions. Unresolved multi-gap brackets, rho depth limits, and incomplete regions are recorded rather than treated as converged results.

## Spectral guide and IDOS labels

The zero-pairing normal Hamiltonian is tridiagonal for the hopping-chain model. `core/spectral_guide.jl` diagonalizes it as a `SymTridiagonal` matrix, avoiding a dense BdG diagonalization for guide data. For each normal-state gap, the guide computes the finite-size IDOS fraction `j/N` and searches for `p + q*phi`, recording the best label and residual. It uses the normal `N`-state spectrum, not the doubled BdG spectrum, so the IDOS normalization is explicit.

This adapts the exact level-gap IDOS and parsimonious-label ideas in `simulations/data_processing/hofstadter_processing/idos/processing.jl`. It deliberately does not inherit that helper's superconducting-central-gap masking, merging, or `q` clamping. The Lorentzian-DOS route in `simulations/data_processing/boundary_processing/analyze_bdg_idos_gaps.jl` remains useful as an independent cross-check, but is not used to generate the exact normal-state guide.

Candidate roots receive a symmetric set of local `mu` samples, with the window set by `spectral_seed_window_factor * Delta` (or `spectral_seed_min_window`, whichever is larger). These supplement—not replace—the physical-`mu` baseline grid. A window that is too narrow can miss finite-Delta shifts; increase it based on comparisons with full scans, not just on a good fit to the guide.

### q-labelled exclusions

The search only proposes a skipped `mu` interior when the prior scan has a bounded trivial interval whose center lies inside exactly one confidently labelled positive-energy normal-state gap. Both boundary tracks must also satisfy the existing transition tracker confidence rules, and the same track pair must retain the same `q` for `q_skip_min_consecutive` consecutive Delta frontiers. The existing slice scanner audits exclusions and falls back to a full baseline scan when the audit or boundary confirmation fails.

If labels are ambiguous or a gap center lies outside a labelled spectral interval, that interval is not excluded. Set `skip_trivial_interiors=false` for a no-skip reference. Even with skipping enabled, audits and periodic full-scan comparisons remain necessary.

## Rho-Delta adaptation

The initial rho rows and Delta frontiers are controlled by the config. Each interval between Delta frontiers gets the requested number of extra audit points. Every observed change in bounded trivial-gap count is refined; a bracket is marked `resolved` only when its Delta width is within the existing `Delta_onset_tol` setting and the endpoint counts differ by exactly one. Multi-count brackets are recursively split; exhausted budgets are persisted as pending. `max_rho_rows` caps adaptive rho growth; hitting the cap records `rho_row_budget` in the run status instead of reporting a complete search.

Rho refinement probes interval midpoints and measures:

- count-profile anomalies at common Delta values;
- deviation of observed onset positions from the linear midpoint prediction;
- local ratios between adjacent boundary-family gradients relative to `1/phi`;
- the distance between observed boundary-family counts and nearby Fibonacci numbers.

The golden-ratio and Fibonacci metrics only affect which queued rho interval is explored next. They do **not** justify skipping a region, suppressing a midpoint scan, or asserting that a boundary belongs to a bundle. Bundle membership and Fibonacci multiplicities remain hypotheses to test against the output.

## Outputs

Each run creates a timestamped directory under `output_root`:

- `point_summary.csv`: one record per evaluated `(rho, Delta)`, with gap count, actual point count, spectral-seed count, exclusions, and fallback status.
- `resolved_delta_onsets.csv` and `pending_delta_onsets.csv`: one-gap onset brackets and unresolved brackets.
- `rho_refinement.csv`: midpoint errors, geometric diagnostics, queue priority, and accept/refine/depth-limit decisions.
- `normal_spectrum_rho_*.csv` and `spectral_gap_labels_rho_*.csv`: exact normal-state guide eigenvalues and finite-size IDOS labels.
- `slices/slice_NNNN/slice_data.jld2`: localiser point results, predictions, proposed exclusions, and fallback metadata, using the existing compact-storage format.
- `run_status.txt`: status, total localiser evaluations, rho rows, onset counts, and wall time.

`STOP_REQUESTED` in the run directory or the configured global stop file stops further work; completed slice data and current summaries are retained.

## Test-partition run

`config/test_partition.jl` is a deliberately small end-to-end run: `N=64`, three initial Delta values with one audit subdivision per interval, rho range `1.9–2.1`, a 64-row adaptive cap, and a four-worker limit. This parameter window is chosen to exercise bounded trivial gaps as well as localiser transitions. The launcher requests one hour and 12 GB on the `test` partition. A local run of this exact config completed in 16.0 seconds with 17 rho rows, 35 resolved onset brackets, 43,693 localiser evaluations, and one q-certified interval exclusion; this is not an HPC timing guarantee, so the one-hour allocation remains appropriate for the first cluster run.

From this directory:

```bash
mkdir -p logs
sbatch runscripts/test_partition.sbatch
```

The launcher uses the boundary-search Julia project and the configured `languages/julia/1.10.3` module. To pass a different config:

```bash
sbatch runscripts/test_partition.sbatch /absolute/path/to/config.jl
```

The completed run path is written to `runs/latest_run_root.txt`. Please retain that run directory and return it (or its compact archive plus the Slurm output/error logs) for provisional validation before scaling to the compute partition. The current Slurm account directive follows the existing boundary-search scripts; change it if the test account differs.

## N=500 staged pilot

`N` is the system size. Before the full rho-Delta search, run the three matched N=500 pilot configs below **one at a time**. Each uses the same rho range (`1.9–2.1`), five Delta frontiers (`0.1–0.2`), at most four rho rows, a bounded onset-probe budget, two evaluation workers, and the test-partition launcher (one hour, 12 GB).

1. `config/n500_pilot_guided.jl`: spectral seeds and q-certified skipping enabled.
2. `config/n500_pilot_no_skip.jl`: same spectral seeds, but no q-certified skipping. Comparing this with the guided run isolates the effect of exclusions.
3. `config/n500_pilot_dense_reference.jl`: skipping and spectral seeds disabled, with a maximum physical-`mu` grid spacing of 0.01. The 121-point setting is a minimum; at this pilot's bandwidth the baseline contains about 400 points per scan. Comparing this against the guided results tests whether the guide misses transitions relative to a denser reference.

From `hybrid_search/`, submit each and wait for it to finish before submitting the next:

```bash
sbatch runscripts/test_partition.sbatch config/n500_pilot_guided.jl
sbatch runscripts/test_partition.sbatch config/n500_pilot_no_skip.jl
sbatch runscripts/test_partition.sbatch config/n500_pilot_dense_reference.jl
```

Each config writes its own `runs/latest_n500_*.txt` pointer. Preserve all three output directories and their matching `logs/*_<jobid>.out` and `.err` files. For analysis, compare counts and transition totals at common `(rho, Delta)` points, check every resolved onset is a one-gap bracket within `Delta_onset_tol`, inspect pending onsets and rho `depth_limit` decisions, and compare runtime/peak memory from Slurm accounting if available. The dense-reference run is expected to be the most expensive; if it approaches the one-hour limit, stop there and use its partial status and logs to size a follow-up rather than submitting the full-scope search. These pilots are diagnostic, not a proof of global convergence.

After all three jobs complete, compare their outputs from this directory:

```bash
julia --project=../boundary_search analysis/compare_n500_pilots.jl \
  runs/latest_n500_guided.txt \
  runs/latest_n500_no_skip.txt \
  runs/latest_n500_dense_reference.txt
```

The comparison reports common-point gap/transition mismatches, resolved-onset overlap, pending brackets, and rho depth limits. Treat missing adaptive points or any disagreement as a reason to inspect the individual CSV/JLD2 slices before scaling up.

## Historical focused N=500 diagnostic (not a full-resolution gate)

The earlier N=500 pilot exposed a narrow phase island near `rho=2.1, Delta=0.1` that the coarse no-skip grid missed. The `config/n500_final_diagnostic_*.jl` configs are retained as historical focused diagnostics, but they are **not** a full-resolution convergence gate: their physical-mu spacing is `0.01`, and their inherited kappa setting is not the prescribed `:mu0_surface` mode. Do not use agreement among these three modes as evidence that the full parameter space is converged.

They hold rho close to `2.1`, use five Delta frontiers plus one audit point between each frontier, and compare:

1. guided: spectral seeds and q-certified skipping enabled;
2. no-skip: spectral seeds enabled, q-certified skipping disabled;
3. dense reference: both optimizations disabled.

The configs allow the complete depth-3 rho refinement: 17 rows maximum, with the minimum depth also set to 3 so the narrow rho window is sampled uniformly. Each rho row gets up to 32 Delta-onset probes. With the existing 2,000-point per-slice cap, the worst-case configured workload is about 1.4 million localiser evaluations; the 1.5-million global budget leaves headroom. Each job still uses the one-hour test-partition launcher. Submit sequentially and inspect the saved run status after each:

```bash
sbatch runscripts/test_partition.sbatch config/n500_final_diagnostic_guided.jl
sbatch runscripts/test_partition.sbatch config/n500_final_diagnostic_no_skip.jl
sbatch runscripts/test_partition.sbatch config/n500_final_diagnostic_dense_reference.jl
```

Compare the three outputs with the existing analysis utility, passing their pointers:

```bash
julia --project=../boundary_search analysis/compare_n500_pilots.jl \
  runs/latest_n500_final_guided.txt \
  runs/latest_n500_final_no_skip.txt \
  runs/latest_n500_final_dense_reference.txt
```

These runs remain useful for checking the guide and skip behavior on the narrow window, but a clean result does not establish fine-mu convergence or validate the kappa prescription.

## Full-scope N=500 staged compute campaign

The production-oriented workflow is a persistent sequence of rho-array rounds, not one monolithic job. Each array task computes one rho row (the Delta sweep and its one-gap onset refinement), then saves its normal hybrid-search outputs under the campaign directory. Once a round has finished, `resume` verifies its rows and either resubmits only unfinished rho tasks or writes and submits the next adaptive rho-midpoint round. A later shell session or login can continue the same campaign by using its directory.

The default setup uses the prescribed `:mu0_surface` kappa mode from `boundary_search/data/kappa_mu0_surface_N500.csv`, 61 initial rho anchors from 1 to 4, 21 exponentially spaced Delta frontiers from 1 to 0.001, and a maximum physical-mu baseline spacing of `1.875e-6`. It uses the calibrated N=500 surface as-is; it does not tune kappa to maximize gap counts. Delta onsets must be one-gap brackets no wider than `0.001`, with a per-row onset budget of 10,000. Rho refinement uses the existing profile and boundary-curve criteria, samples at least one midpoint level, permits depth 3, and caps the campaign at 1,000 rho rows.

Each rho task requests 24 CPUs, 64 GB, and 18 hours. This follows the existing high-resolution per-rho estimate of roughly 8–18 hours at 24 CPUs; hybrid overhead and cluster variability mean that 18 hours is a target allocation, not a completion guarantee. By default, the array throttle equals the current round's task count, making every task eligible to run concurrently; Slurm and account/partition limits still determine how many actually start. For the initial 61-rho round, the maximum request envelope is 1,464 CPUs and 3,904 GB if all tasks run together. Set `HYBRID_ARRAY_CONCURRENCY` to a lower positive integer if required by the compute allocation. A full round may still take multiple waves if cluster resources or fair-share limit placement. The stage boundary is deliberately resumable rather than pretending the whole campaign will finish within one 18-hour allocation.

From `hybrid_search/`, start a new campaign:

```bash
runscripts/submit_full_compute_campaign.sh start runs/n500_surface_campaign
```

After the submitted array has fully left the queue, continue or recover the campaign with the same command:

```bash
runscripts/submit_full_compute_campaign.sh resume runs/n500_surface_campaign
```

`resume` refuses to run while the last submitted array is still queued/running. It only advances after every task in the current round has `status=completed`, has no pending Delta onset, and has valid one-gap resolved onsets. If the time limit interrupted a rho task, only that rho value is resubmitted. Its partial run directory is preserved, and the retry writes to a new array output directory; an interrupted rho row restarts from the beginning rather than restoring its in-memory transition-tracking state. Completed rho rows are not recomputed. Check progress at any time with:

```bash
runscripts/submit_full_compute_campaign.sh status runs/n500_surface_campaign
```

The campaign manifest stores the config digest and essential parameters. Keep the config and kappa environment unchanged when resuming; a changed config must start a new campaign. `campaign_status.txt`, each `round_NNN/stage_status.txt`, the task manifests, and `rho_refinement_round.csv` record completion and any rho `depth_limit` intervals. A campaign that reaches depth limits is reported as `completed_with_depth_limits`, not as fully rho-converged. Increase the rho depth/row budget in a new campaign if those intervals require further study. Do not remove the campaign directory between stages.

Kappa fallbacks are explicit and use separate campaign directories:

```bash
HYBRID_KAPPA_MODE=two_delta_over_N \
  runscripts/submit_full_compute_campaign.sh start runs/n500_two_delta_campaign

HYBRID_KAPPA_MODE=fixed HYBRID_KAPPA_FIXED=1e-5 \
  runscripts/submit_full_compute_campaign.sh start runs/n500_fixed_kappa_campaign
```

The mode and fixed value are recorded in the campaign manifest and must be repeated unchanged for every `resume` or `status` command. The alternative modes are comparison options; `:mu0_surface` remains the prescribed default. The Slurm partition and account directives in `runscripts/full_compute_rho_array.sbatch` mirror existing repository examples and may need adjustment for the user's compute allocation.

If `pending_delta_onsets.csv` is nonempty for a completed rho task, the planner stops instead of advancing or silently accepting it. Increase the onset/point budgets in a new campaign configuration before continuing. Slurm logs are in `logs/hybrid_full_<array>_<task>.out/.err`; per-rho summaries, onsets, status and compact slice data are under `runs/n500_surface_campaign/round_NNN/outputs/`.

## Local checks

From `boundary_search/`, using the project Julia environment:

```bash
julia --project=. ../hybrid_search/test/runtests.jl
```

The tests compare the normal-state spectrum to the zero-pairing BdG spectrum, exercise IDOS labelling and seed generation, and run a small localiser-backed grid through output generation.

## Spectral crossing-offset diagnostic

The local diagnostic `analysis/spectral_crossing_offsets.jl` compares the signed BdG spectrum at `mu=0` with the exact real-`mu` locations where the finite-Delta BdG matrix has a zero eigenvalue. For the block form used by the chain, the crossing matrix is the electron hopping block plus the pairing block. It is tridiagonal, and its characteristic polynomial depends only on the products of its opposing off-diagonal bond entries. The solver builds a symmetric tridiagonal matrix with off-diagonal entries equal to the square roots of those products; it has exactly the same characteristic polynomial while avoiding the severe conditioning introduced by squaring odd/even blocks. Real eigenvalues of this matrix are the signed crossing locations, each duplicated in the full BdG pencil.

Run the default `N=200`, `rho=1.5` diagnostic with at most ten Julia worker threads and one BLAS thread:

```bash
julia --threads=10 --project=../boundary_search analysis/spectral_crossing_offsets.jl
```

By default it includes `Delta=0` and 41 log-spaced positive values from `1e-4` to `1.0`, using the same selected sequence as the boundary-search config. `N` must be even for the particle-hole-paired matching used here. Optional positional arguments are `N rho Delta_max n_positive_Delta Delta_min output_dir`; append `refine_min refine_max refine_count` to add a linearly spaced refinement window. The run writes `crossing_offsets.csv`, `delta_summary.csv`, and `run_metadata.toml` to the printed output directory. Reduced eigenvector residuals are checked for every retained root, with direct BdG eigenvalue checks at representative roots for each Delta.

Generate the signed-offset heatmap and real-crossing-count panel with:

```bash
python3 analysis/plot_spectral_crossing_offsets.py /path/to/printed/output_directory
```

The heatmap uses signed `mu=0` energies on the horizontal axis and Delta on the vertical axis. It retains a blue-grey-red signed offset scale, with colorbar ticks labeled as signed powers of ten (for example, `-10^-6` and `+10^-6`) and a discrete green band for `|E_j(mu=0, Delta) - mu_cross| <= 1e-8`. Smaller squares reduce overplotting. Companion panels show the real-crossing count and offset magnitudes. The script also writes `crossing_vs_candidate.png`, which plots candidate energies against actual crossing locations, with the equality line and Delta encoded by a logarithmic color scale. When real roots disappear, matching selects the closest subset of energies; the summary CSV records the number of real crossing locations and unmatched complex roots. Run the focused numerical check with `julia --threads=2 --project=../boundary_search test/spectral_crossing_offsets.jl`.

Compare candidate offsets with neighboring eigenvalue and crossing gaps using:

```bash
python3 analysis/crossing_gap_scaling.py /path/to/printed/output_directory
```

This writes median and 10th-90th percentile scale curves, error-to-spacing ratios, and a per-positive-crossing-rank heatmap. The two mu=0 eigenvalues matched to each duplicated crossing root are treated as a pair: their mean is the candidate centroid, while their separation is reported separately. Delta=0 is omitted from logarithmic plots; centroid errors below `1e-14` are treated as roundoff-limited, and root groups that are no longer two-mode pairs are masked in the rank heatmap.

The same command also writes `crossing_resolution_summary.csv` and `mu_resolution_assessment.png`. For each distinct positive crossing, the candidate-window center is the mean of its matched positive mu=0 energies. Its radius is the larger of (a) the center's distance from the exact crossing and (b) the largest within-group distance from the center, so the window contains both the crossing and the matched candidates. For adjacent groups, the remaining separation is their center spacing minus both radii. A positive minimum separation means the empirical candidate windows do not overlap; half that value is a conservative uniform mu-grid step that guarantees at least one grid point between neighboring windows regardless of grid alignment. A zero or negative value means this criterion cannot separate every adjacent pair even with an arbitrarily fine grid. These are spectral-set diagnostics based on the CSV's ordered matching, not physical eigenvalue-branch tracking or a guarantee that localiser topological boundaries coincide with the spectral crossings.
