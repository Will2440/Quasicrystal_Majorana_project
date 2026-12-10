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

## Final focused N=500 diagnostic

The earlier N=500 pilot exposed a narrow phase island near `rho=2.1, Delta=0.1` that the coarse no-skip grid missed. Before launching a long full-scope run, use the three `config/n500_final_diagnostic_*.jl` configs. They hold rho close to `2.1`, use four Delta frontiers, and apply a maximum physical-mu baseline spacing of `0.01` in all modes:

1. guided: spectral seeds and q-certified skipping enabled;
2. no-skip: spectral seeds enabled, q-certified skipping disabled;
3. dense reference: both optimizations disabled.

The work budget is raised to 100,000 localiser points and the rho window is narrow; each job still uses the one-hour test-partition launcher. Submit sequentially and inspect the saved run status after each:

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

Do not proceed to full scope if any run hits a point/rho budget, if the modes disagree on common-point counts or transitions, or if onset brackets are pending or not one-gap brackets. Inspect the q-exclusion audit and Slurm memory accounting as well. A clean result supports the next staged full-range run; it is still not a mathematical proof of exhaustive coverage.

## Local checks

From `boundary_search/`, using the project Julia environment:

```bash
julia --project=. ../hybrid_search/test/runtests.jl
```

The tests compare the normal-state spectrum to the zero-pairing BdG spectrum, exercise IDOS labelling and seed generation, and run a small localiser-backed grid through output generation.
