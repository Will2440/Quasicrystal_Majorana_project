# Uniform-chain transition-count curve

This follow-up fills in the Δ dependence of the **prediction-enhanced** scan
only; unseeded full-μ reference scans are disabled. It scans the uniform open
chain (`rho=1`, `t1=t2=1`) at `N=200` and `N=500`, using 121 logarithmic Δ
frontiers from `1e-5` to `0.02`, nine samples per spectral-seed window, and
three central localiser positions whose signatures must agree. Kappa follows
`2*Delta/N`. Julia uses at most ten threads and the runner leaves BLAS settings
unchanged.

For even `N`, the zero-pairing open-chain spectrum has `N/2` positive
eigenvalues in the positive-μ half-range. If every crossing produces a
bounded finite-size feature, that gives up to `N/2` gaps and roughly `N`
transition edges (two edges per gap). This is an upper-bound prediction to
test, not a guarantee: adjacent features may merge, and edge features may be
unbounded or unresolved. At larger Δ the uniform-chain bulk phase should be
one connected topological interval ending near `mu=2`; therefore the raw
positive-μ transition count should settle to one outer boundary, not zero.
`internal_transition_count` in the analysis subtracts that outer `1 -> 0`
boundary when it lies within `0.1` of `mu=2`, exposing the finite-size
transition structure that should disappear.

Run locally:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_transition_curve.jl 300 400
```

Pass explicit even system sizes after the runner name; omitting sizes uses the
default `200 500` pair. The summary plot shows only positive-μ internal
transition counts, excluding the persistent outer boundary near μ=2.

Analyze the prediction-enhanced results:

```bash
python3 ../../analysis/summarize_uniform_transition_curve.py \
  runs/uniform_rho1_transition_curve_<timestamp>
```

The first 121-point curve may contain large jumps. Refine each neighboring
frontier interval where the transition count changes by at least 50:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search refine_transition_curve.jl \
  runs/uniform_rho1_transition_curve_<timestamp>
```

The refinement uses 15 log-spaced Δ points per selected interval, still
without reference scans. It also refines sampled zero-to-nonzero changes in
the internal transition count, to better bracket the active-Δ range. Rerun the
analyzer to merge the refinement points into the plotted curve and report.

To compare the active-Δ width across the existing `N=200,500` run and a new
`N=300,400` run:

```bash
python3 ../../analysis/compare_uniform_transition_widths.py \
  runs/uniform_rho1_transition_curve_<new-timestamp> \
  runs/uniform_rho1_transition_curve_<previous-timestamp>
```

The comparison reports the sampled first/last nonzero Δ values and their
neighboring zero-sample brackets, both the absolute Δ width and the
logarithmic span. Interior zero samples are reported separately because the
active region can contain sampled gaps.

For a focused positive-μ edge-resolution check at the sampled transition peak,
run the localiser densely around the highest spectral seeds while keeping the
same κ policy and x₀ samples:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search edge_resolution_diagnostic.jl \
  runs/uniform_rho1_transition_curve_<timestamp> 500 \
  --fine-step=1e-7 --focus-seeds=3 \
  --lower-padding=0.0001 --mu-max=2.0002
```

The diagnostic writes phase samples and transition brackets under the study
directory, and compares them with both the original seeded transitions and a
coarser μ grid. It is an analysis tool only; it does not change the production
transition-prediction search.

For a joint μ–Δ resolution test of the four highest positive-μ seeds at
`N=200`, run:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search delta_mu_edge_scan.jl \
  runs/uniform_rho1_transition_curve_<timestamp>
```

This samples `Δ=0.001–0.0015` at 51 values and the focused
`μ=1.9955–2.001` region at `1e-6` spacing. In the completed run
`uniform_rho1_transition_curve_2026-12-16_16-44-29`, ranks 199 and 200 each
had two detected boundaries for `Δ=0.00103–0.00106`. At `Δ=0.00105`, the
standard all-seed search (9 samples per seed window) still found 198
transitions; increasing only the diagnostic seed-window sampling to 101
points recovered 200 transitions across all 100 positive-μ seeds (99 gaps
reported by the search). This indicates the shortfall at that Δ was a
resolution miss, not evidence that the finite-size ceiling is unattainable.
It does not establish that 101 points per window are needed at every Δ or
system size, so the production search remains unchanged pending a broader
cost/resolution assessment.

The output reports raw transitions, bounded-gap counts, and transitions after
excluding the outer bulk boundary. A peak near `N` transitions and `N/2`
bounded gaps would support the spectral-seed picture. Any shortfall can be
caused by unresolved seed windows as well as by localiser behavior; no
reference mesh is run in this study, so agreement with the prediction or the
finite-size upper bound is not by itself a completeness proof.

## Matched rho=1 and rho=1.1 peak-resolution check

The paired `N=500` comparison uses the same extended `mu=0` kappa surface,
which covers `rho=1.0,1.1` down to `Delta=1e-5`. After the sequential
105-point-per-window peak scans, the ultradense follow-up sampled three
frontiers across each observed peak plateau using 209 points per seed window:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_rho1_1p1_ultradense_peaks.jl \
  runs/rho1_1p1_mu0_surface_N500_2026-12-16_18-46-57
```

In that run, `rho=1.0` returned 398, 414, and 416 transitions across
`Delta=3.5971e-4–3.6982e-4`; `rho=1.1` returned 296, 304, and 304 across
`Delta=9.7354e-4–1.0029e-3`. Thus the denser seed-window sampling did not
raise the previously observed peaks (416 and 304). The `rho=1.1` peak remains
at a larger `Delta` and has fewer detected transitions than the uniform
chain, but these counts are still below the 500-transition working ceiling.
This check narrows the resolution concern but does not establish full
transition completeness or isolate the physical cause of the count difference.

The summary is written to
`runs/rho1_1p1_mu0_surface_N500_2026-12-16_18-46-57/ultradense_peak_summary.csv`.
It records 10 Julia threads and 4 BLAS threads; BLAS threading was not
modified.

## Previous κ-policy comparison at ρ=1.1

The earlier uniform-chain study used `kappa_mode=:two_delta_over_N`, i.e.
`κ=2Δ/N`. To compare against its refined `N=500, ρ=1` curve, run the matching
121-point logarithmic Δ sweep for `ρ=1.1` with nine seed-window samples:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_rho1p1_previous_kappa.jl
```

The runner writes a timestamped study directory. Summarize it and refine the
observed peak with the same κ policy:

```bash
python3 ../../analysis/summarize_uniform_transition_curve.py \
  runs/rho1p1_previous_kappa_N500_<timestamp>
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search refine_rho1p1_previous_kappa_peak.jl \
  runs/rho1p1_previous_kappa_N500_<timestamp>
python3 ../../analysis/summarize_uniform_transition_curve.py \
  runs/rho1p1_previous_kappa_N500_<timestamp>
```

The completed `rho1p1_previous_kappa_N500_2026-12-16_20-43-41` study found
422 transitions for `ρ=1.1` near `Δ=0.00149`; 15-point refinement retained
that peak across `Δ≈0.001477–0.001517`. For comparison, the existing
`ρ=1` curve with the same κ policy reaches 496 transitions across
`Δ≈0.000386–0.000508`. Both remain below the 500-transition working ceiling,
but the old κ policy raises the observed `ρ=1.1` peak from 304 with the
μ=0-surface policy to 422. This is evidence that κ choice materially affects
the detected count; it is not by itself proof that either curve is complete.
The new base sweep uses the same 121 Δ values as the existing `ρ=1` run and
the refinement concentrates additional points around the `ρ=1.1` peak.

## Intermediate-rho continuation

To follow the peak from the periodic chain toward `ρ=1.1`, run the matched
121-logarithmic-Δ sweep. It uses `κ=2Δ/N`, nine samples per spectral-seed
window, three localiser positions, and at most ten Julia threads. The default
is `N=500` and the five intermediate rho values:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_intermediate_rho_sweep.jl
```

Pass an even system size first, followed by any rho values in `[1, 1.1]`, to
run a standalone size-specific study. The following runs the complete seven
rho set at `N=200`:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_intermediate_rho_sweep.jl \
  200 1.0 1.005 1.01 1.025 1.05 1.075 1.1
```

The local runner uses at most ten evaluation workers, leaves BLAS threading
unchanged, suppresses repetitive per-slice logs, and displays a throttled
frontier progress bar. It writes the system size and thread counts into the
sweep manifest.

The runner writes `sweep_manifest.csv` after each completed rho. Combine its
curves with the prior-policy endpoint studies:

```bash
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N500_<timestamp> \
  runs/uniform_rho1_transition_curve_2026-12-16_16-44-29 \
  runs/rho1p1_previous_kappa_N500_2026-12-16_20-43-41
```

For a standalone size-specific sweep containing both endpoints, pass only its
study directory:

```bash
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N200_<timestamp>
```

Then refine Δ around every observed rho peak while holding the standard
nine-point seed-window sampling fixed. This uses 15 logarithmic Δ samples
bracketed by the neighboring coarse frontiers:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search refine_rho_peak_resolution.jl \
  runs/rho_interpolation_N500_<timestamp>
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N500_<timestamp> \
  runs/uniform_rho1_transition_curve_2026-12-16_16-44-29 \
  runs/rho1p1_previous_kappa_N500_2026-12-16_20-43-41
```

For the μ-resolution check, evaluate the center of each refined peak using
105 samples per seed window (up from 9), with the same κ policy:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_rho_peak_high_mu.jl \
  runs/rho_interpolation_N500_<timestamp>
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N500_<timestamp> \
  runs/uniform_rho1_transition_curve_2026-12-16_16-44-29 \
  runs/rho1p1_previous_kappa_N500_2026-12-16_20-43-41
```

The combined table and peak summary distinguish detected counts from the
500-transition working ceiling. Even a plateau near that ceiling is not a
completeness proof; gaps between rho samples or remaining seed-window misses
may still hide changes in the curve.

The 209-point-per-window peak checks are recorded in
`peak_mu_resolution_209_manifest.csv`. Refresh the curve comparison and make
a candidate-location map with:

```bash
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N500_<timestamp> \
  runs/uniform_rho1_transition_curve_2026-12-16_16-44-29 \
  runs/rho1p1_previous_kappa_N500_2026-12-16_20-43-41
python3 analyze_rho_peak_transition_locations.py \
  runs/rho_interpolation_N500_<timestamp>
```

In the completed `rho_interpolation_N500_2026-12-16_21-14-37` study, the
209-point peak checks returned 496, 484, 478, 462, 444, 428, and 424 total
positive-μ transition edges for `rho=1, 1.005, 1.01, 1.025, 1.05, 1.075,
1.1`, respectively. Compared with 105 points per seed window, the first six
counts were unchanged; `rho=1.1` increased by two, from 422 to 424. The
refreshed transition-count curve is `combined_rho_transition_curves.png`.

The candidate map is `peak_candidate_transition_map.png`; its companion CSVs
record per-candidate edge counts and per-rho summaries. At each rho's peak,
the number of candidates with two detected edges fell from 248 at `rho=1` to
210 at `rho=1.1`. Missing candidates are not confined to the high-μ edge:
the `rho=1.1` map also shows incomplete candidate groups near predicted
`mu≈0.17`, `0.54`, `0.77`, `1.56`, and other locations, alongside many near
the upper spectral edge. Most incomplete candidates have no detected edges;
single-edge cases are concentrated among the outer candidates. The locations
and growing number of these holes are consistent with rho-dependent
reorganization/merging of transition features, rather than a uniform
high-μ-only resolution shortfall. However, the map associates each detected
edge with its nearest `Delta=0` candidate and does not prove that every
missing pair physically annihilated; shifts outside candidate windows or
localiser/kappa effects remain possible.

## N=200 rho continuation

The completed seven-rho `N=200` study is
`runs/rho_interpolation_N200_2026-12-16_23-19-10`. It used the same 121-point
Δ sweep, 15-point peak refinements, `κ=2Δ/N`, and 209 seed-window samples at
each refined peak. A targeted 209-point check at `rho=1, Δ=0.00105` was also
needed: the standard peak-centered check found 198 edges, while this known
nearby Δ recovered all 200. To repeat a selected-Δ check, `run_rho_peak_high_mu.jl`
accepts `--delta=<value>` and an explicit rho, for example:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_rho_peak_high_mu.jl \
  runs/rho_interpolation_N200_2026-12-16_23-19-10 \
  --seed-points=209 --delta=0.00105 1.0
python3 plot_rho_transition_curves.py \
  runs/rho_interpolation_N200_2026-12-16_23-19-10
python3 analyze_rho_peak_transition_locations.py \
  runs/rho_interpolation_N200_2026-12-16_23-19-10
```

Best detected counts and the corresponding sampled peak Δ values were:

| ρ | Peak Δ | N=200 edges | N=200 fraction | N=500 edges | N=500 fraction |
|---:|---:|---:|---:|---:|---:|
| 1.000 | 0.001050 | 200 | 100% | 496 | 99.2% |
| 1.005 | 0.002179 | 196 | 98% | 484 | 96.8% |
| 1.010 | 0.002321 | 194 | 97% | 478 | 95.6% |
| 1.025 | 0.002757 | 186 | 93% | 462 | 92.4% |
| 1.050 | 0.003364 | 180 | 90% | 444 | 88.8% |
| 1.075 | 0.003784 | 172 | 86% | 428 | 85.6% |
| 1.100 | 0.004535 | 168 | 84% | 424 | 84.8% |

This two-size comparison does not support a fixed absolute number of lost
edges: at `rho=1.1`, the deficits are 32 of 200 and 76 of 500, while the
fractions detected are similar. The trend is preliminary because only two
sizes have been compared, and a single high-resolution Δ check can still miss
a narrow peak at another rho. The 200, 300, and 400 size runs are needed to
test the scaling more convincingly. The N=200 coarse sweeps took 8.8 minutes,
peak refinements 2.4 minutes, and peak checks 2.9 minutes total; the targeted
extra check took 26 seconds. The manifests record ten Julia threads, while
BLAS remained at its process default (four threads).

## Transition-count curves across system sizes

Plot the full sampled transition-count curves against Δ for each rho at
`N=200`, `500`, and `1000`, with a second panel showing counts divided by `N`.
Colors identify rho consistently; line and marker styles identify system
size. The N=1000 archive may contain only a subset of the rho values.

```bash
python3 plot_transition_count_vs_delta.py \
  runs/rho_interpolation_N200_2026-12-16_23-19-10 \
  runs/rho_interpolation_N500_2026-12-16_21-14-37 \
  ../../runs/rho_interpolation_N1000_2026-12-17_00-02-35.tar \
  --n1000-kappa-ref500 \
  ../../runs/rho_interpolation_N1000_kappa_ref500_2026-12-17_13-28-51.tar
```

The default output is saved beside the N=1000 input as
`<N1000-study>_kappa_ref500_overlay_transitions_vs_delta.png` when the
reference-kappa overlay is supplied. The standard N=1000 curves use the
viridis rho colors; the fixed-reference curves use red shades by rho and are
labeled `N=1000, κ=2Δ/500`. A campaign directory can be passed instead of a
tar archive once its files are available locally.
