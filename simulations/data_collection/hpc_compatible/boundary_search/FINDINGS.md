# Boundary-search diagnostic findings

## Aims

This analysis is meant to produce a reliable and efficient setup for finding gap boundaries in the target rho-Delta space, especially at higher rho and lower Delta. The immediate concern is the observed falloff in gap count as rho increases at fixed Delta: determine which part is a real feature and which part comes from search resolution or spectral-localizer kappa.

The preferred order is to establish correctness with the smallest necessary changes, then optimize runtime:

1. Resolve physical-mu sampling well enough that the detected boundaries and counts are stable under refinement.
2. Choose kappa using the physical lower-bound rationale, approximately `2*E_bulk(mu)/N`, rather than treating the largest gap count as the best result. `2*Delta/N` is a useful inexpensive estimate to test, not a guarantee.
3. Only after a reliable full-scan reference is established, tune `skip_trivial_interiors` and verify that it reproduces the reference.
4. Use the resulting clean dataset to evaluate more substantial predictive searches, including the proposed linear rho-Delta boundary trends.

For these diagnostics, success means reproducible gap counts and transition positions under the relevant numerical refinements, a kappa prescription consistent with the physical bound, converged transition refinements, and no silently excluded or unresolved features. Runtime improvements are secondary to those checks.

## Findings by test step

### Step 1 — physical-mu resolution

The first comparison used Delta = 0.02 and a historical fixed kappa of `1e-5`.

| rho | Uniform u, 10,001 points | Physical-mu spacing <= `2.4e-4` | <= `1.2e-4` | <= `6e-5` |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | 46 | 47 | 47 | — |
| 3.6 | 40 | 44 | — | — |
| 3.8 | 32 | 38 | — | 38 |
| 4.0 | 25 | 31 | 32 | 32 |

**Finding:** Uniform spacing in `u=mu/mu_critical` becomes too coarse in physical mu as rho rises, and misses gaps. The physical-mu grid recovers some of the apparent high-rho falloff, including a narrow interval near rho = 4.0 and `mu ~= 6.03272–6.03284`. The extra-fine run retained the same counts at rho = 3.8 and 4.0, with all tested transition brackets overlapping the corresponding coarser results.

**Decision:** Use a maximum physical-mu baseline spacing of `1.2e-4` for subsequent comparisons. The decrease from 47 gaps at rho = 3.4 to 32 at rho = 4.0 remains at this resolution, so sampling resolution alone does not explain the full falloff. Further halving was not justified by these tests.

### Step 2 — kappa sensitivity at Delta = 0.02

All comparisons use the `1.2e-4` physical-mu spacing cap, full baseline scans, and rho endpoints 3.4 and 4.0. In this implementation, `:two_delta_over_N` means `2*Delta/N`; for Delta = 0.02 and N = 500, the estimate is `8e-5`.

| kappa | Relation to estimate | rho 3.4 gaps / transitions | rho 4.0 gaps / transitions |
| ---: | --- | ---: | ---: |
| `1e-5` | Historical fixed value | 47 / 93 | 32 / 63 |
| `2e-5` | Below estimate | 37 / 73 | 27 / 52 |
| `4e-5` | Below estimate | 27 / 53 | 22 / 42 |
| `8e-5` | `2*Delta/N` | 20 / 38 | 13 / 24 |
| `8.5e-5` | 1.0625x estimate | 20 / 38 | 13 / 24 |
| `9e-5` | 1.125x estimate | 19 / 36 | 13 / 24 |
| `1e-4` | 1.25x estimate | 17 / 32 | 13 / 24 |
| `1.2e-4` | 1.5x estimate | 15 / 28 | 11 / 20 |

All reported transition refinements converged; the runs had no fallbacks or exclusions and took about 22–26 seconds per task.

**Finding — count behavior:** Counts decrease as kappa rises. This is consistent with the warning that too-small kappa can produce extra apparent gaps; it is not evidence that the high-count, low-kappa result is more accurate.

**Finding — endpoint comparison:** At rho = 4.0, the reported topology is stable by count from `8e-5` through `1e-4` (13 gaps / 24 transitions). Between `8e-5`, `8.5e-5`, and `9e-5`, all 24 physical-mu transition brackets match pairwise at each adjacent comparison; maximum center shift is about `1.2e-4`, at the bracket-resolution scale. The `9e-5` to `1e-4` comparison has only 20/24 overlapping brackets despite unchanged counts, so count agreement is not sufficient to establish boundary-position stability.

At rho = 3.4, `8e-5` and `8.5e-5` both report 20 gaps / 38 transitions, but only 32/38 transition brackets overlap. At `9e-5`, the result becomes 19 gaps / 36 transitions; the transition pair near `mu ~= 3.2920` and `3.2927` present at `8.5e-5` is absent. Several other transitions, including neighborhoods near `mu ~= 3.52` and `4.70`, shift outside their previous brackets. Thus the apparent high-rho stability does not extend across both rho endpoints.

Bracket overlap here means intersection of the closed physical-mu intervals from `transition_boundaries.csv`; intervals touching at an endpoint count as overlap. This is a conservative comparison at the resolution reported by the search, not proof that the underlying physical boundaries are identical.

**Decision:** The tested values do not identify a common, physically supported kappa with stable boundary structure at both endpoints. Do not choose kappa by maximizing gap counts, and do not yet run the trivial-interior skipping or full-window comparisons.

### Supplemental diagnostic — coarse mu=0 bulk-gap grid

To check whether the physical kappa scale changes across the rho-Delta window, a local spectrum diagnostic sampled `rho = [1, 2, 3, 3.4, 3.6, 3.8, 4]` and `Delta = [1, 0.177828, 0.031623, 0.02, 0.005623, 0.001, 0.0005]` at `mu=0`. It used N = 500, `t1=1`, `t2=rho`, and the same selected sequence as the boundary search (slope and phason `0.6180339887...`). The script uses the boundary-search BdG Hamiltonian constructor and a dense symmetric eigensolve; it saves the three lowest positive eigenvalues and their count, without storing eigenvectors or the full spectrum. For each point it records the second-lowest strictly positive eigenvalue as `E_bulk_proxy`, then calculates `kappa_proxy = 2*E_bulk_proxy/N`.

The measured kappa-proxy surface is:

| rho | Delta=1 | 0.177828 | 0.031623 | 0.02 | 0.005623 | 0.001 | 0.0005 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 8.00e-3 | 1.42e-3 | 2.57e-4 | 1.66e-4 | 5.94e-5 | 3.04e-5 | 2.77e-5 |
| 2.0 | 5.74e-3 | 7.17e-4 | 8.08e-5 | 4.72e-5 | 1.52e-5 | 8.48e-6 | 7.88e-6 |
| 3.0 | 4.15e-3 | 3.04e-4 | 1.83e-5 | 9.54e-6 | 2.72e-6 | 1.57e-6 | 1.47e-6 |
| 3.4 | 3.68e-3 | 2.19e-4 | 1.06e-5 | 5.31e-6 | 1.47e-6 | 8.54e-7 | 8.02e-7 |
| 3.6 | 3.47e-3 | 1.86e-4 | 8.12e-6 | 4.01e-6 | 1.10e-6 | 6.40e-7 | 6.02e-7 |
| 3.8 | 1.10e-16* | 1.59e-4 | 6.29e-6 | 3.07e-6 | 8.27e-7 | 4.85e-7 | 4.56e-7 |
| 4.0 | 3.10e-3 | 1.37e-4 | 4.92e-6 | 2.36e-6 | 6.30e-7 | 3.71e-7 | 3.49e-7 |

Values are `2*E_bulk_proxy/N`; per-point eigenvalue summaries are in [`samples.csv`](../../local_machine/results/kappa_bound_mu0_2026-12-09-12-22-08/samples.csv), with method and selected-sequence metadata in [`metadata.txt`](../../local_machine/results/kappa_bound_mu0_2026-12-09-12-22-08/metadata.txt).

**Finding — rho dependence:** At Delta = 0.02, the estimate falls from `1.664e-4` at rho = 1 to `5.307e-6` at rho = 3.4 and `2.362e-6` at rho = 4. This is about 15x and 34x below `2*Delta/N = 8e-5` at the two Step 2 endpoints. The effective scale is therefore strongly squeezed with rho in the region of the kappa comparison.

**Finding — Delta dependence:** The rho dependence is not captured by a single multiplier on `2*Delta/N`. At rho = 4, the ratio `kappa_proxy/(2*Delta/N)` changes from about `0.0295` at Delta = 0.02 to `0.1747` at Delta = 0.0005. At rho = 1 it is already `2.08` at Delta = 0.02 and rises further at the smaller Delta samples. A rho-Delta lookup/interpolation is more promising than either a universal fixed kappa or a rho-only correction.

**Caveat — near-zero modes and interpolation:** At rho = 3.8, Delta = 1, the saved grid run's three lowest positive values are approximately `1.07e-16`, `2.75e-14`, and `0.819`; a repeat eigensolve returned two values of order `1e-14` before the `0.819` level. The second-positive proxy is therefore dominated by near-zero modes at this point. The working physical interpretation is that additional near-zero positive eigenvalues can be mid-gap phason modes; they do not automatically imply a bulk-gap closing. Smooth or interpolate over such samples where appropriate, while retaining the raw eigenvalues as flags. The strict positive-eigenvalue count ranges from 499 to 501 because near-zero values can change sign at floating-point precision; the CSV retains the first three positive values and the count to flag such cases. At small Delta, finite-size level spacing also matters: these estimates are for N = 500 and should not be transferred to another N without recalibration.

**Decision:** This 49-point grid was a pilot for the rho- and Delta-dependent prescription. Its values are superseded where the expanded production base mesh below overlaps it.

### Expanded mu=0 kappa proxy — production base mesh

The local script now uses the exact configured base mesh: 61 rho values from 1.0 to 4.0 in steps of 0.05, crossed with the 11 exponentially concentrated Delta slices from 1.0 to 0.001. The 671 dense eigensolves completed in 3,534 seconds using 10 BLAS threads. All rows were finite, and the 14 exact `(rho, Delta)` overlaps with the earlier pilot reproduce identically.

Raw results: [`samples.csv`](../../local_machine/results/kappa_bound_mu0_2026-12-09-14-05-50/samples.csv) and [`metadata.txt`](../../local_machine/results/kappa_bound_mu0_2026-12-09-14-05-50/metadata.txt). Adaptive Delta-onset points are not in this base mesh.

The second-lowest-positive proxy is near numerical zero (`positive_2 < 1e-10`) at 91/671 points, all at Delta >= 0.074679; none of the 11 Delta slices at or below 0.044244 have such a sample. The raw eigenvalues remain flagged. At all 91 flagged points, `positive_3` is finite and above the threshold; at the 87 points with valid adjacent-rho neighbors, its proxy matches their geometric mean within about 5.1%. This supports using the third-positive eigenvalue as a bulk proxy at those flagged cells, rather than passing a near-zero value to the search.

Representative clean-region values show the strong rho and Delta dependence:

| rho | kappa proxy at Delta = 0.0238425 | kappa proxy at Delta = 0.001 |
|---:|---:|---:|
| 1.0 | `1.963e-4` | `3.041e-5` |
| 2.0 | `5.774e-5` | `8.475e-6` |
| 3.0 | `1.214e-5` | `1.570e-6` |
| 3.4 | `6.839e-6` | `8.539e-7` |
| 3.6 | `5.202e-6` | `6.401e-7` |
| 3.8 | `3.993e-6` | `4.848e-7` |
| 4.0 | `3.091e-6` | `3.709e-7` |

As an initial interpolation check, log-log interpolation in Delta between 0.010167 and 0.0238425 was compared with the earlier direct Delta = 0.02 samples at seven rho values. It overestimates those direct kappa proxies by 0.84–3.98% (mean absolute error 2.92%); linear interpolation in Delta is worse. This confirmed that Delta = 0.02 should be measured directly for the immediate diagnostic rather than supplied by a simple interpolant.

The exact Delta = 0.02 slice has now been calculated at all 61 rho anchors with 10 Julia threads and one BLAS thread. All 61 second-positive values are above `1e-10`, and the seven points overlapping the earlier direct samples agree to floating-point precision. Results are in [`samples.csv`](../../local_machine/results/kappa_bound_mu0_2026-12-09-15-11-49/samples.csv), with execution details in [`metadata.txt`](../../local_machine/results/kappa_bound_mu0_2026-12-09-15-11-49/metadata.txt). Representative values are `1.6640e-4` at rho = 1, `5.3071e-6` at rho = 3.4, and `2.3616e-6` at rho = 4.0.

The runtime surface now combines both direct CSV runs into [`kappa_mu0_surface_N500.csv`](data/kappa_mu0_surface_N500.csv), with 732 unique samples over 61 rho values and 12 Delta values. At calibrated nodes, valid `positive_2` values are preserved and the 91 flagged cells use `positive_3`. For adaptive Delta values, a local polynomial in `(log Delta, log kappa)` using up to five neighboring slices was compared with 21 withheld direct points: mean absolute error was 0.27%, with a maximum of 1.14%. Leave-one-out rho interpolation across valid nodes had 0.06% mean absolute error and 0.64% maximum absolute error.

**Decision:** The parameter-aware lookup is implemented as `kappa_mode=:mu0_surface`. It checks N and the selected sequence metadata, rescales for t1, records the selected kappa per point and slice, and fails outside the calibrated surface. Use it for fixed-prescription convergence runs; the interpolation error remains part of the uncertainty when probing between Delta slices.

### Step 2.1 — kappa values guided by the mu=0 surface

At Delta = 0.02, each rho endpoint was tested at its sampled `kappa_proxy` and at 1.5x that value. The comparison reference is the existing full-scan `kappa=1e-5` result at the same rho and physical-mu spacing.

| rho | kappa proxy | Gaps / transitions | 1.5x proxy | Gaps / transitions | `1e-5` reference | Gaps / transitions |
|---:|---:|---:|---:|---:|---:|---:|
| 3.4 | `5.307e-6` | 49 / 97 | `7.961e-6` | 51 / 101 | `1e-5` | 47 / 93 |
| 4.0 | `2.362e-6` | 52 / 103 | `3.542e-6` | 49 / 97 | `1e-5` | 32 / 63 |

All four Step 2.1 runs had no fallbacks or exclusions, and all transition refinements converged. Wall times were about 24–26 seconds per task.

**Finding — dropoff response:** At the sampled mu=0 kappa values, the count increases from rho = 3.4 to rho = 4.0 (49 to 52), so the prior high-rho count dropoff is no longer present in this comparison. At 1.5x the proxy, counts are also similar (51 and 49). This supports the hypothesis that a rho-dependent kappa is important, but does not yet prove these counts are the physically correct topology.

**Finding — remaining kappa sensitivity:** The behavior is not monotone across both endpoints. At rho = 3.4, increasing kappa from the proxy to 1.5x increases the count by two gaps. At rho = 4.0, it decreases the count by three gaps. Of the transitions compared using closed physical-mu bracket overlap, 80 overlap between the two rho-3.4 runs, while 96 of the shorter rho-4.0 transition list overlap. Against the `1e-5` reference, only 55/93 and 82/93 brackets overlap at rho = 3.4; at rho = 4.0, 40/63 and 42/63 overlap. The rho-4.0 pair is locally much more consistent with each other than with the old reference.

**Decision:** These results support continuing with a rho-dependent kappa guided by the mu=0 surface, while showing the boundary topology is still kappa-sensitive. Do not start the skip-efficiency comparison yet. The next test brackets the kappa response more finely around the current values and toward the `1e-5` reference.

### Step 2.2 — refine the kappa bracket

The four Step 2.2 runs again used full baseline scans at Delta = 0.02 and the `1.2e-4` physical-mu spacing cap. They completed without fallbacks or exclusions; every sampled point was a baseline point (`n_predictions = 0`), and the transition rows report `converged = true`. Wall times were 23–25 seconds.

| rho | kappa | Gaps / transitions |
|---:|---:|---:|
| 3.4 | `6.634e-6` | 51 / 101 |
| 3.4 | `9.287e-6` | 49 / 97 |
| 4.0 | `4.723e-6` | 43 / 85 |
| 4.0 | `7.085e-6` | 38 / 75 |

At rho = 3.4, the count is flat at 51 for the `6.634e-6` and `7.961e-6` runs from Step 2.1; 96 of the 101 transition brackets overlap one-to-one. The `9.287e-6` result drops to 49 gaps but still shares 92 of 97 brackets with the `7.961e-6` run. This gives a promising locally stable range around `6.6e-6`–`8.0e-6`, though not a proof of physical correctness.

At rho = 4.0, counts decline across the tested sequence: 52 at `2.362e-6`, 49 at `3.542e-6`, 43 at `4.723e-6`, and 38 at `7.085e-6`. Adjacent one-to-one bracket overlap is 96/97, 82/85, and 61/75, respectively. Thus most transitions remain in place between the first two samples despite three fewer gaps; topology changes become more substantial at larger kappa. Do not interpret the higher count at lower kappa as automatically more correct.

**Decision:** The rho = 3.4 results are sufficiently consistent to stop adding kappa samples there for this diagnostic. Before the planned rho = 4.0 kappa midpoint, test whether the current one-position result is spatially representative. The search already accepts multiple localiser positions, and this higher-rho check could change the interpretation of the kappa sweep.

### Spatial-consistency diagnostic

The localiser supports multiple `x0` positions per sampled `(rho, Delta, mu, kappa)`. With multiple positions, the phase label is a vote: `topo_fraction` is the fraction of samples whose invariant exceeds the topological threshold, and the existing `topological_fraction = 0.5` setting classifies by majority. `invariant_min` and `invariant_max` are also stored per point. For one kappa and three positions, `topo_fraction` directly reports agreement as 0, 1/3, 2/3, or 1. Individual position labels are not separately persisted, so this first run screens for spatial sensitivity; if it finds meaningful disagreement, a position-resolved output would be the next improvement.

Run one full-baseline diagnostic at rho = 4.0, Delta = 0.02 and the mu=0 kappa proxy (`2.362e-6`), matching the existing center-only run in every other setting. Use three positions over a central quarter of the chain (`x0_alpha = 0.125`; for N = 500 these are x0 = 187.5, 250, and 312.5). Compare pointwise `topo_fraction`/invariant ranges as well as majority-vote gap counts and transition brackets against the existing single-position output. This isolates position sampling from the kappa change.

The existing center-only baseline task took about 25 seconds. The three-position full-window task completed in 33.7 seconds, about 1.3x the center-only wall time rather than the naive 3x estimate. Do not interpret a changed majority-vote count alone as evidence of spatial variation: verify that `topo_fraction` is fractional near the affected transitions.

### Step 2.3–2.4 results — spatial check and kappa midpoint

Both runs used full baseline scans with no fallback or exclusions; all sampled points were baseline points.

| rho | kappa | x0 positions | Gaps / transitions | Wall time |
|---:|---:|---:|---:|---:|
| 4.0 | `2.362e-6` | 1 (center) | 52 / 103 | 25.6 s |
| 4.0 | `2.362e-6` | 3 (central quarter) | 53 / 105 | 33.7 s |
| 4.0 | `2.952e-6` | 1 (center) | 49 / 97 | 25.2 s |
| 4.0 | `3.542e-6` | 1 (center) | 49 / 97 | 25.5 s |

For the three-position scan, `topo_fraction` was fractional at 127/57,084 sampled points (0.22%): 45 points were 1/3 topological and 82 were 2/3. The majority label differed from the center-only result at just four points: three center-topological points became majority-trivial, while one center-trivial point became majority-topological. All 103 center-only transition brackets match one-to-one with the spatial-majority scan. Of the 127 fractional points, 119 are within two baseline mu spacings of a center-only transition; the remainder are still within 0.00162 in mu of a transition.

On the full-window grid, the spatial scan's one additional gap (two transitions) near mu = 6.03446 appeared as a single majority-topological sample, with majority-trivial samples immediately on either side. The narrow local refinement below resolves whether that was just coarse-grid aliasing.

The kappa midpoint gives 49 gaps / 97 transitions, matching the `3.542e-6` run at both count and all 97 transition brackets. The proxy result has three more gaps, though its 97 common brackets overlap the midpoint run. This suggests a single-position stability plateau from about `2.952e-6` to `3.542e-6`; it does not establish which topology is physically correct or settle the spatially marginal feature.

### Step 2.5 results — fine local spatial scan

The local scan covered mu = 6.03243–6.03700 at rho = 4.0, kappa = `2.362e-6`, with the same three x0 positions. It evaluated 301 baseline points, with no predictions, exclusions or fallbacks, and took 11.4 seconds.

The second majority-topological island persists over nine fine-grid samples from mu = 6.034348 to 6.034470; its transition centers are approximately 6.034340 and 6.034477, a width of about `1.37e-4`. The first nearby island also appears, over 16 samples from 6.032673 to 6.032902. Both islands have `topo_fraction = 2/3` throughout: two sampled x0 positions classify them as topological and one as trivial. Thus the feature is not merely a one-bin mu-grid artifact, but neither is it unanimous across the tested central positions. It is a narrow, spatially nonuniform region.

**Decision:** Increase the spatial sample to five positions over the same central quarter and repeat this local scan. This checks whether the two-of-three result is stable when two additional positions are included. Keep skip-efficiency testing gated until the spatial consensus and kappa choice are settled.

### Step 2.6 results — five-position vote stability

The five-position local scan also evaluated 301 baseline points, with no predictions, exclusions or fallbacks, and took 11.7 seconds. Its majority labels and all four transition brackets are identical to the three-position scan.

The first narrow island remains majority-topological at 3/5 positions for all 16 samples. The second remains majority-topological at 3/5 for three samples and 4/5 for six samples. No point in either island is unanimous across all five x0 positions. Thus the majority-vote result is stable to adding two interior positions, but the features are still spatially mixed rather than shared by the whole sampled central range.

**Decision:** Check whether this x0-vote behavior persists at the candidate kappa plateau by running a full-window five-position scan at rho = 4.0 and kappa = `2.952e-6`. This will determine whether the center-only plateau survives spatial aggregation across the entire mu window. Do not start skip-efficiency comparisons until that reference is assessed.

### Step 2.7 results — full-window five-position midpoint

The full-window run at rho = 4.0 and kappa = `2.952e-6` used five x0 positions, completed 57,084 baseline points with no exclusions or fallbacks, and took 41.4 seconds. It gives 50 gaps / 99 transitions versus 49 / 97 at the center-only position. All 97 center-only transition brackets match one-to-one; the two extra transitions enclose a majority-topological sample near mu = 6.03446, matching the narrow island seen at the proxy kappa.

Only two sampled phase labels differ from center-only: at mu ≈ 0.50915 the five-position majority is trivial while the center is topological; at mu ≈ 6.03446 the five-position majority is topological while the center is trivial. `topo_fraction` is fractional at 185/57,084 points (0.32%), indicating mixed localizer labels remain concentrated in a small fraction of the full scan. This supports broadly similar center and majority-vote topology, but confirms the narrow high-mu island under the five-position rule at both tested kappas. Its width at midpoint kappa still needs fine-mu resolution.

**Decision:** Run two independent diagnostics in parallel: refine the high-mu island at the midpoint kappa, and test the other end of the candidate kappa plateau (`3.542e-6`) with five positions over the full mu range. If both support the same multi-position topology, proceed with that spatial convention to a full-scan/skip comparison; if not, continue targeted calibration before Step 3.

### Step 2.8–2.9 results — midpoint refinement and plateau endpoint

The five-position local refinement at kappa = `2.952e-6` found two majority-topological intervals: 14 samples between mu = 6.032689–6.032887 and 7 samples between mu = 6.034363–6.034454. Both are supported by exactly 3/5 x0 positions at every sample; the second interval is about `1.07e-4` wide. The same two intervals at kappa = `2.362e-6` were 16 and 9 samples, respectively, and the second was about `1.37e-4` wide. Thus the narrow feature persists at the midpoint but shrinks slightly with increasing kappa, and remains a majority-only spatial result.

The full-window five-position run at kappa = `3.542e-6` gives 50 gaps / 99 transitions, matching the `2.952e-6` five-position result. All 99 transition brackets overlap one-to-one across the two kappas. Against the center-only `3.542e-6` result (49 / 97), 97/97 center brackets match and the five-position majority adds the same narrow high-mu interval; only four sampled phase labels differ. Mixed x0 classifications occur at 236/57,084 points (0.41%). The run had no predictions, exclusions or fallbacks and took 43.4 seconds.

**Finding:** The five-position majority topology is stable across the candidate kappa plateau `2.952e-6`–`3.542e-6`, with 50 gaps / 99 transitions at both endpoints. The high-mu island also persists at both kappa values, but local refinement shows it has only 3/5 spatial support across its width. This is repeatable under the tested majority rule, not unanimous topology.

**Decision:** Before skip tuning, check the spatial/kappa profile at intermediate rho values. At Delta = 0.02, use 1.25x the mu=0 proxy at rho = 3.4, 3.6 and 3.8 (the rho = 4.0 result is already available). Pair center-only and five-position scans at rho = 3.6 and 3.8, and compare rho = 3.4 against its existing center-only run. These five independent scans can run in parallel. Keep the lower-Delta continuation secondary until the rho profile is understood.

### Step 2.10 results — intermediate-rho spatial check

All scans were full baseline scans at Delta = 0.02 with no exclusions or fallbacks. At each rho, the five-position majority preserves every center-only transition bracket and adds exactly one narrow majority-topological interval:

| rho | kappa | Center gaps / transitions | Five-position gaps / transitions | Center brackets matched | Added island transition centers (mu) | Mixed-position samples |
|---:|---:|---:|---:|---:|---:|---:|
| 3.4 | `6.634e-6` | 51 / 101 | 52 / 103 | 101 / 101 | 5.204181, 5.204421 | 398 / 49,667 (0.80%) |
| 3.6 | `5.019e-6` | 54 / 107 | 55 / 109 | 107 / 107 | 5.480436, 5.480556 | 273 / 52,139 (0.52%) |
| 3.8 | `3.832e-6` | 52 / 103 | 53 / 105 | 103 / 103 | 5.757170, 5.757290 | 218 / 54,611 (0.40%) |

The added interval is represented by a single majority-topological baseline sample at each rho, supported by 3/5 x0 positions. The majority label differs from center-only at only 6, 3 and 4 sampled mu values, respectively. Five-position runs took 37.6–43.2 seconds versus 23.4–25.1 seconds for center-only scans, about 1.6–1.7x the observed cost.

The interval center shifts from mu ≈ 5.2043 to 5.4805 to 5.7572 as rho increases by 0.2, an approximately linear drift of 1.38 in mu per unit rho. This makes the feature look systematic rather than an isolated rho = 4.0 anomaly. It is still a narrow, spatially mixed majority result, not unanimous topology; the intermediate-rho tests also use only one kappa each, so they do not establish kappa-independence. The rho = 4.0 refinements already show a related interval is resolved over several fine-grid samples, also with 3/5 support.

**Finding:** The five-position majority convention generalizes across rho = 3.4–4.0: it retains the center-only boundary set and consistently adds one high-mu gap. The center-only method therefore misses a reproducible spatial-majority feature, but the available output does not show which individual positions support it or establish that a 3/5 vote is the physically correct rule.

**Decision:** Refine the added interval at rho = 3.4, 3.6 and 3.8 with five positions, the same kappa values, and a 2e-5 physical-mu spacing cap. Then use the five-position full scan as the reference for a matched skip-enabled comparison, while retaining the 3/5 support as an explicit ambiguity in the reported boundary data. Do not select kappa by maximizing gap count.

## Revised objective and diagnostic sequence

The working physical assumption is that the mu = 0 bulk-gap estimate defines the kappa lower-bound prescription for each `(rho, Delta)`. Kappa is therefore not a free tuning parameter to select by maximizing counts or by demanding identical transition locations across kappas. At fixed kappa, the spectral-localiser signature can change as its eigenvalues cross zero; changing kappa can move transitions in mu and move gap-onset locations in rho-Delta. The objective is to hold the prescribed kappa fixed while testing whether the computed gap count is stable under improvements to the numerical search.

The existing mu = 0 proxy calculation samples 49 `(rho, Delta)` pairs. The calibrated production window has 61 rho anchors (`1.0:0.05:4.0`) and 11 base Delta slices (`1.0` to `0.001`), with additional adaptive onset slices. The existing surface is a useful pilot, not yet a full-window kappa prescription. The local calculation script is [`kappa_bound_mu0_grid.jl`](../../local_machine/kappa_bound_mu0_grid.jl).

### Gate A — establish the prescribed kappa surface

Calculate the mu = 0 proxy across the production rho-Delta mesh, retaining the raw low positive eigenvalues and flags for near-zero/mid-gap-mode cases. Produce a cached table or surface returning one prescribed kappa for every `(rho, Delta)` point. For adaptive onset slices, evaluate and cache additional points or interpolate only within a surface whose interpolation has been checked against withheld direct eigensolves. Keep the existing caveat that the second-lowest strictly positive eigenvalue can be contaminated by near-zero modes; do not silently treat flagged values as ordinary bulk gaps.

### Gate B — apply the surface in the boundary search

The search now supports `:fixed`, `:two_delta_over_N = 2*Delta/N`, and the parameter-aware `:mu0_surface` lookup. The surface receives both rho and Delta, records the selected kappa in every result, and fails explicitly outside its calibrated domain. Do not pass several kappa values together as a substitute: the current classifier aggregates those samples rather than treating them as alternative parameter settings.

### Gate C — first mu-resolution results at Delta = 0.02

The `diag_gate_c` arrays ran full baseline scans at the exact Delta = 0.02 surface nodes, with `skip_trivial_interiors=false`, comparing physical-mu caps of `1.2e-4` and `6e-5`. All six tasks completed without exclusions; runtime was about 25 seconds at the coarser cap and 33–37 seconds at the finer cap. The logged `kappa_values` match the direct surface values:

| rho | kappa | 1.2e-4: points, gaps / transitions | 6e-5: points, gaps / transitions | coarse transitions matched |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | `5.307055427e-6` | 49,667; 48 / 97 | 99,333; 49 / 99 | 97 / 97 |
| 3.8 | `3.065521930e-6` | 54,611; 53 / 107 | 109,221; 53 / 107 | 107 / 107 |
| 4.0 | `2.361629269e-6` | 57,084; 51 / 103 | 114,166; 53 / 107 | 103 / 103 |

Every coarse transition bracket overlaps a fine bracket with the same orientation. The finer scans add one transition pair at rho = 3.4 and two pairs at rho = 4.0; rho = 3.8 is unchanged. The new rho = 3.4 pair encloses just one trivial-phase sample at `mu = 5.015062786`. The two rho = 4.0 pairs enclose one topological-phase sample each at `mu = 3.875908720` and `6.014951457`. Their transition pairs are separated by approximately one fine-grid step (`6e-5`), so these narrow features are not yet resolved and should not be treated as settled gaps/islands.

The apparent count decrease from rho = 3.8 to 4.0 at `1.2e-4` disappears at `6e-5` (both report 53 gaps). This is encouraging for the original dropoff concern, but the new one-sample features at rho = 3.4 and 4.0 mean Gate C has not converged. The `1.2e-4` surface-mode phase labels at rho = 3.4 and 4.0 are identical point-for-point to the archived fixed-kappa scans. The archived summaries reported one extra gap at each point; recomputing the current bounded-interior definition from those same labels yields 48 and 51, respectively, because the upper search endpoint is in the trailing trivial phase and is not a bounded gap. Use the Gate C counts consistently for subsequent comparisons.

The `3e-5` full scans are complete at rho = 3.4 and 4.0. Both reproduce their `6e-5` counts and transitions (49 gaps / 99 transitions and 53 / 107, respectively); all 99 and 107 same-orientation transition brackets overlap between resolutions. No baseline points were predicted or excluded. The scans used 198,664 and 228,330 baseline points and took 52.7 and 56.5 seconds, respectively.

The narrower features separate into two cases:

- At rho = 3.4, the trivial-phase interval near `mu = 5.015` now contains three adjacent baseline samples (`5.015028`, `5.015058`, `5.015088`). Its transition centers are `5.015013` and `5.015103`; the feature is supported at both resolutions.
- At rho = 4.0, the topological island near `mu = 3.8759` contains two adjacent samples (`3.875896`, `3.875926`). Its transition centers, `3.875881` and `3.875941`, are separated beyond their brackets, confirming a narrow but nonzero interval.
- The other rho = 4.0 topological sample near `mu = 6.014978` initially remained isolated at `3e-5`; the targeted scan below resolves it as a finite, very narrow island.

The targeted rho = 4.0 scan covered `mu = 6.0144–6.0155` with 501 baseline points, a `3e-6` spacing cap, and `transition_u_tol=1e-8`. It evaluated 513 points total (12 transition-refinement evaluations), had no exclusions or predictions, and took 12.15 seconds. The two converged transition centers are `6.0149511516` (`0 -> 1`) and `6.0149786516` (`1 -> 0`); each bracket is only `3.4375e-8` wide and the brackets are disjoint. The resulting topological island has width about `2.75e-5` in mu and is sampled at 13 baseline points. The local scan's `gap_count=0` is expected for a cropped window: the bounded-gap counter does not count the incomplete trivial interval at its upper edge. Use its two transitions and point labels to characterize the island, not its gap count.

At Delta = 0.02, the rho 3.8 to 4.0 count drop is absent at both `6e-5` and `3e-5`, and the apparently single-sample rho = 4.0 island is a real finite-width feature. Continue Gate C at the lower target Delta (`0.001`), retaining the surface kappa and full scans.

### Gate C follow-up — mu-resolution at Delta = 0.001

The low-Delta arrays sampled exact calibrated surface nodes, with full scans and trivial-interior skipping disabled. The prescribed kappa was identical between the two spacings at each rho:

| rho | kappa | 6e-5: gaps / transitions | 3e-5: gaps / transitions | 6e-5 brackets matched |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | `8.539241265e-7` | 17 / 36 | 19 / 40 | 32 / 36 |
| 3.8 | `4.848009342e-7` | 7 / 16 | 15 / 32 | 16 / 16 |
| 4.0 | `3.708997189e-7` | 3 / 8 | 15 / 32 | 8 / 8 |

All scans had zero predictions and exclusions. Runtime was 33–35 seconds at `6e-5` and 50–59 seconds at `3e-5`. Counts are not converged: halving the cap adds 2, 8, and 12 gaps, respectively. All coarse boundaries at rho = 3.8 and 4.0 persist, but the finer scans add 8 and 12 single-baseline-sample topological islands. At rho = 3.4, four such islands appear while two coarse features near `mu = 3.295` and `4.667` disappear, producing a net increase of two gaps.

The `converged` flag in these transition tables is not evidence that these narrow features are resolved. Every transition has `refinement_iters=0`; the default `transition_u_tol=1e-4` is looser than the baseline grid spacing in normalized `u`, and bracket widths are exactly one physical-mu grid cell (`3e-5` or `6e-5`). The newly detected single-cell islands therefore remain tentative. The low-Delta data strongly support mu under-resolution as a cause of the apparent high-rho count drop, but clean gap counts still require another refinement.

The `1.5e-5` follow-up at the same rho values, with `transition_u_tol=1e-7`, is summarized next.

### Gate C follow-up — Delta = 0.001 at 1.5e-5

The `1.5e-5` full scans preserve every same-orientation `3e-5` transition bracket and add 3, 6 and 5 additional topological islands at rho = 3.4, 3.8 and 4.0:

| rho | kappa | 3e-5: gaps / transitions | 1.5e-5: gaps / transitions | 3e-5 brackets matched |
| ---: | ---: | ---: | ---: | ---: |
| 3.4 | `8.539241265e-7` | 19 / 40 | 22 / 46 | 40 / 40 |
| 3.8 | `4.848009342e-7` | 15 / 32 | 21 / 44 | 32 / 32 |
| 4.0 | `3.708997189e-7` | 15 / 32 | 20 / 42 | 32 / 32 |

All 1.5e-5 transitions were bisected (44–46 edges per task) with a maximum physical-mu bracket width of `4.69e-7`; there were no predictions or exclusions. The additional islands each contain one baseline sample at this spacing, with refined boundary separations of about `6e-6` to `25e-6`. Thus the detected islands have nonzero width under the prescribed-kappa signature, but the full counts are still not converged: each halving continues to reveal new intervals. The high-rho drop is much smaller than at `6e-5` (the 1.5e-5 counts decrease from 22 at rho = 3.4 to 20 at rho = 4.0), but do not yet interpret that residual as converged physical behavior.

The paired full-window scans at `7.5e-6` and `3.75e-6` now agree at every tested rho:

| rho | kappa | gaps / transitions at both caps | same-orientation brackets matched |
| ---: | ---: | ---: | ---: |
| 3.4 | `8.539241265e-7` | 22 / 46 | 46 / 46 |
| 3.8 | `4.848009342e-7` | 23 / 48 | 48 / 48 |
| 4.0 | `3.708997189e-7` | 22 / 46 | 46 / 46 |

All transitions were bisected, with maximum physical-mu bracket width `4.69e-7`; matched centers differ by at most `3.68e-7`. No transition is unique to either grid, and there were no predictions or exclusions. Compared with `1.5e-5`, rho = 3.4 is unchanged; rho = 3.8 and 4.0 each gain two narrow islands, all of whose boundaries persist at both finer caps. The full-scan counts thus meet the operational convergence check at Delta = 0.001 for these three rho anchors. The large high-rho count falloff seen at `6e-5` is not present: counts are 22, 23 and 22.

Do not continue blanket mu halving at these anchors by default. Use `7.5e-6` with `transition_u_tol=1e-7` as the conservative reference resolution for Gate D, and revisit mu only if the refined rho-Delta mesh exposes new or mismatched transitions. This is convergence evidence at the tested points, not proof that no still-narrower islands exist anywhere between them.

### Gate D — test rho-Delta sampling at fixed prescribed kappa

#### Delta = 0.001 rho mesh — complete

The 13-task array sampled every production rho node from 3.40 to 4.00 at the exact Delta = 0.001 surface node, using `kappa_mode=:mu0_surface`, `mu_baseline_spacing_max=7.5e-6`, `transition_u_tol=1e-7`, and full scans with skipping disabled. All 13 tasks have completed summaries and one stored slice; all 612 transition brackets are converged. There were no predictions, exclusions, fallbacks, or onset brackets. The baseline count ranges from 794,652 to 913,314 points per rho. Stored per-task wall times are 164–189 seconds (mean 174 seconds), consistent with the reported roughly 3.5-minute HPC task time.

| rho | bounded gaps | transitions |
| ---: | ---: | ---: |
| 3.40 | 22 | 46 |
| 3.45 | 23 | 48 |
| 3.50 | 23 | 48 |
| 3.55 | 24 | 50 |
| 3.60 | 24 | 50 |
| 3.65 | 22 | 46 |
| 3.70 | 22 | 46 |
| 3.75 | 21 | 44 |
| 3.80 | 23 | 48 |
| 3.85 | 23 | 48 |
| 3.90 | 22 | 46 |
| 3.95 | 22 | 46 |
| 4.00 | 22 | 46 |

Counts stay in the narrow range 21–24 across the high-rho window, so the broad high-rho count collapse is absent. However, the expected fixed-Delta invariant is that the gap count remains constant or increases as rho increases. This scan violates that invariant in three intervals: 3.60→3.65 (24→22), 3.70→3.75 (22→21), and 3.85→3.90 (23→22). Treat these decreases as unresolved missing-gap signals, not as physical results.

#### Count-drop mu refinement at `3.75e-6` — complete

The six endpoints of the three decreasing rho intervals were rescanned at half the Gate C spacing, with the same exact Delta = 0.001 surface nodes, `transition_u_tol=1e-7`, and skipping disabled. All six tasks completed; all 290 transition brackets converged, with maximum physical-mu bracket width `4.69e-7`. There were no predictions, exclusions, or fallbacks.

| rho | `7.5e-6`: gaps / transitions | `3.75e-6`: gaps / transitions | Change |
| ---: | ---: | ---: | ---: |
| 3.60 | 24 / 50 | 24 / 50 | 0 |
| 3.65 | 22 / 46 | 23 / 48 | +1 |
| 3.70 | 22 / 46 | 22 / 46 | 0 |
| 3.75 | 21 / 44 | 24 / 50 | +3 |
| 3.85 | 23 / 48 | 23 / 48 | 0 |
| 3.90 | 22 / 46 | 23 / 48 | +1 |

Two of the three count decreases are removed: at the finer grid, 3.70→3.75 is 22→24 and 3.85→3.90 is 23→23. The 3.60→3.65 decrease remains, reduced from 24→22 to 24→23. This is direct evidence that the `7.5e-6` scan missed narrow features at intermediate rho.

Equal counts do not guarantee the transition set is resolved. At rho = 3.70 the `3.75e-6` count stays 22, but two coarse transitions near `mu = 3.815951–3.815954` are absent in that scan, which instead finds a new transition pair near `mu = 0.00201914–0.00202383`. The finer-only pairs at rho = 3.65, 3.75, and 3.90 span approximately `6.09e-6`, `3.28e-6` to `5.16e-6`, and `4.69e-6`, respectively—comparable to or below the coarser baseline spacing. At rho = 3.6 and 3.85, the old transition sets match between resolutions; at 3.65, 3.75, and 3.90, all coarse transitions persist and the finer scans add pairs.

#### Count-drop mu refinement at `1.875e-6` — complete

The six-task array completed at the same exact Delta = 0.001 nodes and surface kappas. All 290 transition brackets converged, with maximum physical-mu width `4.69e-7`; there were no predictions, exclusions, or fallbacks. Task wall times were 878–925 seconds (mean 908 seconds).

| rho | `7.5e-6`: gaps / transitions | `3.75e-6`: gaps / transitions | `1.875e-6`: gaps / transitions |
| ---: | ---: | ---: | ---: |
| 3.60 | 24 / 50 | 24 / 50 | 24 / 50 |
| 3.65 | 22 / 46 | 23 / 48 | 23 / 48 |
| 3.70 | 22 / 46 | 22 / 46 | 23 / 48 |
| 3.75 | 21 / 44 | 24 / 50 | 24 / 50 |
| 3.85 | 23 / 48 | 23 / 48 | 23 / 48 |
| 3.90 | 22 / 46 | 23 / 48 | 23 / 48 |

At rho = 3.70, the `1.875e-6` scan contains both narrow intervals that the coarser grids found separately: the pair near `mu = 0.00201914–0.00202383` and the pair near `mu = 3.81595089–3.81595417`. This raises its count to 23. The 3.65, 3.75, and 3.90 transition sets match exactly between the two finer grids; the 3.70 scan adds the high-mu pair relative to `3.75e-6`. Thus the original 7.5e-6 mesh missed several features, while the two finest scans agree at most sampled rho values.

#### Follow-up refinements — complete

The three remaining-decrease rho values were halved once more, and rho = 3.8 was measured at the same `1.875e-6` cap as rho = 3.75:

| rho | `1.875e-6`: gaps / transitions | `9.375e-7`: gaps / transitions |
| ---: | ---: | ---: |
| 3.60 | 24 / 50 | 24 / 50 |
| 3.65 | 23 / 48 | 23 / 48 |
| 3.70 | 23 / 48 | 23 / 48 |
| 3.80 | 24 / 50 | pending |

At rho = 3.60, 3.65, and 3.70, the sorted transition centers match between the two caps to within `4.14e-7`; all brackets converged, with maximum physical-mu width `4.69e-7`. The 9.375e-7 tasks took 38.2–40.6 minutes each, within the test partition's one-hour task limit. The rho = 3.80 task at 1.875e-6 took 15.9 minutes and returned 24 gaps / 50 transitions. This makes the same-cap rho = 3.75→3.80 count comparison non-decreasing: 24→24.

The rho = 3.80 refinement at `9.375e-7` returned the same 24 gaps / 50 transitions as at `1.875e-6`. All 50 transition centers match to within `8.9e-16`, with maximum bracket width `4.69e-7`; the low-mu topological island near `mu = 0.00184195–0.00184383` persists. This verifies the extra island across the two finest baseline caps tested.

#### Spatial-count check at rho = 3.60 and 3.65 — complete

The three-position scan used `x0 = [187.5, 250, 312.5]`, `topological_fraction=0.5`, the same surface-kappa policy, and the `1.875e-6` mu cap. Both tasks completed with all transition brackets converged, maximum width `4.69e-7`, no predictions, exclusions, or fallbacks, and wall times of 28.5 and 29.3 minutes.

| rho | Center only (`x0_count=1`) | Three-position majority (`x0_count=3`) |
| ---: | ---: | ---: |
| 3.60 | 24 / 50 | 6 / 14 |
| 3.65 | 23 / 48 | 6 / 14 |

The spatial-majority convention removes the 3.60→3.65 count decrease, but it also removes most of the center-only topological intervals. Among the baseline and refinement samples, the three-position scan labeled only 119 points topological at rho = 3.60 and 110 at rho = 3.65 (both had `topo_fraction=2/3`); the center-only scans labeled 360 and 329 points topological, respectively. No three-position sample had `topo_fraction=1`. This is strong spatial sensitivity, not a resolution-only correction.

These are different spatial observables: `x0_count=3` applies a majority vote across positions, so its counts must not be substituted for the established center-only reference without an explicit decision. The center-only 24→23 decrease remains unresolved under the current invariant, while the multi-position result needs its own finer-mu convergence check. Keep the full rho-Delta sweep, midpoint rho mesh, and Delta-mesh comparison deferred until the reference spatial convention is selected and verified; do not tune kappa to force monotonic counts.

#### Exact-mu-zero classification anomaly — blocks further sweeps

The center-only Gate D results at `Delta=0.001`, `rho=3.60`, `3.65`, and `3.80` all classify the exact `mu=0` sample as trivial: `phase_label=0`, `topo_fraction=0`, and invariant min/mean/max all zero. Their applied surface kappas are approximately `6.40068e-7`, `5.96544e-7`, and `4.84801e-7`, respectively. The three-position scans at rho = 3.60 and 3.65 also report zero invariant and zero topological fraction at `mu=0` at every sampled x0.

This is a pointwise classification contradiction, not a transition-parity issue. Since `Delta>0`, the expected topological phase at `mu=0` means the current gap counts and transition tables should not be treated as a verified reference until the kappa sensitivity and `mu=0+epsilon` behavior are tested. The contradiction does not yet establish whether the surface-kappa prescription or another numerical detail is responsible.

The standalone `optimisation_notes/mu0_kappa_epsilon_probe.jl` probe calls the same `BoundarySearch.DynamicPhysics.evaluate_specloc_point` core as the boundary search. It evaluates exact `mu=0` and `mu=1e-10` independently, without voting or aggregating across kappas, on the grid `rho=[1,2,3,4]`, `Delta=[1,0.12008371910009545,0.010166974469077696,0.001]`, and kappa multipliers `[100,10,1,0.1,0.01,0.001]` relative to the calibrated mu=0 surface. These are exact surface nodes, giving 192 evaluations in one HPC job. A positive result at adjacent sampled kappa factors is evidence of a kappa interval; a single positive factor needs a finer bracket. The full boundary sweep remains deferred until the epsilon outcomes and exact-zero kappa response are understood.

#### Mu-zero kappa probe — complete (2026-12-09)

The probe completed all 192 evaluations at the single center site `x0=250` (`N=500`). All 96 matched `mu=0` / `mu=1e-10` pairs have identical saved kappa, phase, fraction, and invariant results. Thus the tested epsilon produced no observable change from exact zero.

Positive phase factors (relative to the surface kappa; factor order is `[100,10,1,0.1,0.01,0.001]`) were:

| Delta | rho = 1 | rho = 2 | rho = 3 | rho = 4 |
| ---: | :--- | :--- | :--- | :--- |
| 1.0 | all six kappa | all six | all six | all six |
| 0.1200837191 | all six kappa | all six | all six | all six |
| 0.01016697447 | kappa = 100, 10, 1, 0.1 only | 1, 0.1 | 1 only | 1 only |
| 0.001 | kappa = 100, 10 only | none | none | none |

These results are the same at exact zero and epsilon. At the target `Delta=0.001`, the center site is trivial for rho = 2, 3, and 4 across the entire tested `0.001–100` kappa-factor range; rho = 1 is topological only at the two largest factors. Therefore the surface kappa alone is not the explanation within this sampled range, and the epsilon criterion fails specifically in the higher-rho, low-Delta region. At `Delta=0.01016697447`, rho = 3 and 4 are positive only at factor 1, so that isolated sample does not establish a kappa interval.

#### Deep-epsilon/localizer-spectrum probe — complete (2026-12-09)

The 3,872-point run completed on the single center site (`x0=250`), with exact `mu=0`, epsilon values `10^-30` through `10^-10`, and 11 half-decade kappa multipliers from 100 to `1e-3` relative to the surface. It saved the four shift-invert localizer eigenvalue estimates nearest zero for each point.

At `Delta=0.001`, the smallest sampled positive epsilon with any `phase_label=1` was:

| rho | Minimum sampled epsilon | Kappa factors positive at that epsilon |
| ---: | ---: | :--- |
| 1 | `1e-30` | 3.162, 10, 31.623 |
| 2 | `1e-28` | 0.001, 0.1 |
| 3 | `1e-28` | 0.001, 0.003162, 0.031623, 0.1, 0.316228 |
| 4 | `1e-29` | 0.316228 |

These are not stable epsilon thresholds: at rho = 2–4 the exact-zero labels are all trivial, while positive labels appear only at isolated epsilon powers and then switch back to trivial at neighboring powers. For example, at rho = 4 and kappa factor `0.316228`, the phase changes from 0 at `mu=0` to 1 at `1e-29` and back to 0 at `1e-28`; the reported minimum absolute localizer eigenvalue remains about `5.9583e-5` throughout. The four saved eigenvalues are also nearly unchanged across those samples.

If those four values are truly the closest-to-zero eigenvalues, a `1e-29` change in `mu` cannot change the inertia while the localizer remains separated from zero by roughly `6e-5`. The same-matrix cross-check below resolves the observed inconsistency as sparse-LDLT numerical instability; do not interpret the summary's minimum epsilon as a physical onset or use these isolated positive labels as validated topology.

The independent cross-check is implemented in [`mu0_independent_crosscheck.jl`](optimisation_notes/mu0_independent_crosscheck.jl). The downloaded HPC suites are:

- [`anchor_26-12-09-22-05-55_20761191`](runs/diag_mu0_independent_crosscheck/anchor_26-12-09-22-05-55_20761191/): 34 cases, including 18 low-Delta exact-zero kappa controls and 16 BdG/localizer controls.
- [`spatial_26-12-09-22-05-55_20761193`](runs/diag_mu0_independent_crosscheck/spatial_26-12-09-22-05-55_20761193/): 36 cases across three x0 positions.
- [`epsilon_26-12-09-22-06-52_20761194`](runs/diag_mu0_independent_crosscheck/epsilon_26-12-09-22-06-52_20761194/): 240 exact-zero and signed-epsilon cases.
- [`finite_size_26-12-09-22-06-52_20761195`](runs/diag_mu0_independent_crosscheck/finite_size_26-12-09-22-06-52_20761195/): 24 cases at N = 250, 500, 1000, and 2000, using both kappa prescriptions.

All expected cases and complete localizer spectra are present (334 cases and 355,000 localizer eigenvalues). The localizer matrices are symmetric to the recorded precision, the nearest-eigenpair residual checks pass, and none of these cases has a dense-localizer eigenvalue within the configured `1e-10` unresolved threshold. Across all 334 cases, the production invariant agrees with the dense same-matrix signature divided by two.

The sparse-LDLT diagnostic itself is still numerically unreliable in part of the epsilon suite: the downloaded HPC data has 17 dense/sparse-signature disagreements out of 240 cases (5 at rho = 2, 9 at rho = 3, 3 at rho = 4). Every disagreement is at positive epsilon; dense inertia is zero while sparse pivots report a nonzero signature. Reconstruction residuals among these cases range from about `5.24` to `3.75e14`. The previous local pilot found 18 such cases, so use the downloaded CSVs for the HPC counts. This confirms why the production reconstruction guard and dense fallback are necessary; the production-vs-dense agreement is complete in these runs.

**Exact-zero low-Delta result:** At `Delta=0.001`, the 18 anchor cases at rho = 2, 3, and 4 remain trivial for all six tested kappa factors (`0.001` through `100`). All 36 spatial cases at those rhos remain trivial across x0 = 125, 250, 375 and factors `0.1` through `10`. All 24 finite-size cases also remain trivial at rho = 2, 3, 4 for both kappa prescriptions and every tested N. The 240 epsilon cases are all trivial: within every tested rho/kappa group the dense invariant is unchanged from exact zero through signed `mu = +/-1e-8`. The minimum N=500 epsilon-suite localizer gap is `3.3196e-5`, so the largest perturbation-to-gap ratio is only `3.02e-4`; these epsilon perturbations are too small to close the observed finite-matrix gap.

This is strong evidence that the earlier isolated positive low-Delta labels were sparse-factorization artifacts, and that the finite-chain localizer classification at `Delta=0.001` is robustly trivial over the tested rho, x0, kappa, epsilon, and N ranges. It does **not** establish a gapped thermodynamic phase. In the finite-size suite the lowest two positive BdG levels decrease as N grows: from N = 250 to 2000, the lowest level falls from `4.29e-3` to `3.84e-4` at rho = 2, `1.09e-3` to `7.11e-5` at rho = 3, and `3.32e-4` to `1.46e-5` at rho = 4. No levels reach `1e-10`, but the trend leaves a closing bulk gap or critical regime as a live possibility; the 4-size, single-sequence data cannot distinguish that from eventual gap saturation.

The N=500 controls provide useful contrasts. At `Delta=0.1200837` and `1.0`, all four rhos have two BdG eigenvalues within `1e-10` of zero, with the nearest modes carrying 80–100% of their weight in the outer 20 sites. At `Delta=0.01016697`, the localizer invariant is 1 at every rho, but there are no BdG eigenvalues within `1e-10`; for rho = 2, 3, 4 the nearest modes have their largest site weight at site 71 and only about 9.8%, 3.1%, and 1.2% weight in the outer 20 sites. This is not a clean finite-size demonstration of conventional zero-energy edge modes at that Delta. Also, when near-zero BdG eigenvalues round slightly negative, the summary field `bdg_first_positive_eigenvalue` can report an order-one bulk level despite `bdg_near_zero_count_1e10 = 2` (seen at `Delta=1`); use the full BdG spectrum, nearest-absolute eigenvalue, and near-zero count together.

The separate dense rho-Delta array is not included in the downloaded cross-check folder. A local smoke test at rho = 4 did complete 61 Delta points with no dense/production label disagreements, but it does not replace the 3,721-point HPC map. **Next tests:** (1) retrieve/run the full dense rho-Delta array to locate the Delta transition brackets at every calibrated rho; (2) add finite-size BdG/localizer scaling around the apparent `Delta=0.001`–`0.01016697` change, especially at rho = 2–4, tracking both lowest levels and spatial edge weights; (3) repeat representative boundary and low-Delta points for several phasons, then compare against an independent BDI bulk/winding diagnostic. Keep broad mu-boundary sweeps deferred until these gap and thermodynamic checks are complete.

#### Overnight Gate D update (2026-12-10)

The completed center-only rho half-step array adds the following counts at `Delta=0.001`, using the Gate C reference cap `7.5e-6` and `transition_u_tol=1e-7`:

| rho | 3.425 | 3.475 | 3.525 | 3.575 | 3.625 | 3.675 | 3.725 | 3.775 | 3.825 | 3.875 | 3.925 | 3.975 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| bounded gaps | 23 | 23 | 24 | 24 | 24 | 22 | 22 | 22 | 22 | 23 | 22 | 22 |

This fills out the rho profile but does not converge it: the scan uses the coarser reference mu cap at these new rho nodes. The profile remains locally non-monotone, and comparison with the finer endpoint scans shows that counts can change when mu resolution is tightened. The large broad falloff is absent, but low-Delta count variation remains unresolved.

The second, complete three-position refinement at rho = 3.60 and 3.65 used `x0_count=3` and a `9.375e-7` cap. It returned 6 gaps / 14 transitions at both rhos, matching the prior three-position counts at `1.875e-6`. Only 211 and 201 evaluated mu points, respectively, were labeled topological; the recorded fractions were 1/3 or 2/3, with no all-position (`topo_fraction=1`) samples. This is a distinct spatial-majority observable and must not replace the center-only counts (24 and 23 at `1.875e-6`) without an explicit choice. The earlier duplicate array has incomplete task artifacts; use the complete later array for this result.

The 11- and 21-slice Delta-mesh arrays are **not complete** in the downloaded folder: all six tasks have `stop_reason=in_progress` checkpoints and no final `run_summary.jld2`. At the latest saved checkpoint, the 11-slice array had reached only `Delta=0.0136192` at rho = 3.8; its rho = 3.4 and 4.0 tasks had only completed the `Delta=0.02` slice. The 21-slice array had reached `Delta=0.0136192` at rho = 3.4 and `Delta=0.0164916` at rho = 3.8 and 4.0. Thus neither mesh yet covers the lower part of the window down to `Delta=0.001`.

The completed common nodes in the partial 21-slice array give:

| Delta | rho = 3.4 | rho = 3.8 | rho = 4.0 |
| ---: | ---: | ---: | ---: |
| 0.0200000 | 49 | 53 | 53 |
| 0.0182458 | 53 | 51 | 53 |
| 0.0173687 | 53 | 53 | 67 |
| 0.0164916 | 51 | 66 | 68 |

At `Delta=0.0182458131`, the 53/51/53 counts have 107/103/107 converged transition brackets, with maximum physical-mu widths below `5.6e-7` and no pending onset brackets in the checkpoint. This is a localized two-gap decrease at a moderate Delta, not just at the `Delta=0.001` floor. The broader high-rho collapse is absent at `Delta=0.02` and at the other shared nodes shown, but the moderate-Delta dip demonstrates that the count profile is not fully regularized. The 21-slice array was run after the sparse-LDLT reconstruction guard and dense fallback were added; the 11-slice and rho half-step arrays predate that change.

**Full-sweep decision:** an updated, explicitly provisional center-only full-window config is available at [`array_full_window_gate_d_provisional.jl`](config/diagnostics/array_full_window_gate_d_provisional.jl). It uses the surface kappa, `7.5e-6` physical-mu cap, `1e-7` transition tolerance, full scans, and compact storage. It is suitable for collecting an improved broad dataset now, but not for claiming fully converged counts: the 0.0182 dip remains, the low-Delta rho mesh is not converged at every node, and the three-position results show strong spatial dependence. The earlier tiny-epsilon phase-positive labels are not evidence of recovered topology; the independent dense check attributes those isolated labels to sparse-LDLT instability.

**Slurm time-limit and progress check:** the job logs confirm that all three 11-slice tasks (`20760695`) were cancelled at the 1-hour limit and all three 21-slice tasks (`20760696`) at the 2-hour limit. The earlier spatial array (`20760350`) also hit its time limit; its later duplicate (`20760686`) completed both tasks. The rho half-step array (`20760689`) completed all 12 tasks.

The last flushed 11-slice log lines show the three tasks at onset-probe slices 23 (`Delta=0.019975`, 17% through that slice), 20 (`0.012550`, 46%), and 20 (`0.015414`, 48%). The 21-slice array reached onset-probe slices 42 (`0.014896`, 41%), 36 (`0.014966`, 88%), and 34 (`0.015863`, 8%). These slice numbers include adaptively inserted onset probes, not just the requested Delta grid. Checkpoints lag the final log output: they recorded only 1/17/1 completed rows for the 11-slice tasks and 42/26/23 for the 21-slice tasks when inspected. Use the job logs as the latest progress evidence, and the checkpoints only for results they actually contain.

Completed single-Delta scans at this mu cap typically cost about 150–175 seconds. A no-adaptation lower bound for the remaining originally requested Delta nodes is roughly 20–25 minutes per 11-slice task and 45–50 minutes per 21-slice task, on top of the time already spent. This omits adaptive onset probes entirely. The checkpointed 21-slice tasks had already accumulated 21–39 inserted slices after processing only the first few frontier Delta nodes, so a full runtime cannot be reliably extrapolated from the nominal grid size; expect substantially more than the allocated 1/2 hours, plausibly multiple hours per task, with low confidence in any tighter estimate.

The moderate-Delta count dip is still present in completed data: at `Delta=0.0182458131`, the 21-slice checkpoints contain 53/51/53 bounded gaps at rho 3.4/3.8/4.0, with all detected transition brackets converged and no pending onset brackets in those snapshots. This confirms a non-monotone **sampled center-only count** at that Delta; it does not prove that the count is converged against still-narrower mu features or establish the physical origin of the dip. The conclusion that count irregularities are confined to the `Delta=0.001` floor is therefore not supported.

**Resource correction:** do not assume the provisional 61-rho full-window array will finish with a 2-hour task allocation. The much smaller 11- and 21-Delta diagnostics already exceeded their limits due to adaptive onset refinement. The provisional config remains useful as a search definition, but its task duration must be addressed before submission (for example, by staging the sweep into independently validated work units or changing the scan design without silently relaxing the accuracy target).

### Gate E — tune other algorithm settings

Only after the full-scan count is stable, compare spatial-position conventions and then `skip_trivial_interiors` against an otherwise identical full-scan reference. Accept skip settings only when they preserve the converged counts and transition structure. Evaluate gradient-predictive search after that, as an efficiency proposal with audit/fallback checks rather than as the source of the reference data.

**Deferred:** The Step 2.11 fine refinements characterize a narrow spatial-majority island, but that island is not the main unresolved cause of the broad high-rho/low-Delta behavior. Defer those scans unless the spatial feature itself becomes a priority; first complete Gates A–D.

## Run-data references

- Step 1: [`runs/diag_step_1/`](runs/diag_step_1/)
- Step 2: [`runs/diag_step_2/`](runs/diag_step_2/)
- Step 2.1: [`runs/diag_step_2.1/`](runs/diag_step_2.1/)
- Step 2.2: [`runs/diag_step_2.2/`](runs/diag_step_2.2/)
- Steps 2.3–2.4: [`runs/diag_step_2.3_2.4/`](runs/diag_step_2.3_2.4/)
- Step 2.5: [`runs/diag_step_2.5/`](runs/diag_step_2.5/)
- Step 2.6: [`runs/diag_step_2.6/`](runs/diag_step_2.6/)
- Step 2.7: [`runs/diag_step_2.7/`](runs/diag_step_2.7/)
- Steps 2.8–2.9: [`runs/diag_step_2.8_2.9/`](runs/diag_step_2.8_2.9/)
- Gate D low-Delta rho mesh: [`runs/diag_gate_d/gate_d_rho_mesh_low_delta_array_26-12-09-16-44-33_20749168/`](runs/diag_gate_d/gate_d_rho_mesh_low_delta_array_26-12-09-16-44-33_20749168/)
- Gate D count-drop mu refinement: [`runs/diag_gate_d/gate_d_count_drop_mu_refine_array_26-12-09-17-11-25_20750169/`](runs/diag_gate_d/gate_d_count_drop_mu_refine_array_26-12-09-17-11-25_20750169/)
- Gate D `1.875e-6` mu refinement: [`runs/diag_gate_d/gate_d_count_drop_mu_refine_1_875e-6_array_26-12-09-17-32-34_20751142/`](runs/diag_gate_d/gate_d_count_drop_mu_refine_1_875e-6_array_26-12-09-17-32-34_20751142/)
- Gate D `9.375e-7` remaining-drop refinement: [`runs/diag_gate_d/gate_d_remaining_drop_mu_refine_9_375e-7_array_26-12-09-18-09-43_20753258/`](runs/diag_gate_d/gate_d_remaining_drop_mu_refine_9_375e-7_array_26-12-09-18-09-43_20753258/)
- Gate D rho = 3.8 `1.875e-6` refinement: [`runs/diag_gate_d/gate_d_rho3_8_mu_refine_1_875e-6_array_26-12-09-18-09-45_20753261/`](runs/diag_gate_d/gate_d_rho3_8_mu_refine_1_875e-6_array_26-12-09-18-09-45_20753261/)
- Gate D rho = 3.8 `9.375e-7` refinement: [`runs/diag_gate_d/gate_d_rho3_8_mu_refine_9_375e-7_array_26-12-09-19-01-05_20755145/`](runs/diag_gate_d/gate_d_rho3_8_mu_refine_9_375e-7_array_26-12-09-19-01-05_20755145/)
- Gate D three-position count check: [`runs/diag_gate_d/gate_d_spatial_count_check_array_26-12-09-19-01-02_20755146/`](runs/diag_gate_d/gate_d_spatial_count_check_array_26-12-09-19-01-02_20755146/)
- Staged configs, submission commands, and resource guidance: [`RUN_PLAN.md`](RUN_PLAN.md)
