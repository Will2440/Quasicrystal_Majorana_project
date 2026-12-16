# Uniform-chain forward-Delta size scaling

This local diagnostic tests whether the spectral-localiser (SL) finds one
connected topological interval in the uniform open chain (`rho=1`, `t1=t2=1`)
as pairing is increased from a small positive value. The infinite-chain
Kitaev model has a topological interval `0 <= mu < 2` for every `Delta > 0`;
`Delta=0` is gapless and is never classified. Thus a nonzero onset observed
here would be an SL/finite-size detection threshold, not a bulk phase
transition predicted by the uniform-chain model.

The study runs `N=64, 128, 256, 500` and 15 logarithmically spaced frontiers
from `Delta=1e-5` to `0.05`. It records the `mu=0` signature separately at each
frontier, refines the first `mu=0` trivial-to-topological bracket with eight
geometric bisections, and scans the positive `mu` interval through `1.2 *
mu_critical` to measure internal trivial gaps and the outer phase boundary.
Selected frontiers are also compared with unseeded scans at physical-mu mesh
spacing no greater than `0.0025`. Each phase label requires unanimous SL
signatures at three central `x0` positions, making the reported onset stricter
than a single-position classification.

Two kappa policies are compared:

- `two_delta_over_reference_N`: `kappa=2*Delta/64`, selected using the
  smallest system and held fixed as `N` increases at each `Delta`.
- `two_delta_over_N`: `kappa=2*Delta/N`, a size-scaled control.

The first is the primary size-persistence test, while the second exposes
sensitivity to changing kappa with system size. Neither policy is tuned to
maximize the number of phase transitions. Both use a prescribed lower-bound
scaling rather than the N=500 rho=1 calibration table, whose lower Delta
limit is `0.001`. A localiser signature under either policy is evidence about
this finite-size search, not by itself proof of a thermodynamic phase.

Run from this directory with Julia 1.10.3 and at most ten Julia worker threads;
BLAS thread settings are left untouched:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../../../boundary_search run_uniform_size_scaling.jl
```

The script writes each search under a timestamped `runs/` study directory,
plus `run_manifest.csv`, `mu0_frontiers.csv`, `mu0_onset_probes.csv`, and
`mu0_onset_brackets.csv`. The analyzer creates the combined plot and report:

```bash
python3 ../../analysis/summarize_uniform_size_scaling.py \
  runs/uniform_rho1_size_scaling_<timestamp>
```

Interpret results against all three checks: `mu=0` topology persisting as
`N` increases, one connected topological interval (no bounded internal trivial
gaps), and one outer `1 -> 0` boundary near `mu=2`. A low-Delta mismatch
between seeded and reference scans or between the two kappa policies requires
denser local audits before drawing a conclusion.
