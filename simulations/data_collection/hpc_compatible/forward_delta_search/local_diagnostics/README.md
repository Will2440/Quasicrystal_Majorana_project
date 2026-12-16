# Local forward-Delta diagnostics

This subspace is for the local N=200, rho=1.5 algorithm diagnostic. It does
not modify the N=500 HPC profile. The run sweeps seven positive Delta values
from `1e-4` to `0.02`, uses the exact Delta=0 normal eigenvalues for seed
windows, and compares selected frontiers against unseeded scans with maximum
physical-mu spacing `2.5e-4`.

The local run uses `kappa=2*Delta/N` because the calibrated kappa surface is
for N=500 and cannot be queried at N=200. This makes the run a diagnostic of
the seeded-search pipeline and its scan-efficiency/reference agreement, not a
calibrated topological result or kappa-convergence study.

Run from the forward-delta workspace with Julia 1.10.3:

```bash
JULIA_NUM_THREADS=10 julia +1.10.3 \
  --project=../boundary_search \
  master.jl local_diagnostics/config/n200_rho15.jl
```

The runner does not set BLAS thread counts; Julia/BLAS defaults are preserved.
Results are written under `local_diagnostics/runs/`. The latest run path is
saved in `runs/latest_run_root.txt` within this subspace.

After completion, summarize the results with:

```bash
python3 analysis/summarize_run.py \
  "$(cat local_diagnostics/runs/latest_run_root.txt)"
```

Review `reference_comparison.csv` first. The reference mesh is intended to
probe the narrowest N=200 spectral candidate spacing observed in the earlier
rho=1.5 study, but it is still finite; any mismatch or missed feature requires
denser follow-up scans. Target/reference transition matches require the same
phase orientation and a separation no greater than the configured physical
mu tolerance (`0.01` here); unmatched edges are recorded instead of pairing
distant boundaries. `algorithm_diagnostics.txt` and
`forward_delta_diagnostics.png` summarize counts, candidate errors, and
evaluation savings. `reference_transition_matches.csv` stores the
orientation-aware matched and unmatched transition coordinates behind the
summary rows.
