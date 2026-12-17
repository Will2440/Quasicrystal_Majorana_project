# Further development

This directory is the shared handoff space for extending the paper *Fractal
Topology of Majorana Bound States in Superconducting Quasicrystals*. It keeps
the research question, claim status, and analytical/numerical evidence together
so the scope can be revised as results arrive.

## Current stage

**Stage 2 — analytical foundation.** The results scope is in
[01-results-scope.md](01-results-scope.md). The first focused derivation is
[02-lyapunov-transfer-matrix.md](02-lyapunov-transfer-matrix.md), which derives
the bond-modulated zero-mode mapping and states the Lyapunov criterion with
its assumptions. Its application to the Fibonacci phase-gap boundaries is a
proposed validation programme, not yet a numerical result.

The shared conversation is now available and has been incorporated. It adds
the exact normal-state projection at \(\Delta=0\), a proposed finite-pairing
transfer-matrix/Lyapunov framework, and the reported geometric organization of
the \((\rho,\Delta)\) gap-count boundaries. The scope distinguishes these
analytical propositions from the specific scaling laws that still need to be
derived and tested.

## Source context

- Paper draft clone:
  `/Users/Will/Documents/Fractal_Topology_of_Majorana_bound_states_in_Superconducting_Quasicrystals/6902225ba8a3897a7dc0a032`
  (the active `main.tex` draft and its figures).
- Numerical and analysis repository: this workspace, especially
  `simulations/data_collection/hpc_compatible/boundary_search/`,
  `simulations/data_processing/boundary_processing/`, and
  `simulations/data_processing/spectral_localiser_processing/`.
- The current boundary-search status is documented in
  `simulations/data_collection/hpc_compatible/boundary_search/FINDINGS.md`.
  Treat those findings as diagnostics and evidence about sensitivity, not as
  final physical conclusions.

## Handoff conventions

For each claim, preserve four distinctions:

1. **Observed:** what a specific finite calculation or manuscript figure
   actually shows.
2. **Interpretation:** the mechanism proposed to explain that observation.
3. **Target:** the stronger analytical statement or numerical validation still
   needed.
4. **Decision rule:** what would count as support, a counterexample, or an
   inconclusive result.

Do not upgrade a finite-approximant plot into a thermodynamic-limit theorem,
select a spectral-localiser parameter to maximize the number of phase gaps,
or call a finite-resolution pattern fractal without a convergence/scaling
criterion.
