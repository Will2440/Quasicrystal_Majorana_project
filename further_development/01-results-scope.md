# Results scope: a rigorous QC–SC selection story

## One-sentence story to aim for

**At zero pairing, sweeping chemical potential exactly samples the
normal-state quasicrystal spectrum; finite pairing transforms the zero-mode
problem into an effective quasiperiodic transfer problem whose Lyapunov
landscape may explain how the Fibonacci spectral hierarchy becomes bundles of
Majorana-phase boundaries.**

The first clause is an exact finite-chain statement for the grand-canonical
chemical-potential sweep. The finite-pairing transfer-matrix criterion is a
promising route from the shared conversation that must be re-derived in the
manuscript's conventions and tested against independent topological
diagnostics. The reported golden-ratio boundary scaling remains empirical
until those tests succeed.

## Analytical bridge from the shared conversation

The shared chat, **“Prove Spectral Correspondence”** (including its later
**“Fibonacci Gradient Derivation”** discussion), suggests a two-regime
foundation for the paper:

1. **Exact normal-state projection at \(\Delta=0\).** Let \(h_{\rm QC}\) be the
   finite hopping matrix with the chemical-potential and pairing terms
   removed. Then, up to the paper's sign convention,
   \[
   \{\mu:0\in\sigma[H_{\rm BdG}(\mu,0)]\}=\sigma(h_{\rm QC}).
   \]
   Hence the normal-state spectrum is exactly the set of chemical potentials
   at which single-particle occupations change in the grand-canonical
   ground state. This holds for arbitrary real nearest-neighbour hopping,
   not only Sturmian sequences. It makes the normal-state IDOS a meaningful
   reference for the finite-pairing gap hierarchy, but does not imply that
   every normal-state gap creates a trivial interval in the Majorana phase.

2. **Finite-pairing Majorana transfer problem.** For real positive hoppings
   and \(0\leq\Delta<\min_j t_j\), the conversation proposes rescaling a
   Majorana zero-mode recurrence by \(a_j=s_j\widetilde a_j\), with
   \(s_{j+1}/s_j=\sqrt{(t_j-\Delta)/(t_j+\Delta)}\). The rescaled recurrence
   has effective bonds \(\widetilde t_j=\sqrt{t_j^2-\Delta^2}\), while the
   prefactor supplies a superconducting exponential localisation exponent.
   In the ergodic thermodynamic description, the proposed characteristic
   exponents are \(-\eta\pm\lambda_{\rm QC}\), giving a candidate transition
   when \(\lambda_{\rm QC}=\eta\) and a topological side
   \(\lambda_{\rm QC}<\eta\). Re-derive the recurrence, boundary terms,
   exponent sign, validity regime, and invariant correspondence before
   treating this as a result; a finite-chain zero crossing is not
   automatically a bulk transition.

For Fibonacci hopping, the effective transfer matrices inherit a
substitution recursion (the Fibonacci trace-map framework). This makes the
Lyapunov landscape a plausible mechanism for the boundary hierarchy. However,
Fibonacci word-length scaling alone does not imply golden-ratio scaling of
energy gaps, Lyapunov extrema, or phase-boundary gradients.

**Literature handoff.** The draft bibliography already contains DeGottardi,
Sen, and Vishveshwara (2013) on relating Majorana topology to normal-state
localisation, Hegde and Vishveshwara (2016) on separating superconducting
and normal contributions to Majorana Lyapunov exponents, and Macé,
Jagannathan, and Piéchon (2016) on Fibonacci-chain renormalisation and
wavefunction scaling. These are precedents for important ingredients, not
proof that the proposed effective-bond mapping or the observed critical
boundary scaling has already been derived. Verify the precise hypotheses and
novelty before drafting claims or adding citations.

## What the present draft already establishes or attempts

The draft's main chain of evidence is:

- A Fibonacci/Sturmian hopping sequence produces a structured bulk spectrum
  and phason-dependent in-gap states.
- For one Fibonacci-chain parameter set, the paper identifies three trivial
  intervals interrupting the Majorana phase, with Majorana-polarisation (MP)
  and spectral-localiser (SL) diagnostics agreeing on transition locations
  to the plotted/numerical resolution.
- The draft associates the order of gaps in the Majorana phase with the
  absolute QC gap label \(|q|\), and describes the transition order as
  \(n=|q|\). A critical-\(\rho/\Delta'\) figure is still marked as a draft;
  the universal predictive law is explicitly unresolved.
- Intermediate MP values are interpreted as finite Majorana hybridisation;
  phason-winding zero modes are distinguished from Majorana modes by their
  behaviour under the SL classification.
- The Kitaev- and Majorana-butterfly figures extend the visual comparison
  across Sturmian slopes, but finite plots alone do not prove a fractal
  thermodynamic-limit phase set.

The relevant draft is the `main.tex` file in the paper clone, especially its
sections on the model, QC–SC competition, the SL, hybridisation, phason modes,
and the all-Sturmian generalisation. Several statements in those sections
remain explicitly heuristic, provisional, or internally inconsistent; the
proposed goals below address those first.

## Priority result bundles

### R1 — Define the phase-boundary problem and the physical control parameter

**Why it comes first.** The paper calls \(\rho/\Delta'\) the QC/SC competition
ratio, but \(\rho=t_1/t_0\) is a hopping ratio, not the hopping contrast. At
\(\rho=1\), the model is periodic and has no QC modulation, although
\(\rho/\Delta'\) is nonzero. Moreover, the draft's limiting sentence says
that \(\rho/\Delta'\to\infty\) means SC-dominated, while nearby claims describe
increasing this ratio as revealing more QC-induced phase gaps. These cannot
both be right under the stated definitions.

**Analytical target.** State the Hamiltonian and normalization once, identify
the independent energy scales (mean hopping, modulation amplitude, pairing,
and chemical potential), and define the phase regions and their boundaries
unambiguously. Include and prove the exact \(\Delta=0\) identity
\(\{\mu:0\in\sigma[H_{\rm BdG}(\mu,0)]\}=\sigma(h_{\rm QC})\), stating that
the sweep is grand-canonical and making the sign convention explicit. This
is the rigorous reference limit, not a finite-pairing conclusion.

With \(t_0\) used as the energy unit, a natural *candidate* QC contrast is
\((\rho-1)/\Delta'\), but it is not to be adopted without testing: the mean
hopping/bandwidth also changes when \(\rho\) changes. The draft's limiting
sentence says \(\rho/\Delta'\to\infty\) means SC-dominated, whereas nearby
claims associate increasing this ratio with more QC-induced gaps. Resolve
that inconsistency before naming a universal QC/SC control variable.

**Numerical evidence needed.** Compare parameter sweeps that vary contrast
and pairing while holding the mean hopping or bandwidth fixed against sweeps
that hold \(t_0\) fixed. Check whether critical curves collapse under
\(\rho/\Delta'\), \((\rho-1)/\Delta'\), or a better dimensionless combination.
Define a trivial-gap count by connected phase intervals bounded by converged
transitions, not by isolated pixels or raw contour fragments.

**Decision rule.** Use a single control variable only if it collapses data
from independent parameter paths and predicts held-out points. Otherwise
present the critical boundary as a multidimensional function and avoid
claiming a one-ratio universality.

### R2 — Derive and validate the finite-pairing transfer/Lyapunov criterion

**Current status.** The shared conversation proposes an exact rescaling of
the Majorana zero-mode recurrence for real positive bonds, followed by a
thermodynamic Lyapunov criterion. The recurrence-level transformation and
the bulk-invariant criterion are distinct claims; the latter, its sign, and
its correspondence with this paper's SL invariant need validation. The
draft's MP size-derivative classification remains heuristic.

**Analytical target.** Starting from the manuscript's precise BdG convention,
derive and check
\[
a_j=s_j\widetilde a_j,\quad
\frac{s_{j+1}}{s_j}=\sqrt{\frac{t_j-\Delta}{t_j+\Delta}},\quad
\widetilde t_j=\sqrt{t_j^2-\Delta^2},
\]
for \(0\leq\Delta<\min_j t_j\). Then derive the pairing envelope exponent
\(\eta\) and the effective quasiperiodic Lyapunov exponent
\(\lambda_{\rm QC}\). Test the proposed bulk condition
\(\lambda_{\rm QC}=\eta\), with topological side
\(\lambda_{\rm QC}<\eta\), against the correct invariant for the stated
boundary conditions and sequence ensemble. Derive signs and boundary terms
from this Hamiltonian rather than importing a formula with different
conventions.

**Numerical evidence needed.** For the periodic limit and the Fibonacci
benchmark, compare Lyapunov-predicted boundaries with SL signature changes,
bulk-gap closings, and finite-chain edge-state behaviour. Then test other
irrational slopes and phasons. Benchmark both the exact transformed
criterion and its weak-pairing expansion against finite-\(\Delta\)
simulations, measuring where the perturbative approximation ceases to be
accurate. Report finite-size and transition-bracket errors; do not identify a
finite-chain zero crossing with a bulk transition without size scaling.

**Decision rule.** The criterion should predict the invariant on each side
and transition locations, not just the gap count. State the exact regime
where it holds; keep broader Sturmian claims empirical unless separately
proved.

### R3 — Test and quantify the gap-label hierarchy

**Current status.** The manuscript reports that the \(n\)-th trivial interval
appears at the gap with \(|q|=n\), but the critical-\(\rho/\Delta'\) result is
unfinished and its energetic comparison is explicitly shown not to identify
the correct gaps by itself. The shared conversation adds the user's reported
observation of approximately linear gap-count boundaries in the
\((\rho,\Delta)\) sweep, nearly parallel boundary bundles, geometric
golden-ratio gradient scaling for Fibonacci, and possible Fibonacci-number
growth in bundle multiplicity. Treat these as high-priority observations to
audit, not as established scaling laws.

**Analytical target.** Determine whether the integer gap label \(q\), obtained
from the integrated density of states/gap-labelling relation and checked
against phason winding, controls the *order* of phase-gap appearance. Separate
this ordering statement from the stronger and unproven claim that \(q\) alone
sets a universal threshold. Seek a predictive onset surface
\(g_c(q,\gamma,\ldots)\), where \(g\) is the physically validated control
variable from R1; derive it if the transfer-matrix formulation permits. More
directly, test whether the boundaries are level sets of the effective
Lyapunov criterion from R2. For a smooth birth of a new interval, \(F=0\)
and \(\partial_{\mu'}F=0\) are candidate onset/tangency conditions, not yet
proved for the observed boundaries.

In the paper's normalization \(t_0=1\), the conversation's candidate
finite-pairing function can be written
\[
F(\mu';\rho,\Delta',\gamma)
=\lambda_{\rm QC}\!\left(
\frac{\mu'}{\sqrt{1-\Delta'^2}};\widetilde\rho
\right)-\eta(\rho,\Delta',\gamma),\qquad
\widetilde\rho=\sqrt{\frac{\rho^2-\Delta'^2}{1-\Delta'^2}},
\]
with the proposed binary-Sturmian pairing term
\[
\eta=\frac{1-\gamma}{2}\ln\!\frac{1+\Delta'}{1-\Delta'}
+\frac{\gamma}{2}\ln\!\frac{\rho+\Delta'}{\rho-\Delta'}.
\]
These expressions follow from the proposed recurrence rescaling when its
positivity assumptions hold; independently derive them and verify that the
paper's \(\mu'\) convention, sign choice, and topological-side inequality
match the actual Hamiltonian before using them to predict boundaries.

**Numerical evidence needed.** Track each candidate QC gap through pairing and
the chemical-potential sweep; match its \((p,q)\) label to the corresponding
topological interval; measure onset brackets as pairing/modulation varies.
Compare predicted Lyapunov contours/tangencies with independently extracted
boundary bundles and held-out \((\rho,\Delta)\) points. Separately test
gradient ratios within identified Fibonacci renormalisation families,
bundle multiplicities against Fibonacci numbers, and whether comparable
scaling exists in normal-state gap edges or Lyapunov extrema. Repeat across
slopes, lengths, and phasons. Compare gap-width-only and energy-only
predictors as baselines, not assumed mechanisms.

**Decision rule.** First establish the robust statement \(n=|q|\) over the
tested domain with explicit exceptions and label uncertainty. Claim a
predictive threshold law only if it predicts held-out onset brackets within
their numerical uncertainty. Do not infer golden-ratio gradient scaling from
Fibonacci word-length growth alone; boundary multiplicity, gradient scaling,
and Lyapunov scaling are separate hypotheses.

### R4 — Establish what “fractal Majorana phase diagram” means at finite size

**Current status.** The manuscript shows butterfly-like finite approximants
and says that the thermodynamic limit is expected to be fractal. The order of
limits (chain length, rational approximation to \(\gamma\), pairing, and
numerical resolution) is not yet made into a measurable convergence claim.

**Analytical target.** State the limiting object: for example, the set of
chemical potentials carrying a nontrivial invariant for an irrational
Sturmian operator at fixed coupling, or the boundary in the
coupling–chemical-potential plane. Clarify which limit is taken and whether
the claimed property is a Cantor-like set, infinitely many gaps, or a
quantified fractal dimension. These are distinct claims.

**Numerical evidence needed.** Compare rational approximants and increasing
system sizes with matched phase-boundary tolerances. Track gap counts,
transition widths, and the survival of fixed \(q\)-labelled gaps. Use a
dimension/scaling estimator only after a stable scaling window and convergence
against resolution changes are demonstrated.

**Decision rule.** Until a scaling/convergence criterion is met, use
“fractal-like hierarchy at the resolved finite scale” rather than claiming a
measured fractal dimension or a proved thermodynamic-limit fractal.

### R5 — Make the finite-hybridisation and zero-mode distinction measurable

**Current status.** The draft interprets small MP deviations and SL-gap
variations as a hierarchy of finite Majorana hybridisation. It also reports
phason-winding near-zero modes in trivial regions and argues these are not
Majorana modes because the SL topology is unchanged. The MP/SL correlation is
suggestive, not a direct measurement of edge-state splitting or localisation.

**Analytical target.** Distinguish (i) topological edge Majoranas, (ii) their
finite-size hybridisation, and (iii) phason-induced in-gap states by their
localisation, symmetry, spectral flow, and invariant response. State which
quantities diagnose protection and which merely correlate with it.

**Numerical evidence needed.** Track low-energy eigenvectors and edge weights
with length, phason, and coupling; measure edge-to-edge splitting/localisation
length alongside MP, SL signature, and SL gap. For phason modes, compute
winding over a full phason cycle while verifying that the bulk invariant does
not change. Check whether the purported \(q\)-ordered MP hierarchy agrees with
these more direct quantities.

**Decision rule.** Call a state a Majorana bound state only when the edge
localisation and topological diagnostics support it. Describe MP/SL-gap
correlations as proxies unless the edge-mode scaling is also established.

### R6 — Validate generality across the Sturmian family

**Current status.** The paper presents a visually compelling family of
spectra and phase maps across slope \(\gamma\), but the most specific
single-chain transition evidence is concentrated on the Fibonacci slope.

**Analytical target.** Identify which conclusions follow from the Sturmian
gap-labelling structure generally and which require special Fibonacci
self-similarity. Keep the distinction between gap labels that are defined
for irrational sequences and finite-rational approximant labels explicit.

**Numerical evidence needed.** Repeat the validated transition and gap-label
tests at representative slopes with different continued-fraction structure,
including multiple approximants and phasons. Compare symmetry relations and
normalization choices used to place the Kitaev butterfly beside Hofstadter's
butterfly.

**Decision rule.** Generalize only the findings that survive these tests;
otherwise present Fibonacci as the demonstrated case and the wider butterfly
as a conjectured or exploratory extension.

## Current numerical readiness and constraints

The simulation repository already contains useful components: boundary
searches over \((\rho,\Delta,\mu)\), gap-count extraction, IDOS/gap-label
analysis, and MP–SL transition comparisons. These provide a route to test R1,
R3, and R6, but the presence of a script or plot is not evidence that a
claim is converged.

In particular, the boundary-search
[FINDINGS.md](../simulations/data_collection/hpc_compatible/boundary_search/FINDINGS.md)
records meaningful unresolved sensitivity at \(\Delta=0.02\): physical-\(\mu\)
resolution recovered some previously missed high-\(\rho\) gaps; changing
\(\kappa\) changed both counts and transition brackets; and a five-position
SL vote added a narrow high-\(\mu\) feature with only 3/5 spatial support.
Counts were stable across one tested \(\kappa\) interval at \(\rho=4\), but
the spatially marginal feature remains ambiguous. Therefore:

- Do not use the highest observed gap count as the reference answer.
- Keep the \(\mu=0\) bulk-gap-based \(\kappa(\rho,\Delta)\) prescription fixed
  while testing search convergence; treat it as a numerical prescription to
  validate, not an all-\(\mu\) theorem.
- Compare transition brackets, spatial agreement, and refinement behaviour,
  not just phase-gap counts.
- Preserve ambiguous/marginal features in the data rather than silently
  resolving them by a majority threshold.

The current MP–SL comparison table in
`simulations/results/spec_loc_qc-sc_comp/` also shows that individual
transition midpoints can disagree by more than the combined grid resolution.
This reinforces the need for bracket-level comparisons before assigning
precision to a threshold.

## Scope boundary and next handoff

These are the proposed result goals, not a commitment that each will succeed.
The best central contribution is R1 + R2 + R3: establish the exact
normal-state reference, derive and test the finite-pairing Lyapunov criterion,
and determine whether it predicts the reported boundary bundles and
golden-ratio gradients. The gap-label hierarchy then links that criterion to
the parent spectrum. R4 is the necessary standard for “fractal”; R5
strengthens the physical interpretation; R6 controls how broadly the result
can be stated.

The next stage should turn the accepted goals into a research path with
dependencies, exact observables, analytic work packages, simulation matrices,
validation gates, and stopping rules. The shared conversation is now
incorporated; review this updated scope before that next stage.
