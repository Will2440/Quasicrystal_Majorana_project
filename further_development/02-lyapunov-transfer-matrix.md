# Lyapunov transfer-matrix criterion for a bond-modulated Kitaev chain

## Status and main result

This note derives the zero-energy Majorana transfer problem for the
nearest-neighbour chain used in the paper. For real positive bonds and
$0<\Delta<\min_j t_j$, an exact rescaling maps one Majorana recurrence to a
normal tight-binding equation with effective bonds
$$
\widetilde t_j=\sqrt{t_j^2-\Delta^2}.
$$
The rescaling itself decays exponentially, with rate $\eta$, while the
effective normal-state transfer problem has Lyapunov exponent
$\lambda_{\rm eff}(\mu)$. The largest Majorana growth exponent is therefore
$$
\lambda_{\rm M}=-\eta+\lambda_{\rm eff}(\mu).
$$
In a bulk gap, the transition occurs at $\lambda_{\rm eff}=\eta$; the
topological side is $\lambda_{\rm eff}<\eta$. This is an exact
thermodynamic transfer-matrix criterion under the assumptions below. Its
application to the Fibonacci phase-gap boundaries, and its agreement with the
paper's finite-size invariants, remain to be tested.

## 1. Model, conventions, and prior work

Take an open chain of $L$ sites, with bond $j$ connecting sites $j$ and
$j+1$:
$$
H=-\sum_{j=1}^{L-1}t_j(c_{j+1}^{\dagger}c_j+\mathrm{H.c.})
-\mu\sum_{j=1}^{L}c_j^\dagger c_j
+\sum_{j=1}^{L-1}\left(\Delta c_jc_{j+1}+\mathrm{H.c.}\right).
\tag{1}
$$
This is the paper's $\theta=0$ convention. We take $\Delta>0$ and
$t_j>\Delta$ for every bond. The paper's binary model has $t_j\in\{t_0,t_1\}$;
the derivation works for any positive bond sequence satisfying the same bound.
The recurrence below is a bulk equation; an open end is represented by the
missing bond, or equivalently by a zero ghost amplitude beyond the chain.

The normal-localization/topology connection is established prior art, not a
new principle of this note. DeGottardi, Sen, and Vishveshwara relate the
Majorana topological invariant to normal-state localization for spatially
varying on-site potentials:
[Phys. Rev. Lett. 110, 146404 (2013)](https://doi.org/10.1103/PhysRevLett.110.146404).
Hegde and Vishveshwara explicitly formulate the Majorana Lyapunov exponent
as a superconducting contribution plus a normal-state contribution:
[Phys. Rev. B 94, 115166 (2016)](https://doi.org/10.1103/PhysRevB.94.115166).
Those works provide the conceptual and transfer-matrix precedents. The
bond-dependent effective hopping $\sqrt{t_j^2-\Delta^2}$ and its frequency
average derived here are the specialization needed for this off-diagonal
quasiperiodic model; they should not be attributed to the on-site-potential
mapping without a separate source.

## 2. Zero-energy Majorana recurrence

Define site Majorana operators
$$
\hat a_j=c_j+c_j^\dagger,\qquad
\hat b_j=i(c_j^\dagger-c_j),
$$
and seek a zero mode in one sector, $\Gamma_a=\sum_j a_j\hat a_j$, with
real amplitudes $a_j$. In this basis, the Hamiltonian is
$$
H=-\frac{i}{2}\sum_{j=1}^{L-1}
\left[(t_j-\Delta)\hat a_j\hat b_{j+1}
-(t_j+\Delta)\hat b_j\hat a_{j+1}\right]
-\frac{i\mu}{2}\sum_{j=1}^{L}\hat a_j\hat b_j+\mathrm{const}.
$$
The coefficient of each $\hat b_j$ in $[\Gamma_a,H]$ must vanish.
Imposing this condition gives, for bulk sites,
$$
(t_j+\Delta)a_{j+1}+\mu a_j+(t_{j-1}-\Delta)a_{j-1}=0.
\tag{2}
$$
The asymmetric coefficients on the two neighbouring bonds are the physical
signature of pairing: hopping and pairing add in one direction and subtract
in the other. The other Majorana sector has $\Delta$ replaced by
$-\Delta$; it supplies the partner edge mode at the opposite end.

For comparison, with $\Delta=0$, (2) is precisely the normal-state
Schrödinger equation at energy $\mu$ for hopping matrix elements
$-t_j$:
$$
-t_j a_{j+1}-t_{j-1}a_{j-1}=\mu a_j.
$$
At nonzero pairing, the following change of amplitude isolates the
superconducting decay from the remaining normal-like propagation.

## 3. Exact mapping to an effective normal chain

Set
$$
a_j=s_j\psi_j,\qquad
\frac{s_{j+1}}{s_j}
=\sqrt{\frac{t_j-\Delta}{t_j+\Delta}},
\qquad s_1>0.
\tag{3}
$$
The positivity assumption makes this real and nonsingular. Substituting into
(2), then dividing by $s_j$, gives
$$
(t_j+\Delta)\frac{s_{j+1}}{s_j}\psi_{j+1}
+\mu\psi_j
+(t_{j-1}-\Delta)\frac{s_{j-1}}{s_j}\psi_{j-1}=0.
$$
The first coefficient is
$\sqrt{(t_j+\Delta)(t_j-\Delta)}$; the last is the same expression for
bond $j-1$. Hence
$$
\widetilde t_j\psi_{j+1}+\mu\psi_j+
\widetilde t_{j-1}\psi_{j-1}=0,\qquad
\widetilde t_j=\sqrt{t_j^2-\Delta^2}.
\tag{4}
$$
Equivalently, $\psi$ is an eigenfunction at energy $\mu$ of the normal
Jacobi operator with off-diagonal matrix elements $-\widetilde t_j$. Thus
the Majorana amplitude is the product of:

1. propagation $\psi_j$ in an effective normal chain, and
2. a pairing envelope $s_j$ that decays towards the bulk.

The mapping is exact for the zero-energy recurrence, not a perturbative
approximation. It does not by itself establish the topological invariant;
that follows from the number of decaying solutions discussed in Section 6.

## 4. Effective transfer matrix and Lyapunov exponent

For (4), use the state vector
$$
\mathbf v_j=
\begin{pmatrix}\psi_j\\ \widetilde t_{j-1}\psi_{j-1}\end{pmatrix}.
$$
Then
$$
\mathbf v_{j+1}=A_j(\mu)\mathbf v_j,\qquad
A_j(\mu)=
\begin{pmatrix}
-\mu/\widetilde t_j & -1/\widetilde t_j\\
\widetilde t_j & 0
\end{pmatrix},\qquad \det A_j=1.
\tag{5}
$$
For an ergodic bond sequence, define the effective Lyapunov exponent per site
by
$$
\lambda_{\rm eff}(\mu)=
\lim_{N\to\infty}\frac{1}{N}
\log\left\|A_N(\mu)\cdots A_1(\mu)\right\|.
\tag{6}
$$
The limit exists for almost every sequence in the ergodic ensemble; for a
uniquely ergodic quasiperiodic sequence, this is the relevant bulk exponent.
The determinant-one transfer matrices have exponents
$+\lambda_{\rm eff}$ and $-\lambda_{\rm eff}$. The norm used in (6) does
not affect the limit.

## 5. Pairing-envelope exponent

From (3),
$$
\log\left|\frac{s_{N+1}}{s_1}\right|
=-\frac12\sum_{j=1}^{N}
\log\frac{t_j+\Delta}{t_j-\Delta}.
$$
Define the nonnegative envelope decay rate
$$
\eta=-\lim_{N\to\infty}\frac{1}{N}
\log\left|\frac{s_{N+1}}{s_1}\right|
=\frac12\lim_{N\to\infty}\frac1N
\sum_{j=1}^{N}\log\frac{t_j+\Delta}{t_j-\Delta}.
\tag{7}
$$
For binary Sturmian bonds, the frequencies of $t_0$ and $t_1$ are
$1-\gamma$ and $\gamma$, respectively. Therefore
$$
\eta(\gamma,t_0,t_1,\Delta)
=\frac{1-\gamma}{2}\log\frac{t_0+\Delta}{t_0-\Delta}
+\frac{\gamma}{2}\log\frac{t_1+\Delta}{t_1-\Delta}.
\tag{8}
$$
For a general ergodic positive-bond sequence, (7) is the corresponding
frequency average. In the weak-pairing limit,
$$
\eta=\Delta\left(\frac{1-\gamma}{t_0}+\frac{\gamma}{t_1}\right)
+O(\Delta^3).
\tag{9}
$$

## 6. Competition criterion and its topological meaning

Multiplying an effective solution by $s_j$ shifts each asymptotic growth
exponent by $-\eta$. The two Majorana growth exponents are consequently
$$
\chi_\pm=-\eta\pm\lambda_{\rm eff}(\mu).
\tag{10}
$$
When $\lambda_{\rm eff}<\eta$, both independent solutions decay into the
bulk. When $\lambda_{\rm eff}>\eta$, only one does. For the single-channel
nearest-neighbour chain, this change in the dimension of the decaying
subspace is the transfer-matrix signature of the loss of the end Majorana
mode. Thus, away from a bulk transition,
$$
\boxed{\quad\text{topological: }\lambda_{\rm eff}(\mu)<\eta,\qquad
\text{transition: }\lambda_{\rm eff}(\mu)=\eta.\quad}
\tag{11}
$$
At equality one Majorana localization length diverges. The condition concerns
the bulk/semi-infinite problem; a finite-chain near-zero eigenvalue alone is
not sufficient evidence for a transition.

**Uniform-chain check.** If $t_j=t$, then
$\eta=\operatorname{artanh}(\Delta/t)$. The effective chain has hopping
$\widetilde t=\sqrt{t^2-\Delta^2}$, and its Lyapunov exponent is zero for
$|\mu|\leq2\widetilde t$, while outside that band
$$
\lambda_{\rm eff}(\mu)=
\operatorname{arcosh}\frac{|\mu|}{2\widetilde t}.
$$
Solving $\lambda_{\rm eff}=\eta$ gives
$|\mu_c|=2\widetilde t\cosh\eta=2t$, the known Kitaev-chain transition.
This checks the sign, normalization, and topological-side inequality.

## 7. Translation to the Fibonacci chain: a proposed test, not a conclusion

In the paper's units $t_0=1$, write
$\Delta'=\Delta/t_0$, $\mu'=\mu/t_0$, and $\rho=t_1/t_0$. The effective
bond types and their ratio are
$$
\widetilde t_0'=\sqrt{1-\Delta'^2},\qquad
\widetilde t_1'=\sqrt{\rho^2-\Delta'^2},\qquad
\widetilde\rho=\frac{\widetilde t_1'}{\widetilde t_0'}
=\sqrt{\frac{\rho^2-\Delta'^2}{1-\Delta'^2}}.
\tag{12}
$$
The effective normal-state energy, in units of $\widetilde t_0$, is
$\mu'/\sqrt{1-\Delta'^2}$. For a Sturmian slope $\gamma$, define
$\Lambda_\gamma(E;\widetilde\rho)$ as the Lyapunov exponent of the
unit-$\widetilde t_0$ binary Jacobi chain. The candidate boundary function
is then
$$
F(\mu';\rho,\Delta',\gamma)=
\Lambda_\gamma\!\left(
\frac{\mu'}{\sqrt{1-\Delta'^2}};\widetilde\rho\right)
-\eta(\rho,\Delta',\gamma),
\tag{13}
$$
where
$$
\eta=
\frac{1-\gamma}{2}\log\frac{1+\Delta'}{1-\Delta'}
+\frac{\gamma}{2}\log\frac{\rho+\Delta'}{\rho-\Delta'}.
\tag{14}
$$
Subject to $0<\Delta'<\min(1,\rho)$, the predicted thermodynamic phase
boundary is $F=0$, with $F<0$ on the topological side.

For Fibonacci, set $\gamma=\varphi^{-1}$, with $\varphi$ the golden
ratio. Equations (12)–(14) suggest a concrete programme:

1. Compute the effective Lyapunov profile gap-by-gap using Fibonacci rational
   approximants; compare convergence across approximant sizes and phasons.
2. Solve $F=0$ as $(\rho,\Delta')$ vary and compare each predicted
   chemical-potential boundary with independent spectral-localiser and
   bulk-gap diagnostics, using the localiser protocol fixed in advance.
3. For a smooth birth of a trivial interval, test whether the onset is a
   tangency, $F=0$ and $\partial_{\mu'}F=0$. This condition is a useful
   hypothesis, not a general theorem for a nonsmooth quasiperiodic Lyapunov
   profile.
4. Only after matching individual gaps should one test whether their label
   $q$, ordering, or Fibonacci hierarchy predicts onset parameters or
   boundary-slope ratios. Neither $n=|q|$ nor golden-ratio gradient scaling
   follows from (11)–(14) alone.

This provides a route from an analytic transfer problem to testable
finite-size predictions. It does not yet explain the reported boundary
bundles, prove their scaling, or replace the paper's independent topological
diagnostics.

## References

- W. DeGottardi, D. Sen, and S. Vishveshwara, “Majorana Fermions in
  Superconducting 1D Systems Having Periodic, Quasiperiodic, and Disordered
  Potentials,” *Phys. Rev. Lett.* **110**, 146404 (2013),
  [doi:10.1103/PhysRevLett.110.146404](https://doi.org/10.1103/PhysRevLett.110.146404).
- S. S. Hegde and S. Vishveshwara, “Majorana wave-function oscillations,
  fermion parity switches, and disorder in Kitaev chains,” *Phys. Rev. B*
  **94**, 115166 (2016),
  [doi:10.1103/PhysRevB.94.115166](https://doi.org/10.1103/PhysRevB.94.115166).
