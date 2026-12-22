# Sprint 15N — Independent physics audit

**The principal Fan construction and curved-star results are mathematically sound. Gate 2 contains a demonstrably incorrect numerical qualification and overstates what the transfer calculation establishes.** I would withhold clearance of the complete scientific claims pending corrections.

I inspected only the two specified files, checked the derivations and independently recomputed derived quantities from the saved numbers. I did not rerun the computation or modify any files.

## Gate 1 — Single-slice no-go, Fan and Boundary

**Scoped clear.**

- **Polarization** (Python 418–453). The identity
  \[
  d(e_i+e_j)-d(e_i)-d(e_j)=-2\mathbf1_{ij}
  \]
  is exact. The reported rank \(180/180\) on 31 vertices is correct. The no-go requires a linear annihilation condition \(Bd(f)=0\), or a positive-semidefinite quadratic penalty vanishing on every \(d(f)\). Vanishing of an arbitrary indefinite quadratic form alone is insufficient.
- **Topology and development** (152–227, 345–391). The \(6(5!)=720\) simplices and \(390+2(110)=610\) affected spatial triangles are consistent. The exterior bending convention \(\psi=\pi-\sum\theta\) is correct. The recurrence implements successive orthogonal rotations, and the closing-angle subtraction has the correct planar limit. The normalization averages over all cuts and both sides.
- **Differentiation.** The \(W[2]\), \(W[4]\) and \(W[5]\) pullbacks are correct, including the minus sign from differentiating the bend with respect to the angle sum. The complex-step Hessian is valid on the nondegenerate analytic branch tested. The off-shell directional gradient and Hessian-vector errors at \(10^{-5}\) are respectively \(6.78146722804529\times10^{-11}\) and \(1.0872354960590819\times10^{-9}\).
- **Boundary predictor** (502–597). Schläfli gives the correct positive quadratic contribution \(\sum_h V'_h\sum_{\sigma\supset h}\theta'_{\sigma h}\). Regge and Sine agree at quadratic order around every displaced-flat embedding. The transverse Schur reduction, displacement normalization \(64\), Richardson extrapolation and polarization factor \(1/2\) are correct.

| Boundary \(c_2\) | Fan | Regge | Pure Sine |
|---|---:|---:|---:|
| Electric | −0.02651818 | +0.01044697 | +0.01044697 |
| x1 | +0.14159264 | +0.07264203 | +0.07264203 |
| x4 | +0.10436436 | +0.07639567 | +0.07639567 |

The comparison is apples-to-apples for this leading coefficient. I checked the three polarized matrices against their reported spectral invariants. Fan is indefinite on the tested boundary span, whereas Regge and Sine are positive definite there. The off-diagonal elements lack an independent curved mixed-preparation check.

## Gate 2 — Corrugated Bloch transfer

**Needs qualification and correction.**

The two-site indexing, cell phases, gauge displacement matrix and separate-side Fan Hessian assembly are consistent. The reported \(1.2687228690003958\times10^{-15}\) relative agreement concerns the **31×31 same-origin block**. It does not independently validate every Bloch coefficient.

The one-slab locality argument works because the outgoing-edge block is time-local and the mixed blocks connect adjacent slices. The averaged-side control introduces genuine two-step couplings. Its five-point Schur Fourier diagnostic can include aliased higher harmonics after elimination, but the locality failure is convincing.

The transfer calculation correctly uses `np.linalg.eigvals(R1)`.

| Diagnostic | \(k=0.025\) | \(k=0.050\) |
|---|---:|---:|
| Minimum \(C(0)\) eigenvalue | 0.010046 | 0.010020 |
| \(\|R_1-R_1^\dagger\|_F\) | 0.329758 | 0.439564 |
| Maximum \(|\operatorname{Im}r|\) | 0.004727 | 0.007391 |
| Maximum Markov residual | \(2.02\times10^{-12}\) | \(8.79\times10^{-13}\) |
| Five light decay-speed range | 1.00381–1.00653 | 1.01515–1.02585 |
| Largest remaining \(|r|\) | 0.022717 | 0.024650 |

**Three substantive problems arise.**

1. **Reflection positivity.** The scope notes acknowledge non-Hermiticity but understate its significance. Complex transfer eigenvalues already obstruct an ordinary positive self-adjoint one-step transfer interpretation on this tested space. Positive \(C(0)\) and Markov factorization do not establish reflection positivity. The corrugation breaks origin-centered inversion, although the shifted inversion \(z\mapsto e_1-z\) survives. Moreover, the Regge/Sine control exits before constructing \(R_1\) because \(C(0)\) is indefinite. The claim that both transfers exhibit measured non-Hermiticity is unsupported.
2. **Graviton identification.** Five isolated light decay modes approaching unit speed are persuasive evidence. Two momenta along one spatial ray do not establish their complete polarization content or exclude additional light scalars in every direction.
3. **Incorrect EH accuracy claim.** The metric interpolation, orthogonal massive complement and continuum projector are correct. The stated `rel_EH < 1e-6` contradicts the saved results.

| Fan continuum preparation | Actual relative EH error |
|---|---:|
| Temporal | \(7.589289334713677\times10^{-7}\) |
| Spatial | \(4.6830402669599274\times10^{-5}\) |
| Oblique | \(5.318423704722631\times10^{-5}\) |

These support close finite-momentum agreement with the Einstein–Hilbert kernel. They do not establish an exact continuum limit.

## Gate 3 — Curvature and refinement

**Scoped clear for the measured Euclidean results.**

All five curvature preparations have the correct signs and Ricci contractions. In particular, the magnetic assignment satisfies

\[
C_{0123}+C_{0231}+C_{0312}=1-1+0=0.
\]

The bivector factor of two correctly accounts for pair exchange. Both spatial-Ricci-zero controls are legitimate, with magnetic having vanishing spatial Riemann curvature and Pure4D retaining spatial Weyl curvature.

The RNC implementation is correct to the stated leading curvature order. The explanatory contraction at Python 243 has an index error. The implemented formula is correct.

- The measured refinement ratios are **15.999880395173035** for Fan and **15.996821134829375** for Regge. These support leading \(O(\epsilon^2)\) scaling at fixed lattice-unit coupling.
- The five sampled \(\kappa\) values support a sign change between \(0.50\) and \(1.0\). Smoothness, uniqueness and unrestricted inequalities outside the sampled points remain unestablished.
- A physical refinement interpretation must specify coupling scaling because the Regge hinge volume scales as \(a^3\) and the Fan triangle area as \(a^2\).
- The Lorentzian qualification is appropriate. A negative Euclidean reduced Hessian eigenvalue alone establishes no Lorentzian instability.

One minor computational issue affects the interpretation of the \(\kappa\) sweep. Python 1299 constructs its nominal flat reference Hessian with previously frozen curved exterior data. This affects the iteration preconditioner. The subsequent full stationary residual checks and correctly refrozen solution Hessians substantially protect the reported results.

## Gate 4 — Paired controls

All reported control outcomes are consistent with their implemented tests, including the old spatial penalty, its nonzero x4 linear lifting, the averaged-side Markov failure of \(0.02058814253308104\), and the odd-only minimum covariance eigenvalue of \(-8.0819705397823\).

I independently checked all 32 saved odd/even coefficient decompositions. They reproduce the recorded values. The aggregate Boolean pass is consistent with the code's thresholds, which are weaker than several written scientific claims.

**Files audited:** [Python computation](research/substructure_gates/tier1/s15n_fan_stabilizer_and_bent_rp.py) and [saved JSON results](research/substructure_gates/tier1/results/s15n_fan_stabilizer_and_bent_rp.json), particularly JSON lines 1524–1715 and 2017–2021.

**Final verdict — UNRESOLVED / NEEDS FIX**

The Fan geometry, derivatives, leading boundary comparison and sampled Euclidean curvature results are scoped clear. The complete sprint claims require correction of the EH accuracy statement, stronger disclosure of the linear transfer obstruction, and narrower claims about graviton identification, inversion symmetry and the continuous \(\kappa\) crossover.