# Sprint 14N — Blind Round-1 physics audit

**Gate 4 contains a physical sign error in the positive-mass Schwarzschild–Tangherlini interpretation.** The nonlinear symmetry-breaking result itself survives scrutiny.

### Gate 1 — Coframe, cubic and Poisson brackets

- Coframe matches the neutral companion derivation. The torsion coefficients `[1,2,-4,0]`, trace/TT \(=-6\), normalized static responses \((2/3,-1/3)\), five first-class constraints, five positive physical modes and absence of staggered corner doublers check out.
- Cubic contractions, interpolation factors and permutations agree with the companion. The exact three-null obstruction is \(-836784606445568000/668582463235588483201\). The minus sign correctly accounts for \(i^3\).
- The scalar bracket has the correct canonical sign and endpoint factors:
  \[
  \{H[N],H[M]\}=\frac12\sum_{ij}
  (N_iM_j-M_iN_j)(\pi_i+\pi_j)(\phi_j-\phi_i).
  \]
  The measured value is \(-1.1443926932095496\), with algebraic disagreement \(2.22\times10^{-15}\) and gradient FD error \(4.92\times10^{-10}\).

**Qualification** — Lines 476–493 correctly establish a vanishing free geometric lapse bracket and missing geometric momentum flow. The geometric shift proxy treats metric components as scalars, omits tensor Lie-derivative terms and uses a fixed Fourier lapse row. No joint constraint-surface test is performed. This demonstrates failure to reproduce the expected normal-normal deformation algebra, but does not independently prove general first-class nonclosure.

### Gate 2 — Hinge and reflection positivity

The Householder alignment, Gram derivatives, dihedral signs, Schläfli symmetry, incidence grouping and Fourier phases check out against the companions.

- Schläfli residual \(3.57\times10^{-16}\), flat angle errors \(1.78\times10^{-15}\).
- IR trace/TT \(=-6.000008\), static responses \((0.666823,-0.333346)\).
- All three controls exhibit their intended failures.
- RP minors \(-47.02236\) and \(-1.14\times10^{-11}\) correctly distinguish the tested TT channel. The latter alone cannot establish full reflection positivity.
- The 11-source Fourier calculation agrees with the reduced pencil within \(6.20\times10^{-10}\).

### Gate 3 — BZ and κ sensitivity

The grouped phase differences and pencil reduction are correct. Recorded fast-kernel relative error is \(5.41\times10^{-16}\). All 1,595 evaluations pass the rank and stability criteria, with \(A_{\min}=0.3169748543\), \(\max|y|=0.9999997521\) and UV \(\max|r|=0.48454915\).

Coverage includes repeated torus-equivalent points. Cosine fidelity is explicitly checked on 400 evaluations. The evidence supports sampled stability and absence of sampled UV doublers.

The three negative eigenvalues at \(k=0.025\) have a structural explanation. The spatial penalty adds a positive-semidefinite term to \(A\), leaving \(B\) unchanged. Sylvester inertia therefore preserves the negative count wherever \(A>0\), including all positive κ at this momentum given the κ-zero control. The observed large-κ decay supports \(1/\kappa\) scaling. The scan alone does not establish that asymptotic law throughout the BZ.

### Gate 4 — Nonlinear curvature

**Major error — lines 1767–1793, 2070, 2180–2182.** Under the script’s own RNC convention, positive-mass Tangherlini with \(f=1-\mu/r^2\) has spatial sectional curvatures

\[
K_{rT}=-\frac{f'}{2r}=-\frac{\mu}{r^4},
\qquad K_{TT'}=\frac{1-f}{r^2}=+\frac{\mu}{r^4}.
\]

The implemented tensor gives \(K_{rT}=+\epsilon\) and \(K_{TT'}=-\epsilon\). Consequently **positive mass corresponds to negative ε**. The corrected spatial-even results at \(|\epsilon|=0.002\) are

| Radial direction | Positive-mass normal eigenvalue |
|---|---:|
| \(x_1\) | \(+1.2606\times10^{-5}\) |
| \(x_4\) | \(-2.2882\times10^{-5}\) |

The orientation-dependent sign reversal survives. Its mass assignment is reversed.

**Other findings**

- The 720-simplex star, outer-angle caching, volume and area derivatives, and angular gradient signs are correct. Maximum gradient FD error is \(5.4046\times10^{-9}\). Hessians are symmetrized central differences, not exact analytic Hessians.
- Flat spatial shifts preserve the nulls within numerical resolution. Regge and sine retain normal-shift nulls at 0.04 within \(4.08\times10^{-11}\). No Hessian was evaluated at 0.02. Spatial-even ratios \(15.9558\) and \(3.99282\) substantiate quartic action breaking from intrinsic slice bending. The \(+0.00471845\) Schur value is evaluated off stationarity.
- All four Weyl constructions satisfy the algebraic Ricci and Bianchi checks. All 36 relaxed configurations converge, with maximum full gradient \(6.3841\times10^{-14}\) and projected gradient \(9.4431\times10^{-16}\). Full versus Schur small-eigenvalue disagreement is at most \(2.008\times10^{-12}\). Basis rotation does not explain the observed lifting.
- Electric linear lifting and the two Ricci-flat-slice control suppressions are supported. The isotropic bare coefficient \(-21.063\) per ε remains a valid off-shell measurement.
- The quadratic RNC metric guarantees Ricci-flatness at the origin only. Fixed exterior edges establish local stationary discrete solutions, not global exact Ricci-flat vacua. Negative Euclidean Hessian eigenvalues alone do not establish Lorentzian tachyons. The claimed universal curvature dependence exceeds the tested backgrounds.

**Run integrity** — stdout and JSON agree to displayed precision. Run5 and child exit codes are zero, stderr is zero bytes, and `limitsVerified=true`. No files modified.

PHYSICS BUG FOUND