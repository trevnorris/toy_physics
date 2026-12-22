## Round-2 physics audit — Sprint 14N

**The Round-1 Tangherlini sign error is corrected.** No new computational physics bug was identified. Some interpretive overclaims remain.

### Gate 4 — Tangherlini convention

The implementation at lines 1770–1798 agrees exactly with the stated RNC convention. For \(\epsilon=\mu/r^4>0\),

\[
K_{0r}=3\epsilon,\quad K_{0T}=K_{rT}=-\epsilon,\quad K_{TT'}=\epsilon,
\]
\[
R^{(4)}_{ij}=\epsilon(\delta_{ij}-4n_i n_j).
\]

Both the five-dimensional Ricci contraction and spatial scalar curvature vanish.

At \(\kappa=1,\ \epsilon=+0.002\), the recorded normal Schur eigenvalues are correct.

| Radial direction | Normal eigenvalue | Estimated linear coefficient |
|---|---:|---:|
| \(x_1\) | \(+1.2606\times10^{-5}\) | \(+0.00592096\) |
| \(x_4\) | \(-2.2882\times10^{-5}\) | \(-0.01184066\) |

The orientation-dependent sign reversal survives the correction.

### Qualifications

- **Gate 1:** JSON correctly limits the scalar-metric shift proxy. Lines 492–493 still describe it as expected continuum geometric momentum flow without explaining the omitted tensor Lie-derivative terms.
- **Gate 2:** TT-channel RP qualification is correct.
- **Gate 3:** Confirmed 1,595 sampled evaluations, 400 cosine checks and zero failures. Sylvester inertia establishes persistence of three negative eigenvalues at \(k=0.025\) for finite \(\kappa>0\). Inverse-\(\kappa\) decay remains empirical.
- **Gate 4:** JSON correctly qualifies origin-local Ricci-flatness, fixed exterior edges, symmetrized FD Hessians, off-stationarity Schur measurement, off-shell isotropic coefficient and Euclidean versus Lorentzian interpretation.

**Remaining overclaim:** Lines 2089–2091, 2111–2112 and 2153–2154 assert exact linear cancellation or exact order decomposition. Finite signed-amplitude differences establish numerical suppression and estimated coefficients. They cannot establish exact Taylor coefficients. Tangherlini itself was tested at only one nonzero absolute curvature and one spatial-even coupling.

### Run6 integrity

Stdout and JSON agree to displayed precision. All 36 relaxed configurations converged. Maximum full gradient was \(6.384104663422691\times10^{-14}\). Both exit codes were zero, `stderrBytes=0`, and `limitsVerified=true`.

No files modified.

SCOPED CLEAR