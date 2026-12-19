# Sprint 3 — Independent physics audit

**OVERALL: FAIL**

| Sprint | Verdict | Decisive finding |
|---|---|---|
| S3A | **FAIL** | Correct stability operator, incorrect bound-state classification. |
| S3B | **FAIL** | Correct flux observable and gauge force, insufficient evidence of equilibration. |
| S3C | **FAIL** | Useful finite-volume results, but exact triple coexistence is unestablished. |

### S3A — Warped stability and spin imbalance

- **PASS.** Both identities are correct. Substitution of \(\psi=\phi'e^{-A}u\) gives \(V=r^2-r'-q=S^2-S'-2A''\). Since \(A''=-K\phi'^2/(3M)\leq0\), factorization establishes nonnegativity with appropriate boundary conditions. The generalized weight \(e^{-2A}\) is correct. Maximum factorization discrepancy is \(2.22\times10^{-16}\).
- **FAIL.** The asymptotically AdS tails give a conformal Schrödinger potential decaying as \(O(z^{-2})\), hence continuum threshold \(m^2=0\). A positive \(m^2=0.01725975\) cannot be an ordinary normalizable discrete bound state there. At \(W=40\), the conformal span is only \(80.1747\), barely exceeding the coordinate span of 80. The boxes have barely sampled the warp-induced asymptotics. Core probability \(0.9217\) supports a candidate resonance. Its width remains unknown. The no-tachyon conclusion survives.
- **PASS, scoped.** All 18 successful imbalance shots give positive mismatch \(0.220279\)–\(0.248890\). Strong rejection over the sampled five-extrema branch. The fixed \([-3,3]\) extrema search and finite scan preclude a global no-go theorem.

### S3B — Flux and gauge-stabilized wetting

- **PASS.** The uniform noncontractible twist, variance subtraction and \(1/V_4\) normalization are correct for these equal-sided four-dimensional boxes. No zero-curl defect. Coulomb \(9.59898\pm0.00436\), confining \(0.00028\pm0.00468\), gauge discrepancy \(2.84\times10^{-14}\). Confining stiffness is statistically consistent with zero.
- **FAIL on exact sweep detailed balance and demonstrated equilibration.** Each checkerboard reflection is an action-preserving involution. Their fixed-order composition preserves equilibrium but is generally nonreversible. Hot/cold stiffness differs by \(1.25\sigma\). More concerning, the plaquette discrepancy \(0.00234\) almost exactly matches one trapped flux quantum in one orientation, \(0.91735[1-\cos(2\pi/36)]/6=0.002323\). Sector trapping is plausible. Subtracting each chain’s sample mean can conceal it.
- Padding ratios \(1.0033\) versus uniform Coulomb \(1.4285\) support localized stiffness. Fixed-\(v_1\) projection is correct. Periodic-time massless log-ratio benchmarks are \(0.84730,0.71001\), versus measured \(0.88578,0.63106\). No energy errors or single-mode isolation establish masslessness.
- **PASS on force and unresolved verdict.** The half-weighted adjacent mixed plaquettes give the exact instantaneous Wilson-action gradient. Widths \(5.6112,5.6090\) agree, but controls \(6.5933,4.8123\) fail separation. Finite-box squeezing is plausible, unproven. The assumed Gaussian \(\beta(\phi)\) and approximate \(4^5\) thermodynamic integration also limit interpretation. The claimed \(10^{-10}\) gradient accuracy is contradicted by saved \(10^{-7}\)-scale residuals.

### S3C — Disorder, coexistence and EM

- **FAIL on exact triple coexistence.** Roots \(20.51081,24.1653\) solve \(V_M=(V_L+V_R)/2\) with frozen \(g_{\rm odd}\). Triple coexistence additionally requires \(V_L=V_R\). At \(N=288\), \(\Delta_M=-0.002110\), outer splitting \(0.000189\). This is appreciable finite-volume/disorder sensitivity.
- **PASS, scoped.** Only \(c_2=0.25\) passes the near-coexistence 1D plateau test (four sites, slope ratio \(0.0399\)), after linear pressure subtraction. The elongated 5D negative is honest — gradient \(0.000689\), one qualifying bin, central jump ratio \(0.8091\). No infinite-volume exclusion follows.
- **PASS on EM mathematics.** Peierls coupling, determinant multiplicities, curvature normalization and broken-link control are correct. Eight-twist contrasts \(22.714\) and \(170.067\) are positive. Broken Ward response is \(-0.008672\). The unitary null is analytically exact, although rounding before testing cannot certify \(10^{-10}\) numerically. Two twists remain fixed at \(\pi\), \(q\simeq2.325\), and coexistence uses AP5 alone. Infrared positivity and a common boundary-condition ensemble remain unverified.

**Bottom line:** Retain the stability proof, flux observable, instantaneous gauge force, finite-box plateau negative and EM controls. Withdraw the discrete-bound-state, demonstrated-equilibration and exact-triple-coexistence claims.