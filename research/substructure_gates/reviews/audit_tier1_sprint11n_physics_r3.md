# Tier-1 Sprint 11N — Blind Round-3 physics audit

**The Round-2 Gate 2C mathematical defect is resolved.** No new substantive physics or mathematics defect was identified. One stale explanatory comment remains.

Audited against HEAD `f9cf578a715f14d4dcb01f0d475866d8f0bca019`, using the uncommitted [updated script](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py), [saved results](research/substructure_gates/results/s11n_uv_stress_and_slicing.json), and [Round-2 audit](research/substructure_gates/reviews/audit_tier1_sprint11n_physics_r2.md).

## 1. Gate 2C — Vacuum transfer kernel

**Round-2 finding resolved.** [Script lines 849–896](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py#L849)

With \(h=\Delta\tau\), \(\omega_k^2=\hat k^2+m^2\) and \(E_k=2h^{-1}\operatorname{arsinh}(h\omega_k/2)\), the corrected kernel is

\[
C_{\rm vac}(nh)=\frac1V\sum_k w_{23}(k)
\left[\frac{h}{2\sinh(hE_k)}\right]^2e^{-2hE_k|n|}.
\]

The squared residue is correctly included. Summing the bilateral geometric series independently gives

\[
h\sum_n e^{iqnh}C_{\rm vac}(nh)
=\frac hV\sum_k w_{23}(k)
\left[\frac{h}{2\sinh(hE_k)}\right]^2
\frac{\sinh(2hE_k)}{\cosh(2hE_k)-\cos(qh)}.
\]

This matches the implemented Fourier expression, including normalization. The separate periodic-midpoint numerical quadrature uses the correct measure \(1/(hN_{\rm quad})\), with \(N_{\rm quad}=48/h\).

| \(h/\ell\) | \(N_{\rm quad}\) | Relative Fourier error | Normalized 2×2 determinant | Minimum 4×4 eigenvalue |
|---:|---:|---:|---:|---:|
| 1 | 48 | 2.3390e-16 | +0.431713 | 2.53024e-4 |
| 0.5 | 96 | 2.1829e-16 | +0.248829 | 3.13596e-4 |
| 0.25 | 192 | 2.2771e-16 | +0.070457 | 2.81886e-5 |
| 0.125 | 384 | 4.6810e-16 | +0.016505 | 6.16363e-7 |
| 0.0625 | 768 | 1.4167e-15 | +0.003884 | 9.50945e-9 |

All five relative errors recomputed from the saved Fourier and quadrature values agree exactly with the JSON. The maximum is `1.4166927487032995e-15`, satisfying the requested bound.

## 2. OS positivity and dispersion interpretation

**Passed, with a determinant-label clarification.**

The quoted determinants are normalized **2×2** minors, \(K_{11}K_{22}/K_{12}^2-1\). The minimum eigenvalues belong to the diagonally normalized **4×4** Gram matrices. The JSON correctly distinguishes these quantities.

The positive spectral weights establish positive semidefiniteness at arbitrary matrix size. Four distinct contributing energies suffice for strict positivity on the tested four-time grid by the Vandermonde argument. Finite spatial spectral rank precludes unrestricted strict positivity.

The finite-AP counterexample remains valid, with \(\det K=-1.8762591717356387\times10^{-15}\). The finest saved AP ratio `0.9893183558426739` supports the stated 1.07% drift. Its physical decomposition remains unresolved because the full metric Hessian has not been computed.

**Minor, nonblocking wording defect.** [Lines 764–778](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py#L764) retain the obsolete residue-free formula, unrestricted strict-positivity wording, exact-integration description and causal attribution to omitted curvature contacts. Synchronize this comment with the corrected implementation and [saved interpretation](research/substructure_gates/results/s11n_uv_stress_and_slicing.json#L896). The executable calculation and saved interpretation are correct.

## 3. Regression audit

| Gate | Round-3 assessment |
|---|---|
| 1A | Clifford weights, heat/spectral identities, \(-1/9\) limit and moment threshold remain consistent. |
| 1B | Lehmann decomposition, spatial contributions and mass envelope remain consistent. Complement bound retains its coupling assumptions. |
| 2A | Leading \(1/d\), subleading \(3/4\), finite IR equality and heavy-mass contact identities remain consistent. |
| 2B | Subtraction algebra and saved ratios agree. IR Lorentz restoration remains open. |
| 2C SV | Restricted cancellation certificate remains valid, including positive finite coefficient `0.13482454330356286` and uncancelled \(a_2\). |
| 3A–3C | Spin curl, image-CAR distinction, torus Hessian, lapse reduction, tilt decomposition and tadpole diagnostics remain consistent. Continuum closure remains open. |

**Numerical verification scope.** All 753 saved-data consistency checks passed, using relative tolerance \(10^{-12}\) for scalar identities. The archived Round-2 and Round-3 execution summaries agree outside the revised vacuum diagnostics and elapsed time.

Automatic approval rejected the independent guarded high-precision numerical audit launch without supplying a substantive reason. Consequently, this clearance covers analytical verification and saved numerical consistency. Independent regeneration of the quadratures and Gram eigenvalues remains unverified. No repository files were changed.

**PHYSICS SCOPED CLEAR — Tier-1 Sprint 11N corrected vacuum kernel, Fourier correspondence, finite-grid OS diagnostics, qualified AP dispersion interpretation, restricted Sakharov–Visser certificate, remaining-gate mathematics and saved numerical consistency.**