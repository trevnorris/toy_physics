# Tier-1 Sprint 11N — Blind Round-2 physics audit

**One substantive mathematical defect remains in Gate 2C.** The finite-AP counterexample and the restricted Sakharov–Visser certificate are correct.

Audited against HEAD `f9cf578a715f14d4dcb01f0d475866d8f0bca019`, using the supplied uncommitted [script](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py), [saved results](research/substructure_gates/results/s11n_uv_stress_and_slicing.json), and [Round-1 audit](research/substructure_gates/reviews/audit_tier1_sprint11n_physics.md).

## 1. Gate 2C — Vacuum transfer kernel remains mismatched

**Major finding — [Script lines 846–876](research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py#L846)**

The corrected vacuum transfer energy is valid. However, the Gram matrix omits the momentum-dependent propagator residue.

Writing \(h=\Delta\tau\) and \(\omega_k^2=\hat k^2+m^2\), the exact infinite-time lattice propagator is

\[
G_k(nh)=
\int_{-\pi/h}^{\pi/h}\frac{dp}{2\pi}
\frac{e^{ipnh}}{4h^{-2}\sin^2(ph/2)+\omega_k^2}
=\frac{h\,e^{-E_k|n|h}}{2\sinh(hE_k)}.
\]

Consequently, the temporal propagator-product loop has the matched time kernel

\[
C_{\rm vac}(t)=\frac1V\sum_k
w_{23}(k)
\underbrace{\frac{h^2}{4\sinh^2(hE_k)}}_{\text{missing}}
e^{-2E_k|t|}.
\]

Line 851 uses only \(w_{23}(k)e^{-2E_k|t|}\). The missing factor varies with momentum and cannot be removed by normalizing the Gram matrix.

**Physical consequence.** Reflection positivity survives analytically because all corrected spectral weights are positive. The saved normalized determinants and eigenvalues nevertheless belong to a different kernel. Moreover, finite spatial volume gives finite spectral rank, so strict positive definiteness cannot hold for arbitrarily large reflection matrices.

**Required fix.** Include the squared residue, regenerate the vacuum Gram diagnostics, and verify their Fourier correspondence with the vacuum loop. Describe the 256-point midpoint integration as numerical quadrature.

## 2. Gate 2C — Finite AP control

The Round-1 counterexample is correctly implemented.

| Quantity | Saved result |
|---|---:|
| Isotropic AP \(T_\tau/S_x\) | 1.0 |
| AP ratio at \(h/\ell=0.0625\) | 0.9893183558426739 |
| \(K_{00}\) | 3.519016764929273e-32 |
| \(K_{01}\) | 4.3315807411794124e-08 |
| \(\det K\) | -1.8762591717356387e-15 |

The exact midpoint zero gives \(\det K=-K_{01}^2<0\). Axis exchange establishes the isotropic equality.

Two qualifications remain. The `1.07%` drift describes the finest saved spacing. Its attribution specifically to omitted curvature contacts is unestablished without computing those contacts. The explicit full-metric-Hessian disclaimer is appropriate.

## 3. Gate 2C — Sakharov–Visser certificate

**Round-1 finding resolved within the revised scope.**

The matched family coefficients satisfy

\[
a_1=(1/4,-1/2,1/4),\qquad
\sum_i a_{1i}=\sum_i m_i^2a_{1i}=0.
\]

The finite coefficient is positive,

\[
\frac{1-4\sqrt2+3\sqrt3}{4}
=0.13482454330356286.
\]

Matched bosonic and fermionic degrees of freedom support the stated vacuum-energy cancellations. The JSON correctly records `cancels_5d_curvature_squared_Lambda_a2 = false` and preserves the microscopic covariance caveat. The positive-norm claim is valid for the proposed free matter content.

## 4. Remaining gates

| Gate | Round-2 assessment |
|---|---|
| 1A | Clifford weights, heat and spectral identities, \(-1/9\) determinant limit and moment threshold remain consistent. |
| 1B | Lehmann, spatial decomposition and mass-envelope formulas remain consistent. Complement bound retains its coupling assumptions. |
| 2A | Leading \(1/d\), subleading \(3/4\), finite IR equality and heavy-mass contact identities check out. |
| 2B | Subtraction algebra and saved ratios agree. IR Lorentz restoration remains unproved. |
| 3A | Compressed-lapse spin curl and image-CAR distinction remain consistent. |
| 3B/3C | Torus Hessian identity, lapse reduction, tilt decomposition and tadpole diagnostics remain consistent. Continuum closure remains open. |

**Saved numerical consistency.** All 426 checked scalar relationships across the JSON passed at relative tolerance \(10^{-12}\). The archived Round-1 and Round-2 execution summaries agree outside the revised Gate 2C reporting. No additional substantive defect was identified in the remaining gates.

Automatic approval rejected the independent guarded numerical audit launch without supplying a substantive reason. I therefore cannot certify independent regeneration of the underlying matrices or quadratures. The vacuum-residue defect follows analytically and does not depend on regeneration. No repository files were changed.

**PHYSICS BUG FOUND — Gate 2C vacuum transfer Gram kernel omits the squared lattice propagator residue, invalidating its claimed quantitative match to the infinite-time frequency loop. Correct the kernel, regenerate its diagnostics, and qualify the dispersion-drift interpretation.**