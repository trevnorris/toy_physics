# Sprint 5C — Blind physics-only R2 audit

**The regenerated results demonstrate substantial improvements, but the full verification verdict remains physically unsupported.** Two substantive defects remain.

I reviewed the [R1 audit](research/substructure_gates/reviews/audit_tier1_sprint5_s5c_physics.md), [updated script](research/substructure_gates/tier1/s5c_spin_wilson_photon_pole_and_width.py), [regenerated JSON](research/substructure_gates/tier1/results/s5c_spin_wilson_photon_pole_and_width.json), and relevant S1D, S3B, S4B and S5A implementations.

## 1. Calibration and Gate 1 — Scoped clear

The AP16 vacuum, AP12 electromagnetic curvature, contrast of 55.48302990845111, threshold scan and uniform controls remain consistent with R1. The operational deconfinement threshold remains between 450 and 600 multiplets.

No physics regression identified.

## 2. Gate 2 — Detailed balance and localization

**(a) FIXED.** Lines 192–193 explicitly reject odd periodic extents. Every simulated lattice is even. The symmetric \(D=2,\ N_w=14\) control occupies layers 6 and 7, and lines 105–109 restrict flux measurement to `beta_w > 0.75`. Its saved `max_abs_Q_slab` is 1.0.

**(b) FIXED at the estimator level.** Lines 121–138 remove the coupling prefactor from all 24 channels. Lines 255–297 measure genuine off-diagonal propagation and unweighted eigenvector localization.

| Preparation | Slab residue | Edge propagation | Far propagation |
|---|---:|---:|---:|
| L6 cold | 0.99733 | +0.04403 ± 0.04527 | −0.02573 ± 0.03441 |
| L6 hot | 0.99434 | −0.10761 ± 0.06199 | +0.10119 ± 0.03294 |
| L8 | 0.99677 | −0.06333 ± 0.03138 | +0.0662 ± 0.04529 |
| D2 | 0.99846 | +0.00813 ± 0.03293 | −0.00308 ± 0.02326 |
| Uniform Coulomb | 0.42775 | +0.38613 ± 0.05129 | +0.09129 ± 0.0539 |

The measurements support substantial suppression relative to the uniform Coulomb control. The hot-start far-bulk result is approximately 3.07 reported standard errors above zero. Neither hot-start propagation measurement satisfies the script’s absolute 0.08 cut, which it applies only to L6 cold and L8. An exponential screening law remains unestablished.

## 3. Gate 2 — Parity-resolved spectrum

**(c) PARTIALLY FIXED.** The orthonormal parity templates, periodic-time free dispersion and correlated eight-block jackknife are mathematically correct.

| Preparation | \(E_{\rm even,eff}\) | Free 4D | \(\Delta E_{\rm KK}\) | \(R_{21}\) |
|---|---:|---:|---:|---:|
| L4 | 0.6207 ± 0.0829 | 0.6931 | 0.1333 ± 0.1260 | 0.82814 |
| L6 cold | 0.8081 ± 0.0558 | 0.8473 | 0.2096 ± 0.1228 | 0.75644 |
| L6 hot | 0.7937 ± 0.0615 | 0.8473 | 0.1113 ± 0.0623 | 0.78312 |
| L8 | 0.7195 ± 0.0232 | 0.7100 | 0.1782 ± 0.0358 | 0.66703 |
| D2 | 1.0050 ± 0.0763 | 0.8473 | 0.4309 ± 0.1467 | 0.28009 |
| Nw12 | 0.7951 ± 0.0957 | 0.8473 | 0.1715 ± 0.1174 | 0.76786 |
| Nw20 | 0.8883 ± 0.0657 | 0.8473 | 0.1896 ± 0.1405 | 0.74150 |

All three lateral even-channel measurements agree with the free prediction within one reported standard error. Both flux stiffness and even-channel energies are compatible across starts and padding. Lines 838–845 explicitly compare only the padding endpoints, although the intermediate measurement is also compatible.

### HIGH — Single-pole uniqueness and KK widening remain overclaimed

Lines 852–874 accept positive central gap estimates without using their uncertainties.

- L8 provides convincing evidence for a positive effective parity gap, approximately 4.98 reported standard errors.
- The L6 cold gap is only approximately 1.71 standard errors.
- The D2 versus D6 widening is \(0.2213\pm0.1913\), approximately **1.16 standard errors**, combining independent preparation errors.
- The \(R_{21}\) suppression is convincing.

Furthermore, two fixed parity projections at \(t=1,2\) cannot exclude additional low-lying even-sector states. The measured log-ratios are effective observables with possible excited-state contamination.

The results support a localized, massless-compatible even channel and evidence for an odd-channel separation. They do not establish a unique massless photon pole or statistically resolved KK-gap widening.

## 4. Gate 3 — Conditional width stability

**(d) PARTIALLY FIXED.**

| R1 requirement | R2 assessment |
|---|---|
| \(C^1\) spline matching | Fixed. Seam jump \(5.551115123125783\times10^{-17}\). |
| Full scalar Hessian | Positive saved spectrum, beginning 1.153091, 6.164654, 54.685648. |
| Live relaxation labeling | Fixed. Damped scalar gradient relaxation is correctly disclosed. |
| Coupled two-layer velocities | Fixed at lines 601–610. |
| Drift enforcement | Fixed. All four drifts pass at 0.0048, 0.0018, 0.005 and 0.013. |
| Scale disclosure | Corrected to \(N=2814.91\), contrast 15.98, matter gap 0.0018863742046520324 and \(y_b=2.50\). The S5A TI qualification is accurate. |

### HIGH — Reported physical width curvature uses a different constraint

Lines 535–555 minimize a penalized energy using

\[
W(\phi)=\sum_i e^{-(\phi_i/\sigma)^2},
\]

then measure the half-height crossing width \(D(\phi)\) afterward.

These are different collective coordinates. The saved three-point curve supports positive curvature along the **\(W\)-constrained relaxation path**, but does not establish the claimed fully relaxed physical width curvature.

For the actual constrained minimum

\[
E_{\rm eff}(D)=\min_{\phi:\,D(\phi)=D}E(\phi),
\]

the local curvature at a stationary profile with positive Hessian \(H\) is

\[
E_{\rm eff}''(D_*)=
\frac{1}{\nabla D^{T}H^{-1}\nabla D}.
\]

The Gaussian occupancy gradient and crossing-width gradient are not proportional. Consequently, the reported **0.796891** cannot be identified with that curvature without an additional calculation.

The positive Hessian still supports local stability of the specified 1D approximation. Thin/thick convergence establishes agreement between the tested preparations. Global uniqueness remains open.

## Required corrections

1. Restrict the spectral verdict to the evidence obtained, or establish pole uniqueness and statistically resolved gap widening using additional spectral measurements.
2. Calculate the physical width curvature using an explicit fixed-\(D\) constraint or the Hessian compliance formula.
3. Qualify the screening conclusion to account for the hot-start measurements.

**Verification limitation.** Automatic approval rejected the guarded independent numerical curvature and dispersion check. I therefore assessed the equations and regenerated measurements without independently reproducing the Hessian or Monte Carlo ensembles. No unguarded computation was launched.

The audited files are uncommitted in the working tree at HEAD `490edec35`. No files were modified.

**PHYSICS BUG FOUND**