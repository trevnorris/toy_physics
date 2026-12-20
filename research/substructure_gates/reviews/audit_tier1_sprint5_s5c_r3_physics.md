# Sprint 5C — Blind physics-only R3 re-audit

**All three outstanding R2 physics defects are resolved within the stated scope. No physics regression identified.**

Reviewed the [R2 audit](research/substructure_gates/reviews/audit_tier1_sprint5_s5c_r2_physics.md), [updated script](research/substructure_gates/tier1/s5c_spin_wilson_photon_pole_and_width.py), and [regenerated results](research/substructure_gates/tier1/results/s5c_spin_wilson_photon_pole_and_width.json), including the relevant upstream physics implementations.

## 1. Gate 2 — Spectral evidence and verdict

**FIXED.** Lines 887–950 enforce the revised criteria.

| Observable | Measured | Requirement | Result |
|---|---:|---:|---|
| L8 effective parity gap | 4.978σ | >3σ | PASS |
| D2 R21 suppression | 11.543σ | >5σ | PASS |
| D2 versus D6 gap widening | 1.157σ | Directional trend only | Correctly qualified |
| Thickness stiffness ratio | 0.328 | 0.28–0.38 | PASS |
| Padding comparisons | 3/3 | Both observables | PASS |

All three padding pairs, (12,14), (14,20) and (12,20), satisfy both stiffness and even-energy criteria. The correlated jackknife, parity projections and periodic-time dispersion remain consistent with R2.

The regenerated verdict is exactly `SPIN_WILSON_MASSLESS_4D_EVEN_MODE_AND_1D_WIDTH_LOCK_VERIFIED`.

The `gate2_scope_note` correctly limits the interpretation to a massless-compatible even channel. It explicitly acknowledges unresolved gap widening and possible additional even-sector states. Single-pole uniqueness remains open.

## 2. Gate 3 — Physical crossing-width curvature

**FIXED.** Lines 538–590 implement the physical half-height crossing coordinate and its analytic gradient.

The crossing derivatives have the correct signs and interpolation denominators. The full scalar Hessian enters the relaxed curvature through

\[
E_{\mathrm{eff}}''(D_*)=
\left(\nabla D^{T}H^{-1}\nabla D\right)^{-1}.
\]

| Check | Saved result | Assessment |
|---|---:|---|
| Maximum analytic versus FD gradient error | 6.488140025240341e-10 | PASS |
| Lowest Hessian eigenvalue | 1.153091 | Positive |
| Breathing eigenvalue | 6.164654 | Positive |
| Hessian compliance curvature | 0.807471 | Positive |
| Direct crossing-width curvature | 0.810822 | Positive |
| Relative disagreement | 0.004149 | PASS |
| Thin/thick equilibrium widths | 8.6409 / 8.6407 | PASS |

The direct calculation uses a finite quadratic penalty on the actual crossing width, evaluates the unpenalized energy, and differentiates using the achieved widths. This provides a valid numerical cross-check of the compliance result. The penalty implementation is approximate, with the compliance formula supplying the exact local relation.

Lines 718–725 enforce both positive curvatures, gradient accuracy and agreement within 2%.

The `gate3_1d_thin_thick_converged` field and accompanying scope note correctly distinguish local stability and tested-start convergence from global uniqueness.

## 3. Gate 2 — Symmetric screening qualification

**FIXED.** Lines 915–931 apply identical localization and signed edge-suppression criteria to all six preparations.

| Preparation | Unweighted residue | Edge propagation | Suppression |
|---|---:|---:|---:|
| L6 cold | 0.99733 | +0.04403 ± 0.04527 | ≈5.00σ |
| L6 hot | 0.99434 | −0.10761 ± 0.06199 | ≈6.14σ |
| L8 | 0.99677 | −0.06333 ± 0.03138 | ≈7.48σ |
| D2 | 0.99846 | +0.00813 ± 0.03293 | ≈6.20σ |
| Nw12 | 0.99722 | −0.03017 ± 0.05213 | ≈5.69σ |
| Nw20 | 0.99497 | −0.00794 ± 0.05083 | ≈5.46σ |
| Uniform Coulomb | 0.42775 | +0.38613 ± 0.05129 | Reference |

All six exceed the required residue and suppression thresholds using the reported uncertainties.

The hot-start far-bulk measurement, \(+0.10119\pm0.03294\), is explicitly disclosed as a +3.1σ fluctuation. Its origin remains unresolved. The revised conclusion appropriately limits screening evidence to relative slab-edge suppression and claims no fitted exponential decay length.

## 4. Regression assessment

The calibration contrast of 55.48302990845111, operational threshold between 450 and 600 multiplets, even-lattice detailed balance, unweighted correlators, spline matching, live relaxation controls, drift enforcement and separate Gate 3 parameter scale remain consistent with R2.

**Verification limitation.** The systemd access approval request failed, preventing an independent guarded numerical rerun. This verdict covers the equations, implementation, saved measurements and reported statistical criteria. Independent reproduction of the Hessian and Monte Carlo ensembles remains outstanding.

Both audited artifacts are uncommitted at HEAD `490edec35`. No files were modified.

**PHYSICS SCOPED CLEAR**