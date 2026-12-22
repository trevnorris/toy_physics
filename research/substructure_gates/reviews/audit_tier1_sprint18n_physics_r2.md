# Tier-1 Sprint 18N — R2 blind physics re-review

**Both substantive R1 implementation defects are repaired. A remaining physics interpretation error prevents clearance of the claimed `x0_x0` convergence.** The corrected measurements instead support a small, persistent positive tangential contribution.

I reviewed the [updated implementation](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py), [guarded results](research/substructure_gates/tier1/results/s18n_finite_freq_constrained_transfer_and_matter.json), and [R1 findings](research/substructure_gates/reviews/audit_tier1_sprint18n_physics.md). The S16N mesh matches commit `f44b88065`. Repository HEAD is `b224671e3`. Both S18N artifacts remain uncommitted. This review uses independent mathematical inspection and quantitative analysis of the saved measurements, without another solver execution.

## Gate 1 — Companion calculations

**Scoped clear.** No substantive regression identified.

- The analytic Hessian construction and Schläfli cancellation remain consistent. Maximum directional discrepancy is `8.364011577505423e-14`.
- The flat-manifold Select prediction `0.006963555738374594` agrees with the curved sequence approaching `0.006981182829537191` at ε = 0.001.
- The corrected static scalar soft compliance is `5.493928272969309e-05`, approximately 0.64% of `0.008561537418939308` hard compliance. The finite-frequency contact-compliance claim has been removed.
- The shared hinge-square reflection-positivity obstruction remains valid. The corrugation affects the adjacent layer. The mirror plane itself remains flat, contrary to the header wording.
- The multiplier split is supported at sampled nonzero frequencies. At \(q=0\), both weak singular values vanish to numerical precision.

## Gate 2 — Finite-frequency matter exchange

### 2A. Bloch compatibility and Ward conservation — cleared

The corrected time leg in [lines 544–555](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L544) is mathematically consistent.

The S16N Gram matrix gives \(PB=(\sqrt2,0,0,0,0)\). Consequently, for \(q\ne0\),

\[
b_1(v+P)=\frac{L_0}{iq}
e^{iq(x_0(v)+L_0)/L_0}
=e^{iq}b_1(v).
\]

The interior correction transforms with the same phase. At \(q=0\), the affine time coordinate plus periodic correction is legitimate. The divergent constant in the small-\(q\) plane-wave expansion drops out of the scalar gradient.

Across the 80 saved exchange preparations, the maximum flat Ward residuals are `3.4632362926483714e-14` for one column and `1.0947980041219933e-14` for wider geometries. Maximum scalar EOM residual is `6.929630656536746e-14`. The Ward test uses the directly assembled stress.

### 2B. Exchange scaling — blocked

The claim in [line 1185](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L1185) that the full `x0_x0` exchange difference converges to zero as \(O(\epsilon)\) is unsupported.

The saved \(\Delta E=E_{\rm full}-E_{\rm flat,recentered}\) values are shown below, in units of \(10^{-6}\), rounded.

| ε | \(q=0\) | \(q=0.83\) | \(q=\pi\) |
|---:|---:|---:|---:|
| 0.004 | 0.491634 | 0.502301 | 0.352276 |
| 0.002 | 0.934985 | 0.908589 | 0.488653 |
| 0.001 | 1.046662 | 1.011071 | 0.523792 |
| −0.002 | 0.941412 | 0.915599 | 0.496901 |

**Every sampled frequency exhibits an increasing difference as positive curvature decreases.**

At \(q=0,\epsilon=0.001\), the decomposition identifies the cause.

| Contribution | Saved value |
|---|---:|
| Negative lapse | `-6.585946773304065e-22` |
| Positive tangent | `1.0799716450214183e-06` |
| Hard minus flat | `-3.330995720918217e-08` |
| Full minus flat | `1.0466616878063162e-06` |
| Schur reconstruction discrepancy | `2.0528825861454436e-10` |

The positive tangential contribution persists while the hard correction decreases. The discrepancy exceeds the reconstruction error by more than three orders of magnitude.

Independent quadratic extrapolation through the three positive-curvature samples gives provisional zero-curvature intercepts of approximately \(1.0850\times10^{-6}\), \(1.0464\times10^{-6}\), and \(5.3690\times10^{-7}\), respectively. Including the negative-curvature sample in a separate three-point extrapolation gives closely agreeing estimates. These are finite-range diagnostics, without an asymptotic proof.

The larger `x0_x1` and `x1_x1` remnants remain credible. At ε = 0.001, `x0_x1` changes from `-0.00030618123171109735` at zero frequency to `0.00032770274755575257` at π.

### 2C. Separated multiplier controls — cleared

The corrected Schur reduction in [lines 1081–1104](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L1081) correctly distinguishes the two interventions.

Writing \(A_b\) for the retained singular components and \(P_b\) for their left projector,

\[
A_b^\dagger P_bj_n=A_b^\dagger j_n,
\qquad
E_{\rm drop}-E_{\rm zero}
=\|(I-P_b)j_n\|^2.
\]

Thus the two controls isolate the direct negative crossing-source contribution in exact arithmetic.

| One-column channel, ε = 0.001 | Coupling-only deletion | Full weak-sector deletion |
|---|---:|---:|
| `x0_x1`, \(q=0\) | −2.7733e−12 | −3.0565e−4 |
| `x0_x1`, \(q=\pi\) | −3.0853e−5 | −1.4743e−4 |
| `x1_x1`, \(q=\pi\) | +3.1194e−5 | −2.0987e−6 |

Values are rounded, using the saved full-minus-modified convention. The R1 conflation is resolved. Maximum one-column Schur reconstruction discrepancy is `6.789111022670324e-08`, comfortably below the principal finite-frequency effects.

### 2D. Subspace identification and width dependence — scoped clear

The QR/Frobenius overlap definitions correctly measure mean squared principal-angle cosines.

| Geometry | Minimum negative/lapse overlap | Minimum positive/tangent overlap |
|---|---:|---:|
| One column | 99.9019% | 99.9564% |
| Two columns | 99.6317% | 99.9391% |
| Square `(1,2)` | 99.4120% | 99.8970% |

The header's 99.9% statement holds for Gate 2A. It cannot be generalized to every wider geometry or every individual eigenvector. The hard sector also retains negative directions by inertia.

The narrowed finite-clamped-tube interpretation is appropriate. At ε = 0.002 and \(q=0\), the rounded relative shifts reproduce `+0.688% → +6.333% → +8.057%` for `x1_x1` and `−0.483% → −0.051% → −0.070%` for `x0_x1`.

## Gate 3 — Constrained Gaussian transfer

**Scoped clear for open three-slice Gaussian composition.**

The negative-mode contour produces the correct positive spatial Schur contribution. Both crossing-decoupling norms vanish. Sequential and joint composition agree at ε = 0.001 to `1.4885786624308243e-32` in the exponent, `1.052763239442945e-29` in log normalization, and `7.923260617096243e-31` in the sourced quadratic term.

The determinant accounting is now correctly separated.

| Normalization ratio, ε = 0.002 over 0.004 | Saved value |
|---|---:|
| Single-slab negative multipliers | `4.0011352490878895` |
| Two-slab negative multipliers alone | `16.00908328149361` |
| Middle slice | `7.9979422174661` |
| Complete two-slab normalization | `128.01242570275068` |

The small difference between the product of the middle and negative-multiplier factors and the complete normalization is consistent with the retained positive-mode determinants.

The measured slopes `4.000600294357843`, `5.999457282263526`, and `-7.000153306192293` are finite-range estimates. The JSON scope note correctly limits the result to composition of float64 input blocks using forty-digit arithmetic. The header still overstates absolute normalization and exact scaling.

## Gate 4 — Controls and required correction

**Blocked on the convergence calibration.**

The repaired multiplier and determinant controls support their stated physical distinctions. However, `calib_bloch_x0x0_converges_O_eps_and_soft_overlaps` in [lines 1469–1474](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L1469) checks only whether two differences at a single curvature are below `5e-6`. A small constant remnant passes that test identically.

**Required correction:** Replace the asserted \(O(\epsilon)\) convergence with the observed small, persistent positive tangential response, or independently establish convergence through a curvature-dependent test that resolves the apparent intercept. Rename or revise the Gate 4 calibration accordingly.

The repaired Bloch construction, separated multiplier interventions, sampled subspace identifications, channel-dependent finite-tube response, and open Gaussian composition are supported within the qualifications above. The remaining blocker concerns the physical interpretation of the corrected time-time channel.

**VERDICT: BLOCKED**