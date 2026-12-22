# Tier-1 Sprint 18N — R3 blind physics re-review

**The R2 blocker is resolved.** The corrected `x0_x0` interpretation is supported by the freshly saved measurements. All four gates pass within the qualifications below.

I reviewed the [updated implementation](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py), [guarded output](research/substructure_gates/tier1/results/s18n_finite_freq_constrained_transfer_and_matter.json), and [R2 findings](research/substructure_gates/reviews/audit_tier1_sprint18n_physics_r2.md). Repository HEAD is `b224671e3`. Both S18N artifacts remain uncommitted. The S16N mesh matches `f44b88065`.

I independently checked the mathematics and recomputed diagnostics from the saved measurements, without another solver execution.

## Gate 1 — Companion calculations

**Scoped clear.** No substantive regression.

- The Schläfli cancellation and fan Hessian construction remain consistent. Maximum directional discrepancy is `8.364011577505423e-14`.
- The curved slide approaches the flat-manifold prediction `0.006963555738374594`.
- Static soft plus hard compliance agrees with Gate 2’s zero-frequency `x1_x1` exchange within `8e-13` across all three positive curvatures.
- The corrected mirror description is accurate. Corrugation affects the adjacent layer, leaving the mirror flat. At shift −0.02, the minimum reflection-positivity eigenvalues are `-0.0025546419985831618` and `-0.002596853285557756` for amplitudes 0 and 0.05 respectively.
- The multiplier split remains supported at sampled nonzero frequencies. Both weak singular values are numerically zero at \(q=0\).

## Gate 2 — Finite-frequency matter exchange

### 2A. Bloch compatibility and Ward conservation — cleared

The corrected plane-wave time leg satisfies the required Bloch transformation. The inverse edge phase in the stress assembly is consistent with the Hessian convention.

Across all 80 saved preparations, the maximum flat stress Ward residual is `3.4632362926483714e-14`, and the maximum scalar EOM residual is `6.929630656536746e-14`.

### 2B. Corrected `x0_x0` interpretation — scoped clear

The signed spectral decomposition reproduces the saved full-minus-flat exchange within `2e-17` across all preparations.

For `x0_x0`, the hard correction decreases monotonically through the three positive-curvature samples. The positive tangential contribution remains resolved.

| \(q\) | Hard correction reduction, 0.004 → 0.001 | Tangent at ε = 0.001 | Full minus flat at ε = 0.001 |
|---|---:|---:|---:|
| 0 | 17.21× | +1.080e−6 | +1.047e−6 |
| 0.83 | 17.19× | +1.042e−6 | +1.011e−6 |
| π | 16.36× | +5.341e−7 | +5.238e−7 |

Values are rounded. Each tangential contribution exceeds its corresponding Schur reconstruction discrepancy by more than 4,600 times at ε = 0.001.

The lapse contribution is numerically zero at \(q=0\), reaching `-6.585946773304065e-22` at ε = 0.001. It remains small but nonzero at finite frequency.

**One qualification remains concerning curvature reversal.** The tangential response is approximately even in ε.

| \(q\) | Tangent at +0.002 | Tangent at −0.002 | Difference relative to pair mean |
|---|---:|---:|---:|
| 0 | 1.074934e−6 | 1.094865e−6 | 1.84% |
| 0.83 | 1.036563e−6 | 1.056418e−6 | 1.90% |
| π | 5.307278e−7 | 5.441598e−7 | 2.50% |

The data support a persistent, predominantly curvature-even positive remnant. Exact parity and a nonzero asymptotic intercept remain unestablished. The revised implementation's \(O(1)\) characterization is acceptable as a finite-range scaling interpretation.

### 2C. Separated multiplier controls — cleared

The Schur reduction correctly distinguishes removal of weak couplings from removal of the corresponding source sector.

In exact arithmetic,

\[
E_{\rm drop}-E_{\rm zero}
=\|(I-P_b)j_n\|^2.
\]

At ε = 0.001 and \(q=0\), the `x0_x1` full-minus-modified shifts are `-2.7732954821502176e-12` for coupling-only deletion and `-0.0003056512621420898` for full-sector deletion.

The distinction is physically and numerically supported.

### 2D. Subspace identification and width dependence — scoped clear

The corrected overlap bounds hold across the saved measurements.

| Geometry | Minimum negative/lapse overlap | Minimum positive/tangent overlap |
|---|---:|---:|
| One column | 99.9019% | 99.9564% |
| Two columns | 99.6317% | 99.9391% |
| Square `(1,2)` | 99.4120% | 99.8970% |

These are mean squared subspace overlaps. The channel-dependent width response remains supported for the sampled finite clamped tubes. Only `x1_x1` and `x0_x1` include \(q=0.20\), on one column.

## Gate 3 — Constrained Gaussian transfer

**Scoped clear for open three-slice Gaussian composition.**

The negative-mode contour gives the correct positive spatial Schur contribution. Both crossing-decoupling norms vanish, and the saved spatial and middle-slice minimum eigenvalues are positive.

At ε = 0.001, sequential and joint elimination agree to:

| Diagnostic | Saved discrepancy |
|---|---:|
| Relative exponent matrix | `1.4885786624308243e-32` |
| Absolute log-normalization difference | `1.052763239442945e-29` |
| Relative sourced quadratic | `7.923260617096243e-31` |

Independent recomputation from the saved logarithms reproduces all three finite-range slopes.

| Quantity | Exponent |
|---|---:|
| Single-slab negative determinant | `4.000600294357843` |
| Middle-slice determinant | `5.999457282263526` |
| Complete two-slab normalization | `-7.000153306192293` |

The revised header appropriately distinguishes forty-digit algebraic composition from the accuracy of the float64 input blocks. This distinction matters given the middle-slice condition number of `100842952416856.23`.

Absolute contour normalization, periodic closure, the general sourced boundary kernel, and a nonperturbative measure remain outside the verified scope.

## Gate 4 — Calibration and adverse controls

**Scoped clear.** All nine checks agree with the saved measurements.

The replacement calibration `calib_bloch_x0x0_hard_shrinks_with_small_tangential_remnant_and_overlaps` addresses the R2 blocker through curvature-dependent hard-sector reduction, positive tangential thresholds, a static lapse bound, and soft-subspace identification.

The calibration itself does not enforce matched-curvature parity or establish an asymptotic limit. The independent comparisons above supply the additional finite-range evidence.

The separated determinant controls reproduce the single-slab negative, middle-slice and complete two-slab normalization ratios of `4.0011352490878895`, `7.9979422174661`, and `128.01242570275068` respectively.

## Final disposition

No remaining blocking physics or numerical issue was identified within the stated finite-model scope. The three header corrections are supported. The R2 convergence objection is closed.

The clearance covers the sampled finite clamped Regge–fan Weyl tubes, boundary-driven finite-element scalar channels, observed exchange decomposition, and open one-column Gaussian composition. Continuum universality, exact curvature parity, asymptotic remnant values and absolute transfer normalization remain open.

The workspace rejected write approval, so this report is delivered inline without a repository commit.

VERDICT: SCOPED CLEAR