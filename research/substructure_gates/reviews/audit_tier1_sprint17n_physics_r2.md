# Tier-1 Sprint 17N — Round 2 independent physics audit

**All five substantive Round 1 corrections are implemented.** I found no regression invalidating the principal numerical results. Three qualifications remain concerning mathematical exactness, interpretation of the mass gap, and a discrepancy in the reported volume threshold.

I audited the [S17N script](research/substructure_gates/tier1/s17n_curved_interior_and_bounded_spike.py), [saved JSON](research/substructure_gates/tier1/results/s17n_curved_interior_and_bounded_spike.json), [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint17n_physics.md), and [S16N baseline](research/substructure_gates/tier1/s16n_linear_regge_fan_mirror_and_response.py) at commit `f44b88065`. Both S17N artifacts remain untracked. Automatic approval rejected the guarded independent numerical run, so my verification combines mathematical derivation, source inspection, and saved measurements.

## 1. Gate 3B — Packing and Newtonian response

**Pass, with scope qualification.** Lines 1151–1256 implement the correct physical Bloch covector, supercell normalization, integrated sinc interpolation, and full 15-dimensional response after gauge lifting. The zero-packing calibration discrepancy is exactly `0.0`.

| Observable | \(q=0.01\) | \(q=0.02\) |
|---|---:|---:|
| Unpacked \(\gamma_5\) | 0.5000000365 | 0.5000001538 |
| Critical packing \(\gamma_5\) | 0.1666630445 | 0.1666521772 |
| Unpacked physical \(h_{00}\) | 26666.652691 | 6666.652588 |
| Critical packing physical \(h_{00}\) | 0.51632795 | 0.51631046 |

The respective momentum ratios are `0.24999960306790653` and `0.9999661204442727`.

An independent analytic check supports the packed result. At zero momentum, uniform metric variations preserve flatness. Summing the quadratic edge-packing form over the 62 supercell edges gives, for the specified source and lattice orientation,

\[
h_{00}(0)=\frac{15}{64}\frac{2|\det B|}{c_2},
\qquad
\gamma_5(0)=\frac16.
\]

Both agree with the observed small-momentum response. This strongly supports loss of the massless Newtonian pole. Two static samples alone cannot establish a complete massive dispersion relation or Yukawa law.

The single-star versus periodic scope is correctly distinguished. **One numerical discrepancy remains:** line 65 quotes \(\lambda_{V,\mathrm{crit}}\sim7534\), whereas JSON line 678 reports `7517.150049370684`. The latter is the recorded calculation.

## 2. Gate 3A — Bounded-ray integration

**Pass.** Lines 998–1113 implement the requested tail splits, absolute-value cusp, fan-fold knot, graded endpoint panels, separate measures, and finite-difference coefficient label.

- Fold location is `-0.4914727861157106`.
- Maximum GL32–GL64 discrepancy is `7.605027718682322e-14`.
- The formerly saturated \(a=0.5,\beta_G=100\) mean is now `0.4998359225939218`.

The fold is numerically located by bounded minimization of \(1-\max|x|\). Calling its location *exact* exceeds the evidence. The reported quadrature agreement is compelling empirical convergence within the specified one-dimensional preparations.

## 3. Gate 3C — Nonlinear mirror Gram

**Pass.** Lines 1312–1355 produce nine distinct inversion-invariant middle states and correctly interpret the ambient displacement as a flatness control.

| Diagnostic | Saved result |
|---|---:|
| Cross-slab residual | `5.828670879282072e-15` |
| Gram discrepancy | `3.715230264320586e-13` |
| Minimum eigenvalue | `1.5077575312930968e-09` |
| Normal-shift flatness error | `1.819750115799715e-13` |

The finite-state Gram conclusion is supported. General nonlinear reflection positivity remains outside this benchmark.

## 4. Gate 1C — Spike enclosure

**Pass.** Lines 953–983 perform the comparisons inside `mpmath.iv` and export outward-rounded float64 endpoints,

\[
[-45.67504200259549,\,-45.675042002595475].
\]

The endpoint strings preserve high-precision decimal representations, although `str()` does not guarantee mathematically exact dyadic serialization. The outward float enclosure remains valid. The sampled barrier at \(t=0.30\) is correctly labeled and equals `0.006417544159938504`.

## 5. Gates 1A–1B, 2A–2C and 4

| Gate | Assessment | Decisive evidence |
|---|---|---|
| 1A | Pass | Bordered-versus-reduced minimum relative discrepancy `6.422398822076216e-05`. |
| 1B | Pass | Maximum direct inverse discrepancy `2.541292789428012e-11`. Negative normal stiffness remains distinguished from positive spatial reduction. |
| 2A | Pass | Dimensions \(50+2\). Coupling divided by \(\epsilon\) approaches `0.21929573663589644`. The zero-momentum exception is preserved. |
| 2B | Pass | Both stars populate all 122 edges. Symmetry-projected Newton updates, maximum raw asymmetry `5.2868634490796974e-14`, and positive spatial pencils at all three curvatures. |
| 2C | Pass | Both crossing slabs included. Maximum periodic pencil residual `9.238025569112873e-11`, backward residual `1.482587692565545e-13`, and direct inverse discrepancy `1.2178505746584507e-05`. |
| 4 | Pass | All eight controls succeed, including the four requested positive checks and the spike, Pure Sine and mismatched-mirror controls. |

The curved-tube evidence supports the sampled scaling and spatial-pole conclusions. The complete curved Hessian remains indefinite.

**Scope.** Clearance covers the supplied finite-lattice calculations, sampled curved tubes, bounded one-dimensional measures, single-star thresholds, quadratic-edge periodic response, and finite-state mirror Gram. Exact fold certification, a general packing no-go theorem, full massive dispersion, and unrestricted nonlinear reflection positivity remain unestablished.

VERDICT: SCOPED CLEAR