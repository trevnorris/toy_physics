# Round 2 physics audit — S7N-IR

**All actionable Round 1 computational corrections are implemented correctly.** I found no remaining demonstrated operator, sign, normalization, or numerical arithmetic bug. Several physical interpretation and convergence limitations remain.

I inspected the revised [script](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py), [rerun JSON](research/substructure_gates/results/s7n_neutral_first_order_ir_density.json), and [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint7n_physics.md). I independently checked the analytic conventions and saved-data arithmetic across all 28 parameter rows without replaying the eigensolver calculation.

## 1. Matched-twist 5D comparison — PASS

[Lines 701–706 and 776–783](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py#L776) correctly use the same proper box, amplitude, parameter pairs and two twists at both resolutions. Neither twist admits the fully periodic scalar zero mode.

The fresh JSON confirms the following P1 responses, rounded for readability.

| \(a\) | \(m_s\) | \(N\) | TT+ | TT× | CONF |
|---:|---:|---:|---:|---:|---:|
| 0.30 | 0.40 | 144 | −0.00029072 | +0.00038335 | +0.00268701 |
| 0.30 | 0.40 | 288 | +0.00055502 | +0.00118208 | +0.00348967 |
| 0.60 | 1.20 | 144 | −0.00001909 | +0.00013850 | +0.00067720 |
| 0.60 | 1.20 | 288 | +0.00014074 | +0.00029291 | +0.00094441 |

**Both requested TT+ sign reversals are verified.** An important qualification emerges from the corrected comparison. TT× and CONF are already positive at \(N=144\). Even the arithmetic mean of the two sampled TT polarizations is positive at both resolutions. A polarization-independent TT reversal would therefore overstate the evidence.

Remaining limitations are substantive.

- The two resolutions use different mesh preparations and one realization each. Refinement causality remains unresolved.
- At \(N=288\), \(q\ell=2.024423503469773\). The largest fixed-box P1 TT+/continuum ratio remains \(0.060313310105695364\).
- The elongated \(L_0=10\) preparation retains negative P1 CONF at all four parameter pairs, including \(-6.910954376981184\times10^{-5}\) at \(q/m_s=0.5235987755982989\).
- At 4D \(N=320,\ a=0.90,\ m_s=0.80\), TT+ remains \(0.0021750503150975735\) versus TT× \(0.0028363509632906535\). Polarization universality remains open.

## 2. Density derivative and spectral positivity — PASS

The implemented derivatives of \(f(z)=4K_0(2a\sqrt z)\) and the uniform-dilation derivative are correct. [Line 588](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py#L588) now computes the appropriate ensemble quantity,

\[
\frac{d}{d\sigma}\log\langle M_R\rangle
=\frac{\langle M_R'\rangle}{\langle M_R\rangle}.
\]

The unweighted diagnostic is separately preserved. All 28 saved integration-by-parts predictions agree with the corrected weighted derivative and dimension-dependent slope.

The physical identification remains conditional. At the finest 4D preparation above, the corrected prediction is \(2.143311677701031\), versus measured P1 CONF/TT+ \(0.6087604295371193\). The explicit curvature-insertion susceptibility still fails to quantitatively explain the P1 response.

All three [spectral functions](research/substructure_gates/tier1/s7n_neutral_first_order_ir_density.py#L115) reject nonpositive arguments without flooring. The checks do not explicitly reject NaN or positive infinity, a minor robustness limitation with no demonstrated effect on this rerun.

## 3. Half-amplitude convergence — PASS within tested scope

The [Gate 1 check](research/substructure_gates/results/s7n_neutral_first_order_ir_density.json#L26) uses the same \(N=144\) AP5 cube at \(a=0.30,\ m_s=0.40\).

| Observable | \(\epsilon=0.02\) | \(\epsilon=0.01\) | Absolute change |
|---|---:|---:|---:|
| P1 TT+ | −0.00031410785 | −0.00031386820 | \(2.39648\times10^{-7}\) |
| P1 CONF | +0.00245824364 | +0.00245903530 | \(7.91660\times10^{-7}\) |

Both signs are stable. The relative changes are approximately 0.076% and 0.032%, respectively.

This establishes useful local amplitude stability. It does not establish convergence order, transport-subdivision accuracy, or independent error bounds for the smallest Gate 2 responses.

## 4. Remaining physics and scope assessment

The Clifford contraction, spin transport convention, \(D^\dagger D\) assembly, curvature signs, Einstein extraction factors and regulated continuum coefficients remain mathematically consistent.

The script's introductory claims of a decisive continuum test and an exact density prediction are stronger than the evidence supports. Likewise, the intertwining check establishes representation consistency, and the nonzero DIFF residual establishes strong suppression with limited gauge coverage.

No independent two-mouth 0PN dynamical input follows.

**PHYSICS SCOPED CLEAR — revised finite-mesh Euclidean operators, analytic normalizations, matched-twist finite-preparation responses, weighted density diagnostic and tested Gate 1 amplitude stability only. Refinement causality, universal TT positivity, density-based explanation, full numerical convergence and continuum Einstein recovery remain unresolved.**