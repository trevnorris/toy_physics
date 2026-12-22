# Blind physics review — Tier-1 Sprint 18N

**The finite-lattice exchange signal is credible, and the Gaussian composition algebra is sound. Two concrete defects prevent clearance of the submitted four-channel interpretation and multiplier control.**

Reviewed the [implementation](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py) and [saved measurements](research/substructure_gates/tier1/results/s18n_finite_freq_constrained_transfer_and_matter.json) against the S16N mesh (`f44b88065`) and S17N results (`b224671e3`). Both S18N artifacts are uncommitted. Automatic approval review rejected my supplementary guarded numerical check with `approval request failed`. This assessment therefore rests on independent mathematical inspection and analysis of the saved measurements, without a fresh solver execution.

## Gate 1 — Companion calculations

**Scoped clear.**

- The Regge Hessian correctly uses the Schläfli cancellation. The dihedral Jacobian, Fan pullback, and second-derivative terms are consistent. Maximum directional error is `8.364011577505423e-14`, covering five directions on 400 columns.
- The strip and square saddles have small residuals and raw Hessian asymmetries. Their reported spatial singular values support the claimed finite-geometry trend.
- Select correctly eliminates the first-order hard response before projecting the second-order force onto the flat manifold. Predicted slide `0.006963555738374594` agrees with the curved sequence approaching `0.006981182829537191` at ε = 0.001.
- The static scalar Schur Hessian and coupled compliance formulas are correct. **The header's `8.95e-4` soft compliance is incorrect.** The saved value at ε = 0.001 is `5.493928272969309e-05`.
- The central-link construction and ray cancellation coefficient `0.8276239748766937` are consistent. The normalized mirror Gram determinant is \(1-\exp(2c\sum_h V_h\Delta\psi_h^2)<0\). Both preparations establish the shared-square RP obstruction. The corrugation affects the adjacent layer, while the mirror plane itself remains flat.
- The multiplier split is supported at sampled nonzero frequencies. At \(q=0\), the two weak singular values vanish to numerical precision.

## Gate 2 — Finite-frequency matter exchange

**Blocked as submitted.**

**1. The second time-coordinate scalar violates Bloch compatibility.**  
[Lines 530–538](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L530) multiply the unreduced physical time coordinate by the cell phase. Under period translation \(P\), this gives

\[
b_1(v+P)=z[b_1(v)+\sqrt2]
\]

for a representative boundary vertex, whereas the interior unknown obeys homogeneous Bloch translation. The resulting seam mismatch invalidates the stated conforming `x0_x0` preparation. The static first leg uses a different, legitimate affine-plus-periodic construction.

The Ward residual is measured directly, without hidden projection or subtraction. Its maxima are `7.107355789931008e-15` and `1.0947980041219933e-14`. These excellent residuals alone cannot certify scalar continuity.

**2. The multiplier deletion control changes the source.**  
[Lines 1069–1073](research/substructure_gates/tier1/s18n_finite_freq_constrained_transfer_and_matter.py#L1069) project out the weak multiplier source and remove its Gaussian constant contribution. At \(q=0\), the weak singular values are already approximately \(10^{-12}\), yet the reported exchange changes by `-0.0003056512621420898`. This directly demonstrates that the control does not isolate singular-value deletion.

**3. The spectral decomposition is algebraically valid, with limited physical identification.** The full inverse and crossing Schur reconstructions agree within `6.77314939065421e-08`. Mode signs and ordering establish inertia. Lapse and tangential identification requires eigenvector overlaps. By inertia, at least \(2n_c\) negative directions also remain in the hard sector.

The surviving `x0_x1` sign reversal is convincing for this discretized boundary problem. Width growth is channel-dependent.

| Geometry | `x1_x1` relative shift | `x0_x1` relative shift |
|---|---:|---:|
| 1-column | +0.688% | −0.483% |
| 2-column | +6.333% | −0.051% |
| `sq_12` | +8.057% | −0.070% |

Rounded values at ε = 0.002, \(q=0\). Neither universal growth nor independence from boundary clamping or lattice refinement is established. The advertised finite-frequency metric-contact compliance is also absent from the returned calculations.

## Gate 3 — Constrained transfer

**Scoped clear for the open Gaussian composition identity.**

The half-diagonal allocation is consistent with reflection-symmetric slab assembly. Both crossing-decoupling norms are zero. The imaginary negative-mode contour gives the correct positive spatial Schur contribution.

At ε = 0.001, sequential versus joint discrepancies are `1.4885786624308243e-32` for the exponent, `1.052763239442945e-29` for log normalization, and `7.923260617096243e-31` for the sourced quadratic term.

The measured slopes are `4.000600294357843`, `5.999457282263526`, and `-7.000153306192293`. These are finite-range estimates. Forty-digit arithmetic verifies composition of float64 inputs. Absolute contour normalization, the full source-dependent boundary kernel, and a nonperturbative measure remain unverified.

## Gate 4 — Controls and scope

The Hessian, Select, sampled Ward, composition and RP checks are supported. The multiplier control requires correction. The determinant control conflates the single-slab multiplier ratio `4.0011352490878895` with the two-slab **total** normalization ratio `128.01242570275068`. Frequency and channel coverage is incomplete, particularly for wider geometries.

**Required corrections:** repair the `x0_x0` boundary construction, separate coupling deletion from source deletion, and narrow the physical claims to the demonstrated finite-lattice preparations.

**VERDICT: BLOCKED** — The submitted four-channel matter interpretation and multiplier sensitivity claim require correction. Gate 1 and the open Gaussian composition identity are scoped clear subject to the qualifications above.