# Round-2 physics audit — S21N

**The revised calculation establishes linear instability of the tested externally supported periodic systems under both fixed-load and \(C_{15}\)-constrained evolution. Two substantive interpretation issues remain, together with several reporting discrepancies.**

References below use [P — Python script](research/substructure_gates/tier1/s21n_curved_td_fan_periodic_bulk_and_clock.py), [J — results JSON](research/substructure_gates/tier1/results/s21n_curved_td_fan_periodic_bulk_and_clock.json), and [R1 — prior audit](research/substructure_gates/reviews/audit_tier1_sprint21n_physics.md).

I reviewed the equations and saved measurements against the inherited geometry at `1de787156`. The S21N artifacts are uncommitted. Automatic approval rejected my independent guarded flat-spectrum calculation with `approval request failed`. I did not bypass the resource guard.

## 1. H1 — Constraint and source interpretation

**Substantially resolved. One flat-control claim remains unsupported.**

The constrained construction is mathematically correct. For constant linear constraints, eliminating the multiplier through an orthonormal basis of \(\ker C_{15}^{T}\) gives precisely

\[
Q^T P(1/z)^T H P(z)Q.
\]

Both the 109-dimensional gravitational and 117-dimensional coupled implementations perform this reduction correctly. The latter leaves all eight matter amplitudes varied.

The bordered isolation, reciprocal residuals and constraint residuals provide convincing evidence for the reported roots.

| Preparation | Fixed-load root | Constrained root |
|---|---:|---:|
| Proper, \(\epsilon=0.004\) | 131.9755467940244 | 112.91103002779731 |
| Proper, \(\epsilon=0.002\) | 131.64510711282125 | 112.66651690143289 |
| Frozen, \(\epsilon=0.002\) | 30.688867731708342 | 105.98310596817146 |
| Proper, \(c_g=0.005\) | 13.90460619917964 | 13.904605469998447 |
| Proper, \(c_g=0.0025\) | 13.90659391938311 | 13.906592298696765 |
| Frozen, \(c_g=0.005\) | 13.904606498437268 | 13.904605637959481 |

**References:** P:1234–1339,1443–1453,1488–1557. J:532–647,664–782.

The revised qualifications concerning static flat-Ward orthogonality, \(J^Ts''(\lambda)\), and `fixed_load_J_probe_residue` resolve the source-conservation objection. The residue formula correctly differentiates both projection factors.

### H1-R2 — The flat constrained spectrum has not been established

**P:1146–1156,1370. J:466,501–522.**

The flat control evaluates singular values at exactly four multipliers,

\[
z=i,\quad -1,\quad 2,\quad112.67.
\]

It finds the expected 15 gauge nulls and a separated sixteenth singular value at those points.

This establishes the sampled nullities. It cannot establish **zero non-gauge growing modes** throughout the complex multiplier plane.

The inherited S20N positive-energy scan excludes zero spatial momentum (`s20n_lorentzian_transfer_and_mirror_fan.py:562–598`). The homogeneous sector of the new constrained pencil consequently requires separate justification.

**Required correction:** either establish stability of the regular gauge-quotiented flat pencil, including the residual homogeneous sector, or restrict the claim to the four sampled multipliers.

The curved instability result survives this qualification.

## 2. H2 — Assembled spacetime curvature

**The assembly defect is resolved. The physical identification remains too strong.**

P:432–438,520–524 correctly matches spatial hinges and implements

\[
\delta D_{\mathrm{spacetime}}
=\delta D_{\mathrm{lower}}+z^{-1}\delta D_{\mathrm{upper}}.
\]

Crossing hinges require no adjacent-slab contribution. The stationary backgrounds correctly use \(z=1\).

The flat displacement control is particularly persuasive (J:523–529).

| Diagnostic | Maximum |
|---|---:|
| One-sided lower spatial bending | 0.0016444649857403194 |
| Assembled crossing | 3.262608503251467e-16 |
| Assembled spatial | 9.118908900185937e-17 |

The proper fixed-load \(\epsilon=0.002\) mode now yields assembled crossing and spatial variations of `0.00024470368838621444` and `9.658421637240724e-05`. The corresponding \(\epsilon=0.004\) values approximately double. The constrained measurements exhibit similar scaling.

These results convincingly correct the original one-sided-curvature interpretation.

### H2-R2 — Flat displacement references are not established curved Lie derivatives

**P:614–622,1187–1196,1253–1258,1295–1299,1525–1546,1702–1703. J:466,539–647,669–782,830–831.**

`gauge_per(z)` constructs displacement vectors from the **flat reference embedding**. Evaluating the curved deficit Jacobian on those vectors gives a useful diagnostic,

\[
D'(s_\epsilon)V_{\mathrm{flat}}(z).
\]

It does not establish the curved-background Lie derivative.

Indeed, writing a candidate curved displacement as
\(V_\epsilon=V_0+\epsilon V_1+\cdots\) gives

\[
D'(s_\epsilon)V_\epsilon
=D'(s_\epsilon)V_0+\epsilon D'(s_0)V_1+O(\epsilon^2).
\]

The omitted term is generically of the same order as the measured signal.

Two additional limitations matter.

- The reference is a maximum over individual orthonormal basis columns, without matching the eigenvector's projected displacement.
- Curved reference values are computed only for the fixed-load G2 roots. The constrained G2 and both G3 pencils lack corresponding measurements.

The small distances to the flat gauge subspace and approximately linear deficit scaling strongly support a broken-diffeomorphism interpretation. They do not uniquely identify the instability mechanism or distinguish all source-induced lifting from intrinsic mesh instability.

**Required correction:** describe these as *near-flat-gauge growing modes consistent with broken-diffeomorphism or slice-wrinkling instabilities*. Replace “Lie shifts” with “curved deficit responses to flat-reference displacement vectors” unless a curved transformation law is independently established. Restrict the comparison to the preparations measured.

## 3. M1 — Reduced coupled elastic matter

**Resolved within the stated reduced-model scope.**

The endpoint matrices provide the missing positive-energy verification (P:1426–1437, J:655–661).

| Flat elastic diagnostic | Result |
|---|---:|
| Multipliers | 16 |
| Growing multipliers | 0 |
| Maximum radial error | 1.3766765505351941e-14 |
| \(\lambda_{\max}(M(1))\) | −2.1275663887414105 |
| \(\lambda_{\min}(M(-1))\) | 146.89455030631672 |

The quadratic energy in P:1435 is conserved by the stated recurrence, including a nonsymmetric forward coupling \(W\). Both endpoint inequalities establish strict positivity.

The six coupled pencil calculations support the instability conclusion. The revised scope correctly identifies the prescribed phases, external currents, reduced amplitudes and unresolved continuity with G2.

One qualification should be explicit. `frozen_cg_0.0050` freezes the **gravitational Fan clock**. The elastic inertia continues to use \(\sqrt{-s_{\rm clock}}\) in every preparation (P:578–586,1456–1464). This is a legitimate comparison, provided the frozen-clock label is understood accordingly.

## 4. G1, G4 and reporting

| Item | Assessment |
|---|---|
| G1 variational calculation and clamped determinant | Sound within the tested causal branch. The exact parity signs refer to the supplied binary matrices. |
| Absolute EH clock | Sound. The quoted small errors and principal \(\gamma_5\) range apply at \(k'=0.01\). |
| Radiation | Resolved. The revised verdict appropriately limits the result to prescribed dust overlap and conditional recoil and Gaussian estimates on sampled channels. |
| G4 | C2 now includes a genuine assembled-deficit cancellation control. C1 remains principally a comparison of existing measurements. C3 and C4 are appropriate. |

The three numerical discrepancies explicitly identified in R1 have been corrected. Several additional summary statements require adjustment.

- **P:23 versus J:89.** The flat minimum is `0.06299344270229484`, slightly below the stated lower bound `0.063`.
- **P:49 versus J:643.** The frozen constrained G2 singular-value contrast is `2099.1531785669617`, below the claimed \(10^4\).
- **P:49–51,1370 versus J:548–568.** At \(\epsilon=0.004\), gauge distances exceed \(9\times10^{-4}\) and assembled crossing variations exceed \(4.8\times10^{-4}\). The introductory ranges describe the smaller preparation.
- **P:61–63,1584 versus J:712,729.** The proper \(c_g=0.0025\) roots are `13.90659391938311` and `13.906592298696765`. The quoted `13.9046` describes the \(c_g=0.005\) preparations.
- **P:1699–1700 versus J:827–828.** The verdict strings omit negative exponent signs for the EH error and Gaussian suppression. Their intended magnitudes are \(10^{-5}\) and \(10^{-13}\), respectively.

## Final disposition

Retain the constrained and fixed-load instability calculations, corrected hinge assembly, flat elastic positive-energy result, narrowed matter interpretation, absolute EH normalization and conditional radiation conclusions.

The defensible overarching conclusion is that **the tested externally supported curved periodic TD Fan systems possess numerically isolated, predominantly flat-gauge-like growing modes under both fixed-load and persistent linear-constraint evolution**. Their geometric origin remains incompletely distinguished from external-support effects.

The outstanding revisions concern the unsupported complete flat-spectrum claim, the curved Lie-shift identification, and the numerical qualifications listed above. They do not overturn the demonstrated growing roots.

VERDICT: REJECTED / NEEDS REVISION