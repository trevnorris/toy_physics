# Probe 58H-2A — Blind adversarial audit

**Scope:** All five requested files, inspected read-only against repository HEAD `2a1321ac8`. The diagnostic script and its two outputs are currently untracked. Their recorded hashes agree with the inspected files.

I independently recomputed the statistical summaries and upstream comparisons from the archived measurements using read-only Python. I also tested the validator against deliberately corrupted documents held entirely in memory. No files were modified, and no simulation was rerun.

## 1. Mathematical correctness

| Component | Assessment |
|---|---|
| Analytic VR2 Hessian | **Pass.** Correct matrix derivatives, spectral weights, normalization and sector signs. |
| Straight-cover-edge phases | **Pass.** Correct winding convention, sinc integral and strain factors on affine, relaxed and reversed meshes. |
| 5D Lloyd integration | **Qualified pass.** Correct geometric formulas, with limitations in degeneracy handling and verification. |
| R1 minimal continuum | **Pass.** Correct proper-time factorization and strain dependence. The slope-four check is algebraically guaranteed. |
| R2 smooth VR2 continuum | **Pass.** Correct Wilson coefficient, momentum shifts, commutator contributions and spinor trace factors. |
| Statistical aggregation | **Pass.** Correct signed discrepancies, matched slopes, Walsh transform, paired differences, Student-t calculations and spinor shares. |
| Reversal | **Qualified pass.** Correct implementation of the stated preparation and estimators. Interpretation requires care. |
| Standalone validation | **Fail.** Demonstrable acceptance of materially inconsistent documents. |

### Hessian and gauge construction

The implementation correctly uses

\[
\frac{d^2}{df^2}\operatorname{Tr}\phi(X)
=\sum_i\phi'(\lambda_i)\widetilde X''_{ii}
+\sum_{ij}\phi'[\lambda_i,\lambda_j]
|\widetilde X'_{ij}|^2.
\]

Both K0 derivatives are correct, including their signs. The logarithmic divided difference is correctly \(-1/(\lambda_i\lambda_j)\).

With \(V_k=H_kU_Q\), the implemented identities

\[
\widetilde Q'=V_1^\dagger V_0+V_0^\dagger V_1,
\qquad
\widetilde Q''_{ii}
=2\operatorname{Re}(V_2^\dagger V_0)_{ii}
+2(V_1^\dagger V_1)_{ii}
\]

are exact. The Wilson second derivative includes the required \(2B_1^2\) term.

The gauge construction correctly applies \(e^{-s}\) to polarization 1 and \(e^{+s}\) to polarization 3. It uses actual covering-space edge displacements, preserving nonminimum-image contributions. The archived meshes contain between **437 and 1460** nonminimum-image faces.

### Lloyd geometry

The Householder basis, five-vertex determinant divided by \(4!\), convex-hull boundary coning, facet-centroid weighting, pyramid volume \(A\ell/10\), centroid factor \(5/6\), opposite-cell contribution and periodic reduction are mathematically correct.

The archived Lloyd trajectory agrees with upstream saved shift measurements to a maximum absolute difference of `2.7755575615628914e-16` across 96 comparisons.

## 2. Independent data reconciliation

| Check | Result |
|---|---:|
| Saved mesh records inspected | 584 |
| Twist records inspected | 4,672 |
| Regulator-specific records | 9,344 |
| Signed \(E_j\) values independently checked | 28,032 |
| Matched pooled slopes checked | 468 |
| Walsh coefficients checked | 3,744 |
| Paired comparison configurations checked | 648 |
| Upstream amplitude comparisons | 1,920 |
| NaN, Inf or duplicate JSON keys | 0 |
| Unexpected null values | 0 |
| Stdout reproduction | Exact match |

All archived sector amplitudes satisfy \(Z_{\rm tot}=Z_{\rm bos}+Z_{\rm ferm}\) exactly. All independently reconstructed signed \(E_j\) values agree exactly.

The maximum independent matched-slope discrepancy was `1.4210854715202004e-14`. The maximum Walsh coefficient discrepancy was `1.474514954580286e-17`.

### Key results reproduced

K0_fixed, eight-sign design, \(s=0.050\).

| History | Matched slope |
|---|---:|
| Raw | 4.013794500213536 |
| Frozen 32 | 5.206271079739581 |
| Fresh box 32 | 4.119625634691045 |
| Aged frozen 32+16 | 5.281671276602535 |
| Rearranged 32+16 | 4.6812432517713685 |

| Paired slope difference | Mean | 95% Student-t CI |
|---|---:|---:|
| Frozen − raw | +1.193153 | [+1.080696, +1.305610] |
| Fresh − raw | +0.106568 | [−0.051654, +0.264790] |
| Fresh − frozen | −1.086585 | [−1.231978, −0.941192] |
| Rearranged − aged, \(k=16\) | −0.600694 | [−0.663734, −0.537653] |

The paired comparisons correctly use within-seed differences. Their means consequently differ slightly from differences between pooled matched slopes.

### Seed-group consistency

| Paired difference | Archived 4 | Fresh 4 |
|---|---:|---:|
| Frozen − raw | +1.132799 | +1.253507 |
| Fresh − raw | +0.116537 | +0.096599 |
| Fresh − frozen | −1.016261 | −1.156909 |
| Rearranged − aged, \(k=16\) | −0.593980 | −0.607407 |

The principal eight-sign effects replicate directionally across both groups. AP5 is less stable. Its fresh-minus-frozen effect changes sign between groups, with both confidence intervals containing zero.

## 3. Controls and provenance

The analytic-versus-FD, pure-gauge, broken-midpoint and evenness controls genuinely invoke the mesh and operator implementations. Their archived case extrema reconcile with their summaries.

| Control | Archived value |
|---|---:|
| Analytic versus FD maximum | `4.457259214496467e-12` |
| FD step-halving maximum relative difference | `2.671799425298446e-08` |
| Pure-gauge analytic maximum | `4.336808689942018e-17` |
| Pure-gauge FD maximum | `2.4729446885313816e-12` |
| Broken-midpoint minimum | `4.575799137262255e-06` |
| Broken/pure separation | `1850344.311574435` |
| Evenness maximum | `5.551115123125783e-17` |

Independent upstream reconciliation reproduced both reported maxima exactly.

- Raw — `5.785293251403534e-12`
- Frozen 32 — `4.873831373208848e-12`

The engine SHA-256, upstream canonical payload SHA-256, current script SHA-256 and current canonical payload SHA-256 all match.

## 4. Adversarial validator tests

All mutations below were performed in memory.

| Test | Validator result |
|---|---|
| Original document | Accepted |
| Remove case identities, strains and twists from control lists | **Accepted** |
| Duplicate one evenness case eight times | **Accepted** |
| Remove script hash and selected raw sector measurements, falsify geometry and seed-group metadata, alter continuum slope | **Accepted** |
| Change an archived raw total amplitude and regenerate the summary and digest while retaining stale \(E\) and upstream parity | **Accepted** |

The final mutation changed the reported raw matched slope from `4.013794500213536` to **`19.342820954760587`**. Validation returned `(True, [])`.

This is a substantive validation failure. I found no corresponding inconsistency in the supplied original data.

---

VERDICT: UNRESOLVED

1. **[HIGH] Standalone validation accepts physically inconsistent results.** Diagnostic lines 2095–2290. The validator trusts stored \(E\), sector relationships, upstream parity and numerous continuum fields. Summary regeneration cannot establish those underlying identities. The demonstrated amplitude mutation defeats validation.

2. **[HIGH] The zero-strain fresh-box identity is circular as an end-to-end control.** Lines 1392–1422. Only one seed receives a live one-step comparison. All eight seeds reuse `frz_0_rec` directly for `fresh_box_32`. The remaining seven identity errors default to zero. The identity is mathematically expected, but independent 32-step preparation and optical equivalence have not been demonstrated.

3. **[MEDIUM] Control coverage can be fabricated or omitted.** Lines 1167–1318 and 2178–2209. Case identities and uniqueness are unchecked. Calling `run_expanded_controls({})` returns `passed=True`, although its infinite sentinel values would subsequently prevent canonical serialization. The actual archive contains ten distinct analytic/gauge cases and eight evenness cases.

4. **[MEDIUM] Lloyd verification has blind spots.** Lines 680–746. The fallback recomputes the hull discrepancy without enforcing the threshold afterward. The bisector residual is largely guaranteed by centroid reconstruction. Non-simple vertices are rejected rather than resolved. The archive reports 22 fallback facets, with maximum recorded post-fallback discrepancy `3.287628866812318e-12`. No numerical failure is evident in the saved results.

5. **[MEDIUM] Periodic face-flip counts can include coordinate rewrapping.** Lines 824–854. Comparing raw winding labels across moving meshes can classify persistent physical adjacencies as removed and added when sites cross periodic boundaries. The optical calculations remain unaffected. The `flips_vs_s0` reference also varies between histories.

6. **[MEDIUM] Several continuum checks have limited independence.** Lines 213–245 and 494–615. R1 produces slope four algebraically. R2 independently checks four fiber/polarization cases, while cutoff convergence is checked at one AP5 strain. The formulas pass inspection, but these controls do not independently certify the entire continuum table.

7. **[LOW] Reversal and spinor-share interpretations require qualification.** The reversal estimator is one-sided and retains intrinsic anisotropy. Fresh-box comparisons also differ in total Lloyd age. The reported `113.6%` spinor share is arithmetically valid for signed contributions, though its total discrepancy denominator has a confidence interval containing zero.

8. **[NOTE] The principal numerical result survives independent reconciliation.** The equal-age rearrangement effect, its predominantly spinor contribution, and its consistency across seed groups are supported by the supplied measurements. The unresolved verdict concerns validation and control independence. I found no mathematical sign error or archived numerical contradiction overturning that result.