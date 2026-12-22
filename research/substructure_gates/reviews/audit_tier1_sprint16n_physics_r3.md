# Round 3 — Independent physics-only audit

**All three remaining Round 2 findings are resolved.** The revised script and regenerated JSON agree on the numerical results, physical eigenmode identification and Ward-identity coverage. I found no new physics or reporting errors within the requested scope.

| Round 2 finding | Round 3 assessment |
|---|---|
| Gate 3A — Full EH error range | Resolved |
| Gate 3A — Physical trace/TT identification | Resolved |
| Gate 4 — Ward-identity coverage | Resolved |

## 1. Gate 3A — Full EH error range

The eight passing \(\hat\kappa=0.50\) measurements give the following `rel_EH` values, rounded to six significant figures.

| Preparation | Planar | Mirror |
|---|---:|---:|
| Temporal | 8.09084e-7 | 7.96778e-7 |
| Static axial | 2.25163e-5 | 2.24289e-5 |
| Static diagonal | 3.16254e-5 | 3.15768e-5 |
| Oblique | 2.52076e-5 | 2.51456e-5 |

The exact recorded extrema are

\[
7.96778306962762\times10^{-7}
\leq \mathrm{rel\_EH}\leq
3.1625394149682954\times10^{-5}.
\]

The revised range `7.97e-7 [temporal] to 3.16e-5 [static diagonal]` is correctly rounded and covers all eight preparations.

**Evidence:** Script lines 1813–1816. JSON line 9 and lines 951–1287, excluding the planar pure-Regge control.

## 2. Gate 3A — Physical transverse-trace eigenmode

The revised identification is mathematically correct.

In five Euclidean dimensions, the transverse projector \(P=I-\hat q\hat q^T\) has rank four and Frobenius norm two. Consequently, \(P/2\) is the correctly normalized transverse trace tensor.

The script uses an orthonormal symmetric-tensor basis, projects this tensor into the ten-dimensional conserved subspace and selects the Hermitian eigenvector maximizing

\[
\left|u_i^\dagger t_{\mathrm{cons}}\right|^2.
\]

The complex conjugation, normalization and exclusion of the selected eigenvalue from the remaining nine are correct. `trace_overlap` records the squared overlap.

The planar \(\hat\kappa=0\) control now reports

| Diagnostic | Recorded value |
|---|---:|
| `trace_eig` | 23.273119885545867 |
| `trace_overlap` | 0.9999999999999307 |
| `tt9_min` | 0.999990950157076 |
| `tt9_max` | 0.9999972452845165 |
| `gamma_5` | 0.3145063672194764 |

The static response independently supports this assignment through \(h_{00}+3h_\perp\simeq 0.04297\), consistent with the reciprocal of the large positive trace eigenvalue.

All eight passing \(\hat\kappa=0.50\) preparations retain their approximately \(-3\) trace eigenvalue, with squared trace overlaps of at least `0.999999999983634`.

**Evidence:** Script lines 91–100 and 1403–1452. JSON lines 1098–1138 and the eight passing response records.

## 3. Gate 4 — Ward-identity coverage

The revised coverage matches the implemented calculation.

| Source | Residuals |
|---|---:|
| Gate 1B — Four geometries × two couplings | 8 |
| Gate 2 — Momentum scan | 8 |
| Gate 2 — Amplitude sweep | 4 |
| **Total** | **20** |

The recorded maximum is `4.18265523523994e-14`, below the stipulated `1e-11` threshold.

The expression `full.sum(0) @ V` evaluates the transfer kernel at zero temporal Bloch phase. The subsequent Fourier quadrature does not extend that Ward check to other temporal phases.

The revised header and JSON identifier `bloch_diffeo_ward_identity_g1b_g2_zero_temporal_phase` accurately delimit the coverage. The count represents 20 preparation records, including repeated parameter choices across the scans.

**Evidence:** Script lines 51–52, 689–707, 1608–1614 and 1649–1653. JSON lines 1483–1487.

## Disposition

All three requested corrections are supported by the implementation and saved measurements. No further revisions are required within this audit’s scope.

Read-only review completed against the three supplied files. No computations rerun, files modified or commits created.

**VERDICT: SCOPED CLEAR — All three outstanding Round 2 physics/reporting items are resolved in the revised Sprint 16N script and regenerated JSON. Clearance covers the Gate 3A EH error range, physical trace/TT eigenmode identification and Gate 4 zero-temporal-phase Ward coverage.**