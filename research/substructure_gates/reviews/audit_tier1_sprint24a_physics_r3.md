# S24A — Blind Round 3 physics audit

**Both mandatory physics gates pass within the strictly limited diagnostic-screen scope.** All 19 programmed checks reconcile with the saved JSON. No CRITICAL, HIGH or MEDIUM findings remain. Three LOW caveats concern documentation and future regression robustness.

I inspected only the six authorized files, performed independent arithmetic checks on the saved results and supplied formulas, and ran no simulations. No files were modified or git history inspected.

Citation abbreviations denote the authorized S24A Python source (**P**), saved JSON (**J**), and predecessor sources (**S23**, **S21**).

## 1. Round 2 finding reconciliation

| Finding | Disposition | Evidence |
|---|---|---|
| HIGH H6 | Resolved for saved results. Registry classifications and boundary differences correct. | P:1598–1603,2247–2254,2305–2310, J:1191–1322 |
| HIGH H2 | Resolved. Both headline rows explicitly gate translation and breathing stability. | P:1977–1984, J:416–418,871–920 |
| HIGH H1/C1 | Substantively resolved within diagnostic scope. Spatial measures and finite-volume mismatches disclosed. | P:1506–1528,1625–1637,2264–2276 |
| HIGH C3 | Resolved. Geometric and arithmetic reference ensembles distinguished correctly. | P:1041–1046,1154–1159, J:149 |
| MEDIUM M4 | Resolved. Midpoint cancellation, residual negativity and bare-theory modification acknowledged. | P:1591–1596,1627–1631,2279–2283 |
| MEDIUM H7 | Resolved. Improved mixing, kinetic brackets and heuristic TI appropriately qualified. | P:1269–1274,1760–1764,2290–2294 |
| MEDIUM M3 | Resolved. Dynamic amplitude/SE ratios and correlated-face limitations correct. | P:2202–2207, J:972–1004 |
| MEDIUM M5 | Resolved. G1 convergence gates added and survivor outcome explicitly separated from PASS. | P:1083–1093,2165–2175,2256–2263 |
| LOW 1 | Substantially resolved. Minor residual wording below. | P:71–74,142–161,1012–1014 |
| LOW 2 | Resolved. Absolute action and full-array errors supplement relative error. | P:403–446,1277–1284 |
| LOW 3 | Resolved. Numerical precision saturation explicitly identified. | P:1155–1157, J:123–134,149 |
| LOW 4 | Resolved. G4 quenched links and external mass targets explicitly declared. | P:1591–1596,2277–2284 |

## 2. Mandatory gate — Bare-parameter consistency

**PASS within diagnostic scope.**

- All eight interface preparations reproduce their fitted plateau jumps within `2.0933255129307327e-13`. All three short-path G4 rows use the correct `0.22298237697796544` interface contribution. J:326–404,1005–1056,1257–1356.
- G3's fixed `dz=1/12`, `L=6` sea, distinct gauge spacings, spatial quadrature and G4's mixed volumes are disclosed. The photon excursion matches `0.64`. P:1886–1942,2264–2284.
- Independent evaluation of the discrete uniform determinant confirms the corrected chord at \(M_w=1.4,\ s=0.49\) is approximately `−9.44254564e-6/site`. The counterterm cancels the midpoint exactly. The overlap contribution remains explicitly phenomenological. P:1443–1448,1606–1609,1627–1646.
- All 27 pressure sums, tension component sums and budget classifications reconcile. Maximum component-sum discrepancy is `2.220446049250313e-16`. The stored counterterm coefficient is correctly excluded as a separate energy contribution.
- Inherited load, relay and stiffness conventions agree with S21:92–96,117–128 and S23:669–734,753–837. S23:1510–1532 supplies a separate free-field preparation. Heavy live-link targets remain external assumptions.

## 3. Mandatory gate — Coordinate, slicing, gauge, topology and registry invariance

**PASS within diagnostic scope.**

The four \(b=3,\ M_w=1.4\) overlap-proxy registry classifications agree with the saved Hessian results.

| Path | Registry | \(D\) | Minimum \(\omega^2\) | Classification |
|---|---|---:|---:|---|
| Long | Bond | 9.723870 | +0.110897 | Minimum |
| Long | Site | 9.711184 | −0.166880 | Saddle |
| Short | Bond | 9.491041 | −0.039186 | Saddle |
| Short | Site | 9.440459 | +0.036225 | Minimum |

J:1191–1322. The 34/35 matter-site and 238/239 conversion-node differences correctly preclude an isolated registry comparison.

Both G3 headline preparations are converged and positive in both reported modes.

| \(a_z\) | Translation \(\omega^2\) | Breathing \(\omega^2\) | Total tension |
|---|---:|---:|---:|
| 1/2 | 0.00014041628140023862 | 0.0017649713593194402 | 0.9117855205766214 |
| 1/4 | 0.0008682505840848238 | 0.00246848484839316 | 0.8595101659511193 |

J:871–920. Nine of eighteen G3 rows retain negative translation modes, correctly disclosed.

Additional checks confirm the following.

- The one-cube geometric cancellation and arithmetic residual \(-S_{\rm pref}\) follow from the supplied Gaussian normalization. Coupled inertia remains open. P:1041–1046,1154–1159.
- Maximum finite-volume duality discrepancy is `0.0002951040369883126`. The winding-sector qualification is correct. J:168–187.
- The ramp improves the cold–hot gap from `0.12806396484375004` to `0.009671386718750008`. Equilibrium remains unverified. TI correctly identifies starts 1 and 3. P:390–391,1802–1806,1817–1821, J:264–270.
- Independently calculated gentle and short amplitude/SE ratios are `1.931295622892992` and `1.1753760305596817`. J:984–1003.
- Both C identity preparations pass all three tolerances. The largest relative action, absolute action and full-array errors are respectively `1.6587580734922998e-15`, `1.2066436738678021e-10` and `5.329070518200751e-15`. J:152–161.

## 4. Independent regression reconciliation

| Group | Verified | Rows over 0.738 |
|---|---:|---:|
| G1 | 5/5 | — |
| G2 | 5/5 | — |
| G3 | 4/4 | 13/18 |
| G4 | 5/5 | 4/9 |
| **Total** | **19/19** | **17/27** |

P:1075–1108,1276–1300,1959–1985,2177–2197. J:141–149,272–279,945–951,1357–1367.

The enumerated survivor predicate independently evaluates to `false`. The short-site minimum clears the tension budget but fails both stiffness limits.

## 5. Remaining LOW caveats

1. **Registry labels remain hardcoded.** Widths, eigenvalues and totals are dynamic, while the words “minimum” and “saddle” are literal strings. They agree with this JSON but could become stale after a future run. P:2305–2310.
2. **Interior interpolation wording is too strong.** TI uses linear interpolation of the shared table, while the wall chord uses cubic splines. Identical tabulation and matched endpoints are established. Exact pointwise interpolant identity is not. P:1451–1454,1476–1480,1830–1831,2266–2268.
3. **Residual exactness language.** The header and internal one-cube comment retain stronger cancellation wording and the older \(u\)-only exponential estimate. The final physics ledger correctly supplies the geometric reference and \(\max(u,v)\) qualification. P:7–9,1012–1014,1154–1159.

**Clearance scope:** The saved S24A diagnostic screen supports branch-specific tension warnings, registry-dependent stability observations and the absence of a survivor among the enumerated G4 preparations. Universal exclusion, equilibrium coexistence, coupled moving-wall inertia and exact registry-independent microscopic reconstruction remain open.

VERDICT: CLEARED