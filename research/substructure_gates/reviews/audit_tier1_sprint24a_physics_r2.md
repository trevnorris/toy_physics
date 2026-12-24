# S24A blind Round 2 physics audit

**Both mandatory physics gates still require revision.** All 19 programmed checks pass, but the saved results contradict several physical conclusions in the revised ledger.

I inspected only the five authorized files. No simulations were run, files modified or git history inspected.

Citation abbreviations refer to the authorized S24A Python source (**P**), saved JSON (**J**), S23A and S21A sources (**S23**, **S21**), and Round 1 audit (**R1**).

## 1. Round 1 finding reconciliation

| Finding | Disposition | Evidence |
|---|---|---|
| C1 | Substantially resolved, with residual qualification | Shared smoothed table and matched endpoint jumps. P:1427–1456,1798–1808,1862–1864,2075–2083 |
| C2 | Resolved | Correct short-path tension in all three rows. P:2073,2097–2099, J:1003–1017,1225–1323 |
| C3 | Partially resolved | Arithmetic corrected and universal trilemma withdrawn. Cancellation reference needs clarification. P:996–1045,1134–1142 |
| H1 | Partially resolved | Pressure arithmetic correct, operator mismatch remains. P:1486–1504,1871–1905,2125–2127 |
| H2 | Partially resolved | Convergence and breathing checks implemented. Negative translation modes remain. J:405–406,768–805 |
| H3 | Substantially resolved | Matched photon excursion and declared regulator differences. P:1908–1916,2223–2224 |
| H4 | Resolved within proxy scope | Phenomenological overlap explicitly distinguished from MC action. P:1615–1641,2225–2228 |
| H5 | Resolved in ledger | Finite-torus winding-sector limitation acknowledged. P:2233–2235 |
| H6 | **Unresolved** | Registry ledger contradicts current measurements. J:7,1159–1290 |
| H7 | Partially resolved | Kinetic bracket and heuristic TI acknowledged. Equilibration still overstated. P:1272–1275,2235–2237 |
| M1 | Resolved | External-formula reproduction appropriately qualified. J:10–11 |
| M2 | Resolved within response-fit scope | Single-pole, selection and covariance assumptions declared. P:1150–1176,2218–2219 |
| M3 | Partially resolved | Harmonic-fit limitations acknowledged, numerical significance misstated. J:941–970 |
| M4 | **Unresolved** | Midpoint cancellation correct, nonnegative remainder claim false. P:1582–1585,2225–2226 |
| M5 | Partially resolved | Shifted-trial residuals and site convergence saved. Survivor remains outside PASS. P:1072–1079,2135–2167 |
| M6 | Resolved within stated slicing scope | Isotropic helicity and prefactor-only rescaling appropriately limited. P:1025–1028,2231–2241 |
| LOW 1 | Partially resolved | Truncation disclosed, contradictory exactness comments remain. P:71–74,142–161 |
| LOW 2 | Substantially resolved | Full incremental arrays checked. Action error remains normalized by total action. P:403–440 |
| LOW 3 | Substantially resolved | Working precision identified. P:958–987, J:69–73 |
| LOW 4 | Resolved | Header accurately restricts G3 tension scan to β=0.35. P:16–20 |

## 2. Critical corrections verified

**C1.** All eight saved interface preparations satisfy the requested \(10^{-5}\) tolerance. The largest absolute stored discrepancy is `2.0933255129307327e-13` in G3 and `1.4530043834781736e-13` in G4. The shared table eliminates the original branch-functional inconsistency. J:315–393,973–1017.

**C2.** The three short-path rows correctly use `0.22298237697796544`, measured at \(b=3,\ 0.30\to0.60\). J:1015,1237,1270,1303.

**C3.** The corrected three-cube obstruction is `15.01546718976457`, agreeing with half of `30.030932935095056` to relative error `4.809820882270867e-08`. The quarter-spacing normalized one-cube ratio is `3.5398166180659735e-51`. The coupled moving-wall inertia remains explicitly open. J:63,89,110,136,146.

The inherited load, relay, stiffness normalization and S23A Hamiltonian are consistent with the authorized sources. S21:92–96,117–128, S23:669–734,753–837, P:59–64,778–828. S23:1510–1532 establishes a separate free-field chirality preparation and supplies no independent validation of the transferred heavy live-link targets.

## 3. Outstanding findings

### CRITICAL

No remaining CRITICAL defect in the corrected arithmetic, endpoint matching or programmed regression results. The following issues prevent physics clearance.

### HIGH

**H6 — The registry ledger reverses the observed stability result.** P:2242–2246, J:7,1159–1290.

| \(b=3,\ M_w=1.4\), overlap enabled | Saved \(D\) | Saved minimum \(\omega^2\) |
|---|---:|---:|
| Long bond | 9.723869968447577 | 0.11089665907020918 |
| Long site | 9.711183694895437 | −0.1668803940150213 |
| Short bond | 9.491040981327187 | −0.03918552182828121 |
| Short site | 9.440458895037706 | 0.036224916569001175 |

The ledger retains obsolete widths and identifies the short bond as the minimum. **The short site is the minimum and the short bond is a saddle.** The 34/35 matter-site and 238/239 conversion-node differences also prevent isolation of pure registry dependence.

**H2 — Breathing stability does not certify full stability.** P:1549–1563,1951–1956, J:408–839.

Nine of eighteen G3 rows have negative translation eigenvalues. They include the quarter-spacing \(M_w=1.8\) rows at \(2t_f=0.3992\) and `0.2`. Both `0.12` headline rows have positive translation and breathing eigenvalues. Restrict stability claims accordingly or gate both modes.

**H1/C1 — The shared bulk table does not establish identical spatial functionals.** P:1452–1456,1486–1504,1601–1613,1804–1808,2066–2077.

G3 subtracts the fermion chord on nodes and integrates the gauge chord through interpolated fields. G4 restores a site sum while TI subtracts a continuous profile integral. Its \(b=3\) interface uses \(L=4\), reused \(L=6\) bulk scans and an \(L=6\) sea. The pressure sums are correct, but one exact coexistence operator and registry-independent restoration have not been demonstrated.

**C3 — The one-cube cancellation requires its reference ensemble.** P:1001–1006,1030–1035,1139–1142.

Writing \(h=2uv/(u+v)\) and \(a=(u+v)/2\), the code correctly obtains

\[
S_{\rm pref}-\log\frac{Z(h)}{\sqrt{Z(u)Z(v)}}\simeq0.
\]

Relative to arithmetic averaging, however,

\[
S_{\rm pref}-\log\frac{Z(h)}{Z(a)}
\simeq-S_{\rm pref}.
\]

The cancellation holds against the geometric diagonal normalization. It cannot be identified with vanishing free-energy difference from arithmetic averaging. The exponentially small correction should also be qualified using the larger coupling when \(v>u\).

### MEDIUM

**M4 — The asserted nonnegative counterterm remainder is false.** P:1306–1315,1419–1424,1582–1585,2225–2226, J:6,922–938.

Direct evaluation of the supplied uniform closed-form expression at \(M_w=1.4,\ s=0.49\) gives a counterterm-corrected chord of approximately `−9.44254564e-6` per site. The midpoint cancels exactly. The claimed nonnegativity and the source's UV-log attribution remain unsupported.

**H7 — Ramp mixing is still called demonstrated equilibration.** P:1252–1257,1272–1275,2235–2237, J:253–266. The reduction from `0.12806396484375004` to `0.009671386718750008` establishes improved agreement in one observable. Equilibrium remains unverified. TI also averages hot and profile-conditioned starts, as shown at P:390–391,1777–1778,1792–1793.

**M3 — The significance statement is numerically stale.** P:2024–2029,2172, J:941–970. The gentle and short amplitude-to-reported-SE ratios are approximately `1.9313` and `1.1754`, respectively. The claim that both lie within approximately `1.2 sigma` is incorrect. Correlated faces further limit that interpretation.

**M5 — PASS remains a regression result.** P:1072–1079,2135–2167,2191–2193. The shifted trial and site checks are improved. G1 still omits explicit base-bond and saddle convergence checks, while the enumerated G4 survivor predicate remains independent of PASS.

### LOW

- **Residual exactness language.** P:71–74,977,1229,1239,1569–1572. Several comments retain claims superseded by the revised qualifications.
- **Identity normalization.** P:423–436. Full-array coverage is verified, but action discrepancy is still divided by total action.
- **Precision floor.** J:119–132. The identical `1.3800900124513449e-91` residual at the two finest spacings indicates working-precision saturation. Those values should be treated as unresolved numerical residuals.
- **G4 quenched scope.** P:1366–1388,2211–2228. Explicitly identify G4's free-link sea and externally selected mass alongside the existing G3 qualification.

## 4. Saved JSON reconciliation

I independently reconciled every programmed predicate, all 27 component sums, pressure sums, budget flags, G4 stability flags and the enumerated survivor predicate.

| Group | Checks reconciled | Rows above `0.738` |
|---|---:|---:|
| G1 | 5/5 | — |
| G2 | 5/5 | — |
| G3 | 4/4 | 13/18 |
| G4 | 5/5 | 4/9 |
| **Total** | **19/19** | **17/27** |

The saved survivor predicate correctly evaluates to `false`. J:138–145,261–268,913–919,1325–1335.

## 5. Mandatory physics gates

**Bare-parameter consistency — FAIL.** The corrected path matching, additive totals, pressure arithmetic and explicit proxy qualifications support a useful diagnostic screen. Spatial subtraction conventions, the false counterterm remainder claim and incomplete common-operator qualification prevent stronger clearance.

**Coordinate, slicing, gauge, topology and registry invariance — FAIL.** The gauge-invariant observables, isotropic helicity validation, finite-torus qualification and limited slicing control survive review. The incorrect registry ledger and unresolved spatial-measure differences prevent clearance.

The strongest surviving result is that the two converged, translation-positive and breathing-positive heavy-mass headline preparations exceed budget at `0.9117855205766214` and `0.8595101659511193`, respectively, within the stated quenched additive diagnostic. J:841–888. This establishes a branch-specific tension warning. A universal exclusion remains open.

VERDICT: REVISIONS REQUIRED