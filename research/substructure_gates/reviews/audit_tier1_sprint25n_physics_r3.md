# S25N / N2 — Round 3 final physics audit

**CRITICAL: 0 | HIGH: 0 | MEDIUM: 0 | LOW: 2**

**Both permanent audit gates pass within the stated N2 scope. All 24/24 implemented predicates independently reevaluate to true.**

All seven Round 2 findings are substantively resolved. Two minor discrepancies remain between the mathematical descriptions and executable implementation. Neither changes the saved numerical conclusions.

This was a blind, read-only audit of the three specified files. I did not inspect `_scratch/` or rerun the evolutions.

**References:** [P — Script](research/substructure_gates/tier1/s25n_4p1d_two_body_gh_infall.py) · [J — Saved JSON](research/substructure_gates/tier1/results/s25n_4p1d_two_body_gh_infall.json) · [R2 — Previous audit](research/substructure_gates/reviews/audit_tier1_sprint25n_physics_r2.md)

## 1. Round 2 disposition

| Finding | Disposition | Round 3 evidence |
|---|---|---|
| M1 — Unequal-mass interpretation | **Resolved** | P:45–50, 2451–2456, 2484–2488 · J:580–601. Reciprocal sharing and Newtonian normalization are explicitly distinguished from composition independence. |
| M2 — Late constraint convergence | **Resolved numerically** | P:2210–2232, 2262–2270 · J:357–388. Independent late maxima and terminal endpoint comparisons pass. Minor interval-label discrepancy below. |
| M3 — Production stencil verification | **Resolved** | P:955–1005, 1960–2031 · J:55–64. Compiled production stencil, GH and ADM routines are directly exercised. |
| L1 — Hardcoded preparation targets | **Resolved** | P:2114–2130, 2415–2422, 2451–2455 · J:580–600. Calculated `expected_share` and explicit initial separation `8.0` are used. |
| L2 — Dust regularity | **Resolved** | P:62, 1107, 1384, 2621. All relevant descriptions correctly identify \(C^5\) regularity. |
| L3 — Flat-control causal padding | **Resolved** | P:875–876, 1045–1053, 2512–2513 · J:720–724. Both controls specify `XI=30.0`, covering the full quadrature region. |
| L4 — Generic tidal normalization | **Resolved mathematically** | P:437–443, 1840–1843, 2728 · J:35–54. The correct determinant normalization is implemented in all three calculations. One stale comment remains. |

## 2. Remaining LOW findings

### L1. Terminal interval includes its lower endpoint

**P:2214–2228, 2299–2301 · J:373–388**

The terminal interval is named `terminal_interval_gt150`, but the executable mask uses `tau_v >= tau_lo`. Its literal domain is therefore \([150,\infty)\).

The saved terminal convergence ratios use final endpoint values. Independent recomputation also establishes convergence of the terminal maxima.

| Constraint | Late maximum ratio | Terminal endpoint ratio | Terminal maximum ratio |
|---|---:|---:|---:|
| GH \(C\) | 2.146819013375782 | 2.1851810741166338 | 2.1329614991333674 |
| ADM \(H\) | 2.9543996013131064 | 2.8940333774511933 | 2.955315307938911 |

All six ratios exceed `2.0`. The terminal maxima exceed their corresponding late-interval endpoint values, so a shared sample exactly at 150 cannot explain these maxima.

**Impact:** No numerical failure. The literal interval description and mask should agree.

### L2. Stale generic tidal-normalization comment

**P:1839–1843**

The comment still gives \(R_{0101}/(-g_{00}g_{11})\). The immediately following executable calculation correctly uses

\[
E=\frac{R_{0101}}{g_{01}^{2}-g_{00}g_{11}}.
\]

The compiled C implementation and independent dust diagnostic agree with this normalization.

**Impact:** Documentation only. The generic manufactured comparison is mathematically corrected.

## 3. Independent numerical and mathematical verification

### Compiled fourth-order verification

| Test | \(h=0.04\) error | \(h=0.02\) error | Ratio |
|---|---:|---:|---:|
| Q-ball production stencil | `2.763899308311224e-07` | `1.7284637165992933e-08` | `15.990496541918294` |
| Dust on-axis vacuum GH | `4.442554558947709e-08` | `2.779026224419834e-09` | `15.986011646490178` |

P:196–228, 989–993, 1309–1331, 1964–2020 · J:55–64.

The stretched-coordinate chain rule, including the second-derivative correction and tensor-product mixed derivative, is correct. Python supplies manufactured field samples to the compiled stencil. Both measured ratios support fourth-order convergence.

### Infall, normalization and scaling

Independent recomputation from saved measurements reproduces the following results to floating-point precision.

| Observable | Saved result |
|---|---:|
| Extrapolated \(I\) | `1.0014643780487684` |
| Extrapolated \(S\) | `1.0029999452276535` |
| Absolute 1PN intercept error | `2.5262196715614138e-05` |
| Absolute 1PN slope error | `0.00039093042421267654` |
| Finest long-run terminal \(A\) | `5.573719290892243` |
| Tidal-proxy exponent | `2.021346595559498` |
| Direct centroid exponent | `2.013210617390004` |
| Initial tidal exponent | `3.9933123935674133` |
| Unequal-mass extrapolated share | `0.3332131065820336` |
| Unequal-mass relative normalization | `0.9977972678619628` |

P:1507–1637, 2109–2133, 2193–2198, 2381–2456 · J:65–115, 318–400, 543–601.

The 1PN coefficients \(11/2,\ 5/4,\ 2,\ 1/16,\ 3/4,\ 19/32,\ 31/32\) remain consistent with the stated derivation and weak-field matching assumptions.

The unequal-mass normalization follows from

\[
r^2(t)=r_0^2-\frac{\mu_1+\mu_2}{r_0^2}t^2
\]

at Newtonian order. The result constrains \(\lambda_1\lambda_2\) to be consistent with unity at the tested accuracy. Reciprocal nonunit composition factors remain degenerate.

### Causal padding and independent dust evidence

The flat-control nominal boundary is `100.17874927409903`. Even its outermost physical cell center is `99.17697527420565`, exceeding the required continuum causal radius of `85`. The saved shared-field contrast remains `270.7885927106265`.

The dust release convergence order is `4.114153781764004`. The independently checked distance-power inversions give `3.0001571910643285` and `3.999820773908696`. Both initial-lapse Ricci sequences improve toward their leading-order predictions. The inter-gauge discrepancy remains nonmonotonic, as correctly qualified in R2.

P:2512–2513, 2637–2650, 2813–2829, 2872–2935 · J:720–724, 798–967.

## 4. Permanent audit gates

| Permanent gate | Verdict | Basis |
|---|---|---|
| **Gate 1 — Bare-parameter consistency** | **PASS** | Calculated unequal-mass expectation, explicit release separation, analytical dust targets, disclosed canonical-potential rescaling and zero identified fitted force constants. |
| **Gate 2 — Coordinate, slicing, gauge, topology and registry invariance** | **PASS within tested scope** | Correct sectional normalization, proper-time windows, alternate initial lapse, half/full-domain symmetry, both 0.37-cell registry tests, compiled production stencil and axis tests, and genuine late and terminal constraint improvement. |

Gate 2 establishes consistency across the tested representations and preparations. Arbitrary gauge transformations and changes of physical topology remain outside that evidence.

## 5. Static and saved-results consistency

| Check | Result |
|---|---:|
| AST `Assert` statements | **0** |
| `_scratch` reads | **0** |
| G1 predicates | **4/4** |
| G2 predicates | **5/5** |
| G3 predicates | **5/5** |
| G4 predicates | **6/6** |
| G5 predicates | **4/4** |
| **Total** | **24/24** |

The sole `_scratch` occurrence is the module docstring at P:8. Recalculated predicates agree with J:5–32. No material numerical regression was identified.

The saved JSON contains summary measurements. Independent reconstruction of every underlying time-series fit, and independent confirmation of the compiled execution itself, would require evidence beyond those summaries.

All three audited files are untracked at HEAD `cf331085ef87aa4e70131b31a14d35c9e5bb13c3`. No files changed and no commits were created.

## 6. Final clearance

**Exact clearance scope, verbatim from P:78–81:**

> S25N validates live 4+1D flat-bulk two-body free fall (1/r^3 + 5D 1PN) in our
> local causal GH effective gravity engine with conserved minimal-coupling matter.
> Warped-brane 3+1D 1/r^2 crossover (N3a) and live draining mouths (N3b / E06-2)
> as well as microscopic gravity emergence remain open for subsequent stages.

The clearance applies at the demonstrated weak-field accuracy, with the unequal-mass interpretation and gauge qualifications above. Neither remaining LOW finding blocks this scope.

VERDICT: SCOPED CLEAR