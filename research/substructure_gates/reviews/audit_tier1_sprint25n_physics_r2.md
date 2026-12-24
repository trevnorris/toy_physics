# S25N / N2 — Blind physics audit, Round 2

**CRITICAL: 0 | HIGH: 0 | MEDIUM: 3 | LOW: 4**

**Both permanent audit gates remain open.** All **24/24** implemented predicates pass when independently reevaluated from the saved measurements. The remaining findings concern verification coverage, physical interpretation and preparation-dependent targets.

This was a read-only mathematical, source and saved-results audit. I did not rerun the evolutions or inspect `_scratch/`.

References use **P** for `s25n_4p1d_two_body_gh_infall.py`, **J** for its saved JSON, and **R1** for `audit_tier1_sprint25n_physics_r1.md`. All three files are untracked at HEAD `cf331085ef87aa4e70131b31a14d35c9e5bb13c3`.

## 1. Round 1 disposition

| R1 | Disposition | Round 2 evidence |
|---|---|---|
| H1 | **Resolved** | P:433–439, 714–716 · J:628–638. Frozen metric acceleration is zero in the curvature calculation. `A_start = A_end_run = 16.0311679747974`, `S = 8.366920815120759e-15`. |
| H2 | **Resolved at 1PN order** | P:1503–1524, 2114–2140 · J:61–112. Independent initialized-energy comparison, conformal release prediction and three proper-time fitting windows are present. Mass matching is also independently recoverable from the initial ADM energy, as shown below. |
| H3 | **Resolved** | P:34–37, 981, 2372–2375 · J:390. The canonical-potential change is explicitly disclosed. The sweep compares normalized lump models. |
| H4 | **Resolved within measured accuracy** | P:2747–2756, 2821–2834 · J:764–877, 917–923. Both initial-lapse preparations converge toward the leading Ricci prediction. The inter-gauge difference is nonmonotonic, as qualified below. |
| M1 | **Resolved within weak-field scope** | P:2287–2319, 2440–2466 · J:509–545, 696–709. Independent centroid and initial-curvature exponents accompany the tidal slope. Both fabricated inverse-square observables fail. |
| M2 | **Partially resolved** | P:2356–2361, 2385–2392 · J:546–568. Absolute relative acceleration is now tested, but composition independence remains overstated. |
| M3 | **Partially resolved** | P:2017–2036, 2142–2146, 2176–2182 · J:314–355. Terminal threshold corrected. The purported late constraint convergence still uses cumulative maxima ending before terminal infall. |
| M4 | **Partially resolved** | P:927–946, 1907–1955 · J:35–60. Genuine compiled on-axis vacuum GH and off-axis GH/ADM checks exist. The Q-ball finite-difference test bypasses its production stencil. |
| M5 | **Resolved** | P:822–842, 993–995, 1296–1315, 2707–2725 · J:225–246, 367–378, 878–896, 924–927. Both requested 0.37-cell preparations execute with consistent observable locations. |
| M6 | **Resolved** | P:2541–2554, 2717–2734 · J:721, 897–914. Frozen acceleration is derived from the preparation. The Ricci response has the correct leading proper-time qualification. |
| L1 | **Partially resolved** | P:58 correctly says \(C^5\). P:1054 and 2525 retain \(C^6\). |
| L2 | **Partially resolved** | P:55, 871–872, 2416–2417 · J:686–690. Padding now excludes continuum boundary influence at the source centers, although the full centroid integration region remains outside that guarantee. |

## 2. MEDIUM findings — 3

### M1. Universal coupling remains stronger than the unequal-mass experiment establishes

**P:44–47, 2045–2064, 2356–2361, 2389–2392 · J:546–568, 622**

The additional absolute-slope test is a substantial improvement.

| Measurement | Saved value |
|---|---:|
| Extrapolated displacement share | `0.3332131065820336` |
| Expected share | `0.33333333333333337` |
| Extrapolated relative slope | `0.9977972678619628` |
| Finest COM drift | `0.0008801640764999341` |

These measurements support the expected Newtonian acceleration normalization and reciprocal sharing for this particular pair.

Nevertheless, consider a conservative interaction proportional to \(q_1q_2/r^2\), with \(q_i=\lambda_i m_i\). Reciprocal sharing follows from momentum conservation. The absolute relative acceleration constrains the product \(\lambda_1\lambda_2\). Any reciprocal pair of nonunit factors with product one reproduces both measurements for the tested pair.

The experiment therefore leaves a composition-dependent interaction degenerate with universal coupling.

The harmonic-coordinate qualification is correct. The remaining overclaim is `universal_coupling` and the assertion of composition independence. Either narrow the conclusion or independently vary the composition at fixed source and inertial mass.

### M2. The deep-infall gate does not measure late-time constraint convergence

**P:2017–2036, 2097–2100, 2142–2146, 2176–2182 · J:136–179, 314–355**

The revised terminal threshold is satisfied. The finest long run reaches `A_end_run = 5.573719290629971`.

However, `analyze_equal_qball()` constructs its constraint mask using only `tau <= tau1`. The purported late-time maxima include the entire early evolution.

| Resolution | \(C_{\max}\), through 98 | \(C_{\max}\), through 150 | \(H_{\max}\), both windows |
|---|---:|---:|---:|
| 0.15 | `0.000486824325` | `0.000486824325` | `0.000813603852` |
| 0.20 | `0.00119765283` | `0.00119765283` | `0.00203690424` |

Consequently, the reported late convergence factors `2.4601334988755954` and `2.50355776339171` are reproduced entirely by the earlier maxima.

There is useful independent evidence at the end of the fitting window. The endpoint GH constraint improves from `0.000691125612` to `0.00031055692`, a factor of `2.2254394202518495`. That comparison is ungated.

The terminal portion from \(\tau=150\) to the end of the run has no saved constraint-quality comparison. At \(\tau=150\), the finest reported \(A\) is still `9.013036616183818`.

A genuine late interval and terminal constraint comparison are needed to support the advertised deep-infall convergence.

### M3. The compiled Q-ball FD convergence check bypasses the production finite-difference implementation

**P:192–224, 927–946, 1698–1732, 1907–1925 · J:35–60**

The new dust axis check genuinely calls `eval_rates()` with manufactured grid data. Its errors are

- \(h=0.04\): `4.442554558947709e-08`
- \(h=0.02\): `2.779026224419834e-09`
- Ratio: `15.986011646490178`

This is sound fourth-order evidence for the compiled vacuum metric RHS on the axis.

The Q-ball test follows a different path. Python computes the finite differences, packs the resulting derivatives, and supplies them to the C `--point-check` routine. That routine calls `gh_point()` and `adm_constraints_point()` directly.

The resulting ratio `15.994228026905443` verifies fourth-order convergence of the Python-supplied derivatives propagated through the compiled point algebra. It does not exercise `compute_stencil()`, including its stretched-coordinate chain rule and mixed-derivative implementation.

The production stencil looks mathematically consistent on inspection. Its advertised independent compiled FD verification remains incomplete.

## 3. LOW findings — 4

### L1. A preparation-dependent target remains hardcoded

**P:2059–2061, 2356–2359 · J:549–565**

The analysis calculates `expected_share = mu2 / mu1`, but the acceptance predicate independently inserts `1.0 / 3.0`.

This is numerically correct for the present masses. It violates the literal zero-hardcoded-preparation-target requirement. The gate should consume the existing calculated expectation.

Similarly, `round(r0) ** 2` silently assumes an integer initial separation. Passing the specified initial separation directly would preserve the intended normalization without that assumption.

### L2. Two dust regularity descriptions remain incorrect

**P:58, 1054, 1331, 2525**

The density \((1-r^2)_+^6\) is \(C^5\). The main description is corrected, but both section headings still say \(C^6\).

There is no corresponding numerical regression.

### L3. The flat-control causal qualification remains slightly too broad

**P:55, 871–872, 982–1000, 2416–2417 · J:686–690**

With `XI = 27.5` and \(L_c=10\), the nominal physical extent is `77.89352011490732`. This exceeds \(60+3.2\), establishing the intended continuum causal margin at the source centers.

The centroid quadrature extends to radius 25, however. The corresponding margin is only `52.89352011490732` before a \(T=60\) run ends.

Gaussian suppression makes material contamination unlikely. The saved contrast of `270.7885927106265` remains compelling. The phrase “strictly causal” should be limited to the region actually covered.

### L4. The manufactured off-axis tidal diagnostic shares a noninvariant normalization

**P:433–439, 1603, 1786–1790 · J:35–54**

Both the C implementation and its Cartesian reference use

\[
\frac{R_{0101}}{-g_{00}g_{11}}.
\]

For a generic manufactured metric with \(g_{01}\ne0\), the normalized sectional curvature requires

\[
\frac{R_{0101}}{g_{01}^{\,2}-g_{00}g_{11}}.
\]

At the off-axis manufactured point, \(g_{01}\approx0.02014058997\), producing a relative normalization difference of approximately \(3.85004\times10^{-4}\).

The equal-body symmetry midpoint has \(g_{01}=0\) in the continuum. The primary midpoint observable therefore survives this finding. The manufactured comparison establishes agreement of the implemented coordinate diagnostic without independently verifying its generic geometric normalization.

## 4. Independent mathematical checks

### 1PN matching and post-transient stability

**P:1454–1584, 2114–2140 · J:61–112, 356–378**

The EIH reduction and harmonic midpoint expansion give the stated coefficients

\[
c_{uv^2}=\frac{11}{2},\qquad c_u=\frac54,\qquad c_v=2.
\]

The mass matching has an independent consistency argument. The conformal initial data have additive asymptotic monopoles, giving total ADM mass \(2m\). At release, the point-particle energy through the required order is

\[
E_{\rm pair}=2m'-m'\frac{\mu'}{8a_0^2}
+O(m\epsilon^2).
\]

Equating these gives

\[
\frac{m'}m=1+\frac{\epsilon}{16}+O(\epsilon^2).
\]

This independently supports the coefficient used in P:1512–1516 under the stated weak-field point-monopole matching assumptions. The initialized proper-volume energy provides an additional numerical check.

| Quantity | Measured | Predicted |
|---|---:|---:|
| Relative energy shift | `0.0001556240209780271` | `0.00015625` |
| Release \(A_0/a_0^2-1\) | `0.001871391724417082` | `0.001875` |

The release coefficient \(3/4\) is correctly distinguished from the relaxed harmonic intercept \(19/32\). The early-time slope is \(31/32\).

The proper-time window changes are `6.291261243074331e-06` in \(I\) and `5.292096921927225e-05` in \(S\). Both pass.

The extrapolated 1PN errors are `2.5262196682751537e-05` and `0.0003909304241471734`. These support agreement at the stated tolerances. They do not independently resolve every individual 1PN contribution.

### Separation and alternative-force controls

**P:2287–2319, 2440–2466 · J:509–545, 696–709**

Independent recomputation of the log-slope regressions agrees with the saved values.

| Observable | Exponent |
|---|---:|
| Tidal-proxy slope | `2.0213465955609013` |
| Direct centroid slope | `2.013210617390004` |
| Initial tidal magnitude | `3.9933123935674133` |
| Implied force | `3.0213465955609013` |
| Fabricated inverse-square trajectory | `1.0164522823052318` |
| Fabricated inverse-square tidal observable | `1.4921188266882779` |

The alternative tidal control correctly uses \(|E_{\rm 3D}|\propto a^{-3}\), giving \(A\propto a^{3/2}\). This resolves the specific circularity identified in R1.

### Frozen dust target and live Ricci response

**P:2541–2554, 2695–2744 · J:721, 897–914**

Writing

\[
B=2\left[\frac{\psi_z}{\psi^2}\right]_l^r,\qquad
J_\psi=\int_l^r\frac{\psi_z^2}{\psi^3}\,dz,
\]

the two release predictions are

\[
L''_{\rm live}=B+J_\psi,\qquad
L''_{\rm frozen}=B-4J_\psi.
\]

The frozen term follows from the tilt of the constant-proper-time slice, \(t=\tau\psi^2+O(\tau^3)\). The endpoint acceleration supplies \(B\).

The saved frozen prediction `-3.437158939880103e-05` corresponds to the independently recovered Newtonian ratio `1.160041142209535`. The measurement is `-3.4371580741321406e-05`, with relative error `2.51878943577738e-07`.

The live Ricci prediction correctly follows from dust conservation and Raychaudhuri at time-symmetric release,

\[
\Delta R_{uu}
=\frac12\left(\frac{2\rho_0}{3}\right)^2
(\tau_2^2-\tau_1^2)+O(\tau^4).
\]

### Gauge convergence and registry

**P:2330–2368, 2776–2835 · J:569–616, 917–927**

| Dust resolution | Standard Ricci ratio | Unit-initial-lapse Ricci ratio | Difference |
|---|---:|---:|---:|
| 24 | `1.1517360835093677` | `1.2450370999222728` | `0.09330101641290511` |
| 32 | `1.0861250351353662` | `1.102703093208084` | `0.016578058072717727` |
| 40 | `1.0140834596094506` | `1.0340242556545673` | `0.019940796045116782` |

Both preparations improve monotonically against the leading prediction. The gauge discrepancy increases slightly from \(N=32\) to \(40\), so the evidence supports the implemented tolerance and overall reduction without establishing monotonic gauge-difference convergence.

The 0.37-cell registry checks pass.

| Observable | Absolute or relative difference |
|---|---:|
| Q-ball \(I\) | `2.9161955205303514e-05` |
| Q-ball \(S\) | `2.907673925778287e-05` |
| Dust \(L''\), relative | `4.130404973357645e-08` |
| Dust Ricci ratio | `3.355490498790914e-07` |

The alternate initial-lapse interpretation is correctly qualified. Equal-body invariant fits use proper-time windows. Unequal-body centroids remain explicitly harmonic-coordinate measurements.

## 5. Static and saved-results consistency

- **AST `Assert` statements: 0.**
- **`_scratch` reads: 0.** The sole string occurrence is P:8 in the module docstring.
- **Implemented predicates: 24/24 pass.**
- **Fitted force constants: 0 identified.**
- Richardson extrapolations, energy ratios, constraint ratios, separation regressions, unequal-mass extrapolation, dust convergence order and distance-power inversions agree with the saved results to floating-point precision.
- No new sign, multiplicity or trace-reversal error was identified in the live GH/ADM algebra or dust evolution.

The saved summary does not contain the original time series necessary to independently reconstruct every fit or terminal constraint measurement.

## 6. Permanent audit gates

| Permanent gate | Verdict | Basis |
|---|---|---|
| **Gate 1 — Bare-parameter consistency** | **FAIL — narrow residual** | Canonical-potential qualification, common preparation parameters, analytical frozen dust target and absence of fitted force constants pass. The preparation-specific unequal-mass expectation remains hardcoded despite an existing calculated expectation. |
| **Gate 2 — Coordinate, slicing, gauge, topology and registry invariance** | **FAIL — incomplete verification** | Proper-time fits, transient stability, both registry shifts, compiled dust-axis GH, compiled Q-ball point algebra and both lapse refinements pass within their measured scopes. Production Q-ball stencil verification, genuine late-time constraint convergence and the generic manufactured tidal normalization remain incomplete. |

The evidence supports weak-field inverse-cube infall, 1PN agreement within the stated tolerances, reciprocal unequal-mass acceleration sharing, and independent dust release and Ricci cross-checks in the specified 4+1D effective gravity model.

The outstanding findings prevent an unconditional physics clearance. No files changed and no commits were created.

VERDICT: NEEDS FIX