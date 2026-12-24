# S26N / N3a — Blind Round 1 referee audit

**CRITICAL: 0 | HIGH: 5 | MEDIUM: 7 | LOW: 1**

**Gate 1 (Bare-Parameter Consistency): FAIL**

**Gate 2 (Coordinate, Slicing, Gauge, Topology, & Lattice-Registry Invariance): FAIL**

**Predicate reproduction: 22/22 PASS as implemented.**

The saved results support a promising reflection-symmetric warped-slab infall benchmark. They do not establish every advertised physical and numerical claim. In particular, the Hamiltonian tolerance is contradicted by the saved measurements, the Jordan-block diagnosis exceeds the evidence, and the supposed exact live Noether charge is incorrectly implemented.

`P` denotes the supplied Python source, including its embedded C engine. `J` denotes the supplied JSON. I inspected only those two files, performed read-only arithmetic and AST checks, and ran no evolutions.

## 1. Findings requiring correction

### HIGH

**1. The advertised initial Hamiltonian tolerance fails.**  
`P:54,2882–2931,3294` · `J:1010–1015,1073–1078,1137–1142`

G2_01 tests the time derivative of the GH constraint instead of the independently computed physical Hamiltonian.

| Preparation | \(\mathrm{rms}(\partial_t C_t)\) | Physical \(H_{\rm rms}\) |
|---|---:|---:|
| Coarse \(a_0=4\) | 3.3099006511278824e-9 | 3.285041024060573e-5 |
| Fine \(a_0=4\) | 3.5316386319613456e-9 | 9.32433480303622e-6 |
| Coarse \(a_0=5\) | 2.0727400446520896e-9 | 3.274911123823017e-5 |

The fine physical residual exceeds the claimed \(10^{-8}\) bound by approximately **932 times**.

**Fix:** Gate the actual ADM Hamiltonian and momentum residuals. Either improve the initial-data solve or report the measured discretization-limited residuals with an independently justified tolerance.

**2. The defective Jordan block and strict stability claims are unproved.**  
`P:33–43,1986–2101,3277–3278` · `J:23–125`

The second-order pencil gives shrinking \(|\lambda|\) exponents **0.3566743600573624** and **0.3789399421423113**. Recomputing from the real parts gives approximately 0.386587 and 0.396762. These are consistent with the proposed \(2/5\) scaling.

However, the pencil selects four eigenvalues near a fixed complex shift, discards the eigenvectors, and never establishes parity, algebraic multiplicity, geometric multiplicity or a generalized eigenvector chain. The live two-sided conformal run has exactly one resolution. It cannot establish the claimed \(h^{4/5}\) law.

Both reflection-symmetric edge-60 series also exhibit substantial late-time regrowth.

**Fix:** Establish parity-resolved eigenvectors, track the same eigenbranch under refinement and box enlargement, demonstrate the Jordan chain, and perform a live full-z resolution sweep. Describe the current positive result as finite-duration bounded evolution.

**3. The live Noether charge omits the shift.**  
`P:2862–2880,2997–3018,3299` · `J:1008,1071,1135`

For the evolved metric, the conserved charge requires an integrand proportional to

\[
\frac{\sqrt{\gamma}}{\alpha}
\operatorname{Im}\!\left[
\chi^*(\partial_t-\beta^i\partial_i)\chi
\right].
\]

The implementation substitutes \(\sqrt{-g_{tt}}\) for the lapse and omits the spatial-current term. The initial zero-shift preparation permits this simplification. General live GH evolution does not.

Consequently, **0.9976578781068387** establishes conservation of the implemented proxy only. The secondary separation also gives **0.988976424395284**, outside the primary 1% tolerance.

**Fix:** Compute the lapse and shift from the inverse metric, include spatial derivatives in the current, and report per-species charge and boundary flux.

**4. The zero-fit prediction contains insufficiently justified post-Newtonian corrections and a flat-control clock error.**  
`P:2321–2336,2657–2728,3144–3187` · `J:622–673,1126–1136`

The slab prediction uses the nonlinear isolated-lump acceleration and tide, followed by additional corrections involving \(2.5m/a\), \(15m/(8a)\), and \(1.5v^2\). Neither their derivation in this gauge nor their separation from isolated-body nonlinear contributions is supplied.

The flat prediction has a specific normalization error. With \(g_{tt}=-1+\mu/r^2\) for each isolated source, the midpoint of two equal sources has

\[
d\tau/dt=1-\mu/a^2+O(\mu^2),
\]

whereas `P:2680` uses \(1-\mu/(2a^2)\).

**Fix:** Derive the two-body corrections in the stated coordinates, distinguish isolated and interaction terms, provide an uncorrected prediction alongside them, and correct the flat midpoint clock. The existing files establish pre-G2 computation of the predictions but cannot establish the historical provenance of these coefficients.

**5. Outer-boundary independence of the live infall is unestablished.**  
`P:264–304,927–944,2585–2594,2643–2647,2953–2958,3133–3141` · `J:697–797`

Exterior ghost values remain fixed. The live 3D runs extend beyond the nominal 60-unit boundary light-crossing time, and no padded 3D comparison is supplied.

The 2D padding experiment simultaneously changes radial spacing from 0.20 to 0.18. Its reported **5.831821917630972** metric-drift reduction reproduces, but the actual tidal drift increases from **0.0006445771478461593** to **0.0013700647481020845**. The lone-lump \(T=100\) tidal drift reaches **0.020476335520961397**.

**Fix:** Hold spacing and initialization fixed while varying padding. Repeat the primary 3D comparison at a causally adequate boundary and gate the tidal observable itself.

### MEDIUM

**6. The advertised \(k\)-scaling family changes its dimensionless matter physics.**  
`P:2196–2213,2354–2358,2536–2553` · `J:674–696`

The sweep varies \(k\) while keeping \(g_b=5\) and \(R=1\). Thus \(g_b=5k\) and \(R=1/k\) hold only at \(k=1\). Resolution, radial extraction position and box extent are also fixed in coordinate units.

**Fix:** Explicitly identify this as a fixed-matter-scale sweep, or implement the requested dimensionless family with appropriately scaled binding, radius, grid and extraction positions.

**7. The regularized matter potential and equation of motion are variationally inconsistent.**  
`P:153,475–480,560–562,1352–1356,2329–2333`

For \(s=|\chi|^2\), the implemented potential is

\[
U=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Gs.
\]

Its derivative contains the additional term \(\epsilon/[R^2(s+\epsilon)]\), missing from `Up` and the SymPy reference. The energy calculation separately uses \(10^{-300}\).

This is probably small for the measured core dynamics, but invalidates exact action consistency at finite regulator.

**Fix:** Use one differentiable regularized potential and its exact derivative throughout, including energy and independent verification.

**8. The asymmetric V2B normalization contains a factor-of-two and a sign error.**  
`P:1840–1850,1882–1899` · `J:308–316`

For the thin two-sided exponential warp with the stated harmonic \(k_{\rm eff}\),

\[
\int e^{2A}dw
=\frac1{2k_-}+\frac1{2k_+}
=\frac1{k_{\rm eff}}.
\]

Hence \(G_4/G_5=k_{\rm eff}\), whereas the JSON reports \(k_{\rm eff}/2\). The thick-kink normalization \(k/2\) derives from a different warp integral.

Furthermore, the reported positive **0.0014515979508948895** is the relative geometric normalization increase. The corresponding gravitational-coupling shift is approximately **−0.0014494938685654**.

**Fix:** Correct the thin-wall normalization and invert the geometric normalization when reporting the coupling shift. Retain the explicit tensor-plus-bending scope. The dimensionless crossover predicate remains separately reproducible.

**9. The frozen-metric control reconstructs a fictitious metric acceleration.**  
`P:573–580,867–871,895–915,3141,3234–3239` · `J:961–964`

The evolution freezes the metric and kink, but `diag()` still computes the tidal tensor using the unconstrained Einstein evolution acceleration dependent on the evolving matter.

This explains why an allegedly exact static metric produces a nonzero tidal change of **3.101582812226056e-05**.

**Fix:** Evaluate curvature using the actual frozen metric derivatives, including zero second time derivatives, or compute the static curvature directly from the stored metric.

**10. Constraint RMS values include unevaluated ghost cells, and Richardson order is assumed.**  
`P:895–925,1141–1148,2964–2966,3020–3022,3195–3207` · `J:976–985`

The near-zone mask includes zero-initialized diagnostic ghosts. The coarse mask contains 33,517 cells, of which 24,320 are evaluated interior cells. The fine mask contains 75,285 versus 59,065.

The Richardson arithmetic is correct, but two resolutions cannot establish fourth-order convergence. The refinement ratios also differ between \(z\) and the brane directions.

**Fix:** Restrict norms to interior cells, specify weighting, and add a third consistently refined resolution. Report the current extrapolation as conditional on fourth-order leading error.

**11. The real-space kernel tide lacks a regulator and cutoff convergence demonstration.**  
`P:1723–1765,1809–1838,2555–2566` · `J:174–228,303–307,588–620`

The second radial derivative amplifies the hard \(p=200\) cutoff despite Gaussian regularization. At \(kr=20\), the saved tide is **1.0012563833448263**, compared with the leading large-distance expectation \(1+2/(kr)^2=1.005\). The leading omitted high-frequency endpoint term is of the same magnitude as this discrepancy.

The three Euclidean checks independently support the momentum-space kernel, but they do not bound the oscillatory transform error.

**Fix:** Demonstrate cutoff, regulator and interpolation convergence, preferably subtracting the known ultraviolet asymptote analytically. Attach uncertainties to the crossover thresholds and far-tide comparisons.

**12. The saved summaries cannot independently establish the full-history and statistical claims.**  
`P:2700–2705,2745,3047–3067,3144–3160,3309–3347` · `J:937–1185`

The JSON discards the raw evolution time series and frozen prediction arrays. The reported starting tide is a fitted intercept. The full-infall predicate uses that intercept and a six-sample endpoint average. It does not score residuals throughout the trajectory.

The flat-law rejection is a deterministic model-ratio comparison without a supplied uncertainty model.

**Fix:** Preserve sampled measured and predicted histories, fit residuals, actual sample times and termination status. Gate a full-window residual statistic, and distinguish numerical agreement from statistical rejection.

### LOW

**13. Several verification labels and fallback paths overstate coverage.**  
`P:8,1398–1463,2010–2016,2263–2319,2632–2639,3168–3170,3261–3272` · `J:524–531,890–929`

- No AST `Assert` nodes and no `_scratch` reads were found.
- The Cartesian predicate omits `E_err` and the Gauss–Codazzi identity error, although their saved values are small.
- Momentum verification uses the Cartesian Einstein projection, without independently evaluating the spatial divergence of \(K_{ij}\).
- Newton iteration exhaustion returns a residual without enforcing convergence.
- Missing time-window samples and missing `t5` measurements have fallback branches.
- The slab-reference control contains explicit `"nan"` terminal measurements. Its predicate uses the earlier finite sample.
- Nominal 3D endpoints of 10, 30 and 70 correspond to actual sampling times of 10.08, 30.24 and 70.08.

Make these conditions explicit and fail closed for required positive tests.

## 2. Independent physics checks

### Einstein–scalar and complex-matter equations

`P:9–19,418–570,650–754,1298–1463` · `J:882–935`

Apart from finding 7, the implemented normalization is consistent with

\[
S=\int\sqrt{-g}\,d^5x
\left[
\frac{\mathcal R}{2\kappa_5}
-\frac12(\nabla\sigma)^2-V
-\sum_f A_f^2\left(|\nabla\chi_f|^2+U_f\right)
\right],
\]

with \(\kappa_5=8\pi G_5\), \(\kappa_5 A_f^2=\mathrm{cpl}_f\), and \(\theta=\sqrt{\kappa_5/3}\,\sigma\).

I find the following correct:

- The thick-kink integral \(\int\Omega^3 dz=2/k\) and \(G_4=kG_5/2\).
- The physical stress tensor, five-dimensional trace reversal \(q_T=1/3\), and binding backreaction.
- The conformal Ricci transformation
  \[
  W_{ab}=-3(\hat\nabla_a\hat\nabla_bL-L_aL_b)
  -\hat g_{ab}(\hat\Box L+3L_cL^c).
  \]
- The ADM projections \(H=2n^an^b(G_{ab}-\kappa_5T_{ab})\) and \(M_i=-n^a(G_{ai}-\kappa_5T_{ai})\), including the cancellation of second time derivatives.
- The distinction between the physical trace coefficient and the GH damping coefficient.

The largest registered Cartesian discrepancy is **3.584355035002318e-13**.

### Critical midpoint conformal-tide check — PASS

`P:211–218,573–580,1465–1470,2969–2997`

At \(z=0\),

\[
L=0,\qquad L'=0,\qquad L''=-k^2.
\]

The conformal Riemann correction to \(R_{txtx}\) contains only Hessian components with indices in the \(t,x\) plane. Those components vanish there because \(L\) depends exclusively on \(z\) and \(L'=0\).

Therefore,

\[
\boxed{R_{txtx}[g]=R_{txtx}[\hat g]\quad(z=0).}
\]

**There is no missing direct \(L''(0)\) correction.** The warp curvature enters components involving the normal direction and the dynamics determining the metric.

The denominator \(-g_{tt}g_{xx}\) is appropriate at the exact reflection midpoint where \(g_{tx}=0\). A general coordinate-invariant sectional measurement requires the additional \(g_{tx}^{\,2}\) term. The shifted run should quantify this residual.

### Gauge, controls and scope

- **Slab-reference instability:** The residual-gauge BVP and complex-step calculation support \(s/k=1.4275351095941071\), with residual **2.1158898314801174e-15**. The advertised separate slab-reference FD pencil is absent. `P:1910–1984,2031–2075` · `J:85–104`
- **Scalar-sourced gauge:** The old-mode violation **3.9882861095263** and wave-map identity error **2.6645352591003757e-15** support the linear identity. They establish no nonlinear stability result. `P:1970–1984` · `J:3–4`
- **Reflection:** The ghost parities correctly exclude an even kink perturbation associated with an infinitesimal wall translation. This is a sound symmetry restriction, subject to finding 2. `P:220–231,294–304`
- **Slab-off:** The \(k=0,\ g_b=0,\ \mathrm{cpl}=0.013695\) preparation is consistent across its stationary and live engines. Its energy proxy is **1.1417792116170729**, approximately 1.10% below the coarse slab preparation and 0.20% below the fine one. The matching prescription is undocumented. It is an approximately energy-matched control. `P:2370–2388,3140` · `J:798–825`
- **Far tide:** All four \(2t_{0.0025}-t_{0.005}\) extrapolations reproduce. Their maximum relative discrepancy is **0.006319844866573982**. `P:2555–2566` · `J:588–620`
- **Z-edge:** The 20-to-60 difference is **0.0010385142680888748**. The 10-to-60 difference is **0.023178395521974426**, which the predicate excludes. This supports convergence of the static observable across the larger boxes. `P:2568–2582,3288` · `J:724–740`
- **2D MUST-FAILs:** Relative to baseline, pinning and wrong trace increase \(C_{\rm rms}\) by approximately 2485 and 1910 times. Removing binding increases thickness by approximately 7.46 times. The slab-reference switch starts with a substantial gauge mismatch, qualifying its interpretation. `P:2648–2655` · `J:397–559`
- **Lattice registry:** The half/full discrepancy **2.606521059477402e-11** and shifted \(\Lambda\) discrepancy **0.00020166971481941346** support the tested short-duration coarse-grid symmetry and registry comparisons. `P:3213–3232` · `J:952–960`
- **Research scope:** The explicit exclusions of nonlinear asymmetric V2B evolution, draining mouths, N3b, orbits, strong fields and microscopic gravity emergence are appropriate. `P:68–72,3342–3346` · `J:1305`

## 3. Independent predicate reproduction

Every Boolean below was recomputed from the saved numerical fields, independently of the stored `passed` values.

| ID | Recomputed result | Principal evidence |
|---|---|---|
| G1_01 | PASS | Cartesian maximum \(3.584355035002318\times10^{-13}\) |
| G1_02 | PASS | Stencil order 4.014589669318776 |
| G1_03 | PASS | Pure-gauge error 1.4412786519812926e-9 |
| G1_04 | PASS | Tensor minimum −3.637742273589752e-5, scalar positive |
| G1_05 | PASS | Kernel constraint 4.948316171315915e-6 |
| G1_06 | PASS | Endpoint \(\gamma=0.9999443526184192\) |
| G1_07 | PASS | Slab-reference growth and wave-map thresholds |
| G1_08 | PASS | Edge peaks 1.7484122660621897 and 63.92483006726217 |
| G1_09 | PASS | Maximum in-window packet error 0.0043748411544474045 |
| G1_10 | PASS | Regularized loss 0.0009226925192157287 |
| G1_11 | PASS | Maximum qualifying pull error 0.0074160320648955 |
| G1_12 | PASS | Far-tide, \(k\) and selected Z-edge thresholds |
| G1_13 | PASS | Lone-lump, drift and four control thresholds |
| G2_01 | PASS | GH time-derivative proxy and charge restoration |
| G2_02 | PASS | All four required constraint-drop thresholds |
| G2_03 | PASS | Fine \(\Lambda\) ratio 0.9939730301626409 |
| G2_04 | PASS | Fine end-tide ratio 0.9907230393985085 |
| G2_05 | PASS | Window spread 0.0005535560400549144 |
| G2_06 | PASS | Separation exponent 3.281418594201171 |
| G2_07 | PASS | Both symmetry and registry thresholds |
| G2_08 | PASS | Flat/N2 \(\Lambda\) ratio 0.9551229312881842 |
| G2_09 | PASS | Frozen \(\Lambda=9.100950725459881\times10^{-5}\) |

Registry references: `P:3254–3306` · `J:1186–1300`.

### Recomputed G2 extrapolations

`P:3195–3211` · `J:976–991`

| Quantity | Independent result |
|---|---:|
| Richardson \(\Lambda\) ratio | 1.0019395313618686 |
| Richardson \(E_0\) ratio | 0.9987675522638482 |
| Richardson end-tide ratio | 1.0010120138295113 |
| GH constraint drop | 2.8946035033346593 |
| ADM Hamiltonian drop | 4.60275912375482 |
| ADM momentum drop | 2.48970310439455 |
| Windowed momentum drop | 2.736517225262271 |
| Measured separation exponent | 3.281418594201171 |
| Predicted separation exponent | 3.2808782434039783 |

All reproduce to saved precision. The fine measured-to-N2 \(\Lambda\) ratio is **2.070313022009641**. The measured-to-N2 endpoint tide ratio is approximately **4.26705**.

The two-separation result supports the predicted **crossover-corrected** tidal scaling. It does not directly measure an asymptotic exponent of exactly three or establish an exact inverse-square acceleration law independently of the prediction model.

## 4. Referee decision

Retain the static kink normalization, manufactured-tensor verification, midpoint conformal identity, preliminary live infall evidence, and short-duration registry comparisons.

Require correction of the physical diagnostics, gauge-stability claims, normalization errors and boundary-convergence evidence before accepting N3a. The direct draining-mouth 0PN derivation remains open.

**No files modified. No commits created.**

VERDICT: NEEDS FIX