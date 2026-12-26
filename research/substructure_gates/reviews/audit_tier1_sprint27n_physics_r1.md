# Independent audit — Sprint 27 Neutral (S27N / N3b)

**The saved numerical results reproduce all 16 coarse and 13 fine predicates. However, three physical diagnostic defects prevent clearance of the full claims.** The fixed-parameter force reversal survives this audit as a scoped numerical result.

I performed the audit read-only, using independent in-memory Python calculations. No repository files were modified.

## 1. Findings by severity

For compact citations, the following abbreviations identify the exact files under `research/substructure_gates/`.

| ID | File |
|---|---|
| E | `tier1/s27n_engine.py` |
| G | `tier1/s27n_g1_asymmetric_v2b_gauge_and_em.py` |
| C | `tier1/s27n_g2_live_3d_charged_pairs_coarse.py` |
| F | `tier1/s27n_g2_live_3d_charged_pairs_fine.py` |
| GJ | `results/s27n_g1_asymmetric_v2b_gauge_and_em.json` |
| CJ | `results/s27n_g2_live_3d_charged_pairs_coarse.json` |
| FJ | `results/s27n_g2_live_3d_charged_pairs_fine.json` |

### HIGH-1 — The live Noether charge omits the ADM shift

**Evidence:** E:2543–2564, 2694–2707. G:1018–1026.

The purported exact charge density uses

\[
\frac{\sqrt{\det\hat\gamma}}{\sqrt{-\hat g_{tt}}}
\operatorname{Im}(\psi^*D_t\psi).
\]

For a dynamical metric, the correct integrand, apart from the coordinate volume factor, is

\[
2\Omega^3\frac{\sqrt{\det\hat\gamma}}{\hat\alpha}
\operatorname{Im}
\left[\psi^*(D_t-\beta^iD_i)\psi\right],
\qquad
\hat\alpha=(-\hat g^{tt})^{-1/2}.
\]

The implementation omits spatial-current contributions and substitutes \(\sqrt{-\hat g_{tt}}\) for the ADM lapse. These coincide under zero shift. The live evolution does not enforce zero shift. Indeed, E:2566–2577 initializes metric shift derivatives through the GH constraint.

This affects `Q`, `X_rel`, `Z_cm`, and the associated conservation and displacement predicates.

The saved charge-loss ratios improve under refinement, but they establish convergence of the implemented proxy. The magnitude of the missing contribution cannot be reconstructed from the stored histories.

**Remediation:** Implement the complete normal-projected gauge-covariant current, retain separate charges for both fields, and repeat the conservation and centroid comparisons.

### HIGH-2 — Incorrect midpoint electric-field parity

**Evidence:** E:227–232, 294–305, 764, 2666–2689, 2713–2715. CJ:3360–3380, 22283–22295, 23476–23488.

The C-engine ghost parity is correct. The Python midpoint measurement subsequently applies the same even-function extrapolation to both curvature and electric field.

For like charges, \(F_{tx}\) is odd under reflection. Its midpoint value must vanish.

The saved initial measurements demonstrate the defect directly.

| Preparation | \(F_{\rm em}(0)\) |
|---|---:|
| Hover, half-x | −0.0018880475439737971 |
| Hover, full-x | −1.2471533314458099e−7 |
| Hover, shifted full-x | 7.640402820553384e−9 |
| Symmetry prediction | 0 |

The maximum common-time half/full discrepancy is `0.0018894624754751692`.

The invariance predicates omit `F_em`, allowing this discrepancy to pass. The opposite-charge field is even, so its field-growth test survives this particular objection.

**Remediation:** Apply the correct observable parity. Add a like-charge midpoint null test and explicit half/full/shifted electromagnetic comparisons.

### HIGH-3 — The confined-light energy diagnostic omits gradient energy

**Evidence:** G:823–853, 964–973. GJ:1050–1064, 1112–1117.

The packet evolution contains the weighted transverse derivative operator. Its conserved continuum energy therefore contains

\[
\mathcal E =
\frac12\int dz\,W
\left(
|\dot A|^2+p^2|A|^2+|\partial_zA|^2
\right).
\]

`E_in` omits the last term.

I independently reconstructed the asymmetric background weights and initial packet on the specified staggered grid, including face-weighted gradient energy.

| Quantity | Recomputed value |
|---|---:|
| Implemented zero-mode fraction | 0.7023914634101107 |
| Gradient energy / included initial energy | 0.22764946997278307 |
| Full initial energy fraction in zero mode | 0.5721433361802231 |

The saved `energy_kept_absz_lt_5 = 0.7023526810562616` passes the programmed threshold of `0.69` using the incomplete energy functional. The physical retained-energy fraction requires corrected endpoint measurements.

**Remediation:** Include gradient energy consistently in the initial, final, and zero-mode calculations. Reevaluate the confined and unconfined packet controls.

### MEDIUM-1 — Coordinate and slicing invariance remain unestablished

**Evidence:** E:968–983, 1858–1879, 2684–2692. C:146–151, 219–224. CJ:24649–24665.

The level-surface curvature is geometrically constructed, but the clock uses \(\sqrt{-g_{tt}}\) evaluated on a moving level. For a midpoint trajectory with \(z=z_s(t)\), its proper-time element includes

\[
\frac{d\tau}{dt}
=\sqrt{-(g_{tt}+2g_{tz}\dot z_s+g_{zz}\dot z_s^2)}.
\]

Those additional terms are absent. Projecting coordinate vectors into the level surface also leaves the choice of observer plane dependent on the coordinate prescription.

The F-gauge control establishes sensitivity to a degraded gauge. It does not demonstrate agreement between two independently healthy gauges or slicings.

**Remediation:** Construct the actual level-following observer and orthonormal frame, then compare matched invariant observables under two stable gauge or slicing choices.

### MEDIUM-2 — Late GH convergence fails for two of three preparations

**Evidence:** F:94–118, 129–139. FJ:99–107, 131–139, 163–171.

The written predicate requires `C_end_fine < 5e-6`. It does not require late-time improvement.

| Case | Coarse \(C_{\rm end}\) | Fine \(C_{\rm end}\) | Fine/coarse |
|---|---:|---:|---:|
| Neutral | 3.3394154331211686e−6 | 3.6627516023428687e−6 | 1.0968241824646223 |
| Hover | 3.2209503760289958e−6 | 3.6801502597195448e−6 | 1.1425665813133954 |
| Opposite | 2.107208611632701e−6 | 1.976261732015244e−6 | 0.9378576573318022 |

Independent interpolation to exactly \(t=70,70,56\) gives ratios `1.0990088647337926`, `1.1448545326150168`, and `0.9364040559696765`, respectively.

The deterioration persists after matching times. The padded coarse hover endpoint improves to `1.9877810362707677e-6` (CJ:19230), which is suggestive of boundary sensitivity. Its cause remains unresolved.

**Remediation:** Perform matched coarse/fine padded comparisons and require separate late-time GH convergence. Preserve the existing peak and interior tests.

### MEDIUM-3 — Fail-closed Newton and completion coverage is incomplete

**Evidence:** E:1858–1879, 2049–2099, 2772–2780. G:1237–1245, 1285–1309, 1348–1379, 1538–1550.

The main `Lump2D.newton()` recomputes the post-update residual and enforces its default tolerance. However:

- The sextic Newton solve checks a residual computed before the final possible update. Its `err > 3e-10` test also accepts `NaN` under ordinary floating-point comparison.
- The level-surface Newton iteration performs 30 updates without validating its final residual, root location, or derivative.
- The force fits consume `least_squares` results without checking solver success.
- G1 checks fine lone-lump completion but omits explicit completion requirements for several positive or comparison runs. The slosh summaries discard status entirely.

The saved sextic residuals are small, `1.0044996816491366e-14` and `3.103595861239082e-14` (GJ:1837–1845, 1937–1945). I found no corresponding evidence of an actual failed positive G2 run.

**Remediation:** Require finite post-update residuals, validated level crossings, successful optimizers, and explicit completion with endpoint coverage for every required positive run.

### MEDIUM-4 — Frozen-prediction provenance and preparation equivalence are incomplete

**Evidence:** G:1268–1283, 1761–1802. E:2238–2257, 2282–2299, 2333–2343, 2768–2802. C:199–218, 353–381. F:173–207.

The finite-size correction is genuinely calculated. One charged coarse preparation at `edge=(60,90)` supplies the same six `FIN` values to all five profiles, including neutral and fine profiles.

Additionally, the far and padded preparations re-solve the isolated lump on different domains while retaining the original frozen prediction profile.

The aggregation code copies the current G1 prediction references without verifying shard source hashes, profile hashes, or complete preparation identity. The seven audited files are absent from `git ls-files` at the inspected HEAD, so their generating revisions cannot be established from Git.

There is no evidence of distance-dependent bare-charge retuning. Historical absence of post-hoc selection cannot be certified from these artifacts alone.

**Remediation:** Bind each shard to immutable engine, driver, and profile hashes. Record the isolated-lump solution parameters and explicitly test the transfer of `FIN` between resolutions and charge preparations.

### LOW-1 — G1 results contain nonstandard JSON values

**Evidence:** GJ:375, 388, 695, 712. G:1863–1864.

Four literal `NaN` values occur in failed gauge-control records. Python accepts these extensions, but strict JSON parsers reject them.

Use `null` with explicit failure metadata and `allow_nan=False`.

### LOW-2 — Documentation misstates the asymmetric ratio and spatial order

**Evidence:** E:60–65, 1074–1079, 1125–1142. C:14–15. G:412–428. GJ:3440–3447.

The implemented ratio is `−0.4746484876640777`, while the engine comment states `−0.4746572834931227`. The independently recovered Probe 54 ratio is `−0.47464848766841694`.

The pure-direction stencil test measures order `5.851606046526275`. Mixed derivatives use fourth-order formulas, so that test does not establish sixth-order accuracy of the complete multidimensional evolution.

## 2. Static and C-engine verification

| Check | Independent result |
|---|---|
| AST `Assert` nodes | **0, 0, 0, 0** |
| Literal `_scratch` references | **0, 0, 0, 0** |
| `-ffast-math` | Absent |
| Four C variants | Compiled and linked in memory with zero stderr |
| Main stationary Newton residual | Post-update verification present |
| G2 positive termination | All 12 coarse and 3 fine records completed |
| Universal completion enforcement | Incomplete as described above |

GCC 13.3.0 reports unsafe-math optimizations and finite-math-only disabled. Floating-point contraction remains `fast` under the selected compiler defaults. Consequently, the flags support ordinary IEEE arithmetic with permitted contraction, without guaranteeing strictly reproducible individual rounding operations.

The read-only sandbox prevented the normal temporary-directory build. I extracted both embedded C strings through AST parsing and compiled the four variants using GCC with streamed source and anonymous memory-backed objects, followed by direct in-memory linking. The saved G1 compilation logs are also empty (E:1398–1431, GJ:8–14).

### Mathematical checks

**Variational potential — verified.** E:582–587.

For \(s=|\psi|^2\),

\[
U=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Bs
\]

gives

\[
U_s=\frac{-\ln(s+\epsilon)+\epsilon/(s+\epsilon)}{R^2}+B.
\]

The implementation includes the regularization correction exactly.

**Five-dimensional EM trace — verified.** E:201, 554–565.

In five dimensions, \(T^{\rm EM}=-ZF^2/4\), hence trace reversal changes the metric coefficient from \(1/4\) to \(1/6\). `Tphys` retains \(1/4\). The wrong-trace point test produces `0.0014124816088905796`, exceeding its `1e-3` threshold.

**Physical ADM constraints — verified at formula level.** E:766–885. G:285–331.

The implementation constructs unreduced physical Ricci components, subtracts physical stress, and forms

\[
\mathcal H=2n^an^b(G_{ab}-T_{ab}),\qquad
\mathcal M_i=-n^a(G_{ai}-T_{ai}).
\]

The vanishing second-time derivatives used for these projections are legitimate constraint cancellations. The independent spatial Gauss–Codazzi and Codazzi constructions are present.

**Physical Maxwell Gauss — verified.** E:888–951.

The divergence includes inverse-metric derivatives, suppressed angular directions, the conformal factor, and \(Z(\theta)\). Antisymmetry eliminates the second-time derivative of \(A\).

The separately recorded `Lz` is the implemented conformal coordinate gauge residual (E:531–539), distinct from the physical covariant divergence of the potential.

**Live pullback — verified at formula level.** E:955–1069.

The projected tangents, conformal Riemann transformation, physical scalar Hessian and extrinsic-curvature determinant give

\[
E_{\rm level}
=\frac{R^{(5)}_{ueue}+K_{uu}K_{ee}-K_{ue}^2}{D_{\rm lv}}.
\]

This assumes a spacelike level normal and a nondegenerate timelike tangent plane. The implementation does not independently enforce these conditions.

**Frozen control — verified for the saved preparation.** E:750, 992, 1045, 1187–1201. C:134–136.

Both metric/wall velocities and evolution derivatives are suppressed. The bulk and level tide histories each have exactly zero relative variation.

**Ghosts and global state — verified by inspection.** E:193–267, 280–320, 1713–1718, 1766–1839.

The two matter species exchange across the reflection plane. EM parity is \(s_A\) for non-x components and \(-s_A\) for \(A_x\). Full-x bypasses the reflected boundary. The shared-library state restores setup, options and background arrays when the active instance changes. This supports sequential use within a process.

## 3. Gate 1 reproduction

I independently evaluated every programmed G1 condition from the available saved quantities.

| Section | Conditions reproduced |
|---|---:|
| G1.1 — Engine and symbolic identities | 11/11 |
| G1.2 — Gauge shootout | 20/20 |
| G1.3 — EM and light | 6/6 |
| G1.4 — Lump stability and controls | 15/15 |
| G1.5 — Exact V2B companions | 8/8 |
| **Total** | **60/60** |

### Engine diagnostics and 1PN identities

Across all six manufactured point cases, the independently recomputed maximum of the 11 diagnostics and two additional cross-check residuals is `2.929642751054232e-14` (GJ:15–153).

| Diagnostic | Maximum residual |
|---|---:|
| Einstein | 1.7321213907628419e−15 |
| Scalars | 2.929642751054232e−14 |
| Maxwell | 1.3322676295501878e−15 |
| GH | 4.163336342344337e−16 |
| Lorenz | 2.220446049250313e−16 |
| Bulk tide | 8.881784197001252e−16 |
| Electric field | 2.220446049250313e−16 |
| Level tide | 7.105427357601002e−15 |
| Maxwell Gauss | 5.551115123125783e−16 |
| ADM Hamiltonian | 2.220446049250313e−15 |
| ADM momentum | 6.661338147750939e−16 |
| Hamiltonian versus Gauss–Codazzi | 1.9984014443252818e−15 |
| Momentum versus Codazzi | 5.551115123125783e−16 |

The bare-slab level-curvature maximum is `2.0893417707408885e-15`.

I independently checked the Euler–Lagrange expansion of the supplied charged 1PN Lagrangian and the midpoint expansion coefficients using rational arithmetic. They reproduce

\[
\alpha=-\frac{15}{8}+\frac38s\lambda,
\qquad
\alpha_{\rm MP}=-\frac32.
\]

**Qualification:** The two-body metric and time-derivative curvature contributions are supplied analytical inputs at G:470–478. The algebra verifies their consequences. This does not independently derive the full charged 1PN metric from the five-dimensional slab equations.

### Asymmetric two-sided gauge tests

G:527–565, 724–816. GJ:195–828.

| Test | Recomputed result |
|---|---:|
| Thick pinned maximum, \(p=0\) | 0.0010929865748834093 |
| Thick pinned maximum, \(p=0.3\) | 0.00120188269135148 |
| Thick plain, \(h=0.1,\ p=0\) | 0.18120364349610543 |
| 9× thin pinned maximum, \(p=0\) | 0.0006148623609232029 |
| 9× thin plain maximum, \(p=0\) | 0.5071625972592714 |
| Live pinned coarse endpoint amplitude ratio | 0.03829128950450504 |
| Live pinned fine endpoint amplitude ratio | 0.08339924180476786 |
| Live 9× thin pinned endpoint ratio | 0.011826167736410442 |
| Live F-gauge endpoint ratio | 32187.50138089304 |

The thick live runs end at `99.84/k`, following the snapshot rounding in G:596–598. The thin live runs target `60/k`.

The exact Probe 54 continuation references the canonical contender specification in `utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py:338–351`.

At \(L=24,\ h=0.025\), the saved one-parameter test gives:

- Frozen \(\eta=-1\) tachyon rate of `6.596136944397149` in units of \(k_{\rm eff}\).
- Live \(\eta=0\) minimum of `3.382689188277665e-05` at that root.
- Anchored \(\eta=1\) minimum of `3.350450420516879e-05` at zero.
- Lie-source identity error of `2.6645352591003757e-15`.

These support the specified gauge discrimination.

### Bare parameters, EM floor and exact V2B companions

**FIN:** E:2169–2273 and G:1268–1283 compute the finite-size table directly by action differentiation. All five stored profile tables exactly match the resulting six rows. I found no hardcoded finite-size values or distance-dependent charge adjustments.

The EM floor sensitivity independently recomputes as follows (GJ:1050–1111).

| \(\delta_Z\) | Relative \(N_Z\) shift at \(z=45\) |
|---:|---:|
| \(10^{-4}\) | 0.0009737913790297537 |
| \(10^{-5}\) | 0.0000973427005432903 |
| \(10^{-6}\) | 0.000009697832694666175 |
| 0 | −4.0485955254965234e−8 |

The nonzero floor remains a finite-box regularization. Infinite-line photon normalization diverges for positive constant floor under the stated measure, E:1527–1555.

**EMTail:** I recomputed both Cauchy–Schwarz force bounds for all three profiles and all three box resolutions from the saved \(B,D\) moments. The finest scalar result gives \(I_\gamma=12.6936885691837\), `force_bound_d100 = 2.065941282522676e-7`, and `dual_err = 5.273559366969494e-16` (GJ:1799–1835).

**Nonlinear sextic reversal:** G:1613–1655. GJ:1865–1884, 1965–1984.

Reconstructing the common electromagnetic coefficient from the critical charges and force columns confirms fixed \(e_5=0.004347\) across the distance scan.

| \(d\) | Coarse net force | Fine net force |
|---:|---:|---:|
| 160 | +34.23900234863798 | +33.980343686315095 |
| 200 | +0.1889209077100844 | +0.021838611342204217 |
| 240 | −24.082369424942 | −24.187493171827228 |

Units are \(G_4M^2/d^2\). The sign reversal is robust across these two resolutions. The small positive value at 200 does not establish exact equilibrium.

First-order self-susceptibility differences are `0.017645057200223024` for wall width and `0.017011451082810214` for photon normalization, each below `0.02` (GJ:2038–2058).

These are weak-source companion calculations on the exact V2B wall. G2 evolves the analytic V2B-ratio surrogate with logarithmic matter.

## 4. Gate 2 independent quantitative reproduction

I reconstructed the spline force kernels, implemented an independent RK4 predictor, integrated the saved midpoint clock, and independently ran SciPy `least_squares` for the bulk and level tides.

The calculation covered **1,748 saved snapshots across 15 runs and 30 independent force fits**.

| Quantity | Maximum absolute discrepancy against stored result |
|---|---:|
| Frozen G1 prediction quantities | 1.1102230246251565e−15 |
| 1PN tide histories | 6.938893903907228e−18 |
| 0PN tide histories | 2.6020852139652106e−18 |
| Predicted electric fields | 0 |
| `f_fit` | 8.751072064910881e−9 |
| `f_fit_level` | 2.746213224880112e−8 |
| `E0_fit` | 1.3408307797391217e−9 |
| `E0_fit_level` | 6.020064668987857e−9 |
| `shift_meas`, `Q_ratio`, `C_end`, `C_max` | 0 |

All copied G1 prediction references match their corresponding G1 dictionaries exactly.

### Independent fits

Values below are rounded for display.

| Run | \(f_{\rm pred}\) | \(f_{\rm fit}\) | \(f_{\rm level}\) | \(E_0\) | Shift | \(Q_f/Q_i\) |
|---|---:|---:|---:|---:|---:|---:|
| Neutral | 1 | 0.988246 | 0.988244 | 0.993916 | 0.849317 | 0.994729 |
| Hover | −0.002561 | −0.006525 | −0.006526 | 0.993307 | −0.000357 | 0.993698 |
| Opposite | 2.002561 | 1.986785 | 1.986737 | 0.995437 | 1.130462 | 0.995304 |
| Critical 4D | 0.037543 | 0.033433 | 0.033432 | 0.993321 | 0.031730 | 0.993733 |
| Near | 0.029200 | 0.026651 | 0.026653 | 0.992167 | 0.042654 | 0.994493 |
| Far | −0.022827 | −0.038526 | −0.038528 | 0.992798 | −0.018593 | 0.988115 |
| Padded | −0.002561 | −0.006682 | −0.006683 | 0.992977 | −0.000121 | 0.993697 |
| Full-x | −0.002561 | −0.022307 | −0.022309 | 0.994171 | −0.000088 | 0.997750 |
| Shifted | −0.002561 | −0.022308 | −0.022309 | 0.994223 | −0.000088 | 0.997749 |
| F-gauge | −0.002561 | −0.217700 | −0.071440 | 1.018276 | 0.010656 | 0.994522 |
| Wrong EM trace | −0.002561 | −0.025496 | −0.025498 | 0.989507 | −0.000044 | 0.997751 |
| Frozen | −0.002561 | −0.000193 | −0.000193 | 1.002791 | 0.003228 | 0.997763 |
| Neutral fine | 1 | 1.000065 | 1.000076 | 0.997038 | 0.856081 | 0.998778 |
| Hover fine | −0.002929 | −0.001501 | −0.001501 | 0.996581 | −0.000597 | 0.998456 |
| Opposite fine | 2.002929 | 2.003621 | 2.003644 | 0.998383 | 1.131926 | 0.998961 |

The fit procedure explicitly adjusts both \(f\) and \(E_0\) against 3D histories (E:2768–2802). The frozen forward predictions contain no such adjustments. In particular, `worst_rel_vs_pred` uses the fitted amplitude.

I separately checked unscaled forward predictions. The fine maximum relative 1PN tide discrepancies after \(\tau=8\) are `0.0036325668694029423`, `0.0041435063251271664`, and `0.003775301796406616` for neutral, hover, and opposite. This is encouraging independent evidence for the predictor.

### Force decomposition

CJ:123–131. FJ:67–75.

| Component | Coarse refit | Fine refit | Fine prediction |
|---|---:|---:|---:|
| Gravity, bulk | 0.990130032 | 1.001059986 | 1 |
| Gravity, level | 0.990105631 | 1.001071682 | 1 |
| Electric, bulk | 0.996654997 | 1.002561339 | 1.002929018 |
| Electric, level | 0.996631187 | 1.002572580 | 1.002929018 |

Opposite-charge electric-field growth discrepancies independently reproduce as `0.01114974903902688` coarse and `0.00201574657749537` fine.

### Invariance and negative controls

CJ:133–157, 19106–19140, 24649–24665, 28749–28768.

| Comparison | Maximum relative bulk tide difference | Maximum relative level tide difference |
|---|---:|---:|
| Hover versus padded | 0.0005056559552247819 | 0.0005053956335252519 |
| Half-x versus full-x | 8.00975637333945e−5 | 8.011131679674932e−5 |
| Full-x versus 0.37-cell shift | 5.771975395651996e−5 | 5.7729910280301944e−5 |

The independently reconstructed padded faces are

\[
(75.17532840848067,\;74.97695406385388,\;75.16792150853324).
\]

All exceed 74 and the actual endpoint plus initial half-separation, `74.144`. This verifies the specified geometric padding criterion. Exact numerical causal isolation additionally depends on characteristic speeds, extended source support and boundary treatment.

All positive G2 runs have maximum relative level/bulk disagreement below `4.67165346855758e-5`. The degraded F-gauge reaches `0.1039416162873843` at \(t=56.832\) (CJ:27008–27016).

| MUST-FAIL control | Independently reproduced outcome |
|---|---:|
| F-gauge endpoint GH ratio | 931.9207918443828 |
| Wrong EM trace ADM Hamiltonian ratio | 4.9128569725377575 |
| Wrong EM trace GH ratio | 12.455817076542923 |
| Frozen bulk tide deviation | 0 |
| Frozen level tide deviation | 0 |

The wrong-trace predicate passes through its GH branch. The Hamiltonian ratio alone misses the `>5` threshold.

### Refinement

Independent fine/coarse ratios from the histories, rounded to six decimal places.

| Diagnostic | Neutral | Hover | Opposite |
|---|---:|---:|---:|
| Implemented charge loss | 0.231775 | 0.245017 | 0.221232 |
| Peak GH | 0.351913 | 0.352193 | 0.352092 |
| Interior GH near \(t=30\) | 0.274349 | 0.276432 | 0.278584 |
| **Endpoint GH** | **1.096824** | **1.142567** | **0.937858** |
| Physical ADM H | 0.511054 | 0.497306 | 0.496383 |
| Conformal ADM H | 0.317704 | 0.333134 | 0.317421 |
| Physical ADM M | 0.419411 | 0.415797 | 0.437126 |
| Maxwell Gauss | — | 0.263798 | 0.326546 |
| Lorenz | — | 0.257471 | 0.260289 |

The neutral EM residuals are identically zero. The conformal Hamiltonian improves in all three cases, although F:122–141 does not gate on it.

The two resolutions demonstrate substantial constraint reduction in most diagnostics. They cannot determine a unique continuum convergence order.

## 5. Reproduction limits and final assessment

**Programmed predicates**

- G1 — **60/60**, evaluated from the available records and analytical identities.
- G2 coarse — **16/16**, independently reconstructed from histories and G1 profiles.
- G2 fine — **13/13**, independently reconstructed from histories and G1 profiles.

G1 contains no `full_history` arrays. G:1288–1292 explicitly removes the lone-lump histories, and G:1348 retains only slosh summaries. The saved manufactured-point records contain residuals without their complete input jets. Consequently, a fully independent raw-history replay of G1 is impossible using the seven specified files. I did not rerun the production PDE, CAS, or Probe 54 solvers.

**The result worth retaining** is the fixed-charge, separation-dependent force reversal and the close fine-resolution agreement of the charged tide decomposition with the frozen surrogate predictor. The evidence supports further investigation of a common gravitational and electromagnetic medium. It does not yet establish two exactly conserved moving excitations, sector-independent free fall, or general coordinate and slicing invariance.

The inspected repository HEAD was `74eff5f37d5efd13b80a63c3de858dfbd559b0b5`. The audited artifacts were untracked at that revision. No commits were created.

---

## VERDICT: BLOCKED
## COUNTS: CRITICAL: 0 | HIGH: 3 | MEDIUM: 4 | LOW: 2
## PERMANENT GATE 1 (Bare-Parameter Consistency): SCOPED PASS
## PERMANENT GATE 2 (Coordinate, Slicing, Gauge, Topology, & Lattice-Registry Invariance): FAIL