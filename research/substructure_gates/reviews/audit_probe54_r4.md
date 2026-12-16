# Probe 54 — Round 4 independent final audit

**Track 2 / M-G2 · `probe54_v4` · 16 December 2026**

## Overall verdict — NOT CLEAR

**Severity Summary — Critical: 1 | High: 3 | Medium: 5 | Low: 3**

The archived v4 results demonstrate reproducible scientific calculations, consistent effective-action bookkeeping, and substantial improvements in spectral diagnostics and evidence validation.

**The decisive remaining defect is that independently demonstrable physical impossibilities still receive complete automated clearance, including all six primary gates and all five control kills.**

The strongest positive scientific result remains the asymmetric zero-core-lift equilibrium and its four-point continuation. The archived finite-box Dirac pairing, conditional electromagnetic localization and asymmetric thin-wall crossover also survive independent scrutiny within their stated scope.

### Scope

| Claim | Round 4 assessment |
|---|---|
| Static asymmetric gravity–scalar equilibria | Supported within the effective model |
| Zero bare \(\Lambda_5\), C4 and explicit core lift | Supported as imposed primary preparation |
| Asymmetry-enabled core crossing | Supported locally and by numerical continuation |
| Normalizable Maxwell zero mode | Conditional on exact vacuum alignment |
| Fixed-parameter scalar stability | Supported on the tested finite Dirichlet domains |
| Coupled massive Dirac singular pair | Supported on the tested finite boxes |
| Complete exclusion of doublers and boundary modes | Unestablished |
| Chiral TT splitting | Supported as a finite-box diagnostic |
| Asymmetric RS2 crossover | Independently supported within the thin-wall surrogate |
| Finite 5D graph | Supports the prescribed relative-energy sign test |
| Scientific determinism | **PASS** |
| Automated scientific evidence integrity | **FAIL** |
| Microscopic consolidation, dynamical flatness selection and E06-2 | Open |

### Verification boundary

All verification was conducted read-only under `python3 -IB -W error`, using in-memory calculations and mutated copies of the supplied artifacts.

I independently reconstructed the effective-action quantities, spectral and geometric bounds, exact stencil identities, graph degrees and aggregates, an alternative RS2 spectral integral, both scientific digests, and upstream provenance. I executed the exhaustive deletion and null-substitution sweeps.

I did not regenerate the complete nonlinear BVP profiles, numerical eigensystems, graph eigenspectra or six-proof SymPy suite. Their original arrays are unavailable in the published summaries. The guarded launcher was not invoked.

Repository HEAD was `663b0999b13d38f3545fc7565593d1cdf231e13c`. The supplied Probe 54 implementation, results, stdout and Round 3 review are untracked. No repository files were created, edited, staged or committed.

All script line references below refer to the [live Probe 54 v4 implementation](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py).

---

# 1. Disposition of all Round 3 findings

The reference findings are from the [Round 3 audit](research/substructure_gates/reviews/audit_probe54_r3.md).

| Finding | Disposition | Independent quantitative evidence |
|---|---|---|
| **R3-C1** | **PARTIALLY RESOLVED** | All four original geometric counterexamples rejected. A 1% reduction of all primary Planck totals still validates, producing 6331.475022318496 against a necessary lower bound of 6386.159179893604. Lines 3120–3143, 3204–3227. |
| **R3-H1** | **PARTIALLY RESOLVED** | All seven original continuation/control mutations rejected. A common width shift of 72.96155950125413 with reconstructed \(l/H\) still passes, giving a final width of exactly 88 despite positive central stress. Lines 3602–3645, 3797–3869. |
| **R3-H2** | **PARTIALLY RESOLVED** | Original nonintegrable beta, quadratic ratio 9 and quartic ratio 1.0005 rejected. A quartic ratio of 0.9991 still clears against a preparation-specific lower bound of 0.9996014498277742. Lines 3145–3175, 3350–3385. |
| **R3-H3** | **PARTIALLY RESOLVED** | Five original spectral/TT mutations rejected and the other two correctly fail G4. Fresh impossible SL minima, zero Dirac smoothness and a TT ratio of 10,000 still receive complete clearance. Lines 3257–3385. |
| **R3-M1** | **PARTIALLY RESOLVED** | Exact rational reconstruction confirms the \(13/12\) boundary derivative. Maximum archived edge weight is \(1.3765906430765169\times10^{-21}\), and maximum smoothness is 0.12925989459149653. The categorical exclusion claim survives at line 113. |
| **R3-M2** | **RESOLVED** | Both signed-slope primary and Arch2 preparations accept the required \(+L\) peak with signed decay roots and fail G1/G4. Replacing that peak with an interior value rejects both. Lines 3125–3143. A separate decay-root inconsistency remains below. |
| **R3-M3** | **PARTIALLY RESOLVED** | Both ineffective warning configurations, malformed version suffix and original extreme inputs now receive field diagnostics. New finite RS2 inputs \(10^{-200}\) and \(10^{-310}\) reach catch-all exceptions. An impossible Python version also validates. |
| **R3-M4** | **PARTIALLY RESOLVED** | Negative degree and negative per-seed Hermiticity norm rejected. All eight seeds reporting mean degree 128 still validate on a 128-node loop-free Gaussian graph. Lines 3688–3751. |
| **R3-L1** | **PARTIALLY RESOLVED** | T4 is now explicitly local at lines 650–670. The fitted slope is −2.443995534126494 against −2.4402890687136836. The control note at line 2718 still claims confirmation of divergence. |
| **R3-L2** | **RESOLVED** | Lines 1587–1590 now disclose the numerical cutoff and leading tail estimate. Independent symmetric scaled tail estimate is \(4.876263175294208\times10^{-5}\). Residual terminology is addressed below. |
| **R3-L3** | **PARTIALLY RESOLVED** | Both solved squared-flux differences are exported and validated. Substituting the nominal coefficients rejects both preparations. The distinction from the actual signed flux jump remains insufficiently defined. Lines 1924–1950, 3551–3566. |

**Disposition totals — 2 resolved, 9 partially resolved, 0 wholly open.**

All 27 original numerical, provenance and graph counterexamples were replayed. Twenty-five were rejected by `validate_envelope`. The excessive coarse Dirac residual and tiny claimed Dirac mass remained structurally admissible while correctly preventing primary clearance.

---

# 2. Remaining and newly discovered findings

Each scientific counterexample below was constructed independently from a fresh copy of the live JSON. I re-derived P54C, independently reconstructed both SHA-256 digests, invoked `validate_envelope`, and rendered `format_stdout`.

Unless explicitly qualified, accepted counterexamples returned all of the following.

```text
valid=True
evidence_valid=True
primary_v2b_cleared=True
G1..G6=[1,1,1,1,1,1]
controls_killed=5/5
graph_5d_sign_verified=True
```

## Critical

### R4-C1 — Impossible localized geometries still receive complete clearance

**Lines 1082–1094, 1163–1204, 3097–3143, 3204–3227, 3245–3255.**

The implemented Einstein equation gives

\[
A''=-\frac{Ks'^2}{3M}\leq0.
\]

Let \(w_*\) denote the reported warp maximum, normalized to \(A(w_*)=0\). Concavity implies

\[
A(w)\geq
\begin{cases}
-k_-(w_*-w),&w\leq w_*,\\
-k_+(w-w_*),&w\geq w_*.
\end{cases}
\]

Consequently, the finite-box geometric integral satisfies

\[
I_{\rm box}\geq
\frac{1-e^{-2k_-(L+w_*)}}{2k_-}
+
\frac{1-e^{-2k_+(L-w_*)}}{2k_+}.
\]

The positive exponential trapezoidal sums also respect this conservative bound. Adding the implemented exponential exterior tails gives the stronger necessary condition

\[
\boxed{I_{\rm tot}\geq\frac1{2k_-}+\frac1{2k_+}
=\frac1{k_{\rm eff}}.}
\]

For the primary fine preparation:

| Quantity | Value |
|---|---:|
| Archived \(I_{\rm box}\) | 71.56374276825366 |
| Necessary box lower bound | 71.37766088627797 |
| Archived \(I_{\rm tot}\) | 6395.429315473228 |
| Necessary total lower bound | 6386.159179893604 |
| Existing validator's weaker total lower bound, before tolerance | 6186.8311838404925 |

The following mutation passes completely.

```python
for tag in ("bvp_coarse", "bvp_fine", "bvp_box2"):
    y = primary[tag]
    y["Mpl4_geom_tot"] *= 0.99
    y["Mpl4_phys_sq_tot"] *= 0.99
```

The forged fine total is **6331.475022318496**.

Its independently reconstructed digests are:

```text
payload_sha256
4e0d65deb37c7b5154e0a3e83ce57101735fde7e502b68d045062e00e281b1fc

envelope_digest_sha256
d68c950850fce3c8ed48ce27330b09951123c3f115ec50cf080a898f5b554729
```

The derived P54C matrix is identical to the archived matrix. Rendered stdout differs exclusively on digest lines 5 and 6.

Additional independently accepted counterexamples:

| Mutation | Necessary constraint violated |
|---|---|
| Fine `Mpl4_geom_box=70` | \(I_{\rm box}\geq71.37766088627797\). |
| Fine `wall_stress_centroid=30` | Weighted-centroid bound is 6.539936745485839. |
| Fine `w_warp_peak=6.35` | The reported argmax must be a vertex of the \(h=0.1\) grid. |
| All primary widths \(10^{-5}\), rebuilding physical widths, ratios and shifts | Fine-grid positive-stress lower bound is 0.1999979118548868. |
| Fine `min_K=0.1` | The implemented regulator and stiffness require \(K\geq2/e=0.7357588823428847\). |
| Coarse `n_half=21` | Canonical primary preparation specifies 181. |
| Coarse `ham_rel_max=1e5` | Grossly inconsistent background still contributes to accepted convergence evidence. |

The centroid bound follows directly from positivity of the unwarped stress measure and \(e^{2A}\geq e^{-4Lk_*}\):

\[
|\bar w_{\rm stress}|
\leq e^{4Lk_*}\frac{H_{\rm grad}}2.
\]

The width bound follows from the central trapezoidal weight:

\[
H_{\rm grad}\geq
2h\left(1-\frac{hK_0s_0'^2}{\Sigma}\right).
\]

These contradictions require no additional model assumptions.

**Scientific impact:** the archived backgrounds satisfy the stronger bounds. The automated certification of alternative evidence remains unreliable.

## High

### R4-H1 — Continuation and control evidence remains insufficiently bound to the solved preparation

**Lines 1992–2052, 2124–2162, 2228–2262, 3575–3645, 3797–3880.**

The asymmetric continuation now enforces the box size, local action, reconstructed vacuum slopes and Hamiltonian. It still accepts a common displacement of the entire width curve when the corresponding \(l/H\) values are rebuilt.

```python
shift = 88.0 - curve[-1]["H_grad_red"]

for row in curve:
    old = row["H_grad_red"]
    row["H_grad_red"] += shift
    row["l_AdS_over_H"] *= old / row["H_grad_red"]
```

The first width becomes 85.491904705503, compared with the independently archived matched-box primary width of 12.53034602356854.

The final width becomes exactly 88.

For a positive stress measure on the 241-half-node continuation grid,

\[
H_{\rm grad}\leq
2L\left(1-\frac{hK_0s_0'^2}{\Sigma}\right)<2L.
\]

Using the final row's reported curvature, slope and localization sum gives an upper estimate of **87.99978352982258**. Exact equality at 88 is impossible whenever the central stress is positive.

The logarithmic invariant is unchanged by this mutation.

Other accepted cases:

| Mutation | Defect |
|---|---|
| Add 50 to all asymmetric widths, reconstructing \(l/H\) | The continuation's first point loses agreement with the independently solved primary background. |
| Symmetric final width 88 with rebuilt growth factor | Positive central stress excludes endpoint saturation. |
| Overcritical \(I_{10}=10^{-5}\), \(I_{14}=3\times10^{-5}\), ratio 3 | Core normalization and the known analytic solution exclude both integrals. |
| Ghost `F_minus=F_plus=10` | Violates the explicitly prescribed negative-stiffness preparation. |
| Final scale-scan `k_avg=1`, rebuilding \(l/H\) | Contradicts the same Arch2 action and its archived \(k_{\rm avg}=0.0002473926978623258\). |

Both live-control nonconvergence mutations correctly produce `INCONCLUSIVE_SOLVER_FAIL`. The primary continuation nonconvergence mutation correctly fails G6.

### R4-H2 — Maxwell normalization and preparation-specific Schwinger bounds remain bypassable

**Lines 313–315, 843–860, 1365–1395, 1470–1485, 3145–3175, 3335–3385.**

The v4 universal Schwinger bounds are correct:

\[
\frac17\leq\frac{c_G}{c_F}\leq\frac74.
\]

For the primary V2B preparation, the implemented splitting provides a much stronger bound over its vacuum-to-vacuum field interval.

\[
x_B=0.25,\qquad
x_F=0.25+\delta_0u^2(1-0.8u),
\qquad u=s/S_B.
\]

The maximum \(x_F\) on that interval is 0.2501423708136902. Since \(J_{-1/2}\) decreases with its argument, the pointwise coefficient ratio satisfies

\[
0.9996014498277742
\leq \frac{J_B+14J_F}{7J_B+8J_F}
\leq1.
\]

Positive integration weights preserve the interval for both projections.

The following independent mutations pass:

| Mutation | Contradiction |
|---|---|
| Quartic ratio 0.9991 with rebuilt absolute deviation | Below the preparation-specific lower bound. |
| Quadratic ratio 0.2 | Same contradiction. |
| `photon_rms_x_split=1` | Maximum normalized split on the interval is 0.0005694832547606943. |
| `photon_rms_x_split=0` | Incompatible with the nonunit quadratic ratio and positive-weight splitting. |
| Fine `I_gam_box=I_gam_tot=1e-6` | The central trapezoidal contribution alone is approximately 0.1. |

A separate alignment defect is consequential for full-line localization. Increasing the primary fine `s_min` by \(10^{-6}\) passes validation while retaining the original photon evidence.

Independent action reconstruction gives

\[
U_s(s_{\min}^{\rm forged})=
3.628099518637315\times10^{-6}.
\]

At the actual vacuum, the resulting displaced localization polynomial gives

\[
W_\gamma(-\infty)
\simeq9.867696651757952\times10^{-12}.
\]

That nonzero asymptotic constant makes the full-line photon normalization divergent. The admissible stationary-point tolerance at lines 3168–3169 does not establish exact alignment.

The archived solution has vacuum derivatives below \(1.82\times10^{-15}\) in my reconstruction. This finding concerns the accepted evidence set.

### R4-H3 — Impossible scalar, coupled Dirac and TT diagnostics still clear G3–G5

**Lines 1272–1314, 1397–1468, 2329–2407, 3257–3385.**

#### Scalar Sturm–Liouville diagnostics

Setting primary fine `min_r2=1` passes.

The SL grid includes the central vertex, where the independently reconstructed value is

\[
r^2(0)=K_0s_0'^2
=4.1297201494850076\times10^{-5}.
\]

The reported minimum cannot exceed this value.

Moreover, the positive generalized Rayleigh quotient implies

\[
m_0^2\geq
\frac{2}{3M}\,e^{-4Lk_*}\min r^2.
\]

The forged minimum requires \(m_0^2\geq0.001958174242965714\), while the accepted eigenvalue remains 0.00017243755522154542.

Assigning \(m_1^2=10^9\) and \(m_2^2=2\times10^9\) consistently across all three SL preparations also validates. The new monotonicity check only compares the reported levels.

#### Coupled Dirac diagnostics

For the zero-padded Dirichlet vector with \(n=719\) interior vertices, the discrete Poincaré inequality requires

\[
\frac{\|\Delta\chi\|_2}{\|\chi\|_2}
\geq2\sin\frac{\pi}{2(n+1)}
=0.004363319668673539.
\]

Setting `dirac_smoothness_L=0` passes.

Setting `wL_mean=-35` also passes while retaining the archived left edge weight \(3.4429615910803394\times10^{-31}\). Almost all probability must lie inside \(|w|<32.4\), making that mean impossible.

Setting all three `eAL_over_eAR` values to 2 with zero box shift passes despite the geometric upper bound of 1.021692580815158.

#### TT Green function

The archived TT operator has the form

\[
H=D_{\rm TT}+p^2W,\qquad D_{\rm TT}\succeq0.
\]

For a normalized nonnegative source \(q\),

\[
q^TH^{-1}q
\geq\frac1{\mathbf1^TH\mathbf1},
\qquad
q^TH^{-1}q
\leq\frac{q^TW^{-1}q}{p^2}.
\]

The archived Dirac sources vanish at both endpoints. Consequently,

\[
\frac{G_{LL}}{G_{RR}}
\leq N e^{4Lk_*}.
\]

The primary fine upper bound is **752.6199811084642**.

Setting all three UV TT ratios to **10,000**, with reconstructed differences and convergence shifts, receives complete clearance.

The new generic condition-number test at lines 3341–3349 is substantially weaker than the bound available from the constant mode and source normalization. It also omits the explicit endpoint half-weight in its generic eigenvalue estimate.

A separate IR mutation of 1.00009 passes. The constant-mode decomposition and finite-chain gradient bound give a conservative relative departure scale of \(5.648666722393669\times10^{-9}\) for this preparation.

## Medium

### R4-M1 — Dirac accuracy terminology and mass range remain overstated

**Lines 113, 144, 1324–1328, 1397–1416.**

The revised implementation correctly identifies the truncated Dirichlet closure. Line 113 still asserts categorical removal of all doublers and edge modes.

Exact rational stencil arithmetic gives

\[
(D_1f)_1=\frac{13}{12}
\]

for a locally linear Dirichlet function with exact derivative 1.

The Wilson correction has symbol

\[
-2r_W\sin^4(q/2)
\]

and Nyquist shift \(-5\). This supports finite-grid suppression of the elementary checkerboard mode. Continuum decoupling does not follow.

The stated bound \(|M_{\rm eff}|\leq1.5\) also neglects the \(F^{-1/3}\) factor and displaced vacua. Independent right-vacuum evaluations give −1.520372725053765 for the primary and −1.5391197056380401 for V1 Jordan.

These discrepancies leave substantial separation from the Wilson shift. The archived low-mode isolation remains credible.

### R4-M2 — Signed decay roots disagree between runner and validator

**Lines 1112–1115, 1127–1129, 1194–1195, 3159–3171.**

The summary calculation clips negative exterior slopes to zero when evaluating the decay exponent. The validator uses the signed slope.

For a synthetic primary right-delocalized preparation:

| Prescription | \(\beta_+\) |
|---|---:|
| Runner's clipped expression | 1.1911807614455885 |
| Validator's signed expression | 1.191393154572923 |

The fractional difference exceeds the \(10^{-4}\) tolerance. The corresponding Arch2 discrepancy also exceeds that tolerance.

Both synthetic preparations validate with signed roots and the correct endpoint maximum. Both fail using the runner's clipped-root convention.

The archived localized preparations are unaffected.

### R4-M3 — Provenance and extreme-input validation remain incomplete

**Lines 177–213, 1555–1581, 3422–3456, 3949–3960, 4004–4007, 4096–4097.**

The strict warning-option repair works.

Remaining accepted provenance mutations include:

- `python_version="2.7.18"`, incompatible with the supplied implementation.
- `python_version="٣.١٢.٣"`, accepted through Unicode digit matching.
- `platform="   "`.
- An additional unrecognized top-level field.

Python version and platform are outside both digests. These substitutions preserve both original SHA-256 values.

Two finite, rehashed RS2 mutations reach catch-all validation:

| Both RS2 curvature inputs | Public diagnostic | Origin |
|---|---|---|
| \(10^{-200}\) | `validator_exception_ZeroDivisionError` | Line 1581 |
| \(10^{-310}\) | `validator_exception_RuntimeWarning` | Line 1557 |

Both are safely rejected by the public validator. Their underlying field errors are obscured because quadrature proceeds after curvature inconsistency has already been detected.

### R4-M4 — Graph evidence still permits impossible positive diagnostics and energy magnitudes

**Lines 1748–1762, 1788–1805, 2190–2225, 3688–3751.**

For a loop-free Gaussian graph with 128 nodes,

\[
0<\deg_i\leq127.
\]

Setting all eight reported mean degrees and their aggregate to 128 passes.

An independent energy counterexample survives every graph sign and aggregate check. Assigning all eight `TrLog.v2b_asym_minus_w` values to −10 and rebuilding their aggregate passes.

The scalar mass is unchanged in this preparation. Positivity of \(D_{\rm kin}^2\) requires

\[
|\Delta V_{\rm TrLog}|
\leq
\frac{256}{3.2^5}\log\frac{0.37}{0.25}
=0.29910437604982265.
\]

The forged magnitude exceeds this bound by more than a factor of 33.

### R4-M5 — RS2 preparation switching bypasses physical row validation

**Lines 1863, 3387–3463, 3881–3924.**

The runner selects the warped RS2 preparation whenever both fine slopes are positive.

The validator does not enforce that implication.

I changed the localized V1 Jordan crossover to `warped=False`, supplied the corresponding flat surrogate label, and assigned one intermediate row

```text
g4_term=-1
kk_term=-1
gamma_ppn=-10
```

The envelope validates, primary clearance remains true and all five controls remain killed. The altered V1 row loses G4.

Conversely, a flat control relabeled as warped bypasses its flat-space physical reconstruction, although the control then loses its kill.

A doubled KK contribution in a correctly labeled warped preparation, with its gamma recomputed consistently, was rejected as expected.

## Low

### R4-L1 — The symmetric width note still exceeds the evidence

**Lines 650–670, 2681–2718.**

T4 now correctly distinguishes the local obstruction from global width inference.

The four symmetric measurements establish growth from 3.9435033511371698 to 7.594108337603407. They support an asymptotic interpretation. They cannot establish divergence of the full stress-weighted width at the limiting parameter.

### R4-L2 — Residual version and numerical-accuracy terminology

**Lines 3, 71, 1274–1277, 1549–1551, 1587–1590, 1830–1835.**

The module header still identifies `probe54_v3`. The runtime schema correctly identifies `probe54_v4`.

The RS2 numerical method now has a satisfactory cutoff disclosure. Descriptions of the overall crossover and finite-grid SL eigensolver as exact remain imprecise.

### R4-L3 — V1 flux metadata distinguishes squared quantities incompletely

**Lines 962–974, 1930–1947, 3551–3566.**

The new solved-vacuum field is correct. The older `c4_flux_jump_red` remains a nominal squared-flux coefficient.

| Preparation | Nominal coefficient | Solved \(q_-^2-q_+^2\) | \(q_- - q_+\), positive-root convention |
|---|---:|---:|---:|
| Jordan | 2.268983002762435 | 2.2689887654824696 | 0.6239390756044056 |
| Einstein | 2.2688781854044002 | 2.2688800071913477 | 0.6239117393579892 |

The signed flux itself requires a sign convention beyond the energy profile.

---

# 3. Independent physics and mathematical verification

## 3.1 Effective action, Hamiltonian and concavity

I independently reconstructed the proper-time integrals using

\[
J_p(x)=2x^{(p-1)/2}K_{p-1}(2\sqrt{x})
\]

with 35-decimal-digit arithmetic.

The reconstructed CW counterterms were

\[
C_2=-2.9919929454725027,\qquad
C_4=2.7228519366724373.
\]

I then reconstructed the sector-weighted stiffness, Weyl transformation, vacuum energies, core kinetic factors, derivatives, exterior decay exponents and V1 flux-energy profiles.

The Einstein-frame quantities satisfy

\[
K=F^{-1}+\frac{4M}{3}\left(\frac{F_s}{F}\right)^2,
\qquad U_E=F^{-5/3}V_J.
\]

Across all fifteen archived backgrounds:

| Diagnostic | Maximum absolute discrepancy |
|---|---:|
| \(M_{5,0}^3\) | \(2.0309660837990265\times10^{-14}\) |
| \(K_0\) | \(3.4528639139565653\times10^{-15}\) |
| \(U_E(0)\) | \(1.0936323986627449\times10^{-16}\) |
| Endpoint \(F\) versus vacuum evaluation | \(8.573498049357749\times10^{-10}\) |
| Vacuum energy | \(1.0114555825905347\times10^{-15}\) |
| Vacuum derivative | \(1.8115299668308326\times10^{-15}\) |
| Core Hamiltonian | \(4.171515520235984\times10^{-14}\) |
| Relative endpoint Hamiltonian | \(9.242704520023686\times10^{-11}\) |
| Relative localization sum | \(6.575217491642692\times10^{-13}\) |
| Normalized localization difference | \(2.0828433983608422\times10^{-11}\) |
| Exterior decay exponent | \(9.977422655491409\times10^{-11}\) |
| Fine V1 solved-vacuum flux energy | \(7.644772242388695\times10^{-16}\) |

All fifteen archived backgrounds satisfy signed slope ordering and both stronger geometric integral bounds derived in R4-C1.

The smallest total-integral margin above \(1/k_{\rm eff}\) is 3.9436184393921394. The smallest finite-box margin is 0.02309261439016197.

**Assessment:** the archived local action and geometric evidence are internally consistent.

## 3.2 Coupled finite-box Dirac pair

**Lines 1397–1446, 2350–2407.**

Using exact rational coefficients at all seven archived interior dimensions — 319, 359, 639, 719, 767, 799 and 879 — I verified

\[
D_1^T=-D_1,\qquad
PD_1P=-D_1,\qquad
PW_4P=W_4^T=W_4.
\]

The single SVD construction supplies a common singular value and mutually adjoint pair,

\[
Dv_L=m_Dv_R,\qquad D^Tv_R=m_Dv_L.
\]

| Preparation | Fine \(m_{D0}\) | Relative grid shift | Relative box shift |
|---|---:|---:|---:|
| ZeroEps | \(6.81656529042811\times10^{-9}\) | 0.020611032795702543 | \(1.338463000395081\times10^{-8}\) |
| Arch2 | \(8.73197208704178\times10^{-6}\) | 0.0033114057467663522 | \(2.3488069782166485\times10^{-11}\) |
| V1 Jordan | \(9.384372659408535\times10^{-8}\) | 0.011822933657684572 | \(1.010139575638092\times10^{-8}\) |
| V1 Einstein | \(9.371450376359343\times10^{-8}\) | 0.01182424879595343 | \(6.178836524812567\times10^{-9}\) |
| Symmetric | 0.0022643043939159523 | 0.0014265423995526328 | \(4.97976448049404\times10^{-13}\) |

The primary fine coupled residuals are \(2.7884075855692247\times10^{-14}\) and \(2.454631188874196\times10^{-14}\).

Across the fifteen grids:

| Diagnostic | Archived result |
|---|---:|
| Maximum residual relative to light mass | \(4.09063431033916\times10^{-6}\) |
| Minimum second singular value | 1.0595347238579804 |
| Maximum edge probability | \(1.3765906430765169\times10^{-21}\) |
| Minimum smoothness | 0.0453422962444568 |
| Maximum smoothness | 0.12925989459149653 |

For the primary fine pair, the individual smoothness values are 0.06409438370282965 and 0.06474019908471353.

Threshold mutations at exactly \(10^{-6}\) edge weight, 0.5 smoothness and \(10^{-10}\) absolute residual all correctly fail G4.

**Assessment:** convincing finite-box pairing, isolation and low boundary contamination in the archived diagnostics. Full-line mass, resonance width and continuum doubler decoupling remain open.

## 3.3 Chiral TT signal and condition-number bounds

**Lines 1344–1363, 1448–1468, 2409–2438.**

| Preparation | Fine \(\Delta G_{\rm UV}\) | Signal-relative grid shift | Signal-relative box shift |
|---|---:|---:|---:|
| ZeroEps | +0.0020170201498155294 | 0.0028730506868116647 | 0.000017937964801509797 |
| Arch2 | −0.0006471883192382677 | 0.004691928705925257 | 0.001771375611449188 |
| V1 Jordan | +0.0026598984744186094 | 0.0019228412929415087 | 0.00017049101509885285 |
| V1 Einstein | +0.0034062795908347265 | 0.0015117510973498955 | 0.00015809422931419646 |

All four asymmetric signals preserve sign under refinement and box extension.

The symmetric signals are

\[
-1.5543122344752192\times10^{-15},\quad
-2.1094237467877974\times10^{-15},\quad
-2.886579864025407\times10^{-15}.
\]

The largest archived IR departure from unity across all fifteen grids is \(3.6775027467683685\times10^{-12}\).

For the primary fine UV operator, a conservative generic bound including endpoint half-weights gives

\[
N\kappa(H_{\rm TT})\lesssim9635040.998150557.
\]

The source-specific bound of 752.6199811084642 is considerably stronger.

**Assessment:** the reported chiral signal survives the available checks. Establishing the physical response beyond the finite box requires further continuum analysis.

## 3.4 Scalar SL spectrum and domain extension

**Lines 1272–1314, 1852–1854, 2329–2347.**

The assembled generalized operator has positive stiffness and weight for positive \(K s'^2\). Its symmetric reduction is consistent with the implemented finite-domain quadratic form.

The coarse, fine and extended grids have 799, 1599 and 1999 interior vertices.

All fifteen fine-to-extended level comparisons decrease.

| Preparation | Fine \(m_0^2\) | Extended \(m_0^2\) | Level 0 shift | Level 1 shift | Level 2 shift |
|---|---:|---:|---:|---:|---:|
| ZeroEps | 0.00017243755522154542 | 0.00017162539701418025 | 0.4710% | 0.3806% | 1.4454% |
| Arch2 | 0.016267488727717917 | 0.014997779038816963 | 7.8052% | 8.2029% | 19.3693% |
| V1 Jordan | 0.008044546641382776 | 0.007383708195258626 | 8.2147% | 7.3349% | 17.1333% |
| V1 Einstein | 0.00804075527199178 | 0.007379920105032096 | 8.2186% | 7.3342% | 17.1341% |
| Symmetric | 0.056870599501069145 | 0.055408526543970445 | 2.5709% | 4.4671% | 12.8736% |

The largest ground-state extension shift is 0.0821857082582229. The largest second-excited-level shift is 0.19369339209292477.

Gauge-residual refinement factors range from 3.7243474005084676 to 4.002279824555769. The maximum fine-or-extended gauge residual is 0.0460497110314886.

The extension changes grid spacing. The three-level decrease supplies empirical support for domain behavior, with appreciable excited-state sensitivity remaining.

**Assessment:** finite-domain positivity is supported. A full-line spectral gap remains unresolved.

## 3.5 Photon normalization, quartic EM and Schwinger coefficients

**Lines 679–753, 1365–1395, 1470–1485.**

The vacuum-aligned polynomial has double zeros at the two prescribed vacua. The Weyl weights are

\[
W_\gamma=Z_4 F^{-1/3},\qquad
W_4=Z_4 F e^{-4A}\psi_0^4.
\]

Under exact alignment, the quartic exterior integral converges when

\[
2\beta_\pm-4k_\pm>0.
\]

The minimum exponent calculated directly from the archived decay roots is **1.4874438805307673**.

All fifteen photon-tail and total-integration identities reproduce exactly using the saved summaries.

The maximum absolute archived photon or TT zero-mode eigenvalue is \(2.144482126461603\times10^{-14}\).

| Primary fine diagnostic | Value |
|---|---:|
| \(I_{\gamma,\rm box}\) | 12.693688569237734 |
| \(I_{\gamma,\rm tail}\) | \(1.0273439515326888\times10^{-30}\) |
| Quartic \(c_G/c_F\) | 0.9999876795966727 |
| Quadratic \(c_G/c_F\) | 0.9999878825710699 |
| Photon-weighted RMS splitting | 0.000050556454996806354 |
| \(Q_L/Q_R\) | 0.999999999999966 |
| \(G_L/G_R\) | 1.0000000000003237 |

The unequal-mass coefficient structure

\[
\frac{c_G}{c_F}=
\frac{J_B+14J_F}{7J_B+8J_F}
\]

has the expected balanced limit and pure-species bounds.

The primary and Arch2 quartic ratios pass the prescribed deviation threshold. Both V1 preparations exceed it.

The numerical photon eigenproblem truncates active support at \(W_\gamma>10^{-14}\). Full-line normalization therefore depends separately on the analytical asymptotics and exact vacuum alignment.

## 3.6 Asymmetry-locked zero-lift continuation

**Lines 650–670, 2016–2052, 2228–2262.**

At zero explicit core lift, the Hamiltonian requires

\[
s_0'^2=\frac{12M}{K_0}A_0'^2.
\]

A symmetric preparation with \(A'_0=0\) therefore has \(s'_0=0\). Smooth local ODE uniqueness obstructs a nontrivial crossing from those initial conditions.

Asymmetry permits a nonzero central slope without an explicit core-energy lift.

My independent curvature reconstruction gives:

| Asymmetry | Equilibrium splitting | Reconstructed \(m_0^2\) | Archived \(H_{\rm grad}\) |
|---:|---:|---:|---:|
| 0.80 | 0.00007903975866337428 | 0.6717032387436566 | 12.530345204248876 |
| 0.65 | 0.00007118135938181041 | 0.671721943530084 | 13.281536778345957 |
| 0.50 | 0.00006665327053909843 | 0.6717327214164819 | 14.072567326747457 |
| 0.35 | 0.00006382954542256599 | 0.6717394425276576 | 15.038440498745864 |

The maximum discrepancy from the stored finite-difference curvature is \(1.0294036661823868\times10^{-11}\). Independent vacuum reconstruction reproduces \(l/H\) within \(1.1123892172403551\times10^{-11}\) fractionally.

The leading logarithmic prediction is

\[
-\frac2{m_{0,\rm ref}}=-2.4402890687136836.
\]

Independent regression gives

\[
\frac{dH}{d\ln|A'_0|}
=-2.443995534126494.
\]

The invariant spread is 0.0038689181799238526 with the common reference mass and 0.004540320452699476 with row-specific masses. Both satisfy the prescribed 0.05 threshold.

**Assessment:** this remains the strongest positive mechanism in Probe 54. Global branch existence and divergence of the full stress-weighted width remain inferences beyond the local theorem.

## 3.7 Asymmetric RS2 surrogate

**Lines 1519–1649, 2054–2065.**

The exterior kernel

\[
G_5(p)=\frac{2}{p[R(p/k_-)+R(p/k_+)]},
\qquad
R(z)=\frac{K_1(z)}{K_2(z)}
\]

has the correct harmonic-mean low-momentum pole,

\[
k_{\rm eff}=\frac{2k_-k_+}{k_-+k_+}.
\]

I independently evaluated all thirty warped-radius points through the continuum spectral representation obtained by continuing the Bessel kernel onto the imaginary momentum axis:

\[
\frac{G_{\rm KK}}{G_4}
=
\frac{2}{\pi r k_{\rm eff}}
\int_0^\infty e^{-x}
\operatorname{Re}
\frac{dx}{
R(ix/rk_-)+R(ix/rk_+)}.
\]

This uses a decaying integral independent of the implementation's finite oscillatory quadrature.

| Diagnostic | Independent result |
|---|---:|
| Maximum absolute gamma discrepancy, 30 rows | \(3.817930194216501\times10^{-9}\) |
| Maximum relative KK discrepancy | 0.00011019202835988464 |
| Archived symmetric \(10^6G_{\rm KK}/G_4\) at 1000 | 0.4999261049032106 |
| Independent symmetric value | 0.49998119883581976 |
| Absolute scaled difference | 0.00005509393260916505 |
| Leading scaled omitted-tail estimate | 0.00004876263175294208 |

All thirty archived warped KK terms are positive. Direct gamma reconstruction agrees within \(2.220446049250313\times10^{-16}\).

The archived primary midpoint and infrared values are 0.8730925222305812 and 0.9999994414464467.

The fixed-tension junction derivative is correctly obtained under common fractional scaling of both vacuum energies:

\[
\left.\frac{dH_4^2}{d\epsilon}\right|_0=-k_-k_+.
\]

For Arch2 this gives \(-5.799496584803768\times10^{-8}\). Its interpretation as an exact derivative with respect to the microscopic splitting requires the additional common-scaling assumption.

**Assessment:** the finite quadrature error is immaterial to the archived G4 classification. The thin-wall surrogate receives independent numerical support.

## 3.8 Five-dimensional graph

**Lines 1740–1813, 2067–2101.**

I independently reconstructed the deterministic coordinate generator and all eight periodic Gaussian graph mean degrees.

The maximum degree discrepancy is \(3.552713678800501\times10^{-15}\). The aggregate mean degree is 20.936747649247394.

Independent aggregate means and standard errors agree within \(1.3877787807814457\times10^{-17}\). All extrema and sign counts reproduce.

| Regime | SmoothK0 mean | TrLog mean |
|---|---:|---:|
| Spin-0 light | −0.12499136971110604 | −0.24937212106164863 |
| V2B minus | −0.14044109729319737 | −0.26235172037549365 |
| V2B plus | −0.05516810818734796 | −0.09830325252979889 |
| Balanced core | 0 | 0 |
| Spin-1/2 light | +0.20721102717328804 | +0.35074150640273016 |

The balanced-core zero follows by reference subtraction. The signs of the individual prescribed mass perturbations are also constrained by monotonicity of the regulator functions.

The experiment supports consistency of the relative-energy ordering. It supplies limited independent evidence concerning microscopic equilibrium or absolute boson–fermion cancellation.

## 3.9 Five controls

| Control | Independent assessment |
|---|---|
| V2A opposite tilt | Positive prescribed vacuum energy 0.6449347535000647 requires \(A'^2=-0.00032957112400649433\). The sign obstruction is valid. |
| Symmetric zero lift | Width growth factor 1.9257263558337103 and slope decay factor 11.180339887555789. Maximum fractional discrepancy from \(s'_0=\sqrt{2\epsilon}\) is \(6.500577853785216\times10^{-12}\). |
| Overcritical asymmetry | Analytic slopes \(-0.127777\ldots\), \(+0.572222\ldots\) agree with the saved output. Independent analytic-profile quadrature gives 28.337964879362755 and 82.13764520504908. |
| Negative stiffness | \(F_0=-1\) gives \(M_{5,\rm eff}^3=-326.1496582740337\), establishing the tensor ghost. |
| Flat five-dimensional bulk | All six canonical radii give \(\gamma=0.5\), with \(k_{\rm ref}=0.00025\). |

For the overcritical control I used the independent closed-form profile

\[
s(w)=\tanh w,\qquad
A(w)=-\frac13\left[
1.05w+\frac23\ln\cosh w+\frac16\tanh^2w
\right]+C,
\]

with the saved core-window normalization.

The archived Planck growth ratio is 2.8985019056511114.

**Assessment:** all five archived controls support their restricted intended purposes.

---

# 4. Reproducibility and adversarial verification

## 4.1 Scientific digests — PASS

The declared payload and envelope digests were reconstructed independently using compact, sorted-key JSON serialization and the exact field selections specified at lines 3945–3960 and 4067–4088.

| Artifact | Independently verified SHA-256 |
|---|---|
| Live v4 script | `57dab23c58eda121608947ef0051b31f18aff44122e8907ecab663420e88fddf` |
| Live JSON | `7f205fe697b02fcf77ce5533689f42b8b364f018f1121a295841d30a91fec702` |
| Live stdout | `025096dc269e2c1e3b15dc7693591d79284e3bca2c4f4525169b635321daa492` |
| detA JSON | `6598cc0b575b674ff3638be7603d0050580c60926a89de760437c80d7afe2f27` |
| detA stdout | `f96f6076dfab9205edc3f8528b6d996cceb6b34d20741482abea5d79ca23da3a` |
| Scientific payload, all three | `d484dc8bd16cec455c4125b969ab139c3ff5f9fd7015f884d2a73c6cb7488b0a` |
| Envelope digest, all three | `c2dacb5286faa34b63a101aa17d1c3baeeeabfe21dcc8fa9f1bb00c6d5c3a664` |
| Complete canonical envelope excluding three runtimes | `df9064e9b180030e24d8842083867b7a03c345533635b1d198867462f29025e8` |

## 4.2 Byte-level comparison

| Comparison | JSON | Stdout |
|---|---|---|
| detA versus detB | Three runtime lines differ | Runtime line 7 differs |
| detA versus live | Same three differences | Same single difference |
| detB versus live | **Byte-identical** | **Byte-identical** |
| Guard stdout versus corresponding snapshot | — | **Byte-identical in both runs** |

The only JSON differences are:

| JSON line | detA | detB and live |
|---|---:|---:|
| 24 — P54A runtime | 5.087392718531191 | 5.156649751588702 |
| 2038 — P54B runtime | 93.70322153996676 | 92.39091429114342 |
| 2281 — total runtime | 98.92533229012042 | 97.6739811040461 |

All three envelopes validate without errors. Independently re-derived P54C matrices match exactly. `format_stdout` reproduces all three archived stdout byte streams.

**Scientific determinism is established for the supplied pair of guarded runs.**

## 4.3 Guard evidence — PASS

I inspected both [detA](_scratch/s11c/p54_v4_detA/) and [detB](_scratch/s11c/p54_v4_detB/) directories, including the requested outcome, child outcome, limit, duration, sample and stderr artifacts.

| Diagnostic | detA | detB |
|---|---:|---:|
| Launcher exit | 0 | 0 |
| Child exit | 0 | 0 |
| Guard reason | null | null |
| Launcher wall seconds | 99.67200804315507 | 98.41938948072493 |
| Child wall seconds | 99.59674931224436 | 98.3448555348441 |
| Stderr bytes | 0 | 0 |
| Resource samples | 51 | 51 |
| Maximum sampled memory peak, bytes | 297660416 | 289603584 |
| Maximum sampled current memory, bytes | 177020928 | 285413376 |
| Maximum sampled swap, bytes | 0 | 0 |
| Maximum sampled PID count | 2 | 12 |
| Memory events and OOM counts | 0 | 0 |
| Memory cap | 16 GiB | 16 GiB |
| PIDs cap | 32 | 32 |
| Limits verified | Yes | Yes |
| Duration verified | Yes | Yes |

Both invocations used `python3 -IB -W error`, affinity 0–7, six single-threaded native-library settings, zero swap allowance, unlimited systemd runtime and no wall or inactivity deadline.

The child outcomes agree exactly with their embedded launcher records. Effective limits agree with the validated limits.

## 4.4 Upstream provenance — PASS

All three upstream files and their independently reconstructed scientific payload hashes match the pinned values.

| Reference | SHA-256 |
|---|---|
| Stage C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage C payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Probe 48 file | `f48dc0f3e1d89dac8d88b2b6e1c1cd1e1a1580bf6e37217b2970d2db3c129404` |
| Probe 48 payload | `2b536fb8f688fe8756b9d104bc5641686b506416967dfa9019858442fd757dd4` |
| Probe 53 file | `6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390` |
| Probe 53 payload | `9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f` |

Additional checks:

- [Stage C v4d](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) — all six source hashes and four reference JSON hashes match. The Mathematica compact payload digest was reconstructed while preserving its numerical serialization.
- [Probe 48](research/substructure_gates/results/probe48_3d_stage3_asymmetric_spin0_spin12_bulk_results.json) — script hash, canonical payload and all three pinned measurements match.
- [Probe 53](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json) — script hash, canonical payload and envelope digest `f9808bafdaa67fecd313006be9dea824c4d3a4d7b2666d02aba501bda2be85f5` match.

The independently checked pinned scalars are:

| Measurement | Value |
|---|---:|
| Stage C Arch2 \(H\) | 8.0 |
| Stage C Arch2 \(k_{\rm AdS}\) | 0.000244076655638766 |
| Stage A \(M_5^3\) | 326.14732865025763 |
| Stage A gradient width | 93.55104008666024 |
| Stage A \(k_{\rm AdS}\) | 0.000005414287966707842 |
| Probe 48 stiffness ratio | 1.7791528254016304 |
| Probe 48 Jordan-balanced slope ratio | 1.6162593323863175 |
| Probe 48 thin-kink RMS splitting | 1.1537494918361095 |

The Arch2 comparison differs from the pinned Stage C ratio by 0.03871488953584579 fractionally, consistent with the approximately 3.9% qualification.

## 4.5 Exhaustive rehashed single-key sweeps

Each dictionary key at every nesting level, including keys within list entries, was independently deleted and independently replaced with null.

Derived matrix corruption and direct digest corruption were preserved when those fields themselves were the mutation target. All other cases underwent fresh matrix derivation and independent digest reconstruction.

| Sweep | Attempts | Rejected | Accepted changed fields | Unchanged nulls | Uncaught exceptions |
|---|---:|---:|---:|---:|---:|
| Single-key deletion | 2,045 | 2,045 | 0 | 0 | 0 |
| Null substitution | 2,045 | 2,027 | 0 | 18 | 0 |
| **Total** | **4,090** | **4,072** | **0** | **18** | **0** |

No sweep mutation reached a `validator_exception_*` diagnostic.

Additional tests rejected nonfinite values, excessive nesting, an oversized integer, a subnormal second singular value, a Boolean worker count, an altered proof type, an incorrect schema tag, an upstream digest corruption and a 10% core kinetic-factor change.

The finite extreme RS2 cases in R4-M3 remain exceptions to the field-diagnostic behavior.

**Structural completeness passes the exhaustive changed-field sweeps. Semantic evidence integrity fails the independent physical counterexamples.**

---

# 5. Final scientific disposition

The primary archived gate matrix is reproduced exactly as `[1,1,1,1,1,1]` in the [live JSON, lines 2140–2160](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json). The following assessment distinguishes the scientific evidence from the automated classification.

| Gate | Final Round 4 assessment |
|---|---|
| **G1 — Static localized 5D BVP** | Archived equilibria supported. Stronger concavity, stress and action-domain constraints expose critical validation failures. |
| **G2 — Zero bare \(\Lambda_5\) and zero C4** | Pass as imposed V2B preparation choices. Their microscopic origin remains open. |
| **G3 — Fixed-parameter SL stability** | Supported on the tested finite Dirichlet domains. Infinite-domain stability and the full spectral gap remain open. |
| **G4 — Universality and RS2** | Scoped support for the coupled finite-box pair, zero-mode overlaps and thin-wall crossover. Full-line Dirac interpretation and stronger evidence checks remain open. |
| **G5 — Chiral gravity and quartic EM** | Archived chiral signal and primary quartic projection supported under the prescribed couplings. Exact vacuum alignment, spectral bounds and graph integrity remain material conditions. |
| **G6 — Zero-lift asymmetric locking** | Supported for the archived equilibrium and four-point continuation. Global branch behavior and complete continuation integrity remain open. |
| **Automated evidence integrity** | **FAIL** |

### Scientific seams retained

The following qualifications remain necessary.

1. **E01 — Static flatness selection.** The equilibrium splitting is selected by the static boundary-value problem. Dynamical selection has not been established.
2. **Microscopic consolidation.** The coherent three-sector effective ledger still requires a microscopic explanation of its species content, couplings and degeneracy protection.
3. **Fine-sea splitting.** The Arch2 bulk-equivalent value \(8.952399640212056\times10^{-13}\) is a multiplicity-rescaling estimate. A corresponding microscopic equilibrium has not been demonstrated.
4. **Spectral continuation.** Full-line scalar stability, Dirac resonance widths, continuum doubler behavior and thick-wall response remain unresolved.
5. **M-G3.** Sourced thickness susceptibility, screening and remaining electromagnetic and gravitomagnetic completions remain open.
6. **E06-2.** Probe 54 supplies no independent derivation of live \(4+1\)-dimensional dynamical two-body Newtonian free fall or Millikan hover.

The independent RS2 calculation supports the exterior crossover. It does not close E06-2.

### Final assessment

Retain the asymmetric zero-core-lift mechanism, the finite-box coupled Dirac result, the conditional photon-localization result and the asymmetric thin-wall crossover as scoped scientific findings.

The paired guarded executions establish exact scientific determinism. The structural sweeps establish substantial schema robustness. Neither resolves the physical contradictions admitted by the rehashed evidence validator.

The independently reconstructed geometric counterexample in R4-C1 alone prevents final clearance.

**Critical: 1 | High: 3 | Medium: 5 | Low: 3**

# NOT CLEAR