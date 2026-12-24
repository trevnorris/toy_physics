# S26N / N3a — Independent R3 referee audit

**VERDICT: NEEDS FIX**

**Gate 1: SCOPED PASS**  
**Gate 2: SCOPED PASS**

**Formal registry: 23/23 PASS as implemented**, with two completion conditions requiring inference from the source and saved results.

**Remaining findings: CRITICAL 0 · HIGH 0 · MEDIUM 2 · LOW 3**

Both supplied SHA-256 hashes match exactly. I inspected only the three authorized files, using read-only Python, AST and JSON inspection. I did not execute the benchmark, modify files or create commits.

References below use `P` for the Python source, `J` for the JSON and `R2` for the previous review.

## 1. R2 disposition audit

| R2 finding | Disposition | Independent finding |
|---|---|---|
| H1 | **FIXED** | Both EIH coefficients are derived symbolically and applied throughout infall. `P:1685–1723,3001–3028` · `J:1297–1310` |
| H2 | **FIXED within scope** | Both slab and N2 predictors use the same isolated tidal gravitational mass for each preparation. Coarse and fine N2 keys are correctly separated. `P:2950–2994,3038–3049,3745–3749` · `J:892–1070` |
| M1 | **FIXED** | All metric velocities are zeroed. Both metric RHS components are frozen. Independent static curvature agrees to \(5.860173689009806\times10^{-5}\). `P:585–590,881,3423–3425,3469–3487` · `J:1746–2079` |
| M2 | **FIXED within scope** | Identical stationary lump, predictor and spacing are used. Raw padding gates reproduce. The physical-edge reporting requires clarification. `P:2644–2651,3629–3632,3772–3788` · `J:1364–1383` |
| M3 | **PARTIALLY FIXED** | Fourth-order spatial currents, outer-current monitoring and regulator consistency are implemented. Charge quadrature remains lower-order and charge loss remains measurable. `P:2614–2617,2735,3165–3271` |
| M4 | **PARTIALLY FIXED** | Odd-\(g_{tx}\) handling is corrected. Direct live parity projection exists, but a newly introduced timing defect compromises the comparison. `P:2221–2250,3488–3495` · `J:101–155` |
| M5 | **FIXED within scope** | Joint matching-radius, RK4-step, mass-grid and quadrature refinement is supplied. It establishes empirical numerical sensitivity at three radii. `P:1969–2000` · `J:400–430` |
| M6 | **PARTIALLY FIXED** | Complete sampled live histories are saved. Native predictor grids and the unshifted full-x history are discarded, preventing exact reproduction of every fit. `P:3099,3643–3649,3726–3742,4044–4057` |
| L1 | **PARTIALLY FIXED** | Post-update Newton residuals and missing-\(t5\) handling are corrected. Some positive 2D completion checks and standalone saved completion evidence remain incomplete. `P:2591–2594,2914–2933,3942–3960` |
| L2 | **PARTIALLY FIXED** | Actual growth-fit timestamps are used correctly. The switched-gauge initial mismatch persists, and the new parity measurement has inconsistent timestamps. `P:2221–2269,2873–2877` · `J:101–155,730–766` |

**Disposition total: 5 fixed within the stated scope, 5 partially fixed, 0 untouched.**

## 2. Remaining defects

### MEDIUM — R3-M1. Exact independent predictor refitting remains impossible

`P:3016–3036,3070,3099,3645–3649,3700–3741` · `J:3906–5964,9849–11907`

The benchmark generates **3,526 native predictor samples** at \(\Delta t=0.02\). It subsequently:

1. Fits the predictor on its native proper-time grid.
2. Interpolates its tide onto the measured evolution grid.
3. Saves only the interpolated predictor values.

The native arrays are explicitly removed at `P:3099`.

Consequently, independently applying the registered fitting procedure to the saved histories gives different predictor coefficients.

| Fine primary quantity | Saved summary | Independent saved-history refit |
|---|---:|---:|
| Measured \(\Lambda\) | 0.08630214064717648 | 0.08630214064717298 |
| Predicted \(\Lambda\) | 0.08694026719022685 | 0.08686595383756225 |
| \(\Lambda\) ratio | 0.9926601727407377 | 0.9935093881379166 |
| Predicted \(E_0\) | −0.0017471331899112134 | −0.0017471964874139895 |
| \(E_0\) ratio | 0.9974002190606914 | 0.9973640852064951 |
| Uncorrected \(\Lambda\) ratio | 1.006741665977837 | 1.0076208400441582 |

The discrepancy is consistent with different sampling and least-squares weighting. It does not reverse the main registered conclusion.

I independently reconstructed the uncorrected predictor approximately by interpolating its saved samples back onto the native clock, including accumulated floating-point endpoint selection. The recovered coarse and fine predicted \(\Lambda\) values agree with their summaries to approximately \(5\times10^{-9}\) relative. This corroborates the explanation.

The unshifted full-x control also lacks its own saved history and completion status.

**Required correction:** Preserve the native \((t,a,\tau,E)\) predictor arrays and the unshifted full-x result, or perform and report fits directly on the saved common grid.

### MEDIUM — R3-M2. Live anti-reflection projections are taken at different times

`P:2203–2250` · `J:101–155`

The stability loop records a sample before evolving:

```python
if not math.isfinite(a) or a > 0.05:
    break
S.evolve(u, dt, m)
```

The parity projection is performed **after** this loop. The final iteration can therefore advance the fields beyond the last recorded timestamp.

I independently reconstructed the initial maximum perturbations from the specified grid and seed.

| Quantity | Coarse | Fine |
|---|---:|---:|
| Initial maximum | 1.2077364221048312e-08 | 1.2055979880128135e-08 |
| Last recorded perturbation | 0.05990939278054675 | 0.009392198330624194 |
| Last recorded time | 59.904 | 59.904 |
| Actual projection time | **59.904** | **69.888** |
| Saved anti-reflection fraction | 0.9989431576413509 | 0.9985724209767916 |

The coarse evolution crosses the stopping threshold and breaks. The fine evolution advances another 9.984 before projection.

The parity decomposition itself is mathematically correct. Both resulting states are overwhelmingly anti-reflection dominated. Their projections do not constitute a same-time refinement comparison.

The growth rates independently reproduce:

\[
s_c=0.3199350839324092,\qquad
s_f=0.26481240751788027.
\]

Their registered ratio is **0.8277066843154519**.

Both sample intervals are 9.984. R2's proposed timing adjustment to only the fine rate was incorrect.

The live projection also remains a parity-sector measurement. It does not uniquely identify the selected one-dimensional pencil eigenvector.

**Required correction:** Project the recorded state before advancing, save the projection timestamp, and qualify the eigenbranch identification.

### LOW — R3-L1. Charge accuracy remains overstated

`P:2596–2617,3165–3271,3985–3993`

The fourth-order stretched-coordinate spatial derivatives are correct. The ADM lapse, shift, determinant, species reconstruction and outer-current expressions are consistent.

However, the integrated charge still uses `np.gradient` volume weights. The isolated and live quadratures have different symmetry-boundary treatments.

| Preparation | Independently recovered final charge ratio |
|---|---:|
| Coarse \(a_0=4\) | 0.9904186442700428 |
| Fine \(a_0=4\) | 0.9976195360205784 |
| Padded coarse | 0.9904109665181774 |
| Coarse \(a_0=5\) | 0.9889331421073295 |

The fine absolute charge change is **0.05412799203968888**. Its reported maximum sampled outer flux multiplied by the duration is only **1.3549837194512178e-20**.

The sampled exterior current cannot explain the observed charge change. The evidence supports numerical charge loss, with substantial improvement under refinement. The registered tolerances pass.

The description “exact 4th-order ADM Noether charge” should distinguish the continuum expression, spatial derivative order, integration accuracy and measured conservation error.

### LOW — R3-L2. Completion and negative-control qualifications remain incomplete

`P:2591–2594,2914–2933,3942–3960` · `J:581–804,1125–1207`

Newton exhaustion now checks the post-update finite residual, although it accepts a relaxed \(10^{-9}\) threshold for the default \(10^{-10}\) tolerance. All three saved stationary solutions satisfy the tighter tolerance.

The `t5` fallback is removed. G1_13 still does not explicitly require both positive edge-drift runs to complete. Both saved runs did reach 60.0.

The slab-reference switched-gauge control starts with

\[
C_{\rm rms}=0.004927393336670424
\]

against a baseline of

\[
4.82556092834544\times10^{-6}.
\]

Its subsequent failure is a useful mismatched-gauge negative control. It does not isolate instability growth from a constraint-compatible stationary preparation.

### LOW — R3-L3. Precision and reporting qualifications

`P:65–67,2952–2955,3536–3537,3833–3845,4058–4067` · `J:1364–1383,12122`

- `physical_edges` contains the outermost interior **cell centers**. The reconstructed geometric faces do exceed 88, so the face claim is recoverable.
- The actual primary endpoint is 70.08, exceeding the stated \(t\le70\) duration slightly.
- The flat gravitational-mass cross-check differs by **0.02655661627086747%**, exceeding the source comment's 0.02%.
- `end_tide_over_4D_slab` divides by the measured coarse slab endpoint. The saved value is **0.23771606716419016**. Division by the frozen slab prediction instead gives **0.2304364507095794**. Both pass the 0.30 threshold.

These discrepancies do not change the physical discrimination.

## 3. Independent numerical reproduction

I independently fitted

\[
\log(-E)=b_0+b_1\tau^2+b_2\tau^4,
\qquad
E_0=-e^{b_0},\qquad
\Lambda=b_1e^{-b_0},
\]

using centered covariance regression, independently of the benchmark's `np.polyfit` implementation.

All five long histories contain 147 samples. The shifted and frozen histories contain 64 samples each. All seven histories have increasing proper time and the expected coordinate-time spacing.

### Measured fits

| Preparation | Independent \(\Lambda\) | Independent \(E_0\) |
|---|---:|---:|
| Coarse \(a_0=4\) | 0.0845133968338268 | −0.0017500959898962866 |
| Fine \(a_0=4\) | 0.08630214064717298 | −0.0017425910263456552 |
| Padded coarse | 0.08441248145457084 | −0.0017503100823089235 |
| Coarse \(a_0=5\) | 0.08648198239306032 | −0.000841465973190456 |
| Flat control | 0.03983073422444622 | −0.0009132227430844492 |

Every available measured summary agrees to floating-point precision.

The actual fine initial tide ratio is **1.0196261044350186**. The fitted intercept ratio is **0.9974002190606914**. The revised output distinguishes them correctly.

### Complete-window residuals

These quantities use the saved interpolated predictions and reproduce directly.

| Preparation | Six-sample end ratio | Maximum relative error | RMS relative error |
|---|---:|---:|---:|
| Coarse | 0.9693768429645828 | 0.03161535377558833 | 0.01628770246319223 |
| Fine | 0.9915553600315151 | 0.008612699873383756 | 0.005269111246726825 |
| Padded | 0.9694732571908591 | 0.031543328999189435 | 0.01626816077787732 |
| \(a_0=5\) | 0.974138592836905 | 0.026995045941548113 | 0.015199920628436205 |

### Corrected versus uncorrected predictions

The following comparison uses the saved native-fit coefficients for the first two rows and independent history calculations for the remaining rows.

| Quantity | Coarse corrected | Coarse 0PN | Fine corrected | Fine 0PN |
|---|---:|---:|---:|---:|
| \(\Lambda\) ratio | 0.975471 | 0.989401 | 0.992660 | 1.006742 |
| \(E_0\) ratio | 0.994491 | 0.983197 | 0.997400 | 0.986143 |
| End ratio | 0.969377 | 0.965442 | 0.991555 | 0.987491 |
| Maximum error | 0.031615 | 0.035065 | 0.008613 | 0.015630 |
| RMS error | 0.016288 | 0.024306 | 0.005269 | 0.014213 |

The correction improves the fine maximum residual by **0.007017794100499741**.

The uncorrected model retains nonlinear isolated profiles. Its “0PN” designation describes removal of explicit interaction and clock corrections.

### Independent analytic N2 verification

The flat predictor admits the independent solution

\[
\omega^2=\frac{\mu}{8a_0^4},\qquad
a(t)=a_0\sqrt{1-\omega^2t^2},
\]

\[
\tau(t)=t-\frac{\mu}{a_0^2\omega}
\operatorname{artanh}(\omega t),
\qquad E=-\frac{6\mu}{a^4}.
\]

I reconstructed its native grid from the saved gravitational masses. The maximum relative discrepancy across all three saved N2 prediction histories is **1.865174681370263e-14**.

| Quantity | Coarse | Fine |
|---|---:|---:|
| N2 fitted \(\Lambda\) | 0.04180587765496071 | 0.04180546751477809 |
| Measured/N2 \(\Lambda\) | 2.0215673387208124 | 2.064374489214012 |
| Measured/N2 \(E_0\) | 1.7999341704602967 | 1.80331086474292 |
| N2/slab \(\Lambda\) | 0.48253184495119583 | 0.4808527609342053 |
| N2/slab end tide | 0.2501637922303604 | 0.25149885503676467 |
| Measured/N2 end tide | 3.874968612851629 | 3.942583992625204 |

The independently recovered flat-control \(\Lambda\) ratio is **0.9528926657705284**, agreeing with the saved **0.9528926657706792**.

### Raw causal padding

`P:3772–3788` · `J:1364–1383`

| Quantity | Independent relative difference |
|---|---:|
| Raw measured \(\Lambda\) | 0.001194075531650802 |
| Raw fitted \(E_0\) | 0.0001223318114394354 |
| Raw initial tide | 0.004706958600975919 |
| Raw six-sample endpoint | 0.0006969313328051285 |
| Registered window maximum | 0.0006817812211770333 |
| Maximum pointwise relative difference | 0.0007664554323932633 |

All registered comparisons reproduce within floating-point tolerance.

The registered window statistic divides the maximum absolute difference by the maximum reference magnitude. The stricter pointwise statistic also passes.

### Conditional Richardson extrapolation

Using

\[
X_\infty=\frac{256X_f-81X_c}{175},
\]

I obtain:

| Quantity | From saved fit summaries | From common-grid refits |
|---|---:|---:|
| Corrected \(\Lambda\) ratio | 1.0006164810988838 | 1.0014503752510882 |
| Corrected \(E_0\) ratio | 0.9987466150257289 | 0.9987119257551853 |
| Corrected end ratio | 1.0018208450739239 | 1.0018208450739239 |
| Uncorrected \(\Lambda\) ratio | 1.0147677744030346 | 1.0156455673994467 |
| Uncorrected \(E_0\) ratio | 0.9875060260258514 | 0.9874707463533655 |
| Uncorrected end ratio | 0.9976974003599428 | 0.9976974003599431 |

Both fitting conventions support the corrected extrapolation thresholds.

| Constraint | Endpoint drop | Window drop |
|---|---:|---:|
| GH | 2.811648191722956 | 2.9320209685037915 |
| ADM H | 3.5617328658492275 | 2.8903256678512474 |
| ADM M | 2.641969777633038 | 3.0207636947459364 |

All six constraint drops reproduce independently.

The extrapolation remains conditional. There are only two live resolutions, and the stationary radial spacing remains 0.18 at both resolutions. Fourth-order convergence of the complete prediction pipeline has not been established.

## 4. Independent formal registry evaluation

`P:3848–4017` · `J:11999–12115`

I independently evaluated the numerical predicates before comparing them with the stored Boolean flags.

| Check | Result | Principal evidence |
|---|---|---|
| G1_01 | PASS | Cartesian maximum \(3.584355035002318\times10^{-13}\) |
| G1_02 | PASS | Stencil order 4.014589669318776 |
| G1_03 | PASS | Both EIH coefficients, potential derivative and pure-gauge identities |
| G1_04 | PASS | Tensor minimum within tolerance, positive scalar, box scaling |
| G1_05 | PASS | Spectral \(\Phi\) discrepancy 6.19404535892329e-05 |
| G1_06 | PASS | Endpoint \(\gamma=0.9999443526184192\), corrected coupling |
| G1_07 | PASS | BVP, pencil, wave-map and live slab-reference thresholds |
| G1_08 | PASS | Registered parity, box, growth and boundedness thresholds |
| G1_09 | PASS | Packet maximum error 0.0043748411544474045 |
| G1_10 | PASS | Regularized loss 0.0009226925380365625 |
| G1_11 | PASS | Pull and both slosh thresholds |
| G1_12 | PASS | Far tide, coupling sweep and larger-box difference |
| G1_13 | PASS | Required \(t5\) samples, drift and negative controls |
| G2_01 | PASS* | Fine initial \(H=1.356916658142138\times10^{-11}\) |
| G2_02 | PASS | All four registered constraint-drop thresholds |
| G2_03 | PASS | Fine \(\Lambda\) ratio 0.9926601727407377 |
| G2_04 | PASS | Maximum window residual 0.008612699873383756 |
| G2_05 | PASS | Charge, binding, flux and window spread 0.0005763351540790662 |
| G2_06 | PASS | Measured exponent 3.2816558469027366 |
| G2_07 | PASS* | Half/full, odd symmetry and shifted-registry thresholds |
| G2_08 | PASS | Flat/N2 \(\Lambda\) ratio 0.9528926657706792 |
| G2_09 | PASS | Zero velocity, static curvature agreement and zero drift |
| G2_10 | PASS | Physical-edge and all four raw thresholds |

\* **21 predicates are directly reconstructible from saved component fields.** G2_01 and G2_07 additionally require the omitted unshifted full-x completion status. The saved aggregate `completed=True`, finite half/full comparison and source termination logic support its successful completion. The source retains a nonfinite terminating tide, which would invalidate that finite comparison.

Thus the **23/23 result is internally consistent**, although the JSON lacks two independently inspectable completion operands.

## 5. Permanent Gate 1 — Bare-parameter consistency

### Gate 1: SCOPED PASS

#### Bare parameters and action

The stationary and live primary preparations consistently use

\[
k=1,\quad R=1,\quad
\mathrm{cpl}=0.02,\quad
g_b=5,\quad\delta=0.1.
\]

The explicit flat alternative uses \(k=g_b=0\) and \(\mathrm{cpl}=0.013695\).

The regulated potential and variational derivative are

\[
U=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Gs,
\]

\[
U'=\frac{-\ln(s+\epsilon)+\epsilon/(s+\epsilon)}{R^2}+G.
\]

The engine, manufactured reference, energy functional and fair-pull action consistently use \(\epsilon=10^{-12}\).

`P:162,453–455,485–488,1363–1365,2605–2608,2735`

#### Independent EIH derivation

For equal radial masses, the implemented reduced Lagrangian becomes

\[
L=2v^2+\frac ma+\frac12v^4+
7\frac ma v^2-\frac{m^2}{2a^2}.
\]

The Euler–Lagrange equation through 1PN gives

\[
\ddot a=-\frac{m}{4a^2}
\left(1-\frac{9m}{2a}-\frac{17}{2}v^2\right).
\]

Dividing by the isolated static harmonic acceleration gives

\[
\boxed{
\frac{-\ddot a}{g_1(2a)}
=1-\frac{5m}{2a}-\frac{17}{2}v^2
}
\]

through the stated order.

Both coefficients are correct and applied at every RK4 stage. The accompanying midpoint tidal and clock corrections are consistent with the stated four-dimensional weak-field approximation.

#### Gravitational mass

The thick-kink normalization is

\[
\int_{-\infty}^{\infty}\Omega^3 dz=\frac2k,
\qquad G_4=\frac{kG_5}{2}.
\]

The resulting common conversion is

\[
\kappa_5M_{\rm grav}=\frac{16\pi m}{k},
\qquad
\mu_5=\frac{16m}{3\pi k}.
\]

| Preparation | \(m\) from isolated tide | \(\mu_5\) | \(\kappa_5M_{\rm grav}\) |
|---|---:|---:|---:|
| Coarse | 0.0244362503821531 | 0.04148426708214275 | 1.2282999149096472 |
| Fine | 0.024285909785497994 | 0.0412290409583556 | 1.2207429722858394 |
| Flat | — | 0.039263521922307684 | 1.1625462863000293 |

The old background-energy mass inconsistency is eliminated from the competing predictions.

The acceleration-derived mass estimates differ from their tidal counterparts by approximately 0.890% coarse, 0.173% fine and 0.0266% flat. These are finite-radius estimates. The relevant extraction radii are approximately 13.8929 and 10.1616.

The comparison establishes a consistent mass prescription. It does not independently establish sub-percent asymptotic mass accuracy.

#### Prediction freezing

`P:3038–3102,3617–3646`

All eight G1 predictions are generated before G2 begins. The corresponding prepared objects and comparator keys are correctly selected. I find no runtime G2-to-G1 fitting loop or silent primary coupling override.

**Gate qualification:** The benchmark passes as a frozen, isolated-profile-based weak-field comparison with the complete equal-mass four-dimensional harmonic EIH interaction correction. A first-principles warped-slab two-body 1PN derivation and historical freedom from tuning remain unestablished.

## 6. Permanent Gate 2 — Coordinate, slicing, gauge, topology and lattice invariance

### Gate 2: SCOPED PASS

#### Symmetric midpoint observable

`P:582–590,3438–3457,3488–3512`

The geometrically specified midpoint sectional curvature and clock are correct:

\[
\boxed{E=\frac{R_{txtx}}{g_{tx}^2-g_{tt}g_{xx}}},
\qquad
\boxed{d\tau=\sqrt{-g_{tt}}\,dt}.
\]

At the symmetric wall midpoint, the direct conformal corrections involving \(L'\) vanish. There is no missing direct \(L''(0)\) contribution to this curvature component.

The observer has a geometric identification through the reflection symmetries. The shifted run tests numerical registry sensitivity of that identification.

#### Truly static frozen control

`P:585–590,881,3423–3425,3469–3487` · `J:1746–2079`

With all metric time derivatives zero and midpoint spatial gradients vanishing by symmetry,

\[
E_{\rm static}=
\frac{\partial_x^2g_{tt}}{2g_{tt}g_{xx}}.
\]

| Diagnostic | Result |
|---|---:|
| Maximum stored metric velocity | 0 |
| Compiled curvature | −0.0017688838869170174 |
| Independent static curvature | −0.0017687802333231678 |
| Relative discrepancy | 5.860173689009806e-05 |
| Maximum temporal drift | 0 |
| Independent fitted \(\Lambda\) | 0 |

All 64 saved tidal samples are identical. The frozen proper-time history is linear to \(2.31\times10^{-14}\) absolute numerical precision.

**The R2 frozen-curvature defect is resolved.**

#### Causal padding

The physical interior-center coordinates and independently reconstructed grid faces are:

| Nominal box | Coordinate | Last interior center | Geometric face |
|---|---|---:|---:|
| 60 | \(z\) | 56.808745 | 59.128562 |
| 60 | \(\rho\) | 58.761422 | 60.375327 |
| 60 | \(x\) | 58.249575 | 59.250105 |
| 90 | \(z\) | 84.763146 | 88.223339 |
| 90 | \(\rho\) | 85.836432 | 88.189516 |
| 90 | \(x\) | 87.561289 | 89.057578 |

The minimum padded interior coordinate is **84.76314573530829**, satisfying the requested \(84.7>74\) comparison and exceeding the actual endpoint requirement \(70.08+4\).

Identical isolated preparation and the independently reproduced raw differences provide convincing finite-duration boundary robustness.

A rigorous causal guarantee would additionally require an evolved characteristic-speed bound. The elliptic initial-data correction also remains domain dependent, as reflected in the initial tide discrepancy.

#### Gauge and parity

The following evidence is favorable:

- Reflection-restricted peak perturbation ratio **1.7484122660621897**.
- Final reflection-restricted ratio **0.3590787848216566**.
- Maximum selected pencil parity defect **1.9329863570406826e-10**.
- Pencil box discrepancy **4.524069320781289e-06**.
- Fine/coarse live growth-rate ratio **0.8277066843154519**.

The live projection timing defect identified in R3-M2 limits the stronger branch-identification claim. Reflection-restricted finite-duration stability remains supported.

#### Lattice registry and odd symmetry

| Diagnostic | Result |
|---|---:|
| Half-x odd ghost defect | 0 |
| Half/full normalized maximum tide difference | 2.689955277185715e-11 |
| Registry shift | 0.0999 |
| Independently refitted shifted \(\Lambda\) difference | 0.00020358978224734817 |
| Independently refitted shifted \(E_0\) difference | 1.4453080622445676e-05 |
| Shifted maximum normalized tide difference | 0.00015557971585954795 |

The half-x odd-ghost check correctly verifies enforcement of the prescribed reflection. Its zero is structurally enforced by ghost construction. The independent full-x comparison supplies additional supporting evidence.

The original even extrapolation of an odd field is gone.

#### Noncompact Z-edge sensitivity

`P:2846–2860` · `J:1108–1124`

| Actual Z edge | \(G_4/(kG_5/2)\) |
|---:|---:|
| 9.97516340345394 | 0.9906679346638201 |
| 19.440616285699193 | 1.0128078158214067 |
| 57.380034670806694 | 1.013846330388681 |

The larger-box absolute difference is **0.00103851456727444**. The smallest-to-largest difference is **0.023178395724861023**.

The registered larger-box criterion passes. This supports static noncompact-domain convergence over the tested range. General topology independence and arbitrary slicing or gauge independence have not been demonstrated.

## 7. Static hygiene

| Check | Result |
|---|---:|
| Supplied SHA-256 hashes matching | 2/2 |
| AST `Assert` nodes | 0 |
| `_scratch` file reads | 0 |
| Undeclared persistent benchmark output paths | 0 |
| Audit writes | 0 |
| Commits created | 0 |

The benchmark's intended writes are temporary C compilation products and the designated result JSON.

---

## Final decision

The two R2 high-severity physics findings are resolved within the qualified benchmark. The corrected EIH prescription, common gravitational-mass comparison, frozen curvature, raw padding robustness and discrimination against N2 survive independent inspection.

Two medium-severity defects prevent clearance of the submitted artifacts:

1. Native predictor histories are missing despite the exact-refitting claim.
2. Live coarse and fine parity projections are evaluated at different physical times.

Neither defect presently overturns the main infall result. Both affect evidence explicitly claimed by this revision.

**Literal scope statement:** The supplied artifacts support finite-duration, reflection-symmetric, weak-field gravitational infall of closed bound lumps on the specified thick-brane background. The observed midpoint tidal evolution agrees with the frozen isolated-profile predictor incorporating the four-dimensional harmonic 1PN interaction correction and strongly discriminates against the tested flat-five-dimensional comparator. The evidence supports robustness under the tested resolution, domain-padding and lattice-registry changes. Exact independent reproduction of all predictor fits, synchronized live parity refinement, unrestricted gauge and topology independence, and a draining-mouth 0PN derivation remain unestablished.

**Gate 1: SCOPED PASS**  
**Gate 2: SCOPED PASS**

**VERDICT: NEEDS FIX**