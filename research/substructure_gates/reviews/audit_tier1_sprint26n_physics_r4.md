# S26N / N3a — Independent R4 audit

**VERDICT: SCOPED CLEAR**

**Gate 1: SCOPED PASS**  
**Gate 2: SCOPED PASS**

**Formal registry: 23/23 PASS independently reproduced, zero missing operands.**

**Remaining findings: CRITICAL 0 · HIGH 0 · MEDIUM 0 · LOW 3**

Both supplied SHA-256 hashes match exactly. I inspected only the three authorized files using read-only Python, AST and JSON inspection. I did not execute the benchmark, modify files or create commits.

References below use `P` for the Python source and `J` for the JSON.

## 1. R3 disposition audit

| R3 finding | Disposition | Independent determination |
|---|---|---|
| R3-M1 | **FIXED within G2 scope** | All scored measurements and predictors use the saved common proper-time grid. All corresponding fits reproduce exactly. The unshifted full-x history and completion status are present. Separate G1 native-grid summaries retain a reporting limitation. `P:3664–3773,3820–3832` · `J:1788–1906,4027–12181` |
| R3-M2 | **FIXED** | Projection occurs before advancement and termination. Both timestamps are exactly 59.904. The output correctly limits the identification to the parity sector. `P:2225–2261,2363–2370` · `J:101–176` |
| R3-L1 | **PARTIALLY FIXED** | The charge function now documents the continuum expression, fourth-order spatial derivatives and `np.gradient` weights. Other source descriptions still overstate integration accuracy. `P:61–62,2626–2629,3180–3218,3516,4030` |
| R3-L2 | **FIXED** | Newton exhaustion uses the requested tolerance. Both positive drift runs must complete. The switched-gauge negative control is explicitly qualified. `P:2603–2606,2958–2961,3976–3999` · `J:774,1158–1241,1242–1274` |
| R3-L3 | **FIXED** | Interior centers and geometric faces are distinguished, actual duration is reported, the flat-mass discrepancy is corrected, and both flat-control endpoint denominators are saved and gated. `P:2969,3552–3565,3867–3878,4042,4053–4062` · `J:1397–1426,2251–2252,12308` |

**Disposition total: four fixed within the stated scope, one partially fixed.**

I found no new mathematical or numerical regression in the R3 corrections.

## 2. Remaining findings

### LOW — R4-L1. Charge accuracy is still overstated in several descriptions

`P:61–62,2626–2629,3180–3218,3258–3278,3516,4030`

The fourth-order stretched-coordinate spatial derivatives and ADM charge integrand are consistent. The volume quadrature remains lower-order. The isolated and live implementations also retain different symmetry-boundary weight treatments.

Independently recovered charge ratios are:

| Preparation | Final/initial charge |
|---|---:|
| Coarse \(a_0=4\) | 0.9904186442700428 |
| Fine \(a_0=4\) | 0.9976195360205784 |
| Padded coarse | 0.9904109665181774 |
| Coarse \(a_0=5\) | 0.9889331421073295 |

The fine absolute charge change is **0.05412799203968888**. The maximum sampled exterior-current diagnostic multiplied by the duration is **1.3549837194512178e-20**.

The exterior-current diagnostic samples outermost interior centers, despite comments describing physical faces. Its small value supports numerical charge loss as the explanation, subject to the limitations of discrete sampling.

All registered charge tolerances pass. The remaining defect concerns the description of numerical accuracy and conservation.

### LOW — R4-L2. Separate G1 native-grid fit summaries remain independently unrecoverable for slab predictors

`P:3064–3085,3114,3668–3671` · `J:925–1102,10001–10003`

The G2 correction genuinely resolves R3-M1. However, G1 still publishes `Lambda_tau8_to_end` and `E0_fit` computed on the native predictor grid while discarding `_arrays`.

For example:

| Fine slab quantity | G1 native-grid summary | G2 common-grid refit |
|---|---:|---:|
| Predicted \(\Lambda\) | 0.08699125341809584 | 0.08686595383756546 |
| Predicted \(E_0\) | −0.001747066449782817 | −0.001747196487413985 |

These describe different sampling conventions and endpoints. Every registered G2 score uses the reproducible common-grid convention.

For complete archival reproducibility, label the G1 quantities explicitly as native-grid diagnostics and preserve their arrays, or omit those redundant fit summaries.

### LOW — R4-L3. The flat-5D clock is described as exact

`P:3024–3026`

Given the stated linearized metric,

\[
g_{tt}=-1+\frac{2\mu}{a^2},
\]

the corresponding clock is

\[
\frac{d\tau}{dt}
=\sqrt{1-\frac{2\mu}{a^2}}
=1-\frac{\mu}{a^2}
+O\!\left(\frac{\mu^2}{a^4}\right).
\]

The implemented expression is the correct first-order weak-field approximation. The source comment calling it exact is inaccurate.

This terminology issue does not invalidate the registered weak-field comparator.

## 3. Exact independent numerical reproduction

I inspected all **885 saved evolution samples** across eight histories.

| History | Samples | Actual endpoint |
|---|---:|---:|
| Coarse \(a_0=4\) | 147 | 70.08 |
| Fine \(a_0=4\) | 147 | 70.08 |
| Padded coarse | 147 | 70.08 |
| Coarse \(a_0=5\) | 147 | 70.08 |
| Flat control | 147 | 70.08 |
| Shifted full-x | 64 | 30.240000000000002 |
| Frozen metric | 64 | 30.240000000000002 |
| Unshifted full-x | 22 | 10.08 |

Every history has finite saved values, strictly increasing proper time, the expected coordinate-time grid and successful completion.

I independently implemented the registered regression

\[
\log(-E)=b_0+b_1\tau^2+b_2\tau^4,
\qquad
E_0=-e^{b_0},
\qquad
\Lambda=b_1e^{-b_0}.
\]

I also implemented a separate centered, orthogonalized least-squares calculation to check the regression independently of `np.polyfit`.

**All 163 tested saved-field comparisons matched exactly.** Across 27 regression evaluations, the independent orthogonalized calculation differed by at most:

- \(\Lambda\): \(9.880984919163893\times10^{-15}\)
- \(E_0\): \(1.8648277366750676\times10^{-17}\)

### 3.1 Measured and predicted fits

| Preparation | Measured \(\Lambda\) | Predicted \(\Lambda\) | Ratio |
|---|---:|---:|---:|
| Coarse | 0.08451339683382202 | 0.08656029377045661 | 0.9763529344983206 |
| Fine | 0.08630214064717648 | 0.08686595383756546 | 0.9935093881379202 |
| Padded | 0.08441248145457136 | 0.08655527118345421 | 0.9752436830295269 |
| \(a_0=5\) | 0.08648198239305901 | 0.09187564811316516 | 0.9412938484693718 |
| Flat/N2 | 0.03983073422443835 | 0.041798977321903324 | 0.9529116924965151 |

| Preparation | Measured \(E_0\) | Predicted \(E_0\) | Ratio |
|---|---:|---:|---:|
| Coarse | −0.0017500959898962927 | −0.0017598595427743555 | 0.9944520840210515 |
| Fine | −0.001742591026345649 | −0.001747196487413985 | 0.9973640852064941 |
| Padded | −0.0017503100823089313 | −0.001759866168230856 | 0.9945699928242093 |
| \(a_0=5\) | −0.000841465973190456 | −0.0008463476721072371 | 0.994232040711323 |
| Flat/N2 | −0.0009132227430844565 | −0.0009202590130935197 | 0.9923540330396653 |

The actual fine initial tide ratio is **1.0196261044350186**. Its fitted intercept ratio is **0.9973640852064941**. These quantities are correctly distinguished.

### 3.2 Complete-window residuals

The registered window contains 130 samples in each long history. Endpoint ratios use the ratio of the final six-sample means.

| Preparation | End ratio | Maximum relative error | RMS relative error |
|---|---:|---:|---:|
| Coarse | 0.9693768429645828 | 0.03161535377558833 | 0.01628770246319223 |
| Fine | 0.9915553600315151 | 0.008612699873383756 | 0.005269111246726825 |
| Padded | 0.9694732571908591 | 0.031543328999189435 | 0.01626816077787732 |
| \(a_0=5\) | 0.974138592836905 | 0.026995045941548113 | 0.015199920628436205 |
| Flat/N2 | 0.9800425362740522 | 0.020309364351210557 | 0.01261587531697091 |

The flat residuals are independently derived from the saved history. Its compact control summary omits these particular fields.

### 3.3 Uncorrected 0PN comparison

`P:3723–3734` · `J:6212–6220,12173–12181`

| Quantity | Coarse | Fine |
|---|---:|---:|
| Predicted \(\Lambda\) | 0.08534263140253533 | 0.08564942011659485 |
| Predicted \(E_0\) | −0.001780072506773959 | −0.0017671423194282959 |
| \(\Lambda\) ratio | 0.9902834661284106 | 1.0076208400441367 |
| \(E_0\) ratio | 0.9831599461462427 | 0.9861067822253333 |
| End ratio | 0.965441598906688 | 0.9874914631813739 |
| Maximum error | 0.03506508674256503 | 0.015630493973883497 |
| RMS error | 0.02430568032706438 | 0.014213449736907307 |

Every saved comparison reproduces exactly. The RMS values are additional independent calculations.

The correction improves the fine maximum residual by **0.007017794100499741** and substantially reduces the RMS residual.

The uncorrected prescription retains nonlinear isolated profiles. Its 0PN designation refers to removing the explicit interaction and clock corrections.

### 3.4 Independent N2 comparator verification

I independently reconstructed the analytic solution of the implemented N2 equations:

\[
\omega^2=\frac{\mu}{8a_0^4},\qquad
a(t)=a_0\sqrt{1-\omega^2t^2},
\]

\[
\tau(t)=t-\frac{\mu}{a_0^2\omega}
\operatorname{artanh}(\omega t),
\qquad E=-\frac{6\mu}{a^4}.
\]

The maximum relative discrepancy across the three saved interpolated N2 histories is **1.865174681370263e-14**.

A separate RK4 reconstruction reproduced all three native N2 fit pairs and all three interpolated N2 histories exactly.

| Quantity | Coarse | Fine |
|---|---:|---:|
| Predicted N2 \(\Lambda\) | 0.04180503441995942 | 0.04180464566883703 |
| Predicted N2 \(E_0\) | −0.0009723113214637643 | −0.0009663288918972672 |
| Measured/N2 \(\Lambda\) | 2.0216081150616607 | 2.064415073167569 |
| Measured/N2 \(E_0\) | 1.7999337776522173 | 1.8033104887553213 |
| N2/slab \(\Lambda\) | 0.4829585552334118 | 0.4812546667824475 |
| N2/slab \(E_0\) | 0.5524937063619011 | 0.5530739666993749 |
| N2/slab end tide | 0.25016379223036045 | 0.2514988550367647 |
| Measured/N2 end tide | 3.8749686128516285 | 3.9425839926252033 |

The N2 discrimination survives exact independent refitting.

### 3.5 Raw causal padding

`P:3796–3814` · `J:1397–1426`

| Quantity | Independently reproduced relative difference |
|---|---:|
| Raw measured \(\Lambda\) | 0.0011940755315879778 |
| Raw fitted \(E_0\) | 0.0001223318114404262 |
| Raw initial tide | 0.004706958600975882 |
| Raw six-sample endpoint | 0.0006969313328050377 |
| Registered normalized window maximum | 0.0006817812211770333 |
| Maximum pointwise relative difference | 0.000766455432393176 |

All registered raw comparisons reproduce exactly. The stricter pointwise statistic also passes.

### 3.6 Conditional fourth-order Richardson extrapolation

Using the registered floating-point refinement factor and the independently refitted ratios,

\[
X_\infty=\frac{r^4X_f-X_c}{r^4-1},
\qquad r=\frac{0.16}{0.12},
\]

I obtain:

| Extrapolated quantity | Corrected | Uncorrected 0PN |
|---|---:|---:|
| \(\Lambda\) ratio | 1.0014503752511064 | 1.0156455673994158 |
| \(E_0\) ratio | 0.9987119257551847 | 0.9874707463533696 |
| End ratio | 1.0018208450739239 | 0.9976974003599429 |

The corrected entries match the saved Richardson summaries exactly. The uncorrected entries are independent extensions.

| Constraint | Endpoint drop | Window drop |
|---|---:|---:|
| GH | 2.811648191722956 | 2.932020968503792 |
| ADM H | 3.5617328658492275 | 2.8903256678512474 |
| ADM M | 2.641969777633038 | 3.020763694745937 |

All six constraint-drop calculations match exactly.

The extrapolation remains conditional. Two resolutions cannot establish the assumed leading convergence order. The stationary radial spacing also remains 0.18 across preparations.

### 3.7 Window stability and separation scaling

| Fine fitting start | \(\Lambda\) ratio | \(E_0\) ratio |
|---|---:|---:|
| \(\tau=6\) | 0.9933373579363369 | 0.9973909860455764 |
| \(\tau=8\) | 0.9935093881379202 | 0.9973640852064941 |
| \(\tau=12\) | 0.9934793218406236 | 0.9973589975721595 |

The independently reproduced \(\Lambda\) spread is **0.0001720302015832953**.

The two-separation tidal exponent is:

- Measured **3.2816558469027366**
- Predicted **3.280664129307419**

Both reproduce exactly. This supports the specified finite-separation crossover prediction. Two separations alone cannot establish an asymptotic power law.

## 4. Synchronized live anti-reflection verification

`P:2217–2279,2363–2370` · `J:101–176`

The corrected loop records the state and performs the parity projection before checking termination or advancing.

Both independently reconstructed sampling schedules are:

\[
[0,\ 9.984,\ 19.968,\ 29.952,\ 39.936,\ 49.92,\ 59.904].
\]

| Diagnostic | Coarse | Fine |
|---|---:|---:|
| Samples | 7 | 7 |
| Projection time | 59.904 | 59.904 |
| Anti-reflection L2 fraction | 0.9989431576413509 | 0.9999857391225869 |
| Late growth rate | 0.3199350839324094 | 0.2648124075178804 |

**Verified exactly:**

- `t_coarse == t_fine == 59.904`
- `dt_proj == 0.0`
- Fine/coarse growth-rate ratio **0.8277066843154519**

The parity decomposition correctly includes field values and velocities with the appropriate reflection signatures.

The saved time series and source establish synchronization. The underlying field snapshots are unavailable for an independent recomputation of the spatial projection itself.

The revised interpretation correctly distinguishes parity-sector dominance from direct identification of the one-dimensional pencil eigenvector.

**R3-M2 is resolved.**

## 5. Independent formal predicate evaluation

`P:3890–4063` · `J:12185–12301`

I evaluated the predicates directly from their saved component fields before comparing my results with the stored Boolean flags.

| Check | Result | Principal independent evidence |
|---|---|---|
| G1_01 | PASS | Cartesian maximum 3.584355035002318e-13 |
| G1_02 | PASS | Stencil order 4.014589669318776 |
| G1_03 | PASS | Variational identity, bare constraints and both EIH coefficients |
| G1_04 | PASS | Tensor minimum, positive scalar and box scaling |
| G1_05 | PASS | Kernel, spectral, cutoff and numerical refinement thresholds |
| G1_06 | PASS | Asymmetric crossover and finite-thickness coupling |
| G1_07 | PASS | BVP, pencil, wave-map and live instability thresholds |
| G1_08 | PASS | Synchronization, parity, growth, box and boundedness thresholds |
| G1_09 | PASS | Packet prediction and flat-control thresholds |
| G1_10 | PASS | Regularized loss 0.0009226925380365625 |
| G1_11 | PASS | Fair-pull and both slosh thresholds |
| G1_12 | PASS | Far tide, coupling sweep and larger-box agreement |
| G1_13 | PASS | All five required `t5` samples and both completed drift runs |
| G2_01 | PASS | All eight completion operands and fine initial constraints |
| G2_02 | PASS | All four registered constraint-drop thresholds |
| G2_03 | PASS | Fine \(\Lambda\) ratio 0.9935093881379202 |
| G2_04 | PASS | Maximum window residual 0.008612699873383756 |
| G2_05 | PASS | Charge, binding, flux and window spread |
| G2_06 | PASS | Separation exponent 3.2816558469027366 |
| G2_07 | PASS | Full-x completion, odd symmetry and registry shift |
| G2_08 | PASS | Flat/N2 recovery and both slab endpoint denominators |
| G2_09 | PASS | Static curvature, zero velocity and zero tidal drift |
| G2_10 | PASS | Interior centers, geometric faces and all four raw thresholds |

Both 2D drift runs report `t_reached == 60.0` and `terminated_early_blowup == false`.

Their metric-drift reduction factor is **5.776542870577274**. The larger-domain tidal drift is **0.0006307990210954184**.

The unshifted full-x run independently reports `termination_status == "completed"` at \(t=10.08\).

**Registry result: 23/23 PASS, zero missing operands, zero Boolean disagreements.**

## 6. Permanent Gate 1 — Bare-parameter consistency

### Gate 1: SCOPED PASS

`P:199–207,445–490,1686–1723,2481–2497,2662–2665,2971–3086,3643–3660`

The stationary and live primary preparations consistently use

\[
k=1,\quad R=1,\quad
\mathrm{cpl}=0.02,\quad g_b=5,\quad\delta=0.1.
\]

The flat alternative explicitly uses \(k=g_b=0\) and \(\mathrm{cpl}=0.013695\).

The potential and variational derivative agree:

\[
U=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Gs,
\]

\[
U'=\frac{-\ln(s+\epsilon)+\epsilon/(s+\epsilon)}{R^2}+G,
\qquad\epsilon=10^{-12}.
\]

The regulated binding derivative is consistent with the scalar backreaction.

### Independent EIH and mass verification

The equal-mass radial reduced Lagrangian gives

\[
\ddot a=-\frac{m}{4a^2}
\left(1-\frac{9m}{2a}-\frac{17}{2}v^2\right).
\]

Dividing by the isolated harmonic-coordinate acceleration through the same order gives

\[
\boxed{
\frac{-\ddot a}{g_1(2a)}
=1-\frac{5m}{2a}-\frac{17}{2}v^2
}.
\]

Both coefficients are correct and applied throughout the predictor integration.

The exact thick-kink normalization yields

\[
G_4=\frac{kG_5}{2},\qquad
\kappa_5 M_{\rm grav}=\frac{16\pi m}{k},
\qquad
\mu_5=\frac{16m}{3\pi k}.
\]

| Preparation | Isolated \(m\) | \(\mu_5\) | \(\kappa_5M_{\rm grav}\) |
|---|---:|---:|---:|
| Coarse | 0.0244362503821531 | 0.04148426708214275 | 1.2282999149096472 |
| Fine | 0.024285909785497994 | 0.0412290409583556 | 1.2207429722858394 |
| Flat | — | 0.039263521922307684 | 1.1625462863000293 |

The corresponding corrected, uncorrected and N2 comparator records share identical mass prescriptions for each primary preparation.

The independently calculated flat acceleration-versus-tidal mass discrepancy is **0.026556616270867472%**, consistent with the revised approximate 0.03% description.

All eight predictor trajectories are generated before G2. The subsequent common-grid interpolation and fitting use the measured sampling clock without adjusting physical parameters.

**Scope qualification:** The benchmark establishes internal bare-parameter consistency for the specified isolated-profile weak-field construction. Finite-radius mass extraction, historical independence from tuning, and a first-principles warped-slab two-body 1PN derivation remain outside this clearance.

## 7. Permanent Gate 2 — Coordinate, slicing, gauge, topology and lattice-registry invariance

### Gate 2: SCOPED PASS

The symmetric midpoint observable is correctly constructed as

\[
E=\frac{R_{txtx}}{g_{tx}^2-g_{tt}g_{xx}},
\qquad
d\tau=\sqrt{-g_{tt}}\,dt.
\]

At the symmetric wall midpoint, the direct conformal corrections involving \(L'\) vanish. The \(txtx\) component has no missing direct \(L''(0)\) term.

### Frozen geometry, reflection and lattice registry

| Diagnostic | Independently verified value |
|---|---:|
| Maximum frozen metric velocity | 0 |
| Frozen compiled curvature | −0.0017688838869170174 |
| Independent static-formula curvature, saved | −0.0017687802333231678 |
| Recomputed static discrepancy | 5.860173689009806e-05 |
| Frozen maximum temporal drift | 0 |
| Frozen fitted \(\Lambda\) | −1.864219932639757e-15 |
| Half-x odd-ghost defect | 0 |
| Half/full normalized tide difference | 2.689955277185715e-11 |
| Registry shift | 0.0999 |
| Shifted \(\Lambda\) relative difference | 0.00020358978221494386 |
| Shifted \(E_0\) relative difference | 1.4453080622445637e-05 |
| Shifted maximum normalized tide difference | 0.00015557971585954795 |

The frozen history contains 64 identical tidal measurements. Its fitted nonzero coefficient is numerical roundoff.

The odd-ghost identity is enforced by construction. The full-x comparison supplies the independent evidence for reflection robustness.

### Physical boundary and topology sensitivity

I reconstructed all saved interior-center and face coordinates from the stretching map, cell counts and spacings. Every compared coordinate matched exactly.

| Padded direction | Last interior center | Geometric face |
|---|---:|---:|
| \(z\) | 84.76314573530829 | 88.22333926249685 |
| \(\rho\) | 85.83643220420558 | 88.18951579522698 |
| \(x\) | 87.5612888456191 | 89.05757782686628 |

Both geometric thresholds pass against the actual endpoint requirement \(70.08+4=74.08\).

The static noncompact-domain coupling ratios are **0.9906679346638201**, **1.0128078158214067** and **1.013846330388681**. The larger-box difference is **0.00103851456727444**.

The switched-gauge control explicitly acknowledges its initial constraint mismatch of **0.004927393336670424**, compared with **4.82556092834544e-06** for the baseline.

**Scope qualification:** The evidence supports the reflection-restricted midpoint observable under the tested resolution, domain, gauge-stress and lattice-registry changes. A rigorous causal-isolation proof requires characteristic-speed bounds. General slicing independence, unrestricted two-sided stability, arbitrary gauge equivalence and topology independence remain unestablished.

## 8. Static hygiene

| Check | Result |
|---|---:|
| Supplied SHA-256 hashes matching | 2/2 |
| AST `Assert` nodes in benchmark | 0 |
| `_scratch` file reads | 0 |
| Undeclared persistent benchmark output paths | 0 |
| Audit writes | 0 |
| Commits created | 0 |

The benchmark's declared writes are temporary compilation products and the designated result JSON.

---

## Final decision

Both R3 medium-severity defects are resolved within the registered benchmark. Every formal predicate is independently recoverable, and every tested G2 summary matches its saved-history reconstruction exactly.

The three remaining low-severity issues concern charge-accuracy language, archival reproducibility of separate G1 diagnostic fits, and the flat-clock approximation. None changes a registered result or overturns the physical discrimination.

**Literal scope statement:** The supplied artifacts support finite-duration, reflection-symmetric, weak-field gravitational infall of closed bound lumps on the specified thick-brane background. The measured midpoint tidal history agrees with the frozen isolated-profile predictor incorporating the equal-mass four-dimensional harmonic 1PN interaction correction and strongly discriminates against the tested flat-five-dimensional comparator. Exact common-grid refitting, synchronized live parity-sector measurements, and robustness under the tested domain and lattice-registry changes are established. Exact charge conservation, unconditional fourth-order continuum convergence, unrestricted gauge or topology independence, a first-principles warped-slab 1PN derivation, and draining-mouth 0PN free fall remain unestablished.

**Gate 1: SCOPED PASS**  
**Gate 2: SCOPED PASS**

**VERDICT: SCOPED CLEAR**