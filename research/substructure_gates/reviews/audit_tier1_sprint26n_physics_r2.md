# S26N / N3a — Independent R2 referee audit

**VERDICT: NEEDS FIX**

**Gate 1: FAIL**  
**Gate 2: FAIL**

**Formal predicates: 23/23 PASS as implemented.**

**Remaining findings: CRITICAL 0 · HIGH 2 · MEDIUM 6 · LOW 2**

Both supplied SHA-256 hashes match exactly. I inspected only the three authorized files, using read-only source, AST and JSON inspection. I did not execute the benchmark, modify files or create commits.

References below use `P` for the Python source, `J` for the JSON and `R1` for the previous review.

## 1. R1 disposition audit

| R1 | Disposition | Independent finding |
|---|---|---|
| H1 | **FIXED** | The initial-data iteration now solves the physical ADM Hamiltonian. Fine \(H_{\rm rms}=1.356916658142138\times10^{-11}\), \(M_{\rm rms}=0\). `P:3205–3249,3737–3744` · `J:2975–2982` |
| H2 | **PARTIALLY FIXED** | Parity, box enlargement and live refinement are supplied. The Jordan-chain claim is withdrawn. Identification of the live growing mode with the selected pencil eigenbranch remains inferential. `P:2216–2329` · `J:59–168` |
| H3 | **PARTIALLY FIXED** | The inverse-metric lapse, shift and spatial current are correctly implemented. Boundary flux remains absent. Secondary-separation charge retention remains below 99%. `P:3078–3135` · `J:1828,2944–2946` |
| H4 | **PARTIALLY FIXED** | The static EIH residual and corrected flat clock are correct. The moving-body acceleration omits a genuine 1PN velocity term. `P:1692–1708,2921–2946` |
| H5 | **PARTIALLY FIXED** | Fixed-spacing padding comparisons now exist. The preparations and frozen predictions change with padding, and the gate compares normalized ratios. `P:2956–2958,3452–3457,3579–3586` |
| M6 | **FIXED** | Correctly identified as a fixed-matter-scale sweep. `P:2769–2786,2996–2999` · `J:769–794` |
| M7 | **PARTIALLY FIXED** | The evolution, manufactured reference and energy functional agree. The fair-pull calculation still uses \(10^{-300}\). `P:490,1367,2563,2690` |
| M8 | **FIXED** | Thin-wall normalization and coupling-shift sign both corrected. `P:2011–2019` · `J:394–403` |
| M9 | **PARTIALLY FIXED** | Frozen second acceleration is zero, but initial metric velocity variables remain active in curvature reconstruction. `P:584–592,3174–3187,3279–3281` |
| M10 | **PARTIALLY FIXED** | Interior masks and common 4:3 refinement are correct. Richardson is explicitly conditional. No third resolution establishes the actual convergence order. `P:3283–3290,3564–3577` |
| M11 | **PARTIALLY FIXED** | The oscillatory transform has been replaced successfully. Spectral integration and matching uncertainties remain unquantified. `P:1830–2009` · `J:284–335` |
| M12 | **PARTIALLY FIXED** | Sampled histories, actual endpoints, deterministic comparisons and full-window scoring are supplied. The complete histories and uncorrected prediction arrays remain unavailable. `P:3467–3550` |
| L13 | **PARTIALLY FIXED** | Cartesian and Codazzi coverage improved substantially. Newton exhaustion and early-termination fallback paths remain insufficiently strict. `P:2493–2551,2864–2888` |

**Disposition total: 3 fixed, 10 partially fixed, 0 wholly untouched.**

## 2. Remaining defects

### HIGH — R2-H1. The advertised 1PN acceleration is incomplete

`P:1692–1708,2906–2946` · `J:1108–1118`

For equal masses, radial motion, separation \(2a\), speed \(v=\dot a\), the source's own EIH Lagrangian reduces to

\[
L=2v^2+\frac ma+\frac12v^4
 +7\frac ma v^2-\frac{m^2}{2a^2}.
\]

Its Euler–Lagrange equation through 1PN gives

\[
\ddot a=-\frac{m}{4a^2}
\left(1-\frac{9m}{2a}-\frac{17}{2}v^2\right).
\]

Dividing by the isolated static harmonic-coordinate acceleration,

\[
g_1(2a)=\frac{m}{4a^2}\left(1-\frac{2m}{a}\right),
\]

gives the interaction correction

\[
\boxed{
\frac{-\ddot a}{g_1(2a)}
=1-\frac{5m}{2a}-\frac{17}{2}v^2
}
\]

through the stated order.

The source verifies only the \(v=0\) limit and then applies that limit throughout infall.

The omitted term is approximately **0.00869** at the fine predicted endpoint using the leading Newtonian energy relation. This is material relative to the registered sub-percent extrapolation tolerances.

The tidal correction \(15m/(8a)+3v^2/2\) is consistent with the equal-mass 4D harmonic point-source midpoint expansion after subtracting the isolated static contribution. Its applicability to the nonlinear warped-slab profiles remains an additional approximation.

**Required correction:** Include the moving-body EIH term, or explicitly classify the predictor as a partial PN approximation and reassess the claimed precision.

### HIGH — R2-H2. The parameter-free and invariance conclusions exceed the demonstrated comparison

`P:2553–2574,2906–2918,2956–2969,3552–3556,3804–3809` · `J:795–884,1022–1050,3629`

The frozen slab predictor uses isolated numerical acceleration and curvature profiles. Its mass parameter is extracted from the isolated acceleration near \(r=10\). The competing flat predictor uses the background-energy proxy.

For the fine preparation,

\[
m_{\rm far}=0.024154761578896594,
\qquad
\frac{\kappa_5 M_{\rm proxy}}{16\pi}
=0.022761217556973235.
\]

Their ratio is **1.0612244937440276**.

This difference can contain genuine nonlinear, binding, extraction and discretization effects. The files do not establish a common independently normalized gravitational mass to the precision claimed.

Additionally, the coarse N2 comparison explicitly selects the **fine** isolated-lump prediction at `P:3552`.

The analytic thick-kink coupling remains correct. The live comparison establishes agreement with an isolated-profile-based predictor. A strict parameter-free two-body normalization test requires resolving the mass prescription and the incomplete PN correction.

### MEDIUM — R2-M1. Frozen curvature still contains fictitious time derivatives

`P:335,587–592,883,3174–3187,3279–3281` · `J:1217–1222`

Gauge initialization assigns nonzero candidate values to \(\partial_tg_{ti}\). Freezing subsequently holds the stored variables constant.

The curvature formula continues to use

\[
\partial_x p_{tx},
\qquad p_{tx}\equiv\partial_tg_{tx},
\]

and Christoffels constructed from stored metric velocities.

For a genuinely frozen metric, all metric time derivatives must vanish. Zeroing only \(\partial_t^2g_{xx}\) is insufficient.

The saved zero tidal drift establishes time independence of the reconstructed diagnostic. Its absolute static curvature remains unverified.

### MEDIUM — R2-M2. Padding tests demonstrate limited sensitivity, with changed initial data

`P:2956–2958,3273–3279,3364,3579–3586` · `J:1171–1177,1338–1349,2463–2474`

The padded run changes the stationary lump solve, computational domain and frozen predictor.

The independently recomputed raw initial tidal difference is **0.03207285549545083**, considerably larger than the normalized padding differences.

The maximum raw tide difference over the saved common coordinate-time samples after \(\tau\ge8\) is **0.0010512655168891623**. That supports good late-window agreement.

The saved `edges` are outermost ghost coordinates. Reconstructing the physical grid faces gives approximately

| Nominal boundary | \(z\) | \(\rho\) | \(x\) |
|---|---:|---:|---:|
| 60 | 59.129 | 60.375 | 59.250 |
| 90 | 88.223 | 88.190 | 89.058 |

The padded physical faces exceed 74. The background causal argument is therefore plausible. A strict causal guarantee would additionally require bounding the evolved characteristic speeds.

### MEDIUM — R2-M3. Charge conservation and action consistency remain incomplete

`P:2553–2574,2690,3078–3135` · `J:1204–1214,1828,2944–2946`

The correct continuum ADM current is now present. Remaining limitations include second-order spatial-current derivatives, differing isolated/live quadrature near symmetry boundaries, absent boundary flux and the fair-pull regulator mismatch.

| Preparation | Final charge ratio |
|---|---:|
| Coarse \(a_0=4\) | 0.9904515199923193 |
| Fine \(a_0=4\) | 0.9976206389828953 |
| Padded coarse | 0.9904128473858497 |
| Coarse \(a_0=5\) | 0.9889650947515368 |

Only the fine primary run is gated at 1%.

### MEDIUM — R2-M4. Gauge-branch identification and midpoint registry diagnostic

`P:2219–2227,2255–2298,3294–3324` · `J:59–168,1204–1216,2973`

The pencil now measures the appropriate anti-reflection parity. Its selected eigenvalue decreases under refinement. The live experiment measures the maximum perturbation over fields and space, without projecting onto that eigenvector.

Consequently, identifying the live growth rate with the same pencil branch remains unproved.

A separate reporting bug affects `max_abs_gtx_mid`. Half-x runs apply the even extrapolator to \(g_{tx}\), which is **odd** under x-reflection. For a linear odd field \(f=x\), this extrapolator returns \(45h/128\) on a uniform grid instead of zero.

This explains why the half-x diagnostic can report a spurious midpoint residual. The tidal scalar itself is even and is not subject to this particular interpolation error.

### MEDIUM — R2-M5. Spectral cutoff convergence does not establish total kernel accuracy

`P:1830–1978` · `J:284–335`

The new Laplace representation removes the previous oscillatory endpoint problem. However:

- The centrifugal-tail Bessel matching is performed at finite \(z_m\).
- The RK4 step and matching radius are not independently refined.
- The mass-grid interpolation is not refined.
- The cutoff test covers \(kr=1,6,20\).
- The momentum-space UV correction uses the leading tensor asymptote.

At \(p=6\), the independently recomputed spectral \(\Phi\) discrepancy is **6.19404535892329e-05**.

The reported cutoff discrepancy of **2.7770730022942652e-11** measures a narrower error component. It cannot support comparable total precision in the crossover thresholds.

### MEDIUM — R2-M6. Full-history reproducibility remains incomplete

`P:2949–2954,3012,3467–3550` · `J:3029–3494`

Each saved primary history contains 38 points from a 147-sample evolution. The raw uncorrected predictor, competing N2 histories and full alternative-control histories are discarded.

The fine maximum residual independently reproduces from the retained endpoint. The complete fit, RMS and six-sample endpoint average cannot be independently regenerated from those 38 points.

The reported \(E_0\) remains a fitted intercept. The actual initial fine tide ratio is **1.0195627043337698**, compared with the fitted **0.9972965841905264**.

### LOW — R2-L1. Fail-closed handling remains incomplete

`P:2500–2505,2546–2551,2878–2886,3343–3351`

Newton exhaustion checks the pre-update residual against a relaxed tolerance and does not explicitly reject NaN. An early blowup can substitute `last_finite` for a missing `t5`. Completion status is recorded but is not independently required by every positive registry predicate.

The saved primary runs completed successfully.

### LOW — R2-L2. Gauge timing and control qualifications

`P:2193–2227,2896–2903` · `J:88–90,633–668`

The fine gauge-stress interval is 9.984, while the growth fit assumes 10. Correcting the time base changes the live rate ratio from **0.8277066843154524** to approximately **0.8290331373351884**. The predicate still passes.

The slab-reference switch also begins with a substantial gauge mismatch. Its blowup is a useful negative control with that qualification.

## 3. Independent equation verification

### Einstein–scalar and complex matter — PASS with regulator qualification

`P:446–582,1342–1408`

The implemented physical normalization follows from

\[
S=\int d^5x\sqrt{-g}\left[
\frac{\mathcal R}{2\kappa_5}
-\frac12(\nabla\sigma)^2-V
-\sum_f A_f^2\left(|\nabla\chi_f|^2+U_f\right)
\right],
\]

with \(\kappa_5=8\pi G_5\), \(\mathrm{cpl}_f=\kappa_5 A_f^2\) and \(\theta=\sqrt{\kappa_5/3}\sigma\).

For \(s=|\chi|^2\),

\[
U=\frac{s[1-\ln(s+\epsilon)]}{R^2}+Gs,
\]

\[
\boxed{U'=\frac{-\ln(s+\epsilon)+\epsilon/(s+\epsilon)}{R^2}+G}.
\]

The C evolution and manufactured reference implement this derivative correctly. The five-dimensional trace reversal \(1/3\) and binding backreaction are correct.

### Conformal GH — PASS within tested formulation

`P:383–444,513–582,1377–1408`

With \(L=\ln\Omega\),

\[
R_{ab}=\hat R_{ab}
-3(\hat\nabla_a\hat\nabla_bL-L_aL_b)
-\hat g_{ab}(\hat\Box L+3L_cL^c).
\]

The implemented conformal terms, scalar wave transformation, GH reduction, symmetry terms and distinction between physical trace reversal and constraint damping are consistent.

### Physical ADM Hamiltonian and momentum — PASS

`P:594–766,1410–1523`

Writing \(\mathcal E_{ab}=G_{ab}-\kappa_5T_{ab}\),

\[
H=2n^an^b\mathcal E_{ab},
\qquad
M_i=-n^a\mathcal E_{ai}.
\]

The independent spatial expressions are

\[
H={}^{(4)}R+K^2-K_{ij}K^{ij}-2\kappa_5\rho,
\]

\[
M_i=D_jK^j{}_i-D_iK-\kappa_5j_i.
\]

The cancellation of second time derivatives in the raw projections is correct. The new spatial differentiation of \(K_{ij}\) genuinely supplies the missing Codazzi comparison.

The maximum registered Cartesian error is **3.584355035002318e-13**.

### ADM Noether current — PASS at continuum level

`P:3078–3135`

\[
\hat N=(-\hat g^{00})^{-1/2},
\qquad
\beta^i=-\frac{\hat g^{0i}}{\hat g^{00}},
\]

\[
Q_f\propto\int d^4x\,
\Omega^3\frac{\sqrt{\hat\gamma}}{\hat N}
\operatorname{Im}\left[
\chi_f^*(\partial_t-\beta^i\partial_i)\chi_f
\right].
\]

The active \(4\times4\) inverse, suppressed angular determinant and half-x species-exchange reconstruction are correct. Overall constant field normalization cancels in the reported charge ratios.

### Tidal scalar and proper time — PASS at the symmetric midpoint

`P:584–592,1525–1530,3321–3338`

\[
\boxed{E=\frac{R_{txtx}}{g_{tx}^2-g_{tt}g_{xx}}},
\qquad
d\tau=\sqrt{-g_{tt}}\,dt.
\]

The denominator is correct for the specified timelike plane.

At \(z=0\), \(L=L'=0\), and the direct conformal Hessian corrections to \(R_{txtx}\) vanish. There is no missing direct \(L''(0)\) contribution.

The proper-time expression is correct for the fixed-coordinate midpoint observer. Exact reflection supplies its geometric identification in the symmetric continuum solution.

### Static spectral kernel and V2B — PASS with numerical qualifications

`P:1734–2069`

The tensor and scalar potentials are

\[
V_T=\frac{3(5z^2-2)}{4(1+z^2)^2},
\qquad
V_S=\frac{3(5z^2+6)}{4(1+z^2)^2}.
\]

The tensor zero mode is proportional to \(\Omega^{3/2}\). The tensor operator admits the usual positive factorization, and \(V_S>0\). The small negative discrete tensor eigenvalue is compatible with finite-difference error.

The Laplace weights are consistent with the Euclidean Green-function decomposition,

\[
w_\Phi=\frac83D_T+\frac43\frac{D_S}{m^2},
\qquad
w_\Psi=\frac43D_T-\frac43\frac{D_S}{m^2}.
\]

The pull and tide differentiation factors \(1+mr\) and \(1+mr+(mr)^2/2\) are correct. The leading UV tail \(Cp\arctan(p/m_{\max})\) is also correct.

For the thick kink,

\[
\int\Omega^3 dz=\frac2k,
\qquad \boxed{G_4/G_5=k/2}.
\]

For the asymmetric exponential thin wall,

\[
\boxed{\frac{G_4}{G_5}
=\left(\frac1{2k_-}+\frac1{2k_+}\right)^{-1}
=0.00015658864300602357}.
\]

The independently recomputed finite-thickness coupling shift is **−0.0014494938685654102**.

### Flat 5D prediction — PASS at stated leading order

`P:2915–2918,2927–2929,2945–2946`

\[
\mu=\frac{8G_5M}{3\pi},\quad
\ddot a=-\frac{\mu}{8a^3},\quad
E=-\frac{6\mu}{a^4},
\]

\[
\boxed{\frac{d\tau}{dt}=1-\frac{\mu}{a^2}+O(\mu^2)}.
\]

Using the independent analytic solution

\[
a(t)=a_0\sqrt{1-\frac{\mu t^2}{8a_0^4}},
\]

I recover the flat-control \(a(70)=3.811009454950782\) and \(\tau(70)=69.82579447148333\), agreeing with the saved integration to floating-point accuracy.

## 4. Independent reproduction of all formal predicates

All Boolean conditions were evaluated independently from saved numerical fields before comparison with the stored `passed` flags.

`P:3645–3763` · `J:3506–3624`

| Predicate | Result | Principal recomputed evidence |
|---|---|---|
| G1_01 | PASS | Cartesian maximum \(3.584355035002318\times10^{-13}\) |
| G1_02 | PASS | Stencil order 4.014589669318776 |
| G1_03 | PASS | Pure-gauge error 1.4412786519812926e-9, static EIH coefficient −2.5 |
| G1_04 | PASS | Tensor minimum −3.637742273589752e-5, positive scalar |
| G1_05 | PASS | Spectral discrepancy 6.19404535892329e-5 |
| G1_06 | PASS | Endpoint \(\gamma=0.9999443526184192\), corrected coupling |
| G1_07 | PASS | BVP 1.4275351095941071, pencil 1.4277720649863457 |
| G1_08 | PASS | Parity, box, bounded-duration and rate thresholds |
| G1_09 | PASS | Packet maximum error 0.0043748411544474045 |
| G1_10 | PASS | Regularized loss 0.0009226925380365625 |
| G1_11 | PASS | Qualifying pull error 0.007416032305737952 |
| G1_12 | PASS | Far-tide maximum 0.007792297089624082 |
| G1_13 | PASS | Metric drift reduction 5.776542870577274 |
| G2_01 | PASS | Physical \(H=1.356916658142138\times10^{-11}\) |
| G2_02 | PASS | All four registered constraint-drop conditions |
| G2_03 | PASS | Fine \(\Lambda\) ratio 0.9935932884005112 |
| G2_04 | PASS | Fine maximum residual 0.010200681162806702 |
| G2_05 | PASS | Window spread 0.0004777523559018615 |
| G2_06 | PASS | Measured exponent 3.2812626624310126 |
| G2_07 | PASS | Half/full and shifted-registry thresholds |
| G2_08 | PASS | Flat/N2 \(\Lambda\) ratio 0.9529126426944435 |
| G2_09 | PASS | Frozen diagnostic drift 0 |
| G2_10 | PASS | All three normalized padding differences |

The registry is internally consistent. Reproducing a predicate from a saved summary does not independently reconstruct every underlying measurement.

### Conditional Richardson extrapolations

Using \(r=4/3\) and \(X_\infty=(r^4X_f-X_c)/(r^4-1)\):

| Quantity | Independent result |
|---|---:|
| \(\Lambda\) ratio | 1.0020561053290684 |
| \(E_0\) ratio | 0.998619062508763 |
| End-tide ratio | 1.0002798049667556 |
| GH endpoint drop | 2.762706407611394 |
| ADM H endpoint drop | 3.6930937200464005 |
| ADM M endpoint drop | 2.436953194449702 |
| GH window drop | 2.875121302048743 |
| ADM H window drop | 2.765352117625199 |
| ADM M window drop | 2.8167644847714524 |

All reproduce. Fourth-order leading error remains an assumption.

### Causal padding comparison

| Quantity | Recomputed relative difference |
|---|---:|
| Normalized \(\Lambda\) | 9.34591212249123e-05 |
| Normalized \(E_0\) | 2.408414601569765e-05 |
| Normalized end tide | 0.00020401912168851934 |
| Raw measured \(\Lambda\) | 6.627461664472383e-05 |
| Raw fitted \(E_0\) | 0.000183246435410359 |
| Raw final sampled tide | 0.0010512655168891623 |

### Corrected versus uncorrected predictions

`J:1247–1276,1804–1810,2938–2967,3495–3500`

| Measured/predicted quantity | Coarse corrected | Coarse 0PN | Fine corrected | Fine 0PN |
|---|---:|---:|---:|---:|
| \(\Lambda\) | 0.975309 | 0.988132 | 0.993593 | 1.006742 |
| \(E_0\) | 0.994439 | 0.983288 | 0.997297 | 0.986143 |
| End tide | 0.967693 | 0.965359 | 0.989969 | 0.987491 |
| Maximum window error | 0.033484 | 0.035176 | 0.010201 | 0.015630 |

The correction improves the fine maximum residual by **0.005429812811076795**. It worsens the coarse \(\Lambda\) agreement.

Applying the same conditional Richardson calculation to the saved uncorrected ratios gives:

| Quantity | Uncorrected extrapolation |
|---|---:|
| \(\Lambda\) | 1.01535543883188 |
| \(E_0\) | 0.9874637637782733 |
| End tide | 0.9977354677606123 |

The full uncorrected histories are absent, preventing independent refitting of every 0PN statistic. The uncorrected predictor itself retains nonlinear isolated-lump profiles.

## 5. Permanent gates

### Gate 1: FAIL

The following checks are satisfactory:

- Primary \(k=1\), \(R=1\), \(\mathrm{cpl}=0.02\), \(g_b=5\), \(\delta=0.1\) are consistent across the stationary and live engines.
- The theoretical \(G_4=kG_5/2\) normalization is correct.
- The isolated charges are restored accurately.
- The source computes and freezes predictions before starting G2.
- I found no evidence of a runtime G2-to-G1 fitting loop or silent primary coupling override.

The strict gate fails because of the incomplete moving-body PN prescription, inconsistent mass comparison, coarse use of the fine N2 predictor and remaining regulator mismatch.

The flat control uses an explicit alternative coupling, 0.013695, and is approximately energy matched. Its energy is 1.1003% below coarse and 0.2032% below fine. Historical freedom from tuning cannot be established from these three files alone.

### Gate 2: FAIL

The following evidence is genuinely favorable:

- The symmetric midpoint tidal observable and proper-time clock are physically defensible.
- The conformal-GH reflection sector remains bounded over the tested duration.
- The parity defect is below \(2\times10^{-10}\) for the selected pencil modes.
- The two box measurements differ by **4.524069320781289e-06**.
- Half/full x agreement is **2.5033047350986658e-11**.
- Shifted-registry \(\Lambda\) disagreement is **0.00020342191058422514**.
- The larger static Z boxes differ by **0.00103851456727444**.
- The fine measured-to-N2 \(\Lambda\) ratio is **2.0645535547411678**, with endpoint ratio approximately **4.26170936200097**.

The strict gate fails because the frozen control still reconstructs inconsistent curvature, the half-x odd-field midpoint diagnostic is incorrect, the padding comparison changes the preparation, and the live gauge-branch identification exceeds the direct evidence.

The static Z-edge comparison also changes by **0.023178395724861023** between the smallest and largest boxes. Only the larger-box comparison is gated.

These results support finite-duration, reflection-restricted numerical robustness. General gauge, slicing, topology and boundary independence remain unestablished.

## 6. Static hygiene and final decision

- AST `Assert` nodes: **0**
- `_scratch` file reads: **0**
- Undeclared persistent benchmark output paths: **0**
- Audit writes: **0**
- Commits created: **None**

The source's intended writes are its temporary C build products and designated result JSON.

**Literal scope statement:** The supplied artifacts support a finite-duration, reflection-symmetric, weak-field warped-slab benchmark in which closed bound lumps exhibit midpoint tidal evolution consistent with an isolated-profile-based, crossover-corrected four-dimensional infall predictor and strongly distinguishable from the tested flat five-dimensional comparator. They do not yet establish a complete parameter-free 1PN two-body prediction, exact frozen-spacetime curvature verification, or both permanent invariance gates. They establish no draining-mouth 0PN derivation.

**VERDICT: NEEDS FIX**