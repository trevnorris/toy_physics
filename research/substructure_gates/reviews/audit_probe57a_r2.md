# Probe 57A — Independent adversarial audit R2

**Revision:** `probe57a_v2` · **Open seam:** S02  
**Verdict: FAIL**

## 1. Summary and explicit scope

The revised implementation corrects several substantive R1 defects. I independently reproduced the AP5 infrared regressions, optical discriminator, sampled Einstein-frame calculations, jackknife arithmetic and corrected pair-difference hopping response.

**Two critical defects prevent acceptance of the pre-BVP screening.**

1. The Chebyshev quadrature reverses the two half-link spin transports. The horizontal validation link conceals this error. An oblique link exposes an incorrect Dirac operator already at first order in the shear.
2. The nine-point response grid misses severe gravitational and kinetic response structure. Direct evaluation at an omitted field value invalidates the positivity hypothesis underlying an archived finite canonical excursion.

The standalone validator also remains vulnerable to scientifically contradictory, rehashed documents, including a fabricated P57B promotion.

The archived disposition of **zero promotions, eleven non-control rejections, three unresolved non-controls and six rejected controls** is reproducible. Its physical certification fails.

**Recommendation: Keep P57B deferred.** Retain the qualified algebraic results and finite-graph measurements identified below.

### Evidence references

| Key | Authorized artifact |
|---|---|
| P | [Probe 57 plan](research/substructure_gates/PROBE57_SINGLE_RULE_GRAIN_PLAN.md) |
| R1 | [Previous referee report](research/substructure_gates/reviews/audit_probe57a_r1.md) |
| S | [Python implementation](research/substructure_gates/utils/probe_3d_stage3_s02_p57a_single_rule_preflight.py) |
| J | [Archived JSON](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_results.json) |
| O | [Archived stdout](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_stdout.txt) |

I inspected only these five durable files. Independent checks used read-only, in-memory `python3 -B -W error` execution. No tracked files were modified. No commits were created.

---

## 2. R1 finding disposition

| ID | Disposition | Independent R2 evidence |
|---|---|---|
| **C1** | **PARTIALLY_RESOLVED** | Correct \(F^{-5/3}\) transformation and expanded field domain. Reproduced C2b log \(\delta=8.109655191413745\). All 41 contacts select two nonstationary domain boundaries. Intermediate positivity also fails. |
| **C2** | **RESOLVED** | Clipping removed. All 11 undefined operator/sweep rows have null canonical statistics. Four synthetic zero/negative single-jackknife failures correctly suppress \(d_I,R,\mathrm{Eq.2}\). This establishes the sampled rule only. |
| **H1** | **PARTIALLY_RESOLVED** | Horizontal distance, tangent and spin calculations pass. Oblique half-link transport fails at \(O(\epsilon)\). See critical finding 1. |
| **H2** | **PARTIALLY_RESOLVED** | All eight intercepts and SEs reproduce. BoxRes AP5 fermion gaps improve to 0.512606 and 0.518714. C2c K0 resolution ratio remains \(0.844045\), with a 6.45-SE shift. |
| **H3** | **PARTIALLY_RESOLVED** | Exterior/core/interior fields separated. Deep endpoint analytic bounds reproduce as 3.6423076923076927 for 3A and 1.3346153846153852 for R2. Numerical exterior gaps still use nearest sampled masses. |
| **H4** | **RESOLVED** | Both C3 rows correctly report `UNRESOLVED_PRE_BVP`. Direct log LU reproduces \(MF(+1.2)\simeq-0.14418277\) and the minimum-statistic jackknife SE \(0.23895482\). Unsupported Eq. 1, Eq. 2 and zero-core reasons are absent. |
| **H5** | **PARTIALLY_RESOLVED** | All 15 original/related rehashed tests rejected, as were duplicate keys and missing standard companion. Ten new contradictory mutations passed. |
| **H6** | **PARTIALLY_RESOLVED** | \(L_{\rm pair}\mathbf1\) residual below \(7.2\times10^{-15}\). Unit response \(0.9705092331325653\) reproduced. Documented microscopic conversion is incorrect. |
| **M1** | **PARTIALLY_RESOLVED** | Four independent calibration seeds confirmed. C2c log calibration reproduced as \(5.9696665671697895\pm0.014075492666983077\). Production tadpole remains 2.842 SE from zero. Calibration uncertainty is excluded downstream. |
| **M2** | **PARTIALLY_RESOLVED** | All 19 finite primary/sweep statistics reproduce. Screening terminology improved. Grid, calibration, potential and TT systematic uncertainties remain uncontrolled. |
| **M3** | **PARTIALLY_RESOLVED** | Both simple-area coefficients and linear self-dual statistic pass. Independent six-seed determinant and triangle calculations reproduce. Denominator labeling and wavevector convergence remain deficient. |
| **M4** | **PARTIALLY_RESOLVED** | All seven records contain proof-type and hypothesis labels. T1's numerical certification fails on general links. Some assumptions remain implicit. |
| **M5** | **PARTIALLY_RESOLVED** | Both regulators and all 14 conditional sweep rows present. C4 contact scaling reproduces. Responsive neutrals and explicit total-action \(g\)-versus-multiplicity normalization remain incomplete. |
| **L1** | **PARTIALLY_RESOLVED** | Script, payload, envelope and companion match. Small stiffness values use scientific notation. Generic JSON filenames bypass mandatory stdout verification. |

---

## 3. Remaining and new findings

## [CRITICAL]

### R2-C1. Reversed half-link quadrature corrupts the TT Dirac operator

**References:** S:125–156, 644–705, 1156–1204.

The Chebyshev nodes are ordered as

\[
s_k=\frac{1-\cos(k\pi/10)}2.
\]

The transform matrix instead uses \(\cos(nk\pi/10)\), corresponding to the reversed coordinate. The full-interval integration weights remain correct, while the two half-interval weight vectors are exchanged.

The simplest independent diagnostic is exact integration of \(s\).

| Quadrature | Required | Implemented |
|---|---:|---:|
| `CHEB_WH1 @ CHEB_S` | 0.125 | 0.37500000000000006 |
| `CHEB_WH2 @ CHEB_S` | 0.375 | 0.125 |

I solved the full coordinate geodesic BVP independently with `scipy.integrate.solve_bvp`, then integrated the spin transport matrix along that solution.

For \(z_i=0,\ \Delta z=1,\ \Delta x_1=1,\ q=\pi/2\):

| \(\epsilon\) | Exact first-half angle | Implemented | Maximum error in \(\ell^2D_{ij}\) |
|---:|---:|---:|---:|
| 0.04 | −0.00602537 | −0.01471335 | 0.01776696 |
| 0.02 | −0.00297046 | −0.00721288 | 0.00858063 |
| 0.01 | −0.00147480 | −0.00357086 | 0.00421582 |

The second-derivative error approaches **1.46537** in this normalized link block. Exchanging the two half-link weights in memory reduces it to \(4.47\times10^{-10}\) at \(\epsilon=0.01\).

The submitted horizontal control passes because its two halves are reflection-symmetric. The error survives the midpoint Clifford insertion even when the summed connection angle is accurate.

I also measured the aggregate impact using direct log-determinant LU on all four Box3 seeds.

| Preparation | Submitted transport | Exchanged halves |
|---|---:|---:|
| C2b core \(MF,\ \epsilon=0.04\) | 0.01051965 | 0.01076650 |
| C3 \(MF(+1.2),\ \epsilon=0.04\) | −0.14418277 | −0.13762540 |
| C3 \(MF(+1.2),\ \epsilon=0.02\) | −0.46859053 | −0.46344647 |

The C3 response additionally exhibits severe shear-step sensitivity.

**Required correction:** Fix the half-interval orientation, validate asymmetric and mixed-direction links through the complete operator Hessian, and recompute the affected TT profiles. Four Picard iterations constitute a numerical approximation and require convergence controls.

### R2-C2. The archived response grid misses violations of canonical positivity

**References:** S:2192–2222, 2298–2354, 2549–2557. J: C2b log and dependent relaxations.

The response grid spans the declared domain but has no measurements between \(s=0.6\) and \(1.2\). The signed Wilson mass traverses a sensitive spectral region there.

I independently computed the log scalar Hessian using inverse matrices on the four original Box3 seeds and evaluated additional TT responses using the submitted transport convention.

| \(s\) | Direct \(K_J\) mean | PCHIP of archived \(K_J\) | Direct \(MF\) mean | Interpolated \(MF\) |
|---:|---:|---:|---:|---:|
| 0.6 | 0.0367168 | 0.0367168 | — | — |
| 0.9 | 0.1512593 | 0.0611682 | — | — |
| 1.0 | 6.9153126 | 0.0687203 | 0.00840289 | 0.01649794 |
| 1.05 | 81.8011889 | 0.0717463 | **−0.02175590** | 0.01651876 |
| 1.2 | 0.0761229 | 0.0761229 | — | — |

At \(s=1\), one leave-one-out gravitational mean is **−0.02063476**. At \(s=1.05\), three of four are negative.

The full \(MF(1.05)\) estimate has SE \(0.23476328\). This supports unresolved positivity. It does not establish a gravitational instability.

Under v2's own canonical validity rule, adding either omitted point invalidates the C2b log excursion. C5 log inherits the same gravitational profile.

**Consequently, the archived finite C2b log \(R=4327.815119723306\) cannot be accepted as a valid complete canonical statistic.**

PCHIP preserves positivity between positive input samples. That mathematical property supplies no evidence of positivity in the underlying spectral response.

---

## [HIGH]

### R2-H1. Eq. 2 still uses unverified vacua and an incomplete contact optimization

**References:** S:2224–2288, 2366–2377.

Independent reconstruction from the six Box1 potential scans and archived response profiles confirms the Einstein-frame arithmetic. For C2b log, the selected contact gives

\[
c=0.13430805413722083,\quad
B_*=0.5991401701084662,\quad
J_*=0.5126386047076368.
\]

However, **all 41 contacts select \(s=-2,+2\)**. The interpolated Einstein potential has endpoint derivatives

\[
U'(-2)\simeq+0.898276,\qquad
U'(+2)\simeq-1.702018.
\]

These are constrained boundary minima. A stationary vacuum has not been demonstrated.

A 401-contact sensitivity check extending closer to the interval boundaries still found no interior vacuum pair for C2b log or C4 log. The C2b best margin changed from 39.27865 to 81.18198.

Additional defects:

- The sweep omits the outer 2% of each end of the contact interval.
- The reported \(R\) uses the contact maximizing the Eq. 2 margin. C5 K0 reports \(R=208349.5778312933\), while its sampled minimum is \(125233.43499752005\).
- Jackknife replicates hold the Box1 loop potential, calibration and contact interval fixed.
- The potential comes from Box1, while the primary gravitational and kinetic profiles come from Box3.
- Missing admissible vacuum pairs can fall back to the full nominal excursion.

The Eq. 1 width must also correspond to the actual wall segment associated with the integrated excursion. A frozen field range alone does not establish that correspondence.

### R2-H2. Standalone validation still accepts fabricated scientific outcomes

**References:** S:3028–3389.

I exercised the actual `main(["--validate-only", ...])` entry point using in-memory file substitutions, regenerated canonical digests and regenerated companion bytes. Upstream file access was disabled.

| Mutation | Result |
|---|---|
| Rejected C1 changed to KEEP with original reasons | Rejected |
| Duplicate regulator replacing the other | Rejected |
| Fabricated survivor list | Rejected |
| C4 excursion changed to zero with unchanged \(R\) | Rejected |
| Inverted Eq. 2 Boolean | Rejected |
| Negative IR intercept retaining convergence | Rejected |
| Fabricated sweep LCB | Rejected |
| All-zero script hash | Rejected |
| `probe54_run_valid=False` | Rejected |
| Changed individual curvature reference | Rejected |
| Closed open seam | Rejected |
| Gate count changed to zero | Rejected |
| Malformed module runtime | Rejected |
| Incorrect jackknife SE | Rejected |
| Incorrect upstream hash | Rejected |
| Duplicate JSON key | Rejected |
| Missing standard companion stdout | Rejected |
| Corrupted stdout or stale digest | Rejected |

The following additional tests all returned **exit code 0, `structural_ok=True`, `run_valid=True`**:

- Negative gravitational profile value with unchanged positive summaries.
- Fabricated optical self-dual coefficient.
- Duplicate sweep parameter row.
- Periodic twist vector replacing AP5.
- Failed BVP error magnitude retaining `passed=True`.
- Impossible Eq. 2 values, including LHS 2.
- Opposite curvature shifts preserving the sum while making one curvature negative.
- Incorrect matched-momentum point.
- Deleted mandatory-control reasons.
- Fabricated C1 promotion with zero excursion, zero exterior twist gap, inconsistent contact interval and coherently changed survivor list.

The final mutation directly defeats the intended promotion safeguard.

The validator reconstructs selected arithmetic and decisions from trusted summaries. It lacks sufficient primitive archived measurements and cross-field constraints to establish scientific consistency.

### R2-H3. G4 establishes a conditional positive fit, with insufficient IR convergence evidence

**References:** S:2589–2664, 2822–2830.

AP5 substantially improves the R1 situation. My independent BoxRes calculations give:

| Seed | Periodic \(s_{\min}(H)\) | AP5 \(s_{\min}(H)\) | AP5 log \(K_J\) |
|---:|---:|---:|---:|
| 0 | 0.0016564552 | 0.5126056250 | 0.0003887998315 |
| 1 | 0.0126342809 | 0.5187136431 | 0.0003839416873 |

The scalar Laplacian minima increase from numerical zero to 1.14332318 and 1.11610619.

All eight analytical OLS intercept SEs reproduce. The convergence interpretation remains overly strong.

| Candidate | Regulator | Resolution ratio | Change in independent SEs |
|---|---|---:|---:|
| C1 / C2b | log | 0.943949 | −4.05 |
| C1 / C2b | K0 | 0.872129 | −5.92 |
| C2c | log | 0.988051 | −1.10 |
| C2c | K0 | **0.844045** | **−6.45** |
| C3 | K0 | 0.900272 | −4.98 |

The C2c K0 ratio passes solely under the wider resolution tolerance relative to the 15% volume/isotropy tolerance. Its propagated ratio SE is approximately 0.020921.

The plan supplies no independent physical justification for that 20% threshold. There is also only one additional density, two resolution seeds and no independent small-\(q\) sequence at fixed geometry.

AP5 changes the finite-volume ensemble and retains finite transverse infrared scales. Its success on these preparations does not establish thermodynamic or continuum convergence.

### R2-H4. Verdict logic permits unsupported rejection and promotion

**References:** S:1978–2036, 2373–2402.

The following decision defects remain:

- A null Eq. 2 margin is classified as violation over all admissible contacts.
- Positive means within two SE of zero can pass the positivity rule when the jackknife signs happen to stay positive.
- Exterior gap positivity is absent from `_reconstruct_noncontrol_verdict`.
- The numerical exterior gap is evaluated at the nearest sampled mass. For C2b log, the code uses \(m=-6.0\) for both actual endpoint masses \(-6.15,-5.95\).
- Eight twists and fourteen masses do not establish an all-twist gap or finite-graph topological invariant.

A synthetic positive-but-uncertain row with zero exterior gap returned `KEEP_FOR_P57B` in my direct verdict-function test.

The analytic deep-mass lower bounds remain valid. The Wilson threshold is appropriately labeled diagnostic.

---

## [MEDIUM]

### R2-M1. The microscopic hopping conversion factor is wrong

**References:** P:78, S:1878–1887, 2729–2733.

Write \(A=\operatorname{diag}(W\mathbf1)-W\). With the plan's ordered-pair convention,

\[
\frac{S_{\rm micro}}{\mathcal V}
=\frac{k_{\rm micro}}{\mathcal V}\sigma^TA\sigma,
\qquad
\frac{S_{\rm tree}}{\mathcal V}
=\frac{K_{\rm bare}}{N\ell^2}\sigma^TA\sigma.
\]

Equality requires

\[
\boxed{\frac{K_{\rm bare}}{k_{\rm micro}}=\rho\ell^2
=0.0594140625.}
\]

The archive reports **33.66206443129519**.

Independent Box3 responses confirm the normalization:

\[
0.9705092331325653\times0.0594140625
=0.057661896234165316.
\]

The constant-mode repair succeeds. The physical pricing of C5 requires correction.

### R2-M2. Calibration and uncertainty remain conditional

C2c log retains an out-of-sample tadpole

\[
L'(0)=-0.0006120070502278289
\pm0.00021535272303827517.
\]

A quadratic contact cannot cancel a linear residual. The detrended sensitivity calculation is useful, but the underlying stationarity condition remains unverified.

Furthermore, independently changing the order of interpolation and differentiation gives C2b log \(d_I\simeq8.63765\), compared with 8.10966 using the implemented procedure. The omitted-response discrepancies above are more serious still.

The reported two-SE statistics should remain conditional on calibration, contact selection, geometry, stencil and response grid.

### R2-M3. Optical discriminator passes within a restricted finite-wave preparation

**References:** S:1559–1702, 2518–2547, 2832–2847.

Independent six-seed reconstruction using singular values of \(H\) and explicit contractible-triangle sums gives:

| Observable | `tri_loop_local` | `det_eq_3A_K0_m1p5` |
|---|---:|---:|
| \(C_{40}\) | −1.2586411e−6 | −4.2914456e−6 |
| \(C_{04}\) | −1.2141807e−6 | −4.3805507e−6 |
| \(C_{22}\) | −1.2426745e−6 | +5.9351187e−6 |
| Symmetrized ratio | +1.003847 ± 0.024196 | −1.457691 ± 0.204982 |
| Linear \(SD_{t^4}\) | −3.7154963e−6 ± 1.1590540e−7 | −2.7368775e−6 ± 1.1504562e−6 |

**The opposite-sign determinant result is independently confirmed.**

The reported ratio is the mean of \(2C_{22}/(C_{40}+C_{04})\). The literal mean of \(C_{22}/C_{40}\) for the determinant is approximately **−1.552816 ± 0.264567**.

The 4D and 5D fixed-area coefficients \(1/15\) and \(1/35\) are correct. The detector operates at \(q\ell=1.0210176\), so the conversion to uniform-field coefficients remains conditional on locality. The determinant result does not establish single-cone propagation. Its linear self-dual coefficient is approximately 2.38 SE from zero.

The matched C2b core measurement is a useful addition, but its ratio uncertainty remains very large.

### R2-M4. Multiplicity and proof coverage remain narrower than the plan

C4 correctly scales the potential and common-contact interval with \(f_{\rm ch}\). Both regulators are executed. The sweep remains conditional on inert neutrals and the inherited deep-negative profile.

The plan's responsive-neutral comparison and explicit total-action contact scaling with \(N_{\rm mult}\) remain open.

T1–T7 now contain useful proof-type labels. T6's zero-mode exclusion additionally needs a nontrivial positive mass-squared region. Its Bessel check samples an asymptotic relation. The introductory description of seven exact proofs remains stronger than the implemented evidence.

---

## [LOW]

### R2-L1. Companion and reporting edge cases

**References:** S:2938–2940, 3369–3385.

A missing companion for the standard `_results.json` filename correctly fails. The identical document named `audit.json` succeeds without a companion and without `--allow-missing-stdout`.

The twist summary also rounds masses \(\pm0.35\) to \(\pm0.3\) and small positive gaps to `0.00`. Some IR SEs still display as `0.00000`.

The archived scientific-notation improvement for core stiffness is successful.

---

## 4. Independent verification checks

| Check | Outcome |
|---|---|
| Script SHA-256 | `04f1f84b73d544799a6ed870e9e815ed09f58e9e5c92d6300a72567c2c6b3641` matches |
| Independent payload and envelope hashing | Both match |
| Companion stdout reproduction | Exact byte equality |
| AST assertions | Zero |
| Proper-time quadrature, six integrals | Maximum relative error \(6.67\times10^{-16}\) |
| Inert-neutral reference bounds | \(f_{\max}=0.022142541015553796,\ f_{\min}=0.07685295331537878\) |
| AP5 flat and TT operator adjoint identities | Maximum residual \(4.45\times10^{-16}\) |
| Flat gauge covariance, including R2 | Maximum residual \(1.56\times10^{-15}\) |
| AP5 charge conjugation and reflected Euclidean operator relations | Maximum residual \(1.84\times10^{-15}\) |
| Horizontal geodesic BVP | Passed |
| Oblique geodesic distance and midpoint tangent | Passed on tested links |
| Oblique half-link spin transport and Dirac Hessian | **Failed** |
| AP5 BoxRes scalar and fermionic gaps | Independently reproduced |
| Eight OLS intercepts and propagated SEs | Maximum discrepancies \(1.36\times10^{-20}\), \(1.70\times10^{-21}\) |
| Thirty operator-bearing primary/sweep profiles | Sampled \(MF\) and \(K_E\) minima reproduce |
| Nineteen finite excursion rows | Maximum \(d_I\) discrepancy \(3.56\times10^{-14}\) |
| Jackknife \(R\) SE and screening statistic | Maximum discrepancies \(3.64\times10^{-12}\), \(7.28\times10^{-12}\) |
| Four synthetic single-replicate positivity failures | Correctly suppressed canonical observables |
| Intermediate C2b log responses | **Failed positivity and grid adequacy** |
| Pair-difference constant-mode annihilation | Passed |
| Microscopic hopping conversion | **Failed** |
| Independent six-seed optical determinant and triangles | Passed within numerical precision |
| Original mutation suite | Rejected |
| Additional contradictory rehashed documents | **Ten accepted** |

For AP5 specifically, the Bloch signs are real and invariant under complex conjugation and winding reversal. The Euclidean Clifford conjugation matrix \(B=\gamma_1\gamma_3\) satisfies \(B\gamma_\mu^*B^\dagger=\gamma_\mu\) in the submitted representation. The measured symmetry checks support the parity-even spectral construction. They establish no real-time antiunitary quantum theory.

## 5. Final gate disposition and epistemic scope

| Gate | R2 disposition |
|---|---|
| G1 — Symbolic/BVP controls | **FAIL** — asymmetric half-link transport |
| G2 — Mandatory negative controls | **SCOPED_CLEAR** |
| G3 — Scalar estimator and Ward checks | **SCOPED_CLEAR** |
| G4 — AP5 IR convergence | **CONDITIONAL_PASS** for the specified numerical thresholds |
| G5 — Optical discriminator | **SCOPED_CLEAR** for the measured finite-wave sign separation |
| G6 — Complete Einstein-frame decision table | **FAIL** — unresolved positivity, vacuum selection and verdict reconstruction |

The explicit scope limitations in S:55–60 and J's open-seam records are appropriate. I found no supported claim of dynamical compact-\(U(1)\) Monte Carlo, real-time unitarity, fermion determinant-phase consistency, anomaly inflow, or E06-2 live two-body Newtonian free fall.

The underlying Probe 54/56 artifacts, historical parameter freezing, guarded execution and independent two-run determinism remain outside the authorized evidence.

**Final disposition: FAIL for `probe57a_v2` as a certified pre-BVP falsification protocol.** Preserve the conditional continuum obstruction, algebraic controls, sampled AP5 response improvements and optical sign separation. Correct the transport, resolve intermediate spectral response structure and harden scientific reconstruction before reconsidering promotion.

**No candidate has earned P57B admission in R2.**