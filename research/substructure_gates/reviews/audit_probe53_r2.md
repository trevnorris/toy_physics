# Independent adversarial Round 2 audit — Probe 53 (`probe53_v4`)

## Verdict — **NOT CLEAR**

**Severity tally — 1C / 5H / 5M / 1L**

| Severity | Count | Principal concern |
|---|---:|---|
| Critical | 1 | Contradictory PDE evidence still receives certification with replay enabled |
| High | 5 | Finite-size attribution, reciprocal dynamics, statistical sufficiency, evidence integrity and adjudication |
| Medium | 5 | Spin-covariance witness, control attribution, optical discretization, validator robustness and live-source discretization |
| Low | 1 | Provenance and stdout integrity |

**Round 2 establishes substantial genuine progress.** The reverse spin orientation is corrected, the continuum modes use the intended common box, the principal unsubtracted graph Hessians have the desired signs, and the saved stationary and live PDE measurements reproduce independently.

The remaining problems prevent acceptance of the overall `SCOPED_TRACK1_PASS_WEAK_FIELD` certification. In particular, the validator accepts fabricated evidence even with its default replay enabled, and the finite-graph and reciprocal-motion gates support narrower conclusions than their present interpretation.

I inspected exclusively the five authorized files. All verification used read-only, in-memory calculations. I did not replay the production ensemble, modify repository files or create commits.

---

## 1. Round 1 closure register

| R1 ID | Status | Round 2 assessment |
|---|---|---|
| C1 | **PARTIALLY CLOSED** | Correct reverse orientation and separate half-links. Independent covariance reconstruction passes. The supplied covariance witness is tautological. |
| C2 | **OPEN** | Rehashed contradictory PDE measurements and spoofed refinements still pass with replay enabled. |
| H1 | **PARTIALLY CLOSED** | Raw attraction survives without subtraction in the principal ensembles. The proposed transverse-size explanation remains confounded. |
| H2 | **CLOSED** | All ten common-box Bloch rows and all finite-graph PDE momentum assignments verified. |
| H3 | **PARTIALLY CLOSED** | Genuine live reciprocal updates exist. The gate cannot distinguish them from frozen-field propagation, and the complete matter–metric stationarity equations remain unestablished. |
| H4 | **PARTIALLY CLOSED** | Per-seed evidence and jackknife reconstruction pass. D3 clock-curvature discrepancies and insufficient equivalence criteria remain. |
| H5 | **PARTIALLY CLOSED** | Numerous original attacks are rejected. New symbolic, graph, control and adjudication attacks succeed. |
| M1 | **CLOSED** | Constitutive exclusions are substantially narrowed. G6 is identified as prescribed arithmetic. |
| M2 | **PARTIALLY CLOSED** | Requested controls exist. Density attribution, paired comparisons and some control interpretations remain defective. |
| M3 | **PARTIALLY CLOSED** | Synchronized Verlet initialization and central refinement are corrected. The backward-energy diagnostic and timing comparison remain limited. |
| M4 | **PARTIALLY CLOSED** | Several original malformed inputs are rejected. Both public validators still raise exceptions on ordinary JSON-compatible mutations. |
| L1 | **CLOSED** | Independent Bessel inversion checks reach floating-point precision. |
| L2 | **PARTIALLY CLOSED** | Provenance digest and live-file checks improved. Digest exclusions and stdout verification remain incomplete. |

**Closure count — 3 closed, 9 partially closed, 1 open.**

The severity tally counts the remaining Round 2 findings below, including regressions and findings separated from their original R1 categories.

### Reference convention

All paths are under `research/substructure_gates/`.

| Ref | Authorized file |
|---|---|
| R | [reviews/audit_probe53_r1.md](research/substructure_gates/reviews/audit_probe53_r1.md) |
| S | [utils/probe_3d_stage3_m_g1_grain_graph_backreaction.py](research/substructure_gates/utils/probe_3d_stage3_m_g1_grain_graph_backreaction.py) |
| J | [results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json) |
| O | [results/probe53_3d_stage3_m_g1_grain_graph_backreaction_stdout.txt](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_stdout.txt) |
| U | [results/probe52_3d_stage3_gravity_mechanism_showdown_results.json](research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_results.json) |

---

## 2. Saved artifact integrity

**Assessment — PASS for the original saved artifacts.**

References — S71–82, 153–188, 219–248, 2892–2978, 3115–3168. J1–22, 14340–14347. U465–467, 1034–1037.

| Artifact | Independently verified SHA-256 |
|---|---|
| Probe 53 script | `5fe6e78d73dfe9967558f139dae6ba7da298f3bbbaefbcbb2f4e38eb9ac4cea3` |
| Probe 53 JSON | `3b803241b783dd2a492bcbf6ef7787588fdd99625b0ad2db710a2b4c7f8af2ec` |
| Probe 53 stdout | `185496b503ac49a85671ce8238ffc0cc0bdd4c0e0e922a10baf4e5e708e541cf` |
| Probe 53 payload | `7a1087fdffb6b30b729707f6dee0e05b574a35294af11184a24e63eeed64ff8c` |
| Probe 53 envelope | `c651b624705af0e8a7e7f7a692e83aefe26b44eaae2b0117695bc45396f7f8d4` |
| Probe 52 JSON | `c1a8947e2a4ca58dfcb27efbf182242e03a0bdbe5d928fa003cf651e3f2b7364` |
| Probe 52 payload | `9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa` |

I independently reconstructed both payload hashes and the Probe 53 envelope digest. The copied upstream numerical references agree exactly with U465–467.

- \(M_+=0.013955134294380604\)
- \(M_\times=0.013752620902561173\)

The original envelope passes `validate_envelope` with default replay and no errors. Regenerated stdout is byte-for-byte identical to the archived stdout.

The verification environment supplied NumPy `1.26.4`, SciPy `1.15.3` and SymPy `1.14.0`. The archived producer records NumPy `1.26.4`, SciPy `1.11.4` and SymPy `1.12`.

**I found no evidence that the original saved artifacts were tampered with.** The adversarial results concern what additional artifacts the validator would certify.

---

## 3. Spin transport and geometric construction

### R2-M1 — The supplied gauge-covariance test is an identity

**Severity — Medium. R1 C1 partially closed.**

References — S698–714, 802–852, 932–1034, 2733–2745, 2860–2863. J811–839, 14323. O15.

The central R1 orientation defect has been corrected.

For column spinors, the receiving block now uses

\[
U_{j\rightarrow i}
=
U_{m\rightarrow i}U_{j\rightarrow m},
\]

with distinct positive-sign reverse exponentials over the two half intervals.

I independently integrated the half-link generators using 48-point quadrature, reconstructed the kinetic and Wilson blocks, and applied independently generated Spin rotations to both endpoints and the edge midpoint before reassembly.

The following residuals are maxima over each 24-site witness graph.

| D | Half-link error | Independent assembled covariance error | Kinetic Hermiticity/anti-Hermiticity error | Wilson Hermiticity error |
|---|---:|---:|---:|---:|
| 3 | \(3.37\times10^{-17}\) | \(5.93\times10^{-16}\) | \(2.22\times10^{-16}\) | \(1.11\times10^{-16}\) |
| 4 | \(1.11\times10^{-16}\) | \(1.78\times10^{-15}\) | \(3.38\times10^{-16}\) | \(1.11\times10^{-16}\) |
| 5 | \(1.11\times10^{-16}\) | \(1.34\times10^{-15}\) | \(4.44\times10^{-16}\) | \(1.11\times10^{-16}\) |

The independent rotated construction used

\[
U_1'=S_iU_1S_m^\dagger,\quad
E'=S_mES_m^\dagger,\quad
U_2'=S_mU_2S_j^\dagger.
\]

This establishes the expected algebraic covariance of the assembled link construction under the prescribed transformation law.

I also independently integrated the vector and spinor reverse transport equations on **all 276 distinct edges in each dimension**, using the connection path implemented by the graph.

| D | Edge (0,1) reverse error | Maximum reverse error over 276 edges | Actual \(\xi=-1\) error on (0,1) |
|---|---:|---:|---:|
| 3 | \(2.002\times10^{-7}\) | \(7.683\times10^{-6}\) | \(8.835\times10^{-3}\) |
| 4 | \(1.599\times10^{-6}\) | \(9.948\times10^{-6}\) | \(6.580\times10^{-3}\) |
| 5 | \(1.308\times10^{-8}\) | \(9.756\times10^{-6}\) | \(2.974\times10^{-2}\) |

Independent RK4 spin/vector intertwining errors were below \(1.9\times10^{-15}\).

These are substantive positive results for v4. The two-exponential approximation remains an approximation to ordered transport along the implemented path.

#### Remaining defects

At S966–969, the supplied covariance witness calculates

\[
(D_{\rm rot})_{ij}=S_iD_{ij}S_j^\dagger
\]

and compares the flattened result against \(SDS^\dagger\).

That comparison succeeds for an arbitrary block matrix, including a physically incorrect transporter. It checks indexing and matrix reshaping. It never rotates the constituent half-links and tangent before assembly.

There are two additional reporting defects.

- S1030 uses the adjoint of the positive transporter as its negative-\(\xi\) witness. For noncommuting half-links, \(U_1^\dagger U_2^\dagger\neq U_2^\dagger U_1^\dagger\). I measured maximum differences between the actual negative-\(\xi\) links and that proxy of approximately \(4.08\times10^{-5}\), \(7.36\times10^{-5}\), and \(6.54\times10^{-5}\).
- S2863 and J14323 claim deterioration exceeding \(10^4\) in every dimension. In D4, the actual wrong-sign and disabled-transport factors on the cited edge are approximately **4,116** and **2,055**, respectively.

**Remediation:** Replace the covariance witness with constituent-level frame rotation and reassembly. Evaluate the actual \(\xi=-1\) builder output. Report measured error ratios separately by dimension and retain multiple-edge diagnostics.

### L1 — Bessel coordinate map

**Assessment — CLOSED.**

References — S648–678, 742–744, 1174–1175. O19.

I checked the inverse against a separately summed 60-term Bessel cumulative integral on 1,001 points for all nine production amplitude combinations, including D4 \(q_2\).

| Preparation | Maximum inverse residual |
|---|---:|
| D3 \(q_1\) | \(5.97\times10^{-16}\) |
| D4 \(q_1\) | \(5.97\times10^{-16}\) |
| D5 \(q_1\) | \(6.25\times10^{-16}\) |
| D4 \(q_2\) | \(5.97\times10^{-16}\) |

The R1 UV mapping defect is resolved for the tested amplitudes. The implementation uses a finite, sufficiently converged 24-term series.

---

## 4. Symbolic and continuum calculations

### H2 — Common-box Bloch momenta

**Assessment — CLOSED.**

References — S494–640, 1763–1823. J97–809, 13218–13908.

The producer genuinely uses \(L=16,M=40\) for all five harmonics in each dimension. Every row has

\[
q_m=\frac{2\pi m}{16},\qquad
k_{\max}=5\pi=15.707963267948966.
\]

The longitudinal FFT basis contains 81 modes.

I independently calculated the infinitesimal spectral Hessian using matrix-function divided differences, the scalar operator expansion and the squared Dirac operator expansion. This avoids replaying the production finite-amplitude spectral eigensolver.

| Mode | Saved D4 \(\gamma\) | Independent D4 | Saved D5 \(\gamma\) | Independent D5 |
|---:|---:|---:|---:|---:|
| 1 | 0.975083 | 0.975001 | 0.494145 | 0.493984 |
| 2 | 0.925864 | 0.925793 | 0.485693 | 0.485551 |
| 3 | 0.869307 | 0.869242 | 0.473522 | 0.473388 |
| 4 | 0.818875 | 0.818813 | 0.460630 | 0.460502 |
| 5 | 0.777717 | 0.777655 | 0.448514 | 0.448391 |

The small differences are consistent with the production stencil amplitude of `0.02`.

The independent \(L=8,12,16\) first-mode results also support the reported scaling trend. These calculations retain the finite FFT basis and regulator assumptions.

All nine G5a cases satisfy `q_assigned == q_measured` exactly.

| Preparation | Physical momentum |
|---|---:|
| Bloch fundamental | `0.39269908169872414` |
| D4 finite graph and matched controls | `0.8726646259971648` |
| D5 finite graph | `0.9817477042468103` |

The raw D4 G5b case also uses its measured graph momentum.

### M1 — Constitutive-law scope and G6

**Assessment — CLOSED for the stated restricted laws.**

References — S404–446, 1802–1807, 1910–1933, 2795–2846. J68–87, 14140–14188, 14228–14281.

The revised conclusions correctly distinguish the following.

| Candidate | Defensible conclusion |
|---|---|
| Rule 2A | The imposed \(V=0\) control fails the doubled optical response. |
| Rule 2B | The specified directional law gives zero spatial response under pointwise \(T_{ij}=0\). |
| Rule 3 | The tested isotropic scalar shift has zero linear coupling to traceless shear. |
| G6 | The prescribed Schwarzschild and Born–Infeld functions satisfy the stated arithmetic identities. |

The five G6 points agree with their formulas. The archived weak-field slope is `1.9997500349950887`.

The G6 status is appropriately prescribed. Neither the nonlinear ceiling nor a microscopic common loading law has been derived.

The remaining coupling between physical verdicts and evidence validity is addressed separately in R2-H5.

---

## 5. Finite-graph Hessians and statistics

### Independent reconstruction

References — S899–929, 1091–1191, 1194–1305. J840–13100.

I reconstructed **198 Hessian summaries** from the archived seed arrays, covering 11 preparations, two regulators, three species combinations and three estimators.

The reconstruction included paired subtraction, sample means, ordinary SEs, ratio jackknife SEs, determinants, effective stiffnesses and induced coefficients.

The maximum absolute discrepancy across the reconstructed quantities was \(1.14\times10^{-13}\). The maximum seed-level species-additivity residual was \(5.21\times10^{-14}\).

The archived statistical arithmetic is sound.

### Principal raw responses

The table uses the common cosine-amplitude normalization. D3 reports \(H_{\psi\psi}/H_{\phi\psi}\), while D4 and D5 report \(\gamma\).

| D | Regulator | Raw \(H_{\phi\psi}\) | Raw \(\det H\) | Raw \(K_{\rm eff}\) | Ratio ± jackknife SE |
|---|---|---:|---:|---:|---:|
| 3 | TrLog | −0.00478041 | −2.39579e−5 | −0.0236191 | −0.21219 ± 0.19071 |
| 3 | SmoothK0 | −0.000769944 | −5.99082e−7 | −0.0181961 | −0.04276 ± 0.14756 |
| 4 | TrLog | −0.0113066 | −1.14168e−4 | +0.0119093 | 1.17944 ± 0.28772 |
| 4 | SmoothK0 | −0.00139115 | −1.74945e−6 | +0.00153187 | 1.21813 ± 0.27211 |
| 5 | TrLog | −0.00831931 | −5.19469e−5 | +0.00257865 | 0.41297 ± 0.06033 |
| 5 | SmoothK0 | −0.000973853 | −5.80359e−7 | +0.000258466 | 0.43371 ± 0.05059 |

References — J1325–1347, 2023–2045, 2743–2765, 3441–3463, 4162–4184, 4860–4882.

**The principal D4 and D5 raw graph ensembles now exhibit the desired mixed sign, saddle determinant and attractive effective stiffness under both regulators.** Their dimensional ratios are statistically compatible with the reference targets at the reported precision.

The earlier D5 reliance on subtraction has therefore been removed for these specific preparations.

### R2-H1 — Transverse-size suppression is physically confounded

**Severity — High. R1 H1 partially closed.**

References — S1207–1228, 2677–2716, 3034–3039. J5094–6970. O19.

The corrected estimator

\[
H_{\rm sub}=H(q)-\frac12H(0)
\]

uses the common T1 convention. I verified its application to every archived seed.

The subtraction still materially influences the extracted response.

| D | Regulator | Raw ratio | Subtracted ratio | Raw \(K_{\rm eff}\) | Subtracted \(K_{\rm eff}\) |
|---|---|---:|---:|---:|---:|
| 4 | TrLog | 1.17944 | 1.31328 | 0.0119093 | 0.0147123 |
| 4 | SmoothK0 | 1.21813 | 1.34530 | 0.00153187 | 0.00185499 |
| 5 | TrLog | 0.41297 | 0.46706 | 0.00257865 | 0.00410322 |
| 5 | SmoothK0 | 0.43371 | 0.51104 | 0.000258466 | 0.000505863 |

The measured \(|H_{\phi\psi}(0)|\) suppression factors are genuine.

| D | TrLog drop | SmoothK0 drop |
|---|---:|---:|
| 4 | 6.78824× | 7.69393× |
| 5 | 8.81638× | 7.39994× |

However, the comparison changes several physical inputs simultaneously.

| Parameter | D4 small → large | D5 small → large |
|---|---|---|
| \(L_\perp\) | 4.5 → 5.2 | 3.8 → 4.6 |
| \(L_z\) | 7.0 → 7.2 | 6.0 → 6.4 |
| \(N\) | 320 → 320 | 256 → 320 |
| \(N/\mathrm{Vol}\) | 0.50167 → 0.31609 | 0.20462 → 0.11167 |
| \(\ell\) | 0.65 → 0.65 | 0.60 → 0.62 |
| \(a_{\rm cut}\) | 0.65 → 0.65 | 0.60 → 0.62 |
| Mean weighted degree | 3.52594 → 2.23098 | 1.54100 → 1.02020 |
| Seeds | 8 → 16 | 8 → 16 |

The microscopic sampling density and weighted neighborhood structure change substantially.

More importantly, the smaller-box raw responses retain the adverse sign.

| Small-box preparation | \(\det H\) | \(K_{\rm eff}\) |
|---|---:|---:|
| D4 TrLog | \(+5.21796\times10^{-6}\) | −0.000280416 |
| D4 SmoothK0 | \(+7.27257\times10^{-8}\) | −0.0000295185 |
| D5 TrLog | \(+0.000260246\) | −0.00537510 |
| D5 SmoothK0 | \(+4.59272\times10^{-6}\) | −0.000757525 |

See J5420–5441, 5878–5899, 6359–6380, 6817–6838.

The smaller D4 result has a poorly resolved determinant. The smaller D5 reversal is much clearer.

The data establish an attractive large-box preparation and an empirical decrease of the uniform susceptibility. They do not isolate periodic wraparound as the cause or demonstrate survival at fixed microscopic density.

**Remediation:** Hold \(L_z,\ell,m_0,r_W,a_{\rm cut}\) and sampling density fixed across a transverse-volume sequence. Increase \(N\) accordingly. Independently vary density at fixed box and test the raw signs and ratio convergence across both sequences.

### R2-H2 — G2 admits statistically discrepant clock curvature

**Severity — High. R1 H4 partially closed.**

References — S1108–1137, 2691–2716. J1325–1347, 2023–2045, 2743–2765, 3441–3463.

The new saddle-sign checks and removal of the previous `max(absolute_floor, 2.5*SE)` criterion are improvements.

The gate nevertheless accepts the following D3 results against T1's exact \(H_{\phi\phi}=0\).

| Regulator | \(H_{\phi\phi}\) | SE | Standardized discrepancy |
|---|---:|---:|---:|
| TrLog | −0.0010899636154480309 | 0.0004339249356642643 | −2.511871353462286 |
| SmoothK0 | −0.00019035904751910256 | 0.00005023109883260048 | −3.7896652062796936 |

The normalized clock components are `0.2280064751547761` and `0.24723742927578043` relative to \(H_{\phi\psi}\). Both pass the hard `0.30` window.

The D3 SmoothK0 clock curvature is particularly difficult to reconcile with a claim of statistically established EH structure.

Additional limitations include the following.

- The D4 and D5 SmoothK0 gates omit the corresponding \(H_{\phi\phi}/H_{\phi\psi}\) bound.
- A large jackknife error makes the ratio-consistency condition easier to meet.
- The D4 TrLog ratio uncertainty is approximately 24% of its point estimate.
- Both regulators share graph realizations and provide correlated evidence.

I independently jackknifed the raw determinants and stiffnesses. The principal D4/D5 signs have meaningful support. For example, D5 TrLog gives approximately \(K_{\rm eff}=0.002579\pm0.000525\). That supports the sign conclusion at the tested preparation.

The stronger claim of a statistically established full EH Hessian remains unsupported.

**Remediation:** Predefine separate tests for sign, compatibility, precision and equivalence. Test the zero clock component under both regulators and all dimensions. Use joint paired covariance or simultaneous intervals for the independent Hessian components.

---

## 6. Matched controls and systematics

### R2-M2 — Matched controls exist, but attribution and pairing remain incomplete

**Severity — Medium. R1 M2 partially closed.**

References — S741–744, 1230–1245, 1279–1284, 2712–2731, 2848–2852. J6971–13078. O20–21.

#### CoordFixed

The 16-seed D4 comparison now holds the box, graph size, seed realization, momentum, stencil and nominal microscopic parameters fixed.

The claimed TrLog result reproduces exactly.

\[
\gamma_{\rm CoordFixed}
=0.4261037088694559
\pm0.015354748861784052.
\]

Its standardized difference from the fixed target \(1\) is approximately **−37.376 SE**.

This is a discrepancy from the theoretical target. The paired difference from the noisy principal ensemble is materially less precise.

| Regulator | Paired \(\Delta\gamma\) | Paired jackknife SE | Difference / SE |
|---|---:|---:|---:|
| TrLog | −0.75334 | 0.28049 | −2.686 |
| SmoothK0 | −0.61535 | 0.25458 | −2.417 |

The interpretation also retains a constitutive confound. At S741–744, `cpd=False` disables both the proper-density coordinate map and the uniform volume correction \(c_0\).

For \(A=\epsilon_\phi+3\epsilon_\psi\),

\[
c_0=-\frac{\log I_0(A)}4
=-\frac{A^2}{16}+O(A^4).
\]

The correction can contribute at Hessian order whenever the graph's uniform-scale first derivative is nonzero.

I independently evaluated that derivative from the flat D4 TrLog determinant using the 16 matched graph realizations. The balanced derivative was approximately

\[
\frac{\partial F}{\partial c_0}
=-0.245876\pm0.001297.
\]

Consequently, simply removing the uniform correction contributes a mixed-Hessian term of approximately \(-0.09220\), before accounting for the coordinate redistribution. The measured total mixed-Hessian difference is approximately \(-0.01160\).

The sizable cancellation makes the missing factorial control consequential.

#### Eight-seed controls

The following TrLog values use the first eight principal realizations as the matched reference.

| Preparation | \(\gamma\) | Jackknife SE |
|---|---:|---:|
| Main D4, first eight | 1.12952 | 0.57665 |
| \(\xi=0\) | 1.18693 | 0.66551 |
| \(\xi=-1\) | 1.37169 | 1.01934 |
| \(q_2\) | 1.15898 | 0.10952 |
| \(r_W=0.5\) | 1.12386 | 0.59082 |
| \(\epsilon=0.02\) | 1.13294 | 0.58394 |

The spin controls violate reverse intertwining on the tested paths. Their scalar-response ratios do not independently establish a statistically resolved collapse.

The stencil comparison is encouraging. The paired TrLog gamma change is approximately \(0.00341\pm0.00746\).

The Wilson comparison also demonstrates sensitivity of the absolute induced coefficient. The paired first-eight TrLog \(M_{\rm ind}\) changes from approximately `0.0141804` to `0.0171705`.

#### UV comparison

The archived \(q_2\) coefficient is `0.010512037023468168`. S2712–2715 and O20 compare its eight-seed estimate against the full 16-seed fundamental.

Using the correct eight-seed paired difference gives:

| Regulator | \(\Delta M_{\rm ind}\) | Paired SE |
|---|---:|---:|
| TrLog | −0.00366836 | 0.00263668 |
| SmoothK0 | −0.000542735 | 0.000288552 |

The point estimates decrease. The paired evidence is insufficient to establish a precise UV suppression law.

#### Crystal shear

References — S1037–1088, 1247–1264. J13079–13100.

I independently reconstructed the balanced crystal and eight disordered shear calculations using log determinants.

| Preparation | Plus | Cross |
|---|---:|---:|
| Crystal scalar | −0.05968588 | +0.01267240 |
| Crystal Dirac | −0.04357215 | +0.02396495 |
| Crystal balanced | −0.10325803 | +0.03663736 |
| RGG balanced mean | +0.00024634 | +0.00021086 |
| RGG balanced SE | 0.00053476 | 0.00050836 |

The opposite-sign crystal response is genuine. The paired disordered plus-minus-cross difference is approximately \(0.00003548\pm0.00077878\).

This supports the rejection of the tested crystal preparation. It provides limited evidence about rotational isotropy of the full disordered tensor response. The componentwise periodic minimum-image convention remains an additional qualification for off-diagonal shear.

**Remediation:** Separate coordinate redistribution and fixed-volume correction into independent switches. Compare all eight-seed controls against the corresponding eight-seed reference. Archive the shear controls per seed and distinguish measured sensitivity from statistically resolved separation.

---

## 7. Stationary and reciprocal PDE verification

### G5a — Independent stationary propagation

**Assessment — Reproduced for the specified scalar-wave equations.**

References — S1316–1576, 1710–1842, 1858–1896. J13102–14044.

I independently reconstructed the normalized modal fields from the archived Hessians, solved the 1D packet through a position recurrence, and propagated the optical packet using Fourier modes in the longitudinal direction and a transverse finite-difference recurrence.

This included all nine stationary cases, six flat references, three central cases and the refined cases.

| Verification quantity | Maximum absolute discrepancy |
|---|---:|
| Reconstructed modal values | \(9.55\times10^{-18}\) |
| 1D fitted acceleration | \(1.38\times10^{-14}\) |
| 1D final centroid | \(1.56\times10^{-14}\) |
| Optical longitudinal travel | \(8.00\times10^{-15}\) |
| Optical transverse displacement | \(1.12\times10^{-15}\) |
| Optical energy drift | \(6.70\times10^{-16}\) |

The charge-weighted acceleration predictor, attractive and anti-gravity signs, and archived optical measurements are credible for the specified preparations.

The stationary benchmark still normalizes each source to \(|U(0)|=0.008\). It measures response ratios and propagation in matched-depth fields. It does not determine an absolute gravitational coupling from a common physical source.

### R2-M3 — Optical timing and backward-energy interpretation

**Severity — Medium. R1 M3 partially closed.**

References — S1495–1512, 1534–1536, 1826–1842, 1877–1889. J13909–14044. O33–34.

The corrected synchronized Verlet velocity is implemented properly:

\[
\pi_0=-i\,\operatorname{sgn}(k_x)
\frac{\sin(\omega_V\Delta t)}{\Delta t}\Phi_0.
\]

The saved flat Bloch backward-region energy fraction of `1.5279588021676126e-10` reproduces.

The refined central delay also reproduces.

| Measurement | Value |
|---|---:|
| D4 central, 384 | `1.9801891992275313` |
| D4 central, 480 | `1.9697325280527875` |
| Absolute change | `0.010456671174743803` |
| D5 central, 384 | `1.4993533136758053` |
| Rule 2 central, 384 | `1.0081386734555036` |

Two qualifications remain.

First, the backward-energy field measures energy in the spatial region \(x<x_0-2.5s_x\). It is neither a spectral backward-branch decomposition nor a general upper bound on reflected energy. The variable-speed packet also uses one impact-point speed during initialization.

Second, the flat and curved calculations independently select their step counts using the maximum propagation speed. This introduces a temporal-dispersion difference into the flat subtraction.

I independently repeated the D4 comparison with identical step counts for each curved/flat pair.

| Comparison | Archived | Matched-step verification |
|---|---:|---:|
| Central delay, 384 | 1.98019 | 1.96318 |
| Central delay, 480 | 1.96973 | 1.95647 |
| Off-axis delay / clock-only WKB, 384 | 2.67553 | 2.40769 |

These checks used the corresponding flat-reference step counts. Matching both calculations to the curved step counts gives similar central results.

The central optical conclusion survives. The timing mismatch is comparable to or larger than the reported central refinement change.

**Remediation:** Use a common stable timestep for each curved/flat pair. Save the step count and distinguish spatial tail energy from modal negative-direction energy. Retain the finite-time stripe-displacement interpretation.

### G5b — Independent live reciprocal calculation

References — S1579–1707, 1844–1849, 1898–1908. J14045–14139. O36–41.

The new code genuinely evolves both complex wave packets and updates the metric from their combined instantaneous energy density.

I independently implemented its canonical recurrence with complex Fourier projection, combined adjacent momentum kicks, and independently fitted the centroids.

| Preparation | Saved \(a_1\) | Saved \(a_2\) | Force-balance error |
|---|---:|---:|---:|
| Bloch equal mass | +0.00244485336 | −0.00244509656 | 0.000049735 |
| Bloch unequal mass | +0.00370300174 | −0.00241337216 | 0.011326344 |
| Raw D4 graph | +0.01112010635 | −0.01112040684 | 0.000013511 |
| Wrong sign | −0.00258727449 | +0.00258753443 | 0.000050231 |

The maximum acceleration discrepancy was \(6.78\times10^{-15}\). The maximum sampled canonical charge drift in my independent implementation was \(6.67\times10^{-16}\).

The independent unequal/equal acceleration ratio was `0.9870252974494679`, compared with the archived `0.9870252974504043`.

The canonical charge conservation is also algebraically credible. The real symmetric spatial force operator preserves the imaginary bilinear charge during momentum kicks, and the real diagonal drift preserves it during position updates.

### R2-H3 — The live gate does not discriminate live gravitational feedback

**Severity — High. R1 H3 partially closed.**

References — S1592–1599, 1616–1648, 1662–1673, 2780–2793. J14208. O36–41.

I repeated all four reciprocal preparations while **freezing the metric after initialization**. The initial conditions, masses, measured Hessians, integration grids and durations were unchanged.

| Preparation | Frozen \(a_1\) | Frozen \(a_2\) | Frozen force-balance error |
|---|---:|---:|---:|
| Equal mass | +0.00243112 | −0.00243137 | 0.0000518 |
| Unequal mass | +0.00368094 | −0.00239320 | 0.0125358 |
| Raw D4 graph | +0.01108740 | −0.01108770 | 0.0000133 |
| Wrong sign | −0.00260522 | +0.00260549 | 0.0000525 |

The frozen unequal/equal acceleration ratio was `0.9842986977273653`.

**Every G5b physical threshold at S2786–2793 still passes.**

The live and frozen accelerations differ by less than 0.84% in these preparations. The implementation establishes that live feedback is present in the code. The gate does not establish that its advertised observables require that feedback.

There is also a remaining variational issue. The canonical matter energy implemented at S1620–1621 has the schematic form

\[
\mathcal H_{\rm m}
=\frac12\left[
c|P|^2+c|\partial_z\Psi|^2+
\frac{N^2}{c}m^2|\Psi|^2
\right].
\]

Its spatial-metric variation generally contains

\[
\frac{\partial\mathcal H_{\rm m}}{\partial\psi}
=
\frac12\left[
-c|P|^2-c|\partial_z\Psi|^2+
\frac{N^2}{c}m^2|\Psi|^2
\right].
\]

The update at S1622–1630 supplies only the energy-density source and imposes a zero second source.

My independent initial-state evaluation found nonzero projected spatial-source magnitudes, roughly 0.14–0.34% of the corresponding projected energy norms across the four cases.

The density-only update is a plausible weak, approximately nonrelativistic closure. Its derivation from the full coupled stationary action remains open.

Finally, the source normalization requires clarification. For a volume-averaged cosine-amplitude action, varying a local source term produces \(\langle\rho\cos qz\rangle\), whereas S1626–1627 use \(2\langle\rho\cos qz\rangle\). A coupling convention can absorb this factor, but the current arbitrary `g_cpl` provides no independent normalization test.

**Remediation:** Add the frozen-field control as a discriminating gate. Measure the evolving field and its influence beyond the initial common metric. Derive or explicitly approximate both matter-source components, specify the Fourier coupling convention, and test force or momentum balance under the resulting equations.

### R2-M4 — The live source update breaks reflection symmetry and lags the canonical state

**Severity — Medium. New finding.**

References — S1616–1631, 1633–1642, 1662–1673. J14046–14138.

The gradient energy of the link \(i\rightarrow i+1\) is assigned wholly to site \(i\) when constructing the metric source.

This breaks reflection symmetry under interchange of identically prepared packets.

I independently repeated the live recurrence with the same link energy divided equally between its two endpoints.

| Preparation | Archived force-balance error | Centered-source error |
|---|---:|---:|
| Equal mass | \(4.97346\times10^{-5}\) | \(3.42\times10^{-13}\) |
| Raw D4 graph | \(1.35110\times10^{-5}\) | \(3.91\times10^{-10}\) |
| Wrong sign | \(5.02308\times10^{-5}\) | \(5.28\times10^{-13}\) |

The unequal-mass error remains approximately 0.01136 after centering. The symmetry defect explains the small equal-mass imbalance, while the unequal-mass discrepancy has other contributions.

The time update also evaluates the energy using newly advanced positions, half-step momenta and the previous metric. It performs one metric update per step. Recomputing the field from the synchronized state yielded maximum sampled absolute field residuals of approximately \(7.36\times10^{-7}\) to \(1.97\times10^{-6}\).

These are small numerical effects. They weaken the exact stationarity and symplectic characterization. Canonical charge preservation alone does not establish symplecticity of the state-dependent update.

**Remediation:** Center the link energy, evaluate a synchronized constraint residual, and test timestep convergence or use a variationally consistent coupled integrator.

---

## 8. Adversarial certification audit

All semantic mutations below were applied to independent in-memory copies. Unless explicitly indicated, I regenerated both canonical digests. I exercised `derive_p53c_matrix` and `validate_envelope` separately.

### Improvements verified

The following defenses now work.

| Mutation | Outcome |
|---|---|
| Wrong upstream copied numerical reference | Rejected |
| Wrong upstream payload digest | Rejected |
| Wrong live script hash | Rejected |
| Altered T6 gamma formula | Rejected |
| Direct seed tampering without summary reconstruction | Rejected |
| UV control assigned the fundamental momentum | Rejected |
| Altered modal source coefficient | Rejected |
| Reversed acceleration predictor | Rejected |
| Negative checked charge drift | Rejected |
| Direct coarse substitution retaining coarse grid labels | Rejected |
| Matrix Boolean replaced by integer | Rejected |
| Warning suppression or excess warning-option fields | Rejected |
| Version with trailing newline | Rejected |
| Runtime of \(2^{1024}-1\) | Rejected |
| Missing symbolic runtime | Rejected |
| Nonfinite or excessively deep payload | Rejected |
| D4 graph replaced with `None` | Rejected |
| T1 object replaced with an empty list | Rejected |

These are real improvements over R1.

### R2-C1 — Contradictory PDE evidence still receives full certification

**Severity — Critical. R1 C2 remains open.**

References — S2360–2385, 2430–2501, 2503–2559, 2563–2600, 2780–2793, 2969–2983.

The validator now reconstructs the modal potentials and WKB denominators. It replays three stationary 1D cases and four reciprocal cases when enabled.

Its strongest mode still leaves material false-positive paths.

| Rehashed mutation | Replay off | Replay on |
|---|---|---|
| Multiply both Bloch two-body accelerations by 100 while preserving ratios | **Accepted** | Rejected |
| Scale all D4 common-box Hessians by 100, consistently renormalize G5a sources, retain original G5b measurements | **Accepted** | Rejected |
| Replace D5 stationary accelerations with exact predictors and impose arbitrary negative shifts | **Accepted** | **Accepted** |
| Alter a D5 graph optical displacement and its derived ratio coherently | **Accepted** | **Accepted** |
| Contradict a replayed packet's saved endpoint while retaining its shift | **Accepted** | **Accepted** |
| Replace all refined outputs with relabeled coarse measurements | **Accepted** | **Accepted** |
| Alter the unequal-mass preparation to equal masses and zero coupling, retain accelerations and forge its balance fields | **Accepted** | **Accepted** |

#### Attack A — Coarse-over-refined spoofing

I copied the coarse trapped packet, off-axis photon and central photon objects into their refined positions.

I then:

1. Relabeled the grids as `1024/3200` and `480/240`.
2. Adjusted longitudinal travel to preserve the recorded refined flat-reference differences.
3. Set all four refinement diagnostics to zero.
4. Regenerated both hashes.

Both public validators returned successful certification with replay enabled.

#### Attack B — Impossible central optical travel

I assigned the central flat references a longitudinal travel of `100.0` during a flight of `4.5`, consistently recomputed the central delay numerators and denominators, and retained the original passing ratios.

All central cases and the refinement passed. The envelope and overall weak-field verdict remained true with replay enabled.

#### Attack C — Decoupled reciprocal preparation

For the unequal-mass case I supplied:

- `m1 = m2 = 10.0`
- `g_cpl = 0.0`
- `L_box = -1.0`
- `z1_end = 100000.0`
- `U_max_final = -1.0`
- `newton3_force_balance_err = 0.0`
- `expected_a2_over_a1` equal to the measured ratio.

The original accelerations were retained.

The replay uses hardcoded preparation values and compares only the two fitted accelerations. It therefore reproduced the original calculation while accepting the contradictory saved preparation.

**Both `evidence_valid` and `track1_rule1_weak_field_passed` remained true.**

**Remediation:** Bind all archived preparation parameters, endpoints, shifts, fitted measurements and conservation diagnostics to the replay. Recompute the force balance and mass-ratio expectations from validated masses. Replay the refined and optical layers, or verify them against an independently trusted measurement manifest. Clearly distinguish structural validation from measurement verification.

### R2-H4 — Symbolic and graph evidence remains forgeable

**Severity — High. R1 H5 partially closed.**

References — S2053–2067, 2236–2352, 2631–2638, 2712–2716.

The following fresh attacks succeeded.

| Mutation | Strongest tested outcome |
|---|---|
| Set the D4 T1 mixed Hessian expression to `"0"` while retaining its passing saddle fields | Accepted with replay |
| Set graph \(\ell=-1\), `m0=False`, \(a_{\rm cut}=-2\), and negative mean degree | Accepted with replay |
| Reverse the seed order in a matched \(\xi=0\) control | Accepted |
| Copy the \(\xi=0\) TrLog measurements into the \(\xi=-1\) control | Accepted with replay |
| Set the reported disordered scalar shear mean to −1000 | Accepted with replay |
| Replace open seams with identical statements that all named problems are solved | Accepted with replay |
| Reverse the signs of all \(q_2\) raw species Hessians and consistently reconstruct their summaries | Accepted with replay |

The last attack is especially consequential. It gives a **negative induced coefficient** in the UV control and still passes G2 because S2712–2715 require only an upper bound.

The seed reconstruction is useful against isolated numerical changes. It does not authenticate seed identity or enforce the relationships the paired controls require.

The graph metadata checker also omits \(\ell,m_0,a_{\rm cut}\) and mean degree. T1's mixed and spatial Hessian strings are only required to be nonempty.

**Remediation:** Validate canonical symbolic expressions and every scientific preparation parameter. Bind ordered seed identities and shared baseline arrays across matched controls. Require the expected signs as well as the UV inequality. Archive primitive shear measurements and distinguish mutable self-consistency checks from authenticated production evidence.

### R2-H5 — Execution, evidence and physical verdicts remain coupled

**Severity — High. R1 H5 partially closed.**

References — S2171–2178, 2195–2202, 2224–2234, 2347–2352, 2643–2652, 2799–2889.

There is genuine improvement. I constructed coherent D3 seed-level responses with positive determinants, recomputed their summaries and regenerated the matrix.

The resulting outcome was:

- `evidence_valid = True`
- `track1_rule1_weak_field_passed = False`
- `validate_envelope = True`

That is an appropriate adverse physical outcome for a valid experiment.

The separation is incomplete elsewhere.

- S2171–2178 classifies undesired continuum gravity signs and controls that approach the target as invalid evidence.
- S2195–2202 requires favorable convergence trends inside evidence validation.
- S2224–2234 requires the preferred transport witness to succeed and adverse controls to fail.
- S2347–2352 requires the disordered shear comparison to favor the expected outcome.
- S2874–2888 assigns `execution_valid`, `evidence_valid` and `run_valid` the identical Boolean `ev_ok`.
- Several control gates are fixed to `False`, and several explanatory notes remain favorable even if the associated mechanism fails.

I changed the D4 graph reverse-intertwining error to `0.02`. The experiment was classified as invalid evidence instead of returning an adverse G4 mechanism verdict.

G6 is excluded from `derived_all` directly, but failures of its validation still invalidate the common evidence predicate. Its epistemic separation is therefore only partial at the adjudication level.

**Remediation:** Establish separate predicates for successful execution, complete and internally consistent measurements, and each mechanism's physical performance. Derive control outcomes from their own measurements. Generate explanatory notes conditionally from the resulting verdicts.

### R2-M5 — Both public validation functions can still raise exceptions

**Severity — Medium. R1 M4 partially closed.**

References — S93–149, 251–276, 2133–2139, 2300–2307, 2534–2559, 2575–2599, 2786–2793.

Observed failures include:

| Mutation | Result |
|---|---|
| Remove an archived scalar `H0_seeds` array | `KeyError` |
| Replace the main D4 stationary case with `None` | `TypeError` |
| Set unequal-mass \(a_1=0\) | `ZeroDivisionError` |
| Set unequal-mass `expected_a2_over_a1` to a string | `TypeError` |
| Insert finite `1e308` into a Hessian seed under `-W error` | Escaping `RuntimeWarning` from overflow |

The zero-acceleration and missing-seed failures were also confirmed with replay enabled.

Additional malformed cases received acceptance:

- Bloch `mode=True` in place of integer `1`.
- Warning options `["error","error::a..b"]`.
- Warning options `["error","error::::²"]`.
- A version string using Arabic-Indic digits, `"١.٢"`.

The exact recursive matrix comparison works correctly. Integer metadata elsewhere still relies on ordinary Python equality.

**Remediation:** Validate complete nested schemas before array conversion, indexing or arithmetic. Check finite derived quantities and safe denominators. Use type-exact integer metadata and ASCII numeric grammars. Make both public validation entry points return structured invalidity for all malformed supported JSON inputs.

### R2-L1 — Provenance and stdout verification remain incomplete

**Severity — Low. R1 L2 partially closed.**

References — S168–188, 2892–2983, 3083–3112, 3149–3167.

The new envelope digest correctly covers the scientific payload digest and provenance. Live script and upstream-file existence are now checked when requested.

Three issues remain.

1. Runtime and worker fields are still excluded recursively by name. I changed the top-level runtime, assigned `9999` workers and inserted an unchecked nested `runtime_s` object without changing either digest. Validation succeeded.
2. `format_stdout` defaults to `replay_fast_pdes=False`. A fabricated 100-fold two-body acceleration change rejected by default envelope validation still generated `Overall ENV_VALID: True` through default stdout regeneration.
3. Removing `expected_a2_over_a1` from the equal-mass case passed envelope validation with replay enabled and subsequently caused `format_stdout` to raise `KeyError`.

An unkeyed digest establishes internal consistency. An independently trusted record is necessary to distinguish deliberate coherent rewriting from original production data.

**Remediation:** Enumerate exclusions by exact path, require every field consumed by stdout, and bind formatted certification status to the same verification mode used to adjudicate the envelope.

---

## 9. Revised gate disposition

| Gate | Round 2 disposition |
|---|---|
| G1 — Continuum Bloch | **SCOPED CLEAR** for the regulated finite-basis scaling calculation and common-box modes |
| G2 — Raw finite graph | **NOT CLEAR** as converged microscopic EH emergence. Principal raw attractive signs verified |
| G3 — Balance and density | **PARTIALLY SUPPORTED** for the tested preparations. Density attribution remains confounded |
| G4 — Spin and isotropy | **SCOPED CLEAR** for independently reconstructed reverse-link algebra and crystal anisotropy. Supplied covariance certification remains defective |
| G5a — Stationary propagation | **SCOPED CLEAR** for the stated scalar-wave benchmark, with timing and observable qualifications |
| G5b — Live reciprocal propagation | **SCOPED CLEAR** for the implemented density-only quasistatic recurrence. **NOT CLEAR** as a discriminating demonstration of self-consistent gravity |
| G6 — Prescribed ceiling | **CLEAR** as prescribed arithmetic only |
| P53C — Evidence certification | **NOT CLEAR** |

## 10. Physical scope and recommended disposition

The strongest surviving conclusion is that a regulated, balanced spectral calculation can produce a cross-linked scalar response with the desired dimensional trend, and that particular finite disordered graph preparations now reproduce the attractive saddle signs without baseline subtraction.

The corrected graph uses a specified metric-dependent weighted kernel, prescribed proper-volume redistribution, Clifford structure, spin connection, Wilson term and regulator. It does not yet derive those microscopic material laws or establish a contact-grain packing interpretation.

The reciprocal wave calculation provides a useful connection to the Newtonian free-fall program. Both packets respond to a common field reconstructed from their evolving energy densities. However, the frozen-field control passes the same physical gate, the coupling is specified externally, and neither the full gravitational stress source nor the dynamical selection of the stationary saddle has been derived.

The four physical seams at J14189–14194 remain open, including Lorentzian graph dynamics, continuum convergence, the origin of the bulk curvature scale and live \(4+1\)-dimensional free fall of draining mouths.

### Remediation priority

1. **Close the PDE certification bypasses** and make both validators total over malformed inputs.
2. **Separate evidence validity from physical outcomes** throughout the matrix.
3. Replace the tautological spin-covariance test and correct its control reporting.
4. Resolve finite-density, transverse-volume and clock-curvature systematics.
5. Separate coordinate redistribution from uniform-volume compensation.
6. Add a discriminating live-versus-frozen test, centered source deposition and a controlled matter–metric variation.
7. Match temporal discretizations in the optical flat references.

---

## Final audit disposition

**NOT CLEAR — 1C / 5H / 5M / 1L.**

Retain the corrected transport orientation, independently supported continuum response, verified principal raw graph signs and reproduced PDE measurements as substantive results.

Suspend the overall `SCOPED_TRACK1_PASS_WEAK_FIELD` certification pending remediation of the remaining critical and high-severity findings.

**Repository changes — none. Commits — none.**