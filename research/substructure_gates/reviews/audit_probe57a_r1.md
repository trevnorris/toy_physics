# Probe 57A — Independent adversarial referee report

## Summary and explicit verdict

**Verdict: FAIL**

**Scope:** The submitted implementation does not establish the claimed rigorous pre-BVP falsification of the frozen candidate bench. The exact algebraic obstructions largely survive independent scrutiny, and several finite-graph response measurements are reproducible. However, the excursion calculation, Einstein-frame vacuum-depth test, TT transport, infrared certification, and standalone validator contain substantive deficiencies.

The archived **0/20 promotion count is reproducible as a decision-table outcome**. Its interpretation as a demonstrated physical exclusion of every candidate is unsupported. I recommend keeping P57B deferred and correcting P57A before accepting the screening result.

I inspected only the four authorized files. All independent calculations and mutation tests were performed in memory with `python3 -B -W error`. No repository files were modified.

### Reference key

| Label | File |
|---|---|
| **P** | [PROBE57_SINGLE_RULE_GRAIN_PLAN.md](research/substructure_gates/PROBE57_SINGLE_RULE_GRAIN_PLAN.md) |
| **S** | [Preflight Python implementation](research/substructure_gates/utils/probe_3d_stage3_s02_p57a_single_rule_preflight.py) |
| **J** | [Archived JSON results](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_results.json) |
| **O** | [Archived stdout](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_stdout.txt) |

---

## [CRITICAL]

### C1. Eq. (2) is evaluated in the wrong frame and on an incomplete excursion

**References:** P:41–48, S:1277–1290, 1884–1895, 1930–1941, 2011–2017, 2151–2160. J:1145–1213.

The mathematical inequality itself is correct. Its implementation violates two necessary hypotheses.

1. The code extracts barriers and vacuum depths directly from the Jordan-frame potential \(V_J\). Eq. (2) requires extrema and depths of
   \[
   U(s)=V_J(s)/F(s)^{5/3}.
   \]
   The curvature ratio \(r\) likewise requires Einstein-frame vacuum depths.
2. The code substitutes the five-point excursion \(d_I\) for the **complete monotone wall excursion** \(\delta\). C2b, C3, C4 and C5 use response endpoints \(s=\pm1.6\), although their reported potential minima occur at \(\pm1.8\) for K0 and \(\pm2\) for log.

The C4 K0 result at \(f=0.05\) exposes the consequence directly.

| Quantity | Archived value |
|---|---:|
| Eq. (2) LHS | 0.08024962613768817 |
| Eq. (2) RHS | 0.07789556334952516 |
| \(d_I\) | 0.4372179690522045 |
| Jackknife SE of \(d_I\) | 0.1068165344844279 |
| \(R_{\rm LCB}\) | 0.4970261621342118 |

Holding the archived depths fixed, an excursion of **0.44377532445153** reverses the Eq. (2) decision. That requires only a **1.50%** increase. The reported excursion uncertainty alone is approximately 24%.

Furthermore, the selected contact is an arbitrary midpoint of each seed's allowed interval. Failure there cannot exclude all admissible contacts.

**Fix:** Construct \(U\) on a common, sufficiently resolved response grid, locate its stationary vacua, integrate the complete canonical path, and propagate uncertainty through the entire calculation. Optimize or bound the result over the admissible common contact interval.

### C2. Negative kinetic stiffness is clipped into a fictitious canonical excursion

**References:** P:41–43, S:1929–1939, 1985–2034. J:742–760, 1151–1169, 1291–1307.

The implementation computes

```python
integrand = np.sqrt(np.maximum(KE_arr, 0.0) / M0)
```

The canonical field transformation used to derive both inequalities requires positive \(K_E\). There is no real canonical excursion through a negative-stiffness interval.

**Ten of the fourteen primary rows with finite \(R\) have negative sampled \(K_E\)**, including eight non-control rows.

Examples under K0:

| Candidate | Minimum \(K_E\) | Reported \(R\) |
|---|---:|---:|
| C2b | −0.32386066810142633 | 1664.957178057463 |
| C4, \(f=0.05\) | −0.05718073272559369 | 12.579399987810993 |
| C5, \(K_{\rm bare}=0.5\) | −0.18853634476669093 | 59875.73 |

A reliable negative stiffness could independently reject a candidate. Clipping it does not establish either canonical inequality.

**Fix:** Return undefined canonical observables whenever the required positivity hypotheses fail. Report kinetic instability separately, with uncertainty and momentum convergence. Apply the same rule inside every jackknife replicate.

---

## [HIGH]

### H1. The TT operator omits second-order geodesic contributions to spin transport

**References:** S:955–1025, 1037–1059, 1584–1589, 1744–1753.

The volume-preserving metric and continuum Ricci normalization are correct. The distance construction incorporates the leading geodesic relaxation. However, `_int_a` evaluates the connection along the unperturbed straight \(z\) path. The midpoint tangent also lacks the complete second-order geodesic correction.

I independently solved the geodesic boundary-value equations for a unit horizontal link at \(z=0.5\), \(q=\pi/2\).

| Shear amplitude | Exact spin angle | Implemented angle | Difference divided by \(\epsilon^2\) |
|---:|---:|---:|---:|
| 0.04 | −0.0229887703 | −0.0228517034 | −0.08567 |
| 0.02 | −0.0112986786 | −0.0112654030 | −0.08319 |
| 0.01 | −0.0056012090 | −0.0055930127 | −0.08196 |

The limiting coefficient agrees with the independent prediction \(-q^3/48=-0.0807455122\).

This error occurs at precisely the order entering the metric Hessian. Its aggregate impact on \(MF\) remains unquantified. Step halving alone cannot remove a missing second-order term.

**Fix:** Include the perturbed geodesic in the connection integral and tangent construction through second order. Verify the complete operator Hessian against independently solved geodesics on representative links.

### H2. G4 certifies infrared stability despite substantial finite-volume dependence

**References:** P:88–89, S:2194–2248, 2392–2400. J:1411–1956. O:29–33.

The eight reported free-\(q^4\) intercepts reproduce numerically. Their interpretation is problematic.

At identical physical momentum, Box3's second harmonic gives only **53.5–57.7%** of Box1's first-harmonic response across the eight candidate/regulator combinations. The fit uses the latter while excluding the former. Momentum and box length therefore remain substantially confounded.

C2c is especially problematic. Independent inverse-matrix evaluation of the log Hessian on the two BoxRes realizations gives:

| BoxRes seed | \(K_J\) | Minimum singular value |
|---|---:|---:|
| 0 | +0.7795995266 | 0.0016564552 |
| 1 | −0.0248679639 | 0.0126342809 |

These reproduce the archived mean \(0.37736578131463244\) and SE \(0.4022337452444507\). The jump is associated with a near-singular fermionic response. K0 exhibits the same instability.

G4 checks positive intercepts and positive Box3 means. It imposes no effective resolution, direction, equal-momentum, uncertainty, or fit-quality requirement.

**Fix:** Require matched-momentum volume convergence, additional low-momentum measurements at fixed geometry, uncertainty on the intercept, and explicit near-gap sensitivity tests. Classify C2c IR stability as unresolved.

### H3. The twist-gap veto conflates interior crossings with bulk endpoint gaps

**References:** P:58–59, S:1319–1332, 2019–2038, 2251–2269. J:785–803, 2516–2564.

Only seven twist vectors and ten masses are sampled. The rejection rule takes the lowest gap anywhere in the entire nominal scan range, expanded by another \(0.15\), and applies an undeclared \(0.02\) threshold.

For C2b, C4 and C5, the quoted worst 3A gap of \(0.002566668064865529\) occurs at \(m=-0.6\). Their reported K0 extrema are at \(m=-4.924\) and \(-4.744\).

In fact, because \(D\) is anti-Hermitian and \(0\preceq R_1\preceq 2r_W/\ell\),

\[
s_{\min}(D+R_1+mI)\ge |m|-2r_W/\ell
\]

for sufficiently negative \(m\), independently of the twist. At \(m=-4.744\), this gives a gap of at least **2.4363076923076923**. For \(R_2\), the corresponding bound is **0.1286153846153848**.

The deep endpoints are therefore demonstrably gapped. Their likely trivial topological sector is a separate and substantive objection.

**Fix:** Score actual exterior gaps, core gaps, and intervening branch transitions separately. Establish the finite-graph topological sector independently of the smooth Gaussian threshold.

### H4. C3 receives mathematical rejection reasons for undefined observables

**References:** S:1991–2034. J:942–1073. O:56–57.

Both C3 rows have null \(R\), yet both are labeled as exceeding the excursion bound. Their Eq. (2) RHS and core \(K_E\) are replaced by zero.

I independently evaluated the log determinant through direct LU factorization using the submitted TT operators. The Box3 ensemble at \(s=+1.6\) gives approximately

\[
MF=-0.00107069\pm0.00087502.
\]

The positive core value also reproduces. The negative endpoint is only approximately 1.22 standard errors below zero, before accounting for TT systematics.

**Fix:** Distinguish unavailable observables, uncertain gravitational positivity, and established instabilities. Archive the actual minimum, its location and uncertainty. Remove the unsupported C3 Eq. (1) and Eq. (2) rejection reasons.

### H5. The standalone validator accepts scientifically contradictory results

**References:** S:2345–2448, 2568–2758. J:2643–2722.

I exercised the actual `main(--validate-only ...)` path with in-memory file substitutions, keeping upstream file access disabled to respect the four-file restriction.

After recomputing the canonical digests and companion output, the validator accepted each of the following independently:

- A rejected C1 row changed to `KEEP_FOR_P57B` while retaining its rejection reasons.
- A duplicated regulator row replacing the other regulator.
- A fabricated survivor list.
- C4's \(d_I\) changed to zero while retaining its original \(R\).
- An inverted Eq. (2) verdict.
- A negative IR intercept retaining `ir_positive=True`.
- A fabricated relaxation-sweep LCB.
- An all-zero script SHA-256.
- `probe54_run_valid=False`.
- A modified continuum curvature reference.
- A closed open-seam entry and a gate count changed from six to zero.

A malformed module runtime and duplicate JSON key also passed without recomputing digests.

The hashes provide useful corruption detection. The submitted validator falls short of independent scientific reconstruction.

**Fix:** Require exact candidate/regulator identities, nested schemas, consistent gates and survivor lists, mathematical reconstruction of all derived fields and sweeps, script-hash equality, strict duplicate-key rejection, and complete provenance validation.

### H6. C5's hopping estimator contains a spurious constant-mode contribution

**References:** P:78, S:1717–1726, 1911–1914. J:1285–1295.

For degree-normalized \(W\), generally \(W\mathbf1\ne\mathbf1\). The implemented \(I-W\) quadratic form consequently penalizes a spatially constant scalar, unlike the planned pair-difference action.

The estimator omits the uniform-direction subtraction.

My independent Box3 calculation gives the following ensemble means.

| Unit hopping response | Value |
|---|---:|
| Implemented | 1.09231158 |
| Spurious constant component | 0.12180235 |
| Corrected under the script's normalization | 0.97050923 |
| Literal planned ordered-pair action per volume | 0.05766190 |

At \(K_{\rm bare}=0.5\), the corrected K0 core \(K_E\) under the script's continuum normalization is approximately 0.48590, versus the reported 0.54680.

**Fix:** Use \(\operatorname{diag}(W\mathbf1)-W\) for literal pair-difference hopping, or explicitly subtract the uniform response. Freeze and document the conversion between microscopic and continuum hopping coefficients.

---

## [MEDIUM]

### M1. Eq. (4) is a sampled screen with an unverified stationarity assumption

**References:** P:49–57, S:1245–1289, 1877–1888, 2029–2032. J:806–940.

The exact interval requires \(L'(0)=0\) for the specified central extremum. C2c's out-of-sample tadpole differs from zero by approximately **6.78 SE for log and 6.93 SE for K0**.

The statistic \(h(s)\) then contains a \(-L'(0)/s\) contribution. A grid maximum cannot establish the exact supremum. Averaging individual interval endpoints also fails to demonstrate a single common contact.

The two calibration seeds are genuinely disjoint from production. I found no evidence of production-seed recalibration. However, the calibration uses the mean of per-seed ratios, and its uncertainty is excluded from the subsequent jackknife.

**Fix:** Specify the ensemble stationarity criterion, propagate calibration uncertainty, refine the extrema adaptively, and evaluate the common contact interval under a declared disorder criterion.

### M2. The jackknife arithmetic passes, but the confidence interpretation is overstated

**References:** S:1893–2009, 2151–2160. J:681–690, 1158–1170, 2037–2047.

All 21 finite primary and sweep \(R\) estimates satisfy the archived \(d_I^2/d_{\rm cap}^2\) relation. The leave-one-out SE and \(R-2\,SE\) arithmetic reproduce to floating-point precision.

However:

- Four Box3 seeds provide limited confidence calibration.
- The five-point derivative of \(\ln F\) enters squared, creating sensitivity to noise and profile spacing.
- The estimated uncertainty excludes contact selection, calibration, grid error, IR extrapolation and geometry systematics.
- C2a K0 changes from \(R_{\rm Box1}=4183.738718161778\) to a Box3 value of approximately 237.82.

The reported LCB is a two-SE screening statistic with unestablished coverage.

**Fix:** Archive seed-level profiles, demonstrate grid convergence, propagate all common fitted quantities, and report uncertainty separately from systematic sensitivity.

### M3. The optical stencil is correct, but its physical interpretation exceeds its controls

**References:** P:60–61, S:1401–1542, 2129–2148, 2402–2414. J:1957–2018.

The Peierls waves, quartic Richardson stencil, mixed-channel symmetrization, wave factors and contractible triangle closure test are correct.

Three limitations remain:

- The isotropic simple-area coefficient is \(1/15\) for fixed area in four dimensions and **\(1/35\)** for fixed full area in five dimensions. The ratio \(C_{22}/C_{40}=+1\) survives.
- The determinant calculation uses \(q\ell=1.021\). Converting wave averages to uniform-field coefficients assumes locality that has not been demonstrated at that momentum.
- The nominal \(C_{22}/C_{40}\) actually divides by \((C_{40}+C_{04})/2\) per seed. For the naive fermion channel the denominator is statistically consistent with zero.

The optical core preparation also uses \(x_B=0.35^2\), while C2b uses \(x_{Bc}=0.25\). G5 does not establish candidate-specific optical behavior or isolate the Wilson term as the cause.

**Fix:** Test matched candidate preparations, report the linear combination \(C_{40}+C_{04}+C_{22}\) with covariance, and establish wavevector convergence.

### M4. The claimed seven exact proofs have narrower coverage

**References:** P:38–61, S:537–868.

The algebraic results are substantially correct. Their demonstrated scope needs tightening.

| Test | Independent assessment |
|---|---|
| T1 | Correct \(3W(k_-+k_+)\), \(4/3\) Einstein-frame factor, tension inequality, and \(H_{tt}=Mq^2\). Requires proper wall width and positive canonical kinetic metric. |
| T2 | Correct proper-time integrals and square completion under matched common-mass assumptions. The inert-neutral bound additionally fixes the reference core preparation and inert normalization. |
| T3 | Correct noncommuting Wilson signs and paired affine elimination. The symbolic affine test explicitly demonstrates log. K0 follows from increasing concavity. |
| T4 | Correct diagonal cancellation, divided differences, and tadpole factor. Zero \(K_E(0)\) follows for local even slots without an independent kinetic rule. |
| T5 | Correct homogeneous repaired-3B isospectrality and contracting homotopy under the stated linear, gapped assumptions. The chain gap is preparation-specific. |
| T6 | Correct logarithmic Bessel asymptotic and positive-energy identity with vanishing boundary term, positive weight and nontrivial nonnegative mass-squared. The code samples the asymptotic rather than deriving the full propagator. |
| T7 | Correct Euclidean continuation, single-cone condition, self-dual cancellation and wave averages, subject to the dimensional qualification above. |

The symbolic pass count should distinguish algebraic identities, numerical examples and physical assumptions.

### M5. Candidate pricing and executed parameter coverage are incomplete

**References:** P:29–31, 65–89, S:250–345, 1277–1279, 1911–1914, 2277–2293.

The executed bench adds C2 variants, uses the deep-negative preparation for C3–C5, and performs the extended relaxation sweeps only under K0. C4 models inert neutrals algebraically. Its potential and contact quantities are inherited without explicit multiplicity normalization.

The plan requests \(g\)-versus-multiplicity scaling, a common wall preparation, and an inert-versus-responsive neutral comparison. Those are incompletely specified or absent.

**Fix:** Record the exact action normalization and contact scaling for each tier. Treat the present sweeps as conditional sensitivity calculations.

---

## [LOW]

### L1. Provenance and reporting qualifications

**References:** S:98–105, 394–422, 475–529, 2597–2620, 2742–2754. J:2684–2722.

- The archived script hash, payload digest, envelope digest and exact companion stdout bytes all match independently.
- The embedded Probe 54 and Probe 56 hashes agree between source and archive. Their underlying files were outside the authorized inspection scope.
- Missing companion stdout is silently accepted.
- The four artifacts do not independently establish two-run bit-exact determinism, guarded-launch conditions or historical parameter freezing.
- Some displayed zero core stiffness values are positive quantities rounded to four decimal places, particularly C4.

**Fix:** Require the companion for archival acceptance, distinguish unavailable upstream verification explicitly, and use scientific notation for small response values.

---

## Independent verification checks

| Check performed | Outcome |
|---|---|
| Independent proper-time quadrature for \(J_{3/2},J_{5/2}\) | Maximum relative discrepancy \(2.22\times10^{-16}\) |
| Continuum inert-neutral bounds | Reproduced \(f_{\max}=0.022142541015553796\), \(f_{\min}=0.07685295331537878\) to floating-point precision |
| Nonuniform 3A expansion and repaired-3B synthetic spectrum | Residuals below \(1.5\times10^{-13}\) |
| Flat/TT Hermiticity, gauge covariance and periodic midpoint integration | Residuals below \(10^{-15}\) on synthetic graph |
| Independent geodesic and Spin(5) transport | **Failed at second order** |
| Independent Box1 log inverse-Hessian calculation | \(0.0010927795337630157\), matching archived \(0.0010927795337629799\) |
| Independent synthetic eigenbasis versus FD, log/K0 | Relative errors \(1.09\times10^{-9}\), \(1.14\times10^{-8}\) |
| C2c BoxRes direct inverse response | Reproduced instability and identified near-singular seed |
| C3 log direct LU determinant response | Reproduced positive core and negative outer mean |
| All eight IR regressions | Intercepts reproduced within \(1.05\times10^{-17}\) |
| All 21 finite \(R\), jackknife and LCB rows | Arithmetic reproduced |
| Synthetic quartic stencil with parity contamination | Recovered injected coefficients \(7,11,-14\) |
| AST assertions and direct RNG imports/calls | Zero |
| Warning hygiene of independent checks | Passed under `-B -W error` |
| Original archive and exact stdout comparison | Passed |
| Corrupted stdout, stale payload, wrong primary jackknife SE, wrong upstream hash | Correctly rejected |
| Semantically contradictory rehashed mutations | **Incorrectly accepted** |

## Epistemic scope and disposition

The explicit scope statements at **S:55–60** and **J:2657–2682** are appropriate. I found no claim establishing dynamical compact-\(U(1)\) behavior, real-time unitarity, determinant-phase consistency, anomaly inflow, or E06-2 live two-body Newtonian free fall.

The strongest surviving results are the exact negative controls, the conditional continuum obstruction, the finite-graph diagonal-canceling Hessian estimator, and evidence of serious difficulties for the deep-negative branch.

**Final recommendation:** Retain those results with their stated assumptions. Withdraw certification of G4 and G6 and the claimed rigorous universal rejection of the bench. Keep P57B closed pending correction and re-evaluation of the affected measurements. No candidate has earned promotion from this audit.