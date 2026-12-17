# Probe 56 — Independent Round 3 Audit

**Verdict: NOT CLEAR**

**Critical 0 / High 1 / Medium 2 / Low 4**

| Area | Assessment |
|---|---|
| Archived static infrared gravitational exchange | SCOPED CLEAR |
| Matched-width Fourier inversion | SCOPED CLEAR |
| Breathing resonance and screening | SCOPED CLEAR |
| Validator and evidence integrity | NOT CLEAR |
| Determinism, guard receipts and upstream pins | CLEAR |

**Scope.** Independent, read-only audit of `probe56_v3` at HEAD `0791b673bc2a20ebf5142e8733008ae735365fba`. I examined both prior reports, the implementation, archived measurements, both determinism runs and the three actual upstream dependencies. I independently reconstructed the digests, tested the validator and CLI, and recomputed analytical relationships from archived data.

I did not replay numerical or CAS production jobs. The mandatory guard writes repository-local logs, which conflicts with the read-only mandate. Consequently, the audit verifies the archived arithmetic and implementation without independently regenerating the underlying field solutions.

No repository files were modified. No commits were created.

**The archived infrared result survives review.** Clearance remains withheld because materially contradictory evidence can still pass all six gates, including through the CLI with regenerated companion stdout.

### File references

- **P56** — [Python implementation](research/substructure_gates/utils/probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening.py)
- **JSON** — [Archived results](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json)
- **OUT** — [Archived stdout](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt)
- **R1** — [Round 1 audit](research/substructure_gates/reviews/audit_probe56_r1.md)
- **R2** — [Round 2 audit](research/substructure_gates/reviews/audit_probe56_r2.md)

## 1. Round 2 findings disposition

| ID | Disposition | Independent evidence |
|---|---|---|
| R2-H1 | **PARTIALLY RESOLVED** | All original individual examples rejected. Exhaustive deletion and type sweeps passed. Coordinated contradictions and unchecked physical domains remain. P56:2978–3362, 3570–3718, 3942–3987. |
| R2-M1 | **PARTIALLY RESOLVED** | Exact environment checks, canonical classifications, UTF-8 handling, provenance schema and stray-runtime rejection work. Companion comparison accepts altered newline bytes. Failed-proof schemas remain incomplete. P56:2805–2953, 4290–4308. |
| R2-M2 | **RESOLVED** | Matched Gaussian contour and cubic-spline Filon use identical smoothing and analytical restorations. Recomputed all 27 source-radius comparisons. P56:1889–1953, 2015–2058. |
| R2-M3 | **PARTIALLY RESOLVED** | Constant-contact dependence eliminated, independent difference pairs and shared-mass predictions implemented, Window B ordinates archived. The broader contact-invariance claim remains conditional on the quadratic subtraction. P56:1724–1829. |
| R2-M4 | **RESOLVED** | Physical-photon and coincident gamma are explicitly separated, with canonical UV qualification. P56:1605–1638, 1832–1837, 4164–4168. |
| R2-L1 | **RESOLVED** | Correct `+Jsig` annotation and contracted Bianchi sign. P56A heading now distinguishes derivations and conditional benchmarks. P56:407, 552–577, 4122. |
| R2-L2 | **RESOLVED** | Both illustrative regimes retain finite logarithmic gap and orbital predictions with underflow flags. P56:2300–2336, JSON:1277–1312. |
| R1-L1 | **RESOLVED** | Three screening grids support an independently reconstructed apparent order of approximately 4.00146 at the specified surface geometry. P56:2262–2284. Scope remains restricted to that preparation. |

**Disposition total — 5 resolved, 3 partially resolved, 0 wholly open.**

## 2. New findings

### High

#### R3-H1 — Physically contradictory evidence still passes all six gates

**P56:1392–1433, 2509–2528, 3015–3038, 3054–3136, 3301–3362.**

I independently recomputed both digests after each mutation.

The following examples returned `(True, True, [])`.

| Accepted mutation | Contradiction |
|---|---|
| Scalar `E00_m_E22_rel_src = 0` | Impossible given the archived individual residual norms. |
| Dirac `max_ode_res = 100` | Incompatible with successful BVP convergence at tolerance `1e-10`. |
| LeftFace or K4 `cons_err_fd4 = 100` | Gross conservation failure accepted. |
| `H_face_proper = 100` | Exceeds the maximum separation of 24 permitted by the root brackets. |
| Scalar `m_ext = 100` | Contradicts the fixed preparation `0.25`. |
| Scalar `c2_cont = 1` | Contradicts the nonpositive integral at P56:1132. |
| Exchange `k_minus` and `k_plus` | Reverses the pinned asymmetric background while preserving symmetric combinations. |
| Production refinement `a_pk_q_keff = 0` | Contradicts the identical momentum-scan measurement. |
| Subtract `0.5` from all four refinement gamma values | Preserves every convergence difference while contradicting the production momentum scan. |

The residual example establishes an exact mathematical inconsistency. The reverse triangle inequality requires

\[
\frac{\|E_{00}-E_{22}\|_\infty}{S}
\geq
\left|
\frac{\|E_{00}\|_\infty}{S}
-\frac{\|E_{22}\|_\infty}{S}
\right|
=5.1486625801348135\times10^{-6}.
\]

The validator accepts zero.

I also confirmed that this mutation exits **0** through `--validate-only --stdout-check` with matching regenerated stdout.

**Required correction.** Enforce norm inequalities, fixed preparation parameters, physical bounds, convergence-compatible BVP residuals, conservation criteria and equality between independently archived measurements of the same quantity.

### Medium

#### R3-M1 — Canonical momentum grids do not prevent duplicated experiments

**P56:1436–1465, 2354–2360, 3492–3518, 3942–3967.**

The original duplicated K1 rows are rejected. However, copying the first measurement into every row while retaining each original momentum passes validation and the companion-checked CLI.

The flat system implies

\[
\Phi_{\rm eff}(q)
=-\frac{2}{3M}\,b^\mathsf{T}A(q)^{-1}b,
\]

where \(A(q)\) includes positive momentum-dependent bulk and Robin terms. Its magnitude must decrease strictly with positive momentum for the fixed nonzero source. Identical responses across these three momenta violate that requirement.

Other accepted contradictions include:

- K1 `gww_rel_res = 100`.
- K3 boundary leakage ratio `2`, although its definition bounds it by one.
- Negating all three Window B ordinates while preserving the fitted mass.
- Setting `live_qmax5 = 1e20` without affecting G5.

The Window B sign reversal also passed the companion-checked CLI. The three-point mass estimator is invariant under an overall sign reversal, while its inferred residue changes sign.

#### R3-M2 — Real-space decomposition and thin-wall reference remain insufficiently linked

**P56:1962, 1988–2004, 2093–2108, 3570–3576, 3640–3670.**

Accepted mutations include:

| Mutation | Result |
|---|---|
| First-radius `yuk_d0_over_pk = -999` | Valid |
| First-radius `rem_sc_over_pk = 999` | Valid |
| `thin_rs2_gamma = 999` at the first radius | Valid |
| At \(r/\ell_{\rm eff}=1\), replace `thin_rs2_gamma` with measured `gamma_pk` | Valid, including companion-checked CLI |

The last example artificially turns the G4 thin-wall comparison into exact agreement.

The archive supplies sufficient information to check

\[
\frac{\Phi_i}{\Phi_{\rm pk}}-1
=
\frac{\Phi_{Y,i}}{\Phi_{\rm pk}}
+
\frac{\Phi_{{\rm rem},i}}{\Phi_{\rm pk}}.
\]

The genuine archive satisfies this identity to relative floating-point precision. The validator does not enforce it.

The three available pinned Probe 54 thin-wall reference values should also constrain their corresponding rows.

### Low

#### R3-L1 — Companion stdout comparison is not byte-exact

**P56:4290–4308.**

`Path.read_text()` performs universal newline translation.

| Companion mutation | CLI exit |
|---|---:|
| Genuine stdout | 0 |
| Extra printable byte | 1 |
| Run A stdout paired with Run B JSON | 1 |
| LF converted to CRLF | **0** |
| LF converted to CR | **0** |

The automatic companion-discovery path exhibited the same CRLF behavior in an in-memory test.

Compare `read_bytes()` directly against `format_stdout(doc).encode("utf-8")`.

#### R3-L2 — Failed-proof validation permits malformed predicate evidence

**P56:2937–2953.**

With T3 marked failed and the aggregate counts and gates consistently updated, the validator accepts both:

- An unchanged collection of entirely successful T3 predicates.
- `left_robin_diffs = [None, 1, {}]`.

Both exit 0 with `--allow-failed-run`.

Failed evidence still requires a complete nested schema. This finding does not permit a passing run to contain those malformed predicates.

#### R3-L3 — Contact invariance requires a narrower qualification

**P56:1121–1134, 1333–1334, 1724–1727, 1777–1799, 4187.**

The new diagnostics are invariant under \(y(q)\mapsto y(q)+C\). That resolves the specific constant-offset problem in R2.

They remain sensitive to \(y(q)\mapsto y(q)+C_2q^2\).

I independently reversed the archived quadratic contact subtraction using `c2_cont = -5.1586651759835584`.

| Scalar diagnostic | Archived convention | Quadratic subtraction reversed |
|---|---:|---:|
| \(m_b^2\) | 0.00016819000948786433 | 0.00016813272388563506 |
| `q4_diff_rel_err` | 0.005704173020634153 | 0.005489913184545172 |
| Rank-1 q1/q3 | 0.9969833059806463 | 0.9972790238059163 |
| Rank-1 q2/q4 | 0.9992567581578103 | 0.9999732597386377 |

The implemented subtraction has an analytical justification. The appropriate description is **constant-contact invariant with the prescribed quadratic contact subtraction**.

#### R3-L4 — Raw Einstein accuracy comment overstates the demonstrated bound

**P56:1523–1524, 2493–2514. JSON:1481–1483.**

The comment claims operator-normalized accuracy below `1e-6` for the raw five-equation checks.

The actual archived maxima are:

- Second-order diagonal equations — `3.288485798870649e-07`.
- Eww — `0.0005246735094548674`.
- Independent Exw FD2 — `0.00014234524186214142`.

The implemented gate uses separate thresholds correctly. The comment should identify which equations attain the tighter bound.

## 3. Independent verification summary

### 3.1 Exhaustive validator sweep

All tests used independent canonical digest reconstruction where applicable.

| Mutation | Attempts | Accepted |
|---|---:|---:|
| Delete individual dictionary key | 1,377 | 0 |
| Numeric → `False` | 1,201 | 0 |
| Numeric → `True` | 1,201 | 0 |
| Boolean → integer `1` | 31 | 0 |
| Boolean polarity reversal | 31 | 0 |
| Empty string | 84 | 0 |
| Unpaired Unicode surrogate | 84 | 0 |
| Arbitrary replacement string | 84 | 0 |
| Stray `runtime_s` in every nondesignated dictionary | 101 | 0 |
| Corrupt individual P56A predicate | 46 | 0 |
| Zero individual Einstein operator/source normalization | 32 | 0 |
| Perturb individual key diagnostic by 1% | 28 | 0 |
| Numeric → `-999` | 1,201 | **70** |
| Numeric → `1e20` | 1,201 | **105** |

**Uncaught validator exceptions in the exhaustive sweep — 0.**

The final two rows are exploratory domain probes. Some accepted substitutions affect unconstrained signed measurements or designated runtimes. The counts therefore exceed the number of independently established defects.

Additional targeted checks rejected:

- Original duplicated K1 grid and negative residual.
- Inconsistent Dirac mass and `G4_unfitted`.
- All three individual Window B ordinate perturbations and a degenerate Window B grid.
- Contradictory `live_qmax50` and analytical Yukawa tails.
- Final-radius `ht_pk` perturbations of 10% and \(10^{-9}\) relatively.
- Both incorrect K5 gamma values.
- Incorrect Python, NumPy, SciPy and SymPy versions.

The ordinary failed-run CLI behavior is correct.

| Preparation | Exit |
|---|---:|
| Genuine archive | 0 |
| Duplicate JSON key | 1 |
| Consistently re-signed failed conservation gate | 1 |
| Same failed run with `--allow-failed-run` | 0 |
| Malformed JSON with `--allow-failed-run` | 1 |

### 3.2 Matched-width contour and Filon inversion

**P56:1844–2058.**

At \(\theta=\pi/6\),

\[
\operatorname{Re}(q^2)=s^2\cos(\pi/3)=s^2/2>0.
\]

The Gaussian converges on this contour. The implementation includes the correct \(e^{2i\theta}\) Jacobian, matching Gaussian width, consistent massless and massive restorations, and the four integration-by-parts terms for the cubic spline.

I reconstructed the following maxima over all nine radii.

| Source | Matched \(\lvert\Delta\gamma\rvert\) | Matched relative \(\Phi\) |
|---|---:|---:|
| WarpPeak | 8.274480418624108e-07 | 2.605077651105527e-08 |
| Scalar | 6.845428474977489e-05 | 4.938439684443675e-05 |
| Dirac | 3.534407935812389e-05 | 1.9827891984963202e-05 |

Both overall maxima reproduce exactly and satisfy the `2e-4` gate.

The independently calculated Gaussian Yukawa shifts,

\[
\exp(m_b^2r_s^2/4)-1,
\]

are:

- Scalar — `0.0001543461161801189`.
- Dirac — `0.00015750044817390205`.

The finite-width comparison and the matched-width quadrature comparison are now correctly separated. Their agreement remains conditional on the shared numerical Green's function and analytical restorations.

### 3.3 Breathing resonance

For \(x_i=q_i^2\), define \(a=(y_1-y_2)/(x_2-x_1)\) and \(b=(y_2-y_3)/(x_3-x_2)\). An independent reconstruction gives

\[
m_b^2=\frac{bx_3-ax_1}{a-b}.
\]

All three fitted masses and the alternate Dirac window reproduce to floating-point precision.

| Diagnostic | Verified archived value |
|---|---:|
| Dirac \(m_b^2\) | 0.00017162699492955676 |
| Scalar \(m_b^2\) | 0.00016819000948786433 |
| Cross \(m_b^2\) | 0.0001716166326796102 |
| Window B \(m_b^2\) | 0.00017162675613753854 |
| Window sensitivity | 1.3913430012614233e-06 |
| Dirac W02 relative difference | 9.397922031301353e-06 |
| Rank-1 q1/q3 | 0.9969833059806463 |
| Rank-1 q2/q4 | 0.9992567581578103 |
| Free-mass residue rank-1 | 1.030190471386579 |

The two difference ratios use disjoint sample pairs. The shared-mass scalar and cross-channel fits use q1/q3 and independently predict q2/q4.

| Shared-mass prediction | Difference-normalized error |
|---|---:|
| Scalar q2 | 0.001695980435403578 |
| Scalar q4 | 0.0009832568127812278 |
| Cross q2 | 5.02413868317558e-06 |
| Cross q4 | 3.5155394464004672e-06 |

The archived contact sum also reproduces exactly:

\[
0.040335669585451484+6.138228935660507
=6.178564605245959.
\]

The resonance evidence supports a Euclidean Yukawa scale. [Stage C2 W02](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json#L140-L149) retains its finite-Dirichlet-domain qualification. Infinite-domain pole isolation remains open.

### 3.4 Screening convergence and logarithmic benchmarks

**P56:2184–2191, 2262–2336.**

All nine analytic Dirac uniform-sphere force ratios agree with the independently evaluated hyperbolic-function expression to a maximum relative difference of `1.9984014443252818e-15`.

At \(mR=50,\ md=0,\ q_{\max}=50\):

| Grid | Live screening ratio |
|---|---:|
| 361 | 2861596.724421362 |
| 541 | 2861659.388983228 |
| 721 | 2861669.927792149 |

The difference ratio is `5.946076291305604`. Accounting for unequal refinement factors,

\[
\frac{1.5^p-1}{1-0.75^p}=5.946076291305604
\]

gives \(p\approx4.001455274012274\).

The corresponding apparent orders for gamma and proper thickness are approximately `2.170999508382886` and `2.158334692956272`.

The screening result establishes convergence evidence at this particular geometry. The residual analytic Yukawa tail `0.0001668693831074467` remains larger than the live-versus-T5 discrepancy `0.00013094879745042452`.

The illustrative logarithmic benchmarks reproduce independently.

| Regime | Dirac log10 gap | Dirac log10 orbit |
|---|---:|---:|
| GUT | -1.627107238030183e+23 | -2.9928656450814246e+33 |
| Submillimeter | -32.51287162493906 | -668325287660.3887 |

Neither illustrative benchmark dictionary contains literal floating-point zero.

### 3.5 Momentum-space observables and scalar sign

Using the archived overlap amplitudes,

\[
\gamma=\frac{p}{a}-1,\qquad
S/D=\frac{a}{p}-\frac23.
\]

| Preparation | Gamma | S/D |
|---|---:|---:|
| IR physical photon, \(q/k_{\rm eff}=10^{-4}\) | 0.9999999498910492 | -0.1666666541394286 |
| UV physical photon, \(q/k_{\rm eff}=200\) | 0.30772979783187693 | 0.09801729301516438 |
| UV coincident matter, \(q/k_{\rm eff}=200\) | 0.5028037846184665 | -0.0012438015959075344 |

The near-\(1/2\) UV result is correctly qualified as coincident-profile behavior.

The T1 identity gives \((\delta E_\sigma-J_\sigma)s_0'=0\) on the Einstein equations, confirming the corrected positive scalar-source sign.

### 3.6 Determinism, guard receipts and code hygiene

| Check | Run A | Run B |
|---|---:|---:|
| Guard / child exit | 0 / 0 | 0 / 0 |
| `limitsVerified` | true | true |
| `stderrBytes` | 0 | 0 |
| Memory cap, bytes | 17179869184 | 17179869184 |
| Observed peak, bytes | 170995712 | 174088192 |
| Swap cap / observed swap | 0 / 0 | 0 / 0 |
| Resource samples | 28 | 28 |
| Runtime deadline | Infinity | Infinity |
| Regenerated stdout byte-exact | Yes | Yes |

**Determinism passes.** Raw JSON differs only at the three designated runtime fields. Raw stdout differs only at the runtime line. Every other byte agrees. Both regenerated stdout archives match their corresponding guard logs exactly.

Independent digest reconstruction produced identical results for both runs.

**Payload SHA-256**

```text
d793e7b09fa21aceb21f77ac984e38afabbd53161e7b7a18d41b818238704e22
```

**Envelope digest**

```text
11d80394f982dbe1e9f4953273c85c8d027c4e309e92a09a6454bb4058626f43
```

**Audited script SHA-256**

```text
7096e784b3aca3630e5ad0ea3dc1cd0b3510b43b0bc8df4bd7cd34fb709dadb7
```

AST inspection found zero assertions and zero RNG imports or calls.

### 3.7 Upstream pins

All three dependencies agree byte-for-byte across the working tree, Git index, HEAD and their specified commits.

| Dependency | Commit | SHA-256 prefix | Result |
|---|---|---|---|
| [Probe 54 script](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py) | `6d8a2d011` | `57dab23c58eda121` | Exact |
| [Probe 54 JSON](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json) | `6d8a2d011` | `7f205fe697b02fcf` | Exact |
| [Stage C2 JSON](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json) | `d459bf9c5` | `4b49ff9425d7b34e` | Exact |

The Probe 54 canonical payload digest also recomputes exactly. The archived Probe 56 script and outputs remain untracked.

---

## Final disposition

**Retain the archived result as conditional static M-G3 evidence. Withhold overall clearance.**

The principal physical result remains supported:

\[
\boxed{\gamma_{\rm IR}=0.9999999498910492,\qquad
S/D=-0.1666666541394286.}
\]

The major Round 2 improvements are genuine. In particular, the matched-width inversion, screening refinement, momentum-observable distinction and logarithmic benchmarks survive independent examination.

The remaining clearance blocker is evidence integrity. R3-H1, R3-M1 and R3-M2 demonstrate reproducible acceptance of physically contradictory records.

E01, S02, S03, S04 and E06-2 remain open. The calculation supplies conditional static exchange evidence without independently deriving dynamical two-body Newtonian free fall.