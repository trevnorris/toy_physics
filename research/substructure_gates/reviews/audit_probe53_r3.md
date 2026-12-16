# Probe 53 v5 — Independent Round 3 audit

**Verdict: NOT CLEAR**

**Counts: 1C / 3H / 5M / 1L**

**Scope:** The archived numerical results support a regulated, finite-graph weak-field response, constituent-level spin-link covariance, matched-step optical propagation and a discriminating density-only reciprocal feedback experiment. The overall `SCOPED_TRACK1_PASS_WEAK_FIELD` certification remains unsupported because the validator can certify contradictory evidence that changes a physical gate.

The microscopic origin of the prescribed material laws, continuum equivalence, complete matter–metric stationarity, Lorentzian graph dynamics, strong-field saturation and live \(4+1\)-dimensional draining-mouth free fall remain open.

**The original archived artifacts pass integrity verification.** I found no evidence of tampering with the saved results. The certification findings concern additional, deliberately mutated artifacts that the validator accepts.

All checks were read-only, under `python3 -IB -W error`, using exclusively the five authorized files and the probe's existing numerical dependencies. No repository files were modified.

---

## 1. R2 disposition

References below use **S** for the Python implementation, **J** for the Probe 53 JSON, **O** for archived stdout and **U** for the upstream Probe 52 JSON.

| Finding | Disposition | Independent evidence |
|---|---|---|
| R2-C1 | **PARTIALLY CLOSED** | All original A/B/C attacks rejected with replay. Unchecked `gamma_at_origin` and replay tolerances still admit contradictory PDE evidence. S2147–2166, 2647–2667. |
| R2-H1 | **CLOSED** | Approximately fixed-density transverse comparisons and fixed-box \(N=416\) survival verified. TrLog suppression factors 8.359369 and 7.691363. Closure applies to the tested comparisons. |
| R2-H2 | **PARTIALLY CLOSED** | G2a/G2b separated and both regulators checked. D3 clock discrepancies remain −2.511871 and −3.789665 SE. S2979–2992. |
| R2-H3 | **CLOSED** | Live versus frozen separation difference `0.14081520756111576`. Stress omission and Fourier convention explicitly documented. Closure applies to the density-only approximation. |
| R2-H4 | **PARTIALLY CLOSED** | Original spoofing attacks substantially blocked. New sign, metadata, pairing and symbolic bypasses succeed. |
| R2-H5 | **PARTIALLY CLOSED** | Adverse scaling, determinant, spin, crystal and selected G6 outcomes correctly adjudicated. A coherent repulsive D5 experiment is still classified as invalid evidence. |
| R2-M1 | **PARTIALLY CLOSED** | Genuine constituent reassembly and actual negative-\(\xi\) transport verified. The witness assumes the half-link transformation law instead of deriving it from rotated connection inputs. |
| R2-M2 | **PARTIALLY CLOSED** | Factorial switches, paired comparisons and archived shear arrays verified. The matrix overstates the optical coverage and factorial separation. |
| R2-M3 | **CLOSED** | All 20 optical preparations independently reproduced using direct real-space evolution. Matched step counts verified. |
| R2-M4 | **PARTIALLY CLOSED** | Centered link energy and timestep refinement verified. Both metric passes still use half-step momentum. |
| R2-M5 | **OPEN** | Both validators raise `TypeError`, `RuntimeWarning` and overflow exceptions on constructed inputs under `-W error`. |
| R2-L1 | **PARTIALLY CLOSED** | Nested runtime hashing and default stdout replay corrected. Unbound worker/runtime metadata and a validated stdout crash remain. |

**Disposition total — 3 closed, 8 partially closed, 1 open.**

---

## 2. Critical findings

### R3-C1 — A negative induced coefficient can still receive a passing G2a verdict

**References:** S1244–1279, 2147–2166, 2421–2434, 2485–2508, 2962–2977. J16736–16758.

The ordinary R2 negative-\(M_{\rm ind}\) attack is correctly handled. Negating the \(q_2\) raw Hessians and consistently reconstructing the summaries produces valid evidence with `G2a=False`.

However, the new positivity condition is vulnerable to the absolute comparison tolerance.

#### Executed reproducer

For both regulators:

1. Multiply every \(q_2\) `Hq_seeds` array for scalar, Dirac and balanced species by \(-10^{-7}\).
2. Reconstruct every affected raw and subtracted summary and paired comparison.
3. Change only the paired `ctrl_M_ind` to its absolute value and update `delta_M_ind` accordingly.
4. Regenerate the digests and invoke both public validators with replay enabled.

| Regulator | Reconstructed raw \(M_{\rm ind}\) | Submitted paired \(M_{\rm ind}\) |
|---|---:|---:|
| TrLog | −1.051203702346817e−9 | +1.051203702346817e−9 |
| SmoothK0 | −1.302583020563638e−10 | +1.302583020563638e−10 |

**Observed result**

```text
validate_envelope(..., replay_pdes=True) = (True, [])
track1_rule1_weak_field_passed = True
```

The internally consistent negative version instead produced `G2a=False` and `UNSUPPORTED`.

The mechanism is the comparison at S2164, which permits an absolute discrepancy of \(10^{-8}\) for these paired quantities. G2a subsequently adjudicates the submitted value.

This is a demonstrated false-positive mechanism certification.

**Required correction:** Evaluate every physical gate using independently reconstructed quantities. Require sign consistency and use numerical tolerances appropriate to the scale and gate threshold.

---

## 3. High findings

### R3-H1 — Full replay still permits contradictory PDE measurements and gate changes

**References:** S1435–1467, 2147–2166, 2647–2667, 3055–3059, 3094–3097. J17163.

The original attacks were all rejected.

| Replay attack | Observed result |
|---|---|
| A — Relabeled coarse 1D refinement | Rejected, `z_end` mismatch |
| A — Relabeled off-axis optical refinement | Rejected, `y_start` mismatch |
| A — Relabeled central refinement | Rejected, `x_travel` mismatch |
| B — Central flat travel of 100 | Rejected |
| B — D5 acceleration, shift and endpoint spoof | Rejected |
| B — D5 graph optical displacement spoof | Rejected |
| C — Unequal-mass preparation spoof | Rejected |
| C — Live and frozen endpoint displacement | Rejected |

Three new attacks succeeded.

| Rehashed mutation | Envelope | Physical result |
|---|---|---|
| D5 Bloch `gamma_at_origin = -1000` | Valid | Rule1 passes |
| Flat Bloch `spectral_backward_branch_frac = 1e-10` | Valid | G5a fails |
| Frozen `max_dU_from_t0 = 1e-12` | Valid | G5b fails |

The actual D5 origin ratio is `0.49256377054124334`. Its archived summary is never checked against \(V(0)/U(0)\).

The generic replay tolerance is \(10^{-9}\), while the spectral gate uses \(10^{-12}\), and the frozen gate requires exact zero. Consequently, replay accepts fabricated measurements on opposite sides of the adjudication boundary.

**Required correction:** Reconstruct origin summaries and evaluate gates from replayed measurements. Check exact structural zeros directly.

### R3-H2 — Symbolic and graph evidence remains incompletely bound

**References:** S2206–2225, 2261–2262, 2336–2356, 2382–2386, 2468–2508, 2510–2541.

The canonical T1 expression, negative graph parameters, reversed seed IDs, copied TrLog spin control, corrupted shear mean, reversed scalar shear array and rewritten open seams were all rejected.

The following additional attacks passed with replay enabled and retained the overall Rule1 pass.

| Mutation | Defect |
|---|---|
| Set T1 aggregate `passed=False`, retain `passed_count=6` | Aggregate Boolean is type-checked without reconciliation. |
| Set principal D4 `mean_deg=1e9` | Only a lower bound is enforced. |
| Set crystal `L=-5.4`, `ell=False`, `r_W={}`, `m0=-4` | Crystal preparation metadata is unchecked. |
| Copy \(\xi=0\) SmoothK0 evidence into \(\xi=-1\), reconstruct pairing | Pairwise distinctness checks cover TrLog only. |
| Reverse actual `Hq_seeds` rows for matched controls while retaining ordered IDs and reconstructing summaries | Numerical arrays are not bound to their asserted seed identities. |
| Set D4 `edge01_U_j_to_i_err=10` | Accepted despite the reported 20-edge maximum remaining \(5.85\times10^{-6}\). |

The degree attack is physically impossible for the implemented kernel. Each off-diagonal weight is at most one, so the mean weighted degree cannot exceed \(N-1\).

The mutable `closure_note` and `epistemic_note` also accepted claims that the complete stress law or microscopic ceiling had been derived.

**Required correction:** Bind preparation metadata, cross-field inequalities, species-level baselines and per-regulator pairing. Authenticate primitive measurements against an independently trusted production record where provenance is required.

### R3-H3 — Epistemic separation remains incomplete

**References:** S2711–2721, 2859–2890, 2908–2909, 3100–3107, 3132–3135, 3155–3195, 3200–3215.

The following adverse outcomes behaved correctly.

| Mutation | Evidence valid | Result |
|---|---|---|
| Coherently break D4 Bloch scaling | True | G1 false |
| D3 reconstructed determinant `0.009983604206834341` | True | G2a and G2b false |
| D4 RK4 intertwining error `0.02` | True | G4 false |
| Equal balanced crystal polarizations | True | G4 false |
| Negative matched \(q_2\) coefficients | True | G2a false |
| G6 local-speed error with corresponding maximum updated | True | G6 false, Rule1 passes |
| G6 weak-field slope set to zero | True | G6 false, Rule1 passes |

#### Coherent adverse D5 experiment

I negated all D5 continuum Hessians, updated the dependent quantities, reconstructed the induced potentials and reran the affected stationary and central PDEs.

The resulting measurements were:

| Quantity | Value |
|---|---:|
| 1D measured acceleration | +0.0026217416735204815 |
| Predicted acceleration | +0.0026568928653043096 |
| Acceleration ratio | 0.9867698121204439 |
| Central mean \(U\) | −0.007354519491085614 |
| Central delay ratio | 1.496040463860391 |

The repulsive experiment is mathematically consistent. Both validators rejected it because S2714 requires positive central `mean_U`.

The derived row simultaneously reported `INVALID` and the explanatory note *“One or more derived Track-1 weak-field gates failed under valid evidence”*.

Other residual problems:

- `execution_valid`, `evidence_valid` and `run_valid` remain identical assignments.
- A coherently changed prescribed G6 clock and coordinate speed invalidates the entire experiment, including Rule1. The G6 slope itself is never independently reconstructed.
- Several control gates report `True` whenever elimination fails, even when the verdict is merely `UNRESOLVED`.

A prescribed arithmetic identity may legitimately be checked for internal integrity. Its failure should have a separately scoped consequence if G6 is genuinely independent of Rule1.

---

## 4. Medium findings

### R3-M1 — Statistical compatibility does not establish the full EH Hessian

**References:** S1154–1186, 2965–2992. J1390, 2106.

The clock-curvature discrepancy remains unchanged.

| D3 regulator | \(H_{\phi\phi}\) | SE | Standardized discrepancy |
|---|---:|---:|---:|
| TrLog | −0.0010899636154480309 | 0.0004339249356642643 | −2.511871353462286 |
| SmoothK0 | −0.00019035904751910256 | 0.00005023109883260048 | −3.7896652062796936 |

The corresponding normalized magnitudes are `0.2280064751547761` and `0.24723742927578043`. Both pass the `0.30` window.

The new G2b label appropriately limits the claimed result to finite-\(N\) compatibility. Nevertheless, its uncertainty criterion continues to favor imprecise estimates. The two regulators also share realizations.

The \(q_2\) softening gate uses a point-estimate inequality despite paired differences of only approximately 1.39 and 1.88 SE.

**Assessment:** Attractive-sign evidence survives. Statistical equivalence of the full microscopic Hessian remains open.

### R3-M2 — Constituent covariance is demonstrated at the link level only

**References:** S788–818, 919–985, 987–1047.

The R2 assembled-block tautology has been removed. The code independently rotates the two half-links and midpoint Clifford tangent before rebuilding the kinetic and Wilson blocks.

I independently rotated the tangent components through the vector representation of Spin(D), reconstructed the blocks and verified the following.

| D | Independent covariance residual | Residual with midpoint rotation deliberately omitted |
|---|---:|---:|
| 3 | 8.88e−16 | 0.726595 |
| 4 | 1.33e−15 | 1.455724 |
| 5 | 1.80e−15 | 1.560741 |

This is a genuine assembly test.

However, S967–969 **assigns** the required transformation law to the already-computed half-links. The underlying connection quadrature is never rerun in a locally rotated frame.

An independent continuously rotated connection RK4 integration satisfied the expected transformation law within \(4.56\times10^{-15}\). A separate noncommuting pure-gauge example illustrates the limitation of the builder approximation. For two successive generator increments \(0.2A,0.2B\) within one half-link, replacing their ordered product by the exponential of their sum produced elementwise errors of approximately `0.03947` in all three dimensions.

This does not invalidate the measured transport on the prescribed paths. It limits the general covariance claim.

### R3-M3 — The factorial verdict overstates its experimental coverage

**References:** S1320–1329, 1352–1374, 1976–1986, 2994–3009, 3173–3177. J18244. O20.

The independent switches are implemented correctly. The fully matched first-eight-seed TrLog comparison gives:

| `remap_z` | `use_c0` | \(\gamma\) | Jackknife SE |
|---|---|---:|---:|
| True | True | 1.129524534 | 0.576653803 |
| True | False | 0.360252664 | 0.005943770 |
| False | True | 0.308974831 | 0.004578579 |
| False | False | 0.424674440 | 0.022909132 |

The paired changes from the principal preparation are:

- `(True, False)` — \(-0.769271870\pm0.574169625\).
- `(False, True)` — \(-0.820549703\pm0.580426946\).

Both off-diagonal controls strongly disagree with the fixed theoretical target. Their separation from the noisy paired principal estimate is substantially less precise.

More importantly, J18244 attributes a stripe response of approximately 1.41 to disabling either switch or both. Only the `(False, False)` optical experiment exists. Its measured displacement ratio is `1.4071768564323546`.

The other two optical responses were never measured.

### R3-M4 — The two-pass source update remains temporally staggered

**References:** S1744–1757, 1809–1830, 1861–1864. J17880–18080.

Centering the link energy corrects the principal artificial reflection asymmetry.

Both constraint iterations at S1816 nevertheless use \(P_{n+1/2}\). The synchronized momentum is obtained only afterward.

| Preparation | Maximum sampled synchronized field residual |
|---|---:|
| Equal mass, 1600 steps | 7.35938498350186e−7 |
| Equal mass, 3200 steps | 2.725677973811069e−7 |
| Unequal mass | 1.9746161794287342e−6 |
| Discriminating live case | 4.371923598520122e−6 |

The independent recurrence reproduced these residuals.

The acceleration refinement difference of `6.279409510224002e-05` supports numerical stability at the tested resolution. It does not establish exact synchronized stationarity or a variational integrator.

The centered gradient-energy allocation also differs slightly from the exact nodal metric derivative when neighboring speeds differ. The archived stress ratio is therefore a useful approximation diagnostic.

### R3-M5 — Both public validators still raise uncaught exceptions

**References:** S1120–1186, 1255–1269, 2505–2508, 2640–2703, 2837–2841, 2979–2992.

A suite of 196 ordinary field mutations covering malformed types, missing keys, Boolean substitutions, oversized integers, \(10^{308}\), NaN, infinity and zero values produced no uncaught exceptions. Deep nesting and the original Unicode-digit attacks were also rejected.

Targeted coherent inputs exposed the following failures in **both** validators.

| Reproducer | Escaping exception |
|---|---|
| Set all D3 TrLog mixed seed components to zero, reconstruct summaries | `TypeError: bad operand type for abs(): 'NoneType'` |
| Set every matched \(\xi=0\) TrLog spatial seed component to zero, reconstruct summaries | `TypeError: unsupported operand type(s) for -: 'NoneType' and 'float'` |
| Leave only one nonzero spatial component in that control | `RuntimeWarning: divide by zero encountered in scalar divide` |
| Scale all D4 common-box Hessians and corresponding stiffnesses and induced coefficients by \(10^{-5}\), preserve the existing PDE evidence | `RuntimeWarning: overflow encountered in exp` |

The last case demonstrates that replay can enter an unstable numerical preparation before returning structured invalidity.

The grammar rejects `error::a..b` and `error::::²`, but accepts `error::NonExistentWarning` and an excessively large warning line number.

**Required correction:** Check all full-sample and delete-one denominators, handle undefined statistics explicitly, establish replay-domain admissibility and convert numerical failures into structured validation errors.

---

## 5. Low finding

### R3-L1 — Provenance and stdout integrity remain incomplete

**References:** S174–198, 3223–3241, 3308–3310, 3360–3366, 3443–3446.

Both principal R2-L1 corrections work.

- Inserting `P53B3.runtime_s={"nested":5}` changed the payload digest to `3e0f1ab6bc4c24710eb343df9a5ae2243a36c067a1ff4e7b4e7b180b974c97fe`.
- Default `format_stdout(payload)` invokes replay and printed `Overall ENV_VALID: False` for a spoofed reciprocal endpoint.
- Removing the equal-mass expected acceleration ratio is rejected.

Remaining defects:

1. Changing top-level `runtime_s` to `1` and `n_workers_used` to `9999` retained both hashes and passed validation. The producer caps workers at eight.
2. Setting the principal D4 uniform mixed response to zero and consistently rebuilding its shared baselines and summaries passed envelope validation. `format_stdout` subsequently raised `ZeroDivisionError` at S3365.

The header's *“total crash-proof validation”* claim should be withdrawn pending correction.

---

## 6. Independent scientific verification

### Artifact integrity

All canonical digests and the live upstream pin match.

| Artifact | Independently calculated SHA-256 |
|---|---|
| R2 audit | `a808c31795c5e6f38b1eb2aa71df47cba14c81c99f0661da90d41f3c794ff4f3` |
| Probe 53 script | `476dce49db4b48f713cc0c728139229054942936c047db8267314f74abf4f85d` |
| Probe 53 JSON | `4b72250bd77ccb0e3549fa31381658dd699a03452f32c2da27c8d4d2cb07d6e7` |
| Probe 53 stdout | `d2285c10ecda56521d99c3c5118535092e869243e2700786df44344c84e4f890` |
| Probe 53 payload | `991585ea6c183dab9303c10607effe0453f6035663a487f74f41c28c157ee445` |
| Probe 53 envelope | `4ea4795d3fca7a7ed6fb95179fe6fe4944b7b9e5babeee35580a7749d5802654` |
| Probe 52 JSON | `c1a8947e2a4ca58dfcb27efbf182242e03a0bdbe5d928fa003cf651e3f2b7364` |
| Probe 52 payload | `9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa` |

The upstream references at U465–467 agree exactly with J15–22:

- \(M_+=0.013955134294380604\).
- \(M_\times=0.013752620902561173\).

Original default envelope validation returned `(True, [])`. Regenerated stdout matched the archived file byte for byte.

### Symbolic and continuum response

**References:** S294–639. J23–809.

Independent algebra gives the cosine-amplitude EH Hessian

\[
H=-\frac{(d-1)M_Dq^2}{2}
\begin{pmatrix}
0&1\\
1&d-2
\end{pmatrix}.
\]

The T1, conjugation, restricted geodesic expansion, conditional zero-stress law, linear angular selection rule and Schur-complement formulas agree with the specified assumptions.

Independent Bessel integral discrepancies were below \(4.70\times10^{-14}\). Independent 60-term coordinate-map inversion checks on 1,001 points per preparation gave maximum residual \(6.18\times10^{-16}\).

I also calculated the infinitesimal continuum spectral Hessian using divided differences of the regulated trace, retaining the production Fourier basis and quadrature.

| Mode | D4 archived | D4 independent | D5 archived | D5 independent |
|---:|---:|---:|---:|---:|
| 1 | 0.975083 | 0.975001 | 0.494145 | 0.493984 |
| 2 | 0.925864 | 0.925793 | 0.485693 | 0.485551 |
| 3 | 0.869307 | 0.869242 | 0.473522 | 0.473388 |
| 4 | 0.818875 | 0.818813 | 0.460630 | 0.460502 |
| 5 | 0.777717 | 0.777655 | 0.448514 | 0.448391 |

The differences are consistent with the archived finite-amplitude stencil. The independent \(L=8,12,16\) results reproduce the reported scaling trend.

### Reverse Spin(D) transport

**References:** S919–1064. J811–857.

I used independent 48-point quadrature and 1,024-step reverse RK4 integration on all 20 specified edges per dimension, comparing the actual builder outputs at all three \(\xi\) values.

| D | Maximum \(\xi=+1\) error | Actual \(\xi=-1\) | Actual \(\xi=0\) |
|---|---:|---:|---:|
| 3 | 6.302526e−6 | 0.084565587 | 0.041127462 |
| 4 | 5.846966e−6 | 0.086577705 | 0.043142522 |
| 5 | 7.306564e−6 | 0.081209706 | 0.040604928 |

Independent vector–spinor RK4 intertwining residuals were below \(2.74\times10^{-15}\).

The actual zero-connection builder produced identity links exactly. The negative-sign control is correctly distinguished from the adjoint proxy used in R2.

### Finite-graph reconstruction

**References:** S1120–1425. J858–16895.

I independently reconstructed all **252 Hessian summaries** across 14 preparations, two regulators, three species and three estimators.

| Verification | Maximum absolute discrepancy |
|---|---:|
| Complete Hessian summary reconstruction | 1.1368683772161603e−13 |
| Seed-level species additivity | 5.204170427930421e−14 |
| Sixteen paired regulator/control summaries | 6.661338147750939e−16 |
| Independently reconstructed weighted degrees | 8.881784197001252e−16 |
| Independent crystal/RGG log-determinant shear | 5.43835809718729e−12 |

The graph spectral ensemble itself was not relaunched. Its archived seed-level arithmetic is independently verified.

#### Fixed-density and higher-density results

| Preparation | Actual density | TrLog \(K_{\rm eff}\) | SmoothK0 \(K_{\rm eff}\) |
|---|---:|---:|---:|
| D4 small, \(N=194\) | 0.316308749 | −0.00131133 | −0.000276807 |
| D4 principal, \(N=320\) | 0.316087594 | +0.01190930 | +0.001531868 |
| D4 dense, \(N=416\) | 0.410913872 | +0.00969278 | +0.001205165 |
| D5 small, \(N=149\) | 0.111653389 | −0.00640124 | −0.000823334 |
| D5 principal, \(N=320\) | 0.111670556 | +0.00257865 | +0.000258466 |

The density matches are approximate because \(N\) is integral.

| Dimension | TrLog \(\lvert H_{\phi\psi}(0)\rvert\) drop | SmoothK0 drop |
|---|---:|---:|
| D4 | 8.359369× | 9.938076× |
| D5 | 7.691363× | 6.348824× |

This substantially resolves the R2 density confound. The small-box sign reversal survives both regulators, particularly clearly in D5. The two-volume comparison establishes strong transverse-size sensitivity. A continuum extrapolation remains unavailable.

The D4 higher-density preparation retains attractive signs and gives

\[
\gamma_{\rm TrLog}=0.880377477\pm0.138560688,
\qquad
\gamma_{\rm K0}=0.847380392\pm0.123566076.
\]

#### Paired eight-seed controls

| Control | TrLog \(\Delta\gamma\) ± paired SE | SmoothK0 \(\Delta\gamma\) ± paired SE |
|---|---:|---:|
| \(\xi=0\) | +0.057403 ± 0.090585 | +0.123950 ± 0.135889 |
| \(\xi=-1\) | +0.242166 ± 0.451032 | +0.509366 ± 0.760443 |
| \(q_2\) | +0.029456 ± 0.499941 | +0.057956 ± 0.352031 |
| \(r_W=0.5\) | −0.005668 ± 0.027340 | +0.021079 ± 0.108572 |
| \(\epsilon=0.02\) | +0.003414 ± 0.007461 | +0.003724 ± 0.003744 |

The paired induced-coefficient changes for \(q_2\) are

- TrLog — `−0.0036683597105824496 ± 0.002636677173243064`.
- SmoothK0 — `−0.0005427350747063521 ± 0.00028855201323337005`.

The stencil result is encouraging. The scalar ratios alone provide weak discrimination of the spin controls. Their stronger rejection comes from reverse transport.

#### Balanced static shear

| Preparation | Plus | Cross |
|---|---:|---:|
| Crystal scalar | −0.059685884 | +0.012672404 |
| Crystal Dirac | −0.043572149 | +0.023964954 |
| Crystal balanced | −0.103258033 | +0.036637358 |
| RGG balanced mean | +0.000246343 | +0.000210860 |
| RGG balanced SE | 0.000534763 | 0.000508359 |

The paired RGG polarization difference is `0.000035483207365188604 ± 0.0007787767211094409`.

The tested crystal anisotropy is genuine. These two RGG polarizations provide limited evidence about full tensor isotropy.

### Stationary wave propagation and optics

**References:** S1435–1703, 1919–2059. J16897–17879.

I independently solved the modal systems, propagated the 1D packets through a position recurrence and propagated all 20 optical preparations through direct real-space Verlet evolution.

| Quantity | Maximum absolute discrepancy |
|---|---:|
| Modal source and potential reconstruction | 9.540979117872439e−18 |
| 1D fitted acceleration | 1.44e−14 |
| 1D endpoint | 8.88e−15 |
| Optical longitudinal travel | 5.33e−15 |
| Optical transverse displacement | 2.66e−15 |
| Optical energy drift | 5.26e−16 |
| Spectral backward fraction | 4.29e−19 |

The matching step counts are 170 and 212 for the Bloch grids, 150 for D4 RGG and 168 for D5 RGG.

The main flat spectral backward fraction independently evaluates to `6.1508276599104225e-18`, compared with archived `6.150827551552577e-18`. Nearly all of this residual arises from the nondirectional zero/Nyquist longitudinal modes.

The central ratios reproduce:

- D4 — `1.9598464212356523`.
- D5 — `1.488140931693468`.
- Imposed \(V=0\) — `0.9976491302365245`.

The refined central change is `0.005563168184121059`.

The spectral interpretation is cleanest for the flat reference. In a variable-speed stripe, the decomposition uses an impact-point reference speed.

### Reciprocal live and frozen dynamics

**References:** S1706–1865, 2004–2012. J17880–18080.

I independently implemented a two-component canonical recurrence with complex Fourier projection, centered gradient deposition and an independent quadratic acceleration estimator.

| Preparation | Independent \(a_1\) | Independent \(a_2\) | Archived force-balance error |
|---|---:|---:|---:|
| Equal mass | +0.002444975 | −0.002444975 | 2.921744e−13 |
| Equal mass refined | +0.002444821 | −0.002444821 | 1.798000e−13 |
| Unequal mass | +0.003703136 | −0.002413299 | 0.011359585 |
| Raw D4 graph | +0.011120256 | −0.011120256 | 3.909612e−10 |
| Wrong sign | −0.002587404 | +0.002587404 | 1.487057e−13 |
| Discriminating live | +0.011608510 | −0.011608510 | 1.403962e−9 |
| Discriminating frozen | +0.009176230 | −0.009176230 | 1.646931e−9 |

Maximum acceleration discrepancy was \(4.38\times10^{-15}\). Maximum sampled canonical charge drift was \(1.12\times10^{-15}\).

| Diagnostic | Archived result |
|---|---:|
| Live approach | 0.6418992428442811 |
| Frozen approach | 0.5626671511651402 |
| Relative difference | 0.14081520756111576 |
| Live maximum field change | 0.01641711695588341 |
| Frozen maximum field change | 0.0 |
| Unequal/equal acceleration ratio | 0.9870444455268448 |

The independent relative separation difference was `0.14081520756110555`.

All seven archived initial stress ratios reproduced within \(2.52\times10^{-17}\). They range from `0.0014491669814940711` to `0.0034016698149262684`.

This is substantive progress toward the Newtonian free-fall question. The evolving energy-density source produces a measurable difference from frozen propagation. The prescribed coupling, stationary response selection and omitted stress source still prevent a derivation of universal free fall.

### G6 prescribed ceiling

All five prescribed curve points independently satisfy their specified formulas. The weak-field slope reproduces exactly as `1.9997500349950887`.

The local-speed identity follows algebraically from the definition of the coordinate speed. The benchmark supplies no independent derivation of microscopic saturation.

---

## 7. Final gate disposition

| Gate | R3 assessment |
|---|---|
| G1 — Regulated continuum Bloch | **SCOPED CLEAR** |
| G2a — Principal raw signs and tested density survival | **SCOPED CLEAR** for the original numerical observations. Certification vulnerable to R3-C1. |
| G2b — Finite-\(N\) dimensional ratios | **SCOPED CLEAR** for the stated numerical windows. Full EH equivalence unresolved. |
| G3 — Density and species controls | **PARTIALLY SUPPORTED** |
| G4 — Spin and shear | **SCOPED CLEAR** for link assembly, tested transport and crystal anisotropy |
| G5a — Stationary propagation | **SCOPED CLEAR** for the specified scalar-wave benchmark |
| G5b — Reciprocal feedback | **SCOPED CLEAR** for the density-only quasistatic recurrence |
| G6 — Prescribed compatibility | **CLEAR** as arithmetic only |
| P53C — Evidence certification | **NOT CLEAR** |

**Recommended disposition:** Retain the archived numerical results and their restricted physical interpretation. Suspend the overall automated weak-field certification until the sign-changing tolerance bypass, remaining replay inconsistencies, adverse-outcome classification and validator exceptions are corrected.

**Repository changes:** None. **Commits:** None.