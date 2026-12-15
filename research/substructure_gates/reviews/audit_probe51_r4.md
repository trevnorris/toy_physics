# Probe 51 — Independent Round 4 audit

**VERDICT: NOT CLEAR**

**Scope:** `probe51_v4`, E06-1 static single-body analytical identities, physical-slab linear gravity, confined electromagnetic fields, nonlinear compact-body preparations, conditional metric-throat obstruction, executable evidence certification, provenance and guarded determinism.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| **1** | **1** | **4** | **3** | **9** |

The frozen numerical results are reproducible, and all 19 original R3 Critical and High mutation tests now prevent an affirmative overall verdict. However, **new adversarial tests still produce `RUN_VALID=True` with mathematically contradictory evidence**, including a finest-grid charged candidate that necessarily breaches its core BI ceiling.

The saved measurements themselves remain useful within the restricted physical scope described below.

## 1. Audit basis and verification limitations

All file references are relative to `research/substructure_gates/`, except guarded logs.

| Reference | Artifact |
|---|---|
| P | [Implementation](research/substructure_gates/utils/probe_3d_stage3_e06_1_live_5d_slab_compact_body.py) |
| J | [Frozen JSON](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json) |
| O | [Frozen stdout](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_stdout.txt) |
| R1 | [Round 1](research/substructure_gates/reviews/audit_probe51_r1.md) |
| R2 | [Round 2](research/substructure_gates/reviews/audit_probe51_r2.md) |
| R3 | [Round 3](research/substructure_gates/reviews/audit_probe51_r3.md) |
| C | [Stage-C v4d](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) |
| A0 | [Stage-C master action](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl) |
| B | [Stage-C numerical model](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl) |

Repository HEAD was `62aab6403164094b23705cdbfb9391ff7680852d`. The Stage-C reference matches the committed artifact at `34084ab5a`.

I loaded the implementation under `python3 -IB -W error`. The actual gate evaluator is named `derive_p51c_matrix`, rather than the requested `build_decision_matrix`.

**Verification limitations**

- No CAS, Newton, BVP or PDE solver jobs were launched. The frozen JSON contains summarized measurements without the underlying solution arrays. Consequently, independent reconstruction of every PDE residual, spline integral and fitted slope from raw fields is impossible from these artifacts.
- The archived v3 results were available, but an exact v3 source snapshot was unavailable. I inspected the v4 implementation and compared its evidence schema and numerical outputs against archived v3. A complete source-level revision diff remains unverified.
- A broad Git status query encountered read-only Git-annex filter errors. Tracking status was established separately with `git ls-files`.

No repository files were created, edited, staged or committed.

## 2. Complete R3 disposition

| R3 finding | Disposition | Independent R4 assessment |
|---|---|---|
| C-R3-1 | **Partially closed — Critical** | All 12 original attacks rejected. New consequential semantic and cross-record false accepts remain. |
| H-R3-1 | **Partially closed — High** | All seven original attacks block certification. Finest-grid checks improved substantially. Coarse residuals can still manufacture apparent convergence. |
| H-R3-2 | **Closed within revised scope** | A genuine sparse uniform-field BVP now supplies the magnetic field. The nonlinear BI pressure calculation is valid for the prescribed isotropic background. |
| M-R3-1 | **Partially closed** | The logarithmic AdS exterior scaling is correct. The reported relative coefficient omits the second exterior. |
| M-R3-2 | **Closed for the tested pair** | Both regulator values independently exceed both engineering ceilings with converged steps and positive NEC measurements. Continuum regulator independence remains unproved. |
| M-R3-3 | **Implementation closed** | Analytic coordinate cutoffs and spline integration remove cell snapping. The energy diagnostic remains resolution-sensitive, explicitly acknowledged in J. |
| M-R3-4 | **Partially closed** | All 18 benchmark values check out. Both slabs have 12 refinement metrics. The stretched-grid domain comparison does not maintain local spacing. |
| M-R3-5 | **Partially closed** | All specifically requested attacks are handled. Other finite extreme inputs still raise exceptions, and near-threshold rounding can produce misleading inequalities. |
| L-R3-1 | **Partially closed** | Most earlier wording corrected. Residual exactness and coverage claims remain. |
| L-R3-2 | **Intentionally deferred** | Both archived JSON files now exist. Git tracking and ledger publication remain pending as requested. |

**Totals — 3 closed within scope, 6 partially closed, 1 intentionally deferred.**

## 3. Remaining and newly discovered findings

### Critical

#### C-R4-1 — Contradictory evidence still receives affirmative certification

**P:3127–3129, 3271–3273, 3308–3318, 4324–4329, 4534–4569, 4683–4701, 4894–4913, 4987–4988, 5038–5049, 5590–5606**

The validator enforces numerous individual ranges and identities, but several defining relationships are missing.

The strongest counterexample concerns the charged 48² candidate at \(c=0.12\).

P:3308–3318 defines

\[
E_{\rm global}=\max_i E_i,\qquad
E_{\rm core}=\max_{i:Z_{4,i}>10^{-4}}E_i.
\]

Consequently,

\[
Z_4(i_{\rm global})>10^{-4}
\quad\Longrightarrow\quad
E_{\rm core}=E_{\rm global}.
\]

The following in-memory mutation violates that implication.

```python
st = B["nonlinear_2d_conformal"][
    "charged_convergence_3grid"
]["grid_48x48"]["steps"][1]

st["em"]["max_E_over_b"] = 0.90
st["em"]["z4_at_max_E_over_b"] = 0.50
```

The unchanged reported core maximum is `0.20374336271600205` (J:1858–1861).

The modified record places the global maximum inside the core. The actual implied core maximum is therefore `0.90`, exceeding the candidate's `0.80` ceiling.

After refreshing **only the canonical payload digest**, the results were:

| Check | Result |
|---|---|
| Evidence validity | `True` |
| Charged G6 | `True` |
| Charged candidate | `PASS` |
| Live-script envelope validity | `True` |
| Formatted `RUN_VALID` | **`True`** |

No matrix modification was necessary.

Additional independently reproduced affirmative mutations follow.

| Mutation | Violated relationship |
|---|---|
| Job #9 final `z4_at_max_E_over_b=0.5` | Global and core maxima must coincide. |
| Job #9 final `I_gam=42` | All charged jobs share the same Weyl background integral. |
| Charged 48² `max_psi=0` | Positive charge and nonzero endpoint amplitude contradict a vanishing field. |
| Charged 48² `psi_z_end=42` | Endpoint maximum exceeds the global field maximum. |
| Arch2 EM `wg_floor=1` | Contradicts the declared \(10^{-14}\) preparation. |
| Weyl background `lam5=-1e8` | Violates \(2k_{\rm AdS}^2+0.45\Lambda_5=0\). |
| Arch2 `r30_gamma_diff_closureA=0` | Contradicts the independently reconstructible coarse and fine amplitudes. |
| Stage-A IR Bessel fast and reference values both increased by 3% | Passes the absolute tolerance despite the claimed relative accuracy. |
| Both small-\(kw\) depth records and their summary changed to \(10^8\) | Exceeds the actual domain and contradicts the preparation. |

The Bessel example exploits P:4326. The stored ratio is `3.2397309006877616e-11`. An absolute tolerance of \(10^{-12}\) admits a 3% error.

The small-\(kw\) mutation even produces affirmative stdout containing `small-kw (w=100000000.0)`.

**Required correction:** Enforce the defining relationships between extrema, common backgrounds, preparation parameters, derived measurements and sample coordinates. Use scale-appropriate tolerances for small Bessel ratios. Reject undefined gamma ratios instead of skipping their reconstruction when the denominator vanishes.

### High

#### H-R4-1 — Arbitrarily poor coarse solutions can strengthen the convergence verdict

**P:4995–4999, 5101–5108, 5146–5155, 5521–5532, 5560–5569**

The revised gates bound the 32² and 48² residuals. The supporting 24² records remain effectively unbounded.

I modified the charged \(c=0.12\) coarse record and regenerated its two reduction statistics using the implementation's own extracted `_charged_3grid_step`.

```python
coarse = cr["grid_24x24"]["steps"][1]
coarse["max_abs_xi"] = 1e6
coarse["max_abs_raw_ein"] = 1e6
cr["c0p12_refinement"] = _charged_3grid_step(1)
```

The resulting formatter reported:

```text
|xi|=1.00e+06->3.31e-04->8.35e-05 (11971145633.6x)
|raw|=1.00e+06->1.04e-03->2.71e-04 (3687958743.8x)
Overall RUN_VALID: True
```

A corresponding neutral coarse-grid attack also passed.

The monotonicity and reduction conditions reward increasingly poor coarse measurements. They cannot independently establish that all three records represent admissible supporting solutions.

The actual frozen coarse measurements are considerably better:

| Preparation | Maximum xi | Maximum raw Einstein residual |
|---|---:|---:|
| Neutral 24², 0.005 | 1.893008761271607e-05 | 6.529849944035902e-05 |
| Charged 24², 0.12 | 0.0009412798050156095 | 0.0035759923305509825 |

**Required correction:** Apply justified absolute admissibility thresholds to every grid contributing to a convergence claim, independently of reduction factors.

### Medium

#### M-R4-1 — The exterior photon-running coefficient needs a two-sided normalization

**P:3127–3129, 3749–3751, 3837–3838, 5097–5099, 5866. J:1043–1044. O:40.**

The decaying AdS Maxwell solution is correctly identified as

\[
A(y)\propto yK_1(qy).
\]

Using \((yK_1(qy))'=-qyK_0(qy)\), the admittance of **one** exterior is

\[
Y_L=\epsilon e^{A_L}q
\frac{K_0(qy_L)}{K_1(qy_L)}
\sim\frac{\epsilon}{k_{\rm AdS}}q^2
\log\frac1{qy_L}.
\]

P:3129 explicitly doubles the localized half-domain integral to construct \(I_\gamma\). Comparing the two exterior contributions with that full-domain normalization gives

\[
\frac{Y_{\rm left}+Y_{\rm right}}{I_\gamma q^2}
\sim
\frac{2\epsilon}{k_{\rm AdS}I_\gamma}
\log\frac1{qy_L}.
\]

| Quantity | Value |
|---|---:|
| \(k_{\rm AdS}\) | 0.07696110754348626 |
| \(I_\gamma\) | 2.159943054775668 |
| Saved one-exterior coefficient | 6.01570304014933e-08 |
| Two-exterior relative coefficient | **1.203140608029866e-07** |

The logarithmic dependence and divergent infinite-volume normalization survive. The coefficient needs either a factor of two or an explicit one-exterior qualification.

#### M-R4-2 — The 1.5× domain comparison changes physical spacing

**P:2472–2476, 2501–2505, 3489–3497, 3510–3513. J:850–863, 989–1002.**

Both dimensions increase their cell counts by 1.5 alongside the domain lengths. This preserves average spacing.

The actual mesh is sinh-stretched:

\[
r_i=R_{\max}\frac{\sinh(7.5i/N)}{\sinh(7.5)}.
\]

Reconstructing the Arch2 grid gives:

| Domain | Cell width containing the probe | Cells in fitting window |
|---|---:|---:|
| 240×120, 1.0× | 5.091712051131765 | 43 |
| 360×180, 1.5× | 3.7489746031992865 | 56 |

The comparison combines domain enlargement with significant local refinement. Both physical slabs inherit this issue.

The 12-metric comparisons remain useful as combined sensitivity tests. An isolated boundary test requires preserving the interior edges or equivalent physical resolution.

#### M-R4-3 — Extreme finite values still escape controlled evidence rejection

**P:4023–4026, 4324–4326, 4530–4533, 4732–4734, 5690–5702, 5906–5907.**

The original `10**400` and tiny throat radius attacks now reject cleanly. Other malformed but finite numerical values still raise exceptions.

| Mutation | Observed exception |
|---|---|
| Arch2 EM `r_probe=1e200` | `OverflowError` |
| GT `r_over_lAdS=1e-200` | `ZeroDivisionError` |
| Bessel sample `nu=1`, `x=1e-310` | `RuntimeWarning` under `-W error` |

The formatter catches these as `MALFORMED PAYLOAD`, while direct validator and matrix calls fail to return structured invalid evidence.

Additionally, setting the control's global maximum to `0.9499999` and refreshing the corresponding difference produces:

```text
eps1e-8 glob=0.9500 < 0.95
```

The verdict is correct. The rounded explanatory comparison is misleading.

#### M-R4-4 — G5 is logically predetermined after integrity validation

**P:5233–5258, 5618–5622, 5668–5676. J:2675–2703, 2811–2835.**

For accepted throat evidence the validator requires:

\[
I_{\rm pred}=2I_{\rm tot}>0,
\qquad
\frac{|I_{\rm flare}-I_{\rm pred}|}{I_{\rm pred}}<10^{-7},
\qquad
I_{\rm NEC}=-\frac{I_{\rm flare}}{3\kappa_5}.
\]

Since \(\kappa_5>0\), these requirements force \(I_{\rm NEC}<0\).

G5 then tests whether both required NEC integrals are nonnegative. A valid record cannot satisfy that condition.

The physical conditional theorem is sound. The raw-FD identity comparison remains informative. However, this control is an analytical consequence of the accepted hypotheses and identity tolerance. Its classification alongside six independently falsifiable controls overstates its independence.

### Low

#### L-R4-1 — Residual exactness and coverage claims

**P:42–61, 1710–1722, 2002, 2622–2624, 2786–2787, 3757–3782, 5768. O:11.**

- The small-argument expression at P:1721 is a truncated expansion despite the preceding “Exact small-x continued fraction” comment.
- The GT docstring retains “Exact Schur-complement ... solver” wording.
- The 18 benchmarks cover the aggregate production extrema and important intermediate arguments. Separate deep-transfer endpoint combinations remain unbenchmarked.
- `uniform_B0_psi_max_rel_err` measures the fitting window at the first bulk cell, rather than the entire two-dimensional field.

#### L-R4-2 — Envelope provenance validation has remaining limitations

**P:123–132, 4213–4216, 5290–5321, 5343–5356.**

The live-script and Stage-C digest checks work as intended. Nevertheless:

- A refreshed payload with `stage_c_reference_path="fake"` passes.
- A refreshed payload with `python_warnoptions=["ignore"]` passes.
- A 64-hex script digest followed by a newline passes the default non-live regex check.
- `n_workers_used=10**400` passes without a digest change because worker metadata is excluded.

The actual archived runs independently establish the correct invocation and source provenance. These are remaining validator limitations.

#### L-R4-3 — Commit and ledger hygiene intentionally deferred

P, J, O and R1–R3 are untracked. `MASTER_LEDGER.md:78` still describes the earlier paused state.

Both determinism directories now contain individually archived JSON and stdout.

**This remains a publication and commit-hygiene item only.** It does not contribute to the blocking verdict.

## 4. Independent verification summary

### 4.1 Adversarial sweeps

The following mutations were applied directly in memory to the loaded validator or envelope.

| Sweep | Tested | Rejected |
|---|---:|---:|
| Required dictionary-key deletions | 2,475 | 2,475 |
| Wrong-type substitutions | 2,542 | 2,542 |
| Numeric values replaced by Boolean | 1,951 | 1,951 |
| Boolean values replaced by integer | 114 | 114 |
| NaN | 1,889 | 1,889 |
| Positive infinity | 1,889 | 1,889 |
| Negative infinity | 1,889 | 1,889 |
| `10**400` substituted for floating-point entries | 1,889 | 1,889 |
| Negative error/residual/difference mutations | 249 | 249 |

Unexpected additional dictionary keys were also rejected throughout the evidence tree.

### 4.2 Original R3 attacks

| C-R3-1 mutation | R4 |
|---|---|
| Arch2 `alpha_ind=0.30` | Rejected |
| Exchanged slab widths | Rejected |
| Physical and EM Arch2 `i_gam=1` | Rejected |
| Fine Closure A \(c_\Psi=42\) | Rejected |
| Closure A real-space Psi amplitude 42 | Rejected |
| Relabelled `300_500` window | Rejected |
| Beta order 1 | Rejected |
| Interior beta factor 0.9 | Rejected |
| Exchanged beta samples | Rejected |
| Positive equatorial anisotropy | Rejected |
| Negative Stage-A flare integral | Rejected |
| Both Bessel values 42 | Rejected |

| H-R3-1 mutation | R4 |
|---|---|
| Charged 48² negative NEC minimum | Invalid evidence |
| Charged 48² negative NEC minimum and integral | Invalid evidence |
| Charged 48² global \(E/b=0.99\) | `FAIL_VIABLE` |
| Charged 48² EM positivity false | `FAIL_VIABLE` |
| Charged 48² negative Komar mass | `FAIL_VIABLE` |
| Neutral 48², 0.08, raw residual \(10^6\) | `FAIL_VIABLE` |
| Near-critical control raw and xi \(10^6\) | Invalid evidence |

All 19 original mutations blocked `RUN_VALID`.

The failed-step-shaped charged record now passes safely through the extracted `_charged_3grid_step` and subsequently yields invalid evidence. All 24 additional job #9 convergence, residual, NEC and mass attacks were rejected.

All 18 evaluated viable gate positions were individually reversed successfully. G1–G4 and G6 controls produced `UNEXPECTED_SURVIVAL` under corresponding consistent reversals. G5 produced invalid evidence for the reason documented in M-R4-4.

### 4.3 Mathematical identities

| Module | Independent assessment |
|---|---|
| T1 | Longitudinal decomposition, contracted Bianchi source equation, canonical derivative, scalar reduction and exterior Bessel identities consistent. |
| T2 | Correct thin-brane UV/IR limits and Fourier signs. Frozen-slab obstruction remains preparation-dependent. |
| T3 | Correct magnetic separation, equatorial sign and angular integral. |
| T4 | Correct diagonal metric principal symbol. Independent high-precision numerical point evaluation agrees for all eight equations. |
| T5 | Purely electric determinant, variations and radial NEC square consistent for the stated domain. |
| T6 | Conditional weighted flare-out identity and Morris–Thorne reduction consistent. |
| T7 | Schwarzschild Komar and Misner–Sharp masses recover \(M\). The weak Tangherlini ratio is \(1/2\). |

I independently evaluated the prescribed T4 jet using high-precision numerical differentiation of the metric, connections and matter fluxes, without invoking the symbolic proof engine.

| Comparison | Independent result |
|---|---:|
| Maximum eight-equation discrepancy | 1.3877787807814457e-16 |
| DeTurck norm-squared discrepancy | 2.498001805406602e-16 |
| BI Gauss discrepancy | 5.551115123125783e-17 |
| Independent radial conservation residual | 2.217423567429455e-45 |
| Radial BI NEC contraction | 0.03668955194333575 |

The independent conservation calculation uses different precision and differentiation arithmetic. Its residual supports the identity at the prescribed point.

### 4.4 Uniform-field sparse BVP and Born–Infeld shift

**P:2552–2641. A0:790–811. B:1583–1594.**

The uniform field now uses the independently solved right-hand side of the magnetic sparse operator with radial and bulk Dirichlet contributions. The interior operator corresponds to

\[
-W_\gamma\left(\psi_{,rr}-\frac{2\psi}{r^2}\right)
-\partial_w(e^{2A}W_\gamma\psi_{,w})=0.
\]

The configuration \(\psi=B_0r^2/2\) is its continuum solution.

The Stage-C pressure shift is

\[
\Delta p=
\frac{Z_4F^{-1/3}e^{-4A_\perp}B^2}
{\sqrt{1+F^{4/3}e^{-4A_\perp}B^2/b^2}}.
\]

For the fixed isotropic background, \(A_\perp=A\), multiplication by \(e^{4A}\) cancels the numerator's warp factor. P:2631–2637 implements the resulting positive shift and the separately signed angular projection correctly.

The eight-point Gauss–Legendre weights reproduce normalized polynomial moments through degree 15 to a maximum discrepancy of `2.7755575615628914e-16`.

| Arch2 observable | Saved value |
|---|---:|
| Sparse PDE relative residual | 3.2650989243524986e-09 |
| Windowed field relative error | 0.0009057120663525793 |
| BI weighted pressure shift | 3.7512263396188863 |
| Local slope | -0.00029281367951717463 |
| Sphere slope | 1.9997071863204803 |
| Signed angular-average slope | -0.0002968259418977527 |

The measured slopes come from the sparse solution.

The comparison uses \(B_0=1,\ b=2\). Stage-C B07 uses \(b=0.015\) (C:852). The pressure law and dimensionless field ratio are applicable, while the numerical preparation differs. The coupled anisotropic gravitational B07 calculation remains outside this result.

### 4.5 Near-critical BI regulator pair

**P:3602–3624, 4990–4994, 5093–5095, 5158–5195, 5623–5633. J:2214–2671.**

Both 32² controls use \(b_{\rm BI}=0.068\), \(q=0.45\), \(\alpha=0.30\), and continuation values \(0.02,0.07,0.12\).

At the final step:

| Measurement | \(\epsilon=10^{-8}\) | \(\epsilon=10^{-9}\) |
|---|---:|---:|
| Newton residual | 3.029804570974259e-14 | 2.9043456149186163e-13 |
| Maximum xi | 0.00035887593031357936 | 0.0003588761185492924 |
| Maximum raw Einstein residual | 0.0014243528544856086 | 0.001424353062798817 |
| NEC minimum | 2.329505945166146e-19 | 2.9759412703671247e-20 |
| NEC integral | 41.41579706253018 | 41.41581329501069 |
| Minimum normalized Komar mass | 1.126979457922137 | 1.1269794836955753 |
| Minimum normalized MS mass | 1.1125501208644315 | 1.112550118386949 |
| Global \(E/b\) | 0.9672433415618903 | 0.9569234393864446 |
| Core \(E/b\) | 0.8298336145898028 | 0.8298330125310521 |
| \(Z_4\) at global maximum | 1.1679374177449165e-09 | 5.840970567298193e-11 |

All six control steps report convergence, positive NEC integrals, nonnegative minima and positive sampled masses. All regulator-summary differences reconstruct exactly.

The final core difference is `6.020587506316843e-07`. The global difference is `0.01031990217544565`.

Both preparations exceed both selected engineering thresholds. Both remain below the BI singularity.

This establishes robustness across the two sampled regulators at 32². The global peaks remain regulator-layer sensitive.

### 4.6 Fixed-ball slab energy

**P:2986–2991, 3217–3231. J:1042.**

The inversion of

\[
r=\frac{L_ru}{1-u^2}
\]

is correctly implemented in cancellation-free form:

\[
u(r)=\frac{2r}{L_r+\sqrt{L_r^2+4r^2}}.
\]

The two integration limits are `0.744030650891055` and `0.9278085560065789`. Both fall within the retained spline domain on all three grids.

The saved \(r\le80\) measurements remain resolution-sensitive:

| Preparation | 24² | 32² | 48² |
|---|---:|---:|---:|
| Neutral 0.005 | -0.02288091118612192 | -0.005720289519868336 | 0.001990621384007461 |
| Charged 0.12 | 1.3762082279496044 | 2.113121419400991 | 2.577352717484152 |

The cutoff implementation is repaired. The weak neutral diagnostic still changes sign. J correctly leaves total nonlinear binding and gravitational mass open.

### 4.7 Bessel, GT and EM refinement

I independently checked the 18 reference ratios using the integral representation of \(K_\nu\), centered and rescaled around its exponential maximum.

| Check | Result |
|---|---:|
| Benchmark count | 18 |
| Maximum independent reference-ratio discrepancy | 2.220446049250313e-15 |
| Maximum saved fast/reference discrepancy | 6.399979117384032e-11 |
| Stage-A refinement metrics | 12 |
| Arch2 refinement metrics | 12 |
| Maximum Stage-A refinement difference | 0.0013317525019154175 |
| Maximum Arch2 refinement difference | 0.0013317502505069134 |

The scalar IR, minimum, intermediate and maximum arguments, large-argument orders one and two, and aggregate EM extrema are represented.

For the deep EM transfer, the distinct upper endpoint is `3657.620829200176`. The saved combined maximum `16452.419161725702` comes from the small-\(kw\) calculation.

All five beta factors agree with an independent angular-integral evaluation within \(7\times10^{-12}\). The maximum reported deep-tail and small-\(kw\) discrepancies are respectively `0.001431018310202916` and `0.0020303129989337324`.

The five Stage-C relative errors reconstruct correctly. Both GT closures satisfy the saved amplitude and gamma identities, including the fine \(30\ell_{\rm AdS}\) coefficients:

| Preparation | Closure | \(c_\Phi\) | \(c_\Psi\) |
|---|---|---:|---:|
| Stage-A | A | 0.6542543615135399 | 0.32712718742733404 |
| Stage-A | B | 0.6542543611394391 | 0.3271271878014348 |
| Arch2 | A | 0.653329071248332 | 0.3266647317138105 |
| Arch2 | B | 0.6533290622617205 | 0.3266647407006218 |

### 4.8 Nonlinear bodies and throat

Across nine jobs, all **23 saved Newton steps** report convergence. All 89 radius records contain positive Komar and MS masses.

The largest discrepancy between independently interpolated gamma and the ratio of interpolated masses is `0.0013390352039411857`. Separate spline interpolation explains why exact equality is unnecessary.

The nonlinear coordinate derivative transformations, outer six-condition second-derivative construction, even brane extrapolation and stride-seven Jacobian support are consistent by inspection.

Both throat identities reconstruct from the saved flare integrals and physical slab parameters.

| Preparation | Required NEC integral | Identity relative error |
|---|---:|---:|
| Stage-A | -120537556.82991898 | 3.360456119554054e-10 |
| Arch2 | -943611.729509383 | 2.12319694755931e-10 |

For the prescribed constant-radius throat, the center contraction is \(-2/r_p^2\), and angular sectional curvature is \(1/r_p^2\). At \(r_p=2\), the saved results agree with \(-0.5\) and \(0.25\).

The analytic exterior extrapolation and conditional regularity assumptions remain significant qualifications.

### 4.9 Guarded determinism and provenance

Both archived executions passed independent log and artifact checks.

| Check | `p51_v4_final_det1` | `p51_v4_final_det2` |
|---|---:|---:|
| Parent exit code | 0 | 0 |
| Child exit code | 0 | 0 |
| `limitsVerified` | True | True |
| stderr bytes | 0 | 0 |
| `-W error` | Yes | Yes |
| Memory limit | 34359738368 | 34359738368 |
| Swap limit | 0 | 0 |
| Resource samples | 657 | 656 |
| Peak memory bytes | 1876951040 | 1846063104 |
| Maximum observed swap | 0 | 0 |
| OOM events | 0 | 0 |
| Runtime limit | Infinity | Infinity |
| Inactivity deadline | None | None |

I checked every resource sample. Each limit-validation record matches its effective-limits file, and each parent outcome matches its child outcome.

The two JSON records differ in 13 runtime fields. Their canonical payloads are byte-identical. Stdout differs only on timing lines 4 and 5.

Both archived stdout files reproduce byte-for-byte through `format_stdout(..., check_live_script=True)`.

**The primary J and O files match Run 2 byte-for-byte.** The live-script envelope returns valid with an empty reasons list. The ten frozen verdict rows reconstruct exactly.

### Verified SHA-256 values

| Artifact | SHA-256 |
|---|---|
| Implementation | `7980f4ba583414e4a776c8cc4cd5b471ddc7fdb070113dabe5f6b561c0acd70f` |
| Canonical payload, both runs | `fc3b913e2b7b5733a4736c780708acc6a2e09223f6aada581e49df2933ff9b04` |
| Frozen JSON | `063ca945452496c647ee25cc998056ed9e74ae6a9aa80263f9091d7ea3fff0bc` |
| Frozen stdout | `f5eeb83f0e5d7c17ea7031ab95d3513073c6f4522dbd373d9b2d30a050bbc5fe` |
| Stage-C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage-C compact payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |

All six Stage-C Mathematica source digests match the values recorded in C.

## 5. Exact scientific scope

### Established within the tested preparations

- Consistent linearized conserved-source closures and thin-brane Garriga–Tanaka coefficients.
- Numerical gravitational crossover on both physical slabs, with five Arch2 distance windows.
- Four-dimensional confined Coulomb and dipole behavior within the tested finite-radius regime.
- A genuine uniform-field sparse BVP with a nonlinear BI pressure diagnostic exhibiting the expected obstruction scaling.
- Static nonlinear neutral and charged Q-ball candidate equilibria with measured grid refinement.
- Two-regulator persistence of the selected near-critical engineering threshold breaches.
- The conditional negative-NEC requirement for the specified metric-throat ansatz.

The separation between electromagnetic localization and gravitational crossover remains particularly useful. At physical Arch2 radius `149.95289043267644`, Closure B gives \(\gamma=0.5404550954252771\), while the comparable confined-EM Coulomb normalization is `0.9979348563872873`.

### Explicitly open

1. E06-2 two-body free fall and independent derivation of Newtonian acceleration.
2. Nonlinear physical Arch2 compact-body completion using the same material parameters.
3. Spatially varying gravitational B07 shear and exterior matching.
4. Dynamical stability and perturbation spectra.
5. Continuum regulator independence and exact infinite-volume photon localization.
6. Converged total nonlinear gravitational mass, including slab deformation and binding.
7. A general throat theorem beyond the stated metric, boundary and matter hypotheses.

## Final disposition

**NOT CLEAR — Critical 1 | High 1 | Medium 4 | Low 3.**

The v4 remediation contains substantial genuine improvements. The determinism evidence, uniform-field PDE implementation, fixed-coordinate cutoff correction and measured two-regulator BI threshold crossings should be retained.

The remaining blockers are the executable certification's acceptance of contradictory physical evidence and its ability to reward arbitrarily poor coarse-grid solutions. Both reproduced with the genuine implementation and live-script envelope validation.