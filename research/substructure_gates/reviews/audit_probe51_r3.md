# Probe 51 — Independent Round 3 audit

**VERDICT: NOT CLEAR**

**Scope:** `probe51_v3`, E06-1, static single-body preparations, analytical identities, saved numerical evidence, executable verdict logic, provenance and guarded determinism.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| **1** | **2** | **5** | **2** | **10** |

The saved `RUN_VALID=True` is reproducible. The two guarded executions agree exactly after removing runtime metadata. The revised implementation genuinely resolves several substantial R2 problems, particularly the dipole stress sign, charged flux identity, nonlinear grid refinement and failed-Newton control.

**The principal blocker is still evidence integrity.** I obtained affirmative verdicts with contradictory numerical evidence, including negative finest-grid NEC measurements and a near-critical control with enormous raw Einstein residuals.

The saved numerical results themselves remain useful within the narrower scope described below.

## 1. Audit basis

All references below are relative to `research/substructure_gates/`.

| Reference | Artifact |
|---|---|
| P | [Probe 51 implementation](research/substructure_gates/utils/probe_3d_stage3_e06_1_live_5d_slab_compact_body.py) |
| J | [Saved JSON](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json) |
| O | [Saved stdout](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_stdout.txt) |
| R1 | [First audit](research/substructure_gates/reviews/audit_probe51_r1.md) |
| R2 | [Second audit](research/substructure_gates/reviews/audit_probe51_r2.md) |
| C | [Stage-C v4d reference](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) |

Repository HEAD is `62aab6403164094b23705cdbfb9391ff7680852d`.

The requested `step4_mathematica_v4_results.json` filename does not exist. I located the actual reference used by the implementation and verified its identity against commit `34084ab5a`.

I executed independent read-only Python checks, including the actual validator, matrix and formatter definitions extracted from P, with bytecode writing disabled and warnings promoted to errors.

**Verification limitation:** I did not launch another CAS or numerical solver job. The repository requires guarded execution with writable run logs, while this audit explicitly requires read-only operation. I inspected the two existing guarded executions, independently checked the algebra and saved measurements, and exercised the verdict code. Independent full PDE reproduction, numerical Jacobian-vector comparisons and fresh arbitrary-precision solver benchmarks remain unverified.

No repository artifacts were edited, staged or committed.

---

## 2. Complete R2 disposition

The three Low identifiers follow the order of the Low issues in R2's final severity table.

| R2 finding | Disposition | R3 assessment |
|---|---|---|
| C-R2-1 | **Partially closed** | Recursive schema validation is substantially improved. Consequential cross-record and semantic false accepts remain. |
| C-R2-2 | **Closed within revised scope** | Correct equatorial sign, angular integral and charged flux identity. G4 now explicitly measures localized EM stress decay. Gravitational B07 matching remains open. |
| C-R2-3 | **Closed within revised scope** | All three same-grid control steps converge. Failed steps invalidate evidence. G6 uses a measured engineering threshold and no longer claims stability. |
| H-R2-1 | **Partially closed** | Divergent regulated photon normalization is acknowledged. Core/global sensitivity is measured. The asserted leakage scale lacks the appropriate warped-exterior derivation. |
| H-R2-2 | **Partially closed** | Both branches have three-grid evidence. Strong neutral refinement reaches 0.28. R=110 is restored. Slab-energy convergence and the earlier overshoot's cause remain unresolved. |
| H-R2-3 | **Partially closed** | Both closures and all five Filon windows are covered. Direct coefficients and action normalization are documented. Benchmark coverage and some gate checks remain incomplete. |
| M-R2-1 | **Closed within tested preparation** | Five zero-floor samples genuinely span the beta transition. A separate small-\(kw\) comparison is supplied. |
| M-R2-2 | **Closed within conditional scope** | Correct constant-radius angular curvature. Exterior extrapolation is expressly acknowledged. |
| L-R2-1 | **Partially closed** | Several stale descriptions and excessive exactness claims remain. |
| L-R2-2 | **Closed** | Both guarded invocations used `-W error`, exited successfully and produced empty stderr. |
| L-R2-3 | **Still open** | Probe 51, its results and both prior reviews remain untracked. |

**Totals — 5 closed within scope, 5 partially closed, 1 still open.**

---

## 3. Outstanding R3 findings

### C-R3-1 — Evidence integrity still permits consequential false acceptance

**Critical · P:3858–3865, 4047–4069, 4092–4103, 4256–4283, 4303–4338, 4413–4467, 4822–4839, 5140–5172**

The revised validator provides good structural protection. It still accepts semantically contradictory evidence.

I applied individual mutations to fresh in-memory copies of the saved evidence.

| Adversarial sweep | Tested | Rejected correctly |
|---|---:|---:|
| Non-runtime dictionary-key deletions | 2,065 | 2,065 |
| Wrong-type substitutions, including list elements | 2,105 | 2,105 |
| Floating-point values replaced with NaN | 1,630 | 1,630 |
| Negative residual, error and difference mutations | 200 | 200 |

These results constitute a substantial improvement over R2.

The following targeted experiments nevertheless succeeded.

| Mutation | Evidence valid | `RUN_VALID` |
|---|---|---|
| Arch2 `alpha_ind` changed to 0.30 | True | **True** |
| Swap Stage-A and Arch2 `h_grad_e` | True | **True** |
| Arch2 physical and EM reference `i_gam` both changed to 1 | True | **True** |
| Arch2 `r30_gt_cPsi_closureA_fine=42` | True | **True** |
| Closure A real-space Psi amplitude changed to 42 | True | **True** |
| `300_500` window relabelled `[3,5]` | True | **True** |
| Beta-tail `nu_em=1` | True | **True** |
| Interior beta factor replaced with 0.9 | True | **True** |
| Two beta sample records exchanged | True | **True** |
| Equatorial dipole anisotropy changed to positive 1 | True | **True** |
| Stage-A throat flare-out integral changed to −1 | True | **True** |
| Bessel fast and reference values both changed to 42 | True | **True** |

Several mutations produced byte-identical affirmative stdout with the original cached digest. Recomputing the digest also preserved the affirmative verdict in the targeted tests.

The throat example is particularly clear. P:3354–3357 defines

\[
I_{\mathrm{NEC}}=-\frac{I_{\mathrm{flare}}}{3\kappa_5}.
\]

The validator checks the predicted \(2I_{\rm tot}\), the stored relative error and the sign flag separately. It never reconstructs both defining relationships from the measured integral.

Similarly, the Stage-C error fields are range-checked without reconstructing them from the reference and corresponding physical records.

**Required correction:** Enforce the defining identities, preparation parameters, sample coordinates, cross-record relationships and reference-derived errors. Validate the outer payload and its digest separately from physical gate evaluation.

### H-R3-1 — Finest-grid evidence and control quality can contradict the verdict

**High · P:4616–4629, 4650–4666, 4840–4849, 5000–5067, 5083–5085**

The charged candidate combines evidence from different resolutions without enforcing several corresponding finest-grid conditions.

| Mutation | Result |
|---|---|
| Charged 48², \(c=0.12\), `nec_min_5d=-1` | **PASS** |
| Charged 48², NEC minimum and integral both `-1e6` | **PASS** |
| Charged 48², global `max_E_over_b=0.99` | **PASS** |
| Charged 48², EM window positivity flag false | **PASS** |
| Charged 48², normalized Komar mass changed to −100 | **PASS** |
| Neutral 48², \(c=0.08\), raw Einstein residual `1e6` | **PASS** |
| Near-critical control, raw Einstein residual and xi both `1e6` | **KILLED_AS_EXPECTED** |

All retained `RUN_VALID=True`.

G5 reads compact-body NEC summaries taken exclusively from 32² results. The charged G6 ceiling uses the principal 32² measurement. The near-critical control requires Newton convergence but imposes no meaningful upper bound on its raw Einstein or DeTurck residuals.

The actual saved 48² NEC measurements are positive. The defect concerns what the certification logic permits.

**Required correction:** Apply the relevant physical admissibility conditions to every resolution used as supporting evidence, especially the finest candidate and designated control.

### H-R3-2 — The uniform-field control remains analytically predetermined

**High · P:1632–1639, 2577–2584, 5076–5077**

The uniform-field control constructs

```python
unif_aniso_local = np.full_like(r[mask], unif_aniso_val)
unif_aniso_sphere = 4.0 * math.pi * (r[mask] ** 2) * unif_aniso_local
```

The resulting powers are necessarily 0 and 2, barring arithmetic errors. Fitting those powers does not independently test whether a solved uniform-field configuration produces the predicted obstruction.

Moreover, the actual Stage-C B07 pressure shift contains the magnetic BI denominator and anisotropic warp dependence. See [Suite A0, lines 790–811](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl) and [Suite B, lines 1590–1594](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl).

The uniform-field scaling is a valid analytical reference. Its designation as one of six **independently measured** must-fail controls overstates the evidence.

---

### M-R3-1 — The photon leakage-scale estimate is unsupported in the warped exterior

**Medium · P:3058–3060, 3698. J:956**

The infinite-volume normalization qualification is correct:

\[
\int_{-\infty}^{\infty}(Z_4+\epsilon_{\rm reg})F^{-1/3}\,dw
=\infty.
\]

However, the asserted \(r_{\rm leak}\sim I_\gamma/\epsilon_{\rm reg}\) is the flat-exterior scaling estimate.

For a constant exterior conductivity in asymptotically AdS geometry, the decaying Maxwell mode is proportional to \(yK_1(qy)\). Its exterior boundary admittance behaves as

\[
\epsilon_{\rm reg}e^{A_L}q
\frac{K_0(qy_L)}{K_1(qy_L)}
\sim
\frac{\epsilon_{\rm reg}}{k_{\rm AdS}}
q^2\log\!\frac{1}{qy_L}.
\]

This leads to logarithmic running relative to the localized \(I_\gamma q^2\) term. The stated linear inverse-regulator leakage scale does not follow from that exterior.

The finite-radius measurements remain useful independently of this estimate.

### M-R3-2 — The near-critical control is regulator-layer sensitive

**Medium · P:3228–3238, 3508–3522, 5083–5085. J:2279–2330**

The final control measurement is genuine:

| Quantity | Value |
|---|---:|
| \(b_{\rm BI}\) | 0.075 |
| \(c_{\rm gm}\) | 0.12 |
| Newton residual | 3.2125924603689964e-13 |
| Global maximum \(E/b\) | 0.9525400969484491 |
| Core maximum \(E/b\) | 0.8032895406230138 |
| \(Z_4\) at global maximum | 1.163110936337229e-09 |
| Regulator | 1e-8 |

The decisive maximum occurs where the regulator dominates the photon weight. Its excess over the selected 0.95 threshold is only `0.0025400969484491`.

For comparison, changing the regulator in the ordinary strong charged branch moves the global peak by `0.01724403180794093`.

That comparison does not determine the near-critical control's own sensitivity. It demonstrates why an independent regulator and resolution check is needed before assigning physical significance to this particular threshold crossing.

The control remains subcritical relative to the actual BI singularity at \(E/b=1\).

### M-R3-3 — Fixed-ball energy remains discretization sensitive

**Medium · P:2918–2922, 3131–3151. J:1007, 1066, 1311, 1589, 1734, 1905**

The fixed-coordinate-radius diagnostic is an improvement. Its implementation selects entire cells by center position, without integrating partially intersected cells.

Independent reconstruction of the compactification map gives the following effective outer cell edges.

| Nominal cutoff | 24² | 32² | 48² |
|---|---:|---:|---:|
| \(r\le20\) | 20.571429 | 20.571429 | 20.571429 |
| \(r\le80\) | 68.869565 | 92.903226 | 92.903226 |

The weak neutral \(\Delta E_\sigma(r\le80)\) remains sign-changing:

- 24² — `-0.015954647917642895`
- 32² — `-0.007859008318035234`
- 48² — `0.0018515035449751449`

The strong charged values change from `1.38202063924847` through `2.2802620070175363` to `2.8822671421562607`.

The JSON correctly leaves total gravitational mass open. These diagnostics do not yet support converged slab-energy normalization.

### M-R3-4 — Bessel and EM refinement coverage is overstated

**Medium · P:44–49, 2070–2075, 2261–2270, 2642–2668, 3401–3427, 3628–3651**

The eleven Bessel benchmarks cover the most important scalar orders and extreme gravity arguments. They do not exhaust every production endpoint.

Missing explicit benchmarks include the order-one large-argument ratio, both scalar Filon `x_min` values, the order-two Stage-A maximum, and the separate EM exterior-transfer endpoint combinations.

The actual EM refinement coverage is also asymmetric.

| Test | Stage-A | Arch2 |
|---|---|---|
| 240×120 versus 320×160 | Yes | Yes |
| Floor \(10^{-14}\) versus \(10^{-16}\) | No | Yes |
| Domain scale 1 versus 1.5 | No | Yes |

The Arch2 domain comparison holds the cell count fixed, changing physical spacing alongside domain size. The saved floor comparison omits the dipole-slope difference.

### M-R3-5 — Failure handling and formatter consistency remain incomplete

**Medium · P:3134–3144, 3553–3615, 3776–3777, 4832, 5140–5172, 5329–5331**

Three reproducible cases remain.

1. An actual failed-step-shaped charged record passed to the extracted `_charged_3grid_step` produced `KeyError('max_abs_xi')` before integrity validation.
2. A throat radius of `1e-200` raised `ZeroDivisionError` in the validator. A residual of `10**400` raised `OverflowError`.
3. After reversing the G6 control to 0.94 and refreshing the matrix, verdict and digest, stdout printed:

```text
maxE/b=0.9400 >= 0.95 ceiling)
[UNEXPECTED_SURVIVAL] Kill_G6_NearCritical_BI_Ceiling
Evidence Valid   : True
Overall RUN_VALID: False
```

The verdict is correct. The explanatory inequality is hardcoded.

The formatter also accepts altered script provenance and a false payload digest. An integer `1` substituted for a cached Boolean `True` survives Python dictionary equality.

These paths should produce consistent, explicitly invalid evidence reports where appropriate.

---

### L-R3-1 — Residual documentation and exactness overclaims

**Low · P:7–12, 33–38, 1092, 1183–1185, 1447–1461, 1692, 1990, 2419–2424**

- The introductory assertion that all prior findings are remediated is premature.
- The GT solver docstring still says 280 versus 560 points. Execution uses 560 versus 1120.
- The fifth-order Riccati–Debye approximation is described as exact.
- T4 checks the radial divergence identity at one prescribed off-shell jet. The description suggests broader exact conservation coverage.
- The numerical Schur and Simpson exterior calculations are described as exact solutions.

### L-R3-2 — Durable provenance remains incomplete

**Low · P, J, O, R1, R2**

All five files are present and untracked. The recorded hashes identify the inspected working-tree artifacts, but no Probe 51 commit currently pins them.

The second determinism directory contains stdout and guard logs without its own separately archived JSON. The current J matches its stdout and reported canonical digest.

---

## 4. Independent mathematical verification

### P51A — T1 through T7

| Module | Independent assessment |
|---|---|
| T1 | Longitudinal decoupling, canonical scalar derivative, contracted Bianchi source relation and exterior Bessel forms are consistent. |
| T2 | Correct thin-brane logarithmic signs, Fourier coefficients and UV/IR ratios. Frozen-slab result is preparation-dependent. |
| T3 | Correct equatorial sign, dipole separation and spherical angular integral. |
| T4 | Five metric principal-symbol calculations are consistent. Eight-equation jet includes the physical matter terms and regulator. Conservation coverage is radial and pointwise. |
| T5 | Purely electric BI determinant and radial NEC square are consistent for positive spatial determinant and subcritical BI fields. |
| T6 | Weighted throat identity is consistent under its pointwise extremality and boundary hypotheses. |
| T7 | Komar and Misner–Sharp formulas correctly recover Schwarzschild mass. The weak Tangherlini estimator gives \(1/2\). |

### T1–T2 — Conservation and GT coefficients

The linearized source condition is

\[
\sigma'_0J_\sigma+p_w'+4A'p_w+A'\rho=0.
\]

Both closures satisfy this equation with the implemented signs:

\[
p_w=e^{-4A}\int_w^L e^{4A}A'\rho\,du,
\qquad J_\sigma=0,
\]

or

\[
p_w=0,\qquad J_\sigma=-A'\rho/\sigma'_0.
\]

The Arch2 canonical derivative correctly uses \(\sqrt K\,\sigma'\).

The regulated Fourier integral gives

\[
\int_0^\infty k\sin(kr)\log k\,dk=-\frac{\pi}{2r^2}
\]

in the Abel-regulated sense. Together with the reported momentum-space coefficients \(-2/3\) and \(-1/3\), this yields the positive real-space GT corrections.

Finite-thickness universality remains unproved.

### T3 — Magnetic stress anisotropy

For \(A_\phi=\psi_M\sin^2\theta\),

\[
T^\theta{}_\theta-T^r{}_r
=W_\gamma e^{-4A}
\left[
\frac{4\psi_M^2\cos^2\theta}{r^4}
-\frac{\psi_{M,r}^2\sin^2\theta}{r^2}
\right].
\]

The equatorial value is negative. Averaging uses
\(\langle\cos^2\theta\rangle=1/3\) and
\(\langle\sin^2\theta\rangle=2/3\).

For \(\psi_M=m/r\), the sphere-integrated expression becomes

\[
\frac{8\pi}{3}W_\gamma e^{-4A}\frac{m^2}{r^4}>0.
\]

The R2 sign and angular-integration defects are repaired.

### T4–T5 — Coupled tensor and BI checks

The saved eight-equation discrepancy is `1.3877787807814457e-16`. The radial off-shell conservation discrepancy is `1.8367099231598242e-40`.

The conservation calculation evaluates

\[
\nabla_M T^M{}_r=
E_\sigma\sigma_{,r}
+2c_{\rm gm}E_\psi\psi_{,r}
-E_{A_0}A_{0,r}.
\]

It includes nonzero \(\kappa_5\), the Stage-A potential, Weyl coefficients and regulator. The independent transverse divergence component is absent.

I independently reconstructed the BI NEC test point from its prescribed metric and electric components.

| Quantity | Independent result |
|---|---:|
| Spatial determinant factor | 1.0293743326365243 |
| BI radicand | 0.9012159798570403 |
| Radial BI NEC contraction | 0.036689551943335764 |
| Saved contraction | 0.03668955194333576 |

The agreement supports the restricted electric NEC identity.

### T6–T7 — Throat and mass

For the implemented constant-radius throat,

\[
R_{\rm phys}^2=r_p^2+e^{2A}\ell^2,
\]

the center satisfies

\[
G_{MN}k^Mk^N=-\frac{2}{r_p^2},\qquad
K_{\theta\phi}=\frac{1}{r_p^2}.
\]

At \(r_p=2\), the expected values are \(-0.5\) and \(0.25\). The saved measurements agree.

The nonlinear Komar expression

\[
M_K=R^2e^{a-b}a'
\]

and the corresponding Misner–Sharp expression are correctly implemented. Their ratio is appropriately qualified as an asymptotic weak-field estimator.

---

## 5. Independent saved-numerical verification

### P51B.1 — Physical slabs and linear gravity

All five Stage-C relative errors reconstructed exactly from C and J.

| Comparison | Relative error |
|---|---:|
| Stage-A \(k_{\rm AdS}\) | 1.013757216453582e-13 |
| Stage-A \(I_{\rm tot}\) | 1.0158540189788685e-13 |
| Arch2 \(k_{\rm AdS}\) | 4.753444124922147e-12 |
| Arch2 \(I_{\rm tot}\) | 5.308208383917658e-12 |
| Arch2 \(I_\gamma\) | 2.7425508970493675e-10 |

The tensor half-domain normalization and exterior Robin contribution agree with

\[
G_4=\frac{3\kappa_5}{8\pi I_{\rm tot}}
\]

in script source units. The Arch2 action factor `1.0391768840347302` is recorded separately. Physical mass calibration remains a separate question.

The frozen constraint is actually solved.

| Preparation | Frozen ODE error | \(E_{ww}\) violation B | \(E_{ww}\) violation A |
|---|---:|---:|---:|
| Stage-A | 3.1716781316920657e-07 | 5257.762357678704 | 5257.7865419167065 |
| Arch2 | 1.477634039189537e-06 | 1994.4343307955105 | 1994.4669368331147 |

These results support rejection of the tested frozen preparations.

#### Bessel and Filon verification

I independently checked the Riccati coefficient recurrence through fifth order. The coefficient residuals vanished at six dyadic polynomial evaluation points. The cancellation-free expression is consistent.

Reconstruction of all eleven saved benchmark discrepancies gives a maximum of `6.399979117384032e-11`.

Both closures receive 560-point and 1120-point transforms on all five Arch2 windows.

| Arch2 window | \(|\Delta n_F|\) Closure A | \(|\Delta n_F|\) Closure B |
|---|---:|---:|
| 30–50 | 0.0019447009153470418 | 0.0019444614630428347 |
| 300–500 | 0.0019533530603199623 | 0.0019539729559321373 |
| 3,000–5,000 | 0.00010158100447332785 | 0.00010135332682059683 |
| 30,000–50,000 | 4.404653198930575e-05 | 4.402047435592138e-05 |
| 300,000–500,000 | 3.463950065363264e-05 | 3.4639631755428724e-05 |

The maximum saved gamma difference is `5.470348947267389e-06`.

The fine-grid GT coefficients at \(30\ell\) are:

| Preparation | Closure | \(c_\Phi\) | \(c_\Psi\) |
|---|---|---:|---:|
| Stage-A | A | 0.6542543615135399 | 0.32712718742733404 |
| Stage-A | B | 0.6542543611394391 | 0.3271271878014348 |
| Arch2 | A | 0.653329071248332 | 0.3266647317138105 |
| Arch2 | B | 0.6533290622617205 | 0.3266647407006218 |

Reconstructing the fine amplitudes and gamma differences at \(30\ell\) agrees with the stored differences to floating-point precision.

The saved records support approach toward the thin-brane values. They do not establish exact equality.

### P51B.2 — Confined EM and beta transition

| Preparation | Coulomb slope | Dipole potential slope |
|---|---:|---:|
| Stage-A | 1.0019516891431892 | 0.9996662217246486 |
| Arch2 | 1.0019516892850626 | 0.9996662217237458 |
| Unconfined control | 1.9828017039653454 | 1.9913509520094754 |

The confined and unconfined solvers use matched outer boundary conditions. The unconfined calculation retains \(F^{-1/3}\).

The Arch2 equatorial anisotropy is `-6.8451149388382395e-09`, while the angular average is `4.546487990820734e-09`. The integrated value is `0.0012854891951804782`. The sphere identity and slope difference are consistent.

The revised beta test genuinely discriminates the transition.

| Quantity | Value |
|---|---:|
| \(\nu_{\rm EM}\) | 4180.684415687183 |
| \(y_{\rm deep}/y_L\) | 444.53769725294984 |
| Minimum beta factor | 0.23581538675824004 |
| Maximum beta factor | 0.9999361116568943 |
| Maximum deep-tail relative discrepancy | 0.001431018310202916 |
| Maximum small-\(kw\) relative discrepancy | 0.0020303129989337324 |

I independently checked the five beta factors using the large-order expansion through \(O(\nu^{-2})\). The largest absolute discrepancy was `1.843192265482685e-12`. All five predicted amplitudes and relative-error calculations reconstructed exactly.

The deep-tail test uses the zero-floor Schur/exterior-transfer calculation. The small-\(kw\) test compares the finite-floor two-dimensional box against the finite-\(y_0\) Schur calculation. These are distinct preparations.

### P51B.3–4 — Nonlinear neutral and charged bodies

All **20 saved Newton steps** report convergence. The implementation now retains every nonzero complex-step Jacobian entry. Its stride-seven coloring covers the declared stencil support.

The sixth-order brane extrapolation and six-condition outer second-derivative construction are algebraically consistent.

| Preparation | Grid | Maximum xi | Maximum raw Einstein residual |
|---|---|---:|---:|
| Neutral 0.005 | 24² | 1.893009e-05 | 6.529850e-05 |
| | 32² | 7.566195e-06 | 2.590897e-05 |
| | 48² | 1.900699e-06 | 5.282730e-06 |
| Neutral 0.28 | 32² | 6.486470e-03 | 3.391927e-02 |
| | 48² | 1.631425e-03 | 9.890355e-03 |
| Charged 0.12 | 24² | 9.412798e-04 | 3.575992e-03 |
| | 32² | 3.310384e-04 | 1.039416e-03 |
| | 48² | 8.353419e-05 | 2.711527e-04 |

*Displayed residuals rounded for comparison. Full precision is retained in J.*

The finest neutral \(c=0.005\) gamma at \(R=110\) is `0.9870290799973438`. The charged \(c=0.12\) value is `0.9921322516696931`.

This addresses the previous omission of the outer extraction region. The original failed-grid overshoot cannot be uniquely diagnosed from these measurements.

The charged regulator comparison gives:

| \(c=0.12\) observable | Absolute difference |
|---|---:|
| Coulomb amplitude at 80 | 6.828388407376096e-06 |
| Gamma at 80 | 2.8902413573561603e-08 |
| Core maximum \(E/b\) | 3.203344649260753e-07 |
| Global maximum \(E/b\) | 0.01724403180794093 |

Every saved charged record satisfies the exact floating-point construction

\[
\Phi(R)=4\pi R^2J(R)
\]

at both \(R=30\) and \(R=80\).

The corrected identity is genuine. Its satisfaction follows by construction from the same interpolated local quantity.

### P51B.5 — Raw-FD throat verification

| Preparation | Required NEC integral | Identity relative error | Angular curvature |
|---|---:|---:|---:|
| Stage-A | −120537556.82991898 | 3.360456119554054e-10 | 0.25 |
| Arch2 | −943611.729509383 | 2.12319694755931e-10 | 0.25 |

I independently reconstructed both NEC integrals and relative discrepancies exactly.

The radial Christoffel derivatives use finite differences. The angular Riemann calculation explicitly supplies the intrinsic unit-sphere curvature contribution at P:3334–3338. Its zero angular error is therefore partly analytical.

The analytic exterior contributes approximately 99.74% and 99.03% of the respective integrated predictions. The small residuals provide a consistency check of the specified ansatz and extrapolation. Global exterior regularity remains conditional.

---

## 6. Control reversals and provenance

### Six control reversals

Each designated observable was independently reversed in memory, with its associated consistency fields updated where necessary.

| Control | Reversal | Reconstructed verdict |
|---|---|---|
| G1 flat gravity | Gamma set to 1 | `UNEXPECTED_SURVIVAL` |
| G2 frozen slab | Both violations set to 0 | `UNEXPECTED_SURVIVAL` |
| G3 unconfined EM | Both slopes set to 1 | `UNEXPECTED_SURVIVAL` |
| G4 uniform field | Slopes set to −4 and −2 | `UNEXPECTED_SURVIVAL` |
| G5 throat | Both required NEC integrals made positive | `UNEXPECTED_SURVIVAL` |
| G6 near-critical BI | Global \(E/b\) set to 0.94 | `UNEXPECTED_SURVIVAL` |

All six reversals invalidate the overall run.

Separately, setting the near-critical control's convergence flag false, supplying a negative Newton residual, or replacing the final step with an empty dictionary produced `INVALID_EVIDENCE`. The former solver-failure reward is repaired.

### Determinism and guard telemetry

| Check | `p51_v3_final_det1` | `p51_v3_final_det2` |
|---|---:|---:|
| Exit code | 0 | 0 |
| `limitsVerified` | True | True |
| `stderrBytes` | 0 | 0 |
| `-W error` | Yes | Yes |
| Memory limit | 32 GiB | 32 GiB |
| Swap limit | 0 | 0 |
| Resource samples | 618 | 618 |
| Maximum observed swap | 0 | 0 |
| Peak memory bytes | 1876578304 | 1972953088 |
| OOM events | 0 | 0 |

Both recorded invocations had unlimited runtime and no inactivity deadline.

Independent reconstruction established:

- Byte-exact saved JSON serialization.
- Byte-exact stdout reproduction for both runs.
- Exact reconstruction of all ten verdict rows.
- Identical canonical payloads between runs.
- No duplicate JSON keys.
- Exact Stage-C file and compact payload digests.
- Matching hashes for all six Stage-C Mathematica source files.

The complete JSON and stdout files differ because they include timings. Their substantive payloads are bit-exact.

### Verified SHA-256 values

| Artifact | SHA-256 |
|---|---|
| Script | `8d4e541279c86be64384b357fdb50d4b17c64f4d66cd92d61a4f11c601b9df5b` |
| Canonical payload, both runs | `3e86a81b607ceaaa9c6a62a6d3f1e56aedfe4daca8c4db89285df7ce88fe55a1` |
| Saved JSON | `7ab12d56a3afe7cdb548c9267dc679027506a26eef8f1e35e2910e4bef5441f3` |
| Saved stdout | `129ea1a03ffbe3d051818c4314b386784a304cf8dc61c8524aacb682230a54a7` |
| Stage-C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage-C payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |

---

## 7. Physics disposition and E06-2 boundary

The strongest surviving result is the separation between electromagnetic localization and gravitational crossover.

For physical Arch2, at \(r=149.95289043267644\), Closure B gives

\[
\gamma=0.5404550954252771,
\]

while the confined EM calculation at comparable distance gives a Coulomb normalization ratio of `0.9979348563872873`.

That is a meaningful model constraint. Four-dimensional electromagnetic behavior can emerge well inside a regime where gravitational behavior remains substantially five-dimensional.

The following questions remain open:

1. **E06-2 two-body free fall.** No independent derivation of mouth acceleration, passive gravitational mass or Newtonian universality follows from these static solutions.
2. **Physical compact-body completion.** The nonlinear Q-ball preparation uses different couplings and matter content from physical Arch2.
3. **Dynamical stability.** Static Einstein–DeTurck convergence supplies candidate equilibria. No perturbation spectrum or time evolution is computed.
4. **Gravitational shear matching.** Localized EM stress decay does not establish the full spatially varying B07 gravitational flux condition.
5. **Photon localization.** Positive regulator strength prevents exact infinite-volume zero-mode normalization.
6. **Continuum mass and constraints.** Total gravitational mass, slab binding, regulator-independent near-critical behavior and continuum Einstein accuracy require further evidence.
7. **General throat obstruction.** The conditional NEC result does not establish a theorem covering arbitrary bulk geometry or matter sectors.

## Final disposition

**NOT CLEAR — Critical 1 | High 2 | Medium 5 | Low 2.**

The revised implementation supplies credible, deterministic evidence for several restricted analytical and static numerical results. The outstanding evidence-integrity failures prevent acceptance of its aggregate six-gate certification.

The original G6 solver-failure defect is repaired. The T3 sign correction and charged stress identity are also genuine. Those improvements should be retained.

The scientific record should distinguish the surviving E06-1 observations from the still-open two-body gravitational derivation.