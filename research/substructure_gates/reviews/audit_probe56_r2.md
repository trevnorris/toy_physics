# Probe 56 · Independent Round 2 Audit

## 1. Verdict

**NOT CLEAR**

**Critical 0 / High 1 / Medium 4 / Low 2**

| Area | Assessment |
|---|---|
| Archived static infrared gravitational exchange | SCOPED CLEAR |
| Einstein reduction and residual evidence | SCOPED CLEAR |
| Multi-source real-space inversion | SCOPED CLEAR |
| Validator and evidence integrity | NOT CLEAR |
| Determinism and actual upstream pins | CLEAR |

**Scope.** Read-only audit at HEAD `0791b673bc2a20ebf5142e8733008ae735365fba`, covering `probe56_v2`, its archived results, both determinism runs, Round 1 findings, and actual upstream dependencies.

I independently checked the equations, archived arithmetic, digests, validator behavior and guard receipts. I did not replay the numerical or CAS jobs. The mandatory guard creates repository-local logs, which conflicts with strict read-only operation. Consequently, the field-level numerical residuals and quadrature samples were assessed from their implementation and archived measurements, without an independent fresh solve.

No repository files were modified. No commits were created.

**The principal scientific conclusion survives review.** The archived evidence supports conditional static infrared recovery of four-dimensional gravitational exchange. The evidence validator still accepts materially corrupted, re-signed records.

### File references

- **P56** — [Python implementation](research/substructure_gates/utils/probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening.py)
- **JSON** — [Archived results](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json)
- **OUT** — [Archived stdout](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt)
- **R1** — [Prior audit](research/substructure_gates/reviews/audit_probe56_r1.md)

## 2. Round 1 findings disposition

| ID | Disposition | Independent evidence |
|---|---|---|
| H1 | **PARTIALLY RESOLVED** | Original mutation examples are rejected. Systematic re-signed mutations still produce 162 accepted key deletions and 171 accepted Boolean substitutions. |
| H2 | **RESOLVED** | Separate operator and source scales, independent FD2 Exw, and the omitted-stress control address the original normalization concern. K4 omission increases the E22 residual by `133.7974770247676` times. P56:1312–1387, 1476–1526. |
| H3 | **RESOLVED** | Both angles and Filon now cover all three sources, both potential and slip, including scalar and Dirac Yukawa remainders. The Gaussian comparison needs a qualification described below. P56:1786–1967. |
| M1 | **RESOLVED** | Finite-transfer scalar closure is explicitly identified as a hypothesis. Both conservation components and the mixed metric variation are implemented. Scalar numerical invariance remains approximate. P56:21–26, 1078–1109, 1594–1634. |
| M2 | **PARTIALLY RESOLVED** | Shared-mass residues, a second Dirac window, free-mass factorization, and S04 qualification are present. Some diagnostics are redundant or contact-convention dependent. P56:1673–1763. |
| M3 | **RESOLVED** | Cutoff refinement, analytic tail estimate, grid comparison, and both scalar mass conventions are implemented. P56:2157–2187. |
| M4 | **RESOLVED** | K4 is explicitly classified as a prescribed, nonlocalized traceless stress control. No dust-derived S/D interpretation is assigned to it. P56:1170–1182, 2287–2294. |
| M5 | **PARTIALLY RESOLVED** | T1 now checks the contracted Bianchi identity and T5 the massive Helmholtz equation. Conditional benchmarks are identified. A scalar-source sign annotation and some overly broad proof descriptions remain. |
| M6 | **RESOLVED** | Duplicate keys, empty grids, extreme test domains and original exception cases are rejected. K5 shares one predicate. Failed-run CLI semantics reproduce correctly. |
| L1 | **PARTIALLY RESOLVED** | Separate gamma, thickness and E00 convergence evidence is present. Screening retains a two-grid sensitivity comparison at one geometry, without an independently established convergence order. |
| L2 | **PARTIALLY RESOLVED** | K1 annotation is corrected, the unused clock bound is removed, and benchmarks are qualified. Some underflowed benchmark values remain literal zeros. |

**Disposition total:** 6 resolved, 5 partially resolved, 0 wholly open.

## 3. Round 2 findings

### High

#### R2-H1 — Re-signed evidence can still pass with missing or contradictory measurements

**P56:2600–2632, 2789–2831, 2855–2887, 3011–3038, 3118–3122, 3174–3191, 3226–3259.**

I independently reconstructed both canonical digests after each mutation.

| Mutation | Attempts | Accepted as valid |
|---|---:|---:|
| Delete one nested dictionary key | 1,247 | **162** |
| Replace one numeric dictionary value with `False` | 1,079 | **171** |
| Corrupt one P56A proof predicate | 46 | 0 |
| Uncaught validator exceptions in the deletion/Boolean sweeps | 2,326 | 0 |

The following individual mutations returned `(True, True, [])`.

| Minimal mutation | Consequence |
|---|---|
| `K1["rows"] = [K1["rows"][0]] * 3` | Three purported momentum measurements collapse to one. CLI exits 0. |
| `K1["rows"][0]["gww_rel_res"] = -999` | Impossible constraint residual accepted. |
| `q_scan[0]["q"] = False` | Invalid physical momentum accepted. |
| `background_cross_check["H_face_proper"] = -1` | Negative proper thickness accepted. |
| Scalar `E00_rel_src = 0` | Contradicts its nonzero operator-normalized residual. |
| Scalar `cons_err_fd4 = 100` | Gross normal-conservation failure leaves G2 passing. |
| Dirac metadata `mD0 = 100` | Contradicts the background mass and displayed upstream agreement. |
| `window_B_qs = [1,1,1]`, copy Window A mass, set shift to zero | Degenerate sensitivity experiment accepted. |
| Set both `live_qmax50` values and their grid difference to zero | Contradicts the independently stored surface-screening row. |
| `analytic_yukawa_tail_qmax50_rel = -42` | Impossible analytic tail accepted. |
| Multiply final `ht_pk` by `0.9` | A 10% tensor-amplitude inconsistency passes the absolute tolerance. |
| `gamma_massless_alpha0p1 = 1` | Contradicts the archived Cassini excess. |
| `key_diagnostics["gauge_overlap_rel_change"] = -1e-15` | Negative diagnostic accepted. |

The last-radius tensor inconsistency is particularly important. At amplitudes around \(3\times10^{-15}\), the absolute tolerance `1e-15` permits substantial relative errors.

**Required correction.** Enforce complete nested schemas, independently cross-link redundant measurements, establish canonical K1 and resonance grids, use dimensionally appropriate tolerances, and check every conservation quantity relevant to a passing gate.

### Medium

#### R2-M1 — Provenance and stdout certification remain incomplete

**P56:117–118, 2563–2579, 2600–2632, 2710–2717, 3256–3259, 3438–3449.**

Re-signed mutations accepted include:

- NumPy version `"999.0"` and Python version `"0.0.0"`.
- Missing `upstream_pins.errors`.
- An additional `runtime_s` object inside upstream provenance.
- Empty scalar-closure, spectral and K4 qualifications.
- Arbitrarily changed proof classifications.
- Integer `1` replacing a Boolean gate result.

Version checks establish syntactic plausibility only.

The validator also checks whether `format_stdout` returns a sufficiently long string. It does not compare an accompanying stdout archive. A classification containing an unpaired Unicode surrogate passed validation and subsequently raised `UnicodeEncodeError` during UTF-8 encoding.

The genuine archived stdout itself reproduces byte-for-byte.

#### R2-M2 — Filon and contour inversions use different source smoothing

**P56:1829–1853, 1899–1932, 1943–1967.**

The contour evaluates the point-source transform. Filon applies

\[
G(q)=\exp(-q^2r_s^2/4),
\qquad r_s=0.0003\,\ell_{\rm eff}.
\]

The Gaussian-matched pole and Yukawa restorations are internally correct. However, the final comparison includes physical smoothing differences.

For a massive Yukawa contribution at \(r\gg r_s\), the fractional modification is

\[
\exp(m_b^2r_s^2/4)-1.
\]

I obtain:

| Channel | Gaussian modification |
|---|---:|
| Scalar | `0.0001543461161801189` |
| Dirac | `0.00015750044817390205` |

At \(r/\ell_{\rm eff}=0.1\), the predicted Dirac fractional change including its Yukawa weight is `0.00015746415387699658`. The archived Filon difference is `0.00015747021348462868`.

The agreement is excellent. It also establishes that the quoted discrepancy primarily measures source smoothing at that radius.

**Required qualification.** Describe this as a finite-width cross-check. A pure quadrature-error comparison requires matching the contour smoothing or extrapolating the Filon width toward zero.

#### R2-M3 — Scalar resonance diagnostics depend on the contact convention

**P56:1084–1095, 1678–1707, 1722–1763, 2431–2436.**

The new analytic contact subtraction is mathematically justified. Its effect on the reported diagnostics requires explicit separation.

Using the archived Round 1 determinism output as a baseline, I recovered a constant shift in all four normalized scalar samples of approximately `25607060.51220834`.

| Diagnostic | Round 1 | Round 2 |
|---|---:|---:|
| Scalar fitted \(m_b^2\) | `0.0001681900094878657` | `0.00016819000948786433` |
| Scalar fitted residue | `3273.8726269962276` | `3273.872626996182` |
| Scalar held-out relative error | `0.013199417329471717` | `0.002490560059267429` |
| Scalar held-out absolute error | `78608.29505414236` | `78608.29505418614` |
| Raw rank-1 ratio at q1 | `0.9899011945853404` | `0.4308673566042579` |

The apparent improvement in held-out relative agreement comes from the shifted denominator. The underlying absolute prediction error is essentially unchanged.

Furthermore, the shared-mass residue diagnostic is algebraically identical to the difference diagnostic because the common inverse-propagator difference cancels:

\[
\frac{(\Delta y_X/\Delta F)^2}
{(\Delta y_D/\Delta F)(\Delta y_S/\Delta F)}
=
\frac{\Delta y_X^2}{\Delta y_D\Delta y_S}.
\]

G3 therefore counts the same factorization constraint twice. Window B also archives its fitted mass without the three input ordinates required to reconstruct it independently.

**Required correction.** Archive the contact coefficients and Window B samples. Report contact-independent residuals and a genuinely independent common-mass prediction check.

#### R2-M4 — Momentum-space output obscures the photon/coincident distinction

**P56:1548–1587, 2415–2423, 3329–3334.**

The printed WarpPeak momentum scan uses the coincident matter profile. The infrared gate uses the physical photon profile, while the ultraviolet gate switches to the coincident profile.

At \(q/k_{\rm eff}=200\):

| Observable | Coincident | Physical photon |
|---|---:|---:|
| Gamma | `0.5028037846184665` | `0.30772979783187693` |
| S/D | `-0.0012438015959075344` | `0.09801729301516438` |

Both values follow from the stored overlaps. The distinction is physically meaningful because the transverse sampling profiles differ.

The infrared conclusion survives. The near-\(1/2\) ultraviolet result requires an explicit coincident-profile qualification.

### Low

#### R2-L1 — T1 scalar-source annotation has the opposite sign

**P56:516–540.**

Line 517 states that the displayed scalar operator equals \(-J_\sigma\). With the implemented conservation convention,

\[
\nabla_M T_{\rm matter}^{M}{}_{w}=J_\sigma s_0',
\]

the implemented Bianchi identity implies

\[
\delta E_\sigma=+J_\sigma
\]

when the Einstein residuals vanish.

The algebra at lines 528–535 has the correct relative sign. The explanatory annotation should be corrected.

The section heading at line 371 also still describes all six checks as first-principles proofs, despite the more accurate individual classifications.

#### R2-L2 — Underflow remains represented as an exact zero in some benchmarks

**P56:2195–2218; JSON:1162–1187.**

The logarithmic Eöt-Wash suppression is now archived correctly. The MICROSCOPE orbital quantities remain `0.0` for both regimes, and the GUT-scale gap quantities also underflow.

The independently calculated logarithmic orbital suppressions are approximately \(-2.993\times10^{33}\) and \(-6.683\times10^{11}\).

These are negligible positive model predictions. Retain logarithmic values or explicit underflow metadata.

## 4. Independent verification summary

### 4.1 Einstein equations and convergence

I independently reduced the mixed-index field equations using the metric and stress conventions in T1.

Writing \(P=q^2e^{-2A}\), the relevant combinations give

\[
\chi=\Psi-\Phi-\frac{e^{2A}p_\perp}{Mq^2},
\]

\[
h_T''+4A'h_T'-Ph_T
=\frac{\rho+p_{\rm iso}+p_\perp}{2M},
\]

\[
Ks_0'\delta\sigma
=M(3A'\chi-\Phi'+2\Psi')+Q_w.
\]

The \(E_{ww}\) reduction gives the stated \(3M/2\) multiplier on the scalar Sturm–Liouville equation. I found no production sign or factor error in these reductions.

**Archived \(N=1441,\ q=k_{\rm eff}\) residual maxima across all four sources**

| Equation | Operator normalized | Source normalized |
|---|---:|---:|
| E00 | `3.288485798870649e-07` | `0.0037363468965576226` |
| E11 | `3.006550251992157e-07` | `0.0037369939210077003` |
| E22 | `3.006550445629254e-07` | `0.0037369939205211334` |
| Eww | `0.0005246735094548674` | `0.003737334980778953` |
| Exw FD2 | `0.00014234524186214142` | Separate constraint scale |

The Exw check uses independently reconstructed central differences of \(\Phi,\Psi\). It has its own normalization. A separate source-normalized Exw measurement is absent.

The archived E00 operator/source products agree to within `1.0842021724855044e-19`.

**K4 stress omission**

- With \(p_\perp\): `0.0037369939205211334`
- Without \(p_\perp\): `0.5000003582226226`
- Jump: `133.7974770247676`
- Omitted algebraic E11–E22 residual: `0.5000000000000001`

The negative control is discriminating.

**Convergence**

| Quantity | Grids | Independently recovered order |
|---|---|---:|
| WarpPeak E00/operator | 541 → 721 | `3.942055862565858` |
| WarpPeak E00/operator | 721 → 1441 | `3.8682475105749603` |
| WarpPeak photon gamma | 361 → 541 → 721 | `2.1709995083828866` |
| Proper thickness | 361 → 541 → 721 | `2.1583346929562723` |

For the unequal three-grid spacing, I solved

\[
\frac{1.5^p-1}{1-0.75^p}
=\frac{|u_{361}-u_{541}|}{|u_{541}-u_{721}|}.
\]

The results support separate second-order observable convergence and approximately fourth-order E00 residual convergence.

### 4.2 Analytic UV contact term

**P56:1084–1095, 1238–1293.**

For Scalar_Z4_Ground, \(p_\perp=0\). The leading large-\(q\) expansion is

\[
h_T=\frac{h_1}{q^2}+O(q^{-4}),\qquad
S=\frac{S_1}{q^2}+O(q^{-4}),
\]

with

\[
h_1=-\frac{e^{2A}}{2M}(\rho+p_{\rm iso}),
\]

\[
S_1=\frac{e^{2A}}{3M}
\left[\rho+3p_{\rm iso}+2p_w
-4(4A'+r'/r)Q_w\right].
\]

Consequently,

\[
\delta\sigma=
\frac{Q_w}{Ks_0'}+
\frac{M(3A'S_1+h_1'+3S_1'/2)}
{Ks_0'q^2}+O(q^{-4}).
\]

Substitution into the source overlap produces precisely the additional constant implemented as `c0_uv_sc`.

**Conclusion:** The leading interior PDE asymptotics support the new constant. Its inverse Fourier transform is a pure \(\delta^{(3)}(\mathbf r)\) distribution. The accompanying \(q^2\) polynomial contributes a derivative of that distribution. Both vanish away from coincidence in the unsmoothed continuum transform.

Independent archive comparisons give:

- The entire momentum-space `q_scan` is unchanged from v1.
- The inferred additional contact coefficient is approximately `6.138228935660507`.
- Maximum relative change in the scalar contour potential is `1.7404150289826279e-15`.
- Dirac contour potentials are unchanged.
- The scalar finite-gap screening result changes by approximately `1.319476703676159e-06` relatively.

This supports contact locality and numerical stability. The archive does not contain the raw high-\(q\) sequence needed to certify the full discrete asymptotic limit independently.

### 4.3 Multi-source dual inversion

The cubic Filon formula at P56:1855–1883 has the correct four integration-by-parts terms for a piecewise cubic interpolant. The complex contour includes the correct squared rotation factor from \(q\,dq\).

I independently reconstructed the following maxima from every archived comparison row.

| Source | Angle \(\lvert\Delta\gamma\rvert\) | Angle relative \(\Phi\) | Filon \(\lvert\Delta\gamma\rvert\) | Filon relative \(\Phi\) |
|---|---:|---:|---:|---:|
| WarpPeak | `1.97908e-12` | `1.16967e-12` | `3.25120e-07` | `3.68174e-06` |
| Scalar | `4.09851e-10` | `2.95511e-10` | `9.68057e-05` | `7.32950e-05` |
| Dirac | `3.68206e-08` | `2.06548e-08` | `3.53320e-05` | `1.57470e-04` |

Angle comparisons cover all nine radii. Filon columns use the declared \(0.1\le r/\ell_{\rm eff}\le100\) gate interval.

Across all nine radii, the largest Filon relative potential discrepancy is `0.0004382700549897669`, still below `1e-3`.

### 4.4 Proper thickness and gauge invariance

The face construction at P56:934–938 correctly uses continuous BVP interpolation and separate Brent roots,

\[
s(w_L)=-SB/2,\qquad s(w_R)=SB/2.
\]

The archived face separation is `12.465773381227947`.

The implemented thickness functional,

\[
\delta\ln H=
\frac{1}{w_R-w_L}
\int_{w_L}^{w_R}
\left[\chi-\left(\frac{\delta\sigma}{s_0'}\right)'\right]dw,
\]

uses consistent discrete differentiation and cubic-spline integration.

The scalar conservation equations give the expected overlap variation

\[
\delta I=-\partial_w(e^{4A}p_w\eta)
\]

after including the positive mixed-metric contribution \(q^2e^{2A}Q_w\eta\).

| Gauge observable | Recomputed relative change |
|---|---:|
| Closure B overlap | `1.156118026028779e-16` |
| Scalar Z4 overlap | `6.558552438151683e-07` |
| Proper thickness | `2.3419835751831366e-12` |
| Naive point potential | `0.31987591484492994` |

The thickness cancellation is algebraically exact with the same discrete derivative, subject to roundoff. **Scalar overlap invariance is numerically approximate.** Its residual is consistent with finite-grid conservation and quadrature errors.

### 4.5 Breathing resonance

Independent three-point reconstructions agree with the archived fits to floating-point precision.

| Channel | Archived \(m_b^2\) | Held-out relative error |
|---|---:|---:|
| Dirac | `0.00017162699492955676` | `7.103820133523183e-07` |
| Scalar | `0.00016819000948786433` | `0.002490560059267429` |
| Cross | `0.0001716166326796102` | `3.8852040708124e-05` |

- Dirac W02 relative difference: `9.397922031301353e-06`.
- Scalar W02 relative difference: approximately `0.02001669`.
- Dirac window sensitivity: `1.3913430012614233e-06`.
- Shared-mass rank-1 ratio: `0.9969833059806464`.
- Free-mass residue rank-1 ratio: `1.030190471386579`.

The [Stage C2 archive](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json), lines 140–149 and 292–295, explicitly limits W02 to finite Dirichlet domains. Probe 56 preserves that qualification. Infinite-domain spectral isolation remains open.

### 4.6 Extended-body screening and controls

The exact uniform-ball force ratio follows from

\[
\frac{F_Y}{F_N}
=\alpha^2\frac{3(x\cosh x-\sinh x)}{x^3}
(1+x+y)e^{-x-y},
\]

where \(x=mR,\ y=md\).

All nine archived Dirac analytic rows agree with this independent expression to relative floating-point differences below `2.1e-15`.

| Screening diagnostic | Verified value |
|---|---:|
| Analytic Yukawa tail at cutoff 5, \(mR=50\) | `0.0016686900522158747` |
| Analytic Yukawa tail at cutoff 50 | `0.0001668693831074467` |
| Live cutoff change | `0.0015476025208924263` |
| Live 541–721 grid difference | `3.682747901496448e-06` |
| Scalar common-mass discrepancy | `0.030386780975904453` |
| Scalar channel-specific discrepancy | `0.00029175984298975065` |

The remaining analytic Yukawa tail estimate exceeds the reported \(mR=50,d=0\) live-versus-T5 discrepancy of `0.00013094879745042452`. Therefore, the surface comparison supports the declared tolerance without establishing precision beyond the residual cutoff uncertainty.

All five controls have the intended conditional behavior.

| Control | Independent assessment |
|---|---|
| K1 | Flat 5D slip maximum error `1.524989184931158e-06`. Corrected matrix annotation agrees with the equations. |
| K2 | Frozen constraint ODE is consistent. Archived Eww violation is `5472.544498058412` times its scale. |
| K3 | Both off-peak preparations exhibit unit relative boundary leakage. |
| K4 | Active mass `1.9999757866576775`, gamma `0.5000181226534646`. Correctly qualified traceless preparation. |
| K5 | Massless scalar gamma `-0.999389289225018`, Cassini benchmark excess `86929.96909673991`. Shared thresholds are consistent. |

T5's massive Gaussian expression satisfies the radial Helmholtz equation with the correctly normalized Gaussian source. The illustrative benchmark scale conversions and surface ratios reproduce independently.

### 4.7 Determinism, guard receipts and provenance

**Both determinism runs pass the requested reproducibility checks.**

| Check | Result |
|---|---|
| Independently reconstructed payload digest | PASS |
| Independently reconstructed envelope digest | PASS |
| Run A versus B non-runtime JSON bytes | Identical |
| Run A versus B non-runtime stdout bytes | Identical |
| Both regenerated stdout archives | Byte-exact |
| Guard and child exit codes | `0 / 0` |
| `limitsVerified` | `true` in both |
| Memory cap | `17179869184` bytes |
| Swap cap and observed swap | `0` |
| Resource samples | 28 per run |
| stderr bytes | `0` in both |
| Runtime deadline | Infinity |
| AST assertions | 0 |
| RNG imports/calls | 0 |

**Payload SHA-256**

```text
7b8945d22d0467abf8afc12b6b22e299386cab1843dfbc4e2924a732bd4c8cfa
```

**Envelope digest**

```text
2be41bf49210b56ea67484f8482ef8c1aad2d3a7791896d10d9e05b227068253
```

**Failed-run CLI semantics**

| Preparation | Exit |
|---|---:|
| Canonical archive | 0 |
| Duplicate JSON key | 1 |
| Consistently re-signed failed run | 1 |
| Same failed run with `--allow-failed-run` | 0 |
| Re-signed duplicated K1 grid | **0 — bypass** |

**Upstream discrepancy.** The three upstream filenames supplied in the audit request do not exist in this checkout or HEAD. P56:81–89 pins different files, consistent with the Round 1 report.

I verified the actual dependencies against disk, HEAD and their cited commits.

| Actual dependency | Commit | SHA-256 prefix | Result |
|---|---|---|---|
| [Probe 54 script](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py) | `6d8a2d011` | `57dab23c58eda121` | Exact |
| [Probe 54 results](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json) | `6d8a2d011` | `7f205fe697b02fcf` | Exact |
| [Stage C2 results](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json) | `d459bf9c5` | `4b49ff9425d7b34e` | Exact |

All three actual upstream paths have clean targeted Git status. The Probe 54 payload digest also recomputes exactly. Probe 56 and its archived outputs remain untracked.

The academic framing is substantially improved. The remaining concerns are the proof-heading overstatement, contact-sensitive diagnostics, and observable labeling identified above.

---

## Final disposition

Retain the archived static M-G3 result as conditional numerical evidence.

At \(q/k_{\rm eff}=10^{-4}\), I independently recovered the physical-photon WarpPeak values

\[
\boxed{\gamma=0.9999999498910492,\qquad
S/D=-0.1666666541394286.}
\]

I found no production hardcoding of either target and no demonstrated failure of the archived infrared result.

**Clearance remains withheld because evidence integrity is materially incomplete.** The remaining physics qualifications concern interpretation and numerical certification. E01, S02, S03, S04 and E06-2 remain open. The static calculation supplies no independent derivation of dynamical two-body Newtonian free fall.