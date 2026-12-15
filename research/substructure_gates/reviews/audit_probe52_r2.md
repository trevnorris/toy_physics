# Probe 52 (`probe52_v2`) — Independent Round 2 audit

**Verdict — NOT CLEAR**  
**Severity count — 0C/4H/5M/4L**

The revised probe substantially improves the SR calculation, graph normalization, physical slab background and epistemic labeling. However, the breathing-mode eigensolver implements the wrong warp factor, the screening calculation does not produce the claimed differential acceleration, and materially contradictory evidence still passes validation.

All eight SHA-256 digests and both archived determinism runs verified.

## 1. Scope and evidence

Repository HEAD was `8d8e68e593dd65412c760ea929d74d476cd7a944`. Probe 52 is an uncommitted working-tree artifact. No repository files were modified.

All line references below use these paths relative to `/var/projects/toy_physics/`.

| ID | File |
|---|---|
| S | `research/substructure_gates/utils/probe_3d_stage3_gravity_mechanism_showdown.py` |
| J | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_results.json` |
| O | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_stdout.txt` |
| R | `research/substructure_gates/reviews/audit_probe52_r1.md` |
| C | `research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json` |
| P | `research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json` |
| B | `research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl` |
| D | `research/substructure_gates/utils/probe_3d_stage3_e06_1_live_5d_slab_compact_body.py` |

I used independent analytical checks, closed-form wave propagation, saved-data reconstruction and in-memory mutation testing. I did not replay the guarded production jobs or launch a replacement BVP/eigensolver. The guard requires new repository-local logs (`scripts/s11c_guarded_run.py:472–487`), conflicting with the read-only audit. Consequently, I distinguish independently reproduced measurements from inspected implementation and archived results below.

## 2. Round 1 closure

| R1 finding | Round 2 disposition | Assessment |
|---|---|---|
| H1 | **OPEN** | Improved observables, incorrect eigenoperator and screening response, missing source coupling. |
| H2 | **CLOSED** | Genuine action-normalized energy and momentum. Independent propagation agrees. |
| H3 | **PARTIAL** | Conditional tiers and four seams are present. Some necessity claims and G5 remain unsupported. |
| H4 | **OPEN** | All nine original mutations prevent a passing report. Fresh contradictions still pass all four functions. |
| M1 | **OPEN** | Original exceptions fixed. Fresh reproducible exceptions remain. |
| M2 | **CLOSED in finite-graph scope** | Cosine normalization, fixed density and second momentum implemented. |
| M3 | **PARTIAL** | Centering, enlarged domain, independent WKB and flash timing improved. Backward photon content persists. |
| M4 | **CLOSED in benchmark scope** | Static null-cone interpretation is explicit. Dynamical encounter remains open. |
| M5 | **CLOSED for background matching** | Physical Arch2 parameters and Probe 51 equations restored. Perturbed-solve certification remains incomplete. |
| L1 | **PARTIAL** | Most overclaims removed. Several residual reporting defects remain. |

## 3. High findings

### H1 — The numerical breathing-mode operator contradicts T6

**S520–546, 1805–1820, 3256–3268; J94–100, 556–565.**

The symbolic derivation correctly obtains

\[
\Phi''+(2A'-2r'/r)\Phi'
 +(4A''-4A'r'/r)\Phi
 +m^2e^{-2A}\Phi=0,
\qquad r=\chi_0'.
\]

Defining \(L\) as the negative of the first three terms gives

\[
L\Phi=m^2e^{-2A}\Phi
\quad\Longrightarrow\quad
e^{2A}L\Phi=m^2\Phi.
\]

S1814 and S1817 instead implement

```python
M_even = np.exp(-2.0 * a_vec)[:, None] * L_even
M_odd = np.exp(-2.0 * a_vec)[:, None] * L_odd
```

**The exponent has the wrong sign in both parity sectors.**

The archived refinement is arithmetically correct.

| Quantity | Saved value |
|---|---:|
| \(m_{401}\) | 0.03301229379300467 |
| \(m_{501}\) | 0.033012189722375934 |
| Absolute difference | 1.0407062873279971e-07 |

This establishes grid agreement for the implemented operator. It cannot certify the T6 operator.

The independently committed Stage-C calculation uses a symmetric scalar Sturm–Liouville formulation at B302–315, 1477–1484. C815–829 records even \(m^2=0.0010902651549399938\) and odd \(m^2=1.0385335992078473\). J556–560 records `0.0010898115414756542` and `1.0425811853162945`. Different discretizations preclude interpreting these discrepancies alone as the warp-factor error. The algebra establishes the defect directly.

Additionally, S1815–1818 discards imaginary eigenvalue components without checking them. The finite-domain second even eigenvalue is labeled `even_continuum_m2` without an infinite-domain spectral demonstration.

**Required correction:** Resolve the correct generalized eigenproblem, check eigenpair residuals and reality, and establish boundary/domain sensitivity before using the mass in G5.

### H2 — The Yukawa calculation screens a potential instead of an acceleration

**S1915–1930, 3030–3035, 3267–3268; J654–666; O31.**

For a point-source Yukawa potential proportional to \(e^{-mr}/r\), the corresponding force attenuation relative to \(1/r^2\) is

\[
F_{\rm rel}=(1+mr)e^{-mr}.
\]

The script uses only \(e^{-mr}\).

Using its own saved mass and normalization gives

| Quantity | Result |
|---|---:|
| \(mr\) | 264.0983504197216 |
| Saved potential attenuation | 2.0116097548312142e-115 |
| Saved conditional \(\eta\) | 3.9084151420052594e-118 |
| Corrected point-force \(\eta\), same assumed coupling | 1.0361144069010563e-115 |

The point-source threshold still passes under those assumptions. The **shell** interpretation has a materially different outcome.

For a thin spherical shell of radius \(R\), the exterior force acquires an additional factor \(\sinh(mR)/(mR)\). At \(r=R^+=1000H\), the same normalization gives approximately

\[
\eta_{\rm shell}=0.0009751429724748236.
\]

This counterexample uses linear theory alone. Deferring nonlinear extended-body screening to M-G3 does not resolve it.

**Required correction:** Specify source geometry and separation, differentiate the Yukawa potential, and withdraw the shell-safety interpretation.

### H3 — The material derivative is substituted for the gravitational response

**S555–558, 1751–1756, 1901–1926, 3296–3299; J567, 654–663, 968.**

The physical BVP calculates a slope along an \(\epsilon\)-dependent family of backgrounds,

\[
p=\frac{d\ln I_\gamma}{d\ln H}=0.9475557387413465.
\]

For \(\alpha\propto I_\gamma^{-1}\), the gravitational observable requires

\[
\left|\frac{d\ln\alpha}{d\Phi}\right|
=p\left|\frac{d\ln H}{d\Phi}\right|.
\]

S1921 silently sets the second factor to unity. T6 retains this independent coefficient symbolically as `cH_s`.

Moreover, the background calculation retunes \(\Lambda_5=-2k_{\rm AdS}^2/\kappa_5\) as the profile changes. This derivative does not establish the sourced response at fixed microscopic laws.

I independently reproduced the approximate Damour–Donoghue charge difference `0.0020504641851439294` and the assumed-response \(\eta=0.001942929105716729\). The charge formula is the reduced approximation in [Damour–Donoghue, Eq. 88](https://arxiv.org/pdf/1007.2792), rather than the full Eq. 76.

Candidate 2's numerical violation factors and Candidate 4's screening safety remain conditional on an unmeasured coupling. G5 should remain physically unevaluated until that response is established.

### H4 — Fresh contradictory records pass all four validation functions

**S2420–2452, 2525–2532, 2581–2598, 2890–2897, 2954–2979, 3149–3158, 3280–3289, 3412–3480.**

Each mutation below was applied independently to a fresh copy of J. I recomputed `payload_sha256` and enabled `check_live_script=True`.

Every example returned **True / True / True / True** for evidence validity, derived `run_valid`, envelope validity and passing stdout.

| Reproducible mutation | Accepted contradiction |
|---|---|
| Set rest `energy_per_action_rat=1.001`, corresponding error `0.001` and invariant error `0.002001` | A quantity divided by itself differs from unity. |
| Set rest `clock_rat_meas=1.002` and `clock_abs_err=0.002` | Same normalization identity violated. |
| Set rest `n_phase_samples=20` | The fixed preparation produces exactly 60. |
| Set live slab `i_tot=100` | Pinned Probe 51 value is `4105.073121453266`. |
| Multiply warped \(r=4000\) `kk_term` by 10 and recompute its gamma | Gamma becomes `0.6354217810606616`, versus archived `0.8939437220379062`. |
| Set DetourOnly `apple_fall_rat=1` and `gamma_eff=photon_bend_vs_1x_wkb-1` | The passing matrix still claims resting apples float. |
| Add `0.5` to flat-320 and all five corresponding photon \(y\) endpoints | Flat reflection symmetry is violated while every difference survives. |
| Change M-G3's description to declare screening and light–light dynamics conclusively solved, retaining its prefix | Formatter still reports an open seam. |

These are semantic false accepts. Rehashing is sufficient to preserve the passing report.

## 4. Medium findings

| ID | Location | Finding |
|---|---|---|
| M1 | S2070–2085, 2891, 3030–3033 | **Unhandled exceptions.** `h_grad_e=-100` raises `OverflowError: math range error` through all four functions. The rejected thickness is reused in `exp`. An in-memory `n_half=10**5000` raises `ValueError` during diagnostic formatting. |
| M2 | S3443–3457 | **Warning-policy bypass.** Rehashed `["error","i::RuntimeWarning"]` and `["error"," ignore::RuntimeWarning"]` pass. Python interprets both as ignore filters. Empty options and version strings `"BAD"` also pass. |
| M3 | S1915–1927, 3015–3016; O31 | **Experimental attribution.** [Lange et al.](https://arxiv.org/abs/2010.06620) report \(14(11)\times10^{-9}\), not the attributed \(2.4\times10^{-7}\). [MICROSCOPE](https://doi.org/10.1103/PhysRevLett.129.121102) reports \([-1.5\pm2.3_{\rm stat}\pm1.5_{\rm syst}]\times10^{-15}\). `3.0e-15` is an approximate comparison scale without a stated confidence convention. |
| M4 | S945–959, 970–975 | **Residual backward photon content.** Local \(-c\partial_x\phi\) initialization does not select the exact forward branch of a two-dimensional dispersive packet. Independent flat spectral decomposition gives backward energy fractions approximately `6.29e-5` and `6.10e-5` at 320 and 400. The diagnostic energy also uses a first-derivative square inconsistent with the second-derivative stencil. |
| M5 | S1765–1795, 1901–1908, 1935–1942, 2912–2922 | **Perturbed solves lack convergence certification.** Newton exhaustion returns a result. Only the nominal 401 residual is retained and validated. Neither perturbed background nor the 501 background retains its residual in J. The reported derivative cannot be reconstructed independently from the saved endpoints. |

## 5. Low findings

| ID | Location | Finding |
|---|---|---|
| L1 | S755–759 | `momentum_rel_drift` divides by initial energy. Label it energy-normalized momentum drift. |
| L2 | S1509–1510, 3590–3591; O22 | Printed momentum ratios `3.08` and `3.29` are ratios of static-subtracted responses. The displayed stiffness ratios are `0.7693161621667636` and `0.8229011103016579`. |
| L3 | S1992–1993 | The transverse BI expression applies to a pure electric background. A transverse magnetic background instead gives \(1/\sqrt{1+(B/b)^2}\). See [Eqs. 29 and 35](https://arxiv.org/pdf/2204.09040). |
| L4 | S3345–3351, 3387, 3621–3623 | Partner necessity exceeds what the selected controls establish. O31 also labels the screened Eötvös parameter as `cond_lin_yukawa`, obscuring its distinction from the attenuation factor. |

## 6. Independent numerical verification

### SR and wave benchmarks

I independently evaluated the closed-form discrete Fourier/Verlet propagator for the centered Gaussian, including the circular centroid, interpolated comoving phase and action-normalized conserved quantities.

Across all five preparations, discrepancies from J110–205 were below \(2.5\times10^{-15}\) for the measured velocity, clock, energy and momentum ratios.

| Diagnostic | Verified saved maximum |
|---|---:|
| Clock error | 0.002758965596171281 |
| Energy/action error | 0.0029405806489219977 |
| Momentum/action error | 0.006355214078231586 |
| Normalized invariant error | 0.003955959306344958 |
| Energy drift | 3.9449992403055714e-08 |
| Action drift | 1.2335337016534782e-16 |
| Energy-normalized momentum drift | 1.148063369159787e-16 |

The \(N_w=48,\ k_x/k_w=0.90\) independent reconstruction gives clock `0.7432867826149533` and energy ratio `1.344242966342292`, agreeing with J214–220.

The invariant approaching unity is explicitly normalized by the squared rest energy per action. The unnormalized dimensionful invariant need not equal one.

**Photon and clock checks.** S764–769, 838–871, 884–899 and J223–334.

- Independent straight-ray integration gives \(\Delta x=-0.07690204593503093\) and \(\Delta y=-0.06600475271561038\).
- All five raw endpoint reconstructions agree within \(7.2\times10^{-15}\).
- All five static flash transit and discrete inter-arrival calculations agree within \(1.8\times10^{-15}\).
- Independent flat propagation gives \(x_{320}=57.67638228436651\), \(x_{400}=57.69521759365404\).
- ShrinkBoth refinement differences are `0.003356337935339848` for bending and `0.0037277205065269214` for longitudinal displacement.

The fixed-time proxy interpretation is appropriate. The static flight delay cancels from successive arrival intervals, so this remains a prescribed-lapse clock check.

**Light–light benchmark.** S984–1071, J336–344. Independent flat propagation gives `0.9816643647861705c`. The measured antiparallel/starlight ratio reconstructs as `3.9529921129185523`. The null roots and static benchmark are sound within their stated scope. A dynamical encounter remains open.

### Graph and physical background

**Graphs — S1395–1438, 1485–1511, 1537–1606; J347–543.**

The corrected normalization is implemented consistently,

\[
M=\frac{2\Pi(q)-\Pi(0)}{q^2},
\qquad M_{\rm gm}=\frac{2\Pi_{\rm gm}}{q^2}.
\]

The second volume uses `L=8.012999697873322`. Both densities agree within floating-point roundoff. Independent reconstruction of all ensemble means and standard errors agrees within \(1.8\times10^{-18}\).

The two-momentum response ratios are `3.0772646486670543` and `3.2916044412066316`. These are single-seed results. Continuum isotropy and thermodynamic scaling remain unestablished.

The compression measurement and bosonic-only Peierls scope are now correctly identified.

**Arch2 — S1687–1803; D1845–1964; C593–615; P281–293; J546–567.**

The physical background equations match Probe 51, including the nonminimal kinetic factor, warped scalar potential and tail integration.

| Quantity | Probe 52 | Probe 51 |
|---|---:|---:|
| \(\kappa_5\) | 0.00290025582359392 | Identical |
| \(H\) | 8.000000002292609 | Identical |
| \(\ell_{\rm AdS}/H\) | 512.1341884894247 | Identical |
| \(I_\gamma\) | 8.380116342670222 | Identical |
| ODE residual | 2.6486206958675935e-13 | Identical |

The agreement is genuine shared-equation reproduction. The RS2 benchmark no longer accepts unused `i_tot`. The saved physical \(\epsilon\)-variation slope is `0.9475557387413465`, subject to H3 and M5.

## 7. Adversarial validation results

I reran the nine H4 mutations at R116–124, adapting renamed v2 fields, alongside the original M1 triggers.

Here `T` and `F` represent evidence validity, matrix `run_valid`, envelope validity and passing stdout, respectively.

| Mutation | Result |
|---|---|
| Corrupt pinned P51 extracts | `FFFF` |
| Scale both Green terms at 150 | `FFFF` |
| Zero KK term and set gamma to one at 4000 | `FFFF` |
| Corrupt WKB bending reference | `FFFF` |
| Set flash transit to five | `FFFF` |
| Set Shapiro-320 to 1.5 | `FFFF` |
| Set Candidate 2 plus curvature to 0.5 | `TFFF` |
| Change crystal cross sign and flag | `TFFF` |
| Replace seam descriptions with 21 X characters | `FFFF` |
| Zero both warped Green terms | `FFFF` |
| Set all energy-error fields to `None` | `FFFF` |
| Set all energy-drift fields to `False` | `FFFF` |
| Mixed integer/string extra keys | `FFFF` |
| Extra module key | `FFFF` |
| `ignore::RuntimeWarning` | `TTFF` |

The last mutation concerns outer provenance, outside the evidence functions' inputs. The two `TFFF` outcomes demonstrate that evidence integrity alone still accepts those contradictions.

The fresh structural sweep exercised **11,723 mutation cases**, covering missing and extra keys, malformed containers, Boolean substitutions, nonfinite numbers, oversized integers and scalar replacements. The sweep found the negative-thickness exception. Separate targeted semantic testing produced the false accepts documented in H4.

**Zero false accepts and zero unhandled exceptions are both disproved.**

## 8. Determinism and provenance

All eight independently recomputed SHA-256 values match.

| Digest | SHA-256 |
|---|---|
| Script | `88c4fb62996b8bbd9654da7f7de6a3b5263b7ff2df7bd01aa77252f5c9028149` |
| P52 payload | `582786c7ab6f9679e292255e65d3dee90f4569bc2ec5d8e69d89cdb0ce8fc9ad` |
| Stage C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage C payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Stage C extract | `0409299a26a277dfbb812e6d513997fa8e3240ce5efe4433f3848905dec12bb7` |
| Probe 51 file | `063ca945452496c647ee25cc998056ed9e74ae6a9aa80263f9091d7ea3fff0bc` |
| Probe 51 payload | `fc3b913e2b7b5733a4736c780708acc6a2e09223f6aada581e49df2933ff9b04` |
| Probe 51 extract | `f0e9e0f8f79e02ed1edb9671624a10bbda0317321d07191d280f82488d55f6ea` |

Both upstream JSON files match Git HEAD byte-for-byte. Their relevant solver sources match their recorded script hashes.

I inspected all requested files in `_scratch/s11c/p52_v2_det1/` and `_scratch/s11c/p52_v2_det2/`.

| Guard check | det1 | det2 |
|---|---:|---:|
| Exit code | 0 | 0 |
| Stderr bytes | 0 | 0 |
| Limits verified | true | true |
| Memory cap | 16 GiB | 16 GiB |
| Swap maximum | 0 | 0 |
| Exclusive CPUs | 0–7 | 0–7 |
| RuntimeMaxUSec | infinity | infinity |
| Guard wall seconds | 66.93022331409156 | 65.72563407942653 |

Evidence resides in both directories' `outcome.json:2–11`, `effective-limits.json:2–31`, `child-outcome.json:2–5`, `limit-validation.json:2–34`, `duration-validation.json:2–8` and `invocation.json:2–46`.

No configured wall-clock or inactivity deadline was found. No explicit CPU-time deadline or native alarm appears in the probe or guard. Inherited `RLIMIT_CPU` is not independently recorded.

**Scientific determinism passes.** Raw JSON differs solely in the runtime fields at J105, J878 and J1013. Raw stdout differs solely in timing at O4 and O6. Published artifacts match det2 byte-for-byte.

AST inspection found zero assertions and zero RNG imports. Isolated `python3 -IB -W error` compilation through `py_compile` succeeded with bytecode output intercepted in memory.

---

## Final disposition

**Cleared within scope:** Archived scientific determinism, all eight digests, guard configuration, action-normalized SR observables, fixed-density graph normalization, conditional wave benchmarks, nominal Arch2 background reproduction and prescribed electric-background ceiling arithmetic.

**Open:** Correct breathing spectrum, sourced gravitational susceptibility, linear extended-source acceleration, nonlinear screening, fail-closed validation, microscopic backreaction, fermionic Peierls response, dynamical light–light interaction and two-draining-mouth 0PN free fall.

The archived `CONDITIONAL_SECTOR_PASS` cannot receive technical clearance while G5 relies on the incorrect eigenoperator and screening observable.

**Literal verdict: NOT CLEAR**

**Severity count: 0C/4H/5M/4L**