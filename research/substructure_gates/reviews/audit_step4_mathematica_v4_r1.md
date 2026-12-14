# Step 4 v4 — Blind Adversarial Audit R1

**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 1 | High: 3 | Medium: 5 | Low: 5**

All eight artifact hashes and the canonical payload match. Both guarded runs succeeded reproducibly. The principal blocker is A01’s claim to recover all five diagonal Einstein equations with live electric and Dirac sectors. An independent stress-tensor calculation disproves that claim. The magnetic-only B07 calculation survives.

Audited read-only at `68000f1dab4f164950c1f915f6e34af98423b7fe`. The v4 artifacts are working-tree changes relative to committed v3 (`6e5e032c6`). No files changed, no commit made, and no Wolfram replay performed.

## 1. Prior findings and deferred review disposition

| Item | Disposition | Independent assessment |
|---|---|---|
| v3 C1 — Master action | **Partial** | Genuine ten-field variation, magnetic shear and LLL reduction. Missing longitudinal Einstein equation and inconsistent local charged sources remain. |
| v3 H1 — RS exterior | **Closed** | B07 explicitly limits the solution to the finite slab and identifies the nonzero exterior shear obstruction. |
| v3 M1 — Rouché bounds | **Substantially closed** | All five majorants independently recovered. Complex-zero wording corrected. First-real-zero certification remains incomplete in WL. |
| v3 M2 — Bianchi | **Closed** | Exact two-warp identity and appropriately conditional tensor argument. |
| v3 M3 — Palatini | **Closed** | A03 correctly restricts the 4D result to \(O(F^4)\). |
| v3 L1 — Serialization | **Closed** | `$Failed` and unexpected symbolic values reach the tagged rejection path. |
| v3 L2 — Scalar constraint | **Closed** | Overview and executable both use \(-1/(\kappa_5\phi'_0)\). |
| §117(i) — B02/E03 | **Partial** | `mrRatioBench` gate removed. `stdWL` itself remains gated. |
| §117(ii) — WKB bounds | **Closed** | Both intervals and predicted lags independently reproduced. |
| §117(iii) — Unified \(Z_4\) | **Partial** | Primary power is two, with no legacy leakage found. Clipping and symbolic integration remain inconsistent with the universal smooth-profile claim. |
| §117(iv) — Literature | **Partial** | Four analytical benchmark constructions check out with normalization qualifications. The RDS finite-matrix zero is numerically misrepresented. |
| §117(v) — Tone | **Closed for v4 WL** | No theatrical exclamations found in the pinned scripts or stdout. Historical Probe 45–48 cleanup remains incomplete. |

## 2. Remaining findings

References below use the following files under `research/substructure_gates/`.

- [A0 — Master action](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl)
- [A — Symbolic theorems](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl)
- [B — Numerical suite](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl)
- [C — Wave suite](research/substructure_gates/mathematica/suiteC_waves_and_controls.wl)
- [R — Driver](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl)
- [J — Saved JSON](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json)

### Critical

**C1 — The two-warp variation still loses an independent Einstein equation.**  
[A0:91–97](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L91), [A0:383–420](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L383), [A0:518–524](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L518)

The ansatz imposes \(G^0{}_0=G^3{}_3\) before variation. Define \(P=(T^0{}_0+T^3{}_3)/2\) and \(Q=T^1{}_1=T^2{}_2\). The actual variations give

\[
e^{-4\bar A}L_{\bar A}=2P+2Q,\qquad
e^{-4\bar A}L_\delta=Q-P.
\]

Consequently, `t00Mat` reconstructs **\(P\)**. Calling it \(T^0{}_0\) presupposes the missing stress equality.

A direct counterexample needs no spinor. Set \(F=Z_4=N=1\), both warps zero at the evaluation point, \(B=0\), and retain \(E=A'_0\). Born–Infeld theory gives

\[
T^3{}_3-T^0{}_0
=\frac{E^2}{\sqrt{1-E^2/b^2}}.
\]

At \(E/b=1/2\), the difference is \(b^2/(2\sqrt3)>0\), while the geometric difference vanishes identically.

The tested Einstein identities cancel the same reduced matter variations on both sides. The radial Bianchi identity cannot restore the discarded equation. The five-component claim requires independent temporal and longitudinal metric variations or a demonstrated restriction to compatible matter preparations.

### High

**H1 — The LLL spinor is incompatible with the claimed local homogeneous electromagnetic system.**  
[A0:218–242](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L218), [A0:267–284](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L267), [A0:364–381](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L364)

The commutator and transverse annihilation are correct. However, the code divides the Dirac density by its Gaussian transverse profile before coupling it to the homogeneous BI sector.

A single LLL state sources an \(x\)-dependent charge density. Furthermore, independent matrix multiplication gives

\[
j^{\hat z}\propto |g_{\rm LLL}|^2
\left(|\chi_R|^2-|\chi_L|^2\right),
\]

which need not vanish. The ansatz provides no longitudinal Maxwell equation for this current. A specified guiding-center ensemble, its normalization and longitudinal-current cancellation would be needed for this reduction.

**H2 — A13 hardcodes essential parts of the advertised microscopic derivation.**  
[A:898–949](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L898), [A:984–998](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L984)

The weight collapses are genuine polynomial identities. However,

- `brRatio = -(5 - 2)` followed by `brRatio == -3` is tautological.
- The spin-zero kernel and its \(8/3\) coefficient enter as supplied inputs.
- The UV predicate constructs the proposed Bessel-zero threshold and checks a decimal target and `BesselJ[1,5]`. It never derives the spectral discontinuity.
- The Maxwell and gravitational normalizations are assigned directly.

These formulas independently check out, but the WL predicates do not derive them from the common microscopic operator. Probe 49 contains a substantially stronger calculation, including the channel decomposition and Ward identities. [Probe 49:699–735](research/substructure_gates/utils/probe_3d_stage3_stageA_single_operator_eh_maxwell.py#L699)

**H3 — The microscopic bridge does not reach the numerical slab action.**  
[R:3–15,64–68](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L3), [A:820–853,951–982](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L820), [B:18–23,49–100](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L18)

A13 uses the minimal-length \(J_p\) regulator, equal weights, positive \(x_0\), and \(y_B=2,y_F=1\). B01 uses the hard proper-time cutoff, weights \(1,0.2\), \(y=3\), and an additional lifting term.

The A13 outputs enter B08 comparisons. They do not determine the B01 potential, its nonminimal gravitational coupling, or the vacuum-vanishing photon kinetic function. Indeed, finite positive masses in A13 give positive induced Maxwell stiffness at the putative bulk vacuum.

The claimed grain-to-PDE chain therefore contains an unproved material-law matching step.

### Medium

**M1 — A13 misattributes the Euclidean quartic sign.**  
[A:929–949](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L929)

Independent expansion of the statistics-weighted Euclidean kernel gives

\[
s^2(a^2+b^2)-\frac{s^4}{12}(a^2-b^2)^2+O(s^6).
\]

The extra minus in `ehMultSer` produces the correct **Minkowski** coefficients \(c_F=c_G=1/3\), after stripping the common moment. Its attribution to an additional Euclidean proper-time minus is incorrect. Probe 49 explicitly distinguishes this conversion at [lines 812–819](research/substructure_gates/utils/probe_3d_stage3_stageA_single_operator_eh_maxwell.py#L812).

**M2 — The CW convexity claim needs its mathematical subject specified.**  
[A:856–862,951–998](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L856)

The antiderivatives and FTC proof correctly establish \(G''>0\). They establish global nonnegativity of the tangent-subtracted \(V\). The potential itself is nonconvex, since

\[
V''(0)=2[G'(0)-G'(x_b)]<0
\]

in the variable \(u\). Its three isolated minima in \(\sigma\) also preclude global convexity. The \(u=0\) endpoint follows by continuous extension.

**M3 — The smooth \(Z_4\) implementation is conditional.**  
[A0:192–200,310–319](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L310), [B:368–384,598–605,1114–1116](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L368)

A00 separately tests the polynomial while the action retains generic `z4F`. B01/B02 implement \(\max(1-\sigma^2/\sigma_b^2,0)^2\). B07 implements the unclipped square. These coincide inside the vacuum interval but differ outside it and have different vacuum regularity. No saved profile establishes that clipping was inactive everywhere.

**M4 — B09 reports a spurious exact zero for the finite RDS matrix.**  
[B:1549–1570,1598–1600](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L1549), [J:772–774](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L772)

The square upper-bidiagonal matrix has nonzero diagonal entries throughout. Its determinant cannot vanish. Using its explicit inverse recurrence, Frobenius bound and a rank-one inverse subblock, I obtain approximately

\[
9.35073278\times10^{-13}
\leq \sigma_{\min}
\leq9.35073290\times10^{-13}.
\]

The saved `0.0` is numerical resolution loss. The \(10^{-9}\) gate and continuum density comparison survive.

**M5 — B08 does not retain the individual legacy comparisons.**  
[B:1371–1405,1627–1635](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L1371), [J:753–754](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L753)

All 19 mappings are present and correctly targeted. Only the maximum discrepancy survives serialization. I independently reproduced the 19 historical v3 comparisons, with maximum `1.6127864962274264e-7`. The v4 legacy solve uses changed iteration logic and reports `1.8892432329127725e-7`. Its individual results cannot be reconstructed from the pinned JSON. Five comparisons are directly recoverable from unchanged or profile-independent quantities.

### Low

1. **Spin-connection conventions.** [A0:248–264](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L248) flips the time gamma relative to the kinetic density. The connection coefficients are placeholders, and `s0`–`s3` use an unused plus-sign combination. The final Hermitian cancellation is nevertheless correct term by term and insensitive to these signs.
2. **Diagnostic gating.** [B:648–657](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L648) still requires \(0<\mathrm{stdWL}<2\). The former electron-radius gate is gone.
3. **Real-zero ordering.** [B:721–728,762–775](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L721) uses a sampled scan through 4.80 and a seeded root search. The reported root is correct, but the executable does not certify firstness.
4. **Stale E06 normalization.** [R:116](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L116) quotes approximately \(0.99\%\). [J:601](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L601) gives `0.009713583327956025`, approximately \(0.97\%\).
5. **Historical style cleanup.** The pinned WL scripts pass. Section 117’s broader cleanup remains unfinished in [Probe 45:191](research/substructure_gates/utils/probe_3d_stage3_m1_all_orders_grain_multiplet_em.py#L191), [46:94](research/substructure_gates/utils/probe_3d_stage3_m2_discrete_hopping_grain_lattice.py#L94), [47:122](research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py#L122) and [48:120](research/substructure_gates/utils/probe_3d_stage3_asymmetric_spin0_spin12_bulk.py#L120).

## 3. Independent verification checklist

### Integrity and determinism

| Check | Result |
|---|---|
| Supplied SHA-256 digests | **8/8 match** |
| Embedded script and reference hashes | **6/6 + 4/4 match** |
| Canonical payload | **30,045 bytes**, exact match |
| Ordered records | A00–A13, B01–B09, C01–C06, D01–D08, E01–E06 |
| Recorded predicates | 37 passed, 0 failed, 6 open seams |
| Namespace | Clean under driver allowlist |
| Guard and child exits | Both runs `0/0` |
| Stderr | Both runs zero bytes |
| Cgroup | Both verified, 16 GiB, zero swap, 32-task cap |
| Resource samples | 151 per run, all memory-event counters zero |
| `memory.peak` | Run 1c `3518115840` bytes, Run 2c `3517259776` bytes |
| Determinism | Same canonical digest. Stdout differs only in runtime, `296.749` versus `296.993` seconds. Persisted stdout matches Run 2c exactly. |

Canonical digest independently recovered, preserving numeric spellings, escapes and key order while excluding runtime and digest fields.

```text
713f9918e1fcf84fed49e9c00cd626bf5613da7b0f9445c2cf79c8a1286bb7b1
```

[Driver:178–217](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L178) · [Run 1c outcome](_scratch/s11c/wl_step4_v4_run1c/outcome.json) · [Run 2c outcome](_scratch/s11c/wl_step4_v4_run2c/outcome.json) · [Run 1c samples](_scratch/s11c/wl_step4_v4_run1c/resource-samples.jsonl) · [Run 2c samples](_scratch/s11c/wl_step4_v4_run2c/resource-samples.jsonl)

### Algebra and numerical physics

- **A00/A01 — Scoped pass.** Correct gravitational shear coefficient \(-1/(6\kappa_5)\), Weyl factors, five-form Routhian, BI determinant, radial displacement \(Z_4F^{-1/3}e^{2\bar A+\delta}A'_0D_B/D_E\), reduced Dirac signs and radial Noether identity. Independent gamma-matrix checks confirm both spin-up chiral LLL annihilations for \(qB>0\). C1 and H1 limit the interpretation.
- **A02 — Pass.** Independently integrated majorants \((1/12,1/120,1/6,1/20,1/168)\). Recovered scalar, Dirac and multiplet bounds `0.2669328551492455`, `0.701593807397803`, `0.411819839232098`. Independent continuum Dirac root \(4.860744133006043\), complex root approximately \(2.43482522519+28.91451182866i\). [A:101–154](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L101)
- **B07 — Pass for magnetic finite slab.** At \(B_0/b=0.5\), independently recovered \(3\kappa_5p_{\rm shift}(0)=4.37648843263253\times10^{-7}\). Saved \(J_{\rm shear}(20)=-1.737843412150749\times10^{-6}\), with shear refinement `15.921983453142687`. The negative sign follows from the integrated source. No regular isotropic vacuum continuation is established. [B:1127–1132,1213–1243](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L1127)
- **C01/C03 — Pass.** At fixed arrival time, the exact ray identity is
  \[
  x_{\rm flat}-x_{\rm ray}=\int_{x_0}^{x_{\rm ray}}(v^{-1}-1)\,dx
  \]
  in units \(c=1\). Reconstructing the flat RK4 centroid by Fourier propagation gives `5.999380528783903`. The corresponding integrals are `1.0453084159525756` and `1.165766520530194`, agreeing with both saved predictions within \(3\times10^{-13}\). The finite-packet centroid comparison remains approximate. [C:197–221,239–247](research/substructure_gates/mathematica/suiteC_waves_and_controls.wl#L197)

### A13 and B08

All five proper-time integrals independently agree with

\[
J_p(x)=2x^{(p-1)/2}K_{p-1}(2\sqrt x).
\]

Direct quadrature at both benchmark masses agrees with the five supplied closed forms within \(3\times10^{-25}\). Both supplied multiplet weights collapse to unity. The edge integral independently yields

\[
K_0(-4x_0^+)=\frac{\sqrt\pi}{6b}
[14-4b^2-(14+11b)e^{-b}],\quad b=2\sqrt{x_0}.
\]

Recovered \(x_{0,\mathrm{crit}}=0.36600393421451028\), with edge values \(+0.237217534120476\) and \(-0.247663875655127\).

The independent discontinuity calculation gives \(\pi^{3/2}rJ_1(r)/(2\sqrt Q)\), \(r=\sqrt{Q-4x_0}\), confirming the first sign reversal at \(Q=4x_0+j_{1,1}^2\). Higher lobes alternate sign.

**Stage A comparisons reproduced 8/8**, maximum relative discrepancy `6.054639670569589e-15`. Both CW coefficients independently reproduce `2.7228519366724373` and `2.1922875974929803`. Legacy verification is qualified by M5.

### B09 — Published analytical benchmarks

| Benchmark | Independent result |
|---|---|
| [DFGK, Eqs. 8–9, 46–48](https://arxiv.org/pdf/hep-th/9909134) | Correct after normalization conversion. With \(\phi'=W_\phi,\ A'=-\kappa_5W\), the supplied cubic \(W\) gives the stated tanh kink, warp, \(k_{\rm AdS}\) and vacuum energy. |
| [Gremm, Eqs. 2.7–2.10, 3.6](https://arxiv.org/pdf/hep-th/9912060) | Correct after shifting \(A(0)=0\). Norm \(B(1/2,b)/c\), equal to 2 for the benchmark. The published \(4+c^2z^2\) denominator converts to \(1+c^2z^2\) under the corresponding coordinate rescaling. The WL potential follows the first-order equations, resolving the cosine-sign inconsistency in the preprint’s Eq. 2.8. |
| [Giovannini, Eqs. 5.22–5.25](https://arxiv.org/pdf/hep-th/0106041) | Correct formal \(\Phi\)-channel factorization \(A^\dagger A\). The WL variable `G_s` corresponds to the paper’s \(\Phi\) channel. Independent exact-background finite-grid reconstruction gives \(m_{\min}^2\approx3.982176\times10^{-9}\), consistent with the saved `3.982175476461645e-9`. The singular factorization at \(A'=0\) requires domain care. |
| [Randjbar-Daemi & Shaposhnikov, Eqs. 12–15](https://arxiv.org/pdf/hep-th/0008079) | Their localization equation specialized to the chosen smooth Yukawa kink gives \(\rho_L\propto\operatorname{sech}^{2\eta-1}w\). At \(\eta=2\), normalization is \(2/\pi\). Independent recurrence gives maximum density error \(1.18637783209\times10^{-4}\), consistent with the saved result. The finite SVD qualification is M4. |

The latter two are applications of published operators to selected preparations. Their specific finite-box numerical levels are not published reference eigenvalues.

### E06 milestone

**No independent derivation of Newtonian 0PN free fall for two draining mouths is supplied.**

A06 prescribes \(GM/r\). B06 establishes restricted linearized slab stability, B07 establishes magnetic finite-slab backreaction, and C01 propagates waves through a prescribed gravitational well. None derives the mutual acceleration of two dynamically draining mouths from the common medium.

[A06:412–475](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L412) · [E06:112–117](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L112)

**Final disposition — NOT CLEAR.** The reproducibility evidence is strong. The missing temporal–longitudinal Einstein variation, local LLL source consistency and microscopic-to-slab matching prevent acceptance of the unified formalization as advertised.