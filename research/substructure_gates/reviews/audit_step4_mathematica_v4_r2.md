# Step 4 v4b — Blind Adversarial R2 Audit

**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 0 | High: 1 | Medium: 2 | Low: 3**

All eight pinned artifacts match. Both guarded executions are reproducible. The three-warp variation resolves R1’s critical Einstein-equation defect. A13 now contains substantive microscopic derivations, and the new Stage-A slab and finite-box RDS results independently reproduce.

The remaining blocker is the charged LLL reduction. The parity doublet cancels longitudinal current while allowing a nonzero radial current incompatible with the stationary electromagnetic ansatz.

Audited read-only at `68000f1dab4f164950c1f915f6e34af98423b7fe`. The supplied hashes identify the working-tree revision relative to committed v3 (`6e5e032c6`). No files changed, no commit made, and no Wolfram kernel replayed.

## 1. R1 disposition

| R1 | Disposition | Independent assessment |
|---|---|---|
| C1 | **Closed** | Independent temporal and longitudinal variations restored. Electric stress difference and magnetic truncation check out. |
| H1 | **Partial** | Correct guiding-center integral and pointwise \(j^z\) cancellation. Radial-current consistency and ensemble normalization remain unresolved. |
| H2 | **Closed for the tested channels** | Genuine raw-operator Duhamel calculation replaces the supplied kernels. Physical normalization requires qualification below. |
| H3 | **Partial** | Live Stage-A BVP established. Material-law separation improved substantially. Absolute gravitational normalization remains ambiguous. |
| M1 | **Closed** | Correct Euclidean quartic sign and Minkowski conversion. |
| M2 | **Closed** | Strict convexity correctly attributed to \(G\), establishing nonnegativity of the nonconvex potential. |
| M3 | **Closed** | Concrete BI specialization, unclipped primary profiles and saved field extrema. |
| M4 | **Closed** | Independent inverse recurrence confirms the nonzero finite-box singular value. |
| M5 | **Closed** | All 27 individual comparisons exported and independently checked. |
| L1 | **Partial** | Hermitian cancellation holds. The connection’s overall sign remains inconsistent with the stated Clifford convention. |
| L2 | **Closed** | Both width and electron-radius diagnostics removed from B02 acceptance. |
| L3 | **Substantially closed** | Lipschitz constants and ordering are correct. Machine quadrature error is absent from the executable certificate. |
| L4 | **Closed** | E06 correctly reports approximately \(0.97\%\). |
| L5 | **Closed within requested scope** | No theatrical exclamation marks. Historical Probes 45–48 excluded as instructed. |

### Prior v3 and Section 117

| Item | R2 disposition |
|---|---|
| v3 C1 — Master action | Partial, owing to remaining charged-source consistency |
| v3 H1 — RS exterior | Closed for the explicitly finite slab |
| v3 M1 — Rouché and zero ordering | Analytical disk closed. First real zero independently confirmed |
| v3 M2 — Bianchi | Closed with stated conservation and null-lemma assumptions |
| v3 M3 — Palatini | Closed through the claimed 4D \(O(F^4)\) order |
| v3 L1 — Serialization | Closed. Unexpected symbolic and complex values reach rejection |
| v3 L2 — Scalar constraint | Closed. Correct \(-1/(\kappa_5\phi'_0)\) coefficient |
| §117(i) — B02/E03 | Closed |
| §117(ii) — WKB bounds | Closed |
| §117(iii) — Unified \(Z_4\) | Closed |
| §117(iv) — Literature benchmarks | Closed for the stated analytical preparations |
| §117(v) — Tone | Closed for pinned WL and stdout, subject to the documentation qualification below |

Earlier v3 closures concerning fixed-\(\Lambda_5\) stability, magnetic shear, stationary-frame spin coupling, scoped vortex and soliton claims, namespace isolation and 700-step reversal survive review.

## 2. Remaining findings

### High — R2-H1. The parity doublet retains radial electric current

[A0:264–297](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L264) · [A0:346–367](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L346) · [A0:437–473](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L437)

Independent Clifford multiplication confirms the two longitudinal currents cancel. For the radial component, exchanging \(L,R\) and reversing \(\Gamma^4\) produces two compensating sign changes. Suppressing common positive profile factors,

\[
j_1^{\hat w}=j_2^{\hat w}
=2\,\operatorname{Im}(\chi_L^*\chi_R).
\]

The admissible local data \((\chi_L,\chi_R)=(1,i)\) give \(j^z_1+j^z_2=0\) and \(j^{\hat w}_1+j^{\hat w}_2=4\).

The stationary homogeneous BI ansatz requires

\[
\partial_M(\sqrt{-g}\,P^{Mw})=0,
\qquad j^w=0.
\]

There is no \(A_w\) variation or enforced zero-flux condition. The reduced Dirac equations conserve the radial flux but allow a nonzero integration constant. A real-profile or normalizable zero-flux preparation would resolve this restriction if explicitly imposed and verified.

The neutral magnetic B07 calculation is unaffected.

### Medium — R2-M1. Filled-state normalization does not reach the common action

[A0:250–262](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L250) · [A0:346–363](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L346) · [A0:423–460](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L423)

The Gaussian integral correctly gives \(qB_0/(2\pi)\). The action subsequently divides out the Gaussian and averages the two species with \(1/2\). `rhoLandau` appears only in its standalone verification.

For independently occupied, equally normalized members, the summed source carries \(2\rho_{\rm Landau}\) relative to the single-mode density. The implemented Gauss source contains neither factor. A collective-field normalization could absorb them, but its relationship to the explicitly constructed microscopic spinors is missing.

### Medium — R2-M2. Stage-A physical normalization remains ambiguous

[A:1067–1085](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L1067) · [A:1104–1120](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L1104) · [B:735–779](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L735)

A13 correctly identifies the heat-kernel prefactor analytically. Its numerical outputs subsequently store reduced moments.

| Quantity at \(x_0=0.25,\ a=1\) | Reduced output | Including \((4\pi)^{-5/2}\) |
|---|---:|---:|
| \(M_5^3\) | 0.6520493321732922 | 0.0011648118880366344 |
| \(Z_{\rm EM}\) | 1.3040986643465844 | 0.002329623776073269 |

B01 uses the reduced gravitational value directly with `nBulkA=500`. The resulting `kap5=0.0010224175285091614` differs from `0.5723384810146266` obtained using the stated physical coefficient and literal multiplicity.

An explicitly rescaled action or effective multiplicity could reconcile this. The scalar kinetic normalization, CW scale, imposed lift `0.0025` and gravitational coefficient need a common convention. The numerical BVP survives as a specified reduced model.

The matching of \(F(\sigma)\), confinement and nonlinear BI is appropriately left open in E04.

### Low

1. **Connection sign.** [A0:321–343](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L321) gives \(\Gamma^a\Omega_a=-c_a\Gamma^4/2\) termwise under \(\{\Gamma^a,\Gamma^b\}=-2\eta^{ab}\). The compatible \(D=\partial+\Omega\) convention requires the opposite sign. Hermitian cancellation survives either sign.
2. **Certificate precision.** [B:939–974](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L939) uses machine-precision 48-node Gaussian quadrature without an error enclosure. The continuum result independently survives.
3. **Stale documentation.** [Driver:3–14](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L3) still describes two warps, ten fields and CW convexity. The executable uses three warps, eleven fields and convex \(G\). A13’s “Zero-Hardcoding” heading is also stronger than warranted by its literal normalization-ratio predicate.

## 3. Integrity and determinism

| Check | Independent result |
|---|---|
| Six WL hashes and byte counts | **6/6 exact** |
| JSON and stdout hashes and byte counts | **2/2 exact** |
| Embedded script and reference hashes | **6/6 + 4/4 exact** |
| Canonical payload | **34,671 bytes**, exact match |
| Ordered IDs | A00–A13, B01–B09, C01–C06, D01–D08, E01–E06 |
| Recorded checks | 37 passed, 0 failed, 6 open seams |
| Namespace | 21 explicit API symbols, exact allowlist match, 0 recorded leaks |
| Engine | Mathematica 15.0.1 for Linux x86 (64-bit) |

Independently recovered canonical SHA-256, preserving numeric spellings, escapes and key order while excluding runtime and digest fields.

```text
2bcc2e1ef03f019d12096416162387de1c4eea5a5c442fd403b6890f9de278f9
```

| Guard evidence | Run 1b | Run 2b |
|---|---:|---:|
| Guard/child exits | 0/0 | 0/0 |
| Verified memory cap | 16 GiB | 16 GiB |
| `memory.peak`, bytes | 1542295552 | 1550848000 |
| Samples | 155 | 155 |
| Maximum sampled tasks | 31/32 | 31/32 |
| Swap and memory events | 0 | 0 |
| Stderr bytes | 0 | 0 |
| Reported runtime, seconds | 306.186 | 305.154 |

Both recorded the same payload digest. Stdout differs solely in runtime. Persisted stdout matches Run 2b byte-for-byte. Both duration validations report unlimited runtime and no automatic restart.

[Driver canonicalization](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L179) · [Run 1b](_scratch/s11c/wl_step4_v4b_run1b/outcome.json) · [Run 2b](_scratch/s11c/wl_step4_v4b_run2b/outcome.json)

## 4. Independent mathematical and numerical verification

### A00/A01 — Scoped pass

- All eleven Euler–Lagrange variations are present. The four distinct diagonal equations cover five components through transverse symmetry.
- Independent metric variation confirms
  \[
  T^3{}_3-T^0{}_0=\frac{E_w^2}{\sqrt{1-E_w^2/b^2}}
  \]
  in the specified flat, purely electric preparation.
- The magnetic truncation restores \(T^3{}_3=T^0{}_0\) and the correct shear equation.
- The Landau commutator, transverse annihilation, Gaussian degeneracy, longitudinal cancellation, Weyl factors and radial Noether identity check out.
- Concrete \(Z_4\) specialization gives \(Z_4(\sigma_b)=Z'_4(\sigma_b)=0\), \(Z''_4(\sigma_b)=8/\sigma_b^2\), with regular subcritical BI vacuum behavior.

### A13 — Substantive derivation verified

[A13 implementation](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L921)

The scalar and four-component Dirac vertices are genuinely generated from their respective differential operators. With \(t=sq^2\), \(u=\xi(1-\xi)\), independently reducing the multiplet traces gives the following integrands under the common \(e^{-tu}\) integral.

| Channel | Result |
|---|---|
| Longitudinal metric | Scalar \(-1/16\), Dirac \(-1/4\), weighted sum zero |
| Longitudinal U(1) | Zero for each species |
| Spin 2 | \(t/8\) |
| Transverse scalar | \(-3t(1+8ut/3)/4\) |
| Transverse Maxwell | \(st/2\) |

These establish \(W_2=W_{\rm EM}=1\), the normalized Barnes–Rivers ratio \(-3\), and the \(+8/3\) kernel. The tested longitudinal identities are exact in momentum. The additional mixed and vector gravitational Ward channels from Probe 49 are outside this WL calculation.

The Euclidean quartic is \(-(a^2-b^2)^2/12\). Wick rotation gives the reduced Minkowski coefficients \(c_F=c_G=1/3\).

The CW proof correctly establishes \(G''>0\) and \(V\geq0\). Independent evaluation reproduces \(x_{0,\mathrm{crit}}=0.3660039342145103\).

The branch-cut substitution yields

\[
\operatorname{Im}\widetilde\Pi_{\rm EM}(-Q-i0)
=\frac{\pi^{3/2}}2\frac{r}{\sqrt Q}J_1(r),
\qquad r=\sqrt{Q-4x_0}.
\]

The first sign reversal occurs at `15.681970642123893` for \(x_0=0.25\).

### B01–B09

| Test | Independent verification |
|---|---|
| **B01 Stage A** | Reconstructed both discrete profiles using independent banded defect corrections. Hamiltonian refinement `15.92458655` versus saved `15.924537633045917`. Fine-grid residual independently approximately \(7.16\times10^{-13}\), consistent with saved `8.794132956568834e-13`. |
| **B01 scalar SL** | Independent Sturm inertia checks bracket both saved lowest eigenvalues within \(10^{-9}\). Fine `0.05472487401104106`, coarse `0.054758116041284666`, both positive under stated Dirichlet boundaries. |
| **B01/B02/B07** | Saved maximum field ratios are `0.9999998592547295` for Stage A, `0.9999999395779107` for Arch2 and at most `0.9999999519356962` across B07. Primary \(Z_4\) is unclipped. |
| **B02** | `stdWL=0.6531418959204457` is diagnostic only. Charge difference `4.451994328746878e-14`. |
| **B03** | Independently recovered \(L_1=(7/60)I_{3/2}/[2(4\pi)^{5/2}]\), \(L_2=(3/140)I_{1/2}/[2(4\pi)^{5/2}]\). Independent integrated-moment expansion brackets the first root between `4.860744133006` and `4.860744133007`. |
| **B07** | Recovered center shear source `4.37648843263253e-7` and refinement `15.921983453142687`. Nonzero exterior flux `-1.737843412150749e-6` correctly remains an obstruction. |
| **B08** | All 8 Stage-A and 19 legacy mappings and relative errors verified against reference JSONs. Maximum errors `6.05463967056959e-15` and `1.8892432329127725e-7`, respectively. |
| **B09** | Independent forward/backward inverse recurrences give \(\sigma_{\min}\approx9.35073278277355\times10^{-13}\), agreeing with saved `9.35073278277378e-13`. Density error independently \(1.1863778321\times10^{-4}\). Raw SVD zero retained transparently. |

B03 firstness also follows independently by integrating by parts to obtain \(K_D(z)/z\propto\int(4u-1/2)I_{5/2}(x_0+uz)d\xi\). The normalized weighted mean of \(u\) decreases strictly with \(z\), excluding an earlier positive crossing.

The DFGK and Gremm analytical backgrounds retain their correct normalization conversions. Giovannini and RDS are operator applications to selected backgrounds. Their finite-box levels remain numerical benchmark results.

[Saved measurements](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L512) · [B01](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L735) · [B03](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L939) · [B08](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L1516) · [B09](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L1694)

### WKB, tone and E06

Independent integration over the corrected traversed intervals recovers C01 `1.0453084159518946` and C03 `1.1657665205298917`, agreeing with saved predictions within \(5\times10^{-13}\).

No theatrical exclamation marks were found across the six scripts or persisted stdout. Remaining exclamation characters are operators or factorials.

The graviton normalization independently gives `0.009713583327956023`, confirming E06’s approximately \(0.97\%\).

**No independent derivation of Newtonian 0PN free fall for two draining mouths is claimed or established.** A06 prescribes \(GM/r\), C01 prescribes the gravitational well, and B07 solves a magnetic finite slab. E06 correctly leaves the dynamical two-body problem open.

[A06](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L414) · [C01/C03](research/substructure_gates/mathematica/suiteC_waves_and_controls.wl#L197) · [E06](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L114)

---

**Final disposition — NOT CLEAR.** R1’s critical defect is resolved. Acceptance of the unified charged formalization still requires radial-current compatibility, explicit filled-ensemble source normalization, and an unambiguous Stage-A action normalization. The magnetic finite-slab and reduced microscopic benchmark results survive independently.