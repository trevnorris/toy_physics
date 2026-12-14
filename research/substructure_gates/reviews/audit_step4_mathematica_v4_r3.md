# Step 4 v4c (Stage C) — Blind Adversarial R3 Audit

**Verdict: SCOPED CLEAR**  
**Severity Summary: Critical: 0 | High: 0 | Medium: 0 | Low: 2**

The charged-sector consistency defect, filled-ensemble normalization, physical Stage-A slab normalization and spin-connection sign are resolved. Independent calculations reproduce the principal numerical results and establish global uniqueness of the positive Dirac zero.

Two low-severity qualifications prevent an unqualified `CLEAR`. B03 still overstates its executable quadrature certification, and A13 retains ambiguous normalization labels in its human-readable output.

Audited read-only at `68000f1dab4f164950c1f915f6e34af98423b7fe`, against the eight specified working-tree artifacts. No files changed, no commits made, and no Wolfram kernels replayed.

## 1. R2 disposition

| Finding | Disposition | Independent assessment |
|---|---|---|
| R2-H1 | **Closed** | Correct densitized radial current, explicit \(A_w\) variation, off-shell U(1) identity, zero-flux preparation and gauge-covariant Bianchi identity. |
| R2-M1 | **Closed** | Literal integration of both occupied species produces \(qB_0/\pi\), retained throughout the action and Gauss law. |
| R2-M2 | **Closed computationally** | Physical loop normalization is consistent across gravity, scalar potential, lift, coordinates and SL spectrum. Residual reporting ambiguity classified below. |
| R2-L1 | **Closed** | Correct connection sign and independent Hermitian cancellation checks. |
| R2-L2 | **Partially closed** | Global uniqueness established. Endpoint signs independently certified. The WL quadrature comparison remains an empirical error diagnostic. |
| R2-L3 | **Closed for requested changes** | Driver updated, overstated heading removed, normalization predicate genuinely derived. A separate normalization-label defect remains. |

### Earlier findings

| Audit | Disposition |
|---|---|
| R1 C1 | Closed. Three warps recover all five diagonal components, four distinct under transverse symmetry. |
| R1 H1–H3 | Closed within the stationary filled-LLL preparation, tested microscopic channels and specified minimal-EH slab. E04 material-law matching remains open. |
| R1 M1–M5 | Closures survive, including quartic sign, convex \(G\), smooth \(Z_4\), finite-box RDS singular value and 27 exported comparisons. |
| R1 L1–L5 | Closures survive subject to the B03 certification qualification below and the previously defined historical-source exclusion. |
| v3 | Master-action consistency, finite-slab exterior qualification, analytical Rouché disk, conditional Bianchi argument, 4D Palatini order, serialization and scalar constraint survive. |
| §117(i)–(v) | All five remain closed within R2’s stated scope. |

Prior reports — [R1](research/substructure_gates/reviews/audit_step4_mathematica_v4_r1.md) · [R2](research/substructure_gates/reviews/audit_step4_mathematica_v4_r2.md)

## 2. Remaining findings

### R3-L1 — B03 overstates its quadrature enclosure

[Suite B:952–1022](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L952) · [Saved metrics:587–595](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L587)

The symbolic integration-by-parts and monotonicity arguments are correct. The executable nevertheless uses adaptive `NIntegrate` precision goals and a five-point GL48/GL96 comparison as certification evidence without a rigorous quadrature remainder bound.

The saved measurements illustrate the distinction.

| Quantity | Value |
|---|---:|
| Maximum GL48/GL96 difference | `1.4230153513872246e-19` |
| Absolute GL48/high-precision difference at 4.80 | `1.5000424100281625e-19` |
| Absolute GL48/high-precision difference at 4.90 | `1.4899838937795177e-19` |

Both endpoint discrepancies exceed the reported cross-order difference. The safety multiplier used in the positivity scan comfortably covers these particular discrepancies, but its general validity is unproved.

**Impact:** The mathematical conclusion survives. I independently enclosed both endpoint signs using rational arithmetic and explicit series remainder bounds, as detailed below. The executable’s certification language remains stronger than its numerical evidence.

### R3-L2 — A13 still labels reduced moments as physical coefficients

[Suite A:1085–1089](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L1085) · [Suite A:1212–1214](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L1212) · [Stdout:36](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_stdout.txt#L36)

The persisted summary still prints:

```text
M5^3(0.25)=0.652049, Z_EM=1.304099
```

Those are reduced moments. A13’s own physical definitions and B01 use the additional \((4\pi)^{-5/2}\) factor.

Furthermore, `normRatioOk` correctly derives the relative **kernel coefficients** as 2. Its accompanying comment describes this as the physical \(Z_{\rm EM}/M_5^3\) ratio, which generally depends on the proper-time moments:

\[
\frac{Z_{\rm EM}}{M_5^3}
=\frac{2J_{3/2}(x_0)}{J_{5/2}(x_0)}
=\frac{2}{1/2+\sqrt{x_0}}
\]

in the specified unit-scale convention. It equals 2 at \(x_0=0.25\), but `1.6568542494923804` at \(x_0=0.50\).

**Impact:** Documentation and reporting only. The numerical slab uses the correct physical coefficient.

## 3. Artifact integrity and determinism

### SHA-256 verification

All eight full digests and byte counts independently match the supplied pins.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `unified_model_common.wl` | 5,081 | `a1e24adbe53d…` ✓ |
| `suiteA0_master_action_and_coupled_pdes.wl` | 37,154 | `a99190d0ba3d…` ✓ |
| `suiteA_symbolic_action_and_theorems.wl` | 70,333 | `df368e721603…` ✓ |
| `suiteB_warped_arch2_h8_numerical.wl` | 88,397 | `f3c661975449…` ✓ |
| `suiteC_waves_and_controls.wl` | 27,338 | `da4b043c385f…` ✓ |
| `run_unified_mathematica_formalization.wl` | 15,320 | `5520468d4615…` ✓ |
| Results JSON | 39,674 | `d7e5232a07b6…` ✓ |
| Persisted stdout | 15,322 | `8cbc1f12922e…` ✓ |

The six embedded script hashes and four reference JSON hashes also match.

The independently reconstructed canonical payload contains **35,456 bytes**, preserving numeric spellings, escapes and key order while excluding the runtime and digest fields.

```text
48b9ff6542bfbbc63ca4fe4fdb8bae6c98e3d4761b899e802fd3678655c6f952
```

### Guarded executions

| Evidence | Run 1 | Run 2 |
|---|---:|---:|
| Guard/child exits | 0/0 | 0/0 |
| Verified memory cap | 16 GiB | 16 GiB |
| Maximum recorded `memory.peak`, bytes | 1548734464 | 1547624448 |
| Resource samples | 159 | 160 |
| Maximum sampled tasks | 31/32 | 31/32 |
| Swap usage and memory events | 0 | 0 |
| Stderr bytes | 0 | 0 |
| Reported runtime, seconds | 313.090 | 315.158 |

Both duration validations specify unlimited runtime and no restart. Both executions report the same canonical digest. Stdout differs solely in runtime, and persisted stdout matches Run 2 byte-for-byte.

The driver’s 21-symbol API allowlist exactly matches the explicit `Global` references. Both executions report **0 global leaks**. All 25 A0 predicates are true, with 37 passed checks, zero failures and six documented open seams.

The saved engine version is Mathematica 15.0.1 for Linux x86 (64-bit).

[Driver](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L133) · [Run 1](_scratch/s11c/wl_step4_v4c_run1/outcome.json) · [Run 2](_scratch/s11c/wl_step4_v4c_run2/outcome.json) · [Results](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json)

## 4. Independent mathematical verification

### A00/A01 — Charged reduction and spin connection

[Current construction](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L269) · [Filled action](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L363) · [Variations](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L457) · [Bianchi identity](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl#L595)

Independent 4×4 Clifford multiplication gives the summed projected charge, longitudinal and radial matrices

\[
2I_2,\qquad 0,\qquad
\begin{pmatrix}0&-2i\\2i&0\end{pmatrix}.
\]

Consequently the raw **densitized** radial current is exactly

\[
\sqrt{-g_J}(j_1^w+j_2^w)
=-2i|g_{\rm LLL}|^2
(\bar\chi_L\chi_R-\bar\chi_R\chi_L).
\]

The real stationary substitution annihilates this expression pointwise. R2’s complex counterexample still produces nonzero flux off shell, as it should.

The Gaussian guiding-center integral gives

\[
\int\frac{dk_y}{2\pi}|g_{\rm LLL}|^2
=\frac{qB_0}{2\pi}.
\]

A00 directly integrates both species without averaging or Gaussian division. The resulting \(n_{\rm LLL}=qB_0/\pi\) enters the common action.

All twelve variations are present. Direct differentiation gives

\[
E_{A_w}=-iqn_{\rm LLL}
(\bar\chi_L\chi_R-\bar\chi_R\chi_L),
\]

\[
E_{A_0}=qn_{\rm LLL}e^{-a_0}
(\bar\chi_L\chi_L+\bar\chi_R\chi_R)
-\partial_w\Pi^{0w}.
\]

The off-shell identity

\[
\partial_w E_{A_w}
-iq\sum_{\alpha=L,R}
(\chi_\alpha E_{\chi_\alpha}
-\bar\chi_\alpha E_{\bar\chi_\alpha})=0
\]

has the correct signs. On shell the flux is constant, and the specified decaying boundary conditions force it to vanish. The real-profile restriction independently suffices.

The Bianchi combination correctly incorporates \(D_w\chi=\chi'-iqA_w\chi\) and the opposite conjugate connection.

For the spin connection, independent matrix evaluation confirms termwise

\[
\Gamma^a\Omega_a=\frac{c_a}{2}\Gamma^4,
\qquad
i\Gamma^0\Gamma^a\Omega_a+\mathrm{h.c.}=0.
\]

**Assessment:** R2-H1, R2-M1 and R2-L1 closed. This establishes consistency of the specified stationary reduction. Existence of a globally self-consistent charged bound-state solution remains a separate question.

### A13/B01 — Physical Stage-A normalization

[A13](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L1069) · [B01 preparation](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L735) · [Saved measurements](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json#L518)

The derived Duhamel coefficients are \(1/8\) and \(1/2\) after removal of the extra Maxwell proper-time factor. Both `SeriesCoefficient` expressions depend genuinely on the computed traces.

Independent evaluation at \(x_0=0.25\) reproduces:

| Quantity | Value |
|---|---:|
| Reduced \(M_5^3\) moment | `0.6520493321732922` |
| Reduced \(Z_{\rm EM}\) moment | `1.3040986643465844` |
| Physical \(M_5^3\) per multiplet | `0.0011648118880366344` |
| Physical \(Z_{\rm EM}\) | `0.002329623776073269` |
| Loop prefactor | `0.001786386137616759` |
| Physical total \(M_5^3\) | `326.14732865025763` |
| \(\kappa_5\) | `0.0010220330018118331` |
| Physical lift | `4.465965344041897e-6` |

The canonical kinetic term, potential, lift and physical coordinate scaling are mutually consistent.

I independently reconstructed both discrete backgrounds using banded defect corrections and checked the scalar spectrum through Sturm inertia.

| Diagnostic | Saved WL | Independent reconstruction |
|---|---:|---:|
| Fine ODE residual | `1.6054695304784715e-15` | `1.4293545459644758e-15` |
| Hamiltonian refinement | `15.92451549510306` | `15.924504756094917` |
| Fine scalar \(m^2\) | `9.776020661415929e-5` | `9.776020661324e-5` |
| Coarse scalar \(m^2\) | `9.781958999521834e-5` | `9.781958999453e-5` |

Both lowest eigenvalues are positive under the prescribed finite-box Dirichlet conditions.

**Qualification:** \(N_{\rm bulk}=35\) is an imposed multiplicity. B03 shares the 20× cutoff ratio but independently reports `31.521977500455165` multiplets for its different hard-cutoff benchmark. The physical normalization is sound, while a microscopic derivation of the chosen multiplicity remains open.

### B03 — Global real-zero uniqueness

[Implementation](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L952)

Writing \(u=\xi(1-\xi)\), integration by parts independently yields

\[
f(z)=\frac{K_D(z)}z
=\frac{1}{2(4\pi)^{5/2}}
\int_0^1(4u-\tfrac12)I_{5/2}(x_0+zu)\,d\xi.
\]

The boundary term vanishes at both endpoints. The proper-time recurrence gives

\[
\frac{d}{da}\frac{aI_{3/2}(a)}{I_{5/2}(a)}
=
\frac{e^{-a}[I_{3/2}(a)-I_{5/2}(a)]}
{I_{5/2}(a)^2}>0.
\]

Thus \(uI_{3/2}(x_0+zu)/I_{5/2}(x_0+zu)\) increases strictly with \(u\). Dividing \(f(z)\) by \(I_{5/2}(x_0+z/8)\) makes its derivative strictly negative because the sign change of the weight occurs precisely at \(u=1/8\).

This proves at most one positive real zero globally.

For independent existence certification, I expanded \(I_{5/2}\) using its incomplete-gamma series, integrated polynomial moments exactly with rational arithmetic, and bounded the exponential and fractional-power tails separately.

| \(z\) | Independently enclosed \(f(z)\), rounded |
|---:|---:|
| 4.80 | \(+1.738042565345349\times10^{-7}\) |
| 4.90 | \(-1.1028683124280755\times10^{-7}\) |
| 4.860744133006 | \(+1.21691527\times10^{-19}\) |
| 4.860744133007 | \(-2.70793661\times10^{-18}\) |

All four enclosure widths are below \(10^{-25}\).

Therefore,

\[
\boxed{4.860744133006<z_0<4.860744133007}
\]

is the unique positive real root. The saved machine-precision root `4.86074413300599` agrees within its numerical accuracy.

## 5. Regression checks and E06

| Check | R3 result |
|---|---|
| B02 | Width and electron-radius diagnostics remain ungated. |
| B07 | Saved exterior shear flux `-1.737843412150749e-6` remains explicitly identified as an obstruction. |
| B08 | All 8 Stage-A and 19 legacy reference mappings verified. Maximum discrepancies `6.05463967056959e-15` and `1.8892432329127725e-7`. |
| B09 | Independent inverse recurrences give \(\sigma_{\min}=9.350732782773549\times10^{-13}\), confirming the nonzero finite-box value. |
| C01/C03 | Independent traversed-interval integration gives `1.0453084159525732` and `1.165766520530193`. |
| E06 | Independent box-to-total graviton normalization `0.009713583327956023`, consistent with approximately \(0.97\%\). |

**No independent derivation of Newtonian 0PN free fall for two draining mouths is claimed or established.** A06 prescribes \(GM/r\), C01 prescribes the gravitational well, and B07 solves a magnetic finite slab. E06 accurately leaves the nonlinear two-body problem open.

[A06](research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl#L413) · [C01](research/substructure_gates/mathematica/suiteC_waves_and_controls.wl#L197) · [E06](research/substructure_gates/mathematica/run_unified_mathematica_formalization.wl#L125)

---

**Final disposition — SCOPED CLEAR.** The principal mathematical and numerical corrections survive independent adversarial verification. Unqualified clearance requires accurate reduced-versus-physical reporting and either a genuine executable quadrature enclosure or appropriately qualified certification language. No additional critical, high or medium defect was identified within the audited scope.