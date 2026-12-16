# Blind adversarial audit — Step 5, Stage C2 v1

**Assessment — NOT CLEAR.** The archived asymmetric zero-core wall is numerically credible, and its cross-engine agreement and reproducibility are strong. However, several claimed proofs establish weaker identities than advertised, the electromagnetic quartic calculation requires an additional matching assumption, and the five-control independence claim fails.

**Citation key.** All line numbers are one-based, relative to `research/substructure_gates/`.

| Key | File |
|---|---|
| A | `mathematica/suiteV2B_A_symbolic_action_and_theorems.wl` |
| B | `mathematica/suiteV2B_B_numerical_bvp_and_modes.wl` |
| C | `mathematica/suiteV2B_C_controls_and_seams.wl` |
| R | `mathematica/run_step5_v2b_colliding_bulk_mathematica.wl` |
| H | `mathematica/unified_model_common.wl` |
| J | `results/step5_v2b_colliding_bulk_mathematica_results.json` |
| T | `results/step5_v2b_colliding_bulk_mathematica_stdout.txt` |
| G-A/B | `_scratch/s11c/wl_step5_v1_det{A,B}_final/` |

**Audit limitations.** I inspected only the permitted evidence. Automatic approval review rejected the guarded SymPy/mpmath launch with “approval request failed.” I completed independent analytical derivations and read-only Python arithmetic, hashing and artifact comparisons. I could not independently rerun the numerical solvers or arbitrary-precision quadratures. No repository files were modified, and no commits were created.

## Critical

None established.

## High

### H1 — V01 does not derive the scalar perturbation operator used by W02

**Evidence:** A:482–496, 509–514. B:889–909, 925–936.

`zGioDef` is assigned and never substituted into `giNum`. The first identity follows for any differentiable nonzero \(z\) from

\[
[z^2(h/z)']'=zh''-z''h.
\]

The second identity substitutes the background Einstein equation directly into the proposed zero-mode expression. Neither calculation varies the scalar metric perturbations, eliminates their constraints, or establishes the spectral weight \(Q=e^{-4A}/(K\sigma'^2)\).

W02 genuinely diagonalizes the stated positive Dirichlet operator. Its physical gauge-invariant identification remains conditional.

**Fix:** Derive the constrained scalar equation from the perturbed action, including the coordinate transformation, spectral weight and regularity through \(A'=0\). Until then, narrow V01 and W02 to verification of the proposed operator.

### H2 — The master Born–Infeld action and W03 quartic coefficients are not matched

**Evidence:** A:145–169, 696–711. B:126, 540–558. R:52–53. J:582–585.

The determinant Born–Infeld action restricted to four-dimensional fields expands as

\[
\mathcal L_{\rm BI}
=-\frac{Z_4}{4}F^2+
\frac{Z_4}{32b^2}
\left[(F^2)^2+(F\widetilde F)^2\right]+\cdots .
\]

Its two quartic coefficients are equal. W03 instead inserts distinct Schwinger coefficients and obtains \(c_G/c_F=0.9999876795972186\).

The deviation \(1.232040278142943\times10^{-5}\) is physically meaningful within that separate constitutive calculation. The master action does not generate it as written.

**Fix:** Specify the Schwinger calculation as an independent matching diagnostic, or introduce the corresponding two-invariant EFT correction and establish its matching to the master action.

### H3 — K04 is algebraically guaranteed to pass

**Evidence:** C:169–188. J:1030–1077. R:139–140, 192.

K04 sets \(G_4=0\), then evaluates

\[
\gamma=\frac{-(2/3)G_{\rm KK}}{-(4/3)G_{\rm KK}}=\frac12.
\]

Every nonzero replacement for the radial kernel gives the same result. The six radii exercise floating-point division without testing the flat-limit propagator or dimensional crossover.

The driver also writes `shared_evidence_controls -> 0` literally. Null metadata cannot establish scientific independence.

**Fix:** Derive the flat response through an independently evaluated bulk Green function and check its radial scaling and tensor structure. Until then, classify K04 as an analytic limiting-case check and withdraw the five-independent-controls claim.

## Medium

### M1 — V06 contains a tautology and overstates dimensional coverage

**Evidence:** A:775–785, 809–850.

The EH Hessian and source solution give the correct sign,

\[
\gamma=\frac{H_{\phi\psi}}{H_{\psi\psi}}
=\frac1{d-2-j/\rho}
\]

for the specified load, wherever the denominator is nonzero, with the first equality applying at \(j=0\).

For \(D=3\), \(d=2\), the unloaded clock response vanishes and the ratio is undefined. The shear, longitudinal and counterterm checks are explicitly replaced by `True` in this dimension. Line 843 separately verifies only \(0/(-1)=0\).

**Fix:** Report dimension-specific coverage, explicitly state the singular load, and solve an actual diagonal Hessian with a specified source for the Rule 2B obstruction.

### M2 — W01 and W07 count reconstruction identities as independent evidence

**Evidence:** B:107–109, 331–334, 448–465, 1192–1223, 1398. J:929–943.

Writing \(q=K\sigma'^2\), the solver constructs

\[
A'_i=A'_R+\frac{(C_{\rm back}q)_i}{3M}.
\]

The sum rule and split-half kinetic targets subsequently reuse the same cumulative quadrature. Their agreement follows algebraically, even for a profile that fails the scalar field equation.

The archived half-integrals sum exactly at displayed precision to `0.39553957420999597`, the stored wall tension.

The inward shooter, Hamiltonian, difference rule and Virial comparisons retain independent value.

**Fix:** Reclassify the kinetic checks as reconstruction consistency tests. Independently integrate the shooter solution or use an unrelated quadrature and independently recovered warp derivative.

### M3 — W03 does not discriminate correct from ineffective DtN boundaries

**Evidence:** B:565–624, 943–965. J:575–610.

The archived relative differences for L28 versus L36, DtN versus Neumann, and DtN versus Dirichlet are all exactly `0.0`. The estimated tail norm is `9.223276742818971e-29`.

These results establish boundary insensitivity at the tested precision. They would also permit an omitted impedance contribution to escape detection. The recurrence check covers one order and argument.

**Fix:** Add a preparation with measurable exterior weight, verify both outward fluxes independently, and require a deliberately incorrect impedance to produce a resolvable discrepancy.

### M4 — Advertised numerical precision exceeds demonstrated precision

**Evidence:** B:565–579, 759–782, 983–998, 1009–1026. J:645–649, 681–683.

- W05 uses `WorkingPrecision -> 24`, `PrecisionGoal -> 10`, `AccuracyGoal -> 12` and machine-precision background inputs.
- W03 promotes machine inputs with `SetPrecision` and returns machine-valued impedances.
- W04 advertises twelve-digit universality while accepting deviations below \(10^{-8}\). The archived fine-grid overlap deviations happen to be below \(10^{-12}\).

An independent small-momentum expansion predicts \(10^6(1-\gamma_{1000})\approx0.55862453\), consistent with the archived `0.5585899348625745` at leading order.

**Fix:** Distinguish working precision, requested tolerance and demonstrated accuracy. Require precision refinement before claiming 25-digit accuracy.

### M5 — W07's analytic benchmark uses hardcoded targets and misses its exact width

**Evidence:** B:1139–1162, 1182–1187, 1270–1285, 1356. J:914–919.

For the supplied analytic wall, direct partial fractions give

\[
\int_{-1/2}^{1/2}\frac{dc}{(1-c^2)(1-c+10c^2)}
=
\frac{22\ln3+\ln(3/4)+
438[\pi-\arctan(\sqrt{39}/3)]/\sqrt{39}}{240}.
\]

Independent evaluation gives `0.6894191567741252`. The archive reports `0.6894190836800053`, an absolute discrepancy of `7.309411997891146e-8`. The rounded hardcoded target and \(10^{-5}\) tolerance accept it.

The shooter also clips negative radicands and checks positivity on only 201 samples per side at the recovered root.

**Fix:** Derive the benchmark target directly, establish the quadrature error, and record any radicand clipping across all shooting and sensitivity evaluations.

## Low

### L1 — Several exact-theorem labels conceal supplied premises

**Evidence:** A:521–542, 645–657, 685–711, 723–743.

V02 assigns the sum rule and checks its algebraic consequences. V03 differentiates a supplied leading asymptotic formula. V04 supplies the stiffness and Schwinger coefficients. V05 supplies the brane-bending coefficients.

The resulting algebra is consistent. Their derivational status should be explicit.

**Fix:** Separate assumed physical inputs, derived identities and leading asymptotics in the theorem records.

### L2 — K02 and K03 contain inaccurate reporting

**Evidence:** C:6–12, 81–83, 101–128, 148–163. B:433–436. J:1015–1029. T:40–41.

- K02's archived parity signal is `-1.3963274980710594e-12`, exceeding the header's \(10^{-13}\) claim. The actual gate is \(10^{-9}\). The parity calculation uses only the largest positive lift.
- The solver can mark convergence below \(10^{-10}\), while the K02 comment promises \(10^{-11}\).
- K03 prints hardcoded `28.34 -> 82.14`. Its actual normalized integrals are `21.941882163265404` and `63.598684403537916`.

The K03 ratio `2.898506332789143` is correct.

**Fix:** Format measured values directly and store each K02 residual.

### L3 — Namespace and warning claims require qualification

**Evidence:** R:18–31, 105–114. H:13–20. B:387, 412. J:7–8.

The namespace check permits twenty named Global API symbols. Static inspection found only those explicit Global references. The baseline is captured inside an already parsed driver expression.

The guard logs establish zero emitted warnings. `Quiet[Check[…]]` permits suppressed solver messages.

**Fix:** Describe the result as zero unexpected Global names and zero emitted warnings. Capture suppressed solver diagnostics separately.

## Verification summary

| Area | Independent assessment |
|---|---|
| **V01** | Clifford signature \(\{\Gamma^a,\Gamma^b\}=-2\eta^{ab}\), adjoints, positive time density and parity-current cancellation agree. Live-lapse BI residual vanishes, with the altered model giving \(E\Pi/2\). Lapse variation precedes gauge fixing. Scalar reduction remains conditional. |
| **V02–V03** | Virial sign, superpotential equations, sensitivity integrating factor and crossing constraint agree. Independent \(M=326.1496582740337\) predicts \(\sigma'_0=0.003882660531934997\), consistent with J:391. |
| **V04–V07** | Bessel identities, Schwinger ratio derivative, harmonic pole, detuning derivative, EH Hessian, double-zero condition and exterior IR limit check analytically within their stated assumptions. |
| **W01–W02** | J:368–407, 540–571. Fine Hamiltonian residual `3.648056424009472e-8`. Gauge residual refinement `3.997861359580884`. Quintic splines are explicitly requested. Two fixed-domain resolutions and one enlarged domain support finite-box positivity. |
| **W03–W04** | Both curvature ratios independently reproduce approximately \(1.329926\times10^6\) and \(1.048650\times10^7\). Square SVD uses the actual transpose pair. Fine edge weights below \(10^{-30}\), smoothness approximately `0.0513/0.0518`, UV splitting `0.002017580132399166`. |
| **W05–W07** | Recomputed all twelve archived PPN ratios to within `2.220446049250313e-16`. Shooter mismatch changes sign. Barrier ratio `0.9972119279983415`. Interior and exterior sensitivity terms are both present. Their separate contributions are not archived. |
| **K01–K05** | Independent K01 calculation gives `-0.00032957112400649417`. K02's shifted coordinate has derivative \(\ge1/3\) and affects initialization only. Newton retains the original discrete residual and Robin conditions. K03 and K05 growth ratios agree. K04 fails independence. |
| **Provenance** | All five inspected script hashes and all three upstream JSON file hashes match. All 16 Probe 54 comparisons independently pass, maximum relative error `7.988848668535948e-4`. Six frozen hashes match the pinned Step 4 manifest at lines 31–38. The five excluded frozen sources were not independently rehashed under the blind restriction. |
| **IDs and seams** | Exact ordered 19-check and six-seam sets confirmed. W06 correctly carries `BENCHMARK_REPRODUCTION`. S01–S06 preserve the principal unresolved questions, including thick-wall gravity and live two-body 0PN free fall. |
| **Determinism** | Independently reconstructed compact payload SHA-256 `501028722cf43f7d17ce9bc6fca5d9b0a10f7f2c83e3eedf37c5d678b6e043d7` for both runs. JSON and stdout differ only in runtime, J:1085 and T:67. Scientific payloads are bit-exact. |
| **Guard** | G-A/B `outcome.json:1–13`, `limit-validation.json:1–27`. Both exits zero, stderr empty, 16 GiB caps, swap disabled. All 114 and 108 resource samples respectively show zero swap and zero memory events. |

The evidence supports a credible static asymmetric wall and several useful conditional sector calculations. The outstanding high-severity findings prevent certification of the complete formalization and its claimed independent verification.

**NOT CLEAR | Critical: 0 | High: 3 | Medium: 5 | Low: 3 | Scope: Step 5 (Stage C2, v1), native Wolfram Mathematica 15.0.1 minimal-axiom colliding-bulk 5D PDE, bareLam5 = 0, c4Flux = 0, epsCore = 0, integrating Probe 53 M-G1 and Probe 54 M-G2 V2B_ZeroEps_AsymLocked, restricted to the authorized blind-audit evidence.**