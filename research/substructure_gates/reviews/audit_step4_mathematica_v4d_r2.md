# Blind adversarial audit — Stage C, v4d

**The principal mathematical results survive scrutiny within their stated preparations.** I found no critical algebraic failure in the master-action reduction, the independent stress variation, the induced-gravity bounds, or the one-loop versus Born–Infeld obstruction. Several physical interpretations and verification claims require narrower wording.

All six Wolfram sources and both generated artifacts were inspected. The audited files are working-tree modifications relative to `16bc5c5ae0108b48894ddaf7bf0a0dc688fb6262`. Their recorded hashes match the working tree.

No files were modified. No prior reviews were consulted.

### Citation key

All paths are relative to `research/substructure_gates/`.

| Key | File |
|---|---|
| M | `mathematica/suiteA0_master_action_and_coupled_pdes.wl` |
| A | `mathematica/suiteA_symbolic_action_and_theorems.wl` |
| B | `mathematica/suiteB_warped_arch2_h8_numerical.wl` |
| C | `mathematica/suiteC_waves_and_controls.wl` |
| U | `mathematica/unified_model_common.wl` |
| R | `mathematica/run_unified_mathematica_formalization.wl` |
| J | `results/step4_unified_5d_mathematica_formalization_results.json` |
| O | `results/step4_unified_5d_mathematica_formalization_stdout.txt` |

## Critical

None identified.

## High

None identified within the explicitly restricted models and numerical preparations.

## Medium

### M1. B02 — Boundary insensitivity and Coulomb behavior are distinct tests

**Evidence:** B:891–894, 949–965, 987–1015, 1074–1079, 1100; J:683–703; O:43,80.

The exterior equation and its Bessel solution are correct. For exponential asymptotics,

\[
p=e^{-2(\beta+k)w},\qquad W=e^{-2\beta w},
\]

the decaying solution is proportional to \(x^\nu K_\nu(x)\), with \(\nu=1+\beta/k\). The implemented outward impedance has the correct sign.

The interpretation exceeds the numerical evidence in three respects.

- The Neumann and Dirichlet comparisons explicitly discard \(q=10^{-4}\).
- The infrared pole normalization is gated only for the \(L=20\) DtN calculation.
- At \(q=0.1\), the saved response gives
  \[
  I_2q^2G_{LL}(q)=1.3345094641301831.
  \]
  The deviation from a pure Coulomb pole is approximately 33.45%.

A finite Dirichlet box with positive endpoint weight also has no exact constant zero mode. Its strict infrared limit therefore differs from that of the infinite continuation.

**Conclusion.** The numerical results support an infrared Coulomb pole for the specified continuation and excellent boundary insensitivity at the sampled higher momenta. They do not establish uniform Coulomb behavior across the entire band or a boundary-condition-independent infrared limit.

The \(O(q^{2\nu})\) statement at B:894 also needs to identify the quantity being expanded. A nonanalytic term of that order in the impedance enters the pole-subtracted propagator with different powers of \(q\).

### M2. B02/E03 — The Dirac tunneling mass has an unresolved infinite-exterior interpretation

**Evidence:** B:563–587, 1019–1061, 1080–1086; J:656–673,704–726; R:115–118; O:79.

All three staggered-grid calculations retain the same finite interval \([-20,20]\). The refinement is convincing for that finite-domain singular value.

However, on the declining asymptotic warp, transforming to conformal distance gives a Dirac superpotential

\[
\mathcal W(z)=e^{A(z)}M_{\mathrm{eff}}(z)
              \sim \frac{\text{constant}}{|z|}.
\]

Consequently, the partner potentials \(\mathcal W^2\pm\mathcal W'\) approach zero. The positive-mass continuum extends to zero under this continuation.

The finite-box value \(m_{D0}=1.00259302996956\times10^{-7}\) therefore does not by itself establish an isolated normalizable massive particle in the infinite geometry. A resonance interpretation requires additional evidence.

E03 properly leaves electron identification open. It should additionally distinguish the finite-box tunneling scale from an infinite-exterior pole mass.

### M3. A13/B01 — The microscopic operator does not generate the complete material profile used by the slab

**Evidence:** A:399–418,1115–1139,1170–1194,1259–1288; B:741–787; R:76–82,118; O:7–13,80.

The equal-mass Duhamel calculation is sound. Extending its minimal local coefficients across the proposed wall, however, exposes an additional mismatch.

For the stated masses \(x_F=1/4+u\), \(x_B=1/4+4u\), the same minimally coupled multiplet gives

\[
Z_{\rm EM}(u)\propto
 \frac43J_{3/2}(x_F)+\frac23J_{3/2}(x_B).
\]

At \(u=0.4\), independent evaluation gives

\[
\frac{Z_{\rm EM}(0.4)}{Z_{\rm EM}(0)}
=0.42101812992815013.
\]

The imposed \(Z_4\) instead vanishes there. The analogous local induced Einstein coefficient also varies, with exterior-to-center ratio approximately \(0.4580\) for this multiplet.

B01 explicitly introduces separate slab and bulk multiplicities, a scale ratio of 20, canonical scalar kinetics and a lift. Those are additional model choices. E04 acknowledges the material-law origin problem, but the introductory claim that B01 solves the single operator's slab compresses these distinctions too far.

### M4. B07 — The fixed-\(\Lambda_5\) branch violates a constraint throughout the solution

**Evidence:** B:1592–1607,1688–1715,1734–1766,1771–1808; J:911–1038; O:48,77.

The evolution equations imply that

\[
\mathcal C
=6\bar A'^2-\frac12\delta'^2-3\kappa_5T^w{}_w
\]

is constant when the remaining equations hold. A nonzero endpoint mismatch consequently represents a constraint offset across the domain.

The reported numbers are internally consistent.

| Quantity | 201 | 401 |
|---|---:|---:|
| Endpoint-matched \(H\) | 7.556294198291474 | 7.5562989316742355 |
| Fixed-\(\Lambda_5\) \(H\) | 7.556294280967691 | 7.556299014330885 |
| Branch difference | \(8.267621698365701\times10^{-8}\) | \(8.26566495248926\times10^{-8}\) |
| Fixed endpoint mismatch | \(1.9061676071363554\times10^{-4}\) | \(1.9061806116338342\times10^{-4}\) |

The matched and fixed grid shifts are both approximately \(4.73\times10^{-6}\). The paired difference is remarkably stable, supporting the diagnostic.

The fixed-branch grid difference and coarse branch difference are recorded but never gated. More importantly, the constraint mismatch persists under refinement. This establishes sensitivity of the reduced evolution problem, while a constraint-satisfying fixed-\(\Lambda_5\) magnetic solution remains open.

The negative shear flux is genuine. Its conservation applies in a source-free exterior, since inside the magnetized tail its derivative remains proportional to the BI stress difference.

### M5. A06/E06 — The gravity and wave summary overstates the common derivation

**Evidence:** A:459–524; C:58–112,199–224,394–430; R:126–130; O:30,55–60,82.

A06 correctly verifies \(\gamma_{\rm PPN}=1\) and \(4GM/b\) for a prescribed four-dimensional vacuum metric. The velocity-dependent ratio follows separately from supplied current contractions at A:489–499. The Gertsenshtein matrix is supplied at A:502.

Similarly, the wave suite uses prescribed metric coefficients, an independently specified completed-square mixing Hamiltonian, and phenomenological EM couplings.

E06's phrase “Linearized 1PN gravity” and its characterization of all six wave calculations as shared master-floor propagation imply more derivational unity than is demonstrated.

In particular, **no independent Newtonian two-mouth acceleration, active/passive mass relation, or localized five-dimensional source solution follows from these checks.** E06 correctly leaves the two-body problem open.

## Low

### L1. B03 — The saved certification omits a numerical rounding enclosure

**Evidence:** B:1162–1209,1243–1250,1295–1304; J:743–755.

The Peano truncation bound is correct. Ordinary arbitrary-precision evaluation followed by `N[...,16]` supplies no explicit outward-rounding guarantee. The implemented sign certificate also brackets the zero between 4.80 and 4.90. The finer decimal comes from `FindRoot`.

I independently checked the signs using fixed-point integer interval arithmetic, alternating exponential and error-function series through orders 24–25, outward-rounded square roots, and the same 2,000-panel Peano bound.

| \(z\) | Independent conservative enclosure for \(f(z)\) |
|---:|---:|
| 4.80 | \([1.7356,1.7412]\times10^{-7}\) |
| 4.8605 | \([4.52,10.07]\times10^{-10}\) |
| 4.8615 | \([-2.378,-1.822]\times10^{-9}\) |
| 4.90 | \([-1.1053,-1.0996]\times10^{-7}\) |

This independently supports the rounded result **4.861**. The weakness concerns what the stored Wolfram certificate itself establishes.

### L2. A01 — Independence and regularity qualifications should be explicit in stdout

**Evidence:** M:208–227,479–482,588–636,742–771,913–918; O:21.

The unreduced matter variation is genuinely separate from the reduced stress derivatives. Its diagonal comparison uses the Dirac equations, and its off-diagonal cancellation uses real profiles and \(A_w=0\).

These restrictions appear in the JSON scope. They are absent from the stronger stdout metric. The BI manipulations also require the differentiable real branch \(|X|<1\) before taking any critical-field limit.

There are five diagonal components, with four distinct equations under transverse symmetry.

### L3. A12 — Numerical sampling is included under an exact-identity evidence role

**Evidence:** A:872–900; U:53–74; J:191–200.

The degeneracy identities are exact. The curvature evaluations and 301-point positivity scan are numerical. The global convexity argument in A13 concerns a different equal-DOF potential.

A12's claim correctly mentions the scan. The blanket `EXACT_IDENTITY` classification obscures its mixed evidence.

### L4. C02/C03 — Reference observables need more precise descriptions

**Evidence:** C:262–315,318–326,355–364,385–392; J:1292–1307.

C02 explicitly identifies its discretized characteristic reference, which is appropriate. The additional central-ray comparison assumes asymptotic incidence. For the actual launch at \(x=-6\), the corresponding coordinate ratio is \(c(-6)/c(0)=1.274311788703551\), rather than the reported asymptotic reference \(1.2773327473170102\).

C03 uses the positive half-domain for the transmitted centroid, while the WKB integral uses \([x_0,x_{\rm end}]\). Its wording conflates the two integration domains. The actual relative error \(0.00969191176136272\) passes the stated threshold.

### L5. D07 — The larger-box comparisons are not strictly single-variable controls

**Evidence:** B:525–543,2116–2148; C:645–716; J:1320–1337.

The \(L=20\) comparison is closely matched. At \(L=100,200\), the unconfined calculation additionally extends the background and retains only 41 modes. No corresponding enlarged confined modal sum or mode-count refinement is provided.

The slopes \(2.2181647782976053\), \(2.981870965316958\), and \(2.9923284618804624\) support the sampled control. They do not establish an exact limiting power law.

### L6. Provenance — Metadata validation is narrower than its summary suggests

**Evidence:** R:135–175,190–256; U:20,148–166; O:87–99.

`provenanceMetaOk` checks aggregate role counts and the shared-evidence map. It does not compare each record's role against an expected per-ID mapping or authenticate the supplied reference hashes against a separately pinned manifest.

The persisted stdout is reconstructed from `umLogLines`. Engine warnings outside that logger would be absent. The namespace check similarly establishes absence of newly detected unapproved Global symbols, with narrower coverage than a completely isolated kernel-state audit.

These are limitations of the verification machinery. The current artifacts pass the independent consistency checks.

## Positive verification findings

### A00–A01 — Master action and variation

- **Weyl transformation and vacuum bookkeeping:** M:113–155,440–456. The kinetic coefficient, boundary term, fixed-flux Routhian sign and \(F^{-5/3}\) potential factor agree. The vacuum substitution is executed directly and yields \(\Lambda_J+q_5^2/2=\Lambda_5\) under the specified exterior normalization.
- **BI and LLL:** M:196–228,247–316,364–424. The determinant factorization, Landau degeneracy \(qB_0/\pi\), parity-doubled current cancellation and radial constraint are consistent with the Clifford convention.
- **Independent stress variation:** M:600–771. The symmetric basis, inverse-vierbein variation, determinant variation and mixed-index conversion have the correct factors. Both spin connections and their adjoints enter the kinetic bilinears explicitly. The torsion-free connection variation drops under the symmetric metric variation by the antisymmetric three-gamma contraction. I found no hidden spin-connection sign reversal.
- **Charge obstruction:** M:511–548. The displacement identity is correct. For nonzero limiting flux and \(V_3\to0\), its absolute-value form forces divergent local BI energy under the stated vacuum assumptions.
- **Bianchi, tensor and scalar reductions:** M:825–909. The radial identity and isotropic perturbation operators are consistent. The formal Giovannini factorization remains subject to its stated domain restrictions at \(A'=0\).

### A02–A13 — Symbolic results

| Check | Audit result |
|---|---|
| A02, A:104–166 | Independently reproduced upper bounds of 0.7015938073978033, 0.26693285514924564 and 0.4118198392320982. All three printed ceilings are conservative. |
| A03–A04, A:201–375 | The 4D/5D quartic distinction, magnetic speeds, positive BI Legendre inverse and tested cones are consistent. |
| A05, A:381–456 | The matched cancellation and wall splitting follow. With \(r=J_B/J_F\in(0,1)\), \((28+2r)/(16+14r)\) lies strictly between 1 and \(7/4\). |
| A07–A10, A:526–800 | The displayed Clifford, algebraic, conditional Clausius, Hodge and symmetry-reduced identities are consistent within their preparations. |
| A11, A:820–861 | The \(A_{123}\) ghost coefficient is correctly restricted to the tested positive \(F_4^2\) sign. |
| A13, A:969–1139 | The Duhamel mode extraction, Gaussian contractions, proper-time factors, Ward cancellations and \(+1:-3\) normalization are consistent. |
| A13, A:1196–1228 | The sextic ratio \(111/20\) and eighth-order weights \(51:58:51\) versus \(5:6:5\) are correct. |
| A13, A:1231–1288 | The coefficient-sign argument supports the closed-disk bounds \(e-5/2\) and \((31-10e)/6\). The reduced CW convexity proof is sound. |
| A13, A:1290–1313 | The first Maxwell discontinuity reversal occurs at \(Q_{\rm unit}=1+j_{1,1}^2=15.681970642123893\). |

The A03 and A05 coefficient ratios employ different normalizations of the second electromagnetic invariant. Their numerical conventions are compatible after accounting for the factor of four.

### B01–B09 — Numerical results

- **B01:** B:713–729,741–807. The Arch2 and canonical normalizations are distinguished correctly. Independent arithmetic reproduces \(M_5^3/\Lambda^3=119.43508288486194\) for Arch2 and \(326.1473286502577\) for the separately specified physical Stage-A preparation.
- **B02:** B:877–925,1019–1089. The quartic integrand \(Z_4Fe^{-4A}\) and tail exponent are correct. I independently checked all five Riccati–Debye coefficient polynomials. The saved maximum Bessel comparison error is \(1.7701652046003077\times10^{-16}\). Dirac refinement has a step-halving ratio of \(3.9752949644954634\). The photon excitation is correctly identified as a finite-box level.
- **B03:** B:1176–1197,1283–1304. The IBP, monotonicity identity, second derivative and Peano majorant are correct. The independently recomputed maximum winding magnitude is \(7.15762848237341\times10^{-17}\), safely below \(10^{-12}\). The positive real zero is Dirac-only and hard-cutoff specific.
- **B04–B06:** B:1309–1524. The algebraic cone checks, constrained Palatini residuals and fixed-background scalar SL discretization are consistent. The graviton box contains only \(0.009713583327956025\) of the tail-extended normalization, as disclosed.
- **B08:** B:1825–1948. All 27 external numerical comparison values match their referenced JSON fields. The eight internal refinement comparisons are correctly separated from the external checks.
- **B09:** B:1986–2113. The background solutions agree with the rescaled [DFGK construction](https://arxiv.org/pdf/hep-th/9909134) and [Gremm geometry](https://arxiv.org/pdf/hep-th/9912060). The [Giovannini](https://arxiv.org/pdf/hep-th/0106041) and [Randjbar-Daemi–Shaposhnikov](https://arxiv.org/pdf/hep-th/0008079) tests are appropriately described as local applications of published operators. The inverse recurrence addresses the raw SVD's reported zero, although its evaluation remains floating-point.

### C01–C06 and D01–D08

C:199–315,394–526,533–727.

C01 is correctly scoped to a prescribed weak-field well. C02's relative errors decrease from \(0.02369634543380564\) to \(0.00159966351482778\) to \(0.00010323507851771252\).

C04's tiny negative Hessian eigenvalue is consistent with roundoff in a positive-semidefinite completed square. C05 and C06 use the stated matched initial spectrum and perturbative normalization.

D04 tests the specific nonsymmetric derivative kinetic term. D06 correctly distinguishes the analytic negative squared speed from the observed numerical growth of \(10319.421090689213\). Neither establishes a universal exclusion of unrelated two-form or nonlinear EM theories.

## Provenance verification

**Evidence:** R:146–175,190–255; J:1–44,1339–1341; O:85–99.

| Verification | Result |
|---|---|
| Six source SHA-256 digests | 6/6 match |
| Reference JSON SHA-256 digests | 4/4 match |
| Ordered check and seam IDs | 43/43 match |
| Record claims, metrics and seam text against stdout | 43/43 match |
| Symbolic / numerical / control counts | 14 / 15 / 8 |
| Exact / numerical / benchmark / control roles | 14 / 13 / 2 / 8 |
| Shared evidence | D02→B04, D03→C05, D05→B05, D08→B02 |
| `provenance_meta_ok` | Correct for saved records |
| Runtime, engine version, paths and summary | Match |
| Compact payload SHA-256 | Exact match |

The independently reconstructed 46,355-byte compact payload, preserving the exported numerical tokens and JSON escaping and excluding runtime and digest, produced:

```text
5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c
```

There is no detected artifact substitution, stale source digest, reference mismatch, duplicated record, or stdout/JSON discrepancy.

## Summary

The formalization is credible as a collection of conditional symbolic identities, finite-domain numerical verifications, controlled exterior diagnostics and explicitly assumed material laws. The strongest remaining qualifications concern the infinite-exterior particle interpretation, the fixed-\(\Lambda_5\) constraint violation and the distinction between induced microscopic coefficients and imposed slab laws.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 0 | 5 | 6 | 11 |

**Scope:** Blind, read-only audit of the six v4d Wolfram sources and two generated artifacts, including independent Python arithmetic, interval, reference and provenance checks. No full Wolfram rerun, nonlinear two-body solution, infinite-exterior Dirac resonance calculation or microscopic completion is certified.

VERDICT: SCOPED CLEAR