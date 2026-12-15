# Stage C v4d — Independent adversarial audit

**The formalization supports a scoped clearance.** I found no fatal sign error in the coupled action, no failure of the principal symbolic obstructions, and no discrepancy between the saved payload and the working-tree sources. Several claims exceed the evidence produced by their verification predicates.

This was a read-only audit. No files were modified, no Wolfram jobs were launched, and no prior review reports were consulted.

## Audited revision

- Schema `step4_mathematica_v4`, revision `v4d`.
- Repository HEAD `16bc5c5ae0108b48894ddaf7bf0a0dc688fb6262`.
- Audited payload SHA-256 `57896de5b36f385e5827e026c2402f3d1353c80c9eb6ad127539a7f2b1ac6c60`.

**All eight audited files differ from HEAD.** The working-tree snapshot is internally consistent. HEAD contains an earlier payload, as established by comparing its Git blobs directly.

The following citation abbreviations refer to files under `research/substructure_gates/`.

| Key | File |
|---|---|
| A0 | `mathematica/suiteA0_master_action_and_coupled_pdes.wl` |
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

None identified within the explicitly restricted classical, effective-field-theory and finite-domain preparations.

## Medium

### M1 — The independent Dirac stress variation omits a necessary intermediate check

**A0:582–587, 639–706, 709–738**

The bosonic variation is genuinely independent. It perturbs the full inverse metric in all 15 symmetric directions and recomputes the scalar density, five-form contraction and BI determinant.

The Dirac calculation also contains a genuine independent variation, but its justification for dropping the spin connection is incomplete.

Antisymmetry eliminates the contracted torsion-free \(\delta\omega\) contribution in symmetric vierbein gauge. The variation of the inverse vierbein multiplying the **background** connection still requires evaluation. The derivative arrays at A0:639–666 contain gauge and ordinary derivatives only.

For an anisotropic diagonal background, the missing symmetric off-diagonal contribution is proportional, up to frame conventions, to

\[
(c_a-c_b)\sum_s\bar\psi_s\Gamma_s^{abw}\psi_s.
\]

I find this vanishes for the stated preparation. The transverse spin-flip bilinears vanish, the \(xy\) coefficient vanishes by equal transverse warps, and the potentially surviving \(03w\) bilinear cancels between the parity partners.

The reported result therefore survives my analytical check. The executable verification has not independently established this cancellation.

The four on-shell substitution rules at A0:711–716 have the correct signs. Their use is legitimate because the raw and rescaled spinor variations differ by Dirac EOM terms.

### M2 — B02 overstates the infinite-exterior verification

**B:874–920, 925–1009, 1059–1092; J:665–691, 229**

For exponential exterior coefficients, the decaying solution and outward logarithmic derivative are correctly

\[
f=x^\nu K_\nu(x),\qquad
-\frac{f'}f=kx\frac{K_{\nu-1}(x)}{K_\nu(x)},
\qquad \nu=1+\frac{\beta}{k}.
\]

The implemented boundary contribution has the correct sign. However:

- The exponential exterior is an asymptotic continuation of the numerical slab.
- The actual solver uses a truncated Debye expansion.
- The high-precision Bessel comparison tests \(x=10^{-6},10^{-2},1,100\). From the saved \(k\) and endpoint warp, the production arguments at \(L=20\) reach approximately **4113.1**.
- The Dirichlet comparison covers only \(q=0.1\).
- The \(L=14\) comparison and Dirichlet comparison are recorded without acceptance gates.

The measured agreement is excellent. The infrared residue is `1.0000003955970267`, and the maximum \(L=16\) versus \(20\) relative difference on the designated band is `1.0970074545754397e-11`.

These establish strong numerical evidence for the Coulomb response. The word **“proves”** in J:229 exceeds that evidence. A resonance interpretation of the finite-box excitation also requires a spectral or scattering calculation.

### M3 — B03’s first-zero certificate contains an uncertified numerical step

**B:1153–1192, 1197–1225; J:729–740**

The integration-by-parts identity and monotonicity argument are sound. In particular,

\[
\frac{d}{da}\left(a\frac{I_{3/2}}{I_{5/2}}\right)
=\frac{e^{-a}(I_{3/2}-I_{5/2})}{I_{5/2}^2}>0
\]

supports the claimed uniqueness on the positive real axis.

The existence bracket uses adaptive `NIntegrate` and comparison of two Gaussian quadratures. Neither provides a rigorous enclosure of the continuum integral as implemented.

The signs are numerically convincing:

- \(f(4.80)=1.738042565345349\times10^{-7}\).
- \(f(4.90)=-1.1028683124280755\times10^{-7}\).
- Quadrature discrepancy `1.4230153513872246e-19`.

I accept `4.86074413300599` as a well-supported numerical positive Dirac-only root. The stronger machine-certified continuum claim requires a validated error enclosure.

### M4 — The action and physical normalization are presented incompletely

**A0:119–155, 440–450, 471; B:647–651, 713, 738–746, 779–780; R:75–80; O:7–12; J:590–602**

The printed low-energy action omits the explicit \(\epsilon Z_4+\Lambda_J\) terms. The executable action uses abstract `vPot`, while a separate bookkeeping expression establishes the vacuum identity.

There is also a normalization distinction worth making explicit. Arch2 uses

\[
M_5^3/\Lambda_{\rm slab}^3=C_\phi/(3\kappa_5),
\]

whereas the canonical action as displayed gives \(1/(3\kappa_5)\). The saved Arch2 values yield respectively `119.4350828848619` and `114.93238997112864`.

An overall action normalization reconciles these conventions. Its mapping into the normalized matter and gravitational sectors should be stated. The physical Stage-A slab consistently includes its loop prefactor.

## Low

### L1 — A01 prints a false extra equality

**A0:512–531, 884; J:60; O:20**

The metric string prints

\[
X(\rho+\mathrm{base})=bF^{-2/3}\Pi/V_3=0.
\]

The last equality is false for nonzero flux. The actual residual being tested is the difference between the two expressions. E01 gives the correct identity.

### L2 — Several symbolic summary numbers lose their mathematical qualifications

**A:140–164, 397–432, 1319–1321; J:204, 507, 557–564, 570–583**

- E04's `1.41..1.62 for u>0` describes selected samples. At \(u=0.01\), the same formula gives approximately `1.0765052484553972`. The general result is \(1<c_2/c_1<7/4\).
- A13's printed kernel bounds apply to normalized deviations, not the kernels themselves.
- A13's printed `M5^3=0.65205` is the reduced moment. The physical single-multiplet coefficient is `1.1648118880366344e-3`.
- A02 rounds two displayed upper bounds downward. The stored values exceed `0.70159` and `0.26693` slightly.

None changes the underlying inequalities.

### L3 — Fixed-\(\Lambda_5\) sensitivity is below the reported grid displacement

**B:1564–1569, 1686–1694, 1706–1732; J:954–992**

The measured fixed-\(\Lambda_5\) width difference is `8.26566495248926e-8`. The endpoint-matched 201-to-401 width difference is `4.733382761301641e-6`, approximately 57 times larger.

The direction of magnetic thinning is robust. The precision of the differential sensitivity remains unverified because the fixed-\(\Lambda_5\) branch lacks a corresponding refinement comparison.

The fixed branch also retains its explicitly acknowledged constraint mismatch.

### L4 — C02 uses a discretized characteristic reference

**C:226–315; J:1246–1256**

The characteristic solution \(u(x,t)=c(y)u_0(y)/c(x)\) is correct. Its reference FFT uses numerical quadrature, cubic interpolation, root finding and a 16,384-point grid. The evolved grids use first-crossing time steps.

The convergence evidence is persuasive. The reference is numerically evaluated, and its rectangular-window spectral centroid is resolution-dependent. “Exact characteristic solution” accurately describes the formula.

### L5 — Two kill-control conclusions need narrower wording

**A:818–859; C:367–375, 567–610, 625–635; J:429–433, 453–457**

D04 establishes three negative kinetic directions for the particular gauge-breaking derivative action. Gauge breaking alone does not imply three ghosts. A conventional massive two-form supplies a counterexample.

D06 establishes negative linearized squared speed and catastrophic numerical amplification. Its `blewUp` flag means a threshold crossing at growth above \(10^4\). It does not establish a nonlinear finite-time singularity.

### L6 — B09 mixes published analytical solutions with locally constructed operator tests

**B:1917–1927, 1951–2034, 2051–2078; J:1213–1235**

The [DFGK](https://arxiv.org/pdf/hep-th/9909134) kink and [Gremm](https://arxiv.org/pdf/hep-th/9912060) background are legitimate analytical benchmarks after convention changes.

The [Giovannini](https://arxiv.org/pdf/hep-th/0106041) and [Randjbar-Daemi–Shaposhnikov](https://arxiv.org/pdf/hep-th/0008079) tests apply published operator structures to selected local preparations. Their reported numerical eigenvalues are not published reference eigenvalues.

The inverse recurrence is mathematically exact. Its floating-point evaluation gives an estimate of `9.35073278277378e-13`. Calling the raw SVD zero “underflow” is misleading at this magnitude.

### L7 — Provenance checks are internally consistent but incompletely enforced

**R:155–169, 182–218, 228–246; U:53–126**

`allValid` checks IDs, pass counts and namespace cleanliness. It does not enforce the expected evidence-role distribution or shared-evidence mapping.

The saved stdout is reconstructed from `umLogLines`. It cannot establish the absence of unrelated kernel diagnostics. Probe 50 is hashed without contributing a benchmark comparison.

## Results independently sustained

| Sector | Audit conclusion |
|---|---|
| A00–A01 | Correct Weyl kinetic factor, top-form Routhian sign, BI determinant, Landau degeneracy, parity cancellation, Gauss law and radial Bianchi identity. The uniform-charge obstruction follows on the real BI branch with decreasing exterior volume. A0:104–155, 196–228, 247–424, 505–555, 792–799. |
| A02–A12 | Hard-cutoff TT disk argument is valid within its stated domain. A05 matched-mass cancellation and strict wall splitting follow. A06 assumes the four-dimensional potential. A11 correctly scopes the three-form sign. A12 establishes local degeneracy and a finite scan. A:104–164, 397–453, 459–521, 834–898. |
| A13 | Duhamel weights, \(+1:-3\), \(8/3\), \(111/20\), and \(51:58:51\) versus \(5:6:5\) check out. The closed-disk bounds are \(e-5/2\) and \((31-10e)/6\). The first Maxwell discontinuity sign change occurs at \(1+j_{1,1}^2\). A:967–1137, 1194–1255, 1288–1310. |
| B01/B06 | Both slab preparations show credible fourth-order background convergence. The fixed-parameter scalar SL operator has the correct positive quadratic form on its finite-domain preparation. Infinite-domain coupled stability remains outside this evidence. B:225–347, 818–850, 1425–1496. |
| B02/B03 | \(I_4=8.385933077017855\) in the box, estimated tail `1.454700678975117e-14`. Dirac refinement ratio `3.9752949644954634`. Independently recomputed maximum winding magnitude `7.15762848237341e-17`, below `1e-12`. J:665–753. |
| B04–B08 | Palatini algebra and nonlinear residuals are consistent. B07 gives negative shear flux `-1.737843412150749e-6` and fixed-\(\Lambda_5\) mismatch `1.9061806116338342e-4`. All 27 external comparison values agree with their named reference paths. All eight internal convergence differences recompute correctly. J:755–1212. |
| C01–C06 | Prescribed-background wave experiments are internally coherent. C02 errors decrease by factors approximately 14.81 and 15.50. C06 correctly identifies its perturbative truncation residual. C:199–315, 378–526. |
| D01–D08 | D07 preserves the supplied warped background and Dirac source, obtaining slopes `2.2181647782976053`, `2.981870965316958`, `2.9923284618804624`. These are finite-box, 41-mode, two-radius measurements. C:637–716, J:1274–1290. |
| E01–E06 | The principal open problems are acknowledged. Neither the prescribed weak-field tests nor the stationary slab calculations derive draining-mouth Newtonian free fall. R:94–129. |

## Provenance verification

Every digest below was independently recomputed from the working-tree bytes.

| Verification | Result |
|---|---:|
| Wolfram script SHA-256 | 6/6 match |
| Reference JSON SHA-256 | 4/4 match |
| Compact core payload SHA-256 | Exact match |
| Ordered check IDs | 37/37 |
| Ordered open seams | 6/6 |
| Stdout record and seam strings | 43/43 verbatim |
| Symbolic / numerical / benchmark / control evidence roles | 14 / 13 / 2 / 8 |
| Shared controls | D02←B04, D03←C05, D05←B05, D08←B02 |
| Failed records | 0 |

The payload digest reproduces using the compact JSON core with original numeric lexemes and escaping preserved, excluding `runtime_s` and `payload_sha256`, consistent with R:228–234. Header, runtime rounding, summary counts and saved paths also agree.

## Summary

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 0 | 4 | 7 | 11 |

**Scope:** Read-only source, mathematical, numerical-method, literature and artifact-provenance audit of the working-tree v4d snapshot. Clearance applies to the restricted equations, preparations and saved numerical evidence with the qualifications above. It excludes independent Wolfram execution, rigorous numerical enclosures, general unrestricted covariant matter configurations, infinite-domain nonlinear stability, microscopic BI completion and a two-body 0PN derivation.

VERDICT: SCOPED CLEAR