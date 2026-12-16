# Blind adversarial audit — Step 5, Stage C2 v2

**Assessment — NOT CLEAR.** The principal Einstein–scalar reduction, asymmetric wall solution, finite-domain spectral results and archived reproducibility checks withstand inspection. However, W07 overstates the independence of its kinetic verification, W03 compares exterior fluxes at different interfaces from its truncated Green-function calculation, and V02/W01 contain circular sum-rule checks.

The audit was read-only. I inspected only the authorized sources, artifacts, pinned JSONs and determinism receipts. I performed independent Python arithmetic and SHA-256 checks without rerunning Mathematica.

**Citation key**

| Key | File |
|---|---|
| A | `suiteV2B_A_symbolic_action_and_theorems.wl` |
| B | `suiteV2B_B_numerical_bvp_and_modes.wl` |
| C | `suiteV2B_C_controls_and_seams.wl` |
| D | `run_step5_v2b_colliding_bulk_mathematica.wl` |
| H | `unified_model_common.wl` |
| J | `step5_v2b_colliding_bulk_mathematica_results.json` |
| T | `step5_v2b_colliding_bulk_mathematica_stdout.txt` |

## Critical

None identified.

## High

### H1 — W07's independent kinetic integrals are algebraically redundant

**Evidence:** B:1414–1418, 1427–1431, 1481–1498, 1535–1536, 1586–1594. J:1001–1015.

On the left shooting branch, the equations are

\[
W_s=R,\qquad I_{\rm kin,s}=R.
\]

On the right branch they are \(W_u=-R\) and \(I_{\rm kin,u}=R\). Consequently, the kinetic accumulator reproduces the endpoint difference of \(W\) by construction. The target uses \(h=-W/(3M)\), making the comparison an identity even if the shared radicand is incorrect.

The archived relative errors of `1.1617362696735501e-15`, `5.431496244052224e-16` and `1.7949989083875647e-15` therefore establish integration consistency. They cannot establish independent kinetic verification.

The Virial accumulator has a genuinely different integrand and survives this objection. The shooter itself also supplies meaningful independent evidence against the spatial BVP.

**Fix:** Reconstruct \(s(w)\) from the shooting coordinate, independently differentiate it and quadrature \(K(s)(ds/dw)^2\). Alternatively, compare matched physical intervals against independently evaluated spatial BVP integrals. Reclassify the present kinetic tests as reconstruction consistency.

## Medium

### M1 — W03's nominal \(L=9.5\) interface is inconsistent

**Evidence:** B:507, 592–608, 646–656, 689–696, 1037–1041. J:376–380, 620–628.

The fine grid has \(\Delta w=0.08\), giving \(9.5/\Delta w=118.75\).

- The truncated Green-function calculation ends at \(|w|=9.44\).
- The exterior Schur-complement calculation starts at \(|w|=9.52\).

The individual Schur comparisons use consistent local Bessel impedances, but they do not verify the actual interface used by the truncated solver.

The discrimination remains significant. The DtN error is `2.8115712998773454e-6`, approximately 2.67% of the Neumann error. Both exterior flux discrepancies are below 2.5%.

**Fix:** Select one boundary-node index per side and reuse it in both calculations. Archive the realized coordinates and compare the reconstructed Schur-complement Green function with the full-box result.

### M2 — V02/W01 sum-rule verification is circular

**Evidence:** A:614–626, 709–715. B:331–334, 450–454, 466, 925–926. J:397, 411–412.

V02 constructs `sumRuleExpr` but never tests it. Its operative residual substitutes the assumed background equation directly into itself.

W01 defines

\[
A'_L=A'_R+\frac{1}{3M}\int K s'^2\,dw
\]

using the same cumulative quadrature subsequently used to calculate the wall tension. The reported `2.6819983974729357e-16` sum-rule error follows from this construction.

The continuous sum rule is mathematically correct under the stated asymptotic premises. The difference rule and W07 vacuum-curvature checks provide additional evidence.

**Fix:** Test the integrated rule using independently obtained vacuum curvatures and independently evaluated tension, with explicit finite-tail corrections. Label the existing residual as reconstruction consistency.

### M3 — K04's BVP gate cannot distinguish radiation boundary conditions

**Evidence:** C:179–200, 213–218. J:1112–1139.

The implemented Robin boundary coefficients are correct. However, the chosen momenta and box make the gate insensitive to replacement by ordinary Dirichlet or Neumann conditions.

For the same discrete interior operator, independent arithmetic gives maximum relative errors of approximately `0.004962809790010736` for either replacement across the four tested momenta. Both pass the existing `0.005` threshold.

Thus the BVP supports the flat \(1/p\) behavior but does not discriminate the claimed radiation-boundary implementation. The separate flat-limit spectral calculation remains meaningful.

**Fix:** Include momenta with \(pL\lesssim1\), explicitly require incorrect boundary conditions to fail, and retain the existing ultraviolet discretization check.

### M4 — W07 does not enforce matching of the final five-ODE solution

**Evidence:** B:1402–1455, 1459–1474, 1529–1545.

Brent matching operates on the scalar-only shooting system. The final five-ODE system is then integrated independently at `parShoot`, but its returned `mismatch` is neither gated nor archived.

Additionally, `minRadSeen` and `maxImSeen` are sampled from interpolating functions at 1,001 points per branch. The stronger statement that every shooting evaluation is checked is unsupported.

**Fix:** Gate and archive the final five-ODE mismatch, verify both integration domains reach the intended endpoints, and qualify the radicand diagnostics as sampled checks or instrument actual RHS evaluations.

## Low

### L1 — W01 discretization order is inconsistently described

**Evidence:** B:5–8, 50–85, 275, 346–348, 939–947, 1204.

The source variously describes fourth- and sixth-order Newton discretization. The centered seven-point stencil is sixth order, but the first interior second-derivative stencil has seventh moment \(-308\), producing an \(O(h^5)\) local truncation term. The Jacobian also uses finite-differenced coefficient derivatives.

**Fix:** Document the actual interior and boundary orders and describe the Jacobian as mixed analytic/numerical. Establish global convergence order separately.

### L2 — V06's counterterm metric overstates its zero set

**Evidence:** A:916–932, 972–975. T:22.

The counterterm vanishes on the two-amplitude subspace and shifts both shear and longitudinal Hessians, as required. The wording “ct vanishes on (phi,psi) only” is stronger than demonstrated.

For \(\phi=\psi=0\), its averaged quadratic form is proportional to

\[
2T^2-d(d-1)L^2,
\]

which also vanishes for nonzero \(T=\sqrt{d(d-1)/2}\,L\).

**Fix:** State that the counterterm is invisible on the two-amplitude subspace and detectable through the additional Hessian channels.

### L3 — K03 misstates its warp normalization

**Evidence:** C:155–172. J:1101–1108.

`aCoreMax` is calculated on \([-3,3]\), while the integrals extend to 10 and 14. Independent evaluation gives \(A(-10)-A(-3)=0.8944464835214159\) and \(A(-14)-A(-3)=1.4055575946325274\).

The reported ratio `2.898506332789143` is valid under the common normalization. The claim of global \(A_{\max}=0\) is inaccurate.

**Fix:** Describe the normalization as a fixed core reference. Retain the common reference across boxes.

### L4 — S03 and S04 contain overbroad or stale descriptions

**Evidence:** D:79–89. J:289–295, 638–639, 658–659, 678–679.

S03 describes emergent gravity too generally given the Euclidean weak-field preparation and the unresolved S05/S06 questions. S04 reports smoothness near `0.064`, whereas the archived fine values are `0.051286347604956706` and `0.05180331138951345`.

**Fix:** Restrict S03 to the demonstrated weak-field response and exterior crossover. Generate S04's numerical description dynamically.

### L5 — W05 precision refinement has narrower coverage than its headline

**Evidence:** B:839–863, 1100–1122. J:694–705, 830.

The WP24/WP36 comparison covers only ZeroEps at \(r/\ell_{\rm eff}=1,1000\). Returned observables undergo machine-precision conversion before comparison. The archived `0.0` establishes equality at output precision.

**Fix:** Preserve arbitrary precision through subtraction, archive individual differences, and identify the two tested radii explicitly.

## Verification summary

| Area | Independent audit result |
|---|---|
| **V01 gravity and Dirac** | Weyl powers, lapse dependence, Hamiltonian signs and three-warp variation consistent. Independently checked all 25 Clifford anticommutators and five adjoint identities. Covariant stress has the stated on-shell diagonal and real-profile, \(A_w=0\) off-diagonal restrictions. A:123–169, 208–249, 438–481. |
| **V01 BI** | Live-lapse homogeneity holds. The altered electric denominator produces \(E\Pi_E/2\). Parallel-field expansion gives the classical quartic \(Z_4(E^2+B^2)^2/(8b^2)\), hence \(c_G/c_F=1\). A:171–205. |
| **V01 scalar SL** | Direct perturbed Einstein equations are present. The constrained reduction avoids division by \(A'\). Since \(PA''=-e^{-2A}/(3M)\), \(v_g=A'\) solves the zero-mode equation exactly. Requires \(Ks'^2>0\) and generic momentum for constraint elimination. A:501–588. |
| **V02–V05** | Concavity bounds, local crossing constraint, Bessel identities, Schwinger bounds, harmonic pole and detuning derivative are consistent, subject to M2. Multiplet weights, constitutive coefficients, leading width asymptotic and thin-wall bending coefficients are supplied premises. |
| **V06–V07** | Correct dimension-specific coverage, singular clock load in \(D=3\), longitudinal decoupling, shear normalization and diagonal obstruction. Double-zero integrability gives \(m_\chi^2>12k^2\). Bessel IR limit is \(1/(2\beta)\). A:850–975, 981–1068. |
| **W01** | Independently recovered \(M=326.1496582740337\), tension `0.39553957420999586`, total lower bound `6386.159244959309` and fitted slope `-2.4440119234856095`. All four archived principal BVPS have zero Newton failures and zero LM fallbacks. J:328–498, 546–548. |
| **W02** | Three positive finite-domain lowest eigenvalues. Independent gauge residual refinement `3.997861359580884`. Generic zero solution correctly distinguished from finite Dirichlet eigenstates. J:549–580. |
| **W03** | Maxwell zero eigenvalue `1.3310418186334685e-14`. Correct separation of classical BI from the independent Schwinger diagnostic. Recovered Bessel orders `3993.886204440023` and `11216.754553458853`. Four recurrence pairs implemented. M1 applies. |
| **W04** | Square adjoint SVD, both residuals below \(3\times10^{-14}\), fine charge and gravitational overlap deviations below \(10^{-11}\). Positive short-range TT splitting `2.017580132399166e-3`. B:765–834, 1070–1082. |
| **W05** | Recomputed all archived potential ratios from the stored spectral terms to within `1.1102230246251565e-16`. Thin-wall preparation correctly separated from thick-wall exchange. L5 applies. |
| **W06** | All 16 Wolfram/Python values independently retrieved and compared. Maximum archived relative discrepancy `7.988848668535948e-4` occurs for Dirac mass and passes its `1e-3` gate. |
| **W07** | Independently recovered analytic benchmark width `0.6894191567741252`, barrier ratio `0.9972119279983415`, shooting parameter discrepancy `3.261113531819783e-8` and sensitivity discrepancy `2.552527788598188e-7`. Exterior tails contribute approximately 97.18% of the sensitivity integral. H1 and M4 apply. |
| **K01–K05** | Five distinct live control calculations. K01 sign independently confirmed. K02 uses a shifted seed followed by genuine Newton solves, maximum residual `9.322265182021283e-13`, baseline chiral null `-1.3963274980710594e-12`. K03 values dynamically formatted. K04 has the correct \(10^{-9}\) scaling, slope `-1.9999996623159497` and maximum gamma deviation `1.1780953945716988e-6`. K05 ratio `1.2222378087690975`. |
| **Namespace and metadata** | Exactly 20 explicit Global API references, zero reported unexpected names, correct ordered 19 checks and six seams, correct evidence roles including W06 benchmark status. Shared-control count dynamically computed as zero. This counts declared evidence sharing, while K05 legitimately reuses W01 backgrounds. D:106–159. |
| **Provenance** | Independently rehashed all five authorized Wolfram files, all three pinned upstream JSON files and all three upstream canonical payloads. Every hash matches. All six archived frozen-script hashes agree with the pinned Step 4 manifest. The other five frozen source files were outside the inspection allowlist, so their current bytes were independently verified only through the archived W06 evidence. |
| **Determinism and guard** | Both runs exited zero. Both stderr files empty, zero emitted warnings, zero swap across all 145 A2 and 144 B2 samples, zero recorded memory events, verified 16 GiB caps. JSON differs only at line 1211 and stdout only at line 67, both runtime fields. Computational payloads are bit-exact. |

**Independently recomputed Step 5 canonical SHA-256**

`228dec99faa737a983eb1050d758eb68588725dda3d90319f02b20b88b3f79eb`

The evidence supports the scoped static asymmetric wall and its finite-preparation diagnostics. Infinite-domain stability, microscopic matching, physical thick-wall PPN recovery, and dynamical two-body 0PN free fall remain open. No repository files were modified or committed.

**NOT CLEAR | Critical: 0 | High: 1 | Medium: 4 | Low: 5 | Scope: Step 5 Stage C2 v2, native Wolfram Mathematica 15.0.1, V2B_ZeroEps_AsymLocked (bareLam5 = 0, c4Flux = 0, epsCore = 0), V01–V07, W01–W07, K01–K05, S01–S06, authorized provenance and detA2/detB2 evidence only.**