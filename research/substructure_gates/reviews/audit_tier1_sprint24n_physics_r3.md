# S24N — Blind Round 3 physics audit

**Scoped clearance.** The Round 2 HIGH and both MEDIUM findings are resolved. Two LOW findings are resolved, and the remaining LOW finding is partially resolved. All **18/18 saved numerical checks** independently satisfy their implemented predicates. Three LOW caveats remain.

I inspected only the five authorized files, performed independent arithmetic and algebraic checks, and ran no simulations or file modifications.

Citations use **S24** for the engine, **J** for its saved JSON, **S23** for the dependency, and **R1/R2** for the previous audits.

## 1. Round 2 disposition

| Severity | Finding | Round 3 assessment |
|---|---|---|
| HIGH | Physical TT interpretation | **Resolved** through explicit restriction to coordinate-TT seeds |
| MEDIUM | Coordinate-dependent stability diagnostics | **Resolved** |
| MEDIUM | Extended independent reference | **Resolved** through qualified agreement and achieved constraint reporting |
| LOW | Missing mixed transverse derivatives | **Resolved** |
| LOW | Obsolete mass and synchronization comments | **Resolved** |
| LOW | Spectral derivative consistency and CMC acceptance | **Partially resolved** |

### HIGH — Coordinate-TT preparations

The five normalized matrices span the Euclidean coordinate-transverse traceless spatial subspace for each selected axis. Both position and velocity quadratures are evolved separately, yielding 20 distinct preparations.

The local solve changes only \(\delta P_{0a}\). The revised source and ledger explicitly acknowledge that neither physical-metric TT orthogonality nor linearized ADM constraint compatibility is imposed.

The Round 2 Kasner counterexample remains valid, but the revised interpretation accommodates it.

Independently recomputed from the 20 saved records:

- Maximum initial \(\delta C\) RMS `1.1518470989965476e-17`
- Maximum peak gain `1.8908164621914216`

The demonstrated result is finite-time numerical boundedness for these preparations. Physical polarization stability remains open.

**Evidence:** S24:32–46, 998–1037, 1292–1317, 1459–1469, 1512–1533. J:10–12, 908–1174. R2:21–51.

### MEDIUM — Stability diagnostics and damping

The ledger explicitly identifies the energy norm, componentwise GH constraint RMS and coordinate-time gains as chart-, slicing-, field-normalization- and lattice-dependent diagnostics.

The N12 corner random-seed results independently reproduce the intended distinction.

| \(\kappa\) | Final \(\delta C\) RMS |
|---:|---:|
| 0 | `1.7098840135060938` |
| 1 | `1.064227526184264` |
| 2 | `0.6993586435667012` |

At \(\kappa=1\), the initial value is `0.9535593893091958`. The N12 predicate correctly tests improvement across damping strengths. All six N16 random-mode preparations independently satisfy endpoint decay.

**Evidence:** S24:982–995, 1393–1408, 1432–1437, 1512–1520. J:10, 1392–1460, 1462–1655.

### MEDIUM — Extended \(K=-1/5\) reference

The extended calculation is now correctly described as GH spectral self-refinement plus agreement with a coarser independent CMCSH evolution.

| Quantity | Saved value |
|---|---:|
| GH N16 versus GH N24 maximum relative observable difference | `3.899275713623727e-11` |
| GH N16 versus CMCSH N16 maximum relative observable difference | `6.645505616498398e-08` |
| CMCSH N16 `cf.H_rms` | `1.2388828088473458e-05` |
| CMCSH N16 `cf.M_rms` | `4.4267229784739145e-07` |
| CMCSH N16 `cf.K_cmc_rms` | `2.5881794625161987e-06` |
| CMCSH N16 `cf.W_sh_rms` | `6.442439683908033e-05` |

The separately reconstructed CMCSH Hamiltonian RMS `1.2365823601747133e-05` is consistent with the use of a different discrete Ricci evaluation. Both values are retained transparently.

The extended comparison establishes observable agreement. Independent CMCSH refinement and comparable absolute solution accuracy remain unestablished.

**Evidence:** S24:551–586, 693–714, 779–785, 796–805, 1503–1510. S23:922–967, 1187–1207, 1402–1424. J:600–656.

### LOW — Full curved mixed derivative verification

**Resolved.** The new nonlinear check uses a genuine \(4\times4\times4\times4\) spatial grid with

\[
h=\frac{\pi}{2},\quad
\theta_3=\frac{\pi}{2},\quad
\theta_4=-\frac{\pi}{2},
\]

giving

\[
q_3=\frac{2}{\pi},\qquad
q_4=-\frac{2}{\pi},\qquad
L_3=L_4=\frac{8}{\pi^2}.
\]

Consequently,

\[
-2g^{34}q_3q_4\,\delta g
=\frac{8}{\pi^2}g^{34}\delta g
\]

is active. The nonlinear comparator independently implements it through \(2g^{34}D_3D_4g\). Both transverse diagonal terms, all four active–transverse spatial mixed terms and both time–transverse terms are exercised.

The saved relative error is `3.899204112640698e-11`, comfortably below `1e-8`.

The check verifies the combined FD2 tangent action for this preparation. It does not separately identify every coefficient or establish universal tangent accuracy.

**Evidence:** S24:952–979, 1040–1125, 1289–1290, 1426–1428. J:903–907.

### LOW — Obsolete comments

The obsolete box-doubling, graviton-mass RG and shared initial-clock comments have been removed. The fixed-torus sensitivity interpretation and separate synchronized clocks agree with the executed comparisons.

**Evidence:** S24:813, 1218–1228, 1368–1391, 1522–1526. J:11, 883–887, 1684–1715.

## 2. Remaining LOW caveats

### LOW-1 — Spectral derivative consistency remains unresolved

**S24:126–127, 371–376, 433–434, 448–468, 498–526, 1510. J:9.**

Spectral evolution uses \(\partial_tg=\mathcal F P\), while CMC reconstruction uses stored \(P\). Unfiltered initial high-frequency coefficients can therefore produce a discrepancy.

The revised ledger acknowledges the unfiltered initialization. It neither removes nor quantifies the derivative discrepancy. No failure of the saved benchmark is demonstrated.

### LOW-2 — The CMC residual gate has narrower coverage than advertised

**S24:23–24, 543–548, 681–690, 754–765, 1221–1225, 1503–1510. J:9, 361–366, 591–613, 709.**

I independently recomputed the maximum across all 14 primary GH benchmark reconstructions:

\[
\boxed{8.796574579861272\times10^{-13}<10^{-10}}.
\]

The predicate is correctly implemented and contributes to aggregate PASS.

However, the zeroed-gauge control and four mass-deformation controls discard their reconstruction residuals. The independent CMCSH references also report CMC RMS residuals above `1e-10`.

The statement that *all* CMC slice residuals are gated should be restricted to the 14 primary GH benchmark reconstructions. Alternatively, retain and gate the additional GH control residuals.

### LOW-3 — Flat instability-band statement needs a continuum qualification

**S24:12–14, 130–140, 175–199, 225–244, 1498–1501. J:8.**

The stated \(0<|k|<\kappa/\sqrt2\) instability band is correct in the continuum limit. For the actual direct-diagonal lattice symbol, the longitudinal characteristic polynomial at \(q=1/2\) is

\[
(\lambda^2+\tfrac52\kappa\lambda+L)
(\lambda^2+\kappa\lambda+L)
-\tfrac12\kappa^2|Q|^2.
\]

The discrete instability criterion is therefore

\[
L^2<\tfrac12\kappa^2|Q|^2.
\]

For an axial FD2 wave at \(h=0.1,\ \kappa=1\), the cutoff is `0.7068123741348185`, slightly below the continuum cutoff. This qualification leaves the sampled \(k=0.25\) result and its PASS predicate intact.

## 3. Mandatory physics gates

### Gate 1 — Bare-parameter consistency

**PASS within the stated comparison scope.**

The primary vacuum comparisons share the prescribed amplitudes \((0.15,0.12)\), conformal construction, \(K_0=-1\), Kasner exponents and vacuum equations. FD2 and spectral York preparations are discretizations of that common prescription. FD4 explicitly uses spectral Cauchy data.

The coupled background and tangent RK4 stages consistently share their time, reference connection, damping strength and trace-reversal coefficient.

The synchronized Nyquist control starts at \(t=1.05\) and ends at \(1.85\). Its independently recomputed composed/direct final-gain ratio is `4.565082809239717`.

The mass control deliberately varies \(\mu\) with fixed preparation and torus. Its independently reproduced doubling ratios are `3.9947615925602284`, `3.9790583274053333`, and `3.91628118824873`.

I found no hidden parameter fitting or incompatible bare preparation within the claimed comparisons.

**Evidence:** S24:67–70, 331–358, 618–641, 1128–1168, 1218–1228, 1368–1391. S23:1051–1080, 1173–1177, 1210–1226, 1533–1545. J:341–352, 883–887, 1684–1715.

### Gate 2 — Coordinate, slicing and gauge invariance

**Qualified PASS within the marked CMC benchmark and explicitly coordinate-dependent numerical screen.**

- The future-normal orientation, induced metric, extrinsic-curvature sign and vacuum electric-Weyl contraction are consistent.
- Volume and electric-Weyl averages have geometric meaning under the stated CMC prescription and domain normalization.
- Killing and KK quantities retain their common marked-generator dependence.
- Same-coordinate-time comparisons and coordinate Fourier components remain legitimate negative controls.
- Energy gains and GH constraint RMS values are numerical diagnostics in the tested chart and discretization.
- The curved wrong-\(q\) final constraint ratio independently reproduces `4.974865605654704`. Both final energy gains remain below unity. The evidence establishes inferior sampled damping and regrowth.
- Finite FD stencil support is correctly distinguished from continuum null propagation, with nonlocal operations explicitly acknowledged.

The spectral and CMC qualifications in LOW-1 and LOW-2 apply.

**Evidence:** S24:498–595, 665–690, 716–746, 1495–1534. J:5–12, 374–421, 710–723, 1656–1683.

## 4. Independent verification of saved checks

I reevaluated the predicates from the saved measurements, including seed counts, extrema, damping inequalities, convergence ratios, corner symbols and aggregate flags.

| Group | Independently verified | Result |
|---|---:|---|
| G1 — Flat symbol and damping | 4/4 | PASS |
| G2 — Geometric benchmark and locality | 6/6 | PASS |
| G3 — Controls and transverse screen | 8/8 | PASS |
| **ALL_PASS** | **18/18** | **PASS** |

Additional independently reproduced quantities:

| Diagnostic | Value |
|---|---:|
| Kasner RK4 error ratio | `16.935487864501983` |
| FD2 Weyl convergence ratio | `3.892790687698753` |
| FD4 Weyl convergence ratio | `15.676301809839536` |
| Extended FD2 Weyl convergence ratio | `3.854181540409212` |
| Extended FD2 constraint damping ratio | `6.547658216221164` |
| Maximum transverse peak gain | `1.5269722529004617` |
| Corner half-step peak difference | `0.013566147717537058` |

**Evidence:** S24:288–325, 748–809, 1393–1484, 1494. J:317–323, 709–732, 1716–1726.

## Final assessment

No CRITICAL, HIGH or MEDIUM defect remains within the revised scope.

Clearance covers the effective vacuum GH engine, marked CMC benchmark agreement, flat-symbol checks, synchronized controls and sampled finite-time coordinate-dependent numerical stability screen, subject to LOW-1 through LOW-3 above.

Physical curved-background TT polarization stability, unrestricted nonlinear four-spatial-dimensional stability, microscopic gravity emergence and two-body free fall remain open.

VERDICT: CLEARED