# S23N — Independent blind R2 physics audit

**Result — revisions required.** The original FD2 sign defect is corrected. The revised York operator is mathematically consistent, but its solver verification remains incomplete for the reversal and Courant-halving preparations.

| Severity | Remaining findings |
|---|---:|
| CRITICAL | 0 |
| HIGH | 0 |
| MEDIUM | 1 |
| LOW | 3 |

**Audit scope.** I inspected the complete S23N implementation, its saved JSON and the R1 report. Both authorized dependency paths are absent. The actual imports at P 101–102 have different filenames and were excluded under the blind-audit restriction. Consequently, independent verification of the dependency internals remains open. No Python was executed and no files were modified.

Citations use **P** for S23N Python lines and **J** for JSON lines.

## Remaining findings

### MEDIUM-1 — Reversal solver residual verification is incomplete

**P 1133–1149, 1300–1314, 1544–1571, 1690–1703, 1799–1800. J 1059–1082, 1276, 1284.**

Both GMRES implementations compute explicit relative residuals. Regular and UV preparations retain and test them against \(10^{-10}\).

However, the reversal and Courant-halving block retains only `max_gmres_info`. The acceptance gate likewise checks only that aggregate status.

| Preparation | GMRES status | Maximum York relative residual | Maximum shift relative residual |
|---|---:|---:|---:|
| Regular | 0 | 1.0623728539335731e-13 | 1.4691677108629557e-11 |
| Perturbed UV | 0 | 1.0735485425475209e-13 | 1.4696933469678168e-11 |
| Reversal and Courant halving | 0 | Unreported | Unreported |

Because both solves permit `atol=1e-14`, successful termination alone does not establish the specified relative-residual bound for sufficiently small right-hand sides.

This is a verification gap. There is no demonstrated solver failure.

**Required revision.** Retain and gate the maximum York and shift relative residuals across `rp`, `rm` and `r_half_dt` for both discretizations. Regenerate the corresponding JSON evidence.

### LOW-1 — Fourier changes are changes in magnitude

**P 1225–1227, 1394–1396, 1411–1419, 1794–1796. J 794–802, 992–1000, 1284.**

The stored changes are
\[
|\widehat f_{\rm final}|-|\widehat f_{\rm initial}|.
\]

They discard Fourier phase and sign. All saved differences are arithmetically correct. Label these explicitly as amplitude changes. The separate field-level reversal test correctly retains sign.

### LOW-2 — Invariance of the averaged electric Weyl diagnostic is overstated

**P 1025–1040, 1796–1797. J 808–810, 1006–1008, 1284.**

The local contraction \(E_{ij}E^{ij}\) is a spatial scalar for the specified normal. Its unweighted coordinate-grid mean depends on the spatial coordinate measure, and the electric decomposition depends on the observer.

Describe the reported quantity as the coordinate-grid mean of the normal-frame electric Weyl squared. A spatially invariant volume average requires weighting by \(\sqrt{\det g}\).

### LOW-3 — Alternating-mode nonsingularity is broader than the curved test

**P 54–56, 1633–1671, 1753–1758. J 1236–1263.**

The curved test samples three alternating patterns with one vector polarization, \((1,-0.7,0.5,0.3)\). It establishes a substantial response for those inputs. It does not independently establish nonsingularity on the entire curved alternating-vector subspace. Narrow the wording accordingly.

## Verification of R1 revisions

| R1 finding | R2 assessment | Evidence |
|---|---|---|
| HIGH-1 | Resolved | P 865–875, 911–915, 967–985, 1457–1464. J 653–656, 815–1058 |
| MEDIUM-1 | Resolved, subject to LOW-1 and LOW-2 above | P 1025–1040, 1392–1427, 1544–1561. J 794–810, 1059–1082 |
| MEDIUM-2 | Resolved | P 1348–1359, 1369–1384, 1421–1424. J 705–709, 803–807, 1001–1005 |
| MEDIUM-3 | Resolved | P 829–853, 1356–1358, 1791–1793. J 1284 |
| MEDIUM-4 | Resolved | P 1094–1104, 1620–1625, 1746–1750. J 1133–1230 |
| MEDIUM-5 | Partially resolved | P 988–1022, 1110–1152, 1563–1570, 1690–1703. J 658, 1059–1132, 1231–1263 |
| LOW-1 | Resolved | P 21–23, 447–448. J 42–45, 222 |
| LOW-2 | Resolved | P 65–67, 1507–1514. J 659–664 |
| LOW-3 | Resolved | P 746–754, 813–816, 1573–1617, 1803–1804. J 570–632, 1083–1132, 1284 |

## Independent mathematical verification

### G1 — Projection and relational shape

The visible two-slab projection, doubled Bloch phase, cubic-source normalization and shared-real-slope minimization remain consistent. The corrected backward-error range includes both measured N=32 values. The joint bound applies to the larger of the two raw-input operator norms.

**P 132–235, 355–401. J 8–45, 48–212.** Dependency-level verification remains subject to the scope limitation above.

### G2 — Gowdy matrix chain

Both link forces satisfy the variational identity required for the exact semidiscrete law
\[
\dot E=-\frac{\langle\operatorname{tr}V^2\rangle}{t}.
\]

The analytic Bessel reconstruction, mixed-wave constraint measurement, tangent Gram whitening and finite-time UV qualifications are consistent. The saved convergence and control measurements support the restricted reduced-sector benchmark.

**P 518–574, 592–625, 676–754. J 225–511, 526–650.**

### G3 — Scalar operator and convergence

The corrected column roll gives \(D_{i,i+1}=+1/(2h)\). Consequently, the assembled connection contribution is correctly \(-g^{ij}\Gamma^k_{ij}\partial_k f\).

The curved, nonconstant-scalar matrix/direct discrepancies are `1.0480505352461478e-13` for Fourier and `8.43769498715119e-15` for FD2.

All 32 stored FD2 comparison errors agree with subtraction against the saved Fourier reference. All four final constraint residuals decrease monotonically under refinement in both schemes.

**P 872–875, 967–985, 1450–1464, 1528–1542. J 653–656, 666–1058.**

### G3 — York operator and preconditioner

Expanding the covariant vector Laplacian gives precisely the five terms at P 1008–1014. The Ricci contraction has the correct positive sign, and differentiating the divergence produces all three terms at P 1016–1020. The four-dimensional conformal Killing coefficient is correctly \(1/2\).

The flat nonzero-mode longitudinal block is

\[
-\begin{pmatrix}
1.5\ell_x+\ell_y & s_xs_y/2\\
s_xs_y/2 & \ell_x+1.5\ell_y
\end{pmatrix}.
\]

`pc_W` implements its exact inverse, with the correct transverse and mean-mode treatment.

The independently calculated flat alternating responses reproduce `12.802892805359011`, `11.401186167685918` and `23.83229317666277`. The old composed operator gives zero in all three cases.

The curved spectral York identity discrepancy is `1.7282619779734887e-11`. The FD2 physical momentum residual remains a separate truncation diagnostic, as expected from using distinct direct and composed discrete operators.

**P 988–1022, 1075–1092, 1106–1152, 1480–1505. J 658, 824–835, 971–982, 1236–1263.**

### G3 — Weyl tensor, clocks and controls

The vacuum Gauss relation correctly yields
\[
E_{ij}=R_{ij}+KK_{ij}-K_{im}K^m{}_j,\qquad
\operatorname{tr}E=H.
\]

All seven regular rows and both physical controls reproduce the trace/Hamiltonian RMS identity within \(2.3\times10^{-17}\) absolute difference.

Kasner gives mixed electric eigenvalues \((1,1,1,-3)/(4t^2)\), hence \(E_{ij}E^{ij}=3/(4t^4)\). The saved electric error is `6.501073068765351e-09`, with metric RK4 convergence ratio `16.310369575405716`.

Both reversal tests record zero even \(g_{03}\) and \(E_{03}\) components and zero electric-norm reversal difference. Normal transport enters every RK4 stage with the correct shift sign. Fixed-coordinate proper time and integrated lapse are separately accumulated, with positive recorded timelike margins.

The free-ADM control establishes gauge departure. The unsolved control genuinely retains physical constraint violations, with final \(H_{\rm rms}=\)`0.004475637512199917` and \(M_{\rm rms}=\)`0.0010424713494233736`. Its `lich_res` is valid JSON `null`.

The UV trajectory includes the initial state and every completed step. The largest sampled peak energy gain is `1.160156674358604`.

**P 1025–1040, 1348–1389, 1544–1617. J 659–664, 1059–1230.**

**Final judgment.** The principal R1 physics defect is repaired, and the revised continuum tensor algebra passes inspection. The remaining MEDIUM finding prevents clearance under the requested criterion.

VERDICT: REVISIONS REQUIRED