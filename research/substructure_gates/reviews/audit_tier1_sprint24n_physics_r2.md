# S24N — Blind Round 2 physics audit

**Revisions required.** The revised engine substantially improves the transverse stability evidence. All 18 saved numerical checks pass their implemented predicates. The remaining substantive problem is the interpretation of the independent polarization experiment.

Citations use **S24** for the revised engine, **J** for its JSON, **S23** for the authorized dependency, and **R1** for the previous audit. I inspected only the four authorized files, independently checked the saved arithmetic, and performed no simulations or file modifications.

## Round 1 disposition

| Round 1 finding | Round 2 assessment |
|---|---|
| HIGH — Independent physical TT polarizations | **Partially resolved.** Twenty independent preparations are present. Physical constraint compatibility remains unestablished. |
| HIGH — Curved Nyquist clock reset | **Resolved.** Both branches use the synchronized background and clock. |
| MEDIUM — Mass-deformation interpretation | **Substantively resolved.** Two obsolete source comments remain. |
| MEDIUM — Marked Killing basis | **Resolved** for the benchmark observables. |
| MEDIUM — Reference accuracy | **Substantially resolved.** Initial residuals and GH spectral refinement are reported. Independent CMCSH refinement at the extended endpoint remains absent. |
| MEDIUM — Damping and locality scope | **Resolved** for the principal claims. |
| LOW — Curved mixed derivatives | **Partially resolved.** The new 3D check exercises one transverse direction. |

## Outstanding findings

### HIGH — The polarization experiment still does not establish physical TT stability

**S24:30–36, 986–1025, 1269–1293, 1405–1407, 1485–1488. S23:1063–1077, 1173–1177. J:894–950, 1029–1159. R1:9–17.**

The five normalized matrices correctly span the Euclidean transverse-traceless spatial subspace for each selected coordinate axis. Both position and velocity quadratures are independently evolved, giving all 20 requested preparations.

However, the curved spatial metric contains off-diagonal components. Consequently, Euclidean transversality and tracelessness do not generally imply transversality and tracelessness with respect to the physical metric.

More importantly, the local five-component solve changes only \(\delta P_{0a}\). It enforces \(\delta C_a=0\) while leaving the independently specified spatial ADM perturbations unchanged.

There is an explicit counterexample already in the homogeneous Kasner limit. For the expanding-axis `diag_abc_vel` seed,

\[
M=\frac{\operatorname{diag}(1,1,0,-2)}{\sqrt6},
\qquad
\delta h=0,\qquad \delta K=-M/2.
\]

At \(t=1\), the linearized Hamiltonian constraint is

\[
\delta\mathcal H
=K^{ij}M_{ij}
=-\frac{2}{\sqrt6}\ne0.
\]

The gauge solve cannot remove this violation.

The saved expanding-axis `diag_abc_pos` constraint RMS grows from `5.265758615775436e-18` to `0.13940751874888138`. Its velocity counterpart finishes at `0.09805906147277081` (**J:925–949**).

The experiment establishes bounded finite-time gain for independently prepared coordinate-TT seeds satisfying the initial GH gauge constraint. Physical polarization stability requires compatible linearized ADM data. Alternatively, explicitly restrict the engine and ledger claims to the demonstrated seed screen, including the absence of ADM projection.

### MEDIUM — Coordinate-dependent stability diagnostics need explicit scope

**S24:547–583, 970–983, 1114–1157, 1369–1384, 1473–1488. J:9–11, 1386–1417, 1640–1667.**

The revised ledger correctly qualifies the Killing observables and `H_rms`. It does not similarly qualify the transverse energy norm, componentwise GH constraint RMS, or coordinate-time gain comparisons.

The energy norm uses unweighted component squares and coordinate forward differences. Its gain depends on the chart, slicing, field normalization and lattice. These are legitimate numerical stability diagnostics.

The damping gate also has a narrower meaning than its name suggests. At N12, the corner random seed with \(\kappa=1\) increases from `0.9535593893091958` to `1.064227526184264`. The implemented test correctly checks improvement across damping strengths there, while actual endpoint decay is required only for the six N16 random seeds.

The ledger should explicitly distinguish numerical stability in the tested gauge and discretization from gauge-independent physical stability.

### MEDIUM — Extended reference verification remains incomplete

**S24:627–637, 689–710, 770–776. S23:1187–1207, 1402–1424. J:340–350, 593–643.**

The revised initial physical constraint reporting is meaningful. In particular, FD2 N16 has momentum RMS `0.00012405809294489126`, despite the much tighter internal York solver tolerance.

At \(K=-1/5\), the new spectral N24 reference is **GH**, while CMCSH remains N16.

| Calculation | Hamiltonian RMS |
|---|---:|
| CMCSH N16 | `1.2365823601747133e-05` |
| GH N16 | `2.011919944386141e-07` |
| GH N24 | `2.5225678988216015e-10` |

The GH refinement is strong evidence. The largest GH N16 versus GH N24 observable difference is `3.899275713623727e-11`.

The original independent CMCSH reference has not itself been refined at this endpoint. Furthermore, S23 returns its final CMC residual, but S24 discards that quantity. Report the independent reference's achieved CMC residual and either refine CMCSH or explicitly identify the extended result as GH self-refinement plus agreement with a coarser independent reference.

### LOW — The 3D derivative check does not verify every mixed transverse term

**S24:952–962, 1028–1031, 1056–1102, 1266–1267. J:889–893.**

The new curved 3D nonlinear finite-difference comparison is useful and achieves relative error `4.056991739727907e-11`.

It exercises the \(g^{03},g^{13},g^{23}\) mixed derivatives and \(g^{33}\) diagonal derivative. However, \(q_4=L_4=0\). In particular,

\[
-2g^{34}q_3q_4\,\delta g=0
\]

identically throughout this check, despite nonzero \(g^{34}\).

The written tangent algebra appears correct. Restrict the docstring's claim of testing **ALL** curved mixed terms, or independently exercise the omitted terms.

### LOW — Obsolete mass and synchronization comments

**S24:801, 1195, 1344–1359. J:10, 830–874, 1669–1673.**

The ledger correctly describes fixed-torus quadratic sensitivity. Source comments still describe graviton-mass RG and box doubling. Another comment says both paired controls start at \(t=1\), although the corrected corner control starts at \(1.05\).

These are documentation inconsistencies. The executed comparisons use the corrected preparations.

### LOW — Spectral derivative consistency and CMC acceptance checks

**S24:122–123, 367–372, 429–430, 444–464, 494–544, 751–780. J:367–582, 609–695.**

Spectral evolution returns filtered \(P\) as \(\partial_tg\), while CMC reconstruction uses stored \(P\) directly. Initial data are not explicitly projected into the retained spectral subspace. Unretained initial coefficients can therefore produce a discrepancy between the reconstructed derivative and the semidiscrete metric derivative.

Additionally, CMC reconstruction returns after exhausting its iteration budget without requiring convergence, and the PASS predicates omit the slice residual.

All saved benchmark slice residuals are below `1e-12`. This is a robustness and interpretation caveat, with no demonstrated failure in the saved benchmark.

## Independent gate verification

### Gate 1 — Bare-parameter consistency

**Qualified pass.**

The principal vacuum comparisons use the same prescribed amplitudes \((0.15,0.12)\), conformal preparation, \(K_0=-1\), Kasner exponents and vacuum field equations. FD2 and spectral York preparations represent different discretizations. The FD4 benchmark explicitly uses spectral initial data. I found no hidden parameter fitting.

The coupled RK4 stages consistently propagate the background and tangent with matching reference connection, damping coefficient, trace-reversal coefficient and time.

The corrected Nyquist experiment uses the evolved background at \(t=1.05\), followed by 40 synchronized steps to \(1.85\).

| Corner control | Final gain |
|---|---:|
| Direct | `1.3055897630946351` |
| Composed | `5.960125383422674` |

The independently recomputed ratio is `4.565082809239717`.

The mass experiment deliberately changes \(\mu\) while keeping the torus and preparation fixed. Its three doubling ratios are `3.9947615925602284`, `3.9790583274053333`, and `3.91628118824873`. These support the imposed quadratic deformation sensitivity.

**Evidence:** S24:327–354, 388–430, 614–625, 1105–1157, 1195–1205, 1231–1235, 1347–1367. S23:1051–1077, 1210–1226, 1533–1545. J:830–874, 1669–1700.

### Gate 2 — Coordinate, slicing and gauge invariance

**Qualified pass for the geometric vacuum benchmark. Revisions required for the broader stability interpretation.**

The CMC normal orientation, induced metric, extrinsic-curvature sign and vacuum electric-Weyl contraction are consistent. The volume normalization and marked Killing basis are now explicit. The same-coordinate-time and zeroed-gauge controls remain meaningful negative controls.

The curved \(q=1/2\) result supports inferior damping and late-time regrowth over the sampled interval. The independently computed final constraint ratio is `4.974865605654704`. Both final energy gains remain below unity. The uniform perturbation is appropriately described as a seed.

The revised locality qualification correctly distinguishes finite FD stencil support from continuum causal propagation and acknowledges the nonlocal spectral, York and CMC operations.

**Evidence:** S24:494–590, 651–687, 712–742, 1345–1356, 1468–1484. J:8–10, 367–414, 584–592, 696–709, 1641–1667.

## All saved JSON pass/fail gates

I independently reevaluated every implemented predicate against the saved measurements, including the aggregate PASS values.

| Group | Checks verified | Assessment |
|---|---:|---|
| G1 | 4/4 | Intertwining, sampled damping and rank, wrong-\(q\) control, corner nullity |
| G2 | 6/6 | Kasner order, gauge agreement, FD convergence, negative controls, extended agreement, stencil support |
| G3 | 8/8 | Curved damping, negative controls, mass sensitivity, UV noise, tangent checks, 20 independent seeds, transverse screen, paired controls |
| **ALL_PASS** | **18/18** | **Correct under the implemented predicates** |

Independent numerical checks include the RK4 ratio `16.935487864501983`, FD2 Weyl ratio `3.892790687698753`, FD4 Weyl ratio `15.676301809839536`, maximum independent-seed initial constraint RMS `1.1518470989965476e-17`, and maximum independent-seed peak gain `1.8908164621914216`.

**Evidence:** S24:284–320, 751–796, 1386–1453, 1464. J:316–322, 710–718, 894–897, 1701–1711.

No CRITICAL defect was identified. The core GH operator, synchronized corner control and finite-time numerical screens retain substantial value. The outstanding HIGH finding prevents clearance of physical polarization stability and the unconditional readiness claim. No microscopic gravity derivation or two-body free-fall result follows from these tests.

**VERDICT: REVISIONS REQUIRED**