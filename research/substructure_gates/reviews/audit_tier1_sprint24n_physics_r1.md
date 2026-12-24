# S24N — Blind Round 1 physics audit

**Revisions required.** The core GH operator passes algebraic inspection. Two high-severity defects affect the transverse stability evidence, and several physical interpretations exceed the calculations.

Citations use **S24** for the engine, **J** for its saved JSON, and **S23** for the authorized dependency. I inspected only those three files and performed independent arithmetic checks without modifying files or rerunning simulations.

## Findings

### HIGH — The five physical TT polarizations were not tested independently

**S24:1121–1148, 1164–1169, 1203–1244. J:1117–1131, 1149–1163, 1181–1195.**

The five spatial channels form **one mixed initial perturbation**. They are neither independently evolved nor projected onto the curved-background physical constraint surface. For example, the \(dP_{34}\) component is longitudinal for propagation along direction 4.

The saved N16 contracting-axis “TT” constraint RMS increases from `0.026145514716295268` to `0.11690709045434033`. The damping gate examines only the random seeds.

The experiment establishes bounded finite-time gain for selected mixed perturbations. Establishing physical polarization stability requires independent constraint-compatible perturbations and position/velocity quadratures.

### HIGH — Curved Nyquist control resets the background clock

**S24:965–980, 1088–1090, 1192–1201. J:1339–1367.**

The background is advanced to \(t=1.05\), then supplied to a solver that initializes time at \(t=1\). The Kasner reference connection depends explicitly on time.

Both branches inherit the mismatch. Their measured gain ratio of approximately `4.557805` remains a useful stencil comparison, but the claimed consistent curved-background control requires repetition with synchronized initial time and fields.

### MEDIUM — The graviton-mass experiment does not establish fixed-lattice RG scaling

**S24:69–71, 411–412, 1050–1060, 1234–1236. J:768–812.**

The grid, coordinate domain and preparation remain fixed while the inserted mass coefficient changes. The measured doubling ratios are consistent with the explicitly imposed \(\mu^2\) deformation.

This is a meaningful sensitivity control. A fixed-bare-mass box-doubling claim additionally requires a consistent dimensional mapping of the lattice spacing, box size, initial curvature and evolution time. The inserted deformation also lacks a demonstrated consistent massive-gravity constraint system.

### MEDIUM — Coordinate invariance requires a marked Killing basis

**S24:540–575, 1287–1295. J:5–10.**

The volume average and vacuum electric-Weyl contraction are geometrically meaningful on the specified CMC slices, with fixed domain normalization.

However, `killing_g23_sq` and `KK_F3_sq` depend on the chosen Killing generators. A constant change of Killing basis transforms both the fiber metric and KK curvature components. The latter is invariant under fiber-coordinate translations with fixed generators.

The ledger should explicitly restrict invariance to the common normalized Killing basis and CMC prescription. The unweighted `H_rms` is a coordinate-grid diagnostic.

### MEDIUM — Reference accuracy and convergence are overstated if interpreted as absolute accuracy

**S24:607–619, 671–688, 729–752. S23:1140–1184, 1187–1207, 1402–1424. J:347–352, 580–631.**

At \(\tau=5\), the spectral reference has Hamiltonian RMS `1.2365823601747133e-05`, approximately 61.46 times the GH spectral value. Agreement of integrated observables to \(10^{-7}\) therefore does not establish comparable absolute solution accuracy.

The initial York solver tolerance likewise cannot establish that every reconstructed physical constraint is accurate to \(10^{-13}\). Report those residuals separately and establish reference refinement at the extended endpoint.

### MEDIUM — Curved damping and locality claims need narrower scope

**S24:690–720, 1018–1048, 1178–1190, 1222–1254. J:634–646, 693–765, 1311–1337.**

The curved \(q=1/2\) contracting-axis control shows late-time regrowth and a final constraint RMS approximately 4.975 times the \(q=1/3\) result. Both final gains remain below unity. This demonstrates inferior damping over the sampled interval, without establishing asymptotic instability.

The uniform perturbation is a zero-wave-number **seed** on an inhomogeneous background. Mode mixing prevents interpreting it as an isolated subsidiary zero mode.

The locality experiment establishes finite FD stencil support. Its numerical dependency cone is wider than the physical null cone. Spectral evolution, York initialization and CMC reconstruction remain spatially nonlocal.

### LOW — Tangent validation leaves mixed curved derivatives independently untested

**S24:914–941, 1084–1119. J:827–830.**

The curved finite-difference check sets both transverse wave numbers to zero. The flat check eliminates off-diagonal background coefficients. Neither independently exercises the curved mixed transverse principal terms, although their written algebra is correct.

## Operator and arithmetic checks

| Check | Independent assessment |
|---|---|
| Signature, Kasner connection, reduced Ricci and damping | Correct signs and factors. \(q=1/(5-2)=1/3\). **S24:320–347, 368–423** |
| Flat symbol | \(TL=ST\) follows from the written trace reversal and subsidiary equations. The \(q=1/2\) longitudinal determinant has the expected destabilizing term \(-\kappa^2\lvert Q\rvert^2/2\). **S24:151–196** |
| FD4, \(k=0.25\) | Independently obtained \(q=1/3\) growth rate `-0.03175416330807168`. Substituting the saved \(q=1/2\) root gives polynomial residual approximately \(10^{-17}\). **J:117–123, 157–163** |
| Nyquist and CFL | Direct corner \(L=16,64/3\), composed nullity 15 and constraint rank 5 are correct. FD4 full-axis \(t=5\) CFL cap `0.5175491695067657`. **S24:235–269. J:191–228, 307–313** |
| CMC geometry and tangent | Correct normal orientation, extrinsic-curvature sign, vacuum Gauss contraction, inverse-metric variation, damping variation, mixed derivative factors and lattice symbols. **S24:487–575, 795–941** |
| Convergence | Recomputed RK4 ratio `16.935487864501983`, FD2 Weyl ratio `3.892790687698753`, FD4 ratio `15.676301809839536`. These support the sampled orders. **J:324–338, 437, 485, 509, 557** |

## Mandatory upgraded questions

**1. Consistent bare parameters?** The principal vacuum benchmark uses the same prescribed amplitudes and conformal preparation without identifiable fitting. FD2 and spectral York solutions are distinct discretizations of that preparation. The curved Nyquist clock mismatch and fixed-lattice mass interpretation prevent an unconditional clearance.

**2. Coordinate, slicing and gauge independence?** Qualified agreement is demonstrated for the common CMC prescription and marked Killing generators. The same-coordinate-time, zeroed gauge derivative, flat wrong-\(q\), negative-\(\kappa\), and flat composed-gradient controls are mathematically meaningful and non-tautological. The curved and mass controls require the qualifications above. **S24:637–669, 742–747. J:354–400, 571–579, 704–765.**

The explicit scope caveat is correct. GH inserts continuum vacuum Einstein gravity directly. No microscopic emergence or two-body free-fall result follows from this audit. The readiness claim should remain provisional pending the high-severity corrections. **S24:31–35, 1292–1296.**

VERDICT: REVISIONS REQUIRED