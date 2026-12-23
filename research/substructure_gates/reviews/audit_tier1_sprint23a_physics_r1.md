# S23A — Independent blind R1 physics audit

**Disposition: Revisions required.** The principal failure is G3's interpretation of its variational free-energy bound. G4 also requires correction of its photon secular-equation argument.

I inspected only the four authorized files, without executing Python or modifying files. Numerical results below are audited against the supplied JSON and analytical identities, without an independent numerical rerun.

Citations use **S** for the S23A script, **J** for its JSON, and **S21** and **S22** for the authorized dependencies. All references are line numbers.

## S23A-G1 — Strings and noncompact London

### Findings

**MEDIUM — The strengthened Wilson trial inequality needs an explicit derivation.** S:203–216, 240–247. J:24–29, 58–61. S22:305–310, 470–474.

S23A replaces S22A's cubic Slater-rotation penalty \(256x^3/3\) with \(28x^3\). The stronger coefficient is consistent with a normalized fourth-moment bound \(\langle X^4\rangle\le10.5\), including maximally reinforcing two-step paths. However, the authorized record never states that inequality or derives its applicability to the gauge-dependent trial. The claimed exact joint certificate should supply this step and identify the atomic-relative energy convention.

**LOW — The strict recentering interval is rounded inward.** S:250–258, 494–497. J:63–70, 311.

The calculated lower bound is `0.007556431106632726`. It does not establish \(0.00756<\lambda\). The outward-rounded necessary interval is

\[
\boxed{0.007556<\lambda<0.384779}.
\]

**LOW — Midpoint averaging is mischaracterized as exhibiting demonstrated UV blowup.** S:25–29, 285–305. J:114–122, 195–202, 234–242.

The midpoint tension approaches approximately \(2.272\) over the supplied scan. Arithmetic and geometric averaging exhibit clear growth. The midpoint data establish an excessive finite tension over this range.

### Checks sustained

- The staggered construction, cube orientations and dual closure are consistent. The Gaussian wrapping union bounds and even-depth Mills-ratio continued fraction have the correct conservative directions. The four-moment Maxwell quadrature and rotor Schur correction agree with S22. S:108–201, 222–248. J:7–61. S22:209–255.
- Conditional on the Wilson inequalities, the pressure calculation gives exactly the reported lower-bound combination \(0.8637625665801625+0.36842522112-0.9624224111757378\), yielding `0.26976537652442467`.
- The layered determinant reduction, canonical \(6N\) spectrum, singlet Riccati solution, Gaussian fidelity metric and inertia denominators are consistent. The harmonic onset scan provides strong evidence for divergent inertia in the sampled regime. The isolated ribbon coefficient is correctly \(2[I_1(J)/I_0(J)]^{4H}\). S:307–449. J:73–82, 204–301.

## S23A-G2 — Nonlocal vacuum and scale separation

**MEDIUM — The unpinning comparison changes the equilibrium basin and separation.** S:613–615, 689–705, 778–789, 836–861. J:664–879, 905–924.

At \(m_e=0.25\), the bond-centered separation changes from `8.347236029728776` to `15.873970913330131`. At \(m_e=0.18\), the comparison switches from bond to site registry and explicitly changes the initial separation.

The reported factors `213.94350598193338` and `287.77903137416746` are valid ratios of selected stationary-point susceptibilities. They do not isolate the lattice pinning contribution or establish a continuously connected stable branch. The claimed upper wall near \(b=3.5\) also exceeds the tested Wilson sweep.

**MEDIUM — The parameter ledger omits a tested pressure match and conceals an unstable control.** S:698–728, 840–861. J:350–373, 805–806, 853–854, 909–924.

The \(m_e=0.18\) atomic pressure difference is `-0.32829217513401243`, outside the stated range. The scalar-only offset-averaged \(m_e=0.25\) solution has \(\omega_{\min}^2=-3.7201055565888694\times10^{-5}\). Its positive width susceptibility does not establish stability.

**LOW — Reproduction claims exceed the saved comparisons.** S:35–42, 758–789. J:494–661, 760–783, 856–879.

Several quoted \(b=1\) ranges lack their second endpoint in the saved reproduction. The high-resolution \(b=3\) calculation uses \(j=11\), not the header's \(j=15\).

**Checks sustained.** The six-scalar trace-square-root derivatives, Wilson \(M^TM\) Hessian including its contact term, registry weights, and \(t_g=3bt_f/4\) normalization are correct. Both high-resolution \(b=3\) rows corroborate their respective selected minima. The flat-\(U=1\) static-comparator qualification is appropriate. S:510–687. J:314–348, 712–879. S21:91–98, 117–143.

## S23A-G3 — Villain magnetic sheets

**CRITICAL — Negative reduced free energy cannot certify screening.** S:1000–1057, 1094–1099, 1133–1139. J:1141–1182, 1231–1274, 1295–1299.

The zero-sheet sector indeed contributes \(Z_{j=0}=1\). Every allowed nonzero finite-action sheet contributes positively. Consequently,

\[
Z_{\rm red}>1,\qquad F_{\rm red}<0
\]

already holds in a dilute gas of finite contractible sheets.

This objection survives the thermodynamic limit. Choose an extensive collection of disjoint elementary generators and sum over their independent signs. Jensen's inequality removes the mean cross interaction, giving a partition-function lower bound of the form

\[
Z_{\rm red}\ge(1+2e^{-S_\square})^M,\qquad M\propto V.
\]

Thus even strictly negative **free-energy density** does not establish condensation, screening or a nonzero physical dual mass. A positive variational upper bound likewise cannot establish Coulomb behavior. The central phase-certification PASS is invalid.

**HIGH — The PB implementation lacks a rigorous finite-volume normalization certificate.** S:1001–1045. J:1049–1275.

I independently obtain the bulk trial functional, with \(r_n=I_n(\kappa)/I_0(\kappa)\),

\[
\begin{aligned}
f_{\rm trial}={}&
\frac3V\sum_{k\ne0}
\left[\log(1+x_k)-\frac{x_k}{1+x_k}\right]\\
&+4[\kappa r_1-\log I_0(\kappa)]\\
&+\sum_{n\ge0}c_n(6r_n^4+4r_n^2)e^{-n^2v_T/2},
\end{aligned}
\]

where \(x_k=m^2/(Z_0\hat k^2)\) and \(Z_0=(4\pi^2\beta)^{-1}\).

The Gaussian KL sign, compact-link entropy sign, factors \(3,4,6,4\), and theta-function normalization are consistent. However, the script averages over \(V-1\) modes instead of dividing by \(V\), omits the finite-torus axial holonomy and harmonic-sector treatment, and uses an unenclosed FFT quadrature. These results support a numerical variational estimate. The claimed rigorous finite-volume bound requires additional justification.

**HIGH — Isolated rotor ED does not establish finite inertia of the coupled sheet theory.** S:956–998, 1089–1093, 1131–1133. J:993–1047.

The spectral inertia formula is correct. Large-\(\tau\) perturbation theory independently gives \(I_{\tau\tau}\sim8e^{-\tau}\), consistent with `1.5429752416163e-21` at \(\tau=50\). The calculation leaves collective gap closure and the conversion factor \((d\tau/dH)^2\) unresolved.

**MEDIUM — Reflection positivity is overstated.** S:915–954, 1086–1088. J:973–992.

The sampled kernels pass numerical positivity within roundoff. The shared-link kernel contains only one integer image direction. It does not derive the complete two-plaquette transfer kernel with all temporal link sums, gauge projection and spatial weights. Restrict the conclusion to the tested matrices or supply the full positivity argument.

**MEDIUM — The phase-range summary contradicts its own table.** S:57–62, 1134–1137. J:1204–1211.

At \((\beta,\tau)=(0.30,0.60)\), the reported PB value is **positive** `0.5503187238683065`.

**Checks sustained.** The elementary action \(2\pi^2\beta(3/5)(1-L^{-5})+3\tau\), two-generator Poisson normalization and covariance subtraction are consistent. The two-face residue and massive-core and electric-Higgs controls also agree with the imported Green functions. S:871–913, 1059–1076. J:927–972, 1276–1290. S22:893–918.

## S23A-G4 — Speed protection and rotated fronts

**HIGH — The photon shooting test inserts the zero it claims to discover.** S:1304–1349. J:1302–1377. S22:893–918.

The imported longitudinal Green-function denominator satisfies

\[
W_L(p^2)=\frac{\sinh(pH)}p+
2Y\cosh(pH)+pY^2\sinh(pH)
\longrightarrow H+2Y(0)>0.
\]

The script instead solves \(-p^2F(0)/A(0)=0\). This automatically returns the imposed tangential light cone. The physical photon pole follows from the tensor-projector structure and nonzero limiting residue. The calculation does not establish a vanishing homogeneous longitudinal Wronskian.

**MEDIUM — The chirality test cannot establish face localization.** S:1211–1225, 1473–1481. J:1310–1315.

Anticommutation guarantees projected chirality eigenvalues \(\pm1\) for any complete isolated \(\pm E\) pair. Face-resolved support requires an additional spatial localization measurement. The reported residual mass is finite.

**MEDIUM — The implemented operators do not test exact spacetime-hypercubic protection.** S:1191–1210, 1255–1256, 1385–1455, 1497–1512. J:1374–1419.

The Wilson calculation uses continuous time and discrete space. Photon propagation uses a prescribed tangential metric. The tilted calculation tests fermions alone and changes the spatial detuning convention. The two pitches support decreasing anisotropy. They do not independently prove interacting speed protection.

The planar Hermitian blocks, tilted Bloch shifts and phases, reported planar doubler gap, and near-unit free-field detuning slopes are otherwise consistent.

## Final assessment

The G1 pressure obstruction and G2 selected-minimum results remain useful subject to the stated qualifications. G3's phase identification must be withdrawn, and G4's Wronskian interpretation corrected. The saved `ALL_PASS` flag at J:4 is therefore insufficient for physics clearance.

VERDICT: REVISIONS REQUIRED