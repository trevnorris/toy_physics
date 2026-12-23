# S23A — Independent blind R2 physics audit

**Disposition — Revisions required.** The principal R1 phase-certification and photon-pole objections have been resolved. The revised implementation still contains substantive problems with the transfer-ring construction, branch-continuation claims and variational output.

I inspected only the five authorized files, without executing Python or modifying files. Numerical verification uses the saved results and independent analytical checks.

Citations use **S** for the revised S23A script, **J** for its JSON, **S21** and **S22** for the dependencies, and **R1** for the prior audit. All references are line numbers.

## S23A-G1 — Strings and noncompact London

**R1 MEDIUM resolved mathematically.** The Clifford-trace decomposition gives

\[
\frac{\operatorname{Tr}X^4}{4V}
=4+\frac8{16}+\frac1V\sum_p\sin^2(\Phi_p/2)
\le10.5.
\]

Consequently \(\sum\sigma^4/V\le21\), giving the required cubic penalty \(28x^3\). The four periodic \(L=6\) checks return \(9,\ 15.058432780387605,\ 13,\ 21\), including saturation by uniform \(\pi\)-flux. The pressure combination gives `0.26976537652442467`. S:231–326, 328–372. J:25–60, 89–102. S22:305–310, 470–474.

**Both R1 LOW findings resolved.** The outward-rounded necessary interval is correct. Midpoint tension reaches `2.27198943062873` over the scan, distinct from arithmetic and geometric growth. S:590–609, 620–632. J:94–101, 235–274.

### Remaining findings

**LOW — Atomic subtraction wording has the wrong sign.** The atomic ground energy is \(-2d\), so the relative energy is \(e_{\rm raw}+2d\). The implementation follows that convention, including the G2 bulk correction, but repeatedly says “+2d per site subtracted.” S:232–236, 375, 622, 860. J:7, 343. S21:496–503.

**MEDIUM — The claimed rigorous harmonic divergence exceeds the implemented limiting path.** At \(x=4.5\), the prescribed sequence approaches \(H=9\), where the actual two-wall profile gives

\[
1-2s=1-\tanh 9>0.
\]

Thus the sampled site's mass ultimately approaches a nonzero floor. The observed approximately \(1/m_0\) growth is convincing over the saved range, but this particular sequence cannot establish divergence all the way to zero. Centering the sequence on the exact onset would address the problem. S:401–418, 501–518, 535–538, 621–631. J:276–325, 343.

## S23A-G2 — Nonlocal vacuum and scale separation

**R1 MEDIUM-2 substantially resolved.** The ledger now includes `-0.32829217513401243` and explicitly discloses the unstable scalar-only control with \(\omega_{\min}^2=-3.7201055565888694\times10^{-5}\). The \(j=11,\ L=12\) verification is accurately identified. S:918–929, 1021–1037. J:840–862, 888–910, 1056–1078, 1175–1190.

The nonlocal scalar and Wilson Hessians, contact term, registry weights and bare tension normalization remain consistent. S:642–721, 738–819. J:346–380. S21:91–98, 117–143.

### Remaining findings

**MEDIUM — R1 MEDIUM-1 is only partially resolved.** The new sweep establishes a useful sequence of stable same-registry stationary points through \(b=3\), with the reported reduction factor `101.87055939411886`. However, each solve reconstructs a fresh tanh profile using only the previous scalar separation. It never continues the previous converged field configuration or checks branch overlap.

The \(b=3.5\) solution genuinely has \(\omega_{\min}^2=-0.00041405334303532394\), but its separation is `8.939562003204088`, beyond the advertised near-fixed range. This demonstrates an unstable stationary point at that parameter, without establishing the precise upper stability boundary of a continuously tracked branch. S:745–749, 821–830, 907–916, 964–972, 1047–1051. J:696–838, 1105–1125.

The wider bond and alternative site basins are now properly distinguished. J:1128–1173.

**LOW — R1 reproduction inaccuracies remain.** Several summary values contradict the saved calculations.

| Quantity | Summary | Saved result |
|---|---:|---:|
| \(m_e=0.30\), averaged Wilson | 1.153 | 1.1873401345835346 |
| \(m_e=0.25\), matched \(j=1\) | 914.3 | 1023.9276691344012 |
| \(m_e=0.25\), bulk | 223.1 | 312.5643683959523 |

S:40–44, 1041–1045. J:471, 639, 687, 1198.

The scalar-only \(m_e=0.30\) pressure delta `-0.05083404435703898` is also absent from the purported complete ledger. S:1021–1027. J:428, 1175–1181.

## S23A-G3 — Villain magnetic sheets

**R1 CRITICAL and HIGH-1 resolved.** Independent signs on \(V/32\) disjoint elementary generators eliminate the mean cross interaction under Jensen averaging, yielding

\[
f_{\rm red}\le-\frac1{32}
\log(1+2e^{-S_{\rm elem}})<0.
\]

This correctly defeats the negative-free-energy phase criterion. Both Gaussian mode sums now divide by \(V=8^5\). The finite-torus omissions, numerical quadrature and heuristic status are explicitly disclosed. S:1243–1260, 1290–1307, 1395–1406. J:1341–1344.

**R1 HIGH-2 resolved as an isolated-rotor calculation.** The large-\(\tau\) perturbative result \(8e^{-\tau}\) agrees with the saved ratios `1.0000001794866213` and `0.9999840332101255`. Collective gap closure and the conversion factor remain explicitly open. S:1194–1241, 1391–1394. J:1273–1339.

**R1 MEDIUM-2 resolved.** The negative-pair list is dynamically generated. At \((0.30,0.60)\), the revised estimate is positive `0.5502139701324831`. S:1306–1311. J:1344–1389, 1642–1651.

### Remaining findings

**MEDIUM — R1 reflection-positivity verification remains incomplete.** The Hubbard–Stratonovich argument has the appropriate positive Fourier-measure structure, subject to removing redundant gauge volume. The newly constructed ring fails a more basic incidence consistency test.

The integrated Maxwell kernel retains \(m_a+m_b\), corresponding to elimination of the gradient direction \((1,-1)\). The temporal cube terms use the purported spatial curl \(m_a-m_b\). These imply

\[
d_1d_0=(1,-1)(1,-1)^T=2\ne0,
\]

violating the required lattice identity \(d^2=0\). The spatial weight also lacks a consistent derivation from those incidences. Furthermore, the purported full \(\mathbb Z^2\) sum is truncated to \([-8,8]^2\).

The reported eigenvalues establish numerical positivity of the constructed matrix. They cannot verify the claimed complete gauge-projected Villain ring. S:1112–1123, 1153–1177, 1424–1428. J:1247–1272, 1762.

**MEDIUM — The PB output discards actual variational minimizers.** Whenever the optimum free energy is positive, the script writes both variational parameters as zero. At \((0.30,0.60)\), the saved optimum is `0.5502139701324831`, whereas the zero-parameter trial gives `15.422054329927091`. The recorded zero pair therefore cannot be the optimizer. This reintroduces an unjustified sign-dependent interpretation into the reported variational data. S:1288–1300, 1320–1321. J:1642–1651.

**LOW — The isolated-rotor finiteness claim needs an endpoint qualification.** The large-\(\tau\) result stands. At small \(\tau\), the Villain potential approaches a harmonic oscillator with \(\omega=\tau^{-1/2}\), giving \(I_{\tau\tau}\sim1/(32\tau^{3/2})\). The saved first two rows already exhibit this scaling. S:1203–1209, 1223–1239, 1428–1431. J:1276–1289.

## S23A-G4 — Free-field speed and localization

**R1 HIGH resolved at zero momentum.** The artificial shooting root is gone. The correct limiting values are

\[
W_L(0)=18.492301300439998,\qquad
R_0=0.05407655779306421.
\]

The tangential dispersion is explicitly prescribed, and the electric-Higgs control has gap `0.31308830850090713`. S:1511–1554. J:1765–1798. S22:893–918.

**R1 MEDIUM-1 resolved.** The two chiral combinations have opposite-half weights `0.9997953749485271` and `0.9997953749485268`, with means approximately \(\mp3.9128573\). The residual mass is nonzero. S:1483–1508. J:1808–1826.

**R1 MEDIUM-2 substantially resolved.** Continuous time, discrete space, prescribed photon propagation and the free-fermion-only tilted test are explicitly identified. The measured detuning slopes and decreasing anisotropy are supported. S:1576–1641, 1703–1711. J:1942–1979.

### Remaining findings

**MEDIUM — The finite-momentum longitudinal denominator is still misidentified.** From the imported Green function,

\[
G_{LL}(p)=
\frac{\cosh(pH)+pY\sinh(pH)}{W_L(p)}.
\]

Thus \(1/G_{LL}(p)\) differs from the actual longitudinal Wronskian at nonzero momentum. The zero-momentum limit remains correct, but the entire saved finite-\(p\) scan is mislabeled. S:1512–1514, 1526–1536, 1694–1697. J:1772–1798. S22:902–907.

**LOW — Two reporting discrepancies remain.** The residual mass is `0.00027956034915890224`, versus the summary's `~1.3e-4`. The tilted implementation scales the Dirac kinetic terms while leaving the Wilson Laplacian unscaled, despite describing all spatial hops as scaled. S:1607–1619, 1708–1709, 1721–1723. J:1808, 1979, 1988.

## Final assessment

The revised pressure bound, PB no-go argument, isolated-rotor large-\(\tau\) asymptotic and photon zero-momentum residue survive independent scrutiny. The remaining MEDIUM findings prevent physics clearance despite `ALL_PASS: true` at J:4.

VERDICT: REVISIONS REQUIRED