# S24A blind Round 1 physics audit

**Both mandatory physics gates fail.** The saved numerical comparisons contain useful evidence, and much of the underlying algebra is sound. However, several comparisons combine different bare theories, and the claimed positivity trilemma and registry-independent conclusions exceed what the calculations establish.

**Scope limitation.** The authorized S21A and S23A filenames are absent from the workspace. S24A imports differently named modules at lines 49–50. I have respected the four-file restriction and have not inspected those replacements. Consequently, the inherited Hamiltonian, normalization constants and prior chirality results remain independently unverified. No simulations were run, files modified or git history inspected.

Citation abbreviations below refer to the authorized S24A Python source (**P**) and saved JSON (**J**).

## CRITICAL

### C1. The interface and wall calculations use inconsistent bulk free energies

**P:1362–1379, 1717–1755, 1793–1812, 1965–1986. J:341–374, 816–845.**

The thermodynamic integration uses a sharp branch switch at an inferred coexistence point. The wall solver builds a different free energy using logistic smoothing of width `0.05`, with different branch extrapolations.

The discrepancy is directly visible in the saved results.

| Preparation | Wide-slab force | Wall bulk pressure jump |
|---|---:|---:|
| β=0.35, a=1, L=6 | 0.12949360640556815 | 0.1445414153670665 |
| β=0.35, a=1/2, L=6 | 0.35071254079666137 | 0.36136408635795475 |
| β=0.35, a=1/4, L=4 | 0.5597265099423063 | 0.5725733250863853 |
| β=0.40, a=1, L=6 | 0.12581040968886747 | 0.14246737889385133 |

The interface excess subtracts one local functional, while the composite tension restores another. The discrepancy includes the interior of the chord and therefore cannot generally be removed by a linear chemical potential.

**Required revision:** Use one consistent bulk functional throughout the subtraction and reconstruction, or quantify the resulting systematic error before applying the tension threshold.

### C2. The short-path G4 totals use the wrong bare gauge parameters

**P:1965–1968, 1981–1986. J:829–845, 1015–1098.**

All three `0.30 → 0.60` rows receive the interface tension `0.13635593864431728` measured for `0.30 → 0.94`.

This includes the short-path bond minimum, site saddle and zero-overlap control. Matching \(b=3\) does not match the gauge Hamiltonian.

The three saved composite tensions and their budget flags lack a corresponding single bare preparation.

### C3. The claimed exact Landmine A trilemma is unproved

**P:920–950, 959–1038, 1071–1078. J:58–132.**

The Gaussian Gram construction is mathematically sound. Its normalization contributes

\[
S_{\rm pref}=\frac12\log\cosh\!\left(\frac12\log(v/u)\right).
\]

Its small-displacement expansion gives the reported \(1/a_z\) scaling for varying in-layer coupling and \(1/[a_z(\log a_z)^2]\) for varying spanning coupling.

However, the positive kernel also changes the magnetic coupling to \(2uv/(u+v)\). Relative to arithmetic averaging, the complete cube-action difference contains

\[
\Delta S=S_{\rm pref}
-\frac{(u-v)^2}{4(u+v)}m^2.
\]

The second term contributes at the same displacement order. The code sums only the first. It does not establish a lower bound on the full moving-wall effective inertia following gauge integration.

There is also a factor-of-four error in the local arithmetic diagnostic. For \(f=\log\chi_\pi\), the two-state condition implemented at P:925–929 yields

\[
t_g^{\min}=-\frac{N}{4}f''(t)(t')^2 .
\]

At \(h=0.5\), \((t')^2=(a_z\,0.64\,\pi/4)^2/2\). P:996 instead uses a coefficient \(1/2\) multiplying the unsuppressed square. The corrected three-cube contribution at \(a_z=1\) is approximately \(15.0152\), consistent with half the six-cube result `30.030932935095056`.

The arithmetic obstruction remains large. The normalization-only scaling remains useful. Neither establishes the advertised universal trilemma.

## HIGH

### H1. The coexistence ledger omits the fermion pressure contribution

**P:1389–1413, 1505–1508, 1524–1536, 2078–2084. J:6, 370–374, 768–783, 842–845.**

The fermion subtraction explicitly introduces a linear term \((f_+-f_-)\sum s\). Its corresponding uncompensated pressure is substantial.

| \(M_w\) | Fermion \(f_- - f_+\) | Including reported long-path G4 gauge jump |
|---|---:|---:|
| 0.875 | 1.3481728929072743 | 1.4906402718011256 |
| 1.4 | 2.1558827130095555 | 2.2983500919034068 |

One chemical-potential coefficient can compensate the combined linear term when both contributions couple to the same operator. Its required value must include both sectors. The ledger's claimed exact pressure audit records only the gauge contribution.

G3 additionally uses different discretizations for its sea and gauge-local integrals.

### H2. G3 does not certify stationary, stable wall solutions

**P:1463–1486, 1803–1825, 1835–1863. J:375–736.**

The Newton solver can exhaust its iterations without convergence. It returns the gradient and translation and breathing eigenvalues, but the table discards all three and the gate checks none.

The two headline totals,

- `0.8958561189463177` at \(a_z=1/2\),
- `0.8322005680620497` at \(a_z=1/4\),

are correctly added. Their status as converged stable wall tensions cannot be established from the saved record.

An above-budget stationary configuration would also need a branch or lower-bound argument to exclude cheaper configurations.

### H3. G3 combines different regulators and photon preparations

**P:1793–1812, 1827–1833, 1856–1863, 2082–2093. J:301–374, 701–765.**

Every continuous-normal sea uses \(dz=1/12\), \(L=6\), independently of gauge spacing. The quarter-spacing gauge calculation uses \(L=4\). The photon test uses a coupling excursion of `1.5`, whereas the tension screen uses `0.64`, with a different exterior offset.

The explicitly stated quenched \(U=1\) and additive-composite qualifications are appropriate. They do not cover these additional mismatches. The live-slab stiffness establishes a separate finite-momentum control, without demonstrating simultaneous photon and tension behavior at one parameter point.

The transferred live-link chirality masses also remain unverified within the available sources.

### H4. The G4 positivity stress has no demonstrated matching to the MC action

**P:663–664, 925–950, 1538–1564, 1692–1715, 1970–1986. J:7–8, 846–1098.**

The wall solver adds `1.2 × log cosh` between neighboring matter sites. The MC uses midpoint spanning couplings, without the corresponding harmonic-mean replacement. The source supplies no derivation matching the coefficient `1.2`, cube counting, interpolation and overlap action to the simulated theory.

Its energy gradient and Hessian are correct for the phenomenological term implemented. Calling the total a positively completed isotropic Villain theory requires substantially more justification.

### H5. The finite-torus β=0 duality is missing a topological qualification

**P:163–178, 252–268, 1164–1172, 1200. J:143–162.**

Direct configurations satisfy \(m=dn\), hence have trivial magnetic cohomology. Poisson transformation of the unrestricted dual Villain ensemble produces coclosed integer two-forms including winding sectors.

Exact finite-volume equality requires matching those sectors, for example through the appropriate twist projection. The harmonic update samples flux and does not impose that projection.

The three discrepancies satisfy the numerical tolerance. They support approximate agreement at the tested volume. The exact finite-torus identity has not been demonstrated.

### H6. The registry comparison changes the finite system and solution branch

**P:1497–1503, 1602–1616, 1629–1649, 1974–1985. J:959–1070.**

With `N_sites=34`, `j=7`, the bond calculation has 34 matter sites and 238 conversion nodes. The site calculation has 35 matter sites and 239 conversion nodes.

The long-path \(M_w=1.4\) solutions also have different widths, `9.166023459325123` and `10.168308656146307`. They cannot be identified as a pure half-pitch translation of the same wall.

The short-path stiffness changes sign between registries. This is valuable evidence of registry sensitivity. A fixed-volume, matched-width comparison is needed to isolate it.

### H7. First-order coexistence and equilibration are overstated

**P:1115–1146, 1187–1210, 1695–1738. J:163–199, 239–254, 263–300.**

The phase finder compares a half-hot preparation with shorter hot and cold reference volumes. Its final interval is a bisection interval for this kinetic classification. It lacks an equilibrium coexistence criterion and uncertainty estimate.

The ramp reduces the cold–hot gap from `0.12806396484375004` to `0.009671386718750008`. That is strong evidence of improvement. A single observable at one negative-\(\tau\) preparation cannot establish equilibration across the interface runs.

Averaging differently initialized trajectories equally does not guarantee equilibrium phase weights. Fitting coexistence to the widening plateau also makes that plateau an insufficient independent validation.

## MEDIUM

### M1. Bulk and Stack numerical checks do not establish the advertised theorems

**P:670–736, 870–885, 1013–1020. J:11–44, 124–131.**

The cosine-moment expansion, chord construction and reported threshold comparisons are internally plausible. The source does not establish the theta bounds, stack coefficient, supermodularity theorem or conversion-floor reduction from the complete microscopic theory.

The supermodularity gate evaluates one two-variable example. The `3.5` floor falling below budget does not demonstrate an admissible wall below budget.

### M2. The fitted mass has additional model and statistical assumptions

**P:1085–1112, 1179–1185, 2080. J:201–238.**

The inversion \(M^2=\hat p^2(1-R)/R\) assumes a particular single-pole response. Different modes share configurations, the fit ignores covariance, and the `R > 3eR` selection can bias the heavy estimate.

The reported \(M\) is a lattice response parameter. A transfer-direction decay mass would require the lattice dispersion conversion. The claimed requirement `beta ~ 0.004` lacks a demonstrated interpolation at fixed physical preparation.

### M3. Pinning measures a fitted harmonic amplitude

**P:1901–1936, 1955–1960, 2030–2031. J:784–815.**

The force differentiation and reflected-face signs are consistent. Four translations cannot distinguish all higher harmonics, and the two faces of one configuration are correlated. The fitted amplitude uncertainty uses residuals as independent observations.

The steep control is compelling. The gentle and short estimates, respectively `43.53860427838913` with SE `38.302446308612495` and `29.994170892174036` with SE `25.44891655248185`, do not resolve small pinning.

Changing both width and coupling endpoints also prevents attribution solely to width. The fitted maximum harmonic curvature is distinct from the local relaxed Schur stiffness.

### M4. Counterterm interpretation exceeds the calculation

**P:1354–1359, 1490–1508, 1524–1530, 1940–1953, 2083. J:768–783.**

The negative midpoint chords and \(c_{\rm ct}=-4\,\mathrm{chord}(1/2)\) are correct. The added local term cancels the midpoint exactly. It does not cancel the entire chord.

The saved calculation at one spacing does not isolate the claimed \(O(a)\) UV-log contribution or establish that the unmodified full wall melts. The counterterm is an explicit mass-dependent change of bare theory.

### M5. The independent stiffness algebra is sound but incompletely gated

**P:817–867, 887–918, 1473–1485, 1626–1649, 2013–2042. J:46–57, 1100–1110.**

The constrained Hessian and \((B^TH^{-1}B)^{-1}\) formulas are correct at stationary points with the appropriate nonsingular constrained subspace. The \(4K_D\) normalization is consistent with the stated width and center definitions.

G1 does not enforce convergence of its shifted trial or save its achieved constraint residuals. G4 tests convergence while allowing unstable stationary points, and `any_fully_discrete_a1_Mw1p4_pos_overlap_survivor` is outside the PASS conjunction.

The reported absence of a survivor is correct for the enumerated rows. It does not exclude other branches.

### M6. Coordinate and slicing invariance remain insufficiently established

**P:485–487, 539–565, 959–1005, 2086–2093. J:7–8, 76–132.**

The helicity estimator using a common \(\beta\) is correct for its isotropic Maxwell validation. An anisotropic response needs orientation-dependent couplings and physical-volume normalization.

The equal-time-spacing control rescales the test displacement and action per time for the in-layer prefactor only. It does not construct the fully rescaled action, check spanning contributions or verify physical equivalence of slicings.

## LOW

- **Discrete Gaussian exactness.** P:135–154. Finite support and the early return at exponent 42 introduce small truncation errors. The update is a high-accuracy approximation. The deterministic composition of individually reversible updates preserves the target measure in the ideal limit without generally being reversible as a whole.
- **Identity coverage.** P:396–426. The rebuild check compares one selected flux and cube per trial, and normalizes the action error by total action. A complete incremental-array comparison would be stronger.
- **Precision terminology.** P:920–950. The Gram arithmetic uses 90-digit working precision, with some binary64 inputs and final outputs. The tiny negative minimum eigenvalue `-3.7366607854043163e-90` is consistent with roundoff. The analytic Poisson Gram factorization supplies the stronger positivity argument.
- **Obsolete scope description.** P:13–15, 1779–1791. The header promises a continuous-normal tension scan at both β values. G3 performs that scan at β=0.35 only.

## Checks that survive the audit

| Component | Assessment |
|---|---|
| Gaussian link heat-bath and overrelaxation | Correct conditional mean, precision and reflection. P:197–222. |
| Integer plaquette update | Correct oriented six-cube increments and quadratic coefficients, subject to truncation. P:224–250. |
| Harmonic flux | Correct unit-flux increment and action change, preserving \(dn\). P:252–268. |
| W-slice compensation | Correct end cancellation, distributed normal flux, parallel staples and magnetic increments. P:270–339. |
| Maxwell helicity and slab Fourier response | Correct tested isotropic normalization and transverse component counting. P:491–565, 1154–1162. |
| Thermodynamic integration | Correct derivative factors \(4a_z/2,\ 6/2\) and two-face convention. P:1669–1715. |
| Continuous-normal determinant | Correct negative log-determinant sign, spin multiplicity, AP weighting, uniform subtraction and mass derivatives for the implemented regulator. P:1242–1298. |
| Discrete Wilson determinant | Correct \(p^2+W^TW\), Cholesky normalization, AP seam, uniform integral and rank-two derivative algebra. P:1301–1359. |
| Wall derivatives | Correct chain rules for load, relay, sea, local counterterm and Gaussian stress. P:1400–1456, 1514–1600. |
| Negative-\(\tau\) witness | The negative transfer-matrix result is substantive for the tested cell. P:739–761, 952–957. J:71–75. |

The MC observables constructed from \(F\) and \(dn\) respect the underlying gauge redundancy. Gauge invariance alone does not resolve the identified slicing, parameter and registry issues.

## Saved JSON gate reconciliation

I checked all 19 named predicates against the saved quantities, all 27 wall budget flags, the component sums and the survivor predicate.

| Group | Saved checks | Numerical reconciliation | Physics disposition |
|---|---:|---|---|
| G1 | 5/5 | Available quantities agree. Site convergence flag omitted. | Revise |
| G2 | 5/5 | Agree | Revise |
| G3 | 4/4 | Agree | Revise |
| G4 | 5/5 | Agree | Revise |

All 27 budget flags agree with their stored totals. Twelve of eighteen G3 rows and two of nine G4 rows exceed `0.738`. The G4 survivor flag correctly evaluates to `false` for the saved table. **`ALL_PASS=true` accurately records the programmed regression checks, but it does not certify either mandatory physics gate.**

The most important surviving conclusions are the arithmetic positivity warning, the effectiveness of the compensated ramp, the substantial quenched heavy-mass sea cost, the negative discrete Wilson midpoint chord and the observed registry sensitivity.

The bare-parameter audit and the coordinate/slicing/registry audit both require revision before these can support a decisive physical kill-screen.

VERDICT: REVISIONS REQUIRED