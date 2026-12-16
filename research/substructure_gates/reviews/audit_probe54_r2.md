# Probe 54 — Round 2 independent audit

**Track 2 / M-G2 · `probe54_v2` · 16 December 2026**

## Overall verdict — NOT CLEAR

**Severity Summary — Critical: 1 | High: 4 | Medium: 5 | Low: 2**

The revised probe substantially improves the physics and numerical implementation. The original photon nonnormalizability objection is resolved under the new phenomenological localization law. The asymmetric zero-core-lift equilibrium and its logarithmic width scaling remain credible results.

The decisive remaining objection is that the validator still grants complete clearance to physically contradictory evidence, including an explicitly lifted core labeled as a zero-lift solution. The revised Dirac discretization also fails to establish that the two chiral profiles belong to one coupled massive Dirac eigenstate.

### Scope statement

| Claim | Independent assessment |
|---|---|
| Static asymmetric gravity–scalar equilibria | Supported within the specified effective model |
| Zero bare \(\Lambda_5\), zero C4 and zero explicit core lift | Supported for the primary archived preparation |
| Asymmetry-enabled core crossing | Supported locally and by numerical continuation |
| Full-line Maxwell zero-mode normalizability | Supported conditional on vacuum-aligned \(Z_4\) |
| Fixed-parameter scalar stability | Supported on the tested finite Dirichlet domains |
| Short-range chiral TT asymmetry | Numerically supported as a finite-box profile diagnostic |
| Coupled physical massive Dirac state | Unresolved |
| Asymmetric RS2 crossover | Supported as a thin-wall surrogate |
| Common microscopic determinant, dynamical flatness selection and E06-2 free fall | Unresolved |
| Automated scientific clearance | Fails adversarial verification |

**Verification boundary.** I inspected the complete 3,669-line script, prior audit, archived results, stdout and both guarded-run directories. I executed independent scalar reconstructions, digest checks and adversarial tests under `python3 -IB -W error`. I did not regenerate complete BVP profiles, eigensystems, graph spectra or the SymPy proof suite. The mandatory guard creates repository-local run records at `scripts/s11c_guarded_run.py:471–488`, conflicting with the requested strictly read-only audit.

No repository files were modified, staged or committed. Repository HEAD was `663b0999b13d38f3545fc7565593d1cdf231e13c`.

---

## 1. R1 finding disposition

Line references below refer to the [updated Probe 54 script](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py).

| R1 | Disposition | Independent evidence |
|---|---|---|
| C1 | **RESOLVED** | Vacuum-aligned polynomial has double zeros at both solved minima. Maximum archived endpoint weight across all grids is \(5.509887320021202\times10^{-16}\). Lines 1240–1245. |
| C2 | **PARTIALLY RESOLVED** | All five original contradictory mutations are rejected. New zero-splitting, hidden-core-lift and impossible Planck-normalization mutations receive full clearance. |
| H1 | **PARTIALLY RESOLVED** | Primary and Arch2 chiral signals retain sign under both refinements. Symmetric null is \( -2.886579864025407\times10^{-15}\). Independent chiral factorizations introduce a separate pairing problem. |
| H2 | **PARTIALLY RESOLVED** | V2B now includes all three gravitational sectors. Independent \(F,F_s,F_{ss}\) reconstruction agrees to roundoff. V1 multiplicity and the electromagnetic species assignment remain unresolved. |
| H3 | **RESOLVED** | Positive background offset repairs physical-profile flux positivity. Jordan and Einstein minimum archived flux energies are 1.1344818450939025 and 1.1344911484565927. Pointwise cancellation is disclosed. |
| H4 | **RESOLVED** | Correct quartic weight \(Z_4Fe^{-4A}\psi_0^4\) implemented separately from the quadratic diagnostic. Lines 1339–1350. |
| H5 | **RESOLVED** | Genuine two-slope thin-wall tensor kernel implemented. Primary and Arch2 midpoint \(\gamma\) differ. Numerical quadrature precision still needs qualification. |
| H6 | **PARTIALLY RESOLVED** | Original mass, norm, position, duplicate-radius and grid-order mutations rejected. Coherent sign reversal fails G5. New impossible SL, photon and Green-function evidence passes. |
| H7 | **PARTIALLY RESOLVED** | Nonconverged live controls and zero-curvature V2A now become inconclusive. Forged control preparations still score five kills. |
| M1 | **PARTIALLY RESOLVED** | Constant-friction trajectory is correct. The code differentiates an assumed leading width formula and overstates global verification. |
| M2 | **RESOLVED** | Fine and extended gauge residuals all pass 0.05. Core refinement factors range from 3.7243474005084676 to 4.002279824555769. |
| M3 | **PARTIALLY RESOLVED** | Reduced Einstein distance, physical width and Planck normalization are explicit. Common physical mass and momentum comparisons remain insufficiently documented. |
| M4 | **RESOLVED** | Fixed-tension common-detuning derivative correctly derived. Arch2 normalized value is \(-0.9475814354792841\). |
| M5 | **PARTIALLY RESOLVED** | Actual provenance matches. False hexadecimal script hashes, altered reference measurements, invalid scan evidence and forged V1 metadata still pass. |
| M6 | **PARTIALLY RESOLVED** | No uncaught exceptions in 4,018 deletion/null tests across all three public functions. Nineteen unchecked fields and several caught arithmetic exceptions remain. |
| M7 | **RESOLVED** | Integer replacement of a Boolean matrix gate and inconsistent five-of-six proof execution are rejected. |
| M8 | **PARTIALLY RESOLVED** | Consistent delocalized primary evidence validates and fails G1/G4. Delocalized Arch2 breaks the dependent flat control. Other delocalized identities remain unchecked. |
| L1 | **RESOLVED** | Six canonical radii cover exactly five decades. Overcritical control correctly identifies the \(-w\) exterior. |
| L2 | **PARTIALLY RESOLVED** | Graph stdout is neutral and malformed-input rendering is safe. Partial-verdict notes can still contradict the supplied preparation. |

**Disposition totals — 8 resolved, 11 partially resolved, 0 wholly open.**

The remaining findings below consolidate overlapping R1 deficiencies and newly identified problems. Their counts therefore differ from the disposition totals.

---

## 2. New and remaining findings

### Critical

#### R2-C1 — Full clearance remains possible for a physically contradictory primary background

**Script lines 2094–2122, 2217–2233, 2737–2842, 3007–3015.**

The validator checks algebraic relationships among reported fields without sufficiently binding them to the specified effective action.

Each of the following independent mutations passed with `valid=True`, `evidence_valid=True` and `primary_v2b_cleared=True` after matrix regeneration and rehashing.

| Mutation | Contradiction |
|---|---|
| Set primary `eq_param=0` on all three grids | Eliminates the splitting supporting the archived negative vacuum energies. |
| Introduce `UE_at_0=0.0025` while retaining `eps_core_red=0` and recomputing the scalar slope | A lifted core passes the zero-core-lift mechanism. |
| Set `min_F=12` | Exceeds both endpoint values near unity. |
| Set `wall_stress_centroid=500` | Outside the computational domain \([-36,36]\). |
| Set `Mpl4_geom_box=100` | Violates \(\int e^{2A}dw\leq72\) under the implemented \(A_{\max}=0\) normalization. |
| Multiply the fine Planck total by ten and consistently reduce the reported box ratio | Passes the one-sided `<1.02` convergence test. |

The zero-splitting mutation is independently decisive. At the archived primary minima, rebuilding the potential with \(\delta_0=0\) gives

\[
U_-=5.902557899051613\times10^{-8},\qquad
U_+=5.478639756795118\times10^{-10}.
\]

The archived negative vacuum energies remain accepted.

A minimal hidden-lift reproducer, applied to an in-memory copy, is

```python
for tag in ("bvp_coarse", "bvp_fine", "bvp_box2"):
    y = primary[tag]
    y["UE_at_0"] = 0.0025
    y["s_prime_at_0"] = math.sqrt(
        (12*y["M50_cubed"]*y["A_prime_at_0"]**2 + 0.005)
        / y["K_at_0"]
    )
```

The reconstructed core Hamiltonian vanishes. The physical relationship between the declared model and its core potential fails.

**Required repair.** Independently reconstruct \(F,K,U,U_s\) at the core and solved vacua from canonical preparation parameters. Enforce geometric bounds and two-sided convergence tolerances.

### High

#### R2-H1 — The mirror-factored Dirac calculation does not establish a coupled Dirac eigenpair

**Script lines 1271–1306, 1747, 2182–2185.**

The shared-grid construction successfully removes the previously demonstrated symmetric discretization bias. However, it computes two independent rectangular SVDs,

\[
B_L,B_R\in\mathbb R^{(N-1)\times(N-2)},
\]

and selects the last right singular vector from each.

For one physical massive Dirac mode, the chiral components must satisfy mutually coupled first-order equations,

\[
D_L\chi_L=m\chi_R,\qquad D_L^\dagger\chi_R=m\chi_L,
\]

with compatible domains and boundary conditions.

The saved residuals instead check \(B_Lv_L-m_Lu_L\) and \(B_Rv_R-m_Ru_R\) separately. Neither residual tests the selected opposite-chirality profile. Each rectangular matrix also has a structural left nullspace of dimension at least one, omitted by the economy SVD.

| Diagnostic | ZeroEps | Arch2 |
|---|---:|---:|
| Fine \(m_D\) | \(6.60431392377172\times10^{-9}\) | \(8.650019050049146\times10^{-6}\) |
| L/R relative mass discrepancy | \(1.0754832932430457\times10^{-5}\) | \(5.857676517767372\times10^{-6}\) |
| Coarse-to-fine relative mass shift | 0.08788607931943782 | 0.027428441378822943 |
| Matched-spacing box shift | \(1.7134228650032446\times10^{-8}\) | \(2.901233235378641\times10^{-10}\) |

The mass grid shift is ungated. In Arch2, the two fine singular values differ by \(5.066901346771331\times10^{-11}\), while the sum of the reported individual residuals is \(3.649104032618003\times10^{-14}\).

There is also a full-line interpretation issue. In conformal distance, the asymptotic Dirac superpotential \(e^AM_{\rm eff}\) tends to zero. The associated partner potentials decay toward zero, leaving a continuum extending to zero mass. The finite positive singular values require a bound-state or resonance analysis before physical particle identification.

**Disposition.** Retain the converged finite-box chiral density diagnostic. Require a mutually adjoint discretization, coupled residuals, boundary-mode accounting and mass-grid convergence before claiming a physical massive pair.

#### R2-H2 — Impossible SL and electromagnetic evidence passes all primary gates

**Script lines 2135–2215, 2856–2921, 3016–3040.**

The following mutations independently retain full primary clearance.

| Mutation | Missing constraint |
|---|---|
| `sl_ext.sl_halfwidth_actual=1000` | SL domain must lie inside the available BVP domain. |
| Set extended \(m_0^2=0.5\), updating its relative shift | Dirichlet domain monotonicity and extension consistency. |
| `W_gam_left_end=-1` | Nonnegative kinetic weight. |
| `I_gam_tail=1e6`, updating total | Tail reconstruction from endpoint weights and decay constants. |
| `core_flat_frac_0p1=2` | Fraction bounded by unity. |
| `photon_rms_x_split=-1` | Nonnegative RMS. |
| `cG_over_cF_quad_diag=-9` | Positive weighted Schwinger ratio. |
| Set all three UV Green ratios to \(-2\), updating differences and shifts | Positivity of the finite-box TT inverse quadratic form. |

The last mutation is particularly serious. The positive-definite Euclidean TT operator at nonzero momentum implies \(G_{LL},G_{RR}>0\).

A further mutation sets the symmetric null signal to 0.4 on every grid. The validator still reports `VIABLE_SYMMETRIC_BASELINE`, with a note claiming zero chiral asymmetry.

#### R2-H3 — Must-fail controls and continuation evidence remain insufficiently bound

**Script lines 2420–2497, 2554–2566, 3102–3117, 3229–3310.**

The original nonconvergence defects are fixed. Both live-control failures now return `INCONCLUSIVE_SOLVER_FAIL`.

Nevertheless, each of these modifications independently receives valid evidence, five control kills and primary clearance.

- Give all four symmetric continuation rows the same \(\epsilon=0.0025\), set \(A'_0=1\), and update `max_abs_Ap0`.
- Set `c_overcrit=0` and change the L14 run's actual length to 10.
- Reverse the V2A Jordan vacuum signs while retaining the old Einstein-frame energy.
- Give the flat control a negative radius, negative KK term and nonzero four-dimensional term.
- Set every asymmetric continuation row to `converged=False`, zero both core slopes and assign negative widths.

G6 evaluates a single contender summary. It does not require valid evidence for the reported continuation or logarithmic scaling.

#### R2-H4 — V1 sector weights and flux validation remain physically underdetermined

**Script lines 795–875, 1783–1809, 3052–3077.**

The V1 stiffness carries a bulk gravitational weight of 280,000. The corresponding odd potential carries unit weight.

For the stated 35 multiplets at a cutoff ratio of 20, an ordinary shared-regulator vacuum contribution would scale as

\[
35(20)^5=112{,}000{,}000
\]

in slab vacuum-energy units. An independent suppression or subtraction law is required to interpret the implemented V1 model microscopically.

The flux validation also accepts the following independent changes.

- Add 10 to both solved-vacuum flux energies and the reported minimum, leaving the background and bare offset unchanged.
- Switch the Einstein-balanced preparation's `einstein_bal` field to false.
- Set its predicted slope ratio to \(-1\).

The balance-law tolerance of \(10^{-4}\) exceeds the actual fractional Einstein correction of \(4.619574404363114\times10^{-5}\).

**Qualification.** The archived positive flux profiles themselves pass. These objections concern their derivation and automated verification.

### Medium

| ID | Finding and reproducer | Script lines |
|---|---|---|
| **R2-M1** | **Flatness uniqueness and width theorem overclaims.** The sum rule supplies a necessary equilibrium condition. Neither parameter uniqueness nor global branch existence follows from the symbolic calculation. The width derivative is taken from a supplied asymptotic expression. | 125, 512–520, 542–560, 1874–1902 |
| **R2-M2** | **Finite-box stability scope.** All sampled levels are positive, but extended-domain ground levels move by up to 0.0821857082582229 relative to the fine core result. Extension shift is recorded without a gate. The canonical open-seam list omits the infinite-domain scalar spectral question. | 124–130, 1148–1190, 1733–1736, 2135–2150 |
| **R2-M3** | **Delocalization handling remains incomplete.** A consistent signed-slope primary mutation validates and fails G1/G4. Adding a common \(+1\) to both vacuum energies still validates because endpoint Hamiltonians are skipped. A delocalized Arch2 preparation produces an empty flat-control table and `ctrl_flat5d_invalid`. | 1455–1467, 1867, 1897, 2012, 2805–2826, 3292–3310 |
| **R2-M4** | **Provenance and schema integrity.** A script hash of 64 zeros, a 64-hex string followed by a newline, `python_version="bad"`, false isolation flags and a negative Probe 48 slope ratio all validate. The live script is never compared by `validate_envelope`. | 155, 169–170, 2621–2632, 3380–3410 |
| **R2-M5** | **Unchecked fields and exception masking.** Nineteen fields can be deleted without invalidation. Zero `k_avg`, zero scale ratio and string-valued Planck totals reach the catch-all exception handler instead of producing ordinary field diagnostics. | 2800, 3007–3009, 3091–3100, 3474–3476 |

### Low

#### R2-L1 — Exact crossover wording exceeds numerical precision

**Script lines 117–121, 1387–1411, 1415–1449.**

The analytical asymmetric kernel is correct. The numerical transform uses asymptotic approximations and a finite \(200\pi\) integration endpoint.

At \(z=40.0001\), independent scaled-Bessel evaluation gives an absolute discrepancy of \(1.2083001044160824\times10^{-8}\) in the implemented ratio.

For the symmetric preparation at \(r/\ell=1000\),

\[
10^6G_{\rm KK}/G_4=0.4997831807625743.
\]

The leading asymptotic limit is \(0.5\). An independent integration-by-parts estimate of the omitted endpoint contribution gives approximately \(0.00019169\) in these scaled units.

The discrepancy does not threaten the archived GR threshold. A cutoff-refinement or tail-error estimate would support stronger precision claims.

#### R2-L2 — Partial-verdict notes and unit comparisons remain misleading

**Script lines 31–35, 100, 1276, 1336–1337, 2284–2327.**

Setting primary `eps_core_red=0.1` produces a valid partial verdict whose note still claims zero core lift. Giving Arch2 a nonzero bare term produces the analogous contradiction.

The physical width conversion is now correct. However, the imposed mass and TT momenta should be explicitly identified in reciprocal reduced-distance units. Under the reported conversion, the imposed mass 1.5 corresponds to 0.06339849217164166 in reciprocal physical-distance units.

Arch2's reported \(\ell_{\rm AdS}/H\) differs from the pinned Stage C target by a relative 0.03871488953584579. Its name should be understood as an approximate ratio comparison.

---

## 3. Independent verification summary

### 3.1 P54A mathematical audit

| Proof | Independent assessment |
|---|---|
| **T1** | Proper-time integrals and derivatives pass for \(x>0\). Independent Bessel evaluation agrees to \(4.440892098500626\times10^{-16}\) relative error at tested mass points. The 2:1 weights are supplied coefficients. Balanced cancellation is algebraically imposed. The `SingleOperator` proof name remains broader than its content. |
| **T2** | Correct Jordan–Einstein transformation assuming positive \(F\), positive lapse and the stated boundary treatment. Hamiltonian conservation follows from the supplied equations. |
| **T3** | Localization identities, V1 balance algebra and fixed-tension asymmetric detuning derivative pass. The V2A result applies to its prescribed positive-energy mass point. |
| **T4** | Local zero-lift obstruction and constant-friction linear trajectory pass. Smoothness and \(U_s(0)=0\) are required for the symmetric uniqueness argument. The global width inference is asymptotic. |
| **T5** | Formal noncanonical scalar differential identity passes wherever \(r^2=Ks'^2>0\). The formal gauge solution is excluded by the imposed Dirichlet boundary conditions. The symbolic substitution alone does not derive the entire perturbation theory. |
| **T6** | Aligned double zeros, Weyl weights, Dirac rescaling, quartic coefficients and Bessel derivative pass. Constant-mode differential checks are automatic. Normalizability additionally requires the asymptotic decay demonstrated below. |

The independent Einstein-frame reduction gives

\[
K=F^{-1}+\frac{4M}{3}\left(\frac{F_s}{F}\right)^2,
\qquad U=F^{-5/3}V_J,
\]

\[
6MA'^2-\frac12Ks'^2+U=0,
\qquad A''=-\frac{Ks'^2}{3M}.
\]

The numerical implementation correctly evolves these equations in reduced Einstein proper distance after transforming the Jordan action.

For T3, differentiating the supplied junction equation yields

\[
\frac{dH_4^2}{d\ln\delta}
=-\frac{k_-+k_+}{1/k_-+1/k_+}
=-k_-k_+.
\]

This assumes fixed tension and common fractional scaling of the two vacuum energies. The actual thick-wall splitting parameter can also change wall tension and the equilibrium profiles.

The archived one-percent Arch2 result of \(-5.799496584803768\times10^{-10}\) is a linear approximation. Solving the stated thin-wall junction algebraically at a fractional detuning of 0.01 gives \(-5.796288403696205\times10^{-10}\).

### 3.2 Coupled backgrounds

I independently reconstructed the proper-time kernels, CW counterterms, all three V2B sectors, V1 cancellation profiles, stiffness derivatives, vacuum stationarity, asymptotic decay rates and Hamiltonian identities.

Across all fifteen BVP summaries, the maximum discrepancies were

| Diagnostic | Maximum absolute discrepancy |
|---|---:|
| Sampled \(F\) implementation | \(3.3306690738754696\times10^{-16}\) |
| Sampled \(F_s\) implementation | \(6.938893903907228\times10^{-17}\) |
| Sampled \(F_{ss}\) implementation | \(6.938893903907228\times10^{-17}\) |
| Reconstructed vacuum energy | \(4.795426208903386\times10^{-16}\) |
| Vacuum derivative | \(1.241859844959569\times10^{-15}\) |
| Core Hamiltonian | \(4.1715329107683274\times10^{-14}\) |
| Relative endpoint Hamiltonian | \(9.100831199759796\times10^{-11}\) |
| Relative localization sum | \(6.574740751830177\times10^{-13}\) |
| Normalized localization difference | \(2.0828433983608422\times10^{-11}\) |

All fifteen archived summaries claim convergence. The largest reported relative Hamiltonian residual is \(2.2400601978923693\times10^{-10}\).

The folded left-side derivative signs, nine boundary conditions, unknown equilibrium parameter and asymptotic scalar decay roots are consistent for the archived localized branch.

### 3.3 Scalar SL spectrum

The implementation evaluates the continuous BVP interpolant at actual half-grid locations and constructs the correct symmetric generalized-eigenvalue reduction. Grid sizes are 801, 1601 and 2001, with 799, 1599 and 1999 interior points.

| Contender | Fine \(m_0^2\) | Extended \(m_0^2\) | Fine gauge residual | Extended gauge residual | Refinement |
|---|---:|---:|---:|---:|---:|
| ZeroEps | 0.000172438 | 0.000171625 | 0.02981 | 0.04538 | 3.9844 |
| Arch2 | 0.01626749 | 0.01499778 | 0.00919 | 0.00878 | 3.7243 |
| V1 Jordan | 0.00804455 | 0.00738371 | 0.00590 | 0.00566 | 3.9269 |
| V1 Einstein | 0.00804076 | 0.00737992 | 0.00583 | 0.00564 | 3.9267 |
| Symmetric | 0.05687060 | 0.05540853 | 0.04270 | 0.04605 | 4.0023 |

Values in this comparison table are rounded.

The gauge identity follows directly from

\[
P A''=-\frac{e^{-2A}}{3M},
\qquad
P=\frac{e^{-2A}}{Ks'^2}.
\]

The finite-domain quadratic form is positive for the supplied coefficients. These are credible finite-domain stability diagnostics. No continuum mass gap is established.

### 3.4 Photon and quartic projection

The revised localization polynomial is

\[
Z_4(s)=
\left[\frac{(s-s_-)(s_+-s)}{-s_-s_+}\right]^2.
\]

It eliminates the R1 asymptotic constant. For example, the original unshifted Stage C polynomial would still give a primary right-vacuum weight of \(2.6831529045552384\times10^{-9}\).

For the revised preparation,

\[
W_\gamma\sim e^{-2\beta_\pm |w|},
\qquad
W_4\sim e^{-(2\beta_\pm-4k_\pm)|w|}.
\]

The smallest independently reconstructed quartic decay exponent across all fifteen summaries is 1.4874438805307673, strictly positive.

The primary fine-grid results are

| Quantity | Value |
|---|---:|
| \(W_\gamma(-L)\) | \(1.9460538769277716\times10^{-30}\) |
| \(W_\gamma(+L)\) | \(4.996561532407538\times10^{-31}\) |
| \(I_{\gamma,\rm box}\) | 12.693688569237734 |
| \(I_{\gamma,\rm tail}\) | \(1.0273439515326888\times10^{-30}\) |
| \(I_{\gamma,\rm tot}\) | 12.693688569237734 |

Every archived tail and total satisfies the implemented arithmetic exactly at floating-point precision.

The quartic Schwinger coefficients independently reproduce

\[
(c_F,c_G)_B=(7,1)/45,\qquad
(c_F,c_G)_F=(8,14)/45.
\]

| Contender | Quartic projection \(c_G/c_F\) | Quadratic diagnostic |
|---|---:|---:|
| ZeroEps | 0.9999876795966727 | 0.9999878825710699 |
| Arch2 | 0.9999719792015733 | 0.9999723332194778 |
| V1 Jordan | 0.9953353876364811 | 1.0088193283734983 |
| V1 Einstein | 0.9951926080371026 | 1.0087951697865012 |
| Symmetric | 0.9999931730790695 | 0.9999931741863606 |

The V1 deviation reverses direction between the two projections, demonstrating the physical importance of the R1 correction.

The projection remains conditional on the chosen charged split multiplet and phenomenological localization coefficient. The field-dependent electromagnetic participation of the other sectors is unspecified.

### 3.5 Chiral signal and asymmetric RS2

All enlarged-box grids have the same spacing as their corresponding fine grids.

| Contender | Fine \(\Delta G_{\rm UV}\) | Signal-relative grid shift | Signal-relative box shift |
|---|---:|---:|---:|
| ZeroEps | +0.002016067447474068 | 0.0036319277260092563 | 0.000017949589092086466 |
| Arch2 | −0.000647962088965226 | 0.007663166685698436 | 0.0017694344009094689 |
| V1 Jordan | +0.0026585738773294842 | 0.00014386722865381563 | 0.0001705977664736483 |
| V1 Einstein | +0.00340499918377013 | 0.00016644339871717072 | 0.00015817230347727759 |

The symmetric coarse, fine and enlarged-box signals remain at machine precision. The R1 short-range signal reversal is eliminated.

The asymmetric exterior kernel uses the correct derivative identity

\[
R=\frac{K_1(z)}{K_2(z)},\qquad
R'=R^2+\frac{3R}{z}-1,
\]

and response

\[
G_5(p)=\frac{2}{p[R(p/k_-)+R(p/k_+)]}.
\]

Its low-momentum pole has coefficient \(2k_{\rm eff}\), where

\[
k_{\rm eff}=\frac{2k_-k_+}{k_-+k_+}.
\]

All thirty archived warped-radius rows have positive KK contributions. Independent reconstruction of their tensor/bending ratios agrees within \(2.220446049250313\times10^{-16}\).

The primary crossover is

| \(r/\ell_{\rm eff}\) | \(\gamma\) |
|---:|---:|
| 0.01 | 0.5115217400658701 |
| 0.1 | 0.5964257181689616 |
| 1 | 0.8730925221034685 |
| 10 | 0.9951614096578332 |
| 100 | 0.999944352893984 |
| 1000 | 0.9999994415709134 |

This supports a contender-dependent thin-wall crossover. The finite-box TT calculation and this exterior surrogate do not collectively establish a sourced thick-wall PPN solution.

### 3.6 Asymmetry-locked zero-lift mechanism

**This remains the strongest positive result.**

At \(s=0\), the primary preparation has \(U=U_s=0\). Consequently,

\[
s'_0{}^2=\frac{12M}{K_0}A'_0{}^2.
\]

A symmetric crossing forces both initial derivatives to vanish. Smooth ODE uniqueness then excludes a nontrivial crossing through that initial state.

Independent reconstruction gives

\[
K_0=2.7394399948966477,\qquad
m_0^2=\frac{U_{ss}(0)}{K_0}=0.671703238743656.
\]

The resulting predicted leading logarithmic slope is

\[
-\frac{2}{m_0}=-2.440289068694986.
\]

The four archived continuation points yield an independent regression slope of \(-2.443995534126494\).

| Asymmetry | \(H_{\rm grad,red}\) | \(H+(2/m_0)\ln|A'_0|\) |
|---:|---:|---:|
| 0.80 | 12.530345204248876 | −9.880023617345321 |
| 0.65 | 13.281536778345957 | −9.878134040650652 |
| 0.50 | 14.072567326747457 | −9.876946872922378 |
| 0.35 | 15.038440498745864 | −9.876154699146205 |

The spread is **0.003868918199115612** using the primary-row \(m_0\).

The exact constant-friction linearized solution is

\[
s(w)=\frac{s'_0}{\sqrt{m_0^2+4A_0'^2}}
e^{-2A'_0w}
\sinh\!\left(\sqrt{m_0^2+4A_0'^2}\,w\right).
\]

Its small-\(|A'_0|\) behavior supports the leading logarithm. Identification with the stress-weighted global width remains a numerical inference. The continuation omits each row's equilibrium splitting, preventing an independent row-specific reconstruction of \(m_0\).

### 3.7 Graph and controls

The five-dimensional Clifford construction, hopping antisymmetry, Hermiticity and determinant multiplicities are consistent. All eight seeds exhibit both recorded regulator sign orderings.

Independent reconstruction of all ten aggregate statistics gives a maximum discrepancy of \(1.3877787807814457\times10^{-17}\).

The graph remains a relative-to-core mass-perturbation test. Its balanced core is zero by subtraction.

| Control | Assessment of archived evidence |
|---|---|
| V2A | Correct prescribed-mass obstruction. Independently reconstructed \(U_s(S_B)=1.0858563390216678\), excluding interpretation as a stationary vacuum. |
| Symmetric ZeroEps | Correct local obstruction. All four positive-lift slopes agree with \(\sqrt{2\epsilon}\) within \(9.193167060939089\times10^{-14}\). |
| Overcritical | Correct analytic exterior signs. Archived Planck growth is 2.8985019056511114. |
| Negative \(F\) | Correct wrong-sign tensor kinetic obstruction. |
| Flat 5D | Correct imposed tensor response with \(\gamma=0.5\) at all six radii. |

All five archived controls support their stated, restricted purposes.

---

## 4. Reproducibility and validator fuzzing

### Scientific determinism — PASS

| Artifact | Independently verified SHA-256 |
|---|---|
| Script | `60b259bc8a442038411ee7616265c2bc92db79010cdb197fb2b91aeef3df9660` |
| Archived JSON | `6a8c740f03fb4361b14953d179f67e990e63a616c07451b9c991b89d8b1f205e` |
| Archived stdout | `2af57e80ebf62a450fca50a9f1ed656d1d7e1c6958f6c8877344d7dc4ac3688d` |
| Scientific payload, both runs | `e0ed7c040c1aac074969f8793fed5b84f9b7dad416b310f1315f5cf8d101e6a1` |
| Envelope digest, both runs | `a821ac886bcc547c0e8df607570c58053640bb399b389912dbeb2e6970128e7b` |
| Complete canonical envelope excluding three runtimes | `2d651bf519b5b60a9c6b7b3b02b5f9367b71d0d5713349b2159de1a00d08dc1c` |

Both saved envelopes validate and reproduce their matrices and stdout exactly. Raw JSON differs exclusively at lines 24, 2010 and 2244, all runtime fields. Raw stdout differs exclusively on its runtime line. The published results pair matches detB byte-for-byte.

### Guard evidence

| Check | detA | detB |
|---|---:|---:|
| Launcher / child exit | 0 / 0 | 0 / 0 |
| Stderr bytes | 0 | 0 |
| Resource samples | 56 | 55 |
| Maximum sampled memory peak, bytes | 350924800 | 294555648 |
| Maximum swap, bytes | 0 | 0 |
| Memory cap | 16 GiB | 16 GiB |
| PIDs cap | 32 | 32 |
| Memory events / OOM | 0 | 0 |
| Limits and duration verified | Yes | Yes |

Both runs used eight allocated CPUs, single-threaded native libraries, unlimited systemd runtime and no wall or inactivity deadline.

### Upstream provenance

The three requested upstream filenames do not exist at the supplied paths. The script pins different files at lines 70–84. I verified those actual references.

- [Stage C v4d Mathematica results](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json)
- [Probe 48 asymmetric bulk results](research/substructure_gates/results/probe48_3d_stage3_asymmetric_spin0_spin12_bulk_results.json)
- [Probe 53 grain graph backreaction results](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json)

All three file hashes and independently reconstructed scientific payload hashes match. Stage C's six source hashes and four reference hashes also match. Probe 48 and Probe 53 script hashes and the Probe 53 envelope digest pass.

### Adversarial validation results

Tests used independent deep copies, canonical digest reconstruction and fresh matrix derivation for scientific mutations. Matrix-corruption tests preserved the deliberately altered matrix.

| Sweep | Attempts | Rejected | Accepted | Uncaught exceptions |
|---|---:|---:|---:|---:|
| Single-key deletion | 2,009 | 1,990 | 19 | 0 |
| Null substitution | 2,009 | 1,972 | 37 | 0 |

The null count includes 18 unchanged, already-null gates. The two digest-null cases were verified separately without replacing their mutated values during rehashing.

Neither `derive_p54c_matrix` nor `format_stdout` raised an uncaught exception during either sweep.

Verified successful defenses include

- Rejection of oversized \(10^{308}\) graph values and \(10^{200}\) radii.
- Rejection of ordinary nonhexadecimal digests.
- Strict Boolean matrix comparison.
- Correct Hamiltonian and SVD threshold behavior at the exact boundary and immediately below it.
- Valid evidence with adverse G3, G4 and G5 outcomes.
- Neutral graph stdout after a coherent reversal of its sign evidence.
- Inconclusive classification of nonconverged controls.

The remaining adversarial counterexamples in Section 2 prevent clearance.

---

## 5. Final gate assessment

| Gate | R2 assessment |
|---|---|
| G1 — Static localized gravity BVP | **Scoped support** |
| G2 — Zero bare \(\Lambda_5\) and C4 | **Pass as imposed V2B choices** |
| G3 — Fixed-parameter SL stability | **Scoped support on finite domains** |
| G4 — Four-dimensional universality and RS2 | **Partial support**, pending Dirac pairing and physical exterior completion |
| G5 — Chiral gravity and quartic EM | **Partial support**, with significantly improved numerical evidence |
| G6 — Zero-lift asymmetric locking | **Scoped support for the archived branch** |
| Automated evidence integrity | **Fail** |

### Research disposition

Preserve the asymmetric core-crossing mechanism and logarithmic scaling as a promising conditional effective-model result. Preserve the revised full-line photon localization calculation and the asymmetric thin-wall crossover as separately qualified results.

The static flatness selection, fine-sea degeneracy protection, microscopic sector consolidation, full-line spectral interpretation, sourced thick-wall response and dynamical two-body 0PN free fall remain open. Probe 54 supplies no independent derivation of E06-2.

The immediate clearance requirements are action-bound validation, coupled Dirac verification and canonical control reconstruction.

**Critical: 1 | High: 4 | Medium: 5 | Low: 2**

# NOT CLEAR