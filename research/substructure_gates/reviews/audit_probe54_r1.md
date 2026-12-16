# Probe 54 independent technical and physics audit

**Track 2 / M-G2 · `probe54_v1` · 16 December 2026**

**Overall verdict — NOT CLEAR**

The archived calculations demonstrate a credible finite-width asymmetric gravity–scalar equilibrium with zero explicit bare vacuum term, zero flux and zero core lift in the specified effective model. They do not establish the claimed single-operator microscopic realization, fully localized electromagnetic sector, or converged short-range chiral gravity prediction.

The decisive physics objection is that the primary solution retains a nonzero asymptotic Maxwell kinetic weight. The constant photon mode therefore has infinite norm on the full line.

| Finding class | Critical | High | Medium | Low |
|---|---:|---:|---:|---:|
| Archived physics and numerical interpretation | 1 | 5 | 4 | 1 |
| Automated validation and reporting | 1 | 2 | 4 | 1 |
| **Total** | **2** | **7** | **8** | **2** |

## 1. Scope and verification status

Audited artifacts

- [Probe 54 script](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py)
- [Archived JSON](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json)
- [Archived stdout](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_stdout.txt)
- [detA]( _scratch/s11c/p54_v1_detA/) and [detB](_scratch/s11c/p54_v1_detB/) guard records
- [Stage C numerical source](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl)

Repository HEAD was `663b0999b13d38f3545fc7565593d1cdf231e13c`. The three Probe 54 artifacts were untracked. Their content hashes identify the audited revision.

**Verification limitation.** I independently derived the equations, checked archived scalar identities and endpoint values, reconstructed graph statistics, inspected every numerical implementation and exercised the actual validation functions in memory under `python3 -IB -W error`. I did not regenerate the complete BVP profiles, eigensystems or eight graph spectra. The required guard writes repository-local run records, conflicting with this read-only audit. Sandbox access to the systemd user manager was denied and the escalation returned `approval request failed`. No unguarded physics jobs were launched.

No repository files were edited, staged or committed.

## 2. Integrity, provenance and determinism

### SHA-256 verification

All requested hashes matched independently.

| Artifact | SHA-256 |
|---|---|
| Script | `d9821ddb1868939675639fc553779a1874276044d1c9861d272d9613efcd03d0` |
| JSON | `571f10a595a4bbdc843c4401c7de77aecdc4d4d1d3fa6b9e94bbc51485e3dc65` |
| Stdout | `4a3cb48bc177a1cccccac6d60972b173f77e3789951570f87a794115c3ec1969` |
| Scientific payload | `ccf122b9c26b80c8515c254c951f113d3dbeeb954b988c90a57222805a3ca767` |
| Envelope digest | `5f335036c70dc20a99668f8cb705d54fec093af18b960219421bfb167df99ac3` |

### Upstream pins

| Upstream | File and independently reconstructed payload |
|---|---|
| Stage C v4d | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f`<br>`5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Probe 48 | `f48dc0f3e1d89dac8d88b2b6e1c1cd1e1a1580bf6e37217b2970d2db3c129404`<br>`2b536fb8f688fe8756b9d104bc5641686b506416967dfa9019858442fd757dd4` |
| Probe 53 | `6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390`<br>`9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f` |

I also verified Stage C's six Wolfram source hashes and four reference JSON hashes, Probe 48 and Probe 53's script hashes, and Probe 53's envelope digest. Stage C required preserving Wolfram's numeric serialization when reconstructing compact RawJSON.

### AST and guard telemetry

| Check | detA | detB |
|---|---:|---:|
| Launcher / child exit | 0 / 0 | 0 / 0 |
| Stderr bytes | 0 | 0 |
| Resource samples | 39 | 40 |
| Peak memory bytes | 291225600 | 305111040 |
| Maximum swap bytes | 0 | 0 |
| Memory limit | 16 GiB | 16 GiB |
| Verified limits and duration | Yes | Yes |
| OOM / memory events | 0 | 0 |

Both runs used eight allocated CPUs, single-threaded native libraries, `RuntimeMaxUSec=infinity` and no wall or inactivity deadline.

- Clean compilation under warnings-as-errors.
- Zero AST assertions.
- Zero RNG imports. The graph generator uses an explicit deterministic 64-bit linear congruential recurrence.
- Both archived envelopes validate without errors.
- Both regenerated stdout strings match their respective archived stdout byte-for-byte.
- Both regenerated verdict matrices match.

**Scientific determinism passes.** Raw JSON differs only at the three runtime fields. Raw stdout differs only on its runtime line. After removing those three JSON fields, both complete envelopes have canonical SHA-256 `882c2667b8aeacbaee1283037c1449e989457816fa036dff31dddc9bb78455ee`.

The detB directory contains stdout but no separate JSON snapshot. Its stdout matches the target results pair.

## 3. P54A independent derivation audit

### T1 — Proper-time integrals and species coefficients

**Algebra passes.**

For \(x>0\),

\[
J_p(x)=\int_0^\infty t^{-p}e^{-1/t-xt}\,dt
=2x^{(p-1)/2}K_{p-1}(2\sqrt{x}).
\]

Writing \(z=\sqrt{x}\), the independent reduction gives

\[
\begin{aligned}
J_{3/2}&=\sqrt\pi e^{-2z},\\
J_{5/2}&=J_{3/2}(z+\tfrac12),\\
J_{7/2}&=J_{3/2}(z^2+\tfrac32z+\tfrac34),\\
J_{-1/2}&=J_{3/2}\frac{1+2z}{2z^3}.
\end{aligned}
\]

Differentiation gives \(J_p'=-J_{p-1}\). Consequently, lighter bosons produce negative vacuum energy with the specified subtraction and multiplicities.

The four minimal real scalars and four-component Dirac determinant give gravitational weights \(2/3,1/3\) and Maxwell weights \(2/3,4/3\) in the declared normalization.

The script independently integrates the three principal kernels. Its symbolic 2:1 gravity calculation starts with the two heat-kernel coefficients already inserted. It verifies their consequences.

### T2 — Weyl transformation and Hamiltonian

**Passes for the stated scalar–tensor action.**

Let \(M=M_{5,0}^3\), \(g_J=F^{-2/3}g_E\), and assume \(F>0\). Direct conformal transformation and integration by parts give

\[
K=\frac1F+\frac{4M}{3}\left(\frac{F_s}{F}\right)^2,
\qquad U=F^{-5/3}V_J.
\]

The reduced Lagrangian is

\[
L_E=e^{4A}\left[
\frac{6M A'^2}{N}-\frac{K s'^2}{2N}-NU
\right].
\]

Its variations yield

\[
6MA'^2-\tfrac12Ks'^2+U=0,
\]

\[
A''=-\frac{Ks'^2}{3M},\qquad
Ks''+\tfrac12K_s s'^2+4A'Ks'=U_s.
\]

These equations conserve the Hamiltonian exactly. The script enumerates all 125 Christoffels and uses the correct Ricci contraction and boundary term.

The numerical evolution uses Einstein proper distance after transforming the Jordan action. That distinction matters for interpreting reported widths and masses.

### T3 — Asymmetric localization and flux balance

**Algebra passes subject to its endpoint assumptions.**

With \(\Sigma=\int Ks'^2dw\),

\[
k_-+k_+=\frac{\Sigma}{3M},
\qquad
k_-^2-k_+^2=\frac{|U_-|-|U_+|}{6M}.
\]

Hence

\[
k_\pm=\frac{\Sigma}{6M}
\mp\frac{|U_-|-|U_+|}{4\Sigma}.
\]

Two-sided localization requires

\[
\big||U_-|-|U_+|\big|<\frac{2\Sigma^2}{3M}.
\]

The Jordan-balanced prediction \(k_+/k_-=(F_-/F_+)^{5/6}\) and Einstein-balanced correction to the flux have the correct signs and prefactors.

A stationary positive-energy vacuum cannot support this flat-sliced asymptotic solution. The V2A control's choice of vacuum still needs qualification below.

### T4 — Zero-lift asymmetric locking

**The local mechanism is sound. The theorem claim exceeds the proof.**

At the balanced core,

\[
s'_0{}^2=\frac{12M}{K_0}A'_0{}^2.
\]

For a symmetric solution, \(A'_0=0\) enforces \(s'_0=0\). Smooth ODE uniqueness at \(U_s(0)=0\) then prevents a nontrivial finite-width crossing.

For constant local friction \(a=A'_0\), the linearized solution is

\[
s(w)=\frac{s'_0}{\sqrt{m_0^2+4a^2}}
e^{-2aw}\sinh\!\left(\sqrt{m_0^2+4a^2}\,w\right).
\]

The script drops the friction term at leading order and checks the resulting sinh solution. The logarithmic width scaling follows asymptotically.

**M1 — Proof scope.** T4 does not establish global existence, uniqueness, or an exact formula for the stress-weighted width. Its leading-order trajectory and the archived continuation provide good evidence for a particular branch.

### T5 — Fixed-parameter scalar stability

**The differential identity passes.**

Canonicalizing through \(d\phi=\sqrt K\,ds\), setting \(r^2=\phi'^2\), and transforming the longitudinal scalar perturbation to \(v=e^{2A}\psi\) gives

\[
-\left(\frac{e^{-2A}}{r^2}v'\right)'
+\frac{2e^{-2A}}{3M}v
=m^2\frac{e^{-4A}}{r^2}v.
\]

Substituting \(v=A'\) and \(A''=-r^2/(3M)\) indeed gives zero.

This agrees with the constrained scalar perturbation structure in [Giovannini's gauge-invariant scalar-brane analysis](https://arxiv.org/pdf/hep-th/0106041).

The code checks the differential identity after supplying the operator. Positive Dirichlet eigenvalues follow from its positive quadratic form wherever \(r^2>0\). The formal gauge solution does not satisfy those Dirichlet boundary conditions.

### T6 — Maxwell, TT, Dirac and quartic coefficients

**Local algebra passes.**

The transverse operators have the expected coefficients

\[
(P_\gamma,Q_\gamma)=(e^{2A}Z_4F^{-1/3},Z_4F^{-1/3}),
\qquad
(P_T,Q_T)=(e^{4A},e^{2A}).
\]

The Dirac rescaling produces the required \(A'/2\) connection term and the Einstein-frame mass factor \(F^{-1/3}\).

Independent expansion of the two Schwinger kernels gives

\[
(c_F,c_G)_B=(7,1)/45,\qquad
(c_F,c_G)_F=(8,14)/45.
\]

Thus

\[
\frac{c_G}{c_F}=\frac{J_B+14J_F}{7J_B+8J_F}.
\]

The equal-mass limit is exactly one. The local identity does not determine the integrated quartic photon weighting.

## 4. P54B archived numerical evidence

### Coupled backgrounds

I independently evaluated the potentials, core constraint, endpoint stiffnesses, vacuum stationarity, localization identities and scale conversions using the saved parameters.

| Contender | \(H_{\rm red}\) | \(\ell_{\rm AdS}/H\) | Fine SL \(m_0^2\) |
|---|---:|---:|---:|
| V2B ZeroEps | 12.530352912509473 | 394.8324909958758 | 0.0001718398624945089 |
| V2B Arch2 | 7.598599663082522 | 531.9581107065558 | 0.01500626360651994 |
| V1 Jordan | 10.5848300152434 | 283.38399239698504 | 0.0073986195069668075 |
| V1 Einstein | 10.585688761545759 | 283.3680152698372 | 0.007394826482974726 |
| Symmetric | 3.9436879881286995 | 1978.1810386517657 | 0.055509178299651296 |

Across all 15 archived BVP summaries:

| Independent diagnostic | Maximum discrepancy |
|---|---:|
| Reconstructed vacuum energy | \(4.753210086812232\times10^{-16}\) |
| Vacuum derivative magnitude | \(1.61474295306413\times10^{-15}\) |
| Core Hamiltonian magnitude | \(4.2203409820681936\times10^{-14}\) |
| Relative endpoint Hamiltonian | \(9.18284166599102\times10^{-11}\) |
| Relative localization sum | \(7.225331444260519\times10^{-13}\) |
| Normalized localization difference | \(2.0203524514207103\times10^{-11}\) |

The folded left-side derivative signs, nine boundary conditions for eight variables plus one unknown equilibrium parameter, asymptotic decay roots and Hamiltonian constraint are consistent.

Fine-to-coarse width differences remain below \(2.83\times10^{-5}\). Larger-box differences remain below \(4.94\times10^{-5}\). All 15 claim solver convergence.

These are strong consistency checks on the archived effective backgrounds.

### SL convergence

**M2 — Gauge convergence is overstated.**

The refinement factors are close to four, supporting second-order discretization. The actual fine-grid relative gauge residuals remain substantial.

| Contender | Fine relative gauge residual |
|---|---:|
| V2B ZeroEps | 1.2437202155752594 |
| V2B Arch2 | 0.6494758224703985 |
| V1 Jordan | 0.3823658600705352 |
| V1 Einstein | 0.38098397294503067 |
| Symmetric | 5.416214705711457 |

G3 tests the improvement factor without imposing an absolute accuracy requirement. The SL calculation also lacks a separate domain-extension study. Its evidence supports positive finite-box spectra and the expected convergence order.

### Dirac modes and short-range gravity

The staggered Dirac matrix is square and upper bidiagonal. Its determinant is the product of its diagonal entries,

\[
\det B=\prod_i e^{(A_{i+1/2}+A_i)/2}
\left(-1/h+M_{i+1/2}/2\right).
\]

The reported grids and mass bounds keep these entries away from zero. There is no structural unmatched row, column or forced finite-matrix cokernel. The reported two-sided SVD residuals are small.

**H1 — The short-range chiral split fails the convergence test relevant to the signal.**

| Contender | Fine \(G_{LL}/G_{RR}\) | Larger box |
|---|---:|---:|
| V2B ZeroEps | 1.0022616838597846 | 1.0034820652598522 |
| V2B Arch2 | 0.999478449028193 | 1.000137679747093 |
| V1 Jordan | 1.00281728281625 | 1.003604573197478 |
| V1 Einstein | 1.0035638142191263 | 1.0043519964900745 |
| Symmetric | 1.0001851115755793 | 1.001163504149926 |

The Arch2 signal reverses sign. The primary ZeroEps signal changes by approximately 54% of its fine-grid magnitude.

The symmetric null signal grows by a factor of 6.285420813283939, remarkably close to the squared grid-spacing ratio of 6.25. This strongly implicates discretization or unequal left/right representation.

The G5 tolerance divides changes by the full ratio near one. That permits errors larger than the effect being measured. Cubic interpolation does not remove this demonstrated bias.

The primary Dirac mass also changes from \(6.6042822502516215\times10^{-9}\) to \(5.664506520211835\times10^{-9}\). A same-box Dirac refinement sequence is absent.

## 5. Decisive physical consistency findings

### C1 — The primary photon zero mode is nonnormalizable

[Script lines 1047–1074](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py#L1047)

The implemented weight is

\[
W_\gamma=\max(1-s^2/S_B^2,0)^2F^{-1/3}.
\]

For the primary ZeroEps solution,

\[
S_B=0.6324555320336759,\qquad
s_+=0.6324392623510634.
\]

Consequently,

\[
W_\gamma(+\infty)=2.6831843465641854\times10^{-9}>0.
\]

The constant photon solution therefore has

\[
\int_{-\infty}^{\infty}W_\gamma\,dw=\infty.
\]

The finite-box normalization and near-equal left/right charges cannot establish a normalizable four-dimensional Maxwell mode.

V1 Jordan has the analogous problem at its left endpoint, with limiting weight \(6.437870162561599\times10^{-10}\).

Moreover, Stage C [explicitly uses an unclipped quadratic profile](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L515). Applying that original polynomial to the displaced Probe 54 vacua yields nonzero asymptotic weights for all five contenders.

This invalidates the primary G4 interpretation.

### H2 — The microscopic single-operator claim fails

[Script lines 586–755](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py#L586)

V2B combines three distinct mass prescriptions.

1. The degenerate fine sea supplies asymmetric gravitational stiffness.
2. The CW slab masses \(X_0+4s^2,X_0+s^2\) supply the slab part of \(F\) and its triple-well potential.
3. The additional split masses \(X_0,X_0+\delta_0q^2(1-\alpha q)\) supply vacuum energy and birefringence.

The third contribution is absent from `F_derivs`, despite the model documentation explicitly claiming its inclusion. The Maxwell profile and bilayer mass are separately imposed.

V1 similarly combines an opposite-mass stiffness with the independent CW potential. Its total gravitational normalization includes the fine-sea enhancement without the corresponding multiplicity in the odd vacuum energy.

A shared regulator alone does not establish a common microscopic determinant. These are viable candidate effective interactions requiring an explicit species and coupling ledger.

### H3 — The V1 flux construction contains additional tuning and negative nominal flux energy

At Jordan balance, the chosen interpolation gives identically

\[
V_{\rm odd}+
\Delta V_{\rm odd}
\frac{V_{\rm odd,+}-V_{\rm odd}}{\Delta V_{\rm odd}}
-(V_{\rm odd,+}+\Lambda_J)
=-\Lambda_J.
\]

The entire odd profile is cancelled pointwise. This is substantially stronger than matching two vacuum pressures.

The actual solved right minima exceed \(S_B\). Substituting them into the stated flux contribution gives

| V1 preparation | Right-vacuum flux contribution |
|---|---:|
| Jordan | \(-9.66220626108516\times10^{-6}\) |
| Einstein | \(-3.58830121985677\times10^{-7}\) |

A literal positive kinetic five-form with the stated zero-reference flux cannot realize negative \(q^2/2\). A nonzero background offset and a derived coupling could change that interpretation. Neither is supplied.

The reported cancellation ratios of 5273.595617644308 and 5930.604806398514 are genuine fine-tunings.

### H4 — The integrated birefringence uses the quadratic Maxwell weight

[Script lines 1135–1144](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py#L1135)

For a Jordan-frame tangential quartic operator, four inverse metrics and the determinant produce

\[
\sqrt{-g_J}(F_{\mu\nu}F^{\mu\nu})^2
\propto Fe^{-4A}.
\]

The corresponding projection includes the fourth power of the photon wavefunction and any specified quartic localization coefficient.

The script integrates with \(W_\gamma=Z_4F^{-1/3}\). Stage C's [quartic calculation](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl#L877) explicitly uses \(Z_4Fe^{-4A}\).

The archived ratios are legitimate quadratic-weighted mass diagnostics. Their interpretation as exact projected physical quartic coefficients is unsupported. This affects G5 for every contender.

### H5 — RS2 crossover is a common surrogate

The Bessel derivative identity used in the integration by parts is correct:

\[
R=K_0/K_1,\qquad R'=R^2+R/x-1.
\]

The massless and massive tensor combinations also reproduce the expected symmetric RS2 limits. See [Garriga and Tanaka](https://arxiv.org/abs/hep-th/9911055).

However, substituting \(k_{\rm avg}\) into one symmetric thin-wall kernel makes \(\gamma\) effectively identical across all five backgrounds.

An asymmetric thin wall already requires a momentum-dependent response involving both exterior slopes, schematically

\[
G^{-1}(p)\propto p\left[
\frac{K_1(p/k_-)}{K_2(p/k_-)}
+\frac{K_1(p/k_+)}{K_2(p/k_+)}
\right].
\]

The distinction matters particularly for the primary \(k_+/k_-=0.35625550195124955\). See also [Gabadadze, Grisa and Shang](https://arxiv.org/abs/hep-th/0604218).

No contender-specific asymmetric PPN crossover was computed. The finite-box TT Green function does not supply the missing exterior response or scalar and brane-bending contributions.

**L1 — Range and sign labels.** The radii \(0.03\) through \(100\) span 3.5228787452803374 decades. The overcritical-control comments also identify the wrong side as anti-warped.

## 6. Naturalness, width scaling and controls

### Scale and asymmetry scans

The independently reconstructed normalizations are

\[
M=(1+35r^3)(4\pi)^{-5/2}J_{5/2}(0.25),
\qquad
\delta_{\rm bulk,eq}=\frac{\delta_{\rm slab}}{35r^5}.
\]

Both match every archived scale row. The latter is a leading-order equivalent splitting estimate.

The ZeroEps continuation gives \(H_{\rm red}=12.530352093869146\) through \(15.038450266731786\) as the asymmetry parameter declines from 0.80 to 0.35.

Independently, \(K_0=2.7394462071601575\) and \(m_0^2=0.671701714394099\) for the primary row. The resulting predicted leading logarithmic slope is \(-2.4402918376706864\). The four archived values of \(H+(2/m_0)\ln|A'_0|\) agree within 0.004.

**This is the strongest positive physics result of Probe 54.**

**M3 — Coordinate and scale ambiguity.** The Stage-A conversion factor is 23.65986869118245. Arch2's reported reduced width of 7.598599663082522 corresponds to 179.78187026539567 in the stated physical normalization. The dimensionless \(\ell/H\) comparison survives this conversion. The width, imposed Dirac mass and Green-function momentum require explicit common-unit definitions before comparison with Stage C. The reported `Mpl4_sq` quantities are geometric integrals without their overall gravitational normalization.

**M4 — The flatness derivative is imposed.** For fixed tension and common fractional bulk-energy detuning, differentiating the asymmetric thin-wall junction condition gives

\[
\frac{dH_4^2}{d\ln\delta}=-k_-k_+.
\]

For the archived Arch2 slopes, the normalized derivative is \(-0.9475814999650286\), while the script inserts \(-1\). Its one-percent value is a symmetric estimate. A dynamical thick-wall response remains open.

### Eight-seed graph cross-check

The Clifford representation, Hermiticity construction, scalar Laplacian normalization and proper-time determinant multiplicities are consistent. Independent reconstruction of all ten regime aggregates from the eight seeds agrees to a maximum absolute discrepancy of \(1.3877787807814457\times10^{-17}\).

Both regulators exhibit the archived sign ordering.

The interpretation is limited by the preparation. Every contribution subtracts its own \(X_0\) reference, making the balanced-core zero exact by construction. Monotonicity of the logarithm and \(K_0\) kernel largely determines the remaining signs. The test cannot establish absolute boson–fermion vacuum cancellation for unequal graph spectra.

### Five must-fail controls

| Control | Independent assessment |
|---|---|
| V2A | Correct positive-energy obstruction at the prescribed mass point. \(U_s(S_B)=1.0858563390216678\), so this point is not a stationary vacuum of the full potential. |
| Symmetric ZeroEps | Correct uniqueness obstruction. The continuation also reproduces \(s'_0=\sqrt{2\epsilon}\). |
| Overcritical | Correct delocalization. The archived values are \(k_-=-0.12777777777787588\), \(k_+=0.5722222222223103\), with Planck-integral growth 2.8985019056511114. |
| Negative \(F\) | The wrong-sign tensor kinetic term is decisive. The assigned \(K_E=-1\) is not a derived regular Einstein-frame continuation through \(F<0\). |
| Flat 5D | Correct \(\gamma=0.5\) for the imposed tensor response. |

Only the symmetric continuation and overcritical control involve live BVP calculations. The five outcomes should be described as a mixture of analytical, constructed and numerical controls.

## 7. Adversarial validator audit

All tests used the actual imported functions with warnings promoted to errors. Mutations were made on independent in-memory copies. Both digests were reconstructed independently, with matrix regeneration where appropriate.

### C2 — Contradictory evidence can receive full clearance

The following individual mutations all produced `valid=True`, `evidence_valid=True` and `primary_v2b_cleared=True` after rehashing.

| Mutated primary evidence | Why it is contradictory |
|---|---|
| Reverse `UE_pls` to positive | A positive stationary vacuum contradicts the saved real asymptotic slope. |
| Set `sig_wall=0` | Positive two-sided slopes contradict zero integrated stress. |
| Set `M50_cubed=0` | The gravitational equations are undefined. |
| Multiply core scalar slope by 1.5 | Violates the exact zero-lift core Hamiltonian. |
| Set both Planck totals below the fine-box integral | Implies a negative exterior normalization contribution. |

The principal causes are absolute-value vacuum checks, conditional arithmetic checks skipped on invalid domains, and missing independent endpoint and core identities.

### H6 — Impossible spectral and convergence data pass

Accepted mutations included:

- `mD0=-1.0` and `mD0=0`.
- `I_gam=0`.
- `min_r2=0`.
- A left mean position outside the computational box.
- Identical coarse and fine grid sizes with the original refinement factor.
- A six-row RS2 table containing only two distinct radii.
- Opposite-sign fine and enlarged-box chiral signals.

The validator needs physical-domain checks, canonical preparation checks and signal-relative convergence criteria.

### H7 — Controls can be counted as killed without valid evidence

I changed all four symmetric continuation convergence flags to false. The validator still accepted the envelope and reported five successful kills.

The overcritical control likewise counts nonconvergence as a physical kill. A zero-curvature V2A mutation receives `KILLED_SIGN_WALL` despite lacking the strictly negative squared slope associated with that conclusion.

The matrix must distinguish a demonstrated obstruction from failed or inconclusive execution.

### M5 — Provenance and supporting evidence are insufficiently bound

Accepted rehashed mutations included:

- A script digest consisting of 64 `z` characters.
- Invalid Python execution metadata.
- Corrupted upstream reference measurements.
- Zero graph size.
- Zero equivalent bulk splitting with unchanged slab splitting.
- A modified V1 flux and cancellation ratio inconsistent with the balance law.
- A zero core slope in the asymmetry scan.

The actual archived provenance matched independently. The weakness concerns subsequent automated acceptance.

### M6 — Malformed inputs escape validation

Independent single-key deletion and null-substitution sweeps covered 1,581 dictionary paths each.

| Function | Deletion sweep | Null sweep |
|---|---:|---:|
| `validate_envelope` | 1,560 rejects, 17 accepts, 4 exceptions | 1,541 rejects, 40 accepts |
| `derive_p54c_matrix` | 265 exceptions | 225 exceptions |
| `format_stdout` | 0 exceptions | 10 exceptions |

The null sweep includes 18 unchanged, already-null gate values.

Reproducible validator exceptions include:

- Missing V1 `bare_Lam5_red` or `c4_flux_jump_red` → `KeyError`.
- Zero `F_plus` or zero RS2 radius → `ZeroDivisionError`.
- Null terminal radius row → `AttributeError`.
- A finite graph measurement of `1e308` → `RuntimeWarning` promoted to an exception.
- An RS2 radius of `1e200` → `OverflowError`.

Direct matrix derivation also assumes schema-complete input. It needs a clearly enforced precondition or defensive handling.

### M7 — Execution and matrix type integrity

A coherent five-of-six proof payload with `all_passed=False` and retained `execution_valid=True` was accepted despite contradicting `main()`.

Replacing a boolean G1 with integer `1` also passed matrix equality. The formatter subsequently displayed that gate as `-`.

Strict boolean and count validation is missing from the derived matrix comparison.

### M8 — Evidence and physical outcomes are only partially decoupled

Several adverse outcomes behaved correctly.

| Adverse mutation | Result |
|---|---|
| Ordered negative SL ground levels | Valid evidence, failed G3 |
| Charge ratio 1.1 | Valid evidence, failed G4 |
| Vanishing chiral split | Valid evidence, partial viability |
| Large consistent birefringence | Valid evidence, partial viability |
| Positive-stiffness ghost control | Valid evidence, `UNEXPECTED_PASS` |
| Reconstructed adverse graph aggregate | Valid evidence, graph gate false |

The exact Hamiltonian and Dirac threshold boundaries also behaved correctly, including adjacent representable values below the thresholds.

However, genuinely delocalized contender outcomes produce nonfinite Planck totals in the solver. The serialization and validation path rejects these before retaining the physical outcome. A structured unavailable-value representation is needed.

### L2 — Stdout can contradict the supplied evidence

The graph summary prints literal inequality signs. An adverse coherent graph mutation rendered

```text
v2b_-w=-1.4044e-01 < v2b_+w=+1.0000e-02 < 0
```

The formatter also throws on malformed nested aggregate entries and sufficiently oversized numeric fields. Several fixed verdict notes continue to describe successful mechanisms after their gates fail.

## 8. Final gate assessment

| Gate | Independent assessment |
|---|---|
| G1 — Static localized gravity BVP | **Scoped support** for the specified effective backgrounds |
| G2 — Zero bare \(\Lambda_5\) and C4 | **Pass as imposed parameter choices** in V2B |
| G3 — Fixed-parameter SL stability | **Scoped support** for positive finite-box spectra |
| G4 — Four-dimensional universality and RS2 | **Not clear** because of photon nonnormalizability and surrogate crossover |
| G5 — Chiral gravity and quartic EM | **Not clear** because of unresolved numerical bias and incorrect physical projection |
| G6 — Zero-lift asymmetric locking | **Scoped support** for the archived continuation branch |

The result worth preserving is the asymmetric core-crossing mechanism and its approximately logarithmic width scaling. Establishing a common microscopic model requires consistent determinant contributions, a normalizable electromagnetic sector, a realizable flux interaction, and grid-separated chiral convergence tests.

This probe supplies no independent derivation of dynamical two-body 0PN free fall. The E06-2 question remains open.

---

**Critical: 2 | High: 7 | Medium: 8 | Low: 2**

**NOT CLEAR**