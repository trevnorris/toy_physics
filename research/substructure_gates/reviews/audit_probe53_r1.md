# Independent adversarial audit — Probe 53 (`probe53_v3`)

## Verdict: **NOT CLEAR**

**Severity tally: 2C / 5H / 4M / 2L**

| Severity | Count | Principal concern |
|---|---:|---|
| Critical | 2 | Spin transport orientation and false-positive certification |
| High | 5 | Subtraction dependence, momentum substitution, backreaction claims, statistical support, evidence integrity |
| Medium | 4 | Mechanism eliminations, experimental controls, wave initialization, validator robustness |
| Low | 2 | Coordinate-map accuracy and provenance coverage |

**The saved run is internally reproducible in several important respects. Its claimed physical interpretation and fail-closed certification are not established.**

The strongest surviving result is a genuine induced-gravity-like response in the regulated continuum spectral calculation. The finite-graph calculation also contains interesting evidence, but its physical interpretation depends materially on the subtraction prescription and a spin-transport convention that requires correction.

The saved `CONDITIONAL_TRACK1_PASS` and `PASS_WEAK_FIELD_NEEDS_UV_CAP` verdicts should be suspended pending remediation.

---

## 1. Scope and verification method

I inspected exclusively the four authorized files. Throughout this report, references use the following abbreviations.

| Ref | File under `research/substructure_gates/` |
|---|---|
| **S** | `utils/probe_3d_stage3_m_g1_grain_graph_backreaction.py` |
| **J** | `results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json` |
| **O** | `results/probe53_3d_stage3_m_g1_grain_graph_backreaction_stdout.txt` |
| **U** | `results/probe52_3d_stage3_gravity_mechanism_showdown_results.json` |

Independent read-only verification included:

- SHA-256 and canonical payload reconstruction.
- Exact stdout regeneration and comparison.
- Mathematical inspection of all six symbolic arguments.
- Independent second-order spectral trace calculations for the continuum Bloch operators.
- Small-graph checks of tangent normalization, antisymmetry, spin-link identities and Hermiticity.
- Independent evaluation of the spin intertwining orientation.
- Reconstruction of saved Hessian identities, stationarity equations and optical predictions.
- Independent position-recurrence verification of the trapped-packet and photon calculations, including refinement and flat references.
- Adversarial mutations of in-memory copies, including recomputed payload hashes.

I did not replay the full production job or regenerate its finite-graph ensemble. No files were modified and no commits were made.

---

## 2. Findings register

| ID | Severity | Finding | Principal references |
|---|---|---|---|
| C1 | Critical | Spin transporter is oriented oppositely to its matrix-block action | S653–717, 746–785, 834–902 |
| C2 | Critical | Rehashed, physically contradictory PDE evidence receives certification | S1961–2084, 2111–2155, 2343–2401 |
| H1 | High | Flat-torus subtraction changes the physical response, including its sign | S607–624, 947–989, 1450–1480 |
| H2 | High | Bloch and finite-graph momenta are substituted across inequivalent boxes | S566–591, 1428–1480 |
| H3 | High | The advertised live self-consistent two-body calculation exceeds what is solved | S12–14, 1097–1139, 1381–1512 |
| H4 | High | Finite-graph emergence criteria accept statistically unresolved or discrepant results | S930–989, 1850–1887, 2181–2196 |
| H5 | High | Load-bearing symbolic, graph and control evidence can be falsified without invalidation | S1606–1928, 2160–2244 |
| M1 | Medium | Several mechanism eliminations and the hybrid ceiling exceed their derivations | S362–413, 1462–1468, 1535–1561, 2246–2289 |
| M2 | Medium | Controls confound relevant variables and omit important finite-graph systematics | S719–790, 1006–1048, 1889–1928 |
| M3 | Medium | Forward-frequency initialization is not exact, and optical observables require narrower interpretation | S1177–1192, 1248–1317, 1354–1377 |
| M4 | Medium | Validator accepts malformed semantics and can raise uncaught exceptions | S89–113, 208–227, 1631–1647, 2343–2401 |
| L1 | Low | The “exact” proper-density coordinate map has measurable quadrature error | S607–624 |
| L2 | Low | Provenance and stdout verification have incomplete integrity coverage | S127–146, 178–205, 2370–2405, 2539–2567 |

---

# 3. P53A — Mathematical and symbolic audit

## T1 — Euclidean Einstein–Hilbert Hessian

**Assessment: PASS for the stated static diagonal metric.**

**References:** S238–303, J24–55.

The script constructs the Christoffel symbols from the metric, contracts the Ricci tensor, expands the resulting curvature density, and averages over a period. The calculation is legitimate.

Using \(D=d+1\) and

\[
ds_E^2=e^{2\phi}d\tau^2+e^{2\psi}d\mathbf{x}^2,
\]

the integrated curvature density, up to periodic boundary terms, is

\[
\sqrt g R \simeq
(d-1)e^{\phi+(d-2)\psi}
\left[2\phi'\psi'+(d-2)(\psi')^2\right].
\]

For the cosine amplitudes used in T1,

\[
H_{\rm EH}
=-\frac{(d-1)M_Dq^2}{2}
\begin{pmatrix}
0&1\\
1&d-2
\end{pmatrix}.
\]

This establishes the following reference values.

| \(D\) | \(H_{\phi\phi}\) | \(H_{\phi\psi}\) | \(H_{\psi\psi}\) | \(\gamma\) |
|---|---:|---:|---:|---:|
| 3 | 0 | \(-M_Dq^2/2\) | 0 | Undefined |
| 4 | 0 | \(-M_Dq^2\) | \(-M_Dq^2\) | 1 |
| 5 | 0 | \(-3M_Dq^2/2\) | \(-3M_Dq^2\) | \(1/2\) |

The negative determinant and the special \(D=3\) case are correct.

This calculation supplies a reference Hessian for two restricted scalar metric perturbations. It does not independently establish the full tensor Einstein action.

## T2 — Dirac conjugation and minimal-length regulator

**Assessment: PASS with a qualification.**

**References:** S305–327, J56–60.

The flat-measure conjugation is correct:

\[
e^{(\phi+d\psi)/2}
e^{-\psi}
\left(\partial_z+\frac{\phi'+(d-1)\psi'}{2}\right)
e^{-(\phi+d\psi)/2}
=
e^{-\psi/2}\partial_z e^{-\psi/2}.
\]

The regulator identity is also correct for positive \(a,\lambda\):

\[
\int_0^\infty\frac{ds}{s}
e^{-a^2/s-\lambda s}
=2K_0(2a\sqrt{\lambda}).
\]

The saved relative error is `2.2029141103260648e-14`.

The qualification is that the Bessel identity receives a one-point numerical verification. The script does not symbolically derive the general integral identity. The summary's description of six symbolic derivations is consequently somewhat expansive.

## T3 — Geodesic distance and isotropic volume correction

**Assessment: SCOPED PASS.**

**References:** S329–360, 607–717, J61–66.

The transverse chord calculation gives the correct second-order reduction,

\[
d_g^2=r_\perp^2-
\frac{\epsilon^2}{12}(\psi'_0)^2r_\perp^4.
\]

The longitudinal variance calculation is correct for the two-point example. The isotropic constant shift cannot affect the order-\(\epsilon^2\) Einstein–Hilbert gradient action at nonzero \(q\).

I also checked the general mixed-chord construction used in P53B.2. Its longitudinal first-order forcing has the correct combination

\[
\epsilon_\phi\Delta\tau^2+
\epsilon_\psi(r_\perp^2-\Delta z^2).
\]

The subtraction of the squared zero-mean antiderivative is consistent with minimizing the second-order geodesic energy.

However, T3 itself proves two special chord cases and a four-dimensional EH identity. It does not symbolically establish the complete production link construction, the midpoint spin transport or the finite-graph subtraction.

## T4 — Laue obstruction and Rule 1 equilibrium

**Assessment: Conditional algebra passes. General mechanism elimination remains unsupported.**

**References:** S362–383, 1462–1468, J67–71, U55–65.

For the explicitly prescribed directional law,

\[
\delta\phi=-\alpha_bT_{00},\qquad
\delta\psi=\frac{\alpha_b}{3}\sum_iT_{ii},
\]

setting every spatial stress to zero gives \(\gamma=0\).

For the stipulated cross-linked Hessian, the calculation correctly gives

\[
U=\frac{(d-2)T_{00}}{C},\qquad
V=\frac{T_{00}}{C},\qquad
\gamma=\frac1{d-2}.
\]

There are two scope problems.

1. Laue balance ordinarily constrains **integrated** stresses of a stationary isolated system. It does not imply pointwise vanishing stress or vanishing stress at every nonzero Fourier momentum.
2. The code does not independently derive the scalar Rule 2A response. Its PDE control copies Rule 1's clock potential and imposes \(V=0\).

These distinctions matter for the elimination verdicts. See M1.

## T5 — Scalar conductance obstruction

**Assessment: The linear angular selection rule passes. The broader obstruction is unproved.**

**References:** S385–394, 2285–2289, J72–75, 2668–2679.

The determinant and angular averages are elementary and correct:

\[
\det g_{\rm shear}=1,\qquad
\langle\cos 2\theta\rangle =
\langle\sin 2\theta\rangle=0.
\]

They establish the absence of a linear scalar–shear coupling under the particular isotropic averaging assumption.

They do not establish vanishing quadratic shear response. For example,

\[
\left\langle\cos^2 2\theta\right\rangle=\frac12.
\]

An isotropic material can possess shear stiffness. A scalar conductance network whose link weights depend on directional geometry can also acquire a quadratic shear susceptibility.

The classification of all directional extensions as Rule 1 is not derived here.

## T6 — Attraction and optical response

**Assessment: Algebra passes. The optical interpretation is conditional.**

**References:** S396–413, 1097–1139, 1354–1377, J76–80.

For the linear response equations,

\[
H
\begin{pmatrix}\phi\\\psi\end{pmatrix}
=
\begin{pmatrix}-\rho\\0\end{pmatrix},
\]

the code correctly obtains

\[
U=\frac{\rho H_{\psi\psi}}{\det H},\qquad
V=\frac{\rho H_{\phi\psi}}{\det H},
\]

\[
K_{\rm eff}
=H_{\phi\phi}-\frac{H_{\phi\psi}^2}{H_{\psi\psi}},
\qquad
\gamma=\frac{H_{\phi\psi}}{H_{\psi\psi}}.
\]

For positive modal density, positive effective stiffness gives the desired modal sign.

A positive \(H_{\phi\psi}\) alone does **not** establish repulsion. The saved Dirac-only D4 control has

\[
H_{\phi\psi}=0.2718462749624721,\qquad
K_{\rm eff}=0.00044865590995525617>0
\]

and produces attractive motion, consistently with T6. The validator's “not repulsive” diagnostic at S1713–1714 is physically misleading. See J198–208 and O31.

The optical factor \(1+\gamma\) follows from the assumed weak metric and geometric-optics approximation. T6 directly defines the factor and checks its substitutions. It does not derive the photon equation from the microscopic graph.

---

# 4. P53B.1 — Continuum Bloch calculation

## 4.1 Genuine spectral calculation

**References:** S454–563, J86–801.

The continuum worker genuinely constructs Fourier-truncated scalar and Dirac operators, evaluates their eigenvalues and performs regulated spectral sums.

I found no explicit \(\sqrt g R\) term inserted into this computation.

The scalar operator contains the appropriate measure conjugation and time/spatial weights. The Dirac operator uses the symmetrized longitudinal derivative anticipated by T2. The transverse radial integration weights and frequency reflection factor are consistent for the two dimensions being evaluated.

The output is a numerical approximation involving:

- A finite longitudinal Fourier basis.
- A 22-point quadrature in each continuous momentum variable.
- A fixed proper-time regulator.
- Finite-amplitude Hessian differences with `eps = 0.02`.

These are genuine spectral measurements of the specified regulated model.

## 4.2 Vacuum cancellation

**References:** S489–521, J178–218, 312–352, O9–12.

The flat-space cancellation is genuine for the chosen matched spectra and weights.

In D4 at \(L=16\), the saved values are:

| Species | Flat action density |
|---|---:|
| Four real scalars | \(-0.18177522763537857\) |
| One Dirac field | \(+0.1817752276353786\) |
| Balanced sum | \(2.7755575615628914\times10^{-17}\) |

The two-component reduced Dirac representation includes a multiplicity factor of two. Consequently, its flat contribution cancels the four real scalar contributions at the same mass and regulator.

This is an imposed species and regulator balance with a correctly realized cancellation. The calculation does not derive why the microscopic material must contain precisely those species, masses or cutoffs.

The notation \(n_s=2n_f\) needs an explicit convention for counting fermionic species or components. In ordinary field-count language, these D4/D5 continuum runs contain four real scalars and one four-component Dirac field.

## 4.3 Independent spectral check

I independently evaluated the quadratic spectral response using the divided-difference formula for the second variation of a matrix-function trace. This avoids repeating the production finite-amplitude eigensolver.

| Dimension | \(L\) | Saved \(\gamma\) | Independent infinitesimal-response \(\gamma\), approximately |
|---|---:|---:|---:|
| 4 | 8 | 0.9278271270734983 | 0.927754 |
| 4 | 12 | 0.9636176021524452 | 0.963534 |
| 4 | 16 | 0.9786219635839744 | 0.978532 |
| 5 | 8 | 0.48699662716611763 | 0.486876 |
| 5 | 12 | 0.493909808231915 | 0.493786 |
| 5 | 16 | 0.4966069048657364 | 0.496482 |

The independent values support the reported trend. The small differences are consistent with evaluating the infinitesimal Hessian instead of the saved finite-amplitude stencil.

Increasing the longitudinal cutoff in this independent check also preserved the D4/D5 approach to their reference ratios.

**The continuum weak-field scaling is the strongest positive evidence in Probe 53.** Three finite-box measurements still cannot establish the exact \(q\to0\) limit.

### H2 — Inequivalent momentum sectors and boxes

**References:** S566–591, 1428–1459, 1473–1482, J357–578, 579–801, 1005–1009, 1633–1637, 2038–2055, 2086–2103.

The claim at S569–570 that evaluating mode one on \(L_{\rm eff}=16/m\) produces the identical Hessian of mode \(m\) on \(L=16\) is false for the finite Fourier calculation.

On the large box, the cosine perturbation couples Fourier indices differing by \(m\). The operator decomposes into \(m\) momentum residue classes. The shorter periodic box retains only one of these sectors unless the remaining Bloch phases are explicitly included.

The saved cutoffs also change.

| Nominal mode | Actual box length | Actual \(k_{\max}\) |
|---:|---:|---:|
| 1 | 16 | 15.707963267948966 |
| 2 | 8 | 15.707963267948966 |
| 3 | \(16/3\) | 16.493361431346415 |
| 4 | 4 | 18.84955592153876 |
| 5 | 3.2 | 19.634954084936208 |

My independent infinitesimal-response comparison demonstrates the difference directly.

| D4 mode | Short-box \(\gamma\) | Full \(L=16,\ M=40\) \(\gamma\) |
|---:|---:|---:|
| 2 | 0.927754 | 0.927500 |
| 3 | 0.872374 | 0.870294 |
| 4 | 0.825205 | 0.819548 |
| 5 | 0.788285 | 0.778220 |

For these continuum parameters the discrepancy is modest. It nevertheless disproves exact equivalence.

The finite-graph substitution is more consequential. P53B.3 directly assigns \(q=2\pi/16\) to Hessians measured at different physical momenta.

| Input | Measured \(q\) | PDE-assigned \(q\) |
|---|---:|---:|
| D4 N320 | 0.8975979010256552 | 0.39269908169872414 |
| D5 N256 | 1.0471975511965976 | 0.39269908169872414 |
| D4 CoordFixed | 1.3962634015954636 | 0.39269908169872414 |

The graph already displays substantial momentum dependence in its D4 UV control. Carrying its Hessian to a different momentum without a derived scaling law is unjustified. Amplitude normalization conceals the resulting absolute-stiffness discrepancy.

**Remediation**

Evaluate all continuum modes on the actual common box, or sum all appropriate Bloch sectors. Use graph measurements at matching physical momenta, or supply and independently test a momentum-dependent interpolation. Keep original and assigned momenta explicit in the results.

---

# 5. P53B.2 — Finite disordered graphs

## 5.1 Construction and geometric identities

**References:** S157–175, 607–790.

The construction samples deterministic pseudorandom uniform points, applies a proper-volume coordinate transformation, computes approximate metric distances, and constructs a normalized Gaussian-kernel graph.

There is no explicit continuum EH action in the finite-graph eigensolver.

The following features are assumptions of the microscopic model:

- A smooth diagonal metric with two prescribed perturbations.
- A density-preserving redistribution of the points.
- Metric-dependent Gaussian link weights.
- A specific normalized Laplacian.
- A Clifford algebra and metric-derived spin connection.
- A Wilson term, masses and regulator.

The graph is effectively dense. Its Gaussian weights are positive for all finite separations in the tested regime. The files contain no actual contact-packing or non-overlap construction. “Touching-grain graph” therefore describes the intended interpretation of a weighted random geometric graph.

### Tangent and Hermiticity checks

Using independent small-graph evaluations in each dimension, I obtained the following maximum residuals.

| \(D\) | Tangent norm residual | Tangent antisymmetry residual | Kinetic Hermiticity or anti-Hermiticity residual |
|---|---:|---:|---:|
| 3 | \(1.78\times10^{-15}\) | 0 | \(8.88\times10^{-16}\) |
| 4 | \(3.55\times10^{-15}\) | 0 | \(6.66\times10^{-16}\) |
| 5 | \(3.55\times10^{-15}\) | 0 | \(1.33\times10^{-15}\) |

The half-link square and Wilson Hermiticity residuals were also at floating-point precision.

These checks support the algebraic implementation. They do not establish that the transporter has the correct physical orientation.

## C1 — Spin connection oriented oppositely to the matrix action

**References:** S653–657, 710–717, 746–785, 834–902, J803–808, O15.

This is the most important operator-level finding.

The graph displacement is constructed as

\[
\Delta x_{ij}=x_j-x_i.
\]

The RK4 calculation integrates the transport equations from the initial endpoint \(i\) toward the final endpoint \(j\),

\[
\dot U=-A_sU,\qquad
\dot V=-\Omega_sV.
\]

Its successful positive-\(\xi\) test checks

\[
U_{i\to j}\,\gamma(V_i)\,U_{i\to j}^\dagger
\simeq \gamma(V_j).
\]

But the graph matrix is assembled with block indices \((i,j)\). Acting on a spinor column, that block maps a spinor at \(j\) into the frame at \(i\). Its link should transform as a \(j\to i\) transporter under local frame changes.

The code inserts the forward transporter into that block.

I tested the reverse intertwining identity using the script's own RK4 witness.

| Test | Residual |
|---|---:|
| Saved forward test, \(\xi=+1\) | \(8.033787047160067\times10^{-7}\) |
| Required reverse test using the same positive transporter | \(0.020964742765505563\) |
| Reverse test using its adjoint | \(8.033786618469363\times10^{-7}\) |

The distinction is approximately four orders of magnitude on the supplied witness.

Hermiticity survives the orientation error because reversing an edge still conjugates the transporter. Hermiticity alone cannot certify local frame covariance.

There is a further approximation in using the same half exponential on both sides of the midpoint tangent. For a spatially varying connection, the actual two half-path integrals generally differ.

**Consequence:** The saved positive-\(\xi\) graph cannot presently be certified as the intended covariant Wilson–Dirac discretization. The RK4 witness validates a forward transport convention without checking its placement in the assembled operator.

**Remediation**

1. Fix and document the spinor transformation and matrix-action conventions.
2. Use the transporter appropriate to the receiving and sending indices, including separately oriented midpoint half-links.
3. Perform an end-to-end local-frame transformation test of the assembled graph operator.
4. Test actual graph edges against independently integrated transport in D3, D4 and D5.
5. Regenerate the affected finite-graph and downstream results.

A different consistent row-spinor convention would require an explicit demonstration of the equivalent transformation law throughout the assembled operator.

## H1 — The flat-torus subtraction materially determines the result

**References:** S607–624, 947–989, 1044–1048, 1450–1480, J1073–1103, 1701–1731.

The saved arithmetic

\[
H_{\rm curv}=2H(q)-H(0)
\]

is correct. Its physical justification is insufficient.

The factor two accounts for the mean-square normalization of a cosine compared with a uniform mode. The subtraction additionally assumes a particular relationship between the uniform finite-box susceptibility and the nonzero-momentum response.

The two measurements actually have different constrained variations.

At \(q=0\),

\[
c_0=-\frac{\epsilon_\phi+d\epsilon_\psi}{D}.
\]

At nonzero \(q\),

\[
c_0=-\frac1D\log I_0(\epsilon_\phi+d\epsilon_\psi)
=O(\epsilon^2).
\]

The uniform perturbation projects out the volume direction already at first order. The nonzero-momentum perturbation retains that direction locally.

Consequently, \(H(0)\) is a constrained shape susceptibility on a finite torus. The artifact provides no independent demonstration that it is the correct local baseline for subtraction from every finite-\(q\) component.

The numerical impact is decisive.

### TrLog response before and after subtraction

| Measurement | Raw \(H(q)\) | Subtracted \(H_{\rm curv}\) |
|---|---:|---:|
| D4 \(\gamma\) | 0.5886872292080637 | 1.1282510428395147 |
| D4 \(H_{\phi\phi}/H_{\phi\psi}\) | 0.46363330815763465 | 0.02445927300907408 |
| D4 \(K_{\rm eff}\) | 0.0011065066320459175 | 0.027991203467216636 |
| D5 \(\gamma\) | 0.24262947499295476 | 0.4384667861424655 |
| D5 \(\det H\) | 0.00017502596091606974 | −0.0010667617854429358 |
| D5 \(K_{\rm eff}\) | −0.003923053602608998 | +0.013831190855072624 |

**The D5 raw graph response has the opposite effective attraction sign.**

The SmoothK0 D5 response also changes sign, with raw stiffness `-0.000515592043053076` and subtracted stiffness `0.0018998684059555605`.

This is a physical interpretation problem even if the subtraction ultimately proves defensible. The attractive D5 response is presently a property of the subtracted estimator.

### Normalization inconsistency

T1 and P53B.1 use cosine-amplitude Hessians. If the uniform baseline is zero for a pure EH gradient term, then \(H_{\rm curv}=2H(q)\).

Applying the same extraction formula

\[
M_{\rm ind}=-\frac{2H_{\phi\psi}}{(d-1)q^2}
\]

to both objects introduces a factor-of-two difference in the coefficient convention.

Under the T1 cosine convention, the D4 subtracted TrLog coefficient would be `0.015737682060502092`, compared with the saved `0.031475364121004185`.

The ratios and signs are unaffected by this overall factor. Absolute stiffness and source normalization are affected.

**Remediation**

Derive the subtraction from a specified constrained effective action. Measure multiple small nonzero momenta at fixed microscopic parameters and increasing transverse volume. Report the raw, baseline and subtracted responses separately, using a common Fourier normalization. Require the attractive sign and target ratios to survive the independently justified limit.

## H4 — The finite-graph uncertainties do not establish emergence

**References:** S930–989, 1850–1887, 2181–2196, J877–906, 972–1001, 1073–1103, 1189–1197, 1701–1731, 1816–1825.

The delete-one jackknife formula is correctly implemented for a ratio of paired sample means.

The problem concerns interpretation and validation of the resulting numbers.

| Dimension and kernel | Observable | Estimate | Target | Discrepancy in reported SEs |
|---|---|---:|---:|---:|
| D3 TrLog | \(H_{\psi\psi}/H_{\phi\psi}\) | \(-0.50066\pm0.22548\) | 0 | −2.22 |
| D3 SmoothK0 | Same | \(-0.43981\pm0.19890\) | 0 | −2.21 |
| D4 TrLog | \(\gamma\) | \(1.12825\pm0.14613\) | 1 | +0.88 |
| D4 SmoothK0 | \(\gamma\) | \(1.24635\pm0.12992\) | 1 | +1.90 |
| D5 TrLog | \(\gamma\) | \(0.43847\pm0.02404\) | 0.5 | −2.56 |
| D5 SmoothK0 | \(\gamma\) | \(0.46128\pm0.02224\) | 0.5 | −1.74 |

These are descriptive standardized discrepancies. They are not independent Gaussian significance tests because the kernels share the same graph samples.

Additional issues:

- D3 \(H_{\psi\psi}\) itself is approximately 2.89 and 2.80 reported standard errors above zero for the respective kernels.
- The D3 TrLog effective stiffness is `-0.017757837973402794`. Its reference EH solution has zero clock response.
- D5 TrLog passes the validator despite exceeding 2.5 reported standard errors from its target, because the acceptance test uses `max(0.08, 2.5*SE)`.
- The D3 gate does not require a negative determinant or adequately constrain \(H_{\phi\phi}\).
- Only one main finite graph size and geometry is measured per dimension.
- The graph seed-level Hessians are absent from J. The reported jackknife uncertainties therefore cannot be independently reconstructed from the durable evidence.

Unlike Probe 53, the upstream Probe 52 JSON retains relevant per-seed values at U473 onward.

The data strongly support a nonzero negative mixed Hessian **after the chosen subtraction**. They do not demonstrate a converged EH Hessian across D3–D5.

**Remediation**

Save the paired per-seed Hessians and full covariance information. Predefine whether each gate tests consistency, precision or equivalence. Require adequately narrow intervals for equivalence, check the determinant and all relevant Hessian components, and measure finite-size, momentum and stencil dependence.

## M2 — Controls and finite-graph systematics

**References:** S719–790, 905–927, 1006–1066, 1889–1928, 2198–2219, J1201–1632, 1829–1840, O19–21.

### CoordFixed

The control genuinely produces positive \(H_{\phi\psi}\), positive determinant and approximately \(1/3\) response ratios.

However, it changes several variables simultaneously.

| Property | Main D4 graph | CoordFixed |
|---|---|---|
| \(N\) | 320 | 256 |
| \(L_z\) | 7 | 4.5 |
| Seeds | 16 | 8 |
| Proper-density mapping | Enabled | Disabled |
| Baseline subtraction | Applied | Omitted |
| \(q\) | 0.89760 | 1.39626 |

This comparison cannot isolate constant proper density as the cause of the observed differences.

### Broken transport, \(\xi=0\)

The actual graph result remains remarkably close to the nominal D4 ratio.

- TrLog \(\gamma=0.961340781534741\).
- SmoothK0 \(\gamma=0.9892223093002773\).

The matrix eliminates this control using the separate RK4 witness. It does not demonstrate that removal of spin transport destroys the graph's target scalar response.

There is no corresponding \(\xi=-1\) finite-graph ensemble. The negative-\(\xi\) number in stdout is a one-path transport result.

### \(q_2\) UV control

The reported reduction of \(M_{\rm ind}\) is genuine for the extracted estimator. The TrLog value changes from `0.031475364121004185` to `0.020916922290305225`.

However, the UV response also develops

- TrLog \(\gamma=1.5826390476979006\).
- SmoothK0 \(\gamma=2.157009595371095\).

The control establishes momentum dependence. Its interpretation as a particular UV form factor remains conditional. The low-momentum comparison uses 16 seeds while the higher momentum uses eight.

### Crystal \(4^4\)

The opposite-sign static shear coefficients are genuine for the tested scalar operator.

The test omits the Dirac and Wilson contributions, operates at zero momentum, and uses a componentwise minimum-image prescription even for off-diagonal shear. It is evidence of lattice anisotropy for this scalar experiment.

It cannot independently certify rotational invariance of the complete balanced disordered graph.

### Wilson and finite-size effects

For a kinetic operator \(K^\dagger=-K\) and Hermitian Wilson contribution \(W\),

\[
(K+W)^\dagger(K+W)
=-K^2+W^2+[W,K].
\]

The commutator survives on a generic disordered graph. The script retains this contribution through its operator products, which is algebraically appropriate.

The artifacts contain no isolation of its curvature contribution, Wilson-parameter scan, transverse-volume extrapolation or finite-difference amplitude convergence study. The open seams acknowledge the continuum limit generally, but the specific Wilson and finite-\(L_\perp\) systematics remain unquantified.

**Remediation**

Use paired control experiments holding the graph realization, box, momentum, normalization, estimator and number of seeds fixed. Include \(\xi=-1\) graph results, balanced crystal shear, Wilson sensitivity, transverse-volume scaling and finite-difference refinement.

## L1 — Coordinate-map quadrature error

**References:** S607–624, 1013–1017.

The continuum coordinate construction is mathematically appropriate for uniformly sampled proper volume in expectation.

I compared its numerical inverse with the independent Bessel-series cumulative integral,

\[
F(z)=z+\frac{2}{I_0(A)}
\sum_{n\ge1}\frac{I_n(A)\sin(nqz)}{nq},
\qquad A=\epsilon_\phi+d\epsilon_\psi.
\]

For a 101-point check with both amplitudes `0.04`, the approximate maximum inverse residuals were:

| Preparation | Maximum \(|F(z)-u|\) |
|---|---:|
| D3 \(q_1\) | \(5.47\times10^{-12}\) |
| D4 \(q_1\) | \(9.22\times10^{-12}\) |
| D5 \(q_1\) | \(6.05\times10^{-11}\) |
| D4 \(q_2\) | \(3.01\times10^{-5}\) |

The UV error is small in coordinate units, but it exceeds the precision implied by the function name. Seven Newton iterations cannot remove an error in the quadrature defining the residual.

The mapping also establishes uniform expected sampling density. Individual finite disordered realizations retain density fluctuations.

**Remediation**

Use a converged cumulative integral, split quadrature by period or use a controlled Bessel expansion. Save and validate the maximum inversion residual.

---

# 6. P53B.3 — Stationarity and live PDE audit

## 6.1 Stationarity solver

**References:** S1097–1139, 1428–1482, J1885–2458.

The \(2\times2\) modal inversion is algebraically correct.

I reconstructed both stationarity equations from the saved Hessians, modal potentials and densities for the cases actually using the inversion. The maximum absolute residual was

\[
2.168404344971009\times10^{-19}.
\]

The Rule 2 control is deliberately overridden. Its imposed \(V=0\) is consistent with the intended comparison.

The stationarity calculation has no inserted inverse-square force law.

## H3 — The calculation is a static-source/test-packet experiment

**References:** S12–14, 35–39, 1097–1139, 1142–1157, 1381–1512, 2221–2239, J1886–1961, 2038–2133, 2607–2641, O23–34.

The calculation actually performs the following sequence:

1. Prescribe a Gaussian-source Fourier envelope.
2. Set the spatial-stress source to zero.
3. Invert the selected Hessians.
4. Rescale the source separately for each case until \(|U(0)|=0.008\).
5. Evolve a trapped test packet or massless wave in the resulting stationary metric.

There is no live evolution of the first body, no injection of the evolving second body's stress-energy into the field equations, and no feedback of the evolved matter into the graph link equilibrium.

For the finite graphs, even the source consists of one cosine mode. It represents a periodic density contrast and does not resolve a localized three-dimensional mass.

Removing the zero mode is also a substantive preparation choice. The supplied periodic density has zero average, with the corresponding compensating background interpretation.

The normalization varies materially between cases. The first D4 Bloch source coefficient is `1.9087824153282802e-05`, while its finite-graph counterpart is `0.00022392962773773312`.

Matching the potential depth is useful for isolating metric-ratio behavior. It removes the opportunity to measure the absolute gravitational coupling at fixed source.

Finally, the EH-like Hessian is a saddle. Algebraic stationarity supplies no relaxation dynamics demonstrating that the microscopic links would settle there.

**Remediation**

Reclassify G5 as a stationary induced-metric test-packet and stripe-optics benchmark. For a genuine two-body backreaction gate, introduce independently normalized matter sources, both bodies' stress-energy, a consistent field or constraint update, reciprocal motion and a total-momentum or equivalent force-balance diagnostic.

## 6.2 Trapped-packet evolution

**References:** S1142–1238, J1932–1943, 2258–2287.

The discretization is internally sound for the stated reduced wave equation.

The operator

\[
\ddot\Psi=c\,\partial_z(c\,\partial_z\Psi)-N^2m_w^2\Psi
\]

is symmetric with weight \(1/c\). The face flux and energy expression are consistent with discrete summation by parts.

The coordinate acceleration of a stationary point particle in the assumed metric is correctly given by

\[
\ddot z=c^2U'.
\]

The packet result is compared with a charge-weighted initial acceleration. This is an appropriate short-time benchmark for a narrow, approximately nonrelativistic packet.

My independent position-only implementation reproduced all nine saved trapped-packet accelerations and the refined case. The largest absolute discrepancy in acceleration was approximately \(4.5\times10^{-14}\).

The charge and energy results also reproduced to floating-point accuracy. Among the nine base cases, the largest saved drifts were:

- \(Q\) — `6.023392028503118e-16`.
- \(E\) — `9.206565004474921e-08`.

The wrong-sign control genuinely reverses the packet motion.

This verifies propagation in the chosen fixed metric. It does not demonstrate equality between gravitational and inertial mass for arbitrary composite mouths.

## 6.3 Photon propagation and central delay

**References:** S1241–1378, 1490–1533, J1843–1884, 1944–1960, 2459–2546.

The two-dimensional operator

\[
\ddot\Phi=
c\left[\partial_x(c\partial_x\Phi)+
\partial_y(c\partial_y\Phi)\right]
\]

has the claimed weighted symmetry and the intended leading eikonal dispersion.

I independently transformed the propagation direction into Fourier modes and used the resulting transverse recurrence to verify the saved photon endpoints, flat references, all three central-delay cases and the refined run.

The largest observed absolute discrepancy in longitudinal travel was approximately \(1.16\times10^{-14}\). The maximum discrepancy in reconstructed photon energy drift was below \(7\times10^{-16}\).

The saved wave results are credible numerical solutions of this specified optical model.

### Optical measurements

| Case | Saved bend relative to clock-only WKB | Full weak-field WKB ratio from saved modes |
|---|---:|---:|
| Rule 1 Bloch D4 | 1.96133 | 1.97895 |
| Rule 1 RGG D4 | 2.09946 approximately | 2.12825 |
| Rule 1 Bloch D5 | 1.4846 approximately | 1.49673 |
| Rule 1 RGG D5 | 1.4224 approximately | 1.43847 |
| Rule 2 D4 | 0.99281 | 1 |

The results are consistent with the leading weak-field behavior at roughly percent-level accuracy for the specified beam.

The central, flat-reference-subtracted delay factors are reproduced:

- D4 Rule 1 — `1.9821179011962744`.
- D5 Rule 1 — `1.5005995649125854`.
- D4 Rule 2 — `1.0073777560330035`.

These are controlled measurements of longitudinal displacement in a stationary refractive stripe.

## M3 — Initialization and observable interpretation

**References:** S1177–1192, 1248–1259, 1289–1317, 1354–1377, 1490–1533, J1843–1884, 1944–1959, 2512–2546.

### Trapped packet

The velocity initialization

\[
\dot\Psi=-iNm_w\Psi
\]

is a local-rest-frequency approximation. A positive-frequency projection for the spatially varying wave operator requires its operator square root.

The assertion of an exact positive-frequency packet at S1190 is too strong.

### Photon packet

For a constant-coefficient Verlet eigenmode with discrete phase \(\theta=\omega_{\rm V}\Delta t\), the synchronized initial velocity required for a pure forward branch is

\[
\pi_0=-i\frac{\sin\theta}{\Delta t}\Phi_0.
\]

The code instead uses

\[
\pi_0=-i\frac{\theta}{\Delta t}\Phi_0.
\]

For the flat 384-grid carrier, the ratio of those velocity magnitudes is approximately `1.006744645740619`. This creates a small backward component even in flat space.

The variable-coefficient initialization additionally uses a single impact-point speed across the beam.

### Physical observable

The optical PDE has the intended leading characteristic cone. It is a scalar model with a specified measure. It does not derive the full covariant Maxwell dynamics from the graph.

The stripe is homogeneous along the flight direction. Accordingly:

- The bend observable is finite-time transverse displacement.
- The delay observable is a fixed-time longitudinal displacement relative to a numerical flat reference.
- Neither is an asymptotic scattering angle or a conventional radial-source Shapiro travel-time integral.

For multiple modes, \(\gamma_{\rm bend}\) is also effectively gradient-weighted. It generally differs from \(V(0)/U(0)\), as the saved D4 data demonstrate.

**Remediation**

Use the exact discretized forward projection when claiming branch purity. Otherwise characterize the initialization as approximate and bound its reflected energy. Name the optical observables explicitly as stripe displacement and central propagation-delay measurements.

### Refinement

The reported differences are reproducible:

| Diagnostic | Saved change |
|---|---:|
| Trapped-packet acceleration ratio | 0.00015425055664985976 |
| Photon bend ratio | 0.0059465106039851 |
| Relative longitudinal displacement difference | 0.012058643198804748 |

The last quantity is the **off-axis** D4 displacement refinement. It does not refine the central \(y=0\) delay used in the principal Shapiro gate.

Two resolutions are useful sensitivity evidence. They do not establish a convergence order or a continuum extrapolation.

## M1 — Hybrid ceiling and mechanism eliminations

**References:** S362–394, 1462–1468, 1535–1561, 2241–2289, J2547–2600, 2607–2679.

The hybrid curve is correctly evaluated from its prescribed formulas:

\[
N=\frac{1-f}{1+f},\qquad
a=\frac1{(1+f)^2},\qquad
v_{\rm BI}=\sqrt{1-f^2}.
\]

At \(f=0.98\), the saved clock and twist speed are

\[
N=0.01010101010101011,\qquad
v_{\rm BI}=0.1989974874213242.
\]

All five saved points satisfy the stated formulas.

However,

\[
c_{\rm loc}=\frac{Na}{Na}=1
\]

is an identity imposed by the construction. The weak slope is likewise determined by the chosen Schwarzschild functions.

No microscopic bond-loading equation is solved to obtain either curve. There is no demonstrated common load dynamics linking the prescribed gravitational and Born–Infeld quantities.

The JSON epistemic tier correctly labels G6 `prescribed_strong_field_ceiling_benchmark`. The matrix note claiming that Rule 2B *supplies* the UV bond ceiling exceeds that evidence.

The same inflation affects the broad Rule 2A/B and Rule 3 eliminations discussed in T4 and T5.

**Remediation**

Keep G6 as a prescribed compatibility benchmark, with a separate status from dynamically derived gates. Narrow the elimination verdicts to the exact tested constitutive laws. Require an independently specified material loading law and resulting nonlinear solution before assigning a physical ceiling to Rule 2B.

---

# 7. P53C — Provenance and adversarial validation

## 7.1 Saved artifact integrity

**References:** S64–73, 116–146, 178–205, J3–22, 2737–2740, U1–13, 455–468, 1031–1037, O48–50.

All independently checked hashes match.

| Artifact | Verified SHA-256 |
|---|---|
| Probe 53 script | `5263d8e0a30a61292301e38f5a3ff205ec0422cba7039ff3307b606a0b6ea528` |
| Probe 53 JSON file | `579c6291b604f66c1128bada915711b4f12c291bb0c9b4cc4c4074a0bf3e816a` |
| Probe 53 payload | `f80f7f902e66cb54aeed5f87f2f67951a766e015ef7957e7849d26ca62ac1130` |
| Probe 53 stdout | `7c636937fed6862d7e4435fcc6238680f50c8225e3270b528b82b7181f00fef8` |
| Probe 52 JSON file | `c1a8947e2a4ca58dfcb27efbf182242e03a0bdbe5d928fa003cf651e3f2b7364` |
| Probe 52 payload | `9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa` |

I independently reconstructed the upstream payload hash by excluding its payload digest, runtime fields and worker count.

The copied upstream RGG measurements also agree exactly:

- `M_plus_mean = 0.013955134294380604`.
- `M_cross_mean = 0.013752620902561173`.

`validate_envelope` accepts the original saved JSON with no errors. Regenerated stdout matches the saved stdout byte for byte.

**There is no evidence of an original artifact mismatch.** The validator findings below concern what additional contradictory artifacts it would certify.

## 7.2 Adversarial mutation results

All semantic mutations below were applied to independent copies in memory. Where applicable, I recomputed the payload SHA-256 before validation.

### Correctly rejected

| Mutation | Result |
|---|---|
| Directly promote a control verdict in saved P53C | Rejected |
| Directly change a failed control gate to `True` | Rejected |
| Alter the pinned Probe 52 file digest | Rejected |
| Alter the live script hash | Rejected |
| Alter a saved modal \(U_m\) without corresponding Hessian changes | Rejected |
| Remove a required PDE control | Rejected |
| Insert NaN or infinity | Rejected |
| Insert a 55-level nested structure | Rejected |
| Supply `True` as a checked numeric acceleration | Rejected |
| Supply `True` as top-level runtime | Rejected |
| Add `ignore::RuntimeWarning` to warning options | Rejected |
| Change evidence without recomputing its digest | Rejected |

Several important defenses work as intended.

### Incorrectly accepted

| Mutation | Certification result |
|---|---|
| Replace upstream copied \(M_+\) with `-987` | **Accepted** |
| Set the D4 T1 dimension to `passed=False`, \(H_{\phi\phi}=-99\), \(\gamma=0\) | **Accepted** |
| Replace T6's gamma formula with `"0"` | **Accepted** |
| Claim an impossible Bloch box, dimension, cutoff and mode | **Accepted** |
| Set the saved D4 Dirac-only gamma to 1 | **Accepted** |
| Replace the entire \(\xi=0\) graph control with the main graph | **Accepted** |
| Set the disordered crystal-comparison shear mean to `-1000` | **Accepted** |
| Construct positive-determinant D3 responses under both regulators | **Accepted** |
| Change the UV control into a same-momentum comparison with coherent rescaling | **Accepted** |
| Change source density, source width, box length and modal gamma fields | **Accepted** |
| Reverse the passing D4 acceleration and its predictor while retaining the attractive flag | **Accepted** |
| Reverse measured photon displacement and its reference simultaneously | **Accepted** |
| Replace refined outputs with coarse outputs and set differences to zero | **Accepted** |
| Set energy and charge drifts to `-1000` | **Accepted** |
| Replace the final hybrid point with negative clock and impossible twist speed | **Accepted** |
| Replace all open seams with claims that the questions are solved | **Accepted** |
| Replace saved matrix Boolean values with equal-valued integers | **Accepted** |
| Supply malformed `error` warning-option entries | **Accepted** |
| Remove `p53a_runtime_s`, which stdout requires | **Accepted** |

Those results are sufficient to reject the advertised fail-closed behavior.

## C2 — Physically decoupled PDE measurements receive certification

**References:** S1961–2051, 2053–2109, 2111–2155, 2221–2244, 2394–2401.

The validator genuinely recomputes the expected modal potentials from the saved Hessians. That is a valuable safeguard.

Its verification stops before independently connecting the resulting potentials to the claimed measurements.

I performed the following stronger mutation:

1. Multiplied the D4 \(L=16\) Hessian entries and corresponding stiffness coefficients by 100 for the balanced and component species, preserving species additivity and ratios.
2. Updated the duplicate Bloch records.
3. Reconstructed the corresponding balanced, single-species and Rule 2 modal potentials.
4. Left the original trapped-packet and photon measurements unchanged.
5. Recomputed the payload hash.

The first balanced D4 mode changed from

\[
U_1=0.006794118375651232
\]

to

\[
U_1=0.0004266915826861037.
\]

Both `derive_p53c_matrix` and `validate_envelope` still returned successful certification.

A second adversarial example changed the passing D4 packet to positive acceleration and positive displacement, while preserving its old `attractive_toward_mass1=True` flag and acceleration ratio. That also passed.

A third replaced both refined calculations with the coarse output objects. All reported refinement differences were set to zero. That passed too.

**These are material false positives on the central physics gate.**

**Remediation**

Reconstruct the following directly from the modal inputs:

- Source coefficients, box length and all modal identities.
- Initial packet weighting and predicted acceleration.
- WKB gradient and delay denominators.
- Attraction flags from the numerical endpoints and acceleration.
- Grid dimensions, distinct refinement preparations, and refined-to-flat reference differences.

For strong assurance, independently replay the relatively inexpensive PDE layer from the saved modal inputs and compare its observables. Bind intermediate measurements to an independently trusted production record if replay is intentionally omitted.

## H5 — Important symbolic and graph evidence is trusted without sufficient verification

**References:** S1606–1662, 1670–1748, 1766–1848, 1850–1928, 2169–2244.

### Symbolic evidence

T1 validation ignores each dimension's own `passed` flag, Hessian expressions and `gamma_exact`. T6 validation largely trusts its top-level pass flag.

The T2 producer requires error below \(10^{-13}\). Its validator accepts values below \(10^{-12}\), including negative errors.

### Continuum evidence

The validator does not fully bind the Bloch rows to their claimed \(D,d,L,M,q,k_{\max}\), mode or regulator parameters.

It checks balanced ratios and species additivity, but does not independently enforce all single-species ratios, effective stiffness or induced-mass identities.

### Finite-graph evidence

The mixed-Hessian significance and ratio windows are insufficient to establish the claimed saddle.

I changed the D3 \(H_{\phi\phi}\) values while coherently updating the necessary saved component means, ratios and effective stiffness.

The resulting determinants were:

| Kernel | Mutated determinant |
|---|---:|
| TrLog | \(+0.00037114679441999825\) |
| SmoothK0 | \(+0.00005550158587296826\) |

Both are positive. Both still passed the gate described as a cross-linked saddle.

The validator also certified a copy of the main graph inserted as the \(\xi=0\) result and a UV comparison at the same momentum.

### Matrix semantics

The control rows at S2273–2314 are mostly assigned fixed adverse verdicts once the global evidence predicate passes.

In addition, S2321–2326 defines `run_valid` using the requirement that the preferred mechanism pass and all controls be eliminated.

A scientifically valid run that falsifies the preferred mechanism should remain a valid experiment with an adverse physical result. Conflating those concepts makes the matrix unsuitable as a general adjudicator.

**Remediation**

Validate every load-bearing identity from primitive evidence. Check the actual saddle determinant, dimensional and grid parameters, regulator parameters, control separation and source-derived quantities. Retain per-seed outputs. Separate execution validity, evidence validity and physical verdicts so an unexpected result can be reported faithfully.

## M4 — Type safety and fail-closed robustness

**References:** S79–113, 208–227, 1631–1647, 1851–1856, 2343–2401.

The preliminary depth, nonfinite-value and Boolean-number checks are useful. They do not provide a total validation function over malformed JSON-compatible inputs.

Observed uncaught exceptions included:

| Mutation | Outcome |
|---|---|
| Replace the T1 object with an empty list | `AttributeError` |
| Replace the main D4 graph object with `None` | `AttributeError` |
| Set runtime to \(2^{1024}-1\) | `OverflowError` |

The integer passes the preliminary 1024-bit check and then overflows conversion to float.

Python equality also makes `True == 1` and `False == 0`. Consequently, comparing the complete saved and re-derived matrix dictionaries does not enforce exact Boolean types.

The warning-options checker rejects straightforward suppression entries, but accepts malformed options including `["error", "error::::::"]`. The version checker accepts certain malformed strings with trailing newline characters.

**Remediation**

Implement strict recursive schemas, exact type comparisons, safe numeric conversion, valid warning-option grammar and full-string version matching. Ensure both public validation entry points return deterministic invalid results for every malformed supported input.

Validate nonnegativity of all error and drift magnitudes before testing upper bounds.

## L2 — Provenance coverage

**References:** S127–146, 178–205, 2367–2405, 2539–2567.

The saved payload digest covers stripped `results`. It excludes provenance and removes runtime-named fields recursively.

The live-script comparison is skipped when the script does not exist. `format_stdout` explicitly disables live-script verification.

The saved upstream digest strings are checked during validation, but copied numerical measurements are not compared with the actual pinned upstream file by `validate_envelope`.

The original pinned file hash is valid. The remaining issue is validation coverage when the artifact is transferred, mutated or independently inspected.

**Remediation**

Define a canonical scientific-input and provenance digest with explicitly enumerated exclusions. Require live-script existence when requested, validate upstream numerical references against the pin, and use the same validation status for the envelope and stdout. An independently trusted manifest is needed if adversarial rehashing itself must be detectable.

---

# 8. Revised showdown assessment

**References:** S2246–2339, J2604–2734, O37–49.

| Gate | Saved classification | Independent audit assessment |
|---|---|---|
| **G1** | Derived continuum Bloch response | **Scoped clear** for the regulated single-mode scaling experiment |
| **G2** | Derived finite-graph emergence | **Not clear** due to transport orientation, subtraction and statistical limitations |
| **G3** | Derived balance and density controls | **Partially supported** for the tested preparations, with confounded density attribution |
| **G4** | Derived frame and isotropy checks | **Not clear** because the transporter witness does not establish assembled graph covariance |
| **G5** | Derived live backreaction PDE | **Scoped clear** for fixed-metric propagation, **not clear** for self-consistent two-body gravity |
| **G6** | Prescribed ceiling benchmark | **Clear as prescribed arithmetic only** |

### Mechanism-level conclusions

| Candidate | Defensible conclusion |
|---|---|
| Rule 1 | Promising regulated continuum mechanism. Finite microscopic emergence remains unresolved. |
| Rule 1 + Rule 2B | Compatible with a prescribed nonlinear ceiling. Microscopic coupling and saturation remain unproved. |
| Rule 2A | The imposed wait-only control yields approximately one-times optical response. |
| Rule 2B | The particular zero-spatial-stress directional law gives zero spatial response under its assumptions. |
| Rule 3 | A purely isotropic scalar shift lacks the tested linear spin-2 coupling. Broader elimination remains open. |
| CoordFixed | The specific alternative preparation fails the target scalar response. Causal attribution requires a matched control. |
| Single species | The tested uncancelled continuum species fail the target ratios. |
| Broken spin connection | The graph covariance claim remains unresolved pending C1. |
| Rigid crystal | The tested scalar static shear response is anisotropic. |

---

# 9. Open physical limitations and recommended disposition

The four open seams are genuinely present in the saved JSON at J2595–2599 and in the producing code at S1585–1590.

- Track 2 M-G2 and the origin of the bulk curvature scale.
- Real-time Lorentzian graph updating and continuum convergence.
- M-G3 material susceptibility, screening and electromagnetic confinement.
- E06-2 live \(4+1\)-dimensional two-body free fall and hover.

Those qualifications are appropriate. Additional unresolved issues within Track 1 itself include the spin-link orientation, physical subtraction prescription, Wilson sensitivity, graph-size dependence, full momentum response and dynamical origin of the stationary saddle.

### Recommended remediation order

1. **Correct the graph transport convention and establish local frame covariance.**
2. **Establish the physical subtraction and Fourier normalization independently.**
3. Recompute matched momentum, finite-size, Wilson and density controls with durable per-seed evidence.
4. Separate fixed-metric propagation from genuine live two-body backreaction.
5. Repair the evidence validator and rerun the adversarial mutation suite before accepting any replacement matrix.

### Relevance to Newtonian free fall

Probe 53 supplies a potentially useful independent input for the gravity program. The regulated continuum calculation exhibits a cross-linked response approaching the desired dimensional ratios, and the resulting assumed metric drives the expected short-time test-packet acceleration.

The calculation does not yet derive the gravitational coupling, reciprocal motion or universal free fall of two draining mouths. The finite D5 sign reversal under baseline subtraction is particularly important to resolve before using the result as microscopic evidence for attraction.

---

## Final audit disposition

**NOT CLEAR — 2C / 5H / 4M / 2L.**

Retain the continuum spectral scaling evidence and the verified fixed-metric PDE measurements with their stated preparation limits. Suspend the finite-graph emergence certification, the claimed live self-consistent two-body result, and the overall Track 1 pass until the critical and high-severity findings are resolved.

The original artifacts remain intact. No repository changes or commits were made.