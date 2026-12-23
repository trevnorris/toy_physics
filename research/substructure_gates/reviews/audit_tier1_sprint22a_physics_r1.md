# S22A — Independent physics-only blind audit

**Verdict: revisions required.** The compact-rotor certificate and Dual-London propagator survive the audit. The most consequential problems concern the cube excitation spectrum, the interpretation of tension lower bounds, and the classification of unstable or unconverged wall solutions.

I inspected exclusively the three authorized files. This is an independent analytical audit of the equations and saved numerical evidence. I did not rerun the eigensolvers or modify any files.

References below use **PY** for the S22A script, **JSON** for its results, and **REF** for the permitted S21A reference.

## Findings summary

| Severity | Count | Principal issues |
|---|---:|---|
| CRITICAL | 0 | |
| HIGH | 4 | Inconsistent excitation spectrum, tension-bound interpretation, unproved positivity, unconverged collapse |
| MEDIUM | 7 | Grid convergence, defect necessity, global threshold, wetting, registry stability, comparator scope, trajectory normalization |
| LOW | 4 | Rounding, precision, smoothness, numerical terminology |

## G1 — Compact U(1), Wilson bounds and dressing

### Verified

- **Four-moment certificate.** PY 162–203 correctly constructs \(M=CZ^{-1}C^T\). The uniform moments give the two-node Jacobi matrix with \(a=9,\ c=7,\ d=62/7,\ g=509/7\). Applying Gauss quadrature to the spectral measure weighted by \(\lambda\), with integrand \(\lambda^{-1/2}\), gives a lower bound because its fourth derivative is positive. The resulting value is \(1.904800256236771\ldots\), consistent with the downward-rounded certificate.
- **Rotor certificate.** PY 206–236 uses the numerical eigenvalue solely to propose a rational threshold. The omitted tails satisfy \(H_{\rm tail}-t\ge100l-t\), since the cosine potential is positive semidefinite. The boundary Schur loss \(v^2/[4(100l-t)]\) is conservative. Positive rational LDL pivots establish the lower bound. There is no variational direction reversal.
- **Core trial.** PY 240–246 gives approximately \(4.0000602143<4.001\). The Poisson correction is consistent with a divergence-free discrete Gaussian, resolving the lattice along the primitive plaquette direction. The exponential truncations have the correct signs.
- **Wilson terms.** PY 285–311 has the correct endpoint-gain signs and variance correction. The latter follows from bounding the square-root remainder using \(\|H_W\|\le d+4\), with normalized second moment \(d^2+4\) and variance floor \(8d^2+6\). The endpoint gains increase the chord lower bound, as required.
- **Dressing and scaling.** PY 354–402 and REF 480–505 correctly distinguish the transverse Gaussian link average from the photon velocity. JSON 150–183 gives \(t_C/c_\gamma=1.0752431384421004\) and \(a_{\min}=0.22345009451065323\). The off-site-only prescription gives \(M_0=0.6891506615745726\) at \(a=0.125\). The undressed Wilson sea has a midpoint chord per site of order \(a\), hence physical density of order \(a^{-3}\) in four spatial dimensions.

### HIGH — The coarea proof silently clips an uncertified potential

**PY 292–329, 344–352, 439–445; JSON 86–119.**

Both coarea calculations replace a possibly negative certified bound with zero.

\[
V_{\rm true}\ge V_{\rm lb}
\quad\not\Rightarrow\quad
V_{\rm true}\ge\max(0,V_{\rm lb}).
\]

The dielectric Hamiltonian contains \(1/Z\), so the ordinary concavity theorem for affine Hamiltonians does not automatically establish nonnegative chord energy.

This matters for both \(0.823620\) and \(1.045452\). The rational arithmetic can be correct while the integrated lower-bound argument remains conditional.

**Required revision:** establish nonnegativity of the relevant total local potential, or explicitly formulate the conclusion as a dichotomy between bulk instability and a tension obstruction for stable endpoints. A gradient floor alone is insufficient.

### MEDIUM — Several analytical premises are absent from the claimed exact certificate

**PY 239–246, 285–303, 332–352.**

The scalar inequalities are consistent with the intended derivation, including the asymptotic rotor inequality

\[
e_{\rm rotor}\ge \frac h2-\frac{h^2}{8\beta Z},
\]

obtained by completing the square with \(\sin\theta\) and retaining the positive quadratic remainder in \(1-\cos\theta\).

However, the supplied files do not establish the underlying gauge-invariant Gaussian trial, Slater rotation and electric derivative cost, or the uniform-in-\(\beta\) Gaussian estimate. The Boolean certificates check the resulting constants. They cannot independently certify those operator inequalities.

The exclusions should include their analytical hypotheses and derivations, particularly the electric cost of the gauge-dependent Slater state.

### LOW — One lower bound is rounded upward in the conclusion

**PY 444; JSON 119, 269.**

The certified result is \(T\ge1.045452\). Writing \(T\ge1.0455\) strengthens it without justification. Use \(T\ge1.0454\) or retain all six digits.

**Rounding audit:** the remaining explicit rational directions are sound. This includes the square-root numerator and denominator, reflected tanh intervals, upper dielectric weights for the kinetic estimate, lower magnetic weights, endpoint subtraction, upper Wilson square root, \(22/7\) denominator, downward coarea square roots, and upward \(bt_f\) ceiling.

---

## G2 — Compact-angle quantum cube

### Verified

**PY 454–550, 616–636; JSON 272–350, 452–483.**

The isolated cube has \(12-8+1=5\) gauge-invariant angular degrees of freedom. Five outward faces give a valid integral cycle basis. The full face Gram spectrum is \((0,4,4,4,6,6)\), and the five-coordinate kinetic metric is correctly \(C_5C_5^T\).

The reconstructed sixth face enforces compact Bianchi closure. On the odd grids, the branch boundaries are avoided and \(n_c\in\{-2,-1,0,1,2\}\). The Fourier multiplier is real and invariant under simultaneous momentum reversal, making the kinetic operator Hermitian. The diagonal potential is also Hermitian.

The Hellmann–Feynman discrepancy \(4.033804221204029\times10^{-7}\) is consistent with the stated centered finite difference.

### HIGH — A reported first excitation violates a variational bound

**PY 521–546; JSON 351–368.**

This is a demonstrable spectral inconsistency.

At \(N=9,\ u_4=2,\ \rho=-6\), the reported first excited energy is

\[
E_1(-6)=4.512030505674897.
\]

The reported value at \(-5.75\) is \(5.089051881439997\).

For \(|n_c|=2\), the principal face angles satisfy \(|\sum_p\phi_p|=4\pi\). Using \(1-\cos x\ge2x^2/\pi^2\) and Cauchy–Schwarz gives \(V_M\ge1.6(16/3)\). Consequently,

\[
H(-6)\ge-4+\left(12+\frac{25.6}{3}\right)P_2,
\qquad n_c^2\le1+3P_2,
\]

where \(P_2\) projects onto double occupancy.

Applying the min–max principle to the two-dimensional low-energy trial subspace at \(-6\) gives

\[
E_1(-5.75)\le5.072940710833477.
\]

**The saved value exceeds this upper bound.** Its reported gap \(0.46153438507003397\) cannot be the true lowest gap of the specified finite-grid Hamiltonian.

A plausible explanation is loss of the opposite charge-conjugation parity sector when using the previous ground state as the next Lanczos starting vector. The Hamiltonian preserves \(\phi\mapsto-\phi\).

The ground-state measurements remain useful, but the excitation spectrum and avoided-crossing interpretation require independent parity-resolved verification.

### HIGH — The Trigger conclusions contradict the saved lower bounds

**PY 47–51, 639–680, 710–735; JSON 484–556, 568.**

| Detuning \(\lambda\) | One-cube floor | Four-independent-cube floor |
|---:|---:|---:|
| 4.00 | 0.809851 | 1.464702 |
| 1.50 | 0.638482 | 1.073572 |
| 0.85 | 0.514600 | 0.762346 |
| 0.40 | 0.428263 | 0.505526 |

The opening claim that \(\lambda=0.85\) clears the cap is false under four-cube scaling. The broad-window floors exceed \(0.738\) by factors of approximately **1.10 and 1.98**, contradicting the advertised 3–8 factors.

More fundamentally, a lower bound below the cap cannot establish feasibility. The \(\lambda=0.40\) calculation leaves the tension question open. Establishing clearance requires an upper trial or a relaxed solution.

The piecewise-linear interpolation itself has the correct concavity direction for exact ground energies of the fixed-grid affine Hamiltonian.

### MEDIUM — The continuum-angle convergence claim is too strong

**PY 508–519, 608–636, 696–701; JSON 452–477.**

The integer-charge potential is discontinuous across principal-angle branch surfaces. FFT collocation therefore has aliasing and generally algebraic convergence. It does not furnish a variational enclosure of the continuum-angle spectrum.

At \(\rho=-5.3\), the \(N=9\rightarrow11\) change in \(\langle n_c^2\rangle\) is \(0.014141247129372925\). Only two stabilized points receive the \(N=11\) check. The detuning envelopes and unstabilized control lack corresponding convergence estimates.

The \(\lambda=0.85\) four-cube exclusion has only a \(0.024346\) margin. Its continuum robustness remains unverified.

### MEDIUM — Quartic necessity and direct collapse are overstated

**PY 41–46, 608–614, 728–735; JSON 287–332, 350–450.**

The moments provide excellent occupancy diagnostics through

\[
P_2=\frac{\langle n_c^4\rangle-\langle n_c^2\rangle}{12}.
\]

At \(\rho=-4,\ u_4=0,\ N=7\), this gives \(P_2\simeq0.90285\). At \(\rho=-6,\ u_4=2,\ N=9\), it gives \(P_2\simeq2.43\times10^{-6}\).

These support strong double occupancy and its suppression at the sampled parameters. They do not exclude an intervening singly occupied region between \(-4\) and \(-3\), establish that a quartic interaction is uniquely mandatory, or establish a thermodynamic defect phase. Any finite quartic also eventually loses to sufficiently negative \(\rho\).

Four independent cubes per site remain a comparator. A periodic four-dimensional lattice shares plaquettes among cubes and imposes magnetic-current closure. Its energy cannot be inferred by multiplying the isolated-cube Hamiltonian by four.

---

## G3 — Dual-London tensor pole and Trigger

### Verified

**PY 744–855; JSON 570–760.**

- The electric Higgs matching equation gives \(k=0.31308830850090713\) at \(H=8,\ M_E=1\).
- The finite-interval Green functions have the correct weighted Wronskian and exterior admittances for the stated dual channels. The massless-core limit gives \(1/(H+2/m_e)=0.1\).
- The tiny-core control correctly reaches \(7.999459649410401\times10^{-6}\) at \(p=10^{-5}\) and zero at \(p=0\). The order of the massless and zero-momentum limits matters.
- The uniform-medium coincident-point identity is correct. The saved maximum discrepancy is \(5.551115123125783\times10^{-17}\).
- The smooth transfer equations yield \(Y'= (m^2+p^2)Y^2-1\). At zero momentum, the integrated normalized profile identity follows from \(F'=-A\). The three-depth residue approaches \(R\mathbf1\mathbf1^T\), with nonzero eigenvalue \(3R\).
- The six-band exterior coefficient has the correct negative mass-activation derivative. The high- and low-\(t_f\) spinodals are \(0.35184098391664714\) and \(0.16448794788315418\), with respective L12–L20 differences \(2.8389941542084074\times10^{-6}\) and \(5.903095485371157\times10^{-6}\).

### MEDIUM — The Trigger floor requires a specified topological trajectory

**PY 564–603, 849–855.**

The hinge expression correctly represents a localized concavity jump. The additional \(\sqrt{B^2+(2t_f)^2}\) floor requires both conversion fields to complete their respective kink transitions. Reaching \(s_{\max}=0.8\) alone does not imply that topological boundary condition.

The jump limits are valid for the intended two-kink preparation with the stated gradient and bare-potential floors. They should be qualified accordingly, including where reused in G2.

### LOW — Precision of the jump and rank-one claims

**PY 58–62, 865–878; JSON 687–691, 751–755.**

The half-activation roots are \(1.7211125091614683\) and \(1.1566437055282335\). Report \(1.7211\) and \(1.1566\) to four decimal places.

The \(3\times10^{-12}\) residue statement holds entrywise. The second eigenvalue is approximately \(4\times10^{-12}\). Exact rank one applies to the limiting residue.

---

## G4 — Bulk stability and relaxed mobile wall

### Verified

**PY 973–1058, 1071–1107; REF 92–96; JSON 879–882, 965–1072.**

The activation law gives

\[
r'= -8m_e^2(1-2s)^3,\qquad
r''=48m_e^2(1-2s)^2.
\]

The conversion, Relay, vacuum Hessian, mixed derivatives, gradient factors, and mass weighting are consistent. The saved directional finite-difference errors are \(2.016021898032516\times10^{-12}\) and \(4.3845952529804606\times10^{-10}\).

The finest site-centered results support the following diagnostic predictions.

| Quantity | \(m_e=0.25\) | \(m_e=0.30\) |
|---|---:|---:|
| Unloaded tension | 0.420511 | 0.379886 |
| \(K/K_D\) | 1.007207 | 1.000522 |
| \(\omega_b\) | 0.044850 | 0.047045 |
| \(\sqrt{4K_D/T}\) | 0.044565 | 0.046887 |
| \(Z_b\) | 9.557488 | 10.583888 |
| \(\chi\) share | 0.999179 | 0.998937 |
| Photon core share | 44.55% | 46.27% |
| \(A(u_c+4)\) | 0.494456 | 0.479683 |

The photon calculation genuinely uses the relaxed occupation profile. The susceptibility and breathing-frequency normalizations are consistent with the stated inertial model.

### HIGH — The MUST-FAIL wall is unconverged

**PY 1063–1080, 1183; JSON 1100–1125.**

At \(m_e=0.50\), the saved gradient norm is **0.05072832542287959**, against a stationarity target of \(10^{-12}\).

The negative bulk curvature independently establishes exterior instability. The final Newton iterate cannot supply an equilibrium wall tension, fluctuation spectrum, breathing residue, susceptibility, or relaxed-wall photon measurement.

The MUST-FAIL conclusion survives as a bulk spinodal failure. The claimed relaxed collapse and associated observables require withdrawal or a converged replacement.

### MEDIUM — Global threshold precision exceeds the minimization evidence

**PY 65–67, 925–956; JSON 775–825.**

The reported \(0.3306051801584019\) is the root of a minimum over 801 fixed one-field samples. The two-field scan checks six masses on a \(101^2\) grid.

The evidence supports a competing minimum near \(0.3306\), preceding the local spinodal. It does not certify the quoted continuous two-field threshold to five decimals.

The reported occupations \(0.0544967\) and \(0.0778360\) belong to \(m_e=0.34\) and \(0.35184\). The onset occupation is not recorded.

### MEDIUM — Wetting has not been established

**PY 1140–1141, 1182; JSON 1073–1098.**

At \(m_e=0.33\), the stationary solution has \(\omega_0^2=-0.00016859705761134886\). It is a saddle at the reported pitch.

The increased width and softer third mode are suggestive. Neither identifies an intervening bulk-phase film or demonstrates wetting. Establishing this interpretation requires the actual profile, competing-phase occupation and thickness, and stable-branch convergence toward coexistence.

### MEDIUM — Registry splitting is not a measured Peierls barrier

**PY 1063–1073, 1129–1159; JSON 826–831, 938–1018.**

The site–bond energy differences decrease convincingly:

\[
2.54265\times10^{-7}
\rightarrow1.85946\times10^{-8}
\rightarrow1.08167\times10^{-9}.
\]

However, the bond solutions at \(a=0.125\) and \(0.0625\) have negative lowest squared frequencies of \(-3.72183\times10^{-5}\) and \(-1.10007\times10^{-5}\). At the coarsest pitch both registries have positive lowest eigenvalues.

Therefore the difference is a registry energy splitting. Establishing the full Peierls barrier requires identifying the connecting translation saddle or following a constrained displacement path. Zero negative modes is supported for the two finest **site-centered** stable examples.

### MEDIUM — Six-band limitations need stronger qualification

**PY 905–923, 973–994, 1082–1107, 1194–1202.**

The existing diagnostic-comparator disclaimer is appropriate but incomplete.

The zero-point energy is a local homogeneous six-band prescription at fixed ultraviolet normalization. It omits spatially nonlocal determinant contributions, gradient renormalization, and frequency-dependent vacuum response. Maintaining six oscillator bands into the massless region also assumes a continuation of the extra massive-tensor degrees of freedom.

The photon response is subsequently evaluated in the prescribed mass law. It does not independently establish microscopic agreement between that law and the vacuum-energy prescription.

Consequently, the stable examples establish compatibility **within the specified local comparator**. They cannot establish the physical interacting dual-Higgs stability window.

### LOW — Exact \(C^3\) and spline accuracy claims

**PY 76, 905–923, 980–994; JSON 774.**

The analytical activation energy is \(C^3\) across \(s=1/2\), with a generally discontinuous fourth derivative. The cubic spline is globally \(C^2\) at its internal knots.

The reported spline error \(4.537481501643015\times10^{-13}\) is a single-point energy/first-derivative comparison. It does not establish the claimed global \(10^{-14}\) accuracy or bound the second derivative.

### LOW — “Exact” numerical terminology

**PY 38–40, 585–586, 616–620, 639–641.**

The cube coordinate reduction and the concavity interpolation theorem are exact. FFT collocation, Lanczos eigenvalues, centered differences and adaptive quadrature remain numerical approximations. The saved Hellmann–Feynman check is a successful numerical consistency test.

## Overall assessment

The strongest surviving results are the rational rotor construction, the conditional Wilson dressing obstruction, strong quartic suppression of double occupancy at the measured points, the false-photon control, and the two stable site-centered wall examples within the six-band comparator.

The priority corrections are the demonstrably inconsistent cube excitation gap, the Trigger clearance claims, the positivity premise in the coarea proof, and the interpretation of the unconverged \(m_e=0.50\) run.

**VERDICT: REVISIONS REQUIRED**