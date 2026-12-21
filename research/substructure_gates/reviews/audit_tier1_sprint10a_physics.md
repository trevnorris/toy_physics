# S10A — Blind physics and mathematics audit

**Gate 1 passes as a ground-state exclusion theorem. Gate 2 contains a false energy-shift claim and overstates what its variational comparisons establish.** The underlying dimer calculation and harmonic integral check out.

I inspected all four specified files read-only. The guarded run completed successfully. The working tree is based on `c0ffa54b9`, with the S10A script and result uncommitted.

## 1. Gate 1 — Exact many-body certificate

**Verified analytically**, independently of the sampled grid.

- **Rotor uncertainty.** For a canonical angle and momentum, writing \(c=\langle\cos\phi\rangle\), Robertson's inequality gives
  \[
  a\langle P^2\rangle+B(1-c)
  \geq \frac{ac^2}{8(1-c)}+B(1-c)
  \geq\sqrt{\frac{aB}{2}+\frac{a^2}{16}}-\frac a4.
  \]
  Splitting the kinetic energy across eight incident bonds gives \(a=1/(8K)\), \(B=K\). Multiplication by four bonds per site reproduces \(A(K)\).
- **Single-site bound.** Applying Robertson to \(L,\sin2\theta\), using \(\langle\sin^22\theta\rangle\leq4x(1-x)\), and applying Jensen across sites gives the stated \((1-2x)^2/[8Kx(1-x)]\). This remains valid for heterogeneous and entangled states.
- **Plaquettes.** Six plaquettes share each link. The loop momentum gives \(a=1/(3\beta)\), hence \(-\beta+h(\beta)/6\). Splitting off the plaquette weight and bounding its product by the arithmetic mean of its four corner weights gives the stated extensive lower bound.
- **Fermions.** With one-body matrix \(D=dB+T\), the trace-square-root tangent bound gives \(H_F\geq-\operatorname{Tr}T^2/(4d)\). Since \(\operatorname{Tr}T^2=2(t^2+s^2)\sum_{\langle ij\rangle}z_i z_j\), the coefficient \(\eta=4t^2/d\) is correct for \(s\leq t\).
- **Gaussian flows.** Poisson summation gives
  \[
  \langle E^2\rangle=\frac{3N+1}{2\lambda}
  -\frac{\pi^2}{\lambda^2}\langle |q|^2\rangle_{\rm dual}.
  \]
  The minus sign is correct. Flow inversion symmetry gives \(\langle\cos\Phi_p\rangle=e^{-2\lambda}\langle\cosh(\lambda E\cdot v_p)\rangle\geq e^{-2\lambda}\).

### Uniform overlap

The reported constants are consistent with the analytic inequalities.

| Quantity | Verified value |
|---|---:|
| Lower bound at \(b_0\), \(K\geq1\) | 0.009596897717322084 |
| Small-\(K\) scaled lower intercept | 0.012888888888888839 |
| Small-\(K\) scaled lower slope | 0.0028146791800036652 |
| Scaled upper endpoint at \(K\to0\) | −2.3513885388901645 |
| Uniform upper ceiling at \(b_0\) | −0.13611413588263588 |
| Minimum mobile decline rate | 2.6597968715802645 |

For \(K\leq1\), the nonaffine terms in the scaled upper envelope are positive multiples of \(K^2\) and \(K^2/(1.46+0.05K)\), both convex. The endpoint argument therefore works. Above \(b_0\), the mobile decline exceeds the maximum inert decline of \(0.6\).

The conditional monotone-wall floor is **58075.36464325798**, or **147.91764502657244** times the upstream \(M_{\rm ref}=392.6195866140589\), assuming the S9A wall relation applies to the bare vacuum depth.

**Important scope correction.** The theorem excludes a negative-energy **ground state** with \(x\leq0.10\). Negative-energy states satisfying that weight constraint can exist. For example, rotate the \(p=24\) product trial to \(\theta_0=\pi/2\), retaining the Gaussian flow state. At \(K=1,\ \beta=20000\), it has \(x=49/650\) and energy per site bounded above by \(-0.4848596188188323\), even allowing \(|j|=0.02\). The competing mobile state lies lower.

[Gate 1 implementation](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L64) · [Certificate](research/substructure_gates/results/s10a_quantum_transfer_preflight.json#L21) · [S9A reference](research/substructure_gates/results/s9a_active_closure_verification.json#L10)

## 2. Neutral Fock dimer

**Pass.** The Jordan–Wigner signs, particle-hole convention, mass offset, neutrality restriction and electric energy are correct. The full eight-mode space has 256 states, with \(\binom84=70\) neutral states. The function's “FULL 16-state” docstring is erroneous.

The normalized pair creation vector has squared unnormalized norm \(s^2\). The projected diagonal excitation energy is \(\Delta=2d+1/(2\beta)\), giving exactly the reported two-state expression.

| \(s\) | Two-state overshoot threshold | Full-dimer crossing, independently estimated |
|---|---:|---:|
| \(t\) | 0.002369227248837127 | 0.00236894 |
| \(1\) | 0.003911203903859008 | 0.00391072 |

The reported thresholds are **sufficient variational thresholds**. The full dimer crosses slightly earlier because additional pair sectors lower its energy. The saved positive-energy control at \(\beta=0.001\) is consistent.

[Dimer implementation](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L159)

## 3. Independent controls

| Check | Assessment |
|---|---|
| \(2\times2\) Gaussian flow | Correct five-dimensional integer cycle basis and analytic inequalities. The finite sum includes shifted amplitudes outside its coefficient box, so its reported cosine is an approximation to the infinite Gaussian expectation, not the exact normalized truncated-state expectation. |
| Constrained Fourier ED | Correct \(\Delta l=\pm2\) matrix elements, Legendre dual and kinetic normalization. All nine recorded margins are positive. |
| Wide-slab velocity | Correct symmetric-part identity, including the padded boundary differences. For the finite slab the exact identity includes residual \(-v^\dagger Hv/4\) on the right. The singular-vector calculation makes it negligible. The reported \(s_\star=1.237657120240135\) remains illustrative. |

[Control implementations](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L281)

## 4. Gate 2 — Findings requiring correction

**The harmonic dispersion and six-decimal value \(1.388824\) are correct.** The harmonic \(K\)-dependence cancels. The integral also admits the independent representation
\[
e_{\rm sw}=\frac1{4\sqrt\pi}\int_0^\infty
\frac{1-e^{-8u}I_0(2u)^4}{u^{3/2}}\,du.
\]
The midpoint quadrature is numerical. Its origin cusp precludes the claimed exponential convergence, and the recorded \(1.6353740583952003\times10^{-10}\) difference does not demonstrate machine convergence.

Three substantive qualifications follow.

1. **The claimed shift to \(-J\) is false.** At the reported upper-bound crossing, subtracting the harmonic reference leaves **+0.024170124845161345**, whereas \(-J_{\rm cap}=-0.0009202021561267006\). Even the intermediate trial remains positive after this subtraction, approximately \(+0.00164134\) at \(s=t\).

2. **Physical coexistence remains undetermined.** The crossings at \(0.9716164519331922\) and \(1.1376618925921476\) establish an upper-bound equality and a one-sided exclusion threshold, respectively. They do not bracket a physical coexistence transition. The intermediate trial defeats the selected inert trial by \(0.022528788841868597\) at \(s=t\) and \(0.013653494270178257\) at \(s=1\). Both comparisons survive a common additive shift. Neither establishes superiority over the optimized entangled inert sector.

3. **Symmetry and volume scope require qualification.** The kinetic-plus-alignment rotor Hamiltonian has exact global \(U(1)\) symmetry. The \(j\), weighted plaquette and fermion hopping interactions break it. Equal rotor costs follow for equal-width rotated trials. Complete dimer coverage additionally requires even \(L\), or a thermodynamic-limit qualification.

The inert-trial docstring also describes a different wavefunction and an incorrect moment. The implemented shifted kernel gives \(x=(2p+1)/[(p+1)(p+2)]\) at \(\theta_0=\pi/2\).

[Gate 2 implementation](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L409) · [Saved interpretation](research/substructure_gates/results/s10a_quantum_transfer_preflight.json#L479)

**Disposition.** Retain the Gate 1 ground-state theorem, conditional wall floor, dimer controls and shift-invariant variational diagnostic. Correct the physical coexistence, energy-shift and finite-volume claims before accepting S10A as written. No files changed.

PHYSICS BLOCKED