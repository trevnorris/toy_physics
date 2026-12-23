VERDICT: ISSUES FOUND

**Scope.** Blind, physics-only Round 1 audit of the S20A source and saved JSON, including S19A/S17A operator conventions. I checked the derivations and independently recalculated numerical consistency relations from the saved data. I did not rerun the full numerical engine or modify any files.

## Major findings

### 1. Gate 3 — Matched SCHA oscillator energy double-counts potential energy

[S20A, lines 259–283](research/substructure_gates/tier1/s20a_half_density_elasticity_and_loop_conversion.py#L259)

For \(H=Kn^2/2+\beta_n(1-\cos\phi)\), the Gaussian SCHA equations are

\[
\omega^2=K\beta_n c,\qquad c=e^{-K/(4\omega)},\qquad
E_{\rm SCHA}=\frac{\omega}{4}+\beta_n(1-c).
\]

Line 274 uses \(\omega/2\) instead of \(\omega/4\). The full harmonic zero-point energy already includes the trial potential contribution. The openfilm and S19A bulk calculations correctly use the kinetic contribution alone.

Recalculating from the saved frequencies gives

| \((a_{\rm neu},\beta_{\rm neu})\) | Saved SCHA tension | Corrected SCHA tension |
|---|---:|---:|
| (0.45, 1.6) | +0.243165 | −0.296185 |
| (0.50, 1.6) | +0.328790 | −0.237928 |
| (1, 0.8) | +0.256938 | −0.273240 |
| (1, 1.6) | +1.005962 | +0.225450 |
| (2, 1.6) | +1.919771 | +0.859415 |
| (4, 1.6) | +3.118511 | +1.711168 |

**This reverses the central coupling-selection result and invalidates Gate 3's current PASS.** The single-link oscillator succeeds under both treatments. The three weaker examples fail under both.

The exact Mathieu Hamiltonian is correct. Its wall tension combines exact boundary ED with SCHA openfilm bulk, so it must explicitly be identified as a hybrid estimate. The apparent large exact-versus-SCHA disagreement largely disappears after correction.

The independently verified admissible corridor remains

\[
0.41359183382990994<e_{\rm plaq}\leq0.6306996105400208.
\]

The header's upper example of \(0.66\) exceeds this budget.

## Minor findings

### 2. Gate 2 — Stiffness conclusion needs narrower qualification

The half-density construction, constant-mode annihilation, unit-strain calibration, compression ray, constrained Hessian and six-dimensional projection are consistent. Independent determinant-ratio checks reproduce both relaxed stiffnesses.

The equilibrium result is \(K_{\rm relax}=0.26623955392740983\), or \(1275.193766505295\) times Relay, with \(Z_{\max}/Z_{\rm target}=0.0007846128902875276\). The quoted 1272 factor belongs to \(h=1\).

The conclusion requires the strain-dependent \(m_{\rm eff}\) reference and retained S19A gauge law, including normal magnetic weight \(z/h\) and electric coefficient \(b_0h\). Only the Wilson discretization changes. The fixed-\(m_0\) reference gives four negative eigenvalues and uniform curvature −0.2449283942152238.

The spectral ceiling follows from positive spectral weights and the assumed static width susceptibility. It excludes the target pole within that stable preparation. The JSON's categorical closure and general collapse-cure language exceed the demonstrated scope. Only one compression ray was tested.

### 3. Gate 1 — Benchmark coverage and numerical qualifications

The homogenization formulas, saved ratios, rotor susceptibility, openfilm excesses, tension signs, spectral ceiling and old compression coefficient check out.

- The direct Bloch check covers propagation along \(y\) only.
- The SCHA floors \(0.5807717698978992\) and \(0.4467475153060763\) exceed the required \(0.4117426\). They are invariant-region bounds for the initialized SCHA branch under the stated electric caps.
- The implementation evaluates \(D=7,8,9\), despite the header claiming \(D=1\ldots10\). The reference sweep is saved only at \(h_*\).
- FD halving and transverse-size convergence cover uniform curvature at \(h=1\), without establishing convergence of the full equilibrium spectrum.

### 4. Gate 3 — Same-graph geometric split survives

The active-site Wilson operator, Clifford matrices, hopping phases and gap-subtracted dispersion are consistent. The saved ratios support the obstruction.

| Geometry | Wilson | Photon bare | Photon SCHA mean |
|---|---:|---:|---:|
| Flat | 1.000000 | 1.000000 | 0.999993 |
| step_reg | 0.662236 | 0.960449 | 0.960813 |
| saw_alt | 0.666667 | 0.935414 | 0.936896 |

Neither photon polarization closes the mismatch. The registered step has a finite gap of \(0.00010549038151069453\), so its reported speed is a gap-subtracted dispersion coefficient. The shear control is a flat intrinsic-strip equivalence, without an independently constructed deformed embedding.

## Gate 4 — MUST-FAIL controls

| Control | Assessment |
|---|---|
| C1 compression collapse | Genuine discriminator, with different starting profiles and endpoint compressions. |
| C2 electric-only cone | Genuine conditional obstruction under the stated caps and SCHA branch. |
| C3 bare strip tension | Genuine energy-budget discriminator for both magnetic conventions. |
| C4 reference tuning | Genuine negative-curvature discriminator at the original fixed preparation. |

All four are physically non-tautological. C4 does not establish instability of every re-equilibrated reference choice. None tests the neutral oscillator energy normalization, which explains why Gate 4 passes despite the major error.

**Disposition.** Retain the scoped elasticity and stepped-cone results. Correct the oscillator energy, regenerate Gate 3 and revise the associated physical verdict before clearance. No files changed or commits created.