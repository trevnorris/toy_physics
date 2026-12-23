# Independent physics audit — S21A

**Two substantive mathematical defects require correction.** The tilted-front occupation profile is reconstructed incorrectly, and the inhomogeneous SCHA assigns normal-link couplings to the wrong bonds. The latter directly compromises the headline gauge tensions.

I reviewed both supplied files analytically and checked their saved measurements. An independent numerical rerun was unavailable because the sandbox blocked the required systemd guard and escalation failed. I did not bypass the guard. Both artifacts are untracked at HEAD `1de787156`.

References below use **PY** for the supplied script and **JSON** for its results.

## G1 — Conversion, stress and cones

**Conversion and continuum stress pass within their stated model.** The double-well normalization, polarization coupling, occupancy derivatives, mixed Hessian, mass weighting and spectral compliance are consistent. The thin-face relation follows from relative-coordinate inertia \(T/4\). The BVP correctly includes the pressure load in \(V\), giving the conserved stress \(G/2-V=0\). All four recorded residuals are below \(7\times10^{-14}\). The weak-warp intervals remain conditional. (PY 107–260, JSON 158–175, 324–341.)

**Defect — incorrect shared profile.** At PY 379–383, writing \(y_i=\sin(\pi h_i/2)\), the exact cancellation-safe expression is

\[
s=\frac{1-y_Ly_R}{2}
=\frac{(1-y_L^2)+y_L^2(1-y_R^2)}
{2(1+y_Ly_R)}.
\]

The implemented numerator is \(2-y_L^2-y_R^2\). These differ by \((1-y_L^2)(1-y_R^2)\). The error can be small for well-separated faces but invalidates exact shared-profile equivalence. Recompute the tilted observables with the correct identity.

The Wilson hopping signs, tilted Bloch phases, gap-subtracted dispersion and photon corrector otherwise check out. The near-unit photon speed benefits from the particular midpoint interpolation and discrete geometry. The finite fermion gaps must remain explicit. (PY 263–323, JSON 344–423.)

The periodic-bend coefficient is correct,

\[
\frac{c_\gamma^2/v_F^2-1}{\theta^2}
=\frac12\left[1-\frac{2\tanh(qH/2)}{qH}\right]+O(\theta^2).
\]

The recorded \(0.25887215636621885\) agrees with \(0.2589931049810458\) at the stated resolution. The throat formulas also correctly yield the reported split and exact conformal cancellation for the assumed geometry. **JSON 899 incorrectly groups the symmetric periodic bend with an \(O(H/R)\) effect.** Its leading correction is quadratic in bend amplitude. (PY 326–343, 394–419.)

## G2 — Compact gauge vacuum and Wilson sea

**Blocking defect — normal-link registration.** PY 519–521 defines \(Z_{u,i}\) from sites \(i,i+1\), while

```python
D = np.eye(N) - np.roll(np.eye(N), -1, axis=1)
```

gives \((DA)_i=A_i-A_{i-1}\). Consequently the TE stiffness and TM kinetic operator attach the forward-link material coefficient to the backward difference. This breaks the intended reflection symmetry of the centered wall. The odd ordered-site counts for reflection-symmetric, even-sized profiles are a warning sign (JSON 505–568).

Use a forward difference or consistently shift all normal-link quantities. **The reported \(7.906547215601364\) and \(7.1214625176345265\) cannot be accepted as tensions of the specified discretization.** Uniform calibration and transverse-size convergence cannot expose this error.

The remaining normalization checks are favorable:

- Four spatial dimensions give six plaquettes per site, divided into three \(tt\) and three \(tu\).
- Two TE and one TM polarizations are correct at nonzero transverse momentum. Three TE modes at zero transverse momentum are appropriate.
- \(\sum\omega/4\) is the kinetic expectation. Adding the compact magnetic expectation separately is correct. Using \(\sum\omega/2\) here would double-count harmonic potential energy.
- The uniform fixed point satisfies \(c=\exp[-\langle\hat k\rangle/(8\beta Z\sqrt c)]\), giving the stated spinodal \(e\langle\hat k\rangle/(16\beta)\) on the chosen momentum grid.
- The arithmetic-profile chord subtraction has the correct sign. Geometric averaging additionally changes the integrated bare magnetic coefficient, so the two prescriptions represent physically distinct discretizations.

**Further qualifications** (PY 509–674, JSON 494–695):

1. The spinodal is a Gaussian branch-existence threshold. Within the same uniform variational energy, equality with the collapsed branch occurs at \(c=e^{-1}\), whereas the spinodal occurs at \(c=e^{-2}\). Neither establishes the exact compact-gauge phase boundary.
2. Both \(b=2\) calculations retain residual \(2.384185791015625\times10^{-7}\), exceeding the requested \(10^{-10}\) convergence criterion. The \(L_\perp\) check covers only arithmetic \(b=1\). The zeta sweep inherits the registration defect.
3. The Mathieu Hamiltonian and Hellmann–Feynman formulas are correct for the truncated independent rotor. Six independent rotors do not reproduce the constrained gauge Hilbert space. The sampled positive chord excess establishes neither global strict concavity nor a universal \(1.34\)–\(1.48\) barrier. For example, \(a_{\rm mult}=4,\ s=0.3\) gives \(1.079353238358559\).
4. The Wilson sea correctly uses two occupied negative-energy bands and the factor \(-2/a\). Both midpoint chord excesses are consistent. At \(s=0.5,k=0\), however, the finite periodic grid contains a cusp. The assigned zero derivative and curvature there are not exact derivatives. (PY 487–498.)

## G3 — Backreaction and dressed photon

The coupled Hessian correctly includes \(V''(s)\nabla s\nabla s^T+V'(s)\nabla^2s\). The following saved results support a substantial **local-density-model obstruction**.

| Preparation | \(T_{\rm unloaded}\) | \(b_{\rm eff}\) | \(K/K_D\) |
|---|---:|---:|---:|
| Bond, \(a=1\) | 0.702433 | 0.501328 | 2,165,926 |
| Bond, \(a=0.5\) | 1.150449 | 0.257919 | 370,971 |
| Bond, \(a=0.05\) | 1.804925 | 0.141543 | 51.342 |
| \(35t_f,\ b=1\) | 17.057440 | 0.521058 | 147.824 |
| \(35t_f,\ b=2\) | 19.639463 | 0.871665 | 1.471 |

The \(a=0.5\) site saddle has **two** negative eigenvalues near \(-64.65548\), supporting strong registry-dependent pinning. Its positive-mode-only compliance is not a stable equilibrium stiffness. (PY 814–850, JSON 709–831.)

Required corrections:

- **Derivative accuracy:** the spline errors at \(s=0.4\) are \(3.272918103203182\times10^{-8}\) and \(5.175695854120477\times10^{-5}\) for first and second derivatives. The coupled Hessian directional FD error is \(2.443110672008466\times10^{-9}\). The claimed \(10^{-9}\) verification is unsupported. (PY 42–44, 683–709, JSON 701–706, 737–740.)
- **Continuum claim:** \(a=0.05\) remains appreciably pinned. No \(a=0.025\) result exists. The Wilson cutoff and rotor energy density are held fixed during conversion-grid refinement. This is a fixed-potential continuum approximation, not a microscopic continuum extrapolation.
- **Widened branch:** PY 848 claims \(b_{\rm eff}>0.90\), \(K/K_D\sim1.00\) and genuinely unpinned motion. JSON 817–830 contradicts all three claims. Its lowest squared frequency remains \(3.121455311150612\times10^{-5}\). PY 45–50 also quotes tension and pinning ranges inconsistent with the saved branches.

The dressed photon calculation correctly implements its prescribed local stiffness and ordered-core corrector. The finest-grid \(c_t/c_y=0.999529161078474\) and \(c_y=0.8641336725184258\) are credible **within that approximation**. It uses a prescribed tanh wall, a local spinodal cutoff, deleted exterior links and a bare Wilson reference from a different profile. It does not establish a common self-consistent dressed cone or prove that matched fermion dressing is uniquely required. (PY 852–909, JSON 833–860.)

## G4 — Controls and final scope

C1 supports a coarse-grid instability, although the refined positive eigenvalue is nearly zero. C2 inherits the G2 defect. C3 supports the stated geometry-dependent effects after correcting the bend scaling. C4 tests an imposed vertex change and a local photon renormalization separately.

The final scope at PY 1016–1021 and JSON 895–900 overstates the evidence. The calculations support a conditional tension–mobility conflict for the tested **independent-rotor plus bulk-Wilson local-density closure**. They do not establish a general compact-U(1) obstruction, an averaging-independent tension bound, or an exhaustive list of escape mechanisms.

Correct the two discretization identities, recompute the affected observables, and narrow the physical conclusions before clearance.

**VERDICT: REJECTED / NEEDS REVISION**