# Sprint 6A — Independent physics audit

**The native determinant evaluator and Metropolis–Hastings kernels pass the algebraic audit. The claimed equilibrium phase boundary and the \(4^4\) MUST-FAIL control fail the scientific audit.** There are also two genuine observable-definition errors.

Reviewed the [S6A script](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py) and [saved JSON](research/substructure_gates/results/s6a_native_determinant_self_ordering.json), against the S5A/S5B/S5C definitions at `0a53c8f6b`. This was an independent mathematical and saved-data audit, without rerunning the simulations. The S6A files are uncommitted in this checkout.

## 1. Mathematical foundations

| Component | Finding |
|---|---|
| Parity-even SmoothK0 | **PASS.** Correct \(4K_0(2a\sqrt{x})\), Wilson operator, scalar shifts, sector weights and normalized traces, subject to the numerical eigenvalue floor. |
| `zherk` spin trace | **PASS.** `trans=2` computes \(H^\dagger H\). The four diagonal spin blocks supply the correct lower triangle of \(Q=\frac14\operatorname{tr}_sX\). Saved discrepancy \(6.765421556309548\times10^{-17}\). |
| Core entropy coefficient | **PASS in its infinite-volume scope.** The second derivative, spin-gap coefficient and Bessel-function free-energy floor are consistent. At \(a=0.60\), \(c=0.00013168570191221114\) and \(f_{750}\ge0.0001308728676911303\). |
| Haar order cost | **PASS with qualification.** \(I(p)=tp-\log I_0(t)\), with \(I_1(t)/I_0(t)=p\), is correct. The infinite-volume entropy factors are 4 and 3 in five and four dimensions. |
| Doubled bulk Yukawa | **PASS.** Correct commutator sign, normalization, homogeneous reduction and scalar partner. |

The entropy coefficient is independently consistent with the spin-traceless remainder \(R=X-I_s\otimes Q\), whose normalized second moment on the non-wrapping 5D lattice is \(15(1-p)\). The convex Taylor remainder supplies the factor \(15/2\) in the implemented bound.

**Gate 1 qualification.** The script uses one \(3^5\) Haar realization for every cutoff. Consequently, \(N_{\min}=2649.9794995463308\) and the \(p\)-ceiling \(0.49641988295832207\) at \(a=0.60\) are estimates conditional on that sampled energy. They are not exact infinite-volume thresholds. The purported 4D threshold also reuses a 5D energy density. The AP12 minima are flat-background finite-grid minima. The four positive S5C wetting samples establish positivity at those sampled points only.

## 2. Detailed balance and reversibility

**PASS.** I found no incorrect staple or Hastings factor in the implemented proposals ([lines 195–252](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L195), [610–675](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L610), [1038–1050](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L1038)).

- The forward and backward staples remain correct on \(L=2\). Coincident neighboring sites still contribute distinct oriented plaquettes.
- The inhomogeneous slab assigns the correct \(w\) and \(w-1\) weights to tangential links and the same \(w\) weight to both staples of a normal link. Saved maximum discrepancy is \(8.6014528832834\times10^{-14}\).
- Powers of the i.i.d. random-link reversible kernel remain reversible. The global directional phase rotation preserves the proposal action and commutes with that kernel.
- State-independent mixture selection permits the component-specific correction
  \[
  A=\min\{1,\exp[-\Delta S_{\rm target}+\Delta S_{\rm prop}]\}.
  \]
  Both homogeneous and slab implementations use the correct sign.

The scheduled holonomy and ordinary steps each preserve the target. Their deterministic schedule need not make an entire multi-step cycle reversible. This creates no stationary-measure error.

**The native endpoint measure genuinely contains zero additive Wilson action.**

## 3. Gate 2 — Critical defect in the free-energy interpretation

**FAIL.** The TI identity itself is correct. With normalized Haar measure,

\[
f_{\rm native}
=f_W(\beta_{\rm ref})+
\int_0^1\left\langle Ng_U-\beta_{\rm ref}S_W/V\right\rangle_\alpha\,d\alpha
=\int_0^1\langle Ng_U\rangle_\lambda\,d\lambda .
\]

Both paths terminate at the **same unrestricted partition function**. With equilibrium sampling and exact quadrature, their difference must vanish.

The script introduces no basin constraint, restricted partition function or corresponding branch normalization. Cold and Haar initialization alone cannot define thermodynamic branch free energies. The nonzero differences measure integration and sampling disagreement.

| \((a,N)\) | Core \(\Delta f\) | Exterior \(\Delta f\) |
|---|---:|---:|
| \((0.30,2200)\) | −3.637824817288335 | −1.3890966102018076 |
| \((0.60,12000)\) | −2.678676628835822 | −0.0171305401755788 |

Neither exterior result establishes confinement. The larger discrepancy shows substantial path dependence. The smaller one is below even the Wilson-reference cold/hot spread of \(0.04601755265171725\), which itself is not a calibrated uncertainty. Both saved exterior ground-state flags are `false`.

Additional concerns:

- The Wilson reference uses 24 quadrature nodes, but each native bridge uses **six**, with 150 retained steps per node and no quadrature-convergence assessment.
- At \(L=2\), one can construct rough \(\pi\)-flux links with \(T_\mu=T_\mu^\dagger\), hence \(D=0\) and exactly zero core spin gap despite \(p=-1\). This is a particularly serious small-box degeneracy.
- The \(b_p=0\) and \(3.0\) means are \(0.8799797211034813\) and \(0.8727134630648821\). Their gap is approximately 4.6 naïve combined standard errors. The reported errors ignore autocorrelation, and both chains start cold. This establishes neither empirical unbiasedness nor a violation of detailed balance.
- The endpoint Haar initializations reuse their seeds for subsequent proposal streams. Independent random streams should be used.

**Required fix.** Withdraw the global-ground-state classifications and interpolated \(N_c=8286.852989306051,\ 1179.6078595611598\). Measure normalized basin weights using constrained free energies or umbrella sampling with demonstrated overlap, independent starts and autocorrelation-aware uncertainties. Establish volume dependence before claiming a first-order transition.

## 4. Gate 3 — Direct \(4^4\) winding and confinement

**FAIL for the claimed MUST-FAIL control and equilibrium interpretation.**

| Ensemble | Accepted blocks | Mean plaquette | Raw winding matches |
|---|---:|---:|---:|
| \(0.60/750\) ordered control | 6/85 | 0.762417 | 4/4 |
| \(0.30/2200\) Wilson core | 61/85 | 0.878876 | 4/4 |
| \(0.30/2200\) perturbed-cold core | 25/85 | 0.965175 | 4/4 |
| \(0.30/2200\) ordered exterior | 5/85 | 0.816164 | 0/4 |
| \(0.30/2200\) Haar exterior | 42/85 | 0.067642 | 0/4 |
| \(0.60/12000\) Wilson core | 58/85 | 0.861002 | 4/4 |

The control retains \(W_{22}=0.5172526664906814\), raw \(\lambda_{\min}=1.6922966236502153\), and all four winding matches. This directly contradicts the script's opening description. The two candidate core preparations also remain substantially separated.

**Yes, a Haar-start and adequately mobile ordered-start \(4^4\) control rerun is required.** The same applies to the exterior. Only 50 post-discard blocks and four potentially highly correlated configurations were measured. Healthy acceptance elsewhere cannot establish equilibration.

Three observable findings:

1. **Raw winding passes.** The quantized-flux insertion, Hermitian spectral count and positive-mass endpoint shortcut agree with S5B. These are valid configuration-level valence measurements. The exterior's positive probe mass already forces trivial winding independently of confinement.
2. **Polyakov unwinding fails.** [Lines 866–868](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L866) subtract the phase of the mean link, which is gauge dependent. Genuine holonomy removal requires phases constructed from closed Polyakov products. Recompute the unwound observables.
3. **Creutz estimator fails.** [Lines 924–943](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L924) average configuration-wise logarithms after positivity selection. The conventional estimator uses the logarithm of the ratio of ensemble-averaged loops. The Haar exterior has mean \(W_{22}=-0.004307860929073636\), yet reports \(\chi=1.2072540298966243\) from one selected configuration. That string-tension estimate is invalid.

## 5. Gate 4 — Unified imposed slab

**Action algebra passes. The local ordering contrast is useful preliminary evidence.**

The construction satisfies
\[
H_b^\dagger H_b=H_0^\dagger H_0+y_b^2\Phi^2+
iy_b\Gamma_6[H_0,\Phi].
\]

Saved homogeneous and commutator discrepancies are \(1.3010426069826053\times10^{-17}\) and \(1.4210854715202004\times10^{-14}\).

| Preparation | Core plaquette | Exterior plaquette |
|---|---:|---:|
| Candidate uniform cold | 0.933461 | 0.358086 |
| Candidate split | 0.943978 | −0.031922 |
| \(0.60/750\) control | 0.115650 | 0.145931 |

The control genuinely loses its initial local order in this slab experiment. Candidate core order persists under both preparations, while the exterior remains strongly preparation dependent. Both candidate cores start cold, and only 80 post-discard blocks were measured.

**The stiffness diagnostic is physically misidentified.** [Lines 1058–1079](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L1058) measure a staggered Fourier component of \(\sin\theta_{\mu\nu}\) with momentum exclusively along \(\rho\notin\{\mu,\nu\}\). The linear Maxwell contribution
\[
F_{\mu\nu}(k)\propto \hat k_\mu A_\nu-\hat k_\nu A_\mu
\]
vanishes for that momentum choice. The enormous reported ratios \(687.7203113346446\) and \(981.5304151089374\) therefore cannot be interpreted as photon stiffness. They are inverse projected nonlinear fluctuation ratios, even more restricted than local plaquette variances.

Use a valid field-strength channel with momentum along a plaquette axis, or a properly normalized flux free-energy curvature. A photon claim additionally requires infrared and volume tests.

## 6. Scope and disposition

The parity-even trace and missing fermionic-phase qualification are correct. The valence winding does not establish dynamical Chern–Simons inflow. The imposed scalar slab does not establish autonomous wall formation. **E06-2 remains PARKED.**

Retain the operator algebra, reversible native kernels, sampled Gate 1 energies, raw configuration-level winding and preliminary slab contrast. Correct the TI interpretation, rerun the inadequately sampled ensembles, and replace the invalid unwinding, Creutz and photon-stiffness diagnostics before claiming the proposed phase window.

**PHYSICS REJECTED / NEEDS FIX**