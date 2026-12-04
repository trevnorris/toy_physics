# Path B Stage B1: independent review (fresh Claude Opus leg)

## 1. Verdict

**SCOPED CLEAR.**

The scope is: flat space (G_ind = 0); classical fields; spherical ℓ = 0 perturbations only; the literal `S_PathB`; (η_w, α_em) = (1, 0.010) as primary and (2, 0.010) as secondary; finite-box numerics with the Coulomb tail included exactly. I independently recomputed every load-bearing number and it agrees with the author, usually to 8–10 digits. Pre-registered gate `B-G1` passes on literal reading (Section 5). None of this covers ℓ ≥ 1 fission or deformation, global nonlinear stability, gravity, or any B2/B3 claim.

## 2. Blocking findings

**None.**

## 3. Non-blocking observations (record before Stage B2)

- **N1 — The return-branch ℓ=0 result is stronger than the author states.**
  - I computed the inertia of the rotating-frame energy Hessian, `n(Hess F)` with F = H − wQ, Gauss eliminated and the Coulomb tail exact, on my own finite-volume grid.
  - Primary branch (neutral and charged): `n = 1` and dQ/dw < 0, so the index count is zero. That means spectral stability, and every low mode has positive Krein sign (positive energy).
  - Positive control, neutral w = 0.99: `n = 1` and dQ/dw > 0, giving exactly one real growing mode, as expected.
  - Every return-branch state I tested past the fold (w+ = 0.637 … 0.991): `n = 0`. The energy is positive-definite apart from the phase mode.
  - So the "no resolved growing mode" result is not a finite-box artifact. There is no negative-energy oscillation that, embedded in the continuum, could radiate into instability in the infinite system. A dQ/dw > 0 sign change accompanied by n(H) dropping from 1 to 0 is consistent with the gauged-Q-ball literature, where the slope criterion fails.
  - Recommendation: record this inertia count. The author's wording is honest but leaves the box-artifact question open; this closes it.

- **N2 — The return branch is energetically unstable to fission.**
  - Along my η=1 arc, splitting into two half-charge balls lowers the energy, 2E(Q̂/2) < E(Q̂), for w+ ≳ 0.715 (Q̂ ≳ 3.4×10³). At w+ = 0.98, 2E(Q̂/2) − E(Q̂) ≈ −1058.
  - On the primary branch, Ê(Q̂) is concave and fission is disfavoured.
  - The return-branch states are therefore at best metastable to nonspherical (ℓ ≥ 1) fission. The author excludes fission claims (methods line 191), so this is not an overclaim, but it should be on record before B2 uses any return-branch state.

- **N3 — The opposite-species frequency Ω− crosses zero on the return branch, and this is not discussed.**
  - I reproduce it: Ω− ≈ +0.019 at w+ = 0.668 and −0.078 at w+ = 0.696 (author: 0.0122 at 0.6696, −0.0806 at 0.6969). Further levels cross as a(0) grows.
  - The sign convention is verified. The unoccupied-species equations are ψ̇ = p + i a ψ and ṗ = Δψ − u²ψ + i a p, with frequencies defined by e^{−iΩτ}. The exact −w mode is the conjugate of the occupied background state.
  - Ω− is real everywhere (max |Im Ω| ≈ 1e−14). The opposite block decouples exactly from the occupied block at linear order; my full Jacobian coupling is 0.0.
  - Physically, past the crossing a bound Φ− quantum has negative laboratory energy: the bound Φ− level lies more than one rest mass below threshold. It is not a linear instability. Because Q− is separately conserved, it is not a classical one either. A pair costs Ω− + w+ > 0, so it is not spontaneous pair creation.
  - Ω− is gauge-dependent and meaningful only with a(∞) = 0. A Dirichlet a(R) = 0 ablation shifts it materially (0.134 → 0.032 at a(0) = 0.33).
  - The gate's "charge-polarization Ω0² > 0" is not the right test for this block; real Ω− (Im Ω− = 0) is, and that holds.
  - Recommendation: add one sentence noting the crossing and its meaning.

- **N4 — Finite-box Green function (no defect).**
  - `Green = h·min(r_i, r_j)` equals (−D2 with Neumann on r·a)⁻¹ to 6e−14. Neumann on r·a is exactly the Coulomb Robin condition a′ = −a/R.
  - A test shell gives r·a = 1/(4π) exactly outside the source, so the 1/R tail is built in.
  - The spectrum and PDE Coulomb solvers are the same operator.
  - Ablations: freezing a, or imposing Dirichlet a(R) = 0, changes the breathing eigenvalues (0.0683 → 0.0517 and 0.0569 at a(0) = 0.33). The Gauss treatment is load-bearing and correctly implemented.

- **N5 — Some "lowest Ω²" values are continuum or box modes, not bound breathing modes.**
  - At w = 0.75 the lowest value, 0.0633, sits at the continuum edge (1−w)² = 0.0625. The figure's "Lowest breathing squared frequency" panel also plots threshold values for w ≤ 0.90 (e.g. 0.0227 at w = 0.85, threshold 0.0225).
  - At return-branch w+ = 0.991 the lowest value is set by the Coulomb barrier at the box wall: 0.0259 at R = 70, 0.0151 at R = 100.
  - Sign conclusions are unaffected. Values should not be quoted as bound-mode frequencies; the methods text partly says this already.

- **N6 — Gate wording has a dimensional slip.** `B-G1` writes the bound criterion as E < m_Φ c²(Q₊ + Q₋), but m_Φ has dimension [L⁻¹]. The consistent reading is ħ m_Φ c per quantum, i.e. Ê/Q̂ < 1, which I used. The preregistration is locked; record this in the gate evaluation rather than editing it.

- **N7 — The w = 0.95 PDE preparations are linearly stable but unbound.** Ê/Q̂ is 1.012 (neutral) and 1.016 (charged), so the "stable preparations" wording should not be read as "bound".

- **N8 — Table ambiguity in the methods FD Newton table.**
  - The neutral N=256, R=70 row appears twice.
  - There are two charged N=256, R=70 rows with different values (max du 1.82e−3 vs 1.15e−3), with no source label.
  - The spectra still converge (N = 256/512/1024 at R = 50: 0.06681 → 0.06681 → 0.06681). Neutral Ω²(w=0.95) converges at second order (6.808e−4 → 6.901e−4 → 6.924e−4, ratio 4).

- **N9 — PDE versus linear residual.** The residual of about 0.14–0.2% (e.g. neutral 0.0263656 vs Richardson-extrapolated about 0.026329) reflects mesh, amplitude and fit window. The author states this.

## 4. Independent verification ledger

My scripts and logs are in `/var/projects/_review_scratch/pathb_b1-claude/` (disposable).

**Methods, all independent of the author's code:**
- **Symbolic:** dimensions checked with explicit unit symbols. Field equations, currents and stress tensor derived with `sympy.euler_equations` on functions, not the author's jet method. Radial ODEs obtained by substituting the ansatz into the full 4D equations, not from the reduced action.
- **BVP:** my own `solve_bvp` solver, continued in fixed a(0) instead of the author's central amplitude or arclength.
- **Spectrum:** cell-centred finite-volume grid, a Hamiltonian rotating-frame vector field, and a finite-difference Jacobian. No reuse of the author's hand-built `B`, `C` matrices.
- **PDE:** finite-volume grid with RK4, seeded with my own eigenvectors.

**Repository hygiene and audit**

| Check | Result |
|---|---|
| HEAD; diff against 0f407f40; staged changes | 0f407f40…; empty; none |
| Manifest SHA-256 entries | 880/880 match disk |
| run_history | 44 executed runs, all `s11c_guarded_run.py`, 2 GiB cap, zero swap, no wall or inactivity deadline; 6 failures preserved with stderr; 1 refused admission recorded, then rerun as `_admitted` |
| Physics-target asserts or B-G1 leakage in scripts/configs | None found |

**Foundations (SymPy)**

| Check | Result |
|---|---|
| Dimensions: 15 rows | All dimensionless or correct |
| 4 invalid controls | L/T, ML/Q², L⁻², L²/T², matching the author |
| Φ± and χ field equations | Residual 0 |
| ∂·J off-shell identity | Holds |
| Maxwell | ∂_μF^{μν} = μ0 g (J₊ − J₋)^ν, all ν |
| ∂^μ T_μν − (EOM combination) | Zero for ν = 0…3 |
| T00 | Positive-definite form |
| Radial ODEs from the 4D EOMs | Identical to `path_b_b1_bvp.ode`, including Gauss sign and v_s = w_s − s a |

**BVP observables (mine vs author)**

| State | Q̂ | Ê | f_EM | Other |
|---|---|---|---|---|
| Neutral η=1, w=0.75 | 158.3652508026 vs …8016 | 144.8039828139 vs …8130 | — | u0 0.1030781274 (both) |
| Neutral η=1, w=0.99 | 94.6001117 (both) | 95.1973490 (both) | — | dQ/dw 2485.133 (both) |
| Charged η=1, w+=0.75 | 208.5998363 (both) | 186.8826270 (both) | 0.0305285111 (both) | a0 0.0771267015, I_E,tail 0.2473375341, Gauss ratio 1+1e−10 (all match) |
| Charged η=1, w+=0.95 | 81.67296658 (both) | 82.96128444 (both) | 0.00846365 (both) | — |
| Return w+=0.69691907 | 2974.108056 (both) | 2015.963864 (both) | 0.2691392906 (both) | dQ/dw 25231.138 (both) |
| Return w+=0.99241074 | 11867.54795 (both) | 9617.12762 (both) | 0.4700208 (both) | dQ/dw 36708.236 (both) |
| Secondary η=2, w+=0.75 | 82.09974241 (both) | 74.45487709 (both) | 0.0112674 (both) | — |

| Fold, coupling and partial-charge checks | Mine | Author |
|---|---|---|
| Frequency fold, η=1 | 0.6362382269 | 0.6362382269 |
| Frequency fold, η=2 | 0.4876100009 | 0.4876100009 |
| α_max at w+=0.75, η=1 | 0.0196187777 | 0.0196187777 |
| α_max at w+=0.75, η=2 | 0.0506294815 | 0.0506294815 |
| Partial states, f₋(0)/f₊(0) = 0.85/0.60/0.35: w₋ | 0.73467/0.70223/0.66607 | identical |
| Partial states: f_EM | 7.113e−4 / 6.462e−3 / 1.850e−2 | identical |
| Charge conjugation | Q₋ = Q₊ to 2e−9, a → −a | matches |

**Virial, Gauss and first law**

| Check | Mine | Author |
|---|---|---|
| Virial with tail / Ê | ≤ 5e−12 over the whole arc | ≤ 1e−11 |
| Virial without tail | Equals −I_E,tail exactly | Same |
| ∫aρ̂ vs 2I_E (Gauss/Legendre) | Agree to 1e−11 relative | — |
| First law dÊ/(w dQ̂): primary, return, neutral | 1 ± 5e−8 at δ = 5e−5 to 1e−4; return 0.9999999983 and 1.0000000044 | Same order |
| Two-frequency first law, partial states | 1 ± 2e−9 | — |

**Linear spectra (Ω²; mine on the FV grid vs author)**

| State | Mine | Author |
|---|---|---|
| Neutral w=0.95, symmetric / antisymmetric | 6.86e−4 / 2.7534e−3 (N=200, R=50) | 6.90e−4 / 2.7534e−3 |
| Neutral w=0.99, symmetric | −6.56e−4 (growth 0.025618) | −6.57e−4 (0.025628) |
| Neutral w=0.75 | 0.06327 / 0.06353; no negative, no complex | 0.06327 / 0.06353 |
| Charged w=0.75, breathing; opposite signed Ω | 0.066808; [0.63915, −0.75, 0.98407, 0.99751] | 0.066811; [0.63908, −0.75, 0.98404, 0.99751] |
| Charged w=0.95, breathing; opposite signed Ω | 0.0017525; [0.91506, −0.95, 0.99946, −1.00495] | 0.0017485–0.0017556; matching |
| η=1 arc, 11 states incl. 8 on the return branch (N=280/R=70; N=480/R=100 at two) | 0 negative, 0 complex, max Re λ ≤ 3e−7 | 0 / 0 |

**Krein / inertia**

| State | n(Hess F) | Krein signs |
|---|---|---|
| Primary branch (neutral and charged) | 1 | All positive |
| Neutral w=0.99 | 1 | One real unstable mode |
| Return branch | 0 | All positive |

**PDE (author's archived data, refit by me; then my own integration)**

| Run | Rate, my refit of archived series | Author | Max dE/E | Max dQ₊/Q₊ |
|---|---|---|---|---|
| Neutral, refined | 0.026365556 | 0.0263655564 | 4.70e−9 | 1.86e−15 |
| Charged, refined | 0.041941887 | 0.0419418867 | 4.29e−9 | 1.91e−15 |
| Unstable, small amplitude | 0.025677838 | 0.025677837 | 3.37e−9 | 6.0e−16 |

| My own PDE (FV, RK4) | Measured | My linear eigenvalue |
|---|---|---|
| Neutral breathing | 0.0261927 | 0.0261905 |
| Charged breathing | 0.041844 | 0.041839 |
| Unstable growth | 0.02531 | 0.02562 |

**Splitting scheme, checked analytically**
- K and C commute because Im(ψ*p) is invariant under the drift ψ → ψ + dt·p. So K(dt)C(dt) is the exact flow of K + C.
- C is the exact flow, since a is constant under a common phase rotation.
- The scheme is Strang, symplectic and second order. Energy is not an exact invariant; it oscillates boundedly, matching the figure.
- The discrete charges are exact invariants, because r²·r⁻¹D2r is Hermitian.
- The `exp(−i·s·a·dt)` sign matches ψ̇ = p − i s a ψ, which I derived from H with p = D₀ψ. It is the same as in the spectrum code and in S_PathB. Stationarity of the archived charged run (u0 drift ~1e−5 over τ = 600) confirms it numerically.

## 5. Pre-registered gate B-G1 (literal evaluation)

| Clause | Evidence | Result |
|---|---|---|
| Fixed (η_w, α_em), smooth, finite energy | Collocation tol 2e−9; independent FD agrees; my BVP agrees | PASS |
| Bound, E < "m_Φc²"(Q₊+Q₋), read as Ê/Q̂ < 1 (N6) | Neutral w=0.75: 0.914; charged w+=0.75: 0.896; η=2 charged: 0.907 | PASS |
| Linearly stable, Ω0² > 0 in breathing and charge-polarization ℓ=0 channels | Neutral symmetric 0.0633 and antisymmetric 0.0635 > 0; charged breathing 0.0668 > 0; opposite channel all Ω real; no negative or complex mode; confirmed by my inertia count | PASS |
| dQ/dω < 0 | Neutral −790.0; charged −1487.76 (η=2: −402.5) | PASS |
| Charged f_EM ≳ 1% | 3.05% (η=1); 1.13% (η=2) | PASS |
| Exact 3D Derrick/von Laue, ∫T_ii = 0 | Relative residual ≤ 1e−11 with tail; without the tail the residual equals the analytic surface stress; box-converged at R = 35/50/70 | PASS |
| Exact first law, dE = Σħω dQ | Ratio 1 − 1.3e−8; two-frequency states 1 ± 2e−9 | PASS |
| Kill conditions | Bound solutions exist; no instability across all charged states (the whole primary branch is stable); residuals converge | Not triggered |

**`B-G1`: PASS → SCOPED CLEAR.** Notes N1–N3 (return-branch Hessian inertia, fission metastability, Ω− zero crossing) should be added to the B1 record before Stage B2 builds on any return-branch state.
