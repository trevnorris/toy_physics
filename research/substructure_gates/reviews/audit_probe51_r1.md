# Probe 51 (E06-1) — Independent adversarial audit

**Overall assessment — UNRESOLVED.** The saved `RUN_VALID: True` is reproducible from the supplied JSON and verdict logic, but it does not establish the scientific claims made by Probe 51.

The most consequential discovery is that **the 48×48 nonlinear solution explicitly failed convergence**, yet supplies evidence for passing the gravity and convergence gates.

## 1. Audit scope and provenance

I inspected all 3,103 lines of the Python script, the complete results JSON and stdout, and the hash-matched Stage-C Mathematica definitions where needed.

| Reference | Artifact |
|---|---|
| P | [Probe 51 Python script](research/substructure_gates/utils/probe_3d_stage3_e06_1_live_5d_slab_compact_body.py) |
| J | [Probe 51 results JSON](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json) |
| O | [Probe 51 stdout](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_stdout.txt) |
| C | [Stage-C formalization results](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) |
| A | [Stage-C master action](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl) |
| B | [Stage-C numerical implementation](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl) |

Repository HEAD is `16bc5c5ae`. The three Probe 51 artifacts are untracked. The script SHA-256 begins `679dd42787f6fd87`.

I independently verified the script digest, canonical payload digest, byte-for-byte stdout reconstruction, AST hygiene and P51C verdict reconstruction. I also executed adversarial mutations of the saved data against the actual verdict logic.

An additional guarded numerical sensitivity experiment could not launch because the execution approval request failed. I did not bypass the repository’s guard. Consequently, this audit does not certify independent numerical reproduction or runtime warning cleanliness.

No files were modified or committed.

---

# 2. Critical findings

## C1 — Failed 48×48 solution accepted as convergence evidence

**Critical** — P:2361–2366, 2404–2408, 2663–2668, 2773–2791, 3063–3075. J:493–540. O:21.

The stored finest-grid record explicitly contains:

```json
"converged": false,
"newton_iters": 12,
"max_res": 1.05366203686632e-07
```

The solver's final acceptance threshold is `1e-10`.

Nevertheless, the failed solution supplies:

- The finest-grid gamma used by G1.
- The finest-grid DeTurck vector used by G2.
- The finest-grid raw Einstein residual used by G2.
- Both reported refinement factors.

`run_valid` checks the finest-grid **background** residual, omitting the actual nonlinear convergence flag.

I independently replaced its nonlinear residual with `1e5`. The verdict remained `RUN_VALID=True`.

**Required correction:** Reject every unconverged nonlinear solution before calculating convergence or viability. Withdraw the three-grid convergence claim pending a successful finest-grid solve.

## C2 — The viable rows combine incompatible physical models

**Critical** — P:7–14, 437–459, 494–510, 1587–1659, 2108–2155, 2585–2635, 2773–2847. A:126–132, 457. C:491–547.

The physical Arch2 calculation correctly includes

\[
K(\sigma)=F^{-1}+\frac{4}{9\kappa_5}
\left(\frac{F_{,\sigma}}F\right)^2,
\qquad
U_E=(V+\Lambda_5)F^{-5/3}.
\]

The charged nonlinear calculation instead uses canonical sigma kinetics, the Stage-A potential and an additive cosmological constant.

| Parameter | Physical Arch2 | Charged nonlinear |
|---|---:|---:|
| \(\kappa_5\) | 0.00290025582359392 | 0.45 |
| \(\alpha\) | 0.0004900287003149208 | 0.30 |
| \(\ell_{\rm AdS}\) | 4097.073509091458 | 12.08223616972726 |
| Sigma kinetic coefficient | \(K(\sigma)\) | 1 |
| Potential | Arch2 CW, Einstein-frame transformed | Stage-A, modified lift |
| Localized matter | Stage-C Dirac sector | Introduced Q-ball |

In the nonlinear charged solver, \(F\) enters the BI action, its sigma variation and photon normalization. **It does not enter the sigma kinetic coefficient or gravitational background potential.**

Moreover, the Stage-A viable row borrows its confined EM and magnetic shear evidence from the Arch2 calculation.

Both PASS rows therefore assemble results from different actions and parameter preparations. Neither establishes a single physical Stage-C compact-body solution satisfying all six gates.

## C3 — Four must-fail control verdicts are predetermined

**Critical** — P:2849–2909, 3073–3075. J:899–957.

The control matrix explicitly assigns:

```python
c1_g1 = False
```

and assigns `G6=False` to four controls.

The verdict is then calculated as `KILLED_AS_EXPECTED` whenever any gate is false.

| Control | Hardcoded failure | Can its row survive? |
|---|---|---|
| Frozen slab | G1, G6 | No |
| Flat 5D | G6 | No |
| Unconfined Z4=1 | None | Yes |
| Uniform B0 | G6 | No |
| Metric throat | G6 | No |

I reversed each targeted measured control outcome independently. All four predetermined rows remained killed. Only the unconfined control became `UNEXPECTED_SURVIVAL`.

The separate `each_gate_falsified` check catches some reversed outcomes. However, G6 falsification is entirely hardcoded, and reversing the flat-control gamma to exactly 1 still leaves the entire run valid.

**Required correction:** Represent unevaluated gates explicitly and require failure of the designated independently measured discriminator for each control.

---

# 3. High findings

## H1 — T2 does not prove the frozen-slab contradiction

**High** — P:757–789, 1862–1876.

The symbolic test verifies the residual formula and checks that it is not identically zero as a symbolic expression.

That does not demonstrate incompatibility with all solutions satisfying the remaining equations.

The numerical calculation substitutes the **live** scalar-channel solution `s_chk` into the frozen residual. It never solves the frozen constraint

\[
S'=-2A'S-\frac23h_T'.
\]

Consequently, the reported `5256.173429229084` establishes failure of this substitution. It does not independently establish nonexistence of a constrained frozen solution.

Additionally, freezing \(\delta\sigma\) requires a specified gauge and consistent remaining metric degrees of freedom.

## H2 — T2 assumes the UV/IR answers and contains a Fourier-sign error

**High** — P:768–782, 1851–1860, 1915–1925.

The symbolic calculation inserts \(S=-2h_T/3\) and \(S=0\), then computes the corresponding ratios. The only Bessel limit check is a recurrence identity.

There is no symbolic derivation of the claimed limits, zero-mode normalization or real-space GT coefficients.

The comments at P:777–778 also have the wrong sign for the logarithm. With the script's Fourier convention, the positive real-space correction corresponds to

\[
\frac{\Phi(k)}{-4\pi G_4M/k^2}
=
1-\frac23(k\ell)^2\ln(k\ell)+\cdots,
\]

up to analytic terms, with the analogous \(1/3\) coefficient for \(\Psi\).

The numerical transform can still produce the correct positive correction. The advertised exact proof cannot be accepted.

## H3 — The 48×48 gamma overshoot is unresolved

**High** — P:2419–2435, 2774–2784. J:420–433, 464–477, 517–530.

The nominal extraction radii differ significantly between grids.

| Grid | Actual \(R_{74}\) | \(\gamma_{74}\) | Actual \(R_{125}\) | \(\gamma_{125}\) |
|---|---:|---:|---:|---:|
| 24² | 92.907189 | 0.937981 | 92.907189 | 0.937981 |
| 32² | 73.683328 | 0.965493 | 124.932324 | 0.977935 |
| 48² | 79.164500 | 0.970611 | 112.106106 | 1.051143 |

The 24² grid uses the **same cell** for both nominal radii.

At the failed 48² solution's outer sample:

\[
M_K/(G_4M)=0.9903168386825997,
\]
\[
M_{\rm MS}/(G_4M)=1.0409649174791957.
\]

The resulting overshoot is substantial. Its cause remains unresolved between nonlinear nonconvergence, derivative discretization, compactified boundary treatment and actual radial dependence.

G1 ignores this sample and imposes a one-sided lower bound at the other radius. A mutation to `gamma_inv=5.0` still passed.

A fixed-physical-radius refinement study is necessary.

## H4 — The alleged turning point and stability result are unsupported

**High** — P:2357–2408, 2485–2494, 2596–2602, 2803–2809, 3005–3008, 3070. J:675–721.

The successful neutral sequence ends at \(c_{\rm gm}=0.28\). The next attempted value is 0.45, with eight Newton iterations allowed and final residual `1.2069870951152901`.

The stdout statement

> static Q-ball fold above c~0.32 while slab stays unmelted

is a fixed string. No calculation at 0.32 appears in the script.

There is no continuation through a fold, Jacobian null-mode analysis, perturbation spectrum or dynamical stability test. The failed solution's sigma field is not retained to support the unmelted assertion.

More seriously, `run_valid` **requires** Newton failure at 0.45. Replacing it with successful convergence makes the run invalid.

The supported conclusion is limited to successful continuation through 0.28 and one unsuccessful attempt at 0.45.

## H5 — B07 shear healing uses a different observable

**High** — P:1446–1457, 2074–2087, 2462–2481, 2833–2836. A:574–580. B:1297–1303, 1472–1476.

Stage-C B07 defines the signed gravitational shear flux

\[
J_{\rm B07}(L)=e^{4\bar A(L)}\Delta W'(L).
\]

Probe 51 instead computes three different quantities:

- Magnetic dipole — \(r^2 B_{\rm eq}^2\).
- Uniform field — \(r^2\) multiplied by an array of ones.
- Charged body — an integrated absolute BI pressure anisotropy.

The magnetic calculation omits even the claimed bulk stress integral. The charged expression discards the sign and has no demonstrated relation to the gravitational boundary flux.

Localized electromagnetic stress decay is useful evidence, but it does not establish the B07 gravitational exterior matching condition.

## H6 — The BI regulator changes the equations without consistent stress

**High** — P:529–535, 1160–1184, 2613–2635, 2669–2674, 2841–2847.

The gauge residual contains the additional term

\[
\epsilon_{\rm reg}e^{2A}\Box A_0.
\]

No corresponding regulator stress or variation is included in the other equations. The conservation check sets the regulator to zero.

The comparison between \(10^{-8}\) and \(10^{-9}\) covers only \(c_{\rm gm}=0.02\), while the strong charged claim uses 0.12. The alternative run's convergence is not retained or gated.

Only the Coulomb difference enters G6. Replacing the stored gamma difference with 1 still passes.

The weak-run comparison supports limited numerical sensitivity of two observables. It cannot establish regulator independence of the strong coupled solution.

## H7 — T4/T5 overstate the exactness and coverage of their checks

**High** — P:879–944, 986–1001, 1122–1141, 1186–1215, 1263–1342. O:5–7.

Several advertised proofs are numerical evaluations at one prescribed jet.

Specifically:

- The principal symbol freezes the metric and first derivatives, then numerically evaluates the second-derivative coefficients.
- BI stress and scalar variations are compared after substitution at one point.
- The reported NumPy-versus-SymPy Einstein-DeTurck comparison uses `kap5=0`, disabling the matter contribution.
- The conservation comparison replaces the actual sigma potential with \(U=\sigma^2/2\).
- The conservation identity is evaluated off shell at one point, with zero regulator.

The determinant and radial NEC square are genuine symbolic identities. The remaining checks are valuable spot tests with narrower coverage.

## H8 — The throat theorem exceeds its demonstrated hypotheses

**High** — P:1353–1417, 2514–2550. J:54–59, 849–867.

The local weighted curvature identity is mathematically credible for the displayed diagonal metric and pointwise extremality condition.

The proposed global conclusion additionally requires:

- An admissible coordinate form and regular throat.
- Vanishing integrated bulk-boundary flux.
- Positive lapse and the appropriate weighted flare-out condition.
- NEC applicability to the actual matter content.

These are not established by the symbolic equality alone.

The numerical example imposes

\[
T_{kk}=-\frac{2e^{-2A}}{3\kappa_5r_0^2}
\]

and integrates that expression against the same warp factor used on the other side. The identity error is therefore an algebraic consistency check.

There is also a physical regularity problem. For the prescribed warped product \(R=\sqrt{r_0^2+l^2}\), the throat angular sectional curvature contains \(e^{-2A}/r_0^2-A'^2\), which diverges towards the decreasing-warp AdS end.

Retain the conditional integrated obstruction. Withdraw the general regular asymptotically-AdS throat certification.

## H9 — T7 misidentifies the nonlinear Komar mass

**High** — P:1423–1445, 2419–2434.

For the induced static metric

\[
ds^2=-e^{2a}dt^2+e^{2b}dr^2+R(r)^2d\Omega^2,
\]

the normalized Komar mass is

\[
M_K=R^2e^{a-b}a'.
\]

The implementation uses

\[
M_{\rm code}=R^2e^{2a}\frac{a'}{R'}.
\]

These agree when \(R'=e^{a+b}\), which is not a general condition for the computed induced metric.

The code's quantity is a useful areal-radius derivative of the redshift potential. Its linearized Schwarzschild and Tangherlini checks are consistent. Those checks cannot establish the claimed general nonlinear Komar identification.

The resulting ratio also requires an asymptotic weak-field interpretation before identifying it with a PPN parameter.

---

# 4. Medium findings

| ID | Finding | Evidence |
|---|---|---|
| M1 | **Incorrect fourth Riccati–Debye coefficient.** Substituting the expansion into \(xy'-y^2+\nu^2+x^2=0\) gives \(a_4=-(1-t^2)(25-531t^2+1547t^4-1105t^6)/128\). The script uses 526 and 1595. | P:1482–1503 |
| M2 | **Large-order, small-argument cancellation.** Computing `(y-nu)/x` loses precision when \(x\ll\nu\). The floor can conceal complete cancellation. The four benchmark points do not cover the smallest production arguments. | P:1473–1503, 1838–1840, 1856, 2683–2688 |
| M3 | **Weak-form normalization is internally consistent but weakly discriminating.** The zero-mode source, discrete mass and predicted \(G_4\) share the same quadrature. The near-unit weak ratio mainly checks this construction. | P:1770–1785, 1812–1827, 1851–1860 |
| M4 | **Filon accuracy is unquantified.** There is one 280-point logarithmic grid, no independent transform refinement and no convergence test for the GT correction itself. Gross amplitude mutations preserving gamma pass the gates. | P:1878–1925, 2777–2784, 2812–2819 |
| M5 | **The Schur split reintroduces cancellation.** The script reconstructs the large constant \(k^{-2}\) mode before applying `d1_e @ ht`. Differentiating `dh` directly would remove that unnecessary loss of precision. | P:1824–1837 |
| M6 | **Arch2 Newton termination is not certified.** The saved residual `2.2168833609115257e-13` exceeds the loop's `1e-13` stopping threshold. After exhaustion, the returned residual may describe the previous iterate. | P:1643–1685, 1730. J:118–127 |
| M7 | **The EM control changes its outer boundary condition.** The confined solve has a natural zero-flux outer boundary, while the unconfined solve adds a Dirichlet penalty. It also replaces \(Z_4F^{-1/3}\) with unity. The clear slope separation survives as evidence, with imperfect control isolation. | P:1966–1976, 2023–2026, 2056–2059 |
| M8 | **EM amplitude accuracy lacks independent discretization tests.** The finite radial Dirichlet boundary, artificial \(10^{-14}\) conductivity floor, first bulk cell sampling and dipole origin closure have no refinement study. | P:1973–1984, 2046–2049, 2067–2084 |
| M9 | **Fourth-order accuracy is not uniform across the conformal grid.** The outer second-derivative stencil uses five interpolation conditions, generally giving third-order local accuracy. Brane measurements use the first positive \(z\) cell without extrapolation. | P:236–259, 2221–2239, 2419 |
| M10 | **Strong-field Einstein accuracy lacks refinement.** At \(c=0.28\), the saved DeTurck norm is `0.006486690711848815` and the scaled raw Einstein residual is `0.03392058867256525`. The tiny Newton residual measures the modified equations. Neither strong-field quantity is adequately gated. | P:496–501, 543–553, 2803–2809. J:675–687 |
| M11 | **The mass normalization omits the disturbed slab contribution.** `rho_tot` includes the Q-ball and BI energy, excluding the change in sigma energy and gravitational binding. Consequently \(M_K/(G_4M_\rho)\) is a diagnostic with a model-dependent denominator. | P:554–562, 2415–2434 |
| M12 | **The flat control imposes the expected gamma.** `s_vec = -(2/3)*ht` forces \(\gamma=1/2\) identically. Its propagated tensor solution is meaningful, but it cannot independently test scalar-channel decoupling or the predicted ratio. | P:1791–1800 |
| M13 | **The linear source lacks an explicit confinement-force closure.** A static distributed dust source in a warped background generally has a nonzero transverse stress divergence proportional to \(A'\rho\). The probe needs to specify the compensating interaction or demonstrate the associated scalar exchange and remaining equations. | P:684–716, 1770–1785, 1830–1837 |
| M14 | **The NEC coverage is narrower than advertised.** T5 proves a particular radial null contraction for a purely electric BI field with \(f\ne0\). The nonlinear source is a Q-ball. The result does not establish NEC for the Stage-C Dirac sector or arbitrary simultaneous electromagnetic configurations. | P:850–865, 925–945, 572–578. A:457 |
| M15 | **Missing Stage-C reference fails open.** If the reference file is absent, fallback parameters are used and `sc_ok` remains true. Removing the cross-check in the mutation test left `RUN_VALID=True`. | P:1607–1616, 2563–2572, 3057–3059 |

### G4 and pole-subtraction assessment

I found no missing factor of two or \(4\pi\) in the weak-form tensor normalization. The half-domain source normalization and exterior Robin contribution give the expected

\[
G_4=\frac{3\kappa_5}{8\pi I_{\rm tot}}.
\]

The saved ratios are:

| Slab | `g4_ir_ratio` | `g4_ir_ratio_weak_consistent` |
|---|---:|---:|
| Stage-A | 1.0000000000103726 | 1.0000000000069624 |
| Arch2 | 1.000000000056115 | 1.0000000000069524 |

J:138–140, 208–210.

The Gaussian pole subtraction and analytic error-function restoration have consistent signs and normalization. The piecewise-linear Filon integral is also correctly formed. The outstanding question is numerical accuracy of the residual transform and independent recovery of the physical potentials.

---

# 5. Low findings and engineering hygiene

| ID | Finding | Evidence |
|---|---|---|
| L1 | Newton iteration counts can be overstated after line-search failure because the function returns `max_it` on early termination. | P:2392–2408 |
| L2 | The EM docstring states \(w_{\max}=800\), while execution uses 2000. | P:1948, 1959 |
| L3 | Timing-stripped hashes still depend on available worker count. Dependency versions and the Stage-C input digest are absent from provenance. | P:120–129, 2638–2642, 2691, 3078–3087 |
| L4 | Warning cleanliness is not established by saved stdout. The Bessel fallback can encounter nonfinite intermediate ratios before checking them. | P:1475–1478, 3094–3098 |
| L5 | Several abandoned derivation comments retain incorrect intermediate signs or formulas, complicating maintenance and independent verification. | P:758–770, 1479–1495 |

**Engineering checks that passed**

- Zero `ast.Assert` nodes.
- Zero direct RNG imports or random-number calls identified.
- Successful parsing and compilation with warnings promoted to errors.
- No explicit warning suppression identified.
- Deterministic job collection by named result keys.
- Exact script digest, payload digest and stdout reconstruction.
- Exact reconstruction of the saved P51C matrix.

Runtime determinism across independent executions remains unverified.

---

# 6. Results that remain scientifically useful

The audit does identify substantial valid work within narrower scopes.

| Component | Defensible conclusion |
|---|---|
| T1 | The displayed longitudinal-gauge decoupling and limiting exterior Bessel identities are internally consistent under their stated assumptions. |
| T3 | The magnetic dipole separation and radial \(1/r\) zero-mode identity are correct. |
| T4 | The non-diagonal geometric jet and BI Gauss comparisons are meaningful numerical implementation checks. |
| T5 | The purely electric determinant, stress structure and radial NEC perfect square are consistent, subject to positive determinant and subcritical BI conditions. |
| T6 | The conditional local weighted flare-out identity and Morris–Thorne reduction are useful analytical results. |
| Physical slabs | The archived Stage-C parameter and integral comparisons show excellent agreement with the corresponding discrete preparations. |
| Confined EM | The saved Coulomb and dipole slope separation provides meaningful evidence for a localized photon regime. |
| Nonlinear bodies | The converged 32² preparations demonstrate candidate static solutions of the modified Einstein-DeTurck–sigma–Q-ball system, subject to unresolved continuum and constraint checks. |

The physical Arch2 result at \(r=149.95289043274735\), with \(\gamma=0.5404365690286226\), is particularly important. It preserves the distinction between electromagnetic localization and the much longer gravitational crossover scale.

These calculations leave the independent derivation of two-mouth Newtonian free fall open.

---

# 7. Adversarial verdict tests

The following mutations were applied in memory using the actual P51C and `run_valid` code.

| Artificial change | Resulting `RUN_VALID` |
|---|---|
| Original saved payload | True |
| Finest nonlinear residual increased to \(10^5\) | True |
| Flat-control gamma changed to 1 | True |
| Finest-grid viable gamma changed to 5 | True |
| Stage-C cross-check removed | True |
| Strong neutral raw Einstein residual changed to 5 and xi to 10 | True |
| Arch2 ODE residual changed to 5 | True |
| Regulator gamma difference changed to 1 | True |
| Turning-point attempt changed to successful convergence | **False** |

These tests establish that the verdict logic accepts several scientifically unacceptable outcomes and explicitly rejects successful continuation of the presumed turning-point branch.

# 8. Final disposition

The minimum requirements for reconsideration are to enforce nonlinear convergence, separate physical and surrogate-action claims, replace predetermined control outcomes, correct the Komar observable, test the actual B07 condition, and establish the proposed fold independently of Newton failure.

### Finding counts

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 3 | 9 | 15 | 5 | 32 |

**Scope:** Independent source, mathematical, saved-data, provenance and executable verdict-logic audit of `probe51_v1`. Several restricted analytical identities and numerical observations remain useful. The joint Stage-C compact-body viability, nonlinear continuum convergence, strong-field stability, B07 healing and uniform must-fail certification remain unestablished.

VERDICT: UNRESOLVED