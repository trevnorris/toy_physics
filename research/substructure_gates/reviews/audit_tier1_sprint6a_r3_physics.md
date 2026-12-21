# Tier-1 Sprint 6A — Blind R3 physics audit

**The revised Monte Carlo kernels and MBAR equations pass. The remaining blocking issue is the scientific interpretation of Gate 2.** Numerical convergence has improved substantially, but the evidence still does not establish equilibrium basin weights.

Reviewed the [script](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py), [saved results](research/substructure_gates/results/s6a_native_determinant_self_ordering.json) and [R2 audit](research/substructure_gates/reviews/audit_tier1_sprint6a_r2_physics.md) against checkout `0a53c8f6b`. The S6A inputs are uncommitted. I independently checked the algebra and available summary statistics without rerunning simulations or performing tamper tests.

## 1. R2 blocking findings

| Finding | R3 disposition |
|---|---|
| MBAR numerical convergence | **Resolved computationally. Reporting incomplete.** |
| Gate 2 equilibrium inference | **Unresolved. Blocking.** |
| Cross-gate RNG collisions | **Resolved.** |

## 2. MBAR mathematics and numerical convergence

The [revised solver, lines 701–875](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L701), implements the correct convex objective.

Define

\[
D_n=\sum_k N_k e^{f_k-u_{kn}},\qquad
W_{kn}=\frac{N_k e^{f_k-u_{kn}}}{D_n}.
\]

Then

\[
\begin{aligned}
\mathcal L(f)&=\sum_n\log D_n-N^\mathsf Tf,\\
\nabla\mathcal L&=W\mathbf1-N,\\
\nabla^2\mathcal L&=\operatorname{diag}(W\mathbf1)-WW^\mathsf T.
\end{aligned}
\]

The implementation correctly fixes \(f_0=0\), restricts the gradient and Hessian to free coordinates, uses the restrained-force UI warm start, performs damped Newton corrections and verifies the gauge-fixed MBAR equations.

The unbiased weights \(1/D_n\) and basin free-energy density difference \(-\log(P_{\rm ord}/P_{\rm dis})/V\) are correct.

**All nine full solves pass both residual requirements at \(10^{-10}\).**

- Maximum relative gradient residual is `1.709565822238801e-13`.
- Maximum fixed-point residual is `1.7053025658242404e-13`.
- Minimum normalized, gauge-fixed Hessian eigenvalue is `0.0003487568717711364`.

Unconverged solves return null estimates. Failed jackknife groups suppress their associated SEs. I found no silent acceptance of unconverged estimates.

### Jackknife convergence

| Ensemble | Full | B=4 | B=5 | B=10 |
|---|---|---|---|---|
| 0.60/750 core | Pass | Pass | Pass | Pass |
| 0.60/10000 core | Pass | Pass | Pass | Pass |
| 0.60/10000 exterior | Pass | Pass | **Null** | Pass |
| 0.30/750 core | Pass | Pass | Pass | Pass |
| 0.30/1500 cold core | Pass | Pass | **Null** | **Null** |
| 0.30/1500 Haar core | Pass | Pass | Pass | Pass |
| 0.30/1500 exterior | Pass | Pass | Pass | Pass |
| \(2^4\) core | Pass | Pass | Pass | Pass |
| \(2^4\) exterior | Pass | Pass | Pass | Pass |

The failed ensembles have the following saved maximum jackknife residuals.

| Ensemble | Relative gradient | Fixed point |
|---|---:|---:|
| 0.60/10000 exterior | 1.8799635626010057e-9 | 3.623767952376511e-9 |
| 0.30/1500 cold core | 1.3346451055440412e-9 | 2.60854449152248e-9 |

All nine aggregate convergence flags agree with their residual maxima.

**Reporting qualification:** [Lines 1017–1063](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L1017) retain aggregate flags and maxima. The individual residuals, convergence flags and Hessian eigenvalues of the 171 delete-block solves are absent. Consequently, the header's claim of recording these diagnostics for every solve exceeds the saved evidence.

## 3. Gate 2 sampling and equilibrium

### Detailed balance — PASS

**Multi-scale proposals.** Each fixed-scale random-link Stage-1 kernel is reversible under its surrogate action. Its fixed powers remain reversible. The state-independent mixture with component-specific Stage-2 correction is valid.

The effective acceptance action is

\[
\Delta S_{\rm eff}=NV\Delta g_U-\Delta S_{\rm Wilson,prop}.
\]

The harmonic umbrella cancels correctly. The native target retains zero additive Wilson action.

**Dedicated holonomy moves.** The transformation

\[
U_\mu(x)\longmapsto e^{i\delta/L_\mu}U_\mu(x)
\]

preserves Haar measure and every plaquette. Uniform axis selection and symmetric angular increments supply the inverse proposal with equal probability. The determinant-only acceptance correction is exact.

This holds for Gate 2's four-step cadence, Gate 3's `hol_every` and Gate 4's five-step cadence, including its unequal fifth-direction extent.

**H-REUS swaps.** Every adjacent exchange uses the correct action difference

\[
\Delta S_{\rm sw}
=-\kappa V(p_i-p_j)(c_j-c_i).
\]

The four alternating passes preserve the joint target distribution. The composed deterministic sweep need not itself satisfy detailed balance. Its constituent reversible kernels establish stationarity.

### Connectivity — Improved, insufficient

Eight of nine ensembles have positive minimum observed adjacent swap rates.

The \(3^4\) **0.30/750 core** retains a zero-swap edge. Three ensembles have zero minimum adjacent histogram overlap.

- 0.60/10000 core
- 0.30/750 core
- 0.30/1500 Haar core

Zero empirical histogram overlap alone cannot establish mathematical disconnection. Positive swap counts likewise cannot establish adequate equilibrium sampling.

Replica spans and swap counts include warm-up. No replica traverses its full ladder. The maximum recorded span is 17 window intervals.

### Independent-start convergence — FAIL for equilibrium inference

At \(a=0.30,\ N=1500\):

| Quantity | Cold | Haar |
|---|---:|---:|
| MBAR \(\Delta f\) | −2.129174233635863 | −2.680258613890371 |
| B=4 SE | 0.15058101330533383 | 0.09640457045794353 |
| B=5 SE | Null | 0.08529399803983324 |
| Reweighted plaquette | 0.9154415077855776 | 0.9298815115965093 |

The difference is `0.5510843802545078`, corresponding to **3.082173549804009 nominal combined B=4 SEs**.

The saved `converged_both=true` establishes numerical solver convergence only. The missing cold B=5 SE prevents the default statistical comparison.

Both preparations favor the ordered basin directionally. Quantitative equilibrium agreement remains unestablished.

### Autocorrelation and uncertainty

Each window retains 100 steps. The B=4, 5 and 10 jackknives therefore use blocks of 25, 20 and 10 steps.

The largest reported plaquette \(\tau_{\rm int}\) is `16.73674477834274`. The estimator truncates at the first nonpositive autocorrelation or the automatic window threshold. Slow modes can remain underestimated.

Six of eight comparable B=4 basin SEs exceed their B=10 counterparts. The saved results demonstrate block-length sensitivity without establishing an uncertainty plateau.

Synchronous block deletion across windows is appropriate. The resulting SEs remain conditional finite-run diagnostics.

### Proposal independence and UI

The actual proposal comparison uses \(\beta_p=0\) and **2.0**, despite the header saying 2.5.

I independently reproduced both nominal discrepancies.

- Plaquette \(z=1.1927837304722917\).
- Native energy \(z=0.7593872166945294\).

This is reassuring local agreement between independent ordered preparations. It cannot establish global equilibration.

I also reproduced all nine UI differences from the saved window means. The directional agreement is useful, although UI shares trajectories with MBAR and compares reconstructed profile minima rather than integrated basin probabilities.

### Remaining blocking scope error

The [script header](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L69) still explicitly claims established normalized finite-box basin weights and describes the holonomy barrier as resolved.

The [saved scope boundary](research/substructure_gates/results/s6a_native_determinant_self_ordering.json#L16) includes `all_mbar_connected=False`, but its surrounding language implies conditions that the implementation does not enforce. The aggregate test also omits independent-start agreement.

**Required correction:** Describe Gate 2 as exploratory, preparation-dependent finite-volume MBAR estimates with explicit numerical convergence diagnostics, incomplete sampled connectivity and uncalibrated equilibrium uncertainties.

The existing results can support that narrower claim without another simulation.

## 4. RNG independence — PASS

I independently enumerated the seed constructions.

| Gate | Registered PCG64 seeds |
|---|---:|
| Gate 1 | 9 |
| Gate 2 | 686 |
| Gate 3 | 15 |
| Gate 4 | 9 |
| **Total** | **719** |

All 719 are distinct.

The four calls to `s5b.thermalize_u1_4d` register their seeds at [line 1421](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L1421) before the [S5B PCG64 constructor](research/substructure_gates/tier1/s5b_flux_ward_and_rough_chiral_survival.py#L89).

The R2 cross-gate seed reuse is resolved.

## 5. Gates 1, 3 and 4

### Gate 1 — Conditional pass with an SE qualification

The box-matched comparisons, dimensional entropy factors and analytical floor remain sound within their assumptions. I reproduced all ten reported chord contrasts and conditional thresholds.

The exterior difference SEs are correct.

The new nonlinear SEs have a minor estimator mismatch. The reported central values use ratios of means and reciprocals of means, while the SEs use the scatter of per-realization ratios and reciprocals divided by \(\sqrt4\).

These are reasonable approximations for small fluctuations. Exact consistency would require jackknifing the reported estimators themselves or applying covariance-aware error propagation.

The four Haar draws support conditional finite-box estimates. They cannot establish an exact phase boundary or mandatory 4D failure at \(N=750\).

### Gate 3 — PASS within configuration-level scope

Closed Polyakov phase removal, valence spectral-flow counting, ensemble-ratio Creutz estimation and joint block deletion are mathematically sound.

I reproduced every saved winding match count and guarded Creutz ratio.

The 0.60/750 control gives **0/4 versus 4/4** matches from Haar and ordered preparations, respectively, both raw and unwound. Preparation dependence remains decisive.

The positive exterior probe mass `4.23791827343186` forces trivial winding independently of confinement. Neither the short trajectories nor the Creutz measurements establish asymptotic confinement.

### Gate 4 — PASS within imposed-slab scope

The doubled-spinor commutator, homogeneous reduction, weighted staples and transverse Maxwell response are correct.

I reproduced all four inverse-variance ratios.

| Preparation | Inverse \(F^2\) ratio | Five-block JK SE |
|---|---:|---:|
| Candidate cold | 2.2665555878907844 | 0.05571460672197283 |
| Candidate split | 4.028611260076684 | 0.46834779957324213 |
| Candidate Haar | 1.6041485211672475 | 0.04422721595105433 |
| Control cold | 1.2059223565282153 | 0.13411465097233174 |

The five contiguous 14-step deletions correctly preserve channels and layers together, recenter the covariance and recompute nonlinear ratios and correlations.

The SEs describe within-run variation. The substantial preparation dependence limits interpretation to an imposed-slab, high-momentum fluctuation contrast. Inverse variance remains a stiffness proxy.

No autonomous wall formation, infrared photon dispersion or equilibrium localization is established.

## Final disposition

Retain the native-measure kernels, converged MBAR fits, conditional Gate 1 comparisons, configuration-level winding results and preparation-dependent slab diagnostics.

The real parity-even determinant supplies no parity-odd Chern–Simons inflow. No independent dynamical input for two-mouth Newtonian free fall follows. **E06-2 remains PARKED.**

The workspace rejected the approval request to save a separate audit file. This response contains the completed review. No files were modified or committed.

**PHYSICS REJECTED / NEEDS FIX — Gate 2 equilibrium and reporting claims. The Monte Carlo kernels, MBAR algebra, numerical rejection safeguards and RNG separation pass. Clearance is limited to exploratory, preparation-dependent finite-volume diagnostics.**