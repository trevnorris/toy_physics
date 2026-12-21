# Tier-1 Sprint 6A — Independent R2 physics audit

**The revised Monte Carlo kernels and corrected observables pass the mathematical audit. Gate 2 still fails the scientific audit because the saved results do not establish normalized equilibrium basin weights.** Two additional issues concern MBAR convergence and cross-gate RNG independence.

Reviewed the [revised script](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py), [saved results](research/substructure_gates/results/s6a_native_determinant_self_ordering.json) and [R1 audit](research/substructure_gates/reviews/audit_tier1_sprint6a_physics.md) against checkout `0a53c8f6b`. The S6A artifacts are uncommitted. I independently checked the algebra and recomputed the available summary statistics without rerunning the simulations.

## 1. R1 defect disposition

| R1 finding | R2 disposition |
|---|---|
| Single Haar realization and dimension mismatch | **Resolved** |
| Unconstrained TI interpreted as branch free energies | **Estimator replaced correctly. Equilibrium inference unresolved** |
| \(L=2\) core degeneracy | **Resolved for primary Gate 2 calculation** |
| Proposal unbiasedness and autocorrelation | **Improved, inconclusive** |
| Initialization and proposal RNG reuse | **Resolved within ensembles. Cross-gate collisions remain** |
| Inadequately mobile \(4^4\) control | **Improved. Preparation dependence remains explicit** |
| Gauge-dependent unwinding | **Resolved** |
| Configuration-wise Creutz logarithms | **Resolved** |
| Maxwell channel with vanishing linear response | **Resolved** |
| Missing fully Haar slab preparation | **Resolved** |

## 2. Gate 1 — PASS within conditional finite-box scope

The four independent realizations per dimension, periodic box-matched flat references, dimension-specific entropy factors and core-energy standard errors are correctly implemented ([lines 474–605](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L474)).

| \(a_{\rm cut}\) | \(g_{\rm Haar}^{4D}/g_{\rm Haar}^{5D}\) | 4D chord contrast | 5D chord contrast |
|---:|---:|---:|---:|
| 0.60 | 3.0980 | 18.1391 | 5.9833 |
| 0.45 | 2.4893 | 15.6581 | 5.5466 |
| 0.35 | 2.1509 | 15.5143 | 5.6669 |
| 0.30 | 2.0003 | 15.9765 | 5.8966 |
| 0.25 | 1.8622 | 16.9630 | 6.3071 |

The \(3.1\times\) enhancement applies specifically at \(a=0.60\). The dimensional contrast is physically important.

At \(a=0.60\), the conditional \(p=0.85\) thresholds are \(2608.685534415288\) in 5D and \(631.5480498899059\) in 4D. Consequently, the 5D entropy argument alone cannot designate \(N=750\) as a mandatory 4D failure.

The infinite-volume analytical floor remains sound under R1's assumptions. The sampled thresholds remain conditional estimates. Only the core Haar energies have reported SEs. The exterior differences, chord ratios and derived thresholds lack propagated uncertainties.

## 3. Gate 2 — Correct sampling algebra, failed equilibrium demonstration

### A. Detailed balance — PASS

Define

\[
B_k(p)=\frac{\kappa V}{2}(p-c_k)^2.
\]

Exchanging neighboring configurations gives

\[
\begin{aligned}
\Delta S_{\rm sw}
&=B_k(p_{k+1})+B_{k+1}(p_k)
-B_k(p_k)-B_{k+1}(p_{k+1})\\
&=-\kappa V(p_k-p_{k+1})(c_{k+1}-c_k).
\end{aligned}
\]

**The implemented swap sign and normalization are exactly correct.** The common native determinant cancels.

The Stage-1 proposal is reversible with respect to \(\beta_p S_W+B_k\). Its Stage-2 correction therefore satisfies

\[
\Delta S_{\rm eff}
=\Delta(NVg_U+B_k)-\Delta(\beta_pS_W+B_k)
=NV\Delta g_U-\beta_p\Delta S_W.
\]

The implementation correctly updates the incremental plaquette, includes the umbrella in Stage 1 and cancels it in Stage 2. The directional holonomy transformation preserves both proposal terms.

The native target contains zero additive Wilson action.

### B. MBAR equations — PASS. Numerical convergence — NEEDS FIX

The unbinned MBAR fixed-point equations, common-action cancellation, unbiased sample-weight formula and basin log-ratio are mathematically correct.

However, [lines 656–675](research/substructure_gates/tier1/s6a_native_determinant_self_ordering.py#L656) silently accept the final iterate after 1,500 iterations even if the \(10^{-11}\) convergence test never succeeds.

This is a genuine numerical defect in the reported estimator. Weakly connected windows can make ordinary MBAR fixed-point iteration extremely slow.

The saved JSON contains neither convergence flags nor residuals. Consequently, convergence of the full estimates and jackknife replicates cannot be verified. I cannot establish that these particular solves exhausted the iteration budget.

**Required fix:** Reject unconverged solves or explicitly mark their outputs invalid. Record the final residual and convergence status for every full and jackknife solve.

### C. Overlap and initialization — FAIL for quantitative basin weights

All seven \(3^4\) ensembles have **exactly zero** minimum observed adjacent swap acceptance and **exactly zero** minimum adjacent histogram overlap.

| \(3^4\) ensemble | MBAR \(\Delta f\) ± JK SE | UI minimum difference | Median swap rate |
|---|---:|---:|---:|
| 0.60/750 core | +0.686 ± 0.032 | +0.898 | 1.72% |
| 0.60/10000 core | −4.079 ± 0.330 | −4.818 | 3.51% |
| 0.60/10000 exterior | +0.638 ± 0.043 | +0.857 | 0% |
| 0.30/750 core | −0.553 ± 0.089 | −0.770 | 0% |
| 0.30/1500 core, cold | −2.032 ± 0.195 | −2.368 | 0% |
| 0.30/1500 core, Haar | −0.521 ± 0.034 | −0.636 | 3.51% |
| 0.30/1500 exterior | +0.802 ± 0.042 | +1.013 | 1.72% |

Zero empirical histogram overlap does not mathematically prove disconnected continuous distributions. Likewise, a zero observed swap rate alone does not invalidate MBAR. The relevant requirement is adequate sampled connectivity across the normalization problem.

That connectivity has not been demonstrated here. The cold-start minimum fitted Gaussian overlap is only \(7.866206424712945\times10^{-12}\).

The independent-start discrepancy is decisive:

| \(a=0.30,\ N=1500\) core | Cold initialization | Haar initialization |
|---|---:|---:|
| MBAR \(\Delta f\) | −2.0324681764053913 | −0.521321381891159 |
| Jackknife SE | 0.19501668664806254 | 0.03352494545441487 |
| Reweighted \(p\) | 0.9149112020581689 | 0.6864869958802107 |
| Mean \(p\) in \(c=0.94\) window | 0.9231409641386961 | 0.7990298495790252 |

The free-energy discrepancy is \(1.5111467945142323\), approximately **7.64 nominal combined jackknife SEs**. The SEs cannot account for the demonstrated preparation dependence.

Each primary window retains only 75 steps, divided into five blocks of 15. No autocorrelation or block-length convergence assessment establishes that those blocks are sufficiently independent.

**The saved assertion that Gate 2 establishes normalized finite-volume basin weights must be withdrawn.** This applies even before considering infinite-volume extrapolation.

### D. Umbrella Integration — Useful directional evidence

I independently reproduced all nine saved UI differences from the window means.

The exact equilibrium identity for the restrained free-energy density \(A(c)\) is

\[
\frac{dA}{dc}=\kappa(c-\langle p\rangle_c).
\]

The script integrates this force against the observed mean plaquette, using it as an approximate derivative of the underlying plaquette free-energy profile. That reconstruction requires additional narrow-window or local-distribution assumptions.

There are three limitations.

- UI uses the same trajectories as MBAR. It provides an independent calculation method, with shared sampling errors.
- A difference between reconstructed profile minima differs from the logarithm of integrated basin probabilities.
- Poorly sampled gaps and initialization dependence can bias the integrated force itself.

The agreeing signs across the preparations and volumes provide **preliminary directional evidence** for ordered-core preference and disordered-exterior preference at \(0.30/1500\). Neither method establishes the equilibrium sign conclusively with these data.

### E. Volume and proposal checks

The \(3^4\) primary calculation removes the specific \(L=2\) \(\pi\)-flux degeneracy. The \(2^4\) comparison retains that degeneracy and has zero minimum swap acceptance in both ensembles. Its matching signs are useful, with limited implications for volume scaling.

For the proposal check,

\[
\begin{aligned}
p_{b_p=0}&=0.945587114698194\pm0.001161761496662701,\\
p_{b_p=2.5}&=0.9424664609985325\pm0.00041649847160936187.
\end{aligned}
\]

The difference is approximately **2.53 nominal combined SEs**. Both chains share the same initial configuration. Empirical unbiasedness remains inconclusive. I find no corresponding detailed-balance error.

## 4. Gate 3 — Observable corrections PASS

**Closed Polyakov unwinding is correct.** The phase of the mean closed Wilson line is gauge invariant, and distributing its inverse phase uniformly along the direction preserves all plaquettes. The saved phase and spectral discrepancies are respectively \(3.122502256758253\times10^{-17}\) and \(5.551115123125783\times10^{-17}\).

**The Creutz estimator is corrected.** I reproduced every reported non-null value using

\[
\chi(2,2)=-\log\frac{\overline W_{22}\overline W_{11}}
{\overline W_{12}^{\,2}}.
\]

The joint delete-block jackknife retains loop correlations, and the three-SE guard correctly suppresses the Haar-exterior result.

| Preparation | Mean plaquette | Raw / unwound matches |
|---|---:|---:|
| 0.60/750 Haar core | 0.022403 | 0/4, 0/4 |
| 0.60/750 ordered core | 0.775975 | 4/4, 4/4 |
| 0.30/1500 Wilson core | 0.860878 | 4/4, 4/4 |
| 0.30/1500 perturbed-cold core | 0.956635 | 4/4, 4/4 |
| 0.30/1500 Haar exterior | 0.050087 | 0/4, 0/4 |
| 0.30/1500 ordered exterior | 0.684398 | 0/4, 0/4 |

The measurements establish configuration-level winding survival or destruction and strong finite-run preparation dependence. The \(0.60/750\) control still fails as a preparation-independent MUST-FAIL control.

The positive exterior probe mass \(4.23791827343186\) correctly explains trivial winding independently of confinement. Small plaquettes and \(W_{22}\) provide disorder diagnostics. They cannot establish asymptotic confinement from these short \(4^4\) trajectories.

**Additional RNG finding.** Initialization and proposal streams are separated within ensembles. However, Gate 3 proposal seeds `63002`, `63004` and `63006` duplicate Gate 2 window proposal seeds:

| Gate 3 seed | Gate 2 seed construction |
|---:|---|
| 63002 | \(62900+17(6)\) |
| 63004 | \(62800+17(12)\) |
| 63006 | \(62700+17(18)\) |

This prevents treating all cross-gate measurements as independently randomized confirmations. It does not invalidate their individual invariant measures.

## 5. Gate 4 — Corrected Maxwell channel PASS

The in-plane projection now has nonzero linear transverse response. For the imposed test field,

\[
A_1(x)=\epsilon(-1)^{x_0},
\qquad
F_{01}(x)=-2\epsilon(-1)^{x_0}+O(\epsilon^3).
\]

The saved relative error \(6.666665333925764\times10^{-7}\) agrees with the expected sine discretization correction.

I independently reproduced all four inverse-variance ratios.

| Preparation | Core plaquette | Exterior plaquette | Inverse \(F^2\) ratio |
|---|---:|---:|---:|
| Candidate uniform cold | 0.912344 | 0.451934 | 1.867748 |
| Candidate split | 0.917161 | −0.019796 | 1.662786 |
| Candidate uniform Haar | 0.066351 | −0.033531 | 1.225750 |
| Control uniform cold | 0.127612 | 0.147725 | 1.224038 |

The corrected channel supports a preparation-dependent, high-momentum fluctuation contrast. The uniform-Haar candidate is essentially indistinguishable from the control in this ratio.

The inverse variance is a useful stiffness proxy. An absolute Maxwell coupling, infrared photon, equilibrium localization and first-order nucleation barrier remain unestablished. Failure to nucleate during this short trajectory is consistent with a barrier and also with insufficient relaxation. No uncertainty is reported for the ratios.

The doubled-spinor algebra, homogeneous reduction, weighted staples and imposed-slab scope remain sound.

## 6. Final disposition

**Retain** the determinant algebra, native-measure kernels, conditional Gate 1 comparisons, corrected winding and Creutz observables, directional umbrella evidence and preparation-dependent slab contrast.

**Blocking findings**

1. **Gate 2 equilibrium overclaim.** Failed sampled connectivity and substantial independent-start disagreement preclude the claimed normalized equilibrium basin weights and calibrated precision.
2. **MBAR convergence defect.** The solver silently returns potentially unconverged iterates, including jackknife replicates.
3. **Cross-gate RNG collisions.** Three proposal streams are reused across Gates 2 and 3, limiting independent confirmation.

The first finding can be addressed by explicitly downgrading the present results to exploratory, preparation-dependent estimates. Quantitative equilibrium claims require demonstrated overlap, converged solves and independent-start agreement.

The parity-even trace still supplies no dynamical Chern–Simons inflow. The imposed slab establishes no autonomous wall formation. E06-2 remains PARKED.

**PHYSICS REJECTED / NEEDS FIX**