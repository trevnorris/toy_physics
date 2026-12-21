# Round 2 adversarial physics audit — S7B

The revision resolves the substantive Round 1 objections **within the conditional numerical screen**. Several qualifications remain essential to its physical interpretation.

Reviewed the [revised script](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py), [fresh JSON](research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json), and [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint7b_physics.md). All three are untracked at HEAD `c0bd8abcf`. I independently reconstructed the saved arithmetic and checked the analytic definitions without replaying the simulation.

## 1. Gate 1 — barrier maxima and constant shift

| Check | Round 2 finding |
|---|---|
| Flat barrier | **Pass.** All 12 rows satisfy \(P_{\rm flat}>g_{\rm flat,inv,max}\). The smallest positive margin is `1.8548328574018863e-08`. |
| Haar barrier | **Pass as sampled.** Nine inverted-region points and eight additional exterior points are included. |
| Sharpened hierarchy root | **Pass.** \(r_*=99.83372106236787\), giving \(R_{\max}=399.99999999999943\). |
| Constant shift | **Pass.** All 12 saved shifts reproduce the corrected formula exactly in the arithmetic check. |
| Shifted hierarchy | **Pass.** All four positive shifts reproduce 400 within \(1.5\times10^{-12}\). The remaining eight already exceed 400 without shifting. |

The [revised implementation](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L638-L676) correctly imposes

\[
\frac{P+C}{J-C}\ge r_*
\quad\Longrightarrow\quad
C_{\min}=\max\left(0,\frac{r_*J-P}{1+r_*}\right).
\]

The canonical \(a=0.30\) row now gives `C_shift_needed_for_R400 = 0.006844336694912687` and `D_zeros_exact_shifted_R400 = 1.2133689792504512`.

**Remaining qualification.** The flat search stops at \(\min(v_{\rm fl},6)\), and the Haar search at \(\min(v_h,5)\). These truncate four and seven rows respectively. The Haar maximum remains grid-sampled. Consequently, the reported hierarchy ceilings and minimum shifts are conditional numerical estimates. A rigorous global barrier maximum has not been established.

## 2. Coexistence and asymptotic physics

**The principal Round 1 objection is resolved.** The JSON separates the two field-window roots from `y_coex_asymptotic_exact`, and its [scope statement](research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json#L9) explicitly distinguishes four-draw quenched Haar averages from live free energies.

One mathematical subtlety remains. At \(y_b=\sqrt{1.5}\), the leading bulk fermion and scalar asymptotics cancel, but the negative 2% core scalar contribution survives. Writing \(t=\sqrt{1.5}|\phi|\), the normalized finite-background traces give

\[
g(\phi)\sim-0.02\,4K_0(2at)
\qquad (|\phi|\rightarrow\infty).
\]

Thus the negative tail extends to **equality**. The saved \(\sqrt{1.5}\) is the exact asymptotic exponential-rate threshold. Interpreting its field name as an exact global coexistence coupling would be incorrect.

The spline-based Yukawa tuning and restricted exterior polishing also remain approximate. Across the eight targeted rows, the largest relative departure from \(J=10^{-5}\) is approximately **0.1782%**. This is acceptable for the stated screen.

The uniform-floor, interpolated Haar and mixed shifted-profile widths retain their Round 1 assumptions. The largest uniform-floor width remains `6.9916387902011286`.

## 3. Gate 2 — connected stiffness and statistical scope

**Pass.** All 16 saved stiffness rows reconstruct from their curvature and variance components within `8.673617379884035e-19`. All saved field-distance integrals reproduce using the stated negative-value clipping.

The [Haar-start anomaly](research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json#L637-L661) at \(a=0.30,N=1500,\phi=1.30\) is correctly disclosed.

| Observable | Saved value |
|---|---:|
| \(K_{\rm AP5,21}\) | 0.00041378335805496164 |
| \(K_{\rm quench,21}\) | 0.0006223683332584607 |
| \(K_{\rm conn,21}\) | 0.007545566064288493 |
| Jackknife SE | 0.0027549389228862004 |
| \(K_{\rm conn,10}\) | −0.0036632335611909593 |

The enhancement is **12.124× quenched and 18.236× AP5**, consistent with the rounded scope statement. It arises from

\[
K_{\rm conn,21}-K_{\rm quench,21}
=\frac{v_{q_1}-v_{q_2}}{2},
\]

independently of the uniform-mode variance.

The cold/Haar plaquettes at \(a=0.30,\phi=0.70\) remain `0.9162902016229054` and `0.10448415866316418`. The revised non-equilibration qualification is warranted.

Every row contains 25 Hessian samples. Five short jackknife blocks cannot establish reliable equilibrium uncertainties or eliminate autocorrelation bias. The nonzero-momentum secant also retains finite-momentum dispersion. **No exclusion of unrestricted equilibrium interacting stiffness follows.**

## 4. Residual scope defects

The script still contains three overstatements worth correcting:

- [Lines 15–37](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L15-L37) describe exact coexistence, an unused \(10^{-4}\) target and strictly reversible composite MC. Only the individual update kernels have established reversibility.
- [Lines 344–345](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L344-L345) incorrectly require uniform gauge curvature to vanish on a finite torus. The implemented holonomy-subtracted EM observable remains well-defined.
- [Lines 748–755](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L748-L755) overstate the separation of true gradient stiffness from finite-volume susceptibility. Removing explicit \(v_0\) dependence does not establish the infrared coefficient.

These qualifications do not invalidate the corrected numerical screen. The revised JSON is more physically accurate than the script's introductory claims.

**PHYSICS SCOPED CLEAR — Gate 1 sampled barrier and consistent-shift arithmetic, field-windowed coexistence and conditional ordered-width screen, and Gate 2 preparation-dependent finite-box estimators. Global coexistence, rigorous interacting width ceilings and unrestricted equilibrium infrared stiffness remain unresolved.**