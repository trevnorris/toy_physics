# Blind adversarial physics review — S7B

**Two substantive Gate 1 problems and one important Gate 2 qualification.** The numerical screen remains informative, but its claimed hierarchy ceilings and exclusion of interacting stiffness enhancement require revision.

Reviewed the [script](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py), [JSON](research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json), and relevant S6A and S5A operator implementations. Both S7B files are untracked at HEAD `c0bd8abcf`. I independently checked the saved arithmetic and analytic definitions. Fresh guarded numerical spot checks were unavailable because host execution approval failed.

## 1. Gate 1 — hierarchy and width

| Check | Finding |
|---|---|
| Sharpened hierarchy integral | **Pass.** The antiderivative gives \(\arctan(1/\sqrt r)/\sqrt r-\frac12\log(1+1/r)\). Saved quadrature error is `4.121147867408581e-13`. |
| Folded AP grids | **Pass.** Sign folding and permutation multiplicities are correct for the even lattice sizes used. The AP12 cross-check uses \(6^5\) sign-reduced points. |
| Ordered scalar stiffness | **Pass.** Correct divided differences, doubled bulk commutator vertex, chiral vertex and normalized curvature subtraction. Periodic \(2^4\times6\) FD relative discrepancy is `1.272887046879263e-06`. |
| AP24 field distance | **Pass as numerical quadrature.** `0.18080884327120972`, consistent with the stated reference. |
| AP12 EM contrast | **Qualified pass.** `55.48676528761175` versus S5A's `55.48302990845111`. The difference has a physical operator-definition explanation below. |

### Major — coexistence roots are field-window dependent

[Lines 582–617](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L582) minimize over \(1.6\leq\phi\leq12\). For \(y_b^2>1.5\), the positive bulk fermion contribution decays faster than its negative scalar partner at large field. The chiral fermion decays faster still. Consequently,

\[
g(\phi)\longrightarrow 0^- \qquad (|\phi|\to\infty).
\]

This applies to both flat and finite Haar backgrounds. Several reported coexistence roots exceed \(\sqrt{1.5}\), including both \(a=0.60\) roots. They therefore cannot establish global zero-depth coexistence over unrestricted field space.

**Spline bias:** The spline interpolates the averaged chiral trace. Final reported exterior energies use direct diagonalizations, so they contain no direct interpolation error. However, the Yukawa roots themselves use the spline, and exact polishing searches only within \(v_{\rm spline}\pm0.15\). Indirect location and root bias remain possible. The negative-depth target rows are considerably better supported than the zero-depth roots.

### Major — reported ceilings and required shifts

- Every saved `P_bar_flat` is smaller than its corresponding `g_flat_inv_max`. The sampled barrier misses even a known lower bound on its maximum. Since the hierarchy ceiling increases with \(P/J\), these sampled ceilings are numerically underestimated.
- [Lines 660–663](research/substructure_gates/tier1/s7b_coexistence_and_stiffness_screen.py#L660) use \(C=J-P/100\). A constant shift also raises the barrier. For \(R_{\max}(r_*)=400\), the consistent threshold is
  \[
  C_{\min}=\max\left(0,\frac{r_*J-P}{1+r_*}\right).
  \]
  The present prescription slightly overstates the required shift and understates shifted width.
- The four-draw Haar mean estimates a quenched potential. The live free energy involves \(-\log\langle e^{-NVg}\rangle/(NV)\). Their coexistence conditions need not coincide.
- The width integrand is correct under its assumed positive local potential and stiffness. The 33-point trapezoid, nine-point interpolated Haar profile, uniform core floor and mixed flat/Haar shifted profile are conditional estimates. The script establishes neither a uniform all-field floor nor a rigorous interacting width ceiling. The selected \(N_{\rm ref}\) values are assumptions, particularly consequential because the floor decreases with increasing \(N\).

The largest reported uniform-floor width is `6.9916387902011286`. The sampled ordered-width obstruction is credible within those assumptions.

**EM qualification:** A uniform flat connection on a finite torus changes its holonomy. Gauge invariance does not require its curvature to vanish. S7B subtracts that curvature, whereas [S5A](research/substructure_gates/tier1/s5a_spin_wilson_ti_and_warped_closure.py#L230) includes the contact term directly. The close contrast agreement is genuine, but the two observables differ slightly.

## 2. Gate 2 — live compact-link stiffness

**Estimator and target pass.** The free-energy Hessian, cosine normalization, momentum denominators \(1,2\), AP5 construction and five-block delete-one jackknife formula are correct. The Wilson proposal correction has the correct sign, leaving zero additive Wilson action. The separate symmetric holonomy moves preserve the same target. Their scheduled composition preserves stationarity, although strict reversibility of the composite update is not guaranteed.

All 16 saved stiffness rows reconstruct from their curvature and variance components within `8.673617379884035e-19`. The half-step checks are encouraging but cover only AP5 at \(\phi=0.70,q_1\).

### Major qualification — a large connected enhancement actually appears

At \(a=0.30,N=1500,\phi=1.30\), Haar start, [JSON lines 613–638](research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json#L613) give

| Quantity | Value |
|---|---:|
| \(K_{\rm AP5,21}\) | 0.00041378335805496164 |
| \(K_{\rm quench,21}\) | 0.0006223683332584607 |
| \(K_{\rm conn,21}\) | 0.007545566064288493 |
| Jackknife SE | 0.0027549389228862004 |

That is **12.12× quenched and 18.24× AP5**, entirely independent of \(v_0\), because
\[
K_{\rm conn,21}-K_{\rm quench,21}=(v_{q_1}-v_{q_2})/2.
\]

The separation successfully diagnoses this effect. It cannot exclude large connected enhancement.

Only 25 Hessian measurements support each estimate. Autocorrelation biases sample variances, and five short blocks do not establish reliable equilibrium uncertainties. Cold/Haar plaquettes at \(a=0.30,\phi=0.70\) are `0.9162902016229054` and `0.10448415866316418`. Preparation dependence is overwhelming. Negative stiffness estimates are also clipped when integrating field distance.

Finally, the nonzero-momentum secant removes explicit zero-mode contamination but retains finite-momentum dispersion. It cannot establish the infrared gradient coefficient.

## 3. Defensible conclusion

The ordered-profile screen disfavors simultaneous hierarchy and width closure at the sampled parameters. Cold-start measurements show no comparable large stiffness enhancement. The Haar-start connected anomaly, unrestricted coexistence condition, equilibrium stiffness and interacting width remain unresolved.

**PHYSICS REJECTED / NEEDS FIX — Gate 1 global coexistence and quantitative ceiling claims, and any Gate 2 exclusion of large connected enhancement. The ordered operator algebra, MC target and finite-box estimator definitions are scoped clear.**