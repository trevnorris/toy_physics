VERDICT: SCOPED CLEAR

**Scope.** Blind, read-only physics audit of the revised S19N script, saved JSON, R2 report, and relevant S16N/S18N operator conventions. I checked the mathematical construction and independently checked arithmetic and sign conditions in the saved results. I did not rerun the numerical calculation. No files were modified.

## R2 disposition

| R2 finding | Severity | R3 disposition |
|---|---|---|
| G3 five-graviton dispersion roots | Major | **Resolved** for the reconstructed numerical Hessian, subject to the precision qualification below. |
| G3 finite-torus conformal control | Minor | **Resolved.** |
| G2 convergence evidence and stale exponent | Minor | **Resolved** for the tested \(N=64,\ q_+\) preparations. |

## 1. G3 dispersion and polarization

[Script lines 1240–1367](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py#L1240) · [JSON lines 899–1072](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json#L899)

The five-lag decomposition is mathematically valid. Grouping the linearized edge responses by physical time displacement gives

\[
H(\omega,\mathbf k)=\sum_t e^{i\omega t}
\left[H_{R,t}(\mathbf k)+\tfrac12H_{F,t}(\mathbf k)\right].
\]

The spatial phases, Lorentzian vertex-displacement operator, frequency-dependent gauge projection and \(A_2/(2k)\) fan Hessian normalization are consistent.

| Saved diagnostic | Axis | Diagonal |
|---|---:|---:|
| Time lags | 5 | 5 |
| Direct decomposition error | 6.359979351314099e-09 | 6.088793131602367e-09 |
| Negative inertia, \(0.99\to1.01\) | 6 → 1 | 6 → 1 |
| Minimum speed | 0.9990560578567095 | 0.9984954395808958 |
| Maximum speed | 1.0015108690841181 | 1.001756136620005 |
| Maximum absolute root residual | 2.01353626367455e-15 | 3.3889523231869803e-15 |
| Correct tight sign brackets | 5/5 | 5/5 |
| Minimum root-vector singular value | 0.8899477500525238 | 0.8885353078431151 |
| Minimum TT principal cosine | 0.9999975657193458 | 0.9999961674982326 |

Ordered Hermitian eigenvalues are continuous through branch exchanges. Brent refinement therefore resolves R2's branch-interpolation objection. All ten roots have actual projected eigenvalue evaluations and opposite signs at \(c_r\pm10^{-8}\).

The TT construction correctly spans the five traceless symmetric polarizations in the three-dimensional spatial transverse complement. Midpoint edge embedding, gauge projection, QR orthonormalization and principal-angle comparison are appropriate. The singular values establish five independent numerical polarization vectors in each direction.

**The five near-unit-speed TT-like crossings are supported in both tested directions.**

## 2. G3 finite-torus conformal control

[Script lines 1425–1455](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py#L1425) · [JSON lines 1116–1151](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json#L1116)

The integer lattice covector and \(k_{\rm cart}=B^{-1}k_{\rm lat}\) correctly implement the skew-torus convention. Both TT basis vectors are orthonormal and perpendicular to the Cartesian momentum.

| \(N\) | Conformal quotient | TT quotient | Negative modes |
|---|---:|---:|---:|
| 8 | -0.04973110848855884 | 0.03657537882153813 | 1 |
| 16 | -0.014445168048773443 | 0.00903004898003756 | 1 |

Both periodicity errors are `2.4492935982947064e-16`. The finite-torus interpretation is justified. The reflected-kernel site-RP question remains explicitly open.

## 3. G2 three-step convergence

[Script lines 862–906](research/substructure_gates/tier1/s19n_ir_torus_scaling_and_lorentzian_fan.py#L862) · [JSON lines 506–575](research/substructure_gates/tier1/results/s19n_ir_torus_scaling_and_lorentzian_fan.json#L506)

Both Richardson formulas correctly cancel the leading quadratic error in \(W\) and \(b\) before evaluating the nonlinear exchange.

| Diagnostic | Scalar | Hinge |
|---|---:|---:|
| \(W\) difference ratio, ideal \(5/3\) | 1.6140087971107047 | 1.63821716689195 |
| \(b\) difference ratio, ideal \(5/3\) | 1.666693382503792 | 1.66689697817676 |
| Relative Richardson-pair disagreement | 0.005385785176338387 | 0.020411454698966738 |
| Ward ratio \(8/4\), ideal 4 | 4.000057549337438 | 4.000392387014447 |

The evidence supports leading \(O(h^2)\) truncation at the tested steps. The two Richardson estimates share the middle measurement, so their agreement is a consistency check. The corrected docstring exponent agrees with `2.012185498993646`.

## Remaining qualifications

**Minor — Root precision.** The \(10^{-8}\) brackets certify crossings of the reconstructed finite-difference operator. They do not establish that accuracy for the underlying exact Hessian. At the axis null momentum, corresponding direct and lag-reconstructed eigenvalues differ by up to `1.116576420289986e-10`, exceeding the tight-bracket eigenvalue magnitudes. The broader speed interval remains well supported. Interpret `UNIT_SPEED` as near-unit speed within the stated tolerance.

**Minor — Gram-floor rounding.** The introductory docstring states any floor below `0.26795`. The actual saved minimum is `0.26794919243112175`. The rigorous condition is a floor strictly below the latter value, as correctly expressed in the JSON scope note.

**Bottom line.** No remaining Major physics finding. I found no new sign, normalization or factor error. Clearance covers the stated finite-momentum dispersion, finite-torus conformal control and tested quadrature convergence evidence. Exact luminality, global spectral stability, hard-relaxed Lorentzian constraints, site-RP and unrestricted continuum universality remain unestablished.

**Revision inspected:** `969d10f563040d07479e2136681168e5902e526e` with the supplied untracked S19N script and JSON. No commits made.