# S21A Round-2 independent physics audit

**The two principal R1 mathematical defects are fixed.** The revised results support the conditional tension–mobility conflict in the tested local-density model. Three remaining physical interpretation defects prevent full clearance.

I checked the derivations, saved measurements and successful guarded execution records. An independent numerical cross-check was blocked by a failed execution approval request. I did not bypass the guard or modify either artifact.

References below use [PY](research/substructure_gates/tier1/s21a_smooth_conversion_live_vacuum_and_tilted_cones.py), [JSON](research/substructure_gates/tier1/results/s21a_smooth_conversion_live_vacuum_and_tilted_cones.json) and the [R1 audit](research/substructure_gates/reviews/audit_tier1_sprint21a_physics.md). All three are untracked at HEAD `1de787156`.

## G1 — Conversion, stress and tilted cones

**R1 corrections verified.** The replacement numerator simplifies exactly to \(2(1-y_L^2y_R^2)\), yielding the required occupation \((1-y_Ly_R)/2\). The tilted probes consume this corrected profile. (PY 382–396.)

- The recomputed \(v_{F,t}\) sequences are \(0.988298\to0.997150\to0.999292\) and \(0.985313\to0.996451\to0.999121\), consistent with second-order convergence. Finite fermion gaps remain explicit.
- All four continuum BVPs succeed, including both \(b=0.25\) preparations. The largest first-integral residual is \(6.2977401071862\times10^{-14}\).
- The uniform periodic-bend coefficient \(0.25887215636621885\) agrees with the analytic \(0.2589931049810458\) at the reported resolution. The quadratic bend scaling, linear nonconformal throat splitting and exact conformal cancellation are correctly distinguished.

(JSON 158–175, 324–414, 424–488.)

## G2 — Inhomogeneous compact-gauge vacuum

**The registration defect is resolved.** The forward difference now satisfies \((DA)_i=A_{i+1}-A_i\). Both TE stiffness and TM kinetic operators use the corresponding forward-link material coefficient. The bond reflection \(i\mapsto N-2-i\pmod N\) is correct. (PY 528–564, 607–608.)

| \(b\) | Arithmetic total tension | Geometric total tension |
|---:|---:|---:|
| 2.00 | +12.576738 | +12.198697 |
| 1.00 | +7.413485 | +6.742263 |
| 0.50 | +4.821405 | +2.905210 |
| 0.25 | +3.372130 | +0.089230 |
| 0.10 | +3.123126 | −0.762725 |

All ten saved rows have even ordered-site counts, reflection errors below \(10^{-10}\), and fixed-point differences below \(10^{-10}\). The largest difference is \(9.690692692743141\times10^{-12}\). Both \(b=1\) transverse-size comparisons pass, with relative differences \(7.452611713327278\times10^{-6}\) and \(8.13736454399526\times10^{-6}\). (JSON 495–625.)

The arithmetic/geometric distinction, Gaussian spinodal \(c=e^{-2}\), variational crossing \(c=e^{-1}\), and independent-rotor qualification are physically sound. The midpoint-shifted \(12^4\) Wilson grid removes the zero-momentum cusp and permits smooth derivatives across \(s=0.5\).

Two minor reporting corrections remain. PY 35 retains obsolete Wilson excesses, while JSON 711 and 716 give \(0.04293450734153481\) and \(0.02081538766026725\). PY 654 and 717 still describe the removed cusp.

## G3 — Backreaction and dressed photon

**The R1 derivative, saddle, continuum and widened-branch corrections are verified.**

The 2001-point spline errors at \(s=0.4\) are \(3.4861002973229915\times10^{-14}\), \(5.64753133147633\times10^{-10}\), and \(1.1742067123066136\times10^{-6}\) for the value and first two derivatives. The coupled Hessian includes both chain-rule contributions, with directional FD error \(2.4625222877140293\times10^{-9}\). (PY 702–804, JSON 724–729, 762–765.)

| Preparation | \(T_{\rm unloaded}\) | \(b_{\rm eff}\) | \(K/K_D\) |
|---|---:|---:|---:|
| Bond, \(a=1\) | 0.700859 | 0.501320 | 2,163,905 |
| Bond, \(a=0.5\) | 1.148823 | 0.257919 | 370,883 |
| Bond, \(a=0.05\) | 1.803619 | 0.141944 | 50.0468 |
| Fixed-potential continuum | 1.806776 | 0.139499 | — |
| \(35t_f,\ b=1\) | 17.056017 | 0.521597 | 143.751 |
| \(35t_f,\ b=2\) | 19.637859 | 0.876777 | 1.03775 |

The site saddle has two negative eigenvalues near \(-64.66012\), with null stiffness and frequency. The continuum BVP succeeds with residual \(1.3781615848529327\times10^{-9}\). The widened branch retains \(\omega_0^2=2.5947687311455053\times10^{-6}\), correctly described as reduced pinning. (JSON 732–869.)

### Remaining substantive defects

**1. The coarse-grid reported breathing frequencies lack physical identification.** PY 834–858 selects the largest width overlap among only the first six eigenvectors. Strong pinning moves the width response outside that low-frequency sector.

The saved values themselves establish the problem. The selected pole's fraction of static width compliance is

\[
f_b=\frac{Z_b K_{\rm free}}{\omega_b^2}.
\]

At \(a=1\) this is approximately \(2.08\times10^{-5}\), and at \(a=0.5\) approximately \(1.28\times10^{-4}\). Thus the reported `omega_b` accounts for only about \(0.0021\%\) and \(0.0128\%\) of the respective static responses. (JSON 732–765.)

Identify the dominant width-response pole over the full spectrum and report its compliance share, or explicitly label these frequencies as low-sector candidates. The full spectral static stiffness remains supported.

**2. The dressed-photon percentage uses the wrong denominator.** PY 61–62 claims that \(c_y\) is 15.7% below bare Wilson \(v_{F,t}\). The identical tanh preparation is correctly implemented, but JSON 876 and 904–906 give

\[
1-\frac{0.8641336725184258}{0.9993031917151698}
\simeq 13.53\%.
\]

Equivalently, the bare Wilson speed is approximately 15.64% above the dressed photon speed. The reported anisotropy \(c_t/c_y=0.999529161078474\) remains valid within the prescribed local-SCHA approximation.

## G4 — Controls and final scope

C1–C4 pass their stated numerical comparisons. C1's refined eigenvalue \(1.2865665712623941\times10^{-11}\) should be interpreted as nearly neutral. C2 supports the separate tension and pinning observations. C3 and C4 correctly distinguish the imposed geometric and vertex controls. (PY 1005–1055, JSON 910–939.)

**3. The final scope still attributes a mobility result to the inhomogeneous SCHA calculation.** PY 1085 and JSON 946 claim a conditional tension–mobility conflict for both closures. G2 evaluates prescribed stationary profiles and their gauge excess energies. It computes neither a conversion Hessian nor a width susceptibility under that inhomogeneous SCHA functional. Only G3 calculates mobility under vacuum backreaction.

The supported scope is precisely:

> At the tested parameters, both bond-averaging prescriptions give large positive inhomogeneous Gaussian-SCHA gauge excess tensions for the sampled smooth walls. Separately, the independent-rotor plus fixed-cutoff bulk-Wilson local-density closure exhibits a tension–mobility conflict across the tested conversion branches. The prescribed local-SCHA photon calculation demonstrates residual speed mismatch against a bare Wilson reference on the identical tanh profile. These results establish neither a general compact-U(1) obstruction nor a self-consistent dressed photon–fermion cone.

The original R1 registration and occupation defects are closed. The remaining corrections concern spectral identification, quantitative speed reporting and the attribution of physical conclusions.

**VERDICT: REJECTED / NEEDS REVISION**