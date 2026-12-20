# Sprint 5A / 5B — Blind physics audit

**Both scripts contain physics-level defects requiring correction.** The principal findings are a spurious gravitational tachyon in S5A, an incorrect continuum induced-gravity benchmark, and an unreported Ward-tolerance failure in S5B.

I audited the supplied scripts, JSON results and directly invoked numerical routines, independently of prior review conclusions. Repository baseline `490edec35`. No files were modified. Automatic approval rejected the additional guarded convergence calculation, so the findings below distinguish analytical deductions from saved numerical measurements.

## Sprint 5A

### 1. Reflection positivity — PASS

Lines 120–188 correctly implement the free temporal pole test. At fixed spatial momentum, writing \(W=m+B_{\rm spatial}/2\) and \(x=2-2\cos p_0\), the scalar symbol is

\[
Q=\sum_i\sin^2p_i+W^2+s(\phi)+(1+W)x.
\]

Both canonical masses satisfy the positive-slope condition. The Hankel minors vanish to floating-point accuracy.

All three MUST-FAIL controls work.

- \(B^4\) scalar has negative minors and complex poles.
- \(m=-1.05\) has an alternating pole at \(2.99573227355399+i\pi\).
- The old fermion has an alternating pole at \(0.3071849022630895\), below its physical pole at \(0.5232367394228323\).

This establishes the free-symbol result.

### 2. EM polarizability — PASS

Lines 214–370 have consistent contact terms, spin-dependent bubbles, divided differences, AP momentum weights and sinusoidal-link normalization. The kinetic-stiffness subtraction is consistent with the stated doubled bulk-mass construction.

The saved contrast is **55.48302990845111**, with maximum independent matrix discrepancy \(5.662930724391682\times10^{-10}\).

### 3. Induced gravity — BUG

**S5A lines 429–445.** The five-dimensional curvature integral contains \(s^{-5/2}\), because the curvature insertion cancels the proper-time measure's \(1/s\). Line 431 computes the correct \(K_{3/2}\) expression and then discards it. Line 435 incorrectly substitutes \(K_{1/2}\).

The correct continuum benchmark is

\[
M_{\rm cont}=
\frac{(c_{\rm eff}^2)^{-3/2}}{(4\pi)^{5/2}}
\frac{\sqrt{\pi}}{2a^3}(1+2am)e^{-2am}
\simeq0.004052050414.
\]

The JSON reports \(0.001971267768972274\).

The matched-symbol flat cancellation and Lichnerowicz cancellation are correct under the assumed curvature prescription. The lattice value \(0.002576790620817748\) remains a heat-kernel estimate conditional on that prescription.

### 4. Convexity and thermodynamic integration — qualified PASS with corrections

The spin-average convexity inequality, action signs, volume normalization, zero bare constant and absence of additive Wilson double-counting are correct.

At \(N=300,\ y_b=1.36\), the saved results support the sign bracket.

| Volume | \(f_N(0)\) | \(f_N(v)\) |
|---|---:|---:|
| \(2^5\) | \(0.0013540294074205913\) | \(-0.0002651975664720116\) |
| \(2^4\times3\) | \(0.0013982493546510352\) | \(-0.00026264938342405265\) |

Three corrections are needed.

- **Lines 19–23.** Strict positivity on *every* nonflat configuration is false on \(2^5\). Hermitian covariant shifts can give \(D_U=0\) despite nontrivial plaquettes. Nonnegativity and strict positivity almost everywhere suffice.
- **Lines 625, 643.** The symmetric proposal is correct, but clipping positive \(\Delta S\) at 50 violates exact detailed balance whenever active. Remove the cap.
- **Lines 650–671.** Six-block standard errors omit cross-node covariance, demonstrated autocorrelation control and quadrature uncertainty. The bracket is strongly supported, while the quoted errors remain provisional.

### 5. Warped shooting and DFGK — critical BUG

The joint-bound construction and background shooting equations have consistent signs and normalizations. Both tuned profiles exceed the requested width and hierarchy thresholds.

**S5A lines 797–827, 843–850, 966–999; imported S3A lines 187–210 and 217–226.** The claimed breathing tachyon is mathematically incompatible with the stated regular Dirichlet problem.

The implemented continuum factorization implies

\[
m^2\int e^{-2A}|u|^2dw
=\int |u'+Su|^2dw+
\frac{2K}{3M}\int\phi'^2|u|^2dw\ge0.
\]

Consequently, the saved \(m_0^2=-0.003171852666756516\) cannot establish a physical tachyon. The reported factorization error \(8.881784197001252\times10^{-16}\) checks an algebraic potential identity. The separately discretized three-point operator does not preserve that factorization.

**Rerun all four spectra** with a positivity-preserving discrete factorization and mesh convergence. The positive \(K=0.040,0.150\) results are consistent with stability, but their eigenvalue accuracy remains unverified.

Additionally, lines 835–856 introduce independently tuned constant and Gaussian shifts. The raw shot uses only the measured core lift and gives \(u_v=-0.00040665591986116143\), inconsistent with the measured exterior TI value. These demonstrate conditional shooting corridors, leaving microscopic joint closure open.

## Sprint 5B

### 1. Periodic winding — PASS within the sampled preparations

Lines 71–235 correctly implement periodic quantized flux, Wilson staples, Hermitian spectral counting and the positive-mass inertia shortcut.

Flat and deconfined winding sequences are \((-1,+1,0,-2)\). All six old-exterior canonical samples are trivial. The \(\beta=0.85,\ m=-1.8\) exception has \(W=-1\) with gap \(0.001385531448825083\), satisfying the stated small-gap criterion.

The sweep covers one seed per coupling and four masses. It cannot establish elimination of every possible inverted-exterior mass or diagnose an Aoki phase.

### 2. Dense Ward identity — BUG in acceptance criterion

Lines 255–305 correctly implement periodic fifth-direction hopping, the Wilson current derivative, explicit SVD band sums and signed face densities.

The calibrated \(m=-1.50\) calculation correctly accounts for the \(4-2\sqrt2\) shift. Its right-face transfer is \(-0.9344676095712234\), reverses with flux, and has zero cutoff spread. The canonical \(m=-0.85\) diagnostic and positive-mass control correctly have no light modes.

**S5B lines 348–361; JSON lines 533–559.** The \((0,1)\) control exceeds the advertised \(10^{-12}\) tolerance.

| Quantity | Saved residual |
|---|---:|
| Light Ward identity | \(2.734892074981042\times10^{-10}\) |
| Total-current constancy | \(2.7348801232299704\times10^{-10}\) |

The gate checks only its face density. Two singular values near \(1.18\times10^{-7}\) make numerical cancellation a plausible explanation. Rerun this control with improved precision or justified conditioning-aware error bounds, and enforce the residual criterion across every preparation.

### 3. Live five-dimensional wall — qualified PASS

Lines 395–559 correctly assemble the anti-Hermitian derivative, Hermitian Wilson term, periodic normal links and adjoint. The imported palindromic gauge updates have consistent staple signs. Both competing profiles use the same gauge realization.

| Preparation | \(s_1/s_0\) | Right-face transfer | Wall weight |
|---|---:|---:|---:|
| Inverted core \((1,1)\) | 40.04 | −0.96470 | 0.92178 |
| Inverted core \((1,-1)\) | 43.02 | +0.96692 | 0.92573 |
| Inverted exterior \((1,1)\) | 1.08 | −0.10001 | 0.58913 |

Flat tunneling decreases monotonically across all three widths.

**Lines 510–514** include sites 3.5 lattice spacings from each wall despite specifying three. Correct the localization window and reevaluate the \(0.90\) threshold. The single realization supports rough-field survival, with ensemble robustness and confinement still open.

## Final verdicts

- `s5a_spin_wilson_ti_and_warped_closure.py` — **PHYSICS BUG FOUND**
- `s5b_flux_ward_and_rough_chiral_survival.py` — **PHYSICS BUG FOUND**

**OVERALL — PHYSICS BUG FOUND**