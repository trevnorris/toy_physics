# Sprint 5A / 5B — Blind physics-only R2 audit

**All R1 physics defects are resolved within the stated numerical and physical scope. No new physics regression was identified.**

I independently examined both updated scripts, their regenerated JSON results and the directly invoked background and gauge routines before consulting the R1 report.

Repository baseline `490edec35`. The reviewed Sprint 5 files are uncommitted. Automatic approval rejected the supplementary guarded numerical cross-check without providing a reason. This audit therefore distinguishes analytical verification from saved numerical measurements. No files were modified.

## Sprint 5A

### 1. Continuum induced gravity — PASS

Lines 430–439 now correctly implement

\[
M_{\rm cont}=
\frac{(c_{\rm eff}^2)^{-3/2}}{(4\pi)^{5/2}}
\frac{\sqrt{\pi}}{2a^3}(1+2am)e^{-2am}.
\]

The curvature insertion leaves the proper-time integral proportional to \(s^{-5/2}\), giving \(K_{3/2}\). The erroneous \(K_{1/2}\) substitution is gone.

The regenerated JSON reports **0.004052050413998563**. The conditional lattice estimate remains `0.002576790620817748`, with Lichnerowicz cancellation residual `−1.0842021724855044e-19`.

### 2. Convexity and thermodynamic integration — PASS

All three R1 corrections are implemented.

- **Lines 19–24.** Nonnegativity everywhere and strict positivity almost everywhere correctly accommodate nonflat \(D_U=0\) configurations.
- **Lines 628–647.** Thermalization and measurement both use uncapped `math.exp(-dS)` for positive action increments. The symmetric link proposals preserve detailed balance.
- **Lines 655–686.** Six-block standard errors are explicitly provisional. Cross-node covariance, unresolved autocorrelation and quadrature uncertainty remain excluded.

The regenerated \(N=300,\ y_b=1.36\) sign bracket survives.

| Volume | \(f_N(0)\) | \(f_N(v)\) |
|---|---:|---:|
| \(2^5\) | 0.001354029407420593 | −0.00026519756647201123 |
| \(2^4\times3\) | 0.0013982493546510334 | −0.00026264938342405254 |

### 3. Factored DFGK spectrum — PASS

**The critical R1 tachyon defect is resolved.**

Lines 825–862 genuinely construct the midpoint discrete factor

\[
(A_hu)_{j+1/2}
=\frac{u_{j+1}-u_j}{h}
+S_{j+1/2}\frac{u_{j+1}+u_j}{2}.
\]

The diagonal and off-diagonal entries reproduce \(A_h^TA_h+W_h\), including the Dirichlet boundary contributions. Since \(W_h=2K\phi'^2/(3M)\geq0\), the discrete quadratic form preserves positivity. The subsequent \(e^A\) congruence correctly handles the generalized eigenvalue weight.

All four saved ground-state spectra exhibit second-order mesh convergence.

| Profile | \(m_0^2(401)\) | \(m_0^2(801)\) | \(m_0^2(1601)\) | Richardson ratio |
|---|---:|---:|---:|---:|
| Raw TI | 0.02915119 | 0.02915277 | 0.02915317 | 4.00009 |
| \(K=0.015\) | 0.000594439 | 0.000602295 | 0.000604264 | 3.98865 |
| \(K=0.040\) | 0.01145532 | 0.01146607 | 0.01146876 | 4.00186 |
| \(K=0.150\) | 0.00139321 | 0.00139591 | 0.00139658 | 3.99693 |

The previously problematic \(K=0.015,\ u_0=2\times10^{-6}\) profile now gives **\(m_0^2=0.0006042640105196954>0\)**, with final relative mesh difference `0.0032592647802490962`.

This establishes stability for the tested finite-box Dirichlet problem.

### 4. Shooting interpretation and regression checks — PASS

The three tuned corridors satisfy both \(D_{1/2}\geq8\) and \(\ell_s/H_{\rm grad}\geq400\). The raw reference reaches only `5.439204803972752` and `13.2854269767296`, respectively.

The JSON scope note correctly leaves unconstrained microscopic joint closure open. The older function docstring at lines 700–702 still describes calibration to both TI endpoints, although the implemented raw profile uses only the core measurement. The executable construction and saved qualification are unambiguous.

Free reflection positivity, all three rejection controls, AP12 kinetic subtraction and EM polarizability remain consistent. The EM contrast is `55.48302990845111`, with maximum matrix discrepancy `4.1954734651683534e-10`.

## Sprint 5B

### 1. Dense layer Ward identity — PASS

Lines 351–370 enforce the required residual tests across **all five preparations and all seven cutoff evaluations**, including light, heavy and total-current residuals.

| Preparation | Minimum singular value | Maximum raw residual | Scaled residual |
|---|---:|---:|---:|
| \((1,1)\), all three cutoffs | 0.022178 | 3.109e−15 | 6.894e−17 |
| \((1,-1)\) | 0.022178 | 3.808e−15 | 8.446e−17 |
| \((0,1)\) | 1.182e−7 | 3.692e−12 | 4.363e−19 |
| Positive-mass control | 1.650075 | 5.065e−16 | 5.065e−16 |
| Canonical-mass diagnostic | 0.448557 | 4.052e−15 | 1.818e−15 |

Every well-conditioned preparation satisfies the unscaled \(10^{-12}\) threshold. Every preparation satisfies the scaled threshold and additional raw \(10^{-8}\) ceiling.

**The magnetic conditioning explanation is physically justified.** For the periodic \(L=2\) magnetic preparation, the lowest transverse Wilson shift is \(2-\sqrt2\). The two opposite-chirality channels reduce to transposed normal-direction hopping operators with core and exterior diagonal factors

\[
a=1-1.50+2-\sqrt2,\qquad
b=1+2.16+2-\sqrt2.
\]

The normalized leading tunneling splitting is approximately

\[
\frac{|a^8-b^{-12}|}
{\sum_{j=0}^{7}a^{2j}+\sum_{j=1}^{12}b^{-2j}}
\simeq1.18\times10^{-7},
\]

consistent with both saved small singular values. Opposite chiralities cancel the net face transfer. The raw residual is compatible with inverse-singular-value amplification of floating-point rounding.

The calibrated flux reversal, zero cutoff spread and both no-light-mode controls remain correct. The script's introductory unconditional \(10^{-12}\) wording should be read with the explicit conditioning qualification in the implementation and JSON.

### 2. Wall localization — PASS

Lines 536–551 correctly select

\[
[7,12]\cup[19,24]
\]

for the three-site window. The wider diagnostic includes sixteen sites.

| Preparation | Weight ≤3.0 | Weight ≤3.5 | \(s_1/s_0\) |
|---|---:|---:|---:|
| Uniform baseline | 0.375000 | 0.500000 | — |
| Live inverted core \((1,1)\) | 0.831948 | 0.921777 | 40.0401 |
| Live inverted core \((1,-1)\) | 0.837193 | 0.925726 | 43.0166 |
| Live inverted exterior | 0.407473 | 0.589135 | 1.0808 |
| Flat inverted core | 0.966094 | 0.990566 | 946.6281 |

Both live inverted-core preparations exceed the revised `0.80` and `0.90` thresholds. The strict-window weights exceed twice the uniform baseline. The inverted-exterior control fails both localization thresholds and the spectral-separation criterion.

The executable gate directly enforces both localization thresholds on positive flux. The negative-flux measurements independently satisfy them as well.

### 3. Winding and regression checks — PASS

Flat and all three deconfined preparations retain winding \((-1,+1,0,-2)\). All six canonical old-exterior controls remain trivial. The deeper \(m=-1.8,\ \beta=0.85\) exception retains its small gap `0.0013855314488328777`.

Flat-wall tunneling decreases monotonically across \(D=6,10,14\). The rough-field result remains a single-realization survival test. Ensemble robustness, universal exclusion of inverted-exterior masses and an Aoki-phase diagnosis remain open.

## Final verdicts

- `s5a_spin_wilson_ti_and_warped_closure.py` — **PHYSICS SCOPED CLEAR**
- `s5b_flux_ward_and_rough_chiral_survival.py` — **PHYSICS SCOPED CLEAR**

**OVERALL — PHYSICS SCOPED CLEAR**