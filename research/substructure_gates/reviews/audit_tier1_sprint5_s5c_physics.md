# Sprint 5C — Blind physics audit

**The printed `SPIN_WILSON_SINGLE_4D_PHOTON_POLE_AND_AUTONOMOUS_WIDTH_VERIFIED` verdict is not physically supported.** I found a detailed-balance violation, an operator-normalization problem in the screening interpretation, and several unsupported physical conclusions.

Line numbers below refer to `s5c_spin_wilson_photon_pole_and_width.py` unless otherwise specified.

## 1. Calibration and Gate 1 — Scoped clear

The AP16 vacuum minimization and AP12 transverse curvature reproduce S5A’s definitions, including the spin contribution, contact term, divided differences, and lattice momentum normalization (lines 548–554).

| Quantity | Saved value |
|---|---:|
| \(v\) | 2.448809741196179 |
| \(b(0)\) | 0.0019065451012980816 |
| \(b(v)\) | 0.00003436267097243871 |
| Contrast | 55.48302990845111 |

S5A’s independent matrix finite-difference discrepancy is \(4.1954734651683534\times10^{-10}\).

The even-sized Gate 1 lattices support S4B’s palindromic sweep. The staple signs, microcanonical reflection and global flux action changes are correct.

| N | \(Z_{\rm flux}\) | Slab monopoles | Gate |
|---:|---:|---:|---|
| 300 | 0.0072 ± 0.0943 | 0.32073 | FAIL |
| 450 | 3.3190 ± 0.0224 | 0.01466 | FAIL |
| 600 | 5.3328 ± 0.0135 | 0.00073 | PASS |
| 800 | 7.7321 ± 0.0045 | 0.00001 | PASS |

Both uniform controls behave correctly. This establishes an operational threshold between 450 and 600 under the specified cuts.

## 2. Gate 2 — Physics bugs

### HIGH — Odd periodic extent violates detailed balance

**Lines 584–586, S4B lines 69–108.**

The \(D=3,\ N_w=15\) control uses a two-color checkerboard on an odd periodic lattice. Layers 14 and 0 have identical parity despite being neighbors.

Consequently, simultaneously updated in-plane links share normal plaquettes. Their separate Metropolis action changes omit the joint interaction, and the simultaneous overrelaxation is no longer microcanonical. Palindromic ordering cannot repair either defect.

The reported \(Z=3.5322\), \(\lambda_2/\lambda_1=0.36926\), and KK separation require rerunning with a valid coloring.

Additionally, S3B lines 149–150 and 166–170 measure flux over six layers, including exterior layers for this control. The reported `max_abs_Q_slab = 8` is therefore misidentified.

### HIGH — Screening and localization are conflated with operator weighting

**Lines 128–139, 658–659, S3B lines 187–193.**

The measured operator contains an explicit factor \(\beta_w\). Its diagonal correlator consequently contains \(\beta_w^2\).

The imposed contrast alone supplies a suppression of

\[
(1/55.48303)^2 \simeq 3.25\times10^{-4},
\]

already below the \(10^{-3}\) screening cut.

Removing that weighting gives approximate diagonal correlator ratios of 0.296, 0.00761 and 0.0809 for \(L=4,6,8\). The weighted eigenvector residue likewise cannot independently establish greater than 99% physical localization.

Furthermore, comparing two local diagonal correlators does not measure exponential propagation from slab to bulk. A separation-dependent correlator is required.

### HIGH — Single-pole and KK claims exceed the estimator

**Lines 111–126, 631–661.**

The periodic free-field log-ratio, flux normalization, blocked jackknife, leading-mode rediagonalization and parity projections are mathematically correct.

However, diagonalizing \(C(1)\) orders amplitudes, not energies. The saved results actually contain reversed effective-energy ordering.

| Preparation | \(E_1\) | \(E_2\) |
|---|---:|---:|
| L4 | 1.2002 | 0.4191 |
| L6 cold | 0.9529 | 1.3817 |
| L8 | 0.5663 | 0.7905 |
| Nw20 | 1.0311 | 0.8271 |

No \(E_2\) uncertainty or energy-gap requirement enters the verdict. The L8 leading result also lies approximately 2.90 reported standard errors below the free prediction.

Hot/cold and padding acceptance test only \(Z\), despite the stronger energy claims. A parity-resolved spectral analysis with correlated errors is required to establish uniqueness and a KK gap.

## 3. Gate 3 — Conditional width evidence

The positive bare quartic, modified AP12 curvature formula, matter and gradient signs, and normal-plaquette half weights are correct (lines 185–259, 324–339, 406–416).

The saved widths, wetting and collapse controls, and positive Hessian spectrum support a **local minimum of the specified one-dimensional approximation**. The even translation and odd breathing classifications are appropriate.

Three defects remain.

- **Free-energy interpolation, lines 263–276.** The spline joins the logarithmic continuation continuously in value, but its left derivative is approximately 0.5113 versus \(2/4.1=0.487805\) on the right. The force is discontinuous. Match the derivatives and recompute the equilibrium and Hessian.
- **Equilibrium interpretation, lines 357–435, 488–500.** The eigenvalue 6.138935 is a normalized scalar-field Hessian eigenvalue, not directly \(d^2E/dD^2\). The live scalar update is damped, clipped gradient relaxation without detailed balance. Its two-layer version averages gradients while retaining individual velocities. The widths 8.6787/8.6789 and 8.6794/8.6911 demonstrate approximate relaxation agreement, not equilibrium sampling or uniqueness. The two-layer drifts of 0.0094 and 0.005 also remain unchecked.
- **Incorrect scale disclosure, lines 511–516.** The actual matter gap is 0.0018863742046520324, and measured bulk monopoles are 0.3845–0.3862, contradicting the stated \(>0.40\). S5A evaluates microscopic TI only through \(N=600\) on \(2^5\), with different matter parameters. Its canonical core-minus-exterior difference at 600 is approximately 0.001522 per multiplet. It establishes no matching at 750. Gate 3 instead uses \(N=2814.8\) and contrast approximately 15.98.

The bulk-favored control correctly uses \(y_b=2.50\), despite the stale 2.30 description at line 177.

Independent numerical recomputation of the stationary profiles and Hessian was blocked by failed approval for the required guarded execution. Their numerical values above are assessed from the saved results and equations.

**Required reruns:** Correct the odd-lattice update, screening and spectral estimators, and gauge free-energy derivative. Reevaluate Gates 2 and 3 before restoring the verification verdict. Gate 1 survives this audit.

**PHYSICS BUG FOUND**