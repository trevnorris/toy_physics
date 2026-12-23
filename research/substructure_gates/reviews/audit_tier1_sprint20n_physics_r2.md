VERDICT: ISSUES FOUND

**Scope.** Blind, physics-only Round 2 audit of the three requested files at repository HEAD `069a25e12`. I checked the operator algebra, signs, normalizations, revised claims and saved numerical results using independent calculations on the JSON. No production rerun, mutation testing or file modifications. All three files are untracked.

## Round 1 disposition

| Finding | Disposition | Verification |
|---|---|---|
| M1 — Curved star interpretation | Resolved | Correctly restricted to the clamped instantaneous \(S_R-0.5S_F\) action. Curved interlayer TD couplings remain open. |
| M2 — Cherenkov threshold | Resolved | Both laws cover all 1,007 representatives. Cartesian spectral validity checks are present. Universal emission threshold withdrawn. |
| M3 — Mirror instability | Resolved in results | Actual multiplier and folded frequency agree. Collision mechanism remains open. Two stale source comments persist. |
| Raw \(P\) Hermiticity | Resolved | Measured before symmetrization at lines 311–313. |
| Four distinct Null roots | Resolved | Includes \(-1566.3810426868579\), with the neighboring doublet separately confirmed. |
| Singular-value bounds | Resolved | Revised docstring bounds hold for both directions and all four Null checks. |
| Matched real-time evolution | **Partially resolved** | Identical numerical initial arrays, but different temporal phase frames. See finding R2-1. |
| Timelike inertia | Resolved | Both preparations give \(n_-=1\) unmodified and \(6\) for each TD law. |
| Three-momentum slab symmetry | Resolved | Maximum relative discrepancy \(7.138757369821234\times10^{-14}\). |
| Quadrature cancellation / C4 | Resolved with normalization qualification | Sine partner explicitly solved. Both averaged and unaveraged residuals satisfy \(10^{-12}\). |
| Cartesian static EH scope | Resolved | Comoving static response explicitly remains open. |

## Independent numerical verification

- **Star.** At \(\epsilon=0.002\), the two \(Z_{00}/\epsilon^2\) values are \(4.106196838970624\) and \(-5.698123737190757\). The corresponding hard negative counts are 1 and 26. All five sign-flipped lifted eigenvalues are negative.
- **Null.** Maximum on-root `sv6` is \(1.0627312428359407\times10^{-13}\). Minimum off-root `sv6` is \(0.0009940654069950986\). Minimum paired contrast exceeds \(1.0955\times10^{10}\).
- **Transfer.** The pure-mode prediction is \(495241483876.1133\). For equal initial amplitudes, the independent recurrence gives
  \[
  x_5=\frac{z_*^5+z_*^{-4}}{z_*+1}
      =2258750725.320635,
  \]
  agreeing with the saved result to \(1.95\times10^{-13}\) relative error. TD maximum norm is \(1.1619462685870316\), with relative energy drift \(1.1569545493368358\times10^{-15}\).
- **Phase ratios.** Local and Cartesian minima are \(0.07282217272075872\) and \(0.0728221727207588\), respectively. Independently, \(0.7925088634984003/10.882796185405308\) reproduces the Cartesian minimum. Cartesian maximum imaginary part is \(1.0065277891950274\times10^{-14}\), with zero out-of-band cases. Local stability is checked directly through multiplier radii and energy margins.
- **Mirror.** From the saved complex multiplier and \(\Delta t=\sqrt2\),
  \[
  |Z|=1.005449876900686,\qquad
  \frac{|\arg Z|}{2\Delta t}=0.7914300291299591,
  \]
  \[
  \sqrt Z+1/\sqrt Z
  =0.8727160754557497+0.004890349193518495i.
  \]
  This independently confirms the growth and folded frequency below Nyquist \(1.1107207345395915\). The frequency lies within the reported optical range. Branch identity remains unproved.
- **EH and residues.** Cartesian and Local EH halving ratios are \(4.0003048293404015\) and \(4.000260345730409\). All 20 saved positive-frequency slopes and energies are positive. Their energy–slope identity holds to relative error below \(2.8\times10^{-12}\).

## Remaining findings

### R2-1 — Matched initial data use different temporal frames

**Lines 402–424, 1103–1109.**

The unmodified recurrence uses \(P\), while the Local TD recurrence uses
\[
W_c=e^{-i\phi}P-\tfrac12F_Q.
\]

The latter is the comoving representation. Its amplitudes obey \(y_n=e^{in\phi}x_n\) relative to Cartesian amplitudes. Consequently, equal numerical pairs \((x_0,x_0)\) in these respective representations describe different physical second-layer data whenever \(\phi\ne0\).

The runaway and bounded-evolution results remain convincing individually. The claim of physically identical initial data requires a common frame. For example, use \(P-\tfrac12e^{i\phi}F_Q\) for the Cartesian representation of Local TD with the same initial pair, or transform the unmodified recurrence into the comoving frame.

### R2-2 — Drift frequency-slope normalization

**Line 634.**

`pole_freq_slope` computes the derivative with respect to dimensionless temporal phase. With \(z=e^{i\omega\Delta t}\), differentiation with respect to \(\omega\) requires
\[
\partial_\omega H=i\Delta t(T_p-T_p^\dagger).
\]

The saved \(-52.059984984403286\) is the phase slope. The frequency slope in the convention used by Gate 2 is \(-73.62393682188281\). Relabel the quantity or include \(\Delta t\). The sign and pole location are unaffected.

### R2-3 — Minor claim and normalization corrections

- **Lines 926 and 1019.** “Krein Discovery” and “Krein bubble” retain the withdrawn mechanism interpretation in source comments.
- **Lines 676 and 682.** `quadrature_pair_sum_force_norm` records the half-sum. The largest actual sum norm is \(6.47694449295603\times10^{-13}\), so the cancellation criterion survives either normalization.
- **Line 57.** The claimed lower bound \(0.080\) slightly exceeds the measured minimum \(0.07998796469684281\). Use approximately \(0.080\).
- **Lines 32–35.** The stated \(16.6\)–\(17.2\%\) strain range describes the \(N=64\) results. The \(N=8\) results reach approximately \(21.7\%\).

## Final assessment

The three Round 1 major interpretations have been substantively repaired. The runaway rejection, sampled TD stability, instantaneous-star sign flip, Cartesian static EH recovery, quadrature cancellation and mirror instability remain supported. Clearance is withheld for the common-frame initial-data comparison and Drift slope normalization. Neither finding overturns the principal stability conclusions.