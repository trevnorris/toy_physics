# Round 2 — Independent physics audit

**The revised calculations resolve the main Round 1 physics concerns. Two reporting issues remain in Gate 3A, and Gate 4 still overstates its Ward-identity coverage.** None of these invalidates the successful finite-momentum measurements.

I reviewed the [revised script](research/substructure_gates/tier1/s16n_linear_regge_fan_mirror_and_response.py), [regenerated JSON](research/substructure_gates/tier1/results/s16n_linear_regge_fan_mirror_and_response.json) and [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint16n_physics.md) read-only.

| Gate | Round 2 assessment |
|---|---|
| 1A — Fold | Scoped clear |
| 1B — Mirror | Resolved |
| 1C — Glue | Scoped clear |
| 1D — Weyl | Resolved |
| 2 — BZ and amplitude | Resolved within sampled scope |
| 3A — Conserved-source response | Calculation clear. Two reporting corrections required |
| 3B — Conformal | Resolved |
| 4 — Controls | Fold corroboration resolved. Ward coverage requires qualification |

## 1. Gates 1B and 2 — Reflection diagnostics

**Resolved.** The script explicitly identifies finite Fourier quadrature and the gauge-reduced positive-\(C(0)\) Gaussian sector. The JSON appropriately excludes conclusions about the complete indefinite Euclidean functional integral.

The tightened Gate 1B criteria enforce both Hermiticity checks, \(J\) inertia \((10,10)\), ten negative \(D\) eigenvalues, all four factorization residuals and numerical \(D_4\) positivity.

At \(\hat\kappa=0.50\), the reported results include

| Diagnostic | Value |
|---|---:|
| `D_antiH` | `7.418884543374864e-12` |
| `res_Y` | `5.2454442389964e-13` |
| `res_RJ` | `1.7324453994486881e-13` |
| `res_D` | `2.2154283591151565e-11` |
| `res_D4` | `1.6825974558101616e-11` |

Both mirror couplings satisfy the strengthened criteria. Gate 2 now also enforces `RJ_antiH` and `D4_min` throughout the amplitude sweep.

## 2. Gate 1D — Richardson convergence and inertia

**Resolved.** The implementation at lines 1165–1232 correctly computes the spectral norm of the difference between successive Richardson-extrapolated matrices.

| \(\hat\kappa\) | Negative / 35 | Negative / 19 | Inertia margin / 35 |
|---:|---:|---:|---:|
| 0 | 8 | 5 | 3158.1622 |
| 0.05 | 13 | 10 | 8198.8341 |
| 0.25 | 11 | 11 | 132.8084 |
| 0.50 | 11 | 11 | 73425.6320 |
| 1.0 | 11 | 11 | 59905.0430 |

The least favorable coupling is \(0.25\), where

\[
\begin{aligned}
\min|\lambda_{35}|&=6.30511986212985\times10^{-6},\\
\min|\lambda_{19}|&=6.3051198621270205\times10^{-6},\\
\|\Delta C\|_2&=4.7475321858719884\times10^{-8}.
\end{aligned}
\]

The full-space spectral norm also bounds the change under orthonormal compression to the time-even subspace. Both margins comfortably exceed the required factor of ten.

This supports the reported numerical inertia counts. Successive-estimate agreement remains an empirical convergence diagnostic rather than a rigorous truncation-error bound.

## 3. Gate 2 — Sampling and dispersion

**Resolved.** The revised scope correctly identifies eight discrete momenta, four amplitudes at one momentum, the `high_k_oblique` sample and the absence of UV branch tracking.

The two-layer decay normalization remains correct:

\[
v_{\rm eff}=\frac{-\log|\lambda_D|}{2B_{00}|q_{\rm sp}|}.
\]

The worst sampled \(D_4\) minimum is `-5.886312463921492e-10`, consistent with the stated `-1e-9` eigenvalue threshold and the corresponding Gram residual `1.6896648329622597e-09`.

The revised claims appropriately limit the light-mode separation to the IR samples.

## 4. Gate 3A — Conserved-source response

**The substantive Round 1 corrections are implemented correctly.** Lines 1351–1352 reject unsupported `diff != 0` geometries. Lines 1416–1444 solve the full complex Hermitian system and retain the imaginary diagnostics.

Across the passing \(\hat\kappa=0.50\) preparations, the largest reported `K_cons_imag_norm` is `5.662729719341635e-12`. The largest static `h_resp_imag_norm` is `1.537141750734671e-12`.

The finite-momentum EH agreement and scalar-residue qualifications are appropriate. The planar pure-Regge contrast is explicitly disclosed.

Two factual corrections remain.

### 4.1 Incorrectly generalized EH error range

Script lines 1802–1804 and JSON line 9 give `rel_EH ~ 2.2e-5 to 3.2e-5`. That range describes the static samples, but excludes the two purely temporal samples.

The actual range across all eight passing measurements is

\[
7.96778306962762\times10^{-7}
\leq \mathrm{rel\_EH}\leq
3.1625394149682954\times10^{-5}.
\]

Qualify the existing range as static-only or report the full range. The discrepancy understates the measured accuracy.

### 4.2 Incorrect physical eigenmode labels in the planar pure-Regge control

Lines 1427–1429 universally assign the lowest eigenvalue to `trace_eig` and the remaining nine to `tt9_min_max`.

This identification is justified approximately near the EH spectrum. It fails for the planar \(\hat\kappa=0\) control, whose spectrum contains nine eigenvalues near \(+1\) and one at `23.273119885545874`.

The measured static response gives

\[
h_{00}+3h_\perp \simeq 0.04297,
\]

consistent with the inverse of the large eigenvalue. Assigning `0.999990950157076` to the trace channel is physically misleading.

Use ordered-eigenvalue labels for this control or identify the trace channel through eigenvector overlaps with the normalized transverse trace tensor.

The measured `gamma_5 = 0.3145063672194764` and the near-null optical-sector contrast remain credible.

## 5. Gate 3B — Conformal factor

**Resolved.** The revised scope correctly describes coexistence with the measured linearized EH response and acknowledges the contribution of the negative trace component to the conserved-source structure.

The eight nonzero conformal amplitudes retain the reported negative combined action at \(\hat\kappa=0.50\). The sign change at \(\hat\kappa=1\) remains supported between positive amplitudes `0.05` and `0.10`.

No claim of global unboundedness, quantum harmlessness or propagator independence remains.

## 6. Gate 4 — Independent controls

**Planar folding corroboration resolved.** The independently obtained covariance and pencil maximum imaginary parts agree:

- Pencil `0.012994158824627823`
- Covariance `0.012994158824628786`
- Difference `9.62771529167128e-16`

Both magnitudes and their agreement enter the pass criteria.

**Ward coverage remains overstated.** Lines 1598–1604 aggregate the eight Gate 1B and twelve Gate 2 residuals. Their reported maximum, `4.18265523523994e-14`, passes the stipulated threshold.

However, the header and `max_ward_err_across_all_bloch_runs` imply broader coverage. Gate 1A pencil evaluations and Gate 3A response evaluations are excluded. The transfer Ward residual at line 701 also evaluates the zero temporal Bloch phase, without checking each Fourier quadrature frequency.

Gate 3A separately records excellent Ward residuals using a different normalization. The simplest correction is to describe the Gate 4 check precisely as covering all Gate 1B and Gate 2 preparations at zero temporal Bloch phase.

## Disposition

Retain the revised numerical calculations, Richardson margins, reflection-sector qualifications, discrete dispersion interpretation, Hermitian response solve, conformal interpretation and independent folding control.

Correct the EH error-range qualification, pure-Regge eigenmode labels and Ward-coverage statement. No new physical calculation is necessary if the claims are narrowed accordingly.

No files changed. No commits created. No computation rerun.

**VERDICT: REVISE — The scoped numerical physics calculations are credible. Gate 3A’s EH error range and pure-Regge trace/TT identification, together with Gate 4’s Ward-coverage claim, require factual correction before full physics-only clearance.**