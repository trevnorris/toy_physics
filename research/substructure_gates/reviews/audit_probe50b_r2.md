# Round 2 independent audit — `probe50b_v3`

**The numerical corrections reproduce successfully. The verdict logic remains vulnerable to inconsistent evidence.** All six original R1 mutations are now rejected, but additional adversarial mutations still produce `RUN_VALID=True`, including measurements that directly contradict the reported conclusions.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 3 | 3 | 1 | **7** |

## Scope

Read-only audit at HEAD `34084ab5a2fde658f67a939535fd312bab3987f8`. The four companion artifacts remain untracked. Probe 50 and Stage C originate from commits `68000f1d` and `34084ab5`, respectively.

I inspected the requested artifacts, replayed all six symbolic checks, independently reconstructed the crystal Hessian and continuum sums, recomputed saved statistics, and executed mutations against the actual verdict function and extracted `main()` validation statements.

No repository files were modified. The full `1029.54s` production calculation was not rerun. Individual in-memory verification checks completed within ten seconds.

References use **S** for the companion script, **J** for its JSON, **O** for stdout, **P** for Probe 50 JSON, and **C** for Stage C JSON.

## 1. Disposition of all ten R1 findings

| R1 finding | Status | Verification evidence |
|---|---|---|
| High 1 — Periodic Hosotani sum | **Closed** | Independently reproduced all 20 saved continuum evaluations and checked cutoff convergence. S2420–2444. |
| High 2 — Crystal verification | **Partial** | Genuine mixed real-space/Bloch assembly reproduces the corrected Hessian. G1 checks the cached discrepancy while accepting contradictory underlying Hessians. S1755–1856, 2817–2820. |
| High 3 — Evidence consistency | **Partial** | All six original mutations rejected. New contradictory measurements survive across P50BA and G1–G6. S2793–3075, 3274–3285. |
| Medium 1 — Frozen bias and tilt | **Closed** | Reproduced `3.472905505803222` SE, RMS/effective barrier `0.7524614043890533`, and both peak tilt ratios. J75–79, 743–756. |
| Medium 2 — Thermodynamic extrapolation | **Closed** | All three windows and both frozen preparations reproduce with conventional held-out OLS SE. Training uncertainty remains excluded explicitly. S2249–2278, J835–884. |
| Medium 3 — Finite-ladder scope | **Closed** | Minimum \(a/\ell=1.8309342388435295\). All 96 ladder flags and 24 original certificates pass. rW midpoint drift is reported as `0.1973895465485923`. J1422–1434. |
| Medium 4 — Gravity ratios | **Closed** | Consistent shear corrections, jackknife SE, and strict \(2<R<5\) bounds verified. Extreme-ratio mutation rejected. S2655–2681, 2944–2948. |
| Medium 5 — Numerical certificate | **Partial** | Refined peaks agree with independent derivative-root calculations. The floating-point certificate label is discarded before serialization. S883–898, 2340, 2369. |
| Low 1 — Five-axis weighting | **Closed** | Independent 32-point quadrature reproduces `1.2629210692726342e-07`. S1600–1604, J3702. |
| Low 2 — Upstream filename | **Closed** | Exact dependency filename and both provenance chains verified. S8–10, 73–74, C43. |

**Seven closed, three partial, zero wholly open.**

## 2. Independent numerical verification

### Hosotani reference

I evaluated the periodic determinant using the equivalent transverse-mode expression

\[
\Pi_0=\frac{L_1^2}{V}\sum_{\mathbf k_\perp}
\left[
\operatorname{csch}^2\!\left(\frac{L_1 E_B}{2}\right)
-\operatorname{csch}^2\!\left(\frac{L_1 E_F}{2}\right)
\right].
\]

I also evaluated the elementary half-integer Bessel expression independently.

At \(u=0.4\):

| Box | Leading 1D winding | Full periodic, cutoff 8 | Measured graph |
|---|---:|---:|---:|
| L8 | −0.000776280 | −0.001297806 | −0.001225905 |
| L66 | −0.000076587 | −0.000239959 | −0.000242097 |
| L48 | −0.000008302 | −0.000065236 | −0.000073802 |

J2683–2699, 3152–3168, 3598–3614.

Raising the transverse cutoff from 8 to 18 changes the largest tested total by `7.538457705291712e-14`. The implemented formula includes the missing winding contributions. Its numerical evaluation remains a truncated sum.

### Crystal Hessian

S1793–1839 genuinely constructs \(256\times256\) matrices for each of the 16 remaining Bloch sectors. Both transverse real-space directions use the raw symmetrized spinor-link product.

| Quantity | Value |
|---|---:|
| Corrected Bloch Hessian | 0.15386354591306883 |
| Saved mixed-space Hessian | 0.1538635456466153 |
| Independently assembled Hessian | 0.15386354563773352 |
| Saved absolute discrepancy | 2.6645352591003757e-10 |
| Legacy Hessian | 0.22646022015848644 |

The independent implementation used site-major indexing, forward bonds with Hermitian reverse bonds, a separate Clifford representation and singular-value log determinants. The commutator correction is substantiated.

### Statistical and numerical checks

| Check | Independently verified result |
|---|---|
| Stage A peak tilt ratio | 0.05964647016297545 |
| Arch2 peak tilt ratio | 0.003737061391150468 |
| Held-out scatter exponent | 0.5678748787188611 |
| rW upper slope | 0.02011870483358425 |
| rW upper-slope estimated SE | 0.0029471426402894138 |
| L4 shear-corrected ratio | 3.2876529045474623 ± 0.06333549549325726 |
| L8 shear-corrected ratio | 3.627167925678603 ± 0.47809150640592313 |
| \(M_5^3\) infrared estimate | 0.02190686571736986 ± 0.004012644624612051 |
| N3072 Dirac residual | 0.2299466898586723 |
| Dirac residual decay exponent | 0.48379125617915447 |

The held-out extrapolation remains window-sensitive.

| Minimum N | Intercept | Conventional OLS SE |
|---:|---:|---:|
| 96 | −0.000123845 | 0.000093231 |
| 192 | +0.000028047 | 0.000110620 |
| 384 | +0.000437463 | 0.000211233 |

These are conditional held-out uncertainties. The observed size-dependent scatter limits their interpretation as homoskedastic OLS estimates.

## 3. Adversarial verification

### Original six R1 mutations

Each mutation was applied independently to an in-memory copy of the saved evidence.

| Mutation | `RUN_VALID` |
|---|---|
| Individual S1 proof marked false | False |
| Remove rW ladder and original certificates, alter parameters | False |
| Mark all rW certifications false | False |
| Replace six rW electromagnetic measurements with negative values | False |
| Delete both wide-box wall profiles | False |
| Multiply B5 residuals and corresponding means by ten | False |

All seven control reversals independently produced `UNEXPECTED_SURVIVAL` and invalidated the run. The legacy GL control is now payload-driven. A final B5 residual of exactly `0.30` also failed with a recomputed decay exponent of `0.4070586420156744`, confirming the strict ceiling.

## 4. Outstanding findings

### High 1 — G1 accepts contradictory crystal measurements

**S1810–1823, 1841–1856, 2817–2820. J3707–3716.**

Replacing `pi_tt_q1_1Di_real3d_x_bloch2d` with the legacy value while preserving the cached discrepancy leaves every verdict unchanged.

Changing the corrected response and reversing its shift consistently also survives.

G1 must independently calculate the discrepancy between the two recorded Hessians and compare that result with both the tolerance and saved error.

### High 2 — Raw-evidence consistency remains incomplete

**S2793–3017, 3274–3285.**

The following additional mutations each retained `RUN_VALID=True`.

| Component | Accepted mutation | Reference |
|---|---|---|
| P50BA | Replace S2 with an unrelated passing record, or use `"false"` as a truthy proof flag | S3274–3279 |
| G1 | Set an individual gravity Hermiticity error to 10 | S2810–2822 |
| G2 | Alter N512 scatter so the recomputed decay exponent becomes `−0.09932607394134874` | S2830–2850 |
| G2 | Set every N640 frozen effective barrier to zero and remove displaced minima | S2834–2850 |
| G3 | Set all six rW certificate margins and quartic coefficients to −1 | S2893–2895 |
| G4 | Replace all six N512 3D measurements with empty dictionaries | S2930–2938 |
| G4 | Scale all L8 polarizations by \(10^{-4}\), retaining the cached infrared fit | S2924–2945 |
| G5 | Set every dense-check measurement to 1 | S2962–2974 |
| G5 | Relabel every per-seed measurement as N192 | S2961–2967 |
| G6 | Delete every wide-box q2 measurement | S2981–3000 |
| G6 | Zero every underlying Hosotani measurement | S3004–3009 |

The strongest counterexample concerns G6. I changed both endpoint q2 measurements so that

\[
Z_{\mathrm{sub}}(q_2)=4Z_{\mathrm{sub}}(q_1).
\]

The actual two-point extrapolation defined at S2478 consequently becomes exactly zero. G6 continues to accept the cached nonzero extrapolations and declares the confinement control killed.

This directly undermines the claimed evidence consistency.

### High 3 — Invalid control evidence counts as successful falsification

**S2868–2892, 2907, 3054–3067.**

I replaced every unmatched-control cubic measurement and corresponding row mean with `0.4`, giving zero slope and zero drift, while retaining stale stored slopes.

The consistency check returns `False`. The control machinery interprets that as `KILLED_AS_EXPECTED`, and the run remains valid.

Updating the stored slopes to zero correctly produces `UNEXPECTED_SURVIVAL`.

The verdict needs separate outcomes for invalid evidence, valid negative measurements and valid positive measurements. Invalid evidence must invalidate the run independently of the control's expected direction.

### Medium 1 — G2 uses asymmetric physical acceptance criteria

**S2844–2856. J743–756, 4705–4714.**

The corrected reporting exposes the remaining bias, but the candidate passes a weaker discriminator than its control.

The candidate's mean bias is `3.472905505803222` SE and approximately `0.632665` times its frozen effective barrier. It fails the control's three-SE criterion.

The evidence supports improved finite-box bias. Physical compatibility with either slab tilt budget remains unestablished.

### Medium 2 — “6/6 exact proofs” overstates P50BA coverage

**S234–258, 366–375, 3102. O5.**

All six checks replayed successfully. Two qualifications remain material.

- S1 begins with the limiting potential and verifies consequences of that expression. The graph-to-density limit itself is assumed in the symbolic computation.
- S5 establishes its passing flag from two numerical evaluations and derivative signs. The general positivity result follows analytically from the supplied exponential expression, but the implemented acceptance test does not prove the universal statement.

The mathematical conclusions are credible within their assumptions. The reported proof coverage is stronger than the executed checks.

### Medium 3 — Certificate qualification is lost during export

**S747, 883–898, 2031, 2145, 2340, 2369, 2370–2385.**

The local return value correctly contains `cert_kind="floating_point_lipschitz_remainder"`. The saved JSON contains **zero** `cert_kind` fields.

The script also retains references to an exact interval certificate. Ladder records export only a certification Boolean alongside their potential measurements.

Independent N96 and N192 checks across all four preparations reproduced the certificates. Derivative-root barrier maxima agreed with the bounded optimizer within \(8\times10^{-18}\). The remaining issue concerns reproducibility and qualification of numerical evidence.

### Low 1 — Provenance is recorded without validating the upstream payloads

**S1969–1972, 3257–3262, 3291–3295.**

The present upstream hashes are correct. Future executions copy embedded upstream payload digests without verifying them, and file hashes are calculated after the numerical calculation. A replacement during execution could associate results with a different upstream file.

The Stage A tilt numerator is also hardcoded despite being available at C633. Its current value agrees exactly.

## 5. Provenance and engineering

| Check | Result |
|---|---|
| Companion script SHA-256 | Exact match |
| Probe 50 file, payload and source hashes | Exact match |
| Stage C file, compact Wolfram payload and source hashes | Exact match |
| Companion canonical payload | Exact match |
| Recursive runtime and worker-count exclusion | Verified |
| Reconstructed stdout | All 4,650 bytes identical |
| Reconstructed verdict matrix | Four scoped passes, seven killed controls, 43 null gate cells |
| AST assertions / RNG / stray exclamation marks | 0 / 0 / 0 |
| `python3 -IB -W error -m py_compile` | Passed on a byte-identical temporary memory-backed copy |

Verified payload digest:

```text
91fe03fb648148ce3b6e351f96ebbc8d473b1002887c5e7040656743580b04da
```

## Final disposition

Retain the corrected continuum reference, crystal calculation, finite-ladder measurements and statistical disclosures. The saved results support the scoped perturbative electromagnetic conclusion.

Acceptance of the full validation suite remains blocked by contradictory evidence surviving the verdict calculation and malformed control evidence being credited as successful falsification.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 3 | 3 | 1 | **7** |

VERDICT: UNRESOLVED