# Round 3 independent audit — `probe50b_v4`

**The saved numerical results reproduce, but the evidence-integrity validator still accepts scientifically contradictory measurements and invalid control evidence.**

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 2 | 2 | 1 | **5** |

## 1. Scope and verification

Read-only audit at HEAD `34084ab5a2fde658f67a939535fd312bab3987f8`. The four companion artifacts remain untracked. No repository files were modified.

I exercised the actual `validate_evidence_integrity`, `derive_p50bc_matrix`, and `main()` functions, substituting saved numerical and symbolic results and capturing filesystem writes in memory. The production calculation was not rerun.

The requested Stage C filename does not exist. I verified the actual dependency, `step4_unified_5d_mathematica_formalization_results.json`, identified at S74.

References below use **S** for companion script lines, **J** for JSON lines, and **O** for stdout lines.

## 2. Disposition of all seven Round 2 findings

| R2 finding | Disposition | Verification |
|---|---|---|
| High 1 — Crystal Hessians | **Closed** | Both legacy substitution and reversed corrected shift rejected. S2893–2902, 3256–3268. |
| High 2 — Raw evidence | **Partial** | Ten table rows fully rejected. S2 substitution under its original key survives. Additional contradictions survive across G1–G6. |
| High 3 — Invalid controls | **Partial** | Original stale-slope mutation correctly invalidated. Other malformed controls still receive successful falsification credit. |
| Medium 1 — G2 symmetry | **Closed** | Identical bias and well-count discriminator verified at both boundaries. S3288–3298. |
| Medium 2 — Symbolic scope | **Partial** | S5 universal signs established and stdout corrected. S1 still assumes its limiting potential, while S36 and S228 retain exact first-principles proof claims. |
| Medium 3 — Certificates | **Closed** | All 96 ladder and 24 original certificates export the numerical qualification, positive margin and positive quartic coefficient. No affirmative interval-certificate claim remains. |
| Low 1 — Provenance | **Partial** | Single-read handling and Stage A numerator corrected. Stage C payload integrity remains unchecked by `main()`. |

**Three closed, four partial.**

### All eleven R2 High 2 mutation rows

Each test used an independent in-memory copy.

| # | Mutation | `RUN_VALID` |
|---:|---|---|
| 1 | Rename S2 / substitute truthy `"false"` | False |
| 1b | Substitute unrelated passing record under original S2 key | **True** |
| 2 | Individual gravity Hermiticity error of 10 | False |
| 3 | N512 scatter exponent changed to `−0.09932607394134874` | False |
| 4 | Zero N640 effective barriers and remove minima | False |
| 5 | Negative rW certificate margins and quartics | False |
| 6 | Six empty N512 3D records | False |
| 7 | Scale L8 polarizations by \(10^{-4}\) | False |
| 8 | Dense-check errors set to 1 | False |
| 9 | Relabel all Dirac measurements N192 | False |
| 10 | Delete wide-box q2 measurements | False |
| 11 | Zero underlying Hosotani measurements | False |

The G6 counterexample \(Z_{\rm sub}(q_2)=4Z_{\rm sub}(q_1)\) was rejected with stale extrapolations, including when the corresponding raw measurements were updated. With all dependent extrapolations corrected to zero, the confinement control correctly returned `UNEXPECTED_SURVIVAL`.

The R2 High 3 constant-cubic mutation with stale slopes produced **11 `INVALID_EVIDENCE` rows and `RUN_VALID=False`**. Updating the slopes and drift correctly produced `UNEXPECTED_SURVIVAL`.

All seven individual control reversals returned `UNEXPECTED_SURVIVAL` and invalidated the run.

## 3. Outstanding findings

### High 1 — Contradictory candidate evidence still passes

**S2866–2878, 2936–2972, 2997–3026, 3068–3117, 3136–3156, 3168–3235.**

The following fresh mutations each retained `RUN_VALID=True`.

| Component | Accepted contradiction |
|---|---|
| P50BA | Replace S2 with S4 while retaining the S2 key, or mark its linearity residual `"1"` |
| G1 | Set the half-step link error to 1 while retaining its cached cubic ratio |
| G2 | Delete all training measurements or make both frozen parameter pairs identical |
| G2 | Set every N640 displaced minimum to −1 |
| G3 | Set every rW midpoint potential to −1 while retaining positive certificates |
| G4 | Make every N512 q2 total polarization exactly zero while retaining cached \(M_3\) |
| G5 | Set every final kinetic amplitude to zero and `A_cont_analytic` to −1 |
| G6 | Reverse the physical wall-coordinate labels or remove both wide-box geometries by relabeling their transverse lengths |

The strongest counterexample is G4. S1285 defines

\[
M_3=\frac{4\Pi_{\rm tot}}{q^2}.
\]

I set all six N512 q2 fermionic contributions equal to the negative scalar contributions and updated their polarization summaries. Every actual \(M_3\) therefore equals zero. The validator continued accepting `0.041962217974120114` and reported `12.0%` geodesic error.

Correcting the derived \(M_3\) values and errors made both applicable candidates fail.

G3 also accepts an altered analytic slope reference that converts a failing rW slope into a passing result. G5's signed denominator at S3391 permits an impossible negative relative error.

### High 2 — Invalid controls still receive successful falsification credit

**S3077–3094, 3343–3375, 3430–3431, 3460–3465.**

I changed the spectral q2 scalar, fermionic and total polarizations to match the N512 measurements and updated the scalar comparison errors. Both physical responses then agreed exactly.

| Quantity | Value |
|---|---:|
| N512 measured \(M_3\) | 0.041962217974120114 |
| Reconstructed spectral \(M_3\) | 0.041962217974120114 |
| Stale spectral \(M_3\) | 0.02409995514937631 |

The spectral control received `KILLED_AS_EXPECTED` and the run remained valid. Correcting its cached \(M_3\) produced `UNEXPECTED_SURVIVAL`.

Separately, replacing the legacy GL error with Boolean `True` produced successful falsification credit through conversion to `1.0`.

The three-way verdict mechanism works when inconsistency is detected. Its coverage remains incomplete.

### Medium 1 — Stage C payload verification is incomplete

**S3682–3705, 3732–3734.**

All three source files are read once. Probe 50 canonical validation and Stage C's Probe 50 cross-reference work correctly.

However, replacing Stage C's payload digest with 64 zeros retained both `upstream_provenance_verified=True` and `RUN_VALID=True`. Changing `epsLiftRed` from `0.0025` to `0.025` while retaining the stale digest also passed upstream validation.

The current saved Stage C digest is independently correct. Future executions remain vulnerable to undetected changes.

### Medium 2 — Malformed evidence can abort verdict generation

**S3070–3094, 3256–3270, 3276–3279, 3570–3598.**

| Mutation | Observed outcome |
|---|---|
| Zero spectral reference \(M_3\) | `ZeroDivisionError` |
| Empty L4 seed list | `ValueError` |
| Missing corrected crystal Hessian | `KeyError` |
| Missing N640 record | `KeyError` |
| Empty wide-box profiles | `IndexError` during stdout preparation |

The last mutation initially produces eleven `INVALID_EVIDENCE` verdicts, but `main()` fails before exporting them.

### Low 1 — Residual symbolic-proof overstatement

**S36, 228, 234–258, 366–393. O5.**

The corrected stdout wording is appropriate. S5 now checks universal symbolic positivity and strict monotonicity. Independently, each positive-weight exponential term has derivative

\[
-\frac{y^2}{\sqrt{x_0+y^2u}}
e^{-2\sqrt{x_0+y^2u}}<0
\]

on the stated positive domain.

S1 still begins with the assumed density-limit potential. The remaining first-principles proof descriptions overstate its demonstrated scope.

## 4. Scientific and statistical verification

Independent reconstruction from the saved measurements found no discrepancies in the checked training fits, held-out statistics, six extrapolation fits, fixed-volume slopes, certificate records, electromagnetic subtraction identities, gravity comparisons, jackknife uncertainties or Dirac summaries.

| Check | Verified result |
|---|---:|
| Crystal Hessian discrepancy | 2.6645352591003757e-10 |
| Candidate N640 bias / individual barrier | 0.49044685201492205 |
| Control N640 bias / individual barrier | 1.207933557266043 |
| Candidate N640 bias in SE | 3.472905505803222 |
| Candidate RMS / effective barrier | 0.7524614043890533 |
| Held-out scatter exponent | 0.5678748787188611 |
| rW upper slope | 0.02011870483358425 |
| L66 subtracted endpoint ratio | 0.526815814627088 |
| L48 subtracted endpoint ratio | 0.4831187151985317 |
| Dirac residual decay exponent | 0.48379125617915447 |

G2 applies the same strict `0.75` bias threshold and minimum four-well count to both preparations. Boundary mutations confirmed this symmetry.

The finite-box bias improvement is supported. Compatibility with the physical slab tilt budgets remains unestablished. The thermodynamic intercept uncertainties remain conditional on frozen training parameters.

## 5. Provenance and engineering

All independently reconstructed saved hashes match.

| Artifact | SHA-256 |
|---|---|
| Companion script | `9936cde0d45f86a3cc14a73956967561dadbdafddca6d071e9305fd5ee9870c5` |
| Probe 50 file | `0ba76769bea353fd7588dfe2e0a467542fb9953603f252370d9b07f8d7af4b46` |
| Probe 50 canonical payload | `73fc1dfc8cf16f158c7dc4bb3b70726badba7617a6d0a3bddb4d2558907946be` |
| Stage C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage C compact Wolfram payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Companion canonical payload | `b6728fc3e68881ca60e56a387e998046cf97810179281e3e8b40c13aa34d0771` |

- Both upstream files match their committed bytes at `68000f1d` and `34084ab5`, respectively. All seven upstream source hashes match.
- Reconstructed stdout matches all **4,683 bytes**.
- Reconstructed matrix matches four scoped passes, seven killed controls and 43 null gate cells.
- Recursive runtime and worker-count exclusions verified.
- AST assertions, RNG usage and stray exclamation marks count **0 / 0 / 0**.
- `py_compile` passed using a byte-identical in-memory source copy with bytecode captured in memory.

## Final disposition

Retain the saved numerical measurements and the corrected G2, G6 and certificate reporting. The scoped perturbative electromagnetic conclusion remains supported.

Acceptance of the full verification suite remains blocked by contradictory candidate evidence and invalid controls receiving successful falsification credit. These are demonstrated validator defects. The independently checked saved measurements themselves remain internally consistent.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 2 | 2 | 1 | **5** |

VERDICT: UNRESOLVED