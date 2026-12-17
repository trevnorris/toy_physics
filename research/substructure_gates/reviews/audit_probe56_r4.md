# Probe 56 — Independent Round 4 Audit

**Verdict — NOT CLEAR**

**Critical 0 / High 1 / Medium 3 / Low 2**

| Area | Assessment |
|---|---|
| Archived static infrared gravitational exchange | SCOPED CLEAR |
| Real-space inversion and thin-wall comparison | SCOPED CLEAR |
| Breathing resonance and screening | SCOPED CLEAR |
| Validator and evidence integrity | NOT CLEAR |
| Determinism, guard receipts and upstream pins | CLEAR |

**Scope.** Independent read-only audit of `probe56_v4` at HEAD `0791b673bc2a20ebf5142e8733008ae735365fba`. I examined the implementation, archived measurements, prior findings, both determinism runs and the three pinned dependencies. I independently reconstructed digests, exercised the validator and CLI, and checked physical and arithmetic relationships.

I did not replay production numerical or CAS jobs. The mandatory guard creates repository-local logs, conflicting with the read-only mandate. Field-level regeneration therefore remains outside this audit.

No repository files were modified. No commits were created.

**The archived infrared result survives review.** Overall clearance remains withheld because additional physically contradictory records pass all six gates with independently reconstructed digests and regenerated companion stdout.

## 1. Round 3 findings disposition

References below use [P56](research/substructure_gates/utils/probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening.py), [JSON](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json), [stdout](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt) and the [Round 3 report](research/substructure_gates/reviews/audit_probe56_r3.md).

| ID | Disposition | Independent evidence |
|---|---|---|
| R3-H1 | **PARTIALLY RESOLVED** | All original examples rejected. Both norm inequalities, omitted-stress triangle, seven conservation gates, thickness bounds, scalar preparation, asymmetric pins, Hamiltonian gate and five production cross-links work. BVP convergence and additional exact physical identities remain insufficiently constrained. P56:2485–2538, 3037–3217, 3410–3432. |
| R3-M1 | **RESOLVED** | Original duplicated measurements, reversed ordering, positive response, excessive `gww_rel_res`, K3 leakage above unity, Window B sign reversal and inconsistent residue all rejected. G5 rejects invalid cutoff ordering and excessive tail-shift disagreement. P56:2603–2619, 3562–3592, 3882–3919, 4028–4085. |
| R3-M2 | **RESOLVED** | All 18 Yukawa contributions reproduced exactly. Both decomposition identities hold across nine radii. All nine thin-wall values reproduced exactly through the uncached upstream implementation. All three Probe 54 pins agree. Coordinated Yukawa/remainder substitutions rejected. P56:3701–3747. |
| R3-L1 | **RESOLVED** | Explicit and automatic companion checks reject CRLF, CR, extra bytes and mismatched Run A stdout. Genuine companions pass. P56:4388–4406. |
| R3-L2 | **RESOLVED** | Both Robin lists receive unconditional schema validation. Failed T3 with successful predicates and malformed nested lists exit 1 even with `--allow-failed-run`. Consistent failed evidence exits 0 only with that option. P56:2949–2975. |
| R3-L3 | **RESOLVED** | The extraction comment and printed summary qualify constant-contact invariance with the prescribed quadratic subtraction. Independent constant shifts preserve fitted parameters. Reversing quadratic subtraction changes them. P56:1725–1729, 4285. |
| R3-L4 | **RESOLVED** | Revised comment correctly separates diagonal, Eww, Exw and source-normalized accuracy. All four archived maxima satisfy the stated bounds. P56:1523–1525. |

**Disposition total — 6 resolved, 1 partially resolved, 0 open.**

## 2. New findings

### High

#### R4-H1 — The infrared gate accepts reversed gravitational amplitudes

**P56:959–964, 1237–1289, 1338–1343, 3291–3324.**

Negating these three fields in the first momentum row preserves every reported WarpPeak gamma and S/D ratio.

```python
for key in ("a_pk", "p_pk_gam", "p_pk_coinc"):
    q_scan[0][key] *= -1
```

The resulting document returns `(True, True, [])`. The companion-checked CLI exits **0**.

The tensor problem has positive stiffness, positive momentum and exterior Robin contributions, and a negative source for WarpPeak. Its photon and coincident tensor overlaps must therefore be negative. The mutation reverses both.

A separate mutation doubling all three amplitudes also passes. The genuine infrared normalization is

\[
\frac{q^2a_{\rm pk}}{-4\pi G_4}
=1.0000001002119772.
\]

The validator accepts its doubled value while retaining the original `G4_unfitted`.

**Required correction.** Enforce tensor-overlap signs and independently check the infrared pole normalization against the unfitted Newton constant.

### Medium

#### R4-M1 — G2 accepts impossible convergence and residual evidence

**P56:1101, 1141, 1174, 1205, 1213–1223, 1392–1411, 2527–2537, 3177–3217.**

The following independently re-signed mutations pass all six gates.

| Accepted mutation | Contradiction |
|---|---|
| Scalar `max_ode_res = 5e-9` | Successful solver tolerance is `1e-11`. |
| Dirac `max_ode_res = 5e-9` | Successful solver tolerance is `1e-10`. |
| K4 `cons_err_fd4 = 5e-5` | The prescribed stress cancels identically. |
| Both omitted-`pp` norms set to `1`, with corrected jump factor | The removed stress has normalized magnitude exactly `0.5`. |
| Scalar `op_scale_eww = 0.9 * src_scale`, with adjusted relative residual | Every diagonal operator scale explicitly includes `src_scale` in its maximum. |

I checked the installed SciPy `solve_bvp` implementation. Successful termination requires no remaining intervals above the requested RMS tolerance. The common G2 threshold `1e-8` leaves a genuine inconsistency.

For K4, an additional necessary inequality is

\[
\left|
\frac{\|E_{11}-E_{22}^{\rm omit}\|_\infty}{S}
-\frac12
\right|
\le
\frac{\|E_{11}-E_{22}^{\rm with}\|_\infty}{S}.
\]

The archived right-hand side is `7.198086673178008e-13`. The mutation violates this by approximately `0.5`.

**Required correction.** Enforce solver-specific successful-convergence bounds, algebraic K4 identities, omitted-stress magnitude and operator-scale floors.

#### R4-M2 — The numerical gauge experiment can become vacuous

**P56:1646–1686, 2555–2557, 3326–3356.**

Both mutations pass with regenerated gates and companion stdout.

- Set `overlap_orig`, `overlap_shifted` and `overlap_rel_change` to zero.
- Set `single_point_Phi0_shifted = 4 * single_point_Phi0_orig` and its relative change to `3`.

The prescribed gauge transformation bounds the latter change by

\[
0.35e^{-1.2^2/16}=0.31987591484492983.
\]

The genuine archive reports `0.31987591484492994`, consistent with floating-point rounding.

**Required correction.** Require nonzero reference overlaps and verify the prescribed gauge displacement magnitude.

#### R4-M3 — K1 monotonicity permits an impossible response normalization

**P56:1436–1465, 2356–2364, 4028–4063.**

Halving only the middle K1 row's `phi_eff` and `ht2_eff` preserves strict ordering, gamma, S/D and the archived constraint residual. Validation succeeds and the CLI exits 0.

For normalized source vector \(b\), the positive flat-space operator satisfies

\[
b^\mathsf{T}A^{-1}b
\geq\frac{1}{\mathbf1^\mathsf{T}A\mathbf1}.
\]

The implemented Robin and quadrature terms therefore imply

\[
|\Phi_{\rm eff}|
\geq\frac{2}{3M(36q^2+2q)}.
\]

| Middle K1 measurement | Magnitude |
|---|---:|
| Lower bound | 6.508474060363314 |
| Genuine response | 6.524513118221176 |
| Accepted mutation | 3.262256559110588 |

The smallest-momentum genuine row falls below its exact-arithmetic bound by `5.613968832030025e-07` relatively, warranting a numerical allowance consistent with its measured constraint error.

**Required correction.** Add a conditioning-aware normalization bound or independently reconstruct the flat response.

### Low

#### R4-L1 — Fixed parameters and identical measurements use permissive tolerances

**P56:3037–3054, 3410–3422.**

The genuine `M50_cubed` equals the pinned specification exactly at `326.1496582740337`.

Multiplying it by `1.00005`, inversely adjusting `I_tot_fe`, and updating dependent comparisons passes validation. The specification tolerance is `1e-3`.

All five genuine production refinement cross-links agree exactly. Single-ULP changes to the three amplitudes and proper thickness also pass because the cross-link tolerance is `1e-12`.

Use exact equality for copied constants and identical deterministic measurements where appropriate.

#### R4-L2 — Some archived secondary observables remain unverifiable

**P56:1984–1987, 2082–2083, 3650–3806.**

At the final radius, independently replacing either `gamma_L` or `wep_L_R_rel` with `1e20` passes validation.

Their underlying left/right potentials and tensor overlap are calculated but omitted from the archive. Consequently, the validator cannot reconstruct those observables.

Archive the necessary amplitudes or explicitly identify these fields as unchecked secondary diagnostics.

## 3. Independent verification summary

### 3.1 Mutation testing

I independently reconstructed canonical payload and envelope digests for applicable mutations. Tests used in-memory documents and read-only CLI input pipes.

| Targeted tests | Result |
|---|---|
| Both Einstein difference inequalities across four sources | 16/16 rejected |
| K4 omitted-stress triangle violations | 2/2 rejected |
| Gross BVP residual failures and gate boundaries | 4/4 rejected |
| All seven source conservation failures and boundaries | 14/14 rejected |
| Thickness bounds | 6/6 rejected |
| Scalar mass and quadratic contact sign | 4/4 rejected |
| Background pins, exchange and Hamiltonian | 5/5 rejected |
| Production refinement cross-links and common gamma shift | 6/6 rejected |
| K1 and K3 controls | 8/8 rejected |
| Window B mutations | 9/9 rejected |
| UV cutoff and tail mutations | 8/8 rejected |
| Real-space and coordinated decomposition mutations | 64/64 rejected |
| Malformed or contradictory failed-proof records | 8/8 rejected |
| Consistent failed-proof records | 2/2 correctly classified |

The independent exhaustive regression sweep produced:

| Mutation | Attempts | Accepted |
|---|---:|---:|
| Dictionary-key deletion | 1,377 | 0 |
| Numeric → `False` | 1,201 | 0 |
| Numeric → `True` | 1,201 | 0 |
| Boolean → integer | 31 | 0 |
| Boolean reversal | 31 | 0 |
| Empty string | 84 | 0 |
| Invalid Unicode surrogate | 84 | 0 |
| Arbitrary replacement string | 84 | 0 |
| Stray runtime | 101 | 0 |
| Corrupted proof predicate | 46 | 0 |
| Zero Einstein normalization measurement | 32 | 0 |
| Key diagnostic perturbed by 1% | 28 | 0 |
| Numeric → `-999` | 1,201 | 22 |
| Numeric → `1e20` | 1,201 | 39 |

**Total — 6,702 mutations, zero uncaught validator exceptions.**

The last two rows are exploratory domain tests. Their acceptance counts include designated runtimes and insufficiently constrained measurements. Round 3 recorded 70 and 105 acceptances respectively, so v4 materially improves coverage.

### 3.2 Archived physics and arithmetic

| Quantity | Independently verified value |
|---|---:|
| IR physical-photon gamma | 0.9999999498910492 |
| IR physical-photon S/D | -0.1666666541394286 |
| Maximum diagonal Einstein operator residual | 3.288485798870649e-07 |
| Maximum Eww operator residual | 0.0005246735094548674 |
| Maximum independent Exw FD2 residual | 0.00014234524186214142 |
| Maximum diagonal source-normalized residual | 0.003737334980778953 |
| Dirac fitted \(m_b^2\) | 0.00017162699492955676 |
| Scalar fitted \(m_b^2\) | 0.00016819000948786433 |
| Archived Window B \(m_b^2\) | 0.00017162675613753854 |
| Observed normalized UV cutoff shift | 0.0015478051775814684 |
| Analytic Yukawa cutoff shift | 0.001501820669108428 |
| Relative cutoff-shift disagreement | 0.030619174059136833 |

The cutoff-shift disagreement satisfies the `0.2` G5 criterion. An independently constructed 21% disagreement fails G5.

All nine uniform-sphere T5 ratios reproduce using the equivalent hyperbolic-function expression, with maximum relative difference `1.9984014443252818e-15`.

**Matched-width inversion across all nine radii**

| Source | Maximum \(\lvert\Delta\gamma\rvert\) | Maximum relative \(\Phi\) discrepancy |
|---|---:|---:|
| WarpPeak | 8.274480418624108e-07 | 2.605077651105527e-08 |
| Scalar | 6.845428474977489e-05 | 4.938439684443675e-05 |
| Dirac | 3.534407935812389e-05 | 1.9827891984963202e-05 |

All satisfy the `2e-4` criterion. Agreement remains conditional on the shared Green's function and analytic restorations.

### 3.3 Determinism and guard receipts

| Check | [Run A](_scratch/s11c/p56_v4_detA/outcome.json) | [Run B](_scratch/s11c/p56_v4_detB/outcome.json) |
|---|---:|---:|
| Guard / child exit | 0 / 0 | 0 / 0 |
| `limitsVerified` | true | true |
| `stderrBytes` | 0 | 0 |
| Memory cap, bytes | 17179869184 | 17179869184 |
| Observed peak, bytes | 170315776 | 173035520 |
| Swap cap / observed swap | 0 / 0 | 0 / 0 |
| Resource samples | 28 | 28 |
| Runtime deadline | Infinity | Infinity |
| Regenerated stdout byte-exact | Yes | Yes |

**Bit-exact determinism passes.** Raw JSON differs exclusively at the three designated runtime values. Raw stdout differs exclusively at its runtime line. Both companions match the corresponding guard stdout byte-for-byte.

Independently reconstructed digests agree across both runs.

**Payload SHA-256**

```text
d793e7b09fa21aceb21f77ac984e38afabbd53161e7b7a18d41b818238704e22
```

**Envelope digest**

```text
afe7c2a876c6108135102ca925fc45eda4697f2e4425ff69983c8ff9b2baa06a
```

**Audited script SHA-256**

```text
60013b7dfd5ad7562af3c43219bfc29f9162eb5867640b5a423cd04d0da6b60a
```

AST inspection found **zero assertions and zero RNG imports or calls**.

### 3.4 Upstream pins

All three dependencies match byte-for-byte across the working tree, Git index, HEAD and specified commits.

| Dependency | Commit | SHA-256 prefix | Result |
|---|---|---|---|
| [Probe 54 script](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py) | `6d8a2d011` | `57dab23c58eda121` | Exact |
| [Probe 54 JSON](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json) | `6d8a2d011` | `7f205fe697b02fcf` | Exact |
| [Stage C2 JSON](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json) | `d459bf9c5` | `4b49ff9425d7b34e` | Exact |

The Probe 54 canonical payload digest independently recomputes exactly. The three Probe 56 artifacts remain untracked.

---

## Final disposition

**Retain the archived static M-G3 result. Withhold overall clearance.**

The principal physical measurement remains supported:

\[
\boxed{\gamma_{\rm IR}=0.9999999498910492,\qquad
S/D=-0.1666666541394286.}
\]

Round 4 establishes substantial validator improvements and confirms every original Round 3 mutation is rejected. The remaining clearance blockers concern physical evidence integrity, particularly infrared amplitude normalization, successful BVP convergence, the omitted-stress control and the gauge experiment.

E01, S02, S03, S04 and E06-2 remain open. The calculation supplies conditional static gravitational exchange and screening evidence. It leaves the independent derivation of dynamical two-body Newtonian free fall unresolved.