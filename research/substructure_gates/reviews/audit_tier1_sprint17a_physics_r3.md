# Tier-1 Sprint 17A — Round 3 final physics audit

**One blocking numerical-integrity finding remains in Gate 2C.** Both requested optimizations and the sharp-endpoint comparisons are implemented correctly. The convergence requirement remains incomplete.

I independently audited the supplied script and JSON at repository HEAD `f44b88065`. Both artifacts are untracked. This was an analytical audit with independent arithmetic checks against the saved results, without a solver rerun.

## 1. Gate 2C resolution

| Requirement | Status | Script lines |
|---|---|---|
| Coherent and incoherent optimizations, \(m=1,2\) | Resolved | 1157–1180 |
| Preparation identity, optimizer success, energy and occupations | Resolved | 1170–1179 |
| Direct sharpness criterion \(<10^{-3}\) | Resolved | 1169, 1183–1186 |
| All five sharp endpoints included in reference | Resolved | 1147–1155 |
| Exact local relay variance | Resolved | 1115–1120 |
| Restricted finite-slab and isolated-face qualification | Resolved | 1220–1225 |
| SCHA convergence across every evaluation | **Incomplete** | 1148–1154, 1160–1168 |

The saved optimization results are internally consistent.

| Preparation | \(m\) | \(n_{\rm opt}\) | \(E_{\rm opt}\) | Maximum sharpness deviation |
|---|---:|---|---:|---:|
| Coherent | 1 | `[0]` | 0.2681778568421389 | 0.0 |
| Coherent | 2 | `[0,1]` | 0.2681802686841068 | 0.0 |
| Incoherent | 1 | `[0]` | 0.2681778568421389 | 0.0 |
| Incoherent | 2 | `[0,1]` | 0.2681802686841068 | 0.0 |

All four report successful optimization and final SCHA convergence.

I independently recovered all five endpoint energies from the sharp-film table and isolated-face relay tension to within \(3.56\times10^{-15}\). The midpoint variance is correctly `0.0274658203125`.

Both \(m=2\) optima remain local sharp solutions, above the best admissible sharp reference by `0.00000241184196791977`. The restricted diagnostic qualification is appropriate.

## 2. Remaining blocking finding

**Script lines 234–235, 1148–1154, 1160–1168, 1196 and 1227. JSON line 621.**

The SCHA solver returns `(0.0, iters, False)` upon nonconvergence.

The optimization objective at line 1161 extracts only `total_per_face`, discarding `scha_ok` for every intermediate Nelder–Mead evaluation. Line 1168 accumulates convergence only for the final optimized profile. The sharp-endpoint evaluations at lines 1148–1154 similarly discard their convergence flags.

Consequently, `all_scha_converged: true` does not establish convergence across all evaluations. An unsuccessful intermediate solve can supply an invalid energy to the optimizer and influence its trajectory.

**Required fix:** Accumulate convergence inside the shared evaluator immediately after line 1112, initializing the accumulator before any evaluations. Alternatively, raise upon any unsuccessful SCHA solve. Apply this to scan points, sharp endpoints, every optimizer objective evaluation and final optimized profiles. Regenerate the results and verify complete convergence.

There is no evidence in the saved results that an intermediate solve actually failed. The requested numerical guarantee remains unverified.

## 3. Minor Round 2 corrections

Both are resolved.

- **Lines 13–15, 292–294, 383.** Correctly distinguish the orbital attraction \(9/16\), additional Wilson attraction `0.1800117819232981`, and total attraction `0.7425117819232981`.
- **Lines 1593–1594.** The derived loaded \(L=32\) same-sign bias `0.0007053054131249166` and separately imposed \(+5\times10^{-4}\) control are retained. Their respective advanced fractions are `0.0019947645167920783` and `0.0020001044920659066`, with the correct response sign.

## 4. Regression assessment

| Gate | Assessment |
|---|---|
| 1A–1E | No regression found in contact projection, relay normalization, conditional bounds, warped BVP or partial step tension. |
| 2A–2B | No regression found. Five conditional positive lower-bound rows remain distinguished from ten positive diagnostic comparisons. Loaded wall margin remains `0.7665348421176984`. |
| 2C | Physical expressions and saved sharp solutions consistent. Convergence coverage remains incomplete. |
| 3A–3B | No regression found in boundary calibrations, composite tensions, nucleation geometry, defect signs or parity-conserving ED. |
| 4 | All seven saved calibration and negative controls remain consistent. |

The restricted sharp-interface evidence survives this audit. Complete clearance requires the remaining convergence-accounting correction.

VERDICT: REJECTED — NEEDS FIX