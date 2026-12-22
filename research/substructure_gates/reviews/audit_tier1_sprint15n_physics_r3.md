# Round 3 final blind physics audit — Sprint 15N

**Both requested Round 2 corrections are implemented in their targeted locations. Two residual inconsistencies elsewhere in the script prevent unconditional clearance.**

I inspected exclusively the three authorized files, without modifying files or rerunning the computation.

## 1. Gate 2 — Markov residual and continuum qualification

| Check | Assessment |
|---|---|
| Whitened covariance formula, Python 1136–1138 | Correct |
| Tested separations \(n=2,\ldots,6\) | Correct |
| Revised bound \(\leq 2.1\times10^{-12}\) | Correct |
| Python 1165 finite-momentum comment | Correct |
| Python 1485 and JSON 2019 | Identical and correctly qualified |

The regenerated JSON supports both reported measurements.

| \(k\) | Saved maximum residual | Reported |
|---|---:|---:|
| 0.025 | \(2.0213227571453603\times10^{-12}\) | \(2.021\times10^{-12}\) |
| 0.050 | \(8.789864942340472\times10^{-13}\) | \(8.79\times10^{-13}\) |

**Remaining inconsistency:** Python line 18 still claims `exact 1-slab Markov transfer ||C(n) - R1^n||`. This omits whitening and overstates what the finite numerical test establishes. It should describe the measured whitened-covariance residual over the tested separations.

## 2. Gate 3 — Refinement and coupling qualifications

**The revised module docstring at Python 29–37 satisfies every requested qualification.**

- Fixed lattice-unit coupling is explicit.
- At fixed curvature, halving \(a\) quarters \(\epsilon\).
- The correct refinement comparison is \(0.004\rightarrow0.001\).
- The \(a^3\) Regge versus \(a^2\) Fan scaling caveat is explicit.
- All five sampled coupling signs agree with the JSON.

The independently recomputed refinement ratios are **15.999880395173035** for Fan and **15.996821134829375** for Regge.

**Remaining inconsistency:** Python line 1276 describes a fourfold reduction using `0.004 -> 0.001 -> 0.0005`. The second transition halves \(\epsilon\), corresponding to \(a\rightarrow a/\sqrt2\). It should give the two valid quartering pairs, `0.004 -> 0.001` and `0.002 -> 0.0005`.

Line 1300 also calls the scaling “exact” despite the approximate numerical ratios and tolerance-based predicate.

## 3. Regression assessment

I independently verified all 32 saved odd/even decompositions, Richardson extrapolations, repeated coupling preparation, control summaries, four gate predicates and serialized scope notes. All agree.

I found no new substantive mathematical or numerical defect. The remaining issues are reporting inconsistencies and require no apparent computational rerun.

## Final verdict — UNRESOLVED / NEEDS FIX

**Exact scope:** The computational results, revised JSON, Python 1165 comment and Gate 3 module docstring are scoped clear. Complete script-and-JSON scientific reporting remains unresolved because Python lines 18 and 1276 retain inconsistent mathematical descriptions. Line 1300 should also be qualified.