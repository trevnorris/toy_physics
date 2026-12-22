## Round-3 physics audit

**M1 — Möbius decomposition correct. One physical qualification remains.**

All 16 subsets are accounted for in the identical 23,985-dimensional even-sector Hilbert space, including the analytically zero empty-subset energy. No cyclic symmetry is assumed.

All four omitted-bond mappings at lines 1675–1678 are correct.

| Omitted bond | Retained bonds | Adjacent indices | Opposite index |
|---|---|---|---|
| 0 | 123 | 1, 2 | 1 |
| 1 | 230 | 2, 3 | 0 |
| 2 | 301 | 3, 0 | 1 |
| 3 | 012 | 0, 1 | 0 |

Independent inclusion-exclusion reproduces the saved no-swap results at \(u=0.022\).

| Contribution | Energy | Ratio over \(u=0.010\) |
|---|---:|---:|
| Adjacent blocking | \(+1.03863748\times10^{-8}\) | 23.42435 |
| Opposite dimers | \(+6.77082640\times10^{-10}\) | 23.42453 |
| Three-bond sum | \(-4.98287230\times10^{-13}\) | 113.37113 |
| Four-bond ring exchange | \(-4.51756767\times10^{-9}\) | 23.42280 |

The signs and perturbative orders agree with hard-core blocking, repulsive parallel-dimer cost, sixth-order three-bond contributions and attractive fourth-order ring exchange through \(1111\).

Both single-bond asymmetries agree. All three saved Möbius identity errors are below \(10^{-18}\).

**Remaining defect — line 1641.** The assertion that single-bond subtraction cancels *all* \(O(u^2)\) terms holds only without internal swaps. With swaps, distinct bond excitations communicate through the unperturbed resolvent. The full-swap residual ratio is \(4.834293334868543\), consistent with quadratic scaling (\(4.84\)). The decomposition itself remains valid.

**M2 — Closed.** Lines 15–31 and 765–767 correctly qualify the diagnostic two-face integral and finite-momentum \(k=\pi/2\) ladder secant.

**H1 — Comparison logic corrected, numerical inequality still incorrect.** Line 1887 correctly recognizes that two lower bounds cannot establish endpoint ordering. However, the certified exterior lower bound is \(0.00034591389372920104\), which cannot be rounded upward to assert \(\ge 0.000346\). Use \(\ge 0.0003459\) or an approximate equality for the reported bound.

**Run8 — Verified.** All 29 stdout lines match JSON and source formatting, excluding independently printed gate timings. Both exit codes are zero, `stderrBytes=0`, `limitsVerified=true`, and `guardReason=null`.

Read-only audit completed. No files modified or eigensolvers rerun.

PHYSICS BUG FOUND