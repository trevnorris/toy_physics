# Probe 58H-2A — Independent R2 audit

**Scope:** All six requested files, inspected read-only against HEAD `2a1321ac8`. The v2 diagnostic, JSON, stdout and R1 review are untracked. The immutable engine matches its committed version.

No files were modified. All adversarial mutations were confined to memory. I did not rerun the production Voronoi simulation.

## 1. Resolution of R1 findings

| R1 finding | R2 assessment |
|---|---|
| #1 HIGH — Standalone validation | **Partially resolved.** The original attacks are rejected. Additional bypasses remain, and the supplied document fails standalone validation here. |
| #2 HIGH — Independent zero-strain preparation | **Resolved.** Stage 1b independently regenerates each seed, executes 32 Lloyd iterations and evaluates all eight twists. |
| #3 MEDIUM — Control coverage | **Partially resolved.** Exact case sets and uniqueness are enforced. Nonfinite intermediate measurements can still disappear during aggregation. |
| #4 MEDIUM — Lloyd fallback | **Resolved for the specified threshold.** The post-fallback guard works. The bisector and non-simple-vertex limitations remain. |
| #5 MEDIUM — Periodic face tracking | **Resolved in generation.** The winding correction and reference choices are correct. Standalone validation leaves the resulting metadata unchecked. |
| #6 MEDIUM — Continuum verification | **Substantially improved, partially resolved.** Expanded checks are genuine, with remaining independence gaps demonstrated by mutation. |
| #7 LOW — Interpretation | **Resolved.** The reversal qualification and spinor-share denominator flags are present and arithmetically correct. |

## 2. Independent numerical reconciliation

| Check | R2 result |
|---|---:|
| Mesh records | 584 |
| Individual twist records | 4,672 |
| Signed \(E\) identities | 28,032 exact |
| Sector-additivity identities | 18,688 exact |
| Periodic flip records | 912 consistent |
| Upstream amplitude comparisons | 1,920 |
| Matched pooled slopes | 468 |
| Walsh coefficients | 3,744 |
| Paired comparison configurations | 648 |
| Statistical summary blocks | 8,061 |
| Maximum pooled-slope discrepancy | `1.4210854715202004e-14` |
| Maximum Walsh discrepancy | `5.637851296924623e-18` |
| Maximum upstream raw discrepancy | `5.785293251403534e-12` |
| Maximum upstream frozen discrepancy | `4.873831373208848e-12` |
| Stdout reproduction | Exact byte match |

Both canonical payload hashes and both source-file hashes match. The v2 payload SHA-256 is `5090f84db311b74f3e1ae18c5a10878f12353a1f2555f9e39f671bb8eb73e508`.

All archived control identities, available case extrema, Fourier-block relative errors, reversal statistics and spinor-share flags reconcile. The saved ensemble summary also reproduces exactly through the diagnostic's aggregation function using the archived continuum references.

**The principal numerical result survives R2.** For K0_fixed, eight-sign, \(s=0.050\), rearranged-minus-aged at \(k=16\), the independently reconciled paired slope difference is `-0.6006936343196049`, with 95% Student-t CI `[-0.6637340764715322, -0.5376531921676776]`. All eight differences are negative. The signed spinor contribution is `0.9591549866965842` of the total discrepancy change.

## 3. New v2 code paths

**Stage 1b.** Lines 1503–1538, 1782–1804 and 2704–2722 implement separate preparation and optical evaluation. Instrumented execution with stubbed expensive kernels confirmed 256 Lloyd calls and eight optical evaluations. Independent coordinate and optical perturbations of `1e-7` both triggered rejection. The archive reports zero discrepancies for every seed. Independent execution of the original production trajectories cannot be established from the saved summaries alone.

**Periodic winding.** Lines 790–792 and 846–895 use the correct convention:

\[
n_{\mathrm{eff}}=n_{\mathrm{wrap}}+w_i-w_j.
\]

This follows directly from the engine's displacement convention at lines 1059–1062. Synthetic multiple-axis crossings, reversed edge orientations and self-image faces produced zero false flips with the implemented sign. The opposite sign produced a flip fraction of `0.75`. A genuine single adjacency change was detected correctly. All 912 archived references and count identities reconcile.

**Lloyd fallback.** Injected post-fallback discrepancies of `2e-9` and `2e-10` respectively triggered rejection and passed the local threshold. The archive records 23 fallback facets, with maximum discrepancy `3.287628866812318e-12`.

**Continuum.** The 16 Fourier-block cases cover four fibers, two strains and two polarizations. The cutoff comparison covers all eight twists at both designated strains. The saved Fourier-block maximum is `4.293372130567788e-09`. I found no sign error in the Wilson derivative, Clifford terms, Hessian normalization or strain factors.

## 4. Adversarial validation

The original document failed live continuum comparison. For isolated mutation testing, I therefore constructed a passing in-memory baseline using locally recomputed continuum references and their dependent summaries. Every mutated payload was rehashed. Expensive invariant continuum computations were memoized for repeated tests. The principal substitution bypass was also confirmed with the unmodified validator.

| Mutation | Result |
|---|---|
| Remove control identities | Rejected |
| Duplicate evenness cases | Rejected |
| Remove mandatory FD gauge measurement | Rejected |
| Remove script hash, sector, alter seed group and continuum slope | Rejected |
| Alter raw total and regenerate summary while retaining stale \(E\) | Rejected |
| Alter raw amplitudes consistently with \(E\) and sector sums | Rejected by upstream parity |
| Alter fresh-box zero-strain optical result | Rejected |
| Exceed Lloyd fallback threshold | Rejected |
| Duplicate Fourier-block case | Rejected |
| Falsify spinor denominator flag | Rejected |
| Insert impossible geometry values | **Accepted** |
| Falsify flip counts, reference and invariance flag | **Accepted** |
| Remove Lloyd trajectory logs and insert negative coordinate error | **Accepted** |
| Substitute raw optics for rearranged zero-strain optics | **Accepted** |
| Substitute aged optics for rearranged optics at both \(s=\pm0.05\) | **Accepted** |
| Replace all Fourier cases with empty objects | **Unhandled ValueError** |

---

VERDICT: UNRESOLVED

1. **[HIGH] The supplied v2 JSON fails standalone validation.** Diagnostic lines 2418–2425 compare recomputed floating-point continuum tables through exact canonical hashes. Under Python 3.12.3, NumPy 1.26.4 and SciPy 1.15.3, 264 continuum fields differ. The largest design-level amplitude difference is only `6.938893903907228e-18`. Both Fourier-block calculations pass their numerical thresholds. Replace exact floating-point replay equality with explicit numerical tolerances while retaining exact archive-integrity and provenance hashes.

2. **[HIGH] Standalone validation still accepts substitution of the primary experimental result.** Lines 2556–2653. Replacing all 16 nonzero-strain \(k=16,\ s=\pm0.05\) rearranged optical tables with their aged counterparts, retaining the distinct geometry records and regenerating summaries and digest, returned `(True, [])`. The principal paired effect became exactly zero. The archive needs independently anchored measurement provenance to detect such substitution. The zero-strain aged/rearranged equality should also be enforced directly.

3. **[MEDIUM] Nonfinite control measurements can produce a passing, serializable control report.** Lines 1232–1239 and 1294–1363. With injected NaN physical FD measurements and evenness spectra, `run_expanded_controls` returned `passed=True` and reported zero errors. Python's running maxima silently discarded the NaNs. Require finite intermediate measurements before aggregation, nonnegative error fields and persisted per-case step-halving measurements.

4. **[MEDIUM] Continuum checks retain material independence gaps.** Lines 476–632. Doubling the minimal paired normalization passed every internal continuum check. Independently, increasing only the `001` smooth-VR2 fermion \(Z_3\) at \(s=+0.025\) by 10% passed and changed the eight-sign slope from `3.9604578804241166` to `4.071779286476398`. The block check duplicates the analytic expression outside the production summation function. Add an independent normalization check and connect the matrix controls directly to the production momentum-sum implementation.

5. **[MEDIUM] Geometry, topology and trajectory validation remains incomplete.** Lines 2287–2323 and 2577–2631. Negative conductance, impossible face counts, inconsistent volume statistics, fabricated flip metadata and missing trajectory logs were accepted. Enforce available geometric identities, reference-specific count conservation and mandatory trajectory coverage.

6. **[LOW] Malformed Fourier records can crash validation.** Line 2415 calls `max()` on a potentially empty filtered iterable. Sixteen empty case dictionaries reproduce the exception. The validator should return structured rejection.

7. **[NOTE] No archived numerical contradiction overturns the principal history effect.** The outstanding findings concern validation reliability, control robustness and independent certification. The saved equal-age result, its predominantly spinor contribution and its statistical qualifications are supported by the inspected measurements.