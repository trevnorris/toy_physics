# Tier-1 Sprint 17A — Round 2 physics audit

**Four of the five blocking findings are resolved.** Gate 2C still lacks the requested incoherent optimizations. The remaining numerical evidence supports the restricted sharp-interface conclusion, subject to the qualifications below.

I audited the supplied script and JSON at repository HEAD `f44b88065`. Both artifacts are untracked. The mandatory numerical execution guard could not access the systemd user bus, and escalation requests failed. This is an independent analytical audit with numerical consistency checks against the saved results, without an independent rerun.

## Round 1 resolution

| Finding | Status | Script lines | Assessment |
|---|---|---|---|
| 1. Conditional Schur bounds | Resolved | 933–947, 1050–1059, 1175–1186 | Five conditional positive rows are distinguished from ten positive diagnostic coexistence comparisons. The floating-point qualification is explicit. |
| 2. Relay variance and interface stability | **Incomplete** | 1061–1199 | Variance, full thickness range and loaded wall margin are correct. Only coherent states undergo optimization. |
| 3. Nucleation geometry | Resolved | 1452–1504 | Separate ledge tensions and consistent circular and spherical radius/barrier pairs. |
| 4. Isolated-wall bandwidth | Resolved | 1564–1599 | Correct odd-kink boundary conditions, even interior occupation parity and first-order pair translation. |
| 5. Same-sign quantum control | Resolved | 1083–1084, 1465, 1558, 1659 | The loaded same-sign film difference directly supplies the ED bias with the correct sign. |

## Remaining blocking finding — Gate 2C

**Script lines 1144–1159, 1192–1199. JSON lines 675–691.**

The shared energy evaluator correctly includes

\[
\Delta E_{\rm var}=\frac{\mu^2v^2}{2}\sum_i n_i(1-n_i)
\]

for both preparations. The midpoint correction is correctly reported as `0.0274658203125`.

However, lines 1148 and 1154 explicitly select `coherent=True`. Neither \(m=1\) nor \(m=2\) is optimized in the incoherent preparation.

Two additional weaknesses affect the interpretation of this result:

- Line 1159 tests whether the optimized energy exceeds a threshold. It does not test whether the occupations actually approach sharp values.
- Lines 1112–1126 and 1147–1155 obtain SCHA and optimizer convergence information without requiring successful convergence.

The saved coherent \(m=2\) solution has energy `0.2681802686841068`, while the admissible sharp configuration \((0,0)\) has energy `0.2681778568421389`. The reported solution is therefore a local result.

The missing incoherent calculation is unlikely to reverse the physical preference. Writing \(a_i=\sqrt{n_i(1-n_i)}\), the implemented orbital expressions give, on the complete symmetric slab,

\[
E_{\rm incoh}-E_{\rm coh}
=(K+u)\left(6\sum_i a_i^2+2\sum_i a_i a_{i+1}\right)\geq0.
\]

This establishes pointwise dominance within the stated trial family. It does not establish global optimality of the sampled coherent solution.

**Required fix:** Optimize both preparations for \(m=1,2\), record their identities and convergence, require successful SCHA evaluations, and test occupation sharpness directly. Include the sharp endpoints among the comparison candidates. Qualify the result as a restricted interface diagnostic combining finite-slab medium energies with isolated-face relay relaxation.

## Independent numerical and physics checks

| Quantity | Saved result | Assessment |
|---|---:|---|
| Gate 1A Wilson minimum gap bound | `1.418342628849719` | Corrected range qualification |
| Gate 1E mixed partial tension | `0.08020230420555645` | Correct |
| \(L=32\) unloaded wall margin | `0.768812121628066` | Correct |
| \(L=32\) loaded wall margin | `0.7665348421176984` | Correct subtraction of \(8\Pi\) |
| Isotropic \(7\mid8\) tension | `0.16150773604492016` | Correct composite sum |
| Isotropic \(8\mid9\) tension | `0.16147501473177314` | Correct composite sum |
| \(8\mid9\) circular radius | `1940.1575448283284` | Correct |
| \(8\mid9\) spherical radius | `3880.3150896566567` | Correct |
| Large-\(\tau\) wall bandwidth | `0.03464103393072904` | Consistent with `0.034641016151377546` |
| Loaded \(++\) bias | `0.0007053054131249166` | Correct |
| Same-sign ED advanced fraction | `0.0019947645167920783` | Correct response |

I found no additional blocking mathematical regression in the two-hole projection, relay shell and pressure calculations, conditional gravity BVP, crystal normalization, Wilson/SCHA boundary calibrations, point-defect expansion or parity-conserving ED.

## Minor corrections and scope

- The requested Gate 1A, Gate 1B, stress-diagnostic, partial-tension and finite-size suppression qualifications are resolved.
- **Lines 13–14** should distinguish the additional Wilson attraction `0.1800117819232981` from the total attraction `0.7425117819232981`. The implemented Hamiltonian is correct.
- The separately retained synthetic-field sign experiment requested in Round 1 is absent. The derived-bias control resolves the substantive calibration error.
- The nucleation estimates remain conditional continuum extrapolations. Their critical radii greatly exceed the simulated transverse volumes.

The saved `all_pass: true` is insufficient for clearance of the complete requested scope until Gate 2C is corrected.

VERDICT: REJECTED — NEEDS FIX