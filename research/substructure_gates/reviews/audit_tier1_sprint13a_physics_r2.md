# Tier-1 Sprint 13A — Round-2 blind physics audit

**Gate 2 still contains an incorrect hierarchy threshold.** The principal exclusion improvements and corrected Gate 3 swap threshold survive. Round-1 remediation is incomplete.

Reviewed the [script](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py), [saved JSON](research/substructure_gates/results/s13a_active_closure_and_dimer.json), [run4 stdout](_scratch/s11c/s13a_run4/stdout), [outcome](_scratch/s11c/s13a_run4/outcome.json), and [Round-1 audit](research/substructure_gates/reviews/audit_tier1_sprint13a_physics.md). HEAD is `c279b0c7f`. The reviewed artifacts are uncommitted.

## 1. Gate 1 — Principal results survive

The rational infinite-tail Schur recurrence is correct and now executes for every requested configuration.

| Configuration | Certified gauge lower bound |
|---|---:|
| Universal | −5.700849 |
| L = 4 | −5.681140 |
| L = 24 | −5.678142 |
| Single star, summed certificates | −5.8999536 |

The direct \(K=0.25\) ceiling correctly rounds \(6.783020392736644\) upward to **6.7831**. The Slater gain and all seven Live_Flip moments agree with the independent reference.

Two qualifications remain.

- The finite-box and dimer Schur calculations are exact rational calculations **conditional on numerically estimated polar floors**. Lines 288–310 and 572–578 use floating-point eigendecomposition or summation with safety offsets. They do not independently certify those offsets.
- The header retains \(c=6.485850\), whereas the saved summed certificate gives \(6.485856361392365\). Live_Flip's tighter \(6.485851\) remains independently justified by the separate single-star certificate at lines 595–598. Its second-order conclusions survive.

## 2. Gate 2 — One substantive threshold error remains

**Resolved.** The five-node \(xF_6(1.5+1/x)\) construction has the correct rational enclosure directions. The piecewise quadratic maximization, exterior coverage checks, consistent \(M=392.62\), and exclusion wording are sound.

| \(g\) | \(T_{\rm cap}\) | \(T_{\min}(0.9)\) | \(T_{\min}(0.4)+T_{\rm core}\) |
|---:|---:|---:|---:|
| 0.010 | 0.2741214762328144 | 0.4649806 | 0.49627096732714776 |
| 0.012 | 0.32894577147937726 | 0.448724 | 0.4914183673271477 |
| 0.015 | 0.4111822143492216 | 0.4203482 | 0.48396916732714773 |

All requested exclusions survive. The \(0.015\) row is also excluded by the conditional \(0.9\) crossing alone. At \(g=0.025\), the corrected \(J_{\max}=0.00019936204146730463\) eliminates the fallback inflation. Coverage is correctly disabled at \(0.060\) and \(0.100\).

### Remaining defects

**1. Incorrect \(J_{\max}=J_{\rm cap}\) threshold — lines 1331–1333.**

The hardcoded slope is gone, but the replacement still extrapolates the first segment beyond its domain.

The second chord connects \((0.0001,0.000627)\) and \((0.01,0.029205)\). Its interior maximum is

\[
J_2(g)=-\frac{203}{600000}+\frac{2g^2}{2.887005}.
\]

This reproduces the saved \(g=0.040\) maximum of \(0.0007700817889127314\). Its stationary point remains inside the segment at the cap crossing. Consequently,

\[
g_{\rm cap}
=\sqrt{\frac{2.887005}{2}
\left(0.000920203125+\frac{203}{600000}\right)}
\approx 0.042623.
\]

The [saved threshold](research/substructure_gates/results/s13a_active_closure_and_dimer.json#L282) is **0.05371067674936707**. It exceeds even the reported arc-coverage endpoint. The full envelope must determine this threshold. Exceeding the cap still cannot exclude a smaller actual \(J\).

**2. Direct-core bisection is not fully rational — lines 876, 1008, 1047, 1059 and 1329.** The midpoint is rational, but the core predicate compares floating-point `acos`, square roots and sums. The sampled exclusions have ample margins. The claimed exact rational core boundary lacks a directed enclosure.

**3. Some printed inequalities still round inward.** For example, \(U(0.4)\ge0.03226\) prints a stored lower bound of \(0.03225599522300248\). The printed corridor floor \(6.3422\) similarly exceeds \(6.342155645723578\). These are presentation-level enclosure defects.

## 3. Gate 3 — Corrected threshold survives

- Every single, adjacent, diagonal, next and separated rotor receives rational Schur-tail elimination.
- The diagonal geometry correctly identifies one shared plaquette. Corridor endpoints are dynamically supplied.
- The Watson integral, normalization and missing \(+t\) correction are correct. \(W_4=0.3098667804621204\) agrees with twice the independent [Probe 29 origin Green function](research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_results.json#L439).
- The corrected \(V_{\rm crit}=-2.0879693050988672\) gives finite-box energies \(-0.07795356801762264\) and \(-0.03996214892861124\) at \(L=6,8\), respectively.
- The static diagnostic now explicitly discloses longer-range overlaps and mobile cloud rearrangement.

**Residual Round-1 defects.** Lines 284–286 still sample only five fluxes while claiming an exact diagonal fermion minimum. Round 1 independently supported the zero-flux result, but the script supplies no continuous-minimum certificate. Lines 448–555 still advertise exact gauge Krylov moments and a three-dimensional Ritz calculation while implementing only the Fock-space diagonalizations and perturbative diagnostic.

## 4. Artifact consistency

**All 25 stdout lines, 3,885 bytes, reproduce byte-for-byte** from the saved JSON and script formatting. Run4 records exit code `0`, zero stderr and verified limits.

Automatic approval review rejected the additional independent guarded numerical calculation with `approval request failed`. The threshold defect above follows analytically from the saved envelope. No unguarded numerical run, synthetic JSON-tamper fuzzing, edits or commits were made.

The corrected exclusions and static repulsion evidence remain useful within their stated assumptions. A physical viability window and full mobile binding remain open.

PHYSICS BUG FOUND