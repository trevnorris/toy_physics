# Tier-1 Sprint 13A — Round-3 blind physics audit

**The principal numerical remediations survive, but the exact-rational threshold claim and several printed enclosures remain defective.**

Reviewed the [script](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py), [saved JSON](research/substructure_gates/results/s13a_active_closure_and_dimer.json), [run5 stdout](_scratch/s11c/s13a_run5/stdout), [outcome](_scratch/s11c/s13a_run5/outcome.json), and [Round-2 audit](research/substructure_gates/reviews/audit_tier1_sprint13a_physics_r2.md). HEAD is `c279b0c7f`. The reviewed artifacts are uncommitted.

## 1. Gate 2 — Full-envelope hierarchy threshold

**Numerically corrected. Exact-rational certification remains incomplete.**

The maximizer at the crossing belongs to segment 2, with

\[
J_2(g)=-\frac{203}{600000}+\frac{2g^2}{2.887005}.
\]

Consequently,

\[
g_{\rm cap}^2
=\frac{139522600239}{76800000000000},
\qquad
g_{\rm cap}\approx0.04262277002.
\]

The saved midpoint **0.0426228141784668** agrees within the 18-step bisection resolution. The stationary point lies inside segment 2. Segment 1 and the remaining segments cannot dominate at this crossing.

**Residual defect.** [Lines 1088–1089](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py#L1088) convert the rational maximum and cap to floating point. [Line 1348](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py#L1348) then evaluates `J_max_over_J_cap >= 1.0`. This contradicts the exact-rational predicate claim. The comparison must occur directly between the two Fractions before serialization.

No numerical threshold regression was detected.

## 2. Gate 2 — Direct D=8 core

**Resolved.** [Lines 878–890](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py#L878) use the correctly directed degree-10 alternating cosine polynomial, verify positivity and its squared lower bound exceeding \(2/5\), and establish

\[
T_{\rm core}^{\rm lb}
=\frac{0.886077^2}{4}
=0.19628311248225.
\]

[Lines 1061–1074](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py#L1061) perform the squared exclusion comparison entirely in Fraction arithmetic.

The saved direct-core boundary is **0.017429256439208986**. The requested exclusions survive.

## 3. Printed inequalities

**All three specifically requested corrections pass.**

| Quantity | Saved value | Printed enclosure |
|---|---:|---:|
| Corridor floor | 6.342155645723578 | ≥ 6.3421 |
| Corridor ceiling | 6.862794684112273 | ≤ 6.8628 |
| Direct ceiling | 6.783020392736644 | ≤ 6.7831 |
| \(U(0.40)\) | 0.03225599522300248 | ≥ 0.03225 |

**Residual inward rounding elsewhere in run5.** The following printed inequalities exceed the precision justified by their saved bounds.

| Quantity | Saved bound | Printed | Safe replacement |
|---|---:|---:|---:|
| S12 tension | 0.1802048 | ≥ 0.180205 | ≥ 0.180204 |
| Slater four-node tension | 0.2635526 | ≥ 0.263553 | ≥ 0.263552 |
| \(J^{(2)}\) upper | 4.388145836002954e−6 | ≤ 4.388e−6 | ≤ 4.389e−6 |
| \(x^{(2)}\) upper | 3.897323217916041e−6 | ≤ 3.897e−6 | ≤ 3.898e−6 |
| \(x_e,\ g=0.010\) | 2.034914037640139e−5 | ≤ 2.03e−5 | ≤ 2.04e−5 |
| \(x_e,\ g=0.012\) | 2.9302499778863522e−5 | ≤ 2.93e−5 | ≤ 2.94e−5 |
| \(x_e,\ g=0.030\) | 0.0006064644014195383 | ≤ 6.06e−4 | ≤ 6.07e−4 |
| Next-neighbor gauge repulsion | 0.05968990424837095 | ≥ 0.059690 | ≥ 0.059689 |

These are presentation defects. They do not change the saved exclusion decisions.

## 4. Gates 1 and 3 — Qualifications

- **Pass.** The header correctly distinguishes \(c=6.485856\) from the separate \(6.485851\) uniform-star certificate.
- **Pass.** The header discloses the numerical polar-floor dependence and five-flux diagonal sampling.
- **Pass.** The revised Fock-space docstring identifies the actual truncated variational calculation and perturbative diagnostic.
- **Residual overclaim.** [Lines 1380–1382](research/substructure_gates/tier1/s13a_active_closure_and_dimer.py#L1380) still claim exact static-link fermion binding across the configurations. The diagonal result remains labeled `e_ferm_exact`, and its sampled minimum enters `e_total_lb` and the purported rigorous coupled lower bounds. A sampled minimum alone cannot certify a continuous-flux lower bound.
- **Residual qualification inconsistency.** The unconditional “100% rigorous” pure-gauge wording at lines 54 and 1452 conflicts with the disclosed numerical polar-floor dependence. The [saved Gate 3 scope note](research/substructure_gates/results/s13a_active_closure_and_dimer.json#L599) omits both qualifications.

The corrected swap threshold \(V_{\rm crit}=-2.0879693050988672\) survives. Full mobile binding remains open.

## 5. Artifact consistency

All **25 stdout lines, 3,913 bytes**, reproduce byte-for-byte from the saved JSON and script formatting. The 12 sweep rows and five static configurations pass the checked internal consistency relations.

Run5 records exit code `0`, zero stderr and verified limits. No simulation replay, synthetic JSON-tamper fuzzing, edits or commits were performed.

The remaining defects concern the exactness of the hierarchy predicate, inward-rounded enclosures, and incomplete propagation of physical qualifications. The corrected numerical threshold, rational core exclusion and principal static diagnostics survive within their stated assumptions.

PHYSICS BUG FOUND