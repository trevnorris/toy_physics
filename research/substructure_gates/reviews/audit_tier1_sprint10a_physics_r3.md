# S10A — Blind Round-3 physics and mathematics audit

**Both Round-2 findings are resolved. No new physics or mathematics defects were identified within the audited scope.**

## D1 — Small-\(u\) expansion — RESOLVED

Independent expansion gives

\[
I_0(2u)^4=1+4u^2+O(u^4),
\]

and consequently

\[
1-e^{-8u}I_0(2u)^4
=\boxed{8u-36u^2+O(u^3)}.
\]

Both the [implementation and explanatory comment](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L446-L451) are correct.

The [saved harmonic results](research/substructure_gates/results/s10a_quantum_transfer_preflight.json#L475-L485) remain consistent.

| Diagnostic | Saved value |
|---|---:|
| 4D midpoint, \(N=48\) | 1.3888238696358064 |
| Schwinger–Bessel integral | 1.3888238696120137 |
| Absolute difference | 2.379274555153188e-11 |

The six-decimal result **1.388824** stands.

## D2 — Independent width optimization — RESOLVED

The [revised description](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L15-L19) correctly distinguishes independent width searches from the equal-width comparison at \(K=83\).

I independently reconstructed the selected width-grid indices from the saved inert moment and dimer gain.

| \(K\) | \(\beta\) | Inert index | Intermediate index | Rotor-cost difference |
|---:|---:|---:|---:|---:|
| 1 | 0.5 | 20 | 12 | −0.2396454385731468 |
| 5 | 0.5 | 24 | 24 | 4.440892098500626e-15 |
| 83 | 0.5 | 30 | 30 | 0.0 |
| 83 | 0.9716164519331922 | 30 | 30 | 0.0 |

The equal-width result at \(K=83\) is verified for the implemented discrete search. Rotor \(U(1)\) symmetry guarantees equal rotor costs at fixed width. The agreement of the selected widths is a numerical observation.

The [saved crossing interpretation](research/substructure_gates/results/s10a_quantum_transfer_preflight.json#L489-L500) correctly preserves the variational qualifications. The intermediate width is selected using \(s=t\), with \(s=1\) evaluated at that same width.

## Regression assessment

The previously accepted Gate 1 exclusion, neutral-dimer controls, Gaussian truncation qualification, harmonic convergence qualification and distinction between the two diagnostic crossings remain intact.

The [Run 5 outcome](_scratch/s11c/s10a_run5/outcome.json) records exit code `0`, verified limits and zero stderr bytes.

**Exact clearance scope:** Both findings in the [Round-2 audit](research/substructure_gates/reviews/audit_tier1_sprint10a_physics_r2.md), their mathematical corrections, associated saved results and regression consistency. Physical coexistence, superiority over the optimized entangled inert sector and interacting phase structure remain open.

All four requested files were inspected read-only. No computation was replayed and no files were modified.

PHYSICS SCOPED CLEAR