# Sprint 13N — Round-3 blind physics audit

**Both remaining Round-2 findings are resolved. No physics regressions identified.**

Scope covers Gates 1A–1C, 2A–2C and 3, the [script](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py), [saved JSON](research/substructure_gates/results/s13n_trace_sign_and_escapes.json), guarded run4 artifacts and [Round-2 findings](research/substructure_gates/reviews/audit_tier1_sprint13n_physics_r2.md). Synthetic offline JSON-tamper fuzzing was excluded.

## 1. Item A — Gate 2A resolved

[Lines 800–825](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L800) correctly implement the geometric PV refinement ladder in both dimensions.

| Δτ | nt | Period | m₀ | k_cut | D4 tr/TT | D5 tr/TT |
|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 12 | 6 | 0.6 | 18.0 | −4.7667 | −9.9195 |
| 0.25 | 24 | 6 | 0.6 | 18.0 | −4.4512 | −8.8188 |
| 0.125 | 48 | 6 | 0.6 | 18.0 | −4.3794 | −8.5397 |

Ratios are quoted at run4 stdout precision. The cutoff is verified directly from the executable parameter tuples and quadrature call. It is not independently serialized in JSON.

The smaller-\(q/m_0\) preparation correctly discloses simultaneous changes to mass, period, time spacing and cutoff. Its saved ratios are `-3.5823722585955817` and `-7.09928861805569`.

The revised introduction and implementation comments accurately limit the conclusion to signed-PV trace reversal. Exact asymptotic Einstein convergence and attribution of residuals remain open.

## 2. Item B — Gate 2C resolved

[Lines 908–917](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L908) correctly state

\[
L_{\mathrm{proper}}
=\int_0^L e^{\epsilon\cos(qx)/2}\,dx
=L\left(1+\frac{\epsilon^2}{16}+O(\epsilon^4)\right).
\]

The coefficient follows from the cosine's vanishing mean and mean square \(1/2\).

All eight spatial rows agree with \(q=2\pi/(N_xa_x)\), giving exactly \(\{\pi/4,\pi/8,\pi/16\}\). The remaining `pi/4->pi/64` stdout reference correctly belongs to Gate 1A's separate lapse-current scan.

The finite-volume residual qualification is physically accurate. An exact longitudinal null remains unestablished.

## 3. Minor polish and regression checks

- **Lapse sign.** [Lines 1092–1095](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L1092) consistently give \(+\alpha(q_iq_j\gamma_{ij}-q^2\operatorname{tr}\gamma)\), including the correct kinetic cancellation at \(\lambda=1\).
- **Singular ADM reduction.** The [saved singular row](research/substructure_gates/results/s13n_trace_sign_and_escapes.json#L788) now records both `singular_second_class_bracket = -3.0` and `omega2_phys`, with five unit-speed modes within floating-point precision and zero ghosts/tachyons.
- **Gate 2B.** The corrected quarter-power kernel survives. The joint-Gram minimum remains `-0.0069889290577194434`, the determinant cross-check error remains `1.3322676295501878e-15`, and both sampled Hölder excesses remain positive.
- **Gates 1 and 3.** Transfer, spectral, Ward-rank, static-probe, constraint-closure and paired-control results remain consistent. Static diagonal probes retain their disclosed \(\lambda\)-independence.

## 4. Artifact consistency

Reconstructing the script's printed summaries from the saved JSON reproduced **all 52 [run4 stdout]( _scratch/s11c/s13n_run4/stdout) lines, 5,966 bytes, byte-for-byte**. Saved-table consistency checks passed.

The [guarded outcome](_scratch/s11c/s13n_run4/outcome.json) records parent and child exit codes `0`, verified limits and zero stderr bytes.

Verification used source inspection, analytical checks and the supplied execution artifacts. No completed numerical job was replayed.

Repository HEAD `c279b0c7f28ff74120bbe6f243b01357039e7633`. The audited script and JSON are untracked. No files were modified or committed.

**Exact clearance scope:** Sprint 13N's implemented finite diagnostics and linearized ADM calibration, subject to the qualifications above. Microscopic first-class constraint emergence and independent two-mouth Newtonian free fall remain open.

PHYSICS SCOPED CLEAR