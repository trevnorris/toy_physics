# S10A — Blind Round-2 physics and mathematics audit

**The substantive Round-1 conclusions have been corrected. Two mathematical and scope defects remain, preventing a zero-defect verdict.** Neither invalidates the Gate 1 exclusion theorem or the reported \(K=83\) variational comparison.

## 1. Round-1 findings

| Finding | Round-2 assessment |
|---|---|
| Gate 1 ground-state exclusion | **Resolved** |
| Negative-energy non-ground states at large \(\beta\) | **Resolved** |
| 256-state Fock space and 70 neutral states | **Resolved** |
| Sufficient two-state versus full-dimer crossings | **Resolved** |
| Even-\(L\) or thermodynamic-limit qualification | **Resolved** |
| Gaussian flow truncation | **Resolved** |
| Harmonic convergence wording | **Resolved** |
| Independent Schwinger–Bessel integral | **Correct representation, defective small-\(u\) expansion** |
| False shift to \(-J\) | **Resolved** |
| Upper-bound equality and one-sided exclusion | **Resolved** |
| Kinetic-plus-alignment \(U(1)\) symmetry | **Resolved** |
| Equal-width rotated trials | **Resolved at \(K=83\), overgeneralized elsewhere** |
| Inert-trial moment and variational scope | **Resolved** |

## 2. Verified results

**Gate 1.** The analytic overlap argument remains valid for all \(K,\beta>0\), \(L\geq3\), \(1\leq s\leq t\), and \(|j|\leq0.02\). The revised scope correctly excludes a negative-bare-energy ground state with \(x\leq0.10\). The Round-1 large-\(\beta\) counterexample remains consistent with that statement.

**Neutral dimer.** The Fock construction, Gauss constraint, projected matrix and threshold distinction are correct.

| \(s\) | Sufficient two-state threshold | Full 70-state numerical crossing |
|---|---:|---:|
| \(t\) | 0.002369227248837127 | 0.002368941785426067 |
| \(1\) | 0.003911203903859008 | 0.003910718630767348 |

**Gate 2.** At \(K=83\), I independently checked the crossing equations and equal-width rotor comparison. The saved values are consistent.

| Diagnostic | Saved value |
|---|---:|
| Upper-bound equality | 0.9716164519331922 |
| One-sided exclusion threshold | 1.1376618925921476 |
| \(U_{\rm inert}-e_{\rm sw}\) | +0.024170124845161345 |
| \(U_{\rm mid}(s=t)-e_{\rm sw}\) | +0.0016413360032927482 |
| \(U_{\rm mid}-U_{\rm inert}\), \(s=t\) | −0.022528788841868597 |
| \(U_{\rm mid}-U_{\rm inert}\), \(s=1\) | −0.013653494270178257 |

The revised interpretation correctly leaves physical coexistence and optimized entangled inert-sector superiority undetermined.

## 3. Remaining defects

### D1 — Incorrect Schwinger–Bessel small-\(u\) expansion

[Script, lines 445–450](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L445)

The implementation substitutes \(8u-28u^2\). Direct expansion gives

\[
e^{-8u}I_0(2u)^4
=(1-8u+32u^2)(1+4u^2)+O(u^3)
=1-8u+36u^2+O(u^3).
\]

Consequently, the correct numerator is

\[
\boxed{8u-36u^2+O(u^3)}.
\]

The resulting leading integrated discrepancy below \(10^{-10}\) is approximately \(7.52\times10^{-16}\). This leaves the six-decimal result **1.388824** intact. The mathematical defect remains in both the comment and implemented branch.

The independent integral representation, algebraic-convergence qualification and reported midpoint-versus-Bessel difference of \(2.379274555153188\times10^{-11}\) otherwise check out.

### D2 — Equal-width scope exceeds the implemented comparison

[Script, lines 15–18](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L15) · [Independent width searches, lines 529–575](research/substructure_gates/tier1/s10a_quantum_transfer_preflight.py#L529) · [Saved \(K=1\) comparison](research/substructure_gates/results/s10a_quantum_transfer_preflight.json#L503)

The introductory description characterizes the comparison as equal-width. The implementation independently optimizes the inert and intermediate widths.

At \(K=1,\ \beta=0.5\), reconstructing the rotor contributions from the saved energies gives

\[
\begin{aligned}
E_{\rm rot,inert}&=1.5918925939893571,\\
E_{\rm rot,mid}&=1.3522471554162103.
\end{aligned}
\]

Their difference is \(-0.2396454385731468\). Thus the tabulated advantage at this point includes a substantial width-optimization contribution.

The \(K=83\) crossing comparison does satisfy equal-width rotation. Its saved rotor-cost difference is exactly `0.0`. The general description should restrict the equal-width interpretation accordingly.

The inert moment itself is correct,

\[
\langle\cos^2\theta\rangle_{\pi/2}
=\frac{2p+1}{(p+1)(p+2)}.
\]

## Disposition

Retain the Gate 1 theorem, neutral-dimer controls, Gaussian truncation qualification, harmonic result and \(K=83\) variational diagnostic. Correct D1 and D2 before granting zero-defect clearance.

All four requested files were inspected read-only. The [guarded run outcome](_scratch/s11c/s10a_run4/outcome.json) records exit code `0`, verified limits and zero stderr bytes. No computation was replayed and no files were changed. The working-tree base is `c0ffa54b9`, with the S10A artifacts uncommitted.

PHYSICS BLOCKED