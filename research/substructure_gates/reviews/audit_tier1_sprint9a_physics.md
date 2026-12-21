# Sprint 9 S9A — Blind physics and mathematics audit

**Verdict — PHYSICS BLOCKED.** The main inequalities are substantially sound under appropriate hypotheses, but the script overstates what it establishes. Two substantive scope defects prevent clearance.

Audited the [script](research/substructure_gates/tier1/s9a_active_closure_verification.py) and [saved JSON](research/substructure_gates/results/s9a_active_closure_verification.json) against the underlying operators and Einstein equations at `6411a44fb`. Both S9A files are uncommitted. No files were modified. The independent guarded numerical cross-check was rejected by the execution approval system, so the findings below distinguish analytical verification from numerical reproduction.

## Blocking findings

### H1 — Theorem 1 requires an unstated holonomy assumption

[Lines 147–189](research/substructure_gates/tier1/s9a_active_closure_verification.py#L147).

The temporal Laurent argument is valid when the temporal twist is integrated with normalized Haar measure. The extremal Laurent coefficient supplies a lower bound on the twist-averaged determinant modulus, giving the implemented `_charge_max`.

That inference does **not** automatically survive the [Sprint 8 ordered-branch AP5 projection](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py#L809), which fixes the holonomies. Plaquette invariance alone cannot establish the determinant inequality.

Consequently, the `I_hi` bounds and corresponding `M_any_const_K` exclusions cannot be transferred to that preparation without an additional proof.

The positive-real-part argument survives. Moreover, under the stated monotonicity hypothesis, even discarding the exterior fraction entirely gives

\[
M\geq \frac{J(RD)^2}{24}
\geq426.666\ldots>392.6195866140589.
\]

Thus the ten monotone-arc exclusions remain defensible independently of the Laurent estimate.

### H2 — Theorem 3 conflates slope cancellation with full on-site normalization

[Lines 327–348](research/substructure_gates/tier1/s9a_active_closure_verification.py#L327).

Writing \(a=1-(1-4.15/c)z\), the determinant contains the on-site contribution \(-4\log a\). The implemented tail bound assumes removal of that **entire function**.

Cancelling only its linear slope leaves

\[
\Delta(z)=-4\log(1-bz)-4bz>0,\qquad b=1-4.15/c.
\]

This distinction changes the conclusion. At \(z=0.70,\ c=6.45,\ \beta=0.52,\ J=0.0046\), the residual exceeds \(0.145\). The fourth-order absolute contribution is below \(0.0044\), the saved tail is \(0.032174161444886794\), and the Hölder gauge ceiling is below \(0.098\). Hence \(U+J>0\) for linear cancellation, despite exceeding the reported beta threshold.

The theorem requires explicit full on-site normalization. Its four evaluated points also do not themselves certify the entire continuous interval.

## Remaining findings

| Component | Audit result |
|---|---|
| **Theorem 1 — remaining inequalities** | Hadamard, positive-real-part determinant comparison, rank \(4(n-1)\) Hölder, convex pressure scaling, nested-bin directions, Einstein moment and tension factors, Voronoi shoulder and peak-slope formulas are consistent. Center-lowest bounds require the assumed core minimum. Only three unrestricted constant-\(K\) rows are reported excluded. |
| **Theorem 2** | Valid for the normalized classical rotor with the stated orbital hopping and product activation. Tree integration gives \(e^{-K}I_0(K)\) per retained bond. The saved minimum is \(0.676837020653811\). The two-site check demonstrates **equality**, contradicting the introductory claim of strict inequality. |
| **Theorem 3 — restricted version** | The even-\(L\ge6\) hopping expansion, fourth-order plaquette sign, \(0.8\) tail coefficient and character-expansion direction are correct after full on-site normalization. |
| **Theorem 4** | The unimodular reconstruction and integer seam identity establish \(A=CX\). Haar translation then establishes zero pure-ring helicity for arbitrary couplings. The projected polygon-area sign is correct. The reported ranks \(572\to582\) and \(860\to870\) establish flux-rank restoration, without establishing dynamical photon stiffness. |
| **Diagnostic 5** | The matched-multiplet \(1-4\xi\) coefficient and finite-\(q\) kernels agree with the continuum formulas. Completing the warped scalar quadratic form gives the stated sufficient stability condition for \(|A'|\le k\) and vanishing boundary terms. It is not a necessary instability threshold. |

**Additional reporting defects.** The saved z14 action difference is `1.4210854715202004e-14`, exceeding the advertised `<1e-14`. This does not invalidate the algebraic shift proof. The archived \(K,\beta,\Delta u\) values are hardcoded inputs. Diagnostic 5 explicitly fits \(\xi\) to `25288.529743687843`, so matching that gravity budget is a calibration, not an independent prediction. I found no evidence that the reported ranks or exclusion counts were hardcoded.

Clearance requires restricting the Laurent-dependent claims to their justified ensemble and specifying the full on-site counterterm in Theorem 3, alongside correcting the lesser scope and reporting errors.

**PHYSICS BLOCKED**