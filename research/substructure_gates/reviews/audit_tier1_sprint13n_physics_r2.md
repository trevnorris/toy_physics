# Sprint 13N — Round-2 blind physics audit

**Scope:** Gates 1A–1C, 2A–2C and 3, the saved JSON, guarded run3 stdout and outcome, and the Round-1 findings. Synthetic offline JSON-tamper fuzzing was excluded.

**Both substantive computational bugs are resolved.** The static-probe correction is also correct. Two physics qualification defects remain in the script, preventing unconditional scoped clearance.

## 1. Round-1 remediation verification

| Finding | Round-2 result |
|---|---|
| Bug 1 — Gate 2B half-density exponent | **Resolved** |
| Bug 2 — Singular ADM ghost sentinel | **Resolved** |
| Bug 3 — Static-probe uniqueness | **Resolved** |
| Euclidean lapse sign | **Resolved in the equation and implementation** |
| Fourier constant-history determinant | **Correct** |
| Gate 2A/2C qualifications | **Incomplete** |

### Gate 2B — Corrected kernel

[Script lines 828–906](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L828) correctly implement

\[
\sqrt{s_as_b}\left(\frac{x}{\sqrt{s_a}}-
\frac{y}{\sqrt{s_b}}\right)^2
=(rx-r^{-1}y)^2,\qquad r=(s_b/s_a)^{1/4}.
\]

The endpoint potentials and normalization agree with Gate 2A under the same transformation.

The [saved measurements](research/substructure_gates/results/s13n_trace_sign_and_escapes.json#L589) agree with run3.

| Observable | Recorded value |
|---|---:|
| Covariant joint-Gram minimum | `-0.0069889290577194434` |
| Covariant joint-Gram maximum | `1.4727586665988763` |
| Frozen joint-Gram minimum | `-2.4351216832499773e-16` |
| Covariant eight-step Hölder excess | `0.006028416367167555` |
| Frozen eight-step Hölder excess | `0.00027321919930889393` |
| Gate 2B versus 2A absolute error | `1.3322676295501878e-15` |

The corrected kernel exits the joint-Gram class. Both sampled Hölder excesses remain positive. The negative Gram eigenvalue establishes failure of the sufficient Gram condition without establishing a negative excess for this particular history.

### Gate 3 — Singular constrained reduction

At \(\lambda=1/4\), \(G=I-tt^\mathsf T/4\) has null vector \(t\). The primary momentum constraint and lapse constraint satisfy

\[
\{C_{\rm lap},t^\mathsf T\pi\}
=t^\mathsf Tc_{\rm lap}=-3k^2=-3.
\]

Four first-class spatial constraints and one second-class pair leave

\[
(20-2\times4-2)/2=5
\]

physical modes. On the remaining TT subspace, \(G_{\rm phys}=I\) and \(V_{\rm phys}=k^2I\).

[Lines 1295–1334](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L1295) implement the appropriate reduction. The [singular sweep row](research/substructure_gates/results/s13n_trace_sign_and_escapes.json#L772) records five modes, minimum kinetic eigenvalue `0.9999999999999998` and zero ghosts/tachyons. The fabricated sentinel is gone.

The bracket is computed and checked internally, although the sweep JSON omits its numerical value and individual frequencies.

### Static probes, lapse sign and Fourier determinant

- The corrected introduction accurately states the zero-frequency diagonal probes' \(\lambda\)-independence. All six lapse-enabled rows reproduce \(+2/3,-1/3,-1/2\) within floating-point precision.
- The position-space lapse term at [line 1041](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L1041) transforms correctly to \(+\alpha(k_i k_jh_{ij}-k^2h)\), matching the implementation. The preliminary comment at line 1093 still displays the rejected opposite sign, subsequently corrected in the same derivation.
- The constant-history Fourier eigenvalues are exactly \(s_0[2(1-\cos p)/\Delta\tau+\Delta\tau\,\omega^2]\). The half-density subtraction is correct. Run3 passed the sampled dense comparison at tolerance `1e-11`.

## 2. Remaining concrete qualification defects

**A. Gate 2A still overstates separation of physical corrections.**

[Lines 31–33 and 800–815](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L31) describe the ladder as separating discrete-time and higher-curvature effects. The fixed-period refinement also changes the radial cutoff. The smaller-\(q/m_0\) preparation changes the mass, period, cutoff and dimensionless time spacing simultaneously.

The final geometric PV ratios are `-3.5823722585955817` and `-7.09928861805569`. They support the signed-PV trace reversal. Exact Einstein convergence and clean attribution of the residuals remain unestablished.

**B. Gate 2C retains contradictory finite-volume claims.**

The introductory circumference qualification at line 42 is correct. However, [lines 909–918](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L909) still claim zero strain dependence for arbitrary smooth deformation and advertise a \(\pi/4\) through \(\pi/64\) scan.

For the actual periodic cosine preparation,

\[
L_{\rm proper}
=\int_0^L e^{h(x)/2}\,dx
=L\left(1+\frac{\epsilon^2}{16}+O(\epsilon^4)\right).
\]

Local flattening therefore retains global circumference dependence. The executed spatial rows cover only \(\pi/4,\pi/8,\pi/16\). They establish finite residuals, without establishing an exact longitudinal null.

## 3. Regression and artifact consistency

- No additional computational physics regression identified in Gates 1A–1C, the regular ADM calibration or either paired control.
- Reconstructing the script's printed summaries from the saved JSON reproduced **all 52 stdout lines byte-for-byte**.
- [Run3 outcome](_scratch/s11c/s13n_run3/outcome.json) records exit code `0`, verified limits and zero stderr bytes.
- The ADM result remains a linearized calibration. It supplies no microscopic derivation of first-class constraints or independent two-mouth free-fall mechanism.

**Verification limitation:** Automatic approval rejected the separate guarded numerical cross-check with `approval request failed`. No unguarded computation was launched. The numerical eigenvalues and excesses above were verified against the supplied execution artifacts and implementation, without independent numerical regeneration.

Repository HEAD `c279b0c7f28ff74120bbe6f243b01357039e7633`. The audited script and JSON are untracked. No files were modified or committed.

**Disposition:** The computational remediations survive Round 2. The remaining Gate 2A separation claim and Gate 2C finite-volume and scan claims require correction before physics clearance.

PHYSICS BUG FOUND