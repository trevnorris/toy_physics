# Sprint 13N — Blind physics audit

**Scope:** Gates 1A–1C, 2A–2C and 3, including the saved measurements and guarded run2. The GPT Pro references were consulted only after examining the implementation independently. Synthetic offline JSON-tamper fuzzing was excluded.

**Two substantive implementation defects invalidate a scoped clearance.** The principal Gate 1 results, the Gate 2A sign reversal and the regular Einstein calibration survive the audit.

## 1. Concrete physics defects

### BUG 1 — Gate 2B uses the wrong half-density transformation

[Script, lines 795–832](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L795)

Write \(s_a=\sqrt{g_a}\), \(s_b=\sqrt{g_b}\), and introduce half-density coordinates \(x=\sqrt{s_a}\phi_a\), \(y=\sqrt{s_b}\phi_b\).

The geometric time bond in Gate 2A gives exactly

\[
\frac{\sqrt{s_as_b}}{2\Delta\tau}
\left(\frac{x}{\sqrt{s_a}}-\frac{y}{\sqrt{s_b}}\right)^2
=
\frac{(rx-r^{-1}y)^2}{2\Delta\tau},
\qquad r=(s_b/s_a)^{1/4}.
\]

Line 828 implements \(r=(s_b/s_a)^{1/2}\). This doubles the required exponent.

Consequently, the following [saved measurements](research/substructure_gates/results/s13n_trace_sign_and_escapes.json#L580) belong to a different kernel from Gate 2A.

- Joint minimum eigenvalue `-0.024202783691466622`
- Joint maximum eigenvalue `1.4610023401648888`
- Covariant eight-step excess `0.029549383487022407`

The equal-geometry and frozen controls remain valid.

**The qualitative non-Gram conclusion survives independently.** Remove the positive endpoint potential factors by diagonal congruence. The normalized kernel has identical unit self-overlaps and unit cross-overlap at \(x=y=0\). Gram positivity would therefore require the corresponding two geometry-labelled vectors to coincide. Their overlaps with a third state at nonzero coordinate differ whenever \(r\ne1\), a contradiction.

The corrected quantitative diagnostic requires recomputation.

### BUG 2 — Gate 3 manufactures a ghost count at \(\lambda=1/4\)

[Script, lines 1297–1302](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L1297) and [saved sweep](research/substructure_gates/results/s13n_trace_sign_and_escapes.json#L757).

When the DeWitt matrix becomes singular, the code explicitly assigns zero physical modes, zero minimum physical kinetic eigenvalue and one ghost/tachyon.

These are unsupported physical outputs. The singular trace direction generates a primary momentum constraint. At nonzero spatial momentum its bracket with the lapse constraint is nonzero, since

\[
t^\mathsf{T}c_{\rm lap}=-3k^2.
\]

The resulting second-class pair removes the scalar canonical pair. The five transverse-traceless modes retain positive kinetic energy and unit speed.

The singular branch requires constrained reduction or an explicitly unresolved classification. Its reported ghost is spurious.

### BUG 3 — The claimed unique static-probe discriminator is false

[Script, lines 55–58](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py#L55).

At zero temporal frequency, \(\lambda\) affects the shift block. The lapse–spatial-metric block determining the conserved diagonal probes is independent of \(\lambda\).

Every lapse-enabled sweep row consequently gives \(+2/3,-1/3\), with ratio \(-1/2\), within floating-point precision. The saved results correctly contradict the introductory claim of uniqueness.

## 2. Verification of the remaining gates

| Gate | Independent audit finding |
|---|---|
| **1A** | Correct noncommuting Gaussian elimination, determinant normalization, eight-copy lapse Hessian, symplectic impedance and AP twist. All nine determinant rows agree with the reference checks to their displayed precision. |
| **1B** | Correct Schatten Hölder bound, rectangular Gram regrouping, vacuum spectral sum and finite-period normalization. The quenched sample is held fixed during subtraction. The 16-site normalized finite-amplitude excess is `0.0027556219915095465`. The non-Gram control has the correct negative eigenvalue. |
| **1C** | Correct parity restriction, orbit enumeration, bilinear multiplicities and cubic Ward coefficient matching. Both dimensions reproduce \(9\to6\to1\) and \(26\to18\to2\to1\). The two oblique directions suffice within the stated analytic two-derivative symmetry class. |
| **2A** | Correct raw scalar operator, geometric and arithmetic bonds, half-density determinant correction, angular measure, constant-history subtraction and Richardson normalization. The single-mass positive and signed-PV negative trace results are supported. |
| **2B** | Incorrect interslice exponent. See Bug 1. |
| **2C** | Correct discrete bond, volume weight, measure correction, constant-history eigenvalues and stiffness normalization. The reported finite-volume residuals are consistent with the implemented observable. |
| **3** | Correct regular ADM Hessian, implemented lapse sign, Ward contraction, shift/lapse orthogonality, regular secondary leakage, Einstein spectrum, unconstrained instability and normalized static probes. Bugs 2–3 remain. |

### Gate 1A — IR and current

The longitudinal angular moments give

\[
\langle u\rangle=t/2,\qquad
\langle u^2\rangle=3t^2/8,
\qquad K_{11}^{\rm IR}=\langle t(3t-2)/8\rangle.
\]

The saved values `-0.011136112771727541` and `-0.007849143449480362` agree with the independent reference quadratures. Both lapse-current integrands contain two squared smooth differences divided by \(\hat q^2\), establishing \(O(q^2)\) for the gapped preparation.

The common-AP result is a determinant diagnostic. The periodic-boson/AP-fermion finite-temperature rows retain their distinct physical preparation.

### Gate 2A–2C — Necessary qualifications

The angular quadrature correctly implements the Beta distribution of transverse squared momentum. In particular,

\[
\left\langle(k_1^2-k_2^2)^2\right\rangle
=\frac{4k^4}{d(d+2)},
\]

giving frozen ratios \(15/4\) and \(6\). The saved D5 frozen PV value `5.9994793151472505` exposes finite numerical cancellation error.

The half-density Jacobian cancels in the constant-history subtraction. The time-bond and volume coupling supply the additional derivative response. The single-mass continuum high-momentum trace contribution is positive, while the four signed PV weights cancel the first three mass-squared moments.

The final geometric PV ratios are `-3.7285876735795838` and `-7.758908908560876`. **Exact Einstein convergence is unestablished.** Finite time spacing, external momentum, higher-curvature terms, finite period, radial cutoff and numerical cancellation are insufficiently separated to attribute the entirety of the deviation to any one mechanism.

Gate 2C also needs a finite-volume qualification. The coordinate transformation changes the circumference to \(\int e^{h/2}dx\). A periodic determinant can retain global length dependence even when the local curvature vanishes. The recorded spatial measurements do not establish an exact longitudinal null. The advertised \(\pi/4\) through \(\pi/64\) scan and separate fixed-measure experiment were not executed.

### Gate 3 — Canonical calibration

The implemented Euclidean lapse coupling has the correct sign,

\[
L_{\rm lapse}=\alpha(k_i k_jh_{ij}-k^2h).
\]

The introductory position-space formula at line 1006 has the opposite sign.

For nonsingular \(\lambda\), the secondary leakage is independently

\[
\left\|(1-P_{\rm shift})G^{-1}c_{\rm lap}\right\|
=\sqrt3\left|\frac{1-\lambda}{1-4\lambda}\right|
\quad (|k|=1).
\]

This reproduces the sweep and vanishes at Einstein coupling. The calibration has five positive unit-speed modes. The lapse-disabled \(\lambda=0\) control has five unit-speed modes and one positive-kinetic instability with \(\omega^2=-2\). The conserved-probe contractions have the correct TT normalization.

These results establish a linearized ADM calibration only. They supply no microscopic grain derivation or independent two-mouth free-fall mechanism.

## 3. Artifact consistency and hardcoded targets

- [Script](research/substructure_gates/tier1/s13n_trace_sign_and_escapes.py), [JSON](research/substructure_gates/results/s13n_trace_sign_and_escapes.json), [stdout]( _scratch/s11c/s13n_run2/stdout) and [outcome]( _scratch/s11c/s13n_run2/outcome.json) inspected.
- Reconstructing the printed summaries from the saved JSON using the script's formatting reproduced **all 52 stdout lines exactly**.
- Run2 reports exit code `0`, verified limits and zero stderr bytes.
- No pasted Einstein projector or substituted calibration amplitudes were found. The singular-branch sentinel values prevent certification of zero fabricated physical outputs.

**Verification limitation:** Automatic approval rejected the separate guarded numerical cross-check. No unguarded computation was launched. The findings above use independent analytical derivations, source inspection, saved measurements and reference comparisons. Corrected Gate 2B eigenvalues remain unmeasured.

Repository HEAD `c279b0c7f28ff74120bbe6f243b01357039e7633`. The audited script and JSON are untracked. No files were modified or committed.

PHYSICS BUG FOUND