# Tier-1 Sprint 17N — Independent physics audit

**The reported `all_pass: true` is scientifically unsupported.** The principal failures concern Gate 3B’s physical response calculation, Gate 3A’s integration accuracy, and Gate 3C’s interpretation of a normal displacement.

I audited the supplied [script](research/substructure_gates/tier1/s17n_curved_interior_and_bounded_spike.py), [JSON](research/substructure_gates/tier1/results/s17n_curved_interior_and_bounded_spike.json), and the imported S16N mathematical definitions at commit `f44b88065`. Both S17N artifacts are untracked. Automatic approval rejected my guarded independent numerical checks, so this audit uses mathematical derivation, source inspection and saved numerical evidence. I have not independently reproduced the numerical runs.

## Gate-by-gate findings

| Gate | Assessment | Finding |
|---|---|---|
| 1A | Qualified pass | Correct reduced-pencil construction and root convention. |
| 1B | Qualified pass | Pinned stiffness, spatial poles and inverse comparison are consistent. |
| 1C | Needs fix | Correct link construction, but interval endpoints lose their enclosure guarantee during conversion. |
| 2A | Qualified pass | Sampled load decomposition supports the divergence claim, with a zero-momentum exception. |
| 2B | Needs qualification | Stationarity and leakage supported numerically. Slide decomposition is incomplete. |
| 2C | Qualified pass | Sampled spatial positivity supported. Full periodic reduction needs additional verification. |
| 3A | Needs fix | Tail integration and endpoint resolution errors. |
| 3B | **Fails** | Inconsistent Bloch momentum, metric interpolation, normalization and response projection. |
| 3C | Needs fix | Finite-state Gram succeeds. Normal-displacement interpretation fails. |
| 4 | Partial pass | Negative controls work, but several positive controls miss the substantive failures. |

## Required corrections

### 1. Gate 3B — Incorrect physical momentum and normalization

**Lines 1005–1056, 1063–1066. JSON lines 638–669.**

The lattice uses row-vector positions \(x=zB\). Consequently, the physical Bloch covector must be

\[
\phi=Bq,\qquad \phi_1\mapsto2\phi_1.
\]

Line 1006 instead computes `qv @ B_5`. The rotated basis is nonsymmetric. The resulting phase describes a different physical momentum from the one used in `P_met`, the transverse projector and the EH target.

The displacement phase at lines 1028–1031 is internally consistent with that incorrectly selected momentum. Its small Ward residual therefore cannot validate the intended physical momentum.

Three additional discrepancies occur against the imported baseline:

- **Lines 1013, 1049–1054** omit division by the supercell volume \(2|\det B|=2/\sqrt6\).
- **Line 1025** omits the baseline’s edge-integrated \(\operatorname{sinc}(q\cdot\Delta x/2)\) factor.
- **Lines 1055–1056** restrict the inverse to transverse metric perturbations after explicitly breaking gauge invariance. A conserved source does not justify dropping longitudinal response when the sectors mix.

The reference implementation uses the appropriate conventions at S16N lines 1355–1367, 1378–1381 and 1393–1401.

**Fix:** Use one physical momentum, metric embedding, action-density normalization and source convention throughout. Recover the baseline at zero packing coefficient. For nonzero quadratic packing, retain the lifted gauge directions and solve the full response, or eliminate them by a justified Schur complement.

The reported `gamma_5 = 0.23240930368408172`, `rel_EH = 114123.01951262682` and screening factor `47357.566307769914` require recomputation. A single momentum also cannot establish Yukawa screening.

The single-star calculations remain informative. The quadratic thresholds correspond to potentials with coefficients \(\lambda_V/2\) and \(c_2/2\). The quadratic volume potential’s periodic EH and Newtonian response was never calculated. Lines 59–65 overstate its demonstrated consequences.

### 2. Gate 3A — Incorrect tail boundaries and uncontrolled quadrature

**Lines 917–961. JSON lines 511–628.**

The conformal masks integrate the two tails separately, which correctly avoids bridging the central interval. Floating-point comparisons nevertheless exclude the nominal boundary nodes for the \(a=0.1\) and \(0.2\) grids.

For \(a=0.1\), the intended threshold is \(0.08\). The masks can begin at \(0.0825\) instead. Even a uniform density then returns \(0.175\) instead of \(0.2\).

The fixed trapezoidal grids also inadequately resolve sharply concentrated Boltzmann weights. The reported mean `0.5` at \(a=0.5,\beta_G=100\) illustrates endpoint saturation. A continuous positive density on that interval has strictly smaller mean absolute displacement.

**Fix:** Split integration explicitly at the prescribed boundaries, resolve both endpoint regions adaptively and report convergence errors. Specify the measures \(d\lambda\) and \(dt\). Replace “exact” at line 54 with a numerically justified description. The coefficient `-12.266183177128791` is a finite-difference estimate at step \(0.01\).

The fixed-exterior, one-dimensional scope qualifier is appropriate.

### 3. Gate 3C — Normal displacement remains geometrically flat

**Lines 72–73, 1162–1165, 1219. JSON line 685.**

Moving the central vertex in the ambient Euclidean embedding and recomputing its incident lengths preserves flatness while the triangulation remains nondegenerate. The induced Regge deficits vanish, and the geometric fan closes.

The measured action `1.819750115799715e-13` is consistent with numerical roundoff. It supplies no evidence of an \(O(\epsilon_n^4)\) non-flatness effect.

**Fix:** Treat this as a finite-amplitude flatness control. If testing nonlinear lifting, use a deformation that fails to preserve the common flat embedding and demonstrate its amplitude dependence.

The finite-state Gram itself is convincing. The linear-plus-fan cross residual is `5.828670879282072e-15`, Gram discrepancy `3.2423743632867845e-13`, and minimum eigenvalue `1.950411672650575e-09`. The Pure Sine and mismatched controls fail in the expected directions. The middle-state list contains two identical flat entries at indices 0 and 4, so it comprises nine weighted samples with eight distinct states.

### 4. Gate 1C — Preserve outward-rounded interval bounds

**Lines 877–896. JSON lines 131–146.**

The rational link Gram construction, factorial normalization, Regge sign and separate-side fan recurrence are consistent. The volume slope \(2\sqrt3\), threshold `4.558595885024579`, and finite-height approach to the negative limiting slope agree with the construction.

Converting both interval endpoints to ordinary floats collapses every reported enclosure into a singleton. That loses the directed-rounding guarantee.

**Fix:** Compare the interval directly with the requested outer bounds and export outward-rounded endpoints. The broad enclosure `[-45.675043, -45.675041]` remains consistent with the calculation. Describe the barrier at \(t=0.30\) as the sampled maximum.

### 5. Gates 2A–2C — Restrict the asymptotic claims and correct the slide diagnostic

**Lines 32–50, 374–382, 504–508, 536–557, 684–725.**

- **2A:** At \(q=\pi\), the conserved-load products approach `0.14969287580229926`, while the violating-load norm stays near `1.26464`. At \(q=0\), the crossing response stays bounded. Record the actual \(50+2\) dimensions and directly measure the claimed constraint rotation before attributing the divergence to that mechanism.
- **2B:** Lines 505–506 populate only the first star’s 62 spokes in a 122-component vector. Consequently, `dL_tan_norm` and `dL_perp_norm` are incomplete. Assemble both stars consistently before projection. The maximum length differences and reported gradient norms remain useful. The sampled displacement and leakage trends support an apparent finite slide and inverse-square leakage. They do not establish a continuum limit.
- **2C:** The flat Ward residual `8.602075790144297e-14` and positive sampled slab eigenvalues support the 240-edge calculation. Verify the full periodic Schur reduction against direct inversion, including the opposite slab, before assigning the extracted singular value an independently verified periodic pole interpretation.

## Remaining checks

**Gate 1A, lines 120–241.** The stable root formula follows from \(br^2+r+b=0\). The reported 10 negative roots, five near-luminal speeds and minimum squared root `5.152638302357883e-13` are mutually consistent. The bordered Gram construction squares the transfer singular values, whereas direct second-lag extraction resolves a tiny eigenvalue through cancellation. Its approximately \(10^{-9}\) discrepancy exceeds the target eigenvalue by three orders of magnitude. The evidence supports the numerical-artifact interpretation. “Exact” should refer to algebraic elimination, with the floating-point eigenvalue identified separately.

**Gate 1B, lines 423–487.** The normalized normal Schur stiffness, negative crossing eigenvalues, positive reduced spatial pencil, \(s_{\max}\approx0.2071\), and maximum saved inverse discrepancy `2.3342029390608232e-11` are consistent. Spatial positivity does not imply positivity of the complete Hessian.

**Gate 4, lines 1233–1255.** The spike sign reversal and both nonlinear negative controls succeed. The bordered control checks positivity without directly testing agreement with the independently reduced minimum. Add that comparison, a common-convention zero-packing calibration, quadrature convergence and the normal-shift flatness control.

The rejection is driven principally by the invalid Gate 3B response comparison and the Gate 3A integration errors. It does not invalidate the narrower mirror, spike-slope or sampled tube findings.

VERDICT: REJECTED — NEEDS FIX