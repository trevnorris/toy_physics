# Tier-1 Sprint 17A — Independent physics audit

**The saved `all_pass: true` does not establish the advertised scientific conclusions.** I found blocking errors in the nucleation geometry, interface product-state energy, quantum mobility interpretation, and calibration controls, together with several unsupported scope claims.

I audited the supplied script and JSON independently of previous reviews. The repository’s mandatory guarded execution was unavailable because sandbox access to the systemd user bus was denied and the escalation requests failed. Consequently, this is an analytical audit with numerical consistency checks against the saved results, without an independent numerical rerun.

## Gate 1A — TwoHole

The contact construction is internally consistent.

- Lines 300–369 correctly implement the symmetric two-particle basis, transverse multiplicities, hard-core Schur projection and attractive-contact resummation.
- The orbital attraction is \(9/16\). The additional Wilson attraction is \(0.1800117819232981\), giving total attraction \(0.7425117819232981\). The Hamiltonian subtracts that total with the correct sign.
- The mobile exterior surface resolvent and repulsive contact denominator have consistent signs.
- The direct control has \(4^2 4^3-4=1020\) states and source norm squared \(4D-1=15\). Its reported agreement is consistent with the contact calculation.

**Incorrect numerical claim — lines 14–15, 422, 475.** The docstring claims `gap2_lb >= 1.42438`. Both Wilson JSON rows report `1.418342628849719`. Correct the docstring and identify this as the lower bound for the specified effective two-hole Hamiltonian.

## Gates 1B–1E — Relay, Dimer, Gravity and Step

| Check | Finding |
|---|---|
| Fraction shell enclosure, 506–537 | Closed-walk multiplicities, geometric remainder and inverse-bound ordering are consistent. The supplied auxiliary bound constants remain assumptions of this standalone calculation. |
| Unit-speed completion, 540–555 | Correct Clifford normalization and cancellation of four real oscillator zero-point energies against two occupied fermion bands. |
| Static relay, 557–609 | Correct exponential decay, opposite/same-sign interaction and pressure signs. The direct pressure check covers homogeneous interior links. |
| Dimer, 611–628 | The induced-matching expression is consistent conditional on the stated energy cap. The \(H\) upper bound additionally assumes the specified gravity-scale and radius constraints. |
| Gravity, 630–713 | Scalar equations, warp derivative, junction jump, exterior decay condition and constraint signs are consistent. This remains a conditional matched thin-wall BVP. |
| Step, 715–740 | Green-function normalization and division by two for the periodic two-step configuration are consistent. |

**Corrections required**

- Lines 23 and 568 omit \(D=13,15\) from the advertised \(1\ldots16\) scan.
- Line 34 gives `0.080196` for the mixed partial step energy. JSON line 246 gives **`0.08020230420555645`**.
- Lines 578–586 apply the pressure expression across source discontinuities although the pressure identity is checked only inside the film. Qualify `T_stress` and `H_stress` as discretization-dependent diagnostics or derive the interface contribution explicitly.

## Gate 2 — Bulk and interface stability

The ten requested nonuniform configurations are present. The Fourier Laplacian, mixed derivative term, \(V^{-2}\) FFT normalization, bond counting, Wilson hopping and local \(h^2\) Cauchy–Schwarz expression are consistent. The direct-wall energy \(K+\nu+4\sigma_b\) is correct.

### Blocking finding 1 — Unsupported rigorous certification

**Lines 229–253, 919–933, 1036–1045, 1139–1141.**

The rational Schur-tail test certifies its supplied rotor coefficients. Those coefficients originate from floating-point diagonalization with clipped eigenvalues and lack a certified lower enclosure of the polar-curl diagonal. Positive numerical remnants of null modes can increase the inferred kinetic coefficient.

Furthermore, subtracting the pure-phase gauge lower bound combined with a \(U=1\) fermion diagnostic does not establish a lower bound on the coexistence excess.

**Fix:** Enclose the polar-curl coefficients conservatively or downgrade the certification labels. Separate the five positive conditional lower-bound rows from the ten diagnostic coexistence comparisons.

### Blocking finding 2 — Missing relay variance in the softened product state

**Lines 1077–1099.**

For an exterior/active product state with \(n=\sin^2\theta\), the relay source satisfies

\[
\langle S\rangle=1-n,\qquad
\langle S^2\rangle=1-n.
\]

The code evaluates the relay potential using only the mean source. It therefore omits the positive per-face contribution

\[
\Delta E=\frac{\mu^2v^2}{2}\sum_i n_i(1-n_i).
\]

At the midpoint of the one-layer scan, the omitted energy is **0.0274658203125**. It affects both coherent and incoherent preparations.

**Fix:** Include the variance for a factorized orbital/relay trial state, or explicitly formulate a relaxed mean-source diagnostic. Recompute the scan and optimizations. The correction strengthens the sharp-interface preference in this restricted trial family.

Additionally, lines 1048–1069 omit \(D=5,11\) from the advertised \(1\ldots12\) comparison. Line 1146 reports an unloaded wall margin. The corresponding loaded margin requires subtracting \(8\Pi\).

## Gate 3 — Step energy and quantum mobility

The Wilson dimensional reduction, periodic-\(x\) calibration against the matching Bloch sum, antiperiodic transverse fermion convention, SCHA plaquette construction, \(y\leftrightarrow z\) averaging and two-corner coexistence subtraction are consistent. The reported `ds = -0.25` has the correct normalization.

The open-\(w\) point-defect quadratic expansion also has the correct linear and self-energy terms for the **isotropic** relay.

### Blocking finding 3 — Incompatible nucleation geometries

**Lines 54–55, 1425–1430, 1499.**

The code combines a spherical three-dimensional critical radius with a circular two-dimensional barrier.

For a circular nucleus,

\[
R_c=\frac{\tau}{\Delta f},\qquad
E_c=\frac{\pi\tau^2}{\Delta f}.
\]

For a spherical nucleus on the three-dimensional face,

\[
R_c=\frac{2\tau}{\Delta f},\qquad
E_c=\frac{16\pi\tau^3}{3\Delta f^2}.
\]

The isotropic \(8|9\) circular radius is **1940.5506985473997**, half the reported spherical radius. The existing `>3500` gate fails under the advertised two-dimensional interpretation.

**Fix:** Report consistent radius/barrier pairs for each geometry and state the isotropic capillarity assumption.

### Blocking finding 4 — Incorrect single-kink bandwidth

**Lines 1465–1473, 1515.**

The reported `single_kink_bandwidth_4K = 0.125` does not follow from the implemented Hamiltonian. Exchanging an unlike pair at an isolated domain wall creates two additional kinks. Flipping an adjacent equal pair translates the wall by two sites with amplitude \(u\).

The projected first-order single-wall bandwidth is therefore \(4u=0.040\). The periodic ED itself contains even numbers of domain walls.

**Fix:** Remove the single-kink claim or calculate the appropriate isolated-wall sector independently. Reserve \(4K\) for the applicable single-particle hopping dispersion.

### Scope qualification

Lines 48–61, 1406–1414 and 1488–1504 establish a composite finite-size step estimate and an effective even-parity one-dimensional ED. The saved gaps support rapid suppression over \(N=4,6,8,10\). They do not establish asymptotic exponential scaling or microscopic three-dimensional face mobility. The assembled tension also combines different finite volumes and uses the \(7|8\) estimate for both ledges.

## Gate 4 — MUST-FAIL controls

The weak-relay false minimum, reduced-amplitude trap, planar same-sign concavity and matching-boundary-condition calibrations are consistent.

**Blocking finding 5 — Synthetic same-sign quantum control, lines 1486, 1502, 1548.**

The purported `++` quantum control uses an imposed `+5.0e-4` field. It never derives the same-sign ledge bias from the film calculation. Consequently, it verifies the response to a prescribed positive bias and cannot independently validate the same-sign physics.

**Fix:** Calculate the loaded \(++\) film difference at the same volume and specified load, pass that value into the ED, and retain the imposed-field experiment separately as a sign control.

## Audit record

- [Audited script](research/substructure_gates/tier1/s17a_relay_stability_and_step_mobility.py)
- [Audited JSON](research/substructure_gates/tier1/results/s17a_relay_stability_and_step_mobility.json)
- Repository HEAD `f44b88065`. Both supplied artifacts were untracked. No files were modified.

The effective-model calculations contain useful evidence for a sharp relay film and substantial step tension. The five blocking findings prevent scientific clearance of Sprint 17A as submitted.

VERDICT: REJECTED — NEEDS FIX