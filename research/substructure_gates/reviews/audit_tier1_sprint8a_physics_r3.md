# Round-3 physics and mathematics audit

**Two substantive Gate 2 defects remain, and the revised equilibrium construction introduces additional mathematical problems.** The determinant interpolation repair, Einstein endpoint treatment and Voronoi bounds survive review.

Audited the [script](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py), [saved JSON](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json) and [Round-2 audit](research/substructure_gates/reviews/audit_tier1_sprint8a_physics_r2.md) at workspace HEAD `d2e93ec2b`. The Sprint 8A artifacts are uncommitted. This review uses independent derivations, source inspection and arithmetic checks of saved measurements, without replaying the simulation.

| Round-2 defect | Round-3 finding |
|---|---|
| 2A. Equilibrium TI | **Blocked** |
| 2B. Correlated uncertainty | **Partially resolved — blocked** |
| 3A. Determinant overlap | **Improved — conditional overlap only** |
| 3B. Jensen ordering and exterior slope | **Resolved** |
| Stale header | **Partially resolved** |
| Gate 1 and Gate 3 | **Pass within scope** |

## 1. Two-branch thermodynamic integration

### Gaussian normalization and TI algebra pass

The 973 cotree coordinates contain five flat holonomies and 968 nonzero Maxwell modes. The primitive holonomy lattice supplies the required \(G_0\) volume factor.

Using momentum multiplicities \((10,40,80,80,32)\) at \(\hat k^2=(3,6,9,12,15)\), I independently obtain

\[
3\sum_{k\ne0}\log\hat k^2-2\log V
=1620.6676958963537.
\]

The saved Kirchhoff discrepancy is \(4.547473508864641\times10^{-13}\). Both Gaussian free energies and two-loop coefficients reproduce correctly.

| Quantity | Saved value |
|---|---:|
| \(f_{\rm quad}(6)\) | -49.43589328725646 |
| \(f_{\rm IS}(6)\) | -49.469953292912955 |
| ESS at 6 | 1923.4441599894071 / 4000 |
| Maximum sampled \(\lvert\Phi\rvert\) at 6 | 1.41804315530708 |
| Sampled wrapping fraction | 0 |
| TI versus IS difference at 4 | 0.0011334575391757085 |

The downward one-loop subtraction has the correct sign and coefficient. The saved disordered trapezoidal increments through \(0.72\) and directly reconstructible ordered increments agree to floating-point precision.

### Defect 2A(i) — the stated exact compact IS anchor is mathematically invalid

[Lines 762–786](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py#L762) sample an unrestricted Gaussian on \(\mathbb R^{968}\). Multiplying its density by the proposed importance weight cancels its quadratic suppression exactly:

\[
e^{-\beta\|\Phi\|^2/2}
e^{\beta\sum_p(\cos\Phi_p-1+\Phi_p^2/2)}
=e^{\beta\sum_p(\cos\Phi_p-1)}.
\]

The right-hand side is bounded below by \(e^{-2\beta N_p}>0\) throughout an infinite-volume integration domain. **Consequently, the proposed unrestricted importance-weight expectation diverges.**

The compact integral requires a fundamental domain or an appropriately normalized wrapped proposal. Zero observed wrapping and good empirical ESS do not establish this normalization.

Furthermore, both anchors reuse `Phi_unit` from the same Gaussian draws. The \(\beta=4\) comparison is correlated with the primary anchor, despite being described as independent.

### Defect 2A(ii) — the phase minimum is not finite-volume equilibrium

Even granting perfectly normalized, exhaustive phase-restricted partition functions,

\[
f_{\rm eq}
=-\frac1V\log\!\left(e^{-Vf_d}+e^{-Vf_o}\right).
\]

At equal branch free energies, the script's minimum exceeds this expression by

\[
\frac{\log2}{243}=0.002852457533168499.
\]

The distinction has a measurable effect on the saved plaquettes. At \(\beta=0.735\), the [saved branch free energies](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json#L753) imply, conditional on that two-phase decomposition,

| Quantity | Value |
|---|---:|
| Disordered weight | 0.11061749818561203 |
| Reconstructed disordered plaquette | 0.38487387397764006 |
| Ordered plaquette | 0.6261157391480109 |
| Two-phase plaquette | 0.5994301675652337 |

The difference from the reported equilibrium plaquette is **9.61 reported SEs**. This comparison illustrates the omitted mixing correction, subject to the branch-normalization assumptions.

The reported \(0.7313799350622552\pm0.0023373200515976957\), with spline crossing \(0.7325501430148084\), is a **branch-crossing estimate**. A finite compact lattice has an analytic equilibrium partition function at real finite coupling.

[Lines 941–946](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py#L941) check whole-chain means only. They cannot demonstrate zero tunneling, within-phase equilibration or correct restricted phase weights. The ordered grid also starts at \(0.730\), despite header claims of \(0.71\), and the root search permits extrapolation to \(0.720\).

### Analytical bounds

The Hölder, positive-character and tree-Jensen inequalities are valid. All 24 saved rows satisfy the lower bound. The sole upper overshoot occurs at \(0.18\), giving exactly \(0.21313133223658662\) reported SEs.

However, the interpolated free energy fails the continuous lower bound near zero. The first three saved disordered nodes imply a PCHIP derivative of \(-0.005570827410685486\), whereas the exact derivative vanishes. At \(b=10^{-5}\), the interpolant gives approximately \(-5.6074\times10^{-8}\), below the Hölder lower bound of approximately \(-5\times10^{-9}\).

## 2. Correlated uncertainty propagation

The ten-block leave-one-out algebra for the **gauge TI** is correct. The previous marginal-SE interpolation has been removed.

The saved checks include:

| \(c_0\) | PQ coexistence | Reported JK SE | TI discretization difference |
|---|---:|---:|---:|
| 5.00 | 0.5440764959548533 | 0.0005444505758947891 | 0.000012689138967125757 |
| 6.45 | 0.7809899755957169 | 0.0007570062559155939 | 0.0004311004457356882 |

**Remaining defect 2B.** [Lines 1338–1358](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py#L1338) and [1431–1455](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py#L1431) vary the gauge curves while retaining all determinant configurations and their original splines in every jackknife replicate.

Consequently, the calculation omits determinant sampling variance and its covariance with the plaquette measurements drawn from the same chains.

The primary masses \(10927.17417947216\pm16.791347317033605\) and \(25288.529743687843\pm44.42310893023139\) therefore carry conditional gauge-TI uncertainties. The gravity jackknife also uses a 1k grid, and only two shoots receive propagated uncertainties. The spline comparison omits \(R\).

## 3. Live determinant, overlap and Einstein refinement

### Defect 3A — improved overlap with a changed ensemble

The AP5 transformation correctly rotates each direction's averaged Polyakov-loop phase to \(\pi\). Opposite constant link factors cancel around every plaquette. The saved mean-plaquette discrepancy is \(2.220446049250313\times10^{-16}\).

I checked all **88 saved ESS entries**.

| Branch | Minimum ESS | \((\beta,u)\) |
|---|---:|---|
| Disordered | 7.666033453049373 / 24 | (0.745, 1) |
| Ordered AP5 | 8.360141362609957 / 24 | (0.750, 1) |

These are substantial improvements. ESS measures weight concentration within the sampled ensemble. Independence of configurations separated by 26 sweeps remains unverified.

The projection changes gauge-invariant holonomies and hence the charged determinant. The JSON identifies the projection, but its asserted \(O(1/V)\) free-holonomy correction is unestablished. A single lattice size cannot verify that scaling.

More importantly, the correct two-phase PQ expression would require

\[
f_{\rm joint}
=-V^{-1}\log\sum_{\alpha=d,o}
e^{-V(f_\alpha+f_{{\rm det},\alpha}^{\rm PQ})},
\]

with consistently specified ensembles. Selecting the determinant branch solely at the pure-gauge crossing can move the transition incorrectly and creates an artificial potential discontinuity.

### Defect 3B — resolved

Configuration-level clamped splines correctly enforce

\[
g'(0)=-12.6,\qquad
f'_{\rm det}(0)=4-\frac{16.6}{c_0}.
\]

The common-sample log-average guarantees Jensen ordering, preserved by convex interpolation in \(\beta\).

All 42 saved Q/PQ comparisons pass. The maximum violation is zero, the matrix-versus-momentum discrepancy is \(7.216449660063518\times10^{-16}\), and the sampled off-node error is \(0.0001869498196815922\). The latter is a spot-check maximum.

### First-moment residual

The discontinuity plausibly explains the observed second-order residual. For cumulative Simpson integration, the discrete product-rule defect on a panel has the form

\[
\frac{h^2}{9}
\left(\Delta_{12}F\,\Delta_{12}s-
\Delta_{01}F\,\Delta_{01}s\right),
\]

where \(F=\sqrt{2KW}\) and \(s=\sqrt{K/(2W)}\). A panel containing a finite jump contributes \(O(h^2)\).

The primary crossing lies at grid indices \(305.9973\) and \(611.9946\). The saved residual decreases from \(1.8617334827881868\times10^{-10}\) to \(4.541805217979468\times10^{-11}\), a factor of \(4.0991\). The relative mass difference is \(4.309251963983768\times10^{-5}\).

This supports the numerical explanation. It does not validate the physical discontinuity. The JSON lacks the two one-sided determinant values needed to independently verify its amplitude.

## 4. Gates 1 and 3

**Both retain scoped clearance.**

Clock_Wall reproduces \(R=460.0373220589919\), \(D=11.763538453972469\), \(M=115328045.91478221\), with first-moment relative error \(1.8088944025637716\times10^{-15}\).

All 24 Voronoi optimized widths remain inside their admissible Weyl intervals. The symmetric block-norm majorant, transport bounds and matched \(144B\) normalization remain valid.

| Mesh | Certified positive core at \(B\) | Certified negative core at \(B\) |
|---|---:|---:|
| FULL | 10 | 150 |
| z14 | 2 | 40 |
| z10 | 2 | 20 |

The revised Gate 3 header correctly limits its claims to sign crossings. Gate 2 still overstates exact equilibrium, independent anchor verification, overlap and complete uncertainty propagation. The baseline floor is \(47077.54638985593\), so \(47078\) should be identified as rounded.

## Required corrections before clearance

1. Normalize the compact importance-sampling integral and independently validate its anchor.
2. Establish finite-volume phase weights and combine consistently defined gauge and determinant sectors.
3. Jointly resample plaquettes and determinant configurations through coexistence and gravity calculations.
4. Enforce the small-coupling free-energy constraint and correct the remaining header and scope claims.

The present measurements support a conditional gravity-budget warning. They do not establish an equilibrium binding gravity-budget exclusion.

**PHYSICS BLOCKED**