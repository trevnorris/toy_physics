VERDICT: SCOPED CLEAR

**Scope:** Blind physics-only R2 audit of the [S19A calculation](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py), [saved results](research/substructure_gates/tier1/results/s19a_proper_strain_breathing_and_chiral_cone.json), [R1 report](research/substructure_gates/reviews/audit_tier1_sprint19a_physics.md), and imported [S17A module](research/substructure_gates/tier1/s17a_relay_stability_and_step_mobility.py). I checked the equations, conventions and saved numerical evidence without rerunning the calculation.

**All three R1 Major findings are resolved.** Two minor physical interpretation issues remain. Neither changes the principal static stiffness or cone-mismatch conclusions.

## R1 Major findings

| Finding | R2 assessment |
|---|---|
| **#1 — Tension subtraction** | **Resolved.** Both conventions are correctly distinguished. \(\sum s=\sum z=7.75\) gives \(\Delta T_{\sum s}=0\) identically and \(\Delta T_D=-2.400\). Saved residuals agree to floating-point precision. The erroneous \(-1.800\) note is gone. |
| **#2 — Mechanical equilibrium and scope** | **Resolved.** The constrained Newton equations, pressure sign and relaxed compliance formula are correct. The verdict explicitly limits its claims to static fixed-occupation elasticity and assumed-mass estimates. |
| **#3 — Wilson reference** | **Resolved.** Both references are evaluated side by side, with the correct sign and factor. The mechanical conclusion is explicitly reference-dependent. |

The [equilibrium results](research/substructure_gates/tier1/results/s19a_proper_strain_breathing_and_chiral_cone.json#L284-L308) give

\[
\begin{aligned}
\sum h_* &= 7,\\
\|g_\perp\| &= 2.7272380260208484\times10^{-10},\\
P_{\rm ext} &= 0.8093553140829458,\\
\lambda_{\min}(H_*)&=0.5192267051030421,\\
K_{\rm relax}(h_*)&=0.24924551590701327\\
&=1193.7983050432756\,K_D.
\end{aligned}
\]

The resulting \(1.5803264370141124\) is correctly classified as an assumed-mass estimate. Dynamical pole exclusion remains open.

For the [Wilson reference change](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py#L681-L690),

\[
E_{m_0}-E_{m_{\rm eff}}
=-2\sum_i z_i(h_i^{-1}-1),
\qquad
\Delta K_{\rm uniform}=-\frac{4(6.875)}{49}.
\]

The analytic shift is \(-0.5612244897959183\), consistent with the numerical change from \(+0.25678135722462625\) to \(-0.3044431681315604\).

## R1 Minors and scope checks

- **G1 — Resolved.** The periodic \(3^3\times20\) neutral overlap is present. The Gaussian displacement, eight-oscillator squeeze and fermion determinant factors are consistent with the stipulated completion. Saved overlaps are \(0.9951291724219355\), \(0.5479594369418014\) and \(0.28181694350240916\) for \(\eta=0,2,4\).
- **G2 — Resolved.** Combined excess curvatures are \(-105.14240401514105\) and \(-162.9457295860664\) times \(K_D\). Gauge-only values are \(-107.9678703142379\) and \(-210.5859574048498\). The nine-bond continuation assumption is disclosed.
- **G3 — Resolved.** Registered-step photon maximum speed changes are \(1.3646754623009016\times10^{-6}\) under momentum-step halving and \(7.189911331695331\times10^{-6}\) under transverse refinement. Polarization ratios \(1.0323052821561651\) and \(0.9798630915937849\) correctly straddle unity, both substantially separated from the fermion ratio \(0.6416717277787629\).
- **G4 — Substantively resolved.** C3 and C4 now compare physically distinct prescriptions. C4 correctly demonstrates the Wilson-reference curvature reversal.

## Remaining findings, ranked by severity

**Minor 1 — G4 C3 overstates the removal of exterior inertia.**  
[Lines 1302–1311](research/substructure_gates/tier1/s19a_proper_strain_breathing_and_chiral_cone.py#L1302-L1311) set exterior \(a_t=1\). Since inertia scales as \(1/a_t\), each exterior layer retains unit inertia. The control removes the *enhanced* exterior inertia, leaving approximately 19.10% of the modified total inertia on those layers. The reported speed \(0.7611913264102346\) is consistent with that replacement. Literal removal at fixed magnetic weights would give approximately \(0.84629426\) in the long-wavelength limit. The control remains physically meaningful.

**Minor 2 — G2 negative-definite Hessians require a qualification on “relaxed” stiffness.**  
[The fixed-reference results](research/substructure_gates/tier1/results/s19a_proper_strain_breathing_and_chiral_cone.json#L264-L282) have seven negative eigenvalues. Consequently, \((\mathbf1^TH^{-1}\mathbf1)^{-1}\) describes stationary constrained curvature at a maximum, with no stable internal minimization. The headline uniform-curvature sign reversal remains correct.

**Final scope:** The static reference dependence, constrained equilibrium, tension-subtraction identity, flat cone mismatch and registered-step birefringence are supported within the stated approximations. The historical tension remains an input, finite-thickness subtraction retains interface-interaction effects, and convergence for the other stepped geometries has not been independently established. No new major sign, normalization, factor or mathematical error was identified.