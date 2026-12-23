# Independent physics audit — S21N

**The numerical evidence supports an instability of the specific externally supported discrete equations. The stronger conclusion that these are physical, curvature-carrying instabilities independent of source and constraint artifacts is not established.**

I found two major defects in the physical interpretation of G2 and G3, together with several narrower qualification issues. The underlying variational calculation is substantially sound.

**References** — [Python script](research/substructure_gates/tier1/s21n_curved_td_fan_periodic_bulk_and_clock.py) (`P`) and [results JSON](research/substructure_gates/tier1/results/s21n_curved_td_fan_periodic_bulk_and_clock.json) (`J`). I also checked the inherited Lorentzian geometry and Bloch operators at `1de787156`.

Both S21N artifacts are uncommitted. This is an analytical audit against the saved numerical evidence. Automatic approval rejected my independent guarded numerical diagnostic with `approval request failed`. I did not bypass the resource guard or modify either artifact.

## 1. G1 — Action, Ward identities and absolute normalization

**Assessment — mathematically sound within the tested regime.**

- The Lorentzian Gram construction, signed dihedral-angle branches, absolute hinge volumes and Schläfli reduction are consistent on the nondegenerate causal branch. The inherited angle derivatives have the correct signs.
- The nonlinear Fan action in `P:243–289,471–511` implements
  \[
  S_f=-\frac{\tau_f}{4}(d_-^2+d_+^2)
       +\frac{(d_--d_+)^2}{2\tau_f}.
  \]
  Both the proper-clock derivative and frozen-clock specialization are correct. The proper clock is normalized to its reference length.
- Complex-step differentiation is valid locally because the discrete signature and branch selections remain fixed. It has the expected \(O(h^2)\) truncation error, subject to floating-point error. The reported unsymmetrized Hessian discrepancies and independent off-shell derivative check are convincing (`J:10–29`). “Exact” should be reserved for the analytical derivative identities.
- The flat Ward and bent-flat checks are appropriate. At \(z=1\), the periodic gauge generator has five redundant global translations, explaining why 20 columns do not imply 20 independent gauge directions. The additional homogeneous metric degeneracies explain the 30 static nulls.

The absolute EH normalization in `P:858–946` is correct for the chosen Regge action convention. The transverse Einstein operator has prefactor
\[
-\frac{|\det B|\,k'^2}{4},
\]
and its inverse gives the normalized timelike response \(2/3\), spatial response \(1/3\), and hence \(\gamma_5=1/2\).

The measured errors and approximately fourfold improvement under momentum halving support the claimed long-wavelength normalization (`J:264–382`). This is a successful linear-response test. It does not independently derive two-mouth Newtonian free fall.

## 2. Clamped column and periodic gravity

### What is established

The clamped determinant argument is valid. The leading determinant coefficient uses the correct mixed spatial/crossing minor, and Bareiss elimination establishes its sign exactly for the supplied binary floating-point matrices (`P:796–856`).

The unreduced periodic pencil is also correctly assembled:
\[
M(z)=P(1/z)^T H P(z),\qquad M(1/z)=M(z)^T.
\]

The reciprocal transpose is essential away from the unit circle. The implementation gets this right. The bordered solve introduces no inverse of the nearly singular crossing block.

| Preparation | Saved growing root | Direct relative residual |
|---|---:|---:|
| Proper, \(\epsilon=0.004\) | 131.9755467940244 | \(2.897717023847904\times10^{-19}\) |
| Proper, \(\epsilon=0.002\) | 131.64510711282125 | \(2.4026815684216417\times10^{-19}\) |
| Frozen, \(\epsilon=0.002\) | 30.688867731708342 | \(1.672731075142457\times10^{-18}\) |

The singular-value separation and reciprocal residuals provide strong evidence for isolated numerical roots of the stated equations (`J:502–553`).

The periodic construction removes the exterior spatial clamp. I find no evidence that these roots are artifacts of crossing-block Schur inversion.

### H1 — The torus-period constraint and source-conservation interpretation is incomplete

**`P:451–456,1132–1184,1200–1224,1313–1357`; `J:466,535,552,559,636–637`.**

The equilibrium solve restricts corrections to \(\ker C_{15}^T\), then constructs a compensating force \(J_{k0}\in\operatorname{im}C_{15}\). The dynamical pencil subsequently permits all 124 geometric variations.

These correspond to two distinct physical preparations.

- **Fixed external load.** The reported unrestricted Hessian is correct when the computed load is subsequently held fixed.
- **Enforced period constraint.** A persistent Lagrange multiplier requires the linearized constraint and multiplier variation. The corresponding pencil includes
  \[
  \begin{pmatrix}
  M(z)&C_{15}\\
  C_{15}^{T}&0
  \end{pmatrix}.
  \]

The script neither solves this constrained pencil nor reports \(C_{15}^{T}u_*\). Furthermore, the 15 columns encompass homogeneous temporal and mixed metric variations as well as spatial torus geometry.

The construction \(J_{124}=-M_{\rm flat}(1)\epsilon\,ds_{\rm TT}\) establishes static flat-background Ward orthogonality. It does not establish curved-background covariant conservation or conservation of the probe used at \(z_*\).

A vanishing edge-coordinate source Hessian does not resolve this issue. Along a nonlinear vertex displacement,
\[
\frac{d^2}{d\lambda^2}(J^Ts(\lambda))
=J^Ts''(\lambda),
\]
which need not vanish.

The reported residue is a legitimate algebraic response coefficient for that fixed probe. Its designation as a conserved physical residue requires additional justification.

### H2 — The deficit diagnostic does not establish physical bulk curvature

**`P:430–431,464–465,1200–1203,1221–1222,1398–1400`; `J:515–518,532–535,549–552,580,595`.**

This is the most consequential defect.

`eval_grav` returns a **single slab’s** hinge-angle sums. For spatial hinges on the lower and upper slices, these are one-sided bending contributions. The full spacetime Regge deficit requires contributions from both adjacent slabs.

For a multiplier \(z\), the assembled spatial-hinge variation is, with matching hinge indices,
\[
\delta D_{\rm full}
=\delta D_{\rm lower}+z^{-1}\delta D_{\rm upper}.
\]

The script takes the maximum over the unassembled array.

A bent hypersurface embedded in exactly flat spacetime can have nonzero one-sided extrinsic bending while its assembled spacetime curvature vanishes. Consequently, the current diagnostic can register a curvature signal for a flat embedding displacement.

This matters particularly because the proper \(\epsilon=0.002\) eigenvector has distance only `0.00047659686693510674` from the flat gauge subspace.

The reported `0.058677610925773845` is also an absolute angle derivative for a chosen eigenvector normalization. Calling it a physical 5.9% curvature perturbation has no invariant basis.

**Required correction:** report crossing-hinge deficits separately, assemble spatial-hinge deficits across adjacent slabs, and evaluate a curvature observable whose gauge interpretation is justified on the curved background. Apply the same correction to the stationary background curvature measurement.

## 3. G3 — Coupled elastic matter

### Variational consistency and flat stability

**Assessment — sound for the specified reduced matter model.**

The metric derivative of the simplex scalar action, amplitude derivatives, mass quadrature and proper-clock inertia derivative are consistent (`P:513–581`). The coupled Hessian includes both mixed derivative blocks, and the equilibrium and mode projections use compatible variables.

The flat 16-multiplier calculation supports CFL stability for this finite matter sector (`J:560–565`).

Positive quadratic energy can also be justified analytically here. Writing the matter recurrence as
\[
Wq_{n+1}+Aq_n+W^Tq_{n-1}=0,
\]
a conserved quadratic energy is
\[
E=\frac14\left[
(q_{n+1}-q_n)^TM(-1)(q_{n+1}-q_n)
-(q_{n+1}+q_n)^TM(1)(q_{n+1}+q_n)
\right].
\]

The static scalar stiffness gives \(M(1)<0\). At the alternating temporal endpoint, the added inertia dominates the spatial and mixed terms. Using the flat inverse Gram matrix, a conservative lower bound on the alternating action coefficient is
\[
\frac{100}{\sqrt{5/3}}
-\sqrt{\frac23}\left(40+8+\frac14\right)>0.
\]
Thus the tested flat matter sector admits positive perturbation energy. Unit-circle multipliers alone would not have established that result.

### M1 — Covariance and the coupled conclusion are overstated

**`P:435–449,565–580,1310–1315,1351–1415,1435`; `J:559–595,637`.**

The simplex kinetic term has a geometric scalar-field formulation. The complete preparation additionally contains fixed spatial phase patterns, selected clock worldlines, and prescribed coordinate-indexed linear currents.

Only the eight real amplitudes are varied. The phase and supporting structures are prescribed. The proper-time denominator supplies geometric dependence but does not establish a fully varied covariant material system with conserved total stress.

The coupled experiment convincingly identifies an unstable root at `13.90460619917964`, with nonzero matter participation and excellent residuals. The 22 reported multipliers pass the stated numerical filter. Only the leading positive real root receives the stronger bordered isolation test.

The defensible conclusion is that **this particular externally supported, proper-clock, coupled amplitude model remains linearly unstable**. The calculation does not establish continuity with a specific G2 mode, exclude source-induced instability, or establish physical curvature for all 22 modes. Frozen-clock coupled matter was not tested.

## 4. Radiation, controls and reporting

| Finding | Assessment |
|---|---|
| Optical dust overlap (`P:949–1057`, `J:383–460`) | The prescribed-source pole and Ward diagnostics are meaningful. The Gaussian suppression and massless recoil threshold are conditional kinematic estimates. |
| IR radiation verdict (`J:634`) | “SHUT_OFF_IR_PARTICLES” exceeds the sampled-channel evidence. No exhaustive emission calculation or dynamical recoil simulation is supplied. |
| G4 (`P:1450–1512`, `J:599–630`) | C3 and C4 are useful physical negative controls. C1 and C2 largely restate selected comparisons. They do not independently eliminate constraint, source or one-sided-curvature artifacts. |
| Numerical summaries (`P:20–22,44–48,55`) | The negative-\(\epsilon\) clamped root is `1928.0500064140767`, the proper periodic \(0.004\) root is `131.9755467940244`, and the coupled \(0.0025\) maximum is `0.0021736595311817597`. The introductory summaries should match the saved values and their qualifications. |

## Final disposition

Retain the absolute EH and clock results, the clamped counterexample, the flat elastic stability result, and the numerical instability of the fixed-load periodic pencils.

Revise the physical interpretation of G2 and G3 before accepting the overarching verdict in `J:632–637`. The principal outstanding requirements are the constraint-consistent stability calculation, assembled spacetime curvature diagnostic, and justified source-conservation and matter-covariance claims.

**VERDICT: REJECTED / NEEDS REVISION**