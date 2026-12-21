# Round-2 physics and mathematics audit

**Two of the four Round-1 defects are resolved.** The Einstein endpoint repair and Voronoi joint bounds pass. The equilibrium interpretation remains unsupported, and the new determinant interpolation introduces a demonstrable mathematical inconsistency.

Audited the [script](research/substructure_gates/tier1/s8a_orbital_binding_gravity_budget.py), [saved JSON](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json) and [Round-1 audit](research/substructure_gates/reviews/audit_tier1_sprint8a_physics.md) at workspace HEAD `d2e93ec2b`. The Sprint 8A artifacts are uncommitted. This audit uses independent derivations, source inspection and arithmetic checks of the saved measurements, without replaying the simulation.

| Round-1 defect | Round-2 finding |
|---|---|
| 1. Einstein endpoint | **Resolved** |
| 2. Equilibrium TI | **Blocked** |
| 3. Gauge-coupled determinant and coexistence | **Partially resolved — blocked** |
| 4. Voronoi joint bounds | **Resolved within scope** |

## 1. Einstein shoot — resolved

The pole subtraction and logarithmic moment decomposition in lines 189–219 are correct. Substituting \(x=\sin t\) gives

\[
-\frac12\int_0^1\log(1-x^2)\,dx=1-\log2.
\]

Richardson extrapolation supplies the endpoint coefficients to fourth order under the stated endpoint expansion. The remaining logarithmic integrand behaves as \(O(x^3\log x)\) in endpoint distance.

I checked **all 15 converged production shoots**.

| Check | Saved relative error |
|---|---:|
| Clock_Wall, 40k | \(1.8088944025637716\times10^{-15}\) |
| All 14 binding shoots | \(2.2096714547534222\times10^{-15}\) to \(6.441400501997043\times10^{-14}\) |
| Clock_Wall 20k→40k, \(M\) | \(1.679687659523502\times10^{-14}\) |
| Primary binding 4k→8k, \(M\) | \(3.4185820140691827\times10^{-9}\) |
| Primary binding 4k→8k, \(R\) | \(4.1991612802625755\times10^{-8}\) |
| Primary binding 4k→8k, \(D\) | \(7.481664818978105\times10^{-8}\) |

The first-moment accuracy claim passes. The refinement checks establish numerical stability for the supplied interpolated potentials.

## 2. Parallel tempering and TI — equilibrium remains blocked

The replica-exchange sign, three-color periodic updates, staples and acceptance probabilities are correct. The correlated block-jackknife formulas correctly propagate the trapezoidal TI calculation. All three saved TI curves reproduce their trapezoidal sums within \(8.881784197001252\times10^{-16}\).

The character bound follows from the positive zero-current contribution,

\[
Z_g\ge I_0(b)^{10V}.
\]

Combining this with the tree-Jensen upper bound and Hölder lower bound is valid. The largest reported upper-bound overshoot is only \(0.25911231135219387\) reported standard errors.

**Remaining defect 2A — equilibration is contradicted by the diagnostics.**

At \(b=0.740\), the [saved measurements](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json#L599) give

| Start | Plaquette | Reported SE |
|---|---:|---:|
| Cold | 0.6292373504537343 | 0.003839266713387359 |
| Haar | 0.3877620676174113 | 0.003649190737592527 |

The discrepancy is **45.588516264180036 combined reported SEs**. The free-energy gap there is \(0.037829696755480535\). The maximum gap \(0.10505931735660212\) actually occurs at \(b=1.25\).

Three cold-chain exchange intervals have zero accepted swaps. Pooling seven blocks from each metastable preparation cannot establish their equilibrium phase weights. The analytic bounds do not determine those weights either.

The `scope_boundary` still claims equilibrium TI, and lines 879–889 describe independent equilibrated configurations. Both claims exceed the evidence.

**Remaining defect 2B — uncertainty propagation stops prematurely.** Line 1000 interpolates marginal standard errors directly. A correlated interpolated observable requires the covariance term. The coexistence roots and gravity budgets also lack propagated sampling and TI-discretization uncertainties.

## 3. Live determinant and binding shoots — algebra passes, interpolation fails

The operator reduction is exact because, with \(A=1-z+z/c_0\),

\[
A(1-u)=1-z,\qquad Au=z/c_0.
\]

The four-component normalization, matrix construction and phase-quenched log-average are correct. The recorded matrix-versus-momentum discrepancy is \(4.218847493575595\times10^{-15}\).

The script evaluates 12 configurations at each of ten couplings and eleven \(u\)-nodes, including the analytical identity node.

**Remaining defect 3A — inadequate reweighting evidence.** The minimum ESS is \(1.0607260004737824/12\), and the maximum absolute PQ–Q difference is \(0.042114539532700945\). The saved JSON omits the ESS grid and its minimizing coordinates, so the claimed location at the transition cannot be verified. Neither independence nor reliable phase-quenched overlap is established.

**New defect 3B — interpolation violates Jensen’s inequality.**

For every common finite configuration sample,

\[
f_{\rm PQ}=-V^{-1}\log\langle e^{-Vf}\rangle
\leq\langle f\rangle=f_{\rm Q}.
\]

The independently constructed PCHIP interpolants violate this inequality at **all six saved \(z=0.25\) comparisons**. For example, [JSON lines 868–871](research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json#L868) give, at \(c_0=6.45,b=0.82\),

\[
f_{\rm PQ}=0.375615085468483
>0.37555032213906725=f_{\rm Q}.
\]

This is a deterministic interpolation error. It also distorts the exact exterior slope. The trace identity requires \(g'(0)=-12.6\). Reconstructing the first PCHIP segment from the three saved \(z=0.25\) normalizations gives approximately \(-12.2416072\) for Haar PQ. At \(c_0=5\), this changes the determinant’s exterior slope from \(0.68\) to approximately \(0.751679\).

Interpolate configuration-level log determinants with the exact endpoint derivative, then form Q and PQ from the same interpolated samples. Verify refinement in \(u\).

### Coexistence and gravity arithmetic

The \(+2J\) correction is correct. All 19 target equations agree within \(3.13575770405361\times10^{-7}\). The five flat-top failures have \(U_{\min}<-J\).

For \(c_0=6.45,\ J=0.0046,\ \Delta u=0.05\), literal \(z^4\),

| Determinant | \(M\) |
|---|---:|
| PQ | 24312.12441897945 |
| Q | 23984.149708653924 |
| Flat \(8^5\) | 23014.48441466959 |

Twelve of fourteen converged shoots satisfy \(R\ge400\). Their smallest qualifying \(M\) is \(7181.843594536787\).

All neutral conversions pass conditional on \(M_{\rm avail}=Nr_{\rm sub}^3/(64\pi^2)\), giving \(6134.68104084467\) for \(N=31,r_{\rm sub}=50\). The shortfall remains a conditional warning.

## 4. Voronoi bounds — resolved within scope

The rescaling by \(144/n_{\rm covered}\) correctly matches all total couplings to \(144B\), including the 135 covered vertices of z10. The positive-character improvement is valid.

The non-Hermitian Schur argument works using the symmetric **majorant** of block norms. The exact edge norm is \(sc(1+|d|)/c_0\), and the transport map gives \(L_f=\sum_e|P_{fe}|\). Consequently,

\[
\sigma_k(H_U)\ge \sigma_k(H_{\rm flat})-\Delta(\delta)
\]

provides the required determinant bound throughout the restricted tree-gauge box.

The saved block-symmetry and single-edge SVD relative errors are \(1.2858034186908532\times10^{-16}\) and \(6.429017093454266\times10^{-16}\). All 24 optimized widths lie inside their permissible Weyl intervals.

| Mesh | Certified positive core at \(B\) | Certified negative core at \(B\) |
|---|---:|---:|
| FULL | 10 | 150 |
| z14 | 2 | 40 |
| z10 | 2 | 20 |

Continuity establishes sign crossings. The JSON scope correctly excludes exact Voronoi coexistence and binding gravity floors. The stale script header at lines 65–69 still promises those unsupported results and should be corrected.

## Required corrections before clearance

1. Establish PT mixing and phase weights, with demonstrable exchange connectivity and convergence across preparations.
2. Propagate correlated uncertainties through interpolation, coexistence roots and gravity budgets.
3. Establish determinant overlap with adequate sampling and retain node-resolved ESS diagnostics.
4. Repair determinant interpolation, enforce the exact exterior slope and Jensen ordering, and rerun the affected shoots.

The repaired Einstein identity and Voronoi bounds survive independently. The present evidence cannot establish an equilibrium binding gravity-budget exclusion.

**PHYSICS BLOCKED**