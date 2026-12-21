# Sprint 6B — Independent physics audit

**Finding:** The implemented mathematics is consistent. I found no sign, normalization, transport, or discretization error requiring a rerun. There are important limitations on the interpretation of Gate 2 and adverse physical results in Gate 3.

I independently derived the conventions, inspected the [script](research/substructure_gates/tier1/s6b_disordered_isospectral_gravity.py) and its imported Voronoi operators, and cross-checked the [saved JSON](research/substructure_gates/results/s6b_disordered_isospectral_gravity.json). I did not rerun the eigensolver.

## 1. Mathematical conventions

| Check | Verdict |
|---|---|
| Euclidean determinant signs and multiplicities | Correct |
| TT and conformal Einstein coefficients | Correct |
| Levi-Civita spin connection sign | Correct |
| GL2-Magnus ordering and commutator | Correct |
| P1 simplex factorization and volume normalization | Correct |
| Triangle-holonomy curvature extraction | Correct |
| Continuum induced stiffness reference | Correct |
| Voronoi EM normalization | Correct |

**Effective action.** Writing \(K(z)=K_0(2a\sqrt z)\), the implementation gives

\[
\Gamma_B=-4\operatorname{Tr}_N K(Q_s),\qquad
\Gamma_F=+\operatorname{Tr}_{4N}K(X_F).
\]

These are the correct regulated Euclidean signs. The continuum heat-kernel curvature coefficient gives

\[
M_{\rm ind}=
\frac{(1+2am_s)e^{-2am_s}}
{64\pi^2a^3c_s^3},
\]

consistent with the script.

**Einstein normalization.** For \(\Gamma_{\rm EH}=-\frac M2\int\sqrt g\,R\), both TT polarizations satisfy \(\operatorname{tr}E^2=2\). The prescribed metrics give

\[
\frac{\Gamma_{\rm TT}}V=\frac{M}{8}\epsilon^2q^2,
\qquad
\frac{\Gamma_{\rm CONF}}V=-3M\epsilon^2q^2
\]

through quadratic order. Consequently both extraction factors, \(4/q^2\) and \(-1/(6q^2)\), are correct.

**Spin transport.** The symmetric-vielbein Fréchet derivative, Christoffel contraction and antisymmetric connection agree with the tetrad postulate. The transport generator is correctly

\[
A=-\frac12\sum_{a<b}\omega_{ab}(\dot x)\gamma_a\gamma_b.
\]

The Magnus commutator has the correct negative sign for chronologically ordered Gauss nodes. The sixth-order exponential polynomial is an approximation, so “exact” transport is overstated.

**Simplex and holonomy.** The barycentric gradients, \(1/120\) simplex volume, \(1/6\) lumping, AP5 phases and \(U_a^\dagger U_b\) factorization are consistent. The triangle orientation, half-area bivector, Clifford projection and final \(-4\) contraction correctly recover the scalar curvature at leading small-loop order.

## 2. Gate 1 — Flat vacuum

**Pass.** The literal Wilson residual is physically meaningful. The spin-independent projection discards the Clifford-vector and bivector commutator contributions to \(H^\dagger H\). Convexity of the regulated kernel also explains the positive residual.

- Minimum literal residual at \(a=0.60\) is \(0.00010080503672031667\).
- Maximum absolute flat-isospectral residual is \(7.401486830834374\times10^{-15}\).
- The smallest reported exterior lower bound is \(0.1722094947630175\).

The exterior bound is valid under the assumed exterior condition \(\phi^2\ge1.7\), with neutral spectators and the specified active scalar shift.

Two qualifications matter. Flat-isospectral cancellation is algebraic by construction. Also, the measured spin-defect RMS combines both commutator families and does not separately measure them.

## 3. Gate 2 — What the gravity calculation establishes

**Pass as an effective squared-kernel diagnostic.**

The curved calculation genuinely assembles metric-dependent scalar and spinor operators, including inverse metric, curved volume, normalization and nontrivial parallel transport.

However, the leading Einstein mechanism is substantially prescribed by the inserted \(+R/4\).

At quadratic TT order, the common orbital response cancels between the matched spectra. The scalar-curvature insertion already supplies an \(O(\epsilon^2q^2)\) contribution. Its positive induced stiffness follows from \(R_{\rm TT}<0\) and \(K'(z)<0\).

The calculation tests whether this mechanism survives discretization and competing spin-connection effects. It does not independently derive the curvature coupling.

### Saved four-relaxed-seed means

| Channel | \(a=0.60\) | \(a=0.30\) |
|---|---:|---:|
| TT \(+\) | 0.00407771 | 0.02006128 |
| TT \(\times\) | 0.00407773 | 0.02006132 |
| CONF | 0.00438814 | 0.01157904 |
| NO_R | −0.00055199 | −0.00233343 |
| Extrapolated \(M(0)\) | 0.00474180 | 0.02199474 |
| Continuum reference | 0.00671223 | 0.05719361 |

Values rounded for comparison.

### Control limitations

- **NO_R.** The cubic results confirm that removing the curvature insertion destroys the observed positive response there. The elongated mesh gives **positive** NO_R values of \(0.0006042794550417067\) and \(0.0014342282207844485\). The script's universal negative \(O(q^4)\) “Weyl tail” wording is unjustified. Neither the scaling nor a specifically Weyl-only contribution is established.
- **DIFF.** The numerical connection calculation is legitimate. The cancellation is strong, with \(M_{\rm tot}=-1.9982834276479785\times10^{-11}\) at \(a=0.60\). Nevertheless, a flat pure-gauge spin connection restores approximate unitary equivalence of the matched operators. This is a useful restricted consistency check. Full discrete diffeomorphism invariance remains unproved.
- **Rigid translation.** Essentially tautological. The flat calculation reuses the same gradients and volumes, and the shifted coordinates do not affect its operators.
- **CONF.** The negative Euclidean sign is meaningful. Universal Einstein normalization remains unresolved, particularly at \(a=0.30\), where the relaxed mean conformal stiffness is only about 58% of TT.
- **Holonomy.** The mean ratio \(0.9969770730125187\) and correlation \(0.9784338937352214\) support the curvature convention. This is a separate local test on 400 simplices with a smooth, non-torus-periodic \(q=0.40\) wave. The main gravity survey uses analytic curvature, not reconstructed holonomy curvature.
- **Low momentum.** The diagonal extrapolation mixes direction and magnitude. The elongated preparation improves momentum access but changes box geometry and disorder realization. Neither establishes a controlled continuum limit.

## 4. Crystal MUST-FAIL — Important interpretation correction

At \(a=0.60\), the saved crystal results are

| Quantity | TT \(+\) | TT \(\times\) |
|---|---:|---:|
| \(M_B\) | 0.01961406 | 0.02491875 |
| \(M_F\) | −0.00904711 | −0.01435186 |
| \(M_{\rm tot}\) | 0.01056695 | 0.01056689 |

The bosonic split is **27.0453%**. The total split is **0.0006167%**, which correctly prints as 0.0%.

The explanation is structural.

The axis-only conductances see the linear diagonal TT deformation but miss the linear off-diagonal shear. This creates substantial orbital anisotropy. The matched fermionic orbital response cancels that contribution.

Furthermore, at quadratic order the spin trace contracts the polarization dependence through \(EE^T\), identical for these two polarizations. Their prescribed scalar curvature is also identical.

**The crystal fails the bosonic shear test but passes the total shear comparison.** The function docstring claiming catastrophic breaking in both the bosonic and spin-transport sectors is unsupported.

This also weakens the disordered-mesh total shear comparison as independent evidence of emergent isotropy. The rotated-axis comparison is more informative.

## 5. Gate 3 — Active EM and compact links

**Normalization passes.** The imported straight-cover Peierls integral includes the correct sinc factor and periodic image displacement. Only one field component is excited, so

\[
\left\langle\frac Z4F_{\mu\nu}F^{\mu\nu}\right\rangle
=\frac Z4f^2,
\qquad Z=2g''(0).
\]

The pure-gauge endpoint phases implement unitary conjugation correctly. The largest saved gauge error is \(1.2303526253365504\times10^{-14}\).

The exterior VEV is minimized on flat links within the stated search interval. The subsequent measurements hold that VEV fixed.

**The adverse results must remain visible.** Across the 16 saved graph, boundary-condition and cutoff combinations:

| Observable | Negative entries |
|---|---:|
| \(Z_{\rm EM}(0,h=1)\) | 0/16 |
| \(Z_{\rm EM}(v,h=1)\) | 0/16 |
| \(Z_{\rm EM}(v,h=2)\) | 6/16 |
| Mean Haar core cost | 2/16 |
| Mean Haar exterior cost | **15/16** |

Thus positive fundamental-mode stiffness and strong contrast coexist with evidence against uniform exterior link stability in this active action.

The Haar measurement is a legitimate rough-configuration energy-density comparison. Four draws cannot establish a compact-gauge phase, confinement, or thermodynamic stability. The negative exterior costs are nevertheless genuine warning signs.

## 6. Scope and final verdict

The script and JSON correctly preserve the squared-kernel scope and **E06-2 PARKED** status. They establish neither a local first-order disordered Dirac completion nor an independent dynamical derivation of two-mouth Newtonian free fall.

The crystal and NO_R descriptions warrant interpretation corrections. The underlying saved measurements remain usable without rerunning them.

**Exact clearance scope:** Flat Wilson breakdown, algebraic isospectral cancellation, finite-mesh curved squared-kernel response, restricted geometric consistency checks, and finite-field active Voronoi EM diagnostics. Universal Einstein gravity, microscopic completion and compact-link stability remain open.

**PHYSICS SCOPED CLEAR**