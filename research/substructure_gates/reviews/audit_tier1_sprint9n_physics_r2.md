# Sprint 9 Tier-1 — Blind Round-2 physics and mathematics audit

**The principal Round-1 corrections are implemented, but I cannot certify zero remaining mathematical defects.** Two curvature callbacks remain incorrect within their advertised domains, and the retained fixed-point residual does not correspond exactly to the returned mesh.

I independently examined the [revised script](research/substructure_gates/tier1/s9n_edge_closed_p1_and_polar_gravity.py), [saved JSON](research/substructure_gates/results/s9n_edge_closed_p1_and_polar_gravity.json), [Round-1 audit](research/substructure_gates/reviews/audit_tier1_sprint9n_physics.md), and imported geometry, transport and continuum formulas.

The guarded run records exitCode `0`, stderrBytes `0`, wallSeconds `1290.967951456987`. I did not replay it. The sandbox prevented an additional guarded numerical calculation. I checked the saved numerical identities directly.

## 1A — Non-Abelian frame covariance

**Round-1 rotation defect resolved.**

With \(J_{ab}=E_{ab}-E_{ba}\),

\[
[J_{12},J_{23}]=J_{13},
\]

and the implemented connection transformation correctly uses

\[
(\partial_\mu R)R^T
=\alpha_{,\mu}J_{12}
+\beta_{,\mu}(\cos\alpha J_{23}+\sin\alpha J_{13}).
\]

The sampled finite-rotation commutator norm is `0.0015746763404024737`.

| Spectral discrepancy | \(n_{\rm sub}=2\) | \(n_{\rm sub}=4\) |
|---|---:|---:|
| X_P1 | 3.4900345493582563e-06 | 2.0648145326873646e-07 |
| Y_edge | 4.71409655844468e-06 | 2.807575576468935e-07 |
| Y_unclosed | 0.34317859219459024 | 0.34321626869276756 |

The convergence supports fourth-order transport accuracy. The broken control succeeds.

**Remaining defect — line 302.** The rotated geometry returns an identically zero scalar-curvature callback. Local frame rotation preserves scalar curvature. For the actual TT+ preparation at \(x_0=1.5\),

\[
R_{\rm rotated}=R_{\rm original}=-\frac{\pi^2}{7200}\ne0.
\]

The callback is discarded at line 648, so this does not invalidate the measured covariance results.

## 1B — Periodic warp and positivity

**Requested Round-1 correction resolved.**

The diagonal curvature formula at lines 218–229 is correct. For transverse logarithmic scale factors \(a_i\), it gives

\[
R=e^{-2a_0}\left[
-2\sum_i a_i''+2a_0'\sum_i a_i'
-\sum_i(a_i')^2-\left(\sum_i a_i'\right)^2
\right].
\]

The periodic warp correctly reduces to \(R=-8A''-20(A')^2\).

All eleven sampled Euclidean backgrounds pass. The lowest complementary, generalized and twisted edge eigenvalues are respectively `0.9180476954156099`, `0.6559773329326616` and `1.3778058554758301`.

**Additional mathematical defect — lines 138–177.** The general TT curvature callback assumes \(\operatorname{tr}(E^2)=2\), although its advertised domain permits other ranks. The general expression is

\[
R=-\frac14\operatorname{tr}(E^2)\epsilon^2q^2\sin^2(q\cdot x).
\]

For example, \(E=\operatorname{diag}(0,1,-1,1,-1)\) satisfies the stipulated conditions but produces twice the implemented curvature. All measured TT channels have rank two and escape this error.

Gate 1C retains the valid finite-discretization cancellation interpretation from Round 1.

## 2A — Matched finite-torus refinement

**Resolved within the stated ladder.**

The transverse multiplicities, longitudinal twist weights, coincident divided differences and channel-specific factors are correct:

\[
T_{ij}=\frac12\sum_k W_k h_k(k_i^2+k_j^2).
\]

I checked all 48 saved twist/mesh/regulator target sets for consistency, including the original-twist comparisons with S8N. The maximum relative discrepancy is `4.565610818917874e-13`.

At \(a=1.4,m=0.8\), the switched-twist matched edge results are

| N | q1 TT+ | q1 TT_34 | q1 TT_23 | q2 TT+ |
|---:|---:|---:|---:|---:|
| 144 | 0.7751714755452592 | 0.7702646803035299 | 0.7712093490102311 | -0.026990946384255338 |
| 240 | 0.837445961948852 | 0.8426505638281164 | 0.8366736418561004 | 0.18425938484073018 |
| 320 | 0.8437764062872384 | 0.8572492959367348 | 0.8488666966116534 | 0.2709168380370721 |

The switched q2 sign recovery survives matched normalization for all three regulator preparations.

The S8N numerical cross-check covers the original ensemble. The switched extension follows from the mode-sum algebra. Extra polarizations cover q1 on the three s0 meshes. Continuum convergence remains open.

## 2B — Incremental centroid response

**Physical interpretation corrected. Residual reporting requires correction.**

The revised description accurately identifies the prescribed projected incremental fixed point. I verified all 36 saved Hessians, including their inversions, gamma ratios, consistency errors and negative determinants.

| Mesh | Incremental edge \(\gamma_5\) | Saved maximum Newtonian residual |
|---|---:|---:|
| N144_s0 | 0.4191216513462535 | 8.668660331318466e-14 |
| N240_s0 | 0.4203649523405369 | 3.703403813202686e-13 |

**Remaining defect — lines 1142–1181.** The iteration evaluates \(r(x_n)\), updates \(x_{n+1}=x_n+0.70r(x_n)\), then returns the updated mesh with the preceding residual. Consequently, the saved maximum is the maximum final **pre-update** residual across preparations. It does not certify the returned configurations’ residuals.

The N240 value also exceeds the iteration's `1e-13` stopping threshold. Recompute the residual on the returned mesh and distinguish convergence from iteration exhaustion. The discrepancy provides no evidence of a significant change in the measured gamma values.

## 3A — Square obstructions

**Resolved.**

The unique-path floor `0.007924629582909735` follows from the lifted bivector coefficients and Fourier orthogonality under continuous uniform twist averaging. The revised scope correctly allows interference at individual fixed twists.

The normal-square obstruction remains conditional on the simple scalar spectrum and specified operator class.

## 3B — Polar-Slice temporal response

**Resolved within the revised scope.**

The temporal `T_tor_23` target is `0.00014528291223352014`. The separate spatial `T_tor_12` target is `0.0001553152323703798`. Both match their respective momentum and boundary ensembles.

| Construction | TT+/Ttor | TT×/Ttor | ×/+ |
|---|---:|---:|---:|
| Polar P | 0.1541894144457726 | 0.3410917268388006 | 2.212160465521194 |
| Frozen Wilson | 0.15290260769585845 | 0.4138293793879556 | 2.7064900044812292 |
| Identity P | 0.015358722806794465 | 0.2840777427753257 | 18.496182680610268 |
| Separate Euclidean P1 edge | 1.4271660545690004 | 1.4271804764473361 | 1.000010105256 |

The constant-perturbation factor of two and \(\sin(2q\tau)\) coefficient are corrected. The three-harmonic relative discrepancy `7.095093298171928e-06` is appropriately qualified as a check of the same finite-difference truncation.

The temporal polarization splitting remains a substantive negative result for this preparation.

## Final assessment

The revised results support continued investigation of the edge-closed scalar construction. The remaining curvature errors do not enter the saved spectra, and the residual defect concerns the mathematical certification of the returned configuration. Nevertheless, the requested zero-defect standard is unmet.

The necessary corrections are limited to preserving curvature under frame rotation, generalizing or restricting the TT curvature callback, and evaluating the incremental residual on the returned mesh.

Reviewed against HEAD `6411a44fbe5957b24785d58858406a30b1fcb431`. The Sprint 9 artifacts are untracked. No files changed or commits created.

**PHYSICS BLOCKED**