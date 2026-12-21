# S7A-red — Independent adversarial physics audit

**The reduced-link construction and native-determinant sampling are physically coherent. The core simulations are unequivocally unequilibrated.** I found a mathematical correction to the advertised entropy-bound confidence and several scope qualifications.

Reviewed the [script](research/substructure_gates/tier1/s7a_reduced_link_disordered_core.py) and [saved JSON](research/substructure_gates/results/s7a_reduced_link_disordered_core.json), including the imported operator assembly and jackknife implementation. Both S7A artifacts are uncommitted at HEAD `c0bd8abcf`. This was a source-and-results audit without rerunning the completed simulation.

## 1. Reduced gauge transport — PASS WITH QUALIFICATION

[Script lines 167–440, 747–805]

- Descending-conductance Kruskal selection and subsequent strongest-face inclusion are correct.
- The signed path reconstruction on lifted vertices \((i,\mathbf w)\) correctly preserves endpoints and winding. Consequently, \(P D_b=D_f\) and \(P W_b=W_f\) follow algebraically.
- Fundamental cycles have the correct orientation. Filtering by zero winding and constructing zero-winding triangles correctly annihilate both gradients and twists.
- Across all 12 transport preparations, the largest reported gauge and twist covariance errors are respectively `2.220446049250313e-16` and `1.7763568394002505e-15`.

**The Voronoi matter stencil is preserved.** The [backend assembly](research/substructure_gates/utils/probe58_optics_engine.py#L947) retains every face, conductance, flux vector, cell volume and Wilson coefficient. Restricting the accessible face phases does change the physical gauge–matter coupling and induces correlations between transports. This is a genuine reduced gauge model.

**Qualification:** Lines 276–278 truncate the covering graph at \(|w_\mu|\leq2\). The assertion that shortest paths never require larger excursions lacks a general proof for a sparse backbone. Likewise, deterministic tie-breaking does not establish mathematical uniqueness. Neither issue compromises the demonstrated covariance identities.

## 2. Entropy ceiling and projected curvature

### Medium finding — Incorrect literal \(e^{-50}\) confidence

[Script lines 443–454, 832–850]

For normalized Haar measure, write \(Z=\mathbb E_H e^{-S}\) and \(F=-\log Z\). Markov gives, for a **single** Haar draw,

\[
\Pr(F>S_i+50)\leq e^{-50}.
\]

The script selects the minimum action among \(k\) draws. Consequently,

\[
\Pr(F>\min_i S_i+50)\leq k e^{-50}.
\]

The correct per-row ceiling at the advertised confidence is therefore

\[
F_{\rm ceil}=\min_i S_i+50+\log k.
\]

Here \(k=4\) for N144 and \(k=2\) for N288. This is a small numerical correction, but a genuine confidence-level error.

The subsequent relative-entropy argument is otherwise sound. At the core, convexity of the ideal SmoothK0 kernel and normalized spin partial trace give \(S\geq0\), hence \(D_{\rm KL}=F-\langle S\rangle\leq F\). Independent fundamental chord angles under Haar measure give the stated \(I_0(t)^r\) generating function. The scaled-Bessel optimization is appropriate.

Two qualifications matter:

- The full N144 cycle rank is **5,150**, as correctly computed in the JSON. The introductory `5,145` subtracts another five twist directions.
- The entropy ceiling applies to the complete independent fundamental-cycle average. Gate 3 measures a contractible subset and potentially dependent triangles. Their averages cannot be directly compared with that ceiling.

### Projected saddle — PASS as a numerical directional test

[Script lines 482–538]

The QR projection correctly removes the gradient and five twist subspaces, assuming their expected full rank. Both N144 meshes, at \(z=10\) and FULL, give:

| Preparation | Negative directions |
|---|---:|
| Core | 0/24 |
| Exterior | 24/24 |

The exterior instability survives reduction convincingly. The core results establish positive sampled directional curvatures only. The single central-difference step \(\epsilon=0.02\) does not establish an exact Hessian or positive definiteness.

The interleaved `zherk` spin average is algebraically correct. The saved full-matmul comparison gives `5.3290705182007514e-14`.

## 3. Native-determinant MC

### Target weight and proposals — PASS

[Script lines 541–650]

The proposal probabilities, subset sizes and widths depend exclusively on fixed geometry and preparation parameters. Uniform additive increments and uniformly selected subsets are symmetric on the compact torus. The independent holonomy move is likewise symmetric.

All acceptance decisions use exactly

\[
S=1500\,n\,g_U
\]

with zero additive Wilson gauge action. The Wilson term intrinsic to the matter operator remains present.

**Low finding:** Each individual Metropolis kernel satisfies detailed balance. Their deterministic sequential composition every fifth step preserves the target distribution, although strict reversibility of the composite kernel is not established. The docstring overstates this property.

### Equilibration — CORE FAILS DECISIVELY

The following are the saved second-half contractible-triangle means and final binary-twist minima.

| Preparation | Steps cold/Haar | Triangle cosine cold/Haar | Final \(\lambda_{\min}^{32}\) cold/Haar |
|---|---:|---:|---:|
| z10 exterior | 120/120 | −0.0013 / +0.0239 | 3.7653 / 3.8069 |
| z10 core | 260/260 | 0.9540 / 0.0009 | 0.4954 / 3.8061 |
| z14 core | 220/220 | 0.9460 / 0.0061 | 0.4953 / 3.9259 |
| FULL core | 260/200 | 0.8791 / 0.0021 | 0.5162 / 4.4328 |

Values rounded for comparison. The actual run lengths differ across preparations.

The exterior starts agree well with a disordered finite-volume regime. Every core pair retains overwhelming preparation dependence. The cold core triangle means decline between retained halves in all three cases, while the action rises.

**The decisive control is FULL.** Its cold chain also records inversion on every saved configuration and the final configuration, despite its designation as `must_fail`. Thus cold-start inversion persistence cannot distinguish successful reduced-link ordering from slow relaxation.

Five-block jackknife errors cannot supply equilibrium uncertainties for these drifting chains. High Haar acceptance does not establish mixing.

The `scope_boundary` honestly describes finite-run diagnostics, and the JSON exposes the disagreement through separate preparations, half-chain means, final values and acceptance rates. It makes no affirmative equilibrium-core-order claim. I would explicitly state the failed core equilibration in that boundary.

Finally, the 32 binary twists constitute a restricted diagnostic. The reported negative-mode count correctly tests the scalar Wilson real-part threshold at the minimizing sampled twist. It establishes neither a continuous-twist minimum nor a chiral index.

## Final assessment

The saved evidence supports exact gauge-covariant reduction, preservation of the Voronoi matter stencil, persistent exterior instability, and strongly preparation-dependent core behavior. It leaves equilibrium core inversion and the physical success of gauge-entropy reduction unresolved. The literal entropy confidence requires the correction above.

**PHYSICS SCOPED CLEAR — Reduced-link covariance, native-determinant target, numerical directional-curvature tests and finite-run preparation-dependent MC diagnostics only. Excludes the uncorrected \(e^{-50}\) confidence claim, equilibrium core ordering, equilibrium inversion and topological conclusions.**