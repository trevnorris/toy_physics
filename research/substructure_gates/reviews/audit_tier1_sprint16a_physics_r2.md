# Round 2 independent physics audit — Sprint 16A

**The principal Round 1 numerical defects have been repaired. Two mathematical qualifications still require revision before clearing the complete artifact.** Neither remaining issue overturns the reported sharp-film diagnostic or the qualitative transmission shortfall.

I reviewed the [revised script](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py), [regenerated JSON](research/substructure_gates/tier1/results/s16a_pair_mobile_film_and_budget_screen.json), and [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint16a_physics.md) read-only. I reconstructed the relevant identities and independently checked the saved curvature, scaling and shortfall arithmetic. No numerical jobs or harness checks were run.

## 1. Gate 3C — Boundary correction clears, precision qualification remains

Both routines correctly implement

\[
\Delta V_{\mathrm{opp}}=t+(K+\nu-t)=K+\nu=1.25.
\]

The rank-one resolvent identity is correct. The double-resolvent identity is also correct, including its sign and factor of two. Writing \(G_{ab}\) for the four resolvents and \(L\) for the left boundary perturbation, the relevant difference is

\[
(G_{00}-G_{01})LG_{10}
+G_{01}L(G_{10}-G_{11}).
\]

This agrees with [lines 1306–1310](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py#L1306).

**Remaining issue — the numerical claim of exact \(u^2\) scaling is too strong.**

The [Gate 4 results](research/substructure_gates/tier1/results/s16a_pair_mobile_film_and_budget_screen.json#L1569) establish the following.

| Quantity | Value |
|---|---:|
| Exact expected ratio | 2.4693877551020407 |
| Wilson-barrier ratio at \(D=9\) | 2.4694058022562793 |
| Wilson-barrier ratio at \(D=10\) | 2.4698724341769234 |
| Maximum relative discrepancy | 0.00019627499726659892 |

The analytical scaling is exact. The numerical implementation reproduces it within approximately \(0.01963\%\). Spectral reconstruction still permits cancellation in small propagator elements.

The revised differences are positive throughout the tested range. All eight combined shortfall factors reproduce correctly from the saved channel differences.

**Required correction:** distinguish exact analytical homogeneity from measured numerical accuracy in the docstrings and JSON scope notes. Alternatively, evaluate the coefficient once with the amplitude factored out and multiply by \(u^2\).

## 2. Gate 1D — Original counterexample clears, unrestricted Gaussian claim remains incomplete

The revised iteration correctly evaluates electric energy and magnetic factors before updating the stiffnesses. The unconverged fallback and minimum with the flat-rotor energy are valid.

The [weak-stiffness control](research/substructure_gates/tier1/results/s16a_pair_mobile_film_and_budget_screen.json#L1555) records \(E_{\rm var}=0.0\), two iterations and convergence. The Round 1 perturbative bound gives

\[
E_0\geq-6.045740965198428\times10^{-9},
\]

so the original counterexample is resolved.

**Remaining issue — zero local stiffness does not generally imply a flat plaquette marginal.**

At [lines 247–278](research/substructure_gates/tier1/s16a_pair_mobile_film_and_budget_screen.py#L247), the code identifies inactive plaquettes using local stiffness masks. However, the Gaussian null space belongs to the complete coupled curl operator.

For example, with \(s=(0,1,0)\), the exterior tangential plaquettes have zero local stiffness. The lattice cube identity expresses their curls through the interior tangential and intervening mixed curls. Those exterior plaquettes can therefore have finite variance and nonzero cosine expectation in the same Gaussian trial state.

Setting their magnetic contribution to zero is harmless when their physical coefficient vanishes. Omitting a positive cosine expectation at positive coupling is conservative. The assertion that every such marginal is physically flat remains incorrect.

There is also a distinct cutoff issue. For \(s=(1,0,10^{-14})\), the initial second mixed stiffness is \(3.9\times10^{-15}\), above the activity threshold. Its longitudinal matrix has a positive eigenvalue below the \(10^{-14}\) spectral cutoff. The code discards that mode while retaining finite transverse contributions to the same mixed plaquette's variance. Consequently, the unrestricted same-Gaussian expectation claim is not established.

I do not find evidence that these issues invalidate the reported converged sharp-film numbers.

**Required correction:** distinguish omitted magnetic contributions from genuinely flat marginals, and handle discarded positive modes consistently or restrict the variational claim to profiles with adequately resolved physical modes.

The qualification concerning subtraction of two upper bounds is now correct.

## 3. Remaining Round 1 items

| Item | Assessment |
|---|---|
| Gate 3C independent-hole approximation | **Clear.** Coincidence, omitted \(-9/16\) binding, contact omission, assumed face scaling and bulk nonadditivity are explicitly qualified. |
| Gate 3B precision | **Clear.** The embedded-column differences near the float64 noise floor are identified as unresolved. |
| Gate 2 softening | **Clear.** The sampled swap, pair-flip, broken-bond, gauge and Wilson contributions support the revised description. The unsupported roughening claim is removed. |
| Gate 2 chirality | **Clear.** At \(D=8\), the projected chirality eigenvalues are \(-0.9999999999999996\) and \(0.9999999999999993\). The negative-chirality mode peaks at layer 9 and the positive at layer 2, each with approximately \(99.8294\%\) weight in its corresponding half. These are chiral combinations within the split near-zero subspace. |
| Literal upper bounds | **Clear.** All four revised docstring bounds round outward correctly. |
| Previously cleared sectors | No new contradiction identified within the Round 2 scope. |

## Verdict

The regenerated results support the revised restricted physical screen. The remaining corrections concern the generality of the SCHA variational justification and the precision attributed to the two-hole calculation.

**VERDICT: REVISE — Gate 3C boundary and resolvent algebra, the original SCHA counterexample, approximation qualifications, Gate 3B precision, Gate 2 measurements and literal bounds are scoped clear. Correct the unrestricted SCHA zero-mode claim and distinguish exact analytical \(u^2\) scaling from the measured numerical accuracy before clearing the complete artifact.**