# Round 2 — Adversarial physics audit

**All three requested substantive corrections are implemented correctly.** I found no remaining material error in the entropy calculation, Metropolis target or finite-run conclusions. Several scope qualifications remain.

Reviewed the [revised script](research/substructure_gates/tier1/s7a_reduced_link_disordered_core.py), [fresh JSON](research/substructure_gates/results/s7a_reduced_link_disordered_core.json) and [Round 1 audit](research/substructure_gates/reviews/audit_tier1_sprint7a_physics.md) at workspace HEAD `c0bd8abcf`. This was an independent source-and-results audit without replaying the completed simulation.

## 1. Union-bound correction — PASS

[Script lines 834–853, 879–880]

For normalized Haar measure, \(Z=\mathbb E_H[e^{-S}]\) and \(F=-\log Z\). Markov’s inequality and the union bound give

\[
\Pr(F>\min_i S_i+50+\log k)
\leq k e^{-(50+\log k)}=e^{-50}.
\]

The implementation correctly uses \(k=4\) for N144 and \(k=2\) for N288, then divides the extensive ceiling by \(1500n\) for JSON reporting.

I independently evaluated the Bessel-function entropy optimization for all ten rows.

| Mesh | Basis | \(f_{\rm ceil}\) | Cosine ceiling |
|---|---:|---:|---:|
| Vision N144 | 10 | 0.002385744 | 0.825560 |
| | 14 | 0.002285086 | 0.697302 |
| | 20 | 0.002114232 | 0.566077 |
| | FULL | 0.001835962 | 0.274799 |
| HAA N144 | 10 | 0.002316915 | 0.817421 |
| | 14 | 0.002179109 | 0.683779 |
| | 20 | 0.002052216 | 0.558538 |
| | FULL | 0.001773180 | 0.271892 |
| HAA N288 | 10 | 0.002231859 | 0.807158 |
| | FULL | 0.001707157 | 0.265510 |

Values rounded for display. Maximum absolute cosine-bound discrepancy was `2.7200464103316335e-15`.

Both N288 free-energy ceilings independently reconstruct exactly from the stored mean and standard error, since two draws imply \(g_{\min}=\bar g-\mathrm{SE}\). All eight N144 ceilings are consistent with their reported moments, although the omitted individual draws prevent independent reconstruction of their minima.

The confidence guarantee is **per row**. The entropy bound applies to the complete independent fundamental-cycle average. It cannot directly constrain the reported contractible subsets or dependent triangle averages.

## 2. Metropolis correctness and equilibration — PASS

[Script lines 554–559, 585–638, 937–949]

The revised detailed-balance wording is correct. Each symmetric Metropolis move preserves the native Gibbs weight \(e^{-1500ng_U}\). Their periodic sequential composition preserves that distribution without requiring composite reversibility. The additive Wilson gauge action remains zero.

The JSON explicitly acknowledges failed core equilibration, including FULL.

| Core pair | Steps cold/Haar | Second-half triangle cosine cold/Haar | Final 32-twist minimum cold/Haar |
|---|---:|---:|---:|
| z10 | 260/260 | 0.9540 / 0.0009 | 0.4954 / 3.8061 |
| z14 | 220/220 | 0.9460 / 0.0061 | 0.4953 / 3.9259 |
| FULL | 260/200 | 0.8791 / 0.0021 | 0.5162 / 4.4328 |

Every cold core chain crosses the inversion threshold on all four saved configurations and its final configuration. Every Haar core chain fails it on all five.

**FULL remains decisive.** Cold-start inversion persistence has no discriminatory power here. Five-block jackknife errors cannot establish equilibrium uncertainties for these drifting chains.

## 3. Cycle-rank correction — PASS

[Script lines 9–10, 335–336]

\[
5293-144+1=5150,\qquad 5150-5=5145.
\]

The introductory comment is corrected. All ten Gate 2 JSON ranks agree with \(n_{\rm basis}-n+1\). The entropy calculation correctly uses the full rank.

## 4. Remaining qualifications

- **Minor scope inaccuracies.** The JSON says “over 260 steps” despite the differing chain lengths above. Gate 3 MC runs exclusively on N144. The script introduction also describes a zero cold start, whereas the implementation uses AP5 links with uniform perturbations of amplitude \(0.04\).
- **Shortest-path qualification remains.** The covering-graph truncation at \(|w_\mu|\leq2\) and deterministic tie-breaking establish neither unrestricted shortest-path optimality nor uniqueness. Gauge and twist covariance remain valid.
- **Numerical curvature remains directional.** The single \(\epsilon=0.02\) central difference supports the observed 24/24 negative exterior directions and 0/24 negative core directions. The description “exact 2nd derivative” overstates the calculation.
- **Entropy proof qualification.** Convexity establishes core action nonnegativity for the ideal SmoothK0 kernel. The numerical floor at \(10^{-14}\) breaks global convexity of the clipped function. No evidence indicates a material effect here, but the JSON supplies no spectral-floor diagnostic for a rigorous floating-point certification.
- **Physical scope remains limited.** Binary-twist minima establish threshold diagnostics only. Equilibrium inversion, continuous-twist minima, chiral topology and thermodynamic behavior remain unresolved.

**PHYSICS SCOPED CLEAR — Reduced-link gauge and twist covariance, union-bound-corrected per-row \(e^{-50}\) entropy ceilings under the ideal SmoothK0 assumptions, native-determinant Metropolis target, numerical directional-curvature tests and finite-run preparation-dependent MC diagnostics only. Excludes equilibrium ordering or inversion, unrestricted shortest-path optimality, exact Hessian certification and topological or thermodynamic conclusions.**