VERDICT: SCOPED CLEAR

**Scope.** Blind, physics-only Round 2 audit of the three specified files. I independently checked the saved numerical identities, corrected oscillator energies, wall tensions, stiffness determinants, spectral ceiling and cone ratios. I did not rerun the numerical engine. No files were modified.

## Round 1 disposition

| Finding | Disposition | Assessment |
|---|---|---|
| Major #1 — SCHA energy normalization | **Resolved** | Correct kinetic contribution, variational inequality satisfied for all seven oscillators, corrected coupling selection reproduced. |
| Minor #2 — Elasticity scope | **Resolved with reporting caveat** | Correct reference, gauge law, equilibrium multiplier and tested compression ray. |
| Minor #3 — Benchmark coverage | **Resolved** | Correct \(D=7,8,9\), \(y\)-Bloch, \(h_*\) reference sweep and \(h=1\) uniform-curvature convergence qualifications. |
| Minor #4 — Stepped cones | **Resolved** | Gap-subtracted dispersion and flat-strip shear equivalence explicitly identified. |

## Gate 3 — Independent numerical verification

The corrected expression at source lines 265–290 is physically consistent:

\[
E_{\rm SCHA}=\frac{\omega}{4}+\beta_{\rm neu}(1-c),
\qquad
T_{\rm wall}=T_{\rm bare}+3\lambda_{\rm cal}E_{\rm neu}.
\]

All seven saved oscillator solutions satisfy the self-consistency equations and \(E_{\rm SCHA}>E_{\rm exact}\).

| \((a_{\rm neu},\beta_{\rm neu})\) | \(E_{\rm SCHA}-E_{\rm exact}\) | Matched SCHA tension | Hybrid tension | Budget |
|---|---:|---:|---:|---|
| (0.45, 1.6) | 0.00008870 | −0.296185 | −0.296487 | Negative |
| (0.50, 1.6) | 0.00010483 | −0.237928 | −0.238284 | Negative |
| (1, 0.8) | 0.00086722 | −0.273240 | −0.276188 | Negative |
| (1, 1.6) | 0.00033392 | +0.225450 | +0.224315 | **Pass** |
| (1.4, 1.6) | 0.00067062 | +0.509003 | +0.506724 | **Pass** |
| (2, 1.6) | 0.00173445 | +0.859415 | +0.853519 | Overshoot |
| (4, 1.6) | 0.01477077 | +1.711168 | +1.660959 | Overshoot |

All six corrected R1 table entries agree to the quoted precision. Both treatments give identical budget classifications.

The independently recovered admissible corridor is

\[
\boxed{0.41359183382990994<e_{\rm plaq}
\leq0.6306996105400208}.
\]

The regenerated Gate 3 PASS is supported.

## Remaining findings

### Minor — Gate 2 header overstates numerical details

[Source lines 31–38](research/substructure_gates/tier1/s20a_half_density_elasticity_and_loop_conversion.py#L31) and [JSON lines 407–490](research/substructure_gates/tier1/results/s20a_half_density_elasticity_and_loop_conversion.json#L407).

- The quoted eigenvalue ranges describe \(h=1\). The equilibrium minima are \(1.0502862789607232\) and \(1.050736739140439\) for the full and projected Hessians, respectively.
- The asserted gauge elasticity \(+2.50\) lacks support in the saved half-density decomposition. The largest saved gauge Hessian eigenvalue at \(h=1\) is \(2.4327228159348158\). The qualitative gauge-dominated stiffness conclusion survives.
- Fixed \(m_0\) has negative uniform curvature and an indefinite Hessian. Calling the entire Hessian concave is overly broad.

The determinant-ratio checks independently reproduce \(K_{\rm relax}=0.2654802469749514\) at \(h=1\) and \(0.26623955392740983\) at equilibrium, corresponding to \(1271.6\times\) and \(1275.2\times\) Relay. The equilibrium spectral fraction \(0.0007846128902875276\) is correct under the stated susceptibility assumptions.

### Minor — Gate 3 summary and assertion coverage

[Source lines 790–807 and 891](research/substructure_gates/tier1/s20a_half_density_elasticity_and_loop_conversion.py#L790).

The detailed JSON correctly distinguishes matched SCHA from hybrid exact-boundary/SCHA-bulk results. The top-level verdict abbreviates the latter as `EXACT_ED`, which can imply an entirely exact tension calculation.

The PASS predicate checks both single-link treatments, but only selected matched-SCHA exclusions. It also checks single-link accuracy below \(10^{-3}\), without enforcing the broader \(0.02\) accuracy statement in its comment. The saved data satisfy all these additional claims independently.

## Final assessment

**No remaining major physics, normalization, sign or factor error identified.** The corrected neutral-oscillator result, scoped elasticity obstruction and same-graph stepped-cone mismatch are supported. All four MUST-FAIL controls remain physically consistent within their stated preparations.

The remaining qualifications concern numerical reporting and regression coverage. They do not reverse any saved gate outcome.