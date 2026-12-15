# Probe 51 R2 audit — Stage E06-1 (`probe51_v2`)

**Overall assessment — UNRESOLVED.** The saved `RUN_VALID=True` is exactly reproducible. The revised implementation genuinely repairs several important R1 defects, including the failed finest-grid Newton solve. However, the evidence validator remains vulnerable to false acceptance, the B07 observable remains physically misidentified, and the sixth must-fail control still converts numerical failure into physical evidence.

## 1. Scope and provenance

| Reference | Inspected artifact |
|---|---|
| P | [Python implementation](research/substructure_gates/utils/probe_3d_stage3_e06_1_live_5d_slab_compact_body.py), 4,188 lines |
| J | [Results JSON](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json) |
| O | [Saved stdout](research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_stdout.txt) |
| R1 | [Previous audit](research/substructure_gates/reviews/audit_probe51_r1.md) |
| C | [Committed Stage-C v4d results](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) |
| A | [Master action](research/substructure_gates/mathematica/suiteA0_master_action_and_coupled_pdes.wl) |
| B | [Warped Arch2 calculations](research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl) |

Repository HEAD is `62aab6403`. The Stage-C reference matches commit `34084ab5a`. The four Probe 51 and R1 artifacts are untracked.

I independently reconstructed the digests, executed the actual validator, matrix and formatter definitions extracted from the source AST, and performed adversarial in-memory mutations.

The approval request for additional guarded numerical sensitivity experiments failed before launch. I respected the repository’s execution guard. Consequently, independent solver reproduction, runtime warning cleanliness and numerical Jacobian-vector verification remain unverified.

No repository files were modified or committed.

## 2. Critical findings

### C-R2-1 — The evidence validator fails open

**P:3455–3676, 3679–3926, 3937–4116**

The validator explicitly promises rejection of any missing key, stale summary or nonfinite value. Its implementation falls substantially short.

I deleted each non-runtime dictionary entry individually from P51A and P51B, restoring the original payload between experiments and reconstructing the verdict and digest.

| Outcome | Mutations |
|---|---:|
| Rejected as invalid evidence | 331 |
| Accepted, normal stdout and `RUN_VALID=True` | 946 |
| Accepted, malformed stdout and `RUN_VALID=True` | 69 |
| Matrix raised `KeyError` | 63 |
| Validator raised `AttributeError` | 2 |
| **Total** | **1,411** |

Some deleted entries are genuinely auxiliary. The following targeted experiments establish consequential failures independently of that distinction.

| In-memory mutation | Reconstructed `RUN_VALID` |
|---|---|
| Finest-grid convergence false, residual \(10^5\) | False |
| Finest-grid gamma changed to 5 | False |
| Remove Stage-C cross-check | False |
| Strong neutral raw residual 5 and xi 10 | False |
| Regulator gamma summary difference 1 | False |
| Finest-grid residual changed to \(-10^6\) | **True** |
| Nominal 48² grid relabelled 24², coupling changed | **True** |
| Actual neutral 32² weak gamma changed to 5 | **True** |
| T4 symbolic principal-symbol flag false, equation discrepancy 7 | **True** |
| Arch2 physical \(I_{\rm tot}=0\) | **True** |
| Charged job changed to `use_em=False`, `alp_f=0`, `b_bi=-1` | **True** |
| Regulator comparison assigned identical regulator strengths | **True** |
| Charged weak \(E/b=2\) | **True** |
| Strong charged \(Q_{\rm tot}=I_\gamma=0\), positive flux samples | **True** |
| Bessel benchmark value replaced with 42 | **True** |
| Delete all beta-tail samples | **True** |
| Delete the 300–500 crossover window | **True**, malformed stdout |
| Strong control marked converged with zero residual and missing EM data | **True** |

The 32² convergence record is duplicated at P:3402. Integrity validation examines one copy, while G1 reads the other.

The formatter trusts cached P51C and `run_valid` fields. It can print an affirmative result after mutations that the actual validator rejects. A stale digest provides no protection unless independently checked.

**Required correction:** Validate the complete typed schema, parameter identities, numerical ranges, raw-to-summary relationships, cross-record equality and control evidence. Reconstruct the matrix before reporting. Malformed evidence must have a distinct failure outcome.

### C-R2-2 — B07 gravitational healing remains unmeasured

**P:1597–1604, 2468–2485, 2978–3004. A:790–811. B:1527–1530, 1593, 1705–1709.**

Stage-C derives

\[
J_{\rm B07}=e^{4\bar A}\Delta W',
\qquad
J_{\rm B07}'=-3\kappa_5e^{4\bar A}p_{\rm shift}
\]

under a specific translationally invariant, two-warp magnetic truncation.

Probe 51 integrates selected electromagnetic stresses in spatially varying geometries. It never establishes the corresponding gravitational flux equation with radial derivatives, angular dependence, additional matter stresses and off-diagonal metric components.

There is also a **new magnetic sign error**. At the equator, the dipole field points along \(\theta\). Maxwell stress gives

\[
T^\theta{}_\theta-T^r{}_r
=-W_\gamma e^{-4A}
\left(\frac{\partial_r\psi_M}{r}\right)^2.
\]

P:2469 assigns the opposite sign. Multiplying that equatorial value by \(4\pi r^2\) also fails to perform the angular integral of a dipole stress.

Finally, the saved charged fluxes violate their own stated relationship.

| Preparation | \(\Phi(80)/(4\pi80^2J(80))\) |
|---|---:|
| Charged \(c=0.02\) | 0.6987940768860543 |
| Charged \(c=0.12\) | 0.7056755762297846 |
| Lower-ceiling control \(c=0.02\) | 0.15044772099346007 |

The defined ratio must equal one. Independently splining the two quantities at P:2989–2990 introduces substantial discrepancies.

**Disposition:** Withdraw G4 healing certification. The measured electromagnetic stress-decay exponents remain useful within their own scope.

### C-R2-3 — G6 still rewards solver failure

**P:2834–2916, 3232–3243, 3611–3619, 3873–3882. J:1599–1605.**

The supposedly supercritical BI control stores:

```json
{
  "converged": false,
  "newton_iters": 14,
  "max_res": 0.05951220292788155,
  "failure_reason": "Reached max Newton iterations",
  "em": null
}
```

There is no measured strong-control BI ceiling violation.

The control simultaneously changes \(b_{\rm BI}\) from 0.50 to 0.04 and resolution from 32² to 24². Newton exhaustion, inadequate continuation, mesh sensitivity and genuine physical obstruction remain indistinguishable.

I also replaced the failed step with an empty dictionary. The matrix still awarded `KILLED_AS_EXPECTED` and retained `RUN_VALID=True`.

A successful static nonlinear solve establishes neither dynamical stability nor the absence of unstable modes. The remaining G6 stability designation is unsupported.

## 3. High and medium scientific findings

### H-R2-1 — The variational regulator changes infinite-volume photon localization

**P:452–550, 2830–2832, 2974–2977.**

The revised BI regulator is consistently included in the stress, scalar variation and gauge equation. The action-level repair is genuine.

However,

\[
Z_{\rm EM}=Z_4+\epsilon_{\rm reg}
\]

approaches a positive constant at infinity. Since \(F\to1\), the regulated photon normalization satisfies

\[
\int_{-\infty}^{\infty}
(Z_4+\epsilon_{\rm reg})F^{-1/3}\,dw=\infty
\]

for either positive regulator value.

The Coulomb diagnostic instead uses the finite unregulated \(I_\gamma\).

The saved comparison supports finite-radius sensitivity of gamma and Coulomb amplitude. It cannot certify an exact normalizable photon zero mode for the regulated infinite-domain action.

Moreover, strong-field maximum \(E/b\) changes from `0.2746738470211803` to `0.25742981524332226`. G6 ignores this sensitivity despite using the BI ceiling as a physical discriminator.

### H-R2-2 — Nonlinear convergence is improved but incomplete

**P:243–272, 2742–2875, 2925–2950. J:903–1064.**

The previous failed 48² solve has genuinely been replaced.

| Neutral preparation | 24² | 32² | 48² |
|---|---:|---:|---:|
| \(c=0.005\), Newton residual | 6.290633965602859e-12 | 6.7579027027662774e-12 | 6.9277577857762645e-12 |
| \(c=0.005\), \(\gamma(80)\) | 0.9349301215206671 | 0.9675442925503273 | 0.9808280514757381 |
| \(c=0.20\), \(\gamma(80)\) | — | 0.9680768642288842 | 0.9808532960782741 |

The stride-seven coloring covers the declared stencil support. The sixth-order even extrapolation weights and corrected outer second-derivative construction are consistent. The Jacobian discards coefficients below \(10^{-15}\), qualifying the claim of exactness.

The strong \(c=0.20\) refinement reduces xi and raw Einstein residuals by `4.1059478249179415` and `4.287760519667392`, respectively. These are encouraging results.

Outstanding problems include:

- The original outer-radius gamma overshoot was excluded by changing the reported radii. Its cause remains unidentified.
- No charged-grid refinement establishes convergence of the six-gate charged candidate.
- At \(c=0.28\), the 32² raw Einstein residual remains `0.0339192713928575`.
- The disturbed-slab energy at \(c=0.20\) changes sign between grids, from `-2.6370385100860507` to `1.5593566660752016`.

The last observation materially weakens the mass-normalization interpretation. The matter-only denominator is now correctly labelled, but a converged total gravitational mass remains open.

### H-R2-3 — Linear gravity and Garriga–Tanaka scope

**P:684–778, 800–872, 1936–2313.**

The contracted Bianchi identity gives

\[
\sigma_0'J_\sigma+p_w'+4A'p_w+A'\rho=0.
\]

Both proposed closures have the correct signs when \(\sigma_0\) denotes the canonical scalar. The Arch2 implementation correctly constructs the canonical derivative through \(\sqrt K\,\sigma'\).

The half-domain tensor normalization, exterior Robin contribution, Gaussian pole subtraction and Fourier restoration agree with

\[
G_4=\frac{3\kappa_5}{8\pi I_{\rm tot}}
\]

in the script's source units. The Stage-C Arch2 overall action factor `1.0391768840347302` still requires explicit physical-source normalization bookkeeping.

The corrected Fourier logarithms and thin-brane Bessel coefficients are consistent. Their universality for a finite-thickness slab has not been proved. For example, expanding the tensor exterior Robin mass gives a leading relative logarithmic coefficient proportional to \(-\ell_{\rm AdS}/(2I_{\rm tot})\), which equals \(-1/2\) only in the corresponding thin-limit normalization.

Other limitations:

- The frozen ODE is now actually solved. The Arch2 residual violations `1994.4343307955105` and `1994.4669368331147` support rejection of those two preparations. The symbolic generic nonzero test still falls short of a universal incompatibility proof.
- Filon refinement covers only Closure B at \(10\ell\) and \(30\ell\). The five fitted force windows use the coarse transform exclusively.
- Arch2 \(c_\Phi(30\ell)\) changes from `0.6587332041501082` to `0.6538053322217907`. The gate tests total amplitude with a tolerance corresponding to a coefficient uncertainty of 0.45.
- The corrected fourth and fifth Riccati–Debye coefficients and cancellation-free rearrangement are consistent. Recomputing the saved benchmark discrepancies gives `6.399979117384032e-11`. The eight samples do not exhaust the production domain.

### M-R2-1 — Beta-tail agreement is weakly discriminating

**P:2494–2520. J:718–739.**

The regularized-beta expression is consistent with the assumed exponential-tail radial equation.

Both saved samples are inside the background box \(L=20\), near the Coulomb plateau. Their absolute amplitudes agree at approximately the reported \(10^{-3}\) level, but the variation across the samples is substantially different.

| Quantity | Change between samples |
|---|---:|
| Numerical \(A_0\) | 3.5027104296203593e-07 |
| Beta prediction | 1.4473098151751573e-06 |
| Ratio | 0.24201524738478 |

The result does not distinguish the predicted transverse decay from a nearly constant potential with a small normalization offset. A meaningful test needs samples spanning the beta transition and explicit treatment of the conductivity floor.

### M-R2-2 — Conditional throat identity survives

**P:1505–1559, 3025–3132.**

The radial null contraction, pointwise extremality condition, weighted identity and NEC sign are consistent. The revised FD implementation calculates curvature from metric samples. The saved integrated errors are `3.360456119554054e-10` and `2.12319694755931e-10`.

Two qualifications remain:

- For the new constant-physical-radius ansatz, the angular sectional curvature at the throat is \(1/r_p^2\). The extra \(-A'^2\) at P:3107 belongs to the previous warped-radius construction.
- The exterior integral extrapolates the endpoint contraction analytically. The small integrated error does not independently verify the entire exterior geometry or its asymptotic AdS regularity.

The conditional obstruction is defensible. A general global throat theorem remains open.

## 4. Complete R1 disposition

**Resolved** means the specific R1 defect was repaired within its stated preparation. **Partial** means a substantive repair exists with remaining limitations.

| ID | Disposition | R2 assessment |
|---|---|---|
| C1 | Resolved | All saved viable 48² Newton steps converge. |
| C2 | Resolved | Physical and surrogate preparations separated. Charged Weyl action implemented. |
| C3 | Partial | Six discriminator reversals work, but G4 and G6 lack independent physical certification. |
| H1 | Partial | Frozen constraint solved numerically. Universal obstruction unproved. |
| H2 | Partial | Fourier signs and Bessel series repaired. Thick-slab universality open. |
| H3 | Partial | Fixed radii restored. Original overshoot unexplained. |
| H4 | Partial | Fold assertion removed. Stability remains unsupported. |
| H5 | **Open** | Localized stress integral remains distinct from gravitational boundary flux. |
| H6 | Partial | Variational consistency repaired. Infinite-volume regulator problem remains. |
| H7 | Partial | Metric principal symbol symbolic. Conservation and variations remain prescribed-point tests. |
| H8 | Partial | Conditional hypotheses and raw FD added. Exterior regularity remains open. |
| H9 | Resolved | Correct nonlinear Komar expression and weak-field qualification. |
| M1 | Resolved | Fourth Riccati–Debye coefficient corrected. |
| M2 | Resolved | Large-order subtraction eliminated. |
| M3 | **Open** | Shared normalization and quadrature remain weakly discriminating. |
| M4 | Partial | Limited Filon refinement. Force-window accuracy unverified. |
| M5 | Resolved | Differentiates the Schur remainder directly. |
| M6 | Resolved | Final iterate residual recomputed and gated. |
| M7 | Resolved | Matched outer boundary and retained Weyl factor. |
| M8 | Partial | Arch2 grid and floor tests added. Boundary and Stage-A refinements incomplete. |
| M9 | Resolved | Six-condition outer stencil and even brane extrapolation. |
| M10 | Partial | Strong neutral refinement at 0.20. Strongest and charged cases incomplete. |
| M11 | Partial | Separate slab diagnostic added. Sign-changing refinement and binding remain open. |
| M12 | Resolved | Flat coupled system solved explicitly. Its homogeneous constraint necessarily fixes the ratio. |
| M13 | Resolved | Both conserved linear closures supplied. |
| M14 | Resolved | NEC scope explicitly limited to the applicable bosonic sector. |
| M15 | Resolved | Mandatory file and digest verification. Saved-data validation remains separately defective. |
| L1 | Resolved | Accepted Newton iteration count tracked. |
| L2 | Partial | Arch2 documentation corrected. Stage-A uses scaled \(w_{\max}\). |
| L3 | Resolved | Worker count stripped. Versions and reference hashes recorded. |
| L4 | Partial | Improved Bessel handling. No independent runtime warning evidence. |
| L5 | Partial | Old derivation comments improved. Residual sign and parameter inconsistencies remain. |

**R1 totals: 15 resolved, 15 partially resolved, 2 open.**

## 5. Engineering verification

| Check | Result |
|---|---|
| AST assertions | 0 |
| Direct RNG imports or calls | 0 identified |
| Explicit warning suppression | 0 identified |
| Parsing and compilation with warnings treated as errors | Pass |
| Duplicate JSON keys | None |
| Script digest | Exact |
| Canonical payload digest | Exact |
| Saved JSON serialization | Byte-identical |
| Saved stdout reconstruction | Byte-identical |
| P51C reconstruction | All ten rows identical |
| Stage-C compact payload digest | Exact |
| Stage-C Mathematica source hashes | All six match |
| Five Stage-C numerical cross-checks | Exactly reconstructed |
| Six targeted control reversals | All produce `UNEXPECTED_SURVIVAL` |

Verified SHA-256 values:

```text
Script
3a629e4234c1eaa8c9cadb29fb9558017a66090d04667a8ac2957d312dddd77a
Payload
2b6f0e9230450998f3d3278d50ce9d5df3005f52a439d241caba0d108d39a180
Stdout
8a155a0921782e32ace1455b59f60d61adbe3f29db9513ac5f699210ce869cc1
Stage-C file
d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f
Stage-C payload
5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c
```

## 6. Final disposition

The strongest surviving physical observation is the separation of electromagnetic localization from gravitational crossover. Arch2 gives \(\gamma=0.5404365690218245\) at \(r=149.95289043267644\), alongside approximately four-dimensional electromagnetic behavior at comparable distance.

The nonlinear calculations provide promising candidate static solutions of the surrogate Einstein–DeTurck–sigma–Q-ball system. The independent derivation of two-mouth Newtonian free fall remains open.

### Severity table

| Severity | Outstanding R2 finding groups |
|---|---|
| **Critical** | 3 — Validator false acceptance, B07 misidentification, G6 numerical-failure certification |
| **High** | 3 — Regulated photon normalization, nonlinear convergence and mass uncertainty, linear gravity and GT scope |
| **Medium** | 2 — Beta-tail discrimination, throat curvature and exterior qualification |
| **Low** | 3 — Documentation and stale comments, runtime warning evidence, untracked artifact provenance |

**Scope:** Independent scientific, mathematical, saved-numerical-data, provenance and executable validator-integrity audit of `probe51_v2` against Stage-C v4d. Independent full numerical reproduction was unavailable. The restricted analytical identities and several discrete numerical results survive review. Six-gate physical viability, gravitational shear healing, nonlinear stability, continuum accuracy and fail-closed evidence certification remain unestablished.

VERDICT: UNRESOLVED