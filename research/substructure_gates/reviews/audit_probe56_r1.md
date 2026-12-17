# Probe 56 — Independent R1 adversarial audit

**Verdict: NOT CLEAR**

**Severity counts: Critical 0 / High 3 / Medium 6 / Low 2**

The archived results support the static infrared recovery of four-dimensional gravitational exchange for the tested source closures. I found no hardcoded production \(\gamma=1\) or \(S/D=-1/6\). However, reproducible validator bypasses, incomplete numerical cross-checks, and insufficiently qualified physical interpretations prevent clearance.

## Scope and evidence

Read-only review at HEAD `0791b673bc2a20ebf5142e8733008ae735365fba`. All three Probe 56 artifacts are currently untracked.

File references below use these exact paths.

- **P56** — [probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening.py](research/substructure_gates/utils/probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening.py)
- **JSON** — [probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json)
- **OUT** — [probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt](research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt)
- **P54** — [upstream solver](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py) and [results](research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json)
- **C2** — [Stage C2 results](research/substructure_gates/results/step5_v2b_colliding_bulk_mathematica_results.json)

I inspected the full P56 implementation, checked the equations independently, recomputed archived arithmetic, exercised the validator with in-memory mutations, and examined both guarded runs. I did not replay the completed numerical or CAS jobs. No files were modified.

## Findings ordered by severity

### H1 — Validator accepts materially corrupted evidence

**P56 lines 182–193, 2244–2306, 2323–2350, 2503–2583.**

I independently recomputed both canonical digests after each mutation. Every mutation below returned `(True, True, [])`.

| Reproduction mutation | Consequence |
|---|---|
| Delete all three non-WarpPeak raw Einstein records | G2 still passes |
| Empty `K3["cases"]` | G6 passes through `all([])` |
| Set T3 `left_robin_diffs=["5"]`, `harmonic_pole_exact=False` | Failed mathematical evidence accepted |
| Set scalar `Eww_rel=-999` | Impossible residual accepted |
| Set `Qw_right_leak_rel=False` | Boolean accepted as numerical evidence |
| Set Dirac fit `m_b=100`, `alpha_abs=777`, `q4_obs=0` | Contradictory reported pole accepted |
| Remove six ball rows and six thickness rows | Incomplete grids accepted |
| Set both GUT laboratory gate quantities to `False` | G5 still passes |
| Set K1 `phi_eff=0` | Impossible exchange ratio accepted |
| Remove NumPy provenance and replace `script_path` | Invalid provenance accepted |

The empty K3 mutation also returns **CLI exit 0** and subsequently crashes `format_stdout` with `KeyError: 'center_w0'`.

An arbitrary nested `runtime_s` object is accepted **without recomputing either digest**.

**Remediation:** Enforce complete nested schemas, canonical case sets and grids, exact types, physical domains, all proof identities, and redundant arithmetic. Exclude runtime only at explicitly designated paths. Require successful stdout rendering before accepting evidence.

### H2 — Raw Einstein residual normalization can conceal missing source terms

**P56 lines 1238–1293, 1380–1390, 2072–2088; JSON lines 103–149.**

The global operator normalization is defensible as a cancellation diagnostic. It cannot independently establish source-level accuracy.

Multiplying archived normalized residuals by `op_scale` gives:

| Source | Absolute maximum E00 residual |
|---|---:|
| WarpPeak | 0.002370915750463942 |
| Scalar | 0.002399625418560529 |
| Dirac | 0.04008786182429219 |
| K4 | 0.03742042337997449 |

For K4, the G2 tolerance permits an absolute residual of approximately \(0.2485\). Even omitting the entire transverse matter contribution \(p_\perp=\rho/2\) from the E22 checker would remain below that threshold for the normalized Gaussian.

Additionally, Exw is reconstructed using the same constraint and differentiation operators that define `dsig`. Its machine-precision residual is largely algebraic.

**Remediation:** Retain operator normalization, add source-normalized and equation-specific residuals, independently differentiate the reconstructed fields, and demonstrate rejection of deliberately omitted stress terms.

### H3 — Claimed dual inversion does not cover the strongly coupled sources

**P56 lines 21–24, 1603–1669, 1691–1721, 2129–2131.**

The two contour angles are evaluated for every source, but their comparison uses only WarpPeak gamma. Filon likewise validates only WarpPeak gamma.

`f_sc_rem_fil` is populated and never consumed. `_yukawa_gauss_real` is never called. No Dirac Filon transform exists.

Consequently, the most cancellation-sensitive breathing contributions lack the advertised independent inversion check.

**Remediation:** Compare both contour angles and Gaussian-matched Filon inversions for scalar and Dirac potentials, including their Yukawa-subtracted remainders. Gate potential differences alongside gamma differences.

### M1 — Conserved scalar closure is an additional physical assumption

**P56 lines 531–542, 696–709, 1022–1029, 1177–1197, 1202–1219.**

The proposed closure satisfies the continuum conservation identities:

\[
Q_w'+4A'Q_w=p_{\rm iso},
\]

\[
p_w'+4A'p_w+A'(\rho-3p_{\rm iso}-2p_\perp)
+q^2e^{-2A}Q_w=J_\sigma s_0'.
\]

The signs and solver implementation agree.

However, T4 establishes the zero-transfer scalar profile and virial identity. Conservation alone does not uniquely determine its finite-\(q\) stress tensor. A scalar Breit-frame construction also generates transverse-pressure and normal-pressure corrections proportional to \(q^2 Z_4 e^{-2A}f^2/4\).

The finite-\(q\) closure therefore needs an explicit physical qualification. The numerical gauge test uses Closure B, where both \(Q_w\) and \(p_w\) vanish, leaving the difficult scalar terms untested.

**Remediation:** Derive the finite-transfer matrix element or label the closure as a hypothesis. Test both conservation components and the full gauge variation, including \(g_{xw}\), for the scalar source.

### M2 — Breathing resonance evidence exceeds the precision justified by the fit

**P56 lines 1523–1579; JSON lines 197–234; C2 lines 140–149, 577–585.**

I independently recovered the three-point fits.

| Channel | \(m_b^2\) | Held-out relative error |
|---|---:|---:|
| Dirac | 0.00017162699492955676 | 7.103820133523183e-07 |
| Scalar | 0.0001681900094878657 | 0.013199417329471717 |
| Cross | 0.0001716166326796102 | 3.8852040708124e-05 |

The Dirac agreement with W02 is genuine. The scalar fitted mass squared differs from W02 by approximately 2.00%.

The reported difference-based factorization diagnostic is `0.9969833059806459`. The independently calculated fitted-residue ratio is `1.0301904713865648`. These diagnose different properties.

W02 explicitly certifies finite Dirichlet domains. A fit at positive Euclidean \(q^2\) supports a Yukawa-like resonance scale but does not establish an isolated infinite-domain spectral pole.

**Remediation:** Perform a shared-mass fit, vary the fit window, quantify residue factorization, and retain the upstream S04 qualification.

### M3 — Surface screening has an uncontrolled ultraviolet truncation

**P56 lines 1798–1865; JSON lines 925–950.**

The spherical-ball form factor and complex-ray decomposition are correct. At \(d=0\), the nonoscillating contribution is truncated at \(q=5\).

For a pure Yukawa kernel, its analytically omitted tail is

\[
\Delta=\frac{3\alpha^2}{\pi x^3}
\left[t+(x^2-1)\arctan t\right],
\qquad x=mR,\quad t=m/5.
\]

At \(mR=50\), this corresponds to a relative error of `0.0016686900522158747`, comparable to the reported live discrepancy `0.0014168578431330973`.

The scalar finite-gap comparison also combines the scalar residue with the Dirac mass. Using the scalar fitted mass at the same physical geometry changes its relative discrepancy from `0.030388140547243713` to approximately `0.00029044`.

**Remediation:** Add cutoff refinement or analytic tail subtraction, and report common-mass and channel-specific benchmarks separately.

### M4 — K4 is conserved but does not represent a localized rigid box

**P56 lines 566–575, 1102–1109, 1986–1994.**

The transverse closure is mathematically conserved. Its rotational Fourier extension is

\[
T_{ij}=\frac{\rho}{2}
\left(\delta_{ij}-\frac{q_iq_j}{q^2}\right).
\]

It has a direction-dependent zero-momentum limit and violates the integrated Laue condition required of an isolated static localized body with nonzero total energy.

Its numerical active mass and slip are meaningful for this prescribed stress preparation. Since its four-dimensional trace vanishes, the dust-derived \(S/D\) inversion cannot independently measure scalar exchange here.

**Remediation:** Rename it a transverse traceless-source control and qualify its physical interpretation.

### M5 — T1–T6 are not uniformly first-principles derivations

**P56 lines 381–516, 555–585, 650–670, 711–720, 756–769, 799–807.**

T1 genuinely constructs the metric curvature and scalar stress, then reduces the supplied Einstein equations. It does not independently vary the complete action or check the sourced scalar equation numerically.

T2 substitutes the expected infrared exchange ratio to verify the mapping. The rigid-box gamma benchmark inserts \(3/2\) directly. T4's photon conservation reduces to `rho_g-rho_g`. T5 checks only the massless limit of the stated Gaussian transform. T6's Brans–Dicke portion assumes the exchange modification.

These are useful conditional identities and benchmarks. The production gamma remains independently calculated.

**Remediation:** Classify each proof by its actual inputs and conclusions.

### M6 — Malformed-input handling and kill thresholds disagree

**P56 lines 2036, 2090–2091, 2134, 2563, 2582, 2752–2756.**

Reproduced uncaught exceptions:

- Empty `q_scan` or thickness grid raises `IndexError`.
- `m_b_d=-1000` raises `OverflowError`.
- `k_minus=1e-200` raises `OverflowError`.

Duplicate JSON keys are silently accepted.

K5 generation requires Cassini excess greater than `1e4`, while validation uses `1000.0`.

**Remediation:** Reject malformed domains before arithmetic, reject duplicate keys, handle arithmetic and indexing exceptions, and share one canonical K5 predicate.

### L1 — Fourth-order convergence has limited demonstrated scope

**P56 lines 869–879, 1388–1390; JSON lines 103–112, 524–558.**

The archived WarpPeak E00 ratio is `3.1082466847818826`, giving observed order approximately `3.94206`. This supports the quoted convergence for that residual.

The tensor operator uses a second-order flux discretization. The three-grid gamma difference ratio is `3.0388209010153817`, much closer to second-order behavior than fourth-order behavior.

**Remediation:** Report separate convergence orders for individual observables, including thickness and screening.

### L2 — Laboratory interpretation and K1 annotation need correction

**P56 lines 1312–1316, 1885–1924, 2148–2149.**

The flat K1 second matrix row corresponds to \(-G_{22}-G_{ww}\) under the implemented conventions. Its comment gives the opposite sign for \(G_{ww}\). The matrix itself produces the expected solution.

The laboratory entries are illustrative Yukawa benchmarks. The clock-bound constant is unused, the surface force ratio is compared directly with a differential-acceleration bound, and exponential underflow is reported as zero.

**Remediation:** Correct the annotation and distinguish benchmark suppression from an apparatus-specific experimental prediction.

## What passed independent verification

- **Einstein reduction.** The continuum \(h_T,S,\chi,\delta\sigma\) reduction, including the isotropic, transverse and \(Q_w\) terms, agrees with the implemented solver. I found no production sign reversal.
- **Exterior matching.** Both Robin orientations are correct. The small-\(q\) tensor expansion gives
  \[
  \eta_{\rm asym}=\frac{k_{\rm eff}^3}{2}(k_-^{-3}+k_+^{-3})
  =1.6758735605258768.
  \]
- **Infrared exchange.** At \(q/k_{\rm eff}=10^{-4}\), the archived physical-photon WarpPeak result is \(\gamma=0.9999999498910492\) and \(S/D=-0.1666666541394286\). The overlap ratios reproduce these values.
- **Gauge invariance.** The symbolic total-divergence identity and \(\chi-(\delta\sigma/s_0')'\) thickness definition are correct. The archived naive-point change is `0.31987591484492994`. The scalar contact subtraction correctly removes the explicitly identified local \(Q_w\) contribution, although completeness of the subtraction remains unestablished.
- **Controls.** K1 independently recovers flat five-dimensional slip. K2 demonstrates frozen-slab incompatibility. K3 demonstrates the boundary-flux obstruction. K4 exercises the live transverse-stress solver. K5 is a distinct analytic massless-scalar counterfactual.
- **Determinism.** `_scratch/s11c/p56_v1_detA` and `_scratch/s11c/p56_v1_detB` both exited 0 with verified 16 GiB caps, zero swap, no deadlines and empty stderr. Their JSON differs only in three runtime fields. Their stdout differs only in runtime. Both regenerated stdout archives match byte-for-byte.
- **Provenance.** All upstream file hashes match disk and the pinned commits `6d8a2d011` and `d459bf9c5`. The Probe 54 payload digest independently recomputes correctly. Both Probe 56 canonical digests reproduce exactly. AST inspection found zero assertions and zero RNG calls.
- **Failed-run semantics.** A consistently recomputed failed run returns `(True, False, [])`, exits 1 normally, and exits 0 with `--allow-failed-run`. Forged uncorrected digests, nonfinite numbers and altered pinned references are rejected.

**Disposition:** Retain the static infrared result as conditional numerical evidence for M-G3. Repair H1–H3 before R2 and narrow the resonance, microscopic-source, and screening claims pending the medium-severity checks. E06-2, E01, S02 and Open Pillar Q remain open.