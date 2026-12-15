# Independent adversarial audit — `probe50b_v2`

**The saved numerical results are internally consistent, but the claimed validation is incomplete.** I found no evidence of fabricated numerical results or training-set leakage. I did find an incorrect finite-torus reference, an overstated crystal verification, and material weaknesses in the verdict logic.

| Critical | High | Medium | Low | Total |
|---:|---:|---:|---:|---:|
| 0 | 3 | 5 | 2 | **10** |

## Scope

Read-only audit at HEAD `34084ab5a2fde658f67a939535fd312bab3987f8`. The companion artifacts are uncommitted in this checkout.

I inspected all 3,012 script lines, the saved JSON and stdout, both actual upstream datasets, and their serialization definitions. I independently derived the principal identities, recomputed statistics, performed small numerical cross-checks and executed adversarial mutations against the actual verdict function and extracted `run_valid` expression.

I did not rerun the complete 1,031.7394-second production calculation or independently regenerate every eigenspectrum. One combined in-memory spot check exceeded the suggested five-second duration. No repository files were modified.

References below use **S** for the companion script, **J** for its results JSON, **O** for stdout, **P** for the actual Probe 50 JSON, and **C** for Stage C JSON. Numbers following these identifiers are line numbers.

## Findings

### High 1 — The purported continuum \(T^5\) Hosotani reference omits windings

**S2261–2266, 2294; J2607–2610, 3066–3069, 3502–3505.**

The implemented expression

\[
8L_1^2\left(\frac{m}{2\pi L_1}\right)^{5/2}K_{5/2}(mL_1)
\]

correctly describes the leading pair of windings along axis 1. It omits higher windings and mixed windings around the other compact axes.

I independently summed the periodic continuum determinant using

\[
\Pi_0=\frac{4L_1^2}{V}\sum_{\mathbf k_\perp}
\left[
\frac{e^{-L_1E_B}}{(1-e^{-L_1E_B})^2}
-\frac{e^{-L_1E_F}}{(1-e^{-L_1E_F})^2}
\right].
\]

At \(u=0.4\), the comparison is substantial.

| Box | Saved continuum reference | Full periodic sum | Measured graph |
|---|---:|---:|---:|
| L8 | −0.000776280 | −0.001297806 | −0.001225905 |
| L66 | −0.000076587 | −0.000239959 | −0.000242097 |
| L48 | −0.000008302 | −0.000065236 | −0.000073802 |

The full sum strengthens the holonomy diagnosis. The saved `cont_T5_hosotani_pi0` nevertheless misstates its mathematical scope.

### High 2 — The claimed full crystal real-space verification is absent

**S21–25, 1644–1701, 1722–1734, 2674–2680; J3597–3607.**

The script claims a direct \(1024\times1024\) real-space verification. Its actual comparison evaluates one unit link at \(x_0=1\), using two \(4\times4\) spin matrices.

Moreover, replacing the corrected fermion response with the legacy result, setting the commutator shift to zero and setting its verification error to 10 leaves `RUN_VALID=True`.

I independently retained three real-space lattice axes and Fourier-transformed the remaining two. This reproduced the corrected response \(0.15386354561996995\), consistent with the saved \(0.15386354591306883\). The correction itself is sound. The claimed verification and its enforcement remain incomplete.

### High 3 — Verdict derivation trusts inconsistent summary fields

**S2588–2708, 2752–2777, 2970–2975.**

The following independent mutations all retained `RUN_VALID=True`.

| Mutation | Result |
|---|---|
| Set an individual S1 proof’s `passed` to false | Accepted |
| Remove the rW ladder and original certification records, change its Yukawa and Wilson parameters | Accepted |
| Mark every rW CW certification false while retaining its cached count | Accepted |
| Replace all six rW electromagnetic measurements with negative values | Accepted |
| Delete both wide-box electromagnetic wall profiles | Accepted |
| Multiply every B5 residual measurement and corresponding mean by ten | Accepted |

The script derives verdicts from selected computed summaries during a fresh run. It does not independently validate their consistency with the underlying evidence. The canonical hash detects ordinary payload alterations, but it cannot establish scientific consistency.

### Medium 1 — B1 understates the frozen-pair bias and tilt burden

**S1831–1869, 2054–2061, 2101–2126, 2613–2625; J720–742, 821–829.**

The held-out sets are genuinely separate. The extrapolated pair improves the absolute N640 mean bias by the reported factor `2.462924478571821`.

However, its remaining bias is **3.472905505803222 SE** from zero. Applying the naive control’s own acceptance criterion would reject this candidate too.

The displayed RMS/barrier ratio `0.5833234525757175` uses individually refitted barriers. Using the actual frozen effective barrier gives `0.7524614043890533`.

The Stage A and Arch2 budgets also use midpoint potentials. Independently maximizing the respective potentials produces tilt-to-peak ratios approximately `0.05965` and `0.003737`, making the discrepancy larger.

### Medium 2 — The thermodynamic intercept is insufficiently constrained

**S1880–1897, 2039–2042, 2114–2126; J820–829.**

Training sizes reuse nested coordinate prefixes. Held-out sizes are independent, but extrapolation uncertainty is omitted.

My independent held-out fits gave:

| Minimum N | Extrapolated \(\Delta V_\infty\) |
|---:|---:|
| 96 | −0.000123845 |
| 192 | +0.000028047 |
| 384 | +0.000437463 |

The selected intercept has an estimated held-out SE of `0.000109825`, before training uncertainty. The quoted `26.831797150770374` bias-reduction factor is consequently unstable.

### Medium 3 — B2 passes a finite ladder without establishing numerical asymptotic convergence

**S227–251, 2174–2225, 2627–2649; J889–1067, 1363–1368, 1446–1589.**

The ladder reaches only \(a/\ell=1.8309342388435295\). The rW upper-range slope is `0.02011870483358425`, against a threshold of approximately `0.02199924`, with independently estimated SE `0.00294714`.

The rW midpoint potential also rises approximately 19.74% between N192 and N640. G3 checks the cubic coefficient and original six certificates, omitting ladder-wide certification and midpoint stability.

The analytic cancellation is credible. The numerical evidence supports reduced UV drift over the tested range.

### Medium 4 — G4 mixes differently corrected gravity ratios

**S2445–2452, 2477–2479, 2656–2670; J3959–3971, 4153–4160.**

G4 compares shear-corrected L8 against raw L4.

| Convention | L4 | L8 |
|---|---:|---:|
| Raw | 3.34735 | 3.06803 |
| Shear-corrected | 3.28765 | 3.62717 |

Using raw values consistently reverses the claimed improvement and fails G4. Consistent shear correction preserves the improvement, although the L8 corrected ratio has an estimated SE of `0.45957`.

The gate also accepted deliberately extreme ratios of 80 and 42 because the second was closer to four.

### Medium 5 — The CW certificate is numerical rather than rigorously enclosed

**S824–889, 2183–2186, 2212–2225.**

The \(L_2,L_3\) derivative bounds, endpoint neighborhoods, interpolation remainder \(L_2h^2/8\), and positive-quartic tail construction are mathematically sound for the tested preparations.

The implementation uses ordinary floating-point eigenvalues and arithmetic without outward rounding or propagated spectral error bounds. It also labels a 161-point sampled maximum an exact barrier peak.

All 96 saved ladder certifications pass, and sampled independent checks agree. The stronger claim of exact numerical certification is unsupported.

### Low 1 — H1’s weighted maximum omits two spatial axes

**S1591–1593; J3592.**

The reported weighting uses only \(d_0,d_1,d_2\). Including all five Gaussian coordinates changes the weighted maximum from `1.7462689536144337e-07` to approximately `1.2629210693174325e-07`. The unweighted cubic convergence is unaffected.

### Low 2 — The requested upstream filename differs from the actual dependency

**S66, 2953–2958, 2981–2985; J5–9; C43.**

The requested `probe50_3d_stage3_microscopic_rgg_emergent_einstein_maxwell_cw_results.json` is absent. The actual dependency is `probe50_3d_stage3_stageB_finite_grain_graphs_results.json`. Its hashes agree with both recorded provenance chains.

## Independent mathematical and numerical verification

| Component | Audit result |
|---|---|
| S1 density limit | Verified \(V_1/\rho\to2\log[(1+bu)/(1+fu)]\). At fixed volume, normalized kernel entries scale as \(O(N^{-1})\), with bounded squared Frobenius norm. The unmatched cubic coefficient is `0.08799694610550873`. SymPy starts from the limiting formula. |
| UV matching | Verified \(y_B^*=1.8071818841901381\) and \(r_W^*=0.6063827174318213\). Matching cancels the extensive diagonal contribution. |
| S2 | Verified counterterm linearity, the isolated constant-mode \(1/V\) shift and the quadratic displaced-minimum expression. Other finite-volume contributions remain possible. |
| S3 | Integration by parts gives \(J_i=(h_i-\bar h)/(2d)\), \(J_j=(h_j-\bar h)/(2d)\). Clifford algebra gives the positive \(h'^2/16\) correction. |
| S4 | Verified the integrand ratio \(e^{ts(1-s)q^2}\) and midpoint ratio `1.165690846408222`. |
| S5 | Verified the positive, decreasing regulated continuum curves. At \(u=0.4\), the ratios are `0.42101812992815013` and `0.48474980635963927`. |
| S6 | Gaussian Fourier differentiation gives \(A(q)=q e^{-\ell^2q^2/2}\), yielding `1.007478331327767`. |
| B1 | Independently recovered both frozen fits, held-out statistics and scatter exponent `0.5678748787188611`. No direct training leakage found. |
| B2 | Recovered all eight slope estimates and the diagonal-subtraction identity. The yB remedy changes the mass coupling. Subtraction changes the potential while preserving the tested fixed-background operators. The rW remedy preserves \(y_B/y_F=2\), with all six measured \(u=0\) electromagnetic responses positive. |
| B3 | Independent longitudinal operator covariance errors were below \(3\times10^{-15}\). Reproduced the saved step-halving difference and suppression factors. The \(1/2\) subtraction follows from the cosine-mode mean square under a homogeneous local holonomy approximation. |
| B4 H1/M1 | Independent 32-point quadrature reproduced the link and all-link maxima. Cubic ratios `7.9849955615895025` and `8.000195725524991` agree. The flat diagonal permutation and shared-operator checks reproduce. |
| B4 3D | Independently cross-checked the \(7^3\) real-space and Fourier Hessians. M16/M24 discrepancies are below 0.55%. The N512 matched \(q_2\) error is 12.01%, versus 74.12% for the unmatched spectral reference. |
| B4 5D | Recovered the 12-seed and six-seed statistics, including \(M^3_{5,\mathrm{IR}}=0.02190686571736986\pm0.004012644624612051\). |
| B5 | Reproduced the N192 dense cross-check and independently fitted all five residual means, obtaining decay exponent `0.48379125617915425`. |

The electromagnetic conclusion survives the audit. The tested perturbative mechanisms provide no evidence for Stage C’s imposed \(Z_4(0.4)=0\). This is a scoped exclusion for the tested operators and regulator.

## P50BC control reversals

The regenerated matrix exactly matches **J4586–4725**, including four `PASS_SCOPED` rows, seven `KILLED_AS_EXPECTED` rows and 43 explicit null gate cells.

I found zero hardcoded gate outcomes. The two literal `False` values in the verdict function are identity comparisons.

| Control | Reversed discriminator | Verdict | RUN_VALID |
|---|---|---|---|
| G1 legacy GL | Substitute 20-point quadrature | `UNEXPECTED_SURVIVAL` | False |
| G2 naive frozen | Zero held-out bias | `UNEXPECTED_SURVIVAL` | False |
| G3 unmatched | Zero slopes and drift | `UNEXPECTED_SURVIVAL` | False |
| G4 spectral | Zero reference errors | `UNEXPECTED_SURVIVAL` | False |
| G4 crystal | Zero shear and positive scalar responses | `UNEXPECTED_SURVIVAL` | False |
| G5 coarse | Residual 0.1 | `UNEXPECTED_SURVIVAL` | False |
| G6 confinement | Both endpoint ratios zero | `UNEXPECTED_SURVIVAL` | False |

G1 recomputes its control internally. Changing its saved discriminator alone has no effect. All six viable gate failure paths were also exercised successfully.

## Provenance and engineering

| Check | Result |
|---|---|
| Script SHA-256 | Exact match |
| Probe 50 file and independently recomputed payload hashes | Exact match |
| Stage C file and independently reconstructed compact Wolfram payload hashes | Exact match |
| Companion canonical payload SHA-256 | Exact match |
| Recursive exclusion of `runtime_s` and `n_workers_used` | Verified |
| Reconstructed stdout | All 4,480 bytes identical |
| AST assertions / RNG imports or calls / stray exclamation marks | 0 / 0 / 0 |
| `python3 -IB -W error -m py_compile` | Passed on a byte-identical temporary memory-backed copy |

Verified companion payload digest:

```text
9cb16c368cc16baf6b9bc0ff4f1fb8407cacacb6068ace5ac6ce54823d21e669
```

**Disposition:** Retain the measured finite-graph results and analytic UV cancellation. Correct the torus reference, substantiate the crystal verification, enforce evidence consistency, and qualify the extrapolation and physical-viability claims before accepting the suite as a completed closure.

VERDICT: UNRESOLVED