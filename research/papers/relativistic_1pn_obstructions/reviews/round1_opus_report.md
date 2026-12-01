# Referee report: Paper 3, "Post-Newtonian Obstructions and Relativistic Requirements" (package at `e3c81cde`)

## 1. Verdict

**REVISE**

**Literal Scope Statement:** *"The Paper 3 package reproduces numerically everywhere I recomputed it independently: slab variation and coupling, the S1 coefficients and −1/6 ratio, the S2 unequal-mass and boost forms, the general apsidal formula (checked by direct orbit integration), the unreduced ten-component Fierz–Pauli spectrum (poles 14 and −16 with trace residues −300, ordinary pole 2 with multiplicity 5 and zero residue), the vDVZ weights, the Einstein–aether compact versus Foster–Jacobson α₂ form, zero surfaces and evaluation points, the optical/clock exponents and speed-lock tolerance, Kepler–Bessel coefficients, Peters–Mathews averages, the binary coefficients and budgets, the MICROSCOPE/Cassini envelopes, all 148+3 dimensional checks, the eight Stage 2 display hashes and the 339-file evidence snapshot. The S1 parent action now genuinely feeds the source weight, A, B, D and the ratio in both engines, so the historical B1 source-weight wiring is fixed. B2's attribution is correct. The package may not yet claim that the S1/S2 pair action is derived 'end to end' from the declared field kernel, because the retardation/elimination step is hand-typed identically in both engines (B1). It may not claim that its claim–evidence map supports the repaired claims (B2), that the paired engines 'independently construct' the objects (B3), or that its ledger encodes the categories the abstract advertises (B4). The physics framing — GR-by-construction labels, scoped exclusions and Paper 1 reframing — is sound."*

## 2. Blocking findings

**B1 — The field-elimination step is typed, not derived; claim C02 ("wired end to end") overstates the B1 repair.**
- **Where:** `calculations/verify_sympy.py:48–51` and `verify_wolfram.wl:31–33`. The kernel expansion `kernel.inverse` (1/k² + εω²/(c_s²k⁴)) is emitted but never used.
- **What is typed:** `eliminate()` hand-types the Newtonian normalization 4πG·j₁j₂·green and the retardation term `+eps·4πG·m_a m_b·(v₁ᵀ·ker·v₂)/speed²`, including its sign, the on-shell half factor and its 1/c_s² dependence.
- **What is not used:** the declared field action S_φ (Eq. 1) appears in neither script.
- **My ablation (in /tmp):** I changed the kernel's O(ε) term from −εω²/c_s² to +3εω²/c_s². Only `kernel.inverse` changed. `s1.pair`, `s2.pair`, `s2.C`, `s1.ratio`, `s2.ratio` and `s2.boost` were byte-identical.
- **Why it matters:** this term carries C and the −χν/2 part of B, i.e. part of the S2 unequal-mass exclusion.
- **The values are correct:** I re-derived the Darwin-type scalar retardation by hand.
- **Overclaims to correct:** `manuscript.tex:62` ("near-zone kernel is expanded before field elimination…") and C02.
- **Minimal fix:** derive the 1/c² exchange from the emitted kernel expansion, i.e. ω² → ∂_{t₁}∂_{t₂} acting on the biharmonic, and add a kernel-form ablation. Otherwise, relabel it as a declared standard kernel identity.

**B2 — The claim–evidence map routes the repaired claims to the pre-repair frozen evidence.**
- **No new evidence cited:** none of the 32 claims in `CLAIM_EVIDENCE.json` cites a Paper 3 paired record (`calculations/results/*`).
- **C02** ("S1 parent expansion is wired end to end") cites `unified_1pn_stage1_summary.json` rows[0]. That is the frozen output the Stage 2 review found unwired.
- **C09** (full slab variation) cites `unified_1pn_stage2_derivations.json` with an empty pointer. That is the very artifact N2 found partly typed.
- **C14** likewise cites the old file for the new FP result.
- **Whole-file pointers:** eleven claims (C01, C04, C09, C11, C14, C15, C16, C25, C30, C31, C32) have `pointers: [[]]`.
- **Display links are fine:** the per-display links in `EQUATIONS.json` → `DISPLAY_COVERAGE.json` do reach the new records. Only the claim map is wrong.
- **Fix:** point C02/C09/C14/C15/C16/C25 at the specific paired record IDs, including `s1.form_control_*` and `s1.curvature_control_*`, which no claim or display currently references. Replace the empty pointers.

**B3 — "Independently construct" (`appendices.tex:4`) is false as written.**
- `verify_sympy.py` and `verify_wolfram.wl` are line-by-line transliterations by one author, with the same variable names, structure and typed steps.
- **Shared typed steps:** the `eliminate` prefactor/sign; the Delaunay perturbing Hamiltonian, with v⁴ and ṙ² hand-expanded in 1/r; the boost formula; the threshold exponents (`kepler.threshold` = `Rational(2ℓ+1,2)`, typed in both engines); `laue.trace_boost` and `laue.energy_boost` typed; Wolfram `conformal.null_speed` typed as `cg` while SymPy solves; `t1.dust*` built as a sum of products with zero (a check that cannot fail).
- All of these are counted in "2,505/2,505 agree".
- Cross-engine agreement here tests CAS evaluation of one framing, not independent construction. This is exactly the shared-framing failure that M1's two-engine design exists to catch.
- **Fix:** reword as "paired transliterations of one author's construction". Tag typed or structural payload rows and exclude them from the agreement count, or add genuinely independent routes for the physics-bearing steps.

**B4 — The ledger does not encode what the abstract promises.**
- The abstract (`manuscript.tex:25`) says the ledger "distinguishes constitutive choices, conditional deductions, exclusions and microscopic obligations".
- `PARAMETER_LEDGER.json` rows are unkeyed 5-element lists. Table 2 merges deductions and exclusions into one column.
- Nothing marks which entries were **calibrated to an observable**: S2 κ=5/2 is fitted to a test mass; P3-C's five exponents to GR clocks; P3-H to optical thinning; P3-N to the 7/4 coefficient. Nothing marks which entries remain out-of-sample tests, although the section is titled "Parameter versus observable".
- **Fix:** add keyed fields (`class` ∈ {stipulated, conditional deduction, exclusion, P4 obligation}, `calibrated_to`, `out_of_sample`), or soften the abstract.

## 3. Non-blocking notes

- **N1 — J1738 budget sign.**
  - Freire et al. report Ṗ_b^D = Ṗ_b^xs − Ṗ_b^Ġ = +1.9 (+3.8, −3.7) fs/s. I confirmed this against the PDF text near eq. 13–14, alongside Ṗ_b^GR = −27.7 (+1.5, −1.9).
  - Freire et al. note that dipolar emission must *increase* decay, i.e. it is negative.
  - The envelope (1.9 + 1.96×3.8)/27.7 ≈ 0.34 adds the mean and uses the wrong-side error bar. A signed one-sided allowance is (1.96×3.7 − 1.9)/27.7 ≈ 0.19.
  - 0.34 is conservative, so this is not an overclaim. But "positive envelope" mislabels it, and the GR-prediction uncertainty is not propagated.
  - Similarly, Weisberg–Huang support about 0.0014, versus the illustrative 0.002.
- **N2 — Pre-arrival percentages are plus-polarization only.**
  - Unstated at `manuscript.tex:161` and in Fig. 4c.
  - The cross polarization gives 15.3/13.4/11.0% at t<r and 11.5/7.9/6.9% at t<r−σ, so the embedded review's "drop within one σ" holds only for plus. At t<r−3σ, cross gives 3.21/1.78/1.21%.
  - The quoted 1.17 is 1.165 rounded.
  - The "≈ inverse-square" falloff refers to the *fraction*; the absolute precursor goes roughly as r^−2.9, consistent with a near-zone term.
- **N3 — S2 exclusion is shown only at c_s=c (`manuscript.tex:66`).**
  - The general statement in the abstract is true but not derived. Matching the ν-dependence for all ν needs χ = c²/c_s² = −13, which is impossible.
  - κ=5/2 leaves a (κ+1)=7/2 preferred-frame term for any χ.
  - Adding one line would close this.
- **N4 — Hand-typed computed numbers.**
  - `FP-heavy`/`FP-tachyon` (14, −16) and the c₁₃ endpoints are typed into `OBSERVATIONAL_INPUTS.json`, and `NUMBER_PROVENANCE` labels them "explicit literature input", instead of being selected from `verification_summary.json`.
  - `render_figures.py:37` hard-codes −1/6, 1 and 4/3 for Fig. 2b.
  - The values are correct, but this contradicts `appendices.tex:44`.
- **N5 — An engine disagreement is unrecorded.**
  - The earlier `wolfram_results.json` (source 8fa77d3…) gave `t1.angular*` = 16π for all three channels; the correct values are 32π/5, 32π/5 and 16π/5. It was fixed by editing `verify_wolfram.wl` (→ 9e8e538…).
  - Under M1, that disagreement is a finding. `VERIFICATION_RUNS.json` lists successes only.
  - Superseded files (`comparison.json` with 44 unresolved, `sympy_results.json` with `complete:false`, three `supplement_wolfram*` variants) sit in `calculations/results/`. `REPRODUCIBILITY.md` says such attempts live in scratch.
- **N6 — Figures.**
  - Fig. 3a: the legend overlaps the "Unmatched/Cavity" bar.
  - Fig. 5a: the annotation box covers the MICROSCOPE knee, and the legend hides both plateaus.
  - Fig. 4d: a truncated-baseline bar chart (starting at 0.97) visually exaggerates 0.3–2% differences.
  - The Fig. 4 caption mentions stored energy, but no panel shows it.
  - Fig. 2a labels "S2: 0/1/2" with no κ_sub, ν=4/25 or χ=1 explanation.
  - Fig. 1 sits alone on a mostly blank page, and Table 2 strands one row before a page break.
- **N7 — Tables 1–2 contain raw ASCII math.** Examples: `u=-Phi/c^2`, `d tau/dt`, `m1 m2/M^2`, `alpha_A/alpha_0=1-2s_A`, `kappa_sub`, `hbar`, `Nordstrom`, `M L^0 T^-1 Θ^-2`.
- **N8 — Residual symbol collisions (N3 not fully closed).**
  - u is the potential (Eq. 2) but also the face displacement u̇ (Eq. 39) and u₁, u₂.
  - n is the optical index, the harmonic index and the exponents n_ε; n is absent from Table 1.
  - D is the relative-action coefficient and also the dipole **D**; the registry symbol `D` is dimensionless.
  - 𝒜 is the TT kernel, A the coefficient and 𝒜_Y the Yukawa transfer.
- **N9 — Missing primary citations.** Fierz–Pauli 1939, Nordström 1913, Einstein–Infeld–Hoffmann 1938 (EIH is currently attached to Deser 1970), van Dam–Veltman/Zakharov, Will (PPN and sensitivities) and Jacobson–Mattingly. Peters–Mathews is checked bibliographically only.
- **N10 — Headline count.** About 2,060 of the 2,505 records are dimension-exponent components drawn from a shared registry. README and AUTHOR_REPORT should report the counts per layer.
- **N11 — Protected note differs from its pin.**
  - In the working tree, `docs/notes/paper4_…_2026-11-30.md` has sha 45dfc050…; the pin is b85a1ea9…. It was modified 23:39:43, after the checkpoint and before the manifest.
  - The package correctly snapshots the committed blob, but should record the delta (the same pattern as frozen N5).
- **N12 — Massless trace detuning.** It uses the (nn, sh, pt) sub-block. This is legitimate: residual transverse diffeomorphisms survive a₄≠1 and the trace source is invariant under them. The text should state this gauge choice, since `manuscript.tex` elsewhere stresses not dropping fields.

## 4. Independent verification table

| Quantity | Paper 3 value | My recomputation (method) | Status |
|---|---|---|---|
| Slab EL; λ_H; U₁₂; F_H/F_N | Eqs. 15–16 | Same (hand variation and interaction energy) | ✓ |
| S1 parent ablation, √→⁴√ (SymPy + Wolfram) | — | charge 1−v²/4c², B=−1/4, ratio −(m₁²+7m₁m₂+m₂²)/(24M²) in **both** engines | ✓ B1 source wiring fixed |
| S1 quadratic-vertex ablation | — | D=−1/2, ratio −1/3 | ✓ propagates |
| Kernel O(ε) ablation | — | Only `kernel.inverse` changes | ✗ (B1) |
| S1 A, B, C, D; ratio; γ, β | (1−3ν)/8, −(1−ν)/2, ν/2, 0; −1/6; −1, 1/2 | Same (hand) | ✓ |
| S2 at ν=4/25, κ=5/2 | 0.6267 | 0.626667; general fit needs χ=−13 | ✓ (N3) |
| Boost ΔL_w | Eq. 10 | Same (hand) | ✓ |
| (4A+2B+C+D)/3 | Eq. 7 | Orbit integration: 1.3303, 0.6665, 0.3333, 0.3334, 0.1333 vs 4/3, 2/3, 1/3, 1/3, 0.1333 | ✓ |
| FP poles, multiplicity, trace residue (m₂²=0.9, 1, 1.1) | 14 / 2×5 / −16; residues negative | 14(×1), 2(×5), −16(×1); residues −300, 0, −300 (exact fractions, own construction) | ✓ |
| vDVZ weights; light ratio; γ | −1/2, −1/3; 3/4; 1/2 | Same (hand) | ✓ |
| T1 λ_a; 𝒩; point ratios; finite ratios | (0,0,½,½,⅔); (1,1,½); 0.810874/0.380363; 1.13295/0.583185 | Same; K_div/K=0.3; analytic 1.13230/0.58275 | ✓ |
| Midpoint k; form-factor ratio | 0.200167; 0.995736 | 4·tan(0.05)=0.200167; 0.995734 | ✓ |
| FJ α₂ published − compact | 0 | 0 (own SymPy, form read from gr-qc/0509083 eq. 11) | ✓ |
| Aether zero surfaces; degenerate branch | Eq. 30 | Same; c₁₃=c₁₄=0 | ✓ |
| Generic point α₁, α₂, s₂−1 | −1/7, −0.2098369, 0.06600358 | Same | ✓ |
| c₁₃ endpoints | [−2e−15, 1.4e−15]; −4e−15 | Same | ✓ |
| β₁, β₂, linear coeff, p_H, c₁ | 7.53553, 42.6551, 13.0711, 1.99061, 3.78553 | Same | ✓ |
| Lock tolerance; bare/loaded − 1 | 3.767767e−15; 0.4599208 | 1e−15/α_H; same | ✓ |
| Clock exponents; α_em slope | −α, −α, α/2, α/2, −3α/2; −2 | Same (hand) | ✓ |
| Kepler–Bessel coefficients | Eq. 34 | Mean-anomaly quadrature residual ≤ 1.6e−26 | ✓ |
| ⟨I⃛:I⃛⟩/(32F) at e=0.6171334; scalar quad | 1.000000; f/6 | 1.0000000…; G_s/30 vs G/5 | ✓ |
| Dipole per fδ² (B1913 / J1738) | 8090.424 / 37198.16 | 8090.59 / 37198.9 (closed form; Δ≈2e−5 from constants) | ✓ |
| Monopole per fb² | 0.01471647 / 9.03125e−15 | 0.01471647 / 9.03126e−15 | ✓ |
| Binary limits | 2.47206e−7, 6.18015e−8, 9.14024e−6, 2.28506e−6 | Same | ✓ (N1) |
| MICROSCOPE envelope; T3a | 6.882e−15; 3.441e−12 | Same | ✓ |
| Cassini envelope; f | 6.608e−5; 3.304e−5 | Same | ✓ |
| T3b γ, β, ℛ | 1−2f, 1−f²/2, 1−4f/3+f²/6 | Same (DEF β₀=−α₀²) | ✓ |
| Pre-arrival, t<r and t<r−3σ | 26.01/22.42/21.08; 3.29/1.81/1.17 % | Same from frozen history, **plus pol. only** | ✓ (N2) |
| FP 14/−16 vs frozen record (B1 adjudication) | Superseded alternative numbers | Consistent with frozen independent review | ✓ |
| Dimensions | 148 + 3 invalid | Own evaluator: 148 compatible, exactly the 3 controls fail | ✓ |
| Stage 2 display inventory | 8 mapped | 8/8 hashes match; source has exactly 8 `\[ \]` blocks | ✓ |
| Evidence snapshot | 339 immutable | 339/339 byte-identical to `e3c81cde` blobs | ✓ |
| Release archive | sha 2fd62a95… | Matches STANDALONE_RESULT; no `_scratch` | ✓ |
| Literature | as in LITERATURE.md | Lange 14(11)e−9; Moore–Nelson 2e−15; Shao 1.6e−9 (95%); Lee 38.6 μm; Touboul −1.5±2.3±1.5 (1σ); Weisberg–Huang 0.9983±0.0016, 1.438/1.390; GW170817 [−3e−15, +7e−16]; Freire Ṗ^D=+1.9(+3.8,−3.7). All fetched from primary sources; Cassini from memory only | ✓ (N1) |

My scratch scripts and outputs are in `/tmp/p3ref/` (`fp5.py`, `apsis2.py`, `binary.py`, `aether.py`, `kep.py`, `pm.py`, `k_abl.py`, `w_abl.wl`) and `/tmp/p3audit/s1_*.py`. One disclosure: `/tmp/p3audit` already existed with files from an earlier session, and I added my SymPy ablation copies there.

## 5. Read-only confirmation

I modified, created or deleted no file in `/var/projects/toy_physics`. A SHA-256 snapshot of all 506 non-scratch package files and `git status --porcelain`, taken at the start and the end of the audit, are identical. No new files appeared under the package `_scratch/`. All computation ran in memory or under `/tmp`. No historical guarded run was replayed. I did not touch Papers 1 and 2, R4 or R3.
