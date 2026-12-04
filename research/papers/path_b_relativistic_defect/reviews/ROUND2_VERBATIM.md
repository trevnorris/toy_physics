# Paper 5, Round 2 audit (`research/papers/path_b_relativistic_defect/`, uncommitted, baseline `bd6919ee`)

## Verdict: **`SCOPED CLEAR`**

**0 blocking findings.** Both Round 1 blockers (B1, B2) are closed, and so are all ten non-blocking notes (N1–N10). The B2 derivations are real: each new row changes when I alter the computation behind it. I found no physics error. Six non-blocking notes remain. One of them, N1-R2, is a small defect introduced in this revision and is worth fixing before commit. It doesn't affect any computed residual or claim.

**The scope is the one Round 1 anticipated:** a classical covariant scalar–Maxwell parent, with `G_ind` supplied, in the effective-theory regime `E/(ħc) ≪ Λ`, using saved B1–B3 data only. It excludes:
- asymptotic ℓ≥1 stability and Love numbers;
- live Einstein two-body dynamics and self-generated gravitomagnetism;
- higher-order fixed-endpoint delay coefficients and the spatial 1/ρ³ coefficient as measurements;
- the Path A form factor and vacuum relaxation, draining-mouth attraction, paused R4 and blind R3;
- dual-EM parent equivalence and variation of throat geometry, which are now disclosed as not done.

## Round 1 dispositions, checked against the files

| Item | What I verified on disk | Status |
|---|---|---|
| **B1** | **Ledger row:** `P5-Path-B-disposition` names `P4-Path-B-defect`, `P4` and `P4-probe-rim`. It records conditional discharge of confinement, inertia and support stress; `s_cov=-1/2` fixed by assumed covariance; ordinary Maxwell replacing the dual-EM premise; unvaried throat geometry; non-discriminating 2PN; untouched blind R3; and open ℓ≥1 stability.<br>**Inherited rows:** rows 0–53 equal Paper 4's ledger both as parsed objects and as a byte-exact text prefix. `inherited_source_sha256` is `e1b7c6ce…`, which matches.<br>**Manuscript:** `manuscript.tex:32` (§1) discloses both departures. `alpha=0.010` is glossed in `P5-parent`. | **Closed** |
| **B2** | **Optics:** both engines compute u₁ by the Binet Green integral, then differentiate the incoming and outgoing roots implicitly. Both emit `2*S - 1/S` (SymPy also emits ∂ₘΔφ = 2(2S²−1)/(S√(S²−1)) and ∂_bΔφ = −2/√(S²−1)).<br>**Eq. (10):** both engines expand φ_ext to O(g²), take −∂_z, shell-average over μ, and combine α, `Q̂_net` and `E_rest`.<br>**Gravity pair:** both engines build Christoffels, Ricci and mixed Einstein tensors from the metric, then solve for m′ and ν′ (TOV form). ε and p_r come from the matter metric variation 2g ∂L/∂g − L, and all four curved radial EL equations use the √−g weight. All match Eqs. (23)–(24) as printed, including the sign of the `a` source.<br>**Eq. (25):** the ADM first law is evidence-only in `EQUATIONS.json`, and the validator checks that.<br>**Reclassification:** the eight supplied-form rows plus `Shapiro-endpoint-chain` are structural (10 in total), and `surface-Paper4` is gone.<br>**Counts:** 157 = 137 positive (67 algebraic + 60 paired-value + 10 dimensional) + 10 structural + 10 negative. The six closed-form comparisons and ten protocol controls are separate, not part of the 157. The same figures appear in `verification_summary.json`, `EQUATIONS.json`, `CLAIM_EVIDENCE.*`, `REPRODUCIBILITY.md`, `AUTHOR_REPORT.md` and `calculations/README.md`. | **Closed** |
| N1 | **Quadrature control:** `bad-quadrature-lapse-factor` divides out √F(r₀) on the already-solved trajectory. c1 moves from 11.86294 to 43.80038 (Δ = 31.937) identically in both engines.<br>**Saved-data control:** `bad-saved-dropped-Coulomb-tail` moves the energy-sum residual from 4.3e-17 to 1.32e-3.<br>**Closed-form comparisons:** all six pass at tolerance 1e-27, with actual errors from 3.1e-32 down to 6.4e-35. The errors match to 20 digits across engines because both carry the same O(ε²) finite-difference truncation. | Closed |
| N2 | Text says "the 10⁻¹¹ level, up to 1.36×10⁻¹¹". The six saved virial residuals are 5.0e-12 to 1.357e-11, so this is accurate (see N2-R2). | Closed |
| N3 | Text gives exact 14.63553 against fitted 14.60903 and −0.18%; I recomputed −0.1811%. Fig. 8C is retitled and has a dotted exact Eq. (16) overlay. | Closed |
| N4 | §4.2 and Fig. 3 give 3533, 1961 and 1144 ppm at R = 24/48/96, h = 0.3, g = 1e-4. These are curved-boundary, charged-minus-neutral `y[0]` values; I checked the pointers. | Closed |
| N5 | I rendered Figs. 1, 3, 5, 6 and 8 and looked at them. Each fix is present: Fig. 1 returned branch as purple ×; Fig. 3 legend no longer covers a curve; Fig. 5B markers offset ±0.045 with a legend; Fig. 6A uses purple/green. `VISUAL_REVIEW.json` pins the PDF and all 8 figure hashes, and its descriptions are accurate. | Closed |
| N6 | §6.1 (`manuscript.tex:190`) states the MTW/Wald Ricci formula. It matches the gravity scripts, and the EH sign `−c⁴R/16πG` is correct for (+,−,−,−). | Closed |
| N7 | The `η_w=1` qualifier is on the 0.715 fission threshold; `alpha=0.010` is used; draining mouths and the throat sector are glossed; `{Maxwell}` is protected in all three bib titles. | Closed |
| N8 | There are 101 macros (13 new). I re-extracted every new one by JSON pointer and checked what it means:<br>• Komar 7.24e-12 is the high-EM maximum over six states;<br>• `count_matching` gives 54 probes;<br>• grazing range 2–12; R = 35/50/70;<br>• J×B −3.475085e-3 / +3.559493e-3 (s = ±1);<br>• `endpoint-exact-c1` is `checks/32` = `endpoint-c1-32`.<br>I also checked rounding of all 101 independently. | Closed |
| N9 | `build/manuscript.log` is ignored via `.gitignore:10 *.log`. `OUTPUT_HASHES.json` tags it `"storage":"release_only_regenerated"`, and `REPRODUCIBILITY.md` documents it. `__pycache__` is excluded from the zip. | Closed |
| N10 | The exact "AI-assisted independent technical review, not external peer review" wording is in `REPRODUCIBILITY.md`, `AUTHOR_REPORT.md` and `ROUND1_DISPOSITION.md`. `.tex` sources contain no review/model words (REVISE, SCOPED CLEAR, Claude, Opus, AI-assisted); the validator's banned-term check passes. | Closed |

## Blocking findings
**0.**

## Non-blocking notes
- **N1-R2 (new in Round 2) — the Wolfram leg silently drops intermediate objects for the new B2 rows.**
  - **Cause:** calls of the form `AssociateTo[objects, k1->v1, k2->v2]` take three arguments, so Wolfram rejects them (`AssociateTo::argrx`, visible in the recorded `*_wolfram.wl.stdout`) and the run still exits 0. The fix is a list form: `AssociateTo[objects, {k1->v1, k2->v2}]`.
  - **What is missing:** the Wolfram JSONs lack `angle_dm/db_from_roots`, `Gauss-Ez2-shell(-mean)`, `mass_rhs`/`lapse_rhs` and `epsilon/pr_from_metric_variation`.
  - **Impact:** residuals and claims are unaffected, because each emit uses the variables computed before the failed call. But the Wolfram side of the key new derivations shows only a residual of 0, while `REPRODUCIBILITY.md` says "raw engine operands are emitted".
  - **Also:** the runner doesn't flag kernel messages. Quadrature runs likewise print unrecorded `NIntegrate::precw` warnings; the agreement is unaffected (~1e-62 relative).
- **N2-R2 — the new prose value `1.36×10⁻¹¹` (`manuscript.tex:99`) is hardcoded.** It isn't in `NUMBER_PROVENANCE.prose_measurements` or a macro, although its value is correct (`saved-secondary_neutral-virial` = 1.357e-11).
- **N3-R2 — some positive rows are close to definitional, and the count doesn't show it.**
  - The three `quadrature-fixedb-*-db_dm` rows are zero by construction, because b is fixed by the root condition. They read −3.57e-84 in SymPy and ``0``82`` in Wolfram, yet count as positive Eq. (16) checks.
  - Wolfram `surface-exponent` hand-expands the logarithms (`D[-uu+2uu,uu]/D[-uu-uu,uu]`).
  - 60 of the 137 positive rows are paired values accepted on cross-engine agreement alone. This is disclosed in `calculations/README.md` but not in the headline counts.
- **N4-R2 — "independent" CAS wording.** `P5-endpoint-correction` says "Both independent CAS implementations"; `calculations/README.md` correctly says they share conventions and are not independent empirical proofs.
- **N5-R2 — cosmetic figure points.**
  - Fig. 8C has no legend for the fit-order series (only panel A has one).
  - The Fig. 2B legend overlaps the right end of the charged series; `VISUAL_REVIEW` discloses this.
- **N6-R2 — 35 of 101 macros are defined but unused.** This was already the case in Round 1 (36).

## Independent checks performed
- **Repository state:**
  - HEAD is `bd6919ee…`, with no tracked or staged changes; the package, zip, log and `__pycache__` are untracked or ignored.
  - No B1/B2/B3 producer is imported, and none was re-run.
- **Hashes:**
  - `OUTPUT_HASHES.json`: 605/605 match.
  - `SOURCE_MANIFEST` (517 files, byte-identical to `SOURCE_SELECTION`): every file matches its sha256 and size, is byte-equal to its git blob at `bd6919ee`, and is not a symlink. `evidence/` holds nothing else.
  - Annexed `fields/` chunks: 0 in `evidence/`, 0 in the zip.
- **Release:**
  - Zip sha `facbb47d…` and size 114,593,828 bytes match `RELEASE.json`.
  - All 606 payload hashes inside the zip match, and the zip contains exactly those plus `PAYLOAD_MANIFEST`. 606 = 605 outputs + `OUTPUT_HASHES.json`.
  - `STANDALONE_RESULT.json` records 1150/1150 checks, 20 byte-identical outputs, a fresh 157-row run and no producers. I verified its archive hash but did not re-run it.
  - `VERIFICATION_RUNS.json` has 12/12 serial runs: 2 GiB cap, 0 swap, 64 tasks, `RuntimeMaxUSec=infinity`, null deadlines, and current script/result hashes.
- **Reruns (copy in `/tmp/p5r2`, under the 2 GiB guard):**
  - `validate_package.py`: 1417/1417, with the same check IDs as the committed `VALIDATION.json`.
  - Fresh `run_verification.py`: 157/157 pass, 10/10 protocol controls rejected, 6/6 closed-form comparisons pass, and all 12 engine JSONs byte-identical to the committed results.
  - One guard launch was refused because of a stale reservation that I did not create (the unit didn't exist and its owner was dead). It had cleared by the next check, and I didn't touch the registry, which now reads `{}`.
- **Form ablations (mutated SymPy copies in `/tmp`):** every mutation changes the targeted rows away from 0.

  | Mutation | Rows that change |
  |---|---|
  | Binet forcing 3→2 | `null-Binet-first`, `null-m`, `null-m2`, `endpoint-impact-exact` (=(1−2S²)/3S), `endpoint-claimed-2S`, `fixedb-c1-*` |
  | Drop the incoming root | `endpoint-impact-exact`, `endpoint-claimed-2S`, `fixedb-c1-*` |
  | Use the turning point instead of the endpoint | `endpoint-impact-exact`, `endpoint-claimed-2S`, `Shapiro-endpoint-chain`, `fixedb-c1-*` (all become `zoo`) |
  | Take the O(g) coefficient instead of O(g²) | `Gauss-uniform-field`, `boundary-force` |
  | Evaluate at the pole instead of shell-averaging | `Gauss-uniform-field`, `boundary-force` |
  | Use a flat exterior field | `curved-Gauss`, `Gauss-uniform-field`, `boundary-force`, `Gauss-second-order` |
  | Drop the Q factor | `boundary-force` |
  | Flip the Ricci term sign | `Einstein-mass`, `Einstein-lapse` |
  | Use √−g weight e^{ν−λ} | all four `curved-EL-*` |
  | Replace metric variation with −L | `gravity-epsilon` |

- **Hand derivations:**
  - Eq. (10), from the uniform `−z/4` part of `(z−r)²/(8r)`.
  - ε and p_r against Eq. (23), and the radial equations against Eq. (24).
  - The fixed-b formula `4 asinh√(S²−1) + 2S/√(S²−1)`, both as printed and as the formula the comparator uses.
  - The Ricci formula and EH sign in §6.1.
- **Other:** `manuscript.log` and `.blg` have zero warnings, overfull or underfull boxes, or missing glyphs. The PDF is 14 pages. I rendered and inspected Figs. 1, 2, 3, 5, 6 and 8.

I modified no repository files, made no commits, and re-ran no historical producers. My scratch files, including a 240 MB package copy, are in `/tmp/p5r2/` and can be deleted.
