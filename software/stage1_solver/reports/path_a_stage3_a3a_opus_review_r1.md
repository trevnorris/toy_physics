**Path A Stage A3a (Fork A) review: VERDICT: REVISE.** The physics checks out under my own independent rebuild, but one honesty problem in how the reports describe the failed Wolfram run blocks clearance. I modified nothing in the repo. All my scripts and their outputs are in `/var/projects/_review_scratch/a3a-claude/`.

## 1. Baseline, manifest and guard integrity — passes
- `HEAD == c7ed4d062c31…`. The `--diff-filter=MD` diff and `git diff --cached` are both empty, and they still were at the end of the review.
- The manifest hashes to `3488a43c…aad6`, matching the `.sha256` file. I re-hashed all 256 indexed files and 612 guard receipts: 0 mismatches, 0 missing. `r3_spectrum.json` is `b9c02ece…`, matching Stage A1.
- All 68 runs: `limitsVerified` is true, swap max is `"0"`, sampled swap peak is 0, `RuntimeMaxUSec` is `infinity`, and no deadlines were set. The 26 pre-launch refusals are listed separately.
- The 7 authorized stops (6 early R2b2 workers plus `conformal_gap`) all show exit 143 with the child killed by SIGTERM. That the user authorized them is stated in the manifest; I can't verify it from the files.
- `admitted_checks_wolfram` exited 2. Its stdout has the 4 messages (three `NIntegrate::ncvb` plus `General::stop`) and 5 `::` lines. The other 7 Wolfram runs have 0 `::` lines.
- All 8 Wolfram runs used `pids.max == 64` and ran one at a time with no overlapping windows.
- None of the 6 original/continuation file pairs share a row; each continuation file has exactly one extra `resume_inputs` header row. No `assert` appears in any A3a `.py` file.

## 2. Form factors and Pöschl–Teller maths — passes
- **Form-factor table:** I re-derived it from the Codello–Zanusso heat-kernel form factors, rewritten in the Weyl/R² basis. The scalar `F_W` and `F_R(ξ)` match exactly, and the small-u limits for Dirac and Maxwell give 1/120 : 1/20 : 1/10 with zero R² term. The Einstein coefficients 1/6−ξ, 1/3 and −2/3 check out.
- **Dimensions:** confirmed.
- **Pöschl–Teller well:**
  - Bound states are {0}, {0,3} and {0,5,8}.
  - Each continuum term integrates to −1 state, so the state count is conserved.
  - The heat identity `−e^{−s b_j} erfc(j√s)` holds to 4e-28 by direct quadrature, and the leading term is `ν(ν+1)κ√(s/π)`.
  - Direct momentum-quadrature checks of `π log(j+√a)` at complex arguments hold to 8e-26.
  - B and C converge as Λ_heal grows (C = 0.035245, 0.037179, 0.037373 at L = 10, 100, 1000).
  - The Einstein coefficient grows linearly: measured slopes 0.390524, 1.171572, 2.343139 against predicted 0.390524, 1.171573, 2.343146, with an O(1) remainder that stays stable.
- **Closed-form vs direct quadrature at z = 40+8i:** my direct quadrature reproduces their closed-form C and B for (ν,L) = (1,1), (2,2), (3,5) to about 20 digits.

## 3. Heavy scalar, bilayer and Pöschl–Teller poles — passes
- **Scalaron onset:** m/κ = 0.32781874108508897 (R2b2) and 0.25198977414056241 (R2b3), both inside the reported brackets.
- **Gap pole at m=1:** z = 1.9221794113415581 with residue +6.4707614747913970, matching Wolfram to ~30 digits.
- **Finite bilayer:**
  - Root for ε=0.1, N=2 is 8.51340270062555 + 0.84169548066089i.
  - My own winding count in a radius-200 half-disk confirms the first spin-0 pole at N = 2 (R2b2, ε=0.1), 4 (R2b2, ε=0.01), 2 (R2b3, ε=0.1) and 3 (R2b3, ε=0.01).
- **Conformal bound:** B(0)/h = −1/1080 exactly. The angular weights are positive. For N=20, ε=0.1 the upper bound is −0.34925040564159308.
- **Pöschl–Teller roots:** the ν=2, L=1 roots are reproduced for both bound-only (12.43677+3.35188i) and full excess (12.62158+2.73526i).
- **Pöschl–Teller counts in the R=200 box** (my winding): (2,1,E)=1, (2,2,B/E)=0, (2,5,E)=0, (3,1,E)=2, (3,2,E)=1, (3,5,B/E)=0.
- **Where the PT poles go:** following the poles continuously in Λ_heal, every pole that disappears hits the real axis (the cut) at Re z ≈ 15–35, around Λ_heal ≈ 1.4–2.09. So the zeros at L=2 and L=5 come from poles dropping through the cut, not from leaving the R=200 box. The reports call these box counts and do not claim global absence for PT, which is correct: there is no global certificate for PT.

## 4. Composite dissolution and response — passes
- The window decomposition identity holds pointwise, and both weights are non-negative for r ≤ 1.
- **Global check at r = 0.05:** all 6 population/window pairs give winding 0 in both channels out to |z| = 10⁶, with no sign change on the Euclidean axis. This agrees with `composite_global`.
- **Complex-onset brackets:** for all 6 brackets, the count is 0 at the lower end and 1 at the upper end. Tracking the poles confirms they are born on the cut. The Mix2 R2b2 pole sits at Im z ≈ 5e-4 at r = 0.6812, and the Mix1 R2b3 pole at ≈ 1.2e-4 at r = 0.2568.
- **Euclidean bracket (PathB R2b2):** at r = 0.8828125 there is a complex pair at −6.0691 ± 1.3800i; at r = 0.8837890625 there are two real roots near −5.45 and −7.2275.
- **Response:** the largest |γ−1| at r = 1000 is 1.6242e-6 (Mix1 R2b3). The largest cut–Bromwich difference is 3.0329e-13, and the largest Stehfest–de Hoog difference is 2.83e-9.

## Blocking finding
**B1 — The reports overstate how fully the failed Wolfram run was replaced.**
- `path_a_stage3_a3a.md:17` says "The replacement used analytic angular primitives". `methods.md:55` says "Fresh mixed-population checks use log primitives". Both suggest the failed check was replaced.
- In fact the clean replacement run (`wolfram_analytic`, from `validation.wl`) only redoes the mixed-population spot values.
- The Wolfram side of the following still comes only from the exit-2, 4-message run (`checks_wolfram.jsonl`):
  - the six form-factor residuals (`methods.md:11` links that file as "Wolfram residuals" with no warning);
  - the scalaron square completion;
  - the continuum-log derivative;
  - the heavy and bilayer spot values that `path_a_stage3_a3a_compare.py:34` feeds into the `finite_difference` rows of `comparison.jsonl`.
- Neither report says that the manifest records `stageComplete: false` and `strictZeroMessageHistory: false`.
- The values themselves are correct: the transcript shows the messages appeared after the heavy and bilayer lines, and I reproduced both spots at z = 2+3i to 22 digits. But the claimed clean dual-engine status of these checks is overstated.
- Fix: state this at each citation and in the one-pager, or rerun those objects in a clean Wolfram run.

## Non-blocking notes
- **N1:** `path_a_stage3_a3a_response.py:88` writes a hand-typed `negative_t_minus_one=0` into every `retarded` row. That vanishing is an argument from analyticity (`methods.md:49`), not a measurement. The field should be removed or labelled as analytic, and the one-pager sentence at line 15 should say it is analytic.
- **N2:** The one-pager's "Raising the ratio first introduces…" (line 3) needs the qualifier "on the stipulated ratio grid and bisection" that `methods.md:43` already has. Also, two displayed R2b3 upper bracket ends are rounded inward (0.2960937 vs 0.29609375; 0.2570312 vs 0.25703125).
- **N3:** The box counts start at Im z = 10⁻³. Newborn composite poles sit below that floor, as shown in section 4. The one-pager's "In the R = 200 box" should mention the floor.
- **N4 (figure):** All six panels are legible, with no clipping, and match the data.
  - In panel B, the ε=0.1 R2b2 and R2b3 traces are identical, so the R2b3 line is invisible.
  - Panel E shows R2b2 only, while the quoted 1.62e-6 is an R2b3 value.
  - Panel F's axis has no units (c/(hΛ³)).
- **N5:** The headline and the negative-time sentence are fixed text in `path_a_stage3_a3a_report.py`; the script fills in other numbers from the data but does not generate these from it.

VERDICT: REVISE
