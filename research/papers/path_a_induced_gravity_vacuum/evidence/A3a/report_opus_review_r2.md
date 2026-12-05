# Path A Stage A3a (Fork A): Round 2 audit

**Result: CLEAR.** The blocking finding B1 and notes N1–N5 are all closed, and I found no regressions. I did not modify, stage or commit any file. HEAD, the diff and the manifest hash were the same at the end of the review as at the start.

## 1. Preservation, manifest and guard checks: pass
- **Repository state:** HEAD is `c7ed4d062c31…`. The `--diff-filter=MD` diff and `git diff --cached` are both empty.
- **Manifest:** it hashes to `a70a5b9d…79beb8`, which matches the `.sha256` file.
  - I re-hashed all 319 indexed payload files and 651 guard receipts and references: 0 mismatches, 0 missing.
  - The seal-run stdout digest `fc10653d…` matches the prepared payload.
- **Nothing replayed:**
  - All 68 prior run records in the new manifest are identical to those in the archived Round 1 manifest (`3488a43c…`, which still matches its own `.sha256`).
  - All 913 hash references in the archived manifest still match, except the three files that were meant to be revised: the two reports and the PNG.
  - The archived copies of those three under `_pre_r1/` match their original hashes.
  - The 68 run directories hold 612 files, and every one is hash-indexed.
  - No prior artifact was changed or dropped.
- **The 4 new runs (72 total)** are `checks_clean_wolfram`, `compare_clean`, `figure_clean` and `seal_clean`. All exited 0.
- **Guard limits, all 72 runs:**
  - `limitsVerified` is true.
  - `memory.swap.max` is `"0"` and `sampledSwapHWMBytes` is 0.
  - `RuntimeMaxUSec` is `infinity`.
  - No wall, inactivity or CPU deadline was set.
- **Wolfram runs:**
  - All 9 used `tasksMax`/`pids.max` = 64. The other 63 runs used 32; the 64 requirement applies to the Wolfram runs.
  - The 9 sample windows are strictly in sequence with no overlap.
  - `checks_clean_wolfram` has 0 `::` lines in stdout, stderr and every receipt, and its kernel message count is 0.
- **No `assert`:** none appears in any of the 40 Stage A3a `.py` files.

## 2. B1: closed
- **The new Wolfram script computes the four items.** `path_a_stage3_a3a_checks_clean.wl` builds the six BV residuals as `Factor[weights.angular − bv]`. It derives the scalaron square completion with `Solve`/`Factor`, and checks the continuum log by differentiating its primitive and taking the limit at infinity. It evaluates the two spots at z = 2+3i from its own analytic angular moments. It prints each object first and only exits non-zero afterwards if there were messages.
- **Results:**
  - The six residuals are `[0,0,0,0,0,0]`.
  - The square remainder, primitive residual and log residual are all 0.
  - `compare_clean` gives symbolic differences of 0 against the sealed SymPy rows.
  - The six spot differences have a maximum of 4.2949e-53 (bilayer H₂), against a tolerance of 1e-50.
- **No active citation depends on the exit-2 run.**
  - The 5.50e-22 finite-well claim at `methods.md:29` comes from the archived `comparison.jsonl` `above_threshold_difference` rows.
  - `compare.py` builds those rows from `validation_wolfram`, written by the clean `wolfram_analytic` run with 0 `::` lines, not from `checks_wolfram`.
- **Disclosure is in both reports.**
  - `path_a_stage3_a3a.md:11` and `:17` cite the clean files and name `admitted_checks_wolfram`, exit 2, 4 messages, 5 `::` lines, `strictZeroMessageHistory: false`, `stageComplete: false` and `scientificCalculationsComplete: true`.
  - `methods.md:57` does the same, and also notes that the archived `finite_difference` rows used the exit-2 run.
  - The four messages are three `NIntegrate::ncvb` plus `General::stop`; the fifth `::` line is the kernel-messages JSON row. This matches the manifest.

## 3. N1–N5: closed
- **N1 (negative times):** `path_a_stage3_a3a.md:15` states vanishing for t < 0 as an analytic result. `methods.md:51` says the `negative_t_minus_one = 0` field records that analytic property and that numerical work covered positive times only. The raw data has 6 wavenumbers and t ∈ {1, 3}, and the field is 0 in every row. The cut–Bromwich maximum is 3.0329e-13 (Mix2 R2b3, k = 1, t = 3).
- **N2 (brackets):** the qualifier is at `.md:3`. All 12 table brackets match the exact rational endpoints in the six `transition_*.jsonl` files, for example 189/640–379/1280 = 0.2953125–0.29609375 and 41/160–329/1280 = 0.25625–0.25703125.
- **N3 (box floor):** `.md:13` now says "R = 200 box with floor Im z / κ² ≥ 10⁻³". The integer onsets 2/4 (R2b2) and 2/3 (R2b3) match `onsets_bilayer.jsonl`.
- **N4 (figure):** I looked at the PNG directly (2695×1417, sha `fd77c0f8…`, matching the manifest).
  - Panel B's legend reads "ε = 0.1, R2b2 & R2b3 (coincident)". The `measure` rows are identical for both windows: (1,0) (2,1) (3,2) (5,4) (10,7) (20,7) (50,7).
  - Panel E draws both windows for each population. Its top R2b3 point at r = 1000 matches |γ−1| = 1.6242e-6 (Mix1 R2b3).
  - Panel F's axis is labelled `[c/(hΛ_grav³)]`. All 12 plotted values match the raw `bromwich`/`cut` rows to 4 decimal places.
  - Panels C and D match the PT counts and the bracket midpoints.
  - Nothing is clipped and no labels or legends overlap.
- **N5 (provenance):** `methods.md:65–69` says which numbers the generator filled in from data and which statements are hand-written interpretation, and it links `path_a_stage3_a3a_opus_review_r1.md`. All 5 links in the one-page report and all 47 in the methods report resolve. Comparing the old and new reports word by word found only the intended edits, no new claims and no regressions.

## Remaining findings
**Blocking:** none.

**Non-blocking notes:**
- **R2-N1:** `path_a_stage3_a3a.md:11` gives "within 4.30 × 10⁻⁵³", but the measured value is 4.2949e-53. Rounded correctly it is 4.29; `methods.md:21` gives 4.295 × 10⁻⁵³. Rounding up still gives a valid upper bound, so this is cosmetic.
- **R2-N2:** `path_a_stage3_a3a.md:8` shows "0.2562500" with padding zeros. Every other cell gives the shortest exact decimal (0.25625). Cosmetic.
- **R2-N3:** `path_a_stage3_a3a_compare_clean.py:51` checks z, n and ξ between the two engines but not that the mass lists match. Agreement at 1e-53 rules out a mismatch here; a future version should check it directly.
- **R2-N4:** the `negative_t_minus_one` field is still a hard-coded constant in `path_a_stage3_a3a_response.py:88`. It is correctly kept as-is because nothing was re-run, and it is now documented as analytic. A future run should rename it or drop it.
- **R2-N5 (figure, cosmetic):** the Panel E title writes "rcomp" in plain text while Panel F uses the typeset r_comp. Panel F's spin colours reuse the PathB and Mix1 colours from Panels D and E.

VERDICT: CLEAR
