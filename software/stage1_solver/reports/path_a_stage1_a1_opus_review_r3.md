# Path A Stage A1 (`P4-Path-A-form-factor`): Round 3 referee report

**Verdict: `SCOPED CLEAR`.** Panel F now marks P2 as non-convergent, which closes R2-B1, the last blocking item. R2-N1, N2, N3 and the index part of N4 are closed. No scientific data changed, all 942 original run records are byte-identical, and every listed artifact hash checks out. I found two minor wording issues, R3-N1 and R3-N2 below; neither changes what may be claimed.

## Scope and method

- **Baseline:** `HEAD` is `73289231ef96283fe8917db301374f5c97aece05`, branch `ledger-v3-rebuild`.
- **What I reviewed:** the figure (the full image plus a full-resolution crop of Panel F), `path_a_stage1_a1_round2_figure.py` compared line by line with the Round 1 figure script, `path_a_stage1_a1_round2_seal.py`, the revised `path_a_stage1_a1.md` and `_methods.md`, manifest `2675e186…`, the two archived prior manifests, `seal_audit.json`, `index_unstage_host.json`, and the saved `portal_p2_m*.json` coefficients.
- **What I did not do:** I did not open the three excluded preregistration notes. I modified, staged and committed nothing.
- **Checks I ran:** hashing, parsed and byte-fragment comparisons, and one arithmetic check (P2 doubling exponents) on saved values. I did not recompute any physics.

## R2-B1 (Panel F): CLOSED

- **Title and subtitle:** "F Lorentz-decoupling boundaries / P1 converges; P2 grows with M_PV / (no regulator-independent bound)".
- **Legend:** "P1 PV scan range (convergent)" and "P2 PV scan range (UV-divergent, scan-specific)".
- **Legibility:** at full resolution the three-line title and the legend are legible, with no clipping. The legend does not overlap either band.
- **Label-only change:** the only differences from the Round 1 script are the title/legend strings, the legend font size, the docstring and the stdout label record. Panel F still plots the same saved values.
- **Data unchanged:** `final_figure_data.json` hashes to `fde72387…`. That matches the prior manifest, the current manifest and the `round2_figure_labels` input pin. The figure hashes to `6a95f9b2…`, matching `figure_visual_inspection`.

## R2-N1 to R2-N4

- **R2-N1: CLOSED.** Methods §98 names `path_a_stage1_a1_capped_reports.py` and `path_a_stage1_a1_final_figure.py` as preserved historical generators that are superseded for current prose and labels, and says they "must not be used to overwrite" the reports or figure. The manifest's `round2_revision.R2-N1` says the same.
- **R2-N2: CLOSED.**
  - The Panel B subtitle reads "Coexist with spin-0 growing modes (certified ε=0.1; counted ε=0.01)".
  - The main report says "certified at ε=0.1 and counted at ε=0.01; ε=0.001 remains exploratory". Methods says the ε=0.001 profile is "exploratory only".
- **R2-N3: CLOSED.**
  - Both documents state "local doubling exponent falling from 0.75 to 0.62 across the four prescribed PV pairs", and no longer claim a √ asymptotic.
  - Methods discloses that this trend comes from the Round 2 findings and was not refitted.
  - I recomputed `log2` of successive |d| ratios from `portal_p2_m*.json` (`PV_*_dps60` `speed_coefficient`):
    - M_bulk/Λ = 0: 0.754, 0.671, 0.617.
    - M_bulk/Λ = 0.1: 0.753, 0.670, 0.617.
  - The quoted figures are correct. There is a scope caveat in R3-N1 below.
- **R2-N4: CLOSED for the index.**
  - `git diff --cached` produces 0 lines.
  - `git diff --diff-filter=MD 73289231e…` produces 0 lines, both unstaged and with `--cached`.
  - `git status --porcelain` shows no staged entries.
  - `index_unstage_host.json` records `git reset --quiet HEAD -- <307 paths>` with exit code 0, and identical before/after hash maps. All 307 working files still match those hashes today, with 0 mismatches.
  - The other half of the original R2-N4 is unchanged and remains open as a pre-commit packaging decision, not a review finding:
    - The preservation evidence (the archived manifests, `seal_audit*` and the guard folders) still lives under `_scratch/`, which project policy treats as disposable.
    - The large `.raw.jsonl` data still needs a decision under the transcript and manifest policy.

## Zero replay, run preservation and manifest integrity: VERIFIED

- **Manifest hash:** `path_a_stage1_a1.json` hashes to `2675e186bcc0f513dfcb3a9dd67ad6e77e7ea4443b9909bae62c95f16fc9836a`, and both sidecar files agree.
- **Archived prior manifests:** they hash to `4b0934dd…` (Round 2) and `610a27a2…` (Round 1), as recorded.
- **The 942 original records:**
  - The verbatim `guarded_runs` byte fragment hashes to `216fce61…a9ac` in all three manifests.
  - The parsed arrays are equal to both priors.
  - The Round 1 `revision_guarded_runs` fragment is identical across rounds.
  - These historical fields are unchanged: `launchers`, `run_summary`, `revision_*`, `round1_revision`, `completion`, `initial_prelaunch_pins`, `strict_blindness` and `stop_actions`.
- **Changes against the Round 2 manifest (16,638 → 16,679 artifacts):**
  - 0 removed.
  - Exactly 3 changed: the main report, the methods and the figure.
  - 41 added, all packaging: the `round2_prose_revision` folder, the run receipts and guard folders for the two new runs, and the two new scripts.
  - No scientific data file changed.
- **The two new guarded runs:** `round2_figure_labels` and `round2_seal_audit`. Both have exit code 0, `limitsVerified=true`, swap limit 0 with 0 bytes observed, null wall/CPU/inactivity deadlines, `RuntimeMaxUSec=infinity`, and `scientific_recomputation=false`.
  - The seal script's `finalize` step, which writes the manifest, is not itself a guarded run. It only collects records and hashes files.
- **Full rehash:** using my own loop, I re-hashed 16,679 artifacts plus 1 archive entry (2.29 GB). There were 0 mismatches and 0 missing files, and no preregistration note is among the artifacts.
- **Verdict quotations:**
  - The main report's title and body quote Round 2's literal **`REVISE`** and say clearance is not claimed.
  - Methods §96 quotes both rounds as `REVISE`.
  - The manifest records `literal_verdict: "REVISE"` and `clearance_claimed: false`.
  - There is no premature clearance anywhere; see R3-N2 for one stale title.

## New findings (both non-blocking)

**R3-N1. The P2 exponent range is stated without the mass it applies to.**
- 0.75 → 0.62 holds for M_bulk/Λ = 0 and 0.1. At M_bulk/Λ = 1 it is 0.77 → 0.62. At M_bulk/Λ = 10 it is 1.52 → 0.79.
- The quoted boundary 1.7575e−7 is the M_bulk/Λ = 0.1 case, so the sentence is correct for that case.
- The direction of growth and the non-convergence conclusion hold at all four masses.
- Suggested wording: "(at M_bulk/Λ ≤ 0.1)".

**R3-N2. The methods title is stale.** Line 1 reads "Round 1 verdict `REVISE`", while §96 says Round 1 and Round 2 were both `REVISE`. Suggested title: "Rounds 1–2 verdict `REVISE`".

## Verdict

**`SCOPED CLEAR`**

**Scope:** the capped Path A Stage A1 results as stated in `path_a_stage1_a1.md`, `_methods.md`, `_continuum_pole.md`, `_retarded_domain.md` and figure `6a95f9b2…`, sealed in manifest `2675e186…` at baseline `73289231e`.

**Cleared within that scope:**
- Every Round 1 and Round 2 item: B1, B2 (prose and Panel F), N1–N5, R2-B1, R2-N1, R2-N2, R2-N3, and the index part of R2-N4.
- All six panels, A–F.
- Zero replay, preservation of the 942 records, the two guarded packaging runs, and all 16,679 artifact hashes.

**Excluded from this clearance:**
- Everything the reports themselves place outside the user-authorized cap: pop07–pop15, sharp static r13–r16, the incomplete R=200 count, the unbounded all-population R3 atlas, and the broader bilayer and potential grids.
- Any gate verdict.
- Any regulator-independent P2 bound.
- Any claim about 0PN free fall.
- Commit packaging, which is still undecided (the `_scratch/` evidence and the `.raw.jsonl` data from R2-N4).

**Recommended:** R3-N1 and R3-N2 can be fixed in the packaging pass. Neither is required for this clearance.
