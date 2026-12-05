# Path A Stage A1 (`P4-Path-A-form-factor`): Round 2 referee report

**Verdict: `REVISE`.** One item is still open, and the fix is a single figure label. The prose fixes for B1 and B2 are complete and accurate, and so are N1–N5. Packaging integrity, run preservation and zero-replay all check out. The open item is figure Panel F. It still presents the P2 decoupling "boundary" as a shaded band without saying that P2 does not converge. That is the same misreading B2 was about, now in the figure instead of the prose.

## Scope and method

- **Baseline:** `HEAD` is `73289231ef96283fe8917db301374f5c97aece05`, branch `ledger-v3-rebuild`.
- **What I reviewed:** the four revised reports (`path_a_stage1_a1.md`, `_methods.md`, `_continuum_pole.md`, `_retarded_domain.md`), the revised figure (inspected visually), `path_a_stage1_a1_round1_figure.py`, `path_a_stage1_a1_round1_seal.py`, the re-sealed manifest and the git state.
- **What I did not do:** I did not open the three excluded preregistration notes. I modified, staged and committed nothing. I did not recompute any physics; Round 1 covered that.
- **Checks I ran:** mechanical lookups and hashing only, plus one arithmetic check on the P2 scan values reported in Round 1.
- **Not covered:** the `round1_figure_labels` and `round1_seal_audit` guard folders, apart from the fields the manifest records for them.

## Round 1 findings, item by item

**B1 (capped ε = 0.1 complex search): CLOSED.**
- **Data check:** I walked every `capped_complex_*_ch*.json`. There are exactly 30 `full_H_uncertainty` / `finite_H_error` pairs, and every one equals `"+inf"`:
  - Spin 2: D_m0 = 4, D_m0.1 = 3, Mix1 = 4, Mix2 = 3, PathB = 4.
  - Spin 0: Mix1 = 4, Mix2 = 4, PathB = 4.
  - Pop-D spin 0 has none.
  - This split matches the stated channel list exactly.
- **Main report:** it states the bounds are infinite, that certification is "impossible by construction", that the roots are "30 unresolved upper-half-plane reference roots (candidate growing modes)", and that the seed search is "not exhaustive".
- **Methods:** it adds that the failure "is a limitation of this enclosure, not a measurement of absent continuum poles". It also says finite-reference agreement does not resolve the obstruction.
- **Old wording:** no "0 locally certified" wording remains in any report.
- **Panel E:** the subtitle now reads "30 unresolved reference roots (+inf continuum bound)" (confirmed visually).

**B2 (P2 regulator dependence): CLOSED in the prose, NOT CLOSED in Panel F.**
- **Prose:** both documents now contrast the two portals clearly.
  - P1 converges toward d ≈ 0.0042. The bound |g_bulk| < 4.916456008728304e−7 is tied to PV(160,320) in that convergent sequence.
  - P2 is "power-UV-sensitive and does not converge". Its coefficient grows with M_PV and with Λ_pt/Λ.
  - The P2 figure 1.757498720101166e−7 is stated to be "specific to PV(160,320), not regulator-independent", and "larger UV scales tighten decoupling further" (the direction is correct).
  - The old "tightest … (P2)" headline is gone from the reports.
- **Panel F (blocking, see R2-B1 below):** the subtitle is unchanged ("Four PV pairs; proper-time table retained separately"). It still shows a shaded "P2 PV scan range" band under the title "Lorentz-decoupling boundaries", with nothing to separate P1 from P2.

**N1 (massless R2a ≡ R2b3 under Λ² → 2Λ²): CLOSED and verified.**
- Both documents state the mass sets (0,2,4,6) and (0,1,2,3), the weights (1,−3,3,−1), the rescaling, the nine preparations and that "44 counts conjugate pairs and rescaled duplicates".
- From `r2_labeled_catalogs/`, the physical-sheet poles satisfy R2a z = 2 × R2b3 z (relative tolerance 1e-9) for all nine massless populations. They fail this for every massive population with poles, as expected.
- The per-regulator totals are R2a 16, R2b2 12, R2b3 16, giving 44. Ten of the R2b3 records duplicate R2a records.

**N2 (static potentials coexist with spin-0 growing modes): CLOSED.**
- The Panel B subtitle now reads "Coexist with physical-sheet spin-0 growing modes".
- The main report and methods say the ε = 0.01 counts (3 at R = 50, 6 at R = 100) describe growing modes, and that R = 200 is incomplete.
- There is a minor wording caveat in R2-N2 below.

**N3 (stale "queued" / "must be checked" wording): CLOSED.**
- Neither phrase appears in any report.
- `continuum_pole.md` now cites `r3_local_contour_verify8192_eps0p1_s0_fr_n5.json` with zero kernel messages.
- `retarded_domain.md` now cites `r3_wolfram_sturm.json`. I confirmed that file holds 11.6416075221918159768485916849645515195498894644014… and 6.65731819305369134411218001530020631191797394701807…, which match the displayed constants to every digit shown.
  - The note calls this run the "bilayer verifier" while it checks the R1 Rouché constants. That is accurate about the file, but a reader may find it confusing.

**N4 (`missing_local_coordinate_records`): CLOSED and verified.**
- `r3_scalar_stieltjes.json` lists `Pop-Sxi_xi1over12_m0` three times.
- `r3_real_circles8192_eps{0p1,0p01,0p001}.json` each contain `reused_certificates` holding `Pop-Sxi_xi1over12_m0_FW_root0_certified`.
- `milestone_assessment_1630.json` resolves the coordinate key to `reused_certificates.Pop-Sxi_xi1over12_m0_FW_root0_certified`.
- The methods text describes this correctly, and the stored label was not rewritten.

**N5 (stale index entries and baseline diff): CLOSED for the stale entries; the commit-packaging decision is still open.**
- `git status --short` has no `AM`, `MM` or ` M` entries: 307 entries are `A ` and 40 are `??`.
- `git diff --diff-filter=MD 73289231e…` is empty, both staged and unstaged.
- `index_unstage_host.json` records `git reset HEAD -- <8 paths>`, exit code 0, with the working-file SHA-256 identical before and after.
- See R2-N4 for what still has to be decided before a commit.

**N6 (counts hard-coded in f-strings): CARRIED and widened.** The revised reports are no longer produced by any generator script (see R2-N1).

**N7 (reused cases in the clean `r3_wolfram_sturm` run): no change needed.** The reuse is still disclosed in the methods ("reuses completed dense cases … failed dense attempt remains untouched").

**N8 (massless "0 poles" rely on the IR-dominance argument): no change needed.** The condition is still carried in each catalog's `global_scope` field. It is not addressed in the prose and was not required to be.

## Zero replay, run preservation and manifest integrity: VERIFIED

- **Manifest hash:** SHA-256 of `_measurements/path_a_stage1_a1.json` is `4b0934ddb707bf4db53947bd1a6f63fd0e9f5075bef353adacad4d47d0082045`. Both sidecar files agree.
- **Archived prior manifest:** `_scratch/path_a_stage1_a1/round1_prose_revision/prior/…/path_a_stage1_a1.json` hashes to `610a27a26270a71711fa72586be9648cb783166480a5b386f7b73d8c4fd83af2`, and the new manifest records that same hash for it.
- **Original 942 run records:** the `guarded_runs` array is byte-identical to the prior manifest's (fragment SHA-256 `216fce61…a9ac`, matching the recorded value). It is also equal when parsed. It holds 942 records.
- **Only new top-level keys:** `round1_revision`, `revision_guarded_runs`, `revision_launchers`, `revision_run_summary` and `prior_figure_visual_inspection`.
- **The two new runs:** `round1_figure_labels` and `round1_seal_audit`. Both have exit code 0, `limitsVerified = true`, swap limit 0 with 0 bytes observed, no wall/CPU/inactivity deadlines, and `RuntimeMaxUSec = infinity`. Both are recorded with `scientific_recomputation = false`.
- **Artifact changes:**
  - The prior manifest listed 16,594 artifacts; the new one lists 16,638.
  - Exactly five changed: the four reports and the figure.
  - None were removed.
  - 44 were added: 24 under `_scratch/path_a_stage1_a1`, 18 under `_scratch/s11c` (the guard folders) and 2 scripts.
  - No scientific data file changed.
- **Full rehash:** I re-hashed all 16,638 artifacts plus the one `prior_manifest_archive` entry (2.27 GB): 0 mismatches, 0 missing.
- **No clearance claimed:** the reports and the manifest (`literal_verdict: "REVISE"`, `clearance_claimed: false`) quote Round 1's verdict literally and claim no clearance.

## New findings

### Blocking

**R2-B1. Panel F still presents a non-convergent P2 as a bounded range of decoupling boundaries.**
- **What the panel shows:** the band spans the four prescribed PV pairs. For P2 at M_bulk = 0 it runs from about 3.57e−7 at PV(20,40) down to the PV(160,320) value. The title is "Lorentz-decoupling boundaries", and the band is drawn with the same styling as P1's.
- **Why that misleads:** P2's coefficient grows with M_PV, so the actual boundary at any larger cutoff lies *below* the band, and it has no positive limit. A reader looking at the figure alone would take the band as bracketing the boundary. That is exactly the inference B2 ruled out.
- **Same caveat for P1:** P1's band does not bracket its own limit either. The converged d ≈ 0.0042 gives about 4.88e−7, just below the band's lower edge of 4.916e−7. Even so, "scan range" is defensible for P1 and not for P2.
- **Required fix:** change Panel F's subtitle or legend to say that P2 does not converge in the UV and that its band is specific to the scan. For example: "P1 converges; P2 grows with M_PV (no regulator-independent bound) — bands are scan ranges". This is a label-only change rendered from the saved arrays, using the same mechanism as the Panel B and E fixes.

### Non-blocking

**R2-N1. Old generator scripts keep the superseded wording, and the revised reports have no generator.**
- `path_a_stage1_a1_capped_reports.py` (untracked) still contains "locally certified upper-half-plane poles", "The tightest one-loop portal boundaries … (P2)" and "Regulator dependence is retained".
- `path_a_stage1_a1_final_figure.py` (staged `A`) still contains "certificates cataloged separately".
- The revised `.md` files were edited directly; `round1_seal.py` only hashes them. Re-running the original generator would bring back the text that B1 and B2 removed.
- These scripts are the historical producers, so they should be kept. But the methods or the manifest should say they are superseded for report text and that the current reports are hand-revised. This also widens N6: every count in the reports is now typed by hand.

**R2-N2. The Panel B subtitle applies to all three ε values, but the evidence for each differs.**
- ε = 0.1 has a certified spin-0 pair.
- ε = 0.01 has completed box counts.
- ε = 0.001 has only `r3_complex_probe_eps0p001.json`, which describes itself as "Exploratory coordinate estimates only … neither … certify a continuum root".
- The label errs on the cautious side, but it states growing modes at ε = 0.001 as a fact. Suggested wording: "Coexist with spin-0 growing modes (certified ε = 0.1; counted ε = 0.01)".

**R2-N3. The "roughly √(M_PV/Λ) across the prescribed PV scan" wording slightly overstates the data.**
- From the four prescribed P2 values at M_bulk = 0, the local exponents per doubling are 0.754, 0.671 and 0.617 (`log2` of successive ratios).
- The √ rate is reached only in Round 1's extended scan, beyond the prescribed pairs.
- The claim that the text "reports the existing scan trend, not a new fit" is therefore a little loose. The direction and the non-convergence conclusion are correct. Suggested wording: "grows with M_PV (local exponent falling from 0.75 to 0.62 across the scan; consistent with ~√ asymptotically)".

**R2-N4. The preservation evidence lives only in `_scratch/`, and the commit packaging is still undecided.**
- The archived prior manifest (`610a27a2…`), `seal_audit.json` and the new guard folders sit under `_scratch/`, which project policy treats as disposable.
- If they are cleaned up before they are moved out, the "942 preserved byte-for-byte" claim can no longer be checked.
- Separately, 307 entries are staged `A `, while the reports, manifest, `round1_*` scripts and `seal_sidecars.py` are `??`. A naive commit would record scripts without the sealed reports.
- The 1.3 GB `.raw.jsonl` data still needs a decision under the transcript and manifest policy.

## Verdict

**`REVISE`**

**Scope:** the Round 1 prose, figure-label and packaging revision of Path A Stage A1 at baseline `73289231e`, against manifest `4b0934dd…`.

**Cleared within that scope:**
- B1, N1, N2, N3, N4 and N5 (stale index entries); N7 and N8 need no change.
- B2 in the prose: the main report and the methods.
- Panels A–E of the figure.
- Zero replay, preservation of the 942 records, the two guarded packaging runs, and all 16,638 artifact hashes.

**Still required:** relabel Panel F so that P2 is shown as UV-non-convergent and its band as specific to the scan (R2-B1). This is a label-only change rendered from the saved arrays, followed by a re-seal. R2-N1 to R2-N4 are recommended for the same revision but are not required for clearance.
