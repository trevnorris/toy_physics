# Model M Stage M1c-ext: independent Round 2 audit

**Auditor:** m1c-ext-auditor (the Round 1 auditor). Fresh pass, read-only, blind: no `*_preregistration_*.md` file was opened.
**Object:** the uncommitted Round 1 text revision on `master` at `d550d3236d1befef690f2ca882091246cc8ac8d0`. The re-sealed manifest is `model_m_stage1c_ext.json`, SHA-256 `a5d4b7ff3d4e24872f7ccf590fdcbbdfcc0c7257b9d1682c42fe8615682625c2`.

## Verdict: **SCOPED CLEAR**

**Scope.**
- The reports, tables and figure clear as measurements of the stated procedure: leaflet twists followed by a two-sweep bounded coordinate (Brent) search, on the 16 archived quenched 8⁴ × 24 fields. The fields have βₒᵤₜ = 0.45, (βᵢₙ, H/a) ∈ {(1.27,4), (1.27,6), (1.27,8), (1.60,6)}, mᵢₙ ∈ {−0.7, …, −1.5} and exterior mass +0.3.
- The optimized σ₀ values clear only as upper bounds set by the search budget.
- The axial-holonomy node splitting clears only as a hypothesis. It agrees with the 48/48 regime classification, but exact zeros are not demonstrated.
- The H/a = 8 velocities clear as finite-step (±0.05) curvatures of the lowest branch, subject to the stated σ₀/σ₁-splitting bias and branch-identity caveats.
- The disposition of the free-sine gate rests on the orchestrator's confirmation (board #5) that the pre-registration did not make it a stop condition. I cannot verify that while blind.

Nothing in this verdict clears a tunneling length, a pole velocity, a continuum limit or rotational symmetry.

## 1. Closure of B1

| B1 requirement | Status | Evidence |
|---|---|---|
| (a) Upper-bound framing with sweep-2 statistics | **Closed** | Main report ¶4 and methods ¶"At mᵢₙ = −1.1 and −1.3…" say each endpoint is an upper bound and that the two-sweep budget sets the scale. They quote "88 searches… median factor of 3.45… exceeded 1.5 in 72%". I recomputed these from the committed `coordinate_evaluations.csv`: 88 searches, median 3.4513, fraction 0.7159. The range "1.7×10⁻⁵ to 5.5×10⁻⁵" for the −1.1 and −1.3 group means matches `replicas.csv` (1.695×10⁻⁵ to 5.54×10⁻⁵). The methods add that replica SEs do not quantify the remaining search error. The script now computes the statistic (`second_sweep_reductions()` in `m1c_ext_phase2_report.py`) rather than hard-coding it. |
| (b) Removal or relabelling of the optimized-σ₀ inverse length | **Closed** | "inverse length 0.288", "zero inverse length" and "two orders of magnitude" no longer appear in either report or the generator. Main ¶6 says "Width fits to the optimized upper bounds describe the residuals of this search procedure." Methods say "Every minimum-stage row in the width-fit table fits two-sweep search residuals and has no intrinsic tunneling-length interpretation." The table values are unchanged and remain correct. |
| (c) Replace "tunneling length unresolved" with the node-regime framing | **Closed** | The new lead paragraph and ¶5 present axial-holonomy splitting explicitly as a hypothesis, state the threshold 2m/v, report 48/48 agreement, and end with "leave the exact zeros as a prediction". The methods state how the test works (norm of the wrapped twist difference; v_MF·|Δθ|/2 compared with the smooth p = 0 MF gap) and that agreement is limited to the regime classification, with the MF gap estimate 0.005–0.018 below the measured 0.0216–0.0253. I re-derived every number from the **committed** `comparisons.csv`, `meanfield.json` and `shards.json`: 48/48 agree, 4 gapped, endpoint separations 0.0002–0.0013 (gapped) and 0.0271–0.1205 (node), gapped σ₀ 0.0216–0.0253, MF estimate 0.0047–0.0183. |
| (d) Explanation of the identical H/a=4, −0.9 rows | **Closed** | "both starts converge to a common gapped minimum… giving identical left and right minimum rows at the reported precision." The −0.9 width paragraph attributes the drop after H/a = 4 to the regime change. |

No remaining sentence in either report presents min σ₀ as a tunneling observable. "Tunnel" now appears only inside the hypothesis statement and the no-interpretation disclaimer.

## 2. Round 1 notes requested for verification

| Note | Status |
|---|---|
| N1 (velocity bias) | **Addressed.** Main ¶ on H/a = 8 velocities names the σ₀/σ₁ splitting bias. The methods quote the audit's two-level sensitivity "about 0.80–0.83, still below… 0.9163". My values were 0.804–0.831. |
| N4 (free-sine gate) | **Addressed.** The methods now state the 5.916×10⁻⁴ deviation and that "Phase 1 failed its literal 10⁻⁶ free-sine threshold (`requested_sine_pass: false`)", give the 4.67×10⁻¹⁵ finite-slab SVD agreement, and say "Orchestrator review resolved this discrepancy before the cloud burst." Board #5 confirms the gate was not a stop condition. That confirmation is scoped as above. |
| N5 (adjoint wording) | **Addressed.** The text now reads "absolute discrepancy \|⟨Dx,y⟩ − ⟨x,D†y⟩\| < 10⁻¹²" on random unit vectors, which matches the code. |
| N6 ("brane link") | **Addressed.** The text now reads "Every link in each of the four parallel directions receives the same direction-specific phase exp(−iθμ) across all 24 w-layers, including the exterior", which matches `set_twist`. |
| N7 (β = 1.6 comparison) | **Addressed.** Both central values are given, and the right-side change is called "a reduction within one SE". |
| N9 (process records) | **Addressed.** `phase2/seal_receipt.json` is gone. The seal script refuses to run if it exists and no longer exports it. The manifest has no `local_guard_records`. The detached `.sha256` binds only the manifest. |

## 3. Integrity and preservation

| Check | Result |
|---|---|
| Detached `.sha256` | One line, matches `a5d4b7ff…` |
| Manifest entries | 37/37 re-hash correctly |
| Comparison with the superseded Round 1 manifest | The superseded manifest (`25ca4e1d…`) is preserved at `_scratch/m1c_ext_phase2/round1/` and is the one audited in Round 1. Against it, 32 entries are byte-identical and 4 changed: the two reports, `m1c_ext_phase2_report.py` and `m1c_ext_seal.py`. 1 entry was added: the archived R1 review. |
| Preserved files | Byte-identical: `shard_results.tar.zst`, all 7 phase2 CSVs, `diagnostics.json`, the figure PNG, `m1c_ext_solve.cpp` (`0a4cfa87…`), `m1c_ext_worker.py` (`37762642…`), and all Phase 1 controls and data |
| Archived R1 review | `software/stage1_solver/reports/model_m_stage1c_ext_opus_review_r1.md` is byte-identical to my scratch original (`cmp` passes, SHA-256 `fecf078f…`, the same value pinned in `m1c_ext_seal.py`) |
| Stage M1c parent | `model_m_stage1c.json` still hashes to `53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843` |
| Gitignored deliverables | 0 (`git check-ignore` is empty for all 37 entries, the manifest and the `.sha256`) |
| Untracked count | Still 39: seal receipt removed, R1 review added |
| AST asserts | 0 across all 13 `m1c_ext*.py` |
| Wolfram | 0 `::` |
| Swap | 23 guard directories, 2950 samples, 0 non-zero |
| Report links | 21 local links (6 main, 15 methods, 0 in the R1 review), 0 broken |
| Report prose | Every one of the 29 tagged report paragraphs appears verbatim in `m1c_ext_phase2_report.py`, so the generator and the reports are consistent |
| Manifest disclosure | Status reads "Round 1 REVISE; revised text awaits Round 2". It records `solver_replays: 0`, `shard_replays: 0` and one failed pre-publication seal attempt, whose guard swap was also 0 |

## 4. Non-blocking notes (Round 2)

- **R2-N1. Provenance of the regime-test and two-level numbers.** The 48/48 classification, the separations, the 0.005–0.018 MF estimate and the 0.80–0.83 two-level velocity are hard-coded literals in `m1c_ext_phase2_report.py`. They cite the archived R1 review, whose scripts live in ignored `_scratch/m1c_ext_gcp/audit_scripts/`. The regime-test numbers can be recomputed from committed CSVs and JSON, and I did so (§1). The two-level velocity needs the σ₁ probe values from the committed shard archive. AGENTS.md asks that scripts producing reported results be committed. I recommend computing both in the generator, as was done for the sweep-2 statistics, or committing a small check script before the stage checkpoint.
- **R2-N2. Panel A caption.** Panel A still labels the curves "left/right, minimum". The caption does not say these points are search-budget upper bounds. One clause would make the figure consistent with the text.
- **Carried over: R1 N8.** Only the VM-A binary is locally cross-checked, through shard 004. The VM-B binary, which produced shards 054–159, has no local reproduction. Cloud swap telemetry is still unavailable, which is disclosed.
- **Carried over: R1 N10.** The report prose is hard-coded in the generator. Accurate for these shards.
- R1 N2 and N3 were informational and need no action.

## 5. What I ran

I made read-only comparisons of the current files against the superseded manifest. I recomputed the B1 numbers inline from the committed phase2 CSVs, `meanfield.json` and `shards.json`, and diffed the revised texts and scripts against the Round 1 copies in `_scratch/m1c_ext_phase2/round1/`. I ran no solver, shard replay or report generator, modified no tracked file, and opened no pre-registration file.
