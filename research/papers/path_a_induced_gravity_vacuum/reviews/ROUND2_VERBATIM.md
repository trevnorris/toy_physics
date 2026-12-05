# Paper 6: Round 2 referee report (independent Claude leg)

I worked read-only on the repo. HEAD is still `2dfc18470a78…`. `git diff` and `git diff --cached` are empty before and after my runs, and the 186 indexed hashes still match afterwards. I opened no `docs/notes/*preregistration*` file. All my scripts, extractions and run outputs are in `/var/projects/_review_scratch/paper6-r2-claude/`.

## Verification summary

**Repository, hashes and preservation: CLOSED**
- Every hash matches its stated value:

| File | sha256 |
|---|---|
| `manuscript.pdf` | `777dcf93` |
| `OUTPUT_HASHES.json` | `93423852` |
| `paper6-2dfc1847.zip` | `96395651` |
| `paper6-round1.zip` | `f87aaf41` |
| `STANDALONE_RESULT.json` | `64b213ab` |
| `paper6-zenodo.zip` | `10b8f4eb` (also matches its `.sha256` sidecar) |
| `ZENODO_REBUILD.json` | `1d528467` |
| `SOURCE_MANIFEST.json` | `a8f0b862` |

- All 186 entries in `OUTPUT_HASHES.json` re-hash correctly (bytes and SHA-256).
- `ROUND1_VERBATIM.md` is byte-identical (`d9520da0…`).
- The untracked files outside Paper 6 date from 30 Nov – 2 Dec. They predate this work. The only writes outside the Paper 6 directory are the R0 guard logs under the repo-root `_scratch/s11c/paper6_path_a_*`, which is gitignored.
- There are 0 `assert` statements in all 91 non-scratch `.py` files (AST count, including `replication/originals`). There are no `Off[` or `Quiet[` calls and no allowlists.

**N1: CLOSED.**
- All 72 Paper 5 rows (`bc1763ea…`) are present lexically.
- The 42,859-byte row array appears contiguously in the Paper 6 file.
- `class_scope` and the class definitions are identical to Paper 5's.
- The 24 new `calibrated_to` values are all distinct. None of the `out_of_sample` fields copies its `independent_test`.

**N9: CLOSED.** No file in `OUTPUT_HASHES.json` is gitignored.

**B1: CLOSED** (residual notes R2-N1 and R2-N2)
- **Angular integrals:** Wolfram solves for a polynomial primitive plus the master integral. SymPy uses an independent integration-by-parts recurrence. `validate_package` compares all 6 results with A1's sealed `bv_wolfram_clean` form factors.
- **Four-form:** both engines eliminate the four-form from the unreduced Lagrangian, including the fixed-momentum term.
- **Stress divergence:** `lowerForce` differentiates the full 4-D `(+,−,−,−)` stress at arbitrary jets and applies the explicit projector. SymPy uses a separate mixed-tensor route.
- **Acoustic and time symbols:** both are built from first variations of the stress.
- **Dimensions:** the residuals are no longer `X−X`. The 6 dimension faults produce the expected nonzero residuals in both engines.
- **Form ablations:** `boundary.json` records 11 nonzero form changes (projector, Legendre term, phase vertex, Maxwell contact, vacuum sign, and six dimension exponents). The two engines agree on each.
- **Documentation:** `CLAIM_EVIDENCE` and `REPRODUCIBILITY` now attribute the 300 tensor entries to A1 and describe the checks accurately.

**N7 and Wolfram hygiene: CLOSED.**
- `validation/rejected_wolfram/` holds one `ReplaceAll::reps` message on one line. It is disclosed in `AUTHOR_REPORT`, `REPRODUCIBILITY` and `RUN_HISTORY.wolfram_history` (`strict_zero_message_history=false`).
- The A1 manifest has exactly 57 `::` strings across 11 runs, as stated.
- Apart from the rejected attempt, no stdout, stderr or JSONL file has a `::` marker. My fresh runs had 0 kernel messages and 0 marker lines.

**B2: CLOSED.** The PDF text contains no `P4-Path-A`, R3-blind, R4-paused, 38-versus-39 or "original full-tower search" wording. "R3" now appears only as a defined spectrum label.

**N2: CLOSED.** I re-extracted the values from `evidence/A2/sources.jsonl`:
- γ−1 goes from −6.470e-10 to +9.014e-12.
- G_eff/G−1 goes from 8.464e-9 to 6.393e-11.
- The quoted bounds (below 1e-9 and 1e-8) are correct.
- The text explicitly says the two grids do not bound the continuum error.

**N3: CLOSED.** "{General}" is braced, and the DOI, volume and pages of all four references are correct.

**N4: CLOSED.** There are 11 pages with single section numbering and no `\clearpage` gaps.

**N5: CLOSED** for every label Round 1 named (E2, R1, R2a, R2b2/3, R3, S0, V1a–V2b, F1, F2a–c). Some new undefined symbols remain; see R2-N4.

**N6: CLOSED.** The Stieltjes census is explicitly limited to scalar spin-2, and nonscalar and trace channels are excluded.

**N11: CLOSED.** The abstract states r_comp = 0.05, below the measured onset brackets.

**Typesetting and visuals:**
- `TYPESET_CHECK` reports empty diagnostic arrays, and its log and `.blg` digests match. `warning$ = 0`. The single "warning" grep hit in the log is the `infwarerr` package banner.
- All fonts are embedded and there are no Type 3 fonts.
- I inspected all 6 spreads and the 3 vector figures. I found no clipping or overlap. The plotted data match the text:
  - Figure 1: onset midpoints and the 1.6e-6 slip.
  - Figure 2: counts [0,0,0], [1,0,0] and [2,1,0].
  - Figure 3: the bath table values and the 60/13/24/23 split.

**B3, N8 and N10:**
- **B3: CLOSED.**
  - `RUN_HISTORY` has 25 runs, including the final assembly (`88ae981d`) and standalone (`ccf6cbe8`) runs. Each records the 3 GiB limit, swap 0, 64 tasks, `RuntimeMaxUSec=infinity`, null deadlines and `limitsVerified=true`.
  - All 19 receipt SHA-256s match `validation/receipts/*` and `_scratch`.
  - `build_uses_git` is measured with a git shim on `PATH`. `fresh_directory` is measured too, but it is trivially true for a new temporary directory.
  - **I ran both documented commands myself** in a fresh extraction of `paper6-round1.zip`. Both exited 0. The standalone run passed 573 checks and 705 validations, rebuilt 51 products, and reproduced the PDF `777dcf93`. Its `rebuild-result.json` differs from the shipped one only in `guard_unit`. Then `certify_release.py` exited 0.
- **N8: CLOSED in substance.** 20 plain files total 1,582,362 bytes and 91 entries are link-only, but see R2-N3.
- **N10: CLOSED.** The wording is scoped, and the publication `.py` files import no network modules.

**Zenodo bundle: CLOSED (audited)**
- It has 323 members, and `SHA256SUMS` verifies 322 of 322.
- `paper/` equals the 212 `round1` members byte for byte. The reviewed payload is not mutated.
- `replication/` on disk is identical to the ZIP.
- No member, including those in nested ZIPs, is a pre-registration file. Some member text names those paths only in blindness declarations.
- No member matches the MD5 or path of any of the 91 raw chunks.
- The README is honest that the 130 recipes were not replayed (`original_producers_executed_by_audit: 0`).
- **I ran the documented Zenodo rebuild myself.** It exited 0, and `reader-rebuild.json` equals `ZENODO_REBUILD.json` except for `guard_unit`.
- **`derive.py` is non-tautological.** It builds the Einstein, Weyl² and R² transverse structures independently. I form-ablated it one change at a time: a wrong trace coefficient in the Einstein term, a wrong trace coefficient in the Weyl term, dropping R², using the full 4×4 block, and swapping FW/FR. Every change was rejected at the first nonzero entry. See R2-N2 for how the count is described.

## Blocking findings
None.

## Non-blocking notes
- **R2-N1: Some SymPy halves remain typed answers.**
  - `hydrostatic_power` integrates and then differentiates a typed `(1+w)/w`.
  - `unimod_fixed`, `unimod_Hi`, `global_trace` and `window` are written in answer form (`verify_sympy.py:24-25,51-54`).
  - `verify_sympy.py:31` defines `L` but never uses it.
  - The dimension rows for ξ_q, κ_X and β_ψ hold by definition, since the manuscript defines those units from the same terms. Only rows 0–2 test independent constants.
  - The documentation does not overclaim any of these.
- **R2-N2: The "600 comparisons" overstates the content.** These are 300 entries, each compared with two engine outputs that A1 already showed agree. Only 12 of the 100 entries per spin are nonzero (36 in total); the other 264 are Ward and transversality zeros in the `Q ∥ x⁰` frame. Separately, `validate_package.py:101,105` logs 47 constant-`True` checks, which inflates the 705 total.
- **R2-N3: The raw-chunk size in `REPRODUCIBILITY.md` is wrong.** Line 26 says the 91 raw chunks are "about 1.3 GiB". Their annex keys and on-disk bytes total 350,157,185 B, about 0.33 GiB. Fixing the sentence changes the payload hashes and all three ZIPs, so it should be fixed before any Zenodo upload.
- **R2-N4: Some symbols are still undefined in the manuscript.**
  - The bilayer parameter ϵ (pp. 4, 5, 10), the rectangle size R = 200, the weight W, and the notation PV(160, 320).
  - The residues R₂ and R₀ reuse the "R2" regulator prefix.
  - The heading of §7, "Disposition of the two obligations", uses the undefined internal term "obligation".
- **R2-N5: Commit hygiene.**
  - The three release ZIPs (about 47 MB) are gitignored (`.gitignore:34 *.zip`), which matches how other papers handle them. But `paper6-zenodo.zip.sha256`, `DISTRIBUTION.json`, `RELEASE.json`, `ZENODO_REBUILD.json` and the README links are not ignored and point at those ZIPs. A plain `git add` would commit pointers to files that are not in the tree. Decide explicitly whether to annex or force-add the ZIPs, or to document that they are kept outside the tree.
  - `_scratch/` (505 files) is correctly ignored.
- **R2-N6: The review status is stale in the payload.** `AUTHOR_REPORT.md` ends "The independent verdict remains REVISE", and the Zenodo README points to the Round 1 review only. Any post-Round-2 status edit invalidates `OUTPUT_HASHES`, all three ZIPs and `ZENODO_REBUILD`. These would then need to be regenerated and re-verified.

## Scope
**Cleared:**
- HEAD, the empty diffs and the absence of edits outside the Paper 6 directory.
- All hashes and the byte preservation of `ROUND1_VERBATIM.md`.
- Ledger preservation.
- The B1 construction, comparison and form ablations, read line by line.
- Wolfram hygiene and its disclosures.
- Manuscript cleanliness, layout, references and figure fidelity.
- The guard receipts.
- Both documented standalone commands and the Zenodo rebuild, each re-run independently.
- Zenodo bundle integrity and the exclusion of raw chunks and pre-registration files.
- A form ablation of `derive.py`.

**Excluded or not verified:**
- Stage-level interval enclosures, contour certificates and PDE runs, which rest on the A1–A3b reviews.
- The 130 historical recipes, which were not replayed.
- Physics content I did not re-derive in Round 2. I re-checked only the B1 objects and the N2 values; Round 1's spot checks stand.
- The sign convention of the four-form Legendre term. Both engines use the same Lagrangian, so their agreement cannot test it.
- Wolfram licensing network behaviour.
- Citation text against the original sources.
- Pre-registration conformance, since I was blind to it.

VERDICT: SCOPED CLEAR
