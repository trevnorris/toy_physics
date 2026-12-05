# Paper 6, Round 1 referee report (independent Claude leg)

I worked read-only on the repo. HEAD is `2dfc18470a78ed4efae8b4a4350295ae62956046`, `git diff --diff-filter=MD`, `git diff --cached` and `git diff HEAD` are all empty, and nothing tracked changed. I opened no pre-registration file. All scratch work is under `/var/projects/_review_scratch/paper6-r1-claude/`.

**Verdict: REVISE.** Three blocking issues, all in how the package verifies and records its claims. The physics I re-derived and every quoted number I checked are correct.

## Independent checks performed

**Provenance** (`check_sources.py`, `check_outputs.py`)
- All 87 `SOURCE_MANIFEST` files match their stated commits' blobs (byte content, sha256, size and blob id), and each blob is the same at HEAD.
- 20 A1 files are annex symlinks upstream. Their copies match the annex keys (MD5 and size), and none of them is a raw chunk.
- The 91 excluded raw entries are mode 120000 at HEAD with matching blobs. No package file matches any raw annex key's MD5.
- `OUTPUT_HASHES.json`: all 183 entries re-hash correctly. The zip has 185 members, which equal the files on disk plus `PAYLOAD_MANIFEST.json`.
- These hashes all match the recorded values:

| File | sha256 |
|---|---|
| `manuscript.pdf` | `a6543b98…` |
| `OUTPUT_HASHES.json` | `9ca3a9a8…` |
| `SOURCE_MANIFEST.json` | `65fda0fb…` |
| zip | `300e92b9…` |
| `RELEASE.json` | `8a96131e…` |
| `STANDALONE_RESULT.json` | `16432455…` |

**Guard**
- All 14 `RUN_HISTORY` runs and the 2 unrecorded final receipts in `_scratch/s11c` (`release_assembly`, `standalone`) show:
  - `memory.swap.max="0"` and `swap_bytes=0`;
  - `limitsVerified=true` and `RuntimeMaxUSec="infinity"`;
  - null wall and inactivity deadlines, empty `activeUnits`, and no overlapping time windows.
- There are 0 `assert` statements across all 21 `.py` files (AST count), and no `Off[`, `Quiet` or allowlist anywhere.
- No `::` appears in any `calculations/` stdout or stderr file or in any evidence JSONL.
- Three runs exited with code 1 (paired, typeset, assembly). `REPRODUCIBILITY.md` discloses them.

**Independent clean rebuild**
- I copied the zip, `standalone_check.py` and the guard into scratch and ran them under `s11c_guarded_run.py --pool paper6-path-a --memory-gib 3`.
- Result: exit 0, all 560 checks passed, 56 products rebuilt byte-for-byte, and both engines re-ran with 0 kernel messages.
- My regenerated `STANDALONE_RESULT.json` is byte-identical to the shipped one (`16432455…`). Swap stayed at 0 and peak memory was 251.7 MB.

**Ledger**
- The first 72 of the 96 rows equal Paper 5's rows exactly, in order.
- Paper 5's 42,859-byte row array appears contiguously in the Paper 6 file, and `inherited_source_sha256` is `bc1763ea…`, which matches.
- The 24 new rows are honest about scope: two-mouth is open, R4 paused, R3 blind, and nothing claims two-mouth Newtonian (0PN) free fall.

**Numbers** — I re-extracted everything from the evidence using my own selections, not `prepare_numbers.py`. All of these match:
- **A1:** 300 tensor zeros, 39 dimension vectors against the A1 report's 38, 128 positive Rouché margins out of 128, Stieltjes 30 preparations with 6 Euclidean poles and 0 nonreal, 30 candidate modes, cut difference 1.136e-7.
- **Portals:** 4.916e-7 and 1.7575e-7; doubling exponents 0.754→0.617, 0.753→0.617, 0.771→0.622 and 1.522→0.786.
- **Scalaron onsets:** 0.3278187 and 0.2519898.
- **A3a:**
  - spot agreement 4.2949e-53;
  - contour radii 512 and 768, outward margins 0.032 and 0.305;
  - all six onset brackets, with no Euclidean change for Mix2;
  - slip 1.6242e-6, at Mix1 R2b3;
  - cut difference 3.0329e-13;
  - KK onsets (2,4) and (2,3);
  - well counts [0,0,0], [1,0,0] and [2,1,0].
- **A2:** −34.82% and +0.0458%, secants −1.4853e-10 and +2.2628e-13.
- **A3b:**
  - 97 expanding cases split 60 healthy, 13 condensate, 24 ghost (disjoint), plus 23 turnarounds;
  - 60 of 60 phase histories turn around, over 0.39961–1418.57;
  - 28 of 40 positive-initial baths survive (28 of 48 total);
  - all 8 threshold roots;
  - the noise value −6.5e-13.

**Physics spot-checks** (`spot_checks.py` sha `83f7f09b…`, output `6d91f5b0…`; `moment_check.out` `5f252110…`):
- The appendix angular weights, integrated directly by quadrature, reproduce A1's committed form factors for all 6 bundle channels at 3 points, with residuals ≤1e-41.
- The moment beta-ratios are exact, and the argmin and minimum follow by hand algebra.
- Pöschl–Teller: the continuum-plus-bound excess equals the erf closed form numerically, and the leading term is ν(ν+1)κ√(s/π).
- The Einstein coefficient 2(2−√2) is exact.
- The sharp-cutoff fixed point has residual about 1e-40, and Im ω tends to √(4πn).
- The threshold ODE (eq. 18) has residual 0.
- The Euler projection in (+,−,−,−) gives b a = h·∂(P_p − ρ_v) with residual 0.
- The acoustic determinant is unchanged when the vacuum sign flips.
- The reduced four-form pressure, the condensate point X* with K = −2b_X, and ρ all check out.
- Unimodular ΔΛ = −D/(2A), the bath integral, the Helmholtz lemma, and P(0) = S(0) = 1 are all confirmed.

**Typesetting**
- The log has 0 warnings and 0 overfull or underfull boxes. `warning$ = 0` in the `.blg`. All fonts are embedded and there is no Type 3 font.
- I inspected all 3 figures and all 7 spreads. The plotted data match the evidence, with no clipping or overlap.

## Blocking findings

**B1 — The paired "independent" SymPy/Wolfram checks mostly copy the answers, and the docs say otherwise.**
- `verify.wl` types the target expressions rather than building them:
  - `bv0–5` are A1's Wolfram `signed_spin_form_factors`, written out by hand.
  - `shift_P/K/slope` and `phase_force` start from the already-eliminated pressure `red=…+(g X)^2/(2 xi)`, so Wolfram does no Legendre elimination.
  - `euler_lower` is just the derivative of `pr-rv`; there is no projector.
  - `phi_origin`, `psi_origin` and `window` are typed arithmetic.
  - `acoustic` and `time_det` are the same typed matrices on both sides.
- The SymPy checks `dim0–5` can never fail. Each residual is `X − X` by construction (for example `(E-2*massq)+2*massq-E`), whatever units are assigned.
- `boundary_controls.py` and `boundary.wl` emit only booleans. Several shared labels compute different trivial objects in the two engines.
- The only controls corrupt the Wolfram output string. Nothing tests the derivation itself by changing its form (no form ablation).
- Despite this, `REPRODUCIBILITY.md` says "Wolfram uses bundle coefficients, Legendre completion, a spatial projector…", and `CLAIM_EVIDENCE` cites `paired.json` (bv and dim objects) as evidence for the 300-entry tensor-agreement claim.
- **Fix:** either describe these honestly as transcription and consistency checks against the stage outputs (the bv check genuinely confirms that the appendix table reproduces A1's form factors), or build the objects in Wolfram, replace the tautological dimension checks, and add form ablations.

**B2 — Process and history wording in the manuscript, PDF pp. 1, 2, 11 and 13.**
- "both carry the historical label R3 … The latter remains blind, and R4 is paused at step ten"
- "The dimensional audit reported 38 zero residuals …; the saved expanded parent table contains 39"
- "the original full-tower search"
- the internal obligation IDs `P4-Path-A-*`
- **Fix:** state the open tests and the count (39) neutrally. The ledger can keep the R3/R4 status.

**B3 — The release's guard compliance and its documented reproduction command are not usable from the shipped package.**
- `RUN_HISTORY` stops at 20:13:48Z. The guarded run that produced the shipped `OUTPUT_HASHES`, `VALIDATION`, zip and `RELEASE` (20:15:41Z, `paper6_path_a_release_assembly`) is not recorded.
- `STANDALONE_RESULT.json` records only `"pool"`: no limits, swap, duration or receipt hashes. `build_uses_git=False` and `fresh_directory=True` are hard-coded literals, not measurements.
- The receipts do exist and are clean, but only in `_scratch/s11c`, which is untracked and disposable.
- The command documented in `REPRODUCIBILITY.md` (`--log-directory /tmp/paper6-standalone-fresh`) fails immediately: `ValueError … is not in the subpath of …/_scratch/s11c`. I reproduced this; the guard requires the log directory to sit under `<package>/_scratch/s11c`.
- **Fix:** record the final assembly and standalone receipt fields (limits, duration, swap, sha256) in the shipped artifacts, and correct the documented command.

## Non-blocking notes

- **N1 — Ledger headers and boilerplate.** The ledger drops Paper 5's top-level `class_scope`. `calibrated_to` is the same boilerplate sentence in all 24 new rows, and it never names ρ_v0, r_comp = 0.05, η or κ. `out_of_sample` copies `independent_test` word for word in 18 rows. The disposition rows don't say whether `P4-Path-A-form-factor` or `P4-Path-A-vacuum` is discharged.
- **N2 — Unconverged values quoted to full precision (p. 10).** γ−1 = 9.014344826141496e-12 and G_eff/G = 1.0000000000639322 are given to 16–17 digits. Between grids 257 and 513, γ−1 moves from −6.47e-10 to +9.01e-12 and changes sign. Quote a bound instead.
- **N3 — Reference [1].** It renders as "curvature. general algorithms." because BibTeX lowercases unbraced words; brace `{General}`. The BV verification URL is a third-party talk PDF, though the DOI is correct. I checked the four citations' bibliographic data against my own knowledge only, without fetching any source; they look correct.
- **N4 — Layout.** Section numbering is doubled ("2 I.", "3 II.", …). The `\clearpage` after every section leaves large blank areas, and the paper runs to 14 pages.
- **N5 — Undefined internal labels.** E2, R1/R2a/R2b2/R2b3/R3/R4, V1a–V2b, F1/F2a and the "E2 convention" are never defined for the reader.
- **N6 — A1 Stieltjes coverage flags.** The A1 file sets `independent_verification_complete=false` and `all_R3_channels_complete=false`. The A1 methods explain the related missing-record label as bookkeeping only, but the manuscript doesn't mention this scope.
- **N7 — Historical Wolfram messages in A1.** The copied A1 manifest contains 57 `::` strings from 11 historical A1 runs. `AUTHOR_REPORT` discloses only A3a's message run. Paper 6's own runs had 0.
- **N8 — Annexed content copied as plain files.** 20 annexed A1 summary files (1,582,362 bytes) are shipped as plain files. If committed, that content would also sit in plain git.
- **N9 — Ignored files listed in the hash index.** `build/manuscript.log` and `.blg` are in `OUTPUT_HASHES`, but `.gitignore` ignores `*.log` and `*.blg`. A plain `git add` would drop them, and `validate_package --hashes` would then fail on a fresh checkout.
- **N10 — Network claim untested.** "No network" is not tested, and Wolfram licensing may use the network.
- **N11 — Abstract scope.** The abstract's pole-free claim is certified only at r_comp = 0.05 and its neighbourhood.

## Scope

**Cleared:**
- provenance and hashes;
- that Paper 6 modified no tracked file and duplicated no raw chunk;
- the guard records (zero swap, unlimited runtime, null deadlines, serial runs, 0 messages, 0 asserts);
- the byte-for-byte clean rebuild, which I re-ran independently;
- ledger preservation and the honesty of the new rows;
- every quoted number against the evidence;
- the key derivations listed above;
- figure fidelity and typesetting.

**Not verified or excluded:**
- the stage-level interval enclosures, contour certificates and PDE runs (taken from the A1–A3b reviews);
- the A2 V2b perturbation algebra;
- the Kaloper–Padilla sign convention;
- citation text against the actual sources;
- Wolfram's network behaviour;
- pre-registration conformance, since I was blind to it.

VERDICT: REVISE
