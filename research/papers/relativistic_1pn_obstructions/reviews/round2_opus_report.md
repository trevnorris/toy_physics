## Round 2 referee report: Paper 3, *Post-Newtonian Obstructions and Relativistic Requirements* (revised package; baseline `e3c81cde`)

### 1. Verdict

**SCOPED CLEAR**

**Literal Scope Statement:** *"The revised Paper 3 package closes all four Round 1 blocking findings and all twelve non-blocking notes. I checked each one myself; I did not take the author's dispositions on trust. Field-operator changes now propagate through the exchange kernel, both pair actions, B, C, both apsidal ratios, the general boost, χ and the fitted κ_sub, in SymPy and in Wolfram. I showed this with four new mutations of my own (temporal coefficient, normalization, temporal sign, and an out-of-family dispersive term). The package may claim that its S1/S2 pair actions follow from the stated Fourier field action through on-shell field elimination. The Fourier→position Green identities and the conservative near-zone convention are declared premises; the text says so correctly. All 2,531 paired records are cross-engine implementations of one author's construction. The 216/132/83/40/2,060 class split is a reporting stratification, not a count of independent proofs; about seven records filed as 'algebraic' are structural. The keyed ledger encodes the four classes the abstract advertises, and it does not present calibrations as out-of-sample tests. All six current engine outputs, the comparator summary, the PDF and the 512-check standalone suite reproduce exactly from the current sources. The package may not claim that two engines independently derived the physics. It may not claim that the elimination step is valid outside the ω²/k⁴ family, which it does not guard. Nor may it present the absolute-precursor exponent 2.9 as its own computation. The remaining notes are presentational and provenance refinements that do not change what is computed or claimed."*

### 2. Round 1 disposition audit

| Item | Status | How I verified it |
|---|---|---|
| **B1** Field action → kernel wiring | **CLOSED** | `modeaction` → `stationary` → `exchange` (series in ε) → `eliminate` extracts the static and retardation coefficients from `exchange`. Neither is typed any more. I mutated the field action in both engines (truncated copies in `/tmp/p3ref_r2/abl/`): <br>• temporal coefficient ×2 <br>• normalization 8πG → 16πG <br>• temporal sign flip <br>• an added ε ℓ²k⁴ term <br>Every mutation changed `kernel.exchange`, `s1.pair`, `s2.pair`, `s1.C`, `s2.C`, `s1.ratio` and `s2.ratio`. `s2.boost` changed under the first three mutations; the ℓ² term is speed-independent and cancels in S2−S1, so leaving the boost unchanged is the correct response. `s2.nu_independent_chi` changed in every case. The two engines agree under each mutation. The unmutated truncated runs are row-identical to the stored outputs. The wording at `manuscript.tex:54`, `appendices.tex:6` and C02 accurately separates what is derived from the declared Green identities. |
| **B2** Claim pointers | **CLOSED** | 31 of 32 claims point at specific `verification_summary.json` records. All 2,636 pointers resolve to the stated record IDs, with no empty pointer and no hash mismatch. C02 cites `s1.form_control_*`, `s1.curvature_control_ratio_delta` and `kernel.control_*`. C32 points at ledger row P4, which is appropriate for a handoff claim. `validate_package.py:55–64` checks hashes, non-empty pointers, ID equality and `agrees`. |
| **B3** Independence wording / typed checks / strata | **CLOSED** (note N2) | Every construction claim now says "paired cross-engine implementations of one author's construction". Wolfram now solves `conformal.null_speed` rather than typing it. `t1.dust*` is the v→0 limit of a nonzero `t1.moving_dust*` coupling. Thresholds, `laue.*_boost`, aether formulas and Bessel forms are classed as shared formulas. My rerun of the comparator gives class counts of 216/132/83/40/2,060 (total 2,531), byte-identical to the stored summary (sha `c9cc5a76…`). |
| **B4** Keyed ledger | **CLOSED** | `schema_version: 2`, 32 keyed rows, all four classes present. Calibrations are marked correctly: S2 to a test-mass orbit; P3-C's five exponents, P3-N and P3-H to the GR clock and optical fits. Out-of-sample entries name either a test against the fixed calibration or an explicitly unperformed obligation. Table 2 has Calibrated-to and Out-of-sample columns, and the abstract matches. |
| **N1** J1738 sign and envelopes | **CLOSED** | Envelopes 2337/6925 = 0.337473 and 1338/6925 = 0.193213 (hand arithmetic agrees). The sign explanation is in the manuscript and in LITERATURE.md. Round 1's Weisberg–Huang ≈0.0014 sub-remark is still not stated; the 0.002 budget is labeled illustrative. |
| **N2** Polarization / falloff | **CLOSED** (note N4) | Plus polarization is stated in the text, Fig. 4(c) and C20. From the frozen values, the fractional falloff goes as r^−1.85 and the amplitude as r^−1.06, so the absolute falloff goes as about r^−2.9. That is consistent with the sourced number. |
| **N3** General c_s ≠ c | **CLOSED** | By hand: ℛ = [½ + κ − ν(3/2 + 2κ + χ/2)]/3. This gives κ = 5/2, χ = −13 and κ+1 = 7/2, matching the `s2.*` records in both engines. The (κ+1) term includes w_z, so the χ term, which is transverse only, cannot cancel it. |
| **N4** Computed-value provenance | **CLOSED** (note N3) | FP poles and c₁₃ endpoints select paired records. `OBSERVATIONAL_INPUTS.json` now holds literature inputs and labeled benchmarks only. Fig. 2(b) reads `s1.ratio`, `ppn.eh` and `ppn.linear`. |
| **N5** Superseded outputs / history | **CLOSED** (note N6) | `results/` holds exactly the 8 selected files, and the validator checks this. The superseded `wolfram_results.json` (sha `c1600688…`, source `8fa77d3…`) shows 16π for all three channels, as `resolved_history` documents. The failed-driver exit codes are kept literally. |
| **N6** Figures | **CLOSED** (note N5) | All six figures are vector, with no embedded rasters. Fig. 1 shares its page with text. Legends in Figs. 3 and 5 are clear of the data. Fig. 4(d) uses points. Fig. 5 shows the knee. The Fig. 4 caption no longer mentions stored energy. |
| **N7** Typography | **CLOSED** (note N5) | Eq. (33) is split with `gathered`. Tables are typeset in TeX. My `/tmp` rebuild is byte-identical (sha `b5122315…`, 23 pages) with zero warnings, zero overfull/underfull boxes and a clean bibtex run. |
| **N8** Symbols | **CLOSED** | q_face, n_opt/n_h/n_ε, D_sc/D_EM/D and 𝒜_G/A/𝒜_Y are distinct in the text and in Table 1. The remaining u₁, u₂ are two-source potentials, consistent with u = −Φ/c². |
| **N9** Classic literature | **CLOSED** | All seven additions are in the bib with correct venue, volume and pages (checked from my own knowledge; I fetched nothing externally this round). Will is labeled a review. The missing Zakharov full text is disclosed explicitly. |
| **N10** Strata | **CLOSED** | 400/2,097/34 and the per-class counts appear consistently in README, AUTHOR_REPORT, the appendices and VALIDATION. |
| **N11** Boundary record | **CLOSED** | Working tree `45dfc050…`; the `e3c81cde` blob and the evidence copy are both `b85a1ea9…`. |
| **N12** TDiff slice | **CLOSED** | `manuscript.tex:134` states the h_zz = 0 slice. The code extracts indices (nn, sh, pt), dropping qq = h_zz in the rotated basis after the full Hessian is built. |

### 3. New blocking findings

None.

### 4. New non-blocking notes

- **N1 — The elimination step is only valid inside the ω²/k⁴ family, and nothing checks this.**
  - `eliminate` multiplies the O(ε) coefficient by k⁴/ω² and attaches the biharmonic mixed derivative.
  - My out-of-family mutation (+ε ℓ²k⁴) was not caught. It leaked `kval`/`om` into `s1.pair`, `s1.B`, `s1.C`, both ratios and χ, identically in both engines, with no failing row.
  - The package's `kernel.control_*` (retard = −3) is a coefficient change inside that family. The code comment calling it a "kernel-form ablation" overstates it.
  - Suggested fix: emit a residual showing the dynamic coefficient is free of k and ω, and relabel the control.
  - The manuscript text is already accurate here.
- **N2 — About seven records are filed as "derived algebra" but are structural or tautological.**
  - `t1.dust0–4`: dust stress is proportional to v⊗v, so the limit is zero for any basis.
  - `laue.virial_trace_shift`: zero by construction after the typed virial substitution.
  - `conformal.null_speed`: the root of a typed quadratic.
  - Reclassifying them would give roughly 209 algebraic and 47 structural.
- **N3 — Fig. 3(a) hard-codes computed values.** `render_figures.py:48` types the clock slopes [0,2,2] and [1,1,1] instead of reading `clock.unmatched*`. The values are correct; this is the same class of issue as Round 1 N4.
- **N4 — One manuscript number comes from the review, not the package.** `TT-absolute-precursor-exponent` = 2.9 is sourced from the Round 1 report. It is disclosed, and I confirm about 2.9, but the package should compute it from the frozen rows.
- **N5 — Small typographic issues:**
  - "varphi" as plain text in Table 1.
  - Fig. 6 legends "f bmon²" and "Pₙ / PGR" in plain text.
  - Fig. 2 "linear β=0" lacks the PPN subscript, and the S1 and S2 bars share one color.
  - "38.6000 μm" is over-precise for a published 38.6.
  - "(T3a)" appears in italic math in Eq. (34).
  - Fig. 4 sits alone on page 9 with large whitespace.
  - The zero-height "Atomic/Unmatched" bar in Fig. 3(a) is invisible.
- **N6 — The comparator run is not recorded.** The driver stopped at job 6, so `compare_engines.py` was run separately, and that invocation appears nowhere in `VERIFICATION_RUNS.json` or REPRODUCIBILITY.md. It is deterministic and I reproduced it byte-identically, but the command should be recorded.

### 5. Independent verification table

| Check | Paper 3 value | My result (method) | Status |
|---|---|---|---|
| Field-action ablations (4 mutations × 2 engines) | propagates | All target rows change; engines agree (truncated copies, `/tmp`) | ✓ |
| Out-of-family kernel form | — | Leaks k and ω symbols, no failing row | note N1 |
| S1 B, C, ratio | −(1−ν)/2, ν/2, −1/6 | Same (hand Darwin term + (4A+2B+C+D)/3) | ✓ |
| S2 κ fit / χ / κ+1 / ℛ(4/25) | 5/2, −13, 7/2, 0.6267 | 5/2, −13, 7/2, 47/75 (hand) | ✓ |
| GR sanity of the Delaunay map | ppn.eh = 1 | 1, independent of ν (hand) | ✓ |
| T3b γ, β, ℛ | 1−2f, 1−f²/2, 1−4f/3+f²/6 | Same (DEF, by hand) | ✓ |
| J1738 envelopes | 0.337473 / 0.193213 | Same | ✓ |
| MICROSCOPE / T3a / Cassini / f | 6.882e−15 / 3.441e−12 / 6.608e−5 / 3.304e−5 | Same | ✓ |
| TT fractional / absolute falloff | ≈ r⁻² / r^−2.9 | r^−1.85 / r^−2.91 | ✓ |
| Fresh rerun of all 6 engine scripts (unguarded, `/tmp`) | stored outputs | Row-identical: 400/436/2,097/2,097/34/34 | ✓ |
| Comparator rerun | 2,531/2,531; sha `c9cc5a76…` | Byte-identical | ✓ |
| `validate_package.py` (output to `/tmp`) | 1,395/1,395 | 1,395/1,395, 0 failures | ✓ |
| PDF rebuild | sha `b5122315…`, 23 pp, 0 warnings | Byte-identical, 0 warnings | ✓ |
| Evidence snapshot | 339 files | 339/339 match the `e3c81cde` blobs | ✓ |
| Release archive | sha `1338d469…`, 454 payload files | 455 members (454 + the payload manifest); all match the tree; no `_scratch`, superseded or `.out` files | ✓ |
| Standalone run with `--verify` (`/tmp`) | 512/512 | 512/512, fresh 2,531 agree | ✓ |
| Figures | 6 vector PDFs | 6 vector PDFs, 0 raster images; inspected at 120 dpi | ✓ (N5) |
| Claim pointers | — | 2,636 resolve, 0 empty, 0 ID mismatches | ✓ |

### 6. Read-only confirmation

I modified, created or deleted no file in `/var/projects/toy_physics`:
- SHA-256 snapshots of all 2,015 package files, taken before and after the audit, are identical.
- `git status --porcelain -uall` (957 lines) is identical before and after.
- No package file is newer than my start marker, and no `__pycache__` was created.
- The protected Paper 4 note is still `45dfc050…`.

Everything I ran wrote only under `/tmp/p3ref_r2/` (ablation copies, fresh outputs, comparator, validation, rebuild, standalone extraction, page renders). The Paper 3 paired scripts ran outside the s11c guard, and they are not among the 19 historical Stage 1+2 runs, none of which was replayed. I did not touch Paper 1, Paper 2, R4 or R3.
