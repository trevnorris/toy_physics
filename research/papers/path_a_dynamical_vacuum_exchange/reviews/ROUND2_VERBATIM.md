The guarded clean rebuild of the Zenodo ZIP is still running in scratch. The science ZIP runs after it. Everything else on the checklist is done, and I'll write the report once both receipts are in.

# Paper 6B — Round 2 referee audit

Round 1 is closed. B1 is fixed, and I independently reproduced every new Table 3 number. All seven notes are closed, and both archives rebuild byte-identically in a clean directory. There are no remaining blocking findings; two non-blocking notes are about how the nonzero trace is interpreted.

Everything I ran is in `/var/projects/_review_scratch/paper6b-r2-claude/`. The repo is unchanged: still the same 27 untracked entries, and no file is newer than my first scratch script. I did not open any pre-registration file.

## 1. Repository, hashes and zero regression

**Repository state**
- `HEAD = b296c8260e…`, and both `git diff --diff-filter=MD` and `git diff --cached` are empty.
- No file outside the paper directory is newer than the HEAD time (16:32:42 −0700).
- `ROUND1_VERBATIM.md` still hashes to `02235c1e…7c1b68`.

**Hashes, all matching the stated values**

| File | sha256 |
|---|---|
| `manuscript.pdf` | `4652af21…` |
| `OUTPUT_HASHES.json` | `c1760843…` |
| `paper6b-science.zip` | `041d79f1…` |
| `paper6b-zenodo.zip` | `30cfbb84…` (matches its `.sha256`) |
| `STANDALONE_RESULT.json` | `b2021565…` |
| `ZENODO_REBUILD.json` | `c73f8bb1…` |

- **Hash index:** all 93 entries match on disk, and 0 are gitignored; only `*.zip` is ignored, by design.
- **Archive contents:** every member of both ZIPs equals its file on disk. The deposit's `SHA256SUMS` checks 97/97, and neither ZIP contains a pre-registration file.

**Ledger**
- `evidence/parent_ledger.json` equals Paper 6A's ledger at HEAD (`1fa8853a…`).
- The 87 inherited rows are a lexical byte prefix of the new ledger, and `class_scope` is unchanged.
- There are 17 new P6B rows, and every evidence hash in them is current.

**Code hygiene**
- 0 `assert` statements across the 23 `.py` files, checked by parsing each file rather than by grep.
- 0 `Off[`, `Quiet[`, `Check[` or `$MessageList=` in the `.wl` files, and no allowlists. The only "allow" matches are `allow_nan=False`.

**Guard receipts (35 run directories)**
- Every run shows `limitsVerified`, `swap.max 0`, swap.current 0, `RuntimeMaxUSec=infinity` and null wall and inactivity deadlines.
- All 9 runs with Wolfram kernel streams have empty streams (0 `::` lines).
- The failed development runs are all disclosed. The new one is `r1_radial`, the tolerance-1e−13 attempt that stopped with "maximum number of mesh nodes is exceeded". It appears in `RUN_HISTORY` with exit 1 and in `AUTHOR_REPORT`.

## 2. B1 — CLOSED

**The code.** `radial.py` now integrates each of the 1,599 cubic-Hermite intervals with 8- and 16-point Gauss–Legendre rules at 50 digits.

**My own quadrature.** I wrote it independently, building the Hermite basis directly from the stored values and slopes rather than from scipy's coefficients:
- Mass is 119.00989543176205, the same at 8, 9 and 16 points.
- Trace/mass is −7.93024758e−12. `radial.json` has −7.9302479e−12; the 4e−8 relative difference comes from binary64 versus exact Hermite coefficients and does not matter.
- The binary64 evaluator gives −7.93016e−12 and −7.93011e−12, against the stated −7.93013e−12.
- 8193-point Simpson reproduces the old biased −4.347e−12 and the archived mass 119.00989543133714, which confirms the diagnosis.

**My own BVP re-solve at 1025 nodes.** It matches the paper bit for bit:
- 8610 final nodes.
- γ−1 = 7.924549905e−12.
- G_eff/G−1 = −7.403411217e−12.
- Collocation product residual γ·G_eff/G − 1 = 5.21e−13.

**Renormalised archived forces and Aitken Δ²**
- The forces are 8.46e−9, 6.04e−11 and −7.40e−12.
- The Aitken Δ² limits are +7.92636e−12 for γ−1 (bit-exact) and −7.95451e−12 for the force; the force differs from the paper only in the 9th digit because the paper uses long double.
- The per-knot flux is +7.93025e−12 / −7.93025e−12, so |γG_eff/G − 1| ≈ 1e−49 in my run.

**Manuscript.** Table 3, §4, `numbers.tex` and `NUMBER_PROVENANCE` are consistent, and every value traces to `radial.json`.
- The 5.21e−13 collocation residual is disclosed in §4.
- The exhausted 1e−13 attempt is disclosed in `AUTHOR_REPORT`.
- The old Simpson "numerical floor" sentence is gone.

## 3. Notes N1–N7 — all CLOSED

- **N1 — paired controls**
  - The dimension fault now has a mutated component in both engines (`ablate_dimension` = 1 in each).
  - `ablate_scale` mutates the metric argument (z/ℓ instead of z/ℓ²) in a nonlinear L, giving ℓ²z(ℓ+2z).
  - SymPy's `global_lambda` now gets −4Λ by differentiating la/ℓ⁴ through the first jet.
  - The undefined `connection` term is gone from Wolfram's `geodesic_curl`.
  - `live_radiation` now solves the projected pressure constraint in both engines, and I re-derived −Cbk²/(Dη) by hand.
  - `REPRODUCIBILITY.md` describes 57 compared expressions, 24 dimensional components, 6 mutations, 3 comparator controls and the structural identities accurately.
- **N2 — grid provenance:** the caption separates the archived A2 257/513 solves from the new 1025 solve, the method is named "Aitken Δ²", and `radial.json` no longer has `order` fields. Only the Gauss `orders: [8, 16]` remains.
- **N3 — table captions:** I rendered pages 2, 5 and 7 at 200 dpi. Tables 1–3 all have clear space between the caption and `\toprule`, with no descender contact.
- **N4 — Fig. 1A asymptote:** at 600 dpi the dashes are drawn at zorder 10 with a white edge and are clearly visible for η ≳ 10⁴. `figures.py` and `tables.py` use the same H_i, including the bath and D.
  - Nothing is clipped or overlapping in either figure.
  - The LaTeX log has 0 warnings and 0 boxes, BibTeX reports `warning$ -- 0`, and all fonts are embedded.
- **N5 — open obligations:** the four open obligations now point at the Conclusions and are labelled "uncomputed". P6B-R3 and P6B-R4 now have real held-out and resolution tests in `out_of_sample`.
- **N6 — abstract:** it reads "finds … below 10⁻⁹".
- **N7 — reference-density test:** the ledger row states the analytic 1/(6A) derivative and notes that ρ_v0 was never varied numerically.

## 4. Clean-directory rebuild — PASS

I extracted the Zenodo ZIP into scratch and ran its `standalone_check.py` on copies of both ZIPs. Each ran under `s11c_guarded_run.py --pool paper6b-vacuum --memory-gib 3 --tasks-max 64`.

My first launch was refused before any workload started, because the guard only accepts a log directory under the package's own `_scratch/s11c`. I re-ran with the logs under the scratch host copy, still outside the repo.

| Check | Zenodo ZIP | Science ZIP |
|---|---|---|
| Exit code | 0 | 0 |
| Wall time | 48.9 s | 48.5 s |
| Package checks | 344/344 | 344/344 |
| Products regenerated byte-identically | 34 | 34 |
| Manuscript | `4652af21…` | `4652af21…` |
| Science ZIP regenerated | `041d79f1…` | `041d79f1…` |
| Deposit re-packed byte-identically | yes | n/a |
| Git invocations | 0 | 0 |
| Swap | 0 | 0 |
| Memory cap | 3 GiB (verified) | 3 GiB (verified) |
| Peak memory | 210 MiB | 210 MiB |
| Kernel streams | empty, 0 `::` | empty, 0 `::` |
| Kernel messages | 0 | 0 |

## Remaining blocking findings

None.

## Remaining non-blocking notes

- **R2-N1 — The nonzero trace is the profile's own error, not a physical slip.**
  - For an exact stationary source, ∫(p_r + 2p_t) dV equals the surface term 4πR³p_r(R). I computed that term as −3.08e−32, which matches the record's `surface_stress`.
  - So the exact slip is zero by the Laue condition. The −9.44e−10 trace, and with it γ−1 ≈ 7.93e−12, is the residual of the stored collocation profile; its tolerance was 2e−9.
  - The value also depends on how the profile is reconstructed: the source record's own virial diagnostic gives −6.34e−12 relative, against −7.93e−12 from the Hermite derivatives.
  - §4 no longer says any of this, so the five-figure "Per-knot flux" row could be read as a physical slip. One sentence would fix it. The headline "below 10⁻⁹" claim is unaffected.
- **R2-N2 — The per-knot product check is an identity.** The per-knot slip is (M−A)/A and the force is (A−M)/M, so γ·G_eff/G = 1 holds by construction. The only real content of "<10⁻¹⁴" is that the 8- and 16-point rules agree. The text and the ledger's "independent_test" should not present it as an independent physics check.

## Scope

**Cleared**
- Repository, hash, ledger, guard and Wolfram hygiene, including the new runs.
- B1: independent per-knot quadrature, an independent 1025-node BVP re-solve, the renormalisation and Aitken Δ² values, and the Table 3 / §4 / provenance chain.
- N1: line-by-line reading of `derive.py`, `derive.wl`, `tensor.py`, `tensor.wl` and `paired.py`, and the documentation of counts.
- N2–N7: text, ledger and catalog edits; visual checks of the three tables and both figures; the typesetting logs.
- Both guarded clean-directory rebuilds.

**Not re-verified this round (relied on Round 1)**
- The positivity roots, Bessel peaks, phase diagram, Ward identities and determinants. Their code and outputs are unchanged apart from `paired.py`, which I read.
- I ran no new FORM corruptions beyond the six built-in mutations and the comparator's three controls, all of which rerun during the rebuild.

**Not verified**
- The inherited A2/A3b records beyond their seals.
- The 162 roots beyond the 8 table cases.
- The microscopic calibration of η and ρ_v0, which is out of scope by design.

VERDICT: SCOPED CLEAR
