# Paper 6B — Round 1 referee audit (code, math, reproducibility)

The package rebuilds byte-identically from both ZIPs, and almost every physics claim reproduces independently. **One blocking error:** the G_eff/G−1 column of Table 3, and the "direct integration" sentence that seems to confirm it, are both off by 3.6×10⁻¹² because the mass and trace integrals were not converged.

Everything I ran is in `/var/projects/_review_scratch/paper6b-r1-claude/`. The repo is untouched (27 untracked entries, same as at start; no file newer than my first scratch script). I did not open any pre-registration file.

## Independent checks performed

**Repository, hashes and ledger**
- `HEAD = b296c8260e…` and both `git diff --diff-filter=MD` and `git diff --cached` are empty.
- No file outside `path_a_dynamical_vacuum_exchange/` was modified after the HEAD time (2026-12-05 16:32:42). The other untracked build directories predate it.
- Re-hashed:

| File | sha256 |
|---|---|
| `manuscript.pdf` | `739d628d…48e4fc` |
| `OUTPUT_HASHES.json` | `b77d37e3…dd95` |
| `SOURCE_MANIFEST.json` | `083f72fb…3495` |
| `paper6b-science.zip` | `055b8e9f…de3` |
| `paper6b-zenodo.zip` | `717212ce…c85` (matches its `.sha256`) |
| `STANDALONE_RESULT.json` | `0939f458…` |
| `ZENODO_REBUILD.json` | `982e657d…` |

- `OUTPUT_HASHES.json`: all 91 entries match on disk and none is gitignored. The ZIPs themselves are gitignored by `*.zip`, which is by design and disclosed.
- Neither ZIP contains any pre-registration file (0 names match).
- `PARAMETER_LEDGER.json`:
  - The parent ledger at HEAD equals `evidence/parent_ledger.json` (`1fa8853a…`).
  - The 87 inherited rows (72 from Papers 1–5 plus 15 from 6A) are a byte-for-byte prefix, the rows are equal as objects, and `class_scope` is unchanged.
  - There are 17 new P6B rows. All have a specific `calibrated_to` and an `out_of_sample` distinct from `independent_test`.
  - Open obligations are present: A(q), ΔN_eff/BBN, Schwinger–Keldysh noise, two-defect free fall, R4 paused, R3 blind.

**Hygiene**
- 0 `assert` statements in the 23 `.py` files.
- `derive.wl` and `tensor.wl` contain no `Off[`, `Quiet[`, `Check[` or `$MessageList=`. I found no allowlists.
- All 22 raw receipt directories show: swap 0, `limitsVerified`, `RuntimeMaxUSec=infinity`, and null wall and inactivity deadlines.
- All 6 Wolfram runs have empty kernel stdout and stderr (0 `::` lines).
- The 4 failed development runs (`boundary_scan`, `exact_moment`, `paired`, `paired_complete`) are disclosed. The single `::` line is the C++ `std::runtime_error` in `boundary_scan` stderr.
- I tested whether `$MessageList` accumulates across statements under `wolframscript -file`. It does (count 1 after a `1/0`), and the message also prints a `::` line, so both kernel controls are meaningful.

**Paired SymPy/Wolfram scripts**
- I read both engines line by line and ran two one-sided FORM corruptions through `paired.py` under the guard. Both fail for the intended reason:
  - Flipping the vacuum sign in `tensor.wl` gives `('euler','prx - rvx','prx + rvx')`.
  - Replacing K with ∂(XP_X−P) in `derive.py` gives a `cs` mismatch.
- By hand I confirmed:
  - K = b_X + 6d_X X, X* = −b_X/(2d_X), K* = −2b_X, c_s²(X*) = 0 and X_f = −b_X/(6d_X), plus all four quadrant statements in Fig. 2.
  - The covariant force sign, b a_ν = h∂(P_p−ρ_v) with lower index in +−−− signature.
  - det = (s+η)(s²+w_p k²) and the time-symbol determinant b³.
  - The Newtonian-gauge Euler divergence, derived from total-fluid momentum conservation.
  - The unimodular result ΔΛ = −D/(2A), and both the scale Ward identity and 4Λ = −⟨T⟩.

**Positivity spot checks (my own scipy solvers)**
- The Bessel peak rates from directly shooting Ÿ + (n²/4)|D|e^{−ηt}Y = 0 agree with n√|D|/j₀,₁ to 9 digits: η* = 1.176146484 (radiation) and 0.882109863 (dust).
- I also re-derived that ODE analytically from H² = ρ and Ḣ = −(n/2)ρ_p.
- The f_crit asymptote gives 4.0004e−16 and 1.88011e−14, which sit 1.5416% and 1.0507% below the published roots.
- My conformal-time integrator brackets the published roots:
  - At f = root·(1−3e−6) the bath goes negative; at f = root·(1+3e−6) it survives.
  - Unit-rate radiation: turnaround t = 2.37268, crunch t = 11.35165.
  - η = 10⁻⁴ (both baths): turnaround 1.4791, crunch 2.9583/2.9585.
  - Dust at η = 1 keeps expanding.
- In `scan.jsonl`, every left-flank boundary history is a crunch (C) and every right-flank one expands (E).
- The composition changes reproduce at −34.8189% (radiation) and +0.045803% (dust).

**3-grid BVP**
- I re-solved all three grids independently. γ−1 reproduces bit-for-bit (−6.470015634e−10, 9.014344826e−12, 7.924549905e−12), which also validates the two grids inherited from Stage A2.
- The extrapolation formula is correct Aitken Δ² (algebraically the same as the validator's check). The "empirical, no formal order" caveat is accurate. "Richardson" is a slight misnomer.

**Clean-directory rebuild**
- I ran both the Zenodo and the science ZIP copies through `standalone_check.py` under `s11c_guarded_run.py --pool paper6b-vacuum --memory-gib 3 --tasks-max 64`.
- Both passed (exit 0, about 43 s each): 0 Git invocations, cgroup swap.max 0, empty kernel streams, 331 package checks, 34 products regenerated byte-identically, and the manuscript (`739d628d…`) and science ZIP (`055b8e9f…`) reproduced exactly.
- The deposit ZIP also re-packed byte-identically.

**Readability, literature and visuals**
- The abstract leads with the ρ_v0 relocation and the 10⁻⁶¹ scale, and the Helmholtz parity note appears only in the body.
- The Introduction ties back to Paper 6A's hΛ⁴ term. The notation table defines unit gain, Planck crossing rate, Killing-time alignment and outer matching; "projection fluid" is defined in the text.
- The PDF has zero occurrences of "measured" and no internal project, review or ledger history.
- I checked the KV2016 PDF directly: §2 uses G(q), §4 is "Constant–G case" with G(q) = G_N, and §5–6 add particle-production backreaction. KV2008 uses G(F). The manuscript's distinction between them is accurate.
- All 9 citations are correctly attributed.
- The LaTeX log has 0 warnings and 0 over/underfull boxes; the BibTeX log has `warning$ -- 0`. All fonts are embedded.
- `appendices.tex` does not exist; the paper is a single file.

## Blocking findings

**B1 — G_eff/G−1 in Table 3 and the "direct integration" sentence are quadrature artifacts (`radial.py`, `manuscript.tex` §4).**

`radial.py` normalizes both the mass and the pressure trace with an 8193-point uniform Simpson rule. That is not converged on a 1600-knot cubic-Hermite interpolant whose second derivative jumps at the knots:

| Simpson points | trace/mass |
|---|---|
| 8193 | −4.347e−12 |
| 32769 | −7.814e−12 |
| 131073 | −7.934e−12 |
| 524289 | −7.9315e−12 |

Exact per-knot adaptive quadrature gives ε = −7.9301e−12. A BVP solve at tol 1e−13 (169,739 nodes) gives γ−1 = 7.930101e−12 and G_eff/G−1 = −7.9285e−12.

- **Biased column.** All three G_eff values carry a common +3.57e−12 offset from the Simpson mass. Extrapolating in N cannot remove it, so the "Richardson" value −4.38e−12 should be about −7.93e−12.
- **False agreement.** The sentence "direct integration … gives a relative trace of about −4.35×10⁻¹², illustrating the numerical floor" comes from the same unconverged Simpson rule. Its agreement with −4.38e−12 is two copies of one error, and the `P6B-compact-source` ledger row's "independent test" relies on it.
- **Internal inconsistency.** With the U + RU′ = 0 condition and Gauss's law, the paper's own definitions give γ·(G_eff/G) = 1 exactly. Table 3's last row violates this by 3.55e−12, about 45% of the quoted values. The γ column is correct.

The headline claim (slip below 10⁻⁹, far below Cassini's 2.3×10⁻⁵) is unaffected.

**Fix:** use exact per-knot Gauss quadrature, or at least about 131k Simpson points, for both mass and trace, regenerate the table, and reword the trace sentence. Alternatively, drop the extrapolated G_eff entry and the trace sentence.

## Non-blocking notes

- **N1 — The 56 paired objects overstate the derivation content.**
  - 24 of them are dimensional components, all typed from declared units; the `fault` ablation in `dimensions()` is never exercised.
  - `geodesic_curl` is a mixed-partials tautology in both engines, and Wolfram subtracts an undefined `connection` from both sides.
  - `bessel_first = zz` is trivial, and `unimod_initial = 0` holds by construction.
  - `ablate_scale` never involves L_m, so it does not ablate the scale Ward identity.
  - In `live_radiation`, the step δρ_p = −δρ_v is typed by hand in both engines.
  - SymPy's `global_lambda` types the −4Λ factor; only Wolfram derives it by the chain rule.
  - The manuscript does not advertise "56", so this is non-blocking.
- **N2 — Three-grid provenance.** Two grids come from Stage A2's `sources.jsonl` and only N = 1025 is new. This is disclosed in REPRODUCIBILITY but not in Table 3's caption, though my re-solve confirms the A2 values exactly. The `order` fields in `radial.json` (9.23 and 6.95) have no meaning; they are not used in the paper.
- **N3 — Caption collisions.** In Tables 2 and 3 (and tightly in Table 1) the caption sits on the top rule. In Table 3 the rule touches the caption's descenders and reads like an underline; this needs a skip below the caption.
- **N4 — Hidden asymptote in Fig. 1A.** The dashed radiation-era limit is hidden under the data markers for η ≳ 10⁴. `figures.py` uses H_i = √(10²⁴+10²⁰) while `tables.py` includes the bath; the difference is negligible.
- **N5 — Evidence links for open obligations.** `CLAIM_EVIDENCE` links for `P6B-stiffness`, `P6B-thermal-history`, `P6B-reservoir-noise` and `P6B-two-defect` point at artifacts that don't bear on them. The `out_of_sample` entries for P6B-R3 and P6B-R4 are statements rather than tests.
- **N6 — Wording.** The abstract's "bounds … below 10⁻⁹" suggests a rigorous bound; these are computed values, so "finds" would be more accurate.
- **N7 — Ledger test not run.** The ledger's "shift the reference at fixed D" test is analytic (slope 1/(6A)) and not exercised numerically, since ρ_v0 = 0 throughout.

## Scope

**Cleared:**
- Repo, hash, ledger, guard and Wolfram hygiene.
- Line-by-line reading of all physics scripts, plus two FORM ablations.
- Independent reproduction of:
  - the Bessel peaks,
  - the f_crit asymptote,
  - the 8 table boundary histories (turnaround and crunch times and their C/E fates),
  - the flank crunch flags,
  - the composition changes,
  - the phase diagram, Ward identities, Euler sign, determinants and the Newtonian-gauge Euler equation,
  - the γ column of the BVP.
- Both clean-directory rebuilds, literature attribution including KV2016 §4, typesetting logs, and visual inspection of all 4 spreads and both figures.

**Not verified:**
- The inherited A2/A3b records beyond their seals and the values I re-derived: `measure.jsonl` ensemble counts 60/13/24/23/60, `signs.jsonl` 28/40/48, and the metric records.
- The 162 roots beyond the 8 table cases.
- Microscopic calibration of η and ρ_v0, which is out of scope by design.

VERDICT: REVISE
