## Paper 5 audit (`research/papers/path_b_relativistic_defect/`, uncommitted, baseline `bd6919ee`)

### Verdict: **`REVISE`**

Both blocking findings are about traceability and claims. I found no physics error. Every equation I derived independently, every one of the 88 number macros, the prose numbers I spot-checked (all traced to evidence), the figure data, the hashes and the snapshot integrity all check out.

**Scope once fixed:** I would expect `SCOPED CLEAR` for a classical covariant scalar–Maxwell parent with supplied `G_ind`, an EFT regime (`E/(ħc) ≪ Λ`) and saved B1–B3 data only. That scope excludes:
- asymptotic ℓ≥1 stability and Love numbers;
- live Einstein two-body dynamics and self-sourced gravitomagnetism;
- higher-order fixed-endpoint delay coefficients and the spatial 1/ρ³ isotropic coefficient as measurements;
- the Path A form factor and vacuum relaxation, draining-mouth attraction, paused R4 and blind R3.

---

### Blocking findings

**B1 — The running ledger never says what Paper 5 does to the Paper 4 obligation it exists to address.**
- **The obligation** (`PARAMETER_LEDGER.json`, row `P4-Path-B-defect`, around line 549): "One low-energy relativistic trapped-wave defect **and dual-EM parent action** … derive confinement, translational inertia and s_cov … vary throat geometry and electromagnetic binding … before held-out 2PN and third-radius tests". Paper 4's own text says the same (`evidence/.../microscopic_brane_spin2/manuscript.tex:543`).
- **What Paper 5 actually does:**
  - Its parent is ordinary Maxwell with two oppositely charged scalars, not a dual-EM PDE.
  - It does not vary throat geometry.
  - It runs the held-out 2PN tests, which turn out to be non-discriminating.
  - It derives `s_cov = −1/2` from covariance. The ledger row `P4-probe-rim` already warns "covariance fixes s only when assumed".
- **The gap:** none of the 17 `P5-*` rows names `P4-Path-B-defect`, `P4` (the held-out 2PN handoff) or `P4-probe-rim`. The manuscript is also silent about the dual-EM and throat-geometry departures; its §1 only says it "starts inside the … sector identified in the preceding analysis".
- **Fix:**
  - Add a `P5-Path-B-disposition` row naming `P4-Path-B-defect`, `P4` and `P4-probe-rim`. It should record:
    - confinement, inertia and support stress are conditionally discharged for the supplied covariant parent;
    - `s_cov` is fixed by assumed covariance;
    - the dual-EM premise is replaced by ordinary Maxwell (or show it satisfies that premise);
    - throat geometry is not varied;
    - 2PN is tested but non-discriminating;
    - R3 is untouched;
    - asymptotic stability stays open.
  - Add one sentence to the manuscript (§1 or §6) disclosing the dual-EM and throat-geometry departures.

**B2 — The equation-to-check map and the check counts overstate what the paired suite verifies.**
- **Eq. (10), the boundary-force equation** (`eq:boundaryforce` in `EQUATIONS.json`), is mapped only to `Gauss-uniform-field`. That row is `diff(-k²Cg²z/4, z) + k²Cg²/4`, the derivative of a hand-typed literal (`verify_foundations_sympy.py`, `Gauss-uniform-field` line; same in the `.wl` file). It contains no α, `Q̂` or `E_rest`.
- **Eqs. (23)–(25)** (`eq:gravitysources`, `eq:curvedradial`, `eq:tails`) are mapped only to the exterior RN tail rows. Nothing checks the interior ν′, ε, p_r or the curved radial operators.
- **Other tautological or hand-typed rows** are counted among the 138 "positive checks":
  - `Poincare-cancellation`, `Legendre-Gauss`, `Shapiro-endpoint-chain` (which is `cfix − 2db/√ − cend` with `cfix` defined from `cend`);
  - `surface-Paper4`, which duplicates `surface-exponent`;
  - `uniform-*`, whose scaling factors are typed in;
  - `Noether-off-shell`, whose divergence is typed in.
- **The `db/dm = 2S − 1/S` row** (`endpoint-impact-exact`) types ∂Δφ/∂m and ∂Δφ/∂b directly (`verify_optics_sympy.py`, `angle_dm`/`angle_db`). The comment says they "follow directly from the null Binet solution", but they are not derived. Yet `CLAIM_EVIDENCE.md`, the `P5-endpoint-correction` ledger row, `AUTHOR_REPORT.md` and `REPRODUCIBILITY.md` all say "both CAS legs give" the result.
- **The validator** check `all-equations-covered` passes on these cosmetic mappings, so it would pass with the defect in place.
- **Fix:**
  - Reclassify tautological rows as structural, or drop them, and update the 138/1/8 counts.
  - Derive ∂Δφ/∂m and ∂Δφ/∂b in-engine by perturbing the Binet roots.
  - Add genuine rows: a shell-average uniform-field extraction leading to the Eq. (10) acceleration, and Euler–Lagrange derivation of Eqs. (24)–(25) in the static metric. Or relabel those equations as "no new paired check; B2/B3 evidence".
  - Either way, the physics is correct. I verified all of it independently (see below), and B2's measured g-slopes (−0.1851 to −0.1860) match Eq. (10)'s predicted −0.18529.

---

### Non-blocking notes

- **N1 — Weak negative controls.** There is none in the quadrature or saved groups. `bad-uncancelled-stress` is literal arithmetic (a coefficient control, not a form control). Only `bad-flat-Gauss`, `bad-dim-*` and `endpoint-claimed-2S` meaningfully perturb a computation. The quadrature `c1` values are never compared in the comparator to the closed forms in Eq. (16); "quadrature confirms" is checked only by eye. They do agree to about 1e-33.
- **N2 — Stress residual wording.** `manuscript.tex` §3 says "Representative tail-completed stress residuals are at or below 10⁻¹¹". The suite's own saved virial rows give 1.13e-11 (high-EM), 1.36e-11 (secondary neutral) and 1.03e-11 (secondary charged).
- **N3 — Endpoint `c1` at S=32 lacks its exact comparison.** The fit gives 14.60903 against an exact 14.63553 (−0.18%); state the exact value alongside. Fig. 8C is titled "Endpoint convention matters" but shows one convention and no analytic overlay. The S=64 fitted values miss the exact value by 0.6–1.5%.
- **N4 — Free-fall extrapolation lever arm is not stated.** At h=0.3, the finite-box charged-minus-neutral values are about 3533, 1961 and 1144 ppm at R=24, 48 and 96. The ppm-scale central values come from extrapolating these to infinite box size. Fig. 3A shows the ~1100 ppm level without saying so.
- **N5 — Figure presentation:**
  - Fig. 3A: the legend covers the high-EM curve.
  - Fig. 5B: open opposite-charge squares hide the like-charge circles (the values agree to 2e-4), and the panel has no legend.
  - Fig. 6A: the neutral/charged palette colours are reused for parallel/antiparallel pairs, which are both charged.
  - Fig. 1: the returned charged branch has the same marker and colour as the primary branch.
  - `VISUAL_REVIEW.json` notes "no … overlap" and that the returned branch is "labelled", which is not quite true.
- **N6 — Unstated convention.** "The stated Ricci convention" (`manuscript.tex:190`) is never stated in the paper; only the signature is. The ledger says MTW/Wald.
- **N7 — Small wording points:**
  - The 0.715 fission threshold comes from the η=1 arc in the B1 review, and that qualifier is dropped.
  - `P5-parent` writes `alpha_em=0.010`, while the manuscript stresses α is not the fine-structure constant.
  - "Draining mouths" and "throat-sector" are undefined for outside readers.
- **N8 — Unpinned prose numbers.** These hardcoded values all traced to evidence, but are not in `NUMBER_PROVENANCE.prose_measurements`: 7.2e-12 (B2 weak-sequence Komar), "54 metric probes" (9 paths × 6 states), b/R_wall = 2–12 and R = 35/50/70. The +3.559e-3 J×B value has no macro, while the parallel-case macro is defined but unused.
- **N9 — Commit hygiene.**
  - `build/manuscript.log` is pinned in `OUTPUT_HASHES.json` and the payload, but the root `.gitignore` (`*.log`) excludes it. A normal commit will leave the tree referencing an untracked file; Paper 4 has the same pattern. Document it as release-only.
  - `__pycache__/` sits in the package directory; it is ignored and excluded from the zip.
- **N10 — Disclosure.** `REPRODUCIBILITY.md` disclaims peer review but lacks the explicit "AI-assisted" wording used in `AUTHOR_REPORT.md`, `README.md` and `CLAIM_EVIDENCE.json`.

---

### Independent checks performed

**Hygiene**
- HEAD is `bd6919ee…`. There are no tracked or staged changes, and the zip is git-ignored.
- No B1/B2/B3 producer is imported or executed anywhere in the package.
- No `fields/` chunks appear in `evidence/` or in the zip (0 of the 11,974 B3 field entries).
- The `path_b_stage3_b3.json` manifest SHA-256 is pinned correctly (`51a09b57…`).

**Hashes**
- `OUTPUT_HASHES.json`: 599/599 match.
- `SOURCE_MANIFEST.json` and `SOURCE_SELECTION.json` are byte-identical. Each of their 517 entries has a valid git blob at `bd6919ee` and a matching SHA-256.
- All 517 evidence files are byte-identical to the baseline tree.
- `VISUAL_REVIEW.json`: the PDF hash and all 8 figure hashes match.
- `release/RELEASE.json`: the zip SHA and size match, and all 600 payload hashes inside the zip match.
- `release/STANDALONE_RESULT.json` reports 1144/1144 checks, 20 byte-identical outputs and a fresh 147-row paired run.
- `calculations/results/VERIFICATION_RUNS.json`: 10 serial guarded runs, each with a 2 GiB cap, zero swap, `RuntimeMaxUSec=infinity`, no wall or inactivity deadlines, and current script/result hashes.

**Ledger**
- Rows 0–53 are a byte-exact text prefix of the Paper 4 rows.
- `inherited_source_sha256` matches `e1b7c6ce…`.
- The 17 `P5-*` rows were audited; the open obligations are all present, apart from the gap in B1.

**Numbers**
- All 88 macros were re-extracted from the gzipped evidence by JSON pointer. Literals, scale and rounding are all correct.
- The six table E/Q ratios were recomputed and match.
- The prose numbers were traced to the B1–B3 reports and data, including the J×B values, Coulomb windows, the 2–12 grazing range, the κ endpoints and the 54 probes.

**My own SymPy/mpmath derivations**
- Isotropic RN map and g₀₀ to ρ⁻³ and −g_ij to ρ⁻² (Eq. 14).
- Exact curved-Gauss solution and its g² series; the shell-averaged uniform field −k²C/4 gives Eq. (10).
- Boost relations (Eq. 7) and the Komar/ADM tails (Eq. 25).
- Deflection to second order: 15π/4 and −3π/4 (Eq. 15).
- **`db/dm = 2S − 1/S`:** confirmed by perturbation theory and by my own regularized RN quadrature at S = 1.5, 4, 16 and 32 (2.3333, 7.75, 31.9375, 63.96875). The B3 review's "exactly 2S" is wrong at finite S.
- Both Shapiro `c1` closed forms (fixed-endpoint and fixed-b) match quadrature to 12 digits.
- `c2` mass and charge-squared coefficients match the package and the B3 review's table.
- Eq. (17) orbital advance: numeric quadrature at e = 0.1, 0.3, 0.5 and χ = 0, 0.5, 1, 2 matches to 10–12 digits.
- Eqs. (3)–(6) and Appendices A–D were checked by hand: radial equations, Legendre/Gauss identity, ADM lapse/shift, the retarded-shift normalization, curved radial operators and charge measure, and circular-orbit relations.

**Saved-integral rows**
- All 30 rows reproduce to 1e-44 or better from the raw `/rows` literals, and the inputs equal the raw JSON.

**LaTeX and literature**
- `build/manuscript.log` and the `.blg` show zero warnings, overfull/underfull boxes or missing glyphs.
- The 10 bibliography entries are well-formed and consistent with the literature as I know it. I did not re-fetch them online.

**Figures**
- All 8 were rendered and inspected, and the renderer's data paths were traced. The curves and values match the evidence; only the presentation points in N5 remain.

I modified no repository files, made no commits, and re-ran no historical producers. My scratch scripts are in `/tmp/p5audit/`.
