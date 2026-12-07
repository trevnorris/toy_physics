**VERDICT: SCOPED CLEAR**

## 1. Executive summary

All three Round 1 blocking items are resolved in substance, and every number I checked reproduces exactly. I checked the B1 and B2 tables against `cut_sensitivity.csv` and refit B2 with my own correlated least-squares fit on the raw `lines.bin`. For B3 I recomputed the face weights, gated chiralities, same-wall counts and leaflet-holonomy correlations from scratch, starting from `mode_profiles.json`, `levels.csv` and `links-64.bin`. Preservation holds:

- All 2,611 Round 1 payloads are byte-identical (2,608 in place, 3 relocated to `round1_archive/`; the archived manifest hashes to `e4a85d5e…`).
- All 772 M1b payloads match their manifest (`9ab91ebf…`).
- The verbatim review hashes to `20387c29…`.
- The revised manifest's 3,457 hashes all verify, and all 168 guards ran with zero swap.

Two wording-only items remain (W1, W2 below). Neither changes a computed number. The Round 1 discrepancies come out in the revision's favour: the revision's `+2.0` is exact, Round 1's `+2.6` matches shrinkage 0.65 rather than the stated 0.35, and Round 1's `43/48` was a miscount by the Round 1 reviewer — the correct count is `42/48`.

## 2. Closure of Round 1 items

| Item | Status | Evidence |
|---|---|---|
| **B1**: H/a = 2 "screening" claim | ✅ Closed (one wording note, W1) | "Shows screening" is gone in both reports. The new text says "a nonzero long-distance screening mass remains unestablished". Every mass table labels its distance cut. All 14 main-report band entries and all 54 methods-table entries (18 rows × 3 shrinkages) match the CSV exactly, as do the zero-inclusion claims at all three shrinkages. The χ²/dof ≈ 0.04 caveat appears just before the 3.84 bands in both reports. |
| **B2**: control at a matched cut | ✅ Closed | All six (L, cut) rows match the CSV, with equal vector counts for slab and control (80/74/69 and 161/155/150). My independent fit reproduces every Δχ²: +69.21/−342.06, +14.19/−2.84, +5.45/+2.00, +101.96/−757.70, +40.00/−30.91, +21.09/−6.95. The correlations 0.9743–0.9947 also match. The **+2.00 is exact** at block 2 and shrinkage 0.35. Round 1's +2.6 matches shrinkage 0.65 (+2.55 at block 2, +2.66 at block 3). The methods text describes this accurately. |
| **B3(a)**: single-wall modes | ✅ | At H/a = 8, m ≤ −1.1: n = 16, occupied window 0.841–0.993, opposite window 1.4e-7 to 1.4e-3, median 9.6e-7. All exact. |
| **B3(b)**: Panel G | ✅ | Each replica has its own axis. r0, r2 and r3 sit on the left wall and r1 on the right, matching the text. |
| **B3(c)**: chirality on empty faces | ✅ | The ≥ 0.05 gate removes the 0.442 and 0.653 values at m = −1.8. At m = −1.1 the gated means are −0.940 (n=3) and +0.940 (n=1) for v₀, and +0.940 (n=3) and −0.939 (n=1) for u₀. The single-gate counts are 8, 16, 16 and 15. All exact. The smallest passing weight is 0.053. |
| **B3(d)**: same-wall count and σ₁/σ₀ | ✅ (Panel E wording note, W2) | **42/48 is exact** and holds under four criteria: the 3-layer window, a 5-layer window, the window peak and the argmax. The 57/64 figure (adding β = 1.60) is also exact. No natural criterion gives 43 (u/u gives 41), so the Round 1 "43/48" was the Round 1 reviewer's miscount. The six exceptions are H4 r0 at m = −1.3 and −1.5, and H8 r3 at all four deep masses. |
| **B3(e)**: the rising gap is leaflet holonomy | ✅ | I recomputed the loops independently. My direction-to-axis mapping matches the audit `raw_phase` to 4e-16, and the wrong mapping misses by at least 1.3 rad. Comp r is 0.915, 0.909, 0.920 and 0.957; raw r is 0.994–0.996; at m = −0.7 comp r is 0.078. The floors 0.0232 → 0.0313 → 0.0436 track σ₀ 0.0146 → 0.0213 → 0.0363. All exact. Within each width/β group (n = 4) the comp r is still 0.79–0.97, so the pooled r is not just a trend across widths. Intrinsic tunneling is stated as open, with the required leaflet-twist or boundary-scan control named. |
| Panel A offset | ✅ | +2.12e-4 (0.61 SE), +2.36e-4 on the plotted path and +2.09e-4 off it, median correlation 0.950. Matches the R > 3a row. |
| Thickness slopes | ✅ | The ranges 0.27–0.80, 0.34–0.99 and 0.74–0.95 (β = 1.27) and 0.37–1.19, 0.33–1.05 and 1.02–1.21 (β = 1.60) all match `thickness_sensitivity.csv`. The cut-restricted ranges 0.72–0.80 and 1.03–1.19 are also correct. |
| Exterior check scope / CAS wording | ✅ | The exterior check is scoped to the midpoint (strong-coupling slope 1.516). The text says both CAS engines share the zero-mode convention. |
| M1c.3: Candidate B at gθ = 10⁻⁶ | ✅ | Disclosed. The minima are 1011/1009, 598/597, 392/390 and 186/184 at both cutoffs. Each integer is the floor of the infimum plus one (e.g. 183.37 → 184). Values above 512 carry the `integer_extrapolated` flag and are disclosed as extrapolated. A at βbare = 0 gives 514/513. |
| χ² calibration | ✅ | The caveat applies to all Δχ² values and to the 3.84 bands. |

## 3. Remaining issues

**Blocking:** None.

**Wording-only exclusions (scoped):**
- **W1 (main report, M1c.1, and methods line 119).** "These data … support a finite-thickness crossover" and "The Yukawa parameter absorbs the short-distance crossover" state an interpretation as if it were derived.
  - On Lₛ/a = 12 at H/a = 2, βᵢₙ = 1.60 the point estimate stays at 0.28–0.33 across every cut. Its band reaches zero only at R ≥ 3.5a, through lost leverage, not through a falling mass.
  - The two volumes also differ in both Lₜ and Lₛ.
  - Preferred wording: "are consistent with a finite-thickness crossover; screening and template mismatch are not separated." The headline claim that screening is unestablished is correct.
- **W2 (Panel E title).** "Single-wall spin-doublet splitting" is drawn over the whole mass axis. The same-wall evidence covers only m ≤ −1.1 (42/48). At H/a = 8, replica r3's σ₁ sits on the opposite wall at all four deep masses (12/16 same-wall), and there is no direct spin measurement. The title should be scoped, e.g. "σ₁/σ₀ (same wall in 42/48 deep pairs)". The legend already reports the count, and the text body is accurate.
- **Optional:** the Panel A annotations (+2.1×10⁻⁴, 0.95) are typed into the figure script rather than read from `cut_sensitivity.csv`. They match the CSV.

## 4. Verification checklist

| Check | Result |
|---|---|
| `HEAD == 6854983b…`, tracked diffs | ✅ 0. All M1c artifacts are untracked, so this holds trivially and preservation rests on the hashes below. |
| Revised manifest `53076de1…` and sidecar | ✅ 3,457/3,457 hashes match, none missing |
| Round 1 payloads (2,611) | ✅ 2,608 in place and 3 in the archive, all byte-identical. The archived manifest is `e4a85d5e…`. |
| M1b payloads (772, manifest `9ab91ebf…`) | ✅ 0 mismatches. The superseded M1b sub-round manifests (`_m1b1`, `_r1`) each show 4 mismatches on M1b's own reports and figure files. That is state committed at `c9f4b7bd`, not an M1c change. |
| Verbatim Round 1 review | ✅ `20387c29…` |
| Zero replay | ✅ The diagnostics script only reads saved fields and refits saved histories. It also raises an error if any refit χ² differs from the archived fit by more than 1e-6. Its stdout and stderr are empty. The `new_*=0` counts in the manifest are typed constants; I confirmed them by reading the script. |
| Python `assert`s | ✅ 0 in `m1c_*.py` (the seal enforces this with an AST check) |
| 168 guards with zero swap | ✅ Independently re-read: 168/168 |
| Links | ✅ 45/45 resolve, none to pre-registration files |
| Figure panels A, B, E, G, H, I | ✅ A and B use the same R > 3a fit and A carries the offset note. G shows the replicas separately. H shows occupied faces only, with no values near 0. I scopes the Candidate B note. ⚠ E title (W2). |
| Pre-registration files | Not opened |

Everything I did was read-only: inline Python with no output files, and no repository changes.
