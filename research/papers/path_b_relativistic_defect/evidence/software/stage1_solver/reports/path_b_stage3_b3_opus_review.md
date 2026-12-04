# Path B Stage B3 — independent audit report

## Verdict: **`SCOPED CLEAR`** (0 blocking findings)

**Scope.**
- **Action and parameters:** the literal covariant `S_PathB` with supplied `G_ind`, at the unchanged B1/B2 benchmarks (η_w, α) = (1, 0.010) and (2, 0.010).
- **Fields:** classical only.
- **Live PDE:** finite-box, finite-time lattice runs; frozen or prescribed backgrounds only (no live Einstein two-body evolution).
- **Self-gravity:** fixed-charge spherical BVP continuation up to κ = 0.10 (neutral/charged), 0.08 (high-EM), 0.25 (secondary_neutral) and 0.20 (secondary_charged).
- **Explicitly excluded from the clearance:**
  - ℓ ≥ 1 nonspherical stability (see N3);
  - static-tide Love numbers;
  - quantitative EM+gravity superposition at 1PN cross-term precision;
  - fixed-endpoint Shapiro coefficients at second order and above, and spatial isotropic coefficients at 1/ρ³, as *measured* coefficients (N1, N5).

The raw data behind every 2PN optical and orbital observable agree with exact Reissner–Nordström (RN) to ≤ 5e-9. The remaining caveats are about interpretation and presentation, not about the computations.

---

## Gate `B-G3`, clause by clause (prereg §3)

| Clause | Result | Basis |
|---|---|---|
| Low-energy parameters locked on 0PN + EM/light + 1PN only; no retuning | **PASS** | B1/B2 states are read from immutable archives. `path_b_b3_gravity.py` raises an error if any completed B2 coupling is requested (no replay). Only κ, which the gate itself varies, takes new values. No material parameter changes in any config. |
| Reproduces two-body **Coulomb** force | **PASS** | At d = 28 the total-energy-partition acceleration is 2.36336e-4 in the full, early and late windows, against point Coulomb 2.36338e-4 (ratio 0.99999 for like charges, 1.0028 for opposite). The charge-centre observable swings ±5% between windows (0.950 / 0.984 / 1.045), so it is a weak observable. Signs and the 1/d² trend are resolved. Short-range scalar overlap is identified (d = 16 ratio 0.844 → 0.972 with π/2 relative phase). |
| Reproduces two-body **gravitational** force | **PASS (frozen source / test body)** | Neutral test in the frozen κ = 0.03 source, total-CoE fit vs exact isotropic-RN static geodesic acceleration (−5.0874e-4 at ρ = 20, −2.6345e-4 at ρ = 28): ratios 1.0012 (d20, h0.2), 0.9998 (d20, h0.3, R36), 1.0004 (d28). This is my own recomputation and is stronger than the charge-centre values tabulated by the author. Live Einstein two-body dynamics are not tested (author discloses this). |
| **Gravitomagnetic** response | **PASS** | I re-derived the geodesic acceleration at the origin exactly: a = (−B_g v_y, +B_g v_x), ratio 1 with no γ correction. Raw odd-in-B ratios reproduce exactly (0.968194 / 0.986037 neutral; 0.968300 / 0.983587 charged). The neutral deficit scales as h² (0.0318 → 0.0140, ratio 2.27 vs 2.25) and Richardson-extrapolates to 1.0003; charged extrapolates to 0.9958. Zero-field and stationary controls are ~1e-19. Caveat in N6. |
| **Spin-2 cavity** response | **PASS** | I verified in SymPy that dH/dh₊ = −½√γ(Tˣˣ − Tʸʸ) holds exactly for the densitized/√γ form; the bare-measure form differs at O(h²). Matched-flat-subtracted work closure is 6.8e-4 / 7.6e-4 at h = 0.4 (author). I recovered the h = 0.6 cases the author left as "—": at exact common sample times the residual/work is 6.5e-4 (ω = 0.4) and 1.8e-3 (ω = 0.8), the same as h = 0.4. |
| Held-out **2PN optical** (deflection, Shapiro) | **PASS (non-discriminating; see N1, N2)** | Raw samples match my own exact-RN mpmath quadrature: deflection ≤ 5.2e-10, fixed-b delay ≤ 2.8e-8, fixed-endpoint delay ≤ 3.3e-10, conserved b ≤ 1.8e-10. Free deflection fit vs exact: 4.000025 vs 4; 11.7647 vs 15π/4 = 11.7810; −2.35734 vs −3π/4 = −2.35619. Third-order fit terms 45.69 / −16.43 vs exact 128/3 / −16 (truncation). |
| Held-out **2PN orbital** | **PASS (non-discriminating)** | Raw advances match exact RN to ≤ 4.6e-9 for p/R_wall ≥ 30. Fit at e = 0.3 vs my exact series: 6π ✓; −π ✓; m²/p² 85.171 vs (3π/2)(18 + e²) = 85.247 (−0.09%); q²/p² −37.828 vs −37.840; q⁴/(m²p²) −0.813 vs −π/4 = −0.785 (fit truncation). |
| Held-out **2PN compactness / binding** | **PASS (consistency only)** | g00 to 1/ρ³ matches exact RN (−2m; 2m² + q²; −1.4988 vs −3/2 m³; −2.502 vs −5/2 mq²). Spatial part to 1/ρ²: 2m; 1.5007 vs 3/2 m²; −0.5009 vs −½ q². Komar/ADM = 1 − 6e-12 at every κ. Finite-difference Newton (N = 600, 1200) converges at second order; Richardson gives 177.1471 against collocation 177.1471 (charged, κ = 0.04). The prereg gives no quantitative binding target, so the κ² coefficients are a consistency measurement, not a falsification test. |
| Retirement condition: any held-out 2PN failure | **Not triggered** | — |

---

## Blocking findings
**0 blocking findings.**

## Non-blocking notes

**N1 — The 2PN optical and orbital tests cannot fail for this action (most important for the orchestrator).**
- `S_PathB` is Einstein–Hilbert plus matter, so by Birkhoff the exterior is RN up to exponentially small scalar tails.
- In `path_b_b3_geodesics.py`, `metric()` returns the analytic RN formula for r > R_box = 50.
- Every primary deflection ray (b ≥ 20 R_wall ≈ 58) and primary orbit (p ≥ 30 R_wall, r_peri > 50) therefore integrates the closed-form RN metric with the measured (M_ADM, Q). My exact-RN recomputation matches them to 1e-10.
- The "held-out" test reduces to two things: the BVP produced an RN exterior (enforced by its boundary conditions), and the quadrature is correct.
- Only the core-grazing rays (b ≤ 6 R_wall) and the isotropic map sample the numerical interior.
- The gate record should say the 2PN clause passes but is non-discriminating for this covariant action.

**N2 — The fixed-endpoint Shapiro second- and third-order free coefficients are fit-truncation artifacts, not 2PN measurements.**
- My exact RN series (b₀ = 1, endpoint angle fixed to the flat chord):

  | S | c₁ | c₂(m²) | c₂(q²) | c₃(m³) |
  |---|---|---|---|---|
  | 16 | 11.8629 | −52.59 | −2.231 | 1688 |
  | 32 | 14.6355 | −116.41 | −2.294 | 7454 |
  | 64 | 17.4081 | −244.31 | −2.325 | 31276 |

- Δb/m = 2S exactly, confirming the expansion parameter is Sm/b₀ (≈ 0.85 at S = 32 for the largest samples). c₃ ∝ S², so the series barely converges over the sampled range.
- The author's selected fit (S = 32) gives c₁ = 14.609 (−0.18%, fine). Its c₂ = −96.8 (exact −116.4) and q² = +0.874 (exact −2.29, wrong sign) are not physical. The same applies to the q² sign flips at S = 32 and 64.
- The data themselves are exact RN to 3e-10, so this is physics plus fit design, not a bug.
- Fixed-b delays are well behaved: c₁ = 15.86 / 18.64 / 21.41 and c₂ ≈ 23.1–23.4.
- Required wording for any downstream record: only c₁ is resolved; higher fixed-endpoint coefficients must not be quoted.

**N3 — ℓ ≥ 1 "stability" covers less than half an ℓ = 2 oscillation period.**
- The normalized core ΔQzz goes from +1 to −0.97 / −0.92 (charged / neutral; extrema at τ ≈ 10.8 / 10.2), so the period is about 20–22.
- High-EM has no extremum by τ = 12 and is at −1.06 and still growing in magnitude.
- The "1.040 late/early envelope" therefore cannot distinguish a bounded oscillation from slow growth.
- The author's wording ("persistence, not asymptotic stability") is honest. A real ℓ ≥ 1 claim needs τ of at least 3 periods (≳ 70).
- The ℓ = 1 and ℓ = 2 angular forms are correct: z·G(r) and (2z² − x² − y²)·G(r).
- The missing box30 stationary reference does not matter for Qzz, which vanishes by cubic symmetry for the spherical state. It does qualify the core-amplitude comparisons.

**N4 — The frozen-source superposition residual depends on the observable.**
- With the charge-number centre (author's table) the residual is ±2.35% at d20 and ±1.58% at d28.
- With matter-CoE it is −4.4% / −2.9% of a_E, the same for both test-charge signs and scaling as about −4m/ρ (m = 0.2144). That is consistent with the expected 1PN cross term (∝ N²/B³) plus the +3.25% / +2.3% preparation-charge rise (Q ∝ √γ).
- With total CoE (which includes the frozen source's field energy) it ranges from −0.6% to −7%.
- The report does not overclaim ("No exact superposition… claimed"). No quantitative 1PN cross-term validation exists.

**N5 — The spatial isotropic 1/ρ³ coefficients are unresolved.** The fit gives 0.172 and 0.026; exact is +½ m³ and −½ mq². These are shown in §8.9 without qualification. The g00 1/ρ³ coefficients are resolved.

**N6 — The gravitomagnetic test is a Coriolis test.** The uniform-curl shift h = (−B_g y/2, B_g x/2) is, to first order, a frame rotating at Ω = B_g/2. The test therefore checks the covariance of the lattice shift discretization rather than a sourced gravitomagnetic field. The sourced field appears only in the symbolic retarded-kernel derivation: I confirmed h₀ᵢ = +(κ/2π)∫T⁰ⁱ_ret/|x − x′| given □h̄ = −2κT and the B1-locked sign.

**N7 — Magnetic asymmetry explained quantitatively.**
- Initial J×B on the right body: −3.475085e-3 (parallel) vs +3.559493e-3 (antiparallel). I reproduced both to 7 digits with my own link-current/plaquette code.
- The 2.4% asymmetry equals the 2.4% difference in that body's initial kinetic current (∫J_y/Q = 0.19422 vs 0.19889). The cause is that superposed canonical phases ignore the partner's vector potential (initial-data effect).
- The live shift asymmetry (−1.80e-5 vs +1.01e-5) is reproduced by a point-geometry model with the point magnetic term ±1.853e-5. Antiparallel separation growth lowers the fitted a_x by 7.8e-6, predicting −1.79e-5 / +1.08e-5.
- The author's interpretation is sound and properly hedged. It could be made quantitative.

**N8 — The 5 non-finite orbits are numerical.**
- All 5 have r_peri < R_box = 50, where the unfactored interior-spline branch suffers endpoint sqrt cancellation.
- Exact RN advances there are regular (e.g. partial κ = 0.04, e = 0.3: 8.0903833e-2).
- Finite interior-branch orbits match exact RN to ≤ 1e-6.
- They do not affect the p/R_wall ≥ 30 fits and do not mask any physics.

**N9 — Continuation endpoints.** Neutral and partial stopped at κ = 0.13 because of a MemoryError under the 2 GiB address-space cap (exit 1; partial output emitted incrementally and archived), not a solver failure. Charged hit status 2 (min F = −8.5) at κ = 0.13; high-EM hit status 1 at κ = 0.10. §10's "following numerical failure" lumps these together. Methods §8.8 and the run history are accurate.

**N10 — Minor issues.**
- The Hamiltonian-verification fixtures probe a single node, and the `e_x` check is degenerate (predicted rate 0). Production `cartesian.py` differs from the verified copy only by TT diagnostic outputs (diffed), so the evolution code is covered.
- `scientific_summary.figure_visual_inspection_pending = True` contradicts `figure_visually_inspected = True`.
- Figure panel C plots only the window-unstable charge-centre ratio, which visually suggests a persistent 1.5% Coulomb deficit that the stable total-partition observable (≈ 1.000) does not show.
- 119 runs used an 8 GiB cap (not 2 GiB). All runs stayed within their caps; the maximum kernel HWM was 2.39 GiB, on an 8 GiB-cap run.

---

## Summary of independent checks performed

**Repository hygiene**
- HEAD = `9c444d7a…` confirmed.
- No tracked or staged changes.
- The preregistration diff since `0f407f40` touches only the §4 audit log, which predates B3.
- Zero `assert` statements in B3 tools or versions.
- The only reference to the preregistration is the forbidden-read guard in `path_b_b3_manifest.py`.

**Provenance (16-thread SHA-256 sweep)**
- B3: 15,859 unique (path, sha) pairs, 0 mismatches. All 12,559 artifacts match. All 12,252 files on disk under the data directory are listed.
- B1: 880 entries (550 unique), 0 mismatches.
- B2: 3,088 unique entries. 3 original-path mismatches are historical round-1 references, resolved by the preserved copies (hashes verified).
- `path_b_b3_versions/` matches `_scratch/path_b_b3/source_versions.json`.
- 241 PDE runs = 278 raw archives − 37 non-PDE.

**Run history**
- 284 entries = 279 started + 5 pre-child admission refusals.
- All started runs went through the guard with `limitsVerified == True`, swap cap 0, sampled swap 0, and no wall/CPU/inactivity deadlines, within cap.
- The 5 nonzero exits are 3 gravity MemoryErrors, 1 broadcasting bug (`verify_flat`, preserved source) and 1 analysis JSON-nan crash. Each has a separately named successor run, with no silent replay.

**SymPy / mpmath derivations (my own code)**
- ADM inversion (N = √(1 + h²), β = −h, γ = δ).
- Shift geodesic acceleration.
- TT work identity.
- Isotropic RN map and expansion to 1/ρ³.
- RN deflection to O(1/b³).
- RN perihelion advance at second order for e = 0.1 / 0.3 / 0.5.
- Fixed-endpoint and fixed-b Shapiro series at S = 16, 32, 64.
- Retarded shift-kernel sign.

**Numerical recomputations from the archives**
- Exact-RN comparison of all tol = 2e-12 null, fixed-b, fixed-endpoint and orbit samples for neutral, charged and high_em at κ = 0.015, 0.04, 0.08.
- The p/R_wall = 20 orbits, including the 5 non-finite ones.
- 3D initial-field ρE and J×B for h0.6, v0.2, s = ±1.
- d = 28 and d = 16 Coulomb fits across windows and centroid definitions.
- Frozen-source gravity vs exact RN, and the superposition residual by observable.
- Gravitomagnetic odd ratios and h-scaling.
- ℓ = 2 quadrupole time series.
- h = 0.6 TT matched-flat work closure.
- Finite-difference Newton convergence order.

All my scripts are in `/tmp/b3audit/`. No repository files were modified and nothing was committed or pushed.
