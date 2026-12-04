# Path B Stage B2 — Round 2 independent review (fresh Claude Opus, non-author)

## 1. Verdict: **`REVISE`** — narrow and analysis-level; nothing triggers retirement

The literal `S_PathB` at (η_w, α_em) = (1, 0.010) and (2, 0.010), with unchanged B1 states, parent action and evolution Hamiltonian:

- **Clauses (a), (b) and (c) still pass.** The only Round 2 change to the stationary stack is the N1 deduplication.
- **Round 1 B2 is closed.** The curved-consistent boundary data and the corrected attribution are right.
- **Round 1 B1 is closed in substance.** The study now has five boxes, two resolutions, both boundary conditions, and multi-model fits.
- **One new blocking finding (B1-R2).** The package's primary number is the common-limit fit at g = 2e-4: −4.29e-5 (charged) and −1.01e-4 (high_em). It is not a composition difference in the zero-gradient limit.
  - About 90% of it is a deterministic term, −g·αQ²/(4πE), injected by the O(g²) part of the new curved boundary data. I measured and identified it.
  - The common-limit model forces flat and curved runs to share an intercept, but at fixed g their intercepts differ by exactly that term.
  - With the term removed and my extra resolutions added, the curved family gives (1 ± 3)×10⁻⁶ (charged) and (0 ± 7)×10⁻⁶ (high_em).
  - So clause (d) passes in substance. The package text ("does not resolve a nonzero residual") is weaker than the evidence and gives the wrong reason for the negative numbers. Every one of the author's 72 fits is negative, at about 5 fit-SE. Zero falls inside the range only after the ±2 SE expansion.

All my scripts and outputs are in `/var/projects/_review_scratch/pathb_b2_r2-claude/`. I modified, staged and committed nothing in the repo.

## 2. Round 1 findings

| Finding | Status | Basis |
|---|---|---|
| **B1** (joint h→0, R→∞ extrapolation) | **CLOSED in substance**; follow-up in B1-R2 | Five coarse and three fine boxes, both boundary conditions, separate and common fits. My refit reproduces every number exactly. |
| **B2** (flat boundary data inject an O(gC/R) core field) | **CLOSED**; one extension in B1-R2 | SymPy confirms the exterior solution. My own Gauss solve reproduces the core-field coefficients. The "causally clean" claim is gone. |
| N1 (duplicate row) | CLOSED | `methods.md:409` now has the `secondary_charged \| 0.03 \| 50` row once. The analysis has 21 unique keys, merged from 22. |
| N2 (tautological magnetic-field check) | CLOSED | The author now compares two genuine routes. My own vector-calculus SymPy check gives B − v×E = 0, and a sign ablation fails as expected. |
| N3 (notation clash with Paper 4) | CLOSED | `methods.md:176–183`. I checked the exponents by hand: AB² = c^(−1/2), c^1 and c^(−2) for the three metric paths. |
| N4 (Komar = ADM is a consistency check) | CLOSED | `methods.md:328`. |
| N5 / N6 / N7 (charge-center scope, core vs global observables, lapse controls) | CLOSED | Prose is scoped correctly. Lapse controls are matched at h = 0.3 for both boxes and both boundary conditions. |

## 3. New findings

### Blocking

**B1-R2 — the curved boundary data carry an O(g) relative composition term; the common-limit model and the primary estimate are mis-specified.**

- **Where it comes from.** Expanding φ_ext = (C/r)·exp[(kg/2)(z − r)] one order further gives (kg)²C(z − r)²/(8r). Its −2z piece is a uniform interior field (kg)²C/4 that does not depend on R. Acting on charge Q, it predicts a relative shift of −(k/2)²·g·αQ²/(4πE).
- **Measured with the author's unchanged solver at h = 0.3, as g-slope ÷ prediction:**
  - curved GR, R = 24 / 48 / 96: 1.002 / 1.001 / 0.999 (charged) and 1.007 / 1.003 / 1.000 (high_em);
  - linear through g = 4e-4 (step ratio 2.002);
  - flat boundary data, R = 48 / 96: 0.002–0.006, i.e. absent;
  - lapse-only curved: 0.251 / 0.250, the predicted (k/2)² = 1/4.
- **Size.** At g = 2e-4 the term is −3.71e-5 (charged) and −8.86e-5 (high_em), against central estimates of −4.29e-5 and −1.01e-4.
- **Neutral control.** The neutral residual (−8.2e-6) scales as g². After removing it, the neutral four-resolution limit is 1.0000001.
- **Required.** The fix should be the author's own runs, since my runs are not package evidence:
  - add matched g = 1e-4 (and 4e-4) runs and report the g→0 limit, or correct for the term analytically;
  - stop pooling flat and curved runs under one shared intercept at fixed g;
  - restate the primary estimate;
  - disclose in §6.1 that `curved_exact` removes the O(gC/R) dipole but adds an R-independent O(g²C) uniform field.

### Non-blocking

- **N1-R2 — the h² model is adequate, but two-level Richardson slightly under-corrects.** My five-level ladder at R = 24 (curved, h = 0.3 to 0.075) and four-level ladder at R = 48 give an observed order p = 2.04–2.15. The true h→0 value is higher than the author's two-level value by about 8e-6 (charged) and 1.7e-5 (high_em). Add a third resolution.
- **N2-R2 — time windows.** The author's windows all end by τ = 12 and differ by less than 1e-6. Extending to τ = 24 shifts the differences by +8e-5 (charged) and +1.5e-4 (high_em) at h = 0.3. This is O(h²) numerics: at h = 0.15 the shifts drop by factors of 3.6–3.9, and after Richardson the [0,24] and [0,12] windows agree to within 6e-6. It is box-independent and linear in g.
- **N3-R2 — the flat-only fit is the weaker lever.** It gives −4.6e-5, but the result is model-sensitive: the (3,1) model gives −4e-6. That spread is R-extrapolation uncertainty in the flat family, not physics.
- **N4-R2 — figure panel H.** The charged series is drawn exactly under high_em, because the coefficient does not depend on the state. Cosmetic.
- **N5-R2 — timing of the fit policy.** It was saved at 23:53Z. That is after the first neutral runs started (23:46Z) but before any charged or high_em run (from 00:01Z). Acceptable.

## 4. Independent verification ledger

**Hygiene**
- HEAD is `645cfd86…`. `git diff 645cfd86` is empty and nothing is staged. All locked commits are ancestors, and no locked area has modified files.
- Hashes match: 410/410 current artifacts, 5/5 historical-path resolutions, and 880/880 B1 entries (550 unique files).
- Run history:
  - The first 50 entries equal the archived Round 1 manifest verbatim (canonical sha `369f8a05…`).
  - The 60 appended entries all used the guard with a 2 GiB cap, zero swap and no deadlines. 59 started and 1 was an unstarted admission refusal, disclosed and re-admitted as `_admission2`. Peak memory was 500.6 MiB.
  - The executed source hashes equal the current files.
- The solver diff against the archived Round 1 version contains only the boundary-condition option and diagnostics.
- There are no physics-target assertions. The only reference to the preregistration is the manifest's guard that forbids reading it.

**Closure checks**

| Quantity | Author | Reviewer |
|---|---|---|
| div(e^(−kgz)∇φ_ext) | 0 | 0 (Cartesian 3D; three form ablations fail) |
| Weighted flux | −4πC | −4πC (direct sphere integral) |
| C vs B1 tail | — | Agree to 1e-10, same sign |
| (E_z,flat − E_z,curved)·R/(gC), GR, R = 24 → 96 | 0.775204 → 0.831642 | 0.775204 → 0.831642 (my own Gauss solve) |
| Same, lapse-only, R = 24 / 48 | 0.388799 / 0.408736 | 0.388799 / 0.408736 |
| All 60 raw a/(−g), P_imp slopes, ΔH/H, ΔQ/Q, Gauss maxima | as tabulated | identical; new-run maxima 1.355e-7, 6.7e-16, 5.30e-11 |
| Common fit a0 (charged / high_em) | −4.294064e-5 / −1.012890e-4 | identical, as are SE, RMS, model ranges and expanded envelopes |

**My own integrator** (RK4 time stepping, direct sparse Gauss solve, different boundary plaquettes; ΔH ≤ 6e-10)

| Composition difference | Mine | Author |
|---|---|---|
| charged − neutral, curved, R = 24, h = 0.3 / 0.15 / 0.1 | 3.540e-3 / 3.299e-3 / 3.257e-3 | 3.514e-3 / 3.291e-3 / 3.253e-3 |
| charged − neutral, flat, R = 24, h = 0.3 | −2.447e-3 | −2.473e-3 |
| high_em − neutral, curved, R = 24, h = 0.3 | 8.649e-3 | 8.566e-3 |
| Fixed-box h→0, charged / high_em, R = 24 | 3.2242e-3 / 7.7324e-3 | 3.2250e-3 / 7.734e-3 (author's solver, five levels) |

**Where the −4.3e-5 / −1.01e-4 comes from**
- It is the gap between a coarse-grid R→∞ intercept (+2.82e-4 / +8.08e-4) and an h² correction (about −3.2e-4 / −8.9e-4).
- Of the result, −3.71e-5 / −8.86e-5 is the boundary-data term above (O(g²) absolute, linear in g, proportional to αQ²/E). That is why the high_em/charged ratio is 2.36, tracking αQ²/E (2.39) rather than f_EM (2.08).
- The two-level Richardson under-correction adds roughly −8e-6 / −1.7e-5.
- It is **not** metric curvature of order gR: the term is box-independent from R = 24 to 96. It is not a finite-τ effect, not an O(1/R³) truncation, and not a physical O(g⁰) composition violation. In the continuum, the exact momentum balance for this metric gives zero at O(g).
- Curved family, g→0, with the extra resolutions and an h⁴ term: **+1.05e-6 ± 3.1e-6** (charged; model range −9.4e-6 to +3.2e-5) and **+7e-8 ± 7.2e-6** (high_em; model range −2.3e-5 to +7.0e-5).

## 5. Pre-registered gate B-G2, evaluated literally

| Clause | Result |
|---|---|
| (a) P_x/v → E_rest/c², with Poincaré stress cancelling the 4/3 | **PASS** (unchanged; the boost check is now non-tautological) |
| (b) δln E = δln ω = δln R = −U, with s_cov derived | **PASS** (s_cov = −1/2 isotropic; the other paths are relabelled p_R and s_σ) |
| (c) M_grav/M_in = 1, independent of R and f_EM | **PASS** (Komar = ADM, presented as a stationary consistency check) |
| (d) a_charged = a_neutral, with the violation converging to 0 under refinement | **PASS in substance on reviewer evidence.** The g→0, h→0, R→∞ difference is zero to a few ×10⁻⁶. The package's own evidence still needs B1-R2 before it shows this, so the clause is **formally pending the revision** |
| Retirement conditions | **None triggered**: no 4/3 anomaly, no f_EM-dependent M_grav/M_in, no divergence between charged and neutral free fall |
