# Path B Stage B2, Round 3 independent review (fresh Claude Opus, non-author)

## 1. Verdict: **`SCOPED CLEAR`**

**Scope:**
- the literal `S_PathB` at (η_w, α_em) = (1, 0.010) and (2, 0.010);
- the unchanged B1 states;
- a prescribed static weak-gradient background, with G_ind supplied and no force between mouths derived;
- classical fields;
- an axisymmetric finite-box lattice, stepped with leapfrog at dt = h/10;
- composition universality resolved only to the package's stated sensitivity envelopes, not to MICROSCOPE level.

There are no new blocking findings and no retirement condition is triggered.

I modified, staged, committed and pushed nothing. My scripts, outputs and a copy of this review (`claude_review_r3.md`) are in `/var/projects/_review_scratch/pathb_b2_r3-claude/`.

## 2. Disposition of Round 2 findings

| Finding | Status | Basis |
|---|---|---|
| **B1-R2** (uniform O(g²C) boundary field; pooled fixed-g intercept) | **CLOSED** | See below. |
| N1-R2 (third resolution, measured p) | **CLOSED** | p is measured from 3–4 grid levels and h²+h⁴ fits are added. Both reproduce exactly. |
| N2-R2 (time windows) | **CLOSED** | No action was required. The three-window spread is inside the envelopes. |
| N3-R2 (flat-only fit is the weaker lever) | **CLOSED** | Flat runs are now fitted separately and disclosed. Refinement in N1-R3. |
| N4-R2 (Panel H overlap) | **CLOSED** | Open charged circles around filled high-EM diamonds are clearly distinguishable. |
| N5-R2 (policy timing) | **CLOSED** for Round 2 | A Round 3 analogue is N3-R3. |

**Why B1-R2 is closed:**
- **My own SymPy check confirms the term.** The second-order term is k²C(z−r)²/(8r). Its part linear in z is −k²Cz/4, which gives a uniform field E_z = +(kg)²C/4. The remaining pieces give fields that are odd in z, so they exert no net force.
  - The weighted Laplace residual is about 1e-138.
  - A sign-flipped variant fails the residual check, as it should.
  - The flux is −4πC to about 1e-16.
- **The slopes match.** From the B1 states I get −0.185288784341, −0.0463221960852, −0.443093218756 and −0.110773304689, which match the package to 12 digits.
- **Disclosure is accurate.** §6.1 and §7.1 correctly state that `curved_exact` adds an R-independent O(g²C) field and that the flat boundary does not supply it.
- **Fitting is clean.** In the code each boundary condition has its own free intercept, and no target value of 0 or 1 is imposed. The analytic route subtracts only βg, and only from the curved runs.
- **The measured slopes match the prediction.**
  - Curved gradient slopes agree with β to 0.1–0.8% at R ≥ 48.
  - Curved-minus-flat slopes agree to ≤0.1% (quadratic form).
  - Lapse-only slopes come out at ¼ of the GR slopes, as predicted.

## 3. New findings

**Blocking: None.**

**Non-blocking:**

- **N1-R3 — the negative flat-BC limits are extrapolation bias.** The package should say this, not just "retained as sensitivity".
  - **The known limit.** Take D(R) = flat − curved at matched (R, h = 0.3, g = 2e-4). Its exact R→∞ limit is −βg: +3.706e-5 (charged) and +8.862e-5 (high_em).
  - **Degree 4 recovers it.** Fitting D with a degree-4 polynomial in x = 24/R through the five boxes gives +3.604e-5 and +8.627e-5.
  - **Degree 2 does not.** The primary model's degree 2 gives −9.8e-6 and −2.2e-5, a bias of −4.7e-5 and −1.1e-4. That bias is the whole flat-versus-curved gap.
  - **Refitting the flat family at higher degree gives zero.**
    - Degree 3: −3.0e-6 ± 0.6e-6 (charged), −6.1e-6 ± 1.5e-6 (high_em).
    - Degree 4: +1.2e-6 ± 2.3e-6 (charged), +3.3e-6 ± 6.0e-6 (high_em).
  - **Curved is also degree-sensitive, but within the envelopes.** At degree 3, curved gives −7.2e-6 (charged) and −1.77e-5 (high_em). Both sit inside the stated expanded ranges.
- **N2-R3 (cosmetic):** in Panels A/B, and for the boundary-condition/state pairing in Panel I, the legend draws R = 48 and R = 96 identically. From the data, the dashed lines are R = 48.
- **N3-R3 (provenance):** the Round 3 study config, including the crossed design, was last modified at 01:33:20Z. By then 25 of the 81 new PDE runs had finished; the first started at 01:27:43Z. So "saved before inspecting the new PDE results" cannot be confirmed from the files. The impact is nil: exclusions are rank-only, and the result holds under my extended models.
- **N4-R3:** because dt = h/10, the leapfrog time-step error is part of the measured h² term. The methods should call h→0 a joint space–time limit.
  - My dt-converged RK4 gives a/(−g) that differs by −1.28e-4 to −3.6e-5 across the runs I checked, scaling as (2/3)² between h = 0.3 and h = 0.2.
  - It shifts the composition difference by +1.8e-5 at h = 0.3.

## 4. Independent verification ledger

| Check | Package | Reviewer (own code) |
|---|---|---|
| HEAD / `git diff 645cfd86` / staged | 645cfd86 / empty / empty | Same. All locked commits are ancestors. |
| Artifact, historical-path and B1 hashes | 774 / 9 / 880 | 774/774, 9/9, 880/880 (550 unique files); 0 mismatches. Only 4 Round 2 artifacts changed (report, methods, figure, analysis), all with preserved historical copies. |
| First 110 run records | verbatim | Equal to the archived Round 2 manifest. |
| 91 appended runs | guarded | 81 PDE runs + 10 others. All guarded: 2 GiB cap, zero swap, no deadlines, exit 0. Source hashes match the current files. Peak memory 654 MiB. |
| Solver `path_b_b2_axisym.py` | unchanged | Same hash (b62c55ee…) in Round 2 and all Round 3 runs. |
| Preregistration reads / assertions | 0 | Only the manifest's forbid-guard mentions the preregistration; no assertions. |
| Raw a/(−g), 141 cases × 3 windows | tables | Max difference 4.3e-14. |
| Fixed-g limits (g = 2e-4) | flat −3.952e-5 / −9.464e-5; curved −3.433e-5 / −8.487e-5 | Identical. |
| Triple limit, curved, direct | +2.0394e-6 ± 2.98e-6 / +2.3757e-6 ± 6.70e-6 | Identical. |
| Triple limit, curved, analytic | +7.179e-7 ± 2.33e-6 / −6.134e-7 ± 5.23e-6 | Identical. |
| Triple limit, flat, direct / analytic | −3.699e-5 / −3.487e-5 (charged); −8.866e-5 / −8.347e-5 (high_em) | Identical. |
| Neutral, curved direct / analytic | 1.00000047 / 1.00000003 | Identical. |
| Fit counts (admissible / excluded) | curved 342/36 direct, 270/0 analytic; flat 156/96, 168/12 | Identical. All model ranges and expanded envelopes match to 7 significant figures. |
| Richardson p | neutral 2.01–2.02, charged 2.09–2.14, high_em 2.05–2.09 | Identical. These ranges are for the curved runs; the flat ladders give 2.066 (charged) and 2.030 (high_em). |
| Conservation, new runs | 1.355e-7 / 6.66e-16 / 1.097e-10 | 1.3552e-7 / 7.2e-16 (different reference sample) / 1.0968e-10 |
| My own discrete Hamiltonian at t = 0 (5 new runs) | — | H, z_CoE, Q+ and Gauss agree to 3e-16. My hand-derived forces match finite differences of my H to 1e-7–1e-9. |
| My own leapfrog at the same dt (4 runs, curved and flat) | trajectories | z_CoE agrees to ≤1.5e-16, a/(−g) to ≤2.4e-14. |
| My own dt-converged RK4 | — | Differences are O(dt²) and absorbed by the h-extrapolation (N4-R3). |
| Figure, 12 panels | — | Every value I checked matches the tables. Legible. Panel H is fixed. Legend nit is N2-R3. |

## 5. Pre-registered gate `B-G2`, evaluated literally

| Clause | Result |
|---|---|
| (a) P_x/v → E_rest/c², with Poincaré stress cancelling the 4/3 | **PASS** — the stationary and boost stack is byte-identical to Round 2. |
| (b) δln E = δln ω = δln R_eq = −U, with s_cov automatic | **PASS** — unchanged. |
| (c) M_grav/M_in = 1, independent of R and f_EM | **PASS** — unchanged. |
| (d) a_charged = a_neutral, with the violation converging to 0 under grid refinement | **PASS** — curved results below; measured convergence order p ≈ 2.0–2.1; every envelope contains 0; flat agrees once the R-polynomial degree is adequate. |
| Retirement / stop conditions | **None triggered** — no persistent 4/3 anomaly, no f_EM-dependent M_grav/M_in, no charged/neutral divergence. |

Clause (d) curved-BC results, direct and analytic routes:
- **charged:** +2.0e-6 ± 3.0e-6 and +7e-7 ± 2.3e-6.
- **high_em:** +2.4e-6 ± 6.7e-6 and −6e-7 ± 5.2e-6.

Across every model I tried, the composition difference in the triple limit is zero to about ±1e-5 (charged, 3.1% EM fraction) and about ±2e-5 (high_em, 6.3% EM fraction). That is at most about 3e-4 of the EM fraction. On the coarse grid (h = 0.3) the same quantity is +2.8e-4 / +8.1e-4, and it refines to zero at order p ≈ 2.

The MICROSCOPE figure (3.44e-12) belongs to the M_grav/M_in retirement condition, not to clause (d).

One background waiting loop timed out and was stopped. It only polled for the two high_em/neutral re-integrations (R = 48, h = 0.20, g = 1e-4). Both had already finished before it was stopped, and I read their full output before writing the review, so it changes nothing in the verdict or ledger.

**The verdict stays `SCOPED CLEAR`.**
