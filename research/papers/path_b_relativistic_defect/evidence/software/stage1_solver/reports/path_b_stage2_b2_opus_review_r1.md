# Path B Stage B2 — independent review (fresh Claude Opus, non-author)

Nothing tracked was modified, nothing staged or committed. Every check below was recomputed by my own scripts in `/var/projects/_review_scratch/pathb_b2-claude/`.

## 1. Verdict: **`REVISE`** (a targeted fix; nothing triggers retirement)

**Scope.** This covers the literal `S_PathB` at (η_w, α_em) = (1, 0.010) and (2, 0.010), with the six bound B1 states and no retuning.
- B-G2 clauses **(a), (b) and (c) pass**. I reproduced them from scratch to 1e-10 or better.
- **Clause (d) is not shown by the package.** At a fixed box, the charged−neutral difference converges under grid refinement to a nonzero, box-dependent value (−0.002811 at R=24, −0.001518 at R=48). Only two box sizes were run, and the package itself says the infinite-domain precision is unresolved.
- My independent box scan, plus h→0 extrapolation, puts the doubly extrapolated difference at about −1×10⁻⁴ (charged) and −3×10⁻⁴ (high_em). Both are consistent with zero at the ≲4×10⁻⁴ level. So the physics looks sound; the evidence is not yet in the package.

## 2. Blocking findings

**B1 — Clause (d) is not demonstrated.**
- `path_b_stage2_b2_methods.md:639–645`: the h→0 estimates are 0.997187 (charged, R=24) and 0.998480 (charged, R=48), against 0.999998 for neutral. These sit at a fixed box, so the offset does not go to 0 under grid refinement.
- Two boxes cannot separate a constant from 1/R and 1/R² terms.
- `path_b_stage2_b2.md:10` itself states "An infinite-domain charged PDE equivalence precision is unresolved."

*Required:* at least 4 box sizes (or curved-consistent Gauss boundary data, see B2), and a joint h→0, R→∞ extrapolation of (a_ch − a_neu)/(−g) with an uncertainty, for both charged and high_em.

**B2 — The box offset is attributed to the wrong mechanism, and the "causally clean core" claim is false.**
- `methods.md:516` says "The Coulomb field itself reaches the boundary at t=0. Consequently global field-energy centroids … can have boundary bias even while the defect core is causally clean."
- The dominant finite-box term actually comes from the single initial Gauss solve. `path_b_b2_axisym.py:76–77` imposes the *flat* Coulomb potential `profile(...)[6]` as Dirichlet data on the ghost cells. But the elliptic operator is curved: B/A = e^(−2gz) for the GR-like metric, e^(−gz) for lapse-only.
- The static curved exterior has an extra term, +g·C·z/r (half that for lapse-only). Leaving it out puts a spurious field of order gC/R on the core at t=0. That is a real force on the charge, not just CoE bookkeeping.
- **Ablation:** I kept the same box and the same missing tail, and only added that term to the Dirichlet data (`curvedD` below):

| run (h=0.3, R=24) | author boundary data | curved boundary data |
|---|---|---|
| charged, GR-like | −0.00245 | +0.00357 |
| high_em, GR-like | −0.00576 | +0.00872 |
| lapse-only (shift) | — | +0.0030, exactly half of the GR shift (+0.0060) |

- The high_em shift is 2.40× the charged shift. That tracks αQ²/E (2.39), not f_EM (2.08).
- Under curved boundary data, the core observables (matter, charge and r<12 energy centroids) are box-independent from R=24 to 48. Their values equal the R→∞ extrapolations of the author-boundary runs.
- With author boundary data the offset ≈ −0.75 × (I_tail,cyl/E). With curved data it is ≈ +1.2 × (I_tail,cyl/E). The missing tail therefore sets the *scale*, but the boundary data sets the *sign and coefficient*.
- The lapse-only "collapse" to +0.000365 is not evidence for a tail mechanism either. Lapse-only with curved boundary data gives +0.0038 at R=24.

*Required:* correct the prose at `methods.md:516` and `path_b_stage2_b2.md:10`, and adopt curved-consistent initial data or a box sequence.

## 3. Non-blocking observations

- **N1.** Duplicate row at `methods.md:403–404` (`secondary_charged | 0.03 | 50` twice). It comes from identical entries in `analysis.json.gz` `gravity_checks[20]` and `[21]`.
- **N2.** The "transformed magnetic-field identity checks exactly" claim rests on a check that cannot fail. `path_b_b2_boost.py:48–49` defines Bphi = γ·v·E_r·sinθ and then subtracts v·Eperp, which is the same quantity, so the residual is always 0. The physics is right: my SymPy Lorentz transform of F_μν gives F₁₃ = −γ·v·E_⊥,rest, i.e. B = (v/c²)×E. The check itself carries no information.
- **N3. Notation clash with Paper 4.**
  - B2's "p for R_coord" (`methods.md:176`) is a radius exponent. Paper 4 Eq. `covrim` (`manuscript.tex:349`) uses p for the rim dimension.
  - The values agree: Paper 4's s_cov = (1−p)/2 at p=2 gives AB² = 1+(p−1)U, i.e. −1/2, matching B2's GR-like result. B2's a_E = 1/2 with p_R = (1−s)/(p+q) = 1/2 corresponds to Paper 4's q=1 point, where the two loci coincide.
  - B2's "s_cov" entries for the lapse-only (1) and space-only (−2) paths are not Paper 4's s_cov, which is defined only for the isotropic metric. Rename them (e.g. p_R, s_σ).
- **N4. Clause (c) is a consistency check.** Komar = ADM is a theorem for stationary solutions, so it confirms the solver rather than measuring equivalence independently. M_in at κ>0 is not computed directly; M_in = M_ADM follows from covariance of the assumed parent. The variation of M_ADM/E_flat with κ and f_EM is physical self-binding, not a violation. Say this explicitly.
- **N5.** At `methods.md:659`, "charged core charge-center … much less box dependent" is supported only by the flat-boost endpoint velocities. In gravity drops with the author boundary data, my charge-centroid offset is *more* box-dependent than the CoE (−0.0045 → −0.0001 for R=24→96).
- **N6. Only the total CoE (or total momentum) is a valid equivalence observable** over τ=12. In the charged defect the release excites an internal EM–matter dipole response: the EM-energy centroid falls at about 0.70 g and the matter centroid at about 1.009 g.
  - Endpoint centroids taken from the archived fields are dominated by internal oscillation (neutral: a_Q = 1.017, a_N = 0.863).
- **N7.** Lapse-only offsets also depend on R and on boundary data (h=0.3):
  - author boundary data: +0.00079, +0.00064, +0.00059 at R=24/48/96
  - curved boundary data: +0.0038, +0.0022, +0.0014
- **N8.** The rest-drop initial data is the flat state prepared in the gradient, so it carries O(g) breathing. This is disclosed and acceptable.
- **N9.** The brief names `path_b_b2_pde.py`; the PDE code is actually `path_b_b2_axisym.py`. I read it line by line:
  - metric weights, the ρ=0 axis, vacuum ghosts, link hopping and gauge forces, plaquette curl/weights and CoE weights are all correct;
  - no sign errors;
  - the dynamic wall condition is immaterial: my "frozen normal flux" ablation changes the result by 7e-6.

## 4. Independent verification ledger

**Hygiene**
- HEAD is `645cfd8639bc…`. `git diff 645cfd86` is empty, nothing is staged, and nothing under `research/papers` is newer than the B1 manifest.
- Hashes: B2 manifest 1397/1397 entries match (723 unique files); B1 880/880 match.
- `run_history`: all 50 runs used `s11c_guarded_run.py` with a 2 GiB cap, zero swap and no deadlines. Two refused admissions and two exit-1 attempts are retained (one of them is the excluded cold start). Peak kernel HWM was 756 MiB.
- No physics-target assertions; the only guards are finiteness/convergence checks raised after the raw output is written. The only preregistration reference is a forbidden-read guard in the manifest script.

**B2-A — boosted inertia.** I integrated directly in the lab frame in 3D, over all space with the analytic Coulomb exterior. SymPy metric variation reproduces the author's rest-stress table exactly; an EM-sign ablation leaves a residual of a′²/α.

| quantity | author | reviewer |
|---|---|---|
| charged, v=0.2: E_χ / E_Φ / E_EM | 35.7503718915 / 149.085377297 / 5.90053331963 | 35.75037189 / 149.0853773 / 5.90053332 |
| charged: P_EM/(γ·v·I_E) | 7.60699781/5.70524836 | 1.3333333334 |
| charged: P_matter/(γv) | 179.27562922 | 179.2756292 (= E_matter − I_E/3) |
| max \|E/(γE₀)−1\|, all states | 2.3e-11 | ≤ 8.2e-12 |
| max \|P/(γvE₀)−1\|, all states | 1.8e-11 | ≤ 5.4e-12 |

**B2-B — uniform-metric scaling.** My own fixed-charge BVP:

| quantity | author | reviewer |
|---|---|---|
| E/(A·E_flat), w/(A·w_flat), U=0.01, GR-like and lapse-only | 1 | 1.0000000000000 |
| R_ψ,rms / (R_flat/B) | 1 | 1.000000000000 |
| f_EM − f_EM,flat | ~1e-14 | ~1e-16 |
| fixed-frequency ablation, charged ΔQ/Q | −0.0514681443285 | −0.0514681443 |
| fixed-frequency ablation, charged E residual | −0.0433002249902 | −0.0433002250 |
| fixed-frequency ablation, high_em ΔQ/Q | −0.0807363276682 | −0.0807363277 |
| fixed-frequency ablation, high_em E residual | −0.0684649833146 | −0.0684649833 |

Analytic map (u, f, a, w) → (u₀(Br), f₀(Br), A·a₀(Br), A·w₀) gives every sector ∝ A and σ ∝ AB². This yields (a_E, p_R, s_σ) = (½, ½, −½) for GR-like, (1, 0, 1) for lapse-only, and (0, 1, −2) for space-only.

**B2-C — self-gravity.** My own `solve_bvp` (singular-term form, κ continuation) for all six states:

| state, κ | author M_ADM | reviewer M_ADM |
|---|---|---|
| charged 1e-6 | 186.882388762 | 186.88238876208 |
| charged 1e-3 | 186.644241343 | 186.64424134307 |
| charged 0.03 | 179.623718897 | 179.62371889727 |
| neutral 0.03 | 139.878234667 | 139.87823466741 |
| high_em 0.03 | 329.517774781 | 329.51777478056 |
| partial 0.03 | 154.823407503 | 154.82340750332 |
| secondary_charged 0.03 | 73.3231156101 | 73.32311561008 |

- Komar/ADM = 1 ± ≤1.4e-11 (one case, high_em at R=70, is 1+1.1e-10). K_vol = K_surf to about 1e-12. N(0) for charged at κ=0.03 is 0.878628384 in both.
- Linear binding slopes: neutral −1.11172, charged −1.27499 (both match the author).
- First law at κ=0.03 (±0.001 charge steps): 0.99999988 / 0.99999990 / 0.99999986 / 0.99999987 (charged / high_em / neutral / partial). Author: 1+5.8e-8 / 4.8e-8 / 6.9e-8 / 6.6e-8. Both are at the O(δQ²) finite-difference level.
- The spherical ODEs, RN exterior, both tails (D/R and 2D/R) and the K_surf formula agree with my hand derivation. The geodesic in SymPy gives g(3v²−1) for GR-like and g(2v²−1) for lapse-only.
- **Excluded cold start:** secondary_neutral at κ=0.03, R=70 converges cleanly by continuation (status 0, 2248 nodes). M_ADM = 67.31216059274, equal to the R=50 value to 1.4e-13. The failure was a cold-start numerical issue, not nonexistence, as the author stated.

**B2-D — live PDE.**
- From the archived fields I rebuilt the lattice energy functional myself. It reproduces the author's H and z_CoE histories to 1e-16. Refitting all 29 histories reproduces every a, v_CoE, drift, Gauss and P ratio in the tables.
- My own RK4 lattice code reproduces the author's offsets:

| offset (charged − neutral) | author | reviewer |
|---|---|---|
| h=0.3, R=24 | −0.002473 | −0.002454 |
| h=0.15, R=24 | −0.002726 | −0.002721 |
| h=0.15, R=48 | −0.001436 | −0.001431 |
| Richardson, R=24 / R=48 | −0.002811 / −0.001518 | −0.002811 / −0.001518 |

- In my runs H drift is 1e-11 to 4e-10, Q drift 5e-10, Gauss 7e-10.
- **Box scan, (a_ch − a_neu)/(−g), h=0.3, GR-like:**

| R | charged, author bc | charged, curved bc | high_em, author bc | high_em, curved bc |
|---|---|---|---|---|
| 24 | −0.002454 | +0.003570 | −0.005761 | +0.008720 |
| 36 | −0.001615 | — | −0.003730 | — |
| 48 | −0.001171 | +0.001999 | −0.002659 | +0.004945 |
| 72 | −0.000703 | +0.001456 | −0.001532 | — |
| 96 | −0.000457 | — | −0.000943 | — |

- A joint fit with a common R→∞ limit (rms 7–9e-5) gives a₀ = +2.5e-4 (charged) and +6.8e-4 (high_em).
- The grid shift is R-independent: −2.68e-4 vs −2.60e-4 (charged) and −7.51e-4 vs −7.34e-4 (high_em), at R=24 vs 48. Its Richardson factor is −3.6e-4 and −1.0e-3.
- **Doubly extrapolated result:** charged ≈ −1e-4 (range −2.2e-4 to +0.9e-4), high_em ≈ −3e-4 (range −4.2e-4 to +1.3e-4).
- **Flat boosts and 1PN controls:** charged deceleration −2.393e-5 → −5.388e-6 for R=24→48 (×4.44). Moving controls: neutral GR-like 0.97072 vs 1−3v̄² = 0.97078; neutral lapse 0.97965 vs 0.98052. The charged GR-like / lapse values after flat-boost subtraction are 0.96808 / 0.97998, consistent once the rest offset is included.

## 5. Pre-registered gate B-G2 (literal)

| Clause | Result | Basis |
|---|---|---|
| (a) P_x/v → E_rest/c², with Poincaré stress cancelling the 4/3 | **PASS** | EM weight is exactly 4/3; matter supplies −I_E/3; total ratio is 1 ± 1e-11. The live neutral boost gives P/(γvE) = 1.0001. |
| (b) δln E = δln ω = δln R = −U, and s_cov derived | **PASS** | Exact for the GR-like path; s_cov = −½ matches Paper 4 at p=2 (see N3). |
| (c) M_grav/M_in = 1, independent of R and f_EM | **PASS** (caveat N4) | Komar/ADM = 1 ± 1e-11 across six states, κ up to 0.03, and R = 35/50/70. |
| (d) a_charged = a_neutral, with the violation converging to 0 under refinement | **NOT DEMONSTRATED → REVISE** | The fixed-box limit is nonzero and box-dependent (B1); the mechanism is misattributed (B2). My runs indicate it converges to 0 within ≲4e-4 after joint h→0, R→∞ extrapolation. |
| Retirement conditions | **None triggered** | No persistent 4/3 anomaly, no f_EM-dependent M_grav/M_in, no divergence between charged and neutral free fall. |

The scratch folder has a short summary (`review.md`) plus all my scripts and run outputs (`runs/*.json`). The full review is this message.
