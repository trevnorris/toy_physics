## Path A Stage A2: independent audit

I did not modify, stage or commit anything. My verification scripts are in `/var/projects/_review_scratch/a2-claude/`, outside the repository: `sym_checks.py`, `v2b_lock.py`, `geodesic_curved.py` and `flrw_check.py`.

### 1. Git baseline, manifest and guards: all pass
- **Git state:** `HEAD` is `276c43ad0232b651320075a1adbc07dbc217f2cd`. The `--diff-filter=MD` diff and `git diff --cached` are both empty.
- **Manifest hash:** the manifest's sha256 is `b0243dc9…570db` and matches the `.sha256` file.
- **Payload re-hash:** all 77 manifest artifacts match on sha256 and size, with nothing missing. Every A2 data file, script, report and the figure is listed. The two immutable inputs also match: `neutral_up.json.gz` (`3ae4007f…`) and `manuscript.tex`.
- **Guard receipts:** there are 25 runs, one-to-one with the `_scratch/s11c/path_a_stage2_a2_*` folders, and all 225 receipt hashes match. For every run:
  - `limitsVerified` is true and `memory.swap.max` is 0.
  - Swap stayed at 0 in every resource sample, and `sampledSwapHWMBytes` is 0.
  - `RuntimeMaxUSec` is `infinity`, with null wall and inactivity deadlines.
  - The 6 Wolfram runs have `pids.max` 64. Their sample windows are serial and do not overlap.
  - The Wolfram stdout, stderr and jsonl files contain zero `::` lines, and each run emits `kernel_messages` with count 0.
- **Asserts:** the A2 `.py` scripts contain no `assert` statements.
- **Failed runs:** the two failed runs (`feedback_frame` and `sympy_covariance`, both exit 1) are preserved. Their stderr shows exactly the failures the methods describe: `NameError 'w'` and a JSON dict key that was a Symbol. The clean rerun (exit 0) emitted both missing objects. The earlier seal is archived with a matching hash (`5c9b147b…`).
- **Final figure:** the PNG (240867 bytes) is the `projected_figure` output, and the earlier figure is kept as `pre_projection_figure.png`.

### 2. Conventions, units and derivations: confirmed independently
- **Friedmann equations:** both forms used are the standard ones. I confirmed the code's form `Hdot=-1.5(H²+P)-k/(2a²)` is the spatial Einstein equation. The zero-shift preparation reproduces Paper 4 Eq. `eq:qvac`, giving ρ_q(√3)=Δ (my check returned residual 0).
- **Units:** I re-derived every (M,L,T,Q) row of the methods table, including the dimensionless φ that makes β=(0,2,−2,0). I also reproduced the leftover (0,2,−2,0) when E2 chemical potentials are used with dimensions. Both engine files list zero leftovers for the adopted choice.
- **ε contraction:** ε^{μνρσ}ε_{μνρσ} = **−24** with the (+,−,−,−) metric.
- **V1b:** I reproduced q = q₀+βφ/ξ and V_red = D−βq₀φ+½(f²m²−β²/ξ)φ² (residual 0). The force in the field equation equals dV_red/dφ, so the reduced potential is the right one.
- **Notation:** throughout the methods, q₀ means √3 (that is, q_min+μ₀/ξ). This is consistent, but it is never defined (see N5).
- **Damped wave:** I reproduced Q = −3γ_b H K q′². The quantity ρ_p + γ_b/(1+γ_b)·ρ_q has zero time derivative, and the sum changes at rate −3HKq′².
- **Wave overconstraint:** I independently re-derived both required speeds, c² = 1+γ_b and c² = w[1−γ_bKq′²/((1+w)ρ_p)]. The incompatibility argument is correct.
- **Stationary branches:** these match both engines' outputs.

### 3. FLRW numerics: confirmed
- **Fixed initial data:** in `cosmology.py` and `projection.py` the shift enters only through the potential and the starting H taken from the constraint. q_i, φ_i, μ₀, ρ_p,i, the fluid densities and k_c are never re-chosen.
- **My own integrations** (Radau solver, my own time variable) agree with the raw rows:

| Case | Mine | Raw |
|---|---|---|
| V2b flat dust, H(10⁴), δΛ=1 / 10 / −0.5 | 6.667986e−5 / 6.669513e−5 / 6.657108e−5 | matches |
| V2b flat radiation, H(10⁴), δΛ=1 / 10 / −0.5 | 6.196167e−5 / 5.002465e−5 / 6.690416e−5 | matches to about 1e−7 relative |
| Closed k_c=1/256 dust, δΛ=0.1 | turns around at t=978.0589 | 978.0589 |
| Closed, δΛ=1 / 10 | H = 3.12584e−5 / 6.66881e−5 | matches |
| V1a-cons, K=−100, λ=0, δΛ=−0.5 | turns around at t=1.494457 | matches |
| V1a-wave, K=1, λ=1, δΛ=10 | H = 3.122499 | matches |
| V1b (f²=A, β=μ₀, m=1, δΛ=1) | turns around at t=1.10326 | matches |

- **Every quoted number checks out against the raw files:**
  - the three secants (2.2628e−13, −1.4853e−10, 0.99999999999822);
  - the largest constraint residuals, 1.1406e−8 and 2.2141e−5, the latter from the stated case (V2b, w=1/3, k_c=1/256, Γ=1e−4, δΛ=0.1);
  - 235 of 235 branches show both a radiation and a matter deceleration era;
  - 19 of 185 continuations bounce (3 V1a-cons with K=−100, 10 wave, 6 V2b), and 166 = 107+59 reach 14 e-folds of contraction;
  - the 53-versus-45 negative-projection counts. The 8 extra cases per family have minima between −1e−15 and −1e−27 with Q≤0 throughout, so they really are floating-point undershoots;
  - 2.5646e−8, 8.5465e−8, and the rate ratio 10⁻¹⁸/10⁴³ = 10⁻⁶¹.

### 4. Local compact-source test: confirmed
- **Stress tensor:** the defect's T₀₀, P_r and P_t follow the standard complex-scalar, real-scalar and Maxwell stress laws with the correct factors. The array layout of `neutral_up` is (value, derivative) pairs, as the script assumes, and at r=70 the electric field is −1.2e−20, so the defect is neutral.
- **Virial check:** the measured integral of (P_r+2P_t) is −5.2e−18 against E = 1.19e−6. That is the von Laue condition, which is an independent check that the stress reconstruction is right.
- **Weak-field equations:** the trace equation is enough because the source is conserved. The boundary condition U+RU′=0 and the singular 2/r term (`S=diag(0,−2,0,−2)`) are correct.
- **Gaussian:** the analytic truncated-Gaussian solution is correct.
- **BVP numbers:** −6.47e−10 → 9.014e−12, G_eff/G−1 = 6.39e−11, and Gaussian error 6.36e−11 all match `summary.jsonl`.
- **Static obstruction:** the claim (tadpoles −ξq₀ and −βq₀) is sound and stated without exaggeration.

### Blocking findings

**B1. The radiation-projection secant is quoted without its scale, which overstates how insensitive the result is** (`path_a_stage2_a2.md:3`).
- The report places −1.4853e−10 beside "dH∞²/dδΛ=0" as supporting evidence. But H² at t=10⁴ is only about 3.8e−9.
- From `observables.jsonl` (`unit_rate_flat_probes`), and reproduced above: H = 6.196e−5 at δΛ=1 versus 5.002e−5 at δΛ=10. That is a **−35% change in H²**.
- The δΛ=10 universe is radiation-dominated at t=10⁴ (H = 1/(2t)) by converted vacuum energy. The dust case changes by only +0.05%.
- The asymptotic zero itself is correct, because H∞ = 0 for every positive shift. But the finite-time observable is strongly shift-dependent through the projected composition.
- **Fix:** state the relative change, or label the secant as the fraction of the shift that gravitates as a constant, and add the composition caveat.

**B2. The V2b radiation projection has the same overconstraint the methods diagnose for the damped wave, and the deliverable says the opposite** (`path_a_stage2_a2_methods.md:61, 91, 93`; Weinberg table V2b row at line 116).
- With ∂_μρ_v = Qu_μ and Q = −ηρ_v, the projection velocity is a gradient: u_μ = −∂_μ ln ρ_v/η. Its acceleration is therefore exactly ½∇(u·u) = 0, so u_p must be **geodesic** whenever ρ_v ≠ 0.
  - `v2b_lock.py` gives this identity with residual `[0,0,0,0]` in flat space.
  - `geodesic_curved.py` gives the same on a general curved metric.
- With exchange parallel to u, the Euler equation then forces the transverse pressure gradient to vanish. For w_p = 1/3, ρ_p must be constant on each slice.
- In a linear, frozen-coefficient analysis (`v2b_lock.py`):
  - δρ_v = C₁e^{−ηt} locks v = ikC₁/(Dη);
  - the Euler equation then forces δρ_p = 0;
  - continuity leaves the residual C₁(−Dη² − k²ρ_p(1+w)e^{ηt})e^{−ηt}/(Dη), which is nonzero for stable feedback, so C₁ = 0.
- **Result:** at nonzero shift there is no nontrivial longitudinal mode, and even a prepared radiation inhomogeneity is not allowed.
- Methods line 61 ("A pressure gradient can still accelerate the fluid") is false for V2b at nonzero transfer. Line 91 presents acoustic c² = w_p without this coupling.
- This does not affect the dust projection or the δΛ=0 local test, where the background Q is 0.
- The one-page report also omits the damped-wave overconstraint.
- **Fix:** add the V2b statement. Scope the radiation-projection result to homogeneous FLRW and dust-projection results, and carry both overconstraints into the report and the Weinberg table.

### Non-blocking notes
- **N1. Hand-typed constants.** `projected_measure.py:28-34` and `measure.py:43-58` hard-code the "stationary" values (1.5+9λ/4, −1/(4λ), −1.5/c, `h2=0.`/`d`, and 1/(1+γ_b) as `/2`) instead of importing them from `stationary_*.jsonl`. They agree with the engines and with the endpoints (largest gap 7.6e−5, in the K=−100 wave case). However, the `stationary_secant` fields are typed values, and the raw tables should say so.
- **N2. The calibration point carries the full sensitivity.** With redshifting projection, H∞² = ρ_v0/(6A), so the sensitivity to the calibration constant is 1. The tuning moves into ρ_v0. This is implied in methods lines 116 and 118 but should be stated plainly, together with the absence of a reservoir Hamiltonian (line 91), in the report's line 7.
- **N3. Thickness and α.** "Locked thickness gives exactly Δα/α=0" (report line 7) is a stipulation, not a result. The fixed-mass alternative, (a/a_i)³−1 (about e⁶⁰ by N≈20), is observationally excluded, which should be said. Methods line 65's "fixed e, c, ħ, Z₀" needs a note on how α depends on thickness, because otherwise α is trivially constant.
- **N4. Figure.** Panels A and B have no in-panel δΛ, Γ or g annotation; those are given only in methods line 122. Panel C is sampled coarsely enough that kinks are visible. Panel B's pure-vacuum curve reuses the V1a-chemical history, which is correct because ρ_v+ρ_p = D, and this is disclosed. Everything else is legible and matches the data.
- **N5. Wording and definitions.** Methods line 73 says "For instance" where it means "Indeed". q₀ = √3 is never defined in the methods.
- **N6. Process detail.** The `turnarounds` and `projected_figure` runs overlapped in time. This is harmless (neither is a Wolfram run, and they share no inputs), but it is worth noting since the other runs were serial.

**Scope of what is cleared:** integrity, guards, conventions, derivations, numerics and the local gravity test all pass. The two blocking issues are about what may be claimed: B1 is an unnormalized finite-time number presented as supporting evidence, and B2 is a perturbation-level inconsistency of the headline V2b radiation case that the deliverable does not state, and in one line contradicts.

VERDICT: REVISE
