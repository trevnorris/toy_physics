# Notes for Paper 4: Microscopic Brane Architectures for Emergent Spin-2, Speed-Locking, and Throat–Metric Coupling

**Working planning note, updated 1 December 2026.** Status: **Active Paper 4 pre-registration note — uncommitted against `54b09766`, awaiting user pre-registration sign-off before launching runs.** Anchors **Paper 4** to finalized **Paper 3** (`54b09766`) and enforces the strict anti-stitching, fixed-parent-action, parameter-ledger, and blind-prompt protocol.

See also:
- Locked Paper 1 (`356445e1`): [gliding_mouth_0pn/](../../research/papers/gliding_mouth_0pn/)
- Locked Paper 2 (`ba1431e7`): [two_sided_charge_light/](../../research/papers/two_sided_charge_light/)
- Locked Paper 3 (`54b09766`, R&D pinned at `e3c81cde`): [relativistic_1pn_obstructions/](../../research/papers/relativistic_1pn_obstructions/) and its 34-row [PARAMETER_LEDGER.json](../../research/papers/relativistic_1pn_obstructions/PARAMETER_LEDGER.json)
- [cross_sector_units_and_notation_todo_2026-11-29.md](cross_sector_units_and_notation_todo_2026-11-29.md)
- [gravitational_waves_tensor_hurdle_2026-11-27.md](gravitational_waves_tensor_hurdle_2026-11-27.md)

---

## 1. Place in the 4-Paper + Unified PDE Program

1. **Paper 1 (LOCKED, `356445e1`):** Conditional 0PN gliding-mouth gravity (`research/papers/gliding_mouth_0pn/`, 27 pp., 201 paired checks). **Read-only.**
2. **Paper 2 (LOCKED, `ba1431e7`):** Conditional charge, magnetism, and guided light on a two-sided brane (`research/papers/two_sided_charge_light/`, 30 pp., 214 paired checks). **Read-only.**
3. **Paper 3 (LOCKED, `54b09766`, R&D inputs `e3c81cde`):** Relativistic 1PN obstructions, Corridor I exclusion, imposed-GR vs. medium-obligation separation in Corridor II, Gate 3 residual scalar bounds (`T3a`/`T3b`), and 34-row `PARAMETER_LEDGER.json` (`research/papers/relativistic_1pn_obstructions/`, 25 pp., 2,725 paired checks). **Read-only; never replay Stage 1+2 runs.**
4. **Paper 4 (ACTIVE DESIGN — this note):** *Microscopic Brane Architectures for Emergent Spin-2, Speed-Locking, and Throat–Metric Coupling* — test whether any concrete, fixed local microscopic bulk+brane parent action can satisfy all seven joint gates (`M1`–`M7`) without imposing GR by hand, or establish an exact structural no-go theorem demarcating where the two-sided brane analog ends.
5. **Unified 4D Microscopic PDE Stage (POST-PAPER 4, contingent on a surviving candidate):** Simulate any candidate PDE that clears `M1`–`M7` locked solely on `0PN + EM/light + 1PN` inputs, then evaluate **2PN** and **blind `R3`** strictly out-of-sample.

---

## 2. What Paper 4 Is — and What It Is NOT

- **Paper 4 is NOT a 2PN thickness-patching paper:** Paper 3 excluded tested Corridor I constructions at 1PN and showed that matching isotropic GR's optical index to `O(u^2)` requires a fitted nonlinear stiffening law (`\beta_2 = 42.655`, `p_H = 1.99061`, `c_1^{(H)} = 3.78553`; note `P3-N`'s `O(u^2)` nonadditivity is not an independent exclusion without comparing against GR's two-body `O(G^2)` cross term, and `P3-H`'s slab force reciprocity `\beta_{\rm tension} \lesssim 5.82\times 10^{-7}` is a stiffness upper bound unless another sector sets a lower bound on `T_H` or dynamical stability fails). Supplementing a PDE to fit 2PN destroys 2PN as an independent test.
- **Paper 4 IS the fixed-parent-action test:** Papers 1–3 established that analog sufficiency currently stops at conditional 0PN + electromagnetism/guided light, while GR appeared in Paper 3 only when imposed by hand (`T2_lin` + `T2_EH`). Paper 4 tests fixed single parent bulk+brane actions from the no-go side first.

---

## 3. Seven Joint Microscopic Gates (`M1`–`M7`) Paper 4 Must Test

Every candidate microscopic parent-action class is tested against **seven** joint gates inherited from Papers 1–3 (retaining `S1`, `S2`, `T1`, detuned-FP, and unmatched-clock controls as discriminators, and using Will's standard-PPN `|\alpha_2| \lesssim 2.4\times 10^{-7}` solar spin-alignment convention):

1. **Gate M1 — Emergent 2-DOF ghost-free spin-2 with linear dispersion ($\omega = c_{\rm gw} k$) and protected local constraints:**
   - Minimal 15-DOF bulk + brane (Paper 2) has zero gapless helicity-`±2` modes; codimension-1 brane bending `w(x^\mu)` in 4+1D has only 1 scalar DOF (helicity `0`); unconstrained 5-DOF traceless `T1` has zero static pressureless dust coupling and `O(1)` extra vector/scalar radiation (`0.811` vector/TT + `0.380` scalar/TT point-source; `1.133 / 0.583` live at `\sigma\omega=1.6`); detuning 4D Fierz–Pauli creates ghosts (`14` / `-16` massive, `-2/\epsilon_{\rm det}` massless trace, `(-1,+1)` vector) or vDVZ (`\gamma_{\rm PPN} = 1/2`).
   - Any surviving parent action must generate a protected 2-DOF massless spin-2 sector locally without an imposed nonlocal TT projector.

2. **Gate M2 — Universal $T_{\mu\nu}$ coupling of finite deformable mouths and EM fields (`G1`):**
   - Finite throats (rest mass, internal kinetic/ringing energy, dual-EM charges and binding stresses) and light must couple universally to the same emergent tensor/metric sector without per-sector retuning, yielding isotropic-coordinate clock/ruler/mass scaling (`\delta\ln\varepsilon = \delta\ln\mu = +2u`, `\delta\ln m_{\rm coord} = +3u`, `\delta\ln a_0 = \delta\ln L = -u`, `\delta\ln\omega = -u`) automatically from one universal coupling rather than five chosen exponents.

3. **Gate M3 — Nonlinear Deser / Einstein–Hilbert self-coupling beyond quadratic Fierz–Pauli:**
   - Paper 3 proved quadratic spin-2 (`T2_lin`) does not supply the nonlinear `O(U^2)` (`\beta_{\rm PPN} = 1`) EIH self-coupling (`4/3` at naive `\beta = 0` vs. `1` in `T2_EH`). Candidate parent actions must generate consistent local nonlinear stress self-coupling (`h\partial h\partial h` + universal nonlinear matter coupling) rather than declaring it post-hoc.

4. **Gate M4 — Common wave cone (`c_{\rm gw} = c_\gamma = c_w = c_s = c`), Differential Shapiro Delay, & Gate 3 scalar-drain bound:**
   - Uniform propagation lock: GW170817 (`-3\times 10^{-15} \le \Delta_c \le 7\times 10^{-16}`) + gravitational Cherenkov (`1\times 10^{-15}` chosen / `2\times 10^{-15}` Moore–Nelson), noting Paper 2's bare vs. bulk-loaded speed mismatch (`0.4599`) permits only `3.77\times 10^{-15}` fractional thickness variation if tensor speed stays fixed.
   - **Differential Shapiro delay (Paper 3 update):** gravity and light must share the **same potential response**, satisfying `-2.6\times 10^{-7} \le \gamma_{\rm GW} - \gamma_{\rm EM} \le 1.2\times 10^{-6}` (Abbott et al. 2017) — ruling out split-cone potential coupling (`\gamma_{\rm GW} - \gamma_{\rm EM} = -2`) independently of flat-space speed calibration.
   - **Gate 3 residual scalar drainage:** either cancel or locally screen/suppress residual scalar drainage below `T3a` MICROSCOPE (`f_{\rm sc} \le 3.44\times 10^{-12}` if missing EM binding), `T3b` Cassini (`f_{\rm sc} \le 3.30\times 10^{-5}` for closed-stress conformal scalar), Eöt-Wash 2020 (`\ell_{\rm drain} \lesssim 38.6\,\mu\text{m}` at `|\alpha_Y| = 1`), and binary-pulsar dipole/monopole sensitivities (`B1913+16`, `J1738+0333`).

5. **Gate M5 — Compatibility with Paper 2's sharp/nonlocal wall and compact dual EM:**
   - Preserve a sharp or nonlocal brane–bulk interface (evading Paper 2's IVT critical-layer theorem), reversible lossless optical propagation, and compact endpoint-coupled dual-EM charge transport.

6. **Gate M6 — Equilibrium Background Vacuum Decoupling (`P4-VAC`, added from Paper 3):**
   - Under Paper 1's drain-to-mass conversion `D_{\rm mass}/M = \sqrt{4\pi\rho_3 G}`, empty-space flow budgets force `\rho_3 \ge 4788\text{ kg m}^{-3}` (`q_{\rm tol} = 1`) to `4.788\times 10^5\text{ kg m}^{-3}` (`q_{\rm tol} = 0.01`) at `1\text{ AU}` — exceeding `\rho_{\rm crit} \simeq 8.5\times 10^{-27}\text{ kg m}^{-3}` by factors of `~6\times 10^{29}` to `~6\times 10^{31}`.
   - Any parent action must explain quantitatively why the dense equilibrium substrate background does not gravitate (e.g., exact equilibrium Gibbs–Duhem / `q`-theory vacuum cancellation or decoupling) while localized excitations still gravitate universally.

7. **Gate M7 — Weinberg–Witten Premise Escape & Radiative IR Lorentz Protection (`P4-IR`, added from Paper 3):**
   - Explicitly identify which **Weinberg–Witten** assumption the microscopic action relaxes (fundamental Lorentz invariance via a preferred substrate frame, or absence of a local covariant gravitational stress tensor via emergent gauge/diffeomorphism structure).
   - Demonstrate a concrete mechanism protecting **IR Lorentz symmetry** against radiative loop corrections (Collins et al. 2004) so UV substrate Lorentz violation does not leak into low-energy matter/light/tensor cones beyond standard-PPN `|\alpha_1| \lesssim 1\times 10^{-4}`, `|\alpha_2| \lesssim 2.4\times 10^{-7}` (and strong-field pulsar `|\hat\alpha_2| < 1.6\times 10^{-9}` where applicable), and `|\Delta_c| \lesssim 10^{-15}`. Tree-level speed matching or raw `0/0` zero-PPN cancellations (`s_V^2 \to \infty`, `s_S^2 \to 0`) do not satisfy `M7`.

---

## 4. Sacred Out-of-Sample Protocol (2PN and Blind `R3`)

- **Strict parameter-fixing boundary:** Any surviving Paper 4 candidate microscopic parent action may have its microscopic constants fixed using **`0PN + EM/light + 1PN` observables ONLY**.
- **Hold 2PN and blind `R3` strictly untouched:** Do **not** tune or supplement any candidate PDE to match 2PN (`c_2 = 7/4` optical index, 2PN light deflection & Shapiro delay, 2PN orbital precession, nonlinear two-body cross terms) or blind `R3`. Failing a pre-registered held-out observable **retires that candidate class** rather than authorizing a mid-run constitutive patch.

---

## 5. Prerequisites Status

- [x] Close Paper 3 Stage 1+2 (`e3c81cde`).
- [x] Finalize, verify, and lock Paper 3 (`54b09766`, `research/papers/relativistic_1pn_obstructions/`, 34-row `PARAMETER_LEDGER.json`).
- [ ] Pre-register Paper 4 Stage 1 candidate parent-action classes, allowed calibrations, and kill gates with the user before launching any compute runs.
- [ ] Keep **R4 paused at accepted outer step 10**, **`R3` strictly blind**, and **Papers 1 (`356445e1`), 2 (`ba1431e7`), and 3 (`54b09766`) strictly read-only** throughout.

---

## 6. Mandatory Paper 4 Scientific Discipline Rules (Anti-Stitching & Pre-Registration Protocol)

Papers 1–3 mapped structural conditions and obstructions sector by sector; Paper 4 is the genuine falsifiable test of whether a single specified medium produces those structures without importing GR by hand. Every Paper 4 calculation must obey five strict rules:

1. **Start from the no-go side before building any tensor solver:** For each candidate microscopic parent-action class, answer three mechanism-level questions first: *(i)* which Weinberg–Witten assumption is relaxed (`M7`/`P4-IR`)? *(ii)* what protects IR Lorentz invariance against radiative loop corrections to `|\alpha_2| \lesssim 2.4\times 10^{-7}` and `|\Delta_c| \lesssim 10^{-15}` (`M7`/`P4-IR`)? *(iii)* why does an equilibrium substrate density `\rho_3 \gtrsim 4.8\times 10^3\text{ kg m}^{-3}` at `1\text{ AU}` not gravitate (`M6`/`P4-VAC`)?
2. **Pre-register and fix ONE parent bulk+brane action *first*:** State the exact local parent action, field content, allowed `0PN + EM/light + 1PN` calibration inputs, and pre-registered stop/kill observables upfront. Derive every low-energy sector strictly as limits of that single action; **never add a new sector, constitutive exponent, or patch mid-run when an observable misses**.
3. **Append to the locked 34-row Parameter-vs.-Observable Ledger:** Append Paper 4 candidate rows directly to Paper 3's keyed schema (`PARAMETER_LEDGER.json`, `schema_version: 2`) without reclassifying Papers 1–3 rows, counting every free constitutive choice against independent observables.
4. **Use blind, non-leaking worker prompts:** Hand compute workers ONLY the fixed parent action, preparation parameters, and observables to compute — **zero expected GR/experimental target numbers, zero desired formulas, zero suggested repairs**. Run all CAS/numerical jobs through `scripts/s11c_guarded_run.py` (zero swap, no deadlines, max 2 Wolfram kernels).
5. **Accept either verdict as publishable physics:**
   - **Positive outcome:** A concrete fixed parent action clears `M1`–`M7` without imposing GR by hand → advance to the unified 4D PDE and held-out `2PN` + blind `R3` pass/fail tests.
   - **Negative (no-go) outcome:** Every physically plausible microscopic brane/condensed-matter parent-action class fails on sharp structural obstructions (`M1`–`M7`) → publish an honest structural no-go theorem demarcating exactly where the two-sided brane analog stops (`0PN + EM/light` with relativistic gravity left open).
