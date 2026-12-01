# Notes for Paper 4: Microscopic Brane Architectures for Emergent Spin-2, Speed-Locking, and Throat–Metric Coupling

**Working planning note, 30 November 2026.** Status: **Parked planning note — uncommitted, not a calculation or authorization to launch runs.** Captures the agreed role, scope, and strict out-of-sample testing protocol for **Paper 4** so we can bridge cleanly from Paper 3's effective 1PN/2PN Master Specification to a concrete candidate unified 4D microscopic PDE without blindly sweeping compute.

See also:
- [paper3_1pn_relativistic_synthesis_notes_2026-11-29.md](paper3_1pn_relativistic_synthesis_notes_2026-11-29.md)
- [cross_sector_units_and_notation_todo_2026-11-29.md](cross_sector_units_and_notation_todo_2026-11-29.md)
- [gravitational_waves_tensor_hurdle_2026-11-27.md](gravitational_waves_tensor_hurdle_2026-11-27.md)

---

## 1. Place in the 4-Paper + Unified PDE Program

1. **Paper 1 (LOCKED, `356445e1`):** Conditional 0PN gliding-mouth gravity (`research/papers/gliding_mouth_0pn/`).
2. **Paper 2 (LOCKED, `ba1431e7`):** Conditional charge, magnetism, and guided light on a two-sided brane (`research/papers/two_sided_charge_light/`).
3. **Paper 3 (IN PROGRESS):** Unified 1PN/2PN effective synthesis and structural obstructions — pitting Corridor I (scalar drain + ram-pressure scooping + thickness optics/clocks + 2PN nonlinear thinning-stiffening) against Corridor II (tensor/metric brane `T1`/`T2_lin`/`T2_EH`/`T3a`/`T3b`) to deliver the **Master Specification** any viable microscopic brane must satisfy.
4. **Paper 4 (PLANNED — this note):** *Microscopic Brane Architectures for Emergent Spin-2, Speed-Locking, and Throat–Metric Coupling* — narrow down which concrete condensed-matter / 4D-brane PDE architectures can actually generate Paper 3's Corridor II Master Specification (or establish exact no-go obstructions on substrate classes that cannot) **before** building the full unified 4D microscopic throat simulation.
5. **Unified 4D Microscopic PDE Stage (POST-PAPER 4):** Simulate the surviving candidate PDE(s) locked solely from 0PN, EM/light, and 1PN inputs, then evaluate **2PN** and **blind `R3`** strictly out-of-sample.

---

## 2. What Paper 4 Is — and What It Is NOT

- **Paper 4 is NOT a 2PN thickness-patching paper:** Paper 3 Stage 1 (and the companion 2PN optical-stiffening analysis) already showed that pure thickness-optics + scalar-drain gravity (Corridor I) requires bolting on new fine-tuned constitutive laws at every order (five independent 1PN clock/ruler/mass exponents `n_ε = n_μ = -α_H`, `n_L = n_R = +α_H/2`, `n_m = -3α_H/2`; a nonlinear 2PN stiffening exponent `β_2 = 42.655` / `q = 1 - 15α_H/8` that still breaks 2-body superposition), while still failing 1PN orbits, preferred-frame bounds, and spin-2 GWs. Supplementing a PDE purely to fit 2PN would destroy 2PN as an independent test.
- **Paper 4 IS the microscopic architecture-narrowing bridge:** Papers 1–3 establish *what* an emergent unified medium must obey (Corridor II + Paper 2 dual EM + Paper 1 mouths), not yet *which* concrete microscopic brane PDE produces those laws. Paper 4 tests candidate microscopic mechanisms on fast, sharp discriminating gates before committing to a full unified 4D PDE solver.

---

## 3. Core Microscopic Gates Paper 4 Must Test

Every candidate microscopic brane PDE architecture is evaluated against five joint gates inherited from Papers 1–3:

1. **Gate M1 — Emergent 2-DOF ghost-free spin-2 with linear dispersion ($\omega = c_{\rm gw} k$) and protected constraints:**
   - Paper 2 proved the minimal 15-DOF bulk + brane spectrum has **zero** gapless helicity-`±2` channel; Paper 3 proved unconstrained 5-DOF traceless `T1` has zero static pressureless dust coupling and radiates unwanted scalar/vector modes.
   - Pit concrete microscopic routes head-to-head:
     - **Tetrad / frame-field / Cosserat elastic-brane geometries** (and why standard elasticity falls into Lifshitz $\omega \propto k^2$ or unconstrained 5-DOF `T1` unless protected by emergent gauge/diffeomorphism constraints);
     - **Induced / Sakharov-style emergent metric dynamics** from fluctuating brane matter/gauge sectors (checking Weinberg–Witten evasion via emergent gauge invariance / non-Lorentz UV completion / composite-metric structure);
     - **Collective tensor order-parameter + constraint mechanisms** that eliminate wrong-sign kinetic ghosts, massive scalar ghosts, vDVZ discontinuities, and `T1` scalar/vector leakage.
   - Produce either concrete surviving microscopic PDE candidate(s) or explicit structural no-go theorems eliminating entire substrate classes.

2. **Gate M2 — Universal $T_{\mu\nu}$ coupling of finite deformable mouths and EM fields (G1):**
   - Determine how a finite 3D/4D deformable throat (carrying rest mass, internal kinetic/ringing energy, and Paper 2's dual-EM charges and binding stresses) couples universally to the emergent tensor/metric sector without per-sector retuning.
   - Verify whether isotropic-coordinate clock, ruler, and inertial-mass scaling (`δln ε = δln μ = +2u`, `δln m_coord = +3u`, `δln a_0 = δln L = -u`, `δln ω = -u`) emerges automatically from one universal coupling rather than five tuned exponents.

3. **Gate M3 — Nonlinear Deser / Einstein–Hilbert self-coupling beyond quadratic Fierz–Pauli:**
   - Paper 3 Stage 1 proved quadratic spin-2 (`T2_lin`) does not supply the nonlinear $O(U^2)$ (`β_PPN = 1`) EIH self-coupling required for 1PN perihelion precession (`4/3` at naive `β = 0` vs. `1` in `T2_EH`).
   - Test whether each candidate microscopic brane action naturally generates consistent nonlinear gravitational self-coupling (`h ∂h ∂h` + universal nonlinear matter coupling) — and quantify any nonlinear deviations explicitly.

4. **Gate M4 — Dynamical speed-locking ($c_{\rm gw} = c_\gamma = c_w = c_s = c$) & Gate 3 scalar-drain screening/cancellation:**
   - Identify a physical IR mechanism locking the gravitational, electromagnetic, throat-internal, and carrier wave cones to one universal speed $c$ (meeting GW170817 `|c_gw/c_γ - 1| ≲ 10⁻¹⁵`, preventing subluminal Cherenkov/Landau drag, and providing a frame-independent mechanical speed-of-light barrier for self-bound defects).
   - Resolve Paper 3's Gate 3 (`T3a`/`T3b`) constraint microscopically: either cancel net long-range scalar drainage or return/screen it at sub-millimeter range (`ℓ_drain`, connecting to `R-S14a-01`), respecting both the `~3.44×10⁻¹²` unscreened original-drain contour (`T3a`), the `~3×10⁻⁵` Cassini closed-stress contour (`T3b`), and Eöt-Wash 2020 (`~38.6 μm` at `|α_Y| = 1`).

5. **Gate M5 — Compatibility with Paper 2's sharp/nonlocal wall and compact dual EM:**
   - Confirm the surviving microscopic brane architecture preserves a sharp or nonlocal brane–bulk interface (evading Paper 2's IVT critical-layer theorem), reversible lossless optical propagation, and compact endpoint-coupled dual-EM charge transport (closing Paper 2's open physical endpoint-coupling and finite-thickness EM questions where applicable).

---

## 4. Sacred Out-of-Sample Protocol (2PN and Blind `R3`)

- **Strict parameter-fixing boundary:** Any surviving Paper 4 candidate microscopic PDE must have its microscopic constants fixed using **0PN, EM/light, and 1PN observables ONLY**.
- **Do NOT tune or supplement the PDE to fit 2PN:** Hold **2PN** (`c_2 = 7/4` isotropic optical index, 2PN light deflection & Shapiro delay, 2PN orbital precession, strong-field regularity without pinch-off, and nonlinear 2-body superposition) **and blind radius `R3`** strictly untouched as **zero-free-parameter out-of-sample pass/fail tests** for the unified PDE stage!

---

## 5. Prerequisites Before Launching Paper 4

- [ ] Close Paper 3 Stage 1 (companion 4-conserved mass-quadrupole `95³` wave benchmark + fresh independent review).
- [ ] Run the mandatory **Pre-Paper-3 Trilogy-Wide Unit, Dimension, and Symbol Sync Audit** (`docs/notes/cross_sector_units_and_notation_todo_2026-11-29.md`).
- [ ] Complete Paper 3 (Stage 2 if needed, independent review, drafting, verification, and lock).
- [ ] Keep **R4 paused at accepted outer step 10**, **`R3` strictly blind**, and **Papers 1 & 2 locked and untouched** throughout.
