# Master Research Roadmap — Brane, Defect, Gravity & Field Program

**Last Updated:** 3 December 2026  
**Repository:** `/var/projects/toy_physics` (branch `ledger-v3-rebuild`)  
**Current Milestone:** **Paper 5 (`research/papers/path_b_relativistic_defect/`) `SCOPED CLEAR`** (Round 2 `0` blocking + verified `N1-R2`/`N2-R2` polish; locked baseline `bd6919ee`) — locking now, ready to move directly into **Path A** ([brane mechanics & Path A bridge](brane_mechanics_gravity_and_path_a_bridge_2026-12-03.md)).

> **Standing Protocol Across Every Phase**
> - Fixed parent action & fixed material constants before launching calculations; zero mid-run patching or parameter retuning.
> - Orchestrator-only pre-registered pass/fail and retirement gates (never leaked into compute worker prompts).
> - All computations guarded via `scripts/s11c_guarded_run.py` (zero swap, no wall-clock/CPU/inactivity deadlines).
> - Fresh independent non-author **Claude Opus** audit at every stop point, with literal verdicts quoted with exact scope.
> - Locked papers (`356445e1`, `ba1431e7`, `54b09766`, `b1f8de4b`), Stages 1A–1E (`185ad1a7`), Stage B1 (`645cfd86`), Stage B2 (`9c444d7a`) are strictly read-only; `R4` remains paused at step 10; `R3` remains strictly blind.

---

## High-Level Ordered Execution Plan (User Direction, 3 Dec 2026)

```mermaid
flowchart TD
    P14["Locked Foundation: Papers 1-4 (356445e1, ba1431e7, 54b09766, b1f8de4b)"]
    P14 --> S1["Step 1 (Active): Path B B1-B3 Cleared -> Paper 5"]
    S1 --> S2["Step 2: Path A (Question-Check + Classical Stability / Vacuum / Galactic Scale) -> Paper 6"]
    S2 --> S3["Step 3: Push Current PDE to Its Breaking Point (Spin-1/2 Knots, MHD/Reconnection, Wave Splitting)"]
    S3 --> S4["Step 4: Pivot to 4+1D Bulk-to-Brane Freezing Equation for Photons (E = hc/lambda Litmus Test)"]
    S4 --> S5["Step 5: Build Particles, Atoms & Molecules Upward from Verified Bulk/Photon PDE"]
```

**Agreed sequence:**
1. **Finish Path B** (Stage B1–B3 all `SCOPED CLEAR` $\to$ commit Stage B3 checkpoint $\to$ draft, audit, and lock **Paper 5** with zero replay of completed B1–B3 runs).
2. **Do Path A** (pause first to check we are asking the right classical-stability / vacuum / galactic-scale questions $\to$ execute & checkpoint **Paper 6**).
3. **Push the current PDE until we find where it fails** (depending on where Path A lands: unified live coupled PDE + extended stress-tests including $720^\circ$ spin-$1/2$ orientation knots, MHD & fast magnetic reconnection, and wave-packet splitting).
4. **Pivot to the deeper 4+1D bulk-to-brane equation that produces individual photons** — explicitly tested against **why photon wavelength shrinks as energy increases ($E = hc/\lambda$ rather than classical amplitude-only energy)**, transverse-shear propagation, localization/indivisibility, and derived $\alpha_{\rm em}$ / charge quantization.
5. **Only after Step 4 succeeds:** build particles, atoms, and molecules cleanly upward from the verified bulk+brane+photon equations.

---

## Phase 0 — Locked Foundation (Complete & Immutable)

| Milestone | Commit | Core Result |
|---|---|---|
| **Paper 1** | `356445e1` | Conditional 0PN gliding-mouth gravity (`gliding_mouth_0pn/`). |
| **Paper 2** | `ba1431e7` | Conditional two-sided brane charge, magnetism, and guided light (`two_sided_charge_light/`). |
| **Paper 3** | `54b09766` | Relativistic 1PN obstructions & 34-row `PARAMETER_LEDGER.json` (`relativistic_1pn_obstructions/`). |
| **Paper 4** | `b1f8de4b` | Microscopic brane spin-2 architecture elimination (`A`–`E` + `E-probe`), 334 paired SymPy+Wolfram rows, 54-row `PARAMETER_LEDGER.json` v2 (`microscopic_brane_spin2/`, Round 3 `SCOPED CLEAR`). Isolated three explicit open ledger obligations: **`P4-Path-B-defect`**, **`P4-Path-A-form-factor`**, **`P4-Path-A-vacuum`**. |

---

## Phase 1 (Active — Ready for Paper 5) — Path B: 3+1D Relativistic Trapped-Wave Defect + Dual-EM PDE (`P4-Path-B-defect`)

**Parent action:** `S_PathB` ($\chi$ confining wall + $\Phi_\pm$ opposite-charge trapped standing waves + minimal Maxwell $\bar{A}_\mu$, minimally coupled to `E2`'s low-energy metric $g_{\mu\nu}$ for $E/(\hbar c) \ll \Lambda$), fixed $(\eta_w, \alpha_{\rm em}) = (1.0, 0.010)$ primary and $(2.0, 0.010)$ secondary.  
**Preregistration:** [path_b_defect_preregistration_2026-12-02.md](path_b_defect_preregistration_2026-12-02.md).

- [x] **Stage B1 (`645cfd86`, `SCOPED CLEAR`, `B-G1` PASS):** Autonomous 3D neutral & charged ($f_{\rm EM}$ up to `13.06%` on primary branch) bound defects, exact 3D Derrick/von Laue closure ($\le 10^{-11}$), exact first law ($\sim 10^{-8}$), linear $\ell = 0$ stability + rotating-frame Hessian inertia, and symplectic $(r, t)$ PDE verification.
- [x] **Stage B2 (`9c444d7a`, `SCOPED CLEAR` Round 3, `B-G2` PASS):** Derived boosted inertia with Poincaré stress canceling EM's $4/3$ anomaly ($\le 2\times 10^{-11}$); uniform-metric redshift/energy/size scaling and Paper 4 covariant 2D wall law $s_{\rm cov} = -1/2$ ($\le 4\times 10^{-12}$); coupled self-gravitating $M_{\rm Komar}/M_{\rm ADM} = 1 \pm 7\times 10^{-12}$ through $\kappa = 0.03$; and live 2D+1 nonlinear PDE free fall matching neutral, `3.05%`-EM, and `6.35%`-EM defects to **$\sim 10^{-6}$ (`1 ppm`)** in the `(g -> 0, h -> 0, R -> inf)` limit.
- [x] **Stage B3 (`bd6919ee`, `SCOPED CLEAR`, `0` blocking, `B-G3` PASS):**
  - 3D Cartesian lattice Yee-Maxwell-scalar $\ell = 1, 2$ finite-time persistence (`N3` scope: $\tau = 12$, under half an $\ell=2$ period),
  - Live two-body Coulomb (`0.99999` / `1.0028` total-partition at $d=28$), true 3D magnetic $\mathbf{v}\times\mathbf{B}$ sign reversal & kinematic explanation (`N7`), and frozen-source neutral gravity matching exact isotropic-RN static geodesics (`1.0012` / `0.9998` / `1.0004`),
  - 3D gravitomagnetic uniform-curl shift covariance Richardson-extrapolating to `1.0003` / `0.9958` (`N6`) and exact spin-2 TT work closure (`6.5e-4`–`7.6e-4` matched-flat),
  - Nonlinear self-binding continuation through $\kappa = 0.08\text{--}0.25$, core-grazing finite-size departures, isotropic RN $g_{00}$ ($1/\rho^3$) & $-g_{ij}$ ($1/\rho^2$), and exact-RN optical/orbital agreement to $\le 5\times 10^{-9}$ (`N1` non-discriminating Birkhoff exterior scope; `N2` fixed-endpoint Shapiro $c_1$ only).
- [x] **Paper 5 Checkpoint (`SCOPED CLEAR` Round 2 + verified `N1-R2`/`N2-R2` polish — locking now):** `14` pp., `8` vector figures (`manuscript.pdf` SHA-256 `b3b9d1be...`), `157` paired SymPy+Wolfram rows (`0` Wolfram messages), `1,435/1,435` package checks, `1,156/1,156` standalone checks, `72`-row `PARAMETER_LEDGER.json` v3 (`54/54` byte-exact Paper 1–4 rows + `P5-Path-B-disposition`), zero replay of B1–B3 runs. Ready to pivot cleanly to **Path A** ([brane mechanics & Path A bridge](brane_mechanics_gravity_and_path_a_bridge_2026-12-03.md)).

---

## Phase 2 (Next After Paper 5 — Pause & Question-Check First!) — Revisiting the Right Large-Scale & Gravity Questions

> **Explicit Pause After Paper 5 (User Direction, 3 Dec 2026):** Do **not** launch Path A on autopilot. Step back first to verify we are asking the *right* physical questions before committing compute:
> 1. **Classical metric stability vs. continuum UV ghosts (`P4-Path-A-form-factor` reframed):** Reframe the UV question in classical/nonlocal PDE terms — what actual microscopic brane/lattice or nonlocal form-factor dynamics yields stable low-energy metric ripples ($k \ll \Lambda$, no exponential short-wavelength runaway) while protecting Lorentz speed-locking?
> 2. **Large-scale / Galactic Dark Matter & Vacuum Rethink (`P4-Path-A-vacuum` + galactic scale):** Evaluate whether the model's large-scale physics should be framed around:
>    - **Modified galactic-scale brane behavior** ($a \lesssim a_0 \approx 1.2\times 10^{-10}\,\mathrm{m/s}^2$, no dark matter particles needed — strictly checked against solar-system 1PN/2PN, equal lensing $\Psi=\Phi$, GW170817 $c_g = c$, Bullet Cluster & CMB peaks),
>    - **Electrically neutral `S_PathB` brane defects as dark matter** ($Q_+=Q_-, Q_{\rm em}=0$, already produced in Stage B1), and/or
>    - **Dynamical vacuum relaxation** beyond static `q`-theory ($\dot{q}=0$).

Addresses locked Paper 4 obligations **`P4-Path-A-form-factor`** and **`P4-Path-A-vacuum`** (reframed as decided at the post-Paper-5 checkpoint) under the same pre-registered blind-gate discipline:

- [ ] **Stage A1 (`P4-Path-A-form-factor`):** Move beyond Paper 4's local 4-derivative truncation ($R + C^2$, which has an exponential classical runaway / local tachyonic spin-2 ghost $m_2^2 < 0$). Test full nonlocal 1-loop form factors $F_W(\Box/\Lambda^2), F_R(\Box/\Lambda^2)$ and/or explicit classical lattice/cutoff mechanisms for stable low-energy metric ripples without Lorentz-violating speed shifts.
- [ ] **Stage A2 (`P4-Path-A-vacuum` & Galactic Scale):** Test concrete dynamical vacuum-relaxation laws and/or large-scale galactic-regime brane laws against FLRW cosmology, solar-system `0PN/1PN/2PN`, lensing, GW170817, and linear stability.
- [ ] **Paper 6 Checkpoint:** Package either a surviving stable gravity/large-scale architecture or a sharp verified obstruction report, audited by independent Opus review.

---

## Phase 3 — Unified Live Coupled 3+1D PDE (Conditional on Path A + Path B)

If both Path B and Path A clear their gates without patching:
- [ ] **Coupled 3+1D Dynamical Metric + Vacuum + Defect + Maxwell PDE:** Combine Path A's surviving dynamical gravitational metric + vacuum equations with Path B's live 3+1D defect + dual-EM PDE (`\chi, \Phi_\pm, \bar{A}_\mu`) into **one single coupled numerical-relativity + matter + EM evolution code** (no prescribed background metrics).
- [ ] **Decisive unified runs:** Two freely orbiting charged/neutral defects simultaneously radiating gravitational TT waves and electromagnetic waves, bending live EM wave packets, and testing full dynamic two-body 1PN/2PN trajectories from one unified PDE.

---

## Phase 4 — "Beyond" Frontiers (Pushing the PDE to Its Limits)

> **Beyond-A (Wave-Packet Splitting)** and **Beyond-B (MHD / Fast Magnetic Reconnection)** run directly on our **unchanged** 3+1D PDE and can be explored as soon as Path B / Paper 5 is locked — no need to wait for Path A.

### Beyond-A: Wave-Packet / Photon-Bundle Splitting & Bell–CHSH Tests *(Unified Light & Matter Test — Unchanged PDE)*
- **Core insight (user, 2–3 Dec 2026):** Because particles in this model are trapped bundles of waves/light, **entanglement follows the exact same rules for light and matter** — so testing split **light/wave packets** first cleanly isolates the physics without full composite-defect complexity.
- **Concrete tests:**
  1. Split a correlated wave-packet pair cleanly in the live PDE, evolve the two halves apart to physical analyzer/detector cavities set at varying relative angles $\theta$, and map the mechanical coincidence curve $P(\theta)$ (verifying up to `100%` matching when aligned).
  2. Evaluate the Bell–CHSH score $S = E(0^\circ, 22.5^\circ) + E(45^\circ, 22.5^\circ) + E(45^\circ, 67.5^\circ) - E(0^\circ, 67.5^\circ)$ directly from the live PDE — measuring precisely where local classical wave splitting caps at $|S| \le 2$ versus observed quantum $2\sqrt{2} \approx 2.828$, and identifying which exact assumption (locality / 4D bulk link, measurement independence, or single definite outcomes) bridges the gap.

### Beyond-B: MHD Limit & Fast Magnetic Reconnection *(New — User, 2 Dec 2026)*
- **Core question:** Expand the dual-charge defect / continuous trapped-wave + Maxwell PDE into the **magnetohydrodynamic (MHD) / collisionless plasma regime** and test whether it reproduces — and lets us watch live — **fast magnetic reconnection** (faster than classical resistive Sweet–Parker $v_{\rm rec}/v_A \sim S^{-1/2}$).
- **Concrete tests:**
  1. **Harris current-sheet initialization** in our 2D/3D gauge-covariant Maxwell + opposite-charge $\Phi_\pm$ (+ confining $\chi$) PDE: antiparallel magnetic field $B_x(y) = B_0 \tanh(y/\delta)$ supported by a current layer of mobile opposite-charge wave density (equal-mass relativistic pair plasma AND unequal-mass ion/electron-like two-species preparations!).
  2. **Watch and measure reconnection live:** Track X-point collapse, out-of-plane Hall quadrupole magnetic field $B_z$ (when species masses differ), current-sheet tearing into **plasmoids / magnetic islands**, outflow jet speed ($v_{\rm out} \sim v_A$), and dimensionless reconnection rate $E_{\rm rec}/(v_A B_0)$ across sheet aspect ratios and effective Lundquist numbers.
  3. **Brane-specific discriminator (A/B test):** Compare **frozen $\chi = \chi_0$** (standard collisionless Klein–Gordon–Maxwell plasma) vs. **live dynamical $\chi$** (order-parameter melting & soliton-beading inside the current sheet) — and later 4D $w$-axis flux-tube unlinking — to separate standard collisionless plasma speedup from genuinely brane-specific mechanisms.

### Beyond-C: 4+1D Bulk-to-Brane Freezing & Individual Quantized Photon Propagation *(Foundational Bottom-Up Prerequisite)*
- **Core bottom-up architecture (user, 3 Dec 2026):** The full physical tower must be built cleanly from the bottom up before attempting atoms, molecules, or computational chemistry:
  1. **Bulk-to-Brane Freezing Equation (4+1D):** Derive how the 4D bulk $(x, y, z, w, t)$ "freezes" into the ordered, shear-supporting 3D brane lattice of finite thickness $H$ along $w$.
  2. **Individual Quantized Photon on Brane Transverse Shear *(Key Milestone & Litmus Test)*:** Derive directly from that bulk+brane equation **exactly how light propagates as transverse shear waves on the brane AND how individual quantized photon packets behave** — specifically testing:
     - **Planck energy–wavelength scaling ($E = \hbar\omega = hc/\lambda$):** Why an individual photon's wavelength *shrinks* as its energy increases (unlike a classical linear wave where energy scales with amplitude squared independently of $\lambda$ — a non-negotiable litmus test for any candidate photon equation).
     - **Why photons stay as packets / indivisible quanta** (topological Hopfion linking, nonlinear brane self-focusing, discrete lattice breathers, or wide wave propagation + quantized defect exchange tying into **Beyond-A**).
     - Transverse two-polarization shear dispersion (`c` speed-locking, zero birefringence, zero static bulk shear $\chi_B = 0$ consistency with Paper 2), localization vs. diffraction, and all-or-nothing single-detector clicks at a 50/50 beamsplitter.
  3. **Derived Defect Couplings & Charge Quantization:** Integrate out the localized $w$-profile of the frozen brane slab to **derive** the 3+1D couplings $(\chi_0, \mu_\chi, m_\Phi, \mu_0, q_e, \alpha_{\rm em})$, discrete charge quantization ($\pm q_e$), mass-ratio hierarchy ($m_p/m_e$), and short-range Kaluza–Klein deviations at $r \lesssim H$.

### Beyond-D: Trapped-Wave Particles ($720^\circ$ Orientation Knots) $\to$ Atoms & Molecules *(Only After Beyond-C)*
- **Core question:** Built directly on the verified bulk-freezing + quantized-photon equations of Beyond-C, replace the simple complex scalars $\Phi_\pm$ with localized brane-orientation knots ($\mathrm{SU}(2)$ / Skyrmion–Hopfion twist carrying the literal **$720^\circ$ Dirac belt-trick topology**, $\pi_1(\mathrm{SO}(3)) = \mathbb{Z}_2$).
- **Concrete goals:** Test stability, electromagnetic coupling, magnetic dipole moment ($g$-factor), gravitational equivalence, topological exchange / steric-vs-Pauli exclusion, and then evaluate how far the full 4+1D bulk-brane + photon-bundle model reaches toward atoms, molecules, and computational chemistry.

### Beyond-E: Proton / Neutron / Electron Internal Structure & Non-Annihilation *(User, 2 Dec 2026)*
- **Core question:** Why do $e^- + e^+$ annihilate into radiation while $p + e^-$ do not collapse/annihilate — and what internal brane-defect structure accounts for the proton, neutron, and electron?
- **Mandatory experimental constraints:** Topological/species separation ($B=1$ vs. $L=1$, $m_p/m_e \approx 1836$), neutron mass excess $+0.782\text{ MeV}$, spin-$1/2$ neutrino requirement, and nucleon parton/magnetic-moment structure ($\mu_n = -1.91\,\mu_N \ll \mu_e$).

### Beyond-F: 3D Standing-Wave Atomic & Molecular Chemistry Playground *(User, 2 Dec 2026)*
- **Core question:** Can a 3D/4D nonlinear field PDE reproduce atomic orbitals, covalent bonding, and simple molecular interactions directly in physical 3D space ($O(V)$ volume scaling rather than $3N$-dimensional configuration space)?
- **Concrete tests:** One-electron prototypes ($\text{H}$, $\text{H}_2^+$) followed by multi-electron stress tests ($\text{He}$, $\text{H}_2$, $\text{Li}$) against exact energies and dissociation curves.

---

## Phase 5 — Deferred / Legacy Open Shelves (Preserved Untouched)
- **Unexplored non-relativistic mechanisms:** Paper 4 retired four explicit non-relativistic/preferred-frame architectures (`A`, UV-dispersive `B`, `C1`/`C2`, `D1`), not every conceivable non-relativistic law — explicitly deferred unless the relativistic Path B + Path A corridor hits a fatal wall.
- **Paused production `R4` (step 10) & blind `R3`:** Preserved untouched on disk until explicitly authorized.
