# Master Research Roadmap — Brane, Defect, Gravity & Field Program

**Last Updated:** 7 December 2026  
**Repository:** `/var/projects/toy_physics` (branch `master`, GPG-signed + `git-annex` for `*_data/**`)  
**Current Milestone:** **MODEL M STAGE M1d REVIEWED `SCOPED CLEAR` (Round 1, `0` blocking, manifest `832129f4...`, review `64811660...`, mid-audit handoff Claude Opus 5.5 High → Gemini 4 Neon XHigh) ABOVE LOCK `b45e46fa4` / M1c-ext `a7e87f8c9`!** Across all five analytic, 1D-numerical, and flat-lattice speed-cone sectors (`101/101` paired SymPy–Wolfram identities, `0` `::` lines in accepted Wolfram runs with `strictZeroMessageHistory: false` disclosed for 1 superseded failed shooting run, `0` swap across `16` local guard runs, `0` new 5D MC), Gate `M-G1d` achieves **`SCOPED PASS`**: **`M-G1d.1` PASS** (Branch 1 resting vacuum locked with $c_s=c$, narrow open-bulk radion $\Gamma/m_b = 4.46 \times 10^{-7}(g/v^2)^2 m^3/K_\theta$ at $\varepsilon=0.5$, 11-row Classical Mode Inventory with `0` spin-2; real-time M1.4 retired), **`M-G1d.2` CONDITIONAL / virial-obstructed in unmodified `S_5D^smooth`** (L1 & KK L2 closed; Rule S1 BIon tension window viable at $K_\theta m a^4 \ge 1.53 \times 10^{10}$, Rule S2 excluded at $1.12 \times 10^{36}$, periodic same-position tube has `0` 4D charge, BI core $+ J/R$ needs an added $b_n R^n$ term absent in unmodified `S_5D^smooth`), **`M-G1d.3` PASS + `DSG-soft`** (exact BVP/SL/Eöt-Wash/monopole screening `2.74–10.22 > ln 7`, wide-bilayer $\ell_H/H_0 = 11.8\text{–}85.3 > 10$), **`M-G1d.4` PASS** (PV $\alpha_1=-8, \alpha_2=-1$; Paper 6A induced metric pinned for Stage M1e; dynamical-metric origin & 0PN free fall open), and **`M-G1d.5` PASS (scoped)** (`DW::apply` identity `1.14e-14`, free $\pm 0.05$ `0.99956–1.00000`, MF tadpole `0.916365` vs `0.916325`, `48/48` paired Holm `p=1`, `SO(4)` `1/6`/`1/12` & `6` ideal species `c_i=1`). Ready for Stage M1d checkpoint commit on `master`, followed by pre-registration & pre-lock Opus spec review of **Stage M1e** (dedicated lattice-regulated induced-gravity `A_1 / G_ind` wall excess + covariant contact terms + fermion `m_out = 0.3 vs 1.87` sign-flip test + shared UV bag `Δρ_vac`).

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
- [x] **Paper 5 Checkpoint (`4a771f08`, `SCOPED CLEAR` Round 2 + verified `N1-R2`/`N2-R2` polish):** `14` pp., `8` vector figures (`manuscript.pdf` SHA-256 `b3b9d1be...`), `157` paired SymPy+Wolfram rows (`0` Wolfram messages), `1,435/1,435` package checks, `1,156/1,156` standalone checks, `72`-row `PARAMETER_LEDGER.json` v3 (`54/54` byte-exact Paper 1–4 rows + `P5-Path-B-disposition`), zero replay of B1–B3 runs.

---

## Phase 2 (Complete) — Path A: Nonlocal Induced Gravity Stability & Dynamical Vacuum Relaxation (`P4-Path-A-form-factor` & `P4-Path-A-vacuum`)

**Preregistration:** [path_a_gravity_vacuum_preregistration_2026-12-03.md](path_a_gravity_vacuum_preregistration_2026-12-03.md) (locked at `73289231e`) & [path_a_stage3_preregistration_2026-12-04.md](path_a_stage3_preregistration_2026-12-04.md) (locked at `c7ed4d062`).

- [x] **Stage A1 (`P4-Path-A-form-factor`, committed `276c43ad0`, `SCOPED CLEAR` Round 3, `0` blocking):** Dual Route A (BV heat kernel) = Route B (10×10 flat-space 1-loop, `300/300` exact zeros, `39` expanded / `38` report zero dimensions, `191` clean zero-message Wolfram runs, `16,679` verified hashes). Retired all `128` sharp-cutoff families (`R1`, `R3-sharp`) via Rouché proof ($\operatorname{Im}\omega \sim c\Lambda\sqrt{4\pi n} \to +\infty$). Proved 4D smooth minimal scalars (`R2a`/`R2b2`/`R2b3`, `Pop-S0`) clear `A-G1` pole-free on the physical sheet (`m=0.5` adds 1 healthy positive-residue scalaron `h*Res = +2.53 > 0`), whereas every fermion/photon-bearing 4D mix hits Euclidean tachyons or complex growing spin-2 poles (Cross-Sector Spin-Mix Catch). Proved 4+1D rigid bilayer (`R3-smooth`) scalar spin-2 has `0` nonreal physical-sheet poles across `30` preparations (`6` Euclidean poles) with causal cut-matched $G_{\rm ret}$ (`1.14e-7`), while bilayer spin-0 develops complex growing modes ($91.87\pm 10.98i$ at $\epsilon=0.1$; `3`/`6` at $\epsilon=0.01$) and capped $\epsilon=0.1$ Dirac/mixed searches log `30` unresolved candidate modes. Verified Lorentz decoupling portals (`P1` convergent `|g_bulk| < 4.916e-7` at $M_{\rm bulk}=0$; `P2` UV-divergent, `1.7575e-7` scan-specific to `PV(160,320)` at $M_{\rm bulk}/\Lambda=0.1$).
- [x] **Stage A2 (`P4-Path-A-vacuum`, committed `5e27d1d20`, `SCOPED CLEAR` Round 2, `0` blocking):** `30` guarded runs (`7/7` strictly serial zero-message Wolfram runs, `367/367` verified hashes). Closed-brane & constant-sum laws (`V1a-cons`, `V1a-chemical`, `V1a-wave`, `V1b`, `V2a`, `V2b` $w_p=-1$) all retain unit additive sensitivity `1`; fixed-mass stretching ($\Delta\alpha/\alpha\sim e^{60}$) is excluded while imposed constant thickness gives $\Delta\alpha/\alpha=0$. Open-brane `V2b` ($w_p=0,1/3$) achieves $dH_\infty^2/d(\delta\Lambda)=0$ for $\delta\Lambda>0$ in flat homogeneous FLRW (signed finite-time $t=10^4$ change `-34.8%` radiation / `+0.0458%` dust) and preserves $Q=0$ exterior gravity, but hits the dual-CAS-verified curved-metric geodesic lock eliminating independent longitudinal radiation modes at $Q\ne 0$.
- [x] **Stage A3a (Fork A — committed `6fd552fb8`, `CLEAR` Round 2, `0` blocking, `A-G3a` PASS):** `72` guarded runs (`9/9` serial Wolfram runs, `8` zero-message + `1` preserved historical exit-2 run, `968/968` verified hashes). **Composite photon/fermion dissolution (`A3a-2`) clears Tier-3 globally:** all three massless mixed populations (`PathB`, `Mix1`, `Mix2`) under both `R2b2` and `R2b3` ($\equiv$ massless `R2a`) are 100% globally pole-free on the physical sheet below exact complex spin-2 onset brackets (`0.25625–0.681640625`), verified at $r_{\rm comp}=0.05$ (`512`/`768` contours + uniform exterior bounds through $10^6$ and farther) with exact GR $1/r$ potentials ($|\gamma(1000)-1|\le 1.6242\times 10^{-6}$) and causal retarded propagation (`3.0329e-13` cut–Bromwich diff, analytic $t<0$ support). **Finite-depth Pöschl–Teller bilayer (`A3a-1c`):** making the microscopic healing scale finer than the bound-state depth ($\Lambda_{\rm heal}/\kappa = 2, 5$) clears `R=200` spin-0 counts `[0,0,0]`, `[1,0,0]`, `[2,1,0]` identically for bound-only and full excess (with UV-finite $B_{\rm nl}, C_{\rm nl}$ as $\Lambda_{\rm heal}\to\infty$).
- [x] **Stage A3b (Fork B — committed `2dfc18470`, `SCOPED CLEAR` Round 1, `0` blocking + verified `N1`/`N2` pre-commit polish `0b3f30fa...`, `A-G3b` classified):** `36` guarded runs (`35` original runs covering `420` fixed preparations + `1` zero-replay append-only polish re-seal; `6/6` serial zero-message Wolfram runs, `0` `::` lines, `479/479` verified indexed entries). **`F1` cures both Stage A2 `V2b` obstructions:** unconstrained transverse drag yields covariant Euler force $b a_\nu = h_\nu{}^\mu\partial_\mu(P_p - \rho_v)$ and momentum determinant $(s+\eta)(s^2+w_p k^2)$, restoring radiation sound ($c_s^2=1/3$) while preserving $Q=0$ Cassini gravity and smooth hydrostatic radiation response; under $\delta\Lambda=-0.5$, `28/40` positive-initial-bath (`28/48` total) preparations stay nonnegative for life, and small fractions `0.01, 0.05, 0.10` at fast rates $\Gamma=10^4, 10^8$ preserve both bath positivity and `++` eras, while unit rate hits the dilution peak (`f_crit=7.252e4` rad / `40.90` dust). **Weinberg holds on tested action-level conservative models (`F2a`):** `F2a-1` keeps unit slope `1` across all `97` expanding branches (`60` healthy, `13` $X_*$, `24` ghost; `23` turnarounds) and all `60/60` `F2a-2` histories turn around. **Variational boundary (`F2b`/`F2c`):** unimodular relocates tuning, two-variable sequestering requires acausal global 4-volume averaging, and the $\eta$-independent 5×5 Eulerian Helmholtz test rules out a direct single-copy first-order Eulerian action.
- [x] **Paper 6 Combined Monograph (committed `48e02eba3`, `SCOPED CLEAR` Round 2 + verified `R2-N3`–`R2-N6` pre-lock polish):** `11` pp., `3` vector figures (`e07b4852...`), `96`-row `PARAMETER_LEDGER.json` v4 (`72/72` byte-exact Paper 1–5 rows), `707/707` package checks, `579/579` standalone rebuild. Preserved immutably as internal archive; split for external/Zenodo release into Paper 6A and Paper 6B.
- [x] **Paper 6A (`research/papers/path_a_induced_gravity_stability/` — committed `b296c8260`, external-journal / Zenodo induced-gravity split, externally reviewed & verified):** `10` pp., `2` vector figures (`02edb676...`, `paper6a-zenodo.zip` `d4825634...`), `319/319` checks, `373` paired SymPy–Wolfram objects, `115` species-scaling probes, `191/191` hashes (`0` gitignored), `87`-row `PARAMETER_LEDGER.json` (`72/72` Paper 1–5 rows byte-exact), `9` verified citations, `0` asserts, `0` Wolfram messages & `0` swap on final/rebuild suites. Incorporates $h\Lambda^4$ induced vacuum-energy sum, universal IR slip tail, sub-Planckian large-$N_s$ crossover (`28`/`44` scalars at $r_{\rm comp}=0.05$; no detected spin-2 onset through $r_{\rm comp}=1$ at $N_s=100$), and explicit substrate mapping.
- [x] **Paper 6B (`research/papers/path_a_dynamical_vacuum_exchange/` — external-journal / Zenodo dynamical-vacuum split, `SCOPED CLEAR` Round 2 + external Claude review & verified final polish):** `8` pp., `2` vector figures (`b6058632...`, `paper6b-zenodo.zip` `52d09724...`), `347/347` checks, `95/95` hashes (`0` gitignored), `104`-row `PARAMETER_LEDGER.json` (`87/87` Paper 1–6A rows byte-exact), `10` verified citations (`Weinberg`, `Henneaux–Teitelboim`, `Klinkhamer–Volovik 2008/2016`, `Klinkhamer–Savelainen–Volovik 2017`, `Wands et al.`, `Kaloper–Padilla`, `Bertotti`, `Sakharov`, `Visser`), `0` asserts, `0` Wolfram messages & `0` swap across all new/rebuild suites, `34/34` byte-identical clean-extraction products. Incorporates binary128 162-root Bessel-peak positivity scan ($\eta_*=1.1761465$/$0.8821099$), `1.54%`/`1.05%` large-$\eta$ asymptote match, crunch flags, analytic $(b_X, d_X)$ phase diagram, per-knot exact Gauss quadrature showing exact $\gamma=1$ equilibrium (`+7.93e-12` profile residual; `5.21e-13` 1,025-node BVP residual), bulk-stiffness SI dimensional reduction $1/\mu_0 = \kappa_B H_{\rm thick}$, and external bulk-pressure direction for $\rho_{v0}$. **Seals entire external Goal 1 release ahead of Phase 3 (Route 1: Atoms & Molecular Bonds Track).**

---

## Phase 3 (Next — Route 1, User Direction 5 Dec 2026) — Atoms & Molecular Bonds Track (Flat 3+1D EM Space)

> **Strategic rationale (Route 1):** Because gravity is $\sim 10^{39}\times$ weaker than EM inside atoms — and universal metric coupling (`E2`) + composite dissolution (`A3a-2`) preserve the gravity sector under matter-sector upgrades — we determine the true atomic/molecular matter PDE in fast flat 3+1D EM space **first**, before plugging the final real-matter sector once into the unified live coupled Gravity + EM PDE in Phase 4.

- [ ] **Step 1 — Heavy Non-Annihilating Nuclei + Light Electron Sector *(Focused slice of `Beyond-E`)*:** Split Paper 5's equal-mass $\Phi_\pm$ into heavy topologically protected nuclei ($M_p \gg m_e$, conserved baryon-like number preventing $p + e^-$ annihilation) coupled electromagnetically to a light negative electron wave/defect.
- [ ] **Step 2 — Non-Collapsing Orbitals, Self-Interaction Cure & $E=\hbar\omega$ Quantized Exchange *(Focused slice of `Beyond-C`)*:** Test how a single quantized electron standing wave avoids classical Hartree self-repulsion and radiates discrete $\Delta E = \hbar\omega$ transitions. **First quantitative chemistry milestones:**
  - **Hydrogen ($\text{H}$):** $1s, 2s, 2p$ stationary orbitals, exact Rydberg scaling ($-13.606\text{ eV}$), zero radiative collapse.
  - **Hydrogen molecular ion ($\text{H}_2^+$):** First live covalent chemical bond — exact bonding/antibonding potential curves $E(R)$, equilibrium bond length ($1.057\,\text{\AA}$), dissociation energy ($2.79\text{ eV}$), and live vibrational motion of two nuclei bound by one shared electron wave.
- [ ] **Step 3 — Spin-$1/2$ ($720^\circ$ Orientation Knots / Spinors) & Singlet/Triplet Pairing *(`Beyond-D`)*:** Upgrade the light electron sector from spin-0 scalar to a $720^\circ$ brane-orientation knot or Dirac spinor carrying spin-$1/2$ and magnetic dipole moment ($g \approx 2$), verifying singlet ($\uparrow\downarrow$) vs. triplet ($\uparrow\uparrow$) interaction differences.
- [ ] **Step 4 — Pauli Exclusion & Two-Electron Correlation *(`Beyond-A` + `Beyond-F`)*:** Directly test the two decisive quantum walls of chemistry on physical 3D field models ($O(N\cdot V)$ vs. $3N$-dimensional configuration space):
  - **Helium ($\text{He}$):** Spin-singlet pairing + inter-electron repulsion without self-interaction ($-79.0\text{ eV}$ total, $24.6\text{ eV}$ ionization).
  - **Molecular Hydrogen ($\text{H}_2$):** True electron-pair covalent bond ($0.741\,\text{\AA}$, $4.75\text{ eV}$) **and** clean dissociation to neutral $\text{H} + \text{H}$ (directly testing the same entanglement/correlation wall as `Beyond-A` Bell–CHSH).
  - **Lithium ($\text{Li}$, 3e) & Helium Dimer ($\text{He}_2$, 4e) — Pauli Litmus Tests:** $\text{Li}$ must place its 3rd electron into $2s$ ($5.39\text{ eV}$ ionization) instead of collapsing into $1s^3$, and $\text{He}_2$ must remain repulsive rather than forming a covalent bond.
- [ ] **Step 5 — Multi-Atom Chemistry Playground *(`Beyond-F`)*:** Extend the verified engine to $\text{LiH}$, $\text{H}_2\text{O}$, and simple molecular reactions.

---

## Phase 4 (Following Route 1) — Unified Live Coupled 3+1D Gravity + EM + Real-Matter PDE (0PN Free Fall)

- [ ] **Coupled 3+1D Dynamical Metric + Vacuum + Matter + Maxwell PDE:** Plug the verified Phase 3 matter sector (or `S_PathB` as a classical benchmark control) into Path A's surviving dynamical `E2` gravitational metric + `F1` vacuum equations inside **one single coupled numerical-relativity + matter + EM evolution code** (no prescribed background metrics).
- [ ] **Decisive unified runs:** Two freely orbiting dynamic defects simultaneously radiating gravitational TT waves and EM waves, bending live EM wave packets, and directly measuring emergent Newtonian 0PN / 1PN / 2PN free fall from one unified PDE.

---

## Phase 5 — Parked / Secondary "Beyond" Frontiers & Legacy Open Shelves

> **Deprioritized until after Phase 3 (Atoms & Molecular Bonds Track) per user direction (5 Dec 2026):** `Beyond-B` (MHD / fast magnetic reconnection), `Beyond-G` (spontaneous 4D sheet nucleation), `Beyond-H` (primordial CMB reheating), galactic dark matter, and extreme-field magnetar/LHC bilayer-pinch bounds remain documented below for later execution without blocking atomic/molecular progress.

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

### Beyond-G: Spontaneous Nucleation & Self-Emergence of the 3D Sheet From a Homogeneous 4D Superfluid *(User, 4 Dec 2026)*
- **Core question:** Can a homogeneous 4D quantum superfluid **spontaneously nucleate** a self-limiting 3D hyper-bilayer sheet (or closed $S^3$ bubble) with **zero external seed** — or does the model mathematically forbid spontaneous self-emergence without a seed or initial boundary condition?
- **Concrete tests:** Compare 4+1D Coleman–de Luccia false-vacuum $S^3$ bounce tunneling, Kibble–Zurek phase-quench topological trapping (plus 2D vortex-loop tearing rates), and Brazovskii/smectic finite-wavelength microphase self-assembly against the exact global-minimum surface-tension collapse obstruction.

### Beyond-H: Primordial Photon Origin (Reheating) & the Runaway-Bulk Freezing Paradox *(User, 4 Dec 2026)*
- **Core paradox:** If sheet nucleation settles into a lower-energy ordered state and releases latent heat into primordial trapped 3D photons (CMB), why has the entire 4D bulk not already frozen solid into that state — and how does violent early-time photon reheating stay separate from radiatively quiet late-time constant-$H_0$ expansion (`COBE/FIRAS` $|\Delta I/I| < 5\times 10^{-5}$)?
- **Concrete tests:** Coupled 4+1D nucleation + gauge-field energy-budget test across self-limiting 3D-only frustration and supercooled metastable bulk fronts.

### Parked Real-Data Cross-Checks Deferred From Path A *(User, 3–4 Dec 2026)*
- **Galactic-scale dark-matter discriminator:** Low-acceleration modified-brane gradient ($a \lesssim a_0$) vs. electrically neutral `S_PathB` defects ($Q_+ = Q_-$) checked against solar-system 1PN/2PN, equal lensing $\Psi=\Phi$, and GW170817 $c_g = c$.
- **Extreme-field bilayer magnetic-pinch bounds:** Compare non-birefringent bilayer magnetic pinching ($\delta H/H_0 \sim -u_B/\mathcal{E}_{\rm slab}$, shifting impedance $\eta \propto 1/H$ and $\alpha_{\rm em} \propto 1/H$ while keeping $c_\parallel = c_\perp = c$) against magnetar X-ray lines ($B \sim 10^{11}\,\text{T}$), LHC grazing heavy-ion fields ($B \sim 10^{15}\,\text{T}$, `0.372 GeV` scale), and LHC light-by-light scattering; also investigate whether a `~50`-skin-width leaflet-tunneling bilayer ($e^{-H_0/\ell_0}$) or logarithmic running can mechanically generate the $m_e/M_{\rm Pl} \sim 10^{-22}$ ($F_{\rm grav}/F_{\rm elec} \sim 10^{-43}$) hierarchy.

### Deferred / Legacy Open Shelves (Preserved Untouched)
- **Unexplored non-relativistic mechanisms:** Paper 4 retired four explicit non-relativistic/preferred-frame architectures (`A`, UV-dispersive `B`, `C1`/`C2`, `D1`), not every conceivable non-relativistic law — explicitly deferred unless the relativistic Path B + Path A corridor hits a fatal wall.
- **Paused production `R4` (step 10) & blind `R3`:** Preserved untouched on disk until explicitly authorized.
