# Master Research Roadmap — Brane, Defect, Gravity & Field Program

**Last Updated:** 5 December 2026  
**Repository:** `/var/projects/toy_physics` (branch `ledger-v3-rebuild`)  
**Current Milestone:** **ALL Path A computation (`A1` `276c43ad0` `SCOPED CLEAR`, `A2` `5e27d1d20` `SCOPED CLEAR`, `A3a` `6fd552fb8` `CLEAR`, `A3b` Round 1 `SCOPED CLEAR`) 100% COMPLETE & INDEPENDENTLY CLEARED** — checkpointing Stage A3b and advancing immediately to **Paper 6** (modular one-section-per-proof master catalog + `PARAMETER_LEDGER.json` v4), sealing Goal 1 before launching **Paper 7 / Fork C** (unified live coupled 3+1D/4+1D PDE & emergent 0PN free fall)!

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

## Phase 2 (Active) — Path A: Nonlocal Induced Gravity Stability & Dynamical Vacuum Relaxation (`P4-Path-A-form-factor` & `P4-Path-A-vacuum`)

**Preregistration:** [path_a_gravity_vacuum_preregistration_2026-12-03.md](path_a_gravity_vacuum_preregistration_2026-12-03.md) (locked at `73289231e`; galactic-scale dark matter deferred until after Path A per user direction, 3 Dec 2026).

- [x] **Stage A1 (`P4-Path-A-form-factor`, committed `276c43ad0`, `SCOPED CLEAR` Round 3, `0` blocking):** Dual Route A (BV heat kernel) = Route B (10×10 flat-space 1-loop, `300/300` exact zeros, `38/38` zero dimensions, `191` clean zero-message Wolfram runs, `16,679` verified hashes). Retired all `128` sharp-cutoff families (`R1`, `R3-sharp`) via Rouché proof ($\operatorname{Im}\omega \sim c\Lambda\sqrt{4\pi n} \to +\infty$). Proved 4D smooth minimal scalars (`R2a`/`R2b2`/`R2b3`, `Pop-S0`) clear `A-G1` pole-free on the physical sheet (`m=0.5` adds 1 healthy positive-residue scalaron `h*Res = +2.53 > 0`), whereas every fermion/photon-bearing 4D mix hits Euclidean tachyons or complex growing spin-2 poles (Cross-Sector Spin-Mix Catch). Proved 4+1D bilayer (`R3-smooth`) scalar spin-2 has `0` nonreal physical-sheet poles across `30` preparations with causal cut-matched $G_{\rm ret}$ (`1.14e-7`), while bilayer spin-0 develops complex growing modes ($91.87\pm 10.98i$ at $\epsilon=0.1$; `3`/`6` at $\epsilon=0.01$) and capped $\epsilon=0.1$ Dirac/mixed searches log `30` unresolved upper-half-plane candidate growing modes (`+inf` continuum bound) despite positive Dirac Euclidean axes. Verified Lorentz decoupling portals (`P1` convergent `|g_bulk| < 4.916e-7`; `P2` UV-divergent, `1.757e-7` scan-specific to `PV(160,320)`).
- [x] **Stage A2 (`P4-Path-A-vacuum`, committed `5e27d1d20`, `SCOPED CLEAR` Round 2, `0` blocking):** `30` guarded runs (`7/7` strictly serial zero-message Wolfram runs, `367/367` verified hashes). Closed-brane & constant-sum laws (`V1a-cons`, `V1a-chemical`, `V1a-wave`, `V1b`, `V2a`, `V2b` $w_p=-1$) all retain unit additive sensitivity `1` (`V1a` $K<0$ ghost; `V1a-wave` overconstrained during transfer; rolling scalar states lack static Cassini equilibria); fixed-mass stretching ($\Delta\alpha/\alpha\sim e^{60}$) is excluded while imposed constant thickness gives $\Delta\alpha/\alpha=0$. Open-brane `V2b` with redshifting projection ($w_p=0,1/3$) achieves $dH_\infty^2/d(\delta\Lambda)=0$ for $\delta\Lambda>0$ in flat homogeneous FLRW (finite-time $t=10^4$ change `-34.8%` radiation / `+0.05%` dust), preserves radiation/matter deceleration (`235` + `494` freshly integrated histories), and preserves exterior GR 1PN gravity at $Q=0$ (Gaussian $\gamma-1=0$; saved Paper 5 B1 bound neutral defect $\gamma-1=9.014\times 10^{-12}$, $G_{\rm eff}/G=1.000000000064$, von Laue trace `-5.17e-18`), **but** does not clear Tier-3 `A-G2` unconditionally due to the dual-CAS-verified curved-metric geodesic lock eliminating independent longitudinal radiation modes at $Q\ne 0$ (dust & $Q=0$ local test unaffected), unit tuning relocated to $\rho_{v0}$ with no microscopic reservoir Hamiltonian, negative projection density at $\delta\Lambda=-0.5$, and the unfixed `10^-61` rate hierarchy.
- [x] **Stage A3a (Fork A — committed `6fd552fb8`, `CLEAR` Round 2, `0` blocking, `A-G3a` PASS):** `72` guarded runs (`9/9` serial Wolfram runs, `8` zero-message + `1` preserved historical exit-2 run, `968/968` verified hashes). **Composite photon/fermion dissolution (`A3a-2`) clears Tier-3 globally:** all three massless mixed populations (`PathB`, `Mix1`, `Mix2`) under both `R2b2` and `R2b3` ($\equiv$ massless `R2a`) are 100% globally pole-free on the physical sheet below exact complex spin-2 onset brackets (`0.256–0.682`), verified out to $|z|=10^6$ + Rouché exterior at $r_{\rm comp}=0.05$ with exact GR $1/r$ potentials ($|\gamma(1000)-1|\le 1.624\times 10^{-6}$) and causal retarded propagation (`3.033e-13` cut–Bromwich diff). **Finite-depth Pöschl–Teller bilayer (`A3a-1c`):** making the microscopic healing scale finer than the bound-state depth ($\Lambda_{\rm heal}/\kappa = 2, 5$) drives every spin-0 complex pole down through the real cut ($\Lambda_{\rm heal}/\kappa \approx 1.4\text{–}2.09$) onto the damped second sheet (`R=200` spin-0 counts `[2,1,0]` at $\nu=3$ for both bound-only and full excess; $B_{\rm nl}, C_{\rm nl}$ UV-finite as $\Lambda_{\rm heal}\to\infty$), whereas rigid-box truncations at fixed $\Lambda_{\rm heal}=\kappa$ still develop spin-0 poles by $N_{\rm KK}=2\text{--}4$.
- [x] **Stage A3b (Fork B — `SCOPED CLEAR` Round 1, `0` blocking, + verified `N1`/`N2` pre-commit polish `0b3f30fa...`, `A-G3b` classified):** `36` guarded runs (`35` original runs covering `420` fixed preparations + `1` zero-replay append-only polish re-seal; `6/6` serial zero-message Wolfram runs, `0` `::` lines, `479/479` verified indexed entries). **`F1` cures both Stage A2 `V2b` obstructions:** unconstrained transverse drag yields covariant Euler force $b a_\nu = h_\nu{}^\mu\partial_\mu(P_p - \rho_v)$ and momentum determinant $(s+\eta)(s^2+w_p k^2)$, restoring radiation sound ($c_s^2=1/3$) while preserving $Q=0$ Cassini gravity ($\gamma-1=9.014\times 10^{-12}$ on Paper 5 defect) and smooth hydrostatic radiation response ($\delta\rho_p/\rho_p \approx 3.24\times 10^{-7}$); under $\delta\Lambda=-0.5$, `28/40` positive-initial-bath (`28/48` total) preparations stay nonnegative for life, and small fractions `0.01, 0.05, 0.10` at fast rates $\Gamma=10^4, 10^8$ preserve both bath positivity and ordinary radiation+matter deceleration (`++`), while unit rate hits the dilution peak (`f_crit=7.252e4` rad / `40.90` dust). **Weinberg holds on tested action-level conservative models (`F2a`):** `F2a-1` keeps unit slope `1` across all `97` expanding branches (`60` healthy $X\to 0$, `13` $X_*$ with $c_s^2=0$, `24` ghost; `23` turnarounds) and all `60/60` `F2a-2` histories turn around (`0.40–1418.57`). **Variational boundary (`F2b`/`F2c`):** unimodular relocates tuning into $\Lambda_{\rm int}$/initial $H_i$, two-variable sequestering requires acausal global 4-volume averaging, and the 5×5 Eulerian Helmholtz test rules out a direct single-copy first-order Eulerian action (requiring Clebsch/auxiliary bath variables or a doubled-field Schwinger–Keldysh open reservoir).
- [ ] **Paper 6 Checkpoint (Next — Modular "One Section Per Proof" Master Catalog):** Package the complete Path A record (Stages A1 + A2 + A3a + A3b + `PARAMETER_LEDGER.json` v4, preserving all 72 Paper 1–5 rows byte-for-byte and folding A1 `R3-N1`–`R3-N2`, A2 `R2-N1`–`R2-N5`, A3a `R2-N1`–`R2-N5`, and A3b `N1`–`N7`), audited by independent Opus review. (Fork C unified live two-defect PDE / 0PN free fall dedicated to **Paper 7**.)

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

### Beyond-G: Spontaneous Nucleation & Self-Emergence of the 3D Sheet From a Homogeneous 4D Superfluid *(User, 4 Dec 2026)*
- **Core question:** Can a homogeneous 4D quantum superfluid **spontaneously nucleate** a self-limiting 3D hyper-bilayer sheet (or closed $S^3$ bubble) with **zero external seed** — or does the model mathematically forbid spontaneous self-emergence without a seed or initial boundary condition?
- **Concrete tests:** Compare 4+1D Coleman–de Luccia false-vacuum $S^3$ bounce tunneling, Kibble–Zurek phase-quench topological trapping (plus 2D vortex-loop tearing rates), and Brazovskii/smectic finite-wavelength microphase self-assembly against the exact global-minimum surface-tension collapse obstruction.

### Beyond-H: Primordial Photon Origin (Reheating) & the Runaway-Bulk Freezing Paradox *(User, 4 Dec 2026)*
- **Core paradox:** If sheet nucleation settles into a lower-energy ordered state and releases latent heat into primordial trapped 3D photons (CMB), why has the entire 4D bulk not already frozen solid into that state — and how does violent early-time photon reheating stay separate from radiatively quiet late-time constant-$H_0$ expansion (`COBE/FIRAS` $|\Delta I/I| < 5\times 10^{-5}$)?
- **Concrete tests:** Coupled 4+1D nucleation + gauge-field energy-budget test across self-limiting 3D-only frustration and supercooled metastable bulk fronts.

### Phase 4 Real-Data Cross-Checks Deferred From Path A *(User, 3–4 Dec 2026)*
- **Galactic-scale dark-matter discriminator:** Low-acceleration modified-brane gradient ($a \lesssim a_0$) vs. electrically neutral `S_PathB` defects ($Q_+ = Q_-$) checked against solar-system 1PN/2PN, equal lensing $\Psi=\Phi$, and GW170817 $c_g = c$.
- **Extreme-field bilayer magnetic-pinch bounds:** Compare non-birefringent bilayer magnetic pinching ($\delta H/H_0 \sim -u_B/\mathcal{E}_{\rm slab}$, shifting impedance $\eta \propto 1/H$ and $\alpha_{\rm em} \propto 1/H$ while keeping $c_\parallel = c_\perp = c$) against magnetar X-ray lines ($B \sim 10^{11}\,\text{T}$), LHC grazing heavy-ion fields ($B \sim 10^{15}\,\text{T}$, `0.372 GeV` scale), and LHC light-by-light scattering; also investigate whether a `~50`-skin-width leaflet-tunneling bilayer ($e^{-H_0/\ell_0}$) or logarithmic running can mechanically generate the $m_e/M_{\rm Pl} \sim 10^{-22}$ ($F_{\rm grav}/F_{\rm elec} \sim 10^{-43}$) hierarchy.

---

## Phase 5 — Deferred / Legacy Open Shelves (Preserved Untouched)
- **Unexplored non-relativistic mechanisms:** Paper 4 retired four explicit non-relativistic/preferred-frame architectures (`A`, UV-dispersive `B`, `C1`/`C2`, `D1`), not every conceivable non-relativistic law — explicitly deferred unless the relativistic Path B + Path A corridor hits a fatal wall.
- **Paused production `R4` (step 10) & blind `R3`:** Preserved untouched on disk until explicitly authorized.
