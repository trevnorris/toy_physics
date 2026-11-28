# Notes for a future 0PN analog-gravity paper

**Working planning note, 27 November 2026.** Status: **Draft planning note — uncommitted, not a completed manuscript or acceptance claim.** Captures publication framing, target venues, key publishable results and obstructions, proposed outline, and pre-submission gates for the effective gliding-mouth 0PN free-fall derivation (`zero_pn_effective_closeout.md`, Milestones 1–3 in progress).

---

## 1. Strategic positioning and target venues

### How to frame the paper (and what to avoid)
- **Pitch as a rigorous "conditions and obstructions" paper in theoretical analog / emergent gravity:**
  - *Working title ideas:*
    - *"Structural Conditions and Obstructions for Newtonian Free Fall of Mobile Drains in an Acoustic Brane Analog"*
    - *"Dynamics, Virial Inertia, and Weak Equivalence of Gliding Draining Sinks in Analog Gravity"*
- **What NOT to claim:** Never pitch the paper as a replacement for General Relativity, a Theory of Everything, or a proof that the physical universe is a 4D supersolid. Keep the scope strictly boxed to **0PN Newtonian dynamics of mobile draining defects**, explicitly listing all constitutive assumptions handed off to future microscopic substrate work, and mentioning 1PN optics, `+w`/`-w` charge, and spin-2 gravitational waves only briefly in a closing "Outlook / Cross-Sector Obstructions" section.
- **Audience & utility:**
  - *Experimental analog-gravity labs* (draining vortices in water/helium, sonic-horizon BECs): low immediate lab utility (real lab drains are pinned pipes/lasers, not freely gliding self-stabilized conversion holes).
  - *Theoretical analog & emergent gravity* (backreaction, emergent Newtonian/Einstein dynamics, Weak/Strong Equivalence obstructions): **high direct utility**. Most analog-gravity papers address *kinematics* (test waves on fixed backgrounds); this paper addresses **dynamical two-body free fall of unequal sources with zero assigned bare mass** and establishes exact structural constraints.
- **Realistic target venues:**
  - *Classical and Quantum Gravity (CQG)*
  - *Physical Review D* (gravitation / analog-gravity section)
  - *Physical Review Research* or *New Journal of Physics*
  - arXiv: `gr-qc` cross-listed to `cond-mat.quant-gas`

---

## 2. Core publishable contributions

Referees in theoretical analog gravity value sharp quantitative **obstructions** at least as much as positive constructions. Highlight both equally:

### A. Quantitative obstructions & failure modes (why naive draining-sink gravity fails)
1. **Rigid-wall added mass kills Weak Equivalence:** A rigid impermeable draining cavity carries zero-intake solid-body dipole inertia $M_0 \propto \rho_3 R^3$ while fixed-drop 3D drainage scales as $D \propto R$, driving $C/M$ down with radius (measured 29% shortfall from $R=1$ to $R=8$ in `mouth_radius_pivot.md`, and $64\times$ drop on the rigid draining sphere control in `gliding_virial_0pn.md`).
2. **Permeability alone does not yield `C/D = 1`:** Removing the rigid wall eliminates $M_0 \propto R^3$, but horizontal momentum routing into the receiving bulk is an independent constitutive law—passive export gives $C_{\text{defect}}/D = 0$, whereas an explicit reciprocal front coupling gives $C_{\text{defect}}/D = 1$.
3. **Eötvös amplification of 3D area surface tension:** In a virially stabilized family, any area-scaling wall energy $S_{\text{area}} R^2$ violates universal $D/M$ across mass ratio $Q$ as $\Delta(D/M)/(D/M) \simeq -\frac{3}{2}\eta(Q - 1)$ (even $\eta = 10^{-6}$ produces a `0.274%` violation at $Q = 1836$), forcing linear $R^1$ rim scaling (or negligible area tension) and pure power-law conductance outside the slab-thickness crossover.
4. **The Strong Equivalence vs. 2.5PN monopole-radiation trade-off (standout theoretical finding):**
   - At zero rim ($S_{\text{len}} = 0$), relaxed pair radii swell to keep total intake $Q(d)$ constant through $O((R/d)^3)$—**eliminating radial monopole radiation**, *but* causing gravitational binding energy to fail to gravitate (intake deficit enters only at $O((R/d)^4)$ while binding mass enters at $O(R/d)$).
   - At matched linear rim ($S_{\text{len}}/a = 1/2$ for equal speeds, or $(\sqrt{19}-1)/6$ under acoustic-only flow mass), **leading binding-energy gravity matches identically for both equal and unequal masses with zero mass-ratio retuning** (leaving an $O(x^2)$ 2PN residual $-\frac{R_{1,0} R_{2,0}}{3 d^2}$)—*but* changing separation automatically varies $Q(d)$ and turns on a **2.5PN radial monopole acoustic radiation channel** with leading Kepler scaling $\gamma_d(0)/(\mu_{\text{red}}\Omega_K) \simeq 0.16 (v_{\text{rel}}/c)^5 \propto d^{-5/2}$ (strictly subleading at 0PN and zero on circular orbits, yet an $O(1)$ 2.5PN discriminator on eccentric binaries!).

### B. Clean, reproducible positive 0PN construction
1. **Exact dynamic virial mass closure (`M = E₀/c²`) with zero assigned bare mass:** One autonomous effective action combining a Gaussian gliding acoustic source ($\frac{2}{3} E_f / c_s^2$), an isotropic Nambu–Goto linear rim ensemble ($\frac{2}{3} E_r / c_w^2$), and a neutral confined scalar Dirichlet cavity mode ($\frac{4}{3} E_i / c_\gamma^2$, solved via Ritz eigenmodes) satisfies Laue stress cancellation at virial equilibrium ($E_i = E_f + E_r$), giving $M_{\text{total}} = E_0/c^2$ to `~10⁻¹⁵` at equal speeds across both spherical and Lorentz-contracted profiles.
2. **Resolution of the fixed-intake energy-sign paradox:** Unlike fixed-intake Lagally sink pairs (where approaching drains raise exterior kinetic energy and require $+2 F s$ inner power, `two_drain_energy.md`), the autonomous fixed-$\Delta\phi$ action yields attractive $V(d) = -D_1 D_2 / (4\pi\rho_3 d)$, positive kinetic mass, and exact on-shell Noether energy conservation ($dH/dt = 0$).
3. **Open-domain drag & radiation hierarchy:** Zero steady subsonic radiation drag ($u < c_s$); single-mouth oscillatory drag vanishing as $\omega^2$; exact dipole acoustic cancellation on unequal circular pairs with universal $D/M$ (power exponent `6.000` vs `4.001` with 10% mismatch); explicit brane-return screening/retardation validity window (`R-S14a-01`).
4. **Blind reserved-mass prediction & live unequal-mass free fall (Milestone 3):** Pre-declared reserved radii `7` and `10` verified to `2.22×10⁻¹⁶`; live collective-coordinate ODE (Level 3A) and direct 3D time-domain wave-PDE unequal-pair free-fall trajectories (Level 3B, using action-derived `+` source sign and non-double-counted `M_body v + P_field` momentum accounting) verifying $d^2 a_1/M_2 = d^2 a_2/M_1 \to G_{\text{eff}}$ as $d$ grows, $1/d^2$ scaling, and closed momentum + energy budgets.

---

## 3. Proposed paper outline (mapped to repo evidence)

1. **Introduction:** Kinematics vs. dynamical backreaction in analog gravity; why draining-sink attraction hits rigid-wall inertia, energy-sign, recoil, and equivalence obstructions; scope of this effective 0PN study (and explicit substrate time $t$ vs. operational clock time $\tau$).
2. **Why rigid-walled drains fail Weak Equivalence:** Concise synthesis of the rigid radius family (`mouth_radius_pivot.md`) and rigid draining-sphere benchmark (`gliding_virial_0pn.md`), isolating $C/D \approx 1$ vs. $M_0 \propto R^3$.
3. **Autonomous gliding-mouth effective action & exact virial inertia:** Action formulation (`zero_pn_effective_closeout.md` M1), Ritz-basis neutral cavity mode, exact $\frac{2}{3} + \frac{2}{3} + \frac{4}{3} \to M = E_0/c^2$ closure, unequal-speed sensitivity, momentum capture vs. passive export, and resolution of the fixed-intake vs. fixed-$\Delta\phi$ energy-sign paradox.
4. **Isolated universality, Eötvös bounds, and the binding-energy / monopole-radiation trade-off:** Area vs. linear rim scaling (`gliding_virial_0pn.md`), equal/unequal pair binding at $S_{\text{len}}/a = 1/2$ (`rim_pair_binding_0pn.md`), and the resulting 2.5PN Kepler-limit radial monopole channel (`0.16 (v/c)⁵`).
5. **Open-domain drag, dipole cancellation, and far-field return window:** Exact retarded Gaussian impedance, steady zero drag, unequal circular-pair dipole cancellation (`ω⁶`), and screened-return validity bounds (`R-S14a-01`).
6. **Blind predictions and live 3D time-domain unequal-mass free fall:** Isolated `(1, 4)` calibration, pre-declared `(7, 10)` reserved test, live ODE (3A) and 3D wave-PDE (3B) unequal-pair trajectories showing $O(1/d)$ convergence to asymptotic $G_{\text{eff}} M_1 M_2 / d^2$, momentum conservation (`M_body v + P_field`), and energy closure.
7. **Assumptions Box, microscopic obligations, and outlook:** Explicit table of boxed microscopic assumptions (`zero_pn_effective_closeout.md`), brief note on higher-sector hurdles (1PN optical slowing + clock/ruler `1:2` ratio, `+w`/`-w` charge, 2.5PN eccentric monopole vs. pulsar timing, and spin-2 `+`/`×` tensor gravitational waves).

---

## 4. Literature & prior-art checklist before submission

Position the paper squarely against existing literature so referees see clear continuity:
- **Analog gravity foundations & reviews:** Unruh (1981); Barceló, Liberati & Visser (*Living Reviews in Relativity*, 2011); Volovik (*The Universe in a Helium Droplet*).
- **Hydrodynamic sink forces & energy paradox:** Lagally's theorem, Kelvin–Bjerknes forces, and classic fluid-sink gravity objections (rigid added mass, fixed-intake kinetic energy sign).
- **BEC / superfluid $1/r$ gravity & backreaction analogs:** O'Dell, Giovanazzi, Kurizki & Akulin (2000) ($1/r$ laser-induced gravity in BECs); Schützhold / Unruh / Barceló–Finazzi–Liberati / Sindoni papers on backreaction and emergent Newtonian/Einstein dynamics.
- **Equivalence Principle & radiation constraints:** Eötvös Weak Equivalence bounds, Nordtvedt / Strong Equivalence effect for gravitational binding energy, and 2.5PN binary-pulsar damping constraints (Hulse–Taylor).
- **Emergent-gravity structural obstructions:** Weinberg–Witten theorem & condensed-matter emergent spin-2 context (briefly in Outlook).

---

## 5. Pre-submission gates

- [ ] Complete Milestone 3 (Level 3A live ODE + Level 3B live 3D wave PDE) and verify numerical/box/timestep convergence.
- [ ] Run formal two-leg independent review (`CLAUDE.md` G1–G4: fresh Claude + Grok) on the complete Milestones 1–3 code, manifests, and closeout report.
- [ ] Verify reproducibility bundle: self-contained scripts with explicit CLI `--input`/`--output`, pinned configs, JSON manifests, and figures (keeping R4 paused and R3 blind unless separately unblinded).
- [ ] Draft manuscript in strict "structural conditions & obstructions" tone with the Assumptions Box prominently placed.
