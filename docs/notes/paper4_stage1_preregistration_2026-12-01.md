# Paper 4 Stage 1 Pre-Registration Record (Classes A, B, C, D)

**Date:** 1 December 2026  
**Baseline:** Locked Paper 3 commit `54b09766` (Papers 1 `356445e1`, 2 `ba1431e7`, 3 `54b09766`, and Stage 1+2 R&D `e3c81cde` are strictly read-only; `R4` stays paused at step 10; `R3` stays strictly blind).  
**Status:** Pre-registered **before** executing any Paper 4 calculation. Contains the fixed parent actions, blind observables, and pre-registered retirement/advancement criteria (`M1`–`M7`).  
**Blindness rule:** This file holds the pre-registered `M1`–`M7` pass/retire thresholds for post-run evaluation by the orchestrator and independent reviewers. **Worker prompts must NOT copy Section 3 (thresholds/targets) or suggest fixes.**

---

## 1. Execution Cadence (One Class at a Time)

To avoid compression, missing specifications, or mid-run patching, Paper 4 Stage 1 evaluates four fixed parent-action classes sequentially:
1. **Stage 1A — Class A:** Codimension-1 brane embedding (`A1`) + 3+1D local nonlinear elastic/Cosserat supersolid brane (`A2`).
2. **Stage 1B — Class B:** Composite-tetrad / Sakharov 1-loop induced metric + Volovik `q`-theory vacuum (`B1`) with explicit UV Lorentz-violating dispersion.
3. **Stage 1C — Class C:** Microscopic rank-2 symmetric tensor gauge theories — scalar-charge (`C1`) and vector-charge / spatial-diffeomorphism-constrained Hořava-type (`C2`).
4. **Stage 1D — Class D:** Fixed 3+1D two-sector superfluid/supersolid hydrodynamic analog metric (`D1`).

Each stage is run blindly by the compute worker, audited and evaluated against Section 3's pre-registered gates, independently reviewed, and logged into the Paper 4 extension of `PARAMETER_LEDGER.json` (`schema_version: 2`) before starting the next class.

---

## 2. Fixed Parent Actions (Locked Before Computation)

All actions are formulated in flat 3+1D substrate coordinates $(t, x^1, x^2, x^3)$ with substrate time $t$ (no operational proper-time rescaling of substrate equations).

### Class A (`Stage 1A`)
- **Action `A1` (Codimension-1 Thin Brane in Flat 4+1D Bulk):**
  Single transverse embedding field $w(t, \mathbf{x})$ (`[L]`) in flat 4+1D bulk with cone speed $c_b$ (`[L/T]`); induced metric
  $$g_{\mu\nu}[w] = \eta_{\mu\nu} - \partial_\mu w\,\partial_\nu w, \qquad \eta_{\mu\nu} = \operatorname{diag}(+c_b^2, -1, -1, -1),$$
  extrinsic curvature $K_{\mu\nu} = \partial_\mu \partial_\nu w / \sqrt{1 - c_b^{-2}\dot{w}^2 + |\nabla w|^2}$, brane tension $\sigma_b > 0$ (`[E/L^3]`), bending rigidity $\kappa_K \ge 0$ (`[E/L]`), real massive scalar matter $\psi$ with inverse Compton length $\mu_\psi$ (`[1/L]`), and test Maxwell field $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu$ (with $\varepsilon_0 \mu_0 = c_b^{-2}$):
  $$S_{A1}[w, \psi, A_\mu] = \int dt\,d^3x\,\sqrt{-\det(g[w])/c_b^2} \left( -\sigma_b + \frac{1}{2}\kappa_K K^{\mu\nu} K_{\mu\nu} + \frac{1}{2} g^{\mu\nu}[w]\,\partial_\mu\psi\,\partial_\nu\psi - \frac{1}{2}\mu_\psi^2 \psi^2 - \frac{1}{4\mu_0} g^{\mu\alpha}[w] g^{\nu\beta}[w] F_{\mu\nu} F_{\alpha\beta} \right).$$
- **Action `A2` (3+1D Local Nonlinear Elastic + Cosserat Supersolid Brane):**
  Elastic displacement $u_i(t, \mathbf{x})$ (`[L]`, $i=1,2,3$) defining material coordinates $X_i(\mathbf{x}, t) = x_i - u_i(\mathbf{x}, t)$, deformation gradient $F_{ij} = \partial X_i/\partial x_j = \delta_{ij} - \partial_j u_i$, Jacobian $J = \det F$, Eulerian material velocity $v_{{\rm el}, i} = (F^{-1})_{ij}\dot{u}_j$, finite Euler–Almansi strain $e^{\rm EA}_{ij} = \frac{1}{2}(\delta_{ij} - (F^T F)_{ij})$, Cosserat microrotation $\theta_i(t, \mathbf{x})$ (dimensionless radians, `\Theta \equiv 1`, matching `[\frac{1}{2}\nabla\times\mathbf{u}] = 1`), finite lattice-spacing dispersion length $\ell_{\rm lat}$ (`[L]`), scalar matter field $\psi(t, \mathbf{x})$ (`[1]`, with normalization $\rho_\psi$ `[M/L]`, rest-frame speed $c_{\psi,0}$, and frequency $\omega_\psi$), and transverse curl/optical 1-form $W_i(t, \mathbf{x})$ (`[Q/L]`, Paper 2 dual-EM convention) with Lie-dragged time derivative $D_t^{\rm Lie} W_i = \dot{W}_i + v_{{\rm el}, j}\partial_j W_i + W_j\partial_i v_{{\rm el}, j}$ and explicit photoelastic couplings $p_1, p_2$ (pure material-coordinate pullback is $p_1 = p_2 = 0$):
  $$\mathcal{L}_{A2} = \frac{1}{2}\rho_{\rm el} J |\mathbf{v}_{\rm el}|^2 - \frac{1}{2}\lambda_{\rm el}(\operatorname{tr} e^{\rm EA})^2 - \mu_{\rm el}\operatorname{tr}((e^{\rm EA})^2) - \frac{1}{2}\mu_{\rm el}\ell_{\rm lat}^2|\nabla^2\mathbf{u}|^2$$
  $$+ \frac{1}{2}I_{\rm rot}|\dot{\boldsymbol{\theta}}|^2 - \frac{1}{2}K_{\rm rot}|\nabla\times\boldsymbol{\theta}|^2 - \frac{1}{2}K_{\rm div,\theta}(\nabla\cdot\boldsymbol{\theta})^2 - \frac{1}{2}\kappa_c\left|\boldsymbol{\theta} - \frac{1}{2}\nabla\times\mathbf{u}\right|^2$$
  $$+ \frac{1}{2}\rho_\psi J \left[(\dot{\psi} + \mathbf{v}_{\rm el}\cdot\nabla\psi)^2 - c_{\psi,0}^2 (F^{-1} F^{-T})^{ij}\partial_i\psi\,\partial_j\psi - \omega_\psi^2 \psi^2\right]$$
  $$+ \frac{1}{2}\mu_{\rm EM,0} J (F^{-1} F^{-T})^{ij}(D_t^{\rm Lie} W)_i (D_t^{\rm Lie} W)_j - \frac{1}{2\varepsilon_{\rm EM,0}} \left[ J^{-1}(F^T F)_{ij} + p_1 \operatorname{tr}(e^{\rm EA})\delta_{ij} + p_2 e^{\rm EA}_{ij}\right](\nabla\times\mathbf{W})^i(\nabla\times\mathbf{W})^j.$$

### Class B (`Stage 1B` — Locked Full Specification, Dimension-Verified in `(M, L, T, Q)`)
Coordinates: flat 3+1D substrate $(t, x^1, x^2, x^3)$ with bare reference speed $c$ (`[L/T]`), rescaled derivative $\partial_0 \equiv c^{-1}\partial_t$ (`[1/L]`) and $\partial_i = \partial/\partial x^i$ (`[1/L]`), signature $(+,-,-,-)$ with flat background $\eta_{\mu\nu} = \operatorname{diag}(+1, -1, -1, -1)$.  
Auxiliary/composite tetrad $e^a_\mu(x)$ (`[1]`) forming dimensionless effective metric $g_{\mu\nu} = \eta_{ab} e^a_\mu e^b_\nu = \eta_{\mu\nu} + h_{\mu\nu}$ (`[1]`, **zero bare Einstein–Hilbert term**), unit timelike substrate vector $u^\mu$ normalized by $g_{\mu\nu} u^\mu u^\nu = +1$ (flat $u^\mu = (1, 0, 0, 0)$), positive-definite spatial projector $\gamma^{\mu\nu} = -g^{\mu\nu} + u^\mu u^\nu$, and self-adjoint spatial Laplacian $\Delta_\perp \phi \equiv -\frac{1}{\sqrt{-g}}\partial_\mu(\sqrt{-g}\gamma^{\mu\nu}\partial_\nu\phi)$.  
Parent action `S_{B1} = S_{\rm vac} + S_{\rm ind} + S_{\rm sqed}` (`14/14` energy-density terms verified in `(M, L, T, Q)`):
- **Sector `B1-vac` (Conserved 4-Form Vacuum `q`-Theory):**
  3-form $C_{\nu\rho\sigma}$ (`[M L^{-2}]`), $F_{\mu\nu\rho\sigma} = 4\partial_{[\mu} C_{\nu\rho\sigma]}$ (`[M L^{-3}]`), $q \equiv -\frac{1}{24\sqrt{-g}}\tilde\epsilon^{\mu\nu\rho\sigma} F_{\mu\nu\rho\sigma}$ (`[M L^{-3}]`, $\tilde\epsilon^{0123} = +1$), smooth vacuum energy density $\varepsilon(q)$ (`[E/L^3]`, explicit benchmark $\varepsilon(q) = \varepsilon_0 + \frac{1}{2}\chi_q^{-1}(q - q_{\rm min})^2$ with $\varepsilon_0 > 0$, $\chi_q^{-1}$ `[M^{-1} L^5 T^{-2}]`):
  $$S_{\rm vac}[g, C] = -\int dt\,d^3x\,\sqrt{-g}\,\varepsilon(q).$$
- **Sector `B1-ind` ($N_s$ Minimally Coupled Real Scalars with UV Spatial Dispersion):**
  Fields $\phi_s$ (`[M^{1/2} L^{1/2} T^{-1}]`), inverse Compton scale $\mu_s$ (`[1/L]`), UV scale $\Lambda$ (`[1/L]`), dimensionless UV dispersion coefficient $\alpha_s \ge 0$:
  $$S_{\rm ind}[g, u, \{\phi_s\}] = \int dt\,d^3x\,\sqrt{-g}\sum_{s=1}^{N_s}\frac{1}{2}\left[g^{\mu\nu}\partial_\mu\phi_s\,\partial_\nu\phi_s - \mu_s^2\phi_s^2 - \frac{\alpha_s}{\Lambda^2}(\Delta_\perp\phi_s)^2\right].$$
- **Sector `B1-sqed` (Gauge-Invariant Scalar QED with Equal Bare Speed `c` and UV Dispersion):**
  Complex charged scalar $\Phi$ (`[M^{1/2} L^{1/2} T^{-1}]`, mass scale $\mu_\Phi$ `[1/L]`, charge $e_{\rm ch}$ `[Q]`), 4-potential $A_{\bar\mu} = (A_0/c, \mathbf{A})$ (`[M L Q^{-1} T^{-1}]`, all components equal dimension), $D_{\bar\mu}\Phi = (\partial_{\bar\mu} + i\frac{e_{\rm ch}}{\hbar} A_{\bar\mu})\Phi$, dimensionless $\alpha_{\rm QED} = \frac{\mu_0 c e_{\rm ch}^2}{4\pi\hbar}$, dimensionless UV dispersion coefficients $\alpha_\Phi, \alpha_A \ge 0$ (evaluated in Coulomb gauge $\nabla\cdot\mathbf{A} = 0$ on flat background):
  $$\mathcal{L}_{\rm sqed} = (D_0\Phi)^*(D_0\Phi) - |\mathbf{D}\Phi|^2 - \mu_\Phi^2|\Phi|^2 - \frac{\alpha_\Phi}{\Lambda^2}|\mathbf{D}^2\Phi|^2 + \frac{1}{2\mu_0}\left(|\partial_0\mathbf{A} - \nabla A_{\bar 0}|^2 - |\nabla\times\mathbf{A}|^2 - \frac{\alpha_A}{\Lambda^2}|\nabla\times(\nabla\times\mathbf{A})|^2\right).$$

### Class C (`Stage 1C` — Locked Full Specification, Dimension-Verified in `(M, L, T, Q)`)
Coordinates: flat 3+1D substrate $(t, x^1, x^2, x^3)$ with spatial derivatives $\partial_i = \partial/\partial x^i$ (`[1/L]`), substrate time derivative $\dot{f} \equiv \partial_t f$ (`[1/T]`), and bare reference speed $c$ (`[L/T]`). All energy densities have dimension `[E/L^3] = [M L^{-1} T^{-2}]` (`27/27` dimensional checks verified in `(M, L, T, Q)`).

- **Action `C1` (Local 3+1D Scalar-Charge Symmetric Rank-2 $U(1)$ Tensor Gauge Theory):**
  Symmetric rank-2 spatial tensor potential $A_{ij} = A_{ji}$ (`[1]`, 6 real components), scalar potential $\phi_g$ (`[L^2 T^{-1}]`, 1 real component), scalar gauge parameter $\chi(t, \mathbf{x})$ (`[L^2]`) with gauge transformation
  $$\delta A_{ij} = \partial_i \partial_j \chi, \qquad \delta \phi_g = \partial_t \chi.$$
  Gauge-invariant field strengths:
  $$E_{ij} = \dot{A}_{ij} - \partial_i \partial_j \phi_g \quad ([T^{-1}]), \qquad B_{ij} = \epsilon_{ikl}\partial_k A_{lj} \quad ([L^{-1}]),$$
  $$R^{(3)}_{ij}[A] = \frac{1}{2}\left(\partial_k\partial_i A_{jk} + \partial_k\partial_j A_{ik} - \nabla^2 A_{ij} - \partial_i\partial_j A_{kk}\right) \quad ([L^{-2}]), \qquad R^{(3)}_{\rm lin}[A] = R^{(3)}_{ii}[A] = \partial_i\partial_j A_{ij} - \nabla^2 A_{kk} \quad ([L^{-2}]).$$
  Parameters: kinetic stiffness $\rho_E > 0$ (`[M L^{-1}]`), dimensionless trace coupling $\lambda_E$, magnetic stiffness $K_B \ge 0$ (`[M L T^{-2}]`), dimensionless cross-contraction parameter $\gamma_B$, higher-derivative curvature stiffnesses $K_R, K_{\rm Ric} \ge 0$ (`[M L^3 T^{-2}]`), and source coupling $\kappa_g$ (`[T^{-1}]`) to mass-like scalar source density $\rho_{\rm src}$ (`[M L^{-3}]`) and symmetric tensor current $J_{ij} = J_{ji}$ (`[M L^{-1} T^{-1}]`):
  $$\mathcal{L}_{C1} = \frac{1}{2}\rho_E\left(E_{ij} E_{ij} - \lambda_E (\operatorname{tr} E)^2\right) - \frac{1}{2}K_B\left(B_{ij} B_{ij} + \gamma_B B_{ij} B_{ji}\right) - \frac{1}{2}K_R\left(R^{(3)}_{\rm lin}[A]\right)^2 - \frac{1}{2}K_{\rm Ric}\,R^{(3)}_{ij}[A]\,R^{(3)}_{ij}[A] - \kappa_g \rho_{\rm src}\phi_g + \kappa_g J_{ij} A_{ij}.$$
  (Covers both the $B_{ij}^2$ branch $K_B > 0, K_R = K_{\rm Ric} = 0$, the curvature-squared branch $K_B = 0, (K_R, K_{\rm Ric}) \neq (0,0)$, and the combined action; coupled test-matter compatibility is tested directly against a relativistic scalar $\psi$ and Maxwell field $A_\mu$.)

- **Action `C2` (Local 3+1D Vector-Charge / Spatial-Diffeomorphism-Constrained Non-Projectable Hořava-Type Brane):**
  Linearized ADM fields around flat 3+1D substrate space: symmetric spatial metric perturbation $h_{ij} = h_{ji}$ (`[1]`, 6 real components), shift vector $N_i$ (`[L T^{-1}]`, 3 real components), and lapse perturbation $\varphi_N$ (`[1]`, 1 real component), defining the linearized ADM metric $N = 1 + \varphi_N$, $\gamma_{ij} = \delta_{ij} + h_{ij}$, $N^i = \gamma^{ij} N_j$, $ds^2 = N^2 c^2 dt^2 - \gamma_{ij}(dx^i + N^i dt)(dx^j + N^j dt)$.  
  Foliation-preserving linearized spatial diffeomorphisms with spatial vector $\xi_i(t, \mathbf{x})$ (`[L]`):
  $$\delta h_{ij} = \partial_i\xi_j + \partial_j\xi_i, \qquad \delta N_i = \partial_t \xi_i, \qquad \delta \varphi_N = 0.$$
  Gauge-invariant linearized extrinsic curvature, 3D Ricci tensor/scalar, and quadratic 3D Einstein–Hilbert gradient density:
  $$K_{ij} = \frac{1}{2}\left(\dot{h}_{ij} - \partial_i N_j - \partial_j N_i\right) \quad ([T^{-1}]), \qquad K = K_{ii},$$
  $$R^{(3)}_{ij}[h] = \frac{1}{2}\left(\partial_k\partial_i h_{jk} + \partial_k\partial_j h_{ik} - \nabla^2 h_{ij} - \partial_i\partial_j h_{kk}\right), \qquad R^{(3)}[h] = \partial_i\partial_j h_{ij} - \nabla^2 h_{kk},$$
  $$V_{\rm EH}^{(2)}[h] = \frac{1}{4}\left(\partial_k h_{ij}\partial_k h_{ij} - 2\partial_j h_{ij}\partial_k h_{ik} + 2\partial_i h_{kk}\partial_j h_{ij} - \partial_k h_{kk}\partial_k h_{ll}\right) \quad ([L^{-2}]).$$
  Gravitational parent Lagrangian (stiffness $M_{\rm eff}^2 > 0$ `[M L^{-1}]`, tensor speed $c_2 > 0$ `[L T^{-1}]`, dimensionless kinetic trace parameter $\lambda_{\rm HL}$, dimensionless lapse-gradient parameter $\alpha_{\rm HL}$, UV curvature scale $\Lambda_{\rm HL}$ `[L^{-1}]`, dimensionless curvature-squared coefficients $\beta_1, \beta_2$):
  $$\mathcal{L}_{C2}^{\rm grav} = M_{\rm eff}^2\left[\left(K_{ij} K_{ij} - \lambda_{\rm HL} K^2\right) - c_2^2 V_{\rm EH}^{(2)}[h] + c_2^2\left(\varphi_N R^{(3)}[h] + \alpha_{\rm HL}|\nabla\varphi_N|^2\right) - \frac{c_2^2}{\Lambda_{\rm HL}^2}\left(\beta_1 (R^{(3)}[h])^2 + \beta_2 R^{(3)}_{ij}[h] R^{(3)}_{ij}[h]\right)\right].$$
  Matter and probe couplings (linearized in $(\varphi_N, N_i, h_{ij})$):
  1. General external conserved source (energy density $\mathcal{E}$ `[M L^{-1} T^{-2}]`, momentum density $j_i$ `[M L^{-2} T^{-1}]`, spatial stress $T_{ij} = T_{ji}$ `[M L^{-1} T^{-2}]`):
     $$\mathcal{L}_{C2}^{\rm ext} = -\mathcal{E}\,\varphi_N + j_i N_i + \frac{1}{2} T_{ij} h_{ij}.$$
  2. Relativistic point particle of rest mass $m$ (`[M]`) and limiting speed $c_m$ (`[L T^{-1}]`) moving at coordinate velocity $\mathbf{w}(t)$:
     $$L_{\rm pp} = -m c_m^2 \sqrt{N^2 - \gamma_{ij}(w^i + N^i)(w^j + N^j)/c_m^2}.$$
  3. Minimally ADM-coupled test scalar field $\psi$ (`[1]`, normalization $\rho_\psi$ `[M L^{-1}]`, speed $c_\psi$ `[L T^{-1}]`, rest frequency $\omega_\psi$ `[T^{-1}]`) and test Maxwell field $(A_0, A_i)$ (`[A_0] = M L^2 Q^{-1} T^{-2}`, `[A_i] = M L Q^{-1} T^{-1}`, $E_i = -\partial_i A_0 - \dot{A}_i$, $F_{ij} = \partial_i A_j - \partial_j A_i = \epsilon_{ijk} B_k$, permeability $\mu_0$ `[M L Q^{-2}]`, speed $c_\gamma$ `[L T^{-1}]`):
     $$\mathcal{L}_{C2}^{\psi} = \frac{1}{2}\rho_\psi N\sqrt{\gamma}\left[\left(\frac{\dot\psi - N^i\partial_i\psi}{N}\right)^2 - c_\psi^2 \gamma^{ij}\partial_i\psi\,\partial_j\psi - \omega_\psi^2\psi^2\right],$$
     $$\mathcal{L}_{C2}^{\rm EM} = \frac{1}{2\mu_0} N\sqrt{\gamma}\left[\frac{1}{c_\gamma^2 N^2}\gamma^{ij}\left(E_i - (\mathbf{N}\times\mathbf{B})_i\right)\left(E_j - (\mathbf{N}\times\mathbf{B})_j\right) - \frac{1}{2}\gamma^{ik}\gamma^{jl} F_{ij} F_{kl}\right].$$
  4. Uniform substrate vacuum energy density probe: $\mathcal{L}_{C2}^{\rm vac} = -\Lambda_{\rm vac} N\sqrt{\gamma}$ (`[\Lambda_{\rm vac}] = M L^{-1} T^{-2}`).

### Class D (`Stage 1D` — Summary Specification, Expanded Before Launch)
- **Action `D1`:** Local 3+1D two-sector superfluid/supersolid hydrodynamic parent action $(\rho, \phi_{\rm flow}, W_i, \psi)$ with both phonon and transverse curl modes propagating on the same background flow.

---

## 3. Pre-Registered Stage 1 Evaluation & Retirement Gates (Orchestrator-Only — NOT Leaked to Worker)

After each class's blind computation finishes and passes numerical/symbolic audit, it is evaluated against Paper 3's locked walls (`M1`–`M7`):

| Gate | Requirement to Advance Past Stage 1 | Retirement Condition (Zero Mid-Run Patching) |
| --- | --- | --- |
| **`M1`** | Protected local 2-DOF gapless helicity-`±2` sector with linear dispersion $\omega = c_{\rm gw} k$, positive kinetic energy, and zero extra radiative modes violating pulsar limits | Zero gapless `±2` modes, Lifshitz $\omega \propto k^2$, ghosts/tachyons, or unconstrained `O(1)` extra vector/scalar radiation |
| **`M2`** | Universal $T_{\mu\nu}$ static & dynamical coupling to rest energy, kinetic energy, and EM fields (automatic universal clock/ruler/mass scaling) | Zero static $1/r$ attraction between resting pressureless masses, non-universal stress coupling, or fine-tuned clock exponents required |
| **`M3`** | Consistent local nonlinear self-coupling (tested in Stage 2 if `M1`/`M2` clear) | Incompatible nonlinear closure or ghost instability |
| **`M4`** | Common effective wave cone and shared potential coupling across gravity, light, and matter: $\|\Delta_c\| \lesssim 10^{-15}$, $-2.6\times 10^{-7} \le \gamma_{\rm GW} - \gamma_{\rm EM} \le 1.2\times 10^{-6}$, and residual scalar drainage suppressed below `T3a`/`T3b` bounds | Split effective metric ($\gamma_{\rm GW} \neq \gamma_{\rm EM}$ or matter/light cone splitting) without an exact symmetry locking them |
| **`M5`** | Compatibility with sharp/nonlocal interface and compact dual EM | Incompatibility with Paper 2 sharp-interface / lossless EM requirements |
| **`M6` (`P4-VAC`)** | Dense equilibrium substrate background ($\rho_3 \sim 10^{30}\rho_{\rm crit}$) decouples from static gravity while localized excitations gravitate universally | Uncompensated background vacuum stress sourcing runaway curvature/strain |
| **`M7` (`P4-IR`)** | Explicit Weinberg–Witten premise escape AND concrete radiative protection preventing UV cutoff Lorentz violation from leaking into $\|\alpha_1\| \lesssim 10^{-4}$, $\|\alpha_2\| \lesssim 2.4\times 10^{-7}$, $\|\Delta_c\| \lesssim 10^{-15}$ | Unprotected 1-loop `O(\alpha_{\rm UV})` speed splitting or preferred-frame generation requiring fine-tuning at every loop order |

### Held-Out Out-of-Sample Protocol (Stage 2, Only If a Class Clears Stage 1)
- Allowed calibration inputs: **`0PN + EM/light + 1PN` ONLY**.
- Strictly held out as pass/fail tests: **2PN** (`c_2 = 7/4`, 2PN precession, 2PN Shapiro/lensing) and **blind `R3`**. Failing any held-out test retires the candidate class without patching.

---

## 4. Amendment & Stage-Outcome Audit Log

1. **2026-12-01 (Stage 1A angle-convention clarification — closing independent review `N4`):** Between the Stage 1A dimensional preflight (`paper4_stage1a_dimensions.json`) and the `A1`/`A2` dynamical runs, the user clarified that `\Theta` in Action `A2` is a label for dimensionless radians (`\Theta \equiv 1` in `(M, L, T, Q)`) rather than an independent 5th base dimension, and Section 2's `A2` text was amended accordingly. Section 3's `M1`–`M7` evaluation/retirement gates were never modified.
2. **2026-12-01 (Stage 1A outcome — Class A RETIRED):** Independent Claude Opus review (`_scratch/review_paper4_stage1a/claude_review.txt`) returned literal verdict **`SCOPED CLEAR`** (`0` blocking findings, `34/34` artifact hashes verified, all five 1-loop shifts reproduced independently to 10–13 digits). Both `A1` and `A2` fail pre-registered gates `M1` and `M2` unambiguously, and generic `A2` (`p_2 \neq 0`) also fails `M4` and `M7` (`M7` at the special pullback point `p_1 = p_2 = 0` remains outside Stage 1A scope). **Class A is retired without patching.**
3. **2026-12-01 (Stage 1B pre-registration lock):** Action `B1` (`B1-vac`, `B1-ind`, `B1-sqed`) expanded to exact, dimension-verified `(M, L, T, Q)` equations (`14/14` checks) prior to the Stage 1A checkpoint commit (`3d680d19`) so that Stage 1B's preregistration was committed immutably in git before any Stage 1B run launched.
4. **2026-12-01 (Stage 1B mid-run clarification — preferred-vector metric prescription & explicit PV photon regulator):** During Stage 1B, because $g_{\mu\nu} u^\mu u^\nu = +1$ alone does not uniquely determine the spatial components of $u^\mu[h]$ under $h_{0i}$, the user authorized computing **both** normalized prescriptions — coordinate-stationary $u^\mu = \delta^\mu_0/\sqrt{g_{00}}$ and slice-normal $u^\mu = g^{\mu 0}/\sqrt{g^{00}}$ — and reporting their exact difference. An explicit Pauli–Villars photon regulator mass $M_{{\rm PV},A}$ was also recorded alongside the PV scalar masses $(M_1, M_2)$ for the scalar self-energy sector. Section 3's `M1`–`M7` gates were never modified.
5. **2026-12-01 (Stage 1B outcome — UV-dispersive Class B RETIRED; covariant `\alpha = 0` baseline recorded as conditional):** Independent Claude Opus review (`_scratch/review_paper4_stage1b/claude_review.txt`) returned literal verdict **`REVISE`** on 1 blocking claim-precision finding **`B1`** (the single-pair PV table `(10, 20)` misstated the positive-$\alpha_\Phi$ photon shift as regulator-independent, whereas it grows as $\sqrt{M_{\rm PV}/\Lambda}$), while reproducing all six calculation areas to ~10 digits, verifying `30/30` initial artifact hashes and untouched preregistration `3d680d19`, and supporting retirement of UV-dispersive Class B. Closeout run `paper4_stage1b_pv_scan.py` (guarded, 2 GiB cap, zero swap, no deadlines; `35/35` artifact hashes and `61` historical preservation checks verified on disk without replaying any prior run) confirmed Case 2b ($\alpha_\Phi=1$) photon shifts rise $0.159031 \to 0.338716 \to 1.048962 \to 2.557552 \to 5.620911$ and Case 5 ($\alpha_\Phi=2$) rise $0.237894 \to 0.466086 \to 1.330680 \to 3.135363 \to 6.783750$ (in units $\alpha_{\rm QED}/\pi$) across $(M_1,M_2)/\Lambda = (5,10)$ to $(640,1280)$, matching the exact asymptotic radial integrand $4\sqrt{\alpha_\Phi}/15$, while covariant Case 1 ($\alpha_\Phi=0$) decays to $4.342\times 10^{-9}$ at $Q=1280$. `B1` and `N1`–`N7` are folded in prose; no new independent review was launched (`REVISE` remains the literal verdict). **Pre-registered gate outcome:** UV-dispersive substrate Class B ($\alpha_s > 0$ or $\alpha_\Phi > 0$) **fails `M4` and `M7` (`P4-IR`)** (unprotected UV-sensitive 1-loop photon speed shift violating $|\Delta_c| \lesssim 10^{-15}$ by $>11$ orders of magnitude for $O(1)$ dispersion; TT ratio $Z_s^{(2)}/Z_t^{(2)}$ explodes as $\alpha_s Q^2$: $1.6629 \to 7.2706 \to 82.5149$ at $\alpha_s=1$, $Q=1,4,16$, breaking linearized gauge invariance with divergent lapse/shift contacts, leaving `M1` unestablished) and is **retired without patching**. The covariant $\alpha = 0$ Sakharov baseline (`R/6`, $G_{\rm ind} = 12\pi c^3/(N_s\hbar\Lambda^2)$, exact 4-direction gauge kernel) + `B1-vac` `q`-theory ($\rho_{\rm grav} = \varepsilon - q\varepsilon' = 0$, zero local 4-form modes) is retained only as a **conditional** reference (`M6` requires dynamic $\mu_q$ re-selection and metric-proportional loop stress; `M7` leaves the Weinberg–Witten premise escape open; `N1` notes off-shell Coulomb-gauge dependence in the scalar self-energy).
6. **2026-12-01 (Stage 1C pre-registration lock):** Actions `C1` and `C2` expanded to exact, dimension-verified `(M, L, T, Q)` equations (`27/27` checks) prior to the Stage 1B checkpoint commit so that Stage 1C's preregistration is committed immutably in git before any Stage 1C run launches.

