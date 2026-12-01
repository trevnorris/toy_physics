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

### Class C (`Stage 1C` — Summary Specification, Expanded Before Launch)
- **Action `C1`:** Local 3+1D scalar-charge symmetric rank-2 $U(1)$ tensor gauge theory ($\partial_i\partial_j E_{ij} = \rho$) coupled to scalar matter and a $U(1)$ optical sector.
- **Action `C2`:** Local 3+1D vector-charge ($\partial_i E_{ij} = \rho_j$) / spatial-diffeomorphism-constrained Hořava-type action ($g_{ij}, N_i, N$, parameter $\lambda_{\rm HL}$) coupled to scalar matter and a $U(1)$ optical sector.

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
3. **2026-12-01 (Stage 1B pre-registration lock):** Action `B1` (`B1-vac`, `B1-ind`, `B1-sqed`) expanded to exact, dimension-verified `(M, L, T, Q)` equations (`14/14` checks) prior to the Stage 1A checkpoint commit so that Stage 1B's preregistration is committed immutably in git before any Stage 1B run launches.

