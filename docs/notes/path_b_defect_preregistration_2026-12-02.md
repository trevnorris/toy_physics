# Path B Pre-Registration Record: Low-Energy Relativistic Trapped-Wave Defect + Dual-EM PDE (`P4-Path-B-defect`)

**Date:** 2 December 2026  
**Baseline:** Locked Paper 4 commit `b1f8de4b` (all four locked papers — Paper 1 `356445e1`, Paper 2 `ba1431e7`, Paper 3 `54b09766`, Paper 4 `b1f8de4b` — and Stages 1A–1E `185ad1a7` are strictly read-only; `R4` remains paused at step 10; `2PN` and `R3` remain strictly held out / blind).  
**Status:** Pre-registered **before** executing any Path B calculation. Directly addresses locked Paper 4 ledger obligation **`P4-Path-B-defect`** (`PARAMETER_LEDGER.json`, `schema_version: 2`, row `P4-Path-B-defect`) within `E2`'s valid low-energy relativistic regime ($E/(\hbar c) \ll \Lambda$).  
**Explicit EFT boundary:** Path B works inside `E2`'s low-energy relativistic regime ($E/(\hbar c) \ll \Lambda$) where induced 4D Einstein–Hilbert gravity holds, and explicitly leaves Paper 4's `Path A` obligations (`P4-Path-A-form-factor` UV nonlocal spectrum above $\Lambda$ and `P4-Path-A-vacuum` dynamical vacuum relaxation) open and separate.  
**Blindness rule:** Section 3 contains orchestrator-only evaluation and kill gates (`B-G1`–`B-G3`). **Compute worker prompts must NOT leak Section 3 thresholds, expected stability windows, Coulomb-blowup limits, or target values, and workers must NOT open this file.**

---

## 1. Execution Cadence (Three Sequential Stages)

1. **Stage B1 — Autonomous 3D Defect Existence, Exact Stress Closure, Charge Family & Linear Radial Stability (Flat Space, $G_{\rm ind} = 0$):**
   Derive and verify the exact `(M, L, T, Q)` dimensions, nonlinear field equations, Noether conservation laws, 3D Derrick / von Laue stress identity, first law $dE_{\rm tot} = \hbar\omega_+ dQ_+ + \hbar\omega_- dQ_-$, neutral and charged 3D radial BVP soliton families at fixed material parameters, Coulomb charge-limit boundary, and linearized radial perturbation stability spectra ($\ell = 0$ breathing and charge-polarization channels).
2. **Stage B2 — Derived Translational Inertia, Covariant Metric Scaling ($s_{\rm cov}$), Self-Gravity ($M_{\rm grav} = M_{\rm in}$), and Live PDE Free Fall (Weak-Field `0PN + 1PN`):**
   Derive boosted translational momentum $P_x(v)$ and energy $E(v)$ directly from $T^{\mu\nu}$ (testing Poincaré-stress cancellation of the EM $4/3$ anomaly without stipulating $m_{\rm coord} = E_{\rm rest}/c_{\rm local}^2$); solve the curved-space BVP in uniform weak $(\Phi, \Psi)$ to extract derived equilibrium energy, clock frequency, radius scaling, and $s_{\rm cov}$ across varying radius and $f_{\rm EM}$; solve the self-gravitating Einstein–Friedberg–Lee–Maxwell BVP ($G_{\rm ind} > 0$) to test $M_{\rm grav}/M_{\rm in} = 1$ independent of radius and $f_{\rm EM}$; and evolve live axisymmetric $(r, z, t)$ nonlinear PDE simulations dropping neutral and heavily charged defects side by side in the same external gravitational gradient.
3. **Stage B3 — Two-Body EM + Gravity Dynamics, Gravitomagnetism/TT Coupling, and Out-of-Sample Held-Out `2PN` Test:**
   Executed **only** if Stages B1 and B2 clear `B-G1` and `B-G2` without patching. Calibrations restricted strictly to `0PN + EM/light + 1PN`; `2PN` compactness/binding/optical observables and blind `R3` remain strictly held out as pass/fail tests.

---

## 2. Fixed Parent Action `S_PathB` (Locked Before Computation — `10/10` Dimensional Checks Verified in `(M, L, T, Q)`)

Coordinates: global evolution time $t$ (`[T]`), 3D brane space $x^i$ (`[L]`), built-in relativistic speed $c$ (`[L T^{-1}]`), rescaled derivatives $\partial_0 \equiv c^{-1}\partial_t$ (`[L^{-1}]`) and $\partial_i = \partial/\partial x^i$ (`[L^{-1}]`), signature $(+,-,-,-)$ with flat $\eta_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$. Every Lagrangian density has dimension `[E/L^3] = [M L^{-1} T^{-2}]`.

### Field Content & Base Dimensions `(M, L, T, Q)`
- **Low-energy `E2` induced metric:** dimensionless $g_{\mu\nu}(t, \mathbf{x})$ (`[1]`, Ricci scalar $R$ `[L^{-2}]`), effective Newton constant $G_{\rm ind}$ (`[L^3 M^{-1} T^{-2}]`), valid for $E/(\hbar c) \ll \Lambda$.
- **Confining brane order parameter:** real scalar $\chi(t, \mathbf{x})$ (`[M^{1/2} L^{1/2} T^{-1}]`), vacuum expectation value $\chi_0 > 0$ (`[M^{1/2} L^{1/2} T^{-1}]`), inverse wall-thickness scale $\mu_\chi > 0$ (`[L^{-1}]`), symmetry-breaking potential with zero vacuum energy at $\chi = \chi_0$:
  $$V(\chi) = \frac{\mu_\chi^2}{8\chi_0^2}\left(\chi^2 - \chi_0^2\right)^2, \qquad V(\chi_0) = 0, \qquad V''(\chi_0) = \mu_\chi^2.$$
- **Two opposite-charge trapped standing-wave fields:** complex scalars $\Phi_+(t, \mathbf{x}), \Phi_-(t, \mathbf{x})$ (`[M^{1/2} L^{1/2} T^{-1}]`), exterior mass-gap scale $m_\Phi > 0$ (`[L^{-1}]`), dimensionless gap-to-wall ratio $\eta_w \equiv m_\Phi / \mu_\chi$ (`[1]`).
- **Electromagnetic $U(1)$ gauge field:** 4-potential $\bar{A}_\mu = (A_0/c, \mathbf{A})$ (`[M L Q^{-1} T^{-1}]`), field strength $F_{\mu\nu} = \partial_\mu \bar{A}_\nu - \partial_\nu \bar{A}_\mu$ (`[M Q^{-1} T^{-1}]`), permeability $\mu_0$ (`[M L Q^{-2}]`), elementary charge $q_e > 0$ (`[Q]`), covariant derivatives:
  $$D_\mu^+ \Phi_+ = \left(\partial_\mu + i\frac{q_e}{\hbar}\bar{A}_\mu\right)\Phi_+, \qquad D_\mu^- \Phi_- = \left(\partial_\mu - i\frac{q_e}{\hbar}\bar{A}_\mu\right)\Phi_-.$$
- **Key dimensionless combinations:**
  $$\eta_w \equiv \frac{m_\Phi}{\mu_\chi}, \qquad \alpha_{\rm em} \equiv \frac{\mu_0 q_e^2 \chi_0^2}{\hbar^2 m_\Phi^2}, \qquad \kappa_{\rm grav} \equiv \frac{8\pi G_{\rm ind} \chi_0^2}{c^4}.$$

### Fixed Parent Action
$$S_{\rm PathB}[g, \chi, \Phi_+, \Phi_-, \bar{A}] = \int dt\,d^3x\,\sqrt{-g}\left[ \frac{c^4}{16\pi G_{\rm ind}} R + \frac{1}{2} g^{\mu\nu}\partial_\mu\chi\,\partial_\nu\chi - V(\chi) + g^{\mu\nu}(D_\mu^+\Phi_+)^*(D_\nu^+\Phi_+) + g^{\mu\nu}(D_\mu^-\Phi_-)^*(D_\nu^-\Phi_-) - m_\Phi^2\frac{\chi^2}{\chi_0^2}\left(|\Phi_+|^2 + |\Phi_-|^2\right) - \frac{1}{4\mu_0} g^{\mu\alpha} g^{\nu\beta} F_{\mu\nu} F_{\alpha\beta} \right].$$

### Stationary Spherical Defect Configurations (Fixed Material Benchmark)
At ONE fixed dimensionless material point ($\eta_w = 1.0$, $\alpha_{\rm em} = 0.010$ as primary benchmark, plus secondary cross-check $\eta_w = 2.0, \alpha_{\rm em} = 0.010$):
- **Neutral defect family ($Q_+ = Q_-$, $Q_{\rm em} = 0$):** $\Phi_+(t, r) = \Phi_-(t, r) = \frac{1}{\sqrt{2}}\phi(r)e^{-i\omega t}$, $\bar{A}_\mu = 0$, varying $\omega/m_\Phi c$ across the existence window.
- **Charged defect family ($Q_+ > 0, Q_- = 0$, $Q_{\rm em} = +q_e Q_+$; charge-conjugate negative defect $Q_+ = 0, Q_- > 0$):** $\Phi_+(t, r) = \phi_+(r)e^{-i\omega_+ t}$, $\Phi_- = 0$, $\bar{A}_0 = \bar{A}_0(r)$, $\bar{\mathbf{A}} = 0$, varying $\omega_+/(m_\Phi c)$ and mapping the entire branch up to any existence/stability boundary.
- **Partially charged intermediate states ($Q_+ > Q_- > 0$):** optional interpolation verifying continuous transition of EM binding fraction $f_{\rm EM} = I_E / E_{\rm tot}$ at fixed $(\eta_w, \alpha_{\rm em})$.

---

## 3. Pre-Registered Path B Evaluation & Kill Gates (Orchestrator-Only — NOT Leaked to Worker)

| Gate | Stage | Requirement to Advance | Retirement / Stop Condition (Zero Mid-Run Patching) |
|---|---|---|---|
| **`B-G1`** | Stage B1 | Fixed $(\eta_w, \alpha_{\rm em})$ supports smooth, finite-energy, bound ($E < m_\Phi c^2(Q_+ + Q_-)$), **linearly stable** ($\Omega_0^2 > 0$ in both breathing and charge-polarization $\ell=0$ channels; $dQ/d\omega < 0$) neutral AND charged ($f_{\rm EM} \gtrsim 1\%$) 3D trapped-wave defects obeying exact 3D Derrick/von Laue closure ($\int T_{ii} d^3x = 0$) and exact first law $dE = \hbar\omega_+ dQ_+ + \hbar\omega_- dQ_-$ | No smooth bound solution, saddle-point instability ($\Omega_0^2 < 0$) across all charged states, or non-closing stress/first-law residual that does not converge under mesh refinement |
| **`B-G2`** | Stage B2 | From the **same fixed PDE** with zero parameter retuning: (a) boosted field momentum gives $P_x/v \to E_{\rm rest}/c^2$ (Poincaré stress canceling the EM $4/3$ anomaly); (b) curved-space BVP derives $\delta\ln E_{\rm rest} = \delta\ln\omega_{\rm clock} = \delta\ln R_{\rm eq} = -U$ and $s_{\rm cov}$ automatically across radii and $f_{\rm EM}$; (c) self-gravitating BVP ($G_{\rm ind}>0$) yields $M_{\rm grav}/M_{\rm in} = 1$ independent of $R$ and $f_{\rm EM}$; (d) live axisymmetric PDE free fall yields $a_{\rm charged} = a_{\rm neutral}$ (Eötvös violation converging to $0$ under grid refinement) | Persistent non-converging $4/3$ inertia anomaly, non-universal $M_{\rm grav}/M_{\rm in} \neq 1$ vs. $f_{\rm EM}$ violating MICROSCOPE (`3.44e-12` extrapolated), or charged/neutral free-fall divergence in live PDE |
| **`B-G3`** | Stage B3 | After locking low-energy parameters on `0PN + EM/light + 1PN` ONLY: reproduces two-body Coulomb + gravitational forces, gravitomagnetic & spin-2 cavity response, and clears strictly held-out **2PN** compactness/binding/optical tests | Failure of any held-out 2PN test retires the defect action without patching |

---

## 4. Amendment & Stage-Outcome Audit Log

1. **2026-12-02 (Initial pre-registration lock):** Fixed parent action `S_PathB`, benchmark parameters $(\eta_w, \alpha_{\rm em})$, and Stage B1–B3 gates `B-G1`–`B-G3` locked after Paper 4 lock commit `b1f8de4b` (`10/10` `(M, L, T, Q)` dimensional checks, exact 3D Derrick/von Laue identity, exact charged first law, and 3D radial BVP existence verified in SymPy/SciPy prior to locking). To be committed immutably in git before any Stage B1 computation launches.
