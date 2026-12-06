# Model M — Stage M1 Pre-Registration: Shear-Free 4D Superfluid Exterior, Finite Ordered Bilayer Band & Emergent $\mathbb{CP}^{N-1}$ Photon ($S_{\rm 5D}^{\rm rev}$)

**Date:** 6 December 2026  
**Immutable Baseline:** `PAPER6B_HEAD = 7676a470bedf573880ea73fe13a55b78f7fdd6a8` (branch `ledger-v3-rebuild`)  
**Guarded SymPy Verification:** `s11c-guard-f045b4228635` (`_scratch/model_m_prereg/verify_m1_rev_prereg.py`, `exitCode: 0`, `stderrBytes: 0`, `limitsVerified: true`, `23/23` substantive `(M, L, T, Q)` SI dimensions with zero tautologies + exact superfluid sound speed $c_\varphi$, radial mass $m_\rho$, band boundary $\xi_b$, 5D MIT-bag Clifford/zero-current closure, static portal decoupling, and Cherenkov phonon factor)  
**Pre-Execution Audits Incorporated:** Fresh independent Claude Opus design audit (`REVISE THE DESIGN BEFORE M1`, `_scratch/model_m_prereg/model_m_design_opus_review.md`) and Codex `gpt-6.2-astra` (`xhigh`) design consultation (`REVISE BEFORE M1`).  
**Strict Blindness Rule:** Compute workers (GPT/Codex) and independent reviewers (Claude Opus) MUST NEVER open, read, grep, or diff this file. Section §3 gates are orchestrator-only.

---

## 1. Scientific Charter & Strict Anti-Import Protocol

Model M builds from Square 1 using **one explicit 4+1D cutoff quantum material action** $S_{\rm 5D}^{\rm rev}$ on spacetime $X^M = (ct, x, y, z, w)$ (`(+,-,-,-,-)`). Every ingredient is explicitly tagged as either:
- **`[4+1D SUBSTRATE INPUT]`** — assumed microscopic structure, coupling, symmetry, regulator, or boundary condition, or
- **`[DERIVED FROM S_5D^rev]`** — computed directly by solving the equations and quantum saddle/fluctuation operators of $S_{\rm 5D}^{\rm rev}$.

Experimental and structural benchmarks are tagged **`[TARGET / STRESS-TEST CRITERION]`** only. Targets never confer a passing verdict on their own; if $S_{\rm 5D}^{\rm rev}$ fails a target (e.g., quantum Casimir pressure destroys the bilayer, the ordered $\mathbb{CP}^{N-1}$ band confines or Higgses instead of producing a Coulomb photon, energy shedding or Lorentz speed splitting breaks bounds, or induced Einstein $A \le 0$), the verdict is **`FAIL / OBSTRUCTION`** without patching the action mid-run.

**Immutable boundaries preserved:** Papers 1–5 (`356445e1`, `ba1431e7`, `54b09766`, `b1f8de4b`, `4a771f08`), Combined Paper 6 (`48e02eba3`), Paper 6A (`b296c8260`), Paper 6B (`7676a470b`), and Stages 1A–1E / B1–B3 / A1–A3b remain strictly read-only; `R4` paused at step 10; `R3` strictly blind.

---

## 2. Fixed Microscopic Action $S_{\rm 5D}^{\rm rev}$ & Stage M1 Preparations

### 2.1 Action & Explicit `[4+1D SUBSTRATE INPUT]` Inventory
On flat 4+1D spacetime $X^M = (ct, x, y, z, w)$ with $\eta_{MN} = \operatorname{diag}(+1,-1,-1,-1,-1)$, $\partial_0 = c^{-1}\partial_t$, canonical quantization $\hbar$, common continuum relativistic conversion speed $c$, and charge unit $q_*$ ($[q_*] = Q$):

$$S_{\rm 5D}^{\rm rev} = \int dt\,d^3x\,dw\,\Big[\mathcal{L}_{\rm ext} + \mathcal{L}_N + \mathbf{1}_{\mathcal{B}}\,\mathcal{L}_{\rm ord}\Big],$$

where in the one-wall $4\pi$ topological sector ($\theta \to 0$ as $w \to -\infty$, $\theta \to 4\pi$ as $w \to +\infty$), the **ordered bilayer band** is the moving level-set domain $\mathcal{B} = \{\theta_b < \theta(t,\mathbf{x},w) < 4\pi - \theta_b\}$ ($0 < \theta_b < \pi$), with $\mathbf{1}_{\mathcal{B}}$ denoting the domain support of the ordered-phase field algebra (not a position-dependent electric charge):

1. **Shear-Free 4D Relativistic Superfluid Exterior + Double-Sine–Gordon Bilayer ($\mathcal{L}_{\rm ext}$):**
   $$\mathcal{L}_{\rm ext} = \frac{K_\theta}{2}(\partial_M\theta)(\partial^M\theta) - V_0\!\left[(1-\cos\theta) + \varepsilon\!\left(1-\cos\frac{\theta}{2}\right)\right] + \frac{K_\Phi}{2}\!\left[(\partial_M\rho)(\partial^M\rho) + \rho^2 X\right] - \frac{V_\Phi}{4}(\rho^2 - v^2)^2 + \frac{g}{2} K_\Phi W(\theta)(X - \nu^2),$$
   with $X \equiv (\partial_M\varphi)(\partial^M\varphi)$, $W(\theta) \equiv \sin^2(\theta/4)$, $\ell_0 \equiv \sqrt{K_\theta/V_0}$, $\xi \equiv w/\ell_0$, $\tau \equiv ct/\ell_0$, and finite-density superfluid ground state $\varphi_0 = \nu X^0$ ($\nu > 0$, explicitly selecting a material rest frame!), $\rho_0^2 = \rho_\nu^2 \equiv v^2 + K_\Phi\nu^2/V_\Phi$, zero exterior static shear modulus ($G_s = 0$, no bulk crystal phases $Y^I$), exact low-frequency sound speed $c_\varphi^2/c^2 = (V_\Phi v^2 + K_\Phi\nu^2)/(V_\Phi v^2 + 3K_\Phi\nu^2) \in (1/3, 1)$, and radial amplitude mass $m_\rho^2 = 2V_\Phi v^2/K_\Phi + 6\nu^2$.
2. **Optional Neutral 5D Bulk Dirac Control ($\mathcal{L}_N$):**
   $$\mathcal{L}_N = \hbar c\,\bar{\Psi}_N(i\Gamma^M\partial_M - m_N)\Psi_N$$
   (explicitly neutral, decoupled from $a_M$).
3. **Ordered Bilayer Band Sector ($\mathcal{L}_{\rm ord}$ on $\mathcal{B}$, including its moving faces $\partial\mathcal{B}$):**
   $$\mathcal{L}_{\rm ord} = \hbar c\!\left[(D_M z)^\dagger(D^M z) - s\,(z^\dagger z - N f_5^2) + \bar{\psi}\!\left(i\Gamma^M D_M - \mu_F\ell_0^{-1}\cos\frac{\theta}{2}\right)\psi\right], \qquad D_M = \partial_M - i a_M,$$
   where:
   - $z$ is an $N$-component projective orientation field (`[z] = [f_5] = L^{-3/2}`), $s$ imposes $z^\dagger z = N f_5^2$ (`[s] = L^{-2}`),
   - $a_M$ is an auxiliary $U(1)$ connection with **zero bare Maxwell stiffness** (`[a_M] = L^{-1}`, SI vector potential $A_M^{\rm SI} = \hbar a_M / q_*$),
   - $\psi$ is a local charged 5D Dirac field inside $\mathcal{B}$ (`[\psi] = L^{-2}`, $\Gamma^4 = -i\gamma^5$).
   - **Substrate hypothesis explicitly declared:** Projective orientations $z$, gauge connection $a_M$, and charged $\psi$ live only in the ordered band $\mathcal{B}$ while the exterior disordered superfluid carries neither (deriving this change of microscopic Hilbert space from identical bulk atoms remains open).
4. **Boundary Conditions, Regulator & Matching (`[4+1D SUBSTRATE INPUT]`):**
   - **Moving-face boundary conditions on $\partial\mathcal{B}$:** zero normal covariant flux for $z$ ($n^M D_M z|_{\partial\mathcal{B}} = 0$, Neumann); positive-infinite-exterior-mass MIT-bag condition for $\psi$ ($(1 + i n_M\Gamma^M)\psi|_{\partial\mathcal{B}} = 0$, yielding $f_L(-w_b) = 0$ at left face, $f_R(+w_b) = 0$ at right face, and exact zero normal current $j^4 = \bar{\psi}\Gamma^4\psi = 0$ on both faces); free endpoint gauge transformations yielding natural EM boundary condition $n_M f^{M\mu}|_{\partial\mathcal{B}} = 0$ and no physical massless $a_w$ mode. Level-set faces vary dynamically with $\theta$, retaining quantum face pressure.
   - **UV regulator & matching:** Compact Euclidean nearest-neighbor lattice at spacing $\Lambda^{-1}$ inside $\mathcal{B}$ with Haar link measure $U_{jM}$, covariant difference $z_{j+\hat M} - U_{jM}z_j$, zero bare plaquette stiffness, Wilson Dirac operator ($r_W = 1$, single light species), positive-heavy-mass determinant phase reference ($k_{\rm bare,ext} = 0$), plus continuum large-$N$ Pauli–Villars / proper-time cross-check at matching scale $\Lambda$. Additional face tensions/stiffnesses, bare 5D Pauli terms, and bare 4D curvature/EH terms are set to zero at matching; homogeneous exterior vacuum energy at fixed $(\nu, \rho_\nu)$ is subtracted (remaining positive brane tension $\sigma$ is measured, not silently zeroed).

All **23/23** substantive SI `(M, L, T, Q)` dimensional balances and exact analytic identities are verified in guarded SymPy run `s11c-guard-f045b4228635`.

### 2.2 Fixed Benchmark Parameter Grid (Zero Mid-Run Retuning)
- **Bilayer pressure $\varepsilon$:** $\{10^{-6}, 10^{-4}, 10^{-2}, 0.1, 0.5, 3.5, 3.9\}$ (bilayer regime $0 < \varepsilon < 4$) + smooth single-hump crossover control $\varepsilon = 4.5$ + single-leaflet $2\pi$ kink control.
- **Band edge threshold:** $\theta_b = \pi/2$ primary (with sensitivity check at $\theta_b \in \{\pi/3, 2\pi/3\}$).
- **Quantum loop coupling $g_\theta \equiv \hbar c/(K_\theta\ell_0^3)$:** $\{10^{-6}, 10^{-3}, 10^{-1}\}$.
- **Superfluid exterior parameters:** $K_\Phi/K_\theta = 1$, $V_\Phi/V_0 = 1$, $v = 1$, $\nu\ell_0 \in \{0.5, 1.0\}$ (giving exact $c_\varphi/c = \sqrt{5/7} \approx 0.8452$ and $1/\sqrt{2} \approx 0.7071$), portal $g \in \{0, +0.05, -0.05, +0.2\}$ (strictly $\rho_\nu^2 + g > 0$).
- **Ordered-band $\mathbb{CP}^{N-1}$ parameters:** $N \in \{4, 16, 100\}$, $\Lambda\ell_0 \in \{5, 10\}$, dimensionless stiffness $\hat{f}_5^2 \equiv f_5^2/\Lambda^3$ scanned cleanly across the Higgs ($s_0 = 0$) $\leftrightarrow$ Coulomb ($s_0 > 0$) phase boundary.
- **Two-leaflet Dirac coupling:** generic **non-integer** $\mu_F \in \{0.7, 1.3, 2.3, 3.7\}$ (avoiding integer Pöschl–Teller half-bound degeneracies) + integer threshold control $\mu_F = 1.0$.
- **Separate Failure Control (Old Infinite-$Z$ Dielectric):** $Z(\theta) = \kappa_B\sin^{2p}(\theta/4)$ ($p \in \{1, 2\}$) evaluated at occupied-mode tail ratios $b/(p\kappa) \in \{0.4, 0.5, 0.75, 1.0, 1.5\}$ ($b \equiv \sqrt{\mu_F^2 - \hat{m}^2}$) on growing boxes $L \in \{10, 20, 40\}$, plus nonzero bulk floor $z_\infty > 0$ DGP crossover diagnostic $r_c = Z_4/(2z_\infty)$.

### 2.3 Five Fail-Fast Stop-Order Stage M1 Tasks (`M1.1` $\to$ `M1.5`)

1. **`M1.1` — Wall Equilibrium, Spectral Atlas & Quantum Casimir Pressure Test:**
   - Independent dual-CAS (SymPy + strictly serial zero-message Wolfram) verification of all 23 substantive SI `(M, L, T, Q)` dimensions and exact analytic identities ($c_\varphi$, $m_\rho$, $4\pi$ DSG kink, $\sigma$, $\xi_b$, bag boundary projector & zero normal current, Cherenkov factor, classical $K_H$).
   - High-precision spectral/collocation solve of the $\theta$ bilayer equilibrium and linear fluctuation spectrum across all $\varepsilon$ (including $\varepsilon = 10^{-6}$ resolved cleanly beyond float64 FD error!), $\varepsilon = 3.5, 3.9, 4.5$ crossover controls, and single-leaflet control; verify exact zero mode, breathing mass $\hat{\omega}_b(\varepsilon)$, zero tachyons, and scattering phase shift $\delta_\theta(k)$ (with explicit Levinson half-bound accounting).
   - **Full Quantum Casimir & Face-Pressure Test:** Compute the renormalized slab effective potential $U_{\rm eff}(H)$ combining classical DSG potential + large-$N$ $\mathbb{CP}^{N-1}$ slab vacuum/Casimir energy (Neumann faces) + bag-confined 5D Dirac Casimir energy across $(\varepsilon, g_\theta, N, \hat{f}_5^2, \Lambda\ell_0)$. Measure $H_0, \sigma, \partial_H U_{\rm eff}, \partial_H^2 U_{\rm eff}$ and map **precisely where a finite stable $H_0$ equilibrium survives versus where Casimir pressure destroys the bilayer!**

2. **`M1.2` — Emergent Photon & Coulomb Phase Test on the Ordered Band:**
   - Solve the large-$N$ $\mathbb{CP}^{N-1}$ gap equation $\langle z^\dagger z\rangle_{\rm slab} = N f_5^2$ with Neumann faces at $\pm w_b$, mapping the exact **Coulomb ($s_0 > 0, \langle z\rangle = 0$) vs. Higgs ($s_0 = 0, \langle z\rangle \neq 0$)** phase boundary across $(\hat{f}_5^2, H_0\Lambda)$.
   - In the gapped uncondensed phase ($s_0 > 0$), compute the exact induced transverse polarization $\Pi_{\mu\nu}(q; w, w')$ (from $z$ + $\psi$), verify the **local Ward identity $q^\mu\Pi_{\mu\nu} = 0$**, extract the 3+1D zero-mode photon stiffness $b_4$ (predicting $1/\mu_0^{\rm eff} = c q_*^2 b_4/\hbar$ and $\alpha = 1/(4\pi b_4)$), check positive residue $b_4 > 0$, two transverse polarizations, $1/r$ static probe potential at $r \gg H_0$ (plus short-distance $r \lesssim H_0$ deviations!), absence of a massless $a_w$ mode, and finite-speed causal propagation between opposite faces.
   - Perform an **independent compact-lattice $\mathbb{CP}^{N-1}$ finite-slab test** (zero bare plaquette stiffness, Haar links, Neumann faces, increasing brane volumes) measuring field-strength correlators and static probe potential to test Coulomb vs. confining/Higgs phases at finite $N$ (explicitly disclosing lattice volume and finite-$N$ scope!).

3. **`M1.3` — Charged Two-Leaflet 5D Dirac Fermion on the Finite Band (+ Separate Infinite-$Z$ Failure Control):**
   - Arbitrary-precision (`mpmath`) first-order shooting / transfer-matrix AND independent spectral discretization of the bag-confined two-leaflet Dirac system across generic non-integer $\mu_F \in \{0.7, 1.3, 2.3, 3.7\}$ (+ integer $\mu_F = 1.0$ threshold control + single-leaflet control + $\theta_b \in \{\pi/3, \pi/2, 2\pi/3\}$ moving-face sensitivity).
   - Measure exact tunneling prefactor $C(\mu_F)$ and exponential mass suppression $\hat{m}_0(\varepsilon, \mu_F)$, chiral localization norms of $f_R, f_L$, zero boundary current $j^4|_{\pm w_b} = 0$, universal vector zero-mode charge $q_R = q_L = q_*$ (tree-level $g = 2$ under zero bare Pauli matching), massive even/odd KK photon couplings $(c_{V,n}, c_{A,n})$ + interior Callan–Harvey Chern–Simons axion-inflow weights on $a_w^{(n)}$, and extra light/KK fermion states.
   - **Separate Failure Control:** Independently run the superseded infinite-$Z$ dielectric ($p = 1, 2$) at occupied-mode tail ratios $b/(p\kappa) \in \{0.4, 0.5, 0.75, 1.0, 1.5\}$ across $L \in \{10, 20, 40\}$ + nonzero $z_\infty > 0$ DGP crossover length $r_c = Z_4/(2z_\infty)$.

4. **`M1.4` — Live Nonlinear PDE Brane-to-Bulk Energy Shedding & Supersonic Cherenkov Test:**
   - Live 1+1D $(w, t)$ and 2+1D axisymmetric $(r, w, t)$ symplectic nonlinear coupled $(\theta, \rho, \varphi)$ PDEs + ordered-band photon & charged-packet propagation across $g \in \{0, +0.05, -0.05, +0.2\}$, doubled domains, grid/timestep refinements, and outgoing absorbing boundaries.
   - Drive **brane bending**, **thickness breathing**, a **transverse photon packet**, and a **charged fermion packet** separately; scan parallel momentum $k$ across the bulk superfluid sound cone ($c_\varphi < c$, explicitly measuring **supersonic Cherenkov phonon radiation** from brane-bending waves at $c$!), massive thresholds ($m_{\theta,\rm bulk}, m_\rho$), drive amplitude, and nonlinear harmonics.
   - Integrate distant bulk energy flux $\int c T^{0w}\,dt$ through both far faces; verify exact balance against bound energy loss, work supplied, and the analytic outgoing-mode power formula $\frac{P_\pm}{\mathcal{A}} = \frac{\omega}{8 K_{\rm eff} k_w}|\tilde{J}(\pm k_w)|^2$; report $\Gamma_{\rm leak}/\omega$ and attenuation length by channel.

5. **`M1.5` — Pre-Stage-M4 Viability Gate (Lorentz Speeds, Radion Fifth Force & Induced Einstein Sign $A$):**
   - At the **exact same bare parameters** from `M1.1–M1.4`:
     1. Compute 1-loop photon vs. fermion relative limiting speed shift $|\Delta c / c|$ in the finite-density superfluid rest frame ($\nu > 0, g \neq 0$) against the observational $10^{-15}$ benchmark;
     2. Compute the exact **radion coupling vector** $(\partial_H \ln \hat{m}_0,\ -\partial_H \ln b_4,\ \partial_H \sigma)$, kinetic stiffness $K_H$, static screening length $\lambda_{\rm rad}$, and composition-dependent Yukawa strength $\alpha_{AB}$ against torsion-balance bounds ($\lambda_{\rm rad} < 38.6\,\mu\text{m}$ at gravitational strength);
     3. Compute the exact **sign and value of the wall-excess induced Einstein coefficient $A$** (common external 4D brane metric, zero bare EH/curvature-squared at matching, homogeneous bulk subtraction at fixed $\nu$) across $N \in \{4, 16, 100\}$ and $\Lambda\ell_0 \in \{5, 10\}$ — treating $\Lambda_{\rm comp} \sim 1/H_0$ and $N \sim 100$ strictly as competing hypotheses to measure rather than assume!

---

## 3. Orchestrator-Only Pre-Registered Pass/Fail & Obstruction Gates (`M-G1` — STRICTLY BLIND)

Every claim must pass dual-CAS symbolic verification (SymPy + strictly serial zero-message Wolfram `--tasks-max 64`, `0` `::` lines, `0` `Off[`/`Quiet[`/`Check[`), `0` `assert` statements in `.py` files, guarded zero-swap execution with no wall/CPU/inactivity deadlines (`scripts/s11c_guarded_run.py`, pool `model-m-stage1-m1`), and fresh independent non-author **Claude Opus** audit (`SCOPED CLEAR` or `CLEAR`, `0` blocking).

### Gate `M-G1` (Strict Fail-Fast `[SUBSTRATE: S_5D^rev]` Verdict — Zero Imported Rescues)
1. **Clause `M1.1` (Wall & Casimir Stability):**
   - **PASS** iff a nonempty, explicitly bounded parameter region $(\varepsilon, g_\theta, N, \hat{f}_5^2)$ maintains a stable finite-$H_0$ equilibrium ($\partial_H U_{\rm eff} = 0, \partial_H^2 U_{\rm eff} > 0$, zero tachyons, positive superfluid stiffness, zero loss of hyperbolicity) under fixed matching without re-tuning pressure at every width, AND high-precision spectra recover the DSG limit at $g = 0, g_\theta \to 0$ to $< 10^{-10}$.
   - **FAIL / OBSTRUCTION** if Casimir face pressure destroys the bilayer minimum across all tested parameters, or if any negative kinetic/tachyonic instability appears.
2. **Clause `M1.2` (Emergent Coulomb Photon):**
   - **PASS** iff the uncondensed gapped phase ($s_0 > 0$) yields $b_4 > 0$, local Ward identity closure to $< 10^{-10}$, two gapless transverse polarizations, $1/r$ probe potential at $r \gg H_0$, absence of massless $a_w$, causal face-to-face response, AND the compact lattice test supports a Coulomb regime (or cleanly bounds the critical $N_c / \hat{f}_5^2$ window where Coulomb survives vs. confinement/Higgsing).
   - **FAIL / OBSTRUCTION** if the ordered band confines or Higgses everywhere, fails Ward closure, or requires an explicit bare Maxwell term to propagate light.
3. **Clause `M1.3` (Two-Leaflet Charged Dirac Fermion):**
   - **PASS** iff arbitrary-precision shooting + spectral checks agree to $< 10^{-10}$ on $\hat{m}_0$ across non-integer $\mu_F$, confirming chiral leaflet separation, zero boundary current $j^4|_{\pm w_b} = 0$ to $< 10^{-12}$, universal zero-mode vector charge $q_R = q_L = q_*$ ($g_{\rm tree} = 2$), well-defined KK couplings $(c_{V,n}, c_{A,n})$ + CS inflow weights, AND the separate infinite-$Z$ failure control reproduces Opus/Astra's $b/(p\kappa)$ divergence & $z_\infty$ DGP crossover cleanly.
   - **FAIL / OBSTRUCTION** if boundary conditions spoil chiral localization, break zero normal current, or destroy exponential mass suppression.
4. **Clause `M1.4` (Brane-to-Bulk Energy Shedding):**
   - **PASS** iff live PDE fluxes $\int c T^{0w}\,dt$ match the analytic outgoing-mode formula to $< 2\%$ in the linear regime, close energy conservation to $< 10^{-5}$ across grid/domain refinements, verify $\Gamma_{\rm leak} \to 0$ as $g \to 0$ below intrinsic thresholds, and quantify both breathing phonon shedding and supersonic Cherenkov bending loss cleanly.
   - **FAIL / OBSTRUCTION** if nonzero bulk energy loss persists as $g \to 0$ below all intrinsic thresholds after convergence, or if live PDEs exhibit runaway instabilities.
5. **Clause `M1.5` (Pre-M4 Gravity / Lorentz / Fifth-Force Gate):**
   - **CLASSIFY HONESTLY (PASS TO M4 vs. OBSTRUCTION AT M1.5):** Record the exact measured parameter region (if any) simultaneously satisfying $|\Delta c/c| < 10^{-15}$, radion Yukawa range/strength bounds, and **positive induced Einstein coefficient $A > 0$**. If no tested parameter point satisfies all three simultaneously (e.g., $A \le 0$ at small $N$, or finite-density superfluid violates $|\Delta c/c| < 10^{-15}$ whenever $g \neq 0$), classify **`M1.5 OBSTRUCTION`** explicitly before any Stage M4 complex-pole work is authorized!

---

## 4. Amendment & Sub-Stage Outcome Audit Log

1. **2026-12-06 (Initial Model M Stage M1 pre-registration — revised $S_{\rm 5D}^{\rm rev}$):** Incorporates independent pre-execution reviews from Claude Opus (`REVISE THE DESIGN BEFORE M1`) and Codex `gpt-6.2-astra` `xhigh` (`REVISE BEFORE M1`), plus user confirmation of (1) shear-free 4D superfluid exterior (`G_s = 0`, no bulk $Y^I$) and (2) finite ordered bilayer band $\mathcal{B}$ with emergent $\mathbb{CP}^{N-1}$ photon (zero bare Maxwell stiffness) and local charged 5D Dirac field $\psi$. All `23/23` substantive `(M, L, T, Q)` SI dimensions and analytic identities verified in guarded SymPy run `s11c-guard-f045b4228635`. Locked blindly at `2460a2c7a7fb263bdca9126234f55fc28b8da162`.
2. **2026-12-06 (M1.1 Honest Stop / Obstruction Record — unreviewed early stop, manifest `0d0ae876...`):** Gate `M1.1` verified the classical $4\pi$ DSG bilayer (`0` tachyons, $\omega_b = 0.000707106\,c/\ell_0$ at $\varepsilon=10^{-6}$), superfluid sound ratios (`5/7`, `1/2`), 5D MIT-bag zero normal current, and `23/23` dual-CAS SI dimensions, and stopped cleanly upon exposing two structural defects of the hard indicator cut $\mathbf{1}_{\mathcal{B}}$: (i) discrete layer-registration staircase (`25` vs. `26` layers at $H_{\rm cl}\Lambda = 25.24716$, freezing $\partial_H U_{\rm eff}$); (ii) extensive per-site measure ambiguity $-\hbar c\Lambda^5 H\ln C$ (`0.003125` to `10,000 × V_0`). One centered-face Wolfram check emitted `3 N::meprec` + `1 General::stop` and exited `1` (retained honestly without replay). `M1.2–M1.5` unrun. Preserved permanently in git history as an explicit obstruction milestone; superseded by the uniform everywhere-defined lattice redesign pre-registered separately in `docs/notes/model_m_stage1b_pilot_preregistration_2026-12-06.md`.
