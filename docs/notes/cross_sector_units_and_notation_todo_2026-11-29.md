# To-Do: Cross-Sector Dimensional Audit, Unit Map, and Symbol Registry

**Working to-do note, 29 November 2026.** Status: **Pre-Paper-2 / Pre-Paper-3 checklist — uncommitted, zero overlap with active Stage 2 runs.** Execute and verify this checklist **before** locking the Paper 2 manuscript (`Charge, Magnetism & Light`) and **before** launching Paper 3 (`Unified 1PN Synthesis`), so no hidden dimensional error, missing factor of `2` (two-face counting), `q_0/(2π)` turn-to-charge factor, or speed-scale mismatch (`c_γ = 0.4843` vs. `1.0`) can leak across sectors.

---

## 1. Overloaded Symbols to Standardize Across Papers 1–3

| Currently overloaded | Distinct physical quantities currently sharing it | Proposed canonical symbols |
|---|---|---|
| `C` | (1) Gravitational target push coefficient `[M/T]`; (2) Angular/bulk curl modulus `K/4` `[E/(L² Θ²)]`; (3) Compactness `GM/(Rc²)` `[1]` | `C_push` (gravity), `C_curl` or `K_ang` (angular/bulk stiffness), `\mathcal{C}` (compactness) |
| `H` | (1) Slab thickness `[L]`; (2) Magnetic field intensity `\mathbf{H} = \dot{\mathbf{W}}` `[Q/(L T)]`; (3) Hamiltonian `[E]`; (4) Old November bulk inertia `8192` | `H_slab` / `H_0` (thickness), `\mathbf{H}_{\rm EM}` (magnetic field), `\mathcal{H}` (Hamiltonian), `I_b` (bulk angular inertia — already fixed in Stage 1) |
| `D` | (1) Mass intake `D_mass = ρ_3 Q_d` `[M/T]`; (2) Electric displacement `\mathbf{D}_{\rm EM}` `[Q/L²]`; (3) Bulk angular Rayleigh damping `D_b` `[I_b ω_0]` | `D_mass`, `\mathbf{D}_{\rm EM}`, `\gamma_b` (or `\eta_b` for bulk damping) |
| `q`, `Q` | (1) Paper 1 volume intake `q_i = D_i/ρ_3` `[L³/T]`; (2) Electric charge `q_e` `[Q]`; (3) Exp 4 4D volume discharge `Q_volume` `[L⁴/T]` | `Q_d` (3D brane volume intake), `Q_4` (4D bulk discharge), `q_e` (electric charge; never bare `q` in cross-sector docs) |
| `b`, `μ` | (1) Angular inertia density `b` in `\mathbf{B} = b \dot{\mathbf{W}}`; (2) Magnetic permeability `\mu` in `\mathbf{B} = \mu \mathbf{H}_{\rm EM}`; (3) Elastic Lamé shear modulus `\mu` | `\mu_{\rm EM}` (magnetic permeability, with explicit turn-to-charge conversion from mechanical `b`), `\mu_{\rm el}` (elastic shear modulus) |
| `c`, `c_s`, `c_γ`, `c_w` | Carrier sound speed, optical mode speed, rim speed, reference `c` | Keep all four distinct everywhere; always distinguish bare core speed `c_{\gamma,0} = \sqrt{C_{\rm curl}/\rho_s}` from bulk-loaded optical speed `c_\gamma` |

---

## 2. Automated Symbolic Dimensional-Audit Script (`[M, L, T, Q, Θ]`)

Before drafting Paper 2, write a small guarded SymPy script (`software/stage1_solver/tools/cross_sector_dimensional_audit.py` with explicit `--input`/`--output`) that assigns exact symbolic base dimensions `(M, L, T, Q, Θ)` (mass, length, substrate time `t`, electric charge, dimensionless angle) to **every** parameter and field across:
1. **Paper 1 (0PN drainage & virial closure):** `ρ_3, Δφ, a, S_len, B_neut, R_g, D_mass, C_push, M, G_eff, c_s, c_w, c_γ, c`.
2. **Paper 2 (Dual EM, `32³` angular lattice, reversible-bulk slab, 4D CV):** `W, D_string, D_EM, E, H_EM, B, ε, μ_EM, q_e, q_0, R_e, λ_e, B_col, K, I_edge, J_corner, a_lat, U_a, θ_ma, ρ_s, ρ_b, C_curl, I_b, γ_b, H_0, ω_0, ρ_4, Q_4, T_z, B_z, χ_o`.
3. **Paper 3 interface (1PN optics, clocks, scalar thinning, tensor mode):** `T_H, K_ord, β_H, α_H, η, δ, I_ord, ω_clock, τ` vs. `t`.

**Required checks in the script (emit raw exponents before any guard):**
- Verify every term inside every Lagrangian/energy density has identical dimensions (`[E/L³]` for 3D brane densities, `[E/L⁴]` for 4D bulk densities, `[E]` for integrated energies).
- Verify every force, momentum, flux, dispersion relation, and dimensionless ratio (`r_BA`, `α_H`, `β_H`, `\mathcal{C}`, `|F_e|/|F_g|`, `D_b/(I_b ω_0)`, `χ_o k / K`) has exact target dimensions.
- Explicitly check all **2-face counting factors** (`2×` energy/torque vs. single-face registration) and **3D-vs-4D density conversions** (`ρ_3 = ρ_4 H_0` when projecting a slab of thickness `H_0`).

---

## 3. Single Cross-Sector Numerical Unit-Conversion Table

Publish one pinned conversion table mapping the four standalone numerical unit boxes used across the repo so any cross-sector comparison is explicit:
- **Box 1 (Paper 1 & Stage 1 Exp 1 continuum):** `ρ_3 = 1, ε = 1, c_s = c_w = c_γ = c = 1, Δφ = 0.02`.
- **Box 2 (`32³` angular lattice, `force_live_band_cleanup` / Stage 1–2):** `a_lat = 1, K = 8, I_edge = 2, J_corner = 1` → bare speed `c_{\gamma,0} = \sqrt{K/[4(I+2J)]} = 1/\sqrt{2} \approx 0.707107`; explicit turn-to-charge map `D_{\rm EM} = (q_0 / 2\pi) F_p / a_{\rm lat}^2` linking lattice `K` to Maxwell `1/\varepsilon` and `I+2J` to `\mu_{\rm EM}`.
- **Box 3 (Reversible-bulk waveguide slab, Stage 1 Exp 3 / Stage 2 Mod 3):** `C_{\rm curl} = 2, \rho_s = \rho_b = 4, I_b = 8192, H_0 = 80` → bare core speed `0.707107`, loaded optical speed `c_\gamma = 0.484346`, resonance `\omega_0 = \sqrt{C_{\rm curl}/I_b} = 1/64 = 0.015625`.
- **Box 4 (Observational / SI-CGS mapping):** Explicit dimensionless groups (`\mathcal{C}`, `|F_e|/|F_g|`, `\beta_H`, `\omega/\omega_0`, `\gamma_b/(I_b \omega_0)`, `v/c_\gamma`) used for astrophysical/lab bounds.

---

## 4. When to Run
- [x] Run and review right after **Part 2 Stage 2** completes — completed (`cross_sector_dimensional_audit.json`, 101 symbolic checks, committed in `3b9e1841` and carried into locked Paper 2 at `ba1431e7`).
- [ ] **Mandatory Pre-Paper-3 Trilogy-Wide Audit (Papers 1 + 2 + 3):** Run an extended guarded symbolic dimensional, unit, and symbol-registry sync check **before drafting Paper 3**, verifying 100% consistency across locked Paper 1 (`356445e1`), locked Paper 2 (`ba1431e7`), and all Paper 3 Stage 1/2 scripts and manuscripts.

---

## 5. Additional Paper 3 Symbol & Dimension Collisions to Lock Before Drafting Paper 3

Identified during Paper 3 Stage 1 (`ba1431e7` uncommitted); must be disambiguated and audited in the Pre-Paper-3 trilogy sync pass:

| Potentially overloaded | Distinct physical quantities across Papers 1–3 | Required canonical disambiguation & dimension check |
|---|---|---|
| `\phi`, `\Delta\phi` | (1) Paper 1 superfluid velocity potential `\phi_{\rm flow}` `[L^2/T]`; (2) Paper 3 scalar gravitational potential `\phi` / `\Phi` `[L^2/T^2]`; (3) Scalar–tensor field `\varphi` `[1]` | Keep `\phi_{\rm flow}` (`[L^2/T]`), gravitational `\phi` or `\Phi` (`[L^2/T^2]`), and Einstein-frame `\varphi` (`[1]`) strictly separate; verify `t_{\rm conv}` `[T]` in `\delta\phi_{\rm flow} = t_{\rm conv}(\delta P/\rho_3)` |
| `h`, `h_{\mu\nu}` | (1) Normalized slab thickness `h = H_{\rm slab}/H_0` `[1]`; (2) Metric perturbation `h_{\mu\nu}` `[1]` | Never use bare `h` near tensor equations; use `h_{\rm slab} = H_{\rm slab}/H_0` vs. `h_{\mu\nu}` |
| `\alpha` | (1) Optical thickness slope `\alpha_H = \partial\ln c_\gamma/\partial\ln H_{\rm slab}`; (2) Fine-structure constant `\alpha_{\rm em}`; (3) Preferred-frame PPN `\alpha_1, \alpha_2` (strong-field `\hat\alpha_1, \hat\alpha_2`); (4) Yukawa strength `\alpha_Y`; (5) Scalar–tensor slope `\alpha_0` | Never use bare `\alpha`; verify each subscript across Papers 2 and 3 |
| `\beta` | (1) PPN nonlinearity `\beta_{\rm PPN}`; (2) Thickness-thinning Taylor coefficients `\beta_1, \beta_2` (and Paper 2's `\beta_H`); (3) Interface-tension gravity ratio `\beta_{\rm tension} = 4\pi G T_H H_0^2/c^4`; (4) Scalar–tensor curvature `\beta_0`; (5) Paper 2 bulk evanescent decay rate `\beta` `[1/L]` | Disambiguate every `\beta_*` explicitly; check Paper 2 `\beta_H` vs. Paper 3 `\beta_1 = 2/\alpha_H` sign/definition |
| `f` | (1) Paper 2 bulk optical energy fraction `f_b`; (2) Unscreened scalar gravity fraction `f_{\rm sc}`; (3) Local screened force fraction `f_{\rm eff}(r/\ell_{\rm drain})`; (4) Paper 2 EM mass-fraction contrast `\Delta f_{\rm EM}` / `\Delta e_{\rm EM}` | Keep `f_b`, `f_{\rm sc}`, `f_{\rm eff}`, and `\Delta f_{\rm EM}` distinct everywhere; reconcile `\Delta f_{\rm EM}` (Paper 2) vs. `\Delta e_{\rm EM}` (Stage 1) |
| `\kappa` | (1) Paper 1/2 scalar velocity-intake factor `\kappa` (`\kappa_{\rm EM}, \kappa_{\rm neut}`); (2) Paper 3 substrate-frame scooping parameter `\kappa_{\rm sub}` | Confirm exact definition at 1PN (`D(v) = D_0[1 + \tfrac{1}{2}\kappa v^2/c^2]`) matches Papers 1, 2, and 3 identically (`\kappa = -1` = Nordström-II) |
| `c_s, c_\gamma, c_w, c_{\rm gw}, c` | Sound/carrier speed, loaded optical speed, throat rim/elastic speed, spin-2 GW speed, reference relativistic `c` | Keep all five distinct until an explicit speed-locking control sets them equal; verify all `1/c^2`, `1/c_s^2`, `1/c_{\rm gw}^5` powers across EIH, Darwin, Shapiro, and quadrupole formulas |
| `T_H, K_{\rm ord}, \lambda_H, \ell_H, \rho_Q, K_Q, K_{\rm div}, I_{ij}, Q_{ij}` | Paper 3 slab free-energy parameters, T1 tensor moduli, mass quadrupole `I_{ij}` vs. nematic tensor `Q_{ij}` vs. Paper 1/2 `Q_d, Q_4` | Add all Paper 3 fields/parameters to the automated `[M, L, T, Q, \Theta]` symbolic dimensional audit script and cross-check every equation across Papers 1, 2, and 3 |
