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
- [ ] Run and review right after **Part 2 Stage 2** completes (before handing the locked Part 2 checkpoint to the Paper 2 manuscript session).
- [ ] Reuse and extend with Paper 3's 1PN/tensor variables before starting **Paper 3** computations.
