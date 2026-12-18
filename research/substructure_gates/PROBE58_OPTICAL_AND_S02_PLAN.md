# Probe 58 Plan (`probe58_v6`, Open Seam `S02` Stage 1B) — Preserved Gaussian-RGG Baseline & Separated Geometry-Interchangeable Optics Infrastructure (GCP Executions SUSPENDED)

**Date:** 17 December 2026 (`probe58_v6` preserved Gaussian-RGG baseline + `probe58_optics_engine_v1` separated geometry-interchangeable optics harness)  
**Execution Status (USER DIRECTIVE, 17 Dec 2026):** **NEW GCP OPTICAL EXECUTIONS SUSPENDED AT `\$0` SPEND.** The `probe58_v6` Gaussian-RGG optics suite (`utils/probe_3d_stage3_s02_p58_optical_and_wall_suite.py`, `results/probe58_stage1_manifest.json`) is **preserved intact as a frozen baseline** (note: local Pass A/B and blind `R3` code audit of `probe58_v6` were halted prior to completion when GCP executions were suspended; last audited local-gate checkpoint remains `probe58_v5` at `5a923e5ff`). Because the new **Shared Voronoi Finite-Volume geometry** (`Probe58_research_handoff.md` / `matter/matter.md` Variant B) has demonstrated analytically matched scalar and fermion leading dispersion (`|k|^2`, `< 8e-15` slope-tensor error) and changes **both hopping operators and gauge-link paths**, optics infrastructure is now separated behind an interchangeable geometry backend (`utils/probe58_optics_engine.py`). Production cloud runs remain suspended pending updated microscopic operator definitions and inexpensive local optical comparisons. Full Part B wall sweeps (`3,470` legacy shards) remain **`HOLD_NOT_AUTHORIZED`**. `P57B` remains **DEFERRED** and `E06-2` remains **PARKED**.  
**Baseline:** Immutable upstream continuum reference `V2B_ZeroEps_AsymLocked` pinned at `6d8a2d011` (`Probe 54 v4`), `d459bf9c5` (`Stage C2 v3`), `0791b673b` (`Probe 55 v3`), and `9b6361bc8` (`Probe 56 / M-G3 v4`), plus archived `Probe 57A` (`probe57a_v3`, `88da1c878`, `0/20` promoted, `P57B DEFERRED`).  
**Audit & External Research Trail:** Blind `gpt-6.3-astra` design audits `R1`–`R3`, code audits `R1` (`v4`) and `R2` (`v5`: `5C/5H/3M/1L`, `BLOCKED — FIX BEFORE CLOUD`), plus GPT Pro independent studies `Probe58_design_review.md`, `Probe58_core_test.md`, `Probe58_wall_followup.md`, and `Probe58_research_handoff.md`.

---

## 1. Strategic Objective & Separately Versioned Stage 1 Scopes

Following Blind Codex `R2`, GPT Pro's `Probe58_design_review.md`, `Probe58_core_test.md`, and `Probe58_wall_followup.md`, Probe 58 Stage 1 (`N <= 1458`, deferring larger low-$q$ geometries `N = 1728, 2025, 2304` to conditional Stage 2) cleanly separates **three independently versioned, independently priced cloud manifests** while holding full Part B wall sweeps out of cloud execution:

1. **`heavy_optics_v6` (`4,323` shards/pass, `\$25.00` ceiling):** Frozen Stage 1 heavy-mass optical suite (`m in {1.0, 1.5, 2.25, 3.0}`, `4,197` 13-pt optical shards + `96` Aux + `30` priced `(1, 1/2)` odd-ray audit shards) testing boundary winding (`AP5`, `4-sign`, `8-sign`, `32-twist`, `16-hol`), fifth-axis convergence, polarization convergence, crossed `(q, rho)` scaling, and `Wave8` (`N=1296`), strictly governed by the 6 primary `A4_Wave8 h=1 m=1.50` cells (`3 ops × 2 regs`).
2. **`light_optics_v6` (`988` bundles/pass = `16,796` spin nodes/pass, `\$12.00` ceiling):** Separately preregistered light-mass IR diagnostic (`L1–L5`, `m in {0.25, 0.40, 0.60}`, nested 17-node union for paired steps `h = 0.03` and `0.015`, exact single-pass mass-shift reuse for `Q_50` and scalar) targeting the dense-Gaussian continuum operator separation discovered in `T4b` (where `3A` stays positive at `q = pi/4, m = 0.25` and only crosses negative at low `q`, while `R2` and `Q_50` separate in sign/magnitude). Lead diagnostic `L3` (`Wave8 h=1 m=0.25 K0_fixed 8-sign`) is **strictly exploratory and can never rescue or veto any heavy primary cell**.
3. **`part_b_diag_v6` (`24` shards/pass = `768` corner evals/pass, `\$1.00` ceiling):** Reduced `B2a_Diag32` 32-corner bulk spectrum diagnostic (`2 ops × 4 BoxL12 seeds × {-0.35, 0.0, +0.35}`, `N = 432`) retained strictly as a historical fixed-contact bulk-spectrum control (`no` 5D cover promotion claims).
4. **`deferred_full_part_b` (`3,470` legacy shards — `HOLD_NOT_AUTHORIZED`):** All legacy Part B wall/escape sweeps (`B1a..B3`) are held out of cloud execution until the dedicated local `\$0` Wall Redesign Gate (§5.4) resolves the nonlocal force test, fixed-vs-adaptive contact scaling fork, and actual topological bulk phase boundary $m_{\rm crit}$.

**Epistemic Scope Boundary:** Probe 58 is a Euclidean finite-graph optical convergence and pre-BVP wall-screening suite. It does **not** run `P57B` dynamical compact-$U(1)$ Monte Carlo, solve coupled 5D Einstein–scalar BVPs, establish thermodynamic/continuum convergence beyond its finite design, resolve odd-dimensional fermion determinant phase/anomaly inflow or Lorentzian real-time unitarity, or supply an independent dynamical input for `E06-2` live two-body 0PN free fall.

---

## 2. Frozen Microscopic Actions, Observable-Specific Subtraction Convention, & Exact Interacting Operators

### 2.1 Canonical Geometry, Constants, & Twist Projectors
- Deterministic SHA-256 counter-mode points $\{x_i\}_{i=1}^N \subset \mathbb{T}^5$ (`0` RNG imports/calls), $\mathcal{V} = \prod_{\mu=0}^4 L_\mu$, $\rho_0 \equiv 9/64$, $\ell_0 = 0.65$, $r_W = 0.75$ ($r_W/\ell_0 = 15/13$, $2 r_W/\ell_0 = 30/13$, $4 r_W/\ell_0 = 60/13$), $a_0 = 0.60$.
- Full-precision defining constants pinned live from Probe 54/56/57A JSONs + Probe 57A script SHA-256 (`PROBE57A_SCRIPT_SHA256`) and verified in standalone validation: $\rho_{\rm real} = N/\mathcal{V}$ (`1094/7776 = 0.14068930041152264` on `6^5`), $d_{\max}^2 = 0.015196237709855917$, $d_{\max} = \sqrt{6/(\ell_s/H)_{\rm ref}} = 0.12327302101374785$, twofold threshold $2\ln(2)/d_{\max} = 11.245723920121062$, sector excursion cap `0.08167005363557658`.
- **Exact twist projectors (isolated in merge keys by `projector_kind` so mixed projectors never collide, `R2-C2`):**
  - `4-sign`: $\tau_1, \tau_3 \in \{0,\pi\}, \tau_0=\tau_2=\tau_4=\pi$ → $2\mid w_1, 2\mid w_3$.
  - `8-sign` (for wave plane `(x_0, x_2)`): $\tau_1, \tau_3, \tau_4 \in \{0,\pi\}, \tau_0=\tau_2=\pi$ → $2\mid w_1, 2\mid w_3, 2\mid w_4$; rotates identically with wave plane on `A4_Iso6`.
  - `32-twist`: $\{0, \pi\}^5$ → $w \in (2\mathbb{Z})^5$.
  - `16-hol`: $(\tau_1, \tau_3) \in \{0, \pi/2, \pi, 3\pi/2\}^2, \tau_0=\tau_2=\tau_4=\pi$ → $4\mid w_1, 4\mid w_3$. Multiplicity-preserving closure under $\tau \mapsto -\tau \bmod 2\pi$ is enforced via `collections.Counter`; individual complex-twist shards emit ONLY raw stencil actions (`extracted = null`, `complex_twist_unpaired = true`), and quartics are extracted exclusively inside `extract_optical_from_conjugate_pair(rec_pos, rec_neg)` (carrying multiplicity weight `2` for paired $Z_{\rm kin}$ averaging!).
  - `L5_comp4` & `PER5`: wave-axis boundary controls on `Wave8` (`(0, \tau_1, 0, \tau_3, \pi)` for $\tau_1,\tau_3\in\{0,\pi\}$, plus separate all-periodic `00000` `PER5` whose exact zero mode is guarded).

### 2.2 Complete Interacting Operators & Observable-Specific Subtraction Convention
- **Fixed-range operators:**
  $$W_{ij}(A, g; \tau) = \frac{K_{ij}(g)}{\sqrt{d_i(g) d_j(g)}}\,U_{ij}(A) e^{i\tau\cdot n_{{\rm wrap},ij}}, \qquad L_{\rm sc}(A, g; \tau) = \frac{2}{\ell_0^2}\bigl(I - W(A, g; \tau)\bigr),$$
  $$D_{ij}(A, g; \tau) = \frac{1}{\ell_0^2} W_{ij}(A, g; \tau)\, U_{h1,ij}(g)(\gamma\cdot e_{ij}(g)) U_{h2,ij}(g), \qquad R_1 = \frac{r_W}{\ell_0}(I - W_{\rm sp}), \qquad R_2 = \frac{r_W}{\ell_0}(I - W_{\rm sp})^2,$$
  $$H_{3A} = D + R_1 + \mathsf m, \quad Q_{3A} = H_{3A}^\dagger H_{3A}, \qquad H_{R2} = D + R_2 + \mathsf m, \quad Q_{R2} = H_{R2}^\dagger H_{R2}, \qquad Q_{50} = (D + R_1)^\dagger (D + R_1) + \mathsf m^2 I,$$
  $$B(A, g; \tau) = L_{\rm sc}(A, g; \tau) + x_B I \qquad (x_B = m^2 \text{ across all optical runs}).$$
- **Exact operator identities verified in `T4c`:**
  1. $Q_{3A}(m) - Q_{50}(m) = 2 m R_1$ (exact linear Wilson cross-term; vanishes identically at $m = 0$).
  2. $Q_{50}(m) = Q_{50}(0) + m^2 I$ and $B(m) = L_{\rm sc} + m^2 I$ (exact in-pass multi-mass reuse for `Q_50` and scalar across `m in {0.25, 0.40, 0.60}` in `light_optics_v6`!).
  3. At `PER5` ($\tau = 0$, $A = 0$), constant spinor/scalar vectors $\psi_i \propto \sqrt{d_i}$ lie in the exact kernel of $D, R_1, R_2, L_{\rm sc}$.
- **Inhomogeneous `E2` operators & observable-specific subtraction (`S_norm` frozen strictly at $s=0, A=0, g=\delta$):**
  $$\mathcal{D}(s, A, g; \tau) \equiv \sum_\alpha N_\alpha\left[2\operatorname{Tr}\phi(B_\alpha) - \tfrac{1}{2}\operatorname{Tr}\phi(Q_\alpha)\right], \qquad S_{\rm norm}(\tau) \equiv -\mathcal{D}(0, 0, \delta; \tau),$$
  with $\phi_{\rm log}(x) = \ln x$ and $\phi_{K_0}(x) = -2 K_0(2 a\sqrt{x})$. Optical quartics, $Z_{\rm EM}$, TT stiffness $T(s) = M_F(s)$, and scalar stiffness $K_J(s)$ differentiate raw $\mathcal{D}/\mathcal{V}$ so $S_{\rm norm}$ never cancels optical or gravitational signals.

---

## 3. Module `P58_0`: 11 Symbolic, Continuum, Operator, & Obstruction Proofs (`T1–T8` + `T4b_uniform` + `T4c`)

1. **`T1` — Optical Wave Gauge Field & Bianchi Verification:** Exact $A_1 = f\sin(q x_0)/q$, $A_3 = g\sin(q x_2)/q \implies dF \equiv 0$, moments $(3/8, 3/8, 1/4, 0)$, weights $(8/3, 8/3, 4)$.
2. **`T2` — Audited 13-Point Richardson $O(h^4)$ Stencil & Injections:** Exact 13 nodes (rank `12` simultaneous-even deg-6, `13` independent 4-ray model), exact $u(t) = t^8$ coefficient `-21/4` (`< 1e-11`, step-halving ratio `16.000 ± 1e-6`).
3. **`T3` — Pure-Boson Real-Twist Periodicity Ordering:** Exact $C_\alpha^{00000} \le -|C_\alpha^\tau|$ across all 12 `(channel, twist, reg)` combinations, verified from raw stored boson values in standalone validation.
4. **`T4a` — Local Differential Continuum Benchmark (147-Cell 1D Dawson + 48-Cell `expm` Cross-Check):**
   - Exact worldline 1D Dawson proper-time reduction (`384`-pt log-GL + rational Taylor switch at $\xi = 0.5$) across ALL `7 q × 7 m × 3 reg = 147` cells (`q in {uniform, pi/2, pi/3, pi/4, pi/8, pi/16, pi/32}`, `m in {0.25, 0.40, 0.60, 1.00, 1.50, 2.25, 3.00}`, `{log, K0_fixed, K0_matched}`), verified to `< 1e-10` against exact uniform $r_{\rm eq}(q=0) = -2$ and cross-checked against independent 1D+1D `25×25` `expm` heat-kernel factorization on all `48` overlapping heavy cells (`< 1e-4`).
5. **`T4b_uniform` — Infinite-Density Gauged Gaussian Uniform-Field (`q = 0`) Landau Benchmark:**
   - First-principles Landau-level Laguerre–Gauss Euler–Maclaurin evaluation across `9 masses {0.05, 0.10, 0.25, 0.40, 0.60, 1.00, 1.50, 2.25, 3.00} × 3 regs × {3A, R2, Q_50, bos, local_exact}` (matching exact local continuum to `< 1e-6`), independently cross-checked at `m = 0.25` via direct finite-field Landau sums across all 6 `(op, reg)` pairs (`< 5e-3`), plus bisection of the exact uniform $C_{22}(m) = 0$ roots (establishing why `3A` crosses negative at low $q$ and light $m$ while `R2` and `Q_50` have distinct uniform crossover masses).
6. **`T4b` — Infinite-Density Gauged Gaussian Peierls Finite-$q$ Benchmark (108 Heavy + 162 Extended Light/Low-$q$ Cells + Independent Single-Axis Refinement, `R2-M1`):**
   - Pointwise Dalekii–Krein PT vs direct matrix `eigh` FD across all 6 `(op, reg)` pairs at heavy (`m=1.50, pi/2`), light (`m=0.25/0.40/0.60, pi/4`), AND low-$q$ (`m=0.25, pi/32` off-resonant & specular-resonant $p_0 = q/2$).
   - Independent single-axis refinement checks (varying each of the 5 quadrature axes one at a time on both heavy `pi/4, m=1.0` and light `pi/4, m=0.25`), plus explicit `n_z = 64` and `n_z = 80` link quadrature verification.
   - `108` heavy cells (`{pi/2, pi/3, pi/4} × {1.00, 1.50, 2.25, 3.00} × 3 regs × 3 ops`, `< 1e-3`, with explicit `boson_only` and `fermion_only` separation) AND `162` extended light/low-$q$ cells (`{pi/2, pi/3, pi/4, pi/8, pi/16, pi/32} × {0.25, 0.40, 0.60} × 3 regs × 3 ops`, rebalanced 2-panel `asinh`+UV grid resolving $O(1/q^4)$ pure-gauge cancellation cleanly down to `q = pi/32`, `< 5e-3` on both `abs_diff_r` and `scaled_rel_err`, confirming `lowq_3a_m0p25_crossover_confirmed`).
7. **`T4c` — Seam-Invariant Covariant $Z_{\rm kin}$, Operator/Zero-Mode/Mass-Shift, & Odd-Ray `(1, 1/2)` Identities (GPT Pro §2–§3):**
   - Verifies exact gauge/seam-jump invariance (`< 1e-12`) of the symmetrized site-unitary covariant kinetic estimator $Z_{\rm kin}^{\rm cov,sym}(q)$ (replacing raw seam-dependent $e^{i q x_0}$!), exact $Q_{3A} - Q_{50} = 2 m R_1$ (`< 1e-12`), exact `PER5` zero-mode $\sqrt{d_i}$ kernel (`< 1e-12`), exact `Q_50` in-pass mass-shift agreement (`< 1e-12`), and exact blind `(g_31, g_13)` separation via the `(1, 1/2)` ray (`< 1e-12`).
8. **`T5` — Separate Certified Non-Overlapping Mass-Cell Enclosures (`log` & `SmoothK0`) & Fermion Geodesic Inequality (`R2-H4`).**
9. **`T6` — Topology Bounds, Both-Sign Numerical Range, & Exact 5D Twist-Cover Leaf Lower Bound (`R2-C5` & GPT Pro §4):**
   - Adds the negative-Hermitian-part analytic bound $\sigma_{\min}(H) \ge -m - 2^j c_W$ alongside $\operatorname{Re}(H) \ge m$, and computes the analytic 5D leaf lower bound $(5\pi (\prod L_{{\rm tw},\mu})^{1/5} / U_{\rm single})^5$ proving immediately that `BoxL8` `B2a` requires `>= 2,006` leaves (`29,098` col) for `3A` and `>= 1,300` (`4,868` col) for `R2` vs cap `64` (`UNCERTIFIED_TWIST_COVER_CAP_ANALYTICALLY_INADEQUATE`).
10. **`T7` — `Escape 2B` Null, Fixed `E0a` (`x_B = m^2`), `E1a` Zero Slope + Concavity, `E2` Hessian, Negative-$K_J$ Counterexample, & Complete Part B Obstruction Diagnostics (`R2-H1` + `Probe58_core_test.md`):**
    - Fixes `E0a` paired-affine map (`x_B(s) = m(s)^2` identically!).
    - Reproduces 6/6 negative held-out slopes on frozen `p58_cal` + `p58_boxl8` for charged & `E1b` neutral (`log` and `K0`), exact quasiconvex 32-subinterval `log` `E1a` concavity ($A'' < 0$), and itinerary hull excursions.
    - Integrates all three `Probe58_core_test.md` core diagnostics directly from first principles: (i) `6×3` and `6×6` core stationarity sensitivity-matrix rank test (`rank = 3` and `rank = 6` across `p58_boxl8`, vs repeated-sector null control `< 1e-16`), (ii) $\mathbb{Z}_2$-exchange two-scalar doublet ($K_J(2\pi/8) > 0$ verified vs FD + same-sign broken-symmetry control), and (iii) `log` $m \ge 0$ algebraic contact-window conflict (`c_core > c_ext_ub` pooled and on 6/6 graphs).
11. **`T8` — Joint-Contact Equation & Multi-Geometry Subtracted TT Observable Ceiling** (recomputed directly from stored `M_F` / `MF_raw` values in standalone validation).

---

## 4. Part A (`P58A`): Heavy Primary Decision Rule & Separate Light-Optics Lead Diagnostic

### 4.1 Corrected Covariant Estimators & Odd-Ray Audit
- **Volume-normalized EM stiffness:** $Z_{\rm EM} \equiv \frac{4}{\mathcal{V}}[f^2]\mathcal{D}(s_{\rm opt}, A(f,0), \delta; \tau)$ (separated into boson, fermion, and Pauli difference $Z_{\rm EM}(3A) - Z_{\rm EM}(Q_{50})$).
- **Seam-invariant covariant kinetic slope (`R2-H2` / GPT Pro §3):** Using diagonal site unitary $U_q = \mathrm{diag}(e^{i q x_{j,0}})$ and exact Hermitian symmetrization:
  $$Z_{\rm kin}^{\rm cov,sym}(q) \equiv \frac{1}{2}\left[Z_{\rm kin}^{\rm cov}(+q) + Z_{\rm kin}^{\rm cov}(-q)\right], \qquad Z_{\rm kin}^{\rm cov}(q) = \frac{1}{4 q^2}\left(\frac{1}{N}\sum_{\alpha=1}^4 \langle \psi_0^{(\alpha)} | U_q^\dagger Q U_q - Q | \psi_0^{(\alpha)}\rangle\right),$$
  invariant under periodic torus seam shifts (`< 1e-12` in `T4c`) and weighted by multiplicity `2` for conjugate complex twist pairs.
- **Priced `(1, 1/2)` Odd-Ray Audit (`30` shards in `heavy_optics_v6`):** Evaluates the 5-node `(1, 1/2)` ray on `A1_Pol4`, `A1_Pol6`, and `A4_Wave8` to separate the previously blind odd-quartic component $g_{31} - g_{13}$ (`resolve_both_odd_quartics`).

### 4.2 Heavy Primary Decision Rule (`heavy_optics_v6` — 6 Primary Cells, `R2-C2` Hardened)
- **Preparation-local denominator gates `G_denom(P)`:** $|\bar Y_P| > t_{\nu_P, 1-\alpha/2}\mathrm{SE}_{Y,P}$ AND $|\bar Y_P| > 5\,\mathrm{SE}_{Y,P}$.
- **Real `G_A0`, `G_A1_full`, `G_A2_full` computed from merged cells** (plus `unpaired_ratio_diff_ci` for independent-seed comparisons).
- **Primary Classification (strictly restricted to the `6` cells `3 ops × {log, K0_fixed}` on `A4_Wave8 h=1 m=1.50` `8-sign`, Bonferroni-simultaneous `99.17%` Fieller CIs):**
  1. If any of `G_A0`, `G_A1_full`, `G_A2_full`, `G_denom(Wave8)` fails, OR `r` Fieller CI is unbounded, OR signed `g_odd / g_avg` (using **true** `g_avg`, NOT `C_avg`!) `99.17%` Fieller CI exits `[-0.10, +0.10]`, OR pure-channel imbalance `(C_40 - C_04)/(C_40 + C_04)` `99.17%` Fieller CI exits `[-0.10, +0.10]` → **`UNRESOLVED_FINITE_DESIGN`**.
  2. Else if `r` `99.17%` CI $\subset [-2.25, -1.75]$ → **`SINGLE_CONE_CONSISTENT_FINITE_DESIGN`**.
  3. Else if `r` `99.17%` CI lies `< -0.25` → **`OPPOSITE_SIGN_ESCAPED_SIMPLE_AREA_FINITE_DESIGN`**.
  4. Else if `r` `99.17%` CIs lie `> +0.50` across ALL THREE of `A4_Wave8 h=1`, `A3_Dens_W6` (passing `G_denom`), and `A2_Mass_729 m=3.0` (passing `G_denom`) → **`STUCK_POSITIVE_MIXED_FINITE_DESIGN`**.
  5. Else → **`UNRESOLVED_INTERMEDIATE_REGIME`**.

### 4.3 Separate Light-Optics Lead Diagnostic (`light_optics_v6` — L1–L5, Exploratory Only)
- **5-Group Matrix (`988` bundles = `16,796` spin nodes/pass, paired steps `0.03` & `0.015` = 17 union nodes/bundle):**
  - `L1_Pol6` (`512` bundles, `N=324`, Phase 1A): `4 seeds × (8-sign × 3 masses + 24 non-8 twists × m=0.25)`.
  - `L2_Wave6` (`224` bundles, `N=729`, Phase 1A): `4 seeds × 8-sign × 3 masses`.
  - `L3_Wave8_h1` (`96` bundles, `N=1296`, Phase 1B): **Lead target**, `4 seeds × 8-sign` (`3A/R2` at `m=0.25`, `Q_50`/scalar shifted across `{0.25, 0.40, 0.60}`).
  - `L4_Wave8_h2` (`96` bundles, `N=1296`, Phase 1B): Matched-graph `h=2` (`q=pi/2`) wavelength control.
  - `L5_Wave8_h1_comp` (`60` bundles, `N=1296`, Phase 1B): Wave-axis boundary control (`L5_comp4` + `PER5`).
- **Lead Decision Rule (`evaluate_light_lead_diagnostic` on `L3` `m=0.25, K0_fixed, 8-sign`):** Simultaneous two-sided `1 - 0.05/11` Student-$t$ CIs (9 coefficient means + 2 paired diffs `C_22(3A)-C_22(Q_50)` and `C_22(3A)-C_22(R2)`) widened by per-graph step-error envelopes, scalar-channel identity (`< 1e-12`), exact two-sided sign-test $p$-values, LOO sensitivity, and separate **`LIGHT_PATTERN_BOUNDARY_DEPENDENT`** verdict if nested `tau4=0/pi` or `L5_comp4` flips the `(-, +, +)` sign pattern. Never rescues or vetoes any heavy primary cell.

---

## 5. Part B (`P58B`): Historical Replay, Reduced Diagnostic Control, & Explicit Wall Redesign Gate (`HOLD_NOT_AUTHORIZED`)

1. **Exact Probe 57A Replay (`run_probe57a_exact_replay`):** Replays `Box1` 6-seed 11-pt optical triples (`< 1e-10`), `CAL_SPEC` `by_cal` (`< 1e-10`), `E0b_C2c_LegacyReplay` `Box3` 17-pt scan (`< 1e-10`), honestly labeled `sampled_17pt_grid_positive_mass_eq4_deficit_pct` (`8.14%` `log`, `>= 23.8%` `K0`), and pooled 4-seed `log` geodesic bound (`d >= 0.5062, R >= 16.86`, explicitly flagged `archived_T_c_used_not_recomputed: True`).
2. **Reduced Cloud Control (`part_b_diag_v6`, `24` shards):** Runs ONLY `B2a_Diag32` (`2 ops × 4 BoxL12 seeds × {-0.35, 0.0, +0.35} × 32 corners = 768 evals/pass`, `\$0.07` illustrative) as a fixed-contact bulk-spectrum control.
3. **Hardened Part C Predicate $\mathcal{A}$ (`evaluate_joint_contact_predicate`, `R2-C5` / `R2-H4` / `R2-M3`):**
   - Zero-exception on arbitrary malformed/non-dict inputs; strict `cand_key` binding; exact pairwise interior-disjoint 5D twist covers with Lipschitz/numerical-range reconstruction; **separate half-domain convex-buffer global-well proofs** (`global_well_neg`, `global_well_pos`) supporting genuine unequal-depth asymmetric wells ($J_- \neq J_+, c_{\star,-} \neq c_{\star,+}$) while rejecting deeper competing wells; strict non-overlapping 1D metric covers; `ir_p_value in (0.05, 1.0]`; `U_a, U_b <= U_sup`; exact origin stationarity + global-well proofs + `b_cal` binding to `calibration_replicates` on `full_ensemble` AND every jackknife replicate; mandatory `nonzero_central_slope` refusal; and `bound_kind == "continuous_enclosure"` + itinerary-bounded `s_witness` on exclusion cells (NEVER emitting `INFEASIBILITY_CERTIFIED` from sampled grid scans).
4. **Part B Redesign Gate (Why `legacy_full_part_b` = `3,470` Shards Remains `HOLD_NOT_AUTHORIZED`):**
   Before ANY cloud spend on curved-wall or Part B escape sweeps is ever authorized, a separate local `\$0` Wall Redesign probe (`Probe 58W`) must resolve **all five upstream obstructions** established by `Probe58_design_review.md`, `Probe58_core_test.md`, and `Probe58_wall_followup.md`:
   1. **Core stationarity & contact/Weyl squeeze:** `6×3` and `6×6` core sensitivity matrices have full numerical rank (`3` and `6`), ruling out first-derivative retuning; the $\mathbb{Z}_2$-exchange doublet restores $L_i'(0) = 0$ with $K_J > 0$, but at $\mu = 0.35$ hits both a `log` $m \ge 0$ contact-window conflict (`0.3299 > 0.3043`) and a pure-Weyl geodesic floor (`R >= 22.68` `log`, `59.50` `K0`).
   2. **Breakdown of the local derivative wall PDE & Nonlocal Force Test:** Shallow quartic-fermion walls ($\mu = 0.025$) have $H_{\rm grad} \approx 0.24$–$0.32 < \ell = 0.65$; the local gradient PDE overprices flat-graph wall energy by `+229%` to `+415%` (and misses width-doubling scaling `-3.3%/-12.4%` vs `-50%`), whereas a 40-harmonic nonlocal homogeneous kernel predicts fresh-graph energy to `-0.23%` to `-2.79%`. A dedicated **nonlocal force test** (variation vs direct centered differences on asymmetric, broad, and two-interface profiles in longer boxes) is required before any self-consistent wall fit.
   3. **Fixed-contact vs. response-adjusted contact scaling fork:** Fixed bare contact fails `0/8` delete-one rows and drifts `8–14×` in depth on fresh graphs; 2nd-order homogeneous shift $C_g(\mu)$ cuts RMS drift by `996–8,353×` (`24/24` fresh graphs retain wells). Volume/density self-averaging must distinguish numerical control-variate variance reduction from physical local grain feedback.
   4. **Actual topological phase boundary & matter mechanism:** Exact integer arithmetic across 36 flat fixed-link `3A` graphs proves $\sigma_{\min}(H_{\{m_i\}}) \ge 0.003154$ for all $m_i \ge -0.025$ and all reciprocal $U(1)$ edge phases simultaneously, contracting smoothly to $+I$ (no protected topological transition for shallow sign flips!). Direct localization/chirality/twist tests across $m < m_{\rm crit}$, `R2`, and variable-$\ell$ are required.
   5. **5D cover & anchor-hull alignment:** Any future Part B design must align its mass/boson itinerary inside its checked IR anchor hull and use an analytically certified gap strategy (not a 64-leaf 5D Lipschitz cap where $\ge 2,006 / 1,300$ leaves are required).

---

## 6. Exact Programmatic Stage 1 Manifests, Hard Guardrails, & Closed-Schema Validator (`V1–V16`)

Every count, hash, worker cap, path-specific RSS ceiling, and batch wall-hour is generated programmatically by `enumerate_stage1_shard_specs()` and `build_stage1_manifest()` (`results/probe58_stage1_manifest.json`):

| Manifest Scope | Version | `manifest_sha256` (prefix) | 1-Pass Shards | 2-Pass Batch-h | Illustrative USD (`\$2.10/hr`) | Ceiling | Launch Status |
|---|---|---|---:|---:|---:|---:|---|
| `heavy_optics` | `heavy_optics_v6` | `c6a52a45e16e16da` | `4,323` (`4,197` opt + `96` Aux + `30` odd) | `9.6909` | `\$20.91` conc / `\$21.54` ser cal | `\$25.00` | **SUSPENDED (Baseline preserved)** |
| `light_optics` | `light_optics_v6` | `935cce4c2bee13f9` | `988` bundles (`16,796` spin nodes) | `4.4317` | `\$9.31` (`L1–L5`) / `\$7.25` (`L1–L4`) | `\$12.00` | **SUSPENDED (Baseline preserved)** |
| `part_b_diag` | `part_b_diag_v6` | `6f60293cd7723209` | `24` (`768` corner evals) | `0.0341` | `\$0.07` | `\$1.00` | **SUSPENDED (Control only)** |
| **Combined Active (`all_active`)** | `probe58_v6` | `e552df6033cee928` | **`5,335`** (`1A: 3,271`, `1B: 2,064`) | **`14.1567`** | **`\$31.05` Optics / `\$31.12` All** (ser cal + `\$0.20` inc.) | **`\$50.00`** | **SUSPENDED (`\$0` spent)** |
| `legacy_full_part_b` | deferred | — | `3,470` | — | — | `\$0` | **`HOLD_NOT_AUTHORIZED`** |

- **Path-Specific Memory Models & Hard Admission (`R2-H2`):**
  - Optical 2-live-matrix path: `0.50 + 1.25 * N^2 / 2^20 GiB` (Phase 1A peak `54.41 GiB`, Phase 1B peak `84.96 GiB` at `wcap=28, N=1458` inside `112 GiB` RAM).
  - Non-optical paths: `tt` (`0.50 + 1.75 * N^2 / 2^20 GiB`, memory-reduced `D_sp` freeing intermediates), `wall`/`bulk` (`0.50 + 1.50 * N^2 / 2^20 GiB`).
  - `run_phase_memory_aware` raises hard **`MemoryError`** when `floor(max_rss_gib / worker_rss) < 1` (no `max(1, ...)` bypass!), verifies per-shard authenticity (`schema_version`, `script_sha256`, `spec_sha256`) on resumed checkpoints, and enforces the hard **Phase 1B `PermissionError` receipt interlock** (`--phase1a-gate-receipt` AND `--cloud-rss-cal-receipt` matching current `script_sha256`, `R2-H3`). Default `--workers` resolves to `48` for `phase1a`/`phase1b` and `8` for `local_gate`/`merge`.
- **Isolated 14-Probe Linux `VmHWM` Calibration (`R2-H2` / `R2-H5`):** 9 optical 13-pt (`N in {144, 324, 576} × 3 ops`) + 1 light 17-pt `Q_50` (`N=324`) + 2 `tt_shear_r2` (`N=288, 432`) + 1 `periodic_wall` (`N=288`) + 1 `bulk_twist_r2` (`N=288`), all cryptographically bound into **`telemetry_sha256`** and **`envelope_digest`**.
- **Separate Production vs. Fixture Merge Contracts & Closed-Nested Validator (`R2-C1` / `R2-C4` / `R2-H5`):**
  - `mode="merged_production"` enforces full canonical manifest bijection (`heavy_optics`/`light_optics`/`part_b_diag`/`all_active`), per-shard authenticity, and distinct-directory Pass 2 bit-exact canonical hashes; `mode="merged_fixture"` is explicitly separated.
  - Standalone `--validate-only` verifies `payload_sha256`, `telemetry_sha256`, and `envelope_digest`, rejects any non-scalar `runtime_s` anywhere in the document, reconstructs all 11 `P58_0` proofs, replay triples + geodesic bound, smoke invariants, 14 non-duplicate RSS probes, 12-kind E2E fixture, merged primary classifications, and admissibility certificates strictly from numeric primitives, and is hardened by **16 regression suites (`V1–V16`)**.
- **No autonomous wall-clock deadline (`AGENTS.md` compliant):** Completion-triggered `sudo poweroff`, durable per-shard disk checkpoints, single-instance lock ledger, and cumulative spend verification before launch.

---

## 7. Separated Geometry-Interchangeable Optics Infrastructure & Shared Voronoi Finite-Volume Transition (`probe58_optics_engine_v1`)

Following GPT Pro's `Probe58_research_handoff.md` (17 Dec 2026), **new GCP optical executions are suspended** while the microscopic geometry transitions from minimum-image Gaussian RGG links to a **Shared Voronoi Finite-Volume (FVM) geometry** (Variant B, `matter/matter.md` §4) that fixes the Gaussian derivative row imbalance ($\sum_j K_{ij} x_{ij} \neq 0$) locally and achieves **analytically matched scalar and fermion leading $|k|^2$ dispersion** without tensor fitting:

$$\sum_j a_{ij} n_{ij} = 0, \qquad \sum_{\langle i,j\rangle} a_{ij} n_{ij} x_{ij}^T = \mathcal{V} I, \qquad v_i = \frac{1}{10}\sum_j a_{ij} r_{ij},$$
$$(Bu)_i = \frac{1}{\sqrt{v_i}}\sum_j \frac{a_{ij}}{r_{ij}}\!\left(\frac{u_i}{\sqrt{v_i}} - U_{ij}\frac{u_j}{\sqrt{v_j}}\right), \qquad (Du)_i = \frac{1}{2\sqrt{v_i}}\sum_j (\Gamma\cdot G_{ij}) U_{ij}\frac{u_j}{\sqrt{v_j}}, \qquad H = m I + D + \tfrac{1}{2} r_W \ell B \otimes I_4,$$
where $x_{ij}$ is the actual periodic covering-space displacement (retaining non-minimum-image and multi-image faces).

### 7.1 Separated Optics Engine (`utils/probe58_optics_engine.py`, `probe58_optics_engine_v2`)
- **Geometry-independent harness (no statistical/production classification decisions in this module):** Wave-plane Bianchi phases (`F01_F23`, `F01_F21`, `F01_F24`, `F41_F23`), exact analytical cover-space straight-line Peierls integrals (`straight_cover_edge_unit_phases`, valid on non-minimum-image faces, plus pluggable `gauge_path_fn`), 13-pt Richardson $O(h^4)$ extractor, 17-pt nested light-mass bundle evaluator (with two-decimal mass-key collision guard), blind `(1, 1/2)` odd-ray audit (suppressing unpaired complex twists), conjugate-before-rounding twist-closure verification (`16-hol` passing), deterministic numeric `graph_digest` + verified conjugate-pair extractors for 13-pt, 17-pt light, and odd-ray records (rejecting duplicate positive-twist records), and cell-weight-generalized wrap-gauge `compute_zkin_cov_sym`.
- **Interchangeable backends (`OpticalGeometryBackend`):**
  1. **`GaussianRGGOpticalBackend`** (preserved `probe58_v6` baseline): verified in guarded `--self-test` (`s11c-guard-b5e9e3915a28`, `exitCode=0`, `0` stderr, `0` swap) to match `probe_3d_stage3_s02_p58_optical_and_wall_suite.py` with **`0.0`** absolute difference on heavy 13-pt (`3A, R2, Q_50` × `log, K0_fixed, K0_matched` + `Z_kin_cov_sym`), **`0.0`** on light 17-pt `Q_50` single-pass mass shift (`0.25, 0.40, 0.60`), and `3.344e-13` on `(1, 1/2)` odd-ray audit, plus closed-lift 3-hop uniform-flux triangle control (`gaussian_3hop_closed_lift_uniform_flux`, zero cubic allocation).
  2. **`VoronoiFVMOpticalBackend`** (geometry-ready adapter): implements periodic 5D cover-space Voronoi tessellation + full endpoint-lift/wrap/normal/divergence/moment/volume audit (rejecting mismatched face caches) + zero-field matched $|k|^2$ dispersion check (`N=64`, `2,885` faces [`1,346` non-minimum]: `vol_err = 0.0`, `flux_res = 3.225e-14`, `ferm/scal_tensor_err = 3.109e-15`, `const_B/H <= 7.177e-16`, `scalar/k^2 = 0.999996`, `fermion/k^2 = 0.999955..1.000010`), consistent wrap-gauge boundary twists `-(n_wrap @ tau)` matching `compute_zkin_cov_sym` (`max_spec_err = 1.155e-14`, `max_zkin_err = 2.387e-15` under `+2pi` shifts, periodic lifts, and site unitaries on AP5 and complex twists), explicit provisional local diagnostic dispatch (`voronoi_fvm_provisional`/`V3A`, `VR2`, `VQ50` with exact `m^2` shift, rejecting unknown labels), and default **`allow_provisional_ops=False` production guard** raising `NotImplementedError` until finalized microscopic Voronoi operators and gauge-link paths are approved.

### 7.2 Recorded Findings from `Probe58_research_handoff.md` & 18 Dec 2026 GPT Pro Optical Engine Review (Awaiting Next Iteration)
- **GPT Pro Optical Engine Review (18 Dec 2026, `4 × Pol4 N=144` Voronoi graphs, `q = pi/2, m = 0.25, K0_fixed`, separate `F01_F23` & shared `F01_F21` polarizations, `10^6 C_22`):**
  - Continuum finite-box control: AP5 sep `+320.76`, AP5 shared `+119.40`, 8-sign sep `+254.99`, 8-sign shared `-107.28`.
  - Provisional Voronoi operators: `V3A` (`+176.67, -370.29, -39.03, -299.27`), `VR2` (`+68.38, -1137.56, +126.11, -439.56`), `VQ50` (`+246.27, -548.06, +38.75, -413.55`); all 12 graph-by-operator AP5 shared signs disagree with the continuum control, driven primarily by the spinor sector (8-sign sep spinor `-31.19` vs `+312.71`; AP5 shared spinor `-958.01` vs `-275.21`).
  - **Nonnegative reweighting exclusion:** Across all 4 tested components (`common scalar`, `V3A`, `VR2`, `VQ50` spinors), every nonnegative constant linear combination obeys `y / x = (-C_shared) / C_sep >= 2.9459` (leave-one-out `2.752–3.151`) vs continuum target `0.4207`, and the 4-component minimax LP error is **`88.7501%`** (`87.05%–89.50%` LOO, `88.7507%` half-step) — ruling out constant positive reweighting of the tested scalar/spinor responses on these coarse graphs.
  - **Finite-mass dispersion note:** For mass inside `H`, $H^\dagger H - m^2 I = A^\dagger A + 2 m W$ shifts the small-momentum lowest-quartet slope from `1` at $m=0$ to `1.1317` (`m=0.25`) / `1.7563` (`m=1.50`) for `V3A` and `1.0099` / `1.0245` for `VR2` (vs `1` by construction for `VQ50`, which loses mass sign).
  - **All 5 engineering defects identified in the review are now repaired in `probe58_optics_engine_v2`** (no production or GCP runs launched; awaiting confirmed local resolution/wavelength refinement design).
- **Nonlocal forces:** Frozen 6-graph wavelength response predicts fresh-graph projected forces to `1.72%–4.85%` (`L4=8`) and `5.91%–10.11%` (`L4=12`) vs `31%–849%` local gradient error (graph-specific pair response `2.29%–5.36%`), with a conservative subtracted-Hessian solver shortcut ($P = J - \mathrm{diag}(J\mathbf{1})$) converging in 1–2 Newton corrections across 16 tests; equilibrium width-derivative sign on thin `log` L8 remains unresolved (`+3.90e-8` vs `-1.24e-8 ± 1.50e-8`).
- **Flat smooth-wall obstruction:** On 24 graphs (and across 4 hopping operators including Voronoi FVM), the local force in `.095 <= |u_i| <= .115` always points back toward zero under flat AP5 translation averaging — preventing continuous smooth flat walls without an added kinetic term or curvature while allowing sharp discrete interfaces.
- **Stationary Voronoi discrete interface & polarized quartet (`mu = 0.35`, periodic, `log`):** Free $N$-site relaxation under frozen site response $c_i$ yields strictly stationary discrete interfaces (`min Hessian eig = 0.2412 / 0.2056 / 0.2146`, `max|d(NE)| <= 5.6e-12`) with a low polarized quartet (`0.08135–0.08142` vs 5th level `0.36043` on `N=576`, replicated on fresh `N=576` at `0.07946–0.07959` vs `0.37999`; orientation-adjusted chirality `0.922` / `0.919`, face enrichment `1.615×` / `1.628×`, `39.62%` probability inside `24.54%` volume window). Open questions before any cloud spend: (i) finalized microscopic Voronoi optical operators & gauge-link paths + inexpensive local optical comparison vs Gaussian RGG baseline, (ii) transverse-size vs interface-separation localization scaling, (iii) domain formation vs seeded metastability, (iv) physical local contact regulation, and (v) noncompact AdS continuum resonance lifetime (no exact positive-mass square-integrable bound mode under the supplied equal-sign-exterior Dirac equations).

