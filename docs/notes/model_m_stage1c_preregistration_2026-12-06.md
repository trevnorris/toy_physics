# Model M — Stage M1c Pre-Registration: $R > H$ 3+1D $1/R$ Coulomb Test, Shifted-Mass Renormalized Two-Leaflet Chiral Fermion Survival & Subcritical-Bulk Flavor Map

**Date:** 6 December 2026  
**Immutable Baseline:** `M1B_HEAD = c9f4b7bd7536bfeb937757f7ed6fc9746194d844` (branch `ledger-v3-rebuild`)  
**Guarded SymPy Verification:** `s11c-guard-f42550904175` (`_scratch/model_m_prereg/verify_m1c_prereg.py`, `exitCode: 0`, `stderrBytes: 0`, `limitsVerified: true`; verified exact plaquette invariance under uniform holonomy twist, exact 5D Wilson mean-field tadpole shift $m_c^{\rm mf} = -5 r_W(1-u_0)$, exact discrete Poisson residuals $\le 7.8\times 10^{-16}$ for periodic $G_{3D}^{(L)}$ on $L = 12, 16$, and `18.7%`/`21.5%` relative separation between periodic 3D Coulomb $G_{3D}^{(L)}$ and 4D bulk Coulomb $G_{4D}^{(L,L_w)}$)  
**Strict Blindness Rule:** Compute workers (GPT/Codex) and independent reviewers (Claude Opus) MUST NEVER open, read, grep, or diff this file. Section §3 gates are orchestrator-only.

---

## 1. Scientific Purpose & Lessons Directly Addressed From Stage M1b

Stage M1b Pilot (`c9f4b7bd7`, Round 2 **`SCOPED CLEAR`**) resolved the isotropic 5D compact-$U(1)$ transition ($\beta_c \approx 0.747$, range `0.7455–0.7478`), demonstrated clean exterior confinement ($a^2\sigma = 1.50 \pm 0.02$) vs. a `30×` lower core (`aV(5) = 0.1534`), and confirmed smooth width forces without a discrete integer staircase — **but left the two decisive physical questions unresolved:**
1. **Why 3+1D $1/R$ Coulomb was unresolved:** On $H/a = 6$, max separation was only $R/a = 5 < H/a$, and fitting continuum $-A/R$ on a periodic torus omits periodic-image effects.
2. **Why M1b.3 was non-diagnostic of chiral fermion survival:** The interacting additive Wilson mass shift ($m_c^{\rm core} \approx -0.4$, $m_c^{\rm ext} \approx -2.6$) left all tested bare interior masses $-u \in [-0.4, -0.1]$ at or above $m_c^{\rm core}$ (no resolved renormalized mass reversal), while finite-torus Polyakov-loop holonomy (and trapped $\pm 1$ flux sectors on hot $6^4\times 16$ runs) lifted the lowest singular value.
3. **Flavor count hurdle:** With $\beta_{\rm bare} = 0$, reaching $\beta_c \approx 0.747$ via 1-loop scalars required $N > 512$ at primary Wilson masses.

**Stage M1c** directly resolves all three questions cleanly and diagnostically — with zero imported 3+1D rescues and explicit **`[4+1D SUBSTRATE INPUT]`** vs. **`[DERIVED]`** provenance tags.

**Immutable boundaries preserved:** Papers 1–6B (`7676a470b` and earlier), Stages 1A–1E / B1–B3 / A1–A3b, Stage M1.1 (`68e731d5b`), and Stage M1b (`c9f4b7bd7`) remain strictly read-only; `R4` paused at step 10; `R3` strictly blind.

---

## 2. Fixed Stage M1c Preparations & Tasks

### 2.1 `M1c.1` — $R > H$ Periodic-Lattice 3+1D Coulomb Law & Thickness Scaling $\alpha_{3D}(H) \propto 1/H_{\rm eff}$
- **Substrate preparation (`[4+1D SUBSTRATE INPUT — hybrid compact-U(1) pilot]`):**
  - Uniform isotropic 5D compact-$U(1)$ Wilson plaquette action $S_E = \sum_{x, M<N} \beta_{x,MN}(1 - \operatorname{Re} U_{x,MN})$ with Haar link measure and Stage M1b's smooth periodic DSG wall profile ($\varepsilon = 0.5$, $\eta = 0$, $\beta_{\rm out} = 0.45$).
  - **Thinner slabs on wider boxes ($R/H$ up to `3–4`):**
    - Slab widths: $H/a \in \{2, 3, 4\}$ (plus $H/a = 6$ overlap anchor with M1b!).
    - Primary lattice geometries: $L_t \times L_s^3 \times L_w = 12 \times 12^3 \times 16$ and $8 \times 16^3 \times 16$ (and $L_w = 24$ exterior-depth check on $H/a = 3, 4$ to verify independence of periodic $w$-images!).
    - Interior couplings: primary $\beta_{\rm in} = 1.27$ (matching M1b), PLUS a stiffer control $\beta_{\rm in} = 1.60$ at $H/a = 2, 3$ to separate any thin-slab confinement threshold $H_{\rm min}(\beta_{\rm in})$ from localization physics.
    - **Mandatory same-volume controls:** Homogeneous 5D Coulomb ($\beta \equiv 1.27$ everywhere — must match periodic 4D bulk $G_{4D}^{(L_s,L_w)}$ rather than 3D brane $G_{3D}^{(L_s)}$!) and homogeneous 5D Confined ($\beta \equiv 0.45$ everywhere).
  - **Strict zero-flux sector hygiene:** Primary cold zero-flux starts with explicit integer $2\pi$ plane-flux audit on every saved configuration (plus hot-start / winding-update equilibration checks; never silently pooling nonzero-flux histories with zero-flux histories!).
- **Exact periodic lattice Green's function discrimination (on-axis + off-axis 3D vectors $\mathbf{R} = (x,y,z)$):**
  - Measure core-layer static potentials $a V(\mathbf{R})$ across $\ge 15$ distinct 3D lattice displacement vectors $\mathbf{R}$ (on-axis and off-axis, up to $R/a = L_s/2$ and diagonal pairs) using Polyakov-line / multilevel estimators with autocorrelation-aware correlated covariance.
  - Compare four exact periodic-lattice models head-to-head across distance cuts $R_{\rm min} \in \{2a, \max(2a, H)\}$:
    1. **Exact Periodic 3D Brane Coulomb ($1/r$):** $V_0 - g_{4D}^2\,G_{3D}^{(L_s)}(\mathbf{R})$,
    2. **Exact Periodic 4D Bulk Coulomb ($1/r^2$):** $V_0 - g_{5D}^2\,G_{4D}^{(L_s, L_w)}(\mathbf{R}, \Delta w = 0)$,
    3. **Exact Periodic 3D Massive Yukawa:** $V_0 - g_{4D}^2\,G_{3D}^{(L_s)}(\mathbf{R}; m_\gamma^2)$ (bounding or detecting any photon mass gap $m_\gamma a$),
    4. **Periodic Linear Confining String:** $V_0 + \sigma R_{\rm per}$.
  - **Thickness-scaling smoking gun (Paper 6B Eq. 1):** Extract $1/g_{4D}^2(H)$ across all surviving deconfined slab widths $H/a \in \{2, 3, 4, 6\}$ and compare directly against the integrated excess stiffness $\sum_w [\beta(w) - \beta_{\rm ext}^{\rm eff}]$ (testing $g_{4D}^2(H) \propto 1/H_{\rm eff}$!).

### 2.2 `M1c.2` — Shifted-Mass Renormalized Two-Leaflet Chiral 5D Wilson Fermion Survival Test
- **Step 2a — Calibrate Interacting Core & Doubler Critical Masses (Zero-Flux, Holonomy-Compensated):**
  - On verified zero-flux homogeneous $6^5$ and $8^5$ Coulomb boxes at $\beta = 1.27$ (and $\beta = 1.60$), apply exact core-holonomy compensation ($U_{x,\mu} \to e^{-i\bar{\theta}_\mu} U_{x,\mu}$, leaving every plaquette identically invariant!) and scan constant bare mass $m \in [-2.8, +0.2]$ with Hermitian $D_W^\dagger D_W$ to locate BOTH the first interacting critical mass $m_c^{(1)}(\beta)$ and the second (5-doubler) critical mass $m_c^{(2)}(\beta)$, establishing the interacting single-species supercritical window $m_c^{(2)} < m_{\rm in} < m_c^{(1)} < m_{\rm out}$.
- **Step 2b — Shifted-Mass Two-Leaflet Wall Scan on Zero-Flux Slabs Across Multiple Widths:**
  - On verified zero-flux slab configurations at **three widths $H/a \in \{4, 6, 8\}$** on $8^4 \times 24$ (with $\beta_{\rm in} = 1.27, \beta_{\rm out} = 0.45$, $\ge 4$ independent zero-flux snapshots per width; plus $\beta_{\rm in} = 1.60$ check at $H/a = 6$), impose the shifted smooth domain-wall mass profile:
    $$m_5(w) = m_{\rm out} - (m_{\rm out} - m_{\rm in})\,W(\theta(w)), \qquad m_{\rm out} = +0.3, \qquad m_{\rm in} \in \{-0.5, -0.7, -0.9, -1.1, -1.3, -1.5, -1.8\}.$$
  - Solve the two lowest singular modes of Hermitian $D_W^\dagger D_W$ ($\sigma_0, \sigma_1$, right/left singular vectors $v_k, u_k$) BOTH with **exact core-holonomy compensation** ($\sigma_0^{\rm comp}, \sigma_1^{\rm comp}$) AND raw periodic ($\sigma_0^{\rm raw}$) on every snapshot, AND run an explicit **smooth mean-field tadpole control** ($U^{\rm mf}(w) = P(w)^{1/4}$) at the exact same $(H, m_{\rm in}, m_{\rm out})$!
  - Measure at every $(H, m_{\rm in})$:
    1. Lowest and excited holonomy-compensated singular values $\sigma_0^{\rm comp}, \sigma_1^{\rm comp}$ and spectral gap ratio $\sigma_1^{\rm comp}/\sigma_0^{\rm comp}$;
    2. Width scaling of $\sigma_0^{\rm comp}(H)$ across $H/a = 4 \to 6 \to 8$ (testing exponential tunneling suppression vs. width-independent bulk gap!);
    3. Layer-resolved right/left density profiles $|v_0(w)|^2, |u_0(w)|^2$ and **leaflet-to-center probability ratio** $P_{\rm leaflet}/P_{\rm center}$ (testing genuine double-peaked leaflet localization!);
    4. Leaflet chiral polarizations $\langle\gamma_w\rangle_{\rm left}$ and $\langle\gamma_w\rangle_{\rm right}$ (testing strong opposite chirality!).

### 2.3 `M1c.3` — Deterministic Subcritical-Bulk Flavor-Count Map ($N_{\rm min}$ vs. $\beta_{\rm bare} < \beta_c$)
- Reusing Stage M1b's already-verified exact 5D lattice Brillouin-zone scalar & Wilson integrals (zero replay of M1b.1!), compute an explicit lookup table of minimum scalar flavor count $N_{\rm min}(\beta_{\rm bare})$ for Candidate A and Candidate B at primary Wilson masses $u = 0.1, 0.2$ (requiring $\beta_{\rm out}^{\rm tot} < \beta_c < \beta_{\rm in}^{\rm tot}$ across the M1b $\beta_c$ envelope `0.7455–0.7478` and matched $A_0 > 0$) across **subcritical confining bare bulk couplings** $\beta_{\rm bare} \in \{0, 0.30, 0.45, 0.60\}$ (explicitly labeled as a `[4+1D SUBSTRATE INPUT]` variation from $\beta_{\rm bare} = 0$), together with the corresponding $(\delta\varepsilon, \delta\kappa^2)$ renormalization magnitudes!

---

## 3. Orchestrator-Only Pre-Registered Pass/Fail & Obstruction Gates (`M-G1c` — STRICTLY BLIND)

Every claim must pass dual-CAS symbolic verification (SymPy + strictly serial zero-message Wolfram `--tasks-max 64` for `G_3D` / holonomy / tadpole / `M1c.3` checks, `0` `::` lines, `0` `Off[`/`Quiet[`/`Check[`), `0` `assert` statements in `.py` files, guarded zero-swap execution with no wall/CPU/inactivity deadlines (`scripts/s11c_guarded_run.py`, pool `model-m-stage1c`), and fresh independent non-author **Claude Opus** audit (`SCOPED CLEAR` or `CLEAR`, `0` blocking).

### Gate `M-G1c` (Decisive 3+1D Light & Chiral Fermion Verdict — Zero Imported Rescues)
1. **Clause `M1c.1` (3+1D $1/R$ Coulomb Law & $1/H_{\rm eff}$ Scaling):**
   - **PASS** iff on verified zero-flux deconfined slabs reaching $R/H \ge 2$: (a) exact periodic 3D Coulomb $G_{3D}^{(L_s)}(\mathbf{R})$ clearly outperforms BOTH 4D bulk Coulomb $G_{4D}^{(L_s,L_w)}$ ($1/R^2$) and linear string $\sigma R$ across on-axis + off-axis points (while the homogeneous $\beta=1.27$ control prefers $G_{4D}$ over $G_{3D}$!); (b) massive Yukawa fit bounds $m_\gamma a$ consistent with zero (or small finite-volume residual shrinking with $L_s$); and (c) extracted $1/g_{4D}^2(H)$ increases monotonically with slab thickness $H$ consistent with integrated stiffness scaling $\propto H_{\rm eff}$!
   - **FAIL / OBSTRUCTION** if even at $R/H \ge 2$ the slab fails to select $G_{3D}$ over $G_{4D}$/string, develops a persistent photon mass gap $m_\gamma a > 0$ that does not shrink with $L_s$, or confines at all thin widths where $R > H$.
2. **Clause `M1c.2` (Interacting Renormalized Two-Leaflet Chiral Fermion Survival):**
   - **PASS** iff inside the calibrated interacting supercritical window $m_c^{(2)} < m_{\rm in} < m_c^{(1)} < m_{\rm out}$ on verified zero-flux, holonomy-compensated slab ensembles: (a) double-peaked leaflet localization is clearly restored ($P_{\rm leaflet} > P_{\rm center}$ across all snapshots at an optimal $m_{\rm in}$); (b) opposite leaflet chiral polarizations hold cleanly ($|\langle\gamma_w\rangle_{\rm left/right}| > 0.7$ with opposite signs); (c) holonomy-compensated lowest singular value $\sigma_0^{\rm comp}(H)$ is separated from the first excited mode ($\sigma_1^{\rm comp}/\sigma_0^{\rm comp} \ge 3$ at $H/a = 8$) and **decreases exponentially** across $H/a = 4 \to 6 \to 8$!
   - **FAIL / OBSTRUCTION (Korthals-Altes confirmed)** if even across the full shifted window $m_{\rm in} \in [-1.8, -0.5]$ with holonomy compensation, interacting gauge fluctuations destroy double-peaked leaflet localization or prevent exponential suppression of $\sigma_0^{\rm comp}(H)$ with $H$.
3. **Clause `M1c.3` (Subcritical-Bulk Flavor Map):**
   - **PASS (Diagnostic Classification)** iff exact $N_{\rm min}(\beta_{\rm bare})$ and $(\delta\varepsilon, \delta\kappa^2)$ are reported cleanly across $\beta_{\rm bare} \in \{0, 0.30, 0.45, 0.60\}$ with zero replay of Stage M1b.

---

## 4. Amendment & Sub-Stage Outcome Audit Log

1. **2026-12-06 (Initial Stage M1c pre-registration):** Pre-registered directly above audited Stage M1b checkpoint `M1B_HEAD = c9f4b7bd7536bfeb937757f7ed6fc9746194d844` to definitively resolve both Stage M1b open diagnostics: (i) $R > H$ periodic-lattice 3+1D $1/R$ Coulomb law & $1/H_{\rm eff}$ scaling in verified zero-flux slabs, (ii) shifted-mass renormalized two-leaflet chiral Wilson fermion survival with exact core-holonomy compensation, and (iii) deterministic subcritical-bulk $N_{\rm min}(\beta_{\rm bare})$ map. Core periodic Green's function, holonomy gauge invariance, and tadpole shift verified in guarded SymPy run `s11c-guard-f42550904175`. Ready for blind lock commit and Stage M1c execution.
2. **2026-12-07 (Stage M1c completed, Round 1 `REVISE` -> Round 2 `SCOPED CLEAR`, Gate `M-G1c` outcome):** Locked blindly at `M1C_LOCK_HEAD = 6854983b548be4da9a61a7725cde686ccd43ae23`. Round 1 sealed `162` guarded zero-swap runs (`2,611` hashes, manifest `e4a85d5e15d8aee95df7964057f2cd40fed8ff094b87646f77da694fe1a32394`) and received independent Claude Opus Round 1 verdict **`REVISE`** (`20387c297047e37f1c4b0b949f76502ddf06583b8e8ca4837a32fbb43b06d3aa`, blocking `B1`–`B3`). Zero-replay Round 1 revision (`+6` diagnostic/report/figure/seal guards = `168/168` zero-swap, `3,457/3,457` hashes, all `2,611` R1 & `772` M1b payloads preserved byte-for-byte, `0` asserts, `0` Wolfram messages, `44/44` links, manifest `53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843`) received independent Claude Opus Round 2 verdict **`SCOPED CLEAR`** (`c16d6954867d0db56eee30af2d5ed346a6687f8fe202e92570ccdd7c6ed8e19c`, `0` blocking; wording-only exclusions `W1` crossover vs. screening phrasing, `W2` Panel E mass-axis scope). **Gate `M-G1c` outcome:** `M1c.1` **PASS** (scoped to imposed hybrid contrast $\beta_{\rm out}=0.45, \beta_{\rm in}=1.27/1.60$: $H/a = 3$ on $8\times 16^3\times 16$ gives $\Delta\chi^2=+40.0$ vs. matched-cut homogeneous control $-30.9$, $m_\gamma a = 0\,[0, 0.136]$, excess-stiffness slopes `0.97 ± 0.10` / `1.04 ± 0.09`, $L_w = 16 \to 24$ invariance); `M1c.2` **PARTIAL / INTRINSIC TUNNELING OPEN** (restored strongly localized `±0.94`-chiral single-leaflet Weyl modes at $m_{\rm in} \le -1.1$, but core-average holonomy twist left $w = \pm H/2$ leaflet holonomy uncompensated with $r = 0.909\text{–}0.957$, masking intrinsic tunneling decay and leaving $\sigma_1/\sigma_0$ as a same-wall doublet in `42/48` deep pairs); `M1c.3` **PASS** (exact affine flavor thresholds for A and B across $g_\theta = 10^{-3}, 10^{-6}$). Ready for Stage M1c checkpoint commit and targeted **Stage M1c-ext** leaflet-local holonomy / 6-mode closure.
