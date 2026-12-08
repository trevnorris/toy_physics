# Model M — Stage M1c-ext Pre-Registration: Leaflet-Local Holonomy Compensation, Exact 4D Boundary-Twist Minimization, 6-Mode Spectral Gap & 3+1D Weyl Dispersion Closure

**Date:** 7 December 2026  
**Active Branch & Immutable Baseline:** `master`, `M1C_MASTER_HEAD = 3c59c7549a9b7ae6ad817fd662eb2d8335938857` (100% GPG-signed `master` following Stage M1c Round 2 `SCOPED CLEAR` and full `git-annex` migration of `*_data/**`)  
**Guarded SymPy Verification:** `s11c-guard-3330e03e56b9` (`_scratch/model_m_prereg/verify_m1c_ext_prereg.py`, `exitCode: 0`, `stderrBytes: 0`, `limitsVerified: true`; verified exact 5D plaquette invariance under arbitrary uniform 4D twist $\theta_\mu$, exact Weyl dispersion curvature recovery $v_F$, exact flat-link 6-mode gap $\sigma_4 = \sin(2\pi/8) \approx 0.7071$ separating the 4 zero-momentum leaflet modes from the first 4D momentum shell, and identified why a small flat-link $m_{\rm out}=+0.3$ permits exterior wraparound on $L_w = 24$ whereas the confining exterior $u_{\rm out} \approx 0.687$ drives $m_{\rm out}^{\rm eff} \approx +1.87$ and suppresses exterior wraparound to $< 10^{-9}$)  
**Strict Blindness Rule:** Compute workers (GPT/Codex) and independent reviewers (Claude Opus) MUST NEVER open, read, grep, or diff this file. Section §3 gates are orchestrator-only.

---

## 1. Scientific Purpose & Exact Open Question From Stage M1c

Stage M1c (`3c59c7549`, Round 2 **`SCOPED CLEAR`**) resolved massless 3+1D $1/R$ periodic Coulomb light (`M1c.1` PASS on imposed hybrid contrast) and restored strongly localized single-leaflet `±0.94`-chiral 5D Wilson fermion modes at shifted bare masses $m_{\rm in} \le -1.1$ (below calibrated $m_c^{(1)} \approx -0.28$), **but left intrinsic chiral fermion tunneling and KK-gap separation unresolved for two diagnosed technical reasons:**
1. **Uncompensated leaflet holonomy:** Stage M1c's core-average twist ($W(w) > 1/2$) excluded the leaflet layers $w = \pm H/2$. The localized mode on each face retained its own local wrapping phase $\varphi_\mu(\pm H/2)$, driving the rising deep-mass plateau (`0.0146 → 0.0213 → 0.0363` across $H/a = 4, 6, 8$ at $m_{\rm in} = -1.5$, Pearson $r = 0.909\text{–}0.957$ against $|p_{\rm leaflet}|$) and masking the true intrinsic tunneling gap.
2. **2-mode truncation:** Solving only $(\sigma_0, \sigma_1)$ captured the single-wall Weyl spin doublet (`42/48` deep pairs on the same wall), leaving the opposite wall's Weyl doublet $(\sigma_2, \sigma_3)$ and the first excited 4D momentum/KK shell $(\sigma_4, \sigma_5)$ unobserved.

**Stage M1c-ext** closes both diagnostics definitively with **zero new Monte Carlo** (reusing Stage M1c's `16` immutable, zero-flux-verified `8^4 × 24` gauge snapshots) and uses the user-approved **4-step GCP high-CPU burst pipeline** (`GPT author + local smoke test -> Orchestrator review -> GCP physics-processing burst -> GPT local Wolfram/seal -> Independent Opus audit`).

**Immutable boundaries preserved:** Papers 1–6B, Stages 1A–1E / B1–B3 / A1–A3b, Model M Stages M1.1 / M1b / M1c (`3c59c7549`) remain strictly read-only; `R4` paused at step 10; `R3` strictly blind.

---

## 2. Fixed Stage M1c-ext Preparations & Tasks

### 2.0 Immutable Gauge Inputs (Zero New Monte Carlo)
- Reuse exclusively Stage M1c's `16` verified zero-flux `8^4 × 24` gauge snapshots (`links-64.bin`, verified SHA-256 against `model_m_stage1c.json` `53076de1...`):
  - **Primary width-scaling ensemble ($\beta_{\rm in} = 1.27, \beta_{\rm out} = 0.45$):** `H/a ∈ {4, 6, 8}` × `4` independent replicas (`r0, r1, r2, r3`) = `12` snapshots.
  - **Stiffer-coupling disorder-floor control ($\beta_{\rm in} = 1.60, \beta_{\rm out} = 0.45$):** `H/a = 6` × `4` independent replicas (`r0, r1, r2, r3`) = `4` snapshots.
- Same 5D $r_W = 1$ Wilson operator $D_W$ (`gamma_w = diag(1,1,-1,-1)`, periodic spinor BCs, conjugated forward transport) and smooth periodic DSG mass profile $m_5(w) = 0.3 - (0.3 - m_{\rm in}) W(w)$ as Stage M1c, solved via Hermitian $H = D_W^\dagger D_W$.

### 2.1 `M1c-ext.1` — Non-Circular Leaflet-Local Holonomy Twist & 6-Mode Spectrum (`160` Shards)
- **Non-circular leaflet-local twists (`twist_L` and `twist_R`):**
  - For each snapshot and bare interior mass $m_{\rm in} \in \{-0.7, -0.9, -1.1, -1.3, -1.5\}$, compute the deterministic 1D smooth mean-field mode density $p_{\rm MF}(w)$ (from that snapshot's layer-averaged plaquettes $P_\parallel(w)^{1/4}, P_\perp(w+1/2)^{1/4}$ — strictly independent of any quenched eigenvector!).
  - Define two exact plaquette-invariant uniform 4D twists ($\mu \in \{t, x, y, z\}$):
    $$\theta_\mu^{L} = \frac{1}{L_\mu}\arg\!\left(\sum_{w \in [-L_w/2+1,\,-1]} p_{\rm MF}(w)\,P_\mu(w)\right), \qquad \theta_\mu^{R} = \frac{1}{L_\mu}\arg\!\left(\sum_{w \in [1,\,L_w/2-1]} p_{\rm MF}(w)\,P_\mu(w)\right),$$
    applying $U'_{x,\mu} = e^{-i\theta_\mu} U_{x,\mu}$ uniformly across the 5D lattice (verifying $\max |U'_p - U_p| < 10^{-13}$ on every shard).
- **6-mode eigensolve (`σ_0 … σ_5`):**
  - Across all `16` snapshots × `2` twists (`twist_L`, `twist_R`) × `5` masses = **`160` independent sharded tasks**, solve the **6 lowest singular pairs** $(\sigma_k, v_k, u_k)$ ($k = 0,\dots,5$) of Hermitian $D_W^\dagger D_W$ to relative residual $\le 3\times 10^{-6}$ (with randomized adjoint verification).
  - Record for every mode $k = 0,\dots,5$: $\sigma_k$, left residual $\|D_W^\dagger u_k - \sigma_k v_k\|$, 3-layer left/right leaflet window weights, center weight $p(0)$, exterior midpoint weight $p(L_w/2)$, wall assignment (`left` / `right` / `delocalized`), and occupancy-gated conditional chirality $\langle\gamma_w\rangle$ (window weight $\ge 0.05$).
  - Report: (a) mode counting (left doublet, right doublet, excited $\sigma_4, \sigma_5$) and spectral gap ratios $\sigma_4 / \sigma_0$ and $\sigma_4 / \sigma_3$; (b) width scaling of $\sigma_0^{\rm leaf}(H)$ across $H/a = 4 \to 6 \to 8$ at $\beta_{\rm in} = 1.27$; (c) coupling scaling $\beta_{\rm in} = 1.27 \to 1.60$ at $H/a = 6$.

### 2.2 `M1c-ext.2` — Exact 4D Boundary-Twist Minimization $\min_\theta \sigma_0(\theta)$ & 3+1D Weyl Dispersion Velocity $v_F$
- **Exact intrinsic zero-holonomy gap ($\sigma_0^{\min}$):**
  - For all `16` snapshots × `2` wall starts (`twist_L`, `twist_R`) × `3` masses $m_{\rm in} \in \{-0.9, -1.1, -1.3\}$ (`96` shards, run inside the corresponding `M1c-ext.1` shards via warm-started eigenvectors!), perform deterministic 4D coordinate minimization over $\delta\theta_\mu \in [-0.08, +0.08]$ rad/link (`2` full sweeps over $\mu = 0,1,2,3$ with 1D Brent/parabolic refinement to tolerance $\le 5\times 10^{-4}$ rad/link) to locate $\theta^{\min} = \arg\min_\theta \sigma_0(\theta)$ and $\sigma_0^{\min} = \sigma_0(\theta^{\min})$.
  - At $\theta^{\min}$, solve all **6 modes** $(\sigma_0^{\min} \dots \sigma_5^{\min})$ (verifying exact plaquette invariance $< 10^{-13}$ and mode wall/chirality structure).
  - Fit $\sigma_0^{\min}(H)$ across $H/a = 4 \to 6 \to 8$ at $\beta_{\rm in} = 1.27$ (exponential $A e^{-H/\xi_w}$ vs. constant floor vs. $A e^{-H/\xi_w} + c_0$), AND compare $\beta_{\rm in} = 1.27$ vs. $1.60$ at $H/a = 6$ to separate inter-leaflet tunneling from single-wall lattice gauge disorder!
- **Direct 3+1D Weyl dispersion velocity $v_{F,\mu}$:**
  - At $m_{\rm in} = -1.1$ across all `16` snapshots × `2` wall starts (`32` shards), evaluate warm-started $\sigma_0(\theta^{\min} \pm \delta\theta\,\hat{e}_\mu)$ at $\delta\theta = 0.05$ rad/link along each 4D brane direction $\mu \in \{t, x, y, z\}$, extracting:
    $$v_{F,\mu} = \frac{\sqrt{\max\!\left(0,\,\tfrac{1}{2}[\sigma_0^2(\theta^{\min}+\delta\theta\hat{e}_\mu) + \sigma_0^2(\theta^{\min}-\delta\theta\hat{e}_\mu)] - (\sigma_0^{\min})^2\right)}}{\sin(\delta\theta)},$$
    plus linear-asymmetry residual $|\sigma_0(+\delta\theta) - \sigma_0(-\delta\theta)|$ (confirming $\theta^{\min}$ sits at a true quadratic minimum!) and 4D isotropy across $\{t, x, y, z\}$.

### 2.3 `M1c-ext.3` — Smooth Mean-Field 6-Mode Control & Dual-CAS Verification (Local)
- Compute exact deterministic smooth mean-field 6-mode spectra ($\sigma_0^{\rm MF} \dots \sigma_5^{\rm MF}$ and $v_F^{\rm MF}$) on all `16` snapshots across $m_{\rm in} \in \{-0.7, -0.9, -1.1, -1.3, -1.5\}$ locally.
- Cross-check in SymPy and one strictly serial zero-message Wolfram job (`--tasks-max 64`, `0` `::` lines, `0` `Off[`/`Quiet[`/`Check[`):
  1. Exact 5D plaquette invariance under arbitrary uniform 4D twist $\theta_\mu$;
  2. Exact free-slab 6-mode structure ($4$ degenerate $p_4 = 0$ leaflet modes vs. $\sigma_4 = \sin(2\pi/8) = 1/\sqrt{2}$ at $p_4 = 2\pi/8$) and exterior-wraparound suppression at $m_{\rm out}^{\rm eff} = 1.87$ vs. $m_{\rm out} = 0.3$;
  3. Exact Weyl dispersion slope recovery identity for $v_{F,\mu}$.

---

## 3. Orchestrator-Only Pre-Registered Pass/Fail & Classification Gates (`M-G1c-ext` — STRICTLY BLIND)

Every claim must pass independent code & smoke-test review prior to GCP burst, SHA-256 verification of all pulled cloud shard outputs, local SymPy + strictly serial zero-message Wolfram checks (`0` `::` lines, no suppression), `0` Python `assert`s, `0` broken links, tracked figure under `software/stage1_solver/reports/figures/model_m_stage1c_ext.png`, bundled `.tar.zst` archive for bulk raw shard JSONs/receipts inside `model_m_stage1c_ext_data/`, and fresh independent blind **Claude Opus** audit (`SCOPED CLEAR` or `CLEAR`, `0` blocking).

### Gate `M-G1c-ext` (Decisive Interacting Chiral Fermion Tunneling, Mode-Count & Dispersion Verdict)
1. **FULL PASS (Massless Interacting 3+1D Chiral Weyl Fermions Confirmed):**
   - **(a) Clean 4-mode chiral spectrum & KK gap:** At $H/a = 8$ inside the deep window ($m_{\rm in} \in \{-1.1, -1.3\}$), all `4` light modes ($\sigma_0^{\min}\text{–}\sigma_3^{\min}$) localize cleanly on the two leaflets (`2` left-handed + `2` right-handed, occupied-face $|\langle\gamma_w\rangle| > 0.85$ with opposite $v/u$ signs) and separate sharply from the first 4D momentum excitation ($\sigma_4^{\min} / \sigma_0^{\min} \ge 10$ and $\sigma_4^{\min} / \sigma_3^{\min} \ge 3$);
   - **(b) Intrinsic tunneling suppression:** $\sigma_0^{\min}(H)$ drops monotonically across $H/a = 4 \to 6 \to 8$ (reaching $\sigma_0^{\min} < 0.010$ at $H/a = 8$, eliminating the Stage M1c rising holonomy plateau) AND does not increase when $\beta_{\rm in}$ increases $1.27 \to 1.60$ at $H/a = 6$;
   - **(c) Relativistic 3+1D Weyl propagation:** Extracted $v_{F,\mu}$ at $m_{\rm in} = -1.1$ is isotropic across $\{t, x, y, z\}$ within sampling uncertainty and consistent with link-renormalized relativistic propagation ($v_F \in [0.65, 1.05]$), with small $\pm\delta\theta$ asymmetry confirming $\theta^{\min}$ sits at the true quadratic minimum.
2. **DISORDER-FLOOR CLASSIFICATION (Chiral Modes + KK Gap + Weyl Dispersion Survive, Finite-Lattice Floor Quantified):**
   - Clauses (a) and (c) pass cleanly, **but** $\sigma_0^{\min}(H)$ saturates at a nonzero width-independent floor across $H/a = 6 \to 8$. The $\beta_{\rm in} = 1.27 \to 1.60$ ratio at $H/a = 6$ then classifies whether the floor is a shrinking lattice-spacing $O(a)$ Wilson-disorder artifact ($\sigma_0^{\min}(\beta=1.60) < \sigma_0^{\min}(\beta=1.27)$) or a persistent Korthals-Altes obstruction.
3. **FAIL / OBSTRUCTION:**
   - Spurious bulk/disorder zero modes fill the spectral gap ($\sigma_4^{\min} / \sigma_3^{\min} < 2$), OR $\sigma_0^{\min}$ fails to drop below Stage M1c's core-compensated plateau, OR the localized modes fail to propagate with relativistic 3+1D Weyl dispersion $v_F$.

---

## 4. Amendment & Sub-Stage Outcome Audit Log

1. **2026-12-07 (Initial Stage M1c-ext pre-registration on `master`):** Pre-registered directly above GPG-signed `master` checkpoint `M1C_MASTER_HEAD = 3c59c7549a9b7ae6ad817fd662eb2d8335938857` (after full git-annex migration and 100% GPG re-signing). Core plaquette invariance, Weyl dispersion identity, and 6-mode free-slab structure verified in guarded SymPy run `s11c-guard-3330e03e56b9`. Structured for the 4-step GCP burst workflow (`GPT author + local smoke test -> Orchestrator review -> GCP physics-processing burst -> GPT local Wolfram/seal -> Independent Opus audit`). Ready for blind lock commit and GPT authoring phase.
2. **2026-12-07 (Phase 1 orchestrator review & GCP burst approval):** Approved `m1c_ext_solve.cpp` normal-equation floor stopping rule `(err <= tol * max(sigma, 1e-4)) || (sigma * err <= floor)` (`1e-12` full / `1e-11` Brent, `--tol 1e-4` inner Brent probes) and resolved Phase 1's coded `1e-6` literal free-sine check (`|sigma_4 - sin(pi/4)| = 5.916e-4`, `requested_sine_pass: false`) as the exact finite-width `H/a = 4` transverse correction (verified to `4.67e-15` against independent SVD; not a pre-registration stop condition). Executed all `160` shards across GCP `physics-processing` (`physics-m1c-ext` `c2d-highcpu-32` shards `000..053` + `physics-m1c-ext-b` `n2-custom-64-81920` shards `054..159`, identical `source_sha256`, `0` errors, `0` stalls, both VMs & disks deleted after SHA-256 verification).
3. **2026-12-07 (Round 1 `REVISE` → Round 2 `SCOPED CLEAR` & Orchestrator Gate `M-G1c-ext` Evaluation):** Independent blind Claude Opus 5.5 (High) audit ([R1](../../software/stage1_solver/reports/model_m_stage1c_ext_opus_review_r1.md) `fecf078f...` `REVISE` on text-only `B1` → [R2](../../software/stage1_solver/reports/model_m_stage1c_ext_opus_review_r2.md) `b6739361...` **`SCOPED CLEAR`**, `0` blocking; `37/37` manifest hashes `a5d4b7ff...`, `160/160` archived shards in `shard_results.tar.zst`, `3,457/3,457` M1c parent hashes preserved, `0` asserts, `0` Wolfram `::` messages, `0` local swap across `23` guard directories / `2,950` samples, `0` broken links, `0` gitignored payloads; cloud swap telemetry unavailable; non-blocking notes `R2-N1`, `R2-N2`, `N8`, `N10`). **Gate `M-G1c-ext` outcome — `PARTIAL PASS` (Clauses (a) & (c) PASS; Clause (b) M1c Holonomy-Plateau Eliminated / Two-Weyl-Node Upper-Bound Closure):**
   - **Clause (a) PASS:** At $H/a = 8, \beta_{\rm in} = 1.27, m_{\rm in} = -1.1$, `4/4` replicas cleanly localize `(v_0, v_1)` on the selected wall (`0.84765 ± 0.00078` left / `0.84549 ± 0.00043` right, occupied-face $\langle\gamma_w\rangle = -0.94038 \pm 0.00059$ / $+0.93918 \pm 0.00041$, opposite $u_0$ signs) and `(v_2, v_3)` on the opposite wall, with massive spectral gap $\sigma_4 - \sigma_3 = 0.468 \pm 0.014$ (left) / $0.470 \pm 0.016$ (right) ($\sigma_4/\sigma_0 > 13{,}000$, $\sigma_4/\sigma_3 \approx 7.5$).
   - **Clause (b) HOLONOMY-PLATEAU ELIMINATED / TWO-WEYL-NODE UPPER-BOUND CLOSURE:** Leaflet compensation removes Stage M1c's rising core-compensated plateau (`0.01133 → 0.03327`), and two coordinate sweeps collapse $\sigma_0$ to search-budget upper bounds `(1.70 ± 0.83) × 10⁻⁵` (left) / `(3.9 ± 1.3) × 10⁻⁵` (right) at $H/a = 8, m_{\rm in} = -1.1$ (median sweep-2 reduction `3.45×`, `71.6% > 1.5×`). Crucially, Round 1 audit uncovered the `48/48` axial-holonomy splitting classification: `H/a = 4, m_in = -0.9` (`4/48`) is gapped (single twist, $\sigma_0 = 0.0216\text{–}0.0253$), while all other `44/48` pairs (including every $H/a \ge 6$ and $m_{\rm in} \in \{-1.1, -1.3\}$) sit in the two-Weyl-node regime (`0.027–0.121 rad/link` separation) where $\min_\theta \sigma_0(\theta)$ approaches zero and is not an intrinsic tunneling-length observable (leaving intrinsic tunneling length unobservable via uniform $\min_\theta \sigma_0$).
   - **Clause (c) PASS (scoped to finite-step curvature):** At $H/a = 8, m_{\rm in} = -1.1$, directional $\pm 0.05$ velocities span `0.772–0.790` (left) and `0.779–0.806` (right) (two-level sensitivity `0.804–0.831`, isotropic within sampling SE and inside `[0.65, 1.05]`, below smooth MF `0.9163`, pending free-lattice dispersion subtraction at $p = 2\pi/8$).
   - Ready for checkpoint commit on `master` above `d550d3236`, followed by the streamlined post-M1c-ext Phase A/B/C plan (analytic memos `A1–A4` + free-lattice cone subtraction & flat-lattice Adler–Zee `⟨TT⟩` induced Newton constant before new PDE coding).
