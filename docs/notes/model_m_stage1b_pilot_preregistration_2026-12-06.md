# Model M — Stage M1b Pilot Pre-Registration: Uniform Everywhere-Defined 5D Lattice, Candidate A vs. B Screen, Compact-$U(1)$ Confining-Bulk Slab MC & Chiral Fermion Survival

**Date:** 6 December 2026  
**Baseline:** Model M Stage M1 (M1.1 stop / obstruction checkpoint directly above `2460a2c7a7fb263bdca9126234f55fc28b8da162`, branch `ledger-v3-rebuild`)  
**Guarded SymPy Verification:** `s11c-guard-7935a000b0b9` (`_scratch/model_m_prereg/verify_m1b_prereg.py`, `exitCode: 0`, `stderrBytes: 0`, `limitsVerified: true`, `12/12` substantive `(M, L, T, Q)` SI dimensions, `5D` Bessel Schwinger-time factorization to `8.38e-31`, exact `5D` tadpole `G_5D(0) = 0.1156308125`, exact Candidate B bond-offset identity, exact `32` Wilson corners, exact action-insertion force sign, exact `5D` vector heat-kernel ratio `-3`, and exact DSG complex pole $|\operatorname{Im} w| = \pi\ell_0/(2\kappa)$)  
**Pre-Execution Audits Incorporated:** Independent parallel reviews of `_scratch/model_m_prereg/s5d_smooth_proposal.md` by Claude Opus (`REVISE FURTHER`, recommending Candidate B + hybrid compact-$U(1)$ pilot) and Codex `gpt-6.2-astra` `xhigh` (`CANDIDATE A` for falsifier-first M1b).  
**Strict Blindness Rule:** Compute workers (GPT/Codex) and independent reviewers (Claude Opus) MUST NEVER open, read, grep, or diff this file. Section §3 gates are orchestrator-only.

---

## 1. Scientific Motivation & Strict Anti-Import Protocol

Stage M1 (`2460a2c7`, manifest `0d0ae876...`) stopped cleanly at **M1.1** upon proving that a hard-cut ordered band $\mathbf{1}_{\mathcal{B}}\,\mathcal{L}_{\rm ord}$ suffers two structural obstructions when faces move: (1) a `25` vs. `26` layer-registration staircase freezing $\partial_H U_{\rm eff}$, and (2) an extensive per-site path-integral measure ambiguity $-\hbar c\Lambda^5 H\ln C$ (up to $10{,}000\times V_0$).

**Stage M1b Pilot** eliminates $\mathbf{1}_{\mathcal{B}}$ completely by defining **one uniform isotropic 5D Euclidean hypercubic lattice** (spacing $a \equiv \Lambda^{-1}$) carrying the **exact same microscopic fields at every site** (so $C^{S_{\rm total}}$ cancels identically), and tests the **three load-bearing questions** shared by Candidate A and Candidate B inside our `62 GiB` workstation before committing to any full dynamical $N \sim 100$ scan or Stage M1.4/M1.5 work:
1. **Can Candidate A or Candidate B actually reach $\beta_{\rm ind,in} > \beta_c > \beta_{\rm ind,out}$ without bulk tachyons or Higgsing?** (`M1b.1`)
2. **Does a compact-$U(1)$ 5D slab ($\beta_{\rm in} > \beta_c > \beta_{\rm out}$) genuinely support a 3+1D deconfined Coulomb photon inside a confining 5D bulk — AND does the 1st-order compact-$U(1)$ transition re-introduce interface pinning?** (`M1b.2`)
3. **Do localized chiral two-leaflet 5D Wilson fermions actually survive on those exact confining-bulk slab gauge ensembles (testing Korthals-Altes et al. 1993 directly)?** (`M1b.3`)

Every ingredient is tagged explicitly as **`[4+1D SUBSTRATE INPUT]`** or **`[DERIVED]`**; any failure is reported plainly as **`FAIL / OBSTRUCTION`** without patching mid-run.

**Immutable boundaries preserved:** Papers 1–6B (`7676a470b` and earlier), Stages 1A–1E / B1–B3 / A1–A3b, and the M1.1 stop record (`0d0ae876...`) remain strictly read-only; `R4` paused at step 10; `R3` strictly blind.

---

## 2. Explicit Uniform-Lattice Substrate Action & Stage M1b Pilot Preparations

### 2.1 Declared Lattice Substrate (`[4+1D SUBSTRATE INPUT]` — No Continuum Limit Assumed)
All calculations live on one uniform isotropic 5D Euclidean hypercubic lattice with spacing $a = \Lambda^{-1}$, physical ratio $\Lambda\ell_0 = \ell_0/a$, sites $x = (x_0, x_1, x_2, x_3, w_j)$ with $w_j = (j + \eta) a$ ($\eta \in [0, 1)$ continuous sub-lattice registration offset), compact $U(1)$ link variables $U_{x,M} = e^{i\phi_{x,M}} \in U(1)$ with Haar measure and **zero bare plaquette coupling ($\beta_{\rm bare} = 0$)**, and the same field algebra on every site:

1. **Discretized Wall Field $\theta_x$:** Nearest-neighbor isotropic Euclidean DSG action with bare parameters $(\varepsilon_{\rm bare}, V_{0,\rm bare}, K_\theta)$, bulk vacua $\theta = 0, 4\pi$, interior plateau $\theta = 2\pi$, smooth interpolation $W(\theta) \equiv \sin^2(\theta/4)$, and loop coupling $g_\theta \equiv \hbar c/(K_\theta\ell_0^3)$.
2. **Candidate A (Soft-Spin Linear Sigma Model, $N$ complex scalars $\vec{z}_x \in \mathbb{C}^N$, flat Cartesian measure independent of $\theta$):**
   $$S_z^{(A)} = \sum_x \left[\sum_{M=0}^4 \left|z_{x+\hat M} - U_{x,M} z_x\right|^2 + \hat{M}_z^2(\theta_x)\,z_x^\dagger z_x + \frac{\hat{\lambda}_z}{2N}\,(z_x^\dagger z_x)^2\right],$$
   with $\hat{M}_z^2(\theta) = \hat{M}_{\rm out}^2(1 - W(\theta)) + \hat{M}_{\rm in}^2 W(\theta)$, $\hat{M}_{\rm in} \in \{0.1, 0.2, 0.5\}$, $\hat{M}_{\rm out} \in \{1.0, 2.0, 5.0, 10.0\}$, $\hat{\lambda}_z \in \{0, 0.1, 1.0\}$.
3. **Candidate B (Fixed-Length Everywhere-Defined $\mathbb{CP}^{N-1}$, $z_x^\dagger z_x = N$ on every site, $\theta$-independent sphere measure):**
   - **Primary difference convention ($S_{z,\rm diff}^{(B)}$):** $\sum_{x,M} \frac{1}{2} t(\bar{\theta}_{x,M}) |z_{x+\hat M} - U_{x,M} z_x|^2$ with midpoint bond $\bar{\theta}_{x,M} = \frac{1}{2}(\theta_x + \theta_{x+\hat M})$ and $t(\theta) = t_{\rm out} + (t_{\rm in} - t_{\rm out}) W(\theta)$ ($t_{\rm out} \in \{0, 0.01, 0.1\}\,t_{z,c}$, $t_{\rm in} \in \{0.5, 0.8, 0.95\}\,t_{z,c}$ strictly below the critical ordering hopping $t_{z,c}$!).
   - **Explicit hopping-offset control ($S_{z,\rm hop}^{(B)}$):** $-\sum_{x,M} t(\bar{\theta}_{x,M})\operatorname{Re}(z_{x+\hat M}^\dagger U_{x,M} z_x)$, explicitly demonstrating the exact $5 N\hbar c\Lambda^5(t_{\rm in} - t_{\rm out})$ bulk-pressure convention difference!
4. **Uniform 5D Wilson Dirac Fermion $\psi_x$ ($r_W = 1$, positive-heavy-mass determinant phase reference):**
   $$D_W(U) = \sum_{M=0}^4\left[\frac{1}{2}\gamma_M(\nabla_M + \nabla_M^*) - \frac{r_W}{2}\nabla_M^*\nabla_M\right] + \hat{m}_5(\theta_x), \qquad \hat{m}_5(\theta) = \hat{m}_0 + \hat{m}_1\cos\!\left(\frac{\theta}{2}\right),$$
   with primary symmetric benchmark $\hat{m}_0 = 0$, $\hat{m}_1 = \mu_F/(\Lambda\ell_0) \in \{0.1, 0.2\}$ (strictly inside the safe single-species Wilson window $-2r_W < \hat{m}_{\rm in} < 0 < \hat{m}_{\rm out}$ with small $O(ma)$ distortion), plus distortion control $\hat{m}_1 = 0.4$ and offset check $\hat{m}_0 > 0$.
5. **Explicit Pre-Registered Hybrid Scope for `M1b.2` & `M1b.3`:**
   - Full dynamical 5D MC at $N \sim 100$ with complex 5D Wilson determinant does not fit in `62 GiB` and has a sign problem. Stage M1b pre-registers the **explicit hybrid pilot scope**: (i) `M1b.1` computes the exact 1-loop/large-$N$ induced gauge stiffness $\beta_{\rm ind}$ on the 5D lattice; (ii) `M1b.2` runs pure compact-$U(1)$ 5D Monte Carlo with the smooth inhomogeneous plaquette profile $\beta_{x,MN}(H, \eta)$ (explicitly dropping the Wilson Chern–Simons determinant phase as a quenched/large-$N$ pilot approximation); and (iii) `M1b.3` solves quenched 5D Wilson Dirac eigenmodes on those exact surviving `M1b.2` gauge configurations!

### 2.2 Three Fail-Fast Stage M1b Pilot Tasks (`M1b.1` $\to$ `M1b.3`)

1. **`M1b.1` — Deterministic 5D Lattice Screen, Candidate A vs. B Comparison & Potential Renormalization:**
   - Dual-CAS (SymPy + strictly serial zero-message Wolfram `--tasks-max 64`, `0` `::` kernel messages!) verification of:
     - exact $C^{S_{\rm total}}$ measure cancellation on the uniform 5D graph,
     - exact Candidate B bond-offset shift $5N\hbar c\Lambda^5(t_{\rm in} - t_{\rm out})$,
     - exact 32 Wilson corner masses $\hat{m} + 2r_W n$ and strict positivity of interior-minus-exterior free Wilson bulk pressure,
     - exact 5D lattice scalar & Wilson fermion 1-loop induced plaquette stiffness formulas (including exact diamagnetic contact vertex and 5D Bessel Schwinger-time factorization!),
     - exact DSG complex pole $|\operatorname{Im} w| = \pi\ell_0/(2\kappa)$ and action-insertion width-force sign $F_H = -\langle \sum \beta'(H)\operatorname{Re}(1 - U_p)\rangle$,
     - exact 5D heat-kernel scalar ordering ($A_{z,\rm ex} > 0$ at $\xi = 0$) vs. 5D vector coefficient $(d-8)/6 = -1/2$ (`-3` real scalars) + explicit disclosure that curvature coupling $\xi$ and 4D-vs-5D metric choice remain open substrate inputs!
   - Exact numerical 5D Brillouin-zone screen across $N \in \{4, 16, 64, 100, 200, 512\}$ ($N = 4, 16$ explicitly labeled confinement controls!), $\Lambda\ell_0 \in \{5, 10\}$, $g_\theta \in \{10^{-6}, 10^{-3}, 10^{-1}\}$:
     - Exact induced gauge stiffness $\beta_{\rm ind,in}$ and $\beta_{\rm ind,out}$ (separating scalar $\vec{z}$ and Wilson $\psi$ contributions — using the full current-current + contact correlator!) for BOTH Candidate A and Candidate B (first measuring exact 5D critical Higgs hopping $t_{z,c}$ on the 5D lattice!),
     - Exact **two-condition potential renormalization** ($\varepsilon_{\rm ren}$ AND $\kappa^2_{\rm ren}$) from homogeneous phases, publishing the full $(\delta\varepsilon, \delta\kappa^2)$ shift table vs. $N g_\theta(\Lambda\ell_0)^5$, explicit **bulk-tachyon check**, self-consistent 1D $\theta(w)$ saddle check at fixed $(\varepsilon_{\rm ren}, \kappa^2_{\rm ren})$, and perturbative DGP ratio $r_c/H$ (confirming quantitatively whether perturbative large-$N$ ever localizes light!),
     - Explicit quantitative comparison of **Candidate A vs. Candidate B** (minimum $N_{\rm min}$ to satisfy $\beta_{\rm in} > \beta_c > \beta_{\rm out}$ using the actual 5D $\beta_c$ measured in `M1b.2`, Higgs safety margin, and renormalization fine-tuning!).

2. **`M1b.2` — Hybrid Compact-$U(1)$ 5D Slab Monte Carlo Pilot & Interface-Pinning Falsifier:**
   - **Part 2a — Homogeneous 5D Compact-$U(1)$ Transition $\beta_c$:** Measure the actual 5D isotropic compact-$U(1)$ confinement/Coulomb transition $\beta_c$ directly on homogeneous 5D periodic boxes ($L^5$, $L \in \{4, 6, 8\}$; hot vs. cold starts, plaquette jump, susceptibility, autocorrelation-aware errors).
   - **Part 2b — Smooth-Profile Confining-Bulk / Coulomb-Slab MC ($\beta_{\rm in} > \beta_c > \beta_{\rm out}$):** On 5D slab lattices $L_\parallel^4 \times L_w$ (increasing $L_\parallel \in \{6, 8, 10\}$ and exterior depth $L_w \in \{16, 24\}$ with slab widths $H\Lambda \in \{4, 6, 8\}$, using smooth profile $\beta(w) = \beta_{\rm out} + (\beta_{\rm in} - \beta_{\rm out}) W(\theta(w))$ evaluated at plaquette centers; plus homogeneous confined and homogeneous Coulomb controls!):
     - Measure layer-resolved parallel & transverse plaquettes $\langle P_\parallel(w)\rangle$, $\langle P_\perp(w)\rangle$;
     - Measure **static probe potentials** $V_\parallel(R)$ on the slab (comparing $1/R$ Coulomb vs. linear confining string $\sigma R$ across increasing $L_\parallel$ and $L_w$!) vs. $V_{\rm ext}(R)$ in the exterior bulk (verifying area-law / linear confinement!), plus transverse field-strength correlators on the slab;
     - **CRITICAL INTERFACE-PINNING CONTROL (Opus Must-Fix #5):** Sweep continuous sub-lattice registration $\eta \in \{0.0, 0.1, 0.2, 0.3, 0.4, 0.5\}$ AND continuous width $H\Lambda$ across an integer step (e.g., $H\Lambda \in [5.5, 6.5]$), computing the exact **action-insertion width force**
       $$F_{\rm gauge}(H, \eta) = -\left\langle \sum_{x, M<N} \frac{\partial \beta_{x,MN}(H, \eta)}{\partial H}\,\operatorname{Re}(1 - U_{x,MN}) \right\rangle$$
       with autocorrelation-aware error bars! Directly test whether the first-order compact-$U(1)$ transition **re-introduces a discontinuous pinning staircase / large $\eta$-oscillation** or remains smoothly continuous!

3. **`M1b.3` — Quenched Two-Leaflet 5D Wilson Fermion Survival Test on Exact `M1b.2` Slab Gauge Ensembles (Korthals-Altes Test):**
   - On the exact surviving `M1b.2` slab gauge configurations (plus free flat-link $U \equiv 1$, homogeneous confined, and homogeneous Coulomb controls), diagonalize the lowest eigenmodes of the Hermitian 5D Wilson operator $H_W(\theta, U) = \gamma_5 D_W(U)$ at $\hat{m}_1 = \mu_F/(\Lambda\ell_0) \in \{0.1, 0.2\}$ (plus distortion control $0.4$):
     - Measure the interacting **additive critical mass shift $\delta m$** (spectral flow in homogeneous interior & exterior boxes!) and verify whether the effective mass zero crossings survive gauge disorder;
     - Measure the **ensemble-averaged lowest singular values / tunneling mass $\hat{m}_0$**, **layer-resolved chiral density profiles $|f_R(w)|^2, |f_L(w)|^2$**, and **leaflet chiral polarization $\langle \gamma_5 \rangle_{\rm left/right}$**;
     - Directly determine whether the chiral two-leaflet modes **survive** the confining-bulk slab gauge fluctuations or are **destroyed / delocalized** (Korthals-Altes obstruction!).

---

## 3. Orchestrator-Only Pre-Registered Pass/Fail & Major-Rethink Gates (`M-G1b` — STRICTLY BLIND)

Every claim must pass dual-CAS symbolic verification (SymPy + strictly serial zero-message Wolfram `--tasks-max 64`, `0` `::` lines, `0` `Off[`/`Quiet[`/`Check[`), `0` `assert` statements in `.py` files, guarded zero-swap execution with no wall/CPU/inactivity deadlines (`scripts/s11c_guarded_run.py`, pool `model-m-stage1b-pilot`), and fresh independent non-author **Claude Opus** audit (`SCOPED CLEAR` or `CLEAR`, `0` blocking).

### Gate `M-G1b` (Decisive Pilot Classification — Zero Imported Rescues)
1. **Clause `M1b.1` (Deterministic A vs. B Screen & Potential Renormalization):**
   - **PASS** iff: (a) all dual-CAS lattice identities & 5D BZ integrals agree to $< 10^{-10}$; (b) at least one of Candidate A or B exhibits an explicit uncondensed ($t_{\rm in} < t_{z,c}$ or $\hat{M}_{\rm in,ren}^2 > 0$), non-tachyonic ($\kappa^2_{\rm eff} > 0$ after two-condition matching $(\varepsilon_{\rm ren}, \kappa^2_{\rm ren})$) window achieving $\beta_{\rm ind,in} > \beta_c > \beta_{\rm ind,out}$ at some finite $N \le 512$ (recording $N_{\rm min}$ and bare tuning cost transparently); and (c) perturbative DGP $r_c/H$ is quantified honestly.
   - **MAJOR RETHINK** if neither A nor B can achieve $\beta_{\rm ind,in} > \beta_c > \beta_{\rm ind,out}$ without Higgsing or bulk tachyons even at $N = 512$.
2. **Clause `M1b.2` (Compact-$U(1)$ Confining-Bulk / Coulomb-Slab MC & Interface-Pinning Falsifier):**
   - **PASS** iff: (a) homogeneous 5D $\beta_c$ is cleanly bracketed with clear first-order jump/hysteresis; (b) on the inhomogeneous slab ($\beta_{\rm in} > \beta_c > \beta_{\rm out}$), the exterior exhibits clear confining area-law/linear decay while the slab interior exhibits a deconfined Coulomb phase consistent with $1/R$ static potential (distinct from the homogeneous confined control across increasing $L_\parallel, L_w$); AND (c) the continuous registration scan of $F_{\rm gauge}(H, \eta)$ either stays smooth (pinning oscillation small relative to mean force) OR explicitly quantifies the exact 1st-order interface pinning amplitude without hiding a staircase!
   - **FAIL / MAJOR RETHINK** if the finite-thickness slab fails to sustain a deconfined Coulomb phase inside the confining bulk, OR if 1st-order interface pinning destroys continuous width equilibrium across all tested smooth widths!
3. **Clause `M1b.3` (Korthals-Altes Chiral Two-Leaflet Wilson Fermion Survival):**
   - **PASS** iff on the surviving `M1b.2` slab gauge ensembles at $\hat{m}_1 \le 0.2$: (a) the additive mass shift $\delta m$ leaves both mass zero crossings intact inside the slab; (b) ensemble-averaged chiral profiles $|f_R(w)|^2, |f_L(w)|^2$ remain cleanly localized on opposite leaflets with distinct opposite chiral polarization ($|\langle\gamma_5\rangle_{\rm left/right}| > 0.5$); and (c) the lowest Dirac singular value remains exponentially suppressed below the bulk mobility gap.
   - **FAIL / MAJOR RETHINK** if strong slab-edge gauge fluctuations destroy chiral localization or collapse the domain-wall zero modes (confirming Korthals-Altes obstruction on this architecture!).

---

## 4. Amendment & Sub-Stage Outcome Audit Log

1. **2026-12-06 (Initial Stage M1b Pilot pre-registration):** Pre-registered the fail-fast uniform-lattice pilot addressing both M1.1 obstructions (`25/26` layer staircase + $C^S$ site-measure ambiguity) and incorporating all Must-Fix items from Claude Opus (`REVISE FURTHER`) and Codex `gpt-6.2-astra` `xhigh` (`CANDIDATE A`). All `12/12` substantive SI dimensions and exact 5D lattice identities verified in guarded SymPy run `s11c-guard-7935a000b0b9`. Locked blindly at `b41113d943c1201bbb0d64b2040c28c22e3c0d88` above M1.1 checkpoint `68e731d5b42d6862df1cf79a8a67b8d3eb152b0b`.
2. **2026-12-06 (M1b.1 post-seal sign clarification & M1b.3 operator correction):** M1b.1 initially stopped (`43c3838c...`) on literal `P_in - P_out > 0` (`-0.15417`, `-0.30833`); orchestrator clarified after M1b.1 sealed that the intended positive sign was compressive free-energy excess $\Delta f = f_{\rm in} - f_{\rm out} = P_{\rm out} - P_{\rm in} > 0$, and corrected M1b.3's 5D operator from non-Hermitian $\gamma_5 D_W$ to Hermitian $D_W^\dagger D_W$ (zero replay of M1b.1; `M1B_LOCK_HEAD` unchanged).
3. **2026-12-06 (Stage M1b Pilot Round 2 `SCOPED CLEAR` & Gate `M-G1b` classification):** Completed `33` guarded runs (`30` R1 runs preserved byte-for-byte + `3` R1 revision runs; `772/772` hashes, manifest `9ab91ebf...`, `0` swap, `0` Wolfram messages, `0` asserts, `65/65` links). Independent Claude Opus Round 1 `REVISE` (`467d1013...`, blocking `B1`–`B3`) -> Round 2 **`SCOPED CLEAR`** (`7bd03343...`, `0` blocking; excluding two wording claims on causal flux lift and unhedged sign reversal). **Gate `M-G1b` outcome:** `M1b.1` partial/primary-mass obstruction ($N > 512$ needed for primary $u=0.1,0.2$ to cross $\beta_c \approx 0.747$; only A at $u=0.4, N=512$ crosses); `M1b.2` partial pass (clean exterior string $a^2\sigma = 1.50 \pm 0.02$, smooth width force without staircase, trapped $\pm 1$ flux sectors resolved on hot $6^4\times 16$, 3+1D $1/R$ unresolved since $R \le 5 < H = 6$); `M1b.3` non-diagnostic (additive mass shift $m_c \approx -0.4$ core / $-2.6$ exterior + Polyakov holonomy). Ready for Stage M1b checkpoint commit and Stage M1c design decision.
