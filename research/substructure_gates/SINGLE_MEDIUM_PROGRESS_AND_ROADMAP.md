# Single Deterministic 3D Plaquette Medium — Progress Checkpoint & Roadmap

**Last updated:** 8 December 2026 (checkpointing verified Probes 1–7)  
**Purpose:** Plain-English-first master reference so neither the user nor any future session can lose track of where we are, why we made each turn, what has been proven or ruled out, and exactly what to test next.

---

## 1. Guiding Principles & Non-Negotiable Ground Rules (User Direction)

1. **One real, mechanical, predictable medium:** The underlying substrate must be **100% deterministic and mechanical**, even if it is **non-classical** (e.g., deterministic unitary phase/amplitude mechanics or wave-plaquette clockwork — *not* built out of fundamental randomness or dice rolls).
2. **True 3+1D physics (and 4+1D when testing a 4D spatial bulk):** Never draw 3D conclusions from 2D prototypes. No classical PDE solvers and no Standard Model / General Relativity field equations imported as axioms.
3. **Pair creation & discrete stable sizes as central clues ($\gamma + \gamma \to e^- + e^+$, $\gamma + \gamma \to p + \bar{p}$):** Pure electromagnetic energy poured into "empty" space produces electrons, positrons, muons, pions, and protons with zero "seed" electrons or protons required — proving the background is *not* empty and contains all the structure needed to host both light and matter. Furthermore (user observation, 8 Dec 2026), because only specific particle masses/sizes emerge stably from pure energy, stable particles must take discrete resonant shapes/sizes that lock stably into the medium (why those exact sizes are stable remains an open question to revisit later).
4. **Bell's $2\sqrt{2}$ is NOT a brainstorming veto:** Because particles, fields, and detectors in a single-medium universe are all interacting parts of the same medium, we do not treat Bell-test assumptions as a reason to rule out mechanical models during brainstorming.
5. **Audit discipline:** Every numerical probe runs guarded via `scripts/s11c_guarded_run.py` (`0` swap, no time deadlines, `0` AST asserts, deterministic RNG) and undergoes blind read-only Codex review (`R1` + fix + `R2` verification; no extra review round if only comment/label polish remains). Never push commits automatically.

---

## 2. Plain-English Story: How Probes 1–6 Narrowed Two Paths Down to One

After locking the baseline symptom dossier ([`RAW_SYMPTOMS_AND_SYMMETRIES.md`](RAW_SYMPTOMS_AND_SYMMETRIES.md)), methodology ([`SYMPTOM_DIAGNOSTIC_PLAN.md`](SYMPTOM_DIAGNOSTIC_PLAN.md)), and entangled-background hypothesis ([`ENTANGLED_BACKGROUND_HYPOTHESIS.md`](ENTANGLED_BACKGROUND_HYPOTHESIS.md)), we ran **six** independent 3D / 4D probes comparing two fundamentally different candidate foundations:

### Path 1 — "Random Spacetime Dust" (Causal-Set Sprinklings: Probes 2, 3, 5) — **DROPPED**
- **Physical picture:** Throw down discrete 4D spacetime events at random (a Poisson lottery) with cause-and-effect links between them, so there is no spatial grid and no preferred rest frame.
- **What worked:** Exact Lorentz boost invariance (exact `0.0` matrix change under a $\beta = 0.6$ boost) and positive finite-diamond Sorkin–Johnston vacua for free waves.
- **Why we dropped it:**
  1. **Requires fundamental randomness** (making the points regular immediately breaks relativity) — conflicting directly with our deterministic/mechanical requirement.
  2. **Smooth 4D wave operators fail quantum positivity** (Probe 3 exact theorem: any smooth interior 4D kernel avoiding a $1/z$ pole has $\int_0^\infty \operatorname{Im} g_4(x+i0^+)\,dx = 0$, forcing negative-norm UV ghosts).
  3. **Every attempt to generate stable 3+1D rest mass or hard trapping blew up exponentially** (Probes 3 & 5):
     - Bare scalar mass ($1 + m^2 K_0 = 0$) has an upper-half-plane runaway pole $\operatorname{Im}\omega = +\frac{\sqrt{6}}{4}m^3 - \frac{9}{8\pi}m^5\ln(m^2) + O(m^5)$ (verified in time-domain 4D Volterra: explodes `3.09 -> 540.0`).
     - Chiral left/right Dirac zig-zag ($1 - m^2 z K_0^2 = 0$) **doubles** the runaway rate: $\operatorname{Im}\omega_{\rm zig} = +\frac{\sqrt{6}}{2}m^3 - \frac{6}{\pi}m^5\ln(m^2) + O(m^5)$ (4D chiral Volterra explodes `1.42 -> 86.4`).
     - A repulsive planar mirror wall $V(x) = \lambda\delta(x)$ goes unstable above $\lambda_c = 3.443140$ (Volterra explodes `0.698 -> 1000.9` at $\lambda = 10$).
     - In 4+1D ($d=5$ bulk), finite-moment positive link kernels give the wrong bulk IR law $1/(-z)^{3/2}$ instead of $-1/z$ (not even massless 4+1D single-$k_w$ bulk propagation).
     - Real discrete 3+1D finite diamonds ($T = 6 \to 12$) also show large massive response growth (`0.42 -> 87.80`, `245×` above the global 4D Klein–Gordon bound).

### Path 2 — "Deterministic 3D Quantum Plaquette Medium" (Probes 1, 4, 6) — **ACTIVE SURVIVOR**
- **Physical picture:** One **100% deterministic**, reversible ($U^\dagger U = I$) 3D medium built on a **grid-free** 3D spatial network of edges and **3D triangular faces (plaquettes)** arranged in a **Stealthy Hyperuniform** (or deterministic aperiodic) configuration — disordered up close so there are no x/y/z crystal axes, yet hyper-uniform at long range so waves pass through without scattering.
- **What already works in true 3+1D:**
  1. **Exact determinism & unitarity:** Zero dice rolls in the laws ($U(t) = e^{-i H t}$, norm error `< 1e-15`). Adding real-time randomness destroys ballistic light into diffusion (Probe 4).
  2. **Stable massive particles:** Exact spectral gap $|E| \ge |m|$ with zero runaway poles (Probes 4 & 6).
  3. **3D Fermions from purely bosonic spins (Probe 1):** A 3D Levin–Wen string-net on $T^3$ ($L = 3, 4$) produces exact `-1` 3D Fermi exchange (vs. `+1` toric code) using 3D plaquettes.
  4. **Exact 2-polarization 3D light with zero fake sound wave — WITHOUT a crystal grid (Probe 6):**
     - **Why plaquettes are mandatory in 3D:** Probe 6 proved that *any* isotropic 3D 2-point bond spring ($M(\hat r) = a P_\perp + b P_\parallel$, $a,b \ge 0$) leaks a spurious longitudinal sound wave with $\omega_L^2 / \omega_T^2 = (2a+3b)/(4a+b) \ge 1/2$ ($c_L \ge c_T/\sqrt{2}$).
     - **3D periodic Delaunay plaquettes ($d_1 d_0 = 0$) solve it identically:** Orientable closed $T^3$ manifold ($\chi = 0$, 2 oppositely oriented tets per face), zero longitudinal frequency ($w_L = 4.5\times 10^{-16}$), dynamical Gauss's law preserved to `1.8e-15`, exact isolated **12-mode** lowest transverse photon multiplet ($6$ directions $\times$ $2$ polarizations, spectral gap `1.563`, `min_sv = 0.9618`), and **`59×–61×` better 3D directional isotropy** than a 3D Cubic Yee grid (`0.25% / 0.24%` vs. `14.72%` on `(3,0,0)` vs. `(2,2,1)`).
  5. **Massive scattering suppression in 3D:** Stealthy Hyperuniform ($S(k) \le 1.92\times 10^{-16}$ for $0 < |\mathbf{k}| \le 4.71$) crushes 3D coherent wave dephasing by **`27,059×`** (massless) and **`15,379×`** (massive) compared to 3D Poisson disorder (Probe 6 Section B).
  6. **100% Zero-Randomness 3D Geometry + Unified Light, 3D $1/R$ Charge & Orientation-Invariant Parametric Amplification (Probe 7):**
     - **Zero RNG beats random hyperuniform clouds:** A 100% deterministic 6D $\to$ 3D periodic icosahedral Fibonacci rational approximant (`QC 3/2`, $N=576$, $L=8.3203$, $E=4032$, $F=6912$, `0` RNG, identical canonical periodic tetrahedron sets at tie-breaker `1e-5` vs. `1e-6`, `expm_multiply` eliminated) achieves **`0.195%` (`w`) / `0.075%` (`c_ph`)** 3D directional isotropy (`69.5× / 180.3×` cleaner than matched-$|\mathbf{k}|$ Cubic Yee `13.54%`) AND beats *every* matched-`(N, L, |k|, t)` Stealthy HU and Poisson control in coherent wave survival (`|C(8)|`: `k1 = 0.9917` vs. HU `0.9838–0.9839`; `k3 = 0.7452` vs. HU `0.6870–0.6944`, Poisson `0.4325–0.4902`).
     - **Same operator gives light AND isotropic 3D $1/R$ Coulomb:** Using the **exact same** `(d_0, W_1)` edges as light (with exact $3\times$ 3D spherical-average normalization $W_1 = 3 V_e / l_e^2$ and volume-weighted neutralization $\sum V_v = L^3$), the non-circular generalized Mellin–Ewald fit gives $p^* = -1.0421$ ($\beta^* = 1.9579$), $\epsilon_{\rm eff} = 0.9742$ (`0.9798` on zero-background neutral dipoles), `2.33%` genuine pointwise relative RMS (beating HU `2.92%` and Poisson `5.26%`), and **`0.38%` vs. `6.00%` (`15.8×` better than Cubic)** directional Coulomb bias on the radius-controlled $r \in [2.90, 3.10]$ shell (`Cubic` exact $r = 3.0000$, `(3,0,0)` vs. `(2,2,1)`).
     - **Orientation-invariant symplectic parametric amplification (classical toy, not QED):** A positive-stiffness, globally bounded ($H \ge 0$), separable Hamiltonian with $\frac{1}{2}\sum_e \psi_{D,e}^2(1 + \epsilon_c \tanh(\alpha s_e^2))$ has zero static tachyonic buckling, exact edge-flip (`1,344` edges) + vertex-relabel (`576` vertices) invariance (`2.8e-17` / `1.3e-18`), exact pointwise local Gauss identity (`6.7e-15` over all 17 runs including return leg), exact 2nd-order Verlet scaling (`4.00 / 4.00` full & $s$-sector), 4-vector time-reversibility (`4.7e-14`), and **`20,189×` finite-time two-sided parametric amplification** at fixed spatial wave `k2` (`Om=0.20w2: 1.70×`, `0.72w2: 20,189×`, `1.25w2: 1.09×`) and fixed gap (`k1: 1.18×`, `k2: 20,189×`, `k3: 1.08×`), with `26.8%` of peak polarization in the charge-carrying subspace $\operatorname{im}(G)$.
- **The ONE key open frontier on Path 2:** A static 3D mesh selects a quiet **rest frame** by construction, producing a small isotropic UV wave-speed downturn at short wavelengths (`c_ph: 0.982 -> 0.925` on `QC 3/2`). Relativity (Lorentz symmetry) in this picture must be **emergent at long wavelengths** for moving bound states and observers made of the medium itself.

### The Unified Single-Medium Hypothesis (One Medium, Four Behaviors)
All four forces appear as different mechanical modes of the **same** 3D edges and triangular plaquettes:
- **Light:** Closed, divergence-free transverse waves circulating on edges and triangular faces ($\operatorname{div}\mathbf{E} = 0$, exact 2 polarizations).
- **Electric charge & pair creation ($\gamma + \gamma \to e^- + e^+$):** Open ends of those same flux lines ($\operatorname{div}\mathbf{E} = \pm q$). Colliding high-energy closed waves locally snap a link, tearing one loop into two opposite open ends ($+q, -q$) with an automatic $1/R^2$ field.
- **Magnetism:** Moving or circulating charge ends twisting the triangular face fluxes ($B = d_1 E$).
- **Gravity (0PN free fall & light bending — core paper priority):** A localized massive wave-packet/defect locally loads or softens the surrounding plaquette stiffness, creating a $1/r$ wave-speed dip $c(\mathbf{x}) = c_0(1 - \alpha/r)$ that bends light *and* pulls every other trapped massive wave-packet downhill with universal $1/r^2$ free fall ($\mathbf{F} \propto -\nabla c(\mathbf{x})$).

---

## 3. Verified Probe Ledger (Probes 1–7)

| Probe | Dim | Commit | Script | Guarded Result | Codex Audit Record & Exact Scope |
|---|---|---|---|---|---|
| **Probe 1** | **3+1D** | `b20431f3a` | [`probe_string_net_fermion.py`](utils/probe_string_net_fermion.py) | `15/15 PASS` (`0.78s`) | [`audit_probe1_r1.md`](reviews/audit_probe1_r1.md) $\to$ [`audit_probe1_r2.md`](reviews/audit_probe1_r2.md): all 5 calculations passed `R2`; remaining comment/label polish applied in `b20431f3a`. |
| **Probe 2** | **3+1D** + 1+1D | `b20431f3a` | [`probe_frame_free_causal.py`](utils/probe_frame_free_causal.py) | `14/14 PASS` (`32.54s`) | [`audit_probe2_r1.md`](reviews/audit_probe2_r1.md) $\to$ [`audit_probe2_r2.md`](reviews/audit_probe2_r2.md): all core math passed `R2`; remaining comment polish + exact `Re(y)<-400` cut jump applied in `b20431f3a`. |
| **Probe 3** | **3+1D** + 1+1D | `7d2aa6c65` | [`probe_causal_propagator_sj.py`](utils/probe_causal_propagator_sj.py) | `8/8 PASS` (`8.53s`) | [`audit_probe3_r1.md`](reviews/audit_probe3_r1.md) $\to$ [`audit_probe3_r2.md`](reviews/audit_probe3_r2.md): all numerical/math fixes passed `R2`; remaining comment polish applied & verified in `probe3_5`. |
| **Probe 4** | 2+1D (+ 1+1D coin) | `7d2aa6c65` | [`probe_disordered_unitary_net.py`](utils/probe_disordered_unitary_net.py) | `5/5 PASS` (`10.68s`) | [`audit_probe4_r1.md`](reviews/audit_probe4_r1.md) $\to$ [`audit_probe4_r2.md`](reviews/audit_probe4_r2.md): all core fixes passed `R2`; null-mode guard `lam > 1e-12` + 2 labels applied & verified in `probe4_3`. *(2D spatial prototype; superseded in 3D by Probe 6.)* |
| **Probe 5** | **3+1D** + **4+1D** | `88beda84c` | [`probe_3d_massless_causal_mass.py`](utils/probe_3d_massless_causal_mass.py) | `7/7 PASS` (`63.63s`) | [`audit_probe5_r1.md`](reviews/audit_probe5_r1.md) $\to$ [`audit_probe5_r2.md`](reviews/audit_probe5_r2.md) $\to$ [`audit_probe5_r3.md`](reviews/audit_probe5_r3.md): `R3` confirmed *"Both Major fixes pass. Two field labels still need revision. I found no numerical regression in the requested scope."* Both labels applied and refreshed in `probe5_9`. |
| **Probe 6** | **3+1D** | `88beda84c` | [`probe_3d_hyperuniform_unitary.py`](utils/probe_3d_hyperuniform_unitary.py) | `5/5 PASS` (`170.26s`) | [`audit_probe6_r1.md`](reviews/audit_probe6_r1.md) $\to$ [`audit_probe6_r2.md`](reviews/audit_probe6_r2.md) $\to$ [`audit_probe6_r3.md`](reviews/audit_probe6_r3.md): literal **`SCOPED CLEAR`** for the Probe 6 working-tree files and sampled preparations. |
| **Probe 7** | **3+1D** | *(this commit)* | [`probe_3d_quasicrystal_light_charge.py`](utils/probe_3d_quasicrystal_light_charge.py) | `4/4 PASS` (`196.44s`) | [`audit_probe7_r1.md`](reviews/audit_probe7_r1.md) (`BLOCKED`) $\to$ [`audit_probe7_r2.md`](reviews/audit_probe7_r2.md) (`NEEDS REVISION`) $\to$ [`audit_probe7_r3.md`](reviews/audit_probe7_r3.md) (`NEEDS REVISION` — literal: *"All requested executable predicates and saved numerical checks clear, including the T=20 and T=45 snapshots. All three wording items specifically named in R2 also clear. Item 2 remains open on scientific wording. I found no numerical regression within the reviewed scope."*). Remaining comment/label wording polish applied & refreshed in guarded `probe7_7` (`4/4 PASS`, `0` stderr, `0` AST asserts). |

---

## 4. Next-Step Roadmap (Probes 8–9 on Path 2)

1. ~~**Probe 7 (COMPLETE)**~~ — Zero-Randomness 3D Periodic Icosahedral Approximant (`QC 2/1` & `QC 3/2`) + Unified 2-Polarization Light & Non-Circular 3D $1/R$ Coulomb + Orientation-Invariant Symplectic Parametric Amplification.
2. **Probe 8 (NEXT — 0PN Gravity / Core Paper Priority) — Mechanical Free Fall on a Stiffness-Loaded 3D Quasicrystal Plaquette Web:**
   - Test whether a local tension/elastic conservation law in the deterministic `QC 3/2` 3D plaquette web generates a $1/r$ wave-speed dip $c(\mathbf{x})$ around a localized massive excitation, and verify whether a second localized massive wave-packet accelerates downhill with universal $1/r^2$ free fall (same sign for $+q$, $-q$, and neutral bound states) alongside gravitational light bending.
3. **Probe 9 — Emergent Relativity (Moving Bound Packets & UV Dispersion Bounds):**
   - Test whether moving localized bound wave-packets in the deterministic 3D quasicrystal medium share the exact same limiting speed $c$ as transverse light, exhibit length contraction / time dilation at long wavelengths, and quantify how strongly the UV rest-frame slowdown is suppressed at low $k$.
