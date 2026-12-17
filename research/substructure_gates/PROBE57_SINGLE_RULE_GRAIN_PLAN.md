# Probe 57 Plan — Single-Rule Discrete Grain Unification (`Open Seam S02`)

**Date:** 16 December 2026  
**Baseline:** `V2B_ZeroEps_AsymLocked` continuum comparison case locked at `d459bf9c5` (Stage C2 `v3`), `0791b673b` (Probe 55 `v3`), and `9b6361bc8` (Probe 56 / `M-G3` `v4`).  
**Design Basis:** Incorporates the independent physics design review of `single_rule_grain_unification_review_brief.md` and independent local execution of `Probe57_checks.py` (`python3 -B -W error`, all algebraic and synthetic controls passed to `<= 1e-11..1e-17`).

---

## 1. Strategic Decision: Two-Stage Gated Execution (`P57A` Before `P57B`)

Do **not** launch a combined 5D Einstein–scalar BVP or large-scale 5D compact-$U(1)$ Monte Carlo before screening frozen microscopic actions against exact algebraic and pre-BVP excursion bounds:

- **Stage 1 (`Probe 57A` — Preflight Falsification & Bare-Response Screening):** Fast, rigorous, zero-shortcut test of a frozen list of explicit microscopic grain actions (`strict single-multiplet`, `diagnostic signed-mass deformations`, `higher-derivative R_2 trial`, `separately priced relaxations`, and `mandatory must-fail controls`). Produces one scored decision row per candidate with primary rejection statistic $\mathcal R = d_I^2 / [3 W_{\max}(k_- + k_+)]$.
- **Stage 2 (`Probe 57B` — Conditional Dynamical Compact-$U(1)$ Pilot, Connected Feedback, & Coupled Wall):** Executed **only** for candidates that clear `P57A` (`LCB(R) < 1`, $K_E(0) > 0$, non-empty contact interval, positive bulk gaps, and compatible vacuum depth). If every strict candidate fails `P57A`, report the exact conflicting inequalities and relax one explicitly priced assumption at a time.

Preserve `Probe 56` (`V2B_ZeroEps_AsymLocked`) as the immutable continuum reference case, keeping 4D flatness (`E01`), localized 4D gravity ($\gamma \to 1$), two separated chiral fermion faces, a normalizable massless 4D photon, and sub-cutoff optical non-birefringence as separately scored objectives.

---

## 2. Exact Microscopic Action & Conventions (Frozen for `P57A`)

On $N$ deterministic SHA-256 counter-mode random geometric graph (RGG) points $\{x_i\}_{i=1}^N \subset \mathbb{T}^5$ (proper volume $\mathcal V = L^5$, zero RNG imports, Gaussian kernel $K_{ij} = (1-\delta_{ij})\exp(-d_g^2(i,j)/(2\ell^2))$, degree $d_i = \sum_j K_{ij}$, normalized weights $W_{ij} = K_{ij}/\sqrt{d_i d_j}$):

- **Shared `Spin(5) x U(1)` link transport** included identically in $L_{\rm sc} = \frac{2}{\ell^2}(I - W)$, the anti-Hermitian kinetic Dirac operator $D$ ($D^\dagger = -D$), and the positive semidefinite Wilson operator $R = \frac{r_W}{\ell}(I - W_{\rm sp}) \succeq 0$.
- **Standard Dirac operator (`Option 3A`, signed Wilson):**
  $$H(\sigma) = D + R + \mathsf m(\sigma), \qquad Q(\sigma) = H^\dagger H = -D^2 + R^2 + [R, D] + \mathsf m^2 + \{R, \mathsf m\} + [\mathsf m, D].$$
  (The homogeneous identity $Q(m) - Q_{50}(m) = 2 m R$ is used only on homogeneous backgrounds; nonuniform walls always use the exact full $Q(\sigma)$.)
- **Bosonic operator:** $B(\sigma) = L_{\rm sc} + x_B(\sigma)$ ($x_B = m_B^2$ in dimensionful units).
- **Total parity-even Euclidean action** (statistical weight $e^{-S}$ uses the total action, not density; $\sum_i v_i = \mathcal V$):
  $$S = S_{\rm contact} + S_{\rm norm} + N_{\rm mult}\left[2\operatorname{Tr}\phi(B) - \tfrac{1}{2}\operatorname{Tr}\phi(Q)\right], \qquad S_{\rm contact} = \sum_i \frac{v_i\,\sigma_i^2}{2g},$$
  evaluated under both increasing concave regulators $\phi_{\rm log}(x) = \ln(x/c)$ and $\phi_{K_0}(x) = -2 K_0(2 a \sqrt x)$. Record explicitly how $g$ scales with $N_{\rm mult}$ and how $S_{\rm norm}$ fixes $V_J(0) = 0$ (raw $L(0)$ reported alongside subtracted differences; no selective subtraction of a "degenerate" sea).
- **Scope note:** Both $\frac{1}{2}\operatorname{Tr}\ln(H^\dagger H)$ and $\operatorname{Tr}K_0(\sqrt Q)$ are phase-blind and test the parity-even real-magnitude sector; the odd-dimensional fermion determinant phase and anomaly inflow remain tracked separately before claiming a full chiral quantum theory.

---

## 3. Hard Mathematical Obstructions & Pre-BVP Rejection Criteria Locked Into `P57A`

Every candidate row in `P57A` must be scored against seven exact pre-BVP criteria (each proved symbolically in `P57A.1`):

1. **Cauchy–Schwarz Canonical-Excursion Bound (`Eq. 1`, Primary Statistic $\mathcal R$):**
   With $M = M_{5,0}^3$, $F > 0$, $U = V_J / F^{5/3}$, $K_E = K_J/F + \frac{4M}{3}(\partial_\sigma \ln F)^2 > 0$, $d\chi = \sqrt{K_E}\,d\sigma$, and $\ell_s \equiv 2/(k_- + k_+)$:
   $$d_I^2 \equiv \left(\int_I \sqrt{\frac{K_E}{M}}\,|d\sigma|\right)^2 \le 3 W (k_- + k_+) = \frac{6 W}{\ell_s}, \qquad \mathcal R \equiv \frac{d_I^2}{3 W_{\max}(k_- + k_+)}.$$
   A lower confidence bound $\mathrm{LCB}(\mathcal R) > 1$ rejects the specified wall before any BVP shoot. Secondary check (when $K_J \ge 0$): $\mathrm{TV}_I(\ln F) \le \frac{3}{2}\sqrt{W(k_- + k_+)}$.
   - *Continuum common-mass benchmark (`Eq. 3`):* $d\chi^2/M = [\frac{13}{16} + \frac{4}{3}(p - \frac{5}{8})^2](d\ln Z_J)^2 \implies \ell_s/W \le 96/[13\,\mathrm{TV}_I(\ln Z_J)^2]$. A twofold bare Maxwell drop on each side caps $\ell_s/W \le 3.843$; reaching $\ell_s/W = 394.8$ restricts each face to retain $\ge 93.39\%$ of core $Z_J$ (a $\le 6.61\%$ bare contrast). With inert neutrals of fraction $1-f$, reaching $b=0.5$ at $\ell_s/W = 394.8$ requires $f \le 0.02215$, while retaining $F_-/F_+ = 1.0833$ requires $f \ge 0.07689$ (empty intersection — proving a new single-rule wall must either amplify a small bare $Z_J$ contrast via a gauge phase transition, accept a different hierarchy/asymmetry, or use a responsive neutral sector).
2. **Tension–Vacuum Depth Inequality (`Eq. 2`):**
   For a monotone complete wall with $\delta = \int_{\sigma_-}^{\sigma_+}\sqrt{K_E/M}\,d\sigma$, $B_* = \max U \ge 0$, $J_* = \max(-U_-, -U_+)$, and $r = k_{\min}/k_{\max}$:
   $$\frac{J_*}{B_* + J_*} \le \frac{4\delta^2}{3(1 + r)^2}.$$
   For soft collective scaling $\delta = O(u)$ and barrier $B_* = O(N\Lambda^5 u^4)$, the deeper vacuum must satisfy $J_* \lesssim O(N\Lambda^5 u^6)$ (so $k_{\max} \lesssim \Lambda u^3$).
3. **One-Curve Positive-Contact Scan (`Eq. 4`):**
   With homogeneous loop density $L(\sigma)$, $c = 1/(2g) > 0$, $h(\sigma) = [L(0) - L(\sigma)]/\sigma^2$, and $h_0 = -L''(0)/2$:
   $$\max(0, h_0) < c < \min\left\{\sup_{\sigma < 0} h,\ \sup_{\sigma > 0} h\right\}.$$
   Empty interval rejects every $g > 0$ at once. Paired common-spectrum affine ramps $x_j + a\sigma^2, x_j + b\sigma^2$ ($a, b \ge 0$) fail `Eq. 4` identically.
4. **3A Wilson Sign-Positivity Obstruction:**
   Since $Q(m) - Q(m_c) = (m - m_c)[2R + (m + m_c)I]$ and $R \succeq 0$, any path with $m_c > 0$, $-m_c \le m(\sigma) \le m_c$, and $x_B(\sigma) \ge x_B(0)$ obeys $V_J(\sigma) - V_J(0) \ge c\sigma^2 \ge 0$ (and $Q(+m) - Q(-m) = 4 m R \succeq 0$, giving odd bias $V_F(-m) - V_F(+m) > 0$). Escaping this requires pushing negative endpoints past $-m_c$ (while remaining inside the intended Wilson topological sector without spurious branch closure) or relaxing $x_B(\sigma) \ge x_B(0)$.
5. **Exact Core Regularity ($K_E(0) > 0$) & Finite-Graph Tadpole Identity:**
   Any candidate with $m'(0) = x_B'(0) = 0$ in local mass slots has purely onsite diagonal second variation, giving $\Pi(q) - \Pi(0) \equiv 0 \implies K_J(0) = K_E(0) = 0$ identically (excluding smooth zero-lift crossings with $A'(0) \neq 0, \sigma'(0) \neq 0$). Enabling $m'(0) \neq 0$ at a central extremum requires balancing the exact tadpole relation:
   $$2 x_B'(0)\operatorname{Tr}\phi'(B_c) = m'(0)\operatorname{Tr}\bigl[\phi'(Q_c)(R + m_c I)\bigr].$$
6. **Dirac Homotopy No-Go & Bulk/Face Spectral Gaps:**
   Any local linear family $H(m) = H_0 + m B$ satisfying $H^\dagger H = H_0^\dagger H_0 + m^2 I$ identically stays gapped along $H_s = s H_0 + m B$ ($0 \le s \le 1$) and cannot change bulk topological winding across $m = 0$. Therefore `Option 3A` ($H = D + R + \mathsf m$) is standard everywhere, with repaired `3B` ($\widehat H = I\otimes D + \tau_3\otimes R + \tau_1\otimes \mathsf m$) kept strictly as a gapped mirror control. Note also that the smooth Gaussian reference changes symbol degree between $m = 0$ and $m = -r_W/\ell$ (not $-2 r_W/\ell$); `P57A` must scan singular gaps across all periodic boundary twists to locate actual finite-RGG critical masses.
7. **Euclidean Optical Quartic Discriminator & Simple-Area Obstruction:**
   For tangential fields $\mathcal F_{12} = f, \mathcal F_{34} = g$, single-cone non-birefringence ($b = 4a$) requires $C_{40} = C_{04}$, $C_{22} = -2 C_{40}$, and $[t^4] S_E(t, \pm t) = 0$ with $C_{40} \neq 0$ measured separately. Simple-area 3-/4-hop loop truncations give $\langle\Phi^4\rangle = \frac{A^4}{15}(f^4 + f^2 g^2 + g^4) \implies C_{22} = +C_{40}$, failing the single-cone test; full determinant evaluation is mandatory.

---

## 4. Frozen Candidate Bench for `Probe 57A`

Every candidate freezes its mass maps, physical field interval, regulator, $r_W$, charge assignments, vacuum normalization, and pricing tier up front:

| ID | Tier / Declared Cost | Frozen Operator & Mass Maps ($s = \sigma/S$) | Purpose / Expected Behavior |
|---|---|---|---|
| **`C0a_EvenSlots_Ctrl`** | Must-fail control | 3A, $m(s)=m_c(1-2s^2)$, $x_B(s)=m_c^2 + \alpha s^2$, single contact $c>0$ | Must fail BOTH $K_E(0)=0$ and Wilson positivity $V_J(\sigma)-V_J(0)\ge c\sigma^2$ on $|s|\le 1$. |
| **`C0b_PairedAffine_Ctrl`** | Must-fail control | Common spectrum, $x_B = x_0 + a\sigma^2$, $x_F = x_0 + b\sigma^2$ ($a,b\ge 0$) | Must yield empty contact interval `Eq. 4` for all $c>0$. |
| **`C0c_Repaired3B_Ctrl`** | Must-fail chiral control | $\widehat H = I\otimes D + \tau_3\otimes R + \tau_1\otimes\mathsf m$ | Verifies $2\times Q_{50}$ bulk isospectrality AND contracting-homotopy gap obstruction (`0.118034` on 1D chain). |
| **`C1_Strict_SignedLinear`** | Strict single-multiplet (1 contact + 1 tadpole calibration) | 3A, $m(s)=m_c + y s$, $x_B(s)=x_{Bc} + b s + d s^2$ ($b/y$ calibrated once on calibration seeds) | Strictest linear Yukawa test: checks $K_E(0)>0$, `Eq. 4`, `Eq. 2`, $\mathcal R$, and single-face wall (honestly scoring 1 crossing vs. 2-face bilayer). |
| **`C2_Diag_TwoCross_3A`** | Diagnostic deformation (nonlinear Yukawa + 1 tadpole calibration) | 3A, $m(s)=m_c + y s - a s^2$, $x_B(s)=x_{Bc} + b s + d s^2$ ($2m_c+|y|<a<m_c+r_W/\ell-|y|$, $d>b^2/(4x_{Bc})$) | Tests two-face negative-endpoint escape from §3.2 with $K_E(0)>0$; checks out-of-sample tadpole residual, `Eq. 4`, `Eq. 2`, $\mathcal R$, and optical quartic. |
| **`C3_Diag_TwoCross_R2`** | Diagnostic deformation (higher-derivative Wilson $R_2$) | Same maps as `C2` with $R_2 = (r_W/\ell)(I - W_{\rm sp})^2$ everywhere | Tests whether $O(p^4)$ Wilson removes $O(p^2)$ $Z_{\rm kin}$ shift while preserving wall zero modes, locality, and IR $K_J>0$. |
| **`C4_Relax_NeutralCharged`** | Priced relaxation (charged fraction $f$ + neutral sector) | Charged `C2` (fraction $f$) + neutral `n_s=2n_f` sector (inert vs. weakly coupled) | Maps exact $(f, \Delta\ln Z_J, \ell_s/W)$ survivor boundary against §2.4's no-overlap bound (`0.02215` vs `0.07689`). |
| **`C5_Relax_TreeKinetic`** | Priced relaxation (explicit microscopic $\sigma$ hopping) | Adds declared tree gradient $\frac{1}{2}K_{\rm bare}\sum W_{ij}(\sigma_i-\sigma_j)^2$ on identical RGG links | Measures explicitly how an independent microscopic order-field kinetic rule relaxes `Eq. 1`/`Eq. 2` vs. pure loop-induced $K_J$. |

---

## 5. `Probe 57A` Numerical Methodology & Guardrails

1. **Exact Diagonal-Cancelling $K_J(\sigma)$ Estimator (No Geometry Remap!):**
   Freeze sites, edges, volumes, transport, regulator, and background links. Define $G = S/\mathcal V$ and
   $$\Pi(q) - \Pi(0) = D_c^2 G + D_s^2 G - D_{\bf 1}^2 G = \sum_{ij} G_{,ij}\bigl[\cos(q\cdot(x_i - x_j)) - 1\bigr] = K_J q^2 + O(q^4),$$
   cancelling all onsite diagonal contact terms identically on every realization. Compute via one eigensystem per homogeneous background using the exact divided-difference formula $(\operatorname{Tr}\phi(A))'' = \operatorname{Tr}[\phi'(A)A''] + \sum_{ij}\phi'^{[1]}(\lambda_i,\lambda_j)|A'_{ij}|^2$, cross-checked against paired central finite differences with step halving.
   - **Critical IR-sign check (flagged by `Probe57_checks.py`):** Because $Q' = \{R+m, Y\} + [Y, D]$ has competing negative scalar-like and positive commutator contributions for fermions (producing `-1.88e-4` on `K0` at UV $q\ell = 1.36$ when $x_B' = 0$), measure $\Pi(q) - \Pi(0)$ across multiple directions and wavelengths with a free $q^4$ fit at fixed density and $\ell$ as $L$ grows (plus separate resolution check), explicitly verifying a stable small-$q$ local regime and reporting whether IR $K_J > 0$ under both `log` and `K0`!
2. **Linked Same-Seed Measurements:** On identical seeds measure $V_J(\sigma)$, $K_J(\sigma)$, $M F(\sigma)$ (using Probe 50/53/55 `remap_z` + $H_{tt}$ controls), bare $Z_J(\sigma)$ (exact Peierls covariance), boundary-twist bulk singular gaps, and optical quartic $(C_{40}, C_{22}, C_{04}, [t^4] S_E(t, \pm t))$ (full determinant vs. short-loop truncation).
3. **Engineering & Audit Hygiene:** `scripts/s11c_guarded_run.py` (`0` swap, no deadlines), `python3 -B -W error`, `0` AST asserts, `0` direct RNG, bit-exact two-run determinism, strict standalone `--validate-only` validator, and blind read-only `gpt-6.3-astra` audit.

---

## 6. Stage 2 (`Probe 57B`) Roadmap — Strictly Conditional on `P57A` Survivors

Only if at least one candidate row clears `P57A` (with `LCB(R) < 1`, $K_E(0) > 0$, non-empty `Eq. 4`, positive bulk gaps, and verified IR $K_J > 0$):
1. **Periodic Oriented 5D Delaunay Simplicial Complex:** Primitive edges carry Haar-integrated compact links $U_e = e^{i a_e}$ (restricted hops or fixed reversal-consistent paths); triangles carry $\bar f \in (-\pi, \pi]$; tetrahedra carry quantized monopole charges $dn$ dual to closed 2D surfaces ($d^2 n = 0$).
2. **Homogeneous Phase-Window Search:** Test homogeneous core and both exterior ensembles at identical microscopic parameters across $n$ and 3+ linear sizes (cold/hot starts, autocorrelation, action jump, susceptibility peak, barrier scaling) to determine whether an integer multiplicity satisfies $n_c(\text{core}) < n < \min(n_c(-), n_c(+))$.
3. **Connected Gauge Feedback Back Into `P57A`:** Evaluate connected $\mathcal V G_{\mathrm{dyn},ij} = \langle S_{,ij}\rangle - \mathrm{Cov}(S_{,i}, S_{,j})$, integrated free-energy shifts $\int\langle\partial_\sigma S\rangle/\mathcal V$, and connected metric stiffness, then **rerun `Eq. 1`, `Eq. 2`, `Eq. 4`, and flatness shooting** before claiming a wall.
4. **Inhomogeneous Film Photon, Fermion, Optical, & Gravity Verification:**
   - Measure the gauge-invariant connected transverse field-strength correlator difference $\Delta_{ab}(q) = \langle F^a_{12} F^b_{12}\rangle_c(q\hat e_1) - \langle F^a_{12} F^b_{12}\rangle_c(q\hat e_3)$ (large $L_w$ before $q \to 0$, avoiding Haar-invariant vanishing derivatives and finite-$L_w$ fake zero modes), contrasting against `2B` warped logarithmic leakage ($1/[r\ln r]$) and `2C` electric Proca/Higgs zero-mode kill.
   - Verify separated signed chiral wall modes without unwanted mirrors, full-mode optical quartic with scalar/metric exchange, and rerun the **Probe 56 conserved-source $\gamma \to 1$ check** on the self-consistent grain-derived wall.
