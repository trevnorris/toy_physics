# Baseline Plan: Symptom-First Root-Cause Diagnostic Workbench (`research/substructure_gates/utils/`)

**Date:** 8 December 2026  
**Version:** `Baseline v1.0` — Permanent non-Standard-Model exploratory baseline plan incorporating all mathematical, experimental, and control fixes verified by Claude Opus 5.5 (High) and prior blind Codex reviews.  
**Status:** Locked baseline plan — `research/substructure_gates/utils/` will be populated one concrete non-SM pilot at a time upon user go-ahead.  
**Context:** Continuation of the 4D `(x, y, z, w)` brane/bulk substructure program ([`MASTER_LEDGER.md`](MASTER_LEDGER.md)).

---

## 1. Mission & Core Physical Premise

Across Gates 1–3 and Test A vs. C, killing naive condensed-matter shortcuts left a bolted-together stack (dual-Meissner slab + `U(3)` links + 4+1D bulk spinors + induced spin-2 gravity) that addresses each experimental sector with a separate Standard Model / GR module — treating symptoms one pill at a time rather than finding the underlying physical cause.

> **Core Tagline:** *All forces and particle species are downstream manifestations ("symptoms") of lower-level physics — they are not fundamental inputs.*

### Non-Negotiable Physical Axioms
1. **4D spatial arena `(x, y, z, w)`:** A 3D ordered brane embedded in a 4D disordered coherent bulk.
2. **Fundamentally relativistic:** Each constituent particle of the brane carries its own local proper time (no preferred Newtonian rest frame or global external clock).
3. **Fundamentally quantum at the bottom:** Continuous fields, classical waves, and smooth spacetime geometry are higher-order collective manifestations of an underlying quantum substrate.
4. **No Standard Model imports as axioms:** Candidate lower-level models specify *only* microscopic mechanical/quantum substrate rules (local proper-time updates, discrete quantum networks, integer-charge topological/wave lattices, cavity/soliton dynamics). Never import $SU(3)$, $U(1)_{\rm EM}$, Dirac quarks, Higgs doublets, or the Einstein–Hilbert action by hand to "explain" them.

### What `research/substructure_gates/utils/` Is For
Build a lean, modular set of **virtual diagnostic utilities** inside `research/substructure_gates/utils/` (keeping the entire substructure & symptom-root-cause program self-contained in one folder) that let us:
1. View nature strictly through **raw, calibrated experimental observables** (stripped of Standard Model / GR field ontology),
2. Drop genuinely **lower-level non-SM physical mechanisms** into mathematically verified virtual detectors (dispersion/causality, elastic & inclusive scattering, rotation/exchange/fractionalization, propagation & sourced gravity), and
3. Poke the symptoms systematically from below to find **shared root causes** ("hips out of alignment $\rightarrow$ headache") and falsify mechanisms cleanly and fast.

---

## 2. Anti-Smuggling & Scientific Integrity Rules

1. **Three-Level Separation of Data vs. Interpretation:**
   - **Level 0 (Calibrated Experimental Measurement):** Actual measured quantities with primary dataset citations, units, kinematic/spatial domains, published uncertainties/confidence intervals, and explicit extraction assumptions. Never put theoretical ratios (`5/18`, `2, 10/3, 11/3`, `9×`, `R → 0`, `0.90 GeV⁻²`), unconditional "empty gaps", or exact mode counts into experimental pass criteria.
   - **Level 1 (Model-Independent Structural Constraint):** Mathematical theorems proven directly from kinematics, conservation, or symmetry hypotheses (e.g., $E=J\omega$ + gravitational redshift $\implies \gamma_{\rm eff}=1-2f$, which Level-0 Cassini data then uses to bound $f$; Weinberg–Witten; Nielsen–Ninomiya; LSM/Oshikawa/Hastings; Pauli spin–statistics), always stated with their exact hypotheses.
   - **Level 2 (Standard Model / GR Interpretation):** Quarantined strictly as *one reference explanation*, never imposed on candidate models.
2. **Three-State Verdict Rule (`pass`, `fail`, `undetermined`):**
   Every evaluation returns `"pass"`, `"fail"`, or `"undetermined"` (kept separate from run-validity metadata `run_valid`). Missing physical sectors, missing detector response maps, uncalibrated scales, inaccessible kinematics, nonfinite masses/estimates, or unresolved limits **must** return `"undetermined"` — never a false `"pass"` or `"fail"`.
3. **Lean Incremental Engineering (No Upfront Boilerplate):**
   - **No** abstract `coupling_map.py` hitting-set engine, empty adapter class hierarchy, or monolithic central runner built upfront.
   - Build **one concrete pilot at a time** inside `research/substructure_gates/utils/`; promote shared helpers only once a second real pilot actually reuses them.
4. **Controls First, Focused Audits Second:**
   - Every probe ships with exact analytic positive and negative controls (catching every false-positive bug identified in Codex R1–R4).
   - **Review discipline:** Use blind Codex audits strictly as **targeted post-implementation bug audits on actual code & numerical results** (like Gates 1–3), not open-ended multi-round pre-coding specification loops.
5. **Repo & Execution Hygiene (`AGENTS.md`):**
   - Pure `numpy`/`scipy`/`sympy`/`mpmath`, `0` AST `assert` statements, deterministic RNG seeds.
   - All computational runs executed through `scripts/s11c_guarded_run.py` (`0` swap, no wall-clock/CPU/inactivity deadlines).
   - Preserve `research/substructure_gates/`, Papers 1–6B, Stages 1A–1E / B1–B3 / A1–A3b / M1.1–M1e, paused `R4`, and blind `R3` untouched. Never commit `_scratch/` process files; never push.

---

## 3. Experimental Data & Clue Documents (Kept Separate From This Plan)

All primary experimental symptom tables, cross-sector structural symmetries, and miscellaneous physics clues live in dedicated research documents rather than inside this methodology plan, so new observations can be added freely without churning the plan:

- **Primary Raw Symptoms, Symmetries & Clues:** [`RAW_SYMPTOMS_AND_SYMMETRIES.md`](RAW_SYMPTOMS_AND_SYMMETRIES.md) (6-sector label-free primary dataset dossier, cross-sector structural symmetries, and matter–light pair-creation clues).
- **Locked Status & Killed-Mechanism Map:** [`MASTER_LEDGER.md`](MASTER_LEDGER.md) (Tiers 1–4 across Gates 1–3 and prior stages).

---

## 4. Mathematically Verified Diagnostic Probes (Built Incrementally in `research/substructure_gates/utils/`)

Each probe below is built **only when an active pilot requires it**, keeping the codebase lean while permanently locking in every mathematical correction and mandatory control verified in Codex R1–R4:

### Probe 1 — Wave Propagation, Causality & Interacting Lorentz Protection (`dispersion`)
- **What it measures:** Physical poles, little-group irreps (including cubic double little groups on a lattice), directional group/phase velocities, complex-$\omega$ instabilities, static interaction $V(R)$ (via force/potential differences so additive constants cancel), and **interacting 1-loop relative pole-speed shifts** (never equating a tuned free cone with Lorentz protection!).
- **Locked mathematical rules:**
  - Pole residues of $G = K^{-1}$ computed via $1 / [u^\dagger (\partial_\omega K) u]$ (for non-Hermitian pencils, $1 / [v^\dagger (\partial_\omega K) u]$ using left and right null vectors), explicitly stating the variable ($s = \omega^2 - k^2$ vs. positive frequency $\omega$ at $k \neq 0$).
  - Complex-$\omega$ instability checks use certified contour winding + root residual (not real-axis scanning alone).
  - Any bare pole-speed calibration at $g = 0$ must match the **actual on-shell rest-pole curvature** $c_{\rm pole}^2 = \lim_{\mathbf{p}\to 0} [E_{\rm pole}^2(\mathbf{p}) - E_{\rm pole}^2(\mathbf{0})]/\mathbf{p}^2$ (accounting for lattice mass-curvature cross terms such as Wilson $1 + r_W m a$!), and interacting shifts must be extracted at the physical on-shell pole (keeping all scalar self-energy derivatives and explicit vacuum/mass renormalization, with exact Euclidean/Minkowski signs verified).
  - Unsubtracted dual-geometry quadrature on a lattice Brillouin zone (e.g., log-radial inner sphere + exact 3-pyramid outer shell vs. bijective 3D $\sinh$-stretched Cartesian cube, using nested Clenshaw–Curtis levels $2^\ell + 1 \to 2^{\ell+1} + 1$ nodes) cross-checked by signed-real-momentum finite differences on the full reflected BZ — **never** subtracting a continuum integrand on a finite cube without restoring boundary surface terms!
  - For discrete-time unitary QCA models, explicitly specify coin/shift matrices, $U^\dagger U = I$, causal neighborhood in a stated norm, many-body Hilbert space, interaction gate position, occupations, and Floquet thresholds.
  - For Lorentz-invariant causal-set operators $B_\rho$ (Aslanbeigi–Saravani–Sorkin 2014), cleanly separate **(i) classical retarded runaway stability** (positively-oriented keyhole contour around the positive-real-$z$ cut with clockwise $|z|=\delta_0$ endpoint loop contributing $-1$ for $\tilde g(z) \sim z$) from **(ii) quantum spectral positivity** (cut discontinuity sign) and **(iii) interacting loops**.
- **Locked controls:** Covariant null control (`C0`), independent nonzero analytic rescaled-speed control (`C1`, leaving the target model blinded!), momentum-dependent exchange-symmetric lattice null (`C_sym`), ghost-residue trap (`C2`: $K = s - s^2/M^2$ with residues $\pm 1$ in $s$ and $\pm 1/(2\omega)$ in $\omega$ at $k \neq 0$), and tachyon UHP trap (`C3`: $K = \omega^2 + \mu^2$, winding `+1` + root localization at $+i\mu$).

### Probe 2 — Virtual Elastic, Inclusive DIS & Excitation-Ladder Spectrometer (`scattering`)
- **What it measures:** Drops *any* non-SM bound composite particle (cavity standing wave, topological soliton, fractionalized lattice cluster — **zero quarks assumed**) into virtual elastic, high-$Q^2$ inclusive, and spectroscopy detectors.
- **Locked mathematical rules:**
  - Positive-energy inclusive hadronic tensor computed from the **operator** spectral discontinuity ($v_a = J^a(\mathbf{q})|P\rangle$):
    $$S^{ab}_\epsilon = \langle v_a|\,\delta_\epsilon(E_P + \nu - H_{\mathbf{P}+\mathbf{q}})\,|v_b\rangle, \qquad \delta_\epsilon(z) = \frac{\epsilon}{\pi(z^2 + \epsilon^2)},$$
    reconstructing complex off-diagonal entries via block Lanczos or complex seed-vector polarization identities (**never** scalar $\operatorname{Im}$ of an off-diagonal element!). Check Hermiticity, positivity $c^\dagger S_\epsilon c \ge 0$, and closure sum rules.
  - Relativistic DIS extraction requires true $3+1$D transverse channels (`1+1`D has 0 transverse channels; `2+1`D has 1), finite-smearing Ward check (accounting for $q_\mu J^\mu = (\nu - \Delta E)J^0$ off peak), $F_L = (1 + 4M^2 x^2/Q^2)F_2 - 2x F_1$, and $R = F_L/(2x F_1)$ enforced **only at resolved nonzero transverse strength**, taking $V \to \infty$ before $\epsilon \to 0$ with spacing and Krylov-depth convergence. Never import a spinor impulse kernel to "discover" Callan–Gross.
  - Spectra must subtract vacuum energy, label $J^P$ and conserved quantum numbers, and compute **observable transition strengths** (not bare box eigenvalues).
- **Locked controls:** One-line positive spectral-weight control ($+\epsilon/[\pi((E_f - E_P - \nu)^2 + \epsilon^2)] > 0$), genuinely complex off-diagonal control against exact diagonalization, and quantitative nonzero inclusive transverse + nonzero longitudinal controls (specific targets chosen before implementing this probe; never use free Dirac `0/0` in $0 < x < 1$).

### Probe 3 — Rotation, Two-Particle Exchange, Spin & Emergent Fractionalization (`topology_spin`)
- **What it measures:** Tests directly whether spin-$1/2$, Fermi exchange statistics, magnetic $g$-factors, and confined fractional charges emerge from an integer-charge / bosonic / quantum-network substrate without putting spinors or quarks in by hand.
- **Locked mathematical rules:**
  - Strictly separate ray-space Berry phase from physical $2\pi$ rotation action (`U(2π)` on a localized multiplet / reference-arm interferometer).
  - Two-particle exchange closes in unordered configuration space using a **matched closed reference protocol** (never subtracting arbitrary open single-particle paths, and checking separation, gap, and path-deformation convergence).
  - Physical conserved charge in independently calibrated units + **full connected variance** $\sum_{ij} f_i f_j \langle n_i n_j\rangle_c$ using a **smoothly widening sampling boundary** ($a, \xi_{\rm corr} \ll \ell_{\rm win} \ll d_{\rm partner}, L_{\rm box}$ — noting a sharp boundary cutting a filled strong dimer has variance $1/4$ at any distance!).
  - Neutral targets can have a measurable magnetic moment and well-defined $g$-factor in a specified reference magneton (only dividing by the target's own charge is singular).
- **Locked controls:**
  - **Constant-ray spinor control:** $e^{-i\theta\sigma_z/2}|\uparrow_z\rangle$ must give ray Berry phase $= 0$ while physical rotation gives $U(2\pi) = -1$.
  - **Periodic half-filled SSH kink–antikink calibration:** Occupied localized kink zero mode, empty distant antikink zero mode, defect-free dimerized ring at the same particle number as fixed-charge reference, smoothly widening window $\implies$ sharp $e/2$ excess & vanishing connected variance; plus **finite-box total-charge counterexample** recovering integer total excess as $\ell_{\rm win} \to L_{\rm box}$. (SSH is calibration only, never a new root-cause discovery.)

### Probe 4 — Propagation vs. Dynamical Sourced Gravity & Free Fall (`gravity`)
- **What it measures:** Null-ray deflection $\Delta\theta(b)$, clock shifts, inertial vs. gravitational acceleration, frame dragging, and two-body $1/r^2$ free fall.
- **Locked mathematical rules:**
  - Strictly separate **propagation on a supplied geometry** from **dynamical sourced gravity** (two prepared mouths accelerating under an actual material-source law at independently calibrated masses and separation).
  - Extract inertial mass from momentum response or dispersion $E(P)$ of the complete packet-plus-wall system (never inserting $E/c^2$). Solve moving sources relative to fixed asymptotic medium data (never a coordinate boost of a static field). Extract gyroscope precession from a sourced spinning solution + transport law + observer tetrad (never a bare coordinate curl).
- **Locked control:** **PG-metric negative control** — Schwarzschild in Painlevé–Gullstrand coordinates MUST **pass** null-ray bending propagation and MUST return **`undetermined`** for sourcing (no material-source law supplied; reserve `fail` strictly for an actual source law predicting the wrong field or acceleration).

---

## 5. Four Non-SM Root-Cause Investigations (Theorem Pre-Screened)

All four tracks below target **genuinely lower-level, non-Standard-Model physical mechanisms** (building only the specific probe files needed in `research/substructure_gates/utils/` as each track is activated):

| Track | Core Root-Cause Question ("Hips $\rightarrow$ Headache") | Governing Theorems & Exact Hypotheses (Pre-Screened) | Concrete Non-SM Systems to Poke First |
|---|---|---|---|
| **Track 1 — Shared Local-Proper-Time Causal Network & Universal $c$** | Can a discrete quantum network where each constituent carries its own **local proper time** (no preferred lattice clock) naturally generate universal $c$, Lorentz protection under interactions, and ghost-free propagation — or what exact structural price does it pay? | Common signal bound $v_{\rm LR}$ does not imply equal pole speeds. **Nielsen–Ninomiya** (Hermitian, local, translation-invariant lattice with isolated Weyl nodes). **Collins–Perez–Sudarsky** (model-dependent 1-loop radiative Lorentz leakage). **Coleman–Mandula** (continuous bosonic S-matrix symmetries under relativistic spectral/analyticity assumptions). | Head-to-head comparison of **(a)** fixed-tick unitary discrete quantum walks / lattices (measuring exact interacting speed splitting vs. exchange-symmetric protection) against **(b)** genuine Lorentz-invariant local-proper-time causal-set operators (`BD`/`ASS` stability + single-realization Poisson sprinkling fluctuations). |
| **Track 2 — Emergent Fractionalization & Hard Scattering Without Fundamental Quarks** | Can a **single integer-charge quantum substrate** dynamically split into confined fractional excitations that reproduce confining flux tubes, spin-1/2 exchange/rotation, and hard transverse inelastic scattering — without putting quarks in at the bottom? | **LSM / Oshikawa / Hastings** (obstruct unique symmetric gapped SRE ground state under locality, translation, conserved symmetry, and nontrivial filling/representation per cell; do not select $e/3$ or DIS). Physical Hilbert-space projection and physical current required (enlarged-space partons are not enough). | Integer-charge quantum spin-liquid / string-net / dimer / topological-defect lattice models hit directly with Probes 2 & 3 (measuring smooth-window fractional excess, connected variance, string-breaking pair separation energy, 2-particle exchange, and inelastic current response). |
| **Track 3 — Electron-vs.-Proton Scale Inversion & Missing Harmonic Ladder** | Within **one** lower-level substrate with independently calibrated scales, what single mechanical/topological difference makes one excitation pointlike (`< 10⁻¹⁹ m` vs. `386 fm` reduced Compton length) with no light harmonic ladder, while a composite mode of the same medium sits at `0.84 fm` with a broad `~1.5×` breathing resonance and linear $J(M^2)$ trajectories? | **Pauli spin–statistics** ($3+1$D relativistic covariance, locality, positive-energy spectrum, physical Hilbert space — supplies no mass–radius bound or excitation ladder). Prior trefoil and semiclassical Skyrmion kills apply to those specific families. | Unified substrate models comparing boundary/topological zero modes vs. trapped-wave cavities & braided defects in Probe 2 (predicting both elastic slopes AND excitation masses + observable transition strengths from one shared set of substrate constants). |
| **Track 4 — Single-Substance Dynamical Gravity & Vacuum Neutrality (Gate 4)** | Can any surviving lower-level quantum substrate from Tracks 1–3 curve its own local proper-time geometry to produce attractive $1/r^2$ relative acceleration between two mouths while decoupling homogeneous vacuum energy? | **Weinberg–Witten** (massless spin-$>1$ with covariant $T^{\mu\nu}$; **massless** charged spin-$>1/2$ with covariant $J^\mu$; neutral photon and massive charged spin-1 allowed). **Weinberg soft-graviton theorem** (requires existing consistent interacting massless spin-2 S-matrix with unphysical-mode decoupling). **Weinberg vacuum-adjustment no-go** (specified local stationary mechanisms). **Newtonian 0PN two-source free fall remains OPEN.** | Only entered once a concrete dynamical source mechanism (e.g., composite fermion-bilinear tetrad or self-consistent proper-time-density response) is written down; reports Newtonian two-mouth $1/r^2$ acceleration, radiative spin-2 waves, and homogeneous vacuum-energy decoupling as three separate tests. |

---

## 6. How We Proceed From Here

1. **This document is the permanent baseline plan.** No further pre-coding Codex review loops will be run on this document.
2. **Next step (requires user go-ahead):** Choose the **first concrete non-SM lower-level model** to build and test inside `research/substructure_gates/utils/` (e.g., jumping straight into a real **local-proper-time causal-set / discrete quantum-walk probe** under Track 1, or a **non-SM fractionalization / trapped-wave scattering probe** under Track 2 or 3 — or doing a short physics brainstorming session first to pick the most promising non-SM candidate mechanism!).
3. Once a pilot script produces real numbers in `research/substructure_gates/utils/`, run **one targeted blind Codex audit** on the finished code and outputs before accepting any physics conclusion.
