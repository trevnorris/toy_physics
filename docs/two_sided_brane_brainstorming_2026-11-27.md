# Two-sided brane brainstorming, experiment review, and open to-dos

**Working discussion synthesis, 27 November 2026.** Base commit: `44040e04`. This note records the cross-sector review of the three checkpointed exploratory batches (`44040e04`), the physical ontology clarifications reached in discussion with the user, a structured candidate entry following [throat_model_force_targets.md](throat_model_force_targets.md#iteration-with-the-user-and-another-ai), and the prioritized list of open questions and discriminating tests to work through next.

**Scope and guardrails:** This is a brainstorming and review record, not an accepted material law, not a formal Claude/Grok project review, and not authorization to launch new runs automatically. Radius four remains paused at accepted outer step 10; radius three remains blind. Existing calculated/conditional results keep their original preparations, source pins and review scopes.

---

## 1. Review summary of the three exploratory batches (`44040e04`)

All three batches ran through `scripts/s11c_guarded_run.py`, left R4 paused and R3 blind, and kept standalone conditional scope distinct from production throat claims.

### Batch 1 — Initial material-response experiments
Source: [force_response_experiments.md](../software/stage1_solver/reports/force_response_experiments.md) (with independent local checks [Review A](../software/stage1_solver/reports/force_experiments_review_a.md) and [Review B](../software/stage1_solver/reports/force_experiments_review_b.md)).

- **Optical thinning sign flip (sharp band constraint):** In the sliding-reference bulk model, $M(\omega) = -C I_{\text{ref}}\omega^2/(C - I_{\text{ref}}\omega^2)$ separates two distinct regimes across $\omega_0 = \sqrt{C/I_{\text{ref}}}$:
  - For **$\omega \ll \omega_0$**, $M(\omega) < 0$: the bulk acts as an evanescent inertial skin layer (zero outward radiation, low dispersion), and **thinning slows light** ($\partial\ln c_{\text{ph}}/\partial\ln H > 0$, the gravitational bending sign).
  - For **$\omega > \omega_0$**, $M(\omega) > C$: the bulk has a higher wave speed than the core (standard fast-cladding waveguide), dispersion is large, **thinning speeds light up** (wrong sign), and the mode unbinds as $\omega/\omega_0 \to \infty$ or bulk density increases.
  - **Takeaway:** Physical light must live deep in $\omega \ll \omega_0$, forcing $\omega_0$ to be a microscopic UV scale far above optical/gamma frequencies.
- **Dynamic site rolls:** From $B^T\tau = (m\omega^2 + i\gamma\omega)\chi$, finite roll inertia or drag breaks exact static transversality at $\omega > 0$. In the lossless limit ($\gamma = 0$), the gradient-torque fraction drops steeply as $O(\omega^4)$ well below the roll resonance.
- **Moving `1/r` thickness inertia:** For an unscreened ($K=0$) imposed `1/r` column-volume profile, added mass scales linearly ($L$) for a sealed slab, logarithmically ($\ln L$) for an incompressible 4D bulk half-space, and is **finite** for local conversion inertance. Note: adding 4D compressibility does *not* cure the steady subsonic $\ln L$ divergence (a steady subsonic flow still has $1/r^2$ velocity decay); it only converts $\ln L$ into a time-dependent retardation cutoff $\ln(c_s t / a)$ during acceleration.

### Batch 2 — Density mismatch, one-sided optics/clocks, and scalar-force cost
Source: [force_response_followup.md](../software/stage1_solver/reports/force_response_followup.md) (pending formal review).

- **Density mismatch ($\delta = (\rho_{\text{brane}} - \rho_{\text{bulk}})/\rho_{\text{bulk}}$):** Equal-density order-boundary conversion ($\delta = 0$) gives finite added mass (`0.0149656`). Nonzero $\delta$ restores a $\propto \delta^2 \ln L$ bulk term; in the tested normalization ($I_{\text{ord}} = \rho_{\text{bulk}} = a = 1$), small mismatches push the crossover far out ($\log_{10} L \approx 3849.8$ for $\delta = 0.01$, $39.4$ for $\delta = 0.1$). **Takeaway (conditional on normalization):** Dimensionally, $\ln(L_{\text{cross}}/a) \propto \delta^{-2}\, I_{\text{ord}}/(\rho_{\text{bulk}} a)$, so the crossover depends on $\delta^2(\rho_{\text{bulk}} a / I_{\text{ord}})$, not $\delta$ alone. This supports investigating nearly isochoric conversion, but does not by itself establish that $\delta \le 0.01$ suffices at astrophysical scales until $I_{\text{ord}}/(\rho_{\text{bulk}} a)$ is independently determined.
- **Cross-sector optical-vs-gravity scalar-force constraint:** Matching $\delta c_\gamma / c_\gamma = -2GM/(c^2 r)$ via an unscreened ($K_{\text{ord}} = 0$) order-thickness profile with reciprocal source energy $E = \frac{1}{2}\int T_H |\nabla\eta|^2 d^3x - \sum_i h_i \eta(\mathbf{X}_i)$ yields a **mass-independent** attraction ratio:
  $$\frac{|F_{\text{scalar}}|}{|F_{\text{grav}}|} = \frac{16\pi G T_H H_0^2}{\alpha_H^2 c^4} = \frac{4\beta_H}{\alpha_H^2}, \qquad \beta_H = \frac{4\pi G T_H H_0^2}{c^4},$$
  giving `122.57 β_H` for one loaded face ($\alpha_H = 0.180651$) and `56.78 β_H` for two loaded faces ($\alpha_H = 0.265409$) at $\omega/\omega_0 = 10^{-4}$.
  - Physically, $T_H H_0^2$ is a force scale compared against the GR/Planck force $c^4/(4\pi G)$. If $\beta_H \ll 10^{-2}$, thinning can bend light without perturbing drainage gravity; if $\beta_H \gg 10^{-2}$, the scalar attraction overwhelms drainage gravity.
  - *Strong-field note:* For one-sided $\alpha_H \approx 0.181$, linear thinning is tiny at the Sun ($|\eta|/H_0 \sim 2\times 10^{-5}$) but reaches $|\eta|/H_0 \sim 5.5 > 1$ near a Schwarzschild radius $2GM/c^2$, so nonlinear saturation or flow effects must enter in strong fields.
- **Viscous control:** A purely viscous welded bulk ($\mu_b = -i\eta_v \omega$) slows light but destroys it (`0.59%` power survival per wavelength at $\omega/\omega_0 = 10^{-4}$). Low-loss bulk loading requires **reversible dynamic angular inertia**, not viscosity.
- **Substrate-time clock vs. ray speed (`t` vs. `τ`):** For a guided standing-wave resonator of length $L_{\text{clock}} \propto H^{n_L}$ in substrate time $t$, $\partial\ln\omega_{\text{clock}}/\partial\ln H = \alpha_H - n_L$ at low frequency (`+0.1807` for fixed $L$, `−0.8193` for $L \propto H$). A fixed-length clock gives $2\times$ the GR redshift; achieving GR's $1:2$ clock-to-ray ratio requires physical rulers to contract by $1\times$ in substrate coordinates ($n_L = \alpha_H/2$, mirroring isotropic metric $A = 1 - GM/(c^2 r)$, $B = 1 + GM/(c^2 r)$).

### Batch 3 — `32³` live exterior cleanup and contact detachment
Source: [force_live_band_cleanup.md](../software/stage1_solver/reports/force_live_band_cleanup.md) (pending formal review).

- **Frequency gap resolved & independent null check verified:** Direct real-coordinate velocity Verlet evolution of `491,522` coordinates (`32³` box, $\omega_{\min} = 0.1387$, $\omega_{\text{drive}} = 0.2766 \approx 0.098\,\omega_{\text{roll}}$) confirms energy/work conservation to `~4×10⁻¹⁴` and spectral partition to `1.65×10⁻²²`.
- **Fixed contact vs. single-bond detachment:**
  - Permanently attached harmonic and pulse drives produce clean propagating transverse wave energy (`~6–8×10⁻¹¹`) while `bare_zero_kinetic` is purely reactive (collapsing by 6 orders of magnitude after drive end) and exact coupled-null energy stays at roundoff (`≤ 2×10⁻²³`).
  - Smoothly detaching an excited single bond (`G: 4 → 0` on `0.35T < t < 0.65T`) traps permanent bare-zero kinetic drift (`1.420×10⁻¹⁰`, refined step change `0.0072%`, `(t−T)²` displacement fit matching `2 E_zero` to 13 digits), leaving **`E_transverse / E_zero = 0.3381`** (~3× more energy in exterior zero-mode drift than transverse waves, with `3.047×10⁻⁹` in the two free rolls).
  - **Takeaway & caveat:** Uncompensated single-bond detachment while carrying torque breaks divergence-free torque closure and exposes a concrete zero-mode drift mechanism. Because this test did not include synchronized rewelding onto a neighboring bond, it does not establish that every individual-bond transport law fails; testing synchronized transfer/rewelding or continuous closed-loop handoff (or a law controlling the zero-stiffness subspace) is the next discriminator.
- **CLI hygiene:** [force_followup_crossover.py](../software/stage1_solver/tools/force_followup_crossover.py) and [force_followup_summary.py](../software/stage1_solver/tools/force_followup_summary.py) now accept explicit `--input`/`--output` paths.

---

## 2. Clarified physical picture and standing principles

### Standing principles from the user
1. **Two distinct timescales (`t` vs. `τ`):** Substrate evolution time `t` drives all brane/bulk, drainage, conversion, contact, and wave equations. Perceived/operational clock time `τ` is the tick rate of an actual particle/internal-mode clock. Particle time dilation never slows the brane/bulk flow itself and must never be inserted as a GR metric factor into the substrate PDEs.
2. **Bulk constitutive rule:** Do not over-constrain the disordered bulk by assumption—let cross-sector physics determine its unique minimal constitutive law, subject to physical realizability (e.g., a coherent spinor/anisotropic superfluid losing positional shear order while retaining reversible internal rotational inertia).

### Aligned geometry and particle ontology (brainstorming picture)
1. **Self-limiting two-sided 3D brane in 4D:**
   - The brane is a thin, ordered supersolid slab of ambient thickness $H_0$ embedded in a 4D disordered coherent superfluid bulk on **both** sides (`+w` and `-w`).
   - Physical 3D $\to$ 2D analogs include free-standing smectic liquid-crystal films, self-limiting paired-polarity bilayers (saturating out-of-plane bonds at finite thickness $H_0$), and phase-coexistence domain walls.
   - Two loaded faces (`+w` and `-w`) naturally match the counterrotating two-face angular-light model ([mouth_torsional_light.md](../software/stage1_solver/reports/mouth_torsional_light.md)) and improve the bulk-loading optical sensitivity ($\alpha_H = 0.265$ vs. `0.181`, cutting the scalar-force coefficient in half).
2. **`+w` vs. `-w` throats as opposite electric charges (*brainstorming hypothesis*; clarifying the one-sided R4 split):**
   - In the physical picture, positive charges are proposed as throats opening/draining into one bulk side (say `+w`) and negative charges as throats opening/draining into the opposite side (`-w`). Both drain inward from the 3D brane $\implies$ both are intended to have positive mass and gravitational attraction. Geometry alone has not yet supplied the physical charge coupling to the brane fields.
   - The current R4 production solver simulates only one receiving side as a numerical preparation for a single isolated mouth; it does not contradict the two-sided physical brane, though two-sided charge results cannot be claimed on the one-sided solver state until joined explicitly.
   - **Directional guidance & midpoint dimple $z_0$ (full balance open):** The ordered lattice curving/breaking into `+w` (or `-w`) is proposed to guide leakage into that bulk side while the intact opposite face caps leakage to the other side. In a 4D half-space, discharging potential flow slows as $v \sim 1/R^3$, so outward advective $w$-momentum flux $\dot{P}_w^{\text{adv}}(R) \sim \rho v^2 R^3 \sim 1/R^3 \to 0$ at infinity. Vanishing outward advective momentum flux is favorable, but **does not by itself establish zero net normal force**: pressure traction, interface stresses, and reservoir momentum must all enter the full control-volume balance before concluding that the midpoint dimple $z_0$ is localized (To-Do #6).
3. **Neutral composites, beta decay, and tethered-hole spin-½ (*brainstorming hypotheses — uncalculated*):**
   - Geometry and parity bookkeeping below motivate candidate structures only; they do not supply physical charge couplings, derived spin-½ states, or decay dynamics.
   - **Electron vs. proton:** Simple `-w` throat (electron) vs. `+w` tri-knot (proton). Because their topologies differ, superimposing them is proposed to cancel exterior electric flux without annihilating into flat brane (unlike $e^+ + e^-$).
   - **Neutron instability:** In a neutral composite where the lattice is pulled simultaneously toward `+w` and `-w` at the mouth, the frustrated collar could store extra strain energy compared to cleanly one-sided flares—matching the sign $m_n - (m_p + m_e) \approx +0.782\,\text{MeV} > 0$ (a metastable state behind a barrier rather than a deeper bound state).
   - **Spin-½ as a 720° tethered hole:** A throat is a hole connected to the surrounding brane (Dirac-belt / `-I_2` holonomy picture, distinct from rigid 4D double rotation). Under 360° rotation, one 720°-tethered hole picks up `−1`, while two independent loose holes pick up `(−1)(−1) = +1`. Under that parity bookkeeping, a neutron would be a **single** 720°-tethered merged core (or a 3-strand tri-knot with mixed `+w`/`-w` lobes); decaying into two separate 720° holes ($p + e^-$) would then require emitting a **third** neutral 720°-twisted excitation (the antineutrino $\bar{\nu}_e$) so `(−1) = (−1)³`.

---

## 3. Six-point candidate entry (for `throat_model_force_targets.md`)

**Candidate name:** Two-sided self-limiting supersolid slab with isochoric order-boundary thinning and `+w`/`-w` angular-charge throats. *(Status: Candidate — partial standalone benchmarks exist; joint construction open.)*

1. **Physical idea:** One coherent 4D medium forms a thin, self-limiting two-sided 3D supersolid slab (`+w` and `-w` faces, thickness $H_0$) inside a disordered coherent superfluid bulk with small density mismatch parameter $\delta^2(\rho_{\text{bulk}} a / I_{\text{ord}}) \ll 1$. The bulk has zero static shear modulus and zero viscosity, but retains reversible internal angular inertia ($\omega_0 \gg \omega_{\text{light}}$). Throats curve the lattice locally toward `+w` or `-w`, draining coherent carrier inward from the brane into that bulk side, thinning the ordered slab symmetrically via local order-boundary motion, and carrying opposite signed two-face angular flux (`+1` vs. `−1`).
2. **New assumptions:** (a) Self-limiting two-sided phase coexistence keeping ambient thickness $H_0$ uniform with $K_{\text{ord}} \approx 0$ and small $\delta^2(\rho_{\text{bulk}} a / I_{\text{ord}})$; (b) reversible dynamic angular inertia in the disordered superfluid bulk with UV scale $\omega_0$; (c) local reciprocal coupling between a throat and order-boundary thickness $H_{\text{ord}}$ with $\beta_H = 4\pi G T_H H_0^2 / c^4$ small enough (or explicitly combined with drainage) to respect gravity; (d) a moving contact law (synchronized transfer/rewelding or continuous closed-loop/flux-conserving handoff) in the angular field.
3. **Targets addressed:**
   - *Directly addressed:* 0PN attractive drainage (both `+w` and `-w` throats), signed Coulomb force and opposite charge signs (`+w` vs. `-w` two-face angular flux), low-dispersion wide-band light slowing under thinning ($\omega \ll \omega_0$), finite moving inertia of a `1/r` optical-thickness tail.
   - *Still unassigned / open:* Tensor gravitational waves (`+` and `×`), universal `C/M` across distinct throat radii/topologies, physical ruler contraction for the `1:2` GR clock-to-ray ratio, dynamical charge formation/conservation through melting, travelling nonlinear photon packets and quantization, strong/weak knot dynamics.
4. **Other consequences:** Predicts an additional scalar `1/r²` attraction of universal relative strength $4\beta_H/\alpha_H^2$ (`56.8 β_H` two-sided) plus a massless scalar thickness wave; implies strong-field pinch-off/nonlinearity near compact horizons ($|\eta|/H_0 \sim O(1)$ at $r \sim 2GM/c^2$); requires a moving throat's substrate-time intake $dM_{\text{in}}/dt$ to be derived rather than assumed from proper time $\tau$.
5. **Independent inputs and predictions:** Measure independently: (i) bulk/brane density jump $\delta$, (ii) bulk dynamic angular inertia $I_{\text{ref}}$ and $\omega_0$, (iii) order-interface tension $T_H$ and stiffness $K_{\text{ord}}$, (iv) throat order-thickness monopole $h$ and drainage $D, C, M$. With those fixed on a neutral/single-mouth preparation, the model predicts the light-bending coefficient, scalar-to-drainage gravity ratio, dispersion slope $(\omega/\omega_0)^2$, and added translation mass without retuning.
6. **Discriminators and disposition:** Keep active as the primary cross-sector brainstorming corridor; test against the prioritized discriminators below before promoting any piece to production solver laws.

---

## 4. Prioritized To-Do and Discriminator List

None of the items below launches a run automatically; they organize the next brainstorming and discriminating-test decisions.

### Conceptual & brainstorming priorities (work through next)
1. **Gravitational waves (`+` and `×` tensor modes):** Identify a real collective tensor deformation of the two-sided supersolid brane (distinct from the two vector angular-light polarizations and scalar thickness $H_{\text{ord}}$), its propagation speed, quadrupole excitation by orbiting throats, and tidal detector coupling.
2. **Universal free fall (common `C/M` and common `D/M`, as two separate constants) across radii and topologies:** Explain physically why a simple `-w` throat (electron) and a complex `+w` tri-knot (proton, `1836×` heavier)—or throats of different radii—would share a common target ratio `C/M` and a common source ratio `D/M` (and common reciprocity ratio `C/D`, without requiring `C/M = D/M`), given the failure of the rigid fixed-depth radius family (`C/M` falling from `0.02039` at R1 to `0.01455` at R8).
3. **Clocks, rulers, and the `1:2` GR redshift-to-bending ratio (`t` vs. `τ`):** Determine what makes an actual supported throat or bound state contract in substrate length by $1\times$ where order-boundary thinning slows substrate-time light by $2\times$ (yielding $\delta\omega_{\text{clock}}/\omega_{\text{clock}} = -GM/(c^2 r)$), and clarify how a moving throat's substrate-time intake $dM_{\text{in}}/dt$ behaves when its internal clock $\tau$ slows down.
4. **Ambient brane stability ($K_{\text{ord}} \approx 0$ at finite $H_0$):** Identify a concrete, physically realistic 1-component free energy (e.g., paired-polarity saturation or phase coexistence) that stabilizes a thin slab at finite $H_0$ without generating a short-range screening stiffness $K_{\text{ord}}$ that kills `1/r` light bending.

### Concrete small standalone experiments (candidates to design next)
5. **Synchronized transfer / closed-loop moving contact in the `32³` live angular lattice:** Replace uncompensated single-bond detachment (`E_transverse / E_zero = 0.338`) with synchronized detach-and-reweld transfer or a smooth, divergence-free closed-loop handoff to test whether a moving charged mouth can translate across the lattice without bleeding energy into permanent bare-zero drift.
6. **Full 4D normal-force balance and midpoint dimple $z_0$:** Check explicitly in a two-sided slab + 4D bulk discharge control volume (including pressure traction, interface stresses, and reservoir momentum—not advective flux alone) whether the net normal force vanishes so the `+w` midpoint dimple $z_0$ stays localized while sourcing a symmetric thinning profile $H_{\text{ord}}$.
7. **Microscopic coherent-superfluid bulk law for reversible angular loading:** Write down an explicit zero-viscosity, zero-static-shear coherent bulk model (e.g., spinor/orientational fluid) that reproduces $M(\omega) \approx -I_{\text{ref}}\omega^2$ for $\omega \ll \omega_0$ and verify both optical polarizations and interface compatibility.
8. **Scalar-force & 1PN compatibility check for $\beta_H$:** Given the universal ratio $|F_{\text{scalar}}|/|F_{\text{grav}}| = 4\beta_H/\alpha_H^2$, check what upper bound 1PN perihelion advance, PPN $\gamma$, and scalar dipole/quadrupole radiation place on $\beta_H$ (and whether thinning can share gravity with drainage or must stay strictly subdominant, $\beta_H \ll 10^{-2}$).

### Deferred / guarded items
- **Formal project review (Claude + Grok):** Pending for the three checkpointed working batches in `44040e04` before promoting any result beyond exploratory working status.
- **Tethered-hole 720° holonomy and composite knot/neutron mechanics:** Retained in the broader brainstorming inventory (not yet a numerical sector calculation).
- **Production solver guardrails:** Keep R4 paused at accepted outer step 10 and keep R3 strictly blind until a physical support/equilibrium direction is explicitly chosen.
