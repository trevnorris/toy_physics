# Gravitational waves (`+` and `×` tensor modes) — parked brainstorming notes

**Parked discussion note, 27 November 2026.** Status: **Candidate / Open brainstorming — uncalculated, uncommitted, not an accepted law or launch authorization.** Parked here to revisit after the effective 0PN free-fall closeout finishes. Linked context: [throat_model_force_targets.md](../throat_model_force_targets.md#orbital-corrections-rotation-and-radiation) and [two_sided_brane_brainstorming_2026-11-27.md](../two_sided_brane_brainstorming_2026-11-27.md#conceptual--brainstorming-priorities-work-through-next).

---

## 1. The core geometric hurdle (spin-2 vs. spin-0 / spin-1)

Consider a gravitational wave propagating along $+z$ through a ring of free-floating mirrors in the $x\text{–}y$ plane (e.g. LIGO):

- **Scalar waves (spin-0)** — carrier density/sound ($\rho, \phi$), brane thinning ($H_{\text{ord}}$), or midpoint bend ($z_0$): only **1 polarization** (uniform isotropic breathing). Even if an orbiting binary has a quadrupole ($\ell=2$) source pattern, radiating into a scalar field only modulates scalar brightness around the sky; locally at a detector it still supplies only one number $\phi(t)$ and cannot produce two independent `+` and `×` tidal polarizations.
- **Vector waves (spin-1)** — ordinary crystal transverse shear ($\mathbf{u}$) or angular light ($\mathbf{W}$): **2 transverse polarizations**, but they are directional vectors ($u_{xz}, u_{yz}$ shear shifting the ring rigidly back and forth, with $u_{xx} = u_{yy} = u_{xy} = 0$ in the transverse plane).
- **Gravitational waves (spin-2 / tensor):** **2 independent transverse-traceless tidal polarizations** (`+` stretches $x$ while squeezing $y$; `×` rotated by 45°), massless ($1/r$ far-zone amplitude), and propagating at the **same speed $c$ as light** (GW170817 constrains $|c_{\text{GW}} - c_\gamma|/c \lesssim 10^{-15}$).

**What LIGO actually measures in a supersolid brane:** comparing round-trip light travel time along perpendicular $x$- and $y$-arms. An isotropic scalar wave slows both arms identically (zero differential signal). Producing a `+`/`×` signal requires a **propagating transverse-traceless anisotropy** in local optical stiffness / lattice spacing:
$$c_{\gamma,x} = c\bigl(1 + \tfrac{1}{2} h_+\bigr), \qquad c_{\gamma,y} = c\bigl(1 - \tfrac{1}{2} h_+\bigr),$$
with the 45°-rotated partner $h_\times$.

---

## 2. Candidate mechanisms in the supersolid/superfluid medium

### Candidate A — Internal unit-cell shape / nematic tensor $Q_{ij}$ (micromorphic supersolid)
- Unlike an ordinary simple elastic crystal (where strain $u_{ij} = \frac{1}{2}(\partial_i u_j + \partial_j u_i)$ is just a derivative of vector $\mathbf{u}$), a **micromorphic or quantum-nematic supersolid** carries an independent local symmetric-traceless shape tensor $Q_{ij}(\mathbf{x}, t)$ describing unit-cell aspect-ratio distortion (condensed-matter analogs: spin-2 squashing modes in superfluid $^3\text{He}$-B, quantum Hall nematics, and Xu–Hořava / Gu–Wen / Kleinert world-crystal emergent-gravity models).
- **Coupling:** A propagating $Q_{ij}$ wave directly modulates the brane's anisotropic optical stiffness/spacing in the $x\text{–}y$ plane (exact `+`/`×` interferometer readout), and orbiting draining mouths create rotating quadrupolar flow shear ($\partial_i v_j + \partial_j v_i - \frac{2}{3}\delta_{ij}\nabla\cdot\mathbf{v}$) with the exact spin-2 symmetry needed to source $Q_{ij}$.
- **Open hurdles:**
  1. A general 3D traceless symmetric tensor has **5** components (2 tensor `+`/`×`, 2 vector, 1 scalar). What symmetry or constraint keeps the 2 `+`/`×` modes strictly massless while suppressing/decoupling the other 3?
  2. What locks the tensor wave speed $c_{\text{GW}}$ to the optical speed $c_\gamma$ to $\sim 10^{-15}$?

### Candidate B — Bulk-coupled quadrupolar / orientational mode
- If the disordered coherent superfluid bulk carries internal rotational/orientational degrees of freedom (as already motivated by reversible low-frequency optical loading), a quadrupolar collective mode could span brane and bulk.
- **Open hurdle:** Known real-world superfluid spin-2 modes (such as $^3\text{He}$-B squashing modes) are gapped/massive rather than strictly massless $1/r$ waves.

---

## 3. Cross-sector connections to 0PN and 2.5PN radiation damping

Even before constructing the spin-2 mode $Q_{ij}$, the effective 0PN closeout work (`zero_pn_effective_closeout.md`) already supplied two concrete scalar-radiation constraints relevant to 2.5PN binary-pulsar observations:

1. **Dipole acoustic radiation cancels automatically when `D/M` is universal:** For prescribed unequal circular sources, common `D/M` cancels the leading dipole moment ($q_1 a_1 - q_2 a_2 = 0$), shifting scalar acoustic power from $\Omega^4$ (mismatched) to $\Omega^6$ (quadrupole).
2. **New 2.5PN radial monopole channel on the `S_len/a = 1/2` branch:** When relaxed pair intake varies with separation ($Q'(d) \propto d^{-2}$), changing separation ($\dot d \neq 0$) radiates monopole acoustic waves with power $P_{\text{mono}} = \frac{\rho_3}{4\pi c_s}[Q'(d)]^2 \dot d^2 \sim \frac{G^3 M_1^2 M_2^2}{c^5 d^4}\dot d^2$.
   - **At 0PN:** Subleading—scales as $\gamma_d(0)/(\mu_{\text{red}}\Omega_K) \propto d^{-5/2} \sim (v/c)^5 \to 0$.
   - **At 2.5PN:** Enters at the **exact same 2.5PN order** as GR quadrupole radiation on *eccentric* orbits ($\dot d \neq 0$), while vanishing identically on circular orbits and on the `S_len/a = 0` branch. Revisit this against eccentric binary-pulsar timing (e.g. Hulse–Taylor) when evaluating 2.5PN radiation reaction.

---

## 4. Questions to pick up when revisiting

1. Could an emergent-tetrad / nematic-supersolid action for $Q_{ij}$ share the same microscopic angular/bond stiffness as the angular light field $\mathbf{W}$, naturally tying $c_{\text{GW}}$ to $c_\gamma$?
2. What distinguishes a local unit-cell distortion $Q_{ij}$ from ripples in the brane's 4D embedding geometry (since a single scalar embedding coordinate $z_0$ in 4D only has 1 degree of freedom, not 2 tensor polarizations)?
3. How should the 2.5PN quadrupole tensor channel (`γ_quad^eff = m̂₀² Γ₅` in `S17_post_newtonian_ladder.md`) coexist with (or suppress) the 2.5PN scalar acoustic monopole/quadrupole channels?
