# Charge, magnetism and light — Stage 1 discriminators

**29 November 2026. Uncommitted working results against `356445e1`; review pending.** Deliverable: evaluate four standalone mechanisms and their cross-sector obstructions before selecting a unified Part 2 action. Paper 1 was not modified; R4 remains paused at step 10; radius 3 and production states were not sampled. All evolution uses substrate `t`, never operational `τ`.

**The useful results are a conditional common-charge Maxwell completion, a moving contact that avoids null-mode forcing, and a reversible bulk loading law. They do not close the shared gravitational or microscopic charge problem.** [Methods and qualifications](charge_light_stage1_methods.md) · [Pinned measurements and commands](../../../research/pde_ledger_v3/_measurements/charge_light_stage1_discriminators.json).

## Findings

**1. Charged mouths.** A supplied Maxwell parent action with one minimal coupling `q_e(v·A−Φ)` gives signed Coulomb interaction, Lorentz force and Darwin normalization `r_BA=1`. This replaces the earlier independent transverse coupling *as an assumption*, not as a derivation from a mouth. Angular integration gives Maxwell stress `E_E/3` and small-boost momentum `4E_E/(3c_γ²)`. With instantaneous Coulomb `D_mono`, the dual field needs `H=∂tW+H_j`, `curl H_j=j_T`; `H=∂tW` alone misses transverse current.

At equal speeds, homogeneous `R_g` and `1/R_g` energies preserve virial mass closure and isolated `D/M` across the tested neutral, charged and signed-collar states: `33.33333333333333` in the reference family. The area-collar control spans `27.027500288418203`–`31.38404305930619`, a fractional spread of `0.1611892599906788` relative to its minimum. Speed controls retain family universality but change its normalization to approximately `20` and `40`; they break equal-reference-speed mass–energy closure.

Two proposed implications need correction. Negative collar binding defeats the hierarchy inequality unless `E_neut+E_col≥0`: one radially stable reduced example gives `|F_e|/|F_g|=7.662745970476411` against the proposed bound `1.5`. Also, differing fixed species values of `λ_e` do **not** alone break isolated universality. However, independently releasing `R_e` without a binding law produces no finite electric-core minimum. Large `λ_e` can enlarge the force hierarchy, but does not repair the scalar source weight, electromagnetic binding sourcing, or a sub-lattice drainage radius. In the explicitly covariant scalar completion, charged and neutral support share `κ=−1`, failing Gate 1 without a composition split.

**2. Moving contact.** All 491,522 real coordinates evolve; projection is diagnostic only. Post-drive mean energies are:

| Protocol | Transverse energy | Bare-zero kinetic energy |
|---|---:|---:|
| A: synchronized open-edge transfer | `1.5734236921931286e−10` | `1.6592714524036785e−9` |
| B: closed-loop transfer, half step | `7.522031310992075e−11` | `7.406121061885595e−39` (roundoff) |
| C: 1% loop mismatch, half step | `7.51303126091636e−11` | `1.591715800676104e−14` |

Conserving total contact stiffness is insufficient. Exact loop torque has zero discrete divergence throughout transfer. Mismatch leakage has fitted exponent `2.001967368878495` over amplitudes `0.001,0.01,0.03`. The refined C drift coefficient is `3.183431601352203e−14`, versus `2E_zero=3.183431601352208e−14`; halving the step changes its zero energy by `4.3486367473644094e−5` fraction. A remains attached to an open edge, so its bare-zero energy also contains reactive motion. Largest sampled energy/work error is `3.2183958094345903e−13`, below the specified `1e−10` stop threshold. Closed torque loops do not themselves demonstrate transport of an electric monopole.

**3. Reversible bulk and helicities.** A positive-energy internal-reference continuum has zero relaxed static angular shear modulus and zero viscosity. At `ω/ω₀=10⁻⁴`, its two identical optical blocks give `c_ph=0.4843457453860605`, `c_g=0.48434574060320196`, `α_H=0.2654091996458332`, bulk energy fraction `0.2654092012429787`, and zero outward power. Degeneracy follows from the stipulated isotropy. Weak damping is restrictive: at that frequency, a local linearized 0.1%-loss-per-wavelength limit requires `D_b/(I_bω₀)≈5.99958736455302e−8` or smaller.

The specified mode inventory has sound, vector waves, scalar shape modes, physical zeros and internal resonances, but **no gapless helicity-±2 channel**. Some added bulk reference modes have helicity ±2 but are nonpropagating local gapped oscillators. Elasticity duality does not turn phonons into extra tensor gravitational waves.

**4. Two-sided balance and sign.** The complete radial half-space control volume cancels only after including planar Bernoulli traction and core momentum/pressure flux. Vanishing far advective flux alone proves no normal-force balance. A pressure jump needs reservoir/interface support. A tensionful three-dimensional brane can have a decaying `1/r` dimple under nonzero net load while transmitting force to infinity; pure bending instead has a growing tail. Paired-face registration does not select a common sign across independent births. Uniform handed order can, but its far-optical overlap is an independent constitutive coefficient: circular birefringence is allowed, not numerically determined by the charge-sign rule. Time-even optical activity is distinct from time-odd Faraday response.

## Assumptions, gravity compatibility and obstructions

| Assumed structure | What survives | Gravity gate / unresolved obligation |
|---|---|---|
| Minimal Maxwell coupling; homogeneous support and signed binding stresses | Conditional Coulomb, Darwin, Lorentz and isolated virial universality | G1 fails in retained scalar completion; EM binding needs a common gravity coupling |
| Exactly closed-loop moving torque | Suppresses bare null excitation during handoff | Physical zero modes remain; monopole attachment and autonomous motion unbuilt |
| Isotropic lossless internal-reference bulk | Low-frequency loading and two degenerate optical blocks | G2 fails: no massless tensor pair or shared gravitational metric; extra sound/zero modes remain |
| Nonzero scalar drainage retained | Paper 1's conditional 0PN sector remains a baseline | G3 unmet: no far-flux cancellation or fifth-force screening supplied |
| Linear rim and homogeneous inverse-radius collar | Radius universality within the specified family | G4: area energy breaks it; two-scale tether law remains open |
| Balanced core/face/reservoir stresses and uniform handedness | Conditional normal balance and side/sign convention | Neither follows from mouth orientation alone; optical overlap must be measured |

![Stage 1 comparisons](figures/charge_light_stage1_discriminators.png)

**Disposition:** retain closed-loop transport and reversible reference loading as discriminating material hypotheses; retain Maxwell coupling as an effective benchmark. Do not lock a unified Part 2 action yet. No physical stop threshold was crossed. One NumPy summary incompatibility was corrected; completed A samples were recovered without replay. All numerical/reduction jobs used the guard, zero swap and no deadline. Formal review is next; no additional experiment is launched.
