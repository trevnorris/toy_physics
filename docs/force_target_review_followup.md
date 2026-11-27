# Existing calculations behind the force-target review

**Source audit, 26 November 2026.** This note checks the other session's seven-part review against repository evidence at `c69c02b6`. It supplements the [current target map](throat_model_force_targets.md); it does not select a new material law or launch calculations. Reports, saved measurements and relevant source implementations were inspected; numerical/CAS jobs were not rerun and no new formal review is claimed. Radius four remains paused at accepted outer step 10. Radius three remains blind.

## 1. Material return already exists in the model

The review is right to make global sustainability visible, but the return mechanism is not an unassigned ingredient. The existing meaning is **bulk material re-ordering into the brane state of the same medium**. A local circulation loop returning to the originating throat is not required. This exact omission was corrected previously in [Return already has a material-state meaning](oriented_throat_return_source_correction.md).

There are three distinct statements in the source chain:

- The historical projected continuity identity is `S_leak = −[W jʷ]boundary + ∫W′ jʷ dw`. It comes from the transverse boundary/window flux, not an invented mass supply. The [original audit source](../research/pde_audit/scripts/stage_v2_06_07_poisson_newtonian_sympy_audit.py) explicitly checks the integration-by-parts identity.
- The two-phase framework conserves total constituent number while allowing ordered material to convert: `∂ₜ(χ_B n) + div₄(χ_B n u + J_χ) = n Γ_B`, with `Γ_B = Γ_return − Γ_drain`. The disorder complement carries the opposite conversion source. The projected order balance has **both** `S_flux` and `S_convert = ∫W n Γ_B dw`. [Stage 006, structural identities and recovery reduction](../research/pde_ledger_v2/notes/stages/ledger_stage006_two_phase_chiB_ontology.md)
- Stage 006 reports `RECOVERY_REDUCTION_VERIFIED`: setting `χ_B=1`, `Γ_B=0`, `J_χ=0` recovers the old `S_leak`. This is an identity relative to a postulated split and window. The [v3 plan](../research/pde_ledger_v3/V3_STEP_PLAN.md#s11b-sleak) still requires care before importing the old calculation into its dynamical interface setting. These are different scopes, not evidence that no return work exists.

Thus the proposed `S_return` belongs to an existing source framework. It must not simply be equated with `Γ_B` or appended on top of `S_leak` without specifying what the projected density counts. The old normalized window uses `[W]=L⁻¹`; that depth-averaged number density is not automatically the physical column mass `Σ` in the review. Choose the projection and mass conversion explicitly. A point-mouth loss must also be obtained from the same excision/projection, avoiding double counting conversion and transport.

There are additional conditional results. [Path-A 29](../software/stage1_solver/reports/pathA_29_brane_bulk_return.md) solves return response in a postulated flat slab with an adjacent return/absorber, obtains inverse-square gravity range for two admissible DC completions and a bounded residual radiation prediction, and retains a nonlocalizing counterexample. It explicitly leaves nonlinear return closure open. Separately, the [Path-A matter “return source”](../software/stage1_solver/derivations/pathA_01_return_source_and_balance.md) means matter-to-wall backreaction from the confinement energy. That is not a global replenishment calculation.

**Remaining question:** determine the rate, driving ensemble, exchange work, interface motion and long-term brane/bulk balance from compatible laws. The banked expansion interpretation is a postulate, not a computed cosmology. The [order/energy inventory](order_conversion_throat_energy_bridge.md) already distinguishes conversion work from face traction and chemical transfer power, corrects an erroneous extra density factor in order work, and warns that rest-bulk wave calculations do not calculate power from steady return flow. Pressure equality across a stressed interface is not required; consistent total traction, flux and work accounting is.

## 2. Thickness and optical response have several existing benchmarks

| Suggested investigation | Existing calculation | What remains |
|---|---|---|
| Density response to drainage | [Fixed-width carrier calculation](../software/stage1_solver/reports/drain_density_thickness.md): far depletion has leading `r⁻⁴`; the largest-domain measured doubling exponent is `4.062843`. | A physical optical coupling and its source normalization; density depletion alone does not supply the required optical tail. |
| Width under drain face loads | [Active drain width](../software/stage1_solver/reports/active_drain_width.md): carrier face load, imposed-width pressure derivative, ensemble-dependent restoring stiffness and distributed-load asymptotics. | Net load including receiving material and interfaces, selected exchange ensemble and a freely responding width profile. |
| Thickness versus density | [Neutral material patches](../software/stage1_solver/reports/neutral_patch_width_pressure.md): identical column loss can accompany opposite density changes depending on compression versus exchange. | Which mixture the actual drain produces. |
| Prestrain and wave stiffness | [Finite-strain material and puncture tests](../software/stage1_solver/reports/mouth_polyconvex_puncture.md): acoustic tangents, cavity frequencies and different wave-work responses for bonded versus reformed cores. | A far-brane optical sensitivity at controlled density, order and strain. Cavity-frequency changes are not that measurement. |
| Bulk loading and thickness-dependent speed | [Angular slab](../software/stage1_solver/reports/optical_matter_and_bulk.md) and its [source](../software/stage1_solver/tools/mouth_torsion_guided_power.py): positive bulk-tail energy, guided power and a low-frequency loaded-speed expression. | Transfer to the selected optical channel, both polarizations, actual receiver and throat geometry; a controlled thickness sweep has not been established by this audit. |

For the last row, the existing source has `c_low² = C H_slab / (ρ_s H_slab + 2√(ρ_b I_ref))` in its lossless low-frequency limit. Here `I_ref` denotes the source's reference-slip inertia named `H`; it is **not slab thickness**. The implementation tests equal core/bulk angular densities and fixes slab width to 64. This is already a conditional mechanism with explicit thickness dependence, not just an assertion that “bulk inertia stays fixed.” It is a two-face angular medium with specified sliding references; no actual R4 thickness/optics calculation follows from it. Its dissipative and low-frequency limits differ, and a different bulk loading can open a radiation channel.

The review's optical-sensitivity matrix is a useful way to organize the remaining comparison. Specify fixed frequency or wave number, polarization, phase versus group speed, and relaxed versus held material variables. The speed-only condition `δc_γ/c_γ = −2GM/(c²r)` applies when flow and geometric contributions are absent and distances/time use the stated far-reference convention. It is a target, not a measured derivative.

Keep the one-sided receiving geometry separate from the two-face slab. Identify both relevant interfaces and their stresses before transferring a width law. The proposed moving `1/r` thickness profile raises a further conservation/inertia question: finite gradient energy does not settle the transport needed to translate its extended material deficit. No completed calculation of that moving profile's inertia was located in this audit. Record it as a proposed diagnostic with compressibility, exchange and outer conditions specified, not an established divergence or rejection of thinning.

## 3. Angular zero modes and moving sources were already tested

The [resting-brane calculation](../software/stage1_solver/reports/resting_brane_electric_shear.md#2-let-shear-carry-electric-flux-directly) explicitly identifies the zero-restoring longitudinal coordinate of `D=curl W`, `H=∂ₜW` and the magnetic Gauss initial condition. It does not claim that two transverse propagating modes exhaust the material degrees of freedom.

The later [mechanical angular lattice](../software/stage1_solver/reports/mouth_torsional_light.md) goes further:

- It counts **four physical zero-stiffness motions** at nonzero wavevector, including corner rotations and an edge-gradient motion. They can carry kinetic energy.
- In the tested periodic `15³` box a single-edge impulse deposits `0.186488802823` of its kinetic energy in that subspace. A closed square drive gives `1.45×10⁻³⁰`, consistent with cancellation.
- With site rolls allowed to settle, the contact torque closes into loops and does not drive the longitudinal zero mode. Fixing those rolls gives nonzero torque divergence. This is a physical constitutive/timescale distinction, not permission to delete marked material motions as a gauge choice.

The [moving mirror-mouth report](../software/stage1_solver/reports/moving_mirror_mouths.md) also already contains two distinct constructions. Prescribed textures produce space-time plaquette currents satisfying discrete continuity. A separate finite-sphere calculation uses prepared nonzero flux sectors, patched static potentials, a global zero-flux perturbation, moving contacts and an outgoing angular wave. It includes dipole-power and detector comparisons. The texture is not dynamically evolved as the source of the wave solver, and ordinary intake is absent from the texture test.

The review's `D=curl W+D_q` identity is a valid warning for that proposed decomposition: with `H=∂ₜW` alone, it fixes the represented current to `−∂ₜD_q`. It should not be treated as a demonstrated inconsistency of the already tested patched moving-boundary construction. The outstanding integration is the actual throat's charge transport, contact kinetics, zero-mode excitation and total translational momentum. Existing held-contact comparisons even show that identical static and held angular responses can conceal a translation-sensitive coupling that changes emitted power.

## 4. Charge selection, retention and support are separate—and binding was included

[Flux-addition energy](../software/em_charge_attribute/reports/flux_addition_energy.md) computes the positive exterior cost and shows why a constant linear charge-binding coefficient fails across its radius family. [Collar coherence energy](../software/stage1_solver/reports/mouth_coherence_energy.md) then includes gradient cost, curvature-dependent binding, saturation and the exterior field in one sector comparison. Its favored contribution scales as **negative `1/R`** relative to the chosen incoherent reference, and the report explicitly states that this contribution alone favors shrinking.

The later [free-flux test](../software/stage1_solver/reports/mouth_free_flux.md) allows angular/radial redistribution and invalidates an earlier neutral-sector lower bound at the old parameters. A revised wider-collar parameter set establishes a conditional one-unit sector ordering with bounds over all admissible fields. Keep that correction: the earlier restricted comparison is not an unrestricted proof. Radius, flux spacing, curvature binding, handed preference and access to a comparison reservoir remain inputs.

[Collar transmission](../software/stage1_solver/reports/mouth_collar_charge_transmission.md) separately tests whether prepared winding reaches the exterior or is screened by feed attachment. Neither this retention test nor fixed-radius energy ordering demonstrates dynamical formation or free-radius stability.

A physical support test must differentiate the full energy appropriate to its driving ensemble—field, binding, crystal, order, circulation, carrier and any occupied modes—with reservoir work counted consistently. Count shared terms once. The review's electric/gravity force ratio belongs in the target map, but no independent physical-throat derivation of its observed hierarchy was located here. The existing [charge/gravity scaling test](../research/pde_ledger_v3/_measurements/charge_gravity_source_scaling.json) already rules out one amplitude setting both intake proportional to mass and a common electric unit across unequal masses under its stated proportionality assumptions. It does not determine the force ratio.

## 5. A shared response inventory should reuse existing measurements

| Response | Existing starting point | Common-model gap |
|---|---|---|
| Compressibility | Carrier equation and neutral compression tests | Same state, density convention and driving ensemble as the throat. |
| Static/incremental shear | Finite-strain acoustic tangents and cavity wave work | Far optical channel, reference registration and slow attachment. |
| Surface tension and width stiffness | Order-interface energy; density-relaxed versus sealed width laws | Actual two-interface net response and selected thickness. |
| Angular stiffness and inertia | Angular lattice torque, power and zero-mode tests | Physical realization and recoil of the moving material. |
| Conversion energy | Order-work inventory and face mechanical/chemical power split | Rate law, curved front and sustained budget. |
| Brane–bulk exchange | Projected flux/conversion identities and finite-frequency interface response | Background return and perturbation response in one preparation. |
| Material slip | Radius-family force/inertia tests; collar/feed screening | One mobile supported charged object. |
| Internal-mode coupling | Trapped-mode work, occupation tests and angular detectors | Selected occupation, lifetime and common source/light coupling. |

For common source and target ratios in the stated drain-response law, `G_eff = (C/M)(D/M)/(4πρ₃)` is the resulting normalization. It is conditional bookkeeping, not a newly measured universal constant. Current fixed-depth rigid mouths fail the universal `C/M` comparison. Additional leading interactions must be included before interpreting this as the full gravitational strength. [Radius comparison](../software/stage1_solver/reports/mouth_radius_pivot.md)

## 6. Disposition of the proposed next investigations

Retain the five suggested lines for discussion, with narrower scopes: optical susceptibilities extending existing wave/strain laws; total width response beyond the measured carrier load; physical excitation/control of known angular zero modes; full free-radius charged-throat energy beyond fixed-radius sector selection; and return/conversion kinetics beyond the existing conservation identities. None is a new blank sector. None is launched by this audit or made a prerequisite for discussing the others.

The foundational ontology, current material hypothesis, candidate mechanisms and observational targets should remain distinct. The supersolid/coherent-superfluid material premise can be revised through an explicit hypothesis change if evidence requires it; the present audit makes no such change. Preserve the [blind radius-three guardrail and paused R4 state](../software/stage1_solver/reports/mouth_r4_pause10.md).

## Evidence provenance

The angular, moving-mouth, free-flux and bulk-optics manifests record working base `df13acaa`; the neutral-width manifest records `1dc45d09`. Their per-run source hashes, saved output and review scopes are more specific than those working-base labels. This audit checked the current source hashes against the recorded pins for the angular impulse/contact, space-time current, translating-sphere and guided-power scripts; all five matched. The source results remain conditional standalone preparations, not production throat measurements.

[Angular measurements](../research/pde_ledger_v3/_measurements/mouth_torsional_light.json) · [Moving-mouth measurements](../research/pde_ledger_v3/_measurements/moving_mirror_mouths.json) · [Free-flux measurements](../research/pde_ledger_v3/_measurements/mouth_free_flux.json) · [Bulk-optics measurements](../research/pde_ledger_v3/_measurements/optical_matter_and_bulk.json) · [Neutral-width measurements](../research/pde_ledger_v3/_measurements/neutral_patch_width_pressure.json)
