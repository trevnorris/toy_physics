# Independent local review A: material-response experiments

**27 November 2026. Local independent review; formal named project review remains pending.** Reviewed the primary script, result report and antecedent angular-contact and guided-mode sources. Independently checked six optical points with a separately authored high-precision solver. Angular-roll and thickness observations below are source-level review, not independent numerical reproduction of those sectors. No production state was read or changed; radius three remains blind.

[Independent check source](../tools/force_response_review_a.py) · [Guarded command, hashes, literal output and results](../../../research/pde_ledger_v3/_measurements/force_response_review_a.json)

## Optical verification

The check imports neither the primary experiment nor the original guided-mode implementation. It uses 45-digit bisection of the traction-impedance equation, implicit derivatives of that equation for group speed and fixed-frequency width sensitivity, and the effective-modulus storage coefficient `M−ω∂M/∂ω` for an independent energy calculation. The parent executed this reviewer-authored source through the required host guard. The recorded exit is zero, limits verified, with 1 GiB memory, zero swap and no time limit.

The checked points are widths 40, 80 and 160 at `ω/ω₀=0.12`, plus width 80 at ratios 0.6, 1.6 and 2.5. Phase and group speeds agree with the primary report at its six-decimal display precision. The implicit width sensitivities preserve the primary signs; finite-difference departures are consistent with the primary's reported step changes. Examples:

| Width | `ω/ω₀` | Primary finite-difference sensitivity | Independent implicit sensitivity |
|---:|---:|---:|---:|
| 80 | 0.12 | `0.2698486293364866` | `0.2698486446948857` |
| 80 | 0.60 | `0.43180642424294285` | `0.43180617406388244` |
| 80 | 1.60 | `−0.11499047175530554` | `−0.11499120907230824` |
| 80 | 2.50 | `−0.038930874304811916` | `−0.038931135211068245` |

All six independent points pass the script's `10⁻³⁰` absolute group-speed/storage-speed agreement check. This verifies the stated conditional branch comparison, not the microscopic material hypothesis, a gravitational normalization or production-throat optics. Only one polarization of the nodeless even-depth branch in a symmetric lossless two-face slab is checked. Loss of that selected branch is not a full mode census. The optional one-free-face/one-loaded-face control was not executed.

## Source-level checks and correction

- **Dynamic site rolls:** the all-site matrix retains inertia and passive damping. Only the unforced common rotation is assigned zero amplitude; no material site is grounded. The gradient-torque fraction is an unweighted Hodge projection, correctly distinguished from radiated longitudinal power and the complete four-zero-mode response. Actuator work and damping loss use a consistent harmonic convention. Changing inertia leaves the static contact energy fixed.
- **Moving thickness:** the profile, static energy and reversible kinetic functional are explicit hypotheses. Lateral flow and exchange share continuity. Constant local inertance and a potential-flow half-space are physically different assumptions. The report correctly calls the outer scale an infrared cutoff rather than a solved box, and distinguishes fixed-density material-volume thickness from ordered thickness changed by conversion. No physical throat mass or global return law is established.
- **Addressed wording finding:** “Slow relaxation supplies…” was replaced with “A drive slow compared with roll equilibration supplies…”. Equilibration must occur within the drive timescale for the static transverse-source result to apply. The corrected report preserves that limitation.

**Verdict:** “Scoped clear for the six independently checked conditional optical points, their phase/group-speed distinction and fixed-frequency width-sensitivity interpretation; source-level review finds no remaining substantive defect in the stated angular-roll and imposed-thickness scope. This review does not independently reproduce those two sectors or supply formal project acceptance.”
