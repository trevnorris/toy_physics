## Blockers

None. The independent scalar reduction and all six archived classifications agree.

## Major

**`evaluate_run_valid` still accepts a failed producer predicate.** On the conformal SM+\(3\nu_R\) row, changing only `W_net_units_1_over_192pi2` from `0.0` to either `5e-13` or `-5e-13` makes the producer’s exact cancellation predicate `False`. In both cases the validator returns `(True, True, True, 4, 4)` and accepts a `null` direct coupling alongside a nonzero weight. The validator allows an absolute weight error below `1e-12`, then chooses the coupling branch from the expected weight. The archived row itself is correct. Requiring exact equality for the integer-valued species weights would align replay with the producer. [Producer predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1207) · [Validator comparison](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1873)

## Minor

The archived scope wording resolves R2 Major #3. P16B and P16D limit minimal Levi-Civita Dirac coupling to fixing the induced one-loop Ricci contribution and allow an independent bare covariant torsion-squared term. Both tested \(c_3\) detunings retain a nonzero linearized static Newtonian response. Their respective \(\gamma_{\rm PPN}\) values, \(49/48\) and \(51/52\), both fail Cassini. Only the first also has a scalar ghost. These textual conclusions require separate inspection. Deleting the entire scorecard or reversing its 0PN conclusion leaves `run_valid=True` and stdout byte-identical. [P16B scope note](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_results.json:355) · [P16D scorecard](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_results.json:586)

The R2 Schwarzschild issue is resolved within the documented weak-to-moderate-field scope. With `x_hi = sqrt(3)` and `eps = 1e-110`, the helper returned `dphi = 2.0e-110` and `res = 0.0` without a warning or exception. All 12 archived deflections agreed with independent high-precision quadrature to within \(3.15\times10^{-16}\) relative error. [Schwarzschild helper](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:185)

## Predicate and provenance verification

For \(k_z\ne0\), independent elimination of \(f_{00}\) and \(f_{30}\) gave
\[
L_{\rm scalar,red}=2A\frac{A+3c_3}{A+c_3}(\omega^2-k_z^2)t^2,\qquad A=2c_1+c_2,\quad A+c_3\ne0.
\]
All 16 tetrad equations vanished on this solution at \(\omega=\pm k_z\). On the singular GR row, the constraint \(-4k_z^2t=0\) removes the scalar. The independent vector and axial checks also matched every row. [Reduction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:838) · [Archived scan](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_results.json:143)

| Row | Scalar kinetic coefficient | `has_prop_scalar_ghost` | Physical ghosts |
|---|---:|---|---|
| GR | `None` | `False` | None |
| Naive | +2.0 | `False` | Vector |
| \(c_1=0.26\) | \(-5049/25=-201.96\) | `True` | Vector and scalar |
| \(c_2=0.52\) | \(-5049/25=-201.96\) | `True` | Vector, axial and scalar |
| \(c_3=-0.98\) | −194.0 | `True` | Scalar |
| \(c_3=-1.02\) | +206.0 | `False` | None |

- **Mutation tests.** The validator rejected all five named R2 mutations. Across all 290 numeric leaves in its `modules` input, it rejected all 870 individual `NaN`, `+inf`, and `10**400` injections with **zero uncaught exceptions**. A separate whole-document finiteness check rejected all nine injections into the three numeric metadata fields outside that input. [Validator entry point](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1528)
- **Replay.** Using JSON as the sole run data, P16A–P16D, `all_modules_passed`, `run_valid`, and `all_modules_executed_ok` all replayed `True` on the unmodified archive. [Saved predicates](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_results.json:608)
- **Provenance.** Disk source, JSON, and stdout agree on SHA-256 `cb09b99f9615685039d24c164e50b8ed8aa9842f2a4abf433bd0ace6efe053bf`. The script has **0 AST `Assert` nodes and 0 RNG uses**. `format_stdout(json_data)` matched all **2,216 bytes**, including the final newline. No files were modified. [Archived stdout](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_stdout.txt:2)

NEEDS REVISION