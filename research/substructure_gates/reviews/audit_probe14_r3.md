## Blockers

The Round 2 Maxwell blocker is resolved. Reversing the finite Maxwell coefficient produced an absolute error of `0.04166666666667093`. The finiteness check stayed `true`, the coefficient-match and required-sign checks became `false`, and both `P14D.passed` and `run_valid` returned `false`. Independently falsifying each species’ finiteness, coefficient match, or required sign also failed both predicates in all nine tests. The saved scalar, Dirac, and Maxwell coefficients match \(+1/192,\ +1/96,\ -1/48\) in units of \(\Lambda^2/\pi^2\), with maximum numerical error `4.2674197509029455e-15`. [Per-species checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:815) · [Module predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:880) · [Run predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:997)

## Major

Both NaN false passes are resolved. In-memory tests injected one NaN at a time into the source’s aggregation code, before either error maximum was updated.

| Injection | Finiteness flag | Error aggregation | Module `passed` | `run_valid` |
|---|---|---|---|---|
| Berry flux at either grid order, for each of four node and anisotropy cases | `all_bdg_flux_finite=false` | Error and drift both `+inf` | `false` in 8/8 | `false` in 8/8 |
| Magnetic integral at either grid order, for each of four fields including \(b=1\) | `all_mag_values_finite=false` | Relative drift `+inf` | `false` in 8/8 | `false` in 8/8 |

The previously cleared P14B mass checks also held. The five saved mass pairs reproduce maximum relative error `2.231390414205607e-12` at \(M_0L=6\) and maximum absolute error `7.879807917277049e-14` at \(M_0L=2\). Setting either error exactly at its strict limit failed both predicates. [Berry aggregation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:205) · [Magnetic aggregation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:626) · [Mass checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:510)

## Minor

All three source corrections are present. The Dirac heat-kernel trace gives \(\mathrm{Tr}(a_1)/R=4(1/6-1/4)=-1/3\) before the fermion determinant sign is applied. P14C identifies the computed observable as \(\operatorname{Im}\mathcal L_{\rm eff}/m_e^4\) and assigns \(2\operatorname{Im}\mathcal L_{\rm eff}\) to vacuum-persistence decay per unit four-volume. P14D describes positive and negative Einstein–Hilbert coefficients and leaves dynamical spin-2 stability open. [Dirac trace](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:80) · [Electric observable](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:658) · [EH signs](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:785)

## Predicate and provenance verification

- **All seven predicates recomputed to `true` from JSON alone:** `P14A.passed`, `P14B.passed`, `P14C.passed`, `P14D.passed`, `all_modules_passed`, `run_valid`, and `all_modules_executed_ok`. The module count was `4`. The execution flag specifically checks that all four saved `passed` fields are Booleans. The replay used the saved symbolic checks and recomputed numerical aggregates from individual records where available. [Saved results](/var/projects/toy_physics/research/substructure_gates/results/probe14_3d_weyl_dirac_brane_medium_results.json)
- **Script SHA-256 matched exactly** across the on-disk bytes, JSON, and stdout: `75d3c04eb059a621edacab23bd85de545653ab68e172cae0b7e6b9c41023948e`. AST inspection found **0 `Assert` nodes and 0 script-level RNG uses**. [Script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py) · [Recorded digest](/var/projects/toy_physics/research/substructure_gates/results/probe14_3d_weyl_dirac_brane_medium_stdout.txt:2)
- **Stdout matched byte for byte.** Executing only the isolated formatter on the saved JSON reproduced all **1,944 bytes**, including the final LF. The audit was read-only and confined to the four authorized files. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_weyl_dirac_brane_medium.py:930) · [Recorded stdout](/var/projects/toy_physics/research/substructure_gates/results/probe14_3d_weyl_dirac_brane_medium_stdout.txt)

SCOPED CLEAR