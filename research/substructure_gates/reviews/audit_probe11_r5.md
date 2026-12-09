## Blockers

None.

## Major

None. The R4 wave-speed reporting defect is fixed. The classifier factors the characteristic polynomial over \(\mathbb Q\), preserves multiplicities, and exports both `phys_eigs_40digit_real` and `phys_eigs_40digit_imag`. I verified the exact linear quotient, the exact rational quadratic discriminant and cancellation-resistant Citardauq formula, and the Cauchy-bound-based `maxn` on independent irreducible cubic and quartic tests. [Root evaluator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:722) · [Spectrum export](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:931)

- At \(a=2^{-320}\), the isolated classifier returns the negative speed `-1.0959046745042015e-193` twice. Its 40-digit string agrees with the independently evaluated analytic root to relative error `3.689746667074385e-40`. [Saved micro-speed control](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_results.json:485)
- At \(b=2^{30}\), \(\kappa=7/4\), and exactly \(45^\circ\), subtracting the two saved positive-speed strings gives `1.314251500014320638994e-19`, with relative error `1.132843770813476e-22` against the analytic split. [Saved 45-degree control](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_results.json:335)

## Minor

Both R4 Minors are fixed. The P11B helper now distinguishes the direct pointwise Hamiltonian gate from matched-node integrated energy scaling. The maximum pointwise residual across the four gated boosts is `9.073852780261404e-13`. P11C correctly limits its hyperbolicity decision to the supplied direction. The R4 example passes axially and gives two imaginary speeds transversely. [P11B helper](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:504) · [P11C scope](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:795)

One new editorial Minor remains. An inline comment counts seven adversarial controls. The code and saved results contain eight. [Control-count comment](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1028)

## Predicate and provenance verification

All seven predicates independently recomputed from saved JSON agree with the archive.

| Predicate | Recomputed | Checks passed |
|---|---|---:|
| P11A | `True` | 11/11 |
| P11B | `True` | 13/13 |
| P11C | `True` | 54/54 |
| P11D | `True` | 31/31 |
| `all_modules_passed` | `True` | 4/4 |
| `run_valid` | `True` | 10/10 |
| `all_modules_executed_ok` | `True` | 4/4 Boolean fields |

An independent transverse Maxwell reduction confirmed all eight control classifications. All 70 magnetic and five electric archived spectra agree with their analytic roots at the exported 40-digit precision. [P11C results](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_results.json:335)

The script SHA-256 matches both recorded copies exactly: `4d5939dba33f07770205972f08607f48ca0ce02c40603e5f1f09018f3ead3921`. The script contains **0 AST `Assert` nodes and 0 script-level RNG calls**. With saved JSON as its sole input, the isolated formatter reproduced **all 3,676 stdout bytes across 33 lines**, including the final newline. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_dbi_brane_throat.py:1947) · [Archived stdout](/var/projects/toy_physics/research/substructure_gates/results/probe11_3d_dbi_brane_throat_stdout.txt:1)

SCOPED CLEAR