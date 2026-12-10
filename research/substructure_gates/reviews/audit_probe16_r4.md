## Blockers

None.

## Major

None. The R3 species-weight finding is resolved. On each of the nine rows, `evaluate_run_valid` rejected both `+5e-13` and `-5e-13` perturbations and the nearest representable float on either side of the archived weight. All **36 of 36** mutations returned `run_valid=False`, including both signs on the conformal SM+\(3\nu_R\) row. [Exact weight comparison](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1873)

## Minor

- **Scorecard validation checks verdict prefixes.** Deleting `head_to_head_scorecard` or reversing the detuned-tetrad `0pn_free_fall` or `overall_status` label, separately or together, returned `(True, True, False, 4, 4)`. A reversal that preserves the prefix still passes. For example, `NONZERO STATIC RESPONSE is absent in both c3 detunings` returned `run_valid=True` with byte-identical stdout. The archived wording is correct. [Scorecard gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1965)
- **Two derived zeros still use tolerances.** With the conformal row’s weight held at exactly `0.0`, changing only `C_EH` to `5e-16` or only `G_N_over_G_ind_at_10TeV` to `1e-53` returned `run_valid=True`. Both archived values are correctly zero. Exact comparisons on the cancellation branch would also protect those two fields. [Derived-value checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1868)

## Predicate and provenance verification

- **Replay.** Using the JSON as the sole run data, all seven predicates replayed `True` against the archived measurements and symbolic-check flags: P16A, P16B, P16C, P16D, `all_modules_passed`, `run_valid`, and `all_modules_executed_ok`. The validator returned `(True, True, True, 4, 4)`. Independent checks also reproduced all six scalar and ghost classifications and all 12 archived deflections to within `6e-16` relative error. [Archived results](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_results.json)
- **Numeric sweep.** The validator rejected all **870 of 870** individual `NaN`, `+inf`, and `10**400` injections across its 290 numeric leaves. The whole-document finiteness check rejected all **9 of 9** injections into the three numeric metadata fields outside the validator’s input. No injection raised an exception. [Validator entry point](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_emergent_gravity_mechanisms.py:1528)
- **Provenance.** The source bytes, JSON, and stdout agree on SHA-256 `d06e8c5219b2257c5f323f0793f4dc322d4c0d51182f2825e59435255670da4b`. The source AST contains **0 `Assert` nodes and 0 script-level RNG uses**. `format_stdout(json_data)` matched all **2,216 bytes**, including the final newline. The audit modified no files. [Archived stdout](/var/projects/toy_physics/research/substructure_gates/results/probe16_3d_emergent_gravity_mechanisms_stdout.txt:2)

SCOPED CLEAR