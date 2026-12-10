## Blockers

None. The Round 4 coordinated mutation returned `(True, True, False, 4, 4)`. It was also rejected after I changed the early rows’ exact probabilities and tail fractions, and again after I made their numerical ports, error fields, and summaries consistent with the altered tail.

For the fixed preparation `L=1.0`, `sig=0.08`, each early dark port has independent target `erfc(5)/4 = 3.843649486070088e-13`. The injected value had relative error `0.000999999999999903`, above the `1e-8` limit. The validator computes the target from the preparation constants. [Analytic target and row checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:1992)

## Major

None. Changing only the early phase-π row’s `dphi_rad` to `0.0` returned `(True, True, False, 4, 4)`. Changing the phase or switch time separately on each of the six rows rejected all 12 mutations. The earlier always-ON regression also remained caught. Injecting always-ON ports for early phase π before error reduction made both `P15B.passed` and `run_valid` false. [Preparation checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2027)

## Minor

The Round 4 summary mutation is resolved. Changing either `early_dphipi_dark_port_P_D1` or `early_dphi0_dark_port_P_D2` alone to `1.001 * erfc(5)/4` returned `(True, True, False, 4, 4)`. [Summary checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2083)

**An error-reporting inconsistency remains.** Setting only `early_dark_port_max_rel_err = -1e-16` kept `run_valid=True` and printed `max rel=-1.00e-16`. The value recomputed from the ports was `3.021095593377307e-14`. Separately, setting either `max_err` or `port_sum_err` on the first row to `1.0` also kept `run_valid=True`. The physical gate uses recomputed errors, so these mutations affect the reported diagnostics. [Error recomputation and comparisons](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2046)

## Predicate and provenance verification

Independent replay from the unmodified JSON returned `True` for all seven predicates: `P15A.passed`, `P15B.passed`, `P15C.passed`, `P15D.passed`, `all_modules_passed`, `run_valid`, and `all_modules_executed_ok`. The count was **4/4**. Replay used saved symbolic and finiteness flags where raw operands were unavailable. All 885 nonfinite or overflow mutations across 295 numeric leaves and all 48 pre-reduction nonfinite port injections were rejected. [Saved results](/var/projects/toy_physics/research/substructure_gates/results/probe15_3d_brane_bulk_photon_pilot_wave_results.json)

The source bytes, JSON hash field, and stdout hash line agreed on SHA-256 `e76f0865fc6eacace0e1d34a4e2ec1083f5c04a18f691179fafa3361bfc25308`. The source AST contained **0 `Assert` nodes and 0 RNG uses**. `format_stdout(json_data)` reproduced all **2,468 bytes**, including the final newline. The audit read only the four authorized repository files and made no edits. [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe15_3d_brane_bulk_photon_pilot_wave_stdout.txt)

SCOPED CLEAR