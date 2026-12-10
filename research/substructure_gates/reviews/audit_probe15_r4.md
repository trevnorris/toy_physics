## Blockers

**`evaluate_run_valid` still accepts incorrect measurements for both early dark ports.** In memory, I set zero-phase `P_D2_num` and phase-π `P_D1_num` to `1.001 * erfc(5)/4`, then set `pre_switch_tail_frac_t060` to twice that value. Those three changes produced `(True, True, True, 4, 4)`. Both measurements have relative error `0.000999999999999903`, above `1e-8`. The validator derives its reference from the editable saved tail fraction. The fixed preparation supplies an independent reference of `erfc(5)/4`. [Validator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2012)

All four requested **single-field** mutations were rejected. Changing either raw dark-port measurement alone, setting `max_port_prob_err = 1.0`, or setting `max_port_sum_err = 1.0` each returned `(True, True, False, 4, 4)`.

## Major

**The validator can certify a missing early phase-π preparation.** Changing only the early π row’s `dphi_rad` to `0.0` left two early zero-phase rows and no early π row. `run_valid` remained `True`. The validator selects the π measurement by list position without checking its recorded phase and switch time. [Row selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2015)

Both specific Round 3 Major tests now pass:

- **P15B.** The unmodified in-memory reduction reproduced the complete saved P15B record. Substituting always-ON numerical ports for early phase π alone, before error reduction, gave `P_D1_num = 3.749399456654644e-33`, `P15B.passed = False`, and `run_valid = False`. In the control, zero-phase D2 and phase-π D1 each measured `3.843649486070204e-13`. Against `erfc(5)/4 = 3.843649486070088e-13`, each absolute error was `1.1612032524853294e-26` and each relative error was `3.021095593377307e-14`. [Switch gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:1014)
- **P15C.** For fixed positive `u0`, stdout gives the exact condition `delta_e=0 iff |grad(th0+dth)|^2=|grad th0|^2`. It separately reports `delta_e(unif/rev-2kx/aligned+dk)=0/0/+` and `e_final(cancel-kx)=0`. [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe15_3d_brane_bulk_photon_pilot_wave_stdout.txt:17)

## Minor

Changing only `early_dphipi_dark_port_P_D1` to `1.001 * erfc(5)/4` also left `run_valid = True`. The formatter then printed `dark P2/P1=3.84e-13/3.85e-13, max rel=3.02e-14`. The raw phase row remained correct, but the displayed π leak and displayed maximum relative error contradict each other. [Summary comparison](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:2052) · [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_brane_bulk_photon_pilot_wave.py:1872)

## Predicate and provenance verification

Independent replay from the unmodified JSON returned **True for all seven predicates**: `P15A.passed`, `P15B.passed`, `P15C.passed`, `P15D.passed`, `all_modules_passed`, `run_valid`, and `all_modules_executed_ok`. The count was **4/4**. Replay used saved symbolic and finiteness flags where raw operands were unavailable. All six prior saved-record injections, all eight pre-reduction nonfinite port injections, and all 885 nonfinite or overflow mutations across 295 numeric leaves were rejected. [Saved JSON](/var/projects/toy_physics/research/substructure_gates/results/probe15_3d_brane_bulk_photon_pilot_wave_results.json)

The script bytes, JSON hash field, and stdout hash line agreed on SHA-256 `430f9df2a6d96f30cd949de10ab701ead9d4480363347d7680f6c9f9cf6de2fa`. The script AST contained **0 `Assert` nodes and 0 RNG uses**. `format_stdout(json_data)` reproduced all **2,468 bytes**, including the final newline. The audit read only the four authorized repository files and made no edits.

NEEDS REVISION