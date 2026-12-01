# B-1 output selectors and integration contract

These are author-written post-baseline controls, not an independent review. Use only completed result files and retain the stated sample/window limits. The frozen evidence is unchanged.

## Per-run inputs and outputs

The four output stems are `e1_L64`, `e2_L64`, `e1_L96`, and `e1_L128`, under `calculations/option_b/em/`. Each has `<stem>_config.json` and `<stem>_results.json`. The common producing source is `calculations/option_b/em_maxwell_crosscheck.py`.

For every result, select the configuration at `/config/physical`, producing-source hash at `/source_sha256`, configuration hash at `/config_sha256`, and frozen-input hashes at `/input_sha256`. Completion requires `/status == "completed"`, exactly one row with `test="completed"`, and the complete sample-time inventory `0,1,...,30`. The producing run attempts a runtime checkpoint-path annotation after the completed row; that optional annotation can fail without overwriting the completed numerical JSON. Take hashes only after the inner guard reports terminal status, and read EXECUTION_STATUS.json to distinguish numerical completion from process success. Checkpoint files are runtime-only and not inputs to any reported result.

## Direct frozen-dual cross-check

Only the two L=64 runs have `test="frozen_dual_comparison"` rows. Select by `quantity`, not by an unverified numeric row index:

| Quantity | Meaning | Units |
|---|---|---|
| `X` | Largest absolute Cartesian position-component difference | EM-box length |
| `velocity` | Largest absolute velocity-component difference | EM-box length/time |
| `acceleration` | Largest absolute acceleration-component difference | EM-box length/time² |
| `electric_force_by_source` | Largest target/source/component electric-force difference | EM-box force |
| `magnetic_force_by_source` | Largest target/source/component magnetic-force difference | EM-box force |
| `total_force` | Largest total-force component difference | EM-box force |
| `uniform_E` | Largest uniform electric-field component difference | EM-box electric field |
| `total_energy` | Largest absolute total-energy difference | EM-box energy |
| `field_momentum` | Largest field-momentum component difference | EM-box momentum |

The reported key is `max_absolute_discrepancy`. The sampled window is `[0,30]` at 31 common integer times. Where present, `max_discrepancy_over_reference_peak` divides by the maximum absolute reference component over that whole window. Magnetic forces vanish by collinear symmetry, so their near-zero reference peak is not a useful relative-error scale; use their absolute discrepancy. These rows compare a separately implemented standard-Maxwell E,B solver with frozen dual-action body observables. They do not compare unavailable full frozen field states or assert an experimental test of Maxwell theory.

## Conservation and harmonic-sector diagnostics

For each run, the unique `test="summary"` row gives `max_absolute_energy_error`, `max_relative_energy_error`, `max_momentum_error_norm`, `max_gauss_relative`, `max_magnetic_gauss_L2`, and `max_uniform_identity_absolute_residual`. These maxima refer to recorded integer-time diagnostics. The per-sample fields remain under `test="sample"` rows and include every raw quantity used in the summary.

`uniform_E` is measured directly from the evolving zero Fourier coefficient. `integrated_current_uniform_E` separately evaluates the body-displacement identity. The zero mode is never overwritten or projected in evolution. E2 has a reflection-symmetric neutralized like-charge preparation; its vanishing net current and harmonic field are preparation-specific.

## Box-size and point-charge diagnostics

Run `summarize_em.py` using `summary_config.json` only after all four input controls complete. Its output is `summary_results.json`.

- Select `test="box_endpoint"`, `name="e1_L64"`, `"e1_L96"`, or `"e1_L128"`. Keys `uniform_E`, `uniform_E_times_volume`, `dipole_displacement`, `separation`, and `dx` show the actual free-trajectory harmonic scaling and the slightly different requested spacings. Endpoint time is 30.
- Select `test="box_pair"` by `first` and `second` names. `uniform_E_magnitude_ratio`, `inverse_volume_ratio`, `uniform_effective_power`, and `dipole_displacement_ratio` are diagnostics. The exponent is a two-point descriptive ratio, not a fitted or imposed physics law.
- Select `test="window"` by `name` and `body=1|2`. All means are arithmetic means of pointwise ratios at integer times `24,...,30`, not ratios of averaged forces. The seven mean keys begin with `live_over_open_point_LW`, `live_over_open_point_LW_plus_uniform`, `live_over_box_rescaled_LW`, `live_over_box_rescaled_LW_plus_uniform`, `live_over_source_frozen_image_LW`, `live_over_source_frozen_image_LW_plus_uniform`, or `partner_force_over_open_point_LW`, followed by `_mean` (or `_minus_one_mean`).
- `test="LW_diagnostic"` rows retain each constituent value, the retarded-time residual, the point-field factor, source/target speeds, transverse-velocity check and raw uniform-field contribution.

The source-frozen image approximation holds the source at its initial position and evaluates its periodic-minus-point electrostatic force at the current target. It is distinct from freezing both positions. None of the approximate LW or image calculations feeds back into the evolution. They retain finite Gaussian widths, a nonrelativistic open self-mass approximation, initial static images and startup/self-force effects. Only the direct standard-versus-dual torus comparison is exact at the common discretization; no assertion says that all point-charge comparator residuals scale as inverse volume.

## Author code audit

The standard-Maxwell RHS is independently encoded as `E_dot=c_gamma² curl B-j/epsilon`, `B_dot=-curl E`. The position RHS is the current velocity and the velocity RHS is the gathered Lorentz force divided by assigned support mass. Source and force use the same q. The RK4 accumulator has stages at `0, 1/2, 1/2, 1` with weights `1,2,2,1`. Gaussian deposition and gathering are paired under the stated Fourier normalization. Energy uses `epsilon E²/2+B²/(2 mu)` and field momentum uses `epsilon E×B`; the background charge is static. This is an author implementation audit, not independent scientific clearance.

## Execution provenance

Select `EXECUTION_STATUS.json` records by `name`. `numerical_completion` verifies the full 31-sample inventory and producing hashes. `guard_child_outcome`, `guard_outer_outcome`, and `observed_outer_launcher` retain the actual terminal outcomes separately; a missing outer receipt is not reconstructed. The literal optional checkpoint annotation exception is preserved in `literal_terminal_stderr`. The EM summary has a corresponding `test="execution_status"` row per case. This metadata exception is not represented as a failure of the measured dual–Maxwell comparison, nor is the comparison used to erase the nonzero process exit.
