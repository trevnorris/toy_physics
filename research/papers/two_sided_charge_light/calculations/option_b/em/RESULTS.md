# B-1 results: exact torus comparison and finite-box trends

**Author-written post-baseline supplement controls; not yet independently reviewed.** Four new standard-Maxwell E,B trajectories completed all 600 RK4 steps and all 31 integer-time samples over 0–30. The frozen 172-file evidence snapshot is unchanged. The numerical outputs are complete; each process subsequently exited 1 at an optional checkpoint-path metadata annotation. Missing outer receipts for E1 L64/L128 remain separate observations. [EXECUTION_STATUS.json](EXECUTION_STATUS.json) records the actual process outcomes, literal exception, numerical inventory, containment and hashes; a completed numerical comparison is not a clean-exit claim. No completed case was repaired or replayed.

## Same-torus comparison

The independent implementation evolves E,B and free Gaussian bodies directly. The two L=64 configurations match the frozen dual cases. The table gives maximum absolute component discrepancies at the 31 common samples; it gives neither unsampled-time maxima nor a full-field comparison, since frozen field states are unavailable. Units are the corresponding EM-box position, velocity, acceleration, force, field, energy and momentum units. The magnetic-force channel vanishes by collinear symmetry, so its tiny absolute discrepancy is more informative than division by its near-zero reference peak.

| Quantity | E1 L64 | E2 L64 | Selector in each `<case>_results.json` |
|---|---:|---:|---|
| `X` | `3.552713678800501e-15` | `1.2719587842569172e-14` | `/rows/32/max_absolute_discrepancy` |
| `velocity` | `2.498001805406602e-16` | `1.4432899320127035e-15` | `/rows/33/max_absolute_discrepancy` |
| `acceleration` | `1.1796119636642288e-16` | `2.710505431213761e-16` | `/rows/34/max_absolute_discrepancy` |
| `electric_force_by_source` | `3.2526065174565133e-18` | `6.613633252161577e-18` | `/rows/35/max_absolute_discrepancy` |
| `magnetic_force_by_source` | `1.1441564312464238e-20` | `1.6681244916325674e-20` | `/rows/36/max_absolute_discrepancy` |
| `uniform_E` | `1.6940658945086007e-20` | `0.0` | `/rows/37/max_absolute_discrepancy` |
| `total_energy` | `1.457167719820518e-16` | `1.3183898417423734e-16` | `/rows/38/max_absolute_discrepancy` |
| `field_momentum` | `8.023096076392733e-18` | `0.0` | `/rows/39/max_absolute_discrepancy` |
| `total_force` | `3.550762114890027e-18` | `8.131516293641283e-18` | `/rows/40/max_absolute_discrepancy` |

These differences support equivalence of the two implementations at the common discretization, including the harmonic electric mode. Maxwell–Lorentz dynamics were supplied as the equations; this comparison is code verification, not independent empirical evidence for the constitutive model. The larger boxes have no frozen same-grid counterpart.

## Conservation and zero-mode budgets

Every number below is a maximum over the same 31 recorded times. Selector prefixes are `e1_L64_results.json:/rows/41/`, `e2_L64_results.json:/rows/41/`, `e1_L96_results.json:/rows/32/`, and `e1_L128_results.json:/rows/32/`; append the first-column key. Energy/momentum/field residuals use EM-box units, and the explicitly relative residuals are dimensionless.

| Selector suffix | E1 L64 | E2 L64 | E1 L96 | E1 L128 |
|---|---:|---:|---:|---:|
| `max_absolute_energy_error` | `1.1220191442617988e-14` | `1.1667750099420005e-14` | `1.6903145549918008e-14` | `1.837419105754634e-14` |
| `max_relative_energy_error` | `5.119004591809948e-13` | `4.295352081164028e-13` | `7.637885602161909e-13` | `8.284884744591271e-13` |
| `max_momentum_error_norm` | `2.6216008575052113e-14` | `0.0` | `4.067926557958903e-14` | `4.435883086481836e-14` |
| `max_gauss_relative` | `8.779234674100956e-13` | `6.992213824450275e-13` | `1.208629692570889e-12` | `1.276884096563794e-12` |
| `max_magnetic_gauss_L2` | `2.2786632012927605e-18` | `2.7597222602568322e-18` | `2.6138997049079154e-18` | `2.7951828106603313e-18` |
| `max_uniform_identity_absolute_residual` | `8.978549240895584e-20` | `0.0` | `4.1928130889087867e-20` | `9.529120656610879e-21` |

The harmonic identity is evaluated independently from body displacement: `E_0 = −Σq_i[X_i(t)−X_i(0)]/(ε L³)`. Its right side never overwrites the evolved zero mode. E2 has exactly zero net harmonic response in this symmetric preparation.

## E1 box sequence

The requested grids are nearly matched in spacing, rather than exactly matched. Endpoint values at t=30 come from `summary_results.json` at the row prefixes listed below. The field column selects `uniform_E/0`; the last numeric column selects `uniform_E_times_volume/0`.

| L, N | `dx` | E₀,x | L³E₀,x | Row prefix |
|---|---:|---:|---:|---|
| 64, 95 | `0.6736842105263158` | `-1.0458684841047238e-05` | `-2.741681478971487` | `/rows/27` |
| 96, 143 | `0.6713286713286714` | `-3.55520729382226e-06` | `-3.145419880307131` | `/rows/74` |
| 128, 191 | `0.6701570680628273` | `-1.53997039006621e-06` | `-3.2295519834681325` | `/rows/93` |

The effective harmonic-field powers are **2.661** and **2.908**, with full literals below. The explicit inverse-volume factor is exact, while the freely evolving dipole displacement changes between boxes; this is not an exact fitted L⁻³ law for the whole solution. Select each key below from the listed row.

| Pair | `uniform_effective_power` | `uniform_E_magnitude_ratio` | `inverse_volume_ratio` | `dipole_displacement_ratio` | Row prefix |
|---|---:|---:|---:|---:|---|
| e1_L64 → e1_L96 | `2.6611891501568548` | `0.3399287145424944` | `0.2962962962962962` | `1.1472594115809385` | `/rows/94` |
| e1_L96 → e1_L128 | `2.9082458142504306` | `0.4331590995389085` | `0.421875` | `1.0267474952033218` | `/rows/95` |

## Separate late-window point-charge diagnostics

Each entry is the arithmetic mean of seven pointwise acceleration/comparator ratios at t=24,…,30. All use the open Gaussian electromagnetic-mass benchmark plus the assigned support mass; none modifies evolution. Column keys are, respectively, `live_over_open_point_LW_mean`, `live_over_open_point_LW_plus_uniform_mean`, `live_over_box_rescaled_LW_plus_uniform_mean`, and `live_over_source_frozen_image_LW_plus_uniform_mean`, appended to the listed `summary_results.json` row prefix. “Restored” means adding the measured harmonic electric force to that approximate comparator. The image convention holds the source at its initial position while evaluating the static periodic-minus-point force at the moving target.

| Case, body | Open point LW | Open + E₀ | Restored box-rescaled | Restored source-frozen images | Row prefix |
|---|---:|---:|---:|---:|---|
| e1_L64, 1 | `0.8854702463364406` | `0.9177275724842131` | `1.0370697106048683` | `1.0533395131590375` | `/rows/25` |
| e1_L64, 2 | `0.8756788696322254` | `0.9084885536834567` | `1.0267624098978358` | `1.0531745595849284` | `/rows/26` |
| e2_L64, 1 | `0.7508194114741834` | `0.7508194114741834` | `1.0072909018354033` | `0.9600153246567814` | `/rows/53` |
| e2_L64, 2 | `0.7508194114741834` | `0.7508194114741834` | `1.0072909018354033` | `0.9600153246567814` | `/rows/54` |
| e1_L96, 1 | `0.9848515886522734` | `0.9963757210958691` | `1.025061288673947` | `1.0287433365250824` | `/rows/72` |
| e1_L96, 2 | `0.9798555052412865` | `0.9916919041460296` | `1.0202534759663013` | `1.0262276562181685` | `/rows/73` |
| e1_L128, 1 | `1.0051629908755153` | `1.0101892702080768` | `1.0215548615178769` | `1.022968205456306` | `/rows/91` |
| e1_L128, 2 | `1.0011123729244797` | `1.0062839633375984` | `1.017607475608954` | `1.0198983885765047` | `/rows/92` |

The E1 open point-charge ratios move toward unity and cross it at L=128; this does not establish monotone residual closure. Restored box/image ratios decrease but still differ from unity by about 2% at the largest box. The direct partner-force/open-point-LW means remain `0.9887923750496215` and `0.9889608991341714` there (`/rows/91/partner_force_over_open_point_LW_mean` and `/rows/92/partner_force_over_open_point_LW_mean`). Finite Gaussian averaging, uncontracted supports, startup/self-force dynamics, initial periodic images, the approximate dressed mass and the finite 24–30 window remain distinct limitations. No single inverse-volume law removes these effects or supplies an exact open point-particle dynamics limit.

All raw pointwise values, retarded-time residuals and source/transverse-velocity diagnostics remain in [summary_results.json](summary_results.json). Producing scripts/configurations and selector definitions are in [README.md](README.md) and [SELECTORS.md](SELECTORS.md). The ordinary standalone pipeline regenerates this summary from completed data and serialized execution provenance, without any physics or CAS replay.
