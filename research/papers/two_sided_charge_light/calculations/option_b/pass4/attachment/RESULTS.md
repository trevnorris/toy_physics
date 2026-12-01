# Attachment-change bare-null split

All three author-written post-baseline diagnostic evolutions completed with guarded exit 0, verified containment, an 8 GiB cap, zero swap and no deadlines. They are **not yet independently reviewed**. Frozen evidence and producing sources/configurations remain unchanged. These new evolutions supply the velocity-dependent diagnostics absent from the historical scalar outputs; they are not saved-state reductions.

## Preparation and exact selectors

All runs evolve the same 32³, 491,522-coordinate lattice through substrate time `45.43806803362532 = 2T`, with `T = 22.71903401681266`. A and B use actual step `0.0399982993253744` and 1,136 steps. C uses the explicitly selected **C_mismatch_01_refined** preparation, actual step `0.0199991496626872` and 2,272 steps. Each emits 105 samples. Every reported post-drive mean is the trapezoidal time mean of the 53 samples satisfying `t >= T`, over the actual sampled interval `[22.879027214114156, 45.43806803362532]`.

| File | Split summary | Original scalar summary | Baseline comparison | Completion |
|---|---|---|---|---|
| `A_open_transfer_results.json` | `/rows/109` | `/rows/108` | `/rows/110` | `/rows/111` |
| `B_closed_loop_results.json` | `/rows/108` | `/rows/107` | `/rows/109` | `/rows/110` |
| `C_mismatch_01_results.json` | `/rows/108` | `/rows/107` | `/rows/109` | `/rows/110` |

Append the field names below to the split-summary selectors. All energies use the preparation's native lattice-energy units.

| Case | `post_E_zero` | `post_E_longitudinal_zero` | `post_E_corner_zero` | `post_E_harmonic_zero` |
|---|---:|---:|---:|---:|
| Open A | `1.6592714524036785e-9` | `1.6592712536709802e-9` | `4.478160489701067e-38` | `1.987326986187286e-16` |
| Closed-loop B | `7.362487408375506e-39` | `7.326956252009105e-39` | `3.552872777310933e-41` | `2.4285932889070684e-45` |
| Refined 1% mismatch C | `1.591715800676104e-14` | `1.5915855023272367e-14` | `5.880284451180316e-41` | `1.3029834886777114e-18` |

The resolved A and C longitudinal fractions (`post_fraction_E_longitudinal_zero`) are respectively `0.9999998802289414` and `0.999918139690005`. Their excitation is longitudinal rather than internal corner-slider drift under this bare-null decomposition. A retains its open contact, so its energy includes reactive motion and cannot all be labeled permanent free drift. C returns to exact closed-loop forcing after the mismatch interval. B's entire split is at roundoff; ratios among its components have no resolved physical meaning.

The independent non-subtractive longitudinal norms give `1.6592712536709787e-9` (A), `7.326607276466518e-39` (B), and `1.5915855023272354e-14` (C), in `post_E_longitudinal_zero_direct`. The subtraction definition reproduces the exact Stage 2 diagnostic; neither definition is fed into the evolution or clipped to a target.

## Magnetic-field identification remains restricted

The native backward edge-velocity divergence has two distinct diagnostics:

| Case | `post_edge_velocity_divergence_l2` (full state) | `post_bare_null_edge_velocity_divergence_l2` |
|---|---:|---:|
| A | `0.00008042662755063921` | `0.00008042630152758898` |
| B | `2.090152863128589e-7` | `3.292624002522695e-20` |
| C | `3.1724841216590995e-7` | `2.3770397405531766e-7` |

These are time means of native discrete L2 norms, not SI magnetic-charge densities. The B full-state divergence is resolved even though its bare-null divergence is at roundoff. The complementary non-null lattice motion therefore contributes; its allocation between acoustic and gapped branches was not measured here.

The frozen dimensional audit labels `W_EM = turn_charge U_angle/a_lat` and the `I+2J` inertia as **“One isotropic continuum lattice polarization normalization.”** `mouth_torsional_light.md`, §Power, derives that inertia for the long transverse wave with moving corner references. Neither source supplies an exact Maxwell identification of every finite-wavevector edge velocity in the full fifteen-coordinate lattice. Bare-null orthogonality uses the mass-weighted edge-plus-slider metric; it does not impose zero divergence on the raw three-component edge velocity of every other branch. Thus B demonstrates suppression of bare-null excitation, **not exact full-lattice magnetic Gauss**. Extending `B ∝ raw edge velocity` to all branches would make its nonzero full-state divergence an additional obstruction. The A/C longitudinal result identifies a specific obstruction under the continuum curl-field map without silently solving this broader material identification.

## Budgets and historical comparison

All ten stored scalar fields in each `baseline_sample_comparison/maxima_absolute_discrepancy` are exactly `0.0` across 105 matched historical samples. This reflects the unchanged integration and is not an independent scientific review. New all-step maximum energy/work discrepancies are `3.225564527634159e-13` (A), `1.9616944909777259e-13` (B), and `4.905845188036905e-14` (C). The C null channel is smaller than its full-system budget discrepancy and is resolved through direct projection, not total-energy subtraction. A's historical recovered summary reported the maximum over its emitted samples (`3.2183958094345903e-13`), whereas the new summary retains the original loop's all-step maximum; no sample has changed.

## κ source-audit qualification

As detailed in `SOURCE_AUDIT.md`, κ is the **kinetic** intake coefficient: `δQ_d/Q_d0 = κ K_kin/(Mc²)`. The covariant scalar completion gives `Q_d(u)/Q_d0 = sqrt(1-u²/c²)` and κ=−1 for charged and neutral support. This does not mean zero response to their static rest energies. The conditional internal-kinetic anomaly is `(κ−1) ΔK_int/(Mc²)`, unless supporting stresses also source. The separate leading electric-binding source deficit follows from the radius independence of `q₁q₂/(4πεd)`; it must not be identified with κ itself. No scalar stress-trace completion is supplied by this audit.
