# Stage M1c-ext methods and measurements

## Ensemble and twist construction

[4+1D SUBSTRATE INPUT] Sixteen archived zero-persistent-flux 8⁴ × 24 fields have βₒᵤₜ = 0.45, four replicas each at (βᵢₙ, H/a) = (1.27, 4), (1.27, 6), (1.27, 8) and (1.60, 6). The periodic DSG profile uses ε = 0.5, A = 1/3 and zero registration offset. The mass is 0.3 − (0.3 − mᵢₙ)W(w). The Wilson operator uses r = 1, conjugated forward transport, periodic spinors and γw = diag(1,1,−1,−1).

[4+1D SUBSTRATE INPUT] For each side, the per-link twist is arg Σw pMF(w)Pμ(w) divided by 8. The sum uses w/a from −11 to −1 or +1 to +11. The deterministic profile is the normalized projector density of the lowest p = 0 mean-field multiplet, built from the fourth roots of the saved layer plaquettes. This prescription is independent of the quenched eigenvectors. Every link in each of the four parallel directions receives the same direction-specific phase exp(−iθμ) across all 24 w-layers, including the exterior.

[DERIVED] Each of 160 leaflet twists yields six singular pairs of D, computed from D†D with u = Dv/σ. Masses −0.9, −1.1 and −1.3 give 96 searches starting from those twists. The two bounded Brent sweeps visit t, x, y, z in order, with ±0.08 rad/link per coordinate, bracket width ≤0.0005 and warm two-mode evaluations. Each endpoint receives a six-mode solve. Two sweeps certify only the sampled coordinate search. Dispersion uses eight two-mode probes per endpoint for the 32 mass −1.1 starts.

## Independent replicas and width fits

[DERIVED] Each mean uses four gauge fields. SE is the sample standard deviation divided by two. Sides, directions, levels and masses from one field share gauge noise. Paired perturbations are kept separate. The raw, core and smooth mean-field comparisons come from the same snapshot and mass. The table gives means and SEs rounded together. The linked CSVs and JSON retain full numerical precision.

| βᵢₙ | H/a | Twisted face | Leaflet σ₀ | Optimized σ₀ | Optimized σ₄ − σ₃ |
| --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | left | 0.0049 ± 0.0013 | 0.000055 ± 0.000022 | 0.5177 ± 0.0024 |
| 1.27 | 4 | right | 0.0075 ± 0.0017 | 0.0000178 ± 0.0000066 | 0.5171 ± 0.0017 |
| 1.27 | 6 | left | 0.0073 ± 0.0015 | 0.0000345 ± 0.0000071 | 0.491 ± 0.010 |
| 1.27 | 6 | right | 0.0052 ± 0.0020 | 0.000031 ± 0.000014 | 0.4942 ± 0.0087 |
| 1.27 | 8 | left | 0.0049 ± 0.0013 | 0.0000170 ± 0.0000083 | 0.468 ± 0.014 |
| 1.27 | 8 | right | 0.0059 ± 0.0010 | 0.000039 ± 0.000013 | 0.470 ± 0.016 |
| 1.6 | 6 | left | 0.00242 ± 0.00098 | 0.0000449 ± 0.0000085 | 0.5125 ± 0.0066 |
| 1.6 | 6 | right | 0.0040 ± 0.0013 | 0.0000233 ± 0.0000045 | 0.5107 ± 0.0071 |

[DERIVED] At mᵢₙ = −1.1 and −1.3, the four-replica means of the optimized σ₀ range from about 1.7 × 10⁻⁵ to 5.5 × 10⁻⁵. Each endpoint gives an **upper bound** on the minimum over twists for that field. The two-sweep search budget sets the reported scale. Across the 88 searches outside H/a = 4, mᵢₙ = −0.9, the second sweep reduced σ₀ by a median factor of 3.45. The reduction exceeded a factor of 1.5 in 72% of those searches. [Coordinate evaluations](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/coordinate_evaluations.csv)

[DERIVED] For each retained search, the reduction factor divides the best value on the last coordinate of sweep 1 (step 3) by the corresponding value on sweep 2 (step 7). Replica SEs measure field-to-field variation at that budget. They do not quantify the remaining twist-search error.

[DERIVED] The axial-holonomy hypothesis predicts that a difference Δθ between the two face holonomies splits the coupled Weyl modes into two nodes when |Δθ| exceeds about 2m/v, where m is the interleaflet tunneling mass and v the Weyl velocity. In that regime the hypothesis predicts minθ σ₀(θ) = 0 even at finite m, so the twist minimum cannot measure a tunneling length. The observed pattern agrees with the threshold classification for **48/48 snapshot–mass pairs**. On the four H/a = 4, mᵢₙ = −0.9 fields, both starts converge to a common gapped minimum (σ₀ = 0.0216–0.0253), giving identical left and right minimum rows at the reported precision. On the other 44 pairs, the starts reach distinct twists with upper bounds of order 10⁻⁵. These finite searches support node splitting and leave the exact zeros as a prediction. [Round 1 audit](model_m_stage1c_ext_opus_review_r1.md)

[DERIVED] The regime test uses the norm of the left–right leaflet twist difference, with each component wrapped modulo 2π/8, and compares vMF |Δθ|/2 with the smooth p = 0 mean-field gap. The two endpoints are 0.0002–0.0013 rad/link apart on the four gapped fields and 0.027–0.121 rad/link apart on the remaining 44 pairs. The mean-field estimate of the positive gap is about 0.005–0.018, below the measured 0.0216–0.0253. Agreement is limited to the regime classification.

[DERIVED] At H/a = 6, increasing βᵢₙ from 1.27 to 1.60 lowers the left leaflet-only central value from 0.0073 ± 0.0015 to 0.00242 ± 0.00098. The right-side central value changes from 0.0052 ± 0.0020 to 0.0040 ± 0.0013, a reduction within one SE.

[DERIVED] At βᵢₙ = 1.27 we fitted σ₀(H) = A exp[−k(H/a−4)] at H/a = 4, 6, 8 with inverse replica-variance weights (1/SE²), 0 ≤ k ≤ 10. The constant is k = 0. Nominal degrees of freedom are 1 and 2 respectively. With three widths, four fields per width and a boundary at k = 0, these χ² differences describe fit quality and supply no calibrated detection significance.

| Mass | Face | Twist | A at H/a=4 | k | χ² decay (1 dof) | χ² constant (2 dof) |
| --- | --- | --- | --- | --- | --- | --- |
| -0.7 | left | leaf | 0.09839 | 0.5792 | 3.91 | 4.35e+03 |
| -0.9 | left | leaf | 0.02637 | 0.5607 | 2.91 | 538 |
| -0.9 | left | minimum | 0.02402 | 3.25 | 13.4 | 840 |
| -1.1 | left | leaf | 0.005558 | 0.0003205 | 1.76 | 1.76 |
| -1.1 | left | minimum | 5.892e-05 | 0.2881 | 0.102 | 4.16 |
| -1.3 | left | leaf | 0.007026 | 0.007669 | 1.75 | 1.76 |
| -1.3 | left | minimum | 2.489e-05 | 0.03782 | 0.909 | 1.04 |
| -1.5 | left | leaf | 0.007851 | 0 | 2.17 | 2.17 |
| -0.7 | right | leaf | 0.09934 | 0.626 | 2.06 | 2.07e+04 |
| -0.9 | right | leaf | 0.02847 | 0.488 | 9.17 | 417 |
| -0.9 | right | minimum | 0.02402 | 3.194 | 7.67 | 844 |
| -1.1 | right | leaf | 0.007076 | 0.05432 | 0.445 | 0.941 |
| -1.1 | right | minimum | 2.338e-05 | 0 | 2.41 | 2.41 |
| -1.3 | right | leaf | 0.007993 | 0.06913 | 0.772 | 1.68 |
| -1.3 | right | minimum | 4.461e-05 | 0.02761 | 0.2 | 0.425 |
| -1.5 | right | leaf | 0.008727 | 0.09048 | 1.04 | 2.11 |

[DERIVED] The −0.7 leaflet-only gaps show strong width dependence on both sides. Every minimum-stage row in the width-fit table fits two-sweep search residuals and has no intrinsic tunneling-length interpretation. At −0.9 the drop after H/a = 4 coincides with the change from the gapped to the proposed node regime.

## Six singular pairs, wall occupancy and chirality

| k | Left σₖ | Right σₖ |
| --- | --- | --- |
| 0 | 0.0000170 ± 0.0000083 | 0.000039 ± 0.000013 |
| 1 | 0.00486 ± 0.00071 | 0.00297 ± 0.00066 |
| 2 | 0.0697 ± 0.0095 | 0.0681 ± 0.0095 |
| 3 | 0.0717 ± 0.0092 | 0.072 ± 0.010 |
| 4 | 0.5396 ± 0.0054 | 0.5419 ± 0.0064 |
| 5 | 0.5482 ± 0.0069 | 0.5488 ± 0.0067 |

[DERIVED] The following counts and conditional means use H/a = 8, βᵢₙ = 1.27, mass −1.1 and the final twist. A mode label is exclusive when one three-layer window has weight ≥0.05 and the other is below 0.05. Other profiles are labeled mixed in this table. The probabilities are normalized over all 24 layers. At each occupied face γw is the window chirality density divided by the window probability. Each populated replica has equal statistical weight. A dash denotes zero populated replicas.

| Twist | k | Vector | Exclusive L/R/mixed (of 4) | Weight L ± SE | Weight R ± SE | γw left ± SE (n) | γw right ± SE (n) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| left | 0 | v | 4/0/0 | 0.84765 ± 0.00078 | 0.00000081 ± 0.00000012 | -0.94038 ± 0.00059 (4) | — (0) |
| left | 0 | u | 4/0/0 | 0.84724 ± 0.00081 | 0.00000074 ± 0.00000011 | 0.93961 ± 0.00055 (4) | — (0) |
| left | 1 | v | 4/0/0 | 0.8469 ± 0.0010 | 0.000000700 ± 0.000000094 | -0.93917 ± 0.00050 (4) | — (0) |
| left | 1 | u | 4/0/0 | 0.84727 ± 0.00094 | 0.000000757 ± 0.000000099 | 0.93969 ± 0.00048 (4) | — (0) |
| left | 2 | v | 0/4/0 | 0.000000798 ± 0.000000098 | 0.84265 ± 0.00071 | — (0) | 0.93918 ± 0.00031 (4) |
| left | 2 | u | 0/4/0 | 0.000000764 ± 0.000000072 | 0.84247 ± 0.00084 | — (0) | -0.93912 ± 0.00040 (4) |
| left | 3 | v | 0/4/0 | 0.00000081 ± 0.00000012 | 0.84218 ± 0.00099 | — (0) | 0.93868 ± 0.00092 (4) |
| left | 3 | u | 0/4/0 | 0.00000083 ± 0.00000013 | 0.84258 ± 0.00095 | — (0) | -0.93898 ± 0.00091 (4) |
| left | 4 | v | 0/4/0 | 0.000075 ± 0.000016 | 0.6897 ± 0.0074 | — (0) | 0.9242 ± 0.0014 (4) |
| left | 4 | u | 0/4/0 | 0.000062 ± 0.000013 | 0.6921 ± 0.0064 | — (0) | -0.92570 ± 0.00074 (4) |
| left | 5 | v | 0/4/0 | 0.00026 ± 0.00011 | 0.684 ± 0.011 | — (0) | 0.9235 ± 0.0011 (4) |
| left | 5 | u | 0/4/0 | 0.00027 ± 0.00012 | 0.683 ± 0.012 | — (0) | -0.9236 ± 0.0013 (4) |
| right | 0 | v | 0/4/0 | 0.00000076 ± 0.00000014 | 0.84549 ± 0.00043 | — (0) | 0.93918 ± 0.00041 (4) |
| right | 0 | u | 0/4/0 | 0.00000075 ± 0.00000011 | 0.84538 ± 0.00042 | — (0) | -0.93914 ± 0.00046 (4) |
| right | 1 | v | 0/4/0 | 0.00000082 ± 0.00000018 | 0.84503 ± 0.00038 | — (0) | 0.93870 ± 0.00086 (4) |
| right | 1 | u | 0/4/0 | 0.00000083 ± 0.00000021 | 0.84533 ± 0.00025 | — (0) | -0.93897 ± 0.00076 (4) |
| right | 2 | v | 4/0/0 | 0.8447 ± 0.0017 | 0.00000086 ± 0.00000013 | -0.93955 ± 0.00061 (4) | — (0) |
| right | 2 | u | 4/0/0 | 0.8448 ± 0.0015 | 0.00000087 ± 0.00000014 | 0.93962 ± 0.00060 (4) | — (0) |
| right | 3 | v | 4/0/0 | 0.8447 ± 0.0015 | 0.00000083 ± 0.00000015 | -0.93999 ± 0.00053 (4) | — (0) |
| right | 3 | u | 4/0/0 | 0.8445 ± 0.0015 | 0.00000082 ± 0.00000014 | 0.93966 ± 0.00050 (4) | — (0) |
| right | 4 | v | 3/1/0 | 0.52 ± 0.17 | 0.17 ± 0.17 | -0.92793 ± 0.00061 (3) | 0.9233 (n=1) (1) |
| right | 4 | u | 3/1/0 | 0.52 ± 0.17 | 0.17 ± 0.17 | 0.9255 ± 0.0014 (3) | -0.9253 (n=1) (1) |
| right | 5 | v | 3/1/0 | 0.52 ± 0.17 | 0.17 ± 0.17 | -0.92635 ± 0.00073 (3) | 0.9255 (n=1) (1) |
| right | 5 | u | 3/1/0 | 0.52 ± 0.17 | 0.17 ± 0.17 | 0.92644 ± 0.00090 (3) | -0.9266 (n=1) (1) |

[DERIVED] The separation σ₄ − σ₃ uses the paired difference on each field before averaging. Mode indices order singular values at one twist and do not track states through crossings. All masses, widths, stages and levels have machine-readable replica means, SEs and occupancy counts. [Six-level estimates](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/diagnostics.json) · [Individual layer densities, windows and residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/modes.csv)

## Dispersion at mass −1.1

[4+1D SUBSTRATE INPUT] Each directional estimate is √max(0, [σ₊² + σ₋²]/2 − σmin²) / sin(0.05) for per-link twists ±0.05 about the search endpoint. The sign-asymmetry observable is |σ₊ − σ₋|.

| βᵢₙ | H/a | Face | t | x | y | z | Mean field |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | left | 0.715 ± 0.032 | 0.759 ± 0.021 | 0.728 ± 0.041 | 0.714 ± 0.035 | 0.91862 |
| 1.27 | 4 | right | 0.727 ± 0.027 | 0.779 ± 0.020 | 0.720 ± 0.047 | 0.728 ± 0.035 | 0.91862 |
| 1.27 | 6 | left | 0.756 ± 0.040 | 0.771 ± 0.021 | 0.757 ± 0.033 | 0.7877 ± 0.0051 | 0.91676 |
| 1.27 | 6 | right | 0.745 ± 0.042 | 0.764 ± 0.024 | 0.751 ± 0.041 | 0.7978 ± 0.0086 | 0.91676 |
| 1.27 | 8 | left | 0.7896 ± 0.0050 | 0.7885 ± 0.0077 | 0.772 ± 0.017 | 0.7872 ± 0.0088 | 0.91633 |
| 1.27 | 8 | right | 0.8020 ± 0.0073 | 0.8056 ± 0.0061 | 0.779 ± 0.026 | 0.8035 ± 0.0074 | 0.91633 |
| 1.6 | 6 | left | 0.8331 ± 0.0062 | 0.8358 ± 0.0050 | 0.787 ± 0.043 | 0.799 ± 0.021 | 0.92891 |
| 1.6 | 6 | right | 0.8245 ± 0.0074 | 0.8181 ± 0.0059 | 0.789 ± 0.043 | 0.797 ± 0.035 | 0.92891 |

[DERIVED] No radicands were clipped. A free isolated Weyl branch with σ²(p) = σ²(0) + v² sin²p gives exactly v under the stencil. At H/a = 4 and control exterior mass +1.87, the finite-width transverse Wilson correction gives |σ₄ − sin(π/4)| = 5.916 × 10⁻⁴. Phase 1 failed its literal 10⁻⁶ free-sine threshold (`requested_sine_pass: false`), while all six levels agreed with the independent finite-slab SVD to 4.67 × 10⁻¹⁵. Orchestrator review resolved this discrepancy before the cloud burst.

[DERIVED] The mean-field column gives the deterministic smooth-control stencil. In the quenched fields the σ₀/σ₁ splitting biases the lowest-branch estimate downward, and branch identity can change at a probe twist. The independent audit’s symmetric two-level sensitivity at H/a = 8 gives about 0.80–0.83, still below the mean-field value 0.9163. A pole speed, continuum limit and exact rotational symmetry remain unresolved. [Round 1 velocity check](model_m_stage1c_ext_opus_review_r1.md)

| βᵢₙ | H/a | Face | Mean absolute sign asymmetry for t, x, y, z | Clipped / 16 |
| --- | --- | --- | --- | --- |
| 1.27 | 4 | left | 0.006359, 0.003042, 0.007787, 0.004946 | 0 |
| 1.27 | 4 | right | 0.007131, 0.002492, 0.006135, 0.00791 | 0 |
| 1.27 | 6 | left | 0.007095, 0.002004, 0.004386, 0.003335 | 0 |
| 1.27 | 6 | right | 0.00673, 0.004017, 0.004327, 0.002285 | 0 |
| 1.27 | 8 | left | 0.001038, 0.002384, 0.003766, 0.002526 | 0 |
| 1.27 | 8 | right | 0.0009982, 0.0007699, 0.00344, 0.001384 | 0 |
| 1.6 | 6 | left | 0.001079, 0.001142, 0.004761, 0.00465 | 0 |
| 1.6 | 6 | right | 0.0005688, 0.001042, 0.005363, 0.003161 | 0 |

## Numerical tolerances and provenance

[4+1D SUBSTRATE INPUT] A single-threaded C++17 thick-restart block Krylov method uses a degree-eight Chebyshev filter and Rayleigh–Ritz on D†D. For e = ‖D†u − σv‖, acceptance requires e ≤ tol max(σ, 10⁻⁴) or σe ≤ the normal-equation floor. Leaflet endpoints, optimized endpoints and both signs of each dispersion probe use tol = 2.95 × 10⁻⁶ and floor 10⁻¹². Intermediate Brent evaluations use tol = 10⁻⁴ and floor 10⁻¹¹. The floor is needed near small singular values in float64. Matvecs count applications of D†D. Each solve checks all plaquettes (drift <10⁻¹³) and the adjoint identity on random unit vectors (absolute discrepancy |⟨Dx,y⟩ − ⟨x,D†y⟩| < 10⁻¹²).

| Tier | Distinct solves | Levels | Floor only | Max e | Max e/σ | Max σe, floor-only | Max plaquette drift | Max adjoint discrepancy |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| full | 512 | 2048 | 89 | 1.79e-06 | 0.01373 | 9.685e-13 | 8.006e-16 | 4.289e-16 |
| Brent | 6302 | 12604 | 776 | 6.949e-06 | 0.3071 | 9.998e-12 | 8.951e-16 | 4.501e-16 |

[DERIVED] The counts exclude reused line starts. The floor test bounds a normal residual. At very small σ the relative singular-pair residual can be larger than the nominal tolerance. Residuals certify approximate pairs locally, without establishing branch identity or a global minimum.

[4+1D SUBSTRATE INPUT] The orchestrator reports GCP c2d-highcpu-32 for shards 000–053 and n2-custom-64-81920 for 054–159, both using g++ 12.2.0 with -O3 -std=c++17 -march=native -fcx-limited-range. Host and compiler version are handoff metadata. Per-shard source and executable hashes are independently readable from the archived outputs. Local guard receipts cover the local portions of Phases 1 and 2. Cloud swap telemetry was not supplied.

| Shard IDs | Executable SHA-256 |
| --- | --- |
| 000–053 | `741b7f479585f6879b9bfdba7b9b1156a58d2d6179920567c639f8d287c0fd49` |
| 054–159 | `a0722aef6a4eb837e5cfef2339b6f441c74c699a41bf0733ce1d65876455c71b` |

[DERIVED] All 160 internal payload digests, manifest-row bindings and source digests passed. Solver source SHA-256 is `0a4cfa878578d8df2f28a4a243e183cd15f0febe776469dbf85cf6b75535ac63` and worker SHA-256 is `37762642cf34abd1bfc860747de690d8f6ff70fb6691e1ff0eb004db978b2ae3`. The sixteen gauge inputs are bound to the frozen M1c manifest `53076de1efbbb1049286c567bab8c8193c3617e86765eae401a91cdeaa0c7843`.

## Data and reproduction

Extract the [shard archive](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shard_results.tar.zst) into a scratch directory. Its root contains the 160 JSON files and their unified checksum list. The guarded postprocessor takes that directory via `--shards`. Then run `m1c_ext_phase2_report.py --shards` with the same argument for these reports and the final figure. [Phase 1 controls](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase1.md) · [Shard design](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shards.json)

[Per-snapshot comparisons](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/comparisons.csv) · [Four-replica estimates](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/replicas.csv) · [Six-mode profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/modes.csv) · [Width fits](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/width_fits.csv) · [Paired dispersion probes](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/velocities.csv) · [Directional means](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/velocity_summary.csv) · [Coordinate evaluations](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/coordinate_evaluations.csv)

## All gap estimates

| βᵢₙ | H/a | Mass | Face | Twist | Raw σ₀ | Core σ₀ | Mean-field σ₀ | Measured σ₀ | σ₄ − σ₃ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | -1.5 | left | leaf | 0.249 ± 0.043 | 0.0146 ± 0.0030 | 0.001381 ± 0.000035 | 0.00752 ± 0.00084 | 0.4976 ± 0.0039 |
| 1.27 | 4 | -1.5 | right | leaf | 0.249 ± 0.043 | 0.0146 ± 0.0030 | 0.001381 ± 0.000035 | 0.0091 ± 0.0014 | 0.4917 ± 0.0048 |
| 1.27 | 4 | -1.3 | left | leaf | 0.252 ± 0.043 | 0.0143 ± 0.0028 | 0.0002803 ± 0.0000050 | 0.0067 ± 0.0010 | 0.5078 ± 0.0032 |
| 1.27 | 4 | -1.3 | left | minimum | 0.252 ± 0.043 | 0.0143 ± 0.0028 | 0.0002803 ± 0.0000050 | 0.0000228 ± 0.0000066 | 0.5023 ± 0.0025 |
| 1.27 | 4 | -1.3 | right | leaf | 0.252 ± 0.043 | 0.0143 ± 0.0028 | 0.0002803 ± 0.0000050 | 0.0083 ± 0.0013 | 0.5018 ± 0.0040 |
| 1.27 | 4 | -1.3 | right | minimum | 0.252 ± 0.043 | 0.0143 ± 0.0028 | 0.0002803 ± 0.0000050 | 0.0000449 ± 0.0000045 | 0.5016 ± 0.0025 |
| 1.27 | 4 | -1.1 | left | leaf | 0.256 ± 0.044 | 0.0113 ± 0.0025 | 0.002930 ± 0.000072 | 0.0049 ± 0.0013 | 0.5204 ± 0.0022 |
| 1.27 | 4 | -1.1 | left | minimum | 0.256 ± 0.044 | 0.0113 ± 0.0025 | 0.002930 ± 0.000072 | 0.000055 ± 0.000022 | 0.5177 ± 0.0024 |
| 1.27 | 4 | -1.1 | right | leaf | 0.256 ± 0.044 | 0.0113 ± 0.0025 | 0.002930 ± 0.000072 | 0.0075 ± 0.0017 | 0.5144 ± 0.0035 |
| 1.27 | 4 | -1.1 | right | minimum | 0.256 ± 0.044 | 0.0113 ± 0.0025 | 0.002930 ± 0.000072 | 0.0000178 ± 0.0000066 | 0.5171 ± 0.0017 |
| 1.27 | 4 | -0.9 | left | leaf | 0.265 ± 0.045 | 0.02583 ± 0.00046 | 0.02831 ± 0.00027 | 0.02639 ± 0.00043 | 0.51942 ± 0.00099 |
| 1.27 | 4 | -0.9 | left | minimum | 0.265 ± 0.045 | 0.02583 ± 0.00046 | 0.02831 ± 0.00027 | 0.02402 ± 0.00083 | 0.5226 ± 0.0012 |
| 1.27 | 4 | -0.9 | right | leaf | 0.265 ± 0.045 | 0.02583 ± 0.00046 | 0.02831 ± 0.00027 | 0.02868 ± 0.00092 | 0.5158 ± 0.0018 |
| 1.27 | 4 | -0.9 | right | minimum | 0.265 ± 0.045 | 0.02583 ± 0.00046 | 0.02831 ± 0.00027 | 0.02402 ± 0.00083 | 0.5226 ± 0.0012 |
| 1.27 | 4 | -0.7 | left | leaf | 0.296 ± 0.045 | 0.09768 ± 0.00086 | 0.09080 ± 0.00051 | 0.09833 ± 0.00071 | 0.4987 ± 0.0011 |
| 1.27 | 4 | -0.7 | right | leaf | 0.296 ± 0.045 | 0.09768 ± 0.00086 | 0.09080 ± 0.00051 | 0.09931 ± 0.00053 | 0.4960 ± 0.0012 |
| 1.27 | 6 | -1.5 | left | leaf | 0.238 ± 0.022 | 0.0213 ± 0.0039 | 0.0000391 ± 0.0000015 | 0.0099 ± 0.0016 | 0.461 ± 0.012 |
| 1.27 | 6 | -1.5 | right | leaf | 0.238 ± 0.022 | 0.0213 ± 0.0039 | 0.0000391 ± 0.0000015 | 0.0055 ± 0.0021 | 0.4622 ± 0.0097 |
| 1.27 | 6 | -1.3 | left | leaf | 0.243 ± 0.022 | 0.0211 ± 0.0039 | 0.00000533 ± 0.00000035 | 0.0087 ± 0.0016 | 0.475 ± 0.012 |
| 1.27 | 6 | -1.3 | left | minimum | 0.243 ± 0.022 | 0.0211 ± 0.0039 | 0.00000533 ± 0.00000035 | 0.0000290 ± 0.0000075 | 0.475 ± 0.010 |
| 1.27 | 6 | -1.3 | right | leaf | 0.243 ± 0.022 | 0.0211 ± 0.0039 | 0.00000533 ± 0.00000035 | 0.0054 ± 0.0020 | 0.4770 ± 0.0093 |
| 1.27 | 6 | -1.3 | right | minimum | 0.243 ± 0.022 | 0.0211 ± 0.0039 | 0.00000533 ± 0.00000035 | 0.000037 ± 0.000013 | 0.4773 ± 0.0093 |
| 1.27 | 6 | -1.1 | left | leaf | 0.248 ± 0.022 | 0.0208 ± 0.0039 | 0.0001637 ± 0.0000039 | 0.0073 ± 0.0015 | 0.491 ± 0.012 |
| 1.27 | 6 | -1.1 | left | minimum | 0.248 ± 0.022 | 0.0208 ± 0.0039 | 0.0001637 ± 0.0000039 | 0.0000345 ± 0.0000071 | 0.491 ± 0.010 |
| 1.27 | 6 | -1.1 | right | leaf | 0.248 ± 0.022 | 0.0208 ± 0.0039 | 0.0001637 ± 0.0000039 | 0.0052 ± 0.0020 | 0.4938 ± 0.0089 |
| 1.27 | 6 | -1.1 | right | minimum | 0.248 ± 0.022 | 0.0208 ± 0.0039 | 0.0001637 ± 0.0000039 | 0.000031 ± 0.000014 | 0.4942 ± 0.0087 |
| 1.27 | 6 | -0.9 | left | leaf | 0.253 ± 0.022 | 0.0148 ± 0.0032 | 0.005552 ± 0.000041 | 0.0062 ± 0.0018 | 0.510 ± 0.011 |
| 1.27 | 6 | -0.9 | left | minimum | 0.253 ± 0.022 | 0.0148 ± 0.0032 | 0.005552 ± 0.000041 | 0.0000359 ± 0.0000090 | 0.5141 ± 0.0096 |
| 1.27 | 6 | -0.9 | right | leaf | 0.253 ± 0.022 | 0.0148 ± 0.0032 | 0.005552 ± 0.000041 | 0.0048 ± 0.0022 | 0.5133 ± 0.0083 |
| 1.27 | 6 | -0.9 | right | minimum | 0.253 ± 0.022 | 0.0148 ± 0.0032 | 0.005552 ± 0.000041 | 0.0000403 ± 0.0000069 | 0.5173 ± 0.0083 |
| 1.27 | 6 | -0.7 | left | leaf | 0.265 ± 0.023 | 0.0255 ± 0.0032 | 0.03441 ± 0.00014 | 0.0322 ± 0.0013 | 0.5168 ± 0.0080 |
| 1.27 | 6 | -0.7 | right | leaf | 0.265 ± 0.023 | 0.0255 ± 0.0032 | 0.03441 ± 0.00014 | 0.0311 ± 0.0020 | 0.5186 ± 0.0063 |
| 1.27 | 8 | -1.5 | left | leaf | 0.193 ± 0.033 | 0.0363 ± 0.0064 | 0.00000621 ± 0.00000014 | 0.0065 ± 0.0021 | 0.440 ± 0.016 |
| 1.27 | 8 | -1.5 | right | leaf | 0.193 ± 0.033 | 0.0363 ± 0.0064 | 0.00000621 ± 0.00000014 | 0.0071 ± 0.0021 | 0.439 ± 0.016 |
| 1.27 | 8 | -1.3 | left | leaf | 0.197 ± 0.033 | 0.0350 ± 0.0062 | 0.0000000881 ± 0.0000000030 | 0.0058 ± 0.0017 | 0.455 ± 0.015 |
| 1.27 | 8 | -1.3 | left | minimum | 0.197 ± 0.033 | 0.0350 ± 0.0062 | 0.0000000881 ± 0.0000000030 | 0.0000180 ± 0.0000078 | 0.451 ± 0.015 |
| 1.27 | 8 | -1.3 | right | leaf | 0.197 ± 0.033 | 0.0350 ± 0.0062 | 0.0000000881 ± 0.0000000030 | 0.0065 ± 0.0015 | 0.454 ± 0.016 |
| 1.27 | 8 | -1.3 | right | minimum | 0.197 ± 0.033 | 0.0350 ± 0.0062 | 0.0000000881 ± 0.0000000030 | 0.0000413 ± 0.0000089 | 0.454 ± 0.016 |
| 1.27 | 8 | -1.1 | left | leaf | 0.201 ± 0.033 | 0.0333 ± 0.0059 | 0.00000836 ± 0.00000016 | 0.0049 ± 0.0013 | 0.471 ± 0.015 |
| 1.27 | 8 | -1.1 | left | minimum | 0.201 ± 0.033 | 0.0333 ± 0.0059 | 0.00000836 ± 0.00000016 | 0.0000170 ± 0.0000083 | 0.468 ± 0.014 |
| 1.27 | 8 | -1.1 | right | leaf | 0.201 ± 0.033 | 0.0333 ± 0.0059 | 0.00000836 ± 0.00000016 | 0.0059 ± 0.0010 | 0.470 ± 0.016 |
| 1.27 | 8 | -1.1 | right | minimum | 0.201 ± 0.033 | 0.0333 ± 0.0059 | 0.00000836 ± 0.00000016 | 0.000039 ± 0.000013 | 0.470 ± 0.016 |
| 1.27 | 8 | -0.9 | left | leaf | 0.205 ± 0.033 | 0.0302 ± 0.0052 | 0.0010530 ± 0.0000068 | 0.00383 ± 0.00096 | 0.490 ± 0.015 |
| 1.27 | 8 | -0.9 | left | minimum | 0.205 ± 0.033 | 0.0302 ± 0.0052 | 0.0010530 ± 0.0000068 | 0.0000194 ± 0.0000053 | 0.488 ± 0.014 |
| 1.27 | 8 | -0.9 | right | leaf | 0.205 ± 0.033 | 0.0302 ± 0.0052 | 0.0010530 ± 0.0000068 | 0.00500 ± 0.00075 | 0.489 ± 0.016 |
| 1.27 | 8 | -0.9 | right | minimum | 0.205 ± 0.033 | 0.0302 ± 0.0052 | 0.0010530 ± 0.0000068 | 0.0000167 ± 0.0000060 | 0.489 ± 0.016 |
| 1.27 | 8 | -0.7 | left | leaf | 0.212 ± 0.033 | 0.0125 ± 0.0032 | 0.013175 ± 0.000048 | 0.0073 ± 0.0014 | 0.452 ± 0.011 |
| 1.27 | 8 | -0.7 | right | leaf | 0.212 ± 0.033 | 0.0125 ± 0.0032 | 0.013175 ± 0.000048 | 0.00797 ± 0.00035 | 0.452 ± 0.011 |
| 1.6 | 6 | -1.5 | left | leaf | 0.170 ± 0.027 | 0.0246 ± 0.0038 | 0.00000322 ± 0.00000021 | 0.0036 ± 0.0011 | 0.4876 ± 0.0050 |
| 1.6 | 6 | -1.5 | right | leaf | 0.170 ± 0.027 | 0.0246 ± 0.0038 | 0.00000322 ± 0.00000021 | 0.0049 ± 0.0013 | 0.4860 ± 0.0062 |
| 1.6 | 6 | -1.3 | left | leaf | 0.173 ± 0.027 | 0.0244 ± 0.0036 | 0.00001523 ± 0.00000040 | 0.0030 ± 0.0011 | 0.4984 ± 0.0055 |
| 1.6 | 6 | -1.3 | left | minimum | 0.173 ± 0.027 | 0.0244 ± 0.0036 | 0.00001523 ± 0.00000040 | 0.0000443 ± 0.0000053 | 0.4992 ± 0.0061 |
| 1.6 | 6 | -1.3 | right | leaf | 0.173 ± 0.027 | 0.0244 ± 0.0036 | 0.00001523 ± 0.00000040 | 0.0044 ± 0.0014 | 0.4967 ± 0.0069 |
| 1.6 | 6 | -1.3 | right | minimum | 0.173 ± 0.027 | 0.0244 ± 0.0036 | 0.00001523 ± 0.00000040 | 0.000028 ± 0.000011 | 0.4978 ± 0.0068 |
| 1.6 | 6 | -1.1 | left | leaf | 0.177 ± 0.027 | 0.0240 ± 0.0034 | 0.0000237 ± 0.0000012 | 0.00242 ± 0.00098 | 0.5116 ± 0.0060 |
| 1.6 | 6 | -1.1 | left | minimum | 0.177 ± 0.027 | 0.0240 ± 0.0034 | 0.0000237 ± 0.0000012 | 0.0000449 ± 0.0000085 | 0.5125 ± 0.0066 |
| 1.6 | 6 | -1.1 | right | leaf | 0.177 ± 0.027 | 0.0240 ± 0.0034 | 0.0000237 ± 0.0000012 | 0.0040 ± 0.0013 | 0.5099 ± 0.0074 |
| 1.6 | 6 | -1.1 | right | minimum | 0.177 ± 0.027 | 0.0240 ± 0.0034 | 0.0000237 ± 0.0000012 | 0.0000233 ± 0.0000045 | 0.5107 ± 0.0071 |
| 1.6 | 6 | -0.9 | left | leaf | 0.181 ± 0.027 | 0.0216 ± 0.0029 | 0.002482 ± 0.000027 | 0.00222 ± 0.00092 | 0.5284 ± 0.0062 |
| 1.6 | 6 | -0.9 | left | minimum | 0.181 ± 0.027 | 0.0216 ± 0.0029 | 0.002482 ± 0.000027 | 0.000047 ± 0.000011 | 0.5301 ± 0.0069 |
| 1.6 | 6 | -0.9 | right | leaf | 0.181 ± 0.027 | 0.0216 ± 0.0029 | 0.002482 ± 0.000027 | 0.0037 ± 0.0011 | 0.5270 ± 0.0075 |
| 1.6 | 6 | -0.9 | right | minimum | 0.181 ± 0.027 | 0.0216 ± 0.0029 | 0.002482 ± 0.000027 | 0.0000268 ± 0.0000071 | 0.5281 ± 0.0069 |
| 1.6 | 6 | -0.7 | left | leaf | 0.189 ± 0.027 | 0.0102 ± 0.0019 | 0.02066 ± 0.00013 | 0.0143 ± 0.0012 | 0.5414 ± 0.0054 |
| 1.6 | 6 | -0.7 | right | leaf | 0.189 ± 0.027 | 0.0102 ± 0.0019 | 0.02066 ± 0.00013 | 0.01391 ± 0.00070 | 0.5402 ± 0.0057 |
