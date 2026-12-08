# Model M Stage M1c-ext · Leaflet twists and the finite-volume fermion spectrum

[DERIVED] The boundary-twist searches resolve two regimes. Both starts find a common positive gap on the four H/a = 4 fields at interior mass −0.9. On every other optimized snapshot–mass pair, two distinct endpoints give small upper bounds on the lowest singular value. On the thickest slab at mass −1.1, four low levels remain separated from the fifth.

[4+1D SUBSTRATE INPUT] The sixteen saved quenched gauge fields have four replicas per geometry, periodic spinors on 8⁴ × 24 sites and exterior coupling 0.45. The two leaflet twists on each field are paired interventions. Errors below are replica standard errors at fixed side, width, mass and coupling.

## Lowest level and gap at interior mass −1.1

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

[DERIVED] The axial-holonomy hypothesis predicts that a difference Δθ between the two face holonomies splits the coupled Weyl modes into two nodes when |Δθ| exceeds about 2m/v, where m is the interleaflet tunneling mass and v the Weyl velocity. In that regime the hypothesis predicts minθ σ₀(θ) = 0 even at finite m, so the twist minimum cannot measure a tunneling length. The observed pattern agrees with the threshold classification for **48/48 snapshot–mass pairs**. On the four H/a = 4, mᵢₙ = −0.9 fields, both starts converge to a common gapped minimum (σ₀ = 0.0216–0.0253), giving identical left and right minimum rows at the reported precision. On the other 44 pairs, the starts reach distinct twists with upper bounds of order 10⁻⁵. These finite searches support node splitting and leave the exact zeros as a prediction. [Round 1 audit](model_m_stage1c_ext_opus_review_r1.md)

[DERIVED] At βᵢₙ = 1.27 the core-compensated M1c means increased from 0.01133 to 0.03327 between H/a = 4 and 8. Leaflet compensation removes that systematic rise. Width fits to the optimized upper bounds describe the residuals of this search procedure.

[DERIVED] At H/a = 6, increasing βᵢₙ from 1.27 to 1.60 lowers the left leaflet-only central value from 0.0073 ± 0.0015 to 0.00242 ± 0.00098. The right-side central value changes from 0.0052 ± 0.0020 to 0.0040 ± 0.0013, a reduction within one SE.

## Six levels and propagation at H/a = 8

| k | Left σₖ | Right σₖ |
| --- | --- | --- |
| 0 | 0.0000170 ± 0.0000083 | 0.000039 ± 0.000013 |
| 1 | 0.00486 ± 0.00071 | 0.00297 ± 0.00066 |
| 2 | 0.0697 ± 0.0095 | 0.0681 ± 0.0095 |
| 3 | 0.0717 ± 0.0092 | 0.072 ± 0.010 |
| 4 | 0.5396 ± 0.0054 | 0.5419 ± 0.0064 |
| 5 | 0.5482 ± 0.0069 | 0.5488 ± 0.0067 |

[DERIVED] On all four replicas at βᵢₙ = 1.27 and mass −1.1, the lowest pair occupies the selected face and the next pair occupies the opposite face. For the left twist, v₀ carries 0.84765 ± 0.00078 probability in the left window with γw = −0.94038 ± 0.00059. For the right twist these quantities are 0.84549 ± 0.00043 and +0.93918 ± 0.00041 on the right. The corresponding u₀ chiralities reverse sign. The gap σ₄ − σ₃ separates these four low levels from the next resolved pair.

[DERIVED] At H/a = 8 the four directional velocity means span 0.772–0.790 on the left and 0.779–0.806 on the right, below the smooth mean-field value 0.9163. The splitting between σ₀ and σ₁ biases the lowest-branch velocity estimate downward relative to a symmetric two-level estimate. Possible branch exchange, directional and sign differences, and the single probe step size also limit a common-velocity interpretation.

![Width dependence, six optimized levels, directional velocities and a single-replica profile](figures/model_m_stage1c_ext.png)

[DERIVED] Panel A shows four-replica means with one standard error. Panels B–D use H/a = 8 and βᵢₙ = 1.27. Panel D shows the same field under two different twists. Shading marks the three-layer leaflet windows. All panels use mass −1.1.

[Full methods and tables](model_m_stage1c_ext_methods.md) · [Replica estimates](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/replicas.csv) · [Full-precision level and chirality estimates](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/diagnostics.json)
