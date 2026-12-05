# Path A Stage A3a · Finite modes and composite dissolution

**At a composite-to-gravity cutoff ratio of 0.05, all three massless populations are pole-free under both windows apart from the Einstein origin.** The Euclidean-axis and global upper-half-plane certificates cover the dissolution scale and the exterior of the finite boxes. On the stipulated ratio grid and bisection, the first complex spin-2 pole appears in the brackets below. A Euclidean pole appears at a higher ratio for PathB and Mix1.

| Population | First complex, R2b2 | First complex, R2b3 | First Euclidean, R2b2 | First Euclidean, R2b3 |
|---|---:|---:|---:|---:|
| PathB | 0.43984375–0.440625 | 0.2953125–0.29609375 | 0.8828125–0.8837890625 | 0.8642578125–0.865234375 |
| Mix1 | 0.39296875–0.39375 | 0.2562500–0.25703125 | 0.8251953125–0.826171875 | 0.8017578125–0.802734375 |
| Mix2 | 0.6806640625–0.681640625 | 0.43203125–0.4328125 | none on grid | none on grid |

For one heavy minimal scalar, a positive-residue scalaron first appears below threshold at m/κ ≈ 0.327819 (R2b2) and 0.251990 (R2b3). The clean Wolfram check verifies all six BV residuals, the scalaron square completion and the continuum-log derivative. At z = 2 + 3i the heavy-scalar and bilayer values agree with the sealed SymPy values within 4.30 × 10⁻⁵³. [Clean Wolfram records](../../../research/pde_ledger_v3/_measurements/path_a_stage3_a3a_data/path_a_stage3_a3a_checks_clean_wolfram.jsonl) · [SymPy comparison](../../../research/pde_ledger_v3/_measurements/path_a_stage3_a3a_data/path_a_stage3_a3a_comparison_clean.jsonl)

**Finite bilayers.** In the R = 200 box with floor Im z / κ² ≥ 10⁻³, the first minimal-scalar spin-0 pole occurs at mode counts 2 and 4 for R2b2, and 2 and 3 for R2b3, in order of ε = 0.1, 0.01. At ε = 0.1 under R2b2 it is already present at ξ = 0 for N = 2, 5, 10 and 20. For the depth-three well, the spin-0 counts at healing ratios 1, 2 and 5 are 2, 1 and 0 for both the bound-only and full excess traces. The continuum excess makes both curvature terms UV finite at nonzero momentum. The Einstein coefficient still grows linearly.

At the shared ratio of 0.05, γ and G_eff/G tend to one. At rΛgrav = 1000 the largest measured |γ−1| is 1.62 × 10⁻⁶ (Mix1, R2b3). Across six wavenumbers and two positive times, the largest absolute cut–Bromwich difference is 3.03 × 10⁻¹³. Vanishing for t < 0 follows analytically from regularity and polynomial bounds in the right Laplace half-plane.

**Evidence status.** The manifest preserves `admitted_checks_wolfram` untouched, including exit 2, four kernel messages and five `::` lines. It records `strictZeroMessageHistory: false`, `stageComplete: false` and `scientificCalculationsComplete: true`. Round 1 remains `REVISE`. Lock `c7ed4d062c31494af4524557bdb432f7d8ecc9ad`. [Methods](path_a_stage3_a3a_methods.md) · [Figure](figures/path_a_stage3_a3a.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/path_a_stage3_a3a.json)
