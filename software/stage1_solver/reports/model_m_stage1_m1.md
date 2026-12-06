# Model M · Stage M1 findings

**M1.1 stopped before quantum equilibrium.** The classical four-pi wall supports a breathing mode throughout the specified pressure grid. At the smallest pressure, its squared frequency is positive and separated from the translation zero. The finite-cutoff face test exposed a layer-registration dependence, and a Wolfram face check failed the strict zero-message criterion. The record establishes neither survival nor Casimir destruction of a quantum bilayer.

**[4+1D SUBSTRATE INPUT]** The static preparation uses the supplied double sine-Gordon potential at fixed exterior phase gradient. The main band has θᵦ = π/2. The cutoff has open nearest-neighbor links on the ordered sites. The two registrations tested below place the continuum wall center on a site or halfway between sites. All reported frequencies use c/ℓ₀.

| Gate | [DERIVED] result or measurement status |
|---|---|
| M1.1 · classical wall | At ε = 10⁻⁶, the face separation is 18.350844 ℓ₀. The translation eigenvalue is exactly zero. The odd breathing frequency is 0.000707106 c/ℓ₀, with a two-refinement spread of 6.3 × 10⁻¹¹ c/ℓ₀. The pure θ Hessian has no negative eigenvalues. At ε = 4.5, the single-peaked four-pi wall still has a bound odd mode at 1.24956048 c/ℓ₀. |
| M1.1 · single leaflet | The grid potential has endpoint energy difference 2εV₀ for a 0 → 2π wall. Even at ε = 0, its right asymptote lies inside the specified band. The sine-Gordon spectral control therefore describes an isolated scalar leaflet. |
| M1.1 · quantum faces | At ε = 0.5 and Λℓ₀ = 5, HΛ = 25.24716 at the classical saddle. The two open-link slabs contain 25 and 26 layers. At fixed registration the CP operator is unchanged by a small face displacement. A continuous face pressure and a unique matched ordered-phase free energy are unresolved. Quantum H₀, σ and both width derivatives remain undetermined. |
| M1.2 · photon | Unrun. The quantum-equilibrium background and finite-N phase are unestablished. |
| M1.3 · charged fermion | Unrun, including the infinite-Z control. The flat-face bag algebra alone gives zero normal current. |
| M1.4 · energy shedding | Unrun. Bulk sound kinematics determine an open propagation cone. No flux or attenuation was measured. |
| M1.5 · viability | Unrun. Relative limiting speed, fifth-force strength and induced Einstein coefficient A remain open. |

The independent first-pass CAS jobs each emitted 23 SI balances with zero dimensional residual. The first Wolfram primitive retained an arbitrary integration constant in its face coordinate. A second, centered calculation emitted three precision messages and one automatic kernel message and exited 1. The seal retains the failed run. No review was launched.

The only commit is the unsigned blind lock `2460a2c7a7fb263bdca9126234f55fc28b8da162`, directly above `7676a470bedf573880ea73fe13a55b78f7fdd6a8`. The numerical work is uncommitted. [Methods and refinement tables](model_m_stage1_m1_methods.md) · [Four-panel figure](figures/model_m_stage1_m1.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1.json)
