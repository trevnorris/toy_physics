# Model M Stage M1e · Induced gravity on a prescribed wall

On the matched DSG wall, one minimally coupled θ, one complex z, one continuum Dirac field and the free five-dimensional Maxwell tower give **S=A₁ᵉˣ/(hΛ²)=0.7510492** for PV3. Matching to Newton's constant requires **Λ/M_Pl=2.8923826** under Paper 6A’s localized-excess assumption. With 94 complex Gaussian flavors the ratio is **0.58092296**. These rows use H/a=6, Lw/a=96, Λa=1, m_out a=1.87 and β_in=1.27. [Matter census](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/matter_census.csv)

| Measurement | Finding |
|---|---|
| Amended translation check | All 60 matched Fourier width, mesh, box and cutoff combinations passed. The maximum ∣ω₀²∣/Λ² was 3.177e-13. The native factorized maximum was 4.583e-15. |
| Contact closure | The two continuum routes agreed to 1.023e-43 hΛ² over 63 cases, with Π(0)=0. |
| Fermion sign | At the lighter exterior mass m_out a=0.30, PV3 gave 0.21471278 on the native Wilson lattice and -0.055245955 in the continuum. The measured zero crossing lies between spacing ratios [0.25,0.5]. |
| Width dependence and energy | The four-sector PV3 **matched-family slope** on W-DSG-matched was 0.001209722, normalized by 2ε₆V₀. Across the refined interval (H/a = 5.5 → 6.5, ε = 1.013942 → 0.600103), both width and bias vary. The sector-slope cancellation factor was 0.37614769 and the area ratio at H/a=6 was 0.0025162778. |
| Lattice regulator | At s=0.25 the matched θ+z+ψ slope was 0.59724548 in ℏc/a², versus 0.0023788759 for smooth PV3. Local symmetry-breaking two-derivative counterterms affect this comparison. |

**Exploratory quenched measurement.** All 16 archived snapshots contributed. With q_min a=π/4, a bare stress operator, four replicas per ensemble and missing dynamical fermion loops and metric contact terms, these data cannot determine the q²→0 slope or the sign of A₁. [Stress correlators and jackknife errors](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_TT.csv)

M1e measures the conditional one-loop response to a prescribed background metric. The four-sector matched total contains θ, z, ψ and a_M. The resting ρ has constant mass M₀ and zero wall excess. The resting bulk Goldstone φ has a kinetic step KΦ(v²+gW) and is omitted from this total. The microscopic origin of a dynamical metric, universal matter coupling and Newtonian (0PN) free fall of two draining mouths remain open in Model M.

[Methods and full data index](model_m_stage1e_methods.md) · [Six-panel figure](figures/model_m_stage1e.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json)
