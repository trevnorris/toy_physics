# Model M · Stage M1c

[4+1D SUBSTRATE INPUT] The periodic five-dimensional compact-U(1) gauge action uses βₒᵤₜ = 0.45 and βᵢₙ = 1.27 or 1.60. The input widths and mass profiles are fixed. Each compensating twist is determined from its measured wrapping phase. The scalar flavor calculation uses the saved M1b matter response and independently varies the bare plaquette coefficient. The blind lock is `6854983b548be4da9a61a7725cde686ccd43ae23`.

Round 1 verdict **REVISE**. This revision awaits independent Round 2 review. [Verbatim Round 1 review](model_m_stage1c_opus_review_r1.md)

## M1c.1 · Static response at matched distances

[DERIVED] With the same distance cut and the same 0.35 covariance shrinkage, Δχ² = χ²₄ − χ²₃ distinguishes the H/a = 3 slab from the homogeneous β = 1.27 control most clearly on 8 × 16³ × 16. At R > 3a the two differences are +40.0 and −30.9. On 12 × 12³ × 16 they are +14.2 and −2.8, and the small control changes sign at R ≥ 4a. The short-cut control gives a much larger difference. At Lᵥ/a = 16, the first nonzero transverse momentum sets a length of about Lᵥ/(2π) ≈ 2.5a. Beyond it the periodic 4D kernel approaches the shape of the 3D kernel. Their unweighted Pearson shape correlation for R > 3a is 0.988–0.991.

| Lₛ/a | Distance cut, both ensembles | Vectors each | H/a=3 Δχ² | Homogeneous Δχ² | corr(G₃,G₄) |
| --- | --- | --- | --- | --- | --- |
| 12 | R/a ≥ 2 | 80 | +69.2 | -342.1 | 0.9743 |
| 12 | R/a > 3 | 74 | +14.2 | -2.8 | 0.9914 |
| 12 | R/a ≥ 4 | 69 | +5.5 | +2.0 | 0.9947 |
| 16 | R/a ≥ 2 | 161 | +102.0 | -757.7 | 0.9652 |
| 16 | R/a > 3 | 155 | +40.0 | -30.9 | 0.9879 |
| 16 | R/a ≥ 4 | 150 | +21.1 | -7.0 | 0.9919 |

[DERIVED] The covariance is estimated from a single blocked chain per preparation and regularized. A typical slab χ²/dof is about 0.04. All Δχ² comparisons and the nominal Δχ² = 3.84 mass bands below are conditional fit diagnostics. Their frequentist coverage has not been calibrated.

[DERIVED] The Yukawa parameter absorbs the short-distance crossover from the 4D interior to the long-distance slab response. At H/a = 2, βᵢₙ = 1.27, removing the R = 2a displacement brings zero into the nominal mass band on both volumes and at all three shrinkages. At βᵢₙ = 1.60 the apparent mass persists past the nominal H = 2a, then its band reaches zero for R ≥ 2.5a on Lₛ/a = 16 and R ≥ 3.5a on Lₛ/a = 12, again at all three shrinkages. At H/a = 3, βᵢₙ = 1.60 the strict cut also includes zero on both volumes. These data resolve cut dependence and support a finite-thickness crossover. A nonzero long-distance screening mass remains unestablished.

[DERIVED] Mass bands below use shrinkage 0.35.

| H/a | βᵢₙ | Distance cut | Lₛ/a=12 mγa [band] | Lₛ/a=16 mγa [band] |
| --- | --- | --- | --- | --- |
| 2 | 1.27 | R/a ≥ 2 | 0.219 [0.0821, 0.31] | 0.194 [0.134, 0.252] |
| 2 | 1.27 | R/a > 2 | 0 [0, 0.212] | 0.134 [0, 0.214] |
| 2 | 1.60 | R/a > 2 | 0.28 [0.168, 0.367] | 0.172 [0.0878, 0.24] |
| 2 | 1.60 | R/a ≥ 2.5 | 0.28 [0.11, 0.413] | 0.152 [0, 0.24] |
| 2 | 1.60 | R/a ≥ 3.5 | 0.317 [0, 0.557] | 0.124 [0, 0.257] |
| 3 | 1.60 | R/a ≥ 3 | 0.152 [0, 0.327] | 0.179 [0.0511, 0.257] |
| 3 | 1.60 | R/a > 3 | 0.0644 [0, 0.311] | 0.152 [0, 0.251] |

[DERIVED] On 12⁴ × 16, fitting the 3D template at R ≥ max(2a,H) gives slopes of inverse coupling per lattice width of 0.786 ± 0.084 and 1.18 ± 0.11 at βᵢₙ = 1.27 and 1.60. H/a = 4 and 6 give weaker shape discrimination. The H/a = 3 result also survives increasing Lᵥ/a to 24. The exterior slope at the midpoint is about 1.50 ± 0.02 from R/a = 2 to 3. This checks the confining bulk far from the wall.

## M1c.2 · Localized chiral modes and the gap

[DERIVED] At H/a = 8 and mᵢₙ ≤ −1.1, all 16 compensated lowest modes occupy a single leaflet. The right singular vector v₀ carries 0.84–0.99 of its norm in the populated three-layer window. Across these same solves the opposite window ranges from 1.4e-07 to 1.4e-03 (median 9.6e-07). At mᵢₙ = −1.1, replicas 0, 2 and 3 occupy the left wall and replica 1 the right. Opposite chiralities occur across left-wall and right-wall replicas. At a given occupied wall, v₀ and u₀ have opposite chirality. The two peaks in the former ensemble-average plot had different replica origins.

[DERIVED] Comparing the three-layer probabilities of v₁ and v₀ assigns their dominant wall to the same side in 42/48 deep-mass pairs across the three primary widths at βᵢₙ = 1.27, and 57/64 when the βᵢₙ = 1.60 control is included. This supports a single-wall Weyl spin doublet for the majority of pairs. The assignment has exceptions. The ratio σ₁/σ₀ alone cannot identify an excited KK state or the opposite leaflet.

[DERIVED] At −1.1 the occupied left/right window means of γw are -0.940 (n=3) and +0.940 (n=1) for v₀, and +0.940 (n=3) and -0.939 (n=1) for u₀. Each mean excludes windows with probability below 0.05. The compensated 8⁵ calibration placed the two gap minima near −0.28 and −2.16 at β = 1.27.

[DERIVED] The core twist averages W > 1/2 and excludes w = ±H/2. The localized modes therefore sample a residual wrapping phase. At mᵢₙ = −1.5 and βᵢₙ = 1.27, the mode-weighted momentum floor rises from 0.023 to 0.031 to 0.044 across H/a = 4, 6, 8. The corresponding σ₀ means rise from 0.015 to 0.021 to 0.036. Across all 16 backgrounds, Pearson r at this mass is 0.909 after the core twist and 0.995 on raw links. The deep-mass gap chiefly measures leaflet holonomy. Intrinsic tunneling remains open until a leaflet-local twist or a boundary-twist scan is tested with at least four to six modes. The broader mode at −0.7 has compensated r = 0.078. The holonomy explanation at deep mass does not transfer to that branch.

## M1c.3 · Flavor thresholds

[DERIVED] At Λℓ₀ = 5, gθ = 0.001 and β𝚌 = 0.747, the smallest integer thresholds on the saved affine response curves are

|βbare | A, u = 0.1 | A, u = 0.2 | B, u = 0.1 | B, u = 0.2|
|---|---|---|---|---|
|0 | no interval | no interval | no interval | no interval|
|0.3 | 304 | 303 | no interval | no interval|
|0.45 | 199 | 198 | no interval | no interval|
|0.6 | 94 | 94 | no interval | no interval|

[DERIVED] At the matching anchor gθ = 10⁻³, Λℓ₀ = 5, Candidate B has no positive-A₀ interval. At gθ = 10⁻⁶ it is feasible at both cutoffs. The table reads the smallest admissible integer directly from the saved response rows at β𝚌 = 0.747. The values above N = 512 use the original affine extrapolation. At Λℓ₀ = 5, Candidate A retains the same integer minima at both loop couplings for the three nonzero bare couplings. At βbare = 0, weakening the loop coupling opens A’s interval at N = 514 or 513 for u = 0.1 or 0.2.

| βbare | Nmin at Λℓ₀=5, u=0.1 / 0.2 | Nmin at Λℓ₀=10, u=0.1 / 0.2 |
| --- | --- | --- |
| 0.00 | 1011 / 1009 | 1011 / 1009 |
| 0.30 | 598 / 597 | 598 / 597 |
| 0.45 | 392 / 390 | 392 / 390 |
| 0.60 | 186 / 184 | 186 / 184 |

[Methods and measurement tables](model_m_stage1c_methods.md) · [Figure](../figures/model_m_stage1c.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json)
