# Model M · Stage M1c methods and measurements

Round 1 verdict **REVISE**. This revision awaits independent Round 2 review. [Verbatim Round 1 review](model_m_stage1c_opus_review_r1.md)

## Substrate and preparations

[4+1D SUBSTRATE INPUT] Sites have ordering (w,z,y,x,t), with t fastest. All five U(1) links are integrated with Haar measure. The action is Σₚ βₚ(1−Re Uₚ). The centered DSG profile has z = asinh(3) tan(πw/Lᵥ)/tan(πH/2Lᵥ) and W = 1/[1+sinh²(z)/9]. Parallel plaquettes sample βₒᵤₜ + (βᵢₙ−βₒᵤₜ)W on site layers and normal plaquettes on forward half-layers. Widths and lattice extents in these tables are in spacing units. Homogeneous controls use constant β. There are no dynamical Wilson determinants in these quenched measurements.

[4+1D SUBSTRATE INPUT] The link sampler uses the M1b Wilson staple and Metropolis trial followed by a staple reflection, adapted to independent temporal, spatial and normal extents. All M1c gauge fields are new. Static cold chains discard 240 sweeps and record 192 observations at three-sweep intervals. Snapshots are taken at burn completion and after each 48 observations. A separate 12⁴ × 16, H/a = 3 start carries one prescribed (t,x) winding. Its flux history and observables stay separate. Both requested volumes were run for the thin βᵢₙ = 1.60 controls, and 12⁴ × 16 also has H/a = 4, 6 to test thickness scaling at this coupling. The depth controls use 12⁴ × 24. Each input record includes its seed. The homogeneous calibration uses two independent cold chains per β and volume. The fermion slabs use four independent cold chains per β and width. Each discards 192 sweeps and runs 128 more before its spectral snapshot. Independently seeded end configurations supply the four wall replicates. [[DERIVED] Ensemble inputs and raw measurements](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data)

## Winding and holonomy

[DERIVED] The oriented plaquette is Uμ(x) Uν(x+μ) Uμ(x+ν)* Uν(x)*. Summing its principal angles on each complete wrapped μν torus gives 2π times an integer because the product of the plaquettes telescopes. Every saved configuration retains the integer arrays for all ten orientations, indexed by the three spectator coordinates. An entire slice with at least 80% identical nonzero integer winding flags coherent flux. This test uses every choice of spectator coordinate and is applied at each snapshot. A primary chain entry marked zero throughout has no such nonzero slice on any saved field. Individual nonzero local plane fluxes in a disordered exterior remain in the census. Sparse snapshots cannot exclude excursions between saves. The winding control carries its own label even if its winding relaxes. [Plane counts and flux flags](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/flux_census.csv)

[DERIVED] For each direction, the core twist removes arg ⟨∏Uμ⟩/Lμ from every link phase in that direction. The core is exactly W > 1/2 (the nominal endpoints are excluded). In a homogeneous calibration the mean is over the entire volume and all five directions are twisted. Closed plaquettes have one positively and one negatively oriented occurrence of each twist, so their factors cancel. A winding loop acquires exp(−i Lμ θ̄μ). Its wrapping phase vanishes after compensation if the initial complex mean is nonzero. Each saved audit records the loop phases and magnitudes, integer census, direct maximum plaquette difference, and residual core-loop phase. This is a change in fermion holonomy on a torus that preserves gauge action.

## Static sources and finite periodic models

[DERIVED] Each measured wrapping line is stored both raw and conditionally integrated. For local staple s the single-link conditional expectation is (s/|s|) I₁(|s|)/I₀(|s|), evaluated by linear interpolation on the sampler’s 1/256 staple grid. Temporal links of one straight line share no plaquette. For nearest-neighbor lines, integrating one side and averaging over orientations avoids the shared-plaquette dependence. More distant pairs permit both integrations. A spatial FFT computes all translations and the full cubic reflection/permutation orbit average at each inequivalent displacement. The primary layer is w=0 even for H/a=2. The exterior readout uses w=Lᵥ/2. From the real pair mean C, aV = −ln C/Lₜ is reported where C exceeds three within-chain standard errors. Exterior sign-indefinite estimates remain recorded. [All source separations and autocorrelations](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/static_potentials.csv)

[DERIVED] On a periodic Fourier mode, −Δ has eigenvalue λ = Σ(2−zⱼ−zⱼ⁻¹) = Σ4 sin²(kⱼ/2). The Fourier coefficients of its zero-mean inverse are 1/λ except at the origin, where they vanish. For each of L = 12, 16, 24 the finite geometric sum of powers of a nontrivial Lth root vanishes and the sum at unity is L. Taking the product for the three or four coordinates proves −ΔG = δ − 1/volume on each specified torus. The 4D table evaluates at normal separation zero. SymPy formed the symbolic shift multiplier and exact trigonometric eigenvalues, then evaluated the finite inverse by multidimensional FFT. Wolfram independently inverted the normal spectrum before taking its 3D Fourier transform. Across 494 vector/geometry rows, the largest differences are 2.8e-17 for G₃ and 1.4e-17 for G₄. Numerical tables carry floating-point rounding. [SymPy/FFT values](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/green_sympy.csv) · [Wolfram values](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/green_wolfram.csv) · [Cross-engine check](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/cas_comparison.json)

[DERIVED] Errors take the larger of the initial-positive-pair autocorrelation estimate and the contiguous block-mean error. For a distance cut, the shared covariance block length is the largest selected marginal block length, capped at 24 observations to retain at least eight blocks. Diagonal variances use the autocorrelation-aware delta-method errors of V. Off-diagonals use correlations of the common block means with diagonal shrinkage 0.15, 0.35 and 0.65. At the primary 0.35 value a leave-one-distance-out refit uses the Schur complement of the inverse covariance, profiles the mass again, and retains the conditional prediction residual and coefficient range. Cross-distance pulls, χ², AIC and BIC are conditional diagnostics with an estimated covariance. Split-half differences measure drift separately. [Orientation-by-layer records and drift](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/layer_plaquettes.csv) · [Core/exterior summary](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/static_diagnostics.csv)

[DERIVED] The templates have an additive self energy and a nonnegative coefficient multiplying −G₃, −G₄, −G₃(m) or Rper. The minimum-image Euclidean norm gives Rper. The Yukawa sum uses 1/(λ+m²) with the zero mode omitted. Its profiled nonnegative mass grid includes zero and 180 log-spaced positive values from 0.004 to 6. The quoted nominal 68% and 95% intervals interpolate Δχ² = 1 and 3.84146. An open upper endpoint means that the scan fails to bound it. AIC = χ²+2k and BIC = χ²+k ln n use k=2 or 3. The full table supplies each model’s coefficient, uncertainty, χ², dof, χ²/dof, AIC/BIC, mass intervals and leave-one-out diagnostics, including R≥2, R≥max(2,H) and R>max(a,H). The original homogeneous reference at R ≥ 2a is retained alongside the matched-cut analysis below. [All fits, mass profiles and shrinkage variants](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/static_fits.json) · [Model comparison table](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/fit_comparison.csv)

[DERIVED] Original all-geometry fit table. Every row uses R ≥ max(2a,H) at shrinkage 0.35. For homogeneous rows H = 0 and the cut is R ≥ 2a. The last column gives a conditional Δχ² = 3.84 band.

|[DERIVED] geometry | H | βin | start | R vectors | χ²₃/dof | χ²₄/dof | χ² string/dof | χ² Yukawa/dof | mγa [95%]|
|---|---|---|---|---|---|---|---|---|---|
|12×12³×16 | 0 | 1.27 | cold | 80 | 4.51 | 0.124 | 61.4 | 0.347 | 0.634 [0.575, 0.685]|
|12×12³×16 | 2 | 1.27 | cold | 80 | 0.306 | 1.39 | 38.1 | 0.24 | 0.219 [0.0821, 0.31]|
|12×12³×16 | 3 | 1.27 | cold | 76 | 0.0388 | 0.328 | 7.14 | 0.0393 | 0.0349 [0, 0.286]|
|12×12³×16 | 4 | 1.27 | cold | 69 | 0.0481 | 0.0379 | 0.642 | 0.0302 | 0.292 [0, 0.559]|
|12×12³×16 | 6 | 1.27 | cold | 44 | 0.0682 | 0.0753 | 0.386 | 0.0698 | 0 [0, 0.821]|
|12×12³×16 | 2 | 1.6 | cold | 80 | 0.516 | 1.71 | 57.3 | 0.0704 | 0.317 [0.246, 0.372]|
|12×12³×16 | 3 | 1.6 | cold | 76 | 0.0404 | 0.231 | 5.95 | 0.0351 | 0.152 [0, 0.327]|
|12×12³×16 | 4 | 1.6 | cold | 69 | 0.0661 | 0.0661 | 1.64 | 0.0542 | 0.248 [0, 0.486]|
|12×12³×16 | 6 | 1.6 | cold | 44 | 0.175 | 0.205 | 0.535 | 0.179 | 0 [0, 0.565]|
|8×16³×16 | 0 | 1.27 | cold | 161 | 4.8 | 0.0393 | 53.9 | 0.223 | 0.584 [0.538, 0.613]|
|8×16³×16 | 2 | 1.27 | cold | 161 | 0.152 | 1.91 | 43 | 0.0582 | 0.194 [0.134, 0.252]|
|8×16³×16 | 3 | 1.27 | cold | 157 | 0.0455 | 0.403 | 7.33 | 0.0458 | 0 [0, 0.144]|
|8×16³×16 | 4 | 1.27 | cold | 150 | 0.05 | 0.0946 | 2.16 | 0.0351 | 0.179 [0, 0.293]|
|8×16³×16 | 2 | 1.6 | cold | 161 | 0.245 | 1.32 | 28.8 | 0.0641 | 0.228 [0.173, 0.274]|
|8×16³×16 | 3 | 1.6 | cold | 157 | 0.0566 | 0.372 | 10.9 | 0.0267 | 0.179 [0.0511, 0.257]|
|12×12³×24 | 3 | 1.27 | cold | 76 | 0.0555 | 0.263 | 7.15 | 0.0541 | 0.119 [0, 0.321]|
|12×12³×24 | 4 | 1.27 | cold | 69 | 0.0151 | 0.0286 | 1.05 | 0.00965 | 0.219 [0, 0.504]|
|12×12³×16 | 3 | 1.27 | wound | 31 | 3.07e+03 | 3.61e+03 | 3.44e+03 | 3.18e+03 | 0 [0, 0.00635]|


[DERIVED] Strong-coupling exterior pair means can be smaller than their direct errors. For each cold slab and both confined controls a separate exact character expansion of the same periodic action writes exp(β cos θ) as Σₙ Iₙ(β)exp(inθ). Link integration enforces integer closed surfaces away from the static source. Cube moves and all ten torus winding-sheet proposals preserve the target. A source strip grows or shrinks by one plaquette, with weight ratio Iₙ₊₁/Iₙ or Iₙ₋₁/Iₙ. At areas Lₜ, 2Lₜ, 3Lₜ it wraps time. Equal-sample Bennett ratios give the forward/reverse log partition ratios. Each path starts with 24 full sweeps. Each step takes another full sweep, 12 local sweeps and 72 measurements including three more full sweeps. Local cube sweeps near the source are independent of the occupation and preserve the same measure. The dual ratio sums gauge sectors of the full action. It serves as an independent exterior check alongside the central-ensemble direct measurements. The quoted R=2→3 slope uncertainty is the largest of the summed per-step standard errors divided by Lₜ, half the forward/reverse spread and the slice-to-slice scatter of the mean. [Exterior energies, increments and spreads](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/exterior_potential.csv) · [Elementary insertion free energies](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/exterior_steps.csv)

[DERIVED] The string increment in this table uses R/a = 2 → 3 at the exterior midpoint. The plaquettes are local.

|[DERIVED] geometry | H | βin | Q flag | core P∥ | exterior P∥ | exterior slope from 2→3|
|---|---|---|---|---|---|---|
|12×12³×16 | 0 | 0.45 | zero | 0.22251 ± 0.00015 | 0.22220 ± 0.00015 | 1.5122 ± 0.0043|
|12×12³×16 | 0 | 1.27 | zero | 0.82514 ± 0.00010 | 0.825135 ± 0.000099 | unresolved|
|12×12³×16 | 2 | 1.27 | zero | 0.817008 ± 0.000097 | 0.22258 ± 0.00019 | 1.5072 ± 0.0094|
|12×12³×16 | 3 | 1.27 | zero | 0.822076 ± 0.000096 | 0.22239 ± 0.00015 | 1.500 ± 0.016|
|12×12³×16 | 4 | 1.27 | zero | 0.823640 ± 0.000088 | 0.22232 ± 0.00013 | 1.494 ± 0.019|
|12×12³×16 | 6 | 1.27 | zero | 0.824605 ± 0.000099 | 0.22251 ± 0.00015 | 1.502 ± 0.012|
|12×12³×16 | 2 | 1.6 | zero | 0.859294 ± 0.000063 | 0.22241 ± 0.00013 | 1.502 ± 0.013|
|12×12³×16 | 3 | 1.6 | zero | 0.862898 ± 0.000082 | 0.22255 ± 0.00015 | 1.5104 ± 0.0067|
|12×12³×16 | 4 | 1.6 | zero | 0.863968 ± 0.000070 | 0.22258 ± 0.00019 | 1.497 ± 0.015|
|12×12³×16 | 6 | 1.6 | zero | 0.864665 ± 0.000080 | 0.22229 ± 0.00017 | 1.485 ± 0.025|
|8×16³×16 | 0 | 0.45 | zero | 0.22233 ± 0.00012 | 0.22253 ± 0.00011 | 1.5133 ± 0.0032|
|8×16³×16 | 0 | 1.27 | zero | 0.825122 ± 0.000067 | 0.825301 ± 0.000088 | unresolved|
|8×16³×16 | 2 | 1.27 | zero | 0.816827 ± 0.000070 | 0.22258 ± 0.00012 | 1.499 ± 0.018|
|8×16³×16 | 3 | 1.27 | zero | 0.821996 ± 0.000075 | 0.22230 ± 0.00012 | 1.5100 ± 0.0052|
|8×16³×16 | 4 | 1.27 | zero | 0.823891 ± 0.000059 | 0.22251 ± 0.00012 | 1.505 ± 0.011|
|8×16³×16 | 2 | 1.6 | zero | 0.859270 ± 0.000056 | 0.22248 ± 0.00011 | 1.500 ± 0.013|
|8×16³×16 | 3 | 1.6 | zero | 0.862968 ± 0.000051 | 0.22260 ± 0.00011 | 1.5069 ± 0.0082|
|12×12³×24 | 3 | 1.27 | zero | 0.822013 ± 0.000093 | 0.22225 ± 0.00016 | 1.5068 ± 0.0069|
|12×12³×24 | 4 | 1.27 | zero | 0.823796 ± 0.000081 | 0.22247 ± 0.00015 | 1.500 ± 0.016|
|12×12³×16 | 3 | 1.27 | coherent | 0.82190 ± 0.00010 | 0.22246 ± 0.00019 | unresolved|


[DERIVED] At each deconfined-width candidate the fitted coefficient of −G₃ is g₄². Inverting the coefficient and propagating its conditional error gives the table below for R≥max(2,H). For comparison the measured plaquette-weighted stiffness is Σβ⟨P∥⟩; its excess version uses β−βout. Four-width scaling fits use independent equal-geometry ensembles with free intercepts. The sums describe the imposed gauge profile. Their normalization and quantum renormalization are tested by the measurement. [All thickness estimators](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/thickness.csv) · [Slopes and fit quality](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/stiffness_scaling.csv)

[DERIVED] The distance cut for every fitted inverse coupling below is R ≥ max(2a,H), with shrinkage 0.35.

|[DERIVED] geometry | βin | H | 1/g₄² | Σβ | Σ(β−βout) | Σβ⟨P∥⟩|
|---|---|---|---|---|---|---|
|12×12³×16 | 1.27 | 2 | 1.986 ± 0.035 | 8.87 | 1.67 | 3.56|
|12×12³×16 | 1.27 | 3 | 2.716 ± 0.096 | 9.69 | 2.49 | 4.39|
|12×12³×16 | 1.27 | 4 | 3.96 ± 0.37 | 10.5 | 3.28 | 5.35|
|12×12³×16 | 1.27 | 6 | 5.07 ± 0.86 | 12 | 4.82 | 7.1|
|12×12³×16 | 1.6 | 2 | 2.747 ± 0.037 | 9.54 | 2.34 | 4.27|
|12×12³×16 | 1.6 | 3 | 3.98 ± 0.16 | 10.7 | 3.49 | 5.57|
|12×12³×16 | 1.6 | 4 | 5.12 ± 0.31 | 11.8 | 4.6 | 6.72|
|12×12³×16 | 1.6 | 6 | 6.5 ± 1.3 | 14 | 6.75 | 9.12|
|8×16³×16 | 1.27 | 2 | 1.971 ± 0.022 | 8.87 | 1.67 | 3.56|
|8×16³×16 | 1.27 | 3 | 2.809 ± 0.077 | 9.69 | 2.49 | 4.39|
|8×16³×16 | 1.27 | 4 | 3.82 ± 0.18 | 10.5 | 3.28 | 5.35|
|8×16³×16 | 1.6 | 2 | 2.702 ± 0.037 | 9.54 | 2.34 | 4.27|
|8×16³×16 | 1.6 | 3 | 4.150 ± 0.085 | 10.7 | 3.49 | 5.57|
|12×12³×24 | 1.27 | 3 | 2.82 ± 0.11 | 13.3 | 2.51 | 5.21|
|12×12³×24 | 1.27 | 4 | 3.98 ± 0.27 | 14.1 | 3.33 | 6.17|


## Matched cuts, covariance and crossover

[DERIVED] The covariance is estimated from a single blocked chain per preparation and regularized. A typical slab χ²/dof is about 0.04. All Δχ² comparisons and the nominal Δχ² = 3.84 mass bands below are conditional fit diagnostics. Their frequentist coverage has not been calibrated.

[DERIVED] With the same distance cut and the same 0.35 covariance shrinkage, Δχ² = χ²₄ − χ²₃ distinguishes the H/a = 3 slab from the homogeneous β = 1.27 control most clearly on 8 × 16³ × 16. At R > 3a the two differences are +40.0 and −30.9. On 12 × 12³ × 16 they are +14.2 and −2.8, and the small control changes sign at R ≥ 4a. The short-cut control gives a much larger difference. At Lᵥ/a = 16, the first nonzero transverse momentum sets a length of about Lᵥ/(2π) ≈ 2.5a. Beyond it the periodic 4D kernel approaches the shape of the 3D kernel. Their unweighted Pearson shape correlation for R > 3a is 0.988–0.991.

| Lₛ/a | Distance cut, both ensembles | Vectors each | H/a=3 Δχ² | Homogeneous Δχ² | corr(G₃,G₄) |
| --- | --- | --- | --- | --- | --- |
| 12 | R/a ≥ 2 | 80 | +69.2 | -342.1 | 0.9743 |
| 12 | R/a > 3 | 74 | +14.2 | -2.8 | 0.9914 |
| 12 | R/a ≥ 4 | 69 | +5.5 | +2.0 | 0.9947 |
| 16 | R/a ≥ 2 | 161 | +102.0 | -757.7 | 0.9652 |
| 16 | R/a > 3 | 155 | +40.0 | -30.9 | 0.9879 |
| 16 | R/a ≥ 4 | 150 | +21.1 | -7.0 | 0.9919 |

[DERIVED] Exact χ², coefficient, mass, blocks, nominal intervals and leave-one-vector-out refits for every model at shrinkages 0.15, 0.35 and 0.65 are retained. Identical R ≥ 2a and R ≥ max(2a,H) masks at H/a = 2 appear once. On the smaller homogeneous control at R ≥ 4a the saved-history refit gives +2.0 for Δχ² at shrinkage 0.35. The reviewer quoted +2.6. Both give the same weak reversal. [Full fit records](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/static_models.json) · [Cut, shrinkage and omission table](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/cut_sensitivity.csv)

[DERIVED] The Yukawa parameter absorbs the short-distance crossover from the 4D interior to the long-distance slab response. At H/a = 2, βᵢₙ = 1.27, removing the R = 2a displacement brings zero into the nominal mass band on both volumes and at all three shrinkages. At βᵢₙ = 1.60 the apparent mass persists past the nominal H = 2a, then its band reaches zero for R ≥ 2.5a on Lₛ/a = 16 and R ≥ 3.5a on Lₛ/a = 12, again at all three shrinkages. At H/a = 3, βᵢₙ = 1.60 the strict cut also includes zero on both volumes. These data resolve cut dependence and support a finite-thickness crossover. A nonzero long-distance screening mass remains unestablished.

| Lₛ/a | H/a | βᵢₙ | Distance cut | mγa [band], 0.15 | 0.35 | 0.65 | LOO mγa, 0.35 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 12 | 2 | 1.27 | R/a ≥ 2 | 0.269 [0.172, 0.353] | 0.219 [0.0821, 0.31] | 0.158 [0, 0.255] | 0–0.219 |
| 16 | 2 | 1.27 | R/a ≥ 2 | 0.219 [0.163, 0.268] | 0.194 [0.134, 0.252] | 0.179 [0.114, 0.229] | 0.134–0.202 |
| 12 | 2 | 1.27 | R/a > 2 | 0.0698 [0, 0.247] | 0 [0, 0.212] | 0 [0, 0.175] | 0–0 |
| 16 | 2 | 1.27 | R/a > 2 | 0.14 [0, 0.217] | 0.134 [0, 0.214] | 0.124 [0, 0.201] | 0.109–0.134 |
| 12 | 2 | 1.6 | R/a ≥ 2 | 0.317 [0.258, 0.37] | 0.317 [0.246, 0.372] | 0.304 [0.243, 0.368] | 0.28–0.317 |
| 16 | 2 | 1.6 | R/a ≥ 2 | 0.238 [0.192, 0.29] | 0.228 [0.173, 0.274] | 0.21 [0.164, 0.256] | 0.172–0.228 |
| 12 | 2 | 1.6 | R/a > 2 | 0.269 [0.174, 0.352] | 0.28 [0.168, 0.367] | 0.28 [0.175, 0.37] | 0.269–0.28 |
| 16 | 2 | 1.6 | R/a > 2 | 0.179 [0.101, 0.246] | 0.172 [0.0878, 0.24] | 0.172 [0.0907, 0.23] | 0.152–0.172 |
| 12 | 2 | 1.6 | R/a ≥ 2.5 | 0.269 [0.113, 0.389] | 0.28 [0.11, 0.413] | 0.292 [0.117, 0.413] | 0.28–0.292 |
| 16 | 2 | 1.6 | R/a ≥ 2.5 | 0.152 [0, 0.241] | 0.152 [0, 0.24] | 0.152 [0, 0.233] | 0.14–0.152 |
| 12 | 2 | 1.6 | R/a ≥ 3.5 | 0.344 [0, 0.557] | 0.317 [0, 0.557] | 0.292 [0, 0.519] | 0.317–0.33 |
| 16 | 2 | 1.6 | R/a ≥ 3.5 | 0.124 [0, 0.251] | 0.124 [0, 0.257] | 0.124 [0, 0.254] | 0.119–0.124 |
| 12 | 3 | 1.6 | R/a ≥ 2 | 0.405 [0.335, 0.466] | 0.358 [0.285, 0.43] | 0.317 [0.242, 0.384] | 0.238–0.358 |
| 16 | 3 | 1.6 | R/a ≥ 2 | 0.358 [0.324, 0.386] | 0.33 [0.291, 0.364] | 0.292 [0.259, 0.332] | 0.219–0.33 |
| 12 | 3 | 1.6 | R/a ≥ 3 | 0.186 [0, 0.348] | 0.152 [0, 0.327] | 0.119 [0, 0.301] | 0.0758–0.152 |
| 16 | 3 | 1.6 | R/a ≥ 3 | 0.179 [0.075, 0.249] | 0.179 [0.0511, 0.257] | 0.172 [0.0383, 0.248] | 0.152–0.179 |
| 12 | 3 | 1.6 | R/a > 3 | 0.101 [0, 0.321] | 0.0644 [0, 0.311] | 0 [0, 0.294] | 0–0.0728 |
| 16 | 3 | 1.6 | R/a > 3 | 0.146 [0, 0.236] | 0.152 [0, 0.251] | 0.152 [0, 0.245] | 0.14–0.152 |

[DERIVED] On Lₛ/a = 12 at H/a = 2, βᵢₙ = 1.27, the R ≥ 2a band reaches zero at shrinkage 0.65. At 0.35 the leave-one-distance-out mass spans 0–0.219. On the larger lattice at H/a = 3, βᵢₙ = 1.60, removing R = 3a changes the 0.35 fit from 0.179 [0.051, 0.257] to 0.152 [0, 0.251]. The homogeneous Coulomb control itself gives an apparent 3D Yukawa mass around 0.6 at R ≥ 2a. The stronger interior coupling gives a larger apparent mass despite its greater plaquette order. At H/a = 2 the apparent mass also increases on the longer temporal lattice, although the spatial extent changes at the same time. These comparisons favor template mismatch at short distances.

[DERIVED] With the input profile and the M1b central β𝚌, the width where β(w) exceeds 0.747 at nominal H/a = 2 is 2.29a at βᵢₙ = 1.27 and 2.54a at 1.60. This geometric estimate is only a proxy for a deconfined width.

[DERIVED] Four-width slope ranges cover R ≥ 2a, R ≥ max(2a,H) and R > H, and all three shrinkages. The omitted-width range uses R ≥ max(2a,H), shrinkage 0.35. [Width omissions and slopes](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/thickness_sensitivity.csv)

| βᵢₙ | Slope vs H, all cuts | Slope vs integrated excess, all cuts | Slope vs H, omit one width |
| --- | --- | --- | --- |
| 1.27 | 0.27–0.80 | 0.34–0.99 | 0.74–0.95 |
| 1.6 | 0.37–1.19 | 0.33–1.05 | 1.02–1.21 |

[DERIVED] Restricting the four-width fits to R ≥ max(2a,H) and R > H gives slopes against width of 0.72–0.80 at βᵢₙ = 1.27 and 1.03–1.19 at 1.60 across the three shrinkages. Including R ≥ 2a regardless of H brings shorter separations into the thicker-slab fits and materially lowers the slopes.

[DERIVED] The integrated excess has a geometric slope near βᵢₙ−βₒᵤₜ. This accounts for part of the near-unit slope against excess stiffness. At βᵢₙ = 1.60 the inverse 3D coupling tends to rise as short separations are removed. At βₒᵤₜ = 0.45 the leading character-expansion exterior slope −ln[I₁(β)/I₀(β)] is 1.516, close to the midpoint R/a=2→3 measurement near 1.50. It probes bulk confinement at the midpoint only.

[DERIVED] Both CAS engines use the same zero-mode convention. The multiplier and plaquette cancellations are algebraic consistency checks. The independent numerical evidence is the saved site-space Poisson residual below 10⁻¹³ and agreement of the two Green-function tables to 2.8 × 10⁻¹⁷ (3D) and 1.4 × 10⁻¹⁷ (4D).

## Wilson masses and chiral profiles

[4+1D SUBSTRATE INPUT] The five-dimensional r=1 Wilson stencil has four-component Euclidean spinors, γw = diag(1,1,−1,−1), conjugated forward transport, and periodic boundaries. It is built from the pinned M1b stencil, acting exclusively on new M1c inputs. The interior scan uses m(w)=0.3−(0.3−mᵢₙ)W(w). The two lowest Ritz pairs of D†D give right singular vectors v. Their singular values are ‖Dv‖ and u = Dv/σ. The explicit left residual ‖D†u−σv‖ is independently recorded for both modes; every mass also has a randomized adjoint check. Complex Hermitian iteration uses a 28-vector Krylov space and relative tolerance 3 × 10⁻⁶. The solve records the complete probability and chirality densities of each vector. Four-start standard errors describe this small quenched sample.

[DERIVED] With constant mean-field links u₀ = ⟨P⟩¹⁄⁴ the Wilson scalar term is m + rΣ(1−u₀ cos p). The sine term vanishes at each corner. Solving for zero gives m₁ = −5r(1−u₀), m₂ = −2ru₀−5r(1−u₀), with five choices of one π component. The interacting calibration scans both branches from +0.2 to −2.8 in increments of 0.2 and refines each coarse minimum within ±0.2 at increments of 0.05. The local parabola uses σ² and three adjacent masses. A positive finite-volume singular minimum does not by itself prove a thermodynamic gap closing or its multiplicity. The table lists the two independent fitted vertices, and the individual raw spectra and tadpole estimates are retained. [All calibration points](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/mass_points.csv) · [Mass calibration by configuration](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/mass_calibration.csv)

|[DERIVED] β | L | branch | m minimum, run 1 / 2 | minimum gap, run 1 / 2 | mean field, run 1 / 2|
|---|---|---|---|---|---|
|1.27 | 6 | 1 | -0.2814 / -0.2793 | 0.01751 / 0.01963 | -0.2352 / -0.2322|
|1.27 | 6 | 2 | -2.161 / -2.162 | 0.0006363 / 0.0006882 | -2.141 / -2.139|
|1.27 | 8 | 1 | -0.2804 / -0.2804 | 0.01883 / 0.01852 | -0.2342 / -0.2344|
|1.27 | 8 | 2 | -2.16 / -2.158 | 0.002511 / 0.0009192 | -2.141 / -2.141|
|1.6 | 6 | 1 | -0.2153 / -0.2154 | 0.0146 / 0.01441 | -0.1818 / -0.1784|
|1.6 | 6 | 2 | -2.123 / -2.122 | 0.004805 / 0.0133 | -2.109 / -2.107|
|1.6 | 8 | 1 | -0.2128 / -0.2123 | 0.01211 / 0.01178 | -0.1776 / -0.1776|
|1.6 | 8 | 2 | -2.12 / -2.119 | 0.01069 / 0.01341 | -2.107 / -2.107|


[DERIVED] The smooth control uses each saved field’s layer plaquettes, with site brane hops P∥(w)¹⁄⁴ and forward normal hops P⊥(w+1/2)¹⁄⁴. In a parallel momentum block the diagonal Wilson scalar is 5+m(w)−u∥(w)Σcos p. The parallel spin term is i u∥(w)γ·sin p. A fixed Spin(4) rotation aligns this vector with one gamma matrix and commutes with γw, leaving two identical spin blocks. The lower spin component hops forward with −uᵥ(w+1/2) and the upper component hops back with −uᵥ(w−1/2). Direct SVD of the 2Lᵥ block for each of 70 permutation/reflection classes covers all 8⁴ momenta. Each snapshot’s meanfield.json gives p=0 and the global minimum, winning momentum, degeneracy and both profiles averaged over the degenerate lowest subspace.

[DERIVED] The immutable Round 1 CSVs retain their original ungated chirality columns. The revision uses only the occupied-face values tabulated below. pᵥ and pᵤ sum squared spinor components over the four parallel coordinates. The leaflet windows each contain three layers centered at ±H/2; even at H=4 both exclude the center. Window/center divides their total weight by 6p(0). Separate left and right peak/center ratios, the largest peak, window weights, exterior probability and conditional γw polarizations are retained. The two vectors are analyzed independently. The label “peak/center” is the largest value in the two windows divided by the center probability. The width fit minimizes the four-start-mean χ² for A exp(−H/ξw) vs a constant for each interior mass. With three widths the fits have only one and two residual degrees of freedom. The error bars omit finite-volume and topology-selection systematics. [All raw and compensated singular values and residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/levels.csv) · [Per-snapshot wall and mean-field observables](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/wall_metrics.csv) · [All ensemble mean values and errors](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/wall_summary.csv) · [Individual layer profiles and polarizations](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/mode_profiles.json) · [Ensemble layer profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/layer_modes.csv) · [Exponential and floor comparisons](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/width_fits.csv)

### Individual modes and occupied-face chirality

[DERIVED] At H/a = 8 and mᵢₙ ≤ −1.1, all 16 compensated lowest modes occupy a single leaflet. The right singular vector v₀ carries 0.84–0.99 of its norm in the populated three-layer window. Across these same solves the opposite window ranges from 1.4e-07 to 1.4e-03 (median 9.6e-07). At mᵢₙ = −1.1, replicas 0, 2 and 3 occupy the left wall and replica 1 the right. Opposite chiralities occur across left-wall and right-wall replicas. At a given occupied wall, v₀ and u₀ have opposite chirality. The two peaks in the former ensemble-average plot had different replica origins.

[DERIVED] Comparing the three-layer probabilities of v₁ and v₀ assigns their dominant wall to the same side in 42/48 deep-mass pairs across the three primary widths at βᵢₙ = 1.27, and 57/64 when the βᵢₙ = 1.60 control is included. This supports a single-wall Weyl spin doublet for the majority of pairs. The assignment has exceptions. The ratio σ₁/σ₀ alone cannot identify an excited KK state or the opposite leaflet.

[DERIVED] At −1.1 the occupied left/right window means of γw are -0.940 (n=3) and +0.940 (n=1) for v₀, and +0.940 (n=3) and -0.939 (n=1) for u₀. Each mean excludes windows with probability below 0.05. The compensated 8⁵ calibration placed the two gap minima near −0.28 and −2.16 at β = 1.27.

[4+1D SUBSTRATE INPUT] For this diagnostic, a populated face has probability ≥ 0.05 in its three-layer window. [DERIVED] For each singular vector and each snapshot, sum its saved chirality density over that window and divide by its probability only if it passes the gate. Conditional means weight occupied replicas equally. A lone observation supplies a value and count, with no ensemble standard error. The same-wall classification compares the larger of the left and right window weights for each vector. It can also be evaluated when both faces are populated. [Both face weights and gated chiralities, modes 0 and 1](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/face_modes.csv) · [Per-snapshot wall assignments](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/same_wall.csv) · [Occupied-face counts, means and errors](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/gated_chirality.csv)

| βᵢₙ | H/a | Deep pairs | Only one gate passes, v₀ | Only one gate passes, u₀ | v₀/v₁ same side | u₀/u₁ same side |
| --- | --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | 16 | 8 | 8 | 14 | 13 |
| 1.27 | 6 | 16 | 16 | 16 | 16 | 16 |
| 1.27 | 8 | 16 | 16 | 16 | 12 | 12 |
| 1.6 | 6 | 16 | 15 | 15 | 15 | 15 |

[DERIVED] This table covers all four masses mᵢₙ ≤ −1.1. The review cited 43/48 same-wall pairs. With the explicit three-layer v-weight criterion and primary βᵢₙ = 1.27 selection above we obtain 42/48. Counting the additional coupling has a different denominator. Window occupations provide spatial evidence for the spin-doublet interpretation, without a direct spin measurement.


| βᵢₙ | H/a | mᵢₙ | σ₀ comp | σ₁ comp | σ₀ raw | MF minimum | v₀ γw left (n) | v₀ γw right (n) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | -1.8 | 0.0147 ± 0.0029 | 0.0173 ± 0.0028 | 0.245 ± 0.042 | 0.02387 ± 0.00021 | -0.892 (4) | +0.901 (4) |
| 1.27 | 4 | -1.5 | 0.0146 ± 0.0030 | 0.0194 ± 0.0026 | 0.249 ± 0.043 | 0.001381 ± 0.000035 | -0.938 (1) | +0.939 (3) |
| 1.27 | 4 | -1.3 | 0.0143 ± 0.0028 | 0.0185 ± 0.0022 | 0.252 ± 0.043 | 0.0002803 ± 0.0000050 | -0.941 (1) | +0.942 (3) |
| 1.27 | 4 | -1.1 | 0.0113 ± 0.0025 | 0.0143 ± 0.0021 | 0.256 ± 0.044 | 0.002930 ± 0.000072 | -0.937 (4) | +0.939 (4) |
| 1.27 | 4 | -0.9 | 0.02583 ± 0.00046 | 0.02825 ± 0.00056 | 0.265 ± 0.045 | 0.02831 ± 0.00027 | -0.916 (4) | +0.918 (4) |
| 1.27 | 4 | -0.7 | 0.09768 ± 0.00086 | 0.09955 ± 0.00096 | 0.296 ± 0.045 | 0.09080 ± 0.00051 | -0.842 (4) | +0.844 (4) |
| 1.27 | 4 | -0.5 | 0.2052 ± 0.0011 | 0.2065 ± 0.0011 | 0.365 ± 0.042 | 0.19020 ± 0.00071 | -0.731 (4) | +0.731 (4) |
| 1.27 | 6 | -1.8 | 0.0213 ± 0.0042 | 0.0260 ± 0.0030 | 0.233 ± 0.022 | 0.001529 ± 0.000015 | -0.929 (2) | +0.929 (2) |
| 1.27 | 6 | -1.5 | 0.0213 ± 0.0039 | 0.0256 ± 0.0031 | 0.238 ± 0.022 | 0.0000391 ± 0.0000015 | -0.934 (2) | +0.935 (2) |
| 1.27 | 6 | -1.3 | 0.0211 ± 0.0039 | 0.0253 ± 0.0033 | 0.243 ± 0.022 | 0.00000533 ± 0.00000035 | -0.938 (2) | +0.939 (2) |
| 1.27 | 6 | -1.1 | 0.0208 ± 0.0039 | 0.0246 ± 0.0036 | 0.248 ± 0.022 | 0.0001637 ± 0.0000039 | -0.940 (2) | +0.942 (2) |
| 1.27 | 6 | -0.9 | 0.0148 ± 0.0032 | 0.0175 ± 0.0032 | 0.253 ± 0.022 | 0.005552 ± 0.000041 | -0.941 (4) | +0.941 (4) |
| 1.27 | 6 | -0.7 | 0.0255 ± 0.0032 | 0.0272 ± 0.0031 | 0.265 ± 0.023 | 0.03441 ± 0.00014 | -0.928 (4) | +0.928 (4) |
| 1.27 | 6 | -0.5 | 0.1118 ± 0.0025 | 0.1131 ± 0.0024 | 0.303 ± 0.022 | 0.10691 ± 0.00029 | -0.872 (4) | +0.870 (4) |
| 1.6 | 6 | -1.8 | 0.0242 ± 0.0037 | 0.0275 ± 0.0044 | 0.167 ± 0.026 | 0.002178 ± 0.000017 | -0.942 (4) | +0.936 (1) |
| 1.6 | 6 | -1.5 | 0.0246 ± 0.0038 | 0.0279 ± 0.0044 | 0.170 ± 0.027 | 0.00000322 ± 0.00000021 | -0.947 (4) | — (0) |
| 1.6 | 6 | -1.3 | 0.0244 ± 0.0036 | 0.0275 ± 0.0042 | 0.173 ± 0.027 | 0.00001523 ± 0.00000040 | -0.950 (4) | — (0) |
| 1.6 | 6 | -1.1 | 0.0240 ± 0.0034 | 0.0267 ± 0.0039 | 0.177 ± 0.027 | 0.0000237 ± 0.0000012 | -0.953 (4) | — (0) |
| 1.6 | 6 | -0.9 | 0.0216 ± 0.0029 | 0.0234 ± 0.0031 | 0.181 ± 0.027 | 0.002482 ± 0.000027 | -0.955 (4) | +0.952 (2) |
| 1.6 | 6 | -0.7 | 0.0102 ± 0.0019 | 0.0115 ± 0.0018 | 0.189 ± 0.027 | 0.02066 ± 0.00013 | -0.950 (4) | +0.941 (4) |
| 1.6 | 6 | -0.5 | 0.0726 ± 0.0019 | 0.0735 ± 0.0018 | 0.215 ± 0.026 | 0.07652 ± 0.00030 | -0.909 (4) | +0.896 (4) |
| 1.27 | 8 | -1.8 | 0.0377 ± 0.0065 | 0.0394 ± 0.0065 | 0.188 ± 0.032 | 0.00002862 ± 0.00000075 | -0.928 (3) | +0.928 (1) |
| 1.27 | 8 | -1.5 | 0.0363 ± 0.0064 | 0.0382 ± 0.0062 | 0.193 ± 0.033 | 0.00000621 ± 0.00000014 | -0.934 (3) | +0.934 (1) |
| 1.27 | 8 | -1.3 | 0.0350 ± 0.0062 | 0.0371 ± 0.0059 | 0.197 ± 0.033 | 0.0000000881 ± 0.0000000030 | -0.937 (3) | +0.937 (1) |
| 1.27 | 8 | -1.1 | 0.0333 ± 0.0059 | 0.0356 ± 0.0055 | 0.201 ± 0.033 | 0.00000836 ± 0.00000016 | -0.940 (3) | +0.940 (1) |
| 1.27 | 8 | -0.9 | 0.0302 ± 0.0052 | 0.0327 ± 0.0051 | 0.205 ± 0.033 | 0.0010530 ± 0.0000068 | -0.942 (3) | +0.942 (2) |
| 1.27 | 8 | -0.7 | 0.0125 ± 0.0032 | 0.0145 ± 0.0033 | 0.212 ± 0.033 | 0.013175 ± 0.000048 | -0.941 (4) | +0.939 (4) |
| 1.27 | 8 | -0.5 | 0.0592 ± 0.0036 | 0.0605 ± 0.0035 | 0.235 ± 0.032 | 0.06371 ± 0.00015 | -0.913 (4) | +0.912 (4) |

### Mode-weighted leaflet holonomy

[DERIVED] For each saved snapshot, Pμ(w) is the complex average of its full wrapping loops on layer w. The saved core twist changes it by exp(−iLμθ̄μ). The instrument checks the compensated core phase and forms φμ = arg[Σw pᵥ₀(w) Pμ(w)]. The free Weyl dispersion then gives |p_leaflet| = [Σμ sin²(φμ/Lμ)]¹ᐟ². We weight the raw and compensated loops with the corresponding normalized right singular profile before taking the argument. Per-snapshot tables also supply both cross-weightings. Pearson coefficients use independent snapshots at fixed mass. The same backgrounds recur at different masses. [Complex layer loops](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/layer_holonomy.csv) · [Individual phases, floors and gap ratios](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/leaflet_momenta.csv) · [Correlations and ratios by mass, coupling and width](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/holonomy_summary.csv)

[DERIVED] The core twist averages W > 1/2 and excludes w = ±H/2. The localized modes therefore sample a residual wrapping phase. At mᵢₙ = −1.5 and βᵢₙ = 1.27, the mode-weighted momentum floor rises from 0.023 to 0.031 to 0.044 across H/a = 4, 6, 8. The corresponding σ₀ means rise from 0.015 to 0.021 to 0.036. Across all 16 backgrounds, Pearson r at this mass is 0.909 after the core twist and 0.995 on raw links. The deep-mass gap chiefly measures leaflet holonomy. Intrinsic tunneling remains open until a leaflet-local twist or a boundary-twist scan is tested with at least four to six modes. The broader mode at −0.7 has compensated r = 0.078. The holonomy explanation at deep mass does not transfer to that branch.

| mᵢₙ | Snapshots | r comp | r raw | Mean σ₀/p_abs comp | Mean σ₀/p_abs raw |
| --- | --- | --- | --- | --- | --- |
| -1.8 | 16 | 0.915 | 0.994 | 0.769 | 0.773 |
| -1.5 | 16 | 0.909 | 0.995 | 0.748 | 0.790 |
| -1.3 | 16 | 0.920 | 0.995 | 0.765 | 0.804 |
| -1.1 | 16 | 0.957 | 0.996 | 0.790 | 0.821 |
| -0.9 | 16 | 0.362 | 0.998 | 1.688 | 0.840 |
| -0.7 | 16 | 0.078 | 0.989 | 6.444 | 0.888 |
| -0.5 | 16 | 0.499 | 0.937 | 32.576 | 1.028 |


| βᵢₙ | H/a | mᵢₙ | Comp floor | Comp σ₀ | Mean σ₀/p_abs comp | Mean σ₀/p_abs raw |
| --- | --- | --- | --- | --- | --- | --- |
| 1.27 | 4 | -1.5 | 0.0232 | 0.0146 | 0.6916 | 0.7772 |
| 1.27 | 6 | -1.5 | 0.0313 | 0.0213 | 0.6676 | 0.7809 |
| 1.27 | 8 | -1.5 | 0.0436 | 0.0363 | 0.8452 | 0.7777 |

[DERIVED] At −0.7 the finite-width exponential has fitted ξw/a ≈ 1.6. At deeper masses the core-compensated plateau tracks the local holonomy, which the smooth real-link mean field omits. The correlation leaves room for disorder corrections and finite-volume effects. Across all saved wall solves the largest relative left residual is 3.0e-06 and the largest randomized adjoint discrepancy is 2.8e-14.

## Matter-flavor lookup

[4+1D SUBSTRATE INPUT] The bare plaquette variation is 0, 0.30, 0.45, 0.60. The matching anchor is Λℓ₀=5, gθ=0.001, with ε and κ²=1+ε/4 as in M1b. β𝚌=0.747 is tested again at 0.7455 and 0.7478. The complete lookup also covers the other saved cutoff and loop-coupling values. Candidate B uses the fixed-length difference convention and the homogeneous large-N saddle. No finite-N Higgs boundary was measured.

[DERIVED] At fixed matter inputs each stiffness is βbare+βψ+Nβz,1. Write Δε=E+eN and Δκ²=K+kN. Homogeneous matching gives B₀=ε−E−eN and A₀=1−K+E/4+N(e/4−k). Both CAS programs independently solve the two matching equations and the stiffness boundary. Intersect the three strict affine inequalities for interior, exterior and A₀ with N>0. A lower endpoint is an infimum; an integer exactly on it is excluded. The program uses rational arithmetic on the stored decimal data and checks the original matched A₀ rows. A separate calculation interpolates the full responses and matched first harmonic, checks the available flavor grid for linearity and verifies the minimum integer at all 48 anchor settings. Numerical decisions inherit the original integration precision and transition uncertainty. No M1b integral or measurement was replayed. [All homogeneous feasible intervals and limits](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/flavor_all.csv) · [Optimized flavor thresholds and witnesses](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/flavor.json) · [Shifts and B₀ at all eight reference ε](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/matching_epsilon.csv) · [Maximum stiffness allowed by exterior and A₀](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/flavor_ceiling.csv)

|[DERIVED] candidate | u | βbare | strict lower endpoint | integer | integer at low / high β𝚌 | saved grid | nominal grid | Δε at integer | Δκ² at integer|
|---|---|---|---|---|---|---|---|---|---|
|A | 0.1 | 0 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|A | 0.1 | 0.3 | 303.5 | 304 | 303 / 305 | ∅ | ∅ | -50.5 | -11.8|
|A | 0.1 | 0.45 | 198.74 | 199 | 198 / 200 | 200 | 256 | -32.9 | -7.73|
|A | 0.1 | 0.6 | 93.984 | 94 | 93 / 95 | 100 | 100 | -15.4 | -3.62|
|A | 0.2 | 0 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|A | 0.2 | 0.3 | 302.59 | 303 | 302 / 304 | ∅ | ∅ | -50 | -11.7|
|A | 0.2 | 0.45 | 197.83 | 198 | 197 / 199 | 200 | 256 | -32.5 | -7.63|
|A | 0.2 | 0.6 | 93.074 | 94 | 93 / 94 | 100 | 100 | -15.2 | -3.56|
|B | 0.1 | 0 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.1 | 0.3 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.1 | 0.45 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.1 | 0.6 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.2 | 0 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.2 | 0.3 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.2 | 0.45 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|
|B | 0.2 | 0.6 | ∅ | ∅ | ∅ / ∅ | ∅ | ∅ | — | —|


[DERIVED] The saved N grid is 4, 16, 64, 100, 200, 512. The nominal grid listed in the task substitutes 256 for 200. Its column uses interpolation at 256. A missing discrete-grid solution can coexist with a feasible continuous interval and integer solution between grid points. At the reference κ² target, the first-harmonic condition is independent of ε, while B₀ varies with ε. The sealed inventory includes referenced sources and raw guard evidence. [Figure](../figures/model_m_stage1c.png) · [Manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json)


[DERIVED] At the matching anchor gθ = 10⁻³, Λℓ₀ = 5, Candidate B has no positive-A₀ interval. At gθ = 10⁻⁶ it is feasible at both cutoffs. The table reads the smallest admissible integer directly from the saved response rows at β𝚌 = 0.747. The values above N = 512 use the original affine extrapolation. At Λℓ₀ = 5, Candidate A retains the same integer minima at both loop couplings for the three nonzero bare couplings. At βbare = 0, weakening the loop coupling opens A’s interval at N = 514 or 513 for u = 0.1 or 0.2.

| βbare | Nmin at Λℓ₀=5, u=0.1 / 0.2 | Nmin at Λℓ₀=10, u=0.1 / 0.2 |
| --- | --- | --- |
| 0.00 | 1011 / 1009 | 1011 / 1009 |
| 0.30 | 598 / 597 | 598 / 597 |
| 0.45 | 392 / 390 | 392 / 390 |
| 0.60 | 186 / 184 | 186 / 184 |

[Saved integer witnesses by coupling and cutoff](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_revision/saved_flavor_intervals.csv)

## Figure and preservation

[DERIVED] A and B use the identical R > 3a fit on 8 × 16³ × 16. The plotted lines follow (x,0,0), (8,y,0), then (8,8,z). In A, the mean data-minus-G₃ residual is +2.12 × 10⁻⁴ (0.61 marginal standard errors), +2.36 × 10⁻⁴ on the plotted path and +2.09 × 10⁻⁴ off it. The median unshrunk inter-separation correlation is 0.950. The shared offset is inexpensive in the correlated fit. C uses R ≥ max(2a,H). E identifies the dominant-wall pairing in its primary sample. G gives each replica a separate axis with the same probability scale, and H shows only individually occupied faces. The small horizontal offsets in H distinguish replica points at the same mass.

The round1_archive directory holds byte copies of the original reports, figure, manifest and detached checksums. The revised inventory records their original paths, the immutable Round 1 review and the verification of the prior M1b inventory. The detached checksum file covers the publication guard’s terminal records. [Revised manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1c.json) · [Archived Round 1 inventory](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_data/round1_archive/model_m_stage1c.json)
