# Model M Stage M1e · Methods, verification and measurement tables

M1e measures the conditional one-loop response to a prescribed background metric. The four-sector matched total contains θ, z, ψ and a_M. The resting ρ has constant mass M₀ and zero wall excess. The resting bulk Goldstone φ has a kinetic step KΦ(v²+gW) and is omitted from this total. The microscopic origin of a dynamical metric, universal matter coupling and Newtonian (0PN) free fall of two draining mouths remain open in Model M.

Amended lock `7f3dd824cf36cba3e8c1cf8c69885ecbfd633967`, initial lock `41b13ebd8b7a2676e29139ba3e843d089f6ecd7d`, M1d checkpoint `08275e7d5766029cbaa22eae2a8fededbb4d8d20`. The first stop manifest has SHA-256 `af463d088fec7ebf295c77f71e0906cde3aded8720275465b969b00a583381de`. Its six payloads and completed M1e.1 guard records were preserved. The amended check uses separate native and Fourier operators. The Round 1 independent blind audit reproduced the numerical results and returned `REVISE` on the text and figure. The audited manifest SHA-256 was `eae4dcae23ad3dcd706d4e6870fdc10f539c672cc085d2568beb7007e8724f14`. The Round 2 independent blind audit of `5dbd866044887c2c84c323789e57fd11a79a68007f758955841655126f85ea4a` closed B1, B3, B4, B5 and N2 and returned `REVISE` on the B2 data-index wording. Round 3 blind review is pending.

## M1e.1 · Continuum response and contact terms

Rotate the 1–2 axes through π/4. The transverse metric becomes diag(exp(t), exp(−t)), has determinant one, and its symmetric inverse frame has eigenvalues exp(∓t/2). The two nonzero principal extrinsic curvatures of the flat x₃ slices are ±t′/2. With positive sphere curvature, R₅=R₄=−tr(K²)=−(t′)²/2. The contracted spin connection is proportional to (K₊+K₋)γ³ and vanishes for every t. Varying the two off-diagonal inverse-metric components gives S′(0)=−∫tT₁₂. Per unit parallel three-volume, Γ⁽²⁾=½∫dq₃/(2π) t(−q₃)Π(q₃)t(q₃). The Euclidean term −A∫√gR contributes Π=Aq₃², hence A=Π″(0)/2. A=c⁴/(16πG) and h=ℏc/(32π²). [Paper 6A](../../../research/papers/path_a_induced_gravity_stability/manuscript.tex)

For a Laplace block the signed trace of 1/6−E/R gives the curvature coefficient. It is 1/6−ξ for a real scalar and +1/3 for a four-component Dirac field. The trace of the one-form Ricci endomorphism is R. Removing two real ghost blocks gives −2/3 for Maxwell, and removing one gives −1/2 for Proca. Route 1 multiplies by F. With bⱼ=(−1)ʲ binomial(n,j), the PV moment F is Σbⱼ(m²+jΛ²)ln(m²+jΛ²) and F(0)/Λ² is ln4 or ln(64/27). For exp[−1/(sΛ²)] the Gaussian integral gives 2mΛK₁(2m/Λ), with F(0)=Λ².

Route 2 varies H on a fixed inner product. Write X for the Gaussian momentum average of H″ and B for the average of the momentum-transfer product of H′ vertices. With the common (4πs)⁻² and mass factors removed the integrand is η[X−s∫₀¹dα exp(−sα(1−α)q²)B]. The rotated scalar orbital vertices are p₋²−p₊² and p₋²+p₊². The squared Dirac operator also has a qγ³(−γ⁺p₊+γ⁻p₋)/2 vertex. The orthonormal one-form has a connection vertex q(p₊J₊₃−p₋J₋₃) and Ricci terms. The traced expansion through order q² is

| Block | X | B | η |
|---|---|---|---|
| Scalar | 1/s−ξq² | 1/s² | +1 |
| Dirac | 4/s | 4/s²+q²/s | −1 |
| One-form | 4/s+q² | 4/s²+2q²/s | +1 |
| FP scalar | 1/s | 1/s² | −2 |

The seagull cancels the bubble at q=0 before proper-time integration even for PV2. The fraction integral generates the orbital q² term. The two lines and seagull carry the same PV index. The Gaussian multiplier acts once on total s. Route 2 integrates its own kernel. The CSV gives both routes, their absolute difference, the working-precision spread and Π(0) for every required point.

The orthonormal-frame gauge variable has metric-independent norm. With δβ A=β⁻¹δ(βA), the normalized longitudinal mode dφ/√λ carries λ/ξgf. Rescaling this variable by √ξgf with the gauge-volume normalization reduces its quadratic form to λ for every ξgf>0. Co-regulate the normalized blocks, cancel one real ghost, and remove scalar zero modes. The remainder is ½Tr_T ln Δ̃₁−½Tr′ ln Δ₀. The physical Maxwell comparisons have m=0.

For the separated-point TT correlator C_TT(Q²)=∫dσρ₂/(Q²+σ), −½C′_TT(0)=½∫ρ₂/σ² is strictly positive for nonzero positive spectral measure with finite moment. The four-dimensional Laplacian in momentum space gives −∫x²〈ΘΘ〉c/96=−∫ρΘ/σ²/12. UV subtractions and contact polynomials enter the determinant response. Signed PV sums have no general reflection-positivity guarantee. The massless conformally improved trace vanishes at separated points by its field equation. Contact and anomaly terms have separate support.

Insert the specified scalar density [m²+(1−6ξ)σ/2]²√(1−4m²/σ)/(8π²) above threshold. Subtract the analytic powers of an upper σ cutoff. The coefficient of m²/σ in 8π²ρΘ/σ² is (1−36ξ²)/2. The separated logarithm has coefficient h(1−36ξ²)/6, the determinant logarithm h(1/6−ξ), and their difference hξ(6ξ−1). At ξ=0 both give h/6 and at ξ=1/6 both vanish. At ξ=3/16 the full and separated coefficients are −h/48 and −17h/384, a difference of 3h/128. The explicit curvature insertion accounts for −hξ. For Dirac, ρΘ=m²σ(1−4m²/σ)³ᐟ²/(8π²) gives the same +h/3 determinant logarithm under the same analytic UV subtraction.


Maximum absolute route discrepancy 1.0229479e-43 hΛ², maximum precision spread 8.4414687e-26 hΛ², maximum gauge-normalization residual 5.6843419e-14. The optional fixed-mass PV comparator was omitted. [All route residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuum_response.csv) · [Gauge sweep](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_normalization.csv)

## M1e.2 · Reflectionless continuum toy

Set M=M_out/Λ. The positive bound state sech(M_out w) has zero eigenvalue. The continuum density shift from the derivative of the transmission phase 2 atan(M_out/k) contributes −(2/π)∫₀∞du exp[−M_out²s(1+u²)]/(1+u²). Adding the bound state gives K_ex=erf(M_out√s). The spin-factored deficit is ∫dx w(x)erfc(M√x)/(I x²). This defined toy has a different spectrum from each Model M wall.

With u=M√x the integrand becomes 2M²w(u²/M²)erfc(u)/(Iu³). For PVn the leading coefficient is 2∫du u^(2n−3)erfc(u)/I. Exchanging the two Gaussian integrals gives Γ(n−½)/[(n−1)√π I], hence 1/(2I₂M²) or 3/(8I₃M⁴). Differentiating the Gaussian deficit in M gives −2 exp(−2M), with D(0)=1. For the sharp window, integration by parts gives erfc(M)−M²Γ(−½,M²)/√π = (1+2M²)erfc(M)−2M exp(−M²)/√π. Its leading tail is exp(−M²)/(√π M³). The quadrature evaluates erfc directly and factors out exp(−M²) for the sharp tail. The PV2, PV3 and sharp tail grids respectively reach and extend the specified M=20, 50 and 30 checks. The last column gives the isolated bound-state shift, 1−F(m_b²)/F(0), at m_b/Λ=10⁻⁴. Its integrand is w(x)[1−exp(−10⁻⁸x)]/(I x²). Giving the well and reference the same mass shift multiplies this integrand by erf(M√x) for the loss of the full normalized excess R_thin. Since the integrand is nonnegative and 0≤erf(M√x)≤1, the tabulated bound-state shift is an upper bound on that loss for every M.

| Regulator | M | Benchmark deficit | Isolated bound-state shift 1−F(m_b²)/F(0) |
| --- | --- | --- | --- |
| PV2 | 1000 | 3.60673489717e-07 | 1.35090599054e-07 |
| PV3 | 30 | 5.34942467367e-07 | 2.13660069754e-07 |
| G | 10 | 2.06115362244e-09 | 1.8266249513e-07 |
| sharp | 4 | 8.40123834578e-10 | 1.88434650841e-07 |

On the periodic mesh, sum translated sech images until exp(−K_max Lw M_out)<10⁻¹⁶. The specified first difference annihilates those positive samples bond by bond. Its Gram matrix has off-diagonals −1/hw² and diagonal (ψⱼ₋₁+ψⱼ₊₁)/(ψⱼ hw²). Reflection about the center gives even and odd tridiagonal blocks, with √2 boundary couplings for normalized even endpoints. Retain the analytic zero weight, including in the independently projected raw well, and use the exact periodic lattice Laplacian plus M_out² as reference. The CSV logs the actual floating-point light eigenvalue before restoration for both operators. At Lw M_out=64 and hw M_out=0.005, the largest **unextrapolated** error across both operators, four regulators and four masses was 6.9785282e-06. The coarser meshes also report Richardson estimates. [Final mesh](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_final_mesh.csv) · [Box and spacing refinement](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_boxes.csv)

## M1e.3 · Three wall families and their spectra

The imposed W-M1c family extends the pinned tangent window periodically at each circumference. With centered coordinate w, its argument is z=asinh(3)tan(πw/Lw)/tan(πH/(2Lw)) and W=[1+(sinh z/3)²]⁻¹. Its primary box is 24a. This preparation supplies profiles for z, ψ and the gauge field. It has no specified equilibrium θ Hessian. The W-M1c census therefore reports that imposed-wall subset explicitly.

For W-DSG-matched set ma=0.5, y=√[ε/(4+ε)]sinh[m√(1+ε/4)w], θ=2π+4 atan y and W=(1+y²)⁻¹. Sample the infinite-line kink on the periodic boxes. The wall is an exact infinite-line solution. The periodic samples provide a finite-volume regulator. The native θ block uses positive Q_fac built from image-periodized θ′. The raw Fourier control diagonalizes the spectral kinetic matrix with eigenvalues (2πk/Lw)² plus m²[cosθ+(ε/4)cos(θ/2)]. All three cutoffs share each physical eigenpair.

| H/a | ε | Native ω₀²a² | Fourier ω₀²a² | Native θ excess | Fourier θ excess |
| --- | --- | --- | --- | --- | --- |
| 4 | 2.406822211831577 | -1.5198161e-16 | 7.9231481e-15 | 0.12894053 | 0.14409057 |
| 5.5 | 1.013942052958411 | -7.9271462e-16 | -3.08875e-14 | 0.14954195 | 0.15790509 |
| 6 | 0.777552582864496 | -8.1897424e-16 | -3.0424708e-14 | 0.15531664 | 0.16244446 |
| 6.5 | 0.600103364688852 | -4.831052e-16 | 5.8076433e-16 | 0.1605905 | 0.16674603 |
| 8 | 0.282029203549194 | -1.1456915e-15 | 7.9430192e-14 | 0.17351744 | 0.17772733 |

The table uses Lw/a=96, N_Fourier=960, PV3, Λa=1 and ξ=0. The full grid uses 480 and 960 Fourier nodes, both large boxes and all cutoffs. Its worst raw ∣ω₀²∣/Λ² is 3.1772077e-13. The archived primary native three-point value -0.002564629658482962 is a local O((ma)²) truncation diagnostic. The analytical continuum translation is restored only when tracing the near-zero block. The numerical Fourier zero check always uses its unprojected eigenvalue. The native operator's first two levels give translation and odd radion. A_rest_ex subtracts the complete homogeneous trace from the remaining finite-box tower.

For W-DSG-wide the native ma=0.2 runs use the four specified bias and box pairs. Their largest raw Fourier ∣ω₀²∣/Λ² is 9.1503374e-07. The matched-box bound applies to the five matched widths. The wide rows retain their measured Fourier sensitivity and stay outside all census totals. [Wide native traces](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wide_scalar.csv) · [Fourier checks and trace shifts](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/translation_refined.csv)

The primary homogeneous θ operator uses the independently prescribed vacuum mass κ²=m²(1+ε/4) with the same periodic kinetic mesh as the slab. At finite spacing h the factorized sampled exponential tail instead tends to 4sinh²(κh/2)/h². This finite-spacing difference contributes an extensive reference shift. On the primary PV3 slice the θ excess is 0.15531664 using the physical homogeneous mass and 0.17304477 using the tail-matched lattice mass. The separate reference table quantifies that difference at every native circumference. [Exterior mass sensitivity](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/theta_exterior_sensitivity.csv)

For each real block diagonalize the specified normal operator. With squared masses λₙ, define A_tot/(hΛ²)=a₁ΣF(λₙ)/Λ² and subtract the exact homogeneous spectrum in the same box. The physically inferred A requires Paper 6A’s assumption that the localized excess supplies the Einstein term. In the local diagnostic a normalized discrete eigenvector contributes Σⱼ|vⱼₙ|²Wⱼ², with continuum ψ=v/√hw. Subtract the homogeneous diagonal with its uniform weight. Divide by W(0)² for the peak convention or hwΣW² for the unit-L² convention. The latter has an additional inverse-length unit. A general w-dependent metric insertion couples different KK modes. The diagonal-density diagnostic alone does not evaluate that determinant.

The z block is the periodic nearest-neighbor Laplacian plus 1−0.99W in native a units. Each candidate flavor supplies two real scalars. Multiplying the tabulated minimal θ and z coefficients by 1−6ξ gives either curvature sensitivity. The ψ and gauge coefficients keep their specified couplings.

| Block | A_tot | A_hom | A_ex | A_loc peak | A_loc unit |
| --- | --- | --- | --- | --- | --- |
| Qfac | 2.3184854 | 2.1631688 | 0.15531664 | 0.060286008 | 0.012965528 |
| Gaussian | 2.5807856 | 2.3886634 | 0.19212225 | 0.13215012 | 0.028421123 |
| F1 | 1.1186064 | 0.73002556 | 0.38858084 | 0.17772483 | 0.038222724 |
| G1 | -9.8809359 | -9.8959653 | 0.015029475 | -0.043430439 | -0.009340452 |
| G2 | -2.9654792 | -2.6391533 | -0.32632586 | -0.23834279 | -0.051259657 |
| G2-T2-add | 0.98368006 | 0.87971778 | 0.10396228 | 0.073883649 | 0.015889931 |

The table uses H/a=6, PV3, Λa=1, m_out a=1.87, β_in=1.27 and c_g=1. F1 diagonalizes the Fourier kinetic operator plus m²±m′, at Nw=240, 480, 960. Periodic reflection interchanges the chiral blocks of an even mass profile, and the derivative at the seam uses the symmetric value. Thus the equal weighted traces each carry 1/6. The continuum result quoted below uses 960 nodes. F2 forms D=m+r_w[1−(S₊+S₋)/2]−(S₊−S₋)/2, squares it and retains the full normal spectrum. The other chirality has identical trace. Fourier-transform the normal eigenvectors and sum their probabilities below the strict |k|=π/(2a) cut. Subtract the homogeneous band with the identical projector. The complementary high band closes the total. At r_w=0.5 the doubler mass m_in a+2r_w=−0.1. The 0.8, 1 and 1.2 rows give the other controls. F3 uses [diag(1+s a m)−S₊]/(s a) at fixed physical masses, cutoff, width and box. Its s=1 member is F2 at r_w=1. The arrow s→0 in the figure means the independently evaluated F1 limit.

| Regulator | m_out a | F1 | F2 | Sign crossover in s |
| --- | --- | --- | --- | --- |
| PV2 | 0.3 | -0.13323358 | 0.43340174 | [0.1,0.25] |
| PV2 | 1.87 | 0.72570341 | 1.101859 | none sampled |
| PV3 | 0.3 | -0.055245955 | 0.21471278 | [0.25,0.5] |
| PV3 | 1.87 | 0.38858084 | 0.54358147 | none sampled |
| G | 0.3 | -0.091003971 | 0.30859769 | [0.25,0.5] |
| G | 1.87 | 0.49881476 | 0.73774519 | none sampled |

For G1 set B=β⊥¹ᐟ²Dβ∥⁻¹ᐟ² with the adjacent-site midpoint β⊥. Each positive eigenvalue of BᵀB gives (a₁,a₀)=(−½,3). The G1 local diagnostic weights each positive Proca level with its site eigenvector density. A Hodge split would assign separate local weights to the site-vector and bond-scalar components. The constant Maxwell zero and periodic a_w∝1/β⊥ zero together give the same integrated pair. Their respective normalized densities are proportional to β∥ and 1/β⊥. Both zero-mode excesses vanish for f=1 since the exterior has the same harmonics. For G2 add c_g²(1.50)(1−W) to BᵀB and subtract a homogeneous tower of mass c_g√1.50. The primary c_g=1 bound mass is μ₀a=0.49046068. T1 omits a_w and T2 adds a unit-weight scalar with the same mass profile and independently subtracted exterior. G3 imposes a 4D photon on an empty exterior, with an optional massless scalar. The integrated coefficients are −2/3 or −1/2 times I_reg. The imposed midplane delta profile sets the G3 contribution to both A_loc_peak and A_loc_unit in all 55,080 G3 rows of matter_census_observables.csv (27,540 photon-only and 27,540 photon-plus-scalar). Integrated G3 coefficients and the corresponding Planck ratios are independent of this profile choice. [Harmonic profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_harmonics.csv) · [Census observables](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/matter_census_observables.csv)

| G1 fit power | A∞ | c | OLS intercept SE | Spread between powers |
| --- | --- | --- | --- | --- |
| 1 | 0.014926924 | 0.0089162583 | 2.8943196e-05 | 8.4703049e-05 |
| 2 | 0.015011627 | 0.17267653 | 1.1334794e-06 | 8.4703049e-05 |

These fits use Lw/a=24,48,64,128. The OLS residual error and change between powers describe extrapolation sensitivity. They are separate from statistical Monte Carlo errors. The census enumerates 220,320 configurations in the W-M1c primary box and 220,320 in the W-DSG-matched primary box, including zero-flavor degeneracies and the labeled Gaussian flavor-count sensitivities. Across both primary boxes there are 440,640 rows combined, 230,202 with S>0 and 68,800 with S>2π. The counts carry no prior over model choices. For S>0, G_ind=2πc³/(ℏΛ²S) with Λ an inverse length, and Λ/M_Pl=√(2π/S) in common energy units. The strict sub-Planckian crossing requires S>2π. Paper 6A’s homogeneous real-scalar reference at r_comp=0.05 first crosses at 28 and 44 real scalars for PV2 and PV3. Here N_z counts complex Gaussian flavors with a measured wall excess. [Paper 6A numerical crossings](../../../research/papers/path_a_induced_gravity_stability/numbers.tex)

| Regulator | N_z | S | Λ/M_Pl |
| --- | --- | --- | --- |
| PV2 | 1 | 1.2879038 | 2.2087584 |
| PV2 | 94 | 32.166159 | 0.44196749 |
| PV2 | 199 | 67.028706 | 0.3061678 |
| PV2 | 304 | 101.89125 | 0.24832559 |
| PV2 | 514 | 171.61635 | 0.19134213 |
| PV3 | 1 | 0.7510492 | 2.8923826 |
| PV3 | 94 | 18.618419 | 0.58092296 |
| PV3 | 199 | 38.791255 | 0.40246027 |
| PV3 | 304 | 58.964092 | 0.32643456 |
| PV3 | 514 | 99.309765 | 0.25153241 |
| G | 1 | 0.93712953 | 2.5893462 |
| G | 94 | 24.357734 | 0.50789214 |
| G | 199 | 50.800353 | 0.35168721 |
| G | 304 | 77.242971 | 0.28520718 |
| G | 514 | 130.12821 | 0.21973752 |

## M1e.4 · Constant and varying lattice shear

Use dimensionless momenta in the spacings sa in all five directions. Write kᵢ=sin pᵢ, cᵢ=cos pᵢ and b=Σ(1−cᵢ). On each normal scalar eigenstate the unsheared denominator is X=2b+λ. The 0,3,w forward gradients and mass term are unchanged along the path. The 1,2 forward-gradient squares carry cosh t and the product of the two symmetric gradients carries −2 sinh t. The extra ξR term uses R_lat=−(∇₃⁺t)²/2. In momentum space the vertices are v=−2k₁k₂ and v₂=2(2−c₁−c₂). The bubble connects X(p)⁻¹ to X(p+q₃)⁻¹. At q=0 the integrand per real field is [v₂/X−v²/X²]/2. Differentiating in q and integrating by parts in p₃ gives 4k₁²k₂²k₃²/X⁴−ξ/(2X) for the slope. Scalar force and energy carry a factor of two for one complex z. Native θ uses Q_fac.

For the full Wilson operator D=Y+iγ·k, the two chiral blocks of Y are adjoints, with A=diag(1+sa m+b)−S₊. Thus D†D decomposes into two copies each of A†A+k² and AA†+k². The curved 1,2 kinetic hops are γ¹[cosh(t/2)∇₁ˢʸᵐ−sinh(t/2)∇₂ˢʸᵐ]+γ²[cosh(t/2)∇₂ˢʸᵐ−sinh(t/2)∇₁ˢʸᵐ]. Directions 0 and 3 use the flat symmetric derivative. Spin transport along this pinned discretization is trivial. The curved Wilson term has b(t)=b+(cosh t−1)(2−c₁−c₂)−sinh(t)k₁k₂. The normal hop is exactly 1−P₊S₊−P₋S₋. With u=−k₁k₂, v⃗=(0,−k₂/2,−k₁/2,0), V=uI+iγ·v⃗ and V₂=(2−c₁−c₂)I+i(γ¹k₁+γ²k₂)/4, the full-spin normal vertices are

$$
U(p',p)=D(p')^† V+V^†D(p),\qquad J=D^†V_2+V_2^†D+2V^†V .
$$

At q≠0 the determinant kernel is −½ Re tr[G(p)J−G(p′)U G(p)U†], integrated over the Brillouin zone. The cosine has two momentum transfers p′=p±q and mean square ½. Thus the cosine-amplitude Hessian per volume is Π/2 for a generic nonzero q. The explicit finite-q table retains this normalization. The implementation tests the full 4Lw×4Lw spin-layer resolvents and both signs of the transfer. The integration evaluates their exact Clifford contraction. At p′=p the seagull is (2−c₁−c₂)L+(k₁²+k₂²)+2u² with L=∂_b(A†A). The transfer vertex splits into u(L+2+Δb), iγ·v⃗ Δb−iγ³u Δk₃ and γ³γ·v⃗ Δk₃. Chiral reflection gives the second spatial resolvent from the first.

For the exact q² coefficient define G=(A†A+k²)⁻¹, M=L+2, and G′=−k₃ G(L+2c₃)G. Expand the transferred resolvent and vertex before integration. The orbital part after periodic integration by parts is

$$
u^2\left[-\tfrac12\,\mathrm{tr}(G'MG'M)+c_3\mathrm{tr}(G^2M)+k_3^2\mathrm{tr}(G^2)\right].
$$

The spin-even part adds |v⃗|²c₃² tr(G²). The spin-odd part adds (|v⃗|²k₃²+u²c₃²)tr(G₊G₋). Multiply the sum by two for the signed full Dirac determinant. The displayed formula is the integrated q² coefficient A=Π″(0)/2. Zero shear, a direct finite momentum transfer, and this derivative use distinct vertices. The identical gauge links are unity throughout.

Rotating the spin basis gives the archived flat symbol with maximum entry discrepancy 1.7869504e-15. Direct and contracted vertices agree to 7.1054274e-15 in the saved momentum witnesses. A real finite-difference check of the unsubtracted integrand missed its absolute threshold of 3×10⁻⁷ at one point, with maximum discrepancy 3.957954e-07. Cauchy coefficient extraction using two contour radii gave maximum discrepancy 2.6017217e-11. Both measurements are retained. To integrate, permute the cyclic normal matrix to bandwidth two, solve all layer columns, and interpolate the subtracted trace invariants in b and Σkᵢ² on bounded Chebyshev panels. Independent probe errors per preparation are in the lattice files. The Duffy quadrature chooses the largest positive parallel coordinate r and scales the other three by r, with Jacobian 4r³. Reflection and permutation weights cover the entire 4D zone. A separate tensor Gauss quadrature uses the unsplit cube. Both use orders 16,24,32,48. Energy and Π(0) scale as (sa)⁻⁴ and A as (sa)⁻². A finite nonzero constant-shear response is allowed by the hypercubic regulator. [Full-spin witnesses](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_vertices.csv) · [Integrated nonzero-q result](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_finite_q.csv)

| s | Sector | ΔΠ(0) a⁴ | ΔA a² | Duffy 48−32 in ΔA |
| --- | --- | --- | --- | --- |
| 1 | theta | 0.065210514 | 0.0006415387 | 2.6219218e-13 |
| 1 | z | 0.22111189 | 0.0010052041 | 3.5884924e-15 |
| 1 | psi | -3.5920036 | 0.027611944 | -1.4972693e-11 |
| 0.5 | theta | 0.59829752 | 0.0017695983 | 5.2198673e-11 |
| 0.5 | z | 1.9696949 | 0.0039627727 | -6.1248489e-12 |
| 0.5 | psi | -62.64309 | 0.12140415 | -8.2990667e-09 |
| 0.25 | theta | 4.9479865 | 0.0041127343 | 5.0408777e-09 |
| 0.25 | z | 16.223257 | 0.011098634 | -1.2451241e-09 |
| 0.25 | psi | -1049.6869 | 0.58203411 | -3.3103074e-08 |

All 45/45 primary refinements passed 10⁻⁷+10⁻⁵|value|. The direct tensor grid at order 48 missed the fine matched θ slope by 2.5617108e-07 against a target of 1.4112734e-07. An independent integration uses proper time and scaled Bessel functions Bₙ=e⁻²ˢ Iₙ(2s). Three periodic integrations by parts give the minimal real-scalar slope as ∫ds ΔK_normal B₁³B₀/12. The independent result for this cell is 0.00411273433896 and its difference from the primary result is 4.7603245e-11. The scalar table also checks the seagull, vacuum logarithm and ξ coefficient. [All refinement errors](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_convergence.csv) · [Independent Bessel check](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_scalar_independent.csv)

| μ_IR a | θ slope | z slope | ψ slope |
| --- | --- | --- | --- |
| 0 | 0.0006415387 | 0.0010052041 | 0.027611944 |
| 0.001 | 0.00064153056 | 0.0010052027 | 0.02761192 |
| 0.01 | 0.00064100579 | 0.0010050663 | 0.027610119 |

The IR rows add (s μ_IR a)² to both normal resolvents at fixed vertices and give the limiting native slopes. A massless q⁴ln(q²) term leaves the q² coefficient finite. The regulator comparison uses identical W-DSG-matched geometry, s=0.25 and the three sectors θ+z+ψ with the same normal stencils. Local symmetry-breaking two-derivative terms on the hypercubic lattice admit independent counterterms. The bare lattice slope and the three covariant regulated slopes therefore do not define a universal numerical matching condition.

### UV vacuum energy and wall opening

Use ρ=−h a₀ V and dρ_B/dm²=+hF for one real boson. PV3 gives V=−½Σbⱼ(m²+jΛ²)²ln(m²+jΛ²), with V(0)/Λ⁴=(9/2)ln3−6ln2. Gaussian V=2m²Λ²K₂(2m/Λ) has V(0)/Λ⁴=1. The signed a₀ values are +1 for θ, +2 per z, −4 per Dirac, +2 for Maxwell and +3 per Proca. The extra canonical a_w scalar has +1. PV2 leaves the absolute vacuum volume moment divergent and is confined to curvature-response rows. On the five-dimensional lattice each real boson gives +½∫ln det X and the full Wilson spinor gives −½∫ln det(D†D), each with the exterior box subtracted.

The independent homogeneous scalar benchmark integrates [exp(−t)−exp(−0.01t)] [exp(−2t)I₀(2t)]⁵/t. For the Wilson benchmark integrate the fifth angle of ln(A−Bcos p₅) analytically and use four-dimensional Gauss quadrature on the remaining angles. These thermodynamic-limit checks have no wall. The table quotes energy contrast. The corresponding pressure contrast reverses sign.

| Field | Recomputed Δf a⁵/(ℏc) | Archive | Difference |
| --- | --- | --- | --- |
| complex scalar | -0.10673253695174043 | -0.10673253695174045 | 2.7755576e-17 |
| Wilson Dirac | 0.1541673855731851 | 0.1541673855732455 | -6.0396133e-14 |

For each sector take the signed width difference −[E(H_hi)−E(H_lo)]/(H_hi−H_lo). Sum the sector differences before taking the magnitude. On W-M1c the width scan holds the other inputs fixed. On W-DSG-matched the width and ε vary together. The normalized four-sector PV3 matched-family slope is 0.001209722 on the refined interval (H/a = 5.5 → 6.5, ε = 1.013942 → 0.600103). Its denominator uses the central 2ε₆V₀. A fixed-ε mechanical opening force would require a width scan at constant ε. Set Kθma⁴=1, giving V₀a⁵=ma. The `ratio` column in `vacuum_force.csv` stores R_force, the magnitude of the normalized width slope. R_area uses 2εV₀H_eff with H_eff=hwΣW. C=|ΣEᵢ|/Σ|Eᵢ| for energy, with the same definition on signed slope components. The following smooth rows use z+ψ+G1 on the imposed wall and add θ on the matched wall. Lattice rows use z+ψ and add θ on the matched wall. Full tables also give the smooth gauge-free mask, all gauge model toggles and continuum/native/fine Wilson options for ψ.

| Family | ε for normalization | Regulator | Normalized slope ΔH=2a | Normalized slope ΔH=0.5a | R_area at 6a | Fine slope C |
| --- | --- | --- | --- | --- | --- | --- |
| W-M1c | 1e-06 | PV3 | 2903.9799 | 2942.1026 | 5301.8904 | 0.46601049 |
| W-M1c | 1e-06 | G | 3984.0693 | 4048.9531 | 7162.0547 | 0.44797717 |
| W-M1c | 1e-06 | lattice | 4736193.9 | 4731415.6 | 4902390.6 | 0.9035753 |
| W-M1c | 0.001 | PV3 | 2.9039799 | 2.9421026 | 5.3018904 | 0.46601049 |
| W-M1c | 0.001 | G | 3.9840693 | 4.0489531 | 7.1620547 | 0.44797717 |
| W-M1c | 0.001 | lattice | 4736.1939 | 4731.4156 | 4902.3906 | 0.9035753 |
| W-M1c | 0.5 | PV3 | 0.0058079598 | 0.0058842053 | 0.010603781 | 0.46601049 |
| W-M1c | 0.5 | G | 0.0079681385 | 0.0080979063 | 0.014324109 | 0.44797717 |
| W-M1c | 0.5 | lattice | 9.4723878 | 9.4628312 | 9.8047812 | 0.9035753 |
| W-DSG-matched | 0.77755 | PV3 | 0.0012082443 | 0.001209722 | 0.0025162778 | 0.37614769 |
| W-DSG-matched | 0.77755 | G | 0.0016549451 | 0.0016645302 | 0.0033924938 | 0.36292855 |
| W-DSG-matched | 0.77755 | lattice | 2.4575001 | 2.4473641 | 2.4600655 | 0.89602907 |

## M1e.5 · Exploratory archived quenched stress

Verify each archived zero-flux configuration against the M1c manifest before reading its 24×8⁴×5 complex links. For μ<ν, form the positively oriented elementary loop. The four oriented leaves of a clover are that plaquette based at x, x−μ, x−ν and x−μ−ν. In U(1) each leaf has the same oriented product under cyclic rebasing. Their mean imaginary part is the pinned mean sine. Set Fνμ=−Fμν. Weight Σρ≠μνw FμρFνρ by β∥ and the FμwFνw product by the centered mean of the upper and lower midpoint normal β. Include the analytic W=1/2 faces in the slab. Sum T over layers in each mask before the unnormalized four-dimensional FFT, using V₄=8⁴.

At positive momenta use |T̃|²/V₄ for each replica. At q=0 recompute the channel means across replicas, subtract, and divide the sum of squares by (n−1)V₄. Average the estimator over all 12 shear/perpendicular-axis channels and separately the three spatial channels. For each deletion recompute the entire estimator on three replicas with its own zero-mode means and denominator. The primary error is √[(n−1)/n Σ(C_(−r)−C̄_delete)²]. SNR=|C|/SE. Replica sample SE is also reported for positive momenta. Rows include masks, channel/replica coverage and all deletion values.

| H/a | β_in | Mask | qa | C, 12 channels | Jackknife SE | SNR |
| --- | --- | --- | --- | --- | --- | --- |
| 6 | 1.27 | slab | 0 | 0.19653648 | 0.032872095 | 5.9788244 |
| 6 | 1.27 | slab | 0.78539816 | 0.17233503 | 0.01478058 | 11.659558 |
| 6 | 1.27 | slab | 1.5707963 | 0.1491252 | 0.019233779 | 7.7532969 |
| 6 | 1.27 | exterior | 0 | 0.24524198 | 0.032904344 | 7.4531794 |
| 6 | 1.27 | exterior | 0.78539816 | 0.23714032 | 0.031812983 | 7.4541994 |
| 6 | 1.27 | exterior | 1.5707963 | 0.22732961 | 0.043568593 | 5.2177403 |

There are 48 descriptive cells for 16 archived configurations. The number with zero jackknife SE is 0. The largest difference of jackknife and ordinary sample SE at q≠0 is 5.5511151e-17. **N14.** With q_min=π/4 in native units, four replicas, an unrenormalized bare lattice EMT lacking the Caracciolo normalization, quenched fermions and missing metric contact terms, this correlator cannot extract a q²→0 slope or inform the sign of A₁. The two nonzero momenta and error bars are descriptive. [Channel and replica Fourier amplitudes](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_fft.csv) · [Connected and positive-momentum summaries](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_TT.csv)

## Data and implementation index

CSV tables preserve full numeric precision. In the sector files A columns are in hΛ² units. A_loc_unit also carries inverse length. E_ex_a4 is signed energy per area in ℏc/a⁴. A blank Planck ratio denotes S≤0. Some census entries coincide when a chosen flavor count is zero. Grid counts describe parameter combinations. Match census_row in the observables table to the one-based data row of the flavor census to recover the corresponding integrated and local coefficients.

| Payload | Contents |
| --- | --- |
| [continuation_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuation_sympy.json) | Exact symbolic residuals |
| [continuation_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuation_wolfram.json) | Exact symbolic residuals |
| [continuum_response.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/continuum_response.csv) | Independent regulated continuum routes and precision spread |
| [energy_scan_W-DSG-matched.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/energy_scan_W-DSG-matched.csv) | Five-dimensional lattice vacuum contrast along the width scan |
| [energy_scan_W-M1c.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/energy_scan_W-M1c.csv) | Five-dimensional lattice vacuum contrast along the width scan |
| [fermion_scaling.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/fermion_scaling.csv) | F3 distances from F1 and sign-crossover brackets |
| [gauge_extrapolation.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_extrapolation.csv) | Four-box G1 fits and uncertainties |
| [gauge_harmonics.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_harmonics.csv) | Separate gauge zero modes and imposed G3 benchmark |
| [gauge_normalization.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/gauge_normalization.csv) | Longitudinal normalization and gauge-parameter residual |
| [homogeneous_benchmarks.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/homogeneous_benchmarks.csv) | M1b thermodynamic-limit benchmark reproduction |
| [lattice_W-DSG-matched_H6_s0.25_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-DSG-matched_H6_s0.25_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-DSG-matched_H6_s0.5_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-DSG-matched_H6_s0.5_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-DSG-matched_H6_s1_IR0.001.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-DSG-matched_H6_s1_IR0.001.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-DSG-matched_H6_s1_IR0.01.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-DSG-matched_H6_s1_IR0.01.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-DSG-matched_H6_s1_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-DSG-matched_H6_s1_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-M1c_H6_s0.25_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-M1c_H6_s0.25_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-M1c_H6_s0.5_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-M1c_H6_s0.5_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_W-M1c_H6_s1_IR0.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_W-M1c_H6_s1_IR0.csv) | Lattice energy and shear per sector, spacing, IR mass and quadrature order |
| [lattice_convergence.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_convergence.csv) | Orders 32 to 48 and independent tensor comparison |
| [lattice_scalar_independent.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/lattice_scalar_independent.csv) | Bessel integration of each scalar response |
| [matched_three_sector.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/matched_three_sector.csv) | Smooth and hypercubic coefficients with identical fine normal spacing |
| [matter_census.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/matter_census.csv) | All minimal and large-flavor Planck ratios |
| [matter_census_observables.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/matter_census_observables.csv) | Total, homogeneous, excess and both normalized local responses for every census row |
| [quenched_TT.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_TT.csv) | Exploratory connected estimates, jackknife, sample SE, coverage and SNR |
| [quenched_fft.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_fft.csv) | Exploratory per-replica bare clover FFT amplitudes |
| [quenched_inputs.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/quenched_inputs.json) | Verified archived snapshot and ensemble input hashes |
| [response_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/response_sympy.json) | Exact symbolic residuals |
| [response_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/response_wolfram.json) | Exact symbolic residuals |
| [sector_W-DSG-matched_128.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-DSG-matched_128.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-DSG-matched_24.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-DSG-matched_24.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-DSG-matched_48.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-DSG-matched_48.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-DSG-matched_64.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-DSG-matched_64.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-DSG-matched_96.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-DSG-matched_96.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-M1c_128.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-M1c_128.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-M1c_24.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-M1c_24.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-M1c_48.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-M1c_48.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_W-M1c_64.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_W-M1c_64.csv) | Normal spectra traced at three cutoffs and regulators, with total, exterior, excess, local weights and signed vacuum energy |
| [sector_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_sympy.json) | Exact symbolic residuals |
| [sector_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/sector_wolfram.json) | Exact symbolic residuals |
| [summary.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/summary.json) | Verified headline measurements and coverage |
| [theta_exterior_sensitivity.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/theta_exterior_sensitivity.csv) | Physical homogeneous mass and matched lattice tail reference |
| [thin_boxes.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_boxes.csv) | Factorized and projected toy spectra at three boxes and three spacings |
| [thin_continuum.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_continuum.csv) | Toy deficits and tails |
| [thin_final_mesh.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_final_mesh.csv) | Final unextrapolated toy comparison |
| [thin_shift.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/thin_shift.csv) | Isolated bound-state loss and upper bound on the full common-shift excess loss |
| [translation_check.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/translation_check.csv) | Preserved native three-point and positive factorized eigenvalues |
| [translation_refined.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/translation_refined.csv) | Fourier versus native θ eigenvalues and excesses |
| [vacuum_area.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/vacuum_area.csv) | Signed energies per area, cancellation and tuning ratios |
| [vacuum_force.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/vacuum_force.csv) | Signed width differences at two resolutions, including the DSG matched-family slopes, cancellation and tuning ratios |
| [vertex_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/vertex_sympy.json) | Exact symbolic residuals |
| [vertex_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/vertex_wolfram.json) | Exact symbolic residuals |
| [wall_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wall_sympy.json) | Exact symbolic residuals |
| [wide_scalar.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wide_scalar.csv) | Standalone wide-wall θ sector |
| [wilson_finite_q.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_finite_q.csv) | Integrated Wilson determinant with nonzero momentum transfer |
| [wilson_normal_levels.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_normal_levels.csv) | Native squared masses and low/high Fourier probabilities |
| [wilson_slope_cauchy.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_slope_cauchy.csv) | Independent complex-contour q² extraction |
| [wilson_slope_checks.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_slope_checks.csv) | Pointwise momentum-transfer curvature and periodic total-derivative verification |
| [wilson_vertices.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1e_data/wilson_vertices.csv) | Direct full-spin resolvent and pinned flat-symbol tests |

The scientific scripts, input hashes, archived payload hashes and file inventory are indexed in the [stage manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1e.json). The archived zero-mode stop report generator remains available for provenance. One continuation Wolfram attempt left the F3 derivative limit unevaluated for an unspecified function. The retained successful check extracts the first Taylor coefficient on smooth test functions. Both attempts emitted zero kernel messages. One census worker initially lacked a pool slot and one comparison entry point initially failed to import. Both calculations subsequently completed under the guard. The final findings and figure read the saved tables. Guard and process records reside under the stage scratch directory.
