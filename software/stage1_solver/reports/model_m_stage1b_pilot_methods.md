# Model M · Stage M1b methods and measurements

## M1b.1 preparation and clarified pressure convention

**[4+1D SUBSTRATE INPUT]** A uniform isotropic Euclidean lattice of spacing a = 1/Λ carries the same fields everywhere. The gauge links have normalized Haar measure and zero bare plaquette coupling. Candidate A has a Cartesian site measure and the specified mass interpolation. Candidate B has a θ-independent constrained sphere measure and the midpoint difference action. Free-response measurements expand about unit links. Dimensionless wave numbers lie in the five-dimensional Brillouin zone. Brackets below mean its normalized average. Physical homogeneous energy densities multiply the dimensionless free energy per cell by ℏcΛ⁵.

**[DERIVED]** The free-energy density f and isotropic thermodynamic pressure P are related by P = −f in this homogeneous vacuum comparison. Replacing an exterior slice by an interior slice changes the free energy per brane volume by (fᵢₙ−fₒᵤₜ)dH. The force in the direction of increasing H is minus this derivative. A positive **compressive load** therefore corresponds to a positive excess free energy and a negative interior-minus-exterior pressure. This same sign follows from the width-force observable specified for M1b.2.

With B(p) = Σ(1−cos pⱼ), sⱼ = sin pⱼ, and b = m+B, the flat-link Wilson symbol is D = b + iγ·s. Its four-spinor determinant is K² with K = b² + Σsⱼ². Thus fψ(m) = −2ℏcΛ⁵⟨ln K⟩. The Wilson term gives the 32 corner masses m+2rᵂn with multiplicities 1, 5, 10, 10, 5, 1 for n = 0,…,5. For mᵢₙ = −u and mₒᵤₜ = +u,

$$
K_{\rm out}-K_{\rm in}=4u B(p),\qquad
\frac{P_{\rm in}-P_{\rm out}}{\hbar c\Lambda^5}
=2\left\langle\log\frac{K_{\rm in}}{K_{\rm out}}\right\rangle <0.
$$

Every nonzero p in the zone gives the same sign. A positive offset m₀ gives 4u(B+m₀). The requested offset control did not prescribe a magnitude. We chose m₀ = 0.05 with u = 0.1, retaining the sign change between phases. The determinant phase reference cannot change this real homogeneous contrast. [Wilson pressure table](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/wilson_pressure.csv)

| Wilson mass amplitude | Pressure contrast | Last-grid absolute spread | βψ interior | βψ exterior |
|---:|---:|---:|---:|---:|
| 0.1 | −0.15416738557 | 2.8 × 10⁻¹² | 0.01243 | 0.00874 |
| 0.2 | −0.30832989011 | 2.0 × 10⁻¹⁴ | 0.0137292 | 0.0070477 |
| 0.4 | −0.61663460637 | equal at stored precision | 0.01648268 | 0.00486910 |
| 0.1 with m₀ = 0.05 | −0.152981003 | 6.4 × 10⁻¹¹ | 0.0118 | 0.007825 |

## Measure, response to width, dimensions and metric convention

**[DERIVED]** For S sites the partition function acquires Cˢ under a θ-independent change of site measure. The wall and reference share exactly S, including at noninteger widths and registrations. The derivative of their log ratio with respect to ln C vanishes. On one B bond, expanding the squared difference and using |z|² = N gives Sdiff−Shop = Nt. There are five positive bonds per homogeneous site. The inside-minus-outside difference is 5N(tᵢₙ−tₒᵤₜ) in cell units. At an interface it is the sum of the actual midpoint bond offsets.

For a smooth externally specified family of plaquette weights, differentiation at fixed Haar measure gives ∂H ln Z = −⟨Σₚ β′ₚ(H)(1−Re Uₚ)⟩. A finite lattice and a smooth β have a continuous equilibrium action insertion because the integration domain is compact and Z is positive. The finite-volume ensemble and start-history measurements are given below.

The serial Wolfram and SymPy derivations each emit twelve SI balances with component exponents for M, L, T and Q. They cover the cell action, wall bond, gradient energy density, free energy density conversion, surface energy, wall curvature, Wilson hop energy, mass insertion, SI link phase, magnetic flux, 5D gauge stiffness and normal pressure. Both engines also construct the corner list, bond contrast, graph variation, current vertices, Clifford trace and ghost-subtracted curvature ratio. Independent numerical programs perform the Brillouin-zone and wall tests. [SymPy operands](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/sympy.json) · [Wolfram operands](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/wolfram.json)

**[DERIVED, conditional metric coupling]** For the minimally covariant Laplace operator on a one-form, the Ricci endomorphism traces to R. In units of a real scalar determinant, the raw one-form coefficient is dR/6−R. Gauge fixing contributes a complex scalar ghost with weight −2, leaving (d−8)R/6. Relative to R/6, the ratio at d = 5 is −3. A coupling ξR changes the scalar coefficient to (1/6−ξ)R. The flat lattice leaves both ξ and the choice between a common five-dimensional and an external four-dimensional metric open. This bookkeeping provides no measured Einstein coefficient.

## Homogeneous one-loop polarization

**[DERIVED]** Take an external momentum q along axis i and the gauge potential along j ≠ i. Use β = lim Πⱼⱼ(q)/[2sin(q/2)]². This is the long-wavelength stiffness in the Wilson plaquette normalization. A matter determinant also generates extended loops. A plaquette-only truncation is a separate hybrid model.

For one complex Gaussian scalar put G = [h+2Σ(1−cos p)]⁻¹ with h the lattice mass squared. Expanding the link to second order gives the contact 2cos pⱼ and the current 2sin pⱼ. The polarization is ⟨2cos pⱼ G−4sin²pⱼ G(p)G(p+q)⟩. At q = 0 the integrand is a periodic total derivative. Integration by parts in pᵢ gives

$$
\beta_s=8\langle \sin^2p_i\sin^2p_j G^4\rangle
=\frac13\int_0^\infty t e^{-(10+h)t}I_0(2t)^3 I_1(2t)^2\,dt .
$$

This follows by integrating each angle separately in the Schwinger representation for G⁴. Two integration tolerances were used, 3 × 10⁻¹⁰ and 3 × 10⁻¹². For scalar mass 0.1 the Bessel result is 0.001431875 per component. The independent tensor midpoint rule gives 0.001431885 at 56 nodes per reflected angle. [Scalar integral refinements](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/scalar_bessel.csv)

For the Wilson spinor let G = D⁻¹, Vⱼ = sin pⱼ + iγⱼ cos pⱼ and Tⱼ = cos pⱼ − iγⱼ sin pⱼ. The minus sign of the fermion determinant gives

$$
\Pi_{jj}(q)=\langle {\rm tr}[G(p)V_jG(p+q)V_j-G(p)T_j]\rangle,\qquad
\beta_\psi=-\tfrac12\langle {\rm tr}[(\partial_iG)V_j(\partial_iG)V_j]\rangle .
$$

The contact again cancels the homogeneous current bubble after integration. The primary computation uses the charge-current trace at q = 0 differentiated to second order, with midpoint grids of 12, 24, 40 and 56 nodes per reflected angle. Permutation weights account for repeated indices and the orientation average covers the twenty ordered transverse pairs. The reported quadrature spreads compare 40 and 56. [Wilson quadrature operands](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/wilson_bz.csv)

**Independent response check.** At finite q an independent program computes the bubble and contact separately. Holding four angles fixed, K is A−B cos p₅ for rᵂ = 1. Combining the two denominators with a Feynman parameter leaves fifth-angle integrals of cosⁿp₅/(A−B cos p₅)², n = 0,1,2. The basic Bessel Laplace transform ∫exp(−At)I₀(Bt)dt = (A²−B²)⁻¹ᐟ² and its derivatives give those integrals. The other four angles use 16 or 32 nodes and the Feynman parameter uses 4 or 8 Gauss points. We subtract the finite-grid zero-momentum residual before dividing by lattice momentum squared and extrapolate q = 0.04 and 0.02 quadratically. The Ward residual itself is reported separately.

| Wilson mass | Zero-momentum residual, fine grid | Extrapolated β minus primary β | Independent coarse/fine β spread |
|---:|---:|---:|---:|
| −0.2 | 6.7 × 10⁻¹¹ | −9.6 × 10⁻⁹ | 6.8 × 10⁻⁶ |
| −0.1 | 2.9 × 10⁻⁸ | −3.2 × 10⁻⁶ | 8.3 × 10⁻⁵ |
| +0.1 | 4.5 × 10⁻⁸ | −3.1 × 10⁻⁶ | 5.0 × 10⁻⁵ |
| +0.2 | 6.0 × 10⁻¹⁰ | −2.8 × 10⁻⁸ | 6.3 × 10⁻⁶ |

The q = 0.08 rows are retained as additional momentum controls. [Finite-momentum measurements](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/wilson_response.csv)

The Wilson heat kernel itself admits a full five-angle separation by introducing a real Gaussian Fourier variable v for the squared mass term. Its angular average is

$$
\langle e^{-tK}\rangle=(4\pi t)^{-1/2}\int_{-\infty}^{\infty}dv\,
e^{-v^2/(4t)+iv(5+m)}\left[\langle e^{-t\sin^2p-iv\cos p}\rangle_{p}\right]^5.
$$

The one-angle factor is exp(−t/2) times Σₙ Iₙ(t/2)(−1)ⁿJ₂ₙ(v), summed over all integers. The numerical test compares truncations |n| < 12 and < 18 with 8- and 12-node direct five-angle grids at t = 0.125, 0.5 and 1 for both primary mass signs. The largest fine-grid discrepancy is 1.2 × 10⁻¹⁶ or less. The largest direct-grid refinement shift is 5.1 × 10⁻¹¹ or less. This checks the separated heat kernel. The finite-q calculation above checks the actual polarization including its insertions. [Five-angle results](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/five_angle_heat.json)

## Candidate comparison and two homogeneous matching conditions

**[DERIVED, scope of the screen]** A at z = 0 has the Gaussian Hessian for every supplied quartic coupling. Its one-loop stiffness is Nβₛ, and fz/N = ⟨ln(h+L)⟩ with L = 2Σ(1−cos p). Higher-loop scalar and compact gauge fluctuations remain open. For B the translationally invariant disordered **flat-link large-N saddle** introduces h through t/2 = ⟨1/(L+h)⟩. Its threshold t𝚌,∞ = 2⟨L⁻¹⟩ is 0.23126162497 with a two-quadrature spread of 5.0 × 10⁻¹³. The gap parameter for the 0.95 threshold fraction is h ≈ 0.34936 in this saddle. Fractions 0.5, 0.8 and 0.95 thus leave nominal hopping margins of 50%, 20% and 5%. An actual finite-N ordering threshold of the zero-bare-plaquette CP system cannot be extracted from that integral. The rows for N = 4 and 16 identify the requested confinement controls, with no measured confinement label. [Flat-link CP saddle and gaps](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/cp_flat_saddle.csv)

The B free energy per component at this saddle, up to a common site constant, is ln(t/2)+⟨ln(L+h)⟩−th/2. Its stationary derivative with respect to t is 1/t−h/2, with limit 5 at zero hopping. The hopping convention subtracts 5t per component. The gauge Hessian at fixed θ is identical in both conventions.

Let A₀, B₀ multiply the two DSG harmonics 1−cos θ and 1−cos(θ/2), in units of the fixed reference V₀. Thus A₀ = V₀,bare/V₀ and B₀ = A₀ εbare. Let F(θ) be the dimensionless matter free energy per Euclidean lattice site, and let J = gθ(Λℓ₀)⁵. At fixed Kθ define the renormalized pressure parameter by half the homogeneous energy contrast, and κ² by the exterior curvature in reference units. In these conventions the two independent loop shifts are

$$
\delta\epsilon=\frac{J}{2}[F(2\pi)-F(0)],\qquad
\delta\kappa^2=J F''(0),\qquad
B_0=\epsilon_{\rm ren}-\delta\epsilon,\quad
A_0=\kappa^2_{\rm ren}-\delta\kappa^2-B_0/4.
$$

For A the scalar curvature insertion is N(hᵢₙ−hₒᵤₜ)⟨Gₒᵤₜ⟩/8. For B it is N(tᵢₙ−tₒᵤₜ)(∂fB/∂t)/8 where fB is per component. The Wilson curvature is −(u/4)∂fψ/∂m at the exterior mass in lattice units. All three use W″(0) = 1/8 or the corresponding mass derivative. These matching equations concern the scalar potential. Momentum-dependent renormalization of Kθ and the inhomogeneous determinants require a separate saddle calculation.

The table covers 6,480 rows over the supplied grids and four Wilson preparations. To assign explicit tachyon flags we reused the eight M1 reference ε values and chose κ²target = 1+ε/4. The supplied pilot did not specify numeric renormalized targets. The matching table labels all 51,840 resulting rows, including the repeated A quartic values. Untuned curvature is nonpositive in 27,465 A rows and zero B rows within their respective approximations. Matching requires A₀ ≤ 0 in 26,160 A rows and 5,976 B rows. Such rows cannot represent a positive first-harmonic amplitude at the matched point. The largest absolute reinsertion residual was 3.8 × 10⁻¹⁰ or less in reference units, including the largest cancellations. These are grid counts, without statistical interpretation. [Homogeneous screen](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/homogeneous_screen.csv) · [Matched conditions, compressed CSV](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/matched_conditions.csv.gz) · [Flag counts](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/matching_summary.json)

**Illustrative comparison.** Both rows below use N = 100, Λℓ₀ = 5, gθ = 10⁻³, u = 0.1 and zero offset. A uses (Mᵢₙ,Mₒᵤₜ,λ) = (0.1,2,0). B uses (tᵢₙ,tₒᵤₜ)/t𝚌,∞ = (0.8,0.01) in the difference convention. The Wilson contributions common to both are 0.01243 and 0.00874.

| Homogeneous quantity | A, Gaussian | B, flat-link saddle |
|---|---:|---:|
| Scalar β inside | 0.14319 | 0.02368 |
| Scalar β outside | 0.008695 | about 4 × 10⁻¹⁰ |
| δε | −57.235 | +136.051 |
| δκ² | −11.742 | +35.701 |
| Shift of bare first harmonic | −2.567 | −1.688 |
| Shift of bare half harmonic | +57.235 | −136.051 |

For the *prescribed hybrid profile* β(w) = βₒᵤₜ + (βᵢₙ−βₒᵤₜ)W(w), define Hᵂ = aΣⱼ Wⱼ. Its integrated excess divided by twice the exterior stiffness gives r𝚌/Hᵂ = (βᵢₙ−βₒᵤₜ)/(2βₒᵤₜ). The conditional ranges are approximately 0.26–76 for A and 0.22–39 for B. They use this integrated width convention. Every screened exterior has a positive Wilson stiffness, including at tₒᵤₜ = 0. A finite perturbative crossover gives no asymptotic four-dimensional photon in an infinite perturbative exterior. A confining exterior is a different physical test requiring compact ensembles. The candidate mapping below uses the independently measured compact transition. [Numerical comparison and refinements](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/screen_summary.json)

## Wall saddle and the complex-pole test

**[4+1D SUBSTRATE INPUT]** The tree-level θ test uses the standard nearest-neighbor quadratic difference, the DSG site potential and a site-centered wall. It compares Λℓ₀ = 5 and 10. A symmetric half-domain fixes θ(0) = 2π and the far vacuum θ(R) = 4π. The half-domain sizes are 32 and 44 in units of ℓ₀. A tridiagonal Newton solve enforces the discrete Euler equation. Face widths in the data use θᵦ = π/2 and linear interpolation purely as a readout.

**[DERIVED]** In the continuum DSG comparison the first integral gives y′² = κ²y²+ε/4 with y = −cot(θ/4), κ² = 1+ε/4, and the centered solution is y = √[ε/(4+ε)]sinh(κw/ℓ₀). Its gradient has simple poles at y = ±i. Since √[ε/(4+ε)] < 1, the nearest imaginary distance is πℓ₀/(2κ). The angle itself has logarithmic branch points there.

The uniform lattice supplies values at real lattice sites. Infinitely many functions agreeing on those sites have different complex singularities. Moreover its decaying linear tail at curvature κ² is characterized by q+q⁻¹−2 = (κa/ℓ₀)², giving inverse length 2 asinh(κa/(2ℓ₀))/a. At ε = 0.5, the exact continuum sample gives maximum discrete Euler residuals 0.01346 and 0.00339 for the two cutoff ratios. The converged tree wall gives residuals below 10⁻¹³ at this ε. Substitution of the continuum profile therefore does not certify the stated exact pole for a quantum lattice saddle. No nonlocal quantum wall saddle was established. [Tree wall data](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/tree_walls.csv)

## M1b.1 archive and continuation

M1b.1 stopped when its original literal gate Pᵢₙ−Pₒᵤₜ > 0 failed. Its disposition was “partial; signed Wilson pressure gate failed”. After that result had been sealed under SHA-256 `43c3838cc50e22489739c18233fa8a3bc5ed2cc9a98ffcbdfd850de71425c3ef`, the orchestrator clarified that the intended criterion was the positive compressive free-energy load Δf = fᵢₙ−fₒᵤₜ = Pₒᵤₜ−Pᵢₙ > 0. Both primary masses meet the clarified criterion. M1B_LOCK_HEAD stayed at `b41113d943c1201bbb0d64b2040c28c22e3c0d88`. The clarification followed the measurement. All eight original receipts and their inputs and outputs are preserved. [Original stop report](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/m1b1_archive/model_m_stage1b_pilot.md) · [Original manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_m1b1.json)

## M1b.2 gauge ensemble

**[4+1D SUBSTRATE INPUT — hybrid pilot]** Every link is a compact U(1) Haar variable on a periodic 5D graph. The simulated action is Σₚ βₚ(1−Re Uₚ). It approximates the parity-even response of integrated-out matter by a local plaquette stiffness. Extended Wilson loops and the complex Wilson Chern–Simons determinant phase are omitted. Fermions are probes on these gauge fields. The same action and link orientations are used for homogeneous and inhomogeneous runs.

A link update draws either an independent Haar trial or a symmetric angular increment, with Metropolis acceptance min(1, exp(Δ Re(U* staple))). It follows the accepted link by an action-preserving reflection in the local staple. Forward and backward plaquettes carry their own couplings. Each sweep visits all links once. In the restrained runs the Metropolis exponent includes the exact change in the quadratic restraint. The reflection preserves the global plaquette there too.

**[DERIVED — homogeneous transition]** The periodic 4⁵, 6⁵ and 8⁵ tori each have one hot-start increasing-β and one cold-start decreasing-β history. Each visits 15 couplings from 0.55 to 1.00. Each coupling has 100 discarded sweeps and 96 measurements two sweeps apart. The susceptibility is 10L⁵ var(P) for the average plaquette P. The error on the susceptibility uses a delete-one-block jackknife. Mean errors take the larger of the initial-positive-pair autocorrelation estimate and a nonoverlapping block estimate. The saved τ values are in measurement intervals. Short branches, split-half drift and history dependence limit the precision obtainable by pooling draws. [Homogeneous measurements and errors](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/homogeneous.csv) · [Heating and cooling jumps](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/transition.json)

The short scan resolves distinct directional jumps. To estimate coexistence, a separate run adds 10L⁵ k(P−t)²/2, k = 6, with restraint center t. For free energy per plaquette g(t), the derivative is k(t−⟨P⟩). Trapezoidal integration gives its two minima and the intervening barrier. Changing β by δ translates the restraint center and tilts g by −δt, up to a constant. The tilt which equalizes the two depths estimates a finite-volume, Gaussian-smoothed, **equal-height** coupling. It differs in general from an equal-weight estimate. The first paths used 23 windows, 48 discarded and 80 sampled sweeps per window. The independent refinement used 45 windows, 192 discarded and 320 sampled sweeps per window. Both cover all three volumes in both directions. Conditional errors propagate window mean errors. Halving the integration mesh and comparing both histories and the larger two volumes tests additional systematics. The quoted envelope spans those four refined estimates with twice their conditional errors and their mesh spreads. This envelope is an empirical resolution range. [Initial windows](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/restrained_windows.csv) · [Refined windows](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/long_windows.csv) · [Refined estimates](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/coexistence_refined.json)

The candidate query reads the original 6,480 response rows and their 51,840 matched preparations. It tests the strict inequalities at the central value and both ends of the resolution range and then checks A₀ > 0 at the matched point. Reported minima are exact lookups on the six saved flavor counts at the specified threshold. They inherit the uncertainty in β𝚌, the one-loop or flat-link large-N approximation, and the original Higgs-phase qualifications. [Candidate mapping and example rows](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/candidate_refined.json)

**[4+1D SUBSTRATE INPUT — slab preparation]** The scan's directional envelope [0.70, 0.82] set βₒᵤₜ = 0.45 and βᵢₙ = 1.27, safely in the two homogeneous regimes. The latter exceeds the saved matter-induced interior couplings. The hybrid experiment tests this stronger prescribed contrast. For reproducibility the prescribed wall has ε = 0.5, hence A = √[ε/(4+ε)] = 1/3. A smooth periodic embedding and dilation set W = 1/2 at signed displacement ±H/2. In lattice units,

$$
z=\operatorname{arsinh}(1/A)\frac{\tan[\pi(w+\eta)/L_w]}{\tan[\pi H/(2L_w)]},
\quad W=(1+A^2\sinh^2 z)^{-1},\quad
\partial_H W=2W(1-W)\,z\coth z\,\frac{\pi}{L_w\sin(\pi H/L_w)} .
$$

This corresponds to θ = 2π + 4 arctan(A sinh z) modulo 4π and cos(θ/2) = 1−2W. The periodic edge has a smooth exterior limit. Parallel plaquettes sample the site layer, and plaquettes spanning w sample half a layer forward. Each Lᵥ value denotes the **full periodic transverse extent**, with the slab and exterior together inside it. The geometry scan uses all 18 combinations of L∥ = 6, 8, 10, Lᵥ = 16, 24 and H/a = 4, 6, 8. Both homogeneous control regimes are sampled at every volume. The central fermion backgrounds and the width-registration histories include both starts. The other size rows use the single starts recorded in the chain inventory. Direct histories discard 80 sweeps and record 64 measurements two sweeps apart. [Chain parameters and seeds](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/slab-chains.json)

**[DERIVED — static and field-strength observables]** Parallel and transverse plaquette means average over six and four orientations, respectively. The transverse correlators use sin of the oriented plaquette angle. They pair F₀ᵢ or Fᵢᵥ with itself at a displacement along j ≠ i, with charge-conjugation-symmetric ensemble mean zero. A projected layer has V(R) = −ln⟨P(x)P*(x+R)⟩/L∥ for a temporal Polyakov line P. This is the static-source free energy at that time extent, including its additive self energy. W(R,2) is separately retained as a short-time proxy. For separated temporal lines the single-link conditional mean is (staple/|staple|) I₁(|staple|)/I₀(|staple|). Both lines can be integrated for R ≥ 2. At R = 1 the estimator symmetrizes the two one-sided integrations. It reports V only where the correlation exceeds twice its autocorrelation-aware standard error. Core and exterior readouts average three neighboring layers before taking the logarithm. The homogeneous controls also have full-volume readouts. [Every layer's plaquettes](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/layer_plaquettes.csv) · [Probe and field-strength correlators](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/layer_probes.csv)

A second static estimator fixes spatial and w links on every second time slice. At fixed boundary links the two-slice interiors are conditionally independent. For each anchor and separation it multiplies the conditional two-line correlators across those interiors, then averages over space and the outer chain. Each of the 30 size/width/control histories discards 100 initial sweeps and takes 48 outer samples. Three unrestricted sweeps precede each sample, followed by 16 conditional sweeps with alternating boundary origins between samples. The action and β profile are the same as in the direct estimator. Fits use a constant plus −A/R or a constant plus σR, requiring at least three resolved separations. The weighted residual uses a blocked correlation matrix with 10% diagonal shrinkage and autocorrelation-aware marginal errors. Fits including R = 1 and fits beginning at R = 2 are both retained. With only 3–5 nonzero separations, finite-volume periodic images, an additive constant and short-distance effects can affect model preference. [Multilevel potentials](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/multilevel_potentials.csv) · [Multilevel fit comparisons](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/multilevel_fits.csv) · [Direct fits](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/potential_fits.csv)

**[DERIVED — width force]** On 6⁴ × 16, independent direct histories sample H/a = 5.5, 6.0, 6.5 at all six η and both starts. The per-configuration force is −Σₚ β′ₚ(1−Re Uₚ). The tables give both the extensive force and its value divided by L∥⁴. Reweighting nearby widths uses the exact action difference evaluated from layer plaquettes. A ratio-estimator influence series supplies its autocorrelation error and the paired error of opposite-side differences. The grid includes 5.999 and 6.001. Curves discard weights with Kish effective sample size below 20 or autocorrelation-corrected effective sample size below four. The direct H = 6 start comparison uses independent histories. A continuous finite-box equilibrium insertion is consistent with a first-order bulk transition. Metastability can nevertheless produce history-dependent estimates, and the η scan tests residual periodic registry dependence. [All width forces and overlap checks](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/pinning_forces.csv) · [Paired integer-crossing tests](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/integer_crossings.csv)

## M1b.3 quenched squared Wilson operator

**[4+1D SUBSTRATE INPUT]** The probe uses the uniform nearest-neighbor Wilson operator, periodic spinor boundaries in all directions and τ-independent imposed mass m₁(1−2W) at zero offset. It solves H = D†D. The four gamma matrices parallel to the slab have off-diagonal blocks (σ₁,σ₂,σ₃,iI); γᵥ = diag(1,1,−1,−1). Forward spinors parallel transport with U* and backward spinors with U, consistent with the stated link convention. No mass subtraction or tuning is applied to the wall. Homogeneous constant-mass calibration is a separate observable.

**[DERIVED]** Complex Hermitian Krylov iteration uses a compiled matrix-free Wilson stencil. Its two lowest Ritz values are retained for each wall solve. The lowest right vector v gives σ = ‖Dv‖ and the normalized left vector u = Dv/σ. The residual ‖D†u−σv‖ and an independently probed inner-product adjoint identity are saved. Free controls diagonalize the complete w operator in every inequivalent brane momentum sector. Their profiles average over the numerically degenerate lowest subspace. Site weights of each vector sum to unity. Leaflet polarization is the local expectation of γᵥ divided by the probability in the three layers centered on w/a = −3 or +3. Chirality sign depends on the stated orientation. A two-leaflet survival claim requires both localization and a light singular mode. A finite-torus singular gap alone cannot be identified with a continuum pole mass.

The interacting wall tests use the exact saved 6⁴ × 16 configurations, H/a = 6 and η = 0. Each of the slab, homogeneous confined and homogeneous Coulomb preparations has two independent start histories with two saved configurations per history. All four are solved at each of the three m₁ values. Separate tables below identify each saved configuration and its core winding. The original averages over the two starts remain in the archive. Their between-history spreads mix different gauge backgrounds and cannot serve as sampling errors for a single sector. The 4⁵ and 6⁵ constant-mass controls use the same two homogeneous couplings, both starts and two configurations per start after 176 and 240 sweeps. The scan identifies finite-volume minima and checks whether a gap closes in the primary interval. A coarse minimum, a minimum at the scanned endpoint, and a thermodynamic critical mass are distinct. [Free spectra and profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/flat.json) · [Interacting layer profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/quenched_profiles.csv) · [Chirality and gaps](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/quenched_metrics.csv) · [Constant-mass scans](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/mass_scan.csv)

## Measured transition, plaquettes and fermion gap

**[DERIVED]** All three unrestrained volumes show cooling jumps in [0.70, 0.72] and heating jumps in [0.78, 0.82]. At β = 0.74 on 8⁵, the cold-start branch has P = 0.6240 ± 0.0005 with τ = 5.1 samples and χ = 0.91 ± 0.23. The hot-start branch has P = 0.3898 ± 0.0004 with τ = 2.5 samples and χ = 0.79 ± 0.13. These susceptibility estimates describe single branches. A two-phase mixture would have an additional between-phase variance.

| Periodic volume | Refined equal-height β, decreasing restraint target | Increasing target | Conditional standard errors, decreasing / increasing |
|---|---:|---:|---:|
| 4⁵ | 0.7434 | 0.7437 | 0.00045 / 0.00050 |
| 6⁵ | 0.7461 | 0.7459 | 0.00017 / 0.00020 |
| 8⁵ | 0.74646 | 0.74742 | 0.00009 / 0.00008 |

The mean of the two 8⁵ estimates is approximately **0.747**. The larger-volume history and mesh envelope is **0.7455–0.7478**, rounded to four decimal places. The two 8⁵ estimates differ by 0.00096, about eight quadrature-combined conditional standard errors. The reported range includes that directional spread and the mesh and volume checks. At the central β, A has 144 matched rows with strict phase inequalities and positive A₀, all at N = 512 and the distortion setting u = 0.4. An example has βᵢₙ = 0.74960, βₒᵤₜ = 0.20903 and A₀ = 0.99870. The same scanned N crosses throughout the measured envelope when this control is included. The primary Wilson rows alone do not cross at the central estimate. B reaches at most βᵢₙ = 0.38860 with positive A₀. The A screen assumes a positive scalar mass and no condensate at the Gaussian saddle. B uses the subcritical flat-link large-N inputs. The pure gauge ensembles have no dynamical scalar order parameter with which to certify finite-N Higgs safety.

At L∥ = 10, Lᵥ = 24, H/a = 6, the core parallel and transverse plaquettes are 0.8244 ± 0.0002 and 0.8226 ± 0.0002. The opposite exterior layer gives 0.2221 ± 0.0003 and 0.2214 ± 0.0004. Across the integer width on 6⁴ × 16, the minimum Kish effective sample size for |H/a−6| ≤ 0.01 is 53 of 64. At H/a = 6 the normalized hot/cold forces are −3.353 ± 0.004 / −3.341 ± 0.006 at η = 0, and −3.193 ± 0.009 / −3.184 ± 0.008 at η = 0.5. For η = 0.5 minus η = 0, the cold/hot force-density shifts on the direct anchors are approximately −0.272/−0.283 at H/a = 5.5, +0.157/+0.160 at 6, and +0.235/+0.235 at 6.5. The registration dependence is larger away from the integer crossing. The scans across H/a = 6 show a continuous force within each sampled branch. The exceptionally fine targets on either side use common-ensemble reweighting, so their agreement by itself cannot exclude an unsampled phase. [Force overlap and cross-start summaries](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/slab_summary.json)

The fourfold-degenerate flat lowest singular values are 0.02155, 0.02946 and 0.01750 at u = 0.1, 0.2 and 0.4. The corresponding confined-control gaps are approximately 1.901, 1.820 and 1.651. For the slab and homogeneous Coulomb control, the revision reports each measured background separately below. Archived pooled spectral summaries document the original analysis and its preparation dependence. [Flat controls](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/flat.json) · [Original spectral summaries](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/fermion_summary.json)

## Evidence inventory

Raw homogeneous series store (β, mean plaquette) pairs as native little-endian float64. Direct slab series have dimensions (sample, w, 2+4⌊L∥/2⌋). Columns begin with parallel and transverse plaquettes, followed at each distance by the Polyakov correlation, the transverse F₀ᵢ and Fᵢᵥ correlators, and the T = 2 rectangle. The per-chain layout file records both β weights and both width derivatives at each layer. The multilevel series have dimensions (outer sample, w, ⌊L∥/2⌋). Configuration files store real and imaginary link components as float64, in (w,z,y,x,t,direction) order. The two saved configurations in each fermion history are explicitly referenced from its eigenmode records. [Raw chains and tables](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation)

All computations, statistical analyses and figures ran under the M1b pool. Compiled campaigns used the guard's all-CPU mode with a shared 4 GiB cap. The first multilevel compiler invocation selected an output name already occupied by its guard log directory. It exited before sampling. The corrected invocation used a distinct executable path. Both receipts and the initial source bytes are retained. No M1b.1 job or gauge measurement was replayed. [New guard receipts](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/receipts) · [Full manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot.json)

## Static-source and additive-mass refinements

The first hot and cold core preparations gave inconsistent long-distance model preferences. At 10⁴ × 24 and H/a = 6 the initial *cold* direct estimate at R/a = 5 was 0.1533 ± 0.0003. The independent *hot* multilevel estimate was 0.367 ± 0.008. Estimator and start were confounded in that comparison. The follow-up uses the same direct estimator in paired hot and cold histories at (L∥, Lᵥ) = (6,16), (8,24), (10,24), discards 1,600 sweeps, then measures 160 times at four-sweep intervals. Fits use the same distance cuts and covariance prescription. The initial disagreement and the longer-run spreads are part of the uncertainty assessment. The additional solves at u = 0.1, 0.2, 0.4 use the exact two saved configurations per long 6⁴ × 16 history.

The initial Haar-link and multilevel exterior correlators are retained, including negative noise estimates. To resolve the suppressed source signals, an additional estimator uses an exact change of variables in the **same** 5D compact plaquette measure. Expanding exp(β cos φ) = Σₙ Iₙ(β) exp(inφ) and integrating each Haar link imposes the integer two-surface boundary constraint. For a source sheet S ending on the Polyakov pair, the weight is ∏ₚ Iₙₚ₊ₛₚ(βₚ) with ∂n = 0. Advancing the surface by one plaquette gives the partition-function ratio ⟨Iₖ₊₁(βₚ)/Iₖ(βₚ)⟩ in the current source ensemble, with k = nₚ + Sₚ. The reverse ensemble gives the reciprocal ratio. Neither observable assumes a string tension. Cube-boundary proposals preserve the constraint and global sheet proposals connect all ten periodic winding-plane sectors. Every proposal uses the exact ratio of character weights.

Separate expanding and shrinking paths scan every area up to L∥⌊L∥/2⌋ at fixed exterior layer w = Lᵥ/2, and in a homogeneous confined control. At integer R the source wraps the periodic time direction, and −ln(Zₛ/Z₀)/L∥ gives the same static-source energy measured by the Haar Polyakov lines. Paths begin with 64 sweeps, discard 8 sweeps at each elementary surface change and take 48 samples per change. Equal-sample Bennett ratios combine the two paths. The tables retain one-direction estimates to check overlap. The sum of individual step standard errors allows perfect positive covariance between steps. Model comparisons in column-increment space use the larger of this uncertainty and half the forward–reverse spread. Their weighted residuals are diagnostics without calibrated chi-square probabilities. [Source-chain inputs](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/surface_chains.json) · [Elementary free energies](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/surface_increments.csv) · [Exterior static potentials](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/exterior_string.csv)

For an independent implementation check, a random site gauge transformation on a saved configuration changed the action per L∥⁴ by less than 8 × 10⁻¹⁶ and gave a Wilson gauge-covariance residual below 1.3 × 10⁻¹⁵. The free squared-symbol plane-wave residual was below 2.5 × 10⁻¹⁵. Centered differences of the action with width steps 0.01, 0.001 and 0.0001 approach the analytic insertion; at the smallest step their absolute difference per L∥⁴ was 1.1 × 10⁻¹⁰. Among the 18 direct hot–cold comparisons at the pinning anchors, the largest difference was 2.34 combined standard errors. No multiplicity correction was applied. The fine integer-crossing force-density changes between 5.999 and 6.001 were between −0.00053 and +0.0018 across histories and registrations. [Independent checks and comparisons](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/final_diagnostics.json)

Linear interpolation in N of the **existing** one-loop interior/exterior stiffnesses and bare-amplitude matching rows gives a central threshold of 511 for A with the distortion control. This is an algebraic integer interpolation. The first flavor count actually present in the saved scan is 512. [Integer thresholds by sign and Wilson preparation](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/integer_thresholds.json)

In the homogeneous scan, σₘᵢₙ[D(m)] is 1-Lipschitz because changing m adds a scalar multiple of the identity. Subtracting half the mass spacing from the smallest measured two-standard-error lower edge over the three primary points (−0.2,0,+0.2) gives empirical lower envelopes on 6⁵ of 1.67 in the confined control and 0.18 in the Coulomb control. Both primary mass sign intervals therefore miss a resolved gap closing in these samples. The “two-standard-error” scale in that original scan is a descriptive spread between start histories. The margins inherit volume, preparation and solver dependence and carry no sector-conditioned confidence level. The refined scan adds distinct points on the same configurations, fitting a local quadratic to σ² only when the first Coulomb-branch minimum is interior to the mass grid. The confined branch is also followed to a common m = −2.6 on both sizes. A finite-box minimum with positive gap supplies a pseudocritical location, with no unique thermodynamic δm inferred from it. [Combined mass scan](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/mass_scan_combined.csv) · [Mass refinement](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/mass_refinement.json)

## Final static-source and fermion measurements

**[DERIVED — finite-volume static energies]** The table gives aV at the largest separation, after the 1,600-sweep discard. The fit columns give the correlated weighted residual for a constant minus A/R, followed by the residual for a constant plus σR. Both models have two fit parameters. The first fit distance is one on L∥ = 6 and two on L∥ = 8, 10. The values on the largest slab agree between starts, while even the smaller model residuals exceed the available degrees of freedom. The central response flattens sharply relative to the exterior. The fit quality and the available separation R ≤ H prevent a 3+1D Coulomb-law identification.

| L∥⁴ × Lᵥ | R/a | Cold core aV | Hot core aV | Cold residuals | Hot residuals | Degrees of freedom |
|---|---:|---:|---:|---:|---:|---:|
| 6⁴ × 16 | 3 | 0.1486 ± 0.0003 | 0.3325 ± 0.0006 | 314 / 2,105 | 8,387 / 6,332 | 1 |
| 8⁴ × 24 | 4 | 0.1518 ± 0.0003 | 0.1520 ± 0.0003 | 87 / 382 | 70 / 305 | 1 |
| 10⁴ × 24 | 5 | 0.15337 ± 0.00019 | 0.15349 ± 0.00021 | 286 / 1,925 | 286 / 1,684 | 2 |

The apparent preference for a linear fit in the hot 6⁴ × 16 row is a trapped-flux artifact. The integer-flux test below accounts for the change at every measured R. No such winding assignment is made here for larger geometries without stored links.

The exact character expansion gives the following average change of aV per lattice spacing between R/a = 1 and L∥/2. The first uncertainty bounds the propagated within-path sampling error. The last two columns give the absolute difference between forward-only and reverse-only slope estimates, a separate directional systematic. The exterior agrees with the homogeneous confined control. On 10⁴ × 24 the exterior column increments give weighted residuals of about 1.1 for a string and 15,000 for an inverse-distance potential with three residual degrees of freedom. These diagnostics include the direction spread in their comparison scale.

| L∥⁴ × Lᵥ | Homogeneous a²σ | Slab exterior a²σ | Direction spread, homogeneous | Direction spread, exterior |
|---|---:|---:|---:|---:|
| 6⁴ × 16 | 1.512 ± 0.007 | 1.50 ± 0.02 | 0.044 | 0.010 |
| 8⁴ × 24 | 1.509 ± 0.008 | 1.508 ± 0.007 | 0.008 | 0.009 |
| 10⁴ × 24 | 1.503 ± 0.012 | 1.497 ± 0.018 | 0.014 | 0.020 |

At w = 0 on the short cold 10⁴ × 24 slab, the transverse F₀ᵢ and Fᵢᵥ correlators fall from 0.0294 ± 0.0006 and 0.0281 ± 0.0007 at R/a = 1 to 0.0045 ± 0.0006 and 0.0030 ± 0.0006 at R/a = 2. Both are within two sampling errors of zero at R/a = 5. The finite-volume correlators therefore supply no separate long-distance photon determination. [Matched core histories and exterior slopes](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/static_refinement.json) · [Static model comparisons](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/static_verdict.json) · [Periodic-kernel controls on initial ensembles](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/continuation/periodic_kernel_fits.csv)

**[DERIVED — finite-box mass calibration]** The 108 extra constant-mass points bring the total to 284. On the homogeneous Coulomb control the lowest sampled history-average gap on the first branch is 0.88 at m = −0.85 on 4⁵ and 0.46 at m = −0.40 on 6⁵. Interpolated minima lie near −0.86 and −0.41. The confined control at m = −2.6 has gaps 0.0091 ± 0.0001 and 0.00317 ± 0.00008, respectively. These volume-dependent minima are far from a resolved gap closing at the primary bare masses. The largest singular residual in all calibration points is below 4.2 × 10⁻⁶.

The mass-refinement driver saved all 108 additional solves, then exited when its summary looked for a confined-only mass on the Coulomb grid. A separate summary invocation read the existing checkpoints. The manifest retains the failed invocation, its original source bytes and the successful summary. The final figure was visually inspected after adjusting the legend placement. All eight M1b.1 measurements, scripts and guard records retain their original hashes. The earlier publication files remain available in their archived form.

## Round 1 revision · integer flux and sector-conditioned observables

**[4+1D SUBSTRATE INPUT]** The parallel directions are t, x, y, z, each periodic with L = 6. The static core comprises w/a = −1, 0, +1. The diagnostic reads both saved snapshots of each short and long slab start and both starts of the homogeneous Coulomb control. It reads the corresponding stored core-correlator series and the previously solved singular-vector records. It performs no link update, determinant calculation or eigensolve. [Diagnostic source](../tools/model_m_stage1b_pilot_flux.py)

**[DERIVED — exact plane flux]** For each oriented pair μ < ν the plaquette is Uμ(x) Uν(x+μ) Uμ(x+ν)* Uν(x)*. Write the periodic curl of the principal link angles as Arg Uₚ + 2πkₚ. Its sum on a complete μν torus telescopes, so the integer winding is nμν = −Σₚ kₚ. An independent sum of the principal plaquette angles divided by 2π agrees with the branch-integer result to within 3 × 10⁻¹⁵ on all **41,472 planes** (12 snapshots × 16 layers × 6 orientations × 36 spectator-coordinate pairs). The full table retains each integer and its spectator coordinates. [All plane fluxes, Polyakov phases and potential differences](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/revision_r1/flux.json)

| 6⁴ × 16 preparation | Persistent core winding (units of 2π) | Scope and exceptions |
|---|---|---|
| Short cold slab, 31 and 63 | Zero in all six orientations | Every core plane in both snapshots gives zero. |
| Short hot slab, 31 and 63 | +1 in (t,y) | All 108 core planes of this orientation per snapshot carry +1. All other core windings vanish. |
| Long cold slab, 79 and 159 | Zero in all six orientations | At 79, one of the 36 (t,x) planes at w/a = −1 has −1. Snapshot 159 has zero on every core plane. |
| Long hot slab, 79 and 159 | −1 in (t,z) | All 108 core planes of this orientation per snapshot carry −1. At 159 one additional (t,y) plane at w/a = +1 has +1. |
| Homogeneous Coulomb control | Cold and hot lack uniform core winding | The hot (t,y) flux is partial. Across the whole transverse box 176 of 576 planes carry +1 at 31 and 142 at 63. In the three core layers there is a single +1 (t,x) plane at 63. Sparse defects also occur outside the cold core. |

**[DERIVED — static shift]** A uniform winding nₜᵢ gives a temporal Polyakov pair separated by R along i the phase 2πnₜᵢR/L. With equal weight for the three spatial directions, taking the real part multiplies the common zero-sector correlator by the mean of their three cosines. Each hot slab has just one persistent unit of temporal winding, so the predicted hot-minus-cold static shift is −ln[(2+cos(2πR/6))/3]/6. It has no adjustable parameter. The sector assignment comes solely from the saved links. The two potentials come from the independent stored time series in those same histories. Their within-history autocorrelation errors combine in quadrature for the difference.

| R/a | Short hot minus cold | Long hot minus cold | Predicted shift |
|---:|---:|---:|---:|
| 1 | 0.0291 ± 0.0008 | 0.0306 ± 0.0006 | 0.03039 |
| 2 | 0.1158 ± 0.0007 | 0.1161 ± 0.0005 | 0.11552 |
| 3 | 0.1832 ± 0.0012 | 0.1839 ± 0.0007 | 0.18310 |

The residuals at all three distances lie within 1.6 conditional standard errors in both histories. The direction-averaged hot 6⁴ × 16 static-fit preference thus measures the trapped sector. The 8⁴ and 10⁴ long-history core potentials still flatten, and the available distances and fit residuals leave the 3+1D force law open.

**[DERIVED — torus holonomy]** For each direction the diagnostic multiplies all six parallel links around a straight wrapping line, then records the argument and magnitude of its complex mean. The phase is gauge invariant modulo 2π. A low magnitude makes a winding-direction mean a poor estimate of a constant twist. A separate analytic control retains only directions having zero flux on every core plane involving that direction. For uniform flat links with a twist φμ, periodic momenta become pμ = (2πjμ−φμ)/L. The sine part of the squared Wilson symbol contributes Σμ sin²pμ, even for a w-dependent mass. Indeed, Clifford anticommutation cancels its cross terms with the w derivative, and the parallel Wilson term Σμ(1−cos pμ) shifts the mass in the positive operator Dᵥ†Dᵥ. Taking the minimum sine contribution over all periodic momenta gives a lower bound on the flat, constant-holonomy reference singular gap. Omitting directions with flux makes that reference bound conservative. It isolates the kinematic effect without assuming a constant connection on an interacting configuration.

On long cold snapshot 159 the four measured core phases (t,x,y,z) are (1.004, 0.752, 0.486, 0.081) radians, with loop magnitudes 0.63–0.67. They give a holonomy-only kinetic floor of **0.224**, already above the untwisted flat-wall σ = 0.02946 at u = 0.2. The corresponding retained-direction floors on long cold 79 and long hot 79/159 are **0.175** and **0.428/0.337**. The larger long hot singular values are measured in the trapped sector. These comparisons identify finite-torus and flux effects without uniquely decomposing the interacting gap into mass, holonomy and field-strength contributions.

**[DERIVED — mass interpretation]** On the calibrating 6⁵ volumes, the strong- and weak-coupling scans put the exterior near a tiny gap at m ≈ −2.6 and the core minimum near m ≈ −0.4. They are finite-box proxies for the two critical bare masses. No spatially resolved thermodynamic critical mass was measured. Relative to these estimates, mᵢₙ = −u lies at or above the core threshold for every tested u = 0.1, 0.2, 0.4, while mₒᵤₜ = +u lies above the exterior threshold. The bare profile therefore produces no resolved renormalized sign reversal. The measured torus holonomy can independently lift the singular gap. The long hot flux sector lifts the observed gap further. **M1b.3 is non-diagnostic of interacting chiral two-leaflet survival.** Local polarization and a concentration of probability in the core describe these untuned configurations.

### Saved fermion measurements by sector

Each cell below contains the two individual snapshots in time order (31/63 for short and Coulomb, 79/159 for long). The small sample in each history supports reporting observed values without assigning a within-sector standard error. The Coulomb control has its own hot partial-flux background. The right- and left-vector probabilities on all 16 layers and both vectors’ conditional chiralities are available for every mass and snapshot. [Per-configuration chiralities, gaps and leaflet probabilities](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/revision_r1/sector_modes.csv) · [Complete layer profiles](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/revision_r1/sector_modes.json)

| Preparation | σ at u = 0.1 | σ at u = 0.2 | σ at u = 0.4 |
|---|---|---|---|
| short cold | 0.428 / 0.418 | 0.369 / 0.357 | 0.273 / 0.256 |
| short hot | 0.443 / 0.478 | 0.374 / 0.413 | 0.245 / 0.294 |
| long cold | 0.458 / 0.430 | 0.400 / 0.370 | 0.302 / 0.270 |
| long hot | 0.622 / 0.756 | 0.566 / 0.702 | 0.467 / 0.608 |
| Coulomb cold | 0.352 / 0.358 | 0.317 / 0.326 | 0.241 / 0.250 |
| Coulomb hot | 0.705 / 0.613 | 0.674 / 0.581 | 0.608 / 0.516 |

At u = 0.2 the following right-vector measurements separate the nominal leaflet layers (−3,+3) from the three-layer neighborhoods used for conditional chirality. Snapshot pairs have the same ordering as above.

| Preparation | χ left | χ right | P(w = 0) | P(w/a = −3) | P(w/a = +3) |
|---|---|---|---|---|---|
| short cold | -0.709 / -0.647 | 0.568 / 0.708 | 0.229 / 0.225 | 0.063 / 0.052 | 0.041 / 0.056 |
| short hot | -0.704 / -0.813 | 0.628 / 0.360 | 0.222 / 0.216 | 0.058 / 0.078 | 0.047 / 0.030 |
| long cold | -0.807 / -0.748 | 0.396 / 0.632 | 0.217 / 0.216 | 0.091 / 0.066 | 0.025 / 0.048 |
| long hot | -0.089 / -0.181 | 0.824 / 0.786 | 0.226 / 0.233 | 0.018 / 0.024 | 0.087 / 0.073 |
| Coulomb cold | -0.404 / -0.010 | 0.705 / 0.796 | 0.169 / 0.150 | 0.054 / 0.032 | 0.090 / 0.125 |
| Coulomb hot | -0.132 / -0.033 | 0.501 / 0.630 | 0.198 / 0.177 | 0.027 / 0.024 | 0.097 / 0.116 |

In the revised figure, panel E offsets the exterior and confined symbols by ∓0.065a for visibility. Their measurements share the integer separations. Panel G shows the finite-volume mass-scan means. Panels H and I draw each long snapshot separately (dotted for 79, solid for 159). Panel H also shows the saved flat-link profile. [Visually inspected nine-panel figure](figures/model_m_stage1b_pilot.png)

**Review status.** The independent Round 1 verdict was **REVISE**, SHA-256 `467d1013fee595fb477d329cfe2c0709400011f5ee7e579ad9b22939b0b6bf35`. The revised record awaits Round 2 review. The first full seal and its replaced publication files and figure source are archived. The three revision invocations cover the saved-configuration diagnostic, a single figure render and the seal audit. The final receipt is attached when the guard exits so the published digest covers its completed outcome. [Verbatim Round 1 review](model_m_stage1b_pilot_opus_review_r1.md) · [Round 1 manifest](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_r1.json) · [Archived Round 1 files](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/round1_archive) · [Revision receipts](../../../research/pde_ledger_v3/_measurements/model_m_stage1b_pilot_data/revision_r1/receipts)
