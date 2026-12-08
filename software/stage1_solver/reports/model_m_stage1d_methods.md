# Model M M1d · Derivations and measurements

Lengths use ℓ₀ = 1/m = √(Kθ/V₀) and x⁰ = ct. Except in the anchor table, ℏ = c = 1. The transverse coordinate is w, and r denotes separation within the slab. A quoted mass is an inverse length. H₀ denotes wall thickness throughout. The exterior is infinite for the continuum radiation and power-counting calculations. The Wilson controls retain the periodic archive geometry. The microscopic smooth scalar candidates, the induced gauge sector and the imposed compact plaquette action are different preparations. [M1.1 methods](model_m_stage1_m1_methods.md) · [M1b methods](model_m_stage1b_pilot_methods.md) · [M1c methods](model_m_stage1c_methods.md) · [M1c-ext methods](model_m_stage1c_ext_methods.md)

## M1d.1 · Ground states and radiation

Take positive Kθ, KΦ, V₀ and VΦ, a fixed asymptotic phase gradient, and ρ > 0. Minimizing the fixed-μ potential gives ρμ² = v² + KΦμ²/VΦ. The angular potential is V₀[1−cosθ + ε(1−cos(θ/2))], with ε = εbare + gKΦ(ν²−μ²)/(4V₀), since 2W = 1−cos(θ/2). The exteriors θ = 0,4π have W = 0. The slab at 2π is raised by 2εV₀ and has curvature V₀(1−ε/4). Thus 0 < ε < 4 gives a metastable interior and the two-leaflet profile. Require ρμ²+gW > 0 throughout, in particular ρμ²+g > 0. A rolling state is a stationary finite-density preparation with specified chemical potential or charge. The unconstrained Hamiltonian chooses zero phase momentum.

**Resting branch.** At μ = 0 the phase action is K(w)(∂π)²/2 with K = KΦ(v²+gW). Local Lorentz symmetry fixes both characteristics to c, whether ν vanishes or only shifts ε. Flux matching at a sharp step gives the normal-incidence field reflection amplitude (K₁−K₂)/(K₁+K₂). The smooth wall requires variable-coefficient scattering. The linear phase source vanishes identically. The leading portal is gKΦW(∂π)²/2, and its term linear in a wall fluctuation has two phonon legs. For a subluminal source, ω = k∥·u cannot meet ω = c|k|. At equality the collinear limiting configuration has zero emission phase space for an inertial massive emitter. These facts exclude one-phonon Cherenkov loss at first order on this preparation.

**Radion decay.** Write δθ = fᵦ(w)r(x)/√Kθ with ∫fᵦ²dw = 1, and use the free bulk canonical phase v√KΦ π at the two-phonon vertex. Define F(s) = ∫dw fᵦ(w)W′(θ₀)eⁱˢʷ. Both factors in the integrand are odd before multiplication. A resting radion conserves energy and the three parallel momenta. Its two final normal momenta k,l are independent. On shell the derivative vertex gives p₁·p₂ = [mᵦ²−(k+l)²]/2. Factoring the phase space into dk dl/(2π)² times four-dimensional two-body phase space gives a diamond |k|+|l| ≤ mᵦ. With s = (k+l)/mᵦ and d = (k−l)/mᵦ the Jacobian is mᵦ²/2 and the phase-space square root is √[(1−s²)(1−d²)]. Including the identical-boson factor gives

$$
\frac{\Gamma}{m_b}=\frac{g^2 m_b^4}{2048\pi^2 K_\theta v^4}
\int_{-1}^{1} (1-s^2)^{5/2}|F(m_b s)|^2\,ds+O(g^3).
$$

The wall table gives the coefficient of (g/v²)²m³/Kθ for each mᵦ > 0 with ε held fixed. In the thin-source limit replace F by F(0) and the integral weight by 5π/16. The calculation integrates the resolved eigenfunction across both faces. In a compact exterior the integrals over normal momenta become normalized KK sums and the accessible phase space changes. If only the two zero modes fit below threshold, Γ/mᵦ = g²mᵦ²|F(0)|²/(128πKθv⁴Lw²) at this order. A dimension-five operator (∂π)² has a connected free correlator proportional to distance⁻¹⁰. Its Euclidean time integral scales as r⁻⁹. **The potential scales as r⁻⁹ and the radial force as r⁻¹⁰** for point probes at distances large compared with their widths and small compared with the bulk circumference. This residual interaction requires two phase lines and is quantum in the empty classical vacuum.

**Rolling branch.** Let M² = 2VΦρμ²/KΦ = M₀²+2μ², M₀² = 2VΦv²/KΦ, γ = gW/ρμ² and x = ω²/c². In a homogeneous region the two eigenvalues solve

$$
(x-k^2-M^2)(x-k^2)-4\mu^2 x/(1+\gamma)=0.
$$

Equivalently x± = k² + A/2 ± √(A²/4 + 4μ²k²/(1+γ)), A = M² + 4μ²/(1+γ). The low-frequency sound slope is M²/A. Outside this is (M₀²+2μ²)/(M₀²+6μ²), giving 5/7 and 1/2 for M₀ℓ₀ = √2 and μℓ₀ = 1/2 and 1. The slab plateau uses its own γ. Both high-frequency fronts travel at c. Setting μ = ν recovers the M1.1 bias.

The source gKΦμ W ∂₀π is a time boundary term on a stationary profile. For a moving profile it is equivalent to −gKΦμ π ∂₀W. The matter-independent phase kernel contracted with two such vertices is proportional to x(x−k²−M²)/[(x−k²−M²)(x−k²)−4μ²x/(1+γ)]. Its limit at fixed k ≠ 0 is zero. The uniform time-dependent limit changes the conserved charge and does not describe a static force. Static local terms can depend on the ensemble. A separate radial source gives a screened propagator 1/(k²+M²). The **static** correlation length is 1/M, while the **temporal** heavy pole has mass √A. The pure W∂₀π vertex supplies neither a Yukawa residue at ω=0 nor a static single-phonon power law. The two-phonon quantum tail belongs to a different order.

For compact parallel sources with a nonzero W monopole, ∂₀W = −u·∇W. At small velocity, exchange is proportional to (gμ)²u₁ᵢu₂ⱼ∂ᵢ∂ⱼG₄(r), where G₄ = 1/(4π²r²) up to the acoustic stiffness. The tensor is proportional to (8nᵢnⱼ−2δᵢⱼ)/r⁴. Its potential is velocity dependent and orientation dependent. A pure normal translation has δW ∝ ∂wW with zero normal integral and can lose this leading multipole. At speed above the exterior cₛ the retarded kernel has an on-shell pole. Power requires a nonzero source form factor and an allowed outgoing mode. The linear wall vertex is gKΦμW′δθ ∂₀π. These kinematics do not assign a drag rate to an arbitrary excitation.

### Classical spectrum by physical degree of freedom

Let Q = −∂w² + m²[cosθ₀+(ε/4)cos(θ₀/2)], P = ρμ²+gW, Ω = ω/c and k∥ the three-momentum. On the rolling wall, in canonical θ and radial variables with π rescaled by √KΦ, the diagonal spatial operators minus their kinetic terms are Q+k∥²−Ω², −∂w²+M²+k∥²−Ω², and −∂w(P∂w)+P(k∥²−Ω²). The phase has antisymmetric time-derivative couplings of magnitudes Ω gμ√(KΦ/Kθ)W′ and 2Ωρμ μ to the first and second rows. The adjoint off-diagonals have opposite imaginary signs. This pencil defines scattering modes, guided modes if present, and complex resonance poles with outgoing boundary conditions. A three-dimensional spin label describes rotations parallel to the wall. On the lattice the corresponding little group is discrete.

| Field and spin | Mass or spectrum | Energy sign and speed | Normal profile and tree-level coupling |
|---|---|---|---|
| θ translation, scalar | Exact zero at k∥=0 on either continuum branch. Finite-spacing lift in the pinning table. | Positive. Resting-wall speed c. Rolling-wall inertia is dressed at order (gμ)². | θ₀′ is even and normalizable. Translates the masses and stiffness seen by z, ψ and a. A homogeneous static matter vacuum has no imposed signed charge. |
| θ breathing, scalar | Lowest odd eigenvalue of Q, 0 < mᵦ² < m²(1+ε/4). Rolling-wall pole follows the coupled pencil and can radiate even at quadratic order in mixing. | Positive. Decoupled 3+1 dispersion Ω²=k∥²+mᵦ². At μg≠0 its pole speed and linewidth depend on the overlap. | Opposite displacements of the two faces. Couples through ∂H masses and Maxwell stiffness, and to phase pairs on the resting branch. |
| θ scattering scalar tower | m₄² ≥ m²(1+ε/4) on an open exterior; discretized normal momenta on a circle. | Positive, limiting c, massive group speed below c. | Bulk scattering waves distorted by the wall. Same parameter-derivative couplings. The decoupled Q has just the two bound levels above. |
| ρ amplitude, scalar | M₀ on resting branch. At μ ≠ 0, heavy homogeneous pole √A; threshold and normal scattering set by exterior. | Positive with KΦ>0. Massive dispersion on branch 1, x₊ on branch 2. | Resting bulk scalar, extended; admixes ∂₀π on branch 2. No direct z or ψ vertex in the stated portal. |
| φ Goldstone, scalar | Massless exterior continuum, compact zero and KK tower. Local slab dispersion as above. | Positive for P>0. Resting branch c; rolling acoustic slope c√(M²/A). | Extended phonon with reflected and transmitted waves. Constant static solution is normalizable only at finite volume. Phase sees neutral matter through wall motion and the portal. |
| z, candidate A, N complex spin-0 fields | Eigenvalues of −∂w² + m_z²(θ₀); continuum starts at m_z,out². Positive interior mass well can bind massive levels. | Positive canonical Gaussian Hessian at z=0. Relativistic limiting c for a common isotropic kinetic term. | Well eigenfunctions or extended exterior states. Minimal U(1) coupling, mass interpolation and quartic contact. Individual charged fluctuations are gauge covariant; asymptotic physical charged states depend on confinement. |
| z, candidate B, constrained orientation | At a classical aligned saddle z†z=const modulo local phase leaves 2(N−1) real scalar tangents. No radial oscillator. At a disordered saddle the gap requires dynamics. | Positive tangent norm for positive hopping. Isotropic principal cone in a homogeneous ordered continuum. | Orientational modes have weighted derivative profiles. A gauged phase provides the longitudinal polarization if a propagating vector Higgses. The archived disordered large-N mass is a saddle result. |
| aμ and a_w, microscopic auxiliary link | Zero bare plaquette coefficient gives no independent classical Maxwell oscillator. a₀ enforces Gauss's law when Maxwell dynamics is included. | Auxiliary or constrained directions have no kinetic sign or speed to assign. | Couples to z and the ψ current. An induced pole needs a dynamical polarization. |
| a_M, specified hybrid compact Maxwell Hessian | A massless 5D vector has three polarizations. At compact zero momentum these split into a 4D photon (two helicities, spin 1) and a Wilson-line scalar (spin 0, subject to boundary conditions/holonomy potential). Each nonzero KK level is a massive spin-1 triplet. | Positive at β(w)>0 around flat links. In-plane limiting c for identical parallel weights; normal speed depends on normal vs parallel coefficients. | Transverse vector profiles solve −∂w(β⊥∂w f)=mₙ²β∥ f. The compact zero vector is constant with norm ∫β∥. The holonomy zero profile can be represented by a_w∝1/β⊥. Couplings are current overlaps; a_w couples to normal current. Confinement outside the slab and photon localization are nonperturbative. |
| ψ wall pair, spin 1/2 | One Weyl mode on each isolated sign change, opposite chiralities. Finite inter-wall and exterior overlap splits the pair; in flat space a Dirac gap is allowed. | Positive one-particle norm with conventional Dirac sign; negative-frequency states are antiparticles. Continuum limiting c. Lattice finite-twist curvatures measured below. | Single-wall profiles ∝ exp(±∫mψ dw) with the decaying sign on each side. Minimal vector current and mψ′δθ ψ̄ψ. |
| ψ massive bound/KK and bulk spinors, spin 1/2 | Partner operators −∂w² + mψ² ± mψ′, continuum threshold mψ,out². Wilson discretization includes lifted corner bands. | Same Dirac norm, relativistic continuum fronts; discrete dispersions depend on band and momentum. | Excited interface or extended profiles. Same tree vertices. Quenched singular levels measure the chosen external links. |

The continuum translation Ward identity also fixes Qθ₀′=0. For slow, uniform normal motion X, quasistatic adjustment of the rolling phase gives ∂wπ = −gμW Ẋ/P on an open exterior. Completing the square adds KΦ(gμ)²∫W²/P dw to the translational inertia while the static gradient coefficient is σwall. A periodic zero-winding constraint projects out a constant flux and changes that integral. Bulk sound can make a propagating wall wave a resonance. For zero portal on either branch the entire θ spectrum reduces to Q. The action and archives supply no common numerical spectrum for arbitrary g, μ, N, z mass, gauge phase and matter preparation. The inventory specifies the operators and distinguishes the microscopic and hybrid spectra. [Archived classical spectrum](model_m_stage1_m1_methods.md) · [Gauge and matter preparations](model_m_stage1b_pilot_methods.md)

| Isotropic preferred-frame operator, with Uᴹ the unit time spurion | Leading dependence | What the coefficient measures |
|---|---|---|
| (U·∂π)² in the acoustic action | O(μ²/M²) in bulk from integrating out ρ, with O(gμ²) changes across the slab | Low-frequency sound speed. The O(gW) kinetic step itself is Lorentz scalar. |
| δθ U·∂π | O(gμ), odd W′ profile | One mixed leg, potentially on shell. Disappears on the resting branch. |
| (U·∂δθ)² or the corresponding nonlocal kernel | O(g²μ²) with two mixed legs | The massless phase must be kept when the kernel is nonanalytic. A constant local coefficient requires a specified matching limit. |
| c₀₀ ψ̄γ⁰iD₀ψ, k₀₀(D₀z)†D₀z, isotropic photon (UᴹFᴹᴺ)² | Zero direct bare coefficients in the stipulated matter kernels. Portal transmission through a wall propagator first permits O(g²μ²) with matter vertices or loops. | Independent residues/temporal vs spatial kinetic responses are required for each species. Static O(gμ²) background mass or thickness shifts are Lorentz scalars. |
| a₀ ψ̄γ⁰ψ and CPT-odd vector/axial terms | No linear-in-μ matter chemical potential from the given neutral portal. Pure matter diagrams are even in μ under φ→−φ. | A new charge-odd or parity-breaking interaction would require separate matching. |

## M1d.2 · Charge, transverse recoil and a core

A single real displacement h with energy T∫|∇h|²/2 − ∫Fʷh obeys TΔh = −Fʷ. Integrating gives T∮∇h·dA = −Fʷ_net. A boundary work term −∮Tg h gives the natural boundary variation ∮T(∂ₙh−g)δh. Prescribing flux is therefore equivalent to supplying a surface source, subject to the Neumann compatibility condition and additive constant. On shell the quadratic energy is −J G J/(2T). Equal scalar sources attract. A positive-norm even-spin exchange has this sign for like static sources with the usual real universal coupling. There is no independent transverse vector current or v×B term. A map S²→ℝ contracts by h→(1−s)h. If a unit-vector target is added to support a hedgehog, |∇n|² = 2/r² gives 4πTR outside its core in three spatial dimensions. The linear energy belongs to this different target.

A circle isometry of a **dynamical** 5D metric would give a KK vector. The transverse collective coordinate shifts under a local circle translation and appears in the pullback as (∂X−A)². Positive wall tension generates a Stückelberg mass with mA² proportional to T times the KK gauge normalization in displacement units. A brane that fixes w breaks the isometry. A fixed bulk metric leaves the scalar branon. For a real stationary bound state, ⟨pʷ⟩ = −iℏ[|ψ|²]boundary/2 = 0 with decaying or periodic boundaries. A smooth single-valued potential flow has Fμw = (∂μ∂w−∂w∂μ)φ = 0. Quantized defects require additional topology. For a pure KK momentum tower q ∝ pʷ√G and m ≥ |pʷ|, giving an order-unity extremal ratio in gravitational charge units. The electron ratio √α MPl/mₑ is in the scale table. KK reduction with fixed angular-coordinate gauge normalization gives g₄⁻² ∝ R³/G₅, hence δlnα = −3δlnR. A separately postulated bulk Maxwell field has a different radius power. Neither construction supplies the required observed hierarchy or fixes the radius.

**Flux endpoints.** Integrate the 5D Gauss constraint over one transverse period. The normal flux at its two ends cancels exactly. The 4D zero-mode source for a wrapped exterior tube on one slab is q−q=0, even if each leaflet separately sees a signed endpoint. At the same x there is only a normal dipole. The nonzero transverse harmonics are massive on a finite circle and short-ranged in the brane directions. For distinct x on a single brane, a neutral pair gives local charges measured by enclosing one endpoint, and zero total charge enclosing both. Sending the return partner to infinity realizes a charged local sector but the energy τₛ times an infinite confining length diverges without a specified subtraction or termination. Taking Lw→∞ alone does not manufacture finite-energy isolated charge. A tube of length Dʷ ending on a second brane costs τₛDʷ and supplies +q on one brane and −q on the other. A low-energy photon localized on the first brane may measure q. A common constant zero mode covering both still measures zero. Flux orientation fixes the electric sign. Identifying that sign with the side of mechanical recoil is an independent rule. [Callan and Maldacena](https://arxiv.org/abs/hep-th/9708147)

**Forces on the two faces.** Set h± = X±H/2. Forces F± do work (F₊+F₋)δX+(F₊−F₋)δH/2. The translation has stiffness Tbrane=σwall=Kθm S(ε), S = 8√(4+ε)+4ε asinh(2/√ε), tending to 16. This equality follows from the wall's first integral and in-plane Lorentz symmetry in the resting preparation. Opposing forces of equal magnitude excite only the massive relative mode. Its potential per pair is −JH₁JH₂ exp(−r/ℓH)/(4πT_H r), with force proportional to (1+r/ℓH)exp(−r/ℓH)/r². Thus its electric-force ratio tends to zero at long range. Same-side net recoil excites the translation, whose lattice gap can cut off the force at still larger distances. The linear massless-branon ratio applies for r₀ ≪ r ≪ 1/mPN and before geometric or finite-volume crossovers.

For vector action −F²/(4g₄²), integer q and one string per endpoint, R = τₛ²/(σwall g₄²q²). The BIon BPS condition is |τₛ| = √σwall g₄|q|, R=1. Completing the BI square in rescaled variables gives (T+D²)(1+h′²)−(√T+Dh′)²=(√T h′−D)². Equality correlates the scalar slope and electric displacement. For target R≤Rmax the exact dimensionless requirement is Kθ m a⁴ ≥ (a²τₛ)²/[S(ε)g₄²q² Rmax]. We use the archived exterior central slope as a proxy for transverse string tension. The orientation and endpoint coupling require independent measurement. Holding τₛ fixed yields R∝1/Tbrane. If τₛ∝Tbrane^s at fixed other scales, R∝Tbrane^(2s−1); BPS scaling holds R fixed. [Exterior string measurement](model_m_stage1b_pilot.md)

**Full conservative Darwin interaction.** Define C = g₄²q₁q₂/(4π), S₁₂ = s₁s₂τ₁τ₂/(4πTbrane), d = v₁·v₂ and n₁₂=(n·v₁)(n·v₂). Then, up to total time derivatives,

$$
r L_{12}= -C+S_{12}+\tfrac12(C+S_{12})d+
\tfrac12(C-S_{12})n_{12}-\tfrac12 S_{12}(v_1^2+v_2^2).
$$

Add the free expansion Σᵢmᵢ(vᵢ²/2+vᵢ⁴/8) for the conventional Darwin-order two-body Lagrangian. Scalar proper-time sources give the self-speed terms. Expanding the retarded propagator to ω²/k⁴ gives the spatial tensor −∂ᵢ∂ⱼ[−r/(8π)] = (δᵢⱼ−nᵢnⱼ)/(8πr). Thus the scalar contributes (d−n₁₂)/2. Vector current and retardation together give (d+n₁₂)/2. The inferred charge products are (4π/g₄²) times C−S₁₂ for the static term, C+S₁₂ for d and C−S₁₂ for n₁₂. The two velocity coefficients cannot both be represented by one charge when S₁₂ ≠ 0. The conserved steady transverse-current coefficient, or the mean of the two normalized velocity coefficients, is C.

* **S1, sᵢ = sign(qᵢ).** For equal elementary magnitudes S₁₂=RC. Products q_static²/q²=1−R, q_mag,d²/q²=1+R and q_mag,n²/q²=1−R. The pure steady magnetic product is q². At fixed static normalization the velocity-only discrepancy of the transverse α is Δsm=R/(1−R), and the d coefficient alone deviates by 2R/(1−R). Taking a relative α tolerance δ implies R≤δ/(1+δ). At R=1 the like-sign static force cancels. The published electron moment and rubidium recoil plus Rydberg determinations provide the precision comparison in the scale table. A spin-dependent loop calculation and an atomic fit would be needed to turn a classical Darwin coefficient into a confidence bound from g−2. [Electron magnetic moment](https://doi.org/10.1103/PhysRevLett.130.071801) · [Rubidium recoil](https://doi.org/10.1038/s41586-020-2964-7)
* **S2, sᵢ fixed.** S₁₂ is positive for either electric sign. The static interaction no longer factorizes into universal signed electric charges. Scalar recoil charges add in neutral matter and depend on endpoint count per unit inertial mass. The same three coefficients above apply for either q₁q₂ sign. Relative to a nucleon-scale gravitational strength Gmₚ², the stipulated long-range composition benchmark Rα ≲ 10⁻³⁸ gives the requirement in the endpoint table. This is a scale comparison. Actual differential acceleration depends on the source, test-body compositions and screening range.

**Standing-wave core.** Choose electric BI scale Emax and density TBI=Emax²/g₄². A fixed-charge shell of radius R has D=q/(4πr²) outside and zero inside. With λ=g₄²/Emax, r₀²=|q|λ/(4π). Its field energy is

$$
E_{BI}(R)=4\pi T_{BI}\int_R^\infty [\sqrt{r^4+r_0^4}-r^2]dr.
$$

At R=0 this is 4πTBI r₀³ Γ(1/4)²/(6√π), obtained by integrating by parts and using the beta integral. For positive J=jℏc, the derivative of J/R+E_BI is strictly negative. If the point-core energy is simply held fixed, the derivative is also negative. The infimum for the shell is at infinity. This calculation concerns the electrostatic core; the full BPS spike also carries string energy. Adding bₙRⁿ gives one positive root of n bₙRⁿ⁻¹ = J/R² + 4πTBI(√(R⁴+r₀⁴)−R²) since E″ = 2J/R³ + n(n−1)bₙRⁿ⁻² + 8πTBI R(1−R²/√(R⁴+r₀⁴)) > 0. For R≫r₀, R* ≃ [(J+g₄²q²/(8π))/(nbₙ)]^(1/(n+1)). Exact radial roots for a specified common normalization are tabulated below. MIT bag, surface and length hypotheses have b₃=4πB/3, b₂=σ₂ and b₁=τₛ. A planar DSG pressure and an exterior string tension exist, but the smooth action supplies no prescribed spherical charged cavity or tube whose **length increases with its lateral radius**. A fixed Dʷ tube costs constant energy. This geometric coupling or an independent three-dimensional bag/surface law is an addition.

## M1d.3 · Stiffness, radion and ultraviolet matching

Writing y=−cot(θ/4) gives y′²=(1+ε/4)y²+ε/4. With κ²=1+ε/4 and A²=ε/(4+ε), y=A sinh(κmw), W=1/(1+y²). The W=1/2 faces at θ=π,3π have mH₀=2 asinh(1/A)/κ. The π/2 convention replaces 1 by cot(π/8) in the numerator. The offset approaches 2 ln cot(π/8) only as ε→0. The actual θ-gradient/energy peaks have y²=(4−ε)/(4+ε) and separation 2 asinh√[(4−ε)/ε]/κ in wall units. The two peaks merge at ε=4 while the half-window width stays finite.

The centered numerical boundary-value problem uses y_right=4π−θ, y_right(0)=2π and a decaying-tail Robin condition. An IVP for the first integral seeds collocation on the second-order equation. Even/odd parity, a decaying Robin condition and a center normalization fix the Sturm–Liouville eigenproblems. We independently change the terminal distance and tolerance and check eigenfunction sign and the spectral thresholds. A high-precision Wolfram calculation shoots the **even ground state of the supersymmetric partner** from its exterior tail. With f=θ₀′, Q=(−∂−f′/f)(∂−f′/f), and the partner potential is κ²−2 sech²(κmw)/(1+A²sinh²(κmw)) in m² units. This avoids numerically separating the light breathing mode from a nearly degenerate translation. The formal continuum zero is exact. The table includes the direct BVP residual and the independent positive root. [M1.1 factorization and mode count](model_m_stage1_m1_methods.md)

For isolated sine-Gordon leaflets σsub=8Kθm. Opposite translations by ±δH/2 give T_H=σsub/2=4Kθm at large separation. A finite-ε isolated subkink between unequal vacua has no free static tension. Use the eigenfunction for the exact on-shell H-coordinate inertia Tmode=Kθ[θ₀′(H₀/2)/(2fᵦ(H₀/2))]², ∫fᵦ²dw=1, and Kmode=mᵦ² Tmode. For the separate static constrained family use d²E/dH²=−dp/dH with H(p) the interior path integral of [2(U+p)]⁻¹ᐟ². Its metric is Kθ∫(∂Hθ)²dw; M1.1 calls this **K_H^(θ)**. The table uses T for inertia, K for static curvature. A constrained-family curvature divided by its inertia is a variational estimate of a pole. The exact odd problem determines the range. The leading small-ε formulas are mH₀∼ln(16/ε), mᵦ/m∼√(ε/2), mℓH∼√(2/ε). The dimensionless ratios and refinements are saved for every ε.

For an explicitly nearest-neighbor cosine-potential lattice, translate the continuum profile rigidly by half a site and difference the discrete gradient-plus-potential energies. In a first-harmonic registry potential the barrier Δσ gives mPN²=(2π/a)²Δσ/(2σwall). The quadrature uses 70-digit summation at ma=1/5 and 1/2. These are rigid-profile estimates. Exact discrete solutions relax, and the two leaflets' registry phases can interfere. The production gauge snapshots impose a wall profile and do not measure a dynamical pinning gap.

**Radion strength.** Let dᵢ=∂H ln mᵢ in proper units. For canonical r=√T_H δH, a body has scalar charge mᵢdᵢ/√T_H. Relative to Newton, αAB=MPl²dAdB/(4πT_H), using the unreduced Planck mass. A Maxwell normalization I=g₄⁻² gives ∂H lnαem=−I′/I. For an electromagnetic mass fraction with sensitivity ηᵢ=∂lnmᵢ/∂lnαem this contributes −ηᵢI′/I. An overlap mass mᵢ∝exp(−κᵢH) adds −κᵢ. A mode profile gives the derivative through the normalized eigenstate matrix element of ∂H of its mass operator; boundary and normalization variations must be included. The M1c fit measures dI/d(H/a), so its order-unity slope needs division by I to obtain a logarithmic derivative. The illustrations use one purely electromagnetic mass at H/a=3 and, separately, the H/a=4 to 8 centered difference of the logarithm of the smooth p=0 gap at mᵢₙ=−1.1. Both sensitivities and the choices Kθma⁴=1, ma=1/5 are held fixed across cutoff anchors. These are illustrative assignments to matter. Matching gravitating masses, wall stiffness and the actual coupling to macroscopic test bodies remains open.

The ranges use ℏc/(mᵦc²). We invert a log-log interpolation of published tabulated |α| limits within its range and report one-sided endpoints outside it. An endpoint marked < or > is a bound on the **crossing of the experimental curve**, not an extrapolated limit. At α=1, 50 μm gives the requested reference m > 3.95×10⁻³ eV √(2/ε) in the separated-leaflet limit. The published 95% limit is 38.6 μm; at finite ε use m > ℏc/[λmax(mᵦ/m)] instead. [Lee et al. torsion balance](https://doi.org/10.1103/PhysRevLett.124.101101) · [Lee thesis, tabulated limits](https://digital.lib.washington.edu/researchworks/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download)

**Pressure.** The electric Hamiltonian density at fixed D is D²/(2β). Its generalized opening force is +D²β′/(2β²); the spatial direction follows the sign of β′ and the width variation. For each species write Δρ=ℏc Cᵢ/a⁵. Then |Δρ|/(2εV₀)=|Cᵢ|/[2ε(ma)(Kθma⁴)] in natural units. The saved ratios include one complex Gaussian scalar using the measured log-determinant contrast, one Wilson Dirac species using its archived signed vacuum-energy contrast, and a unit contrast for dimensional scaling. Flavor multiplicity and boson/fermion signs must be applied before taking a total absolute value. A regulator and subtraction fix Cᵢ. [Scalar and fermionic UV preparation](model_m_stage1b_pilot_methods.md)

**Cross-slab monopole screen.** A compact 5D magnetic defect has a two-dimensional Euclidean world sheet. A sheet spanning the transverse slab projects to a 4D magnetic loop. In the straight, coherent crossing estimate its line cost adds local layer costs, and a non-backtracking path has 7 continuations per step. Use G₄(0)=∫₀∞[exp(−2t)I₀(2t)]⁴dt and the stipulated cV=4π²G₄(0). Compare cVΣ(β−βout) to ln7 and both the excess and total Wilson stiffness to the homogeneous 4D transition. The total includes exterior vacuum layers and grows with Lw. The zero-mode excess is the intended slab diagnostic.

For action βW(1−cosF), first-character matching gives exp[−1/(2βV)]=I₁(βW)/I₀(βW). It matches one Fourier coefficient, not all characters. Matching each layer before summing and matching a collapsed 4D plaquette need not commute. The table retains the literal requested Wilson score, the layer-matched score and the alternate single-plaquette matching. There is a convention factor worth making explicit. With plaquette action βV(F−2πn)²/2 and a **unit** loop, integrating the Maxwell action gives 2π²βV(j,Gj). Using cV=4π²G as a unit-loop coefficient in that action doubles the diagonal cost. Both costs are reported with fixed constants. No coefficient was fitted. Backtracking, interactions, cap and bending energies, entropy of fluctuating sheets and the compact exterior preclude interpreting either inequality as a 5D phase proof. [Wilson–Villain comparison](https://arxiv.org/abs/hep-lat/9406010) · [4D Wilson critical point](https://arxiv.org/abs/hep-lat/0011058)

## M1d.4 · Gravity carrier and local thickness

For U=GM/(rc²)>0, the static PV line element has g₀₀=−K⁻¹, gᵢⱼ=Kδᵢⱼ and K=1+2U+O(U²). Thus γ=1. The exponential completion gives β=1; taking the linear K as an exact function gives β=2. The first-order input alone leaves β open. In standard PPN gauge the independent Vᵢ,Wᵢ coefficients of g₀ᵢ are −(4γ+3+α₁−α₂+ζ₁−2ξ)/2 and −(1+α₂−ζ₁+2ξ)/2. Both vanish for the scalar PV ansatz. Setting ζ₁=ξ=0 and adding the two equations gives 1+γ+α₁/4=0, hence α₁=−8. The second independently gives α₂=−1. This is a moving-source obstruction even for a static metric with γ=β=1. A drain with a nonzero shift has a different metric and needs its own PPN solution. [Puthoff PV](https://arxiv.org/abs/gr-qc/9909037) · [Standard PPN potentials](https://arxiv.org/abs/1403.7377)

For one transverse graph in flat 5D, gμν=ημν+∂μh∂νh. Its first variation about a planar wall vanishes. More generally the flat-ambient Gauss equation gives Rμν=(tr B)Bμν−(B²)μν up to the normal-sign convention. In vacuum, if tr B ≠ 0, B/(tr B) is a rank-one projector. If tr B=0, B²=0 implies a totally null image, of dimension at most one in Lorentz signature. In both cases B∧B vanishes and the four-metric is flat. A curved Ricci-flat Schwarzschild exterior requires embedding class at least two; the six-dimensional Kasner and Fronsdal embeddings attain it. A smooth elastic displacement gives hμν=2∂(μuν), an infinitesimal coordinate transformation. Its linearized Riemann tensor vanishes by commuting derivatives. The spatial transverse traceless projector annihilates its plane-wave strain even when the displacement is transverse. Broken spacetime generators need not give one independent Goldstone each. [Schwarzschild embeddings](https://arxiv.org/abs/1202.1204) · [Low and Manohar](https://arxiv.org/abs/hep-th/0110285)

A Lorentz-invariant theory with a Lorentz-covariant conserved stress tensor cannot give a massless helicity-2 particle carrying nonzero four-momentum under the Weinberg–Witten hypotheses. A microscopic lattice breaks an assumption; recovering a universal low-energy gauge redundancy and conserved-source Ward identities remains a calculation. For a local two-derivative Lorentz-covariant symmetric tensor with the healthy pure massless spin-2 spectrum the linear Einstein kinetic operator is fixed up to normalization and equivalences; for pure massive spin 2 the Fierz–Pauli tuning removes the extra scalar at linear order. Universal nonlinear self-coupling under the usual locality and gauge-consistency assumptions yields the Einstein completion. These statements constrain an emergent carrier. [Weinberg and Witten](https://doi.org/10.1016/0370-2693(80)90212-9) · [van Nieuwenhuizen](https://doi.org/10.1016/0550-3213(73)90194-6) · [Deser](https://arxiv.org/abs/gr-qc/0411023)

**Conditional on universal θ-metric coupling.** Set a common local proper unit for the wall, matter and gauge fields. If the coordinate lattice spacing responds as a(U)=a(0)(1+U) and the coordinate thickness responds as H(U)=H(0)[1+(γθ/γ)U] in that convention, the dimensionless layer count H/a is unchanged for universal response. Reversing the coordinate convention reverses both assigned scale changes. Local I and α are then constant at first order. If I∝(H/a)^s, the fractional residual is Δα/α=s(1−γθ/γ)U. For s≈1 this gives the requested falsifier. Here s=d ln I/d ln(H/a); the finite-slab intercept matters. A four-dimensional Weyl rescaling alone does not set the proper normal spacing. The test is a matched, weak-field comparison of H/a, I, and matter clocks against a common metric. An independent thickness/spacing response or nonuniversal matter clock shift would falsify the reconciliation.

| Carrier | γ | β | α₁ | α₂ | cGW/c | Radiative DOF | Microscopic status and decisive test |
|---|---:|---:|---:|---:|---|---|---|
| Paper 6A covariant induced metric, Goal A primary | 1* | 1* | 0* | 0* | 1* | 2 TT* | *Einstein IR limit with universal matter and positive residue assumed. Paper 6A establishes physical-sheet pole results for specified regulators/spectra on a metric background. Model M must supply a dynamical metric, its kinetic sign, constraint algebra and universal vertices. Measure a retarded TT pole and its residue in independent stress channels, then test nonlinear sourcing and moving-source PPN. |
| Kleinert world-crystal defects, Goal B | undetermined | undetermined | undetermined | undetermined | undetermined | uncounted in M | Defect curvature and screening of torsion require an incompatible deformation and a specified defect ensemble. Derive a stable stress propagator, count polarizations, and test the tensor projector, pole cone and universality. Einstein values would be conditional on recovering the preceding IR action. |
| Retired scalar PV / drain flow | PV 1 | PV 1 for exponential K | PV −8 | PV −1 | no TT pole | PV 1 scalar, 0 TT | Scalar PV fails the two independent current-potential coefficients. A potential-flow drain supplies a longitudinal mode, with acoustic cone and boundary conditions of its own. Its β, γ and preferred-frame coefficients are unestablished absent a full moving-source metric. Neither construction derives universal frame dragging. |

The Goal A kernel assumes a metric variable in the functional integral. Model M has no demonstrated stress-carrying graviton or independent derivation of Newtonian free fall of two mouths in this stage. [Paper 6A scope and pole evidence](../../../research/papers/path_a_induced_gravity_stability/README.md) · [Kleinert and Zaanen](https://arxiv.org/abs/gr-qc/0307033)

## M1d.5 · Speed-cone observables

A Spin(4) rotation of the four parallel Wilson sine terms, commuting with γw, leaves two identical spin blocks. At unit links use D=Y+iΓs, s²=Σsin²pμ, Γ²=1. The two chiral diagonal blocks of Y are A(p), A(p)† with A=diag[1+m(w)+Σ(1−cos pμ)]−shift on the periodic 24 layers. Hence Y†Γ=ΓY for arbitrary mass profile and D†D=Y†Y+s²1. This is an operator identity, with a separate Wilson cosine dependence left in Y. For λ₀=min spec Y†Y the symmetric δ probe satisfies v²=1+[λ₀(δ)−λ₀(0)]/sin²δ. About a nonzero axial twist θ*, the sine piece contributes cos(2θ*) to v². The centered second difference of λ₀ contributes separately, and a different band can become minimal. The square root √cos(2θ*) applies only to the sine term where its curvature is nonnegative. The unit coefficient Zfree=1 refers to the sine kinetic term.

For smooth links replace s by u∥(w)s. The full square is Y†Y+u²s²+i s(Y†uΓ−ΓuY). Use the average of the full lowest right-singular multiplet at p=0 as a basis-independent weight. Define Zlink=Σw P₀(w)u∥(w). The exact finite-step decomposition is vMF²=Zlink²+δcommuting+δcommutator. The first remainder is the mass-subtracted probe of the commuting square minus Zlink²; it includes the Wilson shift, variance of u and changes of the eigenvector. The second is the difference between the lowest full and commuting eigenvalues divided by sin²δ. The link average is the leading tadpole estimate. The archived vMF and Zlink need not coincide at finite step. The tables retain their signed difference and the quenched/MF ratios for both estimators. [Pinned operator construction](../scripts/m1c_ext_controls.py) · [Production Wilson stencil](../scripts/m1c_ext_solve.cpp)

For each archived minimum and pair of probes define vⱼ² = [mean±,levels σ²−meanlevels σ²_min]/sin²δ, using level 0 alone or levels 0 and 1. The archived coordinate ordering is t,x,y,z. Compute each vⱼ/vₜ **on the same field, endpoint and set of levels**. Within each (β,H,side,estimator,axis), quote the four-replica mean and sample SD/2. The two-sided one-sample t test against one uses three degrees of freedom and an approximately normal replica distribution. One Holm family includes all 48 tests, retaining dependencies across walls, axes and estimators. These quantities measure finite-step Euclidean singular curvatures. Analytic continuation, temporal residues, dispersion at multiple steps and a continuum limit would be needed for a physical pole-speed identification. [Archived directional probes](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/phase2/velocities.csv) · [Archived two-level shard data](../../../research/pde_ledger_v3/_measurements/model_m_stage1c_ext_data/shard_results.tar.zst)

At equal |p| define C_squared=(σdiag²−σaxis²)/p⁴, and C_speed=(√(σdiag²−σ₀²)−√(σaxis²−σ₀²))/p³. A massless sine band gives C_squared→1/6 and C_speed→1/12. The Wilson cosine difference contributes +p⁴/48 to the diagonal-minus-axis mass shift argument, while the sine-square difference is +p⁴/6. Exact eigenvalues include both and the MF commutator. Two smaller momenta give the O(p²)-extrapolated coefficient. L=8,12,16,24,32,64 supplies p=2π/L, and twists pL supply each common axial probe or pL/√2 on the two diagonal axes. The same translation-invariant Fourier symbol therefore gives identical values on different L at fixed twisted p. This is a kinematic size sweep without additional disorder samples.

For species define E(p)/p=cᵢ+Aᵢp²+O(p⁴), p measured in lattice units. The singular-value slope uses sin(p)/p. The on-axis sine-fermion transfer comparator follows from sinh(E)=sin(p), the Hamiltonian Maxwell mode from E²=4sin²(p/2), and Euclidean Maxwell from sinh²(E/2)=sin²(p/2). The nearest-neighbor free branon with continuous or discretized time obeys the corresponding bosonic equations before the registry gap is restored. The transfer fermion formula is the stipulated ideal kinetic comparator. The full DW transfer pole requires continuing its Wilson cosine and solving the normal block too. Likewise a pinned branon has E(0)>0. The ideal cᵢ and Aᵢ apply to gapless channels, or above pinning after a specified gap subtraction. sin(π/4) is a singular value. The finite phase slopes and group derivatives are different observables. A common kinematic intercept for these comparators tests neither interacting species universality nor a microscopic gravitational cone.

<!-- M1D SAVED TABLES -->

## Continuum spectrum and portal width

Independent 60-digit quadrature integrates the centered zero-stress BVP to each level, checking nine interior coordinates per bias against the exact profile. The two face widths use this quadrature. Peak gives the energy-density separation. Mass and range use high-precision partner shooting. Inertia and decay use direct collocation. B is Γ/mᵦ divided by (g/v²)²m³/Kθ.

| ε | mH₀ | mHπ/2 | mHpeak | mᵦ/m | mℓH | ℓH/H₀ | B |
|---|---|---|---|---|---|---|---|
| 1e-06 | 16.5881 | 18.35084 | 16.5881 | 0.0007071061 | 1414.215 | 85.25479 | 3.035605e-18 |
| 1e-05 | 14.2855 | 16.04824 | 14.2855 | 0.002236051 | 447.217 | 31.30566 | 3.035397e-16 |
| 0.0001 | 11.98282 | 13.74553 | 11.98277 | 0.007070627 | 141.4302 | 11.80275 | 3.033769e-14 |
| 0.001 | 9.679509 | 11.44193 | 9.679009 | 0.02234994 | 44.74285 | 4.622429 | 3.021945e-12 |
| 0.01 | 7.372292 | 9.131809 | 7.367304 | 0.07047198 | 14.19004 | 1.924779 | 2.944425e-10 |
| 0.1 | 5.049226 | 6.78047 | 5.000435 | 0.2191219 | 4.563669 | 0.9038355 | 2.540475e-08 |
| 0.5 | 3.428896 | 5.049431 | 3.20563 | 0.4708741 | 2.12371 | 0.6193569 | 4.46393e-07 |
| 1 | 2.762859 | 4.271266 | 2.355846 | 0.6462017 | 1.547504 | 0.5601099 | 1.351336e-06 |
| 2 | 2.150583 | 3.491058 | 1.439277 | 0.8790499 | 1.137592 | 0.528969 | 3.679643e-06 |
| 3.5 | 1.715529 | 2.884719 | 0.5396878 | 1.121178 | 0.8919193 | 0.5199093 | 7.562421e-06 |

[wall.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/wall.csv) · [wall_quadrature.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/wall_quadrature.csv) · [response_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/response_wolfram.json)

## Width-coordinate inertia, restoring force and lattice lift

T uses units Kθm, K uses Kθm³. Two M1.1 columns use θb=π/2. The final two columns are estimates of mPN/m. The static half-window values and direct refinement errors are in the linked table.

| ε | Tmode | Kmode | Tπ/2 | Kπ/2 | ω₀²/m² | mPN (ma=.2) | mPN (ma=.5) |
|---|---|---|---|---|---|---|---|
| 1e-06 | 3.999994 | 1.999992e-06 | 3.999986 | 1.999991e-06 | -3.401723e-13 | 5.166481e-09 | 0.003273104 |
| 1e-05 | 3.999954 | 1.999946e-05 | 3.999868 | 1.999918e-05 | -3.450573e-13 | 2.476965e-09 | 0.001669034 |
| 0.0001 | 3.999651 | 0.0001999576 | 3.998793 | 0.0001999297 | -3.419487e-13 | 5.117748e-09 | 0.003538546 |
| 0.001 | 3.997667 | 0.001996914 | 3.989127 | 0.001994135 | -3.408385e-13 | 2.955875e-09 | 0.002328437 |
| 0.01 | 3.988435 | 0.01980777 | 3.906283 | 0.01953975 | -3.557155e-13 | 5.04315e-09 | 0.002954752 |
| 0.1 | 4.004985 | 0.192297 | 3.361301 | 0.1708118 | -3.115286e-13 | 6.536051e-09 | 0.003838824 |
| 0.5 | 4.409251 | 0.9776297 | 2.471732 | 0.6408581 | -2.813305e-13 | 1.13515e-08 | 0.003642519 |
| 1 | 5.084955 | 2.123358 | 2.149123 | 1.099413 | -2.39142e-13 | 5.681117e-08 | 0.007780327 |
| 2 | 6.617274 | 5.113358 | 1.98775 | 1.959619 | -2.877698e-13 | 2.409943e-07 | 0.01314146 |
| 3.5 | 9.159234 | 11.51352 | 2.004362 | 3.322123 | -2.748912e-13 | 2.392994e-06 | 0.02575013 |

[wall.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/wall.csv) · [pinning.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/pinning.csv)

## Core and tension anchors

The point BI integral is 1.236049784868 in units 4πTBI r₀³. Here J/(E₀r₀)=bₙr₀ⁿ/E₀=1 and E₀=4πTBI r₀³. The curvature units are E₀/r₀². The electron KK comparison gives 2.04098e+21. The published inverse-α values used here differ by a fractional 2.92e-10 with quadrature uncertainty 1.36e-10.

| Growing term | R*/r₀ | E*/E₀ | E″r₀²/E₀ |
|---|---|---|---|
| tube | 1.204826 | 2.441056 | 1.568843 |
| surface | 0.8838798 | 2.444835 | 5.5758 |
| bag | 0.8202858 | 2.335672 | 9.269976 |

[BI_equilibria.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/BI_equilibria.csv) · [endpoint_tension.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/endpoint_tension.csv) · [scales.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/scales.json)

## Endpoint side tests and UV pressure

τₛa²=1.50, g₄²q²=4πα. S1 uses the transverse α mismatch tolerance 10⁻¹⁰ and S2 uses Rα≤10⁻³⁸. The final two columns give the absolute UV contrast divided by 2εV₀, multiplied by Kθma⁴, at ma=1/5.

| ε | BPS Kθma⁴ | S1 minimum | S2 minimum | complex scalar | Wilson Dirac |
|---|---|---|---|---|---|
| 1e-06 | 1.533509 | 1.533509e+10 | 1.119056e+36 | 266831.3 | 385418.5 |
| 1e-05 | 1.533483 | 1.533483e+10 | 1.119037e+36 | 26683.13 | 38541.85 |
| 0.0001 | 1.533264 | 1.533264e+10 | 1.118877e+36 | 2668.313 | 3854.185 |
| 0.001 | 1.531468 | 1.531468e+10 | 1.117566e+36 | 266.8313 | 385.4185 |
| 0.01 | 1.517619 | 1.517619e+10 | 1.10746e+36 | 26.68313 | 38.54185 |
| 0.1 | 1.425175 | 1.425175e+10 | 1.04e+36 | 2.668313 | 3.854185 |
| 0.5 | 1.197118 | 1.197118e+10 | 8.735793e+35 | 0.5336627 | 0.7708369 |
| 1 | 1.036898 | 1.036898e+10 | 7.566609e+35 | 0.2668313 | 0.3854185 |
| 2 | 0.8529689 | 8.529689e+09 | 6.224415e+35 | 0.1334157 | 0.1927092 |
| 3.5 | 0.7026407 | 7.026407e+09 | 5.127417e+35 | 0.07623753 | 0.1101196 |

[endpoint_tension.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/endpoint_tension.csv) · [UV_bag.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/UV_bag.csv)

## Radion anchors and torsion balance

At ε=10⁻⁶ with the stated mass preparations a∂H ln I=0.2894671 and a∂H ln m_overlap=-1.4647293. The last column uses the published |α| curve. The table covers all three physical cutoffs; the payload repeats the comparison across the full bias grid. The α=1 mass coefficients for 50 and 38.6 μm are 0.00394654 and 0.0051121 eV.

| a⁻¹ (GeV) | Mass preparation | αAB | Predicted range (μm) | λmax (μm) |
|---|---|---|---|---|
| 1000 | EM_only_H3 | 2.484748e+29 | 1.395314e-09 | < 5 |
| 1000 | overlap_meanfield_H6 | 6.362072e+30 | 1.395314e-09 | < 5 |
| 1e+16 | EM_only_H3 | 2484.748 | 1.395314e-22 | ~ 10.26926 |
| 1e+16 | overlap_meanfield_H6 | 63620.72 | 1.395314e-22 | ~ 7.394542 |
| 1.22089e+19 | EM_only_H3 | 0.001666976 | 1.142866e-25 | > 8900 |
| 1.22089e+19 | overlap_meanfield_H6 | 0.04268207 | 1.142866e-25 | ~ 146.3528 |

[radion_bounds.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/radion_bounds.csv) · [torsion_curve.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/torsion_curve.csv)

## Coherent cross-slab loop

The imposed coefficient is 6.116525080 from G₄(0)=0.1549333902, with entropy 1.945910149. These are native static extents where available, with the 24-layer H/a=8 probe profile. The final column uses the standard single-loop normalization after first-character matching.

| βin | H/a | Lw/a | Σβ | Σ excess | cV × excess | cV × mapped excess | unit-loop cost |
|---|---|---|---|---|---|---|---|
| 1.27 | 2 | 16 | 8.870114 | 1.670114 | 10.21529 | 5.486131 | 2.743065 |
| 1.27 | 3 | 16 | 9.685895 | 2.485895 | 15.20504 | 8.251097 | 4.125549 |
| 1.27 | 4 | 16 | 10.48103 | 3.281032 | 20.06851 | 10.90129 | 5.450643 |
| 1.27 | 6 | 16 | 12.01596 | 4.815963 | 29.45696 | 16.0887 | 8.04435 |
| 1.27 | 8 | 24 | 17.26626 | 6.466255 | 39.55101 | 21.56097 | 10.78049 |
| 1.6 | 6 | 16 | 13.95409 | 6.754095 | 41.31159 | 24.30974 | 12.15487 |

[monopoles.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/monopoles.csv)

## Free Wilson fibre

The C++ test compiles a small Fourier-fibre adapter for the pinned DW::apply. It checks the full 96×96 matrix for oblique momenta as well as axial displacements about θ*=0, 0.08 and 0.31. The largest full-spectrum difference from the spin-reduced symbol is 3.11e-14.

| H/a | mout | σ₀(0) | v(.05) | Δλ₀/sin²δ | operator residual |
|---|---|---|---|---|---|
| 4 | 0.3 | 0.002828208 | 0.9999509 | -9.822496e-05 | 4.440892e-16 |
| 4 | 1.87 | 0.002565724 | 0.9999998 | -3.703239e-07 | 0 |
| 6 | 0.3 | 0.005316024 | 0.999844 | -0.0003119622 | 8.881784e-16 |
| 6 | 1.87 | 3.989559e-06 | 1 | 1.818019e-09 | 0 |
| 8 | 0.3 | 0.009655418 | 0.9995594 | -0.0008809815 | 8.881784e-16 |
| 8 | 1.87 | 9.994577e-07 | 1 | -3.990554e-11 | 1.776357e-15 |

[production_stencil.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/production_stencil.csv) · [cone.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/cone.csv) · [wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/wolfram.json)

## Tadpole link, exact corrections and quenched normalization

Each group has four fields. The δ columns correct v². The two right columns average the same-snapshot v/vMF over replicas, walls and axes. Paired means do not provide independent directions.

| H/a | βin | ⟨u⟩ | δ commuting | δ commutator | vMF | lowest/MF | two-level/MF |
|---|---|---|---|---|---|---|---|
| 4 | 1.27 | 0.9188355 | 0.002217363 | -0.002619357 | 0.9186167 | 0.7988659 | 0.8383369 |
| 6 | 1.27 | 0.9169836 | 0.002037929 | -0.002441404 | 0.9167635 | 0.8358557 | 0.8752726 |
| 8 | 1.27 | 0.9163653 | 0.002194709 | -0.002268508 | 0.916325 | 0.8632079 | 0.8977851 |
| 6 | 1.6 | 0.9290341 | 0.002054471 | -0.002281781 | 0.9289118 | 0.8724974 | 0.8993474 |

[cone.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/cone.csv) · [velocities.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/velocities.csv)

## Paired directional ratios

There are 192 per-snapshot ratios. Each cell gives the across-field mean ± paired replica SE. Minimum unadjusted p=0.0593041; adjusted values use the whole family.

| H/a | βin | Face | Estimator | x/t | y/t | z/t | min Holm p |
|---|---|---|---|---|---|---|---|
| 4 | 1.27 | left | lowest | 1.06686 ± 0.05326 | 1.02848 ± 0.09422 | 1.00397 ± 0.06465 | 1 |
| 4 | 1.27 | left | two_level | 1.05593 ± 0.04377 | 1.01513 ± 0.08344 | 0.99526 ± 0.05931 | 1 |
| 4 | 1.27 | right | lowest | 1.07695 ± 0.05039 | 0.99898 ± 0.09088 | 1.00624 ± 0.05939 | 1 |
| 4 | 1.27 | right | two_level | 1.05666 ± 0.03557 | 1.00026 ± 0.08217 | 0.99768 ± 0.05543 | 1 |
| 6 | 1.27 | left | lowest | 1.03145 ± 0.07435 | 1.01289 ± 0.08115 | 1.05152 ± 0.05884 | 1 |
| 6 | 1.27 | left | two_level | 1.04233 ± 0.07528 | 1.02564 ± 0.08479 | 1.06199 ± 0.06247 | 1 |
| 6 | 1.27 | right | lowest | 1.03909 ± 0.08591 | 1.02211 ± 0.10199 | 1.08142 ± 0.06773 | 1 |
| 6 | 1.27 | right | two_level | 1.04005 ± 0.08294 | 1.02330 ± 0.09604 | 1.06604 ± 0.07156 | 1 |
| 8 | 1.27 | left | lowest | 0.99864 ± 0.00903 | 0.97810 ± 0.02096 | 0.99702 ± 0.00886 | 1 |
| 8 | 1.27 | left | two_level | 1.00333 ± 0.00112 | 0.98066 ± 0.01935 | 0.99641 ± 0.00341 | 1 |
| 8 | 1.27 | right | lowest | 1.00463 ± 0.00455 | 0.97108 ± 0.02438 | 1.00192 ± 0.00464 | 1 |
| 8 | 1.27 | right | two_level | 0.99836 ± 0.00365 | 0.96965 ± 0.02524 | 0.99481 ± 0.00412 | 1 |
| 6 | 1.6 | left | lowest | 1.00332 ± 0.00738 | 0.94524 ± 0.05212 | 0.95933 ± 0.03076 | 1 |
| 6 | 1.6 | left | two_level | 0.99660 ± 0.00643 | 0.95133 ± 0.05018 | 0.96939 ± 0.03226 | 1 |
| 6 | 1.6 | right | lowest | 0.99241 ± 0.00908 | 0.95854 ± 0.05836 | 0.96596 ± 0.03658 | 1 |
| 6 | 1.6 | right | two_level | 0.99797 ± 0.00703 | 0.95601 ± 0.05139 | 0.96788 ± 0.04132 | 1 |

[paired_ratios.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/paired_ratios.csv) · [paired_inference.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/paired_inference.csv) · [velocities.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/velocities.csv)

## SO(4) coefficients

Two-point extrapolation in p² uses 0.0125 and 0.025. The finite-probe payload gives both singular values at all five requested common momenta and 2π/L for each size.

| Preparation | H/a | mout | C_squared | C_speed |
|---|---|---|---|---|
| Free | 4 | 0.3 | 0.1666625 | 0.08333541 |
| Free | 4 | 1.87 | 0.1666667 | 0.08333333 |
| Free | 6 | 0.3 | 0.1666535 | 0.08333992 |
| Free | 6 | 1.87 | 0.1666667 | 0.08333333 |
| Free | 8 | 0.3 | 0.1666296 | 0.08335191 |
| Free | 8 | 1.87 | 0.1666667 | 0.08333333 |
| MF β=1.27 | 4 | 0.3 | 0.1406066 | 0.07653727 |
| MF β=1.27 | 6 | 0.3 | 0.1400581 | 0.07639208 |
| MF β=1.27 | 8 | 0.3 | 0.1399231 | 0.07635528 |
| MF β=1.6 | 6 | 0.3 | 0.1437948 | 0.07740444 |

[anisotropy_limits.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/anisotropy_limits.csv) · [anisotropy.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/anisotropy.csv)

## Ideal species intercepts and finite-size slopes

Columns labelled by L use p=2π/L. A multiplies p² in the phase slope. DSG entries show the unpinned linearized branch.

| Observable | cᵢ | Aᵢ | 8 | 12 | 16 | 24 | 32 | 64 |
|---|---|---|---|---|---|---|---|---|
| singular_value_slope | 1 | -0.1666667 | 0.9003163 | 0.9549297 | 0.9744954 | 0.9886159 | 0.9935869 | 0.9983944 |
| fermion_transfer_comparator | 1 | -0.3333333 | 0.8384014 | 0.9190469 | 0.9521532 | 0.9778985 | 0.9873897 | 0.9968026 |
| Hamiltonian_photon | 1 | -0.04166667 | 0.9744954 | 0.9886159 | 0.9935869 | 0.9971467 | 0.9983944 | 0.9995985 |
| Euclidean_photon | 1 | -0.08333333 | 0.9521532 | 0.9778985 | 0.9873897 | 0.9943367 | 0.9968026 | 0.9991978 |
| DSG_branon_continuous_time | 1 | -0.04166667 | 0.9744954 | 0.9886159 | 0.9935869 | 0.9971467 | 0.9983944 | 0.9995985 |
| DSG_branon_Euclidean_time | 1 | -0.08333333 | 0.9521532 | 0.9778985 | 0.9873897 | 0.9943367 | 0.9968026 | 0.9991978 |

[species.csv](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/species.csv)

## Verification and review

The accepted Wolfram outputs contain zero kernel messages. The earlier high-precision shooting run emitted 4 messages and exited unsuccessfully. The historical zero-message gate failed. The corrected solver uses exact rational trial values at the inner integration boundary. An initial BVP seed exceeded the mesh budget, and an initial SymPy expression needed factoring before substitution. The successful outputs replace those attempts. Independent blind review is pending.

The ledger pairs independent kernel identities by name. Algebraic checks support the indicated equations. Topology, experimental comparisons, spin classification and no-go theorem hypotheses are argued in the text. No message suppression was used. [sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/sympy.json) · [wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/wolfram.json) · [response_sympy.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/response_sympy.json) · [response_wolfram.json](../../../research/pde_ledger_v3/_measurements/model_m_stage1d_data/response_wolfram.json)
