# Model M · Stage M1 methods and exceptions

## Scope and provenance

**[4+1D SUBSTRATE INPUT]** The calculation used the action, grid, sector and matching instructions supplied with the task. The pre-registration content stayed blind. The unsigned lock is `2460a2c7a7fb263bdca9126234f55fc28b8da162`, parent `7676a470bedf573880ea73fe13a55b78f7fdd6a8`. Width H below is the distance between the two level-set faces. The leaflet peak separation is a different observable. Fixed ν specifies the static variational ensemble. Dimensionless frequencies use c/ℓ₀.

**Disposition.** This is an M1.1 stop record. Each numeric file declares or inherits the preparation described here. An open, fixed-spacing slab is a regulator diagnostic. No calculation selects a self-consistent quantum equilibrium or establishes a parameter point from which to run M1.2–M1.5. [Findings](model_m_stage1_m1.md) · [Sealed inventory](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1.json)

## Wall, faces and width response

**[DERIVED]** Write U = V/V₀ and ξ = w/ℓ₀. Integrating the static Euler equation with the vacuum boundary conditions gives θ′²/2 = U. At fixed ν the portal vanishes in the static action and its θ force vanishes. A raw energy comparison at fixed ν can include chemical work from the excess conserved charge. The tension tabulated here is the classical surface excess of the fixed-ν potential.

For y = −cot(θ/4), the first integral gives y′² = κ² y² + ε/4, where κ² = 1 + ε/4. Centering the solution at θ(0) = 2π gives

$$
a^2=\frac{\epsilon}{4+\epsilon},\qquad
y=a\sinh(\kappa\xi),\qquad
\theta=2\pi+4\arctan y,\qquad
\frac{H_{\rm cl}}{\ell_0}=\frac{2}{\kappa}\operatorname{arsinh}\frac{\cot(\theta_b/4)}{a}.
$$

The faces sit at ±Hcl/2. Integrating √(2U) dθ with u = cos(θ/4) gives σcl/(V₀ℓ₀) = 8√(4+ε) + 4ε arsinh(2/√ε). The sign of θ‴(0)/θ′(0) is the sign of 1−ε/4. The two peaks merge at ε = 4. An isolated 0 → 2π profile cannot satisfy the same zero-stress first integral at both endpoints for ε > 0. In the limiting pure sine-Gordon scalar theory, θ = 4 arctan exp ξ has tension 8V₀ℓ₀. Its 2π asymptote belongs to B for every allowed θᵦ, so it provides no finite two-face bag control.

**[DERIVED]** For a constrained separation, minimize over symmetric monotone profiles with fixed face values. The interior has θ′²/2 = U+p, while each exterior tail has p = 0. The interior length is the integral of [2(U+p)]⁻¹ᐟ² between the faces. Thus d(Ucl/V₀ℓ₀)/d(H/ℓ₀) = −p. Let I(t) = ∫₂πᵗ [2U(u)]⁻³ᐟ² du and Iₑ = I(4π−θᵦ). At the unconstrained saddle, d²(Ucl/V₀ℓ₀)/d(H/ℓ₀)² = 1/(2Iₑ) > 0. Implicit differentiation at fixed ξ gives ∂θ/∂(H/ℓ₀) = −θ′ I(θ)/(2Iₑ) inside. Each exterior translates rigidly by half the change in separation. Therefore the classical θ contribution to the coefficient of (∂H)²/2 is

$$
K_H^{(\theta)}=\frac{K_\theta}{\ell_0}\int d\xi\,
\left(\partial_{H/\ell_0}\theta\right)^2.
$$

At ε = 10⁻⁶ and θᵦ = π/2 this gives K_H^(θ)/(V₀ℓ₀) ≈ 3.99999. This metric belongs to the constrained static family. The frequency-dependent phase response at nonzero portal coupling and the quantum contribution would enter the dynamical width propagator. The 24 geometry rows cover the two sensitivity angles as well as the primary angle. [Geometry and stiffness](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/classical_geometry.json)

## Bulk dispersion, bag algebra and units

**[DERIVED]** Writing ρ = ρν + r and φ = νX⁰ + π, the bulk temporal mixing in the quadratic density is 2KΦρνν r ∂₀π. Static radial stationarity gives ρν² = v² + KΦν²/VΦ. With M² = 2VΦρν²/KΦ and x = (ω/c)², the determinant of the coupled equations is

$$
(x-k^2-M^2)(x-k^2)-4\nu^2 x=0.
$$

The radial pole has inverse length mρ = √(M²+4ν²). The sound slope gives cφ²/c² = M²/(M²+4ν²). At the two supplied densities νℓ₀ = 1/2 and 1, the squared sound ratios are 5/7 and 1/2, and (mρℓ₀)² is 7/2 and 8 respectively. In the acoustic limit, a prescribed disturbance moving at c has k_w²/k_parallel² = c²/cφ²−1, respectively 2/5 and 1. This kinematic result supplies no source overlap or radiated power. With g ≠ 0 the wall and phase fluctuations mix through W′(θ)δθ ∂₀π. The θ eigenfrequencies reported below apply directly in the decoupled sector.

**[DERIVED]** Since iΓ⁴ = γ⁵, an exterior positive mass has decaying chirality + on the left and − on the right. Restricting the bilinear γ⁰Γ⁴ to either allowed subspace gives the zero matrix. The computations implement the supplied bag condition with a spatial outward *conormal* of component −1 on the left and +1 on the right.

**[DERIVED]** The four SI base grades are M, L, T and Q. The 5D density has grade ML⁻²T⁻², the θ-gradient coefficient MT⁻², the canonical Dirac field L⁻² and the phase gradient L⁻¹. The SymPy record names all 23 physical balances and stores both grades. Wolfram infers field grades from the kinetic densities and exports both sides in the same row order. The ratio exponents vanish in every row. These checks cover units only. The first Wolfram face result is an indefinite primitive with a missing origin subtraction. Its raw face coordinate is unsuitable for a physical width. [SymPy operands](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/sympy.json) · [First Wolfram operands](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/wolfram.json)

## Classical spectral atlas

**[DERIVED]** The dimensionless θ Hessian is −∂ξ² + cos θ + (ε/4) cos(θ/2). Translation gives the nodeless normalizable kernel h = θ′. With D = ∂ξ−h′/h the Hessian is D†D, so its spectrum is nonnegative. The partner DD† has potential

$$
\kappa^2-\frac{2}{\cosh^2(\kappa\xi)[1+a^2\sinh^2(\kappa\xi)]}.
$$

Relative to the continuum this well is negative and integrable. A broad even trial function gives negative relative energy. The deeper comparison well −2κ² sech²(κξ) has one bound state and a bounded odd threshold solution tanh(κξ), as follows by factorization with κ tanh(κξ). The strict positive difference lifts the odd threshold solution for ε>0. On the odd half-line the Wronskian against tanh grows from zero for a positive zero-energy solution, excluding a bounded threshold solution. Interlacing excludes a second even bound or threshold state. The partner's unique even bound level thus gives the original wall's odd breathing mode. Its asymptotic threshold is κ.

The collocation solver uses GNU binary128 arithmetic, Chebyshev–Lobatto nodes per element, and enforces the second-order equation at interior nodes. At the outer endpoint it uses the exponential bulk logarithmic derivative. Value and first derivative propagate inward, with the even endpoint condition at the center. A double-precision adaptive shooting calculation supplies a starting eigenvalue. The binary128 solve recomputes the root. Two discretizations change the polynomial order (14 to 20), half-domain element count (50 to 80), and κR (32 to 40). The TSV retains raw operands for reproducibility. Reported digits below use the observed two-run spread, which is an empirical resolution estimate.

| ε | Hcl/ℓ₀ at θᵦ = π/2 | ωbℓ₀/c | Absolute frequency spread |
|---:|---:|---:|---:|
| 10⁻⁶ | 18.350844 | 0.000707106 | 6.3 × 10⁻¹¹ |
| 10⁻⁴ | 13.745532 | 0.0070706266 | 6.3 × 10⁻¹² |
| 10⁻² | 9.131809 | 0.07047198475 | 6.3 × 10⁻¹³ |
| 0.1 | 6.780470 | 0.21912192394 | 2.1 × 10⁻¹³ |
| 0.5 | 5.049431 | 0.47087408924 | 2.4 × 10⁻¹³ |
| 3.5 | 2.884719 | 1.12117771661 | 4.6 × 10⁻¹⁴ |
| 3.9 | 2.772264 | 1.17479716648 | 4.3 × 10⁻¹⁴ |
| 4.5 | 2.626654 | 1.24956048444 | 4.1 × 10⁻¹⁴ |

At ε = 10⁻⁶, λb = (ωbℓ₀/c)² ≈ 4.99999 × 10⁻⁷. Its two-level spread is 8.9 × 10⁻¹⁴. Applying the fine-grid differentiation matrix to the sampled translation eigenfunction gives a maximum interior residual of 6.4 × 10⁻¹⁹ at that pressure. This is an operator residual, distinct from the root mismatch. [Raw collocation values and residuals](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/collocation.tsv) · [Figure](figures/model_m_stage1_m1.png)

**[DERIVED]** Standing waves of even and odd parity start at (1,0) and (0,k). Matching the endpoint value and derivative to cos(kξ+δₑ) and sin(kξ+δₒ) gives phases modulo π. We unwrap from the high-k branch. The two radial extents are 32 and 42 in units of ℓ₀ with relative integration tolerances 4 × 10⁻¹⁰ and 2 × 10⁻¹¹. The file has both phases and spreads at 96 momenta for each of nine preparations. Total phase is δₑ+δₒ. In the absence of a threshold resonance the thresholds here give (δₑ,δₒ) → (π/2,π). At very small ε the lowest sampled kℓ₀ = 10⁻⁴ still lies outside this asymptotic regime. For the scalar single leaflet, the odd tanh ξ threshold solution carries half weight. Applying the single-kink factorization to free waves gives δₑ = δₒ = arctan(1/k), with k in units of ℓ₀⁻¹. [Scattering atlas](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/scattering.json)

## Quantum face-pressure test

**[4+1D SUBSTRATE INPUT]** B is a continuous level-set interval. Its CP algebra is regulated at fixed spacing 1/Λ, with nearest-neighbor differences, Haar links and free normal flux. The phase reference for a heavy Wilson fermion fixes its determinant phase. The homogeneous subtraction removes the exterior at fixed (ν,ρν). The instructions set bare face tensions to zero.

**[DERIVED]** Consider the literal open-link prescription. With layer centers wⱼ = (j+η)/Λ the active set is |j+η| < HΛ/2. On a flat slice the Neumann kinetic matrix is DᵀD, where D takes adjacent differences. As long as the active set is fixed, the CP action and integration domain have no continuous H dependence at fixed fields and links. When a new layer enters, their dimension changes. The fermion can separately depend on the interior θ profile through its mass. This cannot supply the missing continuous geometric variation of the pure CP operator.

For ε = 0.5, θᵦ = π/2 and Λℓ₀ = 5, the primary classical HΛ is 25.24716. At this width and at HΛ ± 0.01, η = 0 gives 25 layers and η = 1/2 gives 26. The trace of (1+DᵀD)⁻¹ is 11.580340 or 12.027553, respectively. This positive-shift resolvent is a clean witness that the two operators differ even under an overall change of determinant normalization. Its unit diagonal is a trial spectral argument; it specifies no physical mass or gap. All 48 classical width/cutoff combinations give distinct site counts under the two registrations. The link graph defines a discrete shape difference. A smooth force on an arbitrary moving face requires a choice of cut-cell weights or an explicit continuum matching prescription. Its measured work would fix that part of the regulator. [Open-link results](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/face_cutoff.json)

**[DERIVED, conditional sensitivity]** On a variable domain, the absolute normalization of the ordered partition function affects the normal stress. A simple diagnostic is a constant factor C per active Euclidean site. In dimensionless field coordinates, both a unit-normalized constrained orientation measure and a flat measure with δ(z†z−R²) have the same normalized fixed-slab correlators. Their one-site integrals differ by πᴺR²ᴺ⁻²/Γ(N) before any common gauge-volume convention. A Haar prescription for the links alone gives no such prescription for the constrained site measure relative to the exterior. Under Z → Cˢ Z for S active sites, the extensive free-energy change per brane volume is −ℏc Λ⁵ H ln C in the large-width limit. For the finite graph replace HΛ by its layer count. The susceptibility |∂(P/V₀)/∂ ln C| is gθ(Λℓ₀)⁵, ranging from 0.003125 to 10000 on the specified grid. C was never assigned or fitted. This is a sensitivity of the absolute pressure to a matching convention. A homogeneous ordered-versus-exterior pressure measurement or a fully normalized microscopic transfer matrix would determine the extensive term. Zero face tension fixes a different term.

As a diagnostic of the distinction, at a constant *trial* mass zero a continuum complex Gaussian Neumann field has an interaction determinant factor 1−exp(−2pH) after removal of the homogeneous **ordered** volume and isolated-face factors. Integration of p³ log(1−exp(−2pH))/(8π²) gives −3ζ(5)/(64π²H⁴) in units of ℏc. The quadrature agrees with the series. The specified physical subtraction removes only the exterior. Using this residual as the full CP-plus-bag potential would discard the very pressure being tested. The local CP constraint would also require the diagonal Green function at each layer, and the Wilson determinant would require a definite face termination. No full saddle, determinant sum, phase diagram or quantum tension was inferred from this diagnostic.

## Run receipts and exceptions

The scientific jobs and rendering used `scripts/s11c_guarded_run.py --pool model-m-stage1-m1` with 2 GiB per Python job and 4 GiB and `--tasks-max 64` per serial Wolfram job. Each invocation records an unlimited runtime, a hard zero-swap limit, and its resolved command. The copied receipts include direct kernel output, limit verification, resource samples and child exit status. File hashing and final read-back are bookkeeping after the jobs exit. [Guard receipts](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/receipts)

The first Wolfram run reported zero messages. The second calculation subtracted the primitive at y = 0 and attempted a numerical check of a cancelling face residual at 35-digit precision. The kernel emitted three `N::meprec` messages and one automatic `General::stop` message. The script inspected the message list, exited 1, and was not replayed. The failed export is retained verbatim as diagnostic output. Its numerical residuals do not certify the faces to 35 digits. The closed form and numerical classical table above use the centered SymPy solution. The zero-message requirement for the complete stage failed. [Failed stdout](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/receipts/centered/stdout) · [Failed exit receipt](../../../research/pde_ledger_v3/_measurements/model_m_stage1_m1_data/receipts/centered/outcome.json)

The manifest records the first stop. There are no statistical errors for a finite-N Coulomb test, no finite-band tunneling or infinite-Z failure-control measurements, no energy-shedding table, and no induced-Einstein or limiting-speed measurement. Those stages had no admitted equilibrium to test. The new results remain uncommitted and unreviewed.
