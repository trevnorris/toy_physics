# D1 methods — authorized canonical reduction and continuation

Base: `8c95845bae352351589b8f7888d3b8630ed8a9cf`. All results are uncommitted and await independent review. Initial foundations and partial-summary script/config/measurement/run records remain unchanged; their reports, manifest and original figure are preserved in the initial-history artifact. No prohibited note was read; no protected paper, prior stage, production state, STATUS or force map was modified. All dynamics use substrate time t.

## 1. Evidence and execution

The preserved foundations script differentiates the literal parent using local jets. Its 11 density-term dimensional residuals vanish, and ξ_Q, Λ_Q and ε_loop have their stated dimensions. Uniform rest requires μ_chem=h₀ and is insensitive to additive u₀. Its full six-coordinate Hessian gives one phonon, two transverse optical waves, one massive scalar and one optical longitudinal zero-stiffness coordinate; no helicity-2 mode. The generic-k rotation residual is `1.1102230246251565e-16`.

New runs are `classical` (failed before output because symbolic dictionary keys were not JSON strings), `classical_v2` (serialization-only correction), `loops`, `checks`, and `final_summary`. The failed source/config and literal stderr are retained. The checks script independently differentiates the optical temporal vertex and derives static Green kernels; saved-run comparisons are not scientific replays. Every job uses 2 GiB, zero swap, no deadlines. Raw values precede finite-arithmetic/geometry validity guards; no desired physics result is asserted. The manifest pins literal stdout/stderr, hashes, exit codes, limits, sampled-current peaks and kernel high-water marks.

## 2. Canonical reduction, characteristics and clock

Let A_W=D_t^Lie W, Π=μ_EM A_W, B_W=curl W (B_W is notation, not an added field). Direct Legendre transformation gives

\[
H_W=\frac{\Pi^2}{2\mu_{\rm EM}}+\frac{B_W^2}{2\varepsilon_{\rm EM}}
-v\cdot(\Pi\times B_W)+G(W\cdot v)-\nabla\cdot[\Pi(W\cdot v)].
\]

The identity residual is zero. D1 transports `dot G+div(vG)=0`; the user separately authorizes G=0. With periodic/decaying fields or the displayed boundary flux accounted for, its integrated Hamiltonian is independent of W_L to all orders. The local divergence need not vanish pointwise. This canonical reduction is not deletion of W_L from the original configuration-space kinetic term.

Each axial transverse pair has `H=Π_T²/(2μ)+W_T,z²/(2ε)−v_parallel Π_T W_T,z`. Generated canonical equations give `(ω−v_parallel k)²=k²/(με)`, identically for both polarizations. In locally frozen stationary coefficients the inverse characteristic tensors, up to positive conformal normalization, are

\[
g_a^{\mu\nu}=\begin{pmatrix}1&v^j\\v^i&v^iv^j-c_a^2\delta^{ij}\end{pmatrix},\quad a=\mathrm{ph},W,\psi.
\]

The scalar tensor is its parent Hessian. The phonon tensor follows by eliminating δρ in `L₂=−δρ(dotφ+v·gradφ)−c_s²δρ²/(2ρ)−ρ|gradφ|²/2`. The optical tensor follows from the canonical polynomial and rotational isotropy. Flow gradients are lower-order WKB terms; no principal-symbol birefringence occurs. Positive κ_Q adds κ_Qk⁴ to the phonon dispersion, precluding an exact single quadratic metric.

Global cone coincidence requires reference speeds `c_s,0=c_γ,0=c_ψ,0` and `(γ_p−1)/2=−(n_μ+n_ε)/2=n_cψ`. Cases A–C do not enforce this global density condition. Reference-speed equality alone is narrower; no independent c is identified with these speeds.

Solving the massive positive branch `ω=v·k+sqrt(c_ψ²k²+ω_ψ²)` for zero group velocity gives

\[
\mathbf k_{\rm rest}=-\frac{\omega_\psi\mathbf v}{c_\psi^2\sqrt{1-v^2/c_\psi^2}},\qquad
\omega_{\rm rest}=\omega_\psi(\rho)\sqrt{1-v^2/c_\psi^2}.
\]

The saved group-velocity residual vanishes on the subsonic branch. This is a local WKB packet held at zero substrate group velocity, not a derived bound-clock apparatus. Its leading fractional shift is `n_ωδ−v²/(2c_ψ,0²)` with δ=δρ/ρ₀.

## 3. Static flows, ensemble and core dependence

Parent variation gives `ρ₀∇²φ_flow=−σ_sink`; a flux integral fixes `φ_flow=D/(4πρ₀r)` and `v_r=−D/(4πρ₀r²)`. An independent Abel-regulated Fourier integral yields `1/(4πr)`. On shell `E_field=(1/2)∫σφ`. The pair field-energy cross term is `+D₁D₂/(4πρ₀R)`, but H includes `−∫σφ`, giving `U₁₂=−D₁D₂/(4πρ₀R)`. This is a fixed-source ensemble, with no derived mobile-mouth inertia or recoil law.

The leading density equation is `(c_s,0²−κ_Q∇²)δ=−v²/2`; at κ_Q=0, `δ=−v²/(2c_s,0²)`. For a point drain write A=(D/(4πρ₀))². The positive-κ exterior expansion is

\[
\delta=-\frac{A}{2c_{s,0}^2r^4}
\left(1+12\frac{\xi_Q^2}{r^2}+360\frac{\xi_Q^4}{r^4}+\cdots\right)
+C\frac{e^{-r/\xi_Q}}r.
\]

Successive radial Laplacians of r⁻⁴ give the particular coefficients. The literal point-core convolution is not locally integrable. With a *formal* lower radius a,

\[
\delta_a(r)=-\frac{A}{4\kappa_Qmr}\int_a^\infty
\frac{e^{-m|r-r'|}-e^{-m(r+r')}}{r'^3}\,dr',\quad m=\xi_Q^{-1},
\qquad\delta_a\sim-\frac{Ae^{-r/\xi_Q}}{2\kappa_Qra}.
\]

The saved cutoff scan diagnoses this divergence; no physical core or value of C is assigned. The weak-flow expansion also fails near an ideal point sink.

For prescribed `v_r=−sqrt(2α_v/r)`, the required reference-density intake is `σ_req=(3/2)ρ₀sqrt(2α_v)r⁻³/²`, and `δ=−α_v/(c_s,0²r)` at κ_Q=0. This is distributed uptake, not a compact drain. Density corrections change intake at higher weak-flow order. The bounded positive-κ *linear* solution is `δ=−α_v(1−e^{-r/ξ_Q})/(c_s,0²r)`; its exterior operator residual is zero. This does not make the prescribed velocity weak at r→0.

## 4. Rays and numerical checks

For `v²=A r^{-m}` and `c_a=c_a,0(1+n_aδ)`, expand the characteristic travel time:

\[
c_{a,0}dt/dl=1-v\cdot\hat n/c_{a,0}+v^2/(2c_{a,0}^2)
+(v\cdot\hat n)^2/(2c_{a,0}^2)-n_a\delta+O(v^3).
\]

The first-order irrotational term is an endpoint term. Symbolic straight-path integration and impact-parameter differentiation give inward signed bending

\[
\theta_{m=4}=\frac{3\pi A}{16b_{\rm imp}^4c_{a,0}^2}
\left(5+4n_a\frac{c_{a,0}^2}{c_{s,0}^2}\right),\qquad
\theta_{m=1}=\frac{A}{b_{\rm imp}}\left(\frac2{c_{a,0}^2}+\frac{n_a}{c_{s,0}^2}\right).
\]

For phonons n_a=(γ_p−1)/2; for optics n_a=n_c. On square-root inflow A=2α_v, giving `θ_ph=(γ_p+3)α_v/(c_s,0²b_imp)` and `θ_W=2α_v[2/c_γ,0²+n_c/c_s,0²]/b_imp`. The clock shifts are `−A[n_ω/c_s,0²+1/c_ψ,0²]/(2r⁴)` for the point drain and `−α_v[n_ω/c_s,0²+1/c_ψ,0²]/r` for square-root inflow. At positive κ, substitute the corresponding density response into the general clock formula. Ray benchmarks use κ=0 for both sectors.

DOP853 evolves `H_ray=v·k+c_a(r)|k|` directly. At b=1 and c_s,0=c_a,0=1, it compares A=0.002 and 0.0005, n_a=±0.5, and extents 400 and 800. Initial group direction is horizontal and H_ray=1. Quartering A reduces fractional analytic offsets by factors 0.2474–0.2499. These are higher-order effects of the tested weak-background continuation, not physical PN coefficients. Maximum Hamiltonian drift is `8.968381592922015e-13`; both endpoint and strength controls are saved.

## 5. Matter and optical backreaction

The preserved parent derivatives give the Bernoulli source (primes are density derivatives)

\[
S_\rho=\tfrac12\mu'_{\rm EM}|D_t^{\rm Lie}W|^2+
\frac{\varepsilon'_{\rm EM}}{2\varepsilon_{\rm EM}^2}|\nabla\times W|^2
+\tfrac12\rho'_\psi(D_t\psi)^2-\tfrac12(\rho_\psi c_\psi^2)'|\nabla\psi|^2
-\tfrac12(\rho_\psi\omega_\psi^2)'\psi^2.
\]

Continuity is `dotρ+div(ρv)=−σ_sink+div j_mat`, with `j_mat,i=ρ_ψ(D_tψ)∂iψ+Π_j∂iW_j−∂j(W_iΠ_j)`. For `S_ρ=S₀δ³(x)`, residue-derived Green inversion gives `δρ=ρ₀S₀e^{-r/ξ_Q}/(4πκ_Qr)` or the κ=0 contact response `ρ₀S₀δ³(x)/c_s,0²`; [S₀]=L⁵/T². A point current `j_mat=pδ³(x)` gives `δφ=(p·r)/(4πρ₀r³)`. A steady spin current `−(J×grad δ³)/2` is divergence-free and gives δφ=0 with decaying boundaries. Single-valued `v=gradφ` cannot generate curl; no vortex sector is added.

## 6. One-loop parent expansion and residues

Momenta are normalized to the positive-κ reference Λ_Q; velocities to c_s,0. Canonical probe normalization removes ρ_ψ,0 or μ_EM,0 from the free kinetic term. Here c means the relevant *ratio* c_ψ,0/c_s,0 or c_γ,0/c_s,0, not an imposed common physical speed. At γ_p=2,

\[
H_{\rm ph}=\tfrac12(1+\delta)|\nabla\phi|^2+\tfrac12\delta^2
+\frac{\kappa|\nabla\delta|^2}{2(1+\delta)},\quad L_{\rm sympl}=-\delta\dot\phi.
\]

The scalar parent is Legendre transformed symbolically. Together with the verified optical reduction it gives

\[
H_\psi=\tfrac12(1+\delta)^{-n_{\rho_\psi}}p^2+
\tfrac12c^2(1+\delta)^{n_{\rho_\psi}+2n_{c_\psi}}|\nabla\psi|^2-pv\cdot\nabla\psi,
\]
\[
H_W=\tfrac12(1+\delta)^{-n_\mu}\Pi_T^2+
\tfrac12c^2(1+\delta)^{-n_\varepsilon}|\nabla\times W_T|^2-v\cdot(\Pi_T\times\nabla\times W_T).
\]

Both are expanded to second order in phonon fields. All requested cases have spatial exponent b=0, and kinetic exponent a=0 (A,C) or 1 (B). The generated density vertices are `−aδp²/2` and `a(a+1)δ²p²/4`; general-exponent expressions are emitted before specialization. Both advection vertices are retained.

The Euclidean covariances follow by inverting the quadratic Hamiltonians plus canonical symplectic terms. With `exp(iντ)`, E=q√(1+κq²), e=cq,

\[
G_{\rm ph}(\nu,q)=\frac1{\nu^2+E^2}\begin{pmatrix}q^2&\nu\\-\nu&E^2/q^2\end{pmatrix},\qquad
G_{p,\psi}(-\nu,q)=\frac1{\nu^2+e^2}\begin{pmatrix}e^2&\nu\\-\nu&1\end{pmatrix}.
\]

Optical covariances additionally carry P_T(q). Parent differentiation gives external-p vertex `−aδp_int−q²φψ_int`; an independent optical differentiation verifies its projector counterpart. Full azimuthal dependence is retained: `q_x=q√(1−z²)cos φ_q`, q_y similarly. Azimuthal optical weights are (1+z²)/2, scalar spatial weight z²; solid-angle weights are 2/3 for optical p, 2/3 for optical gradient, and 1/3 for scalar gradient.

The exact frequency integrands are

\[
I_\nu=\frac{q^2(E^2+a^2e^2+2a\nu^2)}{(\nu^2+E^2)(\nu^2+e^2)},\quad
K_\nu=\frac{E^2e^2}{(\nu^2+E^2)(\nu^2+e^2)},\quad
T_\nu=\frac{a(a+1)q^2}{2(\nu^2+E^2)}.
\]

Upper-half-plane residues with dν/(2π) produce

\[
I=\frac{q^2(E+ae)^2}{2Ee(E+e)},\quad K=\frac{Ee}{2(E+e)},\quad T=\frac{a(a+1)q^2}{4E}.
\]

Below I,K,T denote their radial integrals with q²dq/(2π²), 0≤q≤Q. Exchange has the negative cumulant sign; the quartic tadpole is positive:

\[
\delta\Gamma_{pp}^\psi=T-I,\quad\delta\Gamma_{qq}^\psi/k^2=-K/3,\qquad
\delta\Gamma_{\Pi\Pi}^W=T-2I/3,\quad\delta\Gamma_{WW}^W/k^2=-2K/3.
\]

For `Γ=(1+δZ_ω)ν_ext²+c²(1+δZ_k)k_ext²`, `δZ_ω=−δΓ_pp`, `δZ_k=δΓ_qq/(c²k²)`, and `δc/c=(δZ_k−δZ_ω)/2`. All coefficients are emitted. At this derivative order external p already counts as one derivative and each external coordinate vertex carries a spatial derivative; additional frequency derivatives or mixed terms enter beyond this order.

Coefficients multiply `ε_loop=ℏΛ_Q⁴/(ρ₀c_s,0)`. Radial Gauss–Legendre orders 64 and 128 are compared; direct 2D frequency/radial quadrature uses 128 and 256 frequency nodes with `ν=√(Ee)tan(πt/2)`, both frequency signs and no frequency cutoff. Maximum residue/direct absolute difference: `1.1368683772161603e-13`. Maximum coefficient refinement change: `2.6147972675971687e-12`. Parent density-vertex finite differences at 0.001 and 0.0005 approach the symbolic derivatives. κ=0 controls retain positive-κ reference units before switching dispersion off; κ=0 itself is not assigned a healing length.

For a=0, I=K/c² and optical/scalar speed shifts coincide at this order despite different Z coefficients. Density fluctuations split them for a=1. Symbolic UV limits give common leading shift `−ε_loop Q⁴/(24π²c)` and Case B difference `+ε_loop Q³/(36π²)`. These are not regulator-independent predictions. Perturbativity requires all ε_loop-weighted corrections to be small. No counterterm is added.

## 7. Unprojected diagnostic and background ensemble

The original three-component theory's zero-frequency internal longitudinal W vertex is proportional to `ω_ext(q·p)(k·W_ext)/|p|`, q=−k−p. Its nonzero square multiplies `P_L/(μν²)` and a finite phonon covariance, giving unregulated `∫dν/ν²` for longitudinal external components at finite ω,k. The example squared tensor has zz entry `29929/412500`. The singular tensor is proportional to `ω_ext² k_i k_j`; its transverse contraction is exactly zero. This fourth-derivative longitudinal singularity is not a divergence of, or subtraction from, the leading transverse coefficients. No ad-hoc IR regulator is assigned.

Tables give 1PI coefficients at specified background density. Phonon zero-point energy also shifts equilibrium when classical μ_chem=h₀ is held fixed: differentiating `sqrt(rho q²+κq⁴)/2` gives `δrho/rho=−ε_loop∫q²dq/(2π²) q²/(4E)`. That raw term and the additional `n_c δrho/rho` speed shift are emitted separately. It adds the same background shift to both sectors in the requested cases and does not change their difference. It is neither silently subtracted nor double-counted. Other-sector vacuum loops and a fully radiatively self-consistent medium are outside this phonon-loop calculation.

## 8. Preservation and limits

Initial foundations/partial-summary outputs are intact; their stop text is historical following the user's canonical-subspace authorization. The initial figure is archived as `paper4_stage1d_class_d_initial.png`; the requested filename holds the inspected continuation figure. Initial manifest, reports and guard records remain embedded in the history artifact. The packager checks all 26 Stage 1C and 35 Stage 1B artifact hashes.

The ideal positive-κ point-drain density is reported as divergent rather than completed by a core prescription. Other requested results are supplied within weak-flow, local-WKB and leading one-loop regimes. No nonlinear gravitational theory, microscopic throat, free-fall mass relation, all-orders speed locking or clearance verdict is claimed. Stop for orchestrator audit and independent review; no commit.
