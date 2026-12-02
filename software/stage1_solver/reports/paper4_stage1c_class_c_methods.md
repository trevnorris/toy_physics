# Paper 4 Stage 1C — fixed C1/C2 derivations and reproducibility

Base commit: `48bee99ef779e9902ba946fe47a6c0dfcb45290c`. Independent review verdict: **`REVISE`**. The prose-only B1/N1–N7 fold is uncommitted and awaits orchestrator audit; it assigns no new clearance. The six original run records and all scientific artifacts remain unchanged, with zero replays. The Stage 1B checkpoint was committed with the requested message before these runs. Neither prohibited planning/preregistration file was opened. No production state, locked paper, prior-stage artifact, status file, or force-target map was modified after that checkpoint.

## 1. Parent actions, scope, and execution

The sole physical inputs are the C1/C2 actions in the user directive. `paper4_stage1c_parent.py` implements their literal kinetic, curl, curvature and source-free quadratic expressions. The matter script differentiates the exact supplied particle, scalar, Maxwell and vacuum expressions before retaining linear geometric couplings. No reduced spectrum, Newtonian coefficient, or desired boost coefficient is an input.

Five scientific jobs cover: `tensor` (parent Hessians, gauge identities, helicities, rotations and finite differences), `foundations` (dimensions, sources, matter variations and Noether checks), `static_boost` (static Green functions and co-moving sources), `special_probes` (singular loci, photon characteristics and additional checks), and `shift` (the moving point-source shift with finite curvature terms retained). `summary` reads the first four outputs and renders the figure. The read-only packager pins all sources, configurations, inputs and outputs and embeds literal stdout, guard limits and memory peaks. Every job uses the repository guard, **2 GiB, zero swap and no deadline**. Raw quantities precede numerical-validity guards; no physics target is a pass/fail assertion.

Evolution and frequencies use substrate time t. Distinct speeds c, c₂, c_m, c_ψ and c_γ remain explicit. Fourier convention is exp[i(k·x−ωt)]. Inverse transforms use d³k/(2π)³. Mode results concern k≠0 and distinguish off-shell gauge nullity from on-shell modes and zero-frequency degeneracies. Static fields use infinite-space boundary conditions; the C1 infrared cutoff is explicitly retained. No claim of microscopic emergence, nonlinear gravitational closure, or radiative speed locking follows from this linear calculation.

## 2. Dimensions and source symmetries

**B1/N1:** the foundations registry has exactly 25 density-target rows, including `pp`, plus three kinematic rows: 28 checks in `(M,L,T,Q)`. The energy-density target is `(1,-1,-2,0)`. Twenty-seven residuals vanish. The saved `pp` residual is `[0,3,0,0]`, the expected L³ offset because L_pp has point-particle Lagrangian dimensions `[M L² T⁻²]`, rather than energy-density dimensions `[M L⁻¹ T⁻²]`. Multiplication by δ³(x−X), with dimensions L⁻³, supplies the missing density factor. The raw foundations and summary JSONs correctly retain this offset and are unchanged. The registry also explicitly checks the electric-field subtraction and N×B dimensions.

For C1, directly substituting δA_ij=∂i∂jχ and δφ_g=∂tχ gives zero variations of E, B, Ric₃ and R₃. Differentiation of the source variation with respect to χ, including the integrations by parts, gives

\[
\delta S_{\rm src}/\delta\chi
=\kappa_g(\partial_t\rho_{\rm src}+\partial_i\partial_jJ_{ij}).
\]

This is not ordinary stress-energy conservation. The dimensionally consistent test identification ρ_src=ℰ/c², J_ij=T_ij/κ_g fails this identity for explicit on-shell scalar and Maxwell plane waves; the full nonzero expressions are saved. Ordinary continuity relates a time derivative to a *single* divergence of momentum. Under localized boundary conditions the rank-2 identity also conserves the charge dipole, by integration by parts. Derivative couplings to the already invariant E, B, Ric₃ or R₃ avoid the source identity but do not supply the prescribed universal energy monopole coupling. No nonlocal source map or extra matter sector is added.

For C2, δK=δRic₃=δR₃=0. **V_EH2 is invariant as an integrated quadratic action up to a spatial divergence; it is not a pointwise invariant density.** The full Fourier Hessian annihilates all three supplied spatial gauge columns. External sources require

\[
\partial_tj_i+\partial_jT_{ij}=0.
\]

The matter fields must also transform as a scalar, a one-form, and a particle worldline under the coordinate change; transforming the metric alone while holding arbitrary external sources fixed is not an off-shell symmetry. Direct differentiation of the stated parents yields

\[
\begin{aligned}
\mathcal E_\psi&=\tfrac12\rho_\psi(\dot\psi^2+c_\psi^2|\nabla\psi|^2+\omega_\psi^2\psi^2),
&j_i^\psi&=-\rho_\psi\dot\psi\,\partial_i\psi,\\
T_{ij}^\psi&=\rho_\psi c_\psi^2\partial_i\psi\partial_j\psi+\delta_{ij}\mathcal L_{\psi,0},\\
\mathcal E_{\rm EM}&=\tfrac1{2\mu_0}(E^2/c_\gamma^2+B^2),
&\mathbf j_{\rm EM}&=\mathbf E\times\mathbf B/(\mu_0c_\gamma^2),\\
T_{ij}^{\rm EM}&=-\frac{E_iE_j/c_\gamma^2+B_iB_j}{\mu_0}+\delta_{ij}\mathcal E_{\rm EM},\\
(\mathcal E,j_i,T_{ij})_{\rm pp}
&=(m c_m^2\gamma_m,m\gamma_m w_i,m\gamma_m w_iw_j)\delta^3(\mathbf x-\mathbf X).
\end{aligned}
\]

Here γ_m=(1−w²/c_m²)^−1/2. All three couplings reproduce −ℰ n+j·N+T:h/2. The scalar momentum identity is checked off shell against its directly varied Euler expression; the EM identity is checked using potential fields, their exact Bianchi identities and the Maxwell Euler residuals. All residuals vanish. The free-particle spatial and energy identities are independently checked using the generated source weights in the co-moving calculation. Matter invariance is at the retained linear metric order, not a claim about a discarded nonlinear gravitational action.

The gravitational Hessian applied to the supplied time-gauge vector gives precisely

\[
\lambda_{\rm HL}=1,\qquad\alpha_{\rm HL}=0,\qquad c_{\rm ref}^2=c_2^2.
\]

The curvature-squared coefficients β₁,β₂ remain free even under this **linearized** extra symmetry, because δh=0 in that transformation. This does not prove nonlinear space-time diffeomorphism invariance. Spatial symmetry alone leaves **all** of `(c₂,c_ψ,c_γ,c_m,λ_HL,α_HL,β₁,β₂)` free. Universal time reparameterization of the probes additionally requires matching their energy-continuity speeds to c_ref; the equality is not dynamically selected by either parent.

## 3. Full Hessians and helicity spectra

The tensor output contains both full 7×7 and 10×10 matrices for axial and generic k, including the imaginary C1 A–φ mixing. C1 uses independent real/imaginary Fourier amplitudes before reconstructing its Hermitian kernel. No imaginary cross term is dropped. The helicity basis is

`(Axx−Ayy)/2, Axy, Axz, Ayz, (Axx+Ayy)/2, Azz`,

and the analogous basis for h. The last entry is spatial gauge-fixed only after the full matrix has been constructed. Schur complements eliminate algebraic potentials where their blocks are invertible; singular cases use the unreduced scalar block.

### C1

Define \(d_E=(3\lambda_E-1)/(\lambda_E-1)\). The reduced diagonal kernels have positive-frequency coefficients `2ρ_E`, `2ρ_E`, and `2ρ_E d_E` for the tensor doublet, vector doublet and scalar, respectively. Their roots are

\[
\begin{aligned}
\omega_2^2&=\frac{K_B(1+\gamma_B)}{\rho_E}k^2+\frac{K_{\rm Ric}}{4\rho_E}k^4,\\
\omega_1^2&=\frac{K_B}{2\rho_E}k^2,\\
\omega_0^2&=\frac{\lambda_E-1}{\rho_E(3\lambda_E-1)}
\left[K_B(1-\gamma_B)k^2+\left(2K_R+\tfrac34K_{\rm Ric}\right)k^4\right].
\end{aligned}
\]

Generically there are **five** dynamical modes: helicities ±2, ±1 and 0, with no gap. There is one off-shell gauge null direction. For nonsingular parameters all physical kinetic coefficients are positive when λ_E<1/3 or λ_E>1. With K_B>0, infrared gradient positivity further requires −1≤γ_B≤1; equality permits a vanishing k² coefficient. Nonnegative K_R,K_Ric supply nonnegative k⁴ terms. Strictly positive wave speeds require the corresponding coefficient to be nonzero. The static source kernel separately changes sign at λ_E=1; positivity of a source-free reduced kinetic form does not determine the sign of the charge interaction.

With K_B=0 the two vector coordinates have zero stiffness (ω=0); they are not helicity-1 waves. The tensor doublet has ω∝k² only if K_Ric>0. K_R alone does not stiffen the tensor doublet. The scalar has ω∝k² when its displayed curvature coefficient and kinetic factor permit it. These are zero-frequency degeneracies, not automatic new gauge symmetries.

At λ_E=1/3 the scalar block determinant loses ω dependence and the scalar is nondynamical when its potential is nonzero. At λ_E=1 the determinant is `−4ρ_E²k⁴ω²`: the scalar has a zero-frequency constrained limit, not an additional healthy propagating wave. One must not substitute this locus into the singular Schur formula or equate it to disappearance of a canonical pair. At λ_E=1/3, K_B(1−γ_B)=0, K_R=K_Ric=0, an additional trace gauge null direction appears (off-shell nullity 2; the explicit rank check uses K_B>0, γ_B=1). The displayed full blocks determine further accidental zero-stiffness limits; a dispersion root is not counted as an off-shell gauge direction.

### C2

The generic three spatial gauge directions leave a tensor doublet and one scalar. Set λ=λ_HL, α=α_HL and \(b=(8\beta_1+3\beta_2)/\Lambda_{\rm HL}^2\). Reduced kinetic coefficients are \(M_{\rm eff}^2\) and \(M_{\rm eff}^2(3\lambda-1)/(\lambda-1)\). The roots are

\[
\omega_2^2=c_2^2k^2(1+\beta_2 k^2/\Lambda_{\rm HL}^2),\qquad
\omega_0^2=c_2^2\frac{\lambda-1}{3\lambda-1}
\left[\frac{2-\alpha}{\alpha}k^2+b k^4\right].
\]

There are no helicity-1 propagating waves; transverse shifts are constraints. For the generic nonsingular scalar, positive kinetic energy and nonnegative gradients at all k require λ<1/3 or λ>1, 0<α≤2, β₂≥0, and 8β₁+3β₂≥0. The strict linear-acoustic scalar branch has 0<α<2. At α=2 its leading dispersion becomes k² in ω if b>0, and the Newtonian normalization below is singular. At finite EFT cutoff the explicit polynomials, rather than an unqualified all-k criterion, apply.

At α=0 the lapse imposes zero transverse scalar curvature for a source-free wave, leaving two tensor waves; the scalar block has no frequency pole for λ≠1. At λ=1, α≠0 its determinant is `−8 M_eff^6 α c₂² k⁴ ω²`, a zero-frequency constrained limit. At λ=1/3 the scalar has no frequency pole for generic potential parameters. At λ=1, α=0 the extra time gauge raises off-shell nullity to four, with two tensor waves. At λ=1/3, α=2, b=0 there is an additional linear trace/Weyl null direction, also giving nullity four. This is a different degeneracy, not the time-gauge symmetry above. No nonlinear stability claim is inferred from a vanishing quadratic kinetic coefficient.

## 4. C1 static sources, infrared dependence and dipoles

Parent variation gives

\[
\rho_E(1-\lambda_E)\nabla^4\phi_g=\kappa_g\rho_{\rm src}.
\]

At λ_E=1 a nonzero static monopole is inconsistent with this static equation. Otherwise the regulated Green function is

\[
G_4(r;k_{\min})=\frac{r}{4\pi^2}
\left[\frac{\sin a}{a^2}+\frac{\cos a}{a}+\operatorname{Si}(a)-\frac\pi2\right],\quad a=k_{\min}r,
\]

\[
G_4=\frac1{2\pi^2k_{\min}}-\frac r{8\pi}+\frac{k_{\min}r^2}{12\pi^2}+\cdots,
\quad
U_{12}=\frac{\kappa_g^2M_1M_2}{\rho_E(1-\lambda_E)}G_4.
\]

The `1/k_min` constant is retained in the raw potential and interaction. The separately labeled finite separation term −r/(8π) has ∇²G=−1/(4πr) and unit integrated bilaplacian flux. Like positive scalar charges have a constant repulsive force for λ_E<1, reversed for λ_E>1; neither is Newton's inverse-square point-mass law. For two neutral dipoles, the infrared-finite limit derived by differentiating the same kernel is

\[
U_{pp}(r)=\frac{\kappa_g^2}{8\pi\rho_E(1-\lambda_E)r}
\left[\mathbf p_1\cdot\mathbf p_2-(\mathbf p_1\cdot\hat r)(\mathbf p_2\cdot\hat r)\right].
\]

Its sign is orientation dependent; it is not a universal mass monopole interaction. Flat zero fields are stationary at ρ_src=0, but the φ tadpole is −κ_gρ_vac for a uniform source, so nonzero κ_gρ_vac is incompatible with that flat configuration.

## 5. C2 static fields and probe observables

Use the spatial gauge h_iz=0 for k along z, then transform the transverse scalar coefficient to isotropic spatial gauge for point-source observables. For ℰ=M c²δ³(x), the solved static kernels are

\[
\frac{\varphi_N(k)}{\mathcal E(k)}=-\frac{1-bk^2}{2M_{\rm eff}^2c_2^2k^2(2-\alpha+\alpha b k^2)},\qquad
\frac{h_{\rm iso}(k)}{\mathcal E(k)}=\frac1{M_{\rm eff}^2c_2^2k^2(2-\alpha+\alpha b k^2)},\quad N_i=0.
\]

For b=0, the isotropic spatial/lapse ratio is h_iso/(−2φ_N)=1. Normalizing both source and target rest speeds to the specified c gives

\[
G_N=\frac{c^4}{8\pi M_{\rm eff}^2c_2^2(2-\alpha)},\qquad U_{12}=-\frac{G_NM_1M_2}{r}.
\]

For a test particle with c_m≠c, multiply that U by c_m²/c². Spatial symmetry does not require equality of those speeds or select the coupling scale. Inertial particle masses in this parent are inputs, not throat-derived masses.

For 0<α<2 and b>0, define \(m_Y^2=(2-\alpha)/(\alpha b)\), \(u=G_NM/(c^2r)\). Exact partial fractions give

\[
\varphi_N=-u(1-2e^{-m_Yr}/\alpha),\qquad
h_{\rm iso}=2u(1-e^{-m_Yr}),\qquad
\frac{h_{\rm iso}}{-2\varphi_N}=\frac{1-e^{-m_Yr}}{1-2e^{-m_Yr}/\alpha}.
\]

The ratio diverges where the lapse perturbation crosses zero; this is not a singularity of both fields. In the α=0 branch the Fourier lapse instead contains a local contact term `b ℰ/(4 M_eff² c₂²)` plus the Newtonian term; it must not be obtained by dropping a distribution in a pointwise Yukawa limit. At α=2 the long-range 1/k² normalization degenerates to a biharmonic response. When m_Y²<0 there is no real decaying Yukawa solution; an oscillatory-pole boundary prescription would be needed, and none is invented. Every expression remains subject to weak-field validity outside the point source.

Direct scalar-parent variation and Maxwell Gauss elimination give, in a constant local background,

\[
(\omega+N^ik_i)^2=N^2(c_a^2\gamma^{ij}k_ik_j+\omega_\psi^2),
\]

with a=ψ for the scalar; for photons a=γ and the rest term is absent. Both photon polarization roots coincide. The explicit Maxwell Hessian check uses propagation along a principal axis of a diagonal anisotropic spatial metric and arbitrary constant shift; it includes the isotropic point-source background needed here. **N6:** the independent reviewer also confirmed the exact double photon root `(ω+N·k)²=N² c_γ² γ^{ij}k_i k_j` with an oblique shift on an anisotropic spatial metric. The supplied `E−N×B` sign is essential: reversing it separates the photon and scalar cones at first order in shift, rather than establishing their common cone. This is a review-reported check, not a new run; it does not imply splitting of the two photon polarizations. The scalar and photon characteristic metrics agree only when c_ψ=c_γ. Their shared inverse principal tensor, up to normalization, is

\[
g_a^{00}=N^{-2},\quad g_a^{0i}=-N^i/N^2,\quad
g_a^{ij}=N^iN^j/N^2-c_a^2\gamma^{ij}.
\]

At zero shift and isotropic weak strain:

\[
\frac{\omega_{\rm clock}}{\omega_\psi}=1+\varphi_N,\quad
\frac{v_\gamma}{c_\gamma}=\frac{v_\psi}{c_\psi}=1+\varphi_N-\tfrac12h_{\rm iso},\quad
n_{\rm eff}=1-\varphi_N+\tfrac12h_{\rm iso}.
\]

These are substrate-time frequencies and coordinate ray speeds derived from the assigned ADM couplings, not a modification of substrate time. For b=0, clock and ray fractional shifts are −u and −2u. At finite b the light deflection for impact parameter b_imp is

\[
\theta=\frac{4G_NM}{c^2b_{\rm imp}}
-\frac{2G_NM}{c^2}(1+2/\alpha)m_YK_1(m_Yb_{\rm imp}).
\]

The same angular result holds for the massless scalar ray in the same static field; its unperturbed speed remains c_ψ. This follows by integrating the derived index, using the line integrals of 1/r and exp(−m_Yr)/r. It is a leading weak-field calculation, not a nonlinear metric solution.

## 6. Shift field and co-moving two-body interaction

The transverse shift kernel is `M_eff² k²`. Hence

\[
N_i^T(k)=-\frac{j_i^T(k)}{M_{\rm eff}^2 k^2},\qquad
\mathbf N_{\rm spin}(\mathbf r)=-\frac{\mathbf J\times\mathbf r}{8\pi M_{\rm eff}^2r^3}.
\]

The spin convention is j=−(J×∇δ)/2, whose angular momentum integral is J. A translating point mass also has a longitudinal shift; it must be solved together with its moving lapse/spatial field, not by freezing a longitudinal current inconsistent with the constraints. **N4:** N_L and C_L below, including their finite-curvature versions, are reported in the transverse spatial gauge `h_iz=0` for axial k. The longitudinal shift is gauge-dependent and is not a gauge-independent observable. In this gauge, at b=0 define

\[
C_L=\frac{(\alpha-2)c_2^2+2\lambda c_m^2}
{2M_{\rm eff}^2c_2^2(\alpha-2)(\lambda-1)}.
\]

To first velocity order,

\[
N_i(k)=\frac{m}{k^2}\left[-\frac{(\delta_{ij}-\hat k_i\hat k_j)w_j}{M_{\rm eff}^2}+C_L\hat k_i\hat k_jw_j\right],
\]

\[
\mathbf N(\mathbf r)=\frac{m}{8\pi r}
\left[(C_L-M_{\rm eff}^{-2})\mathbf w-(C_L+M_{\rm eff}^{-2})(\mathbf w\cdot\hat r)\hat r\right].
\]

Here `M_eff^{-2}` means the reciprocal of the parameter `M_eff²`. Singular loci require a gauge/constraint treatment, not this formula. The `shift` companion also retains finite b directly in the full parent inversion and obtains

\[
C_L(k)=\frac1{M_{\rm eff}^2(\lambda-1)}
\left[\frac12-\frac{\lambda c_m^2}{c_2^2(2-\alpha+\alpha b k^2)}\right].
\]

This replaces C_L in the Fourier response above. For a decaying Yukawa branch, let C₀=C_L(0), C∞=1/[2M_eff²(λ−1)] and

\[
S(r)=-\frac{C_0r}{8\pi}
+\frac{(C_0-C_\infty)(e^{-m_Yr}-1)}{4\pi m_Y^2r}.
\]

Then the exact first-velocity-order position field is

\[
N_i(\mathbf r)=m\left[-\frac{\delta_{ij}+\hat r_i\hat r_j}{8\pi M_{\rm eff}^2r}-\partial_i\partial_j S(r)\right]w_j.
\]

The scalar generator's infrared constant is annihilated by its two derivatives; this is not a subtraction from the C1 monopole potential. Full derivative coefficients and exact zero first-order field-equation residuals are saved. Static spin is transverse and unchanged by these curvature terms. The parent-derived slow-particle coupling is m w·N; the optical frequency shift is −N·k. Expressed relative to G_N, the spin coefficient is `−G_N c₂²(2−α)/c⁴`; it is therefore linked to the same action but not fixed to a desired numerical ratio by spatial symmetry alone.

For the co-moving pair at β₁=β₂=0, the sources are generated from the exact L_pp before expanding in w. Their full equations use ω=k·w; no source coefficient is fitted. With a=α_HL and l=λ_HL, define

\[
A=\frac{2(a-2)c_2^2+3c_m^2}{c_m^4},
\]
\[
B=-\frac{(a-2)^2c_2^4(2l-1)+2(a-2)c_2^2c_m^2(3l-1)+2c_m^4(3l-1)}
{c_2^2c_m^4(a-2)(l-1)}.
\]

The emitted Fourier interaction and its position-space transform are

\[
L_{12}(k)=\frac{m_1m_2c_m^4}{2M_{\rm eff}^2c_2^2(2-a)k^2}
\left[1+A w^2+B(\mathbf w\cdot\hat k)^2\right]+O(w^4),
\]
\[
L_{12}(r)=\frac{m_1m_2c_m^4}{8\pi M_{\rm eff}^2c_2^2(2-a)r}
\left[1+(A+B/2)w^2-(B/2)(\mathbf w\cdot\hat r)^2\right]+O(w^4).
\]

All relevant helicities are retained: the TT exchange first contributes at w⁴ for these co-moving sources, the transverse-vector contribution at w² is explicitly `−m1 m2 w_perp²/(M_eff² k²)`, and the scalar block supplies the remainder. The calculation is the conservative sub-characteristic-speed expansion of the prescribed sources, not a binary evolution or nonlinear EIH derivation.

**N2:** direct algebraic substitution into these verified A,B expressions gives

\[
c_m^2=(1-\alpha_{\rm HL}/2)c_2^2
\quad\Longrightarrow\quad A=-1/c_m^2,\qquad B=+1/c_m^2
\]

for arbitrary λ_HL where the generic expressions are defined, with the removable λ_HL=1 value understood as the compatible limit. Thus the relative position coefficients on this curve are both `−1/(2c_m²)`. This is an algebraic consequence of the saved formulas, not a new computation or a dynamical selection of this parameter curve; it does not by itself establish a complete nonlinear preferred-frame theory.

**N3:** in particular, on α_HL=0 and c_m=c₂, `A=−1/c₂²` and `B=+1/c₂²` hold for arbitrary λ_HL, not only λ_HL=1. The separate time-gauge-fixed inversion at λ_HL=1 agrees exactly with this compatible limit and its generated source obeys the additional energy identity. A generic c_m mismatch cannot be forced through that time-gauge locus: it violates the identity. The scalar has no finite-frequency pole on the α_HL=0 line. Approaching it at fixed nonsingular λ_HL, the acoustic **squared** speed behaves as `c₀² ~ 2c₂²(λ_HL−1)/[(3λ_HL−1)α_HL]`; hence c₀ scales as α_HL^−1/2 on the healthy side. The divergent 1/α_HL coefficient does not resolve nonlinear behavior or strong coupling, which remain outside this linear calculation.

## 7. Vacuum stationarity, checks, and what remains open

Both zero-source gravitational parents are quadratic and stationary at zero fields. The C2 vacuum parent has first derivatives `δL/δn=−Λ_vac` and `δL/δh_ii=−Λ_vac/2`; uniform nonzero vacuum density is not stationary on the flat zero-field background. No cancellation sector or counterterm exists in these actions. C1 likewise fails flat stationarity under nonzero κ_gρ_vac.

Independent checks are saved, not encoded as desired-answer assertions:

- General-direction rotation of full Hessians: maximum errors `4.440892098500626e-16` (C1), `2.220446049250313e-16` (C2).
- Literal-parent finite-difference Hessians: maximum absolute error `8.243883353742376e-10`. Halving the already small step increases subtraction roundoff; this is reported rather than portrayed as monotonic truncation convergence.
- C1 regulated Fourier potential: maximum analytic/quadrature difference `1.4210854715202004e-14`; C2 Yukawa potential: `8.777700788442644e-16`.
- Static-functional finite-difference gradients: maximum `3.3881317890172014e-17`.
- Generic-direction full boosted solve minus its O(w²) series: `1.261623857606864e-7`, `7.883539709929721e-9`, `4.926959951134791e-10` at speed parameters `0.01,0.005,0.0025`, consistent with the unretained w⁴ term. Equation residuals remain at most `2.220446049250313e-16`.
- An independent Abel-damped angular Fourier integral for k_i k_j/k⁴ approaches `I_ij=(δ_ij−rhat_i rhat_j)/(8πr)` as damping lengths `0.04 -> 0.02` decrease. **N5:** the saved target `0.0031830988618379076` is the contraction `w_i w_j I_ij=0.4² I_xx+0.7² I_zz` at `r=2`, with rhat along z and w=(0.4,0,0.7). Since I_zz=0 in the undamped limit, it is the weighted transverse xx component `0.4²/(8π·2)`, not I_xx alone. The remaining finite-damping differences `0.00016074307411431416 -> 0.00008196969853189193` are explicit, not silently dropped from the numerical integrals.

The summary figure is a parameter illustration and saved-data check, not an observational exclusion plot. The findings establish the linear consequences and obstructions of the specified parents only. Open obligations include microscopic realization, species-independent coupling and speed selection, nonlinear completion, constrained-mode behavior beyond quadratic order, and vacuum equilibrium. None is answered by adding terms or reading the hidden evaluation criteria. Stop for orchestrator audit; the independent verdict remains `REVISE`, and no new review or commit is launched.

## 8. Review fold and evidence format

The existing independent review states its literal verdict as **`REVISE`**, based on B1's dimensional-count claim precision; it found no physics formula, sign or factor error. Its full text and exact scope, including exclusions, are embedded programmatically in the manifest with a SHA-256 hash. Restricted review lines 85–120 were not displayed or manually inspected. The fold does not broaden the review's scope: in particular, the reviewer inspected dimensional residuals rather than re-deriving every dimension row, checked the photon cone rather than the EM source triple, and did not independently derive the Abel target. No loop/radiative analysis is supplied by Stage 1C.

B1/N1 are corrected in §2; N2/N3 in §6; N4 in the shift's gauge statement; N5 in the named Abel tensor contraction; N6 in the photon-cone sign qualification. **N7:** each preserved stdout is an incremental emit-before-guard JSON-lines stream. Its final JSON object equals the corresponding measurement object after parsing; pretty-printed measurement-file bytes need not equal the last stdout line's bytes. The review packager verifies this equality for all six records and preserves their literal stdout and hashes. No scientific output, script, configuration or figure is changed or replayed.
