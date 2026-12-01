# Unified 1PN Stage 1 — Option A methods and scope

**Base ba1431e7; uncommitted prose review fold.** The fresh independent Stage 2 verdict is **REVISE**; its exact scope and B1–B2/N1–N9 disposition are in [Stage 2 methods §1](unified_1pn_stage2_methods.md#1-what-the-review-author-said-and-what-changed). It confirms 14/−16 and closes the earlier pole dispute, while requiring the S1 wiring and finite-source arrival corrections below. The earlier Stage 1 B1–B3/N1–N8 labels remain identified as historical findings. All 19 computational runs, scripts, configs, raw measurements and run records are unchanged and were not replayed. [Findings](unified_1pn_stage1_discriminators.md) · [immutable historical manifest](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage1_discriminators.json) · [compact measured summaries](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage1_summary.json). Historical report-input hashes remain pinned; revised prose receives separate current artifact hashes. No new clearance is issued; stop for orchestrator audit.

## 1. Conventions and reproducibility

All evolution uses substrate time \(t\). No proper-time factor rescales a substrate ODE/PDE. Operational clock frequencies are separately evaluated under declared matter laws. \(c_s,c_\gamma,c_w,c_{\rm gw},c\) remain separate; setting several to 1 is an explicit control.

The new gravitational \(\phi\) has dimensions \(L^2/T^2\), unlike Paper 1's velocity potential \(\phi_{\rm flow}\), \(L^2/T\). A ram-pressure conversion \(\delta\phi_{\rm flow}\propto(\delta P/\rho_3)t_{\rm conv}\) requires an independently fixed conversion time. Bernoulli pressure does not supply it.

Paper 2's canonical dictionary remains authoritative: \(C_{\rm push},C_{\rm curl3},C_{\rm curl4},\mathcal C,H_{\rm slab},H_{\rm EM},I_{b4},D_{\rm mass},D_{\rm EM},\gamma_b,Q_d,Q_4,q_e,\mu_{\rm EM},\mu_{\rm el}\) are distinct. No new 2-face or \(\rho_3=\rho_4H_0\) calibration is claimed. These are effective 3D models, not an unreported 4D throat calculation. Both paper trees, R4 step 10 and blind R3 are untouched.

Every completed numerical/CAS/reduction job used scripts/s11c_guarded_run.py with zero swap and no deadline. Algebra/ODE/reduction caps were 2 GiB; the Stage 1 wave cap was 8 GiB. Explicit input/output configurations and raw-before-guard observables are saved. Only numerical validity/conservation checks cause failure; no desired physical result is an acceptance test. Independent Stage 1 and Stage 2 reviews have occurred. This prose-only fold and read-only manifest refresh await orchestrator audit; local metadata validation is not a new review.

## 2. S1/S2 action reduction and live dynamics

In substrate-time normalization,
\[
L_\phi={1\over8\pi G}\int[\dot\phi^2/c_s^2-|\nabla\phi|^2]d^3x,
\qquad \Omega=1+\phi/c^2.
\]
S1 has \(c_s=c\) and point action \(-\sum mc^2\Omega(X)\sqrt{1-v^2/c^2}\), the point limit of universal \(S_m[\psi,\Omega^2\eta]\). Factors of \(c\) in the covariant volume convention are converted consistently to \(dt\,d^3x\). S2 has the specified coupling \(-\sum m[1+\kappa_{\rm sub}v^2/(2c^2)]\phi\). At \(\kappa_{\rm sub}=-1\), it agrees with S1 **through 1PN**, not at all velocity orders.

The conservative near-zone expansion is
\[
(k^2-\omega^2/c_s^2)^{-1}=k^{-2}+\omega^2/(c_s^2k^4)+\cdots,\quad
\mathcal F^{-1}k^{-4}=-r/(8\pi),\quad
-\partial_i\partial_j\mathcal F^{-1}k^{-4}
={\delta_{ij}-n_i n_j\over8\pi r}.
\]
After cross terms and the on-shell half factor, the **supplied/hand-derived Stage 1 pair action** is as follows. Stage 1 `algebra.py:17–20` encoded the pair expression, coefficients and averaging formula as typed inputs; its live orbits tested those inputs, not their field derivation. The [Stage 2 derivation](../tools/unified_1pn_stage2_derivations.py) symbolically eliminates the S2 field kernel, differentiates the inverse biharmonic Green function, and performs general Delaunay averaging. Its S1 side is an **identity between typed weights**: `scalar_charge` is derived and printed but not fed into `S1pair` at lines 39–40; A uses typed `free4`, and D=0 is supplied. The weight 1−v²/(2c²), D=0, `S2_minus_S1=0` and S1=−1/6 are correct by hand and independent review, but not a wired derivation from the S1 parent action. All computational files remain unchanged.
\[
L=\sum_a\left({m_av_a^2\over2}+{m_av_a^4\over8c^2}\right)
+{Gm_1m_2\over r}\left[1+{\kappa_{\rm sub}(v_1^2+v_2^2)\over2c^2}
+{\mathbf v_1\cdot\mathbf v_2-(\mathbf n\cdot\mathbf v_1)(\mathbf n\cdot\mathbf v_2)\over2c_s^2}\right].
\]
Point self terms are absorbed into specified isolated masses. Radiation is outside this conservative truncation; no free \(G^2/r^2\) term is added.

For \(\nu=m_1m_2/M^2\), relative coefficients are
\[
A=(1-3\nu)/8,\quad B=[\kappa_{\rm sub}(1-2\nu)-\nu c^2/c_s^2]/2,
\quad C=\nu c^2/(2c_s^2),\quad D=0,\qquad
{\Delta\varpi\over\Delta\varpi_{\rm GR}}={4A+2B+C+D\over3}.
\]
The general relative Hamiltonian contains \(-D(GM)^2\mu/(r^2c^2)\). Only the S models set \(D=0\); their metric S1 representative has \(\beta_{\rm PPN}=1/2\). T2 and T3 require the displayed D term (N8).
S1 gives \(-1/6\). Its static metric has \(\gamma_{\rm PPN}=-1,\beta_{\rm PPN}=1/2\); Maxwell conformal invariance gives zero scalar-only deflection. At \(\kappa_{\rm sub}=5/2\), the test-mass ratio is 1 but the \(\nu=0.16\) ratio is 0.6266666666666667. Matching one test-body orbit does not repair unequal-mass dynamics. The inherited monopole factor \((2\zeta-\kappa_{\rm sub})^2\) is emitted separately, not identified as a complete new binary-flux derivation.

### Closed stresses and preferred frame

For a stationary closed system, integrating \(\partial_i(x_jT^{ik})\) yields \(\int T^{jk}=0\). The universal trace therefore includes internal kinetic and EM-binding energy when all supports/fields are included. In the Coulomb example \(2K_{\rm int}+U_E=0\), the trace and energy have the same \(K_{\rm int}+U_E\) shift. External supports require boundary tractions. An open drain subsystem cannot simply omit reservoir momentum. The equal-substrate-time integrated trace transforms as \(1/\gamma\), while total energy grows as \(\gamma\): scalar \(\kappa=-1\) versus energy coefficient \(+1\). A tensor source also has momentum/stress components and is not one scalar charge.

S2's point mass can be assigned a binding-inclusive value, but an internal EM/support completion for \(\kappa_{\rm sub}\ne-1\) is not derived. Its pre-support kinetic source difference is \((\kappa_{\rm sub}-1)K_{\rm int}/c^2\); this alone is not a closed-composite WEP prediction.

Set \(\delta=(m_2-m_1)/M,\chi=c^2/c_s^2\), \(v_1=w+(m_2/M)v\), \(v_2=w-(m_1/M)v\). Subtracting S1 and rest-frame terms gives
\[
\Delta L_w={Gm_1m_2\over rc^2}
\left\{(\kappa_{\rm sub}+1)(w^2+\delta\,w\cdot v)
+{\chi-1\over2}[w^2-(n\cdot w)^2+
\delta(w\cdot v-(n\cdot w)(n\cdot v))]\right\}.
\]
Changing \(\kappa\) creates preferred-frame action terms; changing \(c_s/c\) independently creates anisotropy. For \(w/c=0.00123\), S1-subtracted perpendicular initial acceleration shifts at \(\kappa=0,1,2,2.5\) are \(1.5090475663503966\,10^{-6}\), \(3.025652921651023\,10^{-6}\), \(4.549835278644387\,10^{-6}\), \(5.314773838027698\,10^{-6}\). At \(\kappa=-1,c_s/c=1.2\), the shift is \(-2.3008032601357087\,10^{-7}\). These are coordinate preparations, not measured PPN parameters.

[Shao–Wex](https://arxiv.org/abs/1209.4503) constrain strong-field \(\hat\alpha_1\); [Shao et al.](https://arxiv.org/abs/1307.2552) give \(|\hat\alpha_2|<1.6\,10^{-9}\). The saved \(\alpha w^2\) scales contextualize the effects but do not translate non-metric S2 into a pulsar/solar timing likelihood. The covariant S1 coordinate boost effect is explicitly subtracted.

### Numerical preparations

The canonical Hamiltonian is \(H=H_N-L_{1PN}(v_a=p_a/m_a)\). Exact integration of this truncated Hamiltonian retains higher-order iteration effects. DOP853 evolves relative position, body momentum and the second body's position at constant total canonical momentum. Energy and \(J=r\times p_1+X_2\times P\) are monitored. Pericenter is the event \(r\cdot\dot r=0\); no precession force is fitted.

Primary masses are (0.2,0.8), \(G=c=1,a=400,e=0.2\), eight periods, maximum steps period/256 and /512 with tightened tolerances. Newtonian initial velocities are converted to 1PN canonical momenta. Osculating eccentricity is a coordinate diagnostic; identical-coordinate boosts are not full Lorentz-transformed observations. Separate \(a=1600\) controls test finite-strength offsets without replaying a completed preparation.

The weaker-field S1, EH and naive β=0 ratios are −0.16658852260386978, 1.002975712714162 and 1.3391477298045509. Relative to their leading comparators, the offsets **scale by factors** 0.25026738137038296, **0.2464662238135091** and 0.24472543345343986 (each approximately 1/4) when **1/a is quartered** (B3). These are formulation-dependent 1PN-truncation artifacts, not physical 2PN predictions: the reviewer reports approximately −1.7% for the Lagrangian-truncated EH evolution at a=400, versus this package's +1.2% Hamiltonian-truncated offset. Both approach the leading result with O(1/a) error (N5); the review calculation was not rerun. See the [strength reduction](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage1_strength_summary.json).

The elastic toy has unit total mass, reduced mass 1/4, frequency \(c_w/L_{\rm th}\), \(c_w=0.8,L_{\rm th}=1\), and fixed impulse 0.001. A sin² push acts on one end for 0.5 or 20 crossing times; work uses that endpoint's velocity. Stored post-push energies are \(4.959309031066526\,10^{-7}\) and \(1.774428264062909\,10^{-11}\); peak compressions are 0.0024898038474009824 and 0.0002569623886451833. This Newtonian toy measures stored energy. **\(\Delta M=\Delta E_{\rm ring}/c^2\) requires the additional closed relativistic stress completion; it was not independently measured by this spring experiment.**

## 3. Clocks, thickness and force cost

The inherited guide law is \(n^2=1-2\alpha_H+2\alpha_H/h\), \(h=H_{\rm slab}/H_0\), \(\alpha_H=0.2654091996458332\). For fixed charge and ℏ, all five leading constitutive exponents are needed:
\[
n_\varepsilon=n_\mu=-\alpha_H,\quad n_L=n_{R_g}=\alpha_H/2,\quad n_m=-3\alpha_H/2.
\]
Then \(n_{a_0}=n_\varepsilon-n_m=\alpha_H/2\) and \(n_{E_{\rm rest}}=n_m+2\alpha_H=\alpha_H/2\). Since \(\delta\ln H=-2u/\alpha_H\), coordinate quantities obey \(m/m_0=1+3u,a_0/a_{0,0}=1-u,\omega/\omega_0=1-u\), matching isotropic GR at this order. Coordinate mass is the substrate-time kinetic coefficient, not locally measured invariant rest mass. Impedance matching alone is insufficient.

With unmatched inertia loading and fixed static \(\varepsilon\), mass and rulers, \(d\ln\alpha_{\rm em}/d(\Phi/c^2)=-2\); the atomic clock is unchanged while cavity/throat slopes approach 2. Co-scaling sets the leading fine-structure slope to zero. [Lange et al.](https://arxiv.org/abs/2010.06620) measure a **potential slope** \(14(11)\,10^{-9}\). Across the separately supplied annual potential interval \(3.3\,10^{-10}\), unmatched loading predicts an **absolute drift** \(-6.6\,10^{-10}\). Compare slopes to slopes, or multiply both by that interval. The Bohr clock is an external semiclassical ansatz, not an atomic derivation from throats.

The slab functional gives
\[
-T_H\nabla^2H+V'(H)+\lambda_H\rho_{\rm matter}/H=0,\quad
\ell_H=\sqrt{T_H/K_{\rm ord}},\quad
\lambda_H={8\pi GT_HH_0^2\over\alpha_Hc^2}.
\]
**Stage 1 B1:** the preserved typed string in `unified_1pn_stage1_algebra.py:47` omitted 4π. It is historical evidence, not corrected executable code. The emitted force ratio already used the correct normalization (4/α_H² ≈ 56.784). Stage 2 starts from the **stated linearized Euler–Lagrange equation**, not symbolic variation of the functional, and solves the point-source flux and optical conditions for the coefficient. Independent review confirms the result by hand.
The last relation fixes the linear monopole optical amplitude. The same source energy gives attractive force fraction \(4\beta_{\rm tension}/\alpha_H^2\), with \(\beta_{\rm tension}=4\pi GT_HH_0^2/c^4\). Quadratic \(V\) selects thickness but screens; positive quartic \(V\) has \(K_{\rm ord}=0\) and a nonlinear minimum, but nonlinear response; flat \(V\) leaves no uniquely selected thickness. Raw range scans cover 1–1000 AU. A Cassini translation needs total force/metric response: adding this attraction without extra light response gives \(\gamma_{\rm eff}-1=-2f_{\rm scalar}/(1+f_{\rm scalar})\), not a model-independent tension bound.

A 2PN index match needs \(\beta_1=2/\alpha_H,\beta_2=4/\alpha_H^2-15/(4\alpha_H)\). Linear thinning instead gives index coefficient 13.071067639470192 versus 7/4. The declared positive completion
\[
h_{\rm global}=(1+c_1u)^{-p},\qquad
p={\beta_1^2\over2\beta_2-\beta_1^2},\quad c_1=\beta_1/p
\]
is positive for finite \(u\ge0\), tending to zero only at infinity. It is **not derived from the chosen \(V(H)\)**. Nonlinear cross terms defeat additive two-source thickness superposition. The plotted linear extrapolation is clipped at zero to display its pinch.

With additional assumptions \(C_{\rm push}/D_{\rm mass}=1\), \(D_{\rm mass}/M=\sqrt{4\pi\rho_3G}\), one has \(L_{\rm med}=c/\sqrt{4\pi G\rho_3}\). A supplied budget \((v_{\rm flow}/c)^2<q_{\rm tol}u^2\) requires \(\rho_3>c^2/(4\pi Gr^2q_{\rm tol})\). The saved values at 0.387,1,5.2 AU and \(q_{\rm tol}=1,0.01\) are conditional density floors, not measured exclusions.

Live rays evolve \(H_{\rm ray}=c|p|/n\) in \(t\), at \(b/r_s=100,200,400\), endpoints \(x=\pm50b\), with half-step controls. Full path delay includes geometry; a separate straight-path integral tests leading Shapiro delay. Unmatched/co-scaled media share their ray index and differ in clock laws. Five-exponent tuning is local 1PN; higher-order finite-\(u\) clock differences remain visible.

## 4. Tensor constraints, nonlinear controls, hybrid bounds

T1's orthonormal STF divergence Gram matrix is diag(0,0,1/2,1/2,2/3). Its speeds squared are \(K_Q/\rho_Q,(K_Q+K_{\rm div}/2)/\rho_Q,(K_Q+2K_{\rm div}/3)/\rho_Q\), with degeneracies 2,2,1. Positive coefficients give healthy gapless modes. Static pressureless dust has \(T_{ij}=0\), so no Newton force is sourced. No auxiliary scalar was added.

T2 imposes metric kinetic ratios and universal matter coupling. Gauge symmetry plus constraints leaves two physical helicities. Constrained potentials are not independent radiative modes; this does not make every source-dependent scalar/vector field instantaneous in every gauge. In isotropic notation \(A=1-u,B=1+u,n=B/A=1+2u,m_{\rm coord}=B^2/A=1+3u\). Equal relative \(\varepsilon,\mu=n\) preserve impedance and \(\alpha_{\rm em}\). Curling the rotational metric potential gives
\[
\boldsymbol\Omega_{\rm LT}={G\over c^2r^3}[3n(J\cdot n)-J].
\]
The same stipulated universal \(G\) is used; no new normalization is fitted to this curl.

**B2:** Stage 1 differentiated **supplied/literature-reduced actions** (`tensor.py:19–26`), using [Álvarez et al.](https://arxiv.org/abs/hep-th/0606019) and [Hinterbichler](https://arxiv.org/abs/1105.3735). Those were not unreduced four-dimensional FORM derivations. The typed ΔL_w payload in `response.py:12` likewise preceded its numerical differentiation. Stage 2 independently constructs all ten tensor components and the full scalar/vector Fourier Hessians, and derives ΔL_w by velocity substitution. The preserved Stage 1 reduced-action findings are:

- **Massless kinetic detuning:** at TDiff vector tuning, \(a=1,b=1+\epsilon\), the reduced trace action is \(-\epsilon(\partial h)^2/4\) in signature +---. Positive ε is ghostly; negative ε is a healthy extra scalar, still failing the two-mode requirement. At zero it disappears. The separate vector detuning control has Hessian (1,−1).
- **Massive mass-term detuning:** retaining FP kinetic ratios, \(m_2^2\ne m_1^2\) makes the trace/lapse algebraic instead of a multiplier. At \(k=m_1=1\), detuned scalar Hessian eigenvalues are +1/4,−1/4; exact tuning imposes a constraint removing the negative direction.
- **vDVZ:** healthy massive exchange has trace weight −1/3 versus −1/2. Newton calibration gives photon amplitude 3/4 and \(\gamma=1/2\) as mass tends to zero. This is not a ghost test; no Vainshtein calculation was added.

**Stage 1 N6, adjudicated by Stage 2 review N1:** with \(\mathcal L_m=-(m_1^2h_{\mu\nu}h^{\mu\nu}-m_2^2h^2)/4\), the tensor mass is m₁. The fresh independent generic-k ten-component calculation confirms extra poles **14** at m₂²=0.9 (heavy ghost) and **−16** at m₂²=1.1 (tachyonic ghost), for k=m₁=1. The ordinary pole ω²=k²+m₁²=2 has multiplicity five. Both extra poles have negative trace-source residue. In the script's p=(hxx+hyy)/2 projection, the ordinary scalar residue is +1/3 and the extra −1/3. The earlier review's **39.97/−49.98 were wrong for this action**; that dispute is closed. A kinetic Hessian alone never specifies pole location. No raw result is overwritten.

T2_EH explicitly adopts [Einstein–Hilbert/Deser nonlinear completion](https://arxiv.org/abs/gr-qc/0411023). Its standard EIH action is a declared control, not a new microscopic derivation or a consequence of linear helicity counting. Write
\[
L_{\rm pair}={Gm_1m_2\over r}[1+(a(v_1^2+v_2^2)+b\,v_1v_2+c_n(nv_1)(nv_2))/c^2]
+d\,{G^2m_1m_2M\over r^2c^2}.
\]
EH has \((a,b,c_n,d)=(3/2,-7/2,-1/2,-1/2)\). A naive β=0 control instead has \(d=+1/2\); it is not uniquely implied by quadratic FP. Leading perihelion ratios are 1 and 4/3. Universal coupling, protected constraints, nonlinear self-coupling and \(c_{\rm gw}/c_\gamma\) locking to \(10^{-15}\) remain distinct substrate obligations.

### T3a and T3b must remain separate

The live T3b control declares Einstein-frame EH plus a canonical scalar with \(A(\varphi)=1+\alpha_0\varphi\), \(\alpha_0^2=f/(1-f)\). Thus \(\beta_0=-\alpha_0^2,\gamma=1-2f,\beta=1-f^2/2\); pair coefficients are \((3/2-2f,-7/2+4f,-1/2,-(1-f^2)/2)\), and the leading apsidal ratio is \(1-4f/3+f^2/6\). This connects EH to S1, but other curvature of \(A\) changes β. The choice is not fixed by \(f\) alone. See the [universal scalar–tensor framework](https://arxiv.org/abs/gr-qc/9506063).

Bounds define \(f\) as the unscreened fraction, calibrate \(G_N\) by one solar force measurement at 1 AU, and keep point versus uniform-sphere screening distinct. For a sphere,
\[
A(r,\ell)={3(x\cosh x-\sinh x)\over x^3}(1+y)e^{-y},
\quad x=R/\ell,\ y=r/\ell,\quad f_{\rm eff}={fA\over1-f+fA}.
\]

- [MICROSCOPE](https://arxiv.org/abs/2209.15487): use η = −1.5 ±2.3(stat) ±1.5(syst), in \(10^{-15}\), and the declared conservative envelope \(|{\rm mean}|+1.96\,{\rm hypot}(\sigma_{\rm stat},\sigma_{\rm syst})\). The inherited approximate composition contrast is \(\Delta e_{\rm EM}=0.002\); it is not a measured MICROSCOPE charge. T3a has missing-binding coefficient \(-f_{\rm eff}\); stationary closed-stress T3b does not. Earth is a uniform sphere, altitude 710 km.
- [Cassini](https://doi.org/10.1038/nature01997): \(\gamma-1=(2.1\pm2.3)10^{-5}\). Under the stated single-scale calibration, conformal scalar light invariance gives \(\gamma_{\rm apparent}-1=-2fA_{\rm cal}/(1-f+fA_{\rm cal})\). This finite-range template is not a refitted radio-link/planetary exclusion.
- [Eöt-Wash 2020](https://arxiv.org/abs/2002.11761): Figure 5's boundary is extracted from published vector paths. The plotted \(|\alpha_Y|=1\) crossing is 38.43953159739407 μm versus the published 38.6 μm, reflecting plot precision. Use \(\alpha_Y=f/(1-f)\) relative to long-distance tensor \(G\). Apparatus geometry is already in the published curve; T3a composition corrections are not separately fitted. Older curves are retained separately.
- [B1913+16](https://arxiv.org/abs/1606.02744): the published 0.9983±0.0016 decay ratio supplies a positive-excess budget. Saved curves are **single-frequency monopole sensitivity templates at ω**, \(P_{\rm extra}/P_{\rm GR}=f A_{\rm binary}\sqrt{1-c^2/(\omega^2\ell^2)}\), for coefficients 0.001,0.0147,1. Dipole and quadrupole threshold powers are 3/2 and 5/2 (N7). The inherited fixed-drop 0.0147 is not a prediction for T3b neutron stars. Stage 2 replaces the one-frequency simplification with explicit Kepler harmonics, retaining the old curves: a circular quadrupole is at 2Ω and its monopole vanishes; an eccentric monopole has n=1 and higher harmonics, not universally 2Ω. Strong-field sensitivities, scalarization and mass refitting still prevent a unique compact-binary exclusion from weak-field point masses.

T3b perihelion precision contours use explicitly supplied budgets \(10^{-3},10^{-5}\); they are not presented as published independent exclusions. No heterogeneous likelihood is combined. A universal “fraction below \(10^{-12}\) or range below a millimeter” dichotomy is **not** established for all completions: the severe EM-binding bound belongs to T3a, not repaired T3b.

## 5. Preserved stress-wave control and authorized mass-quadrupole companion

The literal prescribed spatially divergence-free control is
\[
T_{ij}=\epsilon_{ikm}\epsilon_{jln}\partial_k\partial_l[Q_{mn}(t)g_\sigma(x)],
\quad Q=A\begin{pmatrix}\cos\omega t&\sin\omega t&0\\
\sin\omega t&-\cos\omega t&0\\0&0&0\end{pmatrix},
\]
with quintic turn-on. Gaussian compactness is an exponential-tail approximation, not strict support. Time-dependent \(T_{00},T_{0i}\) are zero; this externally prescribed stress is conserved at the linear source level, not a self-consistent material binary.

The odd \(95^3\) grid has L=512, σ=8, ω=0.2, amplitude 0.001, dt=0.5, end time 188, and \(K_{\rm div}/K=0.3\). \(c_{\rm gw}=c_s=c_\gamma=1\) is chosen explicitly. From zero fields, implicit midpoint evolves live Fourier amplitudes of the full 3D linear PDE. Separable source tensors are stored once. T1 retains all five components; T2 imposes TT projection. Their identical helicity-2 evolution is shared, not counted as independent validations. The scalar control is a separately driven Gaussian monopole, not that binary's scalar trace.

At c=1 the tensor energy is \(\int[\dot h^2+c_a^2|\nabla h|^2]/(64\pi G)\), work \(\int T_{ij}\,dh_{ij}/2\); scalar energy/work has its own normalization. Midpoint modal work gives exact discrete balance. Global periodic flux cancels identically. Principal wavefront timing precedes the first face, but Gaussian tails and the nonlocal TT projector prevent a compact-support/open-boundary proof. No separate local far-face flux diagnostic was saved. Detector windows at radii 64,96,128 are retained; the outer harmonic fit covers less than a cycle.

Measured TT and scalar amplitude exponents are −0.9954477628270911 and −1.0022089969765722. Final T1 scalar/TT energy is 0.04559136812896369; vector/TT is \(5.492530178814961\,10^{-33}\). TT late work slope divided by the **stress-source** analytic power is 1.0007304663858987; an eight-direction angular fit gives 0.9927247546362755. The stress-specific power, including Gaussian form factor, is \(7.916005421393894\,10^{-12}\). It is not the ordinary mass-binary quadrupole formula.

The obstruction is exact:
\[
\int T_{ij}d^3x=\int\partial_k(x_iT_{kj})d^3x=0,\qquad
{d^2\over dt^2}\int\rho x_ix_jd^3x=2\int T_{ij}d^3x=0.
\]
For k along z, \(T_{xz}=T_{yz}=T_{zz}=0\). STF projection can excite helicity 0 and ±2, **never ±1**. Finite-wavelength stress-multipole tensor radiation can remain with zero ordinary mass quadrupole. Zero vector excitation is source selection, not a material constraint eliminating vector DOFs.

### Authorized companion: full four-conserved source

The author explicitly approved a separate companion with time-varying \(T_{00},T_{0i},T_{ij}\). The original control, its script/configuration, raw measurement and figure remain unchanged. The companion uses
\[
\rho={1\over2}I_{ij}\partial_i\partial_jg,\quad
j_i=-{1\over2}\dot I_{ij}\partial_jg,\quad
T_{ij}={1\over2}\ddot I_{ij}g.
\]
with normalized \(g=(2\pi\sigma^2)^{-3/2}\exp[-r^2/(2\sigma^2)]\), and
\[
I(t)=I_0e(t)\begin{pmatrix}\cos\omega t&\sin\omega t&0\\
\sin\omega t&-\cos\omega t&0\\0&0&0\end{pmatrix},\quad
e(z)=35z^4-84z^5+70z^6-20z^7,\quad z=\operatorname{clip}(t/T_{\rm ramp},0,1).
\]
The code takes analytical first/second derivatives of the **enveloped** moment, retaining all product terms. The first three envelope derivatives vanish at both endpoints; \(T_{ij}(0)=0\). With \(T^{00}=\rho c^2,T^{0i}=cj_i\), the symbolic checks give
\[
\dot\rho+\partial_i j_i=0,\quad\dot j_i+\partial_jT_{ij}=0,
\quad\int\rho=0,\quad\int\rho x_a=0,\quad
\int\rho x_ax_b=I_{ab},\quad\int T_{ij}=\ddot I_{ij}/2.
\]
Spatial stress divergence alone is now nonzero and is balanced by \(\dot j\), so vector forcing is permitted without violating four-conservation. This is a **signed, externally prescribed perturbation**, not a positive-density material binary or a back-reacting two-body orbit. The ordinary mass-quadrupole moment and its radiation are tested; microscopic matter realization is not.

The new script is [unified_1pn_stage1_quadrupole.py](../tools/unified_1pn_stage1_quadrupole.py), with its adjacent explicit configuration; [raw measurement](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage1_quadrupole.json), [saved-data reduction](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage1_quadrupole_summary.json), and [figure](figures/unified_1pn_stage1_quadrupole.png). The 8 GiB guarded job uses \(N=95,L=512,\sigma=8,I_0=0.001,\omega=0.2,T_{\rm ramp}=16,dt=0.5,t_{\rm end}=188\), and \(c_{\rm gw}=c_\gamma=c_s=c_w=c=1\) explicitly. Nothing in the 13 prior guarded runs is replayed.

The exact commands and literal stdout are pinned in the manifest. The companion uses `--pool unified-1pn-quadrupole --memory-gib 8`; its saved-data plot/reduction uses `--pool unified-1pn-quadrupole-summary --memory-gib 2`, both through `scripts/s11c_guarded_run.py` with explicit input/output paths. The separate `unified_1pn_stage1_quadrupole_package.py` preserves the original thirteen run records and preflight record, validates their existing pinned files, and appends these two runs. Previous package metadata and its hash remain in the extended manifest. This extension is a one-time operation on the thirteen-run package; completed runs must not be replayed to regenerate it during this task. No review round is represented by these provenance checks.

For \(k\ne0\), write \(q=n_iT_{ij}n_j\), \(v_i=T_{ij}n_j-qn_i\). The orthogonal STF pieces are
\[
T^{(0)}_{ij}=\tfrac32q(n_in_j-\delta_{ij}/3),\quad
T^{(1)}_{ij}=n_iv_j+v_in_j,\quad T^{(2)}=T-T^{(0)}-T^{(1)}.
\]
T1 evolves all five DOFs at \(c_2=c_{\rm gw},c_1=c_{\rm gw}\sqrt{1+0.3/2},c_0=c_{\rm gw}\sqrt{1+2(0.3)/3}\). T2 retains only the **imposed** TT channel. As in the old control, the identical TT evolution is shared, not an independent replication. Because the new \(\int T_{ij}\ne0\), the periodic \(k=0\) homogeneous STF response is retained separately in both models' total energies; it is neither assigned a helicity nor included in radiation ratios. Its final energy is 1.8740997494041464e−15, or 5.519080777713485e−6 of TT energy. Discarding that mode would change the prescribed source.

The declared common kinetic normalization is
\[
E_a={c_{\rm gw}^2\over64\pi G}\int(\dot h_a^{ij}\dot h_a^{ij}
+c_a^2\partial_kh_a^{ij}\partial_kh_a^{ij}),\quad
\ddot h_a-c_a^2\nabla^2h_a={16\pi G\over c_{\rm gw}^2}T_a,
\quad dW_a=\tfrac12\int T_a^{ij}dh_a^{ij}.
\]
It is an input for T1, not an independently fixed material coupling. Implicit midpoint and matching midpoint work conserve this discrete Hamiltonian to maximum relative error **2.1046395888794648e−15**, including the homogeneous mode. Numerical spectral continuity/momentum-continuity residuals are **4.235164736271502e−22 / 8.470329472543003e−22**. The six sampled box-coordinate quadrupole checks have maximum error **3.6558027532952383e−5** relative to \(I_0\), despite the exact whole-space symbolic identity; the finite Fourier grid and the coordinate cut on a torus are kept distinct. Sampled monopole/dipole magnitudes are ≤5.827092708340229e−22 / 8.442809879639621e−20.

### Ordinary quadrupole power, T1 leakage and finite-radius limits

The independent continuum comparator for this Gaussian source is
\[
P_{\rm quad}={G\over5c_{\rm gw}^5}\langle\dddot I_{ij}\dddot I_{ij}\rangle
e^{-\sigma^2\omega^2/c_{\rm gw}^2}
={2GI_0^2\omega^6\over5c_{\rm gw}^5}e^{-\sigma^2\omega^2/c_{\rm gw}^2}
=1.9790013553484734\,10^{-12}.
\]
The finite-source form factor is part of this comparator; no point-source approximation is substituted for it. A fit \(W_a=P_at+b+A\cos2\omega t+B\sin2\omega t\) over the last two cycles gives:

| Channel | Live late work slope | On-shell angular-integral power | Live / integral |
|---|---:|---:|---:|
| TT \(|2|\) | 1.973852629445384e−12 | 1.979001355348475e−12 | 0.997398321183977 |
| T1 \(|1|\) | 2.2362820119128643e−12 | 2.2408661862261e−12 | 0.997954284668396 |
| T1 \(0\) | 1.1511214108616935e−12 | 1.1533024267205348e−12 | 0.9981088951099816 |

The angular integral is computed from the projectors and the declared speeds, not supplied channel ratios:
\[
P_a={GI_0^2\omega^6\over16\pi c_{\rm gw}^2c_a^3}
e^{-\sigma^2\omega^2/c_a^2}
\int d\Omega\,(|\Pi_a Q_A|^2+|\Pi_a Q_B|^2).
\]
The computed angular norms are (20.10619298297469,20.10619298297467,10.05309649148733). T1 vector/TT and scalar/TT **power** are **1.1329528752818887 / 0.5831850836732108**; the corresponding final total **stored-energy** ratios are **1.1302159529522695 / 0.5818288268611185**. Energies outside radius 40 are (2.6523918265397697e−10,3.1895819267912365e−10,1.665588053267254e−10). These finite-window energies retain reactive tails and are not substituted for outgoing power. The extra channels are substantial in this particular T1 normalization; the old near-zero vector result was a source-overlap restriction, not a mode-elimination mechanism.

At radius 96, an 8-point Gauss–Legendre latitude ×16-azimuth quadrature uses the fitted plus/cross amplitudes to obtain \(P_{\rm detector}=c_{\rm gw}^3r^2\omega^2\int(A_+^2+A_\times^2)d\Omega/(32\pi G)\). It gives **2.0146189519056278e−12**, or **1.0179977625891432** times the ordinary formula. The absolute angular amplitudes agree with the \((1+\cos^2\theta,2|\cos\theta|)\) pattern to weighted relative L2 error **0.00898681234824827**, without fitting a normalization. The sign/phase coefficients are also retained in the raw fits.

The primary window is \(138\le t\le188\), **1.5915494309189535 cycles**; radial fits at (64,88,112) cover (2.610141066707084,1.846197339865986,1.0822536130248885) cycles. All start after \(r/c_{\rm gw}+T_{\rm ramp}+3\sigma/c_{\rm gw}\). The measured plus-amplitude exponent is **−1.0664824949944463**, not exactly −1. Relative to the leading \(1/r\) far-zone amplitude, plus ratios are (1.0225710361182347,1.0006810920968086,0.9852701226349668). This demonstrates approximate falloff with residual finite-radius/discretization/periodic effects; one resolution cannot identify their individual shares or establish a continuum limit. No correction multiplier or retuned window was applied.

### Boundary diagnostic and preserved limits

At the detector-window end, the script evaluates velocity and gradient energy spectrally on the exact outer planes \(x,y,z=\pm L/2\). For each channel it emits \(dx\int_{\rm six\ faces}\mathcal E_a\,dA/E_a\), a **one-cell-equivalent face-energy fraction**, plus the independently accumulated outer-grid-layer energy and real-grid/spectral totals. TT/vector/scalar face fractions are **2.5258208104974665e−7 / 1.1646981555674587e−6 / 1.02494441155949e−6**. Including the small homogeneous mode, the fractions are **6.011522860446768e−7 (T2)** and **9.269216891919992e−7 (T1)**; outer-grid-layer fractions are **5.91463722820695e−7 / 9.114739472478563e−7**.

Thus the outer region carries little energy during the fitted observation window. These densities are not integrated outward power, and helicity decomposition is spatially nonlocal; small face energy is not a rigorous bound on every periodic image bias. Periodic net boundary flux is exactly zero in the global discrete budget. The Gaussian source has tails, so no strict compact-support assertion is made. The optional scalar-trace companion was not added; the original Gaussian monopole scalar control stays intact. No self-consistent binary, emergent TT constraint or production-throat result is claimed.

## 6. Review companion: continuum, projection and source-width checks

These are new guarded **saved-data/continuum reductions**, not repeats of either wave run. [Script 1 measurement](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage2_derivations.json) contains the exact Gaussian Helmholtz convolution and inverse-Laplacian/bilaplacian derivatives of the spatial TT projector. The continuum steady-state amplitude ratios at r=(64,88,112) are **(1.0245692820436614,1.0042584580354477,0.9885685303759904)**, giving exponent **−1.063863884953941**, versus the live −1.0664824949944463 (N1). The continuum r=96 angular-power ratio is **1.021076163800444**. Live/continuum radial ratios are **(0.9980496722276889,0.996437803525561,0.9966634505958132)**, and angular power is **0.9969851404621543**. This explains most of the apparent far-zone mismatch; approximately 0.2–0.4% remains collectively for discretization, periodic images and transient effects. It does not isolate those errors independently.

Refitting saved histories over [154,188] and [160,188] changes the **polar plus** amplitudes by less than 1e−5; across all detector directions/polarizations the maxima are **3.8379845792138115e−5 / 4.1985446022147376e−5**. The review's unqualified <1e−5 wording must therefore be narrowed. Implicit midpoint gives \(k=(2/(c_{\rm gw}dt))\tan(\omega dt/2)=0.20016683350215517\), a fractional shift **0.0008341675107756963**; its Gaussian form-factor power ratio alone is **0.995736396083237** (N2). This is the same order as the −0.26% work deficit, not a complete error decomposition or a substitute for timestep refinement.

For \(K_{\rm div}/K=0.3\), **point-source** vector/TT and scalar/TT power ratios are **0.810873746295925 / 0.3803628871563654**. Their **extra-channel sum** is **1.1912366334522904 times TT**; the total including TT is 2.1912366334522904 times TT. At σω=1.6 the continuum ratios become **1.1323217036561943 / 0.5827699024073967** (N3). Vector power exceeding TT is a Gaussian-width effect. Order-one extra-mode emission persists in the point limit under the stipulated common normalization; it cannot be compared as an actual pulsar fit without a self-consistent source and coupling calibration.

**TT is imposed spatially and nonlocally, not emergent, but the large t<r signal is mostly finite-source arrival (fresh review B2).** At r=(64,88,112), the center-arrival fractions **26.01% / 22.42% / 21.08%** arise mostly from **ordinary causal arrival from the near side of the σ=8 Gaussian**, not TT nonlocality. The independent review's additional cuts give **3.31% / 2.33% / 4.25%** for t<r−σ and **3.31% / 1.81% / 1.18%** for t<r−2σ. The flat t<r−3σ fractions **3.29% / 1.81% / 1.17%**, falling roughly as 1/r², are the genuinely early nonlocal TT precursor. These cuts use c_gw=1; their dimensional forms divide distance by c_gw. The intermediate cuts are reviewer results; no detector history is replayed here. The projected TT field alone is not the complete local causal tidal observable of GR.

## 7. Assumptions and microscopic obligations

| Assumption | What is established in this preparation | Outstanding material obligation |
|---|---|---|
| Universal conformal S1 with closed supports | Trace WEP, scalar Darwin action, retrograde perihelion | Physical complete stress coupling; scalar optics still fail |
| Reciprocal S2 point action | Fixed pair coefficients and boost effects | Conversion time/response, internal EM/support action, non-metric observable mapping |
| Five clock/ruler/mass exponents | Conditional leading clock agreement and fixed impedance | Derive all five responses; no τ factor in substrate flow |
| Sharp guide plus positive global thickness law | Conditional optical profile and finite-u positivity | Ambient selection/range, scalar-force cost, nonlinear multi-source response |
| Pure T1 | Healthy five-mode spectrum, dust-force obstruction, vector and scalar radiation under the conserved source | Extra-mode constraints/gaps and universal matter coupling |
| T2_lin | Standard linear metric optics/spin response and projected waves | Protected Ward/gauge constraints, universal T coupling, speed locking |
| T2_EH | EIH control and β discrimination | Derive nonlinear self-coupling, not infer it from two modes |
| T3b with linear A | One explicit hybrid action/orbit family | Scalar charge law, A curvature, compact-body sensitivities |
| T3a original missing-EM drain | Severe conditional long-range composition bound | Screening/return or a complete binding-energy source |
| Divergence-free stress drive | Preserved stress-multipole control with zero vector overlap | Source selection does not eliminate a physical mode |
| Four-conserved mass-quadrupole drive | Ordinary quadrupole normalization comparison; T1 vector/scalar emission; exact discrete work balance | Imposed TT and prescribed signed source, not emergent constraints or dynamical material binary; finite-radius/grid/box convergence unresolved |

**Interpretation for the trilogy:** Corridor I is **excluded in the tested 1PN constructions (and requires an added nonlinear stiffening law at 2PN optical order)**: S1 gives −1/6 and no light bending; S2 has the wrong unequal-mass functional form and order-one preferred-frame *coefficients* (actual boost shifts are order w²/c²). Clock agreement requires five tuned responses. No complete 2PN theory was tested; this is not a theorem excluding every conceivable scalar material law.

Corridor II's T2_lin+T2_EH verifies GR **by construction**, through imposed FP constraints and EH self-coupling. The medium results are the T1 dust-force failure and O(1) unwanted radiation, the detuning pathologies, and the need for emergent gauge constraints and cross-medium tensor/loaded-optical speed locking at 1e−15. The roughly 0.2% Hulse–Taylor benchmark makes O(1) extra radiation unacceptable if the same source/coupling normalization applies; it is not a new likelihood fit.

T3a and T3b rule out a **dominant long-range scalar drain** as macroscopic Newtonian gravity in these relativistic completions. It must become a constrained residual: canceled, locally returned/screened, or sufficiently weak at long range. Universal closed-stress T3b avoids T3a's severe missing-EM WEP bound and is not universally forced below 1e−12. What survives from Paper 1 is its conditional 0PN result, field-derived inertia and gliding-defect kinematics. Von Laue closure explains why a completed closed-stress T3b differs from missing-binding T3a; it is an obligation for the complete open mouth plus reservoirs, not automatic proof for an isolated open subsystem.

