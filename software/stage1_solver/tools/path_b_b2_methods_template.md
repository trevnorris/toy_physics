# Path B Stage B2 — methods, raw comparisons and scope

**Author calculations; orchestrator audit and fresh independent Claude Opus review pending.**
Base commit: `645cfd8639bcbb47b545465717b967dee47261d7` (`Checkpoint Path B Stage B1 (SCOPED CLEAR)`). B1's literal review verdict is **`SCOPED CLEAR`**, for B1's stated scope only. No B2 review is claimed. The preregistration contents were not opened. B2 remains uncommitted.

The deliverable is the dimensional/variational derivation, boosted inertia, uniform-metric scaling, nonlinear self-gravity and live axisymmetric external-metric tests of the unchanged `S_PathB`, using immutable bound B1 profiles and the fixed material pairs `(eta_w, alpha_em)=(1,0.010),(2,0.010)`.

## 1. Normalization and immutable state selection

Write `tau=m_Phi c t`, `r=m_Phi r_physical`, `u=chi/chi_0`, `psi_s=Phi_s/chi_0`, `a_mu=q_e A_bar_mu/(hbar m_Phi)`, and `s=+1,-1`. The dimensionless matter density is

\[
\mathcal L=\tfrac12\partial u\cdot\partial u-\frac{(u^2-1)^2}{8\eta_w^2}
+\sum_s(D_s\psi_s)^*\cdot D_s\psi_s-u^2\sum_s|\psi_s|^2-\frac{F^2}{4\alpha},\quad D_s=\partial+is a.
\]

The dimensional scales are `E0=chi_0²/m_Phi`, `P0=E0/c`, and `beta=chi_0²/(hbar c m_Phi²)`: `E=E0 Ehat`, physical particle number `Q_s=beta Qhat_s`, electric charge `q_e beta(Qhat_+−Qhat_−)`. Thus `E0=beta hbar m_Phi c` and the physical first law is `dE=sum hbar omega_s dQ_s`. `Mhat_ADM` is an energy in units E0; its physical mass is `E0 Mhat_ADM/c²`.

`path_b_b2_foundations.py` records separate `(M,L,T,Q)` density, action, energy, momentum, number, surface-tension and dimensionless targets. In particular `[c⁴ R/G]=[M L⁻¹ T⁻²]`, `[kappa]=[alpha]=[beta]=1`, `[E0]=[M L² T⁻²]`, and the exterior mass and charge terms are dimensionless. B1's separate dimensional/negative-control package is preserved rather than replayed.

State inputs are the committed gzip archives in `path_b_stage1_b1_data/`, not new flat BVP solutions. The higher-EM state is `charged_core`, row 3, strictly before the frequency fold; the partial state is `partial`, row 1, with both species occupied. No return-branch or unbound upper-frequency state is used. The B1 neighbor slopes below are coarse interpolation diagnostics. The fixed-composition charge variations in a constant metric give a more accurate local concavity check via the exact coordinate map; for a partial state this is a ray `Q_s=zeta_s Q_total`, **not** the full two-charge Hessian or an exhaustive survey of every fission channel.

{{SELECTION}}

## 2. B2-A: direct boosted stress and field calculation

For a stationary spherical rest profile let `v_s=w_s−s a`, `G_Phi=f_+'²+f_-'²`, `K=sum v_s² f_s²`, `V_chi=(u²−1)²/(8 eta²)`, and `V_Phi=u² sum f_s²`. The orthonormal rest stresses are

| sector | epsilon | p_r | p_t |
|---|---|---|---|
| chi | `u'²/2+V_chi` | `u'²/2−V_chi` | `−u'²/2−V_chi` |
| Phi | `K+G_Phi+V_Phi` | `K+G_Phi−V_Phi` | `K−G_Phi−V_Phi` |
| EM | `a'²/(2 alpha)` | `−epsilon_EM` | `+epsilon_EM` |

For a boost along z, `Tzz=p_t+(p_r−p_t) mu²`, `T00_lab=gamma²(epsilon+v² Tzz)`, `T0z_lab=gamma² v(epsilon+Tzz)`. On a lab equal-time slice, `z_rest=gamma z_lab` and `d³x_lab=d³x_rest/gamma`. The code integrates these transformed components directly over radial, polar and azimuthal quadrature nodes, separately for all three sectors and both energy and momentum. It does not assign total momentum or energy by the desired Lorentz formula.

The main radial rule has 800 intervals × 8 Gaussian nodes, with 24 polar and 8 azimuthal nodes; the independent refinement uses 1600 × 8, 36 and 12. Cubic Hermite interpolation uses both stored field values and stored derivatives. Speeds are `0.01,0.05,0.10,0.20,0.40`. The rest-frame sphere cutoff becomes an ellipsoid on the lab slice. Both finite-domain quadrature and exterior pieces are retained:

\[
I_{E,tail}=\frac{\alpha Q_{net}^2}{8\pi R},\quad
E_{EM,tail}(v)=\gamma(1+v^2/3)I_{E,tail},\quad
P_{EM,tail}(v)=\tfrac43\gamma v I_{E,tail}.
\]

The nonzero EM spatial stress gives `P_EM/(gamma v)=4 E_EM/3`. The matter sectors supply the compensating stress; only the complete, isolated total obeys `P/(gamma v)=E_rest`. `integral Tzz_sector` is measured separately and is not silently set to zero. The covariant field-strength transformation gives `E_perp=gamma E_perp_rest`, `E_parallel=E_parallel_rest`, and `B_phi=v E_rho` dimensionlessly. With `E_phys=c F_0i`, `B_phys=−curl A_cov`, this is `B_phys=(v_phys/c²) cross E_phys`.

{{BOOST}}

## 3. B2-B: constant metric and fixed charges

For `ds²=A² d tau²−B² d x²`, use proper coordinates `T=A tau`, `X=B x`. A fixed-charge solution maps as

\[
u(r)=u_0(Br),\quad f_s(r)=f_{s0}(Br),\quad a(r)=A a_0(Br),\quad w_s=A w_{s0}.
\]

The coordinate radial equations are

\[
\Delta u=B^2\left[\frac{u(u^2-1)}{2\eta^2}+2u\sum f_s^2\right],\quad
\Delta f_s=B^2[u^2-(w_s-sa)^2/A^2]f_s,\quad
\Delta a=-2\alpha B^2\sum_s s(w_s-sa)f_s^2.
\]

`Qhat_s=8 pi integral r² B³/A (w_s−s a) f_s² dr`. The coordinate Hamiltonian sectors are

\[
I_G=\int AB\,[u'^2/2+\sum f_s'^2]d^3x,\quad
I_V=\int AB^3 Vd^3x,\quad I_K=\int B^3K/A\,d^3x,\quad
I_E=\int B a'^2/(2\alpha A)\,d^3x.
\]

All four scale by A at fixed conserved charges. Consequently `E_coord=A E_flat`, `R_coord=R_flat/B`, `f_EM` is unchanged and `c_local=A/B`. The exterior coordinate energy is `(A/B) alpha Qnet²/(8 pi R_coord)`. A coordinate surface-energy coefficient, defined either as energy per coordinate area or as `E_chi/(4 pi R_wall²)`, scales as `A B²`. The isolated planar chi kink gives proper reference tension `2/(3 eta)` in units `chi_0² m_Phi`; it is not an extra soliton surface term.

There is no unique exponent depending only on `c_local` when A and B vary independently:

| metric path | a_E | p for R_coord | s_cov for coordinate surface tension |
|---|---:|---:|---:|
| `A=e^(−U), B=e^U` | 1/2 | 1/2 | −1/2 |
| lapse only `A=e^(−U), B=1` | 1 | 0 | 1 |
| space only `A=1, B=e^U` | 0 | 1 | −2 |

The numerical solves treat occupied frequencies as unknown eigenparameters and integrate separate charge fields, imposing the B1 values at the outer boundary. They start from the unscaled B1 profiles, not the exact mapped result. There are 54 independent fixed-charge probes (six states × three metric paths × three U values), plus six deliberately fixed-coordinate-frequency preparations at `U=0.01`. The latter change Q; they are an ablation of the preparation protocol, not a modification of the action. An additional 18 constant-metric solutions at `(A,B)=(0.999,1.001)`, charge factors `0.999,1,1.001`, measure the fixed-composition curvature and first law.

{{UNIFORM}}

## 4. B2-C: Einstein–matter equations and signs

Using the Ricci convention given in the instruction, the reduced Einstein–Hilbert density is `−R_MTW/(2 kappa)`. Direct metric variation in SymPy gives `G^mu_nu=+kappa T^mu_nu`: both lapse and radial-metric Euler residuals vanish identically. This sign is an input convention verified against the literal action, not a fitted choice.

Let `N=e^nu`, `F=e^(−2 lambda)=1−kappa m/(4 pi r)`, `G=u'²/2+sum f_s'²`, `K=sum v_s² f_s²`, `V=V_chi+u² sum f_s²`. Then

\[
\epsilon=FG+K/N^2+V+F a'^2/(2\alpha N^2),\quad
p_r=FG+K/N^2-V-F a'^2/(2\alpha N^2),\quad
p_t=-FG+K/N^2-V+F a'^2/(2\alpha N^2).
\]

The exact spherical equations are

\[
\begin{aligned}
m'&=4\pi r^2\epsilon,&
\nu'&=\frac{\kappa(m+4\pi r^3p_r)}{8\pi r^2F},&
\lambda'&=\frac{\kappa(rm'-m)}{8\pi r^2F},\\
u''+(2/r+\nu'-\lambda')u'&=F^{-1}V_u,\\
f_s''+(2/r+\nu'-\lambda')f_s'&=F^{-1}[u^2-v_s^2/N^2]f_s,\\
a''+(2/r-\nu'-\lambda')a'&=-2\alpha F^{-1}\sum_s s v_sf_s^2,\\
q_s'&=8\pi r^2v_sf_s^2/(N\sqrt F),&
K_{vol}'&=4\pi r^2N(\epsilon+p_r+2p_t)/\sqrt F.
\end{aligned}
\]

Regularity sets scalar/gauge derivatives and the mass, charge and Komar integrals to zero at the origin. The exact Coulomb Robin condition is `R a'(R)+a(R)=0`. `nu(R)=log F(R)/2` fixes the asymptotic lapse using the vacuum exterior; no arbitrary post-solve lapse shift is used. Scalar asymptotic Robin conditions are numerical truncations, not exact nonlinear exterior equations. Their raw boundary amplitudes, volume-versus-surface checks and independent box results are retained.

With `C=alpha Qnet/(4 pi)` and `D=alpha Qnet²/(8 pi)`, the Reissner–Nordström exterior is

\[
a=C/r,\quad m(r)=M_{ADM}-D/r,\quad
N^2=F=1-\frac{\kappa M_{ADM}}{4\pi r}+\frac{\kappa D}{4\pi r^2}.
\]

All mixed Einstein residuals and the Maxwell flux derivative vanish in SymPy. The two finite-box mass corrections are different:

\[
M_{ADM}=m(R)+D/R,\qquad
M_{Komar}=K_{vol}(R)+2D/R,
\quad K_{surf}(R)=\frac{N}{\sqrt F}[m+4\pi R^3p_r].
\]

`K_surf=M_ADM−2D/R` in the exact exterior. The raw interior volume integral, independently evaluated surface expression and both tails appear separately below. Exterior ODE integration from R to 6R followed by an RN fit is an additional check; it is conditional on the imposed vacuum outer model, not independent evidence that matter is exactly zero at R. The residual scalar boundary fields quantify that approximation.

For the first law, put `H=N/sqrt(F)` and

\[
\mathcal B=4\pi r^2N\sqrt F\,[u'\delta u+2\sum_s f_s'\delta f_s].
\]

Linearizing the mass constraint, charge equations and Maxwell flux, and using the matter equations, yields the exact local identity verified by `path_b_b2_variation.py`:

\[
\frac{d}{dr}\left[H\delta m-\mathcal B-\sum_s w_s\delta q_s+a\delta(q_+-q_-)\right]=0.
\]

The origin boundary vanishes. At infinity, `H→1`, `a→0`, `B→0`, so `delta M_ADM=sum_s w_s^infinity delta Qhat_s`. At finite R, the variation of the ADM tail is `alpha Qnet delta Qnet/(4 pi R)` and is retained. This is a variation at fixed material parameters, kappa, asymptotic lapse and gauge.

Numerics: adaptive `solve_bvp`, tolerance `2e-9`, singular-origin matrix entries `−2` in all radial derivative equations, initial mesh 1001 nodes, maximum 25000. Charge and mass variables are scaled internally by the B1 charge and energy, without changing their equations. Six fixed-charge states are solved at `kappa=1e-6,1e-5,1e-4,1e-3,0.01,0.03`. The last two values extend the requested sample to a genuinely mild compactness range; there is no material retuning.

The independent discretization is two-point trapezoidal finite differences on uniform radial grids, with frequencies promoted to constant fields. A sparse complex-step Newton Jacobian is assembled independently of `solve_bvp`. At the origin the regular second derivative equals its source divided by three. `N=600,1200` demonstrates second-order convergence. These discrepancies, not the much smaller collocation identities, set the demonstrated independent numerical accuracy.

{{GRAVITY}}

{{GRAVITY_CHECKS}}

{{FIRST_LAW}}

## 5. B2-D: live axisymmetric Hamiltonian dynamics

The dynamical calculation has independent coordinates `(rho,z,tau)`. It is not a translated spherical profile model. The axisymmetric parity sector `a_phi=0` consistently contains dynamical `E_rho,E_z,B_phi`; the decoupled azimuthal polarization is initialized to zero. Temporal gauge is imposed only after varying the action. With `dV=2 pi rho d rho dz`, define

\[
p_u=B^3u_\tau/A,\quad p_s=B^3D_\tau\psi_s/A,\quad
\pi_i=B F_{0i}/(\alpha A),\quad C=\partial_\rho a_z-\partial_z a_\rho.
\]

The exact Hamiltonian is

\[
H=\int dV\left[\frac A{B^3}(p_u^2/2+\sum|p_s|^2)
+AB( |\nabla u|^2/2+\sum|D_i\psi_s|^2)+AB^3V
+\frac{\alpha A}{2B}\pi_i^2+\frac A{2\alpha B}C^2\right].
\]

The exact field equations include

\[
\partial_\tau(B^3D_\tau\psi_s/A)-\rho^{-1}D_\rho(\rho AB D_\rho\psi_s)-D_z(AB D_z\psi_s)+AB^3u^2\psi_s=0,
\]

and the real-field equation with the same differential operator and potential derivative `u(u²−1)/(2 eta²)+2u sum|psi_s|²`. Maxwell evolution and constraint are

\[
\begin{aligned}
\dot\pi_\rho&=-\partial_z(AC/(\alpha B))-2AB\sum_s s\,\Im(\psi_s^*D_\rho\psi_s),\\
\dot\pi_z&=\rho^{-1}\partial_\rho(\rho AC/(\alpha B))-2AB\sum_s s\,\Im(\psi_s^*D_z\psi_s),\\
\rho^{-1}\partial_\rho(\rho\pi_\rho)+\partial_z\pi_z&=\sum_s s[-2\Im(\psi_s^*p_s)].
\end{aligned}
\]

The saved SymPy variation independently reproduces all three Maxwell equations and both real components of each complex scalar. Each displayed residual is exact, with raw expressions retained in `variation_complete.json`.

### Discretization, initialization and conservation

Matter occupies cell centers, link coordinates are `theta_e=integral a_i dx^i`, electric momenta are dual-face fluxes, and the plaquette curl is the magnetic field times plaquette area. Every species hopping term is `W_e |exp(i s theta_e) psi_j−psi_i|²`, with the proper metric/area weight `W_e=AB area_face/h`. Electric energy is `alpha A h/(2B area_face) Pi_e²`, and magnetic plaquette energy is `A/(2 alpha B) (2 pi rho_face/h²) C_plaquette²`. Matter masses are `volume B³/A`.

The evolution uses a symmetric potential-half / kinetic-full / potential-half splitting. Both subflows are explicit Hamiltonian maps. Each oriented matter edge changes charge at its left node by exactly the electric-flux change there; magnetic curls have identically zero discrete divergence. The kinetic drift preserves `Im(psi* p)`. Thus species charges and discrete Gauss are preserved to roundoff without projection. Energy conservation is measured for the actual discrete Hamiltonian and has the expected finite-step error; energy is not renormalized. A first-kick local Gauss check is independent of a telescoping global charge sum.

There is exactly one variable-coefficient 2D elliptic Gauss solve on initial data. For a rest drop, real B1 profiles and their integrated canonical charge momenta are sampled on the grid, with zero initial matter translation. This preserves the same preparation charges to quadrature error in both external metrics; it is not a global static solution in the gradient. For a flat boost,

\[
r'=\sqrt{\rho^2+\gamma^2z^2},\quad
\psi_s=f_s(r')e^{iw_s\gamma vz},\quad
D_0\psi_s=e^{iw_s\gamma vz}[-\gamma v(\gamma z/r')f_s'-i\gamma(w_s-sa)f_s],
\quad a_z=-\gamma v a(r'),\ a_\rho=0.
\]

The analytic transformed electric field is sampled, followed by one initial discrete Gauss correction; its norm is recorded. This is a temporal-gauge initial slice of the boosted configuration. No instantaneous Coulomb solve, damping or extra potential is applied during evolution. Vacuum scalar ghosts and dynamical outer gauge links are numerical domain boundaries, not physical confining walls.

All evolutions run through `tau=12`. Main spacings are `h=0.30,0.15`, with `dt=h/10`; the cylinders have `(Rrho,Zhalf)=(24,30)` and `(48,54)`. Matter support inside radius 8 is causally separated from a reflected boundary signal over this time window. The **Coulomb field itself reaches the boundary at t=0**. Consequently global field-energy centroids and finite-domain momentum can have boundary bias even while the defect core is causally clean. This is visible in the flat charged boost control and is not called a gravitational violation or silently subtracted away.

### Observables and finite boundaries

`z_CoE=sum z H_cell/H` uses all node, link and plaquette energies, including boundary links. Quadratic least-squares fits over the entire saved `0<=tau<=12` window give the raw acceleration; linear fits give the mean translation velocity. `Q_s=−2 sum Im(psi_s* P_s)` uses canonical node momenta. Raw time histories, initial/final field arrays, and maximum H/Q/Gauss changes are archived.

The translation generator and gauge-improved stress momentum are both reported:

\[
P_z^{can}=-\int[p_u\partial_z u+2\Re\sum p_s^*\partial_z\psi_s+\pi_i\partial_z a_i]dV,
\quad
P_z^{imp}=-\int[p_u\partial_z u+2\Re\sum p_s^*D_z\psi_s+\pi_iF_{zi}]dV.
\]

On Gauss-constrained data, `P_imp=P_can+surface integral a_z pi.n`. At infinity the surface term vanishes; at a finite boundary it need not. Independent boundary midpoint quadrature of this surface term is included in the analysis, along with its lattice discrepancy. The reported inertia ratio using `P_imp` is therefore explicitly distinct from the raw finite-box canonical ratio. No distinction is suppressed by calling both numbers simply “momentum.”

For flat initial boosts only, analytic exterior Coulomb/magnetic energy and momentum outside the lab cylinder are estimated by angular integration with cutoff
`r_b(mu)=min(Rrho/sqrt(1−mu²),gamma Zhalf/|mu|)`; both nominal and half-cell boundary locations are reported. These initial tail estimates are **not** added to the evolved curved-domain CoE, and are not substituted for the direct exact ellipsoidal tail calculation in B2-A.

The metric controls are `A=e^(gz),B=e^(−gz)` and `A=e^(gz),B=1`, with common `g=1e-4,2e-4` where indicated. A pointlike freely falling center would obey

\[
\ddot z=-AA'/B^2+(2A'/A-B'/B)\dot z^2.
\]

At the origin this gives `−g` at rest for either metric, and `−g+3g v²` versus `−g+2g v²` for motion. This is a derived comparison, not an imposed acceleration. The extended-body momentum balance contains the integrated spatial stress: `Pdot=−(A'/A)H+(B'/B)integral spatial_trace` to leading uniform-gradient order. The measured static stress closure explains the point limit; finite domains and finite size limit its numerical verification here.

{{PDE}}

{{PAIRED}}

## 6. Execution, preservation and scope

Every CAS, BVP, quadrature, PDE, analysis and plotting workload uses `scripts/s11c_guarded_run.py --pool path-b-b2 --memory-gib 2`, with zero swap and no wall-clock, CPU or inactivity deadlines. All inputs and outputs are explicit. Raw quantities are written before numerical convergence/finiteness guards. There are no assertions of desired physical results. Scripts and configs use the fixed material values from the B1 input rows; only the explicitly requested gravitational coupling, metric, charge-variation controls and numerical resolution vary.

The manifest records the full run history, source/input/output SHA-256 values, cgroup `peak_sampled_bytes`, kernel `memory.peak`, process high-water mark, guard outcomes and failed/refused attempts. Two early admissions were refused before workload start because all reserved worker slots were occupied; they have no workload HWM, and later deliberate admissions have distinct run records. An initial supplementary SymPy writer failed because a gauge-field symbol shadowed the CLI-argument variable; its source and partial raw output are retained. The corrected writer completed. One optional secondary-neutral `kappa=0.03,R=70` cold-start collocation exhausted the node budget, with an invalid-frequency trial warning; that trial is retained and excluded, without retry. Its successful `R=35,50` results and independent finite-difference check remain available. The remainder of that optional batch was not executed; a saved-state independent discretization covers the secondary charged `R=50` result without replaying the collocation solve.

Process logs and completion-hook state stay in `_scratch/`; the durable package contains the cited raw numerical/symbolic outputs, scripts, configurations, reports, figure and manifest. No engine transcript, launch/checkpoint file, attachments or paper build directory is staged. Mechanical artifact hashing and archival do not rerun calculations. The B1 manifest's 880 artifact hashes are checked again at packaging. Git preservation checks use names/status and object IDs, never the preregistration contents.

The stationary evidence is substantially more precise than the live global charged-field test. The finite-box charged CoE bias is measured by flat and larger-box controls; the raw and explicitly paired values are both retained. No infinite-domain charged PDE equivalence bound at the collocation precision is claimed. B2 supplies a stress-consistent inertia/gravitational-response test of this **assumed covariant parent and supplied Einstein coupling**. It does not derive `G_ind`, the existence of a common-medium gravitational sector, two draining-mouth Newtonian attraction, non-axisymmetric stability, or any later-stage result. Papers 1–4, Stages 1A–1E, B1, R4 step 10, held-out 2PN and blind R3 remain outside the calculation.

**STOP:** package uncommitted for orchestrator audit and a fresh independent Claude Opus review. No author-run review or B2 clearance is claimed.
