# Path B Stage B3 — derivations and numerical methods

Review status: author calculations, independent review pending. B3 is uncommitted against B2 checkpoint `9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c`. The B2 checkpoint's literal accepted verdict was `SCOPED CLEAR`; it does not clear B3.

## 1. Scope, supplied quantities and units

This stage tests the assumed covariant parent `S_PathB` with supplied `G_ind`. It does **not** derive `G_ind`, UV nonlocal form factors, or attraction between draining mouths. The new tests concern nonspherical bound-field dynamics, electromagnetic interactions, responses to prescribed metrics, and geodesics of the nonlinear spherical parent spacetimes. They supply consistency tests of that parent; they do not supply the missing gravitational input for the draining-mouth model.

The material parameters are unchanged: primary `(eta_w, alpha_em)=(1,0.010)` and secondary `(2,0.010)`. No stabilizing term, damping, rigid core wall, or fitted material parameter is introduced. `kappa=8 pi G_ind chi_0^2/c^4` is varied only in the self-gravity sequence requested by the directive. Prescribed external metric/strain amplitudes, mesh parameters, perturbations and initial velocities are experimental controls, not changes to the parent.

Write `tau=m_Phi c t`, `x_hat=m_Phi x`, `u=chi/chi_0`, `psi_s=Phi_s/chi_0`, and `a_mu=q_e A_bar_mu/(hbar m_Phi)`, with species sign `s=+1,-1`. Numerical energy and momentum convert by `E_phys=(chi_0^2/m_Phi) E_hat` and `P_phys=(chi_0^2/(m_Phi c)) P_hat`. The physical species number is `Q_s=chi_0^2 Q_hat_s/(hbar m_Phi^2 c)`; electric charge is `q_e(Q_+-Q_-)`. Lengths, frequencies, charges and energies in the tables are hatted unless stated otherwise.

The normalized potential is

\[
 V(u,\psi)=\frac{(u^2-1)^2}{8\eta_w^2}+u^2\sum_s|\psi_s|^2.
\]

B1 profiles and B2 BVP states are read from their committed archives. No completed B1 or B2 numerical run is replayed. Stage B3's initial-data interpolation retains the B1 analytic Coulomb exterior. Finite grid and curved preparation can change the discretely measured initial charges/energy slightly; the raw values are retained, without silently renormalizing them to desired targets.

## 2. Exact canonical parent on a prescribed metric

Use the ADM convention

\[
 ds^2=N^2d\tau^2-\gamma_{ij}(dx^i+\beta^i d\tau)(dx^j+\beta^j d\tau),\qquad v_\gamma=\sqrt{\det\gamma}.
\]

Temporal gauge is `a_0=0`. Define `p_u=v_gamma (dot u-beta^i partial_i u)/N`, complex `p_s=v_gamma (dot psi_s-beta^i D_i psi_s)/N`, and the electric canonical density `Pi^i`. The real canonical momenta of `Re psi, Im psi` are `2 Re p, 2 Im p`. Consequently `Qhat_s` has density `-2 Im(psi_s^* p_s)`.

Direct Legendre transformation of the literal matter and Maxwell action gives

\[
\begin{split}
 H=\int d^3x\,\bigg\{&\frac{N}{v_\gamma}\left[\frac{p_u^2}{2}+\sum_s|p_s|^2+\frac{\alpha}{2}\gamma_{ij}\Pi^i\Pi^j\right]\\
 &+Nv_\gamma\left[\frac12\gamma^{ij}u_i u_j+\sum_s\gamma^{ij}(D_i\psi_s)^*D_j\psi_s+V+\frac{\gamma^{ik}\gamma^{jl}F_{ij}F_{kl}}{4\alpha}\right]\\
 &+\beta^i\left[p_u u_i+2\operatorname{Re}\sum_s p_s^*D_i\psi_s+\Pi^jF_{ij}\right]\bigg\}.
\end{split}
\]

The exact instantaneous constraint is

\[
 \partial_i\Pi^i=\sum_s s[-2\operatorname{Im}(\psi_s^*p_s)].
\]

The frozen-source/test preparation alone includes its separately supplied, time-independent source charge density on the right. Its source is the saved B2 solution, not an additional material or stabilizing law. This approximation does not evolve the source's matter or solve time-dependent Einstein equations.

Hamilton's equations are

\[
\begin{aligned}
 \dot u&=Np_u/v_\gamma+\beta^iu_i,\\
 \dot p_u&=\partial_i(Nv_\gamma\gamma^{ij}u_j+\beta^ip_u)-Nv_\gamma\left[\frac{u(u^2-1)}{2\eta_w^2}+2u\sum_s|\psi_s|^2\right],\\
 \dot\psi_s&=Np_s/v_\gamma+\beta^iD_i\psi_s,\\
 \dot p_s&=D_i(Nv_\gamma\gamma^{ij}D_j\psi_s+\beta^ip_s)-Nv_\gamma u^2\psi_s,\\
 \dot a_i&=N\alpha\gamma_{ij}\Pi^j/v_\gamma-\beta^jF_{ij},\\
 \dot\Pi^i&=\partial_j\left[Nv_\gamma F^{ji}_{\rm spatial}/\alpha+\beta^j\Pi^i-\beta^i\Pi^j\right]
 -2Nv_\gamma\sum_s s\operatorname{Im}(\psi_s^*\gamma^{ij}D_j\psi_s)+\beta^i\sum_s s\mathcal Q_s.
\end{aligned}
\]

The species continuity equation follows from these equations:

\[
 \dot{\mathcal Q}_s=-2\partial_i\operatorname{Im}(Nv_\gamma\psi_s^*\gamma^{ij}D_j\psi_s)+\partial_i(\beta^i\mathcal Q_s).
\]

The metric stress tensor is the same covariant tensor derived in B1/B2. The gauge-improved physical momentum is minus the coefficient of the shift in the Hamiltonian. This sign is relevant because the spatial covariant potential is minus the usual physical vector potential under the adopted conventions: `E_i=F_0i`, `B_x=-F_yz`, `B_y=F_xz`, `B_z=-F_xy`.

## 3. Cartesian lattice, initial constraint and conservative evolution

Matter resides on cell centers, gauge coordinates `theta_i=h a_i` on oriented links, electric momenta on dual faces, and magnetic curls on plaquettes. A link transports a species field by `U_ij=exp(i s theta_ij)`. Link differences replace `D_i psi`; the plaquette oriented curl replaces `h^2 F_ij`. On an orthogonal grid the coefficients are

\[
 k=\frac{N}{v_\gamma h^3},\quad v=Nv_\gamma h^3,\quad
 w_i=\frac{Nv_\gamma h}{\gamma_{ii}},\quad
 k_{E,i}=\frac{\alpha N\gamma_{ii}}{v_\gamma h},\quad
 w_{B,ij}=\frac{Nv_\gamma}{\alpha\gamma_{ii}\gamma_{jj}h}.
\]

Metric weights are evaluated at the appropriate node, link or plaquette. The implemented Hamiltonian is the weighted sum of canonical kinetic energies, the unmodified potential, squared covariant link differences and squared plaquette curls. Finite differences of this Hamiltonian independently check its canonical vector field on a random 3D fixture. The fixture's nonzero Gauss value after randomization is intentional: the check concerns the change of the constraint.

Exactly one elliptic solve initializes Gauss. Flat/homogeneous metrics use a 3D sine-transform Dirichlet solve for a correction to the analytic initial fields. Spatially varying metrics use a conjugate-gradient solve with a sine-transform preconditioner. The initial residual, solve status, iterations and boundary preparation are recorded. No constraint solve, projection or artificial damping is performed during evolution.

The potential subflow holds fields/gauge links fixed and updates momenta and link electric fields by the matching gauge current. The kinetic subflow holds momenta fixed and advances fields and links. Each preserves the discrete Gauss moment map and species charges algebraically. For nonzero shift, colored two-node matter subflows integrate a gauge-covariant two-by-two system exactly; the matching electric increment is the exact Hamiltonian endpoint-charge change. It is not a projection. Colored electromagnetic plaquette subflows have `H=(a.Pi)(b.theta)` with `a.b=0`, so their exact shears preserve the incidence identity `div curl=0`. Palindromic Strang composition is second order in time. Time-dependent metric weights are evaluated at the midpoint.

The first flat fixture encountered a scalar-broadcasting implementation error before its dynamical check. That source and output are preserved. The corrected flat, shift and TT fixtures are separate recorded runs. The failed run is not represented as a physical negative control.

Matter vacuum ghosts and a finite Hamiltonian electromagnetic boundary define the numerical box; they do not confine the physical core. Box tests and pre-reflection windows quantify finite-domain effects. Long-range initial elliptic data can influence the core immediately, regardless of the subsequent hyperbolic propagation window. No claim of causal isolation from the initial Gauss boundary is made.

All primary mesh comparisons vary `dt` with `h`; they are joint space-time convergence studies. Independent half-time-step controls at fixed `h` are reported separately. Conservation and convergence are numerical measurements, not acceptance tests against desired physical accelerations or coefficients.

## 4. Initial states and nonspherical/interaction observables

A boosted isolated profile uses the exact Lorentz slice `x_parallel'=gamma x_parallel` and phase `exp(i omega gamma v.x)`. Canonical scalar momenta use its covariant time derivative, including the self-consistent B1 electrostatic potential. The covariant spatial potential is `a_i=-gamma v_i a_rest`; transformed electric fields are initialized before the one Gauss correction. Multi-defect initial data superpose departures `u-1`, complex fields with stated phases, and isolated electromagnetic potentials; they are interaction release data, not an asserted exact static two-body solution.

The `l=1` perturbation is proportional to `(z/R_rms) exp[-r^2/(2R_rms^2)]`; the `l=2` perturbation to `(2z^2-x^2-y^2)/R_rms^2` times that envelope. Its amplitude is `10^-3`. Both trapped fields and the confining profile are deformed. The measured energy quadrupole is `Qzz=int H_density (2z^2-x^2-y^2) d^3x`; TT response uses `Qxx-Qyy=int H_density (x^2-y^2) d^3x`. Each staggered energy term is assigned its actual position. Charged global energy moments include long-range electromagnetic contributions; moments inside radii 8, 12 and 16 are also retained.

Stationary-reference subtraction, core amplitudes, quadrupole traces, charge-center trajectories, conservation and connected-component counts at three scalar-density levels are reported. A finite interval without breakup is not an asymptotic stability theorem or a calculation of every nonspherical eigenmode.

Axisymmetric interactions retain full dynamical `E_rho,E_z,B_phi` in the parity sector `A_phi=0`. Cylindrical weights follow by replacing `d^3x` with `2 pi rho d rho dz` in the same Hamiltonian. Pair cases include equal-sign, opposite-sign and neutral preparations, separations 16–28, independent boxes and meshes, and a relative-phase control for short-range scalar overlap. The initial boundary potential is a sum of isolated potentials; its residual finite-domain error is measured rather than assumed absent.

For each body, quadratic position fits use the full window, a late window, and an early window. Fits are made to charge centers, matter energy partitions, total energy partitions and localized energy centroids. For symmetric pairs, outward acceleration is half the difference of right and left accelerations. The separately derived point Coulomb comparison is `alpha Q1 Q2/(4 pi d^2 E_rest)`. Scalar overlap, partition conventions, internal electromagnetic/matter motion, release transients, finite box and lattice errors remain in the measured comparisons.

True 3D magnetic tests place bodies at transverse separation 20 and give them equal or opposite velocities along the perpendicular axis. Matched zero-velocity and neutral moving preparations are retained. At the initial transverse alignment, in the pointlike weak-acceleration comparison, transformed electric and magnetic fields together with transverse relativistic inertia give `a_perp=a_C(1-v1 v2)` for equal speed magnitudes, so the velocity-dependent shift is quadratic and reverses with current orientation. This instantaneous comparison does not drive the lattice and is not an exact finite-time fit formula: opposite velocities change the separation during evolution. An independent saved-field diagnostic computes `rho E` and `J cross B` separately from the actual covariant fields.

The gravity/electric superposition test freezes a saved B2 charged source at `kappa=0.03`, places the test at separation 20 or 28, and compares four preparations: both backgrounds, gravitational metric only, electric source only, and flat control. The residual is `a_both-a_gravity-a_electric+a_flat`. The frozen source charge is separately conserved in Gauss; the test and Maxwell fields evolve. Initial charges/energy, centroid definitions, mesh/box shifts and nonlinear finite-coupling effects qualify this source/test approximation. It is not a live Einstein two-body calculation.

## 5. Shift, TT work and static tidal response

For the supplied metric `g00=1`, `g0i=h_i`, `gij=-delta_ij`, exact inversion gives `N=sqrt(1+h.h)`, `beta=-h`, `gamma_ij=delta_ij`. With `h=(-B_g y/2,B_g x/2,0)`, the point-geodesic comparison at the origin follows directly from the Christoffels. The live-field measurement uses field/velocity reversal, stationary and zero-shift controls, both compositions and grid refinement. The ratio `a_perp/(v B_g)` is measured, not prescribed.

With the locked Ricci/EH sign, linearization gives the stationary Lorenz-gauge equation `Delta h0i=-2 kappa T^{0i}` and its Green-function solution. A moving source requires the retarded linearized solution; the instantaneous expression is its leading slow-motion limit. A prescribed uniform shift field tests response, separately from deriving its source.

For homogeneous TT strain, `gamma=diag(1+h_+,1-h_+,1)`, `N=1`, `beta=0`, and `sqrt(gamma)=sqrt(1-h_+^2)`. The exact work identity is

\[
 \frac{dH}{d\tau}=-\frac12\dot h_+\int d^3x\sqrt{\gamma}(T^{xx}-T^{yy}).
\]

The expression with bare coordinate measure is exact only if `T` denotes the densitized tensor, or at leading weak-strain order. Independent tensor-sector and metric-derivative forms of the lattice power are recorded, together with the integrated energy-work residual and time refinement. The response is to prescribed spatially homogeneous strain, not a solved propagating vacuum gravitational wave. Drive-frequency projections include undamped transients; they are not silently identified with steady-state susceptibilities.

The static tidal control uses a trace-free quadratic potential near the core, smoothly cut off in space and ramped in time; its coupling is solely through `N=exp(U)`, `gamma_ij=exp(-2U) delta_ij`. The scalar potential is unchanged. Opposite signs, two amplitudes, meshes, cutoff radii and longer causal windows are retained. `Qzz/strength` is a finite-window tidal response diagnostic. Time oscillations and core-radius/domain sensitivity are reported. No equilibrium or universal infinite-domain charged Love number is inferred from an undamped transient.

## 6. Nonlinear spherical gravity and optical/orbital calculations

The new fixed-charge BVP sequence reuses B2 equations and saved states, with new `kappa` values and frequencies determined by the charge constraints. It extends toward stronger compactness without retuning material parameters. Independent R=70 collocation and finite-difference Newton solutions test the new states. Successful solutions and unsuccessful Newton/collocation or memory-limited attempts are distinguished. A failed continuation is a numerical endpoint, not proof of a physical turning point or nonexistence.

The exact exterior is `A(r)=F(r)=1-2m/r+q2/r^2`, with `m=kappa M_ADM/(8 pi)` and `q2=kappa alpha Qnet^2/(32 pi^2)`. The interior comes from the numerical fields and metric, not a point-mass replacement. In isotropic coordinates,

\[
 \frac{d\log\rho}{dr}=\frac{1}{r\sqrt F},\qquad
 r=\rho+m+\frac{m^2-q2}{4\rho}\quad\hbox{in the exterior}.
\]

The radial ODE is integrated through the interior. Exterior Einstein-Maxwell ODE integration and coordinate mapping independently generate samples for free `1/rho`–`1/rho^3` coefficient fits, with additional polynomial orders, ranges and tolerances. Across compositions/couplings the coefficients are resolved into mass and charge-squared columns. Neither their values nor the fixed-charge binding coefficients are imposed on the fit. Binding fits include a free intercept and `kappa`, `kappa^2`, optionally higher terms; sensitivity to retained order and coupling range is explicit.

For null rays with conserved `E=1,L=b`,

\[
 \dot r^2=F(1/A-b^2/r^2),\quad
 \frac{d\varphi}{dr}=\frac{b}{r^2\sqrt{F(1/A-b^2/r^2)}},\quad
 \frac{d\tau}{dr}=\frac{1}{A\sqrt{F(1/A-b^2/r^2)}}.
\]

The turning root is solved numerically. `r=r0/cos(theta)` removes the endpoint square root. Multiple quadrature tolerances and outer radii are retained. Finite-angle flat subtraction removes the flat truncation angle but does not assert zero gravitational exterior remainder. The numerical core is compared separately with RN formally extended inward at the same measured mass and charge. The RN comparison brackets its outer scattering root outside any photon sphere. Eikonal Maxwell follows the null principal symbol; finite-frequency condensate dispersion is outside this geodesic calculation.

Shapiro results distinguish fixed impact parameter from fixed emitter/receiver endpoints. The fitted delay fixes both endpoints at areal radius R and their angular separation to that of a flat trajectory with impact `b0`; it solves for the actual conserved `b` and subtracts `2 sqrt(R^2-b0^2)`. Finite coordinate/endpoint terms differ from an isotropic-endpoint convention. Deflection and fixed-endpoint delay coefficients are fitted freely in mass and charge-squared powers, with higher-order and range controls.

For timelike neutral probes,

\[
 \dot r^2=F(E^2/A-1-L^2/r^2),\quad
 L^2=\frac{A(r_a)-A(r_p)}{A(r_p)/r_p^2-A(r_a)/r_a^2},\quad E^2=A(r_p)(1+L^2/r_p^2).
\]

Use `rp=p_orb/(1+e)`, `ra=p_orb/(1-e)` and a cosine anomaly to regularize the two turning points. Exterior polynomial factorization reduces endpoint cancellation; its raw remainder is recorded. The advance is twice the periapsis-to-apoapsis angle minus `2 pi`. The fit includes the leading `q2/(m p_orb)` term as well as mass-squared, charge-squared and higher mixed terms; omitting the leading charge contribution would mis-specify the fit. Circular orbits obey `L^2=r^3 A'/(2A-rA')`, `E^2=2A^2/(2A-rA')`, `Omega^2=A'/(2r)`. These are neutral geodesic probes of charged or neutral source spacetimes; material Lorentz forces are measured separately in the live-field sector.

## 7. Reproducibility, uncertainty and preservation

All CAS, BVP, geodesic, PDE, analysis and plotting workloads use the guarded runner with zero swap and no wall/CPU/inactivity deadlines. The manifest records exact commands, source/config/data hashes, every run outcome, sampled peak memory and kernel HWM. Unsuccessful runs and pre-child admission refusals remain explicit. No failed calculation is turned into a physics-target assertion.

Raw results are emitted before numerical validity checks. Deterministic model/range, window, box, grid, quadrature and time-step spreads are sensitivity ranges, not statistical confidence intervals. With only two spatial resolutions, an assumed-order extrapolation cannot itself measure the convergence order; raw shifts and the separate time controls remain visible.

Raw JSON outputs are archived losslessly. Full initial/final fields are retained as chunked numeric JSON with original dtype/shape and per-chunk reconstructed-byte checks, alongside unchanged local NPZ files. The manifest links all durable artifacts and checks all 880 B1 hash entries, 774 current B2 hashes and 9 historical preserved-path hashes. Runtime launch/watcher/resource process records stay under `_scratch`; their relevant provenance and resource measurements enter the durable manifest.

The preregistration remains unread. Locked Papers 1–4, Stages 1A–1E, B1/B2, paused R4 step 10 and blind R3 are preserved. Stage B3 remains uncommitted and awaits orchestrator audit and fresh independent Claude Opus review.
