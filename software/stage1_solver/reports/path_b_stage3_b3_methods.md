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

## 8. State selection and numerical observations

Full-precision raw arrays, fit residuals and every variant are in the data archive. Numeric strings below use Python round-trip representations; sensitivity tables are deterministic comparisons, not statistical confidence intervals.

| state | eta | w+ | w− | Eflat | Q+ | Q− | fEM | Rrms |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| neutral | 1.0 | 0.75 | 0.75 | 144.80398281298096 | 79.18262540078426 | 79.18262540078427 | 1.2431784589998507e-34 | 2.8512680178364906 |
| charged | 1 | 0.75 | 0.75 | 186.88262703609254 | 208.59983626497225 | 0.0 | 0.030528511129415792 | 2.9852376897273305 |
| high_em | 1 | 0.6691073772199654 | 0.75 | 350.0467885647227 | 441.48457316562366 | 0.0 | 0.06349883916331052 | 3.373092892724695 |
| partial | 1 | 0.75 | 0.7022342446560926 | 160.71621504805523 | 133.29143441770736 | 45.21006699277308 | 0.006461951885948147 | 2.881812454389203 |
| secondary_neutral | 2 | 0.75 | 0.75 | 68.30309334429326 | 37.46262769074688 | 37.46262769074681 | 8.440498532163065e-33 | 3.1251803175469726 |
| secondary_charged | 2 | 0.75 | 0.75 | 74.45487708660121 | 82.09974240518257 | 0.0 | 0.011267412064996717 | 3.1669593691517837 |

### 8.1 Conservation and stationary controls

Time-dependent metric runs are judged by the recorded work balance as well as raw H(t); their H change is not called conservation drift. Initial Gauss boundaries and solve residuals are in each raw output.

| run | h | dt | max relative H change | max work residual | max Gauss density | max relative Q+ change | max relative Q− change |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3d_rest_charged_box30_long | 0.6 | 0.05 | 7.460415409887844e-07 | 7.460415409966712e-07 | 3.9577394859322715e-14 | 8.881784197001252e-16 | — |
| 3d_rest_charged_dt_half | 0.6 | 0.025 | 1.8002588797472185e-07 | 1.800258879872492e-07 | 5.4740163019712584e-14 | 7.771561172376096e-16 | — |
| 3d_rest_charged_h04 | 0.4 | 0.03333333333333333 | 1.4830802852472402e-07 | 1.483080285630752e-07 | 7.681572392059798e-14 | 1.9984014443252818e-15 | — |
| 3d_rest_charged_h06 | 0.6 | 0.05 | 7.47255560318294e-07 | 7.472555603668936e-07 | 3.186751274387024e-14 | 6.661338147750939e-16 | — |
| 3d_rest_high_em_dt_half | 0.6 | 0.025 | 9.924452881726609e-08 | 9.924452876347952e-08 | 8.069676614173593e-14 | 4.440892098500626e-16 | — |
| 3d_rest_high_em_h04 | 0.4 | 0.03333333333333333 | 8.188590827629127e-08 | 8.188590827234812e-08 | 1.2522535092207574e-13 | 8.881784197001252e-16 | — |
| 3d_rest_high_em_h06 | 0.6 | 0.05 | 4.0632614339841666e-07 | 4.0632614332055125e-07 | 5.358368070239472e-14 | 7.771561172376096e-16 | — |
| 3d_rest_neutral_box30_long | 0.6 | 0.05 | 9.410049117697383e-07 | 9.410049116783432e-07 | 9.748867418854864e-15 | 8.881784197001252e-16 | 1.1102230246251565e-15 |
| 3d_rest_neutral_dt_half | 0.6 | 0.025 | 2.2597582027827912e-07 | 2.2597582019746188e-07 | 6.994037344304868e-15 | 1.1102230246251565e-15 | 1.1102230246251565e-15 |
| 3d_rest_neutral_h04 | 0.4 | 0.03333333333333333 | 1.8681265623321508e-07 | 1.868126561584141e-07 | 7.165733370257778e-15 | 1.5543122344752192e-15 | 1.9984014443252818e-15 |
| 3d_rest_neutral_h06 | 0.6 | 0.05 | 9.402808001102159e-07 | 9.402808000153592e-07 | 7.431204049226024e-15 | 8.881784197001252e-16 | 1.1102230246251565e-15 |

### 8.2 Nonspherical finite-time response

The component count is an explicitly threshold-dependent diagnostic. Quadrupole envelopes and core changes should be read with the stationary, grid and box controls. No desired boundedness criterion is enforced in the integrator.

| run | ell | h | L | max |ΔQzz|/(εER²) | late/early envelope | max components (0.1,0.25,0.5) |
| --- | --- | --- | --- | --- | --- | --- |
| 3d_l1_charged_h0p4 | 1 | 0.4 | 24 | 0.001116218263573277 | 2.106197343414472 | 1, 1, 1 |
| 3d_l1_charged_h0p6 | 1 | 0.6 | 24 | 0.001076963303588732 | 2.0955202403177595 | 1, 1, 1 |
| 3d_l1_high_em_h0p4 | 1 | 0.4 | 24 | 0.0014478784291563098 | 2.5860292849192654 | 1, 1, 1 |
| 3d_l1_high_em_h0p6 | 1 | 0.6 | 24 | 0.0013743891456638735 | 2.554263955511191 | 1, 1, 1 |
| 3d_l1_neutral_h0p4 | 1 | 0.4 | 24 | 0.0010354394907328647 | 1.9860604732026175 | 1, 1, 1 |
| 3d_l1_neutral_h0p6 | 1 | 0.6 | 24 | 0.0009984620581278045 | 1.9735870914757128 | 1, 1, 1 |
| 3d_l2_charged_box30 | 2 | 0.6 | 30 | 0.9498171259286217 | 0.9594200372642774 | 1, 1, 1 |
| 3d_l2_charged_h0p4 | 2 | 0.4 | 24 | 0.9502382611337412 | 0.9647137209028025 | 1, 1, 1 |
| 3d_l2_charged_h0p6 | 2 | 0.6 | 24 | 0.9491583614232658 | 0.9607758957873367 | 1, 1, 1 |
| 3d_l2_high_em_box30 | 2 | 0.6 | 30 | 1.0005024927270023 | 1.0383777156025096 | 1, 1, 1 |
| 3d_l2_high_em_h0p4 | 2 | 0.4 | 24 | 1.001291908217536 | 1.0398971940905712 | 1, 1, 1 |
| 3d_l2_high_em_h0p6 | 2 | 0.6 | 24 | 1.002099525556069 | 1.0417784240932781 | 1, 1, 1 |
| 3d_l2_neutral_box30 | 2 | 0.6 | 30 | 0.9520756421200516 | 0.9065334404322631 | 1, 1, 1 |
| 3d_l2_neutral_h0p4 | 2 | 0.4 | 24 | 0.9533325375247063 | 0.9170704405566015 | 1, 1, 1 |
| 3d_l2_neutral_h0p6 | 2 | 0.6 | 24 | 0.9520756421200386 | 0.906533440429289 | 1, 1, 1 |

The dipolar response is also visible in the charge-number centroid; Qzz alone does not characterize an l=1 perturbation. Core amplitude extrema and endpoints below are direct samples, not fitted mode amplitudes.

| run | min z charge-center | max z charge-center | u core initial | u core final | u core min/max | |Phi+| initial | |Phi+| final | |Phi+| min/max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3d_l1_charged_h0p4 | 0.0007112260187277287 | 0.0009962287740906326 | 0.058924337597661455 | 0.05793145504481589 | 0.05674593262843185, 0.060202658378618434 | 1.356804689049948 | 1.3636821913480774 | 1.356804689049948, 1.3647519770146506 |
| 3d_l1_charged_h0p6 | 0.0007115282449503726 | 0.0009952131279879017 | 0.06360876579121372 | 0.061225882962350944 | 0.05885057659603528, 0.06620527626636369 | 1.3415387890038906 | 1.3569469131948877 | 1.3415387890038906, 1.3592948180121442 |
| 3d_l1_high_em_h0p4 | 0.000819627979950965 | 0.0011330800014928016 | 0.005538052651341457 | 0.0058218734820448355 | 0.004706443542033633, 0.006743461578071701 | 1.6904667595959242 | 1.694416766642812 | 1.6900826539538287, 1.6961544175100107 |
| 3d_l1_high_em_h0p6 | 0.0008198274246612156 | 0.0011301527321729377 | 0.0062587518640653 | 0.006906929394002142 | 0.004676204050942493, 0.008693524032775046 | 1.6785764190355013 | 1.6873812971328095 | 1.6779278512611788, 1.6914445794629995 |
| 3d_l1_neutral_h0p4 | 0.0006883058344190392 | 0.0009328227110213437 | 0.10875428377025921 | 0.10614764109228021 | 0.10529962345087163, 0.10937628620047624 | 0.8879897255939038 | 0.8941471731810341 | 0.8879897255939038, 0.8952577544159199 |
| 3d_l1_neutral_h0p6 | 0.0006887104554833761 | 0.0009326583958093658 | 0.11598048099705849 | 0.10997169497349576 | 0.10835133565114814, 0.11706000872906575 | 0.8757608846561417 | 0.8894670814242929 | 0.8757608846561417, 0.8919051648657201 |
| 3d_l2_charged_box30 | -1.104390971597215e-17 | 1.0158775801925054e-16 | 0.06360846955200128 | 0.06122588842380445 | 0.0588504441794119, 0.06620536472606434 | 1.341538364591393 | 1.3569468693469846 | 1.341538364591393, 1.3592945124932392 |
| 3d_l2_charged_h0p4 | -1.5100952889519167e-17 | 1.6265043703155066e-17 | 0.05892403736028862 | 0.05793146119738796 | 0.05674579213112606, 0.06020274920350674 | 1.3568042561801674 | 1.3636821494720976 | 1.3568042561801674, 1.3647516797992065 |
| 3d_l2_charged_h0p6 | -5.103037461465286e-17 | 3.25806022703873e-17 | 0.06360846955200128 | 0.061225888422608815 | 0.0588504441792221, 0.06620536472477932 | 1.341538364591393 | 1.3569468693554134 | 1.341538364591393, 1.3592945125064797 |
| 3d_l2_high_em_box30 | -7.757062730265331e-17 | 2.5752061262521304e-17 | 0.006258425736059836 | 0.0069069507813871904 | 0.004676167754064994, 0.008693522193322778 | 1.678575868157271 | 1.6873811352849784 | 1.6779279421921243, 1.6914438877010183 |
| 3d_l2_high_em_h0p4 | -3.2511436796493454e-17 | 3.091917847350828e-19 | 0.005537724128375721 | 0.00582189244129214 | 0.004706413344817752, 0.006743454543752643 | 1.6904662011464144 | 1.694416588750476 | 1.6900827548288393, 1.696153691776556 |
| 3d_l2_high_em_h0p6 | -1.5852342126090572e-16 | 8.512064927608991e-18 | 0.006258425736059836 | 0.00690695078075974 | 0.0046761677533443706, 0.008693522192225085 | 1.678575868157271 | 1.687381135313995 | 1.6779279422162745, 1.6914438877536657 |
| 3d_l2_neutral_box30 | -1.4903866243798222e-17 | 2.6724077039593057e-17 | 0.1159802059933841 | 0.10997170370342728 | 0.10835129469990479, 0.11706018675177135 | 0.8757606122217594 | 0.8894670542259923 | 0.8757606122217594, 0.8919051072143196 |
| 3d_l2_neutral_h0p4 | -9.938865901516501e-18 | 1.5454314224941064e-17 | 0.10875400394904355 | 0.10614765099802884 | 0.10529957288924388, 0.10937646945348244 | 0.887989446795135 | 0.8941471459651456 | 0.887989446795135, 0.8952576961886205 |
| 3d_l2_neutral_h0p6 | -1.549681665550612e-17 | 2.4470944247723653e-17 | 0.1159802059933841 | 0.10997170370342728 | 0.10835129469990479, 0.11706018675177135 | 0.8757606122217594 | 0.8894670542259923 | 0.8757606122217594, 0.8919051072143196 |

### 8.3 Coulomb interaction, boxes, meshes and neutral controls

The table uses the full fit window; early and late windows and each individual acceleration are retained in analysis.json. Charge and total-energy partitions are shown side by side. The nominal neutral state has a tiny stored Q+−Q− roundoff residual. Ratios to its correspondingly tiny Coulomb comparison are meaningless: the original analysis retains those raw ratios, while this table marks them inapplicable and reports the absolute acceleration.

| run | d | a charge-center | a total-energy partition | point Coulomb | charge-center ratio |
| --- | --- | --- | --- | --- | --- |
| axis_pair_charged_phase_pi2 | 16.0 | 0.0007035311244489798 | 0.000715319865738946 | 0.0007237843138318996 | 0.9720176453179896 |
| axis_pair_charged_s-1_d16p0_h0p2_R24p0 | 16.0 | -0.0007218729247663921 | -0.0007342791024573263 | -0.0007237843138318996 | 0.9973591731279887 |
| axis_pair_charged_s-1_d16p0_h0p2_R36p0 | 16.0 | -0.0007218989305955068 | -0.0007341866184611158 | -0.0007237843138318996 | 0.9973951034854416 |
| axis_pair_charged_s-1_d16p0_h0p3_R24p0 | 16.0 | -0.0007226464961310264 | -0.0007338443872646312 | -0.0007237843138318996 | 0.9984279602650556 |
| axis_pair_charged_s-1_d16p0_h0p3_R36p0 | 16.0 | -0.0007227047611138577 | -0.0007337857773462305 | -0.0007237843138318996 | 0.9985084607425015 |
| axis_pair_charged_s-1_d20p0_h0p2_R24p0 | 20.0 | -0.0004565732764386031 | -0.00046532031333627785 | -0.0004632219608524157 | 0.9856468713150436 |
| axis_pair_charged_s-1_d20p0_h0p2_R36p0 | 20.0 | -0.00045660135579117 | -0.00046523775481289444 | -0.0004632219608524157 | 0.9857074888050158 |
| axis_pair_charged_s-1_d20p0_h0p3_R24p0 | 20.0 | -0.0004569994546872467 | -0.00046489752688683893 | -0.0004632219608524157 | 0.986566901634546 |
| axis_pair_charged_s-1_d20p0_h0p3_R36p0 | 20.0 | -0.00045706239895843405 | -0.000464851376438989 | -0.0004632219608524157 | 0.9867027852422047 |
| axis_pair_charged_s-1_d24p0_h0p2_R24p0 | 24.0 | -0.00031685460365135935 | -0.00032284618495910153 | -0.000321681917258622 | 0.9849935189133381 |
| axis_pair_charged_s-1_d24p0_h0p2_R36p0 | 24.0 | -0.0003168833104191201 | -0.0003227713848581508 | -0.000321681917258622 | 0.9850827585199824 |
| axis_pair_charged_s-1_d24p0_h0p3_R24p0 | 24.0 | -0.00031711585454162304 | -0.00032253028592205927 | -0.000321681917258622 | 0.985805659342275 |
| axis_pair_charged_s-1_d24p0_h0p3_R36p0 | 24.0 | -0.0003171802417976816 | -0.00032249260915055906 | -0.000321681917258622 | 0.9860058174879591 |
| axis_pair_charged_s-1_d28p0_h0p2_R24p0 | 28.0 | -0.00023273296909068534 | -0.0002370744218739705 | -0.00023633773512878354 | 0.9847473953487202 |
| axis_pair_charged_s-1_d28p0_h0p2_R36p0 | 28.0 | -0.00023276142296798876 | -0.00023700646908709127 | -0.00023633773512878354 | 0.9848677903304524 |
| axis_pair_charged_s-1_d28p0_h0p3_R24p0 | 28.0 | -0.00023290067527016213 | -0.0002368183094557746 | -0.00023633773512878354 | 0.9854569992525801 |
| axis_pair_charged_s-1_d28p0_h0p3_R36p0 | 28.0 | -0.000232964529521462 | -0.0002367870892859993 | -0.00023633773512878354 | 0.98572718146138 |
| axis_pair_charged_s1_d16p0_h0p2_R24p0 | 16.0 | 0.0006108566111264035 | 0.0006441833740962163 | 0.0007237843138318996 | 0.8439760291189127 |
| axis_pair_charged_s1_d16p0_h0p2_R36p0 | 16.0 | 0.000610912431944782 | 0.0006430421717445195 | 0.0007237843138318996 | 0.8440531526725898 |
| axis_pair_charged_s1_d16p0_h0p3_R24p0 | 16.0 | 0.0006127877788019767 | 0.000643250244132694 | 0.0007237843138318996 | 0.846644182653975 |
| axis_pair_charged_s1_d16p0_h0p3_R36p0 | 16.0 | 0.0006128746310181603 | 0.0006421451017551443 | 0.0007237843138318996 | 0.8467641800268438 |
| axis_pair_charged_s1_d20p0_h0p2_R24p0 | 20.0 | 0.0004508116041269394 | 0.00045963114752082374 | 0.0004632219608524157 | 0.9732086175218487 |
| axis_pair_charged_s1_d20p0_h0p2_R36p0 | 20.0 | 0.00045084070424109446 | 0.0004588360972013815 | 0.0004632219608524157 | 0.9732714386240726 |
| axis_pair_charged_s1_d20p0_h0p3_R24p0 | 20.0 | 0.00045126002899326307 | 0.0004591797708456516 | 0.0004632219608524157 | 0.9741766736681905 |
| axis_pair_charged_s1_d20p0_h0p3_R36p0 | 20.0 | 0.0004513220316898507 | 0.00045842076543924234 | 0.0004632219608524157 | 0.9743105246118581 |
| axis_pair_charged_s1_d24p0_h0p2_R24p0 | 24.0 | 0.0003163127624045593 | 0.00032186240749894845 | 0.000321681917258622 | 0.9833091182127404 |
| axis_pair_charged_s1_d24p0_h0p2_R36p0 | 24.0 | 0.00031633889748649657 | 0.00032133315038695927 | 0.000321681917258622 | 0.9833903633202055 |
| axis_pair_charged_s1_d24p0_h0p3_R24p0 | 24.0 | 0.0003165774153995849 | 0.0003215454651704215 | 0.000321681917258622 | 0.9841318346317451 |
| axis_pair_charged_s1_d24p0_h0p3_R36p0 | 24.0 | 0.0003166357671240939 | 0.00032105061176463973 | 0.000321681917258622 | 0.9843132303564606 |
| axis_pair_charged_s1_d28p0_h0p2_R24p0 | 28.0 | 0.0002325993627116633 | 0.00023670513242651716 | 0.00023633773512878354 | 0.9841820756423719 |
| axis_pair_charged_s1_d28p0_h0p2_R36p0 | 28.0 | 0.00023262305014620105 | 0.00023633591469663886 | 0.00023633773512878354 | 0.9842823026946657 |
| axis_pair_charged_s1_d28p0_h0p3_R24p0 | 28.0 | 0.00023277646211013702 | 0.0002364574103741998 | 0.00023633773512878354 | 0.984931424443473 |
| axis_pair_charged_s1_d28p0_h0p3_R36p0 | 28.0 | 0.00023282959288024814 | 0.000236119261227952 | 0.00023633773512878354 | 0.9851562331058823 |
| axis_pair_neutral_phase_pi2 | 16.0 | -4.2320002011061575e-06 | -3.6355871195191392e-06 | 4.335209226945937e-36 | — |
| axis_pair_neutral_s1_d16p0_h0p2_R24p0 | 16.0 | -7.783194785596147e-05 | -6.538187523806786e-05 | 4.335209226945937e-36 | — |
| axis_pair_neutral_s1_d16p0_h0p2_R36p0 | 16.0 | -7.783194785647862e-05 | -6.538187523865888e-05 | 4.335209226945937e-36 | — |
| axis_pair_neutral_s1_d16p0_h0p3_R24p0 | 16.0 | -7.697886908083474e-05 | -6.568628818623352e-05 | 4.335209226945937e-36 | — |
| axis_pair_neutral_s1_d16p0_h0p3_R36p0 | 16.0 | -7.697886908201171e-05 | -6.568628818700201e-05 | 4.335209226945937e-36 | — |
| axis_pair_neutral_s1_d20p0_h0p2_R24p0 | 20.0 | -4.175785424326085e-06 | -3.5000187404988805e-06 | 2.7745339052453993e-36 | — |
| axis_pair_neutral_s1_d20p0_h0p2_R36p0 | 20.0 | -4.1757854247693545e-06 | -3.5000187404988814e-06 | 2.7745339052453993e-36 | — |
| axis_pair_neutral_s1_d20p0_h0p3_R24p0 | 20.0 | -4.147307703922694e-06 | -3.525857431570395e-06 | 2.7745339052453993e-36 | — |
| axis_pair_neutral_s1_d20p0_h0p3_R36p0 | 20.0 | -4.147307704074763e-06 | -3.5258574318425596e-06 | 2.7745339052453993e-36 | — |
| axis_pair_neutral_s1_d24p0_h0p2_R24p0 | 24.0 | -2.40494875081998e-07 | -2.0162847608064933e-07 | 1.9267596564204163e-36 | — |
| axis_pair_neutral_s1_d24p0_h0p2_R36p0 | 24.0 | -2.404948758207802e-07 | -2.0162847622840576e-07 | 1.9267596564204163e-36 | — |
| axis_pair_neutral_s1_d24p0_h0p3_R24p0 | 24.0 | -2.379430517108315e-07 | -2.02519351635153e-07 | 1.9267596564204163e-36 | — |
| axis_pair_neutral_s1_d24p0_h0p3_R36p0 | 24.0 | -2.3794305095047645e-07 | -2.025193511766498e-07 | 1.9267596564204163e-36 | — |
| axis_pair_neutral_s1_d28p0_h0p2_R24p0 | 28.0 | -1.4439316584836128e-08 | -1.2107646166178985e-08 | 1.4155785230843877e-36 | — |
| axis_pair_neutral_s1_d28p0_h0p2_R36p0 | 28.0 | -1.4439316584836128e-08 | -1.210764690496116e-08 | 1.4155785230843877e-36 | — |
| axis_pair_neutral_s1_d28p0_h0p3_R24p0 | 28.0 | -1.4256947574909979e-08 | -1.214225616479006e-08 | 1.4155785230843877e-36 | — |
| axis_pair_neutral_s1_d28p0_h0p3_R36p0 | 28.0 | -1.4256947722655274e-08 | -1.2142256175816408e-08 | 1.4155785230843877e-36 | — |

### 8.4 True 3D magnetic interaction

Matched stationary subtraction is performed at the same h and box. Neutral moving data expose overlap/lattice effects. The independent field-force table separates electric and magnetic terms before any pointlike comparison.

| run | v | orientation | a⊥ | Δa⊥ | Δa⊥/v² | point magnetic comparison |
| --- | --- | --- | --- | --- | --- | --- |
| 3d_pair_charged_box36_v0p0_s1 | 0.0 | 1 | 0.0004548776207298468 | 0.0 | — | -0.0 |
| 3d_pair_charged_box36_v0p2_s-1 | 0.2 | -1 | 0.00046500946844112075 | 1.0131847711273927e-05 | 0.0002532961927818481 | 1.852887843409663e-05 |
| 3d_pair_charged_box36_v0p2_s1 | 0.2 | 1 | 0.0004372852769175432 | -1.7592343812303636e-05 | -0.0004398085953075908 | -1.852887843409663e-05 |
| 3d_pair_charged_h0p4_v0p0_s1 | 0.0 | 1 | 0.0004593004316012931 | 0.0 | — | -0.0 |
| 3d_pair_charged_h0p4_v0p1_s-1 | 0.1 | -1 | 0.0004619800763826458 | 2.679644781352665e-06 | 0.00026796447813526644 | 4.632219608524158e-06 |
| 3d_pair_charged_h0p4_v0p1_s1 | 0.1 | 1 | 0.000454780144331312 | -4.5202872699811225e-06 | -0.00045202872699811214 | -4.632219608524158e-06 |
| 3d_pair_charged_h0p4_v0p2_s-1 | 0.2 | -1 | 0.00046939930371949585 | 1.0098872118202739e-05 | 0.0002524718029550684 | 1.852887843409663e-05 |
| 3d_pair_charged_h0p4_v0p2_s1 | 0.2 | 1 | 0.0004412647751273891 | -1.8035656473904004e-05 | -0.0004508914118476 | -1.852887843409663e-05 |
| 3d_pair_charged_h0p6_v0p0_s1 | 0.0 | 1 | 0.0004548799685458844 | 0.0 | — | -0.0 |
| 3d_pair_charged_h0p6_v0p1_s-1 | 0.1 | -1 | 0.0004575687440702386 | 2.688775524354193e-06 | 0.00026887755243541924 | 4.632219608524158e-06 |
| 3d_pair_charged_h0p6_v0p1_s1 | 0.1 | 1 | 0.000450466200797836 | -4.4137677480483905e-06 | -0.00044137677480483894 | -4.632219608524158e-06 |
| 3d_pair_charged_h0p6_v0p2_s-1 | 0.2 | -1 | 0.000465011675815576 | 1.0131707269691627e-05 | 0.0002532926817422906 | 1.852887843409663e-05 |
| 3d_pair_charged_h0p6_v0p2_s1 | 0.2 | 1 | 0.00043728754693357717 | -1.7592421612307218e-05 | -0.00043981054030768033 | -1.852887843409663e-05 |
| 3d_pair_neutral_h0p4_v0p0_s1 | 0.0 | 1 | -3.602849442433947e-06 | 0.0 | — | -0.0 |
| 3d_pair_neutral_h0p4_v0p1_s-1 | 0.1 | -1 | -3.1982770661230027e-06 | 4.0457237631094417e-07 | 4.045723763109441e-05 | 2.7745339052454e-38 |
| 3d_pair_neutral_h0p4_v0p1_s1 | 0.1 | 1 | -3.5741259883622227e-06 | 2.87234540717242e-08 | 2.8723454071724196e-06 | -2.7745339052454e-38 |
| 3d_pair_neutral_h0p4_v0p2_s-1 | 0.2 | -1 | -2.208522279024405e-06 | 1.394327163409542e-06 | 3.4858179085238545e-05 | 1.10981356209816e-37 |
| 3d_pair_neutral_h0p4_v0p2_s1 | 0.2 | 1 | -3.487723877358055e-06 | 1.1512556507589188e-07 | 2.8781391268972966e-06 | -1.10981356209816e-37 |
| 3d_pair_neutral_h0p6_v0p0_s1 | 0.0 | 1 | -3.789912938995234e-06 | 0.0 | — | -0.0 |
| 3d_pair_neutral_h0p6_v0p1_s-1 | 0.1 | -1 | -3.367554833117428e-06 | 4.22358105877806e-07 | 4.223581058778059e-05 | 2.7745339052454e-38 |
| 3d_pair_neutral_h0p6_v0p1_s1 | 0.1 | 1 | -3.759751844381161e-06 | 3.0161094614073315e-08 | 3.016109461407331e-06 | -2.7745339052454e-38 |
| 3d_pair_neutral_h0p6_v0p2_s-1 | 0.2 | -1 | -2.3336593471063312e-06 | 1.4562535918889029e-06 | 3.640633979722256e-05 | 1.10981356209816e-37 |
| 3d_pair_neutral_h0p6_v0p2_s1 | 0.2 | 1 | -3.6689284736439644e-06 | 1.209844653512697e-07 | 3.0246116337817423e-06 | -1.10981356209816e-37 |

The finite Cartesian lattice breaks continuous translation symmetry at finite h. Its measured gauge-improved total momentum change, normalized by initial total energy so the antiparallel zero-momentum case is well defined, is an additional mesh/domain diagnostic. External-metric/source cases are not included in this conservation table because their backgrounds exchange momentum.

| flat two-body run | P initial | P final | max |P−P0|/H0 |
| --- | --- | --- | --- |
| 3d_pair_charged_box36_v0p0_s1 | 0.0, 0.0, 0.0 | 2.5700099314138957e-15, -1.622103189597333e-15, -4.901710756326905e-16 | 8.250489072273946e-18 |
| 3d_pair_charged_box36_v0p2_s-1 | -1.613653013042236e-17, -9.111288954099601e-15, 7.43809803649397e-19 | 1.0188868901493066e-16, -1.0455340155516359e-14, 1.0500624642452801e-15 | 1.3843892396760492e-16 |
| 3d_pair_charged_box36_v0p2_s1 | 7.775906155855979e-17, 74.24502897120334, 9.703637055698703e-18 | 1.2920260759477842e-16, 74.09032677899454, 6.88974659476911e-16 | 0.00040649967924879653 |
| 3d_pair_charged_h0p4_v0p0_s1 | 0.0, 0.0, 0.0 | 1.3868743235463207e-15, 2.0482937621895368e-15, 4.807187656424902e-16 | 6.751592958459589e-18 |
| 3d_pair_charged_h0p4_v0p1_s-1 | 4.751562727697643e-17, -3.152307915530447e-16, 5.095166300072567e-18 | -1.3795218704539806e-15, 1.3380785318192102e-15, -2.3419157389407598e-15 | 7.241562264770116e-17 |
| 3d_pair_charged_h0p4_v0p1_s1 | 5.956915056502495e-18, 36.88212253891063, -1.1514328930957448e-18 | 5.722701787277928e-16, 36.794836802530604, 7.513789155085338e-16 | 0.0002327201653674873 |
| 3d_pair_charged_h0p4_v0p2_s-1 | 3.830131199011342e-17, 1.8470061586495888e-15, 1.720352652907158e-17 | 6.26282828955979e-16, -2.9828000114958445e-14, -7.474598449841912e-16 | 1.6483432222494816e-16 |
| 3d_pair_charged_h0p4_v0p2_s1 | -1.0337376899630989e-17, 74.8575345831701, 6.864698955600461e-18 | 1.8257915100542315e-16, 74.67910658282669, 2.4059912048507616e-16 | 0.00046863853735896273 |
| 3d_pair_charged_h0p6_v0p0_s1 | 0.0, 0.0, 0.0 | 2.905474486838385e-15, -8.962060407640668e-16, 2.9522605271078145e-16 | 8.19444437235117e-18 |
| 3d_pair_charged_h0p6_v0p1_s-1 | -5.407319953394475e-17, 2.456706588732481e-15, 2.2563002232823627e-18 | 1.325847148188134e-15, 1.577297335454467e-15, -3.103421723459796e-16 | 4.057419254818669e-17 |
| 3d_pair_charged_h0p6_v0p1_s1 | -7.02725504766234e-17, 36.5679908804816, 3.528328718518561e-18 | 4.185963677184767e-15, 36.468245182443354, 1.227454427071611e-16 | 0.0002662612972660636 |
| 3d_pair_charged_h0p6_v0p2_s-1 | 1.5607850345726048e-16, 1.0426035612768264e-14, 4.6113282910834715e-18 | -8.3316145994603565e-16, 8.592270715787722e-15, 1.3495783039441829e-15 | 8.640383216463674e-17 |
| 3d_pair_charged_h0p6_v0p2_s1 | 5.4899122961531386e-17, 74.15651901929114, -7.350222928092319e-18 | 3.4502654681738252e-15, 73.94686240420131, 5.307787851622432e-16 | 0.0005513765890626003 |
| 3d_pair_neutral_h0p4_v0p0_s1 | 0.0, 0.0, 0.0 | -9.772468334455348e-17, -1.1514712933426853e-16, -2.4155147819769613e-16 | 1.626988597461541e-18 |
| 3d_pair_neutral_h0p4_v0p1_s-1 | 7.917622627034676e-18, -1.2687610226532208e-15, -1.506046003551589e-18 | -4.996554746015416e-16, -4.829604654906595e-15, 4.472122299567383e-16 | 4.921071463811884e-17 |
| 3d_pair_neutral_h0p4_v0p1_s1 | 1.6824328596235074e-17, 28.879145392809214, 1.6881536287134554e-18 | -3.5087014234332305e-16, 28.875152027669408, -6.804160071352825e-17 | 1.462081560459308e-05 |
| 3d_pair_neutral_h0p4_v0p2_s-1 | 1.5156780671971536e-19, -4.5532526624100015e-15, 8.576788903223801e-18 | 2.1445623252983534e-16, -8.77588412722614e-15, -2.1113110447581834e-16 | 1.1961834962062906e-16 |
| 3d_pair_neutral_h0p4_v0p2_s1 | -4.412401973744507e-17, 58.605564006216554, -1.485626789033937e-18 | 2.849208394230108e-17, 58.59556398478108, 7.966680869569391e-16 | 3.457372033414709e-05 |
| 3d_pair_neutral_h0p6_v0p0_s1 | 0.0, 0.0, 0.0 | -6.057763513588456e-16, -8.362958799817002e-17, 1.1988587872818655e-17 | 2.7360103953844863e-18 |
| 3d_pair_neutral_h0p6_v0p1_s-1 | -1.1002595173406829e-17, -4.159168302712143e-15, 4.925539967380552e-18 | 1.1928755569161717e-15, 4.030545707895475e-16, 8.326602024308099e-16 | 3.8854759528013795e-17 |
| 3d_pair_neutral_h0p6_v0p1_s1 | -5.937157918636478e-19, 28.596149734121752, 1.76929301203928e-18 | 1.5942697580825307e-16, 28.575436485428938, 2.704958749468188e-16 | 7.543398680346175e-05 |
| 3d_pair_neutral_h0p6_v0p2_s-1 | -3.430110925501868e-17, 8.404405530824856e-16, 4.059693489314731e-18 | 3.717625952120462e-16, -5.530167667711905e-15, 9.818997190263854e-16 | 4.0305699818600726e-17 |
| 3d_pair_neutral_h0p6_v0p2_s1 | -3.799545146779134e-17, 57.971608922145414, 9.80731380731309e-19 | -2.1799646099031376e-16, 57.91968674990376, -1.2371312605168054e-16 | 0.00017859519600806756 |

| run | left electric Fx | left magnetic Fx | right electric Fx | right magnetic Fx |
| --- | --- | --- | --- | --- |
| 3d_pair_charged_box36_v0p0_s1 | -0.0866644784236204 | 0.0 | 0.08666447842362034 | 0.0 |
| 3d_pair_charged_box36_v0p2_s-1 | -0.08844742080767441 | -0.0035594933016042016 | 0.08844742080767437 | 0.003559493301604209 |
| 3d_pair_charged_box36_v0p2_s1 | -0.08845094718364989 | 0.003475084858425716 | 0.08845094718364983 | -0.0034750848584257123 |
| 3d_pair_charged_h0p4_v0p0_s1 | -0.08661858180745084 | 0.0 | 0.08661858180745081 | 0.0 |
| 3d_pair_charged_h0p4_v0p1_s-1 | -0.08705383419542669 | -0.0008854488092314114 | 0.08705383419542667 | 0.0008854488092314124 |
| 3d_pair_charged_h0p4_v0p1_s1 | -0.08705482304316657 | 0.0008644226895170548 | 0.08705482304316647 | -0.0008644226895170542 |
| 3d_pair_charged_h0p4_v0p2_s-1 | -0.0884006587104173 | -0.0035944054848989857 | 0.08840065871041727 | 0.0035944054848989844 |
| 3d_pair_charged_h0p4_v0p2_s1 | -0.08840419590932906 | 0.0035090684683537613 | 0.08840419590932891 | -0.0035090684683537514 |
| 3d_pair_charged_h0p6_v0p0_s1 | -0.08666492192707824 | 0.0 | 0.08666492192707818 | 0.0 |
| 3d_pair_charged_h0p6_v0p1_s-1 | -0.08710038325293594 | -0.0008775675128898845 | 0.08710038325293575 | 0.0008775675128898854 |
| 3d_pair_charged_h0p6_v0p1_s1 | -0.08710137228624261 | 0.0008567317661252267 | 0.08710137228624248 | -0.0008567317661252278 |
| 3d_pair_charged_h0p6_v0p2_s-1 | -0.08844785335629698 | -0.0035594933016068944 | 0.08844785335629685 | 0.0035594933016068926 |
| 3d_pair_charged_h0p6_v0p2_s1 | -0.08845139138386908 | 0.0034750848584210138 | 0.08845139138386907 | -0.0034750848584210203 |
| 3d_pair_neutral_h0p4_v0p0_s1 | -1.7054919248452616e-34 | 0.0 | 1.7054919248452595e-34 | 0.0 |
| 3d_pair_neutral_h0p4_v0p1_s-1 | -1.5262416226989697e-34 | -1.2116111139777763e-36 | 1.526241622698968e-34 | 1.2116111139777757e-36 |
| 3d_pair_neutral_h0p4_v0p1_s1 | -1.8857488836023783e-34 | 2.5692967743097136e-36 | 1.8857488836023851e-34 | -2.5692967743097106e-36 |
| 3d_pair_neutral_h0p4_v0p2_s-1 | -2.399167315156076e-34 | -4.881833169177639e-36 | 2.399167315156073e-34 | 4.881833169177616e-36 |
| 3d_pair_neutral_h0p4_v0p2_s1 | -2.732539854914901e-34 | 1.5337640914764418e-35 | 2.7325398549149056e-34 | -1.533764091476442e-35 |
| 3d_pair_neutral_h0p6_v0p0_s1 | -2.431162525161455e-34 | 0.0 | 2.4311625251614583e-34 | 0.0 |
| 3d_pair_neutral_h0p6_v0p1_s-1 | -3.0450682669517033e-34 | -7.060207736412255e-36 | 3.0450682669517076e-34 | 7.060207736412252e-36 |
| 3d_pair_neutral_h0p6_v0p1_s1 | -2.3915067164054823e-34 | 1.8644419417988523e-36 | 2.3915067164054793e-34 | -1.8644419417988557e-36 |
| 3d_pair_neutral_h0p6_v0p2_s-1 | -1.4147591501274839e-34 | -5.8137769959714415e-36 | 1.414759150127485e-34 | 5.8137769959714415e-36 |
| 3d_pair_neutral_h0p6_v0p2_s1 | -1.6603910015456231e-34 | 1.5389247920807605e-35 | 1.660391001545622e-34 | -1.5389247920807597e-35 |

### 8.5 Static-source EM/gravity superposition

The table reports the charge-center full-window fit. Other centroid definitions, fit windows and preparation charges remain in the raw outputs. The residual includes finite-coupling, finite-size, preparation, lattice and boundary effects; it is not automatically a violation of point-probe universality.

| run | a both | a gravity | a electric | a flat | superposition residual | relative residual |
| --- | --- | --- | --- | --- | --- | --- |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_both | -0.0009278613152361138 | -0.0004946530168436441 | -0.00045553471377975124 | 5.226367322975371e-09 | 2.233164175460449e-05 | 0.02350208845451957 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_both | -0.0009283077939203317 | -0.0004946464293927317 | -0.00045604829191765056 | 1.1745257608088092e-08 | 2.239867264765869e-05 | 0.023559738699701637 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_both | -0.0009283148301316206 | -0.0004945762519725328 | -0.00045687099009812383 | 6.4797454724560386e-09 | 2.313889168450849e-05 | 0.02431934793124437 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_both | -0.00048055726173836747 | -0.0002564685037100637 | -0.00023178287961301528 | 2.5303941944273293e-08 | 7.719425526655794e-06 | 0.01580871195625312 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_both | -0.00048073349913351914 | -0.0002564591810935764 | -0.00023196701909165008 | 5.669028941011729e-08 | 7.749391341117452e-06 | 0.015862361303454402 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_both | -0.0004811512338881286 | -0.00025680325902998594 | -0.00023275457149474527 | 1.8819974442848886e-08 | 8.42541661104544e-06 | 0.017208934966034303 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_both | -6.206213042083773e-05 | -0.0004946530168436441 | 0.00045483762914622257 | 5.226367322975371e-09 | -2.2241516356093285e-05 | -0.023424681907114497 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_both | -6.162098145814934e-05 | -0.0004946464293927317 | 0.0004553428235589166 | 1.1745257608088092e-08 | -2.2305630366726117e-05 | -0.023479876532731057 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_both | -6.147368473032833e-05 | -0.0004945762519725328 | 0.00045615380527153754 | 6.4797454724560386e-09 | -2.304475828386061e-05 | -0.024239013070294236 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_both | -3.249652717326529e-05 | -0.0002564685037100637 | 0.00023170522651897067 | 2.5303941944273293e-08 | -7.70794604022798e-06 | -0.01578935031307743 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_both | -3.230512117254019e-05 | -0.0002564591810935764 | 0.00023194828271012982 | 5.669028941011729e-08 | -7.73753249968352e-06 | -0.015842371530164163 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_both | -3.2575587684749056e-05 | -0.00025680325902998594 | 0.0002326595419985327 | 1.8819974442848886e-08 | -8.413050678852962e-06 | -0.017188335173121305 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_both | -0.000496635914199632 | -0.0004964260741839219 | -2.388579938362336e-07 | -1.1820514780429726e-15 | 2.901797694415834e-08 | 5.842566097239744e-05 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_both | -0.0004968272507684539 | -0.0004966112273598821 | -2.45790520509284e-07 | -2.613613496239199e-15 | 2.9767109323891604e-08 | 5.991081589466573e-05 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_both | -0.0004968272823992091 | -0.0004966112273596257 | -2.461876912046261e-07 | -1.4486147762234004e-15 | 3.013265017262036e-08 | 6.064647373676287e-05 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_both | -0.00025728394031873886 | -0.00025724441539324433 | -4.319709252645665e-08 | -2.984088956319488e-12 | 3.6691829429721094e-09 | 1.4261017048721375e-05 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_both | -0.00025739489309878626 | -0.000257354220586455 | -4.444041421711509e-08 | -2.829351210990464e-12 | 3.765072534619655e-09 | 1.4627397837869547e-05 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_both | -0.0002573949066907958 | -0.00025735421788409787 | -4.4623073296247506e-08 | -1.8306197613617153e-15 | 3.934264767716921e-09 | 1.5284702732690626e-05 |

Initial coordinate Hamiltonian and species numbers for every preparation are retained explicitly. Curved releases are not silently normalized to B1 target values; differences between the matched controls are part of the preparation sensitivity.

| run | initial H | initial Q+ | initial Q− |
| --- | --- | --- | --- |
| 3d_bg_charged_h0p4_v0p0_B0p001 | 186.10960876532496 | 208.5998362649508 | 0.0 |
| 3d_bg_charged_h0p4_v0p1_B0p0 | 187.0414540185671 | 208.5998362649825 | 0.0 |
| 3d_bg_charged_h0p4_v0p1_B0p001 | 187.04166984402593 | 208.5998362649825 | 0.0 |
| 3d_bg_charged_h0p4_v0p1_B0p002 | 187.04231731348992 | 208.5998362649825 | 0.0 |
| 3d_bg_charged_h0p4_v0p1_Bm0p001 | 187.04166984402593 | 208.5998362649825 | 0.0 |
| 3d_bg_charged_h0p4_v0p1_Bm0p002 | 187.04231731348992 | 208.5998362649825 | 0.0 |
| 3d_bg_charged_h0p4_v0p2_B0p0 | 189.9232984533659 | 208.59983626504058 | 0.0 |
| 3d_bg_charged_h0p4_v0p2_B0p001 | 189.9235142267567 | 208.59983626504058 | 0.0 |
| 3d_bg_charged_h0p4_v0p2_Bm0p001 | 189.9235142267567 | 208.59983626504058 | 0.0 |
| 3d_bg_charged_h0p6_v0p0_B0p001 | 185.8892691010777 | 208.59983626487949 | 0.0 |
| 3d_bg_charged_h0p6_v0p1_B0p0 | 186.81440934434116 | 208.59983626489304 | 0.0 |
| 3d_bg_charged_h0p6_v0p1_B0p001 | 186.8146250991991 | 208.59983626489304 | 0.0 |
| 3d_bg_charged_h0p6_v0p1_B0p002 | 186.81527235690334 | 208.59983626489304 | 0.0 |
| 3d_bg_charged_h0p6_v0p1_Bm0p001 | 186.8146250991991 | 208.59983626489304 | 0.0 |
| 3d_bg_charged_h0p6_v0p1_Bm0p002 | 186.81527235690334 | 208.59983626489304 | 0.0 |
| 3d_bg_charged_h0p6_v0p2_B0p0 | 189.67406945437827 | 208.59983626491157 | 0.0 |
| 3d_bg_charged_h0p6_v0p2_B0p001 | 189.67428514828532 | 208.59983626491157 | 0.0 |
| 3d_bg_charged_h0p6_v0p2_Bm0p001 | 189.67428514828532 | 208.59983626491157 | 0.0 |
| 3d_bg_neutral_h0p4_v0p0_B0p001 | 144.64488838179363 | 79.18262540075547 | 79.18262540075548 |
| 3d_bg_neutral_h0p4_v0p1_B0p0 | 145.3694338766873 | 79.18262540077886 | 79.18262540077889 |
| 3d_bg_neutral_h0p4_v0p1_B0p001 | 145.369562965284 | 79.18262540077886 | 79.18262540077889 |
| 3d_bg_neutral_h0p4_v0p1_B0p002 | 145.3699502297265 | 79.18262540077886 | 79.18262540077889 |
| 3d_bg_neutral_h0p4_v0p1_Bm0p001 | 145.369562965284 | 79.18262540077886 | 79.18262540077889 |
| 3d_bg_neutral_h0p4_v0p1_Bm0p002 | 145.3699502297265 | 79.18262540077886 | 79.18262540077889 |
| 3d_bg_neutral_h0p4_v0p2_B0p0 | 147.609907918382 | 79.18262540077399 | 79.18262540077401 |
| 3d_bg_neutral_h0p4_v0p2_B0p001 | 147.61003652307815 | 79.18262540077399 | 79.18262540077401 |
| 3d_bg_neutral_h0p4_v0p2_Bm0p001 | 147.61003652307815 | 79.18262540077399 | 79.18262540077401 |
| 3d_bg_neutral_h0p6_v0p0_B0p001 | 144.44716655864468 | 79.18262540076692 | 79.18262540076694 |
| 3d_bg_neutral_h0p6_v0p1_B0p0 | 145.16574518245545 | 79.18262540078834 | 79.18262540078837 |
| 3d_bg_neutral_h0p6_v0p1_B0p001 | 145.16587414891248 | 79.18262540078834 | 79.18262540078837 |
| 3d_bg_neutral_h0p6_v0p1_B0p002 | 145.16626104693623 | 79.18262540078834 | 79.18262540078837 |
| 3d_bg_neutral_h0p6_v0p1_Bm0p001 | 145.16587414891248 | 79.18262540078834 | 79.18262540078837 |
| 3d_bg_neutral_h0p6_v0p1_Bm0p002 | 145.16626104693623 | 79.18262540078834 | 79.18262540078837 |
| 3d_bg_neutral_h0p6_v0p2_B0p0 | 147.38643659254876 | 79.1826254007757 | 79.1826254007757 |
| 3d_bg_neutral_h0p6_v0p2_B0p001 | 147.3865650654978 | 79.1826254007757 | 79.1826254007757 |
| 3d_bg_neutral_h0p6_v0p2_Bm0p001 | 147.3865650654978 | 79.1826254007757 | 79.1826254007757 |
| 3d_l1_charged_h0p4 | 186.10943291114629 | 208.599855611409 | 0.0 |
| 3d_l1_charged_h0p6 | 185.88909318752548 | 208.59985561133786 | 0.0 |
| 3d_l1_high_em_h0p4 | 347.11372128865736 | 441.48461534130274 | 0.0 |
| 3d_l1_high_em_h0p6 | 346.78519562891927 | 441.484615341173 | 0.0 |
| 3d_l1_neutral_h0p4 | 144.64478794213534 | 79.1826326421971 | 79.1826326421971 |
| 3d_l1_neutral_h0p6 | 144.4470661267415 | 79.18263264220855 | 79.18263264220857 |
| 3d_l2_charged_box30 | 186.00571137209573 | 208.599881825179 | 0.0 |
| 3d_l2_charged_h0p4 | 186.10949972939866 | 208.599881825244 | 0.0 |
| 3d_l2_charged_h0p6 | 185.8891594755875 | 208.5998818251727 | 0.0 |
| 3d_l2_high_em_box30 | 347.30741414942906 | 441.4846745883197 | 0.0 |
| 3d_l2_high_em_h0p4 | 347.1138788325729 | 441.4846745884482 | 0.0 |
| 3d_l2_high_em_h0p6 | 346.7853522635226 | 441.4846745883186 | 0.0 |
| 3d_l2_neutral_box30 | 144.44711330429305 | 79.18264231001781 | 79.18264231001781 |
| 3d_l2_neutral_h0p4 | 144.6448355485121 | 79.1826423100032 | 79.18264231000322 |
| 3d_l2_neutral_h0p6 | 144.44711330429814 | 79.18264231001474 | 79.18264231001476 |
| 3d_pair_charged_box36_v0p0_s1 | 373.1151277690828 | 417.2167518410164 | 0.0 |
| 3d_pair_charged_box36_v0p2_s-1 | 380.81531194792876 | 417.21205190743217 | 0.0 |
| 3d_pair_charged_box36_v0p2_s1 | 380.57149883780653 | 417.21675184090094 | 0.0 |
| 3d_pair_charged_h0p4_v0p0_s1 | 373.23403110087656 | 417.21675184041385 | 0.0 |
| 3d_pair_charged_h0p4_v0p1_s-1 | 375.1298512924966 | 417.2154198635403 | 0.0 |
| 3d_pair_charged_h0p4_v0p1_s1 | 375.06735285355495 | 417.216751840477 | 0.0 |
| 3d_pair_charged_h0p4_v0p2_s-1 | 380.9911372309606 | 417.2120519071271 | 0.0 |
| 3d_pair_charged_h0p4_v0p2_s1 | 380.7369350138007 | 417.2167518405909 | 0.0 |
| 3d_pair_charged_h0p6_v0p0_s1 | 372.7956002846276 | 417.21675184049764 | 0.0 |
| 3d_pair_charged_h0p6_v0p1_s-1 | 374.6776866777531 | 417.21541986356226 | 0.0 |
| 3d_pair_charged_h0p6_v0p1_s1 | 374.6158343793256 | 417.21675184049826 | 0.0 |
| 3d_pair_charged_h0p6_v0p2_s-1 | 380.49350298980715 | 417.2120519069133 | 0.0 |
| 3d_pair_charged_h0p6_v0p2_s1 | 380.24214166630793 | 417.21675184038185 | 0.0 |
| 3d_pair_neutral_h0p4_v0p0_s1 | 289.2983736019306 | 158.37163837135853 | 158.37163837135853 |
| 3d_pair_neutral_h0p4_v0p1_s-1 | 290.74695373821066 | 158.37113855987175 | 158.37113855987178 |
| 3d_pair_neutral_h0p4_v0p1_s1 | 290.7477804760385 | 158.37163837140474 | 158.3716383714048 |
| 3d_pair_neutral_h0p4_v0p2_s-1 | 295.22598380883966 | 158.36987785181643 | 158.36987785181643 |
| 3d_pair_neutral_h0p4_v0p2_s1 | 295.22890558043105 | 158.37163837139465 | 158.37163837139468 |
| 3d_pair_neutral_h0p6_v0p0_s1 | 288.9029036313369 | 158.37163837142035 | 158.37163837142035 |
| 3d_pair_neutral_h0p6_v0p1_s-1 | 290.3395512387355 | 158.37113855988352 | 158.37113855988352 |
| 3d_pair_neutral_h0p6_v0p1_s1 | 290.3403764862363 | 158.3716383714166 | 158.37163837141662 |
| 3d_pair_neutral_h0p6_v0p2_s-1 | 294.7790198895361 | 158.36987785184624 | 158.36987785184624 |
| 3d_pair_neutral_h0p6_v0p2_s1 | 294.7819361274152 | 158.37163837142347 | 158.37163837142347 |
| 3d_rest_charged_box30_long | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_rest_charged_dt_half | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_rest_charged_h04 | 186.1093929180509 | 208.5998362649508 | 0.0 |
| 3d_rest_charged_h06 | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_rest_high_em_dt_half | 346.78510730312087 | 441.48457316559245 | 0.0 |
| 3d_rest_high_em_h04 | 347.11363277622013 | 441.4845731657218 | 0.0 |
| 3d_rest_high_em_h06 | 346.78510730312087 | 441.48457316559245 | 0.0 |
| 3d_rest_neutral_box30_long | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_rest_neutral_dt_half | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| 3d_rest_neutral_h04 | 144.64475912873624 | 79.18262540075547 | 79.18262540075548 |
| 3d_rest_neutral_h06 | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| 3d_tidal_charged_cutoff16 | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_tidal_charged_h0p4_q0p0001 | 186.22705147388746 | 208.59983626495676 | 0.0 |
| 3d_tidal_charged_h0p4_q5em05 | 186.22705147388746 | 208.59983626495676 | 0.0 |
| 3d_tidal_charged_h0p4_qm5em05 | 186.22705147388746 | 208.59983626495676 | 0.0 |
| 3d_tidal_charged_h0p6_q0p0001 | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_tidal_charged_h0p6_q5em05 | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_tidal_charged_h0p6_qm5em05 | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_tidal_charged_long_minus | 186.08371490482546 | 208.5998362648856 | 0.0 |
| 3d_tidal_charged_long_plus | 186.08371490482546 | 208.5998362648856 | 0.0 |
| 3d_tidal_neutral_cutoff16 | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_tidal_neutral_h0p4_q0p0001 | 144.64475912872632 | 79.18262540075862 | 79.18262540075862 |
| 3d_tidal_neutral_h0p4_q5em05 | 144.64475912872632 | 79.18262540075862 | 79.18262540075862 |
| 3d_tidal_neutral_h0p4_qm5em05 | 144.64475912872632 | 79.18262540075862 | 79.18262540075862 |
| 3d_tidal_neutral_h0p6_q0p0001 | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_tidal_neutral_h0p6_q5em05 | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_tidal_neutral_h0p6_qm5em05 | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_tidal_neutral_long_minus | 144.44703742483645 | 79.18262540077001 | 79.18262540077002 |
| 3d_tidal_neutral_long_plus | 144.44703742483645 | 79.18262540077001 | 79.18262540077002 |
| 3d_tt_charged_box30 | 186.0056051644579 | 208.59983626488562 | 0.0 |
| 3d_tt_charged_dt_half | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_tt_charged_h0p4_e0p0002_w0p4 | 186.1093929180509 | 208.5998362649508 | 0.0 |
| 3d_tt_charged_h0p4_e0p0002_w0p8 | 186.1093929180509 | 208.5998362649508 | 0.0 |
| 3d_tt_charged_h0p4_e0p0004_w0p4 | 186.1093929180509 | 208.5998362649508 | 0.0 |
| 3d_tt_charged_h0p6_e0p0002_w0p4 | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_tt_charged_h0p6_e0p0002_w0p8 | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_tt_charged_h0p6_e0p0004_w0p4 | 185.88905332183796 | 208.59983626487949 | 0.0 |
| 3d_tt_neutral_box30 | 144.44703742483654 | 79.18262540077004 | 79.18262540077005 |
| 3d_tt_neutral_dt_half | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| 3d_tt_neutral_h0p4_e0p0002_w0p4 | 144.64475912873624 | 79.18262540075547 | 79.18262540075548 |
| 3d_tt_neutral_h0p4_e0p0002_w0p8 | 144.64475912873624 | 79.18262540075547 | 79.18262540075548 |
| 3d_tt_neutral_h0p4_e0p0004_w0p4 | 144.64475912873624 | 79.18262540075547 | 79.18262540075548 |
| 3d_tt_neutral_h0p6_e0p0002_w0p4 | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| 3d_tt_neutral_h0p6_e0p0002_w0p8 | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| 3d_tt_neutral_h0p6_e0p0004_w0p4 | 144.44703742484157 | 79.18262540076692 | 79.18262540076694 |
| axis_pair_charged_phase_pi2 | 374.43474115502295 | 417.4336691636225 | 0.0 |
| axis_pair_charged_s-1_d16p0_h0p2_R24p0 | 371.5724290114228 | 208.71683458179578 | 208.71683458179575 |
| axis_pair_charged_s-1_d16p0_h0p2_R36p0 | 371.6328447874074 | 208.7168345818112 | 208.71683458181124 |
| axis_pair_charged_s-1_d16p0_h0p3_R24p0 | 371.65190907103954 | 208.8634419315599 | 208.8634419315599 |
| axis_pair_charged_s-1_d16p0_h0p3_R36p0 | 371.7119109155287 | 208.86344193157535 | 208.86344193157532 |
| axis_pair_charged_s-1_d20p0_h0p2_R24p0 | 371.9624186459906 | 208.71683458179572 | 208.71683458179572 |
| axis_pair_charged_s-1_d20p0_h0p2_R36p0 | 372.05157129350516 | 208.7168345818112 | 208.71683458181127 |
| axis_pair_charged_s-1_d20p0_h0p3_R24p0 | 372.04280128505826 | 208.86344193155992 | 208.86344193155992 |
| axis_pair_charged_s-1_d20p0_h0p3_R36p0 | 372.13136844092844 | 208.86344193157535 | 208.86344193157532 |
| axis_pair_charged_s-1_d24p0_h0p2_R24p0 | 372.2015728485212 | 208.71683458179575 | 208.71683458179572 |
| axis_pair_charged_s-1_d24p0_h0p2_R36p0 | 372.32188913752105 | 208.71683458181124 | 208.71683458181118 |
| axis_pair_charged_s-1_d24p0_h0p3_R24p0 | 372.282610676602 | 208.86344193158163 | 208.86344193158166 |
| axis_pair_charged_s-1_d24p0_h0p3_R36p0 | 372.4021737498904 | 208.8634419315971 | 208.86344193159704 |
| axis_pair_charged_s-1_d28p0_h0p2_R24p0 | 372.3545274271118 | 208.71683458179575 | 208.71683458179578 |
| axis_pair_charged_s-1_d28p0_h0p2_R36p0 | 372.50720812441193 | 208.71683458181124 | 208.7168345818112 |
| axis_pair_charged_s-1_d28p0_h0p3_R24p0 | 372.4360821122766 | 208.86344193155995 | 208.86344193155992 |
| axis_pair_charged_s-1_d28p0_h0p3_R36p0 | 372.58785473624664 | 208.86344193157538 | 208.86344193157532 |
| axis_pair_charged_s1_d16p0_h0p2_R24p0 | 373.89879095217674 | 417.67080563542805 | 0.0 |
| axis_pair_charged_s1_d16p0_h0p2_R36p0 | 374.5953095332062 | 417.6708056354647 | 0.0 |
| axis_pair_charged_s1_d16p0_h0p3_R24p0 | 373.98564435328495 | 417.9641222868067 | 0.0 |
| axis_pair_charged_s1_d16p0_h0p3_R36p0 | 374.6806121686103 | 417.96412228684324 | 0.0 |
| axis_pair_charged_s1_d20p0_h0p2_R24p0 | 373.354761797057 | 417.4507535096691 | 0.0 |
| axis_pair_charged_s1_d20p0_h0p2_R36p0 | 374.02577619076476 | 417.4507535097024 | 0.0 |
| axis_pair_charged_s1_d20p0_h0p3_R24p0 | 373.4408221185357 | 417.74397451254583 | 0.0 |
| axis_pair_charged_s1_d20p0_h0p3_R36p0 | 374.1104497978975 | 417.7439745125789 | 0.0 |
| axis_pair_charged_s1_d24p0_h0p2_R24p0 | 373.093302639357 | 417.43487688492934 | 0.0 |
| axis_pair_charged_s1_d24p0_h0p2_R36p0 | 373.73869303929905 | 417.434876884961 | 0.0 |
| axis_pair_charged_s1_d24p0_h0p3_R24p0 | 373.17873993460813 | 417.7280919768036 | 0.0 |
| axis_pair_charged_s1_d24p0_h0p3_R36p0 | 373.8228957029269 | 417.7280919768351 | 0.0 |
| axis_pair_charged_s1_d28p0_h0p2_R24p0 | 372.92471552552536 | 417.4337538462054 | 0.0 |
| axis_pair_charged_s1_d28p0_h0p2_R36p0 | 373.54537293854787 | 417.4337538462365 | 0.0 |
| axis_pair_charged_s1_d28p0_h0p3_R24p0 | 373.00967671887355 | 417.72696857041063 | 0.0 |
| axis_pair_charged_s1_d28p0_h0p3_R36p0 | 373.62922821382745 | 417.72696857044167 | 0.0 |
| axis_pair_neutral_phase_pi2 | 289.66327931020885 | 158.46753720015812 | 158.46753720015812 |
| axis_pair_neutral_s1_d16p0_h0p2_R24p0 | 289.77798941868616 | 158.55225001671846 | 158.5522500167185 |
| axis_pair_neutral_s1_d16p0_h0p2_R36p0 | 289.7779894185516 | 158.55225001673665 | 158.55225001673668 |
| axis_pair_neutral_s1_d16p0_h0p3_R24p0 | 289.848304190712 | 158.68053091225704 | 158.6805309122571 |
| axis_pair_neutral_s1_d16p0_h0p3_R36p0 | 289.8483041906312 | 158.68053091227515 | 158.68053091227517 |
| axis_pair_neutral_s1_d20p0_h0p2_R24p0 | 289.67267644924146 | 158.47392668170482 | 158.47392668170488 |
| axis_pair_neutral_s1_d20p0_h0p2_R36p0 | 289.672676449119 | 158.47392668172128 | 158.4739266817213 |
| axis_pair_neutral_s1_d20p0_h0p3_R24p0 | 289.7430391648571 | 158.60217288385817 | 158.60217288385817 |
| axis_pair_neutral_s1_d20p0_h0p3_R36p0 | 289.7430391647836 | 158.6021728838746 | 158.60217288387463 |
| axis_pair_neutral_s1_d24p0_h0p2_R24p0 | 289.66446834205016 | 158.4680084686496 | 158.46800846864963 |
| axis_pair_neutral_s1_d24p0_h0p2_R36p0 | 289.66446834193295 | 158.46800846866535 | 158.46800846866537 |
| axis_pair_neutral_s1_d24p0_h0p3_R24p0 | 289.7348348239692 | 158.59625243260749 | 158.59625243260749 |
| axis_pair_neutral_s1_d24p0_h0p3_R36p0 | 289.7348348238988 | 158.59625243262315 | 158.59625243262317 |
| axis_pair_neutral_s1_d28p0_h0p2_R24p0 | 289.66385219298786 | 158.4675715457647 | 158.46757154576477 |
| axis_pair_neutral_s1_d28p0_h0p2_R36p0 | 289.66385219287247 | 158.4675715457802 | 158.4675715457802 |
| axis_pair_neutral_s1_d28p0_h0p3_R24p0 | 289.7342189689502 | 158.59581536486408 | 158.5958153648641 |
| axis_pair_neutral_s1_d28p0_h0p3_R36p0 | 289.7342189688808 | 158.59581536487954 | 158.59581536487954 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_both | 194.03416940057988 | 0.0 | 215.50415380353908 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_electric | 191.5161093042237 | 0.0 | 208.7168345817957 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_flat | 186.3216170368313 | 0.0 | 208.7168345817957 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_gravity | 189.3451588722038 | 0.0 | 215.50415380353908 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_both | 194.08979732603453 | 0.0 | 215.65556554443597 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_electric | 191.57138302575436 | 0.0 | 208.86344193155992 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_flat | 186.36325210207815 | 0.0 | 208.86344193155992 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_gravity | 189.3887585408381 | 0.0 | 215.65556554443597 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_both | 194.17948368935956 | 0.0 | 215.65556554445172 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_electric | 191.6603248793715 | 0.0 | 208.86344193157535 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_flat | 186.55611032427325 | 0.0 | 208.86344193157535 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_gravity | 189.59182525642768 | 0.0 | 215.65556554445172 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_both | 193.55446135804974 | 0.0 | 213.54948852903962 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_electric | 191.8981003155702 | 0.0 | 208.71683458152947 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_flat | 186.29097162463816 | 0.0 | 208.71683458152947 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_gravity | 188.44523186225751 | 0.0 | 213.54948852903962 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_both | 193.6108828400206 | 0.0 | 213.69950362382096 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_electric | 191.95470702019514 | 0.0 | 208.86344193129466 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_flat | 186.33273534205898 | 0.0 | 208.86344193129466 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_gravity | 188.48838919478234 | 0.0 | 213.69950362382096 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_both | 193.77184701903894 | 0.0 | 213.69950362410543 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_electric | 192.11477210884647 | 0.0 | 208.86344193157538 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_flat | 186.5433259055066 | 0.0 | 208.86344193157538 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_gravity | 188.70613346037123 | 0.0 | 213.69950362410543 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_both | 195.44463126534922 | 215.50415380353908 | 0.0 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_electric | 192.90707783274863 | 208.7168345817957 | 0.0 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_flat | 186.3216170368313 | 208.7168345817957 | 0.0 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_gravity | 189.3451588722038 | 215.50415380353908 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_both | 195.50636452762944 | 215.65556554443597 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_electric | 192.96835507114233 | 208.86344193155992 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_flat | 186.36325210207815 | 208.86344193155992 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_gravity | 189.3887585408381 | 215.65556554443597 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_both | 196.19006018241697 | 215.65556554445172 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_electric | 193.63856577054514 | 208.86344193157535 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_flat | 186.55611032427325 | 208.86344193157535 | 0.0 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_gravity | 189.59182525642768 | 215.65556554445172 | 0.0 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_both | 194.12448528798797 | 213.54948852903962 | 0.0 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_electric | 192.4637959970184 | 208.71683458152947 | 0.0 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_flat | 186.29097162463816 | 208.71683458152947 | 0.0 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_gravity | 188.44523186225751 | 213.54948852903962 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_both | 194.18454032153335 | 213.69950362382096 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_electric | 192.52399755666642 | 208.86344193129466 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_flat | 186.33273534205898 | 208.86344193129466 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_gravity | 188.48838919478234 | 213.69950362382096 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_both | 194.82631326062778 | 213.69950362410543 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_electric | 193.15854970354027 | 208.86344193157538 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_flat | 186.5433259055066 | 208.86344193157538 | 0.0 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_gravity | 188.70613346037123 | 213.69950362410543 | 0.0 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_both | 152.50729370189956 | 81.81037377434653 | 81.81037377434654 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_electric | 150.72187813896707 | 79.23376860007137 | 79.2337686000714 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_flat | 144.83190160731047 | 79.23376860007137 | 79.2337686000714 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_gravity | 147.11305224113835 | 81.81037377434653 | 81.81037377434654 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_both | 152.558960405154 | 81.87659481826968 | 81.8765948182697 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_electric | 150.77370195387837 | 79.29789050457238 | 79.2978905045724 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_flat | 144.8670850075064 | 79.29789050457238 | 79.2978905045724 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_gravity | 147.1496380191593 | 81.87659481826968 | 81.8765948182697 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_both | 152.74258469858415 | 81.87659481827745 | 81.87659481827748 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_electric | 150.96042000815572 | 79.29789050458002 | 79.29789050458005 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_flat | 144.86708500747193 | 79.29789050458002 | 79.29789050458005 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_gravity | 147.14963801912504 | 81.87659481827745 | 81.87659481827748 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_both | 151.8529630904373 | 81.0683516404907 | 81.06835164049072 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_electric | 150.72187813992286 | 79.2337685999466 | 79.23376859994661 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_flat | 144.83190160826626 | 79.2337685999466 | 79.23376859994661 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_gravity | 146.4587216296761 | 81.0683516404907 | 81.06835164049072 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_both | 151.90422312604824 | 81.13396322886085 | 81.13396322886086 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_electric | 150.77370195445417 | 79.2978905044481 | 79.29789050444812 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_flat | 144.8670850080822 | 79.2978905044481 | 79.29789050444812 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_gravity | 146.49490074005354 | 81.13396322886085 | 81.13396322886086 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_both | 152.08784741890486 | 81.13396322899455 | 81.13396322899459 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_electric | 150.96042000815575 | 79.29789050458004 | 79.29789050458005 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_flat | 144.86708500747196 | 79.29789050458004 | 79.29789050458005 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_gravity | 146.49490073944574 | 81.13396322899455 | 81.13396322899459 |

| source-test run | gravity | electric | Q+/B1 reference | Q−/B1 reference | initial matter H | initial EM H |
| --- | --- | --- | --- | --- | --- | --- |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_both | True | True | — | 1.0330983842662114 | 184.00123527492485 | 10.032934125655029 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_electric | False | True | — | 1.0005608744422734 | 181.20124115197694 | 10.314868152246765 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_flat | False | False | — | 1.0005608744422734 | 181.20124115197694 | 5.120375884854343 |
| axis_source_charged_s-1_d20p0_h0p2_R24p0_gravity | True | False | — | 1.0330983842662114 | 184.00123527492485 | 5.343923597278955 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_both | True | True | — | 1.0338242321077435 | 184.03278068216386 | 10.057016643870668 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_electric | False | True | — | 1.0012636906687349 | 181.2313283814321 | 10.340054644322262 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_flat | False | False | — | 1.0012636906687349 | 181.2313283814321 | 5.131923720646062 |
| axis_source_charged_s-1_d20p0_h0p3_R24p0_gravity | True | False | — | 1.0338242321077435 | 184.03278068216386 | 5.355977858674242 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_both | True | True | — | 1.033824232107819 | 184.03278068212825 | 10.14670300723132 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_electric | False | True | — | 1.0012636906688088 | 181.23132838139622 | 10.42899649797527 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_flat | False | False | — | 1.0012636906688088 | 181.23132838139622 | 5.3247819428770296 |
| axis_source_charged_s-1_d20p0_h0p3_R36p0_gravity | True | False | — | 1.033824232107819 | 184.03278068212825 | 5.559044574299435 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_both | True | True | — | 1.0237279777045467 | 183.19807286865063 | 10.356388489399102 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_electric | False | True | — | 1.000560874440997 | 181.20124115302696 | 10.69685916254323 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_flat | False | False | — | 1.000560874440997 | 181.20124115302696 | 5.08973047161121 |
| axis_source_charged_s-1_d28p0_h0p2_R24p0_gravity | True | False | — | 1.0237279777045467 | 183.19807286865063 | 5.247158993606894 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_both | True | True | — | 1.024447130209493 | 183.22919457443066 | 10.38168826558993 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_electric | False | True | — | 1.0012636906674632 | 181.23132838206732 | 10.723378638127821 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_flat | False | False | — | 1.0012636906674632 | 181.23132838206732 | 5.101406959991675 |
| axis_source_charged_s-1_d28p0_h0p3_R24p0_gravity | True | False | — | 1.024447130209493 | 183.22919457443066 | 5.259194620351677 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_both | True | True | — | 1.0244471302108569 | 183.22919457376224 | 10.542652445276708 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_electric | False | True | — | 1.001263690668809 | 181.23132838139628 | 10.883443727450178 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_flat | False | False | — | 1.001263690668809 | 181.23132838139628 | 5.31199752411032 |
| axis_source_charged_s-1_d28p0_h0p3_R36p0_gravity | True | False | — | 1.0244471302108569 | 183.22919457376224 | 5.476938886608986 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_both | True | True | 1.0330983842662114 | — | 184.00123527492485 | 11.443395990424367 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_electric | False | True | 1.0005608744422734 | — | 181.20124115197694 | 11.705836680771677 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_flat | False | False | 1.0005608744422734 | — | 181.20124115197694 | 5.120375884854343 |
| axis_source_charged_s1_d20p0_h0p2_R24p0_gravity | True | False | 1.0330983842662114 | — | 184.00123527492485 | 5.343923597278955 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_both | True | True | 1.0338242321077435 | — | 184.03278068216386 | 11.473583845465585 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_electric | False | True | 1.0012636906687349 | — | 181.2313283814321 | 11.737026689710229 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_flat | False | False | 1.0012636906687349 | — | 181.2313283814321 | 5.131923720646062 |
| axis_source_charged_s1_d20p0_h0p3_R24p0_gravity | True | False | 1.0338242321077435 | — | 184.03278068216386 | 5.355977858674242 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_both | True | True | 1.033824232107819 | — | 184.03278068212825 | 12.157279500288729 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_electric | False | True | 1.0012636906688088 | — | 181.23132838139622 | 12.407237389148916 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_flat | False | False | 1.0012636906688088 | — | 181.23132838139622 | 5.3247819428770296 |
| axis_source_charged_s1_d20p0_h0p3_R36p0_gravity | True | False | 1.033824232107819 | — | 184.03278068212825 | 5.559044574299435 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_both | True | True | 1.0237279777045467 | — | 183.19807286865063 | 10.92641241933733 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_electric | False | True | 1.000560874440997 | — | 181.20124115302696 | 11.262554843991424 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_flat | False | False | 1.000560874440997 | — | 181.20124115302696 | 5.08973047161121 |
| axis_source_charged_s1_d28p0_h0p2_R24p0_gravity | True | False | 1.0237279777045467 | — | 183.19807286865063 | 5.247158993606894 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_both | True | True | 1.024447130209493 | — | 183.22919457443066 | 10.955345747102669 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_electric | False | True | 1.0012636906674632 | — | 181.23132838206732 | 11.292669174599093 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_flat | False | False | 1.0012636906674632 | — | 181.23132838206732 | 5.101406959991675 |
| axis_source_charged_s1_d28p0_h0p3_R24p0_gravity | True | False | 1.024447130209493 | — | 183.22919457443066 | 5.259194620351677 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_both | True | True | 1.0244471302108569 | — | 183.22919457376224 | 11.597118686865539 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_electric | False | True | 1.001263690668809 | — | 181.23132838139628 | 11.927221322143986 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_flat | False | False | 1.001263690668809 | — | 181.23132838139628 | 5.31199752411032 |
| axis_source_charged_s1_d28p0_h0p3_R36p0_gravity | True | False | 1.0244471302108569 | — | 183.22919457376224 | 5.476938886608986 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_both | True | True | 1.033185921283386 | 1.033185921283386 | 147.11305224113835 | 5.3942414607611955 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_electric | False | True | 1.0006458891584895 | 1.0006458891584897 | 144.83190160731047 | 5.889976531656594 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_flat | False | False | 1.0006458891584895 | 1.0006458891584897 | 144.83190160731047 | 2.669603984082639e-32 |
| axis_source_neutral_s1_d20p0_h0p2_R24p0_gravity | True | False | 1.033185921283386 | 1.033185921283386 | 147.11305224113835 | 2.7845127710542965e-32 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_both | True | True | 1.0340222290414072 | 1.0340222290414072 | 147.1496380191593 | 5.409322385994708 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_electric | False | True | 1.001455686815191 | 1.001455686815191 | 144.8670850075064 | 5.906616946371958 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_flat | False | False | 1.001455686815191 | 1.001455686815191 | 144.8670850075064 | 1.5648895723193062e-32 |
| axis_source_neutral_s1_d20p0_h0p3_R24p0_gravity | True | False | 1.0340222290414072 | 1.0340222290414072 | 147.1496380191593 | 1.9412683714663861e-32 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_both | True | True | 1.0340222290415053 | 1.0340222290415053 | 147.14963801912504 | 5.592946679459121 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_electric | False | True | 1.0014556868152875 | 1.0014556868152875 | 144.86708500747193 | 6.093335000683801 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_flat | False | False | 1.0014556868152875 | 1.0014556868152875 | 144.86708500747193 | 1.6138442221198806e-32 |
| axis_source_neutral_s1_d20p0_h0p3_R36p0_gravity | True | False | 1.0340222290415053 | 1.0340222290415053 | 147.14963801912504 | 2.0016301101445433e-32 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_both | True | True | 1.0238148991671066 | 1.0238148991671066 | 146.4587216296761 | 5.394241460761195 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_electric | False | True | 1.0006458891569139 | 1.0006458891569139 | 144.83190160826626 | 5.889976531656589 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_flat | False | False | 1.0006458891569139 | 1.0006458891569139 | 144.83190160826626 | 2.6386498923188016e-32 |
| axis_source_neutral_s1_d28p0_h0p2_R24p0_gravity | True | False | 1.0238148991671066 | 1.0238148991671066 | 146.4587216296761 | 2.585468100471111e-32 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_both | True | True | 1.0246435100907536 | 1.0246435100907536 | 146.49490074005354 | 5.409322385994702 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_electric | False | True | 1.0014556868136213 | 1.0014556868136213 | 144.8670850080822 | 5.906616946371958 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_flat | False | False | 1.0014556868136213 | 1.0014556868136213 | 144.8670850080822 | 1.475354459303939e-32 |
| axis_source_neutral_s1_d28p0_h0p3_R24p0_gravity | True | False | 1.0246435100907536 | 1.0246435100907536 | 146.49490074005354 | 1.8269921531458585e-32 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_both | True | True | 1.024643510092442 | 1.0246435100924425 | 146.49490073944574 | 5.59294667945913 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_electric | False | True | 1.0014556868152875 | 1.0014556868152875 | 144.86708500747196 | 6.0933350006837985 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_flat | False | False | 1.0014556868152875 | 1.0014556868152875 | 144.86708500747196 | 1.5668657422448205e-32 |
| axis_source_neutral_s1_d28p0_h0p3_R36p0_gravity | True | False | 1.024643510092442 | 1.0246435100924425 | 146.49490073944574 | 1.9293981700860185e-32 |

### 8.6 Gravitomagnetic response and controls

The exact retarded source derivation is separate from the external uniform-curl response. The table shows raw full-window CoE acceleration and the odd-in-field ratio where both signs exist.

| run | v | Bg | a transverse | a/(vBg) | odd-in-B ratio |
| --- | --- | --- | --- | --- | --- |
| 3d_bg_charged_h0p4_v0p0_B0p001 | 0.0 | 0.001 | 1.604103011723914e-17 | — | — |
| 3d_bg_charged_h0p4_v0p1_B0p0 | 0.1 | 0.0 | -7.9001693948537035e-19 | — | — |
| 3d_bg_charged_h0p4_v0p1_B0p001 | 0.1 | 0.001 | 9.8358715060075e-05 | 0.98358715060075 | 0.983587150600602 |
| 3d_bg_charged_h0p4_v0p1_B0p002 | 0.1 | 0.002 | 0.0001967067156735972 | 0.9835335783679859 | 0.9835335783681896 |
| 3d_bg_charged_h0p4_v0p1_Bm0p001 | 0.1 | -0.001 | -9.83587150600454e-05 | 0.983587150600454 | — |
| 3d_bg_charged_h0p4_v0p1_Bm0p002 | 0.1 | -0.002 | -0.0001967067156736786 | 0.983533578368393 | — |
| 3d_bg_charged_h0p4_v0p2_B0p0 | 0.2 | 0.0 | -2.5917778961657696e-18 | — | — |
| 3d_bg_charged_h0p4_v0p2_B0p001 | 0.2 | 0.001 | 0.00019661033599864498 | 0.9830516799932248 | 0.9830516799931587 |
| 3d_bg_charged_h0p4_v0p2_Bm0p001 | 0.2 | -0.001 | -0.0001966103359986185 | 0.9830516799930924 | — |
| 3d_bg_charged_h0p6_v0p0_B0p001 | 0.0 | 0.001 | 9.91234040618718e-19 | — | — |
| 3d_bg_charged_h0p6_v0p1_B0p0 | 0.1 | 0.0 | 3.0544663013315632e-19 | — | — |
| 3d_bg_charged_h0p6_v0p1_B0p001 | 0.1 | 0.001 | 9.683003281152404e-05 | 0.9683003281152404 | 0.9683003281152203 |
| 3d_bg_charged_h0p6_v0p1_B0p002 | 0.1 | 0.002 | 0.0001936495354132746 | 0.9682476770663729 | 0.9682476770662872 |
| 3d_bg_charged_h0p6_v0p1_Bm0p001 | 0.1 | -0.001 | -9.683003281152003e-05 | 0.9683003281152003 | — |
| 3d_bg_charged_h0p6_v0p1_Bm0p002 | 0.1 | -0.002 | -0.0001936495354132403 | 0.9682476770662015 | — |
| 3d_bg_charged_h0p6_v0p2_B0p0 | 0.2 | 0.0 | -8.562901456267506e-19 | — | — |
| 3d_bg_charged_h0p6_v0p2_B0p001 | 0.2 | 0.001 | 0.00019339602700233323 | 0.9669801350116661 | 0.966980135011659 |
| 3d_bg_charged_h0p6_v0p2_Bm0p001 | 0.2 | -0.001 | -0.00019339602700233044 | 0.9669801350116521 | — |
| 3d_bg_neutral_h0p4_v0p0_B0p001 | 0.0 | 0.001 | 2.8423035523566423e-19 | — | — |
| 3d_bg_neutral_h0p4_v0p1_B0p0 | 0.1 | 0.0 | 1.4447096639161392e-19 | — | — |
| 3d_bg_neutral_h0p4_v0p1_B0p001 | 0.1 | 0.001 | 9.860369719994641e-05 | 0.986036971999464 | 0.986036971999455 |
| 3d_bg_neutral_h0p4_v0p1_B0p002 | 0.1 | 0.002 | 0.00019719636996048826 | 0.9859818498024412 | 0.9859818498024402 |
| 3d_bg_neutral_h0p4_v0p1_Bm0p001 | 0.1 | -0.001 | -9.860369719994459e-05 | 0.9860369719994458 | — |
| 3d_bg_neutral_h0p4_v0p1_Bm0p002 | 0.1 | -0.002 | -0.00019719636996048782 | 0.9859818498024391 | — |
| 3d_bg_neutral_h0p4_v0p2_B0p0 | 0.2 | 0.0 | 4.69431491323248e-19 | — | — |
| 3d_bg_neutral_h0p4_v0p2_B0p001 | 0.2 | 0.001 | 0.00019705910324239486 | 0.9852955162119742 | 0.9852955162119734 |
| 3d_bg_neutral_h0p4_v0p2_Bm0p001 | 0.2 | -0.001 | -0.00019705910324239453 | 0.9852955162119726 | — |
| 3d_bg_neutral_h0p6_v0p0_B0p001 | 0.0 | 0.001 | 2.34490173595425e-19 | — | — |
| 3d_bg_neutral_h0p6_v0p1_B0p0 | 0.1 | 0.0 | -6.432735225585965e-19 | — | — |
| 3d_bg_neutral_h0p6_v0p1_B0p001 | 0.1 | 0.001 | 9.681935512544902e-05 | 0.9681935512544901 | 0.9681935512544808 |
| 3d_bg_neutral_h0p6_v0p1_B0p002 | 0.1 | 0.002 | 0.00019362790198047139 | 0.9681395099023569 | 0.9681395099023526 |
| 3d_bg_neutral_h0p6_v0p1_Bm0p001 | 0.1 | -0.001 | -9.681935512544717e-05 | 0.9681935512544716 | — |
| 3d_bg_neutral_h0p6_v0p1_Bm0p002 | 0.1 | -0.002 | -0.00019362790198046968 | 0.9681395099023483 | — |
| 3d_bg_neutral_h0p6_v0p2_B0p0 | 0.2 | 0.0 | -1.5574662694430229e-19 | — | — |
| 3d_bg_neutral_h0p6_v0p2_B0p001 | 0.2 | 0.001 | 0.00019330229909870242 | 0.966511495493512 | 0.9665114954935107 |
| 3d_bg_neutral_h0p6_v0p2_Bm0p001 | 0.2 | -0.001 | -0.0001933022990987019 | 0.9665114954935095 | — |

### 8.7 TT work, monopole/quadrupole response and tidal diagnostics

Metric-derivative power and stress-contraction power are calculated separately. The energy/work residual includes time integration and sampled-work quadrature. Monopole reference subtraction is restricted to the stationary reference interval.

The original analysis selected flat references by state and h alone. The separate work diagnostic retains that original analysis unchanged and supplies the report with references matched in state, h, L and dt. This matters for the larger-box and half-time-step controls. No subtraction extends beyond the reference time interval. Both raw and explicitly subtracted energy/work errors are shown; a small error normalized by total rest energy can be substantial relative to the weak strain work.

| run | max power-form discrepancy | max relative work residual / H0 | max correctly matched monopole change | max quadrupole |
| --- | --- | --- | --- | --- |
| 3d_tt_charged_box30 | 2.6281314770932804e-18 | 7.460409631642396e-07 | 0.00024785486039036186 | 0.4108265822839098 |
| 3d_tt_charged_dt_half | 5.043141523723498e-18 | 1.8002357794824282e-07 | 0.0006049067769708927 | 0.8283109258490421 |
| 3d_tt_charged_h0p4_e0p0002_w0p4 | 4.0455881747641486e-18 | 1.483074588132511e-07 | 0.0001531927027826896 | 0.41315433290469566 |
| 3d_tt_charged_h0p4_e0p0002_w0p8 | 5.062715925738953e-18 | 1.4831814462747225e-07 | 9.389946399096516e-05 | 0.0576848578814757 |
| 3d_tt_charged_h0p4_e0p0004_w0p4 | 6.790855044039838e-18 | 1.4830574620355389e-07 | 0.0006127709025349759 | 0.8263087122840189 |
| 3d_tt_charged_h0p6_e0p0002_w0p4 | 1.615874165565188e-18 | 7.465087332886454e-07 | — | 0.41437594211443907 |
| 3d_tt_charged_h0p6_e0p0002_w0p8 | 3.766914335117484e-18 | 7.46519538265263e-07 | — | 0.05597328600240816 |
| 3d_tt_charged_h0p6_e0p0004_w0p4 | 3.813765845012487e-18 | 7.465070148573299e-07 | — | 0.8287519286921874 |
| 3d_tt_neutral_box30 | 2.2354787664817088e-18 | 9.410024377106681e-07 | 0.00018483847748029802 | 0.3186518438418133 |
| 3d_tt_neutral_dt_half | 2.406526482267874e-18 | 2.259658486487613e-07 | 0.0004218875371861941 | 0.6369528996729694 |
| 3d_tt_neutral_h0p4_e0p0002_w0p4 | 2.662039264763054e-18 | 1.8680867780062397e-07 | 0.00010730550343396317 | 0.313924234372459 |
| 3d_tt_neutral_h0p4_e0p0002_w0p8 | 3.682760288318789e-18 | 1.868211557581796e-07 | 6.263047248467046e-05 | 0.03262631789026436 |
| 3d_tt_neutral_h0p4_e0p0004_w0p4 | 4.152790782151021e-18 | 1.8679674307202196e-07 | 0.0004292220799015922 | 0.6278485296277158 |
| 3d_tt_neutral_h0p6_e0p0002_w0p4 | 1.8300676221021193e-18 | 9.410024375138701e-07 | — | 0.3186518438229196 |
| 3d_tt_neutral_h0p6_e0p0002_w0p8 | 3.258179233243283e-18 | 9.410150562804483e-07 | — | 0.03145402387845312 |
| 3d_tt_neutral_h0p6_e0p0004_w0p4 | 2.7308342219478643e-18 | 9.409950163489764e-07 | — | 0.6373037466898871 |

| run | max |work| | max |raw ΔH−work| | raw residual / work amplitude | matched flat reference | max |subtracted ΔH−work| | subtracted residual / work amplitude |
| --- | --- | --- | --- | --- | --- | --- |
| 3d_tt_charged_box30 | 3.308080785562648e-06 | 0.00013876780083083853 | 41.94812939165767 | 3d_rest_charged_box30_long | 1.8610167878540088e-09 | 0.0005625669106921406 |
| 3d_tt_charged_dt_half | 1.3228724053129898e-05 | 3.346441248040873e-05 | 2.5296780207983174 | 3d_rest_charged_dt_half | 8.84938991277894e-09 | 0.0008031415625763872 |
| 3d_tt_charged_h0p4_e0p0002_w0p4 | 3.317523794293547e-06 | 2.7601411124953138e-05 | 8.319883393882558 | 3d_rest_charged_h04 | 2.0925584423505182e-09 | 0.0007637637250285553 |
| 3d_tt_charged_h0p4_e0p0002_w0p8 | 1.7796199626094259e-06 | 2.7603399855350626e-05 | 15.510839637287637 | 3d_rest_charged_h04 | 3.3575006078545157e-09 | 0.0018866391018290617 |
| 3d_tt_charged_h0p4_e0p0004_w0p4 | 1.3270095414451324e-05 | 2.760109239220318e-05 | 2.0799467924055164 | 3d_rest_charged_h04 | 8.370441767461428e-09 | 0.0007637826262472494 |
| 3d_tt_charged_h0p6_e0p0002_w0p4 | 3.308893995914893e-06 | 0.0001387678017275109 | 41.93782028038112 | — | — | — |
| 3d_tt_charged_h0p6_e0p0002_w0p8 | 1.7937025969098662e-06 | 0.00013876981025438525 | 77.36500493083607 | — | — | — |
| 3d_tt_charged_h0p6_e0p0004_w0p4 | 1.3235576220118107e-05 | 0.00013876748228994123 | 10.484430748017932 | — | — | — |
| 3d_tt_neutral_box30 | 2.703020738046032e-06 | 0.0001359250143368546 | 50.2863379565162 | 3d_rest_neutral_box30_long | 1.3364852356528694e-09 | 0.0004944413547559358 |
| 3d_tt_neutral_dt_half | 1.0805464047416366e-05 | 3.2640097396502985e-05 | 3.020702975205158 | 3d_rest_neutral_dt_half | 6.01022266848904e-09 | 0.0007357654999706559 |
| 3d_tt_neutral_h0p4_e0p0002_w0p4 | 2.686960259814641e-06 | 2.7020896203629394e-05 | 10.056306603318882 | 3d_rest_neutral_h04 | 1.3794448793134502e-09 | 0.0006828397722137939 |
| 3d_tt_neutral_h0p4_e0p0002_w0p8 | 1.2511127738160176e-06 | 2.7022701074793616e-05 | 21.598933078088322 | 3d_rest_neutral_h04 | 2.3068754138289763e-09 | 0.0018438588927461577 |
| 3d_tt_neutral_h0p4_e0p0004_w0p4 | 1.0747840950512486e-05 | 2.701916990768432e-05 | 2.513916053660617 | 3d_rest_neutral_h04 | 5.517895284683962e-09 | 0.0006828540310318807 |
| 3d_tt_neutral_h0p6_e0p0002_w0p4 | 2.703020738179355e-06 | 0.0001359250143084329 | 50.2863379435211 | — | — | — |
| 3d_tt_neutral_h0p6_e0p0002_w0p8 | 1.2607398201878692e-06 | 0.00013592683705188115 | 107.81513748937192 | — | — | — |
| 3d_tt_neutral_h0p6_e0p0004_w0p4 | 1.0812082851113825e-05 | 0.00013592394234314924 | 12.571485458895351 | — | — | — |

The nonspherical-reference audit is also retained. The larger-box high-EM perturbation has no exact stationary reference at that box; its raw core amplitudes are valid, while cross-domain stationary subtraction is qualified rather than treated as an isolated perturbation response.

| perturbation run | original reference | exact matching references | status |
| --- | --- | --- | --- |
| 3d_l1_charged_h0p4 | 3d_rest_charged_h04 | 3d_rest_charged_h04 | matched preparation available |
| 3d_l1_charged_h0p6 | 3d_rest_charged_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l1_high_em_h0p4 | 3d_rest_high_em_h04 | 3d_rest_high_em_h04 | matched preparation available |
| 3d_l1_high_em_h0p6 | 3d_rest_high_em_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l1_neutral_h0p4 | 3d_rest_neutral_h04 | 3d_rest_neutral_h04 | matched preparation available |
| 3d_l1_neutral_h0p6 | 3d_rest_neutral_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_charged_box30 | 3d_rest_charged_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_charged_h0p4 | 3d_rest_charged_h04 | 3d_rest_charged_h04 | matched preparation available |
| 3d_l2_charged_h0p6 | 3d_rest_charged_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_high_em_box30 | 3d_rest_high_em_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_high_em_h0p4 | 3d_rest_high_em_h04 | 3d_rest_high_em_h04 | matched preparation available |
| 3d_l2_high_em_h0p6 | 3d_rest_high_em_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_neutral_box30 | 3d_rest_neutral_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |
| 3d_l2_neutral_h0p4 | 3d_rest_neutral_h04 | 3d_rest_neutral_h04 | matched preparation available |
| 3d_l2_neutral_h0p6 | 3d_rest_neutral_h06 |  | No exact reference: original global/core subtraction is cross-domain and must be qualified; raw amplitudes remain valid. |

Tidal response below uses r<12, from the end of the ramp through the final time. The min/max spread in that interval is shown, so an oscillating transient is not mislabeled as a static equilibrium.

| run | h | L | strength | cutoff | mean Qzz/strength | minimum | maximum |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3d_tidal_charged_cutoff16 | 0.6 | 30 | 5e-05 | 16.0 | -119192.19568820728 | -146586.45893165204 | -51753.06957232886 |
| 3d_tidal_charged_h0p4_q0p0001 | 0.4 | 30 | 0.0001 | 12.0 | -114172.94639836553 | -141751.98119958548 | -47400.33138473699 |
| 3d_tidal_charged_h0p4_q5em05 | 0.4 | 30 | 5e-05 | 12.0 | -114418.06832545743 | -142076.03678921403 | -47389.763642481616 |
| 3d_tidal_charged_h0p4_qm5em05 | 0.4 | 30 | -5e-05 | 12.0 | -114909.78850984195 | -142763.1655205629 | -47368.53893049789 |
| 3d_tidal_charged_h0p6_q0p0001 | 0.6 | 30 | 0.0001 | 12.0 | -113889.19250539105 | -139545.3253458847 | -50851.7493231828 |
| 3d_tidal_charged_h0p6_q5em05 | 0.6 | 30 | 5e-05 | 12.0 | -114135.11505012593 | -139867.4012556988 | -50841.77782609702 |
| 3d_tidal_charged_h0p6_qm5em05 | 0.6 | 30 | -5e-05 | 12.0 | -114628.52875708736 | -140543.65974038767 | -50821.68740113941 |
| 3d_tidal_charged_long_minus | 0.6 | 36.0 | -5e-05 | 12.0 | -78798.16220708218 | -140543.65906597255 | -15664.85905097348 |
| 3d_tidal_charged_long_plus | 0.6 | 36.0 | 5e-05 | 12.0 | -78219.3581716903 | -139867.40058129744 | -15525.56989511166 |
| 3d_tidal_neutral_cutoff16 | 0.6 | 30 | 5e-05 | 16.0 | -70914.25928900877 | -86220.8418969675 | -35246.75650003587 |
| 3d_tidal_neutral_h0p4_q0p0001 | 0.4 | 30 | 0.0001 | 12.0 | -70615.05192339949 | -86875.72717624561 | -32735.776694655382 |
| 3d_tidal_neutral_h0p4_q5em05 | 0.4 | 30 | 5e-05 | 12.0 | -70773.89001805626 | -87064.3054934544 | -32731.851575390465 |
| 3d_tidal_neutral_h0p4_qm5em05 | 0.4 | 30 | -5e-05 | 12.0 | -71092.89152466647 | -87446.99951146657 | -32723.85827835933 |
| 3d_tidal_neutral_h0p6_q0p0001 | 0.6 | 30 | 0.0001 | 12.0 | -69500.91443123309 | -84481.7292936446 | -34745.203004249845 |
| 3d_tidal_neutral_h0p6_q5em05 | 0.6 | 30 | 5e-05 | 12.0 | -69659.21007749642 | -84667.30355258107 | -34742.08597709264 |
| 3d_tidal_neutral_h0p6_qm5em05 | 0.6 | 30 | -5e-05 | 12.0 | -69977.24416151765 | -85037.98406076412 | -34735.669240688476 |
| 3d_tidal_neutral_long_minus | 0.6 | 36.0 | -5e-05 | 12.0 | -47565.69378429068 | -85037.98406076668 | -11680.508706521663 |
| 3d_tidal_neutral_long_plus | 0.6 | 36.0 | 5e-05 | 12.0 | -47263.57360684346 | -84667.30355258391 | -11515.253405174235 |

### 8.8 Self-gravity continuation and fixed-charge binding fits

The last successful state is not identified with a branch turning point. Failed Newton/collocation states and memory-limited attempts are retained in the full run history. Binding coefficients below use a free intercept; changing fitting range/order measures higher-order sensitivity.

| state | largest successful κ | MADM/Eflat there | minimum F there | center lapse there |
| --- | --- | --- | --- | --- |
| neutral | 0.1 | 0.8785849771058951 | 0.7405614615279338 | 0.5806227714847353 |
| charged | 0.1 | 0.8624855753798532 | 0.6933525920348278 | 0.5202276406029519 |
| high_em | 0.08 | 0.8359881115690735 | 0.6145927054881428 | 0.4119377754014631 |
| partial | 0.1 | 0.8689713933767875 | 0.7164722354511005 | 0.5395997806008628 |
| secondary_neutral | 0.25 | 0.8628182301940281 | 0.6765493150250659 | 0.4394099250952066 |
| secondary_charged | 0.2 | 0.8908743530325176 | 0.7675182664513074 | 0.6267566168841542 |

| state | κ upper | order | free coefficients M/E = c0+c1κ+c2κ²+… | max fit residual |
| --- | --- | --- | --- | --- |
| neutral | 0.005 | 2 | 0.9999999985652128, -1.111707531212713, -0.6964965951369522 | 3.591395181246071e-09 |
| neutral | 0.005 | 3 | 1.0000000000054003, -1.1117212762994364, -0.6862669793742073, -1.5100116451364294 | 9.287570712501747e-12 |
| neutral | 0.015 | 2 | 0.9999999268157466, -1.1115403149288428, -0.7214865428050952 | 2.399519255513738e-07 |
| neutral | 0.015 | 3 | 1.0000000012032306, -1.111726875921494, -0.6840268343274466, -1.716166831689417 | 3.434010076297511e-09 |
| neutral | 0.04 | 2 | 0.9999984605029907, -1.1102451941499516, -0.7951084819861366 | 7.830914163342584e-06 |
| neutral | 0.04 | 3 | 1.000000095493026, -1.1118953705468209, -0.6617216258636642, -2.389002696079168 | 3.150072042101826e-07 |
| neutral | 0.08 | 2 | 0.9999774260812041, -1.1014461680266106, -1.0141938972555378 | 0.00011099290199834133 |
| neutral | 0.08 | 3 | 1.0000029533267365, -1.1141551622190429, -0.5240827320748902, -4.297188221678172 | 1.1797769243981904e-05 |
| charged | 0.005 | 2 | 0.9999999983393917, -1.274975410030778, -0.6092171035271843 | 4.155156108076596e-09 |
| charged | 0.005 | 3 | 1.0000000000058193, -1.2749913143466352, -0.5973805074061485, -1.7472208494122086 | 1.0056178112449743e-11 |
| charged | 0.015 | 2 | 0.999999915538321, -1.274782407086568, -0.6380670383871354 | 2.7680909309157897e-07 |
| charged | 0.015 | 3 | 1.0000000013611505, -1.2749976474922409, -0.5948487710884516, -1.9799875618668183 | 3.887240751510035e-09 |
| charged | 0.04 | 2 | 0.9999982233198549, -1.273288100262147, -0.7229917707485385 | 9.041972618528682e-06 |
| charged | 0.04 | 3 | 1.0000001108726573, -1.27519318531778, -0.5690001691836213, -2.758040499686897 | 3.66774534965586e-07 |
| charged | 0.08 | 2 | 0.9999733738735376, -1.2629095671717865, -0.980976810931778 | 0.00013224262876510018 |
| charged | 0.08 | 3 | 1.0000036392126688, -1.2779774685931942, -0.3998964665193712, -5.094786222503942 | 1.463595909467763e-05 |
| high_em | 0.005 | 2 | 0.999999995646984, -1.933261946652384, -0.5850386484023634 | 1.0898211555421256e-08 |
| high_em | 0.005 | 3 | 1.0000000000161562, -1.9333036458854334, -0.5540044947960832, -4.581006189690744 | 3.2492786239401994e-11 |
| high_em | 0.015 | 2 | 0.999999773403788, -1.9327448093312856, -0.6621551478145259 | 7.4601006827546e-07 |
| high_em | 0.015 | 3 | 1.0000000044258517, -1.9333242039155152, -0.5458181155569785, -5.329826743241181 | 1.2676673488698498e-08 |
| high_em | 0.04 | 2 | 0.9999947909931249, -1.9283846859422265, -0.9076500733584246 | 2.7149510963053736e-05 |
| high_em | 0.04 | 3 | 1.0000004246836178, -1.9340707041322986, -0.4480385483867453, -8.231794377804015 | 1.4300715187598456e-06 |
| high_em | 0.08 | 2 | 0.9998806709347045, -1.8819595113373968, -2.029248472124726 | 0.0006918856238538051 |
| high_em | 0.08 | 3 | 1.0000278771615545, -1.95524760188746, 0.7970421775893417, -24.780302416732628 | 0.00011986381305117977 |
| partial | 0.005 | 2 | 0.9999999982713771, -1.1998837710644514, -0.6922498528145163 | 4.326256020092956e-09 |
| partial | 0.005 | 3 | 1.0000000000063618, -1.1999003296933477, -0.6799262921115095, -1.8191025499898439 | 1.0741518785550852e-11 |
| partial | 0.015 | 2 | 0.9999999120213925, -1.1996827356544704, -0.7222990930513888 | 2.8836173193713677e-07 |
| partial | 0.015 | 3 | 1.0000000014239963, -1.1999069539981368, -0.6772781394847168, -2.0625752410066656 | 4.065912162509733e-09 |
| partial | 0.04 | 2 | 0.9999981473815237, -1.198124622609613, -0.8108416316903618 | 9.430873755711389e-06 |
| partial | 0.04 | 3 | 1.000000115994359, -1.2001115206120005, -0.650236936047436, -2.87648320117066 | 3.8374108601857415e-07 |
| partial | 0.08 | 2 | 0.9999721426193309, -1.1872660062421325, -1.0806964181612695 | 0.0001385577663833848 |
| partial | 0.08 | 3 | 1.0000038311896908, -1.2030424775482484, -0.4722907003519059, -5.334369160124272 | 1.5420628863505037e-05 |
| secondary_neutral | 0.005 | 2 | 0.9999999998694608, -0.4784398983548067, -0.16822073259140713 | 3.365205891725509e-10 |
| secondary_neutral | 0.005 | 3 | 1.0000000000046678, -0.4784411887514703, -0.1672603704082126, -0.14176076069130245 | 2.569056078982612e-13 |
| secondary_neutral | 0.015 | 2 | 0.9999999935204754, -0.47842503922231394, -0.17045428733383422 | 2.1020872598143114e-08 |
| secondary_neutral | 0.015 | 3 | 1.0000000000562441, -0.4784414306836036, -0.16716303468434468, -0.1507843722462065 | 1.4735757059014531e-10 |
| secondary_neutral | 0.04 | 2 | 0.9999998832100345, -0.4783261591469552, -0.1761593597349838 | 5.698246479113322e-07 |
| secondary_neutral | 0.04 | 3 | 1.0000000034279917, -0.47844749372990164, -0.16635165760769996, -0.17565918792061566 | 1.104566738074908e-08 |
| secondary_neutral | 0.08 | 2 | 0.9999987526323634, -0.4778443682871005, -0.18838687125030948 | 5.360942150200998e-06 |
| secondary_neutral | 0.08 | 3 | 1.0000000672658982, -0.4784988717250342, -0.16314652274398303, -0.22130189234262276 | 2.5246901458331195e-07 |
| secondary_charged | 0.005 | 2 | 0.9999999998655266, -0.5018053694470072, -0.15902809512804503 | 3.443786367185453e-10 |
| secondary_charged | 0.005 | 3 | 1.0000000000038214, -0.5018066893135404, -0.1580458002603083, -0.14499827888369646 | 1.8407497748285095e-13 |
| secondary_charged | 0.015 | 2 | 0.9999999933779602, -0.5017901849927464, -0.1613107539051215 | 2.1476346256932288e-08 |
| secondary_charged | 0.015 | 3 | 1.0000000000556486, -0.5018069323847524, -0.15794803369256025, -0.15405856382032476 | 1.4810264126197126e-10 |
| secondary_charged | 0.04 | 2 | 0.9999998808683854, -0.5016893184085423, -0.1671313149356463 | 5.809814563884075e-07 |
| secondary_charged | 0.04 | 3 | 1.0000000034537604, -0.5018130423987667, -0.15713047253306323, -0.17911839410822103 | 1.1134571820115013e-08 |
| secondary_charged | 0.08 | 2 | 0.9999987297969477, -0.5011987602790116, -0.17958220469104957 | 5.455800298981295e-06 |
| secondary_charged | 0.08 | 3 | 1.0000000680483851, -0.5018650221261223, -0.15388840349306568, -0.22527766702979987 | 2.555514538871151e-07 |

| state | κ | R | ΔM (R70−R50) | Δw |
| --- | --- | --- | --- | --- |
| partial | 0.002 | 70.0 | 2.461320036672987e-11 | 1.1532996779806126e-12 |
| partial | 0.04 | 70.0 | -4.5929482439532876e-11 | 1.0157430452295557e-12 |
| secondary_neutral | 0.002 | 70.0 | 3.277023097325582e-11 | 1.2227996393221474e-12 |
| secondary_neutral | 0.04 | 70.0 | 2.866329396056244e-11 | 1.1254330800625212e-12 |
| high_em | 0.002 | 70.0 | -3.43163719662698e-10 | 1.1358691764939977e-12 |
| high_em | 0.04 | 70.0 | -1.91562321560923e-10 | 8.713030297258229e-13 |
| charged | 0.002 | 70.0 | 4.0103032006300054e-11 | 1.1891598816760052e-12 |
| charged | 0.04 | 70.0 | -8.068923307291698e-11 | 1.0965672814222671e-12 |
| neutral | 0.002 | 70.0 | -1.7621459846850485e-12 | 1.1078915562734437e-12 |
| neutral | 0.04 | 70.0 | -2.916067387559451e-11 | 1.049826892085548e-12 |
| secondary_charged | 0.002 | 70.0 | 2.873434823413845e-11 | 1.1698420010475274e-12 |
| secondary_charged | 0.04 | 70.0 | 2.6190605240117293e-11 | 1.0871303857129533e-12 |

| state | κ | FD N | Newton residual | max profile difference | mass |
| --- | --- | --- | --- | --- | --- |
| high_em | 0.04 | 600 | 1.4204262765993292e-13 | 0.0013842241048394044 | 322.5705734926069 |
| high_em | 0.04 | 1200 | 2.896988204881268e-16 | 0.00034648026391170816 | 322.54080462008534 |
| charged | 0.04 | 600 | 3.4751715394243377e-14 | 0.0012560379496682206 | 177.16468102598807 |
| charged | 0.04 | 1200 | 1.942890293094024e-16 | 0.000314286343730652 | 177.15145415764476 |
| neutral | 0.04 | 600 | 2.8189256484623115e-14 | 0.0009455133524369774 | 138.19910572295288 |
| neutral | 0.04 | 1200 | 1.0944049096914158e-16 | 0.0002365637100055773 | 138.19096730433193 |

### 8.9 Isotropic expansion, light and orbital coefficients

Every coefficient below is fitted to independently generated metric/trajectory data. Analytic exterior comparisons are derived in the SymPy outputs and are not imposed on the fits. Full alternative ranges/orders/tolerances are in analysis_completion.json; the incomplete original analysis.json remains preserved.

| sector | inverse-rho power | mass/charge columns | free coefficients |
| --- | --- | --- | --- |
| g00_coefficients | 1 | m | -1.9999999991198587 |
| g00_coefficients | 2 | m^2, q2 | 1.9999974861433547, 1.0000035957022841 |
| g00_coefficients | 3 | m^3, m*q2 | -1.4987617650629819, -2.501992728389054 |
| spatial_coefficients | 1 | m | 1.999999715596445 |
| spatial_coefficients | 2 | m^2, q2 | 1.500671021936537, -0.500926713200877 |
| spatial_coefficients | 3 | m^3, m*q2 | 0.17160079929075414, 0.026469533976607833 |

| observable | range | columns | free coefficients | max fit residual |
| --- | --- | --- | --- | --- |
| deflection | {'R/b': 1000, 'min b/wall': 20} | m/b, m^2/b^2, q2/b^2, m^3/b^3, m*q2/b^3 | 4.000025450811731, 11.764724607093529, -2.3573387008612876, 45.6926886165852, -16.430395575366553 | 7.46513222210643e-08 |
| fixed-endpoint delay | {'R/b0': 32, 'min b0/wall': 20} | m/b, m^2/b^2, q2/b^2, m^3/b^3, m*q2/b^3 | 14.609033396744252, -96.83352839848325, 0.874368477476353, 2263.846386708418, -449.66459508143924 | 5.038503998613941e-05 |
| precession | {'e': 0.3, 'min p/wall': 30} | m/p, q2/(m*p), m^2/p^2, q2/p^2, q2^2/(m^2*p^2), m^3/p^3, m*q2/p^3, q2^2/(m*p^3), q2^3/(m^3*p^3) | 18.849622862821406, -3.141571482690915, 85.17136261756075, -37.827887551041236, -0.8128856916700619, 455.058750019585, -315.7622283930481, 29.559071024970756, 4.199423054252697 | 1.239475353465025e-07 |

Five of the 648 saved orbital quadratures returned non-finite advances (partial-charge and secondary-neutral states only, all at p/Rwall=20). They remain in the raw files with warnings and are omitted explicitly from coefficient fits without replacement or rerun. The original analysis stopped on their non-finite JSON representation; analysis_completion.py completed only the unfinished coefficient sections. The reported p/Rwall>=30 fits include none of these exclusions. Finite records with quadrature warnings are retained, so tolerance and range sensitivity still matter. The failures occur in the numerical-interior endpoint branch (periapsis below R=50); cancellation/interpolation is a candidate cause, not a demonstrated physical orbit failure.

| state | kappa | p/wall | eccentricity | tolerance | saved advance | warnings |
| --- | --- | --- | --- | --- | --- | --- |
| partial | 0.04 | 20.0 | 0.3 | 2e-12 | {'nonfinite_raw': 'nan'} | invalid value encountered in sqrt, The occurrence of roundoff error is detected, which prevents 
  the requested tolerance from being achieved.  The error may be 
  underestimated. |
| partial | 0.08 | 20.0 | 0.1 | 2e-12 | {'nonfinite_raw': 'nan'} | invalid value encountered in sqrt, The occurrence of roundoff error is detected, which prevents 
  the requested tolerance from being achieved.  The error may be 
  underestimated. |
| secondary_neutral | 0.015 | 20.0 | 0.1 | 2e-10 | {'nonfinite_raw': 'nan'} | invalid value encountered in sqrt, The occurrence of roundoff error is detected, which prevents 
  the requested tolerance from being achieved.  The error may be 
  underestimated. |
| secondary_neutral | 0.015 | 20.0 | 0.1 | 2e-12 | {'nonfinite_raw': 'nan'} | invalid value encountered in sqrt, The occurrence of roundoff error is detected, which prevents 
  the requested tolerance from being achieved.  The error may be 
  underestimated. |
| secondary_neutral | 0.08 | 20.0 | 0.1 | 2e-12 | {'nonfinite_raw': 'nan'} | invalid value encountered in sqrt, The maximum number of subdivisions (600) has been achieved.
  If increasing the limit yields no improvement it is advised to analyze 
  the integrand in order to determine the difficulties.  If the position of a 
  local difficulty can be determined (singularity, discontinuity) one will 
  probably gain from splitting up the interval and calling the integrator 
  on the subranges.  Perhaps a special-purpose integrator should be used. |

#### Free coefficient sensitivity tables

| deflection min b/wall | order | outer R/b | tol | c(m/b) | c(m²/b²) | c(q²/b²) |
| --- | --- | --- | --- | --- | --- | --- |
| 12.0 | 2 | 100.0 | 2e-10 | 3.9956505040454755 | 12.719102167117738 | -2.34038100533413 |
| 12.0 | 3 | 100.0 | 2e-10 | 4.0001090267763 | 11.737339513834637 | -2.3612000624117435 |
| 20.0 | 2 | 100.0 | 2e-10 | 3.9984549112169323 | 12.33064703753463 | -2.3561668080824427 |
| 20.0 | 3 | 100.0 | 2e-10 | 4.00002545580147 | 11.764724609314127 | -2.3573386919748103 |
| 30.0 | 2 | 100.0 | 2e-10 | 3.9992985323471744 | 12.147767444090372 | -2.3595174846358256 |
| 30.0 | 3 | 100.0 | 2e-10 | 4.000007829220785 | 11.773704963785304 | -2.3566184113911124 |
| 12.0 | 2 | 100.0 | 2e-12 | 3.9956505040454755 | 12.719102167117738 | -2.34038100533413 |
| 12.0 | 3 | 100.0 | 2e-12 | 4.0001090267763 | 11.737339513834637 | -2.3612000624117435 |
| 20.0 | 2 | 100.0 | 2e-12 | 3.9984549112169323 | 12.33064703753463 | -2.3561668080824427 |
| 20.0 | 3 | 100.0 | 2e-12 | 4.00002545580147 | 11.764724609314127 | -2.3573386919748103 |
| 30.0 | 2 | 100.0 | 2e-12 | 3.9992985323471744 | 12.147767444090372 | -2.3595174846358256 |
| 30.0 | 3 | 100.0 | 2e-12 | 4.000007829220785 | 11.773704963785304 | -2.3566184113911124 |
| 12.0 | 2 | 300.0 | 2e-10 | 3.995650499092888 | 12.719102167721463 | -2.3403810038439463 |
| 12.0 | 3 | 300.0 | 2e-10 | 4.00010902184098 | 11.737339507425343 | -2.361200054670959 |
| 20.0 | 2 | 300.0 | 2e-10 | 3.998454906271349 | 12.330647036421935 | -2.3561668065829897 |
| 20.0 | 3 | 300.0 | 2e-10 | 4.00002545089085 | 11.764724585285801 | -2.357338670262497 |
| 30.0 | 2 | 300.0 | 2e-10 | 3.9992985274211725 | 12.147767434465088 | -2.3595174772844607 |
| 30.0 | 3 | 300.0 | 2e-10 | 4.000007824271942 | 11.773704969346364 | -2.3566184102622962 |
| 12.0 | 2 | 300.0 | 2e-12 | 3.995650499092888 | 12.719102167721463 | -2.3403810038439463 |
| 12.0 | 3 | 300.0 | 2e-12 | 4.00010902184098 | 11.737339507425343 | -2.361200054670959 |
| 20.0 | 2 | 300.0 | 2e-12 | 3.998454906271349 | 12.330647036421935 | -2.3561668065829897 |
| 20.0 | 3 | 300.0 | 2e-12 | 4.00002545089085 | 11.764724585285801 | -2.357338670262497 |
| 30.0 | 2 | 300.0 | 2e-12 | 3.9992985274211725 | 12.147767434465088 | -2.3595174772844607 |
| 30.0 | 3 | 300.0 | 2e-12 | 4.000007824271942 | 11.773704969346364 | -2.3566184102622962 |
| 12.0 | 2 | 1000.0 | 2e-10 | 3.9956504990262287 | 12.719102169127197 | -2.3403810054898857 |
| 12.0 | 3 | 1000.0 | 2e-10 | 4.000109021767694 | 11.737339512240535 | -2.361200060131427 |
| 20.0 | 2 | 1000.0 | 2e-10 | 3.9984549062086727 | 12.330647038106154 | -2.3561668093398853 |
| 20.0 | 3 | 1000.0 | 2e-10 | 4.000025450811731 | 11.764724607093529 | -2.3573387008612876 |
| 30.0 | 2 | 1000.0 | 2e-10 | 3.9992985273454464 | 12.147767442502907 | -2.3595174844454343 |
| 30.0 | 3 | 1000.0 | 2e-10 | 4.000007824151952 | 11.773705029645432 | -2.3566184740372247 |
| 12.0 | 2 | 1000.0 | 2e-12 | 3.9956504990262287 | 12.719102169127197 | -2.3403810054898857 |
| 12.0 | 3 | 1000.0 | 2e-12 | 4.000109021767694 | 11.737339512240535 | -2.361200060131427 |
| 20.0 | 2 | 1000.0 | 2e-12 | 3.9984549062086727 | 12.330647038106154 | -2.3561668093398853 |
| 20.0 | 3 | 1000.0 | 2e-12 | 4.000025450811731 | 11.764724607093529 | -2.3573387008612876 |
| 30.0 | 2 | 1000.0 | 2e-12 | 3.9992985273454464 | 12.147767442502907 | -2.3595174844454343 |
| 30.0 | 3 | 1000.0 | 2e-12 | 4.000007824151952 | 11.773705029645432 | -2.3566184740372247 |

| delay min b0/wall | order | outer R/b0 | c(m/b0) | c(m²/b0²) | c(q²/b0²) |
| --- | --- | --- | --- | --- | --- |
| 12.0 | 2 | 16.0 | 11.784011818606817 | -32.44900681370884 | 1.0748657435161515 |
| 12.0 | 3 | 16.0 | 11.847432501046738 | -45.63349371273786 | -0.7604940538437868 |
| 20.0 | 2 | 16.0 | 11.824198292288582 | -37.748015086589334 | 0.4581047781195057 |
| 20.0 | 3 | 16.0 | 11.856975244373707 | -48.62268188834489 | -1.402622526927548 |
| 30.0 | 2 | 16.0 | 11.841656749069521 | -41.25510774658826 | -0.06364737443433643 |
| 30.0 | 3 | 16.0 | 11.860418232828401 | -50.25576744873167 | -1.7308403656332558 |
| 12.0 | 2 | 32.0 | 14.429727496095767 | -54.817257569661 | 4.688930371116178 |
| 12.0 | 3 | 32.0 | 14.576943134705822 | -86.38437701859141 | 2.3263661152721182 |
| 20.0 | 2 | 32.0 | 14.52318580430905 | -67.5635032715064 | 4.202596557358224 |
| 20.0 | 3 | 32.0 | 14.609033396744252 | -96.83352839848325 | 0.874368477476353 |
| 30.0 | 2 | 32.0 | 14.5687362301953 | -76.99334070590017 | 3.495929193701892 |
| 30.0 | 3 | 32.0 | 14.622788353681383 | -103.56473719803378 | -0.057610388069532226 |
| 12.0 | 2 | 64.0 | 16.961664691226215 | -80.81480736233377 | 9.908558971351935 |
| 12.0 | 3 | 64.0 | 17.239146991955387 | -141.86764670541876 | 8.517211244531163 |
| 20.0 | 2 | 64.0 | 17.138105469041943 | -105.5577641851899 | 10.539223084294255 |
| 20.0 | 3 | 64.0 | 17.31924170604571 | -168.8781588244932 | 6.579846107295191 |
| 30.0 | 2 | 64.0 | 17.23379650866028 | -125.90711477697792 | 10.346200113362508 |
| 30.0 | 3 | 64.0 | 17.359444329186772 | -189.18040794139162 | 5.0252957163983805 |

| precession e | min p/wall | order | coefficients |
| --- | --- | --- | --- |
| 0.1 | 20.0 | 2 | 18.83704989802908, -3.141487250892481, 89.94218977234945, -39.10999231772174, -0.4409025417312509 |
| 0.1 | 20.0 | 3 | 18.84976642076252, -3.1415282128721986, 84.70712750668359, -37.70105756414238, -0.8307378386834866, 460.6939712866163, -318.174495491386, 33.118451014170624, 4.1953899633008795 |
| 0.1 | 30.0 | 2 | 18.843908637311962, -3.1414157951201633, 88.25784772528375, -38.73336061934143, -0.5299192077467629 |
| 0.1 | 30.0 | 3 | 18.849621034010173, -3.141572074136407, 84.79642164323496, -37.70252683621896, -0.8121487519154367, 448.7471321766071, -311.80658814154094, 29.504827438397324, 4.069329252044293 |
| 0.1 | 45.0 | 2 | 18.846930100655626, -3.141516750382251, 87.15868539714204, -38.47111284145417, -0.5444018077981787 |
| 0.1 | 45.0 | 3 | 18.84957545056412, -3.141586237598251, 84.8376818267447, -37.70917572567469, -0.7974386638313983, 440.58116931415776, -306.892423794657, 27.76522561353723, 2.480270096006166 |
| 0.3 | 20.0 | 2 | 18.836804169624532, -3.1413006679503845, 90.42644266788488, -39.30876902877051, -0.4556950185771288 |
| 0.3 | 20.0 | 3 | 18.849776132896604, -3.1415285183942467, 85.07623446514188, -37.819703886548226, -0.8364477891644859, 467.81661842719166, -323.1289573191859, 33.03077431459734, 5.048077249417415 |
| 0.3 | 30.0 | 2 | 18.843828671127792, -3.1414147801216545, 88.68182554094197, -38.870977626905514, -0.5273104857789586 |
| 0.3 | 30.0 | 3 | 18.849622862821406, -3.141571482690915, 85.17136261756075, -37.827887551041236, -0.8128856916700619, 455.058750019585, -315.7622283930481, 29.559071024970756, 4.199423054252697 |
| 0.3 | 45.0 | 2 | 18.846893474132834, -3.1415162368628797, 87.56706981234797, -38.605829338960504, -0.5417156114058731 |
| 0.3 | 45.0 | 3 | 18.84957600054511, -3.141586072300955, 85.21377399081625, -37.83469098197378, -0.7977554998244161, 446.6659746029163, -310.7209324118286, 27.778778898949675, 2.5598862762602006 |
| 0.5 | 20.0 | 2 | 18.836345835330793, -3.141243715251439, 91.33270548020529, -39.60145537233815, -0.44409072009046646 |
| 0.5 | 20.0 | 3 | 18.849785416099333, -3.1415171252432543, 85.82287747437901, -38.07197950654425, -0.8431240258875337, 480.93489525404163, -331.01452394813924, 32.89006804930828, 6.091286415717755 |
| 0.5 | 30.0 | 2 | 18.843668684839592, -3.1414127664877998, 89.52980449000535, -39.14621153788965, -0.52208781774779 |
| 0.5 | 30.0 | 3 | 18.849626530575097, -3.1415702938984587, 85.92123132688273, -38.078611348773634, -0.8143632609226067, 467.6865801711268, -323.67546593247715, 29.668324237625935, 4.460538551352387 |
| 0.5 | 45.0 | 2 | 18.846820202266148, -3.141515213172302, 88.38384979665402, -38.87526410534854, -0.5363398357621465 |
| 0.5 | 45.0 | 3 | 18.849577086094786, -3.1415857189585483, 85.96596747438193, -38.08573404582809, -0.7984061390523365, 458.83572755703557, -318.37611773776905, 27.805340233620036, 2.7248992269710164 |

#### Independent box/mesh optical checks and core-grazing comparisons

The RN inward extension is a comparison preparation; the numerical core remains authoritative. The tabulated finite-size departure is measured relative to that comparison at identical measured mass and charge.

| state | method | b | deflection difference |
| --- | --- | --- | --- |
| neutral | R70_collocation | 7.933730948127973 | 2.325251102774928e-12 |
| neutral | R70_collocation | 52.89153965418649 | -1.7497114868092467e-13 |
| neutral | R70_collocation | 185.1203887896527 | -1.900701818158268e-13 |
| neutral | R70_FD_600 | 7.933730948127973 | 1.5678919091488552e-05 |
| neutral | R70_FD_600 | 52.89153965418649 | 1.3496980915128631e-06 |
| neutral | R70_FD_600 | 185.1203887896527 | 3.7552444576149924e-07 |
| neutral | R70_FD_1200 | 7.933730948127973 | 3.91365094953855e-06 |
| neutral | R70_FD_1200 | 52.89153965418649 | 3.3669575527639495e-07 |
| neutral | R70_FD_1200 | 185.1203887896527 | 9.36764799064349e-08 |
| charged | R70_collocation | 9.113333322868254 | 8.633627146537037e-11 |
| charged | R70_collocation | 60.75555548578835 | -2.255973186038318e-13 |
| charged | R70_collocation | 212.64444420025924 | -1.674216321134736e-13 |
| charged | R70_FD_600 | 9.113333322868254 | 1.8994689757079186e-05 |
| charged | R70_FD_600 | 60.75555548578835 | 1.9064720153672e-06 |
| charged | R70_FD_600 | 212.64444420025924 | 5.318945679455567e-07 |
| charged | R70_FD_1200 | 9.113333322868254 | 4.744182448224166e-06 |
| charged | R70_FD_1200 | 60.75555548578835 | 4.759698422063252e-07 |
| charged | R70_FD_1200 | 212.64444420025924 | 1.3279211641403776e-07 |
| high_em | R70_collocation | 12.147008717632485 | 4.318456703344964e-11 |
| high_em | R70_collocation | 80.98005811754989 | -1.887379141862766e-13 |
| high_em | R70_collocation | 283.4302034114246 | -1.865174681370263e-13 |
| high_em | R70_FD_600 | 12.147008717632485 | 3.0206462241721965e-05 |
| high_em | R70_FD_600 | 80.98005811754989 | 3.2393228561744536e-06 |
| high_em | R70_FD_600 | 283.4302034114246 | 9.007920471759689e-07 |
| high_em | R70_FD_1200 | 12.147008717632485 | 7.544123619140919e-06 |
| high_em | R70_FD_1200 | 80.98005811754989 | 8.089354333051801e-07 |
| high_em | R70_FD_1200 | 283.4302034114246 | 2.249490962391576e-07 |
| partial | R70_collocation | 8.421360489210524 | -5.6412652327253454e-12 |
| partial | R70_collocation | 56.1424032614035 | 4.1744385725905886e-14 |
| partial | R70_collocation | 196.49841141491225 | 2.220446049250313e-14 |
| secondary_neutral | R70_collocation | 7.698972078262049 | -7.052136652418994e-13 |
| secondary_neutral | R70_collocation | 51.32648052174699 | -3.6148861681795097e-13 |
| secondary_neutral | R70_collocation | 179.64268182611445 | -1.7008616737257398e-13 |
| secondary_charged | R70_collocation | 8.260587789881352 | 4.907185768843192e-13 |
| secondary_charged | R70_collocation | 55.07058526587568 | 1.9273471707492718e-13 |
| secondary_charged | R70_collocation | 192.7470484305649 | -3.108624468950438e-14 |

| state | method | p | advance difference |
| --- | --- | --- | --- |
| neutral | R70_collocation | 79.33730948127973 | 1.2151168959917413e-11 |
| neutral | R70_collocation | 185.1203887896527 | -1.092459456231154e-13 |
| neutral | R70_FD_600 | 79.33730948127973 | 1.4647168010917255e-05 |
| neutral | R70_FD_600 | 185.1203887896527 | 1.7762925388353779e-06 |
| neutral | R70_FD_1200 | 79.33730948127973 | 3.666953521275218e-06 |
| neutral | R70_FD_1200 | 185.1203887896527 | 4.4310383628953787e-07 |
| charged | R70_collocation | 91.13333322868253 | -1.3535839116229909e-12 |
| charged | R70_collocation | 212.64444420025924 | 1.2789769243681803e-13 |
| charged | R70_FD_600 | 91.13333322868253 | 6.639654177575949e-06 |
| charged | R70_FD_600 | 212.64444420025924 | 2.804494990904516e-06 |
| charged | R70_FD_1200 | 91.13333322868253 | 1.6576601691298265e-06 |
| charged | R70_FD_1200 | 212.64444420025924 | 7.001732580391717e-07 |
| high_em | R70_collocation | 121.47008717632484 | -3.055333763768431e-13 |
| high_em | R70_collocation | 283.4302034114246 | 3.126388037344441e-13 |
| high_em | R70_FD_600 | 121.47008717632484 | 1.1716107265691278e-05 |
| high_em | R70_FD_600 | 283.4302034114246 | 4.925419222701066e-06 |
| high_em | R70_FD_1200 | 121.47008717632484 | 2.925826196431558e-06 |
| high_em | R70_FD_1200 | 283.4302034114246 | 1.2300112643970351e-06 |
| partial | R70_collocation | 84.21360489210525 | -1.9729906597376612e-10 |
| partial | R70_collocation | 196.49841141491225 | -4.494182803682634e-12 |
| secondary_neutral | R70_collocation | 76.98972078262048 | -2.8886493197433083e-10 |
| secondary_neutral | R70_collocation | 179.64268182611445 | 3.481659405224491e-13 |
| secondary_charged | R70_collocation | 82.60587789881352 | -9.530882749686498e-10 |
| secondary_charged | R70_collocation | 192.7470484305649 | -5.545786052607582e-12 |

| state | κ | b/wall | deflection(core−RN) | fixed-b delay(core−RN) |
| --- | --- | --- | --- | --- |
| neutral | 0.015 | 2.0 | -0.0005233642192998822 | -0.0031189317915050196 |
| neutral | 0.015 | 3.0 | -7.059635525497043e-06 | -6.114463394624181e-05 |
| neutral | 0.015 | 4.0 | -1.1344336225960205e-07 | -1.2878881534561515e-06 |
| neutral | 0.015 | 6.0 | -3.8682834713199554e-11 | -1.2314558262005448e-09 |
| neutral | 0.015 | 12.0 | 3.8813396940895473e-13 | 2.546585164964199e-11 |
| neutral | 0.04 | 2.0 | -0.0013697115159363449 | -0.008016889612918021 |
| neutral | 0.04 | 3.0 | -1.3684317264672785e-05 | -0.00011674921006488148 |
| neutral | 0.04 | 4.0 | -1.7222028203534023e-07 | -1.9283788788015954e-06 |
| neutral | 0.04 | 6.0 | -4.516831353384987e-11 | -1.1878000805154443e-09 |
| neutral | 0.04 | 12.0 | 3.6415315207705135e-13 | 3.637978807091713e-11 |
| neutral | 0.08 | 2.0 | -0.0030093140636489046 | -0.016808716225568787 |
| neutral | 0.08 | 3.0 | -1.8272996851198542e-05 | -0.00014957041457819287 |
| neutral | 0.08 | 4.0 | -1.630261770024788e-07 | -1.7547399693285115e-06 |
| neutral | 0.08 | 6.0 | -2.6370461370106568e-11 | -9.38598532229662e-10 |
| neutral | 0.08 | 12.0 | -3.4727776210274897e-13 | 5.4569682106375694e-11 |
| charged | 0.015 | 2.0 | -0.0002076838231048761 | -0.0014104405986472557 |
| charged | 0.015 | 3.0 | -1.3900320894322249e-06 | -1.3780985682387836e-05 |
| charged | 0.015 | 4.0 | -1.1504482699820073e-08 | -1.5041041478980333e-07 |
| charged | 0.015 | 6.0 | -4.4577674884749285e-12 | 7.275957614183426e-12 |
| charged | 0.015 | 12.0 | -1.2256862191861728e-13 | -7.275957614183426e-12 |
| charged | 0.04 | 2.0 | -0.0005833238294399301 | -0.003869447232773382 |
| charged | 0.04 | 3.0 | -2.84143621076538e-06 | -2.7584170311456546e-05 |
| charged | 0.04 | 4.0 | -1.8265688517260514e-08 | -2.33530045079533e-07 |
| charged | 0.04 | 6.0 | -1.3528289599662457e-11 | -1.1823431123048067e-10 |
| charged | 0.04 | 12.0 | -3.352873534367973e-13 | -1.0913936421275139e-11 |
| charged | 0.08 | 2.0 | -0.0015142786981017231 | -0.009476046191593923 |
| charged | 0.08 | 3.0 | -4.349687408478076e-06 | -4.002760124421911e-05 |
| charged | 0.08 | 4.0 | -1.9875709522665375e-08 | -2.40799636230804e-07 |
| charged | 0.08 | 6.0 | -6.59561294469313e-12 | -2.673914423212409e-10 |
| charged | 0.08 | 12.0 | -2.7267077484793845e-13 | 1.8189894035458565e-11 |
| high_em | 0.015 | 2.0 | -1.236587829067659e-05 | -0.00011104049917776138 |
| high_em | 0.015 | 3.0 | -7.601219653707858e-09 | -1.0055009624920785e-07 |
| high_em | 0.015 | 4.0 | -9.071854378817079e-12 | 2.4920154828578234e-10 |
| high_em | 0.015 | 6.0 | -6.572520305780927e-14 | 7.457856554538012e-11 |
| high_em | 0.015 | 12.0 | -2.184918912462308e-13 | 1.4551915228366852e-11 |
| high_em | 0.04 | 2.0 | -4.701539711016167e-05 | -0.00040452547273162054 |
| high_em | 0.04 | 3.0 | -2.0082945528798746e-08 | -2.5507779355393723e-07 |
| high_em | 0.04 | 4.0 | -1.4269918580112062e-11 | -5.366018740460277e-10 |
| high_em | 0.04 | 6.0 | -5.608846720406291e-13 | 1.9826984498649836e-10 |
| high_em | 0.04 | 12.0 | -3.8413716652030416e-13 | -1.4551915228366852e-11 |
| high_em | 0.08 | 2.0 | -0.00037049780734665916 | -0.002744079492003948 |
| high_em | 0.08 | 3.0 | -9.461914585173758e-08 | -1.0401190593256615e-06 |
| high_em | 0.08 | 4.0 | -2.7354118969924457e-11 | -1.089574652723968e-09 |
| high_em | 0.08 | 6.0 | 1.3988810110276972e-13 | 4.0381564758718014e-10 |
| high_em | 0.08 | 12.0 | 7.37188088351104e-14 | 2.1827872842550278e-11 |
| partial | 0.015 | 2.0 | -0.0003297674347928492 | -0.0020789651975974266 |
| partial | 0.015 | 3.0 | -3.173783200249858e-06 | -2.914860760938609e-05 |
| partial | 0.015 | 4.0 | -3.720216446012614e-08 | -4.485264071263373e-07 |
| partial | 0.015 | 6.0 | -6.1741722845454206e-12 | 1.1459633242338896e-10 |
| partial | 0.015 | 12.0 | -1.2390088954816747e-13 | -3.637978807091713e-12 |
| partial | 0.04 | 2.0 | -0.0008922700996101263 | -0.005505528738467547 |
| partial | 0.04 | 3.0 | -6.3466867419315065e-06 | -5.7203116739401594e-05 |
| partial | 0.04 | 4.0 | -5.841940131645629e-08 | -6.918007784406655e-07 |
| partial | 0.04 | 6.0 | -1.3570922163808063e-11 | -4.05634636990726e-10 |
| partial | 0.04 | 12.0 | -5.000444502911705e-13 | -3.637978807091713e-12 |
| partial | 0.08 | 2.0 | -0.0021181558979210813 | -0.012369921642857662 |
| partial | 0.08 | 3.0 | -9.150482259911996e-06 | -7.845367781555979e-05 |
| partial | 0.08 | 4.0 | -6.077311676122577e-08 | -6.853870218037628e-07 |
| partial | 0.08 | 6.0 | -1.7414514275060355e-11 | -8.694769348949194e-10 |
| partial | 0.08 | 12.0 | -1.4477308241112041e-13 | 4.001776687800884e-11 |
| secondary_neutral | 0.015 | 2.0 | -0.0007306288059156785 | -0.004239155009145179 |
| secondary_neutral | 0.015 | 3.0 | -1.6363221571946696e-05 | -0.00013693478649656754 |
| secondary_neutral | 0.015 | 4.0 | -3.9179138999756447e-07 | -4.2939554987242445e-06 |
| secondary_neutral | 0.015 | 6.0 | -3.669522463667363e-10 | -5.8862497098743916e-09 |
| secondary_neutral | 0.015 | 12.0 | -2.204458837695711e-12 | -1.1641532182693481e-10 |
| secondary_neutral | 0.04 | 2.0 | -0.0018799828684024078 | -0.010878381032853213 |
| secondary_neutral | 0.04 | 3.0 | -3.687880489566808e-05 | -0.00030842938394926023 |
| secondary_neutral | 0.04 | 4.0 | -8.069862866832977e-07 | -8.848229299474042e-06 |
| secondary_neutral | 0.04 | 6.0 | -7.297056292543402e-10 | -1.1850715964101255e-08 |
| secondary_neutral | 0.04 | 12.0 | 9.14823772291129e-14 | 7.275957614183426e-12 |
| secondary_neutral | 0.08 | 2.0 | -0.003636253842068893 | -0.020882130187146686 |
| secondary_neutral | 0.08 | 3.0 | -5.804975481105146e-05 | -0.0004834910387216951 |
| secondary_neutral | 0.08 | 4.0 | -1.130934990989374e-06 | -1.2374726793495938e-05 |
| secondary_neutral | 0.08 | 6.0 | -1.0508611758552888e-09 | -1.6802005120553076e-08 |
| secondary_neutral | 0.08 | 12.0 | -1.8074430840897548e-13 | -1.0913936421275139e-11 |
| secondary_charged | 0.015 | 2.0 | -0.00047946291418954345 | -0.00296586378954089 |
| secondary_charged | 0.015 | 3.0 | -7.957458472596102e-06 | -7.124576859496301e-05 |
| secondary_charged | 0.015 | 4.0 | -1.484420923958396e-07 | -1.7435222616768442e-06 |
| secondary_charged | 0.015 | 6.0 | -9.880229967507148e-11 | -2.2464519133791327e-09 |
| secondary_charged | 0.015 | 12.0 | 1.9539925233402755e-13 | 1.0913936421275139e-11 |
| secondary_charged | 0.04 | 2.0 | -0.0012518537725747514 | -0.007708809490850399 |
| secondary_charged | 0.04 | 3.0 | -1.8338540466178443e-05 | -0.00016375957329728408 |
| secondary_charged | 0.04 | 4.0 | -3.178115952628957e-07 | -3.7268910091370344e-06 |
| secondary_charged | 0.04 | 6.0 | -2.1336399314009213e-10 | -2.763044903986156e-09 |
| secondary_charged | 0.04 | 12.0 | -3.015365734881925e-13 | -2.1827872842550278e-11 |
| secondary_charged | 0.08 | 2.0 | -0.002481532494345462 | -0.015124781704798806 |
| secondary_charged | 0.08 | 3.0 | -2.9986606292720097e-05 | -0.00026588193668430904 |
| secondary_charged | 0.08 | 4.0 | -4.7632438349154427e-07 | -5.557406439038459e-06 |
| secondary_charged | 0.08 | 6.0 | -3.4907587931343187e-10 | -5.8498699218034744e-09 |
| secondary_charged | 0.08 | 12.0 | -4.0678571622265736e-13 | 3.637978807091713e-12 |


## 9. Exact symbolic output and scripts

The following are literal serialized SymPy results from the guarded derivations. They are included to make signs, volume weights, source conventions and analytic comparisons reviewable without reconstructing them from prose.

### ADM foundations

```json
{
  "base_commit": "9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c",
  "physics_target_assertions": 0,
  "gravitomagnetic_metric": {
    "g_cov": "Matrix([[1, h_x, h_y, h_z], [h_x, -1, 0, 0], [h_y, 0, -1, 0], [h_z, 0, 0, -1]])",
    "inverse": "Matrix([[1/(h_x**2 + h_y**2 + h_z**2 + 1), h_x/(h_x**2 + h_y**2 + h_z**2 + 1), h_y/(h_x**2 + h_y**2 + h_z**2 + 1), h_z/(h_x**2 + h_y**2 + h_z**2 + 1)], [h_x/(h_x**2 + h_y**2 + h_z**2 + 1), -(h_y**2 + h_z**2 + 1)/(h_x**2 + h_y**2 + h_z**2 + 1), h_x*h_y/(h_x**2 + h_y**2 + h_z**2 + 1), h_x*h_z/(h_x**2 + h_y**2 + h_z**2 + 1)], [h_y/(h_x**2 + h_y**2 + h_z**2 + 1), h_x*h_y/(h_x**2 + h_y**2 + h_z**2 + 1), -(h_x**2 + h_z**2 + 1)/(h_x**2 + h_y**2 + h_z**2 + 1), h_y*h_z/(h_x**2 + h_y**2 + h_z**2 + 1)], [h_z/(h_x**2 + h_y**2 + h_z**2 + 1), h_x*h_z/(h_x**2 + h_y**2 + h_z**2 + 1), h_y*h_z/(h_x**2 + h_y**2 + h_z**2 + 1), -(h_x**2 + h_y**2 + 1)/(h_x**2 + h_y**2 + h_z**2 + 1)]])",
    "determinant": "-h_x**2 - h_y**2 - h_z**2 - 1",
    "ADM_lapse": "sqrt(h_x**2 + h_y**2 + h_z**2 + 1)",
    "ADM_shift": "Matrix([[-h_x], [-h_y], [-h_z]])",
    "inverse_check": "Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])",
    "linearized_Einstein": "In Lorenz gauge, Box hbar_mu_nu=-2*kappa*T_mu_nu with the locked Einstein/Ricci convention. Stationary: Laplace hbar_0i=2*kappa*T_0i=-2*kappa*T^{0i}; h_0i=kappa/(2*pi) integral T^{0i}(xprime)/|x-xprime| d3xprime. Trace reversal does not change 0i.",
    "point_current_coefficient": "kappa P_i/(2*pi r)=4 (G_ind/c^4)*physical momentum-energy current normalization; physical units restored with B1 E0,P0."
  },
  "process_hwm_bytes": 112209920,
  "linearized_shift_Einstein": {
    "R0i_direct_from_Christoffels": [
      "Derivative(h0(x, y, z), (y, 2))/2 + Derivative(h0(x, y, z), (z, 2))/2 - Derivative(h1(x, y, z), x, y)/2 - Derivative(h2(x, y, z), x, z)/2",
      "Derivative(h1(x, y, z), (x, 2))/2 + Derivative(h1(x, y, z), (z, 2))/2 - Derivative(h0(x, y, z), x, y)/2 - Derivative(h2(x, y, z), y, z)/2",
      "Derivative(h2(x, y, z), (x, 2))/2 + Derivative(h2(x, y, z), (y, 2))/2 - Derivative(h0(x, y, z), x, z)/2 - Derivative(h1(x, y, z), y, z)/2"
    ],
    "direct_minus_half_laplace_minus_gradient_divergence": [
      "0",
      "0",
      "0"
    ],
    "Lorenz_condition": "Derivative(h0(x, y, z), x) + Derivative(h1(x, y, z), y) + Derivative(h2(x, y, z), z) = 0"
  },
  "scalar_ADM_legendre": {
    "L_chi_kin_grad": "b_x*b_y*b_z*(-N*(u_z**2/b_z**2 + u_y**2/b_y**2 + u_x**2/b_x**2)/2 + (-beta_x*u_x - beta_y*u_y - beta_z*u_z + u_dot)**2/(2*N))",
    "u_dot": "N*p_u/(b_x*b_y*b_z) + beta_x*u_x + beta_y*u_y + beta_z*u_z",
    "H_chi_kin_grad": "(N*b_x**2*b_y**2*u_z**2 + N*b_x**2*b_z**2*u_y**2 + N*b_y**2*b_z**2*u_x**2 + N*p_u**2 + 2*b_x*b_y*b_z*beta_x*p_u*u_x + 2*b_x*b_y*b_z*beta_y*p_u*u_y + 2*b_x*b_y*b_z*beta_z*p_u*u_z)/(2*b_x*b_y*b_z)",
    "Hamilton_equation_residual": "0"
  },
  "complex_ADM_and_Noether": {
    "Phi": "X+iY; p=pR+i pI; real canonical momenta=(2pR,2pI)",
    "L_Phi_kin_grad": "-N*b_x*b_y*b_z*(DX_x**2/b_x**2 + DX_y**2/b_y**2 + DX_z**2/b_z**2 + DY_x**2/b_x**2 + DY_y**2/b_y**2 + DY_z**2/b_z**2) + b_x*b_y*b_z*((-DX_x*beta_x - DX_y*beta_y - DX_z*beta_z + Xdot)**2 + (-DY_x*beta_x - DY_y*beta_y - DY_z*beta_z + Ydot)**2)/N",
    "Hamiltonian": "(DX_x**2*N*b_y**2*b_z**2 + 2*DX_x*b_x*b_y*b_z*beta_x*pR + DX_y**2*N*b_x**2*b_z**2 + 2*DX_y*b_x*b_y*b_z*beta_y*pR + DX_z**2*N*b_x**2*b_y**2 + 2*DX_z*b_x*b_y*b_z*beta_z*pR + DY_x**2*N*b_y**2*b_z**2 + 2*DY_x*b_x*b_y*b_z*beta_x*pI + DY_y**2*N*b_x**2*b_z**2 + 2*DY_y*b_x*b_y*b_z*beta_y*pI + DY_z**2*N*b_x**2*b_y**2 + 2*DY_z*b_x*b_y*b_z*beta_z*pI + N*pI**2 + N*pR**2)/(b_x*b_y*b_z)",
    "Q_species_density": "-2*X*pI + 2*Y*pR",
    "Hamilton_velocity_residuals": [
      "0",
      "0"
    ],
    "spatial_covariant_parts": "D_i X=partial_i X-s A_i Y; D_i Y=partial_i Y+s A_i X"
  },
  "Maxwell_ADM_legendre": {
    "L_EM": "-N*b_x*b_y*b_z*(F_xy**2/(b_x**2*b_y**2) + F_xz**2/(b_x**2*b_z**2) + F_yz**2/(b_y**2*b_z**2))/(2*alpha) + b_x*b_y*b_z*((F_0z - F_xz*beta_x - F_yz*beta_y)**2/b_z**2 + (F_0y - F_xy*beta_x + F_yz*beta_z)**2/b_y**2 + (F_0x + F_xy*beta_y + F_xz*beta_z)**2/b_x**2)/(2*N*alpha)",
    "F0_solution": "Matrix([[-F_xy*beta_y - F_xz*beta_z + N*Pi_x*alpha*b_x/(b_y*b_z)], [F_xy*beta_x - F_yz*beta_z + N*Pi_y*alpha*b_y/(b_x*b_z)], [F_xz*beta_x + F_yz*beta_y + N*Pi_z*alpha*b_z/(b_x*b_y)]])",
    "H_EM": "(F_xy**2*N*b_z**2 - 2*F_xy*Pi_x*alpha*b_x*b_y*b_z*beta_y + 2*F_xy*Pi_y*alpha*b_x*b_y*b_z*beta_x + F_xz**2*N*b_y**2 - 2*F_xz*Pi_x*alpha*b_x*b_y*b_z*beta_z + 2*F_xz*Pi_z*alpha*b_x*b_y*b_z*beta_x + F_yz**2*N*b_x**2 - 2*F_yz*Pi_y*alpha*b_x*b_y*b_z*beta_z + 2*F_yz*Pi_z*alpha*b_x*b_y*b_z*beta_y + N*Pi_x**2*alpha**2*b_x**2 + N*Pi_y**2*alpha**2*b_y**2 + N*Pi_z**2*alpha**2*b_z**2)/(2*alpha*b_x*b_y*b_z)",
    "derived_minus_ADM_expression": "0",
    "parent_Hamiltonian": "H = integral [N/sqrt(gamma)*(pu^2/2+sum|p_s|^2+alpha gamma_ij Pi^i Pi^j/2)+N sqrt(gamma)*(gamma^ij*(u_i u_j/2+sum(D_i psi_s)^*D_j psi_s)+V+F_ij F_kl gamma^ik gamma^jl/(4 alpha))+beta^i*(pu u_i+2 Re sum p_s^*D_i psi_s+Pi^j F_ij)] d3x.",
    "constraint": "div Pi=-2 sum_s s Im(psi_s^* p_s). The external static source-charge density, when present, is separately added and conserved."
  },
  "TT_exact_work": {
    "spatial_metric": "Matrix([[h_plus + 1, 0, 0], [0, 1 - h_plus, 0], [0, 0, 1]])",
    "sqrt_gamma": "sqrt(-(h_plus - 1)*(h_plus + 1))",
    "exact_identity": "dH/dtau=-1/2*hdot_plus*integral sqrt(gamma)*(T^{xx}-T^{yy}) d3x for unit lapse and zero shift.",
    "requested_bare_measure_scope": "The formula without sqrt(gamma) is exact for the densitized stress mathcalT^{ij}=sqrt(gamma) T^{ij}, or at leading weak-strain order. Both stress conventions must be labeled. No metric-volume factor is silently discarded.",
    "lattice_check": "Compute partial H_h/partial h_plus from all metric weights; compare integrated work to H(t)-H(0) with dt refinement. The response is to supplied spatially homogeneous TT strain, not a solved vacuum gravitational wave."
  },
  "RN_isotropic_series": {
    "areal_radius": "m + rho + (m**2 - q2)/(4*rho)",
    "g00_series": "1 + x**2*(2*m**2 + q2) + x**3*(-2*m*q2 - 2*m*(3*m**2/4 + q2/4)) + x**4*(-2*m*(-m**3 + 2*m*(m**2/4 - q2/4)) + q2*(5*m**2/2 + q2/2)) - 2*m*x + O(x**5)",
    "minus_gij_series": "1 + x**2*(3*m**2/2 - q2/2) + x**4*(m**2/4 - q2/4)**2 + 2*m*x + 2*m*x**3*(m**2/4 - q2/4) + O(x**5)",
    "radial_map_residual": "0",
    "normalization": "m=kappa*M_ADM/(8*pi), q2=kappa*alpha*Qnet^2/(32*pi^2); no new material parameter."
  },
  "geodesics": {
    "null_radial": "(dr/dlambda)^2=F*(E^2/A-L^2/r^2)",
    "timelike_radial": "(dr/ds)^2=F*(E^2/A-1-L^2/r^2)",
    "circular_L_squared": "r**3*Derivative(A(r), r)/(-r*Derivative(A(r), r) + 2*A(r))",
    "circular_E_squared": "2*A(r)**2/(-r*Derivative(A(r), r) + 2*A(r))",
    "circular_extremum_residual": "0",
    "RN_Binet": "u_second+u=m/L^2+3*m*u^2-q2*u/L^2-2*q2*u^3",
    "charge_order_warning": "Neutral test-particle RN precession includes a leading q2/(m*p_orb) term as well as second-order terms. Fit a free polynomial in charge ratio q2/m^2 at each 1/p order rather than omitting this contribution.",
    "Shapiro_geometry": "State finite emitter/receiver coordinates and flat baseline explicitly. Fixed impact parameter and fixed endpoints define different delay coefficients; do not conflate them."
  },
  "local_shift_Gauss_identity": {
    "edge_H": "2*ka*(bi*pi + br*pr)*cos(theta) - 2*ka*(bi*pr - br*pi)*sin(theta) - 2*kb*(ai*qi + ar*qr)*cos(theta) - 2*kb*(ai*qr - ar*qi)*sin(theta)",
    "charge_rate_plus_H_theta": "0",
    "update_scope": "Updating the edge electric momentum by the exactly integrated endpoint charge change is this local Hamiltonian flow, not a constraint projection. The opposite endpoint changes by the negative amount.",
    "EM_shift_shear": "For one plaquette H=(a dot Pi)(b dot theta), with b its oriented curl and opposite-edge coefficients equal, b dot a=0. Exact theta += dt*a*(b dot theta); Pi -= dt*b*(a dot Pi). Incidence times b=0 preserves Gauss."
  }
}
```

### lattice/TT/optical supplement

```json
{
  "base_commit": "9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c",
  "physics_target_assertions": 0,
  "TT_metric_stress_variation": {
    "H": "Fxy**2*sqrt(1 - h**2)/(2*alpha*(1 - h)*(h + 1)) + Fxz**2*sqrt(1 - h**2)/(2*alpha*(h + 1)) + Fyz**2*sqrt(1 - h**2)/(2*alpha*(1 - h)) + Gx*sqrt(1 - h**2)/(h + 1) + Gy*sqrt(1 - h**2)/(1 - h) + Gz*sqrt(1 - h**2) + K/sqrt(1 - h**2) + Pi_x**2*alpha*(h + 1)/(2*sqrt(1 - h**2)) + Pi_y**2*alpha*(1 - h)/(2*sqrt(1 - h**2)) + Pi_z**2*alpha/(2*sqrt(1 - h**2)) + V*sqrt(1 - h**2)",
    "integrated_densitized_stress_difference": "2*Gx*sqrt(1 - h**2)/(h + 1)**2 - 2*Gy*sqrt(1 - h**2)/(1 - h)**2 + (1/(h + 1) - 1/(1 - h))*(-Gx*sqrt(1 - h**2)/(h + 1) - Gy*sqrt(1 - h**2)/(1 - h) - Gz*sqrt(1 - h**2) + K/sqrt(1 - h**2) - V*sqrt(1 - h**2)) + (1/(h + 1) - 1/(1 - h))*(Fxy**2*sqrt(1 - h**2)/(2*alpha*(1 - h)*(h + 1)) + Fxz**2*sqrt(1 - h**2)/(2*alpha*(h + 1)) + Fyz**2*sqrt(1 - h**2)/(2*alpha*(1 - h)) + Pi_x**2*alpha*(h + 1)/(2*sqrt(1 - h**2)) + Pi_y**2*alpha*(1 - h)/(2*sqrt(1 - h**2)) + Pi_z**2*alpha/(2*sqrt(1 - h**2))) - (Fyz**2*sqrt(1 - h**2)/(alpha*(1 - h)) + Pi_x**2*alpha*(h + 1)/sqrt(1 - h**2))/(h + 1) + (Fxz**2*sqrt(1 - h**2)/(alpha*(h + 1)) + Pi_y**2*alpha*(1 - h)/sqrt(1 - h**2))/(1 - h)",
    "dH_dh_plus_half_stress": "0",
    "bare_coordinate_measure_stress": "(2*Gx*sqrt(1 - h**2)/(h + 1)**2 - 2*Gy*sqrt(1 - h**2)/(1 - h)**2 + (1/(h + 1) - 1/(1 - h))*(-Gx*sqrt(1 - h**2)/(h + 1) - Gy*sqrt(1 - h**2)/(1 - h) - Gz*sqrt(1 - h**2) + K/sqrt(1 - h**2) - V*sqrt(1 - h**2)) + (1/(h + 1) - 1/(1 - h))*(Fxy**2*sqrt(1 - h**2)/(2*alpha*(1 - h)*(h + 1)) + Fxz**2*sqrt(1 - h**2)/(2*alpha*(h + 1)) + Fyz**2*sqrt(1 - h**2)/(2*alpha*(1 - h)) + Pi_x**2*alpha*(h + 1)/(2*sqrt(1 - h**2)) + Pi_y**2*alpha*(1 - h)/(2*sqrt(1 - h**2)) + Pi_z**2*alpha/(2*sqrt(1 - h**2))) - (Fyz**2*sqrt(1 - h**2)/(alpha*(1 - h)) + Pi_x**2*alpha*(h + 1)/sqrt(1 - h**2))/(h + 1) + (Fxz**2*sqrt(1 - h**2)/(alpha*(h + 1)) + Pi_y**2*alpha*(1 - h)/sqrt(1 - h**2))/(1 - h))/sqrt(1 - h**2)",
    "scope": "The exact work identity uses densitized stress or the explicit sqrt(gamma) volume element. Core and global quadrupoles are reported separately for charged Coulomb tails."
  },
  "process_hwm_bytes": 114208768,
  "shift_geodesic_comparison": {
    "coordinate_acceleration_at_origin": [
      "-B_g*v_y",
      "B_g*v_x",
      "0"
    ],
    "small_B_coefficients": [
      "-v_y",
      "v_x",
      "0"
    ],
    "rest_acceleration_at_origin": [
      "0",
      "0",
      "0"
    ],
    "interpretation": "A point-probe comparison for the supplied exact g00=1 shift metric. Live field compositions supply their measured accelerations independently."
  },
  "cubic_lattice_incidence": {
    "node_edge_incidence": "Matrix([[-1, 0, 0, 0, -1, 0, 0, 0, -1, 0, 0, 0], [0, -1, 0, 0, 0, -1, 0, 0, 1, 0, 0, 0], [0, 0, -1, 0, 1, 0, 0, 0, 0, -1, 0, 0], [0, 0, 0, -1, 0, 1, 0, 0, 0, 1, 0, 0], [1, 0, 0, 0, 0, 0, -1, 0, 0, 0, -1, 0], [0, 1, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0], [0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, -1], [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]])",
    "edge_face_incidence": "Matrix([[1, 0, 1, 0, 0, 0], [0, 1, -1, 0, 0, 0], [-1, 0, 0, 1, 0, 0], [0, -1, 0, -1, 0, 0], [-1, 0, 0, 0, 1, 0], [0, -1, 0, 0, -1, 0], [1, 0, 0, 0, 0, 1], [0, 1, 0, 0, 0, -1], [0, 0, -1, 0, -1, 0], [0, 0, 0, -1, 1, 0], [0, 0, 1, 0, 0, -1], [0, 0, 0, 1, 0, 1]])",
    "div_curl": "Matrix([[0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])",
    "canonical_structure": "Gauge links transform theta_ij -> theta_ij + Lambda_i-Lambda_j, psi_i -> exp(i s Lambda_i) psi_i. Every potential edge and local shift term is gauge invariant; kinetic flow preserves node charges. Gauss is the moment map, not a projected condition."
  },
  "null_exterior_asymptotic_derivation": {
    "turning_radius_integrand": "[1 - 2 (m/r0) U + (q2/r0^2) V]^{-1/2}; U=cos(theta)+1/(1+cos(theta)), V=1+cos(theta)^2",
    "integral_U": "2",
    "integral_U_squared": "-4/3 + 5*pi/4",
    "integral_V": "3*pi/4",
    "r0_coefficients": [
      "4",
      "-4 + 15*pi/4",
      "-3*pi/4"
    ],
    "impact_parameter_coefficients": [
      "4",
      "15*pi/4",
      "-3*pi/4"
    ],
    "separation": "Analytic comparison derived from the exterior field equations; no fitted coefficient or trajectory is constrained to these values."
  },
  "Shapiro_endpoint_convention": {
    "first_order_integral_primitive": "-z/sqrt(b**2 + z**2) + 2*asinh(z/b)",
    "areal_fixed_endpoint_first_coefficient": "4*asinh(sqrt(S**2 - 1)) - 2*sqrt(S**2 - 1)/S",
    "scope": "Both endpoints have areal radius R and fixed angular separation defined by flat impact b0, S=R/b0. The -2 sqrt(1-S^-2) term is coordinate/endpoint dependent; a different isotropic endpoint prescription has different finite terms. All numerical coefficients are fitted freely."
  },
  "full_ADM_field_equations": {
    "chi_dot": "N*pi_u/sqrt(gamma)+beta^i partial_i u",
    "pi_u_dot": "partial_i(N sqrt(gamma) gamma^ij partial_j u + beta^i pi_u) - N sqrt(gamma) [u(u^2-1)/(2 eta^2)+2u sum_s |psi_s|^2]",
    "psi_s_dot": "N p_s/sqrt(gamma)+beta^i D_i^s psi_s",
    "p_s_dot": "D_i^s[N sqrt(gamma) gamma^ij D_j^s psi_s + beta^i p_s] - N sqrt(gamma) u^2 psi_s",
    "a_i_dot": "N alpha gamma_ij Pi^j/sqrt(gamma) - beta^j F_ij",
    "Pi_i_dot": "partial_j[N sqrt(gamma) F^{ji}_spatial/alpha + beta^j Pi^i - beta^i Pi^j] - 2 N sqrt(gamma) sum_s s Im(psi_s^* gamma^ij D_j^s psi_s) + beta^i sum_s s Q_s_density",
    "Gauss": "partial_i Pi^i = sum_s s Q_s_density (+ rho_ext only in explicitly supplied static-source approximation)",
    "species_charge": "Q_s_density=-2 Im(psi_s^* p_s); dot Q_s = -2 partial_i Im(N sqrt(gamma) psi_s^* gamma^ij D_j psi_s) + partial_i(beta^i Q_s).",
    "flat_axisymmetric_reduction": "Replace volume dx dy dz by 2 pi rho d rho dz. Retain E_rho,E_z,B_phi with A_phi=0; all coefficients are derived from the same parent Hamiltonian."
  }
}
```

### retarded moving-source derivation

```json
{
  "base_commit": "9c444d7ab8e9e00d77bad2e566de4ddaafd8f70c",
  "physics_target_assertions": 0,
  "linearized_Einstein_operator": {
    "metric_perturbation": "Matrix([[H00, H01, H02, H03], [H01, H11, H12, H13], [H02, H12, H22, H23], [H03, H13, H23, H33]])",
    "Einstein_operator_over_phase": "Matrix([[-H11*k2**2/2 - H11*k3**2/2 + H12*k1*k2 + H13*k1*k3 - H22*k1**2/2 - H22*k3**2/2 + H23*k2*k3 - H33*k1**2/2 - H33*k2**2/2, -H01*k2**2/2 - H01*k3**2/2 + H02*k1*k2/2 + H03*k1*k3/2 + H12*k0*k2/2 + H13*k0*k3/2 - H22*k0*k1/2 - H33*k0*k1/2, H01*k1*k2/2 - H02*k1**2/2 - H02*k3**2/2 + H03*k2*k3/2 - H11*k0*k2/2 + H12*k0*k1/2 + H23*k0*k3/2 - H33*k0*k2/2, H01*k1*k3/2 + H02*k2*k3/2 - H03*k1**2/2 - H03*k2**2/2 - H11*k0*k3/2 + H13*k0*k1/2 - H22*k0*k3/2 + H23*k0*k2/2], [-H01*k2**2/2 - H01*k3**2/2 + H02*k1*k2/2 + H03*k1*k3/2 + H12*k0*k2/2 + H13*k0*k3/2 - H22*k0*k1/2 - H33*k0*k1/2, -H00*k2**2/2 - H00*k3**2/2 + H02*k0*k2 + H03*k0*k3 - H22*k0**2/2 + H22*k3**2/2 - H23*k2*k3 - H33*k0**2/2 + H33*k2**2/2, H00*k1*k2/2 - H01*k0*k2/2 - H02*k0*k1/2 + H12*k0**2/2 - H12*k3**2/2 + H13*k2*k3/2 + H23*k1*k3/2 - H33*k1*k2/2, H00*k1*k3/2 - H01*k0*k3/2 - H03*k0*k1/2 + H12*k2*k3/2 + H13*k0**2/2 - H13*k2**2/2 - H22*k1*k3/2 + H23*k1*k2/2], [H01*k1*k2/2 - H02*k1**2/2 - H02*k3**2/2 + H03*k2*k3/2 - H11*k0*k2/2 + H12*k0*k1/2 + H23*k0*k3/2 - H33*k0*k2/2, H00*k1*k2/2 - H01*k0*k2/2 - H02*k0*k1/2 + H12*k0**2/2 - H12*k3**2/2 + H13*k2*k3/2 + H23*k1*k3/2 - H33*k1*k2/2, -H00*k1**2/2 - H00*k3**2/2 + H01*k0*k1 + H03*k0*k3 - H11*k0**2/2 + H11*k3**2/2 - H13*k1*k3 - H33*k0**2/2 + H33*k1**2/2, H00*k2*k3/2 - H02*k0*k3/2 - H03*k0*k2/2 - H11*k2*k3/2 + H12*k1*k3/2 + H13*k1*k2/2 + H23*k0**2/2 - H23*k1**2/2], [H01*k1*k3/2 + H02*k2*k3/2 - H03*k1**2/2 - H03*k2**2/2 - H11*k0*k3/2 + H13*k0*k1/2 - H22*k0*k3/2 + H23*k0*k2/2, H00*k1*k3/2 - H01*k0*k3/2 - H03*k0*k1/2 + H12*k2*k3/2 + H13*k0**2/2 - H13*k2**2/2 - H22*k1*k3/2 + H23*k1*k2/2, H00*k2*k3/2 - H02*k0*k3/2 - H03*k0*k2/2 - H11*k2*k3/2 + H12*k1*k3/2 + H13*k1*k2/2 + H23*k0**2/2 - H23*k1**2/2, -H00*k1**2/2 - H00*k2**2/2 + H01*k0*k1 + H02*k0*k2 - H11*k0**2/2 + H11*k2**2/2 - H12*k1*k2 - H22*k0**2/2 + H22*k1**2/2]])",
    "Lorenz_divergence_over_phase": [
      "I*(H00*k0 - 2*H01*k1 - 2*H02*k2 - 2*H03*k3 + H11*k0 + H22*k0 + H33*k0)/2",
      "I*(-H00*k1 + 2*H01*k0 - H11*k1 - 2*H12*k2 - 2*H13*k3 + H22*k1 + H33*k1)/2",
      "I*(-H00*k2 + 2*H02*k0 + H11*k2 - 2*H12*k1 - H22*k2 - 2*H23*k3 + H33*k2)/2",
      "I*(-H00*k3 + 2*H03*k0 + H11*k3 - 2*H13*k1 + H22*k3 - 2*H23*k2 - H33*k3)/2"
    ],
    "direct_Christoffel_minus_trace_reversed_operator": "Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])",
    "Lorenz_reduction": "C_nu=0 gives G_mu_nu^linear=-1/2 Box hbar_mu_nu. The supplied equation G=kappa T gives Box hbar=-2 kappa T."
  },
  "process_hwm_bytes": 112758784,
  "retarded_kernel": {
    "outgoing_kernel": "f(-r + tau)/r",
    "Box_kernel_for_r_positive": "0",
    "spatial_Coulomb_flux": "-4*pi",
    "retarded_solution": "hbar_mu_nu(t,x)=-kappa/(2 pi) integral T_mu_nu(t-|x-xprime|,xprime)/|x-xprime| d3xprime, with retarded boundary conditions. Consequently h_0i=+kappa/(2 pi) integral T^{0i}(t-distance,xprime)/distance d3xprime.",
    "slow_motion_limit": "Replacing the retarded source by the instantaneous slowly varying one is a slow-motion approximation; the exact moving source is retarded. The stationary Poisson formula is not labeled exact at arbitrary velocity."
  },
  "boosted_defect_source": {
    "rest_tensor": "Matrix([[rho, 0, 0, 0], [0, n_x**2*(p_r - p_t) + p_t, n_x*n_y*(p_r - p_t), n_x*n_z*(p_r - p_t)], [0, n_x*n_y*(p_r - p_t), n_y**2*(p_r - p_t) + p_t, n_y*n_z*(p_r - p_t)], [0, n_x*n_z*(p_r - p_t), n_y*n_z*(p_r - p_t), n_z**2*(p_r - p_t) + p_t]])",
    "Lorentz_matrix": "Matrix([[1/sqrt(1 - v**2), v/sqrt(1 - v**2), 0, 0], [v/sqrt(1 - v**2), 1/sqrt(1 - v**2), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])",
    "T0i_lab": [
      "v*(n_x**2*(-p_r + p_t) - p_t - rho)/(v**2 - 1)",
      "n_x*n_y*v*(p_r - p_t)/sqrt(1 - v**2)",
      "n_x*n_z*v*(p_r - p_t)/sqrt(1 - v**2)"
    ],
    "T00_lab": "(-rho + v**2*(n_x**2*(-p_r + p_t) - p_t))/(v**2 - 1)",
    "Lorentz_metric_residual": "Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])",
    "evaluation": "rho, p_r, p_t are the complete scalar+wave+Maxwell parent stress functions from the saved defect. Arguments are evaluated at the Lorentz-transformed rest coordinates; the exterior electromagnetic stress remains part of the source.",
    "far_slow_motion_shift": "At leading multipole and slow motion h_0i=kappa P_i/(2 pi r). The integrated P_i includes all sectors; the exact retarded distribution above retains finite-size and higher-velocity information.",
    "scope": "The live uniform-curl shift experiment tests response to a supplied static external metric, not self-consistent radiation or frame dragging by an evolved spinning source."
  }
}
```

The manifest lists all exact workload commands and input/source hashes. The main scripts are `path_b_b3_cartesian.py`, `path_b_b3_cartesian_run.py`, `path_b_b3_axisym.py`, `path_b_b3_gravity.py`, `path_b_b3_gravity_checks.py`, `path_b_b3_geodesics.py`, `path_b_b3_geodesic_checks.py`, `path_b_b3_field_forces.py`, `path_b_b3_analysis.py`, and the symbolic/report/archive tools. Initial/final full fields have lossless chunked numeric archives and an independent reconstruction helper. The final figure receives a separate visual-inspection record before packaging.

## 10. Scientific assessment and unresolved sensitivity

The l=1 and l=2 deformations retain one connected scalar core at each of three sampled density thresholds through tau=12 on both main meshes. The l=2 traces reverse sign rather than displaying fission; the high-EM late/early quadrupole envelope is 1.0398971940905712 at h=0.4. This finite interval supports persistence of these preparations, not an asymptotic stability or modal-spectrum claim.

Two-body scalar overlap is measurable. At h=0.2, Rrho=36, d=16 the equal-sign charge-centroid Coulomb ratio is 0.8440531526725898; changing relative phase to pi/2 gives 0.9720176453179896. At d=28 the equal-sign and opposite-sign total-energy-partition ratios are 0.9999922973276202 and 1.0028295691246398, while charge-centroid ratios are 0.9842823026946657 and 0.9848677903304524. The neutral charge-centroid acceleration decreases from -7.783194785647862e-05 at d=16 to -1.4439316584836128e-08 at d=28. Short-distance residual attraction therefore cannot be promoted to a long-range gravitational result.

For charged 3D pairs at h=0.4, d=20, v=0.2, the tau=0..10 charge-centroid acceleration shifts are -1.8035656473904004e-05 (parallel) and +1.0098872118202739e-05 (antiparallel). The separate initial right-body J cross B forces are -0.0035090684683537514 and +0.0035944054848989844. Sign reversal is directly resolved. An acceleration shift is not a pure magnetic-force measurement: electric/inertial changes, changing longitudinal separation in the antiparallel case, scalar overlap and release transients remain. The unequal shifts do not establish a universal point-particle coefficient; v and box/grid tables quantify the remaining sensitivity.

At v=0.1 and Bg=0.001 the odd-in-B total-CoE ratios are 0.9681935512544808 and 0.986036971999455 for neutral h=0.6 and 0.4, and 0.9683003281152203 and 0.983587150600602 for charged. Refinement moves both toward the point-geodesic comparison, but two resolutions do not establish an order or eliminate the residual composition/domain error. Stationary and zero-field controls and field reversal remain part of this inference.

Frozen-source superposition is approximate at finite kappa=0.03. At h=0.2 and d=20 the relative charge-centroid residual is -0.023424681907114497 for like charge and +0.02350208845451957 for opposite charge; at d=28 it is -0.01578935031307743 and +0.01580871195625312. Preparation charges change in the prescribed metric; these are not fixed-charge equilibrium test states. No exact superposition or live Einstein two-body result is claimed.

TT tensor-power and metric-derivative-power forms agree closely, and the response is predominantly quadrupolar. For h=0.4, amplitude=0.0002, omega=0.4, raw energy/work residual divided by work amplitude is 10.056306603318882 (neutral) and 8.319883393882558 (charged); explicit matched-flat subtraction gives 0.0006828397722137939 and 0.0007637637250285553 on the common interval only. Thus the raw live energy trajectory alone does not resolve the weak work at that resolution. The report preserves raw errors, time-step controls and subtraction assumptions. Coarse h=0.6 references fail the diagnostic's literal-dt equality because 0.05 and 0.049999999999999996 serialize differently; their subtraction is left unavailable, not silently replaced. The static-tide results remain finite-window oscillating responses, not equilibrium Love numbers.

Free exterior metric, deflection, Shapiro and orbital coefficients have fit-range/order and quadrature sensitivity. The successful primary sequences reach kappa=0.10 (neutral/charged) and 0.08 (high-EM), with no claim that the following numerical failure identifies a physical turning point. Five supplemental non-finite orbit samples are disclosed above. The finite primary neutral/charged orbit data and p/Rwall>=30 fits are unaffected by that exclusion.
