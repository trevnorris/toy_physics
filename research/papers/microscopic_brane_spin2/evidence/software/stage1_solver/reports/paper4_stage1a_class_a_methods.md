# Paper 4 Stage 1A — methods, qualifications and provenance

## Scope and units

Only the fixed A1 and A2 parent actions are used. No new field, constraint, support term, constitutive repair, or clock rescaling was inserted. Substrate time governs all dynamics. Euclidean frequency in the vacuum integral is an analytic continuation of substrate time, not operational clock time.

The original `paper4_stage1a_dimensions.py`, JSON and guard record remain byte-identical. Its independent-angle conflict was resolved by the user's dimensionless-radian convention. The new registry uses the supplied four-base dimensions, including the different scalar normalizations in A1 and A2. Twenty energy-density term residuals, the electromagnetic speed relation, and the loop-strength dimension are emitted explicitly. No preflight was replayed.

## A1 variation, modes and geometry

`paper4_stage1a_a1.py` constructs `g=eta-p p^T`, its determinant, and a rank-one inverse ansatz solved against that actual matrix. It emits the inverse residual, tension Hessian, and supplied curvature-squared Fourier contraction. For a tilt along `z`, define `d0=1+s²` and `q=omega²/c_b²-k_x²-k_y²-k_z²/d0`. The embedding operator is `(sigma_b q+kappa_K q²)/sqrt(d0)`. At positive curvature coefficient, its pole slopes in `omega²` are `+sigma_b/(c_b² sqrt(d0))` and its negative; the second root is `omega²=c_b²(k_perp²+k_parallel²/d0-sigma_b/kappa_K)`. Thus it has negative residue and negative squared frequency at sufficiently small momentum. At zero curvature coefficient only the healthy branch remains.

These are scalar embedding modes, not tensor polarizations. General rotations about an arbitrary wavevector are broken by a tilt; the scalar designation refers to the field representation and residual symmetry, not a fictitious isotropic tilted background. Including matter gives one scalar mode and two Maxwell modes in addition to one or two embedding modes. The reduced constant-metric matter Hessians give `q=mu_psi²` for the scalar and `q=0` for Maxwell. The four-component Maxwell Hessian has the gauge null vector and temporal-gauge determinant proportional to `omega² q²`; the zero-frequency factor is not a third photon.

With positive-energy stress convention `delta S_m=-1/2 integral sqrt(-g/c_b²) T^{mu nu} delta g_mu_nu`, the flat embedding coupling is `+T^{mu nu} w_mu w_nu/2`. Its explicit scalar and Maxwell polynomial is differentiated from the parent. It has no linear source. On a constant tilt, `delta g_mu_nu=-(s_mu partial_nu delta w+s_nu partial_mu delta w)`; for conserved stress its linear coupling is a boundary term. An off-shell prescribed stress may supply a divergence instead, which is not a universal gravitational source.

The script computes Christoffels and Riemann directly from the stationary spherical metric:

\[
g_{tt}=c_b^2-\alpha_t^2,\quad g_{tr}=-\alpha_t f',\quad
g_{rr}=-1-f'^2,\quad g_{\vartheta\vartheta}=-r^2.
\]

For `D=1-alpha_t²/c_b²+f'²`, with `R^a_bcd=partial_c Gamma^a_bd-partial_d Gamma^a_bc+...`, its independent nonzero components are

\[
R_{r\vartheta r\vartheta}=-r f'f''/D,\quad
R_{r\varphi r\varphi}=\sin^2\vartheta R_{r\vartheta r\vartheta},\quad
R_{\vartheta\varphi\vartheta\varphi}=-r^2 f'^2\sin^2\vartheta/D.
\]

The listed time components vanish. Restrict stationary interpretation to `alpha_t²<c_b²` and a nondegenerate induced metric. Removing the cross term by a time-coordinate change leaves a constant stationary lapse. The original Cartesian spatial perturbation is rank one rather than isotropic; changing spatial coordinates does not fix the lapse obstruction.

The variation companion differentiates the exact A1 vacuum parent into `P_mu=dL/dw_mu` and symmetric `Q_munu=dL/dw_munu`, with half weights for off-diagonal entries. The general equation is `-partial_mu P_mu+partial_mu partial_nu Q_munu=0`. Both currents evaluated at flat zero jets vanish. Vacuum `w=0` is therefore stationary at arbitrary positive constant tension, with no imposed boundary forcing.

## A2 mechanical spectrum and equilibrium

The A2 script differentiates the actual Euler–Almansi energy and Cosserat parent terms. The variation companion separately expands the full `rho_el J |F^-1 u_t|²/2` kinetic term and uses SymPy's Euler operator, including higher spatial derivatives. Its mass Hessian is `diag(rho_el,rho_el,rho_el,I_rot,I_rot,I_rot)`, and its Fourier-transformed Euler equations supply the coupled operator.

For `k` along `z`, write `A=mu_el k²+mu_el ell_lat²k⁴+kappa_c k²/4` and `B=kappa_c+K_rot k²`. Each transverse pair has

\[
\omega_\pm^2=\frac12\left[\frac{A}{\rho_{el}}+\frac{B}{I_{rot}}
\pm\sqrt{\left(\frac{A}{\rho_{el}}-\frac{B}{I_{rot}}\right)^2+
\frac{\kappa_c^2k^2}{\rho_{el}I_{rot}}}\right].
\]

The longitudinal roots are `[(lambda_el+2mu_el)k²+mu_el ell_lat²k⁴]/rho_el` and `(kappa_c+K_div,theta k²)/I_rot`. The transverse acoustic branch has coefficients `mu_el/rho_el` at `k²` and `(K_rot-I_rot mu_el/rho_el+4mu_el ell_lat²)/(4rho_el)` at `k⁴`. The optical branch starts at `kappa_c/I_rot`, with `k²` coefficient `K_rot/I_rot+kappa_c/(4rho_el)`. A negative truncated acoustic `k⁴` coefficient does not imply instability of the exact stiffness matrix.

Under the supplied positive parameters the kinetic matrix is positive and the exact potential is a sum of nonnegative terms. Transverse modes have helicities `+1,-1`; longitudinal modes have zero helicity. The direct generic-gradient control uses `(1,2,4)/sqrt(21)` and agrees with the axis spectrum to `3.552713678800501e-15`. No helicity-2 mode appears. Zero fields and `F=I` make all first variations zero, including the density-weighted kinetic term, for arbitrary constant positive `rho_el`.

## A2 prescribed packets and elastic interaction

These Gaussian fields are prescribed source preparations, not solutions for autonomous stable particles. Their interaction is the on-shell quadratic elastic functional at fixed preparation, not the total energy of unspecified apparatus maintaining an oscillating packet. The generated scalar stress is

\[
S_{ij}^\psi=-\frac{\rho_\psi}{2}\delta_{ij}
(\dot\psi^2-c_{\psi,0}^2|\nabla\psi|^2-\omega_\psi^2\psi^2)
-\rho_\psi c_{\psi,0}^2\partial_i\psi\partial_j\psi.
\]

Variation also yields `P_i=rho_psi psi_t partial_i psi` and source term `-partial_t P_i-partial_j S_ij`. The variation companion averages **after** varying: the time-source average is exactly zero for the specified stationary oscillating packet.

Set `I_psi=integral <psi²> d³x`, equal to `pi^(3/2) a_p³ psi_amp²/2` for an oscillating packet and twice that for the separate static packet. Its integrated stress is `P_ij=P delta_ij`, with

\[
P=\frac{\rho_\psi I_\psi}{2}
\left(\omega_\psi^2-\omega_p^2+\frac{c_{\psi,0}^2}{2a_p^2}\right).
\]

Set `omega_p=0` only in the separate static preparation. Source sign depends on frequency/gradient partition, not just positive energy. Far beyond the packet and elastic dispersion/rotation lengths,

\[
u_i=\frac{P n_i}{4\pi(\lambda_{el}+2\mu_{el})r^2},\qquad
e_{ij}=\frac{P(\delta_{ij}-3n_i n_j)}{4\pi(\lambda_{el}+2\mu_{el})r^3}.
\]

The inverse longitudinal/transverse elastic operator gives the Kelvin tensor. The on-shell potential is `-f G f/2`, with `f_i=-partial_j S_ij`; its cross term is `U12=P1_ij P2_bc partial_j partial_c G_ib(R)`. Isotropic point-source interaction vanishes outside support because the exterior strain trace vanishes. Displacement itself does not vanish.

For the actual Gaussian scalar sources, `f_i(q)=-i q_i(P+Bq²)exp(-a_p²q²/4)`, where `B=rho_psi I_psi c_psi,0²/8`. At zero lattice length,

\[
U_{12}(R)=-\frac{(P-B\nabla_R^2)^2}{\lambda_{el}+2\mu_{el}}
\frac{e^{-R^2/(2a_p^2)}}{(2\pi)^{3/2}a_p^3}.
\]

At nonzero lattice length the Fourier denominator becomes `lambda_el+2mu_el+mu_el ell_lat²q²`. The additional screened length is `ell_lat sqrt(mu_el/(lambda_el+2mu_el))`; no unscreened scalar pair potential is restored. Direct matter-field overlap is separate from this elastic-mediated term.

For the specified curl packet, integration gives `integral D_iD_j = pi^(3/2) W_amp² a_p diag(1/4,1/4,2)`, and differentiation gives `S_ij^W=-[(1+p1)D²delta_ij+(p2-2)D_iD_j]/(2eps_EM,0)`. Its displacement and strain are the same Green-tensor derivatives with anisotropic integrated stress. For two parallel packets at zero photoelastic parameters, normalize stresses to `P_perp=-1,P_parallel=3/4` and take `lambda_el=2,mu_el=1`. The angular result is

\[
UR^3=\frac{7(315\cos^4\vartheta-258\cos^2\vartheta+23)}{512\pi}.
\]

It equals `0.1000935384288873` in the equatorial direction, `-0.11858908357335561` at `cos(vartheta)=1/sqrt(2)`, and `0.34815143801352105` on-axis. Restore the square of `pi^(3/2) W_amp² a_p/eps_EM,0` for physical units. The leading energy is `R^-3`, its force `R^-4`, with direction-dependent sign.

## Principal metrics and clocks

For `C=F^-1 F^-T`, the scalar principal tensor normalized by `rho_psi J` is

\[
g_{\psi,eff}^{\mu\nu}\sim
\begin{pmatrix}1&v^T\\v&vv^T-c_{\psi,0}^2C\end{pmatrix}.
\]

This specifies a characteristic metric, not an independently derived clock law. Locally `(omega-v dot k)²=c_psi,0² k^T C k+omega_psi²`. Gradients of steady flow enter lower-order transport as well; irrotational flow was not identified with gravity.

For `p1=p2=0`, both nonzero curl eigenvalues share this cone with `c_gamma,0` replacing `c_psi,0`. The cones coincide only if the input speeds coincide. The curl kinetic matrix has rank three but its spatial stiffness has a longitudinal zero direction: no new Gauss constraint was imposed to remove that coordinate.

For propagation along `z`, the first-order transverse squared-speed correction divided by `c_gamma,0²` is

\[
\begin{pmatrix}2e_{zz}+p_1\operatorname{tr}e+p_2e_{yy}&-p_2e_{xy}\\
-p_2e_{xy}&2e_{zz}+p_1\operatorname{tr}e+p_2e_{xx}\end{pmatrix}.
\]

Nonzero `p2` and anisotropic transverse strain generally produce two cones, not one metric. `p1` alone shifts their common cone. For isotropic strain `epsilon_0 delta_ij`, `delta c_psi/c_psi,0=epsilon_0`, `delta c_gamma/c_gamma,0=[1+(3p1+p2)/2]epsilon_0`, and the resting scalar frequency shift is zero. The latter follows because `J` multiplies the time and mass terms equally.

## Vacuum loops and numerical controls

The loop script differentiates the exact parent `F,J,F^-1,e,v` and Lie derivative using plane-wave displacement jets, once and twice in displacement amplitude and in both matter amplitudes. Tadpole legs have opposite momenta. The reduction additionally emits the arbitrary-jet Lorentzian cubic/quartic polynomials and all geometric coefficient matrices. No guessed vertex or assigned speed shift is used.

Wick continuation includes every `u_t` term. The phonon denominator is `rho_el(nu²+Omega_a²)` with the supplied dispersions at `kappa_c=0`. Normalized diagrams cancel scalar/curl field normalization factors; the unit-box parent uses `rho_psi=mu_EM,0=1`, `1/eps_EM,0=c_gamma,0²`, and retains scalar `omega_psi²`. Contributions are `Sigma_tad=(hbar/2)Gamma_uuFF G_u` and `Sigma_exchange=-hbar V G_u G_F V*`. Odd-derivative vertices are imaginary; the sign is retained.

The full internal curl propagator is

\[
G^W_{ij}=\frac{\delta_{ij}}{\nu^2+c_{\gamma,0}^2q^2}
+\frac{c_{\gamma,0}^2q_iq_j}{\nu^2(\nu^2+c_{\gamma,0}^2q^2)}.
\]

The longitudinal part is not projected out. Vertex contractions cancel its apparent zero-frequency pole in the reported transverse two-point coefficients. This does not establish a general normalizable longitudinal vacuum or remove the classical zero-stiffness sector.

Exchange and tadpole terms are combined before differentiating the external `omega²,k²` coefficients at zero Euclidean momentum. Angular integration is exact. Emitted kernels include that angular integral and the phonon denominator; the remaining measure is `hbar q² dq dnu/(8pi³ rho_el)`, with `q<=Lambda` and the full frequency axis. Every combined large-frequency limit is computed as zero; no temporal cutoff is added.

For `Sigma/Z=a_omega omega_E²+a_k k²+...`, the recorded shift is `a_k/c0²-a_omega`. When scalar `omega_psi` is nonzero, this is a derivative expansion about zero Euclidean frequency, **not** the massive on-shell pole speed. Mass shifts, thresholds and pole dispersion are not inferred from that entry.

All table entries are per `g_loop=hbar Lambda^4/(rho_el c_T)`, which is dimensionless. Perturbative interpretation requires small resulting corrections. Here `c_T=Lambda=1`, `m=omega_psi/(c_T Lambda)`, `l=ell_lat Lambda`.

| `c_L,c_psi,c_gamma,m,l,p1,p2` in these units | scalar shift | curl shift | scalar minus curl |
|---|---:|---:|---:|
| `2,1.2,1.2,0,0,0,0` | `0` | `0` | `0` |
| `2,1.2,1.2,0,1,0,0` | `0` | `0` | `0` |
| `1.8,.7,1.2,.4,1,0,0` | `0.0024886767955638214` | `0` | `0.0024886767955638214` |
| `2,1.2,1.2,0,1,.2,.1` | `0` | `-0.0019811184086444733` | `0.0019811184086444733` |
| `2.4,2,.8,0,.5,-.1,.2` | `0` | `0.001347344601730572` | `-0.001347344601730572` |

The massless zero-photoelastic cancellation is symbolic in the kernels, not a target assertion. It does not equalize unequal input speeds. Generic photoelastic parameters permit either sign. These are cutoff-dependent parent-action results, not independently measured microscopic coefficients.

Quadrature uses `(40,96)` and `(80,192)` radial/frequency orders and a tangent map to the full frequency axis. The largest shift change is `2.6064884191961957e-11`. Independent NumPy determinant/inverse evaluation of the nonlinear parent uses finite differences `0.001` and `0.0005` for all phonon polarizations. The largest refined absolute vertex error is `1.435396579374526e-8`. Raw values and refinement behavior are retained without physics-target assertions.

## Guarded evidence and figure completion

All runs use explicit input/output flags, verified 2 GiB caps, zero swap and unlimited runtime. The manifest preserves the original preflight record and appends literal outputs, source/config hashes, measurements, resource verification and failed-attempt evidence. No completed scientific job was replayed.

`a1`, `a2`, `loops`, `checks`, and `variations` succeeded. The first reduction failed from a `3x3` accumulator for a `3x1` vector. Its source was preserved before the one-line correction to `zeros(3,1)`. The second attempt emitted raw results, then failed during plotting because the expression `2*e_z` was converted to a float without first extracting its linear-strain coefficient. No second repair was applied.

That second failure triggered the repository's stop rule. The second reducer payload remains recorded with its nonzero exit, and its script and saved JSON have not been repaired or replayed. The already-running variation job finished unchanged.

The user subsequently authorized only a standalone saved-data plot. `paper4_stage1a_plot.py` reads `paper4_stage1a_a1.json`, `paper4_stage1a_a2.json`, `paper4_stage1a_loops.json` and `paper4_stage1a_summary.json`; it does not run their derivation scripts. It extracts `.coeff(e_z, 1)` from the saved scalar squared-speed expression `2*e_z`, obtaining `2`, and divides by two before conversion to the fractional-speed coefficient `1.0`. The saved optical coefficient evaluates to `1.35` at the declared plot parameters `p1=.2,p2=.1`. All plotted arrays, input hashes and coefficient transformations are emitted in `paper4_stage1a_plot.json` before numerical render checks.

The six-panel [summary figure](figures/paper4_stage1a_class_a.png) shows the saved A1 branches, the four distinct A2 branches with their six-mode multiplicity, angular curl-packet interaction, linear strain response, vacuum-loop coefficients and scope/validation annotations. Panels A–C evaluate saved expressions at the same declared illustrative parameters as the incomplete reducer; panel E uses saved numerical values directly. The massive loop case is explicitly labeled as a zero-frequency derivative expansion, not an on-shell massive speed. Visual inspection confirmed readable labels, legends, units and annotations with no clipping.

The exact rendering command was:

```bash
python3 scripts/s11c_guarded_run.py --pool paper4-stage1a-plot --memory-gib 2 \
  --log-directory _scratch/s11c/paper4_stage1a_plot -- \
  python3 software/stage1_solver/tools/paper4_stage1a_plot.py \
  --input software/stage1_solver/tools/paper4_stage1a_plot_config.json \
  --output software/stage1_solver/reports/figures/paper4_stage1a_class_a.png
```

The render succeeded with verified 2 GiB memory, zero swap and unlimited runtime. A read-only manifest refresh preserves the scientific-run array, including both failed reducer attempts, and appends a separate presentation record with literal stdout, guard verification and artifact hashes. Previously pinned artifacts other than these two authorized report edits are checked for byte preservation. The former missing-figure stop is closed; orchestrator audit and independent review remain pending. No formal review, commit, status/map change or forbidden-file modification was made.
