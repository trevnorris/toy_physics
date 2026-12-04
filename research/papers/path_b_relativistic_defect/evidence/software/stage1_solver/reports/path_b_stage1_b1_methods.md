# Path B Stage B1 — methods and scope

Status: author calculations, uncommitted, awaiting orchestrator audit and fresh independent non-author review. No review verdict is claimed.

Base: `0f407f40715c06468f418d944536dc059475e47a`, the unsigned preregistration lock authorized by the user. The preregistration was staged and committed without reading its contents. Governing physics is exclusively the literal flat-space action in the user's Stage B1 instruction. No Paper 1–4 result is used as an assumed numerical answer. The action, its prescribed parameters, neutral/charged preparations, and boundary regularity are supplied assumptions.

## Deliverable and exclusions

Derive the dimensions, variational equations, conserved numbers, stress and stationary identities; compute neutral, charged, and intermediate radial solutions; independently check the radial solver; calculate the constrained spherical linear spectrum; compare it with nonlinear spherical evolution. All Stage B1 results remain uncommitted. This is a flat-space, classical, spherical calculation. It supplies no induced gravitational coupling, two-body acceleration, nonspherical stability theorem, quantum charge quantization, or photon-sector result. Locked Papers 1–4, completed Stages 1A–1E, paused R4 step 10, held-out 2PN, and blind R3 are excluded.

## Dimensions and charge normalization

Use the ordered exponent vector `(M,L,T,Q)`. The density target is `(1,-1,-2,0)`, energy target `(1,2,-2,0)`, action target `(1,2,-1,0)`, particle-number target `(0,0,0,0)`, and electric-charge target `(0,0,0,1)`. The executable dimensional registry computes each residual separately. Its deliberately invalid controls omit, respectively, `c` from the particle-number normalization, `mu_0` from the Maxwell term, `m_Phi^2` from the denominator of `alpha_em`, and `c^-1` from a time derivative. These controls are not governing alternatives.

There are two distinct dimensionless charge conventions. Define

\[
 J_s^\mu=i[\Phi_s^*D_s^\mu\Phi_s-\Phi_s(D_s^\mu\Phi_s)^*],\quad
 Q_s={1\over\hbar c}\int J_s^0\,d^3x,\quad Q_{\rm em}=q_e(Q_+-Q_-).
\]

The unnormalized Noether generator has units of action, not particle number. For numerical coordinates `rho=m_Phi r`, `tau=m_Phi c t`, define

\[
 E_0={\chi_0^2\over m_\Phi},\qquad
 \beta={\chi_0^2\over\hbar c m_\Phi^2},\qquad
 E=E_0\widehat E,\quad Q_s=\beta\widehat Q_s,\quad
 \widehat Q_s=2\int (w_s-sa) f_s^2\,d^3\rho.
\]

`s=+1,-1`. Both `beta` and `Qhat` are dimensionless, but they cannot be identified without an additional normalization assumption. No value of `beta`, `chi_0`, or `m_Phi` is chosen. The requested numerical Coulomb-tail expression uses `Qhat_net`; the physical first law uses `Q_s`. Indeed `E_0=beta*hbar*m_Phi*c`, so these descriptions are consistent. Physical `E/Q_s = hbar*m_Phi*c*(Ehat/Qhat)`. `alpha_em=0.010` here is the material coupling defined in the directive, not an identification with the vacuum fine-structure constant. `G_ind=0` throughout; the gravitational parameter is checked dimensionally only.

## Exact parent variation and local conservation

Write `g=q_e/hbar`, `H=m_Phi^2 chi^2/chi_0^2`, and `S=|Phi_+|^2+|Phi_-|^2`. The field equations are

\[
 \Box\chi+{\mu_\chi^2\over2\chi_0^2}\chi(\chi^2-\chi_0^2)
       +{2m_\Phi^2\chi\over\chi_0^2}S=0,
 \qquad D_{s\mu}D_s^\mu\Phi_s+H\Phi_s=0,
\]
\[
 \partial_\mu F^{\mu\nu}=\mu_0g(J_+^\nu-J_-^\nu),\qquad
 \partial_\mu J_s^\mu=0.
\]

All derivatives here are with respect to `x^0=ct,x^i`. They translate back to substrate time using `partial_0=c^-1 partial_t`. The symmetric metric/Belinfante tensor is

\[
 T_{\mu\nu}=\partial_\mu\chi\partial_\nu\chi+
 \sum_s\{(D_{s\mu}\Phi_s)^*D_{s\nu}\Phi_s+(D_{s\nu}\Phi_s)^*D_{s\mu}\Phi_s\}
 -{1\over\mu_0}F_{\mu\lambda}F_\nu{}^\lambda-\eta_{\mu\nu}{\cal L}_{\rm total}.
\]

The symbolic script constructs the literal Lagrangian in independent real fields `chi,Rp,Ip,Rm,Im,A0,...,A3`, independent first jets and commuting second jets. It differentiates the action before reducing the ansatz. It independently differentiates with respect to all ten inverse-metric components, including the off-diagonal factors and the determinant contribution `-g_munu L`. Let `E_a=partial_mu(dL/d(partial_mu q_a))-dL/dq_a`. The computed off-shell identities are

\[
 \partial_\mu J_s^\mu=I_sE_{R_s}-R_sE_{I_s},
\]
\[
 \partial^\mu T_{\mu\nu}=E_\chi\partial_\nu\chi+
 \sum_s(E_{R_s}\Re D_{s\nu}\Phi_s+E_{I_s}\Im D_{s\nu}\Phi_s)
 +\sum_\lambda F_{\nu\lambda}E_{A_\lambda}.
\]

Thus conservation holds on shell; it is not inferred from a single integrated energy cancellation. The raw polynomial residuals, metric-variation residuals, dimensions, and invalid controls are in the foundations data. No desired physical result is asserted by the scripts.

## Radial equations, boundary conditions, energy and stress

Below, `r` denotes the dimensionless numerical radius and `Delta_r=d_r^2+2d_r/r`. The reduced action is

\[
 \widehat L=4\pi\int_0^\infty r^2\left[
 \sum_s v_s^2f_s^2-\tfrac12u'^2-\sum_s f_s'^2
 -{(u^2-1)^2\over8\eta_w^2}-u^2\sum_s f_s^2+{a'^2\over2\alpha}\right]dr,
 \qquad v_s=w_s-sa.
\]

Direct variation, with the spherical measure retained, gives

\[
 \Delta_ru={u(u^2-1)\over2\eta_w^2}+2u(f_+^2+f_-^2),\quad
 \Delta_rf_s=(u^2-v_s^2)f_s,\quad
 \Delta_ra=-2\alpha(v_+f_+^2-v_-f_-^2).
\]

Regularity requires all radial derivatives to vanish at the origin; the infinity conditions are `u->1`, `f_s->0`, and `a->0`. The latter fixes the time-dependent gauge freedom and makes the frequencies comparable. `solve_bvp` treats the origin with its exact singular-matrix term `S=diag(0,-2,0,-2,0,-2,0,-2)/r`.

At the numerical outer radius `R`, the electrostatic condition is **exactly** `R a'(R)+a(R)=0`. The scalar truncation uses asymptotic Robin conditions

\[
 u'+(\eta_w^{-1}+R^{-1})(u-1)=0,\qquad
 f_s'+\left[k_s+{1+s w_s C/k_s\over R}\right]f_s=0,
 \quad k_s=\sqrt{1-w_s^2},\ C=Ra(R).
\]

The matter conditions are leading exterior asymptotics, not exact nonlinear exterior solutions. The Coulomb condition and analytic tail are exact for the truncated source. Exterior matter is exponentially small but not mathematically compact. Boundary amplitudes and multiple boxes measure this approximation. A missing `u=1/2` crossing is recorded as `null`, not as a fabricated wall radius. No physical wall is introduced.

With the common volume measure, define

\[
 I_{\rm grad}=\int[\tfrac12u'^2+\sum f_s'^2],\quad
 I_{\rm pot}=\int[{(u^2-1)^2\over8\eta_w^2}+u^2\sum f_s^2],\quad
 I_{\rm kin}=\int\sum v_s^2f_s^2,
\]
\[
 I_E^{\rm box}=4\pi\int_0^R {r^2a'^2\over2\alpha}dr,\quad
 I_E^{\rm tail}={\alpha(\widehat Q_+-\widehat Q_-)^2\over8\pi R},\quad
 \widehat E=I_{\rm grad}+I_{\rm pot}+I_{\rm kin}+I_E^{\rm box}+I_E^{\rm tail}.
\]

Both electric-energy terms are retained and reported separately. `R_rms` is weighted by the total positive particle-number density `2 sum(v_s f_s^2)`, not by net electric charge. Neutral `f` means `sqrt(f_+^2+f_-^2)`, so its reported central total amplitude is `sqrt(2) f_+(0)`.

Spatial rescaling of the **stationary action**, at fixed frequencies, gives

\[
 \widehat L(\lambda)=\lambda^{-3}(I_{\rm kin}-I_{\rm pot})+
 \lambda^{-1}(I_E-I_{\rm grad}),\qquad
 -I_{\rm grad}+I_E-3I_{\rm pot}+3I_{\rm kin}=0.
\]

This is not an unconstrained minimization of energy at fixed frequency. It is exactly the total integrated spatial trace. In an orthonormal radial frame,

\[
 T_{rr}=\tfrac12u'^2+\sum f_s'^2-V+\sum v_s^2f_s^2-{a'^2\over2\alpha},
 \quad T_{\theta\theta}=T_{\phi\phi}=-\tfrac12u'^2-\sum f_s'^2-V+\sum v_s^2f_s^2+{a'^2\over2\alpha}.
\]

Local closure is `T_rr'+2(T_rr-T_tangent)/r=0`. In a finite box, `integral trace = 4 pi R^3 T_rr(R)`. The exterior Coulomb field contributes `+I_E_tail` to the integrated trace and `-I_E_tail` to the finite-box surface term. These are computed using separate quadrature, field derivative, and charge/flux quantities. A second check differentiates a Hermite reconstruction of the numerical stress directly; it does not substitute the equations of motion or telescope a finite-volume sum.

Multiplying Gauss's law by `a`, integrating by parts, and retaining the surface term gives

\[
 \int a\widehat\rho=2(I_E^{\rm box}+I_E^{\rm tail}),\quad
 \sum_s w_s\widehat Q_s=2I_{\rm kin}+2I_E^{\rm full},\quad
 \widehat E-\sum_s w_s\widehat Q_s+\widehat L=0.
\]

On a smooth stationary family, `dLhat=sum Qhat_s dw_s`, hence `dEhat=sum w_s dQhat_s`, or physically `dE=sum hbar omega_s dQ_s`. Local central differences at `dw=1e-4`, with `5e-5` checks at the representatives, test this relation. A branch derivative at a turn is ill-conditioned and is reported with its actual denominator. The coupling scan changes the material parameter, so the fixed-material first law is not applied to that scan without an additional coupling-work term.

## Stationary family construction and independent solver

Primary `(eta_w,alpha)=(1,0.010)` and secondary `(2,0.010)` parameters remain fixed within each frequency family. Neutral fields are initialized equally, but the full four-field collocation problem is solved. Fully charged preparations set the unoccupied field to zero, as allowed by the exact field equations. Intermediate states fix `w_+=0.75` and central amplitude ratios `f_-(0)/f_+(0)=0.85,0.60,0.35`; `w_-` is an eigenparameter of the BVP, not an imposed charge. This supplies actual distinct two-frequency states. The conjugate branch is solved again after swapping the occupied species and reversing `a`.

Collocation tolerance is `2e-9`, with adaptive nodes up to 50,000 and double-precision arithmetic. “High precision” here means a documented residual and convergence study, **not arbitrary-precision arithmetic**. Integral evaluation uses separate dense Simpson grids, rather than the adaptive collocation node weights.

The charged branch is first continued in central amplitude, solving for frequency. When this parameter becomes unsuitable near the next bend, a profile-frequency pseudo-arclength condition is used. Its tangent is the normalized secant in `integral (du^2+df_+^2+da^2) dr + dw^2`; a ninth first-order accumulator implements the integral constraint. `w=expit(p)` keeps nonlinear trial frequencies inside `(0,1)` without changing the action. The return branch is followed to `w>0.985`, not claimed to terminate there. A separate fixed-frequency scan solves for `alpha`; local bounded scalar optimization refines the observed maximum. These are local turns of the connected nodeless family, not proofs that no other solution branches exist.

The independent solver uses second-order nodal finite differences and sparse damped Newton, with no collocation residuals or Jacobian reused. At `r_j=j h`, scalar Laplacians are `r^-1 D2 r`; the electrostatic operator imposes the exact discrete Coulomb continuation. Vacuum scalar truncation is at the numerical outer boundary and is tested by varying it. The independent discrete background is solved anew before constructing the spectrum, so phase modes are not polluted by a collocation-to-grid equation residual. Maximum profile differences and individual energy/charge integrals are reported before numerical validity checks. Refinement is by doubling `N`; box checks use `R=35,50,70` for representative localized states.

An initial callback-signature error failed before the BVP was attempted. Its exact source is preserved. Fixed-central-amplitude continuation trial failures and the overextended coupling scan's last failed trial are also preserved, excluded from the admissible dataset, and not called existence boundaries. Two frequency-difference probes landed below the subsequently refined frequency minima: the attempted primary frequency was 0.6361495718780252 and the secondary frequency was 0.48751038992111007. Their failed trial outputs were retained; regular central-amplitude tangents evaluate the first law on those near-fold states. Completed jobs were not replayed. One pooled spectrum admission was refused before execution because the reserved memory budget was full; it was explicitly launched after capacity was available. There were no automatic job retries or unguarded numerical fallbacks.

## Exact spherical linearization and Gauss constraint

Write `u->u+h`, `Phi_s=e^(-i w_s tau)(f_s+R_s+i I_s)`, `a->a+b`, and `H_s=-Delta_r+u^2-v_s^2`. In spherical radial/Coulomb gauge `A_r=0`, the exact linear system is

\[
 \ddot h+[-\Delta_r+(3u^2-1)/(2\eta_w^2)+2\sum f_s^2]h+4u\sum f_sR_s=0,
\]
\[
 \ddot R_s+2v_s\dot I_s+H_sR_s+2uf_sh+2s v_sf_sb=0,
 \qquad
 \ddot I_s-2v_s\dot R_s+H_sI_s+s f_s\dot b=0,
\]
\[
 [-\Delta_r+2\alpha\sum f_s^2]b
 =2\alpha\sum_s s(2v_sf_sR_s-f_s\dot I_s).
\]

In particular, neither `b` nor `dot b` is dropped. Spherical Maxwell theory has no radiative transverse `l=0` degree of freedom. The radial Ampere equation follows from Gauss plus current conservation and regularity. The infinity condition fixes the residual gauge; a time-dependent uniform gauge mode is not counted as a physical oscillation.

For numerical construction, use the canonical variable `p_s=e^(i w_s tau) D_0 Phi_s=-i v_s f_s+P_s+iY_s`. The equivalent first-order system is

\[
 \dot R_s=P_s-v_sI_s,\quad \dot I_s=Y_s+v_sR_s-sf_sb,
\]
\[
 \dot P_s=(\Delta_r-u^2)R_s-2uf_sh-v_sY_s-sv_sf_sb,\quad
 \dot Y_s=(\Delta_r-u^2)I_s+v_sP_s,
\]
\[
 -\Delta_rb=2\alpha\sum_s s f_s(v_sR_s-Y_s).
\]

The apparent screened versus unscreened Poisson forms result from the change of velocity to canonical momentum, not an approximation. With variables multiplied by `r`, the Coulomb inverse has entries `h min(r_i,r_j)`. It retains the exterior electrostatic energy. For the even variables `(h,R,Y)` and odd variables `(dot h,I,P)`, the generator is `[[0,B],[C,0]]`; the complete discrete squared-frequency spectrum is the spectrum of `-B C`. Both signs of frequency follow from it. Complex squared frequencies imply the usual Hamiltonian quartet, not a stable real mode.

Neutral symmetric and antisymmetric combinations are `(delta Phi_+ +/- delta Phi_-)/sqrt(2)`. The symmetric channel couples to `h` and has `b=0`; the antisymmetric channel has `h=0` and retains the full Gauss response with total amplitude `f`. For the fully charged state, the occupied breathing channel includes `h` and `b`. The unoccupied opposite-charge field is solved as a separate complex Klein–Gordon generator `[[i a,1],[Delta_r-u^2,i a]]` in the laboratory frame, with no arbitrary rotating-frame frequency assigned to it. Its signed frequencies are reported as well as their squares.

Each occupied global phase symmetry supplies an exact zero mode: in canonical variables `(I_s,P_s)=(f_s,v_s f_s)` and the other perturbations vanish. There are two such independent symmetries for the neutral background, one in each channel, and one for a fully occupied single species. Acting on the identically zero opposite species does not create an additional broken-symmetry zero mode. The executable checks the actual discrete phase-kernel residual. Near-zero computed eigenvalues are recorded without overwriting them with zero. The numerical classification thresholds (`5e-8` for squared zero modes and `5e-7` for imaginary squared frequency) accompany the entire raw spectra. Marginal classifications must be assessed against grid changes; no index theorem is assumed from `dQ/dw`.

The lowest positive finite-box frequency may be a discretized scattering state. Such modes are distinguished by their box dependence and the continuum threshold. PDE tests therefore use the localized breathing modes near `w=0.95`, where a direct frequency comparison is meaningful. This calculation covers `l=0` only and makes no claim about fission, nonspherical deformation, or global nonlinear stability.

## Nonlinear spherical PDE verification

Evolve the original, unrotated fields and covariant momenta:

\[
 \dot\psi_s=p_s-is a\psi_s,\quad
 \dot p_s=\Delta_r\psi_s-u^2\psi_s-isap_s,\quad
 \ddot u=\Delta_ru-u(u^2-1)/(2\eta_w^2)-2u\sum_s|\psi_s|^2,
\]
\[
 -\Delta_ra=\alpha\rho,\qquad \rho=-2\sum_s s\Im(\psi_s^*p_s).
\]

The semidiscrete Hamiltonian contains the scalar gradient/potential energy, canonical kinetic energy, and the full Coulomb quadratic form. Strang splitting is `V(dt/2) K(dt) C(dt) V(dt/2)`. The potential step kicks momenta, the kinetic step drifts fields, and the Coulomb step rotates both `psi_s` and `p_s` by `exp(-i s a dt)`. Each is an exact Hamiltonian subflow; kinetic and Coulomb flows commute because the local charge is unchanged by the kinetic drift. Gauss is solved at every step from the actual perturbed charge, including the neutral run. No friction, absorbing potential, constraint damping, or external stabilizer is used.

The Coulomb solve is the exact potential of discrete spherical shells,

\[
 a_i=\alpha h\left[{1\over r_i}\sum_{j\le i}r_j^2\rho_j+\sum_{j>i}r_j\rho_j\right].
\]

Its energy is `1/2 sum a_i dq_i`, with the exterior tail separately reported. Scalar gradients use the same variational nodal discretization as the independent stationary solver. Total charges are conserved by the splitting up to floating-point error; energy is monitored, not artificially projected to its initial value. Each run begins from its own discrete stationary solution plus a controlled even eigenmode perturbation. Neutral species receive equal perturbations; charged runs retain the empty opposite species. Initial Gauss is solved for the perturbed state.

The main perturbation is `1e-3` in the maximum of the dimensionless canonical even components. Neutral and charged stable preparations use `w=0.95`; the neutral unstable control uses `w=0.99`. A smaller-amplitude, finer unstable run distinguishes finite-amplitude growth from the linear rate. All durations are physical dimensionless evolution intervals `tau=m_Phi c t`, **not wall-clock deadlines**. Full central-field, energy, charge, and separate electric box/tail time series are retained. Stable fits search angular frequencies over `[0.001,0.4]`, using an offset, drift, sine, and cosine; unstable fits search growth rates over `[0.0001,0.12]`, using an offset and both hyperbolic components. These searches do not take the predicted eigenvalue as a fitting target. Their fit errors, intervals, and ratios to the linear eigenvalues are reported.

The finite numerical outer boundary is part of the discretization, not a physical confining wall. Larger-domain/refined runs test its effect on these localized motions. Conserved charge and small energy drift alone do not prove correct dynamics; the independent linear frequency/growth comparison is the additional discriminator.

## Execution, provenance, and review boundary

Every symbolic, numerical, spectrum, evolution, and numerical packaging run uses `scripts/s11c_guarded_run.py --pool path-b-b1 --memory-gib 2`, with explicit workload `--input` and `--output`, verified zero swap, and no runtime, CPU-time, or inactivity deadline. Pool admission is respected. No Wolfram kernels are used. Python/SciPy/SymPy/NumPy supply the computational engines; finite-difference Newton and collocation use independent spatial equations, but share the explicitly stated parent and ordinary software libraries.

The manifest records exact commands, source and input SHA-256 hashes, pinned earlier source versions for historical runs, start/end receipts, sampled cgroup memory maxima, sampled kernel `memory.peak` high-water marks, process `ru_maxrss` where available, stdout/stderr hashes, numerical data hashes, and preservation checks. Process telemetry and receipts remain under ignored `_scratch/`; durable result data and the source versions needed to reproduce it are packaged separately. A launch refused before workload execution has no workload HWM and is explicitly marked as such. Mechanical metadata assembly, hashing, and copying do not run physics calculations.

No Stage B1 file is staged or committed. No independent review has been launched by the author. The requested next step is orchestrator audit and a fresh independent Claude Opus review. The following generated tables contain the computed values and finite-grid qualifications; complete raw profiles, spectra, and time series are indexed by the manifest.

<!-- BEGIN GENERATED RESULTS -->

## Computed results

Tables show ten significant digits for readability; the result data retains the full float64 values. No decimal is an imposed target.

### Dimensional residuals
| quantity | target class | residual (M,L,T,Q) |
|---|---|---|
| chi_kinetic | density | [['0'], ['0'], ['0'], ['0']] |
| V | density | [['0'], ['0'], ['0'], ['0']] |
| Phi_kinetic | density | [['0'], ['0'], ['0'], ['0']] |
| mass_coupling | density | [['0'], ['0'], ['0'], ['0']] |
| Maxwell | density | [['0'], ['0'], ['0'], ['0']] |
| D_derivative | operator | [['0'], ['0'], ['0'], ['0']] |
| D_connection | operator | [['0'], ['0'], ['0'], ['0']] |
| E_integral | total_energy | [['0'], ['0'], ['0'], ['0']] |
| energy_scale_chi02_over_m | total_energy | [['0'], ['0'], ['0'], ['0']] |
| J | current | [['0'], ['0'], ['0'], ['0']] |
| particle_Q | Noether_number | [['0'], ['0'], ['0'], ['0']] |
| EM_charge | electric_charge | [['0'], ['0'], ['0'], ['0']] |
| beta | dimensionless_parameter | [['0'], ['0'], ['0'], ['0']] |
| eta | dimensionless_parameter | [['0'], ['0'], ['0'], ['0']] |
| alpha | dimensionless_parameter | [['0'], ['0'], ['0'], ['0']] |
| kappa | dimensionless_parameter | [['0'], ['0'], ['0'], ['0']] |
| hbar_omega_dQ | total_energy | [['0'], ['0'], ['0'], ['0']] |
| action_dt_L | action | [['0'], ['0'], ['0'], ['0']] |

Invalid controls:
| invalid expression | residual |
|---|---|
| Q_without_c | [['0'], ['1'], ['-1'], ['0']] |
| Maxwell_without_mu0 | [['1'], ['1'], ['0'], ['-2']] |
| alpha_without_m2 | [['0'], ['-2'], ['0'], ['0']] |
| time_derivative_without_c | [['0'], ['2'], ['-2'], ['0']] |

### neutral primary

| w+ | u0 | f0 total | a0 | Rrms | Rwall | Qhat | Ehat | Ehat/Qhat | fEM | virial/E | first-law ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.75 | 0.1030781274 | 1.2697665 | -4.345724825e-18 | 2.851268018 | 2.682957607 | 158.3652508 | 144.8039828 | 0.9143671486 | 1.243178459e-34 | -5.029993882e-12 | 0.9999999922 |
| 0.7 | 0.05180796059 | 1.417951153 | 1.567444454e-17 | 2.884367945 | 3.073551599 | 205.8555164 | 179.1632357 | 0.8703348777 | 1.253755442e-33 | -8.239386616e-12 | 0.9999999648 |
| 0.65 | 0.02199237321 | 1.57287156 | -4.567082234e-18 | 2.971517907 | 3.487662475 | 274.6418989 | 225.4852644 | 0.8210155305 | 8.611117536e-35 | -8.99722483e-12 | 0.9999999598 |
| 0.6 | 0.007402007405 | 1.741380995 | -1.201089145e-17 | 3.109421664 | 3.945906645 | 376.5896285 | 289.0304918 | 0.7674945615 | 5.148362929e-34 | -9.392924837e-12 | 0.9999999532 |
| 0.55 | 0.001800680015 | 1.930946658 | 7.614509442e-18 | 3.300625254 | 4.468458988 | 532.1701912 | 378.2058182 | 0.7106858378 | 1.60860924e-34 | -9.816085186e-12 | 0.9999999446 |
| 0.5 | 0.000275023589 | 2.15057645 | 1.109199396e-17 | 3.553090853 | 5.07976235 | 778.4200124 | 506.9974338 | 0.651316032 | 6.11788916e-34 | -9.911434614e-12 | 0.9999999332 |
| 0.45 | 2.109201164e-05 | 2.412274198 | 3.485200789e-18 | 3.881245362 | 5.813079878 | 1186.168639 | 699.7841007 | 0.5899532982 | 2.480666167e-35 | -9.978935379e-12 | 0.9999999176 |
| 0.4 | 5.598960024e-07 | 2.73337994 | 8.568613418e-18 | 4.308750768 | 6.717037555 | 1900.266114 | 1001.528388 | 0.527046386 | 1.072150358e-34 | -9.604591173e-12 | 0.9999998958 |
| 0.35 | 2.666598696e-09 | 3.140686678 | 1.461545148e-18 | 4.874249238 | 7.867158168 | 3242.671916 | 1501.213 | 0.4629555622 | 2.518420201e-36 | -1.01681136e-11 | 0.9999998639 |
| 0.3 | 6.526980134e-13 | 3.678512948 | 3.358207993e-18 | 5.64325058 | 9.388635176 | 6009.247687 | 2391.52249 | 0.3979736923 | 2.143227123e-35 | -5.995611073e-12 | 0.9999998148 |
| 0.25 | 5.965532939e-19 | 4.426365845 | 7.701041783e-18 | 6.734549072 | 11.50626301 | 12463.9453 | 4142.272427 | 0.3323403888 | 1.800930835e-34 | -6.398320142e-12 | 0.9999997333 |
| 0.2 | 3.785411722e-30 | 5.543036388 | -1.154493405e-18 | 8.386450268 | 14.66914399 | 30435.09419 | 8103.389413 | 0.2662514978 | 4.322237274e-35 | -2.627003579e-12 | 0.9999995833 |
| 0.8 | 0.1811651705 | 1.121408275 | 2.95806319e-17 | 2.88424925 | 2.286538284 | 125.0204148 | 119.0098954 | 0.9519236968 | 6.384011342e-33 | -6.335126027e-12 | 0.9999999713 |
| 0.85 | 0.2908522598 | 0.9649734691 | -3.937736714e-18 | 3.013711881 | 1.8209852 | 101.4359048 | 99.5868493 | 0.9817711932 | 1.314517888e-34 | -3.722137381e-12 | 0.9999999716 |
| 0.9 | 0.4383966427 | 0.7890236676 | -3.040050743e-18 | 3.324035384 | 1.023302126 | 85.14499903 | 85.36004478 | 1.002525642 | 1.058848889e-34 | -7.74970642e-13 | 0.999999961 |
| 0.93 | 0.5503372035 | 0.6650792529 | 3.959958975e-18 | 3.705627309 | — | 78.70568813 | 79.47515456 | 1.009776503 | 2.065074738e-34 | -3.106981205e-12 | 0.9999999127 |
| 0.95 | 0.6387174821 | 0.5681635029 | 4.300252819e-18 | 4.159199825 | — | 76.39287309 | 77.30466344 | 1.011935542 | 2.498900486e-34 | -9.204328224e-13 | 0.9999995221 |
| 0.97 | 0.7440379601 | 0.4495575469 | 2.393471723e-17 | 5.041183373 | — | 77.50208598 | 78.37845096 | 1.011307631 | 9.418944817e-33 | 4.4276082e-13 | 1.000000397 |
| 0.98 | 0.8071421275 | 0.3743683089 | -3.678364817e-19 | 5.937102665 | — | 81.53585492 | 82.31491281 | 1.009554789 | 2.196898694e-36 | 5.743736101e-13 | 1.000000374 |
| 0.99 | 0.8836094904 | 0.2743958159 | -3.469268119e-18 | 7.985320147 | — | 94.60011168 | 95.19734898 | 1.006313283 | 2.55572893e-34 | 1.052110223e-12 | 1.000000588 |

Energy decomposition (both electric terms retained):
| w+ | Qhat | Igrad | Ipot | Ikin | IE box | IE tail | Gauss ratio | virial without tail |
|---|---|---|---|---|---|---|---|---|
| 0.75 | 158.3652508 | 39.04506707 | 46.3719467 | 59.38696905 | 1.639466498e-32 | 1.60705424e-33 | not conditioned at net zero | -7.283631476e-10 |
| 0.7 | 205.8555164 | 52.59656132 | 54.51724363 | 72.04943074 | 2.142958187e-31 | 1.033106297e-32 | not conditioned at net zero | -1.476195166e-09 |
| 0.65 | 274.6418989 | 70.45204507 | 65.77460213 | 89.25861715 | 1.941680114e-32 | 0 | not conditioned at net zero | -2.028741619e-09 |
| 0.6 | 376.5896285 | 94.61507205 | 81.43853119 | 112.9768885 | 1.442118034e-31 | 4.591583542e-33 | not conditioned at net zero | -2.714841685e-09 |
| 0.55 | 532.1701912 | 128.2683195 | 103.5906961 | 146.3468026 | 6.083853739e-32 | 0 | not conditioned at net zero | -3.712500529e-09 |
| 0.5 | 778.4200124 | 176.6811413 | 135.7112893 | 194.6050031 | 1.448784029e-31 | 1.652970075e-31 | not conditioned at net zero | -5.025071914e-09 |
| 0.45 | 1186.168639 | 249.0123198 | 183.8838372 | 266.8879438 | 1.735930743e-32 | 0 | not conditioned at net zero | -6.98310032e-09 |
| 0.4 | 1900.266114 | 362.1329133 | 259.3422517 | 380.0532228 | 1.073789019e-31 | 0 | not conditioned at net zero | -9.619270713e-09 |
| 0.35 | 3242.671916 | 549.4167441 | 384.3286706 | 567.4675853 | 3.780685144e-33 | 0 | not conditioned at net zero | -1.526450433e-08 |
| 0.3 | 6009.247687 | 883.1222757 | 607.0130611 | 901.387153 | 5.125575866e-32 | 0 | not conditioned at net zero | -1.433863872e-08 |
| 0.25 | 12463.9453 | 1539.429152 | 1044.850112 | 1557.993163 | 7.459946142e-31 | 0 | not conditioned at net zero | -2.65035851e-08 |
| 0.2 | 30435.09419 | 3024.555863 | 2035.324131 | 3043.509419 | 3.502477177e-31 | 0 | not conditioned at net zero | -2.128763299e-08 |
| 0.8 | 125.0204148 | 28.49034539 | 40.51138412 | 50.00816592 | 7.365156306e-31 | 2.324489168e-32 | not conditioned at net zero | -7.539426861e-10 |
| 0.85 | 101.4359048 | 20.04949532 | 36.42709444 | 43.11025954 | 1.309086949e-32 | 0 | not conditioned at net zero | -3.706759344e-10 |
| 0.9 | 85.14499903 | 13.09431847 | 33.95047674 | 38.31524957 | 8.751364882e-33 | 2.869739714e-34 | not conditioned at net zero | -6.61515287e-11 |
| 0.93 | 78.70568813 | 9.418296899 | 33.45871268 | 36.59814498 | 1.526431751e-32 | 1.147895886e-33 | not conditioned at net zero | -2.469278115e-10 |
| 0.95 | 76.39287309 | 7.097151017 | 33.92089771 | 36.28661472 | 1.903069213e-32 | 2.869739714e-34 | not conditioned at net zero | -7.115374956e-11 |
| 0.97 | 77.50208598 | 4.802141336 | 35.98779792 | 37.5885117 | 6.969180525e-31 | 4.132425188e-32 | not conditioned at net zero | 3.470290721e-11 |
| 0.98 | 81.53585492 | 3.614662491 | 38.74768141 | 39.95256891 | 1.808375245e-34 | 0 | not conditioned at net zero | 4.727951364e-11 |
| 0.99 | 94.60011168 | 2.314857619 | 46.05543608 | 46.82705528 | 2.268628369e-32 | 1.6435782e-33 | not conditioned at net zero | 1.00158104e-10 |

### neutral secondary

| w+ | u0 | f0 total | a0 | Rrms | Rwall | Qhat | Ehat | Ehat/Qhat | fEM | virial/E | first-law ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.75 | 0.2391111617 | 0.7775612275 | 2.440444812e-17 | 3.125180318 | 2.557939452 | 74.92525538 | 68.30309334 | 0.9116164235 | 8.440498532e-33 | -1.356960732e-11 | 0.9999999933 |
| 0.7 | 0.1586510824 | 0.8781104736 | 4.432450665e-17 | 3.119455357 | 3.034308269 | 94.21775283 | 82.26482644 | 0.8731350937 | 2.361202874e-32 | -1.054644056e-11 | 0.9999999686 |
| 0.65 | 0.09610525717 | 0.9783751442 | 5.379919373e-17 | 3.17231425 | 3.501724514 | 121.082431 | 100.359864 | 0.8288557073 | 2.934225352e-32 | -1.339313984e-11 | 0.9999999631 |
| 0.6 | 0.05136336514 | 1.081611485 | -6.012117697e-18 | 3.28019693 | 3.99782035 | 159.6592783 | 124.4099231 | 0.7792213795 | 2.957765088e-34 | -1.538899103e-11 | 0.9999999563 |
| 0.55 | 0.02304041959 | 1.19187454 | -1.882458011e-17 | 3.445394094 | 4.551138904 | 216.9018658 | 157.2265669 | 0.7248742021 | 2.563417135e-33 | -1.597583325e-11 | 0.9999999479 |
| 0.5 | 0.008044739897 | 1.314342253 | 1.201087366e-17 | 3.675345318 | 5.190363073 | 305.0420025 | 203.335031 | 0.666580436 | 8.40846932e-34 | -1.655779055e-11 | 0.9999999369 |
| 0.45 | 0.00194152345 | 1.455759522 | -5.399521463e-18 | 3.983774763 | 5.950803348 | 446.8732039 | 270.4109315 | 0.6051178034 | 1.423664704e-34 | -1.697476833e-11 | 0.999999922 |
| 0.4 | 0.0002660949505 | 1.625384555 | -1.130153879e-17 | 4.393686483 | 6.882099326 | 687.9195214 | 372.2960679 | 0.5411913114 | 7.217961446e-34 | -1.972501208e-11 | 0.9999999009 |
| 0.35 | 1.466542364e-05 | 1.836999554 | 7.867635307e-18 | 4.943242134 | 8.060394339 | 1127.065259 | 535.8165703 | 0.4754086474 | 1.868673051e-34 | -1.635974718e-11 | 0.99999987 |
| 0.3 | 1.691497017e-07 | 2.113005234 | 1.207098969e-18 | 5.697654903 | 9.611368691 | 2003.076164 | 817.8419427 | 0.4082929832 | 4.863881492e-36 | -1.379490805e-11 | 0.9999998222 |
| 0.25 | 1.045626769e-10 | 2.493310575 | -6.724215269e-18 | 6.775577122 | 11.76025934 | 3978.895463 | 1354.026583 | 0.3403021254 | 9.349609166e-34 | -1.916383247e-11 | 0.9999997425 |
| 0.2 | 1.34607717e-16 | 3.057411953 | -5.73170255e-19 | 8.415317412 | 14.95661165 | 9289.897437 | 2525.390865 | 0.2718427068 | 3.279507844e-36 | -1.659994097e-11 | 0.9999995952 |
| 0.8 | 0.3370957355 | 0.6738576037 | -1.137776479e-19 | 3.202491901 | 2.000611112 | 60.65124538 | 57.25773212 | 0.9440487457 | 2.01958532e-37 | -1.390117881e-11 | 0.9999999773 |
| 0.85 | 0.4525957129 | 0.5638637019 | -3.960748427e-17 | 3.384722567 | 1.104168047 | 49.7813674 | 48.30177314 | 0.9702781514 | 3.29158409e-32 | -2.111587822e-11 | 0.9999999807 |
| 0.9 | 0.5872330352 | 0.4428134011 | 1.100277481e-17 | 3.764074396 | — | 41.3032797 | 40.89196005 | 0.9900414773 | 3.267521298e-33 | -1.054868203e-11 | 0.9999999816 |
| 0.93 | 0.6795235932 | 0.3609260698 | 2.131981571e-17 | 4.203241259 | — | 37.14913355 | 37.09265603 | 0.9984797083 | 1.47443123e-32 | -2.96571446e-12 | 0.999999975 |
| 0.95 | 0.7478550896 | 0.2995326893 | 5.498093338e-17 | 4.7088484 | — | 34.82353994 | 34.90733402 | 1.002406248 | 1.155713293e-31 | -2.189762369e-11 | 0.999999949 |
| 0.97 | 0.8247417453 | 0.2281977181 | -2.146874131e-17 | 5.664368241 | — | 33.18060998 | 33.33188531 | 1.004559149 | 2.241943421e-32 | -1.691499146e-11 | 0.9999996383 |
| 0.98 | 0.8686071698 | 0.1854674378 | -7.007985289e-19 | 6.611832574 | — | 33.05702931 | 33.21211638 | 1.0046915 | 1.916132872e-35 | -5.971088241e-12 | 1.00000128 |
| 0.99 | 0.9197562594 | 0.1320402287 | -1.35942181e-12 | 8.726955266 | — | 34.83408803 | 34.96554468 | 1.003773793 | 1.06810792e-22 | 3.466923083e-11 | 1.000000738 |

Energy decomposition (both electric terms retained):
| w+ | Qhat | Igrad | Ipot | Ikin | IE box | IE tail | Gauss ratio | virial without tail |
|---|---|---|---|---|---|---|---|---|
| 0.75 | 74.92525538 | 18.16372771 | 22.04239486 | 28.09697077 | 5.47814762e-31 | 2.869739714e-32 | not conditioned at net zero | -9.268461554e-10 |
| 0.7 | 94.21775283 | 24.46859919 | 24.82001376 | 32.97621349 | 1.849459879e-30 | 9.297956673e-32 | not conditioned at net zero | -8.676011021e-10 |
| 0.65 | 121.082431 | 32.48442577 | 28.52364816 | 39.35179009 | 2.805889171e-30 | 1.388954021e-31 | not conditioned at net zero | -1.344133693e-09 |
| 0.6 | 159.6592783 | 42.92153418 | 33.59060545 | 47.8977835 | 3.564963683e-32 | 1.147895886e-33 | not conditioned at net zero | -1.914543191e-09 |
| 0.55 | 216.9018658 | 56.89581107 | 40.68274273 | 59.64801309 | 3.846709414e-31 | 1.836633417e-32 | not conditioned at net zero | -2.511825414e-09 |
| 0.5 | 305.0420025 | 76.22104465 | 50.85348574 | 76.26050062 | 1.663820534e-31 | 4.591583542e-33 | not conditioned at net zero | -3.366778856e-09 |
| 0.45 | 446.8732039 | 103.9769847 | 65.88747599 | 100.5464709 | 3.849744987e-32 | 0 | not conditioned at net zero | -4.590162916e-09 |
| 0.4 | 687.9195214 | 145.6923891 | 89.01977459 | 137.5839043 | 1.952565298e-31 | 7.346533667e-32 | not conditioned at net zero | -7.343544439e-09 |
| 0.35 | 1127.065259 | 212.0155945 | 126.5645555 | 197.2364203 | 1.001265985e-31 | 0 | not conditioned at net zero | -8.765823623e-09 |
| 0.3 | 2003.076164 | 325.3786402 | 192.0018779 | 300.4614246 | 3.977886288e-33 | 0 | not conditioned at net zero | -1.12820544e-08 |
| 0.25 | 3978.895463 | 538.9540758 | 317.7105742 | 497.3619328 | 9.051654829e-32 | 1.175445387e-30 | not conditioned at net zero | -2.594833859e-08 |
| 0.2 | 9289.897437 | 1001.117066 | 595.2840551 | 928.9897437 | 8.282039149e-33 | 0 | not conditioned at net zero | -4.192133929e-08 |
| 0.8 | 60.65124538 | 13.10510373 | 19.89213024 | 24.26049815 | 1.156368752e-35 | 0 | not conditioned at net zero | -7.959499726e-10 |
| 0.85 | 49.7813674 | 8.981416267 | 18.16327572 | 21.15708115 | 1.511764816e-30 | 7.812866371e-32 | not conditioned at net zero | -1.019934359e-09 |
| 0.9 | 41.3032797 | 5.578512483 | 16.7269717 | 18.58647587 | 1.278041275e-31 | 5.81122292e-33 | not conditioned at net zero | -4.31356284e-10 |
| 0.93 | 37.14913355 | 3.815942741 | 16.00236619 | 17.2743471 | 5.152668242e-31 | 3.163888034e-32 | not conditioned at net zero | -1.100062264e-10 |
| 0.95 | 34.82353994 | 2.737456615 | 15.62869593 | 16.54118147 | 3.776010421e-30 | 2.582765742e-31 | not conditioned at net zero | -7.643876643e-10 |
| 0.97 | 33.18060998 | 1.72004045 | 15.51924902 | 16.09259584 | 6.869457325e-31 | 6.033627748e-32 | not conditioned at net zero | -5.638085554e-10 |
| 0.98 | 33.05702931 | 1.224341478 | 15.78983054 | 16.19794436 | 6.363882794e-34 | 0 | not conditioned at net zero | -1.983124776e-10 |
| 0.99 | 34.83408803 | 0.7196962946 | 17.00297481 | 17.24287358 | 3.556304545e-21 | 1.783929736e-22 | not conditioned at net zero | 1.21222854e-09 |

### charged primary

| w+ | u0 | f0 total | a0 | Rrms | Rwall | Qhat | Ehat | Ehat/Qhat | fEM | virial/E | first-law ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.75 | 0.05528269255 | 1.369086921 | 0.07712670148 | 2.98523769 | 3.1159986 | 208.5998363 | 186.882627 | 0.8958905739 | 0.03052851113 | -5.630576608e-12 | 0.9999999869 |
| 0.8 | 0.1248460731 | 1.200406317 | 0.05806311823 | 2.939641885 | 2.609958116 | 151.3482604 | 142.63847 | 0.9424519956 | 0.02161474793 | -3.733677115e-12 | 0.9999999598 |
| 0.85 | 0.2298491473 | 1.033022138 | 0.044587592 | 3.011301273 | 2.112374646 | 116.3140958 | 113.8018332 | 0.9784010476 | 0.01581049439 | -4.892051636e-12 | 0.9999999652 |
| 0.9 | 0.3753930371 | 0.852056323 | 0.03423970969 | 3.258270816 | 1.445708456 | 94.02431502 | 94.34098928 | 1.003368004 | 0.01168977923 | -2.430461484e-12 | 0.9999999608 |
| 0.93 | 0.486532905 | 0.7281239855 | 0.02890147159 | 3.575919706 | 0.4974044308 | 85.29229565 | 86.35985542 | 1.012516485 | 0.009687366163 | 1.202231107e-12 | 0.9999999318 |
| 0.95 | 0.5738791026 | 0.6334951046 | 0.02553059347 | 3.94732253 | — | 81.67296658 | 82.96128444 | 1.015774104 | 0.008463653993 | -1.04215889e-12 | 0.9999997962 |
| 0.97 | 0.6764623855 | 0.5216892611 | 0.02219447404 | 4.629691434 | — | 81.15469457 | 82.47122464 | 1.016222476 | 0.007276037334 | -1.244099036e-12 | 1.000000611 |
| 0.98 | 0.7362735462 | 0.4545360497 | 0.02050406927 | 5.259277612 | — | 83.51504579 | 84.7749884 | 1.015086415 | 0.006676759655 | 9.90694932e-13 | 1.000000377 |
| 0.99 | 0.8051385368 | 0.3734645972 | 0.0188123494 | 6.453384747 | — | 90.99110634 | 92.14590578 | 1.012691344 | 0.006064493856 | 2.467848085e-12 | 1.000000435 |
| 0.7412277103 | 0.04641010678 | 1.4 | 0.08137143114 | 3.005000622 | 3.213185767 | 222.3614799 | 197.1424335 | 0.8865853635 | 0.03260806711 | -9.033880352e-12 | 0.9999999443 |
| 0.7142481806 | 0.0247627161 | 1.5 | 0.09701186303 | 3.091857928 | 3.541536587 | 275.9256157 | 236.0791386 | 0.8555897866 | 0.04052334054 | -1.016481924e-11 | 0.9999999302 |
| 0.6899820485 | 0.01186811813 | 1.6 | 0.1160411702 | 3.213727259 | 3.896572366 | 346.8039826 | 285.7853358 | 0.8240543654 | 0.05061536665 | -1.091557051e-11 | 0.9999999068 |
| 0.6691073772 | 0.004995322109 | 1.7 | 0.1392857385 | 3.373092893 | 4.287382703 | 441.4845732 | 350.0467886 | 0.7928856631 | 0.06349883916 | -1.130464479e-11 | 0.9999998623 |
| 0.6523338899 | 0.001778575032 | 1.8 | 0.1680412756 | 3.577250433 | 4.72862055 | 570.7173794 | 435.3261278 | 0.7627700566 | 0.08009379448 | -1.136996009e-11 | 0.9999997528 |
| 0.6406869161 | 0.0005000786573 | 1.9 | 0.2045917905 | 3.84275927 | 5.247117193 | 754.5203341 | 553.9993605 | 0.7342404644 | 0.1019453669 | -1.111013087e-11 | 0.999999248 |
| 0.6362495719 | 9.573978162e-05 | 2 | 0.2537259026 | 4.208929188 | 5.901014153 | 1037.617011 | 734.4852871 | 0.707857793 | 0.1321443254 | -1.079264932e-11 | 1.000000003 |
| 0.6454736477 | 7.934600606e-06 | 2.1 | 0.3297883492 | 4.802631341 | 6.870119553 | 1565.118322 | 1071.940848 | 0.6848944473 | 0.1795129058 | -9.45095198e-12 | 0.9999998296 |
| 0.6486917124 | 5.056366651e-06 | 2.112729597 | 0.3437074518 | 4.915655231 | 7.045575299 | 1674.479996 | 1142.704361 | 0.6824234173 | 0.1881492852 | -8.1935394e-12 | 0.9999998869 |
| 0.6695562817 | 5.649471291e-07 | 2.15561184 | 0.4117018381 | 5.491201085 | 7.90639092 | 2272.244238 | 1536.499361 | 0.6762034358 | 0.2297415819 | -7.268709542e-12 | 0.9999999794 |
| 0.6969190653 | 6.551927051e-08 | 2.172500059 | 0.478573063 | 6.100214412 | 8.77118394 | 2974.108056 | 2015.963864 | 0.677838137 | 0.2691392906 | -6.784338534e-12 | 0.9999999982 |
| 0.7287253589 | 7.996791349e-09 | 2.170912742 | 0.543490137 | 6.737355809 | 9.638840689 | 3778.760148 | 2589.563871 | 0.685294586 | 0.3054183521 | -6.269809454e-12 | 1.000000004 |
| 0.7635774249 | 1.031960714e-09 | 2.156898373 | 0.6061134041 | 7.398135307 | 10.50831807 | 4684.570061 | 3265.537499 | 0.6970837146 | 0.3382433389 | -5.996385261e-12 | 1.000000006 |
| 0.8005361581 | 1.406664255e-10 | 2.135006292 | 0.6664082236 | 8.078884802 | 11.378834 | 5690.014426 | 4052.010619 | 0.7121265986 | 0.3676489957 | -5.617102668e-12 | 1.000000006 |
| 0.8389710446 | 2.017396173e-11 | 2.108507261 | 0.7245027154 | 8.776628064 | 12.24983699 | 6793.798108 | 4957.041048 | 0.7296420896 | 0.3938659701 | -5.303078965e-12 | 1.000000006 |
| 0.8784550583 | 3.028329665e-12 | 2.079679371 | 0.7805970362 | 9.488932856 | 13.12093141 | 7994.837171 | 5988.619047 | 0.7490607899 | 0.417207579 | -5.234217547e-12 | 1.000000006 |
| 0.9186945786 | 4.731828738e-13 | 2.050069056 | 0.8349118253 | 10.2137843 | 13.99181566 | 9292.199968 | 7154.649008 | 0.7699628756 | 0.4380051494 | -5.082043003e-12 | 1.000000005 |
| 0.9594838543 | 7.655188089e-14 | 2.020699128 | 0.8876616778 | 10.94948832 | 14.86224292 | 10685.04891 | 8462.927397 | 0.7920345025 | 0.4565750043 | -4.926928638e-12 | 1.000000005 |
| 0.9924107392 | 1.821946802e-14 | 1.997825434 | 0.9288676146 | 11.54488837 | 15.5581113 | 11867.54795 | 9617.127619 | 0.81037192 | 0.4700208006 | -4.982531142e-12 | 1.000000004 |

Energy decomposition (both electric terms retained):
| w+ | Qhat | Igrad | Ipot | Ikin | IE box | IE tail | Gauss ratio | virial without tail |
|---|---|---|---|---|---|---|---|---|
| 0.75 | 208.5998363 | 51.35437311 | 57.30331532 | 72.51969024 | 5.457910825 | 0.2473375341 | 1 | -0.2473375352 |
| 0.8 | 151.3482604 | 35.42288715 | 46.67627873 | 57.45620959 | 2.952892781 | 0.1302017937 | 1 | -0.1302017943 |
| 0.85 | 116.3140958 | 24.20154087 | 40.1668016 | 47.63422748 | 1.722363164 | 0.07690008119 | 1 | -0.07690008174 |
| 0.9 | 94.02431502 | 15.68148399 | 36.34856354 | 41.20811642 | 1.052574597 | 0.05025073943 | 1 | -0.05025073966 |
| 0.93 | 85.29229565 | 11.39363025 | 35.3053077 | 38.82431794 | 0.7952489516 | 0.04135058972 | 1 | -0.04135058961 |
| 0.95 | 81.67296658 | 8.760104894 | 35.40652042 | 38.09250352 | 0.664239934 | 0.03791567234 | 1 | -0.03791567242 |
| 0.97 | 81.15469457 | 6.226820068 | 36.8843777 | 38.75996316 | 0.5626277131 | 0.03743599628 | 1 | -0.03743599639 |
| 0.98 | 83.51504579 | 4.961387504 | 38.89122846 | 40.35635022 | 0.526376937 | 0.0396452853 | 1 | -0.03964528521 |
| 0.99 | 90.99110634 | 3.655884033 | 43.44942411 | 44.48177936 | 0.5288704503 | 0.02994782911 | 1 | -0.02994782888 |
| 0.7412277103 | 222.3614799 | 54.91134801 | 59.82084016 | 75.9818116 | 6.231699777 | 0.1967339228 | 1 | -0.1967339246 |
| 0.7142481806 | 275.9256157 | 68.0663698 | 69.47308434 | 88.97296916 | 9.263784006 | 0.3029313225 | 1 | -0.3029313249 |
| 0.6899820485 | 346.8039826 | 84.21034973 | 81.93072489 | 105.1791316 | 13.98657848 | 0.4785510711 | 1 | -0.4785510742 |
| 0.6691073772 | 441.4845732 | 104.1968703 | 98.14962583 | 125.4727277 | 21.45204794 | 0.7755167913 | 1 | -0.7755167953 |
| 0.6523338899 | 570.7173794 | 129.4086809 | 119.7683028 | 151.2822227 | 33.57092936 | 1.295992045 | 1 | -1.29599205 |
| 0.6406869161 | 754.5203341 | 162.3597499 | 149.9339576 | 185.2279849 | 54.21249164 | 2.265176446 | 1 | -2.265176452 |
| 0.6362495719 | 1037.617011 | 208.5109253 | 195.8826724 | 233.0336266 | 92.77421229 | 4.283850499 | 1 | -4.283850507 |
| 0.6454736477 | 1565.118322 | 284.9745402 | 281.8449919 | 312.6940997 | 182.6805863 | 9.746630263 | 1 | -9.746630273 |
| 0.6486917124 | 1674.479996 | 299.7236064 | 299.8701068 | 328.1116393 | 203.8427117 | 11.15629701 | 1 | -11.15629702 |
| 0.6695562817 | 2272.244238 | 375.65373 | 400.1479291 | 407.6999079 | 332.4544959 | 20.54329781 | 1 | -20.54329782 |
| 0.6969190653 | 2974.108056 | 457.4519704 | 522.1555903 | 493.781219 | 507.3806793 | 35.19440497 | 1 | -35.19440499 |
| 0.7287253589 | 3778.760148 | 544.7286191 | 667.9960794 | 585.9388424 | 734.085882 | 56.81444824 | 1 | -56.81444826 |
| 0.7635774249 | 4684.570061 | 637.3046402 | 839.716887 | 683.9696648 | 1017.229144 | 87.31716311 | 1 | -87.31716313 |
| 0.8005361581 | 5690.014426 | 735.1401306 | 1039.339344 | 787.8135096 | 1360.896573 | 128.821062 | 1 | -128.8210621 |
| 0.8389710446 | 6793.798108 | 838.2715097 | 1268.869591 | 897.4901667 | 1768.762115 | 183.6476663 | 1 | -183.6476663 |
| 0.8784550583 | 7994.837171 | 946.7680943 | 1530.298376 | 1013.055322 | 2244.177915 | 254.3193391 | 1 | -254.3193392 |
| 0.9186945786 | 9292.199968 | 1060.706019 | 1825.596122 | 1134.573759 | 2790.217348 | 343.5557604 | 1 | -343.5557605 |
| 0.9594838543 | 10685.04891 | 1180.154342 | 2156.7071 | 1262.104843 | 3409.692041 | 454.2690713 | 1 | -454.2690713 |
| 0.9924107392 | 11867.54795 | 1279.718401 | 2448.668201 | 1368.490994 | 3959.870664 | 560.3793597 | 1 | -560.3793598 |

### charged secondary

| w+ | u0 | f0 total | a0 | Rrms | Rwall | Qhat | Ehat | Ehat/Qhat | fEM | virial/E | first-law ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.75 | 0.2099401681 | 0.8020086295 | 0.02913384768 | 3.166959369 | 2.755865482 | 82.09974241 | 74.45487709 | 0.9068831997 | 0.01126741206 | -1.026645526e-11 | 0.999999992 |
| 0.8 | 0.3093524356 | 0.6950643528 | 0.02302600566 | 3.219134405 | 2.186698358 | 65.06502755 | 61.27674783 | 0.9417770211 | 0.008517308805 | -1.376587277e-11 | 0.9999999739 |
| 0.85 | 0.4272277778 | 0.5825393452 | 0.01799857656 | 3.379841365 | 1.369966924 | 52.63305761 | 51.03559456 | 0.9696490546 | 0.006421349724 | -2.24263526e-11 | 0.9999999783 |
| 0.9 | 0.5648649646 | 0.4594315344 | 0.01361136373 | 3.733428575 | — | 43.23483854 | 42.82263156 | 0.9904658605 | 0.00471703188 | -1.188783418e-11 | 0.9999999799 |
| 0.93 | 0.6591734502 | 0.3765496541 | 0.01111858504 | 4.14641201 | — | 38.71721886 | 38.69103143 | 0.999323623 | 0.003796867202 | -4.090332506e-12 | 0.999999974 |
| 0.95 | 0.728909601 | 0.3146837534 | 0.009441926796 | 4.619131247 | — | 36.20577473 | 36.33107566 | 1.0034608 | 0.003194933315 | -1.224295577e-12 | 0.9999999507 |
| 0.97 | 0.8071602326 | 0.2433003842 | 0.007671565362 | 5.496758329 | — | 34.40648112 | 34.60553881 | 1.005785471 | 0.002571119885 | -1.827219306e-11 | 0.9999996959 |
| 0.98 | 0.8515636379 | 0.2010381358 | 0.006701056983 | 6.341012671 | — | 34.18811645 | 34.393318 | 1.006002131 | 0.002232545347 | -1.017822967e-11 | 1.000001728 |
| 0.99 | 0.9027166371 | 0.1494400683 | 0.005604116528 | 8.112586924 | — | 35.67157819 | 35.85713624 | 1.005201846 | 0.001849935637 | -2.560218999e-13 | 1.000000704 |
| 0.7271643454 | 0.1707854287 | 0.85 | 0.03244387741 | 3.170917132 | 2.995417991 | 92.10574017 | 81.84190644 | 0.8885646681 | 0.01284624421 | -1.748446582e-11 | 0.9999999649 |
| 0.6797185999 | 0.1025029629 | 0.95 | 0.04084097819 | 3.23050588 | 3.499870721 | 119.6489777 | 101.1744646 | 0.8455940578 | 0.01710583235 | -1.91480605e-11 | 0.9999999565 |
| 0.6339253893 | 0.05390248478 | 1.05 | 0.0518579096 | 3.358683269 | 4.03925828 | 159.9692897 | 127.589868 | 0.7975897638 | 0.02318196802 | -1.931916407e-11 | 0.9999999446 |
| 0.5916381385 | 0.02406268967 | 1.15 | 0.06634736747 | 3.556691074 | 4.636564279 | 219.4100942 | 163.9107576 | 0.7470520358 | 0.03187568071 | -2.068302272e-11 | 0.9999999262 |
| 0.5544514635 | 0.008756912943 | 1.25 | 0.08541900316 | 3.829836677 | 5.312683043 | 307.7883642 | 214.4027899 | 0.6965916027 | 0.04429913483 | -2.188708273e-11 | 0.9999998943 |
| 0.52357035 | 0.002428218509 | 1.35 | 0.1108151897 | 4.194445315 | 6.100985133 | 442.4568214 | 286.7614215 | 0.6481116521 | 0.06218296907 | -2.609281567e-11 | 0.9999998261 |
| 0.5002810339 | 0.000444171162 | 1.45 | 0.1460069281 | 4.696198428 | 7.075953811 | 660.96928 | 398.2441526 | 0.6025153735 | 0.08879912353 | -2.611909591e-11 | 0.9999995904 |
| 0.4878897521 | 3.504840078e-05 | 1.55 | 0.2007619507 | 5.48584692 | 8.463860976 | 1079.016301 | 603.9559652 | 0.5597283048 | 0.1328127917 | -1.791827667e-11 | 0.9999863706 |
| 0.4876103899 | 2.177496418e-05 | 1.563493648 | 0.2112023969 | 5.639903443 | 8.720004882 | 1170.379437 | 648.5142289 | 0.5541059661 | 0.1414119412 | -2.1330759e-11 | 1.00000001 |
| 0.5061598762 | 2.073979082e-07 | 1.631619055 | 0.3141448153 | 7.268584348 | 11.23651559 | 2306.091414 | 1210.437017 | 0.5248868323 | 0.2264774478 | -2.435974074e-11 | 0.9999999345 |
| 0.5476616124 | 2.252547919e-09 | 1.623202983 | 0.4129260861 | 9.093680874 | 13.78856976 | 3892.990981 | 2046.176851 | 0.5256053407 | 0.3035109198 | -2.187054587e-11 | 1.000000005 |
| 0.5997671779 | 3.023237761e-11 | 1.580654617 | 0.5043022035 | 11.06758589 | 16.36432991 | 5926.86083 | 3213.762963 | 0.5422369539 | 0.3667481175 | -1.974964555e-11 | 1.000000011 |
| 0.6570803664 | 4.915073548e-13 | 1.52768356 | 0.5888890526 | 13.15454289 | 18.95582778 | 8402.802287 | 4771.052152 | 0.5677929801 | 0.4170118605 | -1.86748427e-11 | 1.00000001 |
| 0.7171773301 | 9.255553593e-15 | 1.475279434 | 0.6681865589 | 15.32888967 | 21.5582058 | 11318.13199 | 6775.95659 | 0.5986815312 | 0.456878551 | -1.766284656e-11 | 1.000000009 |
| 0.7788827697 | 1.934966404e-16 | 1.427818543 | 0.7435641866 | 17.57166483 | 24.1678801 | 14670.97356 | 9285.884237 | 0.6329426061 | 0.4888139137 | -1.612350682e-11 | 1.000000007 |
| 0.8415725944 | 4.343014102e-18 | 1.386565515 | 0.8160705598 | 19.86843239 | 26.78193756 | 18459.30816 | 12357.32375 | 0.6694359097 | 0.5147564369 | -1.458686182e-11 | 1.000000006 |
| 0.9048869425 | 1.021210096e-19 | 1.351411897 | 0.8864700942 | 22.20801826 | 29.39802617 | 22680.7502 | 16045.71678 | 0.7074597021 | 0.5361431554 | -1.315786477e-11 | 1.000000005 |
| 0.9686047195 | 2.473110246e-21 | 1.321705873 | 0.9553154173 | 24.58171656 | 32.01433588 | 27332.67188 | 20405.53911 | 0.74656218 | 0.5540240332 | -1.215174053e-11 | 1.000000005 |
| 0.9877760773 | 8.131838956e-22 | 1.313736164 | 0.9757291561 | 25.29942065 | 32.79906481 | 28811.79303 | 21852.45998 | 0.7584553992 | 0.5588255004 | -1.113578987e-11 | 1.000000004 |

Energy decomposition (both electric terms retained):
| w+ | Qhat | Igrad | Ipot | Ikin | IE box | IE tail | Gauss ratio | virial without tail |
|---|---|---|---|---|---|---|---|---|
| 0.75 | 82.09974241 | 20.1590192 | 23.50845448 | 29.94848962 | 0.8006008219 | 0.03831295851 | 1 | -0.03831295927 |
| 0.8 | 65.06502755 | 14.35900166 | 20.89173514 | 25.50409804 | 0.4978495647 | 0.02406341917 | 1 | -0.02406342002 |
| 0.85 | 52.63305761 | 9.773960777 | 18.89258429 | 22.04133208 | 0.3119710728 | 0.01574632826 | 1 | -0.0157463294 |
| 0.9 | 43.23483854 | 6.068911029 | 17.29804319 | 19.25368162 | 0.1913706976 | 0.01062502066 | 1 | -0.01062502117 |
| 0.93 | 38.71721886 | 4.172931536 | 16.51459312 | 17.85660206 | 0.1383841037 | 0.008520604502 | 1 | -0.008520604661 |
| 0.95 | 36.20577473 | 3.019459873 | 16.11387279 | 17.08166763 | 0.1086243086 | 0.007451055359 | 1 | -0.007451055403 |
| 0.97 | 34.40648112 | 1.935853173 | 15.98254229 | 16.59816836 | 0.08224611155 | 0.006728877412 | 1 | -0.006728878044 |
| 0.98 | 34.18811645 | 1.410230451 | 16.23091048 | 16.67539242 | 0.07014090478 | 0.006643737267 | 0.9999999999 | -0.006643737617 |
| 0.99 | 35.67157819 | 0.8797441491 | 17.31996089 | 17.59109781 | 0.06173070019 | 0.004602694003 | 1 | -0.004602694012 |
| 0.7271643454 | 92.10574017 | 23.35020538 | 25.00369593 | 32.43664401 | 1.017606473 | 0.03375464417 | 1 | -0.0337546456 |
| 0.6797185999 | 119.6489777 | 31.50091688 | 29.0097299 | 38.93314438 | 1.673712361 | 0.05696106819 | 1 | -0.05696107013 |
| 0.6339253893 | 159.9692897 | 42.22969484 | 34.65587603 | 47.7465129 | 2.855964174 | 0.1018200658 | 1 | -0.1018200683 |
| 0.5916381385 | 219.4100942 | 56.37383376 | 42.63123396 | 59.68092289 | 5.033220858 | 0.1915461151 | 1 | -0.1915461185 |
| 0.5544514635 | 307.7883642 | 75.12147952 | 53.95445591 | 75.82899638 | 9.120924773 | 0.3769333248 | 1 | -0.3769333295 |
| 0.52357035 | 442.4568214 | 100.4878996 | 70.44488548 | 97.99695981 | 17.05274033 | 0.7789362768 | 1 | -0.7789362843 |
| 0.5002810339 | 660.96928 | 136.7243685 | 96.18458674 | 129.9714657 | 33.62543987 | 1.738291837 | 1 | -1.738291847 |
| 0.4878897521 | 1079.016301 | 196.485532 | 144.2499354 | 183.0074201 | 75.58057008 | 4.632507723 | 1 | -4.632507734 |
| 0.4876103899 | 1170.379437 | 208.4452385 | 154.7244034 | 193.6369309 | 86.25744258 | 5.450213389 | 1 | -5.450213403 |
| 0.5061598762 | 2306.091414 | 338.9157956 | 287.8957495 | 309.4887858 | 252.9768075 | 21.1598789 | 1 | -21.15987893 |
| 0.5476616124 | 3892.990981 | 492.2397177 | 487.9162743 | 444.9838408 | 560.7356818 | 60.30133617 | 1 | -60.30133621 |
| 0.5997671779 | 5926.86083 | 667.1810698 | 769.2135959 | 598.7267802 | 1038.872922 | 139.768595 | 1 | -139.7685951 |
| 0.6570803664 | 8402.802287 | 864.1889546 | 1146.204995 | 771.0728681 | 1708.648664 | 280.9366699 | 1 | -280.93667 |
| 0.7171773301 | 11318.13199 | 1084.062589 | 1633.34016 | 962.7646131 | 2586.095078 | 509.6941499 | 1 | -509.69415 |
| 0.7788827697 | 14670.97356 | 1327.442995 | 2244.956983 | 1174.414843 | 3682.666754 | 856.4026628 | 1 | -856.402663 |
| 0.8415725944 | 18459.30816 | 1594.72578 | 2995.17404 | 1406.411986 | 5005.226456 | 1355.785485 | 1 | -1355.785485 |
| 0.9048869425 | 22680.7502 | 1886.104341 | 3897.855089 | 1658.956127 | 6556.003286 | 2046.79794 | 1 | -2046.797941 |
| 0.9686047195 | 27332.67188 | 2201.635259 | 4966.626355 | 1932.118416 | 8332.642287 | 2972.516788 | 1 | -2972.516788 |
| 0.9877760773 | 28811.79303 | 2301.002014 | 5321.65802 | 2018.088064 | 8908.771668 | 3302.940216 | 1 | -3302.940216 |

### Turns of the connected charged family
| turn | eta | w+ | alpha | f+(0) | Qhat | Ehat | fEM |
|---|---|---|---|---|---|---|---|
| primary_frequency_minimum | 1 | 0.6362382269 | 0.01 | 1.995642853 | 1022.010639 | 724.5558574 | 0.1305772943 |
| secondary_frequency_minimum | 2 | 0.4876100009 | 0.01 | 1.563994985 | 1174.06243 | 650.3100932 | 0.1417517626 |
| primary_alpha_maximum | 1 | 0.75 | 0.01961877771 | 1.647277395 | 523.8382068 | 432.7083379 | 0.1287754367 |

The frequency minima are folds of the connected charged solution curve. The coupling maximum is local to the connected nodeless family at w+=0.75; it is not a universal no-solution theorem. The arc continuation ends at its declared sampled upper frequency, not at a proved existence endpoint.

### Intermediate charge and charge conjugation
| w+ | w- | Qhat+ | Qhat- | fEM | Ehat |
|---|---|---|---|---|---|
| 0.75 | 0.7346676757 | 96.32380787 | 68.23488867 | 0.0007112563505 | 149.5329003 |
| 0.75 | 0.7022342447 | 133.2914344 | 45.21006699 | 0.006461951886 | 160.716215 |
| 0.75 | 0.6660694018 | 175.8242266 | 19.45444404 | 0.01850141705 | 174.9957851 |

Conjugation: `{"max_profile_difference": 2.0950088412963197e-06, "energy_difference": -1.0349197054893011e-09, "Qp_minus_Qm_partner": 1.310894504058524e-09}`.

| preparation | parameter | first-law ratio |
|---|---|---|
| charged w=0.6362495718780252 | fplus0 | 1.000000003 |
| partial w=0.75 | fminus0/fplus0 | 1.000000002 |
| partial w=0.75 | fminus0/fplus0 | 1.000000001 |
| partial w=0.75 | fminus0/fplus0 | 0.9999999984 |
| charged w=0.48761038992111005 | fplus0 | 1.00000001 |

### Box convergence and non-telescoping stress closure
| kind | R | Ehat | Qhat | u0 | f+(0) | IE box | IE tail | virial full | virial no tail |
|---|---|---|---|---|---|---|---|---|---|
| neutral | 35 | 144.8039828 | 158.3652508 | 0.1030781274 | 0.8978605025 | 1.013790307e-35 | 0 | -1.388997362e-09 | -1.388997362e-09 |
| neutral | 50 | 144.8039828 | 158.3652508 | 0.1030781274 | 0.8978605025 | 8.710282346e-37 | 0 | -7.283631476e-10 | -7.283631476e-10 |
| neutral | 70 | 144.8039828 | 158.3652508 | 0.1030781274 | 0.8978605025 | 8.118014616e-34 | 0 | -1.098243274e-09 | -1.098243274e-09 |
| charged | 35 | 186.882627 | 208.5998363 | 0.05528269255 | 1.369086921 | 5.210573291 | 0.4946750683 | -1.357193469e-09 | -0.4946750696 |
| charged | 50 | 186.882627 | 208.5998363 | 0.05528269256 | 1.369086921 | 5.358975812 | 0.3462725478 | -1.140676886e-09 | -0.3462725489 |
| charged | 70 | 186.882627 | 208.5998363 | 0.05528269255 | 1.369086921 | 5.457910825 | 0.2473375341 | -1.616655254e-09 | -0.2473375357 |

| source | direct stress divergence max | trace integral | surface stress | tail from flux | tail from charge |
|---|---|---|---|---|---|
| _scratch/path_b_b1/seed.json | 3.126321277e-07 | -7.283554405e-10 | 9.786179712e-26 | 1.027961387e-33 | 1.60705424e-33 |
| _scratch/path_b_b1/charged_up.json | 6.166251493e-07 | -0.2473375352 | -0.2473375342 | 0.2473375342 | 0.2473375341 |

### Independent finite-difference Newton convergence
| kind | w | N | R | max du | max df | max da | relative dE | relative dQ | Newton residual |
|---|---|---|---|---|---|---|---|---|---|
| neutral | 0.75 | 256 | 50 | 0.0009003836171 | 0.001509623311 | 4.334914689e-18 | -0.002092764643 | -0.002020658048 | 1.065814104e-14 |
| charged | 0.75 | 256 | 50 | 0.0009304854202 | 0.001032064236 | 6.263475787e-05 | -0.001886968909 | -0.001798817621 | 1.487698853e-14 |
| neutral | 0.75 | 512 | 50 | 0.0002261090526 | 0.0003824384144 | 4.343050931e-18 | -0.0005249432162 | -0.0005069036849 | 3.23019389e-13 |
| charged | 0.75 | 512 | 50 | 0.0002335513186 | 0.0002624780535 | 1.572107045e-05 | -0.0004734210981 | -0.0004513457376 | 2.28317365e-13 |
| neutral | 0.75 | 1024 | 50 | 5.711452979e-05 | 9.861307094e-05 | 4.345094611e-18 | -0.000131473818 | -0.0001269587258 | 2.621236561e-13 |
| charged | 0.75 | 1024 | 50 | 6.006276186e-05 | 6.82299749e-05 | 3.978890778e-06 | -0.0001185761483 | -0.0001130495687 | 3.878009025e-13 |
| charged | 0.75 | 256 | 70 | 0.00181663936 | 0.002009700231 | 0.0001226224319 | -0.003700089462 | -0.003526823869 | 5.551115123e-15 |
| neutral | 0.75 | 256 | 70 | 0.001143570703 | 0.002069152246 | 2.430461886e-17 | -0.00340682996 | -0.003351984429 | 6.189487935e-15 |
| neutral | 0.75 | 256 | 70 | 0.001143570703 | 0.002069152246 | 2.430461886e-17 | -0.00340682996 | -0.003351984429 | 6.189487935e-15 |
| charged | 0.75 | 256 | 70 | 0.001151045876 | 0.001893049667 | 4.050265396e-05 | -0.003233776116 | -0.003153874887 | 5.412337245e-15 |

### Full discrete spherical spectra
All eigenvalues are retained in the result data. This table reports the lowest nonzero squared frequency, the number of resolved negative and complex squared frequencies, and the actual phase-kernel residual; positive finite-box continuum modes are not called bound modes. Opposite-species laboratory frequencies are listed separately.

| eta | w | N | R | channel | dQ/dw | lowest nonzero Omega2 | negative count | complex count | phase residual |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.75 | 192 | 35 | symmetric | -789.9984752 | 0.06400216463 | 0 | 0 | 1.976196984e-14 |
| 1 | 0.75 | 192 | 35 | antisymmetric | -789.9984752 | 0.06464475926 | 0 | 0 | 1.976196984e-14 |
| 1 | 0.75 | 192 | 35 | breathing | -1487.763649 | 0.06935130763 | 0 | 0 | 2.042810365e-14 |
| 1 | 0.99 | 256 | 70 | symmetric | 2485.133221 | -0.0006627907439 | 1 | 0 | 1.268762873e-12 |
| 1 | 0.99 | 256 | 70 | antisymmetric | 2485.133221 | 0.0001310352532 | 0 | 0 | 1.268762873e-12 |
| 1 | 0.95 | 256 | 35 | symmetric | -55.75319641 | 0.0006872381819 | 0 | 0 | 2.934319454e-13 |
| 1 | 0.95 | 256 | 35 | antisymmetric | -55.75319641 | 0.003086936474 | 0 | 0 | 2.934319454e-13 |
| 1 | 0.95 | 256 | 35 | breathing | -122.0688314 | 0.001754905294 | 0 | 0 | 2.987610159e-13 |
| 1 | 0.95 | 256 | 50 | symmetric | -55.75319641 | 0.0006807593099 | 0 | 0 | 4.819811217e-12 |
| 1 | 0.95 | 256 | 50 | antisymmetric | -55.75319641 | 0.002753313102 | 0 | 0 | 4.819811217e-12 |
| 1 | 0.95 | 256 | 50 | breathing | -122.0688314 | 0.001748544383 | 0 | 0 | 5.010880599e-12 |
| 1 | 0.95 | 256 | 70 | symmetric | -55.75319641 | 0.0006686572578 | 0 | 0 | 5.551115123e-15 |
| 1 | 0.95 | 256 | 70 | antisymmetric | -55.75319641 | 0.002619529133 | 0 | 0 | 5.551115123e-15 |
| 1 | 0.95 | 256 | 70 | breathing | -122.0688314 | 0.00173946983 | 0 | 0 | 8.770761895e-15 |
| 1 | 0.95 | 512 | 35 | symmetric | -55.75319641 | 0.0006917963449 | 0 | 0 | 9.703349235e-14 |
| 1 | 0.95 | 512 | 35 | antisymmetric | -55.75319641 | 0.003087026182 | 0 | 0 | 9.703349235e-14 |
| 1 | 0.95 | 512 | 35 | breathing | -122.0688314 | 0.001758346905 | 0 | 0 | 9.758860386e-14 |
| 1 | 0.95 | 512 | 50 | symmetric | -55.75319641 | 0.0006900969155 | 0 | 0 | 6.283862319e-14 |
| 1 | 0.95 | 512 | 50 | antisymmetric | -55.75319641 | 0.002753363381 | 0 | 0 | 6.283862319e-14 |
| 1 | 0.95 | 512 | 50 | breathing | -122.0688314 | 0.001755553225 | 0 | 0 | 6.594724766e-14 |
| 1 | 0.95 | 512 | 70 | symmetric | -55.75319641 | 0.0006871030596 | 0 | 0 | 2.938760346e-13 |
| 1 | 0.95 | 512 | 70 | antisymmetric | -55.75319641 | 0.002619560493 | 0 | 0 | 2.938760346e-13 |
| 1 | 0.95 | 512 | 70 | breathing | -122.0688314 | 0.001753279124 | 0 | 0 | 3.012035066e-13 |
| 1 | 0.99 | 256 | 70 | symmetric | 2485.133221 | -0.0006627907439 | 1 | 0 | 1.268762873e-12 |
| 1 | 0.99 | 256 | 70 | antisymmetric | 2485.133221 | 0.0001310352532 | 0 | 0 | 1.268762873e-12 |
| 1 | 0.99 | 256 | 110 | symmetric | 2485.133221 | -0.0006735109066 | 1 | 0 | 2.109423747e-15 |
| 1 | 0.99 | 256 | 110 | antisymmetric | 2485.133221 | 0.0001105332215 | 0 | 0 | 2.109423747e-15 |
| 1 | 0.99 | 512 | 70 | symmetric | 2485.133221 | -0.0006574483528 | 1 | 0 | 1.998401444e-14 |
| 1 | 0.99 | 512 | 70 | antisymmetric | 2485.133221 | 0.0001310427808 | 0 | 0 | 1.998401444e-14 |
| 1 | 0.99 | 512 | 110 | symmetric | 2485.133221 | -0.0006600685911 | 1 | 0 | 1.913469383e-13 |
| 1 | 0.99 | 512 | 110 | antisymmetric | 2485.133221 | 0.0001105368574 | 0 | 0 | 1.913469383e-13 |
| 1 | 0.75 | 256 | 50 | symmetric | -789.9984752 | 0.06327244969 | 0 | 0 | 1.998401444e-14 |
| 1 | 0.75 | 256 | 50 | antisymmetric | -789.9984752 | 0.06352771356 | 0 | 0 | 1.998401444e-14 |
| 1 | 0.75 | 256 | 50 | breathing | -1487.763649 | 0.06680635906 | 0 | 0 | 1.765254609e-14 |
| 1 | 0.75 | 512 | 50 | symmetric | -789.9984752 | 0.06327295876 | 0 | 0 | 7.416289804e-14 |
| 1 | 0.75 | 512 | 50 | antisymmetric | -789.9984752 | 0.06352791668 | 0 | 0 | 7.416289804e-14 |
| 1 | 0.75 | 512 | 50 | breathing | -1487.763649 | 0.06681045417 | 0 | 0 | 1.376676551e-13 |
| 1 | 0.75 | 1024 | 50 | symmetric | -789.9984752 | 0.06327308488 | 0 | 0 | 5.427880367e-13 |
| 1 | 0.75 | 1024 | 50 | antisymmetric | -789.9984752 | 0.06352796751 | 0 | 0 | 5.427880367e-13 |
| 1 | 0.75 | 1024 | 50 | breathing | -1487.763649 | 0.06681148209 | 0 | 0 | 5.212497101e-13 |
| 1 | 0.2 | 256 | 70 | symmetric | -608790.1433 | 0.01657546592 | 0 | 0 | 2.551292511e-13 |
| 1 | 0.2 | 256 | 70 | antisymmetric | -608790.1433 | 0.1504212677 | 0 | 0 | 2.551292511e-13 |
| 1 | 0.2 | 512 | 70 | symmetric | -608790.1433 | 0.01659147707 | 0 | 0 | 9.258149802e-13 |
| 1 | 0.2 | 512 | 70 | antisymmetric | -608790.1433 | 0.1504880625 | 0 | 0 | 9.258149802e-13 |
| 1 | 0.95 | 1024 | 50 | symmetric | -55.75319641 | 0.0006924277215 | 0 | 0 | 2.645661468e-13 |
| 1 | 0.95 | 1024 | 50 | antisymmetric | -55.75319641 | 0.002753375979 | 0 | 0 | 2.645661468e-13 |
| 1 | 0.95 | 1024 | 50 | breathing | -122.0688314 | 0.001757306088 | 0 | 0 | 2.274846977e-13 |
| 1 | 0.99 | 1024 | 110 | symmetric | 2485.133221 | -0.0006567713577 | 1 | 0 | 3.641531521e-14 |
| 1 | 0.99 | 1024 | 110 | antisymmetric | 2485.133221 | 0.0001105377642 | 0 | 0 | 3.641531521e-14 |
| 1 | 0.9924107392 | 512 | 70 | breathing | 36708.23577 | 0.02586504795 | 0 | 0 | 2.320033055e-12 |
| 2 | 0.9877760773 | 512 | 70 | breathing | 78112.27832 | 0.007791752307 | 0 | 0 | 1.049937914e-12 |
| 1 | 0.6486917124 | 256 | 70 | breathing | 32628.19542 | 0.06588992857 | 0 | 0 | 4.718447855e-14 |
| 1 | 0.6695562817 | 256 | 70 | breathing | 26505.28052 | 0.05741117531 | 0 | 0 | 3.075317778e-14 |
| 1 | 0.6969190653 | 256 | 70 | breathing | 25231.13847 | 0.05064981126 | 0 | 0 | 4.485301019e-14 |
| 1 | 0.7287253589 | 256 | 70 | breathing | 25523.57175 | 0.04520869233 | 0 | 0 | 6.483702464e-14 |
| 1 | 0.7635774249 | 256 | 70 | breathing | 26528.15879 | 0.04077091967 | 0 | 0 | 6.472600234e-14 |
| 1 | 0.8005361581 | 256 | 70 | breathing | 27918.26333 | 0.03709976004 | 0 | 0 | 1.065814104e-13 |
| 1 | 0.8389710446 | 256 | 70 | breathing | 29539.89656 | 0.03402116953 | 0 | 0 | 5.123679259e-14 |
| 1 | 0.8784550583 | 256 | 70 | breathing | 31310.23196 | 0.03140696737 | 0 | 0 | 1.059152765e-13 |
| 1 | 0.9186945786 | 256 | 70 | breathing | 33180.54364 | 0.02916185753 | 0 | 0 | 8.038014698e-14 |
| 1 | 0.9594838543 | 256 | 70 | breathing | 35120.25925 | 0.02721408581 | 0 | 0 | 9.758860386e-14 |
| 1 | 0.9924107392 | 256 | 70 | breathing | 36708.23577 | 0.02583269331 | 0 | 0 | 9.056644323e-14 |
| 2 | 0.4876103899 | 256 | 70 | breathing | -4727428.626 | 0.04022885317 | 0 | 0 | 3.841371665e-14 |
| 2 | 0.5061598762 | 256 | 70 | breathing | 41283.04771 | 0.02850807788 | 0 | 0 | 5.212497101e-14 |
| 2 | 0.5476616124 | 256 | 70 | breathing | 37661.98472 | 0.02190339717 | 0 | 0 | 7.691230985e-11 |
| 2 | 0.5997671779 | 256 | 70 | breathing | 40803.41955 | 0.01766888723 | 0 | 0 | 7.334638452e-11 |
| 2 | 0.6570803664 | 256 | 70 | breathing | 45716.87678 | 0.01476176339 | 0 | 0 | 8.511585881e-11 |
| 2 | 0.7171773301 | 256 | 70 | breathing | 51352.03545 | 0.01265540016 | 0 | 0 | 1.0072293e-10 |
| 2 | 0.7788827697 | 256 | 70 | breathing | 57342.86526 | 0.01106383255 | 0 | 0 | 1.2040835e-10 |
| 2 | 0.8415725944 | 256 | 70 | breathing | 63528.1892 | 0.009820679907 | 0 | 0 | 1.416682882e-10 |
| 2 | 0.9048869425 | 256 | 70 | breathing | 69826.61911 | 0.008823213128 | 0 | 0 | 1.680116601e-10 |
| 2 | 0.9686047195 | 256 | 70 | breathing | 76193.24136 | 0.008004754341 | 0 | 0 | 1.96151706e-10 |
| 2 | 0.9877760773 | 256 | 70 | breathing | 78112.27832 | 0.007786968694 | 0 | 0 | 2.04970263e-10 |
| 1 | 0.7 | 256 | 70 | symmetric | -1132.836058 | 0.08949533237 | 0 | 0 | 1.276756478e-14 |
| 1 | 0.7 | 256 | 70 | antisymmetric | -1132.836058 | 0.09056217485 | 0 | 0 | 1.276756478e-14 |
| 1 | 0.65 | 256 | 70 | symmetric | -1656.962315 | 0.1082415737 | 0 | 0 | 2.164934898e-14 |
| 1 | 0.65 | 256 | 70 | antisymmetric | -1656.962315 | 0.1226775366 | 0 | 0 | 2.164934898e-14 |
| 1 | 0.6 | 256 | 70 | symmetric | -2486.746044 | 0.1115430893 | 0 | 0 | 1.465494393e-14 |
| 1 | 0.6 | 256 | 70 | antisymmetric | -2486.746044 | 0.1522774525 | 0 | 0 | 1.465494393e-14 |
| 1 | 0.55 | 256 | 70 | symmetric | -3854.737307 | 0.1044899506 | 0 | 0 | 2.053912596e-14 |
| 1 | 0.55 | 256 | 70 | antisymmetric | -3854.737307 | 0.1704475083 | 0 | 0 | 2.053912596e-14 |
| 1 | 0.5 | 256 | 70 | symmetric | -6219.478363 | 0.09224710839 | 0 | 0 | 2.775557562e-14 |
| 1 | 0.5 | 256 | 70 | antisymmetric | -6219.478363 | 0.1770312317 | 0 | 0 | 2.775557562e-14 |
| 1 | 0.45 | 256 | 70 | symmetric | -10543.71169 | 0.0779412626 | 0 | 0 | 6.084022175e-14 |
| 1 | 0.45 | 256 | 70 | antisymmetric | -10543.71169 | 0.1744737035 | 0 | 0 | 6.084022175e-14 |
| 1 | 0.4 | 256 | 70 | symmetric | -19011.50258 | 0.06332923361 | 0 | 0 | 6.639133687e-14 |
| 1 | 0.4 | 256 | 70 | antisymmetric | -19011.50258 | 0.1665867575 | 0 | 0 | 6.639133687e-14 |
| 1 | 0.35 | 256 | 70 | symmetric | -37078.81769 | 0.04941067691 | 0 | 0 | 5.462297281e-14 |
| 1 | 0.35 | 256 | 70 | antisymmetric | -37078.81769 | 0.1576774535 | 0 | 0 | 5.462297281e-14 |
| 1 | 0.3 | 256 | 70 | symmetric | -80157.48173 | 0.03676973791 | 0 | 0 | 9.503509091e-14 |
| 1 | 0.3 | 256 | 70 | antisymmetric | -80157.48173 | 0.1517763102 | 0 | 0 | 9.503509091e-14 |
| 1 | 0.25 | 256 | 70 | symmetric | -199478.1864 | 0.02575488293 | 0 | 0 | 1.552091788e-13 |
| 1 | 0.25 | 256 | 70 | antisymmetric | -199478.1864 | 0.1509367653 | 0 | 0 | 1.552091788e-13 |
| 1 | 0.2 | 256 | 70 | symmetric | -608790.1433 | 0.01657546592 | 0 | 0 | 2.551292511e-13 |
| 1 | 0.2 | 256 | 70 | antisymmetric | -608790.1433 | 0.1504212677 | 0 | 0 | 2.551292511e-13 |
| 1 | 0.8 | 256 | 70 | symmetric | -558.1291435 | 0.04036502303 | 0 | 0 | 1.021405183e-14 |
| 1 | 0.8 | 256 | 70 | antisymmetric | -558.1291435 | 0.04043025514 | 0 | 0 | 1.021405183e-14 |
| 1 | 0.85 | 256 | 70 | symmetric | -393.5344505 | 0.0227418703 | 0 | 0 | 6.883382753e-15 |
| 1 | 0.85 | 256 | 70 | antisymmetric | -393.5344505 | 0.0228310742 | 0 | 0 | 6.883382753e-15 |
| 1 | 0.9 | 256 | 70 | symmetric | -259.3506402 | 0.009806692261 | 0 | 0 | 9.214851104e-15 |
| 1 | 0.9 | 256 | 70 | antisymmetric | -259.3506402 | 0.01022686253 | 0 | 0 | 9.214851104e-15 |
| 1 | 0.93 | 256 | 70 | symmetric | -163.9111279 | 0.003711351846 | 0 | 0 | 6.77236045e-15 |
| 1 | 0.93 | 256 | 70 | antisymmetric | -163.9111279 | 0.005062817326 | 0 | 0 | 6.77236045e-15 |
| 1 | 0.95 | 256 | 70 | symmetric | -55.75319641 | 0.0006686572578 | 0 | 0 | 5.551115123e-15 |
| 1 | 0.95 | 256 | 70 | antisymmetric | -55.75319641 | 0.002619529133 | 0 | 0 | 5.551115123e-15 |
| 1 | 0.97 | 256 | 70 | symmetric | 222.9656236 | -0.0009658242795 | 1 | 0 | 5.773159728e-15 |
| 1 | 0.97 | 256 | 70 | antisymmetric | 222.9656236 | 0.0009756631791 | 0 | 0 | 5.773159728e-15 |
| 1 | 0.98 | 256 | 70 | symmetric | 658.2619685 | -0.00107763765 | 1 | 0 | 9.660827693e-12 |
| 1 | 0.98 | 256 | 70 | antisymmetric | 658.2619685 | 0.0004534445351 | 0 | 0 | 9.660827693e-12 |
| 1 | 0.99 | 256 | 70 | symmetric | 2485.133221 | -0.0006627907439 | 1 | 0 | 1.268762873e-12 |
| 1 | 0.99 | 256 | 70 | antisymmetric | 2485.133221 | 0.0001310352532 | 0 | 0 | 1.268762873e-12 |
| 1 | 0.75 | 256 | 70 | breathing | -1487.763649 | 0.06526888395 | 0 | 0 | 6.994405055e-15 |
| 1 | 0.8 | 256 | 70 | breathing | -876.2462275 | 0.04177111786 | 0 | 0 | 8.659739592e-15 |
| 1 | 0.85 | 256 | 70 | breathing | -554.3123915 | 0.02361505333 | 0 | 0 | 1.165734176e-14 |
| 1 | 0.9 | 256 | 70 | breathing | -347.6254972 | 0.010640017 | 0 | 0 | 7.327471963e-15 |
| 1 | 0.93 | 256 | 70 | breathing | -231.1609957 | 0.005148248487 | 0 | 0 | 7.105427358e-15 |
| 1 | 0.95 | 256 | 70 | breathing | -122.0688314 | 0.00173946983 | 0 | 0 | 8.770761895e-15 |
| 1 | 0.97 | 256 | 70 | breathing | 108.8501689 | -0.0007150372975 | 1 | 0 | 4.440892099e-15 |
| 1 | 0.98 | 256 | 70 | breathing | 404.414649 | -0.001299535576 | 1 | 0 | 1.675692918e-11 |
| 1 | 0.99 | 256 | 70 | breathing | 1277.721669 | -0.001318669422 | 1 | 0 | 4.593214697e-12 |
| 1 | 0.7412277103 | 256 | 70 | breathing | -1654.045076 | 0.06996379777 | 0 | 0 | 1.187938636e-14 |
| 1 | 0.7142481806 | 256 | 70 | breathing | -2383.99777 | 0.08553554955 | 0 | 0 | 1.698641228e-14 |
| 1 | 0.6899820485 | 256 | 70 | breathing | -3590.833047 | 0.1011072562 | 0 | 0 | 1.865174681e-14 |
| 1 | 0.6691073772 | 256 | 70 | breathing | -5784.202929 | 0.1035180495 | 0 | 0 | 2.464695115e-14 |
| 1 | 0.6523338899 | 256 | 70 | breathing | -10530.52332 | 0.09881120183 | 0 | 0 | 3.408384686e-14 |
| 1 | 0.6406869161 | 256 | 70 | breathing | -26005.87757 | 0.09094746125 | 0 | 0 | 1.976196984e-14 |
| 1 | 0.6362495719 | 256 | 70 | breathing | 692667.6794 | 0.07974413111 | 0 | 0 | 4.252154184e-14 |
| 1 | 0.6454736477 | 256 | 70 | breathing | 35580.69982 | 0.06787241612 | 0 | 0 | 4.440892099e-14 |
| 2 | 0.75 | 256 | 70 | symmetric | -329.0251438 | 0.05439016977 | 0 | 0 | 4.662936703e-15 |
| 2 | 0.75 | 256 | 70 | antisymmetric | -329.0251438 | 0.06093216676 | 0 | 0 | 4.662936703e-15 |
| 2 | 0.7 | 256 | 70 | symmetric | -450.9832641 | 0.070787304 | 0 | 0 | 7.993605777e-15 |
| 2 | 0.7 | 256 | 70 | antisymmetric | -450.9832641 | 0.082550396 | 0 | 0 | 7.993605777e-15 |
| 2 | 0.65 | 256 | 70 | symmetric | -637.0225277 | 0.08118097198 | 0 | 0 | 1.132427485e-14 |
| 2 | 0.65 | 256 | 70 | antisymmetric | -637.0225277 | 0.1028106047 | 0 | 0 | 1.132427485e-14 |
| 2 | 0.6 | 256 | 70 | symmetric | -928.4740247 | 0.08354019204 | 0 | 0 | 1.054711873e-14 |
| 2 | 0.6 | 256 | 70 | antisymmetric | -928.4740247 | 0.1196439656 | 0 | 0 | 1.054711873e-14 |
| 2 | 0.55 | 256 | 70 | symmetric | -1400.40471 | 0.07953926208 | 0 | 0 | 1.409983241e-14 |
| 2 | 0.55 | 256 | 70 | antisymmetric | -1400.40471 | 0.1312054113 | 0 | 0 | 1.409983241e-14 |
| 2 | 0.5 | 256 | 70 | symmetric | -2197.570242 | 0.07175989516 | 0 | 0 | 1.443289932e-14 |
| 2 | 0.5 | 256 | 70 | antisymmetric | -2197.570242 | 0.1362346489 | 0 | 0 | 1.443289932e-14 |
| 2 | 0.45 | 256 | 70 | symmetric | -3618.588293 | 0.06209030799 | 0 | 0 | 2.153832668e-14 |
| 2 | 0.45 | 256 | 70 | antisymmetric | -3618.588293 | 0.1344165361 | 0 | 0 | 2.153832668e-14 |
| 2 | 0.4 | 256 | 70 | symmetric | -6328.873872 | 0.05171197374 | 0 | 0 | 3.430589146e-14 |
| 2 | 0.4 | 256 | 70 | antisymmetric | -6328.873872 | 0.1265906155 | 0 | 0 | 3.430589146e-14 |
| 2 | 0.35 | 256 | 70 | symmetric | -11958.35597 | 0.04137178532 | 0 | 0 | 6.648959161e-12 |
| 2 | 0.35 | 256 | 70 | antisymmetric | -11958.35597 | 0.1147178401 | 0 | 0 | 6.648959161e-12 |
| 2 | 0.3 | 256 | 70 | symmetric | -25016.93761 | 0.0315724093 | 0 | 0 | 5.066669306e-12 |
| 2 | 0.3 | 256 | 70 | antisymmetric | -25016.93761 | 0.1016392007 | 0 | 0 | 5.066669306e-12 |
| 2 | 0.25 | 256 | 70 | symmetric | -60179.23726 | 0.02267693155 | 0 | 0 | 3.81844556e-12 |
| 2 | 0.25 | 256 | 70 | antisymmetric | -60179.23726 | 0.09071912137 | 0 | 0 | 3.81844556e-12 |
| 2 | 0.2 | 256 | 70 | symmetric | -177331.8903 | 0.01496431704 | 0 | 0 | 2.825933931e-12 |
| 2 | 0.2 | 256 | 70 | antisymmetric | -177331.8903 | 0.08494513385 | 0 | 0 | 2.825933931e-12 |
| 2 | 0.75 | 256 | 70 | symmetric | -329.0251438 | 0.05439016977 | 0 | 0 | 4.662936703e-15 |
| 2 | 0.75 | 256 | 70 | antisymmetric | -329.0251438 | 0.06093216676 | 0 | 0 | 4.662936703e-15 |
| 2 | 0.8 | 256 | 70 | symmetric | -247.2064287 | 0.03653897111 | 0 | 0 | 6.494804694e-15 |
| 2 | 0.8 | 256 | 70 | antisymmetric | -247.2064287 | 0.04010853156 | 0 | 0 | 6.494804694e-15 |
| 2 | 0.85 | 256 | 70 | symmetric | -190.9318976 | 0.02074898306 | 0 | 0 | 5.773159728e-15 |
| 2 | 0.85 | 256 | 70 | antisymmetric | -190.9318976 | 0.02275982707 | 0 | 0 | 5.773159728e-15 |
| 2 | 0.9 | 256 | 70 | symmetric | -149.8555944 | 0.00880491489 | 0 | 0 | 3.774758284e-15 |
| 2 | 0.9 | 256 | 70 | antisymmetric | -149.8555944 | 0.0102081285 | 0 | 0 | 3.774758284e-15 |
| 2 | 0.93 | 256 | 70 | symmetric | -126.4625852 | 0.003869972634 | 0 | 0 | 1.65225611e-11 |
| 2 | 0.93 | 256 | 70 | antisymmetric | -126.4625852 | 0.005055789573 | 0 | 0 | 1.65225611e-11 |
| 2 | 0.95 | 256 | 70 | symmetric | -104.0836636 | 0.001610658063 | 0 | 0 | 7.84428078e-12 |
| 2 | 0.95 | 256 | 70 | antisymmetric | -104.0836636 | 0.002616659608 | 0 | 0 | 7.84428078e-12 |
| 2 | 0.97 | 256 | 70 | symmetric | -48.97153824 | 0.0002431831188 | 0 | 0 | 2.114364239e-12 |
| 2 | 0.97 | 256 | 70 | antisymmetric | -48.97153824 | 0.0009749443509 | 0 | 0 | 2.114364239e-12 |
| 2 | 0.98 | 256 | 70 | symmetric | 40.05041409 | -8.370103277e-05 | 1 | 0 | 6.847855616e-13 |
| 2 | 0.98 | 256 | 70 | antisymmetric | 40.05041409 | 0.000453136201 | 0 | 0 | 6.847855616e-13 |
| 2 | 0.99 | 256 | 70 | symmetric | 431.9366869 | -0.0001581859095 | 1 | 0 | 8.643086247e-14 |
| 2 | 0.99 | 256 | 70 | antisymmetric | 431.9366869 | 0.0001305911273 | 0 | 0 | 8.643086247e-14 |
| 2 | 0.75 | 256 | 70 | breathing | -402.506255 | 0.05730388419 | 0 | 0 | 7.105427358e-15 |
| 2 | 0.8 | 256 | 70 | breathing | -287.8635688 | 0.03869825884 | 0 | 0 | 9.325873407e-15 |
| 2 | 0.85 | 256 | 70 | breathing | -214.5114571 | 0.02208007237 | 0 | 0 | 4.996003611e-15 |
| 2 | 0.9 | 256 | 70 | breathing | -163.9415624 | 0.00952551635 | 0 | 0 | 4.551914401e-15 |
| 2 | 0.93 | 256 | 70 | breathing | -136.7794149 | 0.004290776327 | 0 | 0 | 1.70148895e-11 |
| 2 | 0.95 | 256 | 70 | breathing | -112.4352783 | 0.001850284337 | 0 | 0 | 8.459677403e-12 |
| 2 | 0.97 | 256 | 70 | breathing | -56.85569871 | 0.0003228770608 | 0 | 0 | 2.473299343e-12 |
| 2 | 0.98 | 256 | 70 | breathing | 27.33503954 | -7.157535347e-05 | 1 | 0 | 8.726908085e-13 |
| 2 | 0.99 | 256 | 70 | breathing | 361.4233562 | -0.0002002490341 | 1 | 0 | 1.366129432e-13 |
| 2 | 0.7271643454 | 256 | 70 | breathing | -476.7406144 | 0.06530209167 | 0 | 0 | 7.105427358e-15 |
| 2 | 0.6797185999 | 256 | 70 | breathing | -704.6737608 | 0.07764250591 | 0 | 0 | 9.880984919e-15 |
| 2 | 0.6339253893 | 256 | 70 | breathing | -1096.243811 | 0.08134727726 | 0 | 0 | 1.099120794e-14 |
| 2 | 0.5916381385 | 256 | 70 | breathing | -1797.8396 | 0.07781835116 | 0 | 0 | 1.687538997e-14 |
| 2 | 0.5544514635 | 256 | 70 | breathing | -3145.805728 | 0.07039360866 | 0 | 0 | 1.720845688e-14 |
| 2 | 0.52357035 | 256 | 70 | breathing | -6117.57418 | 0.0613584904 | 0 | 0 | 1.720845688e-14 |
| 2 | 0.5002810339 | 256 | 70 | breathing | -15174.93594 | 0.05170536719 | 0 | 0 | 2.68673972e-14 |
| 2 | 0.4878897521 | 256 | 70 | breathing | -166120.4003 | 0.04136915323 | 0 | 0 | 1.846317543e-11 |
| 1 | 0.9924107392 | 512 | 35 | breathing | 36708.23577 | 0.02587315584 | 0 | 0 | 1.945332784e-12 |
| 1 | 0.9924107392 | 512 | 50 | breathing | 36708.23577 | 0.02587034393 | 0 | 0 | 8.389955397e-13 |
| 2 | 0.9877760773 | 512 | 35 | breathing | 78112.27832 | 0.01321037734 | 0 | 0 | 4.975436729e-12 |
| 2 | 0.9877760773 | 512 | 50 | breathing | 78112.27832 | 0.007792554627 | 0 | 0 | 1.575239938e-12 |

| eta | w | N | R | opposite: four smallest abs(Omega), signed | max abs(Im Omega) |
|---|---|---|---|---|---|
| 1 | 0.75 | 192 | 35 | [0.6390762691086259, -0.7500000000000194, 0.9840409527598978, 1.0010967924582301] | 5.087075016e-14 |
| 1 | 0.95 | 256 | 35 | [0.9150650231792299, -0.9499999999999624, 1.0013506659642177, -1.008875931980752] | 3.890403142e-14 |
| 1 | 0.95 | 256 | 50 | [0.9150837597315499, -0.9499999999988126, 0.9994660998378063, -1.0049452279765039] | 2.85915375e-14 |
| 1 | 0.95 | 256 | 70 | [0.9151190752297552, -0.9500000000000081, 0.9988937941181806, 1.0021620612262974] | 2.235262825e-14 |
| 1 | 0.95 | 512 | 35 | [0.9150515500392838, -0.9499999999999534, 1.0013475134340184, -1.0088801017987272] | 8.150014904e-14 |
| 1 | 0.95 | 512 | 50 | [0.9150562476874461, -0.9499999999999869, 0.9994603133899596, -1.0049507650499487] | 6.725240757e-14 |
| 1 | 0.95 | 512 | 70 | [0.9150650933534855, -0.9499999999998374, 0.998883921967484, 1.0021539544198887] | 4.955882663e-14 |
| 1 | 0.75 | 256 | 50 | [0.6390760196007984, -0.7500000000000001, 0.984023918713502, 0.9975099045366873] | 2.433738892e-14 |
| 1 | 0.75 | 512 | 50 | [0.6390773017248526, -0.750000000000106, 0.9840360111258069, 0.9975069963726105] | 6.943975834e-14 |
| 1 | 0.75 | 1024 | 50 | [0.6390775695150389, -0.7499999999996939, 0.9840389873565948, 0.997506259036768] | 1.291824164e-13 |
| 1 | 0.95 | 1024 | 50 | [0.915049344186898, -0.950000000000099, 0.9994588623340532, -1.004952153147127] | 1.394741427e-13 |
| 1 | 0.9924107392 | 512 | 70 | [-0.06466639094989328, 0.11468737004574595, -0.2519067788157669, 0.2836564381136853] | 4.104906683e-14 |
| 2 | 0.9877760773 | 512 | 70 | [0.01559085628850581, -0.07160716694671025, 0.10035900142828814, -0.16078415745110772] | 4.440892099e-14 |
| 1 | 0.6486917124 | 256 | 70 | [0.109572050378863, 0.48061835681635817, -0.6486917124045528, 0.7786935743561223] | 2.532812583e-14 |
| 1 | 0.6695562817 | 256 | 70 | [0.012229754929780467, 0.3600391164991418, 0.6566591540166303, -0.6695562816707366] | 2.099588741e-14 |
| 1 | 0.6969190653 | 256 | 70 | [-0.08056122928213856, 0.24612577055156976, 0.5329180703893613, -0.6969190653343627] | 1.952752269e-14 |
| 1 | 0.7287253589 | 256 | 70 | [0.13902829283287804, -0.16887154363619397, 0.41292983076079737, 0.6500842718406631] | 1.679061237e-14 |
| 1 | 0.7635774249 | 256 | 70 | [0.03834956470606, -0.25289090672526393, 0.29870586362484175, 0.5333095625643113] | 1.686237955e-14 |
| 1 | 0.8005361581 | 256 | 70 | [-0.05650829780817855, 0.19072064772577882, -0.3328957269060152, 0.41859642211761455] | 1.552708371e-14 |
| 1 | 0.8389710446 | 256 | 70 | [0.0887743575424115, -0.14618159413294537, 0.30821931251931806, -0.40921170046988764] | 1.956390675e-14 |
| 1 | 0.8784550583 | 256 | 70 | [-0.007602767364382517, 0.20290367570751905, -0.23127136178671923, 0.39804196812437365] | 2.309263891e-14 |
| 1 | 0.9186945786 | 256 | 70 | [-0.0989603222185247, 0.10268869175525755, 0.2925755669298407, -0.3123157858727382] | 1.707663485e-14 |
| 1 | 0.9594838543 | 256 | 70 | [0.00731552326303475, -0.1858411273004038, 0.19106453866302722, 0.36164023209828183] | 2.01448966e-14 |
| 1 | 0.9924107392 | 256 | 70 | [-0.06574749068202687, 0.11286361933423082, -0.2524602409152209, 0.28096238875556284] | 2.353273615e-14 |
| 2 | 0.4876103899 | 256 | 70 | [0.1684902397142764, 0.4801820864203673, -0.4876103899211065, 0.7355993220270458] | 1.908832677e-14 |
| 2 | 0.5061598762 | 256 | 70 | [0.0040388000362662204, 0.26728853467692587, 0.5019213375588528, -0.5061598761969426] | 1.572638313e-14 |
| 2 | 0.5476616124 | 256 | 70 | [0.09280721107798816, -0.13577615650811234, 0.29969351303436575, 0.4900126254104955] | 1.785574347e-14 |
| 2 | 0.5997671779 | 256 | 70 | [-0.057928248925763766, 0.12458627045819806, -0.26052126185701713, 0.29704555115318015] | 2.372837815e-14 |
| 2 | 0.6570803664 | 256 | 70 | [-0.02810586031501708, 0.1270037805180487, -0.1909244022254858, 0.2752392291511442] | 1.559504805e-14 |
| 2 | 0.7171773301 | 256 | 70 | [-0.023586141354246366, 0.11179692547755435, -0.16368336773020073, 0.2419689341890177] | 1.64220384e-14 |
| 2 | 0.7788827697 | 256 | 70 | [-0.03507357219221006, 0.0851968839669266, -0.15881958130791674, 0.20135900781135094] | 2.776837365e-14 |
| 2 | 0.8415725944 | 256 | 70 | [0.05084322756100958, -0.05743792647125851, 0.15581008016268794, -0.16847399900752258] | 1.686630012e-14 |
| 2 | 0.9048869425 | 256 | 70 | [0.01100069974116059, -0.08752672682716788, 0.1068078434206517, -0.1883124134686852] | 1.492853904e-14 |
| 2 | 0.9686047195 | 256 | 70 | [-0.032855153719679966, 0.05531308351669579, -0.12328834566152552, 0.1407019468051443] | 2.701118412e-14 |
| 2 | 0.9877760773 | 256 | 70 | [0.013896786154571112, -0.07290908597402003, 0.09823292151396679, -0.16174610754674731] | 2.006412972e-14 |
| 1 | 0.75 | 256 | 70 | [0.6390738665898492, -0.7499999999999883, 0.9840077022999334, 0.9966909041085508] | 2.322895062e-14 |
| 1 | 0.8 | 256 | 70 | [0.7175293690640946, -0.7999999999999926, 0.994372348014631, 0.9991337598096721] | 1.789491212e-14 |
| 1 | 0.85 | 256 | 70 | [0.787438179954247, -0.8499999999999862, 0.9971463814607333, 1.0006006802657064] | 1.854635583e-14 |
| 1 | 0.9 | 256 | 70 | [0.8525630782165832, -0.9000000000000159, 0.9982981759981707, 1.001531400074487] | 1.618766028e-14 |
| 1 | 0.93 | 256 | 70 | [0.890284439374144, -0.9300000000000389, 0.9987036875126335, 1.0019378395491292] | 1.970308516e-14 |
| 1 | 0.95 | 256 | 70 | [0.9151190752297552, -0.9500000000000081, 0.9988937941181806, 1.0021620612262974] | 2.235262825e-14 |
| 1 | 0.97 | 256 | 70 | [0.939856294611859, -0.9700000000000093, 0.9990056721688442, 1.0023432134768058] | 1.519037394e-14 |
| 1 | 0.98 | 256 | 70 | [0.9522242967823666, -0.9799999999965462, 0.9990052063172128, 1.0024013055907879] | 1.655628192e-14 |
| 1 | 0.99 | 256 | 70 | [0.9645366808310624, -0.9899999999991412, 0.9988958064342511, 1.002385889017596] | 1.927014594e-14 |
| 1 | 0.7412277103 | 256 | 70 | [0.6239263670381993, -0.741227710333451, 0.9800959658141309, 0.9960996201486093] | 1.562121934e-14 |
| 1 | 0.7142481806 | 256 | 70 | [0.5733428677080719, -0.7142481806020156, 0.9606807861225094, 0.9937302757264115] | 1.762843895e-14 |
| 1 | 0.6899820485 | 256 | 70 | [0.5201262977505953, -0.6899820485106736, 0.9292477876299404, 0.9903293515634648] | 2.30919881e-14 |
| 1 | 0.6691073772 | 256 | 70 | [0.4635506644759585, -0.6691073772199644, 0.8846721597687126, 0.9851758977848165] | 1.874341143e-14 |
| 1 | 0.6523338899 | 256 | 70 | [0.40211118679049895, -0.6523338898977059, 0.8259793230286041, 0.9766551181952894] | 3.014880456e-14 |
| 1 | 0.6406869161 | 256 | 70 | [0.3330107700503573, -0.6406869160620724, 0.7510003898811646, 0.9597507630117517] | 2.040296354e-14 |
| 1 | 0.6362495719 | 256 | 70 | [0.2399659631848239, -0.6362495718780297, 0.641250182879481, 0.9094844709301811] | 2.294641633e-14 |
| 1 | 0.6454736477 | 256 | 70 | [0.13002596581161277, 0.505992984457458, -0.6454736477172301, 0.8024548082200884] | 1.926338142e-14 |
| 2 | 0.75 | 256 | 70 | [0.7088381598679248, -0.7499999999999812, 0.9828165483887451, 0.9996010797865563] | 1.765741795e-14 |
| 2 | 0.8 | 256 | 70 | [0.7677154296079133, -0.8000000000000079, 0.994085643281729, 1.0003866335657468] | 2.086414502e-14 |
| 2 | 0.85 | 256 | 70 | [0.8249556120936724, -0.8500000000000179, 0.9984867414042841, 1.0014873724013549] | 2.264355553e-14 |
| 2 | 0.9 | 256 | 70 | [0.8812116388310013, -0.9000000000000193, 0.9996849981202477, -1.002087380098642] | 1.394756876e-14 |
| 2 | 0.93 | 256 | 70 | [0.9147359612856512, -0.9299999999934864, 1.000010335306113, -1.0020183208716107] | 1.719817764e-14 |
| 2 | 0.95 | 256 | 70 | [0.937092947675094, -0.9499999999967748, 1.0001775233954031, -1.001988347989901] | 1.567049031e-14 |
| 2 | 0.97 | 256 | 70 | [0.9595691773328663, -0.9699999999990483, 1.0003303933327756, -1.0019887956420257] | 1.680946575e-14 |
| 2 | 0.98 | 256 | 70 | [0.9709204829601047, -0.9799999999996308, 1.000408667618523, -1.0020204252064415] | 1.574413343e-14 |
| 2 | 0.99 | 256 | 70 | [0.9824393646018289, -0.9899999999999506, 1.0004948748457936, -1.0021297157374043] | 1.757998725e-14 |
| 2 | 0.7271643454 | 256 | 70 | [0.6811614669549474, -0.7271643454491848, 0.9746385355305972, -0.9975583999570306] | 2.208797106e-14 |
| 2 | 0.6797185999 | 256 | 70 | [0.6213579082368792, -0.6797185999218535, 0.9499389204161621, -0.984796619194085] | 1.680725028e-14 |
| 2 | 0.6339253893 | 256 | 70 | [0.5592144394938096, -0.6339253893229457, 0.913315197809388, -0.9640675961715021] | 1.709323888e-14 |
| 2 | 0.5916381385 | 256 | 70 | [0.495226205936791, -0.591638138475654, 0.8635779076912052, -0.9358212949667125] | 2.33707865e-14 |
| 2 | 0.5544514635 | 256 | 70 | [0.42916661820939395, -0.554451463464139, 0.8002386118335268, -0.9014970058567129] | 1.909858731e-14 |
| 2 | 0.52357035 | 256 | 70 | [0.3593039394073572, -0.5235703499841332, 0.7223713513154734, -0.8631099940420243] | 2.042135408e-14 |
| 2 | 0.5002810339 | 256 | 70 | [0.28096765246326955, -0.5002810338782406, 0.6260306989141484, -0.8226181337401058] | 2.107250551e-14 |
| 2 | 0.4878897521 | 256 | 70 | [0.18117312869413654, -0.4878897520998308, 0.4967781718548981, 0.7524766780840653] | 3.480985266e-14 |
| 1 | 0.9924107392 | 512 | 35 | [-0.06439486021792104, 0.11514515575955246, -0.25176773947932285, 0.28433174997329086] | 1.035792804e-13 |
| 1 | 0.9924107392 | 512 | 50 | [-0.06448905783728431, 0.11498635612704666, -0.25181597548263285, 0.28409753590479037] | 6.999554511e-14 |
| 2 | 0.9877760773 | 512 | 35 | [-0.01853178106442203, 0.07369070473538558, -0.11266457848333498, 0.1639136493543904] | 9.29215878e-14 |
| 2 | 0.9877760773 | 512 | 50 | [0.01586885444854775, -0.07139344925209018, 0.10070773435482167, -0.16062620246655196] | 5.539390902e-14 |

Returned charged branch: the sign of dQ/dw alone does not classify these finite-grid gauged spectra. Compare the explicit slope with both negative and complex mode counts, and compare boxes before interpreting the lowest positive scattering mode:
| eta | w | N | R | dQ/dw | negative modes | complex squared modes | lowest nonzero Omega2 |
|---|---|---|---|---|---|---|---|
| 1 | 0.9924107392 | 512 | 70 | 36708.23577 | 0 | 0 | 0.02586504795 |
| 2 | 0.9877760773 | 512 | 70 | 78112.27832 | 0 | 0 | 0.007791752307 |
| 1 | 0.9924107392 | 256 | 70 | 36708.23577 | 0 | 0 | 0.02583269331 |
| 2 | 0.9877760773 | 256 | 70 | 78112.27832 | 0 | 0 | 0.007786968694 |
| 1 | 0.9924107392 | 512 | 35 | 36708.23577 | 0 | 0 | 0.02587315584 |
| 1 | 0.9924107392 | 512 | 50 | 36708.23577 | 0 | 0 | 0.02587034393 |
| 2 | 0.9877760773 | 512 | 35 | 78112.27832 | 0 | 0 | 0.01321037734 |
| 2 | 0.9877760773 | 512 | 50 | 78112.27832 | 0 | 0 | 0.007792554627 |

### Nonlinear PDE measurements
| run | measured rate | finest linear rate | relative difference | max dE/E | max dQ+/Q+ | fit RMS |
|---|---|---|---|---|---|---|
| pde_neutral | 0.02645916192 | 0.02631402139 | 0.005515710804 | 2.540801262e-08 | 1.302398093e-15 | 1.235852029e-05 |
| pde_charged | 0.04199243213 | 0.04192023483 | 0.001722254316 | 1.532504047e-08 | 1.740301201e-15 | 1.313281753e-05 |
| pde_unstable | 0.02685558939 | 0.02562755075 | 0.04791868924 | 1.398277161e-07 | 1.05163138e-15 | 5.13159869e-06 |
| pde_neutral_refined | 0.02636555639 | 0.02631402139 | 0.001958461885 | 4.698134807e-09 | 1.860313943e-15 | 4.054368832e-06 |
| pde_charged_refined | 0.0419418867 | 0.04192023483 | 0.0005165016491 | 4.286810851e-09 | 1.914056147e-15 | 3.761521869e-06 |
| pde_unstable_small | 0.02567783704 | 0.02562755075 | 0.001962196308 | 3.365247656e-09 | 6.008942686e-16 | 1.113851021e-06 |

Initial and final central measurements (full time series in data):
| run | tau final | u0 initial | u0 final | |Phi+0| initial | |Phi+0| final |
|---|---|---|---|---|---|
| pde_neutral | 720 | 0.6395660892 | 0.6394971778 | 0.4010893816 | 0.4011353121 |
| pde_charged | 600 | 0.572917815 | 0.5728812439 | 0.6345591692 | 0.6346107814 |
| pde_unstable | 150 | 0.8828747175 | 0.8629265603 | 0.1947451109 | 0.2137286506 |
| pde_neutral_refined | 720 | 0.6396049027 | 0.6395842965 | 0.401056226 | 0.4010698795 |
| pde_charged_refined | 600 | 0.5729564046 | 0.5729454074 | 0.6345111192 | 0.6345245769 |
| pde_unstable_small | 150 | 0.8835343585 | 0.8817078475 | 0.1941005686 | 0.1958827387 |

The 1e-3 unstable run enters a finite-amplitude regime: its fitted growth rate is not substituted for the linear eigenvalue. The 1e-4 control, refined grid, and reported fit window isolate the small-amplitude rate. Remaining differences include finite mesh, finite dt, nonlinear amplitude, finite fitting interval, and the numerical exterior boundary.

## Packaging qualifications

For the last secondary returned-branch example (w=0.9877760773067881), R=35 is too small for its lowest mode: Omega squared is 0.013210377335254223 there, compared with 0.00779255462714758 at R=50 and 0.0077917523071850715 at R=70 (N=512). The positive sign persists, but the R=35 value is not treated as a converged frequency. The neutral finite-difference electric integral may contain signed floating-point noise at the zero-field preparation; those tiny raw values are retained.

The final figure was rendered again from saved results to connect the multivalued charged curve in continuation order. No BVP, spectrum, or PDE calculation was replayed for this presentation correction. Markdown absolute-value bars in table headings were replaced with `abs(...)` to preserve table structure. The figure has been visually inspected.

The reported exact phase zeros are symmetry directions of the unquotiented linearized system. A constant electromagnetic gauge phase is among these directions; counting it is not a claim of a propagating massless mode or physical spontaneous breaking of a local gauge symmetry. The unoccupied opposite species supplies no nonzero phase tangent.

## Secondary coupling-continuation cross-check

At eta=2 and w+=0.75, the connected branch maximum is alpha=0.05062948149102495 at f+(0)=1.0211656962639541, Qhat=248.73770464890774, and Ehat=205.9775571174022. The enclosing scan bracket in f+(0) is [0.95, 1.05]. This is the same local connected-family claim as at eta=1. The figure coupling panel shows eta=1; both benchmarks are retained in the data.

| f+(0) | alpha | Qhat | Ehat | fEM | IE box | IE tail | virial/E |
|---|---|---|---|---|---|---|---|
| 0.8 | 0.009223560335660061 | 81.47277266550132 | 73.91996627661118 | 0.010322799757730934 | 0.7387006486218538 | 0.02436036134982692 | -1.6033550254440093e-11 |
| 0.85 | 0.026241777648990914 | 99.54631321721878 | 89.1522809669119 | 0.034942078723514555 | 3.0116985684546247 | 0.10346745147209967 | -1.834595923797499e-11 |
| 0.9 | 0.038636531190430055 | 124.61357364976335 | 109.73138984193766 | 0.06219207016134383 | 6.585702205544541 | 0.23872009040701808 | -2.0850827142601572e-11 |
| 0.95 | 0.04659708036340921 | 161.02221512949612 | 138.76572213957644 | 0.09262685261379117 | 12.372714030846595 | 0.48071806162225 | -2.262009335660421e-11 |
| 1.0 | 0.05028632443558394 | 216.47693096815377 | 181.61203448901313 | 0.12676776891844474 | 22.084918570613215 | 0.9376338502986173 | -2.4197854332245736e-11 |
| 1.05 | 0.05002863063985972 | 304.79261669022765 | 247.58135233137446 | 0.16486478202293958 | 38.96822969155724 | 1.849215993499416 | -1.7696027860905963e-11 |
| 1.1 | 0.046493995486371724 | 450.8357640674697 | 352.8957159486666 | 0.20660883029916877 | 69.15132013237789 | 3.760050957363824 | -2.6793081739835016e-11 |
| 1.15 | 0.04071935810626973 | 699.3979287630239 | 525.8614406459291 | 0.250985599117696 | 124.05845755942472 | 7.9251911739885275 | -2.999485799871141e-11 |
| 1.2 | 0.03391037864388856 | 1129.9214650538318 | 815.1925290037987 | 0.29632927036897777 | 224.3392147761382 | 17.22619255379919 | -3.2160616468535205e-11 |
| 1.25 | 0.027159460766605362 | 1875.9857189389977 | 1300.4459496146228 | 0.34053326771246134 | 404.8138815276915 | 38.0312271780109 | -2.9548966092992984e-11 |
| 1.3 | 0.021218309805855488 | 3142.0011215758063 | 2099.9772485736084 | 0.38151329067871353 | 717.8234537848831 | 83.34577666886503 | 1.8620156832595753e-11 |
| 1.35 | 0.016411567291461357 | 5206.618990302713 | 3370.9686038200193 | 0.41781831527838986 | 1231.4326438960388 | 177.01977900838787 | -2.500729021179549e-12 |
| 1.4 | 0.012721925746841166 | 8411.690740051343 | 5302.013953363826 | 0.4489497212827685 | 2022.1756167066671 | 358.1620698933717 | -1.2925357492714914e-13 |
| 1.45 | 0.00996077596597126 | 13148.356345770873 | 8105.3163206181425 | 0.4751915386594949 | 3166.4110391115455 | 685.166694604906 | 1.732685299610321e-11 |
| 1.5 | 0.007906044798823694 | 19850.76831726292 | 12013.835006730427 | 0.49721880901584314 | 4733.926183698729 | 1239.5785500606182 | 1.3424580525289401e-12 |
| 1.55 | 0.0063672520143261664 | 28998.325983759205 | 17283.127411075042 | 0.515785221486865 | 6783.9969963691465 | 2130.384703337902 | 1.9592959467544783e-11 |
| 1.6 | 0.005200451209448203 | 41122.569429516494 | 24195.449576370418 | 0.5315685995498799 | 9362.398566523376 | 3499.142680267584 | 4.7066181078489045e-12 |
