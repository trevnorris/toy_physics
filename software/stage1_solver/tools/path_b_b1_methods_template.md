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
