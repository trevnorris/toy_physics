# Effective 0PN action: derivations and numerical scope

Companion to the [current report](zero_pn_effective_closeout.md). All calculations are standalone, unreviewed, and evolve in substrate time `t`. Operational clock time `τ` is not used to rescale any equation. Sections 1–5 preserve the first M1–M2 investigation and its historical stop. Sections 6–8 record the user-authorized Kepler continuation, reserved evaluations and historical M3 comparison hold. Section 9 supersedes that hold. Sections 10–12 preserve the original PDE method and instantaneous-comparator interpretation; Sections 13–15 contain the completed causal and three-box follow-up, which supersedes the earlier comparison disposition. The [original manifest](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_closeout.json) contains literal physics-run stdout, configurations, commands, versions and SHA-256 source pins. Its two physics jobs and reduction each used the guard with 2 GiB, zero swap and no time limit. Logs remain under the explicitly configured local paths. No production state or radius 3 was evaluated; reserved radii 7 and 10 were evaluated only in the continuation, after predeclaration.

## 1. Constitutive action and its signs

Write `q_i=D_i/ρ_3` for **volume intake**, unrelated to electric charge. Let

\[
f_R(x)=\frac{e^{-|x|^2/(2\sigma^2)}}{(2\pi\sigma^2)^{3/2}},\quad
\sigma=R/\sqrt\pi,\quad a=2\pi\rho_3\Delta\phi^2.
\]

The proposed effective action is

\[
S=\int dt\left\{\frac{\rho_3}{2}\int
[c_s^{-2}\phi_t^2-|\nabla\phi|^2]d^3x
+\sum_iD_i[\langle\phi\rangle_i-\Phi_b(X_i)-\Delta\phi]
+L_{\rm NG}+L_\psi\right\}.
\]

`L_NG` is an isotropic ensemble of string loops, with total rest energy `S_len R`. For each loop element it has the Nambu–Goto factor `−T dl sqrt(1−v_perp²/c_w²)`. `L_ψ` is a neutral scalar wave action `½∫cavity[c_γ⁻²ψ_t²−|∇ψ|²]d³x`, with an ideal moving Dirichlet boundary. Fixing its adiabatic action gives `E_i=B_i/R` at rest. That boundary confines **this internal field**, not the carrier. No separate particle kinetic term or impermeable carrier wall is added. This is an effective selective-confinement hypothesis, not a derivation of a throat wall.

Variation in `D_i` constrains the mean drop. Variation in `φ` gives

\[
(c_s^{-2}\partial_t^2-\nabla^2)\phi=+\sum_iq_i f_{R_i}.
\]

The plus sign follows from the supplied action. The minus sign in the requested M3B equation would be a different convention/action unless the source or field definition were also reversed. Here static `φ>0`, `v=∇φ` is inward, and `D>0` is intake. M3B was not run with either sign.

At zero bulk probe, the static Gaussian self matrix is `J_ii=1/(4πR_i)`. For two mouths,

\[
J_{12}=\frac{\operatorname{erf}[d/\sqrt{2(\sigma_1^2+\sigma_2^2)}]}{4\pi d},
\qquad q=\Delta\phi J^{-1}{\bf1},\qquad
E_f=\tfrac12\rho_3\Delta\phi^2{\bf1}^TJ^{-1}{\bf1}.
\]

The M2 radial control uses the far-separated `J_12=1/(4πd)`, with the omitted Gaussian tail explicitly emitted. At the closest rim-bearing state that relative mutual-kernel tail is `7.851784157770522e−64`; the control is not using the exact two-hard-sphere images model of the preceding addendum. The Gaussian model is the one stipulated for this action.

## 2. Mass and shape response without assigning `E/c²`

For an uncontracted translating spherical source, direct differentiation of the eliminated carrier action gives `P_f/u=2E_f/(3c_s²)`. For isotropically distributed string tangents `n`, the rim action contains `sqrt(1−u²(1−n_x²)/c_w²)`, giving `P_r/u=2E_r/(3c_w²)`. The confined wave is computed as an eigenmode, rather than given a point-particle mass.

For an ellipsoid with `R_x=sR`, the scalar mode's phase-gauged eigenproblem on the unit ball is

\[
K(q_s)=K_0+(q_s-1)K_x,\quad q_s=\frac{1-u^2/c_\gamma^2}{s^2},\qquad
\frac{\omega}{\omega_0}=\sqrt{\frac{(1-u^2/c_\gamma^2)\lambda(q_s)}{\lambda_0}}.
\]

The fixed-action effective Lagrangian is `L_i=−E_i ω/ω_0`. At the sphere, `λ′(1)/λ_0=1/3` and therefore `P_i/u=4E_i/(3c_γ²)`. The implemented Ritz basis is `r^l(1−r²) P_n^(2,l+1/2)(2r²−1) P_l(cosθ)`, even `l`, with independent radial/angular quadrature. The ground eigenvalues at orders 4 and 6 are `9.86960441298482` and `9.869604401089433`; the order-6 x-gradient fraction is `0.33333333333333187`.

The static integrated stresses are

\[
\int T_{xx}^{f}=-E_f/3,\quad
\int T_{xx}^{r}=-E_r/3,\quad
\int T_{xx}^{i}=+E_i/3.
\]

For `E_f=aR`, `E_r=S_len R`, `E_i=B/R`, radial stationarity gives `E_i=E_f+E_r`. The first ellipsoidal shape derivative is likewise `(E_f+E_r−E_i)/3=0`. Thus the total stress vanishes and

\[
M=\frac{2E_f}{3c_s^2}+\frac{2E_r}{3c_w^2}+\frac{4E_i}{3c_\gamma^2}
=E_0/c^2\quad\text{when }c_s=c_\gamma=c_w=c.
\]

This tests infinitesimal translation and one shape direction, not stability against every deformation or an exact arbitrary-motion reduction of the full action. Note on script construction (`zero_pn_effective_m1.py`): `Ei0 = Ef0 + Er0` is substituted directly from the analytical `B/R` stationarity condition rather than solved numerically in `m1.py`, rim and internal `H` values are formed by Legendre transform `uP−L` (making `Legendre_residual` zero by construction for those sectors, so `M_energy` is not an independent route from `M_canonical`/`M_Lagrangian`), and at equal speeds the Lorentz-contracted profile sets `q_s=1` without exercising `λ(q_s)` off the sphere; independent review confirmed both the `B/R` stationarity and the `λ(q_s)` slope in an independent spherical-Bessel basis and via `B/R²` and `R²` area-tension ablations.

Notice also an exact **fixed-compactness property** of this equal-speed effective family: substituting `D = 4πρ_3Δφ R` and `M = 2(1+ζ)aR/c²` into `G_eff = (D/M)²/(4πρ_3)` gives

\[
\frac{G_{\rm eff}M}{Rc^2}=\frac{1}{1+\zeta}\qquad\left(\frac{2}{3}\text{ for }\zeta=\frac{1}{2},\;1\text{ for }\zeta=0\right),
\]

so `(v_K/c)² = (R_1+R_2)/[(1+ζ)d]`. Finite-separation shielding `−[ζ/(1+ζ)](R_1+R_2)/d = −ζ(v_K/c)²` is therefore 1PN-sized, Kepler speed at `d=40` is `v_K/c ≈ 0.29–0.35`, and the `2.5PN` radial-monopole counting `γ_d/(μΩ_K) ∼ 0.16(v/c)⁵` reflects `ζ²(R_1R_2/d²)(v/c)` evaluated at order-unity compactness.

For explicit finite-speed controls the carrier uses

\[
j=\int_0^1\frac{d\mu}{(1-u^2\mu^2/c_s^2)\sqrt{1+(s^2-1)\mu^2}},\quad L_f=-E_f/j,
\]

and the rim uses

\[
L_r=-E_r\int_0^1\sqrt{s^2\mu^2+(1-u^2/c_w^2)(1-\mu^2)}\,d\mu.
\]

Each canonical momentum is `∂L/∂u` **at fixed shape**, and its Hamiltonian is `uP−L`. With equal speeds and `s=sqrt(1−u²/c²)`, each pulled-back Lagrangian has the familiar `−E sqrt(1−u²/c²)` form. Differentiating that pulled-back expression includes `L_s ds/du`; it is not the individual fixed-shape canonical momentum. These chain terms cancel in the full virial sum. Counting the rim as `E_r/c²` while retaining the other spherical sector momenta would mix conventions.

At `R=1`, `ρ_3=1`, `Δφ=0.02`, and `S_len/a=1/2`, the order-6 sector momenta per speed are respectively

| Carrier | Rim | Internal | Total |
|---:|---:|---:|---:|
| 0.0016755160819145523 | 0.0008377580409572795 | 0.005026548245743663 | 0.007539822368615495 |

The rest energy is `0.007539822368615503`. Fits of the measured estimates at `u=0.004,0.008,0.016` to their zero-speed intercept give:

| Profile | `P/u` | `2ΔH/u²` | `2ΔL/u²` |
|---|---:|---:|---:|
| Spherical | 0.007539822368615846 | 0.007539822359189562 | 0.007539822378123946 |
| Contracted | 0.007539822368616088 | 0.007539822363306819 | 0.007539822374274725 |

Small energy differences amplify floating-point/eigensolver error; these numerical intercepts are not an assertion of exact machine-zero energy residual. Exact equality is the virial identity above. With `c_γ=c_w=c=1`, changing `c_s` to `0.5` or `2` gives mass-to-`E_0/c²` discrepancies `+2/3` and `−1/6` for the rim branch, and `+1` and `−1/4` without the rim. All speeds and the reference `c` stay distinct in the formulas.

## 3. Recoil, tow and the energy ensemble

For a slowly imposed uniform brane flow, the action derivative gives

\[
F_X=D\langle\nabla\phi\rangle=D U_s.
\]

This is conditional full horizontal recoil. The source coupling selects it; a passive material sink exporting momentum would be a different action. With static carrier stress `T_ij=ρ_3(∂_iφ∂_jφ−δ_ij|∇φ|²/2)`, `∂_jT_ij=−D f∂_iφ`. Integrating gives the opposite field reaction. Thus incoming horizontal momentum `D U_s` is assigned to the defect and none to passive export in this effective law. This balance was derived from the action, not checked against a resolved receiving bulk or numerical surface-stress mesh.

The literal constant-drop action specifies no independently varying receiving-stream probe. The explicitly added effective probe is `Φ_b(X)=U_b·X`, giving `F_bulk=−D U_b`. It produces `F_brane(−v)+F_bulk(−v)=−Dv+Dv=0`, while the uniform translating self-field has odd self-force integrand. The numerical probe records only evaluate this constitutive identity. They do **not** independently derive the receiving material's force coefficient. Any claim of frame-independent physical tow must retain this obligation.

At `Φ_b=0`, the multiplier term vanishes on the constraint in the Hamiltonian. The field energy is positive. The autonomous full action obeys

\[
\frac{dH}{dt}=\sum_A\dot q_A\left[\frac{d}{dt}L_{\dot q_A}-L_{q_A}\right]-L_t
\]

plus the analogous field identity and, for a finite integration region, outward energy flux. Global energy conservation follows on shell; local bound energy can decrease by outgoing radiation. It does not mean every subsystem's energy is constant.

Eliminating the *static* field at fixed drop gives `L_static=−E_f`. In the separated two-mouth limit,

\[
E_f=a(R_1+R_2)-\frac{D_{1,\infty}D_{2,\infty}}{4\pi\rho_3d}+O(d^{-2}).
\]

The leading reduced Hamiltonian is therefore the isolated rest energies plus `½M_1u_1²+½M_2u_2²−D_1D_2/(4πρ_3d)`, with finite-separation and velocity-dependent corrections retained as omissions, not declared zero. M1's symbolic `Hdot=0` check is for that fixed-radius conservative reduction; no approaching-pair time-domain conservation measurement was performed.

The source rates vary under a fixed-drop constraint. Differentiating a fixed-intake energy while omitting its source work is a different ensemble, so the `+2Fs` shortfall in [two_drain_energy.md](two_drain_energy.md) is not imported into this Hamiltonian. Conversely, formal autonomy here does not prove that a physical drain and replenishing bulk are self-sustaining: this effective action contains no solved receiver/reservoir conversion dynamics.

For a future full-PDE check, avoid counting carrier inertia twice. Either sum material-sector momentum plus the **full** carrier momentum, or sum isolated dressed masses times velocities plus the **excess** field momentum after subtracting self dressing. `M_total v + P_field` with an unsubtracted full field is not that identity.

## 4. Outgoing response and return window

Use `exp(−iωt)` and the stipulated retarded Green function. For a translated Gaussian at linear amplitude, the mean self-drop has no first-order translational perturbation. The outgoing carrier mass kernel is

\[
M_f(\omega)=\frac{\rho_3q^2}{6\pi^2c_s^2}
\int_0^\infty\frac{k^2e^{-\sigma^2k^2}}{k^2-(\omega+i0)^2/c_s^2}\,dk.
\]

Let `k_0=ω/c_s`, `z=σk_0`, and `F_D` be Dawson's function. The integral is

\[
\frac{\sqrt\pi}{2\sigma}-\sqrt\pi k_0 F_D(z)
+i\frac{\pi k_0}{2}e^{-z^2}.
\]

`Z_V=−iω(M_body+M_f)`, with `M_body=2E_r/(3c_w²)+4E_i/(3c_γ²)` in the adiabatic internal-mode approximation. Thus

\[
\gamma_{\rm translation}=\frac{\rho_3q^2\omega^2}{12\pi c_s^3}e^{-\sigma^2\omega^2/c_s^2},\quad
M_f(0)=\frac{2E_f}{3c_s^2}.
\]

The flow kernel is exact for linear prescribed source translation; using a frequency-independent material-sector mass is the low-frequency effective approximation. Steady subsonic translation has `ω=k·u` and strictly positive denominator away from `k=0`; no radiating shell exists. This is a spectral argument, not a finite-box observation of zero loss.

The independent cubic periodic **static inertia** control at spacing `0.25` gives relative deficits `−0.0885434759212691`, `−0.04431751432782216`, `−0.02216447920980924` for `L=32,64,128`. Its `1/L` extrapolation is `0.001675429795495238`, versus infinite-space `0.0016755160819145567` (relative `−5.14984130859375e−05`). At `L=64`, spacing `0.5` gives `0.0016012612792056964`, versus `0.0016012613739478118` at spacing `0.25`. Large finite-size inertia tails are real; these controls are neither absorbing-layer runs nor drag measurements.

For prescribed circular sources, harmonic amplitude is

\[
A_n(\theta)=q_1e^{-\sigma_1^2k_n^2/2}J_n(k_n a_1\sin\theta)
+(-1)^nq_2e^{-\sigma_2^2k_n^2/2}J_n(k_n a_2\sin\theta),
\]

where `a_i=d M_j/(M_1+M_2)`, `k_n=nΩ/c_s`. The power of positive Fourier harmonic `n` is `ρ_3(nΩ)²∫|A_n|²dΩ_solid/(8π²c_s)`; the real field includes its negative-frequency conjugate. Common `D/M` cancels `q_1a_1−q_2a_2`. The first six harmonics were integrated over `Ωd/c_s=10⁻⁴…0.1`. The low-frequency fitted total-power exponents are about six when matched and four when mismatched. This does not test changing separation, changing intake or self-consistent orbital motion.

The return test is a **separate imposed static closure** for deviations about a uniformly replenished background:

\[
(\nabla^2-\ell_{\rm ret}^{-2})\phi=-qf_R.
\]

The exact Gaussian screened convolution and its radial derivative are evaluated. Far from the kernel the velocity ratio is approximately `(1+y)e^(−y)` with `y=d/ℓ_ret`; the Gaussian prefactor and finite-core correction are included in the raw measurements. For an unscreened point source with harmonic variation the complex gradient ratio is `(1−iz)e^(iz)`, `z=ωd/c_s`.

| Individual fractional error | Maximum `d/ℓ_ret`, point limit | Maximum `ωd/c_s`, complex-gradient error | Minimum `d/R`, unscreened Gaussian |
|---|---:|---:|---:|
| 1% | 0.1485547402530155 | 0.14146066943949676 | 1.9003113528163016 |
| 0.1% | 0.04540201776949004 | 0.044722601903160276 | 2.275456831553452 |

These are separate budgets, not a joint guarantee when all are saturated. Choosing well-separated mouths and smaller screening/retardation errors supplies a conditional Newtonian window. A physical return law and its frequency response are still needed. This extends the diagnostic scope of [pathA_29](pathA_29_brane_bulk_return.md); it does not supersede that report's particular flat-slab constructions or close `R-S14a-01`.

## 5. Why varying intake stops the requested package

A fixed circular orbit hides a source channel relevant to approaching unequal mouths. In the same static fixed-drop Gaussian action, keep **both** radii free and fixed isolated strengths `B_i=(a+S_len)R_i0²`. With exponentially negligible mutual smearing, the exact equations used are

\[
Jq=\Delta\phi{\bf1},\qquad
\partial_{R_i}V=\frac{\rho_3q_i^2}{8\pi R_i^2}+S_{\rm len}-\frac{B_i}{R_i^2}=0.
\]

The code solves both radii, constructs the two-radius Hessian, and differentiates the full equilibrium system: `R′(d)=−V_RR⁻¹V_Rd`. It does not hold a varied radius or intake fixed. Direct centered differences of the separately relaxed `Q(d±h)` provide a second derivative estimate. At the closest rim-bearing pair this is `0.0004549626830274711`, compared with implicit differentiation `0.0004549621904987043` (`h=0.001d`).

For zero rim the equations give constant `q_i=sqrt(8πB_i/ρ_3)`, and `R_i=R_i0/(1−R_j0/d)`. Consequently `Q′=0` in the monopole mutual model. The emitted tiny numerical resistances (`~10⁻³⁹`) are roundoff, not a physical residual. Finite Gaussian overlap and higher radiation multipoles are not thereby eliminated.

For nonzero rim, expanding those same equations at large separation gives, with `ζ=S_len/a`,

\[
R_i=R_{i0}\left[1+\frac{R_{j0}}{(1+\zeta)d}+O(d^{-2})\right],\qquad
Q=4\pi\Delta\phi(R_{10}+R_{20})-
\frac{8\pi\Delta\phi\,\zeta R_{10}R_{20}}{(1+\zeta)d}+O(d^{-2}).
\]

Changing separation therefore changes the acoustic monopole. From the outgoing solution and the carrier energy flux `−ρ_3 φ_t∇φ`,

\[
P_{\rm mono}=\frac{\rho_3}{4\pi c_s}\dot Q^2,
\qquad \langle P\rangle=\tfrac12\gamma_d(0)\Omega^2|\delta d|^2,
\qquad \gamma_d(0)=\frac{\rho_3}{4\pi c_s}[Q'(d)]^2.
\]

This is a low-frequency asymptotic consequence of the outgoing action, not a simulated finite-amplitude decay. The internal mode and radius are assumed to follow their stable static branch in this limit. Finite-frequency self-consistent source corrections do not remove a nonzero static `Q′` from the leading far monopole without an additional compensating source/constitutive response.

For isolated radii `(1,4)`, equal speeds and `ζ=1/2`:

| Separation | `Q′(d)` | `γ_d(0)` | Radial Hessian eigenvalues |
|---:|---:|---:|---|
| 40 | 0.0004549621904987043 | 1.6471788166653152e−08 | 0.001796372375053492, 0.006177261125888423 |
| 80 | 0.00010915810298308862 | 9.482046815690082e−10 | 0.0018392204987434271, 0.006823199945016996 |
| 160 | 2.6730086172132137e−05 | 5.6857905014609164e−11 | 0.0018617376265695161, 0.0071722999979643536 |

The held-radius controls also have nonzero `Q′`, including at zero rim. Allowing relaxation is essential to the cancellation in the zero-rim branch.

This identifies an obstruction to a **uniformly vanishing low-frequency radial resistance at fixed separation**, not a constant force on a stationary mouth. At fixed displacement amplitude the force and power vanish as frequency tends to zero, while the resistance coefficient stays finite and its ratio to inertial impedance grows. Since `Q′=O(d⁻²)`, the resistance itself decreases rapidly at large separation; this does not establish a failure of leading Newtonian motion in a Kepler scaling limit. An allowed finite radiation correction would require a revised criterion and an explicitly closed radiative energy budget.

There is a related warning for an instantaneous four-coordinate reduction. The quasistatic far tail gives `∂_dφ=Q′/(4πr)` and hence a radial field kinetic metric proportional to `ρ_3[Q′]² L/(4πc_s²)` with outer cutoff `L`. One cannot replace the retarded field by a finite local radius/separation mass in that limit. This is not infinite energy of the causal finite-time solution; it signals that the quasistatic and infinite-domain limits do not commute.

**Stop boundary:** no live trajectories, reserved-mouth evaluation, predeclared acceleration comparison, or M3 energy-conservation data were generated. The single-mouth mass result remains useful, but these artifacts are a stopped closeout attempt awaiting formal two-leg review. Continuing requires a user decision on the radiation criterion or the effective intake/receiver law; neither was silently altered.

## 6. User-authorized Kepler-limit continuation

**This section supersedes the fixed-separation M2 stop disposition above.** The user chose to retain monopole radiation and judge its importance in the Kepler large-separation limit. The original M1–M2 manifest remains immutable; the [continuation manifest](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_resume.json) contains the subsequent commands, source pins, literal stdout and measurements. All new jobs used 2 GiB, zero swap, and no deadlines. None launched formal review or touched production state.

For `ζ=S_len/a`, equal speeds, and fixed isolated radius ratio,

\[
\Omega_K=\sqrt{G_{\rm eff}(M_1+M_2)/d^3},\qquad
v_{\rm rel}=\Omega_Kd,\qquad
\frac{\gamma_d}{\mu\Omega_K}
=4\zeta^2\frac{R_{10}R_{20}}{(R_{10}+R_{20})^2}
\left(\frac{v_{\rm rel}}c\right)^5[1+O(R_{i0}/d)].
\]

This follows by substituting the nonzero-rim `Q′` expansion from §5 and the independently calibrated isolated `G_eff` and masses. Thus the leading ratio scales as `d⁻⁵/²`. For the `(1,4)` ratio and `ζ=1/2`, the coefficient is `0.16`. The exact quasistatic ratios at `d=40,80,160` are `0.00037839053231427625`, `0.00006160934642784603`, `0.000010449135322567216`. The leading approximations are `0.0003207501495497929`, `0.00005670115145331442`, `0.000010023442173431029`.

“2.5PN” here identifies the **leading power counting of this dissipative term** relative to inertial dynamics. It does not identify the emitted scalar wave with GR tensor radiation, establish a complete causal 2.5PN force, or eliminate higher-order corrections. The drag term `−γ_d ḋ` is the low-frequency outgoing-wave reduction, not an exact local expression for arbitrary source history. The changing-intake monopole vanishes on a constant-separation orbit and on the quasistatic zero-rim equilibrium branch; held-radius sources or nonadiabatic radius excitations do not inherit the latter cancellation.

## 7. Isolated calibration and predeclared tests

The new [preparation script](../tools/zero_pn_effective_prepare.py) has separate `declare` and `evaluate` modes. The declaration file is write-protected by an existence check in the script (no overwrite); the evaluation loads and hashes it before computing a reserved state. The saved declaration hash is `5b8e14dd183bf58653fe0768da10eb321f355cb5e9d9749b4a56b53c14dd1af1`. It was written before the separate guarded reserved-state run. The input configuration keeps `c_s`, `c_γ`, `c_w`, and reference `c` explicit, all equal to one for this batch.

Calibration evaluates Gaussian self-energy and field-momentum integrals, isotropic rim momentum, and the neutral eigenmode response measured in M1. Radius follows stationarity at the supplied support strength `B`; total mass is the sum of the measured sector coefficients, **not** assigned as `E/c²`. The action's uniform-stream force coefficient is calculated from its normalized source coupling; `C/D=1` remains a constitutive consequence, not a new independent microscopic measurement.

| `S_len/a` | `R₀` | `D` | `M_total` | `C/M` | `D/M` | `G_eff` |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0.25132741228718347 | 0.005026548245743666 | 50.00000000000003 | 50.00000000000003 | 198.94367886486938 |
| 0 | 4 | 1.0053096491487339 | 0.02010619298297467 | 50.00000000000002 | 50.00000000000002 | 198.94367886486936 |
| 1/2 | 1 | 0.25132741228718347 | 0.007539822368615499 | 33.33333333333336 | 33.33333333333336 | 88.41941282883087 |
| 1/2 | 4 | 1.0053096491487339 | 0.030159289474461996 | 33.33333333333336 | 33.33333333333336 | 88.41941282883087 |

The ratios coincide here because this particular effective action gives `C/D=1` (`prepare.py:23`, `C=D∫dμ/2`); equality of the two ratios is not being imposed as the definition of universal free fall. The declaration extrapolated the radius-1/radius-4 slopes linearly through the origin to reserved inputs 7 and 10 before evaluating `calibrate()` on them. Across both branches, the maximum absolute fractional residual for `R,D,C,M,C/M,D/M` is `2.220446049250313e−16`. **Scope qualification (review finding B1):** because every output of `calibrate()` is strictly homogeneous of degree 1 in `R` (and `D/M`, `C/M` are degree 0) under the stipulated linear constitutive laws, a zero residual is guaranteed identically for any reserved radius. While the hash-pinning and no-overwrite separation are genuine—and adding an `R²` area-tension term breaks this test immediately—the `2.22×10⁻¹⁶` residual verifies exact linear homogeneity of the stipulated constitutive laws rather than supplying independent empirical evidence for the 0PN limit.

Pair predictions were also saved before the initial pair diagnostic. They include the signed accelerations, ratio four between separations 40 and 80, source/target normalization, and `ΔT=G M_1M_2(1/d_final−1/d_initial)`, with an explicit `d_final=0.99d_initial` energy benchmark. For oriented coordinates the second acceleration is negative: `d²a₁/M₂=+G`, `d²a₂/M₁=−G`; magnitude comparisons use `G` for both. The signed distinction is retained in the manifest.

## 8. Initial live-equilibrium force and the historical M3 comparison hold

The [collective-coordinate implementation](../tools/zero_pn_effective_ode.py) uses the leading isolated translational kinetic coefficients and the **unexpanded** static fixed-drop potential,

\[
V(d,R_1,R_2)=\tfrac12\rho_3\Delta\phi\,(q_1+q_2)
+S_{\rm len}(R_1+R_2)+B_1/R_1+B_2/R_2.
\]

Both radii are solved at each separation in the relaxed preparation; the held preparation retains their isolated values. By the envelope theorem the force on the relaxed branch is

\[
F(d)=\frac{\rho_3q_1(d)q_2(d)}{4\pi d^2},
\]

up to the exponentially small Gaussian mutual-overlap correction already bounded in M2. This force follows from the energy, rather than replacing it by the isolated target. The implementation contains a central-force time integrator and radiation-energy accumulator, but **only its `--initial-only` mode has been executed**. No trajectory convergence or energy-conservation result is claimed.

The zero-rim relaxed branch maintains constant individual intake and gives force ratios `0.9999999999999996` and `0.9999999999999999` at separations 40 and 80. The rim-bearing relaxed branch gives `0.9554695434390775` and `0.9784706604057304`. Both targets have the same force ratio, so reciprocity holds in this initial symmetric potential. Held-radius controls give `0.8819040081406517` and `0.9392987565320877` on either rim branch. Holding radii changes the physical preparation and also retains a monopole source derivative even without a rim.

The leading relaxed force correction is

\[
\frac{F}{F_{N,\infty}}=1-\frac{\zeta}{1+\zeta}\frac{R_{10}+R_{20}}d+O(d^{-2}).
\]

It is physical shielding, not a quadrature, timestep, image or finite-box error. At this stage the kinetic coefficients are only leading order; the displayed correction must not be called a complete 1PN prediction. Discarding higher-order terms consistently would recover the isolated leading force, but then exact agreement would be a consequence of that truncation, not a direct verification of the unexpanded model at finite separation.

The user's continuation explicitly revised the M2 drag criterion. The original M3 stop rule, “beyond resolved numerical/finite-box error,” has not yet been explicitly revised to accommodate these physical corrections. A clarification was requested, with the recommended option to retain and report the corrections and continue the PDE tests. **Trajectory execution is held at that comparison boundary.** No user answer has been assumed; no physics target is a coded pass/fail assertion.

The remaining work is live radial/swapped/curved ODE runs with refinement, then direct 3D constrained wave-PDE evolution with dynamic intake and material-only body inertia, finite-box/grid/timestep controls, and energy/momentum measurements. The PDE startup must allow carrier inertia to build causally; the material-only initial acceleration is not automatically the adiabatically dressed acceleration. None of those unperformed measurements is supplied by the isolated mass identity or by the initial force diagnostic.

## 9. Authorized Level 3A trajectories

**The user clarified the M3 criterion after §8:** retain physical shielding and test convergence to the isolated prediction separately from fidelity to the unexpanded action. The former comparison hold is superseded. The [completed ODE trajectories](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_ode_live.json) and [reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_ode_summary.json) contain both rim branches, separations 40/80/160, relaxed/held widths, radial/reflected/curved preparations, and 128/256-step controls.

The action used here is the explicitly leading kinetic reduction `L=Σ M_isolated v²/2−V(d,R_1,R_2)`, with `V` unexpanded and both radii minimized at every RHS evaluation in the relaxed preparation. There is no instantaneous infinite-domain radial field-mass term. The generalized relative damping is `−γ_d(d) ḋ`, and `E_rad` evolves by `γ_d ḋ²`. Opposite central forces act on the two coordinates, so this truncation conserves linear and angular momentum and has `d(T+V+E_rad)/dt=0` analytically. These are subsequently measured from the numerical trajectories. The held-radius control uses its own nonzero `Q′`; it does not inherit the relaxed zero-rim cancellation.

The release duration is `0.15/Ω_K(d_initial)` for each case. The curved control starts with half the isolated circular relative speed. The reflected preparation reverses the unequal bodies' spatial placement while preserving their labels and properties. The radius solutions remain well away from the blind value; no production state is used.

For the relaxed rim-bearing branch, the measured acceleration ratios to the isolated target at final time are `0.9548946648152652`, `0.9782127406283523`, and `0.9892885088777851`, evaluated at their **current**, not initial, separations. A three-point quadratic interpolation in inverse separation (zero degrees of freedom across `d=40,80,160`) gives intercept `0.9999748300953025` (initial intercept `0.9999798000800639`). **Scope qualification (review finding B3):** because the Level 3A ratio is evaluated at current separation directly from the static capacitance `q₁q₂/(q₁q₂)_iso` plus drag (held-mode max drag contribution `3.7×10⁻⁴`), and because `E_rad = ∫γ_d ḋ² dt` makes `T+V+E_rad` conserved analytically, the 72 ODE trajectories test numerical integration accuracy (`1.4×10⁻¹⁷`) and stability of the reduced model rather than adding independent evidence beyond the analytic `1/d` expansion (`F/F_∞ = 1 − [ζ/(1+ζ)](R_10+R_20)/d + O(d⁻²)` for relaxed widths, `1 − (R_10+R_20)/d` for held widths). The relaxed zero-rim final ratios are unity to floating-point precision. Held-radius ratios also approach unity, with larger finite-separation shifts. This does not promote the leading kinetic truncation to a complete higher-order action.

## 10. Direct 3D wave-PDE preparation and numerical method

The Level 3B implementation is [zero_pn_effective_wave.py](../tools/zero_pn_effective_wave.py). It evolves independent 3D Fourier modes of the carrier, both mouth coordinates and velocities, and the two mean-drop multipliers. It does not add a preassigned carrier mass or replace the field force with a Newtonian target. With fixed kernel widths, its discrete action is the quadrature of the stipulated quadratic carrier action plus material kinetic energy, constant rim/internal rest energy and the two mean-drop constraints.

The widths are held at their isolated values in these tests, consistent with the requested constant-`M_body` body EOM. Consequently the matching static comparator is the held-width preparation in Level 3A, **not** its relaxed-width branch. Extending this PDE implementation to freely evolving radii would require the corresponding radial equations and work terms, and is not represented by the present runs.

A periodic box cannot support a stationary uncompensated net Poisson source. The numerical closure removes the zero Fourier mode, equivalently adding uniform return `−Σq_i/V` in the wave source, and fixes the spatial mean phase to zero. The full nonzero-mode PDE has the action-derived positive source sign. This explicit box-scale return is a numerical/constitutive boundary choice, not a resolution of `R-S14a-01`. Its static effects are measured from the exact discrete capacity matrix and are kept separate from infinite-space calibration.

The grid has odd `N` in each direction, avoiding an unmatched Nyquist plane for continuously translated sources. Real-field conjugacy is represented with the usual half-spectrum weights. For volume-scaled modal coordinates `φ̃_k` and weights `w_k`,

\[
\langle\phi\rangle_i=\frac1V\Re\sum_k w_k\hat f_i^*\tilde\phi_k,
\quad E_\phi=\frac{\rho_3}{2V}\sum_k w_k
\left(|\dot{\tilde\phi}_k|^2/c_s^2+k^2|\tilde\phi_k|^2\right),
\quad \mathbf P_\phi=\frac{\rho_3}{c_s^2V}\sum_k w_k\mathbf k\,
\Im(\dot{\tilde\phi}_k^*\tilde\phi_k).
\]

The stationary two-mouth initial field is solved from the discrete `J_ij`; `φ_t=0`. The body mass is only `2E_r/(3c_w²)+4E_i/(3c_γ²)`. The field subsequently supplies its own inertia. Total momentum is `ΣM_body v+P_φ`; adding isolated dressed masses to the full field momentum would count that inertia twice.

Velocity-Verlet RATTLE solves position constraints at each step by a two-dimensional Newton solve and projects velocities onto the constraint tangent space. At an observation, the instantaneous intake is obtained from the differentiated constraint:

\[
\sum_j\left[\frac{c_s^2}{\rho_3}\langle f_i,f_j\rangle
+\delta_{ij}\frac{|\mathbf h_i|^2}{M_{body,i}}\right]D_j
=-\left[c_s^2\langle f_i,\nabla^2\phi\rangle
+2\mathbf v_i\!\cdot\!\langle\nabla_{X_i}f_i,\phi_t\rangle
+v_i^av_i^b\langle\partial_{X_i^a}\partial_{X_i^b}f_i,\phi\rangle\right],
\]

where `h_i=∇_Xi〈φ〉_i`. Thus `D_i(t)` is solved rather than held at its static value. The body force is `D_i h_i`. Raw observables are emitted before numerical finiteness/stability checks; no desired force, mass or conservation value is an acceptance assertion.

An initial exact-free-wave splitting pilot generated a small numerical standing-source startup excitation. Its record and pinned source are preserved separately. The adopted joint-force Verlet update cancels the static Laplacian and source at initialization. At the same coarse pilot resolution its maximum energy change decreased from `1.7463586395038977e−07` to `1.730113274867051e−11`; momentum remained at roundoff. This is an integrator control, not a physical change to the source law. The resolved runs use the adopted scheme and include timestep refinement.

The production-independent run set uses primary `L=192, N=255, dt=0.15`, separate `dt=0.075`, `N=383`, and `L=256,N=383` controls, and a nonzero relative tangential-speed control of `0.02`. The observation window is `t≤24`, shorter than the nearest periodic cross-image flight time. Static images already present in the initial field are measured explicitly; absence of wrap-around does not remove them. Local self-dressed masses are also reported as an **adiabatic benchmark**, distinct from the complete retarded two-mouth field dynamics.


## 11. What the live PDE comparison can establish

**Historical interpretation before the causal follow-up:** the measurements in §§11–12 remain unchanged; the unresolved-comparator disposition is superseded by §§13–15.

The action-derived force, dynamic mean-drop constraints and material-plus-field momentum are evaluated directly. They do **not** make `F_static/M_isolated` the exact acceleration of a retarded, interacting field/body system. The Level 3A kinetic term retains only isolated masses. Its unexpanded static potential includes shielding, while its kinetic term omits finite-separation mutual inertia and history-dependent response. These are different levels of approximation. Accordingly the PDE records both the isolated-mass static benchmark and a local self-dressed benchmark, without assigning either as its body inertia.

The local benchmark is

\[
M_{\mathrm{local},i}=M_{\mathrm{body},i}
+\frac{\rho_3q_{i,\mathrm{static}}^2J_{ii}}{3c_s^2}.
\]

It includes the static box-dependent self dressing but omits mutual and retarded effects. Multiplying a measured acceleration by an open/periodic static force ratio, or by a local-mass correction, gives a **model-dependent diagnostic**, not a new open-domain trajectory. Two separations do not determine an independent asymptotic fit with controlled higher-order terms.

There is also a preparation limitation: every run starts with the stationary two-mouth field and `φ_t=0`, including the curved control. The window `t≤24` allows local self-field adjustment but ends before a new disturbance crosses the original separation 40 or 80. It is therefore not a demonstration of an adiabatically established interacting orbit. An observed transverse component during this startup cannot, by itself, be assigned to steady drag. The curved run has no separate curved grid/timestep refinement; the radial controls bound the radial preparations.

The primary rim-bearing radial cases give late (`18≤t≤24`) acceleration/local-self-benchmark ratios `(0.9925269630330957, 0.9681495741567615)` at separation 40 and `(0.9958709117038568, 0.9824872862608424)` at separation 80. These discrepancies exceed the measured radial mesh and timestep changes. At separation 40, increasing the box changes those ratios to `(0.9935243744747368, 0.9725352270831854)`: the heavier mouth still differs by percent levels. This is an unresolved dynamical comparison, not evidence that a force has been lost from the conserved momentum budget.

The raw final acceleration ratios between the primary separation-40 and separation-80 runs are `(7.3768924342233575, 7.045794183721862)` for zero rim and `(7.22054023347528, 7.005390517406287)` for the rim branch. The current-separation inverse-square ratios are respectively `4.179061545221719` and `4.115600715947184`. Static periodic images strongly affect the wider pair. Thus the raw PDE trajectories do **not** verify an open-domain ratio of four. The directly demonstrated asymptotic convergence is currently the Level 3A result.

For the primary rim-bearing separation-40 run, the maximum energy error divided by kinetic-energy transfer is `1.6662918092053401e−6`, and the total momentum change is `3.1063209853328076e−19`. Halving the timestep reduces the absolute energy error from `9.85103665307463e−12` to `2.4880167370788797e−12`. These are useful numerical conservation checks, independent of the unresolved acceleration comparison. The curved run's late transverse/radial acceleration fraction is `0.006776371978573756`, with energy error/transfer `0.0001685226254889818`; it is reported as a transient observation, not a zero-drag measurement.

The appropriate endpoint is a conditional effective-model result with a remaining fidelity obligation: compare the live PDE with a consistent retarded finite-separation kinetic reduction and a matched initial preparation, then establish an open-domain convergence bound. No new constitutive law, target adjustment, or additional investigation is introduced to remove the discrepancy in this batch. Formal two-leg review remains pending, and a full 0PN closeout is **not** claimed.


## 12. Final box control, numerical bounds and reproducibility

All 11 configured PDE cases completed successfully, including the separation-80 `L=256,N=383` control. No production simulation was launched. The [combined M3 manifest](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_m3.json) records exact guarded commands, literal stdout, source hashes, the immutable prediction hash, effective memory/swap limits and exit outcomes. The [PDE reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_wave_summary.json) and [comparison figure](figures/zero_pn_effective_wave_live.png) preserve raw and diagnostic comparisons separately. Primary and timestep cases used 6 GiB caps; grid/box cases used 12 GiB; reductions used 2 GiB. All used zero swap and no deadlines. Local guard/process records remain outside the durable package.

| Radial control | Initial separation 40 | Initial separation 80 |
|---|---:|---:|
| Maximum late fractional acceleration difference, timestep | 0.0000030446535393067703 | 0.0000015387991113373214 |
| Maximum late fractional acceleration difference, mesh | 0.00018275258079290395 | 0.00018262139393370732 |
| Maximum late fractional acceleration difference, box | 0.003844488216107297 | 0.3587756474681356 |

Each entry is the maximum over both mouths and sampled late times of `abs((a_primary−a_control)/a_control)`. The box comparison changes both `L` and `N`; the separate fixed-`L` grid control measures the much smaller resolution effect. The box change is a sensitivity measurement, **not** a rigorous bound on the remaining infinite-domain error.

At separation 80, the initial static box/open force ratio changes from `0.5995734093691885` to `0.9274265809171796`. The larger-box late raw `G/G_isolated` values are `(0.8708221251810956, 0.852661246239216)`, and the local-self-benchmark acceleration ratios are `(0.9969208995826313, 0.9869896581499548)`. Even this box is not effectively infinite for the static force. Its maximum energy error is `5.63209201498438e−13` and momentum change is `1.3627904254691962e−19`.

Across all 11 cases the maximum momentum change is `9.50241703496219e−19`, and maximum sampled mean-drop error is `1.0844797282416607e−13`. The largest energy error/transfer is `0.0001685226254889818`, in the curved startup. Its plotted early transverse acceleration briefly exceeds the radial acceleration; the much smaller late mean quoted in §11 is not a bound on the whole startup or evidence of zero steady drag.

Across all 72 ODE trajectories the maximum closed-energy error is `1.3877787807814457e−17`, momentum norm `1.21217487951527e−19`, and angular-momentum error `9.71445146547012e−17`. The combined manifest also records free inverse-separation fits for radial, reflected and curved runs, both bodies, both rim branches and both radius preparations, together with sampled radius-stationarity residuals. These are measurements of the stated leading kinetic model.

**No further simulation is launched.** The complete configured set of numerical preparations is saved, with the held-width PDE and leading-kinetic ODE limitations explicit. Establishing the requested full dynamical closeout remains blocked by the unresolved retarded acceleration comparison and insufficient open-domain convergence. Formal two-leg review is pending; all current work remains uncommitted against `89ab484e`.

## 13. User-authorized causal comparator

**This follow-up revisits the interpretation in §§11–12 without changing the PDE or its action.** The original eleven raw trajectories are reused. The preceding reduction, figure and M3 manifest are preserved with an `_instantaneous` suffix. The [causal comparator module](../tools/zero_pn_effective_causal_comparator.py) is called only by the guarded reduction script. It is not an additional force term in a trajectory.

For each saved current position, the initial partner field is evaluated on that run's actual odd Fourier grid:

\[
\mathbf g_{ij}^{(0)}(\mathbf X_i(t))
=\frac{1}{V}\Re\sum_{\mathbf k\ne0}
\frac{i\mathbf k}{k^2}
\exp[-(\sigma_i^2+\sigma_j^2)k^2/2]
\exp[i\mathbf k\cdot(\mathbf X_i(t)-\mathbf X_j(0))],
\quad
\mathbf F_{i,\mathrm{frozen}}=D_i(t)q_j^{(0)}\mathbf g_{ij}^{(0)}.
\]

The initial source coefficient is the static preparation's `D_static_box/ρ₃`, which actually generated the initial field; the multiplier subsequently measured by the constrained moving system need not be numerically identical. Reflection symmetry permits evaluating the real sum as products of cosines and their derivatives, retaining every represented mode and avoiding a full time-by-grid array. Both curved and radial positions are evaluated in three dimensions. The independently computed initial solver force supplies a zero-time gradient cross-check after accounting for this distinction in multipliers.

The proposed causal mass is

\[
M_{i,\mathrm{causal}}(t)=M_{i,\mathrm{body}}
+\frac{D_i(t)^2}{\rho_3}\frac{1}{12\pi R_i c_s^2}.
\]

Its diagonal is the open-space `Jᵢᵢ=1/(4πRᵢ)`, rather than the periodic static diagonal. The gradient sum is exact for the specified finite spectral grid. Identifying the frozen initial partner field with the partner contribution to the evolving field, and replacing the self-history by this algebraic mass, are the physical approximations being tested. Neither is imposed on the PDE. A Gaussian kernel has noncompact tails, and spectral truncation does not preserve a mathematically sharp light cone; `t=d/c_s` is a nominal crossing scale. The comparator therefore must not be called an exact full retarded solution.

Every saved state emits the frozen force, its projection on the current separation axis, causal mass, instantaneous-current-position causal-mass comparison, momentum components, and velocity/acceleration expansion parameters. The specifically requested negative diagnostic `−D_i(t)q_i^(0)[X_i(t)−X_i(0)]/(3V)` is emitted separately; it is not included in the primary frozen-force comparison. An additional explicitly labeled ratio shows the effect of adding that diagnostic. No coefficient is fitted to reduce the residual.

The ratios use the **observed** `X_i(t)` and `D_i(t)`. They test a causal explanation of a computed trajectory, rather than constitute a second independent trajectory prediction from isolated initial calibration alone. All previous raw and instantaneous local-self-dressing fields are retained unchanged.

The [existing-run causal reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_wave_causal_existing.json) gives, over `18≤t≤24`:

| Existing `L=256` preparation | Mean ratio, body 1 | Mean ratio, body 2 | Maximum absolute fractional discrepancy, either body |
|---|---:|---:|---:|
| Separation 40 | 1.0006214609727986 | 1.0005366713563233 | 0.0007550780084089048 |
| Separation 80 | 1.0001101012321585 | 1.000202564537937 | 0.00029628834881423316 |

At `t=24`, the separation-40 ratios are `1.000755078008409` and `1.0006729531689456`; the separation-80 ratios are `1.0001321263660952` and `1.0002962883488142`. This supports the causal interpretation of the earlier percent-level mismatch in these radial preparations. It does not erase startup transients: the zero-rim primary cases, for example, have late-window maximum fractional residuals `0.0021494681612201916` at separation 40 and `0.0013289188127971752` at separation 80. All eleven runs and both bodies are retained in the saved reduction.

The raw separation-40/separation-80 acceleration ratios at `t=24` change from `(7.22054023347528, 7.005390517406287)` in `L=192` to `(4.628745011253238, 4.485268468432928)` in `L=256`, without image multipliers. The completed `L=384` pair and longer crossing control are reported in §§14–15. Finite-separation held-width shielding, evolving dressing and the changed actual separations remain distinct from numerical image error; a raw ratio at finite separation is not required to be exactly four.

## 14. Completed causal wave-crossing control

The unchanged PDE was evolved to `t=60` for `d_initial=40,L=256,N=383,dt=0.15`, with the original held radii and a 12 GiB cap. The nominal direct crossing is at `t=40`; the initial cross-image flight time is 216. The [crossing reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_wave_crossing_check.json) retains both comparators across the full trajectory, including their failures outside their intended regime.

| Comparison window | Comparator | Mean ratio, body 1 | Mean ratio, body 2 | Maximum absolute fractional discrepancy |
|---|---|---:|---:|---:|
| `18≤t≤24` | Frozen partner / open self mass | 1.0006214609727986 | 1.0005366713563233 | 0.0007550780084089048 |
| `50≤t≤60` | Instantaneous position / open self mass | 1.002991172204207 | 1.0059044214650075 | 0.00612169927005235 |
| `50≤t≤60` | Frozen partner / open self mass | 1.0394050207294672 | 1.145616221638564 | 0.17475745298665957 |

The late post-crossing instantaneous discrepancy (`0.00612169927005235`) is below the user's approximate 1.5% stop allowance **without adding a box-error allowance**. The measured relative speed squared in sound-speed units ranges from `0.011630217189942926` to `0.017172060987366147` over those nine samples. **Qualification from review:** exact collinear Liénard–Wiechert forcing has no `O(v²/c²)` term along the radial axis (leaving `O((ad/c²)²)`), so the `0.61%` residual must not be attributed specifically to `v²/c²`. Moreover, while the pre-crossing window (`18≤t≤24`) cleanly discriminates open self-mass (`≤0.076%` at `L=256`) from static box self-mass (`0.99%`) and current-position forcing (`2.4%`), the post-crossing window (`50≤t≤60`) discriminates instantaneous-position forcing (`0.61%`) from frozen forcing (`17.5%`), not open vs box self-mass (`0.61%` vs `0.49%`). It is not an independent velocity/acceleration scaling sweep or a proof that each coefficient vanishes in general three-dimensional motion.

The maximum absolute energy error is `1.3790504849175989e−10`, or `3.422970337938686e−6` of kinetic-energy transfer. The maximum total-momentum change is `1.3883688052664217e−18`, and maximum sampled mean-drop residual is `4.644548634580303e−14`. No material degradation relative to the earlier controls was found. Material and field momentum are stored separately throughout the crossing, and their sum `ΣM_body v + P_field` stays at roundoff (consistent with the dynamics; note that inserting `M_isolated` into both dynamics and momentum still conserves total momentum while lowering `G`, so the direct dynamical test against double-counting carrier inertia is the pre-crossing acceleration agreement, not momentum conservation alone).

The numerical observations resolve the earlier short-window instantaneous-comparator discrepancy at the requested approximation level. The remaining three-box analysis uses **raw** trajectories; neither the frozen comparator nor static image multipliers replace those trajectories. The completed separation-80 `L=384` control is included in §15.

## 15. Three-box finite-box behavior and final disposition

Both requested `L=384,N=511,dt=0.15,t_end=24` runs completed within 28 GiB caps. Their grid spacing is `0.7514677103718199`, closely matching the primary `192/255` grid; no parameters were substituted. The longest new run remains below the cross-image flight time. The guard recorded zero swap and no deadlines for every job. The final [reduction](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_wave_summary.json) and [combined manifest](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_m3.json) include commands, literal stdout, source pins, raw causal force/mass quantities, all three raw box comparisons and the crossing observations.

The raw `t=24` ratios of separation-40 to separation-80 radial acceleration are:

| `L` | Body 1 | Body 2 | Current-separation inverse-square ratio |
|---:|---:|---:|---:|
| 192 | 7.22054023347528 | 7.005390517406287 | 4.115600715947184 |
| 256 | 4.628745011253238 | 4.485268468432928 | 4.110261387332591 |
| 384 | 4.070866843926344 | 3.945100415320329 | 4.10647939025677 |

Both raw ratios decrease across the three boxes, without image multipliers, local-mass corrections, or continuum replacement trajectories.

The corresponding raw `G_from_a/G_isolated` values are:

| `L` | `d_initial=40`, body 1 | `d_initial=40`, body 2 | `d_initial=80`, body 1 | `d_initial=80`, body 2 |
|---:|---:|---:|---:|---:|
| 192 | 0.9844088805991712 | 0.9316115643141752 | 0.5610984445451584 | 0.5473129886976905 |
| 256 | 0.9807375431755015 | 0.9300323123915402 | 0.8708813393309545 | 0.852273599562294 |
| 384 | 0.9641615512086468 | 0.915930906944918 | 0.9725961793182994 | 0.9533981385270003 |

The separation-40 values decrease across the three boxes (with a *larger* second step, `−0.0037` then `−0.0166` on body 1); the separation-80 values increase and cross the open static causal-mass benchmark `(0.9597797321922292,0.9441535080699069)` (at `d=40`, the benchmark is `(0.918707982108423,0.8891460886845912)`). These static benchmarks use the infinite-space two-mouth capacity matrix and current-intake open self mass, while retaining held widths; they are algebraic references evaluated at observed separations, not independently evolved causal trajectories.

Finite-separation shielding and self dressing mean that even an open held-width pair does not have exactly the isolated source strength and inertia. Its instantaneous open-static acceleration ratios with causal self masses are `(3.9307512626626493,3.8672313950035617)` at the final box's sampled separations. The isolated-mass static ratio is `3.8486280121350744`. None should silently be identified with the evolving causal trajectory, or with exactly four at finite radius/separation. The instantaneous references and frozen pre-crossing references answer different questions.

**Residual finite-box bias and scope qualification (review finding B2):** the final box's initial static box/open force ratios are `1.0696810587620165` (`+7.0%`) at separation 40 and `1.029316074794632` (`+2.9%`) at separation 80; their ratio `1.039` accounts for essentially the entire `3.6%` gap between raw `4.071` and the open static causal-mass ratio `3.931`. Independent periodic-sum checks show that the static zero-mode bias decays asymptotically only as `~+28/L` (for `d=40`: `+6.97%` at `L=384`, `+3.60%` at `L=768`, `+1.81%` at `L=1536`), and is **non-monotone** at `d=80` (`−40.0%` at `L=192`, `+2.93%` at `L=384`, `+3.22%` at `L=768`, then `1/L`). Reaching `<1.5%` static box bias requires `L ≳ 1900`. Therefore, the three-box sequence establishes **consistency with the independently computed static periodic-box bias** rather than establishing open-domain convergence. The final raw acceleration-ratio differences relative to the open static causal-mass benchmarks are `0.03564600553452002` and `0.02013559892417449`, down from `0.8329768845668066` and `0.8076108443862853` in the primary box.

For the new separation-40 box, the maximum energy change is `8.858788702603704e−12`, momentum change `4.833848016136561e−19`, and integrator position-constraint residual `5.3165805091737184e−14`. For the new separation-80 box, energy error is `8.082770563966335e−13` (`2.272820620857799e−6` of kinetic transfer), momentum change `1.8404754787082424e−19`, and sampled mean-drop error `1.7900611548604672e−13`. Across all fourteen runs the largest sampled mean-drop error is `2.1222953949795453e−13`; these independently recomputed diagnostics include the initial spectral preparation and differ from the integrator's internal constraint residual. The recorded maxima in both new large boxes occur at `t=0`; their integrator maxima are `5.3165805091737184e−14` and `9.920536614416164e−14`, respectively. They remain negligible compared with `Δφ=0.02` and do not indicate material constraint degradation.

The frozen-force zero-time independent cross-check has maximum absolute difference `4.1674021004911577e−19` across the fourteen preparations. Every original raw trajectory's hash and every original instantaneous run-summary record is unchanged. The earlier reduction source and outputs are retained with `_instantaneous` suffixes (note on historical snapshot provenance: `zero_pn_effective_m3_instantaneous.json` retains hashes of three pre-follow-up collector/config files that were subsequently updated in place when building the current `zero_pn_effective_m3.json`; every active file hash pinned by `zero_pn_effective_m3.json` and `zero_pn_effective_m3_build.json` matches the working tree); the first causal-reduction source is separately pinned as `zero_pn_effective_wave_summary_causal_stage1.py`, matching the hashes recorded by the existing-run and crossing reductions.

**Final disposition (review folded, 28 November 2026):** reviewed by one fresh non-author leg (Claude Opus, with independent derivation scripts, an independent full-FFT RK4 PDE cross-check, and mandatory FORM ablations) plus orchestrator verification; the Grok second leg was waived by the user due to login unavailability. All computed physics under the stipulated action was independently verified, and all three blocking claim-precision findings (B1: reserved `(7,10)` is a linear-homogeneity check, not an independent prediction; B2: three boxes track the `~+28/L` static periodic-box bias rather than proving open-domain convergence; B3: the analytic `1/d` expansion supports the asymptotic 0PN limit, while the 72 ODEs verify numerical integration and the 3-point quadratic is exact interpolation) plus non-blocking notes (exact `G_eff M/(Rc²)=1/(1+ζ)` compactness, collinear LW residual wording, momentum bookkeeping attribution, and `_instantaneous` snapshot provenance) have been folded into this record and the summary report. All claims remain conditional on the specified effective action and held-width PDE preparation. The curved run remains a transient startup observation, and uniform box return does not resolve `R-S14a-01`. No further test or repair is launched; the uncommitted M1–M3 package is ready for user checkpoint commit approval.

The [final scientific-reduction build record](../../../research/pde_ledger_v3/_measurements/zero_pn_effective_m3_build.json) separately pins the combined manifest, its collector/configuration, exact guarded collection command, literal emitted quantities and verified limits, avoiding a self-referential artifact hash.
