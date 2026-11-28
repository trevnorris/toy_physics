# Gliding conversion sinks and virial 0PN universality

27 November 2026. **Exploratory working results based on `0aac8d2c`, checkpointed at the user’s request; independent/formal review pending.** Deliverable: compare open conversion-source inertia and recoil with a rigid draining sphere, then test radius stabilization, material sensitivities and two-mouth binding. R4 remains paused at accepted outer step 10; R3 was not sampled, and no production state was loaded or modified.

**Result:** removing the rigid wall eliminates its cubic added-mass term in the supplied acoustic source model. A particular reciprocal source action then permits universal isolated-mouth response. Neither permeability nor radial virial balance alone establishes universal free fall: recoil routing remains a material assumption, and the relaxed pair fails the binding-source test.

![Standalone inertia, response, virial sensitivities and binding-source comparison](figures/gliding_virial_0pn.png)

## 1. Open source versus rigid sphere

The experiment solves the linear acoustic translating-source equation spectrally in three dimensions, keeping the source-averaged potential drop fixed. Its Gaussian conversion profile has capacity-equivalent radius `R`; it is not an impermeable surface. The control is a rigid sphere with uniform suction and a no-penetration translation response, evaluated through second order in translation speed. Both use `ρ₃=1`, `Δφ=0.005,0.02`, `c_s/c_γ=0.5,1,2`, and radii `1,2,4,8`. All dynamics and frequency responses use substrate `t`. [Equations, boundary conditions and reproduction](gliding_virial_0pn_methods.md).

At `Δφ=0.02`, `c_s=c_γ=1`, the primary finite-box measurements are:

| Preparation | Radius | Intake `D` | Translation mass | Held-stream `C/M` |
|---|---:|---:|---:|---:|
| Rigid, full-recoil control; finite-speed mass | 1 | 0.2594347481674152 | 2.0960296343991436 | 0.12377437031885563 |
| Rigid, full-recoil control; finite-speed mass | 8 | 2.0754779853393215 | 1072.2954712443154 | 0.0019355467228924235 |
| Open source, full-recoil action | 1 | 0.2757426225471552 | 0.001838284150314368 | 149.99999999999991 |
| Open source, full-recoil action | 8 | 2.2059409803772416 | 0.014706273202514945 | 149.99999999999991 |

The rigid sphere's zero-intake mass scales as `R³`, with primary-box `M₀/R³=2.094299230057016`. Its total measured mass exponent is `2.999625963088794`. Its tabulated `C` is the whole absorber's momentum load under full horizontal recoil retention, not wall pressure alone or a new calculation of the archived pipe's receiver. The open source has fitted exponents `1.0` for intake and `0.9999999999999993` for field inertia. There is no field at zero intake, hence zero *carrier-field* `M₀`. This does **not** measure the inertia of a surviving order boundary, collar or material hole: none was added to this minimal source model. Reversible gliding does not itself imply zero acceleration inertia.

Canonical momentum, moving-field energy and the source action give the low-speed result

\[
M_{\rm field}=\frac{2E_{\rm flow}}{3c_s^2},\qquad
E_{\rm flow}=\tfrac12\Delta\phi D,\qquad
\frac{D}{M_{\rm field}}=\frac{3c_s^2}{\Delta\phi}.
\]

The energy estimate differs from the static momentum estimate by `8.549984540362487e-7` fraction at `u/c_s=0.001`; the lowest-frequency harmonic susceptibility differs by `0.0003872879223822956`. Additional rigid velocity extrapolations agree with boundary impulse plus acoustic inertia. These are frequency-domain and steady translating calculations, not a nonlinear time-domain throat simulation.

**Momentum capture is a separate result of the chosen law.** The passive-export preparation assigns all entering horizontal momentum to the receiving material and gives `C_defect/D=0`. The explicit order-front source action gives `C_defect/D=0.9999999999999993` by differentiating its local coupling. The enclosing open-space stress integral supplies incoming `DU_s`; the maximum absolute accounting residual over these preparations is `2.710505431213761e-20`. The receiving bulk's tangential transfer is prescribed in these two alternative local laws, not derived from a solved 4D receiver. The passive preparation's field dressing is not independently identified with a mechanical defect mass.

Thus full recoil with the measured field mass gives constant `C/M` and `D/M` across this family. At `Δφ=0.02`, changing `c_s/c_γ` from `0.5` to `1` to `2` gives `D/M=37.5,150,600`; each family remains radius-independent. This is common-material universality, not invariance under changing the material speed.

**Controls and limits:** refining the primary spectral grid changes intake by `−6.480338565761912e-8` fraction. Increasing box size from `16R` to `64R` reduces the intake's excess over the analytic infinite-space value from `0.21411461166730894` to `0.04637263420879201`. Absolute amplitudes remain finite-box quantities. The ratio cancellation survives because field energy and inertia share the same isotropic source integral. The rigid bath is spherical and the spectral bath cubic; their finite-box amplitudes are not identical preparations. The tested intake Mach numbers lie between `0.0003125` and `0.04`; nonlinear Bernoulli/compressibility corrections are outside this linear model.

## 2. Virial families, walls and different wave speeds

Here the user-specified mass ansatz is tested independently:

\[
E_f=aR,\quad E_w=S_{\rm area}R^2+S_{\rm len}R,\quad E_i=B/R,
\quad M=E_f/c_s^2+E_i/c_\gamma^2+E_w/c_w^2,
\quad a=2\pi\rho_3\Delta\phi^2.
\]

It uses `E_f/c_s²`, whereas Test 1 measures `2E_f/(3c_s²)`. The two tests therefore **do not yet form one derived particle model**.

At a stationary radius,

\[
B=R^2(a+S_{\rm len}+2S_{\rm area}R),
\quad
\frac DM=\frac{2a/\Delta\phi}
{a/c_s^2+(a+S_{\rm len})/c_\gamma^2+S_{\rm len}/c_w^2
+S_{\rm area}R(2/c_\gamma^2+1/c_w^2)}.
\]

With a common linear rim coefficient and no area term, this is exactly radius-independent **even for unequal but common speeds**. Speed equality is sufficient, not necessary. Different energy partitions or material coefficients can destroy the cancellation. Equal-speed baseline `D/M` is `50` without a rim, `45.45454545454545` for `S_len/a=0.1`, and `25` for `S_len/a=1`.

The six-decade `B` sweep yields a mass ratio of `1000`, as `M∝sqrt(B)` on this branch. Separate matched comparisons reach `100` and `1836`; the latter needs `B₂/B₁=3370896` in the baseline. An additional state reaches mass ratio `2000` at a support ratio of `4000000`. No claim of a 2000-fold mass span from exactly six support decades is made.

Define the symmetric spread as `2|r₂−r₁|/(r₂+r₁)`, with `r=D/M`. The manifest also records the signed baseline-relative change. Representative spreads are shown below, **rounded**:

| Perturbation, small state | 100-fold mass ratio | 1836-fold mass ratio |
|---|---:|---:|
| Area energy / flow energy `10⁻⁶` | 0.000148466487 | 0.002741194734 |
| Area energy / flow energy `0.01` | 0.573613169471 | 1.405185646573 |
| Common linear rim, any tested share | zero analytically | zero analytically |
| Conduit interpolation, `R/H=100` | 0.000299835061 | 0.000299864972 |
| Conduit interpolation, `R/H=1` | 0.544006879215 | 0.545450241678 |

The explicit interpolation adds a 3D access resistance and a 4D cylindrical-conduit resistance:

\[
D=\frac{4\pi\rho_3\Delta\phi R}{1+3H^2/R^2}.
\]

It is a diagnostic constitutive interpolation, not a solution of the actual slab. Pure power-law conductances can retain virial universality; it is the changing logarithmic slope across the crossover that breaks it here.

For small area share `η` and mass ratio `Q`, the leading signed change is

\[
\frac{r_2-r_1}{r_1}\simeq
-\eta(Q-1)\frac{2/c_\gamma^2+1/c_w^2}{1/c_s^2+1/c_\gamma^2}.
\]

This gives a symbolic tolerance bound for any specified allowed spread, rather than imposing an observational target as a guard. At equal speeds the coefficient is `−3η(Q−1)/2`. With small-state area share `0.01`, the 1836-fold spread changes from `0.811472643403821` to `1.5350652360380335` as `c_s/c_γ` changes from `0.25` to `4`. With equal partitions and no wall it stays zero analytically throughout that speed range. Separate `c_w` controls are saved too.

On the equal-speed linear branch, defining `κ=E_total/E_flow` gives

\[
\frac{2G_{\rm eff}M}{c^2R}=\frac4\kappa.
\]

The no-wall branch has `κ=2` and ratio `2`; a linear rim share of one gives `κ=4` and ratio `1`. This is a substantial compatibility constraint if interpreted with relativistic compactness. It is not a horizon calculation in this medium.

## 3. Does binding energy gravitate through intake?

Two independently constructed exact common-potential sphere series agree to the saved high precision. For each separation the relaxed branch varies both radii; the symmetric and antisymmetric radius Hessian eigenvalues are positive at the sampled stationary points. This checks local radial stability, not full shape stability or the global contact limit.

Let `x=R_isolated/d`. The symbolic far-separation expansion gives

\[
\begin{aligned}
\text{held:}\quad &\Delta D/(2D_1)=-x+O(x^2),
& U/(2M_1c^2)&=-x/2+O(x^2),\\
\text{relaxed:}\quad &\Delta D/(2D_1)=-\tfrac32x^4-6x^5+O(x^6),
& U/(2M_1c^2)&=-x/2+\tfrac12x^4+\tfrac32x^5+O(x^6).
\end{aligned}
\]

At `d=80 R_isolated`, relaxation gives `R=1.0126581623429993 R_isolated`. The intake fraction changes by `−3.85207931812508e-8`, while the binding-mass fraction is `−0.006249987321539695`, close to the Newtonian target `−0.00625`. Held radii instead give an intake loss exactly twice their energy-based binding fraction on this no-wall, equal-speed baseline.

**The relaxed pair binds with the desired leading mechanical energy but its drainage source does not lose the corresponding mass fraction.** The radius increase nearly compensates mutual shielding. This is a concrete failure of binding-source universality for the stated energy/intake construction, despite the isolated-family success.

The stored flow energy `½Δφ D_pair`, its Legendre expression `E_flow−Δφ D_pair`, and their changes are all recorded separately. They have opposite signs. Minimizing the latter plus `B/R` would not even stabilize the isolated no-wall branch. The reported binding follows the explicitly requested positive-flow-energy virial functional; a physical reservoir/order-front action must establish the correct mechanical functional and its work budget. This does not supersede the different fixed-intake accounting in [two-drain exterior energy](two_drain_energy.md).

## Disposition and artifacts

Keep the removal of rigid-wall inertia and the conditional virial scaling as useful possibilities. The open inputs are actual order-front inertia, local momentum transfer to the defect, a consistent energy-to-inertia law, and a coupling that makes composite binding energy alter the gravitational source. No production free-fall derivation or particle-family identification is claimed.

[Methods and reproducibility](gliding_virial_0pn_methods.md) · [Raw measurements, commands, source hashes and numerical outcomes](../../../research/pde_ledger_v3/_measurements/gliding_virial_0pn.json). All workloads used the guarded runner with zero swap and no time limit. Numerical outputs precede numerical-failure guards; no physical target was encoded as a pass/fail condition. The user authorized a checkpoint of these working results; review remains pending.
