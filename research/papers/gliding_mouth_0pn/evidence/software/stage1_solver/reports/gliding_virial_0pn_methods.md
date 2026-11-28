# Methods: gliding-sink and virial standalone tests

Working companion to the [findings](gliding_virial_0pn.md), against `0aac8d2c`. These preparations contain no production throat data. `R=3` is not a sampled state. A fitted exponent or symbolic identity is reported as a result, never used as an acceptance condition.

## Acoustic source, constraint and inertia

Write `q=D/ρ₃`, with positive `q` denoting intake, and use a normalized Gaussian `f_R` of width `R/sqrt(π)`. Its infinite-space self-potential averaged over that same profile is `q/(4πR)`, defining the capacity-equivalent radius. Its finite extent is not a rigid hole boundary.

The imposed action for the full-recoil preparation is

\[
L=\frac{\rho_3}{2}\int[c_s^{-2}\dot\phi^2-|\nabla\phi|^2]d^3x
+D\left[\int f_R(\mathbf x-\mathbf X)\phi(\mathbf x)d^3x-\Delta\phi\right].
\]

`X` is the front's collective coordinate and `D` enforces the fixed averaged drop. No additional front, collar or bare-coordinate kinetic term is included. Variation gives

\[
(\nabla^2-c_s^{-2}\partial_t^2)\phi=-q f_R,
\qquad \langle\phi\rangle_f=\Delta\phi.
\]

For steady translation at speed `u` along `x`, the Fourier denominator is `k²−u²k_x²/c_s²`. The periodic numerical version removes the zero mode, equivalent to a uniform compensating return source; its potential has zero spatial mean. The exterior is therefore a controlled bath approximation, not an isolated sink with exact outgoing conditions.

Define

\[
J(u)=L_{\rm box}^{-3}\sum_{\mathbf k\ne0}
\frac{|\hat f_R|^2}{k^2-u^2k_x^2/c_s^2},
\quad q(u)=\Delta\phi/J(u),
\quad \hat\phi=q(u)\hat f_R/(k^2-u^2k_x^2/c_s^2).
\]

The code separately sums

\[
E(u)=\frac{\rho_3}{2L_{\rm box}^3}\sum
(k^2+u^2k_x^2/c_s^2)|\hat\phi|^2,
\quad \frac{P_x}{u}=\frac{\rho_3}{c_s^2L_{\rm box}^3}\sum k_x^2|\hat\phi|^2,
\quad L_{\rm eff}(u)=-\frac{\rho_3\Delta\phi^2}{2J(u)}.
\]

Mass is compared using `P_x/u`, `2[E(u)−E(0)]/u²`, and `2[L_eff(u)−L_eff(0)]/u²`. Holding the source strength instead of the specified potential changes the energy derivative and must not be silently substituted. At zero source the homogeneous field is zero, so its energy and canonical momentum vanish; this is a statement about this restricted field model, not a demonstration that an actual order defect is massless.

A small harmonic displacement supplies the additional linear susceptibility

\[
M(\omega)=\frac{\rho_3q(0)^2}{c_s^2L_{\rm box}^3}
\sum\frac{k_x^2|\hat f_R|^2}{k^2(k^2-\omega^2/c_s^2)}.
\]

Frequencies at `0.05,0.1,0.2` times the box's first acoustic frequency probe the adiabatic inertia. This calculation intentionally measures reactive inertia below discrete poles, not radiated power. It is not the earlier in-band angular-radiation experiment.

The spectral controls are `(N,L_box/R)=(64,32),(128,32),(128,16),(256,64)`. Primary radii reuse the scale-covariant dimensionless Green integrals with physical `R`, `Δφ` and `c_s` restored; these are not four independently generated throat shapes. An additional fixed physical box of side 128 tests bath scaling. Its `N=128,R=1` kernel is underresolved and is labeled as such, not used for a converged amplitude claim.

## Rigid control and force routing

The spherical control occupies `R<r<L`, with `L/R=16,32,64` controls. Its static monopole is `φ₀=A(1/r−1/L)`, `A=Δφ/(1/R−1/L)`. Uniform suction is permitted, but translation obeys the rigid normal-velocity condition. Its first-order translating field is `u f(r) cosθ`,

\[
f(r)=\frac{r-L^3/r^2}{1+2(L/R)^3},\qquad f'(R)=1,\quad f(L)=0.
\]

The code also solves the degree-two radial correction to
`∇²φ₂=c_s⁻² ∂ₓ²φ₀`, with zero inner normal derivative and zero outer value. Gaussian angular/radial quadrature measures energy and canonical field momentum. The boundary impulse independently supplies `M₀=−(4πρ₃/3)R²f(R)`. This is a second-order weak-translation model, not a nonlinear draining sphere. Three translation speeds extrapolate away the leading finite-speed contamination. Quadrature orders 64, 96 and 128 are compared.

For a uniform externally maintained stream, varying the explicit front action yields the medium force
`F_X=D∫f_R ∇φ_ext d³x=D U_s`. `C` reports this force along the incident stream; an external holding actuator supplies its negative. The Gaussian normalization is numerically integrated. Separately, integrating the monopole/stream cross terms of `ρ v_i v_j+pδ_ij`, with `p_cross=−ρ U_s·v_sink`, gives incoming momentum `D U_s`. This is an **open-space control-volume benchmark normalized to the measured intake**, not a finite-periodic-box stress integral including its return reservoir.

The compared local exchange laws are explicit:

- Passive export: `F_X=0`, receiving horizontal momentum rate `D U_s`. The kernel trajectory is prescribed; its computed dressing mass is not automatically the defect's mechanical inertia.
- Front action: the variation above transfers horizontal momentum to `X`; the receiving port is assigned zero tangential momentum export. It may still receive normal fourth-direction momentum. Zero shear viscosity alone would not imply this routing: advected momentum must be redirected by the hypothesized conversion coupling.

The rigid control's quoted `C` similarly assumes the whole absorber retains entering horizontal momentum. It is computed from the enclosing stress flux, not identified with wall pressure alone. Its receiving-port momentum routing is a supplied capture condition; the archived pipe's measured near-unity ratio is not silently reused as a new measurement.

This evaluates two materially different laws, rather than deriving their difference from permeability. The receiving 4D flow, conversion kinetics, physical front inertia and nonlinear density changes remain unbuilt here.

## Virial family and conductance

The separate virial model uses the requested positive stored-energy functional and speed-weighted mass ansatz, with 45-digit arithmetic. A common `ρ₃=1`, `Δφ=0.02` is used. `B`, both radii, each wall term and all three speeds remain live. Equilibria are obtained from the derivative, not from setting energy shares equal in advance.

For the crossover diagnostic, adding resistances

\[
\mathcal R_{\rm access}=\frac1{4\pi\rho_3 R},\qquad
\mathcal R_{\rm conduit}=\frac{3H^2}{4\pi\rho_3 R^3}
\]

gives the reported interpolation. The second term is a straight 4D conduit of length `H` and three-ball cross section, using `ρ₄=ρ₃/H`; treating these two resistances in series is the added geometric hypothesis. It does not establish the true slab conductance in either transition regime. At pure `D∝R^p` without walls, virial stationarity gives `E_int=p E_flow` and consequently `D/M=2/[Δφ(c_s⁻²+p c_γ⁻²)]`. Changing `p` changes this ratio; a fixed exponent need not break universality.

Matched mass-ratio comparisons solve for the second stationary radius and its required `B`, rather than freezing a radius or equating mass ratio to radius ratio where area or conduit terms are present. The scan spans wall shares from zero through 10, `H=0.01,0.1,1,10,100`, `c_s/c_γ=0.25,0.5,1,2,4`, and separate wall-speed controls. The six-decade support scan uses 61 logarithmic samples plus separate targeted mass-ratio comparisons. Decimal strings retain the high-precision values; plotting uses converted floats.

## Pair construction and energy convention

The exact exterior capacity uses alternating image charges. A charge `q_j` at distance `s` from the other sphere's center produces image `−R_i q_j/s` at offset `R_i²/s` inside that sphere. Start with both central unit-potential charges `R_i`, and sum 90 reflections from each. Multiplying the summed capacity length by `4πρ₃Δφ` gives total intake. An independent equal-sphere series uses

\[
\mathcal C_{\rm pair}=2R\sinh\alpha
\sum_{n=1}^{90}\frac{(-1)^{n+1}}{\sinh(n\alpha)},
\qquad \cosh\alpha=d/(2R).
\]

The saved tail terms and differences expose truncation error. At `d/R_isolated=8,12,20,40,80,160`, the identical stationary branch is found by varying the common radius, then the full two-radius Hessian is evaluated to check local stability against unequal-radius motion as well. The independent symbolic image expansion keeps `R(d)` live and reproduces the cancellation through cubic order in the relaxed intake.

The tested radius functional is
`E_pair=½Δφ D_pair+B/R₁+B/R₂`, with fixed isolated `B` and fixed separation during radius variation. For the supplied constraint action in Test 1, its static field contribution to `L_eff` is `−E_flow`; this is compatible with a positive mechanical potential contribution in that particular effective model. The distinct algebraic Legendre expression `E_flow−Δφ D` must not be silently substituted as the same potential. Both are saved. Neither alone derives the power and reservoir accounting of a physical material conversion process. The earlier fixed-intake two-drain report uses a different preparation and remains valid in its stated scope.

## Artifacts and execution

Scripts: [acoustic and rigid experiment](../tools/gliding_sink_0pn.py), [velocity and fixed-box controls](../tools/gliding_sink_controls.py), [virial and pair experiment](../tools/virial_sink_0pn.py), [reductions and symbolic asymptotics](../tools/gliding_virial_0pn_summary.py), [plot-only layout](../tools/plot_gliding_virial_0pn.py).

Each numerical workload ran through `scripts/s11c_guarded_run.py --pool ... --memory-gib ... --log-directory ... -- python3 ...`, with zero swap and no time limit. Caps were 8 GiB for the primary spectral experiment, 4 GiB for its controls, and 2 GiB for virial, reduction and plotting jobs. The [manifest](../../../research/pde_ledger_v3/_measurements/gliding_virial_0pn.json) stores full invocations, effective limits, outcomes, source hashes, measurements and literal numerical stdout. Primary scripts take `--output`; reductions and plots take three explicit `--input` paths and `--output DIRECTORY`. They contain no hardcoded scratch paths. To reproduce from the durable manifest, export each run's `measurements` object into its own JSON file and pass those paths to the relevant reduction.

No numerical workload was run outside the guard. Desired universality, force ratios, exponents or binding agreement were not encoded as pass/fail assertions. Numerical checks are not formal or independent review, and the user-authorized checkpoint does not change this working batch’s pending-review status.
