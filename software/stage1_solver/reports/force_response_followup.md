# Three standalone force-response follow-ups

27 November 2026. **Working results checkpointed at the user’s request; independent and formal review pending.** Base: `355da7a16bfbe46bfffeb60c51eb8aa8a3f32a57`. The reviews of the [preceding batch](force_response_experiments.md) do not review this batch. No production throat state was loaded or modified: R4 remains paused at accepted outer step 10, radius 3 remains blind.

Deliverable: test density-mismatch inertia and scalar force, one-sided optical loading and a concrete clock, and a lossless contact coupled to a live exterior, using three standalone preparations.

## Findings and scope

- Equal-density order conversion avoids the half-space logarithmic inertia in the prescribed-profile model. Any nonzero density jump restores it with coefficient proportional to the jump squared; the crossover can be extremely distant.
- One-sided reversible bulk loading slows the low-frequency guided branch when the ordered layer thins. Its dispersion grows strongly toward resonance. A clock's response also depends on its length law, so this is not a clock-redshift derivation.
- A smooth contact pulse can leave oscillatory energy in the **bare exterior** zero-mode projection without exciting the **coupled system's** exact zero modes. Losslessness does not imply all energy disappears when the drive stops.

All equations evolve in **substrate time `t`**. Operational time `τ` is read from a physical oscillator's ticks. No metric or clock factor multiplies the substrate equations, flow, or conversion dynamics.

![Density mismatch, optical susceptibility, dispersion and live energy partition](figures/force_response_followup.png)

## 1. Conversion inertia and the optical scalar force

The imposed three-dimensional profile has Fourier transform
`η_k = −exp(−k²/2)/k²`, with Gaussian core length one, far amplitude `η≈−A/r`, `A=1/(4π)`. The infrared cutoff is `k_min=2π/L`; this is a spectral cutoff, not a solved finite box. Local conversion inertance `I_ord=1` acts alongside the obligatory bulk flow from density mismatch `δ`, with `ρ_bulk=1` and `s=δ ∂tη`. The two kinetic costs add; they are not alternative routes selected by minimization.

For translation along one axis, angular averaging gives

\[
M_{\rm local}=\frac{1}{6\pi^2}\int_{2\pi/L}^{\infty}e^{-k^2}dk,
\qquad
M_{\rm bulk}=\frac{\delta^2}{6\pi^2}\int_{2\pi/L}^{\infty}\frac{e^{-k^2}}k dk.
\]

The local infinite-volume limit is `0.014965593510430546`. At `L=10⁹`:

| Density jump `δ` | Bulk added mass | Total added mass |
|---|---:|---:|
| 0 | 0 | 0.014965593404327248 |
| 0.01 | 0.000031404130943069484 | 0.014996997535270317 |
| 0.1 | 0.003140413094306948 | 0.018106006498634197 |
| 1 | 0.31404130943069475 | 0.329006902835022 |

Restoring dimensions, the divergent contribution is `(8/3)ρ_bulk δ² A² ln L`, with a core-dependent length inside the logarithm. Equating the bulk contribution to the *infinite-volume* local limit gives `log10 L = 3849.758155039599, 39.41186700124727, 1.2860332601292686` for `δ=0.01,0.1,1`, respectively. These are mathematical extrapolations of an unscreened continuum law, not physical distance predictions. Screening, compressibility and conversion dynamics can end this regime. The imposed profile and local inertance still need independent material measurements.

For the force cross-check, gradient energy alone is insufficient to infer attraction. Add the explicit reciprocal source law

\[
E=\frac12\int T_H|\nabla\eta|^2d^3x-\sum_i h_i\eta(\mathbf X_i).
\]

Matching `α_H η/H₀ = −2GM/(c²r)` requires

\[
A=\frac{2GMH_0}{\alpha_Hc^2},\quad h=-4\pi T_H A,\quad
U_{12}=-\frac{h_1h_2}{4\pi T_Hr}.
\]

The gradient-energy cross term alone has the opposite, positive sign; the source interaction supplies the rest of this on-shell energy. With that additional law, identical throats attract with

\[
\boxed{\frac{|F_{\rm scalar}|}{|F_{\rm grav}|}
=\frac{16\pi G T_HH_0^2}{\alpha_H^2c^4}
=\frac{4\beta_H}{\alpha_H^2}},\qquad
\beta_H=\frac{4\pi G T_HH_0^2}{c^4}.
\]

Mass cancels. At the low-frequency optical point below, the ratio is `122.56854031493845 β_H` for one loaded face and `56.78426994837139 β_H` for two. This is a cross-sector constraint conditional on a target-matched optical amplitude and reciprocal source coupling, not a derived throat force. Independently measuring `T_H`, the source coupling, and drain gravity would make it discriminating. An observed total gravitational normalization must include this force consistently rather than adding it twice.

Keeping `K_ord≈0` while choosing ambient `H₀` requires a nearly flat local thickness potential, with a boundary/global material constraint selecting the background. A protected degeneracy or a specified tuning could provide that hypothesis. Pressure coexistence alone does not remove interface interactions or other thickness selection. For finite `K_ord>0`, these conclusions apply only well inside `sqrt(T_H/K_ord)`.

## 2. One-sided waves and a substrate-time clock

The flat ordered layer uses `C=2`, `ρ_s=ρ_b=4`, internal reference inertia `I_ref=8192`, and `ω₀=sqrt(C/I_ref)`. The sliding-reference bulk has

\[
\mu_b(\omega)=-\frac{C I_{\rm ref}\omega^2}{C-I_{\rm ref}\omega^2}.
\]

Its static modulus is zero, but it retains an internal elastic slip spring and inertia. With one free face and one welded bulk face, the guided condition is `C p tan(pH) = μ_b β`, where `p²=ρ_sω²/C−k²` and `β²=k²−ρ_bω²/μ_b`. Two loaded faces use the symmetric branch with `H/2`. This is a flat one-sided analogue, not the curved R4 mouth; one polarization and one guided branch were followed.

At `H=80`, the one-sided results are:

| `ω/ω₀` | `c_ph` | `c_g` | `α_H=∂ln c_ph/∂ln H` at fixed `ω` | `(c_ph−c_g)/c_ph` |
|---|---:|---:|---:|---:|
| 0.0001 | 0.5651096796933788 | 0.565109675871016 | 0.18065104936330864 | 6.76393078315709e-9 |
| 0.1 | 0.5631714400519621 | 0.5592672943373724 | 0.18226811219261788 | 0.006932428452389964 |
| 0.6 | 0.4203582581305785 | 0.1663324825591335 | 0.2272131236330046 | 0.6043078033036653 |

The full manifest includes seven frequencies from `10⁻⁴` to `0.6`. Two loaded faces at `10⁻⁴` give `α_H=0.2654091996458332`. Envelope-ray speed is `c_g`, not generally `c_ph`; its thickness sensitivity at the three displayed frequencies is `0.18065105791072905, 0.18550072770413464, 0.16288915720012132`. The low-frequency optical force check uses the regime where phase and group speeds agree closely.

Disconnecting the bulk leaves a depth-uniform free-layer mode with speed `0.7071067811865476` and zero thickness sensitivity. A welded purely viscous comparison, `μ_b=−i128ω` for the `exp(−iωt)` convention, gives slowing but only `0.005921446150007292` power survival per wavelength at `ω/ω₀=10⁻⁴`. The viscous control is not an admissible replacement for the selected zero-viscosity bulk. Within these tested laws, reversible torque storage dynamically coupled to finite inertia is what supports low-loss slowing despite zero static modulus. This is not a no-go result for other superfluid couplings.

For a concrete clock, impose reflecting ends separated by `L_clock`, with fundamental `k=π/L_clock`, and track its guided eigenfrequency under `H→H exp(±0.001)`. Material constants stay fixed. Compare a fixed length with a length proportional to thickness:

| Reference `ω/ω₀` | `∂ln ω_clock/∂ln H`, fixed length | Same derivative, `L_clock∝H` |
|---|---:|---:|
| 0.0001 | 0.18065105347578517 | −0.8193489397602788 |
| 0.1 | 0.18100455683325936 | −0.8120630093513672 |
| 0.6 | 0.08990647383995101 | −0.3057858553775135 |

All frequencies are per substrate `t`. Define a stationary calibrated clock by `dτ/dt=ω_clock(H)/ω_clock(H₀)`. Its rate can change oppositely to ray speed when its size changes. These reflecting ends and length laws are imposed, not throat-derived rods or clocks. At the lowest point the resonator length is `1136220.4276462079` in model units; the preparation is a uniform slab, not a compact clock in an inhomogeneous gravitational profile. Neither `A` nor `B` of a relativistic metric has been derived. In particular, the fixed-length low-frequency clock follows approximately the same fractional change as the wave speed, which does not independently produce the gravitational clock target.

## 3. Live exterior and zero-mode recoil

**Scope correction:** the `4³` experiment below put the slow protocols below the box's first acoustic mode, and its coupled-null energy check reconstructed velocities from a basis that had already omitted exact zero modes. It therefore did not independently test zero-mode leakage or in-band emission. The [larger-box, direct-coordinate correction and excited-contact release](force_live_band_cleanup.md) addresses both gaps. The stationary-contact algebraic statement remains conditional on its fixed attachment.

The periodic `4³` exterior uses the existing torsion lattice: 15 coordinates per cell, edge inertia 2, corner inertia 1, spring stiffness 8. All exterior coordinates are dynamical. A minimal one-link contact patch adds two site rolls of inertia 1 and energy

\[
E_{\rm contact}=\frac{4}{2}[q(t)+\chi_2-\chi_1-a_x(0)]^2.
\]

There is no drag. The drive acts reciprocally on the live edge and both rolls. This is a local bond of the earlier contact law, not a full mouth patch. The 962-coordinate coupled system has 259 exact zero modes and 44 positively stiff driven modes. The smallest driven frequency is `1.029841890299964`; the isolated relative-roll frequency is `sqrt(8)`.

The pulse is `q=0.001 sin⁴(πt/T)` on `0<t<T`, zero otherwise, for `T=10,40,160`. Angle, velocity and acceleration join smoothly to rest. The harmonic test has carrier frequency `0.02`, a four-cycle `sin⁴` envelope, and duration `1256.6370614359173`. Each evolution continues to `2T` in substrate time; these are physical observation windows, not execution deadlines.

Energy is projected onto the **bare exterior** Fourier eigenvectors: four zero-stiffness modes per nonzero wavevector, two acoustic transverse branches, and gapped modes, with homogeneous modes handled separately. Roll kinetic and contact potential energies complete the budget. Those bare zero modes differ from the exact nullspace after contact coupling.

| Pulse duration | Total energy at `2T` | Maximum bare-zero kinetic energy on `T≤t≤2T` | Transverse energy at `2T` |
|---|---:|---:|---:|
| 10 | 7.414807424994838e-9 | 1.6222104076012518e-11 | 7.097841755656757e-9 |
| 40 | 1.346971818700614e-14 | 1.0714050476593893e-16 | 1.3153136011268728e-14 |

For `T=10`, the largest energy–work discrepancy is `7.884191358439459e-17`; for `T=40`, `2.637261429291399e-19`. The `T=160` residual `9.66095621148485e-20` is only about five times its maximum work-balance error. Harmonic final energy `2.5981656328744275e-26` lies below its `6.118872287524254e-21` work-balance resolution; it is **not a resolved residual measurement**. During-drive and post-drive partitions are saved, including roll and contact energy.

Exact coupled-zero forcing is absent for a structural reason: with `K=K_bare+4vvᵀ`, a null vector must satisfy both the bare spring constraints and `v·z=0`. The drive force is parallel to `v`. Thus a system initially at rest acquires no momentum in that nullspace under this additive-angle drive. The numerical maximum null-force projection is `4.690692279041286e-15`; forcing projections below `10⁻¹¹` were discarded as roundoff. The null-energy diagnostic is consistent with this construction, not an independent long-time drift test.

The resolved finite-pulse result is **reversible ringing without exact-zero-mode drift**. The bare-zero projection need not vanish after stopping because contact coupling gives some of those directions restoring dynamics. This finite periodic box does not measure outgoing power in an infinite exterior; transverse-branch energy can return. General moving patches, nonlinear contact geometry, and the large-box limit remain open.

## Reproduction, validation and next decisions

The [manifest](../../../research/pde_ledger_v3/_measurements/force_response_followup.json) records source hashes, base revision, workload commands, guarded outcomes, raw JSON quantities and literal measurement stdout. All five runs used `scripts/s11c_guarded_run.py --pool`, zero swap and no execution time limit; memory caps were 2 GiB, except the 1 GiB logarithmic-crossover calculation. The three sector runs and two reductions exited successfully. Optical roots, live energy/work accounting and coupled-null projections passed their stated numerical guards. These checks are not independent review or convergence studies.

Sources: [three experiments](../tools/force_response_followup.py), [group-ray comparison and plot](../tools/force_followup_summary.py), [crossover calculation](../tools/force_followup_crossover.py), and the imported [exterior lattice](../tools/mouth_torsion_power.py). The original reduction-script source is preserved in the manifest under `source_snapshots_before_cli_cleanup`. The current scripts accept explicit `--input`/`--output` paths and can read the saved manifest directly; the [cleanup record](force_live_band_cleanup.md) records their validation.

The concrete connection to 0PN is a constraint on additional scalar attraction and on the inertia of a moving optical profile; neither supplies independent throat `C/M` or `D/M`. Before adopting these hypotheses, independently determine the conversion density jump, reversible bulk torque response, reciprocal thickness source coupling, and clock size law. A later large-box contact test could separate finite-box ringing from outgoing transport. No further calculation is launched here. The requested batch is complete; review remains pending. The user subsequently authorized a checkpoint commit of all working changes.
