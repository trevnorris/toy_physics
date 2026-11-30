# Stage 2 methods and resumption boundary

**Uncommitted working package against `a1dc79f9`, 30 November 2026 UTC. Reviewed by fresh Claude Opus + orchestrator verification (Grok waived by user); blocking wording findings (B1–B2) and non-blocking notes (N1–N4) folded.**

Sections 1–7 preserve the original Stage 2 baseline and its stop. Section 8 records the subsequently authorized closeout; its sharp-interface results supersede the unresolved sharp-interface question, while retaining the graded-interface obstruction.

All evolution uses substrate `t`. No clock factor rescales an equation. `D_EM` is electric displacement, not material intake. No production states or radius-three preparations are loaded. Paper 1 is unchanged.

## 1. Dual history-sheet variation

The action is `L=b |W_dot|²/2−|curl W+D_string|²/(2 epsilon)`. Its Euler–Lagrange equation is `B_dot+curl E=0`. With `D_string_dot=−j`, Ampère–Maxwell is an identity, and `div D_EM=div D_string`. Magnetic Gauss requires a divergence-free initial `B` and is preserved; it is not a new consequence fixing arbitrary initial data.

For a compact translating charge, a displacement variation gives

```
delta j = partial_t(q delta X f) + curl(q delta X cross v f)
delta D_string = -q delta X f - curl Lambda_history
Lambda_history(t) = integral_0^t q delta X cross v f dt'.
```

Keeping `W` fixed at both temporal endpoints leaves `q[E+v cross(B(t)−B(tf))]`. Holding the physical terminal `D_EM` fixed instead permits `delta W(tf)=Lambda_history(tf)` modulo curl-free directions; the field boundary term cancels the terminal magnetic term and yields Lorentz. The finite-difference check is a vacuum-wave test-charge variation at linear order in charge, not a self-consistent two-body derivation. This endpoint ensemble must accompany any claim of force derivation from the history action.

A simultaneous `D_string→D_string+curl Lambda`, `W→W−Lambda` preserves `D_EM`, but changes `B` by `−b Lambda_dot` and `j` by `−curl Lambda_dot`. The kinetic action changes by `−b W_dot·Lambda_dot+b|Lambda_dot|²/2`. Arbitrary time-dependent string-shape relabeling therefore is not a same-field/same-current gauge symmetry of this action. A compatible residual, including time-independent relabeling, remains. No new temporal sheet field has been added.

The compact-spring calculation integrates a one-cell Gaussian translation through a face: `Delta F_max=q erf[1/(2 sqrt(2) sigma)]³`. It computes an incremental history flux and its principal-branch spring cost; it does not calculate a fully relaxed Peierls barrier or prove permanent-string invisibility in the nonlinear compact model.

## 2. Real-coordinate monopole transport

The `32³` system has 491,522 coordinates, including two unforced free rolls. Its energy is `vᵀMv/2+K|Sx−offset(t)|²/2`, with spring stiffness 8, edge masses 2, and corner masses 1. Static equilibria and diagnostic mode decompositions use Fourier matrices; time evolution uses the complete sparse real-coordinate force and velocity Verlet. No null coordinate is projected out of evolution.

For each face, `sum(offset_corner)=D_string`, `sum(Sx)_corner=−curl a`, and physical `D_EM=curl a+D_string`. The current is `−D_string_dot`. The symmetric hop shares the offset among four springs; the asymmetric hop assigns the identical face flux to one spring. Gaussian translation uses cell-integrated densities and exactly compatible face currents. Its periodic neutralizer is explicit.

A structural distinction from Stage 1 is decisive: an additive rest-offset force is always `K Sᵀ offset`. Every bare null vector satisfies `Sz=0`, so its generalized force is zero even for asymmetric offsets. This predicts no bare-null excitation by the proposed single-spring control, while allowing gapped internal excitations. It does not prove mobility of a changing rank-one attachment.

Work is the trapezoidal integral of `−K(Sx−offset)·offset_dot`. The absolute `1e-10` work-error stop is checked after raw quantities are emitted. Primary nominal `dt=.04`; M1 refinement `.02`. Post-hop transverse and gapped energies are measured relative to the final static equilibrium. Zero-mode drift fits at roundoff have no resolved physical significance.

## 3. Live EM implementation and completed controls

The odd-rFFT solver evolves all three components of `W`, `H`, and `D_string` separately for each source, plus freely moving Gaussian centers and velocities. It integrates

```
W_dot=H
H_dot=−curl D_EM/(epsilon mu)
D_string_dot=−j
M_body v_dot=q <E+v cross B>.
```

The same Gaussian supplies charge/current and samples force. There is no assigned EM inertia and no Coulomb/Darwin force in the evolution. The declared Lorentz body law is the endpoint-completed law of §1, not a microscopic derivation of the throat coupling. All Fourier components, including longitudinal and uniform current, are retained. RK4 integration has numerical energy/momentum/Gauss stops; the target `4/3` mass appears only in diagnostics.

Per-source fields allow direct partner magnetic-force observations. Static, open-self-mass, frozen-partner, instantaneous and finite-box Darwin fields are separate comparators. Finite Gaussian tails do not have a sharp causal edge. Uniform-background charge is explicit. For like charges the launched control is symmetric so its net current cancels; otherwise a fixed neutralizer's reaction would need accounting. Boosted nonzero-k initialization cannot make a nonzero uniform torus current strictly steady; no exact zero-startup claim is warranted for that harmonic sector or for mutual acceleration.

All seven EM runs completed: E1 attraction, E2 repulsion, E3 parallel/antiparallel boosted starts and static-field turn-on, and E4 grid and timestep controls. Their reduced comparisons and limits are below.

## 4. Live guided packet implementation and nonconvergence

A finite-volume positive quadratic action discretizes `rho U_dot²/2 + I_b theta_dot²/2 − C|grad U−theta|²/2` in the bulk and ordinary scalar shear in the slab. Horizontal and normal reference coordinates live on gradient edges. Fractional interface cells interpolate ordered/bulk energy and reference inertia consistently. In fully ordered cells, reference variables are energetically decoupled bookkeeping coordinates.

Implicit midpoint advances `U`, its velocity, both reference coordinates and their velocities. Algebraic Schur elimination is within a time step, not frequency-domain elimination of the physical references. Sparse factorization is performed once for each static thickness profile. The initial right-moving packet is constructed from the **discrete uniform-grid** eigenmodes. Its centroid and flux are subsequently measured from the live time-domain field.

Primary parameters: `C=2`, `rho=4`, `I_b=8192`, `H0=80`, `omega/omega0=.05`, 1,536 longitudinal cells, 241 transverse nodes, `dw=4`, thinning width eight wavelengths, nominal `dt=60`. The transverse outer boundary has free traction; outward flux must be measured on internal far-bulk planes, not inferred from that boundary condition. The coarse-grid group speed is `0.4698489638423754`, versus continuum `0.4825467979472303`: spatial refinement remains necessary before claiming precise continuum agreement. No parameter was retuned to remove this discretization difference.

Uniform, thinning, thickening, and refined uniform/thinning runs all completed after the user authorized correcting resource scheduling. The refinement doubles both spatial resolutions (`Nx=3072`, `Nw=481`) and halves the timestep (`dt=30`); it measures combined discretization convergence rather than isolating each error source. The two-component/polarization degeneracy is inherited from identical uncoupled scalar blocks, not separately measured by this scalar packet implementation.

## 5. Measured electromagnetic comparisons

All quantities below are from [the guarded reduction](../../../research/pde_ledger_v3/_measurements/charge_light_stage2_summary.json), with literal source lines pinned in the [manifest](../../../research/pde_ledger_v3/_measurements/charge_light_stage2_dynamics.json). The seven EM cases use `L=64`, Gaussian widths `sigma=(1.5,2)` for E1/E4 and `(1.5,1.5)` for E2/E3, separation 20, `c_gamma=1`, and `t_end=30`. E1 body masses are `(0.03,0.06)`, E2 `(0.03,0.03)`, E3 `(0.5,0.5)`. E3 imposed initial transverse velocities are `±0.05`. Reference `c_s`, `c_w`, `c` remain separately recorded; they do not enter this standalone EM evolution.

| Measurement | Result | Limit |
|---|---|---|
| E1 initial radial acceleration / open-dressed comparator | `1.6651374893524684`, `1.249426558507176` | Initially static self-fields supply no lag inertia; only non-EM body mass is assigned. |
| E1 mean ratio, `8≤t≤14` | `1.005970097820576`, `0.9984373716383058` | Frozen partner plus open self mass is an approximate diagnostic, not the full retarded solution. |
| E1 apparent added mass / `(4/3)E_E/c_gamma²`, same window | `0.9852743546705656`, `1.0080176669277454` | Uses live partner force divided by acceleration minus body mass; radiation and finite-volume effects remain. |
| E1 mean instantaneous/open-mass ratio, `25≤t≤30` | `0.9523404985892996`, `0.9164656943032438` | Resolved mismatch; not removed by grid or timestep refinement. Do not describe this as an exact post-crossing comparator match. |
| E2 initial accelerations | `−0.005526225085138411`, `+0.005526225085138411` | Symmetric like charges with an explicit uniform neutralizer. |
| E2 pre-crossing apparent added mass ratio | `1.0125690715539055` for both bodies | Same approximate interpretation. |
| E4 grid maximum acceleration difference / primary peak | `2.6525183368708763e−14` | Resolved Gaussian spectrum; no larger-box convergence control. |
| E4 half-step maximum acceleration difference / primary peak | `1.177790779765125e−08` | Conserved budgets improve with timestep. |

The magnetic comparison at common initial geometry is particularly clean: partner magnetic force on body 1 is `−4.1494686930242074e−07` (parallel) and `+4.1494686930242074e−07` (antiparallel). The difference is `−8.298937386048415e−07`, versus `−8.289337627707619e−07` for the finite-box Darwin comparator: ratio `1.0011580850933985`. The initial electric-force difference is zero. This is consistent with the higher-velocity corrections retained in the boosted fields versus the slow Darwin expansion; a velocity sweep was not performed. At later times the freely moving configurations differ, so subtracting total forces no longer isolates magnetism. The same charge enters the source and force throughout: no `q_T` or fitted `r_BA` exists.

The static-`B=0` turn-on has partner magnetic force near zero at `t=5`, then an outgoing startup pulse around the nominal `t=d/c_gamma=20` crossing. Its force/Darwin ratio is `5.152924207864874` at `t=20` and `1.170583872543583` at `t=30`. This is **not** a monotonic switch to the steady magnetic field. Gaussian tails smear a sharp causal boundary; mutual acceleration and the periodic harmonic sector remain present. The run ends before the cross-image time 44, but static image fields are already present initially.

Maximum absolute errors across these seven runs: energy `1.0875675360288994e−12`, total non-double-counted momentum `3.1953606427867716e−14`, magnetic Gauss `2.951803126083503e−18`. Maximum relative energy error is `4.0414851395992725e−11`; relative electric Gauss error is `8.78397776182714e−13`; maximum longitudinal `W` kinetic energy is `1.2591625127250662e−35`. No longitudinal mode was projected away. The supplied closed equations and their numerical budgets are tested; a unique microscopic action of a physical charged throat is not established.

## 6. Original Cartesian optical comparisons and retained obstruction

At `omega/omega0=.05`, the continuum slab comparator gives phase sensitivity `alpha_H=0.26617020537064945` and group-speed sensitivity `0.26769247782643857`; these are distinct from the strict low-frequency Stage 1 limit `0.265409...`. No clock-rate interpretation is attached.

| Uniform preparation | Measured energy-centroid speed | Discrete eigenmode group speed | Continuum group speed |
|---|---:|---:|---:|
| Primary | `0.46919751786643116` | `0.4698489638423754` | `0.4825467979472303` |
| Refined | `0.4791565770650546` | `0.47936146099289584` | `0.4825467979472303` |

The measured/discrete ratios are `0.9986134991751034` and `0.9995725899044599`; finite packet bandwidth and implicit-midpoint dispersion are retained. Continuum speed is approached, but even the refined discrepancy is about 0.7%, so “high-precision continuum agreement” has not been reached. Uniform bulk energy fractions remain near `0.2667`; far-bulk energy is a pre-existing evanescent tail, not automatically radiation. Net flux through internal far-bulk planes is negligible in these uniform preparations. The free outer boundary itself cannot establish an open-domain loss bound.

For thinning, the continuum group-speed integral predicts delay `2230.1754412579844`. The primary half-input detector-flux delay is `4349.257794201025` (ratio `1.9501863906041943`); the refined delay is `7598.691967306135` (ratio `3.4072171304244607`). No extrapolation to a claimed continuum delay is justified. Refined final fractions in the left, middle and right regions are respectively `0.03471317452380049`, `0.16031276352381932`, `0.8049740619523802`; detector net flux/initial energy is `0.7498738884590953`. These finite-window numbers do not constitute asymptotic reflection/transmission coefficients. The reference-plane cumulative flux decreases by `0.013389727158083953` after its maximum, resolving returning energy. Conditional flux mean arrival is biased when part of the packet has not arrived; it is saved but not used as a clean delay claim.

The coarse thickening case is particularly contaminated: detector net flux is `0.0974928761790487`, despite final right-region energy `0.9124932390037539`. Its wrapped centroid changes with a maximum secant `15.819401602592645` during `446398.208678648≤t≤448798.199047888`. This is a coordinate/wrap diagnostic failure, not a measured optical speed. A large fraction is turned back before the reference plane; the ordinary periodic centroid and final half-space labels misidentify returned/re-entering energy. The earlier status-update inference of a thickening speed-up is withdrawn. No clean thickening sign-flip or negligible reflection result is established.

Every optical run conserves its **global discrete Hamiltonian**, with largest relative error `3.824665167881665e−12`. This does not make the variable-thickness scattering converge. Flux is sampled via instantaneous fields and trapezoidal time integration, whereas exact global conservation is from implicit midpoint; a separate local discrete work/flux closure was not measured. Polarization equivalence follows only from the assumed identical scalar blocks.

A material/numerical interface obligation is now explicit. A fractional interface edge has energy `C[(1-f)|grad U|²+f|grad U−theta|²]/2` and reference inertia `f I_b`. Its harmonic modulus is `C[(1-f)−(omega/omega0)²]/[1−(omega/omega0)²]`. A partially ordered edge therefore carries a parallel ordered elastic component and an independent reference coordinate. This is not automatically equivalent to a sharp, interface-fitted boundary. The present data do not isolate whether the observed scattering arises from that representation, preparation, or another discretization effect. **No corrective change or extra PDE sweep was made.**

## 7. Original baseline scope, gravity gates and stop

| Assumption or microscopic obligation | What Stage 2 supplies | What remains open |
|---|---|---|
| Conserved charge history and temporal endpoint ensemble | Maxwell identities and endpoint-completed Lorentz variation | Physical charge generation, quantization, compact permanent-string invariance |
| Fixed angular spring operator with driven rest offsets | Actual monopole transport without resolved bare-null drift | A moving physical mouth/attachment with changing operator |
| Common charge/current and force normalization | Live magnetic reversal and causal pulse; no independent transverse coupling | Production throat coupling and material origin |
| Given finite Gaussian width and non-EM support mass | Dynamic field dressing and conserved field/body budgets | Radial stability and full throat mass derivation |
| Positive reversible bulk-reference law | Stable uniform guided packets with improving uniform dispersion | Converged variable-thickness interface and scattering |
| Identical optical polarization blocks | Conditional degeneracy | Independent material check of both physical polarizations |
| G1: universal stress-energy coupling | No new result | Scalar gravity's composition/velocity-source obstruction remains |
| G2: common metric, gapless tensor pair, locked GW/light speeds | No new result | No gapless spin-2 channel or universal speed-locking supplied |
| G3: scalar-drain screening/net-flux cancellation | No new result | Long-range scalar source remains an independent obligation |

This supplies useful charge/current mechanisms to test against the same medium's 0PN requirements, but no independent new gravitational normalization or equivalence-principle derivation. Do not treat it as completion of a unified charge/light/gravity action.

The run set and saved-data reductions are complete. Resource scheduling was corrected with user authorization; all final guarded workloads exited zero with swap disabled and no time limits. No completed evolution was replayed.

Stop for independent review with the optical obstruction preserved. A proposed next scoped test is an interface-fitted, boundary-safe optical preparation with local energy-flux closure; no such repair or new research line has been launched. Paper 1 is unchanged, R4 remains paused at step 10, radius 3 is blind, and all Stage 2 changes remain uncommitted.


## 8. Authorized sharp-interface/LW/unit-audit closeout — completed

All five specified sharp controls and their guarded reductions have completed. The primary sign and final refinement criteria were inspected from raw results and satisfied; no target-answer assertion was added. No completed Cartesian, EM or lattice run was replayed or edited. The original summary script remains unchanged: a new `charge_light_stage2_summary_closeout.py` appends LW data in a separate JSON while retaining all original summary fields verbatim. Original figures are retained as `*_pre_sharp.png`; the earlier manifest is retained byte-for-byte as `charge_light_stage2_dynamics_pre_sharp.json`.

### Sharp-interface discretization

`charge_light_stage2_guided_sharp.py` uses the specified fitted map, physical gradients and Jacobian. Every cell is pure slab or pure bulk, with no partial-order fraction. Only bulk cells have the two live reference coordinates. Bilinear cell-center gradients and lumped nodal masses define a positive semidefinite discrete stiffness and positive kinetic energy. This reduced quadrature has a checkerboard null direction, retained rather than projected out; its kinetic energy is emitted. A fixed-geometry implicit midpoint step eliminates each bulk reference locally and solves a symmetric nodal system. All fields still evolve in substrate time.

Local detector/reference and far-bulk fluxes are computed at the time midpoint from the **same cell forces and nodal mass partition as the Hamiltonian**. The diagnostics check strip-energy change against integrated detector/reference power and far-bulk energy change against internal normal power. This replaces the old instantaneous-flux/trapezoidal diagnostic without altering the continuum Lagrangian. The periodic domain is `L=16 W`, the packet begins near `x=−4 W`, and the observation window ends at the continuum travel time to `+4 W`; energy in `|x|>0.9 L/2` is explicitly recorded with a `1e−6` contamination limit. The global Hamiltonian stop is `1e−10`. This is not a proof of an infinite domain.

### Collinear Maxwell comparison (completed, no EM replay)

The [LW extension](../../../research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json) solves retarded time with a cubic Hermite interpolant constrained by saved positions and velocities. In the collinear point-charge limit, the transverse acceleration-field term vanishes, but the velocity field retains `(d/R_ret)^2(1−v_source²/c_gamma²)/(1−beta_r)^2`. The scalar-wave post-crossing benchmark is therefore not the Maxwell prediction: its field/source structure differs. No scalar correction or GR clock factor is inserted.

For `24≤t≤30` the E1 mean LW/instantaneous field factors are `0.956151854565983` and `0.9307102904123329`. Rescaling the existing periodic static-force/open-self-mass comparator gives live/comparator ratios `0.9961322546763046` and `0.9851191731572099`, versus instantaneous `0.9524536810420852` and `0.9168608725704591`. Replacing only the EM inertia by `gamma_target³ m_EM` changes these to `1.0022882245605609` and `0.986376523445155`. E2 gives `1.007290901835447` for both bodies, or `1.0118287395974883` with the diagnostic EM longitudinal factor.

The point-charge factor is exact in its declared collinear open-space limit. Multiplying a static periodic force by it is **not** an exact periodic retarded solution. **Review finding B1 (`k = 0` uniform torus field):** in E1, the opposite charges' net torus current builds a measured uniform electric field `uniform_E = −Σ q_i ΔX_i / (ε V)` (`−1.0459×10⁻⁵` at `t = 30`), opposing attraction by `3.3%–4.8%` over `24 ≤ t ≤ 30` (and `0.7%–1.4%` pre-crossing), while symmetric E2 has `uniform_E = 0`. Because `static_fields` omits `k = 0`, none of the emitted LW comparators include `uniform_E`; the near-unity raw E1 ratios (`0.996 / 0.985`) therefore partly reflect cancellation against this omitted torus field. Restoring `uniform_E` gives box-rescaled ratios `1.037 / 1.027` (E1) vs. `1.007` (E2) and frozen-image ratios `1.053 / 1.053` (E1) vs. `0.960` (E2) (or `1.062 / 1.059` vs. `0.972` with an analytic unretarded self-image estimate `−q²Δ/(3εV)`). Thus the collinear LW factor explains the sign and bulk of the old instantaneous mismatch, while leaving a `~3%–6%` periodic-box residual with opposite signs in E1 and E2. Gaussian self-force, radiation, image/harmonic sectors and fixed uncontracted support profiles remain separate limitations. These comparisons do not claim exact residual closure or fit any coefficient.

### Dimensional audit and conversion registry (completed)

The [symbolic audit](../../../research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit.json) emits `[M,L,T,Q,Theta]` exponents for the declared carrier, rim/internal, Maxwell, angular lattice, bulk-reference, control-volume and optical-interface laws. Three checklist identifications require correction or a specified amplitude convention:

- The 3D lattice angular gradient modulus has units `E/(L Theta²)`; the 4D bulk modulus has units `E/(L² Theta²)`. They cannot share one dimensionful `C_curl` without a projection.
- In physical lattice units, `c_gamma0²=K a_lat²/[4(I_edge+2J_corner)]`. The length factor is hidden by numerical `a_lat=1`.
- With angular amplitude `U`, reference `theta=grad U` has units `Theta/L`, and the coefficient multiplying `U_dot²` is angular inertia density, not mass density. A displacement convention requires `u=ell_U U` and `rho_U4=rho_4 ell_U²`. This is an amplitude-normalization obligation, not a numerical failure of the dimensionless solver.

Writing `g_q=q0/(2 pi Theta_unit)`, the 3D lattice continuum map is `W_EM=g_q U/a_lat`, `D_EM=g_q F_p/a_lat²`, `epsilon_EM=4 g_q²/(K a_lat)`, and `mu_EM=(I_edge+2J_corner)/(a_lat g_q²)`. It gives the supplied bare speed `1/sqrt(2)` for `(a_lat,K,I,J)=(1,8,2,1)`. Bulk loading, projection and eigenmode normalization remain necessary before identifying this with the guided optical mode. The numerical guide's low-frequency speed `0.484346` is in its own units, not automatically Paper 1's numerical `c=1`.

The pinned four-box registry is parameterized by independent length, time, mass/energy, charge and angular-amplitude scales. The existing calculations do not fix a unique SI conversion. A dimensional audit also cannot detect a missing factor of two or establish equal physical speeds: explicit two-face algebra gives `E_+ + E_−=2 E_face`, whereas the full uniform slab integral already gives `rho H0` and must not be doubled again. `rho_3=rho_4 H0` is the uniform mass projection; general guided mode coefficients require weighted integrals.

For the retained parallel-mixture law, the audit gives `M_parallel/C=[1−f−(omega/omega0)²]/[1−(omega/omega0)²]`, so `f*=399/400=0.9975` at the test frequency. A smooth transition through this fraction has a zero-modulus resonance under this local, lossless law. The saved-geometry reduction explicitly confirms which old edge profiles cross that fraction. A sharp coexistence boundary avoids these partial-order cells. This restriction applies to the tested parallel-mixture law; it does not establish a theorem ruling out every alternative transition-layer constitutive law.


### Sharp primary results and inspected sign gate

The [primary reduction](../../../research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary_primary.json) gives the following **measured** substrate-time delays, without any target-answer assertion:

| Primary preparation | Half-input delay | Continuum integral | Measured / continuum |
|---|---:|---:|---:|
| Thin, `Delta H/H0=+0.05` | `2171.4709302825504` | `2230.107524907699` | `0.9737068307378697` |
| Thick, `Delta H/H0=−0.05` | `−2043.1257956664776` | `−2096.733642698712` | `0.9744326861836224` |

The signs are opposite as required. The largest primary relative Hamiltonian error is `1.2694649850649924e−11` (below `1e−10`); largest local strip energy/flux residual is `9.907309698599855e−12`. The largest periodic-boundary energy fraction is `8.253375384807641e−12`, below the `1e−6` contamination limit. Net detector transmission is near unity. Negative reference-plane flux is at roundoff (`1.3921564616867195e−19` for thin), and final central-region energy is `2.310058858276312e−14` for thin, `2.5833951422484067e−14` for thick. These are finite-window diagnostic bounds, not exact statements of zero microscopic loss. Both specified refinements were therefore admitted, each with a 16 GiB cap, zero swap and no deadline. Their completed results and the final convergence comparison are below.

The saved Cartesian geometry check maps which profiles cross `f* = 399/400 = 0.9975` (a **zero of the effective modulus** `M_parallel/C = [1−f−r²]/[1−r²]`, linear in `f`, rather than a pole): uniform has no spatially varying `fx`/`fw`; coarse thin crosses `f*` only in `fx` while its varying `fw≤0.5`; refined thin crosses in `fx` **and** `fw`; coarse thick crosses in `fw` while `fx≤0.5`. The crossings belong to the continuous parallel-mixture profile: sampled cells need not equal `f*` exactly. **Review finding B2 (causal scope):** while this pattern is **consistent with** the earlier Cartesian delay failure and thickening reflection, no isolated single-variable control held the coordinate map, gradient stencil, reference placement, and flux bookkeeping fixed while varying only the interface law; the old failures are therefore consistent with crossing `f*`, not causally isolated to `f*` alone. Physically, a literal parallel-mixed partial-order layer with this lossless local reference law crosses `M_parallel = 0` at `chi_order=(omega/omega0)²=0.0025`, whereas a sharp phase-coexistence interface avoids partial-order cells. Alternative nonparallel or spatially dispersive transition laws were not tested. Note also (non-blocking review notes N1–N4): (N1) in `charge_light_stage2_guided_sharp.py` at this gentle `W = 8 λ` taper, delay sensitivity tests primarily the slab Jacobian `J = H(x)/H_0` (`J = 1` drives delay to `0`), while the `(s/J) ∂_ξ U` cross-term is confirmed via `O(h²)` physical energy convergence (`−1.1×10⁻⁴` with it vs. `+1.5%` without); (N2) zero static bulk shear (`χ_B = 0`) is a fine-tuned load-bearing condition (adding `χ_B ~ O(I ω²)` removes bulk loading and larger `χ_B` causes rapid leakage), and damping loss scales as `ω_0/ω`; (N3) zero bare-null excitation under additive rest offsets is an algebraic theorem of `range(Sᵀ) = ker(S)^⊥` (contrasted with rank-1 external stiffness perturbation, which drives `E_zero`), and Ampère/Gauss/continuity in the monopole solver, `completed_difference` in the dual-action script, and the identity-matrix polarization split in Stage 1 `bulk.py:40` are structural; (N4) in `cross_sector_dimensional_audit.py`, all 101 checks are computed (catching 3 checklist corrections), while the `α_H` log-derivative check compares `0 = 0` and registered `H_0`, `a_lat`, `q_0` symbols are checked only inside their explicit formula entries.

### Pinned box conversion table

| Numerical box | Fixed numerical values | Physical conversion retained explicitly |
|---|---|---|
| Paper 1 / continuum EM reference | `rho_3=epsilon=c_s=c_w=c_gamma=c=1`, `Delta_phi=.02` in selected preparations | `rho_3=M_*/L_*³`; `Delta_phi=.02 L_*²/T_*`; `epsilon=Q_*² T_*²/(M_* L_*³)`. Matching speeds is an input for that preparation. |
| Three-dimensional angular lattice | `a_lat=1`, `K=8`, `I_edge=2`, `J_corner=1`; `c_gamma0=1/sqrt(2)` | Spring unit `M_* L_*²/(T_*² Theta_*²)`; `D_EM=[q0/(2 pi Theta_*)] F_p/a_lat²`; `c_gamma0=(1/sqrt(2))L_*/T_*`. |
| Four-dimensional reversible-bulk guide | `C_curl4=2`, `rho_U4=4`, `I_b4=8192`, `H0=80`, `omega0=1/64` | Bare speed `0.707106... L_*/T_*`; low-frequency loaded speed `0.484346 L_*/T_*` (rounded). Under angular convention, `rho_U4=rho_4 ell_U²`; projection and mode overlap are still required. |
| Observational groups | `G_eff M/(R c²)`, `q_e²/(4 pi epsilon G_eff M²)`, `beta_H`, `omega/omega0`, `gamma_b/(I_b omega0)`, `v/c_gamma` | These survive unit changes. They do not determine independent absolute length, energy/mass, charge, or amplitude scales. SI/CGS electromagnetic conventions require an explicitly selected charge normalization. |

The Maxwell post-crossing comparator must not inherit the scalar-force cancellation asserted for the earlier scalar-wave preparation. The [archived scalar methods](zero_pn_effective_closeout_methods.md) record a small late instantaneous-force discrepancy for that model. Maxwell's coupled charge/current field has the additional velocity-field structure shown explicitly in the LW formula; equal dimensional units or equal propagation speeds do not identify the two forces. No Paper 1 calculation or locked paper file is changed by this comparison.


### Final refinement, conservation and boundary comparison

All five sharp runs terminated normally; the [final guarded reduction](../../../research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary.json) combines their saved outputs without replay. Primary `(Nx,Nw,dt)=(1536,241,60)` and refined `(3072,481,30)` use the same physical domain, packet scale, thickness profile and continuum comparison. The two refined jobs each used a 16 GiB cap, zero swap and no deadline.

| Diagnostic | Primary thin (minus primary uniform where appropriate) | Refined thin (minus refined uniform) |
|---|---:|---:|
| Half-input delay | `2171.4709302825504` | `2211.20821650367` |
| Flux-mean delay | `2165.1487449191627` | `2215.1223319508135` |
| Fixed continuum delay | `2230.107524907699` | `2230.107524907699` |
| Absolute half-input delay error | `58.63659462514852` | `18.899308404028943` |
| Half-input / continuum | `0.9737068307378697` | `0.9915253824342792` |
| Flux-mean / continuum | `0.9708719067295982` | `0.9932805065273678` |
| Final net detector energy / initial | `0.9999999999929943` | `0.9999999999795796` |
| Integrated negative reference flux / initial | `1.3921564616867195e−19` | `2.5724284669158988e−18` |
| Final central-region energy / initial | `2.310058858276312e−14` | `3.562847894305447e−14` |
| Net internal far-bulk flux / initial | `1.215964655623699e−13` | `9.322055143031856e−14` |

Both delay estimators move toward the unchanged continuum integral. This satisfies the directive's convergence criterion; the half-input discrepancy remains approximately 0.85%, and two meshes do not establish an exact extrapolated limit. There is no refined thick control in the prescribed set. The primary thick delay remains negative as reported above. Detector negative-flux fractions measure net backflow across the chosen reference plane, not a complete directional scattering decomposition; unresolved reflection below numerical error must not be interpreted as a measured microscopic coefficient.

Uniform measured centroid speed changes `0.4787167953176924 → 0.4815507726790284`; corresponding discrete group speeds are `0.4791212559388201 → 0.48169100296047757`, toward continuum `0.4825467979472303`. Initial uniform bulk energy fractions change `0.2622815794896393 → 0.26553388967007413`. The finite packet is prepared from the discrete eigenmodes at the same nominal continuum carrier wave number: its actual discrete frequencies and finite bandwidth are retained, not retuned to the target. Space and timestep are refined together, so separate error orders are not inferred.

Across all five runs, maximum relative Hamiltonian error is `5.000575710403129e−11` (uniform refined), maximum strip flux-closure residual `3.725651690249304e−11`, and maximum far-bulk flux-closure residual `9.967977615646775e−19`. The maximum periodic-boundary energy fraction is `8.39862775192184e−12`, well below the `1e−6` contamination criterion. Maximum retained checkerboard kinetic fraction is `1.0972229188456118e−26`. The reduced-quadrature null direction remains a discretization limitation even though these smooth preparations do not resolve its excitation. Small raw spatial energy fractions above unity at order `1e−11` are retained, not clipped. The largest net far-bulk outward flux is the primary thick value `3.93251535914301e−12`; evanescent-tail energy and finite-boundary effects prevent interpreting this as an asymptotic radiation rate.

The sign, numerical conservation and approach-to-continuum conditions are satisfied for the specified tests. The sharp-phase law supports the claimed slowing direction in this conditional guide; it does not derive a physical phase boundary, clock redshift, charged-throat coupling, common speed, or gravity gates G1–G3. No new 0PN equivalence or gravitational normalization follows. **Review disposition (30 November 2026):** independently reviewed by one fresh non-author leg (Claude Opus — independent derivations, independent standard-Maxwell PDE cross-check agreeing to `~10⁻⁹`, and mandatory FORM ablations across Stage 1, Stage 2, and the dimensional audit) plus orchestrator verification (Grok second leg waived by user due to login unavailability); both blocking wording findings (B1: omitted `k = 0` `uniform_E` in E1 LW comparators; B2: graded-interface `f*` zero-modulus crossing consistent with rather than causally isolated from earlier failures) and non-blocking notes (N1–N4) are folded here with zero scripts or manifests modified. The original manifest is byte-preserved; the extended manifest pins new sources, configs, guard commands, output hashes and literal evidence lines. Figures show the sharp comparison alongside the old parallel-mixture controls, and the LW diagnostics alongside a linked preserved original EM figure. Ready for user checkpoint commit approval.
