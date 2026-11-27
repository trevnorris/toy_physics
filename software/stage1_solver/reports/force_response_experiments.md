# Three small material-response experiments

**27 November 2026 — exploratory standalone results.** The user authorized small experiments to find directions for open gravity, light and charge questions. These tests extend existing conditional material descriptions; none evolves the production throat, chooses a new ontology or calibrates a force to its observational target. Radius four remains paused at accepted outer step 10; radius three remains blind. Primary source and measurements start from `355da7a1`.

**What they suggest:** investigate an optical response in a specified frequency band, measure the finite-time angular contact response before assuming transverse-only forcing, and determine the spatial dependence of bulk-exchange inertia before using a long-range width field as part of a mobile particle.

[Primary source](../tools/force_response_experiments.py) · [Commands, source hashes, literal output and measurements](../../../research/pde_ledger_v3/_measurements/force_response_experiments.json)

![Three conditional response comparisons](figures/force_response_experiments.png)

## 1. Thinning can slow one angular branch and speed another

**Existing input.** Use the [sliding-reference angular slab](optical_matter_and_bulk.md), with core angular modulus `C=2`, core and bulk angular density `4`, reference-slip inertia `8192`, zero drag and two identical welded faces. The reference resonance is `ω₀=√(C/8192)`. The bulk's frequency-dependent modulus follows from its internal reference motion; it is not an independently assigned index profile.

**New comparison.** Vary width through 40, 80 and 160 at fixed material constants. On the nodeless, even guided branch, solve the face-traction matching equation and measure fixed-frequency phase-speed sensitivity with two fractional width steps. Compare group speed obtained from the dispersion slope against independently integrated power divided by positive mechanical energy. Only one angular polarization is explicitly solved.

For width 80, values below are rounded to six decimals; the manifest retains full output.

| `ω/ω₀` | Phase speed | Group speed | `∂ln c_phase/∂ln width` |
|---:|---:|---:|---:|
| 0.02 | 0.484250 | 0.484059 | +0.265531 |
| 0.12 | 0.480846 | 0.473836 | +0.269849 |
| 0.40 | 0.437647 | 0.346978 | +0.323643 |
| 0.60 | 0.335026 | 0.127174 | +0.431806 |
| 1.60 | 0.840051 | 0.557128 | −0.114990 |
| 2.50 | 0.747238 | 0.663030 | −0.038931 |

A positive derivative means thinning slows the phase wave; a negative derivative means thinning speeds it up. Thus the loading hypothesis supplies the desired slowing sign in the sampled low-frequency branch, but **not a frequency-independent sign**. Near the internal response scale, phase and group speeds differ substantially. A depth-uniform disconnected-core control has no thickness dependence. Doubling the bulk density at `ω/ω₀=2.5`, width 80 removes the selected nodeless bound branch; this is not a census ruling out every possible mode.

**Physical direction.** Determine the material's angular-reference response scale and identify which branch actual sources and detectors couple to. A suitable slow branch could be useful, but it must also provide the required bandwidth, source-induced width profile and gravitational normalization. These parameters cannot be selected independently for each source. This model includes internal angular structure in the receiver; its compatibility with the chosen coherent superfluid bulk remains a separate question. The symmetric two-face calculation does not establish the R4 boundary geometry or a light-bending result.

## 2. Equilibrated angular contacts need not remain transverse at finite frequency

**Existing input.** The [registered angular contact](mouth_torsional_light.md) already showed that freely equilibrating site rolls make the held-edge torque divergence-free. Fixing those rolls leaves a gradient component.

**Added hypothesis.** Give every site the same positive roll inertia `m` and passive drag `γ`, with held angular edges and a prescribed small harmonic tilt of one geometric patch. The incremental contact energy is `Σ_e w_e(β_e+B_eχ)²/2`, where `B` is the site-to-edge incidence and `w_e=4|z_i†z_j|`. The all-site response solves

`[Bᵀ diag(w) B − mω² I − iγω I]χ = −Bᵀ diag(w)β`.

No site is mechanically pinned to remove the common roll: its forcing vanishes and zero common-roll motion is selected. Torque is `τ=diag(w)(β+Bχ)`. A Hodge projection using the unweighted graph incidence measures the squared gradient-torque norm divided by the total squared torque norm. This is a measure of coupling to edge-gradient motion, **not a radiation-power fraction or the complete four-zero-mode census**.

With cut radius 5, `m=1`, `γ=0.2`, the recorded fractions are:

| Drive frequency | Squared gradient-torque fraction |
|---:|---:|
| Static | `2.650364627751413e−28` |
| 0.01 | `1.8600892480028805e−6` |
| 0.10 | `0.0002541140672874549` |
| 0.30 | `0.0139638846943436` |
| 1.00 | `0.3532403470966816` |
| 3.00 | `0.9176670052723821` |

The pinned-roll fraction is `0.363371027424391`. The dynamic result can exceed it near internal response scales; pinning is not a universal upper bound. A second cut radius 8 and a second inertia `m=0.01` use the same contact stiffness and drag. Mirror reversal and drive-work/dissipation balance are checked. These cut radii label the standalone contact lattice, not the blind physical radius-three throat preparation.

The inertia comparison is discriminating: at frequency 1, lowering only `m` to `0.01` changes the fraction from `0.3532403470966816` to `0.009761641303965266`. Identical static contact energy therefore does not fix the finite-frequency source.

An independently written sparse calculation derives the drive from perturbed spinor overlaps and also sets drag to zero. At radius 5, `m=1`, frequency `0.3`, it still gives gradient-torque fraction `0.015153787614133246`, with zero cycle-averaged actuator work and heat. The finite-frequency gradient component is therefore not solely an artifact of the trial damping. This is a driven reversible response, not radiation into a solved exterior.

**Physical direction.** Measure site-roll inertia, dissipation and the torque response versus frequency on a neutral contact. A drive slow compared with roll equilibration supplies a useful approximate transverse source over a band; an exact static cancellation cannot be extended to arbitrary frequency. The example's drag is a new trial contact coefficient, not a measured viscosity of the physical bulk. The exterior wave and freely moving housing are not evolved here, so emission into unwanted modes and recoil remain open.

## 3. Bulk exchange does not automatically make a soft thickness profile mobile

**Question.** Could a `1/r` width disturbance have finite static deformation energy but a problematic translation inertia? Test the kinetic cost without pretending to have constructed the source throat.

**Imposed preparation.** Take a scalar width energy `∫[Kη²+T|∇η|²]d³x/2` driven by a smooth unit source, with Fourier profile

`η_k = −exp(−k²/2)/(K+Tk²)`.

Set `T=1`, core smoothing length one, sheet depth and density one. Translate this profile slowly and minimize the reversible kinetic energy subject to continuity. Lateral velocity `u` and normal exchange rate `s` cost

`∫[ρH|u|²+I(k)|s|²]d³x/2`, with `H div u+s=−∂ₜη`.

Compare no exchange, a **local** exchange inertance `I=4`, and **one incompressible potential-flow half-space** with `I(k)=ρ_bulk/k=4/k`. The last two agree at reference wave number one; their long-wavelength behavior is different. This is a comparison of explicit kinetic hypotheses. It supplies neither a conversion rate law nor a source's selected width profile.

Eliminating the two allowed flows gives the translational added-mass integral

`M_add = (1/6π²) ∫[k⁴|η_k|²/(Hk²/ρ+1/I(k))] dk`.

For sealed faces `1/I=0`. Independent constrained kinetic minimizations check the elimination at several wave numbers. The integration uses `k_min=2π/L` as an **infrared spectral cutoff**; `L` is not a solved finite-box boundary condition.

For `K=0`, masses are rounded below; the static width energy is identical for all three exchange choices.

| Infrared scale `L` | Sealed | Local exchange | One bulk half-space |
|---:|---:|---:|---:|
| 100 | 0.239892 | 0.028447 | 0.086334 |
| 1,000 | 2.657803 | 0.032239 | 0.228287 |
| 10,000 | 26.846358 | 0.032621 | 0.382312 |

The unscreened profile's infrared kinetic integrand distinguishes linear growth in the sealed case, a finite limit for the specified local exchange inertia, and logarithmic growth for the half-space. Exchange weakens the problem in the last case but does not remove it. A positive width stiffness `K=0.01` is also tested as a screened control; its low-wave-number profile no longer has the same singularity.

For that screened control, the sealed added mass changes from `0.10629473573912171` at `L=1,000` to `0.10630861821422107` at `L=10,000`; the corresponding half-space values are `0.045771603700349446` and `0.045771860323372146`. Screening regularizes this preparation's infrared comparison at the cost of changing its long-range static profile.

**Physical direction and 0PN connection.** Measure the normal exchange impedance versus lateral wavelength and connect it to order conversion before assigning a finite push inertia to a throat carrying a long-range width profile. A finite normal local inertia and a real unbounded receiving fluid are not interchangeable. Screening can regulate inertia but also changes optical range. Compressibility, finite-frequency radiation and a dynamically adjusting profile may alter this quasistatic comparison. This result is a conditional constraint on a proposed common object, not a computed gravitational mass or a no-go for thinning.

Here width change is assumed to track column-volume change at fixed sheet density. If the brane's ordered thickness changes through conversion without that same material-volume change, its continuity and kinetic law must be projected afresh. This test does not identify its exchange variable with `Γ_B` or `S_leak` by name.

A useful next hypothesis is therefore an optical width response dominated by motion of the order boundary, with total material density nearly unchanged. The existing ordered/disordered balance provides a place to formulate that alternative. Its kinetic energy, conversion work and optical coupling must be measured; neither the finite local-inertance example nor this suggestion establishes them.

## Review and stopping point

All three primary jobs ran through `s11c_guarded_run.py` with verified 2 GiB memory caps, zero swap and no time limit. All completed successfully. Numerical residuals and literal emitted results are in the manifest; the scripts did not load or alter a saved throat state. No old job was resumed.

Two independent local reviews are complete. [Review A](force_experiments_review_a.md) independently checks six optical points with high-precision impedance roots, implicit derivatives and storage-energy accounting. Its verdict is: “Scoped clear for the six independently checked conditional optical points, their phase/group-speed distinction and fixed-frequency width-sensitivity interpretation; source-level review finds no remaining substantive defect in the stated angular-roll and imposed-thickness scope. This review does not independently reproduce those two sectors or supply formal project acceptance.”

[Review B](force_experiments_review_b.md) checks the thickness integrals through independent quadratures/analytic limits and obtains angular forcing from finite spinor rotations with a sparse solver. Its verdict is: “Scoped clear for the tested imposed-profile thickness inertia, its screened control, and the finite-site-inertia angular torque/power comparison, including zero-drag examples. No physical throat, full mode radiation, or production optical identification is established.” The timescale wording correction from review A has been applied; no primary numerical result was changed. [A measurements](../../../research/pde_ledger_v3/_measurements/force_response_review_a.json) · [B measurements](../../../research/pde_ledger_v3/_measurements/force_response_review_b.json)

Formal named project review remains pending; the experiments are exploratory, not accepted replacements for production laws. The files are preserved in the user-authorized checkpoint as working results based on `355da7a1`. The useful next decisions concern the optical branch/band, the dynamical contact response, and the wavelength-dependent exchange law. No larger throat run is initiated by this report.
