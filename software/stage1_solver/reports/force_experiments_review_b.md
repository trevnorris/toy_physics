# Independent local review B: force-response experiments

**Scope, 27 November 2026.** Review of `force_response_experiments.py` and its result report, concentrating on thickness translation and dynamic angular contact. This is an independent local review, not the named Claude/Grok formal project review. No production state was loaded or modified, and reviewer A's work was not consulted.

## Source inspection

The thickness calculation is a minimum-kinetic-energy problem for a prescribed translating profile. Its Fourier angular normalization, constraint elimination and distinction between local and wave-number-dependent exchange inertance are consistent with that stated problem. `L` is an infrared spectral cutoff, not a solved box boundary. The half-space law refers to one incompressible potential-flow receiving region. The computation excludes conversion kinetics, conversion work, finite-frequency radiation and a dynamically selected moving profile. The report retains these limitations and does not identify the exchange variable with `Gamma_B` or `S_leak` by name.

For the angular contact, the complex all-site equation has the inertial and dissipative signs appropriate to the stated `exp(-i omega t)` convention. The prescribed tilt's cycle-averaged work is compared with roll dissipation. The unforced common-roll coordinate is not mechanically pinned. The gradient-torque fraction is a norm projection of the applied torque; it is neither emitted power nor the complete zero-mode projection of the exterior lattice. The report says this explicitly. A zero-drag comparison is useful to distinguish finite inertia from the trial dissipation coefficient.

The optical section retains the two-face, lossless sliding-reference receiver, one explicitly solved polarization and selected even guided branch. Phase-speed sensitivity is kept distinct from group/energy transport. Nothing here establishes the physical throat's light channel, brane thinning profile or gravitational normalization.

## Independent checks prepared

[Review source](../tools/force_response_review_b.py) uses a direct real-wave-number quadrature and an analytic sealed integral, integrates the decaying half-space velocity potential to check its inertance, and compares screened profiles at larger infrared scales. For angular response it obtains forcing from finite spinor rotations and uses direct sparse linear solves rather than the primary eigendecomposition. It includes both the original drag and zero-drag controls at the same finite frequencies, keeping all site coordinates.

## Saved numerical evidence

The root agent executed this reviewer-authored script through the host guard, with a fresh run directory. The workload returned exit code zero, verified limits and empty stderr. [Command, pinned sources, literal output and measurements](../../../research/pde_ledger_v3/_measurements/force_response_review_b.json)

- The independent sealed integral at infrared scale `L=10000` gives `26.8463581176409`, versus analytic `26.846358117640893`. The direct quadrature uses wave number rather than the primary logarithmic variable.
- The local-exchange mass approaches the independent infinite-cutoff value `0.03266338723075152`. The half-space logarithmic slope between `L=100000` and `1000000` is `0.0675408210904152`, compared with infrared coefficient `0.06754745576155852`. Integrating both normal and tangential decaying potential-flow velocities recovers the one-half-space inertance `4/k` at four wave numbers.
- With width stiffness `K=0.01`, increasing the infrared scale from `10000` to `1000000` changes the sealed mass by a fraction `1.3133418108601802e-7`; the local and half-space fractions are `6.392664175791651e-13` and `5.738185482329072e-10`. This supports infrared regularization in the imposed screened profile, not selection of that stiffness by the throat.
- The independent spinor-derived, sparse-solve angular response reproduces the primary finite-drag comparison: at radius 5, inertia 1, drag 0.2 and frequency 1, the gradient-torque fraction is `0.3532403470963287`. Drive power `0.0007685354958082604` agrees with heat `0.000768535495808261`.
- Setting drag to zero leaves a finite gradient component. At radius 5, inertia 1 and frequency 0.3, its fraction is `0.015153787614133246`, with zero cycle-averaged work and heat. Thus this effect does not require dissipation. At frequency 1 the lossless response is strongly amplified; that example is not evidence for a broad stable operating band. These remain torque-projection coefficients for a prescribed linear tilt, not radiated-power fractions.

**Local verdict:** “Scoped clear for the tested imposed-profile thickness inertia, its screened control, and the finite-site-inertia angular torque/power comparison, including zero-drag examples. No physical throat, full mode radiation, or production optical identification is established.”

The optical claims received source inspection in this leg, not an independent numerical optical check. Formal named-provider review remains pending. No production laws or paused calculations were changed by this review.
