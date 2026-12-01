# Pass 4 optical diagnostic results

These are **author-written post-baseline supplement results, not independent scientific review**. The uniform modal reconstruction and packet-weighted continuum-reference jobs completed under the shared guard. Their numerical outputs are [modal_uniform_results.json](results/modal_uniform_results.json) and [packet_spectral_reference.json](results/packet_spectral_reference.json). They introduce new eigenproblems and a new modal reconstruction, while leaving all original two-dimensional runs, sources and frozen evidence unchanged. Algebra verification elsewhere in the package is a separate author-written check, not a review of these results.

## Uniform transport is slow, not established absorption

The five original uniform preparations use the same physical carrier wavenumber `k0=0.0016149996976392504`, while their actual eigenfrequencies and group velocities depend on the averaged interface law. The common nominal frequency is `0.00078125`. The modal reconstruction reproduces the archived semidiscrete group-speed derivatives exactly at their emitted precision.

| Width | Actual carrier omega | Semidiscrete group speed | Midpoint temporal group speed | Core-U inertia fraction | Normal coordinate of one U maximum |
|---|---:|---:|---:|---:|---:|
| 0, cut-cell law | 0.000745926575 | 0.417926036 | 0.417090584 | 0.256963 | −40 |
| 4 | 0.000728463373 | 0.407489797 | 0.406712830 | 0.244716 | −44 |
| 8 | 0.000728721145 | 0.407936399 | 0.407158031 | 0.245069 | −44 |
| 16 | 0.000711653044 | 0.396832090 | 0.396109900 | 0.232840 | −48 |
| 32 | 0.000671021977 | 0.350389728 | 0.349822680 | 0.193894 | +56 |

Core means `|w|≤H0/4`, and the denominator includes U and both reference inertias. The arbitrary sign of the maximum location distinguishes neither face; the profiles are symmetric up to numerical error. These are broad guided preparations with interface-enhanced U amplitude, not profiles whose U maximum is at the slab center. The branch is selected by the declared maximum core-U inertia criterion among six candidates; that selection criterion alone is not a microscopic identification. Complete finite-dimensional carrier spectra, complex U/reference profiles and the six-candidate selection records are retained. Frequency-window and profile-shape scalar summaries are separate stored-data reductions, not additional evolutions.

The completed [profile reduction](results/modal_profile_summary.json) quantifies that broad shape: peak-to-center U ratios are `1.001012650913137`, `1.0037282207445783`, `1.0023954023616801`, `1.009279382717795` and `1.0863280975007716` in the table's order. Every finite-grid spectrum has exactly one mode in the explicitly declared `[0.8,1.2]` frequency interval relative to its launched carrier. In the broader `[0.5,1.5]` interval, widths 0–16 still have one mode, while width 32 has three. Its two additional modes lie at relative frequencies `1.4396613571774928` and `1.49686064165162`, with reference-inertia fractions `0.9548807339117387` and `0.9252680327513232`, respectively. Additional reference-dominated modes approach the launched branch in the wide profile, but these data do not demonstrate a densely packed near-carrier continuum. The quoted counts are descriptive frequency-window counts at one normal mesh, not a continuum-density limit.

The final energy destinations in the original uniform runs are:

| Width | Detector flux / initial energy | Left-region energy | Central-region energy | Right-region energy | Centroid |
|---|---:|---:|---:|---:|---:|
| 0 | 0.314063775 | 1.36810e−15 | 3.29402e−15 | 0.9999999999992584 | 89872.314682 |
| 4 | 0.101319755 | 1.43112e−15 | 3.15190e−14 | 0.9999999999988777 | 84527.916507 |
| 8 | 0.107220377 | 1.42321e−15 | 2.19328e−14 | 0.9999999999990478 | 84762.094435 |
| 16 | 0.0124080350 | 1.52614e−15 | 4.42314e−12 | 0.9999999999908277 | 79053.730904 |
| 32 | 2.45417520e−6 | 8.22832512e−8 | 0.0259299482 | 0.9728105803 | 53629.003633 |

All observations use `t=515997.9293866092`; the Cartesian detector is at `x=93048.22088597003`, beyond the right-region boundary `x=W`. Thus the width-32 run has most energy **downstream of the central region and short of the detector**, not upstream. The same distinction explains why zero-width detector transmission is only 0.314 while almost all energy is already right of the central region. A low detector fraction over this fixed window cannot be substituted for a damping coefficient. The small width-4/8 reversal also prevents describing the sequence as strictly monotonic. The pure and mixed-cell geometry issue is documented in [FEASIBILITY.md](FEASIBILITY.md); the separate completed binary-assignment result is reported below.

Selectors: `/cases/<name>/{carrier_mode,group,archived_final_sample,archived_completion}` in the modal JSON. Region definitions are the original strict `x<-W`, `|x|<W`, `x>W`; boundary nodes are omitted from those three fractions and explicitly recorded by the reconstruction.

## Completed binary constitutive-assignment control

The explicitly approved new binary preparation completed its two-dimensional integration, matching modal reconstruction and stored-profile reduction. Outputs are [binary_uniform.json](results/binary_uniform.json), [binary_modal_results.json](results/binary_modal_results.json) and [binary_profile_summary.json](results/binary_profile_summary.json). This is a new author-written control, not independent scientific review. It preserves the original grid, stencil, time integrator, packet envelope and observation window while changing the directional coefficient assignment as specified in [BINARY_METHODS.md](BINARY_METHODS.md).

Both directional coefficient arrays have zero partial edges. At the exact tangential face midpoints `w=±40`, the tie is assigned to the brane. The resulting tangential and normal brane measures are respectively `84.0` and `80.0`, compared with `80.0` and `80.0` under interval averaging. Consequently this test changes both mixing and finite-grid material quadrature; it does not isolate pure geometric alignment or demonstrate equivalence to the fitted-sharp discretization.

| Quantity | Binary coefficient assignment | Zero-width interval average |
|---|---:|---:|
| Carrier frequency | 0.0007643970365946856 | 0.0007459265749486674 |
| Semidiscrete group speed | 0.4283304459370539 | 0.4179260359074814 |
| Midpoint temporal group speed | 0.42743135549143285 | 0.41709058379689784 |
| Detector flux / initial energy | 0.6311615153991442 | 0.3140637750048405 |
| Final left-region energy / initial energy | 1.3249842714793983e−15 | 1.3681038953843892e−15 |
| Final central-region energy / initial energy | 2.45689170986615e−15 | 3.2940243664152096e−15 |
| Final right-region energy / initial energy | 0.9999999999990289 | 0.9999999999992584 |
| Final centroid | 95187.45571591494 | 89872.31468242413 |
| Carrier U peak / center | 1.0009680021283835 | 1.001012650913137 |

The binary assignment increases the propagation speed and the energy collected by the same finite-time detector. It does not give unity detector transmission: approximately 0.369 of the initial energy has not yet contributed to the net detector integral at this endpoint, even though almost all energy is already right of the central region. This supports the finite-window transport interpretation; it neither measures irreversible damping nor proves a continuum absorption rate. The emitted negative-plane-flux fraction `2.1542521887614602e−6` is not a complete directional scattering decomposition. Its conditional flux-mean arrival is retained in the raw output but is not used as a complete-packet delay statistic.

Every binary transition-band mask is empty under all four halfwidths and all three frequency conventions. The exact zeros follow from the explicit exclusion of pure phases in the band definition. They are a property of this binary discrete input, not evidence that every physical phase boundary has no critical-layer response. The carrier profile is broad, with one mode in each declared relative-frequency window `[0.8,1.2]` and `[0.5,1.5]`; the finite-grid census is not a continuum density statement.

The maximum relative Hamiltonian error is `1.007270722693208e−12`, strip midpoint-flux closure is `4.21925161176357e−12`, far-flux closure is `7.699222652966246e−20`, and boundary-energy fraction is `4.0253483449616497e−16`. Modal reconstruction differs from the two-dimensional integration by at most `1.007270722693208e−12` in normalized energy, `5.398906068876386e−7` in centroid, and `5.403327785202805e−11` among regional energy fractions. These are raw observed controls, with no imposed agreement target.

Selectors: binary PDE `rows[test=phase_assignment_geometry]`, `rows[test=fraction_geometry,channel=fx|fw]` and `rows[test=completed]`; binary modal `/cases/width_0_binary/{carrier_mode,group,archived_final_sample,critical_bands,max_absolute_archived_differences}`; binary profile `/cases/width_0_binary/{peak_to_center_ratio,census_frequency_windows}`. The comparison column uses the unchanged original modal `/cases/width_0_cut` and original profile summary. Full literals and source hashes remain in the corresponding JSONs.

## Transition-band energy is transported, not accumulated globally

The diagnostic excludes pure phases and retains four halfwidths, `0.00025,0.0005,0.001,0.0025`, around nominal and actual-frequency `f_star`. For widths 0, 4 and 8, **every band is empty on this fixed mesh**. These exact zeros are an unresolved sampling statement; they do not show that a continuum transition lacks a critical fraction.

At width 16, the actual-frequency bands select two tangential edges at normal coordinates `±48`; no normal edge is selected. The smallest nominal band is empty, while the larger nominal bands select the same edges. Global selected energy, including adjacent U kinetic energy under the stated convention, stays in

`[0.021773579491165023, 0.021773579491165033]`.

The final selected-edge portion is `0.0002136132860311912`, and adjacent U kinetic energy is `0.021559966205133833`. The band measure is therefore dominated by its explicitly included adjacent-node kinetic term; it must not be described as solely reference or critical-edge energy. Almost the entire band contribution moves from the left region into the right region.

At width 32, only halfwidth `0.0025` selects transition edges, for all three frequency conventions. Global selected energy stays in

`[0.0914566737119443, 0.09145667371194437]`.

Its initial left fraction is `0.09145666804794574`; at the end its left, central and right fractions are `4.976320043088071e−8`, `0.0038546147694764003` and `0.0872343156726212`, respectively, with `0.00036769350664627695` on the strict region-boundary nodes. The final selected-edge and adjacent kinetic portions are `0.052989660767281725` and `0.03846701294466259`.

Uniform translation invariance keeps each launched normal eigenbranch independent. The constant global band content and changing regional partitions demonstrate translation/dispersion of energy already in the launched modes. They do not establish irreversible continuum absorption, transfer into unlaunched branches or permanent trapping. The wider-band values also depend on the declared positive-energy localization convention.

Selectors: `/cases/<name>/critical_bands`, `/critical_band_global_ranges` and `/time_series/<index>/critical_band_fractions/<band>`. Every mask's selected directional indices, threshold convention and emptiness flag remain explicit.

## Comparison with the original two-dimensional integration

The reconstruction uses the exact midpoint phase for the spatial eigenproblem. Maximum absolute differences over the original recorded times are:

| Width | Total-energy difference / archived initial energy | Centroid difference | Largest regional-fraction difference |
|---|---:|---:|---:|
| 0 | 7.97479e−13 | 5.03016e−7 | 5.69194e−11 |
| 4 | 1.12182e−12 | 6.53483e−7 | 7.51712e−11 |
| 8 | 9.76449e−13 | 4.29456e−7 | 6.50384e−11 |
| 16 | 9.19541e−13 | 8.11851e−8 | 3.10942e−11 |
| 32 | 1.02447e−12 | 5.58794e−9 | 3.95920e−11 |

These are emitted comparisons, not enforced target agreements. They support use of the modal reconstruction to diagnose these unchanged uniform preparations; they do not supply an independent material-law validation. Full component differences are stored at `/cases/<name>/max_absolute_archived_differences`.

## Actual-packet continuum delay references

For each sharp resolution, modal weights include the actual Gaussian amplitude, central-U normalization and full generalized mass norm. Parseval reconstruction differs from the archived initial energy by `−5.579281450437864e−16`, `5.746771695189352e−13` and `−4.317270018594382e−12` relatively at coarse, primary and refined meshes, respectively.

The spectral transit integral uses `xstart=−124496.57428645466`, `xdet=93372.430714841` and distance `217869.00500129565`. It gives:

| Mesh | Thin, spatial eigenfrequencies | Thin, midpoint temporal frequencies | Thick, spatial eigenfrequencies | Thick, midpoint temporal frequencies |
|---|---:|---:|---:|---:|
| Coarse | 2230.2193911158643 | 2230.1777479573148 | −2096.836927532729 | −2096.798466979975 |
| Primary | 2230.720075538737 | 2230.709263013345 | −2097.299346628923 | −2097.28936027673 |
| Refined | 2230.8448138197127 | 2230.842085336717 | −2097.4145513417343 | −2097.4120312698 |

The carrier-only reference at the finer derivative step is `2230.1075240695377` (thin) and `−2096.733643436095` (thick). Halving the group finite-difference step changes every weighted mean by less than `2e−7`, while reported weighted quadrature error estimates are approximately `2e−8`–`3e−8`. The full raw changes are retained and are not physical error bars.

The weighted reference does **not** remove the remaining discrepancy by construction. It moves the refined thinning comparison slightly above the carrier-only value. The valid identity is the energy-weighted spectral transit time in the complete-window, lossless, adiabatic, reflection-free limit. Finite-window threshold timing, reflection/nonadiabaticity and joint discretization remain distinct questions. The two numerical frequency conventions are reported rather than silently selecting the one nearer an observed delay.

Selectors: `/cases/<mesh>/spectral_references/<shape>`, `/packet_modes` and `/initial_energy_reconstruction` in the spectral JSON.

## Completed three-mesh thickening sequence

Both new thickening evolutions and the all-input stored-output reducer completed. [summary_results.json](results/summary_results.json) has `status=completed` and an empty missing-input list. It combines the new coarse/refined thickening outputs with the unchanged primary thickening and matched uniform references. The mesh sequence is `(Nx,Nw)=(768,121),(1536,241),(3072,481)`; actual time steps are `119.99951846200213`, `59.999759231001065` and `29.999879615500532`, with common endpoint `515997.9293866092`.

| Thick-minus-uniform diagnostic | Coarse | Primary | Refined | Observed order | Richardson estimate |
|---|---:|---:|---:|---:|---:|
| Half-input delay | −1906.199460126576 | −2043.1257956664776 | −2079.496782313392 | 1.9125399841974862 | −2092.6522104853716 |
| Flux-mean delay | −1821.143724884314 | −2037.9674312872812 | −2083.1775655501406 | 2.2618043950433524 | −2095.0877904500517 |

Both delay sequences approach the negative continuum comparison across the three prescribed meshes. The measured orders use the ratios of successive differences, with no imposed exponent. They describe joint space/time refinement over these three levels; a leading-error Richardson estimate is not a certified continuum value or an error bar. The half-input statistic includes threshold-detector effects, whereas the flux mean weights the finite-window transmitted energy.

The fixed carrier comparator is `−2096.733642698712`. The refined actual-packet reference at midpoint temporal frequencies is `−2097.4120312698`; the measured refined flux mean minus that reference is `14.23446571965951`. At spatial eigenfrequencies the corresponding reference is `−2097.4145513417343` and difference `14.236985791593725`. Thus weighting the input spectrum does not eliminate the residual. Its lossless, adiabatic, reflection-free, complete-window domain remains distinct from the evolved tapered packet. The new finer derivative-step carrier reference `−2096.733643436095` remains separately recorded rather than silently replacing the fixed comparator.

| Conservation or finite-window diagnostic | Coarse thick | Primary thick | Refined thick |
|---|---:|---:|---:|
| Maximum relative Hamiltonian error | 3.5957952567971052e−12 | 7.010339116643338e−12 | 6.4825527602363246e−12 |
| Maximum local midpoint-flux closure | 2.3459682567339757e−12 | 5.322990022203945e−12 | 2.877486964335791e−12 |
| Maximum periodic-boundary energy fraction | 7.398200795761766e−12 | 8.252707118472535e−12 | 8.398024748311397e−12 |
| Net detector flux / initial energy | 0.9999999886026019 | 0.9999999999947795 | 0.9999999999857111 |
| Negative reference-plane flux / initial energy | 2.9606247737371884e−14 | 1.266001581932573e−19 | 3.0286266355636107e−18 |
| Final central-region energy / initial energy | 1.6692921006742246e−14 | 2.5833951422484067e−14 | 4.835704842855573e−14 |
| Final far-bulk energy / initial energy | 2.6622626784476697e−9 | 1.7874169268923405e−8 | 2.7751174110072723e−8 |

The last two rows are endpoint values, not maxima. Negative reference-plane flux is a finite-window directional diagnostic, not a complete scattering-matrix reflection coefficient. The normal boundary, checkerboard null direction and finite observation interval remain part of the numerical preparation; small reported budgets do not prove behavior outside that interval.

For context, the uniform semidiscrete group-speed sequence is `0.46875722073029225`, `0.4791212559388201`, `0.48169100296047757`, with observed **spatial-only** order `2.011887576103396` and Richardson estimate `0.4825382387306973`. This speed order is not a time-integration convergence estimate.

Selectors: `/three_mesh/thick/{half_input_delay,flux_mean_delay}` and `/three_mesh/thick/{carrier_comparators,packet_spectral_comparators,flux_mean_minus_spectral_reference}`; budgets at `/sharp_runs/thick_<level>/completed`, endpoint fractions at `/sharp_runs/thick_<level>/final_sample`; speed at `/three_mesh/uniform_group_speed`. All input hashes, absolute arrival times, mesh coordinates and completion markers remain in the summary and its source records. These completed calculations remain author-written post-baseline controls, not independent review.
