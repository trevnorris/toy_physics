# Option B-2 optical results

**Author-written post-baseline supplement controls; not yet independently reviewed.** All **12 new evolutions** completed: two coarse fitted-sharp runs and five matched uniform/thinning width pairs. The three-mesh reduction additionally reuses **four frozen evolutions** (primary/refined uniform/thinning) without replaying them. The scientific baseline remains `3b9e18415017f3dcdee0f21771ab17ce8290fef8`.

The machine-readable result is [summary_results.json](summary_results.json), reduced by [summarize_optics.py](summarize_optics.py) from [summary_config.json](summary_config.json). It records every input hash, full-precision number, terminal selector and completion status. The tables below round those literals for readability; no numerical target was used as a pass/fail assertion.

## Three fitted-sharp meshes

The grid sequence is `(768,121) → (1536,241) → (3072,481)`. Actual timesteps are `119.99951846200213`, `59.999759231001065` and `29.999879615500532`; the common end time is `515997.9293866092` in guide time units.

| Observable | Coarse | Primary | Refined | Observed order | Three-level estimate | Continuum comparator |
|---|---:|---:|---:|---:|---:|---:|
| Uniform semidiscrete group speed | 0.468757221 | 0.479121256 | 0.481691003 | 2.011888 | 0.482538239 | 0.482546798 |
| Thinning half-input delay | 2022.273464 | 2171.470930 | 2211.208217 | 1.908658 | 2225.634028 | 2230.107525 |
| Thinning net-flux mean delay | 1925.043248 | 2165.148745 | 2215.122332 | 2.264431 | 2228.257210 | 2230.107525 |

Selectors are `/three_mesh/<observable>`, with keys `values_coarse_primary_refined`, `observed_order`, `richardson_estimate` and `continuum_comparator`. All three sequences are monotone. The orders arise from adjacent differences, without imposing order two. `grid_cg` differentiates spatial generalized eigenfrequencies and therefore tests **spatial** discretization; arrival statistics use **joint space/time** refinement. A positive three-point order is a leading-error diagnostic, not proof of an asymptotic limit. The differing half-input and flux-mean orders show why a threshold detector cannot simply inherit the mean-delay error model. Finite bandwidth and the observation window remain separate from the monochromatic continuum comparison.

The coarse uniform/thinning detector fractions are `0.9999999809693282` and `0.9999999127631394`. Their small finite-window deficits remain in the data; no tail extrapolation was applied.

## Fixed-stencil width sequence

All width cases use one Cartesian grid `(768,241)`, normal spacing 4, nominal timestep 120, one midpoint energy/flux scheme, and the same physical domain, packet envelope and observation window. Each width has its own matched uniform-guide eigenmode preparation under one fixed selection rule. Width-dependent uniform dispersion is therefore reported rather than attributed to the taper.

**None of the ten width runs reaches half-input transmission within the common window, including every uniform reference. Every matched half-input delay is consequently null.** The conditional net-flux means below describe the flux that did reach the detector; they are not substitutes for a missing packet arrival.

| Width ell | Uniform detector fraction | Thin detector fraction | Thin central energy fraction | Thin negative reference flux | Conditional net-flux mean difference |
|---|---:|---:|---:|---:|---:|
| 32 | 2.45418e−6 | 6.01654e−8 | 5.73339e−6 | 2.11552e−6 | −6588.753206 |
| 16 | 0.0124080 | 0.000126894 | 0.918077 | 1.21522e−6 | +1288.648231 |
| 8 | 0.107220 | 0.0401558 | 2.01582e−12 | 4.87462e−7 | +1021.789774 |
| 4 | 0.101320 | 0.00810894 | 0.255236 | 0.543955 | −1232.515458 |
| 0 | 0.314064 | 0.177409 | 1.41364e−14 | 9.90389e−7 | +1156.481088 |

All fractions use initial energy as denominator. Select `/width_pairs/<ell>` for the paired values and `/runs/width_<ell>_<geometry>` for the individual diagnostics.

The responses differ structurally. At ell=16, thinning leaves `0.9180767376830702` centrally, compared with `4.4231430750940226e−12` for its uniform reference: this is substantial **finite-window localization**, not proof of permanent trapping. At ell=4, central energy is `0.2552359674587554` and integrated negative reference flux is `0.5439545629723411`, whereas the matched uniform negative flux is `3.4557053076695966e−6`. At ell=32, low transmission accompanies a **left-region** fraction `0.9962094764837751` and only `5.733394756286164e−6` centrally. Low detector flux is therefore not synonymous with central trapping. At ell=0, most energy lies right of the central region (`0.9999999904249892`) but only `0.17740938358926114` has crossed the more distant detector.

Spatial-region selectors use strict `x<−W`, `|x|<W`, `x>W`; grid nodes exactly at region boundaries are excluded, so these diagnostic fractions need not sum to one. The full Hamiltonian and flux accounting include all nodes. Negative reference flux is not a complete asymptotic directional scattering coefficient.

The width/mesh ratios are 8, 4, 2, 1 and 0. The zero-width geometry is still represented by **mixed Cartesian cut cells** under the same averaging rule. This sequence neither identifies its zero-width endpoint with fitted pure-phase cells nor establishes a continuum limit in interface width. It supplies a controlled finite-grid comparison with varied localization/backflow and unresolved detector delays.

## Nominal versus actual-frequency crossings

The solver's geometry-only flags use nominal `omega/omega0=0.05`, hence `f_star=0.9975`. That diagnostic does not enter evolution. The reducer also uses both stored near-carrier **semidiscrete eigenfrequency probes**, separately, to compute `f_star=1−omega_eigen²/omega0²` and test the stored layer extrema. These probes are not an additional exact-carrier solve or measured temporal frequencies.

| Width | Nominal along-x crossing channels | Actual-probe along-x crossing channels | Actual-probe f_star values |
|---|---|---|---|
| 32 | fw | fw | 0.9981560031204658; 0.9981553809913972 |
| 16 | fw | fx | 0.9979259541880937; 0.9979252069354158 |
| 8 | fx | fx | 0.9978252759382674; 0.9978244893522651 |
| 4 | fw | fw | 0.9978268139149056; 0.9978260284679815 |
| 0 | fx | fx | 0.9977213715844016; 0.997720546709876 |

Both probes give the same channel classification at each width. **The ell=16 classification changes when the actual eigenfrequency is used.** The data do not support a generic association of a nominal fw crossing with localization. Actual thresholds for every packet mode, including low-amplitude spectral tails, remain under `/runs/<case>/frequency_crossings`; unweighted crossing counts are not energy fractions. Layer extrema locate continuum crossings of the averaged coefficient, not exact grid samples or proof that a logarithmically singular solution is excited. Normal continuous physical grading at positive width and along-x directional cut-cell crossings are distinct diagnostics.

## Numerical budgets

These are maxima over recorded diagnostics, not bounds between observations. Energy, strip/far-flux closure and boundary fractions are normalized to initial energy. All records were emitted before conservation/finite-state guards.

| New run | Hamiltonian error | Strip closure | Far-flux closure | Boundary energy | Eigen residual |
|---|---:|---:|---:|---:|---:|
| Sharp coarse uniform | 5.31516e−12 | 3.41753e−12 | 1.44906e−20 | 3.95578e−16 | 5.30180e−12 |
| Sharp coarse thin | 2.04662e−12 | 1.79706e−12 | 1.50563e−20 | 7.39875e−12 | 5.30180e−12 |
| Width 32 uniform | 1.02427e−12 | 2.72466e−12 | 9.61377e−20 | 1.50013e−9 | 1.39940e−11 |
| Width 32 thin | 2.15677e−12 | 2.71168e−12 | 6.06994e−20 | 1.50018e−9 | 1.39940e−11 |
| Width 16 uniform | 9.19874e−13 | 3.45267e−12 | 7.25520e−20 | 4.05038e−16 | 1.07067e−11 |
| Width 16 thin | 2.17150e−12 | 3.67358e−12 | 3.72866e−20 | 4.00226e−11 | 1.07067e−11 |
| Width 8 uniform | 9.76672e−13 | 4.36647e−12 | 5.38330e−20 | 4.02836e−16 | 1.18262e−11 |
| Width 8 thin | 6.71643e−13 | 4.08939e−12 | 7.77032e−20 | 3.14540e−11 | 1.18262e−11 |
| Width 4 uniform | 1.12204e−12 | 4.61094e−12 | 7.93675e−20 | 4.03191e−16 | 1.02244e−11 |
| Width 4 thin | 1.74460e−12 | 4.00309e−12 | 3.38285e−20 | 3.59663e−11 | 1.02244e−11 |
| Width 0 uniform | 7.97703e−13 | 4.25958e−12 | 5.85142e−20 | 4.02528e−16 | 8.43671e−12 |
| Width 0 thin | 1.33692e−12 | 4.40293e−12 | 3.65123e−20 | 3.01060e−11 | 8.43671e−12 |

Exact selectors are `/runs/<case>/{max_relative_energy_error,max_strip_flux_closure,max_far_flux_closure,max_boundary_energy_fraction,max_eigen_residual}`. These checks establish numerical accounting for the stated discretizations and windows, not independent scientific review or a theorem about every smooth material interface.
