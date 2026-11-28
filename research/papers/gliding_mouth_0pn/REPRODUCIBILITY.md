# Calculation coverage and standalone execution

The supplement is self-contained as a source/data/build package: no checkout, Git, production state or external scratch file is needed by its supported commands. It is not a self-contained operating system: Python libraries, TeX, Poppler, Linux/systemd resource control and a licensed Mathematica kernel are external prerequisites. `requirements.txt` pins the baseline Python libraries; the checked Mathematica version is in `calculations/verification.json`.

## Source organization and provenance

The handed-off static-box supplement is separately pinned in `calculations/static_box_provenance.json`; it does not change the baseline snapshot.

- `evidence/` is a read-only-by-convention snapshot of 105 files at `a635c83c`, including **33 Python scripts and the original Mathematica fixed-intake energy companion**. All same-directory Python imports were closed recursively from that commit. `SOURCE_MANIFEST.json` pins every byte. Root repository instructions are included as historical context, not as a claim of review clearance.
- `calculations/derive_sympy.py` and `calculations/derive.wl` are new, paper-local algebraic reproductions. They are separate from frozen baseline evidence and introduce no new trajectory. The added isotropic membrane is explicitly a sensitivity hypothesis, not a component of the frozen three-sector runs. They differentiate exact finite-speed integrands, the arbitrary-eigenvalue action and retarded potential, and invert the live capacity matrix before comparing with manuscript expressions. Their 86 equality checks pass in each engine; the checked operands, source hashes, exact commands, effective memory/swap limits and stdout are in `calculations/verification.json`.
- `reproduce.py` relocates paths in explicit configs, extracts embedded saved inputs for legacy reductions, verifies source checksums, selects original memory caps, and launches the unchanged bundled guard. It does not alter a solver or an input parameter. Runtime output is never written to `evidence/`.
- Historical collector scripts (`*package.py`, `*final_manifest.py`) are included to explain the original manifests. They consume old guard receipts and are **not** supported standalone launch targets. New receipts replace their administrative function. Do not run their historical configurations against any live repository.

Let `T` mean `evidence/software/stage1_solver/tools/` and `M` mean `evidence/research/pde_ledger_v3/_measurements/`. In the table, a target means `python3 reproduce.py TARGET`. Add `--plan` to inspect without execution. Workload caps are GiB; all use zero swap and no deadline.

| Calculation and manuscript role | Bundled source/input | Saved output and executable target | Cap |
|---|---|---|---:|
| Sector inertia, neutral Ritz mode, virial closure, fixed-drop capacity/Noether identities | `T/zero_pn_effective_m1.py`, `T/zero_pn_effective_config.json` | M1 result/stdout embedded in `M/zero_pn_effective_closeout.json`; `m1` | 2 |
| Outgoing impedance, steady subsonic shell, prescribed circular radiation, live-radius monopole | `T/zero_pn_effective_m2.py`, **`T/zero_pn_effective_m2_config.json`** | M2 result/stdout in same manifest; `m2` | 2 |
| Calibration and declaration/evaluation homogeneity | `T/zero_pn_effective_prepare.py`, `T/zero_pn_effective_m3_config.json` | `M/zero_pn_effective_predictions.json`, `...reserved.json`, `...resume.json`; `reserved` reuses frozen declaration | 2 |
| All 72 reduced trajectories with held/equilibrated radii | `T/zero_pn_effective_ode.py`, `...ode_live_config.json`, imports M2 pair state | `M/zero_pn_effective_ode_live.json`; `ode` | 2 |
| ODE reduction, refinements and historical three-point interpolation | `T/zero_pn_effective_ode_summary.py` | `M/zero_pn_effective_ode_summary.json`; `ode-summary` reads saved trajectories | 2 |
| Fourteen causal wave-PDE preparations | `T/zero_pn_effective_wave.py`, imports M2, `T/zero_pn_effective_wave_configs/*.json` | `M/zero_pn_effective_wave_CASE.json`; `wave --case CASE` | 6–28 |
| Causal comparators, time/grid/box controls and current summary | `T/zero_pn_effective_wave_summary.py`, `...causal_comparator.py`, `...wave_summary_config.json` | `M/zero_pn_effective_wave_summary.json`; `wave-summary` reads saved raw runs and the frozen causal cache | 28 |
| Acoustic/open and rigid-sphere controls | `T/gliding_sink_0pn.py` | `M/gliding_virial_0pn.json`, `runs.acoustic.measurements`; `rigid-gliding` | 8 |
| Passive export vs. capture; velocity/fixed-box controls | `T/gliding_sink_controls.py`, local `gliding_sink_0pn` import | Same manifest, `runs.controls.measurements`; `gliding-controls` | 4 |
| Earlier support/area sensitivity and hard-sphere capacities | `T/virial_sink_0pn.py` | Same manifest, `runs.virial.measurements`; `virial` | 2 |
| Earlier symbolic asymptotics and plots | `T/gliding_virial_0pn_summary.py`, `T/plot_gliding_virial_0pn.py` | Same manifest, embedded inputs automatically extracted by `gliding-summary` | 2 |
| Hard-sphere matched rim and arbitrary-ratio second-order residual | `T/rim_pair_binding_0pn.py`, `...config.json`, import `virial_sink_0pn` | `M/rim_pair_binding_0pn.json`, `runs.experiment.measurements`; `rim`, `rim-summary` | 2 |
| Fixed-intake moving-cut energy balance (different ensemble) | `T/two_drain_energy.py` (SymPy), `T/two_drain_energy.wl` (Mathematica) | `evidence/docs/_measurements/two_drain_energy.json`; `energy-sympy`, `energy-wolfram` | 2 |
| Finite-depth rigid-throat radius controls (context only) | `T/mouth_radius_pivot.py` and transitive `mouth_*` imports | `M/mouth_radius_pivot.json`, exact `cases[].worker_command`; `rigid-throat --case r1_n30_box28` (other names from manifest) | Original case cap |
| Manuscript's leading analytic identities | New `calculations/derive_sympy.py`, `derive.wl` | `calculations/verification.json`; `algebra-sympy`, `algebra-wolfram` | 2 |
| Static periodic-box cross-checks and large-box bias estimates | Handed-off `calculations/static_box_bias.py`; six frozen raw run JSONs | Literal output and resource record in `calculations/verification.json`; `static-box-bias` | 2 |
| Publication figures | New `render_figures.py`, saved ODE summary, wave summary and crossing trajectory | Four vector PDFs and `figures/provenance.json`; `figures` | 2 |

The original fixed-depth archived comparisons (`archive[]` in the radius-pivot manifest) include their worker commands and outputs. Their imported sources are also bundled; they are not production-state continuations. Radius 3 is not among the supported cases. No production state is required or read by this package.

## PDE cases

`z0_d40`, `z0_d80`, `z05_d40`, `z05_d80`, `z05_d40_dt`, `z05_d80_dt` use 6 GiB; `z05_d40_grid`, `z05_d80_grid`, `z05_d40_box`, `z05_d80_box`, `z05_d40_curved`, `z05_d40_causal` use at most 12 GiB (the curved target uses 6); `z05_d40_box384`, `z05_d80_box384` use 28 GiB. The original config fixes all L/N/dt/end-time values. `wave-summary` is an optional expensive spectral reduction; publication plotting does **not** call it.

The launcher reuses the frozen historical prediction manifest and saved M1/M2 inputs. It reproduces each workload, not a new sequential scientific declaration. Changes in embedded path strings, timings, timestamp metadata and floating-point implementations mean byte-identical recomputed result manifests are not expected. Preserve the scientific quantities and documented tolerances; do not use the saved desired outputs as tuning criteria.

## Algebra coverage and limits

The hardened CAS supplements start from the exact unexpanded finite-speed integrands with live shape, the radial Dirichlet eigenmode and an arbitrary eigenvalue function, the live two-body capacity potential, and the implicitly retarded scalar potential on both observer sides. `calculations/COVERAGE.md` maps every check group to its starting object, domain and exclusions. The total/partial force comparison retains terms through `x^4`, requiring stationarity through `x^2`; the signed intake derivative is checked before its square enters the monopole coefficient. The collinear series explicitly converts the retarded-distance acceleration parameter to current separation.

The original 19-check versions are preserved at commit `304224b6`; their checks were valid but narrower than a derivation from every stated starting equation. The hardened version is still author reproduction, not a formal proof or independent review. It does **not** establish full shape stability, microscopic recoil/mobility, physical replenishment, tensor radiation, a global PDE existence theorem, or an infinite-domain numerical limit. No optional second-order binding claim, hard-sphere equivalence claim, or new trajectory is introduced.

**Static-box supplement (provenance gap closed by explicit handoff):** `calculations/static_box_bias.py` comes from the baseline independent review leg's `indep_box_bias.py`, supplied explicitly by the user after Round 3. It was not part of commit `a635c83c` and is kept outside the immutable `evidence/` snapshot. `calculations/static_box_provenance.json` retains the original source and stdout, their hashes, the exact path-only adaptation and all six frozen input hashes. The numerical algorithm, mode sets, quadrature settings and output formatting are unchanged. Run `python3 reproduce.py static-box-bias` to reproduce the static calculation under the 2 GiB / zero-swap / no-deadline guard.

The script uses separable one-dimensional heat-kernel/theta sums to compute the static periodic capacity and force ratio. Six cross-checks use the original L/N pairs (192/255, 256/383, 384/511) at each separation. Twelve extension rows use `N=int(L/0.75)|1`, so the extension grids at L=192 and 384 are N=257 and 513, **not** the trajectory grids. The extension covers L=192,384,768,1536,3072,6144 for d=40,80. The heat-kernel integration cutoff is an integration-domain parameter, not a runtime deadline.

The rerun command, source hash, effective limits and literal stdout are in `calculations/verification.json`. Printed six-box force ratios agree with their frozen counterparts to all ten displayed decimal places. The `~+28/L` coefficient is an approximate static scaling description; `L` near 1900 is the estimate obtained from that scaling and the 1.5% target, **not a directly evaluated box or a certified threshold**. No quadrature/cutoff/mesh error bound or rigorous infinite-L asymptotic theorem is supplied by this script. Its non-monotone d=80 sequence and large-box estimates are static periodic-sum evidence, not bounds on the evolved causal trajectories. Importing and rerunning a historical review instrument does not create a new formal review leg.

**Fixed-spacing limitation and conditional continuum asymptote.** The large-box extension holds `Delta x` approximately 0.75 while increasing L; its truncated spectral sums are compared with the continuum open force. Increasing L therefore does not remove the grid cutoff. A small L-independent cutoff offset in that ratio produces an upward contribution proportional to L in `(F_box/F_open-1)*L`, consistent with the mild drift in the largest L=3072,6144 rows. The already bundled fixed-L grid-control discrepancy is `0.00018275258079290395` (about `1.83e-4`); it is a different numerical diagnostic, **not a measurement or bound of this static cutoff floor**. No unbundled refined-grid value is adopted here.

Both hardened CAS scripts derive the following coefficient **conditional on** the supplied continuum Green-function expansion `J_box = J_open - xi_M*11^T/(4*pi*L) + O(L^-3)` at fixed radii and separation:

`F_box/F_open - 1 = [2*xi_M*(R1+R2-2*R1*R2/d)/(1-R1*R2/d^2)]/L + O(L^-2)`.

The calculation uses the rank-one shifted capacity matrix directly; the shift is independent of separation at this order, so the force-kernel derivative is unchanged. For radii 1 and 4 the coefficient approaches `10*xi_M` as separation grows. The scripts do not evaluate the simple-cubic Madelung constant, derive the continuum Green expansion, or certify the spectral cutoff. In particular, the fixed-spacing sequence is not a pure continuum `1/L` limit. This qualification strengthens the existing finite-box caveat and leaves the faithful `static_box_bias.py` copy unchanged.

## What ran for this revision

The hardened SymPy and Mathematica sources each executed once under the 2 GiB / zero-swap guard and completed all 86 checks. Mathematica printed three `Limit::alimv` notices and a `General::stop` notice: the global `r>0` assumption is ignored when evaluating the explicit radial endpoint limits. The sine mode has a removable origin and the two-sided limits equal the required interior limits. The literal notices are retained and specifically recognized by the validator; they were not suppressed and the successful run was not replayed. `verification.json` separates the current results from the superseded 19-check records pinned to commit `304224b6`, the bundled 62-check sources under calculations/history/cas62/, and 81-check results pinned to commit 8771b331.

The figure rendering and historical static-box run retained in the manifest belong to earlier package revisions and were not repeated here. Mechanical source/output checks and the fresh-extraction document build ran for this revision. No original M1/M2, ODE/PDE, reserved-body or legacy-control workload was rerun.

## Authorized analytic sensitivity extension

The current 86-check supplement adds the linear response to three independent speed shifts at fixed rest-energy coefficients. The internal coefficient contributes two-thirds of the response only for a common fractional shift of all three speeds; arbitrary independent shifts need not have that partition. Radius-independent common coefficients retain homogeneous D/M even when equal-reference-speed closure fails.

The added Nambu–Goto membrane is a separate constitutive sensitivity hypothesis. Its angular kernel is derived from the cofactor area transformation and the transformed normal velocity, then differentiated with live shape. The checks establish its mass, integrated stress, contracted action, changed radial support and Hessian, equal-speed energy–inertia closure, and first-order D/M variation. The induced radius shifts at fixed conserved support are solved explicitly, confirming the same coefficient. The small-area expansion holds at fixed leading radius ratio with eta*max(1,Q)/(1+zeta) much less than one. No baseline ODE/PDE data include this membrane.

Both scripts also print the exact mode counts 133432831 and 16796884481 for the frozen N=511 grid and proposed N=2561 grid. Their ratio is 125.88269584867011, rounded to 126; scaling a 28 GiB allocation gives 3.4421049646120732 TiB, rounded to 3.4. These are mechanical estimates, not a new grid run or measured memory requirement. The proposed free-space/absorbing-boundary route is an algorithmic outlook requiring its own accuracy, reflection and conservation tests; it does not close physical replenishment.


## Structural constraint and static-factor diagnostic

Run `python3 reproduce.py static-collapse` for the deterministic endpoint reduction. It reads exactly six frozen baseline JSONs, hashes them, and writes `calculations/static_collapse.json`. This is static division and reference/geometry arithmetic; it evolves no state. The current SymPy and Mathematica supplements each executed once under 2 GiB / zero swap / no deadlines with 86 zero residuals, including five added general-compactness/limiting-speed/carrier-fraction checks. The diagnostic also executed once under the same guard. Its literal stdout, input/source/output hashes and effective limits are in `calculations/verification.json`.

The geometric correction for an acceleration ratio between initial separations 40 and 80 is a **ratio of squared distance ratios**, H_i = (d_current/d_frozen_i)^2_40 / (d_current/d_frozen_i)^2_80. Using only the first factor does not reproduce the review's quoted 0.9947 and 0.9792. At L=384 the proper factors explain most, but not all, of the offset from instantaneous open-static references: residuals are +0.19026105282129446% and +0.2474582445745277%. Static division does not remove periodic changes to intake, self-inertia, observed positions or image waves. It is not an open-domain extrapolation.

The 0.33978510378400717% equivalent-mass sensitivity is the maximum comparator discrepancy divided by the **isolated** carrier inertia fraction 2/9. It assumes that discrepancy is assigned to inertia at first order. Forcing/history/box effects are not independently separated, so it is not a measured carrier-mass error bar.

The SI illustrations use the explicitly bundled CODATA 2022 central values and their NIST source URL. They conditionally identify model G,c,M with measured G, vacuum light speed and proton mass; they neither calibrate the model nor justify a continuum below the Planck scale. Large-rim monopole amplification is restricted to R_i/d << 1, requiring (1+zeta)(v_K/c)^2 << 1 for comparable radii. No composite-body or astronomical bound is derived.
