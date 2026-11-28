# Calculation coverage and standalone execution

The supplement is self-contained as a source/data/build package: no checkout, Git, production state or external scratch file is needed by its supported commands. It is not a self-contained operating system: Python libraries, TeX, Poppler, Linux/systemd resource control and a licensed Mathematica kernel are external prerequisites. `requirements.txt` pins the baseline Python libraries; the checked Mathematica version is in `calculations/verification.json`.

## Source organization and provenance

The handed-off static-box supplement is separately pinned in `calculations/static_box_provenance.json`; it does not change the baseline snapshot.

- `evidence/` is a read-only-by-convention snapshot of 105 files at `a635c83c`, including **33 Python scripts and the original Mathematica fixed-intake energy companion**. All same-directory Python imports were closed recursively from that commit. `SOURCE_MANIFEST.json` pins every byte. Root repository instructions are included as historical context, not as a claim of review clearance.
- `calculations/derive_sympy.py` and `calculations/derive.wl` are new, paper-local algebraic reproductions. They are separate from frozen baseline evidence and introduce no new constitutive law or trajectory. They compute from angular integrals, the capacity matrix, and the support energy before comparing with manuscript expressions. Their 19 equality checks pass in each engine; the checked operands, source hashes, exact commands, effective memory/swap limits and stdout are in `calculations/verification.json`.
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

Both new CAS scripts compute: isotropic gradient fraction; three fixed-shape sector masses; radial equilibrium and Hessian; equal-speed total closure; compactness; two live radius coefficients from stationarity; binding energy; leading binding-source ratio; force shielding; Kepler monopole coefficient; exact no-rim intakes in the monopole-mutual approximation; uniform-velocity collinear cancellation and absence of the first constant-acceleration term; zero-frequency outgoing self mass. They also print the collinear second-order coefficient. SymPy additionally converts the two saved Ritz eigenvalues into residuals relative to pi squared. The angular isotropy premise is not a proof of the full mode spectrum; the frozen Ritz source supplies that calculation. The scripts' domains exclude zero denominators, require positive radii and material coefficients, nonoverlapping/large separations for expansions, and subsonic motion for the collinear expansion. The rim-free result is the continuous zeta=0 boundary of the nonnegative-rim family.

These scripts do **not** prove full shape stability, a microscopic receiver/collar law, physical replenishment, tensor radiation, a global PDE existence theorem, or infinite-domain numerical convergence. The full RATTLE implementation and field bookkeeping remain inspectable in the frozen solver; the new 19-check supplement is not an exhaustive machine proof of every line of that code. No FORM ablation or fresh independent review is represented as having been performed in this revision.

**Static-box supplement (provenance gap closed by explicit handoff):** `calculations/static_box_bias.py` comes from the baseline independent review leg's `indep_box_bias.py`, supplied explicitly by the user after Round 3. It was not part of commit `a635c83c` and is kept outside the immutable `evidence/` snapshot. `calculations/static_box_provenance.json` retains the original source and stdout, their hashes, the exact path-only adaptation and all six frozen input hashes. The numerical algorithm, mode sets, quadrature settings and output formatting are unchanged. Run `python3 reproduce.py static-box-bias` to reproduce the static calculation under the 2 GiB / zero-swap / no-deadline guard.

The script uses separable one-dimensional heat-kernel/theta sums to compute the static periodic capacity and force ratio. Six cross-checks use the original L/N pairs (192/255, 256/383, 384/511) at each separation. Twelve extension rows use `N=int(L/0.75)|1`, so the extension grids at L=192 and 384 are N=257 and 513, **not** the trajectory grids. The extension covers L=192,384,768,1536,3072,6144 for d=40,80. The heat-kernel integration cutoff is an integration-domain parameter, not a runtime deadline.

The rerun command, source hash, effective limits and literal stdout are in `calculations/verification.json`. Printed six-box force ratios agree with their frozen counterparts to all ten displayed decimal places. The `~+28/L` coefficient is an approximate static scaling description; `L` near 1900 is the estimate obtained from that scaling and the 1.5% target, **not a directly evaluated box or a certified threshold**. No quadrature/cutoff/mesh error bound or rigorous infinite-L asymptotic theorem is supplied by this script. Its non-monotone d=80 sequence and large-box estimates are static periodic-sum evidence, not bounds on the evolved causal trajectories. Importing and rerunning a historical review instrument does not create a new formal review leg.


## What ran for this revision

Pure publication rendering, the two stated algebra reproductions, and one explicitly authorized rerun of the handed-off static periodic-sum script ran under the guard. Document builds, hash/rounding/cross-reference checks, import/configuration closure checks, and a fresh-extraction document build are mechanical validation. The original M1/M2, ODE/PDE, reserved evaluations, fixed-intake and legacy-control workloads were **not rerun**. Their supported launch plans are verified for bundled inputs; historical outputs retain their baseline status.
