Probe 29 reproduces all three saved modules and all 2,608 stdout bytes. The specific R2 counterexamples now pass their regression checks. R3 found a nearby coupling where the solver still selects an unstable phase, and **11 distinct invalid mutations that both validators accept**.

### Mean-field solver

At \(\beta_\parallel=1.4\), using the saved transverse boundary `0.2953504308410502`, I obtained the following results. The last column comes from independently evaluating the two stationarity equations at the returned links. [Uniform solver](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_alpha_em_layer_vs_thick.py:797)

| Boundary multiplier | Returned \(u_\perp\) | Returned \(F\) | Independent residual |
|---|---:|---:|---:|
| `0.99` | `0.0` | `-0.7624531016639251` | `3.33e-16` |
| `1.001` | `0.04565314344417576` | `-0.7624541444040281` | `2.22e-16` |
| `1.01` | `0.14324837117368228` | `-0.762556324801386` | `9.80e-15` |

The `1.001×` result reproduces R2’s lower-energy ordered branch. The `(0.4, 0.4)` confined control returned exactly `(0.0, 0.0, 0.0, 0.0)`. The requested single-layer slab selected `f_global_min == f_ordered_branch == -5.009326287108706e-13`. [Slab selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_alpha_em_layer_vs_thick.py:947)

**Major finding.** At `1.000895105×` the same boundary, or \(\beta_\perp=0.2956148004884482\), the solver returns \(u_\perp=0\) and \(F=-0.7624531016639251\). Its transverse linear multiplier is `1.0008951050000015`, so that branch is unstable. A 60-digit independent solve gives \(u_\perp=0.04319637588555215\) and \(F=-0.7624539372199298\), lower by `8.35556006060795e-7`. The production root finder actually reached this branch with residual `1.11e-16`, but its `success=False` flag excluded it from energy comparison. Separately, at `1.0043037974683544×`, the solver returned residual `5.101474798152594e-13`, above the documented `1e-13` threshold. [Root acceptance](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_alpha_em_layer_vs_thick.py:870) · [Residual cutoff](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_alpha_em_layer_vs_thick.py:824)

### Validators

Both validators rejected the `N_6.f_ordered_branch -= 1e-10` mutation and each individual zero replacement for `g4d_quad_conv_rel`, `N_20.gap_resid`, and `layer_phase_pass.resid`. Both signs of `10**400` were rejected in **all 338 numeric module fields**, including `sum_nc_q2`. The record validator also rejected both signs in all four numeric metadata fields. For an `elapsed_seconds`-only mutation, the observed pair was `True / False` because `validate_results(a,b,c)` receives only the unchanged modules. [Public validator signatures and metadata checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_alpha_em_layer_vs_thick.py:1610)

| Fresh mutation sweep | Calls | Uncaught exceptions | False accepts |
|---|---:|---:|---:|
| `validate_results` | 6,694 | 0 | 11 |
| `evaluate_record_valid` | 6,830 | 0 | 11 |

The sweep covered missing and extra keys, type confusion, oversized integers, NaN, both infinities, `±1e308`, sign flips, residual erasure and branch substitutions. It included two valid elapsed-time controls. Deterministic numerical references were memoized for the sweep. All 11 false accepts reproduced with the unmodified functions on fresh records.

| Accepted mutation | Cases | Consequence |
|---|---:|---|
| Set a measured diagnostic to `5e-324` | 4 | The N=20 gap, 4D quadrature, layer and deconfined residual checks accept effective erasure. |
| Increase a uniform row’s `u_par` by `1e-11` | 2 | The layer and deconfined residuals become `7.2473e-12` and `7.8556e-12` while their recorded residuals stay below `1e-15`. |
| Increase a P29C copy of a P29B slab tadpole sum by `1e-10` | 4 | Each copied value can disagree with its source. |
| Move both winning L48 energies one float toward zero | 1 | The recorded box discrepancy stays zero although the two recorded energies imply `1.529551586645534e-16`. |

### Physics, reporting and provenance

Independent checks reproduced all six stationarity derivatives, all 17 saved slab energies within `1.25e-14`, the homogeneous plaquette value `0.5` and spectral bound `0.25`, the three finite-slab kernel averages, the Probe 26 shortfall, both KK poles, the QED and EW running, the downward benchmarks and the conditional NDA window ratios. The upstream grain scale is `1.8738053018664833e19 GeV`, giving saved QED `60.767341781606866`. Stdout prints `N>=189..366`. The hadronic step exceeds `0.027609` by `0.9007859678%`. The docstring gives `0.90%` and names the authors. The full Keshavarzi, Nomura & Teubner citation, *Phys. Rev. D* **101**, 014029 (2020), appears beside the reference constant. [Saved results](/var/projects/toy_physics/research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_results.json) · [Upstream grain scale](/var/projects/toy_physics/research/substructure_gates/results/probe28_3d_stage3_photon_confinement_origin_results.json:166) · [KNT, Eq. 3.15](https://arxiv.org/pdf/1911.00367)

The script SHA-256 matches the JSON exactly: `d1299ef995e2faf4729ba044f16efe0388490be2c14dc4cb047f9bfed51d5547`. An in-memory replay matched saved and guarded stdout byte-for-byte. Guard and child both recorded `exitCode=0`, stderr was empty, and the record reported zero warnings. Warning injections during execution, module validation and final record validation each produced exit `1` and `run_valid=False`. Repository HEAD was `76c684f393aeb207f683d471d4690eb66dcbdd35`. The audited artifacts were untracked, and this audit made no repository changes. [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_stdout.txt) · [Guarded outcome](/var/projects/toy_physics/_scratch/s11c/probe29_9b/outcome.json)

**Verdict — NEEDS REVISION.**

**Scope.** This read-only verdict covers `probe29_v3`’s saved conditional calculations, the tested mean-field branches, validator behavior and run provenance. Path A brackets the 4D RG targets without adding thin KK shifts. Path B’s sharp-wall window transfers Probe 28’s fit from \(m_{\rm in}/M_b=1\) to approximately \(147.13\). The verified benchmarks leave embedded-slab photon masslessness and helicity modulus, joint electroweak and KK matching, a microscopic prediction of \(1/137\), and Newtonian two-mouth free fall open.