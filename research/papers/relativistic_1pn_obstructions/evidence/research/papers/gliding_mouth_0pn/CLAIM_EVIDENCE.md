# Claim-to-evidence map

Scientific baseline: `a635c83c9f8394daf071c9c007cc9ce8d3977428`. Baseline paths below refer to byte-for-byte copies under `evidence/`, never the changing checkout. Explicitly named `calculations/` files are separately pinned publication supplements. `SOURCE_MANIFEST.json` identifies every file and its SHA-256. This map is an authoring aid, not an independent review verdict.

Deliverable: a reproducible, conditional effective-model manuscript for author inspection. The original evidence remains frozen; Option B adds ten explicitly authorized, separately identified single-mouth evolution experiments. No production-state reads, reserved-radius evaluations or formal review rounds were performed. Paper-local algebra, static reductions and plotting are identified below.

## Evidence register

Paths beginning with `M/` below expand to `evidence/research/pde_ledger_v3/_measurements/`; `T/` to `evidence/software/stage1_solver/tools/`; `R/` to `evidence/software/stage1_solver/reports/`.

| ID | Principal records | Source / relevant selectors |
|---|---|---|
| E1 | `M/zero_pn_effective_closeout.json` | Embedded `runs[label=milestone_1 or milestone_2].result.rows`; `T/zero_pn_effective_m1.py`, `T/zero_pn_effective_m2.py` and their configurations. Original commands and literal stdout are embedded. |
| E2 | `M/zero_pn_effective_predictions.json`, `M/zero_pn_effective_reserved.json`, `M/zero_pn_effective_resume.json` | `T/zero_pn_effective_prepare.py`; `groups[].isolated`, `reserved_predictions`, `pair_predictions`; `rows[test=reserved_evaluation]`; continuation run results. |
| E3 | `M/zero_pn_effective_ode_live.json`, `M/zero_pn_effective_ode_summary.json` | `T/zero_pn_effective_ode.py`, live configuration; `ode_trajectory`, `ode_refinement`, `asymptotic_fit` rows. |
| E4 | `M/zero_pn_effective_wave_summary.json`, its 14 referenced raw run JSONs, `M/zero_pn_effective_wave_crossing_check.json` | `T/zero_pn_effective_wave.py`, configurations; `wave_run_summary`, `wave_causal_state`, `wave_causal_windows`, `wave_control_comparison`, `wave_separation_comparison`, `raw_box_sequence`; `T/zero_pn_effective_causal_comparator.py`. |
| E5 | `R/zero_pn_effective_closeout.md`, `R/zero_pn_effective_closeout_methods.md`, `M/zero_pn_effective_m3.json`, `M/zero_pn_effective_m3_build.json` | Current interpretation, especially methods §§13–15; active source/result/collector hashes and guarded execution records. |
| E6 | `M/gliding_virial_0pn.json`, `M/rim_pair_binding_0pn.json`, corresponding reports/methods/scripts | Earlier open/rigid comparison, recoil alternatives, support sensitivity and hard-sphere rim binding. Not all use the present sector inertia. |
| E7 | `R/two_drain_energy.md`, `evidence/docs/_measurements/two_drain_energy.json` | Fixed-intake moving-cut benchmark, different ensemble. |
| E8 | `R/mouth_radius_pivot.md`, `M/mouth_radius_pivot.json`, `M/mouth_carrier_0pn.json` | Archived finite-box rigid family; contextual report/manifest only, no production-state loads. |

## Claims and limits

**A** = imposed constitutive assumption; **D** = deduction within a specified action/approximation; **N** = saved numerical evidence; **U** = unresolved obligation. A numerical evaluation of a constitutive identity is not independent physical evidence for that identity.

| Manuscript claim | Type | Exact evidence and construction | Qualification / unresolved issue |
|---|---|---|---|
| Rigid wall obstructs radius universality | D, N | E6 report §1; rigid added-mass control, exponent `2.999625963088794`; E8 finite-depth trend | Cubic added mass versus linear fixed-drop intake. Finite-box, different preparations; not a universal theorem against every rigid geometry. |
| Permeability does not enforce capture | A, D, N | E6 passive-export and reciprocal-source alternatives; `T/gliding_sink_controls.py` | Receiving bulk is prescribed. `C/D=1` does not follow from openness alone. |
| Mobile-mouth action and positive source | A, D | E5 methods §1; E1 `noether.wave_equation_sign`; action and scripts | Gaussian source, fixed drop, no assigned bare mass, no impermeable carrier wall. |
| Neutral `B/R` support and linear rim | A, D | E5 methods §§1–2; E1 eigenmode/action calculations | Selective confinement and conserved mode action imposed. General shape stability unproved. |
| `M=2Ef/(3cs²)+2Er/(3cw²)+4Ei/(3cg²)` | D, N | E1 `symbolic_mass`, `neutral_mode`, `rest_closure`, `boost`, `zero_speed_extrapolation`; M1 code | Canonical derivative at fixed shape; effective mode approximation. Not a mass assigned by `E/c²`. |
| Equal-speed virial `M=E0/c²` | A, D, N | E1 `symbolic_mass`, `rest_closure`; E5 §2 | Stationarity inserted analytically in M1; Legendre energy routes are not independent for all sectors. Equal speeds require independent physics. |
| Zero integrated spherical stress | D, N | E1 `rest_closure` stress fields; E5 §2 | Cycle-averaged internal mode. One stationary shape derivative is not a general stability proof. |
| Reciprocal recoil and tow probe | A, D | E1 `port_recoil`, `tow_superposition`; E5 §3 | `Phi_b=Ub·X` is an added effective probe law. No resolved receiving bulk; printed cancellation is an identity. |
| Attractive fixed-drop interaction | D | E1 `noether.fixed_drop_pair_energy`, far expansion; E5 §§1,3 | Positive field energy; negative interaction after static elimination. Fixed-intake source work cannot be omitted or imported unchanged. |
| Family-wide isolated universal response | A, D, N | E2 `groups[].isolated`, E1 sector mass | Common coefficients and support law; arbitrary composition not tested. Common unequal speeds preserve radius scaling but not generally `M=E0/c²`. |
| Reserved `(7,10)` residual `2.220446049250313e-16` | N, D | E2 reserved `fractional_residuals`, resume summary | Exact linear homogeneity makes success algebraically guaranteed. No empirical holdout claim. Radius 3 remains blind. |
| Predictions precede reserved evaluation | N (provenance) | Declaration timestamp `2026-11-27T22:01:43.575098+00:00`; evaluation `declaration_loaded_before_evaluation`; SHA-256 `5b8e14dd183bf58653fe0768da10eb321f355cb5e9d9749b4a56b53c14dd1af1` | Genuine file pinning and separate runs, not extra scientific independence. Source force coefficient was imposed by coupling. |
| Relaxed finite-separation shielding | D, N | E5 §§5,8–9; E1 `live_radial_intake`; E3 samples; `pair_state()` in M2 | Both radii vary. Gaussian mutual kernel approximated by monopole; closest tested rim tail `7.851784157770522e-64`. Leading isolated kinetic truncation. |
| Exact equal-speed compactness `1/(1+zeta)` | D | E5 current report and methods §2, isolated `D`, `M`, `G` formulas | Order-unity compactness; no horizon derivation. Shielding is 1PN-sized but not a complete 1PN prediction. |
| Retained radial monopole and Kepler `(v/c)^5` counting | D, N | E1 `live_radial_intake`, `radial_drag_limit`; E2 continuation Kepler rows; E5 §§5–6 | Low frequency, outgoing boundary, relaxed adiabatic radii. A future discriminator; not GR tensor radiation. |
| Zero-rim relaxed `Q'=0` | D, N | E5 §5; E1 M2 implicit derivative | Exact in monopole-mutual model. Roundoff resistance is not a physical residual; no assertion about overlap, higher multipoles, or held widths. |
| 72 ODE trajectories and closed budgets | D, N | E3 `ode_trajectory` plus E5 §§9,12 | The accumulator makes the closed budget an analytic identity. Runs verify integration. Three-point quadratic has zero fit degrees of freedom. |
| Direct constrained carrier evolution | A, N | E4 raw `preparation`, `state`, `summary`; wave source code | Fixed widths and constant material masses; no separate assigned carrier mass. Not a relaxed-radius PDE. |
| Periodic uniform return | A, D | E4 `preparation.zero_mode`, wave code `g[0,0,0]=0` | Numerical boundary closure, not a physical return mechanism or closure of R-S14a-01. |
| Correct non-double-counted momentum | D, N | E4 states `P_body`, `P_field`, `P_total`; E5 §§10,14 | Momentum conservation alone cannot reject an excessive mass used consistently in EOM and diagnostics; pre-crossing acceleration is the direct discrimination. |
| Frozen/open-self comparator agreement | N | E4 `wave_causal_windows.pre_crossing`; Eq. (cmp); E5 §13 | Uses observed position and intake, exact frozen grid gradient, approximate algebraic self mass. No independently evolved open trajectory. |
| Wave crossing changes favored forcing | N | E4 crossing `wave_causal_windows.post_crossing`; E5 §14 | Current/open discrepancy `0.00612169927005235`, frozen/open `0.17475745298665957`; does not distinguish open from box mass post-crossing. No unique `v²/c²` attribution. |
| Raw three-box trend | N | E4 `raw_box_sequence`, `wave_separation_comparison` at L=192,256,384 | Raw ratios, no image multipliers; remaining static force bias at L=384 about +7.0%/+2.9%. Not resolved infinite-domain convergence. |
| Large-box static bias comparison | N, interpretation | E4 `wave_run_summary.preparation.box_force_ratio_to_open`; E5 §15 | The original independent-review instrument was explicitly handed off and rerun once as `calculations/static_box_bias.py`; provenance and literal output are bundled separately. Approximate static scaling, not a causal bound or certified infinite-domain limit. |
| PDE energy/constraint residuals | N | E4 `wave_run_summary` and raw `summary`; crossing maximal values in manuscript | Sampled drop diagnostic differs from integrator residual and includes t=0; no physical energy loss inferred from error. |
| Grid/time controls | N | E4 `wave_control_comparison`, exact metric defined in manuscript | Radial controls, not formal error bars or curved-run refinement. Box sensitivity dominates. |
| Curved run has transverse response | N | E4 `z05_d40_curved` summary/state rows; E5 §§11–12 | Startup transient, not a steady-drag bound; no separate curved refinement. |
| Steady subsonic carrier has no radiating shell | D | E1 M2 `steady_translation`, denominator analysis | Linear carrier and prescribed steady motion. Not a proof of zero total material/bulk drag. |
| Circular dipole cancellation | D, N | E1 M2 `circular_pair_radiation` and saved summary exponents | Prescribed orbit, constant intake; does not test radial monopole or self-consistent orbit. |
| Screening/retardation window | A, D, N | E1 M2 `return_window`, `window_threshold` | Separate imposed Helmholtz closure and separate budgets. Uniform box return is different. |
| Potential contribution and novelty | Literature comparison, inference | `LITERATURE.md`, verified `references.bib` | Integrated construction and causal verification are plausible contributions. No priority claim, no novelty for inverse-square sink forces or stress balance individually. |

## Reconciliation of historical statements

1. The planning note is preserved only as history. Its “blind prediction,” “open-domain convergence,” and combined ODE/PDE language are narrowed in this draft.
2. Methods §§5 and 8 record earlier stops; §§6 and 9 supersede those stops. §§11–12's unresolved instantaneous-comparator disposition is superseded by §§13–15's causal interpretation. Raw data are preserved.
3. The earlier gliding/virial support test used `Ef/cs²` in an ansatz; the rim addendum also tried `2Ef/(3cs²)` while retaining different other sector weights. The present M1 derivation changes the full partition. Old area-tension and matched-rim numerical coefficients are not treated as predictions of the current action.
4. Hard-sphere images and Gaussian sources are different preparations. Zero-rim intake cancellation is exact only in the present monopole-mutual reduction; historical hard-sphere higher-order residuals are not contradictory.
5. Original manifests call work “uncommitted” relative to `89ab484e`; the user subsequently checkpointed the package at `a635c83c`. We preserve those historical strings, rather than rewriting evidence. Current closeout reports one non-author leg plus orchestrator verification with the other leg waived. Formal two-leg review and manuscript review remain pending.
6. `_instantaneous` collector hashes describe an earlier snapshot and can refer to subsequently changed collector/configuration files. Active M3/build pins are checked against the frozen commit; no blanket claim is made that every historical hash matches a later file of the same name.

## Reproduction boundary

Publication figures are vector PDFs rendered by `render_figures.py` directly from frozen saved samples. Their input/output/renderer hashes and selectors are in `figures/provenance.json`. No fits, image multipliers, new PDE/ODE trajectories, or changing working-tree results are used. `NUMBER_PROVENANCE.json` preserves every original full-precision numeric literal and its pinned sources; `validate_package.py` checks the rounded display within half its final decimal place. This checks serialization, not physical accuracy to the last digit.

## Revision findings and additional claim qualifications

| Claim | Type | Evidence | Limit |
|---|---|---|---|
| Leading binding/source ratio is `2*zeta` for arbitrary positive mass ratio | D | Equal-speed isolated mass plus leading live-radius capacity and potential expansion; new paper-local `calculations/derive_sympy.py` and `derive.wl`, literal outputs in `calculations/verification.json` | Author algebra reproduction of existing equations, not a new empirical test or formal review. Does not establish composite inertia or strong equivalence. |
| Hard-sphere matched residual `-R10*R20/(3*d^2)` | D, earlier model | E6 `rim_pair_binding_0pn.py`, `unequal_expansion`, alpha=1 equal-speed matched zeta=1/2 branch | Same isolated total mass, different sector assignment and hard-sphere mutual kernel. Not a Gaussian second-order claim. |
| Rim/no-rim speed deviations | D, N | E1 sector formula and saved mass cases | Rim zeta=1/2: +2/3, -1/6; no rim: +1, -1/4 at cs=0.5,2 with other speeds 1. |
| Area sensitivity `-3 eta (Q-1)/2` | D, earlier model | E6 virial source and summary; earlier no-rim equal-speed mass ansatz | Saved symmetric spread about 0.274%, not numerically identical to the leading baseline-relative 0.27525% at eta=1e-6,Q=1836. This is not a MICROSCOPE material comparison. |
| Constant-strength collinear scalar LW cancellation | D, scoped | E5 report; paper-local two-CAS check gives uniform-velocity ratio 1 and zero linear constant-acceleration coefficient | Current separation, point source, locally constant acceleration. Does not eliminate changing intake, jerk, finite width, periodic images or general 3D effects. |
| Additional static-sum bias estimates | N, approximate static interpretation | E5 methods §15; handed-off `calculations/static_box_bias.py`, `static_box_provenance.json`; rerun in `verification.json` | Six original-grid cross-checks and twelve static extension rows. `~28/L` is approximate scaling; L near 1900 is inferred, not a sampled or certified threshold. Extension grids use N=int(L/0.75)\|1. No causal trajectory bound or new formal review. |
| Tensor and timing outlook | U, literature context | `WeinbergWitten1980`, `TaylorWeisberg1982`; LITERATURE.md | WW hypotheses are not automatically satisfied by a preferred-frame medium. No pulsar constraint or complete radiation theory is derived. |

The two new symbolic scripts share authorship and cannot count as two independent review legs. They establish only the stated algebra under their supplied premises. No fresh review or PDE/ODE evolution ran in this revision. The historical static periodic-sum instrument was rerun once by explicit authorization. `REPRODUCIBILITY.md` maps all sources, inputs, supported commands and scope limits.

## Full-precision display register

Each row lists an original numeric token, its rounded display token and all frozen source locations in `NUMBER_PROVENANCE.json`. Mantissas of scientific notation retain their exponent in the claim rows and source data; the JSON register is a formatting audit, not a replacement measurement manifest.

| Original token | Rounded token |
|---|---|
| `0.0000015387991113373214` | `1.5388e-06` |
| `0.0000030446535393067703` | `3.0447e-06` |
| `0.000010449135322567216` | `1.0449e-05` |
| `0.00006160934642784603` | `6.1609e-05` |
| `0.00015927666390158635` | `0.00015928` |
| `0.0001685226254889818` | `0.00016852` |
| `0.00018262139393370732` | `0.00018262` |
| `0.00018275258079290395` | `0.00018275` |
| `0.00029628834881423316` | `0.00029629` |
| `0.00037839053231427625` | `0.00037839` |
| `0.0007343549712486297` | `0.00073435` |
| `0.0007550780084089048` | `0.00075508` |
| `0.0008377580409572795` | `0.00083776` |
| `0.0016755160819145523` | `0.0016755` |
| `0.0019355467228924235` | `0.0019355` |
| `0.003844488216107297` | `0.0038445` |
| `0.005026548245743663` | `0.0050265` |
| `0.00612169927005235` | `0.0061217` |
| `0.006776371978573756` | `0.0067764` |
| `0.007539822368615495` | `0.0075398` |
| `0.007539822368615503` | `0.0075398` |
| `0.12377437031885563` | `0.12377` |
| `0.14146066943949676` | `0.14146` |
| `0.1485547402530155` | `0.14855` |
| `0.17475745298665957` | `0.17476` |
| `0.33333333333333187` | `0.33333` |
| `0.3587756474681356` | `0.35878` |
| `0.9548946648152652` | `0.95489` |
| `0.9782127406283523` | `0.97821` |
| `0.9892885088777851` | `0.98929` |
| `0.9999748300953025` | `0.99997` |
| `1.029316074794632` | `1.0293` |
| `1.0696810587620165` | `1.0697` |
| `1.21217487951527` | `1.2122` |
| `1.3790504849175989` | `1.3791` |
| `1.3877787807814457` | `1.3878` |
| `1.3883688052664217` | `1.3884` |
| `1.9003113528163016` | `1.9003` |
| `198.94367886486938` | `198.94` |
| `2.1222953949795453` | `2.1223` |
| `2.220446049250313` | `2.2204` |
| `2.999625963088794` | `2.9996` |
| `3.422970337938686` | `3.423` |
| `3.8672313950035617` | `3.8672` |
| `3.9307512626626493` | `3.9308` |
| `3.945100415320329` | `3.9451` |
| `33.33333333333336` | `33.333` |
| `4.070866843926344` | `4.0709` |
| `4.10647939025677` | `4.1065` |
| `4.110261387332591` | `4.1103` |
| `4.115600715947184` | `4.1156` |
| `4.485268468432928` | `4.4853` |
| `4.628745011253238` | `4.6287` |
| `4.644548634580303` | `4.6445` |
| `50.00000000000003` | `50` |
| `7.005390517406287` | `7.0054` |
| `7.22054023347528` | `7.2205` |
| `7.851784157770522` | `7.8518` |
| `88.41941282883087` | `88.419` |
| `9.71445146547012` | `9.7145` |
| `9.869604401089433` | `9.8696` |
| `9.86960441298482` | `9.8696` |
| `0.9844088805991712` | `0.98441` |
| `0.9316115643141752` | `0.93161` |
| `0.5610984445451584` | `0.56110` |
| `0.5473129886976905` | `0.54731` |
| `0.9807375431755015` | `0.98074` |
| `0.9300323123915402` | `0.93003` |
| `0.8708813393309545` | `0.87088` |
| `0.852273599562294` | `0.85227` |
| `0.9641615512086468` | `0.96416` |
| `0.915930906944918` | `0.91593` |
| `0.9725961793182994` | `0.97260` |
| `0.9533981385270003` | `0.95340` |
| `0.0007550780084089048` | `7.55e-4` |

## Handed-off static-box display provenance

`NUMBER_PROVENANCE.json` adds the script's printed `0.032181` fraction at d=80,L=768,N=1025, displayed as `+3.2%` after multiplication by 100. It separately identifies `~+28/L` and `L` near `1900` as approximate static estimates. The script does not evaluate L=1900 or provide a certified threshold. Original output precision is preserved; full machine-precision values are not invented from printed decimals. Six cross-check and twelve extension rows are retained literally in `calculations/verification.json`; that stdout exactly matches the handed-off review output.

## Adversarial-audit hardening of the author CAS supplement

The supplied Gemini audit identified correct but incompletely grounded checks in the previous paper-local CAS scripts. The revised `calculations/derive_sympy.py` and `derive.wl` now derive sector inertia and shape derivatives from exact live-shape integrands; evaluate the actual spherical Dirichlet mode and volume integrals; retain an arbitrary eigenvalue function; derive both-sided scalar retarded forces by implicit differentiation; and explicitly verify radius stationarity, total/partial force agreement through `d^-4`, held-width shielding, signed intake differentiation and the exact zero-rim branch. Both guarded runs completed the same 62 named equality checks with zero residuals. The original 19-check results are preserved separately in `verification.json`, pinned to `304224b6`. `calculations/COVERAGE.md` states the domains and omissions. Same-author implementation and zero residuals are not independent scientific review.

The exact rank-one capacity manipulation derives the leading static force-ratio coefficient **given** the review-supplied continuum Green-function shift. That shift and the Madelung constant are not independently established here. Fixed grid spacing in the unchanged static supplement leaves spectral truncation relative to the continuum reference, so its largest-L scaled ratios do not constitute a pure continuum `1/L` extrapolation. The fixed-L grid-control value `0.00018275258079290395` is only contextual scale information, not a measured static cutoff floor. No newly reported refined-grid number or optional second-order Gaussian/hard-sphere claim is incorporated.

The handed-off Part 2 audit source and stdout were inspected at the user-supplied local paths, but their additional numerical results are not required inputs to this bundle. No external audit script needs to be present for reproduction. Formal two-leg review of the revised supplement remains pending. The Mathematica endpoint-limit notices and their interpretation are preserved in `verification.json` and `REPRODUCIBILITY.md`.

## Analytic sensitivity and feasibility additions

| Claim | Type | Reproducible evidence | Qualification |
|---|---|---|---|
| Speed mismatch coefficients from the derived sector inertia | D | Current 101-check SymPy/Mathematica output: speed_linear_sensitivity and four related checks | Rest-energy coefficients held fixed. The two-thirds internal weighting describes a common fractional speed change; material correlations are not derived. |
| Isotropic membrane mass and stress | A, D | Explicit Nambu–Goto area hypothesis; membrane_geometric_integrand, membrane_mass, membrane_shape, membrane_contracted | Kernel derived using the cofactor area map and transformed normal velocity. Not present in any frozen trajectory. |
| Membrane preserves equal-speed closure while breaking radius universality | D | membrane_radial_support, membrane_radial_hessian, membrane_virial_stress, membrane_total_mass, membrane_laue_closure; area_universality_* | All four speeds equal; nonnegative area tension. Fixed-support radius shifts explicitly checked. Small eta at fixed Q, not a uniform expansion for unlimited mass ratios. |
| Historical 0.274% symmetric spread | N, earlier ansatz | evidence/software/stage1_solver/tools/virial_sink_0pn.py and embedded results in evidence/research/pde_ledger_v3/_measurements/gliding_virial_0pn.json | Earlier energy/mass ansatz corroborates isolated scaling arithmetic. It is not independent verification of the new membrane action. |
| Periodic memory barrier | D, resource estimate | periodic_allocation_scaling in both current CAS outputs; frozen z05_d40_box384.json; baseline 28 GiB cap retained in reproduce.py | 511 cubed = 133432831; 2561 cubed = 16796884481. Mode ratio 125.88269584867011; cap-scaled allocation 3.4421049646120732 TiB. No proposed grid execution or measured peak-memory claim. |
| Proposed open-domain algorithms | U, literature | Vico2016 and EngquistMajda1977; LITERATURE.md | Candidate initialization and wave-boundary methods, not a validated constrained-mouth solver or physical return law. |

These additions are post-baseline analytic work explicitly requested by the user. All 105 scientific snapshot files, the static periodic-sum instrument and the four figure data/renderings remain unchanged. The two engines each executed the extended 81-check source once under the 2 GiB/zero-swap guard. Both emitted 81 zero residuals with matching check-name inventories. Formal independent review remains pending.


## Compactness, emergent inertia and static-factor revision

| Claim | Type | Evidence | Qualification |
|---|---|---|---|
| General-speed compactness equals 2 E_f/(M c^2) and the inverse speed-weighted denominator | D | Five added checks in both current 101-check sources; compactness_general_speeds and compactness_energy_identity derive G from (D/M)^2/(4 pi rho), using the derived sector inertia | Common constitutive parameters; spherical isolated equilibrium. Binding ratio 2 zeta and quoted Kepler damping remain equal-speed statements. |
| Slow carrier or confined speed lowers compactness | D | compactness_slow_carrier and compactness_slow_internal | Other speeds finite; at fixed order-one zeta this abandons equal-reference-speed energy–inertia closure. Slow carrier means slow force propagation relative to c. |
| Large rim lowers compactness while changing binding and monopole hierarchy | D | Existing leading pair expansion plus general isolated identity | Damping coefficient grows as zeta^2 only within R_i/d << 1. At fixed speed, increasing zeta eventually violates this domain. Composite-body inheritance not derived. No astronomical bound. |
| Proton/femtometre scale illustrations | D, conditional illustration | calculations/static_collapse.py and its source-pinned JSON; CODATA2022 verified primary constants | Identifies model G,c,M with physical G, vacuum c and proton mass for illustration only. Schwarzschild-length comparison is not a horizon result; sub-Planck continuum validity unestablished. |
| Carrier inertia fraction 2/9 at rim ratio 1/2 | D | carrier_inertia_fraction_rim_half in both CAS scripts | Isolated equal-speed reference share, not a claim that every periodic current-intake mass has exactly this fraction. |
| Equivalent carrier-mass sensitivity 0.33978510378400717% | D, N interpretation | Frozen pre-crossing maximum 0.0007550780084089048 divided by 2/9, multiplied by 100 in static_collapse.py | Linear mass-error scale only. Force, history and box errors not isolated, so not an independently measured inertia uncertainty. |
| Static-factor collapse | N, algebraic diagnostic | static_collapse.py reads six frozen preparation/state records and computes the raw ratios divided by each initial static-factor ratio; results and hashes in static_collapse.json | Range/mean spreads 0.15106374980623277% and 0.027329226269211634%. No correction to raw trajectories or assertion of open-domain convergence. |
| Pre-crossing geometric lag explains most residual offset | D, N interpretation | Ratio of squared current/frozen distance ratios across BOTH d0 preparations; no fitted factor | At L=384, factors 0.9946728773234031 and 0.979217085837469 leave residuals +0.19026105282129446% and +0.2474582445745277%. Does not exactly remove the offset or isolate all effects. |
| Canonical pseudomomentum versus physical bulk transport | D, U | Translation charge of the specified action; McIntyre1981; obligation table row 2 | Field contribution exchanges with material; total Noether charge is conserved. Physical transport into a receiving bulk remains unmodeled. |

The new reduction and two algebra checks each ran once under the 2 GiB/zero-swap/no-deadline guard. Existing evidence, static_box_bias.py and figures were unchanged. Earlier 81-check receipts remain historical records pinned to 8771b331, with the earlier 86-check receipts pinned to f41aa494 and current 101-check receipts matching source hashes. Formal two-leg review remains pending.

### Additional full-precision display mappings

These numbers are deterministic reductions or conditional illustrations, **not new physics measurements**. Selectors and qualifications are in NUMBER_PROVENANCE.json.

- `3.912562276111599` → `3.9126`; rows/0/collapsed_ratio/0.
- `3.7959800488005393` → `3.7960`; rows/0/collapsed_ratio/1.
- `1.8454761161402475` → `1.8455`; rows/0/static_factor_ratio.
- `3.918478079021622` → `3.9185`; rows/1/collapsed_ratio/0.
- `3.7970175780589703` → `3.7970`; rows/1/collapsed_ratio/1.
- `1.1812609176083377` → `1.1813`; rows/1/static_factor_ratio.
- `3.9172505173190286` → `3.9173`; rows/2/collapsed_ratio/0.
- `3.7962299518212124` → `3.7962`; rows/2/collapsed_ratio/1.
- `1.0392153440093104` → `1.0392`; rows/2/static_factor_ratio.
- `0.15106374980623277` → `0.151`; spread_percent_range_over_mean/0.
- `0.027329226269211634` → `0.0273`; spread_percent_range_over_mean/1.
- `-0.3434647588073547` → `-0.343`; collapsed_offset_percent/0 (text says below).
- `-1.8359760751343712` → `-1.836`; collapsed_offset_percent/1 (text says below).
- `39.524737467019094` → `39.525`; rows/2/preparations/0/frozen_distances/0.
- `39.879410770888015` → `39.879`; rows/2/preparations/0/frozen_distances/1.
- `39.40414823790711` → `39.404`; rows/2/preparations/0/current_distance.
- `0.9946728773234031` → `0.9947`; rows/2/geometry_ratio_of_ratios/0.
- `0.979217085837469` → `0.9792`; rows/2/geometry_ratio_of_ratios/1.
- `3.9098116684752577` → `3.9098`; geometry_adjusted_references/0.
- `3.786859056874559` → `3.7869`; geometry_adjusted_references/1.
- `0.19026105282129446` → `0.190`; remaining_offset_percent/0.
- `0.2474582445745277` → `0.247`; remaining_offset_percent/1.
- `0.9998832967959174` → `0.99988`; rows/2/preparations/0/intake_end_over_start/1.
- `0.33978510378400717` → `0.34`; carrier_equivalent_mass_error_percent.
- `1.8631737737619948e-54` → `1.86e-54`; si_illustration/rim_half_radius_m.
- `1.1527721464787596e-19` → `1.15e-19`; si_illustration/radius_over_planck_length.
- `1.242115849174663e-39` → `1.24e-39`; si_illustration/femtometre_compactness.
- `8.050778843732335e+38` → `8.05e38`; si_illustration/femtometre_zeta.
- `13333.333333333332` → `1.33e4`; si_illustration/equal_radius_d_over_R_at_v_over_c_001.


## Original Option B: direct post-baseline probe and cluster extensions (historical; current qualifications below)

| Claim | Type | Evidence | Scope and unresolved issue |
|---|---|---|---|
| Compactness equals E0/[(1+zeta)Mc^2] | D | compactness_rest_energy in both 101-check CAS outputs | Isolated common-material family; slow-sector weak compactness sacrifices reference-speed energy/inertia closure. |
| N-mouth radial stationarity and weak-source ratio | D | cluster_stationarity, cluster_local_intake, cluster_weak_binding | Stationarity exact within the monopole kernel; source/binding relation leading order in shielding, arbitrary finite N and positive isolated radii. |
| Large-rim assembly loses mass proportionality | A, D, N | static_collapse.json cluster_illustration; manuscript Sec. 5.2 | Positive intake, fixed drop, compact-region capacity bound; Gaussian/discrete approximation and particle assembly explicitly conditional. New deterministic 200-mouth static preparation is not frozen baseline data. |
| eta_N=2*zeta-1 (zero-energy or energy-tracking support only) | A, D, literature | conditional_nordtvedt; Hofmann2018 and Williams2004 | Requires unproved bound-cluster inertia closure and weak-field orbital applicability; not a direct empirical bound on this model. |
| Background gradient and static acceleration division | D, N | periodic_background_gauss, periodic_gradient_factor; static_collapse.json | Twelve residuals retain current/frozen geometry and initial self-mass shifts. Algebraic diagnostic, not a new open-domain evolution. |
| Outgoing reactive mass and damping | D | impedance_imaginary_axis_integral, impedance_dawson_real, impedance_damping_residue | Analytic continuation of Gaussian integral, linear outgoing response. |
| Direct driven inertia/impedance | N | single_mouth_probe.py; ten single_mouth_runs/*.json; single_mouth_summary.py and single_mouth_probe.json | New, authorized, post-baseline fixed-width evolutions. No assigned carrier mass; external law imposed. Exact axial compression, small amplitude, pre-image windows, finite box and time step. |
| Raw plateau has box-dependent drift | N, U | primary-0, box-0, grid-0 and their summary | Primary mean ratio 0.9927694529317844; maximum fractional open-mass discrepancies 0.012851150504968767 (L=128) and 0.0303587483092016 (L=96). No resolved infinite-domain zero-frequency accuracy claim. |
| Frequency response improves with step refinement | N | primary-0.7, dt-0.7 and summary | Reactive/damping fractional errors 0.002472690549225609 / 0.0002672963258392169 become 0.0006312335304292649 / 6.631268209522645e-05. Step control at one frequency only. |

The current ten-evolution inventory is separate from all fourteen frozen two-body cases. Both CAS sources, the static reduction, each PDE case, the signal summary and the five-figure rendering have guarded command/source/output records in calculations/verification.json. Formal two-leg review remains pending. No existing evidence or static_box_bias.py byte changed.


## Uniform-return explanation of the saved plateau drift

| Claim | Type | Evidence | Qualification |
|---|---|---|---|
| Local quadratic potential q r^2/(6L^3) | D | probe_background_potential_coefficient and probe_background_poisson in both 101-check engines | Isotropic local term of the initialized periodic field about X(0)=0; not the full evolving Green field. |
| Fbg=D^2 X/(3 rho L^3), and raw fractional shift -4 pi R cs^2 X/(L^3 a) | D | probe_background_force, probe_background_mass_shift | Leading small-amplitude replacement of D(t)D(0) by D(t)^2; acceleration must be nonzero in the diagnostic window. |
| Harmonic apparent-mass shift is positive | D | probe_background_harmonic_shift | a=-omega^2 X gives +4 pi R cs^2/(omega^2 L^3), correcting the sign in the supplied review prompt. |
| Background accounts for dominant plateau drift | N, diagnostic | single_mouth_summary.py, results/*/background_accounted in single_mouth_probe.json | Saved window remains 40..75, no fitted coefficient. Maximum fractional residuals: 9.232897136424167e-05 (primary), 0.00021658451443262727 (box), 0.00012370264415950682 (grid). |

The raw maximum fractional discrepancies remain 0.012851150504968767 and 0.0303587483092016 for L=128 and L=96. Background-accounted mean ratios are 0.9999331193080478, 0.9998422402806303, and 0.9999017469633138. The complete time-dependent diagnostic values are emitted and saved. No existing evolution is changed; higher image/history effects and numerical errors remain, and the residual is not a certified infinite-domain error bound. Current verification records replace the prior 96-check execution records while retaining their exact sources and outputs as historical provenance.

## Pre-deposit tensor and four-frequency refinement

- **Derived, conditional:** Equal-speed O(1/d) self shift is 2 U_g delta_ab/c^2; carrier cross momentum is -U_g delta_ab/c^2 + sum U_ij n_a n_b/c^2. The retained total is U_g delta_ab/c^2 + sum U_ij n_a n_b/c^2. The anisotropic part equals the carrier cross stress divided by c^2. Both CAS engines passed all 111 checks. Balancing-sector boost law and energy accounting remain additional hypotheses; no full composite or relativistic completion is claimed.
- **Measured:** Three additional half-step trajectories complete all four frequencies. All ten prior raw files and prior observable fields remain unchanged. Full signed errors, ratios and Richardson values are under `refinement` in calculations/single_mouth_probe.json, pinned in NUMBER_PROVENANCE.json and literal guarded stdout. The omega=.3 damping ratio is 1.131597869817794, retaining residual 0.00021265051829370366 after two-level extrapolation. Fourfold convergence across all four frequencies is not established.
- **Conditional observational mapping:** U_g is negative. Direct eta fit and arithmetic conversion of the Earth–Moon differential ratio are distinct. Their one-sigma zeta uncertainties are about 5.5–5.6e-5; central offsets give a common approximately 9e-5 envelope. Composition-dependent acceleration and orbital applicability remain assumptions.
- **Presentation:** Raw periodic trends moved to Appendix C; no raw measurements removed. The abstract count is in calculations/editorial_counts.json. The static background remains in all evolved periodic trajectories. Formal two-leg review remains pending.

## Preceding intake revision: assumptions, derivations and saved-data tests

This section supersedes the earlier generic Nordtvedt pin and any extension of the quasistatic zero-rim monopole cancellation to moving sources. The original measurements and ODEs are unchanged. Both author CAS engines pass 135 identical ordered checks; formal two-leg review is pending.

| Claim | Type | Evidence | Qualification |
|---|---|---|---|
| kappa_fixed=-2/3; kappa_relaxed=kappa_contracted=-1 | D | Exact-kernel and live-radius `intake_*` checks in both CAS scripts and literal outputs | Equal speeds; distinct width/shape preparations. Contracted radius is exactly speed independent; uncontracted radius result is through beta^2. |
| Retained orbital coefficient is (2*zeta-kappa)^2 | D, A | `intake_eccentric_monopole_derivative`, square and limiting checks | Relaxed static binding, common q/M, K=Eorb-Ug; retained total-intake channel only, not complete PN radiation. |
| Fully held mutual widths have static coefficient 2(1+zeta) | D | `intake_held_binding_source_weight` | Prevents silently combining held-PDE kappa with relaxed static support. The mixed-assignment root retained in that revision is superseded below; the consistent relaxed/contracted root is zero. |
| General composite ratio has (2*zeta-1)Ug+(kappa-1)Ebal | A, D | `intake_general_bound_mass_ratio` and support limiting cases | Assumes inertial-energy completion and source weight kappa for Ebal. Other balancing matter requires its own coupling. LLR values are illustrative offsets from support-dependent roots, not a universal zeta=1/2 bound. |
| Internal kinetic-energy sensitivity | A, D | `intake_internal_energy_composition` | At fixed binding contribution; compensating stress source is absent. Connects to the universality obligation, not arbitrary-composition WEP. |
| Plateau intake agrees with -beta^2/3 | N, diagnostic | `single_mouth_summary.py`, results/0,5,7/speed_intake | Free-intercept OLS on saved 40..75 windows; through-origin alternatives are retained. No velocity scan or new evolution. |
| Harmonic background explains much of the Richardson reactive residual | D, N, diagnostic | `probe_background_relative_reactive_mass`; refinement/*/reactive_mass in summary | Local uniform-return term normalized by Re Mf, not Mf(0). Raw errors and damping unchanged. No open-domain or certified error bound. |

Full-precision plateau slopes: -0.3327468159697021 (primary), -0.33297414376341505 (box), -0.3327467480805794 (grid). The matching inferred kappas are -0.6654936319394043, -0.6659482875268301 and -0.6654934961611588. Maximum fractional slope discrepancy is 0.0017597557582617052. Intercepts, through-origin slopes and all selected samples are in the summary and PROBE_METHOD.md.

At omega=.3,.5,.7,1 the harmonic background terms, relative to reactive mass, are 7.05446187944474e-05, 2.8230534076801477e-05, 1.7018575472378635e-05 and 1.2412863170438357e-05. The accounted Richardson residuals are -1.9882609979167942e-05, 1.115738945585167e-06, 3.9594869143820107e-07 and -2.0925430318849527e-06. Damping residuals remain 0.00021265051829370366, -1.1776222730297548e-07, -6.818658194370405e-07 and -1.3313385046250423e-07. All are fractional, not percentages. NUMBER_PROVENANCE.json maps displayed rounding to these saved values.

The 105 baseline files, thirteen raw trajectories, probe driver and historical static-box script are byte-preserved. Current changes involve no PDE/ODE evolution. SI examples are uncalibrated illustrations; 200-mouth shielding is a static capacity-matrix calculation without multi-mouth PDE verification.

## Current final derivation and pulsar claims

- **D, conditional:** 201 identical ordered CAS checks in both engines. All numbered math environments have explicit traces in `calculations/DERIVATION_MAP.json`; the readable map lists domain and theorem premises. Kernels, phase gauge, canonical conservation densities, Fourier conventions and the complete orbital averaging chain are derived in the auxiliary scripts. This is same-author verification, not formal review.
- **D, preparation correction:** Consistent relaxed/contracted kinetic support has eta_N=2*zeta and root zero. Fully held mutual widths have eta_N=2*zeta+11/6>0 at nonnegative zeta. The mixed zeta=1/12 assignment is removed. Zero-energy or energy-tracking support retains its conditional near-1/2 mapping.
- **A, D:** The pulsar illustration assumes a GR tensor quadrupole completion, unchanged Kepler dynamics, and the retained scalar total-intake channel. The rational ratio follows by explicit time weighting and anomaly transformation; GR quadrupole flux is a stated external law, its orbital average is computed. Strong-field source suppression and other scalar multipole/interference terms are unresolved.

Full-precision deterministic ratios and budget arithmetic, also emitted by the guarded reduction:

- PSR B1913+16, e=0.61713:
  - A^2=1: power ratio 0.014716388471442469, percent 1.471638847144247; exact 834222020593523540805/56686599583338864538552.
  - A^2=4: power ratio 0.058865553885769875, percent 5.886555388576988; exact 834222020593523540805/14171649895834716134638.
- PSR J0737-3039A/B, e=0.08778:
  - A^2=1: power ratio 0.0005893131508392208, percent 0.05893131508392208; exact 965021427679745205/1637535877666213638712.
  - A^2=4: power ratio 0.0023572526033568833, percent 0.23572526033568833; exact 965021427679745205/409383969416553409678.

The formal fixed-GR additive discrepancy for the minimum B1913 case is 10.260242794651543 quoted sigma. The minimum J0737 power is 4.533178083378622 times the quoted 95-percent precision. These are different comparisons, not equivalent statistical significances. Positive-excess budgets give Q-dot suppression factors 3.132239717459108 / 6.264479434918216 for B1913 and 2.1291261313925536 / 4.258252262785107 for J0737 (A^2=1 / 4). Thus the manuscript says roughly 2–6, with explicit budget qualifications, rather than 3–10. All frozen and trajectory data are untouched.
