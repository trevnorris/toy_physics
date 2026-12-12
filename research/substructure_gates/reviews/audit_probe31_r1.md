# Verdict — NEEDS REVISION

**Scope.** I audited the three supplied Probe 31 artifacts, the committed Probe 29/30 benchmark records, and the KT-3 scope in `STATUS.md`, covering the symbolic derivations, C kernel, saved statistics, physical interpretation, and both public validators.

## Executive summary

**The saved measurements support a finite-volume Coulomb-like slab response and strong suppression of monopoles in its core. They do not establish an exactly massless infrared photon, a unique photon mode, or a delamination transition at \(\sigma=2.50\).** Three hot chains show a winding diagnostic near one, with observable differences from cold starts. The annealed chain is among them. The validators also accept internally impossible measurements and can award a physics gate for an undefined Creutz ratio.

| Independent check | Result |
|---|---|
| Symbolic identities | All **4** checked analytically. The validators also executed the four supplied SymPy checks under both Python modes. The full 2D result requires an argument absent from the script, and the 4D dipole and KK results require Gaussian assumptions. |
| C kernel | C11 syntax and warning checks passed. **2,585,856** active neighbor parity checks, **576** signed staple checks, **126** cube-boundary checks, and **1,728** rectangular-loop checks passed. |
| Deterministic C chain replay | **0 completed.** The sandbox denies the user systemd bus required by `scripts/s11c_guarded_run.py`. The repository instructions prohibit an unguarded numerical launch. Exact seeded-chain reproduction remains unverified. |
| Saved measurements | **937/937** independent arithmetic, geometry, quantization, and bound checks passed across **37 chains**. I examined **20** hot/cold comparisons at identical physical preparations, including cross-module repeats. |
| Statistics and RG | Both jackknife estimators passed independent delete-block checks. Both WLS fits reproduced all **16** saved fit fields to maximum absolute difference \(5.69\times10^{-14}\). **6/6** independent threshold-RG evaluations agreed within \(8.0\times10^{-13}\). |
| Validators | Per interpreter, `evaluate_record_valid` accepted **37/450** mutations and `validate_results` accepted **35/403** applicable mutations. Two record-only accepts were legitimate elapsed-time edits. Both APIs accepted **35 altered scientific records** under a fixed-seed record-integrity criterion. **0 unhandled exceptions** in either interpreter. |

**Provenance matters here.** The three expressly named Probe 31 artifacts are present on disk but untracked at `12017a4e272766c6550aa351c21af5e5cdfc5fa6`. The script and embedded C hashes match the JSON, and the formatter reproduces all **1,816 stdout bytes**. The two context filenames in the request do not exist at that commit. I used the committed Probe 29 and 30 result files identified by `STATUS.md`, from commits `06fb71b6a` and `7389f875c`. No repository files were modified. [Probe 31 script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:132) · [Probe 31 record](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:1) · [Committed KT-3 scope](/var/projects/toy_physics/STATUS.md:14)

## Detailed findings

### HIGH — Hot/cold agreement fails for observables sensitive to flux

The winding measurement sums principal plaquette angles on a layer, divides by \(2\pi L_4^2\), and takes the largest absolute value over slab layers and orientations. This is an average over parallel two-tori. Monopoles allow those tori to carry different integer fluxes, so the diagnostic can be fractional. Its saved time average cannot give a tunnelling count. Three comparisons nevertheless show substantial, observable start dependence.

| Identical preparation, cold/hot seeds | Mean maximum winding, cold → hot | Observable change |
|---|---:|---|
| Sharp \(N=6,\ \beta=1.02,\ L_4=6\), 3401/3402 | 0.058889 → 1.006528 | Contact term shifts **8.91** pooled SEs, \(\chi_{\rm out,1}\) shifts **2.93**, and center Creutz(3,3) rises **0.00804 → 0.05773**. |
| Graded \(dw=1.5,\ L_4=6\), 6201/4103 | 0.147917 → 1.007639 | Contact term shifts **5.41** pooled SEs and center Creutz(3,3) rises **0.01086 → 0.05885**. The two \(\chi_{\rm out,1}\) estimates agree within **0.01** pooled SE. |
| \(\sigma=2.50\), 5105/5106 | \(1.73\times10^{-16}\) → **1.0** | Odd out-of-plane response shifts **6.44** pooled SEs despite annealing. The effective KK mass is reported as **0** cold and **0.18931** hot. |

The other designated pairs give nominal hot/cold \(\chi_{\rm out,1}\) differences of 0.51 and 0.65 pooled SEs for the two 4D calibrations, 0.10 at embedded \(\beta=0.70\), 0.02 at \(0.85\), 1.53 for \(N=2\), 1.39 for \(N=7\), 0.17 for \(N=9\), and 0.98 and 1.01 for sharp \(N=6\) FSS at \(L_4=6,8\). The \(N=7\) odd in-plane response differs by **3.61** pooled SEs. The scorecard checks just three selected comparisons. The largest volumes are cold-only, with thermalization reduced to 80 sweeps. The record supports a start-dependent bias in some observables. Its summaries cannot determine the equilibrium sector weights or correct that bias.

**Fix.** Save signed flux and observable block histories, use independent replica streams, and check sector changes, block-size stability, and hot/cold agreement for the observables entering each conclusion. Report sector-conditioned Wilson loops where the chains disagree. [Flux estimator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:474) · [Equilibration gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1158) · [Sharp pair](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:1331) · [Graded hot chain](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:2636) · [Delamination pair](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:3472)

### HIGH — The mass fit measures a conditional lattice-scale response

The WLS normal equations, weights \(\sigma_{1/\chi}=\sigma_\chi/\chi^2\), and covariance contribution \(-2b\,\mathrm{Cov}(a,b)/a^3\) in \(\mathrm{Var}(b/a)\) are correct. The omitted goodness-of-fit statistics are:

| Wall | \(M_d^2a^2\), fit ± nominal SE | \(\chi^2/\mathrm{dof}\) | Reported upper \(M_da\) |
|---|---:|---:|---:|
| Sharp | \(-0.0060011\pm0.0035849\) | \(0.078857/1\) | 0.0838231 |
| Graded \(dw=1.5\) | \(-0.0070687\pm0.0067599\) | \(0.786644/1\) | 0.1151064 |

The smallest measured \(\hat p a\) is **0.618034**. The fit identifies volume dependence with momentum dependence and uses only cold chains. In \(1/\chi=a+b/\hat p^2\), \(1/a\) is the stiffness amplitude. For positive \(b/a\), the fitted \(\chi\) tends to **zero** as \(L\to\infty\). The label `chi_inf` consequently has a literal infinite-volume interpretation only on the massless branch. The measurement also sums over **all 16 layers**, including the confining bulk, so finite-momentum bulk polarization can enter the fit.

A direct sensitivity check illustrates the scale of the assumption. Adding one analytic \(c\hat p^2\) correction gives \(M_d^2a^2=-0.00961\pm0.01314\) sharp and \(+0.01376\pm0.02630\) graded, with zero residual degrees of freedom. The sign changes for the graded wall. The reported clipped \(1.96\,\mathrm{SE}\) rule is a nominal Gaussian construction conditional on the supplied errors and fit form. One residual degree of freedom does not automatically require a Student-\(t_1\) multiplier when variances are externally known. Here those variances are estimated from ten blocks, and coverage including sector and lattice effects was never established.

At the script’s assigned grain scale, the sharp upper value corresponds to **\(1.57\times10^{27}\) eV**. A local monopole-density ratio supplies no tunnelling action or infrared mass limit. Likewise, a positive response in one trial odd profile supports transverse coherence but cannot count the number of photon poles. The docstring’s “exact 0.50” is also stronger than the measurements. The sharp cold dipoles are \(0.53751\pm0.01106,\ 0.49020\pm0.02750,\ 0.51497\pm0.03253\).

**Fix.** Report the fitted stiffness amplitude, \(\chi^2\), and conditional lattice-unit sensitivity. Use several momenta at fixed volume, a bulk/background control, additional sizes, and a layer-resolved correlator for pole counting. Keep the infrared photon mass open. [Physical claim](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:26) · [Fit and error propagation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1095) · [Cold-chain selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1235) · [Saved fits](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:5084)

### HIGH — Measurement sweeps reuse random streams across chains

Each measurement sweep reinitializes xoshiro with `seed + 10000 + im`. Across **7,240** measurement sweeps there are only **1,771 distinct initialization seeds**. Adjacent 200-measurement chains share **199 of 200** sweep seeds. Different configurations and rejection histories can consume different parts of a stream, so this observation alone does not establish the magnitude or sign of bias. It does invalidate an assumption of independent random streams behind pooled hot/cold SEs, diagonal WLS weights, and stretch uncertainties.

**Fix.** Keep persistent RNG state per chain, using disjoint documented streams or xoshiro jump-separated starting states. Recompute replica and fit uncertainties from independently seeded chains. The pooled-SE comparisons above are nominal diagnostics. [RNG initialization](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:321) · [Measurement reseeding](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:799)

### HIGH — Both validators accept impossible records and false physics gates

I ran the public entry points in both requested interpreters. The corpus included missing and extra keys, malformed matrices and profiles, Boolean/integer/float/string/null substitutions, NaN, both infinities, `10**400`, sign changes, one-part-per-million changes, chain swaps, WLS and RG corruption, and scorecard flips.

| Interpreter | Entry point | Mutation attempts | Accepted | Unhandled exceptions |
|---|---|---:|---:|---:|
| `python3` | `evaluate_record_valid` | 450 | 37 | 0 |
| `python3 -IB` | `evaluate_record_valid` | 450 | 37 | 0 |
| `python3` | `validate_results` | 403 | 35 | 0 |
| `python3 -IB` | `validate_results` | 403 | 35 | 0 |

For the **fixed saved-record** criterion, the false-accept counts are **35 per entry point per interpreter**. The two additional envelope accepts were valid changes to elapsed time. Some of the 35 change unconstrained raw measurements, which requires replay or a trusted output digest to detect. **25 accepted test cases** were deliberately constructed around physical identities, bounds, or invalid physics gates. These counts are mutation attempts, not distinct software defects.

Three counterexamples directly affect interpretation:

- A 4D record accepts nonzero transverse plaquette, monopole, and odd-mode fields, inconsistent duplicate Wilson slices, and a changed contact term despite \(C=\beta P\). A profiled 5D record accepts a change violating \(C=\sum_w\beta_wP_w\). The validator also accepted a sampler mean cosine of **1.1**, transverse monopole density **3**, and winding **\(10^{40}\)**.
- Replacing the sharp \(L_4=8\) center \(W(3,3)\) with **−0.005** and its Creutz ratio with the producer’s undefined sentinel **−1** still passes the massless gate, because `-1 < creutz2_mid`.
- Setting the delamination cold \(\chi_{\rm odd,in}\) to **−100** and updating its dependent ratio still passes. The gate uses a one-sided `< 2.5 SE` test for an observable claimed to be consistent with zero.

**Fix.** Enforce pure-4D zeros and identical slices, bounds and count quantization, profile-weighted contact terms, and \(\chi_{\rm even}\le C\). Give undefined ratios an explicit validity field. Require valid Wilson inputs and a two-sided test or a stated physical upper limit for delamination. Use a trusted digest or replay for raw-field integrity. The existing schema, preparation metadata, algebraic fit/RG checks, strict scorecard Booleans, and finite-real rejection are worth retaining. [Chain validator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1343) · [Creutz gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1168) · [Delamination gate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1198) · [Public validators](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1667)

### MEDIUM — The four symbolic results have distinct assumptions

| Identity | Independent result and required correction |
|---|---|
| 2D periodic torus | Fourier-expand each Wilson plaquette weight. Link integration forces a common integer \(n\), giving \(Z(\phi)=\sum_n I_n(\beta)^A e^{inA\phi}\). Thus \(-A^{-1}\partial_\phi^2\log Z(0)=A\sum_n n^2I_n^A/\sum_n I_n^A\), with the stated leading exponential at fixed finite positive \(\beta\). The script differentiates **only** the \(n=0,\pm1\) truncation. At \(A=4,\beta=2\) the full value is **1.454740** and the truncation gives **1.286522**. Add the character-expansion derivation or rename the check. |
| 4D Ward response and dipole | The stated Gaussian field-strength propagator gives the displayed projector and the massless equal-momentum ratio \(1/2\). The exact compact-model even in-plane Ward zero follows separately by absorbing the nonzero-momentum source into a periodic link shift uniform in \(w\). It is an **ensemble** identity. Ward symmetry alone does not fix the transverse form factor at two different momentum magnitudes. For \(m>0\), the script’s own formula gives nonzero \(\chi(p_0,0)\). Separate the exact Ward argument from the Gaussian dipole benchmark. |
| Two-layer response | Diagonalizing into uniform and antisymmetric layer fields gives \(\chi_{\rm even}=0\) and \(\chi_{\rm odd}=2\beta_\parallel m^2/(\hat p^2+m^2)\), \(m^2=2\beta_\perp/\beta_\parallel\). Delamination sends the odd response to zero at **fixed nonzero momentum**. The result is exact for the stated quadratic model. Preserve that qualification when applying it to the compact slab. |
| Six-layer Neumann spectrum | The open path Laplacian has eigenvalues \(4\sin^2(k\pi/12)\), including zero, and \(m_1=2\sin(\pi/12)=0.51763809\ldots\) for unit stiffness ratio. The displayed \(\psi_1\) sums to zero and has squared norm **6**, hence unit norm under the layer-average inner product. The code checks the first eigenvector, its norm, and its zero-mode overlap. The periodic 16-layer interacting system uses this vector as a trial projection. Label its extracted mass accordingly. |

[2D and 4D checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:910) · [Two-layer and Neumann checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:933)

### MEDIUM — Wall matching, stretch, and delamination need narrower claims

| Profile | \(\sum(\beta_\parallel-0.40)\) | \(\sum(\beta_\perp-0.40)\) | Edge monopole density | Midplane monopole density |
|---|---:|---:|---:|---:|
| Sharp | 3.720000 | 3.100000 | 0.004633 | 0.001358 |
| \(dw=0.8\) | 3.719999 | 3.719997 | 0.014524 | 0.001395 |
| \(dw=1.5\) | 3.718901 | 3.718648 | 0.033839 | 0.001858 |
| \(dw=2.0\) | 3.712027 | 3.711019 | 0.046154 | 0.002610 |

The parallel sum differs by up to **0.2143%**. The transverse excess differs by approximately **20%** because the sharp slab strengthens five internal bonds and the graded construction distributes approximately six bonds’ excess. The edge-density increase and stiffness softening are measured. A density profile alone cannot distinguish penetration from local monopole production. Normalize both coupling budgets independently for a wall-shape comparison. [Profile definitions](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:729) · [Saved wall measurements](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:2310)

The UV quantity **1.1230992413** is a log secant over \(\Delta\sigma=0.25\). The IR quantity **−0.5701875081** divides by \(\log 1.25\) and also lowers the UV matching scale by 1.25. Probe 30’s \(N=6\) self-IR value **−0.5237071138** is a local mean-field derivative. The sign agrees. A local MC derivative or an attribution of the entire effect to plaquette counting would require smaller stretch increments and component controls. [Secant definitions](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1070) · [Probe 30 benchmark](/var/projects/toy_physics/research/substructure_gates/results/probe30_3d_stage3_bimetallic_bending_and_charge_wep_results.json:123)

At \(\sigma=2.50\), the cold transverse monopole density rises **200.85-fold** and the transverse plaquette falls to **0.16935**. Both starts support substantial loss of interlayer coherence. The cold odd response is **−0.4724 ± 0.4102** and the annealed hot response is **+0.6853 ± 0.5181**. The mass extractor converts a negative or otherwise inadmissible ratio to exactly zero. Report an unresolved gap with uncertainty, and describe this as a finite-volume decoupling diagnostic. Locating a transition earlier than the mean-field **2.896645** requires a size-dependent transition observable. [Mass extraction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:830) · [Saved stretch scan](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:3345)

### MEDIUM — Best–Fisher has a reproducible small-\(\kappa\) numerical failure

The ordinary-concentration Best–Fisher proposal and acceptance inequalities are correct. At binary64 \(\kappa=10^{-8}\), however, the uniform fallback is bypassed, `tau` rounds to **2.0**, and `rho` evaluates to **0.0**. This produces an infinite `r_bf`, a NaN candidate, and a rejection loop that cannot accept. The same cancellation occurs at \(1.1\times10^{-8}\). Below the threshold, returning uniform angles is an approximation for positive \(\kappa\). The archived calibration concentrations of 0.5, 2, and 10 do not exercise this branch.

**Fix.** Use the algebraically equivalent stable expression \(\rho=2\kappa/(\tau+\sqrt{2\tau})\), or an exact small-\(\kappa\) rejection branch. Add boundary tests. The SplitMix64 and xoshiro256** integer transitions match their stated algorithms. The midpoint-to-double conversion can round its largest value to **1.0**, and `wrap_pi` returns \([-\pi,\pi)\). Document the actual endpoint conventions. [PRNG and sampler](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:184)

### LOW — Uncertainty and control reporting

The equal-block jackknife mean and paired ratio SE formulas are correct when blocks are sufficiently independent and denominators are resolved. All saved lengths divide by ten, yielding **14–24 measurements per block**. No block histories establish an autocorrelation plateau. A near-zero leave-one-out denominator can produce a reported **zero SE**; Wilson and Creutz ratios have no saved SEs. The 4D confined control’s finite-momentum \(\chi_{\rm out,1}\) lies **3.06** and **3.82** nominal SEs above zero, despite passing the absolute smallness threshold. Its large monopole density and Creutz ratio still support the distinction from the Coulomb control.

**Fix.** Save block sums, propagate joint Wilson-loop errors, mark unresolved denominators explicitly, and distinguish an absolute control threshold from a test of consistency with zero. I found hardcoded preparations, comparison targets, and score thresholds, but no target value fed into the C update or substituted for a measured observable. The available artifacts do not establish when the thresholds were chosen. [Jackknife and Creutz helpers](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:684) · [Calibration gates](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:1464)

## What holds up

- **The lattice geometry and measurement normalizations withstand independent checks.** Both staples have the correct orientation and transverse base-layer coupling. Overrelaxation preserves the link’s conditional action. All active periodic directions are bipartite on the requested sizes, and the `Lw == 1` guard excludes the fifth direction. The six-plane \(6V_4\) normalization, factor \(1/2\) for two directions, complex Fourier modulus, and odd-mode contact weighting are consistent. The cube signs implement \(\Delta_aF_{bd}-\Delta_bF_{ad}+\Delta_dF_{ab}\); raw faces cancel by Bianchi, while principal-angle wrapping leaves integer charge. The Wilson paths close for every stored rectangle, and the Creutz formula is correct for resolved positive inputs. [Update kernel](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:313) · [Helicity measurement](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:417) · [Cube and loop measurements](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt3_5d_u1_mc_slab.py:498)
- **The main finite-lattice contrast survives.** Embedded \(N=6,\beta=0.70\) has high core monopole density and center Creutz(2,2) near one. At \(\beta=0.85\), both starts give \(4\pi\chi_{\rm out,1}\simeq40.7\). At \(\beta=1.02\), the sharp cold FSS values are **56.43, 56.57, 56.95** with strong bulk-to-core monopole suppression. The sharp odd-mode effective masses **0.521, 0.528, 0.532** are consistent across these preparations under the stated single-mode interpretation. [Phase scan](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:557) · [Saved FSS summary](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_stdout.txt:11)
- **The target brackets and external RG arithmetic survive.** The cold MC pairs **57.12–65.98** and **95.56–106.48** bracket Probe 29’s **60.767341781606866** and **103.98016949255847**. Independent piecewise integration recovers **137.035999084** from the QED target and reproduces the sharp \(N=6\), sharp \(N=7\), and graded \(N=6\) IR values **132.31653324**, **142.24297842**, and **123.20844871**. The bridge assumes that a measured pure-gauge stiffness can be matched to the continuum UV coupling and imports the charged thresholds. The EW number is an external benchmark. The lattice contains neither dynamical fermions nor gravity, and this audit supplies no new input for 0PN free fall. [Probe 29 targets](/var/projects/toy_physics/research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_results.json:24) · [Probe 31 RG bridge](/var/projects/toy_physics/research/substructure_gates/results/probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json:5104)