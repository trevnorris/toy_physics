NOT CLEAR

Critical 2 / High 2 / Medium 4 / Low 2

All supplied hashes match. The archived JSON validates as `(True, 3, 3)`, and its formatter reproduces both 3,185-byte stdout files exactly. The two critical findings concern the scientific interpretation of that valid run. The keyhole establishes a sampled finite-box result, and the WEP calculation leaves material contributions to the reported Earth–Ti–Pt acceleration unresolved.

### Round 1 dispositions

| R1 item | Round 2 disposition |
|---|---|
| C1 | **Partial.** All six rows use their own warped photon and Dirac spectra and the requested localized Planck weight. All six recorded upper-slit maxima are negative. The flat Arch1B control records `1.0`. The positive Dirac threshold belongs to the finite box, and a production contour node exposes a wrong-sign loop contribution from numerical cancellation. |
| C2 | **Partial.** The symmetric operator, nonlinear FD rebuild, Darboux identity, integration through \(w=20\), three-heavy-quark coefficient and nonlinear Eötvös denominator check. The leading IR photon overlap reduces to an exterior boundary term. The charged-grain threshold response and a composition-dependent nuclear charge are missing from the claimed all-channel prediction. |
| H1 | **Closed for the specified coefficient and reporting repairs.** Independent representation summation reproduces all nine matrix entries. The saved KK subtractions and implied NJL couplings check on all six rows. The v9/v12 scan measures \(g_3=10\) crossings. A separate O(1) matching-order issue remains. |
| H2 | **Open.** All seven original mutation families are rejected, including both requested large log-shift variants at fixed exterior coordinate. New rehashed records with contradictory scientific evidence return `(True, 3, 3)` and print `RUN_VALID: True`. |
| H3 | **Open.** All five named direct calls now preempt correctly. Other missing inputs still produce passes, and malformed evidence can still kill a survivor. |
| M1 | **Partial.** The squared denominator and the real-\(Y_\nu\) dispersion weight check. Both refinements ran on every survivor. The Arch1B width changes by a factor of `4.679640286324418` across the joint refinement, and the Numerov starter omits a Taylor term. |
| M2 | **Closed.** The leading errors in `sp2[-2]` and `sp2[-1]` are respectively \(+\tfrac{13}{180}h^4s^{(6)}\) and \(-\tfrac{137}{180}h^4s^{(6)}\). Both stencils reproduce every polynomial through degree five. |
| M3 | **Open.** The original invalid-string cache and giant-integer formatter cases are fixed. A positive finite cache scalar still causes an uncaught `ZeroDivisionError`. |
| M4 | **Partial.** The result key correctly says `f_loc_rs2_rads_38p6um_scale_proxy`, and `P41_ETA_MICROSCOPE_BENCHMARK` correctly labels the chosen `1.5e-15` comparison. The module overview still calls the RS2 result an exact experimental lower bound. |
| L1 | **Closed at the requested point.** At \(\nu=1.5,\ R=d=1\), the function gives `1.6854149003311687` against \(\tfrac32(20/9-\ln3)=\)`1.685414900331169`. A different small-order input fails under the production warning policy. |

### Critical findings

**C1. The finite-box keyhole repairs are genuine. Full physical-sheet stability remains open.** I traced `H_ph5_w` and `H_f5_w` to the eigenpairs and slab probabilities calculated after each row’s final BVP. Probe 26 supplies neither tower. The small-\(z\) Maxwell, Proca, Dirac and scalar coefficients give the stated \(C_{\rm eff}\) weighting, and the contour adds `i_slab_J * H_brane_warp`. The following are the archived analytic closure residuals and slit maxima. I separately calculated each threshold from the saved singular value. [Native spectra](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2614) · [Contour assembly](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2717)

| Architecture | Relative \(H(0)\) closure residual | \(4m_{D0}^2\), finite box | Recorded \(\max_{\rm upper}\operatorname{Im}H\) |
|---|---:|---:|---:|
| SplitRep v16 | `0.0` | `1.0325229323261868e-10` | `-8.448888375077923` |
| Arch2 | `0.0` | `1.0358951741262831e-10` | `-2.80987929369124` |
| Arch1B | `1.7582888061151883e-16` | `1.0322550753823281e-10` | `-6.157399452300599` |
| VL-SU(5) | `0.0` | `1.0325110426658679e-10` | `-5.304619520324271` |
| SplitRep v9 | `0.0` | `1.0615559570207316e-10` | `-80.14564789472279` |
| O(1) | `1.35650429868308e-16` | `9.696771754594255e-10` | `-3.547279176119709e-09` |

On O(1), \((M_5/\Lambda)^3I_{\rm tot}/4=\)`0.8184441624718639`. Rebuilding \(C_{\rm eff}\) from the **final** archived spectral coefficients gives `0.818444162468836` from the parts. The relative difference is `3.699594173798364e-12`. The smaller tabulated residual uses \(C_{\rm eff}\) from immediately before the final rematch. Both checks support the normalization. The flat control has \(H(0)=\)`0.004138971374377896`, \(H(1)=\)`-0.008559629847497825`, and sampled winding `1.0`. The endpoint signs independently establish a positive-real zero. [Final rematch](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2608) · [Flat control](/var/projects/toy_physics/research/substructure_gates/results/probe41_3d_stage3_hub_subm5_gut_rematch_and_wep_results.json:1654)

Two limitations affect the stronger claim.

- \(r_{\rm in}=10^{-12}\) lies below every threshold **used in the loop**. The solver terminates the Dirac operator at \(\pm20\). Continuing its asymptotically constant proper mass into the model’s infinite AdS exterior gives \(e^AM_{\rm eff}=O(1/z)\) in conformal coordinates. The squared Dirac potentials tend to zero, so the continuum extends to zero four-dimensional mass. A positive full-line pair threshold would require a further confinement condition. [Dirac boundary construction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1462) · [Warped domain-wall continuum analysis](https://arxiv.org/abs/0705.1391)
- At the actual upper-slit node \(z=-1.0580192588979818\times10^{-12}+2\times10^{-13}i\), the production kernel gives a **positive** unit-grain imaginary part of `6.545839681546823e-08` for the Arch1B/O(1) grain mass. Expanding the same integral gives \(H_D=E_2(x)/(192\pi^2)-zE_1(x)/(640\pi^2)+O(z^2)\), with imaginary part `-4.9657772567246136e-17`. Subtraction of nearly equal \(E_3\) values precedes division by \(z\). The recorded flat-control inner-circle deviation is `0.12080116427627054`. This test establishes an error in a constituent of the actual contour. The archive supplies neither pointwise totals nor an error bound that certifies the total O(1) sign between samples. [Dirac kernel](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1974) · [Winding diagnostic](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2133)

**C2. The corrected Darboux identity exposes an omitted boundary contribution, and the composition calculation is incomplete.** Writing \(R=U_\chi/\chi_w\) and \(W_S=e^A(R-\tfrac52A_w)\), substitution of \(\chi_{ww}=U_\chi-4A_w\chi_w\) and \(A_{ww}=-\kappa_5\chi_w^2\) gives exactly \(V_S=W_S^2-\partial_zW_S+2\kappa_5e^{2A}\chi_w^2\). There is a further check on the observable. Define \(J(w)=\int_0^w e^{-A/2}\chi_wu_0\,dw\) and \(c=\sqrt{\kappa_5I_{\rm tot}/3}\). The implemented IR amplitudes give \(\phi=cJ'\) and \(\delta\sigma=-2c\,\sigma_wJ\). Consequently the two Maxwell terms combine to
\[
\alpha_{\rm em}^{\rm IR}(L)=\frac{4c}{I_\gamma}[WJ]_0^L .
\]
In the stated exterior \(W=O(e^{-\beta w})\) and \(J=O(e^{2kw})\). All six rows have \(\beta>2k\), so the full-line boundary contribution vanishes. The photon normalization includes an exterior tail, while its variation stops at 20. On SplitRep the reported residual `2.1981959349992586e-08` comes from adding `-0.11246057014109809` and `0.11246059212305744`. The reported nonzero IR gauge response therefore depends on the endpoint and numerical cancellation. This identity concerns the leading IR gauge channel only. [Photon normalization](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1398) · [Darboux amplitude and overlap](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1641)

The overlap code does cover \([0,20]\). I checked the reported \([16,20]\) fractions as the absolute tail divided by the full scalar-induced photon term. Across the six rows they span `2.6580632409372285e-06` to `1.0367535020035832e-05` for the resonance and `1.0617455893956124e-05` to `6.276618188575753e-05` for the IR mode. These fractions measure one term before the cancellation above. [Tail calculation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1654)

At fixed cutoff, one-loop matching across \(t,b,c\) gives \(2/27\) per common heavy-quark mass derivative and hence the requested \(2/9\). I reproduced the stored \(d_g\) in both channels on all six rows. Arch2 and Arch1B set \(\alpha_{g_3}=0\) by construction. For SplitRep, however, the same run places **806 additional colored Dirac fundamentals** below \(\Lambda\). Matching from above them introduces a coefficient \(2(806)/27\) multiplying their common logarithmic mass response. Equivalently, a six-flavor effective coupling extrapolated to \(\Lambda\) needs its matched scalar response. The WEP routine supplies the SM-only inverse coupling and assigns the Maxwell response to it. The active RG calculation provides no derivation of that assignment. [QCD prescription](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1714) · [Active thresholds and WEP inputs](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2660)

The charge routine also omits \(Q_{\delta m}=0.0017(A-2Z)/A\) in its \(F_A=1\) approximation and evaluates SiO₂ as one \((20,10)\) nucleus. Under its common fermion-mass response, the omitted isospin term changes the control’s Ti–Pt charge difference by `-1.0450661901755596`, against the saved `-14.739570264071062`. Including that term and mass-weighting Si-28 and O-16 gives \(\eta=\)`-0.008087130454130658` with the other inputs held fixed. The archived control still exceeds the benchmark on its signed value. Its denominator `7540334.388314763` and its signed \(\eta=\)`-0.007556612323824167` are correct for its implemented charges. [Charge implementation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1366) · [Damour–Donoghue, Eqs. 17–21](https://arxiv.org/pdf/1007.2790)

### High findings

**H1. Full validation accepts contradictory scientific records.** I edited independent in-memory copies, rebuilt the affected matrix, recomputed the canonical digest, and called both public functions with `verify_digest=True`. The original swaps, negative multiplicities, `-0.99` Jordan fourth root, `+10000` prefactor shift, paired large shift at fixed `zb_ext`, 5% Planck rescale, 4% KT-5 rescale and zeroed source hash all rejected. Each new example below returned **`(True, 3, 3)`** and printed **`RUN_VALID: True`**. The supplied external JSON pin distinguishes every edited copy. [Validator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:4751)

| Accepted change | Consequence |
|---|---|
| Shift `log_psi0_pref` by `+10000`, `log_A0_ir` by `−10000`, and change `zb_ext` from `2225.4327758696204` to `183545.3189782771` | Both continuum predictions move by **8685.889638065035 decades**. Even a paired shift of 10 passes with the original coordinate. |
| Set SplitRep \(H(1)=-100\) and update its bulk summand | A positive \(H(0)\), a negative \(H(1)\), and the reported zero-winding stability pass coexist. |
| Set all three KK subtractions to `1e40`, or give the v9 \(g=10\) event a minimum inverse coupling of `2.0` | The active RG accepts inputs or endpoints incompatible with the recorded calculation. |
| Reduce KT-5 `dV_int`, its coefficient and dimensional shots coherently by 0.5% | The reported row-specific measurements can still be rescaled. |
| Give the 401-point background `i_ext=1000000`, or give the 640-singular-value Dirac matrix a million sub-cutoff modes | Impossible measurements pass exact-schema validation. |

**H2. Direct matrix derivation can still pass missing evidence and manufacture a kill.** Deleting P41A preempted all eight rows. Deleting SplitRep `dV_int`, `inv_a1`, or the shot’s Riccati flag preempted G5, G2 and G5 respectively. Setting `lam_over_m5=-1000` preempted G1. In contrast, deleting the actual Dirac threshold, the KK subtraction vector, or the entire continuum-channel block reproduced the original matrix exactly. Eight arbitrarily named true proofs also reproduced it. A negative active minimum inverse coupling of `-1000` killed SplitRep. [Foundation check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:3255) · [Gate predicates](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:3341)

The massless gate tests a no-cancellation **upper estimate** to declare an experimental violation. I constructed equal Earth, Ti and Pt signed responses with exact \(\eta=0\) and a no-cancellation estimate of `0.05471163334929102`. The matrix declared `KILLED_SCOPED`, and the full rehashed record validated. The archived control’s genuine signed violation survives this finding. [Massless kill predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:3519) · [Control validation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:4625)

### Medium and low findings

| Severity | Finding |
|---|---|
| Medium | **The nonlinear Dirac check rebuilds a slightly different zero-perturbation matrix.** The derivative operator correctly varies as \(3\phi B_{\rm der}+\tfrac32e^A\phi'\), and the code genuinely constructs both nonlinear matrices. The SVD baseline uses interpolated \(F(\sigma)\), while `B_full(0)` evaluates \(F\) on interpolated \(\sigma\). Those operations differ for this nonlinear \(F\). Only the resonance receives the FD test. The IR field `alpha_mD_fd_rel_diff=0.0` is an untested default. [Baseline](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1466) · [FD rebuild](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1694) · [Mode selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1757) |
| Medium | **The O(1) multiplicity uses the pre-rematch cutoff.** At the final saved \(\Lambda\) and KK subtraction, the script’s own nearest-integer hypercharge prescription gives `344.80266689472097`, which rounds to **345**. The row retains **346**. Its reported gauge residual `0.0034651812443544055` accurately describes that retained preparation. [Multiplicity iteration](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2563) · [Final physical cutoff](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2630) |
| Medium | **The even Numerov starter omits \(g''(0)h^4/24\).** For \(u''=gu,\ u(0)=1,\ u'(0)=0\), the fourth derivative is \(g''(0)+g(0)^2\). Both even starters retain only \(g(0)^2\). A fourth-order start for variable \(g\) therefore lacks justification. [Resonance starter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1140) · [IR starter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1223) |
| Medium | **Malformed caches can still raise.** With finite, equal-length numeric arrays and `lam_loc=1e-300`, `_run_p41c` passes admission, squares the value to zero, and raises `ZeroDivisionError`. Empty or malformed arrays, `kap5="invalid"`, `10**5001`, NaN, infinity and `1e200` in the tested scalar positions rejected cleanly. `validate_results` and `format_stdout` also rejected the tested malformed top-level, `m_R` and count values without raising. [Cache checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:3589) · [Failing division](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:615) |
| Low | **Descriptions overstate the measurements.** The overview still says “Landau pole” and “exact analytic RS2 Eot-Wash lower-bound,” and the resonance docstring still says “exact finite-m exterior normalization.” The numerical routine correctly describes a real-\(Y_\nu\) boundary dispersion weight. The 38.6 μm experimental result concerns a gravitational-strength Yukawa interaction. [Module overview](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:29) · [Resonance docstring](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1094) · [Eöt-Wash measurement](https://arxiv.org/abs/2002.11761) · [MICROSCOPE measurement](https://arxiv.org/abs/2209.15487) |
| Low | **The small-order sphere branch can fail on its advertised domain.** At \(\nu=0.01,\ R=d=1\), SciPy raises `IntegrationWarning`, which terminates the call under the recorded `-W error` policy. All six archived orders are outside this branch. [Quadrature](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:922) |

### Independent coefficient and refinement checks

Summing \(4T_iC_j+\delta_{ij}(20/3)C_A T_i\) over Dirac \(Q,U,D,L,E\) gives \(T=(2,2,2)\) and
\[
\Delta B=\begin{pmatrix}38/15&6/5&88/15\\2/5&98/3&8\\11/15&3&152/3\end{pmatrix}.
\]
All six `g4_njl_implied` values reproduce \(4\pi^2/[N_\chi E_2(v_*^2)]\). The recorded KK vectors equal three times the native `kk_per_Q2_warped` on the applicable axes. The flat-seed v9/v12 scan reaches \(g_3=10\) at fractions `0.8277108561035907` and `0.964074530085535` of \(\mu_{\rm MS}\). The separately rematched v9 row gives `0.8277294815690966`. [Active flow](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:824) · [Scan preparation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2869)

At \((\nu,x)=(200,100)\), differentiating the retained Debye quotient requires \((1-u_1/\nu)^2\), which is present. The routine returns `0.002909231184682766`. My Bessel-ODE evaluation gives `0.002909236038803569`, a relative difference of approximately \(1.67\times10^{-6}\). I obtained the following absolute changes directly from the three archived \(\log_{10}\Gamma\) values per survivor. [Debye derivative](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:1003) · [Refinement calls](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_hub_subm5_gut_rematch_and_wep.py:2687)

| Survivor | Numerov 1201→2401, background 401 | Background 401→601, Numerov 2401 |
|---|---:|---:|
| SplitRep | `0.07721969613930924` | `0.032639796992498304` |
| Arch2 | `0.14348031931149308` | `0.060924546364731214` |
| Arch1B | `0.47021970296191284` | `0.19999276813177858` |

### Verified SHA-256

| Artifact | Independently recomputed SHA-256 |
|---|---|
| Script | `56bdfa9cef66265840331fcd6b12df351aa19071b1d0313cba6a9942e747e707` |
| Result JSON | `4160eb42159d65fc8d6ae1dcdac1f5876b6a5a4ea7775ec12f75926a4c8429c1` |
| Canonical payload | `eadb7d5d6b91772417c21a18bee394b970557b431ff65dd4b31bb0c9e41bacc3` |
| Saved stdout | `d1bd0d4db719c71aad1d61572b9610c6a89cd234ec64dad8a7cb65fd730b9e50` |
| Guard stdout | `d1bd0d4db719c71aad1d61572b9610c6a89cd234ec64dad8a7cb65fd730b9e50` |
| `outcome.json` | `1af66b499c909e1a0e284acf9a159eacea0224000883fb259e9f7ae7ce55c028` |
| `invocation.json` | `7d9dafbda9311dde4c5493fe9ff5fae173bf8b457174b05b5caeb66acdfd41ff` |
| `effective-limits.json` | `3ac5ed3cf3905c2a794f227ece4ee7e14b67e864ae061b80f787d3e3fed5f420` |
| `limit-validation.json` | `d5e84a5dffab6764a9172f31c5c2c2dd1df36acc0fea945827b6c3cdeba91c96` |
| `stderr`, 0 bytes | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `child-outcome.json`, additional digest | `90b472e3e44cbcf98e8702c891abe4188270f9c3e90ec37fe50825b4f5db628d` |
| `resource-samples.jsonl`, additional digest | `d7203544374c245fc0a21ece294b5abf41d9aaeb7834dffe9b30810e6ab75baa` |
| `duration-validation.json`, additional digest | `b7b9c58dd0ec33f07067967dd624c44127d7066971a4006f06ad57656809d244` |

I independently serialized `schema_version`, `script_sha256` and `modules` with sorted keys, compact separators and NaN prohibited. `format_stdout(payload, verify_digest=True)` matched both stdout files byte-for-byte. Guard and child exited **0/0** under `python3 -IB -W error`. Effective and independently recorded limits agree on CPU 7, 4 GiB memory, zero swap and 32 tasks. All **116** resource samples show zero swap and zero memory-event counters. Peak recorded memory was **194879488 bytes**. AST inspection found **0 asserts, 0 RNG calls and 0 standalone `_ =` assignments**. [Invocation](/var/projects/toy_physics/_scratch/s11c/probe41_v2_run3/invocation.json) · [Outcome](/var/projects/toy_physics/_scratch/s11c/probe41_v2_run3/outcome.json) · [Limit validation](/var/projects/toy_physics/_scratch/s11c/probe41_v2_run3/limit-validation.json)

**Audit scope.** Read-only at HEAD `ac3701b3f4ad6632a6a5736c820c3e62882fc8a4`. The three target artifacts are untracked and identified by the verified digests. I used the Round 1 report for disposition, independent algebra, archived measurements, and in-memory component and mutation tests. The JSON omits the raw profiles, spectral vectors, pointwise contour and alternate-shot roots. A fresh guarded production replay requires writes, so those solves and pointwise totals remain independently unreplayed. No files were modified or committed.