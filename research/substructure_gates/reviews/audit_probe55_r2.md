VERDICT: NOT CLEAR | Critical: 0 | High: 1 | Medium: 4 | Low: 1 | Scope: probe55_v3 P55A T1–T5, P55B.1–P55B.5, P55C G1–G6, standalone validator, upstream pins, archived results and guarded detA/detB evidence

**The archived scientific measurements are reproducible and the principal R1 mathematical corrections are sound. The standalone validator still certifies contradictory scientific evidence and raises uncaught exceptions on malformed inputs.**

I completed a read-only audit using source inspection, mathematical analysis, independent reconstruction from archived arrays, and fresh in-memory mutation tests. No repository files were modified. I did not rerun the production numerical workflow or SymPy suite.

Repository HEAD is `d459bf9c529f25b339c336a843efef6f84b8f1f6`. The three Probe 55 deliverables are untracked in this checkout. Their audited identities are established by the hashes below.

**Reference keys**

| Key | File |
|---|---|
| S | [Probe 55 script](research/substructure_gates/utils/probe_3d_stage3_m_g1_graph_density_and_source_hardening.py) |
| J | [Probe 55 results](research/substructure_gates/results/probe55_3d_stage3_m_g1_graph_density_and_source_hardening_results.json) |
| O | [Probe 55 stdout](research/substructure_gates/results/probe55_3d_stage3_m_g1_graph_density_and_source_hardening_stdout.txt) |
| R1 | [Prior audit](research/substructure_gates/reviews/audit_probe55_r1.md) |
| U50 | [Probe 50 script](research/substructure_gates/utils/probe_3d_stage3_stageB_finite_grain_graphs.py) |
| U53 | [Probe 53 script](research/substructure_gates/utils/probe_3d_stage3_m_g1_grain_graph_backreaction.py) |

## R1 closure table

**10 closed, 3 partial, 0 wholly open.**

| R1 | Status | Independent evidence |
|---|---|---|
| H1 | **Closed** | S:1761–1871. Correct model denominators, separate measured-denominator decomposition, paired jackknife errors. All 72 decompositions and 144 model-error SEs reconstructed. |
| H2 | **Closed** | S:2414–2498 matches U53:1856–1914,2144–2147. All three projected stress ratios exactly equal their upstream archived values. Standalone KG preparations are separately identified. |
| H3 | **Closed** | S:348–382,2891–2930,3575–3580. Local script and all four upstream file hashes checked. All six upstream hash-field mutations and simulated on-disk changes rejected. Both canonical upstream payloads independently confirmed. |
| H4 | **Partial** | Original R1 mutation examples are rejected. Fresh tests found 18 false acceptances and eight uncaught exceptions. See R2-H1 and R2-M1. |
| M1 | **Closed** | S:404–732. Abstract noncommuting expansion, arbitrary symmetric converse, Fourier projection, Christoffel-derived curvature, EH saddle and fixed-charge dilation are implemented. T3 qualification remains in R2-L1. |
| M2 | **Partial** | S:2666–2822. G2–G6 materially improved. Both-dimensional longitudinal and shear checks implemented. Remaining coverage and undefined-result defects detailed below. |
| M3 | **Closed** | S:1876–1926,1944–2000. All eight seeds in each dimension, both step sizes, matching deterministic tags. All 12 regulator/species convergence records reconstructed. |
| M4 | **Closed** | S:2334–2359,2779. J:35443. Wall gamma is null with `singular_denominator`. A substituted finite gamma was rejected. |
| M5 | **Partial** | S:1696–1713,2211–2221,2302–2307,2617–2629. Requested seed arrays, refined grid, shooting flags and samples retained. Trace stencils remain discarded and terminal evidence lacks validation. |
| M6 | **Closed** | S:3575–3580. Actual CLI returned exit 1 for a structurally valid failed run and exit 0 with `--allow-failed-run`. Invalid provenance remained exit 1 under both options. |
| L1 | **Closed** | S:829–830. Independent comparison of 1,152 matching upstream Hessian entries found maximum absolute difference `7.28583859910259e-13`. |
| L2 | **Closed** | S:3525–3544. Regeneration from each sorted JSON archive reproduced its corresponding stdout byte-for-byte. |
| L3 | **Closed** | S:302–305,1415–1417,1688–1689. Both odd-sided crystals, 81 and 625 sites, avoid exact antipodal ties and archive the convention. |

## Critical

None identified.

## High

### R2-H1. The validator accepts scientifically contradictory evidence, including evidence that reverses G5

**S:2956–2967,3008–3010,3113–3159,3194–3197,3258–3292,3314–3326,3348–3383.**

The most consequential fresh mutation replaced every D5 remapped pasted SmoothK0 multiplet shear measurement with `1.0`, updating its reported mean to `1.0` and SE to `0.0`. I retained the original paired discrepancy fields and independently recomputed both cryptographic digests.

The actual CLI returned:

```text
VALIDATE_ONLY: structural_ok=True run_valid=True errors=[]
```

Exit status was zero.

The independent EH prediction remains `0.0008632350893115199`. The replacement measurements imply a paired discrepancy of approximately **5,838 SE**, exceeding the G5 limit of `2.5`. The validator checks the observed and predicted summaries separately, then trusts the stored paired discrepancy used by G5.

Additional accepted mutations included:

| Rehashed mutation | Result |
|---|---|
| Replace all symbolic proof records with only `{"passed": true}` | Accepted |
| Set rank-one model-error SE to `−99` | Accepted |
| Delete the two-parameter model error | Accepted |
| Replace D4 remapped gamma with `999` | Accepted |
| Replace one Zkin raw Hessian component with `99` | Accepted |
| Change the recorded smaller step to `0.04` | Accepted |
| Replace Probe 50 TrLog q1 seeds and copied upstream target together with `10` | Accepted |
| Substitute negative G5b mass, Boolean width and matching invented projected ratios | Accepted |
| Replace first torus raw splitting with `999` | Accepted |
| Replace an interior trace-sweep row with null | Accepted |
| Remove Q-ball profile samples and refined shooting flag | Accepted |
| Replace Q-ball charge with `1` | Accepted |
| Replace standalone KG energy with `−100` | Accepted |
| Replace a crystal seed count with Boolean `true` | Accepted |
| Replace rotated gamma with `999` | Accepted |
| Replace `P55C.key_diagnostics` with null | Accepted |
| Replace every Boolean gate verdict with integer `1` | Accepted |

These are independent defects in scientific validation. The genuine archives passed my corresponding arithmetic checks.

**Required correction.** Reconstruct every derived record from its underlying evidence, compare copied benchmark targets against the pinned upstream JSON, enforce exact nested schemas and scalar types, and independently validate all P55C diagnostics. In particular, recompute paired shear differences from the eight observations and eight predictions before evaluating G5.

## Medium

### R2-M1. Malformed inputs still cause uncaught exceptions

**S:2848–2861,3135,3220,3233–3235,3266–3269,3379,3576.**

Eight fresh malformed-input tests escaped the validator.

| Mutation | Uncaught exception |
|---|---|
| KG `rho=0` | `ZeroDivisionError` |
| RGG `q=0` | `ZeroDivisionError` |
| Delete RGG raw branch | `KeyError` |
| Delete remapped pasted operator branch | `KeyError` |
| Replace D5 Hessian block with null | `AttributeError` |
| Replace first torus row with `{}` | `KeyError` |
| Delete paired shear discrepancy SE | `KeyError` |
| Set rank-one rejection statistic to null | `TypeError` |

The zero-density case also produced a traceback through the actual CLI. JSON parsing itself remains outside a defensive exception boundary.

**Required correction.** Validate structural and physical prerequisites before arithmetic or cross-module access. Return structured errors for malformed JSON, invalid denominators and incomplete nested records.

### R2-M2. Undefined gamma diagnostics can prevent archival of a failed run

**New regression. S:1767–1801,2700–2714,2804–2805,3471–3476,3612.**

The revised G3 correctly rejects an undefined measured-denominator residual. However, it replaces its two diagnostic maxima with infinity. Canonical serialization explicitly prohibits infinity.

An independent synthetic test produced:

```text
G3 = False
ValueError: Out of range float values are not JSON compliant: inf
```

A separate test with a zero rank-one model denominator, finite observed gamma and finite two-parameter prediction left G3 true. Summary rendering subsequently raised:

```text
TypeError: unsupported format string passed to NoneType.__format__
```

Both cases are reachable through the script's own denominator-handling branches.

**Required correction.** Represent undefined diagnostics with null and explicit statuses, include prediction availability in the relevant decision, and make summary rendering safe for every supported failed-run state.

### R2-M3. Gate coverage remains narrower than the advertised hardening

**S:2681–2786,2790–2795.**

G2 now enforces the documented Wilson tolerance and reproduces the upstream TrLog benchmark. G5 now covers both dimensions, all four longitudinal channels and paired shear. G6 includes both rigid modes, G5b and both virial residuals.

Remaining limitations:

- **G3** tests the algebraic residual and convergence ratios. The rank-one rejection statistics and actual model prediction errors remain diagnostic-only. Its VP ratio acceptance interval `(0, 0.03)` permits ratios arbitrarily close to zero despite the stated second-order interpretation.
- **G4** uses the pasted multiplet relabel null and selected trace conditions. Individual scalar/spinor relabel behavior and measured compression scaling remain outside the decision.
- **G5** retains no rotated-axis acceptance condition.
- **G6** does not require the standalone Gaussian KG predictions or consistency between base and refined Q-ball observables.

The narrower gates can be defensible if explicitly described as selected diagnostic checks. The six-check success does not establish every advertised hypothesis.

**Required correction.** Distinguish benchmark reproduction, numerical validity, hypothesis outcomes and diagnostic-only measurements. Document the origins of empirical acceptance thresholds.

### R2-M4. Archival evidence remains incomplete for the trace sweep and Q-ball tail

**S:2106–2121,2578–2587,2603–2629,3348–3372. J:28081 onward,35170–35409.**

The mass ladder, gauge channels and rotated axes now retain the requested seed measurements. The torus trace sweep still discards the underlying six trace evaluations per row, preventing independent reconstruction of its second differences.

The Q-ball refinement is useful.

| Quantity | Base | Refined |
|---|---:|---:|
| \(N_r\) | 2500 | 5000 |
| \(R_{\max}\) | 25 | 30 |
| Radial spacing | 0.01 | 0.006 |
| Shooting flag | +1 | +1 |
| Tail cutoff | 24.990000000000002 | 28.05 |
| Pre-cut amplitude | 1.007581255863474e-7 | 1.0012359291570716e-8 |
| Virial relative error | 8.21634634789143e-11 | 1.045350866518058e-11 |

Both terminal flags indicate a detected positive derivative. Both profiles are subsequently zeroed at their detected minima. The refined energy components and charge agree closely with the base results, supporting numerical stability. The cutoff procedure still requires explicit acceptance criteria.

The validator accepts deletion of the terminal evidence and does not enforce \(K=\omega Q/2\).

**Required correction.** Archive the trace stencil values, validate both radial grids and terminal diagnostics, and require charge-energy consistency and a documented refinement comparison.

## Low

### R2-L1. Some mathematical and numerical descriptions remain too strong

**S:21–23,63–64,566–593,2545,2628–2629.**

The Fourier calculation correctly derives the **first-order** splitting coefficient

\[
\frac{\Delta\lambda}{|\epsilon|}
=
\frac{e^{-t}(1-e^{-4t})}{t}+O(\epsilon^2).
\]

The module description calls this an exact degeneracy split without the perturbative qualification.

Likewise, the Q-ball interval count doubles while the box grows from 25 to 30. The radial spacing improves by a factor of \(5/3\). The description of a “2x radial & box refinement” is inaccurate.

Neither wording issue changes the archived measurements.

## Independent scientific verification

### H1 — Genuine gamma-shift predictions

For remapped \(a=H_{ps}\), \(b=H_{ss}\), \(\alpha=\Delta H_{pp}\) and \(\beta=\Delta H_{ps}-d\alpha\), the implemented predictions now correctly use

\[
\Delta\gamma_1=\frac{a+d\alpha}{b+d^2\alpha}-\frac ab,
\qquad
\Delta\gamma_2=
\frac{a+d\alpha+\beta}{b+d^2\alpha+2d\beta}-\frac ab.
\]

Independent SmoothK0 multiplet reconstruction gives:

| Quantity | D4 | D5 |
|---|---:|---:|
| Observed shift | −0.9544954390995661 | −0.32929270160894863 |
| Rank-one prediction | −0.9652312909572164 | −0.3446643476609174 |
| Rank-one error | +0.010735851857650247 | +0.01537164605196878 |
| Paired error SE | 0.004845864921646898 | 0.0019968795815091516 |
| Two-parameter prediction | −0.9523283032451975 | −0.3263732597951029 |
| Two-parameter error | −0.0021671358543686736 | −0.0029194418138457356 |
| Paired error SE | 0.0003466451979358625 | 0.0009801179766351907 |

Both models retain finite-step discrepancies. The measured-denominator residual independently confirms algebraic consistency. Its maximum gated magnitude is `1.5612511283791264e-16`.

The two-parameter prediction uses a fitted beta from the same ensemble. Its scientific scope is a conditional prediction of the remaining Hessian component.

### H2 — Probe 53 synchronized preparations

The two implementations agree on the 512-site grid, masses, widths, positions, energy normalization, centered link-gradient assignment, six synchronization passes, metric update and final canonical momentum.

| Preparation | Upstream projected ratio | Reproduction error | Uniform \(j/\rho\) |
|---|---:|---:|---:|
| Bloch 10/10 | 0.0021441256838675973 | 0 | −0.0033991095131409906 |
| Bloch 10/15 | 0.0014491669814940711 | 0 | −0.002263634506743563 |
| Finite RGG 18/18 | 0.0034016698149262684 | 0 | −0.0037318902779456416 |

The projected norm and signed uniform derivative are correctly distinguished. The upstream density-only metric closure is preserved.

### M1 — Mathematical proof review

| Proof | Independent assessment |
|---|---|
| T1 | Correct abstract expansion under the stated adjoint and grading relations. No commutation of \(D\) and \(R\) is required. |
| T2 | Correct arbitrary symmetric converse, \(C=2dB-d^2A\), and gamma identities for nonsingular denominators. |
| T3 | Correct Fourier projection and first-order split. The limiting coefficient is 4. |
| T4 | Direct metric-to-Christoffel-to-Ricci derivation correctly yields longitudinal decoupling and \(H_{tt}=-2H_{ps}/(d-1)\). |
| T5 | Correct saddle-derived gamma relation and dilation-derived \(3K-G-3V=0\), conditional on the supplied action and fixed-charge scaling law. |

### M3 — Unbiased convergence

| SmoothK0 multiplet quantity | D4 | D5 |
|---|---:|---:|
| Seeds | 8 | 8 |
| Smaller-step beta z | −2.169728622800823 | −5.478785358408724 |
| Beta ratio | 0.9089507960897844 | 0.9165989591070203 |
| VP quadratic ratio | 0.015825720528133413 | 0.015024225282606985 |
| Paired jackknife ratio SE | 0.0008814212739425571 | 0.0024825079253140733 |

Both VP ratios are consistent with the expected \(1/64=0.015625\). The evidence for nonzero beta survives the smaller step, particularly in D5. Two step sizes support the proposed truncation explanation without independently establishing the asymptotic convergence order.

### Independent verification table

| Check | Result |
|---|---|
| Probe 50 TrLog q1/q2 | Absolute differences `1.4802985226491927e-12`, `3.700748041346458e-12` |
| Wilson identity | Archived maximum `3.1530333899354446e-14`, below `1e-13` |
| Mass ladder | 288 summary comparisons and 156 per-seed finite-difference identities confirmed |
| Probe 53 Hessian agreement | 1,152 entries compared, 1,108 floating-point differences, maximum `7.28583859910259e-13` |
| Hessian summaries | 4,320 arithmetic comparisons confirmed |
| Hessian jackknife | 864 comparisons, maximum absolute discrepancy `3.552713678800501e-15` |
| Gamma models and errors | 360 comparisons, maximum absolute discrepancy `4.440892098500626e-16` |
| Paired model-error jackknife | 144 comparisons, maximum absolute discrepancy `5.791808005417565e-16` |
| Measured-denominator decomposition | 288 comparisons, maximum absolute discrepancy `7.771561172376096e-16` |
| Convergence statistics | 156 comparisons, maximum absolute discrepancy `2.220446049250313e-16` |
| Torus predictions | All four analytic predictions and reported differences reproduced |
| RGG compression | All 108 seed-series summaries and 16 scaling comparisons confirmed |
| Gauge channels | 720 arithmetic comparisons confirmed |
| Paired shear | All 60 predictions and discrepancy mean/SE pairs confirmed |
| Rotated axes | Both regulators and both axis records independently checked |
| Standalone KG packets | Nine analytic ratio checks, maximum absolute discrepancy `1.2316614395047054e-10`, consistent with finite differencing |
| Q-ball squeeze | Analytic ratio `−1.5351833583455397`, archived finite difference `−1.5351833585715808` |
| G1–G6 | All six genuine decisions reproduce as written |
| Gate perturbations | Individual G2–G6 failures correctly triggered by targeted decision-input mutations |
| Fresh validator cases | 54 total, 27 rejected, 18 incorrectly accepted, eight exceptions, one correctly accepted structurally valid failed run |
| Genuine CLI | Both archives return `structural_ok=True run_valid=True errors=[]`, exit 0 |
| Failed-run CLI | Exit 1 normally, exit 0 with explicit override |
| Sorted JSON stdout regeneration | Exact agreement for both archives |

## Provenance and guarded determinism

All four upstream files match their pinned SHA-256 values and their corresponding repository HEAD blobs. Probe 50 is imported for operator reuse. Probe 53's preparation logic is independently implemented using its pinned results. I found no upstream write operation in the production path.

The standalone validator compares the upstream JSON byte hashes and embedded payload identifiers. I additionally recomputed both canonical upstream payload digests independently.

| Artifact | Verified SHA-256 |
|---|---|
| Probe 55 script | `91d07ca9be4f9c02533657dc177b756ee92446458a360031867a209676927329` |
| Probe 55 scientific payload | `b9580f7152be4423383f30c8401808700e565daa230cf924a03a99fc3a4df26f` |
| Probe 55 envelope | `d7185147f9fbe8607636bf3ad4772ffc2dc619d6810d7fea10495ac8b357d0f2` |
| Probe 50 script | `4f112effc1775de62962f6b8e1512c701205d6612ef78de94d4fe0a1b10b5dd5` |
| Probe 50 JSON | `0ba76769bea353fd7588dfe2e0a467542fb9953603f252370d9b07f8d7af4b46` |
| Probe 50 canonical payload | `73fc1dfc8cf16f158c7dc4bb3b70726badba7617a6d0a3bddb4d2558907946be` |
| Probe 53 script | `2df466c210e77816e767d8e016a564f88c5ddd04bad168dd0449597442454324` |
| Probe 53 JSON | `6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390` |
| Probe 53 canonical payload | `9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f` |

### Guard receipts

Both `_scratch/s11c/p55_v3_det{A,B}/` directories were inspected, including invocation, effective limits, limit validation, duration validation, outcome, child outcome, stdout, stderr and every resource sample.

| Evidence | detA | detB |
|---|---:|---:|
| Exit code | 0 | 0 |
| Child exit code | 0 | 0 |
| `limitsVerified` | true | true |
| `stderrBytes` | 0 | 0 |
| Actual stderr bytes | 0 | 0 |
| Resource samples | 889 | 868 |
| Maximum sampled swap bytes | 0 | 0 |
| Peak memory bytes | 4114030592 | 3842953216 |
| Effective memory cap bytes | 17179869184 | 17179869184 |
| Effective swap cap bytes | 0 | 0 |
| OOM events | 0 | 0 |
| Workers | 8 | 8 |
| Wall/inactivity deadlines | None | None |

### Bit-exact agreement

**The scientific payloads and envelope digests are bit-exact across detA and detB.** Complete JSON and stdout files differ exclusively in the recorded runtimes.

| Runtime field | detA | detB |
|---|---:|---:|
| P55A, J:85 | 6.743 | 6.5 |
| P55B, J:35718 | 1769.341 | 1726.559 |
| Overall, J:35799 / O:119 | 1776.199 | 1733.181 |

Both stdout snapshots match their respective guarded transcripts byte-for-byte.

| Raw artifact | SHA-256 |
|---|---|
| detA JSON | `7b6d42dfa0370b8fca4c3e351e36c2c2851fb5d9d49ebb23967360e2df3268e9` |
| detB JSON | `002aa5a2df3d5435c1ceaba2370dd9b918d3e793177e44955f77e0b8a08fca93` |
| detA stdout | `1e2dae3c91d0b5f1adf33d0f10f9084fbd237d69dc89fb262e97f79fe1a14603` |
| detB stdout | `504728920b7a770cde52a91630aa4676dc7da962bb399f842d7f27be9c769a67` |

## Disposition

Preserve the existing measurements. The corrected gamma predictions, synchronized G5b comparisons, eight-seed convergence evidence, independent shear measurements and refined Q-ball results are scientifically useful within their stated preparations.

**R2 clearance requires closing the remaining validator false acceptances, malformed-input exceptions and undefined-result archival failure.** Gate coverage and retained evidence also require the qualifications identified above.

The audit establishes no independent derivation of Newtonian free fall for two draining mouths. The underlying source and gauge diagnostics remain relevant inputs to that open question.