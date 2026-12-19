# Probe 58H-2B independent audit

**The archived measurements reconcile, but the validator has reproducible acceptance defects.** I found three HIGH-severity validation defects and several MEDIUM-severity issues. I found no sign or transpose error in the analytic Hessian or preparation decomposition.

All seven requested files were inspected directly from disk. No source files, results, manifests, or commits were changed.

## 1. Findings

Line references below use these exact paths.

| ID | File |
|---|---|
| S | `research/substructure_gates/utils/probe_3d_stage3_s02_p58h2b_resolution_screen.py` |
| E | `research/substructure_gates/utils/probe58_optics_engine.py` |
| R | `research/substructure_gates/results/probe58h2b_resolution_screen_results.json` |
| M | `research/substructure_gates/results/probe58h2b_resolution_screen_manifest.json` |
| O | `research/substructure_gates/results/probe58h2b_resolution_screen_stdout.txt` |
| A | `research/substructure_gates/results/probe58h2a_strain_history_diagnostic_results.json` |
| P | `research/substructure_gates/PROBE58_OPTICAL_AND_S02_PLAN.md` |

### HIGH — H1. Duplicate seeds invalidate statistical independence without failing validation

**S:2384–2390, 3210–3217, 3280–3294, 4065–4070**

I replaced `p58_haa_fresh_s3` with a second occurrence of `p58_haa_fresh_s0`, removed the original seed's records, and regenerated aggregation, nesting, payload hash and manifest.

The offline validator returned `True, []`.

- Reported states were 288.
- Unique manifest states were 252.
- The `fresh_4` group contained three distinct seeds.
- The overall estimator counted the duplicated observation twice.

This permits pseudoreplication and misleading Student-t intervals under the frozen protocol. The supplied archive itself contains eight distinct seeds.

### HIGH — H2. Required controls can be removed or falsified

**S:1445–1472, 3453–3519; R:434345–434638**

The validator checks selected extrema and a set of C3 case names. It does not enforce the complete unique control tuples.

I reproduced successful validation after:

- Removing every scaled-branch C3 case and updating its three checked maxima.
- Removing the N=144 C1 cases and the diagonal C2 case.
- Setting the C3 child `passed` field to `false` and falsifying its reported evenness maximum.

The archived control rows have the expected coverage. The validator cannot establish that coverage reliably on another document.

### HIGH — H3. Quoted NaN bypasses finite-value validation

**S:2856–2875, 3393–3414, 3492–3515**

`_check_finite_recursive` accepts strings. Subsequent `float()` conversions turn `"NaN"` into a floating-point NaN, for which ordinary threshold comparisons can return false.

Two independently tested mutations passed offline validation with regenerated hashes:

- C3 `cases[1].max_abs_diff = "NaN"`.
- N=288, `p58_vision_s1`, raw `+0.050`, fixed/001/K0_fixed/bos/`Z_1 = "NaN"`.

The second mutation also returned CLI exit code `0` through the in-memory CLI test.

Actual numeric NaN injection was correctly rejected. The quoted representation defeats the purported strict guarantee.

### MEDIUM — M1. Manifest and protocol validation is incomplete

**S:2805–2853, 3111–3124, 3219–3233, 3352–3368; M:2–98**

I changed the manifest's `n_states` to zero, emptied its seed list and protocol, changed one state's N to 900, and regenerated only the manifest hash. Validation succeeded against the unchanged results.

Additional accepted mutations included `protocol.m = 99`, incorrect preparation strain, an invalid state coordinate digest, zero Lloyd steps on a prepared state, and fabricated box lengths when rebuilding the manifest.

The validator must independently derive these fields from the frozen protocol and state key.

### MEDIUM — M2. Geometry, flip and scalar identities are incompletely enforced

**S:3297–3385, 3416–3428; E:783–797**

Accepted adversarial examples included:

- `fermion_slope_tensor_err = 2`.
- `nonmin_faces = -42`.
- Removing a required `flips_vs_own_prep` record.
- Changing scalar-only twist `010` `Z_1` to `99` while retaining its original `Z_avg` and `E`.

The latter leaves the scalar aggregate unchanged because aggregation consumes the stored `Z_avg`.

### MEDIUM — M3. Secondary log-regulator discrepancies use the K0 continuum

**S:225–253, 441–470, 2452–2469, 2524–2530, 2568–2575; R:122516–122616**

The smooth references are computed with the K0 regulator. The same reference slopes are subtracted from both `K0_fixed` and `log` measurements.

For the scaled N=576 fresh preparation:

- Log-regulator mean Delta is `-5.400803046912865`.
- K0 smooth Delta is `0.5339822447733691`.
- Reported log `e_Delta` is `-5.934785291686234`.

The arithmetic is correct. Its interpretation as a regulator-matched continuum error is unsupported. These fields should be explicitly identified as cross-regulator comparisons or omitted until a corresponding log reference is specified.

### MEDIUM — M4. Malformed documents leak exceptions

**S:3126–3151, 3330–3334, 4092–4112**

Reproduced two failures:

1. Setting `fresh_box_32_rows = []` raises uncaught `AttributeError` from the validator.
2. Running `python3 -B -W error <S> --validate-only /dev/null --replay-mode none` produces an uncaught `JSONDecodeError` and exit code `1`.

The CLI should return a structured invalid-document response for both cases.

### MEDIUM — M5. Fourier residual validation accepts internally inconsistent evidence

**S:2929–2938, 3245–3273, 3716–3724**

I multiplied a stored Fourier case's `z_fd` by `1.0000009`, its `z_an` by `0.9999991`, and replaced its reported relative error and global maximum with zero.

Validation succeeded. The resulting discrepancy exceeds the stated `1e-6` residual limit.

The comparator independently tolerates both amplitudes and merely bounds the reported residual. It must also recompute residuals from the stored amplitudes and reconcile their maxima.

### MEDIUM — M6. Upstream parity can be skipped silently

**S:3438–3451, 3868–3874**

Providing a nonexistent upstream archive path returned `True, []` on the original document. The validator also accepted an altered upstream `passed = false` with regenerated hashes.

For the full frozen grid, absence of the required N=144 reference should prevent a successful parity verdict.

### LOW — L1. The read-only lock test exercises a surrogate

**S:1170–1196, 1489–1495**

Production correctly locks all six shared arrays. However, `readonly_lock_verified` comes from attempting a write to an unrelated 4×4 array. Removing the production locks would leave that specific test passing.

### LOW — L2. Undefined single-observation uncertainty is reported as zero

**S:2283–2302**

`_stats_with_t_ci_and_loo([3.0])` returns a 95% interval and LOO range of `[3.0, 3.0]`. Neither estimator is defined for one observation. This does not affect the supplied archive, whose statistical groups all have four or eight observations.

## 2. Independent data reconciliation

I independently parsed the JSON, reconstructed state keys and digest objects, regenerated deterministic initial coordinates, compared upstream amplitudes, and recalculated the statistical summaries using separate standard-library arithmetic.

| Check | Result |
|---|---|
| Results payload SHA-256 | PASS |
| Manifest payload SHA-256 | PASS |
| Script and engine SHA-256 | PASS |
| Upstream payload and committed Git blob | PASS |
| All 288 anchored state records, including 864 component digests | PASS |
| All 16 adjacent-resolution prefix comparisons | Exact |
| Fractional coordinate digests across columns | Exact |
| Maximum coordinate multiplication/division roundtrip error | `1.1102230246251565e-16` |
| All 288 flip-count records and reference face counts | PASS |
| All 6,912 signed E identities | Exact |
| Total Z identities | Exact |
| Maximum total E addition residual | `2.8189256484623115e-18` |
| All 384 scalar-only/full overlapping values | Exact |
| All 864 preparation decompositions | PASS |
| All 6,666 statistical summaries | PASS |
| Regenerated stdout | Byte-for-byte identical |
| AST Assert nodes, both files | 0 |
| Direct RNG imports/calls, both files | 0 |

The maximum absolute difference across 77,136 independently compared aggregation values was `5.684341886080802e-14`.

### Verified hashes

| Artifact | SHA-256 |
|---|---|
| Results payload | `4ed5725ad5e27b120b01a30a8b6249058a3e1718c7545c437714c1123a08d996` |
| Manifest payload | `bfede11ebb2cdbb85a65814489d0df005cdb094d6dde2a154d41d333dc67cfc9` |
| Script | `3f1744b9e7326f8b8f2540982a5888a950bae10f8ee3c0cc54a8cafb76b05a52` |
| Engine | `6f2e0d91f6d25a668f5b5305a8d42504a506395ea95346611ed10dd74511d5b5` |
| Probe 58H-2A payload | `5090f84db311b74f3e1ae18c5a10878f12353a1f2555f9e39f671bb8eb73e508` |

Evidence is at R:434640–434721, M:2–8999, A:151270–352662 and O:1–10.

**NOTE — N=144 parity is numerical, not bitwise.** Of 3,072 two-twist amplitude comparisons, 2,038 differed at floating-point precision, with maximum difference `8.500145032286355e-17`. All 512 scalar comparisons were exactly equal. Every N=144 fixed/scaled branch pair was exactly equal.

## 3. Physics and mathematical assessment

### Continuum references

**S:225–727; R:433657–434344; P:209–211**

The K0 derivatives, divided differences, minimal paired cancellation, scalar diamagnetic and paramagnetic terms, and VR2 Wilson coefficient are consistent on inspection. The Fourier-block SVD check calls the production fiber kernel for its analytic comparison.

The independently reconstructed slopes from stored continuum amplitudes agree with the frozen Delta values.

| N | Scaled \(\ell_W\) | Smooth Delta | Frozen Delta |
|---:|---:|---:|---:|
| 144 | 0.65 | -3.4837938732999705 | -3.483794 |
| 288 | 0.5658578661424807 | -1.1948782946044907 | -1.194878 |
| 576 | 0.49260788411587936 | +0.5339822447733691 | +0.533982 |

All 12 stored Fourier relative errors independently reconcile. Their maximum is `1.7393888429831838e-09`.

**NOTE — Direct-sum precision requires qualification.** The high-cutoff direct-sum normalization check uses \(a=1.5\). At production \(a=0.60\), the stored scalar and total relative discrepancies are respectively `0.000490954748889904` and `3.425523307272644e-06`. The finite direct sum supports normalization at those tolerances.

### Hessian, rotation and finite differences

**S:1109–1245, 1382–1472, 1517–1856; E:216–252, 974–989, 1059–1096**

The production Hessian correctly allocates fresh Hamiltonians and includes the \(2B_1B_1\) and \(2H_1^\dagger H_1\) second-derivative contributions. The quarter-turn has determinant +1 and produces the required polarization exchange and signed-E negation.

Independent reconciliation of archived control extrema gives:

| Control | Archived maximum or minimum |
|---|---:|
| Branch order, separate calls, scalar branch differences | `0.0` |
| Deliberate aliasing discrepancy | `0.014595099226565392` |
| Axis-swap Z error | `6.461844948013606e-17` |
| Axis-swap E negation error | `6.82505267579625e-17` |
| Analytic versus FD | `3.5846889692714434e-12` |
| FD step absolute difference | `1.7304830311759556e-11` |
| FD step relative difference | `8.630714065509294e-08` |
| Pure-gauge FD maximum | `5.678328178030749e-12` |
| Broken-midpoint analytic minimum | `4.7490759115956585e-06` |
| Gamma evenness | `5.551115123125783e-17` |

**NOTE — Coverage is narrower than a blanket both-branch claim.** N=144 C3 evaluates fixed only, where the branch parameters coincide. Four N=288 off-diagonal cases omit FD gauge and evenness. Evenness checks use the total K0 action. The archive contains 12 analytic/FD cases and eight FD-gauge/evenness cases (R:434430–434635).

### Preparation decomposition and statistics

**S:2306–2369, 2511–2739; R:3–140080**

The symmetric decomposition is algebraically correct. Independent reconstruction confirmed \(S_{\rm fixed}=(S_++S_-)/2\), all three signed terms, and twist subtraction. The maximum stored identity residual is `2.6645352591003757e-15`.

Per-seed slopes, pooled-amplitude estimates, paired endpoint differences, Student-t intervals, LOO ranges and archived/fresh splits reconcile. The smallest screen total Z was `0.0028257330133380477`, comfortably above `1e-12`.

**The channel disagreements are scientifically material.** At fixed N=576, unstrained fresh preparation, the `111` scalar amplitude reaches `−8.812366162735518%` of its smooth reference while the fermion reaches `338.2755047325456%` (R:94416–94436). At fixed N=288, the two zero-readout offset contributions are `−0.9538548011477025` and `−1.0883705268893968`, leaving a Delta contribution of only `−0.1345157257416944` (R:47309, 48132, 48955).

The JSON preserves these disagreements. The headline Delta alone obscures their magnitude. The screen does not establish continuum convergence of the individual channels.

## 4. Adversarial tests and execution limitation

The required guarded live replay was **blocked**. The read-only sandbox denied the guard's lock at `scripts/s11c_guarded_run.py:475`. Automatic approval review rejected the escalated execution requests with `approval request failed`. I respected the repository prohibition on unguarded numerical launches.

For offline validator unit tests, I substituted the original saved continuum as the reference fixture while exercising the validator, aggregation and CLI dispatch in memory. The following results therefore establish software behavior without independently regenerating the numerical continuum.

| Mutation | Observed outcome |
|---|---|
| Numeric NaN | Rejected |
| Quoted NaN | **Accepted** |
| 1% smooth Delta alteration | Rejected |
| Tiny Fourier jitter | Accepted |
| Inconsistent Fourier residual | **Accepted** |
| Empty Fourier cases | Rejected |
| Sampled N=288 swap, original manifest | Rejected |
| Unsampled N=288 swap, original manifest | Rejected |
| Either swap with regenerated manifest, replay disabled | Accepted |
| Malformed preparation rows | **Uncaught exception** |

The separate original manifest successfully detects both swaps. Its protection depends on retaining an independently trusted copy.

A pre-existing guarded validation record at `_scratch/s11c/p58h2b_local_val/stdout:1–31` reports 13 live state replays, a full Lloyd chain, and successful sampled and unsampled swap tests. Its maximum reported optical difference is `3.0531133177191805e-16`. This is corroborating evidence. I could not independently execute the requested live replay, regenerate face sets, or rerun the continuum eigensystems.

## 5. Provenance and disposition

The inspected checkout is `846342ee7`. The upstream archive matches `c9c9238e1`, and the engine matches `ecb2b535b`. The new driver and three 58H-2B outputs are untracked. Section 7.7 is a working-tree addition to the plan. Consequently, the inspected hashes establish local consistency, while a committed frozen provenance anchor remains outstanding.

The archived arithmetic is coherent. Clearance requires resolving H1–H3, the substantive MEDIUM findings, and completing an independent guarded replay.

VERDICT: UNRESOLVED