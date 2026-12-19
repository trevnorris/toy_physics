# Probe 58H-2B — Independent R2 audit

**The fresh archive reconciles, but substantive validator defects remain.** All eleven original R1 examples have been addressed. Additional negative controls exposed two HIGH and three MEDIUM findings, including an accepted mutation that changes a statistical conclusion.

The audit was read-only. No files, commits, or running jobs were changed.

## 1. Findings

Line references use these exact paths.

| ID | File |
|---|---|
| S | `research/substructure_gates/utils/probe_3d_stage3_s02_p58h2b_resolution_screen.py` |
| E | `research/substructure_gates/utils/probe58_optics_engine.py` |
| R | `research/substructure_gates/results/probe58h2b_resolution_screen_results.json` |
| M | `research/substructure_gates/results/probe58h2b_resolution_screen_manifest.json` |
| O | `research/substructure_gates/results/probe58h2b_resolution_screen_stdout.txt` |
| A | `research/substructure_gates/results/probe58h2a_strain_history_diagnostic_results.json` |
| P | `research/substructure_gates/PROBE58_OPTICAL_AND_S02_PLAN.md` |
| R1 | `research/substructure_gates/reviews/audit_probe58h2b_r1.md` |

### HIGH — H1. Distinct seed labels can conceal duplicated observations

**S:2424–2442, 3106–3167, 3426–3480, 3815–3824. R:69459–69474, 203673–225446. E:88–102.**

I copied the entire N=288 `fresh_box_32_rows` preparation from `p58_haa_fresh_s1` into `p58_haa_fresh_s2`, retained the distinct seed labels, and regenerated aggregation, payload hash and manifest.

Offline validation returned `True, []`.

The scaled K0 fresh-preparation Delta changed materially.

| Statistic | Original | Duplicated preparation |
|---|---:|---:|
| Mean | 0.3734554595317436 | 0.4628068162643194 |
| 95% CI lower | −0.00656541986932202 | +0.10345126748149902 |
| 95% CI upper | 0.7534763389328092 | 0.8221623650471398 |
| Positive seeds | 7/8 | 8/8 |

The interval changes from crossing zero to excluding it. Neither replay selection includes this N=288 seed.

The original independent manifest rejects the mutation. The validator should additionally detect duplicated prepared-coordinate sets and verify deterministic raw coordinates against their seed. The supplied archive contains 96 distinct coordinate sets.

### HIGH — H2. C3 branch identity and mandatory control evidence remain falsifiable

**S:1601–1621, 1731–1749, 1791–1804, 3710–3813. R:432198–432498.**

Each of these independently rehashed mutations passed offline validation.

- Set every C3 `ell_W` to `0.65`, including the scaled N=288 cases.
- Set every C3 `ell_W` to the string `"NaN"`.
- Remove the broken-midpoint FD measurement from six of eight required gauge cases.
- Move the C1 aliasing discrepancy exclusively onto N=144 cases, removing it from N=288.
- Remove every C1 `n144_coincidence_max_abs_diff` field.
- Change the first C2 swapped face count from `5297` to `1`.
- Set `controls.full_grid_controls=False`.

The accepted C3 mutation can erase evidence that the scaled Wilson operator was checked. Enforce the derived Wilson length and conditional measurement presence on every tuple.

### MEDIUM — M1. Nonfinite continuum diagnostics can disappear before validation

**S:414–417, 608–639, 690–696, 2994–3000. P:211.**

Using in-memory fixtures, I injected floating-point NaNs into the 160-point quadrature outputs, independent direct-sum diagnostics and Nmax=6 fermion comparison, while supplying the archived production amplitudes.

All six affected residuals became `0.0`. The continuum routine returned successfully and archive validation returned `True, []`.

The cause is the use of `max(previous_finite_value, NaN)` before checking the candidate's finiteness. This violates the frozen NaN-before-max requirement. Each operand requires validation before reduction.

### MEDIUM — M2. Impossible geometry and unchecked numeric diagnostics still pass

**S:3426–3444, 3458–3480, 3508–3550, 3562–3584, 3619–3641. E:783–797.**

Accepted mutations included:

- `fermion_slope_tensor_err=-2`.
- `nonmin_faces=999999`.
- `frac_roundtrip_err="NaN"`.
- `scalar_s0_all8.max_diff_vs_full_001_111="NaN"`.
- An N=576 raw fractional coordinate equal to `2`, with corresponding coordinate digests updated.
- An incorrect flip `ref_label`.

Several error fields have only upper-bound checks. Raw coordinates need range and deterministic seed checks, and diagnostic fields need explicit type, domain and consistency checks.

### MEDIUM — M3. A supplied null manifest silently disables anchoring

**S:3292–3312, 3938–3968, 4448–4462.**

I passed the H1 mutated document through the in-memory CLI with `--manifest` resolving to JSON `null` and `--replay-mode none`.

The CLI reported `valid: true` and exited `0`. The original manifest rejects the same document.

Explicitly supplied manifests must be validated as documents before dispatch. JSON `null` currently takes the optional-manifest path.

### LOW — L1. Malformed input still escapes the optional tamper-suite CLI

**S:3981–3984, 4464–4473.**

Reproduced directly:

```bash
printf '{}' | python3 -B -W error "$S" \
  --validate-only /dev/stdin --manifest "$M" \
  --replay-mode none --run-tamper-suite
```

The command raises `KeyError: 'payload'` and exits `1`. The suite runs even after initial validation fails.

### LOW — L2. Version and regulator labels need clarification

**S:3, 85, 2490–2499, 2546–2551. P:209. R:20048–20056.**

The driver docstring and §7.7 still identify `probe58h2b_v1`. The archive and executable identify v2.

The log-regulator amplitude summaries also retain K0 `smooth_Z0`, `smooth_vr2_Z0` and `minimal_Z0` reference values. Their percentages are correctly null. Explicit K0 labeling or null references would remove the remaining ambiguity.

## 2. R1 closure matrix

I independently exercised the original defects using in-memory fixtures with regenerated hashes and manifests where applicable.

| R1 finding | R2 result | Evidence |
|---|---|---|
| H1 duplicate seed IDs | Rejected, including regenerated aggregation | S:3285–3288, 4170–4173 |
| H2 omitted controls and false child status | Rejected for C1, C2 and C3 | S:3674–3813 |
| H3 quoted NaN in original control and optical fields | Rejected | S:153–170, 3590–3610, 3778–3785 |
| M1 manifest headers, protocol, strain, steps, box and coordinate digest | Rejected | S:3268–3312, 3456–3468, 3492–3509 |
| M2 positive tensor error, negative face count, missing flip, inconsistent scalar `010` | Rejected individually | S:3511–3641 |
| M3 log discrepancy contamination | Original discrepancy removed | S:2521–2529, 2584–2594, 2630–2640 |
| M4 malformed rows and `/dev/null` | Structured rejection, CLI exit `2` | S:3205–3216, 3446–3449, 4442–4447 |
| M5 inconsistent Fourier amplitudes and maximum | Rejected, consistent tiny jitter accepted | S:3353–3377 |
| M6 missing upstream archive and false parity status | Rejected individually | S:3652–3672 |
| L1 production array locks | All six verified | S:1210–1247, 1563–1566 |
| L2 singleton uncertainty | SD, SE, CI and LOO all `None` | S:2331–2355 |

For L1, I exercised the production lock code with a stub spectrum and independently removed each of the six lock statements. Every removal raised the corresponding `ArithmeticError`.

The original reproductions are closed. The broader guarantees remain incomplete as documented above.

## 3. Independent archive reconciliation

**R:3–432582. M:2–8999. A:151270–352662. O:1–64.**

All independently reconstructed digests match.

| Artifact | Verified SHA-256 |
|---|---|
| Results payload | `af71e4993e3f503ebc3d2169d9acacd0b6f00c9e738800901ccc66954fbbc97f` |
| Manifest payload | `23271a925930c07a14cbd20a66db0414661410ec91a0698072c7a16c02e6fb60` |
| Driver | `f8ae7522264e0e5bd5b80c2362522c8e6673c50605810e891f1d9e2b778b2eb2` |
| Engine | `6f2e0d91f6d25a668f5b5305a8d42504a506395ea95346611ed10dd74511d5b5` |
| Upstream 58H-2A payload | `5090f84db311b74f3e1ae18c5a10878f12353a1f2555f9e39f671bb8eb73e508` |

| Independent check | Result |
|---|---|
| Anchored states and component digests | 288/288 and 864/864 |
| Deterministic raw coordinates | Exact for all 24 seed-resolution combinations |
| Adjacent-resolution prefixes | 16/16 exact |
| Maximum column roundtrip error | `1.1102230246251565e-16` |
| Flip arithmetic and reference face counts | 288/288 |
| Geometry audit records | 288/288 |
| Signed E identities | 6,912/6,912 exact |
| Total Z addition identities | 4,608/4,608 exact |
| Maximum total E addition residual | `2.8189256484623115e-18` |
| Scalar-only/full overlap | 384/384 exact |
| Three-term decompositions | 864/864 |
| Statistical summaries | 6,666/6,666 |
| Independently compared floating-point aggregation fields | 73,104 |
| Maximum aggregation difference | `5.684341886080802e-14` |
| Maximum stored decomposition residual | `2.6645352591003757e-15` |
| Regenerated stdout | All 8,391 bytes identical |
| AST Assert nodes and direct RNG imports/calls | Zero in both files |

The 6,666 statistical records comprise 3,984 four-observation summaries, 2,322 eight-observation summaries and 360 empty summaries for unavailable continuum comparisons. Student-t intervals, leave-one-out ranges, pooled estimators, seed splits and paired endpoint differences reconcile.

**NOTE — N=144 parity is numerical.** All 3,584 upstream comparisons pass. Of 3,072 screen amplitudes, 2,038 differ at floating-point precision, with maximum `8.500145032286355e-17`. All 512 scalar comparisons and all N=144 fixed/scaled pairs are exact.

**NOTE — Geometry evidence.** Maximum fermion and scalar slope-tensor errors are both `8.881784197001252e-16`. Maximum flux-balance error is `1.1679810171589e-14`. I independently checked coordinate-derived structure factors, volume-CV identities, directional ratios, conservation bounds and flip accounting. Fresh face-set reconstruction remains outside this read-only audit.

## 4. Physics and scope

**S:264–477, 676–741, 1204–1295, 1476–1493, 2358–2421. E:216–252, 974–989, 1059–1096.**

The regulator derivatives, Wilson coefficient, Hessian second-derivative terms, polarization exchange, signed-E convention and symmetric decomposition remain consistent on inspection.

All twelve Fourier residuals reconcile with their stored amplitudes. Their maximum is `1.7393888429831838e-09`.

| N | Scaled \(\ell_W\) | Reconstructed smooth Delta |
|---:|---:|---:|
| 144 | 0.65 | −3.4837938732999705 |
| 288 | 0.5658578661424807 | −1.1948782946044907 |
| 576 | 0.49260788411587936 | +0.5339822447733691 |

The production-cutoff direct-sum qualifications remain `0.000490954748889904` for the scalar and `3.425523307272644e-06` for the total (R:431512–431513).

### Channel disagreements are preserved

- **Slopes.** Fixed-branch fresh-preparation RMS discrepancy decreases from `7.0094` to `2.5552`. Scaled-branch fresh RMS decreases to `0.7937` at N=288 and rises to `2.8777` at N=576 (O:21, 31, 43, 48).
- **Scalar versus fermion amplitudes.** Fixed-branch fresh `111` scalar recovery improves from `−29.786423116473756%` to `−8.812366162735518%`, while fermion recovery grows from `263.242406735058%` to `338.2755047325456%` (R:10079–10099, 51840, 93561–93581).
- **Preparation cancellation.** At fixed N=288, individual zero-readout offsets of `−0.9538548011477025` and `−1.0883705268893968` leave Delta `−0.1345157257416944` (R:46882, 47705, 48528).
- **Secondary regulator.** All six log branches carry `no_log_continuum_ref`. Per-seed and pooled errors are null. The scaled N=576 fresh log Delta remains `−5.400803046912865` (R:114030, 121444–121463).

These results support a static Euclidean resolution and preparation screen. They do not establish individual-channel continuum convergence, a physical Lloyd timescale, propagating light, elongated-box scaling, confinement, or two-mouth 0PN free fall (S:43–48, P:210–211).

## 5. Guarded validation and provenance

| Receipt | Verified evidence |
|---|---|
| `_scratch/s11c/p58h2b_v2_local_val/outcome.json:1–13` | Exit `0`, limits verified, zero stderr |
| `_scratch/s11c/p58h2b_v2_local_val/stdout:1–149` | 13/288 states, full Lloyd chain, maximum optical difference `3.0531133177191805e-16`, all 16 tamper tests passed |
| `_scratch/p58h2b_gcp/out_v2/probe58h2b_vm_full_endpoints_validation.json:1–149` | 200/288 states, all 192 endpoints, eight intermediate states, zero reported replay differences, all 16 tamper tests passed |

Both receipts report successful sampled and unsampled swap controls. I independently reproduced original-manifest rejection of both swap types.

The VM replay leaves 88 intermediate states outside its coverage. Neither receipt embeds the archive SHA-256. I inspected the existing receipts as requested, without launching an unguarded eigensolver. Offline validator fixtures used the saved continuum, and the statistical reconciliation used separate standard-library arithmetic.

**Provenance.** HEAD is `846342ee7ee94a6f2f4bdf88cb6defeca670b427`. The upstream archive matches `c9c9238e1`, and the engine matches `ecb2b535b`. The driver, three outputs and R1 report remain untracked. Section 7.7 is a working-tree modification.

**Disposition.** The archived numerical results reconcile independently. The accepted pseudoreplication, incomplete control enforcement, nonfinite diagnostic suppression and manifest bypass prevent clearance.

VERDICT: UNRESOLVED