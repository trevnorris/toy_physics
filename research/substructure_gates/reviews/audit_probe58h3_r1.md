# Probe 58H-3 independent audit

**VERDICT: NOT CLEARED for unconditional acceptance of `probe58h3_v1`.**  
**SCOPED CLEAR for the archived scientific results, operator algebra, and reported sign replication.**

I found no numerical contradiction in the supplied results. I reproduced three HIGH-severity validator defects that permit scientifically inconsistent archives to pass validation.

The audit was read-only. No repository files were modified, and no commits were made.

## 1. Findings

Line numbers below refer to the driver at `research/substructure_gates/utils/probe_3d_stage3_s02_p58h3_operator_intervention.py`.

For the negative tests, I altered independent in-memory copies, recomputed the payload digest, and regenerated the manifest using `derive_anchored_manifest`, following the driver's own tamper-suite methodology.

| ID | Severity | Driver lines | Finding and reproduction |
|---|---|---|---|
| H1 | **HIGH** | 2660–2690, 2848–2865, 2931–2946, 3170–3232 | **State identity is insufficiently bound.** I copied the Stage 2 `p58_vision_s0:fresh_box_32:001` record into its `111` slot, changing only `state_key`. Validation returned `True, []`. I also exchanged pilot and withheld Stage 1 records while preserving their original keys and coordinate digests. Accepted. Replay selects inputs using mutable record metadata, preserving this vulnerability. |
| H2 | **HIGH** | 2875–2930, 2494–2521 | **Indefinite spectra and decomposition consistency are incompletely validated.** Setting scaled `K_Cs` to `lambda_min=-1`, `positive_definite=False`, `INDEFINITE_FAILED_DIAGNOSTIC`, and `Z_0=None` passed with finite polarization responses, zero nonpositive count, and a stale positive decomposition. Separately, changing `Z0_plus_Sigma` to `99` passed, allowing a false Full value in rendered stdout. |
| H3 | **HIGH** | 2998–3104 | **Control coverage can be bypassed.** Setting every C3 and C4 `positive_definite` field to `null`, all broken-midpoint responses to zero, pure-gauge responses to one, and rotation errors to one passed validation. C2 also accepted `pol=77` and `lambda_min=-3` on a positive row. |
| M1 | **MEDIUM** | 2607–2631, 2763–2815, 3105–3145 | **Incomplete scientific-field verification.** A continuum polarization response changed to `77`, duplicated withheld-group seed labels, a Stage 1 negative eigenvalue, and an ordered `Cs0_max_abs=5` each survived validation. |
| M2 | **MEDIUM** | 627–629, 1738–1753 | **Nonfinite protection is incomplete.** Injecting an FD eigenspectrum `[1.0, +Inf]` returned `positive_definite=True`, `Z_fd=0.0`, and zero evenness error. The Bessel function suppresses the infinite mode. The bare `min` at line 1753 also bypasses `_safe_min`. |
| M3 | **MEDIUM** | 2571–2582, 3148–3149, 3259–3321 | **Provenance claims exceed validation coverage.** Offline validation accepted a nonexistent engine path. A replay-control fixture without a manifest reported `unsampled_rejected_by_manifest=True`. Full replay also labels an already sampled state as unsampled. |
| M4 | **MEDIUM** | 3554–3589, 3604–3617, 3658–3670, 2971–2979 | **Failed-gate archives cannot validate normally.** A failed withheld gate correctly skips Stage 2, but consequently generates failed C1/C5 controls that the validator unconditionally rejects. |

**Important qualification:** The original, unchanged manifest rejected my rehashed duplicate-twist mutation. These findings establish weaknesses in semantic validation and provenance enforcement. They provide no evidence that the supplied archive was altered.

## 2. Mathematical and physical verification

| Area | Severity | Independent result |
|---|---|---|
| Smooth continuum | NONE | Independent momentum-space evaluation of all 24 orbital and 24 Full polarization values agreed within `3.469446951953614e-18` and `4.336808689942018e-18`, respectively. |
| Discrete operators | NONE | Verified Wilson normalization, commutator signs, anti-Hermiticity, conjugation, Peierls phases, derivative product rules, and scalar/spinor multiplicities. |
| Spectral Hessian | NONE | Verified contact and divided-difference mixing terms, degenerate limit, and Richardson normalization. Direct complex-matrix tests of both `zgemm` helpers produced zero difference. |
| Positivity | NONE for archived results | All 160 Stage 2 operator records were positive. Minimum recorded eigenvalue was `0.6285125606945485`. |
| Ordered \(D_5\) | NONE | Independent Bloch evaluation covering both polarizations and all nine operators agreed within `1.249000902703301e-16`. |

The implemented decomposition is correct:

\[
W=m+\frac{r_W\ell_W^3}{4}B^2,\qquad
Q=(K+W^2)\otimes I_4+C_s+C_W,
\]

\[
C_s=-\sum_{\mu<\nu}[D_\mu,D_\nu]\otimes\Gamma_\mu\Gamma_\nu,
\qquad
C_W=\sum_\mu[W,D_\mu]\otimes\Gamma_\mu.
\]

The driver and engine use different, equivalent Clifford representations. Both satisfy the Hermitian Euclidean Clifford algebra exactly and have five-gamma product \(-I_4\).

The driver does not clamp eigenvalues in its active spectral calculation. The pinned engine contains clamping in its separate optical evaluation path, which this driver does not invoke.

Relevant source lines:

- Driver 136–160, 486–714, 832–941, 968–1167, 1170–1446, 1537–1716.
- `research/substructure_gates/utils/probe58_optics_engine.py` lines 105–135, 638–812, 947–989, 1059–1096.

## 3. Controls and scientific results

All archived control summaries reconciled with their underlying records.

| Control | Verified result |
|---|---|
| C1 | Maximum split error `4.547473512562219e-13`; Hermiticity error `0.0`. |
| C2 | 45/45 positive cases; maximum analytical–FD difference `6.26434537923104e-12`. |
| C3 | 18/18 cases; maximum pure-gauge response `9.71445146547012e-17`; minimum broken response `1.1197056851326714e-06`. |
| C4 | Proper quarter-turn confirmed; maximum swap error `1.6479873021779667e-17`. |
| C5 | Maximum ordered nonadditivity `6.461844948013606e-17` for K and `3.3176586478056436e-17` for B. |

Ordered additivity follows from zero-field commutativity and spin-trace orthogonality of the scalar, vector, and bivector perturbations. The residuals are consistent with roundoff. C3 supplies the explicit physical MUST-FAIL test. The other controls do not each implement their own paired physical negative control.

**Stage 1.** Independently reconciled all 48 meshes, eight deterministic raw coordinate sets, 24 distinct fresh preparations, 384 boson comparisons, 384 archived VR2 comparisons, and 192 signed slopes. Both withheld pairs passed **8/8** separately. Perturbing either withheld pair closed the gate. Perturbing pilot or confirmation data alone left it open.

**Stage 2.** All 320 decomposition fields and 80 cross-base fields reconciled exactly. All 64 scalar endpoint comparisons against Stage 1 matched exactly. Maximum Full disagreement against 58H-2B was `8.326672684688674e-17`.

**Scientific conclusion.** The scaled-fresh sign reversal survives the scalar-size K intervention across all eight seeds. Replacing K with B restores the smooth scaled signs. Fixed B still misses the smooth orbital signs. Disordered nonadditivity is positive in every tested branch and twist. These conclusions apply to the specified finite meshes and preparations.

## 4. Archive and execution provenance

All independently computed payload digests matched.

| Artifact | SHA-256 prefix |
|---|---|
| Driver | `dd00889eb6a9b588` |
| Engine | `6f2e0d91f6d25a66` |
| Results payload | `781c73352797b7e6` |
| Manifest payload | `c95e30f10dc98ee9` |
| Upstream results payload | `af71e4993e3f503e` |
| Upstream manifest payload | `23271a925930c07a` |

All 58 manifest state anchors reconciled. The rendered stdout matched the saved 90-line summary byte for byte. Both Python sources contain zero AST `Assert` nodes and zero direct RNG calls.

Malformed JSON, null documents, explicitly supplied null manifests, and tested NaN/Inf tokens produced structured rejection with exit code 2. The 16 archived tamper outcomes matched an in-memory rerun using cached references.

Both guarded receipts report exit code 0, verified limits, and zero stderr bytes. The saved stratified replay covers four Stage 1 and three Stage 2 records with zero reported response differences.

### Evidence locations

All paths below are relative to the repository root.

| File | Lines |
|---|---|
| `research/substructure_gates/results/probe58h3_operator_intervention_results.json` | 3–206, 208–1241, 7974–7979, 8925–8930, 10183–10190, 17681–22724 |
| `research/substructure_gates/results/probe58h3_operator_intervention_manifest.json` | 3–62, 544–649 |
| `research/substructure_gates/results/probe58h3_operator_intervention_stdout.txt` | 1–90 |
| `research/substructure_gates/results/probe58h2b_resolution_screen_results.json` | 279890–431508, 431665–432081, 432500–432581 |
| `research/substructure_gates/results/probe58h2b_resolution_screen_manifest.json` | 3–67, 6020–8999 |
| `research/substructure_gates/PROBE58_OPTICAL_AND_S02_PLAN.md` | 213–230 |
| `_scratch/s11c/p58h3_v1_runB/outcome.json` | 1–13 |
| `_scratch/s11c/p58h3_v1_valB/outcome.json` | 1–13 |
| `_scratch/s11c/p58h3_v1_valB/stdout` | 1–156 |

The checked-out HEAD is `312621b334488d120530d501b13df37832db57e2`. The upstream archives and engine match that commit. The H-3 artifacts and Section 7.9 are workspace additions.

**Audit limitation:** I independently evaluated the analytical continuum and ordered Bloch expressions, inspected the finite-field implementation, and reconciled the archived measurements. I did not launch another production eigensolver run or full physical replay. Replay-control negative tests used in-memory fixtures.

## Final disposition

- **Scientific results — SCOPED CLEAR.**
- **Archive consistency and supplied execution receipts — SCOPED CLEAR.**
- **Validator hardening and unconditional acceptance — NOT CLEARED.**

The priority corrections are canonical state-identity enforcement, complete positivity/decomposition validation, and mandatory per-case control verification. The existing scientific results remain supported by the evidence inspected.