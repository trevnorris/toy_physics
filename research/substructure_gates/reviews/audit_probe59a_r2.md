# Probe 59A v2 — Independent R2 audit

**Overall verdict — NOT CLEARED for unconditional acceptance.**

The archived calculations support three conditional local slab and chiral survivors. The principal R1 operator corrections are sound. However, the standalone validator still accepts materially falsified scientific records, including a failed candidate promoted to survivor.

| Audit axis | R2 verdict |
|---|---|
| 1. Microscopic operator algebra | **SCOPED CLEAR** |
| 2. Wall mechanics and excitations | **SCOPED CLEAR** |
| 3. Controls and determinism | **SCOPED CLEAR** |
| 4. Archive validator | **NOT CLEARED** |
| 5. Execution receipts and hygiene | **CLEAR** for the inspected receipts |

**R2 findings — 0 CRITICAL, 2 HIGH, 6 MEDIUM, 3 LOW.**

## 1. Audit scope and evidence

I inspected the complete 4,118-line driver, R1 report, archived results, manifest, rendered summary, and all three execution receipt directories.

I independently performed archive arithmetic, orbit multiplicity checks, AST inspection, digest reconstruction, offline validation, mutation testing, and replay-comparator testing using runB as the independent fresh-record fixture.

**Verification limitation.** The sandbox denied access to the systemd user manager. Automatic approval failed for the guarded independent momentum-space EM calculation without providing a further reason. I preserved the repository's prohibition on unguarded numerical jobs. Consequently, the EM numerical cross-check uses R1's independently calculated momentum-space values. I did not independently rerun production, diagonalize fresh slab operators, or repeat the full numerical replay.

All mutations were confined to disposable memory. No repository files were edited, staged, or committed.

Evidence abbreviations below refer to the supplied files.

| Reference | File |
|---|---|
| D | `research/substructure_gates/utils/probe_3d_stage3_frontierA_p59a_discrete_grain_wall_mechanisms.py` |
| R | `research/substructure_gates/results/probe59a_discrete_grain_wall_mechanisms_results.json` |
| M | Corresponding `*_manifest.json` |
| S | Corresponding `*_stdout.txt` |
| R1 | `research/substructure_gates/reviews/audit_probe59a_r1.md` |
| V | `_scratch/s11c/p59a_v2b_valFull/stdout` |

## 2. Disposition of every R1 finding

| R1 | Classification | Independent R2 evidence |
|---|---|---|
| H1 | **PARTIALLY RESOLVED** | Both 48-layer traces now have interior minima. The paired reversal is fixed. The asymmetric local minimum still changes under cropping, and determinant convergence remains unestablished. D2113–2179, R260–324, 824–888. |
| H2 | **PARTIALLY RESOLVED** | All twelve preparations declare `neutral_bare_stencil="hop1"`. W2, longitudinal W3 and Manton agree. Transverse dispersion still uses \(k^2\) instead of the literal lattice symbol. D611–614, 1269–1282, 1606–1613. |
| H3 | **RESOLVED** | Both original skipped-execution attacks are rejected. Mandatory execution flags and explicit verdict guards work. D2297–2313, 3070–3085, 3242–3248, 3503–3509. A distinct measurement-forgery attack remains. |
| H4 | **PARTIALLY RESOLVED** | Direct `g_odd=99` and complete W1–W4 transplantation are rejected. W2/W3 transplantation, suppressed minima and incomplete replay coverage remain reproducible. D3122–3198, 3608–3648. |
| H5 | **PARTIALLY RESOLVED** | Mode-zero projection and zero-momentum normalization are implemented correctly. Projected opposite loading still contains higher modes. Section 139 reproduction remains unsupported. D1623–1690, R390–432, 954–996. |
| M1 | **PARTIALLY RESOLVED** | Constrained residuals and both extraction distances are archived. The equilibrium prediction still uses a different derivative convention from the measured force, and branch continuity remains open. D1495–1573. |
| M2 | **RESOLVED** | Physical classifications now explicitly describe finite-distance behavior. All 132 reconstructible Green-function decay ratios agree exactly. D1820–1846. |
| M3 | **RESOLVED** | A3a correctly distinguishes positive definiteness from softening and is rejected for negative wall tension. R1465, 1511–1534, 1558. |
| M4 | **RESOLVED** | Direct Kaplan-sector SVD, stencil-specific thresholds, bulk gaps and anticommuting-doublet interpretation are corrected. All 30 archived bulk gaps agree with independent analytic endpoint calculations. D919–1073. |
| M5 | **RESOLVED** within the perturbative diagnostic scope | W4 explicitly separates chiral acceptance from the homogeneous EM measurements. Photon localization remains untested. D2218–2248, 2314–2315. |
| M6 | **PARTIALLY RESOLVED** | All 27 built-in tests reproduce successfully. Independent mutations demonstrate remaining schema, reconciliation and coercion failures. D2840–3715. |
| L1 | **RESOLVED** | Direct tests confirmed rejection of paired periodic \(N=4\), odd EM grids and undersized paired EM grids. D755–758, 1096–1099. |
| L2 | **PARTIALLY RESOLVED** | Runtime versions, early thread defaults and stdout reconciliation are present. CRLF-modified stdout passes the CLI, and numerical provenance remains incomplete. D56–65, 3980–3984, 4057–4060. |
| L3 | **PARTIALLY RESOLVED** | Candidate count, third-singular-value naming and MF2 tension flag are fixed. Obsolete extraction descriptions and conflicting tamper-suite counts remain. D1399–1413, 3724. |

**R1 totals — 6 RESOLVED, 8 PARTIALLY RESOLVED, 0 UNRESOLVED.**

## 3. R2 findings by severity

### CRITICAL

None established. The inspected archived measurements and receipts show no evidence of fundamental operator failure or corruption.

### HIGH

#### R2-H1 — A failed chiral candidate can still be promoted to survivor

**D3524–3555, 3590–3593, 3621–3624. R2074–2098, 2122–2143.**

The authentic `A3b_samesign` Kaplan record contains:

- \(E_0=0.17019499641858785\)
- `localized_bound_mode=true`
- `chirality_expectation=1.0`
- `n_open_edge_zero_modes=0`

I changed only the following scientific fields and dependent verdict.

```python
kap["E0"] = 0.0
kap["lowest_6_sector_singular_values"][0] = 0.0
w4["passed_W4_chiral"] = True
w4["topological_chiral_zero_mode_trapped"] = True
rec["verdict"] = "LOCAL_SLAB_AND_CHIRAL_SURVIVOR_EM_NONCONFINING"
```

I regenerated both canonical digests, the manifest and stdout.

| Validation route | Observed result |
|---|---|
| Unchanged payload digest | Rejected |
| Regenerated payload digest, original manifest | Rejected |
| Regenerated manifest and stdout, offline | **Accepted** |
| Stratified replay with runB fixture | **Accepted**, maximum difference `0.0` |
| Full replay with runB fixture | Rejected, maximum difference `0.17019499641858785` |

The validator accepts the promotion despite the unchanged nonzero `E0_over_bulk_gap`, same-sign boundary masses and absent edge partner.

I also successfully transplanted the complete positive-biharmonic W4 record into the same-sign preparation, removing its EM record.

**Required correction:** Reconcile the signed bulk topology, Kaplan coupling, both sectors, edge count, spectrum, gap ratios and candidate-specific boundary conditions. Require full replay or an independently trusted manifest for scientific certification.

#### R2-H2 — Offline binding can be bypassed by suppressing W1 measurements or transplanting downstream gates

**D3113–3198, 3200–3240, 3253–3482.**

The validator evaluates \(V_{\rm 1L}\) only for supplied minima. The equal-pressure condition is checked only when `has_three_phases` is true.

I successfully submitted:

- `A1_stiff_paired_same_c.params.g_odd=99`, accompanied by an empty minima array, zero count and false W1 flags.
- The complete asymmetric W3 record transplanted into the paired survivor.
- The complete asymmetric W2 record transplanted into the paired survivor.
- An asymmetric survivor with `d2V_M=-42`, retaining its original positive minimum curvature inside `minima[1]`.

All four passed offline validation with regenerated manifests and stdout.

The first also passed the stratified comparator because that preparation is unsampled.

**Required correction:** Bind solved parameters independently of the reported minima count, reconcile all duplicated W1 fields, and validate the dependencies connecting W1, W2, W3 and W4.

### MEDIUM

#### R2-M1 — Cropping preserves endpoint barriers but still changes energy ordering

**D22–24, 2154–2159. R272–309, 824–888.**

The driver claims preservation of the 64-layer ordering on both stencils. The asymmetric preparation contradicts that statement.

| Asymmetric \(E(12)-E(10)\) | Recomputed difference |
|---|---:|
| Full local \(N_w=64\) | `+5.840754816605065e-06` |
| Cropped local \(N_w=48\) | `-1.1780639080999356e-05` |
| Exact fixed-profile \(N_w=48\) | `-0.00019210377935419132` |

The barrier safeguard correctly passes under its stated definition. That definition allows a changed interior minimizer.

The paired trace also retains a repulsive central force at \(D=12\), `+0.00017991562730629296`, despite the sampled minimum there.

No stationary nonlocal solution or converged determinant minimum follows.

#### R2-M2 — Manton equilibrium still mixes derivative conventions

**D1532–1558, 2181–2209. R332–383, 896–947.**

Writing the interaction as \(Ae^{-\kappa D}\), the actual two-pitch central-difference force vanishes at

\[
D_{\mathrm{central}}^*
=\frac1\kappa\log
\left(\frac{A\sinh(2\kappa)}{2\Delta V}\right).
\]

The driver instead uses the continuous derivative of the discrete exponential.

| Candidate | Archived prediction | Consistent central-difference prediction |
|---|---:|---:|
| Asymmetric | `11.59097459103303` | `12.05906580931245` |
| Paired | `13.343075887538` | `13.45762843526533` |

Both remain within the 15% gate. The asymmetric \(D=12\) force still has the wrong predicted sign.

Paired extraction at \(D=22\) gives `11.927444623525473`, substantially different from the \(D=24\) prediction.

MF2 retains the R1 constrained-energy jump between \(D=12\) and \(D=14\). Its unconstrained collapse is supported, while its force branch remains inadequately characterized.

#### R2-M3 — Transverse momentum does not literally implement the unified lattice symbol

**D611–614, 1606–1613, 1650–1652.**

The longitudinal action uses

\[
b(q)=4\sin^2(q/2).
\]

The transverse Hessian substitutes \(k_\parallel^2\). At \(k_\parallel=0.8\), these give `0.6065865813056692` and `0.6400000000000001`, respectively.

The calculation is consistent if the reported transverse variable denotes lattice momentum \(\hat k\). That convention needs explicit definition. Otherwise, the finite-momentum results do not represent the claimed exact isotropic nearest-neighbor dispersion.

The positive-definiteness conclusion survives either convention.

#### R2-M4 — Projected opposite compliance is still a multimode response

**D1637–1689. R425–432, 989–996, 1702–1709.**

The projection is correct for removing the zero-momentum lowest eigenvector. Its interpretation as pure breathing is too strong.

| Candidate | Mode-1 weight in projected load | Reconstructed mode-1 fraction of projected \(C(0)\) |
|---|---:|---:|
| Asymmetric | `0.9640347869756787` | `0.9942974997103066` |
| Paired | `0.6323541210797552` | `0.8617048641477777` |
| Positive biharmonic | `0.4379983925618172` | `0.6244424928947597` |

For \(c_4>0\), the transverse Hessian generally changes eigenvectors. Zero-momentum projection does not guarantee orthogonality to the finite-momentum lowest mode.

A3a is particularly revealing. Its together-load mode-zero weight is only `0.0002920622575783779`, making its translation-mode identification unsupported.

#### R2-M5 — Mandatory measurement reconciliation remains incomplete

**D3166–3175, 3212–3239, 3260–3266, 3310–3375, 3493–3501, 3517–3541.**

Additional independently accepted offline mutations included:

| Record | Accepted alteration |
|---|---|
| W2 | Negative replacement Green-function sample without updating decay rates |
| W2 | `phi_mid=true` |
| W3 | Missing left crossing on a surviving slab |
| Breathing | Projected retention `123` |
| Manton | Invented perfect equilibrium prediction and force `100` |
| Manton | Boolean energy with reconciled measured force |
| Exact trace | Replaced \(D=8\) energy with `99` and adjusted its difference |
| Kaplan | Negative minus-sector probability, `y_kaplan=0`, unsorted spectrum |
| EM | Negative evenness error |
| C2 | `A_R=-1e308` |
| Pure one-loop | Deleted exact trace energy from a trial row |

The primary 52-case independent mutation matrix produced **30 accepted altered payloads out of 51 payload mutations** with regenerated manifests. The remaining case was an ignored top-level envelope field.

The original manifest rejected all 51 altered payloads.

#### R2-M6 — Full recursive comparison has overly broad tolerances and exclusions

**D264–320, 3615–3648, 3975–3997.**

Full comparison substantially improves R1 coverage. It correctly catches the material W3/W4 transplants and the false survivor promotion.

Nevertheless, its universal tolerance

\[
10^{-10}\max(1,|x|,|y|)
\]

allows substantial relative alteration of small scientific measurements.

I changed the asymmetric constrained free-gradient maximum from `3.885780586188048e-16` to `9.99e-11`. Full comparator validation accepted it with maximum difference `9.989961142194138e-11`.

Other accepted full-comparator mutations included zeroing the C1 reduction error, deleting `runtime_env`, introducing a new payload-level scientific conclusion and injecting an arbitrary candidate-level `wall_seconds` object.

In the primary mutation matrix, six altered payloads survived full fixture comparison.

Use field-specific tolerances, exact structural schemas and explicit reconciliation of provenance and telemetry.

### LOW

#### R2-L1 — stdout verification is text-normalized

**D3601–3606, 4057–4060.**

I submitted a CRLF-converted copy of S through the actual CLI using an in-memory file.

The CLI returned exit `0`, `valid=true` and `stdout_verified=true`, although its SHA-256 changed.

The API also ignores a supplied invalid `stdout_text` unless `stdout_was_supplied=True`.

#### R2-L2 — Numerical provenance is incomplete

**D56–65, 3980–3984. R2893–2899.**

Python `3.12.3`, NumPy `1.26.4` and SciPy `1.15.3` are recorded. The BLAS/LAPACK implementation and numerical backend configuration are absent. Full replay also accepts deletion of the runtime environment.

#### R2-L3 — Stale descriptions and categorical diagnostic wording remain

**D1399–1413, 1800–1802, 2299–2302, 2518, 3724. S10–11.**

The Manton documentation still describes \(D=16,18\) extraction, while implementation uses \(22,24\). The suite describes 26 cases while executing 27.

The verdicts `REQUIRES_WARP` and `REQUIRES_STIFFNESS` exceed what the static displacement and finite trial-profile scans establish.

## 4. Independent scientific verification

### Axis 1 — Microscopic algebra

The SmoothK0 derivatives, scalar-gap quotient derivatives, contact-plus-bubble neutral Hessian and Wilson/flavor commutator structure are algebraically consistent with the implemented microscopic action.

For the split preparation, the normalized fermionic vertex contains

\[
[\alpha_f(W'_3+W_3)+2y_FW_1]^2
+y_F^2(W'_3-W_3)^2
+(\Delta s_w)^2(\alpha_f^2+y_F^2).
\]

This agrees with D734–740. The anisotropic bond terms retain both shifted contact contributions at D689–698.

I independently enumerated the unsigned momentum tuples and checked every orbit multiplicity.

| Reduction | Orbits | Full multiplicity |
|---|---:|---:|
| \(B_5,\ M=16\) | 792 | 1,048,576 |
| \(B_4,\ M=16\) | 330 | 65,536 |
| \(B_4,\ M=12\) | 126 | 20,736 |
| \(B_3,\ M=12\) | 56 | 1,728 |
| \(B_3,\ M=8\) | 20 | 512 |

All multiplicities satisfy \(2^d d!/\prod_j n_j!\).

The Clifford reduction is valid because the transverse kinetic vector and longitudinal gamma generate two equivalent two-dimensional representations. The homogeneous EM reduction likewise retains two isospectral flavor blocks, with the constant spectator and Yukawa terms contributing scalar squared shifts.

The archived paired \(K(\pi)=1.0194379600889982\) incorporates the corrected nearest-neighbor neutral action. Across all twelve preparations, the maximum residual in

\[
Z_{\rm total}-Z_{\rm 1L}=c_2+c_4b(q_1)
\]

is `2.1649348980190553e-15`.

The EM stiffness comparison against R1's independent momentum-space calculation gives:

| Preparation | Archived finite-field \(Z\) | Momentum-space minus archive |
|---|---:|---:|
| One-hop L | `0.0005890931516278179` | `1.1270674714694562e-11` |
| One-hop M | `0.006637257020404112` | `1.622981837205023e-08` |
| One-hop R | `0.0005840664169063509` | `1.5734686557161703e-11` |
| Paired L | `0.0014100056313780425` | `-9.356933934265288e-11` |
| Paired M | `0.005043260344403157` | `-2.3609922940315275e-09` |
| Paired R | `0.0013971311560286603` | `-9.157187768477071e-11` |

Evidence is at R538–575, 1102–1139 and R1:514–527.

The homogeneous stiffness enhancement at \(q=2\pi/12\) is supported. Photon confinement and the zero-momentum limit remain open.

### Axis 2 — Wall mechanics and excitations

#### Fixed-profile barrier

I reconstructed the crop condition directly from all ten archived energy rows.

| Quantity | Asymmetric | Paired |
|---|---:|---:|
| Full local minimizing \(D\) | 10 | 12 |
| Cropped local minimizing \(D\) | 12 | 12 |
| Exact minimizing \(D\) | 12 | 12 |
| Minimum endpoint barrier | `0.0015529669128644397` | `0.00035632209953528893` |
| Twice maximum local crop difference | `0.00018011284416885598` | `0.00030316812686020933` |
| Remaining margin | `0.0013728540686955837` | `5.31539726750796e-05` |

Both satisfy the coded barrier condition. The paired margin is considerably narrower.

#### Manton and transverse mechanics

All 16 measured forces reconstructed exactly from their energy tables. The maximum discrepancy in independently reconstructed predicted net forces is `1.0408340855860843e-17`.

All four constrained-gradient maxima are below `1e-10`.

For the \(c_4=0\) rows, all 32 archived transverse eigenvalue shifts agree with the implemented \(c_2k^2\) prescription to within `3.8510861166685117e-16`.

For A3a,

\[
\lambda_{\min}(H(k))
\geq\lambda_{\min}(H_0)-\frac{c_2^2}{4c_4}
=0.0005067050548109215>0.
\]

The negative tension and insufficient width justify rejection. Buckling is excluded for this implemented Hessian.

#### Breathing response

The projected-weight identity

\[
w_{1,\mathrm{proj}}=\frac{w_1}{1-w_0}
\]

holds across all six defined breathing records to within `9.769962616701378e-15`.

For the three applicable \(c_4=0\) preparations, reconstructed raw retention from the mode-zero compliance fraction and projected response agrees within `2.873257187729905e-13`.

At \(k=0.05\):

| Candidate | Together vs \(C(0)\) | Raw opposite | Projected opposite | Pure mode 1 |
|---|---:|---:|---:|---:|
| Asymmetric | 5.80% | 52.38% | 87.61% | 87.56% |
| Paired | 1.38% | 6.41% | 91.75% | 91.02% |
| Positive biharmonic | 93.48% | 97.52% | 97.61% | 98.11% |

The paired raw opposite compliance has mode-zero contamination `0.9443774271389781`. R2 successfully exposes and removes that contribution at zero momentum.

None establishes the Section 139 target of `7.24%` together and `99.724%` opposite.

#### Kaplan and bulk gaps

The direct SVD of \(M_+=W+D\), with \(M_-=M_+^\mathsf{T}\), resolves the R1 chirality-basis ambiguity for the Kaplan diagnostic.

The correct thresholds are:

| Stencil | \(c_Wb(\pi)^2\) |
|---|---:|
| One-hop | `0.823875` |
| Paired | `1.4646666666666666` |

I independently checked the endpoint minima analytically. Setting \(u=b(k)^2/b(\pi)^2\), the squared Kaplan dispersion differs from the linear interpolation of its endpoint values by

\[
s(k)^2-W_\pi^2u(1-u).
\]

This is nonnegative for both implemented stencils and coefficients. The doublet masses provide the corresponding positive shifts. All 30 archived left/right gaps agree exactly with the endpoint formulas.

| Candidate | Kaplan \(E_0\) | Open edge partners |
|---|---:|---:|
| Asymmetric | `1.0630199512804131e-07` | 1 |
| Paired | `8.616182974583835e-06` | 1 |
| Positive biharmonic | `3.665173519556156e-08` | 1 |
| Same-sign biharmonic | `0.17019499641858785` | 0 |

The chiral diagnostic is supported. The single-flavor Kaplan probe remains an additional excitation preparation, with \(y_{\rm Kaplan}=0.25\), distinct from the massive microscopic doublet.

### Axis 3 — Controls and determinism

| Control | R2 assessment |
|---|---|
| C1 | Genuine Clifford, orbit and Hessian checks. Archived FD discrepancy `1.6038700922926807e-10`. |
| C2 | Independently reconstructed discrete and continuum predictions exactly. Relative errors `1.4994824451196675e-05` and `0.6870444665841221`. |
| C3 | Both stencils discriminate the pure-gauge and broken-link preparations. Archived ratio `37468318261.921875`. |
| C4 | Correct sector SVD diagnostic. Kink `3.3756030460965856e-06`, constant `0.503501819413578`. |
| MF1 | Equal bulk energies and curvatures, with `delta_U_L_minus_R=0.0`. Confirmed. |
| MF2 | Collapse confirmed. \(D^*=0\), \(E=1.924992127094974e-16\), `positive_wall_tension=false`. Constrained branch qualification retained. |
| MF3 | One minimum at `0.38605905224445625` within the specified scan. Confirmed within that domain. |

Evidence is at D2322–2675 and R2146–2160, 2570–2657, 2685–2699, 2773–2844.

AST inspection found **zero `Assert` nodes, zero RNG calls, zero warning-suppression calls and zero deadline calls**. I found no hardcoded numerical survivor measurements. The two diagnostic W3 failures are explicitly prescribed at D2031 and D2062.

#### Byte determinism

| Object | A versus B |
|---|---|
| Scientific payload | **Byte-identical** |
| Payload digest | **Identical** |
| Manifest file | **Byte-identical** |
| Rendered summary | **Byte-identical** |
| Complete captured stdout | **Byte-identical** |
| Complete results JSON | **Different on 12 telemetry lines** |

The changed results lines are R2906–2913, 2915–2917 and 2919.

Exact scientific determinism is established for these executions. Literal byte equality of the complete results files is false.

### Axis 4 — Archive and replay

The clean offline validator reproduced successfully. The complete 27-case built-in tamper report matched the archived report exactly.

The duplicate-key loader, invalid replay-mode rejection, Boolean protocol protection, multiplication overflow, division overflow, strict C1 boundary, and transverse grid guards all passed direct tests.

The independent mutation results demonstrate the remaining distinction between offline checking and full replay.

| Protection | Outcome |
|---|---|
| Original trusted manifest | Rejected every tested altered payload |
| Regenerated manifest, offline validation | Accepted 30 of 51 altered payloads |
| Regenerated manifest, stratified fixture comparison | Accepted 11 of 51 |
| Regenerated manifest, full fixture comparison | Accepted 6 of 51 |

These are deliberately adversarial test cases, not statistical failure-rate estimates. The full-comparator acceptances concerned tolerance or coverage boundaries. The material false-survivor attacks were rejected by full comparison.

The archived live replay independently reports all twelve keys, all controls, `replay_max_abs_diff=0.0`, `stdout_verified=true` and all 27 tamper checks passing, at V1–41 and V225–236.

### Axis 5 — Execution receipts and hygiene

I parsed every recorded resource sample and reconciled the invocations, effective limits, duration validations, child outcomes and parent outcomes.

| Receipt | Exit / child | Samples | Maximum recorded peak bytes | Swap | stderr |
|---|---|---:|---:|---:|---:|
| `p59a_v2b_runA` | 0 / 0 | 55 | 68,468,736 | 0 | 0 |
| `p59a_v2b_runB` | 0 / 0 | 55 | 68,390,912 | 0 | 0 |
| `p59a_v2b_valFull` | 0 / 0 | 54 | 68,837,376 | 0 | 0 |

All 164 samples have zero memory-event counters. Each effective memory cap is `8589934592` bytes, swap cap is zero, task cap is 32 and recorded numerical thread counts are one.

All three duration receipts show `RuntimeMaxUSec="infinity"` and null wall and inactivity deadlines. Every invocation uses `python3 -B -W error`.

#### Independently verified SHA-256 digests

| Object | SHA-256 |
|---|---|
| Driver | `53c2c37b44a288ba90cb3052e0915479f6f711b7375a6aab6cd6f4adb02fcb04` |
| Results file A | `7ad1c910658f49702fa2fbcc00ee084aace9f68fa4b77b6d2b23c65c12aecf38` |
| Scientific payload A/B | `6c3fb64b38b3091cad6a3a00ba990c9e114e61b78fbd912e8d39ea642e1bf4ce` |
| Manifest file A/B | `a19286f294e95b31f3a70fde7a42fab8fdf9ce8b21890eda6bc906634f6c615b` |
| Manifest payload A/B | `00bdefd8f931fac0b64767ccaaa7be8b23536eb1a4831d1be7db56ef3e646bb4` |
| Rendered stdout A/B | `407c9c233d7f4de23e373e9d8b78a0324c23f592a663976a70e19516e1109690` |

All twelve candidate record anchors, protocol digest and control digest reconcile.

Repository HEAD is `89bc02c4e33c8fa72a93a869158fdc2a3a928efa`. The driver, three archive files and R1 report are untracked. The execution receipts are ignored under `.gitignore:112`. The audited driver must therefore be identified by its content digest.

## 5. Scientific disposition and acceptance requirements

The three surviving preparations retain the following qualified results.

| Candidate | Supported result |
|---|---|
| `A1_stiff_asym_eqp` | Local \(D^*=10.962502554416858\), positive Hessian, chiral diagnostic and interior fixed-profile bracket |
| `A1_stiff_paired_eqp` | Local \(D^*=12.222440077807025\), corrected neutral action, positive Hessian and recovered interior fixed-profile bracket |
| `A3b_biharm_pos` | Local \(D^*=5.494890331960963\), positive Hessian and chiral diagnostic. No exact nonlocal bracket was calculated |

Before unconditional acceptance, the principal required corrections are:

1. Enforce complete candidate-specific measurement schemas and cross-gate reconciliation, including the failed same-sign chiral preparation.
2. Bind equal-pressure parameters independently of supplied minima counts.
3. Apply field-specific replay tolerances and strict payload and provenance schemas.
4. Correct the transverse momentum convention, Manton derivative convention and crop-ordering claim.
5. Preserve the distinction between projected compliance, pure modal retention, fixed-profile energy brackets and stationary nonlocal solutions.

The present results supply no independent dynamical input for two-mouth Newtonian free fall.

---

**Archived physics and results — SCOPED CLEAR** for the inspected finite-grid microscopic algebra, conditional local mechanical survivors, fixed-profile determinant brackets, chiral diagnostics and homogeneous perturbative EM stiffness, subject to the stated verification limitations.

**Standalone validator and unconditional scientific acceptance — NOT CLEARED.**