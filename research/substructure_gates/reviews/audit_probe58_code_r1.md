# Probe 58 `probe58_v4` — Independent R1 code audit

**Recommendation to the user and GPT Pro: retain the local results as diagnostic evidence, revise Stage 1, and authorize no GCP expenditure yet.**

| Severity | Findings |
|---|---:|
| CRITICAL | 5 |
| HIGH | 7 |
| MEDIUM | 5 |
| LOW | 2 |
| **Total** | **19** |

The central scientific finding is promising. The dense Gaussian operator has a credible mathematical mechanism for producing a positive mixed optical ratio at heavy mass. However, the numerical convergence evidence is insufficient to certify the light-mass crossover, and the cloud implementation cannot yet produce the promised Stage 1 conclusions.

## Audit scope and evidence

I read all eight requested files directly from disk, including the complete 5,711-line implementation. I independently checked the manifest arithmetic, upstream pins, receipt hashes, recorded ratios, replay comparisons and validator behavior using read-only inspection and in-memory tests.

No numerical physics jobs were relaunched, no repository files were changed, and no cloud resources were used.

**Repository HEAD:** `88da1c8781d3319f9cbaa5f9adfb5826fc2cd8e0`

The Probe 58 artifacts are outside that committed HEAD. The audited implementation is identified by SHA-256:

```text
6c34fbf5ef9c49b5b63fff77de540e380efb7ba529215aec82fc5918cf06d2f0
```

### Citation key

All line references below use these exact repository paths.

| Key | File |
|---|---|
| P | `research/substructure_gates/PROBE58_OPTICAL_AND_S02_PLAN.md` |
| S | `research/substructure_gates/utils/probe_3d_stage3_s02_p58_optical_and_wall_suite.py` |
| M | `research/substructure_gates/results/probe58_stage1_manifest.json` |
| R | `research/substructure_gates/results/probe58_local_gate_results.json` |
| O | `research/substructure_gates/results/probe58_local_gate_stdout.txt` |
| U54 | `research/substructure_gates/results/probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json` |
| U56 | `research/substructure_gates/results/probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json` |
| U57 | `research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_results.json` |
| S57 | `research/substructure_gates/utils/probe_3d_stage3_s02_p57a_single_rule_preflight.py` |

---

## 1. CRITICAL findings

### C1-C1 — The manifest cannot generate the promised cloud workload

**P:145–157 · S:641–966, 4119–4169, 4688–4813, 5593–5629**

`build_stage1_manifest()` constructs package summaries containing manually specified shard counts and descriptive breakdowns.

There is no production generator converting those summaries into the 7,763 individual shard specifications.

`execute_single_shard()` implements only five kinds:

- `optical_13pt`
- `triangle_control`
- `periodic_wall`
- `ir_3harmonic_seed`
- `escape_smoke_node`

Missing production execution paths include adaptive mass enclosures, metric tensors, bulk twist refinement, complete calibration ensembles, separated bosonic IR measurements, candidate traversal and the full escape suite.

`FROZEN_ESCAPE_SPECS` is defined but never consumed. It also lacks the budgeted E0a entry.

The phase commands require externally prepared `*.spec.json` files. The implementation provides no complete mechanism for generating them.

**Required repair:** Generate canonical, uniquely keyed production specifications for every package and derive manifest counts from that enumeration.

### C1-C2 — `--mode merge` is exclusively a raw shard collector

**S:5611–5638, 5052–5138 · P:89–141**

The complete merge operation is effectively:

```python
out_files = sorted(args.shard_dir.glob("*.out.json"))
merged = [_loads_strict_no_dupes(...) for f in out_files]
```

It accepts an empty directory, duplicate shard IDs, stale checkpoints, mixed preparations, missing packages and incomplete passes.

It performs none of the following:

- Conjugate-pair reconstruction.
- Twist averaging and seed matching.
- Preliminary or complete optical gates.
- Fieller classification.
- IR transfer and density-drift testing.
- Candidate reconstruction or admissibility.
- Two-pass reproducibility comparison.

The generated merge document also lacks the schema expected by `validate_results_doc()`.

Additionally, `--mode shard` and `--mode merge` inherit the local-gate JSON output path by default, creating a risk of overwriting the existing receipt.

**The full Part A+B+C production runner and post-processing pipeline are incomplete.**

### C1-C3 — The four-matrix RSS model is contradicted by live Python references

**S:636–638, 1015–1055, 1627–1654, 1680–1701, 5625–5629 · M:393–416, 578–598**

At an R2 nonzero stencil node, the implementation retains at least these full complex spin matrices simultaneously:

| Live objects | Matrices |
|---|---:|
| `ops0` containing D, R1, R2 | 3 |
| `W0_f`, `H_disp` | 2 |
| `ops_u` containing D, R1, R2 | 3 |
| `W_u`, `H_u` | 2 |
| **Minimum before additional eigensolver storage** | **10** |

At \(N=1458\), each matrix requires \(1458^2/2^{22}\) GiB.

At the planned 28-worker concurrency, those ten matrices alone require **141.9100570678711 GiB**, exceeding the manifest's nominal 112 GiB guest and its 70.76402282714844 GiB estimate.

This excludes eigensolver workspaces, Q, graph arrays, temporaries and Python overhead.

The phase scheduler also ignores package-specific worker caps. `--workers` controls one unrestricted process pool.

**Required repair:** Reduce live allocations, measure actual full-stencil peak RSS by operator, and enforce memory-aware admission. Reprice both passes after that work.

### C1-C4 — Standalone validation accepts materially false re-signed results

**S:233–264, 5052–5213, 5317–5418**

I exercised the actual validator definitions in memory, including regenerated companion stdout and recomputed digests.

| In-memory mutation | Validator returned |
|---|---|
| Original receipt | `(True, True, [])` |
| Empty modules with `mode="merged_stage1"` | `(True, True, [])` |
| T4b status changed to `T4b_UNCONVERGED` | `(True, True, [])` |
| Continuum cap changed to `123` | `(True, True, [])` |
| Optical replay error changed to `-1` | `(True, True, [])` |
| Eleven anonymous passing placeholder tests | `(True, True, [])` |
| Conjugate-pair discrepancy changed to `1` | `(True, True, [])` |
| Unsupported infeasibility certificate | `(True, True, [])` |

An extra top-level fabricated verdict also survived without recomputing either digest.

The validator checks several useful structural properties, but accepts stored scientific pass flags without reconstructing the underlying tests. Its mode-specific scientific validation is confined to `local_gate`.

**Required repair:** Enforce closed, mode-specific schemas and reconstruct scientific decisions from pinned primitives. A matching self-computed hash establishes document consistency only.

### C1-C5 — Part C can certify unsupported witnesses and exclusions

**P:124–141 · S:4438–4679, 5243–5314, 5406–5437**

The exclusion path accepts `verified=True` and a contiguous list of cells containing arbitrary nonempty `blocking_reason` strings.

The witness path accepts supplied global-minimum flags, depth flags, twist flags, IR flags, calibration completeness flags and precomputed geodesic quantities.

It does not derive those properties from the microscopic preparations.

There is also a decisive internal contradiction in the positive V5 synthetic witness.

Its supplied covers imply

\[
T(0)\ge0.95,\qquad K_E(s)\le0.0025.
\]

Consequently,

\[
d_I\le(b_+-a_-)\sqrt{0.0025/0.95}<0.103.
\]

The witness supplies \(d_I=0.105\) and passes.

Thus **V5 accepts a witness incompatible with its own metric certificate**.

The implemented formulas for \(R\), \(r\), and \(E_2\) are algebraically correct conditional on their inputs. The certification of those inputs is missing.

---

## 2. HIGH findings

### C1-H1 — Correct conjugate-pair mathematics is confined to smoke testing

**P:30 · S:615–622, 1728–1788, 1791–1842, 4912–4919**

The conjugate-pair helper correctly averages raw actions before differentiation:

\[
u_{\rm pair}(f,g)=\frac{u_\tau(f,g)+u_{-\tau}(f,g)}2.
\]

Charge conjugation gives \(u_{-\tau}(f,g)=u_\tau(-f,-g)\), so odd total-degree terms cancel analytically.

However:

- Individual complex-twist shards still emit one-sided extracted coefficients.
- The pair helper does not verify twist identity or matching preparations.
- Its only callers are two smoke-test evaluations.
- The closure checker uses a set, losing multiplicity information.
- The reported \(1.1102230246251565\times10^{-16}\) discrepancy checks the origin, not odd-power cancellation throughout the stencil.

There is no production enforcement preventing contaminated individual results from entering later aggregation.

The retained \(f^3g+fg^3\) contribution in `g_odd` is legitimate. Those terms have even total degree.

### C1-H2 — T4b convergence leaves the principal Bloch discretization untested

**P:71 · S:2271–2301, 2925–2999, 3016–3058, 3102–3116 · R:555–795**

The analytic finite-mode reduction is sound. The integration convergence test is incomplete.

Both coarse and fine evaluations use identical longitudinal Bloch subdivisions:

| Momentum | Coarse/fine \(f^4\) | Coarse/fine \(f^2g^2\) |
|---|---|---|
| \(\pi/2\) | 3 / 3 | 3 / 3 |
| \(\pi/3\) | 3 / 3 | 2 / 2 |
| \(\pi/4\) | 3 / 3 | 2 / 2 |

The code also fixes the radial order at 24 and link quadrature at 80. The planned transverse cutoffs \(8\to10\) are replaced by smaller, preparation-dependent cutoffs.

The reported maximum relative discrepancy,

\[
0.0007396621909745418,
\]

is correctly reconstructed from the stored heavy-mass comparisons. It does not bound errors shared by both resolutions.

The light-mass diagnostic receives **one resolution only** and contributes nothing to `converged`.

At \(m=0.25,\ q=\pi/4\), the mixed-channel longitudinal spacing is \(\pi/8\), larger than the mass itself. The first momentum sample is \(\pi/16\). This is particularly concerning for an IR-sensitive divided-difference integral.

### C1-H3 — T6's negative-mass certificate covers two twist dimensions

**S:3327–3434, 3697–3728 · R:2549–2586**

The uniform-gauge transformation, Schur bound and factor of four for the derivative of \(R_2\) are mathematically justified.

The negative-mass test fixes three twist coordinates and varies only `(0,4)`. It nevertheless returns `CERTIFIED_GAPPED_ALL_TWISTS`.

The recorded 128-cell cover and lower bound `0.09037160830127242` apply to that two-dimensional slice.

The positive-mass full-five-dimensional numerical-range bound at \(m=1.50\) is valid. It does not establish negative-mass bulk topology.

Require explicit certificate dimensionality and full five-dimensional coverage for any negative-mass promotion.

### C1-H4 — The numerical enclosures lack rigorous floating-point certification

**S:3153–3324, 3393–3404, 4365–4391, 3644–3678 · R:2535–2548**

The log Neumann expansion and remainder are correct in exact arithmetic:

\[
\sum_{k=5}^{\infty}(k+1)z^k
=\frac{z^5(6-5z)}{(1-z)^2}.
\]

The SmoothK0 implementation also uses the prescribed Bessel integrals and \(8M,\ 8M^3\) prefactors.

Outstanding problems:

- Floating-point inverses, SVD values, polynomial roots and Bessel evaluations receive a heuristic \(10^{-12}\) margin.
- `np.roots` does not certify all stationary points.
- The interval verifier accepts small gaps. I confirmed acceptance of a \(10^{-15}\) internal gap.
- Unresolved cells can contain infinities incompatible with strict JSON output.
- T5 checks one interior mass instead of the documented five.

The K0 result is explicitly `UNRESOLVED_K0_ENCLOSURE`, with 32 cells and null integrated bounds. That fallback is permitted by the plan. It supplies no K0 positivity certificate.

### C1-H5 — T8 checks one geometry and a different TT observable from Probe 57A

**P:75 · S:1147–1187, 3854–3988, 4793–4809 · S57:1916–1921, 2104–2107**

The measured comparison is genuinely good:

- Chebyshev versus ODE discrepancy `2.9517388793615096e-09`.
- Observable ceiling `4.6424041811329293e-08`.
- Reference tolerance discrepancy `2.043786580946394e-11`.

However, the test uses one 24-site BoxL8 preparation, one orientation, one mass and the log regulator.

Furthermore, Probe 57A defines

\[
M_F=\frac{H_{\rm TT}(q)-\tfrac12H_{\rm TT}(0)}{q^2}.
\]

Probe 58 tests and emits \(H_{\rm TT}(q)/q^2\), corresponding to Probe 57A's `MF_raw`.

The Chebyshev spin transport exponentiates integrated generators. These generators generally do not commute along the path. The ODE comparison appropriately tests this approximation for its specific preparation.

The production observable and all required geometries remain unverified.

### C1-H6 — Exact Probe 57A replay is narrower than advertised

**P:116 · S:4241–4357 · R:2793–2858 · U57:1870–2015, 2053–2097**

The independently checked replay errors are:

| Replayed quantity | Maximum absolute error |
|---|---:|
| Six optical seed triples | 0 |
| Two C2c calibration means | 0 |
| Selected Box3 summaries | `6.938893903907228e-11` |

All satisfy the stated tolerance.

However, the positive-mass Eq. 4 deficit is excluded from the error comparison. The replay returns:

| Regulator | Historical target | Replay |
|---|---:|---:|
| log | 8.14% | 12.914466139432138% |
| K0 | ≥23.8% | 27.603439631356114% |

The replay restricts the existing 17-point scan to positive-mass samples. It does not reproduce the historical exterior optimization documented in `research/substructure_gates/SYMPTOM_BRAINSTORM_LOG.md:3775–3777`.

The pooled geodesic bound is also absent.

The `<1e-10` statement is valid only for the explicitly compared subset.

### C1-H7 — Exact stationarity is accepted through numerical flags

**P:126–134 · S:4187–4238, 4504–4514, 4594–4664**

The mass and bosonic calibration derivatives have the correct signs and normalization.

For E2, `calibrate_tadpole_b_exact()` obtains \(L_u\) using Richardson finite differences at \(10^{-4}\) and \(5\times10^{-5}\).

The predicate accepts `origin_slope_exact_zero=True` alongside a numerical slope with magnitude up to \(10^{-12}\). It never verifies an analytic identity.

Jackknife replicates likewise provide structural Boolean flags instead of independently validated brackets, calibration couplings and twist covers.

The E1a even-neutral identity is genuine. It does not establish stationarity of the combined charged-plus-neutral ensemble.

---

## 3. MEDIUM and LOW findings

| ID | Finding | Evidence |
|---|---|---|
| **C1-M1** | Manifest totals disagree with the plan's cost summary. Non-optical timings are hardcoded allowances. The local row claims a measured 0.04 hours and \(N_{\max}=144\), while the receipt records 850.459 seconds and the replay uses \(N=288\). | P:147–156, S:729–790, M:418–431, 569–636, R:3699 |
| **C1-M2** | The optical classifier implements the specified branch ordering, but never checks the odd-ratio denominator flag explicitly. The OLS residual gate adds an undocumented 5% override and can accept statistically significant curvature. | S:3437–3484, 4050–4111 |
| **C1-M3** | Wall outputs omit sitewise mass arrays, singular vectors and full projected chirality matrices. Site IPR is not a tangential marginal IPR. | P:110–113, 141, S:1493–1564 |
| **C1-M4** | T2 omits dedicated single-cone/simple-area injections and independent four-ray rank verification. T3 lacks its planned step/noise inconclusive outcome. T7 lacks the promised multi-sector metric-bound verification. Smoke success ignores failed K0 harmonic and denominator gates. | P:58–75, S:3541–3630, 3754–3841, 4959–4969, R:2670, 2732–2733 |
| **C1-M5** | The plan's full-precision continuum constants differ from the pinned calculation. The live results give \(d_{\max}=0.12327302101374785\) and twofold threshold \(11.245723920121062\). The code follows the pinned values. | P:25, S:468–483, U54:1392–1411, U57:273, R:3595–3608 |
| **C1-L1** | The sine Fourier coefficient uses \((-1)^j\) instead of \((-1)^{r-j}\), reversing the field convention at odd orders. Even optical observables are invariant under this reversal. | S:2146–2151, 2466–2475 |
| **C1-L2** | CLI documentation advertises `--shard-id`, while the parser requires `--shard-spec-json`. Several comments also retain superseded formulas and exploratory calculations. | S:27, 1714–1715, 4223–4234, 5221–5242, 5544–5548 |

---

## 4. Independent microscopic and statistical audit

### Operators and symmetry

| Component | Mathematical assessment |
|---|---|
| Flat RGG | Correct Gaussian normalization, common Peierls/twist phase, anti-Hermitian D, Hermitian Wilson terms and \(R_2\) matrix square. S:1001–1056. |
| TT shear | Correct volume-preserving metric, geodesic forcing signs, midpoint vielbein and reciprocal link symmetry. Transport accuracy remains subject to H5. S:1059–1206. |
| E2 inhomogeneous operator | Correct separate diagonal terms and endpoint-dependent range normalization. S:1209–1270. |
| Optical phases | Correct straight-line sinc integration, midpoint phases, wave-axis rotations and antisymmetrization. S:1572–1598. |
| Optical determinant | Correct \(+2\) boson, \(-1/2\) fermion, matched \(x_B=m^2\), and distinct Q50 mass placement. S:1680–1710. |
| \(Z_{\rm EM}\) | Correct \(4[f^2](\mathcal D/\mathcal V)\). No extra \(q^{-2}\). S:1706–1755. |
| \(Z_{\rm kin}\) | Correct normalized spin-averaged same-graph Q difference, including reconstruction of the Hermitian matrix from `zherk`. S:1630–1654. |
| Periodic wall | Correct continuous inverse profile, crossing positions, non-crossing centers, tangential-touch projector and occupancy thresholds. S:1400–1506. |
| Chirality | Correct Hermitian compression \(U_{\rm low}^\dagger P\gamma_4P U_{\rm low}\). Its eigenvalues include window occupation weights. S:1509–1524. |

### E2 second variation

**S:1307–1392, 3776–3831 · R:2587–2599**

Writing \(w_{ij}=\alpha(v_i+v_j)/2\), I obtain

\[
K'=2wuK,\qquad K''=4w^2(u^2-u)K,
\]

and for \(M_p=K\ell^{-p}\),

\[
M_p''=w^2[4u^2-4(1+p)u+p^2]M_p.
\]

These agree with the implementation. The degree normalization includes both endpoint derivatives and their cross term. The diagonal quotient derivatives are retained.

The directional expression

\[
Q''=H''^\dagger H+2H'^\dagger H'+H^\dagger H''
\]

correctly combines all four mixed-Hessian contributions.

The finite-difference comparison uses a separate inhomogeneous operator builder and full determinant evaluation. It is meaningfully independent of the analytic differentiation algebra.

Recorded relative errors:

- log `2.725958262816937e-09`
- K0 `1.0762709291283412e-08`

The two-site negative kinetic counterexample also checks out. The E2 implementation is among the strongest parts of this submission.

### Fieller, OLS and exterior brackets

**S:3437–3484, 4004–4111, 4394–4435**

The signed Fieller quadratic coefficients, covariance sign, \(t^2/n\) normalization, bounded-set criterion and five-standard-error denominator gate are correct.

The actual classifier is named `classify_p58a_primary_cell`. It has no production callers.

The per-graph OLS estimator correctly avoids singular covariance inversion. Its QR residual is orthogonal to the constant and \(q^2\) columns.

The exterior bracket helper correctly rejects the V11 nonstationary cubic because both endpoint derivatives are positive. Certification still requires independently justified derivative enclosures.

---

## 5. Infinite-volume physics audit

### T4a — Local differential continuum

**S:1953–2142 · R:58–550**

The proper-time action signs are correct:

\[
\frac{\mathcal D}{\mathcal V}
=
\int_0^\infty \frac{dt}{t}e^{-a^2/t}
\left[-2K_B(t)+\frac12K_F(t)\right].
\]

The two wave planes separate. Summing the four spin components produces the implemented fermionic factor \(+2\).

The five-mode unfolded calculation is justified. A closed fourth-order perturbative path starting at zero cannot reach a mode beyond \(\pm2\). The three-node Gauss–Hermite integration exactly integrates the remaining transverse polynomial through the required degree.

The independent uniform-field check gives

\[
\Phi_{B,2}=-\frac1{12},\quad
\Phi_{B,4}=\frac7{960},\quad
\Phi_{F,2}=\frac16,\quad
\Phi_{F,4}=-\frac1{120}.
\]

Therefore, after removing the common positive proper-time integral,

\[
C_{40}=-\frac1{12},\qquad
C_{22}=\frac16,\qquad r=-2.
\]

The implementation's \(8/3\) and \(4\) conversion factors reproduce this result exactly.

The recorded coarse/fine maximum is `2.131210323524655e-05`, below \(10^{-4}\). The finite-\(q\) values have the expected trend.

**Assessment:** T4a's signed quartic benchmark is mathematically credible within its tested numerical range.

### T4b — Dense Gaussian Peierls operator

**S:2145–3118**

I independently checked the principal algebraic reductions.

#### Bloch perturbation and 55-edge decomposition

For the \(f^2g^2\) coefficient, each directional index can visit only \(-1,0,1\). Each axis has eight admissible combinations of Taylor degree and directed endpoints:

- Three degree-zero possibilities.
- Four degree-one possibilities.
- One degree-two possibility.

The two-dimensional count excluding zero perturbation is

\[
8^2-3^2=55.
\]

The generated edge construction and closed-path contractions agree with that count.

#### Fermion operator expansion

With \(D^\dagger=-D\) and \(R^\dagger=R\),

\[
H^\dagger H=-D^2+R^2+[R,D]+2mR+m^2.
\]

The scalar, vector and bivector terms at S:2661–2707 have the correct signs. The R2 expansion correctly includes the fourth power of \(I-W\). Q50 correctly omits \(2mR\).

#### Divided differences and Bessel recurrence

The implemented regulator derivatives satisfy

\[
\phi_{K_0}^{(n)}(x)
=
2(-1)^{n-1}
\left(\frac{a}{\sqrt{x}}\right)^n
K_n(2a\sqrt{x}).
\]

The recurrence and Taylor coefficients are consistent. The confluent Newton formulas correctly account for repeated central eigenvalues.

The Taylor-12 and near-coincident approximations are reasonable numerical techniques. Their truncation errors are not independently bounded by the reported convergence test.

#### Momentum normalization

The univariate radial measure is correctly reduced to

\[
\frac{4\pi r^2\,dr}{(2\pi)^5}
=\frac{r^2\,dr}{8\pi^4}.
\]

The mixed-channel measure, positive-half-axis doubling, plane-interchange multiplicity and `asinh` Jacobians are consistent.

#### Triangle benchmark

For the Gaussian triangle, the projected area moments yield the weighted form-factor averages 2 and 3 for the mixed and pure quartic channels. Their difference gives

\[
r_\triangle(q)
=1+\frac{(q\ell)^2}{9}+O((q\ell)^4).
\]

The symbolic result is correct. It verifies a triangle contribution, with a narrower scope than the complete determinant.

#### Independent numerical cross-check limitations

The direct FFT/eigensolver test uses one momentum point, one mass, one operator and K0 for the scored comparisons.

Its mixed quartic relative discrepancy is `0.0002523318259280212`. It shares the link integration with the perturbative calculation.

**Assessment:** I found no determinant sign, spin multiplicity, quartic normalization or Kronecker decomposition error that explains away the positive heavy-mass result. H2 prevents a full numerical accuracy clearance.

---

## 6. Pre-Cloud Readiness & T4b Physics Impact

### Is the heavy-mass positive result real?

**My assessment is that the qualitative effect is physically credible and probably real for this microscopic operator.**

All 81 combined heavy-mass T4b rows with \(m\ge1.50\) have negative \(C_{40}\) and negative \(C_{22}\). Their ratios range from `0.6353008426204882` to `1.3112308944696016`.

I independently verified all stored T4a, T4b and light-diagnostic ratios against their recorded coefficients.

At \(m=1.50\), fixed K0, the decisive comparison is:

| \(q\) | Local continuum | 3A | R2 | Q50 |
|---|---:|---:|---:|---:|
| \(\pi/2\) | −1.686137 | +1.311231 | +0.890865 | +0.940333 |
| \(\pi/3\) | — | +1.105809 | +0.712337 | +0.728394 |
| \(\pi/4\) | −1.938209 | +1.009499 | +0.635301 | +0.637375 |

*Rounded for comparison. R:107–123, 343–359, 1140–1180, 1646–1686, 2152–2186.*

The Gaussian Wilson operator retains a finite material range even at infinite density. Increasing density alone need not recover the local differential determinant.

A separate large-mass argument supports this interpretation. Expanding the log determinant in hopping powers, the first gauge-sensitive closed loops for 3A occur at three hops. Their flux dependence naturally admits simple-area-type quartics. The triangle benchmark therefore provides a plausible mechanism for positive mixed ratios.

### Does the light-mass crossover establish the mechanism?

**It supplies a valuable hypothesis requiring a dedicated convergence test.**

At \(q=\pi/4,\ m=0.25\), fixed K0, the stored values are:

| Operator | \(r\) |
|---|---:|
| 3A | `+0.518606919584538` |
| R2 | `−0.7679785367232094` |
| Q50 | `−0.43258431735176395` |

**R:673–691**

The small-momentum free Gaussian symbol gives

\[
W(k)=e^{-\ell^2k^2/2},
\qquad
R_1(k)=\frac{r_W\ell}{2}k^2+O(k^4).
\]

Consequently,

\[
Q_{3A}(k)=m^2+(1+mr_W\ell)k^2+\cdots
\]

while R2 and Q50 avoid the leading \(2mR_1\) kinetic renormalization. The corresponding leading Pauli-to-orbital ratio gives

\[
g_{\rm eff}^{(3A)}
=\frac{2}{1+mr_W\ell}.
\]

That derivation is sound as an infrared expansion.

Three qualifications matter:

1. The code inserts this analytic expression directly at S:3052. It does not measure the effective magnetic moment independently.
2. At \(m=0.25,\ q=\pi/4\), \(q/m=\pi\). The calculation is outside the slowly varying field regime \(q/m\ll1\).
3. At exactly zero mass, the 3A and Q50 operators coincide. Persistent separation in a claimed common massless limit would require additional explanation.

The numerical crossover is also momentum-dependent. At \(m=0.60,\ q=\pi/3\), both R2 and Q50 are positive for fixed K0. At \(\pi/4\), both are negative. See R:633–649, 749–765.

### Implications for `A2_Mass_729` and Branch 4

The present heavy-mass scan remains useful for determining finite-density corrections and boundary effects.

It has substantially less discriminatory power for identifying recovery of the single-cone regime.

At \(m=3.00,\ q=\pi/3\), fixed K0, T4b already predicts:

| Operator | Dense Gaussian \(r\) |
|---|---:|
| 3A | `1.1360358293273358` |
| R2 | `0.8334520002436255` |
| Q50 | `0.9687770614995453` |

**R:1896–1930**

Therefore, Branch 4 is physically plausible even after successful winding removal. A positive result could reflect convergence toward the intended finite-range microscopic operator.

It would not establish a universal obstruction to infrared single-cone behavior.

The distinction is especially important because the nominal \(m=1.00\) rows already include ratios below \(+0.50\), including Q50 fixed K0 at \(q=\pi/3\), `0.46070364856597046` (R:1540).

**My recommendation is to revise the scientific design before cloud spending.**

- Retain the heavy-mass preparations as controls.
- Independently refine T4b longitudinal momentum spacing, transverse quadrature and link integration, including light masses.
- Cross-check R2 and Q50 against direct eigensolver calculations.
- Add a separately preregistered light-mass diagnostic with matched finite-volume and harmonic controls.
- Distinguish convergence toward the dense Gaussian benchmark from convergence toward the local differential benchmark.
- Preserve the existing Branch 4 definition for its original finite-design claim. Do not silently change its thresholds after observing T4b.

The three-point \(r_0+c_2(q\ell)^2\) fits should remain descriptive. For example, the 3A fixed-K0 \(m=1.50\) fit gives intercept `0.9190068398247743` and maximum residual `0.011190545602017155` (R:850–855). Three finite momenta cannot certify the asymptotic intercept.

---

## 7. Manifest and budget reconciliation

**P:145–157 · S:647–965 · M:53–638**

All 13 optical package counts independently reconcile.

| Package | Primary | Check | Total |
|---|---:|---:|---:|
| A1_Pol4 | 720 | 132 | 852 |
| A1_Pol6 | 576 | 132 | 708 |
| A1_Pol6_L4_6 | 288 | 48 | 336 |
| A1_Pol8 | 162 | 27 | 189 |
| A2_Mass_324 | 288 | 72 | 360 |
| A2_Mass_729 | 288 | 72 | 360 |
| A3_Dens_Pol6_1p5 | 144 | 24 | 168 |
| A3_Dens_Pol6_2p0 | 144 | 24 | 168 |
| A3_Dens_Pol6_3p0 | 96 | 24 | 120 |
| A4_Wave6 | 288 | 48 | 336 |
| A4_Iso6 | 192 | 48 | 240 |
| A4_Wave8 | 192 | 48 | 240 |
| A3_Dens_W6_2p0 | 96 | 24 | 120 |
| **Total** | **3,474** | **723** | **4,197** |

Part B also sums correctly:

\[
320+240+320+384+576+576+1054=3470.
\]

Adding the two auxiliary packages gives

\[
4197+3470+48+48=7763.
\]

The standalone manifest, embedded manifest and reconstructed manifest agree exactly.

| Quantity | Plan | Saved manifest |
|---|---:|---:|
| Single-pass thread-hours | ~167 | 162.7883952723307 |
| Single-pass batch-hours | ~5.15 | 4.9603610576763115 |
| Two-pass batch-hours | ~10.3 | 9.920722115352623 |
| Concurrent calibration hours | ~0.27 | 0.26661568284000003 |
| VM cost, concurrent calibration | ~$22.20 | $21.39340937620451 |
| VM cost, serial calibration | — | $22.023169070603405 |

These are conditional arithmetic estimates using the supplied $2.10/hour assumption. I did not verify current cloud pricing.

The resource findings invalidate using these estimates as launch authorization. At the CLI's default eight workers, even the manifest's idealized thread-hour workload implies over $85 for two passes before calibration.

---

## 8. Validator regression and provenance assessment

### V1–V11

**S:5317–5526 · R:3497–3552**

| Test | Audit assessment |
|---|---|
| V1 | Useful structural mutations. |
| V2 | Useful malformed-input checks. Some exercise helpers directly. |
| V3 | Rejects an inconsistent verdict. A fabricated internally consistent exclusion passes. |
| V4 | Correctly rejects a gross split-contact mismatch. |
| V5 | Invalid positive witness passes, as demonstrated in C1-C5. |
| V6 | Rejects a supplied negative bound. Does not detect an undisclosed dip. |
| V7 | Rejects supplied fold and disappearing-branch failure flags. |
| V8 | Rejects a supplied negative twist bound. Does not validate a continuous cover. |
| V9 | Rejects supplied calibration and slope failures. |
| V10 | Establishes distinct test keys, although multiple fields change simultaneously. |
| V11 | Correctly rejects the specified nonstationary cubic. |

The recorded 11/11 accurately describes execution of those tests. It does not establish standalone scientific certification.

### Determinism and receipt integrity

| Check | Result |
|---|---|
| Python AST `assert` statements | **0** |
| Direct RNG imports/calls | **0** |
| Probe 54 file and payload pins | Match |
| Probe 56 file and payload pins | Match |
| Probe 57A file and payload pins | Match |
| Probe 57A pinned implementation hash | Match |
| Probe 58 implementation hash | Match |
| Local payload digest | Match |
| Local envelope digest | Match |
| Companion stdout byte reconstruction | Match |
| Recorded warning options | `["error"]` |
| Independent complete `-B -W error` numerical replay | Unverified |
| Two-pass bit-exact execution | Unverified |

The local gate executes each smoke shard once. It contains no independent second-pass comparison. `-B` is also absent from the recorded provenance.

The receipt's `RUN_VALID=True` is internally consistent with the implemented local checks.

---

## 9. Required pre-cloud release conditions

Before reconsidering GCP authorization, I recommend requiring all five of the following.

1. **Executable workload.** Enumerate every canonical shard and run a reduced end-to-end Stage 1 fixture through phase execution, restart, merge and final validation.
2. **Resource containment.** Repair matrix lifetimes, enforce measured worker caps, and produce a revised two-pass budget.
3. **Scientific reconstruction.** Implement all Part A+B+C aggregation, including paired twists, complete statistical gates, candidate-specific IR eligibility and coupled jackknife inference.
4. **Independent certification.** Close the demonstrated validator bypasses, replace the inconsistent V5 witness, and require verifiable interval and twist-cover evidence.
5. **Physics verification.** Resolve T4b momentum convergence, expand T8, restore the historical replay scope and preregister the revised mass experiment.

The appropriate next milestone is a corrected, independently reviewable local implementation. The present findings supply no independent dynamical input for two-mouth Newtonian free fall.

**GCP spend during this audit: $0.**

**BLOCKED — FIX BEFORE CLOUD — Probe 58 `probe58_v4` R1, complete Stage 1 production execution and scientific certification.**