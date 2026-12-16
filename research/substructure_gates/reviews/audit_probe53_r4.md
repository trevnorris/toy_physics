**Verdict: NOT CLEAR**

**Counts: 1C / 2H / 3M / 3L**

**Scope:** The original archived numerical measurements support a regulated, finite-graph weak-field response, the tested Spin(D) transport and covariance witnesses, stationary scalar-wave propagation, and density-only reciprocal feedback. Automated `SCOPED_TRACK1_PASS_WEAK_FIELD` certification remains unsound. I reproduced an accepted false positive with full PDE replay.

Microscopic derivation of the material laws, continuum Einstein–Hilbert equivalence, general covariance of the production connection approximation, complete matter–metric stationarity, Lorentzian graph dynamics, microscopic strong-field saturation, and live \(4+1\)-dimensional draining-mouth free fall remain open.

**The archived v6 artifacts themselves pass integrity verification.** Independent regeneration of all 248 distinct finite-graph seed and momentum preparations supports their numerical authenticity. The certification failures below concern deliberately constructed mutations.

All repository access was read-only and confined to the five authorized files. Verification ran under `python3 -IB -W error`, using the probe's numerical dependencies and in-memory independent implementations.

---

# 1. R3 disposition

References use **S** for the Python implementation, **J** for the Probe 53 JSON, **O** for archived stdout, and **U** for the upstream Probe 52 JSON.

| Finding | Disposition | Independent evidence |
|---|---|---|
| R3-C1 | **PARTIALLY CLOSED** | Original \( -10^{-7}\) paired-sign attack rejected. A new species-additivity bypass changes G2a from false to true and restores the overall pass. S2667–2674, 3388–3389. |
| R3-H1 | **CLOSED** | All original replay attacks rejected. Origin ratio reconstructed, spectral threshold protected, frozen structural zero enforced, and physical gates use replayed quantities. S2906–2916, 2940–2952, 3164, 3454–3531. |
| R3-H2 | **PARTIALLY CLOSED** | All specifically named R3 attacks rejected. Reversing actual \(q_2\), factorial or stencil-control seed rows still passes. Additional metadata and symbolic scope notes remain mutable. S2412–2426, 2610–2612, 2703–2754. |
| R3-H3 | **PARTIALLY CLOSED** | Repulsive D5, coherent G6 alteration, inconsistent G6, invalid-evidence wording and unresolved control tests behave correctly. G6 local-speed consistency and early-return handling remain defective. |
| R3-M1 | **PARTIALLY CLOSED** | Explicit finite-\(N\) qualification and point-estimate labeling added. Original statistical criterion and D3 discrepancies of −2.511871353462286 and −3.7896652062796936 SE remain. |
| R3-M2 | **CLOSED** | Genuine continuously rotated connection integration independently reproduced in D3, D4 and D5. Remaining production Magnus approximation is explicitly acknowledged. |
| R3-M3 | **PARTIALLY CLOSED** | Both missing optical experiments independently reproduced. The matrix still describes unequal-sized ensembles as identical-seed factorial comparisons. S1430–1450, 3637–3640. |
| R3-M4 | **CLOSED** | Five-pass integer-step synchronization verified independently. Largest sampled live \(U\)-constraint residual `4.350686477749832e-12`. Closure applies to the stated density-only recurrence. |
| R3-M5 | **PARTIALLY CLOSED** | All four original coherent crash reproducers handled. New ordinary malformed inputs raise `KeyError('curve')` in both validators. |
| R3-L1 | **PARTIALLY CLOSED** | Worker cap, digest binding and zero-\(H_{0,\phi\psi}\) formatting corrected. A different validated payload crashes stdout. Runtime remains mutable. |

**Disposition total — 3 closed, 7 partially closed, 0 wholly open.**

---

# 2. Critical findings

## R4-C1 — Species-additivity tolerances still permit false-positive certification

**References:** S144–153, 2490–2523, 2641–2675, 2750–2754, 3343–3350, 3377–3390. J13666–14651, 16745–16768.

### Original R3 attack

For both regulators, I multiplied all \(q_2\) Hessian arrays by \(-10^{-7}\), reconstructed the affected summaries and pairings, then changed only the paired induced coefficients to positive values.

| Regulator | Reconstructed \(M_{\rm ind}\) |
|---|---:|
| TrLog | −1.0512037023468169e−9 |
| SmoothK0 | −1.302583020563638e−10 |

Both submitted positive signs were rejected with `ctrl_M_ind float mismatch`.

The coherent negative experiment retained valid evidence with `G2a=False` and `UNSUPPORTED`.

At the smaller scale \(-10^{-13}\), the comparator accepts the opposite paired signs because they lie below the absolute tolerance. Nevertheless, reconstructed adjudication correctly keeps G2a false.

That correction works.

### New successful attack

For both regulators:

1. Multiply every scalar, Dirac and balanced \(q_2\) `Hq_seeds` array by \(-5\times10^{-10}\).
2. Reverse only the mixed component of the balanced array.
3. Reconstruct all affected raw, uniform, subtracted and paired summaries.
4. Derive P53C, regenerate both hashes and validate with full replay.

The essential mutation is:

```python
for regulator in ("trlog", "smooth_k0"):
    block = q2[regulator]
    for species in ("sc", "dirac", "mult"):
        h = np.asarray(block[species]["Hq_seeds"]) * (-5e-10)
        if species == "mult":
            h[:, 1] *= -1
        block[species]["Hq_seeds"] = h.tolist()
```

The summaries were subsequently rebuilt from those mutated arrays.

| Regulator | \(M_{\rm ind}\) from scalar + Dirac | Submitted balanced \(M_{\rm ind}\) | Maximum seed additivity error |
|---|---:|---:|---:|
| TrLog | −5.256018511734052e−12 | +5.256018511734085e−12 | 3.747992822939112e−11 |
| SmoothK0 | −6.512915102818191e−13 | +6.512915102818191e−13 | 4.7533361603930605e−12 |

**Observed result, with unmodified replay functions**

```text
validate_envelope(..., replay_pdes=True) = (True, [])
execution_valid = True
evidence_valid = True
G2a = True
track1_rule1_weak_field_passed = True
```

The corresponding coherent negative dataset produced:

```text
validate_envelope(..., replay_pdes=True) = (True, [])
G2a = False
Rule1 = UNSUPPORTED
```

The defect is S2672–2673:

```python
scale = max(1.0, float(np.max(np.abs(Amu))))
if float(np.max(np.abs((Asc + Adi) - Amu))) > 1e-10 * scale:
```

The unit floor permits a discrepancy larger than the entire physical signal. The subsequent reconstruction treats the contradictory balanced array as primitive evidence.

### Independent G1 bypass

The same defect exists in the Bloch species check at S2519–2521.

Adding `5e-11` to D4 \(L=8\) scalar `g0` produced:

- Reconstructed scalar-plus-Dirac vacuum response `4.999969882568678e-11`.
- Submitted balanced vacuum response `-3.0531133177191805e-16`.
- G1 vacuum threshold `1e-12`.

The envelope passed without changing saved P53C. Replacing the balanced value with the actual species sum yielded valid evidence, `G1=False` and `UNSUPPORTED`.

**Required correction:** Reconstruct balanced quantities directly from the species values for adjudication. Establish numerical error bounds relative to the underlying calculation and the relevant gate. A consistency tolerance must never authorize contradictory physical classifications.

---

# 3. High findings

## R4-H1 — Actual seed identities remain insufficiently bound

**References:** S244–252, 928–958, 1422–1457, 2412–2426, 2585–2615, 2703–2754. J71–78, 2379, 9722–11693, 13666–14651.

The following R3 attacks now fail with full replay.

| Attack | Observed rejection |
|---|---|
| T1 aggregate `passed=False` | Aggregate reconciliation |
| Corrupt canonical T1 expression | Canonical-expression mismatch |
| `mean_deg=1e9` | Invalid metadata |
| Negative graph parameters | Invalid metadata |
| Reversed `seed_ids` | Invalid metadata |
| Invalid crystal `L`, `ell`, `r_W`, `m0` | Invalid crystal metadata |
| Copy \(\xi=0\) TrLog into \(\xi=-1\) | Pairwise distinctness |
| Copy \(\xi=0\) SmoothK0 into \(\xi=-1\) | Pairwise distinctness |
| Reverse \(\xi=0,-1,r_W=0.5\) Hessian rows | Scalar baseline mismatch |
| D4 edge error `10` | Edge/maximum inconsistency |
| Corrupt shear mean or reverse scalar shear rows | Reconstruction/additivity mismatch |
| Rewrite closure or open seams | Derived provenance invalid |
| Rewrite G6 epistemic note | G6 evidence invalid |

### Successful row-reversal attacks

I reversed all three species' `Hq_seeds` arrays for both regulators while retaining ordered seed IDs and reconstructing the summaries.

| Control | Original TrLog paired \(\Delta\gamma\) SE | Reversed SE | Envelope |
|---|---:|---:|---|
| `remapT_c0F` | 0.5741696250947708 | 0.5803464312994522 | Accepted |
| `remapF_c0T` | 0.5804269460600661 | 0.5736780271559266 | Accepted |
| \(q_2\) | 0.499941019310625 | 0.6485167172520432 | Accepted |
| \(\epsilon=0.02\) | 0.00746094419420292 | 1.091038910834855 | Accepted |

All four retained the overall Rule1 pass.

The stencil-control uncertainty changes by roughly two orders of magnitude despite the claimed identical seed preparation.

For \(q_2\), the paired induced-coefficient SE also changes from `0.002636677173243064` to `0.002757052147837219`.

### Additional accepted mutations

- Principal D4 `mean_deg=319.0`, despite independently regenerated `2.2309846419947146`.
- T4 `scope_note` claiming that integrated Laue balance implies pointwise zero stress.
- Bloch `species_convention="no Dirac"`.
- A principal stationary case's internal `name` changed to `"Control"`.

The original v6 seed arrays independently reproduce. This is a provenance and validator defect affecting other admissible artifacts.

**Required correction:** Bind primitive measurements to independently trusted seed-level records or regenerate their deterministic preparations. Validate the remaining scientific metadata and scope statements.

## R4-H2 — Ordinary malformed sections crash both public validators

**References:** S2338–2357, 2453–2456, 2550–2553, 2818–2821, 3312–3314, 3533–3543, 3765–3767.

Minimal reproducer:

```python
del payload["results"]["P53B"]["P53B1"]
```

After rehashing, both public entry points raise:

```text
KeyError: 'curve'
```

The same result occurs when deleting `P53B2` or `P53B3`.

The integrity validator returns early with an execution error, an empty G6 error list and an empty reconstructed G6 dictionary. P53C interprets the empty error list as successful G6 validation and indexes `hy["curve"]`.

### Independent fuzzing

I executed 560 deterministic field mutations under `-W error`, covering malformed structures, missing fields, Boolean substitution, extreme finite values, oversized integers, NaN, infinity and excessive nesting.

| Entry point | Escaping exceptions |
|---|---:|
| `derive_p53c_matrix` | 224 |
| `validate_envelope` | 24 |

Every escaping exception in this suite was `KeyError('curve')` at S3542. The envelope's preliminary type and range checks explain the lower count.

The four original coherent R3 crash cases produced zero escaping exceptions or warnings.

| Original reproducer | v6 result |
|---|---|
| All-zero D3 TrLog mixed components | Valid evidence, G2a/G2b false |
| All-zero \(\xi=0\) spatial components | Valid evidence, undefined statistics handled |
| Single nonzero \(\xi=0\) spatial component | Valid evidence, undefined delete-one estimate handled |
| D4 common-box Hessians scaled by \(10^{-5}\) | Structured invalidity, reciprocal replay-domain rejection |

`NonExistentWarning`, a 5,000-digit warning line number, `error::a..b`, and `error::::²` were all rejected.

**Required correction:** Represent unevaluated G6 explicitly. Require a successfully populated reconstruction before entering G6 adjudication, including on every early-return path.

---

# 4. Medium findings

## R4-M1 — Statistical evidence remains weaker than the physical interpretation of a full Hessian

**References:** S1272–1304, 1362–1406, 3374–3404, 3572, 3672–3674.

Independent reconstruction confirms the original discrepancies.

| D3 regulator | \(H_{\phi\phi}/H_{\phi\psi}\) | Clock discrepancy |
|---|---:|---:|
| TrLog | 0.2280064751547761 | −2.511871353462286 SE |
| SmoothK0 | 0.24723742927578043 | −3.7896652062796936 SE |

Both pass the absolute `0.30` window. The regulators share the same graph realizations.

The paired \(q_2\) results are:

| Regulator | \(\Delta M_{\rm ind}\) | Paired SE | Standardized change |
|---|---:|---:|---:|
| TrLog | −0.0036683597105824496 | 0.002636677173243064 | −1.3912813247707665 |
| SmoothK0 | −0.0005427350747063521 | 0.00028855201323337005 | −1.8808916584040893 |

The v6 epistemic labels and open seams now accurately acknowledge these limitations. The acceptance windows still reward large uncertainties, and the softening condition remains a point-estimate test.

The attractive mixed-sign observations survive. Statistical equivalence of the complete Hessian remains unestablished.

## R4-M2 — All four factorial optics exist, but the archived comparison is not fully seed-matched

**References:** S1428–1450, 1479–1482, 2095–2100, 3415–3425, 3482, 3637–3640. J17271, 17488, 17551, 17614. O20, O26–33.

Direct 2D real-space Verlet independently reproduces all four optical responses.

| `remap_z` | `use_c0` | Seeds | Archived \(\gamma\) | Archived displacement ratio | Independent ratio |
|---|---|---:|---:|---:|---:|
| True | True | 16 | 1.1794407023203703 | 2.1443765820396448 | 2.1443765820396448 |
| True | False | 8 | 0.3602526638801945 | 1.3425787531343067 | 1.342578753134392 |
| False | True | 8 | 0.3089748309788964 | 1.2922592723069053 | 1.292259272306884 |
| False | False | 16 | 0.4261037088694559 | 1.4071768564323546 | 1.4071768564323972 |

The fixed-target separation claim is numerically correct. The two off-diagonal controls differ from \(\gamma=1\) by approximately 107.63 and 150.93 reported jackknife SE.

The matrix's identical-seed wording remains inaccurate.

I independently restricted all four preparations to seeds 0–7 and reran the optics.

| Preparation | Eight-seed \(\gamma\) | Jackknife SE | Eight-seed displacement |
|---|---:|---:|---:|
| T,T | 1.1295245338880135 | 0.576653803016586 | 2.0956335543300506 |
| T,F | 0.3602526638801945 | 0.005943770483751017 | 1.342578753134392 |
| F,T | 0.3089748309788964 | 0.0045785792508858895 | 1.292259272306884 |
| F,F | 0.4246744403463772 | 0.022909131691892758 | 1.4057750482893325 |

The qualitative separation survives the corrected comparison.

The off-diagonal paired changes relative to the principal eight-seed estimate remain only about 1.34 and 1.41 paired SE. Optical propagation uses the ensemble-mean Hessian and independently normalized \(|U(0)|=0.008\). It supplies no optical sampling SE.

## R4-M3 — G6 arithmetic integrity remains incomplete

**References:** S2221–2243, 3246–3293, 3533–3549. J18217–18265.

The producer explicitly calculates

\[
c_{\mathrm{loc}}=\frac{c_{\mathrm{coord}}}{Na}.
\]

The validator reconstructs the maximum from submitted local speeds without independently calculating that identity.

Two executed attacks demonstrate the gap.

1. Setting the first clock and corresponding coordinate speed to zero preserves `g6_evidence_valid=True`, although the prescribed local-speed quotient becomes undefined. G6 fails physically.
2. At load `0.98`, multiply the coordinate speed by \(1+8\times10^{-13}\), retaining the submitted local speed and maximum.

The reconstructed local-speed error in the second experiment is `8.000267115448878e-13`, exceeding the G6 threshold of `1e-14`.

Nevertheless:

```text
validate_envelope = (True, [])
g6_evidence_valid = True
G6 = True
Rule1+2B = COMPATIBLE_PRESCRIBED_BENCHMARK
```

The coordinate-product tolerance exceeds the local-speed gate tolerance.

The archived G6 curve itself is consistent. All five prescribed points reproduce, and the weak-field ratio is `1.9997500349950887`.

**Required correction:** Reconstruct local speed from the coordinate speed and nonzero clock/reach product. Evaluate the maximum and gate from that reconstruction.

---

# 5. Low findings

## R4-L1 — A validated undefined statistic can still crash stdout

**References:** S2652–2665, 3777–3789, 3823–3827.

After coherently setting the D3 TrLog balanced mixed components to zero, delete the resulting undefined `raw["H_ss_over_H_ps"]` key.

The validator compares through `.get()`, accepting a missing key in place of explicit `None`.

Observed:

```text
validate_envelope = (True, [])
Rule1 = UNSUPPORTED
format_stdout = KeyError('H_ss_over_H_ps')
```

The original zero-\(H_0\) reproducer now prints `undef` correctly.

The `n_workers_used=9999` attack produces both a cap violation and digest mismatch. Rehashing still leaves the cap violation. The overstated crash-proof header has been removed.

Changing top-level `runtime_s` to `1` retains both hashes and passes despite the archived P53B runtime of `1650.5076762689278` seconds.

## R4-L2 — Matrix explanatory text contains hard-coded numerical conclusions

**References:** S3430–3443, 3572, 3639, 3645, 3651, 3815.

I submitted a D4 rotated-connection residual of `9e-14` and a maximum positive-link error of `4.9e-5`, consistently updating the reported ratios.

The resulting zero-connection ratio was `880.4596261827774`.

The envelope and G4 passed, yet the generated spin-control note still claimed a ratio above \(10^3\) and rotated covariance below \(10^{-14}\).

The original archived measurements satisfy both stronger statements. The general adjudicator can emit those statements for evidence that does not.

## R4-L3 — Synchronization diagnostics require more precise labeling

**References:** S1847–1855, 1935–1963, 1993–1995. J18157–18213.

The function docstring still says “2-pass synchronized constraint update.” The implementation performs five passes.

`max_sync_field_res` samples only \(U\), at 20 reporting steps. The frozen case emits zero because the diagnostic is skipped. Its independently calculated final residual against the instantaneous live constraint is `0.014812861136024397`.

The frozen preparation intentionally violates that live constraint. Its recorded zero should be labeled unevaluated. Likewise, `max_dU_from_t0` is the spatial maximum at the final time.

---

# 6. Independent scientific verification

## Artifact integrity

All seven requested live and canonical digests independently reproduce.

| Artifact | SHA-256 |
|---|---|
| Probe 53 script | `2df466c210e77816e767d8e016a564f88c5ddd04bad168dd0449597442454324` |
| Probe 53 JSON | `6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390` |
| Probe 53 stdout | `d44f0c04e1cefffccbe13b37bfee501f3a9f1e1aef2125d079bfcc4d4ba0326d` |
| Probe 53 payload | `9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f` |
| Probe 53 envelope | `f9808bafdaa67fecd313006be9dea824c4d3a4d7b2666d02aba501bda2be85f5` |
| Probe 52 JSON | `c1a8947e2a4ca58dfcb27efbf182242e03a0bdbe5d928fa003cf651e3f2b7364` |
| Probe 52 payload | `9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa` |

The upstream values at U465–467 independently agree with J15–22.

- \(M_+=0.013955134294380604\).
- \(M_\times=0.013752620902561173\).

Default envelope validation returned `(True, [])`. Regenerated stdout matched the archived text exactly.

For repeated mutation tests, I memoized independent, identical-argument PDE replay calls in memory. The original envelope and decisive R4-C1 false-positive comparison were also executed with the unmodified replay functions.

## Symbolic and continuum response

**References:** S336–681.

Independent expansion confirms the cosine-amplitude Hessian

\[
H=-\frac{(d-1)M_Dq^2}{2}
\begin{pmatrix}
0&1\\
1&d-2
\end{pmatrix}.
\]

The conjugation, restricted second-order geodesic formulas, conditional zero-stress obstruction, linear angular selection rule and Schur-complement identities agree with the stated assumptions.

The three-point Bessel identity reproduces the archived maximum relative discrepancy `4.728455693558408e-14`. Independent higher-resolution integration reduces the discrepancy below \(4.45\times10^{-16}\).

I independently reconstructed all 14 continuum Bloch preparations using Fourier multiplication matrices and direct spectral traces. The maximum absolute Hessian/vacuum-response difference was `3.469446951953614e-12`.

| Mode | Independent D4 \(\gamma\) | Independent D5 \(\gamma\) |
|---:|---:|---:|
| 1 | 0.9750829602604842 | 0.4941451392025075 |
| 2 | 0.925863971106349 | 0.4856927306796892 |
| 3 | 0.8693067990920096 | 0.4735218948322286 |
| 4 | 0.8188750013156652 | 0.46062962246534156 |
| 5 | 0.7777168172216072 | 0.44851435304482334 |

The \(L=8,12,16\) scaling trends reproduce independently.

## Continuously rotated Spin(D) connection

**References:** S961–1182. J811–866.

I regenerated the deterministic coordinates, inverted the proper-volume map, constructed the Clifford matrices separately, integrated the original and transformed connections, and rotated the midpoint vector through its vector representation.

The independently integrated connection was

\[
A'(s)=S(s)A(s)S^\dagger(s)
-\frac{dS}{ds}S^\dagger(s).
\]

Using 400 RK4 steps per half-link:

| D | Independent `h1_err` | Independent `h2_err` | Independent Dirac covariance error |
|---|---:|---:|---:|
| 3 | 2.1812421540521875e−15 | 1.8013347191190246e−15 | 1.6136471996107275e−15 |
| 4 | 2.3442636121395565e−15 | 2.5065745787012616e−15 | 3.2854474513408042e−15 |
| 5 | 1.110223028626346e−16 | 5.551115123142308e−16 | 4.440939876195797e−16 |

Deliberately omitting the midpoint vector rotation produces residuals `0.1811699563819702`, `0.09056250160909951`, and `0.09573555216909024`.

The independent 20-edge, 1,024-step reverse integration gives:

| D | \(\xi=+1\) | Actual \(\xi=-1\) | \(\xi=0\) |
|---|---:|---:|---:|
| 3 | 6.3025259544592826e−6 | 0.08456558745198478 | 0.04112746232340564 |
| 4 | 5.846966061010739e−6 | 0.08657770514389251 | 0.043142521682956445 |
| 5 | 7.306563530511494e−6 | 0.08120970557023766 | 0.0406049278134725 |

Independent constituent-level reassembly errors were below \(1.38\times10^{-15}\).

### Remaining production approximation

Applying the first Magnus term directly to the continuously rotated connection on the same witness produces maximum half-link covariance discrepancies of approximately:

- D3 — `0.00033461345049282825`.
- D4 — `0.0009065739925999088`.
- D5 — `0.000002467743618868227`.

The new RK4 witness is genuine. General local-frame covariance of the production quadrature remains an acknowledged open seam.

## Finite-graph spectral regeneration

**References:** S689–960, 1185–1559.

I independently reconstructed the graph preparations from their deterministic coordinates, including the coordinate redistribution, constant-volume compensation, scalar Laplacian, half-link transport, kinetic and Wilson terms, spectral traces and finite-difference Hessians.

The independent implementation used a separate upper-triangular edge construction and 16-point quadrature. It covered all 248 distinct seed/momentum preparations, including shared uniform baselines.

| Verification | Maximum absolute discrepancy |
|---|---:|
| Independently regenerated scalar/Dirac Hessians | 3.174543961037557e−12 |
| All 252 archived Hessian summaries | 1.1368683772161603e−13 |
| Seed-level species additivity | 5.204170427930421e−14 |
| All 16 paired regulator/control summaries | 3.3306690738754696e−16 |
| Weighted graph degrees | 8.881784197001252e−16 |
| Independent crystal/RGG log-determinant shear | 3.82506526452886e−12 |
| Independent volume-map quadrature residual | 8.881784197001252e−15 |

The principal TrLog mixed-component significances reproduce as −7.649837144948822, −7.948608147805541 and −5.6508869349913615 SE for D3, D4 and D5 respectively.

The uniform mixed-response suppression factors are:

| Dimension | TrLog | SmoothK0 |
|---|---:|---:|
| D4 | 8.359369308291988 | 9.938076341676057 |
| D5 | 7.691363223302461 | 6.348824495480287 |

The fixed-box higher-density D4 preparation retains positive effective stiffness. The smaller transverse boxes retain negative point estimates. These comparisons establish substantial finite-size sensitivity.

Independent crystal shear reconstruction confirms opposite signs, approximately `−0.10325803` and `+0.03663736`.

## Stationary propagation

**References:** S1562–1830, 2000–2204.

Independent modal inversion, direct position-space propagation of all 12 massive-packet preparations, and real-space Verlet evolution of all 22 optical preparations give:

| Quantity | Maximum absolute discrepancy |
|---|---:|
| Modal source and potentials | 9.540979117872439e−18 |
| 1D fitted acceleration | 1.15445847e−14 |
| 1D endpoint | 2.66453526e−15 |
| Optical longitudinal travel | 5.32907052e−15 |
| Optical transverse displacement | 2.22044605e−15 |
| Optical energy drift | 5.66158276e−16 |
| Spectral backward fraction | 1.68559557e−19 |

The independent principal flat backward fraction is `6.150827568461244e-18`.

Matched optical step counts reproduce as 170 and 212 for the Bloch grids, 150 for D4 RGG and 168 for D5 RGG.

All three original refinement relabeling attacks, central flat travel spoof, D5 acceleration/endpoint spoof, D5 graph displacement spoof, unequal-mass preparation spoof, and reciprocal endpoint spoof were rejected.

The three R3-H1 mutations were also rejected:

- `gamma_at_origin=-1000`, with actual D5 ratio `0.49256377054124334`.
- `spectral_backward_branch_frac=1e-10`.
- Frozen `max_dU_from_t0=1e-12`.

The spectral threshold value `1e-12` was rejected. A frozen displacement of `5e-324` was rejected.

## Reciprocal five-pass dynamics

**References:** S1833–1997. J18015–18216.

I independently implemented a two-component canonical recurrence with complex Fourier projection, centered link energy, five integer-step constraint iterations and a separately constructed quadratic acceleration estimator.

| Preparation | Independent \(a_1\) | Independent \(a_2\) | Independent N3 error | Sampled \(U\) residual |
|---|---:|---:|---:|---:|
| Equal | +0.002444911065 | −0.002444911065 | 3.6271e−13 | 1.2143e−17 |
| Equal refined | +0.002444807121 | −0.002444807121 | 2.8510e−13 | 8.6736e−18 |
| Unequal | +0.003702904802 | −0.002413247704 | 0.011339038943610087 | 7.4940e−16 |
| Raw D4 RGG | +0.011119942292 | −0.011119942301 | 3.90997e−10 | 3.9899e−17 |
| Wrong sign | −0.002587309128 | +0.002587309128 | 2.6933e−13 | 2.6021e−17 |
| Discriminating live | +0.011608751907 | −0.011608751939 | 1.40396e−9 | 4.35066e−12 |
| Discriminating frozen | +0.009176230065 | −0.009176230095 | 1.64695e−9 | Unevaluated |

Maximum acceleration difference was `9.664144484666792e-15`. Maximum independent canonical charge drift was `1.3322676295501878e-15`.

I additionally evaluated the synchronized residual at every step for both fields. The largest live residuals were:

\[
\max|\delta U|=4.3506587221742166\times10^{-12},
\qquad
\max|\delta V|=4.2621045581725525\times10^{-12}.
\]

| Diagnostic | Archived | Independent |
|---|---:|---:|
| Live approach | 0.6419020770374679 | 0.6419020770374688 |
| Frozen approach | 0.5626671511651402 | 0.5626671511651482 |
| Relative difference | 0.14082024462997778 | 0.14082024462996312 |
| Timestep refinement | 4.251620301663366e−5 | 4.251620238027165e−5 |
| Unequal/equal acceleration ratio | 0.9870492790389144 | 0.987049279038703 |

The initial stress diagnostics reproduce within \(2.2\times10^{-17}\).

This is a meaningful discriminating feedback experiment relevant to the Newtonian free-fall question. Its prescribed coupling, restricted source, finite mode set and quasistatic metric selection leave universal draining-mouth free fall open.

## Adverse-outcome adjudication

All requested coherent adverse experiments were executed.

| Experiment | Execution | Derived evidence | G6 evidence | Physical outcome |
|---|---|---|---|---|
| Broken D4 scaling | True | True | True | G1 false |
| D3 determinant `0.009983604206834341` | True | True | True | G2a/G2b false |
| D4 RK4 error `0.02` | True | True | True | G4 false |
| Equal crystal polarizations | True | True | True | G4 false |
| Repulsive D5 | True | True | True | G1/G5a false, Rule1 unsupported |
| Coherent G6 clock/speed change | True | True | True | Rule1 passes, G6 false, combined unsupported |
| Inconsistent G6 clock/speed | True | True | False | Rule1 passes, combined invalid |
| Corrupted closure note | True | False | True | Rule1 invalid |

The coherent repulsive D5 experiment reproduces exactly:

- Measured acceleration `+0.0026217416735204815`.
- Predicted acceleration `+0.0026568928653043096`.
- Acceleration ratio `0.9867698121204439`.
- Central mean \(U\) `−0.007354519491085614`.
- Central delay ratio `1.496040463860391`.

The invalid-evidence explanatory note now correctly states that the weak-field gates are unadjudicated. Both unresolved spin and crystal control experiments emitted `None` for the corresponding unresolved gates.

---

# 7. Final gate disposition

| Gate | R4 assessment |
|---|---|
| G1 — Continuum Bloch | **SCOPED CLEAR** for archived numerical results. Certification vulnerable to R4-C1. |
| G2a — Raw signs and tested density survival | **SCOPED CLEAR** for archived observations. Certification vulnerable to R4-C1. |
| G2b — Finite-\(N\) dimensional ratios | **SCOPED CLEAR** for the specified numerical windows. Full Hessian equivalence unresolved. |
| G3 — Density and species controls | **SCOPED CLEAR** for measured fixed-target separation, subject to factorial qualifications. |
| G4 — Spin and shear | **SCOPED CLEAR** for the tested links, rotated RK4 connection and static shear witnesses. |
| G5a — Stationary propagation | **SCOPED CLEAR** for the specified scalar-wave benchmark. |
| G5b — Reciprocal feedback | **SCOPED CLEAR** for the density-only quasistatic recurrence. |
| G6 — Prescribed compatibility | Archived arithmetic verified. General certification remains defective. |
| P53C — Automated evidence certification | **NOT CLEAR** |

**Recommended disposition:** Retain the archived scientific measurements and their restricted physical interpretation. Suspend automated weak-field certification until the species-additivity false positive, seed-identity gaps, validator crashes and G6 arithmetic inconsistency are corrected.

**Repository changes:** None. **Commits:** None.