# Probe 59A — Independent scientific and software audit

## 1. Executive verdict

**NOT CLEARED** for scientific acceptance and archive-validator hardening.

The archived calculation is reproducible, the central microscopic operator algebra is sound within its implemented assumptions, and the guarded execution receipts are consistent. However, several physical conclusions exceed the measurements, and the validator accepts materially falsified scientific records when their manifests are regenerated.

| Audit axis | Verdict | Scope |
|---|---|---|
| 1. Microscopic operator algebra | **SCOPED CLEAR** | SmoothK0 normalization, orbit reductions, Clifford reductions, neutral susceptibility and gauge-covariant stencils on the production grids |
| 2. Wall mechanics and excitations | **NOT CLEARED** | Local stationary solutions supported. Nonlocal equilibrium, breathing interpretation, paired-stencil consistency and doubler interpretation remain unresolved |
| 3. Controls and determinism | **SCOPED CLEAR** | C1–C4 pass their actual tests. Both runs agree bit-for-bit after removing telemetry and its dependent digest |
| 4. Validator and manifest | **NOT CLEARED** | Original manifest detects mutations. Schema enforcement, scientific reconciliation and replay coverage remain incomplete |
| 5. Execution receipts and hygiene | **CLEAR** | All three guarded executions, sampled swap usage, stderr, current file digests and rendered summaries verified |

**Severity tally — 0 CRITICAL, 5 HIGH, 6 MEDIUM, 3 LOW.**

I inspected all 13 requested files directly, including the complete 3,532-line driver, both results documents, and all 43 runA4 resource samples. I performed additional small, read-only Python checks without launching another production computation.

The repository HEAD is `89bc02c4e33c8fa72a93a869158fdc2a3a928efa`. The four Probe 59A driver/archive files are currently untracked. No files were changed or committed during this audit.

### Evidence references

The following abbreviations identify exact paths throughout the report.

| Reference | File |
|---|---|
| **D** | `research/substructure_gates/utils/probe_3d_stage3_frontierA_p59a_discrete_grain_wall_mechanisms.py` |
| **R** | `research/substructure_gates/results/probe59a_discrete_grain_wall_mechanisms_results.json` |
| **M** | `research/substructure_gates/results/probe59a_discrete_grain_wall_mechanisms_manifest.json` |
| **S** | `research/substructure_gates/results/probe59a_discrete_grain_wall_mechanisms_stdout.txt` |
| **V** | `_scratch/s11c/p59a_v1_valA/stdout` |
| **L** | `research/substructure_gates/SYMPTOM_BRAINSTORM_LOG.md` |

---

## 2. Findings ranked by severity

### CRITICAL

None established. I found no evidence of corrupted archived production results, fabricated execution receipts, or a fundamental error in the production Clifford trace reductions.

### HIGH

#### H1 — The paired exact-trace minimum is demonstrably sensitive to cropping

**D:1938–1998, 2015–2029. R:778–854, 897–955. S:29–33.**

`A1_stiff_paired_eqp` receives `passed_W3=true` despite its exact trace having no interior minimum.

The stronger finding is that **cropping alone reverses the energy ordering**.

I independently calculated \(E(14)-E(12)\) from the archived tables.

| Paired calculation | \(E(14)-E(12)\) |
|---|---:|
| Original constrained local slab, \(N_w=64\) | `+0.0004510679676218293` |
| Cropped local slab, \(N_w=32\) | `-0.0001040156394370162` |
| Cropped exact 5D trace, \(N_w=32\) | `-0.00013398301968559068` |

The preference for \(D=14\) already exists before applying the nonlocal correction.

The exact measured central force at \(D=12\) is `+0.00036224580316301935`, still repulsive under the driver's convention.

The 64-to-96 convergence test addresses the unconstrained local solver. It does not establish convergence of the cropped determinant calculation. The changing endpoint values, removed exterior gradient energy, open-boundary contributions, and different Bloch resolutions remain uncontrolled.

The asymmetric one-hop candidate has better evidence. Its exact scan brackets a minimum at \(D=12\), with \(F(12)=-9.185821403889793e-05\). Even there, these are fixed-profile evaluations rather than a stationary solution of the nonlocal functional.

**Disposition:** Retain the paired candidate as a local mechanical survivor. Withhold the nonlocal equilibrium claim.

#### H2 — The paired candidate uses inconsistent bare neutral operators

**D:533–534, 1148–1161, 1480–1487, 1680–1687, 1922–1932, 1967–1976. R:747–756.**

Gate W2 uses

\[
K_{\rm bare}(q)=c_2 b_*(q)+c_4 b_*^2(q).
\]

The wall solver, Manton extraction and exact-trace bare energy instead use the nearest-neighbor Laplacian \(b(q)\), independently of the candidate's stencil.

At \(q=\pi\),

\[
b(\pi)=4,\qquad b_*(\pi)=16/3.
\]

For `A1_stiff_paired_eqp`, the bare-kernel discrepancy is `0.33333333333333326`.

The archived total W2 kernel there is `1.3527712934223315`.

The degree of freedom governing the neutral wall can legitimately have its own hopping law. That choice must be stated and used consistently across W2 and W3.

The paired `kappa_bare_asinh` also uses the nearest-neighbor formula. It is not the exact paired-stencil exponent.

**Disposition:** The reported W2 and W3 measurements do not currently describe one consistent paired bare action.

#### H3 — Gate execution can be bypassed while retaining a survivor verdict

**D:2923–3058, 3058–3104, 3144–3170, 2077–2125.**

I independently tested altered documents entirely in memory, recalculating both canonical digests.

The following replacement was accepted for a surviving candidate.

```python
gate_W3_slab_mechanics = {
    "executed": False,
    "passed_W3": True
}
gate_W4_excitations = {
    "executed": False,
    "passed_W4_chiral": True
}
```

The candidate retained `SURVIVED_FRONTIER_A_STAGE1_CONDITIONAL`.

I also changed `A3b_samesign` from its failed chiral verdict to a survivor by replacing its W4 record with the skipped-execution structure and changing the verdict. Offline validation accepted it.

The validator checks detailed gate contents only when `executed is True`. The verdict function subsequently trusts the supplied pass flags.

Replay repeats this weakness by conditionally comparing measurements only when both records contain the corresponding data.

**Disposition:** This is a direct scientific-verdict reconciliation failure.

#### H4 — Candidate identity and full replay remain incomplete

**D:2827–2868, 3112–3177, 3179–3230.**

The fixed parameter checks are useful, but computed `g_odd` parameters are only checked for finiteness. They are not compared with the canonical equal-pressure solutions.

I established that the offline validator accepts all of the following with regenerated manifests.

- `A1_stiff_paired_eqp.params.g_odd = 99`.
- Transplanting all four asymmetric one-hop gate records into the paired candidate while retaining the paired outer parameters.
- Manufacturing a paired interior exact-trace minimum at \(D=12\) with internally reconciled energy difference and minimum flags.

I additionally exercised the actual replay-comparison code using runB's independently archived records as the fresh-record fixture. This isolates the comparison logic without rerunning production.

| Mutation | Stratified comparator | Full comparator |
|---|---|---|
| Remove W3/W4 evidence from asymmetric survivor | Accepted | Accepted |
| Remove W3/W4 evidence from paired survivor | Accepted | Accepted |
| Paired `g_odd = 99` | Accepted | Accepted |
| Fabricated paired exact-trace minimum | Accepted | Accepted |
| C4 chirality `3.0` | Accepted | Accepted |
| Sampled \(K(0)\) increased by `0.0001` | Rejected | Rejected |

Every accepted case returned `replay_max_abs_diff = 0.0` and a passing swapped-table self-test.

These are comparator tests using the independent B archive, not a new live production replay.

**Disposition:** Full replay currently means all candidate keys with partial field coverage. It cannot certify the whole scientific payload.

#### H5 — The Section 139 breathing interpretation is contaminated by the translation mode

**D:1496–1543. R:373–401, 901–929, 1579–1607. L:3881–3882.**

The linear compliance calculation itself is correct:

\[
C_f(k)=f^\mathsf{T}H(k)^{-1}f.
\]

The interpretation requires considerably more care. In particular, the opposite load is not orthogonalized against the soft translation/pinning mode.

For \(c_4=0\), eigenvectors are independent of \(k\), and each mode has retention

\[
r_i(k)=\frac{\lambda_i}{\lambda_i+c_2 k^2}.
\]

Using the archived eigenvalues and compliance fractions, I derived bounds on the fraction of the zero-momentum opposite-load compliance carried by mode zero.

| Candidate | Pure mode-1 retention at \(k=0.05\) | Measured opposite retention | Mode-zero contribution to opposite \(C(0)\) |
|---|---:|---:|---:|
| Asymmetric one-hop | `0.8756058725092243` | `0.5237764765663958` | `43.03%–50.55%` |
| Paired | `0.9101589411042197` | `0.06409043630980843` | `94.39%–94.90%` |

The paired “breathing” compliance is predominantly the soft translation response.

There is a separate normalization mismatch. Section 139 reports together-load retention of `87.40%` at \(k=0.005\). Probe 59A defines its together-load denominator at that same momentum, forcing the displayed fraction to `1.0`.

The Section 139 target at \(k=0.05\) is `7.24%` together and `99.724%` opposite. None of the three survivors establishes that benchmark.

**Disposition:** Preserve the measured load responses. Withdraw any claim of reproducing the Section 139 compliance split.

---

### MEDIUM

#### M1 — The Manton identity is valid, but the extracted forces are only asymptotic estimates

**D:1266–1447, 1927–1934, 2019–2027. R:312–367, 839–895, 2421–2478.**

For the nearest-neighbor quadratic tail,

\[
2c_2(\cosh\kappa-1)=V''_M,
\]

and the discrete Wronskian gives the leading interaction

\[
E_{\rm int}(D)=-2c_2\sinh(\kappa)A_LA_R e^{-\kappa D}.
\]

The sign and normalization are correct. The driver's central-difference version is also correct.

However:

- The extracted amplitudes come from pinned two-wall profiles at \(D=22,24\), with one sample per tail at offset seven.
- The constrained solver returns a residual but discards it from the archive.
- The pass condition checks force signs at only \(D=8,14\).
- The reported prediction uses the continuous derivative of the exponential while the measured forces use a discrete central difference.

For `A1_stiff_asym_eqp`, at \(D=12\):

| Quantity | Value |
|---|---:|
| Measured force | `-0.0004181890346008424` |
| Predicted force | `+5.4546909523880624e-05` |

At \(D=8\), the prediction is `0.024207789245962324` against `0.004359154877147303` measured.

The paired tail estimate is especially sensitive to extraction distance. Substituting the archived \(D=22\) amplitudes gives \(D^*_{\rm pred}=11.927444623525473\), compared with `13.343075887538` from \(D=24\).

For MF2, I constructed an admissible piecewise-linear trial profile satisfying the same two hard pins and bulk clamps. At \(D=14\), its energy is `0.12105937618513224`, below the archived `0.16346795668736513`. This proves the archived constrained state is not the global constrained minimum.

MF2's unconstrained collapse survives this objection. Its constrained force curve needs branch-continuity checks.

#### M2 — W2 does not identify poles or branch cuts

**D:1651–1701. R:46–92, 1221–1267, 1335–1382.**

The classifications are assigned from finite-distance sign flips and bare coefficients.

- Two or more sign flips imply `OSCILLATORY_COMPLEX_POLE`.
- Zero bare coefficients imply `NONLOCAL_BRANCH_CUT_MONOTONE` when the flip criterion fails.
- Remaining stable cases receive `ISOLATED_REAL_POLE_MONOTONE`.

No complex-momentum continuation, singularity search, residue extraction or infinite-volume asymptotic discrimination occurs.

All available archived real-space ratios reproduce their corresponding effective decay rates exactly. Their interpretation as the slowest asymptotic singularity remains unverified.

For example, `A1_pure1L` has effective rates `1.1790463311309711` at \(w=8\) and `1.090224974758584` at \(w=12\).

The local positive-biharmonic characteristic equation does independently admit complex roots, supporting that mechanism qualitatively.

#### M3 — The negative-\(c_2\) candidate has no demonstrated transverse instability

**D:1480–1494. R:1393–1446.**

`A3a_lifshitz_neg` fails the monotonicity test, but every measured transverse eigenvalue is positive.

A stronger bound follows directly from the implemented Hessian:

\[
\lambda_{\min}(H(k))
\geq \lambda_{\min}(H_0)-\frac{c_2^2}{4c_4}
=0.0005067050548109215>0.
\]

Here \(L_w\) is positive semidefinite and \(c_4>0\).

Consequently, the implemented local Hessian is positive for every transverse momentum under its stated \(k^2\) prescription.

The negative wall excess energy `-0.027784827111443658` and width `1.889078853807618` still justify rejecting this preparation.

**The buckling interpretation is contradicted by the implemented Hessian.**

#### M4 — Kaplan threshold, bulk gap and doubler interpretation need correction

**D:835–850, 868–955. R:473–495, 1001–1023, 1679–1701, 1931–1945.**

The single-flavor Kaplan threshold is stencil dependent.

\[
W_\pi=c_W b(\pi)^2.
\]

| Stencil | Correct threshold |
|---|---:|
| One-hop | `0.823875` |
| Paired | `1.4646666666666666` |

The driver reports `0.823875` for both. The actual criterion involves \(y\phi_{\rm bulk}\), including its sign.

All reported opposite-sign Kaplan preparations remain inside their appropriate windows. Their qualitative chirality diagnosis survives.

The reported Kaplan `bulk_gap_L` is also only the \(k_w=0\) mass. For the asymmetric one-hop candidate, the \(k_w=\pi\) gap is `0.2571655834245291`, already smaller than the reported `0.5667094165754709`.

More importantly, the massless Yukawa doublet uses anticommuting flavor masses. Its homogeneous spectrum contains

\[
s_w^2+c_W^2b_w^4+y_F^2\phi^2.
\]

It has no Kaplan-style cancellation between \(y_F\phi\) and the Wilson term. The stated above-threshold interpretation does not follow for this operator.

The proposed \(E_0\sim c_W/D^4\) scaling is untested. Corresponding \(E_0D^4/c_W\) values are `334.41569668205926`, `350.61237529781073` and `159.03873745450755` for the three survivors.

Finally, the Kaplan \(H^\dagger H\) chirality sectors are isospectral. Selecting individual numerical eigenvectors inside their degenerate subspace makes chirality and edge classification basis dependent. Direct chirality-sector SVD would resolve this.

#### M5 — Homogeneous EM stiffness does not establish photon localization

**D:959–977, 1109–1141, 2032–2062. R:498–544, 1026–1072, 1704–1750.**

The homogeneous finite-momentum stiffness comparison is supported.

| Candidate | \(Z_L\) | \(Z_M\) | \(Z_R\) |
|---|---:|---:|---:|
| One-hop asymmetric | `0.0005890931516278179` | `0.006637257020404112` | `0.0005840664169063509` |
| Paired | `0.0014100056313780425` | `0.005043260344403157` | `0.0013971311560286603` |
| Positive biharmonic | `0.0005890931516278179` | `0.006637257020404112` | `0.0005840664169063509` |

Both exterior stiffnesses are positive. No inhomogeneous photon eigenproblem, exterior normalizability test or confinement mechanism is calculated.

The measurement uses \(q=2\pi/12\), with finite-field Richardson extrapolation. It does not establish the zero-momentum limit.

W4 acceptance depends exclusively on the two Dirac tests. EM measurements do not enter the survivor predicate.

#### M6 — Residual schema, numeric and tamper-suite weaknesses

**D:159–240, 2697–2715, 2731–2820, 2875–3100, 3243–3369, 3440–3449.**

I tested **21 independently constructed payload mutations**. Every one passed offline validation after regenerating its manifest. Every one failed against the unchanged original manifest.

Representative accepted mutations include:

| Mutation | Defect |
|---|---|
| `g_odd=99` | Missing solved-parameter binding |
| W1 minima `[null,null,null]` | Missing element validation |
| W2 decay rate `"garbage"` and empty Green array | Missing numeric and length checks |
| Missing required Manton record | Optionality bypass |
| `max_grad=90`, `converged="false"` | Truthiness and residual reconciliation |
| Negative zero-momentum Hessian with unchanged stability flag | Incomplete stability validation |
| Missing breathing record | Missing measurement schema |
| Duplicate/replaced exact-trace width | Missing grid identity |
| Wrong EM phase, mode, stencil and bosonic contribution | Incomplete EM reconciliation |
| Probability `2`, chirality `3`, empty spectrum | Missing physical bounds and spectrum reconciliation |
| C2 benchmark stiffness `-1` | Benchmark inputs unbound |
| C4 negative probability and edge count | Incomplete control reconciliation |
| C1 error exactly `1e-13` | Producer uses `<`, validator permits equality |
| Protocol `h_pitch=true` | Python Boolean/numeric equality |
| Tail amplitudes `±1e308` | Intermediate multiplication overflow |
| EM denominator `5e-324` | Intermediate division overflow |
| Missing later transverse grid entry after an earlier failing comparison | Short-circuit evaluation |

The manifest derivation itself correctly binds all candidate record digests. Its protection depends on preserving an independently trusted manifest.

The sampled swapped-table self-test directly compares a forged scalar against a fresh value. It never submits that altered sampled document through the complete replay-validation path.

The 16 original tamper tests genuinely pass, but they do not close these additional cases.

### LOW

#### L1 — Small periodic stencil edge cases

**D:671–699, 979–1004.**

The periodic paired \(D_*\) builder overwrites coincident two-hop destinations at \(N=4\). My independent antiperiodic comparison found a maximum matrix difference of `0.08333333333333333`.

The production sizes avoid this defect. Guard unsupported sizes or accumulate overlapping entries. Reject odd EM grids where the half-period symmetry reduction is invalid.

#### L2 — Incomplete numerical provenance and output validation

**D:2518–2538, 2646–2664, 3411–3437, 3467–3509.**

The validator does not read or validate the rendered stdout file. Its claim of exact stdout reconciliation is therefore too broad.

The current stdout does reproduce exactly. Numerical library versions, BLAS implementation and environment are absent from the payload. Thread defaults are set after NumPy/SciPy imports, although the guarded executions independently supplied single-thread settings.

#### L3 — Stale comments and misleading field names

**D:15–44, 1277–1292, 1489, 2328–2366, 2822, 3101. R:1932–1945, 2481–2509.**

Examples include references to 11 candidates instead of 12, obsolete Manton extraction distances, and a stability tolerance described as `1e-10` while the implementation uses `1e-9`.

`E2_next_distinct` need not be distinct. The same-sign multiplet has `E0=0.5031157927694909` and `E2_next_distinct=0.5031157927695563`.

MF2 even receives `positive_wall_tension=true` for the collapsed state's roundoff-scale energy `1.924992127094974e-16`.

---

## 3. Independent verification checks performed

### 3.1 Microscopic free energy and reductions

**D:248–282, 285–400, 407–664, 737–832, 1026–1107.**

For the implemented normalization of four real scalar degrees per Dirac flavor,

\[
F(x)=-2K_0(2a\sqrt{x}),
\]

\[
V_{\rm 1L}=2\left\langle F(Q_B)-F(Q_F)\right\rangle,
\]

with

\[
Q_B=B+m_s^2,\qquad
Q_F=\sum_\mu s_\mu^2+
(m_0+\alpha_f\phi+c_W B^2)^2+y_F^2\phi^2.
\]

The first and second SmoothK0 derivatives and scalar-gap quotient derivatives are correct.

The orbit weights are \(2^d d!/\prod_j n_j!\), divided by the full grid size. I independently verified the orbit counts and total multiplicities.

| Reduction | Orbits | Full multiplicity |
|---|---:|---:|
| \(B_4,\ M=12\) | 126 | 20,736 |
| \(B_4,\ M=16\) | 330 | 65,536 |
| \(B_5,\ M=16\) | 792 | 1,048,576 |

I independently evaluated all **32 archived homogeneous minima** using alternative momentum enumeration. Maximum absolute potential discrepancy was `9.71445146547012e-17`.

The transverse Clifford vector and \(\Gamma_w\) generate a two-dimensional Clifford representation appearing twice. This justifies the \(8N\rightarrow4N\) reduction, including when the Wilson mass does not commute with \(D_w\).

For homogeneous EM, spatially constant \(W_1\) and spectator momentum contribute scalar squared shifts. The two flavor blocks reduce to \(H_+^\dagger H_+\) and \(H_+H_+^\dagger\), which are isospectral. The \(k_0\) reflection is valid through the half-period translation for the implemented even-grid sinusoidal background.

My independent matrix tests used a separate Clifford representation.

| Maximum absolute discrepancy | One-hop | Paired |
|---|---:|---:|
| Open \(8N\) versus doubled \(4N\) spectrum | `2.6645352591003757e-15` | `5.329070518200751e-15` |
| Full \(8m\) EM versus repeated \(2m\) spectrum | `7.993605777301127e-15` | `8.881784197001252e-15` |
| EM \(k_0\) reflection | `4.440892098500626e-15` | `7.105427357601002e-15` |
| Full-grid \(M=6\) potential | `0.0` | `6.938893903907228e-18` |
| Finite-difference \(V'\) | `5.293786242699383e-13` | `2.1975355020929788e-14` |
| Finite-difference \(V''\) | `3.434947465352778e-11` | `1.6320463210039993e-11` |
| Independent open-boundary inhomogeneous trace | `5.551115123125783e-17` | `5.551115123125783e-17` |

### 3.2 Gauge-covariant stencil

**D:285–298, 702–734, 1035–1069.**

For a gauge-covariant shift \(T\), the paired operators are

\[
B_*=\frac52I-\frac43(T+T^\dagger)
+\frac1{12}(T^2+T^{\dagger2}),
\]

\[
D_*=\frac23(T-T^\dagger)
-\frac1{12}(T^2-T^{\dagger2}).
\]

Their Hermiticity, skew-Hermiticity and stated Fourier symbols follow directly. The two-hop link product transforms by conjugation, establishing exact lattice gauge covariance for the implemented unitary links.

Independent checks on an eight-site antiperiodic chain with nonconstant link phases gave:

| Paired check | Maximum discrepancy |
|---|---:|
| Hermiticity of \(B_*\) | `0.0` |
| Skew-Hermiticity of \(D_*\) | `0.0` |
| Gauge covariance of \(B_*\) | `4.440892098500626e-16` |
| Gauge covariance of \(D_*\) | `2.220446049250313e-16` |
| Zero-field \(B_*\) symbol | `3.111295105695976e-15` |
| Zero-field \(D_*\) symbol | `1.8647946556083845e-15` |

### 3.3 Nonlocal neutral Hessian

**D:518–664.**

The divided-difference second variation has the correct contact-plus-bubble structure. The split fermion vertex retains the Wilson/flavor commutator contribution.

For the anisotropic preparation, I independently assembled the real-space modulated bond Laplacian and skew derivative, including the exponential-link second variation.

Using \(M_\perp=4,\ N_w=8\), a five-point finite difference with step `0.003`, and \(q=0,\pi/4,\pi/2,\pi\), I obtained:

| Preparation | Maximum absolute Hessian discrepancy |
|---|---:|
| Split one-hop, \(\phi=-0.23\) | `5.594766656251762e-10` |
| Split paired, \(\phi=-0.23\) | `4.9848463898327644e-11` |
| Anisotropic one-hop, \(\delta=0.35\) | `8.419249672431128e-12` |

The anisotropic result extends the driver's C1 coverage beyond its existing \(q=0\) identity.

These checks support the unit-pitch production implementations. The general anisotropic formula is specialized to one-hop, unit-pitch vertices.

### 3.4 Newton solver, transverse Hessian and Manton arithmetic

**D:1148–1250, 1401–1447, 1451–1559.**

A separate 12-site positive-biharmonic test with clamped endpoints \((-2,2)\) gave:

| Check | Result |
|---|---:|
| Newton convergence | `True` |
| Maximum gradient | `2.5153490401663703e-16` |
| Energy from independent difference sums | `0.10479310884433647` |
| Energy discrepancy | `2.220446049250313e-16` |
| Directional gradient discrepancy | `4.85722573273506e-14` |
| Directional Hessian discrepancy | `4.044364843025505e-11` |
| Independently solved opposite retention | `0.9921930800908575` |
| Driver opposite retention | `0.9921930800908582` |

The independent direct inverse and spectral compliance calculations agree.

Across all four archived Manton preparations, recomputing the measured forces from the energy tables gave maximum discrepancy `0.0`. Recomputing the predicted net forces gave maximum discrepancy `8.673617379884035e-19`.

The \(c_4=0\) transverse eigenvalue shifts agree with \(c_2 k^2\) to within `3.885780586188048e-16`.

### 3.5 Independent EM linear response

I independently evaluated the homogeneous transverse response through the momentum-space second variation, including the Wilson-term seagull and bubble contributions. This uses a different method from the driver's finite-field Richardson extrapolation.

| Preparation | Independent \(Z_{\rm EM}\) | Difference from archive |
|---|---:|---:|
| One-hop L | `0.0005890931628984926` | `1.1270674714694562e-11` |
| One-hop M | `0.006637273250222484` | `1.622981837205023e-08` |
| One-hop R | `0.0005840664326410374` | `1.5734686557161703e-11` |
| Paired L | `0.0014100055378087032` | `-9.356933934265288e-11` |
| Paired M | `0.005043257983410863` | `-2.3609922940315275e-09` |
| Paired R | `0.0013971310644567826` | `-9.157187768477071e-11` |

The differences are consistent with finite-field truncation at the quoted precision. The stiffness enhancement and nonzero exterior response are supported.

---

## 4. Review of all 12 candidate verdicts

| Candidate | Independent disposition | Evidence |
|---|---|---|
| `A1_pure1L` | **Diagnostic supported, mechanism overclaimed.** Three minima and increasing trial energy are measured. Necessity of bare stiffness and branch-cut identification remain unproved. | R:4–158 |
| `A1_stiff_asym_raw` | **Pressure imbalance supported.** Center displacement `-17.939476914603492` is a static relaxation result. Unique necessity of warp and actual time evolution are unproved. | R:564–686 |
| `A1_stiff_asym_eqp` | **Strongest conditional survivor.** Local \(D^*=10.962502554416858\), positive Hessian and bracketed cropped trace minimum. Breathing and nonlocal stationarity remain open. | R:160–562 |
| `A1_stiff_paired_same_c` | **W1 rejection supported.** Three minima exist, but the middle phase is deeper by `0.005584946308145523` relative to L. | R:1092–1204 |
| `A1_stiff_paired_eqp` | **Local survivor only.** Bare-action inconsistency, crop-induced reversal, endpoint trace minimum and severe translation contamination. | R:688–1090 |
| `A2_bond_aniso` | **W1 rejection supported for the specified preparation.** One minimum at `0.3632790020768385`. The mass is independently changed to `0.25`, limiting direct comparison. | R:1206–1291 |
| `A3a_lifshitz_neg` | **Rejection supported by negative excess energy and insufficient width.** Transverse buckling is ruled out for the implemented Hessian. | R:1293–1470 |
| `A3b_biharm_pos` | **Conditional local survivor.** \(D^*=5.494890331960963\), excellent local box convergence. No exact nonlocal trace or measured oscillatory locking force. | R:1472–1768 |
| `A3b_samesign` | **W4 rejection supported.** Local slab survives, Kaplan \(E_0=0.17019499641858643\), no trapped chiral zero mode. | R:1770–2017 |
| `MF1_sym_partner` | **Control supported.** Exactly equal archived bulk energies and curvatures. | R:2019–2323 |
| `MF2_same_sign_1hop` | **Collapse supported.** \(D^*=0\), negligible energy and gradient. Constrained force branch requires qualification. | R:2325–2533 |
| `MF3_locked_mass` | **Control supported within its scan.** One minimum found over the chosen positive-mass domain. No universal locked-mass theorem follows. | R:2535–2620 |

For completeness, W1 does not explicitly enforce scalar-over-fermion mass ordering. I independently verified that ordering for every passing split preparation. The current measurements satisfy it.

---

## 5. Controls and determinism

### C1–C4

| Control | Archived evidence | Audit disposition |
|---|---|---|
| C1 algebra | Reduction error `2.1316282072803006e-14`, broken Clifford `0.5282635801468469`, FD kernel error `1.6038700922926807e-10` | Genuine test. Primarily one-hop and one selected preparation. |
| C2 Manton | Discrete relative error `1.4994824451196675e-05`, continuum error `0.6870444665841221` | Genuine and discriminating asymptotic benchmark. |
| C3 Ward | Pure gauge `1.8503717077085943e-13`, broken minimum `0.006933031604728149`, ratio `37468318261.921875` | Genuine pure-gauge test for both stencils. |
| C4 Kaplan | Kink `3.37603529962749e-06`, constant `0.5035018194135776` | Correct qualitative diagnostic. Degenerate-basis handling needs improvement. |

**D:2132–2485. R:2623–2695.**

My direct chirality-sector SVD found kink singular values `3.375603046215708e-06` and `3.3756030460799482e-06`. The positive-chirality state has interior probability `0.9999846444586871`. The negative-chirality partner peaks at layer zero.

This independently supports C4's physical interpretation.

### Determinism

The raw JSON comparison shows exactly 14 changed lines:

- Twelve candidate `wall_seconds` fields.
- One overall telemetry `wall_seconds`.
- One dependent `payload_sha256`.

Removing those fields gives literal byte equality. Independently canonicalizing the scientific payload after removing its timing fields gives the same SHA-256 for A4 and B.

```text
fcdf61c3a134005331d4b7d7493bad66d5e4c993c2e1410b657541d57008e032
```

The AST inspection found:

- `Assert` nodes — **0**
- Direct RNG calls — **0**
- Warning-suppression calls — **0**

All three guarded invocations used `python3 -B -W error`.

The determinism result is established for these runs and their numerical environment. Cross-library eigenbasis reproducibility remains open.

---

## 6. Archive, digest and execution verification

### Guarded receipts

Each directory below was inspected directly, including its `outcome.json`, `stderr`, resource samples and effective limits.

| Directory under `_scratch/s11c/` | Exit / child | stderr bytes | Limits verified | Samples | Maximum observed swap | Peak recorded bytes |
|---|---|---:|---|---:|---:|---:|
| `p59a_v1_runA4` | 0 / 0 | 0 | true | 43 | 0 | 66,203,648 |
| `p59a_v1_valA` | 0 / 0 | 0 | true | 17 | 0 | 65,835,008 |
| `p59a_v1_runB` | 0 / 0 | 0 | true | 44 | 0 | 66,281,472 |

The respective `outcome.json:2–11` fields match the child outcomes. All sampled memory-event counters were zero. The effective swap caps were zero.

### Independently recomputed digests

| Object | SHA-256 |
|---|---|
| Driver | `9bf1f84c059061121b3cdda06e6fd859f97cc4c893e98639be72fc0beaf7dc57` |
| Archived results file | `201b37a35757d5d73ff634841faf6549ddd8b0321d64bfd2e1447e6ed8eadeee` |
| Archived results payload | `b3e885b91bf7300d1ae5aed8cf6bb029305f40f69bfecc0495d1cc94e02a9662` |
| Manifest file | `4029b07434ab6308bd68eaf53554ac8bc31e3065a53a3822644c0237f8893480` |
| Manifest payload | `ee0984c1d1d67303749a0c7da71e6b76fcd100321181626092c44206e5266268` |
| Rendered stdout | `89b5c784d25ac38d0e90bf1b9eb78a48266ef62c590838b3d86062e4b22fe432` |

I independently reconstructed both A4 and B manifests, including all 12 record digests, controls and protocol. Both matched exactly.

Both rendered summaries matched their regenerated contents byte-for-byte and were exact suffixes of their respective captured execution stdout.

**V:2–30** correctly identifies the current results, manifest and driver. Its stratified replay covers exactly four candidates and reports `replay_max_abs_diff=0.0`.

I independently executed the supplied in-memory tamper suite and obtained an exact match to the archived 16-case validation report at **V:31–149**.

The archived files themselves are internally consistent. The validator findings concern its ability to certify altered or future archives.

---

## 7. Recommended remediation

### Priority 1 — Required before scientific clearance

1. **Unify the neutral bare action.** Explicitly choose the neutral hopping stencil and derive W2, W3, transverse stability and the appropriate tail equation from that same action.
2. **Resolve the paired trace endpoint.** Establish boundary and transverse-resolution convergence, extend the width scan through a genuine turning point, and distinguish constrained-profile energies from nonlocal stationary solutions.
3. **Correct breathing measurements.** Project out the translation mode, archive the full modal compliance contributions, and reproduce the Section 139 load definitions and reference normalization.
4. **Correct Dirac interpretation.** Use stencil-specific Wilson thresholds, actual bulk spectral gaps, chirality-sector SVD and a separate derivation for the flavor-doublet residual.
5. **Separate mechanical, nonlocal, chiral and EM verdicts.** A conditional local survivor must clearly identify which downstream tests were missing or unsuccessful.

### Priority 2 — Required before validator clearance

6. Derive a mandatory execution and measurement schema for every candidate from its canonical specification.
7. Bind solved parameters, enforce exact grids, reconcile residuals and flags, and validate all probabilities, spectra, crossing positions, energies, EM components and derived quantities.
8. Compare complete scientific records during full replay, including controls, with explicit field-specific tolerances and a narrow telemetry exclusion.
9. Preserve an independently trusted manifest digest and validate the rendered stdout itself.
10. Add regression tests for all 21 demonstrated mutation classes, including actual gate omission and transplanted measurements.
11. Reject nonfinite intermediate arithmetic, duplicate JSON keys, invalid API replay modes and unsupported stencil sizes.

### Priority 3 — Scientific strengthening

12. Measure constrained branch continuity, residuals and tail-amplitude convergence.
13. Replace pole and branch-cut declarations with measured finite-distance classifications until analytic or convergence evidence distinguishes them.
14. Test photon normalizability through an inhomogeneous response calculation before claiming EM localization.

---

## Final assessment

Probe 59A supplies useful evidence that a split-mass microscopic rule can generate inequivalent, equal-pressure, scalar-favored bulk phases and locally stable discrete walls.

**`A1_stiff_asym_eqp` is the strongest surviving preparation.** Its local equilibrium, positive Hessian, independently supported EM enhancement, localized Dirac diagnostics and bracketed cropped trace minimum justify continued investigation.

The paired candidate remains unresolved. The positive-biharmonic candidate is promising within the local model.

The present archive does not establish a self-consistent nonlocal wall with the Section 139 breathing response and localized photon physics. It also supplies no independent dynamical input for two-mouth Newtonian free fall.

**Final verdict — NOT CLEARED, pending scientific corrections and validator hardening.**