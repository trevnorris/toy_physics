# Probe 57A — Independent adversarial referee report R3

**Revision** `probe57a_v3`  
**Open seam** S02  
**Overall verdict** **FAIL**  
**P57B admission** **DEFERRED — zero certified survivors**

## 1. Executive assessment

Revision v3 makes substantial corrections to the R2 implementation. The reversed Chebyshev quadrature is repaired, the previously missed Wilson-band failures now suppress canonical observables, the hopping normalization is correct, and the optical and infrared calculations have substantially improved reporting.

**Three findings prevent acceptance of the complete falsification protocol.**

1. The standalone validator accepts a newly constructed, scientifically contradictory document promoting C1 to P57B.
2. The expanded response grids still omit demonstrably large sign reversals in the Wilson-band kinetic response.
3. The Einstein-frame decision procedure does not establish joint feasibility of the required inequalities at a common stationary vacuum pair.

The archived disposition is internally reproducible from its stored summaries.

| Disposition | Primary rows | Conditional sweep rows |
|---|---:|---:|
| Mandatory controls rejected | 6 | 0 |
| Non-controls rejected | 6 | 0 |
| Unresolved | 8 | 14 |
| Promoted | **0** | **0** |
| Total | 20 | 14 |

The six non-control rejections are defensible as **conditional, nominal-domain screening outcomes**. Their interpretation as rigorous exclusions of every physically admissible wall remains unsupported.

### Evidence and execution qualification

I restricted repository evidence to the six authorized files.

| Key | Artifact |
|---|---|
| P | [Locked plan](research/substructure_gates/PROBE57_SINGLE_RULE_GRAIN_PLAN.md) |
| R1 | [Round 1 report](research/substructure_gates/reviews/audit_probe57a_r1.md) |
| R2 | [Round 2 report](research/substructure_gates/reviews/audit_probe57a_r2.md) |
| S | [Revision v3 implementation](research/substructure_gates/utils/probe_3d_stage3_s02_p57a_single_rule_preflight.py) |
| J | [Archived JSON](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_results.json) |
| O | [Archived stdout](research/substructure_gates/results/probe57a_3d_stage3_s02_single_rule_preflight_stdout.txt) |

**Verification limitation.** The read-only filesystem prevented the mandatory numerical-job guard from acquiring its lock. Automatic approval review rejected the escalation requests with `approval request failed`. No exception to the guard requirement was received. I therefore completed the source examination, analytical derivations, in-memory archive arithmetic, AST inspection and validator unit tests using `python3 -B -W error`, but could not independently rerun the guarded BVP/IVP, graph eigensystems, or seed-level numerical production.

I distinguish those outstanding checks below. The demonstrated validator failure is independently sufficient for the overall verdict.

No tracked files were modified. No commits were created. No scratch contents or git history were inspected.

---

## 2. Disposition of every R2 finding

| Finding | R3 disposition | Assessment |
|---|---|---|
| **R2-C1** | **PARTIALLY_RESOLVED** | Quadrature orientation repaired. All polynomial moments through degree 10 pass. Picard contraction and mixed-direction transport order are analytically supported. Independent BVP/IVP replay remains blocked. |
| **R2-C2** | **PARTIALLY_RESOLVED** | Previously missed positivity failures now appear and suppress the affected statistics. Additional omitted sign reversals can be established analytically from archived data. |
| **R2-H1** | **PARTIALLY_RESOLVED** | Matched Box3 potentials and coupled jackknife implemented. Stationary-vacuum certification, common-contact feasibility and physical excursion-width correspondence remain incomplete. |
| **R2-H2** | **PARTIALLY_RESOLVED** | All ten specified R2 attacks rejected. New contradictory documents, including a fabricated promotion, accepted. Two uncaught exceptions demonstrated. |
| **R2-H3** | **PARTIALLY_RESOLVED** | All eight regressions and reported ratio uncertainties reproduce. Scope appropriately narrowed to a finite-box screen. Resolution sensitivity and same-seed covariance remain unresolved. |
| **R2-H4** | **PARTIALLY_RESOLVED** | Exterior endpoint lookup and positivity uncertainty improved. Promotion and rejection edge cases remain defective. |
| **R2-M1** | **RESOLVED** | Exact ordered-pair hopping conversion independently confirmed. |
| **R2-M2** | **PARTIALLY_RESOLVED** | Matched-box propagation improved. Calibration uncertainty, stationarity and numerical systematics remain conditional. |
| **R2-M3** | **RESOLVED** | Both optical denominator conventions and covariance-preserving linear statistic reproduce for all six channels. Finite-wave limitations are appropriately disclosed. |
| **R2-M4** | **PARTIALLY_RESOLVED** | Proof qualifications improved, including T6. Responsive neutrals and explicit total-action multiplicity pricing remain open. |
| **R2-L1** | **PARTIALLY_RESOLVED** | Generic companion requirement repaired. A positive R2 twist gap still prints as zero. |

---

# 3. Remaining and new findings

## CRITICAL

### R3-C1. Standalone validation accepts a fabricated P57B promotion

**References:** S:2216–2299, 2421–2486, 3448–4140.

I exercised the actual `main(["--validate-only", ...])` path using in-memory document and companion substitutions. Upstream file access was disabled. The script SHA remained authentic, and payload, envelope and companion bytes were regenerated for the mutations.

A fabricated C1 log document returned:

```text
VALIDATE_ONLY: structural_ok=True run_valid=True errors=[]
```

**Exit code 0.**

The accepted document included the following values.

| Field | Fabricated value |
|---|---:|
| \(MF(s)\) | 0.01 throughout |
| \(K_J(s)\) | \(10^{-6}\) throughout |
| \(h_0\) | 0 |
| Selected extrema | \(-0.75,+0.75\) |
| \(d_I\) | 0.015000000000000041 |
| \(R\) | 0.014806296419940287 |
| \(R_{\rm SE}\) | 0 |
| Eq. 2 LHS | 0.0000019777485977464623 |
| Eq. 2 RHS | 0.00007500000000000041 |
| Eq. 2 margin | 0.00007302225140225395 |
| Verdict | `KEEP_FOR_P57B` |

The fabricated survivor list contained `C1_Strict_SignedLinear_3A:log`.

#### Reproduction

Starting with the archived C1 log row:

1. Set its seven gravitational profile values to 0.01 and its seven kinetic profile values to \(10^{-6}\).
2. Set the raw homogeneous potential differences to zero at the origin, \(-0.001\) at \(s=\pm0.75\), and \(+0.05\) at the remaining scan points.
3. Set \(h_0=0\) and the minimum-stiffness uncertainties to zero.
4. Recalculate the profile summaries using the submitted Einstein evaluator.
5. Supply four identical jackknife \(R\) values.
6. Insert the new endpoint mass keys by copying the existing `3A|-0.02500000` gap record.
7. Update the verdict, reasons, survivor list, digests and companion.

The validator accepts the following simultaneous contradictions:

- C1's Box3 core kinetic response is \(10^{-6}\), while the unchanged IR record for the identical preparation reports \(0.0012684452446601908\).
- `R_min_over_admissible_c` remains **122.00553648322135**, while the promoted \(R\) is **0.014806296419940287**.
- `c_best_eq2` remains null despite a finite successful Eq. 2 evaluation.
- The copied gap records contain incorrect internal masses for their new keys.
- The original calibration remains associated with an incompatible fabricated potential.
- The claimed vacuum locations have nonzero Einstein-frame derivatives, as demonstrated in R3-H1.

These contradictions are detectable from the document itself.

The distinction between digest integrity and scientific validation is decisive here. A rehashed document cannot establish its own authenticity, but the validator can and should reject contradictory measurements, identities and derived quantities.

**Required correction:** Archive sufficient seed-level primitives, enforce shared-preparation identities, check every derived physical field and validate admission as a single coherent feasibility calculation.

---

## HIGH

### R3-H1. The expanded Wilson-band grid still misses large opposite-sign responses

**References:** S:1124–1148, 1370–1383, 1980–2032, 2080–2155, 2876–2897.

The original R2 failure is now visible.

| Candidate | Regulator | Sampled location | Archived \(MF_{\min}\) | Minimum-statistic SE |
|---|---|---:|---:|---:|
| C2b | log | +1.05 | −0.0386346388510779 | 0.08763311191906278 |
| C2b | K0 | +1.05 | −0.052822682625422765 | 0.09089032840921955 |
| C3 | log | +1.2 | −0.13762539720712946 | 0.16538637811031986 |
| C3 | K0 | −0.95 | −0.15130310423538898 | 0.16317686491352598 |

These support unresolved gravitational positivity. They do not establish statistically significant gravitational instability.

#### Independent omitted-point test

For the shared deep-negative mass map,

\[
m(s)=0.35+0.05s-1.6s^2,
\]

define

\[
s'=0.03125-s.
\]

Then

\[
m(s')=m(s),\qquad m'(s')=-m'(s).
\]

The kinetic estimator's fermionic contribution depends on the homogeneous mass and the square of the mass derivative. Consequently,

\[
K_F(s')=K_F(s)
\]

on every identical graph preparation, for either regulator and either Wilson operator.

The scalar contribution can be bounded independently. Both regulators obey

\[
|\phi''(x)|\leq x^{-2}.
\]

For K0 this follows from its positive proper-time representation with the ultraviolet damping factor bounded by one. The scalar wave-overlap matrices have total squared weight \(N\), giving the conservative bound

\[
|K_B(s)|\leq
\frac{4\rho}{q^2}
\left(\frac{x_B'(s)}{x_B(s)}\right)^2.
\]

I evaluated these bounds using the archived calibration, Box3 density and momentum.

| Candidate | Regulator | Archived \(s\) | Omitted \(s'\) | Enforced interval for omitted \(K_J\) |
|---|---|---:|---:|---:|
| C2b | log | −1 | +1.03125 | [−114.2772, −112.0541] |
| C2b | K0 | −1 | +1.03125 | [−115.8149, −111.3460] |
| C2b | log | +1.05 | −1.01875 | [80.7161, 82.8863] |
| C2b | K0 | +1.05 | −1.01875 | [79.2100, 83.4711] |
| C3 | log | −1.2 | +1.23125 | [−26.3055, −24.8454] |
| C3 | K0 | −1.2 | +1.23125 | [−26.7866, −24.8244] |
| C3 | log | +1.2 | −1.16875 | [79.5810, 81.1354] |
| C3 | K0 | +1.2 | −1.16875 | [78.9500, 81.2898] |

Intervals are rounded outward.

The most revealing case is C2b log:

\[
K_J(1)=6.915312584343654,
\]

\[
K_J(1.03125)<-112.0541,
\]

\[
K_J(1.05)=81.80118887569925.
\]

Both adjacent archived values are positive. The omitted response is strongly negative.

C4 inherits this structure multiplied by \(f_{\rm charged}\). C5's largest sampled tree coefficient adds approximately 1.94, insufficient to reverse the omitted negative kinetic response.

This establishes an additional grid failure without requiring another spectral solve. It does **not** independently establish a negative \(K_E\), whose conformal contribution can be positive.

The v3 unresolved classifications are appropriate. Describing the interior branch band as resolved is unsupported.

#### C1, C2a and C2c interior gaps

A useful independent result is available for the matched Box3 AP5 preparation.

Weyl's singular-value inequality gives

\[
|\sigma_{\min}(H(m))-\sigma_{\min}(H(m'))|
\leq |m-m'|.
\]

Using the archived minimum over the homogeneous scan and the covering radius of its **mass values**, including quadratic turning points, yields:

| Candidate | Archived minimum gap | Mass covering radius | Continuous AP5 lower bound |
|---|---:|---:|---:|
| C1 | 0.7012334694252589 | 0.0234375 | **0.6777959694252589** |
| C2a | 0.21530571239904525 | 0.07031250000000003 | **0.14499321239904522** |
| C2c | 0.45501863694762545 | 0.15000000000000002 | **0.30501863694762543** |

Conditional on the archived scan minima, an intervening fermionic gap closure is excluded on those Box3 AP5 realizations.

This result does not establish positivity of the gravitational or kinetic Hessians. Independent off-grid measurements of those quantities remain outstanding. It also does not establish an all-twist gap.

---

### R3-H2. Interior stationary vacua and joint contact feasibility are not certified

**References:** P:38–53, S:2301–2486, 2655–2720.

The revised implementation correctly evaluates

\[
U(s;c)=\frac{L(s)-L(0)+cs^2}{F(s)^{5/3}}
\]

and rejects boundary indices as stationary-vacuum candidates.

However, its test consists of comparisons with neighboring values on a 401-point grid. It does not solve \(U'=0\), test the derivative residual, or refine the extrema.

The fabricated promotion above provides an explicit counterexample. Its potential interpolant has \(L'(\pm0.75)=0\) at the nodal minima, and \(F=1\). At the selected Eq. 2 contact,

\[
c=0.0017776000000000016,
\]

the code labels the vacuum pair stationary even though

\[
U'(\pm0.75)=\pm0.0026664000000000024.
\]

A nearby stationary point may exist. The reported nodal pair is not that stationary solution.

#### Additional decision defect

The evaluator independently optimizes:

- the minimum \(R\);
- the maximum Eq. 2 margin.

It does not require the two successes to occur at the same contact and vacuum pair.

The logical distinction is

\[
(\exists c_1:\ R(c_1)<1)
\land
(\exists c_2:\ E_2(c_2)\geq0)
\]

versus the required

\[
\exists c:\ R(c)<1\land E_2(c)\geq0.
\]

The first condition does not imply the second. Endpoint gaps are additionally taken from the minimum-\(R\) pair.

The contact scan also samples 101 values inside the open interval. Its best result cannot establish violation over every admissible contact without interpolation and extremum error control.

**No archived operator row has a finite Eq. 2 margin.** Thus the present archive supplies no successful physical test of the revised stationary-vacuum pathway.

---

### R3-H3. Nominal-domain excursion rejections exceed the established physical scope

**References:** S:2270–2299, 2478–2486, 2740–2804.

I independently reconstructed the six finite excursions using the archived \(MF\), \(K_J\), field nodes, nonuniform three-point derivatives, piecewise cubic Hermite interpolation and 401-point trapezoidal integration.

| Candidate | Regulator | \(R\) | Two-SE screening statistic |
|---|---|---:|---:|
| C1 | log | 122.00553648322135 | 84.2108422149826 |
| C1 | K0 | 456.96068095036435 | 283.7575519463534 |
| C2a | log | 411.77861824947433 | 346.8687325718322 |
| C2a | K0 | 869.8238344645944 | 624.8003355975166 |
| C2c | log | 1200.7308722584626 | 1031.4655976949066 |
| C2c | K0 | 5751.365260935737 | 5269.085007436656 |

All six rows have `nominal_domain_empty_contact_interval`.

Their arithmetic passes. Their designation as complete wall-excursion rejections requires the additional assumption that the specified wall traverses the entire nominal interval within the reference proper-width budget.

Furthermore, every one of these rows reports a finite `R_min_over_admissible_c` even though its admissible contact set is empty. A minimum over an empty feasible set cannot equal the nominal-domain statistic.

The appropriate disposition is a conditional excursion screen, with the physical contact minimum left undefined.

---

### R3-H4. Verdict reconstruction retains unsupported promotion and rejection cases

**References:** S:2216–2299, 3258–3298.

The independent verdict-function tests confirmed improvements:

| Test | Result |
|---|---|
| Positive but uncertain \(MF\) | `UNRESOLVED_PRE_BVP` |
| Zero exterior gap | `REJECTED_PRE_BVP` |
| Null Eq. 2 margin | `REJECTED_PRE_BVP` with no-interior-vacua reason |

Remaining defects include:

- A null Eq. 2 margin caused by an invalid jackknife replicate is indistinguishable from demonstrated absence of stationary vacua.
- Failure to demonstrate an exterior gap is a hard rejection, even where the measured gap is positive but below the 0.02 diagnostic threshold.
- A zero core twist gap does not independently veto promotion.
- The strict admission requirement \(R_{\rm LCB}<1\) is not enforced at equality.
- Candidate-specific IR eligibility is absent from the verdict function.
- A sampled negative Eq. 2 optimum can generate an over-all-admissible-contacts rejection without continuous optimization.

A synthetic row with \(R=R_{\rm LCB}=1\), zero core twist gap and otherwise passing fields returned `KEEP_FOR_P57B`.

The archived verdicts reproduce under the implemented rules. Those rules are insufficient as a general promotion safeguard.

---

### R3-H5. Standalone validation still accepts contradictory scientific records and raises uncaught exceptions

**References:** S:3448–4140, 4142–4180.

#### All ten R2-H2 attacks

| Rehashed mutation | R3 result |
|---|---|
| Negative gravitational profile with unchanged positive summary | Rejected |
| Fabricated optical self-dual coefficient | Rejected |
| Duplicate sweep parameter | Rejected |
| Periodic twist replacing AP5 | Rejected |
| Failed BVP magnitude retaining success | Rejected |
| Impossible Eq. 2 LHS | Rejected |
| Opposite curvature shifts making one curvature negative | Rejected |
| Incorrect matched momentum | Rejected |
| Deleted mandatory-control reasons | Rejected |
| Original zero-excursion, zero-gap fabricated C1 promotion | Rejected |

The previously identified bypasses have been substantially repaired.

#### New accepted mutations

Each of the following independently returned exit code 0 with `structural_ok=True` and `run_valid=True`.

| Mutation | Consequence |
|---|---|
| Fabricated C1 promotion described above | Invalid P57B admission |
| Set C2b \(MF_{\min}\) SE to zero and reconstruct verdict | Unresolved result becomes rejection |
| Replace four jackknife replicates with two identical values | Artificial zero uncertainty accepted |
| Shift all \(R\) jackknife replicates by −10,000 | Negative squared-excursion replicates accepted |
| Negative \(d_I\) uncertainty | Impossible uncertainty accepted |
| Change primary Box3 designation to BoxRes | Preparation identity lost |
| Remove calibration entirely | Essential fitted input disappears |
| Set calibration ratio to −1 | Inconsistent model accepted |
| Change internal endpoint gap mass and operator | False spectral identity accepted |
| Negative fermionic singular gap | Impossible measurement accepted |
| Modify C2b interior \(MF\) without changing its recorded minimum | Shared-profile inconsistency accepted |
| Replace C4 electromagnetic profile with negative values | Existing positive summaries retained |
| Set finite-difference extrapolation to −4 | G3 still passes |
| Change IR fermion component to −5 | \(K_J\ne K_B+K_F\) accepted |
| Change T5 repaired-chain singular gap to zero | Failed control still passes |
| Change T7 single-cone ratio to +1 | Contradictory optical theorem accepted |
| Change the numerical optical wavevector to zero | Finite-wave measurements misidentified |
| Set fitted slope to string `"NaN"` | Non-numeric regression accepted |
| Shift positive curvature references while preserving their sum | Changed standalone reference accepted |
| Replace IR scope note with a claim of thermodynamic convergence | Unsupported claim accepted |

Several failures arise from missing primitive measurements. Others are straightforward schema and cross-field consistency defects.

#### Uncaught exceptions

| Input | Uncaught exception |
|---|---|
| Negative `continuum_reference.d_I_sq_cap_ref` | `ValueError: math domain error` |
| 401-digit integer in `M50_cubed_ref` | `OverflowError: int too large to convert to float` |

The first occurs during the square-root reference check. The second occurs in `_is_real_num` during integer conversion. Both precede the broad scientific reconstruction exception handler.

**The zero-uncaught-exceptions requirement fails.**

---

## MEDIUM

### R3-M1. IR arithmetic passes, but isotropy uncertainty omits covariance

**References:** S:2924–3014.

I independently reconstructed the OLS fits from the three fixed-density first-harmonic measurements using the analytical regression weights.

| Candidate | Regulator | IR intercept | Intercept SE | Resolution ratio | Ratio SE |
|---|---|---:|---:|---:|---:|
| C1 | log | 0.001341455 | 0.000020963 | 0.943949 | 0.013316 |
| C1 | K0 | 0.001526040 | 0.000031589 | 0.872129 | 0.019326 |
| C2b | log | 0.000053658 | 0.000000839 | 0.943949 | 0.013316 |
| C2b | K0 | 0.000061042 | 0.000001264 | 0.872129 | 0.019326 |
| C2c | log | 0.000433402 | 0.000006687 | 0.988051 | 0.010824 |
| C2c | K0 | 0.001387561 | 0.000031798 | 0.844045 | 0.020921 |
| C3 | log | 0.000054918 | 0.000000800 | 0.987687 | 0.011015 |
| C3 | K0 | 0.000062505 | 0.000001229 | 0.900272 | 0.018264 |

All eight satisfy the submitted finite-box thresholds.

C2c K0 still changes by **−6.45362066753814 independent SEs** between Box2 and BoxRes.

The reported isotropy ratio uses Box3 measurements on the same realizations. Its propagated uncertainty assumes independence. For \(r=X/Y\), the correct first-order variance is

\[
\operatorname{Var}(r)\simeq
\frac{\operatorname{Var}(X)+r^2\operatorname{Var}(Y)
-2r\operatorname{Cov}(X,Y)}{Y^2}.
\]

The covariance term is missing. Its size cannot be reconstructed from archived marginal means and uncertainties.

G4 establishes a conditional AP5 finite-box screen. The archive correctly disclaims thermodynamic and continuum convergence.

---

### R3-M2. Calibration and leave-one-out uncertainty remain incompletely auditable

**References:** S:1390–1419, 2535–2690, 3128–3156.

The implementation now uses matched Box3 homogeneous potentials and co-varies the potential, gravitational response and kinetic response inside the leave-one-out estimator.

The six archived finite \(R\) replicate arrays reproduce the reported SEs to within \(2.85\times10^{-14}\).

However, J contains ensemble response profiles and selected replicate statistics. It omits the individual seed-level \(L(s)\), \(MF(s)\), \(K_J(s)\) and \(Z_J(s)\) arrays required to independently reconstruct the coupled leave-one-out calculation from the archive.

The revised Box3 C2c log out-of-sample residual is

\[
L'(0)=-0.00022352407859360657
\pm0.00022245444543802766.
\]

This is approximately 1.005 SE from zero. R2's larger residual concerned a different preparation.

Calibration uncertainty remains excluded downstream. Exact central stationarity remains unverified.

There is also a structural Eq. 4 qualification. For C2c log,

\[
h_0=0.32845779530943364,\qquad
c_{\rm hi}=0.32521795116206914.
\]

Under exact stationarity, the one-sided continuous limits of \(h(s)\) approach \(h_0\). Both suprema must therefore be at least \(h_0\). The smaller archived upper endpoint demonstrates the difference between a sampled maximum and the required continuous supremum.

The sampled rejection remains useful. It cannot establish the exact continuous inequality by itself.

---

### R3-M3. Eight-twist exterior gaps are improved but remain conditional diagnostics

**References:** S:1859–1887, 2696–2722, 3053–3098.

The endpoint mass lookup is repaired. I checked all 13 archived mass/operator records, their 78 seed-minimum entries, associated summaries and the endpoint mappings of all 30 operator-bearing primary and sweep rows.

| Candidate | Nominal endpoint masses | Worst archived exterior gap |
|---|---|---:|
| C1 | −0.025, +0.725 | 0.2703482347849892 |
| C2a | −0.70, −0.60 | 0.002566668064865529 |
| C2b | −6.15, −5.95 | 4.217592653978982 |
| C2c | +1.525, +1.825 | 1.646907237541807 |
| C3 | −6.15, −5.95 | 3.265841001462816 |
| C4/C5 | −6.15, −5.95 | 4.217592653978982 |

The analytical deep-mass lower bounds remain valid:

\[
g_{\rm 3A}\geq3.6423076923076927,
\qquad
g_{\rm R2}\geq1.3346153846153852.
\]

The archive stores per-seed minima over the eight twists rather than the eight individual singular gaps. Exact spectral replay remains outstanding.

For C2a, the positive measured exterior gap is below the imposed 0.02 screening threshold. That supports a failed margin test. It does not prove an exact gap closure.

---

### R3-M4. Multiplicity pricing and responsive neutrals remain open

**References:** P:29–31, 77–78; S:2319–2338, 2916–2923, 3154.

I confirmed that all 18 C4/C5 primary and sweep profiles reuse the corresponding C2b raw arrays.

The C4 transformation implements

\[
L_{\rm eff}=fL,\qquad
MF_{\rm eff}=(1-f)MF(0)+fMF(s),\qquad
K_{J,\rm eff}=fK_J.
\]

The C5 transformation adds the independently priced tree response.

For the plan's total action, dividing by \(N_{\rm mult}\) gives an effective contact coefficient

\[
c_{\rm eff}=\frac{1}{2gN_{\rm mult}}.
\]

Holding this coefficient fixed requires \(g\propto N_{\rm mult}^{-1}\). The implementation acknowledges that explicit total-action pricing and responsive neutrals remain open.

The conditional sensitivity calculations are useful. They do not complete the full C4 comparison prescribed by P.

---

### R3-M5. Numerical reference-solver success is unchecked

**References:** S:661–729.

The T1 reference path invokes `solve_bvp` and `solve_ivp` without checking their returned success statuses. A tolerance or mesh-limit failure can therefore leave a numerical solution that continues into the comparison.

The production solver documentation also describes its finite-order geodesic and spin calculations as exact. Its actual method uses Chebyshev collocation, ten Picard iterations and first-order Magnus half-link transport.

The formal order argument is sound under the stated shear expansion. A successful solver return, independently controlled discretization error and agreement at the measurement amplitude are separate requirements.

---

## LOW

### R3-L1. Positive twist gap still renders as zero

**References:** S:3355, O:24–25.

Generic filenames now require their companion unless the explicit bypass flag is supplied.

| Test | Outcome |
|---|---|
| `audit.json` without companion | Rejected |
| `audit.json` with `--allow-missing-stdout` | Accepted |
| Corrupted companion | Rejected |
| Duplicate JSON key | Rejected |
| Exact archived companion | Accepted |

Mass formatting and small IR uncertainty formatting are improved.

However, the R2 Wilson gap at \(m=-1.50\) is

\[
0.0002064546653185984,
\]

and stdout displays `0.000`.

Scientific notation remains necessary for small positive gaps.

---

# 4. Independent mathematical and numerical checks

## 4.1 Chebyshev orientation and Picard convergence

The revised Chebyshev transform uses the correct correspondence

\[
T_n(-\cos(k\pi/10))
=\cos(n(10-k)\pi/10).
\]

I independently evaluated every monomial moment from degree zero through ten.

| Quadrature | First moment | Maximum absolute moment error |
|---|---:|---:|
| `CHEB_WH1` | 0.12499999999999996 | \(4.17\times10^{-17}\) |
| `CHEB_WH2` | 0.375 | \(5.56\times10^{-17}\) |
| `CHEB_WF` | 0.5 | \(2.23\times10^{-16}\) |

The half-link reversal identified in R2 is corrected.

The computed discrete Green-matrix infinity norm is

\[
\|G\|_\infty=0.12499999999999979.
\]

The full quadrature weights are positive and sum to one. With the production bounds \(|\epsilon|\leq0.04\), \(q\leq\pi/2\), \(|\Delta x_{1,2}|\leq2\), a conservative infinity-norm Lipschitz bound for the discrete Picard map is

\[
\frac{0.04(\pi/2)^2e^{0.24}(4+48\cdot0.04)}8
=0.09284577394581<1.
\]

This establishes contraction of the discrete update for the stated preparation.

For mixed links, the leading spin generator has the form

\[
\Omega_1(s)=a(s)
\left(\Delta x_1\gamma_1\gamma_4
-\Delta x_2\gamma_2\gamma_4\right).
\]

Consequently,

\[
[\Omega_1(s),\Omega_1(t)]=0.
\]

The first omitted Magnus commutator begins at third order in shear. Symmetric Hessian extraction removes odd-order contributions, leaving an expected \(O(\epsilon^2)\) residual.

The archived mixed-link errors exhibit the corresponding behavior:

| Shear | Archived complete-block Hessian discrepancy |
|---:|---:|
| 0.04 | \(1.1993405019117276\times10^{-5}\) |
| 0.01 | \(7.543787816643999\times10^{-7}\) |

The archived 0.04-to-0.02 ratio is 3.98007177629332.

**Assessment:** The orientation repair and discrete convergence mechanism are supported. The reference BVP/IVP discrepancies above remain archived measurements pending independent guarded replay.

---

## 4.2 Exact hopping conversion

Let

\[
A=\operatorname{diag}(W\mathbf1)-W.
\]

The ordered-pair action is

\[
S_{\rm micro}=k_{\rm micro}\sigma^TA\sigma.
\]

The submitted tree convention gives

\[
\frac{S_{\rm tree}}{\mathcal V}
=\frac{K_{\rm bare}}{N\ell^2}\sigma^TA\sigma.
\]

Equating action densities yields

\[
\boxed{\frac{K_{\rm bare}}{k_{\rm micro}}
=\frac{N}{\mathcal V}\ell^2
=\rho\ell^2=0.0594140625.}
\]

The archived conversion agrees to floating-point precision.

The archived unit response is 0.9705092331325653, corresponding to the literal microscopic response 0.057661896234165316.

**R2-M1 is resolved.**

---

## 4.3 Optical quartic reconstruction

I independently reconstructed all 84 reported means and uncertainties associated with the six sets of optical seed triples.

| Channel | Symmetrized ratio | Literal ratio |
|---|---:|---:|
| Triangle | \(1.003847\pm0.024196\) | \(0.997589\pm0.034419\) |
| Boson K0 | \(-0.144518\pm0.023040\) | \(-0.144089\pm0.021498\) |
| Naive Dirac | \(0.478143\pm0.659664\) | \(-1.708458\pm2.434249\) |
| Equal-DOF 3A, \(m=1.5\) | \(-1.457691\pm0.204982\) | \(-1.552817\pm0.264567\) |
| Equal-DOF core | \(-1.812184\pm3.332983\) | \(2.189958\pm2.997339\) |
| C2b core | \(1.418732\pm4.558105\) | \(-7.021119\pm3.424876\) |

The maximum absolute discrepancy across the reconstructed statistics was \(8.89\times10^{-16}\).

The determinant linear self-dual statistic at \(m=1.5\) reproduces as

\[
-2.7368774414985236\times10^{-6}
\pm1.1504559467955536\times10^{-6}.
\]

The corresponding triangle statistic is

\[
-3.7154962582678314\times10^{-6}
\pm1.1590540259677438\times10^{-7}.
\]

The opposite-sign mixed coefficient is supported by the archived finite-wave measurements. The matched C2b core ratio is poorly constrained.

The preparation has \(q\ell=1.0210176124166828\). The uniform-field and single-cone interpretations remain conditional.

---

## 4.4 T1–T7 review

| Test | R3 assessment |
|---|---|
| **T1** | Cauchy–Schwarz coefficient, tension-depth algebra and Ricci normalization correct. Quadrature moments and Picard contraction confirmed. Exact numerical BVP/IVP replay outstanding. |
| **T2** | Square completion and reference-bound arithmetic correct. Independent proper-time numerical quadrature replay outstanding. |
| **T3** | Noncommuting Wilson-sign identities correct. Paired-affine exclusion follows from monotonicity and concavity for both regulators. |
| **T4** | Diagonal cancellation, log divided difference and tadpole balance correct under local-slot assumptions. Independent graph-level FD replay outstanding. |
| **T5** | Nonuniform operator expansion and contracting homotopy correct under stated hypotheses. Archived repaired-chain gaps agree with \(\sqrt{1.25}-1\) within \(2.23\times10^{-16}\). |
| **T6** | Integration-by-parts argument correct with the stated nontrivial mass region. Archived Bessel samples agree with the small-argument expansion through its first correction. |
| **T7** | Euclidean quartic continuation, simple-area coefficients, wave factors and self-dual cancellation correct. Finite-wave interpretation remains qualified. |

For T2, independent reference arithmetic produces

\[
f_{\max}=0.022142541015553796,
\qquad
f_{\min}=0.07685295331537878,
\]

\[
\left(\frac{\ell_s}{W}\right)_{\rm twofold}
\leq3.842527349548815,
\qquad
b_{\min}=0.9339059246064858.
\]

The conditional inert-neutral no-overlap obstruction survives R3.

For T7, the four-dimensional fixed-area coefficient is \(1/15\). The five-dimensional projected-area fourth-moment factor is \(3/7\), yielding \(1/35\). Both retain the simple-area ratio \(+1\).

---

## 4.5 Archive reconstruction summary

| Independent check | Result |
|---|---|
| Primary verdicts and reasons | 20/20 reproduced |
| Conditional sweep verdicts and reasons | 14/14 reproduced |
| Operator-bearing matched \(L(0)\) values | 30/30 reproduced |
| Contact upper endpoints | Maximum error \(1.74\times10^{-18}\) |
| Sampled gravitational minima | Exact agreement |
| Sampled kinetic minima | Maximum error \(8.89\times10^{-16}\) |
| Finite Hermite-integrated excursions | Maximum error \(4.45\times10^{-15}\) |
| Finite \(R\) values | Exact agreement |
| Jackknife \(R\) SEs | Maximum error \(2.85\times10^{-14}\) |
| Two-SE screening statistics | Maximum error \(5.69\times10^{-14}\) |
| Undefined canonical operator rows | 24/24 appropriately null under archived positivity flags |
| Eq. 2 margins | 30/30 null |
| Endpoint and core mass-to-gap mappings | 30/30 reproduced |
| Twist-gap aggregate statistics | Maximum error \(2.23\times10^{-16}\) |
| OLS intercepts | Maximum error \(5.43\times10^{-20}\) |
| OLS intercept SEs | Maximum error \(1.36\times10^{-20}\) |
| Reported ratio SE arithmetic | Maximum error \(6.94\times10^{-18}\) |
| Archived FD Richardson extrapolations | 4/4 reproduced |
| Optical triple statistics | 84/84 reproduced |

These checks establish archive arithmetic and internal relationships to the stated precision. They do not independently reproduce the underlying graph measurements.

---

# 5. Provenance and engineering hygiene

| Check | Outcome |
|---|---|
| AST assertions | **0** |
| Direct RNG imports | **0** |
| Direct RNG calls | **0** |
| Hardcoded fitted measurement or reference-target constants | None identified in numerical calculation paths |
| Script SHA-256 | Exact match |
| Canonical payload SHA-256 | Exact match |
| Canonical envelope digest | Exact match |
| Companion stdout | Exact byte reproduction |
| Duplicate JSON-key rejection | Passed |
| Generic missing-companion rejection | Passed |
| All ten R2-H2 attacks | Rejected |
| Additional contradictory documents | **Accepted** |
| Uncaught-exception requirement | **Failed** |
| Original upstream artifacts | Outside authorized evidence |
| Independent guarded numerical replay | Blocked |
| Two-run bit-exact determinism | Unverified |

### Exact hashes

**Script**

```text
5f88705a2e65ba45375b2e728c7c63b5757d4122b6c71b6281d1bdd6cbaed6f4
```

**Payload**

```text
31e23a6358f195d4152f0d996a401af830c202d8c5c08050e9f8976e595083d2
```

**Envelope**

```text
dd097d47d09883804ffd64eb7d371061c40a8a113da23c4df3ee8ce099e3cd24
```

**Companion stdout**

```text
c1e2d53d0ce332cfdcf0c9e1a3899c99a38f8fd6cedbba3a4bd1c5298499d21e
```

The script contains fixed theoretical identities, candidate parameters, numerical thresholds, upstream pins and literal presentation strings. In particular, the C0b stdout count `0/12` is hardcoded. I found no evidence that the archived measured response values or continuum reference values are injected as fitted numerical targets.

---

# 6. Gate-by-gate disposition

| Gate | Archived result | R3 disposition | Scope |
|---|---|---|---|
| **G1** — Symbolic, BVP and provenance | PASS | **NOT CLEAR** | Analytical corrections supported. Independent reference-solver replay and external pin verification outstanding. |
| **G2** — Mandatory negative controls | PASS | **SCOPED CLEAR** | Algebraic obstructions and archived control outcomes supported. |
| **G3** — Scalar Hessian and Ward checks | PASS | **SCOPED CLEAR** | Estimator algebra and archived FD extrapolations supported. Raw numerical replay outstanding. |
| **G4** — Finite-box AP5 IR screen | PASS | **SCOPED CLEAR** | Submitted finite-box thresholds reproduced. Isotropy covariance and physical IR convergence unresolved. |
| **G5** — Optical discriminator | PASS | **SCOPED CLEAR** | Archived finite-wave seed-level sign separation and quartic statistics reproduced. |
| **G6** — Complete Einstein-frame decisions | PASS | **FAIL** | Omitted response structure, incomplete stationary-vacuum feasibility and demonstrated fabricated promotion. |

The archived `6/6` gate count is reproducible as an implementation result. It cannot be accepted as independent certification of the locked plan.

---

# 7. Epistemic scope and final disposition

The scope statements in S:61–68 and J's open-seam records are appropriate.

I found **no unsupported claim in the submitted archive** establishing:

- P57B dynamical compact-\(U(1)\) Monte Carlo;
- a self-consistent coupled five-dimensional Einstein–scalar wall;
- real-time unitarity;
- fermion determinant-phase consistency or anomaly inflow;
- thermodynamic or continuum convergence;
- an all-twist finite-graph topological invariant;
- single-cone optical propagation;
- E06-2 live two-body Newtonian free fall.

The finite-graph gravitational response does not supply the independent dynamical input required for a 0PN free-fall derivation.

## Final verdict

**FAIL for `probe57a_v3` as a certified, promotion-capable pre-BVP falsification protocol.**

Retain the conditional continuum obstruction, negative-control algebra, corrected hopping conversion, reproduced finite-box regression arithmetic and finite-wave optical discriminator.

Before reconsidering admission, require:

1. Closure of the demonstrated fabricated-promotion and exception paths.
2. Mass-aware response sampling that includes reflected equal-mass partners and controls interpolation error.
3. Stationary Einstein-frame extrema with explicit derivative residuals and joint contact feasibility.
4. Seed-level reconstruction of the coupled jackknife and covariance-aware uncertainty propagation.
5. Independent guarded replay of the BVP/IVP and spectral measurements.

**P57B remains deferred. No candidate has earned promotion in R3.**