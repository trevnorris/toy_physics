# Probe 58 — Blind adversarial design audit R3

**Overall Design Verdict: `REVISE_BEFORE_GPT_PRO`**

**Severity counts: Critical: 3 | High: 8 | Medium: 3 | Low: 1**

**GCP disposition: HOLD.**  
**P57B disposition: DEFERRED.**

`probe58_v3` repairs several substantive mathematical defects. The Richardson stencil, continuous wall geometry, exterior stationary-root bracket, even-neutral map and optical package arithmetic survive independent verification.

Three critical defects remain. The action normalization admits an interpretation that annihilates the optical observable, the infinite-volume benchmark contract remains mathematically incomplete, and the joint-contact certificate still lacks a fully defined admissibility predicate.

I recommend one targeted revision before final GPT Pro verification.

All line references below refer to `research/substructure_gates/PROBE58_OPTICAL_AND_S02_PLAN.md` unless otherwise specified.

## 1. Disposition of all 23 R2 findings

| R2 finding | Disposition | R3 determination |
|---|---|---|
| D2-C1 | `PARTIALLY_RESOLVED` | Continuous extrema, crossings and widths repaired. Discrete wall resolution and nonnegative-mass projector handling remain open. |
| D2-C2 | `PARTIALLY_RESOLVED` | Five momentum integrations and quartic UV treatment added. Proper-time sign, truncation and quadrature contracts remain defective. |
| D2-C3 | `PARTIALLY_RESOLVED` | E2 maps, diagonal differentiation and contact scaling supplied. Background subtraction and complete response definitions remain ambiguous. |
| D2-C4 | `PARTIALLY_RESOLVED` | Validated exterior-root theorem passes. Central stationarity, contact domain and global vacuum requirements remain incomplete. |
| D2-H1 | `RESOLVED` | Exact Richardson weights and both published error coefficients independently verified. |
| D2-H2 | `RESOLVED` | Step discrepancy correctly demoted to a convergence diagnostic. |
| D2-H3 | `PARTIALLY_RESOLVED` | Conjugate pairing and residual-winding disclaimer pass. The matched contrast still does not uniquely isolate double winding. |
| D2-H4 | `PARTIALLY_RESOLVED` | Signed Fieller construction and closed equivalence margins improve the statistics. Simultaneous decision coverage remains incomplete. |
| D2-H5 | `PARTIALLY_RESOLVED` | The original Iso6 cycle is removed. The global denominator-gate wording and Phase 1A allowance introduce alternative dependency conflicts. |
| D2-H6 | `RESOLVED` | The normalized Weyl–Duhamel inequality, positivity protocol and unresolved fallback are supplied. Practical tightness remains an experimental question. |
| D2-H7 | `PARTIALLY_RESOLVED` | Gap intervals, unresolved cells and pole candidates are separated. Candidate-specific required traversals remain unspecified. |
| D2-H8 | `PARTIALLY_RESOLVED` | Harmonics, densities, mass pairs and metric coverage expanded. Covariance inversion and candidate-specific eligibility remain defective. |
| D2-H9 | `PARTIALLY_RESOLVED` | Canonical identity and regression coverage improved. Continuous certificate reconstruction remains underspecified. |
| D2-H10 | `PARTIALLY_RESOLVED` | Historical versus fresh preparation distinction substantially repaired. Exact replay fixtures and regulator-specific targets remain incomplete. |
| D2-H11 | `PARTIALLY_RESOLVED` | Optical counts and indivisible batching pass. Part B and the allowance still lack a consistent workload model. |
| D2-H12 | `RESOLVED` | Even E1a removes the neutral tadpole. E1b and charged calibrations are independently defined. Held-out stationarity remains a separate test. |
| D2-M1 | `RESOLVED` | Both ranks, raw odd-channel limitation and conditional uniform reconstruction pass. |
| D2-M2 | `RESOLVED` | Iso6 rotates the twist projector consistently with the wave plane. |
| D2-M3 | `PARTIALLY_RESOLVED` | Explicit estimators were added, but the dispersion and electromagnetic normalizations remain ambiguous or incorrect. |
| D2-M4 | `RESOLVED` | Sector excursions, total stiffness, positivity assumptions and full E2 metric structure supplied. |
| D2-M5 | `PARTIALLY_RESOLVED` | Observable-level TT ceiling supplied. Independent reference discretization and near-zero handling remain open. |
| D2-L1 | `RESOLVED` | Rational density and defining threshold expressions supplied. |
| D2-L2 | `PARTIALLY_RESOLVED` | Validator obligations and RSS limitations acknowledged. Several completeness and exactness claims remain premature. |

**Closure tally: 8 resolved, 15 partially resolved, 0 wholly unresolved.**

These are design dispositions. They confer no implementation or production-data clearance.

---

## 2. Independent Python verification

The following checks used `python3 -B -W error`, standard-library arithmetic, exact rational calculations where applicable, and explicit dependency-graph reconstruction.

### 2.1 Periodic wall geometry

**References:** 132–139.

For a prescribed height \(p=y\), the rising-face location is

\[
x(y)=\frac{L_4}{2\pi}
\arccos\!\left(
\frac{\operatorname{atanh}[(1-2y)\tanh B]}{B}
\right).
\]

The falling-face location is \(L_4-x(y)\).

For \(m_{\rm in}=-0.35\), the zero-mass height is exactly

\[
p_*=\frac{1.5}{1.85}=\frac{30}{37}.
\]

I independently obtained:

| \(L_4\) | \(B\) | 10–90% width | Each 95% plateau | Left zero | Right zero | Negative width |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 2.2 | 1.894354 | 3.437378 | 3.621579 | 8.378421 | 4.756842 |
| 12 | 3.0 | 1.417219 | 4.074166 | 3.464622 | 8.535378 | 5.070756 |
| 16 | 2.0 | 2.735557 | 4.317394 | 4.899672 | 11.100328 | 6.200656 |
| 16 | 3.0 | 1.889625 | 5.432222 | 4.619496 | 11.380504 | 6.761008 |

Every preparation attains the continuous extrema

\[
p_{\min}=0,\qquad p_{\max}=1,\qquad
m_{\min}=-0.35,\qquad m_{\max}=1.50.
\]

**The catastrophic R2 negative-core failure is repaired.**

Two qualifications:

- The \(L_4=16,B=2\) transition rounds to **2.736**, rather than 2.735, at three decimal places.
- The two nominally matched transition widths differ by approximately **0.2503%**.

The tabulated plateaus are threshold-defined regions. The analytic profile has no exactly constant open interval.

### 2.2 Richardson stencil

**References:** 51–56.

Independent exact rational evaluation gives

\[
\boxed{
\mathcal R_h[u]=
\frac{189u(0)-256u(h/2)+68u(h)-u(2h)}
{36h^4}
}
\]

with the following moments:

| Injection | Exact result |
|---|---:|
| \(1\) | \(0\) |
| \(t^2\) | \(0\) |
| \(t^4\) | \(1\) |
| \(t^6\) | \(0\) |
| \(t^8\) | \(-21h^4/4\) |
| \(t^{10}\) | \(-425h^6/16\) |

Additional checks:

- Distinct nodes: **13**
- Simultaneous-even polynomial rank through degree six: **12**
- Independent four-ray polynomial rank: **13**
- Eighth-order injection step-halving ratio: **16**
- Leading-error-to-step-discrepancy ratio: **81/65**

**PASS.** The corrected coefficient and weights are exact.

### 2.3 Validated-root predicate

**References:** 159–165.

For the R2 counterexample,

\[
U(x)=-1+10^{-12}x+x^3,
\]

take the width-\(10^{-10}\) bracket around \(10^{-6}\).

Exact rational evaluation gives

\[
U'(a)=3.9997000075\times10^{-12},
\]

\[
U'(b)=4.0003000075\times10^{-12}.
\]

Both endpoint derivatives are positive. The curvature and negative-depth conditions pass, while the required sign change fails.

I also tested genuine quadratic minima centered at \(s=-1,+1\). Both were accepted.

**PASS.** The new bracket predicate proves existence and uniqueness of a strict interior local minimum under the stated differentiability assumptions.

It does not establish the rest of the joint-contact certificate.

### 2.4 Frozen E1 and E2 maps

**References:** 143–153.

Every calibrated scalar quadratic has the form

\[
x_B(s)=x_0+bs+
\left(\frac{b^2}{4x_0}+0.05\right)s^2
\]

and therefore

\[
x_B(s)=\frac{(2x_0+bs)^2}{4x_0}+0.05s^2>0.
\]

Its discriminant is exactly \(-0.2x_0\).

| Map | Independently verified result |
|---|---|
| Charged Kaplan | Minimum mass \(-0.35277777777777775\). Zeros at \(-0.6816348705324803,\ +0.570523759421369\). |
| E1a | \(m_n\in[0.60,0.9375]\). Both first derivatives vanish at the origin. |
| E1b | \(m_n\in[0.70,1.30]\). Scalar quadratic strictly positive for every real calibration coefficient. |
| E2a | \(m=0.80\). Scalar denominator \(4x_0=2.56\) correct. |
| E2b | Kaplan mass. Scalar denominator \(4x_0=0.81\) correct. |

Writing \(u=\ln\ell\), the corresponding homogeneous calibration equation is

\[
\boxed{
b=-\frac{m'(0)L_m+\alpha L_u}{L_{x_B}}
}
\]

with \(\alpha=0\) for E1.

The E1a neutral identity follows exactly:

\[
L_n'(0)=L_m m_n'(0)+L_{x_B}x_{Bn}'(0)=0.
\]

I additionally checked the calibration algebra against R1's analytic two-site log determinant, using link distances \(0.60\) for calibration and \(0.75\) for a distinct test preparation.

| Map | Two-site calibration \(b\) | Test-preparation slope |
|---|---:|---:|
| Charged | 0.04789628 | +0.22217409 |
| E1a | 0 | 0 |
| E1b | 0.29539676 | +0.11367856 |
| E2a, \(\alpha=0.10\) | −0.15225574 | +0.14476758 |
| E2a, \(\alpha=0.25\) | −0.38063935 | +0.36191896 |
| E2b, \(\alpha=0.10\) | −0.12953240 | −0.04496634 |
| E2b, \(\alpha=0.25\) | −0.39567542 | −0.44567698 |

These are analytic counterexample preparations, not predictions for `CAL_SPEC`.

**PASS for the frozen map algebra.** The example independently demonstrates why calibration stationarity does not transfer automatically to another graph ensemble.

Actual calibration coefficients and held-out responses require the future graph calculations.

### 2.5 Execution dependency graph

**References:** 90–118, 204–209.

Python topological sorting confirms a valid order exists:

```text
Local controls
    ↓
Phase 1A optical packages + B2 → B1 → B3
    ↓
G_A0, G_A1_prelim, G_A2_prelim
    ↓
Representative worker calibration
    ↓
Phase 1B packages
    ↓
G_A1_full, G_A2_full, G_A3
    ↓
Final classification
```

The explicit `Iso6` dependency cycle from R2 is gone.

However, independent cycle injection also confirms that requiring the final `G_A3` before preliminary equivalence tests creates a cycle. The Phase 1A allowance creates another conflict if it requires the postponed `A3_Dens_W6` calculations.

**CONDITIONAL PASS.** The intended optical ordering is acyclic. The complete written execution contract still needs reconciliation.

---

## 3. Independent audit of every §7.1 package

### 3.1 Method

I recomputed site counts from the geometries and density multipliers, checked primary and diagnostic shard counts, and used the five supplied timing anchors with cubic extrapolation elsewhere.

For optical packages,

\[
H=\frac{13St_N}{3600},\qquad
H_{\rm ideal}=\frac Hw,
\]

\[
H_{\rm batch}=\left\lceil\frac Sw\right\rceil\frac{13t_N}{3600},
\qquad
M=w\left(0.50+\frac{N^2}{2^{20}}\right).
\]

For B packages I accepted the supplied aggregate thread-hours as assumptions and separately tested the equal-duration batching interpretation. Their actual heterogeneous timings cannot be reconstructed from the authorized evidence.

### 3.2 Complete recomputation

| Package | Shards | Workers | Batches | Thread-h | Ideal h | Batch h | Model GiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| P58_0 | 4 | 4 | 1 | 0.250000* | 0.062500 | 0.062500 | 2.000* |
| A1_Pol4 | 720+132 | 48 | 18 | 0.218443 | 0.004551 | 0.004615 | 24.949 |
| A1_Pol6 | 576+132 | 48 | 15 | 2.157827 | 0.044955 | 0.045717 | 28.805 |
| A1_Pol6_L4_6 | 288+48 | 48 | 7 | 3.317884 | 0.069123 | 0.069123 | 34.812 |
| A1_Pol8 | 162+27 | 48 | 4 | 3.479385 | 0.072487 | 0.073638 | 39.188 |
| A2_Mass_324 | 288+72 | 48 | 8 | 1.097200 | 0.022858 | 0.024382 | 28.805 |
| B1 | 856 | 48 | 18 | 0.799000* | 0.016646 | 0.016801† | 32.543 |
| B2 | 960 | 48 | 20 | 3.225000* | 0.067188 | 0.067188† | 39.188 |
| B3 | 1,020 | 48 | 22 | 1.710000* | 0.035625 | 0.036882† | 27.797 |
| Allowance | 20 | 48 | 1 | 5.000000* | 0.104167 | **0.250000** | **121.310‡** |
| A2_Mass_729 | 288+72 | 48 | 8 | 11.731200 | 0.244400 | 0.260693 | 48.327 |
| A3_Pol6_1p5 | 144+24 | 48 | 4 | 1.658942 | 0.034561 | 0.039499 | 34.812 |
| A3_Pol6_2p0 | 144+24 | 48 | 4 | 3.932307 | 0.081923 | 0.093626 | 43.222 |
| A3_Pol6_3p0 | 96+24 | 40 | 3 | 9.479669 | 0.236992 | 0.236992 | 56.041 |
| A4_Wave6 | 288+48 | 48 | 7 | 10.949120 | 0.228107 | 0.228107 | 48.327 |
| A4_Iso6 | 192+48 | 36 | 7 | 27.031885 | 0.750886 | 0.788430 | 59.090 |
| A4_Wave8 | 192+48 | 32 | 8 | 44.940652 | 1.404395 | 1.498022 | 67.258 |
| A3_Dens_W6 | 96+24 | 28 | 5 | 31.993882 | 1.142639 | 1.333078 | 70.764 |

\* Supplied assumptions without independently reconstructible timing or local memory measurements.

† Equal-duration approximation. A heterogeneous schedule could produce different results.

‡ Literal application of the specified 48-worker model at \(N=1458\). With only 20 simultaneously active workers, that model gives **50.545731 GiB**. The published 28.0 GiB requires a separate derivation.

**All 13 optical rows pass at their published precision**, including their geometry, worker caps, primary counts, diagnostic counts, thread-hours, ideal wall-hours, indivisible-batch wall-hours and four-matrix arithmetic.

The independent optical subtotal is:

\[
3474+723=\boxed{4197\text{ shards}},
\]

\[
H_A=151.98839527,\qquad
H_{A,\rm batch}=4.69592106.
\]

### 3.3 Published subtotal verification

| Quantity | Published | Independent calculation |
|---|---:|---:|
| Phase 1A shards | 5,305 | 5,305 |
| Phase 1A thread-hours | 21.254 | 21.254739 |
| Phase 1A ideal hours | 0.498 | 0.500099 |
| Phase 1A batch hours | 0.517 | 0.650846† |
| Phase 1B shards | 1,752 | 1,752 |
| Phase 1B thread-hours | 141.718 | 141.717656 |
| Phase 1B ideal hours | 4.124 | 4.123902 |
| Phase 1B batch hours | 4.478 | 4.478447 |
| Full-pass shards | 7,057 | 7,057 |
| Full-pass thread-hours | 162.972 | 162.972395 |
| Full-pass ideal hours | 4.622 | 4.624001 |
| Full-pass batch hours | 4.995 | 5.129292† |
| Two-pass shards | 14,114 | 14,114 |
| Two-pass thread-hours | 325.944 | 325.944791 |
| Two-pass ideal hours | 9.244 | 9.248002 |
| Two-pass batch hours | 9.990 | 10.258585† |

† Equal-duration interpretation using the assumed B thread-hours and corrected allowance batching.

The printed totals sum correctly from the printed rows. Their underlying workload assumptions remain incomplete.

At the assumed \$2.10/hour:

- Published arithmetic: **\$20.979**, correctly rounded to \$20.98.
- Recomputed illustrative cloud-only two-pass arithmetic excluding local `P58_0`: **\$21.280528**.
- Additional representative-worker calibration, if performed serially on the VM: approximately **\$1.19**.

Neither figure establishes a total expenditure ceiling. The disk allowance, claimed hardware capacity, measured timing provenance and current VM price cannot be independently verified from the authorized documents.

The three representative optical stencil lifetimes independently reproduce as **405.478272, 674.109776 and 959.816458 seconds**.

---

## 4. Critical findings

### D3-C1. The normalization can annihilate the optical experiment

**References:** 33–44, 84–102.

The action subtracts

\[
S_{\rm norm}=-\sum_\alpha N_\alpha
\left[2\operatorname{Tr}\phi(B_\alpha(0))
-\tfrac12\operatorname{Tr}\phi(Q_\alpha(0))\right].
\]

The document does not specify which background arguments are frozen in this subtraction.

Let \(D(s,A,g)\) denote the determinant contribution.

The literal same-background interpretation gives

\[
S(s,A,g)=D(s,A,g)-D(0,A,g)+S_{\rm contact}.
\]

At \(s=0\),

\[
S(0,A,g)=0
\]

for every optical field. Every electromagnetic derivative vanishes identically, including the quartic coefficients.

A corresponding ambiguity affects the TT-derived gravitational stiffness.

There is a second omission. Section 2.2 never defines the complete interacting `Q_50` operator or the optical scalar mass prescription across the mass sweep. R1 supplies a free momentum symbol, which does not uniquely determine the gauged operator.

**Required repair:** Freeze the subtraction as a reference value with explicit scalar, gauge, metric, twist and volume arguments. State exactly which raw determinant is differentiated for each observable. Publish the complete interacting \(Q_{50}\), standard \(H_j,Q_j,B\), and optical scalar matching rule.

### D3-C2. T4a/T4b still cannot serve as complete numerical reference calculations

**References:** 58–66, 180, 205.

The five-dimensional integration measure is corrected.

#### T4a has a proper-time sign defect

For the stated convention,

\[
\log Q=-\int_0^\infty\frac{dt}{t}e^{-tQ}
+\text{field-independent constant}.
\]

Consequently,

\[
[f^4]\operatorname{Tr}\log Q
=
-\int_0^\infty\frac{dt}{t}
[f^4]\operatorname{Tr}e^{-tQ}.
\]

Line 63 writes the positive integral. The scalar and fermion action weights must subsequently be applied consistently.

The same sign follows from the specified \(-2K_0(2a\sqrt{x})\) convention.

#### The regulator and momentum ladders are incompatible without further convergence controls

The stated exponential criterion requires

\[
k_{\max}>\frac{14\ln10}{2a}.
\]

| \(a\) | Required \(k_{\max}\) |
|---:|---:|
| 0.60 | 26.863493 |
| 0.30 | 53.726986 |
| 0.10 | 161.180957 |
| 0.05 | 322.361913 |
| 0.025 | 644.723826 |

The proper-time comparison approaches \(a=0\), while the specified Fourier ladder remains fixed.

The relevant longitudinal cutoff scales with \(Mq\). It collapses as \(q\to0\) at fixed \(M\). A finite mode ladder cannot independently establish the claimed low-\(q\) limit.

#### T4b's Gaussian tail argument is insufficient

A fourth momentum derivative already produces

\[
\frac{d^4}{dp^4}e^{-p^2/2}
=(p^4-6p^2+3)e^{-p^2/2}.
\]

At \(p=8\), its magnitude is

\[
4.704737501488486\times10^{-11},
\]

despite \(e^{-32}<10^{-13}\).

The quartic determinant contains derivative prefactors, products, momentum measures and inverse operators. The cited exponential alone supplies no integrated error bound.

At \(q=\pi/4,\ell=0.65,M_F=8\), the maximum longitudinal dimensionless momentum under the usual symmetric mode convention is only

\[
(M_F+1/2)q\ell=4.339325.
\]

Additionally, finite Gauss–Hermite evaluation of oscillatory Fourier integrals requires an explicit momentum-dependent convergence test.

**Required repair:** Specify signed determinant integrands, scalar matching, actual \(q\) ladders, mode growth with decreasing \(q\), integration domains, quadrature sizes, coefficient extraction, tolerances and failure outcomes. The assumed 0.25 local thread-hours remains unsupported.

### D3-C3. The affirmative joint-contact decision remains incompletely defined

**References:** 78, 143–165.

The exterior bracket is correct. The full certificate still omits:

1. An explicit admissible contact interval and physical restrictions on \(g,c,\lambda\).
2. Exact definitions of \(F,h,R,E_2,J_\pm\) and their normalization in the declared multi-sector action.
3. The central curvature requirement and actual central stationarity tolerance.
4. Whether exterior vacua must be global minima or selected metastable local minima.
5. Whether the depth-matching suprema must be attained and agree at the witness contact.
6. Treatment of calibrated uncertainty, central slopes and contact selection inside uncertainty replicates.

A positive numerical tolerance alone cannot establish exact origin stationarity. Whenever \(L'(0)\neq0\),

\[
h(s)=-\frac{L'(0)}s-\frac12L''(0)+O(s).
\]

The pole persists however small the nonzero slope is.

Furthermore, the supremum depth calculation is described alongside the witness predicate without an explicit requirement that the selected roots attain those depths.

**Required repair:** Publish one mathematical admissibility predicate with all domains, equality rules, central conditions, vacuum-selection rules and uncertainty requirements. Define the exclusion cover against exactly that predicate.

---

## 5. High-severity findings

### D3-H1. The wall is continuously correct but discretely uncertified

**References:** 132–139.

At baseline density,

\[
\rho_0^{-1/5}=1.4804286899486134.
\]

The four transition widths correspond to approximately

\[
1.280,\quad0.957,\quad1.848,\quad1.276
\]

nominal grain spacings.

These ratios alone establish neither success nor failure of resolution. The narrowest transition is below one nominal spacing, and the plan provides no measured graph-resolution criterion.

The sitewise extrema can differ from the continuous extrema.

There is also a deterministic domain error:

- \(m_{\rm in}>0\) gives no mass-zero location.
- \(m_{\rm in}=0\) gives one tangential zero at the center, with no sign change.
- Only \(m_{\rm in}<0\) supplies two distinct zero-crossing faces.

The mandatory face-projector rule is undefined for three of the twelve scan masses.

**Repair:** Define noncrossing controls, projector windows, minimum sampled plateau occupancy, transition coverage and comparison spectra at realized masses. Specify the tangential flux direction and low-mode subspace selection.

### D3-H2. The optical dispersion and stiffness estimators remain physically ambiguous

**Reference:** 102.

The proposed electromagnetic stiffness is

\[
Z_{\rm EM}=2[f^2]S/q^2.
\]

Here \(f\) is already the field-strength amplitude because \(A_1=f\sin(qx_0)/q\).

For a conventional local Maxwell action,

\[
S=\frac Z4\int F_{\mu\nu}F_{\mu\nu},
\]

the stated wave gives

\[
[f^2]S=\frac{Z\mathcal V}{4}.
\]

The proposed estimator therefore scales as \(Z\mathcal V/(2q^2)\), introducing a spurious momentum dependence.

Likewise, \(Q(0)_{q=0}\) is undefined for a disordered graph without a specified momentum projection. Subtracting two operator evaluations inside a single plane-wave expectation need not reproduce a dispersion slope.

**Repair:** Define volume-normalized electromagnetic coefficients, normalized graph plane waves, spin averaging, the zero-momentum reference expectation and the precise physical meaning of the `Q_50` contrast.

### D3-H3. The nominal three-harmonic covariance calculation becomes singular inside jackknife replicates

**References:** 125–128.

`BoxL12` has three harmonic measurements and four seeds.

Its full-sample \(3\times3\) sample covariance has rank at most three.

Each leave-one-out replicate retains three graphs and therefore has covariance rank at most

\[
3-1=2.
\]

The ordinary full-covariance inverse is necessarily singular in every such replicate.

Also, the five listed mass pairs do not cover the continuous E1/E2 trajectories, and the six-seed `BoxL8` candidates do not automatically inherit four-seed `BoxL12` eligibility.

**Repair:** Freeze a valid covariance-estimation and replicate-fitting procedure, together with candidate-specific interpolation, momentum, density and uncertainty rules. Retain unresolved status whenever transferring a fixed-\(q\) result to an IR candidate lacks justification.

### D3-H4. The complete statistical classification still lacks simultaneous coverage

**References:** 105–118.

Six Bonferroni-adjusted primary intervals are declared, but the actual classification uses nominal 95% intervals involving:

- Additional boundary and rotation preparations.
- Three quartic channels.
- Odd response.
- The crossed-density preparation.
- The heavy-mass preparation.

The document does not specify which adjusted or nominal intervals govern the final scientific claims.

Moreover,

\[
D_{\rm cone}/Y=X/Y+2
\]

when evaluated consistently. Its Fieller interval is exactly the shifted ratio interval. The two cone tests are redundant.

The wording “exceeds” for an odd-channel confidence set should explicitly reject any set not contained in its equivalence margin.

**Repair:** Enumerate the claim-level hypothesis families and publish the actual decision rule, including denominator signs, paired seed membership and unbounded secondary intervals.

### D3-H5. The written phase ordering retains two dependency conflicts

**References:** 105–112, 189–190, 205–208.

Line 105 conditions equivalence testing on `G_A3`, while line 208 computes `G_A3` after Phase 1B.

Strict application of that condition recreates a dependency cycle.

Direct preliminary Fieller testing with preparation-specific denominator checks avoids this defect.

Separately, the Phase 1A allowance covers sizes through 1458, despite the Phase 1A subtotal claiming \(N\le576\). The declared dispersion checks require Phase 1B data.

**Repair:** Define preliminary denominator gates locally. Split the allowance by phase and preparation. Distinguish local readiness measurements from completed Phase 1B science.

### D3-H6. Part B's scientific workload remains underdetermined

**References:** 125–153, 186–188, 202.

The arithmetic sums correctly:

\[
160+120+320+256=856,
\]

\[
384+576=960,
\]

\[
306+306+408=1020.
\]

The scientific inventory does not reconstruct from those integers.

| Component | R3 finding |
|---|---|
| B1a | 160 eigen-reuse tasks per operator. The second operator has no explicit task decomposition. |
| B1b | 120 tasks per operator under the stated preparation count. |
| B1c | 320 tasks cannot be derived from adaptive segment, seed, regulator and jackknife obligations. |
| B1d | \(8^2\times4=256\) passes for one grid. The E2 third-coordinate grid remains unpriced. |
| B2a | \(3\times4\times16\times2=384\) passes. Adaptive twist refinements and pole verification are additional work. |
| B2b | \(2\times4\times2\times12\times3=576\) passes for primary 3A. |
| E0 | Literal profile-node count \(17(6+4+4)=238\), compared with 306 listed. |
| E1 | Two maps and six seeds give 204 profile-node preparations before multiplicity processing, compared with 306 listed. |
| E2 | Two maps, two range parameters and six seeds give 408 profile-node preparations. The constant-boson diagnostic remains additional. |

The discrepancy could be explained by batching and reuse. The requisite batching manifest is absent.

**Repair:** Generate the scientific task inventory from the preparation definitions, including reuse groups and adaptive workload caps.

### D3-H7. The allowance violates its own indivisible-shard wall-time model

**References:** 189–202.

Twenty single-thread shards containing five thread-hours require at least

\[
\boxed{H_{\rm wall}\ge5/20=0.25\text{ hours}.}
\]

The published 0.110 hours is impossible under that specification.

The stated memory model also fails to reproduce 28.0 GiB for the listed maximum size and worker cap.

The three B-package batch times could represent conservative heterogeneous schedules. No supplied duration distribution permits independent verification.

The claimed less-than-\$0.50 disk charge has no storage-volume or retention calculation.

**Repair:** Specify actual schedulable task sizes, maximum concurrent memory classes, measured calibration costs and cumulative cloud commitments. Preserve the no-deadline rule.

### D3-H8. The validator still cannot reconstruct the proposed certificates

**References:** 166–169.

The expanded primitive list remains insufficient for independent reconstruction of:

- Multiplicity-dependent candidates and selected contact identities.
- The complete numerical map corresponding to `wall_profile_id`.
- Calibration and held-out replicate coupling.
- All-twist interval partitions, outward rounding and excluded-cell coverage.
- Individual stationary branches, barrier extrema and common-depth attainment.
- Continuous metric positivity and inter-node upper bounds.
- Reference solver discretization errors.
- Exact legacy optical estimator replay.

The canonical key omits an explicit multiplicity and contact coordinate. These may belong to a separate derived-result key, but that key must be defined.

The eleven regression categories are useful. Their existence as planned tests cannot establish certificate soundness.

**Repair:** Publish the primitive schema, derived-candidate identity, interval-cover verification rules and complete verdict truth table before implementing the validator.

---

## 6. Medium and low findings

### D3-M1. The matched winding contrast does not isolate only double winding

**Reference:** 30.

The difference between the matched four-sign and sixteen-holonomy averages retains

\[
(w_1,w_3)\in(2\mathbb Z)^2
\setminus(4\mathbb Z)^2.
\]

This includes \(w_1=6,10,\ldots\), mixed windings and corresponding negative values.

It isolates the polarization sectors divisible by two but excluded by the fourfold projector. Exact attribution to \(\pm2\) needs an additional winding-tail argument.

### D3-M2. Historical replay remains insufficiently pinned

**References:** 90, 108, 148–149.

The exact historical slope retained in R2 is

\[
-0.00022352407859360657
\pm0.00022245444543802766.
\]

The revised table gives a rounded slope without fully identifying its regulator-specific regression target.

The legacy eleven-node optical weights, historical seed identifiers, comparison tolerances per observable and calibration reconstruction are absent from the authorized evidence.

The intended separation of historical replay, revised estimation and fresh-seed testing is sound.

### D3-M3. The TT observable ceiling requires an independent error contract

**Reference:** 78.

The \(10^{-5}\) relative \(M_F\) ceiling is a substantive improvement.

Specify the reference mesh/tolerance convergence test, how its uncertainty enters that ceiling, and an absolute fallback when \(M_F\) approaches or crosses zero. The latter is relevant because §134 already documents preparations with stiffness consistent with zero.

### D3-L1. Several exactness and completeness labels remain premature

**References:** 1, 48, 130–143, 157, 173.

The profile is analytic with approximate threshold plateaus. Its matched widths are approximately equal. Section 7.1 remains a mixed measured-and-assumed planning model.

Use those qualifications consistently.

---

## 7. Required revision before GPT Pro

I recommend a narrowly scoped `probe58_v4` addressing the following items.

| Priority | Required revision |
|---|---|
| 1 | Freeze the observable-dependent subtraction convention, complete interacting operators and scalar matching. |
| 2 | Correct the proper-time sign and complete the numerical benchmark convergence contract. |
| 3 | Publish the full contact admissibility predicate, including central stationarity and global-depth conditions. |
| 4 | Repair the singular covariance procedure and candidate-specific IR eligibility. |
| 5 | Correct the optical stiffness estimator and define the discrete wall-resolution controls. |
| 6 | Reconcile preliminary denominator gates, simultaneous inference and phase-specific allowances. |
| 7 | Generate a reproducible scientific workload manifest and correct the allowance schedule. |
| 8 | Complete certificate reconstruction and historical calibration/replay specifications. |

## 8. Final referee disposition

**`REVISE_BEFORE_GPT_PRO` — 3 Critical / 8 High / 3 Medium / 1 Low.**

The strongest surviving results are the corrected Richardson stencil, genuinely sign-changing continuous wall profiles, validated exterior stationary-root theorem, even-neutral stationarity identity and fully reproducible optical package arithmetic.

The research direction remains viable. The remaining critical findings affect what mathematical observable would be computed and what a successful result would establish.

**No coding or GCP launch is recommended from this revision.** The design supplies no independent dynamical input for `E06-2` Newtonian free fall.

**Audit record:** No files modified. No commits created. No Git history or `_scratch/` inspected. No production computations launched. GCP expenditure **\$0**. One log extraction inadvertently displayed checklist material beyond §135. That material was excluded from the findings.