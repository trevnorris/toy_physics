# Probe 52 independent technical audit

**Verdict: NOT CLEAR — 0C/4H/5M/1L**

The archived calculations are reproducible, and the recorded hashes are correct. However, the evidence does not establish the claimed microscopic mechanism, and the validator accepts materially contradictory evidence.

## 1. Audit scope

All line references below use these files under `/var/projects/toy_physics/`.

| Reference | File |
|---|---|
| S | `research/substructure_gates/utils/probe_3d_stage3_gravity_mechanism_showdown.py` |
| J | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_results.json` |
| O | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_stdout.txt` |
| C | `research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json` |
| P | `research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json` |

The two upstream filenames specified in the request are absent. I inspected the actual pinned artifacts identified at S62–69 and confirmed their byte identity with Git HEAD `8d8e68e593dd65412c760ea929d74d476cd7a944`.

No repository files were modified. I performed independent in-memory verification checks without replaying the archived guarded production jobs.

## 2. High findings

### H1 — The WEP comparison uses the wrong observable

**S1493–1501, 2420–2429, 2458, 2769–2770; J549–555; O29.**

The script compares

\[
|\Delta\alpha/\alpha|=6.819301397983645\times10^{-10}
\]

directly with \(10^{-15}\), reporting a WEP violation factor of `681930.1397983645`.

MICROSCOPE constrains the differential-acceleration Eötvös parameter. Its reported Ti–Pt result is \([-1.5\pm2.3\text{ (stat)}\pm1.5\text{ (syst)}]\times10^{-15}\). A fractional change in electromagnetic coupling is a different observable. [MICROSCOPE final results](https://arxiv.org/abs/2209.15487)

A composition-dependent force calculation requires, at minimum,

\[
\eta_{AB}\simeq
\left|Q_A^\alpha-Q_B^\alpha\right|
\left|\frac{d\ln\alpha}{d\Phi}\right|,
\qquad
Q_A^\alpha=\frac{\partial\ln m_A}{\partial\ln\alpha},
\]

with the appropriate source and screening response. [Damour and Donoghue](https://arxiv.org/abs/1007.2792)

Candidate 4 additionally receives an assumed screening factor \(e^{-250}\). Neither its breathing-mode mass nor its response to an extended Earth source is derived.

**Remediation:** Derive composition-dependent accelerations using independently fixed couplings and a physical source profile. Mark G5 unevaluated until that calculation exists. Withdraw the numerical WEP violation and safety claims.

### H2 — The SR energy observable is mislabeled

**S511–518, 546, 575–603, 2369–2376; J100–175.**

The reported energy ratio is a frequency estimator,

\[
\frac{1}{k_w}\sqrt{\frac{\langle\phi,-\Delta\phi\rangle}
{\langle\phi,\phi\rangle}},
\]

while the actual conserved classical energy is computed separately.

I independently solved the discrete normal modes using the closed-form Verlet propagator. All five recorded velocity, frequency and clock measurements reproduced within \(2.2\times10^{-15}\).

At \(k_x/k_w=1.35\):

| Quantity | Value |
|---|---:|
| Reported energy ratio | 1.6794223182085042 |
| SR prediction | 1.6792757394047386 |
| Actual initial field-energy ratio \(E/E_{\rm rest}\) | 2.8128499586887292 |

The fixed-amplitude preparations do not hold wave action or particle number constant.

**Remediation:** Rename the quantity as a frequency ratio, or normalize the preparations to equal conserved wave action and measure energy and momentum directly. Reassess G1 accordingly.

### H3 — The unified candidate verdict combines independently imposed mechanisms

**S9–35, 925–931, 1394–1405, 1428–1432, 1547–1555, 2496–2514; J770–806.**

The six passing gates combine:

- Prescribed exponential lapse and spatial metric laws.
- A finite three-dimensional determinant model.
- A calibrated slab profile.
- An externally supplied RS2 Green function and brane-bending coefficient.
- An assumed screening mass.
- Prescribed Schwarzschild and Born–Infeld functions.

No calculation establishes that the graph generates those metric laws, the slab coupling, or the common nonlinear budget.

The three recorded seams at J757–761 are genuine and important. They do not cover all these independent assumptions. Stage C explicitly retains the Born–Infeld microscopic completion and dynamical frame-dragging calculation as open at C514 and C526.

**Remediation:** Separate conditional consistency tests from mechanism-derived gates. Require shared parameters and a demonstrated coupling between sectors before assigning a unified physical pass. Retain M-G1, M-G2 and E06-2 as open.

### H4 — Contradictory evidence survives validation and receives a passing report

**S1697–1737, 1959–1961, 1988, 2023, 2140–2146, 2210–2218, 2333–2335, 2457–2474, 2635–2641.**

Each mutation below independently produced:

- `validate_evidence_integrity` → `True`
- `derive_p52c_matrix()["run_valid"]` → `True`
- `validate_payload_envelope(..., True)` → `True`
- `format_stdout(..., True)` → `Overall RUN_VALID: True`

The ordinary payload digest was recomputed after each mutation.

| Reproducible mutation | Contradiction accepted |
|---|---|
| Set `p51_ref.arch2_gam_300k_500k=0` and `arch2_em_r_probe=999` | Pinned extraction disagrees with P |
| Multiply both warped \(r=150\) `g4_term` and `kk_term` by \(10^5\) | Incorrect Green-function normalization |
| Set warped \(r=4000\) `kk_term=0`, `gamma_ppn=1` | Nonmonotonic crossover |
| Set `dy_bend_1x=-1` | False WKB normalization |
| Set ShrinkBoth `flash_transit_time=5` | Transit shorter than the 12-unit vacuum path |
| Set `photon_shapiro_320=1.5` | Large refinement disagreement |
| Set `pi_c2_plus=0.5` | Violates the scalar determinant obstruction |
| Set crystal cross `pi0=0.01` and opposite-sign flag false | Matrix retains its opposite-sign explanation |
| Replace all three seams with `"X"*21` | Formatter still names the original seams |

The upstream hash fields authenticate the referenced files only when read. They do not authenticate the extracted values subsequently supplied to the validator.

**Remediation:** Bind all upstream extracts to independently reconstructed pinned records, validate analytical normalization and preparation identities, retain the raw photon measurements, enforce both polarization controls, and validate exact seam identifiers. Add these mutations as regression tests.

## 3. Medium findings

| ID | Location | Finding |
|---|---|---|
| M1 | S1660–1664, 1936–1939, 2214–2218 | **Unhandled exceptions.** Setting both warped Green terms to zero raises `ZeroDivisionError`. Setting every SR `energy_abs_err` to `None`, or every `energy_rel_drift` to `False`, raises `ValueError` from `max([])`. Mixed integer/string extra keys raise `TypeError`. Each propagates through all four audited functions. |
| M2 | S1100–1134, 1287–1299, 1328–1333, 2410–2418 | **Quadrupole normalization and scaling.** The uniform perturbation has mean-square amplitude 1, while the cosine perturbation has mean-square amplitude \(1/2\). The conventional normalized stiffness is \((2\Pi_1-\Pi_0)/q^2\). The implemented subtraction leaves static contamination. Both ensembles also use fixed \(L=7\), changing density rather than establishing thermodynamic scaling. |
| M3 | S503–518, 674–710, 750–753, 778–800, 947–958 | **Wave controls and observables.** The SR Gaussian is discontinuous across its periodic seam. The photon initialization retains backward components. The two clock oscillators use prescribed lapse frequencies, with the computed flash transit absent from their evolution. Photon displacement at fixed time is a proxy for angular deflection and arrival delay. |
| M4 | S314–347, 831–907 | **Light–light interpretation.** The null-cone roots are correct, but both numerical packets propagate toward positive \(x\) through stationary scalar-speed profiles. The moving null source, full off-diagonal wave operator and integrated encounter are absent. T3 inserts the half-transit factor explicitly. |
| M5 | S1391–1421, 1424–1478, 1503–1529; P281–293 | **Arch2 cross-check is calibration-dependent.** The slab uses `kap5_slab=0.012357` against Probe 51's `0.00290025582359392`. The crossover function receives `i_tot` but never uses it in the propagator. The recorded scale agreement therefore provides limited independent confirmation. |

For M1, reject invalid operands before division or aggregation and safely handle heterogeneous keys.

For M2–M5, normalize perturbation amplitudes, add fixed-density size and momentum sequences, enlarge or periodize wave preparations, and distinguish the calibrated thin-brane benchmark from the physical thick-slab solution.

## 4. Low finding

**L1 — Academic scope and wording.** S9–35, 1185–1189, 2493–2549, 2700–2779.

“Zero-hardcoding,” “exact proofs,” “KILLED_AS_EXPECTED,” “scalar sound,” and the unconditional WEP language exceed the demonstrated scope. The graph compression calculation measures static curvature of a determinant. It does not measure a propagating sound mode. The claimed common fermionic Peierls sign is also untested in this implementation.

## 5. Independent mathematical and numerical checks

### P52A — Symbolic theorems

| Theorem | Assessment |
|---|---|
| T1, S245–268 | Dispersion, group velocity, comoving phase and Doppler algebra correct. Energy interpretation requires fixed action. |
| T2, S270–312 | Weak-field signs and expansions correct. Laue cancellation and the crowding relation are supplied assumptions. |
| T3, S314–354 | Trace reversal, parallel cancellation and instantaneous contractions correct. Wall stress cancellation and integrated transit factor imposed. |
| T4, S356–397 | Determinants, scalar obstruction and Euclidean Peierls identity correct. The angular average is two-dimensional. |
| T5, S399–414 | Trace dilution correct. The \(A_s/6\) bending contribution is supplied from RS2 theory. |
| T6, S416–432 | Schwarzschild expansion and fractional coupling derivative correct. Local-speed cancellation is algebraic and requires nonsingular local rulers and clocks. |

The RS2 and parallel-light benchmark physics are consistent with their established reference models. [Garriga–Tanaka](https://arxiv.org/abs/hep-th/9911055) · [Faraoni–Dumse](https://arxiv.org/abs/gr-qc/9811052)

### P52B.1 — Wave calculations

- **Stability:** The estimated maximum Verlet spectral factors for the two SR grids, two fall grids, photon grid and light–light grid are respectively `0.796`, `0.717`, `0.415`, `0.412`, `0.784`, `0.707`, below the stability boundary of 2. The variable-coefficient photon stencil lacks an exact matching discrete energy identity.
- **SR boundary:** The initial envelope at the left seam is `0.08465798862252993`. Moving the rest preparation to the box center removes essentially all of its measured `0.003178185658999184` velocity.
- **Photon boundary:** Independent flat-space Fourier propagation gave \(x_{\rm end}=49.62089602122474\) at \(256^2\). Doubling the physical domain at unchanged spacing gave `49.61602981269243`. The corresponding displacement difference is approximately `0.00487`. Cancellation in the curved-minus-flat result remains unverified.
- **WKB:** Independent quadrature reproduced `−0.07708259654042518` and `−0.06600064420579013`. The ideal straight-ray values are `−0.07690204593503093` and `−0.06600475271561038`. The implemented reference depends on the numerical flat endpoint.
- **Five-law controls:** All five clock transit integrals reproduced. The measured clock ratios agree with the discrete oscillator formula within \(6.0\times10^{-10}\). The recorded ShrinkBoth refinement differences are `0.0004918362184580527` for fall and `0.0035170154964614397` for bend. Shapiro changes from `2.080033771211223` to `2.076464125789318`.
- **Light–light:** The roots reduce to \(1\) and \((1-4u)/(1+4u)\). The recorded `3.9277146024651044` ratio is consistent with the static speed-profile test. The carrier's discrete flat group speed is approximately `0.70819`, limiting the literal transit interpretation.

### P52B.2 — Finite graphs

Independent aggregation reproduced every saved ensemble mean and standard error within \(9\times10^{-19}\).

| Diagnostic | N=192 | N=256 |
|---|---:|---:|
| Reported polarization difference | 6.19% | 10.34% |
| Corrected \(M_+\) | 0.01288629 | 0.01333161 |
| Corrected \(M_\times\) | 0.01177874 | 0.01230206 |
| Static \(+\) mean / SE | −1.954 | −0.412 |
| Static \(\times\) mean / SE | −0.736 | −0.326 |

The positive finite-graph response survives normalization correction. The data support suppression relative to the crystal control. They do not establish exactly zero static shear or continuum isotropy.

Independent SO(3) transport confirmed the positive intertwining sign. The longitudinal link integral agreed with its endpoint gauge difference within `3.3306690738754696e-15` across all twelve graph preparations.

The scalar-only Peierls test and the single-seed Candidate 2 compression test remain appropriately limited to their respective operators.

### P52B.3 — Slab and Bessel crossover

Independent integration gave:

- \(I_\gamma=8.150330686417028\), approximately 2.742% below Probe 51.
- \(d\ln I_\gamma/d\ln H=0.9811944457531506\) at the stated perturbation, approaching `0.98119490777` with smaller perturbations.
- Continuum tanh-profile \(\ell_{\rm AdS}/H=511.9673272535105\), compared with the saved discretized `512.1545746026512`.

I independently evaluated the Bessel transform using the nonoscillatory KK spectral representation, with \(a=kr\),

\[
I(a)=\frac{2}{\pi}\int_0^\infty
\frac{e^{-t}\,dt}
{(t/a)[J_1(t/a)^2+Y_1(t/a)^2]}.
\]

Across all six radii, the maximum absolute discrepancy in \(\gamma\) was \(3.39\times10^{-9}\). The largest relative KK-term discrepancy was approximately \(3.27\times10^{-5}\) at \(r=400000\).

**The Bessel integration is numerically adequate for the stated crossover gate.** Probe 51's independently saved thick-slab endpoints are consistent with the qualitative crossover, subject to their different radii and preparation.

### P52B.4 — Finite-budget ceilings

All 20 saved samples reproduced to within `2.220446049250313e-16`. The weak-field slope ratio is correctly recorded as `1.9997500349945336`.

The BI expression requires a specified electromagnetic background and propagation direction. The equality of the SR and BI curves is imposed by their identical formulas at S1547–1548. [Born–Infeld propagation, Eq. 35](https://arxiv.org/pdf/2204.09040)

## 6. Determinism, provenance and guard hygiene

All six digests independently verified.

| Digest | SHA-256 |
|---|---|
| Script | `5d4f3cc07b91f626b552212c973c6cd6e66c171e9a2143c4add3d736760296eb` |
| Probe 52 payload | `4ef8d33ffa3f11ad4371621264e5a80b163b4e77a1eea19cd916d4c2c62585c8` |
| Stage C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage C payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Probe 51 file | `063ca945452496c647ee25cc998056ed9e74ae6a9aa80263f9091d7ea3fff0bc` |
| Probe 51 payload | `fc3b913e2b7b5733a4736c780708acc6a2e09223f6aada581e49df2933ff9b04` |

Both `_scratch/s11c/p52_v1_final_det1/` and `_scratch/s11c/p52_v1_final_det2/` were inspected directly.

| Check | det1 | det2 |
|---|---:|---:|
| Exit code | 0 | 0 |
| Stderr bytes | 0 | 0 |
| Limits verified | true | true |
| Memory cap | 16 GiB | 16 GiB |
| Swap maximum | 0 | 0 |
| Exclusive CPUs | 0–7 | 0–7 |
| RuntimeMaxUSec | infinity | infinity |
| Guard wall seconds | 30.40952975396067 | 31.05981442797929 |

Evidence includes `outcome.json:2–11`, `effective-limits.json:2–31`, `child-outcome.json:2–5`, `limit-validation.json:2–32`, `duration-validation.json:2–8` and `invocation.json:11–46` in both directories.

No wall-clock or inactivity deadline was configured. No explicit CPU-time deadline appears in the guard or probe. The telemetry does not independently record inherited `RLIMIT_CPU`.

**Scientific determinism passes.** Raw JSON differs at J94, J763 and J890 solely by runtime. Raw stdout differs at O4 and O6 solely by runtime. The published artifacts match det2 byte-for-byte.

AST inspection found zero assertions and zero RNG imports. Warning-as-error isolated compilation succeeded through `py_compile` with bytecode writes intercepted in memory to preserve read-only operation. The literal disk-writing CLI invocation was not performed.

## 7. Adversarial validation summary

The systematic mutation sweep exercised **7,777 envelope/formatter cases** and **6,644 evidence/matrix cases**, including missing and additional keys, malformed containers, booleans, `None`, nonfinite values, oversized integers and strings.

Ordinary single-field malformed mutations were rejected, except that the evidence and matrix functions accepted an extra module key. The outer envelope rejected it.

Additional targeted tests confirmed:

- Stale payload digests and Boolean-to-integer matrix substitutions are rejected.
- A substituted script digest is rejected when `check_live_script=True`.
- Reversing both Candidate 2 quadrupoles, the parallel-light control or the wait-only control invalidates the expected matrix outcome.
- Reversing only one Candidate 2 quadrupole can preserve a passing run.
- Rehashed warning options containing `ignore::RuntimeWarning` are accepted.
- A consistently recorded invalid-evidence matrix can have a valid outer envelope, but its formatter correctly reports failure.

The consequential false accepts and exceptions are documented in H4 and M1.

---

## Final disposition

**Verified:** Archived numerical reproducibility, upstream provenance, guard configuration, conditional symbolic identities, SR dispersion, positive finite-graph response, longitudinal pure-gauge cancellation, slab-proxy differentiation, RS2 crossover quadrature and prescribed ceiling arithmetic.

**Open:** Correct energy normalization, composition-dependent WEP predictions, microscopic backreaction, common-sector parameter derivation, continuum graph scaling, dynamical light–light interaction, and two-draining-mouth Newtonian free fall.

The existing results retain value as conditional benchmarks. The unified mechanism verdict and fail-closed certification require correction before acceptance.

**Literal verdict: NOT CLEAR**

**Severity count: 0C/4H/5M/1L**