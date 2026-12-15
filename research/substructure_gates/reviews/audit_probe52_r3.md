# Probe 52 v3 — Independent Round 3 audit

**Verdict: NOT CLEAR**  
**Severity count: 0C/3H/4M/2L**

The corrected breathing operator, point-source Yukawa calculation and conditional susceptibility arithmetic are sound within their stated benchmark scope. **Fresh contradictory evidence still receives `RUN_VALID=True`**, and malformed evidence can still crash all four validation functions.

Repository HEAD was `8d8e68e593dd65412c760ea929d74d476cd7a944`. Probe 52 remains uncommitted. No repository files were modified.

## 1. Audit references

All paths are relative to `/var/projects/toy_physics/`.

| ID | File |
|---|---|
| S | `research/substructure_gates/utils/probe_3d_stage3_gravity_mechanism_showdown.py` |
| J | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_results.json` |
| O | `research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_stdout.txt` |
| C | `research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json` |
| P | `research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json` |
| B | `research/substructure_gates/mathematica/suiteB_warped_arch2_h8_numerical.wl` |

Both archived Round 1 and Round 2 reports were inspected directly.

**Verification limitation.** Approval requests for an isolated guarded numerical run outside the repository failed. I therefore used source inspection, archived measurements, analytical reconstruction and in-memory validator tests. I did not relaunch the production solver. The independent spectral comparison below establishes analytical bounds, with a fresh high-precision quadrature comparison remaining unverified.

## 2. Round 2 closure

| R2 | Disposition | Evidence |
|---|---|---|
| H1 | **Closed within finite-domain scope** | Correct `+2A` in both operators, residual, reality diagnostics and refinement. S1829–1874, J546–574. |
| H2 | **Closed numerically** | Differentiated point-source force and separate conditional η. Residual documentation defect L1 below. |
| H3 | **Closed conditionally** | Material slope, assumed `c_H=1`, susceptibility ceilings and open M-G3 distinguished. S1949–1953, 1960–1982, J670–685, 895. |
| H4 | **Open** | All eight original mutations block a passing report. Fresh contradictions survive. |
| M1 | **Open** | Both original exceptions fixed. New exceptions reproduced. |
| M2 | **Open** | Original bypasses fixed. Alternative warning-policy and version bypasses survive. |
| M3 | **Closed with qualification** | Published measurements and reduced charge formula correctly identified. |
| M4 | **Partial** | Spatial forward initialization improved. Fully discrete backward content and energy-consistency limitations remain. |
| M5 | **Partial** | All five archived Newton residuals pass. Endpoint reconstruction can be bypassed. |
| L1 | **Closed** | `momentum_energy_norm_drift` correctly named, S772, 1148. |
| L2 | **Closed** | Response and stiffness ratios distinguished, S3734–3737, O22. |
| L3 | **Closed** | Pure-electric transverse BI expression correctly qualified, S2063–2065. |
| L4 | **Partial** | Force versus η clarified. Partner necessity remains overstated. |

## 3. High findings

### H1 — Undefined material derivative passes certification

**S3015–3032, 3135–3153; J575–582, 670–685.**

Apply this single mutation to a fresh copy of J:

```python
esl["eps_plus_H"] = esl["eps_minus_H"]
```

Retain the unequal electromagnetic integrals and original slope. Recompute the payload digest.

All four functions pass.

The validator reconstructs the derivative only when `abs(hp-hm) > 1e-6`. Otherwise it silently skips the identity. The accepted record therefore claims a finite logarithmic slope with a zero denominator.

The five residual validators also accept exactly `1e-11`, whereas the solver rejects that value at S1818. I reproduced all five boundary false accepts.

**Required correction:** Reject unresolved or zero endpoint separation explicitly and enforce the same strict Newton threshold throughout.

### H2 — RS2 reconstruction tolerances admit a twentyfold KK error

**S3053–3094, 3215–3221, 3346; J624–629, 700.**

At \(r=400000\), multiply `kk_term` by 20, recompute its gamma and update the corresponding cross-check.

| Quantity | Archived | Accepted mutation |
|---|---:|---:|
| KK term | `5.081550209020225e-15` | `1.016310041804045e-13` |
| Gamma | `0.999965119052021` | `0.9993033044936077` |

All four functions pass.

The absolute KK tolerance of `1e-12` exceeds the original signal by approximately 197 times. Monotonicity and the G2 threshold survive the corruption.

The independent spectral bounds in Section 6 exclude the mutated gamma.

**Required correction:** Use scale-sensitive tolerances for both Green terms and independently compare reconstructed gamma.

### H3 — Contradictory wave evidence retains passing control verdicts

**S2503–2522, 2591–2604, 2641–2670, 2745–2746, 3414–3440, 3486–3503.**

Each independent mutation below passed all four functions after rehashing.

| Mutation | Contradiction |
|---|---|
| Rest momentum ratio `0.005`, momentum error `0.005`, invariant error `0.000025` | Centered rest preparation acquires net momentum. |
| Add `3` to flat-320 and all five photon x endpoints | Flat packet travels beyond its prescribed unit-speed flight distance. |
| Set static-null `y_flat=41` | Flat reflection symmetry violated. |
| WaitOnly `apple_fall_rat=0`, `gamma_eff=None` | Matrix still states apples fall at 1g. |
| Candidate 2 `apple_fall_rat=0`, `gamma_eff=None` | Matrix still states a threefold trap and gamma of one-third. |
| WaitOnly measured clock shift zero, error equal to absolute prediction | Identical prescribed lapse produces contradictory clock measurements. |

The remaining issue is semantic validation of the preparation and control explanations.

## 4. Medium findings

| ID | Location | Reproducible finding |
|---|---|---|
| M1 | S2170–2171, 3127, 3152–3153, 3606–3611 | `delta_Q_Ti_Pt=0` raises `ZeroDivisionError` through all four functions. An extra upstream integer key `10**5000` raises `ValueError` through all four. A 993-level nested list replacing upstream `arch2_H` raises `RecursionError` in envelope and formatter. |
| M2 | S112, 3583–3600 | Rehashed `["error","default::RuntimeWarning"]`, `["error::UserWarning"]`, `["ERROR"]` and `["error","always"]` all pass. Actual Python tests confirmed that the first and third permit a runtime warning to continue. All four version fields accept `"1.2...BAD++"`. |
| M3 | S3828–3851 | `main()` returns the inner matrix verdict independently of envelope validity. With archived module results supplied through mocks and empty warning options, I reproduced exit code `0`, saved `run_valid=True`, invalid envelope and stdout `Overall RUN_VALID: False`. File writes were intercepted. |
| M4 | S959–994, 1048–1069 | Photon initialization selects the spatial frequency branch, with residual fully discrete Verlet mixing. The variable-coefficient spatial operator is generally nonsymmetric. The energy diagnostic and centroid also retain different quadratic forms. |

For M4, the exact flat Verlet velocity eigenvector requires

\[
\widetilde\omega
=\omega_h\sqrt{1-\frac{\Delta t^2\omega_h^2}{4}}.
\]

S966 uses \(\omega_h\). Analytical Gaussian spectral reconstruction estimates the following backward fractions.

| Grid | Spatial negative-\(k_x\) tail | Fully discrete mixing |
|---|---:|---:|
| 320 | approximately `5.30e-16` | approximately `1.06e-6` |
| 400 | approximately `5.30e-16` | approximately `4.35e-7` |

This is a substantial improvement over Round 2. The estimates use Gaussian spectral moments, without a fresh PDE replay.

The new energy expression correctly uses `_div_op` at S981. However, for variable coefficients \(D\neq D^T\) generally, giving

\[
\dot E=\tfrac12\dot\phi^T(D-D^T)\phi.
\]

Consequently, operator reuse alone does not establish exact semidiscrete energy conservation.

## 5. Low findings

**L1 — Residual shell wording.** S50–52 still advertises linear point/shell screening. S1967–1969 correctly disclaims exponential shell screening. The numerical calculation and O31 are point-source only.

**L2 — Partner necessity remains overstated.** S3457, 3478, 3526 and J928–937 retain `NEEDS_PARTNER_4` and “5D closure needed.” The tested flat preparation fails. The controls do not establish uniqueness or necessity of Candidate 4.

## 6. Independent physics verification

### Breathing spectrum

T6 at S551–559 implies

\[
L\Phi=m^2e^{-2A}\Phi,\qquad M=e^{2A}L.
\]

Both S1839 and S1848 now implement the correct sign.

| Diagnostic | Verified archived value |
|---|---:|
| \(m^2_{\rm breath}\) | `0.001089810567657099` |
| \(m_{\rm breath}\) | `0.033012279043669476` |
| Even eigenpair residual | `1.2268031601679769e-11` |
| Lowest even and odd imaginary magnitudes | `0.0`, `0.0` |
| 401→501 mass difference | `1.0401896440720426e-07` |
| L20→26 mass difference | `1.0208216216778254e-11` |
| Second even \(m^2\) | `1.0417308017768314` |
| Lowest odd \(m^2\) | `1.0383135456438435` |

The domain comparison correctly preserves spacing using 521 points at L26.

Stage C's symmetric formulation at B302–315 and C815–849 gives second-order Richardson estimates `0.001089799244052313` and `1.0383131512626427` for the lowest even and odd eigenvalues. These independently support the corrected spectrum.

The finite-box measurements establish neither a global infinite-exterior mass gap nor the sourced susceptibility.

### Material slope and force attenuation

All five archived Newton residuals satisfy the requested strict threshold.

| Solve | Residual |
|---|---:|
| 401 | `2.6486206958675935e-13` |
| 501 | `2.784716901516049e-13` |
| L26 | `2.1067152403543392e-13` |
| ε plus | `2.053940869516319e-13` |
| ε minus | `1.9574966647617487e-13` |

Independent endpoint reconstruction gives

\[
p=\frac{\ln(8.363155670060321)-\ln(8.397433117124395)}
{\ln(7.982911509094375)-\ln(8.017445282082978)}
=0.9475557387413465.
\]

The background family adjusts \(\Lambda_5\) at S1775. The sourced response remains unmeasured.

The archived conditional arithmetic checks out.

| Quantity | Value |
|---|---:|
| Benchmark \(c_H\) | `1.0` |
| Reduced Ti–Pt charge difference | `0.0020504641851439294` |
| Unscreened conditional η | `0.001942929105716729` |
| Maximum unscreened \(c_H\), clocks | `3.7992487964686254e-08` |
| Maximum unscreened \(c_H\), MICROSCOPE | `3.6028077295274054e-12` |
| \(mr\), at \(1000H\) | `264.09823242504` |
| \((1+mr)e^{-mr}\) | `5.333371175654845e-113` |
| Conditional point-source η | `1.0362362088770446e-115` |

[Lange et al.](https://arxiv.org/abs/2010.06620) report \(14(11)\times10^{-9}\), yielding `3.6e-8` under the absolute-central-value-plus-two-sigma convention.

[MICROSCOPE](https://arxiv.org/abs/2209.15487) reports \([-1.5\pm2.3_{\rm stat}\pm1.5_{\rm syst}]\times10^{-15}\). Quadrature combination gives `6.991812087098392e-15`, rounded to `7.0e-15`. This is the probe's derived comparison scale.

[Damour–Donoghue Eq. 88](https://arxiv.org/pdf/1007.2792#page=28) confirms the reduced electrostatic charge formula. The integer-isotope calculation remains an approximation to experimental alloy compositions.

### Vectorized RS2 crossover

**S149–153, 1877–1902; J584–632.**

I verified exact agreement between all six cached tuples and J, repeat-call cache behavior and reversed-radius ordering.

Relative to the archived v2 implementation, the maximum gamma difference was `2.220446049250313e-16`. The maximum relative KK difference was `5.551115123125783e-15`.

For an independent analytical check, I used the nonoscillatory representation

\[
I(a)=\frac2\pi\int_0^\infty
\frac{e^{-t}\,dt}
{(t/a)[J_1(t/a)^2+Y_1(t/a)^2]}.
\]

[Nicholson's integral](https://dlmf.nist.gov/10.9.E30) and the [modified-Bessel moments](https://dlmf.nist.gov/10.43.E19) give the bounds, with \(b=2a/\pi\),

\[
\max\left(1-\frac{\pi a}{2}\sqrt{\frac38},
\frac1{2+b}\right)
\le I(a)\le\frac{1-e^{-b}}b.
\]

All six saved values lie inside these independent bounds.

| Radius | Independent gamma interval | Saved gamma |
|---:|---:|---:|
| 40 | 0.511277–0.511348 | 0.511326 |
| 150 | 0.540133–0.541038 | 0.540711 |
| 400 | 0.595881–0.601238 | 0.598819 |
| 4000 | 0.877715–0.928882 | 0.893944 |
| 40000 | 0.996534–0.997369 | 0.996843 |
| 400000 | 0.99996503–0.99996613 | 0.99996512 |

The analytical bounds independently support the actual crossover thresholds. No vectorization regression was identified.

## 7. Adversarial verification

Each case used fresh evidence, recomputed payload hashes where serializable, and `check_live_script=True`.

The four letters represent evidence validity, derived `run_valid`, envelope validity and passing stdout.

| Round 2 mutation | Result |
|---|---|
| Rest energy ratio `1.001` with corresponding errors | `FFFF` |
| Rest clock ratio `1.002` with corresponding error | `FFFF` |
| Rest phase samples `20` | `FFFF` |
| Live slab `i_tot=100` | `FFFF` |
| KK at 4000 multiplied by ten, gamma recomputed | `FFFF` |
| DetourOnly apple ratio one, gamma recomputed | `TFFF` |
| Common photon y displacement `+0.5` | `FFFF` |
| Falsified M-G3 description | `FFFF` |
| `h_grad_e=-100` | `FFFF` |
| `n_half=10**5000` | `FFFF` |
| `["error","i::RuntimeWarning"]` | `TTFF` |
| `["error"," ignore::RuntimeWarning"]` | `TTFF` |
| Empty warning options | `TTFF` |
| `"BAD"` in each version field | `TTFF` |

All nine Round 1 H4 cases also blocked passing reports.

The fresh systematic sweep exercised **12,780 mutations**.

| Outcome | Count |
|---|---:|
| `FFFF` | 10,948 |
| `TTFF` | 1,682 |
| `TTTT` | 149 |
| Unhandled exception | 1 |

The 149 accepted substitutions include equivalent numerical representations and permissible measurements. The consequential false accepts are separately demonstrated in Section 3.

The additional targeted exception and provenance tests confirm that fail-closed certification remains incomplete.

## 8. Determinism, provenance and guard hygiene

All eight SHA-256 digests independently recomputed and matched.

| Digest | SHA-256 |
|---|---|
| Script | `69990d99f169f1d114a684e278f85ebb99106208007c2b47770b4ac40314f18c` |
| P52 payload | `9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa` |
| Stage C file | `d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f` |
| Stage C payload | `5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c` |
| Stage C extract | `0409299a26a277dfbb812e6d513997fa8e3240ce5efe4433f3848905dec12bb7` |
| Probe 51 file | `063ca945452496c647ee25cc998056ed9e74ae6a9aa80263f9091d7ea3fff0bc` |
| Probe 51 payload | `fc3b913e2b7b5733a4736c780708acc6a2e09223f6aada581e49df2933ff9b04` |
| Probe 51 extract | `f0e9e0f8f79e02ed1edb9671624a10bbda0317321d07191d280f82488d55f6ea` |

Both upstream JSON artifacts match Git HEAD byte-for-byte. Their recorded solver-source digests also match.

I inspected every requested file in `_scratch/s11c/p52_v3_det1/` and `_scratch/s11c/p52_v3_det2/`, including the additional resource samples.

| Guard check | det1 | det2 |
|---|---:|---:|
| Exit code | 0 | 0 |
| Stderr bytes | 0 | 0 |
| Limits verified | true | true |
| Memory maximum | 16 GiB | 16 GiB |
| Swap maximum | 0 | 0 |
| Exclusive CPUs | 0–7 | 0–7 |
| Peak memory, bytes | 446926848 | 444268544 |
| Memory events | 0 | 0 |
| Resource samples | 34 | 34 |
| RuntimeMaxUSec | infinity | infinity |
| Guard wall seconds | 64.67645108979195 | 65.38110751565546 |

No configured runtime or inactivity deadline was found. No explicit CPU deadline or native alarm appears in the probe or guard. Inherited `RLIMIT_CPU` is absent from the archived telemetry.

**Scientific determinism passes.** Raw JSON differs exclusively in timing at J105, J899 and J1034. Stdout differs exclusively at O4 and O6. Both stdout files regenerate exactly from their corresponding JSON. Published artifacts match det2 byte-for-byte.

AST inspection found zero assertions and zero RNG imports. Isolated `python3 -IB -W error` compilation through `py_compile` succeeded with bytecode writes intercepted in memory.

---

## Final disposition

**Verified within scope:** Corrected finite-domain T6 operator, archived convergence diagnostics, material derivative arithmetic, conditional point-source force, literature comparison scales, fixed-density graph aggregation, RS2 crossover thresholds, eight digests and archived scientific determinism.

**Open:** Semantic evidence integrity, exception containment, warning provenance, executable exit-status consistency, fully discrete photon initialization, independent high-precision spectral quadrature, sourced gravitational susceptibility, extended-body screening, microscopic backreaction and dynamical two-mouth 0PN free fall.

The archived `CONDITIONAL_SECTOR_PASS` remains useful as a conditional benchmark result. Its fail-closed technical certification is disproved by reproducible counterexamples.

**Literal verdict: NOT CLEAR**

**Severity count: 0C/3H/4M/2L**