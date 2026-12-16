# Probe 54 — Round 3 independent audit

**Track 2 / M-G2 · `probe54_v3` · 16 December 2026**

## Overall verdict — NOT CLEAR

**Severity Summary — Critical: 1 | High: 3 | Medium: 4 | Low: 3**

The revised implementation resolves the central R2 Dirac pairing defect and substantially improves effective-action validation, spectral diagnostics, control reconstruction and schema integrity. Both guarded runs demonstrate bit-exact scientific determinism.

**The decisive remaining objection is that physically impossible backgrounds, electromagnetic projections and continuation evidence still receive complete automated clearance.**

### Scope statement

| Claim | R3 assessment |
|---|---|
| Static asymmetric gravity–scalar equilibria | Supported within the specified effective model |
| Zero bare \(\Lambda_5\), zero C4 and zero explicit core lift | Supported for the archived primary preparation |
| Asymmetry-enabled core crossing | Supported locally and by numerical continuation |
| Normalizable Maxwell zero mode | Supported conditional on the vacuum-aligned localization law |
| Fixed-parameter scalar stability | Supported on the tested finite Dirichlet domains |
| Coupled massive Dirac singular pair | Supported on the tested finite boxes |
| Complete exclusion of doublers and boundary modes | Unestablished |
| Short-range chiral TT asymmetry | Supported as a finite-box diagnostic |
| Asymmetric RS2 crossover | Supported as a thin-wall surrogate |
| Automated scientific evidence integrity | **Fails adversarial verification** |
| Microscopic sector consolidation, dynamical flatness selection and E06-2 | Remain open |

**Verification boundary.** I executed independent scalar reconstructions, exact stencil checks, digest reconstruction and adversarial validation under `python3 -IB -W error`. I did not regenerate the complete BVP profiles, eigensystems, graph spectra or SymPy suite. The mandatory numerical-job guard creates repository-local records at `scripts/s11c_guarded_run.py:471–488`, which conflicts with this strictly read-only audit.

Repository HEAD was `663b0999b13d38f3545fc7565593d1cdf231e13c`. The supplied Probe 54 artifacts are untracked. No files were modified, staged or committed.

---

## 1. R2 finding disposition

All script references below refer to the [updated Probe 54 implementation](research/substructure_gates/utils/probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py).

| R2 finding | Disposition | Independent evidence |
|---|---|---|
| **R2-C1** | **PARTIALLY RESOLVED** | All six original mutations rejected. A tenfold *reduction* of all Planck totals and an impossible core warp slope still receive full clearance. Lines 3014–3116. |
| **R2-H1** | **PARTIALLY RESOLVED** | Single square SVD and both coupled residuals implemented correctly. Primary mass grid shift is 0.020611032795702543. Boundary accuracy and categorical doubler exclusion remain unsupported. Lines 1389–1424. |
| **R2-H2** | **PARTIALLY RESOLVED** | All eight original impossible SL/EM mutations rejected. Symmetric non-null signal now kills its baseline. New impossible quartic tails, Green ratios and spectral evidence validate. |
| **R2-H3** | **PARTIALLY RESOLVED** | Original forged controls rejected. Nonconverged asymmetric continuation fails G6. Impossible continuation widths and changed control targets still validate. |
| **R2-H4** | **RESOLVED** | Both flux shifts, flipped `einstein_bal` and negative predicted slope rejected. Balance tolerance is \(10^{-9}\). Slab-normalized V1 potential explicitly qualified as phenomenological. Lines 22–27, 3348–3399. |
| **R2-M1** | **PARTIALLY RESOLVED** | Global uniqueness disclaimer added. T4 still differentiates a supplied width expression and overstates global verification. Lines 646–664. |
| **R2-M2** | **RESOLVED** | Finite-domain seam present. Extension shift gated at 0.12. Maximum archived shift is 0.0821857082582229. Lines 144, 2306–2324. |
| **R2-M3** | **PARTIALLY RESOLVED** | Signed-slope primary and Arch2 summaries validate and fail G1/G4. Common \(+1\) vacuum shift rejected. Genuine endpoint warp maxima remain incorrectly prohibited. |
| **R2-M4** | **PARTIALLY RESOLVED** | All five original provenance mutations rejected. Ineffective warning configurations and malformed version suffixes still validate. |
| **R2-M5** | **PARTIALLY RESOLVED** | Every changed field in 3,966 deletion/null attempts rejected. Original three exception cases now produce normal diagnostics. Extreme finite inputs still reach catch-all exceptions. |
| **R2-L1** | **PARTIALLY RESOLVED** | Cutoff doubled and large-\(z\) approximation improved. Numerical transform remains described as exact without a truncation estimate. |
| **R2-L2** | **RESOLVED** | Partial notes corrected, reciprocal reduced-distance units explicit, approximate Arch2 comparison disclosed. Lines 34–42, 2468–2526. |

**Disposition totals — 3 resolved, 9 partially resolved, 0 wholly open.**

---

## 2. New and remaining findings

All accepted scientific counterexamples below were applied independently to fresh in-memory copies. I regenerated P54C and independently reconstructed both SHA-256 digests before validation.

Unless otherwise qualified, each accepted counterexample returned `valid=True`, `evidence_valid=True`, `primary_v2b_cleared=True` and five control kills.

### Critical

#### R3-C1 — Impossible primary geometries receive complete clearance

**Script lines 1081–1088, 1163–1169, 1191–1195, 3014–3116.**

The implemented Einstein equation requires

\[
A''=-\frac{Ks'^2}{3M}\leq0.
\]

Consequently, throughout a localized solution,

\[
-k_+\leq A'(w)\leq k_-.
\]

With the implemented normalization \(A_{\max}=0\), define \(k_*=\max(k_-,k_+)\). A conservative lower bound on the reported geometric Planck total is

\[
I_{\rm tot}\geq
e^{-4Lk_*}
\left(2L+\frac1{2k_-}+\frac1{2k_+}\right).
\]

For the primary fine preparation this gives

\[
I_{\rm tot}\geq6186.831183840493.
\]

The archived value is \(6395.429315473228\).

The following mutation nevertheless receives complete clearance:

```python
for tag in ("bvp_coarse", "bvp_fine", "bvp_box2"):
    y = primary[tag]
    y["Mpl4_geom_tot"] /= 10
    y["Mpl4_phys_sq_tot"] /= 10
```

The resulting fine total is **639.5429315473227**. The box-convergence ratio remains unchanged.

Three additional independent counterexamples pass:

| Mutation | Physical contradiction |
|---|---|
| Fine `Mpl4_geom_box=15` | Independent lower bound is 68.97504889990248. |
| Set all primary \(A'_0=1\), reconstructing \(s'_0=\sqrt{12M/K_0}\) | Fine \(k_-=0.0002980645136239697\). Concavity prohibits the assigned slope. |
| Fine `w_warp_peak=-1` | Positive \(A'_0\) and concavity require the maximum on the positive side. |

The revised validator reconstructs local action values successfully. Its geometric consistency checks remain incomplete.

**Required repair:** enforce signed slope ordering, warp-maximum location and two-sided Planck bounds derived from the field equations.

### High

#### R3-H1 — Continuation and control evidence can establish impossible conclusions

**Script lines 1993–2029, 2205–2239, 2612–2678, 3428–3466, 3580–3645, 3690–3728.**

The asymmetric continuation runs on \([-44,44]\). Its width definition requires

\[
H_{\rm grad}=2\langle |w|\rangle\leq88.
\]

The following mutation passes:

```python
for row in p54b["v2b_zero_eps_asym_curve"]:
    row["H_grad_red"] += 100
```

Every width now exceeds the maximum physically possible value. The logarithmic invariant passes because its spread is invariant under a common additive shift.

Other accepted mutations include:

- Multiplying both core derivatives by 1,000 on every asymmetric continuation row.
- Setting the first continuation `l_AdS_over_H=1e-12`.
- Setting symmetric-control `eps_core_target=0.0025` while retaining `KILLED_UNBOUNDED_WIDTH`.
- Setting an intermediate symmetric continuation width to 1,000.
- Setting V2A `bare_Lam5_red=-1` while retaining its original positive-energy obstruction.
- Replacing the fixed flat-control reference \(k=0.00025\) with \(k=1\) and rebuilding its radius table.

The runner uses the intended preparations. The validator does not fully enforce them.

#### R3-H2 — Nonintegrable quartic evidence and impossible Schwinger ratios validate

**Script lines 1184–1189, 1357–1363, 1457–1468, 3173–3213.**

The Maxwell and quartic asymptotic weights behave as

\[
W_\gamma\sim e^{-2\beta|w|},
\qquad
W_4\sim e^{-(2\beta-4k)|w|}.
\]

A finite quartic projection therefore requires \(2\beta>4k\) on both sides.

I assigned primary `beta_min=1e-5` on every grid and recomputed `I_gam_tail` and `I_gam_tot`. The resulting quartic integral diverges on the left exterior. Full clearance persists.

The validator checks positivity of \(\beta\) without reconstructing it from \(U_{ss}/K\).

A separate defect follows from the supplied Schwinger coefficients. Both positive-weight projection ratios obey

\[
\frac17\leq\frac{c_G}{c_F}\leq\frac74.
\]

Setting the fine `cG_over_cF_quad_diag=9` validates.

For the archived primary field interval, the split mass satisfies \(x_F\geq x_B\), implying \(J_F\leq J_B\) and \(c_G/c_F\leq1\). Setting the quartic ratio to `1.0005` with its corresponding absolute deviation also clears G5.

#### R3-H3 — Impossible spectral and TT evidence passes the revised gates

**Script lines 1396–1455, 2306–2397, 3130–3213, 3293–3346.**

| Accepted mutation | Missing constraint |
|---|---|
| Extended SL `n_interior=10` | Canonical 2001-node preparation. |
| Extended \(m_1^2=10^9,\ m_2^2=2\times10^9\) | Extension consistency beyond the ground level. |
| Coarse `dirac_res_LR=1e5` | Coupled accuracy on every grid used for convergence. |
| All `mD0=1e-30`, recomputing both shifts | Residual relative to the claimed tiny mass. |
| All `mD1=1e8` | Operator-scale spectral bounds. |
| All `wL_mean=-35.99` | Interior-grid support. Fine leftmost vertex is \(-35.9\). |
| All UV TT ratios \(10^{20}\), updating differences and shifts | Positive-operator magnitude bounds. |

The TT case is independently decisive. The finite-box Euclidean operator and normalized source densities provide the conservative estimate

\[
\frac{G_{LL}}{G_{RR}}\leq N\kappa(H_{\rm TT})
\lesssim9635040.998150557
\]

for the primary fine preparation, using the warp bound from R3-C1.

The accepted ratio exceeds this upper bound by more than thirteen orders of magnitude.

### Medium

#### R3-M1 — Fourth-order boundary accuracy and categorical doubler exclusion are overstated

**Script lines 113, 1318–1320, 1389–1414.**

The centered interior derivative is fourth order. The truncated boundary closure is not.

For a smooth Dirichlet function equal to \(f(x)=x\) near the left boundary, the first interior derivative evaluates to

\[
(D_1f)_1=\frac{8(2h)-3h}{12h}
=\frac{13}{12},
\]

where the exact derivative is 1. The Wilson term vanishes on this local linear profile.

I reproduced this discrepancy using exact rational stencil arithmetic at every archived matrix dimension.

The Wilson symbol in a locally constant background is

\[
-\frac{r_W}{8}L_1^2
=-2r_W\sin^4(q/2).
\]

At the Nyquist point it shifts the mass by \(-5\). This lifts the elementary checkerboard zero for the tested mass regime. Its contribution remains finite as \(h\to0\), so complete continuum doubler decoupling does not follow.

The saved low singular values strongly support an isolated light pair. The absence of all boundary-localized or high-frequency contamination requires additional spectral or eigenvector diagnostics.

The docstring at lines 1318–1320 also describes the obsolete mirror-factored implementation.

#### R3-M2 — Genuine delocalized warp maxima are rejected

**Script lines 1163–1164, 1240, 3027, 3225–3240.**

If \(k_+<0\), then \(A'(L)>0\). Concavity requires \(A'>0\) throughout the domain, giving

\[
w_{\rm warp\,peak}=+L.
\]

The validator requires strictly interior maxima.

The signed-slope primary and Arch2 mutations validate when retaining their old interior peak. Correcting the peak to \(+L\) causes both to fail validation.

The endpoint Hamiltonian and independent flat-control repairs work. The remaining geometry restriction reverses the physically required behavior.

#### R3-M3 — Provenance and extreme-input handling remain incomplete

**Script lines 177–197, 3038–3042, 3487, 3832–3855, 3900–3901, 4049.**

Accepted provenance mutations:

```python
python_flags["warnoptions"] = ["ignore:error"]
python_flags["warnoptions"] = ["error", "ignore"]
python_version = "3.12.3garbage"
```

The warning check searches for the substring `"error"` without checking its effective filtering semantics.

Two independently tested finite inputs reach catch-all validation instead of field diagnostics:

| Mutation | Result |
|---|---|
| Arch2 fine `k_avg=1e-200` | `validator_exception_ZeroDivisionError` |
| Primary coarse `s_min=-1e90` | `validator_exception_RuntimeWarning` |

Both are rejected safely at the public interface.

#### R3-M4 — Graph evidence permits mathematically impossible diagnostics

**Script lines 1733–1764, 2167–2202, 3520–3540.**

Two independent mutations preserve graph verification and full primary clearance:

- Assign `mean_deg=-1` to every seed and its aggregate.
- Assign `herm_err=-1` to every seed and `max_herm_err=-1`.

Gaussian graph degrees are positive. Hermiticity errors are nonnegative norms.

The validator reconstructs the aggregates but omits these underlying domain constraints.

### Low

#### R3-L1 — Width theorem language still exceeds T4

**Script lines 646–664, 2237–2239, 2677.**

T4 correctly verifies the local core-crossing relation and constant-friction trajectory. Its logarithmic derivative follows from an explicitly supplied asymptotic expression.

Four continuation points support the inferred scaling. They do not prove global branch existence or divergence of the full stress-weighted width.

#### R3-L2 — Numerical RS2 transform still described as exact

**Script lines 128–137, 1502–1569, 1812–1813.**

The upgraded approximation is materially better. At \(z=80.0001\), independent scaled-Bessel evaluation gives an absolute ratio discrepancy of \(4.0246317389858177\times10^{-10}\).

For the symmetric preparation at \(r/\ell=1000\),

\[
10^6G_{\rm KK}/G_4=0.49992610490321066.
\]

The leading omitted endpoint contribution estimated by integration by parts is approximately \(4.8762631752941855\times10^{-5}\) in these scaled units.

This does not threaten G4. The analytical kernel is exact within the surrogate assumptions. The numerical transform has finite precision and cutoff error.

#### R3-L3 — Nominal V1 flux jump needs an explicit definition

**Script lines 956–968, 1908–1927.**

The exported `c4_flux_jump_red` equals twice the nominal energy-jump coefficient. The corresponding squared-flux difference between the solved vacua differs slightly.

| Preparation | Exported jump | Solved-vacuum squared-flux difference |
|---|---:|---:|
| Jordan | 2.268983002762435 | 2.2689887654824696 |
| Einstein | 2.2688781854044002 | 2.2688800071913477 |

This follows from the shifted minima and the prescribed interpolation. The metadata should distinguish the nominal coefficient, the solved squared-flux difference and the actual flux difference.

---

## 3. Independent verification summary

### 3.1 Effective action and static backgrounds

I independently reconstructed the proper-time kernels using modified Bessel functions, CW counterterms, V2B sector weights, V1 flux profiles, Einstein-frame potential and vacuum decay roots.

Across all fifteen background summaries:

| Diagnostic | Maximum absolute discrepancy |
|---|---:|
| Core \(K_0\) | \(6.217248937900877\times10^{-15}\) |
| Core \(U_0\) | \(1.0842021724855044\times10^{-16}\) |
| Reconstructed vacuum energy | \(1.991191499878253\times10^{-15}\) |
| Vacuum derivative | \(1.673833220987434\times10^{-15}\) |
| Core Hamiltonian | \(4.1715329107683274\times10^{-14}\) |
| Relative endpoint Hamiltonian | \(9.849165927278136\times10^{-11}\) |
| Relative localization sum | \(6.574740751830177\times10^{-13}\) |
| Normalized localization difference | \(2.0828433983608422\times10^{-11}\) |
| Vacuum decay exponent | \(1.301923013841133\times10^{-10}\) |
| V1 solved-vacuum flux energy | \(1.7763568394002505\times10^{-15}\) |

All archived backgrounds satisfy the additional Planck lower bound and signed slope ordering identified in R3-C1.

The V1 Einstein balance correction is \(-4.619574404363114\times10^{-5}\) fractionally. Its revised validation tolerance resolves that correction.

### 3.2 Mutually adjoint Dirac pair

The updated construction uses one square operator and one SVD:

\[
D=U\Sigma V^T,\qquad
v_L=V_{:,0},\quad v_R=U_{:,0},
\]

where the index denotes the lowest singular mode. Both equations use the same singular value.

The square construction removes the dimension-forced cokernel. Actual invertibility additionally requires a positive smallest singular value, which every archived spectrum reports.

I verified exactly, using rational stencil coefficients at dimensions 319, 359, 639, 719, 767, 799 and 879, that

\[
D_1^T=-D_1,\qquad
PD_1P=-D_1,\qquad
PW_4P=W_4^T=W_4.
\]

For even warp and mass coefficients this gives \(PDP=D^T\).

| Contender | Fine \(m_{D0}\) | Relative grid shift | Relative box shift |
|---|---:|---:|---:|
| ZeroEps | \(6.81656529042811\times10^{-9}\) | 0.020611032795702543 | \(1.338463000395081\times10^{-8}\) |
| Arch2 | \(8.73197208704178\times10^{-6}\) | 0.0033114057467663522 | \(2.3488069782166485\times10^{-11}\) |
| V1 Jordan | \(9.384372659408535\times10^{-8}\) | 0.011822933657684572 | \(1.010139575638092\times10^{-8}\) |
| V1 Einstein | \(9.371450376359343\times10^{-8}\) | 0.01182424879595343 | \(6.178836524812567\times10^{-9}\) |
| Symmetric | 0.0022643043939159523 | 0.0014265423995526328 | \(4.97976448049404\times10^{-13}\) |

Primary fine coupled residuals are

\[
\|Dv_L-m_Dv_R\|=2.7884075855692247\times10^{-14},
\]

\[
\|D^Tv_R-m_Dv_L\|=2.454631188874196\times10^{-14}.
\]

The largest residual relative to the reported lowest mass across all grids is \(4.09063431033916\times10^{-6}\). The smallest reported second singular value is 1.0595347238579804.

**Assessment:** convincing finite-box pairing and low-mode isolation. Physical full-line mass and resonance interpretation remain open.

### 3.3 Chiral TT signal

| Contender | Fine \(\Delta G_{\rm UV}\) | Signal-relative grid shift | Signal-relative box shift |
|---|---:|---:|---:|
| ZeroEps | +0.0020170201498155294 | 0.0028730506868116647 | 0.000017937964801509797 |
| Arch2 | −0.0006471883192382677 | 0.004691928705925257 | 0.001771375611449188 |
| V1 Jordan | +0.0026598984744186094 | 0.0019228412929415087 | 0.00017049101509885285 |
| V1 Einstein | +0.0034062795908347265 | 0.0015117510973498955 | 0.00015809422931419646 |

All asymmetric signals preserve sign. The three symmetric-grid signals are

\[
-1.5543122344752192\times10^{-15},\quad
-2.1094237467877974\times10^{-15},\quad
-2.886579864025407\times10^{-15}.
\]

The revised Dirac discretization preserves the previously reported chiral effect.

### 3.4 Scalar Sturm–Liouville spectrum

The continuous BVP interpolant is evaluated at actual half-grid locations. The generalized eigenvalue reduction is symmetric, with 799, 1599 and 1999 interior vertices.

All three reported levels decrease upon domain extension for all five preparations.

| Contender | Fine \(m_0^2\) | Extended \(m_0^2\) | Relative shift |
|---|---:|---:|---:|
| ZeroEps | 0.00017243755522154542 | 0.00017162539701418025 | 0.004709868487300919 |
| Arch2 | 0.016267488727717917 | 0.014997779038816963 | 0.07805197902104681 |
| V1 Jordan | 0.008044546641382776 | 0.007383708195258626 | 0.08214738201959865 |
| V1 Einstein | 0.00804075527199178 | 0.007379920105032096 | 0.0821857082582229 |
| Symmetric | 0.056870599501069145 | 0.055408526543970445 | 0.025708766391168678 |

The maximum fine-or-extended gauge residual is 0.0460497110314886. Core refinement factors range from 3.7243474005084676 to 4.002279824555769.

The extension also changes grid spacing, so this is an empirical domain-extension check. It is not a nested discrete min–max proof.

Finite-domain positivity is supported. The infinite-domain scalar spectrum remains unresolved.

### 3.5 Photon and quartic electromagnetic projection

The vacuum-aligned polynomial has double zeros at both solved vacua. The independently reconstructed minimum quartic decay exponent is

\[
\min(2\beta_\pm-4k_\pm)=1.4874438805026753.
\]

Every archived photon tail and total satisfies the implemented arithmetic exactly.

The primary fine results are

| Quantity | Value |
|---|---:|
| \(I_{\gamma,\rm box}\) | 12.693688569237734 |
| \(I_{\gamma,\rm tail}\) | \(1.0273439515326888\times10^{-30}\) |
| Quartic \(c_G/c_F\) | 0.9999876795966727 |
| Quadratic diagnostic | 0.9999878825710699 |

The quartic Weyl weight \(Z_4Fe^{-4A}\psi_0^4\) is correct under the specified phenomenological coupling. The numerical photon eigenproblem restricts its active support to \(W_\gamma>10^{-14}\). The full-line normalization argument rests separately on the analytical asymptotic decay.

### 3.6 Asymmetry-locked zero-lift continuation

This remains the strongest positive result.

Independent analytical reconstruction of each row's core curvature gives:

| Asymmetry | Equilibrium splitting | Reconstructed \(m_0^2\) |
|---|---:|---:|
| 0.80 | 0.00007903975866337428 | 0.6717032387436617 |
| 0.65 | 0.00007118135938181041 | 0.6717219435300888 |
| 0.50 | 0.00006665327053909843 | 0.6717327214164869 |
| 0.35 | 0.00006382954542256599 | 0.6717394425276626 |

The maximum difference from the stored finite-difference curvature is \(1.0299094910237727\times10^{-11}\).

The archived leading logarithmic prediction and independent regression are

\[
-\frac{2}{m_{0,\rm ref}}=-2.4402890687136836,
\qquad
\text{fitted slope}=-2.443995534126494.
\]

The invariant spread is 0.0038689181799238526 using the script's common reference mass and 0.004540320452699476 using row-specific masses. Both pass the 0.05 threshold.

The symmetric zero-lift obstruction follows locally from the Hamiltonian and smooth ODE uniqueness. The global width law remains a well-supported asymptotic inference.

### 3.7 RS2, graph and controls

The asymmetric kernel

\[
G_5(p)=
\frac{2}{p[R(p/k_-)+R(p/k_+)]},
\qquad R(z)=\frac{K_1(z)}{K_2(z)}
\]

has the correct harmonic-mean low-momentum pole.

All thirty archived warped-radius rows have positive KK terms. Independent reconstruction of \(\gamma\) agrees within \(2.220446049250313\times10^{-16}\).

The primary midpoint and IR values are 0.8730925222305812 and 0.9999994414464467. The fixed-reference flat control correctly gives \(\gamma=0.5\) at all six radii.

The eight-seed graph aggregate means and standard errors independently reproduce within \(1.3877787807814457\times10^{-17}\). Its balanced-core result remains zero by reference subtraction.

All five archived controls support their restricted intended purposes. Both live-control nonconvergence mutations correctly produce `INCONCLUSIVE_SOLVER_FAIL`.

---

## 4. Reproducibility and adversarial validation

### Scientific determinism — PASS

| Artifact | Independently verified SHA-256 |
|---|---|
| Live script | `a36abec3e81466fa79a47706f7147be483ab98ab0550fc19a8aa012a5731b7ee` |
| Published JSON | `3811c13c707e5f29bc713b3e723b18571db5b7c18368a36b2cd997427d45d08a` |
| Published stdout | `7b778e1253771de91cc0f65535655ecf92b817f59c84167af7b3929d059668b4` |
| Scientific payload, both runs | `10e8b626f4eef2987fe56863ac603f42d05a025ea5a24e4378e0f85e2942a1fb` |
| Envelope digest, both runs | `f6eb9d110f8f2e883c4f9531b208c66d162796510db7878198cf69d3f063cc67` |
| Complete canonical envelope excluding three runtimes | `bb821500a87ae86eab033036a1cfb5f1f5446b1431e9bc8e9747e48d5ea7f8db` |

Both envelopes validate and independently reproduce their matrices and stdout. Raw JSON differs exclusively at runtime lines 24, 1976 and 2219. Raw stdout differs exclusively on line 7.

The published JSON and stdout match detB byte-for-byte.

### Guard evidence

| Check | detA | detB |
|---|---:|---:|
| Launcher / child exit | 0 / 0 | 0 / 0 |
| Stderr bytes | 0 | 0 |
| Resource samples | 51 | 53 |
| Maximum sampled memory peak, bytes | 303304704 | 339197952 |
| Maximum swap, bytes | 0 | 0 |
| Memory cap | 16 GiB | 16 GiB |
| PIDs cap | 32 | 32 |
| Memory events / OOM | 0 | 0 |
| Limits and duration verified | Yes | Yes |

Both runs used eight allocated logical CPUs, single-threaded native libraries, unlimited systemd runtime and no wall or inactivity deadline.

### Upstream provenance — PASS

All three requested upstream file and independently reconstructed payload hashes match.

| Reference | Additional verification |
|---|---|
| [Stage C v4d](research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json) | Six source hashes and four reference JSON hashes match |
| [Probe 48](research/substructure_gates/results/probe48_3d_stage3_asymmetric_spin0_spin12_bulk_results.json) | Script hash and pinned measurements match |
| [Probe 53](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json) | Script hash and envelope digest match |

The Arch2 comparison differs from the pinned Stage C ratio by 0.03871488953584579, consistent with its revised qualification.

### Full rehashed schema sweeps

| Sweep | Attempts | Rejected | Accepted changed fields | Unchanged nulls | Uncaught exceptions |
|---|---:|---:|---:|---:|---:|
| Single-key deletion | 1,983 | 1,983 | 0 | 0 | 0 |
| Null substitution | 1,983 | 1,965 | 0 | 18 | 0 |

The sweep covered `derive_p54c_matrix`, `validate_envelope` and `format_stdout`. Deliberately corrupted matrix and digest fields were preserved during reconstruction.

No sweep case reached `validator_exception_*`.

Additional threshold tests confirmed that a Dirac residual of exactly \(10^{-10}\) fails G4, a residual immediately below passes, a 6% mass shift fails G4, and a 20% scalar extension shift fails G3.

**Structural completeness has improved substantially. Semantic integrity remains the blocking defect.**

---

## 5. Final scientific disposition

| Gate | R3 assessment |
|---|---|
| G1 — Static localized gravity BVP | Archived evidence supported. Geometric validator incomplete. |
| G2 — Zero bare \(\Lambda_5\) and C4 | Pass as imposed V2B choices. |
| G3 — Fixed-parameter SL stability | Supported on tested finite domains. |
| G4 — Universality and RS2 | Scoped support for coupled finite-box modes and thin-wall crossover. |
| G5 — Chiral gravity and quartic EM | Archived signal supported under the prescribed couplings. |
| G6 — Zero-lift asymmetric locking | Supported for the archived preparation and continuation. |
| Automated evidence integrity | **Fail** |

The revised canonical open seams correctly retain static flatness selection, phenomenological sector consolidation, fine-sea degeneracy protection, continuum spectra, M-G3 sourced screening and E06-2.

Two qualifications remain important. The \(O(10^{-13})\) bulk-equivalent splitting is a multiplicity rescaling estimate. The supplied model does not independently establish the corresponding microscopic equilibrium. Likewise, the fixed-tension detuning derivative applies to common fractional vacuum-energy scaling.

**Probe 54 supplies no independent derivation of dynamical two-body Newtonian free fall.**

Preserve the asymmetric zero-core-lift mechanism, the coupled finite-box Dirac result, the conditional photon localization result and the asymmetric thin-wall crossover. Clearance requires the geometric, continuation, electromagnetic and spectral integrity defects identified above to be addressed.

**Critical: 1 | High: 3 | Medium: 4 | Low: 3**

# NOT CLEAR