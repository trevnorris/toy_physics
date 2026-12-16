VERDICT: NOT CLEAR | Critical: 0 | High: 4 | Medium: 6 | Low: 3 | Scope: probe55_v2 P55A T1–T5, P55B.1–P55B.5, P55C G1–G6, standalone validator, upstream pins, archived results and guarded detA/detB evidence

The archived scientific data are reproducible across the two guarded runs, excluding explicitly recorded runtimes. Independent reconstruction confirms most reported numerical statistics. **The principal defects concern the gamma-shift predictions, attribution of the KG preparations to Probe 53, and the validator's ability to certify incomplete or inconsistent evidence.**

This was a read-only audit. No repository files were modified. I performed mathematical derivations, source inspection, independent arithmetic on archived arrays, and in-memory validator mutation tests. I did not rerun the full numerical production workflow or SymPy suite.

Repository HEAD is `d459bf9c529f25b339c336a843efef6f84b8f1f6`. The three Probe 55 deliverables are untracked in this checkout, so their audited identities are established by their hashes.

**Reference keys**

| Key | File under `research/substructure_gates/` |
|---|---|
| S | [Probe 55 script](research/substructure_gates/utils/probe_3d_stage3_m_g1_graph_density_and_source_hardening.py) |
| J | [Probe 55 results](research/substructure_gates/results/probe55_3d_stage3_m_g1_graph_density_and_source_hardening_results.json) |
| O | [Probe 55 stdout](research/substructure_gates/results/probe55_3d_stage3_m_g1_graph_density_and_source_hardening_stdout.txt) |
| U50 | [Probe 50 script](research/substructure_gates/utils/probe_3d_stage3_stageB_finite_grain_graphs.py) |
| U53 | [Probe 53 script](research/substructure_gates/utils/probe_3d_stage3_m_g1_grain_graph_backreaction.py) |
| J53 | [Probe 53 results](research/substructure_gates/results/probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json) |

## Critical

None identified.

## High

### H1. The reported gamma predictions use the measured outcome in their denominator

**S:455–463, 1665–1687, 2743–2746. J:770–817, 13541–13588. O:52,71.**

T2 correctly derives the rank-one prediction using the denominator \(H_{ss}^{r}+d^2\alpha\). The numerical implementation instead divides by the observed \(H_{ss}^{\rm raw}\), which already incorporates departures from rank one.

Writing \(a=H_{ps}^{r}\), \(b=H_{ss}^{r}\), the actual model predictions are

\[
\Delta\gamma_1=\frac{a+d\alpha}{b+d^2\alpha}-\frac ab,
\qquad
\Delta\gamma_2=\frac{a+d\alpha+\beta}{b+d^2\alpha+2d\beta}-\frac ab.
\]

Independent reconstruction from the SmoothK0 multiplet arrays gives:

| Dimension | Observed | Reported rank 1 | Model rank 1 | Reported two-parameter | Model two-parameter |
|---|---:|---:|---:|---:|---:|
| D4 | −0.954495 | −1.053957 | −0.965231 | −0.945651 | −0.952328 |
| D5 | −0.329293 | −0.400954 | −0.344664 | −0.322507 | −0.326373 |

The reported D4 rank-one discrepancy is approximately nine times the discrepancy obtained from T2's actual model formula.

The implemented finite-step correction is algebraically correct for its measured-denominator decomposition. Its machine-precision residual is an arithmetic consistency check and supplies no independent predictive evidence.

**Remediation.** Archive both genuine model predictions and the measured-denominator decomposition under distinct names. Report paired uncertainty on the prediction errors.

### H2. P55B.5 does not reproduce the claimed Probe 53 G5b preparations

**S:2155–2163, 2184–2243, 2804–2810. U53:1860–1867, 1871–1914, 2142–2150. J53:18015–18044.**

The upstream G5b preparation differs materially from the Probe 55 preparation.

| Property | Probe 53 G5b | Probe 55 |
|---|---|---|
| Masses | 10/10, 10/15, 18/18 | 10, 3, 1 |
| Gaussian width | 0.85 or 0.45 | 1.0 |
| Momentum | \(-i(N/c)m\Psi\) | Primarily \(-i\sqrt{k^2+m^2}\Psi_k\) |
| Normalization | Initial flat energy \(m\) | Unit charge |
| Stress diagnostic | Projected two-body Fourier norm | Uniform integrated metric derivative |

Even the separately archived `packet_1d_p53_rest_init` omits the upstream width and synchronized metric initialization.

The distinction matters quantitatively. At \(m=10\), Probe 55 reports on-shell \(j/\rho=-0.004975124374803628\) and rest-initialized \(j/\rho=-0.0024934619570783512\). Probe 53's actual projected diagnostic is \(0.0021441256838675973\), with a different definition.

**Remediation.** Reproduce the actual upstream initial data and metric synchronization for a dedicated comparison. Retain the existing calculations as standalone Gaussian packet tests and label them accordingly.

### H3. Standalone validation trusts self-reported provenance

**S:342–366, 2551–2566, 2584–2595, 2836–2850.**

The production path checks upstream files. The `--validate-only` path bypasses that check and accepts any syntactically valid script hash and an upstream dictionary containing `verified=True`.

I tested a modified copy with all three changes together:

- `script_sha256` replaced with 64 zeroes.
- All upstream hash fields removed.
- The complete KG evidence removed.

After recomputing the ordinary payload and envelope digests, the actual CLI returned:

```text
VALIDATE_ONLY: ok=True errors=[]
```

Exit status was zero.

The supplied archives have correct provenance. The defect is in what the validator certifies.

**Remediation.** Recompute the local script hash and upstream pins during standalone validation. Require the exact upstream schema and compare every field. Distinguish archive-internal integrity from independent source verification if offline validation is required.

### H4. Incomplete evidence and contradictory scientific records pass validation

**S:183–197, 2422–2500, 2533–2666.**

Independent mutation tests demonstrated the following accepted cases after recomputing digests where necessary.

| Mutation | Validator result |
|---|---|
| Empty symbolic proof dictionary, negative proof count, truthy `"false"` for `all_passed` | Accepted |
| Deleted equal-mass ladder, rotated-momentum evidence and \(q^2\) scaling | Accepted |
| Replaced a direct VP seed with `99` while retaining the reported null | Accepted |
| Replaced D5 \(H_{sL}\) mean with `999` | Accepted |
| Replaced six Zkin seeds with the single string `["5"]` and matching summary | Accepted |
| Replaced Q-ball kinetic energy with `−999` | Accepted |
| Replaced numeric source diagnostics with Boolean values | Accepted |
| Replaced excluded module runtime fields with arbitrary structured data | Accepted without rehashing |

The validator also raises uncaught `KeyError` or `TypeError` for several malformed inputs, including missing `all_passed` and null worker counts.

**Remediation.** Implement complete nested schemas, exact scalar types, array dimensions, seed identities, physical-domain checks and independent recomputation of all derived fields. Reject missing or undefined evidence before evaluating gates. Return structured validation errors for malformed inputs.

## Medium

### M1. The five symbolic passes overstate the scope of the machine proofs

**S:388–438, 443–481, 484–540, 543–616, 618–648.**

All five mathematical results are defensible under their stated or implied assumptions. The SymPy coverage is narrower.

| Proof | Independent mathematical assessment | Machine-proof limitation |
|---|---|---|
| T1 | Wilson identity and continuum slopes correct | Selected matrix families demonstrate the identity. They do not establish the general operator theorem. |
| T2 | Two-parameter decomposition and shift formulas correct for nonsingular denominators | Constructs the desired parameterization first. The converse from an arbitrary symmetric matrix is absent. |
| T3 | Flat curvature, normalized potential and first-order splitting correct | The split formula is entered directly at line 532. SymPy checks only its limit. |
| T4 | EH expansion, longitudinal independence, shear factor and counterterm correct | Ricci scalar is supplied explicitly. The constructed metric and inverse do not derive it. |
| T5 | Canonical derivatives and conditional balance correct | EH gamma relation and Derrick balance are supplied as inputs. Neither is independently derived there. |

For T3, the missing independent derivation follows from \(p=1-\epsilon\cos(2y)+O(\epsilon^2)\) and \(S=\sqrt{p/Tp}\). In the \(k=\pm1\) subspace, the off-diagonal perturbation magnitude is

\[
\frac{|\epsilon|}{2t}e^{-t}(1-e^{-4t}),
\]

giving the stated splitting to first order. The finite-\(\epsilon\) splitting is not exactly linear.

**Remediation.** Separate symbolic verification of conditional identities from derivations. Add the arbitrary-matrix converse, Fourier perturbation calculation, metric-to-curvature computation and source saddle equations.

### M2. G2–G6 provide narrower coverage than the overall six-check verdict suggests

**S:2425–2529. J:31613–31642.**

- **G2** documents \(10^{-13}\) but implements \(10^{-12}\). It checks two hard-coded SmoothK0 means and two shift inequalities. The upstream Probe 50 gravitational benchmark itself uses TrLog at U50:1816–1828.
- **G3** accepts missing gamma residuals through `or 0.0`. It does not test statistical rejection of rank one.
- **G4** checks selected torus rows and pasted multiplet relabel maxima. Compression scaling and the scalar/spinor responses remain outside its decision.
- **G5** checks only D4 pasted SmoothK0 \(H_{LL}\) suppression. It contains no shear, mixed-longitudinal, D5 or rotation acceptance condition.
- **G6** omits all KG preparations, the second rigid mode, direct virial acceptance and independent verification of the squeeze.

The actual maximum Wilson error, \(3.1530333899354446\times10^{-14}\), satisfies both thresholds. I found no evidence establishing deliberate threshold rigging. Several empirical targets lack documented independent provenance.

**Remediation.** Separate execution validity, benchmark reproduction, hypothesis outcomes and diagnostic-only measurements. Document threshold origins and require all evidence underlying each named decision.

### M3. The convergence test uses outcome-selected seeds

**S:1737–1741, 1791–1814, 1830–1844, 2456–2461. J:2553–2588, 15324–15358.**

The script explicitly selects seeds with clear nonzero beta. D5 seed 1 has the largest absolute SmoothK0 beta among eight seeds. D4 seed 2 ranks third.

| Quantity | D4 seed 2 | D5 seed 1 |
|---|---:|---:|
| VP quadratic ratio | 0.0161269556492916 | 0.014999545097672626 |
| Beta ratio | 0.9554841360150714 | 0.8852962567776421 |

The expected second-order ratio is \(1/64=0.015625\). These selected cases support the truncation explanation. They cannot establish ensemble convergence or exclude selection effects. The gate also accepts arbitrarily large beta ratios and sign reversals.

**Remediation.** Evaluate all eight paired seeds at the smaller step, preferably with an intermediate step, and report paired extrapolation errors.

### M4. A singular source gamma is reported as a huge finite number

**S:2167–2182, 2281–2292. J:31429–31436.**

The isolated surface-tension wall has \(E\propto e^{\phi+2\psi}\), hence exactly \(j/\rho=2\). Its five-dimensional EH gamma denominator vanishes.

Finite-difference roundoff produces `j_over_rho = 2.0000000001025406` and `gamma_5d_EH = -9752230668.924118`.

The latter has no meaningful finite interpretation.

**Remediation.** Use analytic derivatives where available. Detect unresolved or zero denominators and archive an explicit singular status with a null gamma.

### M5. Important numerical evidence is discarded before archival

**S:1389–1402, 1603–1618, 1945–1963, 2054–2064, 2120–2146, 2352–2364.**

The archive retains summary statistics without the underlying observations for the mass ladder, mixed longitudinal channels, rotated axes and full torus trace sweep. Q-ball profile samples and the final shooting flag are also discarded.

The Q-ball solver zeroes the tail starting at its detected minimum and ignores the final shooting classification. The recorded cutoff is \(24.990000000000002\), with preceding amplitude \(1.007581255863474\times10^{-7}\). The small virial residual is encouraging, but independent verification of the tail and discretization error requires additional evidence.

**Remediation.** Preserve per-seed observables, unrounded stencil values, Q-ball terminal diagnostics and radial refinement evidence. Include these in standalone validation.

### M6. Standalone success does not distinguish a failed scientific run

**S:2592–2597, 2666, 2836–2840.**

I constructed a self-consistent failed archive with Q-ball equilibrium \(j/\rho=1.1\), G6 false, five passed checks and `run_valid=false`. The CLI returned `ok=True`, exit zero.

Accepting an internally consistent failed experiment is reasonable for a structural validator. The current CLI cannot independently communicate failure through its exit status.

**Remediation.** Report structural validity and scientific validity separately, with distinct exit statuses or a documented `--require-run-valid` option.

## Low

### L1. Probe 53 bit-for-bit reproduction is overstated

**S:745–748, 771–772, 789–796. U53:784–788, 804–811.**

Independent comparison of 1,152 archived Hessian entries against matching upstream seed subsets found 1,108 floating-point differences. Maximum absolute discrepancy was \(7.28583859910259\times10^{-13}\).

The numerical agreement is excellent. The changed arithmetic ordering precludes the stated bit-for-bit claim.

**Remediation.** Specify numerical agreement with a justified tolerance, or preserve upstream operation ordering.

### L2. Summary regeneration changes KG row order

**S:2805–2810, 2904–2908. O:107–109.**

Regenerating stdout from the sorted archived JSON moves `m_1` ahead of `m_10` and `m_3`. All values agree.

**Remediation.** Iterate using an explicit mass order.

### L3. The crystal control has an antipodal displacement ambiguity

**S:296–307, 763–772, 1331–1335, 1596.**

The \(4^4\) crystal contains exact half-box separations. The minimum-image rounding convention selects a signed displacement at these ties. An odd Dirac displacement kernel on an even periodic lattice needs an explicit antipodal convention to preserve translation symmetry.

For the transverse axes, the half-box Gaussian weight is \(e^{-8}\), so the ambiguity is suppressed but nonzero.

**Remediation.** Average opposite tied images for the kinetic term or use an odd-sided crystal control. Identify the convention in the archived result.

## Independent verification table

| Check | Result |
|---|---|
| T1–T5 mathematical review | Correct conditional mathematics, machine-proof limitations in M1 |
| Wilson noncommuting identity | Correct in both dimensions. No assumption \([D,R]=0\) required |
| Probe 50 TrLog reproduction | q1 and q2 means agree with upstream within \(3.71\times10^{-12}\) |
| Probe 50 archived TT and mass shifts | All 12 TT and three shift mean/SE pairs reconstructed |
| Equal-mass ladder | All 42 mean-level finite-difference identities agree within \(8.68\times10^{-19}\) |
| P55B.2 Hessians | 144 blocks and 72 paired decompositions reconstructed |
| P55B.2 statistics | 5,336 arithmetic comparisons, maximum absolute discrepancy \(5.33\times10^{-15}\) |
| Hessian jackknife errors | 864 reconstructions, maximum relative discrepancy \(9.48\times10^{-14}\) |
| Direct VP ripple | Raw–remap maximum zero. Including volw, maximum \(2.0296264668928643\times10^{-12}\) |
| Gamma finite-step identity | Confirmed, maximum gated residual \(1.5612511283791264\times10^{-16}\). Prediction defect H1 |
| Torus benchmark | All four analytic predictions checked. Maximum archived raw/dense discrepancy \(7.479766628293305\times10^{-7}\) |
| Dense/sparse trace | Code and archived endpoints verified. Sparse volw \(0.05205984981992984\), dense volw \(-1.5265566588595902\times10^{-10}\) |
| RGG compression | All 108 seed-series summaries and 12 scaling ratios reconstructed |
| Gauge completion | All 60 paired shear comparisons reconstructed, maximum absolute mean/SE discrepancy \(6.94\times10^{-18}\) |
| Source derivatives | Gaussian, rigid, bag, shell and Q-ball scaling independently checked, subject to H2 and M4 |
| P55C | All six gates reproduce as written |
| AST inspection | Zero `assert` statements and zero direct RNG calls in S, U50 and U53 |
| Genuine `--validate-only` | Both detA and final JSON return `ok=True errors=[]` |
| Mutation tests | Multiple false acceptances and malformed-input exceptions confirmed |
| Guard receipts | Both successful, limits verified, zero stderr and zero sampled swap |

### Scientific interpretation

**Wilson and Zkin.** Expanding either operator convention gives \(Q_{\rm pasted}-Q_{50}=2mR=m r_W\ell L_{\rm sp}^{\rm cov}\). The continuum Gaussian expansion gives the claimed kinetic slopes. Rescaling

\[
Q_Z=m^2I+\frac{Q_{\rm pasted}-m^2I}{1+mr_W\ell}
\]

is mathematically sound as a low-momentum matching prescription. It changes the entire UV spectrum and introduces mass-dependent regulator effects in the mass derivatives. It does not establish equivalent microscopic operators or matched physical masses on sparse graphs. The D5 pasted mass derivative changes sign across the refinement ladder (O:30–32), so continuum convergence remains open.

**Density.** For an arbitrary symmetric shift with entries \(A,B,C\), the VP condition gives \(C=2dB-d^2A\). Thus \(\alpha=A\), \(\beta=B-dA\) establish the missing converse. The measured SmoothK0 beta deviations are −2.339953304244659 SE in D4 and −5.214939290634791 SE in D5. D5 supplies the stronger evidence against pure rank one. The exact VP null follows directly from the zero volume amplitude shared by these preparations.

**Flat coordinates.** The periodized torus correctly retains self-links. The disordered RGG removes them. Proper-volume weighting is implemented consistently in both constructions. The RGG SmoothK0 compression ratios \(C(2q)/(4C(q))\) are 0.2139135564460152 and 0.1482215431323393. These measurements disfavor pure \(q^2\) scaling at the tested momenta. They establish a finite-graph compression response without determining its long-wavelength limit.

**Gauge completion.** The EH sign and shear conventions are consistent with

\[
S^{(2)}=\frac{M_Dq^2}{4}
\left[\sum_a\lambda_a^2-\left(\sum_a\lambda_a\right)^2\right].
\]

The independent shear stencils genuinely measure \(H_{tt}\). The prediction uses the separately measured \(H_{ps}\). There is no circular assignment of the shear.

| Remapped pasted SmoothK0 | D4 | D5 |
|---|---:|---:|
| \(H_{tt}/q^2\) | 0.0017505213 | 0.0005991316 |
| \(M_{\rm ind}\) from \(H_{ps}\) | 0.0019418281 | 0.0008956314 |
| Paired discrepancy in SE | −0.478 | −1.670 |
| \(\lvert H_{LL}^{rem}/H_{LL}^{raw}\rvert\) | 0.007823 | 0.018800 |

All four reported remapped longitudinal channels are within 1.22 SE of zero in these preparations. The four-seed cubic rotation differences are below one SE (J:29838–29866). The results support compatibility with EH within the measured uncertainty. Exact gauge completion and a universal induced coefficient remain unestablished.

**Sources.** The fixed-canonical-data Hamiltonian and its derivatives are correct. The rigid massless mode reproduces the first derivative of the adiabatic photon energy. Bag and shell cancellation follows from the imposed equilibrium radii. The Q-ball ODE matches the archived potential and regular-origin expansion. Independent evaluation gives

\[
\frac{|-3K+G+3V|}{K+G+V}
=8.21634634789143\times10^{-11}.
\]

The fixed-charge squeeze \(u_\lambda(r)=u(\lambda r)\) correctly requires \(\omega_\lambda=\lambda^3\omega\), giving \(K_\lambda=\lambda^3K\), \(G_\lambda=G/\lambda\), and \(V_\lambda=V/\lambda^3\). At \(\lambda=1.25\), independent reconstruction gives \(j/\rho=-1.5351833583455397\), consistent with the archived finite difference. This is a valid off-equilibrium control.

## Provenance and determinism

All independently calculated hashes agree with the recorded pins at S:104–107 and J:31646–31659.

| Artifact | Verified SHA-256 |
|---|---|
| Probe 55 script | `9f5e3367a9deeab46c289d4b281e7f63f3d041dd1fb06f3e0e5da4c312ffcd52` |
| Scientific payload | `90834d9ebacea8e4852fa73f0e12db0a99c730a624ab40de2837f1fbed97b1ca` |
| Envelope digest | `a0571b8162c0421b0c29cb3d72ecd57eaaa51b66aed427d19054f55db1ae3a2c` |
| Probe 50 script | `4f112effc1775de62962f6b8e1512c701205d6612ef78de94d4fe0a1b10b5dd5` |
| Probe 53 script | `2df466c210e77816e767d8e016a564f88c5ddd04bad168dd0449597442454324` |
| Probe 53 JSON | `6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390` |
| Probe 53 canonical payload | `9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f` |

The upstream source files remain unchanged. Probe 50 is imported for operator reuse. Probe 53 is pinned and its preparation logic is independently reimplemented.

| Guard evidence | detA | detB |
|---|---:|---:|
| Exit code | 0 | 0 |
| `limitsVerified` | true | true |
| `stderrBytes` | 0 | 0 |
| Resource samples | 830 | 808 |
| Maximum sampled swap bytes | 0 | 0 |
| Peak memory bytes | 3861352448 | 3835625472 |
| Effective memory cap bytes | 17179869184 | 17179869184 |
| Effective swap cap bytes | 0 | 0 |

Verified against both `_scratch/s11c/p55_v2_det{A,B}/` directories, including `outcome.json:2–11`, `effective-limits.json:2–4`, `limit-validation.json:2–6`, invocation records, child outcomes and every resource sample.

**Bit-exact qualification.** The canonical scientific payloads and envelope digests match exactly. The complete JSON files differ at J:76,31611,31668, exclusively in the three runtime values. The stdout files differ exclusively at O:115, the runtime line. Both saved stdout files match their respective guard transcripts byte for byte.

**Disposition.** Preserve the existing measurements as reproducible diagnostic evidence. Correct H1–H4 before treating `probe55_v2` as independently validated scientific hardening. The Wilson identity, measured density departure, compression response, independent shear measurements and Q-ball squeeze remain useful results within the qualifications above. The audit establishes no independent derivation of Newtonian free fall for two draining mouths.