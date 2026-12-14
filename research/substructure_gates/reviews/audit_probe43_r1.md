**Verdict: NOT CLEAR**

**Severity Summary: Critical: 1 | High: 6 | Medium: 6 | Low: 2**

The four digests match. The guard run succeeded, all eight SymPy booleans reproduced, and all 247 individual leaf deletions were rejected. The principal failure is scientific: **the live warped Arch2 \(H=6\) mass–width product exceeds the probe’s electron ceiling by a factor of 12.813909828813445, yet its row receives `G2=PASS`.** The passing gate uses a flat \(H=8\) calculation and a separate expression containing the experimental electron mass. I also reproduced `RUN_VALID: True` with physically impossible measurements.

The audit was read-only. The three target artifacts were untracked at HEAD `76b88908a30b080e9dfc0d2df87a222166e406cc`, so the supplied hashes identify the audited revision. Line numbers below refer to the [pinned script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gear1_em_charge_origin_and_saturation.py).

### Critical finding

**C1. The sole survivor passes a different mass–radius test from the one reported.** Lines **1744–1753, 2252–2275, 2419, 2570–2573**. The code computes the live warped product correctly, checks that it was copied correctly, then omits it from the `escaped` decision. These three calculations reproduce the discrepancy directly from the saved values.

```python
5.088947023547357e-06 * 0.6520595670902058   # 3.3182965931192808e-06, warped H=6
3.3182965931192808e-06 / 2.5896050756169176e-07  # 12.813909828813445
0.00051099895 / 3.459e15                    # 1.4773025440878866e-19, printed “phys mr”
```

The last expression assumes the electron mass and a radius \(1/\Lambda\). It contains neither the calculated eigenmass nor the calculated width. With the stated cutoff, the warped eigenmass corresponds to approximately \(1.7603\times10^{10}\) GeV. The **flat** \(H=8\) product, `6.529603056815442e-08`, genuinely clears the numerical ceiling. That supports a tunable tunneling mechanism. It leaves the live Arch2 electron identification unresolved. The saved stdout places the flat pass and the substituted “phys mr” together while omitting the live product. [Results JSON](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json:141) · [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_stdout.txt:10)

### High findings

| ID | Source lines | Finding and reproduction |
|---|---|---|
| **H1** | **121–126, 897–934, 1166–1186, 1673–1702, 2414–2419** | **The shared-medium result is assembled from separate models.** The wall solver normalizes Dirac singular vectors and overlaps them with a photon mode. The BI pulse solver receives `model, polarization, B0` and no wall state, matter current, or occupation. The wall row inherits `g4_bi` from 1A and receives literal G1 and G5 passes. For a constant photon zero mode, `sum(rho_L)*dw = sum(rho_R)*dw = 1` already gives equal normalized couplings. This supports coupling universality for an assumed charged field. A mechanical source of charge, compact BI dial, and shared capacity with that source remain untested. |
| **H2** | **140–150, 2115–2117, 2396–2423, 2438–2447, 2457–2467, 2634–2639** | **Validation requires the announced scientific outcome.** Twelve `PASS` cells are literals in the row constructors. The validator compares the derived overall statuses with a prewritten list and requires exactly `1/9/0` viable/killed/unresolved. For example, set the two middle Q-ball charges to `170` and `180`. The G3 rule calls this `PASS` merely because monotonicity broke. The row becomes unresolved, validation fails, and `main()` skips persistence. A failed expectation can therefore suppress a well-formed alternative result. Conversely, charges `440, 220, 130, 90`, all integer multiples of one unit, receive the published failure-of-quantization verdict and full validation after updating their ratio. |
| **H3** | **1021–1024, 1061–1073, 1635–1642, 1971–1986, 2033–2040, 2206–2229, 2253–2268, 2285–2295, 2324–2331** | **Contradictory measurements pass all three modules after rehashing.** The independent examples below preserve the saved matrix. They include a width 100 times larger than its mathematical maximum, a force below its own spectral lower bound, and an impossible RK4 step time. Exact-key checks work. They do not establish these physical identities. |
| **H4** | **407–410, 423–449, 1492–1507, 2152–2153, 2179–2180** | **The electric–magnetic duality argument uses the wrong coupling.** Proof 5 gives flux magnitude \(4\pi/g\). If that flux is identified by duality with the measured electric charge \(e\), the matching is \(4\pi/g=e\). Thus \(4\pi/g^2=\alpha_{\rm EM}\). The code instead sets \(g=e\) and uses \(1/\alpha_{\rm EM}\). Replacing the BPS expression with `M_over_MBPS*x_rms_core*alpha_em` gives `0.024324405358834175`, or `93930.94564057961` times the assumed ceiling. The saved ordinary magnetic benchmark `456.78472553220666` is correct at \(g=e\). Its attribution to the electrically reinterpreted monopole is wrong. A \(2\pi/g\) convention would require separate charge-lattice matching and gives \(4\alpha_{\rm EM}\) in the product. |
| **H5** | **523–544, 1530–1535, 1607–1613, 1714–1721, 2232, 2417** | **The 2D vortex does not establish a flux string in four spatial dimensions.** Reproduce by counting dimensions: `4 - 2 = 2`. An Abelian-Higgs vortex with two transverse coordinates extends over a spatial sheet in that bulk. Its integrated energy is per unit sheet area. Equivalently, the Maxwell dual field strength in five spacetime dimensions has degree three, whereas the implemented vortex integrates a two-form. A reduction or wrapping prescription could produce an effective string. The two saved energies are exactly `pi*tension*6` and `pi*tension*100`, with no such prescription or independent length simulation. The vortex tension survives the audit. The 4D-bulk puncture exclusion does not follow from it. |
| **H6** | **295–299, 1214–1229, 1689–1691** | **The parallel cosine evolution omits a nonlinear Maxwell equation.** For the stated action, \(H_z=B_0\sin(s)/s\), where \(s=\sqrt{B_0^2+B_y^2}/b\). A nonuniform \(B_y\) gives \(\partial_tD_y=-\partial_x H_z\), which the parallel branch omits. My four-component evolution at the saved amplitude and \(B_0/b=0.8\) generated `max(abs(delta_Bz)) = 1.1051242836525123e-07` at \(t=4\). At amplitude `0.3` it reached `0.01013688136839613`. The small-signal parallel speed still reproduced. Also, the radial cosine is periodic in field magnitude, with no independent plaquette-angle periodicity: `cos(0.8)=0.6967067093471654`, while `cos(hypot(0.8,2*pi))=0.9987137717220056`. |

#### Reproducing the accepted contradictions

Run this setup from the repository root with `python3 -B -W error`. It imports the script without invoking `main()` and changes only in-memory copies.

```python
from pathlib import Path
import copy, json, runpy

path = Path("research/substructure_gates/utils/"
            "probe_3d_stage3_gear1_em_charge_origin_and_saturation.py")
m = runpy.run_path(str(path))
original = json.loads(m["JSON_OUT"].read_bytes())

def fresh():
    p = copy.deepcopy(original)
    a = p["modules"]["P43A"]["warped_subm5_slab_arch2"]
    b = p["modules"]["P43B"]
    return p, a, b["cand_1c2_4d_wall_plus_compact_bi"], b["controls_must_fail"]

def score(p):
    p["payload_sha256"] = m["compute_payload_sha256"](p)
    return m["validate_results"](p)
```

Each row starts with `p, a, w, t = fresh()`. **Every row returned `(True, 3, 3)`.**

| Mutation | Contradiction |
|---|---|
| `w.update(flat_mD0_H8=1e-10, flat_mr_H8=2e-7, h4_to_h8_suppression_ratio=w["flat_mD0_H4"]/1e-10)` | The inferred standard deviation is `2000`. A normalized density on `[-20,20]` has standard deviation at most `20`. |
| `a["warped_3c_photon"]["m_gamma1"] = 0.30` | The saved zero- and first-mode overlaps alone then require `F_LL(R30)/F_C >= 1.0023855265233446`. The saved total is `1.0003330935428516`. Every higher LL contribution is nonnegative. |
| `a["kap5"] *= 2` | Line 1061 requires \((\Lambda/M_5)^3=3\kappa_5/c_\phi\). Both sides originally equal `0.008327143608649563`. Only one side doubles. |
| `t["kill_supercritical_cosine_hadamard"]["t_reached"] = 0.055` | Line 1263 records `step_i*0.01` for integer `step_i`. This time cannot be emitted. Changing the reported growth to `1001.0` also passes, below the finite-amplitude trigger of `1e4`. |
| `t["kill_bare_3d_hedgehog"]["E_L20"] = 260.0` | For the implemented preparation, the exact middle energy is \(4\pi(20-1)\). The validator uses only the endpoints for its slope. |

### Medium and low findings

| ID | Source lines | Finding and reproduction |
|---|---|---|
| **M1** | **78–83, 932–934, 1371–1378, 1495–1502** | **The experimental radius and the three solver radii describe different observables.** The code uses a transverse Dirac width, a Skyrmion energy RMS radius, and a monopole energy RMS conditional on \(x\le10\). It computes no brane electromagnetic form factor connecting them to electron scattering. The monopole’s full energy RMS diverges from its Coulomb tail. In independent Skyrmion collocation, increasing the outer radius from 30 to 60 moved the RMS from `1.4293948450106804` to `1.4433651120694015`. Also, the combined LEP result gives \(1.1\times10^{-19}\) m for a specified positive-interference vector contact model and electromagnetic coupling. The cited class of H1 analyses constrains a quark radius. The script’s \(10^{-19}\) m is usable as a declared benchmark with those qualifications. [LEP, Eq. 3.9](https://arxiv.org/pdf/1302.3415#page=59) · [H1 analysis](https://arxiv.org/abs/1107.2478) |
| **M2** | **452–484, 789–793, 860–892, 1623–1642, 1723–1739, 1771–1786** | **The measured force laws have a finite-box and finite-distance scope.** The warped tower closes at \(\lvert w\rvert=20\). Comparing 20 and 40 massive modes checks truncation on that box. It does not establish an infinite-bulk odd spectral gap. For the stated extrapolated tail, translating a fixed-width trial function outward makes its Rayleigh quotient \(\int We^{2A}f'^2/\int Wf^2\) scale as \(e^{-2k_{\rm AdS}w}\). The numerical staple also retains small even-mode overlaps on its staggered grids. In the unconfined control, the analytic discrete spectrum gives power `3.000732777635185` over \(R=10,20\), and `2.000000000349077` over \(R=1000,2000\) on the same box. Exact neutral zero-mode cancellation survives. An infinite-distance exponential fit requires additional spectral evidence. |
| **M3** | **104–110, 1241–1249, 1258–1268, 1284–1293, 1687–1688, 1768–1769** | **Global BI stability and a physical cosine blowup time are overclaims.** The BI test covers one perpendicular pulse to \(t=4\). The supercritical cosine run uses one-tenth its amplitude. Keeping `dt/dx=0.2` and the box length fixed, the cosine threshold was unreached by \(t=4\) at `dx=0.1`, reached at `3.89` at `dx=0.05`, and reached at about `1.97` at `dx=0.025`. The analytic sign is decisive: \(v_\perp^2=\cos(1.7)<0\) gives linearized growth \(e^{0.35894915\,|k|t}\). That establishes Hadamard ill-posedness. The threshold time is grid-dependent. The BI return error `4.7400897618948744e-11` measures a finite forward/backward integrator test. |
| **M4** | **238–246, 401–402, 1417–1433, 1478–1483** | **The monopole Higgs function has the wrong origin parity in the stencil.** The code’s own \(H=x\coth x-1=x^2/3+O(x^4)\) is even. Line 1419 uses the odd ghost extension. With `x = 0.05*np.arange(8)`, `_d2_4th_1d(x*x,0.05,odd_0=True)[1]` returns `2.1666666666666665` for exact derivative `2`. The endpoint energy also uses an odd first derivative. Independent regular-origin collocation confirms the gross masses, while the tiny discrete residual does not measure this local consistency error. The BPS outer BC actually imposed is \(H'=1\) at line 1431. |
| **M5** | **1978–1981, 2200–2210, 2480–2501, 2517–2521, 2598–2599** | **Malformed finite inputs can raise during validation and reporting.** `a["ham_rel_k2_n401"]=0.0` followed by `score(p)` raises `ZeroDivisionError`. Setting `single_face_LL_R50_over_FC=5e-324` also raises after division by \(50^2\) underflows. `m["format_stdout"](None)` raises `AttributeError`. The intended invalid-result report is therefore unavailable for these inputs. |
| **M6** | **2474–2477, 2605–2608, 2630–2639** | **Persistence is atomic per file only.** I ran `main()` with saved modules and an in-memory filesystem double. An ordinary invalid result returned `1` with zero replacement calls. Injecting `OSError` on the second `os.replace` left **new JSON, old stdout, and a temporary stdout file**. The on-disk originals were untouched by the test. Also, `runtime_s` is deliberately excluded from the payload digest: changing it to `0` preserves both that digest and full validation. The external whole-file JSON hash covers it. |
| **L1** | **279–293, 350–358, 407–420, 525–532** | **Several “raw proof” labels exceed the assertions.** Both BI inversions are tested at one rational substitution. I independently simplified the general squared inverse residuals to zero and checked the physical branch sign. The Derrick scaling powers and \(r_{\rm core}=1/(gv)\) are supplied. The vortex symbol `n_w` is positive real, so the flux identity also holds for `n_w=1/2`. Single-valuedness of the phase supplies the missing integer condition. |
| **L2** | **1218–1221** | **The parallel cosine branch fails at zero background under the required warning policy.** `m["_run_nonlinear_maxwell_1d"]("cosine","par",0.0)` raises `RuntimeWarning: invalid value encountered in divide`. `np.where` evaluates the division before selecting the removable limit. The saved \(B_0/b=0.8\) case is unaffected. |

### Verified physics disposition

All eight entries of `_p43a_sympy_proofs()` returned `True` under `python3 -B -W error`. Their mathematical scope is as follows.

| Proof | Lines | Disposition |
|---|---:|---|
| 1 | 259–312 | The raw Hessians give both BI polarizations \(v^2=1/(1+B_0^2/b^2)\) on the magnetic background and \(1-E_0^2/b^2\) on the specified electric background. The cosine eigenvalues are \(\sin u/u\) and \(\cos u\). The BI inversion signs agree on the physical branch. H6 concerns the subsequent nonlinear cosine evolution. |
| 2 | 314–339 | The Noether density, radial Euler–Lagrange equation, and stationary-branch identity \(dE/dQ=\omega\) have the stated signs. Independent collocation at \(\omega=0.814,0.816\) gave a centered secant of `0.8149955970780118`. This is a classical global U(1) charge. |
| 3 | 341–359 | Cartesian differentiation gives \(2/r^2\) away from the origin and \(E=4\pi f_\pi^2(L-r_0)\). The numerical control at 1756–1763 integrates a constant after inserting this result. It is a quadrature check rather than the bare-hedgehog BVP advertised at line 18. |
| 4 | 361–421 | The SU(2) trace reduction, Skyrme radial ODE, topological term, YMH radial square completion, and Prasad–Sommerfield substitution agree. The Skyrme bound is \(6\pi^2 f_\pi/e_S\) in these conventions. The BPS core-scale identity uses the explicitly chosen \(1/(gv)\). |
| 5 | 423–450 | The implemented check uses the asymptotic connection \(K=0\) on the positive axis. I independently retained arbitrary \(K(r)\): the projected curvature gives \((K^2-1)/(gr^2)\) and the Higgs-direction term gives \(-K^2/(gr^2)\). The sum is \(-1/(gr^2)\). \(E=0\) follows from the static \(A_0=0\) preparation. The result excludes an electric field for that preparation. |
| 6 | 452–485 | `Integral.transform` genuinely implements reflection for arbitrary densities. Opposite charges cancel the constant mode. Mirrored profiles add in the odd channel and cancel in the even channel. Neutrality and mode parity are inputs. The symbolic potential contains three modes. |
| 7 | 487–521 | The isolated kink solution is normalizable with norm integral \(2/M_b\). Direct matrix squaring gives the two spin terms \(\mp qB\) and tree-level \(g=2\) for the assumed minimally coupled Dirac operator. The bilayer mass profile at line 907 has the same sign at both outer ends and produces a nonzero tunneling mass. The isolated-kink proof does not establish a protected exact bilayer zero or the origin of spin and occupation. |
| 8 | 523–556 | The BPS square has the correct boundary sign at line 552 and gives \(T=\pi v_m^2\) in the chosen winding-one sector. Finite energy plus single-valuedness gives \(2\pi n/g_m\). Four-spatial-dimensional radial Laplace gives the unique **positive decaying** exponent \(p=2\) and force \(R^{-3}\). The constant harmonic solution is excluded by the stated positive-\(p\) assumption. |

The independent numerical checks support these narrower conclusions:

- **1A.** The four Q-ball solutions reproduced by independent collocation. The saved charges range from `445.5608564849351` to `92.20506572406815`. The initial pulse really has Gaussian \(D\) and zero magnetic perturbation, with no imposed propagation speed. At \(B_0/b=1\), independent four-component BI evolution gave perpendicular and parallel speeds `0.706931105645994` and `0.7069272014371892`. Subcritical cosine birefringence reproduced. The linear control gave `0.9999931850210828`. The lab and magnetar slowdowns, `1.3328908523469013e-92` and `1.3328908523469018e-72`, reproduce **conditional on \(b=\Lambda^2\)**. They are predictions from that scale choice, not measured bounds.
- **1B.** Independent collocation gave Skyrmion `E/Bog = 1.2314090379387064`, `I2/I4 = 0.9999404679335748`, and baryon number `0.9999999952748878` at outer radius 30. The saved mass–radius excesses hold at the two specified Skyrme couplings and scale as \(e_S^{-2}\). Independent BPS and non-BPS monopole masses were `1.0000000000586202` and `1.291820788306341` in BPS units. These support the soliton calculations subject to H4 and M4.
- **1C-1.** Independent vortex collocation reproduced unit winding flux and tensions approximately `1.00000` and `1.15676` for \(\beta=1,2\). The flux integral is constrained by the endpoint values of \(a\). Reconstructing the warped spectrum from the saved slab parameters reproduced the 20- and 40-massive-mode sums. The saved single-face effective power is `2.0006513265654466`. The staple ratios are `0.000665578001395457` and `6.274596946260231e-07` at \(R=30,50\). These are strong finite-box results for an explicitly neutral staple.
- **1C-2.** Recomputing the flat \(H=4,6,8\) sweep confirmed the strong tunneling suppression. Reconstructing the warped background independently at the saved parameters gave \(H=5.999999999173777\), \(m_{D0}=5.0889470319303045\times10^{-6}\), and width `0.6520595670890228`. Left and right normalized charges agree closely with each other. Each saved value differs from unity by about \(5.02\times10^{-9}\). **`VIABLE_CONDITIONAL_NEEDS_DISCRETE_OCCUPATION` understates the open conditions.** The live mass and observable charge radius, the compact shared-medium coupling, and discrete occupation all remain open. Gear 2 and Newtonian free fall received no independent input from this probe.

### Artifact and deletion checks

| Artifact | Independently verified SHA-256 |
|---|---|
| Script | `eb4a20e857015d89c26c9db0233c070168c58647a32a27f55e9b04f11c7ebc0e` |
| Results JSON | `e3b102506457b6e781aa718cc966b630af4d515546459b4095a3b0650c9c5267` |
| Canonical payload | `19b750aebeac1c3e38706755c61724b3692ef6cb38e6b03030e0a5d0ad41de15` |
| Saved stdout | `d24ab9eb3b16ca53d9186ad3dd2b4e0d9e00b0218c598554bca361f36f71ac95` |

Guard and child exit codes were both `0`, `stderrBytes=0`, and `limitsVerified=true`. The recorded peak was **118292480 bytes** under a **4294967296-byte** cap. Swap was capped at zero and all 17 samples recorded zero swap and zero OOM events. Saved stdout, guard stdout, and `format_stdout(payload).encode()` were byte-identical at **2483 bytes**. AST counts were **0 asserts, 0 standalone `_ =` assignments, 0 RNG calls, 0 `.discard()` calls**. [Guard outcome](/var/projects/toy_physics/_scratch/s11c/probe43_v1_run2/outcome.json:2) · [Verified limits](/var/projects/toy_physics/_scratch/s11c/probe43_v1_run2/limit-validation.json:4) · [Final resource sample](/var/projects/toy_physics/_scratch/s11c/probe43_v1_run2/resource-samples.jsonl:17)

Deleting each of the **51 P43A** and **109 P43B** leaves individually made `_derive_p43c_matrix` return **10 unresolved rows** every time. All **83 P43C** leaf deletions and all **4 top-level metadata** deletions also failed validation. The deletion defense is effective. The decisive integrity failure is that intact, rehashed, internally contradictory measurements can still receive the published scientific verdict.