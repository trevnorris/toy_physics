**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 0 | High: 5 | Medium: 4 | Low: 2**

The Round-1 critical finding is closed. The live warped \(H=6\) mass–width product is `3.318296593316961e-06`, or `12.813909829576806` times the ceiling. Its row receives `G2=FAIL`, `TENSION_SCOPED`. The live warped \(H=8\) product is `6.547961443698613e-08`, or `0.25285559969559074` times the ceiling. Its row receives `G2=PASS`, `VIABLE_MODULAR_CONDITIONAL`. Both use the calculated Dirac singular value and transverse width. The experimental electron mass enters only the benchmark. [Saved measurements](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json:201) · [Saved verdicts](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_stdout.txt:18)

The audit fails on scientific scoring and validation. I obtained full validation for an integer charge lattice classified as nonquantized, a force below its own zero-mode contribution, and a one-step run with negative maximum amplitude growth classified as a viable Hadamard control. The claimed exact 5D string tension is a leading strong-coupling estimate.

### Artifact integrity

| Artifact | Independently computed SHA-256 |
|---|---|
| Script | `5e85ff440114fae79ce34d085462cf0658cfdb59aed9b83ff497506b99797f94` |
| Results JSON | `c0b7ba515fa3a67dd038d57e867557777c9ddc07ea6a9da5ffbeec3d9afc5c23` |
| Canonical payload | `cb43477db88d463f13d1d61fa37e00a24bf22a34d17cc4d47b3a9dbfa76fa076` |
| Saved stdout | `0b6366efd75c748f71d15e272c667e28e39b112dd75bf981a9de75667c7a2fc4` |

All four match. Guard and child exit codes were `0`, `stderrBytes=0`, the stderr file was empty, and `limitsVerified=true`. The cgroup peak was **119640064 bytes** under a **4294967296-byte** cap. All **43** samples recorded zero swap and zero OOM events. Saved stdout, guard stdout and `format_stdout(payload).encode()` were byte-identical at **2626 bytes**. AST counts were **0 asserts, 0 standalone `_ =` assignments, 0 RNG calls, 0 `.discard()` calls**, and **0 literal `PASS` arguments to `_row`**. All **324** individual leaf deletions failed validation. [Guard outcome](/var/projects/toy_physics/_scratch/s11c/probe43_v2_run1/outcome.json:2) · [Effective limits](/var/projects/toy_physics/_scratch/s11c/probe43_v2_run1/effective-limits.json:2) · [Resource samples](/var/projects/toy_physics/_scratch/s11c/probe43_v2_run1/resource-samples.jsonl:43)

### Round-1 closure

Line numbers refer to the [pinned v2 script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gear1_em_charge_origin_and_saturation.py). Closure is against the [original Round-1 findings](/var/projects/toy_physics/research/substructure_gates/reviews/audit_probe43_r1.md).

| R1 | Status | Code and test evidence |
|---|---|---|
| C1 | **CLOSED** | 947–967, 1011–1095, 1725–1732, 1838–1844, 2431–2452. Separate self-consistent warped solves feed their own rows. Both saved products and ceiling ratios reproduced. |
| H1 | **CLOSED** | 43–57, 140–146, 2598–2599, 2713–2716. The docstring and saved scope note identify the separate solvers and open coupled dynamics. Stdout labels the comparison modular and gives the H8 conditional status. |
| H2 | **PARTIAL** | 2216–2244, 2497, 2579–2590, 2604–2615. Literal row passes and fixed survivor counts are gone. `(440,220,130,90)` gives `G3=PASS`, but `(440,230,130,90)` gives `G3=FAIL`. Both validate `3/3`. Some alternative outcomes still suppress persistence. |
| H3 | **PARTIAL** | 2077–2080, 2350–2369, 2421–2430, 2463–2471, 2501–2508. All five original mutation families were rejected, including `t=.055`, growth `1001`, and separate changes to each of the three Cartesian hedgehog energies. Exact RK time, strict trigger semantics and the spectral bound at \(R=50\) remain unenforced. |
| H4 | **PARTIAL** | 444–462, 492–494, 1568–1570. All three **conditional substitutions** give the advertised factors. The solved smooth monopole itself carries \(4\pi/g\). Under the labeled \(2\pi/g=e\) convention its flux is \(2e\). |
| H5 | **PARTIAL** | 557–590, 1685–1702, 2381, 2585. The string and sheet codimensions are correct. Both numerical methods evaluate the same leading character coefficient. The 5D tension and endpoint charge claims exceed those checks. |
| H6 | **CLOSED** | 299–354, 1243–1279. The four Hamiltonian derivatives and Maxwell curl signs agree. The plaquette law is component-periodic and the radial law couples both polarizations. The saved radial parallel run generated cross-\(B_z\) of `1.1051242903006354e-07`. |
| M1 | **CLOSED** | 25–27, 46–49, 965–967, 1440–1448, 1562–1570. The transverse Dirac width, Skyrmion energy RMS and monopole energy RMS conditional on \(x\le10\) are distinguished. The declared \(10^{-19}\,\mathrm m\) comparison is a structural benchmark. LEP’s \(1.1\times10^{-19}\,\mathrm m\) conversion assumes the positive-interference vector contact model and electromagnetic coupling. [LEP Eq. 3.9](https://arxiv.org/pdf/1302.3415#page=59) |
| M2 | **CLOSED** | 50–53, 1809–1823, 1859–1874. The boxes and distance pairs are explicit. The neutral staple and single-face powers are finite-distance results. |
| M3 | **PARTIAL** | 50–53, 332–354, 1317–1325, 2499–2511. The finite horizon is disclosed and the analytic dispersion establishes Hadamard instability. The matrix can still score that instability `PASS` when the finite-grid threshold is never reached. |
| M4 | **CLOSED** | 277–280, 1489–1490, 1548–1549. Both Higgs derivatives use even parity. At \(h=.05\), the second derivative returned `[2,2]` for \(x^2\) and `[0,.03]` for \(x^4\) at the first two nodes. |
| M5 | **CLOSED** | 2071–2074, 2333–2339, 2708–2722. `ham_rel_k2_n401=0` and `single_face_LL_R50_over_FC=5e-324` returned invalid without an exception. `format_stdout(None)` returned an invalid report. |
| M6 | **CLOSED** | 2664–2668, 2792–2801, 2827–2831. An in-memory second-replacement failure left new JSON, old stdout, and no temporary file. Atomicity is explicitly per file. Changing `runtime_s` preserved the payload digest as documented. |
| L1 | **CLOSED** | 299–313, 343–349, 386–395, 560–567. The BI Legendre identity uses symbolic transverse fields on the positive-root branch. Derrick scaling includes the 3D Jacobian. Single-valuedness is checked for integer winding. The monopole core scale remains an explicit convention. |
| L2 | **CLOSED** | 223–232, 1262–1266. Under `python3 -B -W error`, the radial parallel call at `B0=0` completed 400 steps to `t=4.0`, with `v_live=0.9999931629240264` and zero cross-\(B_z\). |

### Remaining findings and reproductions

For the mutation tests below, each case starts from a fresh in-memory copy of the pinned JSON. I regenerated the matrix and digest before scoring, so stale hashes or copied verdicts cannot explain the results.

```python
import json, runpy
from pathlib import Path

src = next(Path("research/substructure_gates/utils").glob(
    "probe_3d_stage3_gear1_em_charge_origin_and_saturation.py"))
m = runpy.run_path(str(src))
p = json.loads(m["JSON_OUT"].read_bytes())
a, b = p["modules"]["P43A"], p["modules"]["P43B"]

def score():
    p["modules"]["P43C"] = m["_run_p43c"](a, b)
    p["payload_sha256"] = m["compute_payload_sha256"](p)
    return m["validate_results"](p)
```

| Severity | Finding and reproduction |
|---|---|
| **High 1** | **The Q-ball gate cannot distinguish a charge lattice.** At 1760–1765 and 2216–2244, set the four charges to `(440,230,130,90)`, update `qball_Q_max_over_min=440/90` and `qball_ratio_01_nonint_dist=abs(440/230-round(440/230))`. `score()` returns `(True,3,3)` and `G3=FAIL`, although every charge is an integer multiple of 10. With `(440,150,150,90)` the same procedure also validates the saved finite `dEdQ_mid`, although its defining secant at line 1760 has zero denominator. |
| **High 2** | **An alternative BI outcome invalidates every row.** Set `bi_blew_up_1p70=True` and `bi_v_perp_B0_1p70=0.0` in the 1A block. Zero is the solver’s own event-return speed at 1323–1324. Line 2497 requires the opposite event outcome to validate the *cosine* control. Lines 2579–2590 make all eleven rows unresolved, `score()` returns `(False,1,3)`, and 2827–2831 suppresses persistence. |
| **High 3** | **The 5D tension is reported at unsupported precision and scope.** Lines 1687–1702 give `1.6291111057915366` by quadrature and `1.629111105795436` by Bessel functions. Both evaluate \(-\log t\), \(t=I_1(.4)/I_0(.4)\). In a 5D Wilson surface, one minimal plaquette can be replaced by the other five faces of a cube, preserving the boundary and adding relative weight \(t^4\). There are six transverse choices per interior plaquette. This omitted class alone has leading relative coefficient `6*t**4 = 0.00887350903354674`. The reported quadrature discrepancy measures integration accuracy only. The two energies are `6*sigma` and `100*sigma` by construction, and line 2585 awards the bulk puncture `G3=PASS` using the separate sheet’s winding. The exact Bessel area law is available for the two-dimensional plaquette theory. [Exact 2D result, Eq. 5](https://arxiv.org/pdf/hep-lat/9709104#page=3) |
| **High 4** | **The Hadamard control can become `VIABLE_SCOPED`.** On the saved control apply `update(blew_up=False, steps_taken=1, t_reached=.01, max_amp_growth_ratio=-1.)`. Lines 2499–2511 accept it `3/3` with `G4=PASS`. Lines 1304–1325 require growth at least one and a full 400 steps on a no-event run. A full-horizon record with growth `10` also receives `PASS`, although \(\cos(1.7)<0\) gives continuum growth \(\exp(0.35894915279956385\,|k|t)\). Separately, `blew_up=True` with growth exactly `10000`, and `t_reached=math.nextafter(3.89, math.inf)` with 389 steps, both validate. |
| **High 5** | **Impossible field measurements retain full validation.** Set H6 `single_face_LL_R50_over_FC=.99995` and recompute `single_face_eff_power=log((F30/30**2)/(.99995/50**2))/log(50/30)`. `score()` returns `(True,3,3)`. From the saved zero and first mode alone, 1707–1713 require at least `1.0000003237708033`. The corresponding H8 mutation also passes, below its bound `1.0000068771436004`. Lines 2350–2371 and 2416–2446 check only \(R=30\). Independently, setting only H8 `k_ads=.05` passes at 2059. With \(A(0)=0\) and \(A'\le0\), the box-plus-tail formula at 752–754 and 822–829 then gives \(i_{\rm tot}\le40+1/.05=60\), against the retained `4030.501965109976`. |
| **Medium 1** | **The third monopole normalization lacks the asserted unit-charge identification.** Substitute `g=2*pi/e` into the actual flux at 492–494. It gives `(4*pi/g)/e = 2`. The `4*alpha_EM` product at 450 and 1570 is algebraically correct. Identifying that smooth solution with a unit electric charge requires an additional charge-lattice or representation match. |
| **Medium 2** | **H8 evidence changes the H6 disposition.** Add `2e-9` to H8 `q_R_over_g4` and its P43B copy, leaving all H6 data untouched. `score()` returns `(True,3,3)` and H6 changes from `TENSION_SCOPED` to `KILLED_SCOPED`. Line 2453 combines both preparations into one `g5_mir`; 2605–2613 reuses it for the wall, staple, 1A and linear-control rows. |
| **Medium 3** | **Stdout can contradict its own validated matrix.** Multiply H8 `m_D0_tunneling` and its three dependent P43B entries `arch2_H8_mD0`, `arch2_H8_mr`, `arch2_H8_ratio_to_ceiling` by ten. `score()` returns `(True,3,3)` and H8 becomes `G2=FAIL`, `KILLED_SCOPED`. Lines 2758–2759 still print **`2.53x ceil < 1 -> PASS`**. |
| **Medium 4** | **The claim of escape “via 4D w-winding” has no winding calculation.** At 935–946, reflection changes the sign of `s_mid` while `M_eff` depends on its square and an even `F_mid`. Thus `M_eff(-w)=M_eff(w)` and the exterior mass signs agree. The bilayer supports a small singular value. The isolated-kink proof at 525–531 does not establish a nonzero bilayer index. Moreover, 1013–1024 and 1048–1063 recalibrate material parameters between H6 and H8. These two warped points do not establish the exponential law claimed at 37–41 for fixed material parameters. |
| **Low 1** | **The conditional-survivor count includes unconditional rows.** With `(440,220,130,90)` from H2, 1A becomes `VIABLE_SCOPED`. Lines 2617–2624 report `n_viable_conditional=2` although only H8 has `VIABLE_MODULAR_CONDITIONAL`. |
| **Low 2** | **The pulse centroid uses a quadratic energy approximation.** At 1291–1299 the weight is half the field increment dotted with its constitutive increment. For BI with `b=1, B=0, D=1`, this gives `0.35355339059327373`, while the Hamiltonian gives `0.41421356237309515`. The saved small-amplitude speeds remain meaningful as centroid measurements. At finite amplitude the weight differs from the nonlinear perturbation energy. |

### Physics disposition

The finite-box calculations support a structural mass–width crossing between the two calibrated warped slabs, near-Coulomb single-face forces over the tested distances, and strong suppression for the explicitly neutral staple. The four-component PDE supports the BI small-signal speed and the distinct plaquette and radial-cosine responses over the recorded horizon. The classical soliton products exceed the declared benchmark at the tested couplings. The \(H=8\) row remains a **modular conditional** result. Mechanical generation of electric charge, discrete occupation, a brane scattering form factor, a shared matter–BI capacity law, the physical electron mass, and Newtonian free fall remain open.

The audit was read-only at HEAD `76b88908a30b080e9dfc0d2df87a222166e406cc`. The three target artifacts were untracked, so their hashes identify the audited revision. I inspected the pinned solver and guarded run, and executed targeted in-memory checks without replaying the full production job. No files or commits were created.