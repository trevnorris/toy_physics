**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 0 | High: 4 | Medium: 5 | Low: 1**

All four hashes match. The saved run validates `(True, 3, 3)`, and its stdout reproduces byte for byte. The scientific verdict fails independently of artifact integrity. Among the live counterexamples, an exact charge lattice was classified as continuous, a constant force was accepted as an unconditionally viable control, and changing only a radial-cosine speed killed the Born–Infeld wall candidate.

### Artifact and execution integrity

| Check | Independently verified result |
|---|---|
| [Script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gear1_em_charge_origin_and_saturation.py) | `05c56ba6acf44176e08f8a32d7054236acd305dda158bbcd0e0623d90a835ef0` |
| [Results JSON](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json) | `ae1976ddeb9cb8d75c15b3d703a7d66c0234914f78d3df32bb1cee807a3606db` |
| Canonical payload | `bc7313c24d9b905afd0cab6aba5f51c40546438d60968929d57fca11059d5e34` by independent serialization from disk and by `compute_payload_sha256` |
| [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_stdout.txt) | `a3555e1e0c362e9404a8f35e2200631464db6027cf8edd01bf4584a6c63b929b` |
| Output and exit | Saved stdout, guard stdout and `format_stdout(payload).encode()` were identical across all **2,779 bytes**. Guard and child exited `0`. Stderr was empty. `limitsVerified=true`. [Guard outcome](/var/projects/toy_physics/_scratch/s11c/probe43_v3_run2/outcome.json) |
| Resources | Maximum sampled `memory.peak` was **120659968 bytes**, under a **4294967296-byte** cap. All **43** samples had zero swap, `oom`, `oom_kill` and `oom_group_kill`. [Resource samples](/var/projects/toy_physics/_scratch/s11c/probe43_v3_run2/resource-samples.jsonl) |
| AST | Zero asserts, standalone `_ =` assignments, RNG calls or `.discard()` calls. Across all 11 `_row` calls, zero literal `PASS` or `FAIL` arguments. |
| Single-leaf deletion | **335/335 rejected**, with zero exceptions. This covered 4 header, 94 P43A, 144 P43B and 93 P43C leaves. Rejections held with digest verification disabled, ruling out stale hashes as the explanation. |

Each scientific mutation started from a fresh in-memory copy. `score()` below means regenerate P43C with `_run_p43c`, regenerate the canonical digest, then call `validate_results` with digest verification enabled. Line numbers refer to the pinned v3 script. [Validation entry point](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gear1_em_charge_origin_and_saturation.py:2879) · [Round-2 findings](/var/projects/toy_physics/research/substructure_gates/reviews/audit_probe43_r2.md:59)

### Round-2 closure

| R2 | Status | Live evidence and v3 lines |
|---|---|---|
| H1 | **PARTIAL** | With consistent energies and secants, `(440,230,130,130,90)` and `(440,230,130,120,90)` both validated `3/3`, `G3=PASS`. For `(440,150,150,150,90)`, restoring just the saved nonzero `dEdQ_mid` gave `(False,1,3)`. The cutoff and producer failures below remain. Lines 1859–1866, 2343–2379, 2406–2416. |
| H2 | **PARTIAL** | `bi_blew_up_1p70=True`, `bi_v_perp_B0_1p70=0.0` returned **`(True,3,3)`**. Only 1A and the two BI wall rows changed. A no-event speed of `0.25` also scored cleanly. Other constitutive outcomes still preempt or change unrelated rows. Lines 2371–2375, 2400–2433, 2781–2816. |
| H3 | **CLOSED** | Reproduced `6*t**4 = 0.00887350903354674` and `sigma_6cube_est = 1.6202767349846585`. A 1% mutation to either was rejected. Both bulk rows reported `G3=CONDITIONAL`, including after varying the sheet flux within its accepted range. Output labels the tension **leading**. Lines 1772–1799, 2541–2552, 2783–2788, 2810–2811, 2968. |
| H4 | **PARTIAL** | The one-step no-event record with growth `-1`, event growth exactly `10000`, and `nextafter(3.89,+inf)` were rejected. Full-horizon no-event growth `10` validated `3/3` with `G4=FAIL`. An impossible first-step *event* still validates. Lines 1386–1420, 2695–2711. |
| H5 | **PARTIAL** | Below-bound mutations were rejected separately at **both** radii for H6 and H8 single-face forces and the H6 staple, with powers recomputed. Both slabs rejected `k_ads=.05` and `1e-4`. Cross-radius spectral consistency and a stronger warp constraint remain open. Lines 2192–2195, 2528–2567, 2609–2613, 2637–2642. |
| M1 | **CLOSED** | Substitution gave `abs(flux)/e=2.0`. Both third-convention keys carry `flux2e`, stdout prints `2pi/g=e[flux2e]`, the mass–radius ratio to the SO(3)-dual case is `4.0`, and restoring an old key failed validation. Lines 28–31, 580–582, 1655–1657, 2442–2456, 2965. |
| M2 | **PARTIAL** | Adding `2e-9` to H8 `q_R_over_g4` and its copy changed only H8. H6 retained `TENSION_SCOPED`. The reverse perturbation made H8 unresolved together with every other row. Lines 2568–2569, 2648–2651, 2781–2792. |
| M3 | **CLOSED** | Multiplying H8 `m_D0_tunneling` and its three dependent P43B values by ten validated `3/3`. Stdout correctly printed `2.53x ceil, G2=FAIL, KILLED_SCOPED`. Lines 2631–2634, 2950–2954, 2971–2974. |
| M4 | **PARTIAL** | The reflected mass agreed at both signs, including exterior values `-2.0` and `-2.0`. The two warped preparations are labeled calibrated. The flat sweep also adjusts a potential parameter, despite the fixed-parameter claim. Lines 45–55, 722–727, 947–973, 1022–1029, 1930–1936. |
| L1 | **CLOSED** | The saved unconditional/conditional counts were `0/1`. A consistent plateau producing `VIABLE_SCOPED` for 1A changed them to `1/1`, with separate mechanism lists. Lines 2819–2833, 2986–2989. |
| L2 | **PARTIAL** | At `b=1, B0=0, Dy=1`, the BI helper returned `0.4142135623730951`, agreeing with \(\sqrt2-1\) to floating-point precision. Reversed radial backgrounds and finite-amplitude centroid clipping remain exceptions. Lines 266–318, 1377–1384. |

### Remaining findings and minimal reproductions

**High**

1. **The charge gate gives wrong answers in both directions.** Use charges `(300,150,90,89.7,60)`, all multiples of `0.3`, with \(q_0=0.005Q_{\min}\). Set `E78=500`, construct the next two energies with slopes `.815` and `.85005`, and recompute the recorded ratios and secants. Binary subtraction gives `fine_rel_dQ=0.004999999999999952`. `score()` returns `3/3`, `G3=FAIL`, inside the explicitly claimed lattice exclusion. Conversely, sampling the smooth fixture \(Q=200-100\omega,\ E=150-50\omega^2\) gives `3/3`, `G3=PASS`, `VIABLE_SCOPED`, although \(dE/dQ=\omega\) everywhere. The gate treats failure of its drift test as affirmative quantization evidence. Lines 2343–2379, 2406–2416. [Q-ball variational identity, Eq. 5](https://arxiv.org/pdf/1612.00700#page=3)
2. **One preparation can erase all eleven results.** Set only `rcos_sub_cross_delta_Bz=0`. `score()` gives `(False,1,3)` and eleven unresolved rows. Independently, add `2e-9` to H6 `q_R_over_g4`, synchronize its P43B copy and recompute `staple_zero_mode_cancel_abs`. The resulting `2.0000308076362217e-09` again erases all eleven rows. The staple acceptance threshold preempts the H6 mirror gate before it can report its own `FAIL`. Lines 2400, 2568–2569, 2649, 2781–2792, 3040–3044.
3. **A competing constitutive law determines the BI wall verdict.** Set only `rcos_sub_v_par_0p80=1`. `score()` returns `3/3` and kills H8 through `G4=FAIL` with every BI measurement intact. In the reverse direction, set the two BI speeds at `B0=1` to `1` and recompute their error and birefringence. The unchanged linear Maxwell control becomes `VIABLE_SCOPED`. Lines 2417–2433, 2673–2684, 2812–2815.
4. **Impossible force curves receive full validation.** Set H8 `arch2_H8_single_face_R50_over_FC=1.0015` and recompute its two-point power. `score()` returns `3/3`. After subtracting the saved zero and first modes, the remainder grows from `2.459572965962664e-06` at 30 to `0.0014931228563996868` at 50. Every remaining single-face term is a nonnegative square times a decreasing Yukawa factor. H6 admits the same contradiction at `R50=1.00030`. In the unconfined control, set `F_R20=F_R10`, `eff_power=0`, `abs_err_vs_3=3`. It becomes `VIABLE_SCOPED` even though its positive spectral formula requires \(F(20)\le F(10)/4\). Lines 1803–1814, 1970–1975, 2556–2561, 2637–2642, 2720–2729.

**Medium**

1. **The producer crashes on the plateau accepted by its validator.** Stub only `_solve_qball_1d` to return the requested frequencies, equal finite energies and the H1 plateau charges. Calling `_run_p43b` raises `ZeroDivisionError` at line 1864 for the fine plateau and line 1859 for the mid plateau. The validator’s zero-denominator convention at lines 2343–2368 is unreachable through that production path.
2. **Absolute Q-ball energies can violate the implemented Hamiltonian.** Subtract `100` from all three stored energies. `score()` still returns `3/3`. At `.85`, the resulting energy is `27.260525668533077`. The implemented \(U(s)/s=1-s+s^2/3\ge1/4\) requires \(E\ge Q(\omega^2+1/4)/(2\omega)=74.13051722140194\). Lines 1270–1276, 2327–2331, 2343–2368.
3. **The Hadamard event record accepts impossible growth.** Set `blew_up=True`, `steps_taken=1`, `t_reached=.01`, and growth to `nextafter(10000,+inf)`. It validates `3/3`. For this plaquette law the sine is 1-Lipschitz, the derivative stencil norm is at most `30`, and one RK4 step bounds the amplitude ratio by `1.3498375`. The continuum instability verdict is sound. The event telemetry check misses this contradiction. Lines 1288–1289, 1347–1349, 1367–1375, 2700–2706.
4. **The warp validator accepts an incompatible measured thickness.** Set only H8 `k_ads=1/(i_tot-30)`. It validates `3/3` with \(I_{\rm tot}-1/k=30\) and \(H=8\). The continuum definitions give \(I_{\rm tot}-1/k=2\int e^{2A}(1+A'/k)\,dw\le H\), because \(e^{2A}\le1\) and \(2\int(1+A'/k)\,dw=H\) by the gradient first moment. The saved H8 difference is `7.999605178052661`. Lines 839–842, 910–917, 2192–2195.
5. **The flat sweep changes the material potential.** The live call trace showed separate `eps` calibrations for `H=4,6,8`, seeded at `.0035`, `.000402`, and `.00004`. The calibration updates `eps` to hit each thickness, and `_V_cw(0,eps)=eps`. The reported mass suppression is a comparison along that calibrated family. Fixed flat gravity and Dirac parameters do not fix the scalar potential. Lines 45–55, 722–727, 954–973, 1927–1937.

**Low**

1. **The nonlinear energy centroid has a narrower domain than advertised.** Call `_maxwell_perturbation_energy_density("radial_cosine",1,0,0,0,-.8)`. The exact density is `0.5`. Line 311 computes `0/0` and raises a `RuntimeWarning` under the production warning policy. Separately, for the plaquette law at `B0=.8`, `dBz=2*pi`, all other perturbations zero, the helper returns `-4.507281250355665` and the centroid clips its weight to zero. The saved small-signal BI comparison survives both tests. Lines 275–278, 307–318, 1377–1384.

### Physics disposition

The two calibrated warped slabs support a **structural mass–width crossing**. H6 gives `3.318296593316961e-06`, or `12.813909829576806` times the declared ceiling. H8 gives `6.547961443698613e-08`, or `0.25285559969559074` times the ceiling. The saved H8 status is **`VIABLE_MODULAR_CONDITIONAL`**. The saved force measurements support near-Coulomb single-face behavior over the tested distances and suppression of the neutral staple response. The 5D tension is a leading strong-coupling estimate with an explicit cube correction. [Saved measurements](/var/projects/toy_physics/research/substructure_gates/results/probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json:192)

Mechanical generation of unit electric charge, discrete occupation, a brane scattering form factor, a shared matter–BI capacity law, the physical electron mass and Newtonian free fall remain open. The audit used the untracked artifacts identified by the hashes above at HEAD `76b88908a30b080e9dfc0d2df87a222166e406cc`. All reproductions ran in memory. No files or commits were created, and the production job was not replayed.