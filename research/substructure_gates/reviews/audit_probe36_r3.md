Verdict: FAIL — 0 Critical / 4 High / 5 Medium / 3 Low

The guarded run and its outputs check out. The 2B thickness, breathing eigenvalue, and matched susceptibility now use the same flat wall. Three issues still prevent five-gate closure: the matched pressure leaves a finite bending-energy term undetermined, the documented four-form potential gives residual tension \(-1/2\) at every saved witness, and 2A borrows its bending result from 2B. Both Python modes also certify physically impossible records.

## Pinned Digests & Guarded Run Verification

| Artifact | SHA-256 verified on disk |
|---|---|
| [Script](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py) | `2d963ac26fec6075efe2ca0900088227e65a50df29bcf0a29e539531720c54d6` |
| [Saved JSON](/var/projects/toy_physics/research/substructure_gates/results/probe36_3d_stage3_gap2a_slab_lock_and_moduli_results.json) | `e425badf5897eb41255581520f9dac799f43f19938c7270143f00c4c27ec0ff3` |
| [Saved stdout](/var/projects/toy_physics/research/substructure_gates/results/probe36_3d_stage3_gap2a_slab_lock_and_moduli_stdout.txt) | `c4c29be33781e6f1f0ca3e7ff5d3b8f157b57210b1e0b3630bf71f514f061f9c` |

Unit `s11c-guard-dfff8a2c7568` recorded `exitCode=0`, `stderrBytes=0`, `limitsVerified=true`, and **11.896328873932362 s**. `cmp` confirmed **3,350/3,350 identical stdout bytes**. All eight prior hardware files matched their Git blobs at `f14dfae5e`. The audit was read-only and created no commit. The read-only guard log directory and unavailable systemd user bus precluded fresh independent BVP and eigensolver runs. The solver values below are saved measurements. [Guarded outcome](/var/projects/toy_physics/_scratch/s11c/probe36_v3_run5/outcome.json) · [Verified limits](/var/projects/toy_physics/_scratch/s11c/probe36_v3_run5/limit-validation.json)

## R2 Finding-by-Finding Closure Table

| R2 item | Closure | Round 3 evidence |
|---|---|---|
| High 1 · 2A field content | Closed for the determinant | Both branches retain the 3C photon and one Geo-3 flavor. The conjugate product is even in \(m_{\rm in}\), permitting six or four pairs. The odd control has zero sampled minima and \(E(200)=1.5975611539611036\times10^{-12}\). |
| High 2 · massive poles | Closed | SymPy #5 gives \(c_{\rm coal}=1/(4V''_\infty)\). At \(c=0.02\), the discriminant is `0.6789288643930417` and the poles are `2.097788133961952`, `6.752724260993369` in \(\Lambda_g\). The heavy pole has opposite residue. The diagnostic discriminants at \(c_{\rm crit,lin}\) and \(0.20\) are `-0.2027430386945992` and `-2.210959994850919`. |
| High 3 · full bending energy | Partial | \(P'(\pm1)=0\) gives \(u_\infty=0\). The saved matched response is `+0.010041960820582048`. Both bare linear-tilt terms are present, `-0.032263521728756024` and `+0.10792106098924245`. A pressure-volume moment remains open. |
| High 4 · common preparation | Partial | The fine 2B wall uses \(c=0.02\), \(\epsilon=0.0016736493858723882\), \(H_c=5.999947940238426\), \(\omega_1^2=0.013353987810473847\), \(K_H=4.657624004462539\), and \(q_*=1.424190743670533\). All three 2A witnesses use \(2\sigma_{\rm 1wall}+E_{\rm Cas}(H_*)\). G4 and G5 have the defects below. |
| High 5 · validator | Open | All four named physics mutations are rejected. Fresh mutations violating the HD energy and kinetic-norm identities pass. |
| Medium 1 · global minimum | Partial | Each 100-point scan on \([0.2,200]\) finds one sampled well. Local quadrature estimates support positive curvature. Continuum uniqueness remains unproved. |
| Medium 2 · screening | Partial | All 17 declared rows reproduce. N8 is labeled as an \(N=9\) proxy. Six additional ideal-photon combinations in the modulus bracket have no screening row. |
| Medium 3 · curl | Closed | \(R_{\rm curl}/H_0=0.09146755304882688\) is flagged outside thin-wall validity. The stipulated Hubble-flatness condition gives \(H_0|M|/(3D)<1.1559574907868299\times10^{-61}\). |
| Medium 4 · malformed records | Partial | Both named malformed inputs are rejected without exception. A missing nested solver result still receives execution credit. |
| Low 1 · boundary and Newton residual | Closed | The centered ghost enforces discrete \(\phi'(L)=0\) alongside fixed \(\phi(L)=1\). The fine post-update residual is `1.778041989316654e-11`. The equal-spacing \(L=20,24\) breathing comparison differs by `1.4267461066000774e-10` relatively. |
| Low 2 · zero-mode proof and counts | Closed | Differentiating the field equation gives \(L\phi'=0\). Both stdout SymPy counts come from the result dictionaries. |
| Low 3 · sea rows and matrix prose | Closed for the R2 omissions | All six rows exist, including N12 Dirichlet. Their saved first differences are positive and second differences negative. The matrix includes the full 2B stiffness endpoint and the measured metallic count. |
| Low 4 · labels | Closed | `sampled_min_log_margin` covers the four benchmark integrals. `runtime_warnings_count` covers the runtime collector, which starts after imports. |

## Independent Physics, Math & Numerical Cross-Checks

- **Casimir.** The Geo-3 product reduces to \(-M_b^2/k^2\). The conjugate product has leading coefficient \((M_b^2-m_{\rm in}^2)/(4k^2)\). Integrating the leading terms gives the stated UV threshold \(N_{5D}(M_b^2-m_{\rm in}^2)>4N_{\rm Geo3}M_b^2\). The odd massless flavor changes the large-\(H\) coefficient to \(+3\zeta(5)/(128\pi^2)\). The saved even-branch wells are at `9.03725351430196` and `18.33438102634866`. In 2B, \(\epsilon\) is fitted to six layers. [Determinants](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:517) · [Thickness fit](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1299)
- **Wall.** Independent integration of the bare first integral gives the vacuum-shift term `+0.1079210610033691`. Second-order extrapolation of the saved breathing eigenvalues gives `0.0133562204` from the 301/401 grids and `0.0133562199` from 401/501. The fine-grid matched result equals `0.01010128488351594 − 0.000059324062933892096`. [Bare shift](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:668) · [Saved grids](/var/projects/toy_physics/research/substructure_gates/results/probe36_3d_stage3_gap2a_slab_lock_and_moduli_results.json:410)
- **Hardware and screening.** The two NJL masses agree with Probe 26 within \(3.1\times10^{-16}\). All eight ordered and minimum MF energies agree with Probe 29 within \(4.0\times10^{-15}\). Independent evaluation of the sphere formulas reproduced **170/170 fields**, with maximum relative difference \(1.07\times10^{-14}\) for nonzero fields. The canonical zero-gap result is `4.892147020970036e-33`. Massive orbital zeros are floating-point underflow. [Probe 29 scan](/var/projects/toy_physics/research/substructure_gates/results/probe29_3d_stage3_alpha_em_layer_vs_thick_results.json:143) · [Probe 30 screening](/var/projects/toy_physics/research/substructure_gates/results/probe30_3d_stage3_bimetallic_bending_and_charge_wep_results.json:332)

## Adversarial Validator & Hygiene Stress-Test Results

`python3` and `python3 -IB` gave identical results. Both validated the original as `(True, True)` and regenerated all 3,350 stdout bytes. All six named R2 attacks returned `(False, False)`: compensated `d_frozen=-1`, N12 minimum energy `-9.9e-5`, Volovik residual `-1e99`, minima `[2,2,2]`, 600 nested singleton lists after JSON round-trip, and the top-level candidate replaced by `"missing"` with adjusted flags. The Volovik and minima tests also regenerated the matrix.

Each mode rejected **1,047/1,047** leaf deletions, **884/884** substitutions apiece for `NaN`, infinity, `True`, `10**400`, and a string, and **90/90** matrix-cell edits. **36/826** nonzero sign flips passed, including signed residuals checked by magnitude. The decisive false positives are below. Offline tests emitted zero warnings. The script contains zero AST `assert` statements and zero direct RNG calls.

## New Findings

### Critical

None.

### High

1. **The matched forcing leaves the full bending energy undetermined.** For a cylinder with \(J=1+wK\), pressure energies \(K\int J\,\Delta P\,dw\) and \(K\int\Delta P\,dw\) give the same first-order source and \(u_\infty=0\). Here \(\Delta P\) subtracts the two bulk values at the wall center. Their rigidities differ by \(2\int w\Delta P\,dw=-\int w^2P'(\phi)\phi'\,dw\). On the bare matched control this is \(-I_2\simeq-4.92113\), even with zero distortion. The reported `+0.01004` therefore requires a choice of how pressure couples to curved volume. [Matched energy extraction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:909)
2. **The documented four-form potential fails its witness.** For the stated \(V=(q-1)^2/2-1/2\), \(V-qV'=-q^2/2\). Every saved \(q_*^2=1+2\sigma\) leaves net tension **\(-1/2\)**. The documented potential gives \(q_*=1.0140607843501424\) on the fine 2B wall. The saved `1.424190743670533` works if the additive \(-1/2\) is removed. That constant enters the observable tension. [Witness definition and implementation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1001)
3. **2A receives G4 from a different wall.** Its gate directly tests `ok_2b_deff`, evaluated on the \(H_c\simeq6\) soliton. Neither Casimir equilibrium at \(H=9.0373\) or \(18.3344\) has a bent host-plus-Casimir calculation. Using the actual flat tension in G5 fixes one input and leaves G4 open. [2A gate construction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:2360)
4. **Impossible physical evidence still earns `(True, True)`.** Changing only `scan_n401[0].t2_hd` to `0.10` passes at \(c=0\), where \(T_2\equiv0\). Changing only the fine wall’s `n_kin_qep_positive` to `0.5` also passes, although unit normalization and the nonnegative gradient term require at least \(1-2c\omega_1^2=0.999465840487581\). [HD validation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1361)

### Medium

1. **The scan establishes one sampled well.** Only the first sampled well is refined. Quadrature errors are discarded across the scan and at the finer difference step. The saved noise ratios, `0.00042736` and `0.00017857`, apply to the coarser curvature estimate. [Scan and error propagation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1162)
2. **“100% bracket coverage” overstates the denominator.** P36B supplies 20 mechanism–tension combinations and P36C screens 14. I evaluated the six omitted ideal-photon combinations with the same proxies. Their zero-gap \(\eta\) spans \(2.99\times10^{-34}\) to \(2.42\times10^{-32}\), preserving the conditional screening conclusion. [Bracket](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1926) · [Screening selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:2264)
3. **Missing nested evidence earns execution credit.** Replacing `phi6_hd_n501_L20` by `"missing"` and setting the failure flags consistently returns `(True, False)` in both modes. The structural check tests presence of that key without checking its value. [Execution check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:2579)
4. **The 2C sea reverses the proper-time Dirac determinant.** At the same squared mass, `_mode_e` is exactly **−2 times** the per-Dirac proper-time term used by Probe 26 and P36A. Restoring that convention reverses all six slope and curvature signs. The absence of sampled interior extrema survives. [P36A convention](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:404) · [2C mode energy](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1074)
5. **A failed final validation can print `run_valid=True`.** With recorded module payloads, one rejected energy mutation, and in-memory output sinks, both modes returned exit code `1` and wrote JSON `run_valid=false`, while saved and terminal stdout both said `run_valid=True`. The report is formatted before the failure flag changes. [Finalization](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:2687)

### Low

1. The exact discrete QEP residue uses \(-\eta^TD_2\eta\). The reported norm integrates squared centered derivatives, a different finite-grid quadratic form. Positivity survives. [Norm calculation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:973)
2. Two docstrings still say **10** metallic curvature flips. The pinned v3 data and matrix give **9**, with excess minima `[3, 6, 11, 14]`. [Control description](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:1045)
3. SymPy #8 derives the Geo-3 reflection product, but its UV-threshold subtest compares two rearrangements of an inserted coefficient, and its tail subtest adds two literal rationals. The coefficients check independently. The `8/8` count overstates the independence of these subtests. [Symbolic check #8](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_gap2a_slab_lock_and_moduli.py:378)