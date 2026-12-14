**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 1 | High: 2 | Medium: 3 | Low: 2**

## Artifact & Guard Integrity

All three artifact SHA-256 digests match the supplied pins. Removing only `runtime_s` and `payload_sha256` and independently serializing the remaining JSON gives `08e6a8249b09de9c336bceb97ed4e943246415e096f554a3fdc4ffee21dfa75b`. Running the formatter alone reproduced all **2,324 bytes** of both archived and guarded stdout, including the final newline. Recomputing the verdict matrix from saved P47A/B data also reproduced it exactly. [Canonicalization, line 94][canon] · [Payload construction, lines 771–790][payload] · [Guarded stdout, lines 22–31][stdout]

Run 2 records guard and child exits `0/0`, `limitsVerified=true`, zero stderr bytes, a 4 GiB cap, CPU 7, and no wall or inactivity deadline. All three resource samples show zero swap and zero OOM events. The three artifacts are untracked at checkout `6e5e032c6306f2340f1b2d6c348a65cc5a333d61`, so their hashes identify the audited revision. The audit was read-only, with no commit or production replay. [Invocation, lines 2–23][inv] · [Effective limits, lines 2–24][limits] · [Outcome, lines 2–11][outcome] · [Resource samples, lines 1–3][samples]

## R1 Closure Check

| R1 finding | R2 disposition |
|---|---|
| C1 | **Closed for the conditional kinetic theorem.** Pulling back the stipulated species-frame one-loop terms gives EM weights \(w_i/c_i,w_ic_i\) and tensor weights \(w_i/c_i^3,w_i/c_i\). Both ratios give \(c_f^2\) at \(c_s=c_f\). The survivor note explicitly leaves the UV lock open. Its G4 verdict remains unsupported. [P1, lines 101–125][p1] · [Survivor, lines 595–607][surv] |
| C2 | **Closed.** With matched loop weights, equal charges and minimal scalar coupling, EM is \(2:1\) and gravity is \(1:2\). The ratios give \(c_\gamma^2=c_fc_s(2c_f+c_s)/(2c_s+c_f)\) and \(c_{\rm GW}^2=c_f^2c_s^2(c_s+2c_f)/(c_s^3+2c_f^3)\). For \(\delta=c_s^2/c_f^2-1\), their difference is \(-\delta c_f^2/3+O(\delta^2)c_f^2\). [Ratio checks, lines 113–137][ratios] · [EM weights, line 307][em] · [Gravity weights, lines 108–110][grav] |
| H1 | **Closed for the two named preparations.** The QED row evolves \(d=c_f-c_\gamma>0\). The separate \(c_f=1.05,\ c_s=1.00\) row gives \(c_f>c_\gamma>c_{\rm GW}\), a signed GW difference of `-0.017151843643122375`, and a Cherenkov threshold of `0.0029507341898995475` GeV. Both exclusions hold for that benchmark, conditional on 10 TeV electron survival for the latter. [QED, lines 427–446][rg] · [Two-species measurements, lines 128–134][split] |
| H2 | **Local beat and normalization closed.** The two central momenta solve the same group-velocity equation. The detector sums five sites at the rounded joint centroid and divides the fitted frequency by nominal \(dm=0.01\). Maximum **endpoint** walkoff is `0.1296552064899288` sites. Local fringe visibility remains unverified. [Preparation, lines 273–302][prep] · [Detector, lines 330–336][det] · [Estimator, lines 347–374][est] · [Saved extrema, lines 75–78][peaks] |
| H3 | **Partial.** The endpoint predicates reject R1’s all-rest substitution. Intermediate coverage and independent, physically meaningful gates across all six rows remain open. [Clock gates, lines 558–570][clockgate] · [`run_valid`, lines 747–769][valid] |
| M1–M2 | **Closed.** P3 checks the exact finite-spacing budget wherever \(\sin(\omega a)\ne0\). P5 and P6 explicitly identify the supplied ruler contraction, clock slowing, and common lapse as kinematic assumptions. [P3, lines 191–199][budget] · [P5/P6, lines 236–251][p5] |
| M3–M4 | **M3 partial, M4 closed.** The ordered Pauli product is unitary and its half-trace has the required negative sine product. Its observational use remains defective. P4’s signed threshold gives \(m_e(1+d)^3/\sqrt{d(2+d)}\) in photon units, and the GW interval has the published sign and endpoints. [3D step, lines 201–216][weyl] · [P4, lines 219–233][p4] · [Threshold, lines 445–455][threshold] · [Published GW170817 interval](https://arxiv.org/abs/1710.05834) |
| L1–L2 | **L1 open, L2 closed.** The header still overstates the required coupling. The peak clock error is now selected dynamically and occurs at target `0.8`, with relative error `0.005656154820000519`. [Header, lines 41–44][header] · [Peak selection, lines 535–541][peakcode] · [Saved extrema, lines 75–78][peaks] |

## Critical

1. **The sole survivor passes “no extra UV speed tuning” by assuming the equality whose origin is open.** Row 1 converts P1’s proof flag to a literal zero for G2, uses P1 again in G3, and sets G4 directly to P1. The code explicitly acknowledges that cross-species locking remains open. Recording G4 as unresolved would remove `VIABLE_MODULAR_CONDITIONAL`, the specific verdict `run_valid` requires. The conditional equality of the three speeds survives this objection. [Row 1, lines 595–607][surv] · [Verdict rules, lines 578–584][verdict] · [Required survivor, lines 747–750][valid]

## High

1. **Several control gates use the wrong observable.** Rows 2 and 3 grant null Michelson–Morley results using a common-speed ruler theorem in split-speed models. Row 4 uses its clock beat for GW/Cherenkov and reuses the clock discrepancy for tuning. Row 5 uses one Weyl branch’s directional **phase** speed at \(ka=0.5\) for GW/Cherenkov and reuses its negative-diagonal split for isotropy and tuning. Five rows also share the same 1D clock result. The Weyl calculation establishes finite-momentum anisotropy. It supplies neither a GW–photon arrival difference nor a charged-particle emission threshold. [Rows 2–3, lines 611–634][rows23] · [Galilean row, lines 641–650][galrow] · [Weyl row, lines 654–664][weylrow] · [Row 6, lines 667–674][row6]
2. **The anisotropic two-cone calculation substitutes axis speeds into an isotropic formula.** For its scalar triad \((s,s^{-1},1)\), \(s=1.05\), the Jacobian is one. Pulling back the Maxwell terms with the probe’s own \(2:1\) weights gives, for propagation along \(x\), \(c_{x,E_y}^2=3/(2+s^{-2})\) and \(c_{x,E_z}^2=(2+s^2)/3\). The code assigns both polarizations the single value \(s(2+s)/(1+2s)\). It likewise inserts \(s\) into the isotropic tensor formula. The reported MM split `0.03200624512099919` and signed GW split `0.015301950530071667` therefore lack the claimed tensor derivation. [Two-cone calculation, lines 501–507][triads] · [Saved claims, lines 140–142][anisodata]

## Medium

1. **The validator can lose both intermediate moving clocks.** In memory, I replaced the `0.3` and `0.6` measurements with the saved rest measurement, preserved their target labels, and recomputed all clock extrema. `run_valid` stayed true and every row verdict stayed unchanged. Deleting both interior rows also passed. The pinned run itself contains all four velocities. [Production targets, lines 528–541][targets] · [Acceptance predicates, lines 751–769][valid]
2. **Reported visibility measures global endpoint density overlap.** The code computes \(\sum_x\sqrt{\rho_1\rho_2}\) over the ring. Identical densities with orthogonal spinors give this statistic exactly one and give zero detector signal. The saved minimum `0.9999975767904015` verifies the stated spatial-overlap bound. A local visibility claim needs the five-site coherent signal normalized to the local intensities over the fit. [Local signal, lines 330–336][det] · [Endpoint statistic, lines 347–357][est]
3. **The QED running law is linearized in \(d\).** P2 discards \(O(d^2)\); the ODE integrates that truncation from `d_UV=0.05`. Its `6.838098891392813e-16` agreement verifies the integration of the linearized law. The finite-\(d\) one-loop beta functions contain additional velocity dependence. The sign and large Cherenkov violation survive for the stated benchmark. [Expansion, lines 158–164][linear] · [ODE, lines 432–446][rg] · [Saved RG, lines 118–125][rgdata] · [Anber and Donoghue, Eq. 33](https://arxiv.org/pdf/1102.0789#page=5)

## Low

1. The header says `alpha_eff > 1.14`. The saved constant-coupling extrapolation gives `1.1330736406198845`. [Header, line 44][header] · [Saved value, line 125][alpha]
2. The survivor note prints `vis>1.0000`. Its unrounded minimum is `0.9999975767904015`. Rounding before adding a strict inequality makes the displayed claim false. [Formatting, line 605][visfmt] · [Saved note, line 154][note]

## Physics Disposition

Retain the local comoving phase-beat result, the conditional induced-cone theorem, and the exclusions of the two specified speed-split preparations. The exact equations also show why the two-species exclusion must stay scoped. At \(c_s=2c_f\), they give \(c_\gamma^2=c_{\rm GW}^2=8c_f^2/5\). The GW difference vanishes and fermion Cherenkov emission is closed, while matter still has distinct limiting speeds. **The open M3 result is a material law that enforces the common parent cone.** The pinned `RUN_VALID=True` does not establish that law. [Exact ratios, lines 113–137][ratios] · [Saved survivor and its qualification, lines 148–154][note] · [M3 research question, line 3154][directive]

[canon]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:94
[payload]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:771
[stdout]: /var/projects/toy_physics/_scratch/s11c/probe47_v2_run2/stdout:22
[inv]: /var/projects/toy_physics/_scratch/s11c/probe47_v2_run2/invocation.json:2
[limits]: /var/projects/toy_physics/_scratch/s11c/probe47_v2_run2/limit-validation.json:2
[outcome]: /var/projects/toy_physics/_scratch/s11c/probe47_v2_run2/outcome.json:2
[samples]: /var/projects/toy_physics/_scratch/s11c/probe47_v2_run2/resource-samples.jsonl:1
[p1]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:101
[surv]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:595
[ratios]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:113
[em]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m1_all_orders_grain_multiplet_em.py:307
[grav]: /var/projects/toy_physics/research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl:108
[rg]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:427
[split]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:128
[prep]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:273
[det]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:330
[est]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:347
[peaks]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:75
[clockgate]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:558
[valid]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:747
[budget]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:191
[p5]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:236
[weyl]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:201
[p4]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:219
[threshold]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:445
[header]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:44
[peakcode]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:535
[verdict]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:578
[rows23]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:611
[galrow]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:641
[weylrow]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:654
[row6]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:667
[triads]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:501
[anisodata]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:140
[targets]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:528
[linear]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:158
[rgdata]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:118
[alpha]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:125
[visfmt]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:605
[note]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:154
[directive]: /var/projects/toy_physics/research/substructure_gates/SYMPTOM_BRAINSTORM_LOG.md:3154