**Verdict: NOT CLEAR**  
**Severity Summary: Critical: 2 | High: 3 | Medium: 4 | Low: 2**

## Artifact & Guard Integrity

All three artifact SHA-256 digests match the supplied pins. Independently serializing the saved JSON after removing only `runtime_s` and `payload_sha256` gives `cccaf670b4f17df25f939ae0847a343d21b42ca09a75d9a33fd8c4ec43b8a638`. Running only the formatter on the saved JSON reproduced all **2,324 bytes** of both archived and guarded stdout, including the final newline. [Canonicalization, line 91][canon] · [Payload construction, lines 698–717][payload] · [Guarded stdout, lines 32–33][stdout]

Run 6 identifies the pinned script, a 4 GiB cap, CPU 7, zero swap allowance, and no wall or inactivity deadline. The guard and child both exited `0`, `limitsVerified=true`, stderr was empty, and both resource samples report zero swap and zero OOM events. The three artifacts are untracked at checkout `6e5e032c6306`, so the supplied hashes identify the audited revision. The audit was read-only and did not replay the production job. [Invocation, lines 2–23][inv] · [Verified limits, lines 2–11][limits] · [Outcome, lines 2–11][outcome] · [Resource samples, lines 1–2][samples]

## Critical

1. **P1 assumes the universal cone that the surviving mechanism is supposed to produce.** The Weyl triad determines the fermion dispersion. The photon and graviton dispersions enter through comments positing Maxwell and Einstein–Hilbert actions on that same metric. The executable test rescales one matrix and divides `cf_dir_sq` by itself. An independent electric stiffness, magnetic stiffness, or tensor-wave kinetic coefficient could change an observable speed without changing this test. P47C then converts the proof flag to a literal zero splitting. No disordered network in this probe independently produces the three kinetic operators. [P1, lines 102–113][p1] · [Survivor, lines 546–557][survivor]

2. **P1’s \(-7/15\) coefficient uses the wrong scalar count.** For equal charges and matched masses, Probe 45 uses \(4/3\) for one Dirac field and \(2/3\) for **both** complex scalars together. The EM ratio is **2:1**. A04 starts with a classical Born–Infeld action. A02 does support the **1:2** gravity ratio at minimal coupling, counting four real scalars at \(1/6\) each against one Dirac field at \(1/3\). Thus even P1’s assumed arithmetic average gives \(c_\gamma^2-c_{\rm GW}^2=-\delta c_f^2/3\). An actual speed requires the ratio of spatial to temporal kinetic coefficients. The scalar curvature weight per real field is \(1/6-\xi\). It vanishes at the 4D conformal value \(1/6\) and equals \(-1/48\) at the 5D conformal value \(3/16\). [P1, lines 115–123][weights] · [Probe 45, lines 288–307][p45] · [A02, lines 108–110][a02] · [A04, lines 296–301][a04] · [Curvature coupling, lines 74–78][curv] · [Dimension-dependent conformal coupling](https://arxiv.org/pdf/hep-ph/0301075#page=5)

## High

1. **The QED RG calculation cannot adjudicate `Kill_TwoSpecies_UncoupledSpeeds_QEDRG`.** Its running variable is \(c_f-c_\gamma\). P47B also treats it as \(c_s-c_f\), without a scalar self-energy, scalar contribution to photon polarization, or coupled velocity equations. There is even a sign conflict in the displayed preparation. For \(c_s>c_f\), P1’s positive EM weights give \(c_\gamma>c_f\), which closes the fermion vacuum-Cherenkov channel invoked against that preparation. The saved suppression `0.8117921678659887` applies to the linearized one-Dirac QED model. The inferred multiplet GW splitting `0.018941817250206407` and the two-species exclusion are unsupported. [RG and observable mapping, lines 382–413][rg] · [Row 2, lines 561–572][row2] · [Saved RG results, lines 105–118][jrg]

2. **The clock signal is a genuine global coherence beat. A local comoving tick remains unverified.** Both branches evolve unitarily. The readout sums their overlap over the entire ring and fits its phase against laboratory steps. In momentum space it sums terms proportional to \(u_1^\dagger(k)u_2(k)e^{-it[E_2(k)-E_1(k)]}\), weighted by the packet. At target \(v=0.6\), the two central group velocities are approximately `0.63273` and `0.56854`, giving about **19.26 sites** of central-ray separation over 300 steps. The saved rest beat is `0.009903519728555646` against the central-mode `0.010000000000000599`. Normalizing by that biased rest beat affects every moving ratio. The fit records neither overlap visibility nor a co-moving detector signal. The Galilean control is sound for its stated Hamiltonian because the two kinetic phases cancel exactly. [Preparation, lines 280–289][prep] · [Overlap and estimator, lines 303–336][clock] · [Galilean evolution, lines 350–372][gal] · [Saved beats, lines 23–64][beats]

3. **P47C reuses evidence, and `run_valid` can pass without a moving-clock test.** Row 1 uses P1 for G2–G4. Rows 1, 2, 4 and 5 share the same 1D G1. Row 3 tests one MM number against both a GW bound and a cavity bound, then reuses its clock failure for tuning. Row 4 uses one UV anisotropy for three gates, with G3 and G4 identical. Row 5 also reuses MM anisotropy for tuning. In an in-memory counterexample, I substituted the saved rest measurement for each moving hop-tick measurement while preserving all four target labels. **Every row verdict stayed the same and `run_valid` remained true.** The saved run contains moving packets, but its validator cannot establish that coverage. [Clock gates, lines 517–525][gates] · [Rows 1–5, lines 546–607][survivor] · [`run_valid`, lines 681–695][valid]

## Medium

1. **P3’s unit budget holds in the continuum.** Unitarity, \(\cos(\omega a)=\cos(ma)\cos(ka)\), and the \(-m^2k^2a^2/3\) correction to \(\omega^2\) check out. At finite spacing, direct differentiation gives
   \[
   (\partial_m\omega)^2+v_g^2
   =1-\frac{\sin^2(ma)\sin^2(ka)}{\sin^2(\omega a)}.
   \]
   For \(ma=ka=\pi/4\) the sum is \(2/3\). The executable budget check differentiates the continuum square root. [P3, lines 179–203][p3]

2. **P5 and P6 are conditional kinematic identities.** P5 correctly gives \(T_{\rm rest}=2\gamma L_0/c\), moving-clock round-trip time \(2L_0/c\), and the Galilean directional split \(v^2/(2c^2)+O(v^4/c^4)\). It supplies both ruler contraction and clock slowing. P6 supplies the same lapse \(f\) to propagation and ticking, so \(d\tau=f\,dt\) cancels the local \(1/f\) light-travel factor. Neither calculation derives the material response of a ruler or an independent clock. P6 also contains no signal exchange between locations with different lapse. [P5, lines 217–239][p5] · [P6, lines 242–250][p6]

3. **The 3D result is a phase-speed comparison for a specified dispersion.** The reported split `0.014060160115150988` at \(ka=0.5\) follows from the cosine product. The code supplies no 3D unitary step or packet evolution. For example, composing three orthogonal Pauli shifts generally adds a signed \(\sin k_x\sin k_y\sin k_z\) term to the half-trace. Even for the stipulated product, the relative diagonal split vanishes as \((ka)^2/18\) in the infrared. A single branch’s directional phase split at a UV momentum cannot supply a GW–photon arrival-speed difference. [3D calculation, lines 432–445][aniso] · [Row 4, lines 588–598][row4] · [Weyl-walk dispersion](https://arxiv.org/abs/1705.08552)

4. **P4’s exact threshold survives finite-\(k\) scrutiny. Its numerical application loses the sign and uses an approximation.** Energy–momentum conservation gives \(\cos\theta=c_\gamma/v_f+(c_f^2-c_\gamma^2)k/(2c_f^2p)\). For \(c_f>c_\gamma\), finite \(k>0\) cannot lower the threshold. Its soft infimum is exactly \(m c_f^2/\sqrt{1-c_\gamma^2/c_f^2}\). P47B instead evaluates \(m/\sqrt{2|\delta|}\) at a roughly four-percent mismatch. Its quoted 10 TeV bound `1.3055996345055126e-15` is a leading, **one-sided** bound conditional on electron survival. GW170817 separately constrains a propagation-speed difference, with published signed interval \([-3\times10^{-15},+7\times10^{-16}]\). [P4, lines 206–215][p4] · [Numerical thresholds, lines 404–413][phen] · [Published GW170817 interval](https://arxiv.org/abs/1710.05834)

## Low

1. The header says the required constant coupling exceeds `1.25`. The calculation gives `1.1427342262966151` for its assumed constant-coupling extrapolation. [Header, lines 43–47][header] · [Saved value, line 118][alpha]
2. The survivor note assigns its largest clock error to target \(v=0.8\). The largest saved relative error is `0.0025663958907904314` at **0.6**. At **0.8** it is `0.0021793879574464343`. [Saved measurements, lines 45–64][peak] · [Note construction, lines 554–557][note]

## Physics Disposition

**P2’s signs, factors and exponent check out for one charged Dirac species in 4D, to one loop and first order in \(d=c_f-c_\gamma\), in units \(c_\gamma=1\).** With photon Feynman weight \(x\) and \(A=x+(1-x)c_f^2\), completing the square leaves \(xp_0\) and \(x\mathbf p/A\) in the fermion numerator. Wick rotation and spatial rescaling give the common logarithm \(i\log(\Lambda/\mu)/(8\pi^2)\) and Jacobian \(A^{-3/2}\). The resulting integrals are \(I_0=1+2d\) and \(I_1=1-2d/3\) through this order. Differentiating the infrared log gives \(\beta_f=+(4/3)(\alpha/\pi)d\). The photon electric and magnetic weights \(1/c_f,c_f\), including the square root for speed, give \(\beta_\gamma=-(2/3)(\alpha/\pi)d\). Their difference gives \(+2(\alpha/\pi)d\) and the cubic running law. The \(R_\xi\) conclusion also holds: the longitudinal UV log is proportional to the inverse external propagator and cancels from the velocity ratio. SymPy checks the vertex Ward identity; the cancellation additionally uses symmetric integration and UV power counting. The saved ODE agrees with this linearized analytic law to `6.838098891392813e-16` over `43.358898947422915` e-folds. [P2, lines 125–174][p2] · [Saved integration, lines 105–114][jrg] · [Independent one-loop result, Eq. 33](https://arxiv.org/pdf/1102.0789#page=5)

**Retain** the continuum walk-clock mechanism, the Galilean control, the signed Cherenkov threshold, and the scoped QED calculation. **Leave open** the common material origin of the photon, gravity and matter cones, a local clock readout, and the scalar–fermion RG verdict. `RUN_VALID=True` faithfully records the pinned predicates. Those predicates do not establish M3.

[canon]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:91
[payload]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:698
[stdout]: /var/projects/toy_physics/_scratch/s11c/probe47_v1_run6/stdout:32
[inv]: /var/projects/toy_physics/_scratch/s11c/probe47_v1_run6/invocation.json:2
[limits]: /var/projects/toy_physics/_scratch/s11c/probe47_v1_run6/limit-validation.json:2
[outcome]: /var/projects/toy_physics/_scratch/s11c/probe47_v1_run6/outcome.json:2
[samples]: /var/projects/toy_physics/_scratch/s11c/probe47_v1_run6/resource-samples.jsonl:1
[p1]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:102
[weights]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:115
[p45]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m1_all_orders_grain_multiplet_em.py:288
[a02]: /var/projects/toy_physics/research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl:108
[a04]: /var/projects/toy_physics/research/substructure_gates/mathematica/suiteA_symbolic_action_and_theorems.wl:296
[curv]: /var/projects/toy_physics/software/stage1_solver/tools/paper4_stage1e_heat_kernel.py:74
[survivor]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:546
[rg]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:382
[row2]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:561
[jrg]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:105
[prep]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:280
[clock]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:303
[gal]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:350
[beats]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:23
[gates]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:517
[valid]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:681
[p3]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:179
[p4]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:206
[p5]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:217
[p6]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:242
[aniso]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:432
[row4]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:588
[phen]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:404
[header]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:43
[alpha]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:118
[peak]: /var/projects/toy_physics/research/substructure_gates/results/probe47_3d_stage3_m3_emergent_clocks_and_shared_lightcone_results.json:45
[note]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:554
[p2]: /var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_m3_emergent_clocks_and_shared_lightcone.py:125