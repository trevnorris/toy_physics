# Unified 1PN Stage 2 — derivations, review disposition and reproducibility

**Working evidence against ba1431e7; Stage 2 review prose fold, awaiting orchestrator audit.** [Closeout](unified_1pn_stage2_closeout.md) · [Stage 1 corrected methods](unified_1pn_stage1_methods.md) · [manifest](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage2_closeout.json). All 19 completed computational runs (15 Stage 1 + 4 Stage 2), scripts, configs, raw measurements and historical run records remain unchanged, without replay. Only prose and review/artifact metadata are refreshed; no new clearance is issued.

## 1. What the review author said, and what changed

The fresh independent **Stage 2** report's literal verdict is **REVISE**. Its exact scope statement is:

> The Stage 2 package reproduces numerically in all five areas: the slab coupling and force ratio, Delaunay averaging, the unreduced 10-component Fierz–Pauli spectrum (massive scalar poles 14 / −16, both ghosts), the continuum TT comparator, Einstein–aether points, eccentric-binary scalar coefficients, the dimensional audit, and 71/71 Stage 1 pins. It may not yet claim that Script 1 derives the S1 comparison from the S1 parent action (B1), or that TT nonlocality produces a 'substantial' (21–26%) pre-arrival field (B2).

The manifest embeds the Stage 2 review verbatim and retains the historical Stage 1 review. The following table records the **earlier Stage 1** findings with their current disposition; the separate Stage 2 fold table below uses the new review's numbering. These prose corrections do not issue SCOPED CLEAR.

| Finding | Disposition |
|---|---|
| B1 | Corrected λ_H to 8πGT_HH₀²/(α_Hc²). Old typed algebra string preserved and marked wrong. Script 1 starts from the stated linearized Euler–Lagrange equation, not symbolic variation of the functional; flux and optical matching then give the correct coupling and pair force. |
| B2 | Stage 1 inputs remain labeled supplied/hand-derived/literature-reduced. Script 1 symbolically derives S2 field elimination, Delaunay averaging and the unreduced tensor Hessian. Its S1 comparison is an **identity between typed weights**: derived `scalar_charge` is printed but not fed into `S1pair`; A comes from typed `free4`, D=0 is supplied. Correct S1 values are hand- and independently verified, not a wired parent-action derivation. |
| B3 | Offset **ratios**, not decreases: S1 0.25026738137038296, EH 0.2464662238135091, β=0 0.24472543345343986 when 1/a is quartered. |
| N1 | Exact infinite-space steady Gaussian TT comparator explains most finite-radius discrepancy. Polar-plus window changes <1e−5; maximum over all polarizations/directions is 4.1985446022147376e−5, so the review's unrestricted window claim is narrowed. |
| N2 | Midpoint k=0.20016683350215517, fractional shift 0.0008341675107756963; Gaussian power factor 0.995736396083237 alone is not the entire numerical correction. |
| N3 | Point-source extra ratios 0.810873746295925 / 0.3803628871563654; Gaussian values 1.1323217036561943 / 0.5827699024073967. Extra-channel sum is 1.1912366334522904 times TT in the point limit, **not** total power including TT. |
| N4 | At r=(64,88,112), t<r fractions 26.01%/22.42%/21.08% are mostly ordinary causal arrival from the near side of the σ=8 Gaussian. Independent Stage 2 review gives t<r−σ: 3.31%/2.33%/4.25%; t<r−2σ: 3.31%/1.81%/1.18%. The flat t<r−3σ level 3.29%/1.81%/1.17%, falling roughly as 1/r², identifies the genuinely early nonlocal TT precursor. |
| N5 | +1.2% Hamiltonian / reviewer −1.7% Euler–Lagrange offsets are formulation-dependent truncation artifacts, not predictions of physical 2PN corrections. |
| N6 | Pole adjudication is closed by the fresh generic-k, ten-component independent review: **14** is a heavy ghost at m₂²=0.9 and **−16** a tachyonic ghost at m₂²=1.1. The ordinary ω²=k²+m₁²=2 pole has multiplicity five. Trace-source residues are negative at both extra poles; the Stage 1 review's **39.97/−49.98 were wrong for this action**. |
| N7 | Old threshold is a **monopole at ω**. New harmonics use exponents 1/2,3/2,5/2 for monopole/dipole/quadrupole. Circular quadrupole is at 2Ω; circular monopole vanishes; eccentric monopole contains n=1 and higher. |
| N8 | General apsidal formula includes D: (4A+2B+C+D)/3. S models set D=0; metric S1 has β_PPN=1/2. |

The old review also noted scratch paths and unrelated files (N9/N10). Literal stdout and review text are embedded in the manifests. Both planning notes were edited/created **before Stage 2 packaging**, so they differ from ba1431e7; they remained untouched throughout Stage 2 and this prose fold. Their pins do not establish authorship of those earlier changes. Both locked papers and their pre-existing build files remain untouched.

### Fresh Stage 2 review fold (no computational edits)

| Finding | Prose/metadata disposition |
|---|---|
| B1 | Explicitly identify the S1 comparison as a typed-weight identity, with correct values confirmed by hand and independent review. S2 elimination, general Delaunay averaging and the full FP Hessian remain symbolically derived. |
| B2 | Separate finite-source near-side causal arrival (21–26% at t<r) from the genuinely early TT precursor (3.29%/1.81%/1.17% at t<r−3σ). The two intermediate cuts are reviewer results, not new runs here. |
| N1 | Accept the independent generic-k confirmation of 14/−16, the five ordinary massive polarizations, and negative trace-source residues. No pole-normalization hedge remains. |
| N2 | State the supplied linearized slab Euler–Lagrange starting point; the script does not vary the functional. |
| N3–N4 | Record the remaining symbol collisions and missing Stage 2 methods display inventory in §4 for Paper 3 drafting; preserve the frozen audit. |
| N5 | Distinguish pre-existing planning-note changes versus no changes during Stage 2/fold, rather than implying equality to ba1431e7. |
| N6 | Limit Corridor I exclusion to tested 1PN constructions; 2PN optical matching requires an added nonlinear stiffening law. No complete 2PN theory was tested. |
| N7 | Retain the accepted framing: imposed FP+EH agrees with GR by construction; only a dominant scalar drain is excluded; Paper 1's surviving claims remain conditional. |
| N8 | The reviewer checked the J1738 envelope arithmetic, but did not verify Freire et al.'s cited source inputs. Retain the existing citation and conservative-budget qualification; do not present this review as an independent literature verification. |
| N9 | The point-source T1 1/v³ scaling is inherited from Stage 1's on-shell angular integral, not re-derived in Stage 2; finite-width comparison agrees within 0.07%. |

## 2. Script 1: parent actions, tensor constraints, and exact continuum comparator

[Source](../tools/unified_1pn_stage2_derivations.py) · [configuration](../tools/unified_1pn_stage2_derivations_config.json) · [measurement](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage2_derivations.json).

Script 1 **starts from the stated linearized slab Euler–Lagrange equation** ∇²η=λ_H M δ³(x)/(T_HH₀); it does not symbolically vary the functional. The flux and optical matching conditions are supplied equations. The code differentiates η=−A/r and solves those conditions, yielding λ_H=8πGT_HH₀²/(α_Hc²). The pair expression U₁₂=−λ_H²M₁M₂/(4πT_HH₀²r) gives force ratio 4β_tension/α_H². Independent review confirms both from the functional by hand, including interaction cross terms. The same λ enters source and response; no independent force fit is used.

The scalar inverse kernel expands as k⁻²+ω²/(c_s²k⁴). SymPy differentiates the inverse biharmonic −r/(8π), applies both cross terms and the on-shell half factor, and symbolically eliminates the **S2** field. It also expands S1's particle action and prints `scalar_charge`, but `derivations.py:39–40` builds `S1pair` with the **typed** weight 1−εv²/(2c²), without consuming that derived quantity. A comes from the typed `free4`, and D=0 is supplied. Thus `S2_minus_S1=0` and `S1_ratio=-1/6` are evaluations of an **identity between typed weights**, not a computational dependency from the S1 parent action. The weight 1−v²/(2c²), D=0, identity and ratio are exact by hand and independent review; the numerical values remain valid. The reviewer’s in-memory parent-action ablation changed `scalar_charge` but left those outputs unchanged. No script is changed in this prose fold.

The boost expression follows velocity substitution and subtraction of the typed S1 comparator. General Delaunay averaging **is derived symbolically** from contour residues and angular-action differentiation: (4A+2B+C+D)/3. Declared metric coefficients reduce it to (2+2γ_PPN−β_PPN)/3; T3b's chosen linear Einstein-frame A(varphi) gives 1−4f/3+f²/6. The unreduced ten-component FP Hessian below is also symbolically derived. Neither operation derives EH self-coupling or the matter action from a brane.

The tensor computation uses signature +---, paired Fourier momenta p=(ω,0,0,k), and
\[
\mathcal L=\frac{a_1}{4}p^2h_{\mu\nu}h^{\mu\nu}
-\frac{a_2}{2}(p_\mu h^{\mu\nu})(p^\rho h_{\rho\nu})
+\frac{a_3}{2}h p_\mu p_\nu h^{\mu\nu}
-\frac{a_4}{4}p^2h^2
-\frac{m_1^2}{4}h_{\mu\nu}h^{\mu\nu}+\frac{m_2^2}{4}h^2.
\]
All ten components are retained before taking Hessians: scalar (h00,h0z,hzz,(hxx+hyy)/2), two vector pairs, and two TT components. At a_i=1, tensor poles are ω²=k²+m₁². Massless scalar/vector gauge constraints remove their propagating poles. With a₄=1+ε, the trace pole residue is −2/ε; its magnitude depends on field normalization, while its sign distinguishes a ghost (ε>0) from a healthy extra scalar (ε<0). Vector detuning has kinetic eigenvalues (−1,+1). Conserved-source inversion gives trace weights −1/2 versus −1/3 and the Newton-normalized vDVZ light ratio 3/4, γ=1/2. These are unreduced-action results, consistent in qualitative structure with [Álvarez et al.](https://arxiv.org/abs/hep-th/0606019) and [Hinterbichler](https://arxiv.org/abs/1105.3735).

The factored massive scalar determinant is proportional to
\[
m_1^2(k^2+m_1^2-\omega^2)
[2(m_1^2-m_2^2)(k^2-\omega^2)-m_1^4+4m_1^2m_2^2].
\]
Thus the extra pole is
\[
\omega^2=k^2+\frac{m_1^2(4m_2^2-m_1^2)}{2(m_1^2-m_2^2)}.
\]
At k=m₁=1, m₂²=0.9 gives **14 (heavy ghost)**, m₂²=1.1 gives **−16 (tachyonic ghost)**, and exact tuning removes the extra pole. The fresh Stage 2 review independently constructed the full ten-component action for generic k direction (2,3,6)/7 and confirmed these values. Its full determinant has the ordinary pole ω²=k²+m₁²=2 with multiplicity five and the displayed extra scalar factor; trace-source residues are negative at both extra poles (and zero at the ordinary pole). In the script's different p=(hxx+hyy)/2 projection, the ordinary scalar residue is +1/3 and the extra residue −1/3. **The Stage 1 reviewer's 39.97/−49.98 were wrong for this action.** This adjudication is closed; the mass normalization /4 and mixed Fourier terms remain explicit.

For the TT comparator, let F=(G_out*g_σ)(r), A=erf(r/(√2σ))/(4πr),
\[
C=\frac{(r+\sigma^2/r)\operatorname{erf}(r/\sqrt2\sigma)
+\sqrt{2/\pi}\sigma e^{-r^2/(2\sigma^2)}}{8\pi},\quad
F_2=(A-F)/k^2,\quad F_4=C/k^2-F_2/k^2.
\]
The code evaluates the exact complex-erfc Helmholtz convolution and the polar transverse strain kernel F−2F₂′/r+F₄″/r²−F₄′/r³. It includes the spatial TT projector's near-zone terms without fitting a normalization. The [corrected Stage 1 methods](unified_1pn_stage1_methods.md#6-review-companion-continuum-projection-and-source-width-checks) list all radii, amplitude/power comparisons and explicit pre-arrival/window definitions. This is a steady-state infinite-space comparator to saved live data, not a new PDE run or a local-causality proof for TT strain alone.

The separate T1 point-source power scaling 1/v³ (v=c_a, the channel propagation speed) is **inherited from Stage 1's on-shell angular integral**, not re-derived in Stage 2. Stage 2 evaluates that scaling and its Gaussian form factor. Independent review confirms the finite-width predictions agree with the preserved live run within 0.07%.

## 3. Script 2: preferred frame and scalar binary sensitivities

[Source](../tools/unified_1pn_stage2_corridor2_pf_and_binary.py) · [configuration](../tools/unified_1pn_stage2_corridor2_pf_and_binary_config.json) · [measurement](../../../research/pde_ledger_v3/_measurements/unified_1pn_stage2_corridor2_pf_and_binary.json).

### Predeclared comparisons and observational qualifications

| Comparison | Adopted threshold / source / limitation |
|---|---|
| Preferred frame | |α₁|<1e−4, requested solar-system order-of-magnitude benchmark. |hat α₂|<1.6e−9 is the **strong-field** solitary-pulsar limit of [Shao et al.](https://arxiv.org/abs/1307.2552), not automatically the weak-field aether α₂. Applying it to α₂ is an explicitly conditional translation. |
| Tensor versus light | [GW170817/GRB170817A](https://arxiv.org/abs/1710.05834): −3e−15≤c_gw/c_γ−1≤7e−16 under the propagation/emission interpretation. |
| Gravitational Cherenkov | Requested 1−c_gw/c_γ≲1e−15 comparison; [Moore–Nelson](https://arxiv.org/abs/hep-ph/0106220) conservative Galactic-source bound is **2e−15**. Both endpoints are emitted; the tighter chosen benchmark is not misquoted as their exact result. Extra aether modes also need their own Cherenkov/energy checks. |
| B1913 extra power | Requested illustrative budget 0.002. [Weisberg–Huang](https://arxiv.org/abs/1606.02744) reports decay ratio 0.9983±0.0016; the adopted budget is not a refitted likelihood. User masses 1.4398/1.3886 M_sun are retained, while that paper's updated masses are 1.438/1.390. |
| J1738 extra power | [Freire et al.](https://arxiv.org/abs/1205.1450) dipole Pdot excess +1.9 (+3.8,−3.7) fs/s after its Gdot treatment; GR magnitude 27.7 fs/s. We use a deliberately conservative rounded envelope 0.34=(approximately)(1.9+1.96×3.8)/27.7, not a signed timing likelihood or a claim about the strongest current bound. |

No script asserts an observational target or combines these heterogeneous comparisons into a likelihood.

The declared Einstein–aether formulas are from [Foster–Jacobson](https://arxiv.org/abs/gr-qc/0509083) and [Jacobson's status report](https://arxiv.org/abs/0801.1547). They assume matter universally coupled to the metric. With c_ij=c_i+c_j,
\[
s_2^2=(1-c_{13})^{-1},\quad
\alpha_1=-\frac{8(c_3^2+c_1c_4)}{2c_1-c_1^2+c_3^2},\quad
\alpha_2=\frac{\alpha_1}{2}-\frac{(c_1+2c_3-c_4)(2c_1+3c_2+c_3+c_4)}{c_{123}(2-c_{14})}.
\]
Script 2 also emits spin-1/spin-0 speeds, G_N/G_bare, exact PPN-zero surfaces and local derivative budgets. Sixty-digit arithmetic resolves the near-cancellation examples. Exact zero-PPN surfaces require c₄=−c₃²/c₁ and c₂=(−2c₁²−c₁c₃+c₃²)/(3c₁), away from degenerate denominators. No strong-coupling or nonlinear stability conclusion follows from these algebraic surfaces.

GW endpoints constrain c₁₃ approximately to [−6e−15,1.4e−15], tightened on the lower side to approximately −2e−15 by the requested Cherenkov budget. A sample with c₁=0.1, c₂=0.01, c₃=−0.099999999999999, c₄=−0.099999999 gives α₁≈−3.999992e−9, α₂≈−4.999989492502e−10 and tensor-speed shift +5e−16. Its extra speeds squared are approximately 1e8 and 9.8522167e6: it is not a two-mode medium. For this point the α₂ one-parameter budgets on c₁,c₃,c₄ are approximately 3.2e−9,1.6e−9,3.2e−9, while the c₁+c₃ combination must remain controlled at 1e−15. A generic point instead gives α₁=−0.142857142857142857…, α₂=−0.209836875926841325…. These widths are local derivatives, not probabilities or global viable intervals; an enormous derivative budget can lie outside the linear regime.

Paper 2's bare and loaded numerical speeds differ by a factor **1.459920761576533…**. If only the optical guide responds with α_H=0.2654091996458332 while tensor speed stays fixed, a 1e−15 locking budget allows thickness variation only **3.767766909867548e−15** fractionally. A common response could change this conclusion, but must be derived. Standard aether PPN formulas cannot simply be applied after giving light a different matter cone. This is Corridor II's own cross-medium obligation.

### Harmonics and normalization

We prescribe Newtonian Kepler motion using fixed G_N, masses and period. These are weak-field sensitivity diagnostics, not strong-field binary solutions. For mean anomaly l=Ωt and positive n, the complex Fourier coefficients are
\[
(1/r)_n=J_n(ne)/a,\quad (v^2)_n=2GMJ_n(ne)/a,
\]
\[
x_n=\frac{a}{2n}[J_{n-1}(ne)-J_{n+1}(ne)],\quad
y_n=-\frac{ia\sqrt{1-e^2}}{2n}[J_{n-1}(ne)+J_{n+1}(ne)].
\]
The script uses 128 harmonics and 16384-point eccentric-anomaly quadrature, weighting dt by (1−e cos E). Coordinate-series convolution gives the STF mass quadrupole. The ordinary Peters–Mathews power is the reference ([primary source](https://doi.org/10.1103/PhysRev.131.435)). Six times the scalar-quadrupole series equals that reference to approximately 1e−14; monopole/dipole direct quadrature and Bessel sums also agree (J1738's tiny monopole relative difference is 6.9e−11). High-harmonic tails are emitted, not silently discarded.

Set G_scalar=f_sc G_N, radiative mass monopole Q_var=b_mon G_N m₁m₂/(c²r), and dipole D=μ δ_charge r. Then
\[
P_{\rm mon}=G_{\rm scalar}\langle\dot Q^2\rangle/c,\qquad
P_{\rm dip}=G_{\rm scalar}\langle\ddot D^2\rangle/(3c^3).
\]
T3a retains b_mon=2ζ−κ and δ_charge=Δs_EM. This is **the retained total-intake monopole channel**, not a complete PN scalar radiation derivation: finite-wavelength trace terms can contribute coherently to the radiative monopole. T3b instead parameterizes b_mon independently and uses α_A/α₀=1−2s_A, so δ_charge=−2Δs. Neutron-star sensitivities, scalarization and refitted masses are not obtained from weak-field point particles. The scalar quadrupole with universal charge is reported separately (P/P_GR=f/6), not substituted for unequal-charge multipoles.

| System | Monopole coefficient / (f b_mon²) | Dipole coefficient / (f δ_charge²) |
|---|---:|---:|
| B1913+16 | 0.014716471705158534 | 8090.423763531879 |
| J1738+0333 | 9.03124999999704e−15 | 37198.15858524392 |

At the separately stated budgets, the one-channel constraints on f δ_charge² are **2.472058397008983e−7 / 9.140237391613093e−6**; on f(Δs)² under the T3b convention they are **6.180145992522458e−8 / 2.2850593479032734e−6**. The same-contrast coefficient is larger for J1738, but a useful real-system bound depends on its large NS–WD contrast versus two similar neutron stars; neither Δs nor Δs_EM is measured here. Channels cannot each saturate a total-power budget simultaneously.

For m_phi_frequency=c/ell_drain, each harmonic carries [1−m_phi_frequency²/(n²Ω²)]^(l+1/2), zero below threshold, with l=0,1,2. Static Yukawa suppression is **not multiplied into these prescribed source charges**; calculating altered orbital dynamics/charges requires another model. There is no universal single-frequency cutoff for an eccentric binary. Frequencies are in substrate t throughout.

## 4. Script 3: dimensional and semantic coverage

[Source](../tools/cross_sector_trilogy_dimensional_audit.py) · [configuration](../tools/cross_sector_trilogy_dimensional_audit_config.json) · [measurement](../../../research/pde_ledger_v3/_measurements/cross_sector_trilogy_dimensional_audit.json).

The script loads the old audit and checklist without importing or rerunning old code. It recomputes exponent differences, then parses 110 new load-bearing expressions with exact rational dimension vectors [M,L,T,Q,Theta], including every additive term. **110 new checks agree; the old record has 98 compatible equations and 3 intentional incompatible checklist controls.** The prior “101/101” shorthand conflated total checks with compatible equations; locked files are left intact. The registry has 220 symbols. A hashed manuscript/methods display inventory accompanies the encoded equation families. This is **not an automatic semantic proof of every unparsed inline/LaTeX formula**; coefficients, sign, contraction, assumptions and inventory-to-family completeness still require review.

Key dimensions: phi_flow=L²/T, phi_grav=Phi=L²/T², varphi_E=1, t_conv=T; T_H=E/L³, K_ord=E/L⁵, lambda_H=L²/T², rho_Q=M/L, K_Q=K_div=E/L, I_ij=ML², T_munu=E/L³. Bulk angular quantities retain their Theta tag and E/L⁴ densities; rho_U4 is not rho_4. FP mass parameters in c=1 matrices are inverse lengths, not kilograms. The spin-2 wave source uses T00=rho c², T0i=c j. All five speeds have dimensions L/T but remain distinct physical responses.

The registry reconciles C_push/C_curl3/C_curl4/compactness, H_slab/H_EM/Hamiltonian/I_b4, D_mass/D_EM/gamma_b4, Q_d/Q_4/q_e, mu_EM/mu_el/mu_red; phi_flow/phi_grav/varphi_E and h_slab/h_munu. Paper 2's optical beta_H equals beta_1 at u=0; the old audit's beta_H meant the **different** tension ratio, now beta_tension. Paper 2's beta_ev is inverse length. Delta_f_EM and Delta_e_EM refer to the same illustrative composition energy contrast; Delta_s_EM needs an additional scalar-charge law. Compactness definitions with GM/(Rc²) versus 2GM/(Rc²) require a declared factor 2 despite identical units.

**Remaining Paper 3 drafting items (Stage 2 review N3–N4; frozen registry not edited):** distinguish γ_PPN from Lorentz γ_L and Paper 2's γ_b; use δ_mass=(m₂−m₁)/M separately from δ_charge; reserve η for the slab perturbation [L] and ν for the symmetric mass ratio, despite Script 1's existing `eta` alias. Explicitly register tensor m₁²,m₂² (`m1sq`,`m2sq`, inverse-length squared in the c_gw=1 convention), δ_charge, α_A and s_A (dimensionless), distinct from body masses. **This Stage 2 methods document was outside the automated display inventory**: its FP Lagrangian, aether α formulas and Bessel coefficients are not inventory-covered. The encoded dimension checks remain valid; the inventory and symbol list are not yet complete for Paper 3 drafting.

Equal opposite-face kinetic energies sum algebraically; rho_3=∫rho_4 dw=rho_4 H₀ for a uniform projection. Neither two-face factors nor 4π can be checked by dimensions alone. The four numerical unit boxes remain parameterized by M_*,L_*,T_*,Q_*,Theta_*: continuum c=1; lattice c_gamma0=1/√2 and q0/(2πTheta_*) charge map; bulk-loaded guide c_gamma=0.484346 with reference inertia 8192; observational dimensionless groups. No unique physical conversion or tensor/optical speed locking follows from choosing common unit labels.

## 5. Reproducibility and boundaries

Every new physics/audit/reduction job uses `python3 scripts/s11c_guarded_run.py --pool NAME --memory-gib 2 --log-directory LOG -- python3 SCRIPT --input CONFIG --output RESULT`, with zero swap and no wall/CPU/inactivity deadline. The new read-only packager checks all 15 historical run pins, pins new sources/inputs/results/dependencies, records literal stdout and verified guard limits, and hashes current report/figure artifacts. Logs themselves stay in scratch; results do not require them to be interpreted. The package command is reproducible from its adjacent config, but completed calculations must not be replayed merely to regenerate provenance. No targets are pass/fail assertions; provenance checks only test file integrity and execution rules.

Both locked papers and all production throat states remain outside the edit scope. The cross-sector checklist was edited and the Paper 4 note created **before Stage 2 packaging**, so they differ from ba1431e7; both stayed unchanged during Stage 2 and this fold. The read-only metadata refresh preserves the 19 run records and their historical input hashes, including the old Stage 1 methods text used by the dimensional inventory; the revised report gets a separate current artifact hash. No computation is replayed and no formal review is launched. Actual material obligations remain protected spin-2 constraints, nonlinear EH-like completion, universal closed-stress coupling, the optical/tensor cone, and bounded residual scalar charges. Agreement of imposed FP+EH controls is reference verification. Stop for orchestrator audit; no commit or new SCOPED CLEAR verdict.
