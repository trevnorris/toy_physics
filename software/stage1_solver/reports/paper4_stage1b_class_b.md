# Paper 4 Stage 1B — fixed B1 results

Deliverable: first-principles B1 vacuum, covariant/dispersive induced-metric, and scalar-QED calculations, with separate regulators and both normalized preferred-vector prescriptions.

**Independent review verdict: `REVISE`; review fold and companion PV-mass scan complete in the working tree, awaiting orchestrator audit. Uncommitted against `3d680d19127c654d2527563582b4f13b24d7aef6`.** All nine previous runs remain unchanged and were not replayed. Some requested full coefficients diverge under the stated regulator and remain undefined, without subtraction. Protected papers, notes/status files, Stage 1A, R4 step 10, and blind R3 remain untouched. No new review was launched. The literal review and exact scope are embedded in the manifest and quoted in the methods; this fold does not assign a new clearance verdict.

| Sector | Finding and qualification |
|---|---|
| Dimensions, vacuum, bare gauge symmetry | Preserved foundations: 16/16 zero dimensional residuals, including alpha_QED and curvature scale; bare U(1) covariance residuals vanish. Four-form variation gives `rho_grav=epsilon-q epsilon'` and no local propagating four-form mode. Cancellation requires re-selecting mu_q and removes only metric-proportional stress. Linear loop-vacuum isotropy P=-rho was not established for the spatial cutoff or alpha_s>0. |
| Covariant induced baseline | Preserved successful run derives heat-kernel coefficient `R/6` and the proper-time EH normalization `G_ind=12 pi c³/(N_s hbar Lambda²)`. Its ten-component derivative Hessian annihilates the four gauge directions. Vacuum tadpoles and the regulator's additive convention remain explicit. |
| Corrected SQED sharp cutoff | Full azimuth and two-polarization averages agree exactly. Direct photon mass integrals agree with the analytic cutoff surface expression, maximum absolute discrepancy `6.739355740137398e-10` over 30 rows. For `(alpha_Phi,alpha_A,mu/Lambda)=(0,0,0.2)`, Q=1, the raw normalized photon mass is `0.6537204504606218`, not zero. This cutoff is not covariant. |
| Explicit PV prescriptions (B1) | The photon mass boundary term tends to zero at fixed regulator masses, but this does not establish a regulator-independent photon speed. The new scan shows the alpha_Phi>0 photon shift is finite in Q and grows as sqrt(M_PV/Lambda) when the PV masses increase. Both scalar and photon derivative coefficients retain regulator dependence. |
| TT metric response | Q=1 ratios `1.66288683033843` (alpha_s=1) and `1.7006920853319685` (alpha_s=0) mix cutoff and dispersion effects. Separation appears for Q>=4: the alpha_s=1 ratio is `7.270559887371615`, then `82.51491789062032` at Q=16, consistent with z=2 power counting Zs~Q^3, Zt~Q. Both u prescriptions agree in TT. Raw algebraic terms and incomplete vacuum closure prevent calling this ratio an established massless graviton speed. |
| Scalar/shift metric response | Full 4×4 matrices and exact prescription differences are saved. Unbounded Euclidean frequency under a spatial-only cutoff contributes divergent contacts, including the coordinate-stationary shift-gradient contact. Gauge vectors do not annihilate the raw cutoff polarization. No finite part is silently assigned. |

The new photon scan, in units alpha_QED/pi, gives:

| PV scalar masses in the photon loop, (M1,M2)/Lambda | Case 2b (1,1,0.2) | Case 5 (2,0.5,0.2) |
|---|---:|---:|
| (5,10) | 0.15903122866089298 | 0.2378943663625225 |
| (10,20) | 0.3387158460115863 | 0.4660858740961508 |
| (40,80) | 1.0489619541957362 | 1.330680270480523 |
| (160,320) | 2.557551723019246 | 3.135363441775011 |
| (640,1280) | 5.620911114152501 | 6.783750245283891 |

These use Q=64 M2; raising Q from 16 M2 changes the positive-alpha shifts by at most `1.2609635557936372e-12`. The largest shift quadrature change is `2.7533531010703882e-14`. Fourfold-mass ratios approach 2 (last ratios `2.1977702595656177` and `2.1636248464527075`). The parent-derived single-loop radial k^2 integrand tends to `4 sqrt(alpha_Phi)/15`: the z=2 linear-Q divergence cancels through sum c=0, leaving a mass-dependent remainder scaling as sum c sqrt(M). Thus **0.3387 alpha_QED/pi is regulator-specific, not a regulator-independent prediction**. The frozen `paper4_stage1b_summary.json` scope predates this scan and is superseded on this point by the scan and this text; it remains unchanged.

The massive scalar SQED coefficients are **off-shell derivatives at omega=k=0 in Coulomb gauge**, not on-shell matter speeds. Review N1 reports approximately `0.998` with covariant Coulomb-gauge PV while covariant Feynman gauge tends to zero: roughly 92% of Case 1's `1.089` is off-shell gauge dependence, not solely the non-covariant A0 regulator. These independent-review numbers were not recomputed here. An on-shell analysis is required for a matter-versus-light cone comparison, also at positive alpha.

Numerical checks: maximum sharp/PV shift refinement changes are `2.78980838430698e-10` / `1.3376233454209796e-10`; finite metric coefficients change by at most `3.262802711531477e-11` relatively. Direct parent finite-difference checks improve under step halving. All quantities precede validity guards; no desired physical value is asserted.

All historical attempts remain pinned. The existing final figure is unchanged; the earlier partial figure survives only as its historical hash (N5). **Open physical obligations:** regulator/measure-independent vacuum and metric closure, treatment of divergent local terms, on-shell common-cone analysis, and a Weinberg–Witten premise escape for the covariant baseline (N7; see methods). No new sector, counterterm, or resolution is supplied here. The review supports retiring the UV-dispersive Class B; the covariant stiffness remains a conditional input rather than an extension of the prior 0PN result.

Read: [methods](paper4_stage1b_class_b_methods.md), [PV-mass scan](../../../research/pde_ledger_v3/_measurements/paper4_stage1b_pv_scan.json), [preserved summary](../../../research/pde_ledger_v3/_measurements/paper4_stage1b_summary.json), [manifest, history and literal review](../../../research/pde_ledger_v3/_measurements/paper4_stage1b_class_b.json), [preserved figure](figures/paper4_stage1b_class_b.png).
