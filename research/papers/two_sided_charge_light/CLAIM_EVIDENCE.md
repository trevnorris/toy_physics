# Claim-to-evidence map

All paths below are package-relative. JSON pointers are exact; the companion `CLAIM_EVIDENCE.json` enumerates each selected row, including its predicate. Numerical literals and windows are in `NUMBER_PROVENANCE.json` and `figures/FIGURE_DATA.json`. Original sources/configurations are frozen and hashed in `SOURCE_MANIFEST.json`. Pass 2 author-written calculations are separate and pin their own inputs, sources and results; see `calculations/README.md`. No archived solver is executed by this package.

The recorded baseline review and the new manuscript validation have different scopes; see `REVIEW_STATUS.md`. A source hash proves identity, not scientific correctness.

## C01 — Registered angular springs support a curl continuum and a conditional bare speed.

Manuscript: 2.1. **constitutive input and analytic reduction**.

Assumptions: Compact cosine springs, shared corner inertia, isotropy, two registered counterrotating faces.

Reports: [mouth_torsional_light](evidence/software/stage1_solver/reports/mouth_torsional_light.md), Which material moves?; [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Pinned box conversion table.

Exact saved selectors:
- [mouth_torsional_light.json](evidence/research/pde_ledger_v3/_measurements/mouth_torsional_light.json): `/runs/mouth_torsion_loop_wl`, `/runs/mouth_torsion_power01`, `/review`
- [cross_sector_dimensional_audit.json](evidence/research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit.json): `/rows/224`, `/rows/225`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [mouth_torsion_loop.wl](evidence/software/stage1_solver/tools/mouth_torsion_loop.wl), [mouth_torsion_power.py](evidence/software/stage1_solver/tools/mouth_torsion_power.py), [cross_sector_dimensional_audit.py](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [cross_sector_dimensional_audit_config.json](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Bare zeros are physical coordinates. Face factors and optical identification are assumptions, not certified by dimensions.

## C02 — A supplied flux-sector collar has a radius-independent ordering in its certified parameter family.

Manuscript: 2.1. **conditional analytic certificate, retained failed control**.

Assumptions: q=n q0 and collar attachment supplied; fixed material parameters and allowed-field bounds.

Reports: [mouth_free_flux](evidence/software/stage1_solver/reports/mouth_free_flux.md), What happened at the original parameters; A comparison over all admissible fields; What selects the sign.

Exact saved selectors:
- [mouth_free_flux.json](evidence/research/pde_ledger_v3/_measurements/mouth_free_flux.json): `/runs/mouth_flux_bound02`, `/runs/mouth_flux_free_cert01`, `/runs/mouth_flux_patch_sympy01`, `/runs/mouth_flux_ritz01`, `/local_review`

Producing source: [mouth_flux_relaxation_bound.py](evidence/software/stage1_solver/tools/mouth_flux_relaxation_bound.py), [mouth_flux_free_certificate.py](evidence/software/stage1_solver/tools/mouth_flux_free_certificate.py), [mouth_flux_patch_trials.py](evidence/software/stage1_solver/tools/mouth_flux_patch_trials.py), [mouth_flux_ritz.py](evidence/software/stage1_solver/tools/mouth_flux_ritz.py).

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Parameters are in these scripts and selected_stdout, not separate config files. Does not derive q0, sector transitions or draining-mouth attachment. An attained upper bound is not a global ordering proof.

## C03 — Prepared contacts and moving mirrors transfer angular radiation, without autonomous throat dynamics.

Manuscript: 2.1–2.2. **prescribed source/contact tests**.

Assumptions: Externally specified contact and mouth trajectories.

Reports: [optical_matter_and_bulk](evidence/software/stage1_solver/reports/optical_matter_and_bulk.md), Emission and detection in the same neutral resting medium; [moving_mirror_mouths](evidence/software/stage1_solver/reports/moving_mirror_mouths.md), full report.

Exact saved selectors:
- [moving_mirror_mouths.json](evidence/research/pde_ledger_v3/_measurements/moving_mirror_mouths.json): `/runs/mouth_pair_contact_motion01`, `/runs/mouth_pair_outgoing_work`, `/runs/mouth_translation_load01`, `/independent_local_reviews`

Producing source: [mouth_pair_contact_motion.py](evidence/software/stage1_solver/tools/mouth_pair_contact_motion.py), [mouth_pair_outgoing_work.wl](evidence/software/stage1_solver/tools/mouth_pair_outgoing_work.wl), [mouth_translation_load.py](evidence/software/stage1_solver/tools/mouth_translation_load.py).

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Hardware reaction and common microscopic attachment remain open. Internal script parameters are the preparation.

## C04 — History-sheet Maxwell equations, endpoint-completed Lorentz force and restricted relabeling.

Manuscript: 3.1–3.2. **exact identities within stipulated law**.

Assumptions: Positive b, epsilon; Dstring_dot=-j; physical terminal D fixed; initial magnetic Gauss.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 1. Dual history-sheet variation; [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 1. Effective electromagnetic completion and homogeneous support.

Exact saved selectors:
- [charge_light_stage2_dual_action.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_dual_action.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`
- [charge_light_stage1_em.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_em.json): `/rows/0`, `/rows/2`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_dual_action.py](evidence/software/stage1_solver/tools/charge_light_stage2_dual_action.py), [charge_light_stage1_em.py](evidence/software/stage1_solver/tools/charge_light_stage1_em.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_dual_action_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_dual_action_config.json), [charge_light_stage1_em_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_em_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** completed_difference is structural. Arbitrary time-dependent relabeling changes B/current. Incremental compact shifts do not establish a relaxed permanent string.

## C05 — Stiffness-changing open/closed transfer and quadratic mismatch leakage.

Manuscript: 3.3; Fig.1a,b. **numerical observation plus linear null-forcing interpretation**.

Assumptions: 32^3 real-coordinate lattice, specified drive, no evolution projection; fixed parameters across mismatch controls.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 2. Direct-coordinate moving contacts; [force_live_band_cleanup](evidence/software/stage1_solver/reports/force_live_band_cleanup.md), Preparation and independent diagnostic; Measurements.

Exact saved selectors:
- [charge_light_stage1_discriminators.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_discriminators.json): `/lattice_summaries`, `/comparisons/0`, `/comparisons/1`, `/comparisons/2`
- [charge_light_stage1_checks.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_checks.json): `/recovered_A_raw_rows`, `/recovered_A_source_snapshot`
- [force_live_band_cleanup.json](evidence/research/pde_ledger_v3/_measurements/force_live_band_cleanup.json): `/runs/fine/measurements`, `/runs/summary/measurements`

Producing source: [charge_light_stage1_lattice.py](evidence/software/stage1_solver/tools/charge_light_stage1_lattice.py), [charge_light_stage1_summary.py](evidence/software/stage1_solver/tools/charge_light_stage1_summary.py), [charge_light_stage1_checks.py](evidence/software/stage1_solver/tools/charge_light_stage1_checks.py), [force_live_band_cleanup.py](evidence/software/stage1_solver/tools/force_live_band_cleanup.py), [force_live_band_summary.py](evidence/software/stage1_solver/tools/force_live_band_summary.py).

Configuration: [charge_light_stage1_lattice_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_config.json), [charge_light_stage1_lattice_remaining_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_remaining_config.json), [charge_light_stage1_lattice_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_refine_config.json), [charge_light_stage1_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_summary_config.json), [charge_light_stage1_checks_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_checks_config.json).

**Limit:** Still-attached bare-zero energy includes reactive motion. Recovered A source is embedded in checks: original launcher failed after physics data emission. No claim that later recovery re-ran the physics. 4^3 follow-up does not replace 32^3 check.

## C06 — Fixed additive rest offsets transport rho while forcing only range(S^T); asymmetric offsets excite gapped modes.

Manuscript: 3.3; Fig.1c. **exact identity and controlled measurements**.

Assumptions: Fixed S, compatible prescribed current and offsets, positive quadratic springs.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 2. Real-coordinate monopole transport; review note N3.

Exact saved selectors:
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/28`
- [charge_light_stage2_monopole.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_monopole.json): `/rows/0`, `/rows/1`, `/rows/98`, `/rows/99`, `/rows/196`, `/rows/197`, `/rows/294`
- [charge_light_stage2_monopole_refine.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_monopole_refine.json): `/rows/0`, `/rows/1`, `/rows/94`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_monopole.py](evidence/software/stage1_solver/tools/charge_light_stage2_monopole.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_monopole_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_monopole_config.json), [charge_light_stage2_monopole_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_monopole_refine_config.json), [charge_light_stage2_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Gauss/continuity/Ampere zeros follow from compatible construction; mode split diagnostic only; transport is driven.

## C07 — Seven live field/body runs show dressing, force signs, common charge, magnetic comparison and startup pulse.

Manuscript: 4.1–4.2; Table1; Fig.2. **measured dynamics and analytic comparators**.

Assumptions: Finite fixed Gaussian supports, prescribed non-EM masses; periodic box, no independent qT.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 3. Live EM implementation; 5. Measured electromagnetic comparisons.

Exact saved selectors:
- [charge_light_stage2_em_e1.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e1.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e2.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e2.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e3_parallel.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e3_parallel.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e3_antiparallel.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e3_antiparallel.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e3_turnon.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e3_turnon.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e4_grid.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e4_grid.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_em_e4_dt.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e4_dt.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`
- [charge_light_stage2_dynamics.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_dynamics.json): `/runs`

Producing source: [charge_light_stage2_em_pde.py](evidence/software/stage1_solver/tools/charge_light_stage2_em_pde.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py).

Configuration: [charge_light_stage2_em_e1_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e1_config.json), [charge_light_stage2_em_e2_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e2_config.json), [charge_light_stage2_em_e3_parallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_parallel_config.json), [charge_light_stage2_em_e3_antiparallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_antiparallel_config.json), [charge_light_stage2_em_e3_turnon_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_turnon_config.json), [charge_light_stage2_em_e4_grid_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_grid_config.json), [charge_light_stage2_em_e4_dt_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_dt_config.json), [charge_light_stage2_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_config.json).

**Limit:** Open self-mass/Darwin are diagnostics. 4/3 inertia is historical, not novel. No box-size extrapolation; images, neutralizer, fixed widths and finite windows remain.

## C08 — Energy, non-double-counted Poynting momentum, Gauss and Wparallel diagnostics.

Manuscript: 4.1–4.2; Appendix A. **sampled numerical conservation**.

Assumptions: All W/H components retained; same Gaussian in current and force; discrete spectral/RK4 implementation.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 3. Live EM implementation; 5. Measured electromagnetic comparisons.

Exact saved selectors:
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/16`, `/rows/17`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_em_pde.py](evidence/software/stage1_solver/tools/charge_light_stage2_em_pde.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_em_e1_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e1_config.json), [charge_light_stage2_em_e2_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e2_config.json), [charge_light_stage2_em_e3_parallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_parallel_config.json), [charge_light_stage2_em_e3_antiparallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_antiparallel_config.json), [charge_light_stage2_em_e3_turnon_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_turnon_config.json), [charge_light_stage2_em_e4_grid_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_grid_config.json), [charge_light_stage2_em_e4_dt_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_dt_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Extrema over saved samples, not bounds between samples. No assigned EM self mass; Gaussian support is not a microscopic charged throat.

## C09 — Exact open collinear LW factor applied approximately to saved periodic comparator; retained alternatives and uniform-field omission.

Manuscript: 4.3; Fig.3. **analytic premise, saved-data comparison, author-written saved-data restoration**.

Assumptions: Saved cubic-Hermite trajectory interpolation; point-charge collinearity for exact factor; static periodic force otherwise.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Collinear Maxwell comparison (completed, no EM replay), B1.

Exact saved selectors:
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/closeout_LW_rows/0`, `/closeout_LW_rows/1`, `/closeout_LW_rows/2`, `/closeout_LW_rows/3`, `/closeout_LW_rows/4`, `/closeout_LW_rows/5`, `/closeout_LW_rows/6`, `/closeout_LW_rows/7`, `/closeout_LW_rows/8`, `/closeout_LW_rows/9`, `/closeout_LW_rows/10`, `/closeout_LW_rows/11`, `/closeout_LW_rows/12`, `/closeout_LW_rows/13`, `/closeout_LW_rows/14`, `/closeout_LW_rows/15`, `/closeout_LW_rows/16`, `/closeout_LW_rows/17`, `/closeout_LW_rows/18`, `/closeout_LW_rows/19`, `/closeout_LW_rows/20`, `/closeout_LW_rows/21`, `/closeout_LW_rows/22`, `/closeout_LW_rows/23`, `/closeout_LW_rows/24`, `/closeout_LW_rows/25`, `/closeout_LW_rows/26`, `/closeout_LW_rows/27`, `/closeout_LW_rows/28`, `/closeout_LW_rows/29`, `/closeout_LW_rows/30`, `/closeout_LW_rows/31`
- [charge_light_stage2_em_e1.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e1.json): `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`
- [charge_light_stage2_em_e2.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_em_e2.json): `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`
- [b1_results.json](calculations/b1_results.json): `/rows/62`, `/rows/63`, `/rows/64`, `/rows/65`, `/rows/128`, `/rows/129`, `/rows/130`, `/rows/131`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_summary_closeout.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary_closeout.py), [charge_light_stage2_em_pde.py](evidence/software/stage1_solver/tools/charge_light_stage2_em_pde.py), [b1_saved_data.py](calculations/b1_saved_data.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_summary_closeout_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_closeout_config.json), [charge_light_stage2_em_e1_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e1_config.json), [charge_light_stage2_em_e2_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e2_config.json), [b1_config.json](calculations/b1_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Means t=24..30 differ from old 25..30 window. B1 full-precision means and opposition fractions are now reproduced by calculations/b1_saved_data.py from three frozen JSON inputs. E2 uniform_E is zero; its unchanged image mean is selected directly from the frozen closeout. The analytic self-image estimate is separate. No exact residual closure or scalar cancellation claim.

## C10 — Reversible reference law, conditional twofold optical block, loading, sensitivity and low-frequency damping restriction.

Manuscript: 5.1; Fig.4. **constitutive law, analytic response and saved continuum evaluations**.

Assumptions: Positive rho_U,C,I; zero relaxed static shear; isotropy/face registration; independent phase fluid.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 3. Reversible bulk and the quadratic filter; [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), review notes N2–N4.

Exact saved selectors:
- [charge_light_stage1_bulk.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_bulk.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`
- [charge_light_stage1_discriminators.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_discriminators.json): `/comparisons/4`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage1_bulk.py](evidence/software/stage1_solver/tools/charge_light_stage1_bulk.py), [charge_light_stage2_guided_packet.py](evidence/software/stage1_solver/tools/charge_light_stage2_guided_packet.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage1_bulk_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_bulk_config.json), [charge_light_stage2_guided_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Polarization degeneracy is imposed by the matrix, not empirical splitting. Fixed local damping statement is law/regime specific; no universal superfluid theorem.

## C11 — Sharp pure-phase guide delays, two-resolution approach and energy/flux/boundary controls.

Manuscript: 5.2; Tables2,6; Fig.5. **saved live-reference optical observations**.

Assumptions: Five fixed preparations, midpoint energy/flux, mapped pure-phase cells; fixed continuum integral.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Sharp-interface discretization; Sharp primary results; Final refinement, conservation and boundary comparison.

Exact saved selectors:
- [charge_light_stage2_sharp_summary.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`
- [charge_light_stage2_sharp_uniform.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_uniform.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/219`
- [charge_light_stage2_sharp_thin.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_thin.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/219`
- [charge_light_stage2_sharp_thick.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_thick.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/219`
- [charge_light_stage2_sharp_uniform_refine.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_uniform_refine.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/219`
- [charge_light_stage2_sharp_thin_refine.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_thin_refine.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/219`

Producing source: [charge_light_stage2_guided_sharp.py](evidence/software/stage1_solver/tools/charge_light_stage2_guided_sharp.py), [charge_light_stage2_sharp_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary.py).

Configuration: [charge_light_stage2_sharp_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_uniform_config.json), [charge_light_stage2_sharp_thin_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thin_config.json), [charge_light_stage2_sharp_thick_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thick_config.json), [charge_light_stage2_sharp_uniform_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_uniform_refine_config.json), [charge_light_stage2_sharp_thin_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thin_refine_config.json), [charge_light_stage2_sharp_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary_config.json).

**Limit:** No refined thickening; finite bandwidth and window; joint space/time refinement; numerical null retained. Tiny negative reference flux below error is not resolved reflection. No exact limit or redshift.

## C12 — Local parallel-mixture zero-modulus obstruction and retained failed Cartesian controls.

Manuscript: 5.3; Fig.5. **analytic material obstruction and negative numerical controls**.

Assumptions: Local parallel mixture; same reference law; carrier omega/omega0=.05.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 6. Original Cartesian optical comparisons; review finding B2.

Exact saved selectors:
- [charge_light_stage2_sharp_summary.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary.json): `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/25`, `/rows/26`, `/rows/27`
- [charge_light_stage2_optical_audit.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_optical_audit.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_guided_packet.py](evidence/software/stage1_solver/tools/charge_light_stage2_guided_packet.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py), [charge_light_stage2_optical_audit.py](evidence/software/stage1_solver/tools/charge_light_stage2_optical_audit.py), [charge_light_stage2_sharp_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_guided_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_config.json), [charge_light_stage2_guided_thin_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_config.json), [charge_light_stage2_guided_thick_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thick_config.json), [charge_light_stage2_guided_uniform_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_refine_config.json), [charge_light_stage2_guided_thin_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_refine_config.json), [charge_light_stage2_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_config.json), [charge_light_stage2_sharp_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** f*=399/400 is a zero, not a pole. No single-variable interface ablation isolates causality. No assertion that all smooth interfaces fail. Missing half-input thick arrival retained as null.

## C13 — Four-dimensional hemispherical force balance and tension-supported dimple.

Manuscript: 6.1. **exact identities in specified flow/support law**.

Assumptions: Radial incompressible flux, Bernoulli pressure, declared inner/core boundary and reservoir pressure; linear brane support.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 4. Normal forces, handedness and optical consequences.

Exact saved selectors:
- [charge_light_stage1_balance.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_balance.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage1_balance.py](evidence/software/stage1_solver/tools/charge_light_stage1_balance.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage1_balance_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_balance_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Vanishing far advection does not imply zero thrust. Decaying tension dimple transmits net load to infinity.

## C14 — Brane-wide handedness needed for universal sign; time-even k^3 optical activity differs from Faraday.

Manuscript: 6.2. **conditional symmetry analysis**.

Assumptions: Independently formed pairs; common chiral material order is additional input; optical overlap independent.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 4. Normal forces, handedness and optical consequences; [mouth_free_flux](evidence/software/stage1_solver/reports/mouth_free_flux.md), What selects the sign; Can forming a pair select the sign?.

Exact saved selectors:
- [charge_light_stage1_balance.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_balance.json): `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`, `/rows/43`, `/rows/44`, `/rows/45`, `/rows/46`, `/rows/47`, `/rows/48`, `/rows/49`, `/rows/50`

Producing source: [charge_light_stage1_balance.py](evidence/software/stage1_solver/tools/charge_light_stage1_balance.py).

Configuration: [charge_light_stage1_balance_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_balance_config.json).

**Limit:** Geometry does not choose sign across independent births; no numerical birefringence or microscopic chiral-order mechanism.

## C15 — 101 checks accounted for: 98 compatible plus three intentional negative controls; four parameterized conversion boxes.

Manuscript: 6.3; Table3. **dimensional bookkeeping and imposed scales**.

Assumptions: M,L,T,Q,Theta independent; explicit angular amplitude, face and projection conventions.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Dimensional audit and conversion registry; Pinned box conversion table.

Exact saved selectors:
- [cross_sector_dimensional_audit.json](evidence/research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit.json): `/rows/122`, `/rows/123`, `/rows/124`, `/rows/125`, `/rows/126`, `/rows/127`, `/rows/128`, `/rows/129`, `/rows/130`, `/rows/131`, `/rows/132`, `/rows/133`, `/rows/134`, `/rows/135`, `/rows/136`, `/rows/137`, `/rows/138`, `/rows/139`, `/rows/140`, `/rows/141`, `/rows/142`, `/rows/143`, `/rows/144`, `/rows/145`, `/rows/146`, `/rows/147`, `/rows/148`, `/rows/149`, `/rows/150`, `/rows/151`, `/rows/152`, `/rows/153`, `/rows/154`, `/rows/155`, `/rows/156`, `/rows/157`, `/rows/158`, `/rows/159`, `/rows/160`, `/rows/161`, `/rows/162`, `/rows/163`, `/rows/164`, `/rows/165`, `/rows/166`, `/rows/167`, `/rows/168`, `/rows/169`, `/rows/170`, `/rows/171`, `/rows/172`, `/rows/173`, `/rows/174`, `/rows/175`, `/rows/176`, `/rows/177`, `/rows/178`, `/rows/179`, `/rows/180`, `/rows/181`, `/rows/182`, `/rows/183`, `/rows/184`, `/rows/185`, `/rows/186`, `/rows/187`, `/rows/188`, `/rows/189`, `/rows/190`, `/rows/191`, `/rows/192`, `/rows/193`, `/rows/194`, `/rows/195`, `/rows/196`, `/rows/197`, `/rows/198`, `/rows/199`, `/rows/200`, `/rows/201`, `/rows/202`, `/rows/203`, `/rows/204`, `/rows/205`, `/rows/206`, `/rows/207`, `/rows/208`, `/rows/209`, `/rows/210`, `/rows/211`, `/rows/212`, `/rows/213`, `/rows/214`, `/rows/215`, `/rows/216`, `/rows/217`, `/rows/218`, `/rows/219`, `/rows/220`, `/rows/221`, `/rows/222`, `/rows/223`, `/rows/224`, `/rows/225`, `/rows/227`, `/rows/228`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [cross_sector_dimensional_audit.py](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [cross_sector_dimensional_audit_config.json](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Dimension matching cannot establish factors of two, mode identity, equal speeds or SI calibration; alpha log check trivial, H0/a/q only checked in formula entries.

## C16 — Conditional virial M=E/c^2 and isolated D/M homogeneity; negative-collar hierarchy counterexample.

Manuscript: 7; Tables4,5. **exact reduced-family identities and sampled counterexamples**.

Assumptions: Stationary radius; specified energy homogeneity; equal speeds for M=E/c^2; fixed species radius ratios.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 1. Effective electromagnetic completion and homogeneous support.

Exact saved selectors:
- [charge_light_stage1_em.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_em.json): `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`
- [charge_light_stage1_discriminators.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_discriminators.json): `/comparisons/3`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage1_em.py](evidence/software/stage1_solver/tools/charge_light_stage1_em.py), [charge_light_stage1_summary.py](evidence/software/stage1_solver/tools/charge_light_stage1_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage1_em_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_em_config.json), [charge_light_stage1_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_summary_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Radial, not full shape stability. Bound needs E_neut+E_col>=0; free electric radius and area scaling are separate obligations.

## C17 — EM binding fails scalar drainage sourcing; covariant scalar kappas -1 and no gapless tensor channel.

Manuscript: 7. **negative structural result under the specified completions**.

Assumptions: Specified scalar completion; homogeneous angular-reference block and independent brane/phase sectors.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 1. Effective electromagnetic completion; 3. Reversible bulk and quadratic filter.

Exact saved selectors:
- [charge_light_stage1_em.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_em.json): `/rows/37`
- [charge_light_stage1_bulk.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_bulk.json): `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`, `/rows/43`, `/rows/44`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage1_em.py](evidence/software/stage1_solver/tools/charge_light_stage1_em.py), [charge_light_stage1_bulk.py](evidence/software/stage1_solver/tools/charge_light_stage1_bulk.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage1_em_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_em_config.json), [charge_light_stage1_bulk_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_bulk_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** 15 coordinates count added homogeneous bulk only. Gapped local helicity2 is not a propagating graviton; elasticity duality adds no DOF. G1–G3 remain open for Paper3.

## C18 — Paper1 scalar comparison and all explicit non-claims.

Manuscript: 1,4.3,7,8. **scope of models, not an experimental exclusion**.

Assumptions: Read-only frozen companion manuscript; separate scalar and transverse Maxwell sectors.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Pinned box conversion table; Final refinement, conservation and boundary comparison.

Exact saved selectors:

Producing source: .

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Companion context: evidence/research/papers/gliding_mouth_0pn/manuscript.tex and AUTHOR_REPORT.md. No photon quantum, spin, autonomous throat, clock redshift, common microaction or gravitational completion is established.
