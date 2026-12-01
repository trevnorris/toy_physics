# Claim-to-evidence map

All paths below are package-relative. JSON pointers are exact; the companion `CLAIM_EVIDENCE.json` enumerates each selected row, including its predicate. Numerical literals and windows are in `NUMBER_PROVENANCE.json` and `figures/FIGURE_DATA.json`. Original sources/configurations are frozen and hashed in `SOURCE_MANIFEST.json`. Author-written calculations are separate and pin their own inputs, sources and results; see `calculations/README.md` and `OPTION_B_MANIFEST.json`. The post-baseline controls are not yet independently reviewed. Build/figure/validation commands read stored outputs and do not execute physics or CAS; explicitly documented research-control commands are separate.

The recorded baseline review and the new manuscript validation have different scopes; see `REVIEW_STATUS.md`. A source hash proves identity, not scientific correctness.

## C01 — Registered angular springs support a curl continuum and a conditional bare speed.

Manuscript: sec:architecture; eq:latticespeed, eq:normalization; fig:dependencies. **constitutive input and analytic reduction**.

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

Manuscript: sec:architecture. **conditional analytic certificate, retained failed control**.

Assumptions: q=n q0 and collar attachment supplied; fixed material parameters and allowed-field bounds.

Reports: [mouth_free_flux](evidence/software/stage1_solver/reports/mouth_free_flux.md), What happened at the original parameters; A comparison over all admissible fields; What selects the sign.

Exact saved selectors:
- [mouth_free_flux.json](evidence/research/pde_ledger_v3/_measurements/mouth_free_flux.json): `/runs/mouth_flux_bound02`, `/runs/mouth_flux_free_cert01`, `/runs/mouth_flux_patch_sympy01`, `/runs/mouth_flux_ritz01`, `/local_review`

Producing source: [mouth_flux_relaxation_bound.py](evidence/software/stage1_solver/tools/mouth_flux_relaxation_bound.py), [mouth_flux_free_certificate.py](evidence/software/stage1_solver/tools/mouth_flux_free_certificate.py), [mouth_flux_patch_trials.py](evidence/software/stage1_solver/tools/mouth_flux_patch_trials.py), [mouth_flux_ritz.py](evidence/software/stage1_solver/tools/mouth_flux_ritz.py).

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Parameters are in these scripts and selected_stdout, not separate config files. Does not derive q0, sector transitions or draining-mouth attachment. An attained upper bound is not a global ordering proof.

## C03 — Prepared contacts and moving mirrors transfer angular radiation, without autonomous throat dynamics.

Manuscript: sec:architecture. **prescribed source/contact tests**.

Assumptions: Externally specified contact and mouth trajectories.

Reports: [optical_matter_and_bulk](evidence/software/stage1_solver/reports/optical_matter_and_bulk.md), Emission and detection in the same neutral resting medium; [moving_mirror_mouths](evidence/software/stage1_solver/reports/moving_mirror_mouths.md), full report.

Exact saved selectors:
- [moving_mirror_mouths.json](evidence/research/pde_ledger_v3/_measurements/moving_mirror_mouths.json): `/runs/mouth_pair_contact_motion01`, `/runs/mouth_pair_outgoing_work`, `/runs/mouth_translation_load01`, `/independent_local_reviews`

Producing source: [mouth_pair_contact_motion.py](evidence/software/stage1_solver/tools/mouth_pair_contact_motion.py), [mouth_pair_outgoing_work.wl](evidence/software/stage1_solver/tools/mouth_pair_outgoing_work.wl), [mouth_translation_load.py](evidence/software/stage1_solver/tools/mouth_translation_load.py).

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Hardware reaction and common microscopic attachment remain open. Internal script parameters are the preparation.

## C04 — History-sheet Maxwell equations, endpoint-completed Lorentz force and restricted relabeling.

Manuscript: sec:dual; eq:dual, eq:variation, eq:lorentz. **exact identities within stipulated law**.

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

Manuscript: sec:transport; fig:transport. **numerical observation plus linear null-forcing interpretation**.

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

Manuscript: sec:transport; app:numerics; tab:nullsplit. **exact identity and controlled measurements**.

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

Manuscript: sec:em; app:numerics; tab:runs; fig:causal. **measured dynamics and analytic comparators**.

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

**Limit:** Open self-mass/Darwin are diagnostics. 4/3 inertia is historical, not novel. The frozen seven-run subset has no box sequence; C20–C21 separately cover the post-baseline controls; images, neutralizer, fixed widths and finite windows remain.

## C08 — Energy, non-double-counted Poynting momentum, Gauss and Wparallel diagnostics.

Manuscript: sec:em; app:numerics; eq:budgets. **sampled numerical conservation**.

Assumptions: All W/H components retained; same Gaussian in current and force; discrete spectral/RK4 implementation.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 3. Live EM implementation; 5. Measured electromagnetic comparisons.

Exact saved selectors:
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/16`, `/rows/17`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_em_pde.py](evidence/software/stage1_solver/tools/charge_light_stage2_em_pde.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_em_e1_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e1_config.json), [charge_light_stage2_em_e2_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e2_config.json), [charge_light_stage2_em_e3_parallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_parallel_config.json), [charge_light_stage2_em_e3_antiparallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_antiparallel_config.json), [charge_light_stage2_em_e3_turnon_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_turnon_config.json), [charge_light_stage2_em_e4_grid_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_grid_config.json), [charge_light_stage2_em_e4_dt_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_dt_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Extrema over saved samples, not bounds between samples. No assigned EM self mass; Gaussian support is not a microscopic charged throat.

## C09 — Exact open collinear LW factor applied approximately to saved periodic comparator; retained alternatives and uniform-field omission.

Manuscript: app:LW; eq:LW. **analytic premise, saved-data comparison, author-written saved-data restoration**.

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

Manuscript: sec:optics; fig:bulk. **constitutive law, analytic response and saved continuum evaluations**.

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

Manuscript: sec:sharp; app:opticalbudget; tab:optbudget. **saved live-reference optical observations**.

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

**Limit:** No refined thickening; finite bandwidth and window; joint space/time refinement; numerical null retained. Tiny negative reference flux below error is not resolved reflection. No exact limit or redshift. C23 separately adds the third mesh; the frozen five-run claim remains a two-resolution observation.

## C12 — Local parallel-mixture zero-modulus obstruction and retained failed Cartesian controls.

Manuscript: sec:interface. **analytic material obstruction and negative numerical controls**.

Assumptions: Local parallel mixture; same reference law; carrier omega/omega0=.05.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), 6. Original Cartesian optical comparisons; review finding B2.

Exact saved selectors:
- [charge_light_stage2_sharp_summary.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_sharp_summary.json): `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`
- [charge_light_stage2_summary_closeout.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_summary_closeout.json): `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/25`, `/rows/26`, `/rows/27`
- [charge_light_stage2_optical_audit.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage2_optical_audit.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage2_guided_packet.py](evidence/software/stage1_solver/tools/charge_light_stage2_guided_packet.py), [charge_light_stage2_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_summary.py), [charge_light_stage2_optical_audit.py](evidence/software/stage1_solver/tools/charge_light_stage2_optical_audit.py), [charge_light_stage2_sharp_summary.py](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage2_guided_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_config.json), [charge_light_stage2_guided_thin_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_config.json), [charge_light_stage2_guided_thick_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thick_config.json), [charge_light_stage2_guided_uniform_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_refine_config.json), [charge_light_stage2_guided_thin_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_refine_config.json), [charge_light_stage2_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_config.json), [charge_light_stage2_sharp_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** f*=399/400 is a zero, not a pole. The frozen controls vary several implementation choices; C22 separately supplies a fixed-stencil width control. No assertion that all smooth interfaces fail. Missing half-input thick arrival retained as null.

## C13 — Four-dimensional hemispherical force balance and tension-supported dimple.

Manuscript: sec:geometry; eq:CV. **exact identities in specified flow/support law**.

Assumptions: Radial incompressible flux, Bernoulli pressure, declared inner/core boundary and reservoir pressure; linear brane support.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 4. Normal forces, handedness and optical consequences.

Exact saved selectors:
- [charge_light_stage1_balance.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_balance.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [charge_light_stage1_balance.py](evidence/software/stage1_solver/tools/charge_light_stage1_balance.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [charge_light_stage1_balance_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_balance_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Vanishing far advection does not imply zero thrust. Decaying tension dimple transmits net load to infinity.

## C14 — Brane-wide handedness needed for universal sign; time-even k^3 optical activity differs from Faraday.

Manuscript: sec:geometry; sec:targets. **conditional symmetry analysis**.

Assumptions: Independently formed pairs; common chiral material order is additional input; optical overlap independent.

Reports: [charge_light_stage1_methods](evidence/software/stage1_solver/reports/charge_light_stage1_methods.md), 4. Normal forces, handedness and optical consequences; [mouth_free_flux](evidence/software/stage1_solver/reports/mouth_free_flux.md), What selects the sign; Can forming a pair select the sign?.

Exact saved selectors:
- [charge_light_stage1_balance.json](evidence/research/pde_ledger_v3/_measurements/charge_light_stage1_balance.json): `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`, `/rows/43`, `/rows/44`, `/rows/45`, `/rows/46`, `/rows/47`, `/rows/48`, `/rows/49`, `/rows/50`

Producing source: [charge_light_stage1_balance.py](evidence/software/stage1_solver/tools/charge_light_stage1_balance.py).

Configuration: [charge_light_stage1_balance_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_balance_config.json).

**Limit:** Geometry does not choose sign across independent births; no numerical birefringence or microscopic chiral-order mechanism.

## C15 — 98 compatible dimensional checks and three intentional negative controls, with four parameterized conversion boxes.

Manuscript: sec:units; tab:units. **dimensional bookkeeping and imposed scales**.

Assumptions: M,L,T,Q,Theta independent; explicit angular amplitude, face and projection conventions.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Dimensional audit and conversion registry; Pinned box conversion table.

Exact saved selectors:
- [cross_sector_dimensional_audit.json](evidence/research/pde_ledger_v3/_measurements/cross_sector_dimensional_audit.json): `/rows/122`, `/rows/123`, `/rows/124`, `/rows/125`, `/rows/126`, `/rows/127`, `/rows/128`, `/rows/129`, `/rows/130`, `/rows/131`, `/rows/132`, `/rows/133`, `/rows/134`, `/rows/135`, `/rows/136`, `/rows/137`, `/rows/138`, `/rows/139`, `/rows/140`, `/rows/141`, `/rows/142`, `/rows/143`, `/rows/144`, `/rows/145`, `/rows/146`, `/rows/147`, `/rows/148`, `/rows/149`, `/rows/150`, `/rows/151`, `/rows/152`, `/rows/153`, `/rows/154`, `/rows/155`, `/rows/156`, `/rows/157`, `/rows/158`, `/rows/159`, `/rows/160`, `/rows/161`, `/rows/162`, `/rows/163`, `/rows/164`, `/rows/165`, `/rows/166`, `/rows/167`, `/rows/168`, `/rows/169`, `/rows/170`, `/rows/171`, `/rows/172`, `/rows/173`, `/rows/174`, `/rows/175`, `/rows/176`, `/rows/177`, `/rows/178`, `/rows/179`, `/rows/180`, `/rows/181`, `/rows/182`, `/rows/183`, `/rows/184`, `/rows/185`, `/rows/186`, `/rows/187`, `/rows/188`, `/rows/189`, `/rows/190`, `/rows/191`, `/rows/192`, `/rows/193`, `/rows/194`, `/rows/195`, `/rows/196`, `/rows/197`, `/rows/198`, `/rows/199`, `/rows/200`, `/rows/201`, `/rows/202`, `/rows/203`, `/rows/204`, `/rows/205`, `/rows/206`, `/rows/207`, `/rows/208`, `/rows/209`, `/rows/210`, `/rows/211`, `/rows/212`, `/rows/213`, `/rows/214`, `/rows/215`, `/rows/216`, `/rows/217`, `/rows/218`, `/rows/219`, `/rows/220`, `/rows/221`, `/rows/222`, `/rows/223`, `/rows/224`, `/rows/225`, `/rows/227`, `/rows/228`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Producing source: [cross_sector_dimensional_audit.py](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [cross_sector_dimensional_audit_config.json](evidence/software/stage1_solver/tools/cross_sector_dimensional_audit_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Dimension matching cannot establish factors of two, mode identity, equal speeds or SI calibration; alpha log check trivial, H0/a/q only checked in formula entries.

## C16 — Conditional virial M=E/c^2 and isolated D/M homogeneity; negative-collar hierarchy counterexample.

Manuscript: sec:gravity; eq:virial, eq:virialmass, eq:laue. **exact reduced-family identities and sampled counterexamples**.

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

Manuscript: sec:gravity; tab:modes, tab:obligations. **negative structural result under the specified completions**.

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

Manuscript: sec:architecture; sec:em; sec:gravity. **scope of models, not an experimental exclusion**.

Assumptions: Read-only frozen companion manuscript; separate scalar and transverse Maxwell sectors.

Reports: [charge_light_stage2_methods](evidence/software/stage1_solver/reports/charge_light_stage2_methods.md), Pinned box conversion table; Final refinement, conservation and boundary comparison.

Exact saved selectors:

Producing source: .

Configuration: Embedded script constants / manifest command; no separate configuration asserted..

**Limit:** Companion context: evidence/research/papers/gliding_mouth_0pn/manuscript.tex and AUTHOR_REPORT.md. No photon quantum, spin, autonomous throat, clock redshift, common microaction or gravitational completion is established.

## C19 — Closed-form loaded speed, bulk energy fraction, weak-loss energy decay, quadratic dispersion and a delocalized Love control.

Manuscript: sec:optics; eq:guideclosed, eq:HF, eq:damping, eq:dispersion. **analytic identities, high-precision arithmetic and one scalar dispersion root**.

Assumptions: Symmetric pure-phase fundamental branch; declared positive coefficients; joint r<<1 and gamma_b/(I_b omega)<<1. Added chi_B static-gradient term for the separate Love control.

Reports: [FORMULAE](calculations/option_b/analytics/FORMULAE.md), Guide definitions and expansion; Static-gradient Love control.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/analytics/analytic_results.json): `/values/guide_v0`, `/values/guide_alpha_H`, `/values/guide_bulk_decay_length`, `/values/guide_omega0`, `/values/guide_group_quadratic_coefficient`, `/values/guide_damping_loss_coefficient`, `/values/guide_damping_g_bound_at_r1e4`, `/values/Love_beta`, `/values/Love_root_traction_residual`, `/values/Love_amplitude_decay_length`, `/values/Love_wavelength`, `/values/Love_decay_length_in_wavelengths`, `/values/Love_phase_speed`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C10.

Producing source: [analytic_reductions.py](calculations/option_b/analytics/analytic_reductions.py), [run_verification.py](calculations/run_verification.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/analytics/analytic_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** alpha_H=f_b is the low-frequency limit, not an exact finite-frequency equality. Fixed nonzero damping eventually leaves the weak-loss expansion. Love branch requires chi_B/rho_b>C/rho_s; this root is not pulse evolution or a calibrated medium.

## C20 — An independent standard-Maxwell E,B spectral implementation is compared directly with frozen dual-action trajectories on the same torus.

Manuscript: sec:em; eq:standardmaxwell; tab:maxwellcheck. **new post-baseline numerical implementation control**.

Assumptions: Identical E1/E2 profiles, support masses, torus, sample times and RK4 discretization; current and Lorentz force use the same q; harmonic electric mode evolved directly.

Reports: [SELECTORS](calculations/option_b/em/SELECTORS.md), Direct frozen-dual cross-check; Conservation and harmonic-sector diagnostics.

Exact saved selectors:
- [e1_L64_results.json](calculations/option_b/em/e1_L64_results.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`
- [e2_L64_results.json](calculations/option_b/em/e2_L64_results.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`
- [e1_L96_results.json](calculations/option_b/em/e1_L96_results.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`
- [e1_L128_results.json](calculations/option_b/em/e1_L128_results.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`
- [EXECUTION_STATUS.json](calculations/option_b/em/EXECUTION_STATUS.json): `/records`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C04, C07, C08.

Producing source: [build_execution_status.py](calculations/option_b/em/build_execution_status.py), [em_maxwell_crosscheck.py](calculations/option_b/em_maxwell_crosscheck.py).

Configuration: [e1_L128_config.json](calculations/option_b/em/e1_L128_config.json), [e1_L64_config.json](calculations/option_b/em/e1_L64_config.json), [e1_L96_config.json](calculations/option_b/em/e1_L96_config.json), [e2_L64_config.json](calculations/option_b/em/e2_L64_config.json), [execution_status_config.json](calculations/option_b/em/execution_status_config.json).

**Limit:** Common-time body/force observables are compared; unavailable frozen full-field arrays are not compared. This verifies implementation of stipulated Maxwell--Lorentz theory, not its material origin. Stored completion markers and runtime metadata disposition are documented separately.

## C21 — Box variation separates the exactly retained harmonic-field identity from approximate open-point and static-image comparators.

Manuscript: sec:em; eq:torus; fig:maxwell; app:LW. **new box controls plus stored-trajectory reduction**.

Assumptions: L=64,96,128; N=95,143,191 at nearly matched spacing, fixed physical profiles/separation and t_end=30. Cubic-Hermite stored trajectories and bracketed collinear retarded-time roots are diagnostics only.

Reports: [SELECTORS](calculations/option_b/em/SELECTORS.md), Box-size and point-charge diagnostics.

Exact saved selectors:
- [summary_results.json](calculations/option_b/em/summary_results.json): `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/6`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`, `/rows/43`, `/rows/44`, `/rows/45`, `/rows/46`, `/rows/47`, `/rows/48`, `/rows/49`, `/rows/50`, `/rows/51`, `/rows/52`, `/rows/53`, `/rows/54`, `/rows/55`, `/rows/57`, `/rows/58`, `/rows/59`, `/rows/60`, `/rows/61`, `/rows/62`, `/rows/63`, `/rows/64`, `/rows/65`, `/rows/66`, `/rows/67`, `/rows/68`, `/rows/69`, `/rows/70`, `/rows/71`, `/rows/72`, `/rows/73`, `/rows/74`, `/rows/76`, `/rows/77`, `/rows/78`, `/rows/79`, `/rows/80`, `/rows/81`, `/rows/82`, `/rows/83`, `/rows/84`, `/rows/85`, `/rows/86`, `/rows/87`, `/rows/88`, `/rows/89`, `/rows/90`, `/rows/91`, `/rows/92`, `/rows/93`, `/rows/94`, `/rows/95`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C09.

Producing source: [summarize_em.py](calculations/option_b/em/summarize_em.py), [em_maxwell_crosscheck.py](calculations/option_b/em_maxwell_crosscheck.py).

Configuration: [e1_L128_config.json](calculations/option_b/em/e1_L128_config.json), [e1_L64_config.json](calculations/option_b/em/e1_L64_config.json), [e1_L96_config.json](calculations/option_b/em/e1_L96_config.json), [e2_L64_config.json](calculations/option_b/em/e2_L64_config.json), [summary_config.json](calculations/option_b/em/summary_config.json).

**Limit:** E0 has explicit inverse-volume dependence at fixed dipole displacement; the freely evolving dipole varies with L. Two-point exponents are descriptive. Point-charge, nonrelativistic dressed-mass and static-image diagnostics need not close a finite Gaussian self-force residual.

## C22 — A fixed Cartesian stencil and midpoint bookkeeping isolate the width of a local parallel-mixture interface, preserving absent half arrivals and directional crossing data.

Manuscript: sec:interface; eq:mixture, eq:critical; fig:widths; tab:widths. **new one-parameter numerical control and conditional local analytic obstruction**.

Assumptions: One grid and timestep, exactly averaged quintic physical layer, matching width-specific uniform controls. Same packet and common finite window. Real local lossless scalar modulus for the IVT statement.

Reports: [README](calculations/option_b/optics/README.md), Fixed-stencil interface-width sequence; [FORMULAE](calculations/option_b/analytics/FORMULAE.md), Static-gradient Love control and critical layers.

Exact saved selectors:
- [summary_results.json](calculations/option_b/optics/summary_results.json): `/width_pairs`, `/runs/width_32_uniform`, `/runs/width_32_thin`, `/runs/width_16_uniform`, `/runs/width_16_thin`, `/runs/width_8_uniform`, `/runs/width_8_thin`, `/runs/width_4_uniform`, `/runs/width_4_thin`, `/runs/width_0_uniform`, `/runs/width_0_thin`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C10, C12.

Producing source: [graded_width_sweep.py](calculations/option_b/graded_width_sweep.py), [summarize_optics.py](calculations/option_b/optics/summarize_optics.py), [run_verification.py](calculations/run_verification.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [width_0_thin.json](calculations/option_b/optics/configs/width_0_thin.json), [width_0_uniform.json](calculations/option_b/optics/configs/width_0_uniform.json), [width_16_thin.json](calculations/option_b/optics/configs/width_16_thin.json), [width_16_uniform.json](calculations/option_b/optics/configs/width_16_uniform.json), [width_32_thin.json](calculations/option_b/optics/configs/width_32_thin.json), [width_32_uniform.json](calculations/option_b/optics/configs/width_32_uniform.json), [width_4_thin.json](calculations/option_b/optics/configs/width_4_thin.json), [width_4_uniform.json](calculations/option_b/optics/configs/width_4_uniform.json), [width_8_thin.json](calculations/option_b/optics/configs/width_8_thin.json), [width_8_uniform.json](calculations/option_b/optics/configs/width_8_uniform.json), [summary_config.json](calculations/option_b/optics/summary_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** Width zero still leaves mixed cut cells; it is not the pure-phase fitted grid. A coefficient zero or pole is not by itself a field-singularity theorem: logarithmic behavior requires a simple normal-principal zero and nonzero local normal flux. Conditional received-flux means are not invented half-input delays.

## C23 — The added coarse sharp runs form a three-mesh speed and delay sequence with observed joint-refinement orders and Richardson estimators.

Manuscript: sec:sharp; eq:richardson; tab:delay; fig:guide. **new coarse evolutions combined with four frozen trajectories; saved-output estimator**.

Assumptions: Uniform/thin pairs on (768,121,120), (1536,241,60), (3072,481,30), with one physical packet/window and fixed continuum comparator.

Reports: [README](calculations/option_b/optics/README.md), Third fitted-sharp mesh; Frequency-specific crossing diagnostics.

Exact saved selectors:
- [summary_results.json](calculations/option_b/optics/summary_results.json): `/three_mesh`, `/runs/sharp_coarse_uniform`, `/runs/sharp_coarse_thin`, `/runs/sharp_primary_uniform`, `/runs/sharp_primary_thin`, `/runs/sharp_refined_uniform`, `/runs/sharp_refined_thin`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C11.

Producing source: [sharp_solver_archived.py](calculations/option_b/optics/sharp_solver_archived.py), [summarize_optics.py](calculations/option_b/optics/summarize_optics.py), [sharp_coarse_control.py](calculations/option_b/sharp_coarse_control.py).

Configuration: [sharp_coarse_thin.json](calculations/option_b/optics/configs/sharp_coarse_thin.json), [sharp_coarse_uniform.json](calculations/option_b/optics/configs/sharp_coarse_uniform.json), [summary_config.json](calculations/option_b/optics/summary_config.json).

**Limit:** Three-level leading-error estimates assume a suitable expansion and are not an exact continuum limit. The center-frequency group speed estimates spatial eigenvalue-discretization error; arrivals combine spatial and timestep changes. A threshold timing observable may have different order from conditional flux mean; finite bandwidth/window, joint space/time changes and fitted-cell geometry remain.

## C24 — External observations provide illustrative conditional targets for EM-binding universality, speed locking, dispersion, loss, thickness response, chirality and hierarchy.

Manuscript: sec:targets; eq:PPN; tab:targets. **published measurements plus explicitly uncalibrated analytic conversions**.

Assumptions: Identify classical fields with observed photons/gravity and import standard constants, E=hbar omega and PPN optics only for the comparison. PtTi Coulomb fraction difference and H_cosm transparency criterion are imposed estimates.

Reports: [LITERATURE](LITERATURE.md), Major-revision additions: primary texts and observational conventions; [FORMULAE](calculations/option_b/analytics/FORMULAE.md), Electromagnetic and gravity conversions.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/analytics/analytic_results.json): `/values/MICROSCOPE_quadrature_uncertainty`, `/values/WEP_EM_coupling_sensitivity`, `/values/WEP_order_one_deficit_in_sensitivity_units`, `/values/LHAASO_reference_energy_lower_GeV`, `/values/LHAASO_reference_omega_lower_per_second`, `/values/transparency_damping_upper_per_second`, `/values/reference_quality_factor_lower`, `/values/PPN_GR_thickness_coefficient`, `/values/electron_electric_gravity_force_ratio`, `/values/proton_electric_gravity_force_ratio`, `/values/MICROSCOPE_eta_central`, `/values/MICROSCOPE_sigma_stat`, `/values/MICROSCOPE_sigma_syst`, `/values/illustrative_PtTi_Coulomb_fraction_difference`, `/values/LHAASO_subluminal_EQG2_GeV`, `/values/illustrative_H_cosm_per_second`, `/values/GW170817_lower_fraction`, `/values/GW170817_upper_fraction`, `/values/Cassini_gamma_minus_one`, `/values/Cassini_gamma_uncertainty`, `/values/Toma_xi_upper_example`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C14, C16, C17.

Primary sources: [MICROSCOPE](https://arxiv.org/html/2209.15487v1), [GW170817](https://arxiv.org/pdf/1710.05834), [LHAASO2024](https://arxiv.org/html/2402.06009v2), [Cassini](https://iris.uniroma1.it/handle/11573/17862), [Toma2012](https://arxiv.org/pdf/1208.5288), [CODATA2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt).

Producing source: [analytic_reductions.py](calculations/option_b/analytics/analytic_reductions.py), [run_verification.py](calculations/run_verification.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/analytics/analytic_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** MICROSCOPE quadrature is an uncertainty scale, not a confidence upper bound. LHAASO is the 2024 subluminal 95-percent bound with emission assumptions. Gamma<=H_cosm is an illustrative optical-depth condition, not universal observed opacity. Chiral overlap remains independent; no PDE quantization or physical unit calibration.

## C25 — Frozen diagnostic reductions expose longitudinal/corner/harmonic null components, the full attachment budget and pre-crossing magnetic floors.

Manuscript: sec:transport; sec:em; app:numerics; tab:nullsplit. **new selection/reduction of frozen data only**.

Assumptions: Frozen null projections and sampled turn-on forces; both bodies, integer-time windows. No PDE evolution or filtering of inconvenient controls.

Reports: [FORMULAE](calculations/option_b/analytics/FORMULAE.md), Electromagnetic and gravity conversions.

Exact saved selectors:
- [frozen_diagnostics_results.json](calculations/option_b/frozen_diagnostics_results.json): `/rows/0`, `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C05, C06, C07.

Producing source: [frozen_diagnostics.py](calculations/option_b/frozen_diagnostics.py).

Configuration: [frozen_diagnostics_config.json](calculations/option_b/frozen_diagnostics_config.json).

**Limit:** Projected bare-null energy is not resolved by subtracting total energies when the total budget error is larger. Nonuniform longitudinal angular velocity has magnetic divergence; corner modes are internal. Gaussian tails are noncompact and maxima apply only to stored sample times.

## C26 — Open Gaussian electrostatic energy gives the initially undressed acceleration ratios under the imposed support-mass prescription.

Manuscript: sec:em; eq:em_mass. **analytic benchmark on declared E1/E2 configurations**.

Assumptions: Gaussian standard deviation sigma and the same charge in source and force; open-space 4/3 stress-inertia diagnostic.

Reports: [FORMULAE](calculations/option_b/analytics/FORMULAE.md), Electromagnetic and gravity conversions.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/analytics/analytic_results.json): `/values/E1_body1_Gaussian_EE`, `/values/E1_body1_initial_acceleration_ratio`, `/values/E1_body2_Gaussian_EE`, `/values/E1_body2_initial_acceleration_ratio`, `/values/E2_body1_Gaussian_EE`, `/values/E2_body1_initial_acceleration_ratio`, `/values/E2_body2_Gaussian_EE`, `/values/E2_body2_initial_acceleration_ratio`
- [verification_summary.json](calculations/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C07.

Producing source: [analytic_reductions.py](calculations/option_b/analytics/analytic_reductions.py), [run_verification.py](calculations/run_verification.py), [verify_sympy.py](calculations/verify_sympy.py), [verify_wolfram.wl](calculations/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/analytics/analytic_config.json), [verification_config.json](calculations/verification_config.json).

**Limit:** These formulas do not make the prescribed Gaussian support an autonomous charged throat or determine its covariant support stresses.

## C28 — The stipulated scalar slab admits a simple-normal-zero causal connection formula and a sharp-branch power-normalized thin-layer benchmark; the shared-pole bounded field retains logarithmic traction.

Manuscript: sec:interface; eq:critical; app:critical. **new conditional analytic derivation and separately constructed paired algebra**.

Assumptions: Harmonic exp(i k x-i omega t), passive M=a y-i eta limit eta->0+, nonzero local traction, isolated unperturbed sharp branch with positive guided power. Same pole in both principal moduli for the pole expansion.

Reports: [FORMULAE](calculations/option_b/pass4/analytics/FORMULAE.md), Simple normal zero and conditional thin-layer attenuation; Shared pole; [RESULTS](calculations/option_b/pass4/analytics/RESULTS.md), Slab-specific critical-layer benchmark.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/pass4/analytics/analytic_results.json): `/values/sharp_omega`, `/values/sharp_k`, `/values/sharp_q`, `/values/sharp_beta`, `/values/sharp_normal_traction`, `/values/sharp_guided_power`, `/values/sharp_line_energy`, `/values/sharp_energy_velocity`, `/values/sharp_dispersion_residual`, `/values/sharp_virial_energy_residual`, `/values/critical_profile_s`, `/values/critical_profile_derivative`, `/values/width_4_throughput_log`, `/values/width_4_conditional_alpha_distance`, `/values/width_4_conditional_alpha`, `/values/width_8_throughput_log`, `/values/width_8_conditional_alpha_distance`, `/values/width_8_conditional_alpha`, `/values/width_16_throughput_log`, `/values/width_16_conditional_alpha_distance`, `/values/width_16_conditional_alpha`, `/values/width_32_throughput_log`, `/values/width_32_conditional_alpha_distance`, `/values/width_32_conditional_alpha`, `/critical_layer_comparison`
- [verification_summary.json](calculations/option_b/pass4/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C10, C12, C22.

Primary sources: [Sakurai1991](https://link.springer.com/article/10.1007/BF00149888), [Ruderman2002](https://eprints.whiterose.ac.uk/id/eprint/1657/1/rudermanm4.pdf), [Toma2012](https://arxiv.org/pdf/1208.5288).

Producing source: [analytic_reductions.py](calculations/option_b/pass4/analytics/analytic_reductions.py), [run_verification.py](calculations/option_b/pass4/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass4/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass4/analytics/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/pass4/analytics/analytic_config.json), [verification_config.json](calculations/option_b/pass4/analytics/verification_config.json).

**Limit:** No MHD cylindrical coefficient is imported. The finite conservative Cartesian throughput is not measured damping; small ell/H, beta ell and branch isolation remain necessary. Bounded displacement at a shared pole does not alone imply relative (k ell)^2 absorption suppression.

## C29 — Instrumented attachment protocols resolve open and mismatch bare-null excitation predominantly into the longitudinal component and distinguish it from corner, harmonic and full-state divergence diagnostics.

Manuscript: sec:transport; fig:transport; tab:nullsplit; app:numerics. **new post-baseline instrumented evolutions, not stored-state reductions**.

Assumptions: Exact original dynamics with the Stage 2 mass-weighted Fourier projector added diagnostically; C uses the refined mismatch preparation. Trapezoidal post-drive sampled means and direct non-subtractive norms are retained.

Reports: [RESULTS](calculations/option_b/pass4/attachment/RESULTS.md), Preparation and exact selectors; Magnetic-field identification remains restricted; Budgets and historical comparison; [SOURCE_AUDIT](calculations/option_b/pass4/attachment/SOURCE_AUDIT.md), Source audit.

Exact saved selectors:
- [A_open_transfer_results.json](calculations/option_b/pass4/attachment/A_open_transfer_results.json): `/rows/0`, `/rows/2`, `/rows/108`, `/rows/109`, `/rows/110`, `/rows/111`
- [B_closed_loop_results.json](calculations/option_b/pass4/attachment/B_closed_loop_results.json): `/rows/0`, `/rows/1`, `/rows/107`, `/rows/108`, `/rows/109`, `/rows/110`
- [C_mismatch_01_results.json](calculations/option_b/pass4/attachment/C_mismatch_01_results.json): `/rows/0`, `/rows/1`, `/rows/107`, `/rows/108`, `/rows/109`, `/rows/110`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C05, C06.

Producing source: [attachment_null_split.py](calculations/option_b/pass4/attachment/attachment_null_split.py), [charge_light_stage1_lattice.py](evidence/software/stage1_solver/tools/charge_light_stage1_lattice.py), [charge_light_stage2_monopole.py](evidence/software/stage1_solver/tools/charge_light_stage2_monopole.py), [mouth_torsion_power.py](evidence/software/stage1_solver/tools/mouth_torsion_power.py).

Configuration: [A_open_transfer_config.json](calculations/option_b/pass4/attachment/A_open_transfer_config.json), [B_closed_loop_config.json](calculations/option_b/pass4/attachment/B_closed_loop_config.json), [C_mismatch_01_config.json](calculations/option_b/pass4/attachment/C_mismatch_01_config.json), [charge_light_stage1_lattice_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_config.json), [charge_light_stage1_lattice_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_refine_config.json), [charge_light_stage1_lattice_remaining_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_remaining_config.json).

**Limit:** A remains attached, so all its null energy cannot be labeled permanent free drift. B null components are at roundoff although its full raw edge divergence is not. The continuum Maxwell map is not established for every full-lattice finite-wavevector velocity; no projection changes the dynamics. New C null energy is smaller than its full-system work budget.

## C30 — Width-dependent uniform launch modes and finite-time energy destinations explain why reduced detector throughput does not establish absorption or upstream trapping.

Manuscript: sec:interface; fig:widths; tab:widths; app:opticalbudget. **new normal-eigenmode diagnostics and exact-midpoint modal reconstruction; subsequent stored-profile reduction**.

Assumptions: The original averaged Cartesian stencil and selected normal branch at each packet wavenumber; complete finite-dimensional carrier census; original recorded times. Critical bands exclude pure phases and explicitly include adjacent U kinetic energy.

Reports: [RESULTS](calculations/option_b/pass4/optics/RESULTS.md), Uniform transport is slow, not established absorption; Transition-band energy is transported, not accumulated globally; Comparison with the original two-dimensional integration; [FEASIBILITY](calculations/option_b/pass4/optics/FEASIBILITY.md), Face-alignment feasibility.

Exact saved selectors:
- [modal_uniform_results.json](calculations/option_b/pass4/optics/results/modal_uniform_results.json): `/cases`
- [modal_profile_summary.json](calculations/option_b/pass4/optics/results/modal_profile_summary.json): `/cases`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C22.

Producing source: [modal_uniform.py](calculations/option_b/pass4/optics/modal_uniform.py), [optics_diagnostics.py](calculations/option_b/pass4/optics/optics_diagnostics.py), [reduce_modal_profiles.py](calculations/option_b/pass4/optics/reduce_modal_profiles.py).

Configuration: [modal_uniform.json](calculations/option_b/pass4/optics/configs/modal_uniform.json).

**Limit:** Uniform translation invariance prevents transfer into unlaunched normal branches. Global critical-band content is constant while regional partitions move. Empty mesh bands are unresolved sampling, not a continuum zero. Strict region boundaries omit boundary nodes, and right-of-center is not past the detector. No binary pure-phase law is silently substituted.

## C31 — Actual launched packet energy weights define separate semidiscrete- and midpoint-frequency continuum delay references.

Manuscript: sec:sharp; tab:delay; fig:guide; app:opticalbudget. **new scalar-dispersion quadrature and modal-weight reconstruction, not pulse evolution**.

Assumptions: Same pure-phase continuum guide law and physical ray path; actual packet mass norms and Gaussian amplitudes; complete-window lossless adiabatic reflection-free comparator.

Reports: [RESULTS](calculations/option_b/pass4/optics/RESULTS.md), Actual-packet continuum delay references.

Exact saved selectors:
- [packet_spectral_reference.json](calculations/option_b/pass4/optics/results/packet_spectral_reference.json): `/cases`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C10, C11, C23.

Producing source: [optics_diagnostics.py](calculations/option_b/pass4/optics/optics_diagnostics.py), [packet_spectral_reference.py](calculations/option_b/pass4/optics/packet_spectral_reference.py).

Configuration: [packet_spectral_reference.json](calculations/option_b/pass4/optics/configs/packet_spectral_reference.json).

**Limit:** The spectral reference is conditional and does not force residual closure. Reflection, nonadiabaticity, finite-window threshold timing and joint numerical refinement remain distinct. Derivative-step changes and quadrature estimates are numerical diagnostics, not physical error bars.

## C32 — New coarse and refined thickening runs form a genuine three-mesh thickening sequence beside the thinning and uniform controls.

Manuscript: sec:sharp; tab:delay; fig:guide; app:opticalbudget. **two new post-baseline sharp evolutions plus stored-output leading-error estimators**.

Assumptions: Uniform, thinning and thickening preparations at (768,121,120), (1536,241,60), (3072,481,30). Physical packet/window held fixed; shape-minus-uniform arrival definitions retained.

Reports: [RESULTS](calculations/option_b/pass4/optics/RESULTS.md), Actual-packet continuum delay references; Thickening completion scope.

Exact saved selectors:
- [summary_results.json](calculations/option_b/pass4/optics/results/summary_results.json): `/sharp_runs`, `/three_mesh`, `/uniform_widths`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C11, C23, C31.

Producing source: [sharp_solver_archived.py](calculations/option_b/optics/sharp_solver_archived.py), [summarize_optics.py](calculations/option_b/optics/summarize_optics.py), [run_sharp_thick.py](calculations/option_b/pass4/optics/run_sharp_thick.py), [summarize_pass4_optics.py](calculations/option_b/pass4/optics/summarize_pass4_optics.py), [sharp_coarse_control.py](calculations/option_b/sharp_coarse_control.py).

Configuration: [sharp_coarse_thin.json](calculations/option_b/optics/configs/sharp_coarse_thin.json), [sharp_coarse_uniform.json](calculations/option_b/optics/configs/sharp_coarse_uniform.json), [summary_config.json](calculations/option_b/optics/summary_config.json), [sharp_coarse_thick.json](calculations/option_b/pass4/optics/configs/sharp_coarse_thick.json), [sharp_refine_thick.json](calculations/option_b/pass4/optics/configs/sharp_refine_thick.json), [summary.json](calculations/option_b/pass4/optics/configs/summary.json).

**Limit:** Three-level orders require a suitable leading-error expansion and are not proof of an exact continuum limit. Nonpositive or undefined orders stay absent rather than imposing target order. Semidiscrete group speed is spatial; arrivals jointly refine space and time.

## C33 — Gaussian-tail ratios provide a limited pre-crossing envelope check; kinetic scalar response differs from static binding deficit; stationary stress closure and the conditional nonreduced-Planck chiral map have distinct assumptions.

Manuscript: sec:em; sec:gravity; sec:targets; tab:targets. **new analytic precision checks, stored-force ratios and illustrative observational conversion**.

Assumptions: Frozen Gaussian support and two force-floor windows; kappa defined by the velocity expansion. Full stationary conserved stress including supports and vanishing boundaries for Laue closure; physical photon and standard constants for Toma mapping.

Reports: [FORMULAE](calculations/option_b/pass4/analytics/FORMULAE.md), Gravity, tails and chirality; [RESULTS](calculations/option_b/pass4/analytics/RESULTS.md), Gaussian-tail check; Conditional chiral length bound; [LITERATURE_NOTES](calculations/option_b/pass4/analytics/LITERATURE_NOTES.md), Primary-source verification.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/pass4/analytics/analytic_results.json): `/values/Gaussian_tail_predicted_ratio`, `/values/Gaussian_tail_measured_floor_ratio`, `/values/Gaussian_tail_relative_ratio_difference`, `/values/Planck_length_m`, `/values/chiral_lambda_bound_m`, `/values/chiral_lambda_bound_in_Planck_lengths`
- [verification_summary.json](calculations/option_b/pass4/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C07, C14, C16, C17, C24.

Primary sources: [Sakurai1991](https://link.springer.com/article/10.1007/BF00149888), [Ruderman2002](https://eprints.whiterose.ac.uk/id/eprint/1657/1/rudermanm4.pdf), [Toma2012](https://arxiv.org/pdf/1208.5288).

Producing source: [analytic_reductions.py](calculations/option_b/pass4/analytics/analytic_reductions.py), [run_verification.py](calculations/option_b/pass4/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass4/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass4/analytics/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/pass4/analytics/analytic_config.json), [verification_config.json](calculations/option_b/pass4/analytics/verification_config.json).

**Limit:** The two-point ratio does not establish exact force-envelope convolution. kappa=-1 is not zero rest-source coupling. E-R Eprime/3 inertia and E+R Eprime scalar trace coincide only at stationary closure; neither supplies a completion here. The chiral bound retains source/redshift assumptions and adds no quantization to the PDE.

## C34 — A separately prescribed binary phase assignment tests uniform transport without fractional edges while retaining its directional coefficient measures and modal diagnostics.

Manuscript: sec:interface; fig:widths; tab:widths; app:opticalbudget. **new author-authorized constitutive-assignment control, modal reconstruction and stored-profile reduction**.

Assumptions: Same Cartesian stencil, grid, timestep, geometry and energy-consistent midpoint bookkeeping. Each coefficient interval is classified by its midpoint; equality with the nominal interface is assigned to the brane. The normal-mode preparation follows this changed law.

Reports: [FEASIBILITY](calculations/option_b/pass4/optics/FEASIBILITY.md), Binary constitutive assignment; [README](calculations/option_b/pass4/optics/README.md), Pass 4 optical diagnostics.

Exact saved selectors:
- [binary_uniform.json](calculations/option_b/pass4/optics/results/binary_uniform.json): `/rows/1`, `/rows/2`, `/rows/3`, `/rows/4`, `/rows/5`, `/rows/7`, `/rows/8`, `/rows/9`, `/rows/10`, `/rows/11`, `/rows/12`, `/rows/13`, `/rows/14`, `/rows/15`, `/rows/16`, `/rows/17`, `/rows/18`, `/rows/19`, `/rows/20`, `/rows/21`, `/rows/22`, `/rows/23`, `/rows/24`, `/rows/25`, `/rows/26`, `/rows/27`, `/rows/28`, `/rows/29`, `/rows/30`, `/rows/31`, `/rows/32`, `/rows/33`, `/rows/34`, `/rows/35`, `/rows/36`, `/rows/37`, `/rows/38`, `/rows/39`, `/rows/40`, `/rows/41`, `/rows/42`, `/rows/43`, `/rows/44`, `/rows/45`, `/rows/46`, `/rows/47`, `/rows/48`, `/rows/49`, `/rows/50`, `/rows/51`, `/rows/52`, `/rows/53`, `/rows/54`, `/rows/55`, `/rows/56`, `/rows/57`, `/rows/58`, `/rows/59`, `/rows/60`, `/rows/61`, `/rows/62`, `/rows/63`, `/rows/64`, `/rows/65`, `/rows/66`, `/rows/67`, `/rows/68`, `/rows/69`, `/rows/70`, `/rows/71`, `/rows/72`, `/rows/73`, `/rows/74`, `/rows/75`, `/rows/76`, `/rows/77`, `/rows/78`, `/rows/79`, `/rows/80`, `/rows/81`, `/rows/82`, `/rows/83`, `/rows/84`, `/rows/85`, `/rows/86`, `/rows/87`, `/rows/88`, `/rows/89`, `/rows/90`, `/rows/91`, `/rows/92`, `/rows/93`, `/rows/94`, `/rows/95`, `/rows/96`, `/rows/97`, `/rows/98`, `/rows/99`, `/rows/100`, `/rows/101`, `/rows/102`, `/rows/103`, `/rows/104`, `/rows/105`, `/rows/106`, `/rows/107`, `/rows/108`, `/rows/109`, `/rows/110`, `/rows/111`, `/rows/112`, `/rows/113`, `/rows/114`, `/rows/115`, `/rows/116`
- [binary_modal_results.json](calculations/option_b/pass4/optics/results/binary_modal_results.json): `/cases`, `/binary_provenance`
- [binary_profile_summary.json](calculations/option_b/pass4/optics/results/binary_profile_summary.json): `/cases`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Upstream producing laws and frozen preparations: C22, C30.

Producing source: [graded_width_sweep.py](calculations/option_b/graded_width_sweep.py), [binary_diagnostics.py](calculations/option_b/pass4/optics/binary_diagnostics.py), [binary_modal.py](calculations/option_b/pass4/optics/binary_modal.py), [binary_uniform.py](calculations/option_b/pass4/optics/binary_uniform.py), [modal_uniform.py](calculations/option_b/pass4/optics/modal_uniform.py), [optics_diagnostics.py](calculations/option_b/pass4/optics/optics_diagnostics.py), [reduce_modal_profiles.py](calculations/option_b/pass4/optics/reduce_modal_profiles.py).

Configuration: [binary_modal.json](calculations/option_b/pass4/optics/configs/binary_modal.json), [binary_uniform.json](calculations/option_b/pass4/optics/configs/binary_uniform.json).

**Limit:** Binary assignment is not a translation that preserves interval averaging. Tie assignment can change one directional brane coefficient measure by a grid spacing; these measures are not physical effective thicknesses. An empty critical mask follows the discrete assignment and is not a proof of absent continuum absorption. Finite-window detector throughput and regional energy remain distinct.

## C27 — Preparation parameters are imposed inputs, retained literally with their independent native-box units.

Manuscript: app:numerics; tab:runs; sec:units. **configuration inventory, not physical prediction**.

Assumptions: The configuration paths enumerate exactly the original preparation inputs. Parameters are not inferred from numerical agreement.

Reports: [REPRODUCIBILITY](REPRODUCIBILITY.md), Evidence and supplement.

Exact saved selectors:

Producing source: .

Configuration: [charge_light_stage1_balance_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_balance_config.json), [charge_light_stage1_bulk_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_bulk_config.json), [charge_light_stage1_checks_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_checks_config.json), [charge_light_stage1_em_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_em_config.json), [charge_light_stage1_lattice_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_config.json), [charge_light_stage1_lattice_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_refine_config.json), [charge_light_stage1_lattice_remaining_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_lattice_remaining_config.json), [charge_light_stage1_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_summary_config.json), [charge_light_stage1_validate_config.json](evidence/software/stage1_solver/tools/charge_light_stage1_validate_config.json), [charge_light_stage2_dual_action_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_dual_action_config.json), [charge_light_stage2_em_e1_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e1_config.json), [charge_light_stage2_em_e2_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e2_config.json), [charge_light_stage2_em_e3_antiparallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_antiparallel_config.json), [charge_light_stage2_em_e3_parallel_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_parallel_config.json), [charge_light_stage2_em_e3_turnon_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e3_turnon_config.json), [charge_light_stage2_em_e4_dt_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_dt_config.json), [charge_light_stage2_em_e4_grid_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_em_e4_grid_config.json), [charge_light_stage2_guided_thick_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thick_config.json), [charge_light_stage2_guided_thin_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_config.json), [charge_light_stage2_guided_thin_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_thin_refine_config.json), [charge_light_stage2_guided_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_config.json), [charge_light_stage2_guided_uniform_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_guided_uniform_refine_config.json), [charge_light_stage2_manifest_closeout_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_manifest_closeout_config.json), [charge_light_stage2_manifest_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_manifest_config.json), [charge_light_stage2_monopole_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_monopole_config.json), [charge_light_stage2_monopole_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_monopole_refine_config.json), [charge_light_stage2_sharp_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary_config.json), [charge_light_stage2_sharp_summary_primary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_summary_primary_config.json), [charge_light_stage2_sharp_thick_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thick_config.json), [charge_light_stage2_sharp_thin_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thin_config.json), [charge_light_stage2_sharp_thin_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_thin_refine_config.json), [charge_light_stage2_sharp_uniform_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_uniform_config.json), [charge_light_stage2_sharp_uniform_refine_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_sharp_uniform_refine_config.json), [charge_light_stage2_summary_closeout_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_closeout_config.json), [charge_light_stage2_summary_config.json](evidence/software/stage1_solver/tools/charge_light_stage2_summary_config.json).

**Limit:** A configuration literal has no separate producing simulation; it is the input to one. The corresponding scientific claims identify the producing solver and measurements. Unit labels do not establish common calibration.

## C35 — A sharp-profile launch into a conservative graded guide transfers coherent amplitude to its resolved local spectrum with a thin-layer rate; the initial stiffness-eigensolve conditioning control is preserved.

Manuscript: sec:interface; app:opticalbudget; tab:absorption. **author-written post-baseline analytic/numerical control**.

Assumptions: Even half-domain, fixed real k at r=0.30, linear ramp and full live coordinates; full-spectrum resolvent and independent sparse midpoint.

Reports: [README](calculations/option_b/pass5/README.md), Scope and scientific interpretation; [PASS5_RESPONSE](PASS5_RESPONSE.md), Pass 5 findings and qualifications.

Exact saved selectors:
- [resolvent_wide_results.json](calculations/option_b/pass5/optics/resolvent_wide_results.json): `/cases/ell_8_n_100/ell`, `/cases/ell_8_n_100/n_ramp`, `/cases/ell_8_n_100/gamma_theory`, `/cases/ell_8_n_100/near_carrier_modes_3gamma`, `/cases/ell_8_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_100/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_8_n_100/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_8_n_100/fits/0/gamma_measured`, `/cases/ell_8_n_100/fits/0/gamma_ratio`, `/cases/ell_8_n_100/fits/0/rms_log_residual`, `/cases/ell_8_n_100/fits/1/gamma_measured`, `/cases/ell_8_n_100/fits/1/gamma_ratio`, `/cases/ell_8_n_100/fits/1/rms_log_residual`, `/cases/ell_8_n_100/fits/2/gamma_measured`, `/cases/ell_8_n_100/fits/2/gamma_ratio`, `/cases/ell_8_n_100/fits/2/rms_log_residual`, `/cases/ell_8_n_200/ell`, `/cases/ell_8_n_200/n_ramp`, `/cases/ell_8_n_200/gamma_theory`, `/cases/ell_8_n_200/near_carrier_modes_3gamma`, `/cases/ell_8_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_200/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_8_n_200/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_8_n_200/fits/0/gamma_measured`, `/cases/ell_8_n_200/fits/0/gamma_ratio`, `/cases/ell_8_n_200/fits/0/rms_log_residual`, `/cases/ell_8_n_200/fits/1/gamma_measured`, `/cases/ell_8_n_200/fits/1/gamma_ratio`, `/cases/ell_8_n_200/fits/1/rms_log_residual`, `/cases/ell_8_n_200/fits/2/gamma_measured`, `/cases/ell_8_n_200/fits/2/gamma_ratio`, `/cases/ell_8_n_200/fits/2/rms_log_residual`, `/cases/ell_8_n_400/ell`, `/cases/ell_8_n_400/n_ramp`, `/cases/ell_8_n_400/gamma_theory`, `/cases/ell_8_n_400/near_carrier_modes_3gamma`, `/cases/ell_8_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_400/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_8_n_400/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_8_n_400/fits/0/gamma_measured`, `/cases/ell_8_n_400/fits/0/gamma_ratio`, `/cases/ell_8_n_400/fits/0/rms_log_residual`, `/cases/ell_8_n_400/fits/1/gamma_measured`, `/cases/ell_8_n_400/fits/1/gamma_ratio`, `/cases/ell_8_n_400/fits/1/rms_log_residual`, `/cases/ell_8_n_400/fits/2/gamma_measured`, `/cases/ell_8_n_400/fits/2/gamma_ratio`, `/cases/ell_8_n_400/fits/2/rms_log_residual`, `/cases/ell_8_n_800/ell`, `/cases/ell_8_n_800/n_ramp`, `/cases/ell_8_n_800/gamma_theory`, `/cases/ell_8_n_800/near_carrier_modes_3gamma`, `/cases/ell_8_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_800/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_8_n_800/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_8_n_800/fits/0/gamma_measured`, `/cases/ell_8_n_800/fits/0/gamma_ratio`, `/cases/ell_8_n_800/fits/0/rms_log_residual`, `/cases/ell_8_n_800/fits/1/gamma_measured`, `/cases/ell_8_n_800/fits/1/gamma_ratio`, `/cases/ell_8_n_800/fits/1/rms_log_residual`, `/cases/ell_8_n_800/fits/2/gamma_measured`, `/cases/ell_8_n_800/fits/2/gamma_ratio`, `/cases/ell_8_n_800/fits/2/rms_log_residual`, `/cases/ell_8_n_800/midpoint/0/dt`, `/cases/ell_8_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_8_n_800/midpoint/0/max_survival_difference`, `/cases/ell_8_n_800/midpoint/1/dt`, `/cases/ell_8_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_8_n_800/midpoint/1/max_survival_difference`, `/cases/ell_4_n_100/ell`, `/cases/ell_4_n_100/n_ramp`, `/cases/ell_4_n_100/gamma_theory`, `/cases/ell_4_n_100/near_carrier_modes_3gamma`, `/cases/ell_4_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_100/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_4_n_100/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_4_n_100/fits/0/gamma_measured`, `/cases/ell_4_n_100/fits/0/gamma_ratio`, `/cases/ell_4_n_100/fits/0/rms_log_residual`, `/cases/ell_4_n_100/fits/1/gamma_measured`, `/cases/ell_4_n_100/fits/1/gamma_ratio`, `/cases/ell_4_n_100/fits/1/rms_log_residual`, `/cases/ell_4_n_100/fits/2/gamma_measured`, `/cases/ell_4_n_100/fits/2/gamma_ratio`, `/cases/ell_4_n_100/fits/2/rms_log_residual`, `/cases/ell_4_n_200/ell`, `/cases/ell_4_n_200/n_ramp`, `/cases/ell_4_n_200/gamma_theory`, `/cases/ell_4_n_200/near_carrier_modes_3gamma`, `/cases/ell_4_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_200/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_4_n_200/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_4_n_200/fits/0/gamma_measured`, `/cases/ell_4_n_200/fits/0/gamma_ratio`, `/cases/ell_4_n_200/fits/0/rms_log_residual`, `/cases/ell_4_n_200/fits/1/gamma_measured`, `/cases/ell_4_n_200/fits/1/gamma_ratio`, `/cases/ell_4_n_200/fits/1/rms_log_residual`, `/cases/ell_4_n_200/fits/2/gamma_measured`, `/cases/ell_4_n_200/fits/2/gamma_ratio`, `/cases/ell_4_n_200/fits/2/rms_log_residual`, `/cases/ell_4_n_400/ell`, `/cases/ell_4_n_400/n_ramp`, `/cases/ell_4_n_400/gamma_theory`, `/cases/ell_4_n_400/near_carrier_modes_3gamma`, `/cases/ell_4_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_400/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_4_n_400/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_4_n_400/fits/0/gamma_measured`, `/cases/ell_4_n_400/fits/0/gamma_ratio`, `/cases/ell_4_n_400/fits/0/rms_log_residual`, `/cases/ell_4_n_400/fits/1/gamma_measured`, `/cases/ell_4_n_400/fits/1/gamma_ratio`, `/cases/ell_4_n_400/fits/1/rms_log_residual`, `/cases/ell_4_n_400/fits/2/gamma_measured`, `/cases/ell_4_n_400/fits/2/gamma_ratio`, `/cases/ell_4_n_400/fits/2/rms_log_residual`, `/cases/ell_4_n_800/ell`, `/cases/ell_4_n_800/n_ramp`, `/cases/ell_4_n_800/gamma_theory`, `/cases/ell_4_n_800/near_carrier_modes_3gamma`, `/cases/ell_4_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_800/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_4_n_800/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_4_n_800/fits/0/gamma_measured`, `/cases/ell_4_n_800/fits/0/gamma_ratio`, `/cases/ell_4_n_800/fits/0/rms_log_residual`, `/cases/ell_4_n_800/fits/1/gamma_measured`, `/cases/ell_4_n_800/fits/1/gamma_ratio`, `/cases/ell_4_n_800/fits/1/rms_log_residual`, `/cases/ell_4_n_800/fits/2/gamma_measured`, `/cases/ell_4_n_800/fits/2/gamma_ratio`, `/cases/ell_4_n_800/fits/2/rms_log_residual`, `/cases/ell_4_n_800/midpoint/0/dt`, `/cases/ell_4_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_4_n_800/midpoint/0/max_survival_difference`, `/cases/ell_4_n_800/midpoint/1/dt`, `/cases/ell_4_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_4_n_800/midpoint/1/max_survival_difference`
- [resolvent_thin_results.json](calculations/option_b/pass5/optics/resolvent_thin_results.json): `/cases/ell_2_n_100/ell`, `/cases/ell_2_n_100/n_ramp`, `/cases/ell_2_n_100/gamma_theory`, `/cases/ell_2_n_100/near_carrier_modes_3gamma`, `/cases/ell_2_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_100/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_2_n_100/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_2_n_100/fits/0/gamma_measured`, `/cases/ell_2_n_100/fits/0/gamma_ratio`, `/cases/ell_2_n_100/fits/0/rms_log_residual`, `/cases/ell_2_n_100/fits/1/gamma_measured`, `/cases/ell_2_n_100/fits/1/gamma_ratio`, `/cases/ell_2_n_100/fits/1/rms_log_residual`, `/cases/ell_2_n_100/fits/2/gamma_measured`, `/cases/ell_2_n_100/fits/2/gamma_ratio`, `/cases/ell_2_n_100/fits/2/rms_log_residual`, `/cases/ell_2_n_200/ell`, `/cases/ell_2_n_200/n_ramp`, `/cases/ell_2_n_200/gamma_theory`, `/cases/ell_2_n_200/near_carrier_modes_3gamma`, `/cases/ell_2_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_200/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_2_n_200/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_2_n_200/fits/0/gamma_measured`, `/cases/ell_2_n_200/fits/0/gamma_ratio`, `/cases/ell_2_n_200/fits/0/rms_log_residual`, `/cases/ell_2_n_200/fits/1/gamma_measured`, `/cases/ell_2_n_200/fits/1/gamma_ratio`, `/cases/ell_2_n_200/fits/1/rms_log_residual`, `/cases/ell_2_n_200/fits/2/gamma_measured`, `/cases/ell_2_n_200/fits/2/gamma_ratio`, `/cases/ell_2_n_200/fits/2/rms_log_residual`, `/cases/ell_2_n_400/ell`, `/cases/ell_2_n_400/n_ramp`, `/cases/ell_2_n_400/gamma_theory`, `/cases/ell_2_n_400/near_carrier_modes_3gamma`, `/cases/ell_2_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_400/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_2_n_400/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_2_n_400/fits/0/gamma_measured`, `/cases/ell_2_n_400/fits/0/gamma_ratio`, `/cases/ell_2_n_400/fits/0/rms_log_residual`, `/cases/ell_2_n_400/fits/1/gamma_measured`, `/cases/ell_2_n_400/fits/1/gamma_ratio`, `/cases/ell_2_n_400/fits/1/rms_log_residual`, `/cases/ell_2_n_400/fits/2/gamma_measured`, `/cases/ell_2_n_400/fits/2/gamma_ratio`, `/cases/ell_2_n_400/fits/2/rms_log_residual`
- [resolvent_probe_results.json](calculations/option_b/pass5/optics/resolvent_probe_results.json): `/cases/ell_2_n_800/ell`, `/cases/ell_2_n_800/n_ramp`, `/cases/ell_2_n_800/gamma_theory`, `/cases/ell_2_n_800/near_carrier_modes_3gamma`, `/cases/ell_2_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_800/uniform_grid_spacing_required_for_delta_omega_lt_gamma`, `/cases/ell_2_n_800/uniform_grid_intervals_across_domain_at_that_spacing`, `/cases/ell_2_n_800/fits/0/gamma_measured`, `/cases/ell_2_n_800/fits/0/gamma_ratio`, `/cases/ell_2_n_800/fits/0/rms_log_residual`, `/cases/ell_2_n_800/fits/1/gamma_measured`, `/cases/ell_2_n_800/fits/1/gamma_ratio`, `/cases/ell_2_n_800/fits/1/rms_log_residual`, `/cases/ell_2_n_800/fits/2/gamma_measured`, `/cases/ell_2_n_800/fits/2/gamma_ratio`, `/cases/ell_2_n_800/fits/2/rms_log_residual`, `/cases/ell_2_n_800/midpoint/0/dt`, `/cases/ell_2_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_2_n_800/midpoint/0/max_survival_difference`, `/cases/ell_2_n_800/midpoint/1/dt`, `/cases/ell_2_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_2_n_800/midpoint/1/max_survival_difference`
- [fixed_k_results.json](calculations/option_b/pass5/optics/fixed_k_results.json): `/cases/ell_2_n_800/midpoint/1/max_survival_difference`, `/cases`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Producing source: [fixed_k_control.py](calculations/option_b/pass5/optics/fixed_k_control.py), [fixed_k_resolvent.py](calculations/option_b/pass5/optics/fixed_k_resolvent.py).

Configuration: [control_config.json](calculations/option_b/pass5/optics/control_config.json), [resolvent_probe_config.json](calculations/option_b/pass5/optics/resolvent_probe_config.json), [resolvent_thin_config.json](calculations/option_b/pass5/optics/resolvent_thin_config.json), [resolvent_wide_config.json](calculations/option_b/pass5/optics/resolvent_wide_config.json).

**Limit:** Finite mesh, boundary, fit-window and recurrence limitations; no irreversible loss of total Hamiltonian or target-rate assertion.

## C36 — The coarse quintic cusp follows the critical location only to node resolution; an exact uniform launch cannot establish absorption.

Manuscript: sec:interface; fig:widths; app:opticalbudget. **author-written post-baseline analytic/numerical control**.

Assumptions: Fixed physical Cartesian grid, same branch-selection rule; nominal continuum k and actual modal frequency both reported.

Reports: [README](calculations/option_b/pass5/README.md), Scope and scientific interpretation; [PASS5_RESPONSE](PASS5_RESPONSE.md), Pass 5 findings and qualifications.

Exact saved selectors:
- [cusp_results.json](calculations/option_b/pass5/optics/cusp_results.json): `/cases/0/nominal_r`, `/cases/0/actual_r`, `/cases/0/discrete_positive_interface_peak_w`, `/cases/0/interface_peak_over_center`, `/cases/0/critical_locations/nominal/f_star`, `/cases/0/critical_locations/nominal/s_star`, `/cases/0/critical_locations/nominal/one_minus_s_star`, `/cases/0/critical_locations/nominal/w_star`, `/cases/0/critical_locations/nominal/distance_from_bulk_edge_in_cells`, `/cases/0/critical_locations/actual_semidiscrete/f_star`, `/cases/0/critical_locations/actual_semidiscrete/s_star`, `/cases/0/critical_locations/actual_semidiscrete/one_minus_s_star`, `/cases/0/critical_locations/actual_semidiscrete/w_star`, `/cases/0/critical_locations/actual_semidiscrete/distance_from_bulk_edge_in_cells`, `/cases/1/nominal_r`, `/cases/1/actual_r`, `/cases/1/discrete_positive_interface_peak_w`, `/cases/1/interface_peak_over_center`, `/cases/1/critical_locations/nominal/f_star`, `/cases/1/critical_locations/nominal/s_star`, `/cases/1/critical_locations/nominal/one_minus_s_star`, `/cases/1/critical_locations/nominal/w_star`, `/cases/1/critical_locations/nominal/distance_from_bulk_edge_in_cells`, `/cases/1/critical_locations/actual_semidiscrete/f_star`, `/cases/1/critical_locations/actual_semidiscrete/s_star`, `/cases/1/critical_locations/actual_semidiscrete/one_minus_s_star`, `/cases/1/critical_locations/actual_semidiscrete/w_star`, `/cases/1/critical_locations/actual_semidiscrete/distance_from_bulk_edge_in_cells`, `/cases/2/nominal_r`, `/cases/2/actual_r`, `/cases/2/discrete_positive_interface_peak_w`, `/cases/2/interface_peak_over_center`, `/cases/2/critical_locations/nominal/f_star`, `/cases/2/critical_locations/nominal/s_star`, `/cases/2/critical_locations/nominal/one_minus_s_star`, `/cases/2/critical_locations/nominal/w_star`, `/cases/2/critical_locations/nominal/distance_from_bulk_edge_in_cells`, `/cases/2/critical_locations/actual_semidiscrete/f_star`, `/cases/2/critical_locations/actual_semidiscrete/s_star`, `/cases/2/critical_locations/actual_semidiscrete/one_minus_s_star`, `/cases/2/critical_locations/actual_semidiscrete/w_star`, `/cases/2/critical_locations/actual_semidiscrete/distance_from_bulk_edge_in_cells`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Producing source: [optics_diagnostics.py](calculations/option_b/pass4/optics/optics_diagnostics.py), [cusp_profiles.py](calculations/option_b/pass5/optics/cusp_profiles.py).

Configuration: [cusp_config.json](calculations/option_b/pass5/optics/cusp_config.json).

**Limit:** Nodes 56,56,52 do not resolve a shift between the first two frequencies.

## C37 — Critical-layer tail scalings and the coupled geometric/dispersion constraints give conditional interface-width and thickness targets.

Manuscript: sec:targets; tab:targets; tab:interfacewall; tab:tradeoff. **author-written post-baseline analytic/numerical control**.

Assumptions: Low frequency, unperturbed sharp power normalization, simple normal zero and passive causal continuum limit; specified physical-photon calibration and Hubble energy criterion.

Reports: [README](calculations/option_b/pass5/README.md), Scope and scientific interpretation; [PASS5_RESPONSE](PASS5_RESPONSE.md), Pass 5 findings and qualifications.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/pass5/analytics/analytic_results.json): `/values/base_H_over_lb/full_precision_literal`, `/values/base_H_omega0_over_v0/full_precision_literal`, `/values/base_ag_exact/full_precision_literal`, `/values/base_H_upper_m/full_precision_literal`, `/values/base_lb_upper_m/full_precision_literal`, `/values/benchmark_E0_GeV/full_precision_literal`, `/values/amplitude_to_energy_path_width_factor/full_precision_literal`, `/values/trade_1_H_over_lb/full_precision_literal`, `/values/trade_1_ag/full_precision_literal`, `/values/trade_1_E0_min_GeV/full_precision_literal`, `/values/trade_1_lb_upper_m/full_precision_literal`, `/values/trade_1_H_upper_m/full_precision_literal`, `/values/trade_1_alphaH/full_precision_literal`, `/values/trade_1_betaH/full_precision_literal`, `/values/trade_1_omega0_bound_ratio/full_precision_literal`, `/values/trade_10_H_over_lb/full_precision_literal`, `/values/trade_10_ag/full_precision_literal`, `/values/trade_10_E0_min_GeV/full_precision_literal`, `/values/trade_10_lb_upper_m/full_precision_literal`, `/values/trade_10_H_upper_m/full_precision_literal`, `/values/trade_10_alphaH/full_precision_literal`, `/values/trade_10_betaH/full_precision_literal`, `/values/trade_10_omega0_bound_ratio/full_precision_literal`, `/values/trade_100_H_over_lb/full_precision_literal`, `/values/trade_100_ag/full_precision_literal`, `/values/trade_100_E0_min_GeV/full_precision_literal`, `/values/trade_100_lb_upper_m/full_precision_literal`, `/values/trade_100_H_upper_m/full_precision_literal`, `/values/trade_100_alphaH/full_precision_literal`, `/values/trade_100_betaH/full_precision_literal`, `/values/trade_100_omega0_bound_ratio/full_precision_literal`, `/values/large_H_maximum_frequency_relaxation/full_precision_literal`, `/values/wall_linear_0_r/full_precision_literal`, `/values/wall_linear_0_width_bound_m/full_precision_literal`, `/values/wall_linear_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_0_slope_dimensionless/full_precision_literal`, `/values/wall_linear_0_alpha_per_width/full_precision_literal`, `/values/wall_quintic_0_r/full_precision_literal`, `/values/wall_quintic_0_width_bound_m/full_precision_literal`, `/values/wall_quintic_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_0_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_0_alpha_per_width/full_precision_literal`, `/values/wall_tanh_0_r/full_precision_literal`, `/values/wall_tanh_0_width_bound_m/full_precision_literal`, `/values/wall_tanh_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_0_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_0_alpha_per_width/full_precision_literal`, `/values/wall_linear_1_r/full_precision_literal`, `/values/wall_linear_1_width_bound_m/full_precision_literal`, `/values/wall_linear_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_1_slope_dimensionless/full_precision_literal`, `/values/wall_linear_1_alpha_per_width/full_precision_literal`, `/values/wall_quintic_1_r/full_precision_literal`, `/values/wall_quintic_1_width_bound_m/full_precision_literal`, `/values/wall_quintic_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_1_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_1_alpha_per_width/full_precision_literal`, `/values/wall_tanh_1_r/full_precision_literal`, `/values/wall_tanh_1_width_bound_m/full_precision_literal`, `/values/wall_tanh_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_1_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_1_alpha_per_width/full_precision_literal`, `/values/wall_linear_2_r/full_precision_literal`, `/values/wall_linear_2_width_bound_m/full_precision_literal`, `/values/wall_linear_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_2_slope_dimensionless/full_precision_literal`, `/values/wall_linear_2_alpha_per_width/full_precision_literal`, `/values/wall_quintic_2_r/full_precision_literal`, `/values/wall_quintic_2_width_bound_m/full_precision_literal`, `/values/wall_quintic_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_2_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_2_alpha_per_width/full_precision_literal`, `/values/wall_tanh_2_r/full_precision_literal`, `/values/wall_tanh_2_width_bound_m/full_precision_literal`, `/values/wall_tanh_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_2_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_2_alpha_per_width/full_precision_literal`, `/values/closed_loop_transverse_energy_speed_scale/full_precision_literal`, `/values/closed_loop_raw_divergence_normalized/full_precision_literal`, `/values/closed_loop_null_divergence_normalized/full_precision_literal`, `/values/thin_flux_mean_delay_relative_residual/full_precision_literal`, `/values/thin_half_input_delay_relative_residual/full_precision_literal`, `/values/thick_flux_mean_delay_relative_residual/full_precision_literal`, `/values/thick_half_input_delay_relative_residual/full_precision_literal`, `/values/kinetic_G1_anomaly/full_precision_literal`, `/values/kinetic_G1_uncertainty_ratio/full_precision_literal`
- [verification_summary.json](calculations/option_b/pass5/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Producing source: [analytic_reductions.py](calculations/option_b/pass5/analytics/analytic_reductions.py), [run_verification.py](calculations/option_b/pass5/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass5/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass5/analytics/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/pass5/analytics/analytic_config.json), [verification_config.json](calculations/option_b/pass5/analytics/verification_config.json).

**Limit:** Not a universal microscopic bound. The three profiles have stated width conventions. Each thickness row is a distinct c-identification; increasing the resonance scale changes profile-dependent targets. Quantum gravity below Planck length is outside this classical model.

## C38 — Saved-data normalizations quantify the closed-loop full/null divergence separation and odd-in-sign delay deficits; complete stress trace supplies a common stationary-body consistency condition for kinetic and binding response.

Manuscript: sec:sharp; sec:gravity; app:numerics; tab:targets. **author-written post-baseline analytic/numerical control**.

Assumptions: Same post-drive samples and energy-defined transverse velocity scale, refined packet references, stationary complete conserved stress with vanishing surface terms.

Reports: [README](calculations/option_b/pass5/README.md), Scope and scientific interpretation; [PASS5_RESPONSE](PASS5_RESPONSE.md), Pass 5 findings and qualifications.

Exact saved selectors:
- [analytic_results.json](calculations/option_b/pass5/analytics/analytic_results.json): `/values/base_H_over_lb/full_precision_literal`, `/values/base_H_omega0_over_v0/full_precision_literal`, `/values/base_ag_exact/full_precision_literal`, `/values/base_H_upper_m/full_precision_literal`, `/values/base_lb_upper_m/full_precision_literal`, `/values/benchmark_E0_GeV/full_precision_literal`, `/values/amplitude_to_energy_path_width_factor/full_precision_literal`, `/values/trade_1_H_over_lb/full_precision_literal`, `/values/trade_1_ag/full_precision_literal`, `/values/trade_1_E0_min_GeV/full_precision_literal`, `/values/trade_1_lb_upper_m/full_precision_literal`, `/values/trade_1_H_upper_m/full_precision_literal`, `/values/trade_1_alphaH/full_precision_literal`, `/values/trade_1_betaH/full_precision_literal`, `/values/trade_1_omega0_bound_ratio/full_precision_literal`, `/values/trade_10_H_over_lb/full_precision_literal`, `/values/trade_10_ag/full_precision_literal`, `/values/trade_10_E0_min_GeV/full_precision_literal`, `/values/trade_10_lb_upper_m/full_precision_literal`, `/values/trade_10_H_upper_m/full_precision_literal`, `/values/trade_10_alphaH/full_precision_literal`, `/values/trade_10_betaH/full_precision_literal`, `/values/trade_10_omega0_bound_ratio/full_precision_literal`, `/values/trade_100_H_over_lb/full_precision_literal`, `/values/trade_100_ag/full_precision_literal`, `/values/trade_100_E0_min_GeV/full_precision_literal`, `/values/trade_100_lb_upper_m/full_precision_literal`, `/values/trade_100_H_upper_m/full_precision_literal`, `/values/trade_100_alphaH/full_precision_literal`, `/values/trade_100_betaH/full_precision_literal`, `/values/trade_100_omega0_bound_ratio/full_precision_literal`, `/values/large_H_maximum_frequency_relaxation/full_precision_literal`, `/values/wall_linear_0_r/full_precision_literal`, `/values/wall_linear_0_width_bound_m/full_precision_literal`, `/values/wall_linear_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_0_slope_dimensionless/full_precision_literal`, `/values/wall_linear_0_alpha_per_width/full_precision_literal`, `/values/wall_quintic_0_r/full_precision_literal`, `/values/wall_quintic_0_width_bound_m/full_precision_literal`, `/values/wall_quintic_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_0_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_0_alpha_per_width/full_precision_literal`, `/values/wall_tanh_0_r/full_precision_literal`, `/values/wall_tanh_0_width_bound_m/full_precision_literal`, `/values/wall_tanh_0_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_0_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_0_alpha_per_width/full_precision_literal`, `/values/wall_linear_1_r/full_precision_literal`, `/values/wall_linear_1_width_bound_m/full_precision_literal`, `/values/wall_linear_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_1_slope_dimensionless/full_precision_literal`, `/values/wall_linear_1_alpha_per_width/full_precision_literal`, `/values/wall_quintic_1_r/full_precision_literal`, `/values/wall_quintic_1_width_bound_m/full_precision_literal`, `/values/wall_quintic_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_1_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_1_alpha_per_width/full_precision_literal`, `/values/wall_tanh_1_r/full_precision_literal`, `/values/wall_tanh_1_width_bound_m/full_precision_literal`, `/values/wall_tanh_1_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_1_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_1_alpha_per_width/full_precision_literal`, `/values/wall_linear_2_r/full_precision_literal`, `/values/wall_linear_2_width_bound_m/full_precision_literal`, `/values/wall_linear_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_linear_2_slope_dimensionless/full_precision_literal`, `/values/wall_linear_2_alpha_per_width/full_precision_literal`, `/values/wall_quintic_2_r/full_precision_literal`, `/values/wall_quintic_2_width_bound_m/full_precision_literal`, `/values/wall_quintic_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_quintic_2_slope_dimensionless/full_precision_literal`, `/values/wall_quintic_2_alpha_per_width/full_precision_literal`, `/values/wall_tanh_2_r/full_precision_literal`, `/values/wall_tanh_2_width_bound_m/full_precision_literal`, `/values/wall_tanh_2_amplitude_path_width_m/full_precision_literal`, `/values/wall_tanh_2_slope_dimensionless/full_precision_literal`, `/values/wall_tanh_2_alpha_per_width/full_precision_literal`, `/values/closed_loop_transverse_energy_speed_scale/full_precision_literal`, `/values/closed_loop_raw_divergence_normalized/full_precision_literal`, `/values/closed_loop_null_divergence_normalized/full_precision_literal`, `/values/thin_flux_mean_delay_relative_residual/full_precision_literal`, `/values/thin_half_input_delay_relative_residual/full_precision_literal`, `/values/thick_flux_mean_delay_relative_residual/full_precision_literal`, `/values/thick_half_input_delay_relative_residual/full_precision_literal`, `/values/kinetic_G1_anomaly/full_precision_literal`, `/values/kinetic_G1_uncertainty_ratio/full_precision_literal`
- [verification_summary.json](calculations/option_b/pass5/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline supplement controls; not yet independently reviewed.

Producing source: [analytic_reductions.py](calculations/option_b/pass5/analytics/analytic_reductions.py), [run_verification.py](calculations/option_b/pass5/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass5/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass5/analytics/verify_wolfram.wl).

Configuration: [analytic_config.json](calculations/option_b/pass5/analytics/analytic_config.json), [verification_config.json](calculations/option_b/pass5/analytics/verification_config.json).

**Limit:** Energy-defined scale is not an edge-velocity norm. Similar fractional residuals suggest but do not establish a multiplicative taper error; a half-amplitude test remains unperformed. Trace coupling does not supply light bending or a complete gravitational theory.

## C39 — Zero-width extrapolations support both zero- and pole-layer amplitude rates within one percent at the finest ramp mesh.

Manuscript: sec:interface; tab:absorption; app:opticalbudget. **author-written post-baseline analytic/numerical control**.

Assumptions: Same sharp mode at r=0.30; three widths, full conservative spectrum and independent midpoint; first predeclared window.

Reports: [PASS6_RESPONSE](PASS6_RESPONSE.md), Findings and qualifications; [README](calculations/option_b/pass6/README.md), Scope.

Exact saved selectors:
- [reduction_results.json](calculations/option_b/pass6/analytics/reduction_results.json): `/values/calibration_fraction_scale/full_precision_literal`, `/values/calibration_fraction_E0_GeV/full_precision_literal`, `/values/calibration_fraction_H_m/full_precision_literal`, `/values/calibration_fraction_E0_over_Planck/full_precision_literal`, `/values/calibration_fraction_width_m/full_precision_literal`, `/values/calibration_planck_scale/full_precision_literal`, `/values/calibration_planck_E0_GeV/full_precision_literal`, `/values/calibration_planck_H_m/full_precision_literal`, `/values/calibration_planck_E0_over_Planck/full_precision_literal`, `/values/calibration_planck_width_m/full_precision_literal`, `/values/planck_length_m/full_precision_literal`, `/values/planck_energy_GeV/full_precision_literal`, `/values/pole_zero_low_frequency_ratio/full_precision_literal`, `/values/pole_wall_linear_0_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_0_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_0_width_bound_m/full_precision_literal`, `/values/pole_wall_linear_1_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_1_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_1_width_bound_m/full_precision_literal`, `/values/pole_wall_linear_2_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_2_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_2_width_bound_m/full_precision_literal`, `/values/zero_fit_n100_intercept/full_precision_literal`, `/values/zero_fit_n100_slope/full_precision_literal`, `/values/zero_fit_n100_slope_H/full_precision_literal`, `/values/zero_fit_n100_max_abs_residual/full_precision_literal`, `/values/zero_fit_n200_intercept/full_precision_literal`, `/values/zero_fit_n200_slope/full_precision_literal`, `/values/zero_fit_n200_slope_H/full_precision_literal`, `/values/zero_fit_n200_max_abs_residual/full_precision_literal`, `/values/zero_fit_n400_intercept/full_precision_literal`, `/values/zero_fit_n400_slope/full_precision_literal`, `/values/zero_fit_n400_slope_H/full_precision_literal`, `/values/zero_fit_n400_max_abs_residual/full_precision_literal`, `/values/zero_fit_n800_intercept/full_precision_literal`, `/values/zero_fit_n800_slope/full_precision_literal`, `/values/zero_fit_n800_slope_H/full_precision_literal`, `/values/zero_fit_n800_max_abs_residual/full_precision_literal`, `/values/pole_fit_n100_intercept/full_precision_literal`, `/values/pole_fit_n100_slope/full_precision_literal`, `/values/pole_fit_n100_slope_H/full_precision_literal`, `/values/pole_fit_n100_max_abs_residual/full_precision_literal`, `/values/pole_fit_n200_intercept/full_precision_literal`, `/values/pole_fit_n200_slope/full_precision_literal`, `/values/pole_fit_n200_slope_H/full_precision_literal`, `/values/pole_fit_n200_max_abs_residual/full_precision_literal`, `/values/pole_fit_n400_intercept/full_precision_literal`, `/values/pole_fit_n400_slope/full_precision_literal`, `/values/pole_fit_n400_slope_H/full_precision_literal`, `/values/pole_fit_n400_max_abs_residual/full_precision_literal`, `/values/pole_fit_n800_intercept/full_precision_literal`, `/values/pole_fit_n800_slope/full_precision_literal`, `/values/pole_fit_n800_slope_H/full_precision_literal`, `/values/pole_fit_n800_max_abs_residual/full_precision_literal`
- [pole_results.json](calculations/option_b/pass6/optics/pole_results.json): `/cases/ell_8_n_100/ell`, `/cases/ell_8_n_100/n_ramp`, `/cases/ell_8_n_100/gamma_theory`, `/cases/ell_8_n_100/near_carrier_modes_3gamma`, `/cases/ell_8_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_100/minimum_eigenvalue`, `/cases/ell_8_n_100/inverse_relative_antisymmetry`, `/cases/ell_8_n_100/fits/0/gamma_measured`, `/cases/ell_8_n_100/fits/0/gamma_ratio`, `/cases/ell_8_n_100/fits/0/rms_log_residual`, `/cases/ell_8_n_100/fits/1/gamma_measured`, `/cases/ell_8_n_100/fits/1/gamma_ratio`, `/cases/ell_8_n_100/fits/1/rms_log_residual`, `/cases/ell_8_n_100/fits/2/gamma_measured`, `/cases/ell_8_n_100/fits/2/gamma_ratio`, `/cases/ell_8_n_100/fits/2/rms_log_residual`, `/cases/ell_8_n_200/ell`, `/cases/ell_8_n_200/n_ramp`, `/cases/ell_8_n_200/gamma_theory`, `/cases/ell_8_n_200/near_carrier_modes_3gamma`, `/cases/ell_8_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_200/minimum_eigenvalue`, `/cases/ell_8_n_200/inverse_relative_antisymmetry`, `/cases/ell_8_n_200/fits/0/gamma_measured`, `/cases/ell_8_n_200/fits/0/gamma_ratio`, `/cases/ell_8_n_200/fits/0/rms_log_residual`, `/cases/ell_8_n_200/fits/1/gamma_measured`, `/cases/ell_8_n_200/fits/1/gamma_ratio`, `/cases/ell_8_n_200/fits/1/rms_log_residual`, `/cases/ell_8_n_200/fits/2/gamma_measured`, `/cases/ell_8_n_200/fits/2/gamma_ratio`, `/cases/ell_8_n_200/fits/2/rms_log_residual`, `/cases/ell_8_n_400/ell`, `/cases/ell_8_n_400/n_ramp`, `/cases/ell_8_n_400/gamma_theory`, `/cases/ell_8_n_400/near_carrier_modes_3gamma`, `/cases/ell_8_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_400/minimum_eigenvalue`, `/cases/ell_8_n_400/inverse_relative_antisymmetry`, `/cases/ell_8_n_400/fits/0/gamma_measured`, `/cases/ell_8_n_400/fits/0/gamma_ratio`, `/cases/ell_8_n_400/fits/0/rms_log_residual`, `/cases/ell_8_n_400/fits/1/gamma_measured`, `/cases/ell_8_n_400/fits/1/gamma_ratio`, `/cases/ell_8_n_400/fits/1/rms_log_residual`, `/cases/ell_8_n_400/fits/2/gamma_measured`, `/cases/ell_8_n_400/fits/2/gamma_ratio`, `/cases/ell_8_n_400/fits/2/rms_log_residual`, `/cases/ell_8_n_800/ell`, `/cases/ell_8_n_800/n_ramp`, `/cases/ell_8_n_800/gamma_theory`, `/cases/ell_8_n_800/near_carrier_modes_3gamma`, `/cases/ell_8_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_8_n_800/minimum_eigenvalue`, `/cases/ell_8_n_800/inverse_relative_antisymmetry`, `/cases/ell_8_n_800/fits/0/gamma_measured`, `/cases/ell_8_n_800/fits/0/gamma_ratio`, `/cases/ell_8_n_800/fits/0/rms_log_residual`, `/cases/ell_8_n_800/fits/1/gamma_measured`, `/cases/ell_8_n_800/fits/1/gamma_ratio`, `/cases/ell_8_n_800/fits/1/rms_log_residual`, `/cases/ell_8_n_800/fits/2/gamma_measured`, `/cases/ell_8_n_800/fits/2/gamma_ratio`, `/cases/ell_8_n_800/fits/2/rms_log_residual`, `/cases/ell_8_n_800/midpoint/0/dt`, `/cases/ell_8_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_8_n_800/midpoint/0/max_survival_difference`, `/cases/ell_8_n_800/midpoint/1/dt`, `/cases/ell_8_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_8_n_800/midpoint/1/max_survival_difference`, `/cases/ell_4_n_100/ell`, `/cases/ell_4_n_100/n_ramp`, `/cases/ell_4_n_100/gamma_theory`, `/cases/ell_4_n_100/near_carrier_modes_3gamma`, `/cases/ell_4_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_100/minimum_eigenvalue`, `/cases/ell_4_n_100/inverse_relative_antisymmetry`, `/cases/ell_4_n_100/fits/0/gamma_measured`, `/cases/ell_4_n_100/fits/0/gamma_ratio`, `/cases/ell_4_n_100/fits/0/rms_log_residual`, `/cases/ell_4_n_100/fits/1/gamma_measured`, `/cases/ell_4_n_100/fits/1/gamma_ratio`, `/cases/ell_4_n_100/fits/1/rms_log_residual`, `/cases/ell_4_n_100/fits/2/gamma_measured`, `/cases/ell_4_n_100/fits/2/gamma_ratio`, `/cases/ell_4_n_100/fits/2/rms_log_residual`, `/cases/ell_4_n_200/ell`, `/cases/ell_4_n_200/n_ramp`, `/cases/ell_4_n_200/gamma_theory`, `/cases/ell_4_n_200/near_carrier_modes_3gamma`, `/cases/ell_4_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_200/minimum_eigenvalue`, `/cases/ell_4_n_200/inverse_relative_antisymmetry`, `/cases/ell_4_n_200/fits/0/gamma_measured`, `/cases/ell_4_n_200/fits/0/gamma_ratio`, `/cases/ell_4_n_200/fits/0/rms_log_residual`, `/cases/ell_4_n_200/fits/1/gamma_measured`, `/cases/ell_4_n_200/fits/1/gamma_ratio`, `/cases/ell_4_n_200/fits/1/rms_log_residual`, `/cases/ell_4_n_200/fits/2/gamma_measured`, `/cases/ell_4_n_200/fits/2/gamma_ratio`, `/cases/ell_4_n_200/fits/2/rms_log_residual`, `/cases/ell_4_n_400/ell`, `/cases/ell_4_n_400/n_ramp`, `/cases/ell_4_n_400/gamma_theory`, `/cases/ell_4_n_400/near_carrier_modes_3gamma`, `/cases/ell_4_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_400/minimum_eigenvalue`, `/cases/ell_4_n_400/inverse_relative_antisymmetry`, `/cases/ell_4_n_400/fits/0/gamma_measured`, `/cases/ell_4_n_400/fits/0/gamma_ratio`, `/cases/ell_4_n_400/fits/0/rms_log_residual`, `/cases/ell_4_n_400/fits/1/gamma_measured`, `/cases/ell_4_n_400/fits/1/gamma_ratio`, `/cases/ell_4_n_400/fits/1/rms_log_residual`, `/cases/ell_4_n_400/fits/2/gamma_measured`, `/cases/ell_4_n_400/fits/2/gamma_ratio`, `/cases/ell_4_n_400/fits/2/rms_log_residual`, `/cases/ell_4_n_800/ell`, `/cases/ell_4_n_800/n_ramp`, `/cases/ell_4_n_800/gamma_theory`, `/cases/ell_4_n_800/near_carrier_modes_3gamma`, `/cases/ell_4_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_4_n_800/minimum_eigenvalue`, `/cases/ell_4_n_800/inverse_relative_antisymmetry`, `/cases/ell_4_n_800/fits/0/gamma_measured`, `/cases/ell_4_n_800/fits/0/gamma_ratio`, `/cases/ell_4_n_800/fits/0/rms_log_residual`, `/cases/ell_4_n_800/fits/1/gamma_measured`, `/cases/ell_4_n_800/fits/1/gamma_ratio`, `/cases/ell_4_n_800/fits/1/rms_log_residual`, `/cases/ell_4_n_800/fits/2/gamma_measured`, `/cases/ell_4_n_800/fits/2/gamma_ratio`, `/cases/ell_4_n_800/fits/2/rms_log_residual`, `/cases/ell_4_n_800/midpoint/0/dt`, `/cases/ell_4_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_4_n_800/midpoint/0/max_survival_difference`, `/cases/ell_4_n_800/midpoint/1/dt`, `/cases/ell_4_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_4_n_800/midpoint/1/max_survival_difference`, `/cases/ell_2_n_100/ell`, `/cases/ell_2_n_100/n_ramp`, `/cases/ell_2_n_100/gamma_theory`, `/cases/ell_2_n_100/near_carrier_modes_3gamma`, `/cases/ell_2_n_100/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_100/minimum_eigenvalue`, `/cases/ell_2_n_100/inverse_relative_antisymmetry`, `/cases/ell_2_n_100/fits/0/gamma_measured`, `/cases/ell_2_n_100/fits/0/gamma_ratio`, `/cases/ell_2_n_100/fits/0/rms_log_residual`, `/cases/ell_2_n_100/fits/1/gamma_measured`, `/cases/ell_2_n_100/fits/1/gamma_ratio`, `/cases/ell_2_n_100/fits/1/rms_log_residual`, `/cases/ell_2_n_100/fits/2/gamma_measured`, `/cases/ell_2_n_100/fits/2/gamma_ratio`, `/cases/ell_2_n_100/fits/2/rms_log_residual`, `/cases/ell_2_n_200/ell`, `/cases/ell_2_n_200/n_ramp`, `/cases/ell_2_n_200/gamma_theory`, `/cases/ell_2_n_200/near_carrier_modes_3gamma`, `/cases/ell_2_n_200/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_200/minimum_eigenvalue`, `/cases/ell_2_n_200/inverse_relative_antisymmetry`, `/cases/ell_2_n_200/fits/0/gamma_measured`, `/cases/ell_2_n_200/fits/0/gamma_ratio`, `/cases/ell_2_n_200/fits/0/rms_log_residual`, `/cases/ell_2_n_200/fits/1/gamma_measured`, `/cases/ell_2_n_200/fits/1/gamma_ratio`, `/cases/ell_2_n_200/fits/1/rms_log_residual`, `/cases/ell_2_n_200/fits/2/gamma_measured`, `/cases/ell_2_n_200/fits/2/gamma_ratio`, `/cases/ell_2_n_200/fits/2/rms_log_residual`, `/cases/ell_2_n_400/ell`, `/cases/ell_2_n_400/n_ramp`, `/cases/ell_2_n_400/gamma_theory`, `/cases/ell_2_n_400/near_carrier_modes_3gamma`, `/cases/ell_2_n_400/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_400/minimum_eigenvalue`, `/cases/ell_2_n_400/inverse_relative_antisymmetry`, `/cases/ell_2_n_400/fits/0/gamma_measured`, `/cases/ell_2_n_400/fits/0/gamma_ratio`, `/cases/ell_2_n_400/fits/0/rms_log_residual`, `/cases/ell_2_n_400/fits/1/gamma_measured`, `/cases/ell_2_n_400/fits/1/gamma_ratio`, `/cases/ell_2_n_400/fits/1/rms_log_residual`, `/cases/ell_2_n_400/fits/2/gamma_measured`, `/cases/ell_2_n_400/fits/2/gamma_ratio`, `/cases/ell_2_n_400/fits/2/rms_log_residual`, `/cases/ell_2_n_800/ell`, `/cases/ell_2_n_800/n_ramp`, `/cases/ell_2_n_800/gamma_theory`, `/cases/ell_2_n_800/near_carrier_modes_3gamma`, `/cases/ell_2_n_800/recurrence_estimate_from_maximum_gap`, `/cases/ell_2_n_800/minimum_eigenvalue`, `/cases/ell_2_n_800/inverse_relative_antisymmetry`, `/cases/ell_2_n_800/fits/0/gamma_measured`, `/cases/ell_2_n_800/fits/0/gamma_ratio`, `/cases/ell_2_n_800/fits/0/rms_log_residual`, `/cases/ell_2_n_800/fits/1/gamma_measured`, `/cases/ell_2_n_800/fits/1/gamma_ratio`, `/cases/ell_2_n_800/fits/1/rms_log_residual`, `/cases/ell_2_n_800/fits/2/gamma_measured`, `/cases/ell_2_n_800/fits/2/gamma_ratio`, `/cases/ell_2_n_800/fits/2/rms_log_residual`, `/cases/ell_2_n_800/midpoint/0/dt`, `/cases/ell_2_n_800/midpoint/0/max_absolute_energy_error`, `/cases/ell_2_n_800/midpoint/0/max_survival_difference`, `/cases/ell_2_n_800/midpoint/1/dt`, `/cases/ell_2_n_800/midpoint/1/max_absolute_energy_error`, `/cases/ell_2_n_800/midpoint/1/max_survival_difference`
- [verification_summary.json](calculations/option_b/pass6/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline Pass 6 supplement; awaiting final inspection.

Producing source: [reduce_results.py](calculations/option_b/pass6/analytics/reduce_results.py), [run_verification.py](calculations/option_b/pass6/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass6/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass6/analytics/verify_wolfram.wl), [pole_resolvent.py](calculations/option_b/pass6/optics/pole_resolvent.py).

Configuration: [reduction_config.json](calculations/option_b/pass6/analytics/reduction_config.json), [verification_config.json](calculations/option_b/pass6/analytics/verification_config.json), [pole_config.json](calculations/option_b/pass6/optics/pole_config.json).

**Limit:** Three-width unweighted linear extrapolation is a leading-order diagnostic, not a rigorous error bound; continuum absorption requires an order of limits.

## C40 — Positive-energy pole grading has the same symmetric-profile low-frequency scalings and a larger attenuation coefficient at equal densities; changing the calibration to widen a TeV linear interface drives the geometry below Planck scale.

Manuscript: sec:interface; sec:targets; tab:interfacewall; tab:targets. **author-written post-baseline analytic/numerical control**.

Assumptions: Local isotropic reference law; passive limiting absorption, simple pole, isolated sharp-mode flux; fixed dimensionless geometry and physical-photon identification.

Reports: [PASS6_RESPONSE](PASS6_RESPONSE.md), Findings and qualifications; [README](calculations/option_b/pass6/README.md), Scope.

Exact saved selectors:
- [reduction_results.json](calculations/option_b/pass6/analytics/reduction_results.json): `/values/calibration_fraction_scale/full_precision_literal`, `/values/calibration_fraction_E0_GeV/full_precision_literal`, `/values/calibration_fraction_H_m/full_precision_literal`, `/values/calibration_fraction_E0_over_Planck/full_precision_literal`, `/values/calibration_fraction_width_m/full_precision_literal`, `/values/calibration_planck_scale/full_precision_literal`, `/values/calibration_planck_E0_GeV/full_precision_literal`, `/values/calibration_planck_H_m/full_precision_literal`, `/values/calibration_planck_E0_over_Planck/full_precision_literal`, `/values/calibration_planck_width_m/full_precision_literal`, `/values/planck_length_m/full_precision_literal`, `/values/planck_energy_GeV/full_precision_literal`, `/values/pole_zero_low_frequency_ratio/full_precision_literal`, `/values/pole_wall_linear_0_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_0_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_0_width_bound_m/full_precision_literal`, `/values/pole_wall_linear_1_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_1_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_1_width_bound_m/full_precision_literal`, `/values/pole_wall_linear_2_width_bound_m/full_precision_literal`, `/values/pole_wall_quintic_2_width_bound_m/full_precision_literal`, `/values/pole_wall_tanh_2_width_bound_m/full_precision_literal`, `/values/zero_fit_n100_intercept/full_precision_literal`, `/values/zero_fit_n100_slope/full_precision_literal`, `/values/zero_fit_n100_slope_H/full_precision_literal`, `/values/zero_fit_n100_max_abs_residual/full_precision_literal`, `/values/zero_fit_n200_intercept/full_precision_literal`, `/values/zero_fit_n200_slope/full_precision_literal`, `/values/zero_fit_n200_slope_H/full_precision_literal`, `/values/zero_fit_n200_max_abs_residual/full_precision_literal`, `/values/zero_fit_n400_intercept/full_precision_literal`, `/values/zero_fit_n400_slope/full_precision_literal`, `/values/zero_fit_n400_slope_H/full_precision_literal`, `/values/zero_fit_n400_max_abs_residual/full_precision_literal`, `/values/zero_fit_n800_intercept/full_precision_literal`, `/values/zero_fit_n800_slope/full_precision_literal`, `/values/zero_fit_n800_slope_H/full_precision_literal`, `/values/zero_fit_n800_max_abs_residual/full_precision_literal`, `/values/pole_fit_n100_intercept/full_precision_literal`, `/values/pole_fit_n100_slope/full_precision_literal`, `/values/pole_fit_n100_slope_H/full_precision_literal`, `/values/pole_fit_n100_max_abs_residual/full_precision_literal`, `/values/pole_fit_n200_intercept/full_precision_literal`, `/values/pole_fit_n200_slope/full_precision_literal`, `/values/pole_fit_n200_slope_H/full_precision_literal`, `/values/pole_fit_n200_max_abs_residual/full_precision_literal`, `/values/pole_fit_n400_intercept/full_precision_literal`, `/values/pole_fit_n400_slope/full_precision_literal`, `/values/pole_fit_n400_slope_H/full_precision_literal`, `/values/pole_fit_n400_max_abs_residual/full_precision_literal`, `/values/pole_fit_n800_intercept/full_precision_literal`, `/values/pole_fit_n800_slope/full_precision_literal`, `/values/pole_fit_n800_slope_H/full_precision_literal`, `/values/pole_fit_n800_max_abs_residual/full_precision_literal`
- [verification_summary.json](calculations/option_b/pass6/analytics/verification_summary.json): `/checks`

Review scope: author-written post-baseline Pass 6 supplement; awaiting final inspection.

Producing source: [reduce_results.py](calculations/option_b/pass6/analytics/reduce_results.py), [run_verification.py](calculations/option_b/pass6/analytics/run_verification.py), [verify_sympy.py](calculations/option_b/pass6/analytics/verify_sympy.py), [verify_wolfram.wl](calculations/option_b/pass6/analytics/verify_wolfram.wl).

Configuration: [reduction_config.json](calculations/option_b/pass6/analytics/reduction_config.json), [verification_config.json](calculations/option_b/pass6/analytics/verification_config.json).

**Limit:** Closure is restricted to the tested live-field class and symmetric profiles. Nonnegative potential permits null directions. Sub-Planck extrapolations are consistency failures, not resolved physical lengths.

## C41 — Rest offsets preserve the frozen diagnostics while their raw and null divergences separate; the sampled optical gap does not alone assign raw lattice divergence to optical modes.

Manuscript: sec:transport; app:numerics; tab:nullsplit. **author-written post-baseline analytic/numerical control**.

Assumptions: Frozen 32^3 coefficients and full direct-coordinate evolutions; diagnostic Fourier projectors only; documented closed-loop final velocity.

Reports: [PASS6_RESPONSE](PASS6_RESPONSE.md), Findings and qualifications; [README](calculations/option_b/pass6/README.md), Scope.

Exact saved selectors:
- [rest_offset_results.json](calculations/option_b/pass6/monopole/rest_offset_results.json): `/pass6_diagnostics/0/optical_minimum_omega`, `/pass6_diagnostics/0/acoustic_maximum_omega`, `/pass6_diagnostics/0/drive_omega`, `/pass6_diagnostics/0/gap_over_drive`, `/pass6_diagnostics/0/max_acoustic_edge_divergence`, `/pass6_diagnostics/0/max_acoustic_relative_edge_divergence`, `/pass6_diagnostics/97/transverse_energy_speed_scale`, `/pass6_diagnostics/97/post_E_transverse`, `/pass6_diagnostics/97/raw_divergence_l2`, `/pass6_diagnostics/97/null_divergence_l2`, `/pass6_diagnostics/97/raw_divergence_normalized`, `/pass6_diagnostics/97/null_divergence_normalized`, `/pass6_diagnostics/97/samples`, `/pass6_diagnostics/97/window/0`, `/pass6_diagnostics/97/window/1`, `/pass6_diagnostics/194/transverse_energy_speed_scale`, `/pass6_diagnostics/194/post_E_transverse`, `/pass6_diagnostics/194/raw_divergence_l2`, `/pass6_diagnostics/194/null_divergence_l2`, `/pass6_diagnostics/194/raw_divergence_normalized`, `/pass6_diagnostics/194/null_divergence_normalized`, `/pass6_diagnostics/194/samples`, `/pass6_diagnostics/194/window/0`, `/pass6_diagnostics/194/window/1`, `/pass6_diagnostics/291/transverse_energy_speed_scale`, `/pass6_diagnostics/291/post_E_transverse`, `/pass6_diagnostics/291/raw_divergence_l2`, `/pass6_diagnostics/291/null_divergence_l2`, `/pass6_diagnostics/291/raw_divergence_normalized`, `/pass6_diagnostics/291/null_divergence_normalized`, `/pass6_diagnostics/291/samples`, `/pass6_diagnostics/291/window/0`, `/pass6_diagnostics/291/window/1`, `/pass6_diagnostics/292/baseline_rows`, `/pass6_diagnostics/292/maximum_absolute_discrepancy`
- [closed_loop_branch_results.json](calculations/option_b/pass6/monopole/closed_loop_branch_results.json): `/branches/bare_null/divergence_l2`, `/branches/bare_null/ratio_to_full_divergence`, `/branches/bare_null/kinetic_energy`, `/branches/acoustic/divergence_l2`, `/branches/acoustic/ratio_to_full_divergence`, `/branches/acoustic/kinetic_energy`, `/branches/gapped/divergence_l2`, `/branches/gapped/ratio_to_full_divergence`, `/branches/gapped/kinetic_energy`

Review scope: author-written post-baseline Pass 6 supplement; awaiting final inspection.

Producing source: [attachment_null_split.py](calculations/option_b/pass4/attachment/attachment_null_split.py), [closed_loop_branch_divergence.py](calculations/option_b/pass6/monopole/closed_loop_branch_divergence.py), [rest_offset_divergence.py](calculations/option_b/pass6/monopole/rest_offset_divergence.py), [mouth_torsion_power.py](evidence/software/stage1_solver/tools/mouth_torsion_power.py).

Configuration: [rest_offset_config.json](calculations/option_b/pass6/monopole/rest_offset_config.json).

**Limit:** Raw finite-wavevector acoustic and optical contributions differ from persistent longitudinal bare-null error. Final-state branch norms are not a time-mean decomposition and need not add.
