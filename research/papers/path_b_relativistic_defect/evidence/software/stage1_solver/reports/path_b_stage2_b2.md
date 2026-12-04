# Path B Stage B2 — targeted Round-3 revision

**Author revision; independent Round 3 review pending.** Base: `645cfd8639bcbb47b545465717b967dee47261d7`. The user-reported Round-2 verdict was **`REVISE`**. All 110 prior run records/raw outputs are preserved; the stationary B2-A/B/C stack and PDE evolution source are untouched.

The exact exterior contains the second-order term `−(kg)² C z/4`, giving an R-independent uniform field `+(kg)² C/4`. Consequently curved_exact carries the analytic relative-acceleration shift `−(k/2)² g alpha Qnet²/(4 pi Erest)`. The Round-2 fixed-g common-intercept estimate is superseded. Current estimates fit each BC separately.

The revision adds 81 guarded PDE runs: the requested gradient/resolution ladders, matched lapse controls, and crossed gradients with three grid levels at R48 to identify mixed gradient/grid corrections. Measured orders, h⁴ coefficients, direct g slopes and comparisons to the symbolic coefficient are tabulated in the methods. All fits use saved trajectories; no prior run was replayed.

The zero-gradient, continuum, infinite-domain composition differences below use curved_exact. The methods also give independent flat-BC estimates and the neutral acceleration control. No physical intercept is imposed.

| composition | route | triple-limit estimate | expanded sensitivity range |
| --- | --- | --- | --- |
| charged_minus_neutral | direct | 2.03939136211e-06 | [-5.6233827997479366e-05, 3.029592216741333e-05] |
| charged_minus_neutral | analytic | 7.1791924198e-07 | [-5.730902464358441e-05, 3.245710054373174e-05] |
| high_em_minus_neutral | direct | 2.37573556163e-06 | [-0.00011045388382338673, 4.840214457767498e-05] |
| high_em_minus_neutral | analytic | -6.13374287386e-07 | [-0.00011052959854832841, 5.047162081744858e-05] |

The ranges include model, box, time-window, measured grid/h⁴ and mixed-gradient/grid sensitivity plus residual fit uncertainty. They are conditional numerical sensitivity envelopes, not statistical confidence intervals or rigorous error bounds. Further inverse-radius dependence of the mixed terms remains outside the crossed design.

Both curved-BC routes include zero within their expanded ranges. The separately fitted flat-BC central estimates remain more negative, and their expanded ranges also include zero; that difference is retained as extrapolation sensitivity. These data do not resolve a nonzero composition-dependent residual within the stated envelopes.

New-run conservation maxima: max_H_relative_drift=1.3552001387751034e-07, max_Qp_relative_drift=6.661338147750939e-16, max_Gauss_density=1.0968164906212224e-10.

Read [methods](path_b_stage2_b2_methods.md), [figure](figures/path_b_stage2_b2.png), and `research/pde_ledger_v3/_measurements/path_b_stage2_b2.json`. The revised figure shows gradient slopes and separate-BC triple limits; Panel H distinguishes the overlapping compositions. This tests the prescribed covariant parent/background and does not derive G_ind or a force between mouths. **STOP uncommitted for orchestrator audit and fresh independent Claude Opus Round 3 review.**
