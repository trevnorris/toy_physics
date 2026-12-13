# Blind read-only audit `audit_probe35_r3`

**Verdict: FAIL — Critical 0 / High 1 / Medium 2 / Low 2.**

All six named Round 2 validator attacks are now rejected. The decisive remaining failure is that `validate_results_dict` returns `(True, True)` for records that violate the probe’s own wall equation, integrated energy balance, or reported Friedmann bound. The authentic seven-case Friedmann results meet the requested tolerance.

## Round 2 dispositions

| Item | Status | Independent result |
|---|---|---|
| H2 | **CLOSED** | All **7/7** saved maxima and **7/7** endpoint reconstructions are below `1e-12` at the specified `dt = 0.0005 / 0.00025`. The largest saved maximum is `7.817981288391063e-14` in the reflecting case. The largest reconstructed endpoint residual is `7.295421591054646e-14` in hot-coarse. I also rebuilt `rho_vac_end` from the constitutive law before evaluating the constraint. [Saved cases](/var/projects/toy_physics/research/substructure_gates/results/probe35_3d_stage3_kt5_dynamical_resting_weight_results.json:29) |
| H3 | **CLOSED for the R2 event algorithm** | The solver bisects `S=0` first, tests radiation at the truncated endpoint, then performs 44 RK4-substep bisections and integrates work to the selected substep. Manufactured same-step crossings in both orders confirmed that an earlier `S=0` suppresses the radiation event. Across all three saved DC crossings, the largest absolute valve-work identity error is `3.1086244689504383e-15`. The JSON omits `rho_r` at the selected midpoint, so its actual saved-run residual and literal floating-point equality to zero remain independently unverified. [Event selection](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:602) · [Saved fields](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:714) |
| H4 | **CLOSED** | For \(p_\parallel=-\rho_5\), the product-metric continuity equation gives \(\dot\rho_{4D}=-[J_w]_{-L}^{+L}=0\) under the stated boundary condition. This holds for arbitrary \(a(t)\). Only G1 is `FAIL_KILLED` for this stationary tension. G2–G5, including cosmology, are `OPEN_UNTESTED`. [5B1 matrix](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2002) |
| H5 | **CLOSED** | Independent differentiation gives \(q=1\), \(V_h=(\epsilon^4-\epsilon)/2\), \(\lim_{\epsilon\to0^+}T/V_h^4=16\), and \(-2F_T=1+1/(2\epsilon^3)>0\). The G1 exclusion names the regular analytic and \(b(q)\sqrt T\) fixed-\(\mu\) branches. The sublinear branch and its sourced force law are explicitly open. G3–G5 are `OPEN_UNTESTED`. [Counterexample](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1293) · [5C1 matrix](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2057) |
| H7 | **OPEN · High** | The three named attacks each returned `(False, False)`. All **120/120** isolated matrix-cell edits were also rejected. Six new forged records returned **`(True, True)`**. Most directly, setting reflecting `v_w_end`, `dP_b_end`, and `J_bulk_end` to zero passes even though the saved \(q\), with zero velocity, requires `dP_b_end = 0.6318943770432055`. [Wall equation](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:473) · [Reflecting checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2461) |
| M4 | **OPEN · Medium** | Appended universal scope, `None`-padded dictionaries, and a missing script with a 64-zero digest each returned `(False, False)`. Seven invented P35A case names containing six typed dummy fields still return **`(True, False)`** when the failure flags agree. The first flag certifies execution despite the absence of every required P35A case. [Structure check](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2874) · [Execution flag](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2997) |
| Additional Medium | **OPEN · Medium** | Setting the hot minimum to `+0.01` correctly yields `FAIL_KILLED` on the negative cold bath. Its basis says “hot stays positive” while reporting hot `t_neg=2.618`. Removing both minima makes the builder award **`PASS_LIVE`** and claim both baths stayed positive. The full validator rejects both edited records. [Predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1932) · [Basis](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1980) |
| Additional Low 1 | **CLOSED** | The corrected calibration comment gives the exact distinction. Probe 26’s measured weight `16.00000000155562` gives `9.559698927763987`. The analytic weight `16` gives `9.559698928481179`. [Calibration](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:145) · [Probe 26 handoff](/var/projects/toy_physics/research/substructure_gates/results/probe26_3d_stage3_grain_tegr_origin_results.json:382) |
| Additional Low 2 | **CLOSED** | Setting `dv_additive = 0.125` on each branch prints `add dv=0.125` on both the N9 and N12 lines. [Formatter](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:3051) |

## Two additional Low findings

- **The cold-deficit threshold disagrees with its basis.** The builder tests `> 0.20`, the validator admits `0.25`, and the basis claims `>25%`. A self-consistent edit to exactly `0.25` returns **`(True, True)`** and prints `0.2500 (>25%)`. [Builder predicate](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1929) · [Basis](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:1977) · [Validator](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2493)
- **The module introduction still calls the numerical cutoff the pinned value for this calculation.** Line 19 gives `9.559698927763987`, while the calculation and saved P35B result use `9.559698928481179`. The corrected calibration comment resolves which number was used. [Introduction](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:19) · [Saved calibration](/var/projects/toy_physics/research/substructure_gates/results/probe35_3d_stage3_kt5_dynamical_resting_weight_results.json:366)

## Integrity and execution boundary

All three supplied SHA-256 hashes matched exactly. The Probe 23 and 26 reference files matched their Git blobs at `0941698bc0f2ed912c7c92018027abccdf505512`. The AST contained **0 asserts and 0 direct RNG calls**. Fresh import, offline validation, and formatting produced **0 warnings** under both `python3` and `python3 -IB`. Both reproduced all **2,483 stdout bytes**.

The recorded guarded production run used `python3 -I`, exited `0`, recorded zero warnings, and produced empty stderr and identical stdout. Fresh end-to-end warning counts under the two requested invocations remain unverified because the guard requires a writable run directory and the systemd user bus was inaccessible. No repository files were changed and no commit was made. [Guarded invocation](/var/projects/toy_physics/_scratch/s11c/probe35_v3_run1/invocation.json) · [Outcome](/var/projects/toy_physics/_scratch/s11c/probe35_v3_run1/outcome.json)

<details>
<summary>Read-only reproduction commands for the open findings</summary>

Run from the repository root. Each edit starts with a fresh copy of the pinned JSON. The first six yield `(True, True)`. In the second, Cauchy–Schwarz applied to \(J=3v_w^2\) and \(\dot q_{\rm col}=-1.5v_w\) requires input energy of at least `0.5728861423685347`, versus the unchanged `0.12715980441449756`. The fourth produces an endpoint residual of `5.0071391467425233e-11` against a reported maximum of `7.817981288391063e-14`. [DC equations](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:490) · [Event checks](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2254) · [Residual tolerance](/var/projects/toy_physics/research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py:2320)

```bash
python3 -IB - <<'PY'
import json, runpy
from pathlib import Path

script = next(Path("research/substructure_gates/utils").glob("probe_3d_stage3_kt5_*.py"))
p = runpy.run_path(str(script))
for edit in (
    "r.update(J_bulk_end=0, dP_b_end=0, v_w_end=0)",
    "h.update(q_col_end=3.0)",
    "k.update(E_bulk_in_at_t_neg=k['E_bulk_in'])",
    "r['rho_r_end'] += 5e-11",
    "r.update(max_friedmann_resid=5e-12)",
    "k.update(t_neg_rad=0.55); c['matrix']=matrix()",
    "a['cases']=dict.fromkeys('1234567', dict(mode='unrun', Nz=0, t_end=0, S_end=0, min_rho_r=0, max_friedmann_resid=0)); a['passed']=c['passed']=False; d.update(n_passed=1, run_valid=False)",
    "h.update(min_rho_r=0.01); print(g2())",
    "h.update(min_rho_r=None); k.update(min_rho_r=None); print(g2())",
    "dv=k['dV_actual_at_t_neg']; k.update(weinberg_deficit_at_t_neg=.25, rho_vac_at_t_neg=-dv/4, E_valve_work_at_t_neg=-3*dv/4); c['matrix']=matrix(); print(c['matrix'][wind]['G1_Dynamic_dV_Cancel']['basis'])",
):
    d = json.loads(p["RESULTS_JSON"].read_bytes())
    a, b, c = (d["modules"][m] for m in ("P35A", "P35B", "P35C"))
    r, h, k = (a["cases"][m] for m in (
        "5A1_reflecting_mustfail", "5A2_dc_wind_hot_fine", "5A2_dc_wind_cold"))
    wind = "5A2_steady_wind_dc"
    def matrix(): return p["_build_p35c_matrix"](a, b, c["sympy"], c["cases"])
    def g2(): return matrix()[wind]["G2_Energy_Positivity"]
    exec(edit)
    print(p["validate_results_dict"](d))
PY

sed -n '18,19p;145,152p' research/substructure_gates/utils/probe_3d_stage3_kt5_dynamical_resting_weight.py
```

</details>