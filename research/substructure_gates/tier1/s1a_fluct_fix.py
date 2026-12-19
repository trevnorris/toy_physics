#!/usr/bin/env python3
"""
Quick 60-second correction for Sprint 1A's local site-fluctuation release on N=144 disordered
5D Voronoi graphs: uses the EXACT periodic un-weighted Voronoi conductance Laplacian
  E_bare(phi) = (c2 / 2) sum_{<ij>} G_{ij} (phi_i - phi_j)^2
so E_bare(const) == 0.0 identically (fixing the AP5-twisted sqrt(v_i)-weighted B bug in S1A's
fluctuation block, while keeping the antiperiodic AP5 matter operators B, D intact).
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np
import scipy.optimize as sopt

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.lib import grain_lab as gl
from research.substructure_gates.tier1 import s1a_disordered_a1_phases as s1a
from research.substructure_gates.utils import probe58_optics_engine as eng


def build_periodic_neutral_laplacian(pts_frac: np.ndarray, Ls: list[float]) -> tuple[np.ndarray, float]:
    """Exact un-weighted periodic Voronoi conductance matrix L_neut: L_neut @ 1 == 0 identically."""
    pts_phys = np.asarray(pts_frac, dtype=np.float64) * np.asarray(Ls, dtype=np.float64)[None, :]
    backend = eng.VoronoiFVMOpticalBackend(r_W=gl.R_W, ell_wilson=gl.ELL_W, allow_provisional_ops=True)
    g = backend.prepare_graph(pts_phys, Ls)
    n = pts_phys.shape[0]
    i_idx = g.payload["i"]
    j_idx = g.payload["j"]
    cond = g.payload["cond"]
    L_neut = np.zeros((n, n), dtype=np.float64)
    np.add.at(L_neut, (i_idx, j_idx), -cond)
    np.add.at(L_neut, (j_idx, i_idx), -cond)
    diag = np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)
    L_neut[np.arange(n), np.arange(n)] += diag
    const_err = float(np.max(np.abs(L_neut @ np.ones(n))))
    return L_neut, const_err


def main() -> int:
    t0 = time.perf_counter()
    p_a1 = gl.default_a1_params(g_odd=s1a.G_ODD_FROZEN)
    raw_doc = json.loads(s1a.P58H2B_JSON.read_text(encoding="utf-8"))
    rec = raw_doc["payload"]["by_N"]["144"]["p58_vision_s0"]
    n_val = 144
    Ls = [float(n_val ** 0.2)] * 5

    # Read exact homogeneous minima found in S1A for N=144 vision_s0
    s1a_res = json.loads((REPO_ROOT / "_scratch/s11c/tier1_sprint1_00_s1a_disordered_a1_phases/stdout").read_text())
    out_preps: list[dict[str, Any]] = []

    for prep, pts_frac in [
        ("raw", np.asarray(rec["pts_raw_frac"], dtype=np.float64)),
        ("relaxed_32", np.asarray(rec["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)),
    ]:
        row = next(r for r in s1a_res["rows"] if r["N"] == 144 and r["seed"] == "p58_vision_s0" and r["prep"] == prep and r["density"] == "unit_rho1")
        B, D, cell_vol, _ = s1a.build_voronoi_bd(pts_frac, Ls)
        L_neut, const_err = build_periodic_neutral_laplacian(pts_frac, Ls)
        vol_tot = float(np.sum(cell_vol))

        def _eg(phi_site: np.ndarray, c2: float = 0.25) -> tuple[float, np.ndarray]:
            e1, g1 = s1a.eval_inhomogeneous_site_energy_and_grad(phi_site, B, D, vol_tot, p_a1, c2_bare=0.0)
            eb = 0.5 * c2 * float(phi_site @ (L_neut @ phi_site)) / vol_tot
            gb = c2 * (L_neut @ phi_site) / vol_tot
            return float(e1 + eb), g1 + gb

        fd_err = None
        if prep == "relaxed_32":
            phi_t = np.full(n_val, row["minima"][1]["phi"]) + 0.05 * np.cos(np.arange(n_val) * 0.37)
            fd_err = gl.verify_fd_gradient(_eg, phi_t, indices=[0, 17, 71], eps=1e-6)

        phases_out: dict[str, Any] = {}
        for pname, mrec in zip(("L", "M", "R"), row["minima"]):
            p0 = np.full(n_val, mrec["phi"], dtype=np.float64)
            e0, g0 = _eg(p0)
            # Relax with c2 = 0.25 (AND test c2 = 0.0 pure 1-loop on relaxed_32!)
            opt = sopt.minimize(_eg, p0, method="L-BFGS-B", jac=True, options={"maxiter": 12, "gtol": 1e-8})
            xr = opt.x
            phases_out[pname] = {
                "phi_homog": float(mrec["phi"]),
                "V_homog": float(e0),
                "V_homog_matches_4N_diff": float(abs(e0 - mrec["V"])),
                "site_grad_inf_at_homog": float(np.max(np.abs(g0)) * vol_tot),
                "site_grad_rms_at_homog": float(np.sqrt(np.mean(g0 ** 2)) * vol_tot),
                "V_relaxed": float(opt.fun),
                "dV_relax": float(opt.fun - e0),
                "phi_relaxed_mean": float(np.mean(xr)),
                "phi_relaxed_std": float(np.std(xr)),
                "phi_relaxed_min": float(np.min(xr)),
                "phi_relaxed_max": float(np.max(xr)),
                "stayed_in_basin": bool(abs(float(np.mean(xr)) - mrec["phi"]) < 0.25 and float(np.std(xr)) < 0.35),
                "nit": int(opt.nit),
                "final_grad_inf": float(np.max(np.abs(opt.jac)) * vol_tot),
            }
        vLr, vMr, vRr = phases_out["L"]["V_relaxed"], phases_out["M"]["V_relaxed"], phases_out["R"]["V_relaxed"]
        out_preps.append(
            {
                "prep": prep,
                "L_neut_const_null_err": const_err,
                "fd_grad_check": fd_err,
                "phases": phases_out,
                "Delta_M_homog": float(row["Delta_M"]),
                "Delta_M_relaxed": float(vMr - 0.5 * (vLr + vRr)),
                "V_L_minus_V_R_homog": float(row["V_L_minus_V_R"]),
                "V_L_minus_V_R_relaxed": float(vLr - vRr),
                "all_3_basins_survived_release": bool(all(phases_out[k]["stayed_in_basin"] for k in ("L", "M", "R"))),
            }
        )

    print(
        json.dumps(
            {
                "sprint": "S1A_fluctuation_release_periodic_Lneut",
                "wall_seconds": round(time.perf_counter() - t0, 2),
                "results": out_preps,
                "verdict": (
                    "ALL_3_DISORDERED_BASINS_STABLE_UNDER_RELEASE"
                    if all(p["all_3_basins_survived_release"] and p["Delta_M_relaxed"] > 0.0 for p in out_preps)
                    else "BASIN_LOSS_UNDER_RELEASE"
                ),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
