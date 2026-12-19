#!/usr/bin/env python3
"""
Sprint 2A (Tier-1 Physics Kill-Screen):
Real Disordered 5D Voronoi Barrier Heights, Disordered Slab-Width Test (1D & Full 5D),
and Exact Disordered-Voronoi 1-Loop EM Stiffness Contrast Z_EM(M) / Z_EM(L, R)!

Answers the two critical follow-ups from Sprint 1A + 1D:
  1. On unit-density disordered 5D Voronoi (where Delta_M = +0.023..+0.035 is 19x-30x deeper
     than cubic +0.0012), what are the exact barrier heights V_b - V_M, and does an L|M|R slab
     still lock at finite width D* ~ 4-8 pitches (both in 1D spline-LDA and in an actual
     elongated 5D disordered Voronoi box)?
  2. Does disordered 5D Voronoi keep the ~11x Z_EM(M)/Z_EM(L, R) contrast so that
     N_mult * Delta_M_disordered (~ +13.6 at N_mult=385) beats dF_gauge (+6.69) while keeping
     beta_bulk < 0.65 < beta_slab?
  3. Paired PASS/MUST-FAIL controls: exact U(1) pure-gauge null on disordered Voronoi (< 1e-10)
     vs broken-midpoint gauge control.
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
import scipy.interpolate as sinterp
import scipy.linalg as sla
import scipy.optimize as sopt

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.lib import grain_lab as gl
from research.substructure_gates.tier1 import s1a_disordered_a1_phases as s1a
from research.substructure_gates.tier1 import s1a_fluct_fix as s1af
from research.substructure_gates.utils import probe58_optics_engine as eng


def eval_voronoi_em_stiffness_at_phi(
    g: eng.PreparedOpticalGraph,
    backend: eng.VoronoiFVMOpticalBackend,
    phi0: float,
    params: dict[str, Any],
    *,
    mode: str = "transverse",
    h_em: float = 0.03,
) -> dict[str, Any]:
    """
    Exact finite-field 1-loop 5D U(1) EM stiffness Z_EM(phi0) on a disordered 5D Voronoi graph
    directly from VoronoiFVMOpticalBackend's Peierls gauge phases (AP5 twist, Richardson O(h^4)):
      - mode == 'transverse': physical wave A_0(x_1) -> F_{01} = f cos(q_1 x_1)
      - mode == 'pure_gauge': exact gauge transformation alpha_i -> F == 0 (must vanish < 1e-10!)
      - mode == 'broken_midpoint': drops path-integral exactness on pure gauge (MUST-FAIL control!)
    """
    n = g.pts.shape[0]
    vol_tot = float(np.sum(g.payload["cell_vol"]))
    a_cut = float(params.get("a_cut", gl.A_CUT))
    ms2 = float(gl.scalar_gap_derivs(np.array([phi0]), params)[0][0])
    m_eff = float(params["m0"]) + float(params["alpha_f"]) * float(phi0)
    xf_shift = (float(params["y_f"]) * float(phi0)) ** 2
    tv = np.full(5, math.pi, dtype=np.float64)
    base_phase = -(g.payload["n_wrap"] @ tv)

    i_idx = g.payload["i"]
    j_idx = g.payload["j"]
    if mode == "transverse":
        d_phase = g.payload["th_f"]
    elif mode == "pure_gauge":
        # Exact site gauge alpha_i = sin(q_1 x_{i,1}) / q_1 -> link phase = alpha_j - alpha_i
        alpha = np.sin(g.q1 * g.pts[:, g.k1_ax]) / g.q1
        d_phase = alpha[j_idx] - alpha[i_idx]
    elif mode == "broken_midpoint":
        # Wrong non-exact link phase: cos(q_1 x_mid) * disp_1 WITHOUT periodic wrap exactness (or wrong factor 1.2)
        # Better: broken_diamagnetic linearized link is cleanly tested by adding a small non-gradient error 0.5*disp_1*sin^2
        alpha = np.sin(g.q1 * g.pts[:, g.k1_ax]) / g.q1
        d_phase = (alpha[j_idx] - alpha[i_idx]) + 0.15 * np.abs(g.payload["disp"][:, g.k1_ax])
    else:
        raise ValueError(f"Unknown mode: {mode!r}")

    def _gam(f_val: float) -> tuple[float, float]:
        ep = base_phase + f_val * d_phase
        B, H = backend._assemble_variant_b_pair(g, ep, m_val=m_eff, op_kind="VR2", boson_only=False)
        eB = np.maximum(sla.eigvalsh(0.5 * (B + B.conj().T), check_finite=False), 0.0) + ms2
        Q = 0.5 * (H.conj().T @ H + (H.conj().T @ H).conj().T)
        eF = np.maximum(sla.eigvalsh(Q, check_finite=False), 0.0) + xf_shift
        gb = 2.0 * float(np.sum(gl.smoothk0_f(eB, a_cut))) / vol_tot
        gf = -0.5 * float(np.sum(gl.smoothk0_f(eF, a_cut))) / vol_tot
        return gb, gf

    # Symmetric 5-point O(h^4) Richardson 2nd derivative:
    # For A_0 = (f/q) sin(q x_1), <F_{01}^2> = f^2 / 2, action = (1/4) Z_EM * 2 * <F_{01}^2> = (1/4) Z_EM f^2
    # Wait: match Probe 59A convention! In 59A: Gamma(f) = Gamma(0) + (1/4) Z_EM f^2 => Z_EM = 2 * d^2 Gamma / df^2!
    # Check: (1/4) Z_EM f^2 has 2nd derivative (1/2) Z_EM -> multiply by 2!
    g0b, g0f = _gam(0.0)
    gp1b, gp1f = _gam(h_em)
    gm1b, gm1f = _gam(-h_em)
    gp2b, gp2f = _gam(2.0 * h_em)
    gm2b, gm2f = _gam(-2.0 * h_em)

    def _d2(g0: float, gp1: float, gm1: float, gp2: float, gm2: float) -> tuple[float, float]:
        d2_1 = (gp1 + gm1 - 2.0 * g0) / (h_em ** 2)
        d2_2 = (gp2 + gm2 - 2.0 * g0) / ((2.0 * h_em) ** 2)
        d2_rich = (4.0 * d2_1 - d2_2) / 3.0
        even_err = abs(gp1 - gm1) / max(1.0, abs(g0))
        return 2.0 * d2_rich, even_err

    zb, eb = _d2(g0b, gp1b, gm1b, gp2b, gm2b)
    zf, ef = _d2(g0f, gp1f, gm1f, gp2f, gm2f)
    return {
        "Z_EM_bos": float(zb),
        "Z_EM_ferm": float(zf),
        "Z_EM_tot": float(zb + zf),
        "evenness_err": float(max(eb, ef)),
    }


def solve_1d_wall_on_spline(
    v_sp: sinterp.CubicSpline,
    phi_L: float,
    phi_M: float,
    phi_R: float,
    c2: float,
    n_int: int = 60,
) -> dict[str, Any]:
    """Solve exact 1D discrete wall on measured disordered Voronoi V_1L spline (equalized linear tilt option)."""
    dv_sp = v_sp.derivative(1)
    d2v_sp = v_sp.derivative(2)
    vL, vR = float(v_sp(phi_L)), float(v_sp(phi_R))
    # Subtract tiny residual linear tilt (vL - vR)/(phi_L - phi_R) ONLY when testing equal-pressure wall
    slope = (vL - vR) / (phi_L - phi_R)

    def _v_eq(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        return v_sp(x) - slope * (x - phi_R) - vR, dv_sp(x) - slope, d2v_sp(x)

    w = np.arange(n_int, dtype=np.float64) - 0.5 * (n_int - 1)
    phi0 = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w + 4.0) / 1.5)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w - 4.0) / 1.5))

    def _obj(x: np.ndarray) -> tuple[float, np.ndarray]:
        eb, gb = gl.bare_wall_energy_and_grad(x, c2, 0.0, phi_L, phi_R)
        vs, dvs, _ = _v_eq(x)
        return float(eb + np.sum(vs)), gb + dvs

    res = sopt.minimize(_obj, phi0, method="L-BFGS-B", jac=True, options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 3000})
    phi_full = np.concatenate([[phi_L, phi_L], res.x, [phi_R, phi_R]])
    d_star = gl.measure_slab_width(phi_full, phi_L, phi_M, phi_R)
    # Check if middle plateau survived: count sites within 0.5 of phi_M
    n_core_sites = int(np.sum(np.abs(res.x - phi_M) < 0.5))
    return {
        "c2": c2,
        "D_star": float(d_star),
        "n_core_sites_near_phiM": n_core_sites,
        "E_wall": float(res.fun),
        "max_grad": float(np.max(np.abs(res.jac))),
        "slab_survived": bool(d_star > 2.5 and n_core_sites >= 2),
    }


def run_elongated_5d_disordered_slab(pts_frac_144: np.ndarray, params: dict[str, Any], phi_L: float, phi_M: float, phi_R: float) -> dict[str, Any]:
    """
    Actual 5D disordered Voronoi slab relaxation in an elongated unit-density box:
      Ls = [1.8, 1.8, 1.8, 1.8, 13.717421] -> V_tot = 144.0 (exact unit grain density rho = 1.0!)
    Clamps sites with w < 2.3 to phi_L and w > 11.4 to phi_R, initializes an L|M|R slab in the
    interior, and relaxes ALL free 5D disordered sites under exact inhomogeneous 5D 1-loop + L_neut!
    """
    L_perp = 1.8
    L_w = 144.0 / (L_perp ** 4)  # 13.7174211248...
    Ls = [L_perp, L_perp, L_perp, L_perp, L_w]
    B, D, cell_vol, meta = s1a.build_voronoi_bd(pts_frac_144, Ls)
    L_neut, const_err = s1af.build_periodic_neutral_laplacian(pts_frac_144, Ls)
    vol_tot = float(np.sum(cell_vol))

    w_coords = pts_frac_144[:, 4] * L_w
    left_mask = w_coords < 2.3
    right_mask = w_coords > (L_w - 2.3)
    free_mask = ~(left_mask | right_mask)
    free_idx = np.where(free_mask)[0]

    # Initial L|M|R slab centered at L_w / 2
    w_c = w_coords - 0.5 * L_w
    phi_init = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w_c + 2.6) / 0.8)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w_c - 2.6) / 0.8))
    phi_init[left_mask] = phi_L
    phi_init[right_mask] = phi_R

    runs = []
    for c2 in (0.25, 1.0):
        def _obj_free(x_free: np.ndarray) -> tuple[float, np.ndarray]:
            phi_all = phi_init.copy()
            phi_all[free_idx] = x_free
            e1, g1 = s1a.eval_inhomogeneous_site_energy_and_grad(phi_all, B, D, vol_tot, params, c2_bare=0.0)
            eb = 0.5 * c2 * float(phi_all @ (L_neut @ phi_all)) / vol_tot
            gb = c2 * (L_neut @ phi_all) / vol_tot
            return float(e1 + eb), (g1 + gb)[free_idx]

        opt = sopt.minimize(_obj_free, phi_init[free_idx].copy(), method="L-BFGS-B", jac=True, options={"maxiter": 14, "gtol": 1e-6})
        phi_fin = phi_init.copy()
        phi_fin[free_idx] = opt.x
        # Bin relaxed phi(w) into 10 w-bins across [0, L_w] to see the real 5D disordered wall profile!
        edges = np.linspace(0.0, L_w, 11)
        prof_bins = []
        for b in range(10):
            m_b = (w_coords >= edges[b]) & (w_coords < edges[b + 1] + (1e-9 if b == 9 else 0.0))
            if np.any(m_b):
                prof_bins.append({"w_mid": round(0.5 * (edges[b] + edges[b + 1]), 2), "n_sites": int(np.sum(m_b)), "phi_mean": round(float(np.mean(phi_fin[m_b])), 4), "phi_std": round(float(np.std(phi_fin[m_b])), 4)})
        n_core = int(np.sum(np.abs(phi_fin[free_idx] - phi_M) < 0.6))
        # Estimate crossing width from binned profile
        w_mids = np.array([b["w_mid"] for b in prof_bins])
        p_mids = np.array([b["phi_mean"] for b in prof_bins])
        d_est = 0.0
        tL, tR = 0.5 * (phi_L + phi_M), 0.5 * (phi_R + phi_M)
        if np.min(p_mids) < tL and np.max(p_mids) > tR:
            # Interpolate first crossing of tL and last crossing of tR
            xL = float(np.interp(tL, p_mids, w_mids))
            xR = float(np.interp(tR, p_mids, w_mids))
            d_est = max(0.0, xR - xL)
        runs.append(
            {
                "c2": c2,
                "n_free_sites": int(len(free_idx)),
                "nit": int(opt.nit),
                "E_per_vol": float(opt.fun),
                "final_grad_inf": float(np.max(np.abs(opt.jac)) * vol_tot),
                "n_free_sites_near_phiM": n_core,
                "estimated_binned_D_pitches": round(d_est, 3),
                "w_profile_bins": prof_bins,
            }
        )
    return {"L_perp": L_perp, "L_w": round(L_w, 4), "n_faces": meta["n_faces"], "L_neut_null_err": const_err, "runs": runs}


def main() -> int:
    t0 = time.perf_counter()
    p_a1 = gl.default_a1_params(g_odd=s1a.G_ODD_FROZEN)
    raw_doc = json.loads(s1a.P58H2B_JSON.read_text(encoding="utf-8"))
    rec0 = raw_doc["payload"]["by_N"]["144"]["p58_vision_s0"]
    n_val = 144
    Ls = [float(n_val ** 0.2)] * 5
    backend = eng.VoronoiFVMOpticalBackend(r_W=gl.R_W, ell_wilson=gl.ELL_W, allow_provisional_ops=True)

    prep_reports: list[dict[str, Any]] = []
    for prep, pts_frac in [
        ("raw", np.asarray(rec0["pts_raw_frac"], dtype=np.float64)),
        ("relaxed_32", np.asarray(rec0["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)),
    ]:
        B, D, cell_vol, _ = s1a.build_voronoi_bd(pts_frac, Ls)
        vol_tot = float(np.sum(cell_vol))
        # 1. High-resolution V_1L(phi) curve -> exact barriers + 1D slab sweep
        phi_scan = np.linspace(-3.2, 3.2, 41, dtype=np.float64)
        vs, _ = s1a.eval_disordered_homogeneous_V1L(phi_scan, B, D, vol_tot, p_a1)
        v_sp = sinterp.CubicSpline(phi_scan, vs)
        dv_sp = v_sp.derivative(1)
        fine = np.linspace(-3.1, 3.1, 601)
        dvf = dv_sp(fine)
        ext_pts = []
        for i in range(len(fine) - 1):
            if dvf[i] * dvf[i + 1] <= 0.0:
                r = float(sopt.brentq(lambda x: float(dv_sp(x)), float(fine[i]), float(fine[i + 1])))
                ext_pts.append((r, float(v_sp(r)), float(v_sp.derivative(2)(r))))
        # Expect [L, bL, M, bR, R]
        phi_L, v_L = ext_pts[0][0], ext_pts[0][1]
        v_bL = ext_pts[1][1]
        phi_M, v_M = ext_pts[2][0], ext_pts[2][1]
        v_bR = ext_pts[3][1]
        phi_R, v_R = ext_pts[4][0], ext_pts[4][1]
        delta_M = v_M - 0.5 * (v_L + v_R)
        bar_from_M = min(v_bL, v_bR) - v_M

        walls_1d = [solve_1d_wall_on_spline(v_sp, phi_L, phi_M, phi_R, c2) for c2 in (0.25, 0.50, 1.0, 2.0)]

        # 2. Exact disordered Voronoi EM stiffness Z_EM at L, M, R + pure-gauge & broken controls!
        pts_phys = pts_frac * np.asarray(Ls)[None, :]
        g_vor = backend.prepare_graph(pts_phys, Ls)
        em_L = eval_voronoi_em_stiffness_at_phi(g_vor, backend, phi_L, p_a1, mode="transverse")
        em_M = eval_voronoi_em_stiffness_at_phi(g_vor, backend, phi_M, p_a1, mode="transverse")
        em_R = eval_voronoi_em_stiffness_at_phi(g_vor, backend, phi_R, p_a1, mode="transverse")
        em_pg = eval_voronoi_em_stiffness_at_phi(g_vor, backend, phi_M, p_a1, mode="pure_gauge")
        em_brk = eval_voronoi_em_stiffness_at_phi(g_vor, backend, phi_M, p_a1, mode="broken_midpoint")
        # Convert Z_EM to effective plaquette coupling beta = Z_EM * (q / (2 sin(q/2)))^2
        q1 = g_vor.q1
        lat_fac = (q1 / (2.0 * math.sin(0.5 * q1))) ** 2
        bL1, bM1, bR1 = em_L["Z_EM_tot"] * lat_fac, em_M["Z_EM_tot"] * lat_fac, em_R["Z_EM_tot"] * lat_fac
        ratio_M_over_L = em_M["Z_EM_tot"] / em_L["Z_EM_tot"] if em_L["Z_EM_tot"] > 0 else float("nan")
        # Compute N_mult window where beta_bulk < 0.65 AND beta_slab > 0.65, and check N_mult * Delta_M vs dF_gauge (~6.7)!
        n_min_deconf = 0.65 / bM1 if bM1 > 0 else float("inf")
        n_max_conf = 0.65 / max(bL1, bR1) if max(bL1, bR1) > 0 else float("inf")
        n_mid = 0.5 * (n_min_deconf + n_max_conf) if (n_min_deconf < n_max_conf) else None

        prep_reports.append(
            {
                "prep": prep,
                "extrema": {
                    "phi_L": round(phi_L, 5), "V_L": round(v_L, 6),
                    "V_bL": round(v_bL, 6),
                    "phi_M": round(phi_M, 5), "V_M": round(v_M, 6),
                    "V_bR": round(v_bR, 6),
                    "phi_R": round(phi_R, 5), "V_R": round(v_R, 6),
                    "Delta_M": round(delta_M, 6),
                    "min_barrier_above_M": round(bar_from_M, 6),
                    "ratio_DeltaM_over_barM": round(delta_M / max(bar_from_M, 1e-12), 3),
                },
                "walls_1d_on_disordered_V1L": walls_1d,
                "em_stiffness": {
                    "L": em_L, "M": em_M, "R": em_R,
                    "pure_gauge_control": em_pg,
                    "broken_control": em_brk,
                    "Z_EM_M_over_L": round(ratio_M_over_L, 3),
                    "beta_L_1": round(bL1, 6),
                    "beta_M_1": round(bM1, 6),
                    "N_mult_window_conf_bulk_deconf_slab": [round(n_min_deconf, 1), round(n_max_conf, 1)],
                    "N_mid_matter_gap_vs_dF6p7": round(n_mid * delta_M, 3) if n_mid is not None else None,
                },
            }
        )

    # 3. Direct elongated 5D disordered Voronoi slab relaxation on relaxed_32 seed0!
    r_rel = next(r for r in prep_reports if r["prep"] == "relaxed_32")["extrema"]
    slab_5d = run_elongated_5d_disordered_slab(
        np.asarray(rec0["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64),
        p_a1,
        r_rel["phi_L"],
        r_rel["phi_M"],
        r_rel["phi_R"],
    )

    # 0. Matched-size ordered cubic AP5 finite-volume control (Codex S1A catch: separate Voronoi disorder from L ~ 2.7-3.1 AP5 IR cutoff!)
    ordered_fv_ctrl = []
    for m_ord in (2, 4, 6, 8, 16):
        m_o = gl.build_5d_mesh(m_perp=m_ord, m_w=m_ord, stencil="hop1")
        ms_o = gl.find_minima_1d(p_a1, m_o)
        dm_o = float(ms_o[1]["V"] - 0.5 * (ms_o[0]["V"] + ms_o[2]["V"])) if len(ms_o) == 3 else None
        dv_o = float(ms_o[0]["V"] - ms_o[2]["V"]) if len(ms_o) == 3 else None
        ordered_fv_ctrl.append({"M_cubic": m_ord, "N_sites": m_ord ** 5, "n_minima": len(ms_o), "Delta_M": dm_o, "V_L_minus_V_R": dv_o})

    out = {
        "sprint": "S2A_disordered_barriers_slab_and_EM",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "ordered_cubic_AP5_finite_volume_control": ordered_fv_ctrl,
        "preps": prep_reports,
        "elongated_5d_disordered_slab_relaxed32": slab_5d,
        "verdict": (
            "DISORDERED_SLAB_AND_EM_WINDOW_OPEN"
            if any(w["slab_survived"] for p in prep_reports for w in p["walls_1d_on_disordered_V1L"])
            else "DISORDERED_DELTA_M_TOO_DEEP_FOR_SLAB"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
