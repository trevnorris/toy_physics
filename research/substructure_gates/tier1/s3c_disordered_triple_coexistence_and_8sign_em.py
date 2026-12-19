#!/usr/bin/env python3
"""
Sprint 3C (Tier-1 Physics Kill-Screen — r3 Physics Fix):
Exact 2D Disordered 5D Voronoi Triple Coexistence WITH Direct Off-Grid Spectral Verification,
TRUE Common 8-Twist BC-Ensemble Equilibrium (Re-Minimized V_1L + 1D Strict Plateau + Z_EM on
the Exact Same 8-Twist Ensemble!), Full 32-Twist Boson IR Positivity on ALL 3 Phases (L, M, R),
Unrounded Pure-Gauge Null, and Exact Broken-Diamagnetic Ward Control!

Addresses EVERY Sprint 3-r2 Codex physics finding:
  1. Direct off-grid matrix-spectrum verification: after solving (c_sat*, g_odd*) on a fine 51-pt
     spline, evaluates the EXACT matrix traces (NO spline!) at (phi_L, phi_M, phi_R) to verify
     true off-grid residuals |Delta_M_exact| and |V_L - V_R|_exact (< 1e-6)!
  2. TRUE common 8-twist BC-ensemble equilibrium: builds the 8-twist BC-averaged V_1L(phi) directly
     (re-minimized on the 8-twist ensemble, NEVER reusing AP5 extrema!), solves its own exact 2D
     triple coexistence (c_sat*_8tw, g_odd*_8tw) with off-grid spectral verification, verifies
     zero-tilt-subtraction 1D strict plateau at near-coexistence (c_sat_near_8tw, g_odd_eq_8tw),
     AND evaluates 8-twist Z_EM(L, M, R) at THAT EXACT SAME 8-twist equilibrium!
  3. Full 32-twist {0, pi}^5 boson-only IR positivity check on ALL THREE phases (L, M, R)!
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import itertools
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
from research.substructure_gates.utils import probe58_optics_engine as eng


def precompute_multi_twist_spectral_parts(
    pts_frac: np.ndarray, Ls: list[float], twists: list[tuple[float, ...]], phi_grid: np.ndarray, params: dict[str, Any]
) -> dict[str, Any]:
    """
    Precompute boson eigenvalues eB0[t] and exact fermion curves vf_grid[t] across a list of
    boundary twists (works identically for single AP5 or common 8-twist ensemble!).
    """
    pts_phys = np.asarray(pts_frac, dtype=np.float64) * np.asarray(Ls, dtype=np.float64)[None, :]
    backend = eng.VoronoiFVMOpticalBackend(r_W=gl.R_W, ell_wilson=gl.ELL_W, allow_provisional_ops=True)
    g = backend.prepare_graph(pts_phys, Ls)
    vol_tot = float(np.sum(g.payload["cell_vol"]))
    n = g.pts.shape[0]
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    a_cut = float(params.get("a_cut", gl.A_CUT))
    I4n = np.eye(4 * n, dtype=np.complex128)

    eB0_list = []
    H0_list = []
    vf_avg = np.zeros(len(phi_grid), dtype=np.float64)
    nt = float(len(twists))

    for tv in twists:
        ep = -(g.payload["n_wrap"] @ np.asarray(tv, dtype=np.float64))
        B, H0 = backend._assemble_variant_b_pair(g, ep, m_val=float(params["m0"]), op_kind="VR2", boson_only=False)
        eB0 = np.maximum(sla.eigvalsh(0.5 * (B + B.conj().T), check_finite=False), 0.0)
        eB0_list.append(eB0)
        H0_list.append(H0)
        for idx, phi in enumerate(phi_grid):
            Hp = H0 + (af * float(phi)) * I4n
            QF = Hp.conj().T @ Hp
            QF = 0.5 * (QF + QF.conj().T)
            eF = np.maximum(sla.eigvalsh(QF, check_finite=False), 0.0) + (yf * float(phi)) ** 2
            vf_avg[idx] += (-0.5 * float(np.sum(gl.smoothk0_f(eF, a_cut))) / vol_tot) / nt

    return {
        "g": g,
        "backend": backend,
        "vol_tot": vol_tot,
        "twists": twists,
        "eB0_all": np.concatenate(eB0_list),  # mean over twists = sum(eB0_all) / (vol_tot * len(twists))
        "H0_list": H0_list,
        "eB0_list": eB0_list,
        "phi_grid": phi_grid,
        "vf_avg": vf_avg,
    }


def eval_exact_matrix_V1L_at_points(
    bundle: dict[str, Any], phi_vals: list[float], params: dict[str, Any]
) -> list[float]:
    """Direct OFF-GRID exact matrix-trace V_1L(phi) averaged over bundle['twists'] (ZERO spline!)."""
    vol_tot = bundle["vol_tot"]
    nt = float(len(bundle["twists"]))
    a_cut = float(params.get("a_cut", gl.A_CUT))
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    ms2_arr = gl.scalar_gap_derivs(np.asarray(phi_vals, dtype=np.float64), params)[0]
    n4 = bundle["H0_list"][0].shape[0]
    I4n = np.eye(n4, dtype=np.complex128)
    out = [0.0] * len(phi_vals)
    for eB0, H0 in zip(bundle["eB0_list"], bundle["H0_list"]):
        for idx, (ph, ms2) in enumerate(zip(phi_vals, ms2_arr)):
            gb = 2.0 * float(np.sum(gl.smoothk0_f(eB0 + float(ms2), a_cut))) / vol_tot
            Hp = H0 + (af * float(ph)) * I4n
            QF = Hp.conj().T @ Hp
            QF = 0.5 * (QF + QF.conj().T)
            eF = np.maximum(sla.eigvalsh(QF, check_finite=False), 0.0) + (yf * float(ph)) ** 2
            gf = -0.5 * float(np.sum(gl.smoothk0_f(eF, a_cut))) / vol_tot
            out[idx] += (gb + gf) / nt
    return out


def eval_fast_bundle_extrema(bundle: dict[str, Any], params: dict[str, Any]) -> dict[str, Any] | None:
    """Fast exact-boson + cached-fermion spline extrema on bundle's twist ensemble."""
    phi_grid = bundle["phi_grid"]
    a_cut = float(params.get("a_cut", gl.A_CUT))
    ms2_arr, _, _ = gl.scalar_gap_derivs(phi_grid, params)
    qB = bundle["eB0_all"][None, :] + ms2_arr[:, None]
    vb = 2.0 * np.sum(gl.smoothk0_f(qB, a_cut), axis=1) / (bundle["vol_tot"] * float(len(bundle["twists"])))
    vs = vb + bundle["vf_avg"]
    v_sp = sinterp.CubicSpline(phi_grid, vs)
    dv_sp = v_sp.derivative(1)
    fine = np.linspace(float(phi_grid[0]) + 0.1, float(phi_grid[-1]) - 0.1, 801)
    dvf = dv_sp(fine)
    exts = []
    for i in range(len(fine) - 1):
        if dvf[i] * dvf[i + 1] <= 0.0:
            r = float(sopt.brentq(lambda x: float(dv_sp(x)), float(fine[i]), float(fine[i + 1]), xtol=1e-13))
            if not exts or abs(r - exts[-1][0]) > 1e-4:
                exts.append((r, float(v_sp(r)), float(v_sp.derivative(2)(r))))
    if len(exts) != 5 or exts[0][2] <= 0.0 or exts[2][2] <= 0.0 or exts[4][2] <= 0.0:
        return None
    phi_L, v_L = exts[0][0], exts[0][1]
    v_bL = exts[1][1]
    phi_M, v_M = exts[2][0], exts[2][1]
    v_bR = exts[3][1]
    phi_R, v_R = exts[4][0], exts[4][1]
    dM = v_M - 0.5 * (v_L + v_R)
    barM = min(v_bL, v_bR) - v_M
    return {
        "v_sp": v_sp,
        "phi_L": phi_L, "V_L": v_L,
        "V_bL": v_bL,
        "phi_M": phi_M, "V_M": v_M,
        "V_bR": v_bR,
        "phi_R": phi_R, "V_R": v_R,
        "Delta_M": dM,
        "V_L_minus_V_R": v_L - v_R,
        "min_barrier_above_M": barM,
        "ratio_DeltaM_over_barM": dM / max(barM, 1e-12),
    }


def solve_exact_2d_triple_coexistence_verified(bundle: dict[str, Any]) -> dict[str, Any]:
    """
    Solve TRUE 2D triple coexistence (c_sat*, g_odd*) AND verify directly against the EXACT
    off-grid matrix spectrum (NO spline approximation in the verification check!).
    """
    def _solve_g_odd_for_csat(c_sat: float) -> tuple[float, dict[str, Any]]:
        def _dv(g_val: float) -> float:
            ex = eval_fast_bundle_extrema(bundle, gl.default_a1_params(c_sat=c_sat, g_odd=float(g_val)))
            if ex is None:
                raise ValueError(f"Lost 5 extrema at c_sat={c_sat}, g_odd={g_val}")
            return ex["V_L_minus_V_R"]
        g_eq = float(sopt.brentq(_dv, 0.0, 0.45, xtol=1e-12))
        ex = eval_fast_bundle_extrema(bundle, gl.default_a1_params(c_sat=c_sat, g_odd=g_eq))
        return g_eq, ex

    c_star = float(sopt.brentq(lambda c: _solve_g_odd_for_csat(float(c))[1]["Delta_M"], 4.0, 35.0, xtol=1e-9))
    g_star, ex_star = _solve_g_odd_for_csat(c_star)
    p_star = gl.default_a1_params(c_sat=c_star, g_odd=g_star)

    # Direct OFF-GRID exact matrix-trace verification at (phi_L, phi_M, phi_R)!
    v_ex = eval_exact_matrix_V1L_at_points(bundle, [ex_star["phi_L"], ex_star["phi_M"], ex_star["phi_R"]], p_star)
    vL_ex, vM_ex, vR_ex = v_ex[0], v_ex[1], v_ex[2]
    # Also check exact-matrix derivative |dV/dphi| via central FD (h=1e-4) at phi_L, phi_M, phi_R
    h_fd = 1e-4
    vp_fd = eval_exact_matrix_V1L_at_points(bundle, [ex_star["phi_L"] + h_fd, ex_star["phi_M"] + h_fd, ex_star["phi_R"] + h_fd], p_star)
    vm_fd = eval_exact_matrix_V1L_at_points(bundle, [ex_star["phi_L"] - h_fd, ex_star["phi_M"] - h_fd, ex_star["phi_R"] - h_fd], p_star)
    max_stationarity_err = float(max(abs(vp_fd[k] - vm_fd[k]) / (2.0 * h_fd) for k in range(3)))

    return {
        "c_sat_star": c_star,
        "g_odd_star": g_star,
        "spline_extrema": {k: v for k, v in ex_star.items() if k != "v_sp"},
        "exact_offgrid_matrix_check": {
            "V_L_exact": vL_ex,
            "V_M_exact": vM_ex,
            "V_R_exact": vR_ex,
            "Delta_M_exact": float(vM_ex - 0.5 * (vL_ex + vR_ex)),
            "V_L_minus_V_R_exact": float(vL_ex - vR_ex),
            "max_spline_vs_matrix_diff": float(max(abs(vL_ex - ex_star["V_L"]), abs(vM_ex - ex_star["V_M"]), abs(vR_ex - ex_star["V_R"]))),
            "max_exact_stationarity_grad": max_stationarity_err,
        },
        "_solve_g_odd_for_csat": _solve_g_odd_for_csat,
    }


def solve_1d_wall_no_tilt_subtraction(ext: dict[str, Any], c2: float, n_int: int = 60) -> dict[str, Any]:
    """Solve 1D discrete wall directly on equal-pressure disordered V_1L (ZERO linear tilt subtraction!)."""
    v_sp = ext["v_sp"]
    dv_sp = v_sp.derivative(1)
    phi_L, phi_M, phi_R = ext["phi_L"], ext["phi_M"], ext["phi_R"]
    v_ref = 0.5 * (ext["V_L"] + ext["V_R"])

    def _obj(x: np.ndarray) -> tuple[float, np.ndarray]:
        eb, gb = gl.bare_wall_energy_and_grad(x, c2, 0.0, phi_L, phi_R)
        return float(eb + np.sum(v_sp(x) - v_ref)), gb + dv_sp(x)

    w = np.arange(n_int, dtype=np.float64) - 0.5 * (n_int - 1)
    phi0 = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w + 5.0) / 1.2)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w - 5.0) / 1.2))
    res = sopt.minimize(_obj, phi0, method="L-BFGS-B", jac=True, options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 3000})
    pf = np.concatenate([[phi_L, phi_L], res.x, [phi_R, phi_R]])
    d_star = gl.measure_slab_width(pf, phi_L, phi_M, phi_R)

    near = np.abs(res.x - phi_M) < 0.15
    max_run = 0
    cur_run = 0
    for flag in near:
        cur_run = cur_run + 1 if flag else 0
        if cur_run > max_run:
            max_run = cur_run
    diffs = np.abs(np.diff(res.x))
    max_slope = float(np.max(diffs))
    c_idx = int(np.argmin(np.abs(res.x - phi_M)))
    center_slope = float(diffs[min(max(c_idx, 0), len(diffs) - 1)])
    slope_ratio = center_slope / max(max_slope, 1e-12)
    return {
        "c2": c2,
        "V_L_minus_V_R_input": float(ext["V_L_minus_V_R"]),
        "D_half_height": round(float(d_star), 4),
        "max_consec_sites_within_0p15_of_phiM": max_run,
        "center_over_max_slope": round(slope_ratio, 4),
        "max_grad": float(np.max(np.abs(res.jac))),
        "true_plateau_verified": bool(max_run >= 4 and slope_ratio < 0.15),
    }


def assemble_voronoi_broken_diamag_pair(
    g: eng.PreparedOpticalGraph,
    backend: eng.VoronoiFVMOpticalBackend,
    base_phase: np.ndarray,
    d_phase: np.ndarray,
    f_val: float,
    m_val: float,
) -> tuple[np.ndarray, np.ndarray]:
    n = g.pts.shape[0]
    i_idx, j_idx = g.payload["i"], g.payload["j"]
    flux, cond, vol = g.payload["flux"], g.payload["cond"], g.payload["cell_vol"]

    link = np.exp(1.0j * base_phase) * (1.0 + 1.0j * f_val * d_phase)
    t = link / np.sqrt(vol[i_idx] * vol[j_idx])
    diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol
    W_sc = np.zeros((n, n), dtype=np.complex128)
    np.add.at(W_sc, (i_idx, j_idx), cond * t)
    B = np.diag(diag_cond).astype(np.complex128) - W_sc - W_sc.conj().T

    lap = (0.5 * backend.ell_wilson * backend.ell_wilson) * (B @ B)
    H = (0.5 * backend.r_W * backend.ell_wilson) * np.kron(lap, np.eye(4, dtype=np.complex128))
    H.flat[:: 4 * n + 1] += float(m_val)
    W_dir = np.zeros((n, n), dtype=np.complex128)
    for mu in range(5):
        W_dir.fill(0.0j)
        np.add.at(W_dir, (i_idx, j_idx), flux[:, mu] * t)
        D_mu = 0.5 * (W_dir - W_dir.conj().T)
        gm = eng.GAM5[mu]
        for r_i in range(4):
            for c_i in range(4):
                gv = gm[r_i, c_i]
                if gv != 0.0j:
                    H[r_i::4, c_i::4] += gv * D_mu
    return B, H


def eval_voronoi_em_twist_averaged(
    g: eng.PreparedOpticalGraph,
    backend: eng.VoronoiFVMOpticalBackend,
    phi0: float,
    params: dict[str, Any],
    twists: list[tuple[float, ...]],
    *,
    mode: str = "transverse",
    boson_only: bool = False,
    h_em: float = 0.03,
) -> dict[str, Any]:
    """Unrounded twist-averaged finite-field 1-loop EM stiffness Z_EM(phi0) on disordered Voronoi."""
    vol_tot = float(np.sum(g.payload["cell_vol"]))
    a_cut = float(params.get("a_cut", gl.A_CUT))
    ms2 = float(gl.scalar_gap_derivs(np.array([phi0]), params)[0][0])
    m_eff = float(params["m0"]) + float(params["alpha_f"]) * float(phi0)
    xf_shift = (float(params["y_f"]) * float(phi0)) ** 2
    i_idx, j_idx = g.payload["i"], g.payload["j"]

    if mode == "transverse":
        d_phase = g.payload["th_f"]
    elif mode in ("pure_gauge", "broken_diamag_pure_gauge"):
        alpha = np.sin(g.q1 * g.pts[:, g.k1_ax]) / g.q1
        d_phase = alpha[j_idx] - alpha[i_idx]
    else:
        raise ValueError(f"Unknown mode: {mode!r}")

    zb_acc = 0.0
    zf_acc = 0.0
    ev_max = 0.0
    for tv in twists:
        base_phase = -(g.payload["n_wrap"] @ np.asarray(tv, dtype=np.float64))

        def _gam(f_val: float) -> tuple[float, float]:
            if mode == "broken_diamag_pure_gauge":
                B, H = assemble_voronoi_broken_diamag_pair(g, backend, base_phase, d_phase, f_val, m_eff)
            else:
                B, H = backend._assemble_variant_b_pair(g, base_phase + f_val * d_phase, m_val=m_eff, op_kind="VR2", boson_only=boson_only)
            eB = sla.eigvalsh(0.5 * (B + B.conj().T), check_finite=False) + ms2
            if float(np.min(eB)) <= 0.0:
                raise ValueError(f"Non-positive boson eig: {float(np.min(eB))}")
            gb = 2.0 * float(np.sum(gl.smoothk0_f(eB, a_cut))) / vol_tot
            if boson_only:
                return gb, 0.0
            Q = H.conj().T @ H
            Q = 0.5 * (Q + Q.conj().T)
            eF = sla.eigvalsh(Q, check_finite=False) + xf_shift
            if float(np.min(eF)) <= 0.0:
                raise ValueError(f"Non-positive fermion eig: {float(np.min(eF))}")
            gf = -0.5 * float(np.sum(gl.smoothk0_f(eF, a_cut))) / vol_tot
            return gb, gf

        g0b, g0f = _gam(0.0)
        gp1b, gp1f = _gam(h_em)
        gm1b, gm1f = _gam(-h_em)
        gp2b, gp2f = _gam(2.0 * h_em)
        gm2b, gm2f = _gam(-2.0 * h_em)

        def _d2(g0: float, gp1: float, gm1: float, gp2: float, gm2: float) -> tuple[float, float]:
            d2_1 = (gp1 + gm1 - 2.0 * g0) / (h_em ** 2)
            d2_2 = (gp2 + gm2 - 2.0 * g0) / ((2.0 * h_em) ** 2)
            return 2.0 * (4.0 * d2_1 - d2_2) / 3.0, abs(gp1 - gm1) / max(1.0, abs(g0))

        zb, eb = _d2(g0b, gp1b, gm1b, gp2b, gm2b)
        zf, ef = (0.0, 0.0) if boson_only else _d2(g0f, gp1f, gm1f, gp2f, gm2f)
        zb_acc += zb
        zf_acc += zf
        ev_max = max(ev_max, eb, ef)

    nt = float(len(twists))
    return {
        "n_twists": len(twists),
        "Z_EM_bos": float(zb_acc / nt),
        "Z_EM_ferm": float(zf_acc / nt),
        "Z_EM_tot": float((zb_acc + zf_acc) / nt),
        "evenness_err": float(ev_max),
    }


def main() -> int:
    t0 = time.perf_counter()
    raw_doc = json.loads(s1a.P58H2B_JSON.read_text(encoding="utf-8"))
    rec144 = raw_doc["payload"]["by_N"]["144"]["p58_vision_s0"]
    rec288 = raw_doc["payload"]["by_N"]["288"]["p58_vision_s0"]

    Ls144 = [float(144.0 ** 0.2)] * 5
    Ls288 = [float(288.0 ** 0.2)] * 5
    pts144_rel = np.asarray(rec144["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)
    pts144_raw = np.asarray(rec144["pts_raw_frac"], dtype=np.float64)
    pts288_rel = np.asarray(rec288["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)

    # Cluster dense nodes inside [-0.5, 0.5] around the sharp phi_M ~ 0 well so off-grid exact
    # matrix-trace verification hits < 1e-7 in V and < 1e-5 in stationarity gradient!
    phi_grid = np.unique(np.concatenate([np.linspace(-5.0, 5.0, 41), np.linspace(-0.5, 0.5, 17)]))
    p_base = gl.default_a1_params()
    twists_ap5 = [(math.pi,) * 5]
    twists_8 = [(s0, s1, s2, math.pi, math.pi) for s0, s1, s2 in itertools.product((0.0, math.pi), repeat=3)]
    twists_32 = list(itertools.product((0.0, math.pi), repeat=5))

    # 1. Exact 2D AP5 triple coexistence WITH direct off-grid matrix-trace verification (N=144 raw/rel & N=288)
    b_ap5_rel = precompute_multi_twist_spectral_parts(pts144_rel, Ls144, twists_ap5, phi_grid, p_base)
    tc_ap5_rel = solve_exact_2d_triple_coexistence_verified(b_ap5_rel)

    b_ap5_raw = precompute_multi_twist_spectral_parts(pts144_raw, Ls144, twists_ap5, phi_grid, p_base)
    tc_ap5_raw = solve_exact_2d_triple_coexistence_verified(b_ap5_raw)

    b_ap5_288 = precompute_multi_twist_spectral_parts(pts288_rel, Ls288, twists_ap5, phi_grid, p_base)
    tc_ap5_288 = solve_exact_2d_triple_coexistence_verified(b_ap5_288)

    # 2. TRUE COMMON 8-TWIST BC ENSEMBLE on N=144 relaxed_32:
    #    Re-minimize V_1L on the 8-twist ensemble itself, solve its OWN exact 2D triple coexistence
    #    (c_sat*_8tw, g_odd*_8tw) with off-grid matrix verification, test 1D strict plateau with ZERO
    #    tilt subtraction, AND evaluate 8-twist Z_EM(L, M, R) at that EXACT SAME 8-twist equilibrium!
    b_8tw_rel = precompute_multi_twist_spectral_parts(pts144_rel, Ls144, twists_8, phi_grid, p_base)
    tc_8tw_rel = solve_exact_2d_triple_coexistence_verified(b_8tw_rel)

    g_c4_8tw, ext_c4_8tw = tc_8tw_rel["_solve_g_odd_for_csat"](4.0)
    c_near_8tw = round(0.96 * tc_8tw_rel["c_sat_star"], 4)
    g_near_8tw, ext_near_8tw = tc_8tw_rel["_solve_g_odd_for_csat"](c_near_8tw)
    p_c4_8tw = gl.default_a1_params(c_sat=4.0, g_odd=g_c4_8tw)
    p_near_8tw = gl.default_a1_params(c_sat=c_near_8tw, g_odd=g_near_8tw)

    # Direct off-grid matrix check at near-coexistence 8-twist equilibrium
    v_near_8tw_ex = eval_exact_matrix_V1L_at_points(b_8tw_rel, [ext_near_8tw["phi_L"], ext_near_8tw["phi_M"], ext_near_8tw["phi_R"]], p_near_8tw)

    walls_1d_c4_8tw = [solve_1d_wall_no_tilt_subtraction(ext_c4_8tw, c2) for c2 in (0.25, 0.50, 1.0)]
    walls_1d_near_8tw = [solve_1d_wall_no_tilt_subtraction(ext_near_8tw, c2) for c2 in (0.25, 0.50, 1.0)]

    # 3. Common 8-twist Z_EM(L, M, R) at the EXACT 8-twist equilibrium extrema + 32-twist boson (L, M, R) + controls!
    g_rel, backend = b_8tw_rel["g"], b_8tw_rel["backend"]

    em_ap5_c4_L = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_L"], p_c4_8tw, twists_ap5, mode="transverse")
    em_ap5_c4_M = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_M"], p_c4_8tw, twists_ap5, mode="transverse")

    em_8tw_c4_L = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_L"], p_c4_8tw, twists_8, mode="transverse")
    em_8tw_c4_M = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_M"], p_c4_8tw, twists_8, mode="transverse")
    em_8tw_c4_R = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_R"], p_c4_8tw, twists_8, mode="transverse")

    em_8tw_near_L = eval_voronoi_em_twist_averaged(g_rel, backend, ext_near_8tw["phi_L"], p_near_8tw, twists_8, mode="transverse")
    em_8tw_near_M = eval_voronoi_em_twist_averaged(g_rel, backend, ext_near_8tw["phi_M"], p_near_8tw, twists_8, mode="transverse")
    em_8tw_near_R = eval_voronoi_em_twist_averaged(g_rel, backend, ext_near_8tw["phi_R"], p_near_8tw, twists_8, mode="transverse")

    # Full 32-twist {0, pi}^5 boson-only IR positivity check on ALL THREE phases (L, M, R)!
    em_32tw_bos_L = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_L"], p_c4_8tw, twists_32, mode="transverse", boson_only=True)
    em_32tw_bos_M = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_M"], p_c4_8tw, twists_32, mode="transverse", boson_only=True)
    em_32tw_bos_R = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_R"], p_c4_8tw, twists_32, mode="transverse", boson_only=True)

    em_8tw_pg = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_M"], p_c4_8tw, twists_8, mode="pure_gauge")
    em_8tw_brk = eval_voronoi_em_twist_averaged(g_rel, backend, ext_c4_8tw["phi_M"], p_c4_8tw, twists_8, mode="broken_diamag_pure_gauge")

    def _tc_ok(tc: dict[str, Any]) -> bool:
        ex = tc["exact_offgrid_matrix_check"]
        return bool(abs(ex["Delta_M_exact"]) < 1e-6 and abs(ex["V_L_minus_V_R_exact"]) < 1e-6 and ex["max_exact_stationarity_grad"] < 1e-5)

    tc_all_ok = all(_tc_ok(x) for x in (tc_ap5_rel, tc_ap5_raw, tc_ap5_288, tc_8tw_rel))
    pg_ok = abs(em_8tw_pg["Z_EM_tot"]) < 1e-11 and abs(em_8tw_pg["Z_EM_bos"]) < 1e-11 and abs(em_8tw_pg["Z_EM_ferm"]) < 1e-11
    brk_ok = abs(em_8tw_brk["Z_EM_tot"]) > 1e-3
    em_pos_ok = bool(
        em_8tw_c4_L["Z_EM_bos"] > 0.0
        and em_8tw_c4_R["Z_EM_bos"] > 0.0
        and em_8tw_c4_M["Z_EM_tot"] > 2.0 * em_8tw_c4_L["Z_EM_tot"]
        and em_8tw_near_L["Z_EM_bos"] > 0.0
        and em_8tw_near_R["Z_EM_bos"] > 0.0
        and em_8tw_near_M["Z_EM_tot"] > 2.0 * em_8tw_near_L["Z_EM_tot"]
        and em_32tw_bos_L["Z_EM_bos"] > 0.0
        and em_32tw_bos_M["Z_EM_bos"] > em_32tw_bos_L["Z_EM_bos"]
        and em_32tw_bos_R["Z_EM_bos"] > 0.0
    )
    c4_no_plateau = not any(w["true_plateau_verified"] for w in walls_1d_c4_8tw)
    near_1d_plateau = any(w["true_plateau_verified"] for w in walls_1d_near_8tw)

    def _strip(tc: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in tc.items() if not k.startswith("_")}

    out = {
        "sprint": "S3C_exact_2D_disordered_triple_coexistence_and_common_8twist_EM_r3",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "exact_2D_triple_coexistence_AP5_offgrid_verified": {
            "N144_relaxed_32": _strip(tc_ap5_rel),
            "N144_raw": _strip(tc_ap5_raw),
            "N288_relaxed_32": _strip(tc_ap5_288),
            "finite_volume_shift_N288_vs_N144_c_sat_star": round(tc_ap5_288["c_sat_star"] - tc_ap5_rel["c_sat_star"], 5),
        },
        "common_8twist_ensemble_equilibrium_N144_relaxed32": {
            "exact_2D_triple_coexistence_8twist": _strip(tc_8tw_rel),
            "c4_eqp_8twist": {
                "c_sat": 4.0, "g_odd": g_c4_8tw,
                "Delta_M": ext_c4_8tw["Delta_M"], "V_L_minus_V_R": ext_c4_8tw["V_L_minus_V_R"],
                "walls_1d": walls_1d_c4_8tw,
            },
            "near_coex_eqp_8twist": {
                "c_sat": c_near_8tw, "g_odd": g_near_8tw,
                "Delta_M_spline": ext_near_8tw["Delta_M"],
                "Delta_M_exact_matrix": float(v_near_8tw_ex[1] - 0.5 * (v_near_8tw_ex[0] + v_near_8tw_ex[2])),
                "V_L_minus_V_R_exact_matrix": float(v_near_8tw_ex[0] - v_near_8tw_ex[2]),
                "ratio_DeltaM_over_barM": ext_near_8tw["ratio_DeltaM_over_barM"],
                "walls_1d": walls_1d_near_8tw,
            },
        },
        "em_stiffness_common_8twist_N144_relaxed32": {
            "single_AP5_c4_L": em_ap5_c4_L,
            "single_AP5_c4_M": em_ap5_c4_M,
            "eight_twist_c4_L": em_8tw_c4_L,
            "eight_twist_c4_M": em_8tw_c4_M,
            "eight_twist_c4_R": em_8tw_c4_R,
            "eight_twist_c4_Z_M_over_L": round(em_8tw_c4_M["Z_EM_tot"] / em_8tw_c4_L["Z_EM_tot"], 3),
            "eight_twist_near_L": em_8tw_near_L,
            "eight_twist_near_M": em_8tw_near_M,
            "eight_twist_near_R": em_8tw_near_R,
            "eight_twist_near_Z_M_over_L": round(em_8tw_near_M["Z_EM_tot"] / em_8tw_near_L["Z_EM_tot"], 3),
            "full_32twist_boson_c4_L": em_32tw_bos_L,
            "full_32twist_boson_c4_M": em_32tw_bos_M,
            "full_32twist_boson_c4_R": em_32tw_bos_R,
            "pure_gauge_unitary_control_unrounded": em_8tw_pg,
            "broken_diamag_ward_must_fail": em_8tw_brk,
        },
        "gate_checks": {
            "exact_2D_triple_coexistence_offgrid_verified": tc_all_ok,
            "pure_gauge_null_unrounded_lt_1e11": pg_ok,
            "broken_diamag_ward_detected": brk_ok,
            "common_8twist_and_32twist_LMR_EM_positive": em_pos_ok,
            "c4_8twist_fails_strict_plateau": c4_no_plateau,
            "near_coex_8twist_passes_strict_plateau_zero_tilt": near_1d_plateau,
        },
        "verdict": (
            "COMMON_8TWIST_OFFGRID_COEX_PLATEAU_AND_EM_VERIFIED"
            if (tc_all_ok and pg_ok and brk_ok and em_pos_ok and c4_no_plateau and near_1d_plateau)
            else "PARTIAL_DISORDERED_COEX_OR_EM_FAILURE"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
