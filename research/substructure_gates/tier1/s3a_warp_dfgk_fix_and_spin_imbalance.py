#!/usr/bin/env python3
"""
Sprint 3A (Tier-1 Physics Kill-Screen):
Corrected DFGK Sturm-Liouville Scalar-Metric Stability Spectrum (V = r^2 - r' - q),
Box-Size / Grid Convergence (Bound State vs Gapless Continuum), AND Direct Shooting
Test of Spin-DOF Imbalance delta_s (Zero Bare C, g_odd = 0).

Fixes every S2B audit finding:
  1. Uses exact DFGK potential V_correct = r^2 - r' - q (r = phi''/phi' - A',
     q = 4 A'' - 4 A' phi''/phi'), verifies exact operator factorization
     V_correct == S^2 - S' - 2 A'' (S = phi''/phi' + A') to < 1e-13, and fixes
     the mixed Einstein constraint comment: psi' + 2 A' psi = -(K/(3M)) phi' delta_phi.
  2. Replaces linear np.interp with high-resolution CubicSpline w-reconstruction so
     background Hamiltonian, scalar EOM, and DFGK zero-mode identity residuals drop to ~1e-6.
  3. Runs box-size convergence W_box in {18, 25, 32, 40} and Nw in {401, 801} to separate
     a discrete localized breathing mode from the gapless RS-like continuum starting at m^2 = 0.
  4. Directly shoots delta_s across the full valid window where 5 extrema exist, V_L, V_R < 0,
     and max(V_bL, V_bR) > 0 (never waiting for max(V_L, V_R) to cross 0 first).
  5. Paired MUST-FAIL controls: wrong-sign V_wrong = r^2 + r' - q (reproducing S2B's bug)
     and negative spin imbalance delta_s = -0.02.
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
import scipy.integrate as sint
import scipy.interpolate as sinterp
import scipy.linalg as sla
import scipy.optimize as sopt

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.lib import grain_lab as gl
from research.substructure_gates.tier1 import s2b_microscopic_vac_offset_and_warp_stability as s2b


def shoot_spline_hiacc(
    v_sp: sinterp.CubicSpline, ext: dict[str, float], C_add: float, K_stiff: float, M_grav: float, eps: float = 1e-6
) -> dict[str, Any]:
    """High-accuracy P(phi) shooting starting at eps = 1e-6 from phi_L, phi_R so w extends past +-70."""
    U_L = ext["V_L"] + C_add
    U_R = ext["V_R"] + C_add
    if U_L >= 0.0 or U_R >= 0.0 or max(ext["V_bL"], ext["V_bR"]) + C_add <= 0.0:
        return {"ok": False, "reason": "sign_obstruction"}
    coef = math.sqrt(4.0 * K_stiff / (3.0 * M_grav))
    P_L0, P_R0 = math.sqrt(-U_L), -math.sqrt(-U_R)

    def _c2(P_e: float, d2_e: float) -> float:
        b = 2.0 * (coef ** 2) * abs(P_e)
        return (-b + math.sqrt(b * b + 8.0 * (coef ** 2) * d2_e)) / 8.0

    def _rhs(ph: float, y: np.ndarray) -> np.ndarray:
        rad = float(v_sp(ph)) + C_add + float(y[0]) ** 2
        return np.array([-coef * math.sqrt(rad)]) if rad > 0.0 else np.array([float("nan")])

    sL = sint.solve_ivp(_rhs, (ext["phi_L"] + eps, ext["phi_M"]), [P_L0 - _c2(P_L0, ext["d2_L"]) * eps * eps], rtol=1e-12, atol=1e-14, dense_output=True)
    sR = sint.solve_ivp(_rhs, (ext["phi_R"] - eps, ext["phi_M"]), [P_R0 + _c2(P_R0, ext["d2_R"]) * eps * eps], rtol=1e-12, atol=1e-14, dense_output=True)
    if (not sL.success) or (not sR.success) or not np.isfinite(sL.y[0, -1]) or not np.isfinite(sR.y[0, -1]):
        return {"ok": False, "reason": "radicand_zero"}
    return {"ok": True, "mismatch": float(sL.y[0, -1] - sR.y[0, -1]), "sL": sL, "sR": sR, "U_L": U_L, "U_R": U_R}


def build_smooth_w_background(
    v_sp: sinterp.CubicSpline,
    ext: dict[str, float],
    C_add: float,
    K_stiff: float,
    M_grav: float,
) -> dict[str, Any]:
    """
    Reconstruct high-accuracy smooth w-space splines (phi(w), A'(w), A(w)) from exact P(phi)
    shooting without any linear-interpolation derivative discontinuities.
    """
    eps = 1e-6
    sol = shoot_spline_hiacc(v_sp, ext, C_add, K_stiff, M_grav, eps=eps)
    if not sol["ok"]:
        raise ValueError(f"Shooting failed: {sol}")

    phi_L, phi_M, phi_R = ext["phi_L"], ext["phi_M"], ext["phi_R"]
    # Dense clustered sampling near endpoints phi_L, phi_R where dw/dphi grows like 1/|phi - phi_e|
    s_u = np.linspace(0.0, 1.0, 2000)
    # Smooth power clustering near endpoints while keeping dense interior coverage
    g_L = phi_L + eps + (phi_M - phi_L - eps) * (s_u ** 2.2)
    g_R = phi_R - eps - (phi_R - phi_M - eps) * ((1.0 - s_u) ** 2.2)
    phi_p = np.concatenate([g_L, g_R[1:]])
    P_p = np.concatenate([sol["sL"].sol(g_L)[0], sol["sR"].sol(g_R)[0][1:]])

    U_p = v_sp(phi_p) + C_add
    rad_p = np.maximum(U_p + P_p ** 2, 1e-30)
    dw_dphi = np.sqrt(K_stiff / (2.0 * rad_p))
    # High-order spline antiderivative for w(phi)
    w_sp_phi = sinterp.CubicSpline(phi_p, dw_dphi).antiderivative()
    w_p = w_sp_phi(phi_p)
    # Exact warp peak w = 0 where P(phi) == 0
    idx0 = int(np.argmin(np.abs(P_p)))
    # Refine phi_0 where P(phi_0) == 0 using CubicSpline
    p_sp_phi = sinterp.CubicSpline(phi_p, P_p)
    lo_i = max(0, idx0 - 2)
    hi_i = min(len(phi_p) - 1, idx0 + 2)
    if P_p[lo_i] * P_p[hi_i] <= 0.0:
        phi_peak = float(sopt.brentq(lambda x: float(p_sp_phi(x)), float(phi_p[lo_i]), float(phi_p[hi_i]), xtol=1e-14))
        w_zero = float(w_sp_phi(phi_peak))
    else:
        phi_peak = float(phi_p[idx0])
        w_zero = float(w_p[idx0])
    w_p = w_p - w_zero

    Ap_p = P_p / math.sqrt(6.0 * M_grav)
    phi_of_w = sinterp.CubicSpline(w_p, phi_p)
    Ap_of_w = sinterp.CubicSpline(w_p, Ap_p)
    A_raw = Ap_of_w.antiderivative()
    A_zero = float(A_raw(0.0))

    def A_of_w(w: np.ndarray) -> np.ndarray:
        return A_raw(w) - A_zero

    # Conformal coordinate z(w) = int_0^w exp(-A(s)) ds
    w_dense = np.linspace(float(w_p[0]), float(w_p[-1]), 4001)
    z_sp = sinterp.CubicSpline(w_dense, np.exp(-A_of_w(w_dense))).antiderivative()
    z0 = float(z_sp(0.0))

    kL = math.sqrt(-(ext["V_L"] + C_add) / (6.0 * M_grav))
    kR = math.sqrt(-(ext["V_R"] + C_add) / (6.0 * M_grav))
    ell_s = 2.0 / (kL + kR)

    return {
        "w_min": float(w_p[0]),
        "w_max": float(w_p[-1]),
        "phi_of_w": phi_of_w,
        "Ap_of_w": Ap_of_w,
        "A_of_w": A_of_w,
        "z_of_w": lambda w: z_sp(w) - z0,
        "phi_peak": phi_peak,
        "k_L": kL,
        "k_R": kR,
        "ell_s": ell_s,
    }


def eval_dfgk_spectrum_on_box(
    bg: dict[str, Any],
    v_sp: sinterp.CubicSpline,
    ext: dict[str, float],
    C_add: float,
    K_stiff: float,
    M_grav: float,
    *,
    W_box: float,
    Nw: int,
    sign_r_prime: float = -1.0,
) -> dict[str, Any]:
    """
    Evaluate corrected DFGK Sturm-Liouville operator on [-W_box, +W_box] with Nw points:
      Parent eq: psi'' - 2 r psi' + q psi = -m^2 e^{-2A} psi,
        s = phi''/phi', r = s - A', q = 4 A'' - 4 A' s.
      Mixed Einstein constraint: psi' + 2 A' psi = -(K / (3 M)) phi' delta_phi.
      Liouville transform psi = (phi' e^{-A}) u =>
        -u'' + V_DFGK(w) u = m^2 e^{-2A} u,
      where EXACT V_correct = r^2 - r' - q (sign_r_prime = -1.0), which factorizes as
        L = (-d/dw + S)(d/dw + S) - 2 A'',  S = s + A'  (V_fac = S^2 - S' - 2 A'').
      Setting sign_r_prime = +1.0 reproduces the S2B wrong-sign MUST-FAIL control!
    """
    w_lim = min(W_box, 0.96 * min(abs(bg["w_min"]), abs(bg["w_max"])))
    w_g = np.linspace(-w_lim, w_lim, Nw)
    h = float(w_g[1] - w_g[0])

    phi_g = bg["phi_of_w"](w_g)
    Ap_g = bg["Ap_of_w"](w_g)
    A_g = bg["A_of_w"](w_g)

    U_g = v_sp(phi_g) + C_add
    Up_g = v_sp.derivative(1)(phi_g)
    Upp_g = v_sp.derivative(2)(phi_g)
    phip_g = np.sqrt(np.maximum(2.0 * (U_g + 6.0 * M_grav * (Ap_g ** 2)) / K_stiff, 1e-30))
    App_g = -(K_stiff / (3.0 * M_grav)) * (phip_g ** 2)
    phipp_g = -4.0 * Ap_g * phip_g + Up_g / K_stiff
    phippp_g = -4.0 * App_g * phip_g - 4.0 * Ap_g * phipp_g + (Upp_g / K_stiff) * phip_g

    # 4th-order interior FD verification of background Hamiltonian & scalar EOM
    d1_4 = (-phi_g[4:] + 8.0 * phi_g[3:-1] - 8.0 * phi_g[1:-3] + phi_g[:-4]) / (12.0 * h)
    d2_4 = (-phi_g[4:] + 16.0 * phi_g[3:-1] - 30.0 * phi_g[2:-2] + 16.0 * phi_g[1:-3] - phi_g[:-4]) / (12.0 * h * h)
    ham_res = float(np.max(np.abs(6.0 * M_grav * (Ap_g[2:-2] ** 2) - 0.5 * K_stiff * (d1_4 ** 2) + U_g[2:-2])))
    eom_res = float(np.max(np.abs(d2_4 + 4.0 * Ap_g[2:-2] * d1_4 - Up_g[2:-2] / K_stiff)))

    s_g = phipp_g / phip_g
    sp_g = phippp_g / phip_g - s_g ** 2
    r_g = s_g - Ap_g
    rp_g = sp_g - App_g
    q_g = 4.0 * App_g - 4.0 * Ap_g * s_g

    V_dfgk = (r_g ** 2) + sign_r_prime * rp_g - q_g

    # Exact factorization identity check: S = s + A' => S^2 - S' - 2 A'' == r^2 - r' - q
    S_g = s_g + Ap_g
    Sp_g = sp_g + App_g
    V_fac = (S_g ** 2) - Sp_g - 2.0 * App_g
    fac_diff = float(np.max(np.abs(V_dfgk - V_fac)))

    # Exact zero-mode identity check: (-d^2/dw^2 + V_DFGK) u_0 == 0 for u_0 = A' e^{-A} / phi'
    u0 = Ap_g * np.exp(-A_g) / phip_g
    u0_d2_4 = (-u0[4:] + 16.0 * u0[3:-1] - 30.0 * u0[2:-2] + 16.0 * u0[1:-3] - u0[:-4]) / (12.0 * h * h)
    u0_res = float(np.max(np.abs(-u0_d2_4 + V_dfgk[2:-2] * u0[2:-2])) / max(1.0, float(np.max(np.abs(V_dfgk[2:-2] * u0[2:-2])))))

    # Generalized Dirichlet Sturm-Liouville eigenproblem on interior points:
    #   (-d^2/dw^2 + V_DFGK) u = m^2 e^{-2A} u
    ni = Nw - 2
    T_mat = np.zeros((ni, ni), dtype=np.float64)
    idx = np.arange(ni)
    T_mat[idx, idx] = 2.0 / (h * h) + V_dfgk[1:-1]
    T_mat[idx[:-1], idx[:-1] + 1] = -1.0 / (h * h)
    T_mat[idx[:-1] + 1, idx[:-1]] = -1.0 / (h * h)
    W_mat = np.diag(np.exp(-2.0 * A_g[1:-1]))
    evs, evecs = sla.eigh(T_mat, W_mat, check_finite=False)

    # Measure core probability and conformal box length z_span = z(+W) - z(-W)
    v0 = evecs[:, 0]
    p0 = (v0 ** 2) * np.exp(-2.0 * A_g[1:-1])
    p0 /= float(np.sum(p0))
    core_prob = float(np.sum(p0[np.abs(w_g[1:-1]) < 8.0]))
    z_span = float(bg["z_of_w"](w_lim) - bg["z_of_w"](-w_lim))

    # Measure H_grad (both warp-centered and V2B phi=0-centered)
    w_phi0 = float(sopt.brentq(lambda w: float(bg["phi_of_w"](w)), -w_lim, w_lim, xtol=1e-12))
    Q_g = K_stiff * (phip_g ** 2)
    T_g = float(np.trapz(Q_g, w_g))
    H_warp = float(2.0 * np.trapz(np.abs(w_g) * Q_g, w_g) / T_g)
    H_phi0 = float(2.0 * np.trapz(np.abs(w_g - w_phi0) * Q_g, w_g) / T_g)

    m0_sq = float(evs[0])
    # Two-sided flat-space tail potentials and exact AdS_5 WKB tunneling exponents S_L, S_R:
    # Asymptotically AdS_5 has conformal Schrödinger threshold m^2 = 0 (V_conf(z) ~ O(z^-2) -> 0),
    # so m_0^2 > 0 is a quasi-localized resonance. Compute S_L and S_R SEPARATELY including exact
    # warp offsets A(-W), A(+W); escape is dominated by the SMALLER action min(S_L, S_R)!
    iL = int(0.05 * Nw)
    iR = int(0.95 * Nw)
    V_tail_L = float(V_dfgk[iL])
    V_tail_R = float(V_dfgk[iR])
    A_tail_L = float(A_g[iL])
    A_tail_R = float(A_g[iR])
    w_tail_L = abs(float(w_g[iL]))
    w_tail_R = abs(float(w_g[iR]))

    def _side_wkb(v_t: float, k_side: float, a_t: float, w_t: float) -> dict[str, Any]:
        # In the asymptotic AdS tail for |w| >= w_t: A(w) = a_t - k_side * (|w| - w_t)
        # => e^{-2 A(w)} = e^{-2 a_t} * exp(2 k_side (|w| - w_t)).
        # Turning point m_0^2 e^{-2 A(w_turn)} = v_t => y0 = (m_0 / sqrt(v_t)) * e^{-a_t} < 1:
        if not (0.0 < m0_sq < v_t):
            return {"V_tail": round(v_t, 6), "k_side": k_side, "S_WKB": 0.0}
        y0 = math.sqrt(m0_sq / v_t) * math.exp(-a_t)
        if y0 >= 1.0:
            return {"V_tail": round(v_t, 6), "k_side": k_side, "S_WKB": 0.0}
        dw_turn = -math.log(y0) / k_side
        w_turn = w_t + dw_turn
        s_root = math.sqrt(1.0 - y0 * y0)
        s_wkb = (math.sqrt(v_t) / k_side) * (math.log((1.0 + s_root) / y0) - s_root)
        return {
            "V_tail": round(v_t, 6),
            "A_at_w_tail": round(a_t, 6),
            "k_side": round(k_side, 8),
            "w_turning_point": round(w_turn, 1),
            "S_WKB": round(s_wkb, 2),
            "log10_width_suppression": round(-2.0 * s_wkb / math.log(10.0), 1),
        }

    wkb_L = _side_wkb(V_tail_L, bg["k_L"], A_tail_L, w_tail_L)
    wkb_R = _side_wkb(V_tail_R, bg["k_R"], A_tail_R, w_tail_R)
    s_min = min(float(wkb_L["S_WKB"]), float(wkb_R["S_WKB"]))
    dom_side = "R" if wkb_R["S_WKB"] <= wkb_L["S_WKB"] else "L"
    wkb_info: dict[str, Any] = {
        "left_tail": wkb_L,
        "right_tail": wkb_R,
        "dominant_escape_side": dom_side,
        "S_WKB_dominant_min": round(s_min, 2),
        "log10_width_suppression_dominant": round(-2.0 * s_min / math.log(10.0), 1),
    }

    return {
        "W_box": round(float(w_lim), 4),
        "Nw": Nw,
        "h_grid": round(h, 6),
        "z_conformal_span": round(z_span, 4),
        "ham_constraint_max_res": ham_res,
        "phi_eom_max_res": eom_res,
        "factorization_max_abs_diff": fac_diff,
        "dfgk_zero_mode_rel_res_4th_order": u0_res,
        "lowest_5_m2_eigs": [float(x) for x in evs[:5]],
        "m0_sq": m0_sq,
        "m0_sq_times_zspan_sq_over_pi2": float(m0_sq * (z_span ** 2) / (math.pi ** 2)),
        "lowest_mode_core_prob_w_lt_8": core_prob,
        "wkb_resonance_tail": wkb_info,
        "ell_s_over_H_grad_warp_center": float(bg["ell_s"] / H_warp),
        "ell_s_over_H_grad_phi0_center_V2B": float(bg["ell_s"] / H_phi0),
        "no_tachyon": bool(m0_sq > 0.0),
    }


def find_5_extrema_wide(v_fn, lo: float = -4.5, hi: float = 4.5) -> dict[str, float] | None:
    """Wide [-4.5, 4.5] 5-extrema finder so spin-imbalance kill is not clipped at [-3, 3]."""
    grid = np.linspace(lo, hi, 601)
    _, dv, _ = v_fn(grid)
    roots = []
    for i in range(len(grid) - 1):
        if dv[i] * dv[i + 1] <= 0.0:
            r = float(sopt.brentq(lambda x: float(v_fn(np.array([x]))[1][0]), float(grid[i]), float(grid[i + 1]), xtol=1e-13))
            v, _, d2 = v_fn(np.array([r]))
            if not roots or abs(r - roots[-1][0]) > 1e-6:
                roots.append((r, float(v[0]), float(d2[0])))
    if len(roots) != 5:
        return None
    return {
        "phi_L": roots[0][0], "V_L": roots[0][1], "d2_L": roots[0][2],
        "phi_bL": roots[1][0], "V_bL": roots[1][1],
        "phi_M": roots[2][0], "V_M": roots[2][1], "d2_M": roots[2][2],
        "phi_bR": roots[3][0], "V_bR": roots[3][1],
        "phi_R": roots[4][0], "V_R": roots[4][1], "d2_R": roots[4][2],
    }


def scan_spin_imbalance_direct(
    p_base: dict[str, Any], mesh5: dict[str, Any], K_stiff: float, M_grav: float
) -> dict[str, Any]:
    """
    Directly scan spin-DOF imbalance delta_s in [0.45, 0.90] where V_1L has 5 extrema on [-4.5, 4.5],
    V_L < 0, V_R < 0, and max(V_bL, V_bR) > 0, running exact P(phi) shooting on EVERY
    valid point (ZERO bare C, g_odd = 0).
    """
    phi_sp = np.linspace(-4.5, 4.5, 1001)

    def _eval_ds(ds: float) -> dict[str, Any]:
        fn = lambda x: s2b.eval_V1L_spin_imbalance(x, p_base, mesh5, ds)
        ext = find_5_extrema_wide(fn)
        if ext is None:
            return {"delta_s": ds, "ok": False, "reason": "lost_5_extrema"}
        vsp = sinterp.CubicSpline(phi_sp, fn(phi_sp)[0])
        sh = s2b.shoot_spline(vsp, ext, 0.0, K_stiff, M_grav)
        out = {
            "delta_s": round(ds, 6),
            "ok": bool(sh["ok"]),
            "reason": sh.get("reason"),
            "V_L": round(ext["V_L"], 6),
            "V_M": round(ext["V_M"], 6),
            "V_R": round(ext["V_R"], 6),
            "V_bmax": round(max(ext["V_bL"], ext["V_bR"]), 6),
            "mismatch": float(sh["mismatch"]) if sh["ok"] else None,
        }
        if sh["ok"]:
            out["_ext"] = ext
            out["_vsp"] = vsp
            out["_sh"] = sh
        return out

    mf_neg = _eval_ds(-0.02)

    grid = np.linspace(0.45, 0.90, 91)
    valid_rows = []
    scan_rows = []
    for ds in grid:
        r = _eval_ds(float(ds))
        scan_rows.append({k: v for k, v in r.items() if not k.startswith("_")})
        if r["ok"]:
            valid_rows.append(r)

    # Also probe finely near the upper edge of the 5-extrema / sign window
    if valid_rows:
        d_last = valid_rows[-1]["delta_s"]
        d_next = min(0.95, d_last + 0.01)
        for ds in np.linspace(d_last, d_next, 21)[1:]:
            r = _eval_ds(float(ds))
            if r["ok"]:
                valid_rows.append(r)
                scan_rows.append({k: v for k, v in r.items() if not k.startswith("_")})

    solved = None
    for i in range(len(valid_rows) - 1):
        m1 = valid_rows[i]["mismatch"]
        m2 = valid_rows[i + 1]["mismatch"]
        if m1 * m2 <= 0.0:
            ds_star = float(
                sopt.brentq(
                    lambda d: _eval_ds(float(d))["mismatch"],
                    valid_rows[i]["delta_s"],
                    valid_rows[i + 1]["delta_s"],
                    xtol=1e-12,
                )
            )
            rf = _eval_ds(ds_star)
            bg_ds = build_smooth_w_background(rf["_vsp"], rf["_ext"], 0.0, K_stiff, M_grav)
            spec_ds = eval_dfgk_spectrum_on_box(bg_ds, rf["_vsp"], rf["_ext"], 0.0, K_stiff, M_grav, W_box=25.0, Nw=401)
            solved = {
                "delta_s_star": ds_star,
                "n_s_over_2nf": 1.0 - ds_star,
                "C_bare_added": 0.0,
                "g_odd": 0.0,
                "V_L": rf["V_L"],
                "V_M": rf["V_M"],
                "V_R": rf["V_R"],
                "V_bmax": rf["V_bmax"],
                "k_L": bg_ds["k_L"],
                "k_R": bg_ds["k_R"],
                "k_ratio_R_over_L": bg_ds["k_R"] / bg_ds["k_L"],
                "ell_s": bg_ds["ell_s"],
                "dfgk_W25": spec_ds,
            }
            break

    # Compact summary of shooting window
    shoot_summary = [
        {"delta_s": r["delta_s"], "V_L": r["V_L"], "V_M": r["V_M"], "V_bmax": r["V_bmax"], "mismatch": round(r["mismatch"], 6)}
        for r in valid_rows[:: max(1, len(valid_rows) // 12)]
    ]
    if valid_rows and shoot_summary[-1]["delta_s"] != valid_rows[-1]["delta_s"]:
        r = valid_rows[-1]
        shoot_summary.append({"delta_s": r["delta_s"], "V_L": r["V_L"], "V_M": r["V_M"], "V_bmax": r["V_bmax"], "mismatch": round(r["mismatch"], 6)})

    first_lost = next((r for r in scan_rows if r["reason"] == "lost_5_extrema"), None)
    return {
        "must_fail_neg_delta_s": {k: v for k, v in mf_neg.items() if not k.startswith("_")},
        "n_valid_shooting_points": len(valid_rows),
        "valid_delta_s_range": [valid_rows[0]["delta_s"], valid_rows[-1]["delta_s"]] if valid_rows else None,
        "mismatch_range_in_window": [
            round(min(r["mismatch"] for r in valid_rows), 6),
            round(max(r["mismatch"] for r in valid_rows), 6),
        ] if valid_rows else None,
        "first_lost_5_extrema": first_lost,
        "shooting_window_samples": shoot_summary,
        "solved": solved,
    }


def main() -> int:
    t0 = time.perf_counter()
    mesh5 = gl.build_5d_mesh(m_perp=16, m_w=16, stencil="hop1")
    K_stiff = 0.25
    M_grav = 200.0
    p002 = gl.default_a1_params(alpha_f=0.002, g_odd=0.0)

    # 1. Exact C* shooting for S1C warped slab (alpha_f = 0.002, g_odd = 0, M_grav = 200)
    phi_sp = np.linspace(-3.0, 3.0, 801)
    v_sp0 = sinterp.CubicSpline(phi_sp, gl.eval_V1L(phi_sp, p002, mesh5)[0])
    ext0 = s2b.find_5_extrema_fn(lambda x: gl.eval_V1L(x, p002, mesh5))
    c_lo = -max(ext0["V_bL"], ext0["V_bR"]) + 1e-6
    c_hi = -max(ext0["V_L"], ext0["V_R"]) - 1e-7
    c_grid = np.unique(np.concatenate([np.linspace(c_lo, c_hi, 41), c_hi - np.geomspace(1e-7, 1e-3, 25)]))
    sh_ok = []
    for c in c_grid:
        s = s2b.shoot_spline(v_sp0, ext0, float(c), K_stiff, M_grav)
        if s["ok"]:
            sh_ok.append((float(c), float(s["mismatch"])))
    br = next((sh_ok[i][0], sh_ok[i + 1][0]) for i in range(len(sh_ok) - 1) if sh_ok[i][1] * sh_ok[i + 1][1] <= 0.0)
    C_star = float(sopt.brentq(lambda c: s2b.shoot_spline(v_sp0, ext0, float(c), K_stiff, M_grav)["mismatch"], br[0], br[1], xtol=1e-13))

    bg0 = build_smooth_w_background(v_sp0, ext0, C_star, K_stiff, M_grav)

    # 2. Box-size & grid convergence sweep on corrected V_DFGK = r^2 - r' - q
    conv_rows = []
    for W_box, Nw in [(18.0, 401), (25.0, 401), (25.0, 801), (32.0, 401), (40.0, 801)]:
        conv_rows.append(eval_dfgk_spectrum_on_box(bg0, v_sp0, ext0, C_star, K_stiff, M_grav, W_box=W_box, Nw=Nw, sign_r_prime=-1.0))

    # 3. MUST-FAIL wrong-sign control: V_wrong = r^2 + r' - q (reproducing S2B bug)
    wrong_sign_ctrl = eval_dfgk_spectrum_on_box(bg0, v_sp0, ext0, C_star, K_stiff, M_grav, W_box=25.0, Nw=401, sign_r_prime=+1.0)

    # 4. Direct spin-DOF imbalance delta_s shooting (ZERO bare C, g_odd = 0)
    spin_res = scan_spin_imbalance_direct(p002, mesh5, K_stiff, M_grav)

    # Classify lowest mode accurately respecting AdS_5 m^2 = 0 continuum threshold:
    # A stable positive plateau m_0^2(W) < V_tail with >80% core weight on W << ell_s is a
    # long-lived QUASI-LOCALIZED BREATHING RESONANCE (exponentially WKB-suppressed tunneling
    # into the AdS_5 m^2=0 continuum at w ~ w_turn >> W), NOT an L^2 discrete bound state!
    m0_18 = next(r["m0_sq"] for r in conv_rows if r["W_box"] == 18.0 and r["Nw"] == 401)
    m0_40 = next(r["m0_sq"] for r in conv_rows if r["W_box"] == 40.0 and r["Nw"] == 801)
    cp_18 = next(r["lowest_mode_core_prob_w_lt_8"] for r in conv_rows if r["W_box"] == 18.0 and r["Nw"] == 401)
    cp_40 = next(r["lowest_mode_core_prob_w_lt_8"] for r in conv_rows if r["W_box"] == 40.0 and r["Nw"] == 801)
    wkb_40 = next(r["wkb_resonance_tail"] for r in conv_rows if r["W_box"] == 40.0 and r["Nw"] == 801)
    all_no_tachyon = all(r["no_tachyon"] for r in conv_rows)
    all_id_clean = all(r["factorization_max_abs_diff"] < 1e-12 and r["dfgk_zero_mode_rel_res_4th_order"] < 1e-4 for r in conv_rows)
    wrong_ctrl_failed_id = wrong_sign_ctrl["dfgk_zero_mode_rel_res_4th_order"] > 1e-3

    mode_nature = (
        "QUASI_LOCALIZED_BREATHING_RESONANCE_NO_TACHYON"
        if (m0_40 > 0.5 * m0_18 and cp_40 > 0.80 and wkb_40.get("S_WKB_dominant_min", 0.0) > 10.0)
        else "GAPLESS_POSITIVE_CONTINUUM_NO_TACHYON"
    )

    out = {
        "sprint": "S3A_corrected_DFGK_stability_and_spin_imbalance_shooting",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "C_star_S1C": C_star,
        "w_background_span": [round(bg0["w_min"], 3), round(bg0["w_max"], 3)],
        "corrected_dfgk_box_convergence": conv_rows,
        "wrong_sign_must_fail_control": {
            "sign_r_prime": +1.0,
            "factorization_max_abs_diff": wrong_sign_ctrl["factorization_max_abs_diff"],
            "dfgk_zero_mode_rel_res_4th_order": wrong_sign_ctrl["dfgk_zero_mode_rel_res_4th_order"],
            "m0_sq_wrong": wrong_sign_ctrl["m0_sq"],
            "detected_as_broken": bool(wrong_ctrl_failed_id),
        },
        "lowest_mode_classification": {
            "m0_sq_W18": m0_18,
            "m0_sq_W40": m0_40,
            "ratio_W40_over_W18": round(m0_40 / max(m0_18, 1e-30), 4),
            "core_prob_W18": round(cp_18, 4),
            "core_prob_W40": round(cp_40, 4),
            "classification": mode_nature,
        },
        "spin_imbalance_direct_shooting_zero_C": spin_res,
        "verdict": (
            f"DFGK_VERIFIED_{mode_nature}_AND_SPIN_{'CLOSED' if spin_res['solved'] is not None else 'NO_CLOSURE'}"
            if (all_no_tachyon and all_id_clean and wrong_ctrl_failed_id and not spin_res["must_fail_neg_delta_s"]["ok"])
            else "DFGK_OR_CONTROL_FAILURE"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
