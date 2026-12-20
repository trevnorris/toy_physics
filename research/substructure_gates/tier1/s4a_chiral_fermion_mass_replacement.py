#!/usr/bin/env python3
"""
Sprint 4A (Tier-1 Physics Kill-Screen — r2 Complete Chiral Showdown):
Chiral / Light Wall Fermion Mass-Structure Replacement vs. Bulk-Favored Triple Wells!

Tests GPT Pro's exact 2-flavor single-particle mass floor on Probe 59A
(sigma_min >= 0.399587416 on ANY profile via Herm(T_f H) = (y/sqrt(y^2+alpha^2))(m0 + c_W B^2))
against THREE genuinely distinct microscopic fermion mass structures using the EXACT SAME
fermion determinant for BOTH V_1L(phi) and the inhomogeneous wall chiral spectrum:

  0. MF_P59A_2flav_anticomm (MUST-FAIL control):
       H = D + tau_3 (0.40 + 0.05*phi + c_W B^2) + tau_1 (1.10*phi)
       Confirms sigma_min >= 0.399587416 directly on the relaxed wall.
  1. Pure 100%-chiral commuting single-flavor & diagonal-bilayer obstruction scan:
       M(phi) = m0 + y*phi  and  diag(m0 + y*phi, m0 - y*phi) + c_W B^2
       Tests across (r_W, y, c_sat, c_inf) and proves why 100% commuting Wilson inversion
       fails to form bulk-favored 3-phase wells (negative M cancels c_W B^2 across the UV BZ!).
  2. R1_P59A_m0f_zero (zero bare fermion mass in Probe 59A's 2-flavor operator):
       H = D + tau_3 (alpha*phi + c_W B^2) + tau_1 (y*phi)   [m0_ferm = 0!]
       Eliminates the constant T_f floor (Herm(T_f H) = (y/sqrt(y^2+alpha^2)) c_W B^2 -> 0 at k=0),
       tests bulk-favored 3-phase survival + vector-like Dirac mode mass scaling with slab width D!
  3. R2_bilayer_f025 & R3_bilayer_f010 (Z_2-symmetric anomaly-free chiral bilayer embedded in
     multi-multiplet grain medium, canonical r_W = 0.75, c_sat = 4.0, g_odd = 0 IDENTICALLY!):
       Fraction f_ch of flavors carry diagonal chiral bilayer masses diag(mc + y_ch*phi, mc - y_ch*phi) + c_W B^2
       while fraction (1 - f_ch) carry bulk-forming grain mass (0.40 + c_W B^2)^2 + (y_b*phi)^2 (zero odd alpha_f!).
       Checks:
         - Exact Z_2 bulk-favored triple well (V_L == V_R with g_odd = 0, Delta_M > 0);
         - Exact bulk topological index across ALL 16 4D doubler corners (Delta I_+ = +1 on L face,
           Delta I_- = -1 on R face, Delta I_tot = 0, ZERO doubler inversions inside (-W_1, 0));
         - Exponential padding decay sigma_min(N_w) for N_w in {32, 48, 64, 80};
         - Open vs periodic BC compensating anti-wall mode tracking;
         - Exponential slab-width Dirac mass protection under inter-face mixing delta_mix = 0.05;
         - Honest lowest-gap ratio Delta_F(chiral) / Delta_B on inverted bulk side;
         - Disordered 5D Voronoi (N = 144, relaxed_32) 3-phase bulk-favored survival!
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
import scipy.linalg as sla
import scipy.optimize as sopt

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.lib import grain_lab as gl
from research.substructure_gates.tier1 import s1a_disordered_a1_phases as s1a
from research.substructure_gates.utils import probe58_optics_engine as eng


def c_w_from_rw(r_w: float, ell_w: float = gl.ELL_W) -> float:
    return 0.25 * r_w * (ell_w ** 3)


def doubler_corners_4d(stencil: str = "hop1", r_w: float = gl.R_W) -> list[dict[str, Any]]:
    b1_pi = float(gl.stencil_1d_symbols(np.array([math.pi]), stencil=stencil)[0][0])
    cw = c_w_from_rw(r_w)
    out = []
    for n_pi in range(5):
        b_par = float(n_pi) * b1_pi
        out.append({
            "n_pi": n_pi,
            "mult": math.comb(4, n_pi),
            "chi_sign": 1 if (n_pi % 2 == 0) else -1,
            "b_par": b_par,
            "W_n": cw * (b_par ** 2),
        })
    return out


def eval_V1L_model(phi_arr: np.ndarray, spec: dict[str, Any], mesh5: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 5D 1-loop V_1L, V', V'' with unified n_s = 2 n_f normalization across all models."""
    p = np.asarray(phi_arr, dtype=np.float64)
    p2 = p[:, None]
    bp = gl.default_a1_params(
        stencil=spec["stencil"],
        m0=spec["m0_bos"],
        c_sat=spec["c_sat"],
        p_sat=spec.get("p_sat", gl.P_SAT),
        c_inf=spec.get("c_inf", gl.C_INF),
        g_odd=spec.get("g_odd", 0.0),
    )
    ms2, dms2, d2ms2 = gl.scalar_gap_derivs(p2, bp)
    B5 = mesh5["B5_flat"]
    K5 = mesh5["K5_flat"]
    W5 = mesh5["W5_flat"]
    cw = c_w_from_rw(float(spec["r_W"]))
    cWB2 = cw * (B5 ** 2)
    a_cut = float(spec.get("a_cut", gl.A_CUT))

    qB = B5[None, :] + ms2
    vb = (2.0 * gl.smoothk0_f(qB, a_cut)) @ W5
    dvb = (2.0 * gl.smoothk0_df(qB, a_cut) * dms2) @ W5
    d2vb = (2.0 * (gl.smoothk0_d2f(qB, a_cut) * (dms2 ** 2) + gl.smoothk0_df(qB, a_cut) * d2ms2)) @ W5

    kind = spec["kind"]
    if kind in ("p59a_2flav", "p59a_m0f_zero"):
        m0f = 0.0 if kind == "p59a_m0f_zero" else float(spec["m0_ferm"])
        af = float(spec["alpha_f"])
        yf = float(spec["y_f"])
        W0 = m0f + af * p2 + cWB2[None, :]
        qF = K5[None, :] + W0 ** 2 + (yf * p2) ** 2
        dqF = 2.0 * W0 * af + 2.0 * (yf ** 2) * p2
        d2qF = 2.0 * (af ** 2 + yf ** 2)
        vf = (-2.0 * gl.smoothk0_f(qF, a_cut)) @ W5
        dvf = (-2.0 * gl.smoothk0_df(qF, a_cut) * dqF) @ W5
        d2vf = (-2.0 * (gl.smoothk0_d2f(qF, a_cut) * (dqF ** 2) + gl.smoothk0_df(qF, a_cut) * d2qF)) @ W5
        return vb + vf, dvb + dvf, d2vb + d2vf

    if kind in ("single_linear", "bilayer_linear"):
        m0f = float(spec["m0_ferm"])
        y = float(spec["y_f"])
        branches = [(m0f + y * p2, y)] if kind == "single_linear" else [(m0f + y * p2, y), (m0f - y * p2, -y)]
        wf = 2.0 / float(len(branches))
        vf = np.zeros_like(vb)
        dvf = np.zeros_like(dvb)
        d2vf = np.zeros_like(d2vb)
        for M, dM in branches:
            W0 = M + cWB2[None, :]
            qF = K5[None, :] + W0 ** 2
            dqF = 2.0 * W0 * dM
            d2qF = 2.0 * (dM ** 2)
            vf += (-wf * gl.smoothk0_f(qF, a_cut)) @ W5
            dvf += (-wf * gl.smoothk0_df(qF, a_cut) * dqF) @ W5
            d2vf += (-wf * (gl.smoothk0_d2f(qF, a_cut) * (dqF ** 2) + gl.smoothk0_df(qF, a_cut) * d2qF)) @ W5
        return vb + vf, dvb + dvf, d2vb + d2vf

    if kind == "bilayer_in_bulk_medium":
        f_ch = float(spec["f_ch"])
        mc = float(spec["m_ch"])
        ych = float(spec["y_ch"])
        yb = float(spec["y_bulk"])
        m0b_f = float(spec["m0_bulk_ferm"])
        # Chiral bilayer branches: weight f_ch each (total chiral weight = 2 f_ch)
        vf = np.zeros_like(vb)
        dvf = np.zeros_like(dvb)
        d2vf = np.zeros_like(d2vb)
        for sgn in (+1.0, -1.0):
            W0 = mc + sgn * ych * p2 + cWB2[None, :]
            qF = K5[None, :] + W0 ** 2
            dqF = 2.0 * W0 * (sgn * ych)
            d2qF = 2.0 * (ych ** 2)
            vf += (-f_ch * gl.smoothk0_f(qF, a_cut)) @ W5
            dvf += (-f_ch * gl.smoothk0_df(qF, a_cut) * dqF) @ W5
            d2vf += (-f_ch * (gl.smoothk0_d2f(qF, a_cut) * (dqF ** 2) + gl.smoothk0_df(qF, a_cut) * d2qF)) @ W5
        # Bulk-forming symmetric doublet (alpha_f = 0 -> exact Z_2 symmetry!): weight 2*(1 - f_ch)
        wb = 2.0 * (1.0 - f_ch)
        W_bulk = m0b_f + cWB2[None, :]
        qFb = K5[None, :] + W_bulk ** 2 + (yb * p2) ** 2
        dqFb = 2.0 * (yb ** 2) * p2
        d2qFb = 2.0 * (yb ** 2)
        vf += (-wb * gl.smoothk0_f(qFb, a_cut)) @ W5
        dvf += (-wb * gl.smoothk0_df(qFb, a_cut) * dqFb) @ W5
        d2vf += (-wb * (gl.smoothk0_d2f(qFb, a_cut) * (dqFb ** 2) + gl.smoothk0_df(qFb, a_cut) * d2qFb)) @ W5
        return vb + vf, dvb + dvf, d2vb + d2vf

    raise ValueError(f"Unknown model kind: {kind!r}")


def find_extrema_model(spec: dict[str, Any], mesh5: dict[str, Any], phi_lim: float = 4.5) -> dict[str, Any]:
    grid = np.linspace(-phi_lim, phi_lim, 451, dtype=np.float64)
    _, dv, _ = eval_V1L_model(grid, spec, mesh5)
    mins, maxs = [], []
    for i in range(len(grid) - 1):
        if dv[i] * dv[i + 1] <= 0.0:
            root = float(sopt.brentq(lambda x: float(eval_V1L_model(np.array([x]), spec, mesh5)[1][0]), float(grid[i]), float(grid[i + 1]), xtol=1e-13))
            v0, g0, h0 = eval_V1L_model(np.array([root]), spec, mesh5)
            rec = {"phi": root, "V": float(v0[0]), "dV": float(g0[0]), "d2V": float(h0[0])}
            if float(h0[0]) > 0.0 and (not mins or abs(root - mins[-1]["phi"]) > 1e-5):
                mins.append(rec)
            elif float(h0[0]) < 0.0 and (not maxs or abs(root - maxs[-1]["phi"]) > 1e-5):
                maxs.append(rec)
    return {"mins": mins, "maxs": maxs}


def solve_equal_pressure_model(spec: dict[str, Any], mesh5: dict[str, Any]) -> dict[str, Any]:
    if spec["kind"] in ("bilayer_linear", "bilayer_in_bulk_medium"):
        return dict(spec, g_odd=0.0)
    def _diff(g_val: float) -> float:
        ex = find_extrema_model(dict(spec, g_odd=float(g_val)), mesh5)
        if len(ex["mins"]) != 3:
            raise ValueError(f"Expected 3 minima at g_odd={g_val}, got {len(ex['mins'])}")
        return ex["mins"][0]["V"] - ex["mins"][-1]["V"]
    d0 = _diff(0.0)
    if abs(d0) < 1e-13:
        return dict(spec, g_odd=0.0)
    for step in (0.05, 0.15, 0.35, 0.70, 1.40):
        for sgn in (1.0, -1.0):
            cand = sgn * step
            try:
                dc = _diff(cand)
            except ValueError:
                continue
            if d0 * dc < 0.0:
                g_eq = float(sopt.brentq(_diff, min(0.0, cand), max(0.0, cand), xtol=1e-12))
                return dict(spec, g_odd=g_eq)
    raise ValueError(f"Could not bracket equal-pressure g_odd for {spec['name']}")


def relax_1d_wall_model(spec: dict[str, Any], mesh5: dict[str, Any], phi_L: float, phi_M: float, phi_R: float, n_w: int, c2: float = 0.25) -> dict[str, Any]:
    n_int = n_w - 4
    w = np.arange(n_int, dtype=np.float64) - 0.5 * (n_int - 1)
    phi0 = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w + 5.0) / 1.5)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w - 5.0) / 1.5))
    vL = float(eval_V1L_model(np.array([phi_L]), spec, mesh5)[0][0])

    def _obj(x: np.ndarray) -> tuple[float, np.ndarray]:
        eb, gb = gl.bare_wall_energy_and_grad(x, c2, 0.0, phi_L, phi_R)
        v, dv, _ = eval_V1L_model(x, spec, mesh5)
        return float(eb + np.sum(v - vL)), gb + dv

    res = sopt.minimize(_obj, phi0, method="L-BFGS-B", jac=True, options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 3000})
    pf = np.concatenate([[phi_L, phi_L], res.x, [phi_R, phi_R]])
    return {
        "n_w": n_w,
        "D_star": float(gl.measure_slab_width(pf, phi_L, phi_M, phi_R)),
        "E_wall": float(res.fun),
        "max_grad": float(np.max(np.abs(res.jac))),
        "profile": pf,
    }


def eval_chiral_wall_spectrum(profile: np.ndarray, spec: dict[str, Any], *, boundary: str = "open", delta_mix: float = 0.0) -> dict[str, Any]:
    """Exact SVD chiral zero-mode spectrum across ALL 16 4D transverse doubler corners."""
    n_w = len(profile)
    B_w, D_w = gl.build_1d_ops(n_w, stencil=spec["stencil"], boundary=boundary)
    cw = c_w_from_rw(float(spec["r_W"]))
    corners = doubler_corners_4d(stencil=spec["stencil"], r_w=float(spec["r_W"]))
    w_coord = np.arange(n_w, dtype=np.float64) - 0.5 * (n_w - 1)
    edge_mask = np.zeros(n_w, dtype=bool)
    edge_mask[:3] = True
    edge_mask[-3:] = True

    kind = spec["kind"]
    if kind in ("p59a_2flav", "p59a_m0f_zero"):
        m0f = 0.0 if kind == "p59a_m0f_zero" else float(spec["m0_ferm"])
        Y = np.diag(float(spec["y_f"]) * profile)
        min_doub = float("inf")
        k0_modes = []
        for c in corners:
            Bs = B_w + c["b_par"] * np.eye(n_w)
            W0 = np.diag(m0f + float(spec["alpha_f"]) * profile) + cw * (Bs @ Bs)
            Hp = np.block([[D_w + W0, Y], [Y, D_w - W0]])
            Hm = np.block([[-D_w + W0, Y], [Y, -D_w - W0]])
            if c["n_pi"] == 0:
                for chi_lbl, H_op in ((+1, Hp), (-1, Hm)):
                    _, sv, Vt = sla.svd(H_op)
                    v0 = Vt[-1]
                    prob = v0[:n_w] ** 2 + v0[n_w:] ** 2
                    k0_modes.append({
                        "branch": "2flav_coupled",
                        "chi": chi_lbl,
                        "sigma_min": float(sv[-1]),
                        "sigma_2": float(sv[-2]),
                        "w_mean": round(float(np.sum(w_coord * prob)), 3),
                        "edge_weight": round(float(np.sum(prob[edge_mask])), 6),
                    })
            else:
                sv_d = float(min(sla.svdvals(Hp)[-1], sla.svdvals(Hm)[-1]))
                min_doub = min(min_doub, sv_d)
        k0_modes.sort(key=lambda d: d["sigma_min"])
        return {
            "boundary": boundary,
            "n_w": n_w,
            "k0_sigma_min": k0_modes[0]["sigma_min"],
            "min_doubler_sigma": float(min_doub),
            "modes": k0_modes,
        }

    if kind == "bilayer_in_bulk_medium":
        mc = float(spec["m_ch"])
        ych = float(spec["y_ch"])
        m_p = mc + ych * profile
        m_m = mc - ych * profile
        if delta_mix != 0.0:
            Wp = np.diag(m_p) + cw * (B_w @ B_w)
            Wm = np.diag(m_m) + cw * (B_w @ B_w)
            M_mix = delta_mix * np.eye(n_w)
            # EXACT fixed-chirality (chi = +1) 2-flavor scalar-mixing block:
            #   H_+ = [[+D_w + W_+, M_mix], [M_mix, +D_w + W_-]]
            # Right zero mode u_1 of (+D_w + W_+) is localized on the LEFT face, while
            # left zero mode v_2 of (+D_w + W_-) [i.e. right zero mode of (-D_w + W_-)]
            # is localized on the RIGHT face; first-order Dirac mass is delta_mix * |v_2^T u_1|!
            Ap = D_w + Wp
            Am_same_chi = D_w + Wm
            H_mix = np.block([[Ap, M_mix], [M_mix, Am_same_chi]])
            U_mx, sv_m, Vt_mx = sla.svd(H_mix)
            # Identify wall-localized 4D Dirac mode vs open-boundary compensator pair directly via edge_weight!
            def _mode_edge_wt(vec2n: np.ndarray) -> float:
                p = vec2n[:n_w] ** 2 + vec2n[n_w:] ** 2
                return float(np.sum(p[edge_mask]))

            low_modes = []
            for k_idx in (len(sv_m) - 1, len(sv_m) - 2):
                ew_r = _mode_edge_wt(Vt_mx[k_idx])
                ew_l = _mode_edge_wt(U_mx[:, k_idx])
                low_modes.append({
                    "sv": float(sv_m[k_idx]),
                    "right_edge_weight": round(ew_r, 6),
                    "left_edge_weight": round(ew_l, 6),
                    "is_wall_localized": bool(ew_r < 0.05 and ew_l < 0.05),
                })
            wall_modes = [m for m in low_modes if m["is_wall_localized"]]
            edge_modes = [m for m in low_modes if not m["is_wall_localized"]]
            wall_sv = wall_modes[0]["sv"] if wall_modes else float(sv_m[-2])
            edge_sv = edge_modes[0]["sv"] if edge_modes else float(sv_m[-1])

            # Independent first-order perturbation check: delta_mix * |v_2^T u_1|
            _, _, Vt_p = sla.svd(Ap)
            U_m, _, _ = sla.svd(Am_same_chi)
            u1_left_face = Vt_p[-1]
            v2_right_face = U_m[:, -1]
            pert_overlap = abs(float(v2_right_face @ u1_left_face))
            pert_pred = abs(delta_mix) * pert_overlap
            # Check chi = -1 block symmetry as well
            H_mix_m = np.block([[-D_w + Wp, M_mix], [M_mix, -D_w + Wm]])
            sv_mm = sla.svdvals(H_mix_m)
            return {
                "boundary": boundary,
                "n_w": n_w,
                "delta_mix": delta_mix,
                "edge_compensator_sv": edge_sv,
                "wall_dirac_mass_sv_chi_plus": wall_sv,
                "wall_dirac_mass_sv_chi_minus": float(sv_mm[-2]),
                "first_order_overlap_pred": float(pert_pred),
                "wall_exact_over_pert_ratio": round(float(wall_sv / max(pert_pred, 1e-30)), 5),
                "wall_suppression_vs_delta_mix": round(float(wall_sv / abs(delta_mix)), 6),
                "low_mode_localization": low_modes,
            }

        k0_modes = []
        min_doub = float("inf")
        for b_lbl, mv in (("chiral_plus", m_p), ("chiral_minus", m_m)):
            for c in corners:
                Bs = B_w + c["b_par"] * np.eye(n_w)
                W_op = np.diag(mv) + cw * (Bs @ Bs)
                Ap = D_w + W_op
                Am = -D_w + W_op
                if c["n_pi"] == 0:
                    for chi_lbl, A_op in ((+1, Ap), (-1, Am)):
                        _, sv, Vt = sla.svd(A_op)
                        prob = Vt[-1] ** 2
                        k0_modes.append({
                            "branch": b_lbl,
                            "chi": chi_lbl,
                            "sigma_min": float(sv[-1]),
                            "sigma_2": float(sv[-2]),
                            "w_mean": round(float(np.sum(w_coord * prob)), 3),
                            "edge_weight": round(float(np.sum(prob[edge_mask])), 6),
                        })
                else:
                    min_doub = min(min_doub, float(min(sla.svdvals(Ap)[-1], sla.svdvals(Am)[-1])))
        k0_modes.sort(key=lambda d: d["sigma_min"])
        return {
            "boundary": boundary,
            "n_w": n_w,
            "k0_sigma_min": k0_modes[0]["sigma_min"],
            "min_doubler_sigma": float(min_doub),
            "modes": k0_modes,
        }

    raise ValueError(f"Unsupported spectrum kind: {kind!r}")


def verify_ring_identity(spec: dict[str, Any], phi_val: float = 0.7) -> float:
    """Verify real-space 1D antiperiodic ring spectrum matches exact momentum-space q_F(k_w) to < 1e-13."""
    n_w = 16
    B_w, D_w = gl.build_1d_ops(n_w, stencil=spec["stencil"], boundary="antiperiodic")
    cw = c_w_from_rw(float(spec["r_W"]))
    kw = (2.0 * np.arange(n_w, dtype=np.float64) + 1.0) * math.pi / float(n_w) - math.pi
    bw, sw = gl.stencil_1d_symbols(kw, stencil=spec["stencil"])
    if spec["kind"] == "bilayer_in_bulk_medium":
        mv = float(spec["m_ch"]) + float(spec["y_ch"]) * phi_val
        Ap = D_w + mv * np.eye(n_w) + cw * (B_w @ B_w)
        e_r = np.sort(sla.eigvalsh(Ap.T @ Ap))
        e_m = np.sort(sw ** 2 + (mv + cw * (bw ** 2)) ** 2)
        return float(np.max(np.abs(e_r - e_m)))
    m0f = 0.0 if spec["kind"] == "p59a_m0f_zero" else float(spec["m0_ferm"])
    W0 = (m0f + float(spec["alpha_f"]) * phi_val) * np.eye(n_w) + cw * (B_w @ B_w)
    Y = float(spec["y_f"]) * phi_val * np.eye(n_w)
    Hp = np.block([[D_w + W0, Y], [Y, D_w - W0]])
    e_r = np.sort(sla.eigvalsh(Hp.T @ Hp))
    e_m_1 = sw ** 2 + (m0f + float(spec["alpha_f"]) * phi_val + cw * (bw ** 2)) ** 2 + (float(spec["y_f"]) * phi_val) ** 2
    e_m = np.sort(np.concatenate([e_m_1, e_m_1]))
    return float(np.max(np.abs(e_r - e_m)))


def pure_commuting_obstruction_scan(mesh5: dict[str, Any]) -> dict[str, Any]:
    """Systematic scan of 100%-chiral single-flavor & diagonal-bilayer commuting Wilson models."""
    phi = np.linspace(-4.5, 4.5, 91)
    total_tested = 0
    n_3min = 0
    n_bulk_favored_3min = 0
    n_clean_zero_doubler = 0
    samples = []
    for kind in ("single_linear", "bilayer_linear"):
        for rw in (0.75, 1.5, 3.0):
            W1 = c_w_from_rw(rw) * 16.0
            for y in (0.4, 0.8, 1.1, 1.6):
                for c_sat in (1.0, 2.5, 4.0):
                    for c_inf in (0.04, 0.18):
                        total_tested += 1
                        spec = {
                            "name": "scan", "kind": kind, "stencil": "hop1", "r_W": rw,
                            "m0_ferm": 0.40, "m0_bos": 0.40, "y_f": y, "c_sat": c_sat, "c_inf": c_inf, "g_odd": 0.0,
                        }
                        v = eval_V1L_model(phi, spec, mesh5)[0]
                        idx = [i for i in range(1, len(phi) - 1) if v[i] < v[i - 1] and v[i] < v[i + 1]]
                        if len(idx) >= 3:
                            n_3min += 1
                            pL, pM, pR = float(phi[idx[0]]), float(phi[idx[1]]), float(phi[idx[-1]])
                            dm = float(v[idx[1]] - 0.5 * (v[idx[0]] + v[idx[-1]]))
                            if dm > 0.0:
                                n_bulk_favored_3min += 1
                            m_inv = 0.40 + y * pL
                            if dm > 0.0 and (-W1 < m_inv < 0.0):
                                n_clean_zero_doubler += 1
                            if len(samples) < 5:
                                samples.append({"kind": kind, "rw": rw, "y": y, "c_sat": c_sat, "c_inf": c_inf, "dM": round(dm, 6), "m_inv": round(m_inv, 4), "W1": round(W1, 4)})
    return {
        "total_parameter_points_scanned": total_tested,
        "n_with_3_minima": n_3min,
        "n_bulk_favored_3_minima": n_bulk_favored_3min,
        "n_clean_zero_doubler_bulk_favored": n_clean_zero_doubler,
        "sample_3min_points": samples,
        "mechanism_explanation": (
            "Finite-grid null scan (144 points at fixed g_odd = 0, Delta_phi = 0.1) for 100%-chiral "
            "commuting Wilson operators M(phi) + c_W B^2: inverting M(phi) < 0 cancels c_W B^2 across "
            "the UV Brillouin zone, lifting the fermion determinant and suppressing bulk-favored exterior "
            "minima across the scanned window (not a general all-coupling impossibility proof)."
        ),
    }


def disordered_voronoi_bilayer_check(spec: dict[str, Any]) -> dict[str, Any]:
    """Verify 3-phase bulk-favored survival of chiral bilayer + bulk medium on N = 144 relaxed_32 5D Voronoi!"""
    raw_doc = json.loads(s1a.P58H2B_JSON.read_text(encoding="utf-8"))
    rec144 = raw_doc["payload"]["by_N"]["144"]["p58_vision_s0"]
    Ls = [float(144.0 ** 0.2)] * 5
    pts_frac = np.asarray(rec144["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)
    pts_phys = pts_frac * np.asarray(Ls, dtype=np.float64)[None, :]
    backend = eng.VoronoiFVMOpticalBackend(r_W=float(spec["r_W"]), ell_wilson=gl.ELL_W, allow_provisional_ops=True)
    g = backend.prepare_graph(pts_phys, Ls)
    vol_tot = float(np.sum(g.payload["cell_vol"]))
    n = g.pts.shape[0]
    ep = -(g.payload["n_wrap"] @ np.full(5, math.pi, dtype=np.float64))
    B, H_m0 = backend._assemble_variant_b_pair(g, ep, m_val=0.0, op_kind="VR2", boson_only=False)
    eB0 = np.maximum(sla.eigvalsh(0.5 * (B + B.conj().T), check_finite=False), 0.0)
    I4n = np.eye(4 * n, dtype=np.complex128)
    # Precompute bulk-fermion zero-phi H_bulk^dag H_bulk once (alpha_f = 0 => phi enters ONLY as +(y_b phi)^2!)
    Hb = H_m0 + float(spec["m0_bulk_ferm"]) * I4n
    QF_b0 = 0.5 * (Hb.conj().T @ Hb + (Hb.conj().T @ Hb).conj().T)
    eF_b0 = np.maximum(sla.eigvalsh(QF_b0, check_finite=False), 0.0)

    bp = gl.default_a1_params(m0=spec["m0_bos"], c_sat=spec["c_sat"], c_inf=spec.get("c_inf", gl.C_INF), g_odd=0.0)
    f_ch = float(spec["f_ch"])
    mc = float(spec["m_ch"])
    ych = float(spec["y_ch"])
    yb = float(spec["y_bulk"])

    # Exploit exact Z_2 symmetry: scan phi in [0, 3.0] and mirror!
    phi_pos = np.linspace(0.0, 3.0, 31)
    v_pos = []
    for phi in phi_pos:
        ms2 = float(gl.scalar_gap_derivs(np.array([phi]), bp)[0][0])
        vb = 2.0 * float(np.sum(gl.smoothk0_f(eB0 + ms2, gl.A_CUT))) / vol_tot
        # Chiral branches mc + y_ch*phi and mc - y_ch*phi (each weight f_ch/4 on Tr_{4N}, wait:
        # 1 Dirac flavor (4N matrix) contributes -0.5 Tr_{4N} f(QF)/vol_tot, so weight f_ch on 2*f -> -(f_ch/4) Tr_{4N}!)
        # Verify normalization: 2*f_ch flavors total (1 plus + 1 minus, averaged -> each has fraction f_ch/2 of n_f)
        # -> each contributes -(0.5 * f_ch / 2)? NO! Check:
        #   In V_1L_model: vb = +2 <f(qB)>, vf = -f_ch <f(q_+)> - f_ch <f(q_-)> - 2(1 - f_ch) <f(q_bulk)>
        #   On 4N matrix: Tr_{4N} f(QF) / vol_tot == 4 <f(qF)>!
        #   So -f_ch <f(q_+)> == -(f_ch / 4) Tr_{4N} f(QF_+) / vol_tot, and
        #   -2(1 - f_ch) <f(q_bulk)> == -(0.5 * (1 - f_ch)) Tr_{4N} f(QF_bulk) / vol_tot!
        #   Check f_ch = 0: gives -0.5 Tr_{4N} f(QF_bulk) / vol_tot, matching s1a/s3c IDENTICALLY!
        vf = -0.5 * (1.0 - f_ch) * float(np.sum(gl.smoothk0_f(eF_b0 + (yb * phi) ** 2, gl.A_CUT))) / vol_tot
        for sgn in (+1.0, -1.0):
            Hc = H_m0 + (mc + sgn * ych * phi) * I4n
            QFc = 0.5 * (Hc.conj().T @ Hc + (Hc.conj().T @ Hc).conj().T)
            eFc = np.maximum(sla.eigvalsh(QFc, check_finite=False), 0.0)
            vf += -(0.25 * f_ch) * float(np.sum(gl.smoothk0_f(eFc, gl.A_CUT))) / vol_tot
        v_pos.append(vb + vf)
    phi_full = np.concatenate([-phi_pos[:0:-1], phi_pos])
    v_full = np.concatenate([v_pos[:0:-1], v_pos])
    mins = [
        {"phi": round(float(phi_full[i]), 3), "V": round(float(v_full[i]), 6)}
        for i in range(1, len(phi_full) - 1)
        if v_full[i] < v_full[i - 1] and v_full[i] < v_full[i + 1]
    ]
    dM = round(mins[1]["V"] - 0.5 * (mins[0]["V"] + mins[-1]["V"]), 6) if len(mins) == 3 else None
    return {
        "n_pts": 144,
        "prep": "relaxed_32_AP5",
        "n_minima": len(mins),
        "minima": mins,
        "Delta_M_disordered": dM,
        "bulk_favored_3phase": bool(len(mins) == 3 and dM is not None and dM > 0.0),
    }


def evaluate_full_model(spec: dict[str, Any], mesh5: dict[str, Any]) -> dict[str, Any]:
    ring_err = verify_ring_identity(spec)
    spec_eq = solve_equal_pressure_model(spec, mesh5)
    ex = find_extrema_model(spec_eq, mesh5)
    mins = ex["mins"]
    if len(mins) != 3:
        return {"name": spec["name"], "status": f"N_MINIMA_{len(mins)}", "ring_err": ring_err}

    phi_L, phi_M, phi_R = mins[0]["phi"], mins[1]["phi"], mins[2]["phi"]
    V_L, V_M, V_R = mins[0]["V"], mins[1]["V"], mins[2]["V"]
    Delta_M = V_M - 0.5 * (V_L + V_R)
    V_bL = max(m["V"] for m in ex["maxs"] if phi_L < m["phi"] < phi_M)
    V_bR = max(m["V"] for m in ex["maxs"] if phi_M < m["phi"] < phi_R)

    # Exact lowest bulk gaps at phi_L (inverted side)
    bp = gl.default_a1_params(m0=spec["m0_bos"], c_sat=spec["c_sat"], c_inf=spec.get("c_inf", gl.C_INF), g_odd=spec_eq["g_odd"])
    delta_B_L = math.sqrt(max(float(gl.scalar_gap_derivs(np.array([phi_L]), bp)[0][0]), 0.0))
    corners = doubler_corners_4d(spec["stencil"], float(spec["r_W"]))
    W1 = corners[1]["W_n"]

    topo: dict[str, Any] = {"W1_first_doubler": round(W1, 5)}
    if spec["kind"] == "bilayer_in_bulk_medium":
        mc, ych = float(spec["m_ch"]), float(spec["y_ch"])
        branches_t = []
        all_clean = True
        tot_idx = 0
        min_f_gap_L = float("inf")
        for b_lbl, sgn in (("chiral_plus", +1.0), ("chiral_minus", -1.0)):
            mL, mM, mR = mc + sgn * ych * phi_L, mc + sgn * ych * phi_M, mc + sgn * ych * phi_R
            idx_LM, idx_MR, idx_LR = 0, 0, 0
            flips = []
            for c in corners:
                wn = c["W_n"]
                sL = 1 if (mL + wn) > 0.0 else -1
                sM = 1 if (mM + wn) > 0.0 else -1
                sR = 1 if (mR + wn) > 0.0 else -1
                idx_LM += c["mult"] * c["chi_sign"] * ((sM - sL) // 2)
                idx_MR += c["mult"] * c["chi_sign"] * ((sR - sM) // 2)
                idx_LR += c["mult"] * c["chi_sign"] * ((sR - sL) // 2)
                min_f_gap_L = min(min_f_gap_L, abs(mL + wn))
                if c["n_pi"] >= 1 and (sL < 0 or sM < 0 or sR < 0):
                    all_clean = False
                    flips.append(c["n_pi"])
            tot_idx += idx_LR
            branches_t.append({
                "branch": b_lbl, "M_L": round(mL, 5), "M_M": round(mM, 5), "M_R": round(mR, 5),
                "index_L_to_M": idx_LM, "index_M_to_R": idx_MR, "index_L_to_R": idx_LR, "doubler_flips": flips,
            })
        topo.update({
            "total_4d_anomaly_index_L_to_R": tot_idx,
            "zero_doubler_inversions": all_clean,
            "chiral_lowest_gap_at_phiL": round(min_f_gap_L, 5),
            "scalar_lowest_gap_at_phiL": round(delta_B_L, 5),
            "chiral_DeltaF_over_DeltaB_at_phiL": round(min_f_gap_L / delta_B_L, 5),
            "branches": branches_t,
        })
    elif spec["kind"] == "p59a_2flav":
        yf, af, m0f = float(spec["y_f"]), float(spec["alpha_f"]), float(spec["m0_ferm"])
        topo["universal_Tf_mass_floor"] = (yf / math.hypot(yf, af)) * m0f
        topo["zero_doubler_inversions"] = True
    elif spec["kind"] == "p59a_m0f_zero":
        topo["universal_Tf_mass_floor"] = 0.0
        topo["zero_doubler_inversions"] = bool(abs(float(spec["alpha_f"]) * phi_L) < W1)

    pad_ladder = []
    pf_64 = None
    for n_w in (32, 48, 64, 80):
        w_res = relax_1d_wall_model(spec_eq, mesh5, phi_L, phi_M, phi_R, n_w=n_w, c2=0.25)
        sp_o = eval_chiral_wall_spectrum(w_res["profile"], spec_eq, boundary="open")
        if n_w == 64:
            pf_64 = w_res["profile"]
        pad_ladder.append({
            "n_w": n_w,
            "D_star": round(w_res["D_star"], 4),
            "E_wall": round(w_res["E_wall"], 6),
            "max_grad": w_res["max_grad"],
            "open_k0_sigma_min": sp_o["k0_sigma_min"],
            "open_min_doubler_sigma": sp_o["min_doubler_sigma"],
            "top_modes_open": sp_o["modes"][:4],
        })

    per_chk = eval_chiral_wall_spectrum(pf_64, spec_eq, boundary="periodic") if pf_64 is not None else None
    mix_ladder = None
    if pf_64 is not None and spec["kind"] == "bilayer_in_bulk_medium":
        # Multi-width Dirac mass protection test across 3 bare stiffnesses c2 in {0.15, 0.25, 0.45} on N_w = 64!
        mix_ladder = []
        for c2_w in (0.15, 0.25, 0.45):
            w_c2 = relax_1d_wall_model(spec_eq, mesh5, phi_L, phi_M, phi_R, n_w=64, c2=c2_w)
            m_rec = eval_chiral_wall_spectrum(w_c2["profile"], spec_eq, boundary="open", delta_mix=0.05)
            m_rec["c2"] = c2_w
            m_rec["D_star"] = round(w_c2["D_star"], 4)
            mix_ladder.append(m_rec)

    s32 = pad_ladder[0]["open_k0_sigma_min"]
    s80 = pad_ladder[-1]["open_k0_sigma_min"]
    d80 = pad_ladder[-1]["open_min_doubler_sigma"]
    if spec["kind"] == "p59a_2flav":
        status = "MUST_FAIL_FLOOR_CONFIRMED" if s80 >= 0.399587 else "UNEXPECTED_FLOOR_BREACH"
    elif spec["kind"] == "p59a_m0f_zero":
        status = "LIGHT_VECTOR_LIKE_CORE_MODE_NO_FLOOR" if (Delta_M > 0 and s80 < 0.01 and d80 > 0.3) else "FAILED"
    elif spec["kind"] == "bilayer_in_bulk_medium":
        # Require monotone width-increasing suppression of the TRUE wall-localized Dirac mass
        # across c2 = 0.15 -> 0.45 AND agreement with first-order overlap theory (within 10%)!
        mix_monotone = bool(
            mix_ladder is not None
            and mix_ladder[0]["D_star"] < mix_ladder[1]["D_star"] < mix_ladder[2]["D_star"]
            and mix_ladder[2]["wall_dirac_mass_sv_chi_plus"] < mix_ladder[1]["wall_dirac_mass_sv_chi_plus"] < mix_ladder[0]["wall_dirac_mass_sv_chi_plus"]
            and all(0.90 <= m["wall_exact_over_pert_ratio"] <= 1.10 for m in mix_ladder)
            and all(any(lm["is_wall_localized"] for lm in m["low_mode_localization"]) for m in mix_ladder)
        )
        ok_ch = (
            Delta_M > 0.0
            and topo["zero_doubler_inversions"]
            and topo["total_4d_anomaly_index_L_to_R"] == 0
            and s80 < 1e-4
            and s80 < 0.05 * s32
            and d80 > 0.3
            and mix_monotone
        )
        status = "VIABLE_ANOMALY_FREE_CHIRAL_BILAYER_NO_DOUBLERS" if ok_ch else "FAILED"
    else:
        status = "UNKNOWN"

    return {
        "name": spec["name"],
        "kind": spec["kind"],
        "status": status,
        "ring_momentum_identity_err": ring_err,
        "g_odd_eq": round(float(spec_eq["g_odd"]), 8),
        "phi_L_M_R": [round(phi_L, 5), round(phi_M, 5), round(phi_R, 5)],
        "Delta_M": round(Delta_M, 7),
        "min_barrier_above_M": round(min(V_bL, V_bR) - V_M, 7),
        "topology_and_gaps": topo,
        "padding_ladder_open": pad_ladder,
        "periodic_bc_N64_compensating_mode": per_chk,
        "bilayer_dirac_mass_protection_width_ladder_N64": mix_ladder,
    }


def main() -> int:
    t0 = time.perf_counter()
    mesh5 = gl.build_5d_mesh(m_perp=16, m_w=16, stencil="hop1")

    obstruction = pure_commuting_obstruction_scan(mesh5)

    models = [
        # 0. MUST-FAIL control: exact Probe 59A 2-flavor operator
        {
            "name": "MF_P59A_2flav_anticomm",
            "kind": "p59a_2flav",
            "stencil": "hop1",
            "r_W": gl.R_W,
            "m0_bos": 0.40,
            "m0_ferm": 0.40,
            "y_f": 1.10,
            "alpha_f": 0.05,
            "c_sat": 4.0,
        },
        # 1. R1: Probe 59A with m0_ferm = 0 at c_sat = 4.0 AND near-coexistence c_sat = 11.5 (wider slab!)
        {
            "name": "R1a_P59A_m0f_zero_c4",
            "kind": "p59a_m0f_zero",
            "stencil": "hop1",
            "r_W": gl.R_W,
            "m0_bos": 0.40,
            "m0_ferm": 0.0,
            "y_f": 1.10,
            "alpha_f": 0.05,
            "c_sat": 4.0,
        },
        {
            "name": "R1b_P59A_m0f_zero_wide_c11",
            "kind": "p59a_m0f_zero",
            "stencil": "hop1",
            "r_W": gl.R_W,
            "m0_bos": 0.40,
            "m0_ferm": 0.0,
            "y_f": 1.10,
            "alpha_f": 0.05,
            "c_sat": 11.0,
        },
        # 2. R2: Z_2-symmetric anomaly-free chiral bilayer (f_ch = 0.25, canonical r_W = 0.75, c_sat = 4.0, g_odd = 0!)
        {
            "name": "R2_chiral_bilayer_f025_rw075_c4",
            "kind": "bilayer_in_bulk_medium",
            "stencil": "hop1",
            "r_W": gl.R_W,
            "m0_bos": 0.40,
            "m0_bulk_ferm": 0.40,
            "f_ch": 0.25,
            "m_ch": 0.15,
            "y_ch": 0.30,
            "y_bulk": 1.80,
            "c_sat": 4.0,
        },
        # 3. R3: Realistic low chiral fraction with stronger core barrier m_ch = 0.40 (f_ch = 0.10, r_W = 0.75, c_sat = 4.0, g_odd = 0!)
        {
            "name": "R3_chiral_bilayer_f010_mch040_rw075_c4",
            "kind": "bilayer_in_bulk_medium",
            "stencil": "hop1",
            "r_W": gl.R_W,
            "m0_bos": 0.40,
            "m0_bulk_ferm": 0.40,
            "f_ch": 0.10,
            "m_ch": 0.40,
            "y_ch": 0.45,
            "y_bulk": 1.50,
            "c_sat": 4.0,
        },
    ]

    evaluated = [evaluate_full_model(m, mesh5) for m in models]
    disordered_checks = {
        m["name"]: disordered_voronoi_bilayer_check(m)
        for m in models
        if m["kind"] == "bilayer_in_bulk_medium"
    }

    mf_ok = evaluated[0]["status"] == "MUST_FAIL_FLOOR_CONFIRMED"
    obs_ok = obstruction["n_clean_zero_doubler_bulk_favored"] == 0
    r1_ok = all(r["status"] == "LIGHT_VECTOR_LIKE_CORE_MODE_NO_FLOOR" for r in evaluated if r["kind"] == "p59a_m0f_zero")
    bilayer_ok = all(r["status"] == "VIABLE_ANOMALY_FREE_CHIRAL_BILAYER_NO_DOUBLERS" for r in evaluated if r["kind"] == "bilayer_in_bulk_medium")
    dis_ok = all(v["bulk_favored_3phase"] for v in disordered_checks.values())

    out = {
        "sprint": "S4A_chiral_fermion_mass_replacement_r4",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "pure_100pct_commuting_obstruction_scan": obstruction,
        "models": evaluated,
        "disordered_voronoi_bilayer_checks": disordered_checks,
        "gate_checks": {
            "must_fail_p59a_floor_confirmed": mf_ok,
            "pure_100pct_commuting_zero_clean_hits": obs_ok,
            "r1_m0f_zero_breaks_floor": r1_ok,
            "r2_r3_anomaly_free_chiral_bilayers_verified": bilayer_ok,
            "disordered_voronoi_3phase_survived": dis_ok,
        },
        "verdict": (
            "CHIRAL_OBSTRUCTION_AND_ANOMALY_FREE_BILAYER_REPLACEMENT_VERIFIED"
            if (mf_ok and obs_ok and r1_ok and bilayer_ok and dis_ok)
            else "PARTIAL_S4A_FAILURE"
        ),
    }

    out_path = pathlib.Path(__file__).resolve().parent / "results" / "s4a_chiral_fermion_mass_replacement.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "verdict": out["verdict"],
        "obstruction": {k: obstruction[k] for k in ("total_parameter_points_scanned", "n_with_3_minima", "n_bulk_favored_3_minima", "n_clean_zero_doubler_bulk_favored")},
        "models": [
            {
                "name": r["name"],
                "status": r["status"],
                "Delta_M": r.get("Delta_M"),
                "D64": r["padding_ladder_open"][2]["D_star"],
                "s32": r["padding_ladder_open"][0]["open_k0_sigma_min"],
                "s80": r["padding_ladder_open"][-1]["open_k0_sigma_min"],
                "d80": r["padding_ladder_open"][-1]["open_min_doubler_sigma"],
                "mix_ladder": [
                    (m["D_star"], m["wall_suppression_vs_delta_mix"], m["wall_exact_over_pert_ratio"])
                    for m in r["bilayer_dirac_mass_protection_width_ladder_N64"]
                ] if r.get("bilayer_dirac_mass_protection_width_ladder_N64") else None,
            }
            for r in evaluated
        ],
        "disordered": disordered_checks,
        "wall_seconds": out["wall_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
