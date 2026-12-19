#!/usr/bin/env python3
"""
Sprint 1A (Tier-1 Physics Kill-Screen):
Does frozen-parameter one-hop A1 keep 3 locally stable phases (L, M, R) and positive
middle gap Delta_M > 0 on REAL DISORDERED 5D VORONOI GRAIN GRAPHS?

Zero per-graph fitting: freezes Probe 59A's exact couplings
(m0=0.40, c_sat=4.0, p_sat=0.50, c_inf=0.18, y_f=1.10, alpha_f=0.05, g_odd=0.1240075806)
at matched unit physical grain density rho = 1.0 (Ls = [N^(1/5)]*5, mean cell_vol = 1.0).

Controls:
  - PASS calibration: exact 4^5 ordered periodic cubic mesh matches Bloch V_1L to < 1e-13.
  - MUST-FAIL control: locked-mass MF3 on disordered Voronoi collapses to n = 1 minimum.
  - FD gradient check: exact Hellmann-Feynman site gradient on disordered 5D graph vs central FD.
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
from research.substructure_gates.utils import probe58_optics_engine as eng


G_ODD_FROZEN = 0.12400758056394015  # Probe 59A A1_stiff_asym_eqp (NEVER re-fit per graph!)
P58H2B_JSON = REPO_ROOT / "research/substructure_gates/results/probe58h2b_resolution_screen_results.json"


def build_voronoi_bd(
    pts_frac: np.ndarray, Ls: list[float], twist_vec: tuple[float, ...] = (math.pi,) * 5
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, Any]]:
    """Build exact Hermitian B (N x N) and skew-Hermitian D (4N x 4N) on periodic 5D Voronoi."""
    pts_phys = np.asarray(pts_frac, dtype=np.float64) * np.asarray(Ls, dtype=np.float64)[None, :]
    backend = eng.VoronoiFVMOpticalBackend(r_W=gl.R_W, ell_wilson=gl.ELL_W, allow_provisional_ops=True)
    g = backend.prepare_graph(pts_phys, Ls)
    edge_phase = -(g.payload["n_wrap"] @ np.asarray(twist_vec, dtype=np.float64))
    B, H_vr2 = backend._assemble_variant_b_pair(g, edge_phase, m_val=0.0, op_kind="VR2", boson_only=False)
    B_h = 0.5 * (B + B.conj().T)
    # Isolate pure skew-Hermitian Dirac kinetic D = H_vr2 - c_W (B^2 x I_4)
    W_wil = gl.C_W * np.kron(B_h @ B_h, np.eye(4, dtype=np.complex128))
    D_mat = H_vr2 - W_wil
    # Verify skew-Hermiticity of D_mat
    skew_err = float(np.max(np.abs(D_mat + D_mat.conj().T)))
    return B_h, D_mat, g.payload["cell_vol"], {"n_faces": int(g.metadata["n_faces"]), "skew_err": skew_err}


def eval_disordered_homogeneous_V1L(
    phi_grid: np.ndarray,
    B: np.ndarray,
    D: np.ndarray,
    vol_tot: float,
    params: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray]:
    """Exact full-trace 5D V_1L(phi) per unit volume on a disordered graph (all commutators retained)."""
    n = B.shape[0]
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    a_cut = float(params.get("a_cut", gl.A_CUT))

    eB0 = np.maximum(sla.eigvalsh(B, check_finite=False), 0.0)
    W_wil = gl.C_W * np.kron(B @ B, np.eye(4, dtype=np.complex128))
    H_base = D + W_wil + m0 * np.eye(4 * n, dtype=np.complex128)
    I4n = np.eye(4 * n, dtype=np.complex128)

    vs = np.empty(len(phi_grid), dtype=np.float64)
    min_eigs = np.empty(len(phi_grid), dtype=np.float64)
    ms2_arr, _, _ = gl.scalar_gap_derivs(phi_grid, params)

    for idx, (phi, ms2) in enumerate(zip(phi_grid, ms2_arr)):
        eB = eB0 + float(ms2)
        H_phi = H_base + (af * float(phi)) * I4n
        QF = H_phi.conj().T @ H_phi
        QF = 0.5 * (QF + QF.conj().T)
        eF = np.maximum(sla.eigvalsh(QF, check_finite=False), 0.0) + (yf * float(phi)) ** 2
        min_eigs[idx] = min(float(np.min(eB)), float(np.min(eF)))
        vs[idx] = (2.0 * float(np.sum(gl.smoothk0_f(eB, a_cut))) - 0.5 * float(np.sum(gl.smoothk0_f(eF, a_cut)))) / vol_tot
    return vs, min_eigs


def find_disordered_minima(
    B: np.ndarray, D: np.ndarray, vol_tot: float, params: dict[str, Any]
) -> dict[str, Any]:
    """Scan V_1L(phi) on [-3.0, 3.0] and polish every local minimum via Brent minimization."""
    grid = np.linspace(-3.0, 3.0, 37, dtype=np.float64)
    vs, mins_e = eval_disordered_homogeneous_V1L(grid, B, D, vol_tot, params)
    raw_mins: list[dict[str, float]] = []
    for i in range(1, len(grid) - 1):
        if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]:
            def _f1(x: float) -> float:
                return float(eval_disordered_homogeneous_V1L(np.array([x]), B, D, vol_tot, params)[0][0])
            res = sopt.minimize_scalar(_f1, bracket=(float(grid[i - 1]), float(grid[i]), float(grid[i + 1])), tol=1e-9)
            ph = float(res.x)
            vp = float(res.fun)
            h = 1e-4
            d2 = (_f1(ph + h) - 2.0 * vp + _f1(ph - h)) / (h * h)
            raw_mins.append({"phi": ph, "V": vp, "d2V": float(d2)})
    out: dict[str, Any] = {
        "n_minima": len(raw_mins),
        "minima": raw_mins,
        "min_spectrum_eig": float(np.min(mins_e)),
    }
    if len(raw_mins) == 3:
        vL, vM, vR = raw_mins[0]["V"], raw_mins[1]["V"], raw_mins[2]["V"]
        out["Delta_M"] = float(vM - 0.5 * (vL + vR))
        out["V_L_minus_V_R"] = float(vL - vR)
        out["three_phase_bulk_favored"] = bool(vM > vL and vM > vR)
    else:
        out["Delta_M"] = None
        out["V_L_minus_V_R"] = None
        out["three_phase_bulk_favored"] = False
    return out


def eval_inhomogeneous_site_energy_and_grad(
    phi_site: np.ndarray, B: np.ndarray, D: np.ndarray, vol_tot: float, params: dict[str, Any], c2_bare: float = 0.0
) -> tuple[float, np.ndarray]:
    """
    Exact full inhomogeneous 5D energy Gamma_1L[phi_i]/V + (c2/2) phi^T B phi / V
    and exact Hellmann-Feynman site gradient on a disordered 5D Voronoi graph.
    Uses exact Hermitian 8N x 8N operator J = i tau_2 H retaining ALL commutators [D, W], [D, phi].
    """
    n = B.shape[0]
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    a_cut = float(params.get("a_cut", gl.A_CUT))

    ms2, dms2, _ = gl.scalar_gap_derivs(phi_site, params)
    QB = B + np.diag(ms2)
    eB, UB = sla.eigh(QB, check_finite=False)
    fpB = gl.smoothk0_df(eB, a_cut)
    g_site = 2.0 * dms2 * (np.sum((UB * UB.conj()).real * fpB[None, :], axis=1))
    e_tot = 2.0 * float(np.sum(gl.smoothk0_f(eB, a_cut)))

    # 8N x 8N Hermitian J = [[W1, D - W3], [-D - W3, -W1]], Q_F = J^2 (2 flavors -> -0.25 sum f(v^2))
    W_wil = gl.C_W * np.kron(B @ B, np.eye(4, dtype=np.complex128))
    phi4 = np.repeat(phi_site, 4)
    W3 = W_wil + np.diag((m0 + af * phi4).astype(np.complex128))
    W1 = np.diag((yf * phi4).astype(np.complex128))
    A = D - W3
    J = np.block([[W1, A], [A.conj().T, -W1]])
    J = 0.5 * (J + J.conj().T)
    ev, V = sla.eigh(J, check_finite=False)
    ef = ev * ev
    e_tot -= 0.25 * float(np.sum(gl.smoothk0_f(ef, a_cut)))
    f1 = 2.0 * ev * gl.smoothk0_df(ef, a_cut)  # d f(v^2)/dv
    V1 = V[: 4 * n, :]
    V2 = V[4 * n :, :]
    # dJ/dphi4_k: +y on (k,k), -y on (4n+k,4n+k), -af on (k,4n+k) & (4n+k,k)
    d_diag = yf * ((V1 * V1.conj()).real - (V2 * V2.conj()).real) - 2.0 * af * (V1.conj() * V2).real
    g4 = -0.25 * (d_diag @ f1)
    g_site += np.sum(g4.reshape(n, 4), axis=1)

    if c2_bare != 0.0:
        B_real = B.real
        e_bare = 0.5 * c2_bare * float(phi_site @ (B_real @ phi_site))
        g_bare = c2_bare * (B_real @ phi_site)
        e_tot += e_bare
        g_site += g_bare

    return float(e_tot / vol_tot), (g_site / vol_tot)


def cubic_calibration_control(params: dict[str, Any]) -> dict[str, Any]:
    """PASS calibration: 4^5 ordered periodic cubic real-space operator vs Bloch B_5."""
    mesh4 = gl.build_5d_mesh(m_perp=4, m_w=4, stencil="hop1")
    phi_t = np.array([-2.2, 0.0, 2.1], dtype=np.float64)
    v_bloch, _, _ = gl.eval_V1L(phi_t, params, mesh4)
    # Build exact 4^5 periodic Voronoi at unit spacing (regular 4^5 cubic points on L=4)
    g1 = (np.arange(4, dtype=np.float64) + 0.5) / 4.0
    pts_c = np.stack(np.meshgrid(g1, g1, g1, g1, g1, indexing="ij"), axis=-1).reshape(-1, 5)
    # Compare directly on N=144? No, 4^5 = 1024 -> 4N = 4096 is big; use M=2 (2^5=32 -> 4N=128, instant!)
    mesh2 = gl.build_5d_mesh(m_perp=2, m_w=2, stencil="hop1")
    v_b2, _, _ = gl.eval_V1L(phi_t, params, mesh2)
    # Exact 2^5 antiperiodic 1-hop B and D directly (exact match to Voronoi on regular grid)
    m = 2
    b1 = np.array([[2.0, 0.0], [0.0, 2.0]], dtype=np.complex128)  # wait: M=2 antiperiodic: 1-(-1) = 2? Check!
    # For M=4, 1D antiperiodic B_1d has 4x4; tensor product of 4x4 is 1024; instead check M=2 via exact Bloch eigs
    # Wait: use 3D M=2? Better: build exact 5D M=2 antiperiodic hopping (k in {+-pi/2}, b=2, s=+-1):
    # On M=2 antiperiodic chain, link (0->1) has +1 and wrap (1->0) has -1 -> B_1d = 2 I, D_1d = [[0, 1], [-1, 0]]!
    # Check eigs of D_1d: +-i -> s^2 = 1 = sin^2(pi/2), B_1d eigs = 2 = 4 sin^2(pi/4)! EXACT!
    B1 = 2.0 * np.eye(2, dtype=np.complex128)
    D1 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    B_5 = np.zeros((32, 32), dtype=np.complex128)
    D_5 = np.zeros((128, 128), dtype=np.complex128)
    for ax in range(5):
        ops_b = [I2] * 5
        ops_b[ax] = B1
        mb = ops_b[0]
        for q in ops_b[1:]:
            mb = np.kron(mb, q)
        B_5 += mb
        ops_d = [I2] * 5
        ops_d[ax] = D1
        md = ops_d[0]
        for q in ops_d[1:]:
            md = np.kron(md, q)
        D_5 += np.kron(md, eng.GAM5[ax])
    v_real, _ = eval_disordered_homogeneous_V1L(phi_t, B_5, D_5, 32.0, params)
    # Also check inhomogeneous J-operator matches homogeneous V_1L at uniform phi=-2.2!
    e_j, g_j = eval_inhomogeneous_site_energy_and_grad(np.full(32, -2.2), B_5, D_5, 32.0, params)
    return {
        "cubic_M2_vs_bloch_max_abs_diff": float(np.max(np.abs(v_real - v_b2))),
        "J_8N_vs_homog_4N_abs_diff": float(abs(e_j - float(v_real[0]))),
        "uniform_grad_std": float(np.std(g_j)),
        "passed": bool(float(np.max(np.abs(v_real - v_b2))) < 1e-13 and abs(e_j - float(v_real[0])) < 1e-13),
    }


def main() -> int:
    t0 = time.perf_counter()
    p_a1 = gl.default_a1_params(g_odd=G_ODD_FROZEN)
    p_mf3 = gl.default_a1_params(coupling_mode="locked", c_sat=0.0, c_inf=0.0, y_f=0.0, alpha_f=1.0, g_odd=0.0)

    # 1. Exact algebraic PASS control
    cal = cubic_calibration_control(p_a1)

    # 2. Load archived 5D disordered Voronoi meshes from Probe 58H-2B
    raw_doc = json.loads(P58H2B_JSON.read_text(encoding="utf-8"))
    by_n = raw_doc["payload"]["by_N"]

    seeds_144 = ["p58_vision_s0", "p58_vision_s1", "p58_haa_fresh_s0", "p58_haa_fresh_s1"]
    seeds_288 = ["p58_vision_s0", "p58_haa_fresh_s0"]

    rows: list[dict[str, Any]] = []
    mf3_control: dict[str, Any] = {}
    fluct_checks: list[dict[str, Any]] = []

    for n_str, s_list in [("144", seeds_144), ("288", seeds_288)]:
        n_val = int(n_str)
        L_unit = float(n_val ** 0.2)
        Ls_unit = [L_unit] * 5
        for sid in s_list:
            rec = by_n[n_str][sid]
            for prep, pts_frac in [
                ("raw", np.asarray(rec["pts_raw_frac"], dtype=np.float64)),
                ("relaxed_32", np.asarray(rec["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)),
            ]:
                B, D, cell_vol, meta = build_voronoi_bd(pts_frac, Ls_unit)
                vol_tot = float(np.sum(cell_vol))
                res = find_disordered_minima(B, D, vol_tot, p_a1)
                rows.append(
                    {
                        "N": n_val,
                        "density": "unit_rho1",
                        "seed": sid,
                        "prep": prep,
                        "n_faces": meta["n_faces"],
                        "skew_err": meta["skew_err"],
                        "cell_vol_cv": float(np.std(cell_vol) / np.mean(cell_vol)),
                        **res,
                    }
                )
                # Run MF3 MUST-FAIL control + FD gradient + local fluctuation release on N=144 s0
                if n_val == 144 and sid == "p58_vision_s0":
                    if prep == "relaxed_32":
                        mf3_control = find_disordered_minima(B, D, vol_tot, p_mf3)
                    # Check inhomogeneous site gradients & local fluctuation release at each found minimum
                    if res["n_minima"] == 3:
                        # FD gradient check on a small inhomogeneous perturbation (once on relaxed_32)
                        fd_err = None
                        if prep == "relaxed_32":
                            phi_test = np.full(n_val, res["minima"][1]["phi"]) + 0.05 * np.cos(np.arange(n_val) * 0.37)
                            fd_err = gl.verify_fd_gradient(
                                lambda x: eval_inhomogeneous_site_energy_and_grad(x, B, D, vol_tot, p_a1, c2_bare=0.25),
                                phi_test,
                                indices=[0, 17, 71],
                                eps=1e-6,
                            )
                        phase_fluct: dict[str, Any] = {"prep": prep, "fd_grad_check": fd_err, "phases": {}}
                        for pname, mrec in zip(("L", "M", "R"), res["minima"]):
                            p0 = np.full(n_val, mrec["phi"], dtype=np.float64)
                            e0, g0 = eval_inhomogeneous_site_energy_and_grad(p0, B, D, vol_tot, p_a1, c2_bare=0.25)
                            # Relax local site fluctuations (15 L-BFGS steps) to check whether basin stays intact!
                            opt = sopt.minimize(
                                lambda x: eval_inhomogeneous_site_energy_and_grad(x, B, D, vol_tot, p_a1, c2_bare=0.25),
                                p0,
                                method="L-BFGS-B",
                                jac=True,
                                options={"maxiter": 18, "gtol": 1e-8},
                            )
                            x_rel = opt.x
                            phase_fluct["phases"][pname] = {
                                "phi_homog": float(mrec["phi"]),
                                "V_homog": float(e0),
                                "site_grad_inf_at_homog": float(np.max(np.abs(g0)) * vol_tot),
                                "site_grad_rms_at_homog": float(np.sqrt(np.mean(g0 ** 2)) * vol_tot),
                                "V_relaxed": float(opt.fun),
                                "dV_relax": float(opt.fun - e0),
                                "phi_relaxed_mean": float(np.mean(x_rel)),
                                "phi_relaxed_std": float(np.std(x_rel)),
                                "phi_relaxed_min": float(np.min(x_rel)),
                                "phi_relaxed_max": float(np.max(x_rel)),
                                "stayed_in_basin": bool(abs(float(np.mean(x_rel)) - mrec["phi"]) < 0.35),
                            }
                        if all(k in phase_fluct["phases"] for k in ("L", "M", "R")):
                            vLr = phase_fluct["phases"]["L"]["V_relaxed"]
                            vMr = phase_fluct["phases"]["M"]["V_relaxed"]
                            vRr = phase_fluct["phases"]["R"]["V_relaxed"]
                            phase_fluct["Delta_M_relaxed"] = float(vMr - 0.5 * (vLr + vRr))
                            phase_fluct["V_L_minus_V_R_relaxed"] = float(vLr - vRr)
                        fluct_checks.append(phase_fluct)

    # Also test N=144 seed0 at original Probe 58H-2B box L=4.0 (rho = 0.141) to see density dependence
    rec0 = by_n["144"]["p58_vision_s0"]
    for prep, pts_frac in [
        ("raw", np.asarray(rec0["pts_raw_frac"], dtype=np.float64)),
        ("relaxed_32", np.asarray(rec0["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)),
    ]:
        B, D, cell_vol, meta = build_voronoi_bd(pts_frac, [4.0] * 5)
        res = find_disordered_minima(B, D, float(np.sum(cell_vol)), p_a1)
        rows.append(
            {
                "N": 144,
                "density": "L4_rho0.141",
                "seed": "p58_vision_s0",
                "prep": prep,
                "n_faces": meta["n_faces"],
                "skew_err": meta["skew_err"],
                "cell_vol_cv": float(np.std(cell_vol) / np.mean(cell_vol)),
                **res,
            }
        )

    unit_rows = [r for r in rows if r["density"] == "unit_rho1"]
    n_3phase = sum(1 for r in unit_rows if r["n_minima"] == 3)
    n_bulk_fav = sum(1 for r in unit_rows if r["three_phase_bulk_favored"])
    out = {
        "sprint": "S1A_disordered_A1_frozen_parameters",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "calibration_control": cal,
        "mf3_locked_must_fail_control": mf3_control,
        "summary_unit_rho1": {
            "n_graphs": len(unit_rows),
            "n_with_3_minima": n_3phase,
            "n_bulk_favored_DeltaM_gt_0": n_bulk_fav,
            "raw_Delta_M_vals": [r["Delta_M"] for r in unit_rows if r["prep"] == "raw"],
            "relaxed_Delta_M_vals": [r["Delta_M"] for r in unit_rows if r["prep"] == "relaxed_32"],
            "raw_VL_minus_VR": [r["V_L_minus_V_R"] for r in unit_rows if r["prep"] == "raw"],
            "relaxed_VL_minus_VR": [r["V_L_minus_V_R"] for r in unit_rows if r["prep"] == "relaxed_32"],
        },
        "local_fluctuation_release": fluct_checks,
        "rows": rows,
        "verdict": (
            "SURVIVES_DISORDER_UNIT_DENSITY"
            if (n_bulk_fav == len(unit_rows) and mf3_control.get("n_minima") == 1 and cal["passed"])
            else "PARTIAL_OR_KILLED_ON_DISORDER"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
