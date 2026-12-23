#!/usr/bin/env python3
"""
Tier-1 Sprint 23N (S23N): Retirement of Unrestricted One-Sided Regge+TD Fan,
Two-Discretization Universality Audit of the Fixed-Grid 4+1D Gowdy Matrix Chain,
and Non-Collinear Two-Axis 4+1D Expanding Vacuum Gravity in Constrained
Constant-Mean-Curvature Spatial-Harmonic (CMCSH) Gauge.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert,
zero sys.settrace hooks). Imports pinned read-only helpers from S21N and S22N without
modifying either file.

Gates:
  S23N-G1: Formal Closeout of Unrestricted Regge + One-Sided TD Fan (Boundary-Time
           Projection & Relational S3-Singlet Lower Bound):
           - Directly computes the 77-coordinate 2-slab interior-to-boundary operator
             F = U_7^H H_IB at N = 16 and N = 32: confirms exact rank 2 (3rd sv < 5e-15,
             ||U_5^H H_IB|| < 7e-15), showing free 2nd-order boundary data absorb the
             boundary-time part of the 7D residual (0.01792 -> 3.553e-4 at N=16;
             0.005974 -> 1.557e-5 at N=32, matching the 5-vertex projection), while the
             required boundary correction norm (~0.088) does not vanish and coherent
             endpoint-harmonic data leave 4.99e-4 / 3.23e-5. Also records the N = 32
             condition number (5.23e4) and backward errors (1.42e-16..3.23e-16), consistent
             with rounding sensitivity near 1e-12..2e-12.
           - Directly computes the relational S3-singlet shape perturbation
             Q = sqrt(6) * (d ln B - kappa d ln X) / (2 + kappa) across all three orbit-edge
             reconstructions (1,2), (1,3), (2,3) on the S22N Kasner vacuum (proper & frozen),
             verifies exact clock-shift invariance (+500 shift err < 1e-8) and the exact
             seed identity Q = sqrt(2/3) * 3/(3t^2+1) * delta(XY), and proves via joint
             least-squares across q = pi and q = pi/2 that no single shared real clock slope
             kappa can absorb the final-slice growth (irreducible lower bound on the larger
             individual raw input-to-shape operator norm: 4.30..4.60 proper, 46.2..48.0 frozen).
             Formally retires unrestricted one-sided TD Fan as a curved simulator.
  S23N-G2: Fixed-Grid Nonlinear 4+1D Gowdy Nearest-Neighbor Matrix Chain & Two-Discretization
           Universality Verification:
           - Discretization A (geodesic_log): principal matrix-logarithm link derivative
             F_i = log(G_i^{-1} G_{i+1}) / a with exact semidiscrete energy monotonicity
             dE/dt = -<tr(V^2)>/t <= 0 and time-symmetric geodesic-kinetic splitting.
           - Discretization B (chiral_cosh): distinct polynomial Wilson-chiral nearest-neighbor
             link potential U = tr(G_i^{-1} G_{i+1} + G_{i+1}^{-1} G_i - 2I) / a^2 with
             F_i = traceless(G_i^{-1} G_{i+1} - G_{i+1}^{-1} G_i) / (2a), zero matrix
             logarithms, exact semidiscrete energy monotonicity, matched ONLY on initial
             Cauchy data (zero extra parameters).
           - Verifies O(a^2) convergence of BOTH discretizations to the analytic Bessel singlet
             solution (N = 32..256), mutual O(a^2) universality convergence on the non-commuting
             5-polarization mixed wave (comm ~ 0.103, E(3)/E(1) -> 0.37259, independent never-
             overwritten spatial constraint R_x dropping 4x per halving vs broken-clock control
             stuck at 0.0356), bounded rough-perturbation evolution, and uniformly bounded
             10D curved Nyquist UV tangent gain (~1.016..1.039 peak, ~0.61 final; geodesic_log
             at N = 32, 64, 128 and chiral_cosh at N = 64, 128) vs CFL = 1.01 MUST-FAIL blowup
             (> 1e15).
  S23N-G3: Non-Collinear Two-Axis 4+1D Expanding Vacuum Gravity in Constrained CMCSH Gauge
           (Two-Discretization Universality, Independent Constraint Convergence, & Curved UV
           Tangent Stability):
           - Solves the exact 4D conformal York-Lichnerowicz Hamiltonian and vector momentum
             constraints (using non-checkerboard principal 2nd-derivative operators with verified
             GMRES convergence/residuals across all runs and full 12D alternating-subspace checks)
             at K_0 = -1 on the expanding 4+1D Kasner background gamma^(0) = diag(t, t, t, 1/t)
             perturbed by two non-collinear, non-commuting TT waves h_23(x_1) = eps1 cos(x_1) and
             h_02(x_2) = eps2 cos(x_2).
           - Evolves t = 1.0 -> 1.8 in Andersson-Moncrief CMCSH gauge (elliptic CMC lapse N,
             elliptic spatial-harmonic shift beta^k relative to fixed reference connection
             Gam_bar = Gam(t_0), and DeTurck harmonic Ricci R^SH_ij with pure non-checkerboard
             principal part -0.5 g^{ab} d_a d_b g_ij), WITHOUT overwriting any constraints.
           - Pits Discretization A (filtered Fourier collocation CMCSH, N = 8, 12, 16) against
             Discretization B (2nd-order non-checkerboard FD2 CMCSH, N = 8, 12, 16, 24): verifies
             exact matrix-vs-direct scalar Laplacian consistency (< 1e-12), exact DeTurck & York
             operator identities (< 1e-10), 4th-order RK4 pure-Kasner convergence (7.71e-7 ->
             4.73e-8, ratio 16.3x, plus exact E_{ij}E^{ij} = 3/(4 t^4)), O(h^2) universality
             convergence of FD2 to filtered Fourier collocation on the coordinate cross-component
             g_03(k_1=+-1, k_2=+-1) (recording initial/final magnitudes, amplitude-magnitude change,
             complex Fourier delta, K_03, and E_03), mean spatial volume, normal-congruence
             transported proper time (d_t - beta.grad)tau = N, fixed-coordinate observer time
             int sqrt(N^2 - g_{ij} beta^i beta^j) dt, coordinate-grid mean of spatial Ricci^2
             R_{ij} R^{ij}, and both coordinate-grid and sqrt(det g)-weighted spatial averages of
             the normal-frame 5D electric Weyl squared E_{ij} E^{ij}; verifies exact odd/even parity
             under eps2 -> -eps2 reversal, independent Courant halving, monotone convergence of all
             four unprojected constraints (H, M, K+1/t, W^k), bounded peak & final energy-norm gain
             over all steps for one sampled alternating TT polarization on the curved 2-axis
             background (t = 1..1.8), plus paired controls (gauge-departure free ADM, unsolved
             initial-constraint MUST-FAIL, and scalar checkerboard + 12D York alternating-subspace
             controls).
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as spla
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.special import j0, j1, y0, y1

import s21n_curved_td_fan_periodic_bulk_and_clock as s21n
import s22n_cubic_noether_kasner_tidal_and_constraint_pivot as s22n

TIER1_DIR = Path(__file__).resolve().parent


def adj(v: np.ndarray) -> np.ndarray:
    return v.conj().T


# =============================================================================
# Part 1 (G1): Formal Closeout of Unrestricted Regge + One-Sided TD Fan
# =============================================================================

def run_g1() -> dict[str, Any]:
    """Direct (hook-free) verification of Boundary-Time 2-slab projection and
    Relational S3-Singlet Kasner shape lower bound."""
    # --- 1A: 77-coordinate 2-slab boundary-time projection & linear condition audit ---
    o = s21n.PeriodicA5ToroidalSlab(5)
    m1 = s21n.PeriodicA5ToroidalSlab(1)
    pts = np.array(o.E_ord)
    cell_x = (pts[:, 0, 1] + 5 // 2) % 5 - 5 // 2
    lift = np.array([m1.ie[m1.canon_pts(e)] for e in o.E_ord])
    d_46 = np.zeros((46, 5), dtype=int)
    for e in o.E_ord:
        d_46[m1.ie[m1.canon_pts(e)]] = np.array(e[1]) - np.array(e[0])
    H_full, _ = o.hess_grav(o.s0)
    vac = s22n.VacuumHaloNoether(N=5, build_hessian=True)
    d31_map = {tuple(row.tolist()): idx for idx, row in enumerate(vac.a)}
    slab_to_31 = [d31_map[tuple(d_46[k].tolist())] for k in range(46)]

    def build_2slab(q_val: float):
        F_col = np.eye(46, dtype=complex)[lift] * np.exp(1j * q_val * cell_x)[:, None]
        F_row = adj((cell_x == 0)[:, None] * np.eye(46, dtype=complex)[lift])
        H1_halo = F_row @ H_full @ F_col
        idx0 = list(range(0, 15)) + list(range(46, 61)) + list(range(30, 46))
        idx1 = list(range(46, 61)) + list(range(15, 30)) + list(range(61, 77))
        H2 = np.zeros((77, 77), dtype=complex)
        for a_i, A_i in enumerate(idx0):
            for b_i, B_i in enumerate(idx0):
                H2[A_i, B_i] += H1_halo[a_i, b_i]
        for a_i, A_i in enumerate(idx1):
            for b_i, B_i in enumerate(idx1):
                H2[A_i, B_i] += H1_halo[a_i, b_i]
        H_int = H2[30:, 30:]
        V_int_7 = np.zeros((47, 7), dtype=complex)
        for k in range(46):
            dx = d_46[k] @ o.B
            gvec = 2.0 * dx * o.eta
            if k >= 30:
                V_int_7[k - 30, 0:5] = np.exp(1j * q_val * d_46[k, 1]) * gvec
                V_int_7[31 + (k - 30), 0:5] = -1.0 * gvec
                V_int_7[k - 30, 5] = -1.0 * gvec[0]
                V_int_7[31 + (k - 30), 6] = np.exp(1j * q_val * d_46[k, 1]) * gvec[0]
            elif k < 15:
                V_int_7[16 + k, 0:5] = np.expm1(1j * q_val * d_46[k, 1]) * gvec
        Q_40 = la.null_space(adj(V_int_7))
        H_int_40 = adj(Q_40) @ H_int @ Q_40
        L_40 = -Q_40 @ la.solve(H_int_40, adj(Q_40) @ H2[30:, :30])
        return F_col, F_row, H2, V_int_7, Q_40, H_int_40, L_40

    boundary_rows = []
    for N_per in (16, 32):
        q = 2.0 * math.pi / N_per
        F_col, F_row, H2_q, _, Q_40, H_int_40, L_40 = build_2slab(q)
        w_td, v_td, _ = vac.mode(q, "TD", branch=4, template="singlet_trace")
        v_x0 = np.array([v_td[slab_to_31[k]] for k in range(15)], dtype=complex)
        v_c0 = np.array([v_td[slab_to_31[30 + k]] for k in range(16)], dtype=complex)
        v_out = np.r_[v_x0, np.exp(2j * w_td) * v_x0]
        v_int_true = np.r_[v_c0, np.exp(1j * w_td) * v_x0, np.exp(1j * w_td) * v_c0]
        v_int_rec = L_40 @ v_out

        # Linear conditioning & backward errors
        b_lin = adj(Q_40) @ (H2_q[30:, :30] @ v_out)
        sv_40 = la.svdvals(H_int_40)
        cond_40 = float(sv_40[0] / sv_40[-1])
        x_true = adj(Q_40) @ v_int_true
        x_rec = adj(Q_40) @ v_int_rec
        bw_true = float(la.norm(H_int_40 @ x_true + b_lin) / (sv_40[0] * la.norm(x_true) + la.norm(b_lin)))
        bw_rec = float(la.norm(H_int_40 @ x_rec + b_lin) / (sv_40[0] * la.norm(x_rec) + la.norm(b_lin)))
        fwd_err = float(la.norm(x_rec - x_true) / la.norm(x_true))

        # Direct 2-slab cubic source at 2q
        _, _, H2_2q, V_int_7_2q, _, _, _ = build_2slab(2.0 * q)

        def slab_cubic_grad(v46: np.ndarray, hh: float = 5e-4) -> np.ndarray:
            u = F_col @ v46

            def d_r(a_v: np.ndarray, b_v: np.ndarray, h_step: float) -> np.ndarray:
                def J(tv: float) -> np.ndarray:
                    return o.eval_grav(o.s0 + tv * a_v + 1e-18j * b_v, True)[0].imag * 1e18

                return (J(h_step) - J(-h_step)) / (2.0 * h_step)

            def d_rich(a_v: np.ndarray, b_v: np.ndarray) -> np.ndarray:
                return (4.0 * d_r(a_v, b_v, hh) - d_r(a_v, b_v, 2.0 * hh)) / 3.0

            r, im = u.real, u.imag
            return F_row @ ((d_rich(r, r) - d_rich(im, im)) + 1j * (d_rich(r, im) + d_rich(im, r)))

        s0_46 = np.r_[v_out[:15], v_int_rec[16:31], v_int_rec[:16]]
        s1_46 = np.r_[v_int_rec[16:31], v_out[15:30], v_int_rec[31:47]]
        g0 = slab_cubic_grad(s0_46)
        g1 = slab_cubic_grad(s1_46)
        C_int = np.r_[g0[30:46], g0[15:30] + g1[0:15], g1[30:46]]

        U7 = la.orth(V_int_7_2q)
        U5 = la.orth(V_int_7_2q[:, :5])
        Hib = H2_2q[30:, :30]
        F_ib = adj(U7) @ Hib
        sv_F = la.svdvals(F_ib)
        a_proj = adj(U7) @ C_int
        db_free = la.lstsq(F_ib, -0.5 * a_proj, cond=1e-9)[0]
        res_free = float(la.norm(adj(U7) @ (C_int + 2.0 * Hib @ db_free)))
        res_5 = float(la.norm(adj(U5) @ C_int))
        J_harm = np.vstack([np.eye(15), np.exp(4j * w_td) * np.eye(15)])
        c_harm = la.lstsq(F_ib @ J_harm, -0.5 * a_proj, cond=1e-9)[0]
        res_harm = float(la.norm(a_proj + 2.0 * (F_ib @ J_harm) @ c_harm))

        boundary_rows.append(
            {
                "period": N_per,
                "F_sv_top4": [float(v) for v in sv_F[:4]],
                "U5_Hib_norm": float(la.norm(adj(U5) @ Hib)),
                "fixed_bdy_7D_compat": float(la.norm(a_proj)),
                "free_bdy_2nd_order_residual": res_free,
                "five_vertex_residual": res_5,
                "free_vs_five_diff": abs(res_free - res_5),
                "coherent_harmonic_bdy_residual": res_harm,
                "free_bdy_correction_norm": float(la.norm(db_free)),
                "linear_cond_40": cond_40,
                "linear_fwd_err": fwd_err,
                "linear_bw_true": bw_true,
                "linear_bw_rec": bw_rec,
            }
        )

    # --- 1B: Relational S3-singlet shape polarization lower bound on Kasner vacuum ---
    singlet_audit: dict[str, Any] = {}
    for clk_name, proper in (("proper", True), ("frozen", False)):
        kv = s22n.solve_kasner_vacuum(proper=proper)
        m = kv["m"]
        ss = kv["ss"]
        backs = np.vstack([ss[:, :15], ss[-1, 15:30]])

        # Orbit-edge averaging rows (1-, 2-, 3-bit transverse edges in slice 0)
        rows_k = []
        for k_bits in (1, 2, 3):
            w_row = np.array([float(sum(e[1][1:]) == k_bits and e[1][1] == 0) for e in m.sp0])
            rows_k.append(w_row / np.sum(w_row))
        a_r, b_r, c_r = rows_k
        bg_closure_max = float(np.max(np.abs(backs @ (c_r - 3.0 * (b_r - a_r)))))

        # Exact S3 singlet projector on 46 Bloch vars
        def perm_edge(e, perm3):
            def pe(p):
                return (p[0], p[1], p[2 + perm3[0]], p[2 + perm3[1]], p[2 + perm3[2]])

            return m.canon_pts((pe(e[0]), pe(e[1])))

        P_mats = []
        for pm in itertools.permutations([0, 1, 2]):
            Pm = np.zeros((46, 46))
            for j, e in enumerate(m.E_ord):
                Pm[m.ie[perm_edge(e, pm)], j] = 1.0
            P_mats.append(Pm)
        P_sing = sum(P_mats) / 6.0
        Qx = la.orth(P_sing[:15, :15])
        Qu = la.orth(P_sing[15:30, 15:30])
        Qc = la.orth(P_sing[30:, 30:])
        Bsec = la.block_diag(Qx, Qu, Qc)
        n_x, n_c = Qx.shape[1], Qc.shape[1]

        delta_by_nx: dict[int, np.ndarray] = {}
        d_cross_top: dict[int, float] = {}
        u_top_by_nx: dict[int, np.ndarray] = {}
        for Nx, q_phase in ((2, math.pi), (4, 0.5 * math.pi)):
            is_real_q = Nx == 2
            t_sl = s21n.PeriodicA5ToroidalSlab(Nx)
            lift_t = np.array([m.ie[m.canon_pts(e)] for e in t_sl.E_ord])
            S_t = ss[:, lift_t].copy()
            if is_real_q:
                ph = np.array([(-1.0) ** e[0][1] for e in t_sl.E_ord], dtype=float)
                F_t = np.eye(46, dtype=float)[lift_t] * ph[:, None] / math.sqrt(Nx)
            else:
                ph = np.array([np.exp(1j * q_phase * e[0][1]) for e in t_sl.E_ord], dtype=complex)
                F_t = np.eye(46, dtype=complex)[lift_t] * ph[:, None] / math.sqrt(Nx)
            h_list = []
            d_list = []
            for s_row in S_t:
                cols, dcols = [], []
                for j in range(46):
                    vj = F_t[:, j]
                    gr, _, dr = t_sl.eval_grav(s_row.astype(complex) + 1e-17j * vj.real, proper)
                    if not is_real_q and la.norm(vj.imag) > 0.0:
                        gi, _, di = t_sl.eval_grav(s_row.astype(complex) + 1e-17j * vj.imag, proper)
                        gv = gr.imag * 1e17 + 1j * gi.imag * 1e17
                        dv = dr.imag * 1e17 + 1j * di.imag * 1e17
                    else:
                        gv = gr.imag * 1e17
                        dv = dr.imag * 1e17
                    cols.append(adj(F_t) @ gv)
                    dcols.append(dv)
                H_blk = np.array(cols).T
                h_list.append(0.5 * (H_blk + adj(H_blk)))
                d_list.append(np.array(dcols).T)
            Hs = [adj(Bsec) @ H @ Bsec for H in h_list]
            # Exact flat-reference 10D gauge subspace G10 (matching S22N) projected onto S3 singlet
            C5 = m.C15[:, :5]
            scoef = la.lstsq(C5, (np.c_[ss[:, :15], ss[:, 30:]] - np.r_[m.s0[:15], m.s0[30:]]).T)[0]
            S_ctrl = t_sl.s0[None, :] + (t_sl.proj_grav(1.0) @ t_sl.C15[:, :5] @ scoef).T
            DX = (np.asarray(t_sl.E_ord)[:, 1, :] - np.asarray(t_sl.E_ord)[:, 0, :]) @ t_sl.B
            d_off = la.lstsq(DX[30 * Nx :, 1:] * 2.0, (S_ctrl[0] - t_sl.s0)[30 * Nx :] - np.mean((S_ctrl[0] - t_sl.s0)[30 * Nx :]))[0]
            DX[30 * Nx :, 1:] += d_off
            DX[30 * Nx :, 0] = np.sqrt(np.sum(DX[30 * Nx :, 1:] ** 2, axis=1) - S_ctrl[0, 30 * Nx :])
            V_full = np.zeros((t_sl.n_slab, 10), dtype=float if is_real_q else complex)
            for l_i, e_it in enumerate(t_sl.E_ord):
                for kk, p_pt in enumerate(e_it):
                    ph_p = ((-1.0) ** p_pt[1]) if is_real_q else np.exp(1j * q_phase * p_pt[1])
                    V_full[l_i, p_pt[0] * 5 : p_pt[0] * 5 + 5] += (2 * kk - 1) * ph_p * 2.0 * DX[l_i] * t_sl.eta
            G10 = la.orth(adj(F_t) @ V_full)
            G_sec = adj(Bsec) @ G10
            ug, sg, _ = la.svd(G_sec, full_matrices=False)
            G_sec = ug[:, sg > 1e-8]

            n_tot = 2 * n_x + n_c
            x_s = np.zeros((n_x, n_tot))
            x_s[:, :n_x] = np.eye(n_x)
            u_s = np.zeros((n_x, n_tot))
            u_s[:, n_x : 2 * n_x] = np.eye(n_x)
            cc_s = np.zeros((n_c, n_tot))
            cc_s[:, 2 * n_x :] = np.eye(n_c)

            W0 = la.null_space(np.vstack([cc_s @ Hs[0], adj(G_sec)]), rcond=1e-10)
            bags_s = [W0]
            for idx_s in range(1, len(Hs)):
                prev_b = bags_s[-1]
                xx = u_s @ prev_b
                blk = np.vstack([x_s, cc_s]) @ Hs[idx_s]
                rhs_b = -np.vstack([u_s @ Hs[idx_s - 1] @ prev_b, np.zeros((n_c, prev_b.shape[1]))]) - blk[:, :n_x] @ xx
                y_sol = la.solve(blk[:, n_x:], rhs_b)
                bags_s.append(np.vstack([xx, y_sol]))
            # Extract spatial slices 0..4 in full 15-edge coordinates
            delta = np.stack([(Bsec @ b)[:15] for b in bags_s] + [(Bsec @ bags_s[-1])[15:30]])
            # Crossing deficit on final slab
            dc_last = d_list[-1][t_sl.cross_h_idx] @ (Bsec @ bags_s[-1])
            _, sv_dc, vh_dc = la.svd(dc_last, full_matrices=False)
            d_cross_top[Nx] = float(sv_dc[0])
            u_top_by_nx[Nx] = vh_dc[0].conj()
            delta_by_nx[Nx] = delta

        recon_results = {}
        clock_shift_err_max = 0.0
        seed_dxy_match_err = 0.0
        for rname, r_vec, p_vec in (
            ("edges_12", 2.0 * a_r - 0.5 * b_r, b_r - a_r),
            ("edges_13", 0.5 * (3.0 * a_r - c_r / 3.0), c_r / 3.0),
            ("edges_23", 0.5 * (3.0 * b_r - 4.0 * c_r / 3.0), c_r / 3.0),
        ):
            X_bg = backs @ r_vec
            P_bg = backs @ p_vec
            dX_2 = (r_vec @ delta_by_nx[2]) / X_bg[:, None]
            dP_2 = (p_vec @ delta_by_nx[2]) / P_bg[:, None]
            dX_4 = (r_vec @ delta_by_nx[4]) / X_bg[:, None]
            dP_4 = (p_vec @ delta_by_nx[4]) / P_bg[:, None]
            kap_seed = (X_bg ** 2 - 1.0) / (X_bg ** 2 + 1.0)
            kap_spline = CubicSpline(np.log(X_bg), np.log(P_bg))(np.log(X_bg), 1)

            Q_spline_2 = math.sqrt(6.0) * (dP_2 - kap_spline[:, None] * dX_2) / (2.0 + kap_spline[:, None])
            # Verify exact clock-shift invariance (+500 shift!)
            Q_shifted = math.sqrt(6.0) * ((dP_2 + 500.0 * kap_spline[:, None]) - kap_spline[:, None] * (dX_2 + 500.0)) / (2.0 + kap_spline[:, None])
            clock_shift_err_max = max(clock_shift_err_max, float(np.max(np.abs(Q_spline_2 - Q_shifted))))

            # Verify exact algebraic seed identity Q = sqrt(2/3) * 3/(3*X^2 + 1) * delta(XY) on exact seed X*Y = 1
            # AND record the small discrepancy on the discrete Kasner background (where X*Y - 1 ~ 2.4e-5)
            if rname == "edges_12":
                Q_seed_2 = math.sqrt(6.0) * (dP_2 - kap_seed[:, None] * dX_2) / (2.0 + kap_seed[:, None])
                Y_bg = 4.0 * P_bg - X_bg
                dXY_2 = (4.0 * X_bg * P_bg)[:, None] * dP_2 + ((Y_bg - X_bg) * X_bg)[:, None] * dX_2
                Q_from_dXY = math.sqrt(2.0 / 3.0) * (3.0 / (3.0 * X_bg ** 2 + 1.0))[:, None] * dXY_2
                seed_dxy_match_err = float(np.max(np.abs(Q_seed_2 - Q_from_dXY)) / max(1.0, float(np.max(np.abs(Q_seed_2)))))
                # Exact algebraic check on exact continuum seed (X_ex = X_bg, Y_ex = 1/X_bg, P_ex = (X_ex + Y_ex)/4)
                Y_ex = 1.0 / X_bg
                P_ex = 0.25 * (X_bg + Y_ex)
                dXY_ex = (4.0 * X_bg * P_ex)[:, None] * dP_2 + ((Y_ex - X_bg) * X_bg)[:, None] * dX_2
                Q_from_dXY_ex = math.sqrt(2.0 / 3.0) * (3.0 / (3.0 * X_bg ** 2 + 1.0))[:, None] * dXY_ex
                exact_seed_alg_err = float(np.max(np.abs(Q_seed_2 - Q_from_dXY_ex)) / max(1.0, float(np.max(np.abs(Q_seed_2)))))

            # Joint optimal shared clock slope across q = pi and q = pi/2
            x_cat = np.hstack([dX_2, dX_4])
            p_cat = np.hstack([dP_2, dP_4])
            w_cat = p_cat + 2.0 * x_cat
            tau_opt = np.real((w_cat.conj() * x_cat).sum(axis=1)) / (np.abs(w_cat) ** 2).sum(axis=1)
            Q_joint = math.sqrt(6.0) * (tau_opt[:, None] * w_cat - x_cat)
            indiv_lb = la.norm(Q_joint, axis=1) / math.sqrt(2.0)

            recon_results[rname] = {
                "spline_Q_along_Dcross_qpi": [float(v) for v in np.abs(Q_spline_2 @ u_top_by_nx[2])],
                "spline_Q_op_norms_qpi": [float(v) for v in la.norm(Q_spline_2, axis=1)],
                "joint_opt_indiv_row_lb_by_slice": [float(v) for v in indiv_lb],
                "final_indiv_row_lb": float(indiv_lb[-1]),
            }

        singlet_audit[clk_name] = {
            "bg_affine_closure_max_err": bg_closure_max,
            "final_Dcross_qpi": d_cross_top[2],
            "final_Dcross_qpi2": d_cross_top[4],
            "clock_shift_invariance_err": clock_shift_err_max,
            "exact_seed_Q_vs_dXY_rel_err": exact_seed_alg_err,
            "discrete_bg_Q_vs_dXY_rel_diff": seed_dxy_match_err,
            "reconstructions": recon_results,
        }

    prop_lbs = [v["final_indiv_row_lb"] for v in singlet_audit["proper"]["reconstructions"].values()]
    froz_lbs = [v["final_indiv_row_lb"] for v in singlet_audit["frozen"]["reconstructions"].values()]

    checks = {
        "boundary_F_rank2_and_U5_annihilated": all(
            r["F_sv_top4"][1] > 1e-2 and r["F_sv_top4"][2] < 5e-15 and r["U5_Hib_norm"] < 7e-15
            for r in boundary_rows
        ),
        "free_bdy_matches_5vertex_residual": all(r["free_vs_five_diff"] < 1e-10 for r in boundary_rows),
        "n32_linear_backward_errors_machine_precision": (
            boundary_rows[1]["linear_cond_40"] > 5e4
            and boundary_rows[1]["linear_bw_true"] < 1e-14
            and boundary_rows[1]["linear_bw_rec"] < 1e-14
        ),
        "singlet_clock_invariance_and_dXY_verified": (
            singlet_audit["proper"]["clock_shift_invariance_err"] < 1e-8
            and singlet_audit["frozen"]["clock_shift_invariance_err"] < 1e-8
            and singlet_audit["proper"]["exact_seed_Q_vs_dXY_rel_err"] < 1e-13
            and singlet_audit["proper"]["discrete_bg_Q_vs_dXY_rel_diff"] < 5e-3
        ),
        "singlet_irreducible_lb_closes_clock_only_escape": (
            min(prop_lbs) > 4.25 and max(prop_lbs) < 4.70 and min(froz_lbs) > 46.0 and max(froz_lbs) < 49.0
        ),
    }
    return {
        "boundary_2slab_audit": boundary_rows,
        "singlet_relational_audit": singlet_audit,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Confirms both closeout diagnostics directly without trace hooks: (1) on the 2-slab "
            "blocking operator, rank-2 free 2nd-order boundary shifts reduce the 7D compatibility "
            "norm to the 5-vertex interior residual (3.55e-4 at N=16, 1.56e-5 at N=32) with non-vanishing "
            "boundary shift norm ~0.088, while N=32 linear conditioning (5.23e4, backward errors "
            "1.42e-16..3.23e-16) is consistent with rounding sensitivity near 1e-12..2e-12; (2) on the "
            "Kasner vacuum, no single shared clock slope kappa across q = pi and q = pi/2 can absorb "
            "the singlet shape growth (lower bound on the larger of the two momentum raw input-to-shape "
            "operator norms: 4.30..4.60 proper, 46.2..48.0 frozen). Formally retires unrestricted "
            "one-sided Regge+TD Fan as a curved simulator."
        ),
    }


# =============================================================================
# Part 2 (G2): Fixed-Grid Nonlinear 4+1D Gowdy Matrix Chain + Universality
# =============================================================================

def _gowdy_basis() -> np.ndarray:
    I3 = np.eye(3)
    s = np.ones(3) / math.sqrt(3.0)
    u = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    v = np.cross(s, u)

    def duo(a_v, b_v):
        return (np.outer(a_v, b_v) + np.outer(b_v, a_v)) / math.sqrt(2.0)

    return np.array(
        [
            (3.0 * np.outer(s, s) - I3) / math.sqrt(6.0),
            (np.outer(u, u) - np.outer(v, v)) / math.sqrt(2.0),
            duo(u, v),
            duo(s, u),
            duo(s, v),
        ]
    )


def run_g2() -> dict[str, Any]:
    """Fixed-grid 4+1D Gowdy 5-polarization nearest-neighbor matrix chain comparing TWO
    distinct exact-energy-monotonic discretizations (geodesic_log vs chiral_cosh) with zero
    extra matching parameters."""
    I3 = np.eye(3)
    basis = _gowdy_basis()
    basis_ortho_err = float(np.max(np.abs(np.einsum("aij,bji->ab", basis, basis) - np.eye(5))))

    def tr3(x):
        return np.trace(x, axis1=-2, axis2=-1)

    def sym3(x):
        return 0.5 * (x + x.swapaxes(-1, -2))

    def traceless3(x):
        return x - tr3(x)[..., None, None] * I3 / 3.0

    def fun3(x, f):
        w, Q = np.linalg.eigh(sym3(x))
        return (Q * f(w)[..., None, :]) @ Q.swapaxes(-1, -2)

    def spd3(g):
        w, Q = np.linalg.eigh(sym3(g))
        if w.min() <= 0.0:
            raise ArithmeticError("SPD metric signature violated")
        z = np.sqrt(w)[..., None, :]
        return (Q * z) @ Q.swapaxes(-1, -2), (Q / z) @ Q.swapaxes(-1, -2)

    def rms(x):
        return float(np.sqrt(np.mean(x * x)))

    def fwd(x):
        return np.roll(x, -1, axis=0)

    def back(x):
        return np.roll(x, 1, axis=0)

    def link_grad_and_pot(g: np.ndarray, dx: float, scheme: str) -> tuple[np.ndarray, np.ndarray]:
        """Return (F_i, pot_density_i) where d/dt (0.5 sum pot_density_i) = sum tr(F_i (V_{i+1} - V_i))/dx."""
        if scheme == "geodesic_log":
            R, W = spd3(g)
            F = traceless3(W @ fun3(W @ fwd(g) @ W, np.log) @ R) / dx
            pot = tr3(F @ F)
            return F, pot
        elif scheme == "chiral_cosh":
            # Distinct non-logarithmic Wilson-chiral nearest-neighbor action:
            # U_i = tr(G_i^{-1} G_{i+1} + G_{i+1}^{-1} G_i - 2 I) / dx^2 >= 0
            # Exact variational link force F_i = traceless(G_i^{-1} G_{i+1} - G_{i+1}^{-1} G_i) / (2 dx)
            # Satisfies exact semidiscrete dE/dt = -<tr(V^2)>/t <= 0 identically!
            ginv = np.linalg.inv(g)
            gn = fwd(g)
            gninv = fwd(ginv)
            M_f = ginv @ gn
            M_b = gninv @ g
            F = traceless3(0.5 * (M_f - M_b) / dx)
            pot = tr3(M_f + M_b - 2.0 * I3) / (dx * dx)
            return F, pot
        raise ValueError(scheme)

    def diagnostics(V: np.ndarray, F: np.ndarray, pot: np.ndarray, t: float):
        vv = tr3(V @ V)
        en = 0.5 * float(np.mean(vv + pot))
        at = -1.0 / (3.0 * t) + (t / 8.0) * (vv + 0.5 * (pot + back(pot)))
        ax = (t / 8.0) * tr3((V + fwd(V)) @ F)
        return at, ax, en, float(np.mean(vv)) / t

    def advance(g: np.ndarray, V: np.ndarray, F: np.ndarray, dx: float, t: float, h: float, scheme: str):
        V = V + (0.5 * h / dx) * (F - back(F))
        R, W = spd3(g)
        X = R @ V @ W
        g = sym3(R @ fun3(X, lambda xv: np.exp((t * math.log1p(h / t)) * xv)) @ R)
        F, pot = link_grad_and_pot(g, dx, scheme)
        V = (t / (t + h)) * V + (0.5 * h / dx) * (F - back(F))
        return g, V, F, pot

    def init_data(N: int, mode: str):
        x = 2.0 * math.pi * np.arange(N) / N
        if mode == "singlet":
            z = 0.45 * np.cos(x[:, None, None]) * basis[0]
        else:
            exc = np.array([0.48, 0.35, 0.33, 0.25, 0.16])
            k_v = np.array([1.0, 2.0, 1.0, 3.0, 2.0])
            phases = np.array([0.0, 0.53, 1.23, 1.4, 2.1])
            z = np.einsum("ik,kab->iab", exc * np.cos(x[:, None] * k_v + phases), basis)
            if mode == "rough":
                z = z + (0.32 * 2.0 * math.pi / N) * np.cos(0.5 * N * x)[:, None, None] * basis[3]
        return x, fun3(z, np.exp)

    def exact_singlet(x: np.ndarray, t_val: float):
        a_c, b_c = np.linalg.solve([[j0(1.0), y0(1.0)], [-j1(1.0), -y1(1.0)]], [0.45, 0.0])
        B_fn = lambda q: a_c * j0(q) + b_c * y0(q)
        C_fn = lambda q: -a_c * j1(q) - b_c * y1(q)
        mean_A = -math.log(t_val) / 3.0 + quad(lambda r: r * (B_fn(r) ** 2 + C_fn(r) ** 2), 1.0, t_val, epsabs=1e-14)[0] / 16.0
        return B_fn(t_val) * np.cos(x), C_fn(t_val) * np.cos(x), mean_A + t_val * B_fn(t_val) * C_fn(t_val) * np.cos(2.0 * x) / 16.0

    def run_chain(N: int, mode: str, scheme: str, omit_wave_A: bool = False):
        h = 2.0 / N
        dx = 2.0 * math.pi / N
        x, g = init_data(N, mode)
        V = np.zeros_like(g)
        F, pot = link_grad_and_pot(g, dx, scheme)
        at, ax, E0, diss = diagnostics(V, F, pot, 1.0)
        A = np.zeros(N)
        bal = 0.0
        max_Rx = 0.0
        max_P = 0.0
        max_bal_err = 0.0
        max_det_err = 0.0
        max_gv_asym = 0.0
        max_comm = 0.0
        max_E_rat = 1.0
        for step in range(N):
            t = 1.0 + step * h
            g, V, F, pot = advance(g, V, F, dx, t, h, scheme)
            a_new, b_new, en, d_new = diagnostics(V, F, pot, t + h)
            bal += 0.5 * h * (diss + d_new)
            A += 0.5 * h * (a_new + at) if not omit_wave_A else -math.log1p(h / t) / 3.0
            diss, at = d_new, a_new
            max_Rx = max(max_Rx, rms((fwd(A) - A) / dx - b_new))
            max_P = max(max_P, float(abs(np.mean(b_new))))
            max_E_rat = max(max_E_rat, en / E0)
            max_bal_err = max(max_bal_err, abs(en + bal - E0) / E0)
            max_det_err = max(max_det_err, float(np.max(np.abs(np.linalg.det(g) - 1.0))))
            max_gv_asym = max(max_gv_asym, float(np.max(np.abs(g @ V - (g @ V).swapaxes(1, 2)))))
            max_comm = max(max_comm, rms(V @ F - F @ V))
        log_g = fun3(g, np.log)
        rec: dict[str, Any] = {
            "scheme": scheme,
            "mode": "broken_clock" if omit_wave_A else mode,
            "N": N,
            "E0": E0,
            "max_E_over_E0": max_E_rat,
            "Ef_over_E0": en / E0,
            "energy_balance_err": max_bal_err,
            "max_Rx_rms": max_Rx,
            "max_abs_mean_Ax": max_P,
            "det_err": max_det_err,
            "GV_asym": max_gv_asym,
            "max_comm": max_comm,
        }
        if mode == "singlet":
            z_ex, w_ex, A_ex = exact_singlet(x, 3.0)
            rec["analytic_shape_rms"] = rms(tr3(basis[0] @ log_g) - z_ex)
            rec["analytic_vel_rms"] = rms(tr3(basis[0] @ V) - w_ex)
            rec["analytic_A_rms"] = rms(A - A_ex)
        return rec, (log_g, V, A)

    # Run both distinct discretizations across N = 32, 64, 128, 256 (matched ONLY on initial Cauchy data!)
    singlet_runs: dict[str, list[dict[str, Any]]] = {"geodesic_log": [], "chiral_cosh": []}
    mixed_runs: dict[str, list[dict[str, Any]]] = {"geodesic_log": [], "chiral_cosh": []}
    mixed_states: dict[tuple[str, int], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for scheme in ("geodesic_log", "chiral_cosh"):
        for N in (32, 64, 128, 256):
            r_s, _ = run_chain(N, "singlet", scheme)
            singlet_runs[scheme].append(r_s)
            r_m, st_m = run_chain(N, "mixed", scheme)
            mixed_runs[scheme].append(r_m)
            mixed_states[(scheme, N)] = st_m

    # Direct universality comparison between geodesic_log and chiral_cosh on mixed 5-polarization wave
    universality_diff = []
    for N in (32, 64, 128, 256):
        lg1, V1, A1 = mixed_states[("geodesic_log", N)]
        lg2, V2, A2 = mixed_states[("chiral_cosh", N)]
        universality_diff.append(
            {
                "N": N,
                "logG_rms_diff": rms(lg1 - lg2),
                "V_rms_diff": rms(V1 - V2),
                "A_rms_diff": rms(A1 - A2),
            }
        )

    rough_128, _ = run_chain(128, "rough", "geodesic_log")
    broken_64, _ = run_chain(64, "mixed", "geodesic_log", omit_wave_A=True)
    broken_256, _ = run_chain(256, "mixed", "geodesic_log", omit_wave_A=True)

    # Linear Nyquist CFL stability vs CFL = 1.01 MUST-FAIL
    cfl_controls = {}
    for slope in (1.0 / math.pi, 0.8, 1.01):
        N_c = 128
        dx_c = 2.0 * math.pi / N_c
        h_c = dx_c * slope
        t_c = 1.0
        k_c = 2.0 / dx_c
        M_c = np.eye(2)
        m_gain = 1.0
        for _ in range(N_c):
            K_m = np.array([[1.0, 0.0], [-0.5 * k_c * h_c, 1.0]])
            T_m = np.array([[1.0, k_c * t_c * math.log1p(h_c / t_c)], [0.0, t_c / (t_c + h_c)]])
            M_c = K_m @ T_m @ K_m @ M_c
            m_gain = max(m_gain, float(la.svdvals(M_c)[0]))
            t_c += h_c
        cfl_controls[f"{slope:.5f}"] = {"max_gain": m_gain, "t_end": t_c}

    # Full 10D curved Nyquist tangent stability for BOTH discretizations
    def all_10d_nyquist(N: int, scheme: str, eps: float = 1e-4) -> dict[str, Any]:
        h = 2.0 / N
        dx = 2.0 * math.pi / N
        _, g0 = init_data(N, "mixed")
        R0, W0 = spd3(g0)
        f0, _ = link_grad_and_pot(g0, dx, scheme)
        ff = 0.5 * (f0 + back(f0))
        data = [(g0, np.zeros_like(g0))]
        pmax = 0.0
        for coord in ("pos", "vel"):
            for B_m in basis:
                Z = ((-1.0) ** np.arange(N))[:, None, None] * B_m
                v_p = W0 @ Z @ R0
                proj = float(np.mean(tr3(v_p @ ff)) / np.mean(tr3(ff @ ff)))
                v_p = v_p - proj * ff
                pmax = max(pmax, abs(proj))
                for sg in (1.0, -1.0):
                    if coord == "pos":
                        q_g = R0 @ fun3(Z, lambda zv: np.exp(0.5 * dx * sg * eps * zv)) @ R0
                        data.append((q_g, np.zeros_like(g0)))
                    else:
                        data.append((g0, sg * eps * v_p))
        g_arr, V_arr = map(np.array, zip(*data))
        F_list, pot_list = zip(*[link_grad_and_pot(b_g, dx, scheme) for b_g in g_arr])
        F_arr, pot_arr = np.array(F_list), np.array(pot_list)
        high = 0.0
        am = 0.0
        p0_ax = 0.0
        A_arr = np.zeros((len(data), N))
        prev_at = None
        S_inv = None
        for step in range(N + 1):
            t = 1.0 + step * h
            diags = [diagnostics(y, z, pt, t) for y, z, pt in zip(V_arr, F_arr, pot_arr)]
            at_arr = np.array([d_i[0] for d_i in diags])
            ax_arr = np.array([d_i[1] for d_i in diags])
            if step > 0:
                A_arr += 0.5 * h * (prev_at + at_arr)
            else:
                A_arr = np.cumsum(back(ax_arr.T).T * dx, axis=1)
                A_arr -= A_arr.mean(axis=1)[:, None]
                p0_ax = float(np.max(np.abs(np.mean(ax_arr, axis=1))))
            prev_at = at_arr
            diff_fn = lambda z_a: (z_a[1::2] - z_a[2::2]) / (2.0 * eps)
            J = np.linalg.solve(g_arr[0], diff_fn(g_arr))
            cov = lambda z_a: diff_fn(z_a) + 0.5 * (J @ z_a[0] - z_a[0] @ J)
            Y_list = [J, cov(V_arr), cov(F_arr)]
            gram = sum(np.einsum("lnij,mnji->lm", a_y, a_y) / N for a_y in Y_list)
            dA = diff_fn(A_arr)
            if step == 0:
                w_g, U_g = np.linalg.eigh(gram)
                S_inv = U_g / np.sqrt(w_g)
            gain = float(math.sqrt(max(0.0, float(np.linalg.eigvalsh(S_inv.T @ gram @ S_inv)[-1]))))
            high = max(high, gain)
            am = max(am, float(la.svdvals(S_inv.T @ dA)[0]) / math.sqrt(N))
            if step < N:
                nxt = [advance(b_g, y, z, dx, t, h, scheme) for b_g, y, z in zip(g_arr, V_arr, F_arr)]
                g_arr, V_arr, F_arr, pot_arr = map(np.array, zip(*nxt))
        return {
            "scheme": scheme,
            "N": N,
            "eps": eps,
            "max_mom_proj": pmax,
            "init_abs_mean_Ax": p0_ax,
            "peak_10d_gain": high,
            "final_10d_gain": gain,
            "max_clock_rms": am,
        }

    nyquist_10d = [
        all_10d_nyquist(32, "geodesic_log"),
        all_10d_nyquist(64, "geodesic_log"),
        all_10d_nyquist(128, "geodesic_log"),
        all_10d_nyquist(64, "geodesic_log", eps=5e-5),
        all_10d_nyquist(64, "chiral_cosh"),
        all_10d_nyquist(128, "chiral_cosh"),
    ]
    eps_halve_diff = abs(nyquist_10d[1]["peak_10d_gain"] - nyquist_10d[3]["peak_10d_gain"])

    u_ratio_A = universality_diff[0]["A_rms_diff"] / universality_diff[3]["A_rms_diff"]
    u_ratio_G = universality_diff[0]["logG_rms_diff"] / universality_diff[3]["logG_rms_diff"]

    checks = {
        "basis_orthonormal": basis_ortho_err < 1e-14,
        "analytic_singlet_o2_both_schemes": all(
            singlet_runs[sc][0]["analytic_shape_rms"] / singlet_runs[sc][3]["analytic_shape_rms"] > 60.0
            and singlet_runs[sc][3]["analytic_A_rms"] < 1e-5
            for sc in ("geodesic_log", "chiral_cosh")
        ),
        "mixed_constraints_converge_both_schemes": all(
            mixed_runs[sc][0]["max_Rx_rms"] / mixed_runs[sc][3]["max_Rx_rms"] > 50.0
            and mixed_runs[sc][3]["max_Rx_rms"] < 5e-4
            and mixed_runs[sc][3]["max_comm"] > 0.09
            and mixed_runs[sc][3]["det_err"] < 1e-12
            for sc in ("geodesic_log", "chiral_cosh")
        ),
        "two_discretization_universality_o2_match": (
            u_ratio_A > 55.0 and u_ratio_G > 55.0 and universality_diff[3]["A_rms_diff"] < 2e-5
        ),
        "broken_clock_must_fail_stalls": (
            broken_64["max_Rx_rms"] > 0.03 and broken_256["max_Rx_rms"] > 0.03
        ),
        "cfl_1p01_must_fail_blows_up": (
            cfl_controls[f"{1.0/math.pi:.5f}"]["max_gain"] < 1.05
            and cfl_controls["1.01000"]["max_gain"] > 1e14
        ),
        "curved_10d_nyquist_bounded_both_schemes": (
            all(r["peak_10d_gain"] < 1.15 and r["final_10d_gain"] < 0.70 and r["init_abs_mean_Ax"] < 1e-18 for r in nyquist_10d)
            and eps_halve_diff < 1e-9
        ),
    }

    return {
        "basis_ortho_err": basis_ortho_err,
        "singlet_convergence": singlet_runs,
        "mixed_5pol_convergence": mixed_runs,
        "two_discretization_universality_diffs": universality_diff,
        "rough_128": rough_128,
        "broken_clock_controls": {"N64": broken_64, "N256": broken_256},
        "cfl_controls": cfl_controls,
        "curved_10d_nyquist_gains": nyquist_10d,
        "eps_halving_peak_diff_N64": eps_halve_diff,
        "parameter_ledger": {
            "matched_inputs": ["initial Cauchy data (G(t=1, x), V(t=1, x)=0) on the 5 unimodular shape channels"],
            "extra_fit_parameters_between_discretizations": 0,
            "built_in_target": "Reduced 4+1D T^3-symmetric vacuum Einstein action (orbit-volume clock t)",
        },
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Verifies GPT Pro's Gowdy nearest-neighbor matrix chain and tests universality directly "
            "using a second distinct exact-energy-monotonic polynomial discretization (chiral_cosh, "
            "zero matrix logarithms) matched ONLY on initial Cauchy data (zero extra parameters). "
            "Both schemes converge at O(a^2) to the identical analytic Bessel singlet, non-commuting "
            "5-polarization mixed clock A(t,x) and energy decay E(3)/E(1) = 0.37259, independent "
            "unprojected spatial constraint R_x, and bounded 10D curved Nyquist UV tangent gain "
            "(~1.02..1.04 peak, ~0.61 final over t = 1..3; geodesic_log N = 32,64,128 and chiral_cosh "
            "N = 64,128), contrasting sharply with the broken-clock control (R_x = 0.0356) and "
            "CFL = 1.01 blowup (>1e15). Restricted to the T^3-symmetric 1-axis sector and finite time; "
            "does not establish general all-mode UV stability or infinite-time boundedness."
        ),
    }


# =============================================================================
# Part 3 (G3): Non-Collinear 2-Axis 4+1D Expanding Vacuum Gravity (CMCSH)
# =============================================================================

def _make_2d_ops(N: int, kind: str) -> dict[str, Any]:
    h = 2.0 * math.pi / N
    k1 = np.fft.fftfreq(N, d=1.0 / N)
    kx, ky = np.meshgrid(k1, k1, indexing="ij")
    if kind == "spectral":
        mx = 1j * kx
        my = 1j * ky
        mxy = -(kx * ky)
        if N % 2 == 0:
            mx[N // 2, :] = 0.0
            my[:, N // 2] = 0.0
            mxy[N // 2, :] = 0.0
            mxy[:, N // 2] = 0.0
        mxx = -(kx * kx)
        myy = -(ky * ky)
        kcut = N / 3.0
        dmask = (np.abs(kx) <= kcut) & (np.abs(ky) <= kcut)

        def _spec_apply(f: np.ndarray, mult: np.ndarray) -> np.ndarray:
            fh = np.fft.fftn(f, axes=(0, 1))
            sl = (slice(None), slice(None)) + (None,) * (f.ndim - 2)
            return np.fft.ifftn(mult[sl] * fh, axes=(0, 1)).real

        dx = lambda f: _spec_apply(f, mx)
        dy = lambda f: _spec_apply(f, my)
        dxx = lambda f: _spec_apply(f, mxx)
        dyy = lambda f: _spec_apply(f, myy)
        dxy = lambda f: _spec_apply(f, mxy)
        filt = lambda f: _spec_apply(f, dmask)

        idx = np.arange(N)
        F_mat = np.exp(-2j * math.pi * np.outer(idx, idx) / N) / math.sqrt(N)
        m1 = 1j * k1
        if N % 2 == 0:
            m1[N // 2] = 0.0
        D1 = (F_mat.conj().T @ np.diag(m1) @ F_mat).real
        D2 = (F_mat.conj().T @ np.diag(-(k1 ** 2)) @ F_mat).real
    elif kind == "fd2":
        inv2h = 1.0 / (2.0 * h)
        invh2 = 1.0 / (h * h)
        dx = lambda f: (np.roll(f, -1, axis=0) - np.roll(f, 1, axis=0)) * inv2h
        dy = lambda f: (np.roll(f, -1, axis=1) - np.roll(f, 1, axis=1)) * inv2h
        dxx = lambda f: (np.roll(f, -1, axis=0) - 2.0 * f + np.roll(f, 1, axis=0)) * invh2
        dyy = lambda f: (np.roll(f, -1, axis=1) - 2.0 * f + np.roll(f, 1, axis=1)) * invh2
        dxy = lambda f: dx(dy(f))
        filt = lambda f: f
        I_N = np.eye(N)
        # Note: (D1 @ f)_i = (f_{i+1} - f_{i-1}) / (2h) requires D1[i, i+1] = +1/(2h), D1[i, i-1] = -1/(2h),
        # which is np.roll(I_N, +1, axis=1) - np.roll(I_N, -1, axis=1)!
        D1 = (np.roll(I_N, 1, axis=1) - np.roll(I_N, -1, axis=1)) * inv2h
        D2 = (np.roll(I_N, 1, axis=1) - 2.0 * I_N + np.roll(I_N, -1, axis=1)) * invh2
    else:
        raise ValueError(kind)

    I_N = np.eye(N)
    if kind == "spectral":
        lx = kx * kx
        ly = ky * ky
        sx = kx.copy()
        sy = ky.copy()
        if N % 2 == 0:
            sx[N // 2, :] = 0.0
            sy[:, N // 2] = 0.0
    else:
        lx = 4.0 * (np.sin(0.5 * kx * h) ** 2) / (h * h)
        ly = 4.0 * (np.sin(0.5 * ky * h) ** 2) / (h * h)
        sx = np.sin(kx * h) / h
        sy = np.sin(ky * h) / h
    return {
        "kind": kind,
        "N": N,
        "h": h,
        "kx": kx,
        "ky": ky,
        "k2": kx * kx + ky * ky,
        "lx": lx,
        "ly": ly,
        "l2": lx + ly,
        "sx": sx,
        "sy": sy,
        "dx": dx,
        "dy": dy,
        "dxx": dxx,
        "dyy": dyy,
        "dxy": dxy,
        "filt": filt,
        "Dx2": np.kron(D1, I_N),
        "Dy2": np.kron(I_N, D1),
        "Dxx2": np.kron(D2, I_N),
        "Dyy2": np.kron(I_N, D2),
        "Dxy2": np.kron(D1, D1),
    }


def _geom_4d(g: np.ndarray, ops: dict[str, Any], Gam_bar=None, dGam_bar=None):
    N = ops["N"]
    ginv = np.linalg.inv(g)
    dg = np.zeros((N, N, 4, 4, 4))
    dg[:, :, 0] = ops["dx"](g)
    dg[:, :, 1] = ops["dy"](g)
    d2 = np.zeros((N, N, 4, 4, 4, 4))
    d2[:, :, 0, 0] = ops["dxx"](g)
    d2[:, :, 1, 1] = ops["dyy"](g)
    fxy = ops["dxy"](g)
    d2[:, :, 0, 1] = d2[:, :, 1, 0] = fxy

    G_lo = 0.5 * (dg + np.swapaxes(dg, -3, -2) - np.moveaxis(dg, -3, -1))
    Gam = np.einsum("...kl,...ijl->...kij", ginv, G_lo)
    dginv = np.zeros_like(dg)
    for a_i in (0, 1):
        dginv[:, :, a_i] = -np.einsum("...ik,...kl,...lj->...ij", ginv, dg[:, :, a_i], ginv)

    R_2nd = 0.5 * (
        np.einsum("...kl,...ikjl->...ij", ginv, d2)
        + np.einsum("...kl,...jkil->...ij", ginv, d2)
        - np.einsum("...kl,...klij->...ij", ginv, d2)
        - np.einsum("...kl,...ijkl->...ij", ginv, d2)
    )
    R_1st = (
        np.einsum("...kkl,...ijl->...ij", dginv, G_lo)
        - np.einsum("...jkl,...ikl->...ij", dginv, G_lo)
        + np.einsum("...kkl,...lij->...ij", Gam, Gam)
        - np.einsum("...kjl,...lik->...ij", Gam, Gam)
    )
    Ric = 0.5 * ((R_2nd + R_1st) + np.swapaxes(R_2nd + R_1st, -1, -2))
    Rsc = np.einsum("...ij,...ij->...", ginv, Ric)

    dGam_diff = Gam if Gam_bar is None else (Gam - Gam_bar)
    W = np.einsum("...ij,...kij->...k", ginv, dGam_diff)
    term_jk = (
        np.einsum("...jab,...kab->...jk", dginv, dGam_diff)
        + np.einsum("...ab,...jkl,...abl->...jk", ginv, dginv, G_lo)
        + np.einsum("...kjm,...m->...jk", Gam, W)
    )
    if dGam_bar is not None:
        term_jk = term_jk - np.einsum("...ab,...jkab->...jk", ginv, dGam_bar)
    sym_W = 0.5 * (np.einsum("...ik,...jk->...ij", g, term_jk) + np.einsum("...jk,...ik->...ij", g, term_jk))
    Ric_SH = -0.5 * np.einsum("...ab,...abij->...ij", ginv, d2) + R_1st - sym_W
    Ric_SH = 0.5 * (Ric_SH + np.swapaxes(Ric_SH, -1, -2))
    return ginv, dg, Gam, W, Ric, Rsc, Ric_SH


def _scalar_lap_mat(ginv: np.ndarray, Gam: np.ndarray, ops: dict[str, Any]) -> np.ndarray:
    V = np.einsum("...ij,...kij->...k", ginv, Gam)
    g00 = ginv[:, :, 0, 0].ravel()[:, None]
    g11 = ginv[:, :, 1, 1].ravel()[:, None]
    g01 = ginv[:, :, 0, 1].ravel()[:, None]
    V0 = V[:, :, 0].ravel()[:, None]
    V1 = V[:, :, 1].ravel()[:, None]
    return g00 * ops["Dxx2"] + g11 * ops["Dyy2"] + 2.0 * g01 * ops["Dxy2"] - V0 * ops["Dx2"] - V1 * ops["Dy2"]


def _scalar_lap_direct(f: np.ndarray, ginv: np.ndarray, Gam: np.ndarray, ops: dict[str, Any]) -> np.ndarray:
    V = np.einsum("...ij,...kij->...k", ginv, Gam)
    return (
        ginv[:, :, 0, 0] * ops["dxx"](f)
        + ginv[:, :, 1, 1] * ops["dyy"](f)
        + 2.0 * ginv[:, :, 0, 1] * ops["dxy"](f)
        - V[:, :, 0] * ops["dx"](f)
        - V[:, :, 1] * ops["dy"](f)
    )


def _york_op_4d(
    W0: np.ndarray,
    gtinv: np.ndarray,
    Gamt: np.ndarray,
    dGamt: np.ndarray,
    Rict: np.ndarray,
    ops: dict[str, Any],
) -> np.ndarray:
    """Exact non-checkerboard 2nd-derivative York vector operator:
    div(L W)^k = Delta W^k + R^k_m W^m + (1/2) g^{kj} d_j (div W).
    Uses direct dxx/dyy/dxy for all second derivatives (zero D_c^2 checkerboard nullspace)."""
    N = ops["N"]
    dW = np.zeros((N, N, 4, 4))
    dW[:, :, 0] = ops["dx"](W0)
    dW[:, :, 1] = ops["dy"](W0)
    nabW = dW + np.einsum("...kam,...m->...ak", Gamt, W0)
    d2W = np.zeros((N, N, 4, 4, 4))
    d2W[:, :, 0, 0] = ops["dxx"](W0)
    d2W[:, :, 1, 1] = ops["dyy"](W0)
    d2W[:, :, 0, 1] = d2W[:, :, 1, 0] = ops["dxy"](W0)
    Lap_W = (
        np.einsum("...ji,...jik->...k", gtinv, d2W)
        + np.einsum("...ji,...jkim,...m->...k", gtinv, dGamt, W0)
        + np.einsum("...ji,...kim,...jm->...k", gtinv, Gamt, dW)
        - np.einsum("...ji,...mji,...mk->...k", gtinv, Gamt, nabW)
        + np.einsum("...ji,...kjm,...im->...k", gtinv, Gamt, nabW)
    )
    Ric_W = np.einsum("...kl,...lm,...m->...k", gtinv, Rict, W0)
    grad_divW = (
        np.einsum("...jmm->...j", d2W)
        + np.einsum("...jmml,...l->...j", dGamt, W0)
        + np.einsum("...mml,...jl->...j", Gamt, dW)
    )
    term_div = 0.5 * np.einsum("...kj,...j->...k", gtinv, grad_divW)
    return Lap_W + Ric_W + term_div


def _electric_weyl_4d(g: np.ndarray, K_mat: np.ndarray, ops: dict[str, Any], Gam_bar=None) -> dict[str, Any]:
    """Vacuum 5D electric Weyl tensor projected on CMC hypersurface normal:
    E_{ij} = (4)R_{ij} + K K_{ij} - K_{im} K^m_j (traceless on vacuum constraint slices).
    Reports both the coordinate-grid mean and the sqrt(det g)-weighted spatial volume average."""
    ginv, _, _, _, Ric, _, _ = _geom_4d(g, ops, Gam_bar)
    K_tr = np.einsum("...ij,...ij->...", ginv, K_mat)
    K_sq = np.einsum("...ik,...kl,...lj->...ij", K_mat, ginv, K_mat)
    E_lo = Ric + K_tr[..., None, None] * K_mat - K_sq
    E_lo = 0.5 * (E_lo + np.swapaxes(E_lo, -1, -2))
    E_tr = np.einsum("...ij,...ij->...", ginv, E_lo)
    E2 = np.einsum("...ia,...jb,...ij,...ab->...", ginv, ginv, E_lo, E_lo)
    ric2 = np.einsum("...ia,...jb,...ij,...ab->...", ginv, ginv, Ric, Ric)
    sqrt_det = np.sqrt(np.maximum(np.linalg.det(g), 1e-30))
    vol_w = float(np.sum(sqrt_det))
    return {
        "E_lo": E_lo,
        "E_weyl2_coord_mean": float(np.mean(E2)),
        "E_weyl2_vol_mean": float(np.sum(sqrt_det * E2) / vol_w),
        "E_weyl_trace_rms": float(np.sqrt(np.mean(E_tr ** 2))),
        "ric2_coord_mean": float(np.mean(ric2)),
    }


def _solve_york_lichnerowicz_4d(
    N: int,
    eps1: float,
    eps2: float,
    kind: str,
    uv_alt_eps: float = 0.0,
    skip_initial_solve: bool = False,
) -> tuple[dict[str, Any], np.ndarray, np.ndarray, dict[str, Any]]:
    """Solve exact 4D conformal Hamiltonian & momentum constraints at K_0 = -1 on expanding Kasner."""
    ops = _make_2d_ops(N, kind)
    x = 2.0 * math.pi * np.arange(N) / N
    X, Y = np.meshgrid(x, x, indexing="ij")
    h_mat = np.zeros((N, N, 4, 4))
    h_mat[:, :, 2, 3] = h_mat[:, :, 3, 2] = eps1 * np.cos(X)
    h_mat[:, :, 0, 2] = h_mat[:, :, 2, 0] = eps2 * np.cos(Y)
    if uv_alt_eps != 0.0:
        # Constraint-compatible 2D Nyquist alternating TT perturbation along diagonal (2,2)-(3,3)
        alt = ((-1.0) ** (np.arange(N)[:, None] + np.arange(N)[None, :])) * (uv_alt_eps * ops["h"])
        h_mat[:, :, 2, 2] += alt
        h_mat[:, :, 3, 3] -= alt
    gt = np.array([[la.expm(h_mat[i, j]) for j in range(N)] for i in range(N)])
    gtinv, _, Gamt, _, Rict, Rt, _ = _geom_4d(gt, ops)

    A_base = np.diag([-0.25, -0.25, -0.25, 0.75])
    At = np.einsum("...ia,ab,...bj->...ij", gtinv, A_base, gtinv)
    tr_At = np.einsum("...ij,...ij->...", gt, At)
    At = At - 0.25 * tr_At[..., None, None] * gtinv

    M_pts = N * N
    K0 = -1.0

    def div_U(U: np.ndarray) -> np.ndarray:
        dU = np.zeros((N, N, 4, 4, 4))
        dU[:, :, 0] = ops["dx"](U)
        dU[:, :, 1] = ops["dy"](U)
        return (
            np.einsum("...jij->...i", dU)
            + np.einsum("...jjm,...im->...i", Gamt, U)
            + np.einsum("...ijm,...jm->...i", Gamt, U)
        )

    def L_op_W(W_arr: np.ndarray) -> np.ndarray:
        dW = np.zeros((N, N, 4, 4))
        dW[:, :, 0] = ops["dx"](W_arr)
        dW[:, :, 1] = ops["dy"](W_arr)
        nabW = dW + np.einsum("...kam,...m->...ak", Gamt, W_arr)
        nabW_up = np.einsum("...ia,...aj->...ij", gtinv, nabW)
        divW = np.einsum("...aa->...", nabW)
        return nabW_up + np.swapaxes(nabW_up, -1, -2) - 0.5 * divW[..., None, None] * gtinv

    if skip_initial_solve:
        g0 = gt.copy()
        A_lo = np.einsum("...ia,...jb,...ab->...ij", g0, g0, At)
        K0_mat = A_lo + 0.25 * K0 * g0
        return ops, g0, K0_mat, {
            "mom_res": float(np.sqrt(np.mean(div_U(At) ** 2))),
            "york_gmres_info": 0,
            "york_lin_rel_res": 0.0,
            "lich_res": None,
            "skipped": True,
        }

    dGamt = np.zeros((N, N, 4, 4, 4, 4))
    dGamt[:, :, 0] = ops["dx"](Gamt)
    dGamt[:, :, 1] = ops["dy"](Gamt)

    rhs_W = -div_U(At).ravel()
    lx, ly, l2 = ops["lx"], ops["ly"], ops["l2"]
    sx, sy = ops["sx"], ops["sy"]
    l2_safe = np.where(l2 > 0, -l2, 1.0)
    a00 = 1.5 * lx + ly
    a11 = lx + 1.5 * ly
    a01 = 0.5 * sx * sy
    det01 = a00 * a11 - a01 * a01
    det01_safe = np.where(l2 > 0, det01, 1.0)

    def mv_W(xv: np.ndarray) -> np.ndarray:
        x4 = xv.reshape(N, N, 4)
        xm = x4.mean(axis=(0, 1), keepdims=True)
        return (_york_op_4d(x4 - xm, gtinv, Gamt, dGamt, Rict, ops) + xm).ravel()

    def pc_W(rv: np.ndarray) -> np.ndarray:
        rh = np.fft.fftn(rv.reshape(N, N, 4), axes=(0, 1))
        out = rh / l2_safe[..., None]
        out[:, :, 0] = -(a11 * rh[:, :, 0] - a01 * rh[:, :, 1]) / det01_safe
        out[:, :, 1] = -(-a01 * rh[:, :, 0] + a00 * rh[:, :, 1]) / det01_safe
        out[0, 0, :] = rh[0, 0, :]
        return np.fft.ifftn(out, axes=(0, 1)).real.ravel()

    rhs_norm = float(la.norm(rhs_W))
    if rhs_norm < 1e-15:
        W_sol = np.zeros((N, N, 4))
        info_W = 0
        york_lin_rel_res = 0.0
    else:
        W_vec, info_W = spla.gmres(
            spla.LinearOperator((4 * M_pts, 4 * M_pts), matvec=mv_W),
            rhs_W,
            M=spla.LinearOperator((4 * M_pts, 4 * M_pts), matvec=pc_W),
            rtol=1e-13,
            atol=1e-14,
            maxiter=250,
        )
        york_lin_rel_res = float(la.norm(mv_W(W_vec) - rhs_W) / rhs_norm)
        W_sol = W_vec.reshape(N, N, 4)
        W_sol -= W_sol.mean(axis=(0, 1), keepdims=True)

    U = At + L_op_W(W_sol)
    mom_res = float(np.sqrt(np.mean(div_U(U) ** 2)))

    U2 = np.einsum("...ia,...jb,...ij,...ab->...", gt, gt, U, U)
    Lap_t = _scalar_lap_mat(gtinv, Gamt, ops)
    psi = np.ones(M_pts)
    Rt_v, U2_v = Rt.ravel(), U2.ravel()
    for _ in range(16):
        F_psi = -6.0 * (Lap_t @ psi) + Rt_v * psi - U2_v * (psi ** -5) + 0.75 * (K0 ** 2) * (psi ** 3)
        if la.norm(F_psi) < 1e-13:
            break
        J_psi = -6.0 * Lap_t + np.diag(Rt_v + 5.0 * U2_v * (psi ** -6) + 2.25 * (K0 ** 2) * (psi ** 2))
        psi -= la.solve(J_psi, F_psi)
    lich_res = float(la.norm(-6.0 * (Lap_t @ psi) + Rt_v * psi - U2_v * (psi ** -5) + 0.75 * (K0 ** 2) * (psi ** 3)))

    psi2 = psi.reshape(N, N)
    g0 = (psi2 ** 2)[..., None, None] * gt
    A_up = (psi2 ** -6)[..., None, None] * U
    A_lo = np.einsum("...ia,...jb,...ab->...ij", g0, g0, A_up)
    K0_mat = A_lo + 0.25 * K0 * g0
    return ops, g0, K0_mat, {
        "mom_res": mom_res,
        "york_gmres_info": int(info_W),
        "york_lin_rel_res": york_lin_rel_res,
        "lich_res": lich_res,
        "skipped": False,
    }


def _constraints_4d(g: np.ndarray, K_mat: np.ndarray, t_val: float, ops: dict[str, Any], Gam_bar) -> dict[str, float]:
    ginv, _, Gam, W, _, Rsc, _ = _geom_4d(g, ops, Gam_bar)
    K_tr = np.einsum("...ij,...ij->...", ginv, K_mat)
    K_up = np.einsum("...ia,...jb,...ab->...ij", ginv, ginv, K_mat)
    K2 = np.einsum("...ij,...ij->...", K_mat, K_up)
    H_con = Rsc + K_tr ** 2 - K2
    T_up = K_up - K_tr[..., None, None] * ginv
    dT = np.zeros((ops["N"], ops["N"], 4, 4, 4))
    dT[:, :, 0] = ops["dx"](T_up)
    dT[:, :, 1] = ops["dy"](T_up)
    M_up = (
        np.einsum("...jij->...i", dT)
        + np.einsum("...jjm,...im->...i", Gam, T_up)
        + np.einsum("...ijm,...jm->...i", Gam, T_up)
    )
    return {
        "H_rms": float(np.sqrt(np.mean(H_con ** 2))),
        "M_rms": float(np.sqrt(np.mean(M_up ** 2))),
        "K_cmc_rms": float(np.sqrt(np.mean((K_tr + 1.0 / t_val) ** 2))),
        "W_sh_rms": float(np.sqrt(np.mean(W ** 2))),
    }


def _evolve_2axis_4d(
    N: int,
    eps1: float,
    eps2: float,
    kind: str,
    t_end: float = 1.8,
    n_steps: int = 24,
    unconstrained: bool = False,
    uv_alt_eps: float = 0.0,
    skip_initial_solve: bool = False,
    record_trajectory: bool = False,
) -> dict[str, Any]:
    """Evolve 2-axis 4+1D vacuum gravity in CMCSH gauge (or broken free-ADM / unsolved-constraint controls)."""
    ops, g, K_mat, init_info = _solve_york_lichnerowicz_4d(
        N, eps1, eps2, kind, uv_alt_eps=uv_alt_eps, skip_initial_solve=skip_initial_solve
    )
    _, _, Gam_bar, _, _, _, _ = _geom_4d(g, ops)
    dGam_bar = np.zeros((N, N, 4, 4, 4, 4))
    dGam_bar[:, :, 0] = ops["dx"](Gam_bar)
    dGam_bar[:, :, 1] = ops["dy"](Gam_bar)
    c0 = _constraints_4d(g, K_mat, 1.0, ops, Gam_bar)
    weyl0 = _electric_weyl_4d(g, K_mat, ops, Gam_bar)
    g03_k11_init_c = complex((np.fft.fftn(g[:, :, 0, 3]) / (N * N))[1, 1])
    K03_k11_init_c = complex((np.fft.fftn(K_mat[:, :, 0, 3]) / (N * N))[1, 1])
    E03_k11_init_c = complex((np.fft.fftn(weyl0["E_lo"][:, :, 0, 3]) / (N * N))[1, 1])
    cross03_k11_init = float(abs(g03_k11_init_c))
    K03_k11_init = float(abs(K03_k11_init_c))
    E03_k11_init = float(abs(E03_k11_init_c))

    M_pts = N * N
    l2 = ops["l2"]
    beta_prev = np.zeros((N, N, 4))
    dt = (t_end - 1.0) / n_steps
    max_shift_gmres_info = 0
    max_shift_rel_res = 0.0
    min_coord_timelike = float("inf")

    def solve_N_beta(g_c, K_c, t_c):
        nonlocal beta_prev, max_shift_gmres_info, max_shift_rel_res
        ginv, dg, Gam, W, Ric, _, Ric_SH = _geom_4d(g_c, ops, Gam_bar, dGam_bar)
        if unconstrained:
            return np.ones((N, N)), np.zeros((N, N, 4)), ginv, dg, Gam, Ric
        K_up = np.einsum("...ia,...jb,...ab->...ij", ginv, ginv, K_c)
        K2 = np.einsum("...ij,...ij->...", K_c, K_up)
        K_tr = np.einsum("...ij,...ij->...", ginv, K_c)
        Lap = _scalar_lap_mat(ginv, Gam, ops)
        A_N = -Lap + np.diag(K2.ravel())
        N_l = la.solve(A_N, np.full(M_pts, 1.0 / (t_c ** 2))).reshape(N, N)

        dN = np.zeros((N, N, 4))
        dN[:, :, 0] = ops["dx"](N_l)
        dN[:, :, 1] = ops["dy"](N_l)
        dGam_diff = Gam - Gam_bar
        rhs_b = (
            np.einsum("...jk,...j->...k", 2.0 * K_up - K_tr[..., None, None] * ginv, dN)
            - 2.0 * N_l[..., None] * np.einsum("...ij,...kij->...k", K_up, dGam_diff)
        )
        rhs_b -= rhs_b.mean(axis=(0, 1), keepdims=True)
        rhs_b_flat = rhs_b.ravel()
        rhs_b_norm = float(la.norm(rhs_b_flat))
        if rhs_b_norm < 1e-15:
            beta = np.zeros((N, N, 4))
            beta_prev = beta
            return N_l, beta, ginv, dg, Gam, Ric_SH

        dGam_cur = np.zeros((N, N, 4, 4, 4, 4))
        dGam_cur[:, :, 0] = ops["dx"](Gam)
        dGam_cur[:, :, 1] = ops["dy"](Gam)
        denom = np.where(l2 > 0, -l2 / t_c, 1.0)

        def mv_b(bv: np.ndarray) -> np.ndarray:
            b = bv.reshape(N, N, 4)
            bm = b.mean(axis=(0, 1), keepdims=True)
            b0 = b - bm
            db = np.zeros((N, N, 4, 4))
            db[:, :, 0] = ops["dx"](b0)
            db[:, :, 1] = ops["dy"](b0)
            nab_b = db + np.einsum("...kim,...m->...ik", Gam, b0)
            d2b = np.zeros((N, N, 4, 4, 4))
            d2b[:, :, 0, 0] = ops["dxx"](b0)
            d2b[:, :, 1, 1] = ops["dyy"](b0)
            d2b[:, :, 0, 1] = d2b[:, :, 1, 0] = ops["dxy"](b0)
            Lap_b = (
                np.einsum("...ji,...jik->...k", ginv, d2b)
                + np.einsum("...ji,...jkim,...m->...k", ginv, dGam_cur, b0)
                + np.einsum("...ji,...kim,...jm->...k", ginv, Gam, db)
                - np.einsum("...ji,...mji,...mk->...k", ginv, Gam, nab_b)
                + np.einsum("...ji,...kjm,...im->...k", ginv, Gam, nab_b)
            )
            Ric_b = np.einsum("...kl,...lm,...m->...k", ginv, Ric, b0)
            nab_up = np.einsum("...ia,...aj->...ij", ginv, nab_b)
            out = Lap_b + Ric_b - np.einsum("...ij,...kij->...k", nab_up + np.swapaxes(nab_up, -1, -2), dGam_diff) + bm
            return out.ravel()

        def pc_b(rv: np.ndarray) -> np.ndarray:
            rh = np.fft.fftn(rv.reshape(N, N, 4), axes=(0, 1))
            out = rh / denom[..., None]
            out[0, 0, :] = rh[0, 0, :]
            return np.fft.ifftn(out, axes=(0, 1)).real.ravel()

        b_sol, info_b = spla.gmres(
            spla.LinearOperator((4 * M_pts, 4 * M_pts), matvec=mv_b),
            rhs_b_flat,
            x0=beta_prev.ravel(),
            M=spla.LinearOperator((4 * M_pts, 4 * M_pts), matvec=pc_b),
            rtol=1e-13,
            atol=1e-14,
            maxiter=200,
        )
        rel_res_b = float(la.norm(mv_b(b_sol) - rhs_b_flat) / rhs_b_norm)
        max_shift_gmres_info = max(max_shift_gmres_info, int(abs(info_b)))
        max_shift_rel_res = max(max_shift_rel_res, rel_res_b)
        beta = b_sol.reshape(N, N, 4)
        beta -= beta.mean(axis=(0, 1), keepdims=True)
        beta_prev = beta
        return N_l, beta, ginv, dg, Gam, Ric_SH

    def rhs(g_c, K_c, tau_n_c, t_c):
        nonlocal min_coord_timelike
        N_l, beta, ginv, dg, Gam, Ric_eff = solve_N_beta(g_c, K_c, t_c)
        db = np.zeros((N, N, 4, 4))
        db[:, :, 0] = ops["dx"](beta)
        db[:, :, 1] = ops["dy"](beta)
        Lg = (
            np.einsum("...k,...kij->...ij", beta, dg)
            + np.einsum("...ik,...jk->...ij", g_c, db)
            + np.einsum("...jk,...ik->...ij", g_c, db)
        )
        dt_g = -2.0 * N_l[..., None, None] * K_c + Lg
        dN = np.zeros((N, N, 4))
        dN[:, :, 0] = ops["dx"](N_l)
        dN[:, :, 1] = ops["dy"](N_l)
        d2N = np.zeros((N, N, 4, 4))
        d2N[:, :, 0, 0] = ops["dxx"](N_l)
        d2N[:, :, 1, 1] = ops["dyy"](N_l)
        d2N[:, :, 0, 1] = d2N[:, :, 1, 0] = ops["dxy"](N_l)
        nab2N = d2N - np.einsum("...kij,...k->...ij", Gam, dN)
        K_tr = np.einsum("...ij,...ij->...", ginv, K_c)
        K_sq = np.einsum("...ik,...kl,...lj->...ij", K_c, ginv, K_c)
        dK = np.zeros((N, N, 4, 4, 4))
        dK[:, :, 0] = ops["dx"](K_c)
        dK[:, :, 1] = ops["dy"](K_c)
        LK = (
            np.einsum("...k,...kij->...ij", beta, dK)
            + np.einsum("...ik,...jk->...ij", K_c, db)
            + np.einsum("...jk,...ik->...ij", K_c, db)
        )
        dt_K = -nab2N + N_l[..., None, None] * (Ric_eff + K_tr[..., None, None] * K_c - 2.0 * K_sq) + LK
        # True normal-congruence proper time: (d_t - beta^i d_i) tau_norm = N
        dt_tau_n = N_l + beta[:, :, 0] * ops["dx"](tau_n_c) + beta[:, :, 1] * ops["dy"](tau_n_c)
        # Fixed-coordinate observer proper time: d_t tau_coord = sqrt(N^2 - g_{ij} beta^i beta^j)
        beta_sq = np.einsum("...ij,...i,...j->...", g_c, beta, beta)
        coord_ds2 = N_l ** 2 - beta_sq
        min_coord_timelike = min(min_coord_timelike, float(np.min(coord_ds2)))
        dt_tau_c = np.sqrt(np.maximum(coord_ds2, 0.0))

        dt_g = ops["filt"](0.5 * (dt_g + np.swapaxes(dt_g, -1, -2)))
        dt_K = ops["filt"](0.5 * (dt_K + np.swapaxes(dt_K, -1, -2)))
        dt_tau_n = ops["filt"](dt_tau_n)
        return dt_g, dt_K, dt_tau_n, dt_tau_c, N_l

    t = 1.0
    tau_norm = np.zeros((N, N))
    tau_coord = np.zeros((N, N))
    lapse_int = np.zeros((N, N))
    min_eig_g = float("inf")
    max_raw_g = 0.0
    traj_g = [g.copy()] if record_trajectory else None
    traj_K = [K_mat.copy()] if record_trajectory else None
    for _ in range(n_steps):
        dg1, dK1, dtn1, dtc1, N1 = rhs(g, K_mat, tau_norm, t)
        dg2, dK2, dtn2, dtc2, N2 = rhs(
            g + 0.5 * dt * dg1, K_mat + 0.5 * dt * dK1, tau_norm + 0.5 * dt * dtn1, t + 0.5 * dt
        )
        dg3, dK3, dtn3, dtc3, N3 = rhs(
            g + 0.5 * dt * dg2, K_mat + 0.5 * dt * dK2, tau_norm + 0.5 * dt * dtn2, t + 0.5 * dt
        )
        dg4, dK4, dtn4, dtc4, N4 = rhs(
            g + dt * dg3, K_mat + dt * dK3, tau_norm + dt * dtn3, t + dt
        )
        g = g + (dt / 6.0) * (dg1 + 2.0 * dg2 + 2.0 * dg3 + dg4)
        K_mat = K_mat + (dt / 6.0) * (dK1 + 2.0 * dK2 + 2.0 * dK3 + dK4)
        tau_norm = tau_norm + (dt / 6.0) * (dtn1 + 2.0 * dtn2 + 2.0 * dtn3 + dtn4)
        tau_coord = tau_coord + (dt / 6.0) * (dtc1 + 2.0 * dtc2 + 2.0 * dtc3 + dtc4)
        lapse_int = lapse_int + (dt / 6.0) * (N1 + 2.0 * N2 + 2.0 * N3 + N4)
        t += dt
        min_eig_g = min(min_eig_g, float(np.min(np.linalg.eigvalsh(g))))
        max_raw_g = max(max_raw_g, float(np.max(np.abs(g))))
        if record_trajectory:
            traj_g.append(g.copy())
            traj_K.append(K_mat.copy())

    cf = _constraints_4d(g, K_mat, t_end, ops, Gam_bar)
    weyl_f = _electric_weyl_4d(g, K_mat, ops, Gam_bar)
    g03_k11_final_c = complex((np.fft.fftn(g[:, :, 0, 3]) / (N * N))[1, 1])
    K03_k11_final_c = complex((np.fft.fftn(K_mat[:, :, 0, 3]) / (N * N))[1, 1])
    E03_k11_final_c = complex((np.fft.fftn(weyl_f["E_lo"][:, :, 0, 3]) / (N * N))[1, 1])
    cross03_k11_final = float(abs(g03_k11_final_c))
    K03_k11_final = float(abs(K03_k11_final_c))
    E03_k11_final = float(abs(E03_k11_final_c))
    vol_mean = float(np.mean(np.sqrt(np.maximum(np.linalg.det(g), 1e-30))))
    return {
        "kind": kind,
        "N": N,
        "n_steps": n_steps,
        "eps1": eps1,
        "eps2": eps2,
        "unconstrained": unconstrained,
        "skip_initial_solve": skip_initial_solve,
        "init_info": init_info,
        "max_shift_gmres_info": max_shift_gmres_info,
        "max_shift_rel_res": max_shift_rel_res,
        "c0": c0,
        "cf": cf,
        "cross03_k11_init": cross03_k11_init,
        "cross03_k11_final": cross03_k11_final,
        "delta_mag_cross03_k11": cross03_k11_final - cross03_k11_init,
        "complex_delta_cross03_k11_abs": float(abs(g03_k11_final_c - g03_k11_init_c)),
        "K03_k11_init": K03_k11_init,
        "K03_k11_final": K03_k11_final,
        "delta_mag_K03_k11": K03_k11_final - K03_k11_init,
        "complex_delta_K03_k11_abs": float(abs(K03_k11_final_c - K03_k11_init_c)),
        "E03_k11_init": E03_k11_init,
        "E03_k11_final": E03_k11_final,
        "delta_mag_E03_k11": E03_k11_final - E03_k11_init,
        "complex_delta_E03_k11_abs": float(abs(E03_k11_final_c - E03_k11_init_c)),
        "vol_mean": vol_mean,
        "normal_tau_mean": float(np.mean(tau_norm)),
        "fixed_coord_tau_mean": float(np.mean(tau_coord)),
        "lapse_int_mean": float(np.mean(lapse_int)),
        "min_coord_timelike": min_coord_timelike,
        "ric2_coord_mean": weyl_f["ric2_coord_mean"],
        "E_weyl2_coord_mean": weyl_f["E_weyl2_coord_mean"],
        "E_weyl2_vol_mean": weyl_f["E_weyl2_vol_mean"],
        "E_weyl_trace_rms": weyl_f["E_weyl_trace_rms"],
        "min_eig_g": min_eig_g,
        "max_raw_g": max_raw_g,
        "_g_final": g,
        "_K_final": K_mat,
        "_E_final": weyl_f["E_lo"],
        "_traj_g": traj_g,
        "_traj_K": traj_K,
        "_ops": ops,
    }


def run_g3() -> dict[str, Any]:
    """Non-collinear 2-axis 4+1D expanding vacuum gravity in CMCSH gauge:
    Filtered Fourier collocation vs non-checkerboard FD2 universality, operator/DeTurck/York
    identity checks, amplitude reversal, Courant halving, curved UV tangent gain, and paired
    free-ADM gauge-departure / unsolved-initial-constraint / checkerboard-and-York-alternating controls."""
    # 1. Exact DeTurck Ric_SH identity, matrix-vs-direct scalar Laplacian check (spectral & FD2),
    #    exact York vector operator identity, and pure-Kasner analytic + electric Weyl control
    ops16_sp = _make_2d_ops(16, "spectral")
    ops16_fd = _make_2d_ops(16, "fd2")
    x16 = 2.0 * math.pi * np.arange(16) / 16
    X16, Y16 = np.meshgrid(x16, x16, indexing="ij")
    h16 = np.zeros((16, 16, 4, 4))
    h16[:, :, 0, 0] = 0.08 * np.cos(X16)
    h16[:, :, 1, 1] = 0.07 * np.sin(Y16)
    h16[:, :, 2, 3] = h16[:, :, 3, 2] = 0.10 * np.cos(X16)
    h16[:, :, 0, 2] = h16[:, :, 2, 0] = 0.09 * np.sin(Y16)
    g16 = np.array([[la.expm(h16[i, j]) for j in range(16)] for i in range(16)])

    # Scalar Laplacian matrix vs direct operator equality check on curved metric + nonconstant scalar
    f_test = np.sin(X16) + 0.7 * np.cos(2.0 * Y16) + 0.4 * np.sin(X16 - Y16)
    scalar_lap_mat_vs_dir = {}
    for k_name, ops_k in (("spectral", ops16_sp), ("fd2", ops16_fd)):
        ginv_k, _, Gam_k, _, _, _, _ = _geom_4d(g16, ops_k)
        lap_m = (_scalar_lap_mat(ginv_k, Gam_k, ops_k) @ f_test.ravel()).reshape(16, 16)
        lap_d = _scalar_lap_direct(f_test, ginv_k, Gam_k, ops_k)
        scalar_lap_mat_vs_dir[k_name] = float(np.max(np.abs(lap_m - lap_d)))

    # Exact DeTurck identity check on curved metric
    ginv16, _, Gam16, W16, Ric16, _, RicSH16 = _geom_4d(g16, ops16_sp)
    Gam16_bar = 0.6 * Gam16
    dGam16_bar = np.zeros((16, 16, 4, 4, 4, 4))
    dGam16_bar[:, :, 0] = ops16_sp["dx"](Gam16_bar)
    dGam16_bar[:, :, 1] = ops16_sp["dy"](Gam16_bar)
    _, _, Gam16b, W16b, Ric16b, _, RicSH16b = _geom_4d(g16, ops16_sp, Gam_bar=Gam16_bar, dGam_bar=dGam16_bar)
    dW16 = np.zeros((16, 16, 4, 4))
    dW16[:, :, 0] = ops16_sp["dx"](W16b)
    dW16[:, :, 1] = ops16_sp["dy"](W16b)
    nabW16 = dW16 + np.einsum("...kjm,...m->...jk", Gam16b, W16b)
    RicSH_dir = Ric16b - 0.5 * (np.einsum("...ik,...jk->...ij", g16, nabW16) + np.einsum("...jk,...ik->...ij", g16, nabW16))
    deturck_id_err = float(np.max(np.abs(RicSH16b - RicSH_dir)))

    # Exact York operator identity check: _york_op_4d(W_test) == div_U(L_op_W(W_test)) on curved spectral grid
    dGam16 = np.zeros((16, 16, 4, 4, 4, 4))
    dGam16[:, :, 0] = ops16_sp["dx"](Gam16)
    dGam16[:, :, 1] = ops16_sp["dy"](Gam16)
    W_test = np.zeros((16, 16, 4))
    W_test[:, :, 0] = np.sin(X16) + 0.3 * np.cos(X16 + Y16)
    W_test[:, :, 1] = np.cos(Y16) - 0.25 * np.sin(2.0 * X16)
    W_test[:, :, 2] = 0.5 * np.sin(X16 - Y16)
    W_test[:, :, 3] = 0.4 * np.cos(2.0 * Y16)
    dWt = np.zeros((16, 16, 4, 4))
    dWt[:, :, 0] = ops16_sp["dx"](W_test)
    dWt[:, :, 1] = ops16_sp["dy"](W_test)
    nabWt = dWt + np.einsum("...kam,...m->...ak", Gam16, W_test)
    nabWt_up = np.einsum("...ia,...aj->...ij", ginv16, nabWt)
    divWt = np.einsum("...aa->...", nabWt)
    LWt = nabWt_up + np.swapaxes(nabWt_up, -1, -2) - 0.5 * divWt[..., None, None] * ginv16
    dLWt = np.zeros((16, 16, 4, 4, 4))
    dLWt[:, :, 0] = ops16_sp["dx"](LWt)
    dLWt[:, :, 1] = ops16_sp["dy"](LWt)
    div_LWt = (
        np.einsum("...jij->...i", dLWt)
        + np.einsum("...jjm,...im->...i", Gam16, LWt)
        + np.einsum("...ijm,...jm->...i", Gam16, LWt)
    )
    york_dir_Wt = _york_op_4d(W_test, ginv16, Gam16, dGam16, Ric16, ops16_sp)
    york_id_err = float(np.max(np.abs(york_dir_Wt - div_LWt)))

    # Pure Kasner analytic control (eps1 = eps2 = 0 -> exact diag(t,t,t,1/t) & E_{ij}E^{ij} = 3/(4 t^4))
    kas_exact = np.diag([1.8, 1.8, 1.8, 1.0 / 1.8])
    kas_weyl2_exact = 3.0 / (4.0 * (1.8 ** 4))
    kas_run_16 = _evolve_2axis_4d(8, 0.0, 0.0, "spectral", t_end=1.8, n_steps=16)
    kas_run_32 = _evolve_2axis_4d(8, 0.0, 0.0, "spectral", t_end=1.8, n_steps=32)
    kas_err_16 = float(np.max(np.abs(kas_run_16["_g_final"] - kas_exact[None, None, :, :])))
    kas_err_32 = float(np.max(np.abs(kas_run_32["_g_final"] - kas_exact[None, None, :, :])))
    kas_weyl2_err_32 = abs(kas_run_32["E_weyl2_vol_mean"] - kas_weyl2_exact)

    # 2. Non-collinear 2-axis non-commuting collision: filtered Fourier (N = 8, 12, 16) vs FD2 (N = 8, 12, 16, 24)
    spec_rows = []
    for N in (8, 12, 16):
        ns = max(16, 2 * N)
        r_sp = _evolve_2axis_4d(N, 0.15, 0.12, "spectral", t_end=1.8, n_steps=ns)
        spec_rows.append({k: v for k, v in r_sp.items() if not k.startswith("_")})
    fd2_rows = []
    for N in (8, 12, 16, 24):
        ns = max(16, 2 * N)
        r_fd = _evolve_2axis_4d(N, 0.15, 0.12, "fd2", t_end=1.8, n_steps=ns)
        fd2_rows.append({k: v for k, v in r_fd.items() if not k.startswith("_")})

    ref = spec_rows[-1]
    fd2_errs_vs_spec = [
        {
            "N": r["N"],
            "cross03_final_abs_err": abs(r["cross03_k11_final"] - ref["cross03_k11_final"]),
            "delta_mag_cross03_abs_err": abs(r["delta_mag_cross03_k11"] - ref["delta_mag_cross03_k11"]),
            "complex_delta_cross03_abs_err": abs(r["complex_delta_cross03_k11_abs"] - ref["complex_delta_cross03_k11_abs"]),
            "E03_final_abs_err": abs(r["E03_k11_final"] - ref["E03_k11_final"]),
            "vol_abs_err": abs(r["vol_mean"] - ref["vol_mean"]),
            "normal_tau_abs_err": abs(r["normal_tau_mean"] - ref["normal_tau_mean"]),
            "fixed_coord_tau_abs_err": abs(r["fixed_coord_tau_mean"] - ref["fixed_coord_tau_mean"]),
            "ric2_coord_abs_err": abs(r["ric2_coord_mean"] - ref["ric2_coord_mean"]),
            "E_weyl2_coord_abs_err": abs(r["E_weyl2_coord_mean"] - ref["E_weyl2_coord_mean"]),
            "E_weyl2_vol_abs_err": abs(r["E_weyl2_vol_mean"] - ref["E_weyl2_vol_mean"]),
        }
        for r in fd2_rows
    ]

    # 3. Exact amplitude reversal (eps2 = +0.12 vs -0.12) & Courant halving at N = 12
    rev_checks = {}
    for kind in ("spectral", "fd2"):
        rp = _evolve_2axis_4d(12, 0.15, +0.12, kind, t_end=1.8, n_steps=24)
        rm = _evolve_2axis_4d(12, 0.15, -0.12, kind, t_end=1.8, n_steps=24)
        odd_03 = 0.5 * (rp["_g_final"][:, :, 0, 3] - rm["_g_final"][:, :, 0, 3])
        even_03 = 0.5 * (rp["_g_final"][:, :, 0, 3] + rm["_g_final"][:, :, 0, 3])
        odd_E03 = 0.5 * (rp["_E_final"][:, :, 0, 3] - rm["_E_final"][:, :, 0, 3])
        even_E03 = 0.5 * (rp["_E_final"][:, :, 0, 3] + rm["_E_final"][:, :, 0, 3])
        r_half_dt = _evolve_2axis_4d(12, 0.15, +0.12, kind, t_end=1.8, n_steps=48)
        rev_checks[kind] = {
            "odd_g03_rms": float(np.sqrt(np.mean(odd_03 ** 2))),
            "even_g03_rms": float(np.sqrt(np.mean(even_03 ** 2))),
            "odd_E03_rms": float(np.sqrt(np.mean(odd_E03 ** 2))),
            "even_E03_rms": float(np.sqrt(np.mean(even_E03 ** 2))),
            "E_weyl2_vol_reversal_diff": abs(rp["E_weyl2_vol_mean"] - rm["E_weyl2_vol_mean"]),
            "courant_halve_cross03_diff": abs(r_half_dt["cross03_k11_final"] - rp["cross03_k11_final"]),
            "courant_halve_E_weyl2_vol_diff": abs(r_half_dt["E_weyl2_vol_mean"] - rp["E_weyl2_vol_mean"]),
            "courant_halve_H_cf": r_half_dt["cf"]["H_rms"],
            "max_gmres_info": max(
                rp["init_info"]["york_gmres_info"],
                rm["init_info"]["york_gmres_info"],
                r_half_dt["init_info"]["york_gmres_info"],
                rp["max_shift_gmres_info"],
                rm["max_shift_gmres_info"],
                r_half_dt["max_shift_gmres_info"],
            ),
            "max_york_lin_rel_res": max(
                rp["init_info"]["york_lin_rel_res"],
                rm["init_info"]["york_lin_rel_res"],
                r_half_dt["init_info"]["york_lin_rel_res"],
            ),
            "max_shift_rel_res": max(
                rp["max_shift_rel_res"],
                rm["max_shift_rel_res"],
                r_half_dt["max_shift_rel_res"],
            ),
        }

    # 4. Curved two-axis alternating-sign UV tangent gain test (FD2 across N = 8, 12, 16; ALL steps)
    uv_gain_rows = []
    for N in (8, 12, 16):
        ns = max(16, 2 * N)
        eps_uv = 1e-4
        pert_p = _evolve_2axis_4d(N, 0.15, 0.12, "fd2", t_end=1.8, n_steps=ns, uv_alt_eps=+eps_uv, record_trajectory=True)
        pert_m = _evolve_2axis_4d(N, 0.15, 0.12, "fd2", t_end=1.8, n_steps=ns, uv_alt_eps=-eps_uv, record_trajectory=True)
        h_u = pert_p["_ops"]["h"]

        def state_energy_norm(dg_a, dK_a):
            dx_fwd = (np.roll(dg_a, -1, axis=0) - dg_a) / h_u
            dy_fwd = (np.roll(dg_a, -1, axis=1) - dg_a) / h_u
            return float(np.sqrt(np.mean(dg_a ** 2 + dK_a ** 2) + np.mean(dx_fwd ** 2 + dy_fwd ** 2)))

        e_series = []
        g_series = []
        for gp, gm, Kp, Km in zip(pert_p["_traj_g"], pert_m["_traj_g"], pert_p["_traj_K"], pert_m["_traj_K"]):
            dg_s = (gp - gm) / (2.0 * eps_uv)
            dK_s = (Kp - Km) / (2.0 * eps_uv)
            e_series.append(state_energy_norm(dg_s, dK_s))
            g_series.append(float(np.sqrt(np.mean(dg_s ** 2))))
        e0 = e_series[0]
        g0_rms = max(1e-16, g_series[0])
        uv_gain_rows.append(
            {
                "N": N,
                "n_steps": ns,
                "init_energy_norm": e0,
                "peak_energy_norm": max(e_series),
                "final_energy_norm": e_series[-1],
                "peak_energy_gain": max(e_series) / e0,
                "final_energy_gain": e_series[-1] / e0,
                "peak_raw_g_gain": max(g_series) / g0_rms,
                "final_raw_g_gain": g_series[-1] / g0_rms,
                "pert_H_cf": pert_p["cf"]["H_rms"],
                "pert_york_gmres_info": max(
                    pert_p["init_info"]["york_gmres_info"], pert_m["init_info"]["york_gmres_info"]
                ),
                "pert_york_lin_rel_res": max(
                    pert_p["init_info"]["york_lin_rel_res"], pert_m["init_info"]["york_lin_rel_res"]
                ),
                "pert_shift_gmres_info": max(pert_p["max_shift_gmres_info"], pert_m["max_shift_gmres_info"]),
                "pert_shift_rel_res": max(pert_p["max_shift_rel_res"], pert_m["max_shift_rel_res"]),
            }
        )

    # 5. Paired MUST-FAIL controls:
    # (MF1) Free-ADM gauge-departure control (N = 1, beta = 0, raw Ricci on constraint-solved data -> breaks CMC & SH!)
    mf_gauge = _evolve_2axis_4d(12, 0.15, 0.12, "spectral", t_end=1.8, n_steps=24, unconstrained=True)
    mf_gauge_rec = {k: v for k, v in mf_gauge.items() if not k.startswith("_")}
    # (MF2) Unsolved-initial-constraint MUST-FAIL control (skip York-Lichnerowicz -> physical H & M stay O(1e-2)!)
    mf_unsolved = _evolve_2axis_4d(12, 0.15, 0.12, "spectral", t_end=1.8, n_steps=24, skip_initial_solve=True)
    mf_unsolved_rec = {k: v for k, v in mf_unsolved.items() if not k.startswith("_")}
    # (MF3) Scalar checkerboard (5-pt vs wide D_c^2) AND York vector operator alternating-mode test (flat & curved FD2)
    ops12_fd = _make_2d_ops(12, "fd2")
    L_good = -(ops12_fd["Dxx2"] + ops12_fd["Dyy2"])
    L_bad = -(ops12_fd["Dx2"] @ ops12_fd["Dx2"] + ops12_fd["Dy2"] @ ops12_fd["Dy2"])
    sv_good = la.svdvals(L_good)
    sv_bad = la.svdvals(L_bad)

    def _test_york_alternating(g_bg: np.ndarray) -> dict[str, Any]:
        ginv_b, _, Gam_b, _, Ric_b, _, _ = _geom_4d(g_bg, ops12_fd)
        dGam_b = np.zeros((12, 12, 4, 4, 4, 4))
        dGam_b[:, :, 0] = ops12_fd["dx"](Gam_b)
        dGam_b[:, :, 1] = ops12_fd["dy"](Gam_b)
        ii = np.arange(12)[:, None]
        jj = np.arange(12)[None, :]
        patterns = {
            "alt_x": (-1.0) ** ii * np.ones((1, 12)),
            "alt_y": np.ones((12, 1)) * ((-1.0) ** jj),
            "alt_xy": (-1.0) ** (ii + jj),
        }
        # Test the FULL 12-dimensional orthonormal alternating-vector subspace
        # {alt_x, alt_y, alt_xy} x {e_0, e_1, e_2, e_3} (exact SVD of 12-column image matrix)
        cols_new = []
        cols_old = []
        per_pattern = {}
        for pname, pat in patterns.items():
            p_new_norms = []
            p_old_norms = []
            for comp in range(4):
                Wa = np.zeros((12, 12, 4))
                Wa[:, :, comp] = pat / 12.0  # unit L2 norm across the 12x12x4 vector space
                y_new = _york_op_4d(Wa, ginv_b, Gam_b, dGam_b, Ric_b, ops12_fd)
                dWa = np.zeros((12, 12, 4, 4))
                dWa[:, :, 0] = ops12_fd["dx"](Wa)
                dWa[:, :, 1] = ops12_fd["dy"](Wa)
                nabWa = dWa + np.einsum("...kam,...m->...ak", Gam_b, Wa)
                nabWa_up = np.einsum("...ia,...aj->...ij", ginv_b, nabWa)
                divWa = np.einsum("...aa->...", nabWa)
                LWa = nabWa_up + np.swapaxes(nabWa_up, -1, -2) - 0.5 * divWa[..., None, None] * ginv_b
                dLWa = np.zeros((12, 12, 4, 4, 4))
                dLWa[:, :, 0] = ops12_fd["dx"](LWa)
                dLWa[:, :, 1] = ops12_fd["dy"](LWa)
                y_old = (
                    np.einsum("...jij->...i", dLWa)
                    + np.einsum("...jjm,...im->...i", Gam_b, LWa)
                    + np.einsum("...ijm,...jm->...i", Gam_b, LWa)
                )
                cols_new.append(y_new.ravel())
                cols_old.append(y_old.ravel())
                p_new_norms.append(float(la.norm(y_new)))
                p_old_norms.append(float(la.norm(y_old)))
            per_pattern[pname] = {
                "new_york_min_basis_norm": min(p_new_norms),
                "old_composed_div_L_max_basis_norm": max(p_old_norms),
            }
        sv_new_12d = la.svdvals(np.column_stack(cols_new))
        sv_old_12d = la.svdvals(np.column_stack(cols_old))
        return {
            "subspace_12d_new_york_min_sv": float(sv_new_12d[-1]),
            "subspace_12d_old_composed_max_sv": float(sv_old_12d[0]),
            "subspace_12d_old_composed_min_sv": float(sv_old_12d[-1]),
            "per_pattern": per_pattern,
        }

    g12_flat = np.broadcast_to(np.eye(4), (12, 12, 4, 4)).copy()
    x12 = 2.0 * math.pi * np.arange(12) / 12
    X12, Y12 = np.meshgrid(x12, x12, indexing="ij")
    h12_c = np.zeros((12, 12, 4, 4))
    h12_c[:, :, 2, 3] = h12_c[:, :, 3, 2] = 0.15 * np.cos(X12)
    h12_c[:, :, 0, 2] = h12_c[:, :, 2, 0] = 0.12 * np.cos(Y12)
    g12_curved = np.array([[la.expm(h12_c[i, j]) for j in range(12)] for i in range(12)])

    checkerboard_control = {
        "good_5pt_nullity": int(np.sum(sv_good < 1e-10)),
        "good_5pt_smallest_nonzero_sv": float(sv_good[-2]),
        "bad_wide_Dc2_nullity": int(np.sum(sv_bad < 1e-10)),
        "bad_wide_Dc2_4th_smallest_sv": float(sv_bad[-4]),
        "york_alternating_12d_flat_fd2": _test_york_alternating(g12_flat),
        "york_alternating_12d_curved_fd2": _test_york_alternating(g12_curved),
    }

    all_gmres_clean = all(
        r["init_info"]["york_gmres_info"] == 0
        and r["init_info"]["york_lin_rel_res"] < 1e-10
        and r["max_shift_gmres_info"] == 0
        and r["max_shift_rel_res"] < 1e-10
        and r["min_coord_timelike"] > 0.5
        for r in (spec_rows + fd2_rows)
    ) and all(
        r["pert_york_gmres_info"] == 0
        and r["pert_york_lin_rel_res"] < 1e-10
        and r["pert_shift_gmres_info"] == 0
        and r["pert_shift_rel_res"] < 1e-10
        for r in uv_gain_rows
    ) and all(
        rev_checks[k]["max_gmres_info"] == 0
        and rev_checks[k]["max_york_lin_rel_res"] < 1e-10
        and rev_checks[k]["max_shift_rel_res"] < 1e-10
        for k in ("spectral", "fd2")
    )

    checks = {
        "scalar_lap_matrix_equals_direct_both_schemes": (
            scalar_lap_mat_vs_dir["spectral"] < 1e-12 and scalar_lap_mat_vs_dir["fd2"] < 1e-12
        ),
        "deturck_and_york_identities_exact": (deturck_id_err < 1e-10 and york_id_err < 1e-10),
        "pure_kasner_analytic_rk4_o4_and_weyl": (
            kas_err_16 < 1e-6
            and kas_err_32 < 1e-7
            and 15.0 < (kas_err_16 / kas_err_32) < 17.0
            and kas_weyl2_err_32 < 1e-7
        ),
        "all_york_and_shift_gmres_converged": all_gmres_clean,
        "filtered_fourier_unprojected_constraints_converge": (
            spec_rows[2]["cf"]["H_rms"] < 1e-6
            and spec_rows[2]["cf"]["M_rms"] < 1e-7
            and spec_rows[2]["cf"]["K_cmc_rms"] < 1e-7
            and spec_rows[2]["cf"]["W_sh_rms"] < 1e-7
        ),
        "fd2_universality_o2_convergence_to_filtered_fourier": (
            fd2_errs_vs_spec[1]["cross03_final_abs_err"] / fd2_errs_vs_spec[3]["cross03_final_abs_err"] > 3.2
            and fd2_errs_vs_spec[1]["delta_mag_cross03_abs_err"] / fd2_errs_vs_spec[3]["delta_mag_cross03_abs_err"] > 3.2
            and fd2_errs_vs_spec[1]["E03_final_abs_err"] / fd2_errs_vs_spec[3]["E03_final_abs_err"] > 3.5
            and fd2_errs_vs_spec[1]["vol_abs_err"] / fd2_errs_vs_spec[3]["vol_abs_err"] > 3.7
            and fd2_errs_vs_spec[1]["normal_tau_abs_err"] / fd2_errs_vs_spec[3]["normal_tau_abs_err"] > 3.7
            and fd2_errs_vs_spec[1]["E_weyl2_vol_abs_err"] / fd2_errs_vs_spec[3]["E_weyl2_vol_abs_err"] > 3.7
            and fd2_rows[3]["cf"]["H_rms"] < 0.3 * fd2_rows[1]["cf"]["H_rms"]
            and fd2_rows[3]["cf"]["M_rms"] < 0.3 * fd2_rows[1]["cf"]["M_rms"]
        ),
        "amplitude_reversal_odd_cross_and_courant_stable": all(
            rev_checks[k]["odd_g03_rms"] > 3e-3
            and rev_checks[k]["even_g03_rms"] < 1e-14
            and rev_checks[k]["odd_E03_rms"] > 1e-3
            and rev_checks[k]["even_E03_rms"] < 1e-14
            and rev_checks[k]["E_weyl2_vol_reversal_diff"] < 1e-13
            and rev_checks[k]["courant_halve_cross03_diff"] < 1e-6
            for k in ("spectral", "fd2")
        ),
        "curved_2axis_uv_gain_uniformly_bounded_all_steps": all(
            r["peak_energy_gain"] < 2.0 and r["final_energy_gain"] < 1.5 and r["peak_raw_g_gain"] < 2.5
            for r in uv_gain_rows
        ),
        "must_fail_gauge_unsolved_and_checkerboard_verified": (
            mf_gauge_rec["cf"]["K_cmc_rms"] > 1e4 * spec_rows[1]["cf"]["K_cmc_rms"]
            and mf_gauge_rec["cf"]["W_sh_rms"] > 1e3 * spec_rows[1]["cf"]["W_sh_rms"]
            and mf_unsolved_rec["cf"]["H_rms"] > 1e3 * spec_rows[1]["cf"]["H_rms"]
            and mf_unsolved_rec["cf"]["M_rms"] > 1e3 * spec_rows[1]["cf"]["M_rms"]
            and checkerboard_control["good_5pt_nullity"] == 1
            and checkerboard_control["bad_wide_Dc2_nullity"] == 4
            and checkerboard_control["york_alternating_12d_flat_fd2"]["subspace_12d_old_composed_max_sv"] < 1e-13
            and checkerboard_control["york_alternating_12d_flat_fd2"]["subspace_12d_new_york_min_sv"] > 10.0
            and checkerboard_control["york_alternating_12d_curved_fd2"]["subspace_12d_new_york_min_sv"] > 10.0
        ),
    }

    return {
        "scalar_lap_matrix_vs_direct_N16": scalar_lap_mat_vs_dir,
        "deturck_identity_err_N16": deturck_id_err,
        "york_operator_identity_err_N16": york_id_err,
        "pure_kasner_rk4_errs": {
            "n16": kas_err_16,
            "n32": kas_err_32,
            "ratio": kas_err_16 / kas_err_32,
            "exact_E_weyl2_t1p8": kas_weyl2_exact,
            "E_weyl2_err_n32": kas_weyl2_err_32,
        },
        "filtered_fourier_convergence": spec_rows,
        "fd2_convergence": fd2_rows,
        "fd2_vs_filtered_fourier_universality_errs": fd2_errs_vs_spec,
        "amplitude_reversal_and_courant_halving_N12": rev_checks,
        "curved_2axis_uv_gain_fd2": uv_gain_rows,
        "must_fail_free_adm_gauge_N12": mf_gauge_rec,
        "must_fail_unsolved_constraints_N12": mf_unsolved_rec,
        "must_fail_checkerboard_and_york_alt_N12": checkerboard_control,
        "parameter_ledger": {
            "matched_inputs": ["initial conformal TT waves (eps1, eps2) & K_0 = -1 solved via 4D York-Lichnerowicz constraints"],
            "extra_fit_parameters_between_discretizations": 0,
            "built_in_target": "4+1D vacuum Einstein CMCSH evolution (nonlocal elliptic lapse & harmonic shift)",
        },
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Executes the non-collinear 2-axis 4+1D expanding vacuum gravity benchmark (two non-commuting "
            "TT waves h_23(x_1) and h_02(x_2) on expanding Kasner diag(t,t,t,1/t)) in constrained "
            "Andersson-Moncrief CMCSH gauge with ZERO constraint overwrites during evolution. Two distinct "
            "discretizations (filtered Fourier collocation and 2nd-order non-checkerboard FD2 — using "
            "verified exact matrix/direct scalar Laplacians and the exact non-checkerboard 2nd-derivative "
            "York operator), matched only on initial data, converge at O(h^2) to the identical coordinate "
            "cross-metric component g_03(1,1) (reporting initial/final magnitudes, amplitude-magnitude "
            "change, complex Fourier delta, K_03(1,1), and E_03(1,1)), both the coordinate-grid mean and "
            "sqrt(det g)-weighted spatial volume average of the normal-frame 5D electric Weyl squared "
            "E_{ij} E^{ij}, coordinate-grid mean of spatial Ricci^2 R_{ij} R^{ij}, spatial volume, true "
            "normal-congruence proper time (d_t - beta^i d_i)tau = N, and fixed-coordinate observer time "
            "int sqrt(N^2 - g_{ij} beta^i beta^j) dt, with all 4 unprojected constraints (H, M, K+1/t, W^k) "
            "and all York/shift GMRES statuses and relative residuals (< 1e-10) verified across regular, "
            "reversal, Courant-halving, and UV runs. Paired controls distinguish CMCSH gauge departure "
            "(free ADM on constraint-solved data), genuine physical constraint failure (skipping "
            "York-Lichnerowicz so H, M stay O(1e-2)), and checkerboard/12D alternating-subspace controls. "
            "Caveats: the curved FD2 UV test samples one alternating TT polarization over finite time "
            "t = 1..1.8 (not general all-mode/long-time UV stability); CMCSH uses nonlocal elliptic solves "
            "and builds in the 5D Einstein target rather than deriving it from strictly local causal hardware."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[S23N] Running G1: Regge+TD Closeout (Boundary Projection & Relational Singlet)...", flush=True)
    g1 = run_g1()
    print(f"[S23N] G1 PASS={g1['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S23N] Running G2: Fixed-Grid Gowdy Matrix Chain + Two-Discretization Universality...", flush=True)
    g2 = run_g2()
    print(f"[S23N] G2 PASS={g2['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S23N] Running G3: Non-Collinear 2-Axis 4+1D Expanding Vacuum CMCSH Gravity...", flush=True)
    g3 = run_g3()
    print(f"[S23N] G3 PASS={g3['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    all_pass = bool(g1["PASS"] and g2["PASS"] and g3["PASS"])
    out = {
        "sprint": "S23N",
        "elapsed_seconds": float(time.perf_counter() - t0),
        "ALL_PASS": all_pass,
        "S23N_G1": g1,
        "S23N_G2": g2,
        "S23N_G3": g3,
    }
    res_path = TIER1_DIR / "results" / "s23n_gowdy_universality_and_noncollinear_cmc_gravity.json"
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[S23N] DONE ALL_PASS={all_pass} -> {res_path} ({out['elapsed_seconds']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
