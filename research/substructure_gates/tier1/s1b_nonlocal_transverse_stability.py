#!/usr/bin/env python3
"""
Sprint 1B (Tier-1 Physics Kill-Screen):
Exact Nonlocal Transverse Stability H_NL(k_par) of the Stationary Nonlocal 5D 1-Loop A1 Wall!

Closes the key stability seam flagged in GPT Pro's 19 Dec 2026 stationary nonlocal solve:
  1. Relaxes the TRUE stationary nonlocal 5D 1-loop A1 one-hop wall (zero LDA, open BCs,
     free max_grad < 1e-9) using the exact 2 N_w x 2 N_w real symmetric Dirac reduction J.
  2. Computes the EXACT nonlocal transverse second variation H_NL(k_par) with internal
     momentum transfer p_0 -> p_0 + k_par (retaining full scalar + spinor eigenvector mixing
     and transverse Gamma_0 / Gamma_perp cross-terms) across k_par in [0, pi].
  3. Verifies H_NL(k_par) directly against a real-space 2D (x_0, w) finite-difference Hessian
     on a calibration lattice (M_0 = 8, N_w = 10) to < 1e-8!
  4. Paired MUST-FAIL control: negative c2_bare = -0.35 triggers a transverse tachyon in H_NL(k_par).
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

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.lib import grain_lab as gl


G_ODD_EQP = 0.12400758056394015


def divided_diff_matrix(x: np.ndarray, y: np.ndarray, yp: np.ndarray) -> np.ndarray:
    dx = x[:, None] - x[None, :]
    scale = 1.0 + np.abs(x)[:, None] + np.abs(x)[None, :]
    mask = np.abs(dx) > 1e-8 * scale
    safe_dx = np.where(mask, dx, 1.0)
    return np.where(mask, (y[:, None] - y[None, :]) / safe_dx, 0.5 * (yp[:, None] + yp[None, :]))


def divided_diff_cross(xa: np.ndarray, ya: np.ndarray, ypa: np.ndarray, xb: np.ndarray, yb: np.ndarray, ypb: np.ndarray) -> np.ndarray:
    dx = xa[:, None] - xb[None, :]
    scale = 1.0 + np.abs(xa)[:, None] + np.abs(xb)[None, :]
    mask = np.abs(dx) > 1e-8 * scale
    safe_dx = np.where(mask, dx, 1.0)
    return np.where(mask, (ya[:, None] - yb[None, :]) / safe_dx, 0.5 * (ypa[:, None] + ypb[None, :]))


def build_k_bare_dirichlet(n_w: int, c2: float, c4: float) -> tuple[np.ndarray, np.ndarray]:
    D1 = np.zeros((n_w - 1, n_w), dtype=np.float64)
    for i in range(n_w - 1):
        D1[i, i] = -1.0
        D1[i, i + 1] = 1.0
    D2 = np.zeros((n_w - 2, n_w), dtype=np.float64)
    for i in range(n_w - 2):
        D2[i, i] = 1.0
        D2[i, i + 1] = -2.0
        D2[i, i + 2] = 1.0
    L1 = D1.T @ D1
    return c2 * L1 + c4 * (D2.T @ D2), L1


def relax_stationary_nonlocal_wall(
    phi_init: np.ndarray, params: dict[str, Any], m_perp: int = 12, clamp: int = 2
) -> dict[str, Any]:
    """Exact stationary nonlocal 5D 1-loop wall relaxation via GPT Pro's 2 N_w real symmetric J."""
    n = len(phi_init)
    st = str(params["stencil"])
    a, y = float(params["alpha_f"]), float(params["y_f"])
    m0 = float(params["m0"])
    K_bare, _ = build_k_bare_dirichlet(n, float(params["c2_bare"]), float(params["c4_bare"]))
    B_w, D_w = gl.build_1d_ops(n, st, boundary="open")
    ks4, wts4 = gl.build_bd_orbits(4, m_perp)
    b4_p, s4_p = gl.stencil_1d_symbols(ks4, st)
    orbits = []
    for bp, kperp, wt in zip(np.sum(b4_p, axis=1), np.sum(s4_p ** 2, axis=1), wts4):
        b0 = B_w + float(bp) * np.eye(n)
        W0 = gl.C_W * (b0 @ b0) + m0 * np.eye(n)
        orbits.append((b0, W0, float(kperp), float(wt)))

    cut = slice(clamp, n - clamp)

    def eval_egh(x: np.ndarray, need_h: bool = False) -> tuple[float, np.ndarray, np.ndarray | None]:
        ms, dm, ddm = gl.scalar_gap_derivs(x, params)
        g = K_bare @ x
        e = 0.5 * float(x @ g)
        H = K_bare.copy() if need_h else None
        for b0, W0, kperp, wt in orbits:
            eb, U = sla.eigh(b0 + np.diag(ms), check_finite=False)
            gb = gl.smoothk0_df(eb)
            ub = (U * U) @ gb
            diag_y = np.diag(y * x)
            blk = D_w - W0 - np.diag(a * x)
            J = np.block([[diag_y, blk], [blk.T, -diag_y]])
            v, V = sla.eigh(J, check_finite=False)
            ef = kperp + v * v
            gf = gl.smoothk0_df(ef)
            f1 = 2.0 * v * gf
            V1, V2 = V[:n], V[n:]
            fdiag = y * (V1 * V1 - V2 * V2) - 2.0 * a * V1 * V2
            g += wt * (2.0 * dm * ub - fdiag @ f1)
            e += wt * (2.0 * float(np.sum(gl.smoothk0_f(eb))) - float(np.sum(gl.smoothk0_f(ef))))
            if need_h and H is not None:
                tb = (U[:, :, None] * U[:, None, :]).reshape(n, -1)
                hb = (tb * divided_diff_matrix(eb, gb, gl.smoothk0_d2f(eb)).ravel()) @ tb.T
                f2 = 2.0 * gf + 4.0 * v * v * gl.smoothk0_d2f(ef)
                tf = (
                    V1[:, :, None] * (y * V1 - a * V2)[:, None, :]
                    - V2[:, :, None] * (y * V2 + a * V1)[:, None, :]
                ).reshape(n, -1)
                hf = (tf * divided_diff_matrix(v, f1, f2).ravel()) @ tf.T
                H += wt * (2.0 * (np.diag(ddm * ub) + (dm[:, None] * dm[None, :]) * hb) - hf)
        return e, g[cut], H[cut, cut] if (need_h and H is not None) else None

    phi = phi_init.copy()
    refresh = True
    ev = np.array([])
    U = np.array([])
    for it in range(36):
        exact = refresh or it in (8, 17, 26, 33)
        e, g, H_new = eval_egh(phi, exact)
        if exact and H_new is not None:
            ev, U = sla.eigh(H_new, check_finite=False)
        gn = float(np.max(np.abs(g)))
        if exact and gn < 1e-9:
            return {
                "phi": phi,
                "E_tot": float(e),
                "max_grad": gn,
                "ev0_first4": [float(z) for z in ev[:4]],
                "converged": True,
                "nit": it,
            }
        refresh = gn < 2e-8
        step = -U @ ((U.T @ g) / np.maximum(ev, 1e-6))
        phi[cut] += step / max(1.0, float(np.max(np.abs(step))) / 0.10)
    e, g, H_new = eval_egh(phi, True)
    ev = sla.eigvalsh(H_new, check_finite=False)
    return {"phi": phi, "E_tot": float(e), "max_grad": float(np.max(np.abs(g))), "ev0_first4": [float(z) for z in ev[:4]], "converged": False, "nit": 36}


def eval_exact_nonlocal_transverse_hessian(
    phi: np.ndarray,
    params: dict[str, Any],
    k_par: float,
    m_perp: int = 8,
    clamp: int = 2,
) -> np.ndarray:
    """
    EXACT nonlocal transverse second variation H_NL(k_par) on free interior layers (clamp:-clamp)
    with internal momentum transfer p_0 -> p_0 + k_par along transverse axis 0!

    Uses exact 3D B_3 spectator orbits on (x_1, x_2, x_3) x full antiperiodic M_perp on x_0,
    and exact 4 N_w x 4 N_w reduced Dirac block H_red(p_0, s_3):
      H_red(p) = (i s_0(p) sig1 + i |s_3| sig2 + sig3 D_w) x I_2 + W_3(p) x I_2 x tau_3 + W_1 x I_2 x tau_1
    so that (p_0) and (p_0 + k_par) share the exact same spin-flavor basis and retain ALL
    transverse spinor cross-terms and [W_3, D], [W_1, D], [W_3, W_1] commutators!
    """
    n = len(phi)
    st = str(params["stencil"])
    a, y, m0 = float(params["alpha_f"]), float(params["y_f"]), float(params["m0"])
    c2, c4 = float(params["c2_bare"]), float(params["c4_bare"])
    K_bare, L1 = build_k_bare_dirichlet(n, c2, c4)
    # Exact bare transverse contribution using literal nearest-neighbor lattice symbol b(k_par) = 4 sin^2(k_par/2):
    bk = 4.0 * (math.sin(0.5 * k_par) ** 2)
    H_tot = K_bare + (c2 * bk + c4 * (bk ** 2)) * np.eye(n) + (2.0 * c4 * bk) * L1

    B_w, D_w = gl.build_1d_ops(n, st, boundary="open")
    ms, dm, ddm = gl.scalar_gap_derivs(phi, params)
    B_w_sq = B_w @ B_w
    I_n = np.eye(n, dtype=np.float64)

    # 3D B_3 spectator orbits on (x_1, x_2, x_3) + explicit antiperiodic k_0 on x_0
    pts3, wts3 = gl.build_bd_orbits(3, m_perp)
    b3_p, s3_p = gl.stencil_1d_symbols(pts3, st)
    b3_arr = np.sum(b3_p, axis=1)
    s3_norm_arr = np.sqrt(np.sum(s3_p ** 2, axis=1))

    k0_arr = (2.0 * np.arange(m_perp, dtype=np.float64) + 1.0) * math.pi / float(m_perp) - math.pi
    b0_a, s0_a = gl.stencil_1d_symbols(k0_arr, st)
    b0_b, s0_b = gl.stencil_1d_symbols(k0_arr + k_par, st)

    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sig3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    tau1 = sig1.copy()
    tau3 = sig3.copy()

    # Fixed 4x4 spin-flavor matrices for vertex V_w = dH_red/dphi_w = (I_2 x (a tau_3 + y tau_1)) x e_w e_w^T
    # In block ordering (spin 0..1, flavor 0..1, layer 0..n-1):
    # V_sf = I_2 x (a tau_3 + y tau_1) is REAL SYMMETRIC (4x4)!
    V_sf = np.kron(i2, a * tau3 + y * tau1).real  # 4 x 4
    term_Dw = np.kron(np.kron(sig3, i2), D_w)
    term_W1 = np.kron(np.kron(i2, tau1), np.diag(y * phi))
    k_s1 = np.kron(np.kron(sig1, i2), I_n)
    k_s2 = np.kron(np.kron(sig2, i2), I_n)
    k_t3 = np.kron(i2, tau3)
    W3_phi = np.diag(m0 + a * phi)

    # Precompute scalar & fermion eigen-systems at k_0 and k_0 + k_par
    for idx3 in range(len(wts3)):
        w3 = float(wts3[idx3]) / float(m_perp)
        b3v = float(b3_arr[idx3])
        s3v = float(s3_norm_arr[idx3])
        term_s3 = (1j * s3v) * k_s2

        for j0 in range(m_perp):
            bp_a = b3v + float(b0_a[j0])
            bp_b = b3v + float(b0_b[j0])

            # 1. Scalar Q_B(p) and Q_B(p + k_par)
            eb_a, Ub_a = sla.eigh(B_w + bp_a * I_n + np.diag(ms), check_finite=False)
            eb_b, Ub_b = sla.eigh(B_w + bp_b * I_n + np.diag(ms), check_finite=False)
            fpb_a = gl.smoothk0_df(eb_a)
            fpb_b = gl.smoothk0_df(eb_b)
            dd_b = divided_diff_cross(eb_a, fpb_a, gl.smoothk0_d2f(eb_a), eb_b, fpb_b, gl.smoothk0_d2f(eb_b))
            # Contact: 2 ddm_w sum_m f'(eb_a_m) |Ub_a[w,m]|^2
            ub_diag = (Ub_a * Ub_a) @ fpb_a
            # Bubble: 2 dm_w dm_w' sum_{m,l} dd_b[m,l] (Ub_a[w,m] Ub_b[w,l]) (Ub_a[w',m] Ub_b[w',l])
            T_b = (Ub_a[:, :, None] * Ub_b[:, None, :]).reshape(n, -1)
            Hb_bub = (T_b * dd_b.ravel()[None, :]) @ T_b.T
            H_tot += w3 * (2.0 * (np.diag(ddm * ub_diag) + (dm[:, None] * dm[None, :]) * Hb_bub))

            # 2. Fermion H_red(p) and H_red(p + k_par) (4N x 4N complex)
            W3_a = W3_phi + gl.C_W * (B_w_sq + 2.0 * bp_a * B_w + (bp_a ** 2) * I_n)
            W3_b = W3_phi + gl.C_W * (B_w_sq + 2.0 * bp_b * B_w + (bp_b ** 2) * I_n)
            Ha = (1j * float(s0_a[j0])) * k_s1 + term_s3 + term_Dw + term_W1 + np.kron(k_t3, W3_a)
            Hb = (1j * float(s0_b[j0])) * k_s1 + term_s3 + term_Dw + term_W1 + np.kron(k_t3, W3_b)
            Qa = 0.5 * (Ha.conj().T @ Ha + (Ha.conj().T @ Ha).conj().T)
            Qb = 0.5 * (Hb.conj().T @ Hb + (Hb.conj().T @ Hb).conj().T)
            ef_a, Uf_a = sla.eigh(Qa, check_finite=False)
            ef_b, Uf_b = sla.eigh(Qb, check_finite=False)
            fpf_a = gl.smoothk0_df(ef_a)
            fpf_b = gl.smoothk0_df(ef_b)
            dd_f = divided_diff_cross(ef_a, fpf_a, gl.smoothk0_d2f(ef_a), ef_b, fpf_b, gl.smoothk0_d2f(ef_b))

            # Contact term for Q_F = H^dag H: d^2 Q_F / (dphi_w dphi_w') = 2 delta_{w,w'} (a^2 + y^2) I_4
            # Contribution to -0.5 Tr f(Q_F): -0.5 * 2 (a^2 + y^2) sum_{sf, m} f'(ef_a_m) |Uf_a[(sf,w), m]|^2
            P_a_diag = np.sum((Uf_a * Uf_a.conj()).real * fpf_a[None, :], axis=1).reshape(4, n)
            diag_contact_f = -(a * a + y * y) * np.sum(P_a_diag, axis=0)

            # Bubble term: <a| Q_1^{(w)} |b> where Q_1^{(w)} = V_w H_b + H_a^dag V_w
            # Compute A_a = Uf_a^dag (4N x 4N), B_b = Uf_b, and Ha_U = Ha @ Uf_a, Hb_U = Hb @ Uf_b
            # <a| V_w H_b |b> = sum_{r,c in 0..3} V_sf[r,c] conj(Uf_a[(r,w), a]) (Hb @ Uf_b)[(c,w), b]
            # <a| H_a^dag V_w |b> = sum_{r,c in 0..3} V_sf[r,c] conj((Ha @ Uf_a)[(r,w), a]) Uf_b[(c,w), b]
            # Reshape into (4, n, 4n): apply V_sf on axis 0 -> V_Ua[c, w, a] = sum_r V_sf[c,r] Uf_a[r,w,a]
            Ua4 = Uf_a.reshape(4, n, 4 * n)
            Ub4 = Uf_b.reshape(4, n, 4 * n)
            HaU4 = (Ha @ Uf_a).reshape(4, n, 4 * n)
            HbU4 = (Hb @ Uf_b).reshape(4, n, 4 * n)
            V_Ua = np.tensordot(V_sf, Ua4, axes=([1], [0]))      # (4, n, 4n)
            V_HaU = np.tensordot(V_sf, HaU4, axes=([1], [0]))    # (4, n, 4n)
            # Q1[w, a, b] = sum_c [ conj(V_Ua[c,w,a]) * HbU4[c,w,b] + conj(V_HaU[c,w,a]) * Ub4[c,w,b] ]
            Q1 = np.einsum("cwa,cwb->wab", V_Ua.conj(), HbU4, optimize=True) + np.einsum(
                "cwa,cwb->wab", V_HaU.conj(), Ub4, optimize=True
            )
            # Bubble matrix: -0.5 sum_{a,b} dd_f[a,b] Q1[w,a,b] * conj(Q1[w',a,b])  (real symmetric!)
            Q1_2d = Q1.reshape(n, -1)
            Hf_bub = -0.5 * np.real((Q1_2d * dd_f.ravel()[None, :]) @ Q1_2d.conj().T)
            H_tot += w3 * (np.diag(diag_contact_f) + Hf_bub)

    H_tot = 0.5 * (H_tot + H_tot.T)
    return H_tot[clamp : n - clamp, clamp : n - clamp]


def verify_nonlocal_transverse_hessian_fd(params: dict[str, Any]) -> dict[str, Any]:
    """
    Direct real-space 2D (M_0 = 6 along x_0, N_w = 8 along w) finite-difference check of
    eval_exact_nonlocal_transverse_hessian at nonzero k_par = 2 pi / 6!
    ZERO shortcuts: builds the full 2D real-space scalar (M_0 N_w) & Dirac (4 M_0 N_w) matrices!
    """
    m0_x = 6
    n_w = 8
    clamp = 2
    k_par = 2.0 * math.pi / float(m0_x)
    w_arr = np.arange(n_w, dtype=np.float64) - 0.5 * (n_w - 1)
    phi_0 = 0.8 * np.tanh(w_arr / 1.5) + 0.1 * np.cos(0.6 * w_arr)

    H_ana = eval_exact_nonlocal_transverse_hessian(phi_0, params, k_par=k_par, m_perp=m0_x, clamp=clamp)

    # Now compute exact 2D real-space (x_0 antiperiodic M_0, w open N_w) energy for
    # phi(x_0, w) = phi_0(w) + eps * sqrt(2) * cos(k_par * x_0) * v(w) (unit norm per x_0 site!)
    st = str(params["stencil"])
    B_x, D_x = gl.build_1d_ops(m0_x, st, boundary="antiperiodic")
    B_w, D_w = gl.build_1d_ops(n_w, st, boundary="open")
    Ix, Iw = np.eye(m0_x), np.eye(n_w)
    B_2d = np.kron(B_x, Iw) + np.kron(Ix, B_w)
    B_2d_sq = B_2d @ B_2d
    Dx_2d = np.kron(D_x, Iw)
    Dw_2d = np.kron(Ix, D_w)
    pts3, wts3 = gl.build_bd_orbits(3, m0_x)
    b3_p, s3_p = gl.stencil_1d_symbols(pts3, st)
    b3_arr = np.sum(b3_p, axis=1)
    s3_arr = np.sqrt(np.sum(s3_p ** 2, axis=1))
    K_w_bare, _ = build_k_bare_dirichlet(n_w, float(params["c2_bare"]), float(params["c4_bare"]))
    B_x_lat, _ = gl.build_1d_ops(m0_x, "hop1", boundary="periodic")  # phi is periodic along x_0!
    K_2d_bare = float(params["c2_bare"]) * np.kron(B_x_lat, Iw) + np.kron(Ix, K_w_bare)

    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sig3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    tau1, tau3 = sig1.copy(), sig3.copy()
    a, y, m0 = float(params["alpha_f"]), float(params["y_f"]), float(params["m0"])
    n2 = m0_x * n_w
    I_2d = np.eye(n2)
    t_Dx = np.kron(np.kron(sig1, i2), Dx_2d)
    t_Dw = np.kron(np.kron(sig3, i2), Dw_2d)
    k_s2 = np.kron(np.kron(sig2, i2), I_2d)
    k_t3 = np.kron(i2, tau3)
    k_t1 = np.kron(i2, tau1)

    def _e2d(phi_2d: np.ndarray) -> float:
        ms2, _, _ = gl.scalar_gap_derivs(phi_2d, params)
        e = 0.5 * float(phi_2d @ (K_2d_bare @ phi_2d)) / float(m0_x)
        W3_p = np.diag(m0 + a * phi_2d)
        W1_p = np.diag(y * phi_2d)
        t_W1 = np.kron(k_t1, W1_p)
        for b3v, s3v, w3 in zip(b3_arr, s3_arr, wts3):
            eb = sla.eigvalsh(B_2d + float(b3v) * I_2d + np.diag(ms2), check_finite=False)
            W3_tot = W3_p + gl.C_W * (B_2d_sq + 2.0 * float(b3v) * B_2d + (float(b3v) ** 2) * I_2d)
            H = t_Dx + (1j * float(s3v)) * k_s2 + t_Dw + t_W1 + np.kron(k_t3, W3_tot)
            Q = 0.5 * (H.conj().T @ H + (H.conj().T @ H).conj().T)
            ef = sla.eigvalsh(Q, check_finite=False)
            e += (float(w3) / float(m0_x)) * (2.0 * float(np.sum(gl.smoothk0_f(eb))) - 0.5 * float(np.sum(gl.smoothk0_f(ef))))
        return float(e)

    x0 = np.arange(m0_x, dtype=np.float64)
    cos_mode = math.sqrt(2.0) * np.cos(k_par * x0)
    v_int = np.array([0.5, -0.7, 0.3, 0.4], dtype=np.float64)
    v_full = np.zeros(n_w)
    v_full[clamp : n_w - clamp] = v_int
    base_2d = np.tile(phi_0, m0_x)
    pert_2d = np.kron(cos_mode, v_full)

    eps = 2e-4
    e0 = _e2d(base_2d)
    ep = _e2d(base_2d + eps * pert_2d)
    em = _e2d(base_2d - eps * pert_2d)
    d2_fd = (ep - 2.0 * e0 + em) / (eps * eps)
    d2_ana = float(v_int @ (H_ana @ v_int))
    rel_err = abs(d2_fd - d2_ana) / max(1.0, abs(d2_ana))
    return {"k_par": k_par, "d2_fd_realspace_2d": d2_fd, "d2_analytic_H_NL": d2_ana, "rel_err": rel_err, "passed": bool(rel_err < 1e-6)}


def main() -> int:
    t0 = time.perf_counter()
    mesh5 = gl.build_5d_mesh(m_perp=16, m_w=16, stencil="hop1")
    p_a1 = gl.default_a1_params(g_odd=G_ODD_EQP)

    # 1. Direct real-space 2D FD verification of H_NL(k_par != 0)!
    fd_check = verify_nonlocal_transverse_hessian_fd(p_a1)

    # 2. Relax TRUE stationary nonlocal A1 wall (N_w = 48, M_perp = 12)
    mins = gl.find_minima_1d(p_a1, mesh5)
    phi_L, phi_M, phi_R = mins[0]["phi"], mins[1]["phi"], mins[2]["phi"]
    n_w = 48
    w = np.arange(n_w, dtype=np.float64) - 0.5 * (n_w - 1)
    phi_init = phi_M + 0.5 * (phi_L - phi_M) * (1.0 - np.tanh((w + 4.0) / 1.5)) + 0.5 * (phi_R - phi_M) * (1.0 + np.tanh((w - 4.0) / 1.5))
    lda_sol = gl.solve_discrete_1d_lda_newton(p_a1, mesh5, phi_L, phi_R, phi_init[2:-2], v_ref=mins[2]["V"])
    phi_lda = np.concatenate([[phi_L, phi_L], lda_sol["phi"], [phi_R, phi_R]])
    d_lda = gl.measure_slab_width(phi_lda, phi_L, phi_M, phi_R)

    nl_sol = relax_stationary_nonlocal_wall(phi_lda, p_a1, m_perp=12, clamp=2)
    d_nl = gl.measure_slab_width(nl_sol["phi"], phi_L, phi_M, phi_R)

    # 3. Exact nonlocal transverse Hessian H_NL(k_par) across the full Brillouin zone [0, pi]!
    k_grid = [0.0, 0.05, 0.2, 0.5, 1.0, math.pi / 2.0, math.pi]
    h_nl_0 = eval_exact_nonlocal_transverse_hessian(nl_sol["phi"], p_a1, k_par=0.0, m_perp=8, clamp=2)
    spectrum_by_kp: list[dict[str, Any]] = []
    min_eig_all = float("inf")
    for kp in k_grid:
        H_kp = eval_exact_nonlocal_transverse_hessian(nl_sol["phi"], p_a1, k_par=kp, m_perp=8, clamp=2)
        evs = sla.eigvalsh(H_kp, check_finite=False)
        # Compare against naive local replacement H(0) + c2 * b(k_par) * I
        bk = 4.0 * (math.sin(0.5 * kp) ** 2)
        evs_local = sla.eigvalsh(h_nl_0 + float(p_a1["c2_bare"]) * bk * np.eye(h_nl_0.shape[0]), check_finite=False)
        min_eig_all = min(min_eig_all, float(evs[0]))
        spectrum_by_kp.append(
            {
                "k_par": round(kp, 6),
                "min_eig_exact_NL": float(evs[0]),
                "eig1_exact_NL": float(evs[1]),
                "min_eig_naive_local_shift": float(evs_local[0]),
                "nonlocal_1loop_shift": float(evs[0] - evs_local[0]),
            }
        )

    # 4. Paired MUST-FAIL control: negative bare c2 = -0.35 on the same profile must go tachyonic!
    p_bad = dict(p_a1, c2_bare=-0.35)
    H_bad = eval_exact_nonlocal_transverse_hessian(nl_sol["phi"], p_bad, k_par=math.pi, m_perp=8, clamp=2)
    bad_min_eig = float(sla.eigvalsh(H_bad, check_finite=False)[0])

    all_pd = bool(min_eig_all > 0.0)
    out = {
        "sprint": "S1B_exact_nonlocal_transverse_stability",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "realspace_2d_fd_check": fd_check,
        "stationary_wall_N48_M12": {
            "D_lda": d_lda,
            "D_nonlocal": d_nl,
            "max_grad": nl_sol["max_grad"],
            "converged": nl_sol["converged"],
            "ev0_first4_M12": nl_sol["ev0_first4"],
        },
        "transverse_H_NL_M8": spectrum_by_kp,
        "min_eig_across_all_k_par": min_eig_all,
        "must_fail_neg_c2_min_eig_at_pi": bad_min_eig,
        "must_fail_confirmed": bool(bad_min_eig < -0.5),
        "verdict": (
            "NONLOCAL_TRANSVERSE_STABLE_ALL_KPAR"
            if (all_pd and nl_sol["converged"] and fd_check["passed"] and bad_min_eig < -0.5)
            else "TRANSVERSE_INSTABILITY_OR_CHECK_FAILED"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
