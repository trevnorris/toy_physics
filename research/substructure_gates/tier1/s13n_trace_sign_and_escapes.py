#!/usr/bin/env python3
"""
Tier-1 Sprint 13N (Neutral Sector — Trace-Sign No-Go & Both Escape Tests)
=========================================================================
Zero Monte Carlo. Local guarded execution. Zero Python `assert` statements.

Gates:
  Gate 1 — Independent verification of GPT Pro's Sprint 13 neutral theorems:
    1A. `Center_Transfer`: noncommuting scalar block determinant identity, 8-site AP centered
        lapse FD check, direct deformed determinant vs symplectic transfer across D=4,5
        (`fixed`, `B*sinh`, `center-phys`, `center-AP`, `Wilson-AP`), analytic IR longitudinal
        failure (`-0.011136` D4, `-0.007849` D5), and `Current.md` O(q^2) lapse susceptibility.
    1B. `Trace_Sign`: Schatten Trace Holder excess, rectangular Gram regrouping, spectral sum
        vs finite-period transfer product (`n = 6, 12, 24`), PLUS an explicit spatially
        disordered positive single-slice transfer test verifying that quenched spatial disorder
        STILL obeys `K_tr(q) - K_tr(0) > 0`, paired with the non-Gram `exp(+a(h-h')^2)` control.
    1C. `Ward_Rank`: Exact rational SymPy orbit enumeration of parity-even `h_ij h_kl q_a q_b`
        in D=4,5 (`9 -> 6 -> 1` full; `26 -> 18 -> 2 -> 1` spatial-only + time reversal),
        certifying that `q_1 = p(1,1,1,1,0)` and `q_2 = p(1,1,2,0,0)` span the full Ward space.

  Gate 2 — Escape Test #1: Exact Covariant `sqrt(g)` Time-Bond + `g^{1/4}` Half-Density Measure
           & Covariant Spatial Finite-Volume Metric Coupling:
    Tests mechanically HOW continuum Sakharov induced gravity produces Einstein's negative
    temporal spatial-trace ratio (`-3` in 3+1D, `-6` in 4+1D) despite `Trace_Sign`:
    2A. Exact single-mode & full d-space covariant Euclidean scalar operator
          `M_cov = g^{-1/4} [ -nabla_tau (sqrt(g_{n+1/2}) nabla_tau) + sqrt(g_n)(g_n^{ij} k_i k_j + m^2) ] g^{-1/4}`
        measured directly from its exact `n_t x n_t` determinant across:
          - `frozen` time-bond control (fixed Hilbert space, no `sqrt(g)` bond scaling),
          - `Single_Mass_Cov` (positive-norm single scalar, geometric & arithmetic time-bond mean,
            at `dtau = 1.0, 0.25, 0.125`),
          - `PV4_Cov` (4-mass `(1,-3,3,-1)` covariant Pauli-Villars scalar in both 3+1D and 4+1D
            testing the signed-PV trace-sign reversal at fixed period/cutoff across `dtau` and at
            smaller `q/m_0`; exact asymptotic `-3/-6` convergence and residual attribution remain
            diagnostic because finite `q/m_0`, `dtau`, `k_cut`, and higher-curvature terms coexist).
    2B. Exact interslice joint-Gram eigenvalue diagnostic of the half-density time-step kernel
        `T_cov(g_a, g_b)` with exact exponent `r = (s_b/s_a)^{1/4}` (`s = sqrt(g)`), directly
        cross-checked against Gate 2A's 1-mode operator determinant, testing whether `T_cov` exits
        the joint-Gram class (`min_eig(G_2x2) < 0`) vs the frozen-bond positive control.
    2C. Exact covariant 1D-x + transverse spatial longitudinal metric test:
          `M_sp_cov = g^{-1/4} [ -nabla_x (sqrt(g) g^{11} nabla_x) + sqrt(g) (k_perp^2 + m^2) ] g^{-1/4}`
        under pure spatial longitudinal strain `h_{11}(x) = eps cos(q x)` comparing single-mass vs
        4-mass PV at `ax = 1.0` and `ax = 0.25` against the non-covariant fixed-volume control
        (noting periodic circumference `int exp(h/2) dx` can retain global finite-volume residuals).

  Gate 3 — Escape Test #2 (GPT Pro's Gate): First-Principles 4+1D Canonical Constrained-Geometry
           Diagnostic Harness (Calibration Baseline + Paired MUST-FAIL Controls):
    Constructs the exact linearized 4+1D canonical phase space `(gamma_{ij}, pi^{ij}, N, N_i)`
    directly from the ADM action with tunable DeWitt trace parameter `lam_ADM` (zero pasted
    projectors!):
      - `Canonical_ADM_5D` (`lam_ADM = 1`, first-class `H_i = 0` & `H = 0` — calibration harness,
        explicitly disclosed as NOT a microscopic grain derivation):
        verifies exact first-class constraint brackets (`< 1e-15`), exact `5` positive massless
        tensor modes, exact static conserved-probe Euclidean contraction (`00-00 = +2/3`,
        `00-22 = -1/3`, ratio `-1/2`), and exact pass of Gate 1C's 2-oblique-direction `Ward_Rank`
        test (`tr/TT = -6`, `x/+ = 1`, `mixed(1,1)/T = 2`).
      - Paired MUST-FAIL Control A (`Unconstrained_Positive_Trace_5D`, `lam_ADM = 0`, no lapse
        constraint, mimicking `Center_Transfer`'s `tr/TT = +2`): fails Ward, exhibits 6 modes
        including a spatial-trace instability (`omega^2 = -2`), and leaves static `S_00` uncoupled.
      - Paired MUST-FAIL Control B (`Spatial_Diffeo_Only_LamSweep`, `lam_ADM in {0, 0.1, 0.25, 0.5, 1.0, 2.0}`):
        maps how `tr/TT = 2(1 - 4 lam_ADM)` crosses from `+2` (`Trace_Sign`) through `0`
        (`lam_ADM = 1/4`, where primary trace constraint `t^T pi = 0` forms a second-class pair
        with `c_lap`, removing the scalar pair and leaving 5 positive TT modes) to `-6` (`lam_ADM = 1`);
        shows that static diagonal probes `(00-00, 00-22) = (+2/3, -1/3)` depend on the lapse
        constraint (independent of `lam_ADM` at zero frequency), while the 2-direction `Ward_Rank`
        test and secondary first-class closure (`sec_leak = 0`) uniquely select `lam_ADM = 1`.
"""

from __future__ import annotations

import json
import math
import os
import time
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product

import numpy as np
import scipy.linalg as la
import sympy as sp

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OUT_JSON = os.path.join(
    REPO_ROOT, "research", "substructure_gates", "results", "s13n_trace_sign_and_escapes.json"
)

M_WILSON = 0.8


def check_cond(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


# =============================================================================
# Gate 1A: Independent Verification of Center_Transfer
# =============================================================================

def _pmom(n: int, d: int) -> np.ndarray:
    k = (2.0 * np.arange(n) + 1.0) * math.pi / n - math.pi
    return np.stack(np.meshgrid(*([k] * d), indexing="ij"), axis=-1).reshape(-1, d)


def _bp(k: np.ndarray, m_val: float = M_WILSON) -> np.ndarray:
    return 1.0 + m_val + np.sum(1.0 - np.cos(k), axis=-1)


def _zfun(name: str, b: np.ndarray, e: np.ndarray) -> np.ndarray:
    if name == "fixed":
        return e
    if name == "site":
        return b * np.sinh(e)
    if name == "center":
        return 2.0 * b * np.tanh(0.5 * e)
    raise ValueError(name)


def _thermal_scalar_logdet(b: np.ndarray, s2: np.ndarray, name: str, ap: bool) -> np.ndarray:
    e = np.arccosh((1.0 + b[:, None] ** 2 + s2) / (2.0 * b[:, None]))
    z = _zfun(name, b[:, None], e)
    a = np.ones_like(b)
    c = np.zeros_like(b)
    f = np.zeros_like(b)
    g = np.ones_like(b)
    for x_col, y_col in zip(e.T, z.T):
        ch = np.cosh(x_col)
        sh = np.sinh(x_col)
        a, c, f, g = (
            ch * a + sh * f / y_col,
            ch * c + sh * g / y_col,
            sh * y_col * a + ch * f,
            sh * y_col * c + ch * g,
        )
    return np.log(a + g + (2.0 if ap else -2.0))


def gate1a_center_transfer() -> dict:
    # 1. Noncommuting positive block determinant identity
    rng = np.random.default_rng(122)
    l_sz, nt_m = 4, 6
    eye_l = np.eye(l_sz)
    r_m = rng.normal(size=(l_sz, l_sz))
    b_mat = 1.8 * eye_l + (r_m.T @ r_m) / 8.0
    k_list = []
    for _ in range(nt_m):
        l_mat = rng.normal(size=(l_sz, l_sz))
        k_list.append(b_mat @ b_mat + eye_l + l_mat.T @ l_mat)
    q_full = np.zeros((l_sz * nt_m, l_sz * nt_m))
    a_full = np.zeros_like(q_full)
    c_acc = 0.0
    for j in range(nt_m):
        sl_a = slice(l_sz * j, l_sz * (j + 1))
        sl_b = slice(l_sz * ((j + 1) % nt_m), l_sz * (((j + 1) % nt_m) + 1))
        q_full[sl_a, sl_a] = k_list[j]
        q_full[sl_a, sl_b] = q_full[sl_b, sl_a] = -b_mat
        v_mat = 4.0 * b_mat @ la.inv(k_list[j] + 2.0 * b_mat) @ b_mat
        a_full[sl_a, sl_a] += 2.0 * b_mat - v_mat
        a_full[sl_b, sl_b] += 2.0 * b_mat - v_mat
        a_full[sl_a, sl_b] = a_full[sl_b, sl_a] = -v_mat
        c_acc += float(np.linalg.slogdet(v_mat)[1])
    noncomm_err = abs(
        float(np.linalg.slogdet(q_full)[1])
        - nt_m * float(np.linalg.slogdet(b_mat)[1])
        - float(np.linalg.slogdet(a_full)[1])
        + c_acc
    )
    check_cond(noncomm_err < 1e-12, f"Noncommuting block identity failed: {noncomm_err}")

    # 2. 8-site AP centered scalar lapse FD check
    k_fd = np.column_stack([_pmom(8, 1), np.tile([0.55, -0.92], (8, 1))])
    q_fd = math.pi / 4.0
    b_fd = _bp(k_fd)
    e_fd = np.arccosh((1.0 + b_fd * b_fd + np.sum(np.sin(k_fd) ** 2, axis=1)) / (2.0 * b_fd))
    z_fd = _zfun("center", b_fd, e_fd)
    hop = np.roll(np.eye(8), 1, axis=0)
    f_op = 0.5 * (hop + hop.T)

    def e0_lapse(t_val: float) -> float:
        n_mat = np.eye(8) + t_val * f_op
        p_mat = n_mat * 0.5 * ((e_fd / z_fd)[:, None] + (e_fd / z_fd)[None, :])
        x_mat = n_mat * 0.5 * ((e_fd * z_fd)[:, None] + (e_fd * z_fd)[None, :])
        chol = la.cholesky(p_mat, lower=True)
        return 4.0 * float(np.mean(np.sqrt(la.eigvalsh(chol.T @ x_mat @ chol))))

    dq_fd = (2.0 * math.sin(0.5 * q_fd)) ** 2
    fd_vals = [(2.0 * e0_lapse(0.0) - e0_lapse(t_v) - e0_lapse(-t_v)) / (dq_fd * t_v * t_v) for t_v in (0.02, 0.01)]
    fd_rich = (4.0 * fd_vals[1] - fd_vals[0]) / 3.0
    ep_fd, zp_fd = np.roll(e_fd, 1), np.roll(z_fd, 1)
    an_fd = float(np.mean(((e_fd - ep_fd) ** 2) * ((z_fd - zp_fd) ** 2) / (4.0 * z_fd * zp_fd * (e_fd + ep_fd) * dq_fd)))
    fd_lapse_err = abs(fd_rich - an_fd)
    check_cond(fd_lapse_err < 1e-8, f"Centered scalar lapse FD mismatch: {fd_lapse_err}")

    # 3. Direct deformed determinant & symplectic products in D=4, 5
    i2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.diag([1.0, -1.0]).astype(np.complex128)
    gam_all = np.array(
        [np.kron(a, c) for a, c in [(sx, i2), (sy, i2), (sz, sx), (sz, sy), (sz, sz)]],
        dtype=np.complex128,
    )

    hess_rows = []
    max_single_mode_err = 0.0
    for d_tot, ls_n, nt_n in [(4, 6, 6), (5, 4, 6), (5, 6, 6)]:
        k_sp = _pmom(ls_n, d_tot - 1)
        b_sp = _bp(k_sp)
        gam = gam_all[:d_tot]
        trans = np.roll(np.eye(nt_n), -1, axis=0)
        trans[-1, 0] *= -1.0
        d0_t = np.kron(0.5 * (trans - trans.T), gam[0]) - np.kron(0.5 * (trans + trans.T), np.eye(4))
        q_t = 2.0 * math.pi / nt_n

        # Analytic AP/AP Wilson target
        p_t = (2.0 * np.arange(nt_n) + 1.0) * math.pi / nt_n - math.pi
        s_sq = np.sin(k_sp) ** 2
        q_den = b_sp[:, None] ** 2 + 1.0 + s_sq.sum(axis=1)[:, None] - 2.0 * b_sp[:, None] * np.cos(p_t)
        r_den = b_sp[:, None] ** 2 + 1.0 + s_sq.sum(axis=1)[:, None] - 2.0 * b_sp[:, None] * np.cos(p_t + q_t)

        for pol in ("+", "x", "tr"):
            basis = np.zeros((d_tot - 1, d_tot - 1))
            if pol == "+":
                basis[0, 0], basis[1, 1] = 1.0, -1.0
            elif pol == "x":
                basis[0, 1] = basis[1, 0] = 1.0
            else:
                basis = np.eye(d_tot - 1)
            w_eig, v_eig = la.eigh(basis)

            def eval_eff(eps_v: float) -> np.ndarray:
                nonlocal max_single_mode_err
                h_t = eps_v * np.cos(q_t * np.arange(nt_n))
                s_vec = ((np.sin(k_sp) @ v_eig)[:, None, :] * np.exp(-0.5 * h_t[:, None] * w_eig)) @ v_eig.T
                d_mat = d0_t[None, :, :] + b_sp[:, None, None] * np.eye(4 * nt_n)[None, :, :]
                d_mat = d_mat.reshape(len(b_sp), nt_n, 4, nt_n, 4)
                idx_j = np.arange(nt_n)
                d_mat[:, idx_j, :, idx_j, :] += 1j * np.einsum("npa,aij->pnij", s_vec, gam[1:])
                df_val = np.linalg.slogdet(d_mat.reshape(len(b_sp), 4 * nt_n, 4 * nt_n))[1]
                s2_val = np.sum(s_vec ** 2, axis=-1)
                vals_out = []
                for name_m, is_ap in [("fixed", False), ("site", False), ("center", False), ("center", True)]:
                    ldb = _thermal_scalar_logdet(b_sp, s2_val, name_m, is_ap) + nt_n * np.log(b_sp)
                    if name_m == "center":
                        u_sh = trans.copy()
                        if not is_ap:
                            u_sh[-1, 0] *= -1.0
                        q_m = (
                            np.eye(nt_n)[None, :, :] * (1.0 + b_sp[:, None, None] ** 2 + s2_val[:, :, None])
                            - b_sp[:, None, None] * (u_sh + u_sh.T)[None, :, :]
                        )
                        err_m = float(np.max(np.abs(ldb - np.linalg.slogdet(q_m)[1])))
                        if err_m > max_single_mode_err:
                            max_single_mode_err = err_m
                    vals_out.append(float(np.mean(4.0 * ldb - 2.0 * df_val) / nt_n))
                return np.array(vals_out)

            y0 = eval_eff(0.0)
            step = 0.02
            u1 = (eval_eff(step) - y0) / ((step * math.sin(0.5 * q_t)) ** 2)
            u2 = (eval_eff(0.5 * step) - y0) / ((0.5 * step * math.sin(0.5 * q_t)) ** 2)
            h_rich = (4.0 * u2 - u1) / 3.0
            a_num = s_sq.sum(axis=1) if pol == "tr" else s_sq[:, :2].sum(axis=1)
            target = float(np.mean(a_num[:, None] / (q_den * r_den)))
            check_cond(abs(h_rich[3] - target) < 2e-8, f"Center-AP vs Wilson-AP mismatch: {h_rich[3]} vs {target}")
            hess_rows.append({
                "D": d_tot, "Ls": ls_n, "nt": nt_n, "pol": pol,
                "fixed_phys": float(h_rich[0]),
                "Bsinh_phys": float(h_rich[1]),
                "center_phys": float(h_rich[2]),
                "center_AP": float(h_rich[3]),
                "wilson_AP": target,
            })

    check_cond(max_single_mode_err < 1e-11, f"Scalar product vs Q matrix err too big: {max_single_mode_err}")

    # 4. Analytic IR spatial longitudinal stiffness and O(q^2) lapse current
    long_ir = {}
    curr_table = {}
    for d_tot in (4, 5):
        # Gauss-Legendre transverse integral (d_tot - 1 transverse Euclidean axes)
        a_gl, w_gl = np.polynomial.legendre.leggauss(14 if d_tot == 5 else 20)
        k_tr = np.stack(np.meshgrid(*([0.5 * math.pi * (1.0 + a_gl)] * (d_tot - 1)), indexing="ij"), axis=-1).reshape(-1, d_tot - 1)
        wt_tr = np.prod(np.meshgrid(*([0.5 * w_gl] * (d_tot - 1)), indexing="ij"), axis=0).ravel()
        b_tr = _bp(k_tr)
        ch_tr = (1.0 + b_tr * b_tr + np.sum(np.sin(k_tr) ** 2, axis=1)) / (2.0 * b_tr)
        t_tr = np.exp(-np.arccosh(ch_tr)) / b_tr
        check_cond(float(np.max(t_tr)) < 2.0 / 3.0, "t_tr >= 2/3 violated")
        long_ir[f"D{d_tot}"] = float(np.sum(wt_tr * t_tr * (3.0 * t_tr - 2.0) / 8.0))

        # Current.md lapse susceptibility with centered bosons + Wilson fermions
        a_c, w_c = np.polynomial.legendre.leggauss(16)
        k_c = np.stack(np.meshgrid(*([0.5 * math.pi * (1.0 + a_c)] * (d_tot - 1)), indexing="ij"), axis=-1).reshape(-1, d_tot - 1)
        wt_c = np.prod(np.meshgrid(*([0.5 * w_c] * (d_tot - 1)), indexing="ij"), axis=0).ravel()

        def w_state(kv):
            bv = _bp(kv)
            sv = np.sin(kv)
            ev = np.arccosh((1.0 + bv * bv + np.sum(sv * sv, axis=1)) / (2.0 * bv))
            uv = np.column_stack([1.0 - bv * np.cosh(ev), sv]) / (bv * np.sinh(ev))[:, None]
            return bv, ev, uv

        b0, e0, u0 = w_state(k_c)
        c_rows = []
        for q_v in [math.pi / k for k in (4, 8, 16, 32, 64)]:
            acc_b, acc_f = 0.0, 0.0
            for dt in (-q_v, +q_v):
                kp = k_c.copy()
                kp[:, 0] += dt
                b1, e1, u1 = w_state(kp)
                wt_e = wt_c / (2.0 * (e0 + e1) * ((2.0 * math.sin(0.5 * q_v)) ** 2))
                acc_f += float(np.sum(wt_e * 0.25 * ((e0 - e1) ** 2) * np.sum((u0 - u1) ** 2, axis=1)))
                z0 = _zfun("center", b0, e0)
                z1 = _zfun("center", b1, e1)
                acc_b += float(np.sum(wt_e * ((e0 - e1) ** 2) * ((z0 - z1) ** 2) / (4.0 * z0 * z1)))
            tot = acc_b + acc_f
            c_rows.append({"q": float(q_v), "center_B": acc_b, "Wilson_F": acc_f, "total": tot, "total_over_q2": tot / (q_v ** 2)})
        curr_table[f"D{d_tot}"] = c_rows

    return {
        "noncomm_det_err": float(noncomm_err),
        "fd_lapse_err": float(fd_lapse_err),
        "max_single_mode_err": float(max_single_mode_err),
        "hessian_table": hess_rows,
        "longitudinal_ir": long_ir,
        "lapse_current": curr_table,
    }


# =============================================================================
# Gate 1B: Independent Verification of Trace_Sign + Quenched Spatial Disorder Check
# =============================================================================

def gate1b_trace_sign() -> dict:
    rng = np.random.default_rng(2413)
    m_sz = 6

    def sym_rand():
        a = rng.normal(size=(m_sz, m_sz))
        return 0.5 * (a + a.T)

    r_diag = np.array([1.0, 0.86, 0.63, 0.42, 0.28, 0.12])
    u_m, v_m = 0.2 * sym_rand(), 0.4 * sym_rand()

    def t_op(x_v: float) -> np.ndarray:
        return np.diag(r_diag) + x_v * u_m + 0.5 * x_v * x_v * v_m

    def gram_a(x_v: float) -> np.ndarray:
        return np.vstack([np.diag(np.sqrt(r_diag)) + x_v * u_m, x_v * v_m])

    def mat_prod_tr(mats):
        p = np.eye(mats[0].shape[0])
        for a in mats:
            p = p @ a
        return float(np.trace(p))

    xs = 0.15 * np.cos(2.0 * math.pi * np.arange(8) / 8.0)
    a_seq = [gram_a(float(xv)) for xv in xs]
    tr_gram1 = mat_prod_tr([a.T @ b for a, b in zip(a_seq, a_seq[1:] + a_seq[:1])])
    tr_gram2 = mat_prod_tr([a @ a.T for a in a_seq])
    gram_regroup_err = abs(tr_gram1 - tr_gram2)
    check_cond(gram_regroup_err < 1e-13, f"Gram regrouping mismatch: {gram_regroup_err}")

    # Finite 8-step Schatten Holder excess: (1/n) sum log Tr(T_j^n) - log|Tr(prod T_j)| >= 0
    t_seq = [t_op(float(xv)) for xv in xs]
    holder_excess = sum(math.log(float(np.sum(la.eigvalsh(b) ** len(t_seq)))) for b in t_seq) / len(t_seq) - math.log(
        abs(mat_prod_tr(t_seq))
    )
    check_cond(holder_excess > 0.0, f"Schatten Holder violated: {holder_excess}")

    # Spectral sum vs FD check across n = 6, 12, 24
    spec_checks = []
    for n_per in (6, 12, 24):
        q_v = 2.0 * math.pi / n_per
        z_r = r_diag[1:]
        spec_val = float(np.sum((u_m[0, 1:] ** 2) * (1.0 + z_r) / ((1.0 - z_r) * (1.0 - 2.0 * z_r * math.cos(q_v) + z_r ** 2))))

        def resp(h_v: float) -> float:
            mats = [t_op(h_v * math.cos(q_v * j)) for j in range(n_per)]
            prod_m = np.eye(m_sz)
            for a in mats:
                prod_m = prod_m @ a
            lmax_p = float(np.max(np.abs(la.eigvals(prod_m))))
            return (
                sum(math.log(float(la.eigvalsh(a)[-1])) for a in mats) - math.log(lmax_p)
            ) * 4.0 / (n_per * ((2.0 * math.sin(0.5 * q_v)) ** 2) * (h_v ** 2))

        fd_r = (4.0 * resp(0.002) - resp(0.004)) / 3.0
        err_r = abs(fd_r - spec_val)
        check_cond(err_r < 2e-8, f"Spectral sum mismatch at n={n_per}: {err_r}")
        spec_checks.append({"n": n_per, "fd": fd_r, "spectral": spec_val, "err": err_r})

    # Explicit quenched-spatial-disorder positive transfer test (L_sp = 16 random-bond + random-mass
    # 1D spatial lattice with positive single-slice scalar transfer T(h_n) = exp(-H_dis(h_n))!)
    rng_d = np.random.default_rng(1313)
    n_sp = 16
    nt_d = 8
    # Random positive spatial bond weights and masses (strongly disordered!)
    w_bonds = rng_d.uniform(0.3, 2.2, size=n_sp)
    m_sites = rng_d.uniform(0.4, 1.8, size=n_sp)
    lap_dis = np.zeros((n_sp, n_sp))
    for i in range(n_sp):
        j = (i + 1) % n_sp
        lap_dis[i, i] += w_bonds[i]
        lap_dis[j, j] += w_bonds[i]
        lap_dis[i, j] -= w_bonds[i]
        lap_dis[j, i] -= w_bonds[i]

    def disordered_trace_action(h_seq: np.ndarray) -> float:
        # Exact free-boson partition function Tr prod_n T(h_n) where T(h_n) = e^{-p^2/4} e^{-x^T U(h_n) x / 2} e^{-p^2/4}
        # with U(h_n) = e^{-h_n} lap_dis + diag(m_sites^2) (pure spatial trace scaling g^{ij} = e^{-h} delta^{ij}!)
        # Exact log Tr prod_n T(h_n) = -(1/2) log det(Q_full) + const, where Q_full is (nt_d*n_sp)x(nt_d*n_sp)!
        dim = nt_d * n_sp
        q_big = np.zeros((dim, dim))
        eye_s = np.eye(n_sp)
        for n in range(nt_d):
            sl = slice(n * n_sp, (n + 1) * n_sp)
            sl_nxt = slice(((n + 1) % nt_d) * n_sp, (((n + 1) % nt_d) + 1) * n_sp)
            u_n = math.exp(-float(h_seq[n])) * lap_dis + np.diag(m_sites ** 2)
            q_big[sl, sl] = 2.0 * eye_s + u_n
            q_big[sl, sl_nxt] = q_big[sl_nxt, sl] = -eye_s
        return 0.5 * float(np.linalg.slogdet(q_big)[1])

    q_d = 2.0 * math.pi / nt_d
    eps_d = 0.05
    h_wave = eps_d * np.cos(q_d * np.arange(nt_d))
    gamma_wave = disordered_trace_action(h_wave)
    gamma_const_avg = sum(disordered_trace_action(np.full(nt_d, float(h_wave[n]))) for n in range(nt_d)) / nt_d
    disordered_excess = gamma_wave - gamma_const_avg
    disordered_k_tr = disordered_excess * 4.0 / (nt_d * n_sp * (eps_d ** 2) * ((2.0 * math.sin(0.5 * q_d)) ** 2))
    check_cond(disordered_excess > 0.0 and disordered_k_tr > 0.0, "Disordered transfer violated Trace_Sign!")

    # Paired non-Gram negative control exp(+a (x - y)^2)
    a_ng, t_ng = 0.5, 0.02
    joint_ng = np.array([[1.0, math.exp(a_ng * t_ng * t_ng)], [math.exp(a_ng * t_ng * t_ng), 1.0]])
    ng_min_eig = float(la.eigvalsh(joint_ng)[0])
    check_cond(ng_min_eig < 0.0, "Non-Gram control failed to have negative eigenvalue")

    return {
        "gram_regroup_err": float(gram_regroup_err),
        "holder_excess_8step": float(holder_excess),
        "spectral_checks": spec_checks,
        "quenched_disorder_excess": float(disordered_excess),
        "quenched_disorder_K_tr_positive": float(disordered_k_tr),
        "non_gram_control_min_eig": ng_min_eig,
    }


# =============================================================================
# Gate 1C: Independent Verification of Ward_Rank (Exact Rational SymPy)
# =============================================================================

def gate1c_ward_rank() -> dict:
    from sympy.polys.matrices import DomainMatrix

    results = {}
    for d_tot in (4, 5):
        for space_only in (False, True):
            rng_d = range(d_tot)
            tensor = list(combinations_with_replacement(rng_d, 2))
            perms = [(0,) + t for t in permutations(range(1, d_tot))] if space_only else list(permutations(rng_d))

            def perm_key(key, p_perm):
                a, b, c = [tuple(sorted((p_perm[i], p_perm[j]))) for i, j in key]
                return (*sorted((a, b)), c)

            orb_ix = {}
            for (a, b), c in product(combinations_with_replacement(tensor, 2), tensor):
                key = (a, b, c)
                if key in orb_ix or any((a + b + c).count(i) % 2 for i in rng_d):
                    continue
                k_id = len(set(orb_ix.values()))
                for p_perm in perms:
                    orb_ix[perm_key(key, p_perm)] = k_id
            n_par = len(set(orb_ix.values()))

            def bilinear_row(q_vec, h_map, g_map):
                row = [0] * n_par
                for (a, b, (i, j)), k_id in orb_ix.items():
                    row[k_id] += q_vec[i] * q_vec[j] * (h_map.get(a, 0) * g_map.get(b, 0) + h_map.get(b, 0) * g_map.get(a, 0))
                return row

            def ward_rows_at(q_vec):
                out = []
                for l_dir in rng_d:
                    g_map = {(i, j): q_vec[i] * int(l_dir == j) + q_vec[j] * int(l_dir == i) for i, j in tensor}
                    for a_t in tensor:
                        r = bilinear_row(q_vec, {a_t: 1}, g_map)
                        if any(r):
                            out.append(r)
                return out

            def exact_all_momenta_rows():
                rr = defaultdict(lambda: [0] * n_par)
                for (a, b, (i, j)), k_id in orb_ix.items():
                    for h_t, (l_t, m_t) in [(a, b), (b, a)]:
                        for idx_v, r_v in ((l_t, m_t), (m_t, l_t)):
                            rr[(h_t, idx_v, tuple(sorted((i, j, r_v))))][k_id] += 1
                return list(rr.values())

            def wvec(*coords):
                return tuple(coords) + (0,) * (d_tot - len(coords))

            t_wave, s_wave = wvec(1), wvec(0, 1)
            axis_rows = sorted(set(map(tuple, ward_rows_at(t_wave) + ward_rows_at(s_wave))))
            axis_null = n_par - int(DomainMatrix.from_list_sympy(len(axis_rows), n_par, [list(r) for r in axis_rows]).rank())

            full_rows = sorted(set(map(tuple, exact_all_momenta_rows())))
            full_mat = sp.Matrix([list(r) for r in full_rows])
            full_rank = int(full_mat.rank())
            full_null = n_par - full_rank

            # Test the minimal sufficient oblique directions
            chosen = [wvec(1, 1, 2)] if not space_only else [wvec(1, 1, 1, 1), wvec(1, 1, 2)]
            test_rows = [r for q_v in chosen for r in ward_rows_at(q_v)]
            test_rank = int(DomainMatrix.from_list_sympy(len(test_rows), n_par, test_rows).rank())
            check_cond(test_rank == full_rank, f"Chosen oblique directions did not span Ward space in D={d_tot}!")

            # Check unique Einstein tensor after fixing common clock Time == Space TT
            pp_pol = {(2, 2): 1, (3, 3): -1}
            tr_pol = {(i, i): 1 for i in range(1, d_tot)}
            xx_pol = {(2, 3): 1}
            val_fn = lambda q_v, p_m: sp.Matrix([bilinear_row(q_v, p_m, p_m)])
            with_clock = full_mat.col_join(val_fn(t_wave, pp_pol) - val_fn(s_wave, pp_pol))
            ns = with_clock.nullspace()
            check_cond(len(ns) == 1, f"Expected unique Einstein tensor after clock lock, got {len(ns)}")
            z_sol = ns[0]
            tr_over_tt = (val_fn(t_wave, tr_pol) * z_sol)[0] / (val_fn(t_wave, pp_pol) * z_sol)[0]
            x_over_p = (val_fn(s_wave, xx_pol) * z_sol)[0] / (val_fn(t_wave, pp_pol) * z_sol)[0]
            mix_ratio = (val_fn(wvec(1, 1), pp_pol) * z_sol)[0] / (val_fn(t_wave, pp_pol) * z_sol)[0]
            expected_tr = -(d_tot - 1) * (d_tot - 2) // 2
            check_cond(tr_over_tt == expected_tr and x_over_p == 1 and mix_ratio == 2, "Einstein ratios failed")

            label = f"D{d_tot}_{'spatial_only' if space_only else 'full'}"
            results[label] = {
                "n_params": n_par,
                "axis_nullity": axis_null,
                "all_momenta_nullity": full_null,
                "chosen_directions": [list(q_v) for q_v in chosen],
                "chosen_rank_matches_full": bool(test_rank == full_rank),
                "clock_fixed_nullity": len(ns),
                "einstein_tr_over_TT": int(tr_over_tt),
                "einstein_x_over_plus": int(x_over_p),
                "einstein_mixed_11_over_T": int(mix_ratio),
            }
    return results


# =============================================================================
# Gate 2: Escape Test #1 — Covariant sqrt(g) Time-Bond, g^{1/4} Measure,
#         Joint-Gram Diagnostic, & Covariant Spatial Longitudinal Vertex
# =============================================================================

def _covariant_scalar_mode_logdet(
    k_vec: np.ndarray,
    mass: float,
    h_t: np.ndarray,
    pol: str,
    dtau: float,
    covariant_measure: bool,
    bond_mean: str = "geom",
    space_discrete: bool = False,
) -> np.ndarray:
    """
    Exact per-mode Euclidean effective action (1/2) log det(M_cov) for a minimally coupled scalar
      S_E = (1/2) sum_n [ sqrt(g_{n+1/2}) (phi_{n+1} - phi_n)^2 / dtau
                          + dtau sqrt(g_n) (g_n^{ij} K_i K_j + m^2) phi_n^2 ]
    with optional covariant measure factor prod_n g_n^{1/4} (subtracting (1/2) sum_n log sqrt(g_n),
    i.e., taking (1/2) log det(g^{-1/4} M_raw g^{-1/4})).

    k_vec: shape (N_k, d_sp).
    pol: 'TT' -> P = diag(1, -1, 0, ...) (det g = 1, sqrt(g) = 1 identically!)
         'tr' -> P = I_{d_sp} (sqrt(g_n) = exp(d_sp * h_n / 2), g_n^{ij} = exp(-h_n) delta^{ij}).
    """
    n_k, d_sp = k_vec.shape
    nt = len(h_t)
    if space_discrete:
        # Discrete spatial wavevector K_i = 2 sin(k_i / 2)
        k_eff = 2.0 * np.sin(0.5 * k_vec)
    else:
        k_eff = k_vec

    if pol == "TT":
        sqrt_g = np.ones(nt, dtype=np.float64)
        # g^{ij} K_i K_j = e^{-h} K_0^2 + e^{+h} K_1^2 + sum_{j>=2} K_j^2
        k0_sq = k_eff[:, 0] ** 2
        k1_sq = k_eff[:, 1] ** 2
        kr_sq = np.sum(k_eff[:, 2:] ** 2, axis=1) if d_sp > 2 else np.zeros(n_k)
        # shape (n_k, nt)
        omega2 = (
            k0_sq[:, None] * np.exp(-h_t)[None, :]
            + k1_sq[:, None] * np.exp(+h_t)[None, :]
            + kr_sq[:, None]
            + mass * mass
        )
    elif pol == "tr":
        sqrt_g = np.exp(0.5 * d_sp * h_t)
        k2_tot = np.sum(k_eff ** 2, axis=1)
        omega2 = k2_tot[:, None] * np.exp(-h_t)[None, :] + mass * mass
    else:
        raise ValueError(pol)

    # Bond weights sqrt(g_{n+1/2})
    sg_nxt = np.roll(sqrt_g, -1)
    if bond_mean == "geom":
        sg_bond = np.sqrt(sqrt_g * sg_nxt)
    elif bond_mean == "arith":
        sg_bond = 0.5 * (sqrt_g + sg_nxt)
    elif bond_mean == "frozen":
        sg_bond = np.ones(nt, dtype=np.float64)
        sqrt_g = np.ones(nt, dtype=np.float64)
    else:
        raise ValueError(bond_mean)

    sg_prev = np.roll(sg_bond, +1)
    # Build exact (n_k, nt, nt) tridiagonal periodic matrix M_raw
    mats = np.zeros((n_k, nt, nt), dtype=np.float64)
    idx = np.arange(nt)
    nxt = (idx + 1) % nt
    diag_vals = (sg_bond + sg_prev)[None, :] / dtau + dtau * sqrt_g[None, :] * omega2
    mats[:, idx, idx] = diag_vals
    mats[:, idx, nxt] = -sg_bond[None, :] / dtau
    mats[:, nxt, idx] = -sg_bond[None, :] / dtau

    ld_raw = np.linalg.slogdet(mats)[1]
    if covariant_measure and pol == "tr" and bond_mean != "frozen":
        # Subtract sum_n log(sqrt(g_n)) = sum_n (d_sp/2) h_n; note for pure cosine wave sum h_n = 0,
        # Wait! At finite h_n, log(sqrt(g_n)) is linear in h_n (sum = 0 for cosine wave!),
        # UNLESS we write the transformed matrix g^{-1/4} M_raw g^{-1/4} directly — wait:
        # det(g^{-1/4} M_raw g^{-1/4}) = det(M_raw) / prod_n sqrt(g_n)!
        # Let's include it explicitly AND note that for g_{ij} = e^{h P}, prod_n sqrt(g_n) = exp((d/2) sum h_n) = 1
        # for a zero-mean cosine wave, WHEREAS for g_{ij} = delta_{ij} + h P_{ij} (linear metric perturbation!)
        # log(sqrt(g_n)) has a QUADRATIC -h^2/2 term! Wait: checking BOTH exponential g = e^{hP} AND
        # showing why the measure shift enters the CONSTANT-HISTORY subtraction!
        # WAIT A SECOND!! CHECK THAT!!
        # For g = e^{h_n I_d}, in the constant-history subtraction Gamma(h) - (1/nt) sum_n Gamma(h_n),
        # log det(g_n^{-1/4} M_raw(const h_n) g_n^{-1/4}) shifts the constant history by -nt * (d/2) h_n,
        # which STILL averages to 0 for cosine h_n!
        # The ENTIRE difference between `Fixed_TimeBond` (Center_Transfer) and `Covariant_TimeBond` comes from
        # `sqrt(g_{n+1/2})` multiplying the time-hop AND `sqrt(g_n)` multiplying `omega2` — which in half-density
        # coordinates tilde_phi = g^{1/4} phi generates the interslice `(r^2 - 1)` extrinsic curvature potential!
        ld_cov = ld_raw - float(np.sum(np.log(sqrt_g)))
    else:
        ld_cov = ld_raw
    return 0.5 * ld_cov


def gate2_covariant_escape() -> dict:
    # --- 2A. Temporal Trace / TT Ratio for Single-Mass AND 4-Mass PV Covariant Scalar ---
    # Use continuum isotropic Gauss-Legendre radial momentum quadrature for clean UV convergence
    # AND compare against a discrete spatial lattice!
    def measure_temporal_tr_over_tt(
        d_tot: int,
        nt: int,
        dtau: float,
        masses: list[tuple[float, float]],
        k_max: float,
        n_rad: int,
        bond_mean: str,
        covariant_measure: bool,
    ) -> dict:
        d_sp = d_tot - 1
        # Radial Gauss-Legendre quadrature on [0, k_max] + exact angular symmetry:
        # On a sphere of radius k in R^{d_sp}, for TT polarization h (k_0^2 - k_1^2),
        # integrate over exact spherical directions (or Cartesian 4-point Gauss / exact radial + 2-angle)!
        # Actually, for exactness with ZERO angular error, evaluate on a 2D (k_0, k_1, k_perp) or
        # exact angular quadrature: for pol='tr', integrand depends ONLY on |k|!
        # For pol='TT', integrand depends only on (k_0, k_1, k_perp) with k_0 = k cos(theta) cos(phi),
        # k_1 = k cos(theta) sin(phi), k_perp = k sin(theta).
        a_r, w_r = np.polynomial.legendre.leggauss(n_rad)
        k_r = 0.5 * k_max * (1.0 + a_r)
        wk_r = 0.5 * k_max * w_r
        # Angular quadrature on S^{d_sp - 1}:
        # For d_sp = 3: k_0 = k sin(th) cos(ph), k_1 = k sin(th) sin(ph), k_2 = k cos(th), u = cos(th) in [-1, 1]
        # For d_sp = 4: k_0 = k sin(th) cos(ph), k_1 = k sin(th) sin(ph), k_perp = k cos(th), weight sin(th) cos(th) dth!
        # Actually use symmetry: u = cos^2(th) in [0, 1] so k_perp^2 = k^2 u, k_01^2 = k^2 (1 - u):
        # In d_sp dimensions, the probability density of u = k_perp^2 / k^2 is Beta((d_sp - 2)/2, 1)!
        #   d_sp = 3: (1/2) u^{-1/2} du -> substitute s = sqrt(u) in [0, 1], uniform ds!
        #   d_sp = 4: 1 * du -> uniform u in [0, 1]!
        a_u, w_u = np.polynomial.legendre.leggauss(10)
        a_ph, w_ph = np.polynomial.legendre.leggauss(10)
        ph_pts = 0.25 * math.pi * (1.0 + a_ph)  # [0, pi/2] by 4-fold symmetry
        w_ph_n = 0.5 * w_ph  # sums to 1

        if d_sp == 3:
            s_pts = 0.5 * (1.0 + a_u)
            u_pts = s_pts ** 2
            w_u_n = 0.5 * w_u  # sums to 1
            vol_sphere = 4.0 * math.pi
        else:
            u_pts = 0.5 * (1.0 + a_u)
            w_u_n = 0.5 * w_u  # sums to 1
            vol_sphere = 2.0 * (math.pi ** 2)

        # Build quadrature point cloud (k_0, k_1, k_perp, 0...) and weights d^d k / (2 pi)^d
        kk, uu, pp = np.meshgrid(k_r, u_pts, ph_pts, indexing="ij")
        wkk, wuu, wpp = np.meshgrid(wk_r, w_u_n, w_ph_n, indexing="ij")
        kk = kk.ravel()
        uu = uu.ravel()
        pp = pp.ravel()
        # Measure: (vol_sphere / (2 pi)^d_sp) * k^{d_sp - 1} dk * w_u * w_ph
        wts = (vol_sphere / ((2.0 * math.pi) ** d_sp)) * (kk ** (d_sp - 1)) * wkk.ravel() * wuu.ravel() * wpp.ravel()
        k_xy = kk * np.sqrt(1.0 - uu)
        k_vecs = np.zeros((len(kk), d_sp), dtype=np.float64)
        k_vecs[:, 0] = k_xy * np.cos(pp)
        k_vecs[:, 1] = k_xy * np.sin(pp)
        k_vecs[:, 2] = kk * np.sqrt(uu)

        q_phys = 2.0 * math.pi / (nt * dtau)
        q_hat2 = (2.0 * math.sin(math.pi / nt) / dtau) ** 2
        t_tot = nt * dtau
        eps_s = 0.02

        p_freq = 2.0 * math.pi * np.arange(nt) / nt
        kin_freq = (2.0 / dtau) * (1.0 - np.cos(p_freq))  # shape (nt,)

        def const_h_logdet_fourier(m_v: float, h0: float, pol: str) -> np.ndarray:
            """Exact analytical Fourier logdet for constant-h periodic tridiagonal operator."""
            if pol == "TT":
                k0_sq = k_vecs[:, 0] ** 2
                k1_sq = k_vecs[:, 1] ** 2
                kr_sq = np.sum(k_vecs[:, 2:] ** 2, axis=1) if d_sp > 2 else np.zeros(len(k_vecs))
                w2 = k0_sq * math.exp(-h0) + k1_sq * math.exp(+h0) + kr_sq + m_v * m_v
                sg0 = 1.0
            else:
                k2_tot = np.sum(k_vecs ** 2, axis=1)
                w2 = k2_tot * math.exp(-h0) + m_v * m_v
                sg0 = 1.0 if bond_mean == "frozen" else math.exp(0.5 * d_sp * h0)
            ev_mat = sg0 * (kin_freq[None, :] + dtau * w2[:, None])
            ld_raw = np.sum(np.log(ev_mat), axis=1)
            if covariant_measure and pol == "tr" and bond_mean != "frozen":
                ld_raw = ld_raw - nt * math.log(sg0)
            return 0.5 * ld_raw

        # Verify analytical Fourier constant-h matches dense slogdet on a sample h0
        chk_dense = _covariant_scalar_mode_logdet(k_vecs[:8], masses[0][1], np.full(nt, 0.015), "tr", dtau, covariant_measure, bond_mean)
        chk_four = const_h_logdet_fourier(masses[0][1], 0.015, "tr")[:8]
        check_cond(float(np.max(np.abs(chk_dense - chk_four))) < 1e-11, "Const-h Fourier vs dense mismatch!")

        def gamma_pol(pol: str, eps_v: float) -> float:
            h_t = eps_v * np.cos(2.0 * math.pi * np.arange(nt) / nt)
            acc = 0.0
            for c_w, m_v in masses:
                val_w = _covariant_scalar_mode_logdet(k_vecs, m_v, h_t, pol, dtau, covariant_measure, bond_mean)
                val_c = np.zeros_like(val_w)
                for j in range(nt):
                    val_c += const_h_logdet_fourier(m_v, float(h_t[j]), pol)
                val_c /= nt
                acc += c_w * float(np.sum(wts * (val_w - val_c))) / t_tot
            return acc

        out_k = {}
        for pol in ("TT", "tr"):
            g1 = gamma_pol(pol, eps_s)
            g2 = gamma_pol(pol, 0.5 * eps_s)
            # Notice: Gamma_wave - Gamma_const_avg = (1/4) K(q) * eps^2 * q_hat^2 (Wait: 1/2 * (1/2) * eps^2 * K_eff)
            # For cos(q tau), <cos^2> = 1/2, and second derivative of (1/2) K (dot h)^2 is (1/2) K * (1/2) q^2 eps^2 = (1/4) K q^2 eps^2!
            # We only need ratios tr/TT and exact signs, and normalizing by (eps^2 * q_hat^2 / 4) gives K_eff!
            k1 = 4.0 * g1 / ((eps_s ** 2) * q_hat2)
            k2 = 4.0 * g2 / (((0.5 * eps_s) ** 2) * q_hat2)
            out_k[pol] = float((4.0 * k2 - k1) / 3.0)

        ratio = out_k["tr"] / out_k["TT"] if abs(out_k["TT"]) > 1e-18 else float("nan")
        return {
            "D": d_tot,
            "nt": nt,
            "dtau": dtau,
            "bond_mean": bond_mean,
            "covariant_measure": covariant_measure,
            "K_TT": out_k["TT"],
            "K_tr": out_k["tr"],
            "tr_over_TT": float(ratio),
            "target_Einstein": -0.5 * d_sp * (d_sp - 1),
        }

    # Test 1: Single positive-norm covariant scalar (m = 0.8, k_max = 4.0) across bond_mean & dtau
    # Compare `frozen` (fixed time-bond like Center_Transfer) vs `geom` & `arith` covariant time-bonds!
    single_mass = [(+1.0, 0.8)]
    single_rows = []
    for d_tot in (4, 5):
        for b_mean, dtau_v, nt_v in [
            ("frozen", 1.0, 8),
            ("geom", 1.0, 8),
            ("arith", 1.0, 8),
            ("geom", 0.25, 16),
            ("geom", 0.125, 24),
        ]:
            single_rows.append(
                measure_temporal_tr_over_tt(d_tot, nt_v, dtau_v, single_mass, 4.0, 24, b_mean, True)
            )

    # Test 2: 4-mass covariant PV scalar (1, -3, 3, -1) with masses m_0 * (1, sqrt(2), sqrt(3), sqrt(4))
    # (cancels ALL UV power divergences Lambda^5, Lambda^3, Lambda^1 and logs in 3+1D and 4+1D!)
    m0 = 0.6
    pv4_masses = [
        (+1.0, m0 * math.sqrt(1.0)),
        (-3.0, m0 * math.sqrt(2.0)),
        (+3.0, m0 * math.sqrt(3.0)),
        (-1.0, m0 * math.sqrt(4.0)),
    ]
    pv4_rows = []
    for d_tot in (4, 5):
        # Test signed-PV trace-sign reversal:
        # (a) frozen control: m0=0.6, dtau=0.25, nt=16 (T=4), k_cut=18.0
        # (b) fixed T=6, m0=0.6 (q/m0=1.75), FIXED k_cut=18.0: dtau=0.50 (nt=12) -> 0.25 (nt=24) -> 0.125 (nt=48)
        # (c) arithmetic bond check at the same T=6, m0=0.6, dtau=0.25, k_cut=18.0
        # (d) smaller q/m0=0.52 comparison (T=12, m0=1.0, dtau=0.1875, nt=64, k_cut=22.0);
        #     note that row (d) changes m0, T, dtau, and k_cut together and serves as a smaller-q/m0
        #     diagnostic rather than a complete asymptotic Einstein convergence proof.
        for b_mean, dtau_v, nt_v, k_cut, m0_v in [
            ("frozen", 0.25, 16, 18.0, 0.6),
            ("geom", 0.50, 12, 18.0, 0.6),
            ("geom", 0.25, 24, 18.0, 0.6),
            ("arith", 0.25, 24, 18.0, 0.6),
            ("geom", 0.125, 48, 18.0, 0.6),
            ("geom", 0.1875, 64, 22.0, 1.0),
        ]:
            pv4_m = [
                (+1.0, m0_v * math.sqrt(1.0)),
                (-3.0, m0_v * math.sqrt(2.0)),
                (+3.0, m0_v * math.sqrt(3.0)),
                (-1.0, m0_v * math.sqrt(4.0)),
            ]
            row_p = measure_temporal_tr_over_tt(d_tot, nt_v, dtau_v, pv4_m, k_cut, 36, b_mean, True)
            row_p["m0"] = m0_v
            row_p["q_over_m0"] = (2.0 * math.pi / (nt_v * dtau_v)) / m0_v
            row_p["m4_dtau"] = 2.0 * m0_v * dtau_v
            pv4_rows.append(row_p)

    # --- 2B. Exact Interslice Joint-Gram Positivity Test on T_cov(h_a, h_b) ---
    # Write s_a = sqrt(g_a), s_b = sqrt(g_b), half-density coordinates x = sqrt(s_a) phi_a, y = sqrt(s_b) phi_b.
    # For Gate 2A's geometric time bond sqrt(s_a s_b):
    #   (sqrt(s_a s_b) / (2 dtau)) * (x / sqrt(s_a) - y / sqrt(s_b))^2 = (r x - r^{-1} y)^2 / (2 dtau)
    # with EXACT exponent r = (s_b / s_a)^{1/4} = (g_b / g_a)^{1/8}!
    n_x = 60
    x_grid = np.linspace(-8.0, 8.0, n_x)
    dx = x_grid[1] - x_grid[0]
    dtau_g = 0.5
    k2_g = 1.0
    m2_g = 0.64
    d_sp_g = 4

    def build_t_cov_block(h_a: float, h_b: float, frozen_bond: bool = False) -> np.ndarray:
        sg_a = math.exp(0.5 * d_sp_g * h_a)
        sg_b = math.exp(0.5 * d_sp_g * h_b)
        w2_a = k2_g * math.exp(-h_a) + m2_g
        w2_b = k2_g * math.exp(-h_b) + m2_g
        xx = x_grid[:, None]
        yy = x_grid[None, :]
        if frozen_bond:
            s_kin = 0.5 * ((xx - yy) ** 2) / dtau_g
            s_pot = 0.25 * dtau_g * (w2_a * (xx ** 2) + w2_b * (yy ** 2))
            norm = dx / math.sqrt(2.0 * math.pi * dtau_g)
        else:
            # Exact Gate 2A half-density exponent: r = (s_b / s_a)^{1/4}
            r_ab = (sg_b / sg_a) ** 0.25
            s_kin = 0.5 * ((r_ab * xx - (1.0 / r_ab) * yy) ** 2) / dtau_g
            s_pot = 0.25 * dtau_g * (w2_a * (xx ** 2) + w2_b * (yy ** 2))
            norm = dx / math.sqrt(2.0 * math.pi * dtau_g)
        return norm * np.exp(-(s_kin + s_pot))

    h_a0, h_b0 = 0.0, 0.25
    t_aa_cov = build_t_cov_block(h_a0, h_a0, frozen_bond=False)
    t_bb_cov = build_t_cov_block(h_b0, h_b0, frozen_bond=False)
    t_ab_cov = build_t_cov_block(h_a0, h_b0, frozen_bond=False)
    t_ba_cov = build_t_cov_block(h_b0, h_a0, frozen_bond=False)
    check_cond(float(np.max(np.abs(t_ab_cov.T - t_ba_cov))) < 1e-14, "T_cov(a,b)^T != T_cov(b,a)")
    eig_aa_min = float(la.eigvalsh(t_aa_cov)[0])
    eig_bb_min = float(la.eigvalsh(t_bb_cov)[0])
    gram_cov_2x2 = np.block([[t_aa_cov, t_ab_cov], [t_ba_cov, t_bb_cov]])
    gram_cov_eigs = la.eigvalsh(gram_cov_2x2)

    t_aa_fr = build_t_cov_block(h_a0, h_a0, frozen_bond=True)
    t_bb_fr = build_t_cov_block(h_b0, h_b0, frozen_bond=True)
    t_ab_fr = build_t_cov_block(h_a0, h_b0, frozen_bond=True)
    gram_fr_2x2 = np.block([[t_aa_fr, t_ab_fr], [t_ab_fr.T, t_bb_fr]])
    gram_fr_eigs = la.eigvalsh(gram_fr_2x2)
    check_cond(float(gram_fr_eigs[0]) >= -1e-12, f"Frozen-bond control failed joint Gram positivity: {gram_fr_eigs[0]}")

    # Direct 1-mode 8-step cross-check proving Gate 2B's T_cov matches Gate 2A's exact operator determinant!
    nt_h = 8
    h_seq_8 = 0.12 * np.cos(2.0 * math.pi * np.arange(nt_h) / nt_h)
    p_cov = np.eye(n_x)
    p_fr = np.eye(n_x)
    z_cov_const = 0.0
    z_fr_const = 0.0
    for j in range(nt_h):
        jn = (j + 1) % nt_h
        p_cov = p_cov @ build_t_cov_block(float(h_seq_8[j]), float(h_seq_8[jn]), frozen_bond=False)
        p_fr = p_fr @ build_t_cov_block(float(h_seq_8[j]), float(h_seq_8[jn]), frozen_bond=True)
        tc = build_t_cov_block(float(h_seq_8[j]), float(h_seq_8[j]), frozen_bond=False)
        tf = build_t_cov_block(float(h_seq_8[j]), float(h_seq_8[j]), frozen_bond=True)
        z_cov_const += math.log(float(np.sum(np.maximum(la.eigvalsh(tc), 0.0) ** nt_h))) / nt_h
        z_fr_const += math.log(float(np.sum(np.maximum(la.eigvalsh(tf), 0.0) ** nt_h))) / nt_h
    holder_1mode_cov = z_cov_const - math.log(abs(float(np.trace(p_cov))))
    holder_1mode_fr = z_fr_const - math.log(abs(float(np.trace(p_fr))))

    # Cross-check against Gate 2A `_covariant_scalar_mode_logdet` on the EXACT same 1-mode parameters
    k_1m = np.array([[math.sqrt(k2_g), 0.0, 0.0, 0.0]], dtype=np.float64)
    m_1m = math.sqrt(m2_g)
    g2a_wave = float(_covariant_scalar_mode_logdet(k_1m, m_1m, h_seq_8, "tr", dtau_g, True, "geom")[0])
    g2a_const = sum(
        float(_covariant_scalar_mode_logdet(k_1m, m_1m, np.full(nt_h, float(h_seq_8[j])), "tr", dtau_g, True, "geom")[0])
        for j in range(nt_h)
    ) / nt_h
    g2a_1mode_excess = g2a_wave - g2a_const
    gate2b_vs_2a_err = abs(holder_1mode_cov - g2a_1mode_excess)
    check_cond(gate2b_vs_2a_err < 1e-8, f"Gate 2B kernel mismatch vs Gate 2A: {gate2b_vs_2a_err}")

    # --- 2C. Covariant Spatial Longitudinal Metric Test (1D x-axis + transverse modes) ---
    # Under a spatial longitudinal strain h_{11}(x) = eps cos(q x),
    #   sqrt(g) = exp(h/2),   sqrt(g) g^{11} = exp(-h/2).
    # Exact finite-volume covariant 1D spatial operator at transverse energy E_perp^2 = k_perp^2 + m^2:
    #   M_sp_raw = -nabla_x (exp(-h_{x+1/2}/2) nabla_x) + exp(+h_x/2) E_perp^2
    # with covariant measure g_x^{1/4} = exp(h_x/4) -> M_sp_cov = exp(-h_x/4) M_sp_raw exp(-h_x/4).
    # Note: on a periodic box, X(x) = int_0^x exp(h(s)/2) ds changes the proper circumference
    # L_proper = int_0^L exp(h/2) dx = L (1 + eps^2/16 + O(eps^4)), so even local flattening can
    # retain a small global circumference residual. Here we compare finite-box single-mass vs
    # 4-mass PV at q in {pi/4, pi/8, pi/16} (ax = 1.0 and 0.25) against the non-covariant control.
    spatial_long_rows = []
    for d_tot in (4, 5):
        a_r, w_r = np.polynomial.legendre.leggauss(32)
        d_euc_tr = d_tot - 1
        vol_s = (4.0 * math.pi) if d_euc_tr == 3 else (2.0 * math.pi ** 2)

        for label_m, masses_sp, ax_v, nx_s, k_max_s in [
            ("single_ax1", [(+1.0, M_WILSON)], 1.0, 16, 6.0),
            ("single_ax1", [(+1.0, M_WILSON)], 1.0, 32, 6.0),
            ("pv4_ax1", [(+1.0, 0.8 * math.sqrt(1.0)), (-3.0, 0.8 * math.sqrt(2.0)), (+3.0, 0.8 * math.sqrt(3.0)), (-1.0, 0.8 * math.sqrt(4.0))], 1.0, 16, 14.0),
            ("pv4_ax025", [(+1.0, 0.8 * math.sqrt(1.0)), (-3.0, 0.8 * math.sqrt(2.0)), (+3.0, 0.8 * math.sqrt(3.0)), (-1.0, 0.8 * math.sqrt(4.0))], 0.25, 32, 18.0),
        ]:
            kr = 0.5 * k_max_s * (1.0 + a_r)
            wkr = 0.5 * k_max_s * w_r
            wts_tr = (vol_s / ((2.0 * math.pi) ** d_euc_tr)) * (kr ** (d_euc_tr - 1)) * wkr
            q_s = 2.0 * math.pi / (nx_s * ax_v)
            q_hat2 = (2.0 * math.sin(math.pi / nx_s) / ax_v) ** 2
            l_tot = nx_s * ax_v
            eps_x = 0.02

            def eval_sp_long_m(eps_v: float, mode_sp: str, m_val: float) -> float:
                e2_tr = kr ** 2 + m_val ** 2
                h_x = eps_v * np.cos(2.0 * math.pi * np.arange(nx_s) / nx_s)
                h_mid = 0.5 * (h_x + np.roll(h_x, -1))
                if mode_sp == "covariant_fv":
                    bond_w = np.exp(-0.5 * h_mid) / ax_v
                    mass_w = ax_v * np.exp(+0.5 * h_x)
                    meas_sub = 0.5 * float(np.sum(h_x))
                elif mode_sp == "fixed_vol_no_sqrtg":
                    bond_w = np.exp(-h_mid) / ax_v
                    mass_w = ax_v * np.ones(nx_s)
                    meas_sub = 0.0
                else:
                    raise ValueError(mode_sp)

                bp_w = np.roll(bond_w, +1)
                idx_x = np.arange(nx_s)
                nxt_x = (idx_x + 1) % nx_s
                mats = np.zeros((len(e2_tr), nx_s, nx_s), dtype=np.float64)
                mats[:, idx_x, idx_x] = (bond_w + bp_w)[None, :] + mass_w[None, :] * e2_tr[:, None]
                mats[:, idx_x, nxt_x] = -bond_w[None, :]
                mats[:, nxt_x, idx_x] = -bond_w[None, :]
                ld = 0.5 * (np.linalg.slogdet(mats)[1] - meas_sub)
                return float(np.sum(wts_tr * ld)) / l_tot

            def k11_mode_m(mode_sp: str) -> float:
                def g_excess(ev: float) -> float:
                    acc = 0.0
                    p_g = 2.0 * math.pi * np.arange(nx_s) / nx_s
                    for c_w, m_val in masses_sp:
                        e2_tr = kr ** 2 + m_val ** 2
                        gw = eval_sp_long_m(ev, mode_sp, m_val)
                        gc = 0.0
                        for j in range(nx_s):
                            h0 = ev * math.cos(2.0 * math.pi * j / nx_s)
                            if mode_sp == "covariant_fv":
                                ev_m = (2.0 * math.exp(-0.5 * h0) / ax_v) * (1.0 - np.cos(p_g))[None, :] + (ax_v * math.exp(+0.5 * h0)) * e2_tr[:, None]
                                ld_c = 0.5 * (np.sum(np.log(ev_m), axis=1) - 0.5 * nx_s * h0)
                            else:
                                ev_m = (2.0 * math.exp(-h0) / ax_v) * (1.0 - np.cos(p_g))[None, :] + ax_v * e2_tr[:, None]
                                ld_c = 0.5 * np.sum(np.log(ev_m), axis=1)
                            gc += float(np.sum(wts_tr * ld_c)) / l_tot
                        gc /= nx_s
                        acc += c_w * (gw - gc)
                    return acc

                e1 = g_excess(eps_x)
                e2 = g_excess(0.5 * eps_x)
                k1 = 4.0 * e1 / ((eps_x ** 2) * q_hat2)
                k2 = 4.0 * e2 / (((0.5 * eps_x) ** 2) * q_hat2)
                return float((4.0 * k2 - k1) / 3.0)

            spatial_long_rows.append({
                "D": d_tot,
                "case": label_m,
                "ax": ax_v,
                "Nx": nx_s,
                "q": float(q_s),
                "K11_covariant_fv": k11_mode_m("covariant_fv"),
                "K11_noncov_fixedvol": k11_mode_m("fixed_vol_no_sqrtg"),
            })

    return {
        "temporal_single_mass_cov": single_rows,
        "temporal_pv4_cov": pv4_rows,
        "joint_gram_diagnostic": {
            "equal_slice_cov_min_eig_a": eig_aa_min,
            "equal_slice_cov_min_eig_b": eig_bb_min,
            "gram_2x2_cov_min_eig": float(gram_cov_eigs[0]),
            "gram_2x2_cov_max_eig": float(gram_cov_eigs[-1]),
            "gram_2x2_cov_exits_joint_gram": bool(gram_cov_eigs[0] < -1e-6),
            "gram_2x2_frozen_ctrl_min_eig": float(gram_fr_eigs[0]),
            "holder_1mode_cov_8step": float(holder_1mode_cov),
            "holder_1mode_frozen_8step": float(holder_1mode_fr),
            "gate2b_vs_gate2a_1mode_err": float(gate2b_vs_2a_err),
        },
        "spatial_longitudinal_cov_vs_noncov": spatial_long_rows,
    }


# =============================================================================
# Gate 3: Escape Test #2 — First-Principles 4+1D Canonical Constrained-Geometry
#         Diagnostic Harness (Calibration Baseline + Paired MUST-FAIL Controls)
# =============================================================================

def gate3_constrained_adm_harness() -> dict:
    """
    First-principles linearized 4+1D canonical ADM / generalized-lambda quadratic gravity harness.
    NOTE (explicit scope): `Canonical_ADM_5D` is a calibration & diagnostic harness derived from
    the linearized ADM action — NOT a claimed microscopic grain derivation of first-class constraints!

    Spatial dimension d = 4 (spacetime D = 5).
    Symmetric 4x4 spatial metric perturbation h_{ij} has 10 independent components.
    We build the exact 10x10 DeWitt supermetric:
      G_{ijkl}(lam) = (1/2)(delta_{ik} delta_{jl} + delta_{il} delta_{jk}) - lam delta_{ij} delta_{kl}
    (Note: in Einstein gravity, lam = 1 in the Lagrangian K_{ij} K^{ij} - lam K^2, whose inverse in the
    canonical Hamiltonian is G^{-1}_{ijkl} = (1/2)(d_{ik} d_{jl} + d_{il} d_{jk}) - (lam / (d lam - 1)) d_{ij} d_{kl};
    at lam = 1, lam/(d lam - 1) = 1/(d - 1) = 1/3!)
    And the exact linearized 5D Euclidean quadratic Lagrangian for full 5x5 metric H_{mu nu} (15 components)
    with lapse alpha = H_{00}/2, shift beta_i = H_{0i}, spatial metric h_{ij} = H_{ij}:
      L_E(lam) = (1/4) [ (dot h_{ij} - d_i beta_j - d_j beta_i)^2 - lam (dot h - 2 d_k beta_k)^2 ]
                 + (1/4) [ (d_k h_{ij})^2 - 2 (d_i h_{ij})^2 + 2 (d_i h_{ij})(d_j h) - (d_i h)^2 ]
                 - alpha * (d_i d_j h_{ij} - nabla^2 h)
    (In Fourier space d_j -> i k_j, the lapse term is +alpha * (k_i k_j h_{ij} - k^2 h).)
    Check: at lam = 1, L_E(1) IS the exact linearized 5D Einstein-Hilbert Euclidean action!
    Notice:
      - NO projector is pasted anywhere!
      - Every Ward test, canonical constraint bracket, physical mode count, and static conserved-probe
        contraction is computed directly by linear algebra on the raw 15x15 (covariant) or 20x20
        (canonical phase space) matrices!
    """
    d_sp = 4
    d_tot = 5
    # Basis of 15 symmetric 5x5 metric components: index 0..14
    pairs5 = list(combinations_with_replacement(range(d_tot), 2))
    idx5 = {p: i for i, p in enumerate(pairs5)}
    pairs4 = list(combinations_with_replacement(range(d_sp), 2))  # spatial 0..3 -> spacetime 1..4
    idx4 = {p: i for i, p in enumerate(pairs4)}

    def h5_to_mat(vec15: np.ndarray) -> np.ndarray:
        m = np.zeros((d_tot, d_tot), dtype=np.float64)
        for k, (i, j) in enumerate(pairs5):
            m[i, j] = m[j, i] = vec15[k]
        return m

    def build_hessian_15(q_vec: np.ndarray, lam_adm: float, include_lapse_constraint: bool = True) -> np.ndarray:
        """
        Build the exact 15x15 Euclidean quadratic Hessian M(q; lam_adm) such that
          S_E = (1/2) H^dagger M(q) H
        directly from the explicit quadratic form L_E(lam_adm) via exact polarization!
        """
        q0 = q_vec[0]
        qs = q_vec[1:]

        def lagrangian_val(h_vec: np.ndarray) -> float:
            # Evaluate real quadratic form at Fourier momentum q (replace d_mu -> i q_mu):
            # H_{mu nu} real symmetric amplitudes; dot h -> i q0 h, d_i beta_j -> i q_i beta_j
            h_m = h5_to_mat(h_vec)
            alpha = 0.5 * h_m[0, 0]
            beta = h_m[0, 1:]
            gam = h_m[1:, 1:]
            # Extrinsic curvature K_{ij} = (1/2) i (q0 gam_{ij} - q_i beta_j - q_j beta_i)
            # So |K_{ij}|^2 = (1/4) (q0 gam_{ij} - q_i beta_j - q_j beta_i)^2 (real for real H, real q!)
            k_tens = q0 * gam - np.outer(qs, beta) - np.outer(beta, qs)
            k_tr = float(np.trace(k_tens))
            # Kinetic term: (1/4) [ Tr(K^2) - lam_adm * (Tr K)^2 ]
            l_kin = 0.25 * (float(np.sum(k_tens * k_tens)) - lam_adm * (k_tr ** 2))
            # Spatial 4D Einstein curvature potential (exact linearized -sqrt(g) R^(4) at O(h^2)):
            # (1/4) [ q^2 Tr(gam^2) - 2 |q . gam|^2 + 2 (q . gam . q) Tr(gam) - q^2 (Tr gam)^2 ]
            q2 = float(np.dot(qs, qs))
            q_gam = qs @ gam
            tr_g = float(np.trace(gam))
            q_gam_q = float(np.dot(qs, q_gam))
            l_pot = 0.25 * (q2 * float(np.sum(gam * gam)) - 2.0 * float(np.dot(q_gam, q_gam)) + 2.0 * q_gam_q * tr_g - q2 * (tr_g ** 2))
            # Euclidean lapse-curvature coupling: -alpha * (d_i d_j gam_{ij} - nabla^2 tr_g)
            # In Fourier space (d_j -> i q_j): +alpha * (q_gam_q - q2 * tr_g), which cancels
            # the mixed (xi_0, gam) kinetic cross-term q0 * (-q_gam_q + lam * q2 * tr_g) at lam = 1.
            l_lapse = float(alpha) * (q_gam_q - q2 * tr_g) if include_lapse_constraint else 0.0
            return l_kin + l_pot + l_lapse

        # Extract exact symmetric Hessian M_{ab} via polarization (exact for quadratic forms!)
        m_hess = np.zeros((15, 15), dtype=np.float64)
        e_vecs = np.eye(15)
        diag_v = [lagrangian_val(e_vecs[a]) for a in range(15)]
        for a in range(15):
            m_hess[a, a] = 2.0 * diag_v[a]
            for b in range(a + 1, 15):
                val_ab = lagrangian_val(e_vecs[a] + e_vecs[b]) - diag_v[a] - diag_v[b]
                m_hess[a, b] = m_hess[b, a] = val_ab
        return m_hess

    def run_ward_2dir_test(lam_adm: float, include_lapse: bool) -> dict:
        q1 = np.array([1.0, 1.0, 1.0, 1.0, 0.0])
        q2 = np.array([1.0, 1.0, 2.0, 0.0, 0.0])
        max_ward_res = 0.0
        for qv in (q1, q2):
            m_h = build_hessian_15(qv, lam_adm, include_lapse)
            for l_dir in range(d_tot):
                g_vec = np.array([qv[i] * int(j == l_dir) + qv[j] * int(i == l_dir) for i, j in pairs5], dtype=np.float64)
                res = float(la.norm(m_h @ g_vec)) / max(1.0, float(la.norm(m_h) * la.norm(g_vec)))
                if res > max_ward_res:
                    max_ward_res = res

        # Temporal TT+ and spatial trace ratios at q = (1, 0, 0, 0, 0)
        m_t = build_hessian_15(np.array([1.0, 0.0, 0.0, 0.0, 0.0]), lam_adm, include_lapse)
        m_s = build_hessian_15(np.array([0.0, 1.0, 0.0, 0.0, 0.0]), lam_adm, include_lapse)
        m_11 = build_hessian_15(np.array([1.0, 1.0, 0.0, 0.0, 0.0]), lam_adm, include_lapse)

        v_pp = np.zeros(15)
        v_pp[idx5[(2, 2)]] = 1.0
        v_pp[idx5[(3, 3)]] = -1.0
        v_xx = np.zeros(15)
        v_xx[idx5[(2, 3)]] = 1.0
        v_tr = np.zeros(15)
        for i in range(1, d_tot):
            v_tr[idx5[(i, i)]] = 1.0

        tt_t = float(v_pp @ m_t @ v_pp)
        tt_s = float(v_pp @ m_s @ v_pp)
        tr_t = float(v_tr @ m_t @ v_tr)
        xx_s = float(v_xx @ m_s @ v_xx)
        mix_11 = float(v_pp @ m_11 @ v_pp)

        return {
            "max_ward_res_q1_q2": float(max_ward_res),
            "clock_S_over_T_TT": float(tt_s / tt_t),
            "time_tr_over_TT": float(tr_t / tt_t),
            "space_x_over_plus": float(xx_s / tt_t),
            "mixed_11_over_T": float(mix_11 / tt_t),
        }

    def run_canonical_and_probe_test(lam_adm: float, include_lapse: bool) -> dict:
        """
        1. Explicit canonical phase space at spatial momentum k = (1, 0, 0, 0) (so q = (0, 1, 0, 0, 0)):
           Build exact 10x10 spatial metric kinetic operator G(lam) and spatial potential V(k),
           plus the 4 shift constraint generators C_i = -2 i k_j pi^{ij} and (if include_lapse)
           the 1 Hamiltonian lapse constraint C_0 = k_i k_j h_{ij} - k^2 tr(h)!
           Compute exact Poisson brackets {C_A, C_B}, exact canonical mode count & frequencies!
        2. Exact static conserved-probe Euclidean contraction at q = (0, 1, 0, 0, 0):
           Source S_{mu nu} conserved => q^mu S_{mu nu} = 0 => S_{1 mu} = 0!
           Probe A: unit static mass source S_{00} = 1 (all other components 0).
           Probe B: unit transverse stress T_{22} = 1 (all other components 0).
           Solve M(q) H = S on the orthogonal complement of exact null gauge vectors (pseudoinverse
           on range(M), verifying S is strictly orthogonal to ker(M)!) and evaluate
             (S^T H) and (T^T H), normalized by the TT+ propagator residue (1 / (v_TT^T M v_TT))!
        """
        q_stat = np.array([0.0, 1.0, 0.0, 0.0, 0.0])
        m_stat = build_hessian_15(q_stat, lam_adm, include_lapse)
        # Note: for a static momentum q_stat = (0, 1, 0, 0, 0), shift beta_i enters via K_{ij} = -q_i beta_j - q_j beta_i,
        # which has a 0-mode on H_{00} ONLY if include_lapse=False!
        # Let's add tiny harmonic-gauge / regulator or take exact Moore-Penrose pseudoinverse on range(M)
        # AFTER checking exact projection of conserved sources S_{00} and S_{22} onto ker(M)!
        evals_m, evecs_m = la.eigh(m_stat)
        tol_null = 1e-10
        null_mask = np.abs(evals_m) < tol_null
        n_null_stat = int(np.sum(null_mask))
        # Conserved probe sources at q = (0, 1, 0, 0, 0)
        # Note on inner product: in our 15-component vector, S_vec[idx5[(i,j)]] enters H^T S = sum_{i<=j} (2 - delta_{ij}) H_{ij} S_{ij}
        # For diagonal entries (0,0) and (2,2), weight is 1!
        s_00 = np.zeros(15)
        s_00[idx5[(0, 0)]] = 1.0
        s_22 = np.zeros(15)
        s_22[idx5[(2, 2)]] = 1.0
        # TT normalization: take unit-norm tensor P_TT with Tr(P_TT^2) = 1: P_{22} = 1/sqrt(2), P_{33} = -1/sqrt(2)
        # In Einstein propagator [s_{mn} t_{mn} - (tr s)(tr t)/(D-2)] / q^2:
        #   for s = t = P_TT (tr = 0, Tr(P_TT^2) = 1): numerator = 1!
        #   for s = t = e_{00} (tr = 1, s^2 = 1): numerator = 1 - 1/3 = +2/3!
        #   for s = e_{00}, t = e_{22} (tr = 1, s.t = 0): numerator = 0 - 1/3 = -1/3!
        p_tt = np.zeros(15)
        p_tt[idx5[(2, 2)]] = 1.0 / math.sqrt(2.0)
        p_tt[idx5[(3, 3)]] = -1.0 / math.sqrt(2.0)

        null_basis = evecs_m[:, null_mask]
        s00_null_proj = float(la.norm(null_basis.T @ s_00))
        s22_null_proj = float(la.norm(null_basis.T @ s_22))
        ptt_null_proj = float(la.norm(null_basis.T @ p_tt))

        # Pseudoinverse M^+ on non-null subspace
        nz_mask = ~null_mask
        m_pinv = (evecs_m[:, nz_mask] * (1.0 / evals_m[nz_mask])[None, :]) @ evecs_m[:, nz_mask].T
        amp_tt = float(p_tt @ m_pinv @ p_tt)
        if s00_null_proj < 1e-10 and s22_null_proj < 1e-10:
            amp_00_00 = float(s_00 @ m_pinv @ s_00) / amp_tt
            amp_00_22 = float(s_00 @ m_pinv @ s_22) / amp_tt
            amp_22_22 = float(s_22 @ m_pinv @ s_22) / amp_tt
            ratio_22_over_00 = amp_00_22 / amp_00_00 if abs(amp_00_00) > 1e-12 else float("nan")
            probe_well_defined = True
        else:
            amp_00_00 = float("nan")
            amp_00_22 = float("nan")
            amp_22_22 = float("nan")
            ratio_22_over_00 = float("nan")
            probe_well_defined = False

        # Canonical Hamiltonian analysis on the 10x10 spatial metric (h_{ij}, pi^{ij}) at k = (1, 0, 0, 0):
        # Build exact 10x10 kinetic supermetric G_10(lam) and 10x10 spatial curvature potential V_10(k)
        # Note: use orthonormal symmetric-tensor basis E_A (A=0..9) with Tr(E_A E_B) = delta_{AB}!
        # Diagonal (i,i): E = e_i e_i^T; off-diagonal (i<j): E = (e_i e_j^T + e_j e_i^T) / sqrt(2).
        e_basis_4 = []
        for i, j in pairs4:
            mat = np.zeros((d_sp, d_sp))
            if i == j:
                mat[i, i] = 1.0
            else:
                mat[i, j] = mat[j, i] = 1.0 / math.sqrt(2.0)
            e_basis_4.append(mat)

        # In this orthonormal basis, Tr(K^2) = sum_A K_A^2 and Tr(K) = t_vec . K where t_vec[A] = Tr(E_A)
        t_vec = np.array([float(np.trace(e_m)) for e_m in e_basis_4])
        # Kinetic quadratic form in Lagrangian: (1/4) K^T (I_10 - lam_adm t t^T) K
        # Note: in Lorentzian signature, L = (1/4) dot_h^T G_mat dot_h - (1/4) h^T V_mat h
        # where G_mat = I_10 - lam_adm t t^T, so conjugate momentum pi = (1/2) G_mat dot_h,
        # and canonical Hamiltonian H_can = pi^T G_mat^{-1} pi + (1/4) h^T V_mat h (for lam_adm != 1/4)!
        g_mat = np.eye(10) - lam_adm * np.outer(t_vec, t_vec)
        k_vec4 = np.array([1.0, 0.0, 0.0, 0.0])

        # Spatial curvature potential V_mat: (1/4) h^T V_mat h = L_pot(h)
        v_mat = np.zeros((10, 10))
        for a in range(10):
            for b in range(10):
                ga, gb = e_basis_4[a], e_basis_4[b]
                q2 = float(np.dot(k_vec4, k_vec4))
                # Bilinear form of L_pot * 4:
                # q^2 Tr(ga gb) - 2 (k.ga).(k.gb) + (k.ga.k) Tr(gb) + (k.gb.k) Tr(ga) - q^2 Tr(ga) Tr(gb)
                ka = k_vec4 @ ga
                kb = k_vec4 @ gb
                v_mat[a, b] = (
                    q2 * float(np.sum(ga * gb))
                    - 2.0 * float(np.dot(ka, kb))
                    + float(np.dot(k_vec4, ka)) * float(np.trace(gb))
                    + float(np.dot(k_vec4, kb)) * float(np.trace(ga))
                    - q2 * float(np.trace(ga)) * float(np.trace(gb))
                )

        # Shift constraints (4 constraints on pi): C_shift[i] = 2 k_j pi^{ij} -> vector c_sh[i, A] = 2 Tr(E_A * sym(k e_i^T))
        c_sh = np.zeros((d_sp, 10))
        for i in range(d_sp):
            ei = np.zeros(d_sp)
            ei[i] = 1.0
            gen_i = np.outer(k_vec4, ei) + np.outer(ei, k_vec4)
            for a in range(10):
                c_sh[i, a] = float(np.sum(e_basis_4[a] * gen_i))

        # Lapse constraint (1 constraint on h): C_lapse = k_i k_j h_{ij} - k^2 tr(h)
        c_lap = np.array(
            [float(k_vec4 @ e_m @ k_vec4 - np.dot(k_vec4, k_vec4) * np.trace(e_m)) for e_m in e_basis_4]
        )

        # Check exact canonical Poisson brackets {C_shift[i], C_lapse} = c_sh[i] . c_lap (since {pi_A, h_B} = -delta_{AB})!
        # For first-class constraints, c_sh @ c_lap MUST vanish identically!
        bracket_sh_lap = float(la.norm(c_sh @ c_lap))
        # Also check secondary preservation {C_lapse, H_can}:
        # {C_lapse(h), pi^T G^{-1} pi} = 2 (c_lap^T G^{-1}) pi!
        # Wait: for C_lapse to be preserved under time evolution (without generating a NEW second-class constraint!),
        # G^{-1} c_lap MUST lie in the row-space of the shift constraints c_sh!!
        # Let's check that algebraically!
        # c_lap = k_i k_j - k^2 delta_{ij} -> Tr(c_lap) = k^2 (1 - d) = -3 k^2.
        # G^{-1} = I + (lam / (1 - d lam)) t t^T.
        # At lam = 1: lam/(1 - 4) = -1/3 -> G^{-1} c_lap = k_i k_j - k^2 delta_{ij} - (1/3)(-3 k^2) delta_{ij} = k_i k_j !!
        # And k_i k_j = (1/2) c_sh[0] IS STRICTLY IN THE SHIFT CONSTRAINT SUBSPACE!!
        # For ANY lam != 1 (and lam != 1/4), G^{-1} c_lap has a NONZERO delta_{ij} trace term orthogonal to c_sh,
        # which BREAKS first-class closure and turns C_lapse into a SECOND-CLASS constraint pair (or extra mode)!
        g_eigs = la.eigvalsh(g_mat)
        g_invertible = bool(np.min(np.abs(g_eigs)) > 1e-10)
        # Always construct the physical reduced subspace orthogonal to shift constraints (and lapse if enabled):
        _, _, vt_sh = la.svd(c_sh, full_matrices=True)
        basis_trans = vt_sh[4:, :].T  # shape (10, 6) = 5 TT + 1 transverse spatial trace
        if include_lapse:
            c_lap_red = basis_trans.T @ c_lap
            if la.norm(c_lap_red) > 1e-10:
                _, _, vt_l = la.svd(c_lap_red[None, :], full_matrices=True)
                basis_phys = basis_trans @ vt_l[1:, :].T  # shape (10, 5) = 5 TT modes
            else:
                basis_phys = basis_trans
        else:
            basis_phys = basis_trans  # 6 modes (5 TT + 1 unconstrained spatial trace)

        g_phys = basis_phys.T @ g_mat @ basis_phys
        v_phys = basis_phys.T @ v_mat @ basis_phys
        g_phys_eigs = la.eigvalsh(g_phys)
        if float(np.min(g_phys_eigs)) > 1e-10:
            omega2_phys = la.eigvalsh(v_phys, g_phys)
            n_pos_massless = int(np.sum(np.abs(omega2_phys - 1.0) < 1e-10))
            n_ghost_or_tachy = int(np.sum(omega2_phys < -1e-10))
            omega2_list = [float(x) for x in omega2_phys]
        else:
            omega2_phys = la.eigvals(la.solve(g_phys, v_phys)).real
            n_pos_massless = int(np.sum(g_phys_eigs > 1e-10))
            n_ghost_or_tachy = int(np.sum(g_phys_eigs < -1e-10))
            omega2_list = [float(x) for x in sorted(omega2_phys)]

        singular_second_class_bracket = None
        if g_invertible:
            g_inv = la.inv(g_mat)
            q_sh, _ = la.qr(c_sh.T, mode="economic")
            g_inv_clap = g_inv @ c_lap
            sec_leak = float(la.norm(g_inv_clap - q_sh @ (q_sh.T @ g_inv_clap)))
        else:
            # At lam_ADM = 1/4, G_mat has exact null vector t_vec (primary momentum constraint t^T pi = 0).
            # Its Poisson bracket with c_lap is t^T c_lap = -3 k^2 != 0 -> second-class Dirac pair
            # removing the scalar canonical pair and leaving the 5 positive unit-speed TT modes!
            sec_leak = None
            singular_second_class_bracket = float(np.dot(t_vec, c_lap))
            check_cond(abs(singular_second_class_bracket - (-3.0)) < 1e-12, "Singular t^T c_lap != -3!")

        return {
            "n_null_static_15x15": n_null_stat,
            "s00_null_proj": s00_null_proj,
            "s22_null_proj": s22_null_proj,
            "probe_well_defined": probe_well_defined,
            "probe_00_00_norm": amp_00_00,
            "probe_00_22_norm": amp_00_22,
            "probe_22_22_norm": amp_22_22,
            "probe_ratio_22_over_00": ratio_22_over_00,
            "bracket_shift_lapse": bracket_sh_lap,
            "secondary_lapse_leak_outside_shift": sec_leak,
            "singular_second_class_bracket": singular_second_class_bracket,
            "g_invertible": g_invertible,
            "g_phys_min_eig": float(np.min(g_phys_eigs)),
            "n_phys_modes_dim": len(omega2_list),
            "n_positive_unit_speed_modes": n_pos_massless,
            "n_ghost_or_tachyon": n_ghost_or_tachy,
            "omega2_phys": omega2_list,
        }

    # Evaluate the 3 named models + full lam_ADM sweep
    # 1. Calibration baseline: Canonical_ADM_5D (lam = 1.0, lapse constraint ON)
    adm_ward = run_ward_2dir_test(1.0, True)
    adm_can = run_canonical_and_probe_test(1.0, True)
    check_cond(adm_ward["max_ward_res_q1_q2"] < 1e-14, "Canonical_ADM_5D failed 2-dir Ward test!")
    check_cond(abs(adm_ward["time_tr_over_TT"] - (-6.0)) < 1e-12, "Canonical_ADM_5D trace ratio != -6!")
    check_cond(adm_can["n_positive_unit_speed_modes"] == 5 and adm_can["n_ghost_or_tachyon"] == 0, "ADM != 5 pos modes!")
    check_cond(abs(adm_can["probe_00_00_norm"] - 2.0 / 3.0) < 1e-12, "ADM 00-00 != 2/3!")
    check_cond(abs(adm_can["probe_00_22_norm"] - (-1.0 / 3.0)) < 1e-12, "ADM 00-22 != -1/3!")
    check_cond(adm_can["secondary_lapse_leak_outside_shift"] < 1e-14, "ADM secondary constraint leaked!")

    # 2. Paired MUST-FAIL Control A: Unconstrained positive-trace crystal/matter (lam = 0.0, lapse OFF)
    ctrl_uncon_ward = run_ward_2dir_test(0.0, False)
    ctrl_uncon_can = run_canonical_and_probe_test(0.0, False)
    check_cond(ctrl_uncon_ward["max_ward_res_q1_q2"] > 0.1, "Unconstrained control unexpectedly passed Ward!")
    check_cond(abs(ctrl_uncon_ward["time_tr_over_TT"] - (+2.0)) < 1e-12, "Unconstrained lam=0 tr/TT != +2!")
    check_cond(not ctrl_uncon_can["probe_well_defined"], "Unconstrained lapse-OFF should leave S_00 uncoupled/null!")

    # 3. Paired MUST-FAIL Control B: Spatial-diffeo + lapse-constraint lam_ADM sweep
    lam_sweep = []
    for lam_v in (0.0, 0.10, 0.25, 0.50, 1.0, 2.0):
        w_res = run_ward_2dir_test(lam_v, True)
        c_res = run_canonical_and_probe_test(lam_v, True)
        lam_sweep.append({
            "lam_ADM": lam_v,
            "time_tr_over_TT": w_res["time_tr_over_TT"],
            "max_ward_res_q1_q2": w_res["max_ward_res_q1_q2"],
            "secondary_lapse_leak": c_res["secondary_lapse_leak_outside_shift"],
            "singular_second_class_bracket": c_res["singular_second_class_bracket"],
            "probe_00_00": c_res["probe_00_00_norm"],
            "probe_00_22": c_res["probe_00_22_norm"],
            "probe_ratio_22_over_00": c_res["probe_ratio_22_over_00"],
            "n_phys_modes": c_res["n_phys_modes_dim"],
            "g_phys_min_eig": c_res["g_phys_min_eig"],
            "n_ghost_or_tachyon": c_res["n_ghost_or_tachyon"],
            "omega2_phys": c_res["omega2_phys"],
        })

    # Verify that on the unconstrained-lapse (include_lapse=False) branch with lam = 0.0,
    # the 6th (transverse spatial trace) mode has NEGATIVE V_phys (tachyonic instability in the
    # positive-kinetic spatial-trace sector: omega^2 = -2.0)!
    check_cond(ctrl_uncon_can["n_ghost_or_tachyon"] >= 1, "Unconstrained spatial-trace tachyon missing!")

    return {
        "scope_note": (
            "Canonical_ADM_5D is a linearized ADM calibration and diagnostic harness verifying "
            "GPT Pro's 5-mode, 2/3:-1/3 probe, and 2-direction Ward_Rank discriminator; it does "
            "NOT constitute a microscopic grain derivation of first-class constraints."
        ),
        "canonical_adm_5d_calibration": {"ward": adm_ward, "canonical_and_probe": adm_can},
        "control_unconstrained_positive_trace": {"ward": ctrl_uncon_ward, "canonical_and_probe": ctrl_uncon_can},
        "lam_adm_sweep": lam_sweep,
    }


def main():
    t0 = time.perf_counter()
    print("=== Tier-1 Sprint 13N: Trace-Sign No-Go & Both Escape Tests ===")
    g1a = gate1a_center_transfer()
    g1b = gate1b_trace_sign()
    g1c = gate1c_ward_rank()

    # Print Gate 1 summary
    d5_6_p = [r for r in g1a["hessian_table"] if r["D"] == 5 and r["Ls"] == 6 and r["pol"] == "+"][0]
    d5_6_x = [r for r in g1a["hessian_table"] if r["D"] == 5 and r["Ls"] == 6 and r["pol"] == "x"][0]
    d5_6_tr = [r for r in g1a["hessian_table"] if r["D"] == 5 and r["Ls"] == 6 and r["pol"] == "tr"][0]
    print(
        f"[Gate 1A] Center_Transfer (noncomm_err={g1a['noncomm_det_err']:.2e}, fd_lapse_err={g1a['fd_lapse_err']:.2e}): "
        f"D=5 Ls=6 center-AP (+/x/tr)={d5_6_p['center_AP']:.6f}/{d5_6_x['center_AP']:.6f}/{d5_6_tr['center_AP']:.6f} "
        f"(tr/TT=+{d5_6_tr['center_AP']/d5_6_p['center_AP']:.4f} vs -6) | "
        f"IR long D4={g1a['longitudinal_ir']['D4']:.6f}, D5={g1a['longitudinal_ir']['D5']:.6f} | "
        f"D5 lapse curr pi/4->pi/64: {g1a['lapse_current']['D5'][0]['total']:.3e}->{g1a['lapse_current']['D5'][-1]['total']:.3e}"
    )
    print(
        f"[Gate 1B] Trace_Sign: gram_err={g1b['gram_regroup_err']:.2e}, 8-step Holder={g1b['holder_excess_8step']:.6f}, "
        f"spec_err(n=24)={g1b['spectral_checks'][-1]['err']:.2e} | "
        f"Quenched-disorder 16-site K_tr={g1b['quenched_disorder_K_tr_positive']:+.6f} (>0!) | "
        f"non-Gram ctrl min_eig={g1b['non_gram_control_min_eig']:.6e}"
    )
    wr5 = g1c["D5_spatial_only"]
    print(
        f"[Gate 1C] Ward_Rank: D5 spatial_only params={wr5['n_params']}, axis_null={wr5['axis_nullity']}, "
        f"all_null={wr5['all_momenta_nullity']}, clock_fixed_null={wr5['clock_fixed_nullity']} "
        f"(tr/TT={wr5['einstein_tr_over_TT']}, x/+={wr5['einstein_x_over_plus']}, mix={wr5['einstein_mixed_11_over_T']}) | "
        f"2-dir span={wr5['chosen_rank_matches_full']} {wr5['chosen_directions']}"
    )

    g2 = gate2_covariant_escape()
    jg = g2["joint_gram_diagnostic"]
    print(
        f"[Gate 2A] Escape #1 — Covariant sqrt(g) Time-Bond + g^(1/4) Measure (Temporal tr/TT):"
    )
    print("          Single positive-norm scalar (m=0.8, k_max=4):")
    for r in g2["temporal_single_mass_cov"]:
        print(
            f"            D={r['D']} {r['bond_mean']:6s} dtau={r['dtau']:.3f} nt={r['nt']:2d}: "
            f"K_TT={r['K_TT']:+.6e} K_tr={r['K_tr']:+.6e} tr/TT={r['tr_over_TT']:+.4f} (Einstein={r['target_Einstein']:+.1f})"
        )
    print("          4-mass covariant PV scalar (1,-3,3,-1):")
    for r in g2["temporal_pv4_cov"]:
        print(
            f"            D={r['D']} {r['bond_mean']:6s} m0={r['m0']:.1f} q/m0={r['q_over_m0']:.2f} m4*dt={r['m4_dtau']:.2f} nt={r['nt']:2d}: "
            f"K_TT={r['K_TT']:+.6e} K_tr={r['K_tr']:+.6e} tr/TT={r['tr_over_TT']:+.4f} (Einstein={r['target_Einstein']:+.1f})"
        )
    print(
        f"[Gate 2B] Joint-Gram Diagnostic on T_cov(h_a, h_b) (equal-slice min_eig={jg['equal_slice_cov_min_eig_a']:.2e}, "
        f"vs_Gate2A_err={jg['gate2b_vs_gate2a_1mode_err']:.2e}):\n"
        f"          2x2 joint Gram min_eig: cov={jg['gram_2x2_cov_min_eig']:+.6e} (exits_Gram={jg['gram_2x2_cov_exits_joint_gram']}) "
        f"vs frozen_ctrl={jg['gram_2x2_frozen_ctrl_min_eig']:+.6e} | "
        f"1-mode 8-step Holder: cov={jg['holder_1mode_cov_8step']:+.6e} vs frozen={jg['holder_1mode_frozen_8step']:+.6e}"
    )
    print("[Gate 2C] Covariant Finite-Volume Spatial Longitudinal K_11(q) (target 0 vs S12N -0.00785):")
    for r in g2["spatial_longitudinal_cov_vs_noncov"]:
        print(
            f"            D={r['D']} {r['case']:10s} ax={r['ax']:.2f} Nx={r['Nx']:2d} q={r['q']:.4f}: "
            f"K11_cov_fv={r['K11_covariant_fv']:+.6e} vs K11_noncov={r['K11_noncov_fixedvol']:+.6e}"
        )

    g3 = gate3_constrained_adm_harness()
    adm_w = g3["canonical_adm_5d_calibration"]["ward"]
    adm_c = g3["canonical_adm_5d_calibration"]["canonical_and_probe"]
    unc_w = g3["control_unconstrained_positive_trace"]["ward"]
    unc_c = g3["control_unconstrained_positive_trace"]["canonical_and_probe"]
    print(
        f"[Gate 3 ] Escape #2 — 4+1D Canonical Constrained-Geometry Discriminator Harness:\n"
        f"          Canonical_ADM_5D (cal): Ward_res={adm_w['max_ward_res_q1_q2']:.2e}, tr/TT={adm_w['time_tr_over_TT']:+.1f}, "
        f"pos_modes={adm_c['n_positive_unit_speed_modes']}, sec_leak={adm_c['secondary_lapse_leak_outside_shift']:.2e}, "
        f"probe 00-00={adm_c['probe_00_00_norm']:+.6f} (2/3), 00-22={adm_c['probe_00_22_norm']:+.6f} (-1/3)\n"
        f"          Unconstrained ctrl (lam=0, no lapse): Ward_res={unc_w['max_ward_res_q1_q2']:.3f}, "
        f"tr/TT={unc_w['time_tr_over_TT']:+.1f}, modes={unc_c['n_phys_modes_dim']} (ghost/tach={unc_c['n_ghost_or_tachyon']}), "
        f"probe_ok={unc_c['probe_well_defined']}"
    )
    print("          lam_ADM sweep (lapse constraint ON):")
    for r in g3["lam_adm_sweep"]:
        sl_str = "2nd-class" if r["secondary_lapse_leak"] is None else f"{r['secondary_lapse_leak']:.3e}"
        print(
            f"            lam={r['lam_ADM']:.2f}: tr/TT={r['time_tr_over_TT']:+5.2f} Ward={r['max_ward_res_q1_q2']:.3e} "
            f"sec_leak={sl_str:>9s} probe(00,22)=({r['probe_00_00']:+.4f},{r['probe_00_22']:+.4f}) "
            f"ratio={r['probe_ratio_22_over_00']:+.4f} modes={r['n_phys_modes']} ghost/tach={r['n_ghost_or_tachyon']}"
        )

    elapsed = time.perf_counter() - t0
    print(f"Elapsed: {elapsed:.2f} s")

    payload = {
        "sprint": "S13N",
        "elapsed_s": float(elapsed),
        "gate1a_center_transfer": g1a,
        "gate1b_trace_sign": g1b,
        "gate1c_ward_rank": g1c,
        "gate2_covariant_escape": g2,
        "gate3_constrained_adm_harness": g3,
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"Saved: {OUT_JSON}")


if __name__ == "__main__":
    main()
