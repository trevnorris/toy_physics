#!/usr/bin/env python3
"""
Probe 58H (`probe58h_v1`) — Local Bounded `hAA` Strained-Voronoi Pilot:
"Does the electromagnetic response see the same geometry?"

Tests the exact finite-box, finite-wavelength mixed metric-EM (`hAA`) prediction
on periodic 5D shared Voronoi finite-volume geometries built directly on
`probe58_optics_engine.py` (`probe58_optics_engine_v2`):

  - Physical stretched 5D torus at fixed fractional coordinates:
      Ls_phys(s) = (L, L e^s, L, L e^{-s}, L),   det g = 1,   L = 4,   N = 144.
  - Single-wave coordinate potentials along axis 2 (q = 2 pi / L = pi / 2):
      A_1(x^2) = (f / q) sin(q x^2),   A_3(x^2) = (f / q) sin(q x^2),
    integrated with invariant lifted edge phases (physical A^phys_1 = e^{-s} A_1,
    A^phys_3 = e^{+s} A_3; verified < 1e-14 on every shared lifted face).
  - Exact finite-box continuum target for the minimal paired n_s = 2 n_f
    multiplet at m = 0.25, a = 0.60, L = 4, q = pi/2:
      C_i(s) = d^2 Gamma / df^2 |_{f=0},   Z_i = 2 C_i,   C_3(s) / C_1(s) = e^{4s},
      ln[C_3(s) / C_1(s)] / s = 4   (exact for AP5 and 8-sign at finite box size).
  - Frozen law & paired realizations:
      * 4 archived Pol4 seeds (`p58_vision_s0..s3`, 25,608 faces, 27.80% raw 5D CV)
        + 4 fresh held-out seeds (`p58_haa_fresh_s0..s3`),
      * Raw vs. exact 5D-simplex Lloyd-relaxed (32 steps, fixed schedule, frozen
        fractional coordinates; never re-relaxed under strain),
      * Strains s in {0.0, -0.05, -0.025, +0.025, +0.05} with physical Voronoi
        tessellation rebuilt and combinatorial face flips audited at every strain,
      * Provisional local diagnostic operators: VR2 (exploratory primary),
        V3A (historical control), VQ50 (diagnostic), with ell_W = 0.65, r_W = 0.75,
        K0_fixed (a = 0.60, primary) + log (secondary), nested step-halving
        h_primary = 0.03 vs. h_check = 0.015, AP5 + 8-sign twists.
  - Mandatory controls:
      * Exact continuum K_0 sum convergence + independent Fourier-block matrix test,
      * Exact discrete U(1) pure-gauge null (scalar + spinor incl. contact terms),
      * Paired MUST-FAIL broken-gauge midpoint control,
      * Shared-lift link-phase invariance & Gamma(+h) = Gamma(-h) evenness checks.

Scope Boundary:
  Local CPU pilot only ($0 GCP spend). Zero AST `Assert` nodes, zero direct RNG
  imports/calls, strict `python3 -B -W error` clean. Evaluates static Euclidean
  mixed metric-EM response; does not establish propagating photons/gravitons,
  3C confinement, autonomous walls, or dynamical 0PN two-body free fall (`E06-2`).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import itertools
import json
import math
import os
import pathlib
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy.linalg as sla
import scipy.spatial as spspat
import scipy.special as sps

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probe58_optics_engine as eng

PROBE58H_VERSION = "probe58h_v1"
L_BOX = 4.0
N_SITES = 144
M_VAL = 0.25
A_CUT = 0.60
ELL_W = 0.65
R_W = 0.75
H_PRIMARY = 0.03
H_CHECK = 0.015
LLOYD_STEPS = 32
STRAINS = (0.0, -0.05, -0.025, 0.025, 0.05)
OPS = ("VR2", "V3A", "VQ50")
ARCHIVED_SEEDS = ("p58_vision_s0", "p58_vision_s1", "p58_vision_s2", "p58_vision_s3")
FRESH_SEEDS = ("p58_haa_fresh_s0", "p58_haa_fresh_s1", "p58_haa_fresh_s2", "p58_haa_fresh_s3")
ALL_SEEDS = ARCHIVED_SEEDS + FRESH_SEEDS

# GPT Pro independent continuum reference table (18 Dec 2026) for cross-check only
GPT_PRO_CONT_TABLE = {
    ("AP5", 0.0): (0.003892818, 0.003892818),
    ("AP5", 0.05): (0.003516036, 0.004294496),
    ("8-sign", 0.0): (0.004308403, 0.004308403),
    ("8-sign", 0.05): (0.003898736, 0.004761927),
}


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


# ==============================================================================
# 1. INDEPENDENT CONTINUUM FINITE-BOX `hAA` REFERENCE & FOURIER-BLOCK CHECK
# ==============================================================================


def _k0_derivs(x: np.ndarray, a_cut: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return k(x), k'(x), k''(x) for k(x) = K_0(2 a sqrt(x))."""
    xv = np.asarray(x, dtype=np.float64)
    sq = np.sqrt(xv)
    u = 2.0 * a_cut * sq
    k0 = sps.k0(u)
    k1 = sps.k1(u)
    kp = -(a_cut / sq) * k1
    kpp = ((a_cut * a_cut) / xv) * k0 + (a_cut / (xv * sq)) * k1
    return k0, kp, kpp


def _continuum_ci_single_twist(
    L: float,
    m_val: float,
    a_cut: float,
    s_strain: float,
    twist_vec: list[float],
    n_quad: int,
    n_sum: int = 80,
) -> tuple[float, float]:
    """
    Exact finite-box continuum C_1(s), C_3(s) = d^2 Gamma / df^2 |_{f=0} via
    exact 1D proper-time factorization of k(x) = K_0(2 a sqrt(x)):
      sum_p [k'(x_{p+q}) - k'(x_p)] / (x_{p+q} - x_p)
        = (1/2) int_0^inf dt * t * exp(-a^2/t - t m^2) * prod_{mu!=2} Theta_mu(t) * Phi_2(t).
    """
    Vol = float(L ** 5)
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    q = 2.0 * math.pi / L
    # Integrand is < 1e-34 outside t in [0.004, 800] for a=0.60, m=0.25
    u_lo, u_hi = math.log(0.004), math.log(800.0)
    xi, wi = np.polynomial.legendre.leggauss(int(n_quad))
    u = 0.5 * (u_hi - u_lo) * xi + 0.5 * (u_hi + u_lo)
    wu = 0.5 * (u_hi - u_lo) * wi
    t = np.exp(u)  # dt = t du

    ns = np.arange(-n_sum, n_sum + 1, dtype=np.float64)
    prod_perp = np.ones_like(t)
    for mu in (0, 1, 3, 4):
        p_mu = (2.0 * math.pi * ns + float(twist_vec[mu])) / L
        e_mu = g_inv[mu] * (p_mu * p_mu)  # shape (2*n_sum+1,)
        # Sum exp(-t[:, None] * e_mu[None, :])
        prod_perp *= np.sum(np.exp(-t[:, None] * e_mu[None, :]), axis=1)

    p2_cur = (2.0 * math.pi * ns + float(twist_vec[2])) / L
    e2_cur = p2_cur * p2_cur
    e2_sh = (p2_cur + q) * (p2_cur + q)
    e2_min = np.minimum(e2_cur, e2_sh)
    de2_pos = np.abs(e2_sh - e2_cur)
    # Overflow-free symmetric form: exp(-t e2_min) * (-expm1(-t de2_pos)) / (t de2_pos), t*de2_pos >= 0
    z = t[:, None] * de2_pos[None, :]
    z_safe = np.where(z < 1e-10, 1.0, z)
    ratio = np.where(z < 1e-10, 1.0 - 0.5 * z + (z * z) / 6.0, -np.expm1(-z) / z_safe)
    phi2 = np.sum(np.exp(-t[:, None] * e2_min[None, :]) * ratio, axis=1)

    # Integral: 0.5 * int du * t^2 * exp(-a^2/t - t m^2) * prod_perp * phi2
    integrand = 0.5 * (t * t) * np.exp(-(a_cut * a_cut) / t - t * (m_val * m_val)) * prod_perp * phi2
    acc = float(np.dot(wu, integrand))
    c1 = (2.0 * float(g_inv[1]) / Vol) * acc
    c3 = (2.0 * float(g_inv[3]) / Vol) * acc
    return c1, c3


def _continuum_ci_direct_5d_check(
    L: float, m_val: float, a_cut: float, s_strain: float, twist_vec: list[float], n_max: int = 12
) -> tuple[float, float]:
    """Direct unfactorized 5D Bessel sum cross-check on one single twist."""
    Vol = float(L ** 5)
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    q = 2.0 * math.pi / L
    ns = np.arange(-n_max, n_max + 1, dtype=np.float64)
    p2_axes = [g_inv[mu] * (((2.0 * math.pi * ns + float(twist_vec[mu])) / L) ** 2) for mu in range(5)]
    p2_cur = (2.0 * math.pi * ns + float(twist_vec[2])) / L
    d2 = ((p2_cur + q) ** 2) - (p2_cur ** 2)
    x_cut = (26.0 / a_cut) ** 2
    e01 = np.sort((p2_axes[0][:, None] + p2_axes[1][None, :]).ravel())
    e01 = e01[e01 < x_cut]
    e34 = np.sort((p2_axes[3][:, None] + p2_axes[4][None, :]).ravel())
    e34 = e34[e34 < x_cut]
    m2 = m_val * m_val
    acc = 0.0
    for i0 in range(0, len(e01), 256):
        e_perp = (e01[i0 : i0 + 256, None] + e34[None, :]).ravel()
        e_perp = e_perp[e_perp < x_cut]
        if e_perp.size == 0:
            continue
        for idx2 in range(len(p2_cur)):
            xp = m2 + e_perp + p2_axes[2][idx2]
            xp = xp[xp < x_cut]
            if xp.size == 0:
                continue
            dq = float(d2[idx2])
            if abs(dq) < 1e-12:
                _, _, kpp = _k0_derivs(xp, a_cut)
                acc += float(np.sum(kpp))
            else:
                _, kp_p, _ = _k0_derivs(xp, a_cut)
                _, kp_q, _ = _k0_derivs(xp + dq, a_cut)
                acc += float(np.sum((kp_q - kp_p) / dq))
    return (2.0 * float(g_inv[1]) / Vol) * acc, (2.0 * float(g_inv[3]) / Vol) * acc


def _independent_fourier_block_check(L: float, m_val: float, a_cut: float, s_strain: float) -> dict[str, Any]:
    """
    Independent matrix-diagonalization verification of orbital cancellation and
    C_3(s)/C_1(s) = e^{4s} on a fixed transverse momentum fiber p_perp (including
    both orbital covariant Laplacian B(f) and spin term f sqrt(g^{ii}) Sigma_{2i} cos(q x^2)).
    """
    q = 2.0 * math.pi / L
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    M_cut = 14
    n2_vals = np.arange(-M_cut, M_cut + 1, dtype=np.int64)
    dim = len(n2_vals)
    # Build cos(q x^2) and sin(q x^2) in Fourier basis |n2>:
    # cos(q x^2)|n> = 0.5(|n+1> + |n-1>), sin(q x^2)|n> = (1/(2i))(|n+1> - |n-1>)
    C_mat = np.zeros((dim, dim), dtype=np.complex128)
    S_mat = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        C_mat[k, k + 1] = 0.5
        C_mat[k + 1, k] = 0.5
        S_mat[k, k + 1] = 0.5j
        S_mat[k + 1, k] = -0.5j
    S2_mat = S_mat @ S_mat

    # Sigma_{21} and Sigma_{23} from GAM5: Sigma_{ab} = (1/(2i))[g_a, g_b] -> Hermitian, tr=0, sq=I
    sig_21 = (-0.5j) * (eng.GAM5[2] @ eng.GAM5[1] - eng.GAM5[1] @ eng.GAM5[2])
    sig_23 = (-0.5j) * (eng.GAM5[2] @ eng.GAM5[3] - eng.GAM5[3] @ eng.GAM5[2])

    max_rel_err = 0.0
    cases: list[dict[str, Any]] = []
    # Two transverse fibers (one AP5, one mixed twist) with nonzero p_1, p_3
    fibers = [
        ("AP5_fiber", [math.pi, math.pi, math.pi, math.pi, math.pi], [0, 1, -1, 0]),
        ("mixed_fiber", [math.pi, 0.0, math.pi, math.pi, 0.0], [1, 1, 0, -1]),
    ]
    h_fd = 0.02
    V4 = np.array(
        [[1.0, 1.0, 1.0, 1.0], [0.0, 0.25, 1.0, 4.0], [0.0, 1.0 / 16.0, 1.0, 16.0], [0.0, 1.0 / 64.0, 1.0, 64.0]],
        dtype=np.float64,
    )
    w_t2 = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0])) / (h_fd * h_fd)
    for label, tw, n_perp in fibers:
        p0 = (2.0 * math.pi * n_perp[0] + tw[0]) / L
        p1 = (2.0 * math.pi * n_perp[1] + tw[1]) / L
        p3 = (2.0 * math.pi * n_perp[2] + tw[3]) / L
        p4 = (2.0 * math.pi * n_perp[3] + tw[4]) / L
        p2_vec = (2.0 * math.pi * n2_vals + tw[2]) / L
        e_perp_all = (
            g_inv[0] * p0 * p0
            + g_inv[1] * p1 * p1
            + g_inv[3] * p3 * p3
            + g_inv[4] * p4 * p4
            + m_val * m_val
        )
        # Analytic fiber prediction
        x_p = e_perp_all + p2_vec * p2_vec
        x_q = e_perp_all + (p2_vec + q) * (p2_vec + q)
        dq = x_q - x_p
        an_sum = 0.0
        for idx in range(dim):
            if abs(dq[idx]) < 1e-12:
                _, _, kpp = _k0_derivs(np.array([x_p[idx]]), a_cut)
                an_sum += float(kpp[0])
            else:
                _, kp_p, _ = _k0_derivs(np.array([x_p[idx]]), a_cut)
                _, kp_q, _ = _k0_derivs(np.array([x_q[idx]]), a_cut)
                an_sum += float((kp_q[0] - kp_p[0]) / dq[idx])
        c1_an = 2.0 * float(g_inv[1]) * an_sum
        c3_an = 2.0 * float(g_inv[3]) * an_sum

        def _fiber_gamma(pol_axis: int, f_val: float) -> float:
            p_pol = p1 if pol_axis == 1 else p3
            gii = float(g_inv[pol_axis])
            # B(f) = e_perp_all - p_pol^2*gii + p2^2 + gii*(p_pol - (f/q) sin(q x^2))^2
            B_mat = np.diag(e_perp_all + p2_vec * p2_vec).astype(np.complex128)
            if f_val != 0.0:
                B_mat = B_mat + gii * ((-2.0 * p_pol * f_val / q) * S_mat + ((f_val / q) ** 2) * S2_mat)
            eB = np.maximum(sla.eigvalsh(0.5 * (B_mat + B_mat.conj().T)), 1e-30)
            sig = sig_21 if pol_axis == 1 else sig_23
            Q_mat = np.kron(B_mat, np.eye(4, dtype=np.complex128)) + (f_val * math.sqrt(gii)) * np.kron(C_mat, sig)
            eQ = np.maximum(sla.eigvalsh(0.5 * (Q_mat + Q_mat.conj().T)), 1e-30)
            return float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(eQ))) - 4.0 * np.sum(sps.k0(2.0 * a_cut * np.sqrt(eB))))

        g0 = _fiber_gamma(1, 0.0)
        c1_fd = 2.0 * float(np.dot(w_t2, [g0, _fiber_gamma(1, 0.5 * h_fd), _fiber_gamma(1, h_fd), _fiber_gamma(1, 2.0 * h_fd)]))
        c3_fd = 2.0 * float(np.dot(w_t2, [g0, _fiber_gamma(3, 0.5 * h_fd), _fiber_gamma(3, h_fd), _fiber_gamma(3, 2.0 * h_fd)]))
        rel1 = abs(c1_fd - c1_an) / max(abs(c1_an), 1e-30)
        rel3 = abs(c3_fd - c3_an) / max(abs(c3_an), 1e-30)
        rat_err = abs((c3_fd / c1_fd) - math.exp(4.0 * s_strain))
        max_rel_err = max(max_rel_err, rel1, rel3)
        cases.append({
            "fiber": label,
            "c1_fd": float(c1_fd), "c1_analytic": float(c1_an), "rel_err_1": float(rel1),
            "c3_fd": float(c3_fd), "c3_analytic": float(c3_an), "rel_err_3": float(rel3),
            "ratio_err_vs_exp4s": float(rat_err),
        })

    return {"s_strain": float(s_strain), "max_rel_err": float(max_rel_err), "cases": cases}


def compute_continuum_haa_reference() -> dict[str, Any]:
    """Compute and verify the exact finite-box continuum hAA reference across all strains."""
    # First check k'(x), k''(x) formulas via direct finite difference
    x_test = np.array([0.0625, 0.5, 2.0, 8.0], dtype=np.float64)
    eps1 = 1e-6 * x_test
    eps2 = 1e-4 * x_test
    k0_0, kp, kpp = _k0_derivs(x_test, A_CUT)
    k0_p1, kp_p1, _ = _k0_derivs(x_test + eps1, A_CUT)
    k0_m1, kp_m1, _ = _k0_derivs(x_test - eps1, A_CUT)
    k0_p2, _, _ = _k0_derivs(x_test + eps2, A_CUT)
    k0_m2, _, _ = _k0_derivs(x_test - eps2, A_CUT)
    kp_fd = (k0_p1 - k0_m1) / (2.0 * eps1)
    kpp_fd_from_kp = (kp_p1 - kp_m1) / (2.0 * eps1)
    kpp_fd2 = (k0_p2 - 2.0 * k0_0 + k0_m2) / (eps2 * eps2)
    deriv_err = float(
        max(
            np.max(np.abs(kp - kp_fd) / np.abs(kp)),
            np.max(np.abs(kpp - kpp_fd_from_kp) / np.abs(kpp)),
            np.max(np.abs(kpp - kpp_fd2) / np.abs(kpp)),
        )
    )
    if deriv_err > 1e-6:
        raise ArithmeticError(f"k0 derivative verification failed: {deriv_err:.3e}")

    tw_ap5 = eng.get_twist_set("AP5", "F01_F23")
    tw_8 = eng.get_twist_set("8-sign", "F01_F23")

    ref_table: dict[str, dict[str, Any]] = {"AP5": {}, "8-sign": {}}
    max_trunc_rel = 0.0
    max_gpt_table_rel = 0.0
    max_ratio_err = 0.0

    for design, tw_list in (("AP5", tw_ap5), ("8-sign", tw_8)):
        for s in STRAINS:
            c1_acc_q1 = c3_acc_q1 = 0.0
            c1_acc_q2 = c3_acc_q2 = 0.0
            for tw in tw_list:
                c1_a, c3_a = _continuum_ci_single_twist(L_BOX, M_VAL, A_CUT, s, tw, n_quad=160, n_sum=70)
                c1_b, c3_b = _continuum_ci_single_twist(L_BOX, M_VAL, A_CUT, s, tw, n_quad=224, n_sum=90)
                c1_acc_q1 += c1_a
                c3_acc_q1 += c3_a
                c1_acc_q2 += c1_b
                c3_acc_q2 += c3_b
            nt = float(len(tw_list))
            c1_10, c3_10 = c1_acc_q1 / nt, c3_acc_q1 / nt
            c1_12, c3_12 = c1_acc_q2 / nt, c3_acc_q2 / nt
            trunc_rel = max(abs(c1_12 - c1_10) / abs(c1_12), abs(c3_12 - c3_10) / abs(c3_12))
            max_trunc_rel = max(max_trunc_rel, trunc_rel)
            z1, z3 = 2.0 * c1_12, 2.0 * c3_12
            log_rat = math.log(c3_12 / c1_12)
            rat_err = abs(log_rat - 4.0 * s)
            max_ratio_err = max(max_ratio_err, rat_err)
            if (design, s) in GPT_PRO_CONT_TABLE:
                gz1, gz3 = GPT_PRO_CONT_TABLE[(design, s)]
                max_gpt_table_rel = max(max_gpt_table_rel, abs(z1 - gz1) / gz1, abs(z3 - gz3) / gz3)
            ref_table[design][f"{s:+.3f}"] = {
                "s": float(s),
                "C_1": float(c1_12),
                "C_3": float(c3_12),
                "Z_1": float(z1),
                "Z_3": float(z3),
                "ratio_C3_over_C1": float(c3_12 / c1_12),
                "log_ratio": float(log_rat),
                "exact_4s": float(4.0 * s),
                "quad_conv_rel_160_vs_224": float(trunc_rel),
            }

    # Direct unfactorized 5D Bessel sum cross-check on AP5, s = +0.05
    c1_dir, c3_dir = _continuum_ci_direct_5d_check(L_BOX, M_VAL, A_CUT, 0.05, tw_ap5[0], n_max=12)
    c1_pt = ref_table["AP5"]["+0.050"]["C_1"]
    c3_pt = ref_table["AP5"]["+0.050"]["C_3"]
    direct_5d_rel = max(abs(c1_dir - c1_pt) / c1_pt, abs(c3_dir - c3_pt) / c3_pt)

    block_chk = _independent_fourier_block_check(L_BOX, M_VAL, A_CUT, 0.05)
    if (
        max_trunc_rel > 1e-12
        or max_ratio_err > 1e-13
        or max_gpt_table_rel > 1e-6
        or direct_5d_rel > 1e-7
        or block_chk["max_rel_err"] > 1e-6
    ):
        raise ArithmeticError(
            f"Continuum reference audit failed: quad={max_trunc_rel:.2e} "
            f"rat={max_ratio_err:.2e} gpt={max_gpt_table_rel:.2e} "
            f"dir5d={direct_5d_rel:.2e} block={block_chk['max_rel_err']:.2e}"
        )

    return {
        "params": {"L": L_BOX, "m": M_VAL, "a_cut": A_CUT, "q": 2.0 * math.pi / L_BOX},
        "k0_deriv_fd_rel_err": deriv_err,
        "max_trunc_rel_10_vs_12": float(max_trunc_rel),
        "direct_5d_bessel_rel_err_ap5_s0p05": float(direct_5d_rel),
        "max_log_ratio_err": float(max_ratio_err),
        "max_rel_diff_vs_gpt_pro_table": float(max_gpt_table_rel),
        "independent_fourier_block_check": block_chk,
        "by_twist_design": ref_table,
    }


# ==============================================================================
# 2. EXACT 5D-SIMPLEX PERIODIC VORONOI LLOYD RELAXATION & GEOMETRY QUALITY
# ==============================================================================


def _lowest_shell_sk_5d(pts: np.ndarray, Ls: tuple[float, ...]) -> float:
    """Mean 5D structure factor S(k) over the 5 fundamental axis wavevectors k_mu = 2 pi / L_mu."""
    n = float(pts.shape[0])
    s_acc = 0.0
    for mu in range(5):
        ph = (2.0 * math.pi / float(Ls[mu])) * pts[:, mu]
        re = float(np.sum(np.cos(ph)))
        im = float(np.sum(np.sin(ph)))
        s_acc += (re * re + im * im) / n
    return float(s_acc / 5.0)


def _min_periodic_pair_dist(pts: np.ndarray, Ls: tuple[float, ...]) -> float:
    L_arr = np.asarray(Ls, dtype=np.float64)
    dx = pts[None, :, :] - pts[:, None, :]
    dx = dx - L_arr[None, None, :] * np.rint(dx / L_arr[None, None, :])
    d2 = np.sum(dx * dx, axis=2)
    np.fill_diagonal(d2, np.inf)
    return float(math.sqrt(float(np.min(d2))))


def _lloyd_step_exact_5d(
    pts: np.ndarray,
    Ls: tuple[float, ...],
    *,
    init_k: int = 180,
) -> tuple[np.ndarray, dict[str, Any]]:
    """
    One exact 5D periodic Voronoi Lloyd iteration computing each undirected
    4D Voronoi facet ONCE via exact 4D Delaunay triangulation (4-simplices) and
    the exact 5D pyramid centroid identity:
      V_pyr = (A * d) / 10,
      c_pyr(i) = (5 / 6) * c_facet,   c_pyr(j) = (5 / 6) * (c_facet - x_ij),
    where c_facet = (d / 2) * n_hat + plane @ c4 lies on the Voronoi bisector.
    Verified to machine precision (< 1e-10) on total 5D torus volume conservation.
    """
    pts_a = np.asarray(pts, dtype=np.float64)
    L_arr = np.asarray(Ls, dtype=np.float64)
    Vol_tot = float(np.prod(L_arr))
    n = pts_a.shape[0]
    tiles = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    all_pts = (pts_a[None, :, :] + tiles[:, None, :] * L_arr[None, None, :]).reshape(-1, 5)
    tree = spspat.cKDTree(all_pts)
    k0 = min(int(init_k), all_pts.shape[0] - 1)

    cell_vols = np.zeros(n, dtype=np.float64)
    cell_moms = np.zeros((n, 5), dtype=np.float64)
    max_bisector_err = 0.0
    n_faces_done = 0

    for i in range(n):
        _, ids = tree.query(pts_a[i], k=k0)
        ids = np.asarray(ids, dtype=np.int64)
        ids = ids[ids != (121 * n + i)]
        while True:
            x = all_pts[ids] - pts_a[i]
            half = np.c_[x, -0.5 * np.sum(x * x, axis=1)]
            hs = spspat.HalfspaceIntersection(half, np.zeros(5, dtype=np.float64))
            vv = hs.intersections
            near, look = tree.query(vv + pts_a[i])
            misses = np.unique(look[near < np.linalg.norm(vv, axis=1) - 1e-9])
            if len(misses) == 0:
                break
            ids2 = np.union1d(ids, misses)
            if len(ids2) == len(ids):
                raise ArithmeticError(f"5D Lloyd Voronoi halfspace inconsistency at site {i}")
            ids = ids2
        if np.any(np.abs(vv) > 0.5 * L_arr[None, :] + 1e-9):
            raise ArithmeticError(f"5D Lloyd Voronoi cell at site {i} exceeds +/-L/2 cover guard")

        incident = np.asarray(hs.dual_facets, dtype=np.int64)
        if incident.shape != (len(vv), 5):
            raise ArithmeticError(f"non-simple 5D Voronoi vertex at site {i}: shape {incident.shape}")
        choices = incident.ravel()
        idx = np.argsort(choices)
        freq = np.bincount(choices, minlength=len(ids))
        offset = np.cumsum(freq) - freq

        for r in np.where(freq > 0)[0]:
            tile_idx = int(ids[r] // n)
            j = int(ids[r] % n)
            t_vec = tiles[tile_idx]
            if j < i or (j == i and tuple(int(v) for v in t_vec) < (0, 0, 0, 0, 0)):
                continue
            n_faces_done += 1
            verts = vv[idx[offset[r] : offset[r] + freq[r]] // 5]
            xr = x[r]
            dist = float(np.linalg.norm(xr))
            if dist <= 0.0:
                raise ArithmeticError(f"degenerate zero-distance face ({i}, {j})")
            n_hat = xr / dist
            plane = sla.null_space(xr[None, :])
            u = verts @ plane  # shape (nv, 4)
            tri4 = spspat.Delaunay(u)
            U = u[tri4.simplices]  # shape (ns, 5, 4)
            a_s = np.abs(np.linalg.det(U[:, 1:, :] - U[:, :1, :])) / 24.0
            area = float(np.sum(a_s))
            if area <= 0.0:
                raise ArithmeticError(f"degenerate zero-area facet ({i}, {j})")
            c4 = np.sum(a_s[:, None] * np.mean(U, axis=1), axis=0) / area
            c_facet = (0.5 * dist) * n_hat + (plane @ c4)
            b_err = abs(float(np.dot(c_facet - 0.5 * xr, n_hat)))
            if b_err > max_bisector_err:
                max_bisector_err = b_err
            v_pyr = (area * dist) / 10.0
            cell_vols[i] += v_pyr
            cell_moms[i] += v_pyr * ((5.0 / 6.0) * c_facet)
            cell_vols[j] += v_pyr
            cell_moms[j] += v_pyr * ((5.0 / 6.0) * (c_facet - xr))

    if float(np.min(cell_vols)) <= 0.0:
        raise ArithmeticError("nonpositive 5D Lloyd cell volume")
    vol_sum_rel_err = abs(float(np.sum(cell_vols)) / Vol_tot - 1.0)
    if vol_sum_rel_err > 1e-10 or max_bisector_err > 1e-10:
        raise ArithmeticError(
            f"5D Lloyd conservation failed: vol_err={vol_sum_rel_err:.3e}, bisector_err={max_bisector_err:.3e}"
        )

    shift_vecs = cell_moms / cell_vols[:, None]
    shifts = np.linalg.norm(shift_vecs, axis=1)
    pts_next = np.mod(pts_a + shift_vecs, L_arr)
    cv0 = float(np.std(cell_vols, ddof=0) / np.mean(cell_vols))
    cv1 = float(np.std(cell_vols, ddof=1) / np.mean(cell_vols))
    return pts_next, {
        "vol_cv_ddof0": cv0,
        "vol_cv_ddof1": cv1,
        "vol_min": float(np.min(cell_vols)),
        "vol_max": float(np.max(cell_vols)),
        "vol_sum_rel_err": float(vol_sum_rel_err),
        "max_cell_vol_rel_err": float(max_bisector_err),
        "mean_shift": float(np.mean(shifts)),
        "max_shift": float(np.max(shifts)),
        "n_undirected_faces": int(n_faces_done),
    }


def _face_quality_summary(faces: dict[str, Any], cell_vol: np.ndarray, Ls: tuple[float, ...]) -> dict[str, Any]:
    disp = np.asarray(faces["disp"], dtype=np.float64)
    flux = np.asarray(faces["flux"], dtype=np.float64)
    dist = np.linalg.norm(disp, axis=1)
    area = np.linalg.norm(flux, axis=1)
    cond = area / dist
    return {
        "n_faces": int(len(dist)),
        "vol_cv_ddof0": float(np.std(cell_vol, ddof=0) / np.mean(cell_vol)),
        "vol_cv_ddof1": float(np.std(cell_vol, ddof=1) / np.mean(cell_vol)),
        "vol_ratio_max_over_min": float(np.max(cell_vol) / np.min(cell_vol)),
        "dist_min": float(np.min(dist)),
        "dist_p50": float(np.median(dist)),
        "dist_max": float(np.max(dist)),
        "cond_p05": float(np.percentile(cond, 5.0)),
        "cond_p50": float(np.median(cond)),
        "cond_p95": float(np.percentile(cond, 95.0)),
        "cond_max": float(np.max(cond)),
    }


def _canonical_face_keys(faces: dict[str, Any]) -> set[tuple[int, int, tuple[int, ...]]]:
    i_idx = np.asarray(faces["i"], dtype=np.int64)
    j_idx = np.asarray(faces["j"], dtype=np.int64)
    nw = np.asarray(faces["n_wrap"], dtype=np.int64)
    keys: set[tuple[int, int, tuple[int, ...]]] = set()
    for ii, jj, w in zip(i_idx.tolist(), j_idx.tolist(), nw.tolist()):
        wt = tuple(int(v) for v in w)
        if ii < jj:
            keys.add((ii, jj, wt))
        elif ii > jj:
            keys.add((jj, ii, tuple(-v for v in wt)))
        else:
            neg_wt = tuple(-v for v in wt)
            keys.add((ii, jj, wt if wt >= neg_wt else neg_wt))
    return keys


def _build_strained_gauge_path_fn(s_strain: float, pol_axis: int) -> Any:
    """
    Physical-coordinate straight cover-edge Peierls phase for a single coordinate
    wave A_i(x^2) = (f / q) sin(q x^2) with physical orthonormal component:
      A^phys_1 = e^{-s} A_1 (pol_axis=1, F01_F21),
      A^phys_3 = e^{+s} A_3 (pol_axis=3, F01_F23),
    so that the integrated link phase is invariant on every shared lifted edge.
    """
    scale = math.exp(-s_strain) if pol_axis == 1 else math.exp(+s_strain)

    def _gauge_fn(
        pts: np.ndarray,
        i_idx: np.ndarray,
        j_idx: np.ndarray,
        disp: np.ndarray,
        flux: np.ndarray,
        cell_vol: np.ndarray,
        Ls: tuple[float, ...],
        wave_plane: str,
        harmonic_h: int,
    ) -> tuple[np.ndarray, np.ndarray, float, float]:
        th_f, th_g, q1, q2 = eng.straight_cover_edge_unit_phases(pts, i_idx, disp, Ls, wave_plane, harmonic_h)
        return np.zeros_like(th_f), scale * th_g, q1, q2

    return _gauge_fn


def _verify_shared_lift_phase_invariance(
    pts_0: np.ndarray,
    Ls_0: tuple[float, ...],
    faces_0: dict[str, Any],
    pts_s: np.ndarray,
    Ls_s: tuple[float, ...],
    faces_s: dict[str, Any],
    s_strain: float,
) -> dict[str, Any]:
    """Audit combinatorial Voronoi face flips AND shared-edge Peierls phase invariance."""
    k0 = _canonical_face_keys(faces_0)
    ks = _canonical_face_keys(faces_s)
    shared = k0 & ks
    added = ks - k0
    removed = k0 - ks

    # Build lookup from canonical key -> signed index & orientation (+1 or -1)
    def _index_map(faces: dict[str, Any]) -> dict[tuple[int, int, tuple[int, ...]], tuple[int, float]]:
        i_idx = np.asarray(faces["i"], dtype=np.int64)
        j_idx = np.asarray(faces["j"], dtype=np.int64)
        nw = np.asarray(faces["n_wrap"], dtype=np.int64)
        mp: dict[tuple[int, int, tuple[int, ...]], tuple[int, float]] = {}
        for idx, (ii, jj, w) in enumerate(zip(i_idx.tolist(), j_idx.tolist(), nw.tolist())):
            wt = tuple(int(v) for v in w)
            if ii < jj:
                mp[(ii, jj, wt)] = (idx, +1.0)
            elif ii > jj:
                mp[(jj, ii, tuple(-v for v in wt))] = (idx, -1.0)
            else:
                neg_wt = tuple(-v for v in wt)
                if wt >= neg_wt:
                    mp[(ii, jj, wt)] = (idx, +1.0)
                else:
                    mp[(ii, jj, neg_wt)] = (idx, -1.0)
        return mp

    m0 = _index_map(faces_0)
    ms = _index_map(faces_s)

    max_err_pol1 = 0.0
    max_err_pol3 = 0.0
    for pol_axis, wp in ((1, "F01_F21"), (3, "F01_F23")):
        _, th0_g, _, _ = eng.straight_cover_edge_unit_phases(
            pts_0, faces_0["i"], faces_0["disp"], Ls_0, wp, 1
        )
        scale = math.exp(-s_strain) if pol_axis == 1 else math.exp(+s_strain)
        _, ths_g_raw, _, _ = eng.straight_cover_edge_unit_phases(
            pts_s, faces_s["i"], faces_s["disp"], Ls_s, wp, 1
        )
        ths_g = scale * ths_g_raw
        err = 0.0
        for fk in shared:
            idx0, sgn0 = m0[fk]
            idxs, sgns = ms[fk]
            v0 = sgn0 * float(th0_g[idx0])
            vs = sgns * float(ths_g[idxs])
            d = abs(vs - v0)
            if d > err:
                err = d
        if pol_axis == 1:
            max_err_pol1 = err
        else:
            max_err_pol3 = err

    if max(max_err_pol1, max_err_pol3) > 1e-13:
        raise ArithmeticError(
            f"Shared-lift link phase invariance failed at s={s_strain}: pol1={max_err_pol1:.3e}, pol3={max_err_pol3:.3e}"
        )

    return {
        "n_faces_0": int(len(k0)),
        "n_faces_s": int(len(ks)),
        "n_shared": int(len(shared)),
        "n_added": int(len(added)),
        "n_removed": int(len(removed)),
        "flip_fraction": float((len(added) + len(removed)) / (2.0 * max(len(k0), 1))),
        "max_shared_phase_err_pol1": float(max_err_pol1),
        "max_shared_phase_err_pol3": float(max_err_pol3),
    }


# ==============================================================================
# 3. QUADRATIC `O(f^2)` STENCIL EXTRACTOR & MANDATORY GAUGE / SYMMETRY CONTROLS
# ==============================================================================


def _extract_z_quad_nested(raw_vals: dict[str, float], h_prim: float, h_chk: float) -> dict[str, float]:
    """
    Extract Z_EM = 4 * [f^2]Gamma = 2 * d^2 Gamma / df^2 |_{f=0} from nested
    even radii {0, r0=h_chk/2, r1=h_chk, r2=h_prim, r3=2*h_prim} using exact
    4-point O(h^6) Vandermonde weights (matching probe58_optics_engine.py).
    """
    V4 = np.array(
        [
            [1.0, 1.0, 1.0, 1.0],
            [0.0, 0.25, 1.0, 4.0],
            [0.0, 1.0 / 16.0, 1.0, 16.0],
            [0.0, 1.0 / 64.0, 1.0, 64.0],
        ],
        dtype=np.float64,
    )
    w_unit = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0]))
    vec_p = np.array([raw_vals["0"], raw_vals["r1"], raw_vals["r2"], raw_vals["r3"]], dtype=np.float64)
    vec_c = np.array([raw_vals["0"], raw_vals["r0"], raw_vals["r1"], raw_vals["r2"]], dtype=np.float64)
    a2_p = float(np.dot(w_unit, vec_p) / (h_prim * h_prim))
    a2_c = float(np.dot(w_unit, vec_c) / (h_chk * h_chk))
    z_p = 4.0 * a2_p
    z_c = 4.0 * a2_c
    z_2pt = 4.0 * float((raw_vals["r2"] - raw_vals["0"]) / (h_prim * h_prim))
    step_abs = abs(z_p - z_c)
    step_rel = step_abs / max(abs(z_c), 1e-30)
    return {
        "Z_primary": float(z_p),
        "Z_check": float(z_c),
        "C_primary": float(0.5 * z_p),
        "C_check": float(0.5 * z_c),
        "Z_2pt_diag": float(z_2pt),
        "step_abs_diff": float(step_abs),
        "step_rel_diff": float(step_rel),
    }


def run_gauge_and_symmetry_controls(
    pts_raw: np.ndarray,
    pts_rel: np.ndarray,
    Ls_0: tuple[float, ...],
) -> dict[str, Any]:
    """
    First-principles controls on strained s = +0.05 raw & 5D-Lloyd-relaxed meshes:
      1. Exact pure-gauge null (A = d chi, chi(x) = (f/q) sin(q x^2)) across
         VR2, V3A, VQ50 for BOTH scalar (bos) and spinor (ferm) including contact terms;
      2. Paired MUST-FAIL broken-gauge midpoint control on the exact same pure gauge;
      3. Evenness check Gamma(+h) = Gamma(-h) on pol 1 and pol 3 at AP5.
    """
    s = 0.05
    Ls_s = (L_BOX, L_BOX * math.exp(s), L_BOX, L_BOX * math.exp(-s), L_BOX)
    L_arr_0 = np.asarray(Ls_0, dtype=np.float64)
    L_arr_s = np.asarray(Ls_s, dtype=np.float64)
    q = 2.0 * math.pi / L_BOX

    def _pure_gauge_exact_fn(
        pts: np.ndarray,
        i_idx: np.ndarray,
        j_idx: np.ndarray,
        disp: np.ndarray,
        flux: np.ndarray,
        cell_vol: np.ndarray,
        Ls: tuple[float, ...],
        wave_plane: str,
        harmonic_h: int,
    ) -> tuple[np.ndarray, np.ndarray, float, float]:
        # Exact path integral of d(chi), chi(x) = (1/q) sin(q x^2), is chi(x_i + disp) - chi(x_i)
        x2_i = pts[i_idx, 2]
        x2_j_img = x2_i + disp[:, 2]
        th_g = (np.sin(q * x2_j_img) - np.sin(q * x2_i)) / q
        return np.zeros_like(th_g), th_g, q, q

    def _broken_gauge_midpoint_fn(
        pts: np.ndarray,
        i_idx: np.ndarray,
        j_idx: np.ndarray,
        disp: np.ndarray,
        flux: np.ndarray,
        cell_vol: np.ndarray,
        Ls: tuple[float, ...],
        wave_plane: str,
        harmonic_h: int,
    ) -> tuple[np.ndarray, np.ndarray, float, float]:
        # Deliberately broken midpoint approximation A_2(x_mid) * disp_2 instead of exact line integral
        x2_m = pts[i_idx, 2] + 0.5 * disp[:, 2]
        th_g = disp[:, 2] * np.cos(q * x2_m)
        return np.zeros_like(th_g), th_g, q, q

    phi_k0 = eng.reg_phi_fn("K0", A_CUT)
    phi_log = eng.reg_phi_fn("log", 0.0)
    Vol = float(math.prod(Ls_s))
    radii = [("0", 0.0), ("r0", 0.5 * H_CHECK), ("r1", H_CHECK), ("r2", H_PRIMARY), ("r3", 2.0 * H_PRIMARY)]
    tw_ap5 = list(eng.TWIST_AP5)

    pure_gauge_max_abs = 0.0
    broken_gauge_min_abs = float("inf")
    evenness_max_abs = 0.0
    details: dict[str, Any] = {}

    for ptag, pts0 in (("raw", pts_raw), ("lloyd5d", pts_rel)):
        pts_s = (pts0 / L_arr_0[None, :]) * L_arr_s[None, :]
        faces_s = eng.build_periodic_voronoi_faces(pts_s, Ls_s)

        be_pg = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W,
            gauge_path_kind="pure_gauge_exact_control",
            gauge_path_fn=_pure_gauge_exact_fn,
            allow_provisional_ops=True,
        )
        g_pg = be_pg.prepare_graph(pts_s, Ls_s, wave_plane="F01_F23", harmonic_h=1, faces=faces_s)

        be_bk = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W,
            gauge_path_kind="broken_midpoint_gauge_control",
            gauge_path_fn=_broken_gauge_midpoint_fn,
            allow_provisional_ops=True,
        )
        g_bk = be_bk.prepare_graph(pts_s, Ls_s, wave_plane="F01_F23", harmonic_h=1, faces=faces_s)

        details[ptag] = {}
        for op_k in OPS:
            raw_pg = {rn: {sk: {} for sk in ("bos", "ferm", "tot")} for rn in ("K0_fixed", "log")}
            raw_bk = {rn: {sk: {} for sk in ("bos", "ferm", "tot")} for rn in ("K0_fixed", "log")}
            for rtag, rval in radii:
                res_p = be_pg.eval_node_spectra(
                    g_pg, f_amp=0.0, g_amp=rval, twist_vec=tw_ap5, op_kind=op_k,
                    m_val=M_VAL, xB_val=M_VAL * M_VAL,
                )
                res_b = be_bk.eval_node_spectra(
                    g_bk, f_amp=0.0, g_amp=rval, twist_vec=tw_ap5, op_kind=op_k,
                    m_val=M_VAL, xB_val=M_VAL * M_VAL,
                )
                for rn, pfn in (("K0_fixed", phi_k0), ("log", phi_log)):
                    for rdict, res in ((raw_pg, res_p), (raw_bk, res_b)):
                        if res.eQ is None:
                            raise ArithmeticError("missing fermion spectrum in gauge control")
                        sb = float(2.0 * np.sum(pfn(res.eB)) / Vol)
                        sf = float(-0.5 * np.sum(pfn(res.eQ)) / Vol)
                        rdict[rn]["bos"][rtag] = sb
                        rdict[rn]["ferm"][rtag] = sf
                        rdict[rn]["tot"][rtag] = sb + sf

            op_rec: dict[str, Any] = {}
            for rn in ("K0_fixed", "log"):
                op_rec[rn] = {}
                for sk in ("bos", "ferm", "tot"):
                    zp = _extract_z_quad_nested(raw_pg[rn][sk], H_PRIMARY, H_CHECK)["Z_primary"]
                    zb = _extract_z_quad_nested(raw_bk[rn][sk], H_PRIMARY, H_CHECK)["Z_primary"]
                    pure_gauge_max_abs = max(pure_gauge_max_abs, abs(zp))
                    if rn == "K0_fixed" and sk in ("bos", "ferm"):
                        broken_gauge_min_abs = min(broken_gauge_min_abs, abs(zb))
                    op_rec[rn][sk] = {"Z_pure_gauge": float(zp), "Z_broken_midpoint": float(zb)}
            details[ptag][op_k] = op_rec

        # Evenness check Gamma(+h) = Gamma(-h) on physical strained pol 1 and pol 3
        for pol_axis, wp in ((1, "F01_F21"), (3, "F01_F23")):
            be_ev = eng.VoronoiFVMOpticalBackend(
                ell_wilson=ELL_W, r_W=R_W,
                gauge_path_kind=f"strained_pol{pol_axis}_evenness_check",
                gauge_path_fn=_build_strained_gauge_path_fn(s, pol_axis),
                allow_provisional_ops=True,
            )
            g_ev = be_ev.prepare_graph(pts_s, Ls_s, wave_plane=wp, harmonic_h=1, faces=faces_s)
            for op_k in OPS:
                rp = be_ev.eval_node_spectra(g_ev, f_amp=0.0, g_amp=+H_PRIMARY, twist_vec=tw_ap5, op_kind=op_k, m_val=M_VAL, xB_val=M_VAL * M_VAL)
                rm = be_ev.eval_node_spectra(g_ev, f_amp=0.0, g_amp=-H_PRIMARY, twist_vec=tw_ap5, op_kind=op_k, m_val=M_VAL, xB_val=M_VAL * M_VAL)
                if rp.eQ is None or rm.eQ is None:
                    raise ArithmeticError("missing fermion spectrum in evenness check")
                gp = float((2.0 * np.sum(phi_k0(rp.eB)) - 0.5 * np.sum(phi_k0(rp.eQ))) / Vol)
                gm = float((2.0 * np.sum(phi_k0(rm.eB)) - 0.5 * np.sum(phi_k0(rm.eQ))) / Vol)
                evenness_max_abs = max(evenness_max_abs, abs(gp - gm))

    broken_over_pure = float(broken_gauge_min_abs / max(pure_gauge_max_abs, 1e-30))
    passed = bool(
        pure_gauge_max_abs < 1e-9
        and broken_gauge_min_abs > 1e-6
        and broken_over_pure > 1e4
        and evenness_max_abs < 1e-12
    )
    if not passed:
        raise ArithmeticError(
            f"Gauge/symmetry control failed: pure_max={pure_gauge_max_abs:.3e} "
            f"broken_min={broken_gauge_min_abs:.3e} ratio={broken_over_pure:.2e} even={evenness_max_abs:.3e}"
        )
    return {
        "passed": passed,
        "s_strain_tested": s,
        "pure_gauge_max_abs_Z": float(pure_gauge_max_abs),
        "broken_midpoint_min_abs_Z_K0_sector": float(broken_gauge_min_abs),
        "broken_over_pure_ratio": broken_over_pure,
        "gamma_evenness_max_abs_diff": float(evenness_max_abs),
        "details": details,
    }


# ==============================================================================
# 4. PER-SEED WORKER (5D LLOYD RELAXATION + ALL STRAINS, TWISTS, & OPERATORS)
# ==============================================================================


def _evaluate_one_seed(seed_id: str) -> dict[str, Any]:
    """Run one complete seed: raw + 32-step exact 5D Lloyd, all 5 strains, 8-sign twists, 3 ops."""
    t0 = time.monotonic()
    Ls_0 = (L_BOX, L_BOX, L_BOX, L_BOX, L_BOX)
    L_arr_0 = np.asarray(Ls_0, dtype=np.float64)
    pts_raw = eng.det_uniform_5d(seed_id, N_SITES, Ls_0)

    # Exact 32-step 5D-simplex Lloyd relaxation (fixed schedule)
    pts_cur = pts_raw.copy()
    lloyd_history: list[dict[str, Any]] = []
    snap_steps = {0, 1, 2, 4, 8, 16, LLOYD_STEPS}
    # Step 0 snapshot
    faces_raw_0 = eng.build_periodic_voronoi_faces(pts_raw, Ls_0)
    aud_raw_0 = eng.audit_voronoi_geometry(pts_raw, Ls_0, faces_raw_0)
    if not aud_raw_0["audit_passed"]:
        raise ArithmeticError(f"Raw Voronoi audit failed for {seed_id}")
    lloyd_history.append({
        "step": 0,
        "vol_cv_ddof0": float(np.std(aud_raw_0["cell_vol"], ddof=0) / np.mean(aud_raw_0["cell_vol"])),
        "vol_cv_ddof1": float(np.std(aud_raw_0["cell_vol"], ddof=1) / np.mean(aud_raw_0["cell_vol"])),
        "min_pair_dist": _min_periodic_pair_dist(pts_raw, Ls_0),
        "lowest_shell_Sk": _lowest_shell_sk_5d(pts_raw, Ls_0),
        "n_faces": int(aud_raw_0["n_faces"]),
        "nonmin_faces": int(aud_raw_0["nonminimum_face_count"]),
    })

    max_lloyd_cell_err = 0.0
    max_lloyd_vol_err = 0.0
    for st in range(1, LLOYD_STEPS + 1):
        pts_cur, info_st = _lloyd_step_exact_5d(pts_cur, Ls_0)
        max_lloyd_cell_err = max(max_lloyd_cell_err, info_st["max_cell_vol_rel_err"])
        max_lloyd_vol_err = max(max_lloyd_vol_err, info_st["vol_sum_rel_err"])
        if st in snap_steps:
            snap_rec: dict[str, Any] = {
                "step": int(st),
                "vol_cv_ddof0_before_step": float(info_st["vol_cv_ddof0"]),
                "vol_cv_ddof1_before_step": float(info_st["vol_cv_ddof1"]),
                "min_pair_dist": _min_periodic_pair_dist(pts_cur, Ls_0),
                "lowest_shell_Sk": _lowest_shell_sk_5d(pts_cur, Ls_0),
                "mean_shift_prev": float(info_st["mean_shift"]),
                "max_shift_prev": float(info_st["max_shift"]),
            }
            if st == LLOYD_STEPS:
                faces_rel_0 = eng.build_periodic_voronoi_faces(pts_cur, Ls_0)
                aud_rel_0 = eng.audit_voronoi_geometry(pts_cur, Ls_0, faces_rel_0)
                if not aud_rel_0["audit_passed"]:
                    raise ArithmeticError(f"Relaxed Voronoi audit failed for {seed_id} at step {st}")
                snap_rec["vol_cv_ddof0"] = float(np.std(aud_rel_0["cell_vol"], ddof=0) / np.mean(aud_rel_0["cell_vol"]))
                snap_rec["vol_cv_ddof1"] = float(np.std(aud_rel_0["cell_vol"], ddof=1) / np.mean(aud_rel_0["cell_vol"]))
                snap_rec["n_faces"] = int(aud_rel_0["n_faces"])
                snap_rec["nonmin_faces"] = int(aud_rel_0["nonminimum_face_count"])
            lloyd_history.append(snap_rec)

    pts_rel = pts_cur
    tw_8 = eng.get_twist_set("8-sign", "F01_F23")
    ap5_idx = next(idx for idx, tw in enumerate(tw_8) if eng.canonical_twist_tuple(tw) == eng.canonical_twist_tuple(eng.TWIST_AP5))
    phi_k0 = eng.reg_phi_fn("K0", A_CUT)
    phi_log = eng.reg_phi_fn("log", 0.0)
    radii_nz = [("r0", 0.5 * H_CHECK), ("r1", H_CHECK), ("r2", H_PRIMARY), ("r3", 2.0 * H_PRIMARY)]

    packings_out: dict[str, Any] = {}
    for ptag, pts0, faces0, aud0 in (
        ("raw", pts_raw, faces_raw_0, aud_raw_0),
        ("lloyd5d_32", pts_rel, faces_rel_0, aud_rel_0),
    ):
        u_frac = pts0 / L_arr_0[None, :]
        strains_out: dict[str, Any] = {}
        for s in STRAINS:
            s_key = f"{s:+.3f}"
            Ls_s = (L_BOX, L_BOX * math.exp(s), L_BOX, L_BOX * math.exp(-s), L_BOX)
            L_arr_s = np.asarray(Ls_s, dtype=np.float64)
            Vol = float(math.prod(Ls_s))
            if abs(Vol / (L_BOX ** 5) - 1.0) > 1e-13:
                raise ArithmeticError("Stretched torus volume drift")
            if s == 0.0:
                pts_s = pts0
                faces_s = faces0
                aud_s = aud0
            else:
                pts_s = u_frac * L_arr_s[None, :]
                faces_s = eng.build_periodic_voronoi_faces(pts_s, Ls_s)
                aud_s = eng.audit_voronoi_geometry(pts_s, Ls_s, faces_s)
                if not aud_s["audit_passed"]:
                    raise ArithmeticError(f"Strained Voronoi audit failed for {seed_id}/{ptag} at s={s}")

            face_audit = _verify_shared_lift_phase_invariance(pts0, Ls_0, faces0, pts_s, Ls_s, faces_s, s)
            fqual = _face_quality_summary(faces_s, aud_s["cell_vol"], Ls_s)

            be_pol1 = eng.VoronoiFVMOpticalBackend(
                ell_wilson=ELL_W, r_W=R_W,
                gauge_path_kind="strained_cover_edge_coord_amp_peierls_pol1",
                gauge_path_fn=_build_strained_gauge_path_fn(s, 1),
                allow_provisional_ops=True,
            )
            be_pol3 = eng.VoronoiFVMOpticalBackend(
                ell_wilson=ELL_W, r_W=R_W,
                gauge_path_kind="strained_cover_edge_coord_amp_peierls_pol3",
                gauge_path_fn=_build_strained_gauge_path_fn(s, 3),
                allow_provisional_ops=True,
            )
            g_pol1 = be_pol1.prepare_graph(pts_s, Ls_s, wave_plane="F01_F21", harmonic_h=1, faces=faces_s)
            g_pol3 = be_pol3.prepare_graph(pts_s, Ls_s, wave_plane="F01_F23", harmonic_h=1, faces=faces_s)

            # Evaluate all 8 twists x 3 ops x 2 polarizations cleanly through VoronoiFVMOpticalBackend
            ops_out: dict[str, Any] = {}
            for op_k in OPS:
                by_twist_recs: list[dict[str, Any]] = []
                for tw_idx, tw in enumerate(tw_8):
                    # Shared f=0 origin evaluation
                    res0 = be_pol1.eval_node_spectra(
                        g_pol1, f_amp=0.0, g_amp=0.0, twist_vec=tw, op_kind=op_k,
                        m_val=M_VAL, xB_val=M_VAL * M_VAL,
                    )
                    if res0.eQ is None:
                        raise ArithmeticError("missing fermion spectrum at origin")
                    orig_vals: dict[str, dict[str, float]] = {}
                    for rn, pfn in (("K0_fixed", phi_k0), ("log", phi_log)):
                        sb0 = float(2.0 * np.sum(pfn(res0.eB)) / Vol)
                        sf0 = float(-0.5 * np.sum(pfn(res0.eQ)) / Vol)
                        orig_vals[rn] = {"bos": sb0, "ferm": sf0, "tot": sb0 + sf0}

                    pol_data: dict[str, Any] = {}
                    for p_lbl, be_p, g_p in (("pol1", be_pol1, g_pol1), ("pol3", be_pol3, g_pol3)):
                        raw_p = {
                            rn: {sk: {"0": orig_vals[rn][sk]} for sk in ("bos", "ferm", "tot")}
                            for rn in ("K0_fixed", "log")
                        }
                        for rtag, rval in radii_nz:
                            res_r = be_p.eval_node_spectra(
                                g_p, f_amp=0.0, g_amp=rval, twist_vec=tw, op_kind=op_k,
                                m_val=M_VAL, xB_val=M_VAL * M_VAL,
                            )
                            if res_r.eQ is None:
                                raise ArithmeticError("missing fermion spectrum at nonzero amplitude")
                            for rn, pfn in (("K0_fixed", phi_k0), ("log", phi_log)):
                                sb = float(2.0 * np.sum(pfn(res_r.eB)) / Vol)
                                sf = float(-0.5 * np.sum(pfn(res_r.eQ)) / Vol)
                                raw_p[rn]["bos"][rtag] = sb
                                raw_p[rn]["ferm"][rtag] = sf
                                raw_p[rn]["tot"][rtag] = sb + sf
                        pol_data[p_lbl] = {
                            rn: {sk: _extract_z_quad_nested(raw_p[rn][sk], H_PRIMARY, H_CHECK) for sk in ("bos", "ferm", "tot")}
                            for rn in ("K0_fixed", "log")
                        }
                    by_twist_recs.append({"twist_idx": int(tw_idx), "is_ap5": bool(tw_idx == ap5_idx), **pol_data})

                # Summarize AP5 and 8-sign means for this seed/packing/strain/op
                tw_summaries: dict[str, Any] = {}
                for design, idxs in (("AP5", [ap5_idx]), ("8-sign", list(range(len(tw_8))))):
                    d_out: dict[str, Any] = {}
                    for rn in ("K0_fixed", "log"):
                        r_out: dict[str, Any] = {}
                        for sk in ("bos", "ferm", "tot"):
                            z1_p = float(np.mean([by_twist_recs[k]["pol1"][rn][sk]["Z_primary"] for k in idxs]))
                            z1_c = float(np.mean([by_twist_recs[k]["pol1"][rn][sk]["Z_check"] for k in idxs]))
                            z3_p = float(np.mean([by_twist_recs[k]["pol3"][rn][sk]["Z_primary"] for k in idxs]))
                            z3_c = float(np.mean([by_twist_recs[k]["pol3"][rn][sk]["Z_check"] for k in idxs]))
                            c1_p, c3_p = 0.5 * z1_p, 0.5 * z3_p
                            c1_c, c3_c = 0.5 * z1_c, 0.5 * z3_c
                            log_rat = math.log(c3_p / c1_p) if (c1_p > 0.0 and c3_p > 0.0) else None
                            signed_res = c3_p - math.exp(4.0 * s) * c1_p
                            step_rel = max(
                                abs(z1_p - z1_c) / max(abs(z1_c), 1e-30),
                                abs(z3_p - z3_c) / max(abs(z3_c), 1e-30),
                            )
                            r_out[sk] = {
                                "Z_1": z1_p, "Z_1_check": z1_c,
                                "Z_3": z3_p, "Z_3_check": z3_c,
                                "C_1": c1_p, "C_3": c3_p,
                                "log_C3_over_C1": None if log_rat is None else float(log_rat),
                                "signed_residual_C3_minus_e4sC1": float(signed_res),
                                "step_rel_diff": float(step_rel),
                            }
                        d_out[rn] = r_out
                    tw_summaries[design] = d_out
                ops_out[op_k] = tw_summaries

            strains_out[s_key] = {
                "s": float(s),
                "Ls": [float(v) for v in Ls_s],
                "geometry_audit": {k: v for k, v in aud_s.items() if k != "cell_vol"},
                "face_quality": fqual,
                "face_flip_and_phase_audit": face_audit,
                "operators": ops_out,
            }
        packings_out[ptag] = strains_out

    return {
        "seed_id": seed_id,
        "seed_group": "archived_pol4" if seed_id in ARCHIVED_SEEDS else "fresh_heldout",
        "wall_seconds": float(time.monotonic() - t0),
        "lloyd_max_cell_vol_rel_err": float(max_lloyd_cell_err),
        "lloyd_max_vol_sum_rel_err": float(max_lloyd_vol_err),
        "lloyd_history": lloyd_history,
        "packings": packings_out,
        "_pts_rel_cache": pts_rel.tolist() if seed_id == ARCHIVED_SEEDS[0] else None,
    }


# ==============================================================================
# 5. ENSEMBLE AGGREGATION (ARCHIVED-4, FRESH-4, & COMBINED-8)
# ==============================================================================


def _mean_se(vals: list[float]) -> dict[str, float]:
    arr = np.asarray(vals, dtype=np.float64)
    m = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    se = sd / math.sqrt(float(len(arr))) if len(arr) > 1 else 0.0
    return {
        "mean": m, "se": float(se), "sd": sd,
        "min": float(np.min(arr)), "max": float(np.max(arr)),
        "n": int(len(arr)),
    }


def aggregate_pilot_results(seed_records: list[dict[str, Any]], cont_ref: dict[str, Any]) -> dict[str, Any]:
    """Aggregate matched-mean ratios, per-seed slopes, absolute ratios, and paired raw-vs-relaxed diffs."""
    by_seed = {r["seed_id"]: r for r in seed_records}
    groups = {
        "archived_4": list(ARCHIVED_SEEDS),
        "fresh_4": list(FRESH_SEEDS),
        "all_8": list(ALL_SEEDS),
    }

    # Verify archived Pol4 exact face count (25,608) and raw 5D volume CV (~27.80%)
    pol4_faces = sum(by_seed[sid]["packings"]["raw"]["+0.000"]["face_quality"]["n_faces"] for sid in ARCHIVED_SEEDS)
    pol4_cv0 = float(np.mean([by_seed[sid]["packings"]["raw"]["+0.000"]["face_quality"]["vol_cv_ddof0"] for sid in ARCHIVED_SEEDS]))
    pol4_cv1 = float(np.mean([by_seed[sid]["packings"]["raw"]["+0.000"]["face_quality"]["vol_cv_ddof1"] for sid in ARCHIVED_SEEDS]))
    all8_raw_cv0 = float(np.mean([by_seed[sid]["packings"]["raw"]["+0.000"]["face_quality"]["vol_cv_ddof0"] for sid in ALL_SEEDS]))
    all8_rel_cv0 = float(np.mean([by_seed[sid]["packings"]["lloyd5d_32"]["+0.000"]["face_quality"]["vol_cv_ddof0"] for sid in ALL_SEEDS]))
    all8_raw_sk = float(np.mean([by_seed[sid]["lloyd_history"][0]["lowest_shell_Sk"] for sid in ALL_SEEDS]))
    all8_rel_sk = float(np.mean([by_seed[sid]["lloyd_history"][-1]["lowest_shell_Sk"] for sid in ALL_SEEDS]))
    all8_raw_dmin = float(np.mean([by_seed[sid]["lloyd_history"][0]["min_pair_dist"] for sid in ALL_SEEDS]))
    all8_rel_dmin = float(np.mean([by_seed[sid]["lloyd_history"][-1]["min_pair_dist"] for sid in ALL_SEEDS]))

    summary: dict[str, Any] = {
        "geometry_diagnostics": {
            "archived_pol4_total_faces": int(pol4_faces),
            "archived_pol4_mean_raw_cv_ddof0": pol4_cv0,
            "archived_pol4_mean_raw_cv_ddof1": pol4_cv1,
            "all8_mean_raw_cv_ddof0": all8_raw_cv0,
            "all8_mean_lloyd32_cv_ddof0": all8_rel_cv0,
            "all8_mean_raw_lowest_shell_Sk": all8_raw_sk,
            "all8_mean_lloyd32_lowest_shell_Sk": all8_rel_sk,
            "all8_mean_raw_min_dist": all8_raw_dmin,
            "all8_mean_lloyd32_min_dist": all8_rel_dmin,
        },
        "by_group": {},
    }

    for gname, sids in groups.items():
        g_out: dict[str, Any] = {}
        for ptag in ("raw", "lloyd5d_32"):
            p_out: dict[str, Any] = {}
            # Face-flip summary across strains
            flip_sum: dict[str, Any] = {}
            for s in STRAINS:
                sk = f"{s:+.3f}"
                flip_sum[sk] = _mean_se([by_seed[sid]["packings"][ptag][sk]["face_flip_and_phase_audit"]["flip_fraction"] for sid in sids])
            p_out["face_flip_fraction_vs_s0"] = flip_sum

            ops_blk: dict[str, Any] = {}
            for op_k in OPS:
                tw_blk: dict[str, Any] = {}
                for design in ("AP5", "8-sign"):
                    reg_blk: dict[str, Any] = {}
                    for rn in ("K0_fixed", "log"):
                        # Per-strain means of Z_1, Z_3, C_1, C_3 across sectors
                        per_strain: dict[str, Any] = {}
                        for s in STRAINS:
                            sk = f"{s:+.3f}"
                            sec_out: dict[str, Any] = {}
                            for sp in ("bos", "ferm", "tot"):
                                z1s = [by_seed[sid]["packings"][ptag][sk]["operators"][op_k][design][rn][sp]["Z_1"] for sid in sids]
                                z3s = [by_seed[sid]["packings"][ptag][sk]["operators"][op_k][design][rn][sp]["Z_3"] for sid in sids]
                                sres = [by_seed[sid]["packings"][ptag][sk]["operators"][op_k][design][rn][sp]["signed_residual_C3_minus_e4sC1"] for sid in sids]
                                sdiff = [by_seed[sid]["packings"][ptag][sk]["operators"][op_k][design][rn][sp]["step_rel_diff"] for sid in sids]
                                m_z1 = _mean_se(z1s)
                                m_z3 = _mean_se(z3s)
                                m_c1 = 0.5 * m_z1["mean"]
                                m_c3 = 0.5 * m_z3["mean"]
                                r_matched = math.log(m_c3 / m_c1) if (m_c1 > 0.0 and m_c3 > 0.0) else None
                                entry: dict[str, Any] = {
                                    "Z_1": m_z1, "Z_3": m_z3,
                                    "C_1_mean": float(m_c1), "C_3_mean": float(m_c3),
                                    "R_matched_mean": None if r_matched is None else float(r_matched),
                                    "signed_residual_C3_minus_e4sC1": _mean_se(sres),
                                    "max_step_rel_diff": float(max(sdiff)),
                                }
                                if rn == "K0_fixed" and sp == "tot":
                                    cz1 = cont_ref["by_twist_design"][design][sk]["Z_1"]
                                    cz3 = cont_ref["by_twist_design"][design][sk]["Z_3"]
                                    entry["Z_1_over_continuum"] = float(m_z1["mean"] / cz1)
                                    entry["Z_3_over_continuum"] = float(m_z3["mean"] / cz3)
                                sec_out[sp] = entry
                            per_strain[sk] = sec_out

                        # Symmetric slope [R(s) - R(-s)] / (2 s) from matched means AND per-seed
                        slopes_out: dict[str, Any] = {}
                        for s_mag in (0.025, 0.05):
                            kp = f"{+s_mag:+.3f}"
                            km = f"{-s_mag:+.3f}"
                            rp_m = per_strain[kp]["tot"]["R_matched_mean"]
                            rm_m = per_strain[km]["tot"]["R_matched_mean"]
                            slope_matched = (
                                float((rp_m - rm_m) / (2.0 * s_mag))
                                if (rp_m is not None and rm_m is not None)
                                else None
                            )
                            per_seed_slopes: list[float] = []
                            all_pos = True
                            for sid in sids:
                                rps = by_seed[sid]["packings"][ptag][kp]["operators"][op_k][design][rn]["tot"]["log_C3_over_C1"]
                                rms = by_seed[sid]["packings"][ptag][km]["operators"][op_k][design][rn]["tot"]["log_C3_over_C1"]
                                if rps is None or rms is None:
                                    all_pos = False
                                else:
                                    per_seed_slopes.append(float((rps - rms) / (2.0 * s_mag)))
                            slopes_out[f"s={s_mag:.3f}"] = {
                                "R_plus_matched": rp_m,
                                "R_minus_matched": rm_m,
                                "slope_matched_mean": slope_matched,
                                "slope_per_seed": _mean_se(per_seed_slopes) if (all_pos and per_seed_slopes) else None,
                                "per_seed_values": per_seed_slopes if all_pos else None,
                                "n_positive_seeds": int(len(per_seed_slopes)),
                            }

                        # Zero-strain anisotropy Z_3(0)/Z_1(0) - 1
                        aniso_vals: list[float] = []
                        for sid in sids:
                            rec0 = by_seed[sid]["packings"][ptag]["+0.000"]["operators"][op_k][design][rn]["tot"]
                            if rec0["Z_1"] > 0.0 and rec0["Z_3"] > 0.0:
                                aniso_vals.append(float(rec0["Z_3"] / rec0["Z_1"] - 1.0))

                        reg_blk[rn] = {
                            "per_strain": per_strain,
                            "symmetric_slopes": slopes_out,
                            "zero_strain_anisotropy_Z3_over_Z1_minus_1": _mean_se(aniso_vals) if aniso_vals else None,
                        }
                    tw_blk[design] = reg_blk
                ops_blk[op_k] = tw_blk
            p_out["operators"] = ops_blk
            g_out[ptag] = p_out

        # Paired raw vs lloyd5d_32 slope & absolute Z comparison (K0_fixed, tot)
        paired_cmp: dict[str, Any] = {}
        for op_k in OPS:
            paired_cmp[op_k] = {}
            for design in ("AP5", "8-sign"):
                paired_cmp[op_k][design] = {}
                for s_mag in (0.025, 0.05):
                    kp, km = f"{+s_mag:+.3f}", f"{-s_mag:+.3f}"
                    diffs: list[float] = []
                    abs_err_raw: list[float] = []
                    abs_err_rel: list[float] = []
                    for sid in sids:
                        rr_p = by_seed[sid]["packings"]["raw"][kp]["operators"][op_k][design]["K0_fixed"]["tot"]["log_C3_over_C1"]
                        rr_m = by_seed[sid]["packings"]["raw"][km]["operators"][op_k][design]["K0_fixed"]["tot"]["log_C3_over_C1"]
                        rl_p = by_seed[sid]["packings"]["lloyd5d_32"][kp]["operators"][op_k][design]["K0_fixed"]["tot"]["log_C3_over_C1"]
                        rl_m = by_seed[sid]["packings"]["lloyd5d_32"][km]["operators"][op_k][design]["K0_fixed"]["tot"]["log_C3_over_C1"]
                        if None not in (rr_p, rr_m, rl_p, rl_m):
                            sr = (rr_p - rr_m) / (2.0 * s_mag)
                            sl = (rl_p - rl_m) / (2.0 * s_mag)
                            diffs.append(float(sl - sr))
                            abs_err_raw.append(abs(sr - 4.0))
                            abs_err_rel.append(abs(sl - 4.0))
                    paired_cmp[op_k][design][f"s={s_mag:.3f}"] = {
                        "slope_lloyd_minus_raw": _mean_se(diffs) if diffs else None,
                        "mean_abs_err_vs_4_raw": float(np.mean(abs_err_raw)) if abs_err_raw else None,
                        "mean_abs_err_vs_4_lloyd": float(np.mean(abs_err_rel)) if abs_err_rel else None,
                    }
        g_out["paired_lloyd_vs_raw_K0"] = paired_cmp
        summary["by_group"][gname] = g_out

    return summary


# ==============================================================================
# 6. STANDALONE VALIDATION & CLI DRIVER
# ==============================================================================


def validate_results_doc(doc: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if doc.get("probe_version") != PROBE58H_VERSION:
        errors.append("probe_version mismatch")
    payload = doc.get("payload")
    if not isinstance(payload, dict):
        return False, ["missing payload"]
    calc_sha = hashlib.sha256(_canonical_json_bytes(payload)).hexdigest()
    if calc_sha != doc.get("payload_sha256"):
        errors.append("payload_sha256 mismatch")
    cont = payload.get("continuum_reference", {})
    if cont.get("max_log_ratio_err", 1.0) > 1e-12:
        errors.append("continuum log ratio check failed")
    if cont.get("max_rel_diff_vs_gpt_pro_table", 1.0) > 1e-6:
        errors.append("continuum table mismatch vs GPT Pro reference")
    ctrl = payload.get("controls", {})
    if not ctrl.get("passed"):
        errors.append("gauge/symmetry controls failed")
    if ctrl.get("pure_gauge_max_abs_Z", 1.0) >= 1e-9:
        errors.append("pure gauge null exceeded threshold")
    if ctrl.get("broken_midpoint_min_abs_Z_K0_sector", 0.0) <= 1e-6:
        errors.append("broken midpoint control failed to trigger")
    if ctrl.get("broken_over_pure_ratio", 0.0) <= 1e4:
        errors.append("broken-over-pure gauge separation below 1e4")
    gdiag = payload.get("ensemble_summary", {}).get("geometry_diagnostics", {})
    if gdiag.get("archived_pol4_total_faces") != 25608:
        errors.append(f"archived Pol4 total faces mismatch: {gdiag.get('archived_pol4_total_faces')}")
    if len(payload.get("seeds", [])) != len(ALL_SEEDS):
        errors.append("unexpected seed count")
    return len(errors) == 0, errors


def run_pilot(
    workers: int,
    out_json: pathlib.Path,
    checkpoint_dir: pathlib.Path | None = None,
) -> dict[str, Any]:
    t_start = time.monotonic()
    cont_ref = compute_continuum_haa_reference()

    if checkpoint_dir is not None:
        checkpoint_dir.mkdir(parents=True, exist_ok=True)

    seed_res_by_id: dict[str, dict[str, Any]] = {}
    todo_seeds: list[str] = []
    for sid in ALL_SEEDS:
        if checkpoint_dir is not None:
            ck_path = checkpoint_dir / f"{sid}.json"
            if ck_path.is_file():
                seed_res_by_id[sid] = json.loads(ck_path.read_text(encoding="utf-8"))
                continue
        todo_seeds.append(sid)

    if todo_seeds:
        with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, int(workers))) as ex:
            fut_map = {ex.submit(_evaluate_one_seed, sid): sid for sid in todo_seeds}
            for fut in concurrent.futures.as_completed(fut_map):
                sid = fut_map[fut]
                rec = fut.result()
                seed_res_by_id[sid] = rec
                if checkpoint_dir is not None:
                    (checkpoint_dir / f"{sid}.json").write_text(
                        json.dumps(rec, sort_keys=True, allow_nan=False), encoding="utf-8"
                    )

    seed_records = [seed_res_by_id[sid] for sid in ALL_SEEDS]

    # Run mandatory pure-gauge, broken-midpoint, and evenness controls on archived s0 (raw & lloyd32)
    Ls_0 = (L_BOX, L_BOX, L_BOX, L_BOX, L_BOX)
    pts_s0_raw = eng.det_uniform_5d(ARCHIVED_SEEDS[0], N_SITES, Ls_0)
    pts_s0_rel = np.asarray(seed_res_by_id[ARCHIVED_SEEDS[0]]["_pts_rel_cache"], dtype=np.float64)
    controls = run_gauge_and_symmetry_controls(pts_s0_raw, pts_s0_rel, Ls_0)

    ens_summary = aggregate_pilot_results(seed_records, cont_ref)

    # Strip non-deterministic wall_seconds and temporary point cache from canonical payload
    telemetry = {
        "total_wall_seconds": float(time.monotonic() - t_start),
        "workers": int(workers),
        "seed_wall_seconds": {r["seed_id"]: float(r["wall_seconds"]) for r in seed_records},
    }
    clean_seeds = [{k: v for k, v in r.items() if k not in ("wall_seconds", "_pts_rel_cache")} for r in seed_records]

    payload = {
        "probe_version": PROBE58H_VERSION,
        "engine_version": eng.OPTICS_ENGINE_VERSION,
        "engine_script_sha256": _sha256_file(HERE / "probe58_optics_engine.py"),
        "pilot_script_sha256": _sha256_file(pathlib.Path(__file__).resolve()),
        "frozen_law": {
            "L": L_BOX, "N": N_SITES, "m": M_VAL, "a_cut": A_CUT,
            "ell_W": ELL_W, "r_W": R_W,
            "h_primary": H_PRIMARY, "h_check": H_CHECK,
            "lloyd_steps": LLOYD_STEPS,
            "strains": list(STRAINS),
            "operators": list(OPS),
            "primary_exploratory_operator": "VR2",
            "historical_control_operator": "V3A",
            "diagnostic_operator": "VQ50",
            "archived_seeds": list(ARCHIVED_SEEDS),
            "fresh_seeds": list(FRESH_SEEDS),
        },
        "continuum_reference": cont_ref,
        "controls": controls,
        "ensemble_summary": ens_summary,
        "seeds": clean_seeds,
    }
    payload_sha256 = hashlib.sha256(_canonical_json_bytes(payload)).hexdigest()
    doc = {
        "probe_version": PROBE58H_VERSION,
        "payload_sha256": payload_sha256,
        "telemetry": telemetry,
        "payload": payload,
    }
    ok, errs = validate_results_doc(doc)
    if not ok:
        raise ArithmeticError(f"Self-validation failed: {errs}")
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return doc


def _print_summary(doc: dict[str, Any]) -> None:
    p = doc["payload"]
    c = p["continuum_reference"]
    ctrl = p["controls"]
    gd = p["ensemble_summary"]["geometry_diagnostics"]
    print(f"PROBE58H_VERSION={p['probe_version']} ENGINE={p['engine_version']} PAYLOAD_SHA256={doc['payload_sha256']}")
    print(
        f"CONTINUUM_AUDIT: k0_deriv_err={c['k0_deriv_fd_rel_err']:.2e} "
        f"trunc_10v12={c['max_trunc_rel_10_vs_12']:.2e} "
        f"log_rat_err={c['max_log_ratio_err']:.2e} "
        f"vs_gpt_table={c['max_rel_diff_vs_gpt_pro_table']:.2e} "
        f"block_err={c['independent_fourier_block_check']['max_rel_err']:.2e}"
    )
    print(
        f"CONTROLS_AUDIT: passed={ctrl['passed']} "
        f"pure_gauge_max={ctrl['pure_gauge_max_abs_Z']:.2e} "
        f"broken_mid_min={ctrl['broken_midpoint_min_abs_Z_K0_sector']:.2e} "
        f"evenness_max={ctrl['gamma_evenness_max_abs_diff']:.2e}"
    )
    print(
        f"GEOMETRY_5D: pol4_faces={gd['archived_pol4_total_faces']} "
        f"pol4_raw_cv0={gd['archived_pol4_mean_raw_cv_ddof0']:.4f} "
        f"all8_cv0={gd['all8_mean_raw_cv_ddof0']:.4f}->{gd['all8_mean_lloyd32_cv_ddof0']:.4f} "
        f"Sk={gd['all8_mean_raw_lowest_shell_Sk']:.4f}->{gd['all8_mean_lloyd32_lowest_shell_Sk']:.5f} "
        f"dmin={gd['all8_mean_raw_min_dist']:.4f}->{gd['all8_mean_lloyd32_min_dist']:.4f}"
    )
    print("SUMMARY_K0_FIXED (target symmetric slope = 4.000000):")
    for gname in ("archived_4", "fresh_4", "all_8"):
        g = p["ensemble_summary"]["by_group"][gname]
        for ptag in ("raw", "lloyd5d_32"):
            fl05 = g[ptag]["face_flip_fraction_vs_s0"]["+0.050"]["mean"]
            for op_k in OPS:
                for design in ("AP5", "8-sign"):
                    blk = g[ptag]["operators"][op_k][design]["K0_fixed"]
                    sl025 = blk["symmetric_slopes"]["s=0.025"]["slope_matched_mean"]
                    sl050 = blk["symmetric_slopes"]["s=0.050"]["slope_matched_mean"]
                    ps050 = blk["symmetric_slopes"]["s=0.050"]["slope_per_seed"]
                    z1_0 = blk["per_strain"]["+0.000"]["tot"]["Z_1_over_continuum"]
                    z3_0 = blk["per_strain"]["+0.000"]["tot"]["Z_3_over_continuum"]
                    z1_p = blk["per_strain"]["+0.050"]["tot"]["Z_1"]["mean"]
                    z3_p = blk["per_strain"]["+0.050"]["tot"]["Z_3"]["mean"]
                    st_e = max(blk["per_strain"][k]["tot"]["max_step_rel_diff"] for k in ("+0.000", "+0.050", "-0.050"))
                    sl025_s = "None" if sl025 is None else f"{sl025:+.4f}"
                    sl050_s = "None" if sl050 is None else f"{sl050:+.4f}"
                    ps_s = "None" if ps050 is None else f"{ps050['mean']:+.4f}+/-{ps050['se']:.4f}"
                    print(
                        f"  {gname:10s} {ptag:10s} {op_k:4s} {design:6s} | "
                        f"slope(.025/.050)={sl025_s}/{sl050_s} per_seed(.050)={ps_s} | "
                        f"Z0/cont=({z1_0:.3f},{z3_0:.3f}) Z(+.05)=({z1_p:.6f},{z3_p:.6f}) "
                        f"step_err={st_e:.2e} flip05={fl05:.4f}"
                    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 58H Local hAA Strained-Voronoi Pilot")
    parser.add_argument("--workers", type=int, default=8, help="Parallel worker processes (default: 8)")
    parser.add_argument(
        "--out-json",
        type=pathlib.Path,
        default=pathlib.Path("research/substructure_gates/results/probe58h_voronoi_haa_strain_pilot_results.json"),
    )
    parser.add_argument("--checkpoint-dir", type=pathlib.Path, default=None)
    parser.add_argument("--validate-only", type=pathlib.Path, default=None)
    args = parser.parse_args(argv)
    if args.validate_only is not None:
        doc = json.loads(args.validate_only.read_text(encoding="utf-8"))
        ok, errs = validate_results_doc(doc)
        print(json.dumps({"valid": ok, "errors": errs}, indent=2))
        return 0 if ok else 1
    doc = run_pilot(workers=args.workers, out_json=args.out_json, checkpoint_dir=args.checkpoint_dir)
    _print_summary(doc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
