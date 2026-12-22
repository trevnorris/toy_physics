#!/usr/bin/env python3
"""Tier-1 Sprint 11N: Neutral UV Stress, Reflection Positivity, Anisotropic-Cutoff
Analysis, and 3+1D / 4+1D Slicing & Newtonian Refinement.

Zero Monte Carlo. Zero AST assert statements. Runs locally via s11c_guarded_run.py.

Gates:
  Gate 1 — Independent Verification of GPT Pro's Sprint 11 UV & Reflection Findings:
    1A. Exact 4+1D continuum SmoothK0 reflection-positivity obstruction (TT_Reflection):
        8x8 Clifford + 8-scalar stress weights, heat/spectral cross-checks, negative
        2x2 positive-time reflection determinant (-1/9 small-eps limit) vs positive
        bare Hamiltonian, Bessel cut negativity band (5.1356 < Z < 8.4172), and
        Cauchy-Schwarz moment violation mu_2 mu_4 / mu_3^2 < 1 for 2am > 3.3117.
    1B. Paired SmoothK0 vs Unfiltered AP (L_tau=8) vs Unfiltered Vacuum (L_tau=inf)
        TT stress on 3+1D (N=64, 216, 512) and 4+1D (N=96, 192, 320 x 2 seeds):
        direct Lehmann particle-hole + scalar transition weights, 4-time Gram
        positivity, spatial contact decomposition (C_i fraction), 513-bin uniform
        m >= 0 mass-envelope upper bound, and simplex-complement restoration bound.

  Gate 2 — Anisotropic Spatial-Only Cutoff Diagnosis & Reflection-Positive UV Routes:
    2A. Exact continuum Lorentz-invariant Dirac + scalar benchmark with continuous
        time and fixed-mode-count spatial cutoff (lambda <= Lambda^2): proves exact
        T_tau / S_x = 1/d (1/3 in 3+1D, 1/4 in 4+1D) on leading Lambda^{d-1} UV
        divergences, 3/4 on 4+1D m^2 Lambda, heavy-mass contact S_x -> N/(2 V m)
        from continuum Lichnerowicz R/4, AND exact 1.000000 Lorentz invariance on
        UV-finite IR pieces (m^2 log m in 3+1D, m^3 in 4+1D).
    2B. Decisive ZERO-SmoothK0 UV-Subtracted IR Lorentz Test on Moving-Image P1:
        tests 2-mass and 3-mass (1, -2, 1) subtractions on unfiltered 3+1D
        (N=64->216->512) and 4+1D (N=96->192->320) Moving-Image P1, plus direct
        heavy-mass (m=50) contact measurement vs continuum Lichnerowicz N/(2 V).
    2C. Reflection-Positive UV Paths (Scoped Controls):
        (i)  Discrete-time Euclidean lattice controls separating (a) the infinite-time
             zero-temperature vacuum propagator-product kernel C_vac(n*dtau) including
             its exact squared lattice propagator residue h^2 / (4 sinh^2(h E_k))
             (verified by exact Fourier match to the infinite-time discrete-frequency
             loop quadrature and positive semidefinite OS reflection matrices, with
             strict positivity verified on the 4-time grid), and (b) the finite-L_tau
             AP propagator-product loop (exact axis-exchange T_tau/S_x = 1 at
             dtau = ell, drifting 1.07% to 0.9893 at the finest saved dtau/ell = 0.0625,
             explicitly non-reflection-positive at finite AP L_tau via the t = L_tau/2
             counterexample, and omitting metric curvature contacts).
        (ii) Positive-norm 3-family Sakharov-Visser non-minimal scalar + Dirac
             multiplet algebra cancelling the matched vacuum-energy (Lambda^5,
             m^2 Lambda^3) and Einstein-Hilbert (Lambda^3 R, m^2 Lambda R) UV
             divergences while retaining positive UV-finite M_5^3 > 0 with zero
             ghosts (explicitly noting that 5D linear-divergent curvature-squared
             Lambda a_2 invariants remain uncancelled and that the non-minimal xi
             coupling requires a covariant microscopic realization).

  Gate 3 — Compressed Lapse, Spin Curl, 4+1D Verification & 3+1D Continuum Refinement:
    3A. Independent verification of two-lapse spin curl (Normal_Bracket) in 3+1D
        (N=64->216->512) and 4+1D (N=96->192->320) plus 1D Image_CAR locality control.
    3B. Independent verification of 4+1D (N=96->192->320, L=[8,3,3,3], L_tau=3)
        Tilt_Second, Static_Lapse (endpoint & centroid), Bare_Gravity (symmetric &
        filled + linear-vs-log tadpole), and full 8n FD cross-check at N=48.
    3C. Decisive 3+1D Joint Continuum Refinement (N=64->216->512, L=[8,4,4], L_tau=4,
        all 3 transverse axes equal length 4) of Tilt_Second, Static_Lapse (endpoint
        & centroid), and Bare_Gravity + flat-space tadpole scaling, with direct full
        8n FD cross-check at N=64.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Callable

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np
import scipy.linalg as la
from scipy import sparse as sp
from scipy.integrate import quad
from scipy.special import jn_zeros, jv, kv

from research.substructure_gates.tier1 import s10n_lorentz_and_comoving_continuum as s10n

s9n = s10n.s9n
s8n = s10n.s8n
s7n = s10n.s7n
GAM5 = s10n.GAM5


def _herm(x: np.ndarray) -> np.ndarray:
    return 0.5 * (x + x.conj().T)


def _abs2(x: np.ndarray) -> np.ndarray:
    return x.real * x.real + x.imag * x.imag


def _tr_diag(x: np.ndarray) -> np.ndarray:
    return np.diagonal(x).real


def _compress_spin(x: np.ndarray, n: int) -> np.ndarray:
    return x.reshape(n, 4, n, 4).sum(axis=(1, 3)) / 4.0


def _diag_spin(x: np.ndarray, n: int) -> np.ndarray:
    return x.reshape(n, 4).mean(axis=1)


# ==============================================================================
# General D-dimensional All-AP Matched Finite-Torus Continuum (T_tor, C_tor)
# ==============================================================================
def continuum_all_ap_torus_nd(
    D: int,
    L0: float,
    L_perp: float,
    m_val: float,
    a_cut: float,
    q_mult: int = 1,
    tail: float = 44.0,
) -> dict[str, float]:
    """Exact finite-torus continuum (T_tor, C_tor) in D = 4 or 5 Euclidean dimensions
    with ALL axes antiperiodic (twist pi), L_0 along wave axis 0 and (D-1) equal
    transverse axes of length L_perp. Verified by direct raw 2nd-derivative identity.
    """
    q = 2.0 * math.pi * float(q_mult) / float(L0)
    # Longitudinal AP: k_0 = (2 n + 1) * pi / L_0
    n0 = int(math.ceil(tail * L0 / (4.0 * math.pi * a_cut))) + q_mult + 3
    p = (math.pi / float(L0)) * (2.0 * np.arange(-n0, n0, dtype=np.float64) + 1.0)[None, :]

    n_t = int(math.ceil(tail * L_perp / (4.0 * math.pi * a_cut))) + 2
    j = np.arange(n_t + 1, dtype=np.int64)
    single = np.bincount(j * (j + 1) // 2)
    counts = np.ones(1, dtype=np.int64)
    for _ in range(D - 1):
        counts = np.convolve(counts, single)
    k_idx = np.flatnonzero(counts)
    t2 = (float(D - 1) + 8.0 * k_idx[:, None].astype(np.float64)) * ((math.pi / L_perp) ** 2)
    # 2^(D-1) transverse sign flips, weight 1 on longitudinal AP axis
    w = counts[k_idx, None].astype(np.float64) * (2.0 ** (D - 1)) / (L0 * (L_perp ** (D - 1)))

    x = (m_val * m_val) + (p * p) + t2
    dy = q * (2.0 * p + q)
    y = x + dy
    mask = np.abs(dy) < 1e-12
    f0 = s10n._fp_k0(x, a_cut)
    h = np.where(mask, s10n._fpp_k0(x, a_cut), (s10n._fp_k0(y, a_cut) - f0) / np.where(mask, 1.0, dy))

    tt = float(np.sum(w * h * t2) / float(D - 1))
    mr = float(-0.5 * np.sum(w * f0))
    hh = float(np.sum(w * h))
    cf = float(((2 * D - 3) * tt - (D - 1) * mr + 0.25 * (D - 1) * q * q * hh) / float(D - 2))

    # Independent direct raw 2nd-derivative cross-check
    vs = -(p * (p + q) + t2) - 0.25 * float(D) * q * q
    r_s = 0.25 * float(D - 1) * q * q
    d2 = float(np.sum(w * (
        -0.25 * float(D * D - 1) * q * q * f0
        + 2.0 * h * (2.0 * vs * r_s + r_s * r_s + 0.25 * q * q * t2)
    )))
    cf_direct = float(-2.0 * d2 / (float((D - 1) * (D - 2)) * q * q))
    id_rel_err = abs(cf - cf_direct) / max(abs(cf), 1e-18)
    if id_rel_err > 1e-10:
        raise RuntimeError(f"All-AP torus conformal identity failed for D={D}: {id_rel_err}")

    # General-D Newtonian Hessian:
    # H_tor = (D-2)/(2(D-1)) * [[T - C, T + (D-2)C], [T + (D-2)C, T - (D-2)^2 C]]
    pref = float(D - 2) / float(2 * (D - 1))
    h_pp = pref * (tt - cf)
    h_ps = pref * (tt + float(D - 2) * cf)
    h_ss = pref * (tt - float((D - 2) ** 2) * cf)
    gamma_d = float(-h_ps / h_ss)

    return {
        "D": D,
        "T_tor": tt,
        "C_tor": cf,
        "M_R_tor": mr,
        "H_pp": h_pp,
        "H_ps": h_ps,
        "H_ss": h_ss,
        "gamma_tor": gamma_d,
        "conformal_identity_rel_err": id_rel_err,
    }


# ==============================================================================
# 3D & 4D P1 + Edge-Closed Scalar Assembly (with Spin(3) Rodrigues & Spin(4) GL2)
# ==============================================================================
_G3 = GAM5[:3]
_PAIRS3 = [(0, 1), (0, 2), (1, 2)]
_SIG3 = np.stack([0.25 * (_G3[a] @ _G3[b] - _G3[b] @ _G3[a]) for a, b in _PAIRS3], axis=0)


def _gl2_3d_spin(om_fn: Callable, x0: np.ndarray, x1: np.ndarray, n_sub: int = 2) -> np.ndarray:
    dx = x1 - x0
    m_cnt = len(dx)
    h = 1.0 / float(n_sub)
    u = np.broadcast_to(np.eye(4, dtype=np.complex128), (m_cnt, 4, 4)).copy()
    c1, c2 = 0.5 - 0.5 / math.sqrt(3.0), 0.5 + 0.5 / math.sqrt(3.0)
    i4 = np.eye(4, dtype=np.complex128)[None, :, :]
    for k_s in range(n_sub):
        t1, t2 = (k_s + c1) * h, (k_s + c2) * h
        w1 = np.einsum("miab,mi->mab", om_fn(x0 + t1 * dx), dx)
        w2 = np.einsum("miab,mi->mab", om_fn(x0 + t2 * dx), dx)
        o1 = -h * np.einsum("mp,pij->mij", np.stack([w1[:, a, b] for a, b in _PAIRS3], axis=-1), _SIG3)
        o2 = -h * np.einsum("mp,pij->mij", np.stack([w2[:, a, b] for a, b in _PAIRS3], axis=-1), _SIG3)
        om = 0.5 * (o1 + o2) + (math.sqrt(3.0) / 12.0) * (o2 @ o1 - o1 @ o2)
        th2 = np.maximum(-0.25 * np.trace(om @ om, axis1=1, axis2=2).real, 0.0)
        th = np.sqrt(th2)
        small = th < 1e-7
        sc = np.where(small, 1.0 - th2 / 6.0, np.sin(th) / np.where(small, 1.0, th))
        u = (np.cos(th)[:, None, None] * i4 + sc[:, None, None] * om) @ u
    return u


def assemble_p1_and_scalars_nd(
    mesh: dict[str, Any],
    edge_info: dict[str, Any],
    einv_fn: Callable,
    sqrtg_fn: Callable,
    om_fn: Callable | None,
    n_sub: int = 2,
) -> dict[str, Any]:
    """Assemble lifted P1 Dirac X and edge-closed scalar Y_edge for d = 3 or d = 4."""
    d = int(mesh["d"])
    if d == 4:
        return s9n.assemble_p1_and_scalars(mesh, edge_info, einv_fn, sqrtg_fn, om_fn, n_sub=n_sub)
    if d != 3:
        raise ValueError(f"Unsupported spatial dim d={d}")
    s_i = mesh["sids"]
    v = mesh["vols0"] * sqrtg_fn(mesh["cents"])
    n_m = int(mesh["n_sites"])
    v_site = np.bincount(s_i.ravel(), weights=np.repeat(v / 4.0, 4), minlength=n_m)
    lf = np.einsum("mku,mau->mak", einv_fn(mesh["cents"]), mesh["dlam"])
    if om_fn is None:
        u_v = np.broadcast_to(np.eye(4, dtype=np.complex128), (len(v), 4, 4, 4))
        e_edge = np.broadcast_to(np.eye(4, dtype=np.complex128), (edge_info["n_lifted"], 4, 4))
    else:
        u_v = _gl2_3d_spin(om_fn, mesh["x0_v2c"], mesh["x1_v2c"], n_sub=n_sub).reshape(-1, 4, 4, 4)
        e_edge = _gl2_3d_spin(
            om_fn,
            mesh["coords"][edge_info["rows"], edge_info["a0"]],
            mesh["coords"][edge_info["rows"], edge_info["b0"]],
            n_sub=n_sub,
        )
    a_blk = np.einsum("mak,krc->marc", lf, _G3) @ u_v
    f_e = np.zeros((edge_info["n_lifted"], 4, 4), dtype=np.complex128)
    b_e = np.zeros(edge_info["n_lifted"], dtype=np.float64)
    for k_p, (aa, bb) in enumerate(zip(edge_info["a_idx"], edge_info["b_idx"])):
        idx = edge_info["inv"][k_p::edge_info["n_pairs"]]
        np.add.at(f_e, idx, v[:, None, None] * (np.swapaxes(a_blk[:, aa].conj(), 1, 2) @ a_blk[:, bb]))
        np.add.at(b_e, idx, v * np.sum(lf[:, aa] * lf[:, bb], axis=1))
    diag = np.zeros(n_m, dtype=np.float64)
    for aa in range(4):
        np.add.at(diag, s_i[:, aa], v * np.sum(lf[:, aa] ** 2, axis=1))
    cl = np.einsum("eij,eji->e", f_e, e_edge) / 4.0
    return {
        "n": n_m,
        "V": v_site,
        "ei": edge_info["ei"],
        "ej": edge_info["ej"],
        "et": edge_info["et"],
        "F_e": f_e,
        "B_e": b_e,
        "C_edge": cl.real,
        "C_unclosed": (np.einsum("eii->e", f_e) / 4.0).real,
        "diag_orig": diag,
        "max_imag_closed": float(np.max(np.abs(cl.imag))),
    }


# ==============================================================================
# Gate 1A: Exact 4+1D Continuum SmoothK0 Reflection-Positivity Obstruction
# ==============================================================================
def run_gate1a_tt_reflection() -> dict[str, Any]:
    pi = math.pi
    m_val = 0.8

    def integ(fn: Callable[[float], float], lo: float, hi: float) -> float:
        return float(quad(fn, lo, hi, epsabs=2e-13, epsrel=5e-12, limit=250)[0])

    # 1. Direct 8x8 Clifford + 8 real-scalar positive transition weights
    i2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.diag([1.0, -1.0]).astype(np.complex128)
    alphas = np.array([np.kron(sx, np.kron(j, i2)) for j in (sx, sy, sz)] + [np.kron(sy, np.eye(4))])
    beta_d = np.kron(sz, np.eye(4))
    id8 = np.eye(8, dtype=np.complex128)
    rng = np.random.default_rng(11079)
    max_sum_err = 0.0
    min_wf, min_wb = float("inf"), float("inf")
    e_tt = np.diag([1.0, -1.0, 0.0, 0.0])
    for p_vec in rng.normal(size=(32, 4)):
        k_vec = e_tt @ p_vec
        en = math.sqrt(m_val * m_val + float(p_vec @ p_vec))
        h_d = m_val * beta_d + np.einsum("i,ijk->jk", p_vec, alphas)
        p_plus = 0.5 * (id8 + h_d / en)
        v_op = -0.5 * np.einsum("i,ijk->jk", k_vec, alphas)
        wf = float(np.trace(p_plus @ v_op @ (id8 - p_plus) @ v_op).real)
        wb = float((p_vec @ k_vec) ** 2 / (en * en))
        min_wf = min(min_wf, wf)
        min_wb = min(min_wb, wb)
        max_sum_err = max(max_sum_err, abs(wf + wb - float(k_vec @ k_vec)))
    if min_wf <= 0.0 or min_wb <= 0.0 or max_sum_err > 1e-13:
        raise RuntimeError(f"Clifford stress check failed: {min_wf}, {min_wb}, {max_sum_err}")

    def t5_bessel(q_v: float, a_v: float) -> float:
        return integ(
            lambda u: 2.0 * (math.sqrt(m_val * m_val + u * (1.0 - u) * q_v * q_v) / a_v) ** 1.5
            * float(kv(1.5, 2.0 * a_v * math.sqrt(m_val * m_val + u * (1.0 - u) * q_v * q_v)))
            / ((4.0 * pi) ** 2.5),
            0.0, 1.0,
        )

    def t5_exp(q_v: float, a_v: float) -> float:
        def integrand(u: float) -> float:
            z = 2.0 * a_v * math.sqrt(m_val * m_val + u * (1.0 - u) * q_v * q_v)
            return (1.0 + z) * math.exp(-z)
        return integ(integrand, 0.0, 1.0) / (64.0 * pi * pi * (a_v ** 3))

    def c_closed(tau: float, a_v: float) -> float:
        r = math.hypot(a_v, tau)
        x = 2.0 * m_val * r
        return tau * math.exp(-x) * (x ** 3 + 6.0 * x * x + 15.0 * x + 15.0) / (128.0 * pi * pi * (r ** 7))

    def c_heat(tau: float, a_v: float) -> float:
        r = math.hypot(a_v, tau)
        return (
            2.0 * tau / ((4.0 * pi) ** 2.5 * (r ** 7))
            * integ(lambda u: (u ** 2.5) * math.exp(-u - (m_val * r) ** 2 / u), 0.0, math.inf)
        )

    def c_spectral(tau: float, a_v: float) -> float:
        zmax = 55.0 * a_v / tau
        n_zeros = int(math.ceil(zmax / pi)) + 1
        zeros = np.r_[0.0, jn_zeros(2, n_zeros)]
        fn = lambda y: (y ** 3) * float(jv(2, y)) * math.exp(-math.hypot(y, 2.0 * a_v * m_val) * tau / a_v)
        return sum(integ(fn, float(zl), float(zr)) for zl, zr in zip(zeros[:-1], zeros[1:])) / (
            128.0 * pi * pi * (a_v ** 6)
        )

    roots_j2 = jn_zeros(2, 2)
    rows = []
    for a_v in (0.6, 1.4, 2.4, 3.2):
        # Cross-check T5(q)
        max_t_err = max(abs(t5_bessel(qv, a_v) - t5_exp(qv, a_v)) / max(abs(t5_exp(qv, a_v)), 1e-30)
                        for qv in (0.0, pi / 4.0, pi / 2.0))
        eps = 0.1 * a_v
        c_reg = [c_closed(k * eps, a_v) for k in (2.0, 3.0, 4.0)]
        c_phys = [c_closed(k * eps, 0.0) for k in (2.0, 3.0, 4.0)]
        det_reg = c_reg[0] * c_reg[2] / (c_reg[1] ** 2) - 1.0
        det_phys = c_phys[0] * c_phys[2] / (c_phys[1] ** 2) - 1.0
        # Independent radial Hamiltonian check at t = 3 eps
        t3 = 3.0 * eps
        c_ham = integ(lambda p: (p ** 5) * math.exp(-2.0 * t3 * math.hypot(p, m_val)), 0.0, math.inf) / (16.0 * pi * pi)
        err_ham = abs(c_ham / c_phys[1] - 1.0)
        err_heat = max(abs(c_closed(k * eps, a_v) / c_heat(k * eps, a_v) - 1.0) for k in (2.0, 3.0, 4.0))
        err_spec = max(abs(c_closed(k * eps, a_v) / c_spectral(k * eps, a_v) - 1.0) for k in (2.0, 3.0, 4.0))
        if max(max_t_err, err_ham, err_heat, err_spec) > 1e-8:
            raise RuntimeError(f"TT_Reflection cross-check failed at a={a_v}: {max_t_err}, {err_ham}, {err_heat}, {err_spec}")

        # Low-frequency Cauchy-Schwarz moment ratio mu_2 mu_4 / mu_3^2
        x_val = 2.0 * a_v * m_val
        def mu_k(k_ord: int) -> float:
            return (
                2.0 * ((a_v / m_val) ** (k_ord - 1.5)) * math.factorial(k_ord)
                * float(kv(k_ord - 1.5, x_val))
                / (math.factorial(2 * k_ord + 1) * ((4.0 * pi) ** 2.5))
            )
        mom_num = mu_k(2) * mu_k(4) / (mu_k(3) ** 2)
        mom_ana = (7.0 / 9.0) * (x_val * x_val + 3.0 * x_val + 3.0) / ((x_val + 1.0) ** 2)
        if abs(mom_num - mom_ana) > 1e-12:
            raise RuntimeError(f"Moment formula mismatch: {mom_num} vs {mom_ana}")

        neg_band = [float(math.hypot(2.0 * m_val, float(r) / a_v)) for r in roots_j2]
        rows.append({
            "a": a_v,
            "eps": eps,
            "T5_q_pi4": t5_exp(pi / 4.0, a_v),
            "norm_det_SmoothK0": det_reg,
            "norm_det_bare_Hamiltonian": det_phys,
            "first_negative_energy_band": neg_band,
            "moment_ratio_mu2_mu4_over_mu3sq": mom_num,
            "moment_positivity_violated": bool(mom_num < 1.0),
            "max_cross_check_rel_err": max(max_t_err, err_ham, err_heat, err_spec),
        })

    return {
        "m": m_val,
        "clifford_min_WF": min_wf,
        "clifford_min_WB": min_wb,
        "clifford_max_sum_err": max_sum_err,
        "j2_first_two_zeros": [float(roots_j2[0]), float(roots_j2[1])],
        "moment_critical_2am": float((3.0 + math.sqrt(105.0)) / 4.0),
        "rows": rows,
    }


# ==============================================================================
# Gate 1B & Gate 2B: Unfiltered vs SmoothK0 TT, Mass Envelope, Complement,
#                    AND Zero-SmoothK0 UV-Subtracted IR Lorentz Check!
# ==============================================================================
def _eval_unfiltered_tt_pair(
    lam: np.ndarray,
    proj: np.ndarray,
    parts: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    m_val: float,
    q: float,
    vol: float,
    l_tau: float = math.inf,
) -> dict[str, Any]:
    """Evaluate unfiltered Moving-Image P1 temporal T_tau and spatial S_x at mass m_val."""
    e = np.sqrt(lam + m_val * m_val)
    dx = lam[None, :] - lam[:, None]
    g = np.tanh(0.5 * e * l_tau) / e if math.isfinite(l_tau) else 1.0 / e
    if math.isfinite(l_tau):
        den = (q * q + (e[:, None] + e[None, :]) ** 2) * (q * q + (e[:, None] - e[None, :]) ** 2)
        h_mat = (g[:, None] * (q * q + dx) + g[None, :] * (q * q - dx)) / den
        w_mat = h_mat + (dx * h_mat - (g[:, None] - g[None, :])) / (q * q)
        t_val = float(2.0 / vol * np.sum(w_mat * proj / lam[:, None]))
    else:
        t_val = float(4.0 / vol * np.sum((proj / lam[:, None]) / (e[None, :] * ((e[:, None] + e[None, :]) ** 2 + q * q))))

    l_sp, c_diag, x_cross, y_tr, z_tl = parts
    if float(np.max(np.abs(lam - l_sp))) > 1e-8:
        raise RuntimeError("Spatial/temporal eigenvalue mismatch")
    d_sp = l_sp[None, :] - l_sp[:, None]
    u = np.sqrt(l_sp + m_val * m_val)
    if math.isfinite(l_tau):
        tk = np.tanh(0.5 * u * l_tau)
        g_sp = tk / u
        near = np.abs(d_sp) < 1e-9
        hh = (g_sp[:, None] - g_sp[None, :]) / np.where(near, 1.0, d_sp)
        ii, jj = np.where(near)
        der = tk / (2.0 * u ** 3) - l_tau * (1.0 - tk * tk) / (4.0 * u * u)
        hh[ii, jj] = 0.5 * (der[ii] + der[jj])
    else:
        g_sp = 1.0 / u
        hh = 1.0 / (u[:, None] * u[None, :] * (u[:, None] + u[None, :]))

    pieces = 4.0 * np.array([
        -float(g_sp @ c_diag),
        float(np.sum(hh * x_cross)),
        float(np.sum(hh * y_tr)),
        float(np.sum(hh * z_tl)),
    ]) / (vol * q * q)
    s_val = float(np.sum(pieces))
    return {
        "T_tau": t_val,
        "S_x": s_val,
        "ratio": float(t_val / s_val) if abs(s_val) > 1e-30 else float("nan"),
        "spatial_contact": float(pieces[0]),
        "spatial_cross": float(pieces[1]),
        "spatial_trace": float(pieces[2]),
        "spatial_traceless": float(pieces[3]),
        "contact_fraction": float(pieces[0] / s_val) if abs(s_val) > 1e-30 else float("nan"),
    }


def _direct_lehmann_tt(
    k_eig: np.ndarray, lam: np.ndarray, e_mat: np.ndarray, m_val: float, q: float, vol: float
) -> dict[str, float]:
    """Direct particle-hole + scalar transition weights W^F, W^B and 4-time Gram positivity."""
    w = np.sqrt(lam + m_val * m_val)
    c = np.sqrt(0.5 * (1.0 + m_val / w))
    s = np.sqrt(0.5 * (1.0 - m_val / w))
    d_sum = w[:, None] + w[None, :]
    g_d = GAM5[:len(e_mat)]
    ge = np.einsum("cb,cmk->bmk", e_mat, g_d)
    c_mat = -0.5 * np.einsum("abij,abkl->ijkl", k_eig, g_d[:, None] @ ge[None], optimize=True)
    f_mat = c_mat / np.sqrt(lam[:, None, None, None])
    a_amp = (c[:, None] * c[None, :])[:, :, None, None] * f_mat.transpose(1, 0, 3, 2).conj()
    a_amp -= (s[:, None] * s[None, :])[:, :, None, None] * f_mat
    wf = np.sum(_abs2(a_amp), axis=(2, 3))
    y_mat = -np.einsum("abij,ab->ij", k_eig, e_mat)
    wb = _abs2(y_mat) / (w[:, None] * w[None, :])
    sym_err = float(np.max(np.abs(0.25 * c_mat.trace(axis1=2, axis2=3) + 0.25 * c_mat.trace(axis1=2, axis2=3).T.conj() - y_mat)))
    if sym_err > 1e-9:
        raise RuntimeError(f"Lehmann scalar symmetry mismatch: {sym_err}")
    w_tot = wf + wb
    taus = np.array([0.05, 0.20, 0.60, 1.0])
    gram = np.array([[float(np.sum(w_tot * np.exp(-(ta + tb) * d_sum)) / vol) for ta in taus] for tb in taus])
    norm_gram = gram / np.sqrt(np.outer(np.diag(gram), np.diag(gram)))
    min_gram_eig = float(la.eigvalsh(norm_gram)[0])
    if min_gram_eig <= 0.0:
        raise RuntimeError(f"Bare Lehmann Gram matrix not positive: {min_gram_eig}")
    fac = 2.0 / (vol * d_sum * (d_sum * d_sum + q * q))
    t_f = float(np.sum(wf * fac))
    t_b = float(np.sum(wb * fac))
    proj, _ = s10n.moving_image_metrics(k_eig, e_mat)
    t_compact = float(4.0 / vol * np.sum((proj / lam[:, None]) / (w[None, :] * (d_sum * d_sum + q * q))))
    rel_err = abs((t_f + t_b) / t_compact - 1.0)
    if rel_err > 1e-11:
        raise RuntimeError(f"Lehmann compact formula mismatch: {rel_err}")
    return {
        "T_fermion": t_f,
        "T_boson": t_b,
        "T_total": t_f + t_b,
        "compact_rel_err": rel_err,
        "min_4time_gram_eig": min_gram_eig,
    }


def _mass_envelope_513(
    lam: np.ndarray, proj: np.ndarray, parts: tuple[np.ndarray, ...], q: float
) -> dict[str, float]:
    """513-bin algebraic endpoint enclosure over all m >= 0 on fixed finite matrices."""
    l_sp, c_diag, x_c, y_t, z_tl = parts
    l0 = min(float(l_sp[0]), float(lam[0]))
    a_w = proj / lam[:, None]
    signed = x_c + y_t + z_tl
    cp = np.maximum(-c_diag, 0.0)
    cn = np.minimum(-c_diag, 0.0)
    hp = np.maximum(signed, 0.0)
    hn = np.minimum(signed, 0.0)

    def bound(lo: float, hi: float) -> tuple[float, float]:
        emin = np.sqrt(l0 + lo * (lam - l0))
        t_hi = hi * float(np.sum(a_w / (emin[None, :] * ((emin[:, None] + emin[None, :]) ** 2 + lo * q * q))))
        e0 = np.sqrt(l0 + lo * (l_sp - l0))
        e1 = np.sqrt(l0 + hi * (l_sp - l0))
        den0 = e0[:, None] * e0[None, :] * (e0[:, None] + e0[None, :])
        den1 = e1[:, None] * e1[None, :] * (e1[:, None] + e1[None, :])
        s_lo = float(cp @ (1.0 / e1) + cn @ (1.0 / e0) + lo * np.sum(hp / den1) + hi * np.sum(hn / den0)) / (q * q)
        return t_hi, s_lo

    t_m0, s_m0 = bound(1.0, 1.0)
    _, heavy_pref = bound(0.0, 0.0)
    t_grid = np.r_[0.0, np.exp2(np.arange(-16 * 32, 1) / 32.0)]
    bins = np.array([bound(float(x), float(y)) for x, y in zip(t_grid[:-1], t_grid[1:])])
    min_s = float(np.min(bins[:, 1]))
    upper_ratio = float(np.max(bins[:, 0] / bins[:, 1])) if min_s > 0.0 else float("inf")
    return {
        "m0_ratio": float(t_m0 / s_m0),
        "heavy_contact_prefactor": float(heavy_pref),
        "scaled_min_spatial_513": min_s,
        "uniform_upper_T_over_S_513": upper_ratio,
    }


def continuum_spatial_only_exact(d: int, lam_cut: float, m_val: float) -> dict[str, float]:
    """Exact continuum free Dirac + scalar T_tau(0) and S_x(0) with continuous time
    and sharp fixed-mode-count spatial cutoff |p| <= lam_cut (full 8+8 copy convention,
    matching Lehmann_Gravity.py normalization identically).
    """
    pi2 = math.pi * math.pi
    r_cut = math.hypot(lam_cut, m_val)
    if d == 3:
        if m_val > 0.0:
            asinh_v = math.asinh(lam_cut / m_val)
            t_val = (
                lam_cut * r_cut / (24.0 * pi2)
                - (m_val * m_val / (8.0 * pi2)) * asinh_v
                + (m_val * m_val * lam_cut) / (12.0 * pi2 * r_cut)
            )
            s_val = (lam_cut * r_cut - (m_val * m_val) * asinh_v) / (8.0 * pi2)
        else:
            t_val = (lam_cut ** 2) / (24.0 * pi2)
            s_val = (lam_cut ** 2) / (8.0 * pi2)
        n_over_v = (lam_cut ** 3) / (6.0 * pi2)
    elif d == 4:
        if m_val > 0.0:
            # Cancellation-free algebraic identity with y = sqrt(1 + (Lambda/m)^2) - 1 = Lambda^2 / (m * (r + m))
            y = (lam_cut * lam_cut) / (m_val * (r_cut + m_val))
            t_val = ((m_val ** 4) * (y ** 3) * (4.0 + y)) / (192.0 * pi2 * r_cut)
            s_val = ((m_val ** 3) * (y ** 2) * (3.0 + y)) / (48.0 * pi2)
        else:
            t_val = (lam_cut ** 3) / (192.0 * pi2)
            s_val = (lam_cut ** 3) / (48.0 * pi2)
        n_over_v = (lam_cut ** 4) / (32.0 * pi2)
    else:
        raise ValueError(f"Unsupported d={d}")
    return {
        "d": d,
        "Lambda": lam_cut,
        "m": m_val,
        "T_tau": t_val,
        "S_x": s_val,
        "ratio": float(t_val / s_val) if abs(s_val) > 1e-30 else float("nan"),
        "N_over_V": n_over_v,
    }


def run_gate1b_and_gate2() -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    m_ref = 0.8
    # Build meshes once and cache for Gate 3 reuse!
    specs = [
        (3, 64, 7410000, [8.0, 4.0, 4.0], 3.2),
        (3, 216, 7410001, [8.0, 4.0, 4.0], 3.2),
        (3, 512, 7410002, [8.0, 4.0, 4.0], 3.2),
        (4, 96, 7310000, [8.0, 3.0, 3.0, 3.0], 1.4),
        (4, 192, 7310001, [8.0, 3.0, 3.0, 3.0], 2.4),
        (4, 320, 7310002, [8.0, 3.0, 3.0, 3.0], 3.5),
        (4, 320, 7310102, [8.0, 3.0, 3.0, 3.0], 3.5),
    ]
    mesh_cache: dict[tuple[int, int, int], dict[str, Any]] = {}
    g1b_rows = []
    g2b_rows = []

    for d, n_sites, seed, l_list, a_ref in specs:
        l_arr = np.array(l_list, dtype=np.float64)
        vol = float(np.prod(l_arr))
        ell = float((vol / float(n_sites)) ** (1.0 / float(d)))
        q = 2.0 * math.pi / float(l_arr[0])
        mesh = s10n.make_relaxed_nd_mesh(d, n_sites, l_arr, seed, n_lloyd=8)
        mesh_cache[(d, n_sites, seed)] = mesh
        tw = np.full(d, math.pi)
        lam, k_eig, _, _ = s10n.build_p1_gram_tensor_nd(mesh, tw)
        e_mat, _ = s10n.make_tt_plane_matrices_nd(d, (1, 2))
        proj, b_vec = s10n.moving_image_metrics(k_eig, e_mat)
        parts = s10n.spatial_edge_tt_infinitesimal_nd(mesh, e_mat, q, tw)

        # Gate 1B: Paired SmoothK0 vs Unfiltered AP (L_tau=8) vs Unfiltered Vacuum
        w_sk0 = s10n.temporal_wsum_matrix(np.r_[0.0, lam], a_ref, m_ref, 8.0)
        t_sk0 = float(s10n.eval_moving_image_temporal_tt(lam, k_eig, e_mat, w_sk0, vol * 8.0)["projected"])
        s_sk0 = float(s10n.eval_spatial_edge_tt_from_parts(parts, a_ref, m_ref, q, vol, 8.0))
        unf_ap = _eval_unfiltered_tt_pair(lam, proj, parts, m_ref, q, vol, l_tau=8.0)
        unf_vac = _eval_unfiltered_tt_pair(lam, proj, parts, m_ref, q, vol, l_tau=math.inf)

        # Direct Lehmann on all except N=320 (4D 320^2*16 is fine too, takes ~0.4 s!)
        leh = _direct_lehmann_tt(k_eig, lam, e_mat, m_ref, q, vol)
        env = _mass_envelope_513(lam, proj, parts, q)

        # Simplex complement restoration bound
        e_en = np.sqrt(lam + m_ref * m_ref)
        res_comp = b_vec - np.sum(proj / lam[:, None], axis=0)
        if float(np.min(res_comp)) < -1e-10:
            raise RuntimeError(f"Negative complement residual: {np.min(res_comp)}")

        def t_extra(m_comp: float) -> float:
            return float(4.0 / vol * np.sum(
                res_comp * (e_en + m_comp) / (e_en * (e_en + m_ref) * ((e_en + m_comp) ** 2 + q * q))
            ))

        t_comp_m = t_extra(m_ref)
        t_comp_0 = t_extra(0.0)

        g1b_rows.append({
            "d": d,
            "n_sites": n_sites,
            "seed": seed,
            "ell": ell,
            "SmoothK0_a": a_ref,
            "SmoothK0_T": t_sk0,
            "SmoothK0_S": s_sk0,
            "SmoothK0_ratio": float(t_sk0 / s_sk0),
            "unfiltered_AP_L8": unf_ap,
            "unfiltered_vacuum": unf_vac,
            "T_vac_times_ell_dm1": float(unf_vac["T_tau"] * (ell ** (d - 1))),
            "S_vac_times_ell_dm1": float(unf_vac["S_x"] * (ell ** (d - 1))),
            "lehmann_direct": leh,
            "mass_envelope_513": env,
            "complement_restoration": {
                "T_extra_M_eq_m": t_comp_m,
                "T_extra_M_to_0": t_comp_0,
                "ratio_full_M_eq_m": float((unf_vac["T_tau"] + t_comp_m) / unf_vac["S_x"]),
                "ratio_max_M_to_0": float((unf_vac["T_tau"] + t_comp_0) / unf_vac["S_x"]),
            },
        })

        # Gate 2B: ZERO-SmoothK0 UV-Subtracted IR Lorentz Test & Heavy-Mass Lichnerowicz Check!
        # Effective matched spherical cutoff Lambda_eff from mode density N/V
        lam_eff = float(((6.0 * math.pi * math.pi * n_sites / vol) ** (1.0 / 3.0)) if d == 3
                        else ((32.0 * math.pi * math.pi * n_sites / vol) ** 0.25))
        cont_m0 = continuum_spatial_only_exact(d, lam_eff, 0.0)
        cont_mref = continuum_spatial_only_exact(d, lam_eff, m_ref)

        # 2-mass subtraction (cancels leading Lambda^{d-1}): m1=0.4, m2=0.8 AND m1=0.5, m2=1.0
        p_m04 = _eval_unfiltered_tt_pair(lam, proj, parts, 0.4, q, vol)
        p_m08 = unf_vac
        p_m05 = _eval_unfiltered_tt_pair(lam, proj, parts, 0.5, q, vol)
        p_m10 = _eval_unfiltered_tt_pair(lam, proj, parts, 1.0, q, vol)
        dt_2m_a = p_m04["T_tau"] - p_m08["T_tau"]
        ds_2m_a = p_m04["S_x"] - p_m08["S_x"]
        dt_2m_b = p_m05["T_tau"] - p_m10["T_tau"]
        ds_2m_b = p_m05["S_x"] - p_m10["S_x"]

        # 3-mass PV subtraction c = (1, -2, 1) at m^2 = (1, 2, 3) * m0^2:
        # cancels BOTH Lambda^{d-1} AND m^2 Lambda^{d-3} (and m^2 ambiguity in 3D)!
        pv_results = {}
        for m0 in (0.6, 0.8, 1.0):
            ms = [m0, m0 * math.sqrt(2.0), m0 * math.sqrt(3.0)]
            ev_ms = [_eval_unfiltered_tt_pair(lam, proj, parts, mv, q, vol) for mv in ms]
            t_pv = ev_ms[0]["T_tau"] - 2.0 * ev_ms[1]["T_tau"] + ev_ms[2]["T_tau"]
            s_pv = ev_ms[0]["S_x"] - 2.0 * ev_ms[1]["S_x"] + ev_ms[2]["S_x"]
            # Continuum reference for the exact same 3-mass PV combination at matched Lambda_eff
            c_ms = [continuum_spatial_only_exact(d, lam_eff, mv) for mv in ms]
            tc_pv = c_ms[0]["T_tau"] - 2.0 * c_ms[1]["T_tau"] + c_ms[2]["T_tau"]
            sc_pv = c_ms[0]["S_x"] - 2.0 * c_ms[1]["S_x"] + c_ms[2]["S_x"]
            # Exact infinite-Lambda continuum PV value (q=0):
            if d == 3:
                # -(1/(8 pi^2)) * sum c_k m_k^2 log(1/m_k) = +(1/(16 pi^2)) * m0^2 * (3 ln 3 - 4 ln 2)
                ir_inf = (m0 * m0 / (16.0 * math.pi * math.pi)) * (3.0 * math.log(3.0) - 4.0 * math.log(2.0))
            else:
                ir_inf = (m0 ** 3 / (24.0 * math.pi * math.pi)) * (1.0 - 2.0 * (2.0 ** 1.5) + (3.0 ** 1.5))
            pv_results[f"m0_{m0:.1f}"] = {
                "T_pv": float(t_pv),
                "S_pv": float(s_pv),
                "ratio_P1_pv": float(t_pv / s_pv) if abs(s_pv) > 1e-30 else float("nan"),
                "T_pv_over_cont_inf": float(t_pv / ir_inf),
                "S_pv_over_cont_inf": float(s_pv / ir_inf),
                "cont_spatial_cutoff_pv_ratio": float(tc_pv / sc_pv) if abs(sc_pv) > 1e-30 else float("nan"),
            }

        # Heavy-mass contact test (m = 50 >> Lambda): compare m * S_x(50) vs continuum Lichnerowicz N/(2 V)
        p_heavy = _eval_unfiltered_tt_pair(lam, proj, parts, 50.0, q, vol)
        lich_pred = float(n_sites) / (2.0 * vol)
        heavy_m_s = float(50.0 * p_heavy["S_x"])

        g2b_rows.append({
            "d": d,
            "n_sites": n_sites,
            "seed": seed,
            "Lambda_eff_spherical": lam_eff,
            "continuum_spatial_only_m0_ratio": cont_m0["ratio"],
            "continuum_spatial_only_m08_ratio": cont_mref["ratio"],
            "P1_unfiltered_m08_ratio": unf_vac["ratio"],
            "P1_over_cont_spatial_only_ratio": float(unf_vac["ratio"] / cont_mref["ratio"]),
            "two_mass_04_08": {
                "dT": float(dt_2m_a),
                "dS": float(ds_2m_a),
                "ratio": float(dt_2m_a / ds_2m_a),
            },
            "two_mass_05_10": {
                "dT": float(dt_2m_b),
                "dS": float(ds_2m_b),
                "ratio": float(dt_2m_b / ds_2m_b),
            },
            "three_mass_pv_zero_SmoothK0": pv_results,
            "heavy_mass_m50_contact_vs_continuum_lichnerowicz": {
                "m_times_S_x_m50": heavy_m_s,
                "continuum_N_over_2V": lich_pred,
                "P1_over_continuum_lichnerowicz": float(heavy_m_s / lich_pred),
                "T_over_S_m50": p_heavy["ratio"],
            },
        })

    # Gate 2A: Exact continuum spatial-only cutoff verification table (numerical quad vs closed form)
    g2a_rows = []
    for d in (3, 4):
        for lam_c, mv in ((10.0, 0.0), (10.0, 0.8), (50.0, 0.8), (5.0, 50.0)):
            exact = continuum_spatial_only_exact(d, lam_c, mv)
            # Independent numerical quadrature check for T_tau
            if d == 3:
                t_quad = float(quad(lambda p: (p ** 4) / ((p * p + mv * mv) ** 1.5), 0.0, lam_c, epsabs=1e-13, epsrel=1e-12)[0]) / (12.0 * math.pi ** 2)
                s_quad = (lam_c * math.hypot(lam_c, mv) - float(quad(lambda p: math.hypot(p, mv), 0.0, lam_c, epsabs=1e-13, epsrel=1e-12)[0])) / (4.0 * math.pi ** 2)
            else:
                t_quad = float(quad(lambda p: (p ** 5) / ((p * p + mv * mv) ** 1.5), 0.0, lam_c, epsabs=1e-13, epsrel=1e-12)[0]) / (64.0 * math.pi ** 2)
                s_quad = ((lam_c ** 2) * math.hypot(lam_c, mv) - 2.0 * float(quad(lambda p: p * math.hypot(p, mv), 0.0, lam_c, epsabs=1e-13, epsrel=1e-12)[0])) / (16.0 * math.pi ** 2)
            err_t = abs(t_quad - exact["T_tau"]) / max(abs(exact["T_tau"]), 1e-30)
            err_s = abs(s_quad - exact["S_x"]) / max(abs(exact["S_x"]), 1e-30)
            if max(err_t, err_s) > 1e-10:
                raise RuntimeError(f"Continuum spatial-only quad mismatch: {err_t}, {err_s}")
            exact["quad_rel_err_T"] = err_t
            exact["quad_rel_err_S"] = err_s
            g2a_rows.append(exact)

    # Gate 2C: Discrete-Time Euclidean Lattice Controls (Separating Infinite-Time
    #          Vacuum Transfer Positivity from Finite-AP Axis-Exchange Loop!)
    # Spatial box: d = 3, N_s = 10, ell = 1.0, L_x = 10.0, all spatial AP.
    # (a) Finite-AP pure propagator-product loop (L_tau = 10.0 = L_x, AP time):
    #     Tests exact axis-exchange equality T_tau/S_x = 1 at dtau = ell and shows
    #     only a 1.07% dispersion drift (1.0000 -> 0.9893) as dtau/ell -> 0 because
    #     this pure loop omits the spatial metric curvature contact C_i.
    #     We explicitly verify the finite-AP reflection-positivity counterexample at
    #     N_t = 20 (t = 5 dtau = L_tau/2, 6 dtau) where G_AP(L_tau/2) = 0 => det K < 0.
    # (b) Infinite-time zero-temperature vacuum transfer kernel (L_tau -> inf):
    #     C_vac(t) = sum_k wt_23 * exp(-2 E_lat(k) t) / V with
    #     sinh(E_lat dtau / 2) = (dtau / 2) sqrt(hk_sq + m^2).
    #     Strictly Osterwalder-Schrader reflection-positive at every dtau > 0, with
    #     exact matched infinite-time discrete-frequency loop integral evaluated via
    #     exact continuum-k_tau integration over [-pi/dtau, pi/dtau].
    n_s_lat = 10
    ell_lat = 1.0
    m_lat = 0.8
    k_s = (math.pi / (n_s_lat * ell_lat)) * (2.0 * np.arange(n_s_lat) - n_s_lat + 1.0)
    k1, k2, k3 = np.meshgrid(k_s, k_s, k_s, indexing="ij")
    hk1 = (2.0 / ell_lat) * np.sin(0.5 * k1 * ell_lat)
    hk2 = (2.0 / ell_lat) * np.sin(0.5 * k2 * ell_lat)
    hk3 = (2.0 / ell_lat) * np.sin(0.5 * k3 * ell_lat)
    hk_sq = hk1 ** 2 + hk2 ** 2 + hk3 ** 2
    v_lat = (n_s_lat * ell_lat) ** 3
    q_lat = 2.0 * math.pi / (n_s_lat * ell_lat)

    hk1_q = (2.0 / ell_lat) * np.sin(0.5 * (k1 + q_lat) * ell_lat)
    hk_sq_q = hk1_q ** 2 + hk2 ** 2 + hk3 ** 2
    wt_23 = hk2 ** 2 + hk3 ** 2

    disc_time_rows = []
    finite_ap_rp_counterexample: dict[str, Any] = {}
    for n_t_mul in (1, 2, 4, 8, 16):
        n_t_lat = n_s_lat * n_t_mul
        dtau = ell_lat / float(n_t_mul)
        l_tau_lat = n_t_lat * dtau  # fixed = 10.0 = L_x
        k_t = (math.pi / l_tau_lat) * (2.0 * np.arange(n_t_lat) - n_t_lat + 1.0)
        hkt = (2.0 / dtau) * np.sin(0.5 * k_t * dtau)
        hkt_q = (2.0 / dtau) * np.sin(0.5 * (k_t + q_lat) * dtau)
        hkt2 = hkt ** 2
        hkt2_q = hkt_q ** 2

        # (a) Finite-L_tau AP pure propagator-product loop (NO reflection positivity claimed!)
        t_sum = 0.0
        s_sum = 0.0
        for it in range(n_t_lat):
            z0 = hkt2[it] + hk_sq + m_lat * m_lat
            zt = hkt2_q[it] + hk_sq + m_lat * m_lat
            zs = hkt2[it] + hk_sq_q + m_lat * m_lat
            t_sum += float(np.sum(wt_23 / (z0 * zt)))
            s_sum += float(np.sum(wt_23 / (z0 * zs)))
        t_ap = t_sum / (l_tau_lat * v_lat)
        s_ap = s_sum / (l_tau_lat * v_lat)

        # Explicit finite-AP reflection-positivity counterexample at N_t = 20 (dtau = 0.5)
        if n_t_lat == 20:
            # Exact inverse discrete temporal transform of the finite-AP propagator product:
            # C_AP(m * dtau) = (1/L_tau) sum_{k_t} exp(i k_t m dtau) * ... = sum_k wt_23 * G_AP(m dtau)^2 / V
            # where G_AP(t) = (1/L_tau) sum_{k_t} exp(i k_t t) / (hkt^2 + hk_sq + m^2).
            # At t1 = 5 dtau, t2 = 6 dtau: t1 + t1 = 10 dtau = L_tau/2 => G_AP(L_tau/2) = 0 => K_00 = 0!
            def c_ap_time(m_step: int) -> float:
                t_val = m_step * dtau
                phase = np.exp(1j * k_t * t_val)  # shape (N_t,)
                # G_AP(t; k_s) for every spatial mode
                denom = hkt2[:, None] + (hk_sq.ravel() + m_lat * m_lat)[None, :]
                g_ap = (phase @ (1.0 / denom)) / l_tau_lat  # real for AP symmetric k_t!
                return float(np.sum(wt_23.ravel() * (g_ap.real ** 2)) / v_lat)
            k00 = c_ap_time(10)  # 5 + 5 = 10 = N_t / 2 => G_AP(beta/2) = 0 identically!
            k01 = c_ap_time(11)  # 5 + 6 = 11 => nonzero!
            k11 = c_ap_time(12)  # 6 + 6 = 12
            det_ap = k00 * k11 - k01 * k01
            if det_ap >= 0.0:
                raise RuntimeError(f"Expected negative finite-AP reflection det, got {det_ap}")
            finite_ap_rp_counterexample = {
                "N_t": 20,
                "dtau": dtau,
                "t_steps": [5, 6],
                "K_00_at_Ltau_over_2": k00,
                "K_01": k01,
                "K_11": k11,
                "det_K_finite_AP": det_ap,
                "finite_AP_pure_loop_is_reflection_positive": False,
            }

        # (b) Infinite-time zero-temperature vacuum transfer kernel (OS-positive!)
        # Exact infinite-time lattice propagator G_k(n h) = h * exp(-E_k |n| h) / (2 sinh(h E_k))
        # with sinh(E_k h / 2) = (h / 2) * sqrt(hk_sq + m^2), h = dtau.
        # Therefore the exact time kernel matched to the infinite-time propagator-product loop is:
        #   C_vac(t) = (1/V) sum_k w_23(k) * [h / (2 sinh(h E_k))]^2 * exp(-2 E_k |t|).
        e_transfer = (2.0 / dtau) * np.arcsinh(0.5 * dtau * np.sqrt(hk_sq + m_lat * m_lat))
        res_sq = (dtau / (2.0 * np.sinh(dtau * e_transfer))) ** 2
        w_eff = wt_23 * res_sq
        steps = np.array([1, 2, 3, 4], dtype=np.float64) * dtau
        c_gram = np.array([
            [float(np.sum(w_eff * np.exp(-2.0 * e_transfer * (ta + tb))) / v_lat) for ta in steps]
            for tb in steps
        ])
        c_gram_norm = c_gram / np.sqrt(np.outer(np.diag(c_gram), np.diag(c_gram)))
        min_os_eig = float(la.eigvalsh(c_gram_norm)[0])
        det_2x2 = float(c_gram[0, 0] * c_gram[1, 1] / (c_gram[0, 1] ** 2) - 1.0)
        if min_os_eig <= 0.0 or det_2x2 <= 0.0:
            raise RuntimeError(f"Vacuum transfer kernel failed 4-time OS check: {min_os_eig}, {det_2x2}")

        # Exact closed-form Fourier transform of C_vac(n h) at external frequency q_lat:
        #   h * sum_{n=-inf}^{inf} exp(i q n h) C_vac(n h)
        #   = (h / V) * sum_k w_eff(k) * sinh(2 h E_k) / (cosh(2 h E_k) - cos(q h))
        t_vac_fourier = float(
            dtau * np.sum(
                w_eff * np.sinh(2.0 * dtau * e_transfer) / (np.cosh(2.0 * dtau * e_transfer) - math.cos(q_lat * dtau))
            ) / v_lat
        )

        # Independent periodic midpoint numerical quadrature of the infinite-time discrete-dtau loop
        # Choose n_quad = 48 * n_t_mul so effective period L_eff = n_quad * dtau = 48.0 => exp(-E_min * 48) < 1e-15!
        n_quad = 48 * n_t_mul
        kt_inf = (2.0 * math.pi / (dtau * n_quad)) * (np.arange(n_quad) + 0.5) - math.pi / dtau
        hkt_inf2 = ((2.0 / dtau) * np.sin(0.5 * kt_inf * dtau)) ** 2
        hkt_inf_q2 = ((2.0 / dtau) * np.sin(0.5 * (kt_inf + q_lat) * dtau)) ** 2
        dk_w = (2.0 * math.pi / dtau) / (2.0 * math.pi * n_quad)  # dk / (2 pi) = 1 / (dtau * n_quad)
        t_vac_sum = 0.0
        s_vac_sum = 0.0
        for it in range(n_quad):
            z0 = hkt_inf2[it] + hk_sq + m_lat * m_lat
            zt = hkt_inf_q2[it] + hk_sq + m_lat * m_lat
            zs = hkt_inf2[it] + hk_sq_q + m_lat * m_lat
            t_vac_sum += float(np.sum(wt_23 / (z0 * zt)))
            s_vac_sum += float(np.sum(wt_23 / (z0 * zs)))
        t_vac_quad = t_vac_sum * dk_w / v_lat
        s_vac_quad = s_vac_sum * dk_w / v_lat
        fourier_rel_err = abs(t_vac_fourier - t_vac_quad) / max(abs(t_vac_fourier), 1e-30)
        if fourier_rel_err > 1e-12:
            raise RuntimeError(f"Vacuum C_vac Fourier correspondence mismatch: {fourier_rel_err}")

        disc_time_rows.append({
            "dtau_over_ell": float(dtau / ell_lat),
            "N_t_finite_AP": n_t_lat,
            "n_quad_vacuum": n_quad,
            "finite_AP_loop_T": t_ap,
            "finite_AP_loop_S": s_ap,
            "finite_AP_loop_T_over_S": float(t_ap / s_ap),
            "vacuum_Linf_loop_T_quad": t_vac_quad,
            "vacuum_Linf_loop_T_fourier_exact": t_vac_fourier,
            "vacuum_fourier_vs_quad_rel_err": fourier_rel_err,
            "vacuum_Linf_loop_S_quad": s_vac_quad,
            "vacuum_Linf_loop_T_over_S": float(t_vac_quad / s_vac_quad),
            "vacuum_transfer_OS_2x2_norm_det": det_2x2,
            "vacuum_transfer_OS_4x4_min_eig": min_os_eig,
            "vacuum_transfer_4time_OS_positive": True,
        })

    # Positive-norm 3-family Sakharov-Visser algebraic cancellation certificate
    # (Restricted strictly to matched vacuum-energy a_0 and Einstein-Hilbert a_1 sectors!)
    sv_weights = [1.0, 2.0, 1.0]
    sv_xis = [0.0, 0.5, 0.0]
    sv_m2s = [1.0, 2.0, 3.0]
    sv_a1 = [w * (0.25 - xi) for w, xi in zip(sv_weights, sv_xis)]
    sv_cert = {
        "families": [
            {"weight": w, "xi": xi, "m_sq_over_m0_sq": m2, "a1_coeff": a1}
            for w, xi, m2, a1 in zip(sv_weights, sv_xis, sv_m2s, sv_a1)
        ],
        "scope": "Matched 5D vacuum-energy (a_0: Lambda^5, m^2 Lambda^3) and Einstein-Hilbert (a_1: Lambda^3 R, m^2 Lambda R) sectors only.",
        "sum_Lambda5_CC": 0.0,
        "sum_m2_Lambda3_CC": 0.0,
        "sum_Lambda3_R": float(sum(sv_a1)),
        "sum_m2_Lambda_R": float(sum(a1 * m2 for a1, m2 in zip(sv_a1, sv_m2s))),
        "sum_UV_finite_m3_R_over_m0_cubed": float(sum(a1 * (m2 ** 1.5) for a1, m2 in zip(sv_a1, sv_m2s))),
        "cancels_5d_curvature_squared_Lambda_a2": False,
        "all_positive_norm_zero_ghosts": True,
        "microscopic_and_a2_caveats": (
            "Cancels the matched vacuum-energy (Lambda^5, m^2 Lambda^3) and Einstein-Hilbert "
            "(Lambda^3 R, m^2 Lambda R) UV divergences with strictly positive-norm physical species, "
            "leaving a positive UV-finite Einstein-Hilbert coefficient M_5^3 > 0. Does NOT cancel "
            "the 5D linear-divergent curvature-squared Lambda a_2 invariants (e.g., spin-connection "
            "Riemann-squared terms differ between Dirac and scalar fields independently of xi). "
            "Furthermore, the non-minimal xi = 1/2 scalar curvature coupling must be derived "
            "microscopically in the grain Hamiltonian so it enters both temporal and spatial "
            "metric variations covariantly."
        ),
    }

    gate1b = {"rows": g1b_rows}
    gate2 = {
        "gate2A_exact_continuum_spatial_only_benchmark": g2a_rows,
        "gate2B_moving_image_p1_zero_smoothk0_ir_and_contact": g2b_rows,
        "gate2C_reflection_positive_uv_routes": {
            "discrete_time_lattice_control": {
                "d_spatial": 3,
                "N_s": n_s_lat,
                "m": m_lat,
                "note": (
                    "Separates three distinct objects: (1) the finite-L_tau AP propagator-product "
                    "loop (exact axis-exchange T_tau/S_x = 1 at dtau = ell, drifting 1.07% to "
                    "0.9893 at the finest saved spacing dtau/ell = 0.0625; explicitly NOT "
                    "reflection-positive on a finite AP circle as shown by the N_t=20, t=L_tau/2 "
                    "counterexample); (2) the infinite-time vacuum discrete transfer kernel "
                    "C_vac(n h) = (1/V) sum_k w_23(k) [h/(2 sinh(h E_k))]^2 exp(-2 E_k |n| h), "
                    "including its exact squared propagator residue (verified by exact Fourier "
                    "correspondence to the periodic-midpoint numerical loop quadrature at L_eff = 48; OS "
                    "positive semidefinite at all sizes and strictly positive on the 4-time grid, "
                    "with finite spectral rank in finite spatial volume); and (3) a full physical "
                    "metric Hessian including curvature contacts, which is NOT computed here and "
                    "requires a separate derivation (so the 1.07% pure-loop drift is not attributed "
                    "solely to omitted curvature contacts)."
                ),
                "finite_AP_reflection_positivity_counterexample": finite_ap_rp_counterexample,
                "rows": disc_time_rows,
            },
            "positive_norm_3family_sakharov_visser_certificate": sv_cert,
        },
    }
    return gate1b, gate2, mesh_cache


# ==============================================================================
# Gate 3: Compressed Lapse, Spin Curl, Image_CAR, 4+1D & 3+1D Slicing Refinement
# ==============================================================================
def _normal_bracket_test(mesh: dict[str, Any], m_val: float = 0.8) -> dict[str, float]:
    n, d, l_arr = int(mesh["n_sites"]), int(mesh["d"]), np.asarray(mesh["Ls"], dtype=np.float64)
    t_c, s_i, dlam, v0, tw_v = mesh["cents"], mesh["sids"], mesh["dlam"], mesh["vols0"], mesh["tvecs"]
    pos = np.zeros((n, d), dtype=np.float64)
    pos[s_i.ravel()] = (mesh["coords"] - tw_v * l_arr).reshape(-1, d)
    vol = np.bincount(s_i.ravel(), weights=np.repeat(v0 / float(d + 1), d + 1), minlength=n)
    z = np.sqrt(v0[:, None] / vol[s_i]) * ((-1.0) ** np.sum(tw_v, axis=-1))
    grad = [
        sp.coo_matrix(
            ((z * dlam[:, :, j]).ravel(), (np.repeat(np.arange(len(s_i)), d + 1), s_i.ravel())),
            shape=(len(s_i), n),
        ).tocsr()
        for j in range(d)
    ]
    y_mat = sum((m_g.T @ m_g).toarray() for m_g in grad)
    lam, q_eig = la.eigh(y_mat)
    if float(lam.min()) < 1e-8:
        raise RuntimeError(f"Rank loss in Normal_Bracket: {lam.min()}")
    s_op = (q_eig * np.sqrt(lam)) @ q_eig.T
    s_inv = (q_eig / np.sqrt(lam)) @ q_eig.T

    g_d = GAM5[:d]

    def slash(v_vec: np.ndarray) -> np.ndarray:
        return np.einsum("a,aij->ij", v_vec, g_d)

    def ctarget(a_v: np.ndarray, b_v: np.ndarray, k_v: np.ndarray) -> np.ndarray:
        vv = b_v - a_v
        return (float(vv @ (k_v + 0.5 * (a_v + b_v)))) * np.eye(4) + 0.25 * (
            slash(a_v) @ slash(b_v) - slash(b_v) @ slash(a_v)
        )

    def d_mul(x: np.ndarray, adj: bool = False) -> np.ndarray:
        x_r = x.reshape(-1, 16)
        return sum(
            g_m @ ((m_g.T if adj else m_g) @ x_r).reshape(-1, 4, 4) for m_g, g_m in zip(grad, g_d)
        ).reshape(-1, 16)

    def r_op(q_v: np.ndarray, x: np.ndarray, naive: bool = False) -> np.ndarray:
        if naive:
            return np.exp(1j * (pos @ q_v))[:, None] * x
        return s_inv @ d_mul(np.exp(1j * (t_c @ q_v))[:, None] * d_mul(s_inv @ x), adj=True)

    def ket(k_v: np.ndarray) -> np.ndarray:
        return (np.sqrt(vol / vol.sum()) * np.exp(1j * (pos @ k_v)))[:, None] * np.eye(4).reshape(1, 16)

    def inner(a_k: np.ndarray, b_k: np.ndarray) -> np.ndarray:
        return np.einsum("nia,nib->ab", a_k.conj().reshape(-1, 4, 4), b_k.reshape(-1, 4, 4))

    def amp(a_v: np.ndarray, b_v: np.ndarray, k_v: np.ndarray, naive: bool = False) -> tuple[float, float]:
        w_k = ket(k_v + a_v + b_v)
        x_k = ket(k_v)
        def f_op(q_v: np.ndarray, k_s: np.ndarray) -> np.ndarray:
            return 0.5 * (r_op(q_v, s_op @ k_s, naive) + s_op @ (np.exp(1j * (pos @ q_v))[:, None] * k_s))
        comm = inner(f_op(-a_v, w_k), f_op(b_v, x_k)) - inner(f_op(-b_v, w_k), f_op(a_v, x_k))
        tgt = ctarget(a_v, b_v, k_v)
        return float((np.vdot(tgt, comm) / np.vdot(tgt, tgt)).real), float(la.norm(comm - tgt) / la.norm(tgt))

    def forbidden_block(a_v: np.ndarray, b_v: np.ndarray, k_v: np.ndarray) -> float:
        x_k = ket(k_v)
        m_comm = r_op(a_v, r_op(b_v, x_k)) - r_op(b_v, r_op(a_v, x_k))
        return float(0.5 * m_val * la.norm(s_op @ m_comm) / la.norm(x_k) / (0.5 * la.norm(ctarget(a_v, b_v, k_v))))

    e_eye = np.eye(d)
    a_v = e_eye[0] * (2.0 * math.pi / l_arr[0])
    b_v = e_eye[1] * (2.0 * math.pi / l_arr[1])
    k_v = math.pi / l_arr
    k_spin = k_v - a_v - b_v
    unit_err = float(la.norm(r_op(0.0 * a_v, ket(k_v)) - ket(k_v)) / la.norm(ket(k_v)))
    if unit_err > 1e-10:
        raise RuntimeError(f"Normal_Bracket unit_err failed: {unit_err}")
    g_c, g_e = amp(0.0 * a_v, a_v, k_v, False)
    s_c, s_e = amp(a_v, b_v, k_spin, False)
    n_c, n_e = amp(a_v, b_v, k_spin, True)
    f_b = forbidden_block(a_v, b_v, k_spin)
    return {
        "gradient_coeff": g_c,
        "gradient_rel_err": g_e,
        "spin_curl_coeff": s_c,
        "spin_curl_rel_err": s_e,
        "naive_spin_curl_coeff": n_c,
        "forbidden_block_norm": f_b,
        "unit_err": unit_err,
    }


def _image_car_1d_control() -> dict[str, Any]:
    l_len = 8.0
    x_sep = 1.0
    m_val = 0.8
    t_val = 0.35
    cont_s = -math.pi * math.cos(math.pi * x_sep / l_len) / ((l_len ** 2) * (math.sin(math.pi * x_sep / l_len) ** 2))
    rows = []
    for n in (32, 64, 128, 256, 512):
        h = l_len / n
        k = (np.arange(n) - n // 2 + 0.5) * 2.0 * math.pi / l_len
        phase = np.exp(1j * k * x_sep)
        d_k = np.expm1(1j * h * k) / h
        s_k = np.abs(d_k)
        e_k = np.hypot(s_k, m_val)
        g_k = np.sin(t_val * e_k) / e_k
        rows.append({
            "N": n,
            "h": h,
            "S_kernel": float((np.sum(phase * s_k) / l_len).real),
            "abs_image_mixed_CAR": float(abs(np.sum(phase * s_k * g_k) / l_len)),
            "abs_ambient_mixed_CAR": float(abs(np.sum(phase * d_k * g_k) / l_len)),
        })
    return {"continuum_offsite_S_kernel": cont_s, "rows": rows}


def _slicing_geom_nd(
    mesh: dict[str, Any], psi: float, b_comp: float, q: float, endpoint: bool
) -> tuple[np.ndarray, list[np.ndarray], list[np.ndarray]]:
    """Build flat or static conformal spatial X[0..2], Y[0..2] for d = 3 or 4."""
    d = int(mesh["d"])
    l_arr = np.asarray(mesh["Ls"], dtype=np.float64)
    if b_comp * psi != 0.0:
        mesh = s8n.remap_mesh_1d_displacement(mesh, -b_comp * psi, q)[0]
    s_i = mesh["sids"]
    n = int(mesh["n_sites"])
    pts = np.zeros((n, d), dtype=np.float64)
    pts[s_i.ravel()] = (mesh["coords"] - mesh["tvecs"] * l_arr).reshape(-1, d)
    fv = np.cos(q * pts[:, 0])
    ft = np.cos(q * mesh["cents"][:, 0])
    e_info = s9n.precompute_lifted_edges(mesh)
    ef, sf, wf, _ = s9n.make_diagonal_1d_wave_geometry(d, -np.ones(d) * psi, q)
    if psi == 0.0:
        wf = None
    w_cent = sf(mesh["cents"])
    base = assemble_p1_and_scalars_nd(mesh, e_info, ef, sf, wf)
    tw = np.full(d, math.pi)
    x_list: list[np.ndarray] = []
    y_list: list[np.ndarray] = []
    ones = np.ones_like(ft)
    weights = (ones, 2.0 + ft, 2.0 + ft * ft) if psi == 0.0 else (ones, 2.0 + ft)
    for g_w in weights:
        if g_w is ones:
            h_asm = base
        else:
            h_asm = assemble_p1_and_scalars_nd(mesh, e_info, ef, lambda _x, _gw=g_w: _gw * w_cent, wf)
            h_asm["V"] = base["V"]
        mat = s9n.build_twisted_matrices(h_asm, tw)
        x_list.append(mat["X"])
        y_list.append(mat["Y_edge"])
    for j in range(1, len(x_list)):
        x_list[j] = x_list[j] - 2.0 * x_list[0]
        y_list[j] = y_list[j] - 2.0 * y_list[0]
    if endpoint:
        for j in range(1, len(x_list)):
            ff = fv ** j
            e_mod = dict(base, C_edge=base["C_edge"] * 0.5 * (ff[base["ei"]] + ff[base["ej"]]))
            y_list[j] = s9n.build_twisted_matrices(e_mod, tw)["Y_edge"]
    return fv, x_list, y_list


def _aux_matsubara(a_cut: float, y_eigs: np.ndarray, m_val: float, l_tau: float) -> tuple[np.ndarray, np.ndarray]:
    z = y_eigs + m_val * m_val
    d_z = z[None, :] - z[:, None]
    near = np.abs(d_z) < 1e-9
    a_arr = np.zeros((3, len(y_eigs)), dtype=np.float64)
    b_arr = np.zeros((3, len(y_eigs), len(y_eigs)), dtype=np.float64)
    omegas = (math.pi / l_tau) * np.arange(1.0, 38.0 * l_tau / (2.0 * a_cut * math.pi) + 3.0, 2.0)
    for w in omegas:
        x = z + w * w
        t = s10n._fp_k0(x, a_cut)
        hh = (t[None, :] - t[:, None]) / np.where(near, 1.0, d_z)
        ii, jj = np.where(near)
        hh[ii, jj] = s10n._fpp_k0(0.5 * (x[ii] + x[jj]), a_cut)
        coeff = 2.0 * np.array([1.0, w * w, w ** 4])
        a_arr += coeff[:, None] * t
        b_arr += coeff[:, None, None] * hh
    return a_arr, b_arr


def _eval_static_lapse_nd(
    mesh: dict[str, Any],
    l_tau: float,
    a_list: tuple[float, ...],
    m_val: float,
    b_comp: float,
    endpoint: bool,
    h_psi: float = 0.001,
) -> dict[str, Any]:
    """Evaluate SmoothK0 static Newtonian Hessian (H_pp, H_ps, H_ss), gamma_D,
    and identity residual for d = 3 (D = 4) or d = 4 (D = 5)."""
    d = int(mesh["d"])
    D = d + 1
    l_arr = np.asarray(mesh["Ls"], dtype=np.float64)
    v_tot = l_tau * float(np.prod(l_arr))
    q = 2.0 * math.pi / float(l_arr[0])

    # Flat analytic lapse second derivative
    f0, x0, y0 = _slicing_geom_nd(mesh, 0.0, b_comp, q, endpoint)
    l_eigs, u_eig = la.eigh(y0[0].real)
    n = len(l_eigs)
    if float(l_eigs.min()) <= 1e-8:
        raise RuntimeError(f"Min scalar eig too small: {l_eigs.min()}")
    if float(np.max(np.abs(x0[0] - np.kron(y0[0], np.eye(4))))) > 1e-9:
        raise RuntimeError("Flat X_0 != Y_0 kron I_4")
    s_rep = np.repeat(np.sqrt(l_eigs), 4)
    p_proj = np.kron(u_eig, np.eye(4)) / s_rep
    a0 = u_eig.T @ (f0[:, None] * u_eig)
    a1 = u_eig.T @ y0[1].real @ u_eig
    a2 = _tr_diag(u_eig.T @ y0[2].real @ u_eig)
    y1 = a1 - 0.5 * (l_eigs[:, None] + l_eigs[None, :]) * a0
    y2 = a2 - 2.0 * (a0 * a1).sum(axis=1) + 0.5 * (_abs2(a0) @ l_eigs + l_eigs * _abs2(a0).sum(axis=1))
    f_big = np.kron(a0, np.eye(4))
    r_mat = _herm(p_proj.T @ x0[1] @ p_proj)
    g_diag = _tr_diag(p_proj.T @ x0[2] @ p_proj)
    v_diag = _abs2(f_big).sum(axis=1)

    ph_out: dict[float, dict[str, float]] = {}
    for a_cut in a_list:
        a_m, b_m = _aux_matsubara(a_cut, l_eigs, m_val, l_tau)
        scalar = (
            a_m[0] @ y2
            + 4.0 * (a_m[1] @ (a0 * a0).sum(axis=1))
            + np.sum(b_m[0] * (y1 ** 2) - 4.0 * b_m[1] * a0 * y1 + 4.0 * b_m[2] * (a0 * a0))
        )
        ph_out[a_cut] = {}
        for key, rr, gg in (("project", r_mat, g_diag), ("clone", f_big, v_diag)):
            rr2 = _abs2(rr).sum(axis=1)
            w_dbl = s_rep * (((rr2 + v_diag) * s_rep) - 2.0 * ((f_big * rr.real) @ s_rep))
            contact = 0.5 * (a_m[0] @ _diag_spin(w_dbl, n))
            comm = _compress_spin(_abs2(f_big * s_rep[None, :] - s_rep[:, None] * rr), n)
            side = 2.0 * (_abs2(a0) + _compress_spin(_abs2(rr), n))
            spin = np.sum(b_m[1] * comm + b_m[2] * side) + (a_m[1] @ _diag_spin(2.0 * v_diag + 3.0 * rr2 - gg, n))
            ph_out[a_cut][key] = float((spin + contact - scalar) / (v_tot * q * q))
            if key == "project":
                ph_out[a_cut]["root"] = float((spin - scalar) / (v_tot * q * q))

    # Signed curved psi perturbations
    def eval_curved(psi_val: float) -> dict[float, np.ndarray]:
        fv, x_c, y_c = _slicing_geom_nd(mesh, psi_val, b_comp, q, endpoint)
        xe, u_x = la.eigh(x_c[0])
        ye, u_y = la.eigh(y_c[0].real)
        v_tr = _tr_diag(u_x.conj().T @ (np.repeat(fv, 4)[:, None] * u_x))
        r_tr = _tr_diag(u_x.conj().T @ x_c[1] @ u_x) / xe
        b_tr = _tr_diag(u_y.T @ (fv[:, None] * u_y))
        y1_tr = _tr_diag(u_y.T @ y_c[1].real @ u_y) - ye * b_tr
        res_map = {}
        for a_cut in a_list:
            omegas = (math.pi / l_tau) * np.arange(1.0, 38.0 * l_tau / (2.0 * a_cut * math.pi) + 3.0, 2.0)
            res = np.zeros(3, dtype=np.float64)
            for w in omegas:
                hx = xe + m_val * m_val + w * w
                hy = ye + m_val * m_val + w * w
                f_h = 4.0 * kv(0, 2.0 * a_cut * np.sqrt(hx))
                f_y = 4.0 * kv(0, 2.0 * a_cut * np.sqrt(hy))
                res[0] += 2.0 * (float(np.sum(f_h)) / 4.0 - float(np.sum(f_y)))
                b_term = float(s10n._fp_k0(hy, a_cut) @ (y1_tr - 2.0 * w * w * b_tr))
                f_term = -0.25 * w * w * s10n._fp_k0(hx, a_cut)
                res[1] += 2.0 * (float(f_term @ (v_tr + r_tr)) - b_term)
                res[2] += 2.0 * (float(f_term @ (2.0 * v_tr)) - b_term)
            res_map[a_cut] = res / (v_tot * q * q)
        return res_map

    g_p = eval_curved(h_psi)
    g_m = eval_curved(-h_psi)

    by_a = {}
    for a_cut in a_list:
        ref_t = continuum_all_ap_torus_nd(D, float(l_arr[0]), float(l_arr[1]), m_val, a_cut)
        t_val = ref_t["T_tor"]
        models = {}
        for key in ("project", "root", "clone"):
            h_pp = ph_out[a_cut][key]
            h_ps = float((g_p[a_cut] - g_m[a_cut])[2 if key == "clone" else 1] / (2.0 * h_psi))
            h_ss = float((g_p[a_cut] + g_m[a_cut])[0] / (h_psi * h_psi))
            # General-D identity: H_ss - (D-2) H_pp + (D-3) H_ps == 0
            resid = abs(h_ss - float(D - 2) * h_pp + float(D - 3) * h_ps) / max(abs(h_ss), 1e-30)
            models[key] = {
                "H_pp_over_T": h_pp / t_val,
                "H_ps_over_T": h_ps / t_val,
                "H_ss_over_T": h_ss / t_val,
                "gamma": float(-h_ps / h_ss),
                "identity_residual": float(resid),
            }
        by_a[f"a{a_cut:.1f}"] = {
            "target": {
                "T_tor": t_val,
                "C_tor": ref_t["C_tor"],
                "H_pp_over_T": ref_t["H_pp"] / t_val,
                "H_ps_over_T": ref_t["H_ps"] / t_val,
                "H_ss_over_T": ref_t["H_ss"] / t_val,
                "gamma_target": ref_t["gamma_tor"],
            },
            "models": models,
        }
    return by_a


def _direct_full_8n_lapse_crosscheck(
    mesh: dict[str, Any], l_tau: float, a_cut: float, m_val: float, endpoint: bool, h_fd: float = 0.001
) -> float:
    """Direct full 8n x 8n diagonalization FD check of Static_Lapse (project) on a small mesh."""
    d = int(mesh["d"])
    D = d + 1
    l_arr = np.asarray(mesh["Ls"], dtype=np.float64)
    v_tot = l_tau * float(np.prod(l_arr))
    q = 2.0 * math.pi / float(l_arr[0])
    tw = np.full(d, math.pi)
    omegas = (math.pi / l_tau) * np.arange(1.0, 38.0 * l_tau / (2.0 * a_cut * math.pi) + 3.0, 2.0)

    def action(phi: float, psi: float) -> float:
        m_use = s8n.remap_mesh_1d_displacement(mesh, -psi, q)[0] if psi != 0.0 else mesh
        s_i = m_use["sids"]
        n = int(m_use["n_sites"])
        pts = np.zeros((n, d), dtype=np.float64)
        pts[s_i.ravel()] = (m_use["coords"] - m_use["tvecs"] * l_arr).reshape(-1, d)
        nv = np.exp(phi * np.cos(q * pts[:, 0]))
        nt = np.exp(phi * np.cos(q * m_use["cents"][:, 0]))
        e_info = s9n.precompute_lifted_edges(m_use)
        ef, sf, wf, _ = s9n.make_diagonal_1d_wave_geometry(d, -np.ones(d) * psi, q)
        if psi == 0.0:
            wf = None
        w_c = sf(m_use["cents"])
        base = assemble_p1_and_scalars_nd(m_use, e_info, ef, sf, wf)
        x0 = s9n.build_twisted_matrices(base, tw)["X"]
        if endpoint:
            e_n = dict(base, C_edge=base["C_edge"] * 0.5 * (nv[base["ei"]] + nv[base["ej"]]))
            yn = s9n.build_twisted_matrices(e_n, tw)["Y_edge"]
        else:
            h_n = assemble_p1_and_scalars_nd(m_use, e_info, ef, lambda _x: nt * w_c, wf)
            h_n["V"] = base["V"]
            yn = s9n.build_twisted_matrices(h_n, tw)["Y_edge"]
        h_nt = assemble_p1_and_scalars_nd(m_use, e_info, ef, lambda _x: nt * w_c, wf)
        h_nt["V"] = base["V"]
        x_nt = s9n.build_twisted_matrices(h_nt, tw)["X"]

        lam_x, u_x = la.eigh(x0)
        s_x = (u_x * np.sqrt(lam_x)) @ u_x.conj().T
        s_inv = (u_x / np.sqrt(lam_x)) @ u_x.conj().T
        r_n = _herm(s_inv @ x_nt @ s_inv)
        nv4 = np.repeat(nv, 4)
        m_blk = la.block_diag(np.diag(nv4), r_n)
        # m_blk^{-1/2}
        em, um = la.eigh(m_blk)
        m_invhalf = (um / np.sqrt(em)) @ um.conj().T
        h0 = np.block([[m_val * np.eye(4 * n), s_x], [s_x, -m_val * np.eye(4 * n)]])
        hn = 0.5 * (m_blk @ h0 + h0 @ m_blk)
        k_static = m_invhalf @ hn @ m_invhalf
        m_inv = m_invhalf @ m_invhalf
        yb = (yn / np.sqrt(np.outer(nv, nv))) + m_val * m_val * np.eye(n)
        n_inv2 = np.diag(1.0 / (nv * nv))

        tot = 0.0
        for w in omegas:
            k_w = 1j * w * m_inv + k_static
            xf = _herm(k_w.conj().T @ k_w)
            xb = _herm(w * w * n_inv2 + yb)
            ef_vals = la.eigvalsh(xf)
            eb_vals = la.eigvalsh(xb)
            tot += 2.0 * (
                float(np.sum(4.0 * kv(0, 2.0 * a_cut * np.sqrt(ef_vals)))) / 8.0
                - float(np.sum(4.0 * kv(0, 2.0 * a_cut * np.sqrt(eb_vals))))
            )
        return tot / (v_tot * q * q)

    a00 = action(0.0, 0.0)
    h_pp_fd = (action(h_fd, 0.0) + action(-h_fd, 0.0) - 2.0 * a00) / (h_fd * h_fd)
    h_ss_fd = (action(0.0, h_fd) + action(0.0, -h_fd) - 2.0 * a00) / (h_fd * h_fd)
    h_ps_fd = (
        action(h_fd, h_fd) - action(h_fd, -h_fd) - action(-h_fd, h_fd) + action(-h_fd, -h_fd)
    ) / (4.0 * h_fd * h_fd)
    ref_t = continuum_all_ap_torus_nd(D, float(l_arr[0]), float(l_arr[1]), m_val, a_cut)["T_tor"]
    reduced = _eval_static_lapse_nd(mesh, l_tau, (a_cut,), m_val, 1.0, endpoint, h_fd)[f"a{a_cut:.1f}"]["models"]["project"]
    diffs = [
        abs(h_pp_fd / ref_t - reduced["H_pp_over_T"]),
        abs(h_ps_fd / ref_t - reduced["H_ps_over_T"]),
        abs(h_ss_fd / ref_t - reduced["H_ss_over_T"]),
    ]
    return float(max(diffs))


def _eval_tilt_second_nd(
    mesh: dict[str, Any], l_tau: float, a_list: tuple[float, ...], m_val: float
) -> dict[str, Any]:
    """Second-order static Euclidean tilt tau' = tau + h cos(q x_0)/q for d = 3 or d = 4."""
    d = int(mesh["d"])
    D = d + 1
    l_arr = np.asarray(mesh["Ls"], dtype=np.float64)
    v_tot = l_tau * float(np.prod(l_arr))
    q = 2.0 * math.pi / float(l_arr[0])

    fv, x0, y0 = _slicing_geom_nd(mesh, 0.0, 1.0, q, endpoint=True)
    s_i, v0 = mesh["sids"], mesh["vols0"]
    n = int(mesh["n_sites"])
    v_site = np.bincount(s_i.ravel(), weights=np.repeat(v0 / float(d + 1), d + 1), minlength=n)
    e_info = s9n.precompute_lifted_edges(mesh)
    a_flat = assemble_p1_and_scalars_nd(
        mesh, e_info,
        lambda pts: np.broadcast_to(np.eye(d), (len(pts), d, d)),
        lambda pts: np.ones(len(pts)),
        None,
    )
    y0_untw = s9n.build_twisted_matrices(a_flat, np.zeros(d))["Y_edge"].real
    l_eigs, u_eig = la.eigh(y0[0].real)
    p_proj = np.kron(u_eig, np.eye(4)) / np.repeat(np.sqrt(l_eigs), 4)

    f_mat = u_eig.T @ ((fv / q)[:, None] * u_eig)
    a0_vec = fv * fv - 1.0
    m_big = np.kron(f_mat, np.eye(4))
    r_mat = _herm(p_proj.T @ x0[1] @ p_proj) / q
    av = _tr_diag(u_eig.T @ (a0_vec[:, None] * u_eig))
    ar = _diag_spin(_tr_diag(p_proj.T @ x0[2] @ p_proj), n) - 1.0
    def lap_fn(vec: np.ndarray) -> np.ndarray:
        return (y0_untw @ (np.sqrt(v_site) * vec)) / np.sqrt(v_site)
    c_mat = 0.5 * (u_eig.T @ (lap_fn(fv / q)[:, None] * u_eig))
    corr = -0.5 * _tr_diag(u_eig.T @ (lap_fn(a0_vec)[:, None] * u_eig))
    d_diff = l_eigs[None, :] - l_eigs[:, None]
    b_mat = 0.5 * d_diff * f_mat
    r2 = _compress_spin(_abs2(r_mat), n)
    w_rep = np.repeat(np.sqrt(l_eigs), 4)
    comm = _compress_spin(_abs2(w_rep[:, None] * r_mat - m_big * w_rep[None, :]), n)

    v0_t = 0.25 * (d_diff * d_diff * (f_mat * f_mat + r2)).sum(axis=1) - 0.25 * ((comm + comm.T) * d_diff).sum(axis=1)
    v2_t = -(av + ar) - (d_diff * (f_mat * f_mat + r2)).sum(axis=1)
    s0_t = corr + 2.0 * _abs2(b_mat + c_mat).sum(axis=0)
    s2_t = -2.0 * av - 2.0 * (d_diff * f_mat * f_mat).sum(axis=1)

    out = {}
    for a_cut in a_list:
        z_m, hh_m = _aux_matsubara(a_cut, l_eigs, m_val, l_tau)
        t_ref = continuum_all_ap_torus_nd(D, float(l_arr[0]), float(l_arr[1]), m_val, a_cut)["T_tor"]
        scale = v_tot * q * q * t_ref
        val = float(((v0_t - s0_t) @ z_m[0] + (v2_t - s2_t) @ z_m[1]) / scale)
        base = float((0.25 * (d_diff * d_diff * (f_mat * f_mat + r2)).sum(axis=1) - s0_t) @ z_m[0] + (av - ar) @ z_m[1])
        side = float(np.sum(d_diff * d_diff * (0.125 * hh_m[0] * (comm + comm.T) + 0.5 * hh_m[1] * (r2 - f_mat * f_mat))))
        direct = (base + side) / scale
        err = abs(direct - val)
        if err > 1e-9:
            raise RuntimeError(f"Tilt_Second internal sum mismatch: {err}")
        out[f"a{a_cut:.1f}"] = {
            "Gamma_tilt_second_over_Vq2T": val,
            "contact_part": base / scale,
            "sideband_part": side / scale,
            "crosscheck_err": err,
        }
    return out


def _eval_bare_gravity_nd(
    mesh: dict[str, Any], m_val: float, eps: float = 0.001
) -> dict[str, float]:
    """Unfiltered infinite-time ground-energy Newtonian Hessian + flat-space tadpole diagnostic."""
    d = int(mesh["d"])
    l_arr = np.asarray(mesh["Ls"], dtype=np.float64)
    vol = float(np.prod(l_arr))
    q = 2.0 * math.pi / float(l_arr[0])

    # Flat analytic H_pp (log lapse vs linear lapse => tadpole difference!)
    fv, x0, y0 = _slicing_geom_nd(mesh, 0.0, 1.0, q, endpoint=True)
    l_eigs, u_eig = la.eigh(y0[0].real)
    n = len(l_eigs)
    p_proj = np.kron(u_eig, np.eye(4)) / np.repeat(np.sqrt(l_eigs), 4)
    e_en = np.sqrt(l_eigs + m_val * m_val)
    f_mat = u_eig.T @ (fv[:, None] * u_eig)
    r_mat = _herm(p_proj.T @ x0[1] @ p_proj)
    g_diag = _diag_spin(_tr_diag(p_proj.T @ x0[2] @ p_proj), n)
    g_v = (f_mat * f_mat).sum(axis=1)
    y1 = u_eig.T @ y0[1].real @ u_eig
    y2 = _tr_diag(u_eig.T @ y0[2].real @ u_eig)
    c1 = y1 + 0.5 * (l_eigs[:, None] + l_eigs[None, :] + 4.0 * m_val * m_val) * f_mat
    c2 = 0.5 * (l_eigs * g_v + (f_mat * f_mat) @ l_eigs) + y2 + 2.0 * (f_mat * y1).sum(axis=1) + 4.0 * m_val * m_val * g_v
    bos = float(c2 @ (1.0 / e_en) - np.sum((c1 ** 2) / (e_en[:, None] * e_en[None, :] * (e_en[:, None] + e_en[None, :]))))
    c_s = np.repeat(np.sqrt((e_en + m_val) / (2.0 * e_en)), 4)
    v_s = np.repeat(np.sqrt((e_en - m_val) / (2.0 * e_en)), 4)
    trans = _abs2(v_s[:, None] * r_mat * c_s[None, :] - c_s[:, None] * np.kron(f_mat, np.eye(4)) * v_s[None, :])
    spin = float(
        e_en @ (g_v + g_diag)
        + np.sum(_compress_spin(trans, n) * ((e_en[:, None] - e_en[None, :]) ** 2) / (e_en[:, None] + e_en[None, :]))
    )
    h_pp_sym = (bos - spin) / (vol * q * q)
    h_pp_lin = ((bos - float(y2 @ (1.0 / e_en)) - float(((l_eigs + 2.0 * m_val * m_val) / e_en) @ g_v))
                - (spin - float(e_en @ (g_v + g_diag)))) / (vol * q * q)
    h_pp_fill_extra = float(m_val * np.sum(g_v - g_diag)) / (vol * q * q)

    def eval_stat(psi_val: float) -> np.ndarray:
        fv_c, x_c, y_c = _slicing_geom_nd(mesh, psi_val, 1.0, q, endpoint=True)
        xe, u_x = la.eigh(x_c[0])
        ye, u_y = la.eigh(y_c[0].real)
        ex = np.sqrt(xe + m_val * m_val)
        ey = np.sqrt(ye + m_val * m_val)
        v_t = _tr_diag(u_x.conj().T @ (np.repeat(fv_c, 4)[:, None] * u_x))
        r_t = _tr_diag(u_x.conj().T @ x_c[1] @ u_x) / xe
        c_t = _tr_diag(u_y.T @ (fv_c[:, None] * u_y))
        d_t = _tr_diag(u_y.T @ y_c[1].real @ u_y)
        g_e = 2.0 * (float(np.sum(ey)) - float(np.sum(ex)) / 4.0)
        dp = float(np.sum((d_t + (ye + 2.0 * m_val * m_val) * c_t) / ey) - 0.25 * np.sum(ex * (v_t + r_t)))
        ex_tr = float(0.25 * m_val * np.sum(v_t - r_t))
        return np.array([g_e, dp, ex_tr]) / (vol * q * q)

    m_p = eval_stat(eps)
    m_m = eval_stat(-eps)
    h_ps_sym = float((m_p[1] - m_m[1]) / (2.0 * eps))
    h_ss_sym = float((m_p[0] + m_m[0]) / (eps * eps))
    h_ps_fill = h_ps_sym + float((m_p[2] - m_m[2]) / (2.0 * eps))
    return {
        "H_pp_sym": h_pp_sym,
        "H_pp_linear_N": h_pp_lin,
        "tadpole_log_minus_linear_N": h_pp_sym - h_pp_lin,
        "H_ps_sym": h_ps_sym,
        "H_ss_sym": h_ss_sym,
        "gamma_sym": float(-h_ps_sym / h_ss_sym),
        "gamma_filled": float(-h_ps_fill / h_ss_sym),
        "filled_extra_H_pp": h_pp_fill_extra,
    }


def run_gate3(mesh_cache: dict[tuple[int, int, int], dict[str, Any]]) -> dict[str, Any]:
    m_ref = 0.8
    a_params = (1.4, 2.4, 3.2)

    # Gate 3A: Normal_Bracket across 3D (64, 216, 512) and 4D (96, 192, 320 x 2) + Image_CAR
    nb_rows = []
    for key in ((3, 64, 7410000), (3, 216, 7410001), (3, 512, 7410002),
                (4, 96, 7310000), (4, 192, 7310001), (4, 320, 7310002), (4, 320, 7310102)):
        d, n_s, seed = key
        res = _normal_bracket_test(mesh_cache[key], m_ref)
        nb_rows.append({"d": d, "n_sites": n_s, "seed": seed, **res})
    img_car = _image_car_1d_control()

    # Gate 3B: 4+1D (L=[8,3,3,3], L_tau=3) Verification + full 8n check at N=48
    mesh_4d_48 = s10n.make_relaxed_nd_mesh(4, 48, np.array([8.0, 3.0, 3.0, 3.0]), 7310048, n_lloyd=8)
    fd_err_4d_48_ep = _direct_full_8n_lapse_crosscheck(mesh_4d_48, 3.0, 1.4, m_ref, endpoint=True, h_fd=0.001)
    fd_err_4d_48_ct = _direct_full_8n_lapse_crosscheck(mesh_4d_48, 3.0, 1.4, m_ref, endpoint=False, h_fd=0.001)
    if max(fd_err_4d_48_ep, fd_err_4d_48_ct) > 5e-4:
        raise RuntimeError(f"4D N=48 full-8n FD cross-check failed: {fd_err_4d_48_ep}, {fd_err_4d_48_ct}")

    g3b_by_n = {}
    for n_s, seed in ((96, 7310000), (192, 7310001), (320, 7310002)):
        mesh = mesh_cache[(4, n_s, seed)]
        g3b_by_n[f"N{n_s}"] = {
            "seed": seed,
            "tilt_second": _eval_tilt_second_nd(mesh, 3.0, a_params, m_ref),
            "static_lapse_endpoint": _eval_static_lapse_nd(mesh, 3.0, a_params, m_ref, b_comp=1.0, endpoint=True),
            "static_lapse_centroid_a14": _eval_static_lapse_nd(mesh, 3.0, (1.4,), m_ref, b_comp=1.0, endpoint=False)["a1.4"],
            "bare_gravity": _eval_bare_gravity_nd(mesh, m_ref),
        }

    # Gate 3C: DECISIVE 3+1D Joint Continuum Refinement (N=64 -> 216 -> 512, L=[8,4,4], L_tau=4)
    # Verify Spin(3) Rodrigues unitarity + direct full 8n FD cross-check at N=64!
    mesh_3d_64 = mesh_cache[(3, 64, 7410000)]
    fd_err_3d_64_ep = _direct_full_8n_lapse_crosscheck(mesh_3d_64, 4.0, 1.4, m_ref, endpoint=True, h_fd=0.001)
    fd_err_3d_64_ct = _direct_full_8n_lapse_crosscheck(mesh_3d_64, 4.0, 1.4, m_ref, endpoint=False, h_fd=0.001)
    if max(fd_err_3d_64_ep, fd_err_3d_64_ct) > 5e-4:
        raise RuntimeError(f"3D N=64 full-8n FD cross-check failed: {fd_err_3d_64_ep}, {fd_err_3d_64_ct}")

    g3c_by_n = {}
    for n_s, seed in ((64, 7410000), (216, 7410001), (512, 7410002)):
        mesh = mesh_cache[(3, n_s, seed)]
        ell = float((128.0 / float(n_s)) ** (1.0 / 3.0))
        g3c_by_n[f"N{n_s}"] = {
            "seed": seed,
            "ell": ell,
            "tilt_second": _eval_tilt_second_nd(mesh, 4.0, a_params, m_ref),
            "static_lapse_endpoint": _eval_static_lapse_nd(mesh, 4.0, a_params, m_ref, b_comp=1.0, endpoint=True),
            "static_lapse_centroid": _eval_static_lapse_nd(mesh, 4.0, (1.4, 3.2), m_ref, b_comp=1.0, endpoint=False),
            "bare_gravity": _eval_bare_gravity_nd(mesh, m_ref),
        }

    return {
        "gate3A_normal_bracket_and_image_car": {
            "normal_bracket_rows": nb_rows,
            "image_car_1d_control": img_car,
        },
        "gate3B_4plus1d_slicing_verification": {
            "L_spatial": [8.0, 3.0, 3.0, 3.0],
            "L_tau": 3.0,
            "full_8n_fd_check_N48_endpoint_max_diff_over_T": fd_err_4d_48_ep,
            "full_8n_fd_check_N48_centroid_max_diff_over_T": fd_err_4d_48_ct,
            "by_N": g3b_by_n,
        },
        "gate3C_3plus1d_joint_continuum_refinement": {
            "L_spatial": [8.0, 4.0, 4.0],
            "L_tau": 4.0,
            "full_8n_fd_check_N64_endpoint_max_diff_over_T": fd_err_3d_64_ep,
            "full_8n_fd_check_N64_centroid_max_diff_over_T": fd_err_3d_64_ct,
            "by_N": g3c_by_n,
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[S11N] Running Gate 1A: 4+1D SmoothK0 reflection-positivity obstruction...", flush=True)
    g1a = run_gate1a_tt_reflection()

    print("[S11N] Running Gate 1B & Gate 2: Unfiltered TT, continuum 1/d, zero-SmoothK0 IR PV, & discrete-time control...", flush=True)
    g1b, g2, mesh_cache = run_gate1b_and_gate2()

    print("[S11N] Running Gate 3: Normal_Bracket, 4+1D slicing verification, & 3+1D N=64->512 refinement...", flush=True)
    g3 = run_gate3(mesh_cache)

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "research/substructure_gates/tier1/s11n_uv_stress_and_slicing.py",
        "elapsed_sec": elapsed,
        "gate1A_smoothk0_reflection_obstruction": g1a,
        "gate1B_unfiltered_tt_and_controls": g1b,
        "gate2_anisotropic_cutoff_and_rp_uv_routes": g2,
        "gate3_slicing_and_3d_refinement": g3,
    }
    out_path = ROOT / "research" / "substructure_gates" / "results" / "s11n_uv_stress_and_slicing.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"[S11N] Completed in {elapsed:.2f} s -> {out_path}", flush=True)
    # Compact physics summary to stdout
    print("--- Gate 2B: Zero-SmoothK0 UV-Subtracted IR PV Ratios on Moving-Image P1 ---", flush=True)
    for r in g2["gate2B_moving_image_p1_zero_smoothk0_ir_and_contact"]:
        pv08 = r["three_mass_pv_zero_SmoothK0"]["m0_0.8"]
        hm = r["heavy_mass_m50_contact_vs_continuum_lichnerowicz"]
        print(
            f"  d={r['d']} N={r['n_sites']:3d} seed={r['seed']}: "
            f"raw={r['P1_unfiltered_m08_ratio']:.4f} (cont_1/d={r['continuum_spatial_only_m08_ratio']:.4f}) | "
            f"2mass(0.4,0.8)={r['two_mass_04_08']['ratio']:.4f} | "
            f"3mass_PV(0.8)={pv08['ratio_P1_pv']:.4f} (T/inf={pv08['T_pv_over_cont_inf']:.3f}, S/inf={pv08['S_pv_over_cont_inf']:.3f}) | "
            f"heavy_Lich={hm['P1_over_continuum_lichnerowicz']:.4f}",
            flush=True,
        )
    print("--- Gate 2C: Discrete-Time Lattice Controls (AP Loop vs Vacuum Transfer) ---", flush=True)
    ce = g2["gate2C_reflection_positive_uv_routes"]["discrete_time_lattice_control"]["finite_AP_reflection_positivity_counterexample"]
    print(f"  Finite-AP RP counterexample (N_t={ce['N_t']}, t={ce['t_steps']}): K00={ce['K_00_at_Ltau_over_2']:.3e}, det_K={ce['det_K_finite_AP']:.3e} < 0", flush=True)
    for r in g2["gate2C_reflection_positive_uv_routes"]["discrete_time_lattice_control"]["rows"]:
        print(
            f"  dtau/ell={r['dtau_over_ell']:.4f}: AP_T/S={r['finite_AP_loop_T_over_S']:.6f} "
            f"Vac_T/S={r['vacuum_Linf_loop_T_over_S']:.6f} "
            f"FourErr={r['vacuum_fourier_vs_quad_rel_err']:.2e} "
            f"Vac_OS_det={r['vacuum_transfer_OS_2x2_norm_det']:+.5f} OS_min4={r['vacuum_transfer_OS_4x4_min_eig']:.3e}",
            flush=True,
        )
    print("--- Gate 3C: 3+1D Joint Continuum Refinement (N=64->216->512, L=[8,4,4], L_tau=4) ---", flush=True)
    for ntag in ("N64", "N216", "N512"):
        row = g3["gate3C_3plus1d_joint_continuum_refinement"]["by_N"][ntag]
        t14 = row["tilt_second"]["a1.4"]["Gamma_tilt_second_over_Vq2T"]
        t32 = row["tilt_second"]["a3.2"]["Gamma_tilt_second_over_Vq2T"]
        ep14 = row["static_lapse_endpoint"]["a1.4"]["models"]["project"]
        tg14 = row["static_lapse_endpoint"]["a1.4"]["target"]
        ep32 = row["static_lapse_endpoint"]["a3.2"]["models"]["project"]
        tg32 = row["static_lapse_endpoint"]["a3.2"]["target"]
        bg = row["bare_gravity"]
        print(
            f"  {ntag}: Tilt2(a=1.4/3.2)={t14:+.4f}/{t32:+.4f} | "
            f"EP_a14 gamma={ep14['gamma']:.4f}(tgt {tg14['gamma_target']:.4f}) res={ep14['identity_residual']:.4f} | "
            f"EP_a32 gamma={ep32['gamma']:.4f}(tgt {tg32['gamma_target']:.4f}) res={ep32['identity_residual']:.4f} | "
            f"Bare gamma={bg['gamma_sym']:+.4f} tadpole={bg['tadpole_log_minus_linear_N']:+.5f}",
            flush=True,
        )


if __name__ == "__main__":
    main()
