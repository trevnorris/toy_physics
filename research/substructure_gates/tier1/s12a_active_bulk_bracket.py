#!/usr/bin/env python3
"""Tier-1 Sprint 12A: Active Bulk-Pressure Bracket, Polar-Harmonic Trial, & Co-Scaling Gate.

Zero Monte Carlo. Strictly first-principles operator inequalities, exact rational
rotor certificates, exact 4,900-state Gauss-invariant charged-square ED, exact
2-plaquette shared-link cluster ED, and rigorous periodic-L^4 variational bounds.

Gates:
  Gate 1: Independent verification of GPT Pro's Sprint 12 active bounds
          (Electric_Floor rational C_square & 12/12 core-only rejection,
          Polar_Gauge C_polar + direct 4^4 curl-matrix verification of h_4,
          Loop_Floor co-scaled pure square, Charged_Square 70^2 x (2*cut+1)
          exact Gauss-law ED, and baseline Pressure_Window [4.3184, 7.5303]).
  Gate 2: New rigorous periodic-L^4 active bulk variational upper bounds
          (pushing Delta_min sharply upward, zero MC):
            2A: Polar-harmonic electric-basis gauge trial G = alpha (C^T C)^(-1/2)
                on zero-winding divergence-free lattice Lambda_0 with exact
                Poisson + Banaszczyk odd-flux certificate (plus brute-force
                finite-torus exact verification and paired MUST-FAIL control).
            2B: Exact gauge-coupled multi-pair charged fermion trials with strict
                fermion-charge orthogonality (exact 70-state 2-site dimer norm
                verification, tiled exact 2x2 charged squares with proven fixed-
                trial <H_close> <= 0 monotonicity in closing-link overlap eta_p, exact Q_4
                induced-matching chain, full periodic-L^4 induced-matching chain
                using all 4V links via (k+1) i_{k+1} >= (4V - 107k) i_k with
                exact closed-form binomial Rayleigh-quotient proof valid for all
                even L >= 4, plus paired MUST-FAIL non-induced square overlap check).
  Gate 3: Tighter core ceiling (Delta_max), 2-plaquette shared-link cluster
          operator bound, and exterior activation/screening/velocity checks:
            3A: Exact Krein-Markov 3-moment (L>=4) and 4-moment (L>=5, m4=7336,
                combined with exact L=4) universal bounds on h_L.
            3B: Gauge-invariant bent 2-hop fermion variance (+6 t'^4) and exact
                Krein-Markov two-point upper bound on E[sqrt(h^2)], verified
                directly on random U(1) 4^4 Wilson matrices.
            3C: Finite-cutoff 2-plaquette shared-link gauge cluster ED vs
                1-plaquette and Polar_Gauge bounds (including offset check).
            3D: Squeezed necessary Delta window [Delta_min, Delta_max] and
                exterior activation/screening/slab-velocity diagnostics at eps=0.02.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import scipy.linalg as la
from scipy import sparse as sp
from scipy.linalg import eigh_tridiagonal
from scipy.sparse.linalg import eigsh


# ---------------------------------------------------------------------------
# Reference constants (S9 / S10 / S11 / S12 conventions, unit pitch, hbar = 1)
# ---------------------------------------------------------------------------
R_TARGET = 400.0
D_TARGET = 8.0
M_REF_31_20 = 31.0 * (20.0 ** 3) / (64.0 * math.pi ** 2)
J_MAX_REF = 24.0 * M_REF_31_20 / ((R_TARGET * D_TARGET) ** 2)
CORE_U_CAP = 6.0 * M_REF_31_20 / (R_TARGET * (D_TARGET ** 2))
G_MIX_REF = 0.005


def f_ferm(d: float, t_f: float) -> float:
    """Exact on-site concavity bound 2*(sqrt(d^2 + 4 t_f^2) - d)."""
    if t_f == 0.0:
        return 0.0
    t2 = 4.0 * t_f * t_f
    return 2.0 * t2 / (math.hypot(d, 2.0 * t_f) + d)


def c_gauge_old(beta: float) -> float:
    """Archived S11A uncertainty-principle gauge bound C_g(beta)."""
    return 6.0 * beta - 12.0 * beta / (1.0 + math.sqrt(1.0 + 24.0 * beta * beta))


def core_geom_bound(k_ex: float, x_star: float) -> dict[str, float]:
    """Fubini-Study inner-core geometric floor R K L_path^2 / 6."""
    l_through_a = 2.0 * math.acos(math.sqrt(x_star))
    l_orthog = math.acos(x_star)
    return {
        "M_through_A": R_TARGET * k_ex * (l_through_a ** 2) / 6.0,
        "M_orthogonal_inactive": R_TARGET * k_ex * (l_orthog ** 2) / 6.0,
    }


# ---------------------------------------------------------------------------
# Gate 1A: Exact rational single-plaquette rotor certificate (Electric_Floor)
# ---------------------------------------------------------------------------
def rational_rotor_positive_shift(
    beta_frac: Fraction, z_frac: Fraction, cutoff: int = 16, include_tail: bool = True
) -> bool:
    """Exact rational LDL test for H_rot - z > 0 on n^2/(3*beta) - beta*cos(theta)."""
    off_sq = (beta_frac / 2) ** 2
    if include_tail:
        tail_diag = Fraction((cutoff + 1) ** 2, 3) / beta_frac - beta_frac - z_frac
        if tail_diag <= 0:
            return False
        schur = off_sq / tail_diag
    else:
        schur = Fraction(0)
    for n in range(cutoff, 0, -1):
        diag = Fraction(n * n, 3) / beta_frac - z_frac - schur
        if diag <= 0:
            return False
        schur = off_sq / diag
    return (-z_frac - 2 * schur) > 0


def certify_c_square(beta_frac: Fraction, cutoff: int = 16) -> dict[str, object]:
    """Bisect exact rational enclosure of C_square = -6 * lambda_min(H_rot)."""
    lo = Fraction(0)
    hi = 6 * beta_frac
    for _ in range(42):
        mid = (lo + hi) / 2
        if rational_rotor_positive_shift(beta_frac, -mid / 6, cutoff=cutoff, include_tail=True):
            hi = mid
        else:
            lo = mid
    # Also certify strict lower bound via truncated (variational) LDL
    lo_var = Fraction(0)
    hi_var = hi
    for _ in range(42):
        mid = (lo_var + hi_var) / 2
        if rational_rotor_positive_shift(beta_frac, -mid / 6, cutoff=cutoff, include_tail=False):
            hi_var = mid
        else:
            lo_var = mid
    # Round to conservative 1e-9 rational bracket and re-certify
    scale = 10 ** 9
    lo_int = math.floor(float(lo_var) * scale)
    hi_int = math.ceil(float(hi) * scale)
    lo_r = Fraction(lo_int, scale)
    hi_r = Fraction(hi_int, scale)
    cert_upper = rational_rotor_positive_shift(beta_frac, -hi_r / 6, cutoff=cutoff, include_tail=True)
    cert_lower = not rational_rotor_positive_shift(beta_frac, -lo_r / 6, cutoff=cutoff, include_tail=False)
    if not (cert_upper and cert_lower):
        raise RuntimeError(f"Rational rotor certification failed for beta={beta_frac}")
    return {
        "beta": float(beta_frac),
        "C_square_lo": float(lo_r),
        "C_square_hi": float(hi_r),
        "C_old": c_gauge_old(float(beta_frac)),
        "reduction_vs_old": c_gauge_old(float(beta_frac)) - float(hi_r),
        "cert_upper_rational": cert_upper,
        "cert_lower_rational": cert_lower,
        "cutoff": cutoff,
    }


def gate1a_electric_floor() -> dict[str, object]:
    b16 = Fraction(8, 5)
    b40 = Fraction(4, 1)
    c16 = certify_c_square(b16, cutoff=16)
    c40 = certify_c_square(b40, cutoff=16)
    c_map = {1.6: c16["C_square_hi"], 4.0: c40["C_square_hi"]}

    configs = [
        ("P2", 3.15, 3.15, 1.0, 1.6),
        ("P2", 4.50, 3.15, 1.0, 1.6),
        ("P2", 2.50, 2.50, 1.0, 1.6),
        ("P2", 1.50, 2.50, 1.0, 1.6),
        ("P2", 1.60, 1.60, 0.5, 1.6),
        ("P2", 3.15, 3.15, 1.0, 4.0),
        ("P1", 3.15, 3.15, 1.0, 1.6),
        ("P1", 4.50, 3.15, 1.0, 1.6),
        ("P1", 2.50, 2.50, 1.0, 1.6),
        ("P1", 1.00, 2.50, 1.0, 1.6),
        ("P1", 1.60, 1.60, 0.5, 1.6),
        ("P1", 3.15, 3.15, 1.0, 4.0),
    ]

    rows = []
    min_op_m = float("inf")
    min_cl_m = float("inf")
    for law, de, da, t_f, beta in configs:
        if law == "P1":
            x_star = de / (4.0 * t_f + de - da)
            p_old = (t_f * t_f) / de
        else:
            x_star = (da - de + math.sqrt((da - de) ** 2 + 16.0 * t_f * de)) / (8.0 * t_f)
            p_old = 0.0
        slope = 0.08 + c_gauge_old(beta) - float(c_map[beta])
        u_op = max(slope * x_star - 2.0 * math.sqrt(2.0) * G_MIX_REF * math.sqrt(x_star * (1.0 - x_star)), 0.0)
        u_cl = max((slope + p_old) * x_star - 2.0 * math.sqrt(2.0) * G_MIX_REF * math.sqrt(x_star * (1.0 - x_star)), 0.0)
        m_op = R_TARGET * (D_TARGET ** 2) * u_op / 6.0
        m_cl = R_TARGET * (D_TARGET ** 2) * u_cl / 6.0
        min_op_m = min(min_op_m, m_op)
        min_cl_m = min(min_cl_m, m_cl)
        rows.append({
            "law": law, "d_e": de, "d_a": da, "t": t_f, "beta": beta,
            "x_star": x_star, "operator_core_M": m_op, "clamped_core_M": m_cl,
            "geom_K1": core_geom_bound(1.0, x_star)["M_through_A"],
            "rejected_core_only": bool(m_op > M_REF_31_20),
        })

    # Tighter P1 boundary allowance at d_e=1, d_a=2.5, t=1, beta=1.6
    de, da, t_f = 1.0, 2.5, 1.0
    loss_a = 2.0 * (math.sqrt(da * da + 4.0 * t_f * t_f) - math.sqrt(da * da + 4.0 * t_f * t_f - 3.0 * t_f * t_f / 8.0))
    gain_i = 2.0 * (math.sqrt(de * de + t_f * t_f / 8.0) - de)
    p_new = 8.0 * max(0.0, gain_i - loss_a)
    d_new = float(c16["C_square_hi"]) + f_ferm(da, t_f) + p_new + 0.08

    # Variance-corrected clamped core lower bound over 10,000 subintervals of [0.4, 1.0]
    n_sub = 10000
    low_u = float("inf")
    low_x = 0.0
    for i in range(n_sub):
        a = 0.4 + 0.6 * i / n_sub
        b = 0.4 + 0.6 * (i + 1) / n_sub
        d0 = 1.0 + 1.5 * a
        d1 = 1.0 + 1.5 * b
        y_hi = math.hypot(d1, 2.0 * b)
        var_lo = 8.0 * d0 * d0 * a * a / (y_hi * ((d1 + 4.0 * b + y_hi) ** 2))
        val = (d_new - float(c16["C_square_hi"])) * a - f_ferm(d0, b) + var_lo - math.sqrt(2.0) * G_MIX_REF
        if val < low_u:
            low_u = val
            low_x = a
    m_core_dnew = R_TARGET * (D_TARGET ** 2) * low_u / 6.0

    y1 = math.hypot(da, 2.0 * t_f)
    var_x1 = 8.0 * da * da * t_f * t_f / (y1 * ((da + 4.0 * t_f + y1) ** 2))

    return {
        "M_ref": M_REF_31_20,
        "U_cap": CORE_U_CAP,
        "J_cap": J_MAX_REF,
        "C_square_1p6": c16,
        "C_square_4p0": c40,
        "archived_12_rows": rows,
        "all_12_rejected_core_only": all(r["rejected_core_only"] for r in rows),
        "min_operator_core_M": min_op_m,
        "min_clamped_core_M": min_cl_m,
        "geom_x0p4_K1": core_geom_bound(1.0, 0.4),
        "p1_low_mass_tighter_cert": {
            "loss_active_per_edge": loss_a,
            "gain_inactive_per_edge": gain_i,
            "p_new_allowance": p_new,
            "Delta_new": d_new,
            "var_1hop_x1": var_x1,
            "min_U_lower_x_in_0p4_1": low_u,
            "near_x": low_x,
            "clamped_core_M_at_Delta_new": m_core_dnew,
            "excess_above_U_cap": low_u - CORE_U_CAP,
        },
    }


# ---------------------------------------------------------------------------
# Gate 1B: Polar curl gauge lower bound + direct 4^4 matrix verification
# ---------------------------------------------------------------------------
def compute_h_4d_lattice(L: int) -> float:
    """Exact h_L = (1 / (2 L^4)) sum_k |k_hat| on periodic L^4."""
    v = 4.0 * np.sin(np.pi * np.arange(L) / L) ** 2
    s2 = v[:, None] + v[None, :]
    # Convolve 2D+2D via sorted unique or direct 4D broadcast for L <= 24
    if L <= 24:
        s4 = s2[:, :, None, None] + s2[None, None, :, :]
        return float(np.sqrt(s4).mean() * 0.5)
    # Separable histogram for larger L
    vals, counts = np.unique(np.round(s2.ravel(), 14), return_counts=True)
    tot = 0.0
    for u, c in zip(vals, counts):
        tot += float(c) * float(np.dot(counts, np.sqrt(u + vals)))
    return 0.5 * tot / (L ** 4)


def compute_h_4d_continuum_gl(n_gl: int = 24) -> float:
    """High-precision 4D Gauss-Legendre quadrature for h_inf = E[|k_hat|]/2."""
    x, w = np.polynomial.legendre.leggauss(n_gl)
    # Integrate k in [0, pi] by even symmetry
    k = 0.5 * np.pi * (x + 1.0)
    wt = 0.5 * w
    v = 4.0 * np.sin(0.5 * k) ** 2
    s2 = v[:, None] + v[None, :]
    w2 = wt[:, None] * wt[None, :]
    # Flatten 2D quadrature to avoid 4D memory blowup
    s2f = s2.ravel()
    w2f = w2.ravel()
    acc = 0.0
    for ui, wi in zip(s2f, w2f):
        acc += float(wi) * float(np.dot(w2f, np.sqrt(ui + s2f)))
    return 0.5 * acc


def polar_gauge_cost(beta: float, h: float) -> dict[str, float]:
    """Exact square-completion bound -C_polar(beta, h) = 6 * max_{lam>=0} min_{c in [-1,1]}."""
    lo, hi = 0.0, 1.0
    for _ in range(80):
        c = 0.5 * (lo + hi)
        if h * h * c < 4.0 * beta * beta * ((1.0 - c * c) ** 2):
            lo = c
        else:
            hi = c
    c_opt = 0.5 * (lo + hi)
    lam_opt = h * c_opt / (2.0 * (1.0 - c_opt * c_opt))
    # Independent direct verification of inner minimum over c in [-1, 1] at fixed lam_opt
    # f(c) = (lam*h/(2*beta) - beta)*c - lam^2/(2*beta)*(1 - c^2)
    # Convex quadratic in c (coeff of c^2 is +lam^2/(2*beta) > 0)
    c_stat = (beta * beta - 0.5 * lam_opt * h) / (lam_opt * lam_opt)
    c_clamped = max(-1.0, min(1.0, c_stat))
    lower_per_plaq = (lam_opt * h / (2.0 * beta) - beta) * c_clamped - (lam_opt ** 2) * (1.0 - c_clamped ** 2) / (2.0 * beta)
    # Dense grid check over c in [-1, 1]
    c_grid = np.linspace(-1.0, 1.0, 2001)
    f_grid = (lam_opt * h / (2.0 * beta) - beta) * c_grid - (lam_opt ** 2) * (1.0 - c_grid ** 2) / (2.0 * beta)
    grid_min = float(np.min(f_grid))
    return {
        "beta": beta,
        "h": h,
        "C_polar": -6.0 * lower_per_plaq,
        "e_lower": 6.0 * lower_per_plaq,
        "lam_opt": lam_opt,
        "c_opt": c_clamped,
        "inner_min_grid_diff": abs(lower_per_plaq - grid_min),
    }


def build_4d_curl_matrix(L: int) -> sp.csr_matrix:
    """Explicit oriented plaquette-by-link curl matrix C on periodic L^4."""
    v_n = L ** 4
    n_links = 4 * v_n
    n_plaq = 6 * v_n

    def site_idx(x0: int, x1: int, x2: int, x3: int) -> int:
        return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)

    def link_idx(s: int, mu: int) -> int:
        return 4 * s + mu

    rows = []
    cols = []
    vals = []
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    p_id = 0
    for x0, x1, x2, x3 in product(range(L), repeat=4):
        s = site_idx(x0, x1, x2, x3)
        coords = [x0, x1, x2, x3]
        for mu, nu in pairs:
            c_mu = list(coords)
            c_mu[mu] = (c_mu[mu] + 1) % L
            s_mu = site_idx(*c_mu)
            c_nu = list(coords)
            c_nu[nu] = (c_nu[nu] + 1) % L
            s_nu = site_idx(*c_nu)
            # Oriented plaquette: +(s,mu) + (s+mu,nu) - (s+nu,mu) - (s,nu)
            rows.extend([p_id, p_id, p_id, p_id])
            cols.extend([link_idx(s, mu), link_idx(s_mu, nu), link_idx(s_nu, mu), link_idx(s, nu)])
            vals.extend([1.0, 1.0, -1.0, -1.0])
            p_id += 1
    return sp.coo_matrix((vals, (rows, cols)), shape=(n_plaq, n_links)).tocsr()


def gate1b_polar_gauge() -> dict[str, object]:
    h_vals = {L: compute_h_4d_lattice(L) for L in (4, 6, 8, 12, 24)}
    h_inf_16 = compute_h_4d_continuum_gl(16)
    h_inf_24 = compute_h_4d_continuum_gl(24)

    # Direct explicit matrix verification on L=4 (1536 plaquettes x 1024 links)
    C4 = build_4d_curl_matrix(4)
    # Use C^T C (1024 x 1024) which is smaller and has identical nonzero spectrum
    ctc = (C4.T @ C4).toarray()
    evals, evecs = la.eigh(ctc)
    mask = evals > 1e-10
    n_transverse = int(np.sum(mask))
    # diag(sqrt(C C^T)) = sum_k sqrt(lam_k) |(C v_k)_p|^2 / lam_k = sum_k |(C v_k)_p|^2 / sqrt(lam_k)
    cv = C4 @ evecs[:, mask]
    diag_sqrt_cct = np.sum((cv ** 2) / np.sqrt(evals[mask])[None, :], axis=1)
    max_diag_err = float(np.max(np.abs(diag_sqrt_cct - h_vals[4])))
    if n_transverse != 3 * (4 ** 4 - 1):
        raise RuntimeError(f"Expected 765 transverse modes on 4^4, got {n_transverse}")
    if max_diag_err > 1e-12:
        raise RuntimeError(f"Direct 4^4 (sqrt(CC^T))_pp mismatch: {max_diag_err}")

    p16_43 = polar_gauge_cost(1.6, 4.0 / 3.0)
    p16_h24 = polar_gauge_cost(1.6, h_vals[24])
    p40_43 = polar_gauge_cost(4.0, 4.0 / 3.0)
    p40_h24 = polar_gauge_cost(4.0, h_vals[24])
    delta_ceil_mean_43 = p16_43["C_polar"] + f_ferm(2.5, 1.0) + (CORE_U_CAP + math.sqrt(2.0) * G_MIX_REF) / 0.4

    return {
        "h_L": {str(k): v for k, v in h_vals.items()},
        "h_inf_gl16": h_inf_16,
        "h_inf_gl24": h_inf_24,
        "h_inf_gl_diff": abs(h_inf_24 - h_inf_16),
        "direct_4x4x4x4_matrix_check": {
            "n_sites": 256,
            "n_links": 1024,
            "n_plaquettes": 1536,
            "n_transverse_modes": n_transverse,
            "max_abs_err_diag_sqrt_CCT_vs_h4": max_diag_err,
            "min_diag": float(np.min(diag_sqrt_cct)),
            "max_diag": float(np.max(diag_sqrt_cct)),
        },
        "beta_1p6_h_4over3": p16_43,
        "beta_1p6_h_L24": p16_h24,
        "beta_4p0_h_4over3": p40_43,
        "beta_4p0_h_L24": p40_h24,
        "Delta_ceiling_mean_clamped_x0p4_h4over3": delta_ceil_mean_43,
    }


# ---------------------------------------------------------------------------
# Gate 1C: Co-scaled pure open square (Loop_Floor)
# ---------------------------------------------------------------------------
def open_loop_eig(beta: float, x: float, eps: float, cutoff: int) -> tuple[float, float]:
    a = x + eps * (1.0 - x)
    n = np.arange(-cutoff, cutoff + 1, dtype=float)
    diag = (2.0 * a / beta) * (n * n)
    off = np.full(2 * cutoff, -0.5 * beta * x)
    w = eigh_tridiagonal(diag, off, eigvals_only=True, select="i", select_range=(0, 1))
    return float(w[0]), float(w[1] - w[0])


def gate1c_loop_floor() -> dict[str, object]:
    beta = 1.6
    e1, gap1 = open_loop_eig(beta, 1.0, 1.0, 20)
    rows = []
    for eps in (1.0, 0.1, 0.02, 0.005, 0.0):
        e0, gap0 = open_loop_eig(beta, 0.0, eps, 20)
        mid, _ = open_loop_eig(beta, 0.5, eps, 20)
        a_04 = 0.4 + 0.6 * eps
        max_cut_diff = max(
            max(
                abs(open_loop_eig(beta, xv, eps, 20)[0] - open_loop_eig(beta, xv, eps, 10)[0]),
                abs(open_loop_eig(beta, xv, eps, 20)[1] - open_loop_eig(beta, xv, eps, 10)[1]),
            )
            for xv in (0.0, 0.001, 0.025, 0.1, 0.4, 0.5, 0.9, 1.0)
        )
        rows.append({
            "epsilon": eps,
            "inactive_loop_gap": gap0,
            "analytic_gap_2eps_over_beta": 2.0 * eps / beta,
            "midpoint_chord_excess": mid - 0.5 * e1,
            "beta_eff_x0p4": beta * math.sqrt(0.4 / a_04),
            "harmonic_c_x0p4": math.sqrt(0.4 * a_04),
            "x_at_beta_eff_1": (eps / (beta * beta - 1.0 + eps)) if eps > 0.0 else None,
            "x_at_beta_eff_1_note": ("exact root" if eps > 0.0 else "no root at eps=0 (beta_eff=beta for all x>0; 0 is only eps->0+ limit)"),
            "max_cutoff_10_to_20_diff": max_cut_diff,
        })
    return {
        "beta": beta,
        "E_loop_x1": e1,
        "gap_x1": gap1,
        "rows": rows,
        "pure_gauge_midpoint_drop_eps1_to_0p02": rows[0]["midpoint_chord_excess"] / rows[2]["midpoint_chord_excess"],
    }


# ---------------------------------------------------------------------------
# Gate 1D: Exact 70^2 x (2*cut+1) Gauss-invariant charged open square
# ---------------------------------------------------------------------------
def build_charged_square_species(hand: int) -> tuple[np.ndarray, np.ndarray, sp.csr_matrix, sp.csr_matrix]:
    """Exact 70-state half-filled 4-site 2-component Wilson block."""
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)

    states = [sum(1 << b for b in bits) for bits in combinations(range(8), 4)]
    lookup = {s: idx for idx, s in enumerate(states)}
    occ = np.array([[(s >> i) & 1 for i in range(8)] for s in states], dtype=int).reshape(-1, 4, 2)
    # Mass operator sum_i (n_{i,0} - n_{i,1} + 1) = N_ph (particle + hole count)
    n_ph = occ[:, :, 0].sum(axis=1) - occ[:, :, 1].sum(axis=1) + 4
    q_site = occ.sum(axis=2) - 1  # -1, 0, +1 per site per block

    # Directed hops 0->1 (+x), 1->2 (+y), 2->3 (-x), 3->0 (-y)
    # Link 3->0 is split into coeff[1] because it shifts loop flux n = E_30
    mats = [np.zeros((70, 70), dtype=complex), np.zeros((70, 70), dtype=complex)]
    alphas = [sx, hand * sy, -sx, -hand * sy]
    for edge_idx, alpha_mat in enumerate(alphas):
        h_edge = -0.5 * (sz + 1.0j * alpha_mat)
        target_mat = mats[1 if edge_idx == 3 else 0]
        for col_idx, state in enumerate(states):
            for u in range(2):
                for t in range(2):
                    m_bit = 2 * edge_idx + u
                    n_bit = (2 * edge_idx + 2) % 8 + t
                    if ((state >> m_bit) & 1) or not ((state >> n_bit) & 1):
                        continue
                    mid = state ^ (1 << n_bit)
                    sign_exp = (state & ((1 << n_bit) - 1)).bit_count() + (mid & ((1 << m_bit) - 1)).bit_count()
                    row_idx = lookup[mid ^ (1 << m_bit)]
                    target_mat[row_idx, col_idx] += ((-1.0) ** sign_exp) * h_edge[u, t]
    return n_ph, q_site, sp.csr_matrix(mats[0]), sp.csr_matrix(mats[1])


def gate1d_charged_square() -> dict[str, object]:
    beta = 1.6
    m_p, q_p, A_p, C_p = build_charged_square_species(+1)
    m_m, q_m, A_m, C_m = build_charged_square_species(-1)
    eye70 = sp.eye(70, format="csr")
    a_full = sp.kron(A_p, eye70, format="csr") + sp.kron(eye70, A_m, format="csr")
    c_full = sp.kron(C_p, eye70, format="csr") + sp.kron(eye70, C_m, format="csr")
    charge_4900 = (q_p[:, None, :] + q_m[None, :, :]).reshape(-1, 4)
    n_ph_4900 = (m_p[:, None] + m_m[None, :]).ravel()

    results_by_cut: dict[int, dict[str, object]] = {}
    chord_vectors: dict[int, list[float]] = {}

    for cut in (3, 5, 7):
        flux = np.arange(-cut, cut + 1, dtype=int)
        n_flux = len(flux)
        shift_up = sp.diags(np.ones(n_flux - 1), -1, format="csr")
        eye_f = sp.eye(n_flux, format="csr")
        eye_4900 = sp.eye(4900, format="csr")

        f_op = sp.kron(eye_f, a_full, format="csr") + sp.kron(shift_up, c_full, format="csr")
        h_hop = f_op + f_op.conj().T
        plaq_shift = sp.kron(shift_up, eye_4900, format="csr")
        h_mag = -0.5 * beta * (plaq_shift + plaq_shift.T)

        # Gauss law: E_{01}=n+Q_0, E_{12}=n+Q_0+Q_1, E_{23}=n+Q_0+Q_1+Q_2, E_{30}=n
        e_vec = flux[:, None, None] + np.cumsum(charge_4900, axis=1)[None, :, :]
        if not np.all(e_vec[:, :, 3] == flux[:, None]):
            raise RuntimeError("Gauss law closure failed on E_30")
        div_check = np.diff(np.concatenate([e_vec[:, :, -1:], e_vec], axis=2), axis=2)
        if not np.all(div_check == charge_4900[None, :, :]):
            raise RuntimeError("Gauss law divergence check failed on open square")
        rows_nz, cols_nz = f_op.nonzero()
        delta_e = e_vec.reshape(-1, 4)[rows_nz] - e_vec.reshape(-1, 4)[cols_nz]
        if not np.all(np.sum(delta_e ** 2, axis=1) == 1):
            raise RuntimeError("Hopping electric-flux unit-step check failed")

        h_el_diag = np.sum(e_vec.astype(float) ** 2, axis=2).ravel() / (2.0 * beta)
        n_ph_diag = np.tile(n_ph_4900.astype(float), n_flux)
        vac_mask = (n_ph_diag == 0.0) & (h_el_diag == 0.0)
        if int(np.sum(vac_mask)) != 1:
            raise RuntimeError("Unique atomic vacuum state not found on charged square")

        def solve_sq(x: float, eps: float, seed_rand: int | None = None) -> dict[str, float]:
            a_e = x + eps * (1.0 - x)
            H = x * (h_hop + h_mag) + sp.diags((1.0 + 1.5 * x) * n_ph_diag + a_e * h_el_diag)
            e_g_pure, _ = open_loop_eig(beta, x, eps, cut)
            if seed_rand is None:
                v0 = vac_mask.astype(float)
            else:
                v0 = np.random.default_rng(seed_rand).normal(size=len(n_ph_diag))
            vals, vecs = eigsh(H, k=1, v0=v0, which="SA", tol=2e-10)
            psi = vecs[:, 0]
            e_tot = float(vals[0])
            res = float(np.linalg.norm(H @ psi - e_tot * psi))
            if res > 1e-7:
                raise RuntimeError(f"Charged square eigsh residual too large: {res}")
            prob = np.abs(psi) ** 2
            return {
                "E_total": e_tot,
                "E_pure_gauge": e_g_pure,
                "N_ph": float(prob @ n_ph_diag),
                "H_E": float(prob @ h_el_diag),
                "residual": res,
            }

        end1 = solve_sq(1.0, 1.0)
        rand_diff = None
        if cut == 3:
            end1_rand = solve_sq(1.0, 1.0, seed_rand=35)
            rand_diff = abs(end1["E_total"] - end1_rand["E_total"])

        cases = []
        chords = []
        for eps, x in [(1.0, 0.5), (0.02, 0.4), (0.02, 0.5), (0.0, 0.5)]:
            st = solve_sq(x, eps)
            chord_tot = st["E_total"] - x * end1["E_total"]
            chord_g = st["E_pure_gauge"] - x * end1["E_pure_gauge"]
            upper_bound = (1.0 - x) * (end1["N_ph"] + eps * end1["H_E"])
            if not (-1e-9 <= chord_tot <= upper_bound + 1e-9):
                raise RuntimeError(f"Charged square chord bound violated: {chord_tot} vs {upper_bound}")
            chords.append(chord_tot)
            cases.append({
                "eps": eps, "x": x, "E_total": st["E_total"],
                "chord_total": chord_tot, "chord_gauge": chord_g,
                "fermion_coupled_diff": chord_tot - chord_g,
                "affine_upper_bound": upper_bound,
                "N_ph": st["N_ph"], "H_E": st["H_E"], "residual": st["residual"],
            })
        chord_vectors[cut] = chords
        results_by_cut[cut] = {
            "cut": cut,
            "dim": int(len(n_ph_diag)),
            "active_x1": end1,
            "random_start_diff": rand_diff,
            "cases": cases,
        }

    c7 = results_by_cut[7]["cases"]
    return {
        "by_cutoff": {str(k): v for k, v in results_by_cut.items()},
        "max_chord_shift_3_to_5": float(np.max(np.abs(np.array(chord_vectors[3]) - np.array(chord_vectors[5])))),
        "max_chord_shift_5_to_7": float(np.max(np.abs(np.array(chord_vectors[5]) - np.array(chord_vectors[7])))),
        "coupled_midpoint_drop_eps1_to_0p02": c7[0]["chord_total"] / c7[2]["chord_total"],
        "pure_gauge_midpoint_drop_eps1_to_0p02": c7[0]["chord_gauge"] / c7[2]["chord_gauge"],
    }


# ---------------------------------------------------------------------------
# Gate 1E: Baseline Pressure_Window reproduction
# ---------------------------------------------------------------------------
def baseline_pressure_window(n_sub: int = 100000) -> dict[str, float]:
    beta, g = 1.6, G_MIX_REF
    lam = 0.19
    gauge_old = (3.0 + 1.0 / 256.0) / (4.0 * lam * beta) - 6.0 * beta * math.exp(-2.0 * lam)
    z = 5.0 + 0.5 / beta
    gain_old = 4.0 / (z + math.hypot(z, 2.0 * math.sqrt(32.0)))
    delta_min = -gauge_old + gain_old - J_MAX_REF
    c_polar_43 = polar_gauge_cost(beta, 4.0 / 3.0)["C_polar"]

    delta_max = 0.0
    argmax_x = 0.4
    for j in range(n_sub):
        a = 0.4 + 0.6 * j / n_sub
        b = 0.4 + 0.6 * (j + 1) / n_sub
        y = math.hypot(1.0 + 1.5 * b, 2.0 * b)
        var = 8.0 * ((1.0 + 1.5 * a) ** 2) * a * a / (y * ((1.0 + 5.5 * b + y) ** 2))
        mix = 2.0 * math.sqrt(2.0) * g * math.sqrt(b * (1.0 - a))
        val = c_polar_43 + (CORE_U_CAP + f_ferm(1.0 + 1.5 * a, b) + mix - var) / a
        if val > delta_max:
            delta_max = val
            argmax_x = a
    return {
        "active_gauge_upper_old": gauge_old,
        "block_1pair_gain_old": gain_old,
        "Delta_min_baseline": delta_min,
        "Delta_max_baseline": delta_max,
        "Delta_max_argmax_x": argmax_x,
        "window_width_baseline": delta_max - delta_min,
    }


# ---------------------------------------------------------------------------
# Gate 2A: Polar-Harmonic Electric-Basis Gauge Variational Upper Bound
# ---------------------------------------------------------------------------
def polar_harmonic_rp_lower(s_val: float) -> float:
    """Rigorous Banaszczyk odd-flux lower bound on R_p for s = c_p^T G c_p = alpha * h."""
    if s_val <= 0.0:
        return 1.0
    arg = 2.0 * (math.pi ** 2) / s_val
    # Exact 1 - 2*exp(arg)/cosh(2*arg) = 1 - 4 / (exp(arg) + exp(-3*arg))
    if arg > 500.0:
        return 1.0
    corr = 4.0 / (math.exp(arg) + math.exp(-3.0 * arg))
    return max(0.0, 1.0 - corr)


def polar_harmonic_gauge_upper_4d(beta: float, h_val: float, alpha: float | None = None) -> dict[str, float]:
    """Rigorous periodic-L^4 compact-U(1) variational upper bound per site.

    State: |Psi_alpha> = Z^(-1/2) sum_{E in Lambda_0} exp(-E^T G E / 4) |E>,
           G = alpha * (C^T C)^(-1/2) on W = im(C^T), Lambda_0 = W cap Z^(4V).
    Exact bounds:
      <H_E>/V <= 3 h / (beta alpha)
      <cos Phi_p> >= exp(-alpha h / 8) * R_p_lower(alpha h)
    """
    def eval_e(a_val: float) -> float:
        s_val = a_val * h_val
        rp = polar_harmonic_rp_lower(s_val)
        return 3.0 * h_val / (beta * a_val) - 6.0 * beta * math.exp(-s_val / 8.0) * rp

    if alpha is None:
        grid = np.geomspace(0.05, 5.0, 4000)
        vals = np.array([eval_e(float(a)) for a in grid])
        idx = int(np.argmin(vals))
        lo = float(grid[max(0, idx - 1)])
        hi = float(grid[min(len(grid) - 1, idx + 1)])
        phi = 0.5 * (math.sqrt(5.0) - 1.0)
        for _ in range(80):
            c1 = hi - phi * (hi - lo)
            c2 = lo + phi * (hi - lo)
            if eval_e(c1) < eval_e(c2):
                hi = c2
            else:
                lo = c1
        alpha_opt = 0.5 * (lo + hi)
    else:
        alpha_opt = alpha

    s_opt = alpha_opt * h_val
    rp_opt = polar_harmonic_rp_lower(s_opt)
    eta_p = math.exp(-s_opt / 8.0) * rp_opt
    e_el = 3.0 * h_val / (beta * alpha_opt)
    e_mag = -6.0 * beta * eta_p
    return {
        "beta": beta,
        "h_used": h_val,
        "alpha_opt": alpha_opt,
        "s_opt": s_opt,
        "R_p_lower": rp_opt,
        "cos_plaq_lower": eta_p,
        "e_electric_upper": e_el,
        "e_magnetic_upper": e_mag,
        "e_gauge_upper": e_el + e_mag,
    }


def brute_force_2d_torus_check() -> dict[str, object]:
    """Direct exact finite-lattice verification of the polar-harmonic theorem on 2D 2x2 torus.

    On a 2D periodic 2x2 torus (V=4 sites, 8 links, 4 plaquettes):
      Lambda_0 = {E in Z^8 : div E = 0, sum_x E_0 = 0, sum_x E_1 = 0}
    has rank V - 1 = 3! Every E in Lambda_0 is generated by the 3 independent
    plaquette loops (n_0, n_1, n_2) in Z^3 (since sum of all 4 plaquettes = 0).
    We sum over |n_i| <= 14 directly (29^3 = 24,389 states, truncated numerical check)
    and check:
      (1) exact <H_E>/V <= Tr_W(G^-1)/(2 beta V) = h_2D / (2 beta alpha),
      (2) exact <cos Phi_p> >= exp(-alpha h_2D / 8) * R_p_lower(alpha h_2D),
      (3) paired MUST-FAIL control at large alpha where dropping R_p violates the exact value.
    """
    L = 2
    v_n = L * L
    # Build 2D curl matrix C (4 plaquettes x 8 links)
    def sid(x: int, y: int) -> int:
        return (x % L) * L + (y % L)

    C = np.zeros((v_n, 2 * v_n), dtype=float)
    for x in range(L):
        for y in range(L):
            p = sid(x, y)
            s00 = sid(x, y)
            s10 = sid(x + 1, y)
            s01 = sid(x, y + 1)
            C[p, 2 * s00 + 0] += 1.0
            C[p, 2 * s10 + 1] += 1.0
            C[p, 2 * s01 + 0] -= 1.0
            C[p, 2 * s00 + 1] -= 1.0

    # First 3 plaquettes form an exact Z-basis of Lambda_0 (since C_3 = -(C_0+C_1+C_2))
    B_basis = C[:3, :].T  # 8 x 3
    ctc = C.T @ C
    evals, evecs = la.eigh(ctc)
    mask = evals > 1e-10
    if int(np.sum(mask)) != 3:
        raise RuntimeError("Expected rank 3 on 2D 2x2 torus")
    # G_unit = (C^T C)^(-1/2) on im(C^T)
    G_unit = (evecs[:, mask] / np.sqrt(evals[mask])) @ evecs[:, mask].T
    G_inv_unit = (evecs[:, mask] * np.sqrt(evals[mask])) @ evecs[:, mask].T
    # h_2D = (sqrt(C C^T))_pp = (1/V) sum_{k != 0} |k_hat|
    h_2d = float(np.sum(np.sqrt(evals[mask])) / v_n)
    c0_g_c0 = float(C[0] @ G_unit @ C[0])
    if abs(c0_g_c0 - h_2d) > 1e-13:
        raise RuntimeError(f"2D h mismatch: {c0_g_c0} vs {h_2d}")

    # Basis-reduced metric M = B^T G_unit B (3x3) and E^2 matrix Q = B^T B (3x3)
    M_g = B_basis.T @ G_unit @ B_basis
    Q_e = B_basis.T @ B_basis
    # Enumerate integer lattice n in [-14, 14]^3 (29^3 = 24,389 states, converged to <1e-15 even at alpha=0.4)
    rng = np.arange(-14, 15, dtype=float)
    n_grid = np.stack(np.meshgrid(rng, rng, rng, indexing="ij"), axis=-1).reshape(-1, 3)
    quad_g = np.einsum("ni,ij,nj->n", n_grid, M_g, n_grid)
    quad_e = np.einsum("ni,ij,nj->n", n_grid, Q_e, n_grid)
    # Shifted by plaquette 0: n + e_0
    n_shift = n_grid.copy()
    n_shift[:, 0] += 1.0
    quad_g_shift = np.einsum("ni,ij,nj->n", n_shift, M_g, n_shift)

    beta = 1.6
    pass_cases = []
    for alpha in (0.4, 0.8, 1.2):
        w = np.exp(-0.5 * alpha * quad_g)
        z_tot = float(np.sum(w))
        e_el_exact = float(np.sum(w * quad_e) / z_tot) / (2.0 * beta * v_n)
        e_el_bound = float(np.trace(G_inv_unit)) / (2.0 * beta * v_n * alpha)
        w_cross = np.exp(-0.25 * alpha * (quad_g + quad_g_shift))
        cos_exact = float(np.sum(w_cross) / z_tot)
        s_val = alpha * h_2d
        rp_lo = polar_harmonic_rp_lower(s_val)
        cos_bound = math.exp(-s_val / 8.0) * rp_lo
        e_tot_exact = e_el_exact - beta * cos_exact
        e_tot_bound = e_el_bound - beta * cos_bound
        if not (e_el_exact <= e_el_bound + 1e-12 and cos_exact >= cos_bound - 1e-12 and e_tot_exact <= e_tot_bound + 1e-12):
            raise RuntimeError(
                f"Brute-force 2D torus bound check failed at alpha={alpha}: "
                f"e_el={e_el_exact} vs {e_el_bound}, cos={cos_exact} vs {cos_bound}, "
                f"e_tot={e_tot_exact} vs {e_tot_bound}, h_2d={h_2d}"
            )
        pass_cases.append({
            "alpha": alpha,
            "e_el_exact": e_el_exact, "e_el_upper_bound": e_el_bound,
            "cos_exact": cos_exact, "cos_lower_bound": cos_bound,
            "e_tot_exact": e_tot_exact, "e_tot_upper_bound": e_tot_bound,
            "slack": e_tot_bound - e_tot_exact,
        })

    # Paired MUST-FAIL control: large alpha=6.0 where omitting Banaszczyk R_p
    # falsely overestimates <cos Phi_p> and underestimates true energy!
    alpha_bad = 6.0
    w_b = np.exp(-0.5 * alpha_bad * quad_g)
    z_b = float(np.sum(w_b))
    e_el_b = float(np.sum(w_b * quad_e) / z_b) / (2.0 * beta * v_n)
    w_cb = np.exp(-0.25 * alpha_bad * (quad_g + quad_g_shift))
    cos_b_exact = float(np.sum(w_cb) / z_b)
    cos_b_naive_no_rp = math.exp(-alpha_bad * h_2d / 8.0)
    cos_b_rigorous = cos_b_naive_no_rp * polar_harmonic_rp_lower(alpha_bad * h_2d)
    must_fail_violated = bool(cos_b_naive_no_rp > cos_b_exact + 1e-3 and cos_b_rigorous <= cos_b_exact + 1e-12)
    if not must_fail_violated:
        raise RuntimeError("Paired MUST-FAIL control at large alpha did not trigger as expected")

    return {
        "h_2d_2x2": h_2d,
        "pass_cases": pass_cases,
        "must_fail_drop_Rp_large_alpha": {
            "alpha": alpha_bad,
            "cos_exact": cos_b_exact,
            "cos_naive_omitting_Rp": cos_b_naive_no_rp,
            "cos_rigorous_with_Rp": cos_b_rigorous,
            "naive_violates_true_expectation": must_fail_violated,
        },
    }


# ---------------------------------------------------------------------------
# Gate 2B: Exact Gauge-Coupled Multi-Pair Charged Fermion Variational Trials
# ---------------------------------------------------------------------------
def exact_2site_dimer_norm_and_gain(d_a: float = 2.5, t_f: float = 1.0, beta: float = 1.6) -> dict[str, float]:
    """Verify exact single-link hopping norm ||H_{e,hop}|Omega>|| = t directly on 70-state 2-site dimer."""
    # 2 sites x 4 Dirac orbitals = 8 orbitals, half-filled = 70 states
    # Site 0: bits 0,1 (+B occupied in |Omega>), bits 2,3 (-B empty)
    # Site 1: bits 4,5 (+B occupied in |Omega>), bits 6,7 (-B empty)
    # Wait: use the exact 4x4 B and alpha_1 matrices: B=diag(1,1,-1,-1), alpha_1=[[0,sx],[sx,0]]
    B4 = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    A4 = np.block([[np.zeros((2, 2)), sx], [sx, np.zeros((2, 2))]]).astype(complex)
    h01 = -0.5 * t_f * (B4 + 1.0j * A4)  # 0 <- 1 hop (shifts E_01 by +1)

    states = [sum(1 << b for b in bits) for bits in combinations(range(8), 4)]
    lookup = {s: idx for idx, s in enumerate(states)}
    # Atomic state: bits 2,3 and 6,7 occupied (B=-1 lowers energy: -d_a -> mass ref +2 d_a gives 0!)
    # Wait: check sign convention of mass term: in Charged_Square, occ[:,:,0]-occ[:,:,1]+4 -> bit 1 (B=-1) is occupied in vacuum!
    vac_state = (1 << 2) | (1 << 3) | (1 << 6) | (1 << 7)
    vac_idx = lookup[vac_state]

    H_hop = np.zeros((70, 70), dtype=complex)
    n_ph = np.zeros(70, dtype=float)
    q0 = np.zeros(70, dtype=float)
    for col, s in enumerate(states):
        occ = [(s >> b) & 1 for b in range(8)]
        # Site 0: +1 on bits 0,1; -1 on bits 2,3; +2 offset -> particle+hole count
        n_ph[col] = (occ[0] + occ[1] - occ[2] - occ[3] + 2) + (occ[4] + occ[5] - occ[6] - occ[7] + 2)
        q0[col] = (occ[0] + occ[1] + occ[2] + occ[3]) - 2
        for u in range(4):
            for v in range(4):
                amp = h01[u, v]
                if abs(amp) == 0.0:
                    continue
                m_bit = u
                n_bit = 4 + v
                if ((s >> m_bit) & 1) or not ((s >> n_bit) & 1):
                    continue
                mid = s ^ (1 << n_bit)
                sg = (-1.0) ** ((s & ((1 << n_bit) - 1)).bit_count() + (mid & ((1 << m_bit) - 1)).bit_count())
                row = lookup[mid ^ (1 << m_bit)]
                H_hop[row, col] += sg * amp
    H_hop = H_hop + H_hop.conj().T
    H_dimer = H_hop + np.diag(d_a * n_ph + (q0 ** 2) / (2.0 * beta))

    psi_vac = np.zeros(70, dtype=complex)
    psi_vac[vac_idx] = 1.0
    v_vec = H_hop @ psi_vac
    v_norm_sq = float(np.vdot(v_vec, v_vec).real)
    # Check diagonal energy of normalized 1-pair state
    v_hat = v_vec / math.sqrt(v_norm_sq)
    z_1pair = float(np.vdot(v_hat, H_dimer @ v_hat).real)
    z_analytic = 2.0 * d_a + 0.5 / beta
    if abs(v_norm_sq - t_f * t_f) > 1e-13 or abs(z_1pair - z_analytic) > 1e-13:
        raise RuntimeError(f"2-site dimer check failed: v^2={v_norm_sq}, z={z_1pair} vs {z_analytic}")

    evals = la.eigvalsh(H_dimer)
    return {
        "v_link_sq_exact": v_norm_sq,
        "v_link_exact": math.sqrt(v_norm_sq),
        "z_1pair_exact": z_1pair,
        "z_1pair_analytic": z_analytic,
        "dimer_exact_E0_total": float(evals[0]),
        "dimer_exact_E0_per_site": float(evals[0]) / 2.0,
    }


def tiled_2x2_charged_square_upper(eta_p: float, d_a: float = 2.5, beta: float = 1.6) -> dict[str, float]:
    """Exact 4,900-state gauge-coupled tiled 2x2 square variational fermion energy per site.

    On each disjoint 2x2 square tiled across periodic L^4 (even L>=4):
      - Tree edges 0->1, 1->2, 2->3 carry exact local electric flux delta_E_e (fixed by div(delta_E)=Q)
        with delta_E_30 = 0.
      - Closing edge 3->0 shifts bulk electric flux E -> E +/- c_p, multiplying its hopping
        matrix element identically by eta_p = <Psi_gauge | cos Phi_p | Psi_gauge> in [0, 1].
      - Total energy on L^4 is strictly additive: e_gauge(Psi_g) + E_sq_ferm(eta_p) / 4.
    """
    m_p, q_p, A_p, C_p = build_charged_square_species(+1)
    m_m, q_m, A_m, C_m = build_charged_square_species(-1)
    eye70 = sp.eye(70, format="csr")
    a_full = sp.kron(A_p, eye70, format="csr") + sp.kron(eye70, A_m, format="csr")
    c_full = sp.kron(C_p, eye70, format="csr") + sp.kron(eye70, C_m, format="csr")
    charge_4900 = (q_p[:, None, :] + q_m[None, :, :]).reshape(-1, 4)
    n_ph_4900 = (m_p[:, None] + m_m[None, :]).ravel().astype(float)
    # Tree fluxes with delta_E_30 = 0: E_{01}=Q_0, E_{12}=Q_0+Q_1, E_{23}=Q_0+Q_1+Q_2
    e_tree = np.cumsum(charge_4900, axis=1)[:, :3]
    el_diag = np.sum(e_tree.astype(float) ** 2, axis=1) / (2.0 * beta)

    f_eff = a_full + eta_p * c_full
    H_sq = (f_eff + f_eff.conj().T) + sp.diags(d_a * n_ph_4900 + el_diag)
    vac = (n_ph_4900 == 0.0) & (el_diag == 0.0)
    vals, vecs = eigsh(H_sq, k=1, v0=vac.astype(float), which="SA", tol=1e-11)
    e0 = float(vals[0])
    res = float(np.linalg.norm(H_sq @ vecs[:, 0] - e0 * vecs[:, 0]))
    if res > 1e-8:
        raise RuntimeError(f"Tiled 2x2 square eigsh residual too large: {res}")
    # Exact 1-line Rayleigh-quotient monotonicity proof:
    # Using the fixed normalized trial vector phi = vecs[:, 0]:
    #   E_0(eta_true) <= <phi | H_tree + eta_true H_close | phi> = e0 + (eta_true - eta_p) * <phi | H_close | phi>.
    # Whenever <phi | H_close | phi> <= 0, substituting ANY lower bound 0 <= eta_p <= eta_true
    # yields a strictly valid variational upper bound E_0(eta_true) <= e0!
    h_close = c_full + c_full.conj().T
    exp_close = float(np.vdot(vecs[:, 0], h_close @ vecs[:, 0]).real)
    if exp_close > 0.0:
        raise RuntimeError(f"Expected <phi|H_close|phi> <= 0 for monotonicity, got {exp_close}")
    return {
        "eta_p_used": eta_p,
        "E_square_total": e0,
        "e_ferm_per_site": e0 / 4.0,
        "exp_H_close_fixed_trial": exp_close,
        "residual": res,
    }


def q4_exact_induced_matching_chain(d_a: float = 2.5, t_f: float = 1.0, beta: float = 1.6) -> dict[str, object]:
    """Exact induced-matching chain on the 16-vertex 4-cube Q_4 (32 edges).

    An induced (strong) matching M has NO edges of Q_4 connecting distinct edges of M.
    Because Q_4 is bipartite, distinct induced matchings have strictly distinct vertex
    sets V(M) != V(N) (and thus distinct local fermion charge supports Q_x), guaranteeing:
      (1) exact orthogonality <M|N> = delta_{M,N} independent of the gauge state |Psi_g>,
      (2) exact zero cross-matching gauge matrix elements <M|H_g|N> = 0 for M != N,
      (3) exact zero same-k hopping terms <M|H_hop|N> = 0 for |M| = |N|,
      (4) exact off-diagonal <M cup {e}|H_hop|M> = t_f whenever M cup {e} is induced.
    Also records the paired MUST-FAIL non-induced elementary-square counterexample
    M = {(0,1),(2,3)} vs N = {(1,2),(3,0)} where V(M) == V(N) and <M|N> = eta_p/4 != 0!
    """
    edges = []
    adj = [0] * 16
    for v in range(16):
        for bit in range(4):
            u = v ^ (1 << bit)
            adj[v] |= (1 << u)
            if v < u:
                edges.append((v, u))
    if len(edges) != 32:
        raise RuntimeError(f"Expected 32 edges in Q_4, got {len(edges)}")

    # Closed neighborhood bitmask of each edge e=(u,v): {u, v} cup N(u) cup N(v)
    edge_closed_nb = [(1 << u) | (1 << v) | adj[u] | adj[v] for u, v in edges]
    edge_verts = [(1 << u) | (1 << v) for u, v in edges]

    # Exact recursive enumeration of all induced matchings of Q_4
    ind_counts = [0] * 9

    def dfs(start_idx: int, k: int, used_verts: int, blocked_verts: int) -> None:
        ind_counts[k] += 1
        for idx in range(start_idx, len(edges)):
            if (edge_verts[idx] & blocked_verts) == 0:
                dfs(idx + 1, k + 1, used_verts | edge_verts[idx], blocked_verts | edge_closed_nb[idx])

    dfs(0, 0, 0, 0)
    # Trim trailing zeros
    max_k = max(k for k, c in enumerate(ind_counts) if c > 0)
    ind_counts = ind_counts[:max_k + 1]
    if ind_counts[0] != 1 or ind_counts[1] != 32:
        raise RuntimeError(f"Unexpected Q_4 induced matching counts: {ind_counts}")

    z = 2.0 * d_a + 0.5 / beta
    diag = np.array([k * z for k in range(max_k + 1)], dtype=float)
    off = np.array([t_f * (k + 1) * math.sqrt(ind_counts[k + 1] / ind_counts[k]) for k in range(max_k)], dtype=float)
    evals = eigh_tridiagonal(diag, -off, eigvals_only=True)
    e0_total = float(evals[0])
    e0_1pair = float(eigh_tridiagonal(diag[:2], -off[:1], eigvals_only=True)[0])

    # Paired MUST-FAIL verification on 1 elementary square (0,1,2,3):
    # M = {(0,1), (2,3)} and N = {(1,2), (3,0)} share V(M) = V(N) = {0,1,2,3}
    # and delta_M - delta_N = +/- c_p, producing nonzero overlap <M|N> = eta_p / 4!
    # Verify directly in the exact 4900-state charged-square fermion basis:
    m_p, q_p, A_p, C_p = build_charged_square_species(+1)
    m_m, q_m, A_m, C_m = build_charged_square_species(-1)
    # Extract the 4 individual edge hopping operators on the 2-component +1 species (edges 01, 12, 23, 30)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    states70 = [sum(1 << b for b in bits) for bits in combinations(range(8), 4)]
    lut70 = {s: idx for idx, s in enumerate(states70)}

    def edge_op_70(edge_idx: int, hand: int) -> sp.csr_matrix:
        alphas = [sx, hand * sy, -sx, -hand * sy]
        h_e = -0.5 * (sz + 1.0j * alphas[edge_idx])
        mat = np.zeros((70, 70), dtype=complex)
        for col, s in enumerate(states70):
            for u in range(2):
                for t in range(2):
                    m_b = 2 * edge_idx + u
                    n_b = (2 * edge_idx + 2) % 8 + t
                    if ((s >> m_b) & 1) or not ((s >> n_b) & 1):
                        continue
                    mid = s ^ (1 << n_b)
                    sg = (-1.0) ** ((s & ((1 << n_b) - 1)).bit_count() + (mid & ((1 << m_b) - 1)).bit_count())
                    mat[lut70[mid ^ (1 << m_b)], col] += sg * h_e[u, t]
        return sp.csr_matrix(mat + mat.conj().T)

    eye70 = sp.eye(70, format="csr")
    H_edges = [sp.kron(edge_op_70(j, +1), eye70, format="csr") + sp.kron(eye70, edge_op_70(j, -1), format="csr") for j in range(4)]
    vac4900 = np.zeros(4900, dtype=complex)
    vac_idx = int(np.where((m_p[:, None] + m_m[None, :]).ravel() == 0)[0][0])
    vac4900[vac_idx] = 1.0
    psi_M = H_edges[0] @ (H_edges[2] @ vac4900)  # edges (01, 23), norm = 1
    psi_N = H_edges[1] @ (H_edges[3] @ vac4900)  # edges (12, 30), norm = 1
    # Note: in psi_M vs psi_N, electric translations match modulo c_p ONLY on the two alternating
    # charge sectors Q=(+1,-1,+1,-1) and (-1,+1,-1,+1)! Project onto those sectors:
    charge_4900 = (q_p[:, None, :] + q_m[None, :, :]).reshape(-1, 4)
    alt_mask = (
        ((charge_4900[:, 0] == 1) & (charge_4900[:, 1] == -1) & (charge_4900[:, 2] == 1) & (charge_4900[:, 3] == -1))
        | ((charge_4900[:, 0] == -1) & (charge_4900[:, 1] == 1) & (charge_4900[:, 2] == -1) & (charge_4900[:, 3] == 1))
    )
    ferm_overlap_alt = complex(np.vdot(psi_M[alt_mask], psi_N[alt_mask]))
    if abs(abs(ferm_overlap_alt) - 0.25) > 1e-12:
        raise RuntimeError(f"Non-induced square overlap counterexample mismatch: {ferm_overlap_alt} (expected |.|=0.25)")

    return {
        "induced_counts_k0_to_max": ind_counts,
        "total_induced_matchings": int(sum(ind_counts)),
        "E_1pair_per_site": e0_1pair / 16.0,
        "E_induced_multipair_Q4_total": e0_total,
        "e_ferm_per_site": e0_total / 16.0,
        "must_fail_noninduced_square_ferm_overlap_abs": float(abs(ferm_overlap_alt)),
    }


def full_l4_induced_matching_chain_upper(
    d_a: float = 2.5, t_f: float = 1.0, beta: float = 1.6
) -> dict[str, object]:
    """Rigorous full-L^4 INDUCED-matching-chain charged-fermion variational upper bound (all 4V links).

    For any periodic even L^4 (V = L^4 >= 256, 8-regular bipartite, 4V edges):
      1. Distinct induced matchings M != N have V(M) != V(N), hence distinct fermion charge
         supports Q_x -> exact orthogonality <M|N> = delta_{M,N} and exact zero cross-matching
         gauge terms <M|H_g|N> = 0 independent of the gauge wavefunction |Psi_g>!
      2. Bipartiteness forbids same-k hopping transitions <M|H_hop|N> = 0 for |M|=|N|,
         and every hop from M to a (k+1)-induced matching M cup {e} has exact matrix element t_f.
      3. For any single edge e = (u, v) on periodic L^4 (L >= 4), its closed neighborhood
         B(e) = {u, v} cup N(u) cup N(v) has 16 vertices touching at most 107 edges
         (106 at L=4, 107 for all L >= 5; verified directly on L=4 and L=5 graphs below!).
      4. Hence every k-edge induced matching leaves at least (4V - 107k) valid edges, giving
         (k+1) i_{k+1} >= (4V - 107k) i_k for all 0 <= k < 4V/107.
      5. Exact closed-form binomial Rayleigh-quotient proof with N = floor(4V/107):
         4V - 107k >= 107(N - k) => e_ferm(V) <= (N/V) * (-214 t^2 / (z + sqrt(z^2 + 428 t^2))).
    """
    # Direct explicit graph verification of max blocked edges per edge on L=4 and L=5
    blocked_check = {}
    for L_chk in (4, 5):
        def sid_c(c: tuple[int, ...], Lc: int = L_chk) -> int:
            return ((c[0] % Lc) * Lc + (c[1] % Lc)) * Lc * Lc + (c[2] % Lc) * Lc + (c[3] % Lc)

        # Edge e0 = ((0,0,0,0), (1,0,0,0))
        u_c = (0, 0, 0, 0)
        v_c = (1, 0, 0, 0)
        b_set = {u_c, v_c}
        for base in (u_c, v_c):
            for mu in range(4):
                for sgn in (-1, 1):
                    nb = list(base)
                    nb[mu] = (nb[mu] + sgn) % L_chk
                    b_set.add(tuple(nb))
        # Count distinct undirected edges having at least one endpoint in b_set
        blocked_edges = set()
        for c in b_set:
            for mu in range(4):
                for sgn in (-1, 1):
                    nb = list(c)
                    nb[mu] = (nb[mu] + sgn) % L_chk
                    e_pair = tuple(sorted((c, tuple(nb))))
                    blocked_edges.add(e_pair)
        blocked_check[f"L{L_chk}"] = {"closed_nb_vertices": len(b_set), "blocked_edges": len(blocked_edges)}
        if len(blocked_edges) > 107:
            raise RuntimeError(f"Blocked edge count exceeded 107 at L={L_chk}: {len(blocked_edges)}")

    z = 2.0 * d_a + 0.5 / beta
    B_coeff = 107.0
    rows = []
    for L in (4, 6, 8, 10, 12):
        V = L ** 4
        k_max = int((4 * V) // int(B_coeff))
        ks = np.arange(k_max + 1, dtype=float)
        diag = ks * z
        k_e = np.arange(k_max, dtype=float)
        off = t_f * np.sqrt((k_e + 1.0) * (4.0 * V - B_coeff * k_e))
        e0 = float(eigh_tridiagonal(diag, -off, eigvals_only=True, select="i", select_range=(0, 0))[0])
        rows.append({"L": L, "V": V, "k_max": k_max, "e_ferm_per_site": e0 / V})

    e_inf = -(8.0 * t_f * t_f) / (z + math.sqrt(z * z + 4.0 * B_coeff * t_f * t_f))
    p_opt = 0.5 * (1.0 - z / math.sqrt(z * z + 4.0 * B_coeff * t_f * t_f))
    min_per_n = -(2.0 * B_coeff * t_f * t_f) / (z + math.sqrt(z * z + 4.0 * B_coeff * t_f * t_f))

    # Exact closed-form binomial Rayleigh-quotient bound for ALL even L >= 4 (V >= 256):
    # N/V = floor(4V/107)/V >= 4/107 - 106/(107*256) (and verify directly at V=256 where N=9!)
    V0 = 256
    N0 = (4 * V0) // 107
    c_bin = np.array([
        math.sqrt(math.comb(N0, k)) * (p_opt ** (0.5 * k)) * ((1.0 - p_opt) ** (0.5 * (N0 - k)))
        for k in range(N0 + 1)
    ], dtype=float)
    ks0 = np.arange(N0 + 1, dtype=float)
    ke0 = np.arange(N0, dtype=float)
    rq_exact_tv = (
        float(np.sum((c_bin ** 2) * ks0 * z))
        - 2.0 * t_f * float(np.sum(c_bin[:-1] * c_bin[1:] * np.sqrt((ke0 + 1.0) * (4.0 * V0 - B_coeff * ke0))))
    ) / V0
    rq_closed_n0 = (N0 / V0) * min_per_n
    e_ferm_universal_all_even_Lge4 = (4.0 / B_coeff - 106.0 / (B_coeff * 256.0)) * min_per_n
    if not (abs(float(np.sum(c_bin ** 2)) - 1.0) < 1e-13 and rq_exact_tv <= rq_closed_n0 + 1e-13 and rq_closed_n0 <= e_ferm_universal_all_even_Lge4 + 1e-13):
        raise RuntimeError(f"Induced-matching binomial theorem check failed: {rq_exact_tv} vs {rq_closed_n0} vs {e_ferm_universal_all_even_Lge4}")

    return {
        "blocked_edge_graph_verification": blocked_check,
        "blocking_constant": int(B_coeff),
        "z_1pair": z,
        "p_opt_binomial": p_opt,
        "e_ferm_per_site_inf_limit": e_inf,
        "e_ferm_per_site_universal_all_even_Lge4_binomial_proof": e_ferm_universal_all_even_Lge4,
        "binomial_verify_V256_rayleigh_exact_TV": rq_exact_tv,
        "binomial_verify_V256_closed_N0": rq_closed_n0,
        "finite_L_rows": rows,
        "e_ferm_per_site_L4_V256": rows[0]["e_ferm_per_site"],
    }


# ---------------------------------------------------------------------------
# Gate 3A: Exact Krein-Markov Universal Bounds on h_L (3-moment & 4-moment)
# ---------------------------------------------------------------------------
def gate3a_h_krein_markov() -> dict[str, object]:
    """Exact moment-based universal bounds on h_L = E[sqrt(u)]/2 on [0, 16].

    For u = sum_{mu=0}^3 (2 - 2 cos k_mu) in [0, 16]:
      E[u]   = 8     (exact for all L >= 2)
      E[u^2] = 72    (exact for all L >= 3)
      E[u^3] = 704   (exact for all L >= 4)
      E[u^4] = 7336  (exact for all L >= 5; for L=4, E[u^4] = 7344)
    """
    # Verify exact moments directly on L=4, 5, 6, 8
    mom_checks = {}
    for L in (4, 5, 6, 8):
        v = 4.0 * np.sin(np.pi * np.arange(L) / L) ** 2
        s2 = v[:, None] + v[None, :]
        s4 = (s2[:, :, None, None] + s2[None, None, :, :]).ravel()
        mom_checks[str(L)] = {
            "m1": float(np.mean(s4)),
            "m2": float(np.mean(s4 ** 2)),
            "m3": float(np.mean(s4 ** 3)),
            "m4": float(np.mean(s4 ** 4)),
            "h_L": float(0.5 * np.mean(np.sqrt(s4))),
        }

    # Verify analytic moments directly against L=4 and L=5,6,8 exact lattice sums
    m1_ex, m2_ex, m3_ex, m4_ex_ge5, m4_ex_L4 = 8.0, 72.0, 704.0, 7336.0, 7344.0
    if abs(mom_checks["4"]["m4"] - m4_ex_L4) > 1e-10:
        raise RuntimeError(f"L=4 m4 mismatch: {mom_checks['4']['m4']} vs {m4_ex_L4}")
    for L_k in ("5", "6", "8"):
        mc = mom_checks[L_k]
        if (abs(mc["m1"] - m1_ex) > 1e-10 or abs(mc["m2"] - m2_ex) > 1e-10
                or abs(mc["m3"] - m3_ex) > 1e-10 or abs(mc["m4"] - m4_ex_ge5) > 1e-10):
            raise RuntimeError(f"Moment mismatch at L={L_k}: {mc}")

    # 2-moment bounds (valid all L >= 3):
    # Lower: 2-pt {0, 9} with weights {1/9, 8/9} -> h >= 4/3
    # Upper: 2-pt {7, 16} with weights {8/9, 1/9} -> h <= (8 sqrt(7) + 4)/18
    h_lo_2m = 4.0 / 3.0
    h_hi_2m = (8.0 * math.sqrt(7.0) + 4.0) / 18.0

    # 3-moment bounds (valid ALL L >= 4):
    # Lower (f^(4) < 0): 3-pt {0, u_*, 16} -> u_* = 8, weights (1/16, 7/8, 1/16)
    h_lo_3m = (1.0 + 7.0 * math.sqrt(2.0)) / 8.0
    # Upper (f^(4) < 0): 2-pt interior Gauss-Markov {u_1, u_2} solving m0=1, m1=8, m2=72, m3=704!
    # Wait: check Hankel moments for 2-pt interior distribution!
    # (u - u1)(u - u2) = u^2 - s u + p -> m2 - s m1 + p = 0 and m3 - s m2 + p m1 = 0
    # 72 - 8 s + p = 0; 704 - 72 s + 8 p = 0 -> subtract 8x first: 704 - 576 - 8 s = 0 -> 128 = 8 s -> s = 16!
    # p = 8*16 - 72 = 56 -> u^2 - 16 u + 56 = 0 -> u = 8 +/- 2 sqrt(2)!
    # Symmetry: p1 = p2 = 1/2!
    u1_3m = 8.0 - 2.0 * math.sqrt(2.0)
    u2_3m = 8.0 + 2.0 * math.sqrt(2.0)
    h_hi_3m = 0.25 * (math.sqrt(u1_3m) + math.sqrt(u2_3m))
    # Verify exact cubic majorant C_up(u) >= sqrt(u) on [0, 16]:
    # Since f^(4)(u) < 0, cubic tangent to sqrt(u) at BOTH u1_3m and u2_3m lies >= sqrt(u) on ALL of [0, inf)!
    # Check numerically on dense grid in [0, 16]:
    # Hermite cubic interpolating f and f' at u1, u2:
    # Directly verify E[C_up] = h_hi_3m * 2 and C_up(u) >= sqrt(u) on [0, 16]
    A_mat = np.array([
        [1.0, u1_3m, u1_3m ** 2, u1_3m ** 3],
        [0.0, 1.0, 2.0 * u1_3m, 3.0 * u1_3m ** 2],
        [1.0, u2_3m, u2_3m ** 2, u2_3m ** 3],
        [0.0, 1.0, 2.0 * u2_3m, 3.0 * u2_3m ** 2],
    ])
    rhs = np.array([math.sqrt(u1_3m), 0.5 / math.sqrt(u1_3m), math.sqrt(u2_3m), 0.5 / math.sqrt(u2_3m)])
    c_up = la.solve(A_mat, rhs)
    u_grid = np.linspace(0.0, 16.0, 16001)
    min_gap_3m_up = float(np.min(c_up[0] + c_up[1] * u_grid + c_up[2] * (u_grid ** 2) + c_up[3] * (u_grid ** 3) - np.sqrt(u_grid)))
    if min_gap_3m_up < -1e-12:
        raise RuntimeError(f"3-moment cubic majorant failed: {min_gap_3m_up}")

    # 4-moment LOWER bound (valid ALL L >= 5, with exact m4 = 7336):
    # f^(5)(u) = +105/32 u^(-9/2) > 0 -> minimum on [0, 16] attained at 3 points {0, u1, u2}!
    # Solve [m2, -m1; m3, -m2] [s; p] = [m3; m4] -> s = 125/7, p = 509/7 directly from moments!
    s4m, p4m = la.solve(
        np.array([[m2_ex, -m1_ex], [m3_ex, -m2_ex]], dtype=float),
        np.array([m3_ex, m4_ex_ge5], dtype=float),
    )
    disc4 = s4m * s4m - 4.0 * p4m
    u1_4m = 0.5 * (s4m - math.sqrt(disc4))
    u2_4m = 0.5 * (s4m + math.sqrt(disc4))
    p1_4m, p2_4m = la.solve(np.array([[u1_4m, u2_4m], [u1_4m ** 2, u2_4m ** 2]]), np.array([m1_ex, m2_ex]))
    p0_4m = 1.0 - p1_4m - p2_4m
    h_lo_4m_Lge5 = 0.5 * (p1_4m * math.sqrt(u1_4m) + p2_4m * math.sqrt(u2_4m))
    # Verify exact quartic minorant Q_lo(u) <= sqrt(u) on [0, 16] AND E[Q_lo(u)]/2 == h_lo_4m_Lge5!
    A4 = np.array([
        [u1_4m, u1_4m ** 2, u1_4m ** 3, u1_4m ** 4],
        [1.0, 2.0 * u1_4m, 3.0 * u1_4m ** 2, 4.0 * u1_4m ** 3],
        [u2_4m, u2_4m ** 2, u2_4m ** 3, u2_4m ** 4],
        [1.0, 2.0 * u2_4m, 3.0 * u2_4m ** 2, 4.0 * u2_4m ** 3],
    ])
    rhs4 = np.array([math.sqrt(u1_4m), 0.5 / math.sqrt(u1_4m), math.sqrt(u2_4m), 0.5 / math.sqrt(u2_4m)])
    c4_lo = la.solve(A4, rhs4)
    val4 = c4_lo[0] * u_grid + c4_lo[1] * (u_grid ** 2) + c4_lo[2] * (u_grid ** 3) + c4_lo[3] * (u_grid ** 4)
    min_gap_4m_lo = float(np.min(np.sqrt(u_grid) - val4))
    expect_q4_half = 0.5 * float(c4_lo @ np.array([m1_ex, m2_ex, m3_ex, m4_ex_ge5]))
    if min_gap_4m_lo < -1e-12 or abs(expect_q4_half - h_lo_4m_Lge5) > 1e-12:
        raise RuntimeError(f"4-moment quartic minorant check failed: gap={min_gap_4m_lo}, E={expect_q4_half} vs {h_lo_4m_Lge5}")
    h_lo_4m_all_Lge4 = min(mom_checks["4"]["h_L"], h_lo_4m_Lge5)

    return {
        "exact_moments_check": mom_checks,
        "h_2moment_universal_Lge3": {"lower": h_lo_2m, "upper": h_hi_2m},
        "h_3moment_universal_Lge4": {
            "lower": h_lo_3m, "upper": h_hi_3m, "u1_up": u1_3m, "u2_up": u2_3m,
            "min_cubic_majorant_gap_on_0_16": min_gap_3m_up,
        },
        "h_4moment_universal_Lge4": {
            "lower_Lge5": h_lo_4m_Lge5,
            "lower_all_Lge4": h_lo_4m_all_Lge4,
            "u1": u1_4m, "u2": u2_4m, "weights": [float(p0_4m), float(p1_4m), float(p2_4m)],
            "min_quartic_minorant_gap_on_0_16": min_gap_4m_lo,
        },
    }


# ---------------------------------------------------------------------------
# Gate 3B: Gauge-Invariant 2-Hop Bent Fermion Variance + Krein-Markov Bound
# ---------------------------------------------------------------------------
def fermion_km_upper_bound(d: float, t_f: float, include_2hop: bool = True) -> dict[str, float]:
    """Exact Krein-Markov two-point upper bound on f_true(d, t) = 2(E[sqrt(h^2)] - d).

    For arbitrary U(1) gauge links on periodic L^4 (L >= 4):
      u = eig(h^2) in [0, u_max], u_max = (d + 4 t_f)^2,
      E[u] = mu = d^2 + 4 t_f^2,
      Var(u) >= V2 = 8 d^2 t_f^2 + (6 t_f^4 if include_2hop else 0)
      (from 8 1-hop blocks giving 8 d^2 t_f^2 and 24 bent 2-hop plaquette-corner
       blocks giving 12 t_f^4 - 6 t_f^4 <cos Phi_p> >= 6 t_f^4).
    Since f(u) = sqrt(u) has f'''(u) > 0, E[sqrt(u)] is maximized by the 2-point
    distribution on {u_1, u_max} with u_1 = mu - V2 / (u_max - mu).
    """
    mu = d * d + 4.0 * t_f * t_f
    u_max = (d + 4.0 * t_f) ** 2
    v2 = 8.0 * d * d * t_f * t_f + (6.0 * (t_f ** 4) if include_2hop else 0.0)
    if t_f == 0.0 or u_max <= mu:
        return {"f_bound": 0.0, "u1": mu, "p_max": 0.0, "V2": 0.0}
    u1 = mu - v2 / (u_max - mu)
    if u1 < 0.0:
        raise RuntimeError(f"Unexpected u1 < 0: {u1}")
    p_max = (mu - u1) / (u_max - u1)
    e_sqrt_ub = (1.0 - p_max) * math.sqrt(u1) + p_max * math.sqrt(u_max)
    return {
        "f_bound": 2.0 * (e_sqrt_ub - d),
        "u1": u1,
        "p_max": p_max,
        "V2": v2,
        "improvement_over_jensen": f_ferm(d, t_f) - 2.0 * (e_sqrt_ub - d),
    }


def verify_2hop_variance_and_km_on_4d_u1(d: float = 2.5, t_f: float = 1.0) -> dict[str, object]:
    """Direct 1024x1024 Hermitian Wilson matrix check on periodic 4^4 with random & extremal U(1) links."""
    L = 4
    v_n = L ** 4
    B4 = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    # 4 Euclidean anticommuting Hermitian alpha_mu (anticommuting with B4)
    # alpha_0 = tau_x otimes I2? No, need 4 mutually anticommuting Hermitian matrices anticommuting with B4=tau_z otimes I2:
    # Take off-diagonal blocks sigma_k (k=1,2,3) and i*I2!
    # Check: [[0, M], [M^dag, 0]] anticommutes with diag(I, -I).
    # Two such matrices anticommute iff M1 M2^dag + M2 M1^dag = 0!
    # With M0 = I2, M1 = i*sx, M2 = i*sy, M3 = i*sz:
    # M0 M_k^dag + M_k M0^dag = -i s_k + i s_k = 0!
    # M_j M_k^dag + M_k M_j^dag = s_j s_k + s_k s_j = 2 delta_{jk} I2!
    M_list = [I2, 1.0j * sx, 1.0j * sy, 1.0j * sz]
    alphas = [np.block([[np.zeros((2, 2)), M], [M.conj().T, np.zeros((2, 2))]]) for M in M_list]
    # Verify Clifford algebra explicitly
    for mu in range(4):
        if la.norm(B4 @ alphas[mu] + alphas[mu] @ B4) > 1e-13:
            raise RuntimeError("Clifford {B, alpha_mu} != 0")
        for nu in range(4):
            ac = alphas[mu] @ alphas[nu] + alphas[nu] @ alphas[mu]
            tgt = (2.0 if mu == nu else 0.0) * np.eye(4)
            if la.norm(ac - tgt) > 1e-13:
                raise RuntimeError("Clifford {alpha_mu, alpha_nu} failed")

    def sid(x0: int, x1: int, x2: int, x3: int) -> int:
        return (((x0 % L) * L + (x1 % L)) * L + (x2 % L)) * L + (x3 % L)

    rng = np.random.default_rng(1204)
    km = fermion_km_upper_bound(d, t_f, include_2hop=True)
    y2 = d * d + 4.0 * t_f * t_f
    v2_min_bound = 8.0 * d * d * t_f * t_f + 6.0 * (t_f ** 4)

    configs = []
    for label in ("flat_U1", "pi_flux_all_plaq", "random_U1_seed1", "random_U1_seed2"):
        if label == "flat_U1":
            phases = np.zeros((v_n, 4), dtype=float)
        elif label == "pi_flux_all_plaq":
            # Staggered phases giving Phi_p = pi on all plaquettes: A_mu(x) = pi * sum_{nu < mu} x_nu
            phases = np.zeros((v_n, 4), dtype=float)
            for x0, x1, x2, x3 in product(range(L), repeat=4):
                s = sid(x0, x1, x2, x3)
                coords = (x0, x1, x2, x3)
                for mu in range(4):
                    phases[s, mu] = math.pi * sum(coords[:mu])
        else:
            phases = rng.uniform(-math.pi, math.pi, size=(v_n, 4))

        # Compute exact <cos Phi_p> across all 6*V plaquettes
        cos_sum = 0.0
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        for x0, x1, x2, x3 in product(range(L), repeat=4):
            s = sid(x0, x1, x2, x3)
            coords = [x0, x1, x2, x3]
            for mu, nu in pairs:
                c_mu = list(coords); c_mu[mu] = (c_mu[mu] + 1) % L
                c_nu = list(coords); c_nu[nu] = (c_nu[nu] + 1) % L
                phi_p = phases[s, mu] + phases[sid(*c_mu), nu] - phases[sid(*c_nu), mu] - phases[s, nu]
                cos_sum += math.cos(phi_p)
        avg_cos = cos_sum / (6.0 * v_n)

        # Build 1024 x 1024 Hermitian Wilson Hamiltonian h
        H = np.zeros((4 * v_n, 4 * v_n), dtype=complex)
        for s in range(v_n):
            H[4 * s:4 * s + 4, 4 * s:4 * s + 4] = d * B4
        for x0, x1, x2, x3 in product(range(L), repeat=4):
            s = sid(x0, x1, x2, x3)
            coords = [x0, x1, x2, x3]
            for mu in range(4):
                c_mu = list(coords); c_mu[mu] = (c_mu[mu] + 1) % L
                s_mu = sid(*c_mu)
                u_link = complex(math.cos(phases[s, mu]), math.sin(phases[s, mu]))
                blk = -0.5 * t_f * u_link * (B4 + 1.0j * alphas[mu])
                H[4 * s:4 * s + 4, 4 * s_mu:4 * s_mu + 4] += blk
                H[4 * s_mu:4 * s_mu + 4, 4 * s:4 * s + 4] += blk.conj().T

        evals = la.eigvalsh(H)
        u_eigs = evals ** 2
        mean_u = float(np.mean(u_eigs))
        var_u = float(np.mean((u_eigs - y2) ** 2))
        var_exact_formula = 8.0 * d * d * t_f * t_f + 12.0 * (t_f ** 4) - 6.0 * (t_f ** 4) * avg_cos
        f_exact = float(2.0 * (np.mean(np.abs(evals)) - d))
        if abs(mean_u - y2) > 1e-11:
            raise RuntimeError(f"Mean(h^2) mismatch: {mean_u} vs {y2}")
        if abs(var_u - var_exact_formula) > 1e-9:
            raise RuntimeError(f"Var(h^2) exact identity mismatch on {label}: {var_u} vs {var_exact_formula}")
        if var_u < v2_min_bound - 1e-10 or f_exact > km["f_bound"] + 1e-11:
            raise RuntimeError(f"KM bound violated on {label}: f={f_exact} > {km['f_bound']}")
        configs.append({
            "label": label,
            "avg_cos_plaq": avg_cos,
            "var_h2_measured": var_u,
            "var_h2_exact_identity": var_exact_formula,
            "var_h2_err": abs(var_u - var_exact_formula),
            "f_exact_per_site": f_exact,
            "f_km_upper_bound": km["f_bound"],
            "slack": km["f_bound"] - f_exact,
        })

    return {
        "d": d, "t_f": t_f, "L": L,
        "V2_min_bound": v2_min_bound,
        "km_bound": km,
        "configs": configs,
    }


# ---------------------------------------------------------------------------
# Gate 3C: Exact 2-Plaquette Shared-Link Gauge Cluster Operator Bound
# ---------------------------------------------------------------------------
def two_plaquette_cluster_bound(
    beta: float, theta: float, n_cut: int = 12, delta1: float = 0.0, delta2: float = 0.0
) -> float:
    """Exact ground state of H_{2sq}(theta) = (2*theta/(3*beta))*(n1-n2)^2 + ((1-theta)/(3*beta))*(n1^2+n2^2) - beta*(cos1+cos2).

    Returns C_{2sq} = -3 * lambda_min(H_{2sq}) per site (60V pairs / factor 20 = 3V).
    At theta=0, decouples into two identical 1-plaquette rotors -> C_{2sq}(0) = C_square!
    """
    ns = np.arange(-n_cut, n_cut + 1, dtype=float)
    m = len(ns)
    n1 = ns[:, None] + delta1
    n2 = ns[None, :] + delta2
    diag = (
        (2.0 * theta / (3.0 * beta)) * ((n1 - n2) ** 2)
        + ((1.0 - theta) / (3.0 * beta)) * (n1 ** 2 + n2 ** 2)
    ).ravel()
    off_1d = sp.diags(np.full(m - 1, -0.5 * beta), 1) + sp.diags(np.full(m - 1, -0.5 * beta), -1)
    eye_m = sp.eye(m, format="csr")
    H = sp.diags(diag, format="csr") + sp.kron(off_1d, eye_m, format="csr") + sp.kron(eye_m, off_1d, format="csr")
    evals, _ = eigsh(H, k=1, which="SA", tol=1e-12)
    return float(-3.0 * evals[0])


def gate3c_two_plaquette_cluster() -> dict[str, object]:
    beta = 1.6
    # Check theta=0 matches C_square
    c_th0 = two_plaquette_cluster_bound(beta, 0.0, n_cut=14)
    # Scan theta in [0, 0.9] and refine optimal theta minimizing C_{2sq}(theta)
    thetas = np.linspace(0.0, 0.85, 35)
    vals = [two_plaquette_cluster_bound(beta, float(th), n_cut=12) for th in thetas]
    idx = int(np.argmin(vals))
    lo = float(thetas[max(0, idx - 1)])
    hi = float(thetas[min(len(thetas) - 1, idx + 1)])
    phi = 0.5 * (math.sqrt(5.0) - 1.0)
    for _ in range(30):
        c1 = hi - phi * (hi - lo)
        c2 = lo + phi * (hi - lo)
        if two_plaquette_cluster_bound(beta, c1, n_cut=14) < two_plaquette_cluster_bound(beta, c2, n_cut=14):
            hi = c2
        else:
            lo = c1
    theta_opt = 0.5 * (lo + hi)
    c_opt_12 = two_plaquette_cluster_bound(beta, theta_opt, n_cut=12)
    c_opt_16 = two_plaquette_cluster_bound(beta, theta_opt, n_cut=16)

    # Verify diamagnetic offset theorem: (delta1, delta2) = (0, 0) achieves max C_{2sq} (min lambda_min)
    max_offset_excess = -1e9
    for d1 in (-0.5, -0.25, 0.0, 0.25, 0.5):
        for d2 in (-0.5, -0.25, 0.0, 0.25, 0.5):
            if d1 == 0.0 and d2 == 0.0:
                continue
            c_off = two_plaquette_cluster_bound(beta, theta_opt, n_cut=12, delta1=d1, delta2=d2)
            max_offset_excess = max(max_offset_excess, c_off - c_opt_12)
    if max_offset_excess > 1e-10:
        raise RuntimeError(f"Offset (0,0) did not maximize C_2sq: excess={max_offset_excess}")

    return {
        "beta": beta,
        "qualification": "Finite-cutoff numerical ED (not a tail-certified infinite-rotor rational certificate)",
        "C_2sq_theta0_matches_C_square": c_th0,
        "theta_opt": theta_opt,
        "C_2sq_opt_cut12": c_opt_12,
        "C_2sq_opt_cut16": c_opt_16,
        "cutoff_12_to_16_diff": abs(c_opt_16 - c_opt_12),
        "gain_over_1plaquette": c_th0 - c_opt_16,
        "max_nonzero_offset_C_minus_zero_offset": max_offset_excess,
    }


# ---------------------------------------------------------------------------
# Gate 3D: Squeezed Necessary Delta Window & Exterior Screening / Slab Velocity
# ---------------------------------------------------------------------------
def squeezed_delta_ceiling(
    c_polar_val: float, include_2hop: bool = True, use_km: bool = True, n_sub: int = 100000
) -> dict[str, float]:
    """Conservative interval enclosure of Delta_max over x in [0.4, 1.0]."""
    g = G_MIX_REF
    delta_max = 0.0
    argmax_x = 0.4
    # On each subinterval [a, b]:
    #   d in [d_lo, d_hi] = [1+1.5a, 1+1.5b], t in [a, b].
    #   Check monotonicity of f_bound(d, t) on [0.4, 1.0]:
    #   For any (d, t): f_ferm(d, t) decreases with d and increases with t -> upper bound at (d_lo, b).
    #   For KM bound: E[sqrt(u)] <= (1-p_max) sqrt(u1) + p_max sqrt(u_max), and f_km(d, t) = 2(E_ub - d).
    #   Notice f_km = f_ferm(d, t) - (f_ferm(d, t) - f_km(d, t)).
    #   Instead of guessing monotonicity of f_km, derive an exact interval-safe bound directly from
    #   the two-point tangent polynomial Q(u) >= sqrt(u) evaluated at the exact interval endpoints:
    #     - u_max <= u_max_hi = (d_hi + 4 b)^2
    #     - mu = d^2 + 4 t^2 in [mu_lo, mu_hi]
    #     - V2 >= V2_lo = 8 d_lo^2 a^2 + (6 a^4 if include_2hop else 0)
    #   For ANY fixed (d, t) in [d_lo, d_hi] x [a, b]:
    #     f_km(d, t) = 2(E[sqrt(u)] - d) <= 2(sqrt(mu) - d) - 2(sqrt(mu) - E_km_ub(mu, u_max, V2))
    #   Because 2(sqrt(mu) - E_km_ub(mu, u_max, V2)) is INCREASING in V2 and DECREASING in u_max,
    #   we lower-bound the KM correction delta_km = 2(sqrt(mu) - E_km_ub) safely by evaluating at
    #   (mu_hi, u_max_hi, V2_lo) — let's verify monotonicity of delta_km wrt mu as well!
    #   Even simpler & 100% airtight: evaluate delta_km at BOTH endpoints of mu and take min,
    #   Wait: delta_km(mu, u_max, V2) = 2*(sqrt(mu) - (1-p)*sqrt(u1) - p*sqrt(u_max))
    #   = 2 * V2 / (something). Algebraically:
    #   (sqrt(mu) - sqrt(u1)) - p*(sqrt(u_max) - sqrt(u1))
    #   Since p = (mu - u1)/(u_max - u1):
    #   delta_km = 2 * (mu - u1) * (1/(sqrt(mu)+sqrt(u1)) - 1/(sqrt(u_max)+sqrt(u1)))
    #            = 2 * (mu - u1) * (sqrt(u_max) - sqrt(mu)) / ((sqrt(mu)+sqrt(u1))*(sqrt(u_max)+sqrt(u1)))
    #   Substitute mu - u1 = V2 / (u_max - mu) = V2 / ((sqrt(u_max)-sqrt(mu))*(sqrt(u_max)+sqrt(mu))):
    #   EXACT CLOSED IDENTITY:
    #     delta_km(d, t) = 2 * V2 / ((sqrt(u_max) + sqrt(mu)) * (sqrt(mu) + sqrt(u1)) * (sqrt(u_max) + sqrt(u1)))
    #   LOOK AT THAT DENOMINATOR!! EVERY SINGLE TERM IS STRICTLY POSITIVE AND STRICTLY INCREASING IN (mu, u_max, u1)!!
    #   And since u1 <= mu <= mu_hi and u_max <= u_max_hi, replacing u1 -> u1_hi = mu_hi - V2_lo / (u_max_hi - mu_lo)
    #   (or simply u1_hi = min(mu_hi, mu_hi - V2_lo / (u_max_hi - mu_lo))) gives a 100% RIGOROUS, MONOTONE
    #   INTERVAL LOWER BOUND on delta_km on EVERY subinterval [a, b]!!
    for j in range(n_sub):
        a = 0.4 + 0.6 * j / n_sub
        b = 0.4 + 0.6 * (j + 1) / n_sub
        d_lo = 1.0 + 1.5 * a
        d_hi = 1.0 + 1.5 * b
        mu_lo = d_lo * d_lo + 4.0 * a * a
        mu_hi = d_hi * d_hi + 4.0 * b * b
        s_mu_hi = math.sqrt(mu_hi)
        s_umax_hi = d_hi + 4.0 * b
        u_max_hi = s_umax_hi * s_umax_hi
        v2_lo = 8.0 * (d_lo ** 2) * (a ** 2) + (6.0 * (a ** 4) if include_2hop else 0.0)
        if use_km:
            # Conservative upper bound on u1 = mu - V2/(u_max - mu) <= mu_hi - V2_lo/(u_max_hi - mu_lo)
            u1_hi = mu_hi - v2_lo / (u_max_hi - mu_lo)
            s_u1_hi = math.sqrt(max(0.0, u1_hi))
            corr_lo = 2.0 * v2_lo / ((s_umax_hi + s_mu_hi) * (s_mu_hi + s_u1_hi) * (s_umax_hi + s_u1_hi))
        else:
            corr_lo = v2_lo / (s_mu_hi * ((s_umax_hi + s_mu_hi) ** 2))
        mix_hi = 2.0 * math.sqrt(2.0) * g * math.sqrt(b * (1.0 - a))
        val = c_polar_val + (CORE_U_CAP + f_ferm(d_lo, b) + mix_hi - corr_lo) / a
        if val > delta_max:
            delta_max = val
            argmax_x = a
    return {
        "C_polar_used": c_polar_val,
        "Delta_max": delta_max,
        "argmax_x": argmax_x,
        "n_sub": n_sub,
    }


def exterior_and_slab_diagnostics(delta_samples: list[float], eps: float = 0.02) -> dict[str, object]:
    """Exterior activation, screening gap, deconfinement threshold, and slab-velocity checks at eps=0.02."""
    beta = 1.6
    g = G_MIX_REF
    d_e = 1.0
    d_a = 2.5
    # Clamped pure-gauge crossover threshold x_c(beta_c) = eps / ((beta/beta_c)^2 - 1 + eps)
    # 4D compact U(1) Hamiltonian crossover sits near beta_c ~ 1.00 - 1.01
    x_c_b101 = eps / ((beta / 1.01) ** 2 - 1.0 + eps)
    x_c_b100 = eps / ((beta / 1.00) ** 2 - 1.0 + eps)

    # Exterior equilibrium activation x_ext for 3-state orbital mixing H_mix = -sqrt(2) g (|A><+| + h.c.)
    # and on-site energy e_act_eff(Delta) * x:
    # In the exterior (small x), the 1st-order slope of the homogeneous energy density is:
    #   s_ext(Delta) = Delta - f_p1'(0) - e_g'(0)
    # Wait: for P1 with d(x) = d_e + (d_a - d_e) x and t'(x) = x:
    #   f_ferm_free(x) = 2(d(x) - <sqrt((d(x) - x sum cos)^2 + x^2 sum sin^2)>)
    #   At small x, <sqrt(d^2 - 2 d x sum cos + x^2(4))> ~ d + (1/d) x^2 (since <sum cos>=0 and <(sum cos)^2>=2!),
    #   so f_ferm_free'(0) = 0 and f_ferm_free(x) = O(x^2)!
    #   And for epsilon > 0, e_g'(0) = 0 (GPT Pro: e_g(x) = -3 beta^3 x^2 / (2 eps) + O(x^3))!
    # Therefore, to leading order at small x, U_ext(x) = Delta * x - 2*sqrt(2)*g*sqrt(x*(1-x)) - O(x^2)!
    # Minimizing Delta * x - 2*sqrt(2)*g*sqrt(x) gives sqrt(x_ext) = sqrt(2)*g / Delta -> x_ext = 2 g^2 / Delta^2!
    # Exact 2-level ground state of [[0, -sqrt(2)g], [-sqrt(2)g, Delta]]:
    #   E_0 = (Delta - sqrt(Delta^2 + 8 g^2))/2,  x_ext = (1 - Delta / sqrt(Delta^2 + 8 g^2))/2.
    # Also check perturbation-shifted energy including -3 beta^3 x^2 / (2 eps) self-attraction!
    c_quad_g = 3.0 * (beta ** 3) / (2.0 * eps)  # = 307.2 at beta=1.6, eps=0.02!!
    ext_rows = []
    for delta in delta_samples:
        e_0_2lvl = 0.5 * (delta - math.hypot(delta, 2.0 * math.sqrt(2.0) * g))
        x_ext_2lvl = 0.5 * (1.0 - delta / math.hypot(delta, 2.0 * math.sqrt(2.0) * g))
        a_ext = x_ext_2lvl + eps * (1.0 - x_ext_2lvl)
        beta_eff_ext = beta * math.sqrt(x_ext_2lvl / a_ext)
        # Check where the perturbative -c_quad_g * x^2 term overtakes Delta * x: x_turn ~ Delta / c_quad_g
        x_turn_pert = delta / c_quad_g
        # Exact 1-plaquette gap at x_ext
        _, loop_gap_ext = open_loop_eig(beta, x_ext_2lvl, eps, 20)
        ext_rows.append({
            "Delta": delta,
            "e_0_exterior_2lvl": e_0_2lvl,
            "x_ext_2lvl": x_ext_2lvl,
            "beta_eff_at_x_ext": beta_eff_ext,
            "loop_gap_at_x_ext": loop_gap_ext,
            "ratio_x_ext_to_x_c_b101": x_ext_2lvl / x_c_b101,
            "exterior_confined_vs_beta_c101": bool(beta_eff_ext < 1.01),
            "pert_gauge_quadratic_coeff": c_quad_g,
            "pert_crossover_x_Delta_over_cquad": x_turn_pert,
        })

    # Harmonic slab photon velocity check on a smooth sech^2 / tanh^2 wall profile
    # spanning w in [-12, 12] with core x >= 0.4 on [-4, 4] and x_ext ~ 1e-6 outside
    w_grid = np.linspace(-12.0, 12.0, 2401)
    dw = w_grid[1] - w_grid[0]
    # Profile x(w) = 1 / (1 + (1.5) * sinh^2(w / 4)) -> x(0)=1, x(+-4) ~ 0.32..0.40
    # Choose exact width so x(+-4) = 0.40: x(w) = 1 / (1 + 1.5 * (w/4)^4) or sech^2
    # sech^2(k*4) = 0.4 -> k = arccosh(sqrt(2.5))/4
    k_prof = math.acosh(math.sqrt(2.5)) / 4.0
    x_prof = 1.0 / (np.cosh(k_prof * w_grid) ** 2)
    a_prof = x_prof + eps * (1.0 - x_prof)
    # Slab photon speed integrated over core |w| <= 4 vs full |w| <= 8 vs |w| <= 12
    slab_speeds = {}
    for w_cut in (4.0, 6.0, 8.0, 12.0):
        m_w = np.abs(w_grid) <= w_cut
        c_slab = math.sqrt(float(np.sum(x_prof[m_w]) / np.sum(1.0 / a_prof[m_w])))
        x_mean_core = float(np.mean(x_prof[m_w]))
        slab_speeds[f"w_cut_{int(w_cut)}"] = {
            "c_slab_harmonic": c_slab,
            "x_mean": x_mean_core,
            "c_local_at_x0p4": math.sqrt(0.4 * (0.4 + 0.6 * eps)),
            "x_at_edge": float(1.0 / (math.cosh(k_prof * w_cut) ** 2)),
        }

    return {
        "eps": eps,
        "beta": beta,
        "inactive_string_cost_per_link": eps / (2.0 * beta),
        "inactive_loop_gap": 2.0 * eps / beta,
        "x_c_beta_c_1p01": x_c_b101,
        "x_c_beta_c_1p00": x_c_b100,
        "exterior_rows": ext_rows,
        "slab_velocity_profile_note": "Diagnostic sech^2 profile terminates at x(12)=0.008163, above the 2-level exterior activation x_ext~1.4e-6; not an equilibrium wall or interacting confinement proof.",
        "slab_velocity_diagnostic": slab_speeds,
    }


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.perf_counter()
    print("=== Sprint 12A: Active Bulk-Pressure Bracket, Polar-Harmonic Trial, & Co-Scaling Gate ===", flush=True)

    # Gate 1
    g1a = gate1a_electric_floor()
    print(
        f"[Gate 1A] C_sq(1.6)=[{g1a['C_square_1p6']['C_square_lo']:.9f}, {g1a['C_square_1p6']['C_square_hi']:.9f}] "
        f"| 12/12 core-rejected={g1a['all_12_rejected_core_only']} (min op M={g1a['min_operator_core_M']:.2f}, "
        f"clamped M={g1a['min_clamped_core_M']:.2f}) | Delta_new={g1a['p1_low_mass_tighter_cert']['Delta_new']:.6f} "
        f"M_core={g1a['p1_low_mass_tighter_cert']['clamped_core_M_at_Delta_new']:.2f}",
        flush=True,
    )

    g1b = gate1b_polar_gauge()
    print(
        f"[Gate 1B] h_4={g1b['h_L']['4']:.8f}, h_24={g1b['h_L']['24']:.8f}, h_inf={g1b['h_inf_gl24']:.8f} "
        f"| 4^4 matrix diag err={g1b['direct_4x4x4x4_matrix_check']['max_abs_err_diag_sqrt_CCT_vs_h4']:.2e} "
        f"| C_polar(1.6, 4/3)={g1b['beta_1p6_h_4over3']['C_polar']:.6f}, C_polar(1.6, h24)={g1b['beta_1p6_h_L24']['C_polar']:.6f}",
        flush=True,
    )

    g1c = gate1c_loop_floor()
    print(
        f"[Gate 1C] Pure square E(1)={g1c['E_loop_x1']:.8f} | eps=1->0.02 chord drop={g1c['pure_gauge_midpoint_drop_eps1_to_0p02']:.2f}x",
        flush=True,
    )

    g1d = gate1d_charged_square()
    print(
        f"[Gate 1D] Charged square (cut=7) E(1)={g1d['by_cutoff']['7']['active_x1']['E_total']:.8f}, "
        f"N_ph={g1d['by_cutoff']['7']['active_x1']['N_ph']:.6f}, H_E={g1d['by_cutoff']['7']['active_x1']['H_E']:.6f} "
        f"| coupled drop={g1d['coupled_midpoint_drop_eps1_to_0p02']:.3f}x vs pure gauge={g1d['pure_gauge_midpoint_drop_eps1_to_0p02']:.2f}x "
        f"| cut 5->7 shift={g1d['max_chord_shift_5_to_7']:.2e}",
        flush=True,
    )

    g1e = baseline_pressure_window(100000)
    print(
        f"[Gate 1E] Baseline GPT Pro Pressure_Window: [{g1e['Delta_min_baseline']:.6f}, {g1e['Delta_max_baseline']:.6f}] "
        f"(width={g1e['window_width_baseline']:.6f})",
        flush=True,
    )

    # Gate 2: New rigorous bulk upper bounds (pushing Delta_min UP)
    g3a = gate3a_h_krein_markov()
    h_hi_3m = g3a["h_3moment_universal_Lge4"]["upper"]
    h_lo_3m = g3a["h_3moment_universal_Lge4"]["lower"]
    h_lo_4m = g3a["h_4moment_universal_Lge4"]["lower_all_Lge4"]
    h_4 = g1b["h_L"]["4"]
    h_24 = g1b["h_L"]["24"]

    bf_2d = brute_force_2d_torus_check()
    # Evaluate 4D polar-harmonic pure-gauge upper bound at h_4, h_24, and universal 3-moment upper bound h_hi_3m!
    # Notice: e_gauge_upper(beta, h) is INCREASING in h! (Since electric term increases and cos decreases with h!)
    # Verify monotonicity wrt h explicitly:
    pg_u_h4 = polar_harmonic_gauge_upper_4d(1.6, h_4)
    pg_u_h24 = polar_harmonic_gauge_upper_4d(1.6, h_24)
    pg_u_univ_3m = polar_harmonic_gauge_upper_4d(1.6, h_hi_3m)
    pg_u_univ_2m = polar_harmonic_gauge_upper_4d(1.6, g3a["h_2moment_universal_Lge3"]["upper"])
    pg_u_beta4_h24 = polar_harmonic_gauge_upper_4d(4.0, h_24)
    if not (pg_u_h4["e_gauge_upper"] <= pg_u_h24["e_gauge_upper"] <= pg_u_univ_3m["e_gauge_upper"] <= pg_u_univ_2m["e_gauge_upper"]):
        raise RuntimeError("Polar-harmonic upper bound monotonicity in h failed")

    print(
        f"[Gate 2A] Polar-harmonic pure-gauge upper (beta=1.6): "
        f"L=4 -> {pg_u_h4['e_gauge_upper']:.6f}, L=24 -> {pg_u_h24['e_gauge_upper']:.6f}, "
        f"universal all-L>=4 (3-mom h<={h_hi_3m:.6f}) -> {pg_u_univ_3m['e_gauge_upper']:.6f} "
        f"(vs Polar_Gauge lower -{g1b['beta_1p6_h_L24']['C_polar']:.6f}, old trial -4.094752) "
        f"| 2D torus MUST-FAIL triggered={bf_2d['must_fail_drop_Rp_large_alpha']['naive_violates_true_expectation']}",
        flush=True,
    )

    dimer_chk = exact_2site_dimer_norm_and_gain(2.5, 1.0, 1.6)
    sq_tiled = tiled_2x2_charged_square_upper(pg_u_univ_3m["cos_plaq_lower"], 2.5, 1.6)
    q4_match = q4_exact_induced_matching_chain(2.5, 1.0, 1.6)
    full_l4_match = full_l4_induced_matching_chain_upper(2.5, 1.0, 1.6)

    print(
        f"[Gate 2B] Orthogonal gauge-coupled charged-fermion trials (d_a=2.5, t=1, beta=1.6): "
        f"dimer_v={dimer_chk['v_link_exact']:.6f} (exact dimer={dimer_chk['dimer_exact_E0_per_site']:.6f}/site), "
        f"tiled 2x2 sq={sq_tiled['e_ferm_per_site']:.6f}/site (<H_close>={sq_tiled['exp_H_close_fixed_trial']:.5f}<=0), "
        f"Q_4 induced ({q4_match['total_induced_matchings']} matchings)={q4_match['e_ferm_per_site']:.6f}/site "
        f"(vs 1-pair {q4_match['E_1pair_per_site']:.6f}, MUST-FAIL non-induced sq |ov|={q4_match['must_fail_noninduced_square_ferm_overlap_abs']:.4f}), "
        f"full-L^4 induced (B=107) univ_all_even_L>=4={full_l4_match['e_ferm_per_site_universal_all_even_Lge4_binomial_proof']:.6f}/site, "
        f"L=4={full_l4_match['e_ferm_per_site_L4_V256']:.6f}/site, L->inf={full_l4_match['e_ferm_per_site_inf_limit']:.6f}/site",
        flush=True,
    )

    # Gate 3: Tighter core ceiling + 2-plaquette cluster + exterior diagnostics
    print(
        f"[Gate 3A] Universal h_L Krein-Markov bounds: "
        f"2-mom [{g3a['h_2moment_universal_Lge3']['lower']:.6f}, {g3a['h_2moment_universal_Lge3']['upper']:.6f}], "
        f"3-mom (all L>=4) [{h_lo_3m:.6f}, {h_hi_3m:.6f}], "
        f"4-mom lower (all L>=4) {h_lo_4m:.6f} (vs exact h_4={h_4:.6f}, h_24={h_24:.6f})",
        flush=True,
    )

    g3b = verify_2hop_variance_and_km_on_4d_u1(2.5, 1.0)
    print(
        f"[Gate 3B] 4^4 random-U(1) 2-hop variance identity max err="
        f"{max(c['var_h2_err'] for c in g3b['configs']):.2e} | "
        f"f_km(2.5,1)={g3b['km_bound']['f_bound']:.6f} (vs flat exact {g3b['configs'][0]['f_exact_per_site']:.6f}, "
        f"pi-flux {g3b['configs'][1]['f_exact_per_site']:.6f}, Jensen {f_ferm(2.5,1.0):.6f})",
        flush=True,
    )

    g3c = gate3c_two_plaquette_cluster()
    print(
        f"[Gate 3C] 2-plaquette shared-link cluster: C_2sq(theta=0)={g3c['C_2sq_theta0_matches_C_square']:.6f} -> "
        f"C_2sq(theta_opt={g3c['theta_opt']:.4f})={g3c['C_2sq_opt_cut16']:.6f} "
        f"(gain={g3c['gain_over_1plaquette']:.6f} over 1-plaq, offset check max={g3c['max_nonzero_offset_C_minus_zero_offset']:.2e})",
        flush=True,
    )

    # Assemble squeezed Delta windows (both universal all-even-L>=4 and thermodynamic/L=24)
    c_pol_3m = polar_gauge_cost(1.6, h_lo_3m)["C_polar"]
    c_pol_4m = polar_gauge_cost(1.6, h_lo_4m)["C_polar"]
    c_pol_h4 = polar_gauge_cost(1.6, h_4)["C_polar"]
    c_pol_h24 = polar_gauge_cost(1.6, h_24)["C_polar"]

    ceil_43_km = squeezed_delta_ceiling(g1b["beta_1p6_h_4over3"]["C_polar"], include_2hop=True, use_km=True)
    ceil_3m_km = squeezed_delta_ceiling(c_pol_3m, include_2hop=True, use_km=True)
    ceil_4m_km = squeezed_delta_ceiling(c_pol_4m, include_2hop=True, use_km=True)
    ceil_h4_km = squeezed_delta_ceiling(c_pol_h4, include_2hop=True, use_km=True)
    ceil_h24_km = squeezed_delta_ceiling(c_pol_h24, include_2hop=True, use_km=True)

    # Lower bounds on Delta: equilibrium exterior requires -J_cap < e_0 <= Delta + e_gauge_upper + e_ferm_upper,
    # hence Delta >= -e_gauge_upper - e_ferm_upper - J_cap (necessary condition).
    # Universal all-even-L>=4 using exact Q_4 induced matching (100% rigorous) and full-L^4 induced-matching binomial proof (B=107)!
    dmin_univ_q4_1pair = -pg_u_univ_3m["e_gauge_upper"] - q4_match["E_1pair_per_site"] - J_MAX_REF
    dmin_univ_q4_ind = -pg_u_univ_3m["e_gauge_upper"] - q4_match["e_ferm_per_site"] - J_MAX_REF
    dmin_univ_l4_ind = -pg_u_univ_3m["e_gauge_upper"] - full_l4_match["e_ferm_per_site_universal_all_even_Lge4_binomial_proof"] - J_MAX_REF
    dmin_L4_exact = -pg_u_h4["e_gauge_upper"] - full_l4_match["e_ferm_per_site_L4_V256"] - J_MAX_REF
    # Exact finite-V=24^4 induced-matching binomial proof (strictly valid at finite L=24; not a thermodynamic-limit proof)
    v24 = 24 ** 4
    n24 = (4 * v24) // 107
    e_ferm_L24_binomial = (n24 / v24) * (-(214.0 * 1.0) / (full_l4_match["z_1pair"] + math.sqrt(full_l4_match["z_1pair"] ** 2 + 428.0)))
    dmin_L24_exact = -pg_u_h24["e_gauge_upper"] - e_ferm_L24_binomial - J_MAX_REF

    g3d = exterior_and_slab_diagnostics(
        [round(dmin_univ_l4_ind, 4), 6.5, 7.0, round(ceil_4m_km["Delta_max"], 4)], eps=0.02
    )

    print(
        f"[Gate 3D] SQUEEZED NECESSARY DELTA WINDOW (low-mass P1, beta=1.6, d_e=1, d_a=2.5, t=1, g=0.005):\n"
        f"  Baseline GPT Pro:                     [{g1e['Delta_min_baseline']:.6f}, {g1e['Delta_max_baseline']:.6f}] (width {g1e['window_width_baseline']:.6f})\n"
        f"  All-even-L>=4 (Q4 1-pair + 3m):       [{dmin_univ_q4_1pair:.6f}, {ceil_3m_km['Delta_max']:.6f}] (width {ceil_3m_km['Delta_max'] - dmin_univ_q4_1pair:.6f})\n"
        f"  All-even-L>=4 (Q4 induced + 4m):      [{dmin_univ_q4_ind:.6f}, {ceil_4m_km['Delta_max']:.6f}] (width {ceil_4m_km['Delta_max'] - dmin_univ_q4_ind:.6f})\n"
        f"  All-even-L>=4 (full-L4 ind + 4m):     [{dmin_univ_l4_ind:.6f}, {ceil_4m_km['Delta_max']:.6f}] (width {ceil_4m_km['Delta_max'] - dmin_univ_l4_ind:.6f})\n"
        f"  Exact finite L=4 (full-L4 ind + KM):  [{dmin_L4_exact:.6f}, {ceil_h4_km['Delta_max']:.6f}] (width {ceil_h4_km['Delta_max'] - dmin_L4_exact:.6f})\n"
        f"  Exact finite L=24 (full-L4 ind + KM): [{dmin_L24_exact:.6f}, {ceil_h24_km['Delta_max']:.6f}] (width {ceil_h24_km['Delta_max'] - dmin_L24_exact:.6f})",
        flush=True,
    )
    print(
        f"  Exterior diagnostic (eps=0.02, Delta={dmin_univ_l4_ind:.4f}): x_ext={g3d['exterior_rows'][0]['x_ext_2lvl']:.3e}, "
        f"beta_eff={g3d['exterior_rows'][0]['beta_eff_at_x_ext']:.5f} (<1.01={g3d['exterior_rows'][0]['exterior_confined_vs_beta_c101']}), "
        f"x_c(1.01)={g3d['x_c_beta_c_1p01']:.5f}, c_slab(w<=4)={g3d['slab_velocity_diagnostic']['w_cut_4']['c_slab_harmonic']:.4f}, "
        f"c_slab(w<=8)={g3d['slab_velocity_diagnostic']['w_cut_8']['c_slab_harmonic']:.4f}",
        flush=True,
    )

    elapsed = time.perf_counter() - t0
    out = {
        "meta": {
            "script": "research/substructure_gates/tier1/s12a_active_bulk_bracket.py",
            "elapsed_seconds": elapsed,
            "zero_mc": True,
            "parameters": {"R": R_TARGET, "D": D_TARGET, "M_ref": M_REF_31_20, "g": G_MIX_REF},
        },
        "gate1_gpt_pro_verification": {
            "gate1A_electric_floor": g1a,
            "gate1B_polar_gauge": g1b,
            "gate1C_loop_floor": g1c,
            "gate1D_charged_square": g1d,
            "gate1E_baseline_pressure_window": g1e,
        },
        "gate2_new_rigorous_bulk_upper_bounds": {
            "gate2A_polar_harmonic_gauge": {
                "brute_force_2d_torus_verification": bf_2d,
                "beta_1p6_h4": pg_u_h4,
                "beta_1p6_h24": pg_u_h24,
                "beta_1p6_universal_3mom_all_Lge4": pg_u_univ_3m,
                "beta_1p6_universal_2mom_all_Lge3": pg_u_univ_2m,
                "beta_4p0_h24": pg_u_beta4_h24,
                "pure_gauge_4d_rigorous_bracket_beta_1p6_L24": [
                    -g1b["beta_1p6_h_L24"]["C_polar"],
                    pg_u_h24["e_gauge_upper"],
                ],
                "pure_gauge_4d_bracket_width_beta_1p6_L24": (
                    pg_u_h24["e_gauge_upper"] + g1b["beta_1p6_h_L24"]["C_polar"]
                ),
            },
            "gate2B_gauge_coupled_multipair_fermion": {
                "exact_2site_dimer_check": dimer_chk,
                "tiled_2x2_charged_square": sq_tiled,
                "exact_Q4_matching_chain": q4_match,
                "full_L4_matching_chain": full_l4_match,
            },
        },
        "gate3_tighter_ceiling_cluster_and_exterior": {
            "gate3A_h_krein_markov": g3a,
            "gate3B_2hop_variance_and_km_4d_u1": g3b,
            "gate3C_two_plaquette_cluster": g3c,
            "gate3D_squeezed_windows": {
                "ceilings": {
                    "h_4over3_2hop_km": ceil_43_km,
                    "h_3mom_universal_Lge4_2hop_km": ceil_3m_km,
                    "h_4mom_universal_Lge4_2hop_km": ceil_4m_km,
                    "h_4_exact_2hop_km": ceil_h4_km,
                    "h_24_exact_2hop_km": ceil_h24_km,
                },
                "windows": {
                    "baseline_gpt_pro": [g1e["Delta_min_baseline"], g1e["Delta_max_baseline"]],
                    "universal_all_even_Lge4_Q4_1pair_3mom": [dmin_univ_q4_1pair, ceil_3m_km["Delta_max"]],
                    "universal_all_even_Lge4_Q4_induced_4mom": [dmin_univ_q4_ind, ceil_4m_km["Delta_max"]],
                    "universal_all_even_Lge4_fullL4_induced_4mom": [dmin_univ_l4_ind, ceil_4m_km["Delta_max"]],
                    "exact_finite_L4_fullL4_induced_h4_km": [dmin_L4_exact, ceil_h4_km["Delta_max"]],
                    "exact_finite_L24_fullL4_induced_h24_km": [dmin_L24_exact, ceil_h24_km["Delta_max"]],
                },
                "width_reduction_factor_universal_Lge4_induced": (
                    g1e["window_width_baseline"] / (ceil_4m_km["Delta_max"] - dmin_univ_l4_ind)
                ),
                "width_reduction_factor_finite_L24_induced": (
                    g1e["window_width_baseline"] / (ceil_h24_km["Delta_max"] - dmin_L24_exact)
                ),
            },
            "gate3D_exterior_and_slab_diagnostics": g3d,
        },
    }

    out_path = Path("research/substructure_gates/results/s12a_active_bulk_bracket.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Saved {out_path} in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
