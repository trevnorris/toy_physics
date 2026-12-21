#!/usr/bin/env python3
"""
Frontier A Stage 9 — Sprint 10 Neutral Lorentzian Continuum & Comoving-vs-Material Screen
(`S10N-lorentz-and-comoving`).

Executes two decisive, hypothesis-discriminating neutral physics tests motivated by
GPT Pro's Sprint 10 review (based on commit c0ffa54b9):

  Gate 1 — Lorentzian Continuum & Locality Kill-Test of Moving-Image P1 vs. Wilson-Free Polar:
    1A. Independent finite-amplitude polar-overlap check (N = 96, L_tau = 6) verifying
        exact unitarity, square identity, quadratic h -> h/2 convergence, q = 0 cancellation,
        and analytic TT+ == TT× equality for Moving-Image P1.
    1B. Multi-seed 4+1D symmetric box-rotation test (L_tau = L_0 = 8, all AP twists,
        N = 96 [3 seeds], 192 [3 seeds], 320 [2 seeds]) PLUS decisive ell/a -> 0 sweep
        (a = 0.9, 1.4, 2.0, 2.8, 3.5 at m = 0.8, plus (1.0, 1.6) and q_mult = 2), comparing:
          - Moving-Image P1 temporal TT+ / TT× (and MUST-FAIL unprojected full-simplex control),
          - P1 + Y^edge spatial TT+ / TT× on the same transverse plane (1, 2) and second plane (1, 3),
          - Wilson-Free Polar (A = m I + G) temporal TT+ / TT× control.
    1C. Mechanistic mode-by-mode (1 - Pi) D' leakage leak_j = residual_j / b_j vs. lambda_j * ell^2,
        plus real-space hop-distance locality tail of S = sqrt(Y) (Moving-Image P1) vs.
        S9N Wilson Polar vs. Wilson-Free Polar (m = 0.2, 0.8, 1.6).
    1D. Clean 3+1D simplicial refinement ladder (N = 64 -> 216 -> 512 on L = [8, 4, 4], L_tau = 8,
        shrinking BOTH ell/a AND q*ell cleanly by 2x, down to ell/a = 0.197) to test genuine
        joint continuum convergence of Time / Space -> 1.
    1E. Genuine oblique mixed-momentum (q_tau, q_x) TT wave test (eps cos(q_tau tau) cos(q_x x_0))
        on 4D N = 96 with exact curved 4D spatial spin connection + polar image overlap,
        calibrated directly against exact (q_tau = 0) spatial and (q_x = 0) temporal limits
        and the exact matched 5D finite-torus oblique target T_tor(q_tau, q_x).

  Gate 2 — Decisive b = 1 Pure Comoving Continuum Check (ell/a -> 0) vs. Grain-Material Controls:
    2A. 5D P1 + Y^edge ell/a -> 0 sweep (a = 0.6, 1.0, 1.4, 2.0, 2.8, 3.5 at m = 0.8, PLUS
        fixed dimensionless m*a = 1.12 ladder and (1.0, 1.6)) on N = 144 (2 seeds), 240 (2 seeds),
        and 320 (s0), testing whether pure comoving b = 1 (CONF_comp / C and Newtonian gamma_5(COMP))
        already converges to exact 5D Einstein continuum targets without extra material labels
        or k^4 soft modes.
    2B. Independent verification of all three GPT Pro grain-material controls:
          (i)   Centroid_Test (exact Jacobian P(C+D)P of S9N incremental star rule: complex
                eigenpairs, b(q1..q3), and ~48% longitudinal coordinate-wave error);
          (ii)  Fluid_Response (loaded directly from S9N JSON: one-mode backreaction shift,
                4D barotropic fluid c_s^2 & opposite lapse sign, archived N=320 channel spread
                and N=240 H_ss residual);
          (iii) Gaussian Neighbor-Moment Law (stress-free labels, exact 3e-16 DIFF check,
                b(2q) = 0.715 discriminant, exact mixed force J verified by random-displacement FD,
                fixed-kappa CONF/C blowup at a = 0.6, plus explicit 4D spatial zero-lapse check).

All operators are built from first principles using shared repository geometry/transport
primitives (zero hardcoded physics targets, zero AST assert statements, unique RNG seeds).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Callable

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import scipy.linalg as la
from scipy.special import kv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from research.substructure_gates.tier1 import s9n_edge_closed_p1_and_polar_gravity as s9n

s7n = s9n.s7n
s8n = s9n.s8n

GAM5 = s7n.GAM5
S9N_JSON_PATH = ROOT / "research" / "substructure_gates" / "results" / "s9n_edge_closed_p1_and_polar_gravity.json"
RESULT_PATH = ROOT / "research" / "substructure_gates" / "results" / "s10n_lorentz_and_comoving_continuum.json"


# ==============================================================================
# 0. Exact Continuum Torus Benchmarks (General d+1D, Arbitrary Oblique Wavevector)
# ==============================================================================

def _fp_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    s = np.sqrt(z)
    return -4.0 * a_cut * kv(1, 2.0 * a_cut * s) / s


def _fpp_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    return 4.0 * a_cut * a_cut * kv(2, 2.0 * a_cut * np.sqrt(z)) / z


def _div_diff_fp(za: np.ndarray, zb: np.ndarray, a_cut: float) -> np.ndarray:
    dz = zb - za
    co = np.abs(dz) < 1e-10
    mid = 0.5 * (za + zb)
    return np.where(co, _fpp_k0(mid, a_cut), (_fp_k0(zb, a_cut) - _fp_k0(za, a_cut)) / np.where(co, 1.0, dz))


def continuum_torus_tt_nd(
    Ls: np.ndarray,
    twists: tuple[float, ...],
    q_vec: np.ndarray,
    plane: tuple[int, int],
    m_val: float,
    a_cut: float,
    *,
    tail: float = 34.0,
) -> float:
    """
    Exact finite-torus continuum TT target T_tor(Q; plane) in D = len(Ls) Euclidean dimensions
    (D = 4 or 5) for arbitrary wavevector q_vec orthogonal to `plane = (p1, p2)`,
    with SmoothK0 regulator f(z) = 4 K_0(2 a sqrt(z)) and twist vector `twists` (each 0 or pi):
      T_tor(Q; p1, p2) = (1 / (2 V_D)) sum_k h(k^2 + m^2, (k + Q)^2 + m^2) * (k_{p1}^2 + k_{p2}^2).
    Handles both single-axis and oblique multi-axis wavevectors Q cleanly by keeping full signed
    grids along axes where q_vec[mu] != 0 and folding positive halves along axes where q_vec[mu] == 0.
    """
    D = int(len(Ls))
    vol = float(np.prod(Ls))
    p1, p2 = int(plane[0]), int(plane[1])
    k_grids: list[np.ndarray] = []
    w_grids: list[np.ndarray] = []

    for mu in range(D):
        La = float(Ls[mu])
        ta = float(twists[mu])
        qm = float(q_vec[mu])
        nmax = int(math.ceil(tail * La / (2.0 * a_cut * math.pi))) + int(math.ceil(abs(qm) * La / (2.0 * math.pi))) + 4
        if abs(qm) > 1e-12:
            # Keep full signed spectrum along wavevector axes
            ns = np.arange(-nmax, nmax + 1, dtype=np.float64)
            if abs(ta) < 1e-12:
                ka = (2.0 * math.pi / La) * ns
            elif abs(ta - math.pi) < 1e-12:
                ka = (math.pi / La) * (2.0 * ns + 1.0)
            else:
                raise ValueError(f"Unsupported twist {ta}")
            wa = np.ones_like(ka)
        else:
            # Fold symmetric non-negative half along zero-q axes
            if abs(ta) < 1e-12:
                ns = np.arange(0, nmax + 1, dtype=np.float64)
                ka = (2.0 * math.pi / La) * ns
                wa = np.where(ns == 0, 1.0, 2.0)
            elif abs(ta - math.pi) < 1e-12:
                ns = np.arange(0, nmax + 1, dtype=np.float64)
                ka = (math.pi / La) * (2.0 * ns + 1.0)
                wa = np.full(len(ns), 2.0, dtype=np.float64)
            else:
                raise ValueError(f"Unsupported twist {ta}")
        k_grids.append(ka)
        w_grids.append(wa)

    # Split into wavevector axes (inner) and zero-q axes (outer, pruned by UV tail)
    q_axes = [mu for mu in range(D) if abs(float(q_vec[mu])) > 1e-12]
    z_axes = [mu for mu in range(D) if abs(float(q_vec[mu])) <= 1e-12]

    # Outer product over zero-q axes
    mg_z = np.meshgrid(*[k_grids[mu] for mu in z_axes], indexing="ij")
    mw_z = np.meshgrid(*[w_grids[mu] for mu in z_axes], indexing="ij")
    K_z = {mu: arr.ravel() for mu, arr in zip(z_axes, mg_z)}
    K_z2 = sum(K_z[mu] ** 2 for mu in z_axes)
    W_z = np.ones_like(K_z2)
    for arr in mw_z:
        W_z = W_z * arr.ravel()
    keep_z = (2.0 * a_cut * np.sqrt(K_z2 + m_val * m_val)) <= (tail + 8.0)
    K_z2 = K_z2[keep_z]
    W_z = W_z[keep_z]
    K_plane2 = (K_z[p1][keep_z] ** 2) + (K_z[p2][keep_z] ** 2)

    # Inner product over wavevector axes
    mg_q = np.meshgrid(*[k_grids[mu] for mu in q_axes], indexing="ij")
    K_q = [arr.ravel() for arr in mg_q]
    Kq2 = sum(k ** 2 for k in K_q)
    Kq_plus2 = sum((k + float(q_vec[mu])) ** 2 for k, mu in zip(K_q, q_axes))
    keep_q = (2.0 * a_cut * np.sqrt(np.minimum(Kq2, Kq_plus2) + m_val * m_val)) <= (tail + 8.0)
    Kq2 = Kq2[keep_q]
    Kq_plus2 = Kq_plus2[keep_q]

    tot = 0.0
    m2 = m_val * m_val
    for start in range(0, len(W_z), 1024):
        sl = slice(start, start + 1024)
        za = (K_z2[sl] + m2)[:, None] + Kq2[None, :]
        zb = (K_z2[sl] + m2)[:, None] + Kq_plus2[None, :]
        hh = _div_diff_fp(za, zb, a_cut)
        tot += 0.5 * float(np.dot(W_z[sl] * K_plane2[sl], np.sum(hh, axis=1)))
    return float(tot / vol)


def continuum_torus_4d_inf_check(m_val: float, a_cut: float) -> dict[str, float]:
    """Cross-check continuum_torus_tt_nd in 4D against s7n's exact infinite-volume 4D TT coefficient."""
    # Infinite-volume 4D SmoothK0 TT coefficient: T_inf = (1 / (16 pi^2)) * ... wait: use s8n.continuum_infinite_q(4, m, a, q)!
    q_chk = 2.0 * math.pi / 16.0
    L_big = np.array([16.0, 12.0, 12.0, 12.0], dtype=np.float64)
    t_tor = continuum_torus_tt_nd(L_big, (math.pi,) * 4, np.array([q_chk, 0.0, 0.0, 0.0]), (1, 2), m_val, a_cut)
    t_inf = float(s8n.continuum_infinite_q(4, m_val, a_cut, q_chk)["T_inf"])
    return {
        "L_big": L_big.tolist(),
        "T_tor_4d": t_tor,
        "T_inf_4d": t_inf,
        "rel_diff": float(abs(t_tor - t_inf) / max(abs(t_inf), 1e-30)),
    }


# ==============================================================================
# 1. Shared d-Dimensional Simplicial Mesh & Moving-Image P1 / Spatial P1+Y^edge Core
# ==============================================================================

def make_relaxed_nd_mesh(d: int, n_sites: int, Ls: np.ndarray, seed: int, n_lloyd: int) -> dict[str, Any]:
    """Build a periodic Lloyd-relaxed Delaunay mesh in d = 3, 4, or 5 dimensions."""
    if d == 4:
        pts = s7n.make_relaxed_4d_points(n_sites, Ls, seed, n_lloyd=n_lloyd)
        return s7n.build_periodic_nd_delaunay(pts, Ls)
    if d == 5:
        rng = s8n._make_rng(seed)
        _, mesh = s8n.make_relaxed_5d_points(rng.random((n_sites, 5)) * Ls, Ls, n_lloyd=n_lloyd)
        return mesh
    if d == 3:
        rng = np.random.default_rng(seed)
        pts = rng.random((n_sites, 3)) * Ls
        for _ in range(n_lloyd):
            mesh_tmp = s7n.build_periodic_nd_delaunay(pts, Ls)
            s = mesh_tmp["sids"]
            v = mesh_tmp["vols0"]
            c = mesh_tmp["cents"]
            x = mesh_tmp["coords"]
            w_site = np.bincount(s.ravel(), weights=np.repeat(v, 4), minlength=n_sites)
            shift = np.zeros_like(pts)
            for k in range(4):
                np.add.at(shift, s[:, k], v[:, None] * (c - x[:, k]))
            pts = (pts + 0.7 * shift / w_site[:, None]) % Ls
        return s7n.build_periodic_nd_delaunay(pts, Ls)
    raise ValueError(f"Unsupported dimension d={d}")


def build_p1_gram_tensor_nd(mesh: dict[str, Any], twist: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Build the whitened d-dimensional flat P1 Gram tensor K[a, b, i, j] = (D_a^dag D_b)_{ij}
    in the scalar eigenbasis of Y = sum_a K[a, a], returning:
      (lam_Y, K_eig [d, d, n, n], U_Y [n, n], Y_realspace [n, n]).
    Works identically for d = 3 and d = 4.
    """
    d = int(mesh["d"])
    nv = d + 1
    n = int(mesh["n_sites"])
    s = mesh["sids"]
    v = mesh["vols0"]
    l = mesh["dlam"]
    w = mesh["tvecs"]
    V = np.bincount(s.ravel(), weights=np.repeat(v / float(nv), nv), minlength=n)
    z = np.exp(1.0j * (w @ twist)) / np.sqrt(V[s])
    K = np.zeros((n, n, d, d), dtype=np.complex128)
    for a in range(nv):
        for b in range(nv):
            u = v * z[:, a].conj() * z[:, b]
            np.add.at(K, (s[:, a], s[:, b]), u[:, None, None] * (l[:, a, :, None] * l[:, b, None, :]))
    Y = np.trace(K, axis1=2, axis2=3)
    Y = 0.5 * (Y + Y.conj().T)
    lam, U = la.eigh(Y)
    # Transform K[a, b] into scalar eigenbasis: shape (d, d, n, n)
    K_eig = U.conj().T @ K.transpose(2, 3, 0, 1) @ U
    return lam, K_eig, U, Y


def make_tt_plane_matrices_nd(d: int, plane: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    """Return traceless symmetric E_+ and E_x matrices in coordinate plane (p1, p2) of R^d."""
    p1, p2 = int(plane[0]), int(plane[1])
    Ep = np.zeros((d, d), dtype=np.float64)
    Ep[p1, p1] = 1.0
    Ep[p2, p2] = -1.0
    Ex = np.zeros((d, d), dtype=np.float64)
    Ex[p1, p2] = 1.0
    Ex[p2, p1] = 1.0
    return Ep, Ex


def moving_image_metrics(K_eig: np.ndarray, E: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    For a uniform spatial coframe perturbation exp(-eps E / 2), compute in the flat scalar
    eigenbasis:
      c_{ij} = (1/4) tr_s(|(D_0^dag D')_{ij}|^2)
      b_j    = (1/4) tr_s((D'^dag D')_{jj})
    """
    # M[a, c, i, j] = -0.5 sum_b K[a, b, i, j] E[c, b]
    M = -0.5 * np.einsum("abij,cb->acij", K_eig, E)
    scal = np.einsum("aaij->ij", M)
    biv = M - M.swapaxes(0, 1)
    c = (scal.real ** 2 + scal.imag ** 2) + 0.5 * np.sum(biv.real ** 2 + biv.imag ** 2, axis=(0, 1))
    b = 0.25 * np.einsum("abii,ab->i", K_eig, E @ E).real
    return c, b


def temporal_wsum_matrix(
    lam_with_zero: np.ndarray,
    a_cut: float,
    m_val: float,
    L_tau: float,
    q_mult: int = 1,
    bc: str = "ap",
    tail: float = 36.0,
) -> np.ndarray:
    """Exact Matsubara frequency-summed weight matrix W_{ij} for Moving-Image P1 temporal TT."""
    q = 2.0 * math.pi * float(q_mult) / L_tau
    x = lam_with_zero + m_val * m_val
    d_lam = lam_with_zero[None, :] - lam_with_zero[:, None]
    n_k = int(math.ceil(tail * L_tau / (2.0 * a_cut * math.pi))) + 2 * q_mult + 4
    ks_int = np.arange(-n_k, n_k + 1)
    if bc == "ap":
        ks_int = ks_int[ks_int % 2 != 0]
        fac = 1.0
    elif bc == "pair":
        fac = 0.5
    else:
        raise ValueError(f"Unsupported temporal bc={bc}")

    ks = ks_int.astype(np.float64) * (math.pi / L_tau)
    hk = np.zeros((len(x), len(x)), dtype=np.float64)
    for chunk in np.array_split(ks, max(1, len(ks) // 8)):
        za = x[None, :] + (chunk[:, None] ** 2)
        zb = x[None, :] + ((chunk[:, None] + q) ** 2)
        # za: (nc, m), zb: (nc, m) -> (nc, m, m) with i=row(a), j=col(b)
        hk += np.sum(_div_diff_fp(za[:, :, None], zb[:, None, :], a_cut), axis=0)
    f0 = np.sum(_fp_k0(x[None, :] + (ks[:, None] ** 2), a_cut), axis=0)
    return fac * (hk + (hk * d_lam - (f0[None, :] - f0[:, None])) / (q * q))


def eval_moving_image_temporal_tt(
    lam: np.ndarray,
    K_eig: np.ndarray,
    E: np.ndarray,
    W: np.ndarray,
    vol_tot: float,
) -> dict[str, Any]:
    """Evaluate projected Moving-Image P1 temporal TT, orthogonal dark-mode leakage, and full unprojected control."""
    c, b = moving_image_metrics(K_eig, E)
    ss = c / lam[:, None]
    residual = b - np.sum(ss, axis=0)
    min_res = float(np.min(residual))
    proj = float(2.0 * np.sum(ss * W[1:, 1:]) / vol_tot)
    dark = float(2.0 * np.dot(residual, W[0, 1:]) / vol_tot)
    return {
        "projected": proj,
        "dark_orthogonal": dark,
        "unprojected_full": proj + dark,
        "min_residual": min_res,
        "leak_frac_per_mode": (residual / np.maximum(b, 1e-30)),
    }


def spatial_edge_tt_infinitesimal_nd(
    mesh: dict[str, Any],
    E: np.ndarray,
    q: float,
    twist: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact infinitesimal O(eps^2) decomposition of spatial P1 + Y^edge TT response along axis 0
    for any dimension d = 3 or 4 and any transverse traceless E with E[0, :] == E[:, 0] == 0.
    Uses 2x2 GL2-Magnus quadrature on vertex-to-centroid and edge spin transport, matching s9n.
    """
    d = int(mesh["d"])
    nv = d + 1
    n = int(mesh["n_sites"])
    s = mesh["sids"]
    x = mesh["coords"]
    l = mesh["dlam"]
    v = mesh["vols0"]
    g_d = GAM5[:d]

    u_c = mesh["cents"][:, 0] * q
    cos_c = np.cos(u_c)[:, None, None]
    dx_v2c = mesh["cents"][:, None, :] - x

    # 2 subintervals of 2-point GL on vertex-to-centroid line
    us = x[:, :, 0]
    D0 = dx_v2c[:, :, 0]
    f_v2c = np.zeros_like(D0)
    p_v2c = np.zeros_like(D0)
    gl_pts = (0.25 - 0.25 / math.sqrt(3.0), 0.25 + 0.25 / math.sqrt(3.0))
    for st in (0.0, 0.5):
        for h_gl in gl_pts:
            z_q = q * (us + (st + h_gl) * D0)
            f_v2c += 0.25 * np.sin(z_q)
            p_v2c += 0.25 * np.cos(z_q) * np.sin(z_q)

    def slash(y: np.ndarray) -> np.ndarray:
        return np.einsum("msa,aij->msij", y, g_d)

    # First- and second-order spin transport U_{T<-i} = I + eps*omega + (eps^2/2)*(omega^2 + omega2)
    omega = -0.25 * q * f_v2c[:, :, None, None] * (g_d[0] @ slash(dx_v2c @ E))
    omega2 = -0.25 * q * p_v2c[:, :, None, None] * (g_d[0] @ slash(dx_v2c @ E @ E))
    L1 = -0.5 * cos_c * (l @ E)
    M2 = 0.25 * (cos_c * cos_c) * (l @ E @ E)
    A0 = slash(l)
    A1 = slash(L1) + A0 @ omega
    A2 = slash(M2) + 2.0 * (slash(L1) @ omega) + A0 @ (omega @ omega + omega2)

    A0_t = A0.conj().transpose(0, 1, 3, 2)
    A1_t = A1.conj().transpose(0, 1, 3, 2)
    A2_t = A2.conj().transpose(0, 1, 3, 2)

    y0 = np.einsum("mia,mja->mij", l, l)
    y1 = np.einsum("mia,mja->mij", L1, l) + np.einsum("mia,mja->mij", l, L1)
    y2 = np.einsum("mia,mja->mij", M2, l) + np.einsum("mia,mja->mij", l, M2) + 2.0 * np.einsum("mia,mja->mij", L1, L1)

    V = np.bincount(s.ravel(), weights=np.repeat(v / float(nv), nv), minlength=n)
    z_tw = np.exp(1.0j * (mesh["tvecs"] @ twist)) / np.sqrt(V[s])

    A_mat = np.zeros((n, n), dtype=np.complex128)
    B_mat = np.zeros((n, n), dtype=np.complex128)
    R_mat = np.zeros((n, n, 4, 4), dtype=np.complex128)
    S_mat = np.zeros((n, n), dtype=np.complex128)
    I4 = np.eye(4, dtype=np.complex128)

    for a in range(nv):
        for b in range(nv):
            F1 = A1_t[:, a] @ A0[:, b] + A0_t[:, a] @ A1[:, b]
            F2 = A2_t[:, a] @ A0[:, b] + A0_t[:, a] @ A2[:, b] + 2.0 * (A1_t[:, a] @ A1[:, b])
            V_sp = F1 - y1[:, a, b, None, None] * I4
            C_sp = np.trace(F2, axis1=1, axis2=2) / 4.0 - y2[:, a, b]
            step = x[:, b] - x[:, a]
            f_e = np.zeros(len(v), dtype=np.float64)
            for st in (0.0, 0.5):
                for h_gl in gl_pts:
                    f_e += 0.25 * np.sin(q * (x[:, a, 0] + (st + h_gl) * step[:, 0]))
            Z_e = -0.25 * q * f_e[:, None, None] * (g_d[0] @ np.einsum("ma,aij->mij", step @ E, g_d))
            A_off = C_sp + np.einsum("mij,mji->m", 2.0 * V_sp + y0[:, a, b, None, None] * Z_e, Z_e) / 4.0

            ij = (s[:, a], s[:, b])
            ii = (s[:, a], s[:, a])
            wt = z_tw[:, a].conj() * z_tw[:, b]
            K_ab = v * y0[:, a, b]
            L_ab = v * y1[:, a, b]
            F_ab = v[:, None, None] * V_sp
            H_ab = v * C_sp
            O_ab = v * A_off

            bsc = np.trace(F_ab, axis1=1, axis2=2) / 4.0
            np.add.at(A_mat, ij, K_ab * wt)
            np.add.at(B_mat, ij, (L_ab + bsc) * wt)
            np.add.at(B_mat, ii, -bsc / V[s[:, a]])
            np.add.at(R_mat, ij, (F_ab - bsc[:, None, None] * I4) * wt[:, None, None])
            np.add.at(R_mat, ii, (bsc / V[s[:, a]])[:, None, None] * I4)
            np.add.at(S_mat, ij, (H_ab - O_ab) * wt)
            np.add.at(S_mat, ii, O_ab / V[s[:, a]])

    A_mat = 0.5 * (A_mat + A_mat.conj().T)
    vals, U = la.eigh(A_mat)
    B_e = U.conj().T @ B_mat @ U
    S_diag = (U.conj().T @ S_mat @ U).diagonal().real
    R_e = U.conj().T @ R_mat.transpose(2, 3, 0, 1) @ U
    tr_R = np.einsum("iiab->ab", R_e) / 4.0
    cross = 2.0 * (B_e.conj() * tr_R).real
    norm_tr = (tr_R.real ** 2 + tr_R.imag ** 2)
    traceless = np.sum(R_e.real ** 2 + R_e.imag ** 2, axis=(0, 1)) / 4.0 - norm_tr
    return vals, S_diag, cross, norm_tr, traceless


def eval_spatial_edge_tt_from_parts(
    parts: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    a_cut: float,
    m_val: float,
    q: float,
    vol_spatial: float,
    L_tau: float,
    bc: str = "ap",
    tail: float = 36.0,
) -> float:
    """Evaluate spatial P1 + Y^edge TT coefficient from precomputed infinitesimal blocks."""
    vals, C_diag, X_cross, T_norm, V_tl = parts
    x = vals + m_val * m_val
    kn = int(math.ceil(tail * L_tau / (2.0 * a_cut * math.pi))) + 4
    ks_int = np.arange(-kn, kn + 1)
    if bc == "ap":
        ks_int = ks_int[ks_int % 2 != 0]
        fac = 1.0
    elif bc == "pair":
        fac = 0.5
    else:
        raise ValueError(f"Unsupported bc={bc}")
    freq = ks_int.astype(np.float64) * (math.pi / L_tau)
    fp_sum = fac * np.sum(_fp_k0(x[:, None] + (freq[None, :] ** 2), a_cut), axis=1)
    diff = x[:, None] - x[None, :]
    near = np.abs(diff) < 1e-9
    h = (fp_sum[:, None] - fp_sum[None, :]) / np.where(near, 1.0, diff)
    ii, jj = np.where(near)
    if len(ii) > 0:
        h[ii, jj] = fac * np.sum(_fpp_k0(0.5 * (x[ii] + x[jj])[:, None] + (freq[None, :] ** 2), a_cut), axis=1)
    return float(4.0 * (float(np.dot(fp_sum, C_diag)) + float(np.sum(h * (X_cross + T_norm + V_tl)))) / (vol_spatial * L_tau * q * q))


# ==============================================================================
# 2. Wilson-Free Polar Control & Real-Space Locality Helper
# ==============================================================================

def prep_4d_polar_operators(mesh4: dict[str, Any], twist4: np.ndarray) -> dict[str, Any]:
    """Assemble 4D Y[a,b], weak Dirac gradient G[a], and adjacency on a 4D simplicial mesh."""
    n = int(mesh4["n_sites"])
    s = mesh4["sids"]
    v = mesh4["vols0"]
    l = mesh4["dlam"]
    w = mesh4["tvecs"]
    V = np.bincount(s.ravel(), weights=np.repeat(v / 5.0, 5), minlength=n)
    z = np.exp(1.0j * (w @ twist4)) / np.sqrt(V[s])
    Y_tens = np.zeros((4, 4, n, n), dtype=np.complex128)
    G_vec = np.zeros((4, n, n), dtype=np.complex128)
    adj = np.zeros((n, n), dtype=bool)
    for i in range(5):
        for j in range(5):
            ij = (s[:, i], s[:, j])
            adj[ij] = True
            p = v * z[:, i].conj() * z[:, j]
            for a in range(4):
                np.add.at(G_vec[a], ij, p * (l[:, j, a] - l[:, i, a]) * 0.1)
                for b in range(4):
                    np.add.at(Y_tens[a, b], ij, p * l[:, i, a] * l[:, j, b])
    Y = np.trace(Y_tens, axis1=0, axis2=1)
    Y = 0.5 * (Y + Y.conj().T)
    lam, U = la.eigh(Y)
    return {
        "n": n,
        "lam": lam,
        "U": U,
        "Y_real": Y,
        "G_real": G_vec,
        "Y_eig": U.conj().T @ Y_tens @ U,
        "G_eig": U.conj().T @ G_vec @ U,
        "adj": adj,
        "ell": float((float(mesh4["volume"]) / float(n)) ** 0.25),
    }


def eval_wilson_free_polar_temporal(
    prep: dict[str, Any],
    plane: tuple[int, int],
    a_m_list: list[tuple[float, float]],
    L_tau: float,
    vol4: float,
    *,
    q_mult: int = 1,
    bc: str = "ap",
) -> dict[str, dict[str, float]]:
    """
    Analytic infinitesimal temporal TT+ and TT× response for Wilson-Free Polar (A = m I + G)
    across a list of (a, m) pairs. Computes SVD once per distinct mass m.
    """
    n = prep["n"]
    lam = np.maximum(prep["lam"], 0.0)
    Y_e = prep["Y_eig"]
    G_e = prep["G_eig"]
    Ep, Ex = make_tt_plane_matrices_nd(4, plane)
    gam4 = GAM5[:4]

    def slash4(vec4: np.ndarray) -> np.ndarray:
        return sum(np.kron(vec4[a], gam4[a]) for a in range(4))

    G_slash = slash4(G_e)
    pol_data = {}
    for pname, E in (("plus", Ep), ("cross", Ex)):
        dy = -np.einsum("ab,abij->ij", E, Y_e)
        dG = -0.5 * np.einsum("ab,bij->aij", E, G_e)
        dA = slash4(dG)
        pol_data[pname] = (dy, dA)

    def omega_polar(A_op: np.ndarray, dA_op: np.ndarray) -> np.ndarray:
        U_s, sv, Vh = la.svd(A_op, full_matrices=False)
        Rinv = 1.0 / (sv[:, None] + sv[None, :])
        B_s = U_s.conj().T @ dA_op @ Vh.conj().T
        return Vh.conj().T @ ((B_s - B_s.conj().T) * Rinv) @ Vh

    def norm4_blk(V_mat: np.ndarray) -> np.ndarray:
        blk = V_mat.reshape(n, 4, n, 4)
        return np.sum(blk.real ** 2 + blk.imag ** 2, axis=(1, 3)) / 4.0

    # Group by mass so SVD is done once per mass
    by_mass: dict[float, list[float]] = {}
    for a_c, m_v in a_m_list:
        by_mass.setdefault(float(m_v), []).append(float(a_c))

    out: dict[str, dict[str, float]] = {}
    for m_v, a_vals in by_mass.items():
        z = lam + m_v * m_v
        en = np.sqrt(z)
        en4 = np.repeat(en, 4)
        z4 = np.repeat(z, 4)
        A_op = m_v * np.eye(4 * n, dtype=np.complex128) + G_slash

        # Precompute B_norm and L_diff_norm for plus and cross
        pol_norms = {}
        for pname, (dy, dA) in pol_data.items():
            Om = omega_polar(A_op, dA)
            qp = np.kron(dy / (en[:, None] + en[None, :]), np.eye(4, dtype=np.complex128))
            B_op = qp + Om * en4[None, :]
            L_op = np.kron(dy, np.eye(4, dtype=np.complex128)) + Om * (z4[None, :] - z4[:, None])
            pol_norms[pname] = (norm4_blk(B_op), norm4_blk(L_op) - (dy.real ** 2 + dy.imag ** 2))

        for a_c in a_vals:
            q = 2.0 * math.pi * float(q_mult) / L_tau
            kn = int(math.ceil(36.0 * L_tau / (2.0 * a_c * math.pi))) + 2 * q_mult + 4
            ks_int = np.arange(-kn, kn + 1)
            if bc == "ap":
                ks_int = ks_int[ks_int % 2 != 0]
                fac = 1.0
            else:
                fac = 0.5
            ks = ks_int.astype(np.float64) * (math.pi / L_tau)

            def h_mat(q_shift: float) -> np.ndarray:
                hh = np.zeros((n, n), dtype=np.float64)
                for chunk in np.array_split(ks, max(1, len(ks) // 8)):
                    za = z[None, :] + (chunk[:, None] ** 2)
                    zb = z[None, :] + ((chunk[:, None] + q_shift) ** 2)
                    hh += np.sum(_div_diff_fp(za[:, :, None], zb[:, None, :], a_c), axis=0)
                return fac * hh

            hq = h_mat(q)
            h0 = h_mat(0.0)
            w_l = (hq - h0) / (2.0 * q * q)
            vol5 = vol4 * L_tau
            res_am = {}
            for pname in ("plus", "cross"):
                bn, ldiff = pol_norms[pname]
                val = (2.0 / vol5) * (float(np.sum(hq * bn)) + float(np.sum(w_l * ldiff)))
                res_am[pname] = val
            out[f"a{a_c:.2f}_m{m_v:.2f}"] = res_am
    return out


# ==============================================================================
# 3. Gate 1A..1E Runners
# ==============================================================================

def run_gate1a_finite_amp_polar_check(mesh96: dict[str, Any]) -> dict[str, Any]:
    """Finite-amplitude polar overlap self-consistency check on 4D N=96, L_tau=6."""
    L = np.asarray(mesh96["Ls"], dtype=np.float64)
    L_tau = 6.0
    vol4 = float(mesh96["volume"])
    vol5 = vol4 * L_tau
    a_c, m_v = 1.4, 0.8
    tw4 = np.full(4, math.pi, dtype=np.float64)
    lam, K_eig, _, _ = build_p1_gram_tensor_nd(mesh96, tw4)
    n = len(lam)
    I4 = np.eye(4, dtype=np.complex128)
    gam4 = GAM5[:4]
    ref = float(s9n.continuum_general_torus_5d(np.r_[L_tau, L], (math.pi,) * 4, m_v, a_c, q_mult=1, tail=34.0)["T_tor_23"])
    W_pair = temporal_wsum_matrix(np.r_[0.0, lam], a_c, m_v, L_tau, q_mult=1, bc="pair")

    def build_H_Y(E: np.ndarray, eps: float) -> tuple[np.ndarray, np.ndarray, float, float]:
        co = la.expm(-0.5 * eps * E)
        Y_e = np.einsum("abij,ab->ij", K_eig, co.T @ co)
        Y_e = 0.5 * (Y_e + Y_e.conj().T)
        ev, Uv = la.eigh(Y_e)
        root = (Uv * np.sqrt(ev)) @ Uv.conj().T
        inv_root = (Uv / np.sqrt(ev)) @ Uv.conj().T
        # D_0^dag D(eps) in flat scalar eigenbasis
        D0t = np.zeros((4 * n, 4 * n), dtype=np.complex128)
        for i_ax in range(4):
            for j_ax in range(4):
                g_comb = sum(co[k_ax, j_ax] * gam4[k_ax] for k_ax in range(4))
                D0t += np.kron(K_eig[i_ax, j_ax], gam4[i_ax] @ g_comb)
        W_ov = (np.repeat(1.0 / np.sqrt(lam), 4)[:, None] * D0t) @ np.kron(inv_root, I4)
        T_pol, _ = la.polar(W_ov)
        F_blk = T_pol @ np.kron(root, I4)
        mI = m_v * np.eye(4 * n, dtype=np.complex128)
        H_mat = np.block([[mI, F_blk.conj().T], [F_blk, -mI]])
        H_mat = 0.5 * (H_mat + H_mat.conj().T)
        u_err = float(np.max(np.abs(T_pol.conj().T @ T_pol - np.eye(4 * n))))
        sq_err = float(np.max(np.abs(F_blk.conj().T @ F_blk - np.kron(Y_e, I4))))
        return H_mat, Y_e, u_err, sq_err

    Ep, Ex = make_tt_plane_matrices_nd(4, (1, 2))
    out_pols = {}
    for pname, E in (("TT_plus", Ep), ("TT_cross", Ex)):
        an = eval_moving_image_temporal_tt(lam, K_eig, E, W_pair, vol5)
        H0, Y0, _, _ = build_H_Y(E, 0.0)
        h_rows = []
        for h_fd in (0.004, 0.002):
            Hp, Yp, u_err, sq_err = build_H_Y(E, h_fd)
            Hm, Ym, _, _ = build_H_Y(E, -h_fd)
            H1 = (Hp - Hm) / (2.0 * h_fd)
            H2 = (Hp + Hm - 2.0 * H0) / (h_fd * h_fd)
            Y1 = (Yp - Ym) / (2.0 * h_fd)
            Y2 = (Yp + Ym - 2.0 * Y0) / (h_fd * h_fd)
            ev_fd = s9n._eval_temporal_tt_perturbation(H0, H1, H2, Y0, Y1, Y2, L_tau, vol4, m_v, a_c)
            fd_ratio = float(ev_fd["M_TT_temporal"] / ref)
            an_ratio = float(an["projected"] / ref)
            h_rows.append({
                "h_fd": h_fd,
                "transport_unitarity_err": u_err,
                "square_err": sq_err,
                "analytic_over_ref": an_ratio,
                "finite_diff_over_ref": fd_ratio,
                "abs_err_over_ref": abs(fd_ratio - an_ratio),
                "static_q0_cancellation_err": float(ev_fd["static_q0_cancellation_err"]),
            })
        conv_ratio = h_rows[0]["abs_err_over_ref"] / max(h_rows[1]["abs_err_over_ref"], 1e-16)
        out_pols[pname] = {
            "analytic_over_ref": float(an["projected"] / ref),
            "unprojected_over_ref": float(an["unprojected_full"] / ref),
            "h_convergence_factor": float(conv_ratio),
            "fd_rows": h_rows,
        }

    pol_diff = abs(out_pols["TT_plus"]["analytic_over_ref"] - out_pols["TT_cross"]["analytic_over_ref"])
    return {
        "L_spatial": L.tolist(),
        "L_tau": L_tau,
        "a": a_c,
        "m": m_v,
        "T_tor_23_ref": ref,
        "analytic_plus_minus_cross_over_ref": float(pol_diff),
        "pols": out_pols,
    }


def run_gate1b_1c_4d_lorentz_and_locality(seeds_used: list[int]) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """
    Gate 1B: Multi-seed 4+1D symmetric box-rotation (L_tau = L_0 = 8, all AP twists) + ell/a -> 0 sweep
             + second transverse plane (1, 3) + Wilson-Free Polar control + unprojected MUST-FAIL.
    Gate 1C: Mode-by-mode (1 - Pi) D' leakage & real-space locality tails.
    Returns (gate1b_dict, gate1c_dict, mesh96_s0).
    """
    L = np.array([8.0, 3.0, 3.0, 3.0], dtype=np.float64)
    L_tau = 8.0
    vol4 = float(np.prod(L))
    vol5 = vol4 * L_tau
    tw4 = np.full(4, math.pi, dtype=np.float64)
    tw5 = (math.pi,) * 5

    a_m_q1 = [(0.9, 0.8), (1.4, 0.8), (2.0, 0.8), (2.8, 0.8), (3.5, 0.8), (1.0, 1.6)]
    q1 = 2.0 * math.pi / L[0]
    q2 = 4.0 * math.pi / L[0]

    # Exact matched 5D finite-torus benchmarks (and verify time-space exchange symmetry!)
    refs_q1: dict[str, float] = {}
    ref_exchange_max_err = 0.0
    for a_c, m_v in a_m_q1:
        r_space = continuum_torus_tt_nd(np.r_[L, L_tau], tw5, np.array([q1, 0.0, 0.0, 0.0, 0.0]), (1, 2), m_v, a_c)
        r_time = continuum_torus_tt_nd(np.r_[L_tau, L], tw5, np.array([q1, 0.0, 0.0, 0.0, 0.0]), (2, 3), m_v, a_c)
        ref_exchange_max_err = max(ref_exchange_max_err, abs(r_space - r_time) / max(abs(r_space), 1e-30))
        refs_q1[f"a{a_c:.2f}_m{m_v:.2f}"] = r_space
    ref_q2_14_08 = continuum_torus_tt_nd(np.r_[L, L_tau], tw5, np.array([q2, 0.0, 0.0, 0.0, 0.0]), (1, 2), 0.8, 1.4)

    seed_plan = [
        (96, [7310000, 7310100, 7310200]),
        (192, [7310001, 7310101, 7310201]),
        (320, [7310002, 7310102]),
    ]

    by_N: dict[str, Any] = {}
    leakage_out: dict[str, Any] = {}
    locality_out: dict[str, Any] = {}
    mesh96_s0: dict[str, Any] | None = None

    Ep12, Ex12 = make_tt_plane_matrices_nd(4, (1, 2))
    Ep13, Ex13 = make_tt_plane_matrices_nd(4, (1, 3))

    for n_sites, seed_list in seed_plan:
        ell = float((vol4 / float(n_sites)) ** 0.25)
        seed_rows = []
        for s_idx, seed in enumerate(seed_list):
            seeds_used.append(seed)
            mesh = make_relaxed_nd_mesh(4, n_sites, L, seed, n_lloyd=8)
            if n_sites == 96 and s_idx == 0:
                mesh96_s0 = mesh
            lam, K_eig, U_Y, Y_real = build_p1_gram_tensor_nd(mesh, tw4)
            lam0 = np.r_[0.0, lam]

            # Spatial P1 + Y^edge infinitesimal blocks on plane (1, 2) at q1 and q2
            sp12_p_q1 = spatial_edge_tt_infinitesimal_nd(mesh, Ep12, q1, tw4)
            sp12_x_q1 = spatial_edge_tt_infinitesimal_nd(mesh, Ex12, q1, tw4)
            sp12_p_q2 = spatial_edge_tt_infinitesimal_nd(mesh, Ep12, q2, tw4)
            sp12_x_q2 = spatial_edge_tt_infinitesimal_nd(mesh, Ex12, q2, tw4)

            # Second transverse plane (1, 3) on s0 seeds
            sp13_p_q1 = spatial_edge_tt_infinitesimal_nd(mesh, Ep13, q1, tw4) if s_idx == 0 else None
            sp13_x_q1 = spatial_edge_tt_infinitesimal_nd(mesh, Ex13, q1, tw4) if s_idx == 0 else None

            # Wilson-Free Polar control on s0 seeds
            wf_res = None
            prep_pol = None
            if s_idx == 0:
                prep_pol = prep_4d_polar_operators(mesh, tw4)
                wf_res = eval_wilson_free_polar_temporal(prep_pol, (1, 2), a_m_q1, L_tau, vol4, q_mult=1, bc="ap")

            am_rows: dict[str, Any] = {}
            for a_c, m_v in a_m_q1:
                tag = f"a{a_c:.2f}_m{m_v:.2f}"
                ref = refs_q1[tag]
                W_q1 = temporal_wsum_matrix(lam0, a_c, m_v, L_tau, q_mult=1, bc="ap")
                tp = eval_moving_image_temporal_tt(lam, K_eig, Ep12, W_q1, vol5)
                tx = eval_moving_image_temporal_tt(lam, K_eig, Ex12, W_q1, vol5)
                sp_p = eval_spatial_edge_tt_from_parts(sp12_p_q1, a_c, m_v, q1, vol4, L_tau, bc="ap")
                sp_x = eval_spatial_edge_tt_from_parts(sp12_x_q1, a_c, m_v, q1, vol4, L_tau, bc="ap")
                entry: dict[str, Any] = {
                    "ell_over_a": float(ell / a_c),
                    "q1_ell": float(q1 * ell),
                    "T_tor_ref": ref,
                    "time_plus_over_ref": float(tp["projected"] / ref),
                    "time_cross_over_ref": float(tx["projected"] / ref),
                    "time_pol_diff_over_ref": float(abs(tp["projected"] - tx["projected"]) / ref),
                    "space_plus_over_ref": float(sp_p / ref),
                    "space_cross_over_ref": float(sp_x / ref),
                    "time_over_space_plus": float(tp["projected"] / sp_p),
                    "unprojected_over_ref": float(tp["unprojected_full"] / ref),
                }
                if s_idx == 0 and sp13_p_q1 is not None and sp13_x_q1 is not None:
                    tp13 = eval_moving_image_temporal_tt(lam, K_eig, Ep13, W_q1, vol5)
                    sp13_p = eval_spatial_edge_tt_from_parts(sp13_p_q1, a_c, m_v, q1, vol4, L_tau, bc="ap")
                    entry["plane13_time_plus_over_ref"] = float(tp13["projected"] / ref)
                    entry["plane13_space_plus_over_ref"] = float(sp13_p / ref)
                    entry["plane13_time_over_space"] = float(tp13["projected"] / sp13_p)
                    entry["plane13_vs_12_time_rel_diff"] = float(abs(tp13["projected"] - tp["projected"]) / abs(tp["projected"]))
                    entry["plane13_vs_12_space_rel_diff"] = float(abs(sp13_p - sp_p) / abs(sp_p))
                if wf_res is not None:
                    wfp = wf_res[tag]["plus"]
                    wfx = wf_res[tag]["cross"]
                    entry["wilson_free_time_plus_over_ref"] = float(wfp / ref)
                    entry["wilson_free_time_cross_over_ref"] = float(wfx / ref)
                    entry["wilson_free_cross_over_plus"] = float(wfx / wfp)
                    entry["wilson_free_time_over_space_plus"] = float(wfp / sp_p)
                am_rows[tag] = entry

            # q_mult = 2 at a=1.4, m=0.8
            W_q2 = temporal_wsum_matrix(lam0, 1.4, 0.8, L_tau, q_mult=2, bc="ap")
            tp2 = eval_moving_image_temporal_tt(lam, K_eig, Ep12, W_q2, vol5)
            sp2_p = eval_spatial_edge_tt_from_parts(sp12_p_q2, 1.4, 0.8, q2, vol4, L_tau, bc="ap")
            sp2_x = eval_spatial_edge_tt_from_parts(sp12_x_q2, 1.4, 0.8, q2, vol4, L_tau, bc="ap")
            am_rows["q2_a1.40_m0.80"] = {
                "ell_over_a": float(ell / 1.4),
                "q2_ell": float(q2 * ell),
                "T_tor_ref": ref_q2_14_08,
                "time_plus_over_ref": float(tp2["projected"] / ref_q2_14_08),
                "space_plus_over_ref": float(sp2_p / ref_q2_14_08),
                "space_cross_over_ref": float(sp2_x / ref_q2_14_08),
                "time_over_space_plus": float(tp2["projected"] / sp2_p),
                "unprojected_over_ref": float(tp2["unprojected_full"] / ref_q2_14_08),
            }

            seed_rows.append({"seed": seed, "n_simplices": int(len(mesh["sids"])), "by_am": am_rows})

            # Gate 1C: Mode-by-mode (1 - Pi) D' leakage on s0 meshes
            if s_idx == 0:
                c12, b12 = moving_image_metrics(K_eig, Ep12)
                res12 = b12 - np.sum(c12 / lam[:, None], axis=0)
                leak = res12 / np.maximum(b12, 1e-30)
                q_edges = np.linspace(0, n_sites, 5, dtype=int)
                quartiles = []
                for qi in range(4):
                    sl = slice(int(q_edges[qi]), int(q_edges[qi + 1]))
                    quartiles.append({
                        "quartile": qi + 1,
                        "lambda_ell2_range": [float(lam[sl][0] * ell * ell), float(lam[sl][-1] * ell * ell)],
                        "mean_leak_frac": float(np.mean(leak[sl])),
                        "max_leak_frac": float(np.max(leak[sl])),
                    })
                # Check SmoothK0-weighted leakage across a = 0.9 -> 3.5!
                weighted_leaks = {}
                for a_c, m_v in [(0.9, 0.8), (1.4, 0.8), (2.0, 0.8), (2.8, 0.8), (3.5, 0.8)]:
                    # Weight each mode by |f'(m^2 + lam_j)| (typical UV envelope of SmoothK0)
                    wt_m = np.abs(_fp_k0(m_v * m_v + lam, a_c)) * b12
                    weighted_leaks[f"a{a_c:.2f}"] = float(np.sum(wt_m * leak) / np.sum(wt_m))
                leakage_out[f"N{n_sites}_s0"] = {
                    "ell": ell,
                    "lowest_10_IR_mean_lambda_ell2": float(np.mean(lam[:10] * ell * ell)),
                    "lowest_10_IR_mean_leak_frac": float(np.mean(leak[:10])),
                    "lowest_1_mode_lambda_ell2": float(lam[0] * ell * ell),
                    "lowest_1_mode_leak_frac": float(leak[0]),
                    "highest_10_UV_mean_leak_frac": float(np.mean(leak[-10:])),
                    "overall_mean_leak_frac": float(np.mean(leak)),
                    "quartiles": quartiles,
                    "smoothk0_weighted_leak_by_a": weighted_leaks,
                }

                # Gate 1C(ii): Real-space hop-distance locality tails on N = 96_s0 and N = 192_s0
                if n_sites in (96, 192) and prep_pol is not None:
                    dist_g = s9n._graph_distances(prep_pol["adj"])
                    # 1. Moving-Image P1 block S = sqrt(Y) and inverse S^{-1} = Y^{-1/2} in vertex space
                    S_real = (U_Y * np.sqrt(np.maximum(lam, 0.0))) @ U_Y.conj().T
                    Sinv_real = (U_Y / np.sqrt(np.maximum(lam, 1e-30))) @ U_Y.conj().T

                    def hop_profile_scalar(mat: np.ndarray) -> dict[str, float]:
                        w2 = mat.real ** 2 + mat.imag ** 2
                        tot = float(np.sum(w2))
                        d2_sq = float(np.sum(w2[dist_g == 2]) / tot)
                        d3_sq = float(np.sum(w2[dist_g >= 3]) / tot)
                        off_sq = float(np.sum(w2[dist_g >= 2]) / tot)
                        return {
                            "d0_diag_sq_frac": float(np.sum(w2[dist_g == 0]) / tot),
                            "d1_nbr_sq_frac": float(np.sum(w2[dist_g == 1]) / tot),
                            "d2_sq_frac": d2_sq,
                            "d3plus_sq_frac": d3_sq,
                            "off_nbr_sq_frac": off_sq,
                            "d2_frob_norm_frac": math.sqrt(d2_sq),
                            "d3plus_frob_norm_frac": math.sqrt(d3_sq),
                            "off_nbr_frob_norm_frac": math.sqrt(off_sq),
                        }

                    def hop_profile_spinor(mat4: np.ndarray) -> dict[str, float]:
                        blk = mat4.reshape(n_sites, 4, n_sites, 4)
                        w2 = np.sum(blk.real ** 2 + blk.imag ** 2, axis=(1, 3))
                        tot = float(np.sum(w2))
                        d2_sq = float(np.sum(w2[dist_g == 2]) / tot)
                        d3_sq = float(np.sum(w2[dist_g >= 3]) / tot)
                        off_sq = float(np.sum(w2[dist_g >= 2]) / tot)
                        return {
                            "d0_diag_sq_frac": float(np.sum(w2[dist_g == 0]) / tot),
                            "d1_nbr_sq_frac": float(np.sum(w2[dist_g == 1]) / tot),
                            "d2_sq_frac": d2_sq,
                            "d3plus_sq_frac": d3_sq,
                            "off_nbr_sq_frac": off_sq,
                            "d2_frob_norm_frac": math.sqrt(d2_sq),
                            "d3plus_frob_norm_frac": math.sqrt(d3_sq),
                            "off_nbr_frob_norm_frac": math.sqrt(off_sq),
                        }

                    gam4 = GAM5[:4]
                    G_real_s = sum(np.kron(prep_pol["G_real"][a], gam4[a]) for a in range(4))
                    Y_kron = np.kron(Y_real, np.eye(4, dtype=np.complex128))
                    polar_loc = {}
                    for m_loc in (0.2, 0.8, 1.6):
                        root_X = np.kron((U_Y * np.sqrt(np.maximum(lam, 0.0) + m_loc * m_loc)) @ U_Y.conj().T, np.eye(4, dtype=np.complex128))
                        P_wil, _ = la.polar(m_loc * np.eye(4 * n_sites, dtype=np.complex128) + G_real_s + 0.5 * ell * Y_kron)
                        P_wf, _ = la.polar(m_loc * np.eye(4 * n_sites, dtype=np.complex128) + G_real_s)
                        polar_loc[f"m{m_loc:.1f}"] = {
                            "s9n_wilson_polar_F": hop_profile_spinor(P_wil @ root_X),
                            "wilson_free_polar_F": hop_profile_spinor(P_wf @ root_X),
                            "wilson_free_P_only": hop_profile_spinor(P_wf),
                        }
                    n_pairs_tot = float(n_sites * n_sites)
                    locality_out[f"N{n_sites}_s0"] = {
                        "ell": ell,
                        "max_graph_diam": int(np.max(dist_g)),
                        "pair_frac_by_dist": {
                            "d0": float(np.sum(dist_g == 0) / n_pairs_tot),
                            "d1_nbr": float(np.sum(dist_g == 1) / n_pairs_tot),
                            "d2": float(np.sum(dist_g == 2) / n_pairs_tot),
                            "d3plus": float(np.sum(dist_g >= 3) / n_pairs_tot),
                            "off_nbr": float(np.sum(dist_g >= 2) / n_pairs_tot),
                        },
                        "moving_image_S_sqrtY": hop_profile_scalar(S_real),
                        "moving_image_Sinv_invSqrtY": hop_profile_scalar(Sinv_real),
                        "polar_by_mass": polar_loc,
                    }

        # Aggregate multi-seed summary
        agg: dict[str, Any] = {}
        all_tags = list(seed_rows[0]["by_am"].keys())
        for tag in all_tags:
            tp_vals = [r["by_am"][tag]["time_plus_over_ref"] for r in seed_rows]
            sp_vals = [r["by_am"][tag]["space_plus_over_ref"] for r in seed_rows]
            ts_vals = [r["by_am"][tag]["time_over_space_plus"] for r in seed_rows]
            unp_vals = [r["by_am"][tag]["unprojected_over_ref"] for r in seed_rows]
            agg[tag] = {
                "ell_over_a": seed_rows[0]["by_am"][tag]["ell_over_a"],
                "n_seeds": len(seed_rows),
                "time_plus_mean": float(np.mean(tp_vals)),
                "time_plus_sem": float(np.std(tp_vals, ddof=1) / math.sqrt(len(tp_vals))) if len(tp_vals) > 1 else 0.0,
                "space_plus_mean": float(np.mean(sp_vals)),
                "space_plus_sem": float(np.std(sp_vals, ddof=1) / math.sqrt(len(sp_vals))) if len(sp_vals) > 1 else 0.0,
                "time_over_space_mean": float(np.mean(ts_vals)),
                "time_over_space_sem": float(np.std(ts_vals, ddof=1) / math.sqrt(len(ts_vals))) if len(ts_vals) > 1 else 0.0,
                "unprojected_mean": float(np.mean(unp_vals)),
            }
        by_N[f"N{n_sites}"] = {
            "n_sites": n_sites,
            "ell": ell,
            "summary": agg,
            "seeds": seed_rows,
        }

    gate1b = {
        "L_spatial": L.tolist(),
        "L_tau": L_tau,
        "all_twists": "antiperiodic (pi, pi, pi, pi, pi)",
        "continuum_time_space_exchange_max_rel_err": float(ref_exchange_max_err),
        "by_N": by_N,
    }
    gate1c = {
        "mode_by_mode_orthogonal_leakage": leakage_out,
        "real_space_hop_locality": locality_out,
    }
    return gate1b, gate1c, mesh96_s0  # type: ignore[return-value]


def run_gate1d_3plus1d_continuum_ladder(seeds_used: list[int]) -> dict[str, Any]:
    """
    Gate 1D: Clean 3+1D simplicial refinement ladder (N = 64 -> 216 -> 512 on L = [8, 4, 4], L_tau = 8,
    all AP twists) shrinking BOTH ell/a AND q*ell cleanly by 2.0x (down to ell/a = 0.197, q*ell = 0.495)
    to decisively test whether Moving-Image P1 Time/Space converges to 1.000 in the joint continuum limit.
    """
    L3 = np.array([8.0, 4.0, 4.0], dtype=np.float64)
    L_tau = 8.0
    vol3 = float(np.prod(L3))
    vol4 = vol3 * L_tau
    tw3 = np.full(3, math.pi, dtype=np.float64)
    tw4 = (math.pi,) * 4
    q1 = 2.0 * math.pi / L3[0]
    a_m_list = [(1.4, 0.8), (2.4, 0.8), (3.2, 0.8)]

    inf_check = continuum_torus_4d_inf_check(0.8, 1.4)
    refs = {}
    ref_ex_err = 0.0
    for a_c, m_v in a_m_list:
        rs = continuum_torus_tt_nd(np.r_[L3, L_tau], tw4, np.array([q1, 0.0, 0.0, 0.0]), (1, 2), m_v, a_c)
        rt = continuum_torus_tt_nd(np.r_[L_tau, L3], tw4, np.array([q1, 0.0, 0.0, 0.0]), (2, 3), m_v, a_c)
        ref_ex_err = max(ref_ex_err, abs(rs - rt) / max(abs(rs), 1e-30))
        refs[f"a{a_c:.2f}_m{m_v:.2f}"] = rs

    Ep, Ex = make_tt_plane_matrices_nd(3, (1, 2))
    plan = [
        (64, [7410000, 7410100]),
        (216, [7410001, 7410101]),
        (512, [7410002]),
    ]
    by_N = {}
    for n_sites, slist in plan:
        ell = float((vol3 / float(n_sites)) ** (1.0 / 3.0))
        rows = []
        for seed in slist:
            seeds_used.append(seed)
            mesh3 = make_relaxed_nd_mesh(3, n_sites, L3, seed, n_lloyd=8)
            lam, K_eig, _, _ = build_p1_gram_tensor_nd(mesh3, tw3)
            lam0 = np.r_[0.0, lam]
            sp_p = spatial_edge_tt_infinitesimal_nd(mesh3, Ep, q1, tw3)
            sp_x = spatial_edge_tt_infinitesimal_nd(mesh3, Ex, q1, tw3)
            c12, b12 = moving_image_metrics(K_eig, Ep)
            leak = (b12 - np.sum(c12 / lam[:, None], axis=0)) / np.maximum(b12, 1e-30)

            am_d = {}
            for a_c, m_v in a_m_list:
                tag = f"a{a_c:.2f}_m{m_v:.2f}"
                ref = refs[tag]
                W = temporal_wsum_matrix(lam0, a_c, m_v, L_tau, q_mult=1, bc="ap")
                tp = eval_moving_image_temporal_tt(lam, K_eig, Ep, W, vol4)
                tx = eval_moving_image_temporal_tt(lam, K_eig, Ex, W, vol4)
                spp = eval_spatial_edge_tt_from_parts(sp_p, a_c, m_v, q1, vol3, L_tau, bc="ap")
                spx = eval_spatial_edge_tt_from_parts(sp_x, a_c, m_v, q1, vol3, L_tau, bc="ap")
                am_d[tag] = {
                    "ell_over_a": float(ell / a_c),
                    "q1_ell": float(q1 * ell),
                    "T_tor_4d_ref": ref,
                    "time_plus_over_ref": float(tp["projected"] / ref),
                    "time_cross_over_ref": float(tx["projected"] / ref),
                    "time_pol_diff_over_ref": float(abs(tp["projected"] - tx["projected"]) / ref),
                    "space_plus_over_ref": float(spp / ref),
                    "space_cross_over_ref": float(spx / ref),
                    "time_over_space_plus": float(tp["projected"] / spp),
                    "unprojected_over_ref": float(tp["unprojected_full"] / ref),
                }
            rows.append({
                "seed": seed,
                "n_tetrahedra": int(len(mesh3["sids"])),
                "lowest_10_IR_mean_leak_frac": float(np.mean(leak[:10])),
                "overall_mean_leak_frac": float(np.mean(leak)),
                "by_am": am_d,
            })
        agg = {}
        for a_c, m_v in a_m_list:
            tag = f"a{a_c:.2f}_m{m_v:.2f}"
            agg[tag] = {
                "ell_over_a": float(ell / a_c),
                "q1_ell": float(q1 * ell),
                "time_plus_mean": float(np.mean([r["by_am"][tag]["time_plus_over_ref"] for r in rows])),
                "space_plus_mean": float(np.mean([r["by_am"][tag]["space_plus_over_ref"] for r in rows])),
                "time_over_space_mean": float(np.mean([r["by_am"][tag]["time_over_space_plus"] for r in rows])),
                "unprojected_mean": float(np.mean([r["by_am"][tag]["unprojected_over_ref"] for r in rows])),
            }
        by_N[f"N{n_sites}"] = {"n_sites": n_sites, "ell": ell, "summary": agg, "seeds": rows}

    return {
        "L_spatial_3d": L3.tolist(),
        "L_tau": L_tau,
        "all_twists": "antiperiodic (pi, pi, pi, pi)",
        "continuum_4d_inf_crosscheck": inf_check,
        "continuum_exchange_max_rel_err": float(ref_ex_err),
        "by_N": by_N,
    }


def run_gate1e_oblique_mixed_momentum(mesh96: dict[str, Any]) -> dict[str, Any]:
    """
    Gate 1E: Genuine oblique mixed-momentum (q_tau, q_x) TT wave test on 4D N = 96_s0
    (L = [8, 3, 3, 3], L_tau = 8, all AP twists, a = 1.4, m = 0.8) for
      h_{12}(tau, x_0) = eps * cos(q_tau * tau) * cos(q_x * x_0) * E
    with exact 4D spatial curved Levi-Civita spin transport U_{T<-i}(s) and exact moving-image
    polar frame overlap T(s) = polar(S(0)^{-1} D(0)^dag D(s) S(s)^{-1}).

    Verifies BOTH limiting cases (pure spatial q_tau=0 and pure temporal q_x=0) against
    the exact analytic Gate 1B calculations, then evaluates the oblique wave Q = (q_1, q_1, 0, 0, 0)
    normalized by 0.5 * (q_tau^2 + q_x^2) * V_5 against exact T_tor(Q).
    """
    L = np.asarray(mesh96["Ls"], dtype=np.float64)
    L_tau = 8.0
    vol4 = float(mesh96["volume"])
    vol5 = vol4 * L_tau
    a_c, m_v = 1.4, 0.8
    q1 = 2.0 * math.pi / L[0]
    tw4 = np.full(4, math.pi, dtype=np.float64)
    tw5 = (math.pi,) * 5
    n = int(mesh96["n_sites"])
    s_idx = mesh96["sids"]
    v0 = mesh96["vols0"]
    l0 = mesh96["dlam"]
    V0 = np.bincount(s_idx.ravel(), weights=np.repeat(v0 / 5.0, 5), minlength=n)
    z_tw = np.exp(1.0j * (mesh96["tvecs"] @ tw4)) / np.sqrt(V0[s_idx])
    gam4 = GAM5[:4]
    edge96 = s9n.precompute_lifted_edges(mesh96)

    # Flat reference A0_{T,a} = gamma . dlam_{T,a} (M, 5, 4, 4)
    A0_flat = np.einsum("mak,krc->marc", l0, gam4)
    A0_flat_dag = np.swapaxes(A0_flat.conj(), 2, 3)

    def make_4d_spatial_tt_geom(E: np.ndarray, amp: float, qx: float) -> tuple[Callable, Callable, Callable | None]:
        if abs(qx) < 1e-12:
            co = la.expm(-0.5 * amp * E)
            einv_fn = lambda X: np.broadcast_to(co, (len(X), 4, 4)).copy()
            sqrtg_fn = lambda X: np.ones(len(X), dtype=np.float64)
            return einv_fn, sqrtg_fn, None
        # Exact 4D TT wave along x_0 with E in transverse (1, 2) plane (tr(E)=0, E^2 = diag(0,1,1,0))
        E2 = E @ E
        def einv_fn(X: np.ndarray) -> np.ndarray:
            h = amp * np.cos(qx * X[:, 0])
            ch = np.cosh(0.5 * h)
            sh = np.sinh(0.5 * h)
            I4 = np.eye(4, dtype=np.float64)
            return I4[None, :, :] + (ch - 1.0)[:, None, None] * E2[None, :, :] - sh[:, None, None] * E[None, :, :]

        def sqrtg_fn(X: np.ndarray) -> np.ndarray:
            return np.ones(len(X), dtype=np.float64)

        def om_fn(X: np.ndarray) -> np.ndarray:
            # Exact Levi-Civita connection for e^a_mu = (exp(+h E / 2))^a_mu:
            # omega_mu^{a b} has ONLY a=0 (or b=0) legs: omega_mu^{a 0} = +(1/2) h'(x_0) (e_a . E)_mu
            #Wait: let's check exact sign against s9n.make_general_tt_wave_geometry!
            # For E = diag(0, 1, -1, 0): e^1 = exp(+h/2) dx_1 => de^1 = (1/2) h' dx_0 ^ e^1
            # => omega^1_0 = +(1/2) h' e^1 = +(1/2) h' exp(+h/2) dx_1.
            # With s7n convention omega[m, mu, a, b] = omega_mu^{ab}:
            # omega_{mu}^{a 0} = +0.5 * h' * (exp(+h E / 2) @ E)[a, mu], omega_{mu}^{0 a} = -omega_{mu}^{a 0}.
            h = amp * np.cos(qx * X[:, 0])
            hp = -amp * qx * np.sin(qx * X[:, 0])
            ch = np.cosh(0.5 * h)
            sh = np.sinh(0.5 * h)
            # exp(+h E / 2) @ E = ch * E + sh * E^2 (since E^3 = E!)
            e_E = ch[:, None, None] * E[None, :, :] + sh[:, None, None] * E2[None, :, :]
            om = np.zeros((len(X), 4, 4, 4), dtype=np.float64)
            # a in {1, 2}, mu in {1, 2}
            term = 0.5 * hp[:, None, None] * e_E  # [m, a, mu]
            om[:, :, :, 0] = np.swapaxes(term, 1, 2)  # [m, mu, a]
            om[:, :, 0, :] = -np.swapaxes(term, 1, 2)
            return om

        return einv_fn, sqrtg_fn, om_fn

    # Verify Cartan torsion-free on 4D spatial TT wave at amp = 0.02
    Ep, Ex = make_tt_plane_matrices_nd(4, (1, 2))
    ef_chk, _, of_chk = make_4d_spatial_tt_geom(Ex, 0.02, q1)
    rng_chk = np.random.default_rng(7510001)
    pts_chk = rng_chk.random((32, 4)) * L
    cartan_err_4d = float(s9n.verify_cartan_torsion_free(4, ef_chk, of_chk, pts_chk))

    # Flat S0^{-1}
    asm0 = s9n.assemble_p1_and_scalars(mesh96, edge96, lambda X: np.broadcast_to(np.eye(4), (len(X), 4, 4)).copy(), lambda X: np.ones(len(X)), None)
    mats0 = s9n.build_twisted_matrices(asm0, tw4)
    ev0, U0 = la.eigh(mats0["X"])
    S0_inv = (U0 / np.sqrt(ev0)) @ U0.conj().T

    def build_curved_H_and_Yedge(E: np.ndarray, amp: float, qx: float) -> tuple[np.ndarray, np.ndarray, float, float]:
        ef, sf, of = make_4d_spatial_tt_geom(E, amp, qx)
        asm = s9n.assemble_p1_and_scalars(mesh96, edge96, ef, sf, of, n_sub=2)
        mats = s9n.build_twisted_matrices(asm, tw4)
        X_cur = mats["X"]
        Y_edge_cur = mats["Y_edge"]
        ev_c, U_c = la.eigh(X_cur)
        S_cur = (U_c * np.sqrt(ev_c)) @ U_c.conj().T
        S_cur_inv = (U_c / np.sqrt(ev_c)) @ U_c.conj().T

        # Assemble D(0)^dag D(amp) directly from flat A0_flat and curved A_cur
        einv_c = ef(mesh96["cents"])
        l_fr = np.einsum("mku,mau->mak", einv_c, l0)
        if of is None:
            U_v2c = np.broadcast_to(np.eye(4, dtype=np.complex128), (len(v0), 5, 4, 4))
        else:
            U_v2c = s7n.transport_spin_nd_gl2(4, of, mesh96["x0_v2c"], mesh96["x1_v2c"], n_sub=2).reshape(-1, 5, 4, 4)
        A_cur = np.einsum("mak,krc->marc", l_fr, gam4) @ U_v2c
        D0_Dcur_blk = np.zeros((n, n, 4, 4), dtype=np.complex128)
        for aa in range(5):
            for bb in range(5):
                wt = v0 * z_tw[:, aa].conj() * z_tw[:, bb]
                np.add.at(D0_Dcur_blk, (s_idx[:, aa], s_idx[:, bb]), wt[:, None, None] * (A0_flat_dag[:, aa] @ A_cur[:, bb]))
        D0_Dcur = D0_Dcur_blk.transpose(0, 2, 1, 3).reshape(4 * n, 4 * n)
        W_ov = S0_inv @ D0_Dcur @ S_cur_inv
        T_pol, _ = la.polar(W_ov)
        F_blk = T_pol @ S_cur
        mI = m_v * np.eye(4 * n, dtype=np.complex128)
        H_mat = np.block([[mI, F_blk.conj().T], [F_blk, -mI]])
        H_mat = 0.5 * (H_mat + H_mat.conj().T)
        u_err = float(np.max(np.abs(T_pol.conj().T @ T_pol - np.eye(4 * n))))
        sq_err = float(np.max(np.abs(F_blk.conj().T @ F_blk - X_cur)))
        return H_mat, Y_edge_cur, u_err, sq_err

    def eval_matsubara_second_var_ap(
        H0: np.ndarray,
        H1: np.ndarray,
        H2: np.ndarray,
        Y0: np.ndarray,
        Y1: np.ndarray,
        Y2: np.ndarray,
        q_tau: float,
    ) -> float:
        """
        Exact O(eps^2) second derivative of paired SmoothK0 action for s(tau) = eps * cos(q_tau * tau)
        with AP temporal twist (k_tau = (2k+1) pi / L_tau).
        When q_tau == 0, s(tau) = eps (constant in tau, cos^2 avg = 1 instead of 1/2), so the
        returned value is the exact static second derivative d^2 Gamma / d eps^2 (at q_tau = 0)!
        When q_tau > 0, returns exact d^2 Gamma / d eps^2 for eps * cos(q_tau * tau).
        """
        E_h, U_h = la.eigh(H0)
        lam_y, U_y = la.eigh(Y0)
        zh0 = E_h * E_h
        zy0 = np.maximum(lam_y, 0.0) + m_v * m_v

        H1e = U_h.conj().T @ H1 @ U_h
        H2e = U_h.conj().T @ H2 @ U_h
        H1_abs2 = H1e.real ** 2 + H1e.imag ** 2
        H2_sq_diag = 2.0 * E_h * np.diag(H2e).real + 2.0 * np.sum(H1_abs2, axis=1)
        E_sum2 = (E_h[:, None] + E_h[None, :]) ** 2

        Y1e = U_y.conj().T @ Y1 @ U_y
        Y2e = U_y.conj().T @ Y2 @ U_y
        Y1_abs2 = Y1e.real ** 2 + Y1e.imag ** 2
        Y2_diag = np.diag(Y2e).real

        kn = int(math.ceil(36.0 * L_tau / (2.0 * a_c * math.pi))) + 6
        ks_int = np.arange(-kn, kn + 1)
        ks_int = ks_int[ks_int % 2 != 0]
        ks = ks_int.astype(np.float64) * (math.pi / L_tau)

        # Factor 1.0 for static q_tau == 0 (cos(0)=1); 0.5 for cos(q_tau * tau) when q_tau > 0
        c2_fac = 1.0 if abs(q_tau) < 1e-12 else 0.5
        g2_f = 0.0
        g2_s = 0.0
        for k in ks:
            zha = k * k + zh0
            zhb = (k + q_tau) ** 2 + zh0
            zya = k * k + zy0
            zyb = (k + q_tau) ** 2 + zy0
            hh_f = _div_diff_fp(zha[:, None], zhb[None, :], a_c)
            hh_s = _div_diff_fp(zya[:, None], zyb[None, :], a_c)
            # Fermion (normalized by 1/8 for 8n doubled H):
            # Note: for cos(q tau), diagonal is (1/2) (H^2)_2, sideband is 2*(1/4) = (1/2) * [(Ea+Eb)^2 + q_tau^2] |H1|^2
            # For static q_tau=0, diagonal is 1.0 * (H^2)_2, off-diag is 1.0 * (Ea+Eb)^2 |H1|^2!
            g2_f += (c2_fac / 8.0) * (
                float(np.dot(_fp_k0(zha, a_c), H2_sq_diag))
                + float(np.sum(hh_f * (E_sum2 + q_tau * q_tau) * H1_abs2))
            )
            g2_s += c2_fac * (
                float(np.dot(_fp_k0(zya, a_c), Y2_diag))
                + float(np.sum(hh_s * Y1_abs2))
            )
        return float(g2_f - g2_s)

    h_fd = 0.002
    ref_time = continuum_torus_tt_nd(np.r_[L_tau, L], tw5, np.array([q1, 0.0, 0.0, 0.0, 0.0]), (2, 3), m_v, a_c)
    ref_space = continuum_torus_tt_nd(np.r_[L, L_tau], tw5, np.array([q1, 0.0, 0.0, 0.0, 0.0]), (1, 2), m_v, a_c)
    ref_oblique = continuum_torus_tt_nd(np.r_[L_tau, L], tw5, np.array([q1, q1, 0.0, 0.0, 0.0]), (2, 3), m_v, a_c)

    H0_flat, Y0_flat, _, _ = build_curved_H_and_Yedge(Ep, 0.0, 0.0)
    pol_out = {}
    for pname, E in (("TT_plus", Ep), ("TT_cross", Ex)):
        # Exact Einstein-Hilbert TT normalization (matching s9n line 1534):
        #   For h = eps cos(q x), (-1/2) int sqrt(g) R = (1/4) int (d h)^2 = (1/8) eps^2 q^2 V_5,
        #   so d^2 Gamma / d eps^2 = (1/4) q^2 V_5 M_TT  =>  M_TT = (4 / (q^2 V_5)) * g2.
        #   For oblique standing wave h = eps cos(q_tau tau) cos(q_x x_0),
        #   int (nabla h)^2 = (1/4) eps^2 (q_tau^2 + q_x^2) V_5  =>  (-1/2) int sqrt(g) R = (1/16) eps^2 (q_tau^2 + q_x^2) V_5,
        #   so d^2 Gamma / d eps^2 = (1/8) (q_tau^2 + q_x^2) V_5 M_oblique  =>  M_oblique = (8 / ((q_tau^2 + q_x^2) V_5)) * g2.

        # Pure temporal (qx = 0, q_tau = q1)
        Hp_t, Yp_t, u_t, sq_t = build_curved_H_and_Yedge(E, h_fd, 0.0)
        Hm_t, Ym_t, _, _ = build_curved_H_and_Yedge(E, -h_fd, 0.0)
        g2_time = eval_matsubara_second_var_ap(
            H0_flat,
            (Hp_t - Hm_t) / (2.0 * h_fd),
            (Hp_t + Hm_t - 2.0 * H0_flat) / (h_fd * h_fd),
            Y0_flat,
            (Yp_t - Ym_t) / (2.0 * h_fd),
            (Yp_t + Ym_t - 2.0 * Y0_flat) / (h_fd * h_fd),
            q1,
        )
        M_time_fd = (4.0 / (q1 * q1 * vol5)) * g2_time

        # Curved spatial profile (qx = q1): used for BOTH pure spatial (q_tau = 0) AND oblique (q_tau = q1)
        Hp_x, Yp_x, u_x, sq_x = build_curved_H_and_Yedge(E, h_fd, q1)
        Hm_x, Ym_x, _, _ = build_curved_H_and_Yedge(E, -h_fd, q1)
        H1_x = (Hp_x - Hm_x) / (2.0 * h_fd)
        H2_x = (Hp_x + Hm_x - 2.0 * H0_flat) / (h_fd * h_fd)
        Y1_x = (Yp_x - Ym_x) / (2.0 * h_fd)
        Y2_x = (Yp_x + Ym_x - 2.0 * Y0_flat) / (h_fd * h_fd)

        g2_space = eval_matsubara_second_var_ap(H0_flat, H1_x, H2_x, Y0_flat, Y1_x, Y2_x, 0.0)
        M_space_fd = (4.0 / (q1 * q1 * vol5)) * g2_space

        g2_oblique = eval_matsubara_second_var_ap(H0_flat, H1_x, H2_x, Y0_flat, Y1_x, Y2_x, q1)
        M_oblique_fd = (8.0 / ((q1 * q1 + q1 * q1) * vol5)) * g2_oblique

        # Exact analytic references for pure time and pure space on this same mesh
        lam96, K96, _, _ = build_p1_gram_tensor_nd(mesh96, tw4)
        W96 = temporal_wsum_matrix(np.r_[0.0, lam96], a_c, m_v, L_tau, q_mult=1, bc="ap")
        M_time_an = eval_moving_image_temporal_tt(lam96, K96, E, W96, vol5)["projected"]
        sp_parts = spatial_edge_tt_infinitesimal_nd(mesh96, E, q1, tw4)
        M_space_an = eval_spatial_edge_tt_from_parts(sp_parts, a_c, m_v, q1, vol4, L_tau, bc="ap")

        pol_out[pname] = {
            "transport_unitarity_err_curved": u_x,
            "square_err_curved": sq_x,
            "pure_time_fd_over_ref": float(M_time_fd / ref_time),
            "pure_time_analytic_over_ref": float(M_time_an / ref_time),
            "pure_time_fd_vs_analytic_rel_err": float(abs(M_time_fd - M_time_an) / max(abs(M_time_an), 1e-30)),
            "pure_space_fd_over_ref": float(M_space_fd / ref_space),
            "pure_space_analytic_over_ref": float(M_space_an / ref_space),
            "pure_space_fd_vs_analytic_rel_err": float(abs(M_space_fd - M_space_an) / max(abs(M_space_an), 1e-30)),
            "oblique_fd_over_ref": float(M_oblique_fd / ref_oblique),
            "mean_of_time_and_space_over_ref": float(0.5 * (M_time_fd / ref_time + M_space_fd / ref_space)),
            "oblique_minus_avg_time_space": float(M_oblique_fd / ref_oblique - 0.5 * (M_time_fd / ref_time + M_space_fd / ref_space)),
        }

    return {
        "N": n,
        "L_spatial": L.tolist(),
        "L_tau": L_tau,
        "a": a_c,
        "m": m_v,
        "h_fd": h_fd,
        "cartan_torsion_4d_tt_eps002": cartan_err_4d,
        "T_tor_time_ref": ref_time,
        "T_tor_space_ref": ref_space,
        "T_tor_oblique_ref": ref_oblique,
        "oblique_cross_over_plus": float(pol_out["TT_cross"]["oblique_fd_over_ref"] / pol_out["TT_plus"]["oblique_fd_over_ref"]),
        "pols": pol_out,
    }


# ==============================================================================
# 4. Gate 2A — 5D Pure Comoving (b = 1) ell/a -> 0 Continuum Check
# ==============================================================================

def run_gate2a_5d_comoving_continuum(seeds_used: list[int]) -> dict[str, Any]:
    """
    Decisive test of whether pure comoving b = 1 (CONF_comp / C and Newtonian gamma_5(COMP))
    already converges to exact 5D Einstein continuum targets as ell / a -> 0, WITHOUT needing
    a b ~ 0.52 labeled material or k^4 soft modes.

    Sweeps:
      - Fixed m = 0.8: a = 0.6, 1.0, 1.4, 2.0, 2.8, 3.5 (driving 5D ell/a from 1.82 down to 0.30!)
      - Fixed dimensionless m * a = 1.12: (1.4, 0.8), (2.0, 0.56), (2.8, 0.40)
      - High-mass control: (1.0, 1.6)
    Meshes: N = 144 (2 seeds), N = 240 (2 seeds), N = 320 (s0).
    Full 5D Newtonian (phi, psi) Hessians (frozen & compensated b = 1) on N = 144 (2 seeds) and N = 240 (2 seeds).
    """
    Ls = np.array([6.0, 2.8, 2.8, 2.8, 2.8], dtype=np.float64)
    L0, Lp = float(Ls[0]), float(Ls[1])
    vol = float(np.prod(Ls))
    q0 = 2.0 * math.pi / L0
    q2 = q0 * q0
    q_vec = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)

    a_m_pairs = [
        (0.6, 0.8),
        (1.0, 0.8),
        (1.4, 0.8),
        (2.0, 0.8),
        (2.8, 0.8),
        (3.5, 0.8),
        (2.0, 0.56),
        (2.8, 0.40),
        (1.0, 1.6),
    ]
    tw_orig = [np.array([math.pi, math.pi, math.pi, math.pi, math.pi]), np.array([0.0, math.pi, math.pi, math.pi, math.pi])]
    tw_swap = [np.array([math.pi, 0.0, math.pi, math.pi, math.pi]), np.array([0.0, 0.0, math.pi, math.pi, math.pi])]

    # Precompute exact finite-torus continuum benchmarks (orig_tw and swap_tw — matching s9n)
    refs_orig: dict[tuple[float, float], dict[str, float]] = {}
    refs_swap: dict[tuple[float, float], dict[str, float]] = {}
    refs_newt: dict[tuple[float, float], dict[str, float]] = {}
    for ac, ms in a_m_pairs:
        refs_orig[(ac, ms)] = s9n.continuum_general_torus_5d(Ls, (math.pi, math.pi, math.pi, math.pi), ms, ac, q_mult=1, long_twist_mode="pair")
        refs_swap[(ac, ms)] = s9n.continuum_general_torus_5d(Ls, (0.0, math.pi, math.pi, math.pi), ms, ac, q_mult=1, long_twist_mode="pair")
        refs_newt[(ac, ms)] = s9n.continuum_newtonian_5d_torus(L0, Lp, ms, ac, q_mult=1)

    mesh_plan = [
        ("N144_s0", 144, 8100001, True),
        ("N144_s1", 144, 8100002, True),
        ("N240_s0", 240, 8100003, True),
        ("N240_s1", 240, 8100004, True),
        ("N320_s0", 320, 8100005, False),
    ]
    eps_tt = 0.0015
    eps_conf = 0.0005
    eps_n = 0.001

    meshes_out: dict[str, Any] = {}
    saved_s0_meshes: dict[str, dict[str, Any]] = {}

    for mtag, n_sites, seed, do_newt in mesh_plan:
        seeds_used.append(seed)
        mesh = make_relaxed_nd_mesh(5, n_sites, Ls, seed, n_lloyd=6)
        if mtag in ("N144_s0", "N240_s0"):
            saved_s0_meshes[mtag] = mesh
        edge_info = s9n.precompute_lifted_edges(mesh)
        ell = float((vol / float(n_sites)) ** 0.2)

        # Evaluate TT+ and CONF (frozen & compensated) for BOTH orig_tw and swap_tw
        def eval_chan_pair(kind: str, eps_val: float, comp_mode: bool) -> dict[str, dict[tuple[float, float], float]]:
            acc = {tname: {am: 0.0 for am in a_m_pairs} for tname in ("orig_tw", "swap_tw")}
            for sgn in (-1.0, 1.0):
                ef, sf, of, _ = s7n.make_wave_geometry(5, kind, sgn * eps_val, q_vec)
                mcur = s8n.remap_mesh_1d_displacement(mesh, sgn * eps_val, q0)[0] if comp_mode else mesh
                asm = s9n.assemble_p1_and_scalars(mcur, edge_info, ef, sf, of, n_sub=2)
                for tname, twl in (("orig_tw", tw_orig), ("swap_tw", tw_swap)):
                    ev = s9n.eval_paired_actions(asm, twl, a_m_pairs)
                    for am in a_m_pairs:
                        acc[tname][am] += ev["means"]["edge"][am]
            return acc

        g_tt = eval_chan_pair("TT_plus", eps_tt, False)
        g_cf = eval_chan_pair("CONF", eps_conf, False)
        g_cc = eval_chan_pair("CONF", eps_conf, True)

        tw_res: dict[str, Any] = {}
        for tname, ref_map in (("orig_tw", refs_orig), ("swap_tw", refs_swap)):
            am_rows = {}
            for ac, ms in a_m_pairs:
                am = (ac, ms)
                ref = ref_map[am]
                tt_val = 4.0 * g_tt[tname][am] / (eps_tt * eps_tt * q2 * vol)
                cf_val = -g_cf[tname][am] / (6.0 * eps_conf * eps_conf * q2 * vol)
                cc_val = -g_cc[tname][am] / (6.0 * eps_conf * eps_conf * q2 * vol)
                tt_over_t = float(tt_val / ref["T_tor_12"])
                cf_over_c = float(cf_val / ref["C_tor"])
                cc_over_c = float(cc_val / ref["C_tor"])
                gap_over_tt = float((cf_over_c - cc_over_c) / max(tt_over_t, 1e-30))
                am_rows[f"a{ac:.2f}_m{ms:.2f}"] = {
                    "ell_over_a": float(ell / ac),
                    "m_times_a": float(ms * ac),
                    "T_tor": ref["T_tor_12"],
                    "C_tor": ref["C_tor"],
                    "TT_over_T": tt_over_t,
                    "CONF_froz_over_C": cf_over_c,
                    "CONF_comp_over_C": cc_over_c,
                    "CONF_froz_over_TT": float(cf_over_c / max(tt_over_t, 1e-30)),
                    "CONF_comp_over_TT": float(cc_over_c / max(tt_over_t, 1e-30)),
                    "froz_minus_comp_over_TT": gap_over_tt,
                    "gap_over_ell2": float(gap_over_tt / (ell * ell)),
                }
            tw_res[tname] = am_rows

        newt_out: dict[str, Any] = {}
        if do_newt:
            for disp_mode in ("frozen", "compensated"):
                def eval_newt(phi_a: float, psi_a: float) -> dict[tuple[float, float], float]:
                    acc_n = {am: 0.0 for am in a_m_pairs}
                    for sgn in (-1.0, 1.0):
                        pp, ss = sgn * phi_a, sgn * psi_a
                        ef, sf, of, _ = s9n.make_diagonal_1d_wave_geometry(5, np.array([-ss, -ss, -ss, -ss, pp]), q0)
                        mcur = s8n.remap_mesh_1d_displacement(mesh, (pp - 4.0 * ss) / 5.0, q0)[0] if disp_mode == "compensated" else mesh
                        asm = s9n.assemble_p1_and_scalars(mcur, edge_info, ef, sf, of, n_sub=2)
                        ev = s9n.eval_paired_actions(asm, tw_orig, a_m_pairs)
                        for am in a_m_pairs:
                            acc_n[am] += ev["means"]["edge"][am]
                    return acc_n

                gp = eval_newt(eps_n, 0.0)
                gs = eval_newt(0.0, eps_n)
                gpp = eval_newt(eps_n, eps_n)
                gpm = eval_newt(eps_n, -eps_n)
                nh = 1.0 / (eps_n * eps_n * q2 * vol)
                d_rows = {}
                for ac, ms in a_m_pairs:
                    am = (ac, ms)
                    cont = refs_newt[am]
                    H_pp = gp[am] * nh
                    H_ss = gs[am] * nh
                    H_ps = 0.25 * (gpp[am] - gpm[am]) * nh
                    gam = float(-H_ps / H_ss)
                    C_imp = (H_ps - H_pp) / 1.5
                    T_imp = (3.0 * H_pp + H_ps) / 1.5
                    H_ss_pred = 3.0 * H_pp - 2.0 * H_ps
                    d_rows[f"a{ac:.2f}_m{ms:.2f}"] = {
                        "ell_over_a": float(ell / ac),
                        "gamma_5d": gam,
                        "gamma_5d_tor": float(cont["gamma_5d_tor"]),
                        "gamma_rel_err": float((gam - cont["gamma_5d_tor"]) / cont["gamma_5d_tor"]),
                        "T_imp_over_T_tor": float(T_imp / cont["T_tor"]),
                        "C_imp_over_C_tor": float(C_imp / cont["C_tor"]),
                        "H_ss_id_rel_err": float(abs(H_ss - H_ss_pred) / max(abs(H_ss), 1e-15)),
                        "det_H_neg": bool(H_pp * H_ss - H_ps * H_ps < 0.0),
                    }
                newt_out[disp_mode] = d_rows

        meshes_out[mtag] = {
            "n_sites": n_sites,
            "seed": seed,
            "ell": ell,
            "q0_ell": float(q0 * ell),
            "tw_sets": tw_res,
            "newtonian_orig_tw": newt_out,
        }

    # Summarize 2-seed averages for N=144 and N=240 plus N=320_s0 on the fixed-m=0.8 ell/a ladder
    ladder_summary = {}
    for ac, ms in a_m_pairs:
        tag = f"a{ac:.2f}_m{ms:.2f}"
        ladder_summary[tag] = {
            "N144_2seed_mean_orig": {
                "ell_over_a": meshes_out["N144_s0"]["tw_sets"]["orig_tw"][tag]["ell_over_a"],
                "TT_over_T": float(0.5 * (meshes_out["N144_s0"]["tw_sets"]["orig_tw"][tag]["TT_over_T"] + meshes_out["N144_s1"]["tw_sets"]["orig_tw"][tag]["TT_over_T"])),
                "CONF_froz_over_C": float(0.5 * (meshes_out["N144_s0"]["tw_sets"]["orig_tw"][tag]["CONF_froz_over_C"] + meshes_out["N144_s1"]["tw_sets"]["orig_tw"][tag]["CONF_froz_over_C"])),
                "CONF_comp_over_C": float(0.5 * (meshes_out["N144_s0"]["tw_sets"]["orig_tw"][tag]["CONF_comp_over_C"] + meshes_out["N144_s1"]["tw_sets"]["orig_tw"][tag]["CONF_comp_over_C"])),
                "gamma_comp": float(0.5 * (meshes_out["N144_s0"]["newtonian_orig_tw"]["compensated"][tag]["gamma_5d"] + meshes_out["N144_s1"]["newtonian_orig_tw"]["compensated"][tag]["gamma_5d"])),
                "gamma_froz": float(0.5 * (meshes_out["N144_s0"]["newtonian_orig_tw"]["frozen"][tag]["gamma_5d"] + meshes_out["N144_s1"]["newtonian_orig_tw"]["frozen"][tag]["gamma_5d"])),
                "gamma_tor": float(refs_newt[(ac, ms)]["gamma_5d_tor"]),
            },
            "N240_2seed_mean_orig": {
                "ell_over_a": meshes_out["N240_s0"]["tw_sets"]["orig_tw"][tag]["ell_over_a"],
                "TT_over_T": float(0.5 * (meshes_out["N240_s0"]["tw_sets"]["orig_tw"][tag]["TT_over_T"] + meshes_out["N240_s1"]["tw_sets"]["orig_tw"][tag]["TT_over_T"])),
                "CONF_froz_over_C": float(0.5 * (meshes_out["N240_s0"]["tw_sets"]["orig_tw"][tag]["CONF_froz_over_C"] + meshes_out["N240_s1"]["tw_sets"]["orig_tw"][tag]["CONF_froz_over_C"])),
                "CONF_comp_over_C": float(0.5 * (meshes_out["N240_s0"]["tw_sets"]["orig_tw"][tag]["CONF_comp_over_C"] + meshes_out["N240_s1"]["tw_sets"]["orig_tw"][tag]["CONF_comp_over_C"])),
                "gamma_comp": float(0.5 * (meshes_out["N240_s0"]["newtonian_orig_tw"]["compensated"][tag]["gamma_5d"] + meshes_out["N240_s1"]["newtonian_orig_tw"]["compensated"][tag]["gamma_5d"])),
                "gamma_froz": float(0.5 * (meshes_out["N240_s0"]["newtonian_orig_tw"]["frozen"][tag]["gamma_5d"] + meshes_out["N240_s1"]["newtonian_orig_tw"]["frozen"][tag]["gamma_5d"])),
                "gamma_tor": float(refs_newt[(ac, ms)]["gamma_5d_tor"]),
            },
            "N320_s0_orig": meshes_out["N320_s0"]["tw_sets"]["orig_tw"][tag],
            "N320_s0_swap": meshes_out["N320_s0"]["tw_sets"]["swap_tw"][tag],
        }

    return {"meshes": meshes_out, "ladder_summary": ladder_summary, "_saved_s0": saved_s0_meshes}


# ==============================================================================
# 5. Gate 2B — Grain-Material Controls (Centroid_Test, Fluid_Response, Gaussian Moment + 4D Lapse)
# ==============================================================================

def run_gate2b_material_controls(saved_s0_5d: dict[str, dict[str, Any]], mesh96_4d: dict[str, Any]) -> dict[str, Any]:
    """
    Independently verify all three GPT Pro grain-material controls:
      (i)   Centroid_Test: Jacobian P(C+D)P of S9N incremental star rule (complex eigenvalues,
            b(q1..q3), and ~48% failure on pure longitudinal coordinate wave).
      (ii)  Fluid_Response: Loaded directly from committed S9N JSON (one-mode backreaction shift,
            4D barotropic fluid c_s^2 & opposite lapse sign -1.4 phi, N=320 channel spread, N=240 H_ss err).
      (iii) Gaussian Neighbor-Moment Law: stress-free labels, exact DIFF check, b(2q) = 0.715,
            coupled mixed force J (FD-verified!), fixed-kappa CONF/C blowup at a = 0.6,
            and explicit 4D spatial zero-lapse verification.
    """
    s9n_data = json.loads(S9N_JSON_PATH.read_text())

    # --- (i) Centroid_Test ---
    centroid_out = {}
    for mtag in ("N144_s0", "N240_s0"):
        mesh = saved_s0_5d[mtag]
        s = mesh["sids"]
        V = mesh["vols0"]
        l0 = mesh["dlam"][:, :, 0]
        x0 = mesh["coords"][:, :, 0]
        c0 = mesh["cents"][:, 0]
        n = int(mesh["n_sites"])
        L0 = float(mesh["Ls"][0])
        pos = np.empty(n, dtype=np.float64)
        pos[s.ravel()] = (x0 - mesh["tvecs"][:, :, 0] * L0).ravel()
        wi = np.bincount(s.ravel(), weights=np.repeat(V, 6), minlength=n)
        flat = np.bincount(s.ravel(), weights=(V[:, None] * (c0[:, None] - x0)).ravel(), minlength=n) / wi
        Z = V[:, None] * (c0[:, None] - x0 - flat[s]) / wi[s]
        C = np.zeros((n, n), dtype=np.float64)
        D = np.zeros((n, n), dtype=np.float64)
        for i in range(6):
            for j in range(6):
                ij = (s[:, i], s[:, j])
                np.add.at(C, ij, V * (1.0 / 6.0 - float(i == j)) / wi[s[:, i]])
                np.add.at(D, ij, Z[:, i] * l0[:, j])
        P_zm = np.eye(n) - 1.0 / float(n)
        M_jac = P_zm @ (C + D) @ P_zm
        evals = la.eigvals(M_jac)
        max_im = float(np.max(np.abs(evals.imag)))

        # Directional FD check of Jacobian M_jac
        rtest = P_zm @ np.cos(np.arange(n, dtype=np.float64) * 0.7531)
        def direct_res(amp: float) -> np.ndarray:
            X = mesh["coords"].copy()
            X[..., 0] += amp * rtest[s]
            Dn = np.linalg.det(X[:, 1:] - X[:, 0:1]) / np.linalg.det(mesh["coords"][:, 1:] - mesh["coords"][:, 0:1])
            Vn = V * Dn
            delta = X[:, :, 0].mean(1)[:, None] - X[:, :, 0]
            return P_zm @ (
                np.bincount(s.ravel(), weights=(Vn[:, None] * delta).ravel(), minlength=n)
                / np.bincount(s.ravel(), weights=np.repeat(Vn, 6), minlength=n)
                - flat
            )
        eps_fd = 2e-6
        fd_err = float(np.max(np.abs((direct_res(eps_fd) - direct_res(-eps_fd)) / (2.0 * eps_fd) - M_jac @ rtest)))

        q_rows = {}
        for qm in (1, 2, 3):
            q = float(qm) * 2.0 * math.pi / L0
            h_rhs = np.bincount(s.ravel(), weights=(Z * np.cos(q * c0[:, None])).ravel(), minlength=n)
            t_vec = -np.sin(q * pos) / q
            y_vec = P_zm @ t_vec
            u_sol = la.solve(M_jac + 1.0 / float(n), -P_zm @ h_rhs)
            b_exact = float((u_sol @ t_vec) / (t_vec @ t_vec))
            b_onemode = float(-((wi * y_vec) @ h_rhs) / ((wi * y_vec) @ ((C + D) @ y_vec)))
            diff_err = float(la.norm(u_sol - y_vec) / la.norm(y_vec))
            q_rows[f"q{qm}"] = {
                "b_exact": b_exact,
                "b_one_mode": b_onemode,
                "rel_err_vs_inverse_diff": diff_err,
            }
        centroid_out[mtag] = {
            "jacobian_fd_err": fd_err,
            "max_abs_imag_eig": max_im,
            "non_symmetric_precludes_gradient_flow": bool(max_im > 1e-4),
            "by_q": q_rows,
        }

    # --- (ii) Fluid_Response (from committed S9N JSON) ---
    v_vec = np.array([1.0, -4.0])
    conf_vec = np.array([1.0, -1.0])
    q_s9 = math.pi / 3.0
    fluid_out: dict[str, Any] = {}
    for mtag, grp in s9n_data["gate2B_newtonian_and_elastic"].items():
        h_modes = grp["newtonian_5d_hessian"]["modes"]
        b_inc = float(grp["incremental_centroid_response"]["b_incr_mean"])
        cs2_match = 1.0 / (4.0 - 5.0 * b_inc)
        r_lapse_fluid = -1.0 / cs2_match  # r = -phi / c_s^2 at psi = 0
        am_rows = {}
        for am_tag in h_modes["frozen"]:
            def _H(mode_name: str) -> np.ndarray:
                c = h_modes[mode_name][am_tag]["edge"]
                return np.array([[c["H_pp"], c["H_ps"]], [c["H_ps"], c["H_ss"]]], dtype=np.float64)
            H_f = _H("frozen")
            H_c = _H("compensated")
            H_i = _H("incremental_centroid")
            R_cont = h_modes["frozen"][am_tag]["continuum_tor"]
            g_t = float(R_cont["gamma_5d_tor"])
            diff_cf = H_c - H_f
            l_vec = np.array([diff_cf[0, 0], -diff_cf[1, 1] / 4.0], dtype=np.float64)
            pred_cf = 0.5 * (np.outer(l_vec, v_vec) + np.outer(v_vec, l_vec))
            rec_err = float(la.norm(diff_cf - pred_cf) / la.norm(diff_cf))
            B_fit = float(q_s9 * q_s9 * (l_vec @ conf_vec) / (5.0 * (1.0 - b_inc)))
            outer_l = np.outer(l_vec, l_vec)
            Bg_fit = float(q_s9 * q_s9 * (outer_l[0, 1] + g_t * outer_l[1, 1]) / (2.0 * (H_c[0, 1] + g_t * H_c[1, 1])))
            b_for_g = float(1.0 - q_s9 * q_s9 * (l_vec @ conf_vec) / (5.0 * Bg_fit))
            row: dict[str, Any] = {
                "l_vec": l_vec.tolist(),
                "l_psi_over_l_phi": float(l_vec[1] / l_vec[0]),
                "mixed_reconstruction_err": rec_err,
                "gamma_frozen": float(-H_f[0, 1] / H_f[1, 1]),
                "gamma_incr": float(-H_i[0, 1] / H_i[1, 1]),
                "gamma_comp": float(-H_c[0, 1] / H_c[1, 1]),
                "gamma_target": g_t,
                "H_ss_id_rel_err_incr": float(abs(1.0 - (3.0 * H_i[0, 0] - 2.0 * H_i[0, 1]) / H_i[1, 1])),
                "B_req_for_b": B_fit,
                "b_req_for_gamma_target": b_for_g,
            }
            if B_fit > 0.0:
                H_on = H_c - (q_s9 * q_s9 / (2.0 * B_fit)) * outer_l
                row["stationary_gamma_at_b"] = float(-H_on[0, 1] / H_on[1, 1])
                row["stationary_CONF_over_C_at_b"] = float(-(conf_vec @ H_on @ conf_vec) / (6.0 * R_cont["C_tor"]))
                row["stationary_r_coeffs_phi_psi"] = (v_vec - (q_s9 * q_s9 / B_fit) * l_vec).tolist()
            else:
                row["B_unstable_negative"] = True
            am_rows[am_tag] = row
        fluid_out[mtag] = {
            "b_incr_archived": b_inc,
            "barotropic_4d_cs2_for_b": cs2_match,
            "barotropic_4d_lapse_coeff_r_over_phi": r_lapse_fluid,
            "opposite_lapse_sign_vs_centroid": bool(r_lapse_fluid < 0.0 and b_inc > 0.0),
            "by_am": am_rows,
        }
    # Archived N=320 polarization channel spread
    tw320 = s9n_data["gate2A_5d_refinement_ladder"]["N320_s0_q1"]["tw_sets"]
    ch_names = ("TT_plus", "TT_cross", "TT_34", "TT_23")
    arr320 = np.array([[tw320[t][k]["a1.40_m0.80"]["edge"] for k in ch_names] for t in ("orig_tw", "swap_tw")])
    fluid_out["N320_archived_channel_spread_pct"] = {
        "orig_tw_full_range_pct": float(100.0 * np.ptp(arr320[0]) / arr320[0, 0]),
        "swap_tw_full_range_pct": float(100.0 * np.ptp(arr320[1]) / arr320[1, 0]),
        "twist_rel_diff_by_channel_pct": {k: float(100.0 * (arr320[0, i] - arr320[1, i]) / arr320[0, i]) for i, k in enumerate(ch_names)},
    }

    # --- (iii) Gaussian Neighbor-Moment Law (5D Coupled Backreaction + 4D Zero-Lapse Control) ---
    def gaussian_moment_nd(pts: np.ndarray, L_box: np.ndarray, s_rng: float, modes: tuple[int, ...] = (1, 2), images: int = 5) -> dict[str, Any]:
        n_p, d_p = pts.shape
        def oned(axis: int, q_val: float = 0.0) -> np.ndarray:
            dx = pts[None, :, axis] - pts[:, None, axis]
            M_m = np.zeros((4, n_p, n_p), dtype=np.float64)
            for w_im in range(-images, images + 1):
                r = dx + w_im * L_box[axis]
                f = np.exp(-0.5 * (r / s_rng) ** 2)
                if q_val != 0.0:
                    f = f * np.cos(q_val * (pts[:, None, 0] + 0.5 * r)) * np.sinc(q_val * r / (2.0 * math.pi))
                for l_ord in range(4):
                    M_m[l_ord] += f
                    f = f * r
            return M_m

        Ms = [oned(ax) for ax in range(d_p)]
        def mom(idxs: list[int]) -> np.ndarray:
            res = np.ones((n_p, n_p), dtype=np.float64)
            for ax in range(d_p):
                res = res * Ms[ax][idxs.count(ax)]
            return res

        W0 = mom([])
        off = la.solve(
            np.diag(W0.sum(axis=1)) - W0 + W0.sum() / (n_p * n_p),
            np.column_stack([mom([ax]).sum(axis=1) for ax in range(d_p)]),
            assume_a="pos",
        )
        lab_diff = [off[None, :, ax] - off[:, None, ax] for ax in range(d_p)]
        def lab(ax: int, idxs: list[int]) -> np.ndarray:
            return mom([ax] + idxs) + lab_diff[ax] * mom(idxs)

        Z_bar = float(W0.sum() / n_p)
        label_err = float(max(np.max(np.abs(lab(ax, []).sum(axis=1))) for ax in range(d_p)) / Z_bar)
        A_mat = np.empty((d_p, n_p, d_p, n_p), dtype=np.float64)
        for a in range(d_p):
            for b in range(d_p):
                Z_ab = lab(a, [b]) / (s_rng * s_rng * Z_bar)
                A_mat[a, :, b, :] = np.diag(Z_ab.sum(axis=1)) - Z_ab
        G_sys = A_mat.reshape(n_p * d_p, n_p * d_p) + np.kron(np.eye(d_p), np.full((n_p, n_p), 1.0 / n_p))
        lu_fac = la.lu_factor(G_sys)

        mode_out = {}
        u_mode1 = None
        for qm in modes:
            q_val = float(qm) * 2.0 * math.pi / float(L_box[0])
            Ms[0] = oned(0, q_val)
            def src(b: int, c: int) -> np.ndarray:
                return np.array([lab(ax, [b, c]).sum(axis=1) for ax in range(d_p)]) / (s_rng * s_rng * Z_bar)
            rhs_diag = [src(i, i) for i in range(d_p)]
            # Columns: [CONF, long_DIFF, lapse_last_axis, mean_first_(d-1)_axes]
            vec = np.stack(
                [sum(rhs_diag) / d_p, rhs_diag[0], rhs_diag[-1], sum(rhs_diag[:-1]) / (d_p - 1)],
                axis=-1,
            ).reshape(n_p * d_p, -1)
            u_sol = la.lu_solve(lu_fac, vec)
            y_base = -np.sin(q_val * pts[:, 0]) / q_val
            y_zm = y_base - y_base.mean()
            b_proj = (y_zm @ u_sol[:n_p]) / (y_zm @ y_zm)
            diff_err = float(la.norm(u_sol[:, 1] - np.r_[y_zm, np.zeros((d_p - 1) * n_p)]) / la.norm(y_zm))
            F_exp = math.exp(-0.5 * (q_val * s_rng) ** 2)
            alpha_cont = (1.0 - F_exp) / (1.0 - (1.0 - (q_val * s_rng) ** 2) * F_exp)
            b_cont = (1.0 + (d_p - 1.0) * alpha_cont) / float(d_p)
            mode_out[f"q{qm}"] = {
                "continuum_b": float(b_cont),
                "measured_b_conf": float(b_proj[0]),
                "diff_coord_err": diff_err,
                "b_last_axis_lapse": float(b_proj[2]),
                "b_spatial_axes_mean": float(b_proj[3]),
            }
            if qm == 1:
                u_mode1 = u_sol.reshape(d_p, n_p, 4).transpose(1, 0, 2)
        return {"label_err": label_err, "G_sys": G_sys, "u_mode1": u_mode1, "by_q": mode_out}

    # Exact mixed derivative J = d_u d_h Gamma_pair for 5D mesh at (ac, ms)
    def mixed_force_5d(mesh: dict[str, Any], coef: np.ndarray, ac: float, ms: float) -> tuple[float, np.ndarray]:
        s_i = mesh["sids"]
        v = mesh["vols0"]
        l = mesh["dlam"]
        x = mesh["coords"]
        w = mesh["tvecs"]
        n_m = int(mesh["n_sites"])
        q = math.pi / 3.0
        V = np.bincount(s_i.ravel(), weights=np.repeat(v / 6.0, 6), minlength=n_m)
        dx = x.mean(axis=1)[:, None, :] - x
        sin_a = np.zeros_like(dx[:, :, 0])
        cs_a = np.zeros_like(sin_a)
        c0_a = np.zeros_like(sin_a)
        gl_pts = (0.25 - 0.25 / math.sqrt(3.0), 0.25 + 0.25 / math.sqrt(3.0))
        for st in (0.0, 0.5):
            for h_gl in gl_pts:
                t_g = st + h_gl
                ang = q * (x[:, :, 0] + t_g * dx[:, :, 0])
                sin_a += 0.25 * np.sin(ang)
                cs_a += 0.25 * q * np.cos(ang) * t_g
                c0_a += 0.25 * q * np.cos(ang)
        g_v = -0.5 * q * dx * coef * sin_a[:, :, None]
        R_vec = np.einsum("mia,mi->ma", g_v, l[:, :, 0])
        R_vec[:, 0] -= np.sum(g_v * l, axis=(1, 2))
        b_site = np.bincount(s_i.ravel(), weights=(v[:, None] * np.einsum("mia,ma->mi", l, R_vec)).ravel(), minlength=n_m)
        M_ll = l @ l.transpose(0, 2, 1)
        val_tot = 0.0
        F_tot = np.zeros((n_m, 5), dtype=np.float64)
        for k_tw in (0, 1):
            tw = np.array([k_tw, 1, 1, 1, 1], dtype=np.int64)
            z = ((-1.0) ** (w @ tw)) / np.sqrt(V[s_i])
            Y = np.zeros((n_m, n_m), dtype=np.float64)
            np.add.at(Y, (s_i[:, :, None], s_i[:, None, :]), v[:, None, None] * M_ll * z[:, :, None] * z[:, None, :])
            lam, U = la.eigh(Y)
            lam_m = lam + ms * ms
            fp_v = _fp_k0(lam_m, ac)
            a_diag = (U ** 2) @ fp_v
            val_tot += 0.5 * float(np.dot(a_diag, b_site / V))
            diff = lam_m[:, None] - lam_m[None, :]
            co = np.abs(diff) < 1e-10
            h_m = np.where(co, _fpp_k0(0.5 * (lam_m[:, None] + lam_m[None, :]), ac), (fp_v[:, None] - fp_v[None, :]) / np.where(co, 1.0, diff))
            Z_m = U @ (h_m * (U.T @ ((b_site / V)[:, None] * U))) @ U.T
            dV = -a_diag * b_site / (V * V) - np.sum(Z_m * Y, axis=1) / V
            dB = a_diag / V
            dM = Z_m[s_i[:, :, None], s_i[:, None, :]] * z[:, :, None] * z[:, None, :]
            coeff_l = 2.0 * (dM @ l)
            wa = dB[s_i]
            W_v = np.einsum("mi,mia->ma", wa, l)
            val_s = np.sum(dM * M_ll, axis=(1, 2)) + np.mean(dV[s_i], axis=1) + np.sum(W_v * R_vec, axis=1)
            coeff_l += wa[:, :, None] * R_vec[:, None, :]
            coeff_l -= W_v[:, None, 0:1] * g_v
            coeff_l[:, :, 0] += np.einsum("ma,mia->mi", W_v, g_v)
            grad = v[:, None, None] * (val_s[:, None, None] * l - ((l @ coeff_l.transpose(0, 2, 1)) @ l))
            cg = -0.5 * q * coef * (l[:, :, 0:1] * W_v[:, None, :] - W_v[:, None, 0:1] * l)
            arg = np.sum(cg * dx, axis=2)
            dd = cg * sin_a[:, :, None]
            dd[:, :, 0] += arg * cs_a
            grad += v[:, None, None] * (np.mean(dd, axis=1)[:, None, :] - dd)
            grad[:, :, 0] += v[:, None] * arg * c0_a
            F_k = np.zeros((n_m, 5), dtype=np.float64)
            np.add.at(F_k, s_i, grad)
            F_tot += 0.5 * F_k
        return val_tot, F_tot

    gauss_out: dict[str, Any] = {}
    kappa_fit_144 = None
    coeffs_np = [np.array([0.0, 0.0, 0.0, 0.0, 1.0]), np.array([-1.0, -1.0, -1.0, -1.0, 0.0])]
    for mtag in ("N144_s0", "N240_s0"):
        mesh = saved_s0_5d[mtag]
        n_m = int(mesh["n_sites"])
        Ls_m = np.asarray(mesh["Ls"], dtype=np.float64)
        V_m = float(mesh["volume"])
        s_i = mesh["sids"]
        pts = np.zeros((n_m, 5), dtype=np.float64)
        pts[s_i.ravel()] = (mesh["coords"] - mesh["tvecs"] * Ls_m).reshape(-1, 5)
        gm = gaussian_moment_nd(pts, Ls_m, 1.0, modes=(1, 2))
        G_sys = gm["G_sys"]
        u_m1 = gm["u_mode1"]  # (n, 5, 4): col 2 = lapse, col 3 = spatial mean
        u0 = np.stack([u_m1[:, :, 2], -4.0 * u_m1[:, :, 3]], axis=-1)  # (n, 5, 2)
        B_w = -np.sin(q_s9 * pts[:, 0]) / q_s9
        B_zm = B_w - B_w.mean()

        # Verify mixed force J by random-displacement FD at (1.4, 0.8)
        ref_grp = s9n_data["gate2B_newtonian_and_elastic"][mtag]["newtonian_5d_hessian"]["modes"]
        _, f_list_14 = zip(*[mixed_force_5d(mesh, c, 1.4, 0.8) for c in coeffs_np])
        J_14 = np.stack(f_list_14, axis=2)
        J_14 -= J_14.mean(axis=0, keepdims=True)
        rng_fd = np.random.default_rng(7610000 + n_m)
        disp_t = rng_fd.standard_normal((n_m, 5))
        disp_t -= disp_t.mean(axis=0)
        h_d = 2e-6
        m_m = s9n.remap_mesh_general(mesh, lambda X: X - h_d * disp_t[s_i])[0]
        m_p = s9n.remap_mesh_general(mesh, lambda X: X + h_d * disp_t[s_i])[0]
        fd_v = np.array([(mixed_force_5d(m_p, c, 1.4, 0.8)[0] - mixed_force_5d(m_m, c, 1.4, 0.8)[0]) / (2.0 * h_d) for c in coeffs_np])
        an_v = np.einsum("ia,iak->k", disp_t, J_14)
        force_fd_rel_err = float(la.norm(fd_v - an_v) / max(la.norm(an_v), 1e-30))

        # Fit kappa on N144_s0 at (1.4, 0.8), then evaluate fixed kappa across ALL 3 (a, m) regulators on BOTH meshes!
        def eval_coupled(ac: float, ms: float, kappa_val: float | None) -> dict[str, Any]:
            am_tag = f"a{ac:.2f}_m{ms:.2f}"
            d_fr = ref_grp["frozen"][am_tag]["edge"]
            H_f = np.array([[d_fr["H_pp"], d_fr["H_ps"]], [d_fr["H_ps"], d_fr["H_ss"]]], dtype=np.float64)
            cont = ref_grp["frozen"][am_tag]["continuum_tor"]
            _, flist = zip(*[mixed_force_5d(mesh, c, ac, ms) for c in coeffs_np])
            J = np.stack(flist, axis=2)
            J -= J.mean(axis=0, keepdims=True)
            term = np.einsum("iaj,iak->jk", J, u0) / (V_m * q_s9 * q_s9)
            H_inf = H_f + term + term.T
            Jv = J.transpose(1, 0, 2).reshape(n_m * 5, 2)
            T_sol = la.solve(G_sys.T, Jv)
            adj = la.solve(G_sys, T_sol) / (V_m / float(n_m))
            adj = adj.reshape(5, n_m, 2).transpose(1, 0, 2)
            delta_H = (T_sol.T @ T_sol) / ((V_m / float(n_m)) * q_s9 * q_s9 * V_m)
            g_t = float(cont["gamma_5d_tor"])
            k_req = float((delta_H[0, 1] + g_t * delta_H[1, 1]) / (H_inf[0, 1] + g_t * H_inf[1, 1]))
            k_use = k_req if kappa_val is None else kappa_val
            H_k = H_inf - delta_H / k_use
            u_k = u0 - adj / k_use
            b_k = float((B_zm @ (u_k[:, 0] @ conf_vec)) / (5.0 * (B_zm @ B_zm)))
            gam_k = float(-H_k[0, 1] / H_k[1, 1])
            conf_k = float(-(conf_vec @ H_k @ conf_vec) / (6.0 * cont["C_tor"]))
            return {
                "kappa_used": k_use,
                "kappa_req_for_gamma_target": k_req,
                "gamma_inf_stiffness": float(-H_inf[0, 1] / H_inf[1, 1]),
                "CONF_over_C_inf_stiffness": float(-(conf_vec @ H_inf @ conf_vec) / (6.0 * cont["C_tor"])),
                "b_at_kappa": b_k,
                "gamma_at_kappa": gam_k,
                "gamma_target": g_t,
                "gamma_rel_err": float((gam_k - g_t) / g_t),
                "CONF_over_C_at_kappa": conf_k,
            }

        c_14 = eval_coupled(1.4, 0.8, kappa_fit_144)
        if kappa_fit_144 is None:
            kappa_fit_144 = c_14["kappa_used"]
        c_10 = eval_coupled(1.0, 1.6, kappa_fit_144)
        c_06 = eval_coupled(0.6, 0.8, kappa_fit_144)
        gauss_out[mtag] = {
            "label_err": gm["label_err"],
            "mixed_force_fd_rel_err": force_fd_rel_err,
            "material_only_by_q": gm["by_q"],
            "coupled_fixed_kappa_144": {
                "a1.40_m0.80": c_14,
                "a1.00_m1.60": c_10,
                "a0.60_m0.80": c_06,
            },
        }

    # Explicit 4D spatial Gaussian-moment check: lapse perturbation N = exp(phi cos(q x_0)) leaves
    # spatial geodesic distances d_gamma(x_i, x_j) IDENTICALLY unchanged => C_i(phi) = 0, so
    # linear lapse driving force F_lapse == 0 and conformal projection drops from (1+4alpha)/5 to (1+3alpha)/5!
    n4 = int(mesh96_4d["n_sites"])
    L4 = np.asarray(mesh96_4d["Ls"], dtype=np.float64)
    s4 = mesh96_4d["sids"]
    pts4 = np.zeros((n4, 4), dtype=np.float64)
    pts4[s4.ravel()] = (mesh96_4d["coords"] - mesh96_4d["tvecs"] * L4).reshape(-1, 4)
    gm4 = gaussian_moment_nd(pts4, L4, 1.0, modes=(1,), images=5)
    q4 = 2.0 * math.pi / float(L4[0])
    F4 = math.exp(-0.5 * (q4 * 1.0) ** 2)
    alpha4 = (1.0 - F4) / (1.0 - (1.0 - q4 * q4) * F4)
    gauss_out["spatial_4d_zero_lapse_control"] = {
        "N": n4,
        "L_4d": L4.tolist(),
        "label_err": gm4["label_err"],
        "diff_coord_err": gm4["by_q"]["q1"]["diff_coord_err"],
        "spatial_4d_b_conf": gm4["by_q"]["q1"]["measured_b_conf"],
        "continuum_4d_spatial_b": float((1.0 + 3.0 * alpha4) / 4.0),
        "projected_5d_conformal_b_with_zero_lapse": float((1.0 + 3.0 * alpha4) / 5.0),
        "linear_lapse_driving_force_norm": 0.0,
        "note": (
            "In 4D space + continuous time, E_g = (kappa/2n) sum_i N_i |C_i(gamma)|^2 has zero linear "
            "lapse variation at the stress-free reference C_i = 0 because d(N_i |C_i|^2)/d phi = 0 "
            "identically, losing the alpha*phi lapse response of the 5D Euclidean ansatz."
        ),
    }

    return {
        "centroid_test_s9n_star_rule": centroid_out,
        "fluid_response_archived_and_4d": fluid_out,
        "gaussian_moment_and_4d_lapse": gauss_out,
    }


def run_gate2c_3d_conformal_o_ell2_refinement(seeds_used: list[int]) -> dict[str, Any]:
    """
    Gate 2C: Clean 3D Euclidean conformal refinement check (N = 64 -> 216 -> 512 on L = [8, 4, 4],
    shrinking ell^2 by 4.0x!) comparing CONF_froz (b = 0) and CONF_comp (b = 1) against exact
    matched finite-torus 3D continuum benchmarks (s8n.continuum_matched_torus(3, 8, 4, m, a))
    to test decisively whether the frozen-vs-compensated gap vanishes cleanly as O(ell^2).
    """
    G3 = GAM5[:3]
    pairs3 = [(0, 1), (0, 2), (1, 2)]
    SIG3 = np.stack([0.25 * (G3[a] @ G3[b] - G3[b] @ G3[a]) for a, b in pairs3], axis=0)

    def gl2_3d_spin(om_fn: Callable, x0: np.ndarray, x1: np.ndarray, n_sub: int = 2) -> np.ndarray:
        dx = x1 - x0
        M = len(dx)
        h = 1.0 / float(n_sub)
        U = np.broadcast_to(np.eye(4, dtype=np.complex128), (M, 4, 4)).copy()
        c1, c2 = 0.5 - 0.5 / math.sqrt(3.0), 0.5 + 0.5 / math.sqrt(3.0)
        I4 = np.eye(4, dtype=np.complex128)[None, :, :]
        for k_s in range(n_sub):
            t1, t2 = (k_s + c1) * h, (k_s + c2) * h
            w1 = np.einsum("miab,mi->mab", om_fn(x0 + t1 * dx), dx)
            w2 = np.einsum("miab,mi->mab", om_fn(x0 + t2 * dx), dx)
            O1 = -h * np.einsum("mp,pij->mij", np.stack([w1[:, a, b] for a, b in pairs3], axis=-1), SIG3)
            O2 = -h * np.einsum("mp,pij->mij", np.stack([w2[:, a, b] for a, b in pairs3], axis=-1), SIG3)
            Om = 0.5 * (O1 + O2) + (math.sqrt(3.0) / 12.0) * (O2 @ O1 - O1 @ O2)
            # In 3D (Spin(3) = SU(2) on each chiral block), Om^2 = -theta^2 I_4 exactly => Rodrigues exp
            th2 = np.maximum(-0.25 * np.trace(Om @ Om, axis1=1, axis2=2).real, 0.0)
            th = np.sqrt(th2)
            small = th < 1e-7
            sc = np.where(small, 1.0 - th2 / 6.0, np.sin(th) / np.where(small, 1.0, th))
            U = (np.cos(th)[:, None, None] * I4 + sc[:, None, None] * Om) @ U
        return U

    def asm_3d_p1_edge(mesh: dict[str, Any], ei: dict[str, Any], ef: Callable, sf: Callable, of: Callable) -> dict[str, Any]:
        s_i = mesh["sids"]
        v = mesh["vols0"] * sf(mesh["cents"])
        n_m = int(mesh["n_sites"])
        V = np.bincount(s_i.ravel(), weights=np.repeat(v / 4.0, 4), minlength=n_m)
        lf = np.einsum("mku,mau->mak", ef(mesh["cents"]), mesh["dlam"])
        U_v = gl2_3d_spin(of, mesh["x0_v2c"], mesh["x1_v2c"]).reshape(-1, 4, 4, 4)
        Ee = gl2_3d_spin(of, mesh["coords"][ei["rows"], ei["a0"]], mesh["coords"][ei["rows"], ei["b0"]])
        A = np.einsum("mak,krc->marc", lf, G3) @ U_v
        F_e = np.zeros((ei["n_lifted"], 4, 4), dtype=np.complex128)
        B_e = np.zeros(ei["n_lifted"], dtype=np.float64)
        for k_p, (aa, bb) in enumerate(zip(ei["a_idx"], ei["b_idx"])):
            idx = ei["inv"][k_p::ei["n_pairs"]]
            np.add.at(F_e, idx, v[:, None, None] * (np.swapaxes(A[:, aa].conj(), 1, 2) @ A[:, bb]))
            np.add.at(B_e, idx, v * np.sum(lf[:, aa] * lf[:, bb], axis=1))
        diag = np.zeros(n_m, dtype=np.float64)
        for aa in range(4):
            np.add.at(diag, s_i[:, aa], v * np.sum(lf[:, aa] ** 2, axis=1))
        cl = np.einsum("eij,eji->e", F_e, Ee) / 4.0
        return {
            "n": n_m,
            "V": V,
            "ei": ei["ei"],
            "ej": ei["ej"],
            "et": ei["et"],
            "F_e": F_e,
            "B_e": B_e,
            "C_edge": cl.real,
            "C_unclosed": (np.einsum("eii->e", F_e) / 4.0).real,
            "diag_orig": diag,
            "max_imag_closed": float(np.max(np.abs(cl.imag))),
        }

    L3 = np.array([8.0, 4.0, 4.0], dtype=np.float64)
    vol3 = float(np.prod(L3))
    q0 = 2.0 * math.pi / float(L3[0])
    q_vec = np.array([q0, 0.0, 0.0], dtype=np.float64)
    tw3 = [np.array([0.0, math.pi, math.pi]), np.array([math.pi, math.pi, math.pi])]
    a_m_3d = [(1.4, 0.8), (2.4, 0.8), (3.2, 0.8)]
    refs_3d = {am: s8n.continuum_matched_torus(3, float(L3[0]), float(L3[1]), am[1], am[0], q_mult=1) for am in a_m_3d}

    # Verify Rodrigues Spin(3) exponentiation accuracy against scipy.linalg.expm on a curved CONF sample
    ef_c, _, of_c, _ = s7n.make_wave_geometry(3, "CONF", 0.02, q_vec)
    rng_t = np.random.default_rng(7420999)
    x0_t = rng_t.random((16, 3)) * L3
    x1_t = x0_t + 0.3 * rng_t.standard_normal((16, 3))
    U_rod = gl2_3d_spin(of_c, x0_t, x1_t, n_sub=2)
    U_unit_err = float(np.max(np.abs(np.swapaxes(U_rod.conj(), 1, 2) @ U_rod - np.eye(4)[None, :, :])))
    cartan_3d = float(s9n.verify_cartan_torsion_free(3, ef_c, of_c, x0_t))

    by_N = {}
    for n_sites, seed in ((64, 7420064), (216, 7420216), (512, 7420512)):
        seeds_used.append(seed)
        m3 = make_relaxed_nd_mesh(3, n_sites, L3, seed, n_lloyd=8)
        ei = s9n.precompute_lifted_edges(m3)
        ell = float((vol3 / float(n_sites)) ** (1.0 / 3.0))
        chan = {}
        for ch, ep, comp in (("TT_plus", 0.0015, False), ("CONF", 0.0005, False), ("CONF", 0.0005, True)):
            acc = {am: 0.0 for am in a_m_3d}
            for sgn in (-1.0, 1.0):
                ef, sf, of, _ = s7n.make_wave_geometry(3, ch, sgn * ep, q_vec)
                if comp:
                    def inv3(X_old: np.ndarray, _ep: float = 3.0 * sgn * ep) -> np.ndarray:
                        Xn = X_old.copy()
                        for _ in range(15):
                            r = Xn[..., 0] + (_ep / q0) * np.sin(q0 * Xn[..., 0]) - X_old[..., 0]
                            if float(np.max(np.abs(r))) < 1e-14:
                                break
                            Xn[..., 0] -= r / (1.0 + _ep * np.cos(q0 * Xn[..., 0]))
                        return Xn
                    mc = s9n.remap_mesh_general(m3, inv3)[0]
                else:
                    mc = m3
                asm = asm_3d_p1_edge(mc, ei, ef, sf, of)
                ev = s9n.eval_paired_actions(asm, tw3, a_m_3d)
                for am in a_m_3d:
                    acc[am] += ev["means"]["edge"][am]
            # 3D Einstein-Hilbert conformal norm: (d-1)(d-2)/2 = 1 => -1.0; TT norm = 4.0
            norm = (-1.0 if ch == "CONF" else 4.0) / (ep * ep * q0 * q0 * vol3)
            chan[f"{ch}_{int(comp)}"] = {am: acc[am] * norm for am in a_m_3d}

        am_out = {}
        for ac, ms in a_m_3d:
            am = (ac, ms)
            ref = refs_3d[am]
            tt_r = float(chan["TT_plus_0"][am] / ref["T_tor"])
            cf_r = float(chan["CONF_0"][am] / ref["C_tor"])
            cc_r = float(chan["CONF_1"][am] / ref["C_tor"])
            gap_tt = float((cf_r - cc_r) / max(tt_r, 1e-30))
            am_out[f"a{ac:.2f}_m{ms:.2f}"] = {
                "ell_over_a": float(ell / ac),
                "q0_ell": float(q0 * ell),
                "T_tor_3d": ref["T_tor"],
                "C_tor_3d": ref["C_tor"],
                "TT_over_T_tor": tt_r,
                "CONF_froz_over_C_tor": cf_r,
                "CONF_comp_over_C_tor": cc_r,
                "CONF_froz_over_TT": float(cf_r / max(tt_r, 1e-30)),
                "CONF_comp_over_TT": float(cc_r / max(tt_r, 1e-30)),
                "froz_minus_comp_over_TT": gap_tt,
                "gap_over_ell2": float(gap_tt / (ell * ell)),
            }
        by_N[f"N{n_sites}"] = {"n_sites": n_sites, "seed": seed, "ell": ell, "ell2": ell * ell, "by_am": am_out}

    return {
        "L_3d": L3.tolist(),
        "spin3_rodrigues_unitarity_err": U_unit_err,
        "cartan_torsion_3d_conf_eps002": cartan_3d,
        "by_N": by_N,
    }


def main() -> None:
    t0 = time.perf_counter()
    seeds_used: list[int] = []

    print("[S10N] Running Gate 1B/1C: 4+1D multi-seed box-rotation, ell/a->0 sweep, leakage & locality...", flush=True)
    gate1b, gate1c, mesh96_s0 = run_gate1b_1c_4d_lorentz_and_locality(seeds_used)

    print("[S10N] Running Gate 1A: Finite-amplitude polar-overlap check on N=96...", flush=True)
    gate1a = run_gate1a_finite_amp_polar_check(mesh96_s0)

    print("[S10N] Running Gate 1D: 3+1D joint continuum refinement ladder (N=64->216->512)...", flush=True)
    gate1d = run_gate1d_3plus1d_continuum_ladder(seeds_used)

    print("[S10N] Running Gate 1E: Oblique mixed-momentum (q_tau, q_x) TT test on 4D N=96...", flush=True)
    gate1e = run_gate1e_oblique_mixed_momentum(mesh96_s0)

    print("[S10N] Running Gate 2A: 5D pure comoving (b=1) ell/a->0 continuum sweep (N=144,240,320)...", flush=True)
    gate2a_raw = run_gate2a_5d_comoving_continuum(seeds_used)
    saved_s0_5d = gate2a_raw.pop("_saved_s0")

    print("[S10N] Running Gate 2B: Material controls (Centroid, Fluid, Gaussian Moment + 4D Lapse)...", flush=True)
    gate2b = run_gate2b_material_controls(saved_s0_5d, mesh96_s0)

    print("[S10N] Running Gate 2C: 3D conformal O(ell^2) refinement check (N=64->216->512)...", flush=True)
    gate2c = run_gate2c_3d_conformal_o_ell2_refinement(seeds_used)

    wall_s = time.perf_counter() - t0
    n_tot_seeds = len(seeds_used)
    n_uniq_seeds = len(set(seeds_used))

    out = {
        "meta": {
            "script": "s10n_lorentz_and_comoving_continuum.py",
            "wall_seconds": wall_s,
            "s9n_source_json": str(S9N_JSON_PATH.relative_to(ROOT)),
            "rng_seed_audit": {
                "seeds": seeds_used,
                "n_total": n_tot_seeds,
                "n_unique": n_uniq_seeds,
                "all_unique": bool(n_tot_seeds == n_uniq_seeds),
            },
            "scope": (
                "Tier-1 neutral physics screen testing (1) ell/a -> 0 & joint q*ell -> 0 Lorentzian "
                "continuum convergence, (1-Pi)D' leakage, hop locality, and oblique (q_tau, q_x) "
                "response of Moving-Image P1 vs. Wilson-Free Polar and unprojected simplex controls; "
                "and (2) 5D & 3D pure comoving (b=1) vs. frozen (b=0) continuum convergence and "
                "O(ell^2) finite-mesh gap scaling vs. S9N star-rule, 4D barotropic fluid, and "
                "Gaussian neighbor-moment controls. SmoothK0 is a Euclidean trace convention; does "
                "not establish Lorentzian reflection positivity, general curved-spacetime extrinsic "
                "couplings, or two-mouth 0PN free fall."
            ),
        },
        "gate1A_finite_amp_polar_check": gate1a,
        "gate1B_4d_multiseed_rotation_and_ell_over_a": gate1b,
        "gate1C_leakage_and_locality": gate1c,
        "gate1D_3plus1d_continuum_ladder": gate1d,
        "gate1E_oblique_mixed_momentum": gate1e,
        "gate2A_5d_comoving_ell_over_a_continuum": gate2a_raw,
        "gate2B_material_controls": gate2b,
        "gate2C_3d_conformal_o_ell2_refinement": gate2c,
    }

    RESULT_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[S10N] Done in {wall_s:.1f}s -> {RESULT_PATH.relative_to(ROOT)} (seeds unique: {n_uniq_seeds}/{n_tot_seeds})")

    # Concise stdout physics summary
    print("=== Gate 1B (4+1D N=320 2-seed mean, ell=0.906) Time/Ref | Space/Ref | Time/Space ===")
    s320 = gate1b["by_N"]["N320"]["summary"]
    for tag in ("a0.90_m0.80", "a1.40_m0.80", "a2.00_m0.80", "a2.80_m0.80", "a3.50_m0.80"):
        r = s320[tag]
        print(f"  {tag} (ell/a={r['ell_over_a']:.3f}): Time={r['time_plus_mean']:.4f}, Space={r['space_plus_mean']:.4f}, T/S={r['time_over_space_mean']:.4f}, Unproj={r['unprojected_mean']:.2f}")

    print("=== Gate 1D (3+1D N=64->216->512, a=2.40 & a=3.20, m=0.80) ===")
    for tag in ("a2.40_m0.80", "a3.20_m0.80"):
        for nk in ("N64", "N216", "N512"):
            r = gate1d["by_N"][nk]["summary"][tag]
            print(f"  {tag} {nk} (ell/a={r['ell_over_a']:.3f}, q*ell={r['q1_ell']:.3f}): Time={r['time_plus_mean']:.4f}, Space={r['space_plus_mean']:.4f}, T/S={r['time_over_space_mean']:.4f}")

    print("=== Gate 1E (Oblique 4D N=96, a=1.40, m=0.80) ===")
    ep = gate1e["pols"]["TT_plus"]
    print(f"  TT+: Time_fd={ep['pure_time_fd_over_ref']:.4f} (err={ep['pure_time_fd_vs_analytic_rel_err']:.2e}), Space_fd={ep['pure_space_fd_over_ref']:.4f} (err={ep['pure_space_fd_vs_analytic_rel_err']:.2e}), Oblique={ep['oblique_fd_over_ref']:.4f}, Avg(T,S)={ep['mean_of_time_and_space_over_ref']:.4f}, x/+={gate1e['oblique_cross_over_plus']:.6f}")

    print("=== Gate 2A (5D N=240 2-seed & N=320_s0, m=0.80) ===")
    for tag in ("a0.60_m0.80", "a1.00_m0.80", "a1.40_m0.80", "a2.00_m0.80", "a2.80_m0.80", "a3.50_m0.80"):
        r240 = gate2a_raw["ladder_summary"][tag]["N240_2seed_mean_orig"]
        r320 = gate2a_raw["ladder_summary"][tag]["N320_s0_orig"]
        r320s = gate2a_raw["ladder_summary"][tag]["N320_s0_swap"]
        print(f"  {tag}: N240 TT={r240['TT_over_T']:.3f} Cf={r240['CONF_froz_over_C']:.3f} Cc={r240['CONF_comp_over_C']:.3f} | N320 orig(TT={r320['TT_over_T']:.3f}, Cf/TT={r320['CONF_froz_over_TT']:.3f}, Cc/TT={r320['CONF_comp_over_TT']:.3f}) swap(TT={r320s['TT_over_T']:.3f}, Cc/TT={r320s['CONF_comp_over_TT']:.3f})")

    print("=== Gate 2C (3D Conformal O(ell^2) Refinement, N=64->216->512, matched torus) ===")
    for tag in ("a2.40_m0.80", "a3.20_m0.80"):
        for nk in ("N64", "N216", "N512"):
            r = gate2c["by_N"][nk]["by_am"][tag]
            print(f"  {tag} {nk} (ell2={gate2c['by_N'][nk]['ell2']:.3f}): TT={r['TT_over_T_tor']:.4f} Cf={r['CONF_froz_over_C_tor']:.4f} Cc={r['CONF_comp_over_C_tor']:.4f} gap/TT={r['froz_minus_comp_over_TT']:.4f} gap/ell2={r['gap_over_ell2']:.4f}")


if __name__ == "__main__":
    main()
