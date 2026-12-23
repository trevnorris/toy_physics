#!/usr/bin/env python3
"""
Tier-1 Sprint 21A (S21A): Smooth Mobile Grain Conversion Benchmarks, Continuum Bend &
Conformal Throat Controls, Live Compact U(1) + Wilson Vacuum Backreaction Catch-22, and
Dressed Compact-U(1) SCHA Tilted Photon Cones.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries (numpy, scipy).

Gates:
  S21A-G1: Independent verification of all 5 Sprint 21 Active companions (Conversion, Stress,
           Thin, Tilt, Joint):
           - Mobile conversion doublet (L, R) + signed polarization (p) at both conditional
             tension scales T_0 = 0.22545 (t_f = 0.043952) and T_0 = 0.536753 (t_f = 0.199604),
             b = 1.0 (a = 0.5 -> 0.0625 + D_0 = 7, 9 basin test + unstable a = 0.5 high-tension
             pinning check w2_0 = -3.624e-6) and b = 0.25 (a = 0.0625, 0.05: K/K_D = 1.0000,
             omega_b = 0.04003, chi_share = 0.99944); FD grad/Hessian check (< 1e-9); relativistic
             thin-face mass relation omega_b^2 ~ 4 K_D / T; continuum BVP first integral G/2 = V
             (< 2e-12) and conditional weak-warp J intervals;
           - Shared-profile tilted (2, -1) planar convergence (pitch = 0.5, 0.25, 0.125:
             v_Ft = 0.9883 -> 0.9971 -> 0.99929 [low T] and 0.9853 -> 0.9965 -> 0.99912 [high T],
             c_ph = 1.000000, K/K_D = 0.9996, 4x O(a^2) convergence, v_y = 0.8 vertex control);
           - Continuum periodic bend homogenization ((c_gamma^2/v_F^2 - 1)/theta^2 = 0.25887 vs
             analytic 0.25899 at qH = 4, theta = 0.02; smooth Z = cos^2 ratios 1.000127 / 1.001818 /
             1.005448) and spherical throat H = 8, R = 420 (N = 1 split 1.009615 / 1.000015 /
             0.990566 vs conformal V2B-like N = h_i exact [1.0, 1.0, 1.0]).
  S21A-G2: DECISIVE MICROSCOPIC TEST #1 — Live Compact U(1) Vacuum Energy on Smooth Walls:
           - Reflection-symmetric 1D-inhomogeneous 4D-Bloch SCHA (2 TE + 1 TM reduction, exact
             forward-difference D registered to bond (i, i+1) coupling Z_u[i], L_perp = 8 & 12
             check for both arith and geom) for H_gauge = sum_l E_l^2/(2 beta Z_l) +
             beta sum_p Z_p (1 - cos Phi_p) at beta = 1.6, Z(s) = zeta + (1 - zeta) s
             (zeta = 0.05, 0.01, 0.002), exact uniform Z = 1 calibration (E/N = 3.93117,
             c_tt = c_tu = 0.78246), Gaussian SCHA branch-existence spinodal Z_crit = 0.294932
             (distinct from uniform variational crossing c = e^-1 and nonperturbative boundary),
             and 4D antiperiodic-BZ Wilson bulk sea chord excess (+0.04293 at a = 1, +0.02082 at a = 0.5);
           - Demonstrates a large positive compact-U(1) SCHA tension wall on smooth mobile walls
             in both bond-averaging prescriptions: at b = 1.0 (a = 1, zeta = 0.01),
             T_gauge_total = +7.413 (arithmetic Z_u) and +6.742 (geometric Z_u) — 9.1x to 10.0x
             ABOVE the 0.738 gravity budget (growing to +12.58 / +12.20 at b = 2.0), whereas sharp
             step b = 0.10 geometric averaging drops to -0.763 by lowering integrated sum(Z_u);
           - Independent exact quantum truncated Mathieu rotor ED (M_cut = 18, a_mult = 1, 2, 4;
             6 independent rotors without Gauss-law constraints) confirms a smooth positive chord
             excess (1.08..1.48 / site across sampled s = 0.3..0.5).
  S21A-G3: DECISIVE MICROSCOPIC TESTS #2 & #3 — Self-Consistent Backreaction of Independent-Rotor
           + Fixed-Cutoff Bulk-Wilson Local-Density Closure on (L, R, p) & Prescribed Local-SCHA
           Dressed Tilted Photon Cones:
           - Restores chord-subtracted quantum compact-rotor (a_mult = 2, matching 4D bulk 3.988
             vs 3.931) + fixed-cutoff 4D Wilson bulk sea (a_lat = 1, L_bz = 12) vacuum forces via a
             2001-pt cubic spline (verified at s = 0.4 vs exact Hellmann-Feynman derivatives; coupled
             Hessian FD verified) directly into Conversion's doublet: proves a sharp tension-mobility
             Catch-22 in this local-density closure — at bare t_f = 0.1996, the +1.52/site barrier
             crushes b_eff down to 0.140 (exact fixed-potential continuum BVP: T_unloaded = 1.807,
             b_eff = 0.1395), causing severe Peierls-Nabarro lattice pinning across grain/coarse
             pitches (a = 1.0..0.10 bond-centered: K/K_D = 8.06e3x..2.16e6x; site-centered a = 0.5:
             unstable saddle with two negative modes w2 ~ -64.66; even a = 0.05 remains pinned at
             K/K_D = 50.05 with T = 1.804, 2.4x above 0.738), while stiffening t_f by 35x drives
             T = 17.06 (b = 1, K/K_D = 143.8) or T = 19.64 (b = 2, b_eff = 0.877, reduced pinning
             w2_0 = 2.59e-6, K/K_D = 1.038, 26.6x over 0.738);
           - Prescribed local-SCHA compact-U(1) photon on the tilted (2, -1) tanh front (beta = 1.6,
             Z = 0.01 + 0.99 s, local spinodal cutoff Z_crit = 0.29493, deleted exterior links):
             ordered-core tilted anisotropy c_t/c_y converges to 0.99953, while local compact
             fluctuations reduce c_y to 0.8641 (13.53% below bare Wilson v_F_t on the SAME tanh front;
             equivalently bare Wilson v_F_t is 15.64% above c_y).
  S21A-G4: 4 Physics MUST-FAIL Controls (bare a = 0.5 pinning saddle vs refined; live local-density
           backreaction pinning + SCHA/continuum tension breach vs bare Conversion; O(theta^2)
           continuum bend & O(H/R) non-conformal N = 1 throat split vs conformal N = h_i exact
           [1,1,1]; altered v_y = 0.8 vertex + local-SCHA dressed photon speed reduction).
"""

from __future__ import annotations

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
import scipy.sparse as sp
from scipy.integrate import simpson, solve_bvp
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import eigsh, spsolve

TIER1_DIR = Path(__file__).resolve().parent

# Inherited continuum Relay benchmark constants (from S19A / Conversion.py)
MU_REL = 2.0 * math.asinh(0.75 / 2.0)
SIGMA_REL = (0.625 ** 2) * (0.75 ** 2) / (4.0 * math.sinh(MU_REL))
V_REL = math.sqrt(4.0 * SIGMA_REL / MU_REL)
PI_LOAD = 2.0 * SIGMA_REL * MU_REL * math.exp(-MU_REL * 8.0)
K_TARGET = PI_LOAD * MU_REL
OLD_Z_TARGET = 7.486932365369321
BETA_U1 = 1.6


# =============================================================================
# Part 1: Mobile Conversion Doublet, Continuum Stress, & Tilted/Bent Cones
# =============================================================================

def solve_conversion(
    a: float,
    b: float,
    tf: float,
    D0: float = 8.0,
    X: float = 24.0,
    offset: float = 0.0,
    normal: tuple[int, int] = (1, 0),
    fd_check: bool = False,
) -> dict[str, Any]:
    strides = [abs(j) for j in normal if j != 0]
    pitch = a * math.hypot(*normal)
    t = 3.0 * tf * b / 4.0
    u = np.arange(-int(X / a), int(X / a) + 1) * a + offset * a
    N = len(u)
    n_int = N - 2
    ii = np.arange(N)
    c = np.array([np.tanh((u + 0.5 * D0) / b), np.tanh((u - 0.5 * D0) / b), np.zeros_like(u)])
    c[:, 0] = [-1.0, -1.0, V_REL]
    c[:, -1] = [1.0, 1.0, -V_REL]
    c[2, 1:-1] = -V_REL * 0.5 * np.sum(np.sin(c[:2, 1:-1] * (0.5 * math.pi)), axis=0)
    free = np.arange(3 * N).reshape(3, -1)[:, 1:-1].ravel()
    mass = a * np.repeat([t, t, 1.0], n_int)
    im = mass ** -0.5

    def calc(c_arr: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, float]:
        h = c_arr[:2]
        gr = np.array([t, t, 1.0])
        y = np.sin(h * (0.5 * math.pi))
        dy = np.cos(h * (0.5 * math.pi)) * (0.5 * math.pi)
        ddy = -y * ((0.5 * math.pi) ** 2)
        sig = -0.5 * np.sum(y, axis=0)
        occ = 0.5 * (1.0 - y[0] * y[1])
        J = c_arr[2] - V_REL * sig
        ks = [c_arr[:, j:] - c_arr[:, :-j] for j in strides]
        E = 0.5 * a * sum(float(gr @ np.sum(k_v * k_v, axis=1)) for k_v in ks) / (pitch ** 2) + a * (
            0.5 * t / (b * b) * float(np.sum((h * h - 1.0) ** 2))
            + 0.5 * (MU_REL ** 2) * float(J @ J)
            + PI_LOAD * float(np.sum(occ))
        )
        g = np.zeros_like(c_arr)
        for h0, k_v in zip(strides, ks):
            g[:, :-h0] -= gr[:, None] * k_v * (a / (pitch ** 2))
            g[:, h0:] += gr[:, None] * k_v * (a / (pitch ** 2))
        gg = np.r_[0.5 * V_REL * dy, np.ones((1, N))]
        width = np.r_[-0.5 * y[::-1] * dy, np.zeros((1, N))]
        g += a * ((MU_REL ** 2) * J * gg + PI_LOAD * width)
        g[:2] += a * (2.0 * t / (b * b)) * h * (h * h - 1.0)
        H = np.zeros((3 * N, 3 * N))
        for j in range(3):
            for h0 in strides:
                r_i = j * N + ii[:-h0]
                w_k = gr[j] * a / (pitch ** 2)
                H[r_i, r_i] += w_k
                H[r_i + h0, r_i + h0] += w_k
                H[r_i, r_i + h0] -= w_k
                H[r_i + h0, r_i] -= w_k
            for l_i in range(3):
                H[j * N + ii, l_i * N + ii] += a * (MU_REL ** 2) * gg[j] * gg[l_i]
            if j < 2:
                H[j * N + ii, j * N + ii] += a * (
                    2.0 * t / (b * b) * (3.0 * h[j] ** 2 - 1.0)
                    + ddy[j] * ((MU_REL ** 2) * J * 0.5 * V_REL - 0.5 * PI_LOAD * y[1 - j])
                )
                H[j * N + ii, (1 - j) * N + ii] -= 0.5 * a * PI_LOAD * dy[0] * dy[1]
        return E, g.ravel()[free], H[np.ix_(free, free)], a * width.ravel()[free], float(a * np.sum(occ))

    fd_errs = None
    if fd_check:
        rng = np.random.default_rng(331)
        q_v = rng.normal(size=len(free))
        q_v /= la.norm(q_v)
        r_c = c.copy()
        r_c.flat[free] += 1e-5 * q_v
        w_c = c.copy()
        w_c.flat[free] -= 1e-5 * q_v
        _, g0, H0, d0, _ = calc(c)
        e1, g1, _, _, w1 = calc(r_c)
        e2, g2, _, _, w2 = calc(w_c)
        fd_errs = {
            "dE_err": float(abs((e1 - e2) / 2e-5 - float(g0 @ q_v))),
            "dH_err": float(la.norm((g1 - g2) / 2e-5 - H0 @ q_v)),
            "dD_err": float(abs((w1 - w2) / 2e-5 - float(d0 @ q_v))),
        }

    def rev(z_v: np.ndarray) -> np.ndarray:
        return -z_v.reshape(3, -1)[[1, 0, 2], ::-1].ravel()

    for it in range(90):
        E, g, H, d_w, W = calc(c)
        if la.norm(g) < 1e-12:
            break
        step = la.solve(H, -g)
        if offset == 0.0:
            step = 0.5 * (step + rev(step))
        c.flat[free] += step / max(1.0, float(np.max(np.abs(step))) / 0.2)
    E, g, H, d_w, W = calc(c)
    ev, U = la.eigh(im[:, None] * H * im[None, :])
    wt = (d_w * im @ U) ** 2
    j_m = int(np.argmax(wt[:4]))
    Z_b = float(wt[j_m])
    mask_nz = np.abs(ev) > 1e-10
    chi = float(np.sum(wt[mask_nz] / ev[mask_nz]))
    K_fr = 1.0 / chi
    om_b = math.sqrt(max(float(ev[j_m]), 0.0))
    return {
        "a": a,
        "b": b,
        "tf": tf,
        "D0": D0,
        "grad_norm": float(la.norm(g)),
        "D": W,
        "E": E,
        "T_unloaded": E - PI_LOAD * W,
        "first3_w2": [float(v) for v in ev[:3]],
        "K_free": K_fr,
        "K_free_over_KD": K_fr / K_TARGET,
        "omega_b": om_b,
        "Z_b": Z_b,
        "chi_share": float((Z_b / float(ev[j_m])) / chi),
        "thin_face_om_pred": math.sqrt(4.0 * K_TARGET / (E - PI_LOAD * W)),
        "fd_errs": fd_errs,
        "c_profile": c,
        "u_grid": u,
    }


def solve_continuum_stress(tf: float, b: float) -> dict[str, Any]:
    t = 3.0 * b * tf / 4.0

    def ode(u_a: np.ndarray, U: np.ndarray) -> np.ndarray:
        h = U[:2]
        y = np.sin(h * (0.5 * math.pi))
        dy = (0.5 * math.pi) * np.cos(h * (0.5 * math.pi))
        J = U[2] + 0.5 * V_REL * (y[0] + y[1])
        h2 = 2.0 * h * (h * h - 1.0) / (b * b) + dy * (0.5 * (MU_REL ** 2) * J * V_REL - 0.5 * PI_LOAD * y[::-1]) / t
        return np.vstack((U[3:], h2, (MU_REL ** 2) * J))

    def bc(o: np.ndarray, e: np.ndarray) -> np.ndarray:
        return np.array([o[0] + o[1], o[3] - o[4], o[2], e[0] - 1.0, e[1] - 1.0, e[2] + V_REL])

    sh = 4.0 + 0.17 * b * b
    u = np.unique(np.round(np.r_[np.linspace(0.0, 24.0, 361), np.linspace(max(0.0, sh - 2.0), sh + 2.0, 241)], 8))
    F0 = np.array([np.tanh((u + sh) / b), np.tanh((u - sh) / b), -0.5 * V_REL * (np.tanh((u + sh) / 2.0) + np.tanh((u - sh) / 2.0))])
    sol = solve_bvp(ode, bc, u, np.vstack((F0, np.gradient(F0, u, axis=1))), tol=1e-9, max_nodes=25000)
    u_g, Y = sol.x, sol.y
    y_s = np.sin(Y[:2] * (0.5 * math.pi))
    occ = 0.5 * (1.0 - y_s[0] * y_s[1])
    J = Y[2] + 0.5 * V_REL * (y_s[0] + y_s[1])
    G = t * (Y[3] ** 2 + Y[4] ** 2) + Y[5] ** 2
    V_p = 0.5 * t / (b * b) * ((Y[0] ** 2 - 1.0) ** 2 + (Y[1] ** 2 - 1.0) ** 2) + 0.5 * (MU_REL ** 2) * (J ** 2) + PI_LOAD * occ
    T_flat = 2.0 * float(simpson(G, x=u_g))
    H_grad = 4.0 * float(simpson(u_g * G, x=u_g)) / T_flat
    J_lo = (T_flat ** 2) / (6.0 * 392.62)
    J_hi = T_flat / (400.0 * H_grad)
    return {
        "bvp_success": bool(sol.success),
        "first_integral_max_res": float(np.max(np.abs(0.5 * G - V_p))),
        "D": 2.0 * float(simpson(occ, x=u_g)),
        "T_flat": T_flat,
        "H_grad": H_grad,
        "cond_J_min": J_lo,
        "cond_J_max": J_hi,
    }


def planar_tilted_probe(
    pitch: float,
    m_n: int,
    n_n: int,
    H: float = 8.0,
    wall: float = 1.0,
    box: float = 12.0,
    vy: float = 1.0,
    given_profile: Any = None,
) -> dict[str, float]:
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    B_dir = np.kron(s3, I2)
    alpha_d = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3)]
    r = math.hypot(m_n, n_n)
    jmax = int(math.ceil(box * r / pitch))
    j = np.arange(-jmax, jmax + 1)
    u = j * pitch / r
    N = len(j)
    prof = (lambda z: 0.5 * np.sinh(H / wall) / (np.cosh((z + 0.5 * H) / wall) * np.cosh((z - 0.5 * H) / wall))) if given_profile is None else given_profile
    S = prof(u)
    M = 0.875 * (1.0 - 2.0 * S)
    T_id = sp.eye(N, format="csr")
    M0 = sp.kron(sp.diags(4.0 + pitch * M), B_dir)
    shifts, G_l, pla, bias = [], [], [], []
    for axis, (dj, dt_s) in enumerate(((m_n, n_n / r), (-n_n, m_n / r))):
        link = sp.eye(N, k=dj, format="csr")
        shifts.append((sp.kron(link, -0.5 * (B_dir + 1j * alpha_d[axis])), dt_s))
        i_nz = link.nonzero()[0]
        G_l.append((link - T_id)[i_nz])
        bias.extend([dt_s] * len(i_nz))
        pla.extend(prof(u[i_nz] + 0.5 * pitch * dj / r))
    G_sp = sp.vstack(G_l, format="csr")[:, 1:]
    b_arr, p_arr = np.array(bias), np.array(pla)
    f_c = spsolve(G_sp.T @ sp.diags(p_arr) @ G_sp, -G_sp.T @ (p_arr * b_arr))
    c_ph = math.sqrt(float(p_arr @ ((b_arr + G_sp @ f_c) ** 2) / np.sum(S)))

    v0_init = np.random.default_rng(9).normal(size=4 * N)

    def poles(kt: float, ky: float) -> tuple[float, float]:
        A = M0 + sp.kron(T_id, -(math.cos(pitch * ky) + 1.0) * B_dir + vy * math.sin(pitch * ky) * alpha_d[2])
        for hop, dt_s in shifts:
            v_h = hop * np.exp(1j * pitch * kt * dt_s)
            A = A + v_h + v_h.conj().T
        vals = eigsh((A / pitch).tocsc(), k=8, sigma=0.0, which="LM", return_eigenvectors=False, tol=1e-11, ncv=46, v0=v0_init)
        ev = np.sort(np.abs(vals))
        return float(np.mean(ev[:4] ** 2)), float(ev[4])

    e0, ex = poles(0.0, 0.0)
    v_1 = np.sqrt((np.array([poles(1e-3, 0.0)[0], poles(0.0, 1e-3)[0]]) - e0) / (1e-3 ** 2))
    v_2 = np.sqrt((np.array([poles(5e-4, 0.0)[0], poles(0.0, 5e-4)[0]]) - e0) / (5e-4 ** 2))
    return {
        "gap": math.sqrt(e0),
        "E_next": ex,
        "c_photon_t": c_ph,
        "v_F_t": float(v_2[0]),
        "v_F_y": float(v_2[1]),
        "dk_sensitivity": float(np.max(np.abs(v_2 - v_1))),
    }


def continuum_periodic_bend(nu: int, ns: int, QH: float, angle: float, soft: bool = True) -> float:
    d_u = 1.0 / nu
    ds = 2.0 * math.pi / (QH * ns)
    u = (np.arange(nu) + 0.5) * d_u - 0.5
    phase = np.arange(ns) * 2.0 * math.pi / ns
    Z_fn = (lambda t: np.cos(math.pi * t) ** 2) if soft else (lambda t: np.ones_like(t))
    a_m = 1.0 - angle * QH * np.sin(phase[:, None] + math.pi / ns) * u[None, :]
    b_m = 1.0 - angle * QH * np.sin(phase[:, None]) * (u[None, :-1] + 0.5 * d_u)
    w_s = Z_fn(u)[None, :] / a_m
    w_u = Z_fn(u[:-1] + 0.5 * d_u)[None, :] * b_m
    Is, Iu = sp.eye(ns), sp.eye(nu)
    Ds = sp.kron((Is.tocsr()[(1 + np.arange(ns)) % ns] - Is) / ds, Iu)
    Du = sp.kron(Is, (Iu.tocsr()[1:] - Iu.tocsr()[:-1]) / d_u)
    G = sp.vstack((Ds, Du)).tocsr()[:, 1:]
    w = np.r_[w_s.ravel(), w_u.ravel()]
    l_v = np.r_[np.ones(w_s.size), np.zeros(w_u.size)]
    ufit = spsolve(G.T @ sp.diags(w) @ G, -G.T @ (w * l_v))
    return math.sqrt(float(w @ ((l_v + G @ ufit) ** 2) / (ns * np.sum(Z_fn(u)))))


def run_gate1_companions() -> dict[str, Any]:
    tf_lo = (0.22545 - 2.0 * SIGMA_REL * (1.0 + math.exp(-8.0 * MU_REL))) / 2.0
    tf_hi = (0.536753 - 2.0 * SIGMA_REL * (1.0 + math.exp(-8.0 * MU_REL))) / 2.0
    conv_out: dict[str, Any] = {}
    for lbl, tf_v in (("low_T0p225", tf_lo), ("high_T0p537", tf_hi)):
        rows: dict[str, Any] = {}
        for a_v in (0.5, 0.25, 0.125, 0.0625):
            r = solve_conversion(a_v, 1.0, tf_v, fd_check=(a_v == 0.25))
            r.pop("c_profile")
            r.pop("u_grid")
            rows[f"b1_a{a_v}"] = r
        for d_s in (7.0, 9.0):
            r = solve_conversion(0.125, 1.0, tf_v, D0=d_s, X=20.0)
            r.pop("c_profile")
            r.pop("u_grid")
            rows[f"basin_D0_{int(d_s)}"] = {"D": r["D"], "omega_b": r["omega_b"], "grad_norm": r["grad_norm"]}
        for a_v in (0.0625, 0.05):
            r = solve_conversion(a_v, 0.25, tf_v, X=16.0)
            r.pop("c_profile")
            r.pop("u_grid")
            rows[f"b0p25_a{a_v}"] = r
        rows["continuum_stress_b1"] = solve_continuum_stress(tf_v, 1.0)
        rows["continuum_stress_b0p25"] = solve_continuum_stress(tf_v, 0.25)
        conv_out[lbl] = rows

    # Shared-profile tilted (2, -1) fronts (Joint.py) + prescribed Tilt controls
    joint_out: dict[str, Any] = {}
    for lbl, tf_v in (("low_T0p225", tf_lo), ("high_T0p537", tf_hi)):
        j_rows: dict[str, Any] = {}
        for pitch in (0.5, 0.25, 0.125):
            a_n = pitch / math.sqrt(5.0)
            rc = solve_conversion(a_n, 1.0, tf_v, X=17.0, normal=(2, 1))
            c_p, u_g = rc.pop("c_profile"), rc.pop("u_grid")
            y = np.sin(c_p[:2] * (0.5 * math.pi))
            S_p = 0.5 * (1.0 - y[0] * y[1])
            same = y[0] * y[1] > 0.25
            c2 = np.cos(0.5 * math.pi * c_p[:2, same]) ** 2
            S_p[same] = ((1.0 + y[1, same] ** 2) * c2[0] + (1.0 + y[0, same] ** 2) * c2[1]) / (4.0 * (1.0 + y[0, same] * y[1, same]))
            pr = planar_tilted_probe(pitch, 2, 1, box=12.0, given_profile=lambda z, ug=u_g, sp_=S_p: np.interp(z, ug, sp_))
            j_rows[f"pitch_{pitch}"] = {
                "D": rc["D"],
                "K_free_over_KD": rc["K_free_over_KD"],
                "omega_b": rc["omega_b"],
                **pr,
            }
        joint_out[lbl] = j_rows

    vy_ctrl = planar_tilted_probe(0.125, 2, 1, box=12.0, vy=0.8)

    # Continuum periodic bend & spherical throat controls
    bend_out: dict[str, Any] = {}
    for prof_l, soft in (("uniform", False), ("smooth_cos2", True)):
        b_rows = {}
        for qh, th in ((0.5, 0.25), (2.0, 0.25), (4.0, 0.25), (4.0, 0.02)):
            rf = continuum_periodic_bend(48, 128, qh, th, soft)
            rc = continuum_periodic_bend(24, 64, qh, th, soft)
            b_rows[f"qH{qh}_th{th}"] = {
                "c_gamma_over_vF": rf,
                "grid_diff": abs(rf - rc),
                "second_order_coeff": (rf * rf - 1.0) / (th * th),
                "analytic_uniform_coeff": None if soft else 0.5 * (1.0 - 2.0 * math.tanh(0.5 * qh) / qh),
            }
        bend_out[prof_l] = b_rows

    u_gl, w_gl = np.polynomial.legendre.leggauss(64)
    r_th = 1.0 + 4.0 * u_gl / 420.0
    throat_out: dict[str, Any] = {}
    for l_lbl, lapse in (("nonconformal_N1", np.ones_like(r_th)), ("conformal_N_eq_h", r_th)):
        v_ip = np.interp([-0.5, 0.5], u_gl, lapse)
        N_f = float(np.mean(v_ip)) + np.array([-1.0, 1.0]) * float(v_ip[1] - v_ip[0])
        throat_out[l_lbl] = {
            "v_inner": float(N_f[0] / (1.0 - 4.0 / 420.0)),
            "v_photon": math.sqrt(float((w_gl @ (lapse / r_th)) / (w_gl @ (r_th / lapse)))),
            "v_outer": float(N_f[1] / (1.0 + 4.0 / 420.0)),
        }

    gate_pass = (
        conv_out["high_T0p537"]["b1_a0.25"]["fd_errs"]["dH_err"] < 1e-8
        and conv_out["high_T0p537"]["b1_a0.5"]["first3_w2"][0] < -1e-6
        and abs(conv_out["high_T0p537"]["b0p25_a0.05"]["K_free_over_KD"] - 1.0) < 1e-3
        and conv_out["high_T0p537"]["b0p25_a0.05"]["chi_share"] > 0.999
        and abs(conv_out["high_T0p537"]["basin_D0_7"]["D"] - conv_out["high_T0p537"]["basin_D0_9"]["D"]) < 1e-8
        and conv_out["high_T0p537"]["continuum_stress_b1"]["bvp_success"]
        and conv_out["high_T0p537"]["continuum_stress_b0p25"]["bvp_success"]
        and conv_out["high_T0p537"]["continuum_stress_b1"]["first_integral_max_res"] < 1e-11
        and joint_out["high_T0p537"]["pitch_0.125"]["v_F_t"] > 0.999
        and abs(joint_out["high_T0p537"]["pitch_0.125"]["c_photon_t"] - 1.0) < 1e-6
        and abs(vy_ctrl["v_F_y"] - 0.8) < 1e-4
        and abs(bend_out["uniform"]["qH4.0_th0.02"]["second_order_coeff"] - bend_out["uniform"]["qH4.0_th0.02"]["analytic_uniform_coeff"]) < 5e-4
        and abs(throat_out["conformal_N_eq_h"]["v_inner"] - 1.0) < 1e-12
        and abs(throat_out["nonconformal_N1"]["v_inner"] - throat_out["nonconformal_N1"]["v_outer"]) > 0.015
    )
    return {
        "gate": "S21A-G1",
        "pass": bool(gate_pass),
        "conversion_and_stress": conv_out,
        "joint_tilted_front": joint_out,
        "altered_vy_control": vy_ctrl,
        "continuum_periodic_bend": bend_out,
        "spherical_throat_H8_R420": throat_out,
    }


# =============================================================================
# Part 2: Live Compact U(1) 4D-Bloch SCHA + Exact Quantum Mathieu + Wilson Sea
# =============================================================================

def mathieu_rotor_012(Z: float, a_mult: float = 2.0, beta: float = BETA_U1, M_cut: int = 18) -> tuple[float, float, float, float]:
    """Exact quantum compact rotor H = (a_mult/(2 beta Z)) n^2 + beta Z (1 - cos Phi) + exact HF derivatives."""
    m_idx = np.arange(-M_cut, M_cut + 1, dtype=float)
    H = np.diag((a_mult / (2.0 * beta * Z)) * (m_idx ** 2) + beta * Z)
    off = -0.5 * beta * Z * np.ones(2 * M_cut)
    H += np.diag(off, 1) + np.diag(off, -1)
    ev, U = la.eigh(H)
    psi0 = U[:, 0]
    dH = np.diag(-(a_mult / (2.0 * beta * (Z ** 2))) * (m_idx ** 2) + beta)
    dH += np.diag(-0.5 * beta * np.ones(2 * M_cut), 1) + np.diag(-0.5 * beta * np.ones(2 * M_cut), -1)
    d2H_diag = (a_mult / (beta * (Z ** 3))) * (m_idx ** 2)
    ov = U[:, 1:].T @ (dH @ psi0)
    e0 = float(ev[0])
    e1 = float(psi0 @ (dH @ psi0))
    e2 = float(np.sum((psi0 ** 2) * d2H_diag) - 2.0 * np.sum((ov ** 2) / (ev[1:] - ev[0])))
    gap = float(ev[1] - ev[0])
    return e0, e1, e2, gap


def make_wilson_bz(L_bz: int = 12) -> tuple[np.ndarray, np.ndarray]:
    # Antiperiodic midpoint-shifted 4D BZ avoids the finite-volume k = 0 Dirac cusp at s = 0.5,
    # keeping e_w(s) C^infinity smooth everywhere in [0, 1] for exact Hellmann-Feynman derivatives and BVP.
    k = 2.0 * math.pi * (np.arange(L_bz) + 0.5) / L_bz
    kx, ky, kz, kw = np.meshgrid(k, k, k, k, indexing="ij")
    s2 = np.sin(kx) ** 2 + np.sin(ky) ** 2 + np.sin(kz) ** 2 + np.sin(kw) ** 2
    w_lap = (1.0 - np.cos(kx)) + (1.0 - np.cos(ky)) + (1.0 - np.cos(kz)) + (1.0 - np.cos(kw))
    return s2, w_lap


def wilson_bulk_sea_012(
    s_val: float,
    a_lat: float = 1.0,
    L_bz: int = 12,
    bz_cache: tuple[np.ndarray, np.ndarray] | None = None,
) -> tuple[float, float, float]:
    """4D Wilson bulk fermion sea energy per site on antiperiodic midpoint BZ (M(s) = 0.875*(1 - 2s)) and exact d/ds, d^2/ds^2."""
    s2, w_lap = make_wilson_bz(L_bz) if bz_cache is None else bz_cache
    M = 0.875 * (1.0 - 2.0 * s_val)
    dM_ds = -1.75
    A_w = a_lat * M + w_lap
    E_k = np.sqrt(s2 + A_w * A_w)
    e0 = -2.0 * float(np.mean(E_k)) / a_lat
    d1 = -2.0 * float(np.mean(A_w / E_k)) * dM_ds
    d2 = -2.0 * float(np.mean(s2 / (E_k ** 3))) * a_lat * (dM_ds ** 2)
    return e0, d1, d2


def make_transverse_bz(L_perp: int) -> tuple[np.ndarray, np.ndarray]:
    kt = 2.0 * math.pi * np.arange(L_perp) / L_perp
    kx, ky, kz = np.meshgrid(kt, kt, kt, indexing="ij")
    sp_r = np.round(4.0 * (np.sin(0.5 * kx) ** 2 + np.sin(0.5 * ky) ** 2 + np.sin(0.5 * kz) ** 2).ravel(), 12)
    uniq, cnts = np.unique(sp_r, return_counts=True)
    return uniq, cnts / float(L_perp ** 3)


def solve_inhom_4d_scha(
    Z_site: np.ndarray,
    uniq_sp: np.ndarray,
    weights_sp: np.ndarray,
    avg: str = "arith",
    beta: float = BETA_U1,
    n_iter: int = 500,
) -> tuple[float, np.ndarray, np.ndarray, float]:
    """1D-inhomogeneous 4D-Bloch SCHA via 2 TE + 1 TM Gauss-reduced decomposition.

    Forward difference (D A)_i = A_{i+1} - A_i is registered to bond (i, i+1) with coupling Z_u[i],
    preserving exact reflection symmetry for centered profiles.
    """
    N = len(Z_site)
    Zn = np.roll(Z_site, -1)
    Z_u = 0.5 * (Z_site + Zn) if avg == "arith" else np.sqrt(Z_site * Zn)
    D = np.roll(np.eye(N), 1, axis=1) - np.eye(N)
    c_tt = np.where(beta * Z_site > 0.5, 0.78, 0.05)
    c_tu = np.where(beta * Z_u > 0.5, 0.78, 0.05)
    isqZ = 1.0 / np.sqrt(Z_site)
    diff = 1.0
    E_kin = 0.0
    for _ in range(n_iter):
        phi2_tt = np.zeros(N)
        phi2_tu = np.zeros(N)
        E_kin = 0.0
        for sp2, w in zip(uniq_sp, weights_sp):
            K_te = sp2 * np.diag(Z_site * c_tt) + D.T @ np.diag(Z_u * c_tu) @ D
            M_te = (isqZ[:, None] * K_te) * isqZ[None, :]
            ev, U = la.eigh(0.5 * (M_te + M_te.T))
            om = np.sqrt(np.maximum(ev, 0.0))
            n_pol = 3.0 if sp2 < 1e-12 else 2.0
            E_kin += w * n_pol * 0.25 * float(np.sum(om))
            pos = om > 1e-10
            if np.any(pos):
                inv_2bom = 1.0 / (2.0 * beta * om[pos])
                An = U[:, pos] * isqZ[:, None]
                phi2_tt += w * (n_pol / 3.0) * sp2 * ((An * An) @ inv_2bom)
                dAn = D @ An
                phi2_tu += w * (n_pol / 3.0) * ((dAn * dAn) @ inv_2bom)
            if sp2 >= 1e-12:
                P_tm = sp2 * np.diag(1.0 / Z_u) + D @ np.diag(1.0 / Z_site) @ D.T
                w_q = np.sqrt(np.maximum(Z_u * c_tu, 1e-18))
                M_tm = (w_q[:, None] * P_tm) * w_q[None, :]
                ev_t, U_t = la.eigh(0.5 * (M_tm + M_tm.T))
                om_t = np.sqrt(np.maximum(ev_t, 0.0))
                E_kin += w * 0.25 * float(np.sum(om_t))
                pos_t = om_t > 1e-10
                if np.any(pos_t):
                    phi2_tu += w * (1.0 / 3.0) * (((U_t[:, pos_t] ** 2) @ (om_t[pos_t] / (2.0 * beta))) / np.maximum(Z_u * c_tu, 1e-18))
        raw_tt = np.exp(-0.5 * np.minimum(phi2_tt, 80.0))
        raw_tu = np.exp(-0.5 * np.minimum(phi2_tu, 80.0))
        c_tt_n = np.where(raw_tt < 1e-9, 0.0, raw_tt)
        c_tu_n = np.where(raw_tu < 1e-9, 0.0, raw_tu)
        diff = max(float(np.max(np.abs(c_tt_n - c_tt))), float(np.max(np.abs(c_tu_n - c_tu))))
        c_tt = 0.5 * c_tt + 0.5 * c_tt_n
        c_tu = 0.5 * c_tu + 0.5 * c_tu_n
        if diff < 1e-11:
            break
    E_mag = beta * float(3.0 * np.sum(Z_site * (1.0 - c_tt)) + 3.0 * np.sum(Z_u * (1.0 - c_tu)))
    return E_kin + E_mag, c_tt, c_tu, diff


def run_gate2_live_compact_u1_vacuum() -> dict[str, Any]:
    uniq8, wt8 = make_transverse_bz(8)
    uniq12, wt12 = make_transverse_bz(12)

    E_u8, ctt8, ctu8, d_u8 = solve_inhom_4d_scha(np.ones(16), uniq8, wt8)
    E_u12, ctt12, ctu12, d_u12 = solve_inhom_4d_scha(np.ones(16), uniq12, wt12)
    E_core8 = E_u8 / 16.0
    E_core12 = E_u12 / 16.0

    # Gaussian SCHA branch-existence spinodal Z_crit = e * m_srl / (16 * beta) (c = e^-2; variational crossing at c = e^-1)
    k8 = 2.0 * math.pi * np.arange(8) / 8.0
    kx, ky, kz, kw = np.meshgrid(k8, k8, k8, k8, indexing="ij")
    m_srl = float(np.mean(np.sqrt(4.0 * (np.sin(0.5 * kx) ** 2 + np.sin(0.5 * ky) ** 2 + np.sin(0.5 * kz) ** 2 + np.sin(0.5 * kw) ** 2))))
    Z_crit = math.e * m_srl / (16.0 * BETA_U1)

    N = 32
    u = np.arange(N) - 0.5 * N + 0.5
    scha_wall: dict[str, Any] = {}
    for avg in ("arith", "geom"):
        rows: dict[str, Any] = {}
        E_ext8 = solve_inhom_4d_scha(np.full(16, 0.01), uniq8, wt8, avg=avg)[0] / 16.0
        for b_v in (2.0, 1.0, 0.5, 0.25, 0.10):
            s_prof = 0.5 * (np.tanh((u + 4.0) / b_v) - np.tanh((u - 4.0) / b_v))
            Z_s = 0.01 + 0.99 * s_prof
            E_sl, ctt, ctu, df = solve_inhom_4d_scha(Z_s, uniq8, wt8, avg=avg)
            S_sum = float(np.sum(s_prof))
            T_tot = E_sl - (N - S_sum) * E_ext8 - S_sum * E_core8
            ord_m = ctt > 1e-6
            c_ph_ord = math.sqrt(float(np.sum(Z_s[ord_m] * ctt[ord_m]) / np.sum(Z_s[ord_m])))
            sym_tt = float(np.max(np.abs(ctt - ctt[::-1])))
            sym_tu = float(np.max(np.abs(ctu - np.roll(ctu[::-1], -1))))
            rows[f"b_{b_v:.2f}"] = {
                "T_gauge_per_face": 0.5 * T_tot,
                "T_gauge_total_2faces": T_tot,
                "n_ordered_sites": int(np.sum(ord_m)),
                "c_core": float(ctt[N // 2]),
                "c_ext": float(ctt[0]),
                "c_ph_ordered_core": c_ph_ord,
                "refl_sym_err_tt": sym_tt,
                "refl_sym_err_tu": sym_tu,
                "scha_diff": df,
            }
        scha_wall[avg] = rows

    # L_perp = 12 convergence check at b = 1.0, zeta = 0.01 for BOTH arith and geom
    s_b1 = 0.5 * (np.tanh((u + 4.0) / 1.0) - np.tanh((u - 4.0) / 1.0))
    Z_b1 = 0.01 + 0.99 * s_b1
    L8_vs_L12_rel: dict[str, float] = {}
    for avg in ("arith", "geom"):
        E_ext12 = solve_inhom_4d_scha(np.full(16, 0.01), uniq12, wt12, avg=avg)[0] / 16.0
        E_sl12, _, _, _ = solve_inhom_4d_scha(Z_b1, uniq12, wt12, avg=avg)
        T_tot_L12 = E_sl12 - (N - float(np.sum(s_b1))) * E_ext12 - float(np.sum(s_b1)) * E_core12
        L8_vs_L12_rel[avg] = float(abs(T_tot_L12 - scha_wall[avg]["b_1.00"]["T_gauge_total_2faces"]) / abs(T_tot_L12))

    # Zeta sweep at b = 1.0 (arith)
    zeta_sweep: dict[str, float] = {}
    for zt in (0.05, 0.01, 0.002):
        E_ez = solve_inhom_4d_scha(np.full(16, zt), uniq8, wt8)[0] / 16.0
        E_sz = solve_inhom_4d_scha(zt + (1.0 - zt) * s_b1, uniq8, wt8)[0]
        zeta_sweep[f"zeta_{zt:.3f}"] = float(E_sz - (N - float(np.sum(s_b1))) * E_ez - float(np.sum(s_b1)) * E_core8)

    # Independent truncated quantum Mathieu rotor ED (a_mult = 1, 2, 4; 6 independent rotors, no Gauss constraint)
    mathieu_bar: dict[str, Any] = {}
    for am in (1.0, 2.0, 4.0):
        e0_z = 6.0 * mathieu_rotor_012(0.01, am)[0]
        e1_z = 6.0 * mathieu_rotor_012(1.0, am)[0]
        bars = {}
        for s_v in (0.1, 0.3, 0.4, 0.5, 0.7):
            ez, _, _, gap = mathieu_rotor_012(0.01 + 0.99 * s_v, am)
            bars[f"s_{s_v:.1f}"] = {"barrier_above_chord": float(6.0 * ez - e0_z - s_v * (e1_z - e0_z)), "gap": gap}
        mathieu_bar[f"a_mult_{am:.0f}"] = {
            "bulk_6e_at_Z1": e1_z,
            "peak_barrier_s0p4": bars["s_0.4"]["barrier_above_chord"],
            "points": bars,
        }

    # 4D Wilson bulk fermion sea chord excess on antiperiodic midpoint BZ (smooth across s = 0.5)
    wilson_bar: dict[str, Any] = {}
    for a_l in (1.0, 0.5):
        ew0 = wilson_bulk_sea_012(0.0, a_l)[0]
        ew1 = wilson_bulk_sea_012(1.0, a_l)[0]
        ewm = wilson_bulk_sea_012(0.5, a_l)[0]
        wilson_bar[f"a_{a_l:.1f}"] = {
            "e_ext_s0": ew0,
            "e_core_s1": ew1,
            "excess_above_chord_s0p5": float(ewm - 0.5 * (ew0 + ew1)),
        }

    all_scha_rows = [row for grp in scha_wall.values() for row in grp.values()]
    gate_pass = (
        abs(E_core8 - 3.93117) < 1e-3
        and abs(ctt8[0] - ctu8[0]) < 1e-4
        and all(v < 2e-3 for v in L8_vs_L12_rel.values())
        and all(r["scha_diff"] < 1e-10 and r["refl_sym_err_tt"] < 1e-10 and r["refl_sym_err_tu"] < 1e-10 and (r["n_ordered_sites"] % 2 == 0) for r in all_scha_rows)
        and scha_wall["arith"]["b_1.00"]["T_gauge_total_2faces"] > 7.2
        and scha_wall["geom"]["b_1.00"]["T_gauge_total_2faces"] > 6.5
        and scha_wall["geom"]["b_0.10"]["T_gauge_total_2faces"] < 0.0
        and all(mathieu_bar[k]["peak_barrier_s0p4"] > 1.2 for k in mathieu_bar)
        and wilson_bar["a_1.0"]["excess_above_chord_s0p5"] > 0.04
    )
    return {
        "gate": "S21A-G2",
        "pass": bool(gate_pass),
        "scope_note": "Reflection-symmetric 1D-inhomogeneous 4D-Bloch SCHA (forward difference D registered to bond (i,i+1) coupling Z_u[i], 2 TE + 1 TM) for H = sum E_l^2/(2 beta Z_l) + beta sum Z_p (1 - cos Phi_p) at beta = 1.6, Z(s) = zeta + (1-zeta) s. Z_crit is the Gaussian SCHA branch-existence spinodal (c = e^-2; uniform variational branch crossing occurs at c = e^-1), not the exact nonperturbative phase boundary. Arithmetic and geometric bond averaging are distinct discretizations (sharp b = 0.10 geometric averaging goes negative by lowering sum Z_u, while smooth b >= 0.5 walls stay strongly positive in both). Six independent Mathieu rotors verify a smooth quantum chord excess without enforcing Gauss-law constraints; the 4D Wilson bulk sea uses an antiperiodic midpoint-shifted BZ (L_bz = 12) so e_w(s) is C^infinity smooth across s = 0.5 without a finite-volume k = 0 cusp.",
        "uniform_calibration": {
            "E_site_L8": E_core8,
            "E_site_L12": E_core12,
            "c_tt_L8": float(ctt8[0]),
            "c_tu_L8": float(ctu8[0]),
            "scha_spinodal_Z_crit": Z_crit,
            "b1_L8_vs_L12_rel_diff": L8_vs_L12_rel,
        },
        "inhom_scha_wall_tension": scha_wall,
        "zeta_sweep_b1_arith": zeta_sweep,
        "exact_quantum_mathieu_barrier": mathieu_bar,
        "wilson_fermion_sea_barrier": wilson_bar,
    }


# =============================================================================
# Gate 3: Self-Consistent Backreaction Catch-22 & Dressed Tilted Compact Photon
# =============================================================================

def run_gate3_live_backreaction_and_dressed_tilt(g1: dict[str, Any]) -> dict[str, Any]:
    # Build 2001-pt cubic spline of truncated independent quantum compact-rotor (a_mult=2)
    # + fixed-cutoff 4D Wilson bulk sea (a_lat=1, L_bz=12) and verify vs exact Hellmann-Feynman at s = 0.4!
    zeta = 0.01
    bz12 = make_wilson_bz(12)
    s_grid = np.linspace(-0.05, 1.05, 2001)
    e_g_grid = np.array([6.0 * mathieu_rotor_012(max(zeta + (1.0 - zeta) * sv, 0.005), 2.0)[0] for sv in s_grid])
    e_w_grid = np.array([wilson_bulk_sea_012(float(sv), a_lat=1.0, bz_cache=bz12)[0] for sv in s_grid])
    e_tot_grid = e_g_grid + e_w_grid
    e0_tot = 6.0 * mathieu_rotor_012(zeta, 2.0)[0] + wilson_bulk_sea_012(0.0, 1.0, bz_cache=bz12)[0]
    e1_tot = 6.0 * mathieu_rotor_012(1.0, 2.0)[0] + wilson_bulk_sea_012(1.0, 1.0, bz_cache=bz12)[0]
    bar_grid = e_tot_grid - (e0_tot + s_grid * (e1_tot - e0_tot))
    cs_v = CubicSpline(s_grid, bar_grid)
    cs_v1 = cs_v.derivative(1)
    cs_v2 = cs_v.derivative(2)

    # Verify spline vs exact analytic Hellmann-Feynman derivatives at s = 0.4 on the smooth antiperiodic BZ
    em_4, d1m_4, d2m_4, _ = mathieu_rotor_012(zeta + (1.0 - zeta) * 0.4, 2.0)
    ew_4, d1w_4, d2w_4 = wilson_bulk_sea_012(0.4, 1.0, bz_cache=bz12)
    exact_b = (6.0 * em_4 + ew_4) - (e0_tot + 0.4 * (e1_tot - e0_tot))
    exact_b1 = (6.0 * (1.0 - zeta) * d1m_4 + d1w_4) - (e1_tot - e0_tot)
    exact_b2 = 6.0 * ((1.0 - zeta) ** 2) * d2m_4 + d2w_4
    spline_check = {
        "val_err": float(abs(float(cs_v(0.4)) - exact_b)),
        "d1_err": float(abs(float(cs_v1(0.4)) - exact_b1)),
        "d2_err": float(abs(float(cs_v2(0.4)) - exact_b2)),
        "barrier_at_s0p4": exact_b,
        "slope_at_s0": float(cs_v1(0.0)),
    }

    def solve_live_vac(a: float, b: float, tf: float, vac_scale: float = 1.0, offset: float = 0.5, X: float = 14.0, fd_check: bool = False) -> dict[str, Any]:
        t = 3.0 * tf * b / 4.0
        u = (np.arange(-int(X / a), int(X / a) + 1) + offset) * a
        N = len(u)
        n_int = N - 2
        ii = np.arange(N)
        b0 = 0.25 if (vac_scale > 0.0 and tf < 1.0) else b
        c = np.array([np.tanh((u + 4.0) / b0), np.tanh((u - 4.0) / b0), np.zeros_like(u)])
        c[:, 0] = [-1.0, -1.0, V_REL]
        c[:, -1] = [1.0, 1.0, -V_REL]
        c[2, 1:-1] = -V_REL * 0.5 * np.sum(np.sin(c[:2, 1:-1] * (0.5 * math.pi)), axis=0)
        free = np.arange(3 * N).reshape(3, -1)[:, 1:-1].ravel()
        mass = a * np.repeat([t, t, 1.0], n_int)
        im = mass ** -0.5

        def calc(c_arr: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, float]:
            h = c_arr[:2]
            gr = np.array([t, t, 1.0])
            y = np.sin(h * (0.5 * math.pi))
            dy = np.cos(h * (0.5 * math.pi)) * (0.5 * math.pi)
            ddy = -y * ((0.5 * math.pi) ** 2)
            sig = -0.5 * np.sum(y, axis=0)
            occ = 0.5 * (1.0 - y[0] * y[1])
            J = c_arr[2] - V_REL * sig
            occ_c = np.clip(occ, -0.04, 1.04)
            v_e = vac_scale * cs_v(occ_c)
            v_ds = vac_scale * cs_v1(occ_c)
            v_d2s = vac_scale * cs_v2(occ_c)
            kd = c_arr[:, 1:] - c_arr[:, :-1]
            E = 0.5 * float(gr @ np.sum(kd * kd, axis=1)) / a + a * (
                0.5 * t / (b * b) * float(np.sum((h * h - 1.0) ** 2))
                + 0.5 * (MU_REL ** 2) * float(J @ J)
                + PI_LOAD * float(np.sum(occ))
                + float(np.sum(v_e))
            )
            g = np.zeros_like(c_arr)
            g[:, :-1] -= gr[:, None] * kd / a
            g[:, 1:] += gr[:, None] * kd / a
            gg = np.r_[0.5 * V_REL * dy, np.ones((1, N))]
            width = np.r_[-0.5 * y[::-1] * dy, np.zeros((1, N))]
            g += a * ((MU_REL ** 2) * J * gg + (PI_LOAD + v_ds) * width)
            g[:2] += a * (2.0 * t / (b * b)) * h * (h * h - 1.0)
            H = np.zeros((3 * N, 3 * N))
            for j in range(3):
                r_i = j * N + ii[:-1]
                wk = gr[j] / a
                H[r_i, r_i] += wk
                H[r_i + 1, r_i + 1] += wk
                H[r_i, r_i + 1] -= wk
                H[r_i + 1, r_i] -= wk
                for l_i in range(3):
                    H[j * N + ii, l_i * N + ii] += a * (MU_REL ** 2) * gg[j] * gg[l_i]
                if j < 2:
                    H[j * N + ii, j * N + ii] += a * (
                        2.0 * t / (b * b) * (3.0 * h[j] ** 2 - 1.0)
                        + ddy[j] * ((MU_REL ** 2) * J * 0.5 * V_REL - 0.5 * (PI_LOAD + v_ds) * y[1 - j])
                        + v_d2s * (width[j] ** 2)
                    )
                    H[j * N + ii, (1 - j) * N + ii] += a * (-0.5 * (PI_LOAD + v_ds) * dy[0] * dy[1] + v_d2s * width[0] * width[1])
            return E, g.ravel()[free], H[np.ix_(free, free)], a * width.ravel()[free], float(a * np.sum(occ))

        fd_res = None
        if fd_check:
            rng = np.random.default_rng(77)
            q_v = rng.normal(size=len(free))
            q_v /= la.norm(q_v)
            cp = c.copy()
            cp.flat[free] += 1e-6 * q_v
            cm = c.copy()
            cm.flat[free] -= 1e-6 * q_v
            _, g0, H0, _, _ = calc(c)
            ep, gp, _, _, _ = calc(cp)
            em, gm, _, _, _ = calc(cm)
            fd_res = {"dE_err": float(abs((ep - em) / 2e-6 - float(g0 @ q_v))), "dH_err": float(la.norm((gp - gm) / 2e-6 - H0 @ q_v))}

        def rev(z_v: np.ndarray) -> np.ndarray:
            return -z_v.reshape(3, -1)[[1, 0, 2], ::-1].ravel()

        for _ in range(90):
            E, g, H, d_w, W = calc(c)
            if la.norm(g) < 1e-12:
                break
            if offset == 0.0:
                step = la.solve(H, -g)
                step = 0.5 * (step + rev(step))
                c.flat[free] += step / max(1.0, float(np.max(np.abs(step))) / 0.15)
            else:
                ev_h, U_h = la.eigh(H)
                reg_ev = np.where(ev_h > 1e-6, ev_h, np.abs(ev_h) + 0.1)
                step = -(U_h @ ((U_h.T @ g) / reg_ev))
                step = step / max(1.0, float(np.max(np.abs(step))) / 0.15)
                al = 1.0
                for _ls in range(12):
                    c_try = c.copy()
                    c_try.flat[free] += al * step
                    if calc(c_try)[0] <= E + 1e-12:
                        c = c_try
                        break
                    al *= 0.5
                else:
                    c.flat[free] += al * step

        E, g, H, d_w, W = calc(c)
        ev, U = la.eigh(im[:, None] * H * im[None, :])
        wt = (d_w * im @ U) ** 2
        unstable_saddle = bool(float(ev[0]) < -1e-3)
        pos_idx = np.where(ev > 1e-10)[0]
        if not unstable_saddle and len(pos_idx) > 0:
            contrib = wt[pos_idx] / ev[pos_idx]
            chi = float(np.sum(contrib))
            j_loc = int(np.argmax(contrib))
            j_m = int(pos_idx[j_loc])
            K_over_KD: float | None = float((1.0 / chi) / K_TARGET) if chi > 0.0 else float("inf")
            om_b_out: float | None = math.sqrt(float(ev[j_m]))
            Z_b_out: float | None = float(wt[j_m])
            chi_share_out: float | None = float(contrib[j_loc] / chi) if chi > 0.0 else 0.0
            dom_mode_idx: int | None = j_m
        else:
            K_over_KD = None
            om_b_out = None
            Z_b_out = None
            chi_share_out = None
            dom_mode_idx = None
        y_f = np.sin(c[:2] * (0.5 * math.pi))
        s_f = 0.5 * (1.0 - y_f[0] * y_f[1])
        b_eff = 0.5 / float(np.max(np.abs(np.diff(s_f))) / a)
        return {
            "a": a,
            "offset": offset,
            "tf": tf,
            "grad_norm": float(la.norm(g)),
            "D": W,
            "T_unloaded": E - PI_LOAD * W,
            "b_eff": b_eff,
            "w2_0": float(ev[0]),
            "w2_1": float(ev[1]),
            "unstable_saddle": unstable_saddle,
            "K_free_over_KD": K_over_KD,
            "dom_width_mode_idx": dom_mode_idx,
            "omega_b": om_b_out,
            "Z_b": Z_b_out,
            "chi_share": chi_share_out,
            "fd_check": fd_res,
        }

    tf_hi = (0.536753 - 2.0 * SIGMA_REL * (1.0 + math.exp(-8.0 * MU_REL))) / 2.0
    backreact_out: dict[str, Any] = {}
    for a_v in (1.0, 0.5, 0.25, 0.10, 0.05):
        backreact_out[f"bond_a{a_v}"] = solve_live_vac(a_v, 1.0, tf_hi, vac_scale=1.0, offset=0.5, X=14.0 if a_v < 0.1 else 16.0, fd_check=(a_v == 0.5))
    backreact_out["site_saddle_a0p5"] = solve_live_vac(0.5, 1.0, tf_hi, vac_scale=1.0, offset=0.0, X=16.0)

    # Exact fixed-potential continuum BVP (a -> 0) for the same local-density closure at bare t_f = tf_hi, b = 1.0
    t_bvp = 3.0 * tf_hi / 4.0

    def bvp_ode(u_a: np.ndarray, U: np.ndarray) -> np.ndarray:
        h = U[:2]
        y = np.sin(0.5 * math.pi * h)
        dy = 0.5 * math.pi * np.cos(0.5 * math.pi * h)
        occ = np.clip(0.5 * (1.0 - y[0] * y[1]), -0.04, 1.04)
        v1 = cs_v1(occ)
        J = U[2] + 0.5 * V_REL * (y[0] + y[1])
        h2 = 2.0 * h * (h * h - 1.0) + dy * (0.5 * (MU_REL ** 2) * J * V_REL - 0.5 * (PI_LOAD + v1) * y[::-1]) / t_bvp
        return np.vstack((U[3:], h2, (MU_REL ** 2) * J))

    def bvp_bc(o: np.ndarray, e: np.ndarray) -> np.ndarray:
        return np.array([o[0] + o[1], o[3] - o[4], o[2], e[0] - 1.0, e[1] - 1.0, e[2] + V_REL])

    u_bvp = np.unique(np.round(np.r_[np.linspace(0.0, 18.0, 361), np.linspace(3.0, 5.0, 321)], 8))
    F0_bvp = np.array([np.tanh((u_bvp + 4.0) / 0.15), np.tanh((u_bvp - 4.0) / 0.15), -0.5 * V_REL * (np.tanh((u_bvp + 4.0) / 0.5) + np.tanh((u_bvp - 4.0) / 0.5))])
    sol_lv = solve_bvp(bvp_ode, bvp_bc, u_bvp, np.vstack((F0_bvp, np.gradient(F0_bvp, u_bvp, axis=1))), tol=1e-9, max_nodes=25000)
    ug_lv, Y_lv = sol_lv.x, sol_lv.y
    ys_lv = np.sin(0.5 * math.pi * Y_lv[:2])
    occ_lv = 0.5 * (1.0 - ys_lv[0] * ys_lv[1])
    J_lv = Y_lv[2] + 0.5 * V_REL * (ys_lv[0] + ys_lv[1])
    G_lv = t_bvp * (Y_lv[3] ** 2 + Y_lv[4] ** 2) + Y_lv[5] ** 2
    Vp_lv = 0.5 * t_bvp * ((Y_lv[0] ** 2 - 1.0) ** 2 + (Y_lv[1] ** 2 - 1.0) ** 2) + 0.5 * (MU_REL ** 2) * (J_lv ** 2) + PI_LOAD * occ_lv + cs_v(np.clip(occ_lv, -0.04, 1.04))
    D_lv = 2.0 * float(simpson(occ_lv, x=ug_lv))
    T_lv = 2.0 * float(simpson(0.5 * G_lv + Vp_lv - PI_LOAD * occ_lv, x=ug_lv))
    ds_du_lv = -0.5 * (ys_lv[1] * 0.5 * math.pi * np.cos(0.5 * math.pi * Y_lv[0]) * Y_lv[3] + ys_lv[0] * 0.5 * math.pi * np.cos(0.5 * math.pi * Y_lv[1]) * Y_lv[4])
    backreact_out["fixed_potential_continuum_bvp"] = {
        "bvp_success": bool(sol_lv.success),
        "first_integral_max_res": float(np.max(np.abs(0.5 * G_lv - Vp_lv))),
        "D": D_lv,
        "T_unloaded": T_lv,
        "b_eff": 0.5 / float(np.max(np.abs(ds_du_lv))),
    }
    # Catch-22 stiffened-wall branches at a = 0.25:
    # (a) 35x t_f at fixed b = 1.0 -> b_eff = 0.522, T_unloaded = 17.06 (23.1x over 0.738), still pinned (K/KD = 143.8).
    # (b) 35x t_f widened to b = 2.0 -> b_eff = 0.877, strongly reduced pinning (w2_0 = 2.59e-6, K/KD = 1.038), T_unloaded = 19.64 (26.6x over 0.738).
    backreact_out["stiffened_t_b1_a0p25"] = solve_live_vac(0.25, 1.0, tf_hi * 35.0, vac_scale=1.0, offset=0.5, X=16.0)
    backreact_out["stiffened_t_b2_reduced_pinning_a0p25"] = solve_live_vac(0.25, 2.0, tf_hi * 35.0, vac_scale=1.0, offset=0.5, X=20.0)

    # Dressed compact U(1) SCHA photon on the tilted (2, -1) smooth front (local spinodal cliff at Z_crit!)
    k8 = 2.0 * math.pi * np.arange(8) / 8.0
    kx, ky, kz, kw = np.meshgrid(k8, k8, k8, k8, indexing="ij")
    m_srl = float(np.mean(np.sqrt(4.0 * (np.sin(0.5 * kx) ** 2 + np.sin(0.5 * ky) ** 2 + np.sin(0.5 * kz) ** 2 + np.sin(0.5 * kw) ** 2))))
    Z_crit = math.e * m_srl / (16.0 * BETA_U1)

    def scha_c_local(Z_arr: np.ndarray) -> np.ndarray:
        out = np.zeros_like(Z_arr, dtype=float)
        mask = Z_arr >= Z_crit
        if np.any(mask):
            c_v = np.full(int(np.sum(mask)), 0.8)
            Zm = Z_arr[mask]
            for _ in range(120):
                c_v = np.exp(-m_srl / (8.0 * BETA_U1 * Zm * np.sqrt(c_v)))
            out[mask] = c_v
        return out

    # Bare Wilson reference evaluated on the EXACT SAME prescribed tanh profile (H=8, wall=1, pitch=0.125)
    bare_tanh_ref = planar_tilted_probe(0.125, 2, 1, H=8.0, wall=1.0, box=12.0)
    dressed_tilt: dict[str, Any] = {"same_tanh_bare_wilson_ref_pitch_0.125": bare_tanh_ref}
    for pitch in (1.0, 0.5, 0.25, 0.125):
        r = math.hypot(2.0, 1.0)
        jmax = int(math.ceil(12.0 * r / pitch))
        j = np.arange(-jmax, jmax + 1)
        u = j * pitch / r
        S = 0.5 * np.sinh(8.0) / (np.cosh(u + 4.0) * np.cosh(u - 4.0))
        Z_s = zeta + (1.0 - zeta) * S
        c_s = scha_c_local(Z_s)
        ord_s = np.where(c_s > 0.0)[0]
        c_y = math.sqrt(float(np.sum(Z_s[ord_s] * c_s[ord_s]) / np.sum(Z_s[ord_s])))
        idx_map = {int(si): k for k, si in enumerate(ord_s)}
        rows, cols, vals, b_l, w_l = [], [], [], [], []
        rc = 0
        for dj, dt_s in ((2, 1.0 / r), (-1, 2.0 / r)):
            for i in ord_s:
                i2 = int(i) + dj
                if i2 in idx_map:
                    um = float(u[i]) + 0.5 * pitch * dj / r
                    Sm = 0.5 * math.sinh(8.0) / (math.cosh(um + 4.0) * math.cosh(um - 4.0))
                    Zm = zeta + (1.0 - zeta) * Sm
                    cm = float(scha_c_local(np.array([Zm]))[0])
                    if cm > 0.0:
                        rows.extend([rc, rc])
                        cols.extend([idx_map[i2], idx_map[int(i)]])
                        vals.extend([1.0, -1.0])
                        b_l.append(dt_s)
                        w_l.append(Zm * cm)
                        rc += 1
        G_sp = sp.csr_matrix((vals, (rows, cols)), shape=(rc, len(ord_s)))[:, 1:]
        w_a, b_a = np.array(w_l), np.array(b_l)
        f_c = spsolve(G_sp.T @ sp.diags(w_a) @ G_sp, -G_sp.T @ (w_a * b_a))
        c_t = math.sqrt(float(w_a @ ((b_a + G_sp @ f_c) ** 2) / np.sum(Z_s[ord_s])))
        dressed_tilt[f"pitch_{pitch}"] = {
            "n_ordered_sites": len(ord_s),
            "c_t_dressed": c_t,
            "c_y_dressed": c_y,
            "c_t_over_c_y": c_t / c_y,
            "same_tanh_bare_vFt_over_cy_dressed": float(bare_tanh_ref["v_F_t"] / c_y),
        }

    gate_pass = (
        spline_check["val_err"] < 1e-11
        and spline_check["d1_err"] < 1e-8
        and spline_check["d2_err"] < 1e-5
        and backreact_out["bond_a0.5"]["fd_check"]["dH_err"] < 1e-8
        and backreact_out["bond_a1.0"]["K_free_over_KD"] > 1e6
        and backreact_out["bond_a0.5"]["K_free_over_KD"] > 1e5
        and backreact_out["bond_a0.05"]["T_unloaded"] > 1.75
        and backreact_out["fixed_potential_continuum_bvp"]["bvp_success"]
        and backreact_out["fixed_potential_continuum_bvp"]["first_integral_max_res"] < 1e-8
        and backreact_out["fixed_potential_continuum_bvp"]["T_unloaded"] > 1.75
        and backreact_out["site_saddle_a0p5"]["w2_0"] < -50.0
        and backreact_out["site_saddle_a0p5"]["w2_1"] < -50.0
        and backreact_out["site_saddle_a0p5"]["unstable_saddle"]
        and backreact_out["stiffened_t_b1_a0p25"]["b_eff"] > 0.50
        and backreact_out["stiffened_t_b1_a0p25"]["T_unloaded"] > 15.0
        and backreact_out["stiffened_t_b2_reduced_pinning_a0p25"]["b_eff"] > 0.85
        and backreact_out["stiffened_t_b2_reduced_pinning_a0p25"]["T_unloaded"] > 15.0
        and backreact_out["stiffened_t_b2_reduced_pinning_a0p25"]["K_free_over_KD"] < 2.0
        and abs(dressed_tilt["pitch_0.125"]["c_t_over_c_y"] - 1.0) < 1e-3
        and dressed_tilt["pitch_0.125"]["c_y_dressed"] < 0.88
    )
    return {
        "gate": "S21A-G3",
        "pass": bool(gate_pass),
        "scope_note": "Self-consistent relaxation of (L, R, p) under the independent-rotor (a_mult=2) + fixed-cutoff 4D Wilson bulk sea (a_lat=1, L_bz=12) local-density closure (2001-pt spline verified vs Hellmann-Feynman at s=0.4), plus fixed-potential continuum BVP (a -> 0; microscopic cutoff held fixed), and prescribed local-SCHA tilted (2,-1) tanh-front photon (local spinodal truncation, deleted exterior links, compared to bare Wilson v_F_t on the identical tanh front). Does not constitute a full nonperturbative compact-U(1) proof or a self-consistent coupled photon-fermion cone.",
        "vacuum_barrier_spline_check": spline_check,
        "self_consistent_live_vacuum_backreaction": backreact_out,
        "dressed_scha_tilted_photon": dressed_tilt,
    }


# =============================================================================
# Gate 4: 4 Physics MUST-FAIL Controls
# =============================================================================

def run_gate4_controls(g1: dict[str, Any], g2: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    c1_pass = (
        g1["conversion_and_stress"]["high_T0p537"]["b1_a0.5"]["first3_w2"][0] < -1e-6
        and g1["conversion_and_stress"]["high_T0p537"]["b1_a0.25"]["first3_w2"][0] > 0.0
    )
    br = g3["self_consistent_live_vacuum_backreaction"]
    c2_pass = (
        br["bond_a0.5"]["K_free_over_KD"] > 1e5
        and br["site_saddle_a0p5"]["w2_0"] < -50.0
        and br["fixed_potential_continuum_bvp"]["T_unloaded"] > 1.75
        and g2["inhom_scha_wall_tension"]["geom"]["b_1.00"]["T_gauge_total_2faces"] > 6.5
        and abs(g1["conversion_and_stress"]["high_T0p537"]["b1_a0.0625"]["K_free_over_KD"] - 1.0) < 1e-3
    )
    c3_pass = (
        g1["continuum_periodic_bend"]["smooth_cos2"]["qH4.0_th0.25"]["c_gamma_over_vF"] > 1.005
        and abs(g1["spherical_throat_H8_R420"]["nonconformal_N1"]["v_inner"] - g1["spherical_throat_H8_R420"]["nonconformal_N1"]["v_outer"]) > 0.015
        and abs(g1["spherical_throat_H8_R420"]["conformal_N_eq_h"]["v_inner"] - 1.0) < 1e-12
    )
    c4_pass = (
        abs(g1["altered_vy_control"]["v_F_y"] - 0.8) < 1e-4
        and g3["dressed_scha_tilted_photon"]["pitch_0.125"]["c_y_dressed"] < 0.88
    )
    return {
        "gate": "S21A-G4",
        "pass": bool(c1_pass and c2_pass and c3_pass and c4_pass),
        "must_fail_controls": {
            "C1_bare_coarse_a0p5_pinning_vs_refined": {
                "pass": bool(c1_pass),
                "a0p5_w2_0": g1["conversion_and_stress"]["high_T0p537"]["b1_a0.5"]["first3_w2"][0],
                "a0p25_w2_0": g1["conversion_and_stress"]["high_T0p537"]["b1_a0.25"]["first3_w2"][0],
            },
            "C2_live_compact_u1_vacuum_pinning_and_tension_breach_vs_bare_conversion": {
                "pass": bool(c2_pass),
                "live_bond_a0p5_K_over_KD": br["bond_a0.5"]["K_free_over_KD"],
                "live_site_a0p5_w2_0": br["site_saddle_a0p5"]["w2_0"],
                "live_a0p05_T": br["bond_a0.05"]["T_unloaded"],
                "inhom_scha_geom_b1_T_total": g2["inhom_scha_wall_tension"]["geom"]["b_1.00"]["T_gauge_total_2faces"],
                "bare_a0p0625_K_over_KD": g1["conversion_and_stress"]["high_T0p537"]["b1_a0.0625"]["K_free_over_KD"],
            },
            "C3_continuum_bend_and_nonconformal_throat_vs_conformal_N_eq_h": {
                "pass": bool(c3_pass),
                "bend_cos2_qH4_th0p25": g1["continuum_periodic_bend"]["smooth_cos2"]["qH4.0_th0.25"]["c_gamma_over_vF"],
                "throat_N1_split": g1["spherical_throat_H8_R420"]["nonconformal_N1"]["v_inner"] - g1["spherical_throat_H8_R420"]["nonconformal_N1"]["v_outer"],
                "throat_conformal_v_inner": g1["spherical_throat_H8_R420"]["conformal_N_eq_h"]["v_inner"],
            },
            "C4_altered_vy_and_dressed_compact_u1_speed_renormalization": {
                "pass": bool(c4_pass),
                "altered_vy_vFy": g1["altered_vy_control"]["v_F_y"],
                "dressed_compact_photon_cy": g3["dressed_scha_tilted_photon"]["pitch_0.125"]["c_y_dressed"],
            },
        },
    }


def main() -> None:
    t0 = time.time()
    g1 = run_gate1_companions()
    g2 = run_gate2_live_compact_u1_vacuum()
    g3 = run_gate3_live_backreaction_and_dressed_tilt(g1)
    g4 = run_gate4_controls(g1, g2, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0
    br = g3["self_consistent_live_vacuum_backreaction"]
    out = {
        "sprint": "S21A",
        "title": "Smooth Mobile Conversion Benchmarks, Continuum Bend & Conformal Throat Controls, Live Compact U(1) + Wilson Vacuum Catch-22, and Dressed Tilted Photon Cones",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S21A-G1": g1,
            "S21A-G2": g2,
            "S21A-G3": g3,
            "S21A-G4": g4,
        },
        "physics_verdict": {
            "bare_smooth_conversion_doublet": "PASSES_COMPLIANCE_K_1P000_CHISHARE_0P9994_AND_TILTED_O_A2_CONVERGENCE_0P9993_WITHOUT_CHARGED_VACUUM",
            "live_compact_u1_deconfinement_barrier": "PRESCRIBED_SMOOTH_B1_SCHA_EXCESS_6P74_TO_7P41_AND_SEPARATE_LOCAL_DENSITY_CLOSURE_TENSION_MOBILITY_CONFLICT_BEFF_0P140_T_1P81_OR_PINNING_OVER_2E6X",
            "dressed_scha_tilted_photon": "LOCAL_SCHA_PRESCRIBED_TANH_TILTED_ISOTROPY_0P9995_WITH_CY_0P8641_13P53PCT_BELOW_SAME_TANH_BARE_WILSON",
            "continuum_bend_and_throat": "PERIODIC_BEND_O_THETA2_AND_NONCONFORMAL_N1_THROAT_O_H_OVER_R_SPLIT_VANISHES_ON_CONFORMAL_N_EQ_H_WARP",
            "scope_note": "At the tested parameters (beta = 1.6, Z(s) = zeta + (1-zeta) s), (i) reflection-symmetric 1D-inhomogeneous 4D-Bloch Gaussian SCHA gives large positive gauge excess tensions on prescribed smooth walls (b >= 0.5) in both arithmetic (+7.413 at b = 1) and geometric (+6.742 at b = 1) bond averaging (whereas sharp b = 0.10 geometric averaging is -0.763; G2 evaluates prescribed stationary profiles and does not compute a conversion Hessian or width susceptibility); (ii) separately, self-consistent relaxation of (L, R, p) under the truncated independent-rotor (a_mult = 2) + fixed-cutoff antiperiodic-BZ 4D Wilson local-density closure exhibits a tension-mobility conflict across the tested conversion branches (severe Peierls pinning at coarse pitch and fixed-potential continuum T = 1.807, b_eff = 0.1395 at bare t_f, vs T = 17.06..19.64 when stiffened 35x); and (iii) the prescribed local-SCHA tilted tanh-front photon shows residual speed mismatch (c_y = 0.8641, 13.53% below bare Wilson v_F_t = 0.9993 on the identical tanh profile). These results establish neither a general nonperturbative compact-U(1) obstruction nor a self-consistent dressed photon-fermion cone.",
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s21a_smooth_conversion_live_vacuum_and_tilted_cones.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S21A ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    br = g3["self_consistent_live_vacuum_backreaction"]
    print(f"  Inhom SCHA b=1 T_total: arith={g2['inhom_scha_wall_tension']['arith']['b_1.00']['T_gauge_total_2faces']:.3f}, geom={g2['inhom_scha_wall_tension']['geom']['b_1.00']['T_gauge_total_2faces']:.3f}")
    print(f"  Live backreaction: a=1 K/KD={br['bond_a1.0']['K_free_over_KD']:.1f}, a=0.5 K/KD={br['bond_a0.5']['K_free_over_KD']:.1f}, a=0.05 T={br['bond_a0.05']['T_unloaded']:.4f} b_eff={br['bond_a0.05']['b_eff']:.4f}")
    print(f"  Dressed tilted photon (0.125): c_t/c_y={g3['dressed_scha_tilted_photon']['pitch_0.125']['c_t_over_c_y']:.6f}, c_y={g3['dressed_scha_tilted_photon']['pitch_0.125']['c_y_dressed']:.6f}")


if __name__ == "__main__":
    main()
