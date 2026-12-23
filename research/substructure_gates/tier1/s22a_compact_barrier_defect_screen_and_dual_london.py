#!/usr/bin/env python3
"""
Tier-1 Sprint 22A (S22A): Exact-Rational Compact-U(1) Operator Lower Bounds,
Coulomb-Dressed Wilson Inversion Audit, Parity-Resolved 5D Quantum 3-Cube
Diagonalization of the Magnetic-Defect Law H_def, and Self-Consistent
Conversion + 6-Band Dual-London Comparator Wall Audit.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries (numpy, scipy, fractions, math) and the pinned
S21A constants/Wilson sea helper without modifying S21A.

Gates:
  S22A-G1: Rational Compact-U(1) + Joint Wilson Operator Lower Bounds (Closing
           Linear Z(s) = zeta + (1-zeta) s under Stated Analytical & Local-Stability
           Hypotheses) & Coulomb-Dressed Wilson Inversion Audit:
           - Exact rational arithmetic (fractions.Fraction) certifying 4-moment local Gauss
             quadrature h_p^2 >= 1.9048002562 (uniform moments (4, 36, 352, 3668)), LDL
             Schur-complement rotor lower bounds, and scalar constants derived from the
             Poisson-summation core trial (e_core < 4.001), gauge-covariant Slater endpoint
             rotations, and Wilson variance identity;
           - Prescribed D = 8, N_w = 32 two-face pure compact-U(1) lower bounds for
             arbitrary entangled gauge states: b = 1 gives T_g >= +5.008096 (arith) and
             +4.339678 (geom), strictly > 0.738 (sharp b = 0.10 geom is negative and
             inconclusive);
           - Joint minimally coupled Wilson + compact-U(1) bulk chord V_c(0.4) >= +0.956207,
             V_c(0.5) >= +0.899436. Formulated explicitly as a dichotomy for local-density
             theories with gradient floor t = 3 b t_f / 4: either bulk stability fails
             (negative total local potential at intermediate s), OR V_tot(s) >= 0 implies
             V_tot(s) >= max(0, V_lb(s)) and forces T >= 0.823620 > 0.738 (s_max >= 0.8,
             b = 1, t_f = 0.1996, requiring b*t_f <= 0.16026) and uniformly T >= 1.045452
             for ALL beta >= 8 at fixed exterior beta*zeta = 0.016 (T >= 0.801306 for
             s_max >= 0.5);
           - Coulomb-gauge Gaussian dressing audit: c_gamma = 0.884563 vs t_C = 0.951120
             (7.52% mismatch on 48^4 BZ), off-site-only Wilson hopping dressed by Coulomb
             t_C = 0.951120 or S21A slab c_y = 0.86413 loses topological mass inversion
             (M_0 = +0.689 / +3.473 > 0 at a = 0.125, failing below a_min = 0.22345 for
             Coulomb t_C and below a_min = 0.62112 for slab c_y), and undressed Wilson bulk
             chord physical density scales as a^-3 (0.04293 -> 21.107 at a = 0.125).
  S22A-G2: Parity-Resolved 5D Quantum 3-Cube Diagonalization of the Prospective
           Magnetic-Defect Law H_def (Finite-Cluster Screen):
           - Uses exact gauge-invariant 5-plaquette reduction on T^5 (exact octahedron
             kinetic metric M_5 = C_5 C_5^T, Bianchi sum = 0, compact-angle integer
             n_c in {-2,-1,0,1,2}) with FFT collocation & explicitly resolved C-even and
             C-odd (phi -> -phi) parity sectors via Lanczos (eliminating single-parity
             trapping and verifying variational min-max consistency across all rho steps);
           - Reports exact double-occupancy weight P_2 = (<n_c^4> - <n_c^2>)/12: at u_4 = 0
             (scanning rho = -6, -4, -3.5, -3, -2, 0), a narrow |n_c| = 1 majority appears
             at rho = -3.5 (P_1 = 0.639, P_2 = 0.0105) before strong double occupancy by
             rho = -4 (P_2 = 0.903), whereas u_4 = 2.0 suppresses P_2 to 2.4e-6 at rho = -6
             while crossing smoothly into |n_c| = 1 near rho_* ~ -5.37 (lowering <cos Phi_p>
             from 0.71 to 0.35), with N = 7 -> 9 parity-resolved scans and even-seeded
             (resolve_parity=False) N = 11 ground-energy cross-checks across the detuning
             window (noting algebraic FFT convergence for discontinuous n_c);
           - Evaluates the concave piecewise-linear lower envelope and two-kink Trigger
             coarea floor (1-cube and uncoupled 4-cube/site comparator): broad lambda = 4.0
             exceeds 0.738 (0.8099 1-cube / 1.4647 4-cube, 1.10x..1.98x), medium lambda = 1.5
             (1.0736 4-cube) and tight lambda = 0.85 (0.7623 4-cube at N=9, 0.7570 even-seeded
             N=11) also exceed 0.738 under 4-cube scaling, while lambda = 0.40 gives a lower
             bound of 0.5055 at N=9 (0.4979 even-seeded N=11), leaving feasibility OPEN (a
             lower bound below 0.738 does not establish clearance).
  S22A-G3: Dual London 5D Tensor-Pole, False-Photon Exclusion, & Two-Kink Trigger Gates:
           - Ordinary electric Higgs MUST-FAIL control: k = 0.313088 at H = 8, M_E = 1;
           - Exact finite-interval 5D Dual London tensor channel G_L - G_T: sharp wall
             m_i = 0 approaches 1/(H + 2/m_e) = 0.100000 while tiny core mass m_i = 0.001
             collapses from 0.09885 (p = 0.01) to 8.00e-6 (p = 1e-5) and zero at p = 0;
             uniform-medium coincident identity error < 1e-15;
           - Smooth m(s) = m_e [max(0, 1-2s)]^2 Riccati Y(0) vs integrated profile
             (< 3e-12), padding stability, limiting rank-1 3-depth residue at p = 1e-6
             (entrywise diff < 3e-12, 2nd eig ~ 4e-12), 6-band diagnostic local exterior
             spinodal (m_e* = 0.35184 at t_f = 0.1996036, 0.16449 at t_f = 0.04395215), and
             two-kink Trigger critical jumps (1.7211 at s_max = 0.8, 1.1566 at s_max = 1.0).
  S22A-G4: Numerical Bulk Coexistence Estimate & Self-Consistent Conversion + 6-Band
           Dual-London Comparator Wall Audit (m_e = 0.0, 0.25, 0.30, 0.33, 0.50):
           - Continuous 1-wall minimization corroborated by a 6-start 2D search gives a
             numerical competing-minimum coexistence estimate at m_e_coex ~ 0.330605
             (onset occupation s_onset ~ 0.03724), strictly preceding the local exterior
             spinodal 0.35184 (numerical estimate, not an exhaustive 2D global proof);
           - Relaxes the coupled 2-field conversion + Relay + 6-band local diagnostic wall
             (with C^2 spline accuracy verified over 50 points for E, dE/dr, d2E/dr2 and FD
             grad/Hessian checked < 1e-9) at m_e = 0.0, 0.25, 0.30 across a = 0.25 -> 0.125
             -> 0.0625 (site & bond registries at m_e = 0.25; site registry at m_e = 0.30):
             site-centered solutions at m_e = 0.25 and 0.30 are strictly stable (zero
             negative modes, T = 0.42051 / 0.37989 < 0.7145, K/K_D = 1.0072 / 1.0005,
             omega_b = 0.04485 / 0.04705, Z_b = 9.557 / 10.584, chi_share > 0.9989,
             site-vs-bond registry energy splitting at m_e = 0.25 decaying from 2.54e-7 ->
             1.86e-8 -> 1.08e-9, with shift-mode overlap recorded) and Dual-London photon
             response evaluated directly on the relaxed s(w) profile (core share 44.55% /
             46.27%, A(+4) = 0.4945 / 0.4797);
           - At m_e = 0.33 (near coexistence, site-centered saddle w2[0] = -1.91e-5 at
             a = 0.0625), documents a soft third inhomogeneous wall fluctuation mode
             (w2[2] = 0.0223, far below both the homogeneous exterior conversion threshold
             ~0.47 and Relay threshold 0.5380, with spatial localization recorded) and
             shoulder broadening (D = 9.15, shoulder 7.875 vs 1.375 at m_e = 0.25, without
             claiming established wetting); at m_e = 0.50 (past spinodal), verifies bulk
             spinodal MUST-FAIL (negative exterior curvature -0.2984, deep competing bulk
             minimum -0.0428, precluding a stable infinite-volume equilibrium wall to
             exterior s = 0; attempted Newton solve did not converge with |g| = 0.0503 and
             equilibrium observables are withdrawn). Explicitly qualifies all positive
             results as restricted to the local 6-band diagnostic comparator.
"""

from __future__ import annotations

import json
import math
import os
import time
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
import scipy.linalg as la
import scipy.special as sp_spec
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.sparse.linalg import LinearOperator, eigsh

import s21a_smooth_conversion_live_vacuum_and_tilted_cones as s21a

TIER1_DIR = Path(__file__).resolve().parent


# =============================================================================
# Part 1 (G1): Rational Compact-U(1) Operator Bounds + Dressing Audit
# =============================================================================

B_FRAC = F(8, 5)
ZETA_FRAC = F(1, 100)
GRID_FRAC = 10 ** 10


def _down(x: F) -> F:
    return F((x * GRID_FRAC) // 1, GRID_FRAC)


def _up(x: F) -> F:
    return -_down(-x)


def _lo_sqrt(x: F) -> F:
    return F(isqrt(x.numerator * GRID_FRAC ** 2 // x.denominator), GRID_FRAC)


def _hi_sqrt(x: F) -> F:
    return _lo_sqrt(x) + F(1, GRID_FRAC)


def _exp_trunc(x: F, n_terms: int) -> F:
    return sum((x ** i) / factorial(i) for i in range(n_terms + 1))


def _floor6(x: F) -> float:
    return float(F((x * 10 ** 6) // 1, 10 ** 6))


@lru_cache(None)
def _tanh_bounds(x: F) -> tuple[F, F]:
    if x < 0:
        a, b = _tanh_bounds(-x)
        return -b, -a
    n = int(4 * x)
    if F(n, 4) != x:
        raise ValueError("x must be a quarter-integer")
    p = _exp_trunc(F(1, 2), 21)
    lo_e = _down(p ** n)
    hi_e = _up((p + 2 * (F(1, 2) ** 22) / factorial(22)) ** n)
    return _down((lo_e - 1) / (lo_e + 1)), _up((hi_e - 1) / (hi_e + 1))


def _bump(x: tuple[int, ...], i: int, d: int) -> tuple[int, ...]:
    return tuple(u + d * (j == i) for j, u in enumerate(x))


def _curl(p: tuple[tuple[int, ...], int, int]) -> dict[tuple[tuple[int, ...], int], int]:
    x, i, j = p
    return {(x, i): 1, (_bump(x, i, 1), j): 1, (_bump(x, j, 1), i): -1, (x, j): -1}


def _flip(e: tuple[tuple[int, ...], int]):
    x, i = e
    for j in range(4):
        if i != j:
            yield (x, min(i, j), max(i, j)), (1 if j > i else -1)
            yield (_bump(x, j, -1), min(i, j), max(i, j)), (-1 if j > i else 1)


def _apply_M(Y: dict, z_list: list[F], u_list: list[F]) -> dict:
    t_map: dict = defaultdict(int)
    for p, c in Y.items():
        for e, r in _curl(p).items():
            t_map[e] += r * c
    v_map: dict = defaultdict(int)
    for e, c in t_map.items():
        x, i = e
        d = c / (z_list[x[3] % len(z_list)] if i < 3 else u_list[x[3] % len(u_list)])
        for p, r in _flip(e):
            v_map[p] += r * d
    return v_map


def _h2_4moment(i: int, j: int, z_list: list[F], u_list: list[F]) -> tuple[F, tuple[F, F, F, F], bool]:
    p = ((0, 0, 0, i), 0, j)
    Y = _apply_M({p: F(1)}, z_list, u_list)
    W = _apply_M(Y, z_list, u_list)
    m1 = Y[p]
    m2 = W[p]
    m3 = sum(c * W[q] for q, c in Y.items())
    m4 = sum(c * c for c in W.values())
    a = m2 / m1
    c = m3 / m1 - a * a
    d = (m4 / m1 - 2 * a * m3 / m1 + a ** 3) / c
    g = a * d - c
    ok = (c > 0) and (g > 0)
    val = _down((m1 ** 2) * ((d + _lo_sqrt(g)) ** 2) / (g * (a + d + 2 * _hi_sqrt(g))))
    return val, (m1, m2, m3, m4), ok


def _certified_rotor_lb(hsq: F, w: F) -> tuple[F, bool]:
    """Exact rational LDL Schur-complement certified lower bound for compact rotor."""
    l_f = hsq / (2 * B_FRAC)
    v_f = B_FRAC * w
    idx = np.arange(-14, 15)
    guess = float(
        la.eigh_tridiagonal(
            idx ** 2 * float(l_f) + float(v_f),
            np.full(28, -0.5 * float(v_f)),
            select="i",
            select_range=(0, 0),
            eigvals_only=True,
        )[0]
    )
    t_val = F(int(guess * 10 ** 7) - 2, 10 ** 7)
    m_cut = 9
    denom = l_f * ((m_cut + 1) ** 2) - t_val
    if denom <= 0:
        return F(0), False
    loss = (v_f * v_f) / (4 * denom)
    pivot = None
    all_pos = True
    for j in range(-m_cut, m_cut + 1):
        p = l_f * (j * j) + v_f - t_val - (loss if abs(j) == m_cut else F(0))
        if pivot is not None:
            p -= (v_f * v_f) / (4 * pivot)
        if p <= 0:
            all_pos = False
            break
        pivot = p
    return max(F(0), t_val), all_pos


def run_g1() -> dict[str, Any]:
    # 1. Homogeneous upper trial scalar certificates
    eg_ext = 6 * B_FRAC * ZETA_FRAC
    eg_core = F(4001, 1000)
    e1_hi = _exp_trunc(F(1, 4), 12) + 2 * (F(1, 4) ** 13) / factorial(13)
    e2_lo = _exp_trunc(F(31415, 10000) ** 2, 45)
    core_trial_val = 3 / B_FRAC + 6 * B_FRAC * (1 - (1 - 4 / e2_lo) / e1_hi)
    core_cert_ok = bool(core_trial_val < eg_core)

    H_unif, moments_unif, h2_ok = _h2_4moment(0, 1, [F(1)], [F(1)])
    moments_exact = moments_unif == (F(4), F(36), F(352), F(3668))

    # 2. Prescribed inhomogeneous pure compact-U(1) two-face bounds (D=8, N_w=32)
    profile_bounds = {}
    all_rotor_certs_ok = True
    for b_frac in (F(2), F(1), F(1, 2), F(1, 4), F(1, 10)):
        z_iv = []
        S_up = F(0)
        for i in range(32):
            x = F(i) - F(31, 2)
            a0, a1 = _tanh_bounds((x + 4) / b_frac)
            b0, b1 = _tanh_bounds((x - 4) / b_frac)
            lo_s = max(F(0), (a0 - b1) / 2)
            hi_s = min(F(1), (a1 - b0) / 2)
            S_up += hi_s
            z_iv.append((ZETA_FRAC + (1 - ZETA_FRAC) * lo_s, ZETA_FRAC + (1 - ZETA_FRAC) * hi_s))
        mode_vals = {}
        for mode in ("arith", "geom"):
            v_iv = [
                ((l1 + l2) / 2, (u1 + u2) / 2) if mode == "arith" else (_lo_sqrt(l1 * l2), _hi_sqrt(u1 * u2))
                for (l1, u1), (l2, u2) in zip(z_iv, z_iv[1:] + z_iv[:1])
            ]
            zmax = [k[1] for k in z_iv]
            vmax = [k[1] for k in v_iv]
            wall_lb = F(0)
            for i in range(32):
                for j_dir, w_iv in ((1, z_iv), (3, v_iv)):
                    h2_ij, _, ok_m = _h2_4moment(i, j_dir, zmax, vmax)
                    r_lb, ok_r = _certified_rotor_lb(h2_ij, w_iv[i][0])
                    if not (ok_m and ok_r):
                        all_rotor_certs_ok = False
                    wall_lb += 3 * r_lb
            excess = wall_lb - S_up * eg_core - (32 - S_up) * eg_ext
            mode_vals[mode] = _floor6(excess)
        profile_bounds[str(float(b_frac))] = mode_vals

    # 3. Joint Wilson + compact-U(1) homogeneous bulk chord & local-density coarea lower sum
    def slater_gain(d: F, z: F, x: F) -> F:
        return 8 * x - 8 * d * (x ** 2) - F(4, 3) * 64 * (x ** 3) - 2 * (x * x + 64 * (x ** 4)) / (B_FRAC * z)

    g_ext = slater_gain(F(39, 8), ZETA_FRAC, F(3, 125))
    g_core = slater_gain(F(25, 8), F(1), F(1, 10))

    def chord_lb(l_s: F, r_s: F, charged: bool) -> F:
        nonlocal all_rotor_certs_ok
        Z_fn = lambda s: ZETA_FRAC + (1 - ZETA_FRAC) * s
        r_lb, ok_r = _certified_rotor_lb(_down(H_unif / Z_fn(r_s)), Z_fn(l_s))
        if not ok_r:
            all_rotor_certs_ok = False
        V = 6 * r_lb - eg_ext * (1 - r_s) - eg_core * r_s
        if charged:
            d = F(39, 8) - F(7, 4) * r_s
            y = _hi_sqrt(d * d + 4)
            L_f = 2 * (y - d) - (8 * d * d + 6) / (y * ((y + d + 4) ** 2))
            V += g_ext * (1 - r_s) + g_core * l_s - L_f
        return _down(V)

    chord_samples = {}
    for s_frac in (F(1, 5), F(2, 5), F(1, 2), F(3, 5), F(7, 10)):
        chord_samples[str(float(s_frac))] = {
            "pure_gauge_chord_lb": _floor6(chord_lb(s_frac, s_frac, False)),
            "joint_charged_chord_lb": _floor6(chord_lb(s_frac, s_frac, True)),
        }

    # Note: clipping V_lb to max(0, V_lb) is valid ONLY under the bulk-stability hypothesis
    # V_tot(s) >= 0 for all s in [0, 1]; otherwise the bulk itself is unstable to a cheaper phase.
    coarea_bounds: dict[str, Any] = {}
    for charged_label, is_ch in (("pure_gauge", False), ("joint_charged", True)):
        steps = 1000
        ans = F(0)
        pts_dict = {}
        t_grad = F(3, 4) * F(1996, 10000)
        for i in range(steps):
            l_s = F(i, steps)
            r_s = F(i + 1, steps)
            v = max(F(0), chord_lb(l_s, r_s, is_ch))
            s_mid = min(max(F(1, 2), l_s), r_s)
            ans += _lo_sqrt(v / (s_mid * (1 - s_mid))) / steps
            if r_s in (F(1, 2), F(7, 10), F(4, 5), F(9, 10), F(1)):
                c_val = 4 * ans / F(22, 7)
                T_lb = c_val * _lo_sqrt(2 * t_grad)
                tf_max = float(_up(t_grad * F(4, 3) * ((F(738, 1000) / T_lb) ** 2))) if T_lb > 0 else float("inf")
                pts_dict[str(float(r_s))] = {"T_lb": _floor6(T_lb), "b1_tf_max_for_0p738": tf_max}
        coarea_bounds[charged_label] = pts_dict

    # 4. Asymptotic weak-core scalar certificates: ALL beta >= 8 at fixed beta*zeta = 0.016
    d_min = F(25, 8)
    y_min = _hi_sqrt(d_min * d_min + 4)
    asymp_certs = {
        "H_unif_ge_1p38_sq": bool(H_unif >= F(138, 100) ** 2),
        "core_trial_lt_4p244": bool(F(3, 1) / F(14, 10) + F(21, 10) + F(24 * 8, 2 ** 56) < F(4244, 1000)),
        "rotor_coeff_le_1p429": bool(F(6 * 138 ** 2, 8 * 100 ** 2) <= F(1429, 1000)),
        "endpoint_slater_margins": bool(eg_ext - g_ext < F(3, 1000) and F(4244, 1000) - g_core < F(38, 10)),
        "fermion_F_lt_0p99": bool(
            2 * (y_min - d_min) - (8 * d_min * d_min + 6) / (y_min * ((y_min + d_min + 4) ** 2)) < F(99, 100)
        ),
    }
    ans_a = F(0)
    asymp_T = {}
    for i in range(1, 1000):
        l_s = F(i, 1000)
        r_s = F(i + 1, 1000)
        v = max(F(0), F(414, 100) - F(1429, 8000) / l_s - F(3, 1000) - F(38, 10) * r_s - F(99, 100))
        s_mid = min(max(F(1, 2), l_s), r_s)
        ans_a += _lo_sqrt(v / (s_mid * (1 - s_mid))) / 1000
        if r_s in (F(1, 2), F(4, 5)):
            c_val = 4 * ans_a / F(22, 7)
            asymp_T[str(float(r_s))] = _floor6(c_val * _lo_sqrt(F(3, 2) * F(1996, 10000)))

    # 5. Coulomb-gauge Gaussian dressing & Wilson inversion / cutoff scaling audit
    def bz_moments(L: int) -> tuple[float, float]:
        q = 4.0 * np.sin(np.pi * np.arange(L) / L) ** 2
        k = np.sqrt(sum(x for x in np.ix_(q, q, q, q)))
        mean_k = float(k.mean())
        k[0, 0, 0, 0] = np.inf
        return mean_k, float(np.mean(1.0 / k))

    def ordered_scha_c(Z: float, h_k: float) -> float:
        return float(np.exp(2.0 * sp_spec.lambertw(-h_k / (16.0 * 1.6 * Z)).real))

    dressing_bz = []
    t_C_48, c_g_48 = 0.0, 0.0
    for L in (8, 16, 32, 48):
        hk, rk = bz_moments(L)
        c_g = math.sqrt(ordered_scha_c(1.0, hk))
        t_c = math.exp(-3.0 * rk / (16.0 * 1.6 * c_g))
        dressing_bz.append(
            {
                "L": L,
                "mean_k": hk,
                "mean_inv_k": rk,
                "c_gamma": c_g,
                "t_C": t_c,
                "ratio_tC_over_cgamma": t_c / c_g,
                "a_min_for_inversion": 4.0 * (1.0 - t_c) / 0.875,
            }
        )
        if L == 48:
            t_C_48, c_g_48 = t_c, c_g

    inversion_table = []
    for name, t0 in (("Coulomb_48", t_C_48), ("uniform_photon_48", c_g_48), ("S21A_slab_cy", 0.86413)):
        a_min_proxy = 4.0 * (1.0 - t0) / 0.875
        for pitch in (1.0, 0.25, 0.125):
            M0 = -0.875 + 4.0 * (1.0 - t0) / pitch
            M1 = M0 + 2.0 * t0 / pitch
            inversion_table.append(
                {
                    "proxy": name,
                    "t0": t0,
                    "a_min_for_inversion": a_min_proxy,
                    "pitch": pitch,
                    "M0": M0,
                    "M1": M1,
                    "inverts": bool(M0 < 0.0 < M1),
                }
            )

    wilson_cutoff_scaling = []
    for pitch in (1.0, 0.5, 0.25, 0.125):
        e0 = s21a.wilson_bulk_sea_012(0.0, pitch)[0]
        e1 = s21a.wilson_bulk_sea_012(0.5, pitch)[0]
        e2 = s21a.wilson_bulk_sea_012(1.0, pitch)[0]
        ch = float(e1 - 0.5 * (e0 + e2))
        wilson_cutoff_scaling.append(
            {"pitch": pitch, "chord_per_site": ch, "physical_density": ch / (pitch ** 4), "density_times_a3": ch / pitch}
        )

    checks = {
        "rational_certificates_all_passed": core_cert_ok and h2_ok and moments_exact and all_rotor_certs_ok and all(asymp_certs.values()),
        "prescribed_b1_pure_gauge_exceeds_0p738": (
            profile_bounds["1.0"]["arith"] > 5.0 and profile_bounds["1.0"]["geom"] > 4.3
        ),
        "joint_chord_and_local_density_exceed_0p738": (
            chord_samples["0.4"]["joint_charged_chord_lb"] > 0.95
            and coarea_bounds["joint_charged"]["0.8"]["T_lb"] > 0.82
        ),
        "weak_core_asymptotic_closed_for_all_beta_ge_8": (
            asymp_T["0.5"] > 0.80 and asymp_T["0.8"] > 1.045
        ),
        "dressing_mismatch_and_inversion_loss_confirmed": (
            abs(t_C_48 / c_g_48 - 1.0) > 0.07
            and not [r for r in inversion_table if r["proxy"] == "Coulomb_48" and r["pitch"] == 0.125][0]["inverts"]
            and not [r for r in inversion_table if r["proxy"] == "S21A_slab_cy" and r["pitch"] == 0.125][0]["inverts"]
        ),
        "wilson_chord_scales_like_inv_a3": wilson_cutoff_scaling[-1]["physical_density"] > 20.0,
    }

    return {
        "uniform_h2_lb": float(H_unif),
        "uniform_moments": [int(m) for m in moments_unif],
        "eg_ext_ub": float(eg_ext),
        "eg_core_ub": float(eg_core),
        "slater_gains_lb": {"ext": _floor6(g_ext), "core": _floor6(g_core)},
        "prescribed_D8_pure_gauge_lb": profile_bounds,
        "bulk_chord_samples_lb": chord_samples,
        "local_density_coarea_lb": coarea_bounds,
        "asymptotic_beta_ge_8_lb": {"certs": asymp_certs, "T_lb_by_smax": asymp_T},
        "coulomb_dressing_bz": dressing_bz,
        "wilson_inversion_audit": inversion_table,
        "wilson_cutoff_scaling": wilson_cutoff_scaling,
        "analytical_premises": [
            "Divergence-free integer-flux Gaussian trial with Poisson summation (yielding e_core <= 4.001 at beta=1.6, and <= 4.244 for beta>=8).",
            "Gauge-covariant Slater rotation U_x = exp(-x B_0 X) with electric derivative cost <= 2(x^2 + 64 x^4)/(beta Z) per site.",
            "Wilson variance floor 8 d^2 + 6 and ||h|| <= d + 4 giving atomic-relative fermion floor -F(d).",
            "Rotor commutator bound e_rotor >= h_0/2 - h_0^2/(8 beta Z) for the asymptotic beta >= 8 screen.",
            "Coarea dichotomy: clipping V_lb to max(0, V_lb) relies on bulk stability V_tot(s) >= 0 everywhere; otherwise bulk endpoints are unstable to a cheaper intermediate phase.",
        ],
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Given the stated analytical operator inequalities (Poisson-summation core trial, Slater "
            "rotation electric cost, Wilson variance bound, commutator rotor bound), exact rational "
            "arithmetic certifies: (1) prescribed smooth b=1 pure-gauge walls exceed 0.738 for "
            "arbitrary entangled states (T_g >= 5.008096 arith / 4.339678 geom); (2) for local-density "
            "theories with gradient floor t = 3 b t_f / 4 at unit cutoff, either bulk stability fails "
            "(V_tot < 0 somewhere) OR V_tot >= 0 forces T >= 0.823620 > 0.738 (s_max >= 0.8) at "
            "beta = 1.6, and uniformly T >= 1.045452 for all beta >= 8 at fixed beta*zeta = 0.016."
        ),
    }


# =============================================================================
# Part 2 (G2): Parity-Resolved 5D Quantum 3-Cube Diagonalization of H_def
# =============================================================================

def build_3cube_kinetic(N: int) -> tuple[np.ndarray, float, list[float], np.ndarray]:
    """Exact 5D independent-plaquette electric kinetic Laplacian K2 = m^T (C5 C5^T) m."""
    edges = []
    e_idx = {}
    for x in (0, 1):
        for y in (0, 1):
            for z in (0, 1):
                if x == 0:
                    e = ((0, y, z), (1, y, z))
                    e_idx[e] = len(edges)
                    edges.append(e)
                if y == 0:
                    e = ((x, 0, z), (x, 1, z))
                    e_idx[e] = len(edges)
                    edges.append(e)
                if z == 0:
                    e = ((x, y, 0), (x, y, 1))
                    e_idx[e] = len(edges)
                    edges.append(e)

    def face_row(loop_verts: list[tuple[int, int, int]]) -> np.ndarray:
        row = np.zeros(12)
        for u, v in zip(loop_verts, loop_verts[1:] + loop_verts[:1]):
            if (u, v) in e_idx:
                row[e_idx[(u, v)]] += 1.0
            else:
                row[e_idx[(v, u)]] -= 1.0
        return row

    faces = [
        [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
        [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)],
        [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)],
        [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
        [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
        [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],
    ]
    C = np.array([face_row(fc) for fc in faces])
    bianchi_err = float(la.norm(C.sum(axis=0)))
    eigs_full = [float(v) for v in np.round(la.eigvalsh(C @ C.T), 8)]
    C5 = C[:5, :]
    M5 = C5 @ C5.T
    freq = np.fft.fftfreq(N) * N
    grid = np.meshgrid(freq, freq, freq, freq, freq, indexing="ij")
    K2 = np.zeros((N, N, N, N, N), dtype=np.float64)
    for a_i in range(5):
        for b_i in range(5):
            if M5[a_i, b_i] != 0.0:
                K2 += M5[a_i, b_i] * grid[a_i] * grid[b_i]
    return K2, bianchi_err, eigs_full, M5


def solve_3cube_ed_scan(
    N: int, beta: float, rho_vals: list[float], u4: float, resolve_parity: bool = True
) -> dict[str, Any]:
    """FFT-collocation Lanczos solver for the 5D compact-angle 3-cube with explicit
    charge-conjugation parity resolution (C: phi -> -phi, i.e., index k -> (-k) mod N)."""
    K2, bianchi_err, eigs_full, _ = build_3cube_kinetic(N)
    phi1d = ((2.0 * math.pi * np.arange(N) / N) + math.pi) % (2.0 * math.pi) - math.pi
    P = np.meshgrid(phi1d, phi1d, phi1d, phi1d, phi1d, indexing="ij")
    phi_sum = P[0] + P[1] + P[2] + P[3] + P[4]
    phi5 = ((-phi_sum) + math.pi) % (2.0 * math.pi) - math.pi
    nc_raw = (phi_sum + phi5) / (2.0 * math.pi)
    nc = np.rint(nc_raw)
    nc_int_err = float(np.max(np.abs(nc - nc_raw)))
    V_maxw = beta * (6.0 - sum(np.cos(p) for p in P) - np.cos(phi5))
    nc2 = nc * nc
    nc4 = nc2 * nc2
    n_tot = N ** 5
    kin = K2 / (2.0 * beta)

    # Exact charge-conjugation involution C: index k -> (-k) % N along all 5 axes
    rev_idx = (-np.arange(N)) % N

    def apply_C(arr: np.ndarray) -> np.ndarray:
        return arr[np.ix_(rev_idx, rev_idx, rev_idx, rev_idx, rev_idx)]

    rng = np.random.default_rng(4242 + N)
    base_rand = rng.normal(size=(N, N, N, N, N))
    v0_even_seed = (base_rand + apply_C(base_rand)).ravel()
    v0_even_seed /= la.norm(v0_even_seed)
    v0_odd_seed = (base_rand - apply_C(base_rand)).ravel()
    v0_odd_seed /= la.norm(v0_odd_seed)

    rows = []
    for rho in rho_vals:
        V_tot = V_maxw + rho * nc2 + u4 * nc4

        def raw_H(psi_x: np.ndarray) -> np.ndarray:
            return (np.fft.ifftn(kin * np.fft.fftn(psi_x)) + V_tot * psi_x).real

        if resolve_parity:
            # Project strictly onto C-even (P_+) and C-odd (P_-) subspaces!
            # Add a positive shift +1000 on the complementary parity subspace so eigsh(which='SA')
            # finds ONLY eigenvalues of the target parity sector cleanly without mixing!
            shift_big = 2000.0

            def matvec_even(x: np.ndarray) -> np.ndarray:
                px = x.reshape((N, N, N, N, N))
                cpx = apply_C(px)
                p_e = 0.5 * (px + cpx)
                p_o = 0.5 * (px - cpx)
                hp = raw_H(p_e)
                hp_e = 0.5 * (hp + apply_C(hp))
                return (hp_e + shift_big * p_o).ravel()

            def matvec_odd(x: np.ndarray) -> np.ndarray:
                px = x.reshape((N, N, N, N, N))
                cpx = apply_C(px)
                p_e = 0.5 * (px + cpx)
                p_o = 0.5 * (px - cpx)
                hp = raw_H(p_o)
                hp_o = 0.5 * (hp - apply_C(hp))
                return (hp_o + shift_big * p_e).ravel()

            op_e = LinearOperator((n_tot, n_tot), matvec=matvec_even, dtype=np.float64)
            op_o = LinearOperator((n_tot, n_tot), matvec=matvec_odd, dtype=np.float64)
            ve_vals, ve_vecs = eigsh(op_e, k=2, which="SA", v0=v0_even_seed, tol=1e-10, maxiter=600)
            ord_e = np.argsort(ve_vals)
            E0_even, E1_even = float(ve_vals[ord_e[0]]), float(ve_vals[ord_e[1]])
            psi0 = ve_vecs[:, ord_e[0]].reshape((N, N, N, N, N))

            vo_vals, _ = eigsh(op_o, k=1, which="SA", v0=v0_odd_seed, tol=1e-10, maxiter=600)
            E0_odd = float(vo_vals[0])

            E0 = E0_even
            E1_true = min(E1_even, E0_odd)
            first_exc_parity = "C_odd" if E0_odd < E1_even else "C_even"
        else:
            op = LinearOperator((n_tot, n_tot), matvec=lambda x: raw_H(x.reshape((N, N, N, N, N))).ravel(), dtype=np.float64)
            vals, vecs = eigsh(op, k=1, which="SA", v0=v0_even_seed, tol=1e-10, maxiter=600)
            E0 = float(vals[0])
            E0_even, E1_even, E0_odd, E1_true, first_exc_parity = E0, None, None, None, None
            psi0 = vecs[:, 0].reshape((N, N, N, N, N))

        prob = psi0 * psi0
        exp_nc2 = float(np.sum(prob * nc2))
        exp_nc4 = float(np.sum(prob * nc4))
        exp_vm = float(np.sum(prob * V_maxw))
        p2_weight = float((exp_nc4 - exp_nc2) / 12.0)
        rows.append(
            {
                "rho": float(rho),
                "E0_even": E0_even,
                "E1_even": E1_even,
                "E0_odd": E0_odd,
                "E1_true": E1_true,
                "true_gap": float(E1_true - E0) if E1_true is not None else None,
                "even_gap": float(E1_even - E0_even) if E1_even is not None else None,
                "odd_tunnel_gap": float(E0_odd - E0_even) if E0_odd is not None else None,
                "first_exc_parity": first_exc_parity,
                "exp_nc2": exp_nc2,
                "exp_nc4": exp_nc4,
                "P2_double_occ": p2_weight,
                "exp_V_maxw": exp_vm,
                "mean_cos_plaq": float(1.0 - exp_vm / (6.0 * beta)),
            }
        )
    return {
        "N": N,
        "dim": n_tot,
        "beta": beta,
        "u4": u4,
        "bianchi_err": bianchi_err,
        "nc_int_err": nc_int_err,
        "octahedron_eigs": eigs_full,
        "rows": rows,
    }


def trigger_two_face_floor(J: float, r_pos: float = 0.5, tf: float = 0.1996, b: float = 1.0, smax: float = 0.8) -> float:
    """Two-kink Trigger local-density tension floor (requires both conversion fields completing
    their [-1, 1] kink transitions for the sqrt(B^2 + (2*tf)^2) branch)."""
    t_g = 0.75 * b * tf
    zexp = 4.0 * math.sqrt(2.0 * t_g) / math.pi

    def hinge(s: float) -> float:
        return min(s, r_pos) * (1.0 - max(s, r_pos))

    def val(s: float) -> float:
        term = hinge(s) * J / (s * (1.0 - s)) if 0.0 < s < 1.0 else J * ((1.0 - r_pos) if s == 0.0 else r_pos)
        return math.sqrt(2.0 * t_g / (b * b) + term)

    A = zexp * quad(val, 0.0, smax, points=[min(r_pos, smax)], epsabs=1e-11)[0]
    B = zexp * math.sqrt(max(J, 0.0)) * quad(
        lambda s: math.sqrt(hinge(s) / (s * (1.0 - s))), 0.0, smax, points=[min(r_pos, smax)], epsabs=1e-11
    )[0]
    return float(max(A, math.hypot(B, 2.0 * tf)))


def envelope_two_face_floor(
    s_nodes: np.ndarray, vc_nodes: np.ndarray, tf: float = 0.1996, b: float = 1.0, smax: float = 0.8
) -> float:
    """Two-kink Trigger coarea lower bound using the piecewise-linear concave lower envelope
    interpolating fixed-grid ground energies (s_k, V_c(s_k))."""
    t_g = 0.75 * b * tf
    zexp = 4.0 * math.sqrt(2.0 * t_g) / math.pi

    def vc_env(s: float) -> float:
        return max(0.0, float(np.interp(s, s_nodes, vc_nodes)))

    def val_full(s: float) -> float:
        term = vc_env(s) / (s * (1.0 - s)) if 1e-12 < s < 1.0 - 1e-12 else 0.0
        return math.sqrt(2.0 * t_g / (b * b) + term)

    def val_chord(s: float) -> float:
        return math.sqrt(vc_env(s) / (s * (1.0 - s))) if 1e-12 < s < 1.0 - 1e-12 else 0.0

    pts = [float(x) for x in s_nodes if 0.0 < x < smax]
    A = zexp * quad(val_full, 0.0, smax, points=pts, epsabs=1e-10, limit=200)[0]
    B = zexp * quad(val_chord, 0.0, smax, points=pts, epsabs=1e-10, limit=200)[0]
    return float(max(A, math.hypot(B, 2.0 * tf)))


def run_g2() -> dict[str, Any]:
    beta = 1.6
    # 1. u4 = 0 unstabilized control (including rho = -3.5 to check intermediate region between -4 and -3)
    scan_u4_0 = solve_3cube_ed_scan(7, beta, [-6.0, -4.0, -3.5, -3.0, -2.0, 0.0], u4=0.0, resolve_parity=True)
    # 2. u4 = 2.0 parity-resolved |n_c| = 1 transition scan (N = 7, N = 9 production, and N = 11 across detuning windows)
    rhos_9 = [-6.0, -5.75, -5.5, -5.325, -5.3, -5.25, -5.1, -4.9, -4.5, -4.0, -2.0]
    rhos_11 = [-6.0, -5.75, -5.5, -5.325, -5.3, -5.1, -4.9]
    scan_u4_2_n7 = solve_3cube_ed_scan(7, beta, [-6.0, -5.3, -4.0, -2.0], u4=2.0, resolve_parity=True)
    scan_u4_2_n9 = solve_3cube_ed_scan(9, beta, rhos_9, u4=2.0, resolve_parity=True)
    scan_u4_2_n11 = solve_3cube_ed_scan(11, beta, rhos_11, u4=2.0, resolve_parity=False)

    # Centered-FD Hellmann-Feynman consistency test at rho = -5.30 (N = 7)
    hf_eps = 1e-3
    hf_scan = solve_3cube_ed_scan(7, beta, [-5.30 - hf_eps, -5.30, -5.30 + hf_eps], u4=2.0, resolve_parity=False)["rows"]
    hf_fd = (hf_scan[2]["E0_even"] - hf_scan[0]["E0_even"]) / (2.0 * hf_eps)
    hf_err = abs(hf_fd - hf_scan[1]["exp_nc2"])

    # Verify variational min-max consistency across ALL adjacent rho pairs in N = 9 parity-resolved spectrum!
    # Since H(rho2) - H(rho1) = (rho2 - rho1) n_c^2 <= (rho2 - rho1) * 4 on all of T^5 (and for C-odd/C-even
    # trial subspaces using E1_true(r1) + (r2 - r1) * 4 >= E1_true(r2), and tighter using |n_c|<=1 + 3 P_2),
    # check that E1_true is monotonically non-decreasing with rho and satisfies strict variational step bounds!
    n9_rows = scan_u4_2_n9["rows"]
    minmax_violations = []
    for i in range(len(n9_rows) - 1):
        r1, r2 = n9_rows[i], n9_rows[i + 1]
        dr = r2["rho"] - r1["rho"]
        # Exact operator upper bound: H(r2) <= H(r1) + 4*dr (since n_c^2 <= 4 everywhere on T^5)
        # Plus tighter variational check on the C-odd ground state: E0_odd(r2) - E0_odd(r1) <= 4*dr,
        # and at r1 = -6.0 -> r2 = -5.75 check E1_true(-5.75) <= 5.07294 (Codex's exact analytic min-max bound!)
        if r2["E1_true"] < r1["E1_true"] - 1e-9 or r2["E1_true"] > r1["E1_true"] + 4.0 * dr + 1e-9:
            minmax_violations.append((r1["rho"], r2["rho"], r1["E1_true"], r2["E1_true"]))
    e1_m575_val = [r["E1_true"] for r in n9_rows if r["rho"] == -5.75][0]

    # Grid convergence N=7 -> N=9 -> N=11
    n7_map = {r["rho"]: r for r in scan_u4_2_n7["rows"]}
    n9_map = {r["rho"]: r for r in n9_rows}
    n11_map = {r["rho"]: r for r in scan_u4_2_n11["rows"]}
    conv_diffs: dict[str, Any] = {}
    for rv in (-6.0, -5.75, -5.5, -5.3, -5.1, -4.9, -4.0, -2.0):
        entry: dict[str, Any] = {}
        if rv in n7_map:
            entry["dE0_7_to_9"] = abs(n9_map[rv]["E0_even"] - n7_map[rv]["E0_even"])
            entry["d_nc2_7_to_9"] = abs(n9_map[rv]["exp_nc2"] - n7_map[rv]["exp_nc2"])
        if rv in n11_map:
            entry["E0_11"] = n11_map[rv]["E0_even"]
            entry["nc2_11"] = n11_map[rv]["exp_nc2"]
            entry["dE0_9_to_11"] = abs(n11_map[rv]["E0_even"] - n9_map[rv]["E0_even"])
            entry["d_nc2_9_to_11"] = abs(n11_map[rv]["exp_nc2"] - n9_map[rv]["exp_nc2"])
        conv_diffs[str(rv)] = entry

    # Evaluate piecewise-linear concave lower envelope across 4 detuning windows at N = 9
    # AND check N = 11 envelope on tight_lambda_0p85 and ultra_near_critical_lambda_0p40!
    windows = [
        ("broad_lambda_4p0", -6.0, -2.0),
        ("medium_lambda_1p5", -6.0, -4.5),
        ("tight_lambda_0p85", -5.75, -4.9),
        ("ultra_near_critical_lambda_0p40", -5.5, -5.1),
    ]
    window_summary = []
    for wname, r_ext, r_core in windows:
        lam = r_core - r_ext
        E_ext = n9_map[r_ext]["E0_even"]
        E_core = n9_map[r_core]["E0_even"]
        sub_rhos = [r for r in rhos_9 if r_ext - 1e-12 <= r <= r_core + 1e-12]
        s_nodes = np.array([(r - r_ext) / lam for r in sub_rhos], dtype=float)
        vc_nodes = np.array(
            [n9_map[r]["E0_even"] - (1.0 - s) * E_ext - s * E_core for r, s in zip(sub_rhos, s_nodes)], dtype=float
        )
        peak_i = int(np.argmax(vc_nodes))
        d_nc2 = float(n9_map[r_ext]["exp_nc2"] - n9_map[r_core]["exp_nc2"])
        J_cube = lam * d_nc2
        T_env_1cube = envelope_two_face_floor(s_nodes, vc_nodes, smax=0.8)
        T_env_4cubes = envelope_two_face_floor(s_nodes, 4.0 * vc_nodes, smax=0.8)

        # N=11 envelope cross-check where all endpoints are in rhos_11
        n11_check = None
        if r_ext in n11_map and r_core in n11_map:
            sub11 = [r for r in rhos_11 if r_ext - 1e-12 <= r <= r_core + 1e-12]
            s11 = np.array([(r - r_ext) / lam for r in sub11], dtype=float)
            vc11 = np.array(
                [n11_map[r]["E0_even"] - (1.0 - s) * n11_map[r_ext]["E0_even"] - s * n11_map[r_core]["E0_even"] for r, s in zip(sub11, s11)],
                dtype=float,
            )
            n11_check = {
                "mode": "even_seeded_resolve_parity_False_ground_crosscheck",
                "n_nodes_11": len(sub11),
                "Vc_peak_per_cube_11": float(np.max(vc11)),
                "env_T_floor_1cube_11": envelope_two_face_floor(s11, vc11, smax=0.8),
                "env_T_floor_4cubes_indep_11": envelope_two_face_floor(s11, 4.0 * vc11, smax=0.8),
            }

        window_summary.append(
            {
                "window": wname,
                "rho_ext": r_ext,
                "rho_core": r_core,
                "lambda": lam,
                "n_sampled_nodes": len(sub_rhos),
                "nc2_ext": n9_map[r_ext]["exp_nc2"],
                "nc2_core": n9_map[r_core]["exp_nc2"],
                "mean_cos_ext": n9_map[r_ext]["mean_cos_plaq"],
                "mean_cos_core": n9_map[r_core]["mean_cos_plaq"],
                "Vc_peak_per_cube": float(vc_nodes[peak_i]),
                "Vc_peak_s": float(s_nodes[peak_i]),
                "Vc_peak_4cubes_indep": float(4.0 * vc_nodes[peak_i]),
                "slope_diff_J_1cube": J_cube,
                "slope_diff_J_4cubes_indep": 4.0 * J_cube,
                "env_T_floor_1cube_smax0p8": T_env_1cube,
                "env_T_floor_4cubes_indep_smax0p8": T_env_4cubes,
                "n11_envelope_crosscheck": n11_check,
            }
        )

    u4_0_m4 = [r for r in scan_u4_0["rows"] if r["rho"] == -4.0][0]
    w_broad = window_summary[0]
    w_tight = window_summary[2]
    w_ultra = window_summary[3]

    checks = {
        "cube_bianchi_and_nc_exact": (
            scan_u4_2_n9["bianchi_err"] < 1e-14
            and scan_u4_2_n9["nc_int_err"] < 1e-14
            and scan_u4_2_n9["octahedron_eigs"] == [0.0, 4.0, 4.0, 4.0, 6.0, 6.0]
        ),
        "hellmann_feynman_consistent": hf_err < 1e-6,
        "parity_resolved_spectrum_satisfies_minmax": (
            len(minmax_violations) == 0 and e1_m575_val < 5.0729
        ),
        "grid_N9_to_N11_checked_across_window": (
            conv_diffs["-6.0"]["dE0_9_to_11"] < 0.012
            and conv_diffs["-5.3"]["dE0_9_to_11"] < 0.005
            and conv_diffs["-5.3"]["d_nc2_9_to_11"] < 0.015
        ),
        "u4_zero_strong_double_occ_at_m4": u4_0_m4["P2_double_occ"] > 0.85,
        "u4_2_suppresses_P2_in_nc1_regime": (
            0.85 < n9_map[-6.0]["exp_nc2"] < 0.95
            and n9_map[-6.0]["P2_double_occ"] < 1e-4
            and n9_map[-6.0]["mean_cos_plaq"] < 0.40
            and n9_map[-2.0]["mean_cos_plaq"] > 0.70
        ),
        "concavity_positive_all_windows": all(w["Vc_peak_per_cube"] > 0.0 for w in window_summary),
        "broad_and_tight_exceed_0p738_while_ultra_leaves_open": (
            w_broad["env_T_floor_1cube_smax0p8"] > 0.738
            and w_broad["env_T_floor_4cubes_indep_smax0p8"] > 1.4
            and w_tight["env_T_floor_4cubes_indep_smax0p8"] > 0.738
            and w_tight["n11_envelope_crosscheck"]["env_T_floor_4cubes_indep_11"] > 0.738
            and w_ultra["env_T_floor_4cubes_indep_smax0p8"] < 0.738
        ),
    }

    return {
        "scan_u4_0_N7": scan_u4_0,
        "scan_u4_2_N9": scan_u4_2_n9,
        "grid_convergence_N7_N9_N11": conv_diffs,
        "hellmann_feynman_check": {"rho": -5.30, "fd_dE_drho": hf_fd, "exp_nc2": hf_scan[1]["exp_nc2"], "abs_err": hf_err},
        "minmax_check_E1_m5p75": e1_m575_val,
        "minmax_violations": minmax_violations,
        "detuning_windows_N9_u4_2": window_summary,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Parity-resolved (C-even and C-odd) 5D FFT-collocation Lanczos ED of an isolated compact-angle "
            "3-cube at beta_* = 1.6 shows: (1) u_4 = 0 passes through a narrow |n_c| = 1-dominated sliver "
            "near rho = -3.5 (<n_c^2> = 0.681, P_2 = 0.0105) before strong double occupancy at rho = -4.0 "
            "(P_2 = 0.903), whereas u_4 = 2.0 suppresses P_2 to 2.4e-6 at rho = -6 and crosses smoothly into "
            "|n_c| = 1 near rho_* ~ -5.37 (resolving both C-odd tunneling and C-even avoided-crossing "
            "gaps consistently with variational min-max bounds); (2) under the two-kink Trigger local-density "
            "coarea lower bound, broad lambda = 4.0 exceeds 0.738 even on 1 cube (0.8099, 1.10x) and reaches "
            "1.4647 (1.98x) under an uncoupled 4-cube/site comparator; medium lambda = 1.5 (1.0736) and tight "
            "lambda = 0.85 (0.7623 at N=9, 0.7570 at even-seeded N=11) also exceed 0.738 under 4-cube "
            "scaling, while lambda = 0.40 yields a lower bound of 0.5055 at N=9 (0.4979 at even-seeded N=11), "
            "leaving feasibility OPEN (not certified). Note: N=11 cross-checks use resolve_parity=False with a "
            "C-even seed (checking ground-energy convergence rather than independently resolving C-odd excitation "
            "ordering at N=11), FFT collocation of discontinuous n_c converges algebraically (not a variational "
            "continuum enclosure), and an isolated-cube 4x comparator omits shared plaquettes and 4D closed-string "
            "thermodynamics."
        ),
    }


# =============================================================================
# Part 3 (G3): Dual London 5D Tensor-Pole, False-Photon Control & Trigger Gates
# =============================================================================

def dual_green(p: float, mi: float, me: float, ys: list[float], T: bool = False, Y: float | None = None, H: float = 8.0) -> np.ndarray:
    if T and mi == 0.0:
        return np.zeros((len(ys), len(ys)))
    q = math.hypot(p, mi)
    qe = math.hypot(p, me)
    a = 1.0 / (mi ** 2 if T else q * q)
    if Y is None:
        Y = qe / (me * me) if T else 1.0 / qe

    def y_fn(t: np.ndarray) -> np.ndarray:
        return np.cosh(q * t) + Y * np.sinh(q * t) / (a * q)

    w = (a * q + (Y * Y) / (a * q)) * math.sinh(q * H) + 2.0 * Y * math.cosh(q * H)
    x = np.array(ys)
    return y_fn(0.5 * H + np.minimum.outer(x, x)) * y_fn(0.5 * H - np.maximum.outer(x, x)) / w


def dual_smooth_Y(me: float, p: float = 0.0, ell: float = 1.0, pad: float = 24.0):
    def eq(x: float, Q: np.ndarray) -> np.ndarray:
        s = math.tanh(x / ell) ** 2 if ell > 0.0 else 1.0
        return np.array([-(me * me * s * s + p * p) * Q[1], -Q[0]])

    q = math.hypot(me, p)
    sol = solve_ivp(eq, [pad, 0.0], [1.0, 1.0 / q], rtol=1e-12, atol=1e-14, dense_output=True)
    A0, F0 = float(sol.y[0, -1]), float(sol.y[1, -1])
    return F0 / A0, lambda x: float(sol.sol(x)[0] / A0)


def run_g3() -> dict[str, Any]:
    H = 8.0
    b = 1.0
    ys = [-0.5 * H, 0.0, 0.5 * H]

    elec_gaps = {}
    for me in (0.25, 0.5, 1.0):
        k_gap = float(
            brentq(lambda x: x * math.tan(0.5 * x * H) - math.sqrt(max(me * me - x * x, 0.0)), 0.0, min(me, math.pi / H * (1.0 - 1e-10)))
        )
        elec_gaps[str(me)] = k_gap

    sharp_channel = {}
    for mi in (0.0, 0.001, 0.01):
        me = 1.0
        p_rows = []
        for p in (1e-2, 1e-3, 1e-4, 1e-5):
            L = dual_green(p, mi, me, ys, T=False)
            T = dual_green(p, mi, me, ys, T=True)
            diff = float(L[1, 1] - T[1, 1])
            pred = float((p * p) / (p * p + (mi ** 2) * (1.0 + 2.0 / (me * H))) / (H + 2.0 / me))
            p_rows.append({"p": p, "L": float(L[1, 1]), "T": float(T[1, 1]), "L_minus_T": diff, "small_mass_pred": pred})
        touch_zero = float(np.max(np.abs(dual_green(0.0, mi, me, ys, False) - dual_green(0.0, mi, me, ys, True)))) if mi > 0.0 else None
        sharp_channel[str(mi)] = {"rows": p_rows, "p0_L_minus_T_max": touch_zero}

    unif_errs = []
    for p in (1.0, 0.1, 1e-4):
        m_u = 0.4
        l_u = dual_green(p, m_u, m_u, ys, False)[1, 1]
        t_u = dual_green(p, m_u, m_u, ys, True)[1, 1]
        unif_errs.append(float(abs((l_u - t_u) - p * p / (2.0 * math.hypot(p, m_u)))))

    k20 = 4.0 * np.sin(np.pi * (np.arange(20) + 0.5) / 20.0) ** 2
    w0_20 = np.sqrt(np.add.outer(np.add.outer(k20, k20), np.add.outer(k20, k20)).ravel())
    k12 = 4.0 * np.sin(np.pi * (np.arange(12) + 0.5) / 12.0) ** 2
    w0_12 = np.sqrt(np.add.outer(np.add.outer(k12, k12), np.add.outer(k12, k12)).ravel())

    def ext_coeff(me: float, tf_val: float, w0: np.ndarray) -> float:
        gap = 3.0 * float(np.mean((me * me) / (np.sqrt(w0 * w0 + me * me) + w0)))
        a1 = 3.0 * float(np.mean((me * me) / np.sqrt(w0 * w0 + me * me)))
        return 1.5 * tf_val / b + (math.pi ** 2 / 16.0) * (gap - 4.0 * a1 + s21a.PI_LOAD)

    smooth_rows = []
    for me in (0.25, 0.5, 1.0):
        Y0, A_fn = dual_smooth_Y(me, p=0.0, ell=b, pad=24.0)
        Y_pad18, _ = dual_smooth_Y(me, p=0.0, ell=b, pad=18.0)
        int_A = float(quad(A_fn, 0.0, 24.0, epsabs=1e-11)[0] + A_fn(24.0) / me)
        R0 = 1.0 / (H + 2.0 * Y0)
        Yp6, _ = dual_smooth_Y(me, p=1e-6, ell=b, pad=24.0)
        M6 = dual_green(1e-6, 0.0, me, ys, T=False, Y=Yp6)
        eigs6 = [float(v) for v in la.eigvalsh(M6)]
        gap20 = 3.0 * float(np.mean((me * me) / (np.sqrt(w0_20 * w0_20 + me * me) + w0_20)))
        smooth_rows.append(
            {
                "me": me,
                "Y0": Y0,
                "int_A_minus_Y0": abs(int_A - Y0),
                "pad18_drift": abs(Y_pad18 - Y0),
                "R_over_e5sq": R0,
                "core_share": H / (H + 2.0 * Y0),
                "A_at_4": A_fn(4.0),
                "p1e6_max_entrywise_diff_from_R11T": float(np.max(np.abs(M6 - R0))),
                "p1e6_eigs": eigs6,
                "six_band_delta_e_L20": gap20,
                "six_band_ext_coeff_high_tf": ext_coeff(me, 0.1996036, w0_20),
            }
        )

    spinodal = {}
    for label, tf_val in (("high_tf", 0.1996036), ("low_tf", 0.04395215)):
        m20 = float(brentq(lambda m: ext_coeff(m, tf_val, w0_20), 0.01, 1.0))
        m12 = float(brentq(lambda m: ext_coeff(m, tf_val, w0_12), 0.01, 1.0))
        spinodal[label] = {"tf": tf_val, "me_spinodal_L20": m20, "me_spinodal_L12": m12, "L12_vs_L20_diff": abs(m20 - m12)}

    trigger_caps = {}
    for r_pos in (0.25, 0.5, 0.75):
        ent = -r_pos * math.log(r_pos) - (1.0 - r_pos) * math.log(1.0 - r_pos)
        j08 = float(brentq(lambda J: trigger_two_face_floor(J, r_pos, smax=0.8) - 0.738, 0.0, 10.0))
        j10 = float(brentq(lambda J: trigger_two_face_floor(J, r_pos, smax=1.0) - 0.738, 0.0, 10.0))
        trigger_caps[str(r_pos)] = {"entropy": ent, "J_crit_two_kink_smax_0p8": j08, "J_crit_two_kink_smax_1p0": j10}

    checks = {
        "electric_higgs_gapped": abs(elec_gaps["1.0"] - 0.313088) < 1e-5,
        "dual_sharp_massless_pole_verified": abs(sharp_channel["0.0"]["rows"][-1]["L_minus_T"] - 0.1) < 1e-6,
        "tiny_core_mass_kills_false_plateau": (
            sharp_channel["0.001"]["rows"][0]["L_minus_T"] > 0.098
            and sharp_channel["0.001"]["rows"][-1]["L_minus_T"] < 1e-5
            and sharp_channel["0.001"]["p0_L_minus_T_max"] < 1e-14
        ),
        "uniform_identity_verified": max(unif_errs) < 1e-14,
        "smooth_limiting_rank1_and_riccati_verified": all(
            r["int_A_minus_Y0"] < 1e-10 and r["p1e6_max_entrywise_diff_from_R11T"] < 3e-12 and abs(r["p1e6_eigs"][1]) < 5e-12
            for r in smooth_rows
        ),
        "six_band_spinodal_converged": (
            abs(spinodal["high_tf"]["me_spinodal_L20"] - 0.35184) < 1e-4
            and spinodal["high_tf"]["L12_vs_L20_diff"] < 1e-5
            and abs(spinodal["low_tf"]["me_spinodal_L20"] - 0.16449) < 1e-4
        ),
        "trigger_two_kink_caps_verified": (
            abs(trigger_caps["0.5"]["J_crit_two_kink_smax_0p8"] - 1.72111) < 1e-4
            and abs(trigger_caps["0.5"]["J_crit_two_kink_smax_1p0"] - 1.15664) < 1e-4
        ),
    }

    return {
        "electric_higgs_must_fail_gaps": elec_gaps,
        "sharp_dual_channel": sharp_channel,
        "uniform_identity_max_err": max(unif_errs),
        "smooth_dual_profiles": smooth_rows,
        "six_band_local_spinodal": spinodal,
        "trigger_two_kink_jump_caps": trigger_caps,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Verifies the 5D Dual London massless tensor pole G_L - G_T -> 1/(H + 2 Y(0)) (limiting "
            "rank-1 residue as p -> 0; entrywise residual <= 2.5e-12 and 2nd eig ~ 4.0e-12 at p = 1e-6), "
            "false-photon collapse for any nonzero core mass m_i = 0.001, electric Higgs gap k = 0.3131, "
            "6-band local spinodal, and two-kink Trigger concavity jump caps (1.7211 at s_max = 0.8, "
            "1.1566 at s_max = 1.0, requiring both conversion fields to complete their [-1, 1] transitions)."
        ),
    }


# =============================================================================
# Part 4 (G4): Global Bulk Stability & Relaxed Mobile Dual-London Comparator
# =============================================================================

def run_g4() -> dict[str, Any]:
    """Continuous global bulk stability & self-consistent mobile wall relaxation for the
    conversion doublet + Relay + 6-band local Dual-London diagnostic comparator."""
    b = 1.0
    tf = 0.1996036
    t_grad = 0.75 * b * tf
    Pi = s21a.PI_LOAD

    L_bz = 20
    k1 = 4.0 * np.sin(np.pi * (np.arange(L_bz) + 0.5) / L_bz) ** 2
    w0 = np.sqrt(np.add.outer(np.add.outer(k1, k1), np.add.outer(k1, k1)).ravel())

    def E_exact_r(r: float) -> float:
        return 3.0 * float(np.mean(r / (np.sqrt(w0 * w0 + r) + w0)))

    def dE_exact_r(r: float) -> float:
        return 1.5 * float(np.mean(1.0 / np.sqrt(w0 * w0 + r)))

    def d2E_exact_r(r: float) -> float:
        return -0.75 * float(np.mean(1.0 / ((w0 * w0 + r) ** 1.5)))

    r_grid = np.linspace(0.0, 1.05, 1051)
    E_vals = np.array([E_exact_r(float(rv)) for rv in r_grid])
    # C^2 cubic spline approximating the smooth function E(r) on [0, 1.05]
    E_spl = CubicSpline(r_grid, E_vals, bc_type="not-a-knot")
    dE_spl = E_spl.derivative(1)
    d2E_spl = E_spl.derivative(2)

    # Check spline max error over 50 points for E, dE/dr, AND d2E/dr2!
    r_test = np.linspace(0.002, 1.0, 50)
    spl_err_E = float(max(abs(float(E_spl(rv)) - E_exact_r(float(rv))) for rv in r_test))
    spl_err_d1 = float(max(abs(float(dE_spl(rv)) - dE_exact_r(float(rv))) for rv in r_test))
    spl_err_d2 = float(max(abs(float(d2E_spl(rv)) - d2E_exact_r(float(rv))) for rv in r_test))

    def ext_coeff_exact(me: float) -> float:
        r = me * me
        return 1.5 * tf / b + (math.pi ** 2 / 16.0) * (E_exact_r(r) - 8.0 * r * dE_exact_r(r) + Pi)

    # 1. Numerical 1-wall minimization & 6-start 2D search for competing-minimum coexistence estimate
    def V_bulk_2d(phiL: float, phiR: float, me: float) -> float:
        de1 = float(E_spl(me * me))
        s = 0.5 * (1.0 - math.sin(0.5 * math.pi * phiL) * math.sin(0.5 * math.pi * phiR))
        f = max(0.0, 1.0 - 2.0 * s) ** 2
        return (
            (t_grad / (2.0 * b * b)) * ((1.0 - phiL * phiL) ** 2 + (1.0 - phiR * phiR) ** 2)
            + Pi * s
            + float(E_spl((me * f) ** 2))
            - (1.0 - s) * de1
        )

    def min_1wall_continuous(me: float) -> tuple[float, float, float]:
        # Search interior competing dip in phi_R in [0.0, 0.96] (strictly away from phi_R = 1 exterior)
        res = minimize_scalar(lambda p: V_bulk_2d(1.0, p, me), bounds=(0.0, 0.96), method="bounded", options={"xatol": 1e-12})
        p_opt = float(res.x)
        s_opt = 0.5 * (1.0 - math.sin(0.5 * math.pi * p_opt))
        return float(res.fun), p_opt, s_opt

    me_coex_est = float(brentq(lambda m: min_1wall_continuous(m)[0], 0.30, 0.35, xtol=1e-11))
    _, phiR_onset, s_onset = min_1wall_continuous(me_coex_est)

    # 6-start continuous 2D search on [-1, 1]^2 (corroborating 1-wall coexistence estimate)
    bulk_scan = []
    seeds_2d = [(1.0, 0.72), (1.0, 0.5), (0.7, 0.7), (0.5, 0.5), (-1.0, -0.72), (0.8, 0.9)]
    for me in (0.25, 0.30, 0.33, me_coex_est, 0.34, 0.35184, 0.50):
        best_V, best_xy = 0.0, (1.0, 1.0)
        best_int = None
        for sx, sy in seeds_2d:
            res2 = minimize(
                lambda xy: V_bulk_2d(float(xy[0]), float(xy[1]), me),
                x0=np.array([sx, sy]),
                bounds=[(-1.0, 1.0), (-1.0, 1.0)],
                method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-12},
            )
            f_val = float(res2.fun)
            xy_val = (float(res2.x[0]), float(res2.x[1]))
            s_val = 0.5 * (1.0 - math.sin(0.5 * math.pi * xy_val[0]) * math.sin(0.5 * math.pi * xy_val[1]))
            if f_val < best_V:
                best_V = f_val
                best_xy = xy_val
            if s_val > 1e-4 and (best_int is None or f_val < best_int["V"]):
                best_int = {"V": f_val, "s": s_val, "phiL": xy_val[0], "phiR": xy_val[1]}
        s_best = 0.5 * (1.0 - math.sin(0.5 * math.pi * best_xy[0]) * math.sin(0.5 * math.pi * best_xy[1]))
        v1_w, p1_w, s1_w = min_1wall_continuous(me)
        bulk_scan.append(
            {
                "me": float(me),
                "min_V_2d_sampled": best_V,
                "argmin_s": s_best,
                "argmin_phiL": best_xy[0],
                "argmin_phiR": best_xy[1],
                "competing_interior_min_2d": best_int,
                "min_1wall_bounded": {"V": v1_w, "phiR": p1_w, "s": s1_w},
                "exterior_lowest_among_sampled_2d_starts": bool(best_V >= -1e-12),
            }
        )

    # 2. Self-consistent coupled mobile wall relaxation (conversion + Relay + 6-band comparator)
    def solve_dual_wall(me: float, a: float, offset: float = 0.0, X: float = 24.0, fd_check: bool = False) -> dict[str, Any]:
        de1 = float(E_spl(me * me)) if me > 0.0 else 0.0
        u = np.arange(-int(X / a), int(X / a) + 1) * a + offset * a
        N = len(u)
        n_int = N - 2
        ii = np.arange(N)
        c = np.array([np.tanh((u + 4.0) / b), np.tanh((u - 4.0) / b), np.zeros_like(u)])
        c[:, 0] = [-1.0, -1.0, s21a.V_REL]
        c[:, -1] = [1.0, 1.0, -s21a.V_REL]
        c[2, 1:-1] = -s21a.V_REL * 0.5 * np.sum(np.sin(c[:2, 1:-1] * (0.5 * math.pi)), axis=0)
        free = np.arange(3 * N).reshape(3, -1)[:, 1:-1].ravel()
        mass = a * np.repeat([t_grad, t_grad, 1.0], n_int)
        im = mass ** -0.5

        def vac_012(s_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            if me == 0.0:
                z = np.zeros_like(s_arr)
                return z, z, z
            V = -(1.0 - s_arr) * de1
            dV = np.full_like(s_arr, de1)
            d2V = np.zeros_like(s_arr)
            mask = s_arr < 0.5
            if np.any(mask):
                u_s = 1.0 - 2.0 * s_arr[mask]
                f = u_s * u_s
                r = (me * f) ** 2
                dr_ds = -8.0 * (me * me) * (u_s ** 3)
                d2r_ds2 = 48.0 * (me * me) * (u_s ** 2)
                e_r = E_spl(r)
                de_r = dE_spl(r)
                d2e_r = d2E_spl(r)
                V[mask] += e_r
                dV[mask] += de_r * dr_ds
                d2V[mask] += d2e_r * (dr_ds ** 2) + de_r * d2r_ds2
            return V, dV, d2V

        def calc(c_arr: np.ndarray):
            h = c_arr[:2]
            gr = np.array([t_grad, t_grad, 1.0])
            y = np.sin(h * (0.5 * math.pi))
            dy = np.cos(h * (0.5 * math.pi)) * (0.5 * math.pi)
            ddy = -y * ((0.5 * math.pi) ** 2)
            sig = -0.5 * np.sum(y, axis=0)
            occ = 0.5 * (1.0 - y[0] * y[1])
            V_vac, dV_vac, d2V_vac = vac_012(occ)
            J = c_arr[2] - s21a.V_REL * sig
            k_v = c_arr[:, 1:] - c_arr[:, :-1]
            E = (
                0.5 * float(gr @ np.sum(k_v * k_v, axis=1)) / a
                + a * (
                    0.5 * t_grad / (b * b) * float(np.sum((h * h - 1.0) ** 2))
                    + 0.5 * (s21a.MU_REL ** 2) * float(J @ J)
                    + Pi * float(np.sum(occ))
                    + float(np.sum(V_vac))
                )
            )
            g = np.zeros_like(c_arr)
            g[:, :-1] -= gr[:, None] * k_v / a
            g[:, 1:] += gr[:, None] * k_v / a
            gg = np.r_[0.5 * s21a.V_REL * dy, np.ones((1, N))]
            width = np.r_[-0.5 * y[::-1] * dy, np.zeros((1, N))]
            eff_pi = Pi + dV_vac
            g += a * ((s21a.MU_REL ** 2) * J * gg + eff_pi * width)
            g[:2] += a * (2.0 * t_grad / (b * b)) * h * (h * h - 1.0)
            H = np.zeros((3 * N, 3 * N))
            for j in range(3):
                r_i = j * N + ii[:-1]
                w_k = gr[j] / a
                H[r_i, r_i] += w_k
                H[r_i + 1, r_i + 1] += w_k
                H[r_i, r_i + 1] -= w_k
                H[r_i + 1, r_i] -= w_k
                for l_i in range(3):
                    H[j * N + ii, l_i * N + ii] += a * (s21a.MU_REL ** 2) * gg[j] * gg[l_i]
                    if j < 2 and l_i < 2:
                        H[j * N + ii, l_i * N + ii] += a * d2V_vac * width[j] * width[l_i]
                if j < 2:
                    H[j * N + ii, j * N + ii] += a * (
                        2.0 * t_grad / (b * b) * (3.0 * h[j] ** 2 - 1.0)
                        + ddy[j] * ((s21a.MU_REL ** 2) * J * 0.5 * s21a.V_REL - 0.5 * eff_pi * y[1 - j])
                    )
                    H[j * N + ii, (1 - j) * N + ii] -= 0.5 * a * eff_pi * dy[0] * dy[1]
            return E, g.ravel()[free], H[np.ix_(free, free)], a * width.ravel()[free], float(a * np.sum(occ)), occ

        fd_errs = None
        if fd_check:
            rng = np.random.default_rng(771)
            q_v = rng.normal(size=len(free))
            q_v /= la.norm(q_v)
            c_p, c_m = c.copy(), c.copy()
            c_p.flat[free] += 1e-5 * q_v
            c_m.flat[free] -= 1e-5 * q_v
            _, g0, H0, _, _, _ = calc(c)
            e1, g1, _, _, _, _ = calc(c_p)
            e2, g2, _, _, _, _ = calc(c_m)
            fd_errs = {
                "dE_err": float(abs((e1 - e2) / 2e-5 - float(g0 @ q_v))),
                "dH_err": float(la.norm((g1 - g2) / 2e-5 - H0 @ q_v)),
            }

        def rev(z_v: np.ndarray) -> np.ndarray:
            return -z_v.reshape(3, -1)[[1, 0, 2], ::-1].ravel()

        converged = False
        for _ in range(140):
            E, g, H, d_w, W, occ = calc(c)
            if la.norm(g) < 1e-12:
                converged = True
                break
            step = la.solve(H, -g)
            if offset == 0.0:
                step = 0.5 * (step + rev(step))
            c.flat[free] += step / max(1.0, float(np.max(np.abs(step))) / 0.15)
        E, g, H, d_w, W, occ = calc(c)
        grad_norm = float(la.norm(g))
        converged = grad_norm < 1e-11
        if not converged:
            return {
                "me": me,
                "a": a,
                "offset": offset,
                "converged": False,
                "grad_norm": grad_norm,
                "note": (
                    "Attempted Newton solve did not converge; negative exterior bulk curvature "
                    "precludes a stable infinite-volume equilibrium wall connecting to exterior s = 0 "
                    "(all equilibrium wall observables withdrawn; finite-domain or unstable stationary "
                    "saddles are separate existence questions)."
                ),
            }

        ev, U = la.eigh(im[:, None] * H * im[None, :])
        wt = (d_w * im @ U) ** 2
        j_m = int(np.argmax(wt))
        Z_b = float(wt[j_m])
        mask_nz = np.abs(ev) > 1e-10
        chi = float(np.sum(wt[mask_nz] / ev[mask_nz]))
        K_fr = 1.0 / chi
        om_b = math.sqrt(max(float(ev[j_m]), 0.0))
        T_un = float(E - Pi * W)
        # Mode-0 overlap with mass-weighted centered discrete spatial shift dc/du
        dc_du = (c[:, 2:] - c[:, :-2]) / (2.0 * a)
        v_shift = (mass ** 0.5) * dc_du.ravel()
        v_shift_hat = v_shift / la.norm(v_shift)
        mode0_shift_overlap_sq = float((U[:, 0] @ v_shift_hat) ** 2)
        # Spatial character of mode 2 (inhomogeneous third wall fluctuation mode) vs homogeneous exterior thresholds
        u_int = u[1:-1]
        m2_grid = U[:, 2].reshape(3, n_int)
        m2_site_prob = np.sum(m2_grid ** 2, axis=0)
        mode2_diag = {
            "w2": float(ev[2]),
            "peak_abs_u": float(abs(u_int[int(np.argmax(m2_site_prob))])),
            "mean_abs_u": float(np.sum(np.abs(u_int) * m2_site_prob)),
            "wall_share_abs_u_le_12": float(np.sum(m2_site_prob[np.abs(u_int) <= 12.0])),
            "active_share_s_gt_0p005": float(np.sum(m2_site_prob[occ[1:-1] > 0.005])),
            "conversion_field_share": float(np.sum(m2_grid[:2, :] ** 2)),
            "rev_parity": float(U[:, 2] @ rev(U[:, 2])),
        }
        ext_conv_bulk_w2 = float(2.0 * ext_coeff_exact(me) / t_grad)
        ext_relay_bulk_w2 = float(s21a.MU_REL ** 2)
        # Profile shoulder width diagnostic: measure span where 0.02 < s < 0.25 on u >= 0
        u_pos = u[u >= 0.0]
        occ_pos = occ[u >= 0.0]
        shoulder_width = float(a * np.sum((occ_pos > 0.02) & (occ_pos < 0.25)))

        dual_photon = None
        if me > 0.0:
            m2_pos = (me * np.maximum(0.0, 1.0 - 2.0 * occ_pos) ** 2) ** 2
            below = np.where(occ_pos < 0.5)[0]
            if len(below) > 0 and below[0] > 0:
                ic = int(below[0])
                u_c = float(
                    u_pos[ic - 1] + (0.5 - occ_pos[ic - 1]) / (occ_pos[ic] - occ_pos[ic - 1]) * a
                )

                def eq_ode(x: float, Q: np.ndarray) -> np.ndarray:
                    m2 = float(np.interp(x, u_pos, m2_pos))
                    return np.array([-m2 * Q[1], -Q[0]])

                sol_dl = solve_ivp(eq_ode, [float(u_pos[-1]), u_c], [1.0, 1.0 / me], rtol=1e-11, atol=1e-13, dense_output=True)
                A0, F0 = float(sol_dl.y[0, -1]), float(sol_dl.y[1, -1])
                Y_rel = F0 / A0
                H_open = 2.0 * u_c
                R_rel = 1.0 / (H_open + 2.0 * Y_rel)
                dual_photon = {
                    "H_open": H_open,
                    "Y_rel": Y_rel,
                    "R_rel": R_rel,
                    "core_share": H_open / (H_open + 2.0 * Y_rel),
                    "A_at_uc_plus_4": float(sol_dl.sol(u_c + 4.0)[0] / A0) if u_c + 4.0 < u_pos[-1] else None,
                }

        return {
            "me": me,
            "a": a,
            "offset": offset,
            "converged": True,
            "grad_norm": grad_norm,
            "D": W,
            "shoulder_width_0p02_to_0p25": shoulder_width,
            "E": float(E),
            "T_unloaded": T_un,
            "first3_w2": [float(v) for v in ev[:3]],
            "mode0_shift_overlap_sq": mode0_shift_overlap_sq,
            "mode2_spatial_diagnostics": mode2_diag,
            "ext_conv_bulk_w2": ext_conv_bulk_w2,
            "ext_relay_bulk_w2": ext_relay_bulk_w2,
            "strictly_stable_stationarity": bool(ev[0] >= -1e-9),
            "K_over_KD": float(K_fr / s21a.K_TARGET),
            "omega_b": om_b,
            "thin_face_om_pred": math.sqrt(4.0 * s21a.K_TARGET / T_un) if T_un > 0.0 else None,
            "Z_b": Z_b,
            "chi_share": float((Z_b / float(ev[j_m])) / chi) if abs(ev[j_m]) > 1e-12 else 0.0,
            "dual_photon_on_relaxed_wall": dual_photon,
            "fd_errs": fd_errs,
        }

    wall_runs = [
        solve_dual_wall(0.0, a=0.125, offset=0.0),
        solve_dual_wall(0.25, a=0.25, offset=0.0, fd_check=True),
        solve_dual_wall(0.25, a=0.25, offset=0.5),
        solve_dual_wall(0.25, a=0.125, offset=0.0),
        solve_dual_wall(0.25, a=0.125, offset=0.5),
        solve_dual_wall(0.25, a=0.0625, offset=0.0),
        solve_dual_wall(0.25, a=0.0625, offset=0.5),
        solve_dual_wall(0.30, a=0.125, offset=0.0),
        solve_dual_wall(0.30, a=0.0625, offset=0.0),
        solve_dual_wall(0.33, a=0.125, offset=0.0),
        solve_dual_wall(0.33, a=0.0625, offset=0.0),
        solve_dual_wall(0.50, a=0.125, offset=0.0),
    ]

    r_025_025 = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.25 and r["offset"] == 0.0][0]
    r_025_025_b = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.25 and r["offset"] == 0.5][0]
    r_025_0125_s = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.125 and r["offset"] == 0.0][0]
    r_025_0125_b = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.125 and r["offset"] == 0.5][0]
    r_025_00625 = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.0625 and r["offset"] == 0.0][0]
    r_025_00625_b = [r for r in wall_runs if r["me"] == 0.25 and r["a"] == 0.0625 and r["offset"] == 0.5][0]
    r_030_00625 = [r for r in wall_runs if r["me"] == 0.30 and r["a"] == 0.0625 and r["offset"] == 0.0][0]
    r_033_00625 = [r for r in wall_runs if r["me"] == 0.33 and r["a"] == 0.0625][0]
    r_050 = [r for r in wall_runs if r["me"] == 0.50][0]

    registry_energy_splitting = {
        "a_0p25_dE": abs(r_025_025["E"] - r_025_025_b["E"]),
        "a_0p125_dE": abs(r_025_0125_s["E"] - r_025_0125_b["E"]),
        "a_0p0625_dE": abs(r_025_00625["E"] - r_025_00625_b["E"]),
        "a_0p0625_dT": abs(r_025_00625["T_unloaded"] - r_025_00625_b["T_unloaded"]),
    }

    # Explicit exterior bulk spinodal check at m_e = 0.50
    b_coex = [b_r for b_r in bulk_scan if abs(b_r["me"] - me_coex_est) < 1e-12][0]
    b_050 = [b_r for b_r in bulk_scan if abs(b_r["me"] - 0.50) < 1e-9][0]
    ext_coeff_050 = ext_coeff_exact(0.50)

    checks = {
        "spline_verified_across_50pts_0_1_2_derivs": (
            spl_err_E < 1e-12 and spl_err_d1 < 1e-9 and spl_err_d2 < 1e-6
        ),
        "fd_grad_hessian_consistent": r_025_025["fd_errs"]["dE_err"] < 1e-8 and r_025_025["fd_errs"]["dH_err"] < 1e-7,
        "numerical_competing_min_coexistence_precedes_spinodal": (
            0.325 < me_coex_est < 0.335
            and 0.02 < s_onset < 0.06
            and b_coex["competing_interior_min_2d"] is not None
            and abs(b_coex["competing_interior_min_2d"]["V"]) < 1e-10
            and 0.02 < b_coex["competing_interior_min_2d"]["s"] < 0.06
            and not [b_r for b_r in bulk_scan if abs(b_r["me"] - 0.34) < 1e-9][0]["exterior_lowest_among_sampled_2d_starts"]
        ),
        "me_0p25_site_centered_stable_mobile_comparator": (
            r_025_00625["converged"]
            and r_025_00625["strictly_stable_stationarity"]
            and 0.40 < r_025_00625["T_unloaded"] < 0.45
            and abs(r_025_00625["K_over_KD"] - 1.0) < 0.03
            and r_025_00625["chi_share"] > 0.995
            and registry_energy_splitting["a_0p0625_dE"] < 1e-6
            and r_025_0125_b["mode0_shift_overlap_sq"] > 0.99
            and r_025_00625_b["mode0_shift_overlap_sq"] > 0.99
            and r_025_00625["dual_photon_on_relaxed_wall"]["core_share"] > 0.43
        ),
        "me_0p30_site_centered_stable_mobile_comparator": (
            r_030_00625["converged"]
            and r_030_00625["strictly_stable_stationarity"]
            and 0.36 < r_030_00625["T_unloaded"] < 0.40
            and abs(r_030_00625["K_over_KD"] - 1.0) < 0.03
            and r_030_00625["dual_photon_on_relaxed_wall"]["core_share"] > 0.45
        ),
        "me_0p33_near_coexistence_soft_third_wall_mode_and_broadening": (
            r_033_00625["converged"]
            and r_033_00625["first3_w2"][2] < 0.05
            and r_033_00625["ext_conv_bulk_w2"] > 0.45
            and r_033_00625["mode2_spatial_diagnostics"]["conversion_field_share"] > 0.90
            and r_033_00625["mode2_spatial_diagnostics"]["active_share_s_gt_0p005"] > 0.60
            and r_033_00625["D"] > 9.0
            and r_033_00625["shoulder_width_0p02_to_0p25"] > 1.5 * r_025_00625["shoulder_width_0p02_to_0p25"]
        ),
        "me_0p50_must_fail_bulk_spinodal_instability": (
            ext_coeff_050 < -0.25
            and b_050["min_V_2d_sampled"] < -0.04
            and not r_050["converged"]
        ),
    }

    return {
        "spline_max_errs_50pts_vs_L20": {"E": spl_err_E, "dE_dr": spl_err_d1, "d2E_dr2": spl_err_d2},
        "numerical_competing_min_coexistence_estimate": {
            "me_coex_1wall_estimate": me_coex_est,
            "phiR_onset_estimate": phiR_onset,
            "s_onset_estimate": s_onset,
            "corroborating_2d_interior_min": b_coex["competing_interior_min_2d"],
            "certification_scope": (
                "Numerical 1-wall minimization on phi_L = 1, phi_R in [0, 0.96] corroborated by "
                "6-start L-BFGS-B search on [-1, 1]^2; not an exhaustive 2D global proof or exact onset certificate."
            ),
        },
        "bulk_2d_continuous_stability_scan": bulk_scan,
        "me_0p50_bulk_spinodal_control": {
            "exterior_quad_coeff_L20": ext_coeff_050,
            "ext_conv_bulk_w2_L20": float(2.0 * ext_coeff_050 / t_grad),
            "sampled_min_V_2d": b_050["min_V_2d_sampled"],
            "sampled_argmin_s": b_050["argmin_s"],
            "wall_newton_converged": r_050["converged"],
            "wall_final_grad_norm": r_050["grad_norm"],
        },
        "registry_energy_splitting_me_0p25": registry_energy_splitting,
        "relaxed_mobile_walls": wall_runs,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Strictly within the local homogeneous 6-band Dual-London diagnostic comparator at "
            "t_f = 0.1996036 (which fixes UV normalization, omits nonlocal determinant / gradient / "
            "frequency-dependent vacuum response, and continues 6 oscillator bands into the massless "
            "core without independently deriving the mass law m(s)): continuous 1-wall minimization "
            "corroborated by a 6-start 2D search yields a numerical coexistence estimate at "
            "m_e_coex ~ 0.330605 (onset s_onset ~ 0.03724; not an exhaustive 2D global proof), "
            "strictly below the local exterior spinodal 0.35184. At m_e = 0.25 and 0.30, site-centered "
            "mobile walls are strictly stable (zero negative modes, T = 0.42051 / 0.37989 < 0.7145, "
            "K/K_D = 1.0072 / 1.0005, chi_share > 0.9989) and yield Dual-London photon core share "
            "44.55% / 46.27% on the relaxed profile. Site-vs-bond registry energy splitting at "
            "m_e = 0.25 decays from 2.54e-7 (a = 0.25) to 1.86e-8 (a = 0.125) and 1.08e-9 (a = 0.0625); "
            "the m_e = 0.25 bond-centered runs (no bond run saved at m_e = 0.30) exhibit small negative "
            "lowest eigenvalues -3.72e-5 (a = 0.125) and -1.10e-5 (a = 0.0625) with >0.99999 squared "
            "overlap against the mass-weighted discrete shift dc/du. At m_e = 0.33 (site-centered "
            "saddle w2[0] = -1.91e-5 at a = 0.0625), a soft antisymmetric conversion-field-dominated "
            "(95.0%) third inhomogeneous wall fluctuation mode drops to w2[2] = 0.0223 (far below both "
            "homogeneous exterior thresholds: conversion bulk threshold 2C/t_grad = 0.4764 and Relay "
            "threshold 0.5380; 67.9% supported on the broadened s > 0.005 shoulder/tail) alongside wall "
            "shoulder broadening (7.875 vs 1.375 at m_e = 0.25, D = 9.15) approaching coexistence. "
            "At m_e = 0.50, negative exterior curvature (-0.2984) and competing bulk minimum (-0.0428) "
            "preclude a stable infinite-volume equilibrium wall connecting to exterior s = 0; the "
            "attempted Newton solve did not converge (|g| = 0.0503) and equilibrium observables are "
            "withheld (finite-domain or unstable stationary saddles are separate existence questions)."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[S22A] Running G1: Rational Operator Bounds & Dressing Audit...", flush=True)
    g1 = run_g1()
    print(f"[S22A] G1 PASS={g1['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22A] Running G2: Parity-Resolved 5D Quantum 3-Cube H_def Diagonalization...", flush=True)
    g2 = run_g2()
    print(f"[S22A] G2 PASS={g2['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22A] Running G3: Dual London 5D Tensor-Pole & Two-Kink Trigger Gates...", flush=True)
    g3 = run_g3()
    print(f"[S22A] G3 PASS={g3['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22A] Running G4: Continuous Bulk Stability & Relaxed Mobile Dual-London Wall...", flush=True)
    g4 = run_g4()
    print(f"[S22A] G4 PASS={g4['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    all_pass = bool(g1["PASS"] and g2["PASS"] and g3["PASS"] and g4["PASS"])
    out = {
        "sprint": "S22A",
        "elapsed_seconds": float(time.perf_counter() - t0),
        "ALL_PASS": all_pass,
        "S22A_G1": g1,
        "S22A_G2": g2,
        "S22A_G3": g3,
        "S22A_G4": g4,
    }
    res_path = TIER1_DIR / "results" / "s22a_compact_barrier_defect_screen_and_dual_london.json"
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[S22A] DONE ALL_PASS={all_pass} -> {res_path} ({out['elapsed_seconds']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
