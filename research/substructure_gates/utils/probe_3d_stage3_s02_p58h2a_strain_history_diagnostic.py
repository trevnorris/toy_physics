#!/usr/bin/env python3
"""
Probe 58H-2A (`probe58h2a_v1`) — Controlled Strain-History & Re-Relaxation Diagnostic
on Periodic 5D Shared Voronoi Finite-Volume Geometries (`VR2`, `K0_fixed` & `log`).

Follows GPT Pro's 18 Dec 2026 review of Probe 58H (`2a1321ac8`) to separate preparation-
history / deformed-correlation-shell effects from extra Lloyd aging and boundary-twist
structure at the original pilot resolution (`L = 4.0, N = 144, m = 0.25, a = 0.60,
ell_W = 0.65, r_W = 0.75, q = pi/2`), built directly on `probe58_optics_engine_v2`:

  - Matched strain histories from the identical initial seed X (4 archived Pol4 +
    4 fresh held-out seeds; strains s in {0, -0.05, -0.025, +0.025, +0.05}):
      1. `raw`:             A_s X
      2. `frozen_32`:       A_s L_0^{32} X
      3. `fresh_box_32`:    L_s^{32} A_s X  (verified identical to frozen_32 at s = 0)
      4. `rearranged_32+k`: L_s^k A_s L_0^{32} X  vs.
         `aged_frozen_32+k`: A_s L_0^{32+k} X
         at equal total iteration count for k in {1, 2, 4, 8, 16}
      5. `reversal`:        From Y_+ = L_{+0.05}^{16} A_{+0.05} L_0^{32} X:
         (a) return to s = 0:    L_0^k A_{+0.05}^{-1} Y_+              (k in {0, 4, 8, 16})
         (b) reverse to s = -.05: L_{-0.05}^k A_{-0.05} A_{+0.05}^{-1} Y_+ (k in {0, 4, 8, 16})
  - Exact zero-amplitude analytic quadratic Hessian via spectral divided differences
    (`eigh` of B_0 + m^2 I and Q_0 = H_0^dag H_0), cross-checked against nested
    step-halving finite differences from `probe58_optics_engine_v2` on BOTH affine and
    nonaffine moved meshes across multiple twists and both signs of s.
  - Both exact finite-box continuum references computed from first principles:
      (R1) Minimal paired continuum (target slope 4.000000 for every twist),
      (R2) Smooth fixed-ell_W=0.65 VR2 Wilson continuum H = i Gamma.P + m + (r_W ell_W^3/4) B^2
           (including gauge-covariant Wilson commutators in H^dag H), verified against
           explicit 1D Fourier-block matrix diagonalization and GPT Pro's reference table.
  - Full persistence of ALL 8 individual twists (`000`..`111`), signed scalar/spinor/total
    amplitudes (Z_1, Z_3), additive signed discrepancies E_j(s) = e^{-2s} Z_{3,j} - e^{2s} Z_{1,j}
    and D_j = [E_j(s) - E_j(-s)] / (2s), 3-bit Walsh-Hadamard parity decomposition,
    twist spread, `AP5` / `other_7` / `all_8` pooled summaries, and 8-seed paired SE +
    exact 95% Student-t CIs.
  - Upgraded engineering guards: code+parameter+protocol-hash-bound clean checkpoints,
    recomputed physical line integrals on nonaffine moved edges, expanded U(1) pure-gauge
    null + MUST-FAIL broken-midpoint + evenness controls on nonaffine moved meshes across
    multiple seeds/twists/strains, distinctly named Lloyd face-bisector vs. total-volume
    conservation metrics, and upstream Probe 58H / engine SHA-256 verification.

Scope Boundary:
  Zero AST `Assert` nodes, zero direct RNG imports/calls, strict `python3 -B -W error`
  clean. Evaluates static Euclidean mixed metric-EM response sensitivity to Voronoi
  preparation history; Lloyd iteration provides no physical time scale or fluid equation
  of motion, and this diagnostic leaves propagating light, confinement, dynamical
  geometry, and two-mouth 0PN free fall open.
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
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import scipy.linalg as sla
import scipy.spatial as spspat
import scipy.special as sps
import scipy.stats as spstats

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probe58_optics_engine as eng  # noqa: E402

PROBE58H2A_VERSION = "probe58h2a_v2"

# Upstream immutable provenance pins
EXPECTED_ENGINE_VERSION = "probe58_optics_engine_v2"
EXPECTED_ENGINE_SHA256 = "6f2e0d91f6d25a668f5b5305a8d42504a506395ea95346611ed10dd74511d5b5"
EXPECTED_P58H_PAYLOAD_SHA256 = "eb624224718ff09ef3ad65a4e839bd6bc99ae1ea8fc118ccaa39a620e91b037b"
P58H_RESULTS_REL = pathlib.Path("research/substructure_gates/results/probe58h_voronoi_haa_strain_pilot_results.json")

# Frozen physical and protocol parameters (matching Probe 58H)
L_BOX = 4.0
N_SITES = 144
M_VAL = 0.25
A_CUT = 0.60
ELL_W = 0.65
R_W = 0.75
H_FD_PRIMARY = 0.03
H_FD_CHECK = 0.015
LLOYD_BASE_STEPS = 32
K_SCHEDULE = (1, 2, 4, 8, 16)
REV_K_SCHEDULE = (0, 4, 8, 16)
STRAINS = (0.0, -0.05, -0.025, +0.025, +0.05)
NONZERO_STRAINS = (-0.05, -0.025, +0.025, +0.05)
STRAIN_MAGS = (0.025, 0.05)
REGS = ("K0_fixed", "log")
SECTORS = ("bos", "ferm", "tot")

ARCHIVED_SEEDS = (
    "p58_vision_s0",
    "p58_vision_s1",
    "p58_vision_s2",
    "p58_vision_s3",
)
FRESH_SEEDS = (
    "p58_haa_fresh_s0",
    "p58_haa_fresh_s1",
    "p58_haa_fresh_s2",
    "p58_haa_fresh_s3",
)
ALL_SEEDS = ARCHIVED_SEEDS + FRESH_SEEDS

# Explicit 3-bit labels (t1, t3, t4) for 8-sign twists (axes 0, 2 are antiperiodic = pi)
TWIST_LABELS = ("000", "001", "010", "011", "100", "101", "110", "111")

# GPT Pro independent smooth VR2 fixed-ell_W=0.65 reference checks (18 Dec 2026 review)
GPT_SMOOTH_VR2_REF = {
    "AP5_Z0": 0.002635,
    "8-sign_Z0": 0.003092,
    "AP5_slope_0.05": 1.9798,
    "AP5_slope_0.025": 1.9081,
    "8-sign_slope_0.05": 3.9634,
}


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _skey(s: float) -> str:
    return f"{float(s):+.3f}"


def _box_Ls(s_strain: float) -> tuple[float, float, float, float, float]:
    return (L_BOX, L_BOX * math.exp(s_strain), L_BOX, L_BOX * math.exp(-s_strain), L_BOX)


def _twist_bits_to_vec(bits: str) -> list[float]:
    if len(bits) != 3 or any(ch not in ("0", "1") for ch in bits):
        raise ValueError(f"Invalid 3-bit twist label: {bits!r}")
    return [
        math.pi,
        math.pi if bits[0] == "1" else 0.0,
        math.pi,
        math.pi if bits[1] == "1" else 0.0,
        math.pi if bits[2] == "1" else 0.0,
    ]


def _verify_twist_ordering() -> list[tuple[str, list[float]]]:
    """Verify explicit TWIST_LABELS match probe58_optics_engine.get_twist_set('8-sign', 'F01_F23')."""
    tw_eng = eng.get_twist_set("8-sign", "F01_F23")
    if len(tw_eng) != 8:
        raise ArithmeticError(f"Unexpected 8-sign twist count: {len(tw_eng)}")
    pairs: list[tuple[str, list[float]]] = []
    for lbl, tw in zip(TWIST_LABELS, tw_eng):
        exp_v = _twist_bits_to_vec(lbl)
        if float(np.max(np.abs(np.asarray(tw, dtype=np.float64) - np.asarray(exp_v, dtype=np.float64)))) > 1e-15:
            raise ArithmeticError(f"Twist label {lbl} mismatches engine twist vector {tw}")
        pairs.append((lbl, exp_v))
    return pairs


# ==============================================================================
# 1. EXACT CONTINUUM REFERENCES: MINIMAL PAIRED & SMOOTH FIXED-ELL_W VR2
# ==============================================================================


def _k0_phi_d1_d2(x: np.ndarray, a_cut: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    For phi(x) = -2 K_0(2 a sqrt(x)):
      phi'(x)  = +2 a K_1(2 a sqrt(x)) / sqrt(x),
      phi''(x) = -(2 a^2 / x) K_0(2 a sqrt(x)) - (2 a / x^(3/2)) K_1(2 a sqrt(x)).
    """
    xa = np.asarray(x, dtype=np.float64)
    if np.any(xa <= 0.0):
        raise ValueError("Nonpositive argument to _k0_phi_d1_d2")
    sq = np.sqrt(xa)
    r = 2.0 * a_cut * sq
    k0 = sps.k0(r)
    k1 = sps.k1(r)
    phi = -2.0 * k0
    d1 = (2.0 * a_cut / sq) * k1
    d2 = -(2.0 * a_cut * a_cut / xa) * k0 - (2.0 * a_cut / (xa * sq)) * k1
    return phi, d1, d2


def _divdiff_k0(x1: np.ndarray, x2: np.ndarray, a_cut: float) -> np.ndarray:
    """Smooth divided difference (phi'(x2) - phi'(x1)) / (x2 - x1) with midpoint fallback."""
    _, d1_1, _ = _k0_phi_d1_d2(x1, a_cut)
    _, d1_2, _ = _k0_phi_d1_d2(x2, a_cut)
    dx = x2 - x1
    mid = 0.5 * (x1 + x2)
    _, _, d2_m = _k0_phi_d1_d2(mid, a_cut)
    near = np.abs(dx) <= 1e-7 * np.maximum(1.0, mid)
    safe_dx = np.where(near, 1.0, dx)
    return np.where(near, d2_m, (d1_2 - d1_1) / safe_dx)


def _cont_minimal_tot_single_twist(
    L: float, m_val: float, a_cut: float, s_strain: float, tw: list[float], n_quad: int = 224, n_sum: int = 28
) -> tuple[float, float]:
    """Exact 1D proper-time factorization for minimal paired continuum Z_1, Z_3 (total)."""
    Vol = float(L ** 5)
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    q = 2.0 * math.pi / L
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_quad)
    u_min, u_max = -10.0, 12.0
    u = 0.5 * (u_max - u_min) * x_gl + 0.5 * (u_max + u_min)
    wu = 0.5 * (u_max - u_min) * w_gl
    t = np.exp(u)
    ns = np.arange(-n_sum, n_sum + 1, dtype=np.float64)

    prod_perp = np.ones_like(t)
    for mu in (0, 1, 3, 4):
        p_mu = (2.0 * math.pi * ns + float(tw[mu])) / L
        e_mu = g_inv[mu] * (p_mu * p_mu)
        prod_perp *= np.sum(np.exp(-t[:, None] * e_mu[None, :]), axis=1)

    p2c = (2.0 * math.pi * ns + float(tw[2])) / L
    e2c, e2s = p2c * p2c, (p2c + q) * (p2c + q)
    e2m, de2 = np.minimum(e2c, e2s), np.abs(e2s - e2c)
    z = t[:, None] * de2[None, :]
    zs = np.where(z < 1e-10, 1.0, z)
    rat = np.where(z < 1e-10, 1.0 - 0.5 * z + (z * z) / 6.0, -np.expm1(-z) / zs)
    phi2 = np.sum(np.exp(-t[:, None] * e2m[None, :]) * rat, axis=1)

    integrand = 0.5 * (t * t) * np.exp(-(a_cut * a_cut) / t - t * (m_val * m_val)) * prod_perp * phi2
    acc = float(np.dot(wu, integrand))
    # C_i = (2 g^{ii} / Vol) * acc; Z_i = 2 C_i
    return float(4.0 * g_inv[1] * acc / Vol), float(4.0 * g_inv[3] * acc / Vol)


def _cont_bos_single_twist(
    L: float, m_val: float, a_cut: float, s_strain: float, tw: list[float], n_quad: int = 224, n_sum: int = 28
) -> tuple[float, float]:
    """Exact 1D proper-time factorization for the continuum scalar sector Z_{1,bos}, Z_{3,bos}."""
    Vol = float(L ** 5)
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    q = 2.0 * math.pi / L
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_quad)
    u_min, u_max = -10.0, 12.0
    u = 0.5 * (u_max - u_min) * x_gl + 0.5 * (u_max + u_min)
    wu = 0.5 * (u_max - u_min) * w_gl
    t = np.exp(u)
    ns = np.arange(-n_sum, n_sum + 1, dtype=np.float64)

    S_ax: list[np.ndarray] = []
    Sp2_ax: list[np.ndarray] = []
    for mu in range(5):
        pm = (2.0 * math.pi * ns + float(tw[mu])) / L
        E = np.exp(-t[:, None] * (g_inv[mu] * pm * pm)[None, :])
        S_ax.append(np.sum(E, axis=1))
        Sp2_ax.append(np.sum((pm * pm)[None, :] * E, axis=1))

    p2c = (2.0 * math.pi * ns + float(tw[2])) / L
    e2c, e2s = p2c * p2c, (p2c + q) * (p2c + q)
    e2m, de2 = np.minimum(e2c, e2s), np.abs(e2s - e2c)
    z = t[:, None] * de2[None, :]
    zs = np.where(z < 1e-10, 1.0, z)
    rat = np.where(z < 1e-10, 1.0 - 0.5 * z + (z * z) / 6.0, -np.expm1(-z) / zs)
    phi2_sum = np.sum(np.exp(-t[:, None] * e2m[None, :]) * rat, axis=1)

    bw = np.exp(-(a_cut * a_cut) / t - t * (m_val * m_val)) * t * wu
    term_dia = float(np.dot(bw, S_ax[0] * S_ax[1] * S_ax[2] * S_ax[3] * S_ax[4]))
    out: list[float] = []
    for pol in (1, 3):
        gii = float(g_inv[pol])
        other = S_ax[0] * S_ax[4] * (S_ax[3] if pol == 1 else S_ax[1])
        term_para = float(np.dot(bw, (-t) * other * Sp2_ax[pol] * phi2_sum))
        c_bos = (2.0 / Vol) * ((gii / (q * q)) * term_dia + 2.0 * ((gii / q) ** 2) * term_para)
        out.append(float(2.0 * c_bos))
    return out[0], out[1]


def _cont_smooth_vr2_ferm_single_twist(
    L: float,
    m_val: float,
    a_cut: float,
    ell_W: float,
    r_W: float,
    s_strain: float,
    tw: list[float],
    n_max: int = 5,
) -> tuple[float, float]:
    """
    Exact closed-form 5D momentum sum for the smooth fixed-ell_W VR2 Wilson Dirac
    operator H = i Gamma.P + m + (r_W ell_W^3 / 4) B^2 (including all gauge-covariant
    Wilson commutator contributions in Q = H^dag H). Super-exponential decay in p^4
    converges to < 1e-12 by n_max = 5.
    """
    Vol = float(L ** 5)
    q = 2.0 * math.pi / L
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    alW = 0.25 * r_W * (ell_W ** 3)
    ns = np.arange(-n_max, n_max + 1, dtype=np.float64)
    p = [(2.0 * math.pi * ns + float(tw[mu])) / L for mu in range(5)]
    P0, P1, P2, P3, P4 = np.meshgrid(*p, indexing="ij")
    e_0134 = g_inv[0] * P0 ** 2 + g_inv[1] * P1 ** 2 + g_inv[3] * P3 ** 2 + g_inv[4] * P4 ** 2
    e = e_0134 + P2 ** 2
    e_p = e_0134 + (P2 + q) ** 2
    e_m = e_0134 + (P2 - q) ** 2
    w = m_val + alW * (e ** 2)
    w_p = m_val + alW * (e_p ** 2)
    lam = e + w ** 2
    lam_p = e_p + w_p ** 2
    _, d1_f, _ = _k0_phi_d1_d2(lam, a_cut)
    dd_f = _divdiff_k0(lam, lam_p, a_cut)

    out: list[float] = []
    for pol, P_i in ((1, P1), (3, P3)):
        gii = float(g_inv[pol])
        c_D = math.sqrt(gii) / (2.0 * q)
        c_Wp = alW * (gii * P_i / q) * (e_p + e)
        c_Wm = alW * (gii * P_i / q) * (e_m + e)
        h2_diag = alW * (2.0 * e * (gii / (q * q)) + 4.0 * ((gii * P_i / q) ** 2))
        tr_q2_diag = 8.0 * w * h2_diag + 8.0 * (2.0 * c_D * c_D + c_Wp ** 2 + c_Wm ** 2)
        tr_q1_sq = 4.0 * (
            (2.0 * c_D * math.sqrt(gii) * P_i + c_Wp * (w + w_p)) ** 2
            + (c_D * (w - w_p)) ** 2
            + (c_Wp * q) ** 2
            + (c_D * q) ** 2
        )
        tr2_f = float(np.sum(d1_f * tr_q2_diag + 2.0 * tr_q1_sq * dd_f))
        out.append(float(2.0 * (-0.5 / Vol) * tr2_f))
    return out[0], out[1]


def _independent_vr2_fourier_block_check(
    L: float, m_val: float, a_cut: float, ell_W: float, r_W: float, s_strain: float
) -> dict[str, Any]:
    """
    Independent explicit matrix-diagonalization verification of the smooth fixed-ell_W
    VR2 Clifford formula on two transverse momentum fibers (AP5 and mixed twist).
    """
    q = 2.0 * math.pi / L
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)
    alW = 0.25 * r_W * (ell_W ** 3)
    M_cut = 6
    n2_vals = np.arange(-M_cut, M_cut + 1, dtype=np.int64)
    dim = len(n2_vals)

    S_mat = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        S_mat[k, k + 1] = 0.5j
        S_mat[k + 1, k] = -0.5j
    S2_mat = S_mat @ S_mat
    I4 = np.eye(4, dtype=np.complex128)

    h_fd = 0.02
    V4 = np.array(
        [[1.0, 1.0, 1.0, 1.0], [0.0, 0.25, 1.0, 4.0], [0.0, 1.0 / 16.0, 1.0, 16.0], [0.0, 1.0 / 64.0, 1.0, 64.0]],
        dtype=np.float64,
    )
    w_t2 = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0])) / (h_fd * h_fd)

    fibers = [
        ("000_fiber", _twist_bits_to_vec("000"), [0, 1, -1, 0]),
        ("100_fiber", _twist_bits_to_vec("100"), [0, 0, 1, -1]),
        ("010_fiber", _twist_bits_to_vec("010"), [1, 1, 0, -1]),
        ("111_fiber", _twist_bits_to_vec("111"), [0, 1, -1, 0]),
    ]
    max_rel_err = 0.0
    cases: list[dict[str, Any]] = []
    for s_chk in (float(s_strain), -0.5 * float(s_strain)):
        g_inv = np.array([1.0, math.exp(-2.0 * s_chk), 1.0, math.exp(+2.0 * s_chk), 1.0], dtype=np.float64)
        for label, tw, n_perp in fibers:
            p0 = (2.0 * math.pi * n_perp[0] + tw[0]) / L
            p1 = (2.0 * math.pi * n_perp[1] + tw[1]) / L
            p3 = (2.0 * math.pi * n_perp[2] + tw[3]) / L
            p4 = (2.0 * math.pi * n_perp[3] + tw[4]) / L
            p2_vec = (2.0 * math.pi * n2_vals + tw[2]) / L
            e_perp = g_inv[0] * p0 ** 2 + g_inv[1] * p1 ** 2 + g_inv[3] * p3 ** 2 + g_inv[4] * p4 ** 2

            e = e_perp + p2_vec ** 2
            e_p = e_perp + (p2_vec + q) ** 2
            e_m = e_perp + (p2_vec - q) ** 2
            w = m_val + alW * (e ** 2)
            w_p = m_val + alW * (e_p ** 2)
            lam = e + w ** 2
            lam_p = e_p + w_p ** 2
            _, d1_f, _ = _k0_phi_d1_d2(lam, a_cut)
            dd_f = _divdiff_k0(lam, lam_p, a_cut)

            def _fiber_ferm_gamma(pol_axis: int, f_val: float) -> float:
                p_pol = p1 if pol_axis == 1 else p3
                gii = float(g_inv[pol_axis])
                B_mat = np.diag(e_perp + p2_vec ** 2).astype(np.complex128)
                if f_val != 0.0:
                    B_mat = B_mat + gii * ((-2.0 * p_pol * f_val / q) * S_mat + ((f_val / q) ** 2) * S2_mat)
                H_mat = m_val * np.eye(4 * dim, dtype=np.complex128) + alW * np.kron(B_mat @ B_mat, I4)
                # Add i * sum_mu Gamma_mu * P_mu_phys
                P_diag = [
                    math.sqrt(g_inv[0]) * p0 * np.eye(dim, dtype=np.complex128),
                    math.sqrt(g_inv[1]) * (p1 * np.eye(dim, dtype=np.complex128) - ((f_val / q) * S_mat if pol_axis == 1 else 0.0)),
                    np.diag(p2_vec).astype(np.complex128),
                    math.sqrt(g_inv[3]) * (p3 * np.eye(dim, dtype=np.complex128) - ((f_val / q) * S_mat if pol_axis == 3 else 0.0)),
                    math.sqrt(g_inv[4]) * p4 * np.eye(dim, dtype=np.complex128),
                ]
                for mu in range(5):
                    H_mat = H_mat + 1.0j * np.kron(P_diag[mu], eng.GAM5[mu])
                # Singular values of H avoid squaring the condition number of H^dag H
                sv = np.maximum(sla.svdvals(H_mat, check_finite=False), 1e-15)
                return float(np.sum(sps.k0(2.0 * a_cut * sv)))

            g0 = _fiber_ferm_gamma(1, 0.0)
            for pol, p_pol in ((1, p1), (3, p3)):
                gii = float(g_inv[pol])
                z_fd = 4.0 * float(
                    np.dot(w_t2, [g0, _fiber_ferm_gamma(pol, 0.5 * h_fd), _fiber_ferm_gamma(pol, h_fd), _fiber_ferm_gamma(pol, 2.0 * h_fd)])
                )
                c_D = math.sqrt(gii) / (2.0 * q)
                c_Wp = alW * (gii * p_pol / q) * (e_p + e)
                c_Wm = alW * (gii * p_pol / q) * (e_m + e)
                h2_diag = alW * (2.0 * e * (gii / (q * q)) + 4.0 * ((gii * p_pol / q) ** 2))
                tr_q2_diag = 8.0 * w * h2_diag + 8.0 * (2.0 * c_D * c_D + c_Wp ** 2 + c_Wm ** 2)
                tr_q1_sq = 4.0 * (
                    (2.0 * c_D * math.sqrt(gii) * p_pol + c_Wp * (w + w_p)) ** 2
                    + (c_D * (w - w_p)) ** 2
                    + (c_Wp * q) ** 2
                    + (c_D * q) ** 2
                )
                z_an = -float(np.sum(d1_f * tr_q2_diag + 2.0 * tr_q1_sq * dd_f))
                rel = abs(z_fd - z_an) / max(abs(z_an), 1e-30)
                max_rel_err = max(max_rel_err, rel)
                cases.append({"fiber": label, "s": float(s_chk), "pol": pol, "z_fd": float(z_fd), "z_an": float(z_an), "rel_err": float(rel)})

    return {"strains_checked": [float(s_strain), -0.5 * float(s_strain)], "max_rel_err": float(max_rel_err), "cases": cases}


def _signed_E(z1: float, z3: float, s: float) -> float:
    return math.exp(-2.0 * s) * z3 - math.exp(+2.0 * s) * z1


def _walsh_hadamard_3bit(vals_by_bits: dict[str, float]) -> dict[str, Any]:
    """
    Exact 3-bit Walsh-Hadamard parity decomposition over (t1, t3, t4) in {0,1}^3:
      f(b) = sum_p (-1)^{p.b} c_p,   c_p = (1/8) sum_b (-1)^{p.b} f(b).
    Reports each parity coefficient and the single-axis odd-parity (100 + 010)
    fraction of AP5 = f(111).
    """
    coeffs: dict[str, float] = {}
    for p_lbl in TWIST_LABELS:
        p_vec = [int(ch) for ch in p_lbl]
        acc = 0.0
        for b_lbl in TWIST_LABELS:
            b_vec = [int(ch) for ch in b_lbl]
            dot = p_vec[0] * b_vec[0] + p_vec[1] * b_vec[1] + p_vec[2] * b_vec[2]
            sgn = -1.0 if (dot % 2 == 1) else 1.0
            acc += sgn * float(vals_by_bits[b_lbl])
        coeffs[p_lbl] = float(acc / 8.0)
    ap5_val = float(vals_by_bits["111"])
    single_axis_13_ap5 = float(-coeffs["100"] - coeffs["010"])
    frac_13_of_ap5 = float(single_axis_13_ap5 / ap5_val) if abs(ap5_val) > 1e-30 else None
    return {
        "coeffs": coeffs,
        "ap5_value": ap5_val,
        "single_axis_13_contrib_to_ap5": single_axis_13_ap5,
        "single_axis_13_frac_of_ap5": frac_13_of_ap5,
    }


def compute_continuum_references() -> dict[str, Any]:
    """Compute and verify BOTH exact minimal paired and smooth fixed-ell_W=0.65 VR2 continuum references."""
    tw_pairs = _verify_twist_ordering()
    # Verify k0 derivative formulas
    x_t = np.array([0.0625, 0.5, 2.0, 8.0], dtype=np.float64)
    p0, d1, d2 = _k0_phi_d1_d2(x_t, A_CUT)
    e1 = 1e-6 * x_t
    e2 = 1e-4 * x_t
    pp1, d1p, _ = _k0_phi_d1_d2(x_t + e1, A_CUT)
    pm1, d1m, _ = _k0_phi_d1_d2(x_t - e1, A_CUT)
    pp2, _, _ = _k0_phi_d1_d2(x_t + e2, A_CUT)
    pm2, _, _ = _k0_phi_d1_d2(x_t - e2, A_CUT)
    deriv_err = float(
        max(
            np.max(np.abs(d1 - (pp1 - pm1) / (2.0 * e1)) / np.abs(d1)),
            np.max(np.abs(d2 - (d1p - d1m) / (2.0 * e1)) / np.abs(d2)),
            np.max(np.abs(d2 - (pp2 - 2.0 * p0 + pm2) / (e2 * e2)) / np.abs(d2)),
        )
    )
    if deriv_err > 1e-6:
        raise ArithmeticError(f"k0 derivative check failed: {deriv_err:.3e}")

    # Proper-time convergence (160 vs 224) across 000 & 111 at s=+0.05 & -0.025,
    # and smooth VR2 fermion n_max convergence (5 vs 6) across ALL 8 twists at s=+0.05 & -0.025
    quad_conv_rel = 0.0
    for s_q in (+0.05, -0.025):
        for lbl_q in ("000", "111"):
            tw_q = _twist_bits_to_vec(lbl_q)
            t1_160, t3_160 = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, s_q, tw_q, n_quad=160)
            t1_224, t3_224 = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, s_q, tw_q, n_quad=224)
            b1_160, b3_160 = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, s_q, tw_q, n_quad=160)
            b1_224, b3_224 = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, s_q, tw_q, n_quad=224)
            quad_conv_rel = max(
                quad_conv_rel,
                abs(t1_160 - t1_224) / abs(t1_224),
                abs(t3_160 - t3_224) / abs(t3_224),
                abs(b1_160 - b1_224) / abs(b1_224),
                abs(b3_160 - b3_224) / abs(b3_224),
            )
    vr2_nmax_rel = 0.0
    for s_q in (+0.05, -0.025):
        for _, tw_q in tw_pairs:
            vf1_5, vf3_5 = _cont_smooth_vr2_ferm_single_twist(L_BOX, M_VAL, A_CUT, ELL_W, R_W, s_q, tw_q, n_max=5)
            vf1_6, vf3_6 = _cont_smooth_vr2_ferm_single_twist(L_BOX, M_VAL, A_CUT, ELL_W, R_W, s_q, tw_q, n_max=6)
            vr2_nmax_rel = max(
                vr2_nmax_rel,
                abs(vf1_5 - vf1_6) / abs(vf1_6),
                abs(vf3_5 - vf3_6) / abs(vf3_6),
            )

    vr2_block_chk = _independent_vr2_fourier_block_check(L_BOX, M_VAL, A_CUT, ELL_W, R_W, 0.05)

    # Evaluate all 8 twists x all 5 strains for both continuum models
    min_by_s: dict[str, dict[str, Any]] = {}
    vr2_by_s: dict[str, dict[str, Any]] = {}
    max_min_log_err = 0.0

    for s in STRAINS:
        sk = _skey(s)
        min_tw: dict[str, Any] = {}
        vr2_tw: dict[str, Any] = {}
        for lbl, tw in tw_pairs:
            t1, t3 = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, s, tw)
            b1, b3 = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, s, tw)
            f1, f3 = t1 - b1, t3 - b3
            max_min_log_err = max(max_min_log_err, abs(math.log(t3 / t1) - 4.0 * s))
            min_tw[lbl] = {
                "bos": {"Z_1": b1, "Z_3": b3, "E": _signed_E(b1, b3, s)},
                "ferm": {"Z_1": f1, "Z_3": f3, "E": _signed_E(f1, f3, s)},
                "tot": {"Z_1": t1, "Z_3": t3, "E": _signed_E(t1, t3, s)},
            }
            vf1, vf3 = _cont_smooth_vr2_ferm_single_twist(L_BOX, M_VAL, A_CUT, ELL_W, R_W, s, tw, n_max=5)
            vt1, vt3 = b1 + vf1, b3 + vf3
            vr2_tw[lbl] = {
                "bos": {"Z_1": b1, "Z_3": b3, "E": _signed_E(b1, b3, s)},
                "ferm": {"Z_1": vf1, "Z_3": vf3, "E": _signed_E(vf1, vf3, s)},
                "tot": {"Z_1": vt1, "Z_3": vt3, "E": _signed_E(vt1, vt3, s)},
            }
        min_by_s[sk] = min_tw
        vr2_by_s[sk] = vr2_tw

    def _summarize_cont(by_s: dict[str, dict[str, Any]]) -> dict[str, Any]:
        designs = {
            "AP5": ["111"],
            "other_7": [l for l in TWIST_LABELS if l != "111"],
            "all_8": list(TWIST_LABELS),
        }
        out_des: dict[str, Any] = {}
        for dname, lbls in designs.items():
            per_s: dict[str, Any] = {}
            for s in STRAINS:
                sk = _skey(s)
                per_s[sk] = {}
                for sp in SECTORS:
                    z1 = float(np.mean([by_s[sk][l][sp]["Z_1"] for l in lbls]))
                    z3 = float(np.mean([by_s[sk][l][sp]["Z_3"] for l in lbls]))
                    per_s[sk][sp] = {"Z_1": z1, "Z_3": z3, "E": _signed_E(z1, z3, s)}
            slopes: dict[str, Any] = {}
            D_signed: dict[str, Any] = {}
            for sm in STRAIN_MAGS:
                kp, km = _skey(+sm), _skey(-sm)
                rp = math.log(per_s[kp]["tot"]["Z_3"] / per_s[kp]["tot"]["Z_1"])
                rm = math.log(per_s[km]["tot"]["Z_3"] / per_s[km]["tot"]["Z_1"])
                slopes[f"s={sm:.3f}"] = float((rp - rm) / (2.0 * sm))
                D_signed[f"s={sm:.3f}"] = {
                    sp: float((per_s[kp][sp]["E"] - per_s[km][sp]["E"]) / (2.0 * sm)) for sp in SECTORS
                }
            z0_b = per_s["+0.000"]["bos"]["Z_1"]
            z0_t = per_s["+0.000"]["tot"]["Z_1"]
            out_des[dname] = {
                "Z_0_tot": float(z0_t),
                "Z_0_bos": float(z0_b),
                "Z_0_ferm": float(per_s["+0.000"]["ferm"]["Z_1"]),
                "scalar_share_at_s0": float(z0_b / z0_t),
                "slopes": slopes,
                "D_signed": D_signed,
                "per_strain": per_s,
            }
        per_tw_slopes: dict[str, dict[str, float]] = {}
        for sm in STRAIN_MAGS:
            kp, km = _skey(+sm), _skey(-sm)
            per_tw_slopes[f"s={sm:.3f}"] = {}
            for l in TWIST_LABELS:
                rp = math.log(by_s[kp][l]["tot"]["Z_3"] / by_s[kp][l]["tot"]["Z_1"])
                rm = math.log(by_s[km][l]["tot"]["Z_3"] / by_s[km][l]["tot"]["Z_1"])
                per_tw_slopes[f"s={sm:.3f}"][l] = float((rp - rm) / (2.0 * sm))
        return {"by_design": out_des, "per_twist_slopes": per_tw_slopes}

    min_sum = _summarize_cont(min_by_s)
    vr2_sum = _summarize_cont(vr2_by_s)

    # Cross-check smooth VR2 against GPT Pro's 4-5 digit reference table
    gpt_diffs = {
        "AP5_Z0": abs(vr2_sum["by_design"]["AP5"]["Z_0_tot"] - GPT_SMOOTH_VR2_REF["AP5_Z0"]),
        "8-sign_Z0": abs(vr2_sum["by_design"]["all_8"]["Z_0_tot"] - GPT_SMOOTH_VR2_REF["8-sign_Z0"]),
        "AP5_slope_0.05": abs(vr2_sum["by_design"]["AP5"]["slopes"]["s=0.050"] - GPT_SMOOTH_VR2_REF["AP5_slope_0.05"]),
        "AP5_slope_0.025": abs(vr2_sum["by_design"]["AP5"]["slopes"]["s=0.025"] - GPT_SMOOTH_VR2_REF["AP5_slope_0.025"]),
        "8-sign_slope_0.05": abs(vr2_sum["by_design"]["all_8"]["slopes"]["s=0.050"] - GPT_SMOOTH_VR2_REF["8-sign_slope_0.05"]),
    }
    max_gpt_vr2_diff = float(max(gpt_diffs.values()))
    if quad_conv_rel > 1e-11 or vr2_nmax_rel > 1e-11 or max_min_log_err > 1e-12 or vr2_block_chk["max_rel_err"] > 1e-6 or max_gpt_vr2_diff > 1e-3:
        raise ArithmeticError(
            f"Continuum verification failed: quad={quad_conv_rel:.2e} vr2_nmax={vr2_nmax_rel:.2e} "
            f"min_log={max_min_log_err:.2e} block={vr2_block_chk['max_rel_err']:.2e} gpt={max_gpt_vr2_diff:.2e}"
        )

    return {
        "k0_deriv_fd_rel_err": float(deriv_err),
        "proper_time_quad_rel_160_vs_224": quad_conv_rel,
        "vr2_ferm_nmax_rel_5_vs_6": vr2_nmax_rel,
        "minimal_max_log_ratio_err": float(max_min_log_err),
        "vr2_fourier_block_check": vr2_block_chk,
        "vr2_max_abs_diff_vs_gpt_table": max_gpt_vr2_diff,
        "vr2_diffs_vs_gpt_table": gpt_diffs,
        "minimal_paired": min_sum,
        "smooth_vr2_ellW_0p65": vr2_sum,
    }


# ==============================================================================
# 2. EXACT 5D-SIMPLEX LLOYD RELAXATION + DIRECTIONAL GEOMETRY & TOPOLOGY AUDITS
# ==============================================================================


def _householder_null_5d(n_hat: np.ndarray) -> np.ndarray:
    """Exact orthonormal 5x4 basis of n_hat^perp via single Householder reflection."""
    k = int(np.argmax(np.abs(n_hat)))
    v = n_hat.copy()
    v[k] += 1.0 if n_hat[k] >= 0.0 else -1.0
    v /= float(np.linalg.norm(v))
    H = np.eye(5, dtype=np.float64) - 2.0 * np.outer(v, v)
    return np.delete(H, k, axis=1)


def _lloyd_step_exact_5d(
    pts: np.ndarray, Ls: tuple[float, ...], init_k: int = 180
) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
    """
    One exact 5D periodic Voronoi Lloyd iteration returning:
      (pts_next, step_info, current_faces_dict).

    Each undirected 4D Voronoi facet is integrated exactly once via:
      - closed-form 4-simplex determinant/mean when len(verts) == 5,
      - boundary coning of ConvexHull(u) verified to < 1e-11 against hull.volume,
      - automatic 4D Delaunay(u) fallback if any facet ever exceeds 1e-11.
    Separately audits global 5D torus volume conservation (`total_vol_sum_rel_err`)
    and facet-centroid bisector orthogonality (`max_face_bisector_abs_err`).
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
    max_bisector_abs_err = 0.0
    max_hull_cone_rel_err = 0.0
    n_simp5 = 0
    n_hull = 0
    n_delaunay_fb = 0
    max_neighbors = 0

    ii: list[int] = []
    jj: list[int] = []
    dd: list[np.ndarray] = []
    ff: list[np.ndarray] = []
    nw: list[np.ndarray] = []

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
        max_neighbors = max(max_neighbors, len(ids))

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
            verts = vv[idx[offset[r] : offset[r] + freq[r]] // 5]
            xr = x[r]
            dist = float(np.linalg.norm(xr))
            if dist <= 0.0:
                raise ArithmeticError(f"degenerate zero-distance face ({i}, {j})")
            n_hat = xr / dist
            plane = _householder_null_5d(n_hat)
            u = verts @ plane  # (nv, 4)
            if len(u) == 5:
                n_simp5 += 1
                area = abs(float(np.linalg.det(u[1:] - u[0]))) / 24.0
                c4 = np.mean(u, axis=0)
            else:
                hull = spspat.ConvexHull(u)
                h_vol = float(hull.volume)
                c0 = np.mean(u, axis=0)
                U_ch = u[hull.simplices] - c0[None, None, :]
                a_ch = np.abs(np.linalg.det(U_ch)) / 24.0
                area = float(np.sum(a_ch))
                cone_err = abs(area - h_vol) / max(h_vol, 1e-30)
                if cone_err > 1e-11:
                    n_delaunay_fb += 1
                    tri4 = spspat.Delaunay(u)
                    U_d = u[tri4.simplices]
                    a_d = np.abs(np.linalg.det(U_d[:, 1:, :] - U_d[:, :1, :])) / 24.0
                    area = float(np.sum(a_d))
                    c4 = np.sum(a_d[:, None] * np.mean(U_d, axis=1), axis=0) / area
                    cone_err = abs(area - h_vol) / max(h_vol, 1e-30)
                    if cone_err > 1e-9:
                        raise ArithmeticError(
                            f"5D Lloyd Delaunay fallback hull discrepancy exceeded 1e-9 on ({i}, {j}): {cone_err:.3e}"
                        )
                else:
                    n_hull += 1
                    c4 = c0 + np.sum(a_ch[:, None] * (0.2 * np.sum(U_ch, axis=1)), axis=0) / area
                if cone_err > max_hull_cone_rel_err:
                    max_hull_cone_rel_err = cone_err
            if area <= 0.0:
                raise ArithmeticError(f"degenerate zero-area facet ({i}, {j})")

            c_facet = (0.5 * dist) * n_hat + (plane @ c4)
            b_err = abs(float(np.dot(c_facet - 0.5 * xr, n_hat)))
            if b_err > max_bisector_abs_err:
                max_bisector_abs_err = b_err
            v_pyr = (area * dist) / 10.0
            cell_vols[i] += v_pyr
            cell_moms[i] += v_pyr * ((5.0 / 6.0) * c_facet)
            cell_vols[j] += v_pyr
            cell_moms[j] += v_pyr * ((5.0 / 6.0) * (c_facet - xr))

            ii.append(i)
            jj.append(j)
            dd.append(xr.copy())
            ff.append((area / dist) * xr)
            nw.append(t_vec.copy())

    if float(np.min(cell_vols)) <= 0.0:
        raise ArithmeticError("nonpositive 5D Lloyd cell volume")
    total_vol_sum_rel_err = abs(float(np.sum(cell_vols)) / Vol_tot - 1.0)
    if total_vol_sum_rel_err > 1e-10 or max_bisector_abs_err > 1e-10:
        raise ArithmeticError(
            f"5D Lloyd conservation failed: vol_sum_err={total_vol_sum_rel_err:.3e}, "
            f"bisector_err={max_bisector_abs_err:.3e}"
        )

    shift_vecs = cell_moms / cell_vols[:, None]
    shifts = np.linalg.norm(shift_vecs, axis=1)
    pts_raw_next = pts_a + shift_vecs
    pts_next = np.mod(pts_raw_next, L_arr)
    delta_wrap = np.rint((pts_raw_next - pts_next) / L_arr[None, :]).astype(np.int64)

    faces_cur = {
        "i": np.array(ii, dtype=np.int64),
        "j": np.array(jj, dtype=np.int64),
        "disp": np.array(dd, dtype=np.float64),
        "flux": np.array(ff, dtype=np.float64),
        "n_wrap": np.array(nw, dtype=np.int64),
        "max_neighbors": int(max_neighbors),
    }
    step_info = {
        "vol_cv_ddof0_before_step": float(np.std(cell_vols, ddof=0) / np.mean(cell_vols)),
        "vol_cv_ddof1_before_step": float(np.std(cell_vols, ddof=1) / np.mean(cell_vols)),
        "total_vol_sum_rel_err": float(total_vol_sum_rel_err),
        "max_face_bisector_abs_err": float(max_bisector_abs_err),
        "max_hull_cone_rel_err": float(max_hull_cone_rel_err),
        "mean_shift": float(np.mean(shifts)),
        "max_shift": float(np.max(shifts)),
        "n_undirected_faces": int(len(ii)),
        "n_simp5": int(n_simp5),
        "n_hull": int(n_hull),
        "n_delaunay_fallback": int(n_delaunay_fb),
        "delta_wrap": delta_wrap,
    }
    return pts_next, step_info, faces_cur


def _build_voronoi_faces_fast(pts: np.ndarray, Ls: tuple[float, ...]) -> dict[str, Any]:
    """Exact periodic 5D Voronoi face builder reusing the verified Householder + fast 5-vertex path."""
    _, _, faces = _lloyd_step_exact_5d(pts, Ls)
    return faces


def _min_periodic_pair_dist(pts: np.ndarray, Ls: tuple[float, ...]) -> float:
    L_arr = np.asarray(Ls, dtype=np.float64)
    diff = pts[:, None, :] - pts[None, :, :]
    diff -= L_arr[None, None, :] * np.rint(diff / L_arr[None, None, :])
    d2 = np.sum(diff * diff, axis=-1)
    np.fill_diagonal(d2, np.inf)
    return float(np.sqrt(np.min(d2)))


def _lowest_shell_sk_5d(pts: np.ndarray, Ls: tuple[float, ...]) -> float:
    L_arr = np.asarray(Ls, dtype=np.float64)
    n = float(pts.shape[0])
    vals: list[float] = []
    for ax in range(5):
        ph = (2.0 * math.pi / L_arr[ax]) * pts[:, ax]
        c = float(np.sum(np.cos(ph)))
        s = float(np.sum(np.sin(ph)))
        vals.append((c * c + s * s) / n)
    return float(np.mean(vals))


def _canonical_face_keys(
    faces: dict[str, Any], rel_site_wrap: np.ndarray | None = None
) -> set[tuple[int, int, tuple[int, ...]]]:
    """
    Canonical undirected periodic-cover adjacency keys (i, j, n_wrap_eff).
    When `rel_site_wrap` (shape (N, 5), cumulative integer box crossings of each site
    relative to the reference mesh) is supplied, n_wrap_eff = n_wrap + w_i - w_j is
    exact covering-space adjacency invariant under periodic boundary crossings.
    """
    i_idx = np.asarray(faces["i"], dtype=np.int64)
    j_idx = np.asarray(faces["j"], dtype=np.int64)
    nw = np.asarray(faces["n_wrap"], dtype=np.int64)
    if rel_site_wrap is not None:
        nw = nw + rel_site_wrap[i_idx] - rel_site_wrap[j_idx]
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


def _flip_stats(
    faces_ref: dict[str, Any],
    faces_cur: dict[str, Any],
    rel_site_wrap: np.ndarray | None = None,
    ref_label: str | None = None,
) -> dict[str, Any]:
    k0 = _canonical_face_keys(faces_ref, None)
    k1 = _canonical_face_keys(faces_cur, rel_site_wrap)
    shared = k0 & k1
    added = k1 - k0
    removed = k0 - k1
    out: dict[str, Any] = {
        "n_ref": int(len(k0)),
        "n_cur": int(len(k1)),
        "n_shared": int(len(shared)),
        "n_added": int(len(added)),
        "n_removed": int(len(removed)),
        "flip_fraction": float((len(added) + len(removed)) / (2.0 * max(len(k0), 1))),
        "rewrap_invariant": bool(rel_site_wrap is not None),
    }
    if ref_label is not None:
        out["ref_label"] = ref_label
    return out


def _geometry_and_directional_moments(
    pts: np.ndarray, Ls: tuple[float, ...], faces: dict[str, Any], s_strain: float
) -> dict[str, Any]:
    aud = eng.audit_voronoi_geometry(pts, Ls, faces)
    if not aud["audit_passed"]:
        raise ArithmeticError(f"Voronoi geometry audit failed at s={s_strain}: {aud}")
    cell_vol = aud["cell_vol"]
    disp = np.asarray(faces["disp"], dtype=np.float64)
    flux = np.asarray(faces["flux"], dtype=np.float64)
    l = np.linalg.norm(disp, axis=1)
    n_hat = disp / l[:, None]
    A = np.linalg.norm(flux, axis=1)
    cond = A / l
    Vol = float(math.prod(Ls))

    id_mu = [float(np.sum(A * l * (n_hat[:, mu] ** 2)) / Vol) for mu in range(5)]
    G_mu = [float(np.sum(cond * (n_hat[:, mu] ** 2))) for mu in range(5)]
    A_mu = [float(np.sum(A * (n_hat[:, mu] ** 2))) for mu in range(5)]
    leff_mu = [float(np.sum(A * (l ** 2) * (n_hat[:, mu] ** 2)) / np.sum(A * l * (n_hat[:, mu] ** 2))) for mu in range(5)]
    M4_mu = [float(np.sum(A * (l ** 3) * (n_hat[:, mu] ** 4)) / Vol) for mu in range(5)]

    return {
        "n_faces": int(aud["n_faces"]),
        "nonmin_faces": int(aud["nonminimum_face_count"]),
        "vol_sum_rel_err": float(aud["vol_sum_rel_err"]),
        "flux_balance_max_err": float(aud["flux_balance_max_err"]),
        "fermion_slope_tensor_err": float(aud["fermion_slope_tensor_err"]),
        "scalar_slope_tensor_err": float(aud["scalar_slope_tensor_err"]),
        "vol_cv_ddof0": float(np.std(cell_vol, ddof=0) / np.mean(cell_vol)),
        "vol_cv_ddof1": float(np.std(cell_vol, ddof=1) / np.mean(cell_vol)),
        "vol_ratio_max_over_min": float(np.max(cell_vol) / np.min(cell_vol)),
        "min_pair_dist": _min_periodic_pair_dist(pts, Ls),
        "lowest_shell_Sk": _lowest_shell_sk_5d(pts, Ls),
        "dist_min": float(np.min(l)),
        "dist_p50": float(np.median(l)),
        "dist_max": float(np.max(l)),
        "cond_p05": float(np.percentile(cond, 5.0)),
        "cond_p50": float(np.median(cond)),
        "cond_p95": float(np.percentile(cond, 95.0)),
        "leading_id_max_err": float(max(abs(v - 1.0) for v in id_mu)),
        "ln_G3_over_G1": float(math.log(G_mu[3] / G_mu[1])),
        "ln_A3_over_A1": float(math.log(A_mu[3] / A_mu[1])),
        "ln_l1_over_l3": float(math.log(leff_mu[1] / leff_mu[3])),
        "ln_M4_1_over_M4_3": float(math.log(M4_mu[1] / M4_mu[3])),
        "G1": float(G_mu[1]),
        "G3": float(G_mu[3]),
        "leff1": float(leff_mu[1]),
        "leff3": float(leff_mu[3]),
    }


# ==============================================================================
# 3. EXACT ANALYTIC ZERO-AMPLITUDE VR2 QUADRATIC HESSIAN & EXPANDED CONTROLS
# ==============================================================================


def _build_strained_gauge_path_fn(s_strain: float, pol_axis: int) -> Any:
    """
    Physical straight-cover-edge line integral of the single coordinate wave
    A_i(x^2) = (f / q) sin(q x^2) recomputed directly on the mesh's actual
    physical sites and displacements (valid for BOTH affine and nonaffine meshes).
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
    q = 2.0 * math.pi * harmonic_h / Ls[2]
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
    q = 2.0 * math.pi * harmonic_h / Ls[2]
    x2_m = pts[i_idx, 2] + 0.5 * disp[:, 2]
    th_g = disp[:, 2] * np.cos(q * x2_m)
    return np.zeros_like(th_g), th_g, q, q


def _eval_vr2_analytic_single_twist(
    g_base: eng.PreparedOpticalGraph,
    phi_edges_map: dict[str, np.ndarray],
    tw: list[float],
) -> dict[str, dict[str, dict[str, float]]]:
    """
    Exact zero-amplitude quadratic Hessian Z = 2 d^2 Gamma / df^2 |_{f=0} for VR2
    using a single eigh(B_0 + m^2 I) and single eigh(Q_0 = H_0^dag H_0) per twist,
    evaluating all provided edge-phase fields simultaneously for both K0_fixed and log.
    """
    n = g_base.pts.shape[0]
    Vol = g_base.volume
    i_idx = g_base.payload["i"]
    j_idx = g_base.payload["j"]
    flux = g_base.payload["flux"]
    cond = g_base.payload["cond"]
    vol = g_base.payload["cell_vol"]
    n_wrap = g_base.payload["n_wrap"]

    tw_arr = np.asarray(tw, dtype=np.float64)
    base_phase = -(n_wrap @ tw_arr)
    inv_sqv = 1.0 / np.sqrt(vol[i_idx] * vol[j_idx])
    t0 = np.exp(1.0j * base_phase) * inv_sqv
    diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol

    def _build_B_and_D(t_vec: np.ndarray, include_diag: bool) -> tuple[np.ndarray, np.ndarray]:
        W_sc = np.zeros((n, n), dtype=np.complex128)
        np.add.at(W_sc, (i_idx, j_idx), cond * t_vec)
        B = -W_sc - W_sc.conj().T
        if include_diag:
            B[np.arange(n), np.arange(n)] += diag_cond
        D = np.zeros((4 * n, 4 * n), dtype=np.complex128)
        W_dir = np.zeros((n, n), dtype=np.complex128)
        for mu in range(5):
            W_dir.fill(0.0j)
            np.add.at(W_dir, (i_idx, j_idx), flux[:, mu] * t_vec)
            D_mu = 0.5 * (W_dir - W_dir.conj().T)
            gm = eng.GAM5[mu]
            for r_i in range(4):
                for c_i in range(4):
                    gv = gm[r_i, c_i]
                    if gv != 0.0j:
                        D[r_i::4, c_i::4] += gv * D_mu
        return B, D

    c_ell = 0.5 * ELL_W * ELL_W
    c_W = 0.5 * R_W * ELL_W
    B0, D0 = _build_B_and_D(t0, include_diag=True)
    lap0 = (c_W * c_ell) * (B0 @ B0)
    H0 = D0.copy()
    for r_i in range(4):
        H0[r_i::4, r_i::4] += lap0
    H0.flat[:: 4 * n + 1] += M_VAL
    MB0 = B0 + (M_VAL * M_VAL) * np.eye(n, dtype=np.complex128)
    Q0 = H0.conj().T @ H0

    eB, UB = sla.eigh(0.5 * (MB0 + MB0.conj().T), check_finite=False)
    eQ, UQ = sla.eigh(0.5 * (Q0 + Q0.conj().T), check_finite=False)
    if float(np.min(eB)) <= 0.0 or float(np.min(eQ)) <= 0.0:
        raise ArithmeticError(f"Nonpositive zero-field VR2 eigenvalue: min_eB={np.min(eB):.3e}, min_eQ={np.min(eQ):.3e}")

    def _weights(ev: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        _, d1_k, _ = _k0_phi_d1_d2(ev, A_CUT)
        diff = ev[:, None] - ev[None, :]
        mid = 0.5 * (ev[:, None] + ev[None, :])
        near = np.abs(diff) <= 1e-7 * np.maximum(1.0, mid)
        dd_k = np.empty_like(diff)
        far = ~near
        dd_k[far] = (d1_k[:, None] - d1_k[None, :])[far] / diff[far]
        if np.any(near):
            _, _, d2_near = _k0_phi_d1_d2(mid[near], A_CUT)
            dd_k[near] = d2_near
        d1_l = 1.0 / ev
        dd_l = -1.0 / (ev[:, None] * ev[None, :])
        return {"K0_fixed": (d1_k, dd_k), "log": (d1_l, dd_l)}

    wB = _weights(eB)
    wQ = _weights(eQ)
    V0 = H0 @ UQ

    out: dict[str, dict[str, dict[str, float]]] = {}
    for lbl, phi_e in phi_edges_map.items():
        t1 = (1.0j * phi_e) * t0
        t2 = -(phi_e * phi_e) * t0
        B1, D1 = _build_B_and_D(t1, include_diag=False)
        B2, D2 = _build_B_and_D(t2, include_diag=False)
        lap1 = (c_W * c_ell) * (B1 @ B0 + B0 @ B1)
        lap2 = (c_W * c_ell) * (B2 @ B0 + 2.0 * (B1 @ B1) + B0 @ B2)
        H1 = D1
        H2 = D2
        for r_i in range(4):
            H1[r_i::4, r_i::4] += lap1
            H2[r_i::4, r_i::4] += lap2

        B1_t = UB.conj().T @ (B1 @ UB)
        B2_diag = np.einsum("ij,ij->j", UB.conj(), B2 @ UB).real

        # Exact identities using V_k = H_k @ UQ:
        #   UQ^H (H1^H H0 + H0^H H1) UQ = V1^H V0 + (V1^H V0)^H
        #   diag(UQ^H (H2^H H0 + 2 H1^H H1 + H0^H H2) UQ) = 2 Re(colsum(V2^* V0)) + 2 colsum(|V1|^2)
        V1 = H1 @ UQ
        V2 = H2 @ UQ
        M10 = V1.conj().T @ V0
        Q1_t = M10 + M10.conj().T
        Q2_diag = (
            2.0 * np.einsum("ij,ij->j", V2.conj(), V0).real
            + 2.0 * np.sum(V1.real ** 2 + V1.imag ** 2, axis=0)
        )

        B1_abs2 = B1_t.real ** 2 + B1_t.imag ** 2
        Q1_abs2 = Q1_t.real ** 2 + Q1_t.imag ** 2

        out[lbl] = {}
        for rn in REGS:
            wb1, wbd = wB[rn]
            wq1, wqd = wQ[rn]
            tr2_b = float(np.dot(wb1, B2_diag) + np.sum(wbd * B1_abs2))
            tr2_q = float(np.dot(wq1, Q2_diag) + np.sum(wqd * Q1_abs2))
            zb = float(2.0 * (2.0 / Vol) * tr2_b)
            zf = float(2.0 * (-0.5 / Vol) * tr2_q)
            out[lbl][rn] = {"bos": zb, "ferm": zf, "tot": float(zb + zf)}
    return out


def _eval_mesh_vr2_all_twists(
    pts: np.ndarray, Ls: tuple[float, ...], faces: dict[str, Any], s_strain: float
) -> dict[str, Any]:
    """Evaluate all 8 twists (persisted individually) for VR2 pol1 & pol3 on a physical mesh."""
    be1 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ELL_W, r_W=R_W,
        gauge_path_kind="physical_cover_edge_coord_wave_pol1",
        gauge_path_fn=_build_strained_gauge_path_fn(s_strain, 1),
        allow_provisional_ops=True,
    )
    be3 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ELL_W, r_W=R_W,
        gauge_path_kind="physical_cover_edge_coord_wave_pol3",
        gauge_path_fn=_build_strained_gauge_path_fn(s_strain, 3),
        allow_provisional_ops=True,
    )
    g1 = be1.prepare_graph(pts, Ls, wave_plane="F01_F21", harmonic_h=1, faces=faces)
    g3 = be3.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)
    phi_map = {"pol1": g1.payload["th_g"], "pol3": g3.payload["th_g"]}

    by_twist: dict[str, Any] = {}
    for lbl in TWIST_LABELS:
        tw = _twist_bits_to_vec(lbl)
        res = _eval_vr2_analytic_single_twist(g1, phi_map, tw)
        rec_tw: dict[str, Any] = {}
        for rn in REGS:
            rec_tw[rn] = {}
            for sp in SECTORS:
                z1 = res["pol1"][rn][sp]
                z3 = res["pol3"][rn][sp]
                rec_tw[rn][sp] = {"Z_1": z1, "Z_3": z3, "E": _signed_E(z1, z3, s_strain)}
        by_twist[lbl] = rec_tw
    return by_twist


def _extract_fd_nested(be: eng.VoronoiFVMOpticalBackend, g: eng.PreparedOpticalGraph, tw: list[float]) -> dict[str, dict[str, float]]:
    """Reference nested O(h^6) FD extractor directly via probe58_optics_engine_v2."""
    phi_k0 = eng.reg_phi_fn("K0", A_CUT)
    phi_log = eng.reg_phi_fn("log", 0.0)
    Vol = g.volume
    radii = [("0", 0.0), ("r0", 0.5 * H_FD_CHECK), ("r1", H_FD_CHECK), ("r2", H_FD_PRIMARY), ("r3", 2.0 * H_FD_PRIMARY)]
    raw = {rn: {sp: {} for sp in SECTORS} for rn in REGS}
    for rtag, rval in radii:
        res = be.eval_node_spectra(g, f_amp=0.0, g_amp=rval, twist_vec=tw, op_kind="VR2", m_val=M_VAL, xB_val=M_VAL * M_VAL)
        if res.eQ is None:
            raise ArithmeticError("missing fermion spectrum in FD reference check")
        for rn, pfn in (("K0_fixed", phi_k0), ("log", phi_log)):
            sb = float(2.0 * np.sum(pfn(res.eB)) / Vol)
            sf = float(-0.5 * np.sum(pfn(res.eQ)) / Vol)
            raw[rn]["bos"][rtag] = sb
            raw[rn]["ferm"][rtag] = sf
            raw[rn]["tot"][rtag] = sb + sf

    V4 = np.array(
        [[1.0, 1.0, 1.0, 1.0], [0.0, 0.25, 1.0, 4.0], [0.0, 1.0 / 16.0, 1.0, 16.0], [0.0, 1.0 / 64.0, 1.0, 64.0]],
        dtype=np.float64,
    )
    w_unit = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0]))
    out: dict[str, dict[str, float]] = {}
    for rn in REGS:
        out[rn] = {}
        for sp in SECTORS:
            vp = np.array([raw[rn][sp]["0"], raw[rn][sp]["r1"], raw[rn][sp]["r2"], raw[rn][sp]["r3"]], dtype=np.float64)
            vc = np.array([raw[rn][sp]["0"], raw[rn][sp]["r0"], raw[rn][sp]["r1"], raw[rn][sp]["r2"]], dtype=np.float64)
            zp = 4.0 * float(np.dot(w_unit, vp) / (H_FD_PRIMARY ** 2))
            zc = 4.0 * float(np.dot(w_unit, vc) / (H_FD_CHECK ** 2))
            out[rn][sp] = {"Z_primary": zp, "Z_check": zc, "step_rel_diff": abs(zp - zc) / max(abs(zc), 1e-30)}
    return out


EXPECTED_CONTROL_SPECS: dict[str, dict[str, Any]] = {
    "s0_frozen32_p05": {"s": +0.05, "twists": ("111", "000"), "run_fd_gauge": False, "run_evenness": False},
    "s0_freshbox32_p05": {"s": +0.05, "twists": ("111", "001"), "run_fd_gauge": True, "run_evenness": True},
    "s0_freshbox32_m05": {"s": -0.05, "twists": ("111", "100"), "run_fd_gauge": True, "run_evenness": True},
    "s0_rearr16_p05": {"s": +0.05, "twists": ("111", "001"), "run_fd_gauge": True, "run_evenness": True},
    "fresh0_rearr16_m05": {"s": -0.05, "twists": ("111", "001"), "run_fd_gauge": True, "run_evenness": True},
}


def run_expanded_controls(control_meshes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """
    Expanded mandatory controls across archived (s0) & fresh (fresh_s0) seeds,
    both signs of s (-0.05, +0.05), affine & nonaffine moved meshes (`frozen_32`,
    `fresh_box_32`, `rearranged_32+16`), and multiple twists (`111`/AP5, `000`, `100`, `001`):
      1. Analytic zero-amplitude Hessian vs. engine nested FD parity (< 1e-10),
      2. Exact U(1) pure-gauge null (< 1e-10) on nonaffine moved meshes (analytic + FD),
      3. Paired MUST-FAIL broken-midpoint control (> 1e-6 and > 1e4x separation),
      4. Gamma(+h) = Gamma(-h) evenness (< 1e-12) on nonaffine moved meshes.
    """
    if not isinstance(control_meshes, dict) or set(control_meshes.keys()) != set(EXPECTED_CONTROL_SPECS.keys()):
        raise ValueError(
            f"control_meshes keys mismatch: got {sorted(control_meshes.keys()) if isinstance(control_meshes, dict) else type(control_meshes).__name__}, "
            f"expected {sorted(EXPECTED_CONTROL_SPECS.keys())}"
        )
    for cname, spec in EXPECTED_CONTROL_SPECS.items():
        rec = control_meshes[cname]
        if (
            abs(float(rec.get("s", float("nan"))) - float(spec["s"])) > 1e-15
            or tuple(rec.get("twists", ())) != spec["twists"]
            or bool(rec.get("run_fd_gauge", False)) != spec["run_fd_gauge"]
            or bool(rec.get("run_evenness", False)) != spec["run_evenness"]
        ):
            raise ValueError(f"control_meshes[{cname!r}] specification mismatch against EXPECTED_CONTROL_SPECS")
    phi_k0 = eng.reg_phi_fn("K0", A_CUT)
    max_an_vs_fd_abs = 0.0
    max_fd_step_rel = 0.0
    pure_gauge_an_max = 0.0
    pure_gauge_fd_max = 0.0
    broken_an_min_k0_sec = float("inf")
    broken_fd_min_k0_sec = float("inf")
    evenness_max_abs = 0.0

    an_fd_cases: list[dict[str, Any]] = []
    gauge_cases: list[dict[str, Any]] = []
    even_cases: list[dict[str, Any]] = []

    for cname, rec in control_meshes.items():
        pts = np.asarray(rec["pts"], dtype=np.float64)
        s_val = float(rec["s"])
        Ls = _box_Ls(s_val)
        faces = _build_voronoi_faces_fast(pts, Ls)
        Vol = float(math.prod(Ls))

        be1 = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W, gauge_path_kind="ctrl_pol1",
            gauge_path_fn=_build_strained_gauge_path_fn(s_val, 1), allow_provisional_ops=True,
        )
        be3 = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W, gauge_path_kind="ctrl_pol3",
            gauge_path_fn=_build_strained_gauge_path_fn(s_val, 3), allow_provisional_ops=True,
        )
        be_pg = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W, gauge_path_kind="ctrl_pure_gauge",
            gauge_path_fn=_pure_gauge_exact_fn, allow_provisional_ops=True,
        )
        be_bk = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W, r_W=R_W, gauge_path_kind="ctrl_broken_mid",
            gauge_path_fn=_broken_gauge_midpoint_fn, allow_provisional_ops=True,
        )
        g1 = be1.prepare_graph(pts, Ls, wave_plane="F01_F21", harmonic_h=1, faces=faces)
        g3 = be3.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)
        g_pg = be_pg.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)
        g_bk = be_bk.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)

        phi_all = {
            "pol1": g1.payload["th_g"],
            "pol3": g3.payload["th_g"],
            "pure": g_pg.payload["th_g"],
            "broken": g_bk.payload["th_g"],
        }

        for tw_lbl in rec["twists"]:
            tw = _twist_bits_to_vec(tw_lbl)
            an = _eval_vr2_analytic_single_twist(g1, phi_all, tw)
            fd1 = _extract_fd_nested(be1, g1, tw)
            fd3 = _extract_fd_nested(be3, g3, tw)
            case_max_d = 0.0
            for rn in REGS:
                for sp in SECTORS:
                    d1 = abs(an["pol1"][rn][sp] - fd1[rn][sp]["Z_primary"])
                    d3 = abs(an["pol3"][rn][sp] - fd3[rn][sp]["Z_primary"])
                    case_max_d = max(case_max_d, d1, d3)
                    max_an_vs_fd_abs = max(max_an_vs_fd_abs, d1, d3)
                    max_fd_step_rel = max(max_fd_step_rel, fd1[rn][sp]["step_rel_diff"], fd3[rn][sp]["step_rel_diff"])
            an_fd_cases.append({"case": cname, "s": s_val, "twist": tw_lbl, "max_abs_diff": float(case_max_d)})

            # Pure gauge & broken midpoint (analytic always; engine FD on nonaffine moved cases)
            c_pg_an = 0.0
            c_bk_an = float("inf")
            for rn in REGS:
                for sp in SECTORS:
                    zp = abs(an["pure"][rn][sp])
                    zb = abs(an["broken"][rn][sp])
                    c_pg_an = max(c_pg_an, zp)
                    pure_gauge_an_max = max(pure_gauge_an_max, zp)
                    if rn == "K0_fixed" and sp in ("bos", "ferm"):
                        c_bk_an = min(c_bk_an, zb)
                        broken_an_min_k0_sec = min(broken_an_min_k0_sec, zb)

            c_pg_fd = None
            c_bk_fd = None
            if rec.get("run_fd_gauge", False):
                fd_pg = _extract_fd_nested(be_pg, g_pg, tw)
                fd_bk = _extract_fd_nested(be_bk, g_bk, tw)
                c_pg_fd = 0.0
                c_bk_fd = float("inf")
                for rn in REGS:
                    for sp in SECTORS:
                        zp = abs(fd_pg[rn][sp]["Z_primary"])
                        zb = abs(fd_bk[rn][sp]["Z_primary"])
                        c_pg_fd = max(c_pg_fd, zp)
                        pure_gauge_fd_max = max(pure_gauge_fd_max, zp)
                        if rn == "K0_fixed" and sp in ("bos", "ferm"):
                            c_bk_fd = min(c_bk_fd, zb)
                            broken_fd_min_k0_sec = min(broken_fd_min_k0_sec, zb)
            gauge_cases.append({
                "case": cname, "s": s_val, "twist": tw_lbl,
                "pure_an_max": float(c_pg_an), "broken_an_min_k0_sec": float(c_bk_an),
                "pure_fd_max": None if c_pg_fd is None else float(c_pg_fd),
                "broken_fd_min_k0_sec": None if c_bk_fd is None else float(c_bk_fd),
            })

            if rec.get("run_evenness", False):
                ev_max = 0.0
                for be_p, g_p in ((be1, g1), (be3, g3)):
                    rp = be_p.eval_node_spectra(g_p, f_amp=0.0, g_amp=+H_FD_PRIMARY, twist_vec=tw, op_kind="VR2", m_val=M_VAL, xB_val=M_VAL * M_VAL)
                    rm = be_p.eval_node_spectra(g_p, f_amp=0.0, g_amp=-H_FD_PRIMARY, twist_vec=tw, op_kind="VR2", m_val=M_VAL, xB_val=M_VAL * M_VAL)
                    if rp.eQ is None or rm.eQ is None:
                        raise ArithmeticError("missing fermion spectrum in evenness check")
                    gp = float((2.0 * np.sum(phi_k0(rp.eB)) - 0.5 * np.sum(phi_k0(rp.eQ))) / Vol)
                    gm = float((2.0 * np.sum(phi_k0(rm.eB)) - 0.5 * np.sum(phi_k0(rm.eQ))) / Vol)
                    ev_max = max(ev_max, abs(gp - gm))
                    evenness_max_abs = max(evenness_max_abs, abs(gp - gm))
                even_cases.append({"case": cname, "s": s_val, "twist": tw_lbl, "max_abs_diff": float(ev_max)})

    pure_max_all = max(pure_gauge_an_max, pure_gauge_fd_max)
    broken_min_all = min(broken_an_min_k0_sec, broken_fd_min_k0_sec)
    ratio = float(broken_min_all / max(pure_max_all, 1e-30))
    passed = bool(
        max_an_vs_fd_abs < 1e-10
        and max_fd_step_rel < 1e-7
        and pure_max_all < 1e-10
        and broken_min_all > 1e-6
        and ratio > 1e4
        and evenness_max_abs < 1e-12
    )
    if not passed:
        raise ArithmeticError(
            f"Expanded controls failed: an_vs_fd={max_an_vs_fd_abs:.2e} pure={pure_max_all:.2e} "
            f"broken={broken_min_all:.2e} ratio={ratio:.2e} even={evenness_max_abs:.2e}"
        )
    return {
        "passed": passed,
        "max_analytic_vs_fd_abs_diff": float(max_an_vs_fd_abs),
        "max_fd_step_rel_diff": float(max_fd_step_rel),
        "pure_gauge_analytic_max_abs_Z": float(pure_gauge_an_max),
        "pure_gauge_fd_max_abs_Z": float(pure_gauge_fd_max),
        "broken_midpoint_analytic_min_abs_Z_K0_sec": float(broken_an_min_k0_sec),
        "broken_midpoint_fd_min_abs_Z_K0_sec": float(broken_fd_min_k0_sec),
        "broken_over_pure_ratio": ratio,
        "gamma_evenness_max_abs_diff": float(evenness_max_abs),
        "analytic_vs_fd_cases": an_fd_cases,
        "gauge_cases": gauge_cases,
        "evenness_cases": even_cases,
    }


# ==============================================================================
# 4. PER-SEED WORKER (ALL 5 MATCHED HISTORIES + REVERSAL HYSTERESIS)
# ==============================================================================


def _eval_and_record(
    pts: np.ndarray,
    s_strain: float,
    faces: dict[str, Any] | None = None,
    ref_faces_s0: dict[str, Any] | None = None,
    ref_wrap_s0: np.ndarray | None = None,
    ref_label_s0: str | None = None,
    ref_faces_frozen_s: dict[str, Any] | None = None,
    ref_wrap_frozen_s: np.ndarray | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    Ls = _box_Ls(s_strain)
    f_use = _build_voronoi_faces_fast(pts, Ls) if faces is None else faces
    geom = _geometry_and_directional_moments(pts, Ls, f_use, s_strain)
    tw_data = _eval_mesh_vr2_all_twists(pts, Ls, f_use, s_strain)
    rec: dict[str, Any] = {"s": float(s_strain), "geometry": geom, "twists": tw_data}
    if ref_faces_s0 is not None:
        rec["flips_vs_s0"] = _flip_stats(ref_faces_s0, f_use, rel_site_wrap=ref_wrap_s0, ref_label=ref_label_s0)
    if ref_faces_frozen_s is not None:
        rec["flips_vs_frozen_32_s"] = _flip_stats(
            ref_faces_frozen_s, f_use, rel_site_wrap=ref_wrap_frozen_s, ref_label="frozen_32_s"
        )
    return rec, f_use


def _stage1_seed_base_l0(seed_id: str) -> dict[str, Any]:
    """Stage 1a (8-way parallel): run L_0 from step 0 -> 32 -> 48 and evaluate s=0 histories."""
    t0 = time.monotonic()
    Ls_0 = _box_Ls(0.0)
    pts_raw_0 = eng.det_uniform_5d(seed_id, N_SITES, Ls_0)

    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fallback_facets = 0

    def _step(pts_in: np.ndarray, Ls_in: tuple[float, ...]) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
        nonlocal max_vol_err, max_bis_err, max_cone_err, total_fallback_facets
        pn, inf, fc = _lloyd_step_exact_5d(pts_in, Ls_in)
        max_vol_err = max(max_vol_err, inf["total_vol_sum_rel_err"])
        max_bis_err = max(max_bis_err, inf["max_face_bisector_abs_err"])
        max_cone_err = max(max_cone_err, inf["max_hull_cone_rel_err"])
        total_fallback_facets += inf["n_delaunay_fallback"]
        return pn, inf, fc

    pts_cur = pts_raw_0.copy()
    wrap_cur = np.zeros((N_SITES, 5), dtype=np.int64)
    l0_traj_log: list[dict[str, Any]] = []
    pts_l0_by_step: dict[int, np.ndarray] = {}
    wrap_l0_by_step: dict[int, np.ndarray] = {}
    faces_l0_by_step: dict[int, dict[str, Any]] = {}
    faces_raw_0: dict[str, Any] | None = None
    k_max = max(K_SCHEDULE)
    for st in range(1, LLOYD_BASE_STEPS + k_max + 1):
        pts_next, inf, fc_cur = _step(pts_cur, Ls_0)
        if st - 1 == 0:
            faces_raw_0 = fc_cur
        elif st - 1 == LLOYD_BASE_STEPS or (st - 1 > LLOYD_BASE_STEPS and (st - 1 - LLOYD_BASE_STEPS) in K_SCHEDULE):
            faces_l0_by_step[st - 1] = fc_cur
        pts_cur = pts_next
        wrap_cur = wrap_cur + inf["delta_wrap"]
        if st in (1, 2, 4, 8, 16, 32) or (st > LLOYD_BASE_STEPS and (st - LLOYD_BASE_STEPS) in K_SCHEDULE):
            l0_traj_log.append({
                "step": int(st),
                "mean_shift": float(inf["mean_shift"]),
                "max_shift": float(inf["max_shift"]),
                "vol_cv0_before": float(inf["vol_cv_ddof0_before_step"]),
            })
        if st == LLOYD_BASE_STEPS or (st > LLOYD_BASE_STEPS and (st - LLOYD_BASE_STEPS) in K_SCHEDULE):
            pts_l0_by_step[st] = pts_cur.copy()
            wrap_l0_by_step[st] = wrap_cur.copy()

    pts_l0_32 = pts_l0_by_step[LLOYD_BASE_STEPS]
    wrap_l0_32 = wrap_l0_by_step[LLOYD_BASE_STEPS]
    faces_l0_by_step[LLOYD_BASE_STEPS + k_max] = _build_voronoi_faces_fast(pts_l0_by_step[LLOYD_BASE_STEPS + k_max], Ls_0)

    raw_0_rec, faces_raw_0 = _eval_and_record(pts_raw_0, 0.0, faces=faces_raw_0)
    frz_0_rec, faces_frz_0 = _eval_and_record(pts_l0_32, 0.0, faces=faces_l0_by_step[LLOYD_BASE_STEPS])
    s0_hists: dict[str, Any] = {
        "raw": raw_0_rec,
        "frozen_32": frz_0_rec,
    }
    aged_faces_0: dict[int, dict[str, Any]] = {}
    for k in K_SCHEDULE:
        rec_ak0, f_ak0 = _eval_and_record(
            pts_l0_by_step[LLOYD_BASE_STEPS + k],
            0.0,
            faces=faces_l0_by_step[LLOYD_BASE_STEPS + k],
            ref_faces_s0=faces_frz_0,
            ref_wrap_s0=wrap_l0_by_step[LLOYD_BASE_STEPS + k] - wrap_l0_32,
            ref_label_s0="frozen_32_s0",
        )
        aged_faces_0[k] = f_ak0
        s0_hists[f"aged_frozen_32+{k}"] = rec_ak0
        s0_hists[f"rearranged_32+{k}"] = rec_ak0

    return {
        "seed_id": seed_id,
        "wall_seconds": float(time.monotonic() - t0),
        "pts_raw_0": pts_raw_0,
        "pts_l0_by_step": pts_l0_by_step,
        "wrap_l0_by_step": wrap_l0_by_step,
        "faces_raw_0": faces_raw_0,
        "faces_frz_0": faces_frz_0,
        "aged_faces_0": aged_faces_0,
        "s0_hists": s0_hists,
        "l0_traj_log": l0_traj_log,
        "max_vol_err": float(max_vol_err),
        "max_bis_err": float(max_bis_err),
        "max_cone_err": float(max_cone_err),
        "total_fallback_facets": int(total_fallback_facets),
    }


def _stage1_seed_fresh_s0(seed_id: str) -> dict[str, Any]:
    """
    Stage 1b (8-way parallel alongside Stage 1a): independent end-to-end 32-step
    fresh_box_32(s=0) preparation L_0^{32}(A_0 X) and full all-8-twist optical
    evaluation for every seed, eliminating any circular reuse of frozen_32(s=0).
    """
    t0 = time.monotonic()
    Ls_0 = _box_Ls(0.0)
    L_arr_0 = np.asarray(Ls_0, dtype=np.float64)
    pts_raw_0 = eng.det_uniform_5d(seed_id, N_SITES, Ls_0)
    pts_fb = (pts_raw_0 / L_arr_0[None, :]) * L_arr_0[None, :]
    d_a0 = float(np.max(np.abs(pts_fb - pts_raw_0)))

    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fallback_facets = 0
    for _ in range(1, LLOYD_BASE_STEPS + 1):
        pts_fb, inf, _ = _lloyd_step_exact_5d(pts_fb, Ls_0)
        max_vol_err = max(max_vol_err, inf["total_vol_sum_rel_err"])
        max_bis_err = max(max_bis_err, inf["max_face_bisector_abs_err"])
        max_cone_err = max(max_cone_err, inf["max_hull_cone_rel_err"])
        total_fallback_facets += inf["n_delaunay_fallback"]

    rec_fb_0, _ = _eval_and_record(pts_fb, 0.0)
    return {
        "seed_id": seed_id,
        "wall_seconds": float(time.monotonic() - t0),
        "pts_fb_0": pts_fb,
        "d_a0": float(d_a0),
        "rec_fb_0": rec_fb_0,
        "max_vol_err": float(max_vol_err),
        "max_bis_err": float(max_bis_err),
        "max_cone_err": float(max_cone_err),
        "total_fallback_facets": int(total_fallback_facets),
    }


def _stage2_seed_strain(
    seed_id: str,
    s: float,
    pts_raw_0: np.ndarray,
    pts_l0_by_step: dict[int, np.ndarray],
    wrap_l0_by_step: dict[int, np.ndarray],
    faces_raw_0: dict[str, Any],
    faces_frz_0: dict[str, Any],
    aged_faces_0: dict[int, dict[str, Any]],
) -> dict[str, Any]:
    """Stage 2 (32-way parallel across 8 seeds x 4 nonzero strains): all 13 histories at one (seed, s)."""
    t0 = time.monotonic()
    sk = _skey(s)
    Ls_0 = _box_Ls(0.0)
    L_arr_0 = np.asarray(Ls_0, dtype=np.float64)
    Ls_s = _box_Ls(s)
    L_arr_s = np.asarray(Ls_s, dtype=np.float64)
    pts_l0_32 = pts_l0_by_step[LLOYD_BASE_STEPS]
    wrap_l0_32 = wrap_l0_by_step[LLOYD_BASE_STEPS]
    zero_wrap = np.zeros((N_SITES, 5), dtype=np.int64)
    k_max = max(K_SCHEDULE)

    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fallback_facets = 0

    def _step(pts_in: np.ndarray, Ls_in: tuple[float, ...]) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
        nonlocal max_vol_err, max_bis_err, max_cone_err, total_fallback_facets
        pn, inf, fc = _lloyd_step_exact_5d(pts_in, Ls_in)
        max_vol_err = max(max_vol_err, inf["total_vol_sum_rel_err"])
        max_bis_err = max(max_bis_err, inf["max_face_bisector_abs_err"])
        max_cone_err = max(max_cone_err, inf["max_hull_cone_rel_err"])
        total_fallback_facets += inf["n_delaunay_fallback"]
        return pn, inf, fc

    # 1 & 3. raw (A_s X) + fresh_box_32 (L_s^{32} A_s X)
    pts_raw_s = (pts_raw_0 / L_arr_0[None, :]) * L_arr_s[None, :]
    pts_fb = pts_raw_s.copy()
    wrap_fb = np.zeros((N_SITES, 5), dtype=np.int64)
    fb_log: list[dict[str, Any]] = []
    faces_raw_s: dict[str, Any] | None = None
    for st in range(1, LLOYD_BASE_STEPS + 1):
        pts_fb, inf, fc_cur = _step(pts_fb, Ls_s)
        if st == 1:
            faces_raw_s = fc_cur
        wrap_fb = wrap_fb + inf["delta_wrap"]
        if st in (1, 4, 8, 16, 32):
            fb_log.append({"step": int(st), "mean_shift": float(inf["mean_shift"]), "max_shift": float(inf["max_shift"])})
    rec_raw_s, _ = _eval_and_record(
        pts_raw_s, s, faces=faces_raw_s, ref_faces_s0=faces_raw_0, ref_wrap_s0=zero_wrap, ref_label_s0="raw_s0"
    )

    # 2 & 4b. frozen_32 (A_s L_0^{32} X) + rearranged_32+k (L_s^k A_s L_0^{32} X)
    pts_frz_s = (pts_l0_32 / L_arr_0[None, :]) * L_arr_s[None, :]
    pts_re = pts_frz_s.copy()
    wrap_re = np.zeros((N_SITES, 5), dtype=np.int64)
    re_log: list[dict[str, Any]] = []
    pts_re_by_k: dict[int, np.ndarray] = {}
    wrap_re_by_k: dict[int, np.ndarray] = {}
    faces_re_by_k: dict[int, dict[str, Any]] = {}
    info_re_by_k: dict[int, dict[str, Any]] = {}
    faces_frz_s: dict[str, Any] | None = None
    for k_step in range(1, k_max + 1):
        pts_next, inf, fc_cur = _step(pts_re, Ls_s)
        if k_step == 1:
            faces_frz_s = fc_cur
        elif (k_step - 1) in K_SCHEDULE:
            faces_re_by_k[k_step - 1] = fc_cur
        pts_re = pts_next
        wrap_re = wrap_re + inf["delta_wrap"]
        re_log.append({"k": int(k_step), "mean_shift": float(inf["mean_shift"]), "max_shift": float(inf["max_shift"])})
        if k_step in K_SCHEDULE:
            pts_re_by_k[k_step] = pts_re.copy()
            wrap_re_by_k[k_step] = wrap_re.copy()
            info_re_by_k[k_step] = inf
    faces_re_by_k[k_max] = _build_voronoi_faces_fast(pts_re_by_k[k_max], Ls_s)

    rec_frz_s, faces_frz_s = _eval_and_record(
        pts_frz_s, s, faces=faces_frz_s, ref_faces_s0=faces_frz_0, ref_wrap_s0=zero_wrap, ref_label_s0="frozen_32_s0"
    )
    rel_wrap_fb_vs_frz = wrap_fb - wrap_l0_32
    rec_fb_s, _ = _eval_and_record(
        pts_fb,
        s,
        ref_faces_s0=faces_frz_0,
        ref_wrap_s0=rel_wrap_fb_vs_frz,
        ref_label_s0="frozen_32_s0",
        ref_faces_frozen_s=faces_frz_s,
        ref_wrap_frozen_s=rel_wrap_fb_vs_frz,
    )

    hists_s: dict[str, Any] = {
        "raw": rec_raw_s,
        "frozen_32": rec_frz_s,
        "fresh_box_32": rec_fb_s,
    }
    for k in K_SCHEDULE:
        rec_rk, _ = _eval_and_record(
            pts_re_by_k[k],
            s,
            faces=faces_re_by_k[k],
            ref_faces_s0=faces_frz_0,
            ref_wrap_s0=wrap_re_by_k[k],
            ref_label_s0="frozen_32_s0",
            ref_faces_frozen_s=faces_frz_s,
            ref_wrap_frozen_s=wrap_re_by_k[k],
        )
        rec_rk["rearrange_last_step_mean_shift"] = float(info_re_by_k[k]["mean_shift"])
        rec_rk["rearrange_last_step_max_shift"] = float(info_re_by_k[k]["max_shift"])
        hists_s[f"rearranged_32+{k}"] = rec_rk

    # 4a. aged_frozen_32+k: A_s L_0^{32+k} X
    for k in K_SCHEDULE:
        pts_ak_s = (pts_l0_by_step[LLOYD_BASE_STEPS + k] / L_arr_0[None, :]) * L_arr_s[None, :]
        hists_s[f"aged_frozen_32+{k}"], _ = _eval_and_record(
            pts_ak_s,
            s,
            ref_faces_s0=aged_faces_0[k],
            ref_wrap_s0=zero_wrap,
            ref_label_s0=f"aged_frozen_32+{k}_s0",
            ref_faces_frozen_s=faces_frz_s,
            ref_wrap_frozen_s=wrap_l0_by_step[LLOYD_BASE_STEPS + k] - wrap_l0_32,
        )

    ctrl_cache: dict[str, Any] = {}
    if seed_id in (ARCHIVED_SEEDS[0], FRESH_SEEDS[0]) and abs(abs(s) - 0.05) < 1e-12:
        if seed_id == ARCHIVED_SEEDS[0]:
            ctrl_cache[f"{seed_id}_frozen32_{sk}"] = pts_frz_s.tolist()
        ctrl_cache[f"{seed_id}_freshbox32_{sk}"] = pts_fb.tolist()
        ctrl_cache[f"{seed_id}_rearr16_{sk}"] = pts_re_by_k[k_max].tolist()

    return {
        "seed_id": seed_id,
        "s": float(s),
        "s_key": sk,
        "wall_seconds": float(time.monotonic() - t0),
        "hists_s": hists_s,
        "fresh_shift_log": fb_log,
        "rearr_shift_log": re_log,
        "pts_rearr_p05_k16": pts_re_by_k[k_max].copy() if abs(s - 0.05) < 1e-12 else None,
        "wrap_rearr_p05_k16": wrap_re_by_k[k_max].copy() if abs(s - 0.05) < 1e-12 else None,
        "ctrl_cache": ctrl_cache,
        "max_vol_err": float(max_vol_err),
        "max_bis_err": float(max_bis_err),
        "max_cone_err": float(max_cone_err),
        "total_fallback_facets": int(total_fallback_facets),
    }


def _stage3_seed_reversal(
    seed_id: str,
    branch_name: str,
    pts_rearr_p05_k16: np.ndarray,
    wrap_rearr_p05_k16: np.ndarray,
    faces_frz_0: dict[str, Any],
) -> dict[str, Any]:
    """Stage 3 (16-way parallel across 8 seeds x 2 branches): reversal hysteresis from Y_+."""
    t0 = time.monotonic()
    L_arr_p05 = np.asarray(_box_Ls(+0.05), dtype=np.float64)
    target_s = 0.0 if branch_name == "return_to_0" else -0.05
    target_Ls = _box_Ls(target_s)
    target_L_arr = np.asarray(target_Ls, dtype=np.float64)

    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fallback_facets = 0

    def _step(pts_in: np.ndarray, Ls_in: tuple[float, ...]) -> tuple[np.ndarray, dict[str, Any], dict[str, Any]]:
        nonlocal max_vol_err, max_bis_err, max_cone_err, total_fallback_facets
        pn, inf, fc = _lloyd_step_exact_5d(pts_in, Ls_in)
        max_vol_err = max(max_vol_err, inf["total_vol_sum_rel_err"])
        max_bis_err = max(max_bis_err, inf["max_face_bisector_abs_err"])
        max_cone_err = max(max_cone_err, inf["max_hull_cone_rel_err"])
        total_fallback_facets += inf["n_delaunay_fallback"]
        return pn, inf, fc

    r0_max = max(REV_K_SCHEDULE)
    pts_rv = (pts_rearr_p05_k16 / L_arr_p05[None, :]) * target_L_arr[None, :]
    wrap_rv = wrap_rearr_p05_k16.copy()
    pts_rv_by_k: dict[int, np.ndarray] = {0: pts_rv.copy()}
    wrap_rv_by_k: dict[int, np.ndarray] = {0: wrap_rv.copy()}
    faces_rv_by_k: dict[int, dict[str, Any]] = {}
    info_rv_by_k: dict[int, dict[str, Any]] = {}
    for k_step in range(1, r0_max + 1):
        pts_next, inf, fc_cur = _step(pts_rv, target_Ls)
        if (k_step - 1) in REV_K_SCHEDULE:
            faces_rv_by_k[k_step - 1] = fc_cur
        pts_rv = pts_next
        wrap_rv = wrap_rv + inf["delta_wrap"]
        if k_step in REV_K_SCHEDULE:
            pts_rv_by_k[k_step] = pts_rv.copy()
            wrap_rv_by_k[k_step] = wrap_rv.copy()
            info_rv_by_k[k_step] = inf
    faces_rv_by_k[r0_max] = _build_voronoi_faces_fast(pts_rv_by_k[r0_max], target_Ls)

    branch_out: dict[str, Any] = {}
    for rk in REV_K_SCHEDULE:
        rec_rv, _ = _eval_and_record(
            pts_rv_by_k[rk],
            target_s,
            faces=faces_rv_by_k[rk],
            ref_faces_s0=faces_frz_0,
            ref_wrap_s0=wrap_rv_by_k[rk],
            ref_label_s0="frozen_32_s0",
        )
        if rk > 0:
            rec_rv["last_step_mean_shift"] = float(info_rv_by_k[rk]["mean_shift"])
        branch_out[f"k={rk}"] = rec_rv

    return {
        "seed_id": seed_id,
        "branch_name": branch_name,
        "wall_seconds": float(time.monotonic() - t0),
        "branch_out": branch_out,
        "max_vol_err": float(max_vol_err),
        "max_bis_err": float(max_bis_err),
        "max_cone_err": float(max_cone_err),
        "total_fallback_facets": int(total_fallback_facets),
    }


def _max_optical_Z_diff(rec_a: dict[str, Any], rec_b: dict[str, Any]) -> float:
    max_d = 0.0
    for lbl in TWIST_LABELS:
        for rn in REGS:
            for sp in SECTORS:
                ta = rec_a["twists"][lbl][rn][sp]
                tb = rec_b["twists"][lbl][rn][sp]
                max_d = max(max_d, abs(float(ta["Z_1"]) - float(tb["Z_1"])), abs(float(ta["Z_3"]) - float(tb["Z_3"])))
    return float(max_d)


def _assemble_seed_record(
    st1: dict[str, Any],
    st1_fb0: dict[str, Any],
    st2_by_sk: dict[str, dict[str, Any]],
    st3_by_branch: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Deterministically assemble one seed's complete record from Stages 1a, 1b, 2, and 3."""
    seed_id = st1["seed_id"]
    L_arr_0 = np.asarray(_box_Ls(0.0), dtype=np.float64)
    d_fb_coord = np.abs(st1_fb0["pts_fb_0"] - st1["pts_l0_by_step"][LLOYD_BASE_STEPS])
    d_fb_coord = np.minimum(d_fb_coord, L_arr_0[None, :] - d_fb_coord)
    zero_s_coord_err = float(max(st1_fb0["d_a0"], float(np.max(d_fb_coord))))
    zero_s_opt_err = _max_optical_Z_diff(st1_fb0["rec_fb_0"], st1["s0_hists"]["frozen_32"])
    if zero_s_coord_err > 1e-13 or zero_s_opt_err > 1e-13:
        raise ArithmeticError(
            f"Independent 32-step zero-strain fresh_box identity failed on {seed_id}: "
            f"coord_err={zero_s_coord_err:.3e}, opt_Z_err={zero_s_opt_err:.3e}"
        )

    all_hist_names = (
        ["raw", "frozen_32", "fresh_box_32"]
        + [f"aged_frozen_32+{k}" for k in K_SCHEDULE]
        + [f"rearranged_32+{k}" for k in K_SCHEDULE]
    )
    histories: dict[str, dict[str, Any]] = {}
    for hn in all_hist_names:
        if hn == "fresh_box_32":
            histories[hn] = {"+0.000": st1_fb0["rec_fb_0"]}
        else:
            histories[hn] = {"+0.000": st1["s0_hists"][hn]}
    fresh_shift_logs: dict[str, Any] = {}
    rearr_shift_logs: dict[str, Any] = {}
    ctrl_cache: dict[str, Any] = {}

    max_vol_err = max(st1["max_vol_err"], st1_fb0["max_vol_err"])
    max_bis_err = max(st1["max_bis_err"], st1_fb0["max_bis_err"])
    max_cone_err = max(st1["max_cone_err"], st1_fb0["max_cone_err"])
    total_fb = st1["total_fallback_facets"] + st1_fb0["total_fallback_facets"]
    wall_sum = st1["wall_seconds"] + st1_fb0["wall_seconds"]

    for s in NONZERO_STRAINS:
        sk = _skey(s)
        r2 = st2_by_sk[sk]
        for hn in all_hist_names:
            histories[hn][sk] = r2["hists_s"][hn]
        fresh_shift_logs[sk] = r2["fresh_shift_log"]
        rearr_shift_logs[sk] = r2["rearr_shift_log"]
        ctrl_cache.update(r2["ctrl_cache"])
        max_vol_err = max(max_vol_err, r2["max_vol_err"])
        max_bis_err = max(max_bis_err, r2["max_bis_err"])
        max_cone_err = max(max_cone_err, r2["max_cone_err"])
        total_fb += r2["total_fallback_facets"]
        wall_sum += r2["wall_seconds"]

    reversal_out: dict[str, Any] = {}
    for bname in ("return_to_0", "reverse_to_m05"):
        r3 = st3_by_branch[bname]
        reversal_out[bname] = r3["branch_out"]
        max_vol_err = max(max_vol_err, r3["max_vol_err"])
        max_bis_err = max(max_bis_err, r3["max_bis_err"])
        max_cone_err = max(max_cone_err, r3["max_cone_err"])
        total_fb += r3["total_fallback_facets"]
        wall_sum += r3["wall_seconds"]

    return {
        "seed_id": seed_id,
        "seed_group": "archived_pol4" if seed_id in ARCHIVED_SEEDS else "fresh_heldout",
        "wall_seconds": float(wall_sum),
        "lloyd_conservation": {
            "max_total_vol_sum_rel_err": float(max_vol_err),
            "max_face_bisector_abs_err": float(max_bis_err),
            "max_hull_cone_rel_err": float(max_cone_err),
            "total_delaunay_fallback_facets": int(total_fb),
            "zero_strain_fresh_32step_coord_err": float(zero_s_coord_err),
            "zero_strain_fresh_32step_optical_Z_err": float(zero_s_opt_err),
        },
        "l0_shift_log": st1["l0_traj_log"],
        "fresh_box_shift_logs": fresh_shift_logs,
        "rearrange_shift_logs": rearr_shift_logs,
        "histories": histories,
        "reversal": reversal_out,
        "_ctrl_cache": ctrl_cache if ctrl_cache else None,
    }


def _evaluate_one_seed(seed_id: str) -> dict[str, Any]:
    """Single-seed driver executing the exact same Stage 1a/1b -> 2 -> 3 functions."""
    st1 = _stage1_seed_base_l0(seed_id)
    st1_fb0 = _stage1_seed_fresh_s0(seed_id)
    st2_by_sk: dict[str, dict[str, Any]] = {}
    for s in NONZERO_STRAINS:
        r2 = _stage2_seed_strain(
            seed_id, s, st1["pts_raw_0"], st1["pts_l0_by_step"], st1["wrap_l0_by_step"],
            st1["faces_raw_0"], st1["faces_frz_0"], st1["aged_faces_0"],
        )
        st2_by_sk[r2["s_key"]] = r2
    pts_p05 = st2_by_sk["+0.050"]["pts_rearr_p05_k16"]
    wrap_p05 = st2_by_sk["+0.050"]["wrap_rearr_p05_k16"]
    st3_by_branch = {
        bname: _stage3_seed_reversal(seed_id, bname, pts_p05, wrap_p05, st1["faces_frz_0"])
        for bname in ("return_to_0", "reverse_to_m05")
    }
    return _assemble_seed_record(st1, st1_fb0, st2_by_sk, st3_by_branch)


# ==============================================================================
# 5. UPSTREAM PROBE 58H REPLAY PARITY & COMPLETE ENSEMBLE AGGREGATION
# ==============================================================================


def _stats_with_t_ci(vals: list[float]) -> dict[str, Any]:
    arr = np.asarray(vals, dtype=np.float64)
    n = int(len(arr))
    m = float(np.mean(arr))
    sd = float(np.std(arr, ddof=1)) if n > 1 else 0.0
    se = float(sd / math.sqrt(float(n))) if n > 1 else 0.0
    t_crit = float(spstats.t.ppf(0.975, df=n - 1)) if n > 1 else 0.0
    return {
        "mean": m,
        "se": se,
        "sd": sd,
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "n": n,
        "n_positive": int(np.sum(arr > 0.0)),
        "ci95_t": [float(m - t_crit * se), float(m + t_crit * se)],
        "t_crit_95": t_crit,
    }


def verify_upstream_p58h_parity(seed_records: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Verify upstream Probe 58H payload SHA-256 and exact numerical parity of `raw`
    and `frozen_32` against the archived Probe 58H VR2 values across all 8 seeds,
    all 5 strains, AP5 & 8-sign, both regulators, and all 3 sectors.
    """
    p58h_path = REPO_ROOT / P58H_RESULTS_REL
    if not p58h_path.is_file():
        raise FileNotFoundError(f"Missing upstream Probe 58H archive: {p58h_path}")
    p58h_doc = json.loads(p58h_path.read_text(encoding="utf-8"))
    if p58h_doc.get("payload_sha256") != EXPECTED_P58H_PAYLOAD_SHA256:
        raise ArithmeticError("Upstream Probe 58H payload_sha256 mismatch")
    calc_sha = hashlib.sha256(_canonical_json_bytes(p58h_doc["payload"])).hexdigest()
    if calc_sha != EXPECTED_P58H_PAYLOAD_SHA256:
        raise ArithmeticError("Upstream Probe 58H recomputed digest mismatch")

    p58h_by_seed = {r["seed_id"]: r for r in p58h_doc["payload"]["seeds"]}
    cur_by_seed = {r["seed_id"]: r for r in seed_records}

    max_raw_diff = 0.0
    max_frz_diff = 0.0
    for sid in ALL_SEEDS:
        for h_cur, p_old, is_raw in (("raw", "raw", True), ("frozen_32", "lloyd5d_32", False)):
            for s in STRAINS:
                sk = _skey(s)
                tw_cur = cur_by_seed[sid]["histories"][h_cur][sk]["twists"]
                op_old = p58h_by_seed[sid]["packings"][p_old][sk]["operators"]["VR2"]
                for des, lbls in (("AP5", ["111"]), ("8-sign", list(TWIST_LABELS))):
                    for rn in REGS:
                        for sp in SECTORS:
                            z1_c = float(np.mean([tw_cur[l][rn][sp]["Z_1"] for l in lbls]))
                            z3_c = float(np.mean([tw_cur[l][rn][sp]["Z_3"] for l in lbls]))
                            z1_o = float(op_old[des][rn][sp]["Z_1"])
                            z3_o = float(op_old[des][rn][sp]["Z_3"])
                            d = max(abs(z1_c - z1_o), abs(z3_c - z3_o))
                            if is_raw:
                                max_raw_diff = max(max_raw_diff, d)
                            else:
                                max_frz_diff = max(max_frz_diff, d)

    if max_raw_diff > 1e-10 or max_frz_diff > 1e-8:
        raise ArithmeticError(
            f"Upstream Probe 58H replay parity failed: raw={max_raw_diff:.3e}, frozen_32={max_frz_diff:.3e}"
        )
    return {
        "upstream_p58h_payload_sha256": EXPECTED_P58H_PAYLOAD_SHA256,
        "max_raw_abs_Z_diff": float(max_raw_diff),
        "max_frozen32_abs_Z_diff": float(max_frz_diff),
    }


def _seed_design_slope(
    seed_hist: dict[str, Any], design_lbls: list[str], rn: str, sm: float
) -> tuple[float | None, dict[str, float]]:
    kp, km = _skey(+sm), _skey(-sm)
    z1p = float(np.mean([seed_hist[kp]["twists"][l][rn]["tot"]["Z_1"] for l in design_lbls]))
    z3p = float(np.mean([seed_hist[kp]["twists"][l][rn]["tot"]["Z_3"] for l in design_lbls]))
    z1m = float(np.mean([seed_hist[km]["twists"][l][rn]["tot"]["Z_1"] for l in design_lbls]))
    z3m = float(np.mean([seed_hist[km]["twists"][l][rn]["tot"]["Z_3"] for l in design_lbls]))
    sl = None
    if z1p > 0.0 and z3p > 0.0 and z1m > 0.0 and z3m > 0.0:
        sl = float((math.log(z3p / z1p) - math.log(z3m / z1m)) / (2.0 * sm))
    D_map: dict[str, float] = {}
    for sp in SECTORS:
        ep = float(np.mean([seed_hist[kp]["twists"][l][rn][sp]["E"] for l in design_lbls]))
        em = float(np.mean([seed_hist[km]["twists"][l][rn][sp]["E"] for l in design_lbls]))
        D_map[sp] = float((ep - em) / (2.0 * sm))
    return sl, D_map


def aggregate_results(seed_records: list[dict[str, Any]], cont_refs: dict[str, Any]) -> dict[str, Any]:
    by_seed = {r["seed_id"]: r for r in seed_records}
    groups = {"archived_4": list(ARCHIVED_SEEDS), "fresh_4": list(FRESH_SEEDS), "all_8": list(ALL_SEEDS)}
    all_hist_names = (
        ["raw", "frozen_32", "fresh_box_32"]
        + [f"aged_frozen_32+{k}" for k in K_SCHEDULE]
        + [f"rearranged_32+{k}" for k in K_SCHEDULE]
    )
    designs = {
        "AP5": ["111"],
        "other_7": [l for l in TWIST_LABELS if l != "111"],
        "all_8": list(TWIST_LABELS),
    }

    summary: dict[str, Any] = {"by_group": {}}
    for gname, sids in groups.items():
        g_out: dict[str, Any] = {"histories": {}, "paired_comparisons": {}, "reversal": {}}

        for hname in all_hist_names:
            h_out: dict[str, Any] = {"geometry_summary": {}, "regulators": {}}
            # Geometry summary per strain
            for s in STRAINS:
                sk = _skey(s)
                gs = [by_seed[sid]["histories"][hname][sk]["geometry"] for sid in sids]
                g_rec: dict[str, Any] = {
                    "vol_cv_ddof0": _stats_with_t_ci([x["vol_cv_ddof0"] for x in gs]),
                    "lowest_shell_Sk": _stats_with_t_ci([x["lowest_shell_Sk"] for x in gs]),
                    "min_pair_dist": _stats_with_t_ci([x["min_pair_dist"] for x in gs]),
                    "n_faces": _stats_with_t_ci([float(x["n_faces"]) for x in gs]),
                    "ln_G3_over_G1": _stats_with_t_ci([x["ln_G3_over_G1"] for x in gs]),
                    "ln_l1_over_l3": _stats_with_t_ci([x["ln_l1_over_l3"] for x in gs]),
                    "ln_M4_1_over_M4_3": _stats_with_t_ci([x["ln_M4_1_over_M4_3"] for x in gs]),
                }
                if "flips_vs_s0" in by_seed[sids[0]]["histories"][hname][sk]:
                    g_rec["flip_fraction_vs_s0"] = _stats_with_t_ci(
                        [by_seed[sid]["histories"][hname][sk]["flips_vs_s0"]["flip_fraction"] for sid in sids]
                    )
                if "flips_vs_frozen_32_s" in by_seed[sids[0]]["histories"][hname][sk]:
                    g_rec["flip_fraction_vs_frozen_32_s"] = _stats_with_t_ci(
                        [by_seed[sid]["histories"][hname][sk]["flips_vs_frozen_32_s"]["flip_fraction"] for sid in sids]
                    )
                h_out["geometry_summary"][sk] = g_rec

            for rn in REGS:
                # 1. Per-twist matched-mean slopes & signed D_j
                tw_slopes: dict[str, dict[str, float | None]] = {}
                tw_spread: dict[str, dict[str, float]] = {}
                tw_D: dict[str, dict[str, dict[str, float]]] = {}
                wh_parity: dict[str, dict[str, Any]] = {}
                for sm in STRAIN_MAGS:
                    smk = f"s={sm:.3f}"
                    kp, km = _skey(+sm), _skey(-sm)
                    tw_slopes[smk] = {}
                    tw_D[smk] = {}
                    valid_sls: list[float] = []
                    for l in TWIST_LABELS:
                        z1p = float(np.mean([by_seed[sid]["histories"][hname][kp]["twists"][l][rn]["tot"]["Z_1"] for sid in sids]))
                        z3p = float(np.mean([by_seed[sid]["histories"][hname][kp]["twists"][l][rn]["tot"]["Z_3"] for sid in sids]))
                        z1m = float(np.mean([by_seed[sid]["histories"][hname][km]["twists"][l][rn]["tot"]["Z_1"] for sid in sids]))
                        z3m = float(np.mean([by_seed[sid]["histories"][hname][km]["twists"][l][rn]["tot"]["Z_3"] for sid in sids]))
                        sl_t = float((math.log(z3p / z1p) - math.log(z3m / z1m)) / (2.0 * sm)) if min(z1p, z3p, z1m, z3m) > 0.0 else None
                        tw_slopes[smk][l] = sl_t
                        if sl_t is not None:
                            valid_sls.append(sl_t)
                        tw_D[smk][l] = {}
                        for sp in SECTORS:
                            ep = float(np.mean([by_seed[sid]["histories"][hname][kp]["twists"][l][rn][sp]["E"] for sid in sids]))
                            em = float(np.mean([by_seed[sid]["histories"][hname][km]["twists"][l][rn][sp]["E"] for sid in sids]))
                            tw_D[smk][l][sp] = float((ep - em) / (2.0 * sm))
                    tw_spread[smk] = {
                        "min": float(min(valid_sls)),
                        "max": float(max(valid_sls)),
                        "range": float(max(valid_sls) - min(valid_sls)),
                        "sd_across_8_twists": float(np.std(valid_sls, ddof=1)),
                    }
                    wh_parity[smk] = {
                        sp: _walsh_hadamard_3bit({l: tw_D[smk][l][sp] for l in TWIST_LABELS}) for sp in SECTORS
                    }

                # 2. Pooled designs (AP5, other_7, all_8)
                des_out: dict[str, Any] = {}
                for dname, lbls in designs.items():
                    d_rec: dict[str, Any] = {"by_strain_mag": {}, "zero_strain": {}}
                    # Zero strain
                    z0_vals = {}
                    for sp in SECTORS:
                        z1_s = [float(np.mean([by_seed[sid]["histories"][hname]["+0.000"]["twists"][l][rn][sp]["Z_1"] for l in lbls])) for sid in sids]
                        z3_s = [float(np.mean([by_seed[sid]["histories"][hname]["+0.000"]["twists"][l][rn][sp]["Z_3"] for l in lbls])) for sid in sids]
                        z0_vals[sp] = {"Z_1": _stats_with_t_ci(z1_s), "Z_3": _stats_with_t_ci(z3_s)}
                    aniso_s = [
                        float(
                            np.mean([by_seed[sid]["histories"][hname]["+0.000"]["twists"][l][rn]["tot"]["Z_3"] for l in lbls])
                            / np.mean([by_seed[sid]["histories"][hname]["+0.000"]["twists"][l][rn]["tot"]["Z_1"] for l in lbls])
                            - 1.0
                        )
                        for sid in sids
                    ]
                    z0_tot_m = 0.5 * (z0_vals["tot"]["Z_1"]["mean"] + z0_vals["tot"]["Z_3"]["mean"])
                    z0_bos_m = 0.5 * (z0_vals["bos"]["Z_1"]["mean"] + z0_vals["bos"]["Z_3"]["mean"])
                    z0_ferm_m = 0.5 * (z0_vals["ferm"]["Z_1"]["mean"] + z0_vals["ferm"]["Z_3"]["mean"])
                    zs_blk: dict[str, Any] = {
                        "sectors": z0_vals,
                        "scalar_share": float(z0_bos_m / z0_tot_m),
                        "anisotropy_Z3_over_Z1_minus_1": _stats_with_t_ci(aniso_s),
                    }
                    if rn == "K0_fixed":
                        cm = cont_refs["minimal_paired"]["by_design"][dname]
                        cv = cont_refs["smooth_vr2_ellW_0p65"]["by_design"][dname]
                        zs_blk["over_minimal_cont"] = {
                            "tot": float(z0_tot_m / cm["Z_0_tot"]),
                            "bos": float(z0_bos_m / cm["Z_0_bos"]),
                            "ferm": float(z0_ferm_m / cm["Z_0_ferm"]),
                        }
                        zs_blk["over_smooth_vr2_cont"] = {
                            "tot": float(z0_tot_m / cv["Z_0_tot"]),
                            "bos": float(z0_bos_m / cv["Z_0_bos"]),
                            "ferm": float(z0_ferm_m / cv["Z_0_ferm"]),
                        }
                    d_rec["zero_strain"] = zs_blk

                    for sm in STRAIN_MAGS:
                        smk = f"s={sm:.3f}"
                        kp, km = _skey(+sm), _skey(-sm)
                        # Matched-mean slope
                        z1p_m = float(np.mean([by_seed[sid]["histories"][hname][kp]["twists"][l][rn]["tot"]["Z_1"] for sid in sids for l in lbls]))
                        z3p_m = float(np.mean([by_seed[sid]["histories"][hname][kp]["twists"][l][rn]["tot"]["Z_3"] for sid in sids for l in lbls]))
                        z1m_m = float(np.mean([by_seed[sid]["histories"][hname][km]["twists"][l][rn]["tot"]["Z_1"] for sid in sids for l in lbls]))
                        z3m_m = float(np.mean([by_seed[sid]["histories"][hname][km]["twists"][l][rn]["tot"]["Z_3"] for sid in sids for l in lbls]))
                        sl_matched = float((math.log(z3p_m / z1p_m) - math.log(z3m_m / z1m_m)) / (2.0 * sm))
                        ps_slopes: list[float] = []
                        ps_D: dict[str, list[float]] = {sp: [] for sp in SECTORS}
                        for sid in sids:
                            sl_s, d_s = _seed_design_slope(by_seed[sid]["histories"][hname], lbls, rn, sm)
                            if sl_s is None:
                                raise ArithmeticError(f"Nonpositive total Z for {sid} {hname} {dname} {rn} {smk}")
                            ps_slopes.append(sl_s)
                            for sp in SECTORS:
                                ps_D[sp].append(d_s[sp])
                        d_rec["by_strain_mag"][smk] = {
                            "slope_matched_mean": sl_matched,
                            "slope_per_seed": _stats_with_t_ci(ps_slopes),
                            "per_seed_slopes": ps_slopes,
                            "D_signed": {sp: _stats_with_t_ci(ps_D[sp]) for sp in SECTORS},
                            "Z_plus": {"Z_1": z1p_m, "Z_3": z3p_m},
                            "Z_minus": {"Z_1": z1m_m, "Z_3": z3m_m},
                        }
                    des_out[dname] = d_rec

                h_out["regulators"][rn] = {
                    "per_twist_slopes": tw_slopes,
                    "per_twist_spread": tw_spread,
                    "per_twist_D_signed": tw_D,
                    "walsh_hadamard_parity_D": wh_parity,
                    "by_design": des_out,
                }
            g_out["histories"][hname] = h_out

        # 3. Paired comparisons (K0_fixed & log, AP5 / other_7 / all_8, s=0.025 & s=0.050)
        pair_defs = [
            ("frozen_32_minus_raw", "frozen_32", "raw"),
            ("fresh_box_32_minus_raw", "fresh_box_32", "raw"),
            ("fresh_box_32_minus_frozen_32", "fresh_box_32", "frozen_32"),
        ]
        for k in K_SCHEDULE:
            pair_defs.append((f"rearranged_32+{k}_minus_aged_frozen_32+{k}", f"rearranged_32+{k}", f"aged_frozen_32+{k}"))
            pair_defs.append((f"rearranged_32+{k}_minus_fresh_box_32", f"rearranged_32+{k}", "fresh_box_32"))
            pair_defs.append((f"aged_frozen_32+{k}_minus_frozen_32", f"aged_frozen_32+{k}", "frozen_32"))

        for pname, ha, hb in pair_defs:
            p_rec: dict[str, Any] = {}
            for rn in REGS:
                p_rec[rn] = {}
                for dname, lbls in designs.items():
                    p_rec[rn][dname] = {}
                    for sm in STRAIN_MAGS:
                        smk = f"s={sm:.3f}"
                        dsl: list[float] = []
                        dD: dict[str, list[float]] = {sp: [] for sp in SECTORS}
                        for sid in sids:
                            sa, Da = _seed_design_slope(by_seed[sid]["histories"][ha], lbls, rn, sm)
                            sb, Db = _seed_design_slope(by_seed[sid]["histories"][hb], lbls, rn, sm)
                            if sa is None or sb is None:
                                raise ArithmeticError(f"Missing slope in paired diff {pname}")
                            dsl.append(float(sa - sb))
                            for sp in SECTORS:
                                dD[sp].append(float(Da[sp] - Db[sp]))
                        dtot_stats = _stats_with_t_ci(dD["tot"])
                        dtot_m = float(dtot_stats["mean"])
                        ci_lo, ci_hi = dtot_stats["ci95_t"]
                        denom_excl_zero = bool(ci_lo > 0.0 or ci_hi < 0.0)
                        dsp_frac = float(np.mean(dD["ferm"]) / dtot_m) if abs(dtot_m) > 1e-15 else None
                        p_rec[rn][dname][smk] = {
                            "delta_slope": _stats_with_t_ci(dsl),
                            "delta_D": {sp: _stats_with_t_ci(dD[sp]) for sp in SECTORS},
                            "spinor_share_of_delta_D_tot": dsp_frac,
                            "spinor_share_denominator_ci95_excludes_zero": denom_excl_zero,
                        }
            g_out["paired_comparisons"][pname] = p_rec

        # 4. Strain-reversal hysteresis summary
        rev_sum: dict[str, Any] = {
            "estimator_note": (
                "reverse_to_m05 uses a one-sided log-ratio estimator at s=-0.05 retaining intrinsic seed "
                "anisotropy; fresh_box_32 has 32 Lloyd steps vs 48+k steps on the reversal branch, whereas "
                "aged_frozen_32+16 and rearranged_32+16 have 48 steps."
            ),
            "return_to_0": {},
            "reverse_to_m05": {},
        }
        for rk in REV_K_SCHEDULE:
            rkey = f"k={rk}"
            # Return to s=0: measure anisotropy Z3/Z1 - 1 and E_tot(0) and geometry moments
            gs0 = [by_seed[sid]["reversal"]["return_to_0"][rkey]["geometry"] for sid in sids]
            r0_blk: dict[str, Any] = {
                "ln_G3_over_G1": _stats_with_t_ci([x["ln_G3_over_G1"] for x in gs0]),
                "ln_l1_over_l3": _stats_with_t_ci([x["ln_l1_over_l3"] for x in gs0]),
                "ln_M4_1_over_M4_3": _stats_with_t_ci([x["ln_M4_1_over_M4_3"] for x in gs0]),
                "by_design_K0": {},
            }
            for dname, lbls in designs.items():
                aniso_v: list[float] = []
                etot_v: list[float] = []
                for sid in sids:
                    twd = by_seed[sid]["reversal"]["return_to_0"][rkey]["twists"]
                    z1 = float(np.mean([twd[l]["K0_fixed"]["tot"]["Z_1"] for l in lbls]))
                    z3 = float(np.mean([twd[l]["K0_fixed"]["tot"]["Z_3"] for l in lbls]))
                    aniso_v.append(float(z3 / z1 - 1.0))
                    etot_v.append(float(z3 - z1))
                r0_blk["by_design_K0"][dname] = {
                    "anisotropy_Z3_over_Z1_minus_1": _stats_with_t_ci(aniso_v),
                    "E_tot_at_s0": _stats_with_t_ci(etot_v),
                }
            rev_sum["return_to_0"][rkey] = r0_blk

            # Reverse to s=-0.05: measure log(Z3/Z1)/(-0.05) and differences vs fresh_box_32, aged_frozen_32+16, rearranged_32+16
            gsm = [by_seed[sid]["reversal"]["reverse_to_m05"][rkey]["geometry"] for sid in sids]
            rm_blk: dict[str, Any] = {
                "ln_G3_over_G1": _stats_with_t_ci([x["ln_G3_over_G1"] for x in gsm]),
                "ln_l1_over_l3": _stats_with_t_ci([x["ln_l1_over_l3"] for x in gsm]),
                "by_design_K0": {},
            }
            for dname, lbls in designs.items():
                r_rev_v: list[float] = []
                diff_vs_fresh: list[float] = []
                diff_vs_aged16: list[float] = []
                diff_vs_rearr16: list[float] = []
                for sid in sids:
                    tw_rev = by_seed[sid]["reversal"]["reverse_to_m05"][rkey]["twists"]
                    tw_fb = by_seed[sid]["histories"]["fresh_box_32"]["-0.050"]["twists"]
                    tw_ag = by_seed[sid]["histories"]["aged_frozen_32+16"]["-0.050"]["twists"]
                    tw_re = by_seed[sid]["histories"]["rearranged_32+16"]["-0.050"]["twists"]
                    def _rat(twd: dict[str, Any]) -> float:
                        z1 = float(np.mean([twd[l]["K0_fixed"]["tot"]["Z_1"] for l in lbls]))
                        z3 = float(np.mean([twd[l]["K0_fixed"]["tot"]["Z_3"] for l in lbls]))
                        return float(math.log(z3 / z1) / (-0.05))
                    rv = _rat(tw_rev)
                    r_rev_v.append(rv)
                    diff_vs_fresh.append(float(rv - _rat(tw_fb)))
                    diff_vs_aged16.append(float(rv - _rat(tw_ag)))
                    diff_vs_rearr16.append(float(rv - _rat(tw_re)))
                rm_blk["by_design_K0"][dname] = {
                    "one_sided_slope_at_m05": _stats_with_t_ci(r_rev_v),
                    "diff_vs_fresh_box_32_m05": _stats_with_t_ci(diff_vs_fresh),
                    "diff_vs_aged_frozen_32+16_m05": _stats_with_t_ci(diff_vs_aged16),
                    "diff_vs_rearranged_32+16_m05": _stats_with_t_ci(diff_vs_rearr16),
                }
            rev_sum["reverse_to_m05"][rkey] = rm_blk

        g_out["reversal"] = rev_sum
        summary["by_group"][gname] = g_out

    return summary


# ==============================================================================
# 6. STANDALONE VALIDATION & CLI DRIVER (HASH-BOUND CLEAN CHECKPOINTS)
# ==============================================================================


def _frozen_law_dict() -> dict[str, Any]:
    return {
        "L": L_BOX, "N": N_SITES, "m": M_VAL, "a_cut": A_CUT,
        "ell_W": ELL_W, "r_W": R_W,
        "operator": "VR2",
        "regulators": list(REGS),
        "lloyd_base_steps": LLOYD_BASE_STEPS,
        "k_schedule": list(K_SCHEDULE),
        "reversal_k_schedule": list(REV_K_SCHEDULE),
        "strains": list(STRAINS),
        "twist_labels": list(TWIST_LABELS),
        "archived_seeds": list(ARCHIVED_SEEDS),
        "fresh_seeds": list(FRESH_SEEDS),
        "h_fd_primary": H_FD_PRIMARY,
        "h_fd_check": H_FD_CHECK,
    }


def _checkpoint_key(pilot_sha: str, engine_sha: str, seed_id: str) -> str:
    blob = {
        "probe_version": PROBE58H2A_VERSION,
        "pilot_sha256": pilot_sha,
        "engine_sha256": engine_sha,
        "frozen_law": _frozen_law_dict(),
        "seed_id": seed_id,
    }
    return hashlib.sha256(_canonical_json_bytes(blob)).hexdigest()


def _is_finite_num(x: Any) -> bool:
    return (not isinstance(x, bool)) and isinstance(x, (int, float)) and math.isfinite(float(x))


def _validate_mesh_record(
    rec: Any, expected_s: float, ctx: str, errors: list[str]
) -> None:
    if not isinstance(rec, dict):
        errors.append(f"non-dict mesh record at {ctx}")
        return
    s_rec = rec.get("s")
    if (not _is_finite_num(s_rec)) or abs(float(s_rec) - expected_s) > 1e-15:
        errors.append(f"strain mismatch at {ctx}: got {s_rec}, expected {expected_s}")
    geom = rec.get("geometry")
    if not isinstance(geom, dict):
        errors.append(f"missing geometry at {ctx}")
    else:
        for gk, lim in (
            ("vol_sum_rel_err", 1e-10),
            ("flux_balance_max_err", 1e-10),
            ("fermion_slope_tensor_err", 1e-10),
            ("scalar_slope_tensor_err", 1e-10),
            ("leading_id_max_err", 1e-10),
        ):
            gv = geom.get(gk)
            if (not _is_finite_num(gv)) or float(gv) < 0.0 or float(gv) > lim:
                errors.append(f"geometry audit {gk} failed at {ctx}: {gv}")
        for gk in (
            "n_faces", "nonmin_faces", "vol_cv_ddof0", "vol_cv_ddof1", "vol_ratio_max_over_min",
            "min_pair_dist", "lowest_shell_Sk", "dist_min", "dist_p50", "dist_max",
            "cond_p05", "cond_p50", "cond_p95", "ln_G3_over_G1", "ln_A3_over_A1",
            "ln_l1_over_l3", "ln_M4_1_over_M4_3", "G1", "G3", "leff1", "leff3",
        ):
            if not _is_finite_num(geom.get(gk)):
                errors.append(f"missing/non-finite geometry field {gk} at {ctx}")
        if _is_finite_num(geom.get("n_faces")) and int(geom["n_faces"]) <= 0:
            errors.append(f"nonpositive n_faces at {ctx}")
        if _is_finite_num(geom.get("vol_cv_ddof0")) and float(geom["vol_cv_ddof0"]) <= 0.0:
            errors.append(f"nonpositive vol_cv_ddof0 at {ctx}")
        if _is_finite_num(geom.get("min_pair_dist")) and float(geom["min_pair_dist"]) <= 0.0:
            errors.append(f"nonpositive min_pair_dist at {ctx}")
    tws = rec.get("twists")
    if not isinstance(tws, dict) or set(tws.keys()) != set(TWIST_LABELS):
        errors.append(f"missing/incomplete persisted twists at {ctx}")
        return
    em2s = math.exp(-2.0 * expected_s)
    ep2s = math.exp(+2.0 * expected_s)
    for lbl in TWIST_LABELS:
        trec = tws.get(lbl)
        if not isinstance(trec, dict) or set(trec.keys()) != set(REGS):
            errors.append(f"missing regulators on {ctx} twist {lbl}")
            continue
        for rn in REGS:
            rblk = trec.get(rn)
            if not isinstance(rblk, dict) or set(rblk.keys()) != set(SECTORS):
                errors.append(f"missing sectors on {ctx} twist {lbl} {rn}")
                continue
            vals: dict[str, tuple[float, float, float]] = {}
            ok_sec = True
            for sp in SECTORS:
                sblk = rblk.get(sp)
                if not isinstance(sblk, dict):
                    errors.append(f"non-dict sector {sp} on {ctx} {lbl} {rn}")
                    ok_sec = False
                    continue
                z1, z3, ev = sblk.get("Z_1"), sblk.get("Z_3"), sblk.get("E")
                if not (_is_finite_num(z1) and _is_finite_num(z3) and _is_finite_num(ev)):
                    errors.append(f"non-finite Z/E on {ctx} {lbl} {rn} {sp}")
                    ok_sec = False
                    continue
                fz1, fz3, fev = float(z1), float(z3), float(ev)
                e_calc = em2s * fz3 - ep2s * fz1
                if abs(fev - e_calc) > 1e-12 * max(1.0, abs(fz1), abs(fz3)):
                    errors.append(f"E identity violation on {ctx} {lbl} {rn} {sp}: {fev} vs {e_calc}")
                vals[sp] = (fz1, fz3, fev)
            if ok_sec:
                if (
                    abs(vals["tot"][0] - (vals["bos"][0] + vals["ferm"][0])) > 1e-12 * max(1.0, abs(vals["tot"][0]))
                    or abs(vals["tot"][1] - (vals["bos"][1] + vals["ferm"][1])) > 1e-12 * max(1.0, abs(vals["tot"][1]))
                ):
                    errors.append(f"Z_tot != Z_bos + Z_ferm on {ctx} {lbl} {rn}")


def validate_results_doc(doc: dict[str, Any]) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not isinstance(doc, dict):
        return False, ["top-level document must be a JSON object"]
    if doc.get("probe_version") != PROBE58H2A_VERSION:
        errors.append("probe_version mismatch")
    payload = doc.get("payload")
    if not isinstance(payload, dict):
        return False, ["missing payload"]
    try:
        calc_sha = hashlib.sha256(_canonical_json_bytes(payload)).hexdigest()
    except (TypeError, ValueError) as exc:
        return False, [f"payload non-canonicalizable: {exc}"]
    if calc_sha != doc.get("payload_sha256"):
        errors.append("payload_sha256 mismatch")

    if payload.get("probe_version") != PROBE58H2A_VERSION:
        errors.append("payload probe_version mismatch")
    if payload.get("engine_version") != EXPECTED_ENGINE_VERSION:
        errors.append("engine_version mismatch")
    if payload.get("engine_script_sha256") != EXPECTED_ENGINE_SHA256:
        errors.append("engine_script_sha256 mismatch")
    cur_pilot_sha = _sha256_file(pathlib.Path(__file__).resolve())
    if payload.get("pilot_script_sha256") != cur_pilot_sha:
        errors.append("pilot_script_sha256 missing or does not match current diagnostic script")
    if payload.get("frozen_law") != _frozen_law_dict():
        errors.append("frozen_law mismatch")

    # Recompute continuum references independently from first principles and verify exact match
    cont = payload.get("continuum_references")
    if not isinstance(cont, dict):
        errors.append("missing continuum_references")
    else:
        for fk, lim in (
            ("k0_deriv_fd_rel_err", 1e-6),
            ("proper_time_quad_rel_160_vs_224", 1e-11),
            ("vr2_ferm_nmax_rel_5_vs_6", 1e-11),
            ("minimal_max_log_ratio_err", 1e-12),
            ("vr2_max_abs_diff_vs_gpt_table", 1e-3),
        ):
            val = cont.get(fk)
            if (not _is_finite_num(val)) or float(val) > lim:
                errors.append(f"continuum check failed for {fk}: {val}")
        fb = cont.get("vr2_fourier_block_check")
        if not isinstance(fb, dict) or not _is_finite_num(fb.get("max_rel_err")) or float(fb["max_rel_err"]) > 1e-6:
            errors.append("smooth VR2 Fourier block check failed")
        elif not isinstance(fb.get("cases"), list) or len(fb["cases"]) < 16:
            errors.append("smooth VR2 Fourier block cases incomplete")
        else:
            case_max = max(float(c["rel_err"]) for c in fb["cases"] if isinstance(c, dict) and _is_finite_num(c.get("rel_err")))
            if abs(case_max - float(fb["max_rel_err"])) > 1e-15:
                errors.append("smooth VR2 Fourier block max_rel_err disagrees with cases")
        try:
            re_cont = compute_continuum_references()
            if hashlib.sha256(_canonical_json_bytes(re_cont)).hexdigest() != hashlib.sha256(
                _canonical_json_bytes(cont)
            ).hexdigest():
                errors.append("continuum_references disagrees with live first-principles recomputation")
        except Exception as exc:
            errors.append(f"continuum recomputation failed: {exc}")

    # Strict controls check including exact case identities and uniqueness
    ctrl = payload.get("controls")
    if not isinstance(ctrl, dict):
        errors.append("missing controls")
    else:
        if ctrl.get("passed") is not True:
            errors.append("expanded controls not passed")
        req_ctrl_nums = (
            "max_analytic_vs_fd_abs_diff",
            "max_fd_step_rel_diff",
            "pure_gauge_analytic_max_abs_Z",
            "pure_gauge_fd_max_abs_Z",
            "broken_midpoint_analytic_min_abs_Z_K0_sec",
            "broken_midpoint_fd_min_abs_Z_K0_sec",
            "broken_over_pure_ratio",
            "gamma_evenness_max_abs_diff",
        )
        if not all(_is_finite_num(ctrl.get(k)) for k in req_ctrl_nums):
            errors.append("non-numeric control summary fields")
        else:
            if float(ctrl["max_analytic_vs_fd_abs_diff"]) >= 1e-10:
                errors.append("analytic vs FD parity exceeded 1e-10")
            if float(ctrl["max_fd_step_rel_diff"]) >= 1e-7:
                errors.append("FD step-halving rel diff exceeded 1e-7")
            pure_max = max(float(ctrl["pure_gauge_analytic_max_abs_Z"]), float(ctrl["pure_gauge_fd_max_abs_Z"]))
            brk_min = min(float(ctrl["broken_midpoint_analytic_min_abs_Z_K0_sec"]), float(ctrl["broken_midpoint_fd_min_abs_Z_K0_sec"]))
            if pure_max >= 1e-10:
                errors.append("pure gauge null exceeded 1e-10")
            if brk_min <= 1e-6:
                errors.append("broken midpoint control below 1e-6")
            if float(ctrl["broken_over_pure_ratio"]) <= 1e4 or abs(float(ctrl["broken_over_pure_ratio"]) - brk_min / max(pure_max, 1e-30)) > 1e-6 * max(1.0, float(ctrl["broken_over_pure_ratio"])):
                errors.append("broken-over-pure ratio invalid or inconsistent")
            if float(ctrl["gamma_evenness_max_abs_diff"]) >= 1e-12:
                errors.append("evenness diff exceeded 1e-12")

            exp_all_keys = {
                (cname, round(float(spec["s"]), 6), tw_lbl)
                for cname, spec in EXPECTED_CONTROL_SPECS.items()
                for tw_lbl in spec["twists"]
            }
            exp_fd_keys = {
                (cname, round(float(spec["s"]), 6), tw_lbl)
                for cname, spec in EXPECTED_CONTROL_SPECS.items()
                if spec["run_fd_gauge"]
                for tw_lbl in spec["twists"]
            }
            exp_ev_keys = {
                (cname, round(float(spec["s"]), 6), tw_lbl)
                for cname, spec in EXPECTED_CONTROL_SPECS.items()
                if spec["run_evenness"]
                for tw_lbl in spec["twists"]
            }

            def _case_key(c: Any) -> tuple[str, float, str] | None:
                if not isinstance(c, dict):
                    return None
                cn, sv, twl = c.get("case"), c.get("s"), c.get("twist")
                if not isinstance(cn, str) or not _is_finite_num(sv) or not isinstance(twl, str):
                    return None
                return (cn, round(float(sv), 6), twl)

            af_cases = ctrl.get("analytic_vs_fd_cases")
            g_cases = ctrl.get("gauge_cases")
            ev_cases = ctrl.get("evenness_cases")
            if not isinstance(af_cases, list) or len(af_cases) != len(exp_all_keys):
                errors.append("analytic_vs_fd_cases count mismatch")
            else:
                keys_af = [_case_key(c) for c in af_cases]
                if set(keys_af) != exp_all_keys or not all(_is_finite_num(c.get("max_abs_diff")) for c in af_cases):
                    errors.append("analytic_vs_fd_cases identities or values invalid")
                else:
                    re_af = max(float(c["max_abs_diff"]) for c in af_cases)
                    if abs(re_af - float(ctrl["max_analytic_vs_fd_abs_diff"])) > 1e-15:
                        errors.append("analytic_vs_fd summary disagrees with case list")

            if not isinstance(g_cases, list) or len(g_cases) != len(exp_all_keys):
                errors.append("gauge_cases count mismatch")
            else:
                keys_g = [_case_key(c) for c in g_cases]
                if set(keys_g) != exp_all_keys or not all(
                    _is_finite_num(c.get("pure_an_max")) and _is_finite_num(c.get("broken_an_min_k0_sec")) for c in g_cases
                ):
                    errors.append("gauge_cases identities or analytic values invalid")
                else:
                    fd_keys_seen = {
                        _case_key(c)
                        for c in g_cases
                        if _is_finite_num(c.get("pure_fd_max")) and _is_finite_num(c.get("broken_fd_min_k0_sec"))
                    }
                    if fd_keys_seen != exp_fd_keys:
                        errors.append("nonaffine FD gauge control case identities mismatch")
                    else:
                        re_pgan = max(float(c["pure_an_max"]) for c in g_cases)
                        re_bkan = min(float(c["broken_an_min_k0_sec"]) for c in g_cases)
                        re_pgfd = max(float(c["pure_fd_max"]) for c in g_cases if _is_finite_num(c.get("pure_fd_max")))
                        re_bkfd = min(float(c["broken_fd_min_k0_sec"]) for c in g_cases if _is_finite_num(c.get("broken_fd_min_k0_sec")))
                        if (
                            abs(re_pgan - float(ctrl["pure_gauge_analytic_max_abs_Z"])) > 1e-15
                            or abs(re_bkan - float(ctrl["broken_midpoint_analytic_min_abs_Z_K0_sec"])) > 1e-15
                            or abs(re_pgfd - float(ctrl["pure_gauge_fd_max_abs_Z"])) > 1e-15
                            or abs(re_bkfd - float(ctrl["broken_midpoint_fd_min_abs_Z_K0_sec"])) > 1e-15
                        ):
                            errors.append("gauge control summary disagrees with case list")

            if not isinstance(ev_cases, list) or len(ev_cases) != len(exp_ev_keys):
                errors.append("evenness_cases count mismatch")
            else:
                keys_ev = [_case_key(c) for c in ev_cases]
                if set(keys_ev) != exp_ev_keys or not all(_is_finite_num(c.get("max_abs_diff")) for c in ev_cases):
                    errors.append("evenness_cases identities or values invalid")
                else:
                    re_ev = max(float(c["max_abs_diff"]) for c in ev_cases)
                    if abs(re_ev - float(ctrl["gamma_evenness_max_abs_diff"])) > 1e-15:
                        errors.append("evenness summary disagrees with case list")

    up = payload.get("upstream_p58h_parity")
    if not isinstance(up, dict):
        errors.append("missing upstream_p58h_parity")
    else:
        if up.get("upstream_p58h_payload_sha256") != EXPECTED_P58H_PAYLOAD_SHA256:
            errors.append("upstream Probe 58H sha mismatch")
        if (
            not _is_finite_num(up.get("max_raw_abs_Z_diff"))
            or not _is_finite_num(up.get("max_frozen32_abs_Z_diff"))
            or float(up["max_raw_abs_Z_diff"]) > 1e-10
            or float(up["max_frozen32_abs_Z_diff"]) > 1e-8
        ):
            errors.append("upstream Probe 58H replay parity exceeded threshold")

    seeds = payload.get("seeds")
    all_req_hists = (
        ["raw", "frozen_32", "fresh_box_32"]
        + [f"aged_frozen_32+{k}" for k in K_SCHEDULE]
        + [f"rearranged_32+{k}" for k in K_SCHEDULE]
    )
    req_skeys = {_skey(s): float(s) for s in STRAINS}
    if not isinstance(seeds, list) or len(seeds) != len(ALL_SEEDS):
        errors.append(f"unexpected seed count: {len(seeds) if isinstance(seeds, list) else type(seeds).__name__}")
    else:
        seen_sids = [r.get("seed_id") for r in seeds if isinstance(r, dict)]
        if seen_sids != list(ALL_SEEDS):
            errors.append("seed_id ordering or membership mismatch")
        for r in seeds:
            if not isinstance(r, dict):
                errors.append("non-dict seed record")
                continue
            sid = r.get("seed_id")
            exp_group = "archived_pol4" if sid in ARCHIVED_SEEDS else "fresh_heldout"
            if r.get("seed_group") != exp_group:
                errors.append(f"seed_group mismatch on {sid}: got {r.get('seed_group')}, expected {exp_group}")
            lc = r.get("lloyd_conservation", {})
            if (
                not isinstance(lc, dict)
                or not _is_finite_num(lc.get("max_total_vol_sum_rel_err"))
                or not _is_finite_num(lc.get("max_face_bisector_abs_err"))
                or not _is_finite_num(lc.get("max_hull_cone_rel_err"))
                or not _is_finite_num(lc.get("total_delaunay_fallback_facets"))
                or not _is_finite_num(lc.get("zero_strain_fresh_32step_coord_err"))
                or not _is_finite_num(lc.get("zero_strain_fresh_32step_optical_Z_err"))
                or float(lc["max_total_vol_sum_rel_err"]) > 1e-10
                or float(lc["max_face_bisector_abs_err"]) > 1e-10
                or float(lc["max_hull_cone_rel_err"]) > 1e-9
                or int(lc["total_delaunay_fallback_facets"]) < 0
                or float(lc["zero_strain_fresh_32step_coord_err"]) > 1e-13
                or float(lc["zero_strain_fresh_32step_optical_Z_err"]) > 1e-13
            ):
                errors.append(f"Lloyd conservation or independent 32-step zero-strain identity failed on {sid}")
            hists = r.get("histories", {})
            if not isinstance(hists, dict):
                errors.append(f"missing histories on {sid}")
                continue
            for req_h in all_req_hists:
                hblk = hists.get(req_h)
                if not isinstance(hblk, dict) or set(hblk.keys()) != set(req_skeys.keys()):
                    errors.append(f"missing/incomplete history {req_h} on {sid}")
                    continue
                for sk, sval in req_skeys.items():
                    _validate_mesh_record(hblk.get(sk), sval, f"{sid}.{req_h}[{sk}]", errors)
            if (
                isinstance(hists.get("frozen_32"), dict)
                and isinstance(hists.get("fresh_box_32"), dict)
                and isinstance(hists["frozen_32"].get("+0.000"), dict)
                and isinstance(hists["fresh_box_32"].get("+0.000"), dict)
                and not errors
            ):
                opt_d = _max_optical_Z_diff(hists["frozen_32"]["+0.000"], hists["fresh_box_32"]["+0.000"])
                if opt_d > 1e-13:
                    errors.append(f"zero-strain fresh_box_32 optical Z disagrees with frozen_32 on {sid}: {opt_d:.3e}")
                elif abs(opt_d - float(lc["zero_strain_fresh_32step_optical_Z_err"])) > 1e-15:
                    errors.append(f"zero_strain_fresh_32step_optical_Z_err mismatch on {sid}")
            rev = r.get("reversal", {})
            req_rkeys = {f"k={rk}" for rk in REV_K_SCHEDULE}
            if (
                not isinstance(rev, dict)
                or set(rev.keys()) != {"return_to_0", "reverse_to_m05"}
                or not isinstance(rev.get("return_to_0"), dict)
                or not isinstance(rev.get("reverse_to_m05"), dict)
                or set(rev["return_to_0"].keys()) != req_rkeys
                or set(rev["reverse_to_m05"].keys()) != req_rkeys
            ):
                errors.append(f"missing/incomplete reversal records on {sid}")
            else:
                for bname, bs in (("return_to_0", 0.0), ("reverse_to_m05", -0.05)):
                    for rkey in req_rkeys:
                        _validate_mesh_record(rev[bname].get(rkey), bs, f"{sid}.reversal.{bname}[{rkey}]", errors)

        # Independently recompute upstream Probe 58H parity and verify exact agreement
        if not errors and isinstance(up, dict):
            try:
                re_up = verify_upstream_p58h_parity(seeds)
                if hashlib.sha256(_canonical_json_bytes(re_up)).hexdigest() != hashlib.sha256(
                    _canonical_json_bytes(up)
                ).hexdigest():
                    errors.append("upstream_p58h_parity disagrees with live recomputation against upstream Probe 58H")
            except Exception as exc:
                errors.append(f"upstream Probe 58H parity recomputation failed: {exc}")

        # Recompute ensemble summary from archived seeds and verify exact agreement
        if not errors and isinstance(cont, dict):
            try:
                re_sum = aggregate_results(seeds, cont)
                if hashlib.sha256(_canonical_json_bytes(re_sum)).hexdigest() != hashlib.sha256(
                    _canonical_json_bytes(payload.get("ensemble_summary", {}))
                ).hexdigest():
                    errors.append("ensemble_summary disagrees with recomputation from archived seeds")
            except Exception as exc:
                errors.append(f"ensemble recomputation failed: {exc}")

    return len(errors) == 0, errors


def run_diagnostic(
    workers: int,
    out_json: pathlib.Path,
    checkpoint_dir: pathlib.Path | None = None,
    progress_file: pathlib.Path | None = None,
) -> dict[str, Any]:
    t_start = time.monotonic()

    def _log_prog(msg: str) -> None:
        if progress_file is not None:
            progress_file.parent.mkdir(parents=True, exist_ok=True)
            with progress_file.open("a", encoding="utf-8") as fh:
                fh.write(f"[{time.monotonic() - t_start:7.1f}s] {msg}\n")

    engine_path = HERE / "probe58_optics_engine.py"
    pilot_path = pathlib.Path(__file__).resolve()
    engine_sha = _sha256_file(engine_path)
    pilot_sha = _sha256_file(pilot_path)
    if eng.OPTICS_ENGINE_VERSION != EXPECTED_ENGINE_VERSION or engine_sha != EXPECTED_ENGINE_SHA256:
        raise ArithmeticError(
            f"Unexpected optics engine version/hash: {eng.OPTICS_ENGINE_VERSION} / {engine_sha}"
        )

    _log_prog(f"START workers={workers}")
    cont_refs = compute_continuum_references()
    _log_prog("CONTINUUM_REFERENCES_DONE")

    if checkpoint_dir is not None:
        checkpoint_dir.mkdir(parents=True, exist_ok=True)

    seed_res_by_id: dict[str, dict[str, Any]] = {}
    todo_seeds: list[str] = []
    for sid in ALL_SEEDS:
        ck_key = _checkpoint_key(pilot_sha, engine_sha, sid)
        if checkpoint_dir is not None:
            ck_path = checkpoint_dir / f"{sid}_{ck_key[:16]}.json"
            if ck_path.is_file():
                cached = json.loads(ck_path.read_text(encoding="utf-8"))
                if cached.get("checkpoint_key") == ck_key and isinstance(cached.get("record"), dict):
                    seed_res_by_id[sid] = cached["record"]
                    continue
        todo_seeds.append(sid)

    if todo_seeds:
        max_w = max(1, int(workers))
        with concurrent.futures.ProcessPoolExecutor(max_workers=max_w) as ex:
            # Stage 1: Base L_0 (0 -> 48) + independent 32-step fresh_box_32(s=0) in parallel (16 tasks!)
            _log_prog(f"STAGE1_START seeds={len(todo_seeds)} tasks={2 * len(todo_seeds)}")
            st1_by_sid: dict[str, dict[str, Any]] = {}
            st1_fb0_by_sid: dict[str, dict[str, Any]] = {}
            f1_map: dict[concurrent.futures.Future[dict[str, Any]], tuple[str, str]] = {}
            for sid in todo_seeds:
                f1_map[ex.submit(_stage1_seed_base_l0, sid)] = (sid, "base_l0")
                f1_map[ex.submit(_stage1_seed_fresh_s0, sid)] = (sid, "fresh_s0")
            done1 = 0
            tot1 = len(f1_map)
            for fut in concurrent.futures.as_completed(f1_map):
                sid, kind = f1_map[fut]
                res1 = fut.result()
                if kind == "base_l0":
                    st1_by_sid[sid] = res1
                else:
                    st1_fb0_by_sid[sid] = res1
                done1 += 1
                _log_prog(f"STAGE1_DONE {sid} {kind} ({done1}/{tot1}, {res1['wall_seconds']:.1f}s)")

            # Stage 2: All (seed, nonzero_s) pairs in parallel (up to 8 x 4 = 32 parallel tasks!)
            _log_prog(f"STAGE2_START tasks={len(todo_seeds) * len(NONZERO_STRAINS)}")
            st2_by_sid: dict[str, dict[str, dict[str, Any]]] = {sid: {} for sid in todo_seeds}
            f2_map: dict[concurrent.futures.Future[dict[str, Any]], tuple[str, str]] = {}
            for sid in todo_seeds:
                r1 = st1_by_sid[sid]
                for s in NONZERO_STRAINS:
                    fut = ex.submit(
                        _stage2_seed_strain,
                        sid, s, r1["pts_raw_0"], r1["pts_l0_by_step"], r1["wrap_l0_by_step"],
                        r1["faces_raw_0"], r1["faces_frz_0"], r1["aged_faces_0"],
                    )
                    f2_map[fut] = (sid, _skey(s))
            done2 = 0
            tot2 = len(f2_map)
            for fut in concurrent.futures.as_completed(f2_map):
                sid, sk = f2_map[fut]
                r2 = fut.result()
                st2_by_sid[sid][sk] = r2
                done2 += 1
                _log_prog(f"STAGE2_DONE {sid} s={sk} ({done2}/{tot2}, {r2['wall_seconds']:.1f}s)")

            # Stage 3: All (seed, reversal_branch) pairs in parallel (up to 8 x 2 = 16 parallel tasks)
            _log_prog(f"STAGE3_START tasks={len(todo_seeds) * 2}")
            st3_by_sid: dict[str, dict[str, dict[str, Any]]] = {sid: {} for sid in todo_seeds}
            f3_map: dict[concurrent.futures.Future[dict[str, Any]], tuple[str, str]] = {}
            for sid in todo_seeds:
                pts_p05 = st2_by_sid[sid]["+0.050"]["pts_rearr_p05_k16"]
                wrap_p05 = st2_by_sid[sid]["+0.050"]["wrap_rearr_p05_k16"]
                faces_frz_0 = st1_by_sid[sid]["faces_frz_0"]
                for bname in ("return_to_0", "reverse_to_m05"):
                    fut = ex.submit(_stage3_seed_reversal, sid, bname, pts_p05, wrap_p05, faces_frz_0)
                    f3_map[fut] = (sid, bname)
            done3 = 0
            tot3 = len(f3_map)
            for fut in concurrent.futures.as_completed(f3_map):
                sid, bname = f3_map[fut]
                r3 = fut.result()
                st3_by_sid[sid][bname] = r3
                done3 += 1
                _log_prog(f"STAGE3_DONE {sid} {bname} ({done3}/{tot3}, {r3['wall_seconds']:.1f}s)")

            for sid in todo_seeds:
                rec = _assemble_seed_record(st1_by_sid[sid], st1_fb0_by_sid[sid], st2_by_sid[sid], st3_by_sid[sid])
                seed_res_by_id[sid] = rec
                if checkpoint_dir is not None:
                    ck_key = _checkpoint_key(pilot_sha, engine_sha, sid)
                    ck_path = checkpoint_dir / f"{sid}_{ck_key[:16]}.json"
                    ck_path.write_text(
                        json.dumps({"checkpoint_key": ck_key, "record": rec}, sort_keys=True, allow_nan=False),
                        encoding="utf-8",
                    )

    seed_records = [seed_res_by_id[sid] for sid in ALL_SEEDS]

    _log_prog("CONTROLS_START")
    # Build expanded control suite spanning archived s0 + fresh s0, both signs of s, affine + nonaffine moved meshes
    c_s0 = seed_res_by_id[ARCHIVED_SEEDS[0]]["_ctrl_cache"]
    c_f0 = seed_res_by_id[FRESH_SEEDS[0]]["_ctrl_cache"]
    control_meshes = {
        "s0_frozen32_p05": {
            "pts": c_s0[f"{ARCHIVED_SEEDS[0]}_frozen32_+0.050"], "s": +0.05,
            "twists": ["111", "000"], "run_fd_gauge": False, "run_evenness": False,
        },
        "s0_freshbox32_p05": {
            "pts": c_s0[f"{ARCHIVED_SEEDS[0]}_freshbox32_+0.050"], "s": +0.05,
            "twists": ["111", "001"], "run_fd_gauge": True, "run_evenness": True,
        },
        "s0_freshbox32_m05": {
            "pts": c_s0[f"{ARCHIVED_SEEDS[0]}_freshbox32_-0.050"], "s": -0.05,
            "twists": ["111", "100"], "run_fd_gauge": True, "run_evenness": True,
        },
        "s0_rearr16_p05": {
            "pts": c_s0[f"{ARCHIVED_SEEDS[0]}_rearr16_+0.050"], "s": +0.05,
            "twists": ["111", "001"], "run_fd_gauge": True, "run_evenness": True,
        },
        "fresh0_rearr16_m05": {
            "pts": c_f0[f"{FRESH_SEEDS[0]}_rearr16_-0.050"], "s": -0.05,
            "twists": ["111", "001"], "run_fd_gauge": True, "run_evenness": True,
        },
    }
    controls = run_expanded_controls(control_meshes)
    _log_prog("CONTROLS_DONE")
    upstream_parity = verify_upstream_p58h_parity(seed_records)
    _log_prog("UPSTREAM_PARITY_DONE")

    clean_seeds = [{k: v for k, v in r.items() if k not in ("wall_seconds", "_ctrl_cache")} for r in seed_records]
    ens_summary = aggregate_results(clean_seeds, cont_refs)

    telemetry = {
        "total_wall_seconds": float(time.monotonic() - t_start),
        "workers": int(workers),
        "seed_wall_seconds": {r["seed_id"]: float(r["wall_seconds"]) for r in seed_records},
    }
    payload = {
        "probe_version": PROBE58H2A_VERSION,
        "engine_version": eng.OPTICS_ENGINE_VERSION,
        "engine_script_sha256": engine_sha,
        "pilot_script_sha256": pilot_sha,
        "frozen_law": _frozen_law_dict(),
        "continuum_references": cont_refs,
        "controls": controls,
        "upstream_p58h_parity": upstream_parity,
        "ensemble_summary": ens_summary,
        "seeds": clean_seeds,
    }
    payload_sha256 = hashlib.sha256(_canonical_json_bytes(payload)).hexdigest()
    doc = {
        "probe_version": PROBE58H2A_VERSION,
        "payload_sha256": payload_sha256,
        "telemetry": telemetry,
        "payload": payload,
    }
    ok, errs = validate_results_doc(doc)
    if not ok:
        raise ArithmeticError(f"Self-validation failed: {errs}")

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    _log_prog(f"COMPLETE payload_sha256={payload_sha256}")
    return doc


def _print_summary(doc: dict[str, Any]) -> None:
    p = doc["payload"]
    c = p["continuum_references"]
    ctrl = p["controls"]
    up = p["upstream_p58h_parity"]
    g8 = p["ensemble_summary"]["by_group"]["all_8"]

    print(f"PROBE58H2A_VERSION={p['probe_version']} ENGINE={p['engine_version']} PAYLOAD_SHA256={doc['payload_sha256']}")
    print(
        f"CONTINUUM_AUDIT: deriv={c['k0_deriv_fd_rel_err']:.2e} quad={c['proper_time_quad_rel_160_vs_224']:.2e} "
        f"min_log={c['minimal_max_log_ratio_err']:.2e} vr2_nmax={c['vr2_ferm_nmax_rel_5_vs_6']:.2e} "
        f"vr2_block={c['vr2_fourier_block_check']['max_rel_err']:.2e} vs_gpt={c['vr2_max_abs_diff_vs_gpt_table']:.2e}"
    )
    print(
        f"CONTROLS_AUDIT: passed={ctrl['passed']} an_vs_fd={ctrl['max_analytic_vs_fd_abs_diff']:.2e} "
        f"pure_an={ctrl['pure_gauge_analytic_max_abs_Z']:.2e} pure_fd={ctrl['pure_gauge_fd_max_abs_Z']:.2e} "
        f"broken_min={min(ctrl['broken_midpoint_analytic_min_abs_Z_K0_sec'], ctrl['broken_midpoint_fd_min_abs_Z_K0_sec']):.2e} "
        f"even={ctrl['gamma_evenness_max_abs_diff']:.2e}"
    )
    print(
        f"UPSTREAM_P58H_PARITY: raw_max_dZ={up['max_raw_abs_Z_diff']:.2e} "
        f"frozen32_max_dZ={up['max_frozen32_abs_Z_diff']:.2e}"
    )
    max_z0_c = max(float(s["lloyd_conservation"]["zero_strain_fresh_32step_coord_err"]) for s in p["seeds"])
    max_z0_o = max(float(s["lloyd_conservation"]["zero_strain_fresh_32step_optical_Z_err"]) for s in p["seeds"])
    print(f"ZERO_STRAIN_FRESH_32STEP_AUDIT (8 seeds): max_coord_err={max_z0_c:.2e} max_optical_Z_err={max_z0_o:.2e}")
    print("CONTINUUM_TARGETS_K0 (s=0.050):")
    for mkey, mlbl in (("minimal_paired", "MINIMAL"), ("smooth_vr2_ellW_0p65", "SMOOTH_VR2")):
        bd = c[mkey]["by_design"]
        print(
            f"  {mlbl:10s} | AP5: sl={bd['AP5']['slopes']['s=0.050']:.4f} Z0={bd['AP5']['Z_0_tot']:.6f} "
            f"1e3*D=({1e3*bd['AP5']['D_signed']['s=0.050']['bos']:+.4f},{1e3*bd['AP5']['D_signed']['s=0.050']['ferm']:+.4f},{1e3*bd['AP5']['D_signed']['s=0.050']['tot']:+.4f}) | "
            f"8-sign: sl={bd['all_8']['slopes']['s=0.050']:.4f} Z0={bd['all_8']['Z_0_tot']:.6f} "
            f"1e3*D=({1e3*bd['all_8']['D_signed']['s=0.050']['bos']:+.4f},{1e3*bd['all_8']['D_signed']['s=0.050']['ferm']:+.4f},{1e3*bd['all_8']['D_signed']['s=0.050']['tot']:+.4f})"
        )

    print("HISTORIES_ALL8_K0_FIXED (VR2, s=0.050):")
    order = (
        ["raw", "frozen_32", "fresh_box_32"]
        + [f"aged_frozen_32+{k}" for k in K_SCHEDULE]
        + [f"rearranged_32+{k}" for k in K_SCHEDULE]
    )
    for hname in order:
        reg = g8["histories"][hname]["regulators"]["K0_fixed"]
        d8 = reg["by_design"]["all_8"]["by_strain_mag"]["s=0.050"]
        d8_025 = reg["by_design"]["all_8"]["by_strain_mag"]["s=0.025"]
        dap = reg["by_design"]["AP5"]["by_strain_mag"]["s=0.050"]
        do7 = reg["by_design"]["other_7"]["by_strain_mag"]["s=0.050"]
        sp8 = reg["per_twist_spread"]["s=0.050"]
        wh = reg["walsh_hadamard_parity_D"]["s=0.050"]["tot"]["single_axis_13_frac_of_ap5"]
        gp = g8["histories"][hname]["geometry_summary"]["+0.050"]
        lnG = gp["ln_G3_over_G1"]["mean"] / 0.05
        wh_s = "None" if wh is None else f"{100.0*wh:.1f}%"
        print(
            f"  {hname:18s} | 8-sign(.025/.050)={d8_025['slope_matched_mean']:+.4f}/{d8['slope_matched_mean']:+.4f} "
            f"1e3*D8=({1e3*d8['D_signed']['bos']['mean']:+.3f},{1e3*d8['D_signed']['ferm']['mean']:+.3f},{1e3*d8['D_signed']['tot']['mean']:+.3f}) | "
            f"AP5={dap['slope_matched_mean']:+.4f} o7={do7['slope_matched_mean']:+.4f} "
            f"tw=[{sp8['min']:+.2f},{sp8['max']:+.2f}] p13={wh_s} lnG/s={lnG:+.3f}"
        )

    print("PAIRED_8SEED_COMPARISONS_K0_FIXED (s=0.050, mean +/- SE [95% t-CI]):")
    for pname in (
        "frozen_32_minus_raw",
        "fresh_box_32_minus_raw",
        "fresh_box_32_minus_frozen_32",
        "rearranged_32+1_minus_aged_frozen_32+1",
        "rearranged_32+4_minus_aged_frozen_32+4",
        "rearranged_32+8_minus_aged_frozen_32+8",
        "rearranged_32+16_minus_aged_frozen_32+16",
        "aged_frozen_32+16_minus_frozen_32",
    ):
        p8 = g8["paired_comparisons"][pname]["K0_fixed"]["all_8"]["s=0.050"]
        pap = g8["paired_comparisons"][pname]["K0_fixed"]["AP5"]["s=0.050"]
        ds8 = p8["delta_slope"]
        dsap = pap["delta_slope"]
        sp_sh = p8["spinor_share_of_delta_D_tot"]
        sp_ok = p8.get("spinor_share_denominator_ci95_excludes_zero", False)
        sp_s = "None" if sp_sh is None else (f"{100.0*sp_sh:.1f}%" if sp_ok else f"{100.0*sp_sh:.1f}%(~0denom)")
        print(
            f"  {pname:40s} | 8-sign: {ds8['mean']:+.4f}+/-{ds8['se']:.4f} [{ds8['ci95_t'][0]:+.4f},{ds8['ci95_t'][1]:+.4f}] "
            f"({ds8['n_positive']}/8 pos, sp_D={sp_s}) | AP5: {dsap['mean']:+.4f}+/-{dsap['se']:.4f}"
        )

    print("REVERSAL_HYSTERESIS_ALL8_K0_FIXED (from Y_+ = L_{+0.05}^{16} A_{+0.05} L_0^{32} X; one-sided at -0.05):")
    for rk in REV_K_SCHEDULE:
        rkey = f"k={rk}"
        r0 = g8["reversal"]["return_to_0"][rkey]
        rm = g8["reversal"]["reverse_to_m05"][rkey]
        a8 = r0["by_design_K0"]["all_8"]["anisotropy_Z3_over_Z1_minus_1"]
        aap = r0["by_design_K0"]["AP5"]["anisotropy_Z3_over_Z1_minus_1"]
        m8 = rm["by_design_K0"]["all_8"]["one_sided_slope_at_m05"]
        mf8 = rm["by_design_K0"]["all_8"]["diff_vs_fresh_box_32_m05"]
        ma8 = rm["by_design_K0"]["all_8"]["diff_vs_aged_frozen_32+16_m05"]
        print(
            f"  {rkey:4s} | ret_to_0: aniso8={a8['mean']:+.5f}+/-{a8['se']:.5f} anisoAP5={aap['mean']:+.5f}+/-{aap['se']:.5f} "
            f"lnG={r0['ln_G3_over_G1']['mean']:+.4f} | rev_to_-0.05: sl8={m8['mean']:+.4f}+/-{m8['se']:.4f} "
            f"vs_fresh32={mf8['mean']:+.4f}+/-{mf8['se']:.4f} vs_aged48={ma8['mean']:+.4f}+/-{ma8['se']:.4f}"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 58H-2A Controlled Strain-History Diagnostic")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument(
        "--out-json",
        type=pathlib.Path,
        default=pathlib.Path("research/substructure_gates/results/probe58h2a_strain_history_diagnostic_results.json"),
    )
    parser.add_argument("--checkpoint-dir", type=pathlib.Path, default=None)
    parser.add_argument("--progress-file", type=pathlib.Path, default=None)
    parser.add_argument("--validate-only", type=pathlib.Path, default=None)
    args = parser.parse_args(argv)
    if args.validate_only is not None:
        try:
            doc = json.loads(args.validate_only.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError, ValueError, TypeError) as exc:
            print(json.dumps({"valid": False, "errors": [f"failed to load JSON: {exc}"]}, indent=2))
            return 1
        ok, errs = validate_results_doc(doc)
        print(json.dumps({"valid": ok, "errors": errs}, indent=2))
        return 0 if ok else 1
    doc = run_diagnostic(
        workers=args.workers,
        out_json=args.out_json,
        checkpoint_dir=args.checkpoint_dir,
        progress_file=args.progress_file,
    )
    _print_summary(doc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
