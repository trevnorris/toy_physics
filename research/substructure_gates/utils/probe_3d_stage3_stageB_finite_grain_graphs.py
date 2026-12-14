#!/usr/bin/env python3
"""
Probe 50 (Stage B -- probe50_v2): Single-Operator Finite Real-Space
Random-Geometric Grain Graphs for 5D Peierls Electrodynamics, Static Shear
Invariance, Positive 2-Mode Spin-2 TT Gravity, and Finite-Graph Equal-DOF CW
Stability.

Constructs explicit finite real-space Hermitian grain-graph hopping matrices
(zero continuum heat-kernel regulator, zero bare R or F^2 terms, zero RNG
module imports -- deterministic SHA-256 counter-mode uniform coordinates) for
the n_s = 2 n_f grain multiplet (2 complex scalars = 4 real scalar DOF + 1 5D
twisted-Wilson Dirac fermion = 4 spinor components) on one shared 5D
degree-normalized operator assembler with exact 3^5 periodic-image summation
across all five coordinates, exact path-integrated U(1) Peierls link phases
U_ij(A), exact O(eps^2) geodesic link distances d_g(x_i, x_j), exact O(eps^2)
geodesic endpoint tangent vectors (u_ij, u_ji), and exact O(eps^2) Levi-Civita
Spin(5) geodesic parallel transport Omega_ij(g).

Modules:
  P50A -- 6 exact SymPy discrete-graph proofs:
    (P1) Discrete U(1) Peierls gauge covariance, Hermiticity, and non-commuting
         twisted-Wilson block identity H_tm^2 = diag(M_W^dag M_W + m_0^2 I,
         M_W M_W^dag + m_0^2 I) with zero m_0 W_wil cross term;
    (P2) Finite-graph Hermitian paramagnetic current-correlator weight
         positivity w_{nm} = |<n|J|m>|^2 / (E_n E_m) >= 0 on compact support
         [2 E_min, 2 E_max], together with the full 1-loop polarization
         decomposition Pi = Tr(G H'') - Tr(G H' G H') showing that physical
         Z_EM > 0 requires the full gauge-invariant Hessian (not paramagnetic
         weights alone; Lorentzian reflection positivity for dynamical photons
         remains open beyond this Euclidean check);
    (P3) Poisson unimodular shear invariance of proper-distance hopping vs
         nonzero O(eps^2) fixed-edge boundary shear flux in BOTH 2D (-pi rc^4 /
         (8 ell^2) exp(-rc^2/(2 ell^2))) and 5D (-|S^4| rc^7 / (70 ell^2)
         exp(-rc^2/(2 ell^2))), both vanishing as rc -> inf;
    (P4) Exact O(eps^2) geodesic squared distance d_g^2(x_i, x_j) and Ricci
         scalar R = -(1/2)(h')^2 (det g = 1) for g(x_0) = diag(1, e^h, e^-h, 1, 1);
    (P5) Exact torsion-free Levi-Civita Spin(5) orientation check
         (Om^dag gam^1 Om = gam^1 - F' dx^1 gam^0 + O(th^2)), closed-form SU(4)
         unitarity, O(eps^2) geodesic deflection boundary integral identity,
         local Spin(5) frame covariance K_ij -> S_i K_ij S_j^dag, and exact
         Hermiticity K_ji^dag == K_ij across all five gamma matrices;
    (P6) Equal-DOF finite-graph CW large-u log cancellation, constant-sign
         derivative of V1_low(u), and analytical tail bound.
  P50B -- Live finite-graph numerical derivations & continuum benchmarks:
    (1) Live geodesic BVP + SO(3) parallel-transport IVP cross-check of d_g^2,
        theta_1, theta_2, endpoint tangents (u_i, u_j), and the Spin(3) Dirac
        intertwining identity ||(gam.u_i) Om - Om (gam.u_j)|| = O(eps^3);
    (2) Controlled 2D a/ell -> 0 degree-normalized Maxwell convergence ladder
        (N = 144, 256, 400, 625 vs exact continuum Fourier-Bloch reference);
    (3) Curved 2-sphere S^2 vs flat T^2 matched-density geodesic RGG curvature
        benchmark for both normalized (primary) and unnormalized Laplacians;
    (4) 3D Spin(3) unified degree-normalized RGG TT-wave suite (q_mode = 0, 1,
        2) compared directly against the exact continuum 3D twisted-Wilson
        Fourier benchmark;
    (5) High-N 5D degree-normalized static shear benchmark (N = 512 RGG vs
        4^5 = 1024 crystal, fixed-edge glass, and exact continuum 5D torus
        Casimir);
    (6) Unified 5D T^5 single-operator evaluation of 1 viable model plus 6
        physical must-fail controls across ALL 6 realizations for EM (including
        independent A + d alpha matrix-entry gauge check), static shear (q0),
        2-mode TT gravity (q1, q2) + Spin(5) frame intertwining, and finite-
        graph CW certification, plus direct flat-background matrix equality
        checks confirming EM, CW, and gravity act on the identical flat graph
        operators.
  P50C -- Uniform 4-gate derived 7-row verdict matrix.
"""

from __future__ import annotations

import hashlib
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
import scipy.integrate as spi
import scipy.linalg as sla
from scipy.linalg import blas
import sympy as sp

SCHEMA_VERSION = "probe50_v2"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe50_3d_stage3_stageB_finite_grain_graphs_results.json"
STDOUT_OUT = RESULTS_DIR / "probe50_3d_stage3_stageB_finite_grain_graphs_stdout.txt"

# Explicit 3D (2x2) and 5D (4x4) Hermitian Euclidean gamma matrices and Spin generators
_S1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_S2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_S3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
_I2 = np.eye(2, dtype=np.complex128)
_Z2 = np.zeros((2, 2), dtype=np.complex128)
_I4 = np.eye(4, dtype=np.complex128)

GAM5 = [
    np.block([[_Z2, _I2], [_I2, _Z2]]),
    np.block([[_Z2, -1.0j * _S1], [1.0j * _S1, _Z2]]),
    np.block([[_Z2, -1.0j * _S2], [1.0j * _S2, _Z2]]),
    np.block([[_Z2, -1.0j * _S3], [1.0j * _S3, _Z2]]),
    np.block([[_I2, _Z2], [_Z2, -_I2]]),
]
G10_5 = GAM5[1] @ GAM5[0]
G20_5 = GAM5[2] @ GAM5[0]
LG1_5 = [GAM5[a] @ G10_5 for a in range(5)]
RG1_5 = [G10_5 @ GAM5[a] for a in range(5)]
LG2_5 = [GAM5[a] @ G20_5 for a in range(5)]
RG2_5 = [G20_5 @ GAM5[a] for a in range(5)]

GAM3 = [_S1, _S2, _S3]
G10_3 = GAM3[1] @ GAM3[0]
G20_3 = GAM3[2] @ GAM3[0]
LG1_3 = [GAM3[a] @ G10_3 for a in range(3)]
RG1_3 = [G10_3 @ GAM3[a] for a in range(3)]
LG2_3 = [GAM3[a] @ G20_3 for a in range(3)]
RG2_3 = [G20_3 @ GAM3[a] for a in range(3)]

# 4-point Gauss-Legendre nodes/weights on [0, 1] for O(eps^2) geodesic velocity integrals
_GL_X, _GL_W = np.polynomial.legendre.leggauss(4)
GL_T = 0.5 * (_GL_X + 1.0)
GL_W = 0.5 * _GL_W

# Gate tolerances
TOL_GAUGE_MAT = 1e-12
TOL_U1_WARD = 1e-8
TOL_HERM = 1e-13
TOL_FLAT_MATCH = 1e-14
TOL_SHEAR_ABS = 5e-3
TOL_SHEAR_SIGMA = 3.0
TOL_INTERTWINE_EPS1E2 = 1e-6
MAX_Q2_OVER_Q1_RATIO = 8.0


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _det_uniform_points(tag: str, n_pts: int, dim: int, L: float) -> np.ndarray:
    """Zero-RNG cryptographic SHA-256 counter-mode uniform coordinates in [0, L)^dim."""
    total = n_pts * dim
    buf = bytearray()
    ctr = 0
    while len(buf) < total * 8:
        buf.extend(hashlib.sha256(f"{tag}:{ctr}".encode("utf-8")).digest())
        ctr += 1
    u64 = np.frombuffer(bytes(buf[: total * 8]), dtype="<u8").reshape(n_pts, dim)
    return (u64 >> np.uint64(11)).astype(np.float64) * (2.0 ** -53) * L


def _det_uniform_s2(tag: str, n_pts: int) -> np.ndarray:
    """Zero-RNG uniform points on the unit 2-sphere S^2 via SHA-256 counter mode."""
    uv = _det_uniform_points(tag, n_pts, 2, 1.0)
    u = 2.0 * uv[:, 0] - 1.0
    phi = 2.0 * math.pi * uv[:, 1]
    s = np.sqrt(np.maximum(1.0 - u * u, 0.0))
    return np.stack([s * np.cos(phi), s * np.sin(phi), u], axis=-1)


def _min_image(dx: np.ndarray, L: float) -> np.ndarray:
    return dx - L * np.round(dx / L)


def _logdet_dirac_hpd(M: np.ndarray, m02: float) -> float:
    """Exact log det(M^dag M + m0^2 I) via Hermitian BLAS zherk + Cholesky factorization."""
    H = blas.zherk(1.0, M, trans=2, lower=1)
    H.flat[:: H.shape[0] + 1] += m02
    L_c = sla.cholesky(H, lower=True, check_finite=False)
    return 2.0 * float(np.sum(np.log(np.diag(L_c).real)))


def _mean_se(arr: list[float]) -> tuple[float, float]:
    m_v = float(np.mean(arr))
    s_v = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return m_v, s_v


# ==============================================================================
# P50A: 6 EXACT SYMPY FIRST-PRINCIPLES DISCRETE-GRAPH PROOFS
# ==============================================================================
def run_p50a_sympy_proofs() -> dict[str, Any]:
    # --------------------------------------------------------------------------
    # P1: Discrete U(1) Peierls gauge covariance, Hermiticity, and non-commuting
    #     twisted-Wilson block identity H_tm^2 = diag(M_W^dag M_W + m0^2 I, ...)
    # --------------------------------------------------------------------------
    w12, w13, w23 = sp.symbols("w12 w13 w23", positive=True)
    p12, p13, p23 = sp.symbols("p12 p13 p23", real=True)
    a1, a2, a3 = sp.symbols("a1 a2 a3", real=True)
    ell_s, mf_s = sp.symbols("ell mf", positive=True)

    W_u = sp.Matrix([
        [0, w12 * sp.exp(sp.I * p12), w13 * sp.exp(sp.I * p13)],
        [w12 * sp.exp(-sp.I * p12), 0, w23 * sp.exp(sp.I * p23)],
        [w13 * sp.exp(-sp.I * p13), w23 * sp.exp(-sp.I * p23), 0],
    ])
    d1, d2, d3 = w12 + w13, w12 + w23, w13 + w23
    D_mat = sp.diag(d1, d2, d3)
    Dm12 = sp.diag(1 / sp.sqrt(d1), 1 / sp.sqrt(d2), 1 / sp.sqrt(d3))
    Lap_u = D_mat - W_u
    Lap_n = (2 / ell_s ** 2) * (sp.eye(3) - Dm12 * W_u * Dm12)

    Om = sp.diag(sp.exp(sp.I * a1), sp.exp(sp.I * a2), sp.exp(sp.I * a3))
    W_g = sp.Matrix([
        [0, w12 * sp.exp(sp.I * (p12 + a1 - a2)), w13 * sp.exp(sp.I * (p13 + a1 - a3))],
        [w12 * sp.exp(-sp.I * (p12 + a1 - a2)), 0, w23 * sp.exp(sp.I * (p23 + a2 - a3))],
        [w13 * sp.exp(-sp.I * (p13 + a1 - a3)), w23 * sp.exp(-sp.I * (p23 + a2 - a3)), 0],
    ])
    Lap_u_g = D_mat - W_g
    Lap_n_g = (2 / ell_s ** 2) * (sp.eye(3) - Dm12 * W_g * Dm12)

    herm_ok = (
        (Lap_u - Lap_u.H).applyfunc(sp.simplify).is_zero_matrix
        and (Lap_n - Lap_n.H).applyfunc(sp.simplify).is_zero_matrix
    )
    cov_ok = (
        (Lap_u_g - Om * Lap_u * Om.H).applyfunc(sp.simplify).is_zero_matrix
        and (Lap_n_g - Om * Lap_n * Om.H).applyfunc(sp.simplify).is_zero_matrix
    )

    d11, d22, dr, di = sp.symbols("d11 d22 dr di", real=True)
    w11, w22, wr, wi = sp.symbols("w11 w22 wr wi", real=True)
    D_nc = sp.Matrix([[d11, dr + sp.I * di], [dr - sp.I * di, d22]])
    W_nc = sp.Matrix([[w11, wr + sp.I * wi], [wr - sp.I * wi, w22]])
    comm_nc = (D_nc * W_nc - W_nc * D_nc).applyfunc(sp.expand)
    noncomm_ok = not comm_nc.is_zero_matrix
    I2_s, Z2_s = sp.eye(2), sp.zeros(2)
    M_W_nc = D_nc + sp.I * W_nc
    H_tm_sym = sp.Matrix.vstack(
        sp.Matrix.hstack(mf_s * I2_s, D_nc - sp.I * W_nc),
        sp.Matrix.hstack(D_nc + sp.I * W_nc, -mf_s * I2_s),
    )
    H_tm_herm_ok = (H_tm_sym - H_tm_sym.H).applyfunc(sp.simplify).is_zero_matrix
    H_tm_sq = (H_tm_sym * H_tm_sym).applyfunc(sp.expand)
    H_tm_sq_target = sp.Matrix.vstack(
        sp.Matrix.hstack((M_W_nc.H * M_W_nc + mf_s ** 2 * I2_s).applyfunc(sp.expand), Z2_s),
        sp.Matrix.hstack(Z2_s, (M_W_nc * M_W_nc.H + mf_s ** 2 * I2_s).applyfunc(sp.expand)),
    )
    twisted_no_cross_ok = (H_tm_sq - H_tm_sq_target).applyfunc(sp.simplify).is_zero_matrix
    p1_ok = bool(herm_ok and cov_ok and noncomm_ok and H_tm_herm_ok and twisted_no_cross_ok)

    # --------------------------------------------------------------------------
    # P2: Finite-graph Hermitian paramagnetic current-correlator weight
    #     positivity AND exact 1-loop log-det Hessian decomposition
    #     d^2/dA^2 ln det H(A) = Tr(G H'') - Tr(G H' G H')
    # --------------------------------------------------------------------------
    jre, jim = sp.symbols("jre jim", real=True)
    En_s, Em_s = sp.symbols("En Em", positive=True)
    J_nm = jre + sp.I * jim
    w_nm = sp.simplify(J_nm * sp.conjugate(J_nm) / (En_s * Em_s))
    para_wt_ok = sp.simplify(w_nm - (jre ** 2 + jim ** 2) / (En_s * Em_s)) == 0

    # Verify d^2/dA^2 ln det H(A) = Tr(G H'') - Tr(G H' G H') on a general 2x2 Hermitian H(A) = H0 + A H1 + (A^2/2) H2
    A_s = sp.Symbol("A_s", real=True)
    h00, h11, j00, j11, jr, ji, t00, t11, tr, ti = sp.symbols("h00 h11 j00 j11 jr ji t00 t11 tr ti", real=True)
    H0_m = sp.diag(h00, h11)
    H1_m = sp.Matrix([[j00, jr + sp.I * ji], [jr - sp.I * ji, j11]])
    H2_m = sp.Matrix([[t00, tr + sp.I * ti], [tr - sp.I * ti, t11]])
    H_A = H0_m + A_s * H1_m + sp.Rational(1, 2) * A_s ** 2 * H2_m
    d2_logdet = sp.simplify(sp.diff(sp.log(H_A.det()), A_s, 2).subs(A_s, 0))
    G0_m = sp.diag(1 / h00, 1 / h11)
    hess_decomp = sp.simplify((G0_m * H2_m).trace() - (G0_m * H1_m * G0_m * H1_m).trace())
    hess_decomp_ok = sp.simplify(d2_logdet - hess_decomp) == 0
    p2_ok = bool(para_wt_ok and hess_decomp_ok)

    # --------------------------------------------------------------------------
    # P3: Unimodular shear invariance of proper-distance Gaussian vs nonzero
    #     O(eps^2) boundary shear flux on fixed-edge cutoffs in BOTH 2D and 5D
    # --------------------------------------------------------------------------
    x1, q1_s, q2_s, eps_s, th_s = sp.symbols("x1 q1 q2 eps th", real=True)
    ell_p, a_p, r_p, rc_s = sp.symbols("ell_p a_p r_p rc", positive=True)
    g1d = sp.integrate(sp.exp(-a_p * x1 ** 2 + sp.I * q1_s * x1), (x1, -sp.oo, sp.oo))
    g2d_shear = sp.simplify(
        g1d.subs(a_p, sp.exp(eps_s) / (2 * ell_p ** 2))
        * g1d.subs({a_p: sp.exp(-eps_s) / (2 * ell_p ** 2), q1_s: q2_s})
    )
    g2d_target = 2 * sp.pi * ell_p ** 2 * sp.exp(
        -sp.Rational(1, 2) * ell_p ** 2 * (sp.exp(-eps_s) * q1_s ** 2 + sp.exp(eps_s) * q2_s ** 2)
    )
    unimod_cov_ok = sp.simplify(g2d_shear - g2d_target) == 0

    # 2D fixed-edge disk ||x|| < r_c: O(eps^2) Taylor coefficient c2 = (1/2) d^2 I / d eps^2
    integrand_2d = r_p * sp.exp(
        -(r_p ** 2 / (2 * ell_p ** 2)) * (sp.exp(eps_s) * sp.cos(th_s) ** 2 + sp.exp(-eps_s) * sp.sin(th_s) ** 2)
    )
    c2_2d_ang = sp.integrate(sp.series(integrand_2d, eps_s, 0, 3).removeO().coeff(eps_s, 2), (th_s, 0, 2 * sp.pi))
    c2_2d_rad = sp.simplify(sp.integrate(c2_2d_ang, (r_p, 0, rc_s)))
    c2_2d_target = -sp.pi * rc_s ** 4 / (8 * ell_p ** 2) * sp.exp(-rc_s ** 2 / (2 * ell_p ** 2))
    fixed_2d_ok = sp.simplify(c2_2d_rad - c2_2d_target) == 0 and sp.limit(c2_2d_rad, rc_s, sp.oo) == 0

    # 5D fixed-edge ball ||x|| < r_c: S^4 moments <u1^2+u2^2> = 2/5, <(u1^2-u2^2)^2> = 4/35, |S^4| = 8 pi^2 / 3
    S4_area = sp.Rational(8, 3) * sp.pi ** 2
    integrand_5d = r_p ** 4 * sp.exp(-r_p ** 2 / (2 * ell_p ** 2)) * S4_area * (
        -(r_p ** 2 / (4 * ell_p ** 2)) * sp.Rational(2, 5)
        + (r_p ** 4 / (8 * ell_p ** 4)) * sp.Rational(4, 35)
    )
    c2_5d_rad = sp.simplify(sp.integrate(integrand_5d, (r_p, 0, rc_s)))
    c2_5d_target = -S4_area * rc_s ** 7 / (70 * ell_p ** 2) * sp.exp(-rc_s ** 2 / (2 * ell_p ** 2))
    fixed_5d_ok = sp.simplify(c2_5d_rad - c2_5d_target) == 0 and sp.limit(c2_5d_rad, rc_s, sp.oo) == 0
    p3_ok = bool(unimod_cov_ok and fixed_2d_ok and fixed_5d_ok)

    # --------------------------------------------------------------------------
    # P4: Exact O(eps^2) geodesic squared distance & Ricci scalar for TT wave
    # --------------------------------------------------------------------------
    x0_s, q0_s = sp.symbols("x0 q0", real=True)
    h_fn = sp.Function("h_fn")(x0_s)
    hp_fn = sp.diff(h_fn, x0_s)
    g_tt = sp.diag(1, sp.exp(h_fn), sp.exp(-h_fn), 1, 1)
    det_tt_ok = sp.simplify(g_tt.det() - 1) == 0

    g_inv = sp.diag(1, sp.exp(-h_fn), sp.exp(h_fn), 1, 1)
    dg0 = lambda m, n, a: sp.diff(g_tt[n, a], x0_s) if m == 0 else sp.Integer(0)
    Gam: dict[tuple[int, int, int], Any] = {}
    for r in range(5):
        for m in range(5):
            for n in range(5):
                Gam[(r, m, n)] = sp.simplify(
                    sum(sp.Rational(1, 2) * g_inv[r, a] * (dg0(m, n, a) + dg0(n, m, a) - dg0(a, m, n)) for a in range(5))
                )
    R_tt = sp.Integer(0)
    for m in range(5):
        rmm = sp.Integer(0)
        for r in range(5):
            dr = sp.diff(Gam[(r, m, m)], x0_s) if r == 0 else sp.Integer(0)
            dm = sp.diff(Gam[(r, r, m)], x0_s) if m == 0 else sp.Integer(0)
            quad = sum(Gam[(r, r, l)] * Gam[(l, m, m)] - Gam[(r, m, l)] * Gam[(l, r, m)] for l in range(5))
            rmm += dr - dm + quad
        R_tt += g_inv[m, m] * rmm
    R_tt = sp.simplify(R_tt)
    ricci_tt_ok = sp.simplify(R_tt + sp.Rational(1, 2) * hp_fn ** 2) == 0

    dx1_s, dx2_s, A1_s, A2_s, B_s = sp.symbols("dx1 dx2 A1 A2 B", real=True)
    Im_s = 1 - eps_s * A1_s + eps_s ** 2 * (A2_s / 2 - B_s)
    Ip_s = 1 + eps_s * A1_s + eps_s ** 2 * (A2_s / 2 + B_s)
    L_ser = sp.expand(sp.series(dx1_s ** 2 / Im_s + dx2_s ** 2 / Ip_s, eps_s, 0, 3).removeO())
    L_target = (
        dx1_s ** 2 * (1 + eps_s * A1_s + eps_s ** 2 * (A1_s ** 2 - A2_s / 2))
        + dx2_s ** 2 * (1 - eps_s * A1_s + eps_s ** 2 * (A1_s ** 2 - A2_s / 2))
        + eps_s ** 2 * (dx1_s ** 2 - dx2_s ** 2) * B_s
    )
    geod_exp_ok = sp.simplify(L_ser - L_target) == 0

    dx0_v, xm_v = sp.symbols("dx0_v xm_v", real=True)
    A1_cos = sp.cos(q0_s * xm_v) * sp.sin(q0_s * dx0_v / 2) / (q0_s * dx0_v / 2)
    A2_cos = sp.Rational(1, 2) + sp.Rational(1, 2) * sp.cos(2 * q0_s * xm_v) * sp.sin(q0_s * dx0_v) / (q0_s * dx0_v)
    lim_var = sp.simplify(sp.limit((A2_cos - A1_cos ** 2) / dx0_v ** 2, dx0_v, 0))
    geod_lim_ok = sp.simplify(lim_var - sp.Rational(1, 12) * (q0_s * sp.sin(q0_s * xm_v)) ** 2) == 0
    p4_ok = bool(det_tt_ok and ricci_tt_ok and geod_exp_ok and geod_lim_ok)

    # --------------------------------------------------------------------------
    # P5: Exact torsion-free Levi-Civita Spin(5) orientation, SU(4) unitarity,
    #     O(eps^2) geodesic deflection boundary limit, local Spin(5) frame
    #     covariance, and exact Hermiticity K_ji^dag == K_ij across all 5 gammas
    # --------------------------------------------------------------------------
    s1_m = sp.Matrix([[0, 1], [1, 0]])
    s2_m = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3_m = sp.Matrix([[1, 0], [0, -1]])
    E2, Z2m = sp.eye(2), sp.zeros(2)
    blk = lambda A, B, C, D: sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))
    gm = [
        blk(Z2m, E2, E2, Z2m),
        blk(Z2m, -sp.I * s1_m, sp.I * s1_m, Z2m),
        blk(Z2m, -sp.I * s2_m, sp.I * s2_m, Z2m),
        blk(Z2m, -sp.I * s3_m, sp.I * s3_m, Z2m),
        blk(E2, Z2m, Z2m, -E2),
    ]
    g10, g20 = gm[1] * gm[0], gm[2] * gm[0]
    a_sp, b_sp = sp.symbols("a_sp b_sp", real=True, nonzero=True)
    r_sp = sp.sqrt(a_sp ** 2 + b_sp ** 2)
    Om_sp = sp.cos(r_sp) * sp.eye(4) + (sp.sin(r_sp) / r_sp) * (a_sp * g10 + b_sp * g20)

    spin_alg_ok = (
        (g10 * g20 + g20 * g10).is_zero_matrix
        and (g10 * g10 + sp.eye(4)).is_zero_matrix
        and (g20 * g20 + sp.eye(4)).is_zero_matrix
        and (g10.H + g10).is_zero_matrix
        and (g20.H + g20).is_zero_matrix
    )
    om_unitary_ok = (Om_sp.H * Om_sp - sp.eye(4)).applyfunc(
        lambda e: sp.trigsimp(sp.cancel(sp.expand(e)))
    ).is_zero_matrix

    # Exact Levi-Civita orientation check: for omega^1_0 = +F' dx^1 = +th_1,
    # parallel transport dV^a + omega^a_b V^b = 0 gives V^1(i) = -th_1 for V(j) = e_0.
    # For spinor transport psi(i) = Om_ij psi(j) with Om_ij = exp(-(th_1/2) G10):
    # V^a(i) = psi(j)^dag (Om^dag gam^a Om) psi(j) => Om^dag gam^1 Om = gam^1 - th_1 gam^0 + O(th_1^2)
    # and intertwining Om gam^0 Om^dag = gam^0 - th_1 gam^1 + O(th_1^2) matches transporting e_0 -> e_0 - th_1 e_1.
    th1_s = sp.Symbol("th1_s", real=True)
    Om_lc = sp.cos(th1_s / 2) * sp.eye(4) - sp.sin(th1_s / 2) * g10
    lc_g0_pull = (Om_lc.H * gm[0] * Om_lc).applyfunc(lambda e: sp.series(e, th1_s, 0, 2).removeO())
    lc_g1_pull = (Om_lc.H * gm[1] * Om_lc).applyfunc(lambda e: sp.series(e, th1_s, 0, 2).removeO())
    lc_g0_push = (Om_lc * gm[0] * Om_lc.H).applyfunc(lambda e: sp.series(e, th1_s, 0, 2).removeO())
    lc_orient_ok = (
        (lc_g0_pull - (gm[0] + th1_s * gm[1])).is_zero_matrix
        and (lc_g1_pull - (gm[1] - th1_s * gm[0])).is_zero_matrix
        and (lc_g0_push - (gm[0] - th1_s * gm[1])).is_zero_matrix
    )

    om_1_10 = sp.Rational(1, 2) * hp_fn * sp.exp(h_fn / 2)
    om_2_20 = -sp.Rational(1, 2) * hp_fn * sp.exp(-h_fn / 2)
    torsion_ok = (
        sp.simplify((-om_1_10) * sp.exp(h_fn / 2) - Gam[(0, 1, 1)]) == 0
        and sp.simplify((-om_2_20) * sp.exp(-h_fn / 2) - Gam[(0, 2, 2)]) == 0
    )

    # Smooth dx0 -> 0 limit of the O(eps^2) geodesic deflection factor -((h_i - A1)^2 - (h_j - A1)^2) / (4 dx0^3)
    hi_cos = sp.cos(q0_s * (xm_v + dx0_v / 2))
    hj_cos = sp.cos(q0_s * (xm_v - dx0_v / 2))
    def_fac_lim = sp.simplify(sp.limit(-((hi_cos - A1_cos) ** 2 - (hj_cos - A1_cos) ** 2) / (4 * dx0_v ** 3), dx0_v, 0))
    def_lim_ok = sp.simplify(def_fac_lim + sp.Rational(1, 24) * q0_s ** 3 * sp.sin(q0_s * xm_v) * sp.cos(q0_s * xm_v)) == 0

    # Exact Hermiticity K_ji^dag == K_ij of K_ij = (i/4)((gam.u_i) Om + Om (gam.u_j)) across ALL 5 gammas
    ui_s, uj_s = sp.symbols("ui_s uj_s", real=True)
    link_herm_ok = True
    for a_idx in range(5):
        k_ij = (sp.I / 4) * (gm[a_idx] * ui_s * Om_sp + Om_sp * gm[a_idx] * uj_s)
        k_ji = (sp.I / 4) * (gm[a_idx] * (-uj_s) * Om_sp.H + Om_sp.H * gm[a_idx] * (-ui_s))
        if not (k_ji.H - k_ij).applyfunc(sp.trigsimp).is_zero_matrix:
            link_herm_ok = False

    # Exact local Spin(5) frame covariance check: under psi_i -> S_i psi_i, psi_j -> S_j psi_j,
    # Om_ij -> S_i Om_ij S_j^dag and (gam.u_i) -> S_i (gam.u_i) S_i^dag, (gam.u_j) -> S_j (gam.u_j) S_j^dag,
    # verify K_ij' == S_i K_ij S_j^dag identically for non-commuting S_i, S_j in Spin(5).
    phi_i, phi_j = sp.symbols("phi_i phi_j", real=True)
    S_i = sp.cos(phi_i) * sp.eye(4) + sp.sin(phi_i) * g10
    S_j = sp.cos(phi_j) * sp.eye(4) + sp.sin(phi_j) * g20
    gu_i_0 = ui_s * gm[0]
    gu_j_0 = uj_s * gm[0]
    k_orig = (sp.I / 4) * (gu_i_0 * Om_sp + Om_sp * gu_j_0)
    k_trans = (sp.I / 4) * ((S_i * gu_i_0 * S_i.H) * (S_i * Om_sp * S_j.H) + (S_i * Om_sp * S_j.H) * (S_j * gu_j_0 * S_j.H))
    frame_cov_ok = (k_trans - S_i * k_orig * S_j.H).applyfunc(
        lambda e: sp.trigsimp(sp.cancel(sp.expand(e)))
    ).is_zero_matrix
    p5_ok = bool(spin_alg_ok and om_unitary_ok and lc_orient_ok and torsion_ok and def_lim_ok and link_herm_ok and frame_cov_ok)

    # --------------------------------------------------------------------------
    # P6: Equal-DOF finite-graph CW large-u log cancellation & constant-sign
    #     derivative proof for V1_low(u)
    # --------------------------------------------------------------------------
    u_p, m0_p, yB_p, yF_p, lam_max, mu_min, N_p = sp.symbols("u m0 yB yF lam_max mu_min N_p", positive=True)
    V1_low = 2 * N_p * sp.log((lam_max + m0_p ** 2 + yB_p ** 2 * u_p) / (lam_max + m0_p ** 2)) - 2 * N_p * sp.log(
        (mu_min + m0_p ** 2 + yF_p ** 2 * u_p) / (mu_min + m0_p ** 2)
    )
    V1_inf = sp.simplify(sp.limit(V1_low, u_p, sp.oo))
    V1_inf_target = 2 * N_p * sp.log((yB_p ** 2 / yF_p ** 2) * (mu_min + m0_p ** 2) / (lam_max + m0_p ** 2))
    dV1_low = sp.factor(sp.diff(V1_low, u_p))
    # Explicit exact derivative: 2 N_p [ yB^2 (mu_min+m0^2) - yF^2 (lam_max+m0^2) ] / ((lam_max+m0^2+yB^2 u)(mu_min+m0^2+yF^2 u))
    dV1_target = (
        2 * N_p * (yB_p ** 2 * (mu_min + m0_p ** 2) - yF_p ** 2 * (lam_max + m0_p ** 2))
        / ((lam_max + m0_p ** 2 + yB_p ** 2 * u_p) * (mu_min + m0_p ** 2 + yF_p ** 2 * u_p))
    )
    # Numerator is u-independent and denominator > 0 for all u >= 0 => strictly monotone between V1_low(0)=0 and V1_low(inf)
    dV1_exact_ok = sp.simplify(dV1_low - dV1_target) == 0 and sp.diff(sp.numer(dV1_target), u_p) == 0
    p6_ok = bool(sp.simplify(V1_inf - V1_inf_target) == 0 and dV1_exact_ok)

    proofs = {
        "P1_Discrete_U1_Peierls_Covariance_and_NonComm_TwistedWilson": p1_ok,
        "P2_Paramagnetic_Weight_Positivity_and_Full_Hessian_Decomp": p2_ok,
        "P3_Unimodular_Shear_vs_2D_and_5D_FixedEdge_Boundary": p3_ok,
        "P4_Exact_O_eps2_TT_Geodesic_Distance_and_Ricci": p4_ok,
        "P5_Exact_LeviCivita_Spin5_Orientation_Covariance_Hermiticity": p5_ok,
        "P6_FiniteGraph_CW_Log_Cancellation_and_Monotone_Tail_Bound": p6_ok,
    }
    return {
        "proofs": proofs,
        "all_passed": all(proofs.values()),
        "fixed_edge_2d_c2_formula": str(c2_2d_target),
        "fixed_edge_5d_c2_formula": str(c2_5d_target),
        "tt_ricci_scalar": str(R_tt),
        "geodesic_dx0_limit": str(lim_var),
        "deflection_dx0_limit": str(def_fac_lim),
        "cw_V1_low_inf_limit": str(V1_inf),
    }


# ==============================================================================
# P50B (1): LIVE GEODESIC BVP + SO(3) PARALLEL-TRANSPORT IVP VERIFICATION
# ==============================================================================
def _check_geodesic_bvp_and_spin_transport() -> dict[str, Any]:
    """
    Cross-check closed-form O(eps^2) geodesic squared distance d_g^2,
    Levi-Civita parallel-transport angles (theta_1, theta_2), endpoint tangent
    vectors (u_i, u_j), and Spin(3) Dirac intertwining against live ODE BVP/IVP.
    """
    q0_t = 1.3
    xj = np.array([0.4, 0.0, 0.0])
    xi = np.array([1.1, 0.8, -0.5])
    dx_t = xi - xj
    dx0, dx1, dx2 = float(dx_t[0]), float(dx_t[1]), float(dx_t[2])

    def _closed_all(eps: float, xi_spin: float = 1.0) -> tuple[float, float, float, np.ndarray, np.ndarray, np.ndarray]:
        xm = float(xj[0]) + 0.5 * dx0
        th = 0.5 * q0_t * dx0
        A1 = math.cos(q0_t * xm) * float(np.sinc(th / math.pi))
        A2 = 0.5 + 0.5 * math.cos(2.0 * q0_t * xm) * float(np.sinc(2.0 * th / math.pi))
        var_over = (A2 - A1 * A1) / (dx0 * dx0)
        hi = math.cos(q0_t * xi[0])
        hj = math.cos(q0_t * xj[0])
        dd = dx1 * dx1 - dx2 * dx2
        ds = dx1 * dx1 + dx2 * dx2
        c1_g = 1.0 + eps * A1 + (eps * eps) * (A1 * A1 - 0.5 * A2)
        c2_g = 1.0 - eps * A1 + (eps * eps) * (A1 * A1 - 0.5 * A2)
        d2 = dx0 * dx0 + dx1 * dx1 * c1_g + dx2 * dx2 * c2_g - 0.25 * (eps * eps) * (dd * dd) * var_over

        B_g = -0.5 * dd * var_over
        p1 = dx1 * (c1_g + (eps * eps) * B_g)
        p2 = dx2 * (c2_g - (eps * eps) * B_g)

        x0_t = xj[0] + GL_T * dx0
        h0 = np.cos(q0_t * x0_t)
        h0p = -q0_t * np.sin(q0_t * x0_t)
        h0pp = -(q0_t * q0_t) * h0
        eta_t = 0.5 * dd * (np.sin(q0_t * x0_t) - (1.0 - GL_T) * math.sin(q0_t * xj[0]) - GL_T * math.sin(q0_t * xi[0])) / (q0_t * dx0 * dx0)
        a1_t = 0.5 * dd * h0p
        a2_t = 0.5 * (dd * h0pp * eta_t + ds * h0p * (2.0 * A1 - h0))
        u0_i = dx0 + eps * float(np.sum(GL_W * GL_T * a1_t)) + (eps * eps) * float(np.sum(GL_W * GL_T * a2_t))
        u0_j = dx0 - eps * float(np.sum(GL_W * (1.0 - GL_T) * a1_t)) - (eps * eps) * float(np.sum(GL_W * (1.0 - GL_T) * a2_t))
        ui = np.array([u0_i, math.exp(-0.5 * eps * hi) * p1, math.exp(+0.5 * eps * hi) * p2])
        uj = np.array([u0_j, math.exp(-0.5 * eps * hj) * p1, math.exp(+0.5 * eps * hj) * p2])

        I1 = (hi - hj) / dx0
        I_nl = -(hi * hi - hj * hj) / (4.0 * dx0)
        I_def = -(dd / (4.0 * dx0 ** 3)) * ((hi - A1) ** 2 - (hj - A1) ** 2)
        theta1 = -0.5 * xi_spin * dx1 * (eps * I1 + (eps * eps) * (A1 * I1 + I_nl + I_def))
        theta2 = +0.5 * xi_spin * dx2 * (eps * I1 + (eps * eps) * (-A1 * I1 - I_nl + I_def))
        a_sp, b_sp = 0.5 * theta1, 0.5 * theta2
        r_sp = math.hypot(a_sp, b_sp)
        Om = math.cos(r_sp) * _I2 + float(np.sinc(r_sp / math.pi)) * (a_sp * G10_3 + b_sp * G20_3)
        return d2, theta1, theta2, ui, uj, Om

    def _bvp_ivp(eps: float) -> tuple[bool, float, np.ndarray, np.ndarray, np.ndarray]:
        def fun(t: np.ndarray, y: np.ndarray, p: np.ndarray) -> np.ndarray:
            x0, v0 = y[0], y[1]
            p1, p2 = p[0], p[1]
            h = eps * np.cos(q0_t * x0)
            hp = -eps * q0_t * np.sin(q0_t * x0)
            a0 = 0.5 * hp * (p1 * p1 * np.exp(-h) - p2 * p2 * np.exp(h))
            return np.vstack([v0, a0, p1 * np.exp(-h), p2 * np.exp(h)])

        def bc(ya: np.ndarray, yb: np.ndarray, p: np.ndarray) -> np.ndarray:
            return np.array([ya[0] - xj[0], yb[0] - xi[0], ya[2] - xj[1], yb[2] - xi[1], ya[3] - xj[2], yb[3] - xi[2]])

        tg = np.linspace(0.0, 1.0, 161)
        y0 = np.vstack([xj[0] + tg * dx0, np.full_like(tg, dx0), xj[1] + tg * dx1, xj[2] + tg * dx2])
        sol = spi.solve_bvp(fun, bc, tg, y0, p=[dx1, dx2], tol=1e-11, max_nodes=4000)
        if not sol.success:
            return False, float("nan"), np.zeros((3, 3)), np.zeros(3), np.zeros(3)
        p1, p2 = float(sol.p[0]), float(sol.p[1])
        x0, v0 = sol.y[0], sol.y[1]
        h = eps * np.cos(q0_t * x0)
        d2_bvp = float(np.mean(v0 * v0 + p1 * p1 * np.exp(-h) + p2 * p2 * np.exp(h)))

        def pt_ode(t: float, V: np.ndarray) -> np.ndarray:
            x0_v = float(sol.sol(t)[0])
            hv = eps * math.cos(q0_t * x0_v)
            hpv = -eps * q0_t * math.sin(q0_t * x0_v)
            w10 = +0.5 * hpv * math.exp(+0.5 * hv) * (p1 * math.exp(-hv))
            w20 = -0.5 * hpv * math.exp(-0.5 * hv) * (p2 * math.exp(+hv))
            return np.array([w10 * V[1] + w20 * V[2], -w10 * V[0], -w20 * V[0]])

        R = np.zeros((3, 3))
        for col in range(3):
            v_init = np.zeros(3)
            v_init[col] = 1.0
            res = spi.solve_ivp(pt_ode, (0.0, 1.0), v_init, rtol=1e-12, atol=1e-13)
            if not res.success:
                return False, float("nan"), np.zeros((3, 3)), np.zeros(3), np.zeros(3)
            R[:, col] = res.y[:, -1]
        hi_v = eps * math.cos(q0_t * xi[0])
        hj_v = eps * math.cos(q0_t * xj[0])
        ui_v = np.array([float(sol.y[1, -1]), math.exp(-0.5 * hi_v) * p1, math.exp(+0.5 * hi_v) * p2])
        uj_v = np.array([float(sol.y[1, 0]), math.exp(-0.5 * hj_v) * p1, math.exp(+0.5 * hj_v) * p2])
        return True, d2_bvp, R, ui_v, uj_v

    eps_t = 1e-2
    ok0, d2_0, _, _, _ = _bvp_ivp(0.0)
    okp, d2_p, R_p, ui_p, uj_p = _bvp_ivp(+eps_t)
    okm, d2_m, R_m, ui_m, uj_m = _bvp_ivp(-eps_t)
    cd2_0, _, _, _, _, _ = _closed_all(0.0, 1.0)
    cd2_p, t1_p, t2_p, cui_p, cuj_p, Om_p = _closed_all(+eps_t, 1.0)
    cd2_m, t1_m, t2_m, cui_m, cuj_m, _ = _closed_all(-eps_t, 1.0)
    _, _, _, _, _, Om_xi0 = _closed_all(+eps_t, 0.0)
    _, _, _, _, _, Om_inv = _closed_all(+eps_t, -1.0)

    c1_d2_err = abs((d2_p - d2_m) - (cd2_p - cd2_m)) / abs(d2_p - d2_m)
    c2_d2_err = abs((d2_p - 2.0 * d2_0 + d2_m) - (cd2_p - 2.0 * cd2_0 + cd2_m)) / abs(d2_p - 2.0 * d2_0 + d2_m)
    c1_t1_err = abs((R_p[1, 0] - R_m[1, 0]) - (t1_p - t1_m)) / abs(R_p[1, 0] - R_m[1, 0])
    c2_t1_err = abs((R_p[1, 0] + R_m[1, 0]) - (t1_p + t1_m)) / abs(R_p[1, 0] + R_m[1, 0])
    c1_t2_err = abs((R_p[2, 0] - R_m[2, 0]) - (t2_p - t2_m)) / abs(R_p[2, 0] - R_m[2, 0])
    c2_t2_err = abs((R_p[2, 0] + R_m[2, 0]) - (t2_p + t2_m)) / abs(R_p[2, 0] + R_m[2, 0])
    u0_c2_err = abs((ui_p[0] - 2.0 * dx0 + ui_m[0]) - (cui_p[0] - 2.0 * dx0 + cui_m[0])) / abs(ui_p[0] - 2.0 * dx0 + ui_m[0])

    gu_i = sum(cui_p[a] * GAM3[a] for a in range(3))
    gu_j = sum(cuj_p[a] * GAM3[a] for a in range(3))
    intertwine_xi1 = float(sla.norm(gu_i @ Om_p - Om_p @ gu_j))
    intertwine_xi0 = float(sla.norm(gu_i @ Om_xi0 - Om_xi0 @ gu_j))
    intertwine_inv = float(sla.norm(gu_i @ Om_inv - Om_inv @ gu_j))
    bvp_tangent_pt_err = float(sla.norm(R_p @ uj_p - ui_p))

    passed = bool(
        ok0 and okp and okm
        and c1_d2_err < 1e-5
        and c2_d2_err < 1e-5
        and c1_t1_err < 1e-5
        and c2_t1_err < 2e-5
        and c1_t2_err < 1e-5
        and c2_t2_err < 2e-5
        and u0_c2_err < 1e-5
        and intertwine_xi1 < 1e-6
        and intertwine_xi0 > 1e-3
        and intertwine_inv > 1e-3
        and bvp_tangent_pt_err < 1e-12
    )
    return {
        "bvp_converged": bool(ok0 and okp and okm),
        "bvp_tangent_parallel_transport_err": bvp_tangent_pt_err,
        "d2_c1_rel_err": float(c1_d2_err),
        "d2_c2_rel_err": float(c2_d2_err),
        "theta1_c1_rel_err": float(c1_t1_err),
        "theta1_c2_rel_err": float(c2_t1_err),
        "theta2_c1_rel_err": float(c1_t2_err),
        "theta2_c2_rel_err": float(c2_t2_err),
        "u0_c2_rel_err": float(u0_c2_err),
        "intertwine_err_xi1": intertwine_xi1,
        "intertwine_err_xi0": intertwine_xi0,
        "intertwine_err_inverted": intertwine_inv,
        "passed": passed,
    }


# ==============================================================================
# P50B (2): CONTROLLED 2D a/ell -> 0 DEGREE-NORMALIZED MAXWELL LADDER
# ==============================================================================
def _run_2d_maxwell_convergence_ladder() -> dict[str, Any]:
    """
    Verify controlled a/ell -> 0 convergence of the degree-normalized 2D RGG
    Peierls Maxwell stiffness Z_EM to the exact continuum Fourier-Bloch kernel
    reference (zero 24x24 diagonal self-loop bias).
    """
    L2 = 10.0
    ell2 = 0.85
    m2 = 1.0
    q0 = 2.0 * math.pi / L2

    # Exact continuum Gaussian-kernel reference via 32x32 Bloch-reduced grid with exact continuum degree 2/ell^2
    M_ref = 32
    a_ref = L2 / M_ref
    x0_ref = np.linspace(0.0, L2, M_ref, endpoint=False)
    dx0_ref = _min_image(x0_ref[:, None] - x0_ref[None, :], L2)
    ky_ref = 2.0 * math.pi * np.arange(-M_ref // 2, M_ref // 2) / L2
    dy_ref = np.arange(-12, 13) * a_ref
    norm_ref = (2.0 / (ell2 * ell2)) * (a_ref * a_ref) / (2.0 * math.pi * ell2 * ell2)
    piT_cont = 0.0
    piL_cont = 0.0
    for ky_v in ky_ref:
        W0_c = np.zeros((M_ref, M_ref), dtype=np.complex128)
        J1_c = np.zeros((M_ref, M_ref), dtype=np.complex128)
        T1_c = np.zeros((M_ref, M_ref), dtype=np.complex128)
        J0_c = np.zeros((M_ref, M_ref), dtype=np.complex128)
        T0_c = np.zeros((M_ref, M_ref), dtype=np.complex128)
        for mx in [-1, 0, 1]:
            dx0 = dx0_ref + mx * L2
            xm0 = x0_ref[None, :] + 0.5 * dx0
            sc = np.sinc((q0 * dx0) / (2.0 * math.pi)) * np.cos(q0 * xm0)
            e0 = np.exp(-0.5 * dx0 * dx0 / (ell2 * ell2))
            for dy in dy_ref:
                wm = norm_ref * e0 * math.exp(-0.5 * dy * dy / (ell2 * ell2)) * complex(math.cos(-ky_v * dy), math.sin(-ky_v * dy))
                W0_c += wm
                p1 = dy * sc
                p0 = dx0 * sc
                J1_c += -1.0j * wm * p1
                T1_c += wm * (p1 * p1)
                J0_c += -1.0j * wm * p0
                T0_c += wm * (p0 * p0)
        Lap_c = (2.0 / (ell2 * ell2)) * np.eye(M_ref, dtype=np.complex128) - W0_c
        ev_c, vc_c = sla.eigh(Lap_c)
        G_c = 1.0 / (np.maximum(ev_c, 0.0) + m2)
        J1e = vc_c.conj().T @ J1_c @ vc_c
        T1d = np.real(np.sum(vc_c.conj() * (T1_c @ vc_c), axis=0))
        piT_cont += (float(np.sum(G_c * T1d)) - float(np.sum((G_c[:, None] * G_c[None, :]) * (np.abs(J1e) ** 2)))) / (L2 * L2)
        J0e = vc_c.conj().T @ J0_c @ vc_c
        T0d = np.real(np.sum(vc_c.conj() * (T0_c @ vc_c), axis=0))
        piL_cont += (float(np.sum(G_c * T0d)) - float(np.sum((G_c[:, None] * G_c[None, :]) * (np.abs(J0e) ** 2)))) / (L2 * L2)
    Z_cont = 2.0 * piT_cont / (q0 * q0)
    ward_cont = abs(piL_cont)

    def _eval_2d_norm(pts: np.ndarray) -> tuple[float, float, int]:
        N = pts.shape[0]
        dx0_b = _min_image(pts[:, None, :] - pts[None, :, :], L2)
        rho = N / (L2 * L2)
        norm = 2.0 / (ell2 * ell2 * rho * (2.0 * math.pi * ell2 * ell2))
        W0 = np.zeros((N, N), dtype=np.float64)
        J1 = np.zeros((N, N), dtype=np.complex128)
        T1 = np.zeros((N, N), dtype=np.float64)
        J0 = np.zeros((N, N), dtype=np.complex128)
        T0 = np.zeros((N, N), dtype=np.float64)
        for mx in [-1, 0, 1]:
            dx0 = dx0_b[:, :, 0] + mx * L2
            xm0 = pts[None, :, 0] + 0.5 * dx0
            sc = np.sinc((q0 * dx0) / (2.0 * math.pi)) * np.cos(q0 * xm0)
            for my in [-1, 0, 1]:
                dx1 = dx0_b[:, :, 1] + my * L2
                wm = norm * np.exp(-0.5 * (dx0 * dx0 + dx1 * dx1) / (ell2 * ell2))
                if mx == 0 and my == 0:
                    np.fill_diagonal(wm, 0.0)
                W0 += wm
                phi1 = dx1 * sc
                phi0 = dx0 * sc
                J1 += -1.0j * wm * phi1
                T1 += wm * (phi1 * phi1)
                J0 += -1.0j * wm * phi0
                T0 += wm * (phi0 * phi0)
        deg = np.sum(W0, axis=1)
        inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
        sk = (2.0 / (ell2 * ell2)) * inv_s[:, None] * inv_s[None, :]
        Lap0 = (2.0 / (ell2 * ell2)) * (np.eye(N) - inv_s[:, None] * W0 * inv_s[None, :])
        J1n, T1n, J0n, T0n = sk * J1, sk * T1, sk * J0, sk * T0
        eigs, vecs = sla.eigh(Lap0)
        G0 = 1.0 / (np.maximum(eigs, 0.0) + m2)
        J1_e = vecs.conj().T @ J1n @ vecs
        T1_d = np.real(np.sum(vecs.conj() * (T1n @ vecs), axis=0))
        pi_T = (float(np.sum(G0 * T1_d)) - float(np.sum((G0[:, None] * G0[None, :]) * (np.abs(J1_e) ** 2)))) / (L2 * L2)
        J0_e = vecs.conj().T @ J0n @ vecs
        T0_d = np.real(np.sum(vecs.conj() * (T0n @ vecs), axis=0))
        pi_L = (float(np.sum(G0 * T0_d)) - float(np.sum((G0[:, None] * G0[None, :]) * (np.abs(J0_e) ** 2)))) / (L2 * L2)
        En = np.sqrt(np.maximum(eigs, 0.0) + m2)
        wts = (np.abs(J1_e) ** 2) / (En[:, None] * En[None, :])
        return 2.0 * pi_T / (q0 * q0), abs(pi_L), int(np.sum(wts < 0.0))

    ladder: list[dict[str, Any]] = []
    for N2 in [144, 256, 400, 625]:
        zs: list[float] = []
        wards: list[float] = []
        negs = 0
        for s in range(8):
            z_v, w_v, n_v = _eval_2d_norm(_det_uniform_points(f"p50_2d_em_N{N2}_s{s}", N2, 2, L2))
            zs.append(z_v)
            wards.append(w_v)
            negs += n_v
        mz, sz = _mean_se(zs)
        ladder.append(
            {
                "N": N2,
                "a_over_ell": float((L2 / math.sqrt(N2)) / ell2),
                "Z_EM_mean": mz,
                "Z_EM_se": sz,
                "rel_err_vs_cont": float(abs(mz - Z_cont) / Z_cont),
                "max_ward_long": float(max(wards)),
                "neg_para_weight_count": int(negs),
            }
        )
    errs = [row["rel_err_vs_cont"] for row in ladder]
    monotone_shrinking = all(errs[i + 1] < errs[i] for i in range(len(errs) - 1))
    return {
        "operator_mode": "degree_normalized",
        "L": L2,
        "ell": ell2,
        "m2": m2,
        "Z_EM_continuum_ref": float(Z_cont),
        "ward_cont_ref": float(ward_cont),
        "ladder": ladder,
        "monotone_convergence": bool(monotone_shrinking),
        "final_rel_err": float(errs[-1]),
        "passed": bool(
            monotone_shrinking
            and errs[-1] < 0.05
            and ward_cont < 1e-13
            and all(r["max_ward_long"] < 1e-13 and r["neg_para_weight_count"] == 0 for r in ladder)
        ),
    }


# ==============================================================================
# P50B (3): CURVED 2-SPHERE S^2 VS FLAT T^2 BENCHMARK
# ==============================================================================
def _run_2d_curved_s2_benchmark() -> dict[str, Any]:
    """
    Measure positive induced curvature M_ind > 0 on curved S^2 vs flat T^2 at
    exact matched density rho = N / Area for both degree-normalized (primary,
    matching the 3D/5D operator) and unnormalized Laplacians.
    """
    rho_t = 6.0
    ell = 0.7
    m2 = 1.0
    L_ref = 8.0
    N_ref = int(round(rho_t * L_ref * L_ref))
    c_uv = 2.0 / (ell * ell) + m2
    n_seeds = 12
    M_pred_un = float(rho_t / (3.0 * c_uv))

    by_mode: dict[str, Any] = {}
    for lap_mode in ["normalized", "unnormalized"]:
        f_t2_vals: list[float] = []
        for s in range(n_seeds):
            pts = _det_uniform_points(f"p50_t2_ref_s{s}", N_ref, 2, L_ref)
            dx0 = _min_image(pts[:, None, :] - pts[None, :, :], L_ref)
            norm = 2.0 / (ell * ell * rho_t * (2.0 * math.pi * ell * ell))
            W = np.zeros((N_ref, N_ref), dtype=np.float64)
            for mx in [-1, 0, 1]:
                dx = dx0[:, :, 0] + mx * L_ref
                for my in [-1, 0, 1]:
                    dy = dx0[:, :, 1] + my * L_ref
                    W += norm * np.exp(-0.5 * (dx * dx + dy * dy) / (ell * ell))
            np.fill_diagonal(W, 0.0)
            deg = np.sum(W, axis=1)
            if lap_mode == "normalized":
                inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
                Lap = (2.0 / (ell * ell)) * (np.eye(N_ref) - inv_s[:, None] * W * inv_s[None, :])
            else:
                Lap = np.diag(deg) - W
            eigs = sla.eigvalsh(Lap)
            f_t2_vals.append(0.5 * float(np.sum(np.log((np.maximum(eigs, 0.0) + m2) / c_uv))) / (L_ref * L_ref))
        f_t2, se_t2 = _mean_se(f_t2_vals)

        radii_rows: list[dict[str, float]] = []
        for N_s2 in [300, 480, 672]:
            Area = N_s2 / rho_t
            R_S = math.sqrt(Area / (4.0 * math.pi))
            R_curv = 2.0 / (R_S * R_S)
            norm_s = 2.0 / (ell * ell * rho_t * (2.0 * math.pi * ell * ell))
            f_s2_vals: list[float] = []
            for s in range(n_seeds):
                nv = _det_uniform_s2(f"p50_s2_N{N_s2}_s{s}", N_s2)
                d_geo = R_S * np.arccos(np.clip(nv @ nv.T, -1.0, 1.0))
                W = norm_s * np.exp(-0.5 * (d_geo / ell) ** 2)
                np.fill_diagonal(W, 0.0)
                deg = np.sum(W, axis=1)
                if lap_mode == "normalized":
                    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
                    Lap = (2.0 / (ell * ell)) * (np.eye(N_s2) - inv_s[:, None] * W * inv_s[None, :])
                else:
                    Lap = np.diag(deg) - W
                eigs = sla.eigvalsh(Lap)
                f_s2_vals.append(0.5 * float(np.sum(np.log((np.maximum(eigs, 0.0) + m2) / c_uv))) / Area)
            f_s2, se_s2 = _mean_se(f_s2_vals)
            dF = f_s2 - f_t2
            se_dF = math.sqrt(se_s2 * se_s2 + se_t2 * se_t2)
            M_meas = -2.0 * dF / R_curv
            se_M = 2.0 * se_dF / R_curv
            radii_rows.append(
                {
                    "N": N_s2,
                    "R_S": float(R_S),
                    "R_curv": float(R_curv),
                    "dF_over_Area": float(dF),
                    "se_dF": float(se_dF),
                    "M_ind_meas": float(M_meas),
                    "M_ind_se": float(se_M),
                    "z_score": float(M_meas / se_M),
                }
            )
        by_mode[lap_mode] = {
            "f_T2_ref_sub": f_t2,
            "se_T2_ref": se_t2,
            "M_ind_mean_across_radii": float(np.mean([r["M_ind_meas"] for r in radii_rows])),
            "min_z_score": float(min(r["z_score"] for r in radii_rows)),
            "radii": radii_rows,
        }

    norm_ok = by_mode["normalized"]["min_z_score"] > 10.0
    un_ok = (
        by_mode["unnormalized"]["min_z_score"] > 5.0
        and abs(by_mode["unnormalized"]["M_ind_mean_across_radii"] - M_pred_un) / M_pred_un < 0.05
    )
    return {
        "rho": rho_t,
        "ell": ell,
        "m2": m2,
        "M_ind_analytical_uv_pred_unnorm": M_pred_un,
        "modes": by_mode,
        "passed": bool(norm_ok and un_ok),
    }


# ==============================================================================
# P50B (4): 3D UNIFIED DEGREE-NORMALIZED SPIN(3) RGG VS CONTINUUM BENCHMARK
# ==============================================================================
def _run_3d_spin3_multiplet_benchmark() -> dict[str, Any]:
    """
    Compare the unified degree-normalized 3D Spin(3) exact Levi-Civita geodesic
    RGG multiplet (N = 256, 6 seeds, q_mode = 0, 1, 2) directly against the
    exact continuum 3D twisted-Wilson Fourier benchmark.
    """
    N = 256
    L3 = 7.0
    ell3 = 0.75
    m0 = 0.4
    r_W = 0.8
    h3 = 4e-3
    Vol3 = L3 ** 3
    n_seeds = 6

    # Exact continuum 3D twisted-Wilson Fourier reference at identical (L3, ell3, m0, r_W)
    M0 = 8
    n0 = np.arange(-M0, M0 + 1)
    k0_g = 2.0 * math.pi * n0 / L3
    nm = len(n0)
    k_perp = 2.0 * math.pi * np.arange(-6, 7) / L3
    c_uv_b = 2.0 / (ell3 * ell3) + m0 * m0
    c_uv_f = (0.5 * r_W * ell3 * 2.0 / (ell3 * ell3)) ** 2 + m0 * m0

    def _cos_mat(qm: int, a_c: float, eps: float) -> np.ndarray:
        nfft = 64
        xg = np.linspace(0.0, L3, nfft, endpoint=False)
        fk = np.fft.fft(np.exp(a_c * eps * np.cos(2.0 * math.pi * qm * xg / L3))) / nfft
        mat = np.zeros((nm, nm), dtype=np.complex128)
        for i_k, ni in enumerate(n0):
            for j_k, nj in enumerate(n0):
                mat[i_k, j_k] = fk[(ni - nj) % nfft]
        return mat

    def _cont_3d_tw(qm: int, eps: float) -> tuple[float, float]:
        Em1 = _cos_mat(qm, -1.0, eps)
        Ep1 = _cos_mat(qm, +1.0, eps)
        Emh = _cos_mat(qm, -0.5, eps)
        Eph = _cos_mat(qm, +0.5, eps)
        K0_d = np.diag(k0_g)
        fb, ff = 0.0, 0.0
        for k1 in k_perp:
            for k2 in k_perp:
                HB = np.diag(k0_g ** 2) + (k1 * k1) * Em1 + (k2 * k2) * Ep1
                evB = np.maximum(sla.eigvalsh(HB), 0.0)
                lamB = (2.0 / (ell3 * ell3)) * (1.0 - np.exp(-0.5 * ell3 * ell3 * evB))
                fb += float(np.sum(np.log((lamB + m0 * m0) / c_uv_b))) / Vol3
                D = np.kron(_S1, K0_d) + np.kron(_S2, k1 * Emh) + np.kron(_S3, k2 * Eph)
                evD = sla.eigvalsh(D)
                evD2 = evD * evD
                lamF = (evD * np.exp(-0.5 * ell3 * ell3 * evD2)) ** 2 + (
                    0.5 * r_W * ell3 * (2.0 / (ell3 * ell3)) * (1.0 - np.exp(-0.5 * ell3 * ell3 * evD2))
                ) ** 2
                ff += -0.5 * float(np.sum(np.log((lamF + m0 * m0) / c_uv_f))) / Vol3
        return fb, ff

    cont_ref: dict[str, Any] = {}
    for qm in [0, 1, 2]:
        q0 = 2.0 * math.pi * qm / L3
        b0, f0 = _cont_3d_tw(qm, 0.0)
        bp, fp = _cont_3d_tw(qm, +h3)
        bm, fm = _cont_3d_tw(qm, -h3)
        pb = (bp - 2.0 * b0 + bm) / (h3 * h3)
        pf = (fp - 2.0 * f0 + fm) / (h3 * h3)
        pt = pb + pf
        cont_ref[f"q{qm}"] = {
            "q0": float(q0),
            "pi_1CSc": float(pb),
            "pi_1Di": float(pf),
            "pi_tot": float(pt),
            "M3_tot": float(4.0 * pt / (q0 * q0)) if qm > 0 else 0.0,
        }

    def _build_3d(pts: np.ndarray, q0: float, eps: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        dx0_b = _min_image(pts[:, None, :] - pts[None, :, :], L3)
        x0_i, x0_j = pts[:, None, 0], pts[None, :, 0]
        rho = N / Vol3
        norm = 2.0 / (ell3 * ell3 * rho * ((2.0 * math.pi * ell3 * ell3) ** 1.5))
        W = np.zeros((N, N), dtype=np.float64)
        W0 = np.zeros((N, N), dtype=np.float64)
        W1 = np.zeros((N, N), dtype=np.float64)
        W2 = np.zeros((N, N), dtype=np.float64)
        K0 = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
        KL1 = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
        KR1 = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
        KL2 = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
        KR2 = [np.zeros((N, N), dtype=np.complex128) for _ in range(3)]
        c_hi, c_hj = np.cos(q0 * x0_i), np.cos(q0 * x0_j)
        s_hi, s_hj = np.sin(q0 * x0_i), np.sin(q0 * x0_j)
        for m0_i in [-1, 0, 1]:
            dx0 = dx0_b[:, :, 0] + m0_i * L3
            xm = x0_j + 0.5 * dx0
            th = 0.5 * q0 * dx0
            A1_h = np.cos(q0 * xm) * np.sinc(th / math.pi)
            A2_h = 0.5 + 0.5 * np.cos(2.0 * q0 * xm) * np.sinc(2.0 * th / math.pi)
            small = np.abs(dx0) < 1e-3
            dx0_s = np.where(small, 1.0, dx0)
            qsm = q0 * np.sin(q0 * xm)
            var_over = np.where(small, (1.0 / 12.0) * qsm ** 2, np.maximum(A2_h - A1_h * A1_h, 0.0) / (dx0_s * dx0_s))
            I1 = np.where(small, -qsm, (c_hi - c_hj) / dx0_s)
            I_nl = np.where(small, 0.5 * np.cos(q0 * xm) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * dx0_s))
            I_def = np.where(
                small,
                -(1.0 / 24.0) * (q0 ** 3) * np.sin(q0 * xm) * np.cos(q0 * xm),
                -((c_hi - A1_h) ** 2 - (c_hj - A1_h) ** 2) / (4.0 * dx0_s ** 3),
            )
            Ja1i = np.zeros((N, N))
            Ja1j = np.zeros((N, N))
            Ja2di = np.zeros((N, N))
            Ja2dj = np.zeros((N, N))
            Ja2si = np.zeros((N, N))
            Ja2sj = np.zeros((N, N))
            if eps != 0.0 and q0 != 0.0:
                for tk, wk in zip(GL_T, GL_W):
                    xt = x0_j + tk * dx0
                    h0t = np.cos(q0 * xt)
                    h0pt = -q0 * np.sin(q0 * xt)
                    h0ppt = -(q0 * q0) * h0t
                    eh = np.where(
                        small,
                        0.25 * tk * (tk - 1.0) * h0pt,
                        0.5 * (np.sin(q0 * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q0 * dx0_s * dx0_s),
                    )
                    Ja1i += wk * tk * 0.5 * h0pt
                    Ja1j -= wk * (1.0 - tk) * 0.5 * h0pt
                    Ja2di += wk * tk * 0.5 * h0ppt * eh
                    Ja2dj -= wk * (1.0 - tk) * 0.5 * h0ppt * eh
                    Ja2si += wk * tk * 0.5 * h0pt * (2.0 * A1_h - h0t)
                    Ja2sj -= wk * (1.0 - tk) * 0.5 * h0pt * (2.0 * A1_h - h0t)
            c1_g = 1.0 + eps * A1_h + (eps * eps) * (A1_h * A1_h - 0.5 * A2_h)
            c2_g = 1.0 - eps * A1_h + (eps * eps) * (A1_h * A1_h - 0.5 * A2_h)
            em_hi, ep_hi = np.exp(-0.5 * eps * c_hi), np.exp(+0.5 * eps * c_hi)
            em_hj, ep_hj = np.exp(-0.5 * eps * c_hj), np.exp(+0.5 * eps * c_hj)
            for m1_i in [-1, 0, 1]:
                dx1 = dx0_b[:, :, 1] + m1_i * L3
                dx1s = dx1 * dx1
                for m2_i in [-1, 0, 1]:
                    dx2 = dx0_b[:, :, 2] + m2_i * L3
                    dx2s = dx2 * dx2
                    dd, ds = dx1s - dx2s, dx1s + dx2s
                    d2 = dx0 * dx0 + dx1s * c1_g + dx2s * c2_g - 0.25 * (eps * eps) * (dd * dd) * var_over
                    wm = norm * np.exp(-0.5 * d2 / (ell3 * ell3))
                    if m0_i == 0 and m1_i == 0 and m2_i == 0:
                        np.fill_diagonal(wm, 0.0)
                    a_sp = -0.25 * dx1 * (eps * I1 + (eps * eps) * (A1_h * I1 + I_nl + dd * I_def))
                    b_sp = +0.25 * dx2 * (eps * I1 + (eps * eps) * (-A1_h * I1 - I_nl + dd * I_def))
                    r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
                    c0_o, c1_o, c2_o = np.cos(r_sp), np.sinc(r_sp / math.pi) * a_sp, np.sinc(r_sp / math.pi) * b_sp
                    W += wm
                    W0 += wm * c0_o
                    W1 += wm * c1_o
                    W2 += wm * c2_o
                    B_g = -0.5 * dd * var_over
                    p1 = dx1 * (c1_g + (eps * eps) * B_g)
                    p2 = dx2 * (c2_g - (eps * eps) * B_g)
                    ui = [dx0 + eps * dd * Ja1i + (eps * eps) * ((dd * dd) * Ja2di + ds * Ja2si), em_hi * p1, ep_hi * p2]
                    uj = [dx0 + eps * dd * Ja1j + (eps * eps) * ((dd * dd) * Ja2dj + ds * Ja2sj), em_hj * p1, ep_hj * p2]
                    for a in range(3):
                        K0[a] += 0.25j * wm * (ui[a] + uj[a]) * c0_o
                        KL1[a] += 0.25j * wm * ui[a] * c1_o
                        KR1[a] += 0.25j * wm * uj[a] * c1_o
                        KL2[a] += 0.25j * wm * ui[a] * c2_o
                        KR2[a] += 0.25j * wm * uj[a] * c2_o
        deg = np.sum(W, axis=1)
        inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
        sk = (2.0 / (ell3 * ell3)) * inv_s[:, None] * inv_s[None, :]
        Lap_no = (2.0 / (ell3 * ell3)) * (np.eye(N) - inv_s[:, None] * W * inv_s[None, :])
        W_Om_n = (
            np.kron(_I2, inv_s[:, None] * W0 * inv_s[None, :])
            + np.kron(G10_3, inv_s[:, None] * W1 * inv_s[None, :])
            + np.kron(G20_3, inv_s[:, None] * W2 * inv_s[None, :])
        )
        Lap_sp = (2.0 / (ell3 * ell3)) * (np.eye(2 * N, dtype=np.complex128) - W_Om_n)
        D_kin = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        for a in range(3):
            D_kin += (
                np.kron(GAM3[a], sk * K0[a])
                + np.kron(LG1_3[a], sk * KL1[a])
                + np.kron(RG1_3[a], sk * KR1[a])
                + np.kron(LG2_3[a], sk * KL2[a])
                + np.kron(RG2_3[a], sk * KR2[a])
            )
        h_err = max(
            float(np.max(np.abs(Lap_no - Lap_no.T))),
            float(np.max(np.abs(Lap_sp - Lap_sp.conj().T))),
            float(np.max(np.abs(D_kin - D_kin.conj().T))),
        )
        return Lap_no, D_kin, Lap_sp, h_err

    b_res: dict[int, list[float]] = {0: [], 1: [], 2: []}
    f_res: dict[int, list[float]] = {0: [], 1: [], 2: []}
    t_res: dict[int, list[float]] = {0: [], 1: [], 2: []}
    h_max = 0.0
    for s in range(n_seeds):
        pts = _det_uniform_points(f"p50_3d_sp_s{s}", N, 3, L3)
        Ln0, Dk0, Lsp0, h0 = _build_3d(pts, 0.0, 0.0)
        h_max = max(h_max, h0)
        b0 = float(np.sum(np.log(np.maximum(sla.eigvalsh(Ln0), 0.0) + m0 * m0))) / Vol3
        f0 = -0.5 * _logdet_dirac_hpd(Dk0 + 1.0j * (0.5 * r_W * ell3) * Lsp0, m0 * m0) / Vol3
        for qm in [0, 1, 2]:
            q0 = 2.0 * math.pi * qm / L3
            Lnp, Dkp, Lspp, hp = _build_3d(pts, q0, +h3)
            Lnm, Dkm, Lspm, hm = _build_3d(pts, q0, -h3)
            h_max = max(h_max, hp, hm)
            bp = float(np.sum(np.log(np.maximum(sla.eigvalsh(Lnp), 0.0) + m0 * m0))) / Vol3
            bm = float(np.sum(np.log(np.maximum(sla.eigvalsh(Lnm), 0.0) + m0 * m0))) / Vol3
            fp = -0.5 * _logdet_dirac_hpd(Dkp + 1.0j * (0.5 * r_W * ell3) * Lspp, m0 * m0) / Vol3
            fm = -0.5 * _logdet_dirac_hpd(Dkm + 1.0j * (0.5 * r_W * ell3) * Lspm, m0 * m0) / Vol3
            b_res[qm].append((bp - 2.0 * b0 + bm) / (h3 * h3))
            f_res[qm].append((fp - 2.0 * f0 + fm) / (h3 * h3))
            t_res[qm].append(((bp + fp) - 2.0 * (b0 + f0) + (bm + fm)) / (h3 * h3))

    rgg_rows: dict[str, Any] = {}
    for qm in [0, 1, 2]:
        q0 = 2.0 * math.pi * qm / L3
        mb, sb = _mean_se(b_res[qm])
        mf, sf = _mean_se(f_res[qm])
        mt, st = _mean_se(t_res[qm])
        rgg_rows[f"q{qm}"] = {
            "q0": float(q0),
            "pi_1CSc_mean": mb,
            "pi_1CSc_se": sb,
            "pi_1Di_mean": mf,
            "pi_1Di_se": sf,
            "pi_tot_mean": mt,
            "pi_tot_se": st,
            "M3_1CSc_mean": float(4.0 * mb / (q0 * q0)) if qm > 0 else 0.0,
            "M3_1Di_mean": float(4.0 * mf / (q0 * q0)) if qm > 0 else 0.0,
            "M3_tot_mean": float(4.0 * mt / (q0 * q0)) if qm > 0 else 0.0,
            "M3_tot_se": float(4.0 * st / (q0 * q0)) if qm > 0 else 0.0,
        }

    q1r, q2r = rgg_rows["q1"], rgg_rows["q2"]
    q2_over_q1_rgg = q2r["pi_tot_mean"] / q1r["pi_tot_mean"]
    q2_over_q1_cont = cont_ref["q2"]["pi_tot"] / cont_ref["q1"]["pi_tot"]
    passed = bool(
        h_max < TOL_HERM
        and q1r["pi_1CSc_mean"] > 0.0
        and q1r["pi_1Di_mean"] > 0.0
        and q1r["M3_tot_mean"] > 5.0 * q1r["M3_tot_se"]
        and q2r["M3_tot_mean"] > 15.0 * q2r["M3_tot_se"]
        and cont_ref["q1"]["M3_tot"] > 0.0
        and cont_ref["q2"]["M3_tot"] > 0.0
        and q2_over_q1_rgg < MAX_Q2_OVER_Q1_RATIO
    )
    return {
        "operator_mode": "unified_degree_normalized_levi_civita",
        "N": N,
        "L": L3,
        "ell": ell3,
        "m0": m0,
        "r_W": r_W,
        "n_seeds": n_seeds,
        "herm_max_err": float(h_max),
        "continuum_3d_twisted_wilson": cont_ref,
        "rgg_3d_spin3": rgg_rows,
        "pi_q2_over_q1_rgg": float(q2_over_q1_rgg),
        "pi_q2_over_q1_cont": float(q2_over_q1_cont),
        "passed": passed,
    }


# ==============================================================================
# P50B (5): HIGH-N 5D DEGREE-NORMALIZED STATIC SHEAR BENCHMARK VS CASIMIR
# ==============================================================================
def _build_5d_crystal_points(L5: float) -> tuple[np.ndarray, np.ndarray]:
    g1 = np.linspace(0.0, L5, 4, endpoint=False)
    grids = np.meshgrid(g1, g1, g1, g1, g1, indexing="ij")
    pts = np.stack([g.ravel() for g in grids], axis=-1)
    dx = _min_image(pts[:, None, :] - pts[None, :, :], L5)
    d = np.sqrt(np.sum(dx * dx, axis=-1))
    nn_mask = (d > 0.5) & (d < 1.1)
    return pts, nn_mask


def _run_5d_shear_high_n_benchmark() -> dict[str, Any]:
    """
    High-N 5D degree-normalized static shear benchmark (1 real scalar):
    compare 5D ProperDist RGG (N = 512, 8 seeds) against the exact continuum 5D
    torus Casimir reference, the 4^5 = 1024 hypercubic crystal, and 5D fixed-
    edge quenched Poisson glass.
    """
    L5 = 4.0
    ell5 = 0.55
    m2 = 1.0
    h = 2e-3
    Vol5 = L5 ** 5

    # Exact continuum 5D torus Casimir for 1 real scalar at (L5, ell5, m2)
    ns = np.arange(-5, 6)
    k0, k1, k2, k3, k4 = np.meshgrid(*([2.0 * math.pi * ns / L5] * 5), indexing="ij")
    k_rest = k2 * k2 + k3 * k3 + k4 * k4

    def _f_cas5(eps: float) -> float:
        k2_tot = math.exp(-eps) * k0 * k0 + math.exp(+eps) * k1 * k1 + k_rest
        lam = (2.0 / (ell5 * ell5)) * (1.0 - np.exp(-0.5 * ell5 * ell5 * k2_tot))
        return 0.5 * float(np.sum(np.log((lam + m2) / (2.0 / (ell5 * ell5) + m2)))) / Vol5

    casimir_5d_1rsc = (_f_cas5(1e-3) - 2.0 * _f_cas5(0.0) + _f_cas5(-1e-3)) / 1e-6

    pts_cub, nn_mask = _build_5d_crystal_points(L5)

    def _d2F_5d_norm_scalar(pts: np.ndarray, mode: str, fmask: np.ndarray | None = None) -> float:
        N_v = pts.shape[0]
        dx0_b = _min_image(pts[:, None, :] - pts[None, :, :], L5)
        rho = N_v / Vol5
        norm = 2.0 / (ell5 * ell5 * rho * ((2.0 * math.pi * ell5 * ell5) ** 2.5))
        F234 = np.ones((N_v, N_v), dtype=np.float64)
        if mode != "fixed_edge":
            for a_i in [2, 3, 4]:
                Fa = np.zeros((N_v, N_v), dtype=np.float64)
                for m_i in [-1, 0, 1]:
                    da = dx0_b[:, :, a_i] + m_i * L5
                    Fa += np.exp(-0.5 * da * da / (ell5 * ell5))
                F234 *= Fa

        def _f(eps: float) -> float:
            gd = np.array([math.exp(eps), math.exp(-eps), 1.0, 1.0, 1.0])
            if mode == "fixed_edge":
                d2 = np.sum((dx0_b * dx0_b) * gd[None, None, :], axis=-1)
                W = np.where(fmask, norm * np.exp(-0.5 * d2 / (ell5 * ell5)), 0.0)
                np.fill_diagonal(W, 0.0)
            else:
                W = np.zeros((N_v, N_v), dtype=np.float64)
                for m0_i in [-1, 0, 1]:
                    dx0_s = ((dx0_b[:, :, 0] + m0_i * L5) ** 2) * gd[0]
                    for m1_i in [-1, 0, 1]:
                        dx1_s = ((dx0_b[:, :, 1] + m1_i * L5) ** 2) * gd[1]
                        W += norm * np.exp(-0.5 * (dx0_s + dx1_s) / (ell5 * ell5)) * F234
                np.fill_diagonal(W, 0.0)
            deg = np.sum(W, axis=1)
            inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
            Lap = (2.0 / (ell5 * ell5)) * (np.eye(N_v) - inv_s[:, None] * W * inv_s[None, :])
            return 0.5 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lap), 0.0) + m2))) / Vol5

        f0 = _f(0.0)
        return (_f(+h) - 2.0 * f0 + _f(-h)) / (h * h)

    mu_cub = _d2F_5d_norm_scalar(pts_cub, "fixed_edge", nn_mask)
    fix_vals: list[float] = []
    smo_vals: list[float] = []
    for s in range(8):
        pts_p = _det_uniform_points(f"p50_5d_sh512_s{s}", 512, 5, L5)
        dx_p = _min_image(pts_p[:, None, :] - pts_p[None, :, :], L5)
        d_p = np.sqrt(np.sum(dx_p * dx_p, axis=-1))
        fmask_p = (d_p > 0.0) & (d_p < 1.35)
        fix_vals.append(_d2F_5d_norm_scalar(pts_p, "fixed_edge", fmask_p))
        smo_vals.append(_d2F_5d_norm_scalar(pts_p, "gaussian"))

    m_fix, s_fix = _mean_se(fix_vals)
    m_smo, s_smo = _mean_se(smo_vals)
    z_smo_vs_cas = abs(m_smo - casimir_5d_1rsc) / s_smo
    z_fix_vs_cas = abs(m_fix - casimir_5d_1rsc) / s_fix
    excess_cub = abs(mu_cub - casimir_5d_1rsc)
    excess_fix = abs(m_fix - casimir_5d_1rsc)
    excess_smo = max(abs(m_smo - casimir_5d_1rsc), s_smo)
    supp_vs_cub = excess_cub / excess_smo
    supp_vs_fix = excess_fix / excess_smo
    return {
        "operator_mode": "degree_normalized_5d_periodic",
        "N_rgg": 512,
        "N_crystal": 1024,
        "L5": L5,
        "ell5": ell5,
        "continuum_5d_torus_casimir_1RSc": float(casimir_5d_1rsc),
        "mu_5d_crystal_nn": float(mu_cub),
        "mu_5d_fixed_edge_mean": m_fix,
        "mu_5d_fixed_edge_se": s_fix,
        "mu_5d_proper_dist_mean": m_smo,
        "mu_5d_proper_dist_se": s_smo,
        "z_proper_dist_vs_casimir": float(z_smo_vs_cas),
        "z_fixed_edge_vs_casimir": float(z_fix_vs_cas),
        "excess_suppression_vs_crystal": float(supp_vs_cub),
        "excess_suppression_vs_fixed_edge": float(supp_vs_fix),
        "passed": bool(z_smo_vs_cas < 3.0 and z_fix_vs_cas > 30.0 and abs(mu_cub) > 0.04 and supp_vs_cub > 100.0 and supp_vs_fix > 50.0),
    }


# ==============================================================================
# FINITE-GRAPH EQUAL-DOF 5D CW CERTIFICATE (EXACT-ARITHMETIC INTERVAL CHECK)
# ==============================================================================
def _certify_finite_graph_cw(
    ev_B: np.ndarray,
    ev_F: np.ndarray,
    Vol: float,
    m0: float,
    yB: float,
    yF: float,
    xb: float = 0.4,
) -> dict[str, Any]:
    """
    Evaluate and certify the 5D equal-DOF finite-graph CW potential directly
    from matrix eigenvalues {ev_B} (N, weight +2) and {ev_F} (4N, weight -1/2),
    using the exact-arithmetic analytical tail lower bound and adaptive
    Taylor/Lipschitz interval bisection. (Float64 eigensolver/roundoff interval
    enclosures are outside this check.)
    """
    N_b = len(ev_B)
    N_f = len(ev_F)
    m02 = m0 * m0
    yB2, yF2 = yB * yB, yF * yF

    def _V1(u: float) -> float:
        tb = 2.0 * float(np.sum(np.log((ev_B + m02 + yB2 * u) / (ev_B + m02))))
        tf = -0.5 * float(np.sum(np.log((ev_F + m02 + yF2 * u) / (ev_F + m02))))
        return (tb + tf) / Vol

    def _V1p(u: float) -> float:
        tb = 2.0 * yB2 * float(np.sum(1.0 / (ev_B + m02 + yB2 * u)))
        tf = -0.5 * yF2 * float(np.sum(1.0 / (ev_F + m02 + yF2 * u)))
        return (tb + tf) / Vol

    def _V1pp(u: float) -> float:
        tb = -2.0 * (yB2 * yB2) * float(np.sum(1.0 / ((ev_B + m02 + yB2 * u) ** 2)))
        tf = +0.5 * (yF2 * yF2) * float(np.sum(1.0 / ((ev_F + m02 + yF2 * u) ** 2)))
        return (tb + tf) / Vol

    v1_xb = _V1(xb)
    v1p_xb = _V1p(xb)
    c4 = (v1_xb - xb * v1p_xb) / (xb * xb)
    c2 = -v1p_xb - 2.0 * c4 * xb

    def _V(u: float) -> float:
        return _V1(u) + c2 * u + c4 * u * u

    vp0 = _V1p(0.0) + c2
    vpp0_sig = 2.0 * vp0
    vpp_u_xb = _V1pp(xb) + 2.0 * c4
    vppsb_sig = 4.0 * xb * vpp_u_xb

    L2_bound = (
        2.0 * (yB2 ** 2) * float(np.sum(1.0 / ((ev_B + m02) ** 2)))
        + 0.5 * (yF2 ** 2) * float(np.sum(1.0 / ((ev_F + m02) ** 2)))
    ) / Vol + 2.0 * abs(c4)
    L3_bound = (
        4.0 * (yB2 ** 3) * float(np.sum(1.0 / ((ev_B + m02) ** 3)))
        + 1.0 * (yF2 ** 3) * float(np.sum(1.0 / ((ev_F + m02) ** 3)))
    ) / Vol

    lam_max = float(np.max(ev_B))
    mu_min = float(np.min(ev_F))
    v1_low_inf = (2.0 * N_b / Vol) * math.log((yB2 / yF2) * ((mu_min + m02) / (lam_max + m02)))
    B_low = min(0.0, v1_low_inf)

    if c4 > 0.0:
        disc = c2 * c2 + 4.0 * c4 * max(-B_low, 0.0)
        u_quad = (-c2 + math.sqrt(disc)) / (2.0 * c4)
        u_tail = max(xb + 0.25, u_quad + 0.25)
    else:
        u_tail = xb + 2.0

    u_diag = np.linspace(0.0, max(10.0, u_tail), 501)
    v_diag_min = float(min(_V(float(uv)) for uv in u_diag))

    cert_ok = False
    cert_margin = -1.0
    cert_evals = 0
    if N_f == 4 * N_b and c4 > 0.0 and vp0 > 0.0 and vpp_u_xb > 0.0:
        delta_0 = 0.5 * min(vp0 / L2_bound, 0.25 * xb)
        delta_b = 0.5 * min(3.0 * vpp_u_xb / L3_bound, 0.25 * xb)
        if delta_0 > 0.0 and delta_b > 0.0 and delta_0 < (xb - delta_b):
            def _certify_segment(lo: float, hi: float, max_depth: int = 18) -> tuple[bool, float, int]:
                v_lo, v_hi = _V(lo), _V(hi)
                stack: list[tuple[float, float, float, float, int]] = [(lo, hi, v_lo, v_hi, 0)]
                min_m = float("inf")
                evals = 2
                while stack:
                    a_s, b_s, va, vb, depth = stack.pop()
                    h_s = b_s - a_s
                    lb = min(va, vb) - 0.125 * L2_bound * (h_s * h_s)
                    if lb > 0.0:
                        if lb < min_m:
                            min_m = lb
                    elif depth < max_depth:
                        mid = 0.5 * (a_s + b_s)
                        vm = _V(mid)
                        evals += 1
                        stack.append((a_s, mid, va, vm, depth + 1))
                        stack.append((mid, b_s, vm, vb, depth + 1))
                    else:
                        return False, float(lb), evals
                return True, float(min_m), evals

            ok1, m1, e1 = _certify_segment(delta_0, xb - delta_b)
            ok2, m2, e2 = _certify_segment(xb + delta_b, u_tail)
            cert_evals = e1 + e2
            cert_margin = float(min(m1, m2))
            cert_ok = bool(ok1 and ok2 and cert_margin > 0.0)

    return {
        "c2": float(c2),
        "c4": float(c4),
        "Vpp_sigma_0": float(vpp0_sig),
        "Vpp_sigma_xb": float(vppsb_sig),
        "V1_low_inf_bound": float(v1_low_inf),
        "u_tail_analytical": float(u_tail),
        "L2_bound": float(L2_bound),
        "L3_bound": float(L3_bound),
        "cert_eval_count": int(cert_evals),
        "cert_interval_min_margin": float(cert_margin),
        "v_diag_min": float(v_diag_min),
        "cw_certified": bool(cert_ok and c4 > 0.0 and vpp0_sig > 0.0 and vppsb_sig > 0.0),
    }


# ==============================================================================
# SHARED SINGLE-OPERATOR 5D RGG ASSEMBLER (IDENTICAL FLAT OPERATORS FOR EM/CW/GRAV)
# ==============================================================================
class _RGG5DContext:
    """Precomputes vertex-pair geometry and exact 5D periodic factors on axes (3, 4)."""

    def __init__(self, pts: np.ndarray, L5: float, ell5: float, graph_mode: str, fixed_mask: np.ndarray | None = None):
        self.pts = pts
        self.N = pts.shape[0]
        self.L5 = L5
        self.ell5 = ell5
        self.Vol5 = L5 ** 5
        self.q1 = 2.0 * math.pi / L5
        self.graph_mode = graph_mode
        self.fixed_mask = fixed_mask
        self.dx0_b = _min_image(pts[:, None, :] - pts[None, :, :], L5)
        self.x0_i = pts[:, None, 0]
        self.x0_j = pts[None, :, 0]
        self.norm = 2.0 / (ell5 * ell5 * (self.N / self.Vol5) * ((2.0 * math.pi * ell5 * ell5) ** 2.5))
        self.shifts = [0] if graph_mode == "fixed_edge" else [-1, 0, 1]
        if graph_mode == "fixed_edge":
            e34 = np.exp(-0.5 * (self.dx0_b[:, :, 3] ** 2 + self.dx0_b[:, :, 4] ** 2) / (ell5 * ell5))
            self.F34 = e34
            self.G3_F4 = self.dx0_b[:, :, 3] * e34
            self.F3_G4 = self.dx0_b[:, :, 4] * e34
        else:
            F3 = np.zeros((self.N, self.N), dtype=np.float64)
            G3 = np.zeros((self.N, self.N), dtype=np.float64)
            F4 = np.zeros((self.N, self.N), dtype=np.float64)
            G4 = np.zeros((self.N, self.N), dtype=np.float64)
            for m_i in [-1, 0, 1]:
                d3 = self.dx0_b[:, :, 3] + m_i * L5
                e3 = np.exp(-0.5 * d3 * d3 / (ell5 * ell5))
                F3 += e3
                G3 += d3 * e3
                d4 = self.dx0_b[:, :, 4] + m_i * L5
                e4 = np.exp(-0.5 * d4 * d4 / (ell5 * ell5))
                F4 += e4
                G4 += d4 * e4
            self.F34 = F3 * F4
            self.G3_F4 = G3 * F4
            self.F3_G4 = F3 * G4


def _assemble_5d_rgg_operators(
    ctx: _RGG5DContext,
    r_W: float,
    xi_spin: float,
    *,
    A_amp: float = 0.0,
    A_pol: int = 1,
    A_exact_path: bool = True,
    pure_gauge_amp: float = 0.0,
    q_grav: float = 0.0,
    eps_grav: float = 0.0,
    force_curved_path: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    """
    Single shared 5D grain-graph operator assembler used identically by EM, CW,
    static shear, and 2-mode TT gravity. Sums all 3^5 periodic images symmetrically
    (for proper_dist) and applies unified degree normalization D^{-1/2}(...)D^{-1/2}
    to Lap_no, Lap_sp, and D_kin.
    """
    N = ctx.N
    L5 = ctx.L5
    ell5 = ctx.ell5
    q1 = ctx.q1
    has_em = (A_amp != 0.0) or (pure_gauge_amp != 0.0)
    has_grav = (eps_grav != 0.0) or force_curved_path

    W_abs = np.zeros((N, N), dtype=np.float64)
    W_c = np.zeros((N, N), dtype=np.complex128)
    W_Om0 = np.zeros((N, N), dtype=np.complex128)
    W_Om1 = np.zeros((N, N), dtype=np.complex128)
    W_Om2 = np.zeros((N, N), dtype=np.complex128)
    K0 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]
    KL1 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]
    KR1 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]
    KL2 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]
    KR2 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]

    c_hi = np.cos(q_grav * ctx.x0_i) if has_grav else None
    c_hj = np.cos(q_grav * ctx.x0_j) if has_grav else None
    s_hi = np.sin(q_grav * ctx.x0_i) if has_grav else None
    s_hj = np.sin(q_grav * ctx.x0_j) if has_grav else None

    for m0_i in ctx.shifts:
        dx0 = ctx.dx0_b[:, :, 0] + m0_i * L5
        xm0 = ctx.x0_j + 0.5 * dx0
        if has_em:
            em_fac = (np.sinc((q1 * dx0) / (2.0 * math.pi)) if A_exact_path else 1.0) * np.cos(q1 * xm0)
            phi_g = pure_gauge_amp * q1 * dx0 * em_fac
        else:
            em_fac = None
            phi_g = None

        if has_grav:
            th = 0.5 * q_grav * dx0
            A1_h = np.cos(q_grav * xm0) * np.sinc(th / math.pi)
            A2_h = 0.5 + 0.5 * np.cos(2.0 * q_grav * xm0) * np.sinc(2.0 * th / math.pi)
            small = np.abs(dx0) < 1e-3
            dx0_s = np.where(small, 1.0, dx0)
            qsm = q_grav * np.sin(q_grav * xm0)
            var_over = np.where(small, (1.0 / 12.0) * qsm ** 2, np.maximum(A2_h - A1_h * A1_h, 0.0) / (dx0_s * dx0_s))
            I1 = np.where(small, -qsm, (c_hi - c_hj) / dx0_s)
            I_nl = np.where(small, 0.5 * np.cos(q_grav * xm0) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * dx0_s))
            I_def = np.where(
                small,
                -(1.0 / 24.0) * (q_grav ** 3) * np.sin(q_grav * xm0) * np.cos(q_grav * xm0),
                -((c_hi - A1_h) ** 2 - (c_hj - A1_h) ** 2) / (4.0 * dx0_s ** 3),
            )
            Ja1i = np.zeros((N, N))
            Ja1j = np.zeros((N, N))
            Ja2di = np.zeros((N, N))
            Ja2dj = np.zeros((N, N))
            Ja2si = np.zeros((N, N))
            Ja2sj = np.zeros((N, N))
            if eps_grav != 0.0 and q_grav != 0.0:
                for tk, wk in zip(GL_T, GL_W):
                    xt = ctx.x0_j + tk * dx0
                    h0t = np.cos(q_grav * xt)
                    h0pt = -q_grav * np.sin(q_grav * xt)
                    h0ppt = -(q_grav * q_grav) * h0t
                    eh = np.where(
                        small,
                        0.25 * tk * (tk - 1.0) * h0pt,
                        0.5 * (np.sin(q_grav * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q_grav * dx0_s * dx0_s),
                    )
                    Ja1i += wk * tk * 0.5 * h0pt
                    Ja1j -= wk * (1.0 - tk) * 0.5 * h0pt
                    Ja2di += wk * tk * 0.5 * h0ppt * eh
                    Ja2dj -= wk * (1.0 - tk) * 0.5 * h0ppt * eh
                    Ja2si += wk * tk * 0.5 * h0pt * (2.0 * A1_h - h0t)
                    Ja2sj -= wk * (1.0 - tk) * 0.5 * h0pt * (2.0 * A1_h - h0t)
            c1_g = 1.0 + eps_grav * A1_h + (eps_grav * eps_grav) * (A1_h * A1_h - 0.5 * A2_h)
            c2_g = 1.0 - eps_grav * A1_h + (eps_grav * eps_grav) * (A1_h * A1_h - 0.5 * A2_h)
            em_hi, ep_hi = np.exp(-0.5 * eps_grav * c_hi), np.exp(+0.5 * eps_grav * c_hi)
            em_hj, ep_hj = np.exp(-0.5 * eps_grav * c_hj), np.exp(+0.5 * eps_grav * c_hj)

        for m1_i in ctx.shifts:
            dx1 = ctx.dx0_b[:, :, 1] + m1_i * L5
            dx1s = dx1 * dx1
            if has_em:
                phi = A_amp * (dx0 if A_pol == 0 else dx1) * em_fac + phi_g
                U_em = np.exp(1.0j * phi)
            else:
                U_em = 1.0

            for m2_i in ctx.shifts:
                dx2 = ctx.dx0_b[:, :, 2] + m2_i * L5
                dx2s = dx2 * dx2
                if has_grav:
                    dd, ds = dx1s - dx2s, dx1s + dx2s
                    d2_012 = dx0 * dx0 + dx1s * c1_g + dx2s * c2_g - 0.25 * (eps_grav * eps_grav) * (dd * dd) * var_over
                else:
                    d2_012 = dx0 * dx0 + dx1s + dx2s
                wm012 = ctx.norm * np.exp(-0.5 * d2_012 / (ell5 * ell5))
                if ctx.graph_mode == "fixed_edge":
                    wm012 = np.where(ctx.fixed_mask, wm012, 0.0)
                if m0_i == 0 and m1_i == 0 and m2_i == 0:
                    np.fill_diagonal(wm012, 0.0)
                wm = wm012 * ctx.F34
                W_abs += wm
                wm_u = wm * U_em
                W_c += wm_u

                if has_grav:
                    a_sp = -0.25 * xi_spin * dx1 * (eps_grav * I1 + (eps_grav * eps_grav) * (A1_h * I1 + I_nl + dd * I_def))
                    b_sp = +0.25 * xi_spin * dx2 * (eps_grav * I1 + (eps_grav * eps_grav) * (-A1_h * I1 - I_nl + dd * I_def))
                    r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
                    c0_o = np.cos(r_sp)
                    sc_o = np.sinc(r_sp / math.pi)
                    c1_o, c2_o = sc_o * a_sp, sc_o * b_sp
                    W_Om0 += wm_u * c0_o
                    W_Om1 += wm_u * c1_o
                    W_Om2 += wm_u * c2_o

                    B_g = -0.5 * dd * var_over
                    p1 = dx1 * (c1_g + (eps_grav * eps_grav) * B_g)
                    p2 = dx2 * (c2_g - (eps_grav * eps_grav) * B_g)
                    ui = [dx0 + eps_grav * dd * Ja1i + (eps_grav * eps_grav) * ((dd * dd) * Ja2di + ds * Ja2si), em_hi * p1, ep_hi * p2]
                    uj = [dx0 + eps_grav * dd * Ja1j + (eps_grav * eps_grav) * ((dd * dd) * Ja2dj + ds * Ja2sj), em_hj * p1, ep_hj * p2]
                    for a in range(3):
                        K0[a] += 0.25j * wm_u * (ui[a] + uj[a]) * c0_o
                        KL1[a] += 0.25j * wm_u * ui[a] * c1_o
                        KR1[a] += 0.25j * wm_u * uj[a] * c1_o
                        KL2[a] += 0.25j * wm_u * ui[a] * c2_o
                        KR2[a] += 0.25j * wm_u * uj[a] * c2_o
                    for a, wg in [(3, wm012 * ctx.G3_F4 * U_em), (4, wm012 * ctx.F3_G4 * U_em)]:
                        K0[a] += 0.5j * wg * c0_o
                        KL1[a] += 0.25j * wg * c1_o
                        KR1[a] += 0.25j * wg * c1_o
                        KL2[a] += 0.25j * wg * c2_o
                        KR2[a] += 0.25j * wg * c2_o
                else:
                    W_Om0 += wm_u
                    K0[0] += 0.5j * wm_u * dx0
                    K0[1] += 0.5j * wm_u * dx1
                    K0[2] += 0.5j * wm_u * dx2
                    K0[3] += 0.5j * (wm012 * ctx.G3_F4 * U_em)
                    K0[4] += 0.5j * (wm012 * ctx.F3_G4 * U_em)

    deg = np.sum(W_abs, axis=1)
    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
    sk = (2.0 / (ell5 * ell5)) * inv_s[:, None] * inv_s[None, :]
    Lap_no = (2.0 / (ell5 * ell5)) * (np.eye(N, dtype=np.complex128) - inv_s[:, None] * W_c * inv_s[None, :])
    W_Om_n = np.kron(_I4, inv_s[:, None] * W_Om0 * inv_s[None, :])
    if has_grav:
        W_Om_n = (
            W_Om_n
            + np.kron(G10_5, inv_s[:, None] * W_Om1 * inv_s[None, :])
            + np.kron(G20_5, inv_s[:, None] * W_Om2 * inv_s[None, :])
        )
    Lap_sp = (2.0 / (ell5 * ell5)) * (np.eye(4 * N, dtype=np.complex128) - W_Om_n)
    D_kin = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    for a in range(5):
        D_kin += np.kron(GAM5[a], sk * K0[a])
        if has_grav:
            D_kin += (
                np.kron(LG1_5[a], sk * KL1[a])
                + np.kron(RG1_5[a], sk * KR1[a])
                + np.kron(LG2_5[a], sk * KL2[a])
                + np.kron(RG2_5[a], sk * KR2[a])
            )
    MW = D_kin + 1.0j * (0.5 * r_W * ell5) * Lap_sp
    herm_err = max(
        float(np.max(np.abs(Lap_no - Lap_no.conj().T))),
        float(np.max(np.abs(Lap_sp - Lap_sp.conj().T))),
        float(np.max(np.abs(D_kin - D_kin.conj().T))),
    )
    return Lap_no, D_kin, Lap_sp, MW, herm_err, float(np.min(deg))


def _spin5_link_intertwining_error(xi_spin: float) -> float:
    """Measure exact Spin(5) Dirac intertwining ||(gam.u_i) Om - Om (gam.u_j)|| on the BVP benchmark link at eps=1e-2."""
    q0_t = 1.3
    xj0, xi0 = 0.4, 1.1
    dx0, dx1, dx2, dx3, dx4 = 0.7, 0.8, -0.5, 0.25, -0.3
    eps = 1e-2
    xm = xj0 + 0.5 * dx0
    th = 0.5 * q0_t * dx0
    A1 = math.cos(q0_t * xm) * float(np.sinc(th / math.pi))
    A2 = 0.5 + 0.5 * math.cos(2.0 * q0_t * xm) * float(np.sinc(2.0 * th / math.pi))
    var_over = (A2 - A1 * A1) / (dx0 * dx0)
    hi, hj = math.cos(q0_t * xi0), math.cos(q0_t * xj0)
    dd, ds = dx1 * dx1 - dx2 * dx2, dx1 * dx1 + dx2 * dx2
    c1_g = 1.0 + eps * A1 + (eps * eps) * (A1 * A1 - 0.5 * A2)
    c2_g = 1.0 - eps * A1 + (eps * eps) * (A1 * A1 - 0.5 * A2)
    B_g = -0.5 * dd * var_over
    p1 = dx1 * (c1_g + (eps * eps) * B_g)
    p2 = dx2 * (c2_g - (eps * eps) * B_g)
    x0_t = xj0 + GL_T * dx0
    h0 = np.cos(q0_t * x0_t)
    h0p = -q0_t * np.sin(q0_t * x0_t)
    h0pp = -(q0_t * q0_t) * h0
    eta_t = 0.5 * dd * (np.sin(q0_t * x0_t) - (1.0 - GL_T) * math.sin(q0_t * xj0) - GL_T * math.sin(q0_t * xi0)) / (q0_t * dx0 * dx0)
    a1_t = 0.5 * dd * h0p
    a2_t = 0.5 * (dd * h0pp * eta_t + ds * h0p * (2.0 * A1 - h0))
    u0_i = dx0 + eps * float(np.sum(GL_W * GL_T * a1_t)) + (eps * eps) * float(np.sum(GL_W * GL_T * a2_t))
    u0_j = dx0 - eps * float(np.sum(GL_W * (1.0 - GL_T) * a1_t)) - (eps * eps) * float(np.sum(GL_W * (1.0 - GL_T) * a2_t))
    ui = [u0_i, math.exp(-0.5 * eps * hi) * p1, math.exp(+0.5 * eps * hi) * p2, dx3, dx4]
    uj = [u0_j, math.exp(-0.5 * eps * hj) * p1, math.exp(+0.5 * eps * hj) * p2, dx3, dx4]
    I1 = (hi - hj) / dx0
    I_nl = -(hi * hi - hj * hj) / (4.0 * dx0)
    I_def = -(dd / (4.0 * dx0 ** 3)) * ((hi - A1) ** 2 - (hj - A1) ** 2)
    a_sp = -0.25 * xi_spin * dx1 * (eps * I1 + (eps * eps) * (A1 * I1 + I_nl + I_def))
    b_sp = +0.25 * xi_spin * dx2 * (eps * I1 + (eps * eps) * (-A1 * I1 - I_nl + I_def))
    r_sp = math.hypot(a_sp, b_sp)
    Om = math.cos(r_sp) * _I4 + float(np.sinc(r_sp / math.pi)) * (a_sp * G10_5 + b_sp * G20_5)
    gu_i = sum(ui[a] * GAM5[a] for a in range(5))
    gu_j = sum(uj[a] * GAM5[a] for a in range(5))
    return float(sla.norm(gu_i @ Om - Om @ gu_j))


def _evaluate_5d_rgg_model_all_seeds(
    name: str,
    control_type: str,
    ctxs: list[_RGG5DContext],
    m0: float,
    r_W: float,
    xi_spin: float,
    yB: float,
    yF: float,
    *,
    exact_path: bool = True,
) -> dict[str, Any]:
    """
    Evaluate EM (with independent A + d alpha matrix-entry gauge test), CW,
    static shear (q0), and 2-mode TT gravity (q1, q2) across ALL ensemble
    realizations on the exact same shared 5D operator assembler, plus explicit
    flat-background matrix equality checks between EM and gravity paths.
    """
    n_ens = len(ctxs)
    L5 = ctxs[0].L5
    ell5 = ctxs[0].ell5
    Vol5 = ctxs[0].Vol5
    q1 = ctxs[0].q1
    q2 = 2.0 * q1
    N = ctxs[0].N
    hA = 5e-3
    h5 = 5e-3

    # Direct flat-background equality check on seed 0 between EM path (has_grav=False) and curved path (eps_grav=0, force_curved_path=True)
    L_em0, D_em0, Lsp_em0, MW_em0, _, _ = _assemble_5d_rgg_operators(ctxs[0], r_W, xi_spin, A_exact_path=exact_path)
    L_gr0, D_gr0, Lsp_gr0, MW_gr0, _, _ = _assemble_5d_rgg_operators(
        ctxs[0], r_W, xi_spin, q_grav=q1, eps_grav=0.0, force_curved_path=True
    )
    flat_match = {
        "Lap_no_max_diff": float(np.max(np.abs(L_em0 - L_gr0))),
        "D_kin_max_diff": float(np.max(np.abs(D_em0 - D_gr0))),
        "Lap_sp_max_diff": float(np.max(np.abs(Lsp_em0 - Lsp_gr0))),
        "MW_max_diff": float(np.max(np.abs(MW_em0 - MW_gr0))),
    }
    flat_match["max_diff"] = float(max(flat_match.values()))

    gauge_B_errs: list[float] = []
    gauge_F_errs: list[float] = []
    ward_B_list: list[float] = []
    ward_F_list: list[float] = []
    ZB_list: list[float] = []
    ZF_list: list[float] = []
    Ztot_list: list[float] = []
    em_herm_max = 0.0
    chol_vs_svd_max = 0.0
    min_deg_w = float("inf")
    para_neg_total = 0
    para_min_wt = float("inf")

    c4_list: list[float] = []
    c2_list: list[float] = []
    vpp0_list: list[float] = []
    vppsb_list: list[float] = []
    cw_margins: list[float] = []
    cw_cert_count = 0
    cw_seed0_detail: dict[str, Any] = {}

    sh_sc, sh_di, sh_tot = [], [], []
    tt1_sc, tt1_di, tt1_tot = [], [], []
    tt2_sc, tt2_di, tt2_tot = [], [], []
    grav_herm_max = 0.0

    for idx, ctx in enumerate(ctxs):
        # 1. Flat operator & exact eigenvalues (shared identically by EM, CW, and Gravity)
        Lap0, _, _, MW0, h0, md0 = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, A_exact_path=exact_path)
        em_herm_max = max(em_herm_max, h0)
        min_deg_w = min(min_deg_w, md0)
        evB0, vecB0 = sla.eigh(Lap0)
        evB0 = np.maximum(evB0, 0.0)
        H_F0 = blas.zherk(1.0, MW0, trans=2, lower=1)
        H_F0.flat[:: H_F0.shape[0] + 1] += m0 * m0
        evF0_tot, vecF0 = sla.eigh(H_F0, lower=True)
        evF0 = np.maximum(evF0_tot - m0 * m0, 0.0)
        if idx == 0:
            chol_vs_svd_max = max(
                chol_vs_svd_max,
                abs(_logdet_dirac_hpd(MW0, m0 * m0) - float(np.sum(np.log(sla.svdvals(MW0) ** 2 + m0 * m0)))),
            )

        # 2. Independent matrix-entry U(1) gauge test: assemble A + d alpha(x0) independently vs Om H(A) Om^dag
        alpha_g = 0.35 * np.sin(q1 * ctx.pts[:, 0])
        Om = np.diag(np.exp(1.0j * alpha_g))
        Om4 = np.kron(_I4, Om)
        L_bg, _, _, M_bg, _, _ = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, A_amp=0.25, A_pol=1, A_exact_path=exact_path)
        L_gt, _, _, M_gt, _, _ = _assemble_5d_rgg_operators(
            ctx, r_W, xi_spin, A_amp=0.25, A_pol=1, A_exact_path=exact_path, pure_gauge_amp=0.35
        )
        gauge_B_errs.append(float(np.max(np.abs(L_gt - Om @ L_bg @ Om.conj().T))))
        gauge_F_errs.append(float(np.max(np.abs(M_gt - Om4 @ M_bg @ Om4.conj().T))))

        # 3. Longitudinal U(1) Ward & transverse Maxwell stiffness Z_EM
        gb0 = 2.0 * float(np.sum(np.log(evB0 + m0 * m0))) / Vol5
        gf0 = -0.5 * float(np.sum(np.log(evF0 + m0 * m0))) / Vol5

        def _gam_em(amp: float, pol: int) -> tuple[float, float]:
            Lp, _, _, Mp, _, _ = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, A_amp=amp, A_pol=pol, A_exact_path=exact_path)
            gb = 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lp), 0.0) + m0 * m0))) / Vol5
            gf = -0.5 * _logdet_dirac_hpd(Mp, m0 * m0) / Vol5
            return gb, gf

        gbpL, gfpL = _gam_em(+hA, 0)
        gbmL, gfmL = _gam_em(-hA, 0)
        gbpT, gfpT = _gam_em(+hA, 1)
        gbmT, gfmT = _gam_em(-hA, 1)
        ward_B_list.append(abs((gbpL - 2.0 * gb0 + gbmL) / (hA * hA)))
        ward_F_list.append(abs((gfpL - 2.0 * gf0 + gfmL) / (hA * hA)))
        zb = 2.0 * ((gbpT - 2.0 * gb0 + gbmT) / (hA * hA)) / (q1 * q1)
        zf = 2.0 * ((gfpT - 2.0 * gf0 + gfmT) / (hA * hA)) / (q1 * q1)
        ZB_list.append(zb)
        ZF_list.append(zf)
        Ztot_list.append(zb + zf)

        # 4. Paramagnetic current-correlator weights across all N^2 + (4N)^2 pairs (checked on seed 0 & all seeds)
        Lap_p, _, _, MW_p, _, _ = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, A_amp=+1e-5, A_pol=1, A_exact_path=exact_path)
        Lap_m, _, _, MW_m, _, _ = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, A_amp=-1e-5, A_pol=1, A_exact_path=exact_path)
        J1_B = (Lap_p - Lap_m) / 2e-5
        Hp_lo = blas.zherk(1.0, MW_p, trans=2, lower=1)
        Hm_lo = blas.zherk(1.0, MW_m, trans=2, lower=1)
        J1_F_lo = (Hp_lo - Hm_lo) / 2e-5
        J1_F = np.tril(J1_F_lo) + np.tril(J1_F_lo, -1).conj().T
        em_herm_max = max(em_herm_max, float(np.max(np.abs(J1_B - J1_B.conj().T))), float(np.max(np.abs(J1_F - J1_F.conj().T))))
        En_B = np.sqrt(evB0 + m0 * m0)
        wts_B = (np.abs(vecB0.conj().T @ J1_B @ vecB0) ** 2) / (En_B[:, None] * En_B[None, :])
        En_F = np.sqrt(evF0 + m0 * m0)
        wts_F = (np.abs(vecF0.conj().T @ J1_F @ vecF0) ** 2) / (En_F[:, None] * En_F[None, :])
        para_neg_total += int(np.sum(wts_B < 0.0)) + int(np.sum(wts_F < 0.0))
        para_min_wt = min(para_min_wt, float(np.min(wts_B)), float(np.min(wts_F)))

        # 5. Finite-graph equal-DOF CW certification on EVERY realization
        cw_s = _certify_finite_graph_cw(evB0, evF0, Vol5, m0, yB, yF)
        c4_list.append(cw_s["c4"])
        c2_list.append(cw_s["c2"])
        vpp0_list.append(cw_s["Vpp_sigma_0"])
        vppsb_list.append(cw_s["Vpp_sigma_xb"])
        cw_margins.append(cw_s["cert_interval_min_margin"])
        if cw_s["cw_certified"]:
            cw_cert_count += 1
        if idx == 0:
            cw_seed0_detail = cw_s

        # 6. Static shear (q0 = 0) and 2-mode TT gravity (q1, q2) on the exact same realization
        def _gam_g(qv: float, eps: float) -> tuple[float, float, float]:
            Lg, _, _, Mg, hg, _ = _assemble_5d_rgg_operators(ctx, r_W, xi_spin, q_grav=qv, eps_grav=eps)
            fb = 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lg), 0.0) + m0 * m0))) / Vol5
            ff = -0.5 * _logdet_dirac_hpd(Mg, m0 * m0) / Vol5
            return fb, ff, hg

        for qv, sc_l, di_l, tot_l in [(0.0, sh_sc, sh_di, sh_tot), (q1, tt1_sc, tt1_di, tt1_tot), (q2, tt2_sc, tt2_di, tt2_tot)]:
            bp, fp, hp = _gam_g(qv, +h5)
            bm, fm, hm = _gam_g(qv, -h5)
            grav_herm_max = max(grav_herm_max, hp, hm)
            sc_l.append((bp - 2.0 * gb0 + bm) / (h5 * h5))
            di_l.append((fp - 2.0 * gf0 + fm) / (h5 * h5))
            tot_l.append(((bp + fp) - 2.0 * (gb0 + gf0) + (bm + fm)) / (h5 * h5))

    sh_m, sh_se = _mean_se(sh_tot)
    sh_bm, _ = _mean_se(sh_sc)
    sh_fm, _ = _mean_se(sh_di)
    t1_m, t1_se = _mean_se(tt1_tot)
    t1_bm, t1_bse = _mean_se(tt1_sc)
    t1_fm, t1_fse = _mean_se(tt1_di)
    t2_m, t2_se = _mean_se(tt2_tot)
    t2_bm, t2_bse = _mean_se(tt2_sc)
    t2_fm, t2_fse = _mean_se(tt2_di)
    zb_m, zb_se = _mean_se(ZB_list)
    zf_m, zf_se = _mean_se(ZF_list)
    zt_m, zt_se = _mean_se(Ztot_list)
    c4_m, c4_se = _mean_se(c4_list)
    vpp0_m, vpp0_se = _mean_se(vpp0_list)
    vppsb_m, vppsb_se = _mean_se(vppsb_list)
    intertwine_err = _spin5_link_intertwining_error(xi_spin)

    return {
        "name": name,
        "control_type": control_type,
        "params": {
            "N": N,
            "L5": L5,
            "ell5": ell5,
            "m0": m0,
            "r_W": r_W,
            "xi_spin": xi_spin,
            "yB": yB,
            "yF": yF,
            "graph_mode": ctxs[0].graph_mode,
            "exact_path": exact_path,
            "n_ensemble": n_ens,
        },
        "flat_operator_equality": flat_match,
        "em": {
            "n_ensemble": n_ens,
            "min_vertex_degree_w": float(min_deg_w),
            "chol_vs_svd_logdet_err": float(chol_vs_svd_max),
            "gauge_mat_B_max_err": float(max(gauge_B_errs)),
            "gauge_mat_F_max_err": float(max(gauge_F_errs)),
            "herm_max_err": float(em_herm_max),
            "ward_long_B_max": float(max(ward_B_list)),
            "ward_long_F_max": float(max(ward_F_list)),
            "ward_long_max": float(max(max(ward_B_list), max(ward_F_list))),
            "Z_EM_2CSc_mean": zb_m,
            "Z_EM_2CSc_se": zb_se,
            "Z_EM_1Di_mean": zf_m,
            "Z_EM_1Di_se": zf_se,
            "Z_EM_tot_mean": zt_m,
            "Z_EM_tot_se": zt_se,
            "all_seeds_Z_EM_pos": bool(all(z > 0.0 for z in ZB_list) and all(z > 0.0 for z in ZF_list)),
            "para_pair_count_total": int(n_ens * (N * N + (4 * N) * (4 * N))),
            "para_neg_count_total": int(para_neg_total),
            "para_min_wt": float(para_min_wt),
        },
        "gravity": {
            "n_ensemble": n_ens,
            "q1": float(q1),
            "q2": float(q2),
            "grav_herm_max_err": float(grav_herm_max),
            "spin5_intertwine_err_eps1e2": float(intertwine_err),
            "pi_shear_q0_2CSc_mean": sh_bm,
            "pi_shear_q0_1Di_mean": sh_fm,
            "pi_shear_q0_tot_mean": sh_m,
            "pi_shear_q0_tot_se": sh_se,
            "pi_tt_q1_2CSc_mean": t1_bm,
            "pi_tt_q1_2CSc_se": t1_bse,
            "pi_tt_q1_1Di_mean": t1_fm,
            "pi_tt_q1_1Di_se": t1_fse,
            "pi_tt_q1_tot_mean": t1_m,
            "pi_tt_q1_tot_se": t1_se,
            "M53_q1_2CSc_mean": float(4.0 * t1_bm / (q1 * q1)),
            "M53_q1_1Di_mean": float(4.0 * t1_fm / (q1 * q1)),
            "M53_q1_tot_mean": float(4.0 * t1_m / (q1 * q1)),
            "M53_q1_tot_se": float(4.0 * t1_se / (q1 * q1)),
            "pi_tt_q2_2CSc_mean": t2_bm,
            "pi_tt_q2_2CSc_se": t2_bse,
            "pi_tt_q2_1Di_mean": t2_fm,
            "pi_tt_q2_1Di_se": t2_fse,
            "pi_tt_q2_tot_mean": t2_m,
            "pi_tt_q2_tot_se": t2_se,
            "M53_q2_2CSc_mean": float(4.0 * t2_bm / (q2 * q2)),
            "M53_q2_1Di_mean": float(4.0 * t2_fm / (q2 * q2)),
            "M53_q2_tot_mean": float(4.0 * t2_m / (q2 * q2)),
            "M53_q2_tot_se": float(4.0 * t2_se / (q2 * q2)),
            "pi_q2_over_q1_ratio": float(t2_m / t1_m) if abs(t1_m) > 1e-12 else float("nan"),
        },
        "cw": {
            "n_ensemble": n_ens,
            "tuning_policy": "c2,c4 tuned per graph for exact V(0)=V(xb)=0 degeneracy; all seeds certified independently",
            "c4_mean": c4_m,
            "c4_se": c4_se,
            "Vpp_sigma_0_mean": vpp0_m,
            "Vpp_sigma_0_se": vpp0_se,
            "Vpp_sigma_xb_mean": vppsb_m,
            "Vpp_sigma_xb_se": vppsb_se,
            "cert_min_margin_across_ens": float(min(cw_margins)),
            "certified_seed_count": int(cw_cert_count),
            "cw_certified_all_seeds": bool(cw_cert_count == n_ens),
            "seed0_detail": cw_seed0_detail,
        },
    }


def _evaluate_5d_crystal_model(L5: float, ell5: float, m0: float, r_W: float, yB: float, yF: float) -> dict[str, Any]:
    """
    Evaluate the explicit 4^5 = 1024 5D hypercubic NN crystal using the exact
    same (L5, ell5, m0, r_W, yB, yF), unified degree normalization on Lap_no,
    Lap_sp, and D_kin, and exact Levi-Civita Spin(5) orientation, via the exact
    256-sector Bloch decomposition (verified against 1024x1024 real space).
    """
    pts_c, nn_mask = _build_5d_crystal_points(L5)
    N = pts_c.shape[0]
    Vol5 = L5 ** 5
    q1 = 2.0 * math.pi / L5
    q2 = 2.0 * q1
    rho_c = N / Vol5
    norm_c = 2.0 / (ell5 * ell5 * rho_c * ((2.0 * math.pi * ell5 * ell5) ** 2.5))
    w_nn = norm_c * math.exp(-0.5 / (ell5 * ell5))
    ks = 2.0 * math.pi * np.arange(4) / 4.0
    k_perp = np.stack([g.ravel() for g in np.meshgrid(ks, ks, ks, ks, indexing="ij")], axis=-1)
    x0_sites = np.arange(4, dtype=np.float64)

    W0_real = np.where(nn_mask, w_nn, 0.0)
    deg_real = np.sum(W0_real, axis=1)
    inv_real = 1.0 / np.sqrt(deg_real)
    Lap0_real = (2.0 / (ell5 * ell5)) * (np.eye(N) - inv_real[:, None] * W0_real * inv_real[None, :])
    evB_real = np.sort(np.maximum(sla.eigvalsh(Lap0_real), 0.0))

    def _crystal_em_blocks(A_amp: float, pol: int, pure_gauge_amp: float = 0.0) -> tuple[list[np.ndarray], list[np.ndarray], float]:
        deg_c = 10.0 * w_nn
        inv_d = 1.0 / deg_c
        sk_c = (2.0 / (ell5 * ell5)) * inv_d
        W0_m = np.zeros((4, 4), dtype=np.complex128)
        K0_m = np.zeros((4, 4), dtype=np.complex128)
        for j in range(4):
            for sgn in [-1, 1]:
                i = (j + sgn) % 4
                dx0 = float(sgn)
                xm0 = x0_sites[j] + 0.5 * dx0
                fac = float(np.sinc((q1 * dx0) / (2.0 * math.pi))) * math.cos(q1 * xm0)
                phi0 = (A_amp * dx0 * fac if pol == 0 else 0.0) + pure_gauge_amp * q1 * dx0 * fac
                u0 = complex(math.cos(phi0), math.sin(phi0))
                W0_m[i, j] += w_nn * u0
                K0_m[i, j] += 0.5j * w_nn * dx0 * u0
        phi1_x0 = (A_amp * np.cos(q1 * x0_sites)) if pol == 1 else np.zeros(4)
        lap_list: list[np.ndarray] = []
        mw_list: list[np.ndarray] = []
        h_max = 0.0
        for kp in k_perp:
            w_diag = 2.0 * w_nn * (np.cos(kp[0] - phi1_x0) + math.cos(kp[1]) + math.cos(kp[2]) + math.cos(kp[3]))
            Lap_b = (2.0 / (ell5 * ell5)) * (np.eye(4, dtype=np.complex128) - inv_d * (W0_m + np.diag(w_diag)))
            D_k = (
                np.kron(GAM5[0], sk_c * K0_m)
                + np.kron(GAM5[1], np.diag(sk_c * w_nn * np.sin(kp[0] - phi1_x0)))
                + np.kron(GAM5[2], np.diag(np.full(4, sk_c * w_nn * math.sin(kp[1]))))
                + np.kron(GAM5[3], np.diag(np.full(4, sk_c * w_nn * math.sin(kp[2]))))
                + np.kron(GAM5[4], np.diag(np.full(4, sk_c * w_nn * math.sin(kp[3]))))
            )
            MW_b = D_k + 1.0j * (0.5 * r_W * ell5) * np.kron(_I4, Lap_b)
            h_max = max(h_max, float(np.max(np.abs(Lap_b - Lap_b.conj().T))), float(np.max(np.abs(D_k - D_k.conj().T))))
            lap_list.append(Lap_b)
            mw_list.append(MW_b)
        return lap_list, mw_list, h_max

    # Independent A + d alpha(x0) matrix-entry gauge check across all 256 Bloch sectors
    alpha_x0 = 0.35 * np.sin(q1 * x0_sites)
    Om4 = np.diag(np.exp(1.0j * alpha_x0))
    Om16 = np.kron(_I4, Om4)
    laps_bg, mws_bg, _ = _crystal_em_blocks(0.25, 1, 0.0)
    laps_gt, mws_gt, _ = _crystal_em_blocks(0.25, 1, 0.35)
    g_err_B = max(float(np.max(np.abs(lg - Om4 @ lb @ Om4.conj().T))) for lb, lg in zip(laps_bg, laps_gt))
    g_err_F = max(float(np.max(np.abs(mg - Om16 @ mb @ Om16.conj().T))) for mb, mg in zip(mws_bg, mws_gt))

    laps0, mws0, h_em0 = _crystal_em_blocks(0.0, 1, 0.0)
    evB_blocks, evF_blocks, vecB_blocks, vecF_blocks = [], [], [], []
    for lb, mb in zip(laps0, mws0):
        eb, vb = sla.eigh(lb)
        evB_blocks.append(np.maximum(eb, 0.0))
        vecB_blocks.append(vb)
        hf0 = mb.conj().T @ mb + (m0 * m0) * np.eye(16, dtype=np.complex128)
        ef_tot, vf = sla.eigh(hf0)
        evF_blocks.append(np.maximum(ef_tot - m0 * m0, 0.0))
        vecF_blocks.append(vf)
    evB0 = np.concatenate(evB_blocks)
    evF0 = np.concatenate(evF_blocks)
    bloch_vs_real_err = float(np.max(np.abs(np.sort(evB0) - evB_real)))

    def _gam_cub_em(amp: float, pol: int) -> tuple[float, float]:
        lbs, mbs, _ = _crystal_em_blocks(amp, pol, 0.0)
        gb = 2.0 * sum(float(np.sum(np.log(np.maximum(sla.eigvalsh(lb), 0.0) + m0 * m0))) for lb in lbs) / Vol5
        gf = -0.5 * sum(_logdet_dirac_hpd(mb, m0 * m0) for mb in mbs) / Vol5
        return gb, gf

    hA = 5e-3
    gb0 = 2.0 * float(np.sum(np.log(evB0 + m0 * m0))) / Vol5
    gf0 = -0.5 * float(np.sum(np.log(evF0 + m0 * m0))) / Vol5
    gbpL, gfpL = _gam_cub_em(+hA, 0)
    gbmL, gfmL = _gam_cub_em(-hA, 0)
    gbpT, gfpT = _gam_cub_em(+hA, 1)
    gbmT, gfmT = _gam_cub_em(-hA, 1)
    piB_L = (gbpL - 2.0 * gb0 + gbmL) / (hA * hA)
    piF_L = (gfpL - 2.0 * gf0 + gfmL) / (hA * hA)
    ZB = 2.0 * ((gbpT - 2.0 * gb0 + gbmT) / (hA * hA)) / (q1 * q1)
    ZF = 2.0 * ((gfpT - 2.0 * gf0 + gfmT) / (hA * hA)) / (q1 * q1)

    laps_p, mws_p, _ = _crystal_em_blocks(+1e-5, 1, 0.0)
    laps_m, mws_m, _ = _crystal_em_blocks(-1e-5, 1, 0.0)
    neg_cnt = 0
    min_wt = float("inf")
    h_j_max = h_em0
    for idx_k in range(len(k_perp)):
        jB = (laps_p[idx_k] - laps_m[idx_k]) / 2e-5
        jF = (mws_p[idx_k].conj().T @ mws_p[idx_k] - mws_m[idx_k].conj().T @ mws_m[idx_k]) / 2e-5
        h_j_max = max(h_j_max, float(np.max(np.abs(jB - jB.conj().T))), float(np.max(np.abs(jF - jF.conj().T))))
        eB_k = np.sqrt(evB_blocks[idx_k] + m0 * m0)
        wB = (np.abs(vecB_blocks[idx_k].conj().T @ jB @ vecB_blocks[idx_k]) ** 2) / (eB_k[:, None] * eB_k[None, :])
        eF_k = np.sqrt(evF_blocks[idx_k] + m0 * m0)
        wF = (np.abs(vecF_blocks[idx_k].conj().T @ jF @ vecF_blocks[idx_k]) ** 2) / (eF_k[:, None] * eF_k[None, :])
        neg_cnt += int(np.sum(wB < 0.0)) + int(np.sum(wF < 0.0))
        min_wt = min(min_wt, float(np.min(wB)), float(np.min(wF)))
    pair_count = len(k_perp) * (4 * 4 + 16 * 16)

    def _gam_cub_grav(q0: float, eps: float) -> tuple[float, float, float, float]:
        h_x0 = eps * np.cos(q0 * x0_sites)
        hp_x0 = -eps * q0 * np.sin(q0 * x0_sites)
        c0_cos = np.cos(q0 * x0_sites)
        var_over = (1.0 / 12.0) * (q0 * np.sin(q0 * x0_sites)) ** 2
        c1_g = 1.0 + eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        c2_g = 1.0 - eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        w1 = norm_c * np.exp(-0.5 * (c1_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        w2 = norm_c * np.exp(-0.5 * (c2_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        deg = 6.0 * w_nn + 2.0 * w1 + 2.0 * w2
        inv_s = 1.0 / np.sqrt(deg)
        sk0 = (2.0 / (ell5 * ell5)) * inv_s[:, None] * inv_s[None, :]
        s_diag = (2.0 / (ell5 * ell5)) / deg
        a1 = -0.25 * hp_x0 * np.exp(+0.5 * h_x0)
        b2 = +0.25 * hp_x0 * np.exp(-0.5 * h_x0)
        u1 = np.exp(-0.5 * h_x0) * (c1_g - 0.5 * (eps * eps) * var_over)
        u2 = np.exp(+0.5 * h_x0) * (c2_g - 0.5 * (eps * eps) * var_over)
        W0_m = np.zeros((4, 4), dtype=np.float64)
        K0_m = np.zeros((4, 4), dtype=np.complex128)
        for j in range(4):
            for sgn in [-1, 1]:
                i = (j + sgn) % 4
                W0_m[i, j] += w_nn
                K0_m[i, j] += 0.5j * w_nn * float(sgn)
        W0_n = inv_s[:, None] * W0_m * inv_s[None, :]
        K0_n = sk0 * K0_m
        fb_tot, ff_tot, hg_max, flat_diff = 0.0, 0.0, 0.0, 0.0
        for idx_k, kp in enumerate(k_perp):
            w_diag = 2.0 * (w1 * math.cos(kp[0]) + w2 * math.cos(kp[1]) + w_nn * math.cos(kp[2]) + w_nn * math.cos(kp[3]))
            Lap_b = (2.0 / (ell5 * ell5)) * (np.eye(4) - (W0_n + np.diag(w_diag / deg)))
            om0_diag = 2.0 * (w1 * np.cos(a1) * math.cos(kp[0]) + w2 * np.cos(b2) * math.cos(kp[1]) + w_nn * math.cos(kp[2]) + w_nn * math.cos(kp[3]))
            om1_diag = -2.0j * w1 * np.sin(a1) * math.sin(kp[0])
            om2_diag = -2.0j * w2 * np.sin(b2) * math.sin(kp[1])
            W_Om_n = (
                np.kron(_I4, W0_n + np.diag(om0_diag / deg))
                + np.kron(G10_5, np.diag(om1_diag / deg))
                + np.kron(G20_5, np.diag(om2_diag / deg))
            )
            Lap_sp = (2.0 / (ell5 * ell5)) * (np.eye(16, dtype=np.complex128) - W_Om_n)
            D_k = (
                np.kron(GAM5[0], K0_n)
                + np.kron(GAM5[1], np.diag(s_diag * w1 * u1 * np.cos(a1) * math.sin(kp[0])))
                + np.kron(GAM5[2], np.diag(s_diag * w2 * u2 * np.cos(b2) * math.sin(kp[1])))
                + np.kron(GAM5[3], np.diag(s_diag * w_nn * math.sin(kp[2])))
                + np.kron(GAM5[4], np.diag(s_diag * w_nn * math.sin(kp[3])))
            )
            MW_b = D_k + 1.0j * (0.5 * r_W * ell5) * Lap_sp
            if eps == 0.0:
                flat_diff = max(
                    flat_diff,
                    float(np.max(np.abs(Lap_b - laps0[idx_k]))),
                    float(np.max(np.abs(MW_b - mws0[idx_k]))),
                )
            hg_max = max(hg_max, float(np.max(np.abs(Lap_sp - Lap_sp.conj().T))), float(np.max(np.abs(D_k - D_k.conj().T))))
            fb_tot += 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lap_b), 0.0) + m0 * m0))) / Vol5
            ff_tot += -0.5 * _logdet_dirac_hpd(MW_b, m0 * m0) / Vol5
        return fb_tot, ff_tot, hg_max, flat_diff

    h5 = 5e-3
    bg0, fg0, hg0, flat_cub_diff = _gam_cub_grav(0.0, 0.0)
    bgp0, fgp0, hgp0, _ = _gam_cub_grav(0.0, +h5)
    bgm0, fgm0, hgm0, _ = _gam_cub_grav(0.0, -h5)
    bgp1, fgp1, hgp1, _ = _gam_cub_grav(q1, +h5)
    bgm1, fgm1, hgm1, _ = _gam_cub_grav(q1, -h5)
    bgp2, fgp2, hgp2, _ = _gam_cub_grav(q2, +h5)
    bgm2, fgm2, hgm2, _ = _gam_cub_grav(q2, -h5)

    sh_sc = (bgp0 - 2.0 * bg0 + bgm0) / (h5 * h5)
    sh_di = (fgp0 - 2.0 * fg0 + fgm0) / (h5 * h5)
    sh_tot = sh_sc + sh_di
    t1_sc = (bgp1 - 2.0 * bg0 + bgm1) / (h5 * h5)
    t1_di = (fgp1 - 2.0 * fg0 + fgm1) / (h5 * h5)
    t1_tot = t1_sc + t1_di
    t2_sc = (bgp2 - 2.0 * bg0 + bgm2) / (h5 * h5)
    t2_di = (fgp2 - 2.0 * fg0 + fgm2) / (h5 * h5)
    t2_tot = t2_sc + t2_di

    cw_info = _certify_finite_graph_cw(evB0, evF0, Vol5, m0, yB, yF)
    return {
        "name": "Kill_5D_Hypercubic_Crystal_NN",
        "control_type": "physical_lattice_control",
        "params": {
            "N": N,
            "L5": L5,
            "ell5": ell5,
            "m0": m0,
            "r_W": r_W,
            "xi_spin": 1.0,
            "yB": yB,
            "yF": yF,
            "graph_mode": "hypercubic_4_5_nn",
            "exact_path": True,
            "n_ensemble": 1,
        },
        "bloch_vs_realspace_scalar_err": bloch_vs_real_err,
        "flat_operator_equality": {"max_diff": float(flat_cub_diff)},
        "em": {
            "n_ensemble": 1,
            "min_vertex_degree_w": float(10.0 * w_nn),
            "gauge_mat_B_max_err": float(g_err_B),
            "gauge_mat_F_max_err": float(g_err_F),
            "herm_max_err": float(h_j_max),
            "ward_long_B_max": float(abs(piB_L)),
            "ward_long_F_max": float(abs(piF_L)),
            "ward_long_max": float(max(abs(piB_L), abs(piF_L))),
            "Z_EM_2CSc_mean": float(ZB),
            "Z_EM_2CSc_se": 0.0,
            "Z_EM_1Di_mean": float(ZF),
            "Z_EM_1Di_se": 0.0,
            "Z_EM_tot_mean": float(ZB + ZF),
            "Z_EM_tot_se": 0.0,
            "all_seeds_Z_EM_pos": bool(ZB > 0.0 and ZF > 0.0),
            "para_pair_count_total": int(pair_count),
            "para_pair_count_note": "intra-sector active pairs in 256 Bloch blocks (off-sector J1 matrix elements vanish identically)",
            "para_neg_count_total": int(neg_cnt),
            "para_min_wt": float(min_wt),
        },
        "gravity": {
            "n_ensemble": 1,
            "q1": float(q1),
            "q2": float(q2),
            "grav_herm_max_err": float(max(hg0, hgp0, hgm0, hgp1, hgm1, hgp2, hgm2)),
            "spin5_intertwine_err_eps1e2": float(_spin5_link_intertwining_error(1.0)),
            "pi_shear_q0_2CSc_mean": float(sh_sc),
            "pi_shear_q0_1Di_mean": float(sh_di),
            "pi_shear_q0_tot_mean": float(sh_tot),
            "pi_shear_q0_tot_se": 0.0,
            "pi_tt_q1_2CSc_mean": float(t1_sc),
            "pi_tt_q1_2CSc_se": 0.0,
            "pi_tt_q1_1Di_mean": float(t1_di),
            "pi_tt_q1_1Di_se": 0.0,
            "pi_tt_q1_tot_mean": float(t1_tot),
            "pi_tt_q1_tot_se": 0.0,
            "M53_q1_2CSc_mean": float(4.0 * t1_sc / (q1 * q1)),
            "M53_q1_1Di_mean": float(4.0 * t1_di / (q1 * q1)),
            "M53_q1_tot_mean": float(4.0 * t1_tot / (q1 * q1)),
            "M53_q1_tot_se": 0.0,
            "pi_tt_q2_2CSc_mean": float(t2_sc),
            "pi_tt_q2_2CSc_se": 0.0,
            "pi_tt_q2_1Di_mean": float(t2_di),
            "pi_tt_q2_1Di_se": 0.0,
            "pi_tt_q2_tot_mean": float(t2_tot),
            "pi_tt_q2_tot_se": 0.0,
            "M53_q2_2CSc_mean": float(4.0 * t2_sc / (q2 * q2)),
            "M53_q2_1Di_mean": float(4.0 * t2_di / (q2 * q2)),
            "M53_q2_tot_mean": float(4.0 * t2_tot / (q2 * q2)),
            "M53_q2_tot_se": 0.0,
            "pi_q2_over_q1_ratio": float(t2_tot / t1_tot) if abs(t1_tot) > 1e-12 else float("nan"),
        },
        "cw": {
            "n_ensemble": 1,
            "tuning_policy": "c2,c4 tuned on 4^5 crystal spectrum for exact V(0)=V(xb)=0 degeneracy",
            "c4_mean": cw_info["c4"],
            "c4_se": 0.0,
            "Vpp_sigma_0_mean": cw_info["Vpp_sigma_0"],
            "Vpp_sigma_0_se": 0.0,
            "Vpp_sigma_xb_mean": cw_info["Vpp_sigma_xb"],
            "Vpp_sigma_xb_se": 0.0,
            "cert_min_margin_across_ens": cw_info["cert_interval_min_margin"],
            "certified_seed_count": int(1 if cw_info["cw_certified"] else 0),
            "cw_certified_all_seeds": bool(cw_info["cw_certified"]),
            "seed0_detail": cw_info,
        },
    }


def run_p50b_numerics() -> dict[str, Any]:
    bvp_check = _check_geodesic_bvp_and_spin_transport()
    conv_2d = _run_2d_maxwell_convergence_ladder()
    curved_s2 = _run_2d_curved_s2_benchmark()
    spin3_3d = _run_3d_spin3_multiplet_benchmark()
    shear_5d_high = _run_5d_shear_high_n_benchmark()

    # Unified 5D single-operator suite (N = 192, 4N = 768 Dirac, L5 = 4.0, ell5 = 0.60, q1*ell5 = 0.94 < 1, m0 = 0.7, r_W = 0.70, 6 seeds across ALL 4 gates)
    N5 = 192
    L5 = 4.0
    ell5 = 0.60
    m0 = 0.7
    r_W_base = 0.70
    n_ens = 6
    pts_5d_ens = [_det_uniform_points(f"p50_5d_ens_s{s}", N5, 5, L5) for s in range(n_ens)]
    proper_ctxs = [_RGG5DContext(pts, L5, ell5, "proper_dist") for pts in pts_5d_ens]

    glass_ctxs: list[_RGG5DContext] = []
    glass_min_deg = N5
    for pts in pts_5d_ens:
        dx = _min_image(pts[:, None, :] - pts[None, :, :], L5)
        d = np.sqrt(np.sum(dx * dx, axis=-1))
        msk = (d > 0.0) & (d < 1.65)
        glass_min_deg = min(glass_min_deg, int(np.min(np.sum(msk, axis=1))))
        glass_ctxs.append(_RGG5DContext(pts, L5, ell5, "fixed_edge", msk))

    viable = _evaluate_5d_rgg_model_all_seeds(
        "Viable_5D_ProperDist_Spin5_RGG", "viable_finite_graph", proper_ctxs, m0, r_W_base, 1.0, 2.0, 1.0, exact_path=True
    )
    ctrl_u1 = _evaluate_5d_rgg_model_all_seeds(
        "Kill_5D_NaiveMidpoint_BrokenU1", "physical_control", proper_ctxs, m0, r_W_base, 1.0, 2.0, 1.0, exact_path=False
    )
    ctrl_cub = _evaluate_5d_crystal_model(L5, ell5, m0, r_W_base, 2.0, 1.0)
    ctrl_glass = _evaluate_5d_rgg_model_all_seeds(
        "Kill_5D_FixedEdge_Quenched_Glass", "physical_control", glass_ctxs, m0, r_W_base, 1.0, 2.0, 1.0, exact_path=True
    )
    ctrl_glass["min_edge_degree_across_ens"] = int(glass_min_deg)
    ctrl_nospin = _evaluate_5d_rgg_model_all_seeds(
        "Kill_5D_NoSpinConnection_xi0", "physical_control", proper_ctxs, m0, r_W_base, 0.0, 2.0, 1.0, exact_path=True
    )
    ctrl_rw0 = _evaluate_5d_rgg_model_all_seeds(
        "Kill_5D_ZeroWilson_rW0", "physical_control", proper_ctxs, m0, 0.0, 1.0, 2.0, 1.0, exact_path=True
    )
    ctrl_yuk = _evaluate_5d_rgg_model_all_seeds(
        "Kill_5D_WrongYukawa_yB_lt_yF", "physical_control", proper_ctxs, m0, r_W_base, 1.0, 0.5, 1.0, exact_path=True
    )

    models = [viable, ctrl_u1, ctrl_cub, ctrl_glass, ctrl_nospin, ctrl_rw0, ctrl_yuk]
    return {
        "geodesic_bvp_and_spin_check": bvp_check,
        "convergence_2d_maxwell": conv_2d,
        "curved_2d_s2_benchmark": curved_s2,
        "spin3_3d_multiplet_benchmark": spin3_3d,
        "shear_5d_high_n_benchmark": shear_5d_high,
        "models_5d": {m["name"]: m for m in models},
        "model_order": [m["name"] for m in models],
    }


# ==============================================================================
# P50C: UNIFORM 4-GATE DERIVED 7-ROW VERDICT MATRIX
# ==============================================================================
def derive_p50c_matrix(p50a: dict[str, Any], p50b: dict[str, Any]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    for name in p50b["model_order"]:
        m = p50b["models_5d"][name]
        em = m["em"]
        gr = m["gravity"]
        cw = m["cw"]
        eq_ok = m["flat_operator_equality"]["max_diff"] < TOL_FLAT_MATCH

        # G1: Independent A+d(alpha) matrix-entry U(1) covariance, exact Ward, positive Z_EM on all seeds, 0 negative paramagnetic weights
        g1 = bool(
            eq_ok
            and em["gauge_mat_B_max_err"] < TOL_GAUGE_MAT
            and em["gauge_mat_F_max_err"] < TOL_GAUGE_MAT
            and em["herm_max_err"] < TOL_HERM
            and em["ward_long_max"] < TOL_U1_WARD
            and em["Z_EM_tot_mean"] > 0.0
            and em["Z_EM_2CSc_mean"] > 0.0
            and em["Z_EM_1Di_mean"] > 0.0
            and em["all_seeds_Z_EM_pos"]
            and em["para_neg_count_total"] == 0
        )

        # G2: Static shear invariance (zero bulk graviton mass: |Pi_shear(0)| < TOL_SHEAR_ABS and within 3 SE of zero)
        sh_abs = abs(gr["pi_shear_q0_tot_mean"])
        sh_se = gr["pi_shear_q0_tot_se"]
        g2 = bool(eq_ok and sh_abs < TOL_SHEAR_ABS and (sh_abs < TOL_SHEAR_SIGMA * max(sh_se, 1e-4)))

        # G3: 5D frame-covariant positive 2-mode TT stiffness (Hermiticity, Spin(5) intertwining, positive q1 & q2 M5^3 with both species > 0, sub-quartic scaling)
        g3 = bool(
            eq_ok
            and gr["grav_herm_max_err"] < TOL_HERM
            and gr["spin5_intertwine_err_eps1e2"] < TOL_INTERTWINE_EPS1E2
            and gr["M53_q1_tot_mean"] > 5.0 * max(gr["M53_q1_tot_se"], 1e-5)
            and gr["M53_q2_tot_mean"] > 10.0 * max(gr["M53_q2_tot_se"], 1e-5)
            and gr["pi_tt_q1_2CSc_mean"] > 0.0
            and gr["pi_tt_q1_1Di_mean"] > 0.0
            and gr["pi_tt_q2_2CSc_mean"] > 0.0
            and gr["pi_tt_q2_1Di_mean"] > 0.0
            and 0.0 < gr["pi_q2_over_q1_ratio"] < MAX_Q2_OVER_Q1_RATIO
        )

        # G4: Certified finite-graph equal-DOF 5D CW triple well across all ensemble realizations
        g4 = bool(eq_ok and cw["cw_certified_all_seeds"])

        all_pass = g1 and g2 and g3 and g4
        verdict = "VIABLE_FINITE_GRAPH" if all_pass else "KILLED_SCOPED"
        rows.append(
            {
                "candidate": name,
                "control_type": m["control_type"],
                "verdict": verdict,
                "G1_U1_cov_ward_ZEM_para_pos": g1,
                "G2_static_shear_invariance": g2,
                "G3_5D_Spin5_2mode_TT_stiffness": g3,
                "G4_5D_finite_graph_CW_certified": g4,
            }
        )

    by_name = {r["candidate"]: r for r in rows}
    viable_pass = by_name["Viable_5D_ProperDist_Spin5_RGG"]["verdict"] == "VIABLE_FINITE_GRAPH"
    controls_killed = all(r["verdict"] == "KILLED_SCOPED" for r in rows if r["control_type"] != "viable_finite_graph")
    gate_keys = [
        "G1_U1_cov_ward_ZEM_para_pos",
        "G2_static_shear_invariance",
        "G3_5D_Spin5_2mode_TT_stiffness",
        "G4_5D_finite_graph_CW_certified",
    ]
    each_gate_falsified = all(
        any((not r[gk]) for r in rows if r["control_type"] != "viable_finite_graph") for gk in gate_keys
    )
    return {
        "rows": rows,
        "viable_passed": bool(viable_pass),
        "controls_all_killed": bool(controls_killed),
        "each_gate_falsified": bool(each_gate_falsified),
    }


def format_stdout(payload: dict[str, Any]) -> str:
    p50a = payload["modules"]["P50A"]
    p50b = payload["modules"]["P50B"]
    p50c = payload["modules"]["P50C"]
    bvp = p50b["geodesic_bvp_and_spin_check"]
    c2d = p50b["convergence_2d_maxwell"]
    s2 = p50b["curved_2d_s2_benchmark"]
    s2_no = s2["modes"]["normalized"]
    s2_un = s2["modes"]["unnormalized"]
    s3 = p50b["spin3_3d_multiplet_benchmark"]
    sh5 = p50b["shear_5d_high_n_benchmark"]
    v5 = p50b["models_5d"]["Viable_5D_ProperDist_Spin5_RGG"]
    c_u1 = p50b["models_5d"]["Kill_5D_NaiveMidpoint_BrokenU1"]
    c_cub = p50b["models_5d"]["Kill_5D_Hypercubic_Crystal_NN"]
    c_gl = p50b["models_5d"]["Kill_5D_FixedEdge_Quenched_Glass"]
    c_ns = p50b["models_5d"]["Kill_5D_NoSpinConnection_xi0"]
    c_rw = p50b["models_5d"]["Kill_5D_ZeroWilson_rW0"]

    c2d_ns = [r["N"] for r in c2d["ladder"]]
    c2d_neg_total = sum(r["neg_para_weight_count"] for r in c2d["ladder"])
    v5_N = v5["params"]["N"]
    v5_ens = v5["params"]["n_ensemble"]

    lines = [
        "=" * 78,
        "PROBE 50 (STAGE B v2): SINGLE-OPERATOR FINITE REAL-SPACE GRAIN GRAPHS",
        "=" * 78,
        f"Schema Version : {payload['schema_version']}",
        f"SymPy Proofs   : {sum(p50a['proofs'].values())}/{len(p50a['proofs'])} PASS (TT Ricci={p50a['tt_ricci_scalar']})",
        (
            f"Geod BVP+Spin  : conv={bvp['bvp_converged']}, d2_c2_err={bvp['d2_c2_rel_err']:.2e}, "
            f"th1_c2_err={bvp['theta1_c2_rel_err']:.2e}, u0_c2_err={bvp['u0_c2_rel_err']:.2e}, "
            f"intertwine(xi=1/0)={bvp['intertwine_err_xi1']:.1e}/{bvp['intertwine_err_xi0']:.1e}"
        ),
        (
            f"2D EM a->0     : Z_cont={c2d['Z_EM_continuum_ref']:.6f}; N={c2d_ns[0]}..{c2d_ns[-1]} rel_err="
            + " -> ".join(f"{100.0 * r['rel_err_vs_cont']:.1f}%" for r in c2d["ladder"])
            + f" (neg_para={c2d_neg_total}, ward<={max(r['max_ward_long'] for r in c2d['ladder']):.1e})"
        ),
        (
            f"2D Curved S^2  : norm M_ind={s2_no['M_ind_mean_across_radii']:+.5f} (min_z={s2_no['min_z_score']:+.1f}); "
            f"unnorm M_ind={s2_un['M_ind_mean_across_radii']:+.4f} vs pred={s2['M_ind_analytical_uv_pred_unnorm']:+.4f} "
            f"(min_z={s2_un['min_z_score']:+.1f})"
        ),
        (
            f"3D Spin(3) TT  : RGG M3(q1)={s3['rgg_3d_spin3']['q1']['M3_tot_mean']:+.4f}+-{s3['rgg_3d_spin3']['q1']['M3_tot_se']:.4f}, "
            f"M3(q2)={s3['rgg_3d_spin3']['q2']['M3_tot_mean']:+.4f}+-{s3['rgg_3d_spin3']['q2']['M3_tot_se']:.4f} "
            f"(q2/q1={s3['pi_q2_over_q1_rgg']:.2f}) | Cont TW M3(q1/q2)={s3['continuum_3d_twisted_wilson']['q1']['M3_tot']:+.4f}/"
            f"{s3['continuum_3d_twisted_wilson']['q2']['M3_tot']:+.4f} (q2/q1={s3['pi_q2_over_q1_cont']:.2f})"
        ),
        (
            f"5D Shear N={sh5['N_rgg']:<3d} : ProperDist={sh5['mu_5d_proper_dist_mean']:+.2e}+-{sh5['mu_5d_proper_dist_se']:.1e} "
            f"vs Casimir={sh5['continuum_5d_torus_casimir_1RSc']:+.2e} ({sh5['z_proper_dist_vs_casimir']:.1f} sigma) | "
            f"Crystal(N={sh5['N_crystal']})={sh5['mu_5d_crystal_nn']:+.3e} ({sh5['excess_suppression_vs_crystal']:.0f}x) & "
            f"FixedEdge={sh5['mu_5d_fixed_edge_mean']:+.3e} ({sh5['excess_suppression_vs_fixed_edge']:.0f}x)"
        ),
        "",
        f"--- UNIFIED 5D SINGLE-OPERATOR MULTIPLET (N={v5_N}, 4N={4 * v5_N} DIRAC, {v5_ens} SEEDS ALL 4 GATES) ---",
        f"  Flat Op Match: max|H_EM(0) - H_Grav(0)|={v5['flat_operator_equality']['max_diff']:.1e} (Crystal Bloch vs real={c_cub['bloch_vs_realspace_scalar_err']:.1e})",
        (
            f"  U(1) & Para  : gauge_mat_err=({v5['em']['gauge_mat_B_max_err']:.1e}, {v5['em']['gauge_mat_F_max_err']:.1e}) "
            f"[midpoint=({c_u1['em']['gauge_mat_B_max_err']:.2e}, {c_u1['em']['gauge_mat_F_max_err']:.2e})], "
            f"ward_L={v5['em']['ward_long_max']:.1e} [midpoint={c_u1['em']['ward_long_max']:.2e}], "
            f"Z_EM={v5['em']['Z_EM_tot_mean']:.4e}+-{v5['em']['Z_EM_tot_se']:.1e} "
            f"(2CSc={v5['em']['Z_EM_2CSc_mean']:.3e}, 1Di={v5['em']['Z_EM_1Di_mean']:.3e}), "
            f"neg_para={v5['em']['para_neg_count_total']}/{v5['em']['para_pair_count_total']}"
        ),
        (
            f"  5D Gravity   : Pi_shear(0)={v5['gravity']['pi_shear_q0_tot_mean']:+.2e}+-{v5['gravity']['pi_shear_q0_tot_se']:.1e} "
            f"[Crystal={c_cub['gravity']['pi_shear_q0_tot_mean']:+.3e}, Glass={c_gl['gravity']['pi_shear_q0_tot_mean']:+.3e}] | "
            f"M5^3(q1)={v5['gravity']['M53_q1_tot_mean']:+.5f}+-{v5['gravity']['M53_q1_tot_se']:.5f} "
            f"(2CSc={v5['gravity']['M53_q1_2CSc_mean']:+.4f}, 1Di={v5['gravity']['M53_q1_1Di_mean']:+.4f}), "
            f"M5^3(q2)={v5['gravity']['M53_q2_tot_mean']:+.5f}+-{v5['gravity']['M53_q2_tot_se']:.5f} "
            f"(q2/q1={v5['gravity']['pi_q2_over_q1_ratio']:.2f}) | "
            f"intertwine(xi=1/0)={v5['gravity']['spin5_intertwine_err_eps1e2']:.1e}/{c_ns['gravity']['spin5_intertwine_err_eps1e2']:.1e}"
        ),
        (
            f"  5D Graph CW  : c4={v5['cw']['c4_mean']:+.4e}+-{v5['cw']['c4_se']:.1e}, "
            f"Vpp(0)={v5['cw']['Vpp_sigma_0_mean']:+.4e}, Vpp(sb)={v5['cw']['Vpp_sigma_xb_mean']:+.4e}, "
            f"cert={v5['cw']['certified_seed_count']}/{v5['cw']['n_ensemble']} "
            f"(min_margin={v5['cw']['cert_min_margin_across_ens']:.2e}; r_W=0 c4={c_rw['cw']['c4_mean']:+.3e})"
        ),
        "",
        "--- P50C DERIVED 7-ROW VERDICT MATRIX (UNIFORM 4-GATE SINGLE-OPERATOR SCHEMA) ---",
    ]
    for r in p50c["rows"]:
        lines.append(
            f"  [{r['verdict']:19s}] {r['candidate']:35s} | "
            f"G1={int(r['G1_U1_cov_ward_ZEM_para_pos'])} G2={int(r['G2_static_shear_invariance'])} "
            f"G3={int(r['G3_5D_Spin5_2mode_TT_stiffness'])} G4={int(r['G4_5D_finite_graph_CW_certified'])}"
        )
    lines.extend([
        "",
        f"Overall RUN_VALID: {payload['run_valid']}",
        f"Payload SHA-256  : {payload['payload_sha256']}",
    ])
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    p50a = run_p50a_sympy_proofs()
    p50b = run_p50b_numerics()
    p50c = derive_p50c_matrix(p50a, p50b)

    m5 = p50b["models_5d"]
    v5 = m5["Viable_5D_ProperDist_Spin5_RGG"]
    run_valid = bool(
        p50a["all_passed"]
        and p50b["geodesic_bvp_and_spin_check"]["passed"]
        and p50b["convergence_2d_maxwell"]["passed"]
        and p50b["curved_2d_s2_benchmark"]["passed"]
        and p50b["spin3_3d_multiplet_benchmark"]["passed"]
        and p50b["shear_5d_high_n_benchmark"]["passed"]
        and all(m["flat_operator_equality"]["max_diff"] < TOL_FLAT_MATCH for m in m5.values())
        and m5["Kill_5D_Hypercubic_Crystal_NN"]["bloch_vs_realspace_scalar_err"] < 1e-13
        and m5["Kill_5D_FixedEdge_Quenched_Glass"]["min_edge_degree_across_ens"] >= 1
        and v5["em"]["chol_vs_svd_logdet_err"] < 1e-11
        and m5["Kill_5D_NaiveMidpoint_BrokenU1"]["em"]["gauge_mat_B_max_err"] > 1e-3
        and m5["Kill_5D_NaiveMidpoint_BrokenU1"]["em"]["ward_long_max"] > 1e-5
        and abs(m5["Kill_5D_Hypercubic_Crystal_NN"]["gravity"]["pi_shear_q0_tot_mean"]) > TOL_SHEAR_ABS
        and abs(m5["Kill_5D_FixedEdge_Quenched_Glass"]["gravity"]["pi_shear_q0_tot_mean"]) > TOL_SHEAR_ABS
        and m5["Kill_5D_NoSpinConnection_xi0"]["gravity"]["spin5_intertwine_err_eps1e2"] > 1e-3
        and m5["Kill_5D_ZeroWilson_rW0"]["cw"]["c4_mean"] < 0.0
        and m5["Kill_5D_WrongYukawa_yB_lt_yF"]["cw"]["c4_mean"] < 0.0
        and p50c["viable_passed"]
        and p50c["controls_all_killed"]
        and p50c["each_gate_falsified"]
    )

    core_payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_valid": run_valid,
        "script_sha256": _sha256_file(pathlib.Path(__file__)),
        "modules": {"P50A": p50a, "P50B": p50b, "P50C": p50c},
    }
    payload_sha256 = _sha256_bytes(_canonical_json_bytes(core_payload))
    full_payload = dict(core_payload)
    full_payload["runtime_s"] = round(time.perf_counter() - t0, 4)
    full_payload["payload_sha256"] = payload_sha256

    out_text = format_stdout(full_payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    tmp_json = JSON_OUT.with_name(f"{JSON_OUT.name}.tmp.{pid}")
    tmp_txt = STDOUT_OUT.with_name(f"{STDOUT_OUT.name}.tmp.{pid}")
    json_bytes = (json.dumps(full_payload, indent=2, sort_keys=False, allow_nan=False) + "\n").encode("utf-8")
    txt_bytes = out_text.encode("utf-8")
    tmp_json.write_bytes(json_bytes)
    tmp_txt.write_bytes(txt_bytes)
    os.replace(tmp_json, JSON_OUT)
    os.replace(tmp_txt, STDOUT_OUT)
    sys.stdout.write(out_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
