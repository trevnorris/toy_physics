#!/usr/bin/env python3
"""
Probe 51 (Stage E06-1 -- probe51_v4): Live 5D Warped Thick-Brane Gravity,
Confined 5D Born-Infeld Electrodynamics, Nonlinear Strong-Field Compact Body
Backreaction, and Relativistic 5D Metric-Throat Comparison.

Evaluates static single-body linear, 2D confined-EM, 2D nonlinear conformal
Einstein-DeTurck, and constant-radius 5D throat preparations anchored to
committed Stage C v4d (commit 34084ab5a). Scope: static single-body equilibria,
analytical identities, and controlled falsification checks; dynamical two-body
0PN free fall (E06-2), dynamical perturbation stability, full 2D gravitational
B07 shear matching, and converged total nonlinear slab-binding mass remain open.

Modules:
  P51A -- 7 symbolic & high-precision jet verification modules (T1-T7):
    (T1) Exact 5D thick-brane static perturbation decoupling in longitudinal
         gauge, exact linearized contracted Bianchi identity establishing BOTH
         conserved 5D source closures (Closure A normal tension p_w with J_sig=0;
         Closure B scalar-coupled confinement J_sig = -A' rho / sig0' with p_w=0),
         Giovannini gauge-invariant SL reduction, and AdS_5 exterior Bessels;
    (T2) Direct SymPy BesselK derivation of thin-brane UV (gamma=1/2), IR
         (gamma=1), and Garriga-Tanaka 3D Fourier coefficients (+2/3, +1/3)
         with verified Abel-regulated log signs, plus longitudinal-gauge
         thick-brane frozen-slab (dsig=0) algebraic compatibility obstruction;
    (T3) Exact 2D (r, w) separation of the 5D confined magnetic dipole PDE,
         4D 1/r^3 dipole scaling, equatorial Maxwell stress-anisotropy sign
         (T^th_th - T^r_r = -Wg e^{-4A} (d_r psiM / r)^2 < 0), and S^2
         angular integral (+8 pi / 3) Wg e^{-4A} m^2 / r^4;
    (T4) Symbolic diagonal elliptic principal symbol for arbitrary
         (a0, a, b, c, d, f, r), 38-digit prescribed off-shell jet check for
         all 8 nonzero-kap5 Weyl-frame K(sig)+U_E(sig)+Stage-A V(sig)+
         variational-BI equations, and radial-component off-shell covariant
         stress divergence identity at nonzero variational eps_reg;
    (T5) Purely electric 5D Born-Infeld determinant with f != 0, metric/scalar/
         gauge variations, and subcritical 5D radial NEC;
    (T6) Conditional integrated 5D metric-throat flare-out obstruction (explicitly
         scoping coordinate regularity, vanishing bulk boundary flux, positive
         lapse, weighted flare-out, and NEC applicability) + 4D Morris-Thorne limit;
    (T7) Nonlinear Komar mass M_K = R^2 e^{a-b} a' = M_MS = M in both areal and
         isotropic Schwarzschild gauges, asymptotic weak-field PPN ratio
         gamma_inv, and localized vs uniform-B0 EM stress-anisotropy scaling.
  P51B -- Live multi-decade linear (Closures A & B + 560 vs 1120 Filon
          refinement across all 5 Arch2 decades and both closures + direct GT
          cPhi/cPsi gates + 18-point 50-digit mpmath benchmark covering all live
          production Bessel endpoints), 2D confined EM on BOTH Stage-A and
          Arch2 H=8 independently (+ matched Z4=1 control with identical outer
          BC + live 2D PDE-solved uniform-B0 control with Stage-C B07 nonlinear
          BI stress + symmetric Stage-A & Arch2 grid/floor/fixed-spacing-domain
          refinements + zero-floor large-y regularized-beta transition across
          I_beta in [0.24, 0.9999]), 4th-order conformal infinite-AdS_5 2D
          nonlinear Einstein-DeTurck (6-pt outer d2, untruncated complex-step
          colored Jacobian, fixed-physical-radius 6th-order z=0 extrapolation at
          R=30, 60, 80, 110, spline-clipped fixed-ball delta_E_sigma at r=20,80,
          3-grid 24/32/48 convergence on BOTH neutral AND charged Weyl BI,
          strong-field neutral refinement through c=0.28, AdS_5 logarithmic-
          running photon regulator sensitivity including core and global
          max(E/b), and converged same-grid 32x32 near-critical BI controls at
          BOTH eps_em_reg = 1e-8 and 1e-9), raw-FD Christoffel constant-radius
          throat NEC quadrature, and 6 independently solved must-fail controls.
  P51C -- Fail-closed recursive typed schema, semantic parameter, defining-
          identity, and cross-record integrity validator
          (validate_evidence_integrity), separate outer envelope & digest
          validator (validate_payload_envelope), honest 10-row 6-gate verdict
          matrix across all supporting resolutions, and fresh-recomputing
          format_stdout.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import multiprocessing
import os
import pathlib
import platform
import re
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import mpmath as mp
import numpy as np
import scipy
from scipy import sparse
from scipy.integrate import solve_bvp
from scipy.interpolate import make_interp_spline
from scipy.sparse.linalg import splu, spsolve
from scipy.special import betainc, erf, erfc, kve
import sympy as sp

SCHEMA_VERSION = "probe51_v4"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
STAGE_C_JSON = RESULTS_DIR / "step4_unified_5d_mathematica_formalization_results.json"
EXPECTED_STAGE_C_FILE_SHA256 = "d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f"
EXPECTED_STAGE_C_PAYLOAD_SHA256 = "5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c"
# Immutable reference scalars from committed Stage C v4d (commit 34084ab5a)
STAGE_C_REF_VALUES: dict[str, float] = {
    "stageA_kap5": 0.0010220330018118331,
    "stageA_kAds": 5.414287966707842e-06,
    "stageA_iTot": 184790.0416189989,
    "arch2_kap5": 0.00290025582359392,
    "arch2_alphaInd": 0.0004900287003149208,
    "arch2_kAds": 0.000244076655638766,
    "arch2_iTot": 4105.073121431476,
    "arch2_iGam": 8.380116340371933,
    "arch2_cPhi": 1.0391768840347302,
}
JSON_OUT = RESULTS_DIR / "probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json"
STDOUT_OUT = RESULTS_DIR / "probe_3d_stage3_e06_1_live_5d_slab_compact_body_stdout.txt"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _strip_runtime_and_workers(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _strip_runtime_and_workers(v) for k, v in obj.items() if k not in ("runtime_s", "n_workers_used")}
    if isinstance(obj, list):
        return [_strip_runtime_and_workers(x) for x in obj]
    return obj


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(_strip_runtime_and_workers(obj), sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _trapz_1d(y: np.ndarray, x: np.ndarray) -> float:
    return float(np.sum(0.5 * (y[:-1] + y[1:]) * (x[1:] - x[:-1])))


def _j_funcs(a: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    arr = np.asarray(a)
    a_c = arr if np.iscomplexobj(arr) else np.maximum(arr.astype(float), 0.0)
    sa = np.sqrt(a_c)
    ex = np.exp(-2.0 * sa)
    sp_pi = math.sqrt(math.pi)
    return sp_pi * ex, sp_pi * ex * (0.5 + sa), sp_pi * ex * (0.75 + 1.5 * sa + a_c)


def _i_half_vec(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    arr = np.maximum(np.asarray(x, dtype=float), 0.0)
    sx = np.sqrt(arr)
    ex = np.exp(-arr)
    i32 = 2.0 * (ex - math.sqrt(math.pi) * sx * erfc(sx))
    i52 = (2.0 / 3.0) * (ex - arr * i32)
    i72 = (2.0 / 5.0) * (ex - arr * i52)
    return i32, i52, i72


# ============================================================================
# SHARED 4TH-ORDER 1D GRID OPERATORS & CONFORMAL WARPED STAGE-A BACKGROUND
# ============================================================================
STAGEA_X0 = 0.25
STAGEA_YB = 2.0
STAGEA_YF = 1.0
STAGEA_XB = 0.4
STAGEA_SB = math.sqrt(STAGEA_XB)


def _stagea_v1_all(u: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    j32_b, j52_b, j72_b = _j_funcs(STAGEA_X0 + (STAGEA_YB**2) * u)
    j32_f, j52_f, j72_f = _j_funcs(STAGEA_X0 + (STAGEA_YF**2) * u)
    _, _, j72_0 = _j_funcs(np.array([STAGEA_X0]))
    v1 = -2.0 * (j72_b - j72_0[0]) + 2.0 * (j72_f - j72_0[0])
    dv1 = 2.0 * (STAGEA_YB**2) * j52_b - 2.0 * (STAGEA_YF**2) * j52_f
    d2v1 = -2.0 * (STAGEA_YB**4) * j32_b + 2.0 * (STAGEA_YF**4) * j32_f
    return v1, dv1, d2v1


_V1_XB, _DV1_XB, _ = _stagea_v1_all(np.array([STAGEA_XB]))
STAGEA_C4 = float((_V1_XB[0] - STAGEA_XB * _DV1_XB[0]) / (STAGEA_XB**2))
STAGEA_C2 = float((STAGEA_XB * _DV1_XB[0] - 2.0 * _V1_XB[0]) / STAGEA_XB)


def _stagea_u_all(s: np.ndarray, eps_bg: float, pref: float = 1.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    u = s * s
    v1, dv1, d2v1 = _stagea_v1_all(u)
    u_val = pref * (v1 + STAGEA_C2 * u + STAGEA_C4 * u * u) + pref * eps_bg * ((1.0 - u / STAGEA_XB) ** 2)
    du_du = pref * (dv1 + STAGEA_C2 + 2.0 * STAGEA_C4 * u) - pref * (2.0 * eps_bg / STAGEA_XB) * (1.0 - u / STAGEA_XB)
    d2u_du2 = pref * (d2v1 + 2.0 * STAGEA_C4) + pref * (2.0 * eps_bg / (STAGEA_XB**2))
    return u_val, 2.0 * s * du_du, 2.0 * du_du + 4.0 * u * d2u_du2


def build_grid_ops_w(n_half: int, l_dom: float) -> dict[str, Any]:
    w = np.linspace(0.0, l_dom, n_half)
    h = l_dom / (n_half - 1.0)
    d1_o = np.zeros((n_half, n_half))
    d2_o = np.zeros((n_half, n_half))
    d1_e = np.zeros((n_half, n_half))
    d2_e = np.zeros((n_half, n_half))
    for i in range(2, n_half - 2):
        d1_o[i, i - 2 : i + 3] = [1.0, -8.0, 0.0, 8.0, -1.0]
        d2_o[i, i - 2 : i + 3] = [-1.0, 16.0, -30.0, 16.0, -1.0]
        d1_e[i, i - 2 : i + 3] = [1.0, -8.0, 0.0, 8.0, -1.0]
        d2_e[i, i - 2 : i + 3] = [-1.0, 16.0, -30.0, 16.0, -1.0]
    d1_o[0, 1:3] = [16.0, -2.0]
    d1_o[1, 0:4] = [-8.0, -1.0, 8.0, -1.0]
    d2_o[1, 0:4] = [16.0, -29.0, 16.0, -1.0]
    d1_e[1, 0:4] = [-8.0, 1.0, 8.0, -1.0]
    d2_e[0, 0:3] = [-30.0, 32.0, -2.0]
    d2_e[1, 0:4] = [16.0, -31.0, 16.0, -1.0]
    for d1 in (d1_o, d1_e):
        d1[n_half - 2, n_half - 5 : n_half] = [-1.0, 6.0, -18.0, 10.0, 3.0]
        d1[n_half - 1, n_half - 5 : n_half] = [3.0, -16.0, 36.0, -48.0, 25.0]
    for d2 in (d2_o, d2_e):
        d2[n_half - 2, n_half - 6 : n_half] = [1.0, -6.0, 14.0, -4.0, -15.0, 10.0]
        d2[n_half - 1, n_half - 6 : n_half] = [-10.0, 61.0, -156.0, 214.0, -154.0, 45.0]
    d1_o /= 12.0 * h
    d2_o /= 12.0 * (h**2)
    d1_e /= 12.0 * h
    d2_e /= 12.0 * (h**2)

    cell = np.zeros((n_half, n_half))
    cell[1, 0:4] = np.array([9.0, 19.0, -5.0, 1.0]) * (h / 24.0)
    for i in range(1, n_half - 2):
        cell[i + 1, i - 1 : i + 3] = np.array([-1.0, 13.0, 13.0, -1.0]) * (h / 24.0)
    cell[n_half - 1, n_half - 4 : n_half] = np.array([1.0, -5.0, 19.0, 9.0]) * (h / 24.0)
    ci = np.cumsum(cell, axis=0)
    return {
        "w": w,
        "h": h,
        "n": n_half,
        "d1_o": d1_o,
        "d2_o": d2_o,
        "d1_e": d1_e,
        "d2_e": d2_e,
        "ci": ci,
        "iw": ci[-1],
    }


def _stagea_weyl_funcs(
    s: np.ndarray, kap5: float, lam5: float, eps_bg: float, alp_f: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact Stage-C A00 Weyl-frame functions (Z4, Z4', F, F', K, K', U_E, U_E') for Stage-A V(sig)."""
    u_s, du_s, _ = _stagea_u_all(s, eps_bg, pref=1.0)
    z4 = (1.0 - (s * s) / STAGEA_XB) ** 2
    dz4 = -4.0 * (s / STAGEA_XB) * (1.0 - (s * s) / STAGEA_XB)
    d2z4 = -4.0 / STAGEA_XB + 12.0 * (s * s) / (STAGEA_XB**2)
    f_s = 1.0 + alp_f * z4
    df_s = alp_f * dz4
    d2f_s = alp_f * d2z4
    inv_f = 1.0 / f_s
    r_f = df_s * inv_f
    dr_f = d2f_s * inv_f - r_f * r_f
    if alp_f == 0.0:
        k_s = np.ones_like(s)
        dk_s = np.zeros_like(s)
        ue = u_s + lam5
        due = du_s
    else:
        k_s = inv_f + (4.0 / (9.0 * kap5)) * (r_f**2)
        dk_s = -r_f * inv_f + (8.0 / (9.0 * kap5)) * r_f * dr_f
        fm53 = f_s ** (-5.0 / 3.0)
        v_j = u_s + lam5
        ue = v_j * fm53
        due = (du_s - (5.0 / 3.0) * v_j * r_f) * fm53
    return z4, dz4, f_s, df_s, k_s, dk_s, ue, due


def build_ops_1d_4th_cell_dir(n_pts: int, h: float, par0: float) -> tuple[np.ndarray, np.ndarray]:
    """Uniformly 4th-order cell-centered operators on [0, 1] with parity par0 at 0 and Dirichlet 0 at 1.

    Uses 5-point interior stencils and 5-point (d1) / 6-point (d2) one-sided outer stencils
    including the exact Dirichlet zero node at x = 1, giving O(h^4) accuracy at every cell.
    Maximum stencil column offset i - j lies in [-2, +4], so stride = 7 is collision-free.
    """
    d1 = np.zeros((n_pts, n_pts))
    d2 = np.zeros((n_pts, n_pts))
    c1 = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12.0 * h)
    c2 = np.array([-1.0, 16.0, -30.0, 16.0, -1.0]) / (12.0 * (h**2))
    for i in range(n_pts - 2):
        for off, w1, w2 in zip((-2, -1, 0, 1, 2), c1, c2):
            j = i + off
            sgn = 1.0
            if j < 0:
                j = -1 - j
                sgn = par0
            d1[i, j] += sgn * w1
            d2[i, j] += sgn * w2
    nodes5 = np.array([-3.5, -2.5, -1.5, -0.5, 0.0]) * h
    nodes6 = np.array([-4.5, -3.5, -2.5, -1.5, -0.5, 0.0]) * h
    for idx_rel, i in ((2, n_pts - 2), (3, n_pts - 1)):
        dx5 = nodes5 - nodes5[idx_rel]
        w1 = np.linalg.solve(np.vstack([dx5**p for p in range(5)]), np.array([0.0, 1.0, 0.0, 0.0, 0.0]))
        d1[i, n_pts - 4 : n_pts] = w1[:4]
        dx6 = nodes6 - nodes6[idx_rel + 1]
        w2 = np.linalg.solve(np.vstack([dx6**p for p in range(6)]), np.array([0.0, 0.0, 2.0, 0.0, 0.0, 0.0]))
        d2[i, n_pts - 5 : n_pts] = w2[:5]
    return d1, d2


# ============================================================================
# SHARED RAW-TENSOR 5D CONFORMAL EINSTEIN-DETURCK + WEYL SIGMA + Q-BALL + 5D BI
# ============================================================================
def eval_5d_conformal_bi(
    r_mat: np.ndarray,
    a0_bg: np.ndarray,
    a0z_bg: np.ndarray,
    a0zz_bg: np.ndarray,
    kap5: float,
    lam5: float,
    eps_bg: float,
    om: float,
    m_psi: float,
    lam4: float,
    lam6: float,
    m_ext: float,
    q_em: float,
    b_bi: float,
    alp_f: float,
    f_dict: dict[str, tuple[np.ndarray, ...]],
    c_gm: float = 1.0,
    use_em: bool = False,
    eps_em_reg: float = 1e-8,
    need_raw: bool = False,
) -> Any:
    a0, ar, az, arr, azz, arz = f_dict["a"]
    b0, br, bz, brr, bzz, brz = f_dict["b"]
    c0, cr, cz, crr, czz, crz = f_dict["c"]
    d0, dr, dz, drr, dzz, drz = f_dict["d"]
    f0, fr, fz, frr, fzz, frz = f_dict["f"]
    s0, sr, sz, srr, szz, srz = f_dict["sig"]
    p0, pr, pz, prr, pzz, prz = f_dict["psi"]
    dt = np.result_type(a0, b0, c0, d0, f0, s0, p0, float)
    if use_em:
        ael0, aelr, aelz, aelrr, aelzz, aelrz = f_dict["A0"]
        dt = np.result_type(dt, ael0)
    else:
        ael0 = aelr = aelz = aelrr = aelzz = aelrz = np.zeros_like(r_mat, dtype=dt)

    nr, nz = r_mat.shape
    e2a = np.exp(2.0 * a0_bg)
    if (
        np.max(np.abs(a0.real)) > 10.0
        or np.max(np.abs(b0.real)) > 10.0
        or np.max(np.abs(c0.real)) > 10.0
        or np.max(np.abs(d0.real)) > 10.0
    ):
        raise ValueError("Metric exponent overflow")
    ea = np.exp(2.0 * a0)
    eb = np.exp(2.0 * b0)
    ec = np.exp(2.0 * c0)
    ed = np.exp(2.0 * d0)
    det2 = eb * ed - f0 * f0
    if np.any(det2.real <= 1e-12):
        raise ValueError("Non-positive 2x2 metric determinant")

    g = np.zeros((5, 5, nr, nz), dtype=dt)
    gr = np.zeros((5, 5, nr, nz), dtype=dt)
    gz = np.zeros((5, 5, nr, nz), dtype=dt)
    grr = np.zeros((5, 5, nr, nz), dtype=dt)
    gzz = np.zeros((5, 5, nr, nz), dtype=dt)
    grz = np.zeros((5, 5, nr, nz), dtype=dt)

    def _fill_diag(idx: int, val: np.ndarray, vr: np.ndarray, vz: np.ndarray, vrr: np.ndarray, vzz: np.ndarray, vrz: np.ndarray, r_pow: int = 0) -> None:
        g[idx, idx] = val
        if r_pow == 0:
            gr[idx, idx] = val * vr
            gz[idx, idx] = val * vz
            grr[idx, idx] = val * (vrr + vr * vr)
            gzz[idx, idx] = val * (vzz + vz * vz)
            grz[idx, idx] = val * (vrz + vr * vz)
        else:
            gr[idx, idx] = val * (2.0 / r_mat + vr)
            gz[idx, idx] = val * vz
            grr[idx, idx] = val * (2.0 / (r_mat * r_mat) + 4.0 * vr / r_mat + vrr + vr * vr)
            gzz[idx, idx] = val * (vzz + vz * vz)
            grz[idx, idx] = val * (2.0 * vz / r_mat + vrz + vr * vz)

    _fill_diag(0, -e2a * ea, 2.0 * ar, 2.0 * (a0z_bg + az), 2.0 * arr, 2.0 * (a0zz_bg + azz), 2.0 * arz)
    _fill_diag(1, e2a * eb, 2.0 * br, 2.0 * (a0z_bg + bz), 2.0 * brr, 2.0 * (a0zz_bg + bzz), 2.0 * brz)
    _fill_diag(2, (r_mat * r_mat) * e2a * ec, 2.0 * cr, 2.0 * (a0z_bg + cz), 2.0 * crr, 2.0 * (a0zz_bg + czz), 2.0 * crz, r_pow=2)
    _fill_diag(3, (r_mat * r_mat) * e2a * ec, 2.0 * cr, 2.0 * (a0z_bg + cz), 2.0 * crr, 2.0 * (a0zz_bg + czz), 2.0 * crz, r_pow=2)
    _fill_diag(4, e2a * ed, 2.0 * dr, 2.0 * (a0z_bg + dz), 2.0 * drr, 2.0 * (a0zz_bg + dzz), 2.0 * drz)

    g14 = e2a * f0
    g14_r = e2a * fr
    g14_z = e2a * (2.0 * a0z_bg * f0 + fz)
    g14_rr = e2a * frr
    g14_zz = e2a * ((2.0 * a0zz_bg + 4.0 * a0z_bg * a0z_bg) * f0 + 4.0 * a0z_bg * fz + fzz)
    g14_rz = e2a * (2.0 * a0z_bg * fr + frz)
    for p_idx, q_idx in ((1, 4), (4, 1)):
        g[p_idx, q_idx] = g14
        gr[p_idx, q_idx] = g14_r
        gz[p_idx, q_idx] = g14_z
        grr[p_idx, q_idx] = g14_rr
        gzz[p_idx, q_idx] = g14_zz
        grz[p_idx, q_idx] = g14_rz

    ginv = np.zeros((5, 5, nr, nz), dtype=dt)
    ginv[0, 0] = 1.0 / g[0, 0]
    ginv[1, 1] = ed / (e2a * det2)
    ginv[2, 2] = 1.0 / g[2, 2]
    ginv[3, 3] = 1.0 / g[3, 3]
    ginv[4, 4] = eb / (e2a * det2)
    ginv[1, 4] = -f0 / (e2a * det2)
    ginv[4, 1] = ginv[1, 4]
    ginv_r = -np.einsum("abij,bcij,cdij->adij", ginv, gr, ginv)
    ginv_z = -np.einsum("abij,bcij,cdij->adij", ginv, gz, ginv)

    dg = np.zeros((5, 5, 5, nr, nz), dtype=dt)
    dg[:, :, 1] = gr
    dg[:, :, 4] = gz
    glow = 0.5 * (dg + np.transpose(dg, (0, 2, 1, 3, 4)) - np.transpose(dg, (2, 0, 1, 3, 4)))
    gam = np.einsum("msij,spqij->mpqij", ginv, glow)

    dgr = np.zeros((5, 5, 5, nr, nz), dtype=dt)
    dgr[:, :, 1] = grr
    dgr[:, :, 4] = grz
    dgz = np.zeros((5, 5, 5, nr, nz), dtype=dt)
    dgz[:, :, 1] = grz
    dgz[:, :, 4] = gzz
    dglow_r = 0.5 * (dgr + np.transpose(dgr, (0, 2, 1, 3, 4)) - np.transpose(dgr, (2, 0, 1, 3, 4)))
    dglow_z = 0.5 * (dgz + np.transpose(dgz, (0, 2, 1, 3, 4)) - np.transpose(dgz, (2, 0, 1, 3, 4)))
    dgam_r = np.einsum("msij,spqij->mpqij", ginv_r, glow) + np.einsum("msij,spqij->mpqij", ginv, dglow_r)
    dgam_z = np.einsum("msij,spqij->mpqij", ginv_z, glow) + np.einsum("msij,spqij->mpqij", ginv, dglow_z)

    tr_gam_r = np.einsum("mpmij->pij", dgam_r)
    tr_gam_z = np.einsum("mpmij->pij", dgam_z)
    dtr_gam = np.zeros((5, 5, nr, nz), dtype=dt)
    dtr_gam[:, 1] = tr_gam_r
    dtr_gam[:, 4] = tr_gam_z
    ric = (
        dgam_r[1]
        + dgam_z[4]
        - dtr_gam
        + np.einsum("mmsij,spqij->pqij", gam, gam)
        - np.einsum("mqsij,spmij->pqij", gam, gam)
    )
    ric[2, 2] += 1.0
    ric[3, 3] += 1.0

    gbar = np.zeros((5, 5, 5, nr, nz))
    dgbar_r = np.zeros((5, 5, 5, nr, nz))
    dgbar_z = np.zeros((5, 5, 5, nr, nz))
    for idx in (0, 1, 2, 3, 4):
        gbar[idx, idx, 4] = a0z_bg
        gbar[idx, 4, idx] = a0z_bg
        dgbar_z[idx, idx, 4] = a0zz_bg
        dgbar_z[idx, 4, idx] = a0zz_bg
    gbar[4, 0, 0] = a0z_bg
    dgbar_z[4, 0, 0] = a0zz_bg
    gbar[4, 1, 1] = -a0z_bg
    dgbar_z[4, 1, 1] = -a0zz_bg
    gbar[4, 4, 4] = a0z_bg
    dgbar_z[4, 4, 4] = a0zz_bg
    for idx in (2, 3):
        gbar[4, idx, idx] = -(r_mat * r_mat) * a0z_bg
        dgbar_r[4, idx, idx] = -2.0 * r_mat * a0z_bg
        dgbar_z[4, idx, idx] = -(r_mat * r_mat) * a0zz_bg
        gbar[1, idx, idx] = -r_mat
        dgbar_r[1, idx, idx] = -1.0
        gbar[idx, 1, idx] = 1.0 / r_mat
        gbar[idx, idx, 1] = 1.0 / r_mat
        dgbar_r[idx, 1, idx] = -1.0 / (r_mat * r_mat)
        dgbar_r[idx, idx, 1] = -1.0 / (r_mat * r_mat)

    dg_diff = gam - gbar
    xi_up = np.einsum("pqij,mpqij->mij", ginv, dg_diff)
    dxi_up_r = np.einsum("pqij,mpqij->mij", ginv_r, dg_diff) + np.einsum("pqij,mpqij->mij", ginv, dgam_r - dgbar_r)
    dxi_up_z = np.einsum("pqij,mpqij->mij", ginv_z, dg_diff) + np.einsum("pqij,mpqij->mij", ginv, dgam_z - dgbar_z)
    xi_dn = np.einsum("qmij,mij->qij", g, xi_up)
    dxi_dn = np.zeros((5, 5, nr, nz), dtype=dt)
    dxi_dn[:, 1] = np.einsum("qmij,mij->qij", gr, xi_up) + np.einsum("qmij,mij->qij", g, dxi_up_r)
    dxi_dn[:, 4] = np.einsum("qmij,mij->qij", gz, xi_up) + np.einsum("qmij,mij->qij", g, dxi_up_z)
    nab_xi = np.transpose(dxi_dn, (1, 0, 2, 3)) - np.einsum("mpqij,mij->pqij", gam, xi_dn)
    dt_sym = 0.5 * (nab_xi + np.transpose(nab_xi, (1, 0, 2, 3)))

    z4, dz4, f_s, df_s, k_s, dk_s, ue, due = _stagea_weyl_funcs(s0, kap5, lam5, eps_bg, alp_f)
    # Exact variational BI gauge-kinetic floor Z4_em = Z4 + eps_em_reg (leaves A0=0 vacuum untouched
    # and preserves exact 5D covariant stress conservation nabla_M T^M_N = 0 for all eps_em_reg >= 0).
    z4_em = z4 + eps_em_reg
    p2 = p0 * p0
    v_qb = (m_psi**2) * p2 - 0.5 * lam4 * (p2**2) + (lam6 / 3.0) * (p2**3)
    dv_qb = (m_psi**2) - lam4 * p2 + lam6 * (p2**2)
    om_eff = (om + q_em * ael0) if use_em else om

    v_tot = ue + c_gm * (z4 * v_qb + (m_ext**2) * p2)
    ds = np.zeros((5, nr, nz), dtype=dt)
    ds[1] = sr
    ds[4] = sz
    dp = np.zeros((5, nr, nz), dtype=dt)
    dp[1] = pr
    dp[4] = pz
    s_rhs = (
        k_s[None, None, :, :] * np.einsum("pij,qij->pqij", ds, ds)
        + 2.0 * c_gm * z4[None, None, :, :] * np.einsum("pij,qij->pqij", dp, dp)
        + (2.0 / 3.0) * g * v_tot[None, None, :, :]
    )
    s_rhs[0, 0] += 2.0 * c_gm * z4 * (om_eff**2) * p2

    sig_bi_src = np.zeros_like(r_mat, dtype=dt)
    t_bi = np.zeros((5, 5, nr, nz), dtype=dt)
    f43 = np.ones_like(r_mat, dtype=dt)
    e_inv2 = np.zeros_like(r_mat, dtype=dt)
    if use_em:
        q_e = ginv[1, 1] * (aelr**2) + ginv[4, 4] * (aelz**2) + 2.0 * ginv[1, 4] * aelr * aelz
        e_inv2 = -ginv[0, 0] * q_e
        f43 = f_s ** (4.0 / 3.0)
        fm13 = f_s ** (-1.0 / 3.0)
        fm53 = f_s ** (-5.0 / 3.0)
        d_bi = 1.0 - f43 * e_inv2 / (b_bi**2)
        if np.any(d_bi.real <= 1e-6):
            raise ValueError("Born-Infeld field exceeded subcritical ceiling")
        s_d = np.sqrt(d_bi)
        ff_mat = np.zeros((5, 5, nr, nz), dtype=dt)
        ff_mat[0, 0] = q_e
        ff_mat[1, 1] = ginv[0, 0] * (aelr**2)
        ff_mat[4, 4] = ginv[0, 0] * (aelz**2)
        ff_mat[1, 4] = ginv[0, 0] * aelr * aelz
        ff_mat[4, 1] = ff_mat[1, 4]
        t_bi = z4_em[None, None, :, :] * (
            (fm13 / s_d)[None, None, :, :] * ff_mat
            + g * ((b_bi**2) * fm53 * (1.0 - s_d))[None, None, :, :]
        )
        t_bi_tr = z4_em * (-(2.0 * fm13 / s_d) * e_inv2 + 5.0 * (b_bi**2) * fm53 * (1.0 - s_d))
        s_rhs += t_bi - (1.0 / 3.0) * g * t_bi_tr[None, None, :, :]
        sig_bi_src = (
            -dz4 * (b_bi**2) * fm53 * (s_d - 1.0)
            + z4_em * df_s * (
                (5.0 / 3.0) * (b_bi**2) * (f_s ** (-8.0 / 3.0)) * (s_d - 1.0)
                + (2.0 / 3.0) * (f_s ** (-4.0 / 3.0)) * e_inv2 / s_d
            )
        )
    s_rhs *= 3.0 * kap5

    e_dt_full = ric - dt_sym - s_rhs
    e00 = e2a * e_dt_full[0, 0] / (-g[0, 0])
    e11 = -e2a * e_dt_full[1, 1] / g[1, 1]
    e22 = -e2a * e_dt_full[2, 2] / g[2, 2]
    e44 = -e2a * e_dt_full[4, 4] / g[4, 4]
    e14 = -2.0 * e_dt_full[1, 4]

    ggam = np.einsum("pqij,mpqij->mij", ginv, gam)
    kin_s = ginv[1, 1] * (sr**2) + ginv[4, 4] * (sz**2) + 2.0 * ginv[1, 4] * sr * sz
    kin_p = ginv[0, 0] * (om_eff**2) * p2 + ginv[1, 1] * (pr**2) + ginv[4, 4] * (pz**2) + 2.0 * ginv[1, 4] * pr * pz
    box_sig = ginv[1, 1] * srr + ginv[4, 4] * szz + 2.0 * ginv[1, 4] * srz - ggam[1] * sr - ggam[4] * sz
    e_sig = e2a * (k_s * box_sig + 0.5 * dk_s * kin_s - due - c_gm * dz4 * (kin_p + v_qb) + sig_bi_src)

    box_psi = ginv[1, 1] * prr + ginv[4, 4] * pzz + 2.0 * ginv[1, 4] * prz - ggam[1] * pr - ggam[4] * pz
    grad_sp = ginv[1, 1] * sr * pr + ginv[4, 4] * sz * pz + ginv[1, 4] * (sr * pz + sz * pr)
    e_psi = e2a * (z4 * box_psi + dz4 * grad_sp + (z4 * (-ginv[0, 0] * (om_eff**2) - dv_qb) - (m_ext**2)) * p0)

    if use_em:
        q_er = (
            ginv_r[1, 1] * (aelr**2)
            + ginv_r[4, 4] * (aelz**2)
            + 2.0 * ginv_r[1, 4] * aelr * aelz
            + 2.0 * (ginv[1, 1] * aelr * aelrr + ginv[4, 4] * aelz * aelrz + ginv[1, 4] * (aelrr * aelz + aelr * aelrz))
        )
        q_ez = (
            ginv_z[1, 1] * (aelr**2)
            + ginv_z[4, 4] * (aelz**2)
            + 2.0 * ginv_z[1, 4] * aelr * aelz
            + 2.0 * (ginv[1, 1] * aelr * aelrz + ginv[4, 4] * aelz * aelzz + ginv[1, 4] * (aelrz * aelz + aelr * aelzz))
        )
        e2_r = -ginv_r[0, 0] * q_e - ginv[0, 0] * q_er
        e2_z = -ginv_z[0, 0] * q_e - ginv[0, 0] * q_ez
        d_r = -(f43 * e2_r + (4.0 / 3.0) * (f_s ** (1.0 / 3.0)) * df_s * sr * e_inv2) / (b_bi**2)
        d_z = -(f43 * e2_z + (4.0 / 3.0) * (f_s ** (1.0 / 3.0)) * df_s * sz * e_inv2) / (b_bi**2)
        w_em = z4_em * fm13 * (-ginv[0, 0]) / s_d
        dzf_ds = dz4 * fm13 - (1.0 / 3.0) * z4_em * (f_s ** (-4.0 / 3.0)) * df_s
        w_r = dzf_ds * sr * (-ginv[0, 0]) / s_d + z4_em * fm13 * (-ginv_r[0, 0]) / s_d - 0.5 * w_em * d_r / d_bi
        w_z = dzf_ds * sz * (-ginv[0, 0]) / s_d + z4_em * fm13 * (-ginv_z[0, 0]) / s_d - 0.5 * w_em * d_z / d_bi
        box_a0 = ginv[1, 1] * aelrr + ginv[4, 4] * aelzz + 2.0 * ginv[1, 4] * aelrz - ggam[1] * aelr - ggam[4] * aelz
        grad_wa = w_r * (ginv[1, 1] * aelr + ginv[1, 4] * aelz) + w_z * (ginv[1, 4] * aelr + ginv[4, 4] * aelz)
        e_a0 = (e2a**2) * (w_em * box_a0 + grad_wa + 2.0 * c_gm * z4 * q_em * ginv[0, 0] * om_eff * p2)
        res = np.stack([e00, e11, e22, e44, e14, e_sig, e_psi, e_a0], axis=0)
    else:
        res = np.stack([e00, e11, e22, e44, e14, e_sig, e_psi], axis=0)

    if not need_raw:
        return res
    xi2 = np.einsum("pqij,pij,qij->ij", g, xi_up, xi_up)
    e_raw = ric - s_rhs
    raw_res = np.stack(
        [
            e2a * e_raw[0, 0] / (-g[0, 0]),
            -e2a * e_raw[1, 1] / g[1, 1],
            -e2a * e_raw[2, 2] / g[2, 2],
            -e2a * e_raw[4, 4] / g[4, 4],
            -2.0 * e_raw[1, 4],
        ],
        axis=0,
    )
    rho_sig_bg_meas = 0.5 * k_s * np.exp(-2.0 * a0_bg) * (sr**2 + sz**2) + ue
    rho_tot = c_gm * (
        z4 * (-ginv[0, 0] * (om_eff**2) * p2 + ginv[1, 1] * (pr**2) + ginv[4, 4] * (pz**2) + 2.0 * ginv[1, 4] * pr * pz + v_qb)
        + (m_ext**2) * p2
    )
    t_bi_shear_signed = np.zeros_like(r_mat)
    if use_em:
        rho_em = -ginv[0, 0] * t_bi[0, 0]
        rho_tot = rho_tot + rho_em
        q_dens = 2.0 * c_gm * z4 * q_em * (-ginv[0, 0]) * om_eff * p2
        e_rat = np.sqrt(np.maximum((f43 * e_inv2 / (b_bi**2)).real, 0.0))
        # Signed transverse-minus-radial BI pressure anisotropy p_shift = T^th_th - T^r_r (> 0 for radial E)
        t_rr_mix = ginv[1, 1] * t_bi[1, 1] + ginv[1, 4] * t_bi[4, 1]
        t_tt_mix = ginv[2, 2] * t_bi[2, 2]
        t_bi_shear_signed = (t_tt_mix - t_rr_mix).real
    else:
        q_dens = np.zeros_like(rho_tot)
        e_rat = np.zeros_like(rho_tot)

    # Radial null energy density T_{MN} k^M k^N for k_rad = (1/sqrt(-g00), 1/sqrt(g11), 0, 0, 0)
    k0 = 1.0 / np.sqrt(-g[0, 0])
    k1 = 1.0 / np.sqrt(g[1, 1])
    nec_sig = k_s * ((k1 * sr) ** 2)
    nec_psi = 2.0 * c_gm * z4 * ((k0 * om_eff * p0) ** 2 + (k1 * pr) ** 2)
    nec_bi = (k0 * k0) * t_bi[0, 0] + (k1 * k1) * t_bi[1, 1] if use_em else np.zeros_like(r_mat)
    nec_tot = nec_sig + nec_psi + nec_bi

    sqrt_g_no_th = (r_mat * r_mat) * np.exp(5.0 * a0_bg + a0 + 2.0 * c0) * np.sqrt(det2)
    ric_up = np.einsum("maij,nbij,abij->mnij", ginv, ginv, ric)
    ric2 = np.einsum("mnij,mnij->ij", ric, ric_up)
    return {
        "res": res,
        "xi2": xi2,
        "raw_res": raw_res,
        "rho_sig_bg_meas": rho_sig_bg_meas,
        "rho_tot": rho_tot,
        "sqrt_g_no_th": sqrt_g_no_th,
        "q_dens": q_dens,
        "e_rat": e_rat,
        "ric2": ric2,
        "t_bi_shear_signed": t_bi_shear_signed,
        "nec_tot": nec_tot,
        "e_raw": e_raw,
        "e_dt": e_dt_full,
        "e_sig": e_sig,
        "e_psi": e_psi,
        "e_a0": res[7] if use_em else np.zeros_like(r_mat),
    }


# ============================================================================
# MODULE P51A: 7 EXACT SYMBOLIC & HIGH-PRECISION JET VERIFICATION MODULES
# ============================================================================
def run_p51a_sympy_proofs() -> dict[str, Any]:
    t_start = time.perf_counter()
    results: dict[str, Any] = {}

    # ------------------------------------------------------------------
    # T1: Exact 5D Linearized Thick-Brane Perturbation Decoupling,
    #     Contracted Bianchi Identity for Both Conserved Source Closures
    #     (Closure A: normal tension p_w; Closure B: scalar coupling J_sig),
    #     Giovannini SL Reduction, and AdS_5 Exterior Bessels
    # ------------------------------------------------------------------
    w, k_m, kap5, k_a, be_s = sp.symbols("w k_m kap5 k_a be_s", positive=True)
    eps_p = sp.Symbol("eps_p", real=True)
    a_fn = sp.Function("A")(w)
    sig0_fn = sp.Function("sig0")(w)
    phi_fn = sp.Function("Phi")(w)
    psi_fn = sp.Function("Psi")(w)
    chi_fn = sp.Function("Chi")(w)
    dsig_fn = sp.Function("dsig")(w)
    ht_fn = sp.Function("hT")(w)
    s_fn = sp.Function("S")(w)
    rho_fn = sp.Function("rhoM")(w)
    pw_fn = sp.Function("pW")(w)
    p_s = sp.Symbol("p_s", real=True)

    # Raw 5D longitudinal-gauge metric with harmonic x-dependence exp(i k x):
    x_s = sp.Symbol("x_s", real=True)
    ex_k = sp.exp(sp.I * k_m * x_s)
    e2a_s = sp.exp(2 * a_fn)
    g5 = sp.diag(
        -e2a_s * (1 + 2 * eps_p * phi_fn * ex_k),
        e2a_s * (1 - 2 * eps_p * psi_fn * ex_k),
        e2a_s * (1 - 2 * eps_p * psi_fn * ex_k),
        e2a_s * (1 - 2 * eps_p * psi_fn * ex_k),
        1 + 2 * eps_p * chi_fn * ex_k,
    )
    coords5 = [sp.Symbol("t_s"), x_s, sp.Symbol("y_s"), sp.Symbol("z_s"), w]
    g5_inv = sp.diag(*[1 / g5[i, i] for i in range(5)])
    dg5 = [[[sp.diff(g5[i, j], coords5[m]) for m in range(5)] for j in range(5)] for i in range(5)]
    gam5 = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for m in range(5):
        for p_i in range(5):
            for q_i in range(5):
                val = sp.Rational(1, 2) * g5_inv[m, m] * (dg5[m][p_i][q_i] + dg5[m][q_i][p_i] - dg5[p_i][q_i][m])
                gam5[m][p_i][q_i] = sp.series(val, eps_p, 0, 2).removeO()

    def _ric_comp(p_i: int, q_i: int) -> sp.Expr:
        expr = sp.Integer(0)
        for m in range(5):
            expr += sp.diff(gam5[m][p_i][q_i], coords5[m]) - sp.diff(gam5[m][p_i][m], coords5[q_i])
            for s_i in range(5):
                expr += gam5[m][m][s_i] * gam5[s_i][p_i][q_i] - gam5[m][q_i][s_i] * gam5[s_i][p_i][m]
        return sp.series(expr, eps_p, 0, 2).removeO()

    ric_diag = [_ric_comp(i, i) for i in range(5)]
    ric_14 = _ric_comp(1, 4)
    r_scal = sp.series(sum(g5_inv[i, i] * ric_diag[i] for i in range(5)), eps_p, 0, 2).removeO()
    g_mix = [sp.series(g5_inv[i, i] * ric_diag[i] - sp.Rational(1, 2) * r_scal, eps_p, 0, 2).removeO() for i in range(5)]
    g_14_mix = sp.series(g5_inv[1, 1] * ric_14, eps_p, 0, 2).removeO()

    def _lin1(expr: sp.Expr) -> sp.Expr:
        return sp.simplify(sp.diff(expr, eps_p).subs(eps_p, 0) / ex_k)

    # Background equations: A'' = -kap5 sig0'^2, U'(sig0) = sig0'' + 4 A' sig0'
    ap = sp.diff(a_fn, w)
    app = sp.diff(a_fn, w, 2)
    sp1 = sp.diff(sig0_fn, w)
    sp2 = sp.diff(sig0_fn, w, 2)
    bg_subs = {app: -kap5 * (sp1**2)}
    bg_subs3 = {app: -kap5 * (sp1**2), sp.diff(a_fn, w, 3): sp.diff(-kap5 * (sp1**2), w)}

    # (a) Shear-free relation G^1_1 - G^2_2 = 0 => Chi = Psi - Phi
    dg11_22 = sp.simplify(_lin1(g_mix[1] - g_mix[2]).subs(bg_subs))
    chi_sol_res = sp.simplify(dg11_22 - (k_m**2) * sp.exp(-2 * a_fn) * (chi_fn + phi_fn - psi_fn))

    # (b) Off-diagonal G^x_w = 3 kap5 T^x_w = 3 kap5 i k e^{-2A} sig0' dsig
    dg_xw = sp.simplify(_lin1(g_14_mix).subs(bg_subs))
    txw_lin = sp.I * k_m * sp.exp(-2 * a_fn) * sp1 * dsig_fn
    dsig_expr = sp.simplify(sp.solve(dg_xw - 3 * kap5 * txw_lin, dsig_fn)[0])
    dsig_expected = (3 * chi_fn * ap - sp.diff(phi_fn, w) + 2 * sp.diff(psi_fn, w)) / (3 * kap5 * sp1)
    dsig_diff = sp.simplify(dsig_expr - dsig_expected)

    # (c) Decoupled spin-2 TT equation from E^0_0 - E^2_2
    dg00_22 = sp.simplify(_lin1(g_mix[0] - g_mix[2]).subs(bg_subs))
    ht_subs = {phi_fn: ht_fn - sp.Rational(1, 2) * s_fn, psi_fn: ht_fn + sp.Rational(1, 2) * s_fn, chi_fn: s_fn}
    dg00_22_ht = sp.simplify(dg00_22.subs(ht_subs).doit())
    ht_expected = 2 * sp.exp(-2 * a_fn) * (k_m**2 * ht_fn - sp.exp(2 * a_fn) * (sp.diff(ht_fn, w, 2) + 4 * ap * sp.diff(ht_fn, w)))
    ht_decouple_res = sp.simplify(dg00_22_ht - ht_expected)

    # (d) Exact linearized contracted Bianchi identity (M13) establishing Closure A (p_w, J_sig=0)
    #     and Closure B (p_w=0, J_sig = -A' rho / sig0').
    # Linearized scalar stress components (using U'(sig0) = sig0'' + 4 A' sig0', U''(sig0) = (sig0''' + 4 A' sig0'' + 4 A'' sig0') / sig0'):
    dt_sig_00 = -sp1 * sp.diff(dsig_fn, w) + (sp1**2) * chi_fn - (sp2 + 4 * ap * sp1) * dsig_fn
    dt_sig_ww = sp1 * sp.diff(dsig_fn, w) - (sp1**2) * chi_fn - (sp2 + 4 * ap * sp1) * dsig_fn
    e00_lin = sp.simplify((_lin1(g_mix[0]) - 3 * kap5 * (dt_sig_00 - rho_fn)).subs(bg_subs))
    e11_lin = sp.simplify((_lin1(g_mix[1]) - 3 * kap5 * dt_sig_00).subs(bg_subs))
    e22_lin = sp.simplify((_lin1(g_mix[2]) - 3 * kap5 * dt_sig_00).subs(bg_subs))
    eww_lin_sig = sp.simplify((_lin1(g_mix[4]) - 3 * kap5 * dt_sig_ww).subs(bg_subs))
    eww_lin = eww_lin_sig - 3 * kap5 * pw_fn
    exw_lin = dg_xw - 3 * kap5 * txw_lin
    u_pp_bg = (sp.diff(sig0_fn, w, 3) + 4 * ap * sp2 + 4 * (-kap5 * sp1**2) * sp1) / sp1
    dbox_sig_lin = (
        sp.diff(dsig_fn, w, 2)
        + 4 * ap * sp.diff(dsig_fn, w)
        - (k_m**2) * sp.exp(-2 * a_fn) * dsig_fn
        - 2 * chi_fn * (sp2 + 4 * ap * sp1)
        + sp1 * (sp.diff(phi_fn, w) - 3 * sp.diff(psi_fn, w) - sp.diff(chi_fn, w))
        - u_pp_bg * dsig_fn
    )
    bianchi_lhs = (
        sp.diff(eww_lin, w)
        + 4 * ap * eww_lin
        - ap * (e00_lin + e11_lin + 2 * e22_lin)
        + sp.I * k_m * exw_lin
    )
    bianchi_rhs = -3 * kap5 * (sp1 * dbox_sig_lin + sp.diff(pw_fn, w) + 4 * ap * pw_fn + ap * rho_fn)
    bianchi_id_res = sp.simplify((bianchi_lhs - bianchi_rhs).subs(bg_subs3).subs(bg_subs))

    # (e) Exact E^w_w reduction to Giovannini gauge-invariant SL operator with explicit p_w term
    ht_pp_sub = sp.exp(-2 * a_fn) * (k_m**2) * ht_fn - 4 * ap * sp.diff(ht_fn, w) + sp.Rational(3, 2) * kap5 * (rho_fn + p_s)
    e_ww_sub = sp.simplify(
        eww_lin.subs(dsig_fn, dsig_expr).doit().subs(bg_subs).subs(ht_subs).doit()
        .subs(sp.diff(ht_fn, w, 2), ht_pp_sub)
        .subs(bg_subs3)
        .subs(bg_subs)
    )
    v_expr = sp.exp(2 * a_fn) * s_fn
    gio_op = (
        sp.diff(v_expr, w, 2)
        - (2 * ap + 2 * sp2 / sp1) * sp.diff(v_expr, w)
        - (k_m**2 * sp.exp(-2 * a_fn) + 2 * kap5 * sp1**2) * v_expr
    ).subs(bg_subs)
    e_ww_src = sp.Rational(3, 2) * kap5 * (rho_fn + p_s) + 3 * kap5 * pw_fn - 2 * (ap + sp2 / sp1) * sp.diff(ht_fn, w)
    gio_match_res = sp.simplify(e_ww_sub + (sp.Rational(3, 2) * sp.exp(-2 * a_fn) * gio_op + e_ww_src))

    # (f) Exact AdS_5 exterior Bessel solutions
    z_ads = sp.exp(k_a * w) / k_a
    ht_bess = (z_ads**2) * sp.besselk(2, k_m * z_ads)
    ht_ads_res = sp.simplify(
        (sp.diff(ht_bess, w, 2) - 4 * k_a * sp.diff(ht_bess, w) - (k_m**2) * sp.exp(2 * k_a * w) * ht_bess).rewrite(sp.besselk)
    )
    s_part = -sp.Rational(2, 3) * (z_ads**2) * sp.besselk(0, k_m * z_ads)

    def _ext_s_op(s_cand: sp.Expr) -> sp.Expr:
        v_c = sp.exp(-2 * k_a * w) * s_cand
        return sp.Rational(3, 2) * sp.exp(2 * k_a * w) * (
            sp.diff(v_c, w, 2) + 2 * (k_a + be_s) * sp.diff(v_c, w) - (k_m**2) * s_cand
        )

    s_part_res = sp.simplify(_ext_s_op(s_part) + 2 * (k_a + be_s) * sp.diff(ht_bess, w))
    nu_s = 1 + be_s / k_a
    s_hom = (z_ads ** (1 - be_s / k_a)) * sp.besselk(nu_s, k_m * z_ads)
    x_b = k_m * z_ads
    s_hom_raw = _ext_s_op(s_hom).subs({
        sp.besselk(nu_s + 2, x_b): sp.besselk(nu_s, x_b) + (2 * (nu_s + 1) / x_b) * sp.besselk(nu_s + 1, x_b),
        sp.besselk(nu_s - 2, x_b): sp.besselk(nu_s, x_b) - (2 * (nu_s - 1) / x_b) * sp.besselk(nu_s - 1, x_b),
    }).subs(sp.besselk(nu_s + 1, x_b), sp.besselk(nu_s - 1, x_b) + (2 * nu_s / x_b) * sp.besselk(nu_s, x_b))
    s_hom_res = sp.simplify(s_hom_raw)

    t1_ok = all(
        expr == 0
        for expr in (chi_sol_res, dsig_diff, ht_decouple_res, bianchi_id_res, gio_match_res, ht_ads_res, s_part_res, s_hom_res)
    )
    results["T1_linear_thick_brane_decoupling"] = {
        "passed": t1_ok,
        "chi_eq_psi_minus_phi_res": str(chi_sol_res),
        "dsig_brane_bending_diff": str(dsig_diff),
        "spin2_decouple_res": str(ht_decouple_res),
        "linearized_bianchi_conserved_closures_res": str(bianchi_id_res),
        "giovannini_sl_reduction_with_pw_res": str(gio_match_res),
        "ads5_bessel_hT_res": str(ht_ads_res),
        "ads5_bessel_S_part_res": str(s_part_res),
        "ads5_bessel_S_hom_res": str(s_hom_res),
    }

    # ------------------------------------------------------------------
    # T2: Direct SymPy BesselK Derivation of UV/IR/GT Coefficients (H2) &
    #     Exact Longitudinal-Gauge Thick-Brane Frozen-Slab Obstruction (H1)
    # ------------------------------------------------------------------
    # (a) Thick-brane frozen-slab (dsig = 0 in longitudinal gauge) compatibility obstruction:
    # Off-diagonal G^x_w = 0 with dsig = 0 imposes S' = -2 A' S - (2/3) hT'.
    s_p_frozen = -2 * ap * s_fn - sp.Rational(2, 3) * sp.diff(ht_fn, w)
    e_ww_frozen = sp.simplify(
        eww_lin_sig.subs({dsig_fn: 0, sp.diff(dsig_fn, w): 0}).subs(ht_subs).doit().subs(sp.diff(s_fn, w), s_p_frozen).subs(bg_subs)
    )
    e_ww_frozen_expected = sp.Rational(1, 2) * sp.exp(-2 * a_fn) * (
        3 * (k_m**2) * s_fn + 2 * (k_m**2) * ht_fn + 6 * kap5 * sp.exp(2 * a_fn) * (sp1**2) * s_fn - 4 * sp.exp(2 * a_fn) * ap * sp.diff(ht_fn, w)
    )
    frozen_diff = sp.simplify(e_ww_frozen - e_ww_frozen_expected)
    # Solve algebraic E^w_w|_{dsig=0} = 0 for S_alg and differentiate along w to test compatibility with S' = s_p_frozen:
    s_alg_frz = sp.solve(e_ww_frozen_expected, s_fn)[0]
    compat_frz = sp.simplify(
        (sp.diff(s_alg_frz, w) - s_p_frozen.subs(s_fn, s_alg_frz))
        .subs(sp.diff(ht_fn, w, 2), ht_pp_sub.subs(p_s, 0))
        .subs(bg_subs)
    )
    compat_vacuum_ads = sp.simplify(compat_frz.subs({sp1: 0, sp2: 0, rho_fn: 0}))
    frozen_thick_nonzero = bool(compat_frz != 0 and compat_vacuum_ads == 0)

    # (b) Direct SymPy BesselK series derivation of k-space UV/IR limits & GT log coefficients
    x_s2, r_ft, a_ft, l_ft = sp.symbols("x_s2 r_ft a_ft l_ft", positive=True)
    s_reg = sp.Symbol("s_reg", positive=True)
    l_sym = sp.Symbol("L_log")
    k0_ser = sp.besselk(0, x_s2).series(x_s2, 0, 3).removeO()
    k1_ser = sp.besselk(1, x_s2).series(x_s2, 0, 4).removeO()
    k2_ser = sp.besselk(2, x_s2).series(x_s2, 0, 3).removeO()
    ht_norm_ser = sp.series((x_s2 / 2) * (k2_ser / k1_ser), x_s2, 0, 3).removeO()
    s_over_ht_ser = sp.series(-sp.Rational(2, 3) * (k0_ser / k2_ser), x_s2, 0, 3).removeO()
    phi_norm_ser = sp.expand(sp.series(ht_norm_ser * (1 - sp.Rational(1, 2) * s_over_ht_ser), x_s2, 0, 3).removeO())
    psi_norm_ser = sp.expand(sp.series(ht_norm_ser * (1 + sp.Rational(1, 2) * s_over_ht_ser), x_s2, 0, 3).removeO())
    c_ht_log = sp.simplify(sp.diff(sp.expand(ht_norm_ser).subs(sp.log(x_s2), l_sym), l_sym) / (x_s2**2))
    c_phi_log = sp.simplify(sp.diff(phi_norm_ser.subs(sp.log(x_s2), l_sym), l_sym) / (x_s2**2))
    c_psi_log = sp.simplify(sp.diff(psi_norm_ser.subs(sp.log(x_s2), l_sym), l_sym) / (x_s2**2))
    # UV limit x -> oo: K_0(x)/K_2(x) -> 1 via asymptotic Bessel ratio; IR limit x -> 0: K_0(x)/K_2(x) -> 0
    s_ratio_ir = sp.limit(s_over_ht_ser, x_s2, 0)
    gam_ir = sp.simplify((1 + sp.Rational(1, 2) * s_ratio_ir) / (1 - sp.Rational(1, 2) * s_ratio_ir))
    # Exact asymptotic ratio K_0(x)/K_2(x) -> 1 as x -> oo derived directly from the modified Bessel ODE
    # x^2 y'' + x y' - (x^2 + nu^2) y = 0 with y_nu(x) = sqrt(pi/(2x)) exp(-x) (1 + c1/x + c2/x^2):
    bess_id_res = sp.simplify(sp.besselk(2, x_s2) - (sp.besselk(0, x_s2) + (2 / x_s2) * sp.besselk(1, x_s2)))
    nu_b, c1_b, c2_b = sp.symbols("nu_b c1_b c2_b")
    y_asym = sp.sqrt(sp.pi / (2 * x_s2)) * sp.exp(-x_s2) * (1 + c1_b / x_s2 + c2_b / (x_s2**2))
    ode_asym = sp.expand(sp.simplify((x_s2**2 * sp.diff(y_asym, x_s2, 2) + x_s2 * sp.diff(y_asym, x_s2) - (x_s2**2 + nu_b**2) * y_asym) / (sp.sqrt(sp.pi / (2 * x_s2)) * sp.exp(-x_s2))))
    c1_sol = sp.solve(ode_asym.coeff(x_s2, 0), c1_b)[0]
    c2_sol = sp.solve(ode_asym.subs(c1_b, c1_sol).coeff(x_s2, -1), c2_b)[0]
    k0_asym = 1 + c1_sol.subs(nu_b, 0) / x_s2 + c2_sol.subs(nu_b, 0) / (x_s2**2)
    k2_asym = 1 + c1_sol.subs(nu_b, 2) / x_s2 + c2_sol.subs(nu_b, 2) / (x_s2**2)
    k0_k2_uv = sp.limit(k0_asym / k2_asym, x_s2, sp.oo)
    s_ratio_uv = sp.simplify(-sp.Rational(2, 3) * k0_k2_uv)
    gam_uv = sp.simplify((1 + sp.Rational(1, 2) * s_ratio_uv) / (1 - sp.Rational(1, 2) * s_ratio_uv))
    # Direct 3D Fourier transform of (-4 pi G4 M / k^2) * c_log * (k l)^2 ln(k l) via Laplace analytic continuation:
    z_lap = sp.Symbol("z_lap", positive=True)
    lap_exact = sp.integrate((k_m ** (1 + s_reg)) * sp.exp(-z_lap * k_m), (k_m, 0, sp.oo))
    lap_check_res = sp.simplify(lap_exact - sp.gamma(2 + s_reg) / (z_lap ** (2 + s_reg)))
    ft_sin_s_a = sp.gamma(2 + s_reg) * sp.sin((2 + s_reg) * (sp.pi / 2 - sp.atan(a_ft / r_ft))) / ((a_ft**2 + r_ft**2) ** ((2 + s_reg) / 2))
    ft_k_sin_lnk = sp.simplify(sp.diff(ft_sin_s_a, s_reg).subs({s_reg: 0, a_ft: 0}))
    gt_phi_coeff = sp.simplify(((-4 * sp.pi * (l_ft**2) * c_phi_log) * ft_k_sin_lnk / (2 * (sp.pi**2) * r_ft)) / (-1 / r_ft) * (r_ft**2 / l_ft**2))
    gt_psi_coeff = sp.simplify(((-4 * sp.pi * (l_ft**2) * c_psi_log) * ft_k_sin_lnk / (2 * (sp.pi**2) * r_ft)) / (-1 / r_ft) * (r_ft**2 / l_ft**2))

    t2_ok = bool(
        frozen_diff == 0
        and frozen_thick_nonzero
        and bess_id_res == 0
        and c_ht_log == sp.Rational(-1, 2)
        and c_phi_log == sp.Rational(-2, 3)
        and c_psi_log == sp.Rational(-1, 3)
        and gam_uv == sp.Rational(1, 2)
        and gam_ir == 1
        and lap_check_res == 0
        and ft_k_sin_lnk == -sp.pi / (2 * (r_ft**2))
        and gt_phi_coeff == sp.Rational(2, 3)
        and gt_psi_coeff == sp.Rational(1, 3)
    )
    results["T2_gt_limits_and_frozen_slab_contradiction"] = {
        "passed": t2_ok,
        "frozen_slab_gauge_scope": "longitudinal gauge (Phi, Psi, Chi) with frozen dsig = 0; generic algebraic compatibility obstruction (supplemented by live ODE residuals on Stage-A and Arch2 slabs, not a universal profile no-go)",
        "gt_thin_brane_scope": "exact thin-brane BesselK coefficients (+2/3, +1/3); finite-thickness slab universality is measured numerically in P51B (exterior Robin log carries l_AdS/I_tot)",
        "frozen_slab_eww_diff": str(frozen_diff),
        "frozen_thick_brane_compatibility_obstructed": frozen_thick_nonzero,
        "frozen_vacuum_ads5_compatibility_res": str(compat_vacuum_ads),
        "k_space_log_coeff_hT": str(c_ht_log),
        "k_space_log_coeff_Phi": str(c_phi_log),
        "k_space_log_coeff_Psi": str(c_psi_log),
        "fourier_3d_laplace_check_res": str(lap_check_res),
        "fourier_k_sin_lnk_limit": str(ft_k_sin_lnk),
        "gt_real_space_coeff_Phi": str(gt_phi_coeff),
        "gt_real_space_coeff_Psi": str(gt_psi_coeff),
        "gamma_uv_5d": str(gam_uv),
        "gamma_ir_4d": str(gam_ir),
        "bessel_k2_identity_res": str(bess_id_res),
    }

    # ------------------------------------------------------------------
    # T3: Exact 2D (r, w) Separation of 5D Confined Magnetic Dipole PDE
    #     and Exact Equatorial & S^2-Integrated Maxwell Stress Anisotropy
    # ------------------------------------------------------------------
    r_s, th_s, m_dip = sp.symbols("r_s th_s m_dip", positive=True)
    wg_fn = sp.Function("Wg")(w)
    psim_fn = sp.Function("psiM")(r_s, w)
    a_phi = psim_fn * (sp.sin(th_s) ** 2)
    sqg = sp.exp(4 * a_fn) * (r_s**2) * sp.sin(th_s)
    g_pp = sp.exp(-2 * a_fn) / ((r_s**2) * (sp.sin(th_s) ** 2))
    maxw_phi = (
        sp.diff(sqg * wg_fn * sp.exp(-2 * a_fn) * g_pp * sp.diff(a_phi, r_s), r_s)
        + sp.diff(sqg * wg_fn * (sp.exp(-2 * a_fn) / (r_s**2)) * g_pp * sp.diff(a_phi, th_s), th_s)
        + sp.diff(sqg * wg_fn * g_pp * sp.diff(a_phi, w), w)
    )
    sep_lhs = sp.simplify(maxw_phi / sp.sin(th_s))
    sep_expected = wg_fn * (sp.diff(psim_fn, r_s, 2) - 2 * psim_fn / (r_s**2)) + sp.diff(sp.exp(2 * a_fn) * wg_fn * sp.diff(psim_fn, w), w)
    sep_res = sp.simplify(sep_lhs - sep_expected)
    dip_rad_res = sp.simplify(sp.diff(1 / r_s, r_s, 2) - 2 / (r_s**3))
    # Exact Maxwell stress anisotropy T^th_th - T^r_r = W_g (F^{th,ph} F_{th,ph} - F^{r,ph} F_{r,ph})
    f_rph = sp.diff(a_phi, r_s)
    f_tph = sp.diff(a_phi, th_s)
    t_aniso_dip = sp.simplify(
        wg_fn * sp.exp(-4 * a_fn) * ((f_tph**2) / ((r_s**4) * (sp.sin(th_s) ** 2)) - (f_rph**2) / ((r_s**2) * (sp.sin(th_s) ** 2)))
    )
    t_aniso_eq = sp.simplify(t_aniso_dip.subs(th_s, sp.pi / 2))
    t_aniso_eq_expected = -wg_fn * sp.exp(-4 * a_fn) * ((sp.diff(psim_fn, r_s) / r_s) ** 2)
    t_aniso_eq_res = sp.simplify(t_aniso_eq - t_aniso_eq_expected)
    s2_aniso_int = sp.simplify(sp.integrate(t_aniso_dip * (r_s**2) * sp.sin(th_s) * 2 * sp.pi, (th_s, 0, sp.pi)))
    s2_aniso_expected = sp.Rational(8, 3) * sp.pi * wg_fn * sp.exp(-4 * a_fn) * (2 * (psim_fn**2) / (r_s**2) - (sp.diff(psim_fn, r_s) ** 2))
    s2_aniso_res = sp.simplify(s2_aniso_int - s2_aniso_expected)
    s2_aniso_dip_asym = sp.simplify(s2_aniso_int.subs(psim_fn, m_dip / r_s).doit())
    s2_aniso_dip_expected = sp.Rational(8, 3) * sp.pi * wg_fn * sp.exp(-4 * a_fn) * (m_dip**2) / (r_s**4)
    s2_aniso_dip_res = sp.simplify(s2_aniso_dip_asym - s2_aniso_dip_expected)
    t3_ok = bool(
        sep_res == 0
        and dip_rad_res == 0
        and t_aniso_eq_res == 0
        and s2_aniso_res == 0
        and s2_aniso_dip_res == 0
    )
    results["T3_2d_confined_em_dipole_separation"] = {
        "passed": t3_ok,
        "sin2_theta_separation_res": str(sep_res),
        "dipole_radial_zero_mode_res": str(dip_rad_res),
        "equator_anisotropy_sign_res": str(t_aniso_eq_res),
        "s2_angular_integral_identity_res": str(s2_aniso_res),
        "s2_dipole_asymptotic_r4_res": str(s2_aniso_dip_res),
    }

    # ------------------------------------------------------------------
    # T5: Exact 5D BI Determinant (f != 0), High-Precision Off-Shell Jet
    #     Variations with Nonzero Variational eps_reg, & Bosonic/Electric NEC
    # ------------------------------------------------------------------
    z_s = sp.Symbol("z_s", positive=True)
    a0_s = sp.Function("A0")(z_s)
    a_f, b_f, c_f, d_f, f_f = [sp.Function(nm)(r_s, z_s) for nm in ("a", "b", "c", "d", "f")]
    sig_f, psi_f, ael_f = [sp.Function(nm)(r_s, z_s) for nm in ("sig", "psi", "Ael")]
    bb_s, xb_s, alp_s, eps_reg_s = sp.symbols("bb_s xb_s alp_s eps_reg_s", positive=True)
    e2a_z = sp.exp(2 * a0_s)
    gc = sp.Matrix([
        [-e2a_z * sp.exp(2 * a_f), 0, 0, 0, 0],
        [0, e2a_z * sp.exp(2 * b_f), 0, 0, e2a_z * f_f],
        [0, 0, (r_s**2) * e2a_z * sp.exp(2 * c_f), 0, 0],
        [0, 0, 0, (r_s**2) * e2a_z * sp.exp(2 * c_f), 0],
        [0, e2a_z * f_f, 0, 0, e2a_z * sp.exp(2 * d_f)],
    ])
    det2_gc = sp.exp(2 * b_f) * sp.exp(2 * d_f) - f_f**2
    gc_inv = sp.Matrix([
        [-1 / (e2a_z * sp.exp(2 * a_f)), 0, 0, 0, 0],
        [0, sp.exp(2 * d_f) / (e2a_z * det2_gc), 0, 0, -f_f / (e2a_z * det2_gc)],
        [0, 0, 1 / ((r_s**2) * e2a_z * sp.exp(2 * c_f)), 0, 0],
        [0, 0, 0, 1 / ((r_s**2) * e2a_z * sp.exp(2 * c_f)), 0],
        [0, -f_f / (e2a_z * det2_gc), 0, 0, sp.exp(2 * b_f) / (e2a_z * det2_gc)],
    ])
    f_mat = sp.zeros(5, 5)
    ar_s, az_s = sp.diff(ael_f, r_s), sp.diff(ael_f, z_s)
    f_mat[0, 1] = -ar_s
    f_mat[1, 0] = ar_s
    f_mat[0, 4] = -az_s
    f_mat[4, 0] = az_s
    z4_s = (1 - sig_f**2 / xb_s) ** 2
    z4_em_s = z4_s + eps_reg_s
    fs_s = 1 + alp_s * z4_s

    # T5 (a): Exact symbolic 5D BI determinant with off-diagonal f != 0
    fs_pow_s = sp.Symbol("Fs_pow", positive=True)
    m_bi = sp.eye(5) + (fs_pow_s / bb_s) * (gc_inv * f_mat)
    det_bi = sp.cancel(m_bi.det(method="berkowitz"))
    e_inv2_s = -gc_inv[0, 0] * (gc_inv[1, 1] * ar_s**2 + gc_inv[4, 4] * az_s**2 + 2 * gc_inv[1, 4] * ar_s * az_s)
    bi_det_res = sp.cancel(det_bi - (1 - (fs_pow_s**2) * e_inv2_s / (bb_s**2)))
    d_bi_s = 1 - (fs_s ** sp.Rational(4, 3)) * e_inv2_s / (bb_s**2)

    # T5 (b): High-precision off-shell jet check of metric/scalar/gauge variations with nonzero variational eps_reg
    sqg_c = sp.sqrt(-gc[0, 0] * gc[2, 2] * gc[3, 3] * (gc[1, 1] * gc[4, 4] - gc[1, 4] ** 2))
    l_bi_dens = -sqg_c * z4_em_s * (bb_s**2) * (fs_s ** sp.Rational(-5, 3)) * (sp.sqrt(d_bi_s) - 1)
    ff_s = f_mat * gc_inv * f_mat.T
    t_bi_s = sp.zeros(5, 5)
    for m_i in range(5):
        for n_i in range(5):
            t_bi_s[m_i, n_i] = z4_em_s * (
                (fs_s ** sp.Rational(-1, 3) / sp.sqrt(d_bi_s)) * ff_s[m_i, n_i]
                + gc[m_i, n_i] * (bb_s**2) * (fs_s ** sp.Rational(-5, 3)) * (1 - sp.sqrt(d_bi_s))
            )
    t_bi_up = gc_inv * t_bi_s * gc_inv
    pt_subs = {
        r_s: sp.Rational(7, 3),
        a0_s: sp.Rational(-1, 5),
        a_f: sp.Rational(-1, 11),
        b_f: sp.Rational(1, 13),
        c_f: sp.Rational(1, 17),
        d_f: sp.Rational(-1, 19),
        f_f: sp.Rational(1, 7),
        sig_f: sp.Rational(1, 3),
        ar_s: sp.Rational(2, 9),
        az_s: sp.Rational(-1, 8),
        bb_s: sp.Rational(3, 2),
        xb_s: sp.Rational(2, 5),
        alp_s: sp.Rational(3, 10),
        eps_reg_s: sp.Rational(1, 10000),
    }
    bi_var_err = 0.0
    for fld in (a_f, b_f, c_f, d_f, f_f):
        lhs = sp.diff(l_bi_dens, fld).subs(pt_subs).evalf(30)
        rhs = (
            sp.Rational(1, 2)
            * sqg_c
            * sum(t_bi_up[m_i, n_i] * sp.diff(gc[m_i, n_i], fld) for m_i in range(5) for n_i in range(5))
        ).subs(pt_subs).evalf(30)
        bi_var_err = max(bi_var_err, abs(float(lhs - rhs)))

    t_tr_s = sum(gc_inv[m_i, n_i] * t_bi_s[m_i, n_i] for m_i in range(5) for n_i in range(5))
    t_tr_form = z4_em_s * (
        -(2 * (fs_s ** sp.Rational(-1, 3)) / sp.sqrt(d_bi_s)) * e_inv2_s
        + 5 * (bb_s**2) * (fs_s ** sp.Rational(-5, 3)) * (1 - sp.sqrt(d_bi_s))
    )
    bi_tr_err = abs(float(t_tr_s.subs(pt_subs).evalf(30) - t_tr_form.subs(pt_subs).evalf(30)))

    l_bi_sc = -z4_em_s * (bb_s**2) * (fs_s ** sp.Rational(-5, 3)) * (sp.sqrt(d_bi_s) - 1)
    dz4_s = sp.diff(z4_s, sig_f)
    dfs_s = sp.diff(fs_s, sig_f)
    dlbi_dsig_form = -dz4_s * (bb_s**2) * (fs_s ** sp.Rational(-5, 3)) * (sp.sqrt(d_bi_s) - 1) + z4_em_s * dfs_s * (
        sp.Rational(5, 3) * (bb_s**2) * (fs_s ** sp.Rational(-8, 3)) * (sp.sqrt(d_bi_s) - 1)
        + sp.Rational(2, 3) * (fs_s ** sp.Rational(-4, 3)) * e_inv2_s / sp.sqrt(d_bi_s)
    )
    bi_dsig_err = abs(float(sp.diff(l_bi_sc, sig_f).subs(pt_subs).evalf(30) - dlbi_dsig_form.subs(pt_subs).evalf(30)))
    bi_par_lhs = sp.diff(l_bi_dens, ar_s).subs(pt_subs).evalf(30)
    bi_par_rhs = (
        -sqg_c * z4_em_s * (fs_s ** sp.Rational(-1, 3)) / sp.sqrt(d_bi_s) * gc_inv[0, 0] * (gc_inv[1, 1] * ar_s + gc_inv[1, 4] * az_s)
    ).subs(pt_subs).evalf(30)
    bi_par_err = abs(float(bi_par_lhs - bi_par_rhs))

    # T5 (c): Exact symbolic 5D radial NEC perfect square for purely electric subcritical BI with f != 0
    k0_s = 1 / sp.sqrt(-gc[0, 0])
    k1_s = 1 / sp.sqrt(gc[1, 1])
    kvec_s = sp.Matrix([k0_s, k1_s, 0, 0, 0])
    k_norm_s = sp.simplify((kvec_s.T * gc * kvec_s)[0])
    k_ff_k = sp.simplify((kvec_s.T * ff_s * kvec_s)[0])
    det2_s = sp.exp(2 * b_f) * sp.exp(2 * d_f) - f_f**2
    expected_kffk = (sp.exp(2 * b_f) * az_s - f_f * ar_s) ** 2 / (sp.exp(4 * a0_s + 2 * a_f + 2 * b_f) * det2_s)
    bi_nec_sq_res = sp.simplify(k_ff_k - expected_kffk)
    bi_nec_num = float(((z4_em_s * (fs_s ** sp.Rational(-1, 3)) / sp.sqrt(d_bi_s)) * k_ff_k).subs(pt_subs).evalf(20))

    t5_ok = bool(
        bi_det_res == 0
        and bi_var_err < 1e-25
        and bi_tr_err < 1e-25
        and bi_dsig_err < 1e-25
        and bi_par_err < 1e-25
        and k_norm_s == 0
        and bi_nec_sq_res == 0
        and bi_nec_num > 0.0
    )
    results["T5_5d_born_infeld_det_stress_and_nec"] = {
        "passed": t5_ok,
        "verification_scope": "exact symbolic BI det and radial electric NEC perfect square; 30-digit off-shell jet check for metric/scalar/gauge variations with nonzero variational eps_reg=1e-4; NEC scope is bosonic purely-electric subcritical BI (does not cover simultaneous E+B or Stage-C Dirac fields)",
        "det_identity_f_nonzero_res": str(bi_det_res),
        "stress_variation_max_err": bi_var_err,
        "trace_identity_err": bi_tr_err,
        "dL_dsig_err": bi_dsig_err,
        "dL_dAr_err": bi_par_err,
        "null_vector_norm": str(k_norm_s),
        "bi_nec_perfect_square_res": str(bi_nec_sq_res),
        "bi_nec_sample_val": bi_nec_num,
    }

    # ------------------------------------------------------------------
    # T4: (a) Fully Symbolic Diagonal Elliptic Principal Symbol for
    #         Arbitrary (A0, a, b, c, d, f, r),
    #     (b) Prescribed Off-Shell Jet Check (38 digits) for All 8 Coupled
    #         Nonzero-kap5 Weyl-Frame K(sig)+U_E(sig)+Stage-A V(sig)+
    #         Q-Ball+Variational-BI (eps_reg=1e-4) Equations,
    #     (c) Radial-Component Off-Shell Covariant Stress Divergence Identity
    #         at Nonzero eps_reg
    # ------------------------------------------------------------------
    # (a) Fully symbolic principal symbol (all 2nd-derivative coefficients of Ric - sym(nab xi))
    # For any quasilinear metric g_{MN}(r, z), second derivatives enter Ric_{PQ} - (1/2)(nab_P xi_Q + nab_Q xi_P)
    # linearly via -(1/2) g^{AB} d_A d_B g_{PQ} (the harmonic DeTurck cancellation). Prove symbolically
    # for arbitrary symbolic metric fields (a0_sym, a_sym, b_sym, c_sym, d_sym, f_sym, r_sym).
    a0_sym, a_sym, b_sym, c_sym, d_sym, f_sym, r_sym = sp.symbols("a0_s a_s b_s c_s d_s f_s r_sym", real=True)
    e2a_sym = sp.exp(2 * a0_sym)
    ea_sym, eb_sym, ec_sym, ed_sym = sp.exp(2 * a_sym), sp.exp(2 * b_sym), sp.exp(2 * c_sym), sp.exp(2 * d_sym)
    det2_sym = eb_sym * ed_sym - f_sym**2
    g_sym = sp.Matrix([
        [-e2a_sym * ea_sym, 0, 0, 0, 0],
        [0, e2a_sym * eb_sym, 0, 0, e2a_sym * f_sym],
        [0, 0, (r_sym**2) * e2a_sym * ec_sym, 0, 0],
        [0, 0, 0, (r_sym**2) * e2a_sym * ec_sym, 0],
        [0, e2a_sym * f_sym, 0, 0, e2a_sym * ed_sym],
    ])
    ginv_sym = sp.Matrix([
        [-1 / (e2a_sym * ea_sym), 0, 0, 0, 0],
        [0, ed_sym / (e2a_sym * det2_sym), 0, 0, -f_sym / (e2a_sym * det2_sym)],
        [0, 0, 1 / ((r_sym**2) * e2a_sym * ec_sym), 0, 0],
        [0, 0, 0, 1 / ((r_sym**2) * e2a_sym * ec_sym), 0],
        [0, -f_sym / (e2a_sym * det2_sym), 0, 0, eb_sym / (e2a_sym * det2_sym)],
    ])
    f_names5 = ("a", "b", "c", "d", "f")
    sym_d2 = {nm: (sp.Symbol(f"{nm}_rr"), sp.Symbol(f"{nm}_zz"), sp.Symbol(f"{nm}_rz")) for nm in f_names5}
    # Second-derivative linear parts d^2_{u v} g_{p q} for u,v in {1(r), 4(z)}:
    d2g_sym = [[[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)] for _ in range(5)]
    def _set_d2(p_i: int, q_i: int, fac: sp.Expr, nm: str) -> None:
        urr, uzz, urz = sym_d2[nm]
        d2g_sym[p_i][q_i][1][1] = fac * urr
        d2g_sym[p_i][q_i][4][4] = fac * uzz
        d2g_sym[p_i][q_i][1][4] = fac * urz
        d2g_sym[p_i][q_i][4][1] = fac * urz
    _set_d2(0, 0, 2 * g_sym[0, 0], "a")
    _set_d2(1, 1, 2 * g_sym[1, 1], "b")
    _set_d2(2, 2, 2 * g_sym[2, 2], "c")
    _set_d2(3, 3, 2 * g_sym[3, 3], "c")
    _set_d2(4, 4, 2 * g_sym[4, 4], "d")
    _set_d2(1, 4, e2a_sym, "f")
    _set_d2(4, 1, e2a_sym, "f")

    def _dgam_2nd(m: int, p_i: int, q_i: int, u_i: int) -> sp.Expr:
        if u_i not in (1, 4):
            return sp.Integer(0)
        tot = sp.Integer(0)
        for s_i in range(5):
            if ginv_sym[m, s_i] != 0:
                tot += ginv_sym[m, s_i] * sp.Rational(1, 2) * (
                    d2g_sym[s_i][p_i][q_i][u_i] + d2g_sym[s_i][q_i][p_i][u_i] - d2g_sym[p_i][q_i][s_i][u_i]
                )
        return tot

    def _edt_2nd(p_i: int, q_i: int) -> sp.Expr:
        ric2 = sum(_dgam_2nd(m, p_i, q_i, m) - _dgam_2nd(m, p_i, m, q_i) for m in range(5))
        dxi_pq = sum(
            g_sym[q_i, m] * ginv_sym[a_i, b_i] * _dgam_2nd(m, a_i, b_i, p_i)
            for m in range(5) for a_i in range(5) for b_i in range(5)
            if g_sym[q_i, m] != 0 and ginv_sym[a_i, b_i] != 0
        )
        dxi_qp = sum(
            g_sym[p_i, m] * ginv_sym[a_i, b_i] * _dgam_2nd(m, a_i, b_i, q_i)
            for m in range(5) for a_i in range(5) for b_i in range(5)
            if g_sym[p_i, m] != 0 and ginv_sym[a_i, b_i] != 0
        )
        return ric2 - sp.Rational(1, 2) * (dxi_pq + dxi_qp)

    norm_sym_eqs = [
        e2a_sym * _edt_2nd(0, 0) / (-g_sym[0, 0]),
        -e2a_sym * _edt_2nd(1, 1) / g_sym[1, 1],
        -e2a_sym * _edt_2nd(2, 2) / g_sym[2, 2],
        -e2a_sym * _edt_2nd(4, 4) / g_sym[4, 4],
        -2 * _edt_2nd(1, 4),
    ]
    g11_sym = sp.cancel(e2a_sym * ginv_sym[1, 1])
    g44_sym = sp.cancel(e2a_sym * ginv_sym[4, 4])
    g14_sym = sp.cancel(e2a_sym * ginv_sym[1, 4])
    sym_principal_exact = True
    for eq_i, eq_expr in enumerate(norm_sym_eqs):
        for f_j, nm in enumerate(f_names5):
            urr_s, uzz_s, urz_s = sym_d2[nm]
            c_rr = sp.cancel(sp.diff(eq_expr, urr_s))
            c_zz = sp.cancel(sp.diff(eq_expr, uzz_s))
            c_rz = sp.cancel(sp.diff(eq_expr, urz_s))
            if eq_i == f_j:
                if sp.cancel(c_rr - g11_sym) != 0 or sp.cancel(c_zz - g44_sym) != 0 or sp.cancel(c_rz - 2 * g14_sym) != 0:
                    sym_principal_exact = False
            else:
                if c_rr != 0 or c_zz != 0 or c_rz != 0:
                    sym_principal_exact = False

    # (b) & (c) Prescribed off-shell jet check (38 digits) for all 8 coupled nonzero-kap5
    #           Weyl-frame (alp_f=3/10) + Stage-A V(sig) + Q-ball + variational BI (eps_reg=1e-4)
    #           equations AND radial-component covariant divergence nabla_M T^M_r = EOMs.
    r0_q, z0_q = sp.Rational(23, 10), sp.Rational(7, 5)
    r0_n = float(r0_q)
    dr_s = r_s - r0_q
    dz_s = z_s - z0_q
    pt_2d = {r_s: r0_q, z_s: z0_q}
    pt_rzt = {r_s: r0_q, z_s: z0_q, th_s: sp.pi / 2}
    a0_poly = sp.Rational(-1, 5) - sp.Rational(1, 7) * dz_s + sp.Rational(1, 19) * (dz_s**2)
    jet_polys = {
        "a": sp.Rational(-1, 11) + sp.Rational(1, 13) * dr_s - sp.Rational(1, 17) * dz_s + sp.Rational(1, 23) * dr_s**2 - sp.Rational(1, 29) * dz_s**2 + sp.Rational(1, 31) * dr_s * dz_s,
        "b": sp.Rational(1, 13) - sp.Rational(1, 19) * dr_s + sp.Rational(1, 23) * dz_s - sp.Rational(1, 29) * dr_s**2 + sp.Rational(1, 31) * dz_s**2 - sp.Rational(1, 37) * dr_s * dz_s,
        "c": sp.Rational(1, 17) + sp.Rational(1, 23) * dr_s + sp.Rational(1, 29) * dz_s + sp.Rational(1, 31) * dr_s**2 + sp.Rational(1, 37) * dz_s**2 + sp.Rational(1, 41) * dr_s * dz_s,
        "d": sp.Rational(-1, 19) - sp.Rational(1, 29) * dr_s - sp.Rational(1, 31) * dz_s - sp.Rational(1, 37) * dr_s**2 - sp.Rational(1, 41) * dz_s**2 + sp.Rational(1, 43) * dr_s * dz_s,
        "f": sp.Rational(1, 7) + sp.Rational(1, 17) * dr_s - sp.Rational(1, 13) * dz_s + sp.Rational(1, 29) * dr_s**2 - sp.Rational(1, 23) * dz_s**2 + sp.Rational(1, 19) * dr_s * dz_s,
        "sig": sp.Rational(1, 3) + sp.Rational(1, 11) * dr_s + sp.Rational(1, 5) * dz_s - sp.Rational(1, 17) * dr_s**2 + sp.Rational(1, 19) * dz_s**2 + sp.Rational(1, 23) * dr_s * dz_s,
        "psi": sp.Rational(2, 5) - sp.Rational(1, 9) * dr_s - sp.Rational(1, 7) * dz_s + sp.Rational(1, 13) * dr_s**2 - sp.Rational(1, 17) * dz_s**2 + sp.Rational(1, 29) * dr_s * dz_s,
        "A0": sp.Rational(-1, 6) + sp.Rational(2, 9) * dr_s - sp.Rational(1, 8) * dz_s + sp.Rational(1, 15) * dr_s**2 - sp.Rational(1, 21) * dz_s**2 + sp.Rational(1, 17) * dr_s * dz_s,
    }

    e2a_jet = sp.exp(2 * a0_poly)
    g_jet = sp.Matrix([
        [-e2a_jet * sp.exp(2 * jet_polys["a"]), 0, 0, 0, 0],
        [0, e2a_jet * sp.exp(2 * jet_polys["b"]), 0, 0, e2a_jet * jet_polys["f"]],
        [0, 0, (r_s**2) * e2a_jet * sp.exp(2 * jet_polys["c"]), 0, 0],
        [0, 0, 0, (r_s**2) * e2a_jet * sp.exp(2 * jet_polys["c"]) * (sp.sin(th_s) ** 2), 0],
        [0, e2a_jet * jet_polys["f"], 0, 0, e2a_jet * sp.exp(2 * jet_polys["d"])],
    ])
    coords_c = [sp.Symbol("t_c"), r_s, th_s, sp.Symbol("ph_c"), z_s]
    g_pt = g_jet.subs(pt_rzt)
    det2_pt = g_pt[1, 1] * g_pt[4, 4] - g_pt[1, 4] ** 2
    ginv_pt = sp.zeros(5, 5)
    ginv_pt[0, 0] = 1 / g_pt[0, 0]
    ginv_pt[1, 1] = g_pt[4, 4] / det2_pt
    ginv_pt[2, 2] = 1 / g_pt[2, 2]
    ginv_pt[3, 3] = 1 / g_pt[3, 3]
    ginv_pt[4, 4] = g_pt[1, 1] / det2_pt
    ginv_pt[1, 4] = -g_pt[1, 4] / det2_pt
    ginv_pt[4, 1] = ginv_pt[1, 4]
    dg_pt = [[[sp.diff(g_jet[i, j], coords_c[m]).subs(pt_rzt) for m in range(5)] for j in range(5)] for i in range(5)]
    d2g_pt = [[[[sp.diff(g_jet[i, j], coords_c[m], coords_c[n]).subs(pt_rzt) for n in range(5)] for m in range(5)] for j in range(5)] for i in range(5)]
    dginv_pt = [
        [
            [
                -sum(ginv_pt[a_i, b_i] * dg_pt[b_i][c_i][m] * ginv_pt[c_i, d_i] for b_i in range(5) for c_i in range(5))
                for m in range(5)
            ]
            for d_i in range(5)
        ]
        for a_i in range(5)
    ]
    glow_pt = [
        [[sp.Rational(1, 2) * (dg_pt[s_i][p_i][q_i] + dg_pt[s_i][q_i][p_i] - dg_pt[p_i][q_i][s_i]) for q_i in range(5)] for p_i in range(5)]
        for s_i in range(5)
    ]
    dglow_pt = [
        [
            [
                [sp.Rational(1, 2) * (d2g_pt[s_i][p_i][q_i][u_i] + d2g_pt[s_i][q_i][p_i][u_i] - d2g_pt[p_i][q_i][s_i][u_i]) for u_i in range(5)]
                for q_i in range(5)
            ]
            for p_i in range(5)
        ]
        for s_i in range(5)
    ]
    gam_pt = [[[sum(ginv_pt[m, s_i] * glow_pt[s_i][p_i][q_i] for s_i in range(5)) for q_i in range(5)] for p_i in range(5)] for m in range(5)]
    dgam_pt = [
        [
            [
                [sum(dginv_pt[m][s_i][u_i] * glow_pt[s_i][p_i][q_i] + ginv_pt[m, s_i] * dglow_pt[s_i][p_i][q_i][u_i] for s_i in range(5)) for u_i in range(5)]
                for q_i in range(5)
            ]
            for p_i in range(5)
        ]
        for m in range(5)
    ]
    ric_pt = sp.zeros(5, 5)
    for p_i in range(5):
        for q_i in range(5):
            val = sp.Integer(0)
            for m in range(5):
                val += dgam_pt[m][p_i][q_i][m] - dgam_pt[m][p_i][m][q_i]
                for s_i in range(5):
                    val += gam_pt[m][m][s_i] * gam_pt[s_i][p_i][q_i] - gam_pt[m][q_i][s_i] * gam_pt[s_i][p_i][m]
            ric_pt[p_i, q_i] = val

    gbar_jet = sp.diag(-e2a_jet, e2a_jet, (r_s**2) * e2a_jet, (r_s**2) * e2a_jet * (sp.sin(th_s) ** 2), e2a_jet)
    gbar_inv = sp.diag(*[1 / gbar_jet[i, i] for i in range(5)])
    dgbar = [[[sp.diff(gbar_jet[i, j], coords_c[m]) for m in range(5)] for j in range(5)] for i in range(5)]
    gbar_gam = [
        [[sp.Rational(1, 2) * gbar_inv[m, m] * (dgbar[m][p_i][q_i] + dgbar[m][q_i][p_i] - dgbar[p_i][q_i][m]) for q_i in range(5)] for p_i in range(5)]
        for m in range(5)
    ]
    gbar_pt = [[[gbar_gam[m][p_i][q_i].subs(pt_rzt) for q_i in range(5)] for p_i in range(5)] for m in range(5)]
    dgbar_pt = [[[[sp.diff(gbar_gam[m][p_i][q_i], coords_c[u_i]).subs(pt_rzt) for u_i in range(5)] for q_i in range(5)] for p_i in range(5)] for m in range(5)]
    xi_up_pt = [sum(ginv_pt[p_i, q_i] * (gam_pt[m][p_i][q_i] - gbar_pt[m][p_i][q_i]) for p_i in range(5) for q_i in range(5)) for m in range(5)]
    dxi_up_pt = [
        [
            sum(
                dginv_pt[p_i][q_i][u_i] * (gam_pt[m][p_i][q_i] - gbar_pt[m][p_i][q_i])
                + ginv_pt[p_i, q_i] * (dgam_pt[m][p_i][q_i][u_i] - dgbar_pt[m][p_i][q_i][u_i])
                for p_i in range(5) for q_i in range(5)
            )
            for u_i in range(5)
        ]
        for m in range(5)
    ]
    xi_dn_pt = [sum(g_pt[q_i, m] * xi_up_pt[m] for m in range(5)) for q_i in range(5)]
    dxi_dn_pt = [[sum(dg_pt[q_i][m][p_i] * xi_up_pt[m] + g_pt[q_i, m] * dxi_up_pt[m][p_i] for m in range(5)) for p_i in range(5)] for q_i in range(5)]
    dt_pt = sp.zeros(5, 5)
    for p_i in range(5):
        for q_i in range(5):
            nab_pq = dxi_dn_pt[q_i][p_i] - sum(gam_pt[m][p_i][q_i] * xi_dn_pt[m] for m in range(5))
            nab_qp = dxi_dn_pt[p_i][q_i] - sum(gam_pt[m][q_i][p_i] * xi_dn_pt[m] for m in range(5))
            dt_pt[p_i, q_i] = sp.Rational(1, 2) * (nab_pq + nab_qp)

    # Exact rational 1D Weyl-frame + Stage-A functions around s0 = 1/3 (fast exact 1st-order Taylor jets)
    kap5_r = sp.Rational(9, 20)
    lam5_r = sp.Rational(-3, 100)
    eps_bg_r = sp.Rational(2, 25)
    alp_r = sp.Rational(3, 10)
    eps_reg_r = sp.Rational(1, 10000)
    xb_r = sp.Rational(2, 5)
    cgm_r = sp.Rational(1, 4)
    q_r = sp.Rational(9, 20)
    om_r = sp.Rational(4, 5)
    bb_r = sp.Rational(3, 2)
    mext_r = sp.Rational(3, 20)

    def _sp_j72(a_expr: sp.Expr) -> sp.Expr:
        sa = sp.sqrt(a_expr)
        return sp.sqrt(sp.pi) * sp.exp(-2 * sa) * (sp.Rational(3, 4) + sp.Rational(3, 2) * sa + a_expr)

    s_1d = sp.Symbol("s_1d", positive=True)
    u_1d = s_1d**2
    v1_1d = -2 * (_sp_j72(sp.Rational(1, 4) + 4 * u_1d) - _sp_j72(sp.Rational(1, 4))) + 2 * (_sp_j72(sp.Rational(1, 4) + u_1d) - _sp_j72(sp.Rational(1, 4)))
    v1_xb_sp = v1_1d.subs(s_1d, sp.sqrt(xb_r))
    dv1_xb_sp = sp.diff(v1_1d, u_1d).subs(s_1d, sp.sqrt(xb_r)) if False else (sp.diff(v1_1d, s_1d) / (2 * s_1d)).subs(s_1d, sp.sqrt(xb_r))
    c4_sp = (v1_xb_sp - xb_r * dv1_xb_sp) / (xb_r**2)
    c2_sp = (xb_r * dv1_xb_sp - 2 * v1_xb_sp) / xb_r
    v_stagea_1d = v1_1d + c2_sp * u_1d + c4_sp * (u_1d**2) + eps_bg_r * ((1 - u_1d / xb_r) ** 2)
    z4_1d_s = (1 - u_1d / xb_r) ** 2
    z4_em_1d_s = z4_1d_s + eps_reg_r
    fs_1d_s = 1 + alp_r * z4_1d_s
    rf_1d_s = sp.diff(fs_1d_s, s_1d) / fs_1d_s
    k_1d_s = 1 / fs_1d_s + (sp.Rational(4, 9) / kap5_r) * (rf_1d_s**2)
    ue_1d_s = (v_stagea_1d + lam5_r) * (fs_1d_s ** sp.Rational(-5, 3))

    s_val0 = jet_polys["sig"].subs(pt_2d)
    ds_jet = jet_polys["sig"] - s_val0

    def _jet1_1d(expr_1d: sp.Expr) -> sp.Expr:
        v0 = expr_1d.subs(s_1d, s_val0).evalf(38)
        v1 = sp.diff(expr_1d, s_1d).subs(s_1d, s_val0).evalf(38)
        return v0 + v1 * ds_jet

    k_j = _jet1_1d(k_1d_s)
    dk_j0 = sp.diff(k_1d_s, s_1d).subs(s_1d, s_val0).evalf(38)
    ue_j = _jet1_1d(ue_1d_s)
    due_j0 = sp.diff(ue_1d_s, s_1d).subs(s_1d, s_val0).evalf(38)
    z4_j = _jet1_1d(z4_1d_s)
    z4_em_j = _jet1_1d(z4_em_1d_s)
    fs_j = _jet1_1d(fs_1d_s)
    dz4_j0 = sp.diff(z4_1d_s, s_1d).subs(s_1d, s_val0).evalf(38)
    dfs_j0 = sp.diff(fs_1d_s, s_1d).subs(s_1d, s_val0).evalf(38)

    sig_j, psi_j, ael_j = jet_polys["sig"], jet_polys["psi"], jet_polys["A0"]
    g_j_num = g_jet.subs(th_s, sp.pi / 2)
    det2_j = g_j_num[1, 1] * g_j_num[4, 4] - g_j_num[1, 4] ** 2
    ginv_j_num = sp.zeros(5, 5)
    ginv_j_num[0, 0] = 1 / g_j_num[0, 0]
    ginv_j_num[1, 1] = g_j_num[4, 4] / det2_j
    ginv_j_num[2, 2] = 1 / g_j_num[2, 2]
    ginv_j_num[3, 3] = 1 / g_j_num[3, 3]
    ginv_j_num[4, 4] = g_j_num[1, 1] / det2_j
    ginv_j_num[1, 4] = -g_j_num[1, 4] / det2_j
    ginv_j_num[4, 1] = ginv_j_num[1, 4]
    sqg_j_num = sp.sqrt(-g_j_num[0, 0] * g_j_num[2, 2] * g_j_num[3, 3] * det2_j)

    ar_j, az_j = sp.diff(ael_j, r_s), sp.diff(ael_j, z_s)
    sr_j, sz_j = sp.diff(sig_j, r_s), sp.diff(sig_j, z_s)
    pr_j, pz_j = sp.diff(psi_j, r_s), sp.diff(psi_j, z_s)
    einv2_j = -ginv_j_num[0, 0] * (ginv_j_num[1, 1] * (ar_j**2) + ginv_j_num[4, 4] * (az_j**2) + 2 * ginv_j_num[1, 4] * ar_j * az_j)
    dbi_j = 1 - (fs_j ** sp.Rational(4, 3)) * einv2_j / (bb_r**2)
    om_eff_j = om_r + q_r * ael_j
    p2_j = psi_j**2
    vqb_j = p2_j - sp.Rational(5, 4) * (p2_j**2) + sp.Rational(1, 2) * (p2_j**3)
    dvqb_j = 1 - sp.Rational(5, 2) * p2_j + sp.Rational(3, 2) * (p2_j**2)
    kin_sig_j = ginv_j_num[1, 1] * (sr_j**2) + ginv_j_num[4, 4] * (sz_j**2) + 2 * ginv_j_num[1, 4] * sr_j * sz_j
    kin_psi_j = ginv_j_num[0, 0] * (om_eff_j**2) * p2_j + ginv_j_num[1, 1] * (pr_j**2) + ginv_j_num[4, 4] * (pz_j**2) + 2 * ginv_j_num[1, 4] * pr_j * pz_j
    ff_map = {
        (0, 0): ginv_j_num[1, 1] * (ar_j**2) + ginv_j_num[4, 4] * (az_j**2) + 2 * ginv_j_num[1, 4] * ar_j * az_j,
        (1, 1): ginv_j_num[0, 0] * (ar_j**2),
        (4, 4): ginv_j_num[0, 0] * (az_j**2),
        (1, 4): ginv_j_num[0, 0] * ar_j * az_j,
        (4, 1): ginv_j_num[0, 0] * ar_j * az_j,
    }
    ds_v = [0, sr_j, 0, 0, sz_j]
    dp_v = [0, pr_j, 0, 0, pz_j]

    def _t_tot_dn(m_i: int, n_i: int) -> sp.Expr:
        t_sig = k_j * ds_v[m_i] * ds_v[n_i] - g_j_num[m_i, n_i] * (sp.Rational(1, 2) * k_j * kin_sig_j + ue_j)
        t_psi = 2 * cgm_r * z4_j * dp_v[m_i] * dp_v[n_i] - cgm_r * g_j_num[m_i, n_i] * (z4_j * (kin_psi_j + vqb_j) + (mext_r**2) * p2_j)
        if m_i == 0 and n_i == 0:
            t_psi += 2 * cgm_r * z4_j * (om_eff_j**2) * p2_j
        t_bi = z4_em_j * (
            (fs_j ** sp.Rational(-1, 3) / sp.sqrt(dbi_j)) * ff_map.get((m_i, n_i), sp.Integer(0))
            + g_j_num[m_i, n_i] * (bb_r**2) * (fs_j ** sp.Rational(-5, 3)) * (1 - sp.sqrt(dbi_j))
        )
        return t_sig + t_psi + t_bi

    def _d_r_at_pt(expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr.subs(z_s, z0_q), r_s).subs(r_s, r0_q)

    def _d_z_at_pt(expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr.subs(r_s, r0_q), z_s).subs(z_s, z0_q)

    sqg_at_pt = sqg_j_num.subs(pt_2d)
    t_dn_pt = sp.zeros(5, 5)
    for m_i, n_i in ((0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (1, 4), (4, 1)):
        t_dn_pt[m_i, n_i] = _t_tot_dn(m_i, n_i).subs(pt_2d).evalf(38)
    ginv_pt2 = ginv_j_num.subs(pt_2d).evalf(38)
    t_tr_pt = sum(ginv_pt2[m_i, n_i] * t_dn_pt[m_i, n_i] for m_i in range(5) for n_i in range(5))
    g_pt_num = g_j_num.subs(pt_2d).evalf(38)
    s_rhs_pt = 3 * kap5_r * (t_dn_pt - sp.Rational(1, 3) * g_pt_num * t_tr_pt)
    edt_full_pt = ric_pt.evalf(38) - dt_pt.evalf(38) - s_rhs_pt
    e2a_pt = e2a_jet.subs(pt_2d).evalf(38)

    # Full coupled EOMs at pt_2d
    w_em_j = z4_em_j * (fs_j ** sp.Rational(-1, 3)) * (-ginv_j_num[0, 0]) / sp.sqrt(dbi_j)
    flux_r_j = sqg_j_num * w_em_j * (ginv_j_num[1, 1] * ar_j + ginv_j_num[1, 4] * az_j)
    flux_z_j = sqg_j_num * w_em_j * (ginv_j_num[4, 1] * ar_j + ginv_j_num[4, 4] * az_j)
    e_a0_raw_pt = (
        (_d_r_at_pt(flux_r_j) + _d_z_at_pt(flux_z_j)) / sqg_at_pt
        + (2 * cgm_r * z4_j * q_r * ginv_j_num[0, 0] * om_eff_j * p2_j).subs(pt_2d)
    ).evalf(38)
    div_ksig_pt = (
        _d_r_at_pt(sqg_j_num * k_j * (ginv_j_num[1, 1] * sr_j + ginv_j_num[1, 4] * sz_j))
        + _d_z_at_pt(sqg_j_num * k_j * (ginv_j_num[4, 1] * sr_j + ginv_j_num[4, 4] * sz_j))
    ) / sqg_at_pt
    dlbi_dsig_pt = (
        -dz4_j0 * (bb_r**2) * (fs_j ** sp.Rational(-5, 3)) * (sp.sqrt(dbi_j) - 1)
        + z4_em_j * dfs_j0 * (
            sp.Rational(5, 3) * (bb_r**2) * (fs_j ** sp.Rational(-8, 3)) * (sp.sqrt(dbi_j) - 1)
            + sp.Rational(2, 3) * (fs_j ** sp.Rational(-4, 3)) * einv2_j / sp.sqrt(dbi_j)
        )
    ).subs(pt_2d)
    e_sig_raw_pt = (
        div_ksig_pt
        - sp.Rational(1, 2) * dk_j0 * kin_sig_j.subs(pt_2d)
        - due_j0
        - cgm_r * dz4_j0 * (kin_psi_j + vqb_j).subs(pt_2d)
        + dlbi_dsig_pt
    ).evalf(38)
    e_psi_raw_pt = (
        (
            _d_r_at_pt(sqg_j_num * z4_j * (ginv_j_num[1, 1] * pr_j + ginv_j_num[1, 4] * pz_j))
            + _d_z_at_pt(sqg_j_num * z4_j * (ginv_j_num[4, 1] * pr_j + ginv_j_num[4, 4] * pz_j))
        )
        / sqg_at_pt
        + ((z4_j * (-ginv_j_num[0, 0] * (om_eff_j**2) - dvqb_j) - (mext_r**2)) * psi_j).subs(pt_2d)
    ).evalf(38)

    # Radial-component off-shell covariant stress divergence check at the prescribed jet:
    # nabla_M T^M_r = e_sig_raw * sig_r + 2 c_gm e_psi_raw * psi_r - e_a0_raw * A0_r (z-component not checked)
    t_dn_11 = _t_tot_dn(1, 1)
    t_dn_41 = _t_tot_dn(4, 1)
    t_mix_11 = ginv_j_num[1, 1] * t_dn_11 + ginv_j_num[1, 4] * t_dn_41
    t_mix_41 = ginv_j_num[4, 1] * t_dn_11 + ginv_j_num[4, 4] * t_dn_41
    t_up_pt = ginv_pt2 * t_dn_pt * ginv_pt2
    dg_r_pt = sp.Matrix([[_d_r_at_pt(g_j_num[p_i, q_i]).evalf(38) for q_i in range(5)] for p_i in range(5)])
    div_t_r_pt = (
        (_d_r_at_pt(sqg_j_num * t_mix_11) + _d_z_at_pt(sqg_j_num * t_mix_41)) / sqg_at_pt
        - sp.Rational(1, 2) * sum(t_up_pt[p_i, q_i] * dg_r_pt[p_i, q_i] for p_i in range(5) for q_i in range(5))
    ).evalf(38)
    cons_rhs_pt = (
        e_sig_raw_pt * sr_j.subs(pt_2d) + 2 * cgm_r * e_psi_raw_pt * pr_j.subs(pt_2d) - e_a0_raw_pt * ar_j.subs(pt_2d)
    ).evalf(38)
    cons_err = abs(float(div_t_r_pt - cons_rhs_pt))

    # Full 8-equation NumPy-vs-SymPy check with nonzero kap5=0.45, alp_f=0.30, eps_em_reg=1e-4.
    np_fdict: dict[str, tuple[np.ndarray, ...]] = {}
    for nm in ("a", "b", "c", "d", "f", "sig", "psi", "A0"):
        p_e = jet_polys[nm]
        np_fdict[nm] = tuple(
            np.array([[float(expr.subs(pt_2d).evalf(25))]], dtype=float)
            for expr in (
                p_e,
                sp.diff(p_e, r_s),
                sp.diff(p_e, z_s),
                sp.diff(p_e, r_s, 2),
                sp.diff(p_e, z_s, 2),
                sp.diff(p_e, r_s, z_s),
            )
        )
    a0_v = float(a0_poly.subs(pt_2d).evalf(25))
    a0z_v = float(sp.diff(a0_poly, z_s).subs(pt_2d).evalf(25))
    a0zz_v = float(sp.diff(a0_poly, z_s, 2).subs(pt_2d).evalf(25))
    np_full = eval_5d_conformal_bi(
        np.array([[r0_n]]),
        np.array([[a0_v]]),
        np.array([[a0z_v]]),
        np.array([[a0zz_v]]),
        float(kap5_r),
        float(lam5_r),
        float(eps_bg_r),
        float(om_r),
        1.0,
        2.5,
        1.5,
        float(mext_r),
        float(q_r),
        float(bb_r),
        float(alp_r),
        np_fdict,
        c_gm=float(cgm_r),
        use_em=True,
        eps_em_reg=float(eps_reg_r),
        need_raw=True,
    )
    sym_full_8 = [
        float((e2a_pt * edt_full_pt[0, 0] / (-g_pt_num[0, 0])).evalf(25)),
        float((-e2a_pt * edt_full_pt[1, 1] / g_pt_num[1, 1]).evalf(25)),
        float((-e2a_pt * edt_full_pt[2, 2] / g_pt_num[2, 2]).evalf(25)),
        float((-e2a_pt * edt_full_pt[4, 4] / g_pt_num[4, 4]).evalf(25)),
        float((-2 * edt_full_pt[1, 4]).evalf(25)),
        float((e2a_pt * e_sig_raw_pt).evalf(25)),
        float((e2a_pt * e_psi_raw_pt).evalf(25)),
        float(((e2a_pt**2) * e_a0_raw_pt).evalf(25)),
    ]
    np_full_8 = [float(np_full["res"][i, 0, 0]) for i in range(8)]
    full_8eq_diff = max(abs(a_v - b_v) for a_v, b_v in zip(sym_full_8, np_full_8))
    xi2_sym = float(sum(g_pt[p_i, q_i] * xi_up_pt[p_i] * xi_up_pt[q_i] for p_i in range(5) for q_i in range(5)).evalf(25))
    xi2_diff = abs(float(np_full["xi2"][0, 0]) - xi2_sym)
    e_a0_diff = abs(sym_full_8[7] - np_full_8[7])

    t4_ok = bool(
        sym_principal_exact
        and full_8eq_diff < 1e-13
        and xi2_diff < 1e-15
        and e_a0_diff < 1e-13
        and cons_err < 1e-25
    )
    results["T4_conformal_5d_einstein_deturck_and_conservation"] = {
        "passed": t4_ok,
        "verification_scope": "fully symbolic diagonal elliptic principal symbol for arbitrary (A0,a,b,c,d,f,r); 38-digit prescribed off-shell jet check for all 8 coupled nonzero-kap5 Weyl-frame+StageA+Q-ball+variational-BI (eps_reg=1e-4) equations and radial-component covariant stress divergence identity (nabla_M T^M_r only)",
        "symbolic_diagonal_principal_symbol_exact": sym_principal_exact,
        "numpy_vs_sympy_full_8eq_nonzero_kap5_diff": full_8eq_diff,
        "numpy_vs_sympy_xi2_diff": xi2_diff,
        "numpy_vs_sympy_bi_gauss_eA0_diff": e_a0_diff,
        "covariant_conservation_divT_err_nonzero_eps_reg": cons_err,
        "tested_kap5": float(kap5_r),
        "tested_alp_f": float(alp_r),
        "tested_eps_em_reg": float(eps_reg_r),
    }

    # ------------------------------------------------------------------
    # T6: Conditional Integrated 5D Metric-Throat Flare-Out Obstruction (H8)
    # ------------------------------------------------------------------
    l_s = sp.Symbol("l_s", real=True)
    a0_w = sp.Function("A0w")(w)
    phi_lw = sp.Function("Phi_lw")(l_s, w)
    r_lw = sp.Function("R_lw")(l_s, w)
    bet_lw = sp.Function("bet_lw")(l_s, w)
    g_th = sp.diag(
        -sp.exp(2 * a0_w + 2 * phi_lw),
        sp.exp(2 * a0_w),
        sp.exp(2 * a0_w) * (r_lw**2),
        sp.exp(2 * a0_w) * (r_lw**2) * (sp.sin(th_s) ** 2),
        sp.exp(2 * bet_lw),
    )
    g_th_inv = sp.diag(*[1 / g_th[i, i] for i in range(5)])
    c_th = [sp.Symbol("t_th"), l_s, th_s, sp.Symbol("ph_th"), w]
    dg_th = [[[sp.diff(g_th[i, j], c_th[m]) for m in range(5)] for j in range(5)] for i in range(5)]
    gam_th = [
        [[sp.Rational(1, 2) * g_th_inv[m, m] * (dg_th[m][p_i][q_i] + dg_th[m][q_i][p_i] - dg_th[p_i][q_i][m]) for q_i in range(5)] for p_i in range(5)]
        for m in range(5)
    ]

    def _ric_th(p_i: int, q_i: int) -> sp.Expr:
        expr = sp.Integer(0)
        for m in range(5):
            expr += sp.diff(gam_th[m][p_i][q_i], c_th[m]) - sp.diff(gam_th[m][p_i][m], c_th[q_i])
            for s_i in range(5):
                expr += gam_th[m][m][s_i] * gam_th[s_i][p_i][q_i] - gam_th[m][q_i][s_i] * gam_th[s_i][p_i][m]
        return expr

    gn_null = sp.simplify((_ric_th(0, 0) * sp.exp(-2 * a0_w - 2 * phi_lw) + _ric_th(1, 1) * sp.exp(-2 * a0_w)).subs(th_s, sp.pi / 2))
    w_th = sp.exp(4 * a0_w + phi_lw + bet_lw) * (r_lw**2)
    weighted_gn = sp.simplify(w_th * gn_null)
    area3 = sp.exp(2 * a0_w + bet_lw) * (r_lw**2)
    area3_ll = sp.diff(area3, l_s, 2)
    tot_div_w = sp.diff(sp.exp(4 * a0_w + phi_lw - bet_lw) * (r_lw**2) * sp.diff(phi_lw, w), w)
    throat_id = sp.simplify(
        (weighted_gn - (-sp.exp(phi_lw) * (area3_ll + 6 * sp.exp(2 * a0_w + bet_lw) * (sp.diff(r_lw, l_s) ** 2)) + tot_div_w))
        .subs(sp.diff(bet_lw, l_s), -2 * sp.diff(r_lw, l_s) / r_lw)
    )
    r4d_l = sp.Function("R4d")(l_s)
    mt_4d = sp.simplify((weighted_gn / w_th).subs({a0_w: 0, bet_lw: 0, phi_lw: 0, r_lw: r4d_l}).doit())
    mt_diff = sp.simplify(mt_4d - (-2 * sp.diff(r4d_l, l_s, 2) / r4d_l))
    t6_ok = bool(throat_id == 0 and mt_diff == 0)
    results["T6_5d_metric_throat_flare_out_nogo"] = {
        "passed": t6_ok,
        "conditional_hypotheses": [
            "Admissible regular static diagonal warped metric form with extremal 3-area hypersurface d_l(e^beta R^2)=0",
            "Vanishing integrated bulk boundary flux [e^{4 A0 + Phi - beta} R^2 d_w Phi]_{-oo}^{+oo} = 0",
            "Positive lapse e^Phi > 0 and positive weighted flare-out integral over w",
            "5D Null Energy Condition T_{MN} k^M k^N >= 0 applicable to the matter sector",
        ],
        "global_flare_out_total_div_identity_res": str(throat_id),
        "morris_thorne_4d_limit_diff": str(mt_diff),
        "non_flaring_pinch_loophole": "bet_ll < -2 R_ll / R_0 < 0 (requires bulk pinching to overcompensate 3-area flare)",
    }

    # ------------------------------------------------------------------
    # T7: Exact Nonlinear Komar Mass M_K = R^2 e^{a-b} a' in Areal &
    #     Isotropic Schwarzschild Gauges (H9) + Signed B07 Shear Scaling (H5)
    # ------------------------------------------------------------------
    m_s = sp.Symbol("M_s", positive=True)
    # (a) Exact nonlinear 4D Schwarzschild in areal gauge: R = r, e^{2a} = e^{-2b} = 1 - 2M/r
    r_ar = sp.Symbol("r_ar", positive=True)
    ea_ar_nl = sp.sqrt(1 - 2 * m_s / r_ar)
    eb_ar_nl = 1 / ea_ar_nl
    a_ar_nl = sp.log(ea_ar_nl)
    mms_ar_nl = sp.simplify(sp.Rational(1, 2) * r_ar * (1 - 1 / (eb_ar_nl**2)))
    mkom_ar_nl = sp.simplify((r_ar**2) * (ea_ar_nl / eb_ar_nl) * sp.diff(a_ar_nl, r_ar))
    gam_4d_ar_nl = sp.simplify(mms_ar_nl / mkom_ar_nl)

    # (b) Exact nonlinear 4D Schwarzschild in isotropic gauge:
    #     e^a = (1 - M/(2r))/(1 + M/(2r)), e^b = e^c = (1 + M/(2r))^2, R = r (1 + M/(2r))^2
    ea_iso_nl = (1 - m_s / (2 * r_s)) / (1 + m_s / (2 * r_s))
    eb_iso_nl = (1 + m_s / (2 * r_s)) ** 2
    ra_iso_nl = r_s * eb_iso_nl
    dra_iso_nl = sp.diff(ra_iso_nl, r_s)
    a_iso_nl = sp.log(ea_iso_nl)
    mms_iso_nl = sp.simplify(sp.Rational(1, 2) * ra_iso_nl * (1 - (dra_iso_nl**2) / (eb_iso_nl**2)))
    mkom_iso_nl = sp.simplify((ra_iso_nl**2) * (ea_iso_nl / eb_iso_nl) * sp.diff(a_iso_nl, r_s))
    gam_4d_iso_nl = sp.simplify(mms_iso_nl / mkom_iso_nl)

    # (c) Linearized 5D Tangherlini weak-field PPN ratio: a = -eps C/r^2, b = c = +eps C/(2 r^2)
    a_5d = -eps_p * m_s / (r_s**2)
    b_5d = eps_p * m_s / (2 * r_s**2)
    c_5d = eps_p * m_s / (2 * r_s**2)
    ra_5d = r_s * sp.exp(c_5d)
    dra_5d = sp.diff(ra_5d, r_s)
    mms_5d = sp.series(sp.Rational(1, 2) * ra_5d * (1 - sp.exp(-2 * b_5d) * (dra_5d**2)), eps_p, 0, 2).removeO()
    mkom_5d = sp.series((ra_5d**2) * sp.exp(a_5d - b_5d) * sp.diff(a_5d, r_s), eps_p, 0, 2).removeO()
    gam_5d_tang = sp.simplify(mms_5d / mkom_5d)

    # (d) Localized vs uniform-B0 EM stress-anisotropy scaling contrast (C-R2-2):
    #     Removes the uniform-B0 B07 driving source without claiming a full 2D/3D gravitational flux equation.
    p_unif_loc = int(sp.simplify(r_s * sp.diff(sp.log(sp.Integer(1)), r_s)))
    p_unif_sph = int(sp.simplify(r_s * sp.diff(sp.log(r_s**2), r_s)))
    p_coul_loc = int(sp.simplify(r_s * sp.diff(sp.log(1 / r_s**4), r_s)))
    p_coul_sph = int(sp.simplify(r_s * sp.diff(sp.log(r_s**2 / r_s**4), r_s)))
    p_dip_loc = int(sp.simplify(r_s * sp.diff(sp.log(1 / r_s**6), r_s)))
    p_dip_sph = int(sp.simplify(r_s * sp.diff(sp.log(r_s**2 / r_s**6), r_s)))
    t7_ok = bool(
        sp.simplify(mms_ar_nl - m_s) == 0
        and sp.simplify(mkom_ar_nl - m_s) == 0
        and gam_4d_ar_nl == 1
        and sp.simplify(mms_iso_nl - m_s) == 0
        and sp.simplify(mkom_iso_nl - m_s) == 0
        and gam_4d_iso_nl == 1
        and gam_5d_tang == sp.Rational(1, 2)
        and p_unif_loc == 0
        and p_unif_sph == 2
        and p_coul_loc == -4
        and p_coul_sph == -2
        and p_dip_loc == -6
        and p_dip_sph == -4
    )
    results["T7_gauge_invariant_ppn_and_em_stress_contrast"] = {
        "passed": t7_ok,
        "komar_definition": "M_K = R^2 e^{a-b} a' (exact nonlinear Komar mass; M_MS/M_K is an asymptotic weak-field PPN estimator)",
        "em_stress_scope": "localized EM stress-anisotropy radial decay vs uniform-B0 B07 driving source (does not derive a 2D/3D gravitational shear flux equation)",
        "nonlinear_schwarzschild_areal_MK": str(mkom_ar_nl),
        "nonlinear_schwarzschild_areal_MMS": str(mms_ar_nl),
        "nonlinear_schwarzschild_isotropic_MK": str(mkom_iso_nl),
        "nonlinear_schwarzschild_isotropic_MMS": str(mms_iso_nl),
        "gamma_inv_4d_nonlinear_isotropic": str(gam_4d_iso_nl),
        "gamma_inv_4d_nonlinear_areal": str(gam_4d_ar_nl),
        "gamma_inv_5d_tangherlini_weak": str(gam_5d_tang),
        "em_stress_anisotropy_powers": {
            "uniform_B0_local": p_unif_loc,
            "uniform_B0_sphere": p_unif_sph,
            "localized_coulomb_local": p_coul_loc,
            "localized_coulomb_sphere": p_coul_sph,
            "localized_dipole_local": p_dip_loc,
            "localized_dipole_sphere": p_dip_sph,
        },
    }

    all_ok = all(v["passed"] for v in results.values())
    return {
        "all_passed": all_ok,
        "passed_count": sum(1 for v in results.values() if v["passed"]),
        "total_count": len(results),
        "theorems": results,
        "runtime_s": round(time.perf_counter() - t_start, 3),
    }


# ============================================================================
# MODULE P51B HELPERS: PHYSICAL STAGE-A & ARCH2 H=8 SLABS + MULTI-DECADE GT
# ============================================================================
def _besselk_ratio_prev(nu: float, x: float) -> float:
    """Computes K_{nu-1}(x) / K_nu(x) stably and without cancellation for arbitrary nu >= 0, x > 0.

    Uses the asymptotic 5-order zero-cancellation Riccati-Debye expansion for large nu or large x
    (independently benchmarked against 50-digit mpmath across all live production endpoints):
      (y - nu)/x = x/(sq + nu) + (x/sq^2) * sum_{m=1}^5 g_m(t) / sq^{m-1},
    where sq = hypot(nu, x), t = nu / sq, and f_m(t) = (1 - t^2) g_m(t) with (1 - t^2)/x = x/sq^2.
    """
    if nu < 45.0 and x <= 500.0:
        if nu <= 2.5 or nu * math.log(max(2.0 * nu / max(x, 1e-300), 1.0)) < 500.0:
            return float(kve(nu - 1.0, x) / kve(nu, x))
        # Exact small-x continued fraction for 2.5 < nu < 45 when K_nu(x) would overflow double precision
        u = (x / (2.0 * (nu - 1.0))) * (1.0 - (x * x) / (4.0 * (nu - 1.0) * (nu - 2.0)))
        return float(u)
    sq = math.hypot(nu, x)
    t = nu / sq
    t2 = t * t
    inv_sq = 1.0 / sq
    g1 = 0.5
    g2 = -0.125 * (1.0 - 5.0 * t2)
    g3 = 0.125 * (1.0 - 12.0 * t2 + 15.0 * t2 * t2)
    g4 = -(1.0 / 128.0) * (25.0 - 531.0 * t2 + 1547.0 * (t2**2) - 1105.0 * (t2**3))
    g5 = (1.0 / 32.0) * (13.0 - 426.0 * t2 + 2124.0 * (t2**2) - 3390.0 * (t2**3) + 1695.0 * (t2**4))
    corr = (((g5 * inv_sq + g4) * inv_sq + g3) * inv_sq + g2) * inv_sq + g1
    return float(x / (sq + nu) + (x / (sq * sq)) * corr)


def _mp_besselk_ratio_prev(nu: float, x: float, dps: int = 50) -> float:
    """50-digit reference K_{nu-1}(x)/K_nu(x) via forward-stable recurrence u_k = 2k/x + 1/u_{k-1}."""
    with mp.workdps(dps):
        nu_m = mp.mpf(nu)
        x_m = mp.mpf(x)
        n_int = int(math.floor(nu))
        frac = nu_m - n_int
        if n_int <= 2:
            return float(mp.besselk(nu_m - 1, x_m) / mp.besselk(nu_m, x_m))
        # Start at k0 = frac + 1 where K_{frac+1}/K_{frac} is safely evaluated in 50-digit mpmath
        u = mp.besselk(frac + 1, x_m) / mp.besselk(frac, x_m)
        for k_step in range(1, n_int):
            u = (2 * (frac + k_step)) / x_m + 1 / u
        return float(1 / u)


def solve_physical_stage_a_slab(n_half: int = 401) -> dict[str, Any]:
    loop_pref = (4.0 * math.pi) ** (-2.5)
    scale_w = (4.0 * math.pi) ** 1.25
    l_dom = 10.0 * scale_w
    eps_red = 2.5e-3
    j52_x0 = _j_funcs(np.array([STAGEA_X0]))[1][0]
    m5_phys_single = j52_x0 * loop_pref
    m5_phys_tot = 35.0 * (20.0**3) * m5_phys_single
    kap5_phys = 1.0 / (3.0 * m5_phys_tot)

    ops = build_grid_ops_w(n_half, l_dom)
    w = ops["w"]
    d1, d2, ci, iw = ops["d1_o"], ops["d2_o"], ops["ci"], ops["iw"]
    s = STAGEA_SB * 0.5 * (np.tanh(0.8 * (w / scale_w - 2.0)) + np.tanh(0.8 * (w / scale_w + 2.0)))
    s[0] = 0.0
    m_e2 = float(_stagea_u_all(np.array([STAGEA_SB]), eps_red, pref=loop_pref)[2][0])

    def _eval_res(sv: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, float, np.ndarray]:
        sp1_ = d1 @ sv
        sp2_ = d2 @ sv
        _, du_, d2u_ = _stagea_u_all(sv, eps_red, pref=loop_pref)
        ap_ = -kap5_phys * (ci @ (sp1_**2))
        k_ads_ = float(-ap_[-1])
        sq_b_ = math.sqrt(4.0 * k_ads_**2 + m_e2)
        beta_ = -2.0 * k_ads_ + sq_b_
        res_ = sp2_ + 4.0 * ap_ * sp1_ - du_
        res_[0] = sv[0]
        res_[-1] = sp1_[-1] + beta_ * (sv[-1] - STAGEA_SB)
        return res_, sp1_, sp2_, ap_, k_ads_, sq_b_, beta_, d2u_

    ode_converged = False
    newton_iters = 0
    for it in range(60):
        res, sp1, sp2, ap, k_ads, sq_b, beta, d2u = _eval_res(s)
        newton_iters = it
        if float(np.max(np.abs(res))) < 1e-12:
            ode_converged = True
            break
        jac = d2 - np.diag(d2u) + (4.0 * ap)[:, None] * d1
        d_ap = -kap5_phys * (ci @ ((2.0 * sp1)[:, None] * d1))
        jac += (4.0 * sp1)[:, None] * d_ap
        jac[0, :] = 0.0
        jac[0, 0] = 1.0
        d_beta = (-2.0 + 4.0 * k_ads / sq_b) * (-d_ap[-1, :])
        jac[-1, :] = d1[-1, :] + (s[-1] - STAGEA_SB) * d_beta
        jac[-1, -1] += beta
        s = s - np.linalg.solve(jac, res)
        s[0] = 0.0

    # Recompute final residual directly on the final iterate s
    res, sp1, sp2, ap, k_ads, _, beta, _ = _eval_res(s)
    ode_resid = float(np.max(np.abs(res)))
    ode_converged = bool(ode_converged or ode_resid < 1e-12)
    a_vec = ci @ ap
    lam5 = -2.0 * (k_ads**2) / kap5_phys
    e2a = np.exp(2.0 * a_vec)
    i_tot_box = float(2.0 * (iw @ e2a))
    i_tot_tail = float(e2a[-1] / k_ads)
    i_tot = i_tot_box + i_tot_tail
    sig_ge = float(2.0 * (iw @ (sp1**2)))
    h_grad_e = float(4.0 * (iw @ (w * sp1**2)) / sig_ge)
    z4_vec = (1.0 - (s**2) / STAGEA_XB) ** 2
    i_gam = float(2.0 * (iw @ z4_vec) + 2.0 * z4_vec[-1] / (2.0 * beta))
    return {
        "name": "StageA_MinimalEH_Physical",
        "w": w,
        "h": ops["h"],
        "iw": iw,
        "ops": ops,
        "s": s,
        "sp": sp1,
        "r_can": sp1.copy(),
        "rp_can": sp2.copy(),
        "a_vec": a_vec,
        "ap": ap,
        "f_vec": np.ones_like(w),
        "k_vec": np.ones_like(w),
        "kap5": kap5_phys,
        "k_ads": k_ads,
        "l_ads": 1.0 / k_ads,
        "lam5": lam5,
        "beta_ext": beta,
        "i_tot": i_tot,
        "i_gam": i_gam,
        "h_grad_e": h_grad_e,
        "ode_resid": ode_resid,
        "ode_converged": ode_converged,
        "ode_newton_iters": int(newton_iters),
        "action_norm_factor_cphi": 1.0,
        "w_gam": z4_vec,
    }


def solve_physical_arch2_h8_slab(stage_c_data: dict[str, Any], n_half: int = 401) -> dict[str, Any]:
    """Solves exact Stage-C Arch2 H=8 unified-Z4 non-minimal slab (full K_cov and U_E).

    Requires verified Stage-C reference parameters passed explicitly from main() (fail-closed, M15).
    """
    sc = stage_c_data["suite_b_metrics"]["slab"]
    kap5_a = float(sc["kap5"])
    alpha_a = float(sc["alphaInd"])
    eps_a = float(sc["eps"])
    c_phi_action_norm = float(sc["arch2ActionNormFactorCPhi"])

    cw_cf, cw_cb, cw_y, cw_xb, l_dom = 1.0, 0.2, 3.0, 0.4, 20.0
    cw_sb = math.sqrt(cw_xb)
    _, f5_b, f7_b = _i_half_vec(np.array([cw_xb]))
    _, b5_b, b7_b = _i_half_vec(np.array([cw_y**2 * cw_xb]))
    rhs1 = -(cw_cf * (f7_b[0] - 0.4) - cw_cb * (b7_b[0] - 0.4))
    rhs2 = cw_cf * f5_b[0] - cw_cb * (cw_y**2) * b5_b[0]
    cw_a4 = (rhs2 * cw_xb - rhs1) / (cw_xb**2)
    cw_a2 = rhs2 - 2.0 * cw_a4 * cw_xb

    def _vcw_all(sv: np.ndarray, eps_v: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        x = sv * sv
        f3, f5, f7 = _i_half_vec(x)
        b3, b5, b7 = _i_half_vec((cw_y**2) * x)
        v = cw_a2 * x + cw_a4 * (x**2) + cw_cf * (f7 - 0.4) - cw_cb * (b7 - 0.4) + eps_v * ((1.0 - x / cw_xb) ** 2)
        dvdx = cw_a2 + 2.0 * cw_a4 * x - cw_cf * f5 + cw_cb * (cw_y**2) * b5 - (2.0 * eps_v / cw_xb) * (1.0 - x / cw_xb)
        d2vdx2 = 2.0 * cw_a4 + cw_cf * f3 - cw_cb * (cw_y**4) * b3 + 2.0 * eps_v / (cw_xb**2)
        return v, 2.0 * sv * dvdx, 2.0 * dvdx + 4.0 * x * d2vdx2

    ops = build_grid_ops_w(n_half, l_dom)
    w = ops["w"]
    d1, d2, ci, iw = ops["d1_o"], ops["d2_o"], ops["ci"], ops["iw"]
    s = cw_sb * 0.5 * (np.tanh(0.8 * (w - 4.0)) + np.tanh(0.8 * (w + 4.0)))
    s[0] = 0.0
    d2v_sb = float(_vcw_all(np.array([cw_sb]), eps_a)[2][0])

    def _f_all(sv: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        u = 1.0 - (sv**2) / cw_xb
        fv = 1.0 + alpha_a * (u**2)
        dfv = -4.0 * alpha_a * (sv / cw_xb) * u
        d2fv = (-4.0 * alpha_a / cw_xb) * (1.0 - 3.0 * (sv**2) / cw_xb)
        d3fv = (24.0 * alpha_a / (cw_xb**2)) * sv
        return fv, dfv, d2fv, d3fv

    def _k_all(sv: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        fv, dfv, d2fv, d3fv = _f_all(sv)
        rv = dfv / fv
        drv = (d2fv * fv - dfv**2) / (fv**2)
        d2rv = (d3fv * (fv**2) - 3.0 * d2fv * dfv * fv + 2.0 * (dfv**3)) / (fv**3)
        kv = 1.0 / fv + (4.0 / (9.0 * kap5_a)) * (rv**2)
        dkv = -dfv / (fv**2) + (8.0 / (9.0 * kap5_a)) * rv * drv
        d2kv = -(d2fv * fv - 2.0 * (dfv**2)) / (fv**3) + (8.0 / (9.0 * kap5_a)) * (drv**2 + rv * d2rv)
        return kv, dkv, d2kv

    def _eval_res(sv: np.ndarray) -> tuple[Any, ...]:
        sp1_ = d1 @ sv
        sp2_ = d2 @ sv
        kv_, dkv_, d2kv_ = _k_all(sv)
        fv_, dfv_, d2fv_, _ = _f_all(sv)
        ap_ = -kap5_a * (ci @ (kv_ * (sp1_**2)))
        k_ads_ = float(-ap_[-1])
        lam5_ = -2.0 * (k_ads_**2) / kap5_a
        vr_, dvr_, d2vr_ = _vcw_all(sv, eps_a)
        vtot_ = vr_ + lam5_
        due_ = dvr_ * (fv_ ** (-5.0 / 3.0)) - (5.0 / 3.0) * vtot_ * dfv_ * (fv_ ** (-8.0 / 3.0))
        m_e2_ = d2v_sb - (40.0 / 3.0) * alpha_a * lam5_ / cw_xb
        sq_b_ = math.sqrt(4.0 * k_ads_**2 + max(m_e2_, 1e-12))
        beta_ = -2.0 * k_ads_ + sq_b_
        res_ = kv_ * sp2_ + 0.5 * dkv_ * (sp1_**2) + 4.0 * ap_ * kv_ * sp1_ - due_
        res_[0] = sv[0]
        res_[-1] = sp1_[-1] + beta_ * (sv[-1] - cw_sb)
        return res_, sp1_, sp2_, kv_, dkv_, d2kv_, fv_, dfv_, d2fv_, ap_, k_ads_, lam5_, vtot_, dvr_, d2vr_, sq_b_, beta_

    ode_converged = False
    newton_iters = 0
    for it in range(60):
        res, sp1, sp2, kv, dkv, d2kv, fv, dfv, d2fv, ap, k_ads, lam5, vtot, dvr, d2vr, sq_b, beta = _eval_res(s)
        newton_iters = it
        if float(np.max(np.abs(res))) < 1e-12:
            ode_converged = True
            break
        d2ue_ds = (
            d2vr * (fv ** (-5.0 / 3.0))
            - (10.0 / 3.0) * dvr * dfv * (fv ** (-8.0 / 3.0))
            - (5.0 / 3.0) * vtot * d2fv * (fv ** (-8.0 / 3.0))
            + (40.0 / 9.0) * vtot * (dfv**2) * (fv ** (-11.0 / 3.0))
        )
        d2ue_dlam = -(5.0 / 3.0) * dfv * (fv ** (-8.0 / 3.0))
        jac = (
            kv[:, None] * d2
            + np.diag(dkv * sp2 + 0.5 * d2kv * (sp1**2) + 4.0 * ap * dkv * sp1 - d2ue_ds)
            + (dkv * sp1 + 4.0 * ap * kv)[:, None] * d1
        )
        d_q = np.diag(dkv * (sp1**2)) + (2.0 * kv * sp1)[:, None] * d1
        d_ap = -kap5_a * (ci @ d_q)
        d_kads = -d_ap[-1, :]
        d_lam5 = -(4.0 * k_ads / kap5_a) * d_kads
        jac += (4.0 * kv * sp1)[:, None] * d_ap - np.outer(d2ue_dlam, d_lam5)
        d_beta = (-2.0 + 4.0 * k_ads / sq_b) * d_kads + (-(20.0 / 3.0) * (alpha_a / cw_xb) / sq_b) * d_lam5
        jac[0, :] = 0.0
        jac[0, 0] = 1.0
        jac[-1, :] = d1[-1, :] + (s[-1] - cw_sb) * d_beta
        jac[-1, -1] += beta
        s = s - np.linalg.solve(jac, res)
        s[0] = 0.0

    # Recompute final residual directly on the final iterate s
    res, sp1, sp2, kv, dkv, _, fv, _, _, ap, k_ads, lam5, _, _, _, _, beta = _eval_res(s)
    ode_resid = float(np.max(np.abs(res)))
    ode_converged = bool(ode_converged or ode_resid < 1e-12)
    a_vec = ci @ ap
    e2a = np.exp(2.0 * a_vec)
    i_tot = float(2.0 * (iw @ e2a) + e2a[-1] / k_ads)
    sig_ge = float(2.0 * (iw @ (kv * sp1**2)))
    h_grad_e = float(4.0 * (iw @ (w * kv * sp1**2)) / sig_ge)
    r_can = np.sqrt(kv) * sp1
    rp_can = np.sqrt(kv) * sp2 + 0.5 * (dkv / np.sqrt(kv)) * (sp1**2)
    z4_vec = (1.0 - (s**2) / cw_xb) ** 2
    w_gam = z4_vec * (fv ** (-1.0 / 3.0))
    i_gam = float(2.0 * (iw @ w_gam) + 2.0 * w_gam[-1] / (2.0 * beta))
    return {
        "name": "Arch2_H8_UnifiedZ4_Physical",
        "w": w,
        "h": ops["h"],
        "iw": iw,
        "ops": ops,
        "s": s,
        "sp": sp1,
        "r_can": r_can,
        "rp_can": rp_can,
        "a_vec": a_vec,
        "ap": ap,
        "f_vec": fv,
        "k_vec": kv,
        "kap5": kap5_a,
        "alpha_ind": alpha_a,
        "k_ads": k_ads,
        "l_ads": 1.0 / k_ads,
        "lam5": lam5,
        "beta_ext": beta,
        "i_tot": i_tot,
        "i_gam": i_gam,
        "h_grad_e": h_grad_e,
        "ode_resid": ode_resid,
        "ode_converged": ode_converged,
        "ode_newton_iters": int(newton_iters),
        "action_norm_factor_cphi": c_phi_action_norm,
        "w_gam": w_gam,
    }


def solve_multidecade_gt_on_slab(
    slab: dict[str, Any],
    unwarped_control: bool = False,
    compute_arch2_decades: bool = False,
) -> dict[str, Any]:
    """
    Exact Schur-complement (k, w) + Filon real-space Garriga-Tanaka solver on a live 1D slab.
    - Evaluates BOTH exact conserved 5D linear source closures (T1 Bianchi identity, M13):
        Closure A: transverse normal tension p_w(w) = e^{-4A} int_w^L e^{4A} A' rho du (J_sig = 0);
        Closure B: scalar-coupled confinement J_sig(w) = -A' rho / sig0' (p_w = 0).
    - Differentiates dh_full directly (M5) to avoid k^{-2} Schur cancellation.
    - When unwarped_control=True, solves the RAW coupled 2N x 2N flat-5D Einstein system for
      (Phi, Psi) with exterior Robin BCs (M12; zero hardcoded gamma=1/2 or S=-(2/3)hT).
    - Solves the actual closed-form frozen constraint ODE S_frz(w) and substitutes it into
      E^w_w|_{dsig=0} (H1).
    - Performs Filon k-grid refinement (560 vs 1120 points across all evaluation radii,
      all five Arch2 decades, and both conserved closures) and measures GT coefficients.
    """
    w = slab["w"]
    h = slab["h"]
    n = len(w)
    kap5 = slab["kap5"]
    a_vec = np.zeros_like(w) if unwarped_control else slab["a_vec"]
    ap = np.zeros_like(w) if unwarped_control else slab["ap"]
    k_ads = 0.0 if unwarped_control else slab["k_ads"]
    l_ads_ref = slab["l_ads"]
    i_tot = slab["i_tot"]
    r_can = slab["r_can"]
    rp_can = slab["rp_can"]
    beta_ext = slab["beta_ext"]

    g4_unfitted = 3.0 * kap5 / (8.0 * math.pi * i_tot)
    e2a = np.exp(2.0 * a_vec)
    e4a = np.exp(4.0 * a_vec)
    em2a = np.exp(-2.0 * a_vec)
    wt_trap = np.full(n, h)
    wt_trap[0] = 0.5 * h
    wt_trap[-1] = 0.5 * h
    w_sig_src = 0.25 * slab["h_grad_e"]
    rho_raw = np.exp(-0.5 * ((w / w_sig_src) ** 2))
    rho_w = rho_raw / (2.0 * float(np.sum(wt_trap * e4a * rho_raw)))

    d1_e = slab["ops"]["d1_e"]
    d2_e = slab["ops"]["d2_e"]
    ci = slab["ops"]["ci"]
    rat_r = rp_can / r_can

    # Closure A compensating transverse tension p_w(w) satisfying p_w' + 4 A' p_w + A' rho = 0, p_w(L) = 0
    int_arho = ci @ (e4a * ap * rho_w)
    pw_w = np.exp(-4.0 * a_vec) * (int_arho[-1] - int_arho)
    pw_cons_err = float(
        np.max(np.abs(d1_e @ pw_w + 4.0 * ap * pw_w + ap * rho_w))
        / max(float(np.max(np.abs(ap * rho_w))), 1e-30)
    ) if not unwarped_control else 0.0

    # Weak-form tridiagonal stiffness K_h and mass M_h for spin-2 h_T
    p_mid = 0.5 * (e4a[:-1] + e4a[1:]) / h
    m_diag = wt_trap * e2a
    k_mat = np.zeros((n, n))
    for i in range(n - 1):
        k_mat[i, i] += p_mid[i]
        k_mat[i + 1, i + 1] += p_mid[i]
        k_mat[i, i + 1] -= p_mid[i]
        k_mat[i + 1, i] -= p_mid[i]
    rhs_h = -1.5 * kap5 * wt_trap * e4a * rho_w

    flat_gww_max_rel = 0.0
    k_sp_flat = sparse.csc_matrix(k_mat) if unwarped_control else None
    m_sp_flat = sparse.diags(m_diag, format="csc") if unwarped_control else None

    def _solve_k_flat(kv: float) -> tuple[float, float, float, np.ndarray, np.ndarray, float]:
        # Raw coupled 2N x 2N flat-5D longitudinal-gauge weak-form Einstein system (Chi = Psi - Phi, M12):
        #   Eq 1 (G^0_0 = -3 kap5 rho_w):  k^2 M Phi + (3 K_robin + k^2 M) Psi = -3 kap5 wt rho_w
        #   Eq 2 (-G^2_2 + G^w_w = 0):     (K_robin + k^2 M) Phi - 2 (K_robin + k^2 M) Psi = 0
        # where K_robin incorporates exterior flat-5D decaying Robin BCs d_w Phi + k Phi = d_w Psi + k Psi = 0.
        kr = k_sp_flat + sparse.csc_matrix(([kv * e4a[-1]], ([n - 1], [n - 1])), shape=(n, n))
        a_op = kr + (kv**2) * m_sp_flat
        b11 = (kv**2) * m_sp_flat
        b12 = 3.0 * kr + (kv**2) * m_sp_flat
        mat = sparse.bmat([[b11, b12], [a_op, -2.0 * a_op]], format="csc")
        rhs_f = np.concatenate([-3.0 * kap5 * wt_trap * e4a * rho_w, np.zeros(n)])
        sol_f = spsolve(mat, rhs_f)
        phi_v = sol_f[:n]
        psi_v = sol_f[n:]
        ht_v = 0.5 * (phi_v + psi_v)
        s_v = psi_v - phi_v
        # Independently check G^w_w = k^2 (2 Psi - Phi) residual.
        gww_rel = float(
            np.max(np.abs((kv**2) * (2.0 * psi_v - phi_v)))
            / max(float(np.max(np.abs((kv**2) * phi_v))), 1e-30)
        )
        return float(phi_v[0]), float(psi_v[0]), float(ht_v[0]), ht_v, s_v, gww_rel

    def _solve_k_warped(kv: float) -> tuple[float, float, float, float, float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        z_l = math.exp(-a_vec[-1]) / k_ads
        x_l = kv * z_l
        if x_l <= 500.0:
            r12 = float(kve(1.0, x_l) / kve(2.0, x_l))
            r02 = float(kve(0.0, x_l) / kve(2.0, x_l))
        else:
            r12 = _besselk_ratio_prev(2.0, x_l)
            r02 = _besselk_ratio_prev(1.0, x_l) * r12
        b_h = e4a[-1] * kv * math.exp(-a_vec[-1]) * r12

        # Exact Schur-complement split h_T = c0_hat / k^2 + dh (dh[0] = 0)
        m_vec_ext = m_diag.copy()
        m_vec_ext[-1] += b_h / (kv**2)
        m_tot_k2 = float(np.sum(m_vec_ext))
        rhs_tot = float(np.sum(rhs_h))
        m1 = m_vec_ext[1:]
        a11 = k_mat[1:, 1:] + np.diag((kv**2) * m1)
        rhs1 = rhs_h[1:] - (rhs_tot / m_tot_k2) * m1
        y1 = np.linalg.solve(a11, rhs1)
        u1 = np.linalg.solve(a11, m1)
        denom = 1.0 - (kv**2 / m_tot_k2) * float(np.dot(m1, u1))
        dh1 = y1 + ((kv**2 / m_tot_k2) * float(np.dot(m1, y1)) / denom) * u1
        c0_hat = (rhs_tot - (kv**2) * float(np.dot(m1, dh1))) / m_tot_k2
        ht0 = c0_hat / (kv**2)
        dh_full = np.zeros(n)
        dh_full[1:] = dh1
        ht = ht0 + dh_full

        # Differentiate dh_full directly (M5) to avoid subtracting huge c0_hat/k^2 constant
        ht_p = d1_e @ dh_full

        # Giovannini gauge-invariant scalar operator (exact match to T1)
        l_s_mat = 1.5 * (
            -d2_e
            + (2.0 * (rat_r - ap))[:, None] * d1_e
            + np.diag((kv**2) * em2a + 4.0 * kap5 * (r_can**2) + 4.0 * ap * rat_r)
        )
        nu_s = 1.0 + beta_ext / k_ads
        r_hom = _besselk_ratio_prev(nu_s, x_l)
        lam_hom = -2.0 * beta_ext - kv * math.exp(-a_vec[-1]) * r_hom
        sp_l = -(2.0 / 3.0) * r02 * ht[-1]
        sp_p_l = -(2.0 / 3.0) * (2.0 * k_ads * r02 - kv * math.exp(-a_vec[-1]) * r12) * ht[-1]
        l_s_mat[-1, :] = d1_e[-1, :]
        l_s_mat[-1, -1] -= lam_hom
        bc_rhs = sp_p_l - lam_hom * sp_l

        # Closure B (p_w = 0, J_sig = -A' rho / sig0')
        rhs_s_b = 1.5 * kap5 * rho_w - 2.0 * (ap + rat_r) * ht_p
        rhs_s_b[-1] = bc_rhs
        # Closure A (p_w != 0 compensating tension, J_sig = 0)
        rhs_s_a = 1.5 * kap5 * rho_w + 3.0 * kap5 * pw_w - 2.0 * (ap + rat_r) * ht_p
        rhs_s_a[-1] = bc_rhs
        # Solve both closures simultaneously with one LU factorization
        sol_ab = np.linalg.solve(l_s_mat, np.column_stack([rhs_s_a, rhs_s_b]))
        s_a, s_b = sol_ab[:, 0], sol_ab[:, 1]
        phi_a, psi_a = float(ht[0] - 0.5 * s_a[0]), float(ht[0] + 0.5 * s_a[0])
        phi_b, psi_b = float(ht[0] - 0.5 * s_b[0]), float(ht[0] + 0.5 * s_b[0])
        return phi_a, psi_a, phi_b, psi_b, float(ht[0]), ht, ht_p, s_a, s_b

    # 1. Exact k -> 0 IR check at k = 1e-6 k_AdS
    i_tot_fe = float(2.0 * np.sum(wt_trap * e2a) + (e2a[-1] / k_ads if not unwarped_control else 0.0))
    g4_fe = 3.0 * kap5 / (8.0 * math.pi * i_tot_fe) if not unwarped_control else g4_unfitted
    k_ir = 1e-6 / l_ads_ref
    if unwarped_control:
        phi_ir, psi_ir, ht_ir, _, _, gww_ir = _solve_k_flat(k_ir)
        flat_gww_max_rel = max(flat_gww_max_rel, gww_ir)
        phi_ir_a, psi_ir_a = phi_ir, psi_ir
    else:
        phi_ir_a, psi_ir_a, phi_ir, psi_ir, ht_ir, _, _, _, _ = _solve_k_warped(k_ir)
    g4_ir_ratio = float((k_ir**2) * (-ht_ir) / (4.0 * math.pi * g4_unfitted))
    g4_ir_ratio_fe = float((k_ir**2) * (-ht_ir) / (4.0 * math.pi * g4_fe))
    gamma_ir_k = float(psi_ir / phi_ir)
    gamma_ir_k_a = float(psi_ir_a / phi_ir_a)

    # 2. Actual frozen-slab (dsig = 0) ODE solution substituted into E^w_w|_{dsig=0} (H1)
    k_chk = 0.5 / l_ads_ref
    if unwarped_control:
        _, _, _, ht_chk, s_chk_b, gww_chk = _solve_k_flat(k_chk)
        flat_gww_max_rel = max(flat_gww_max_rel, gww_chk)
        frozen_eww_rel_viol_b = 0.0
        frozen_eww_rel_viol_a = 0.0
        frozen_ode_rel_err = 0.0
        brane_bend_max = 0.0
    else:
        _, _, _, _, _, ht_chk, ht_chk_p, s_chk_a, s_chk_b = _solve_k_warped(k_chk)
        # Solve actual frozen constraint ODE S' + 2 A' S = -(2/3) hT' with AdS5 exterior matching S(L) = S_part(L):
        # Exact integrating-factor solution: e^{2A} S_frz(w) = e^{2A(L)} S_part(L) + (2/3) int_w^L e^{2A} hT' du
        z_l_chk = math.exp(-a_vec[-1]) / k_ads
        x_l_chk = k_chk * z_l_chk
        r02_chk = float(kve(0.0, x_l_chk) / kve(2.0, x_l_chk)) if x_l_chk <= 500.0 else _besselk_ratio_prev(1.0, x_l_chk) * _besselk_ratio_prev(2.0, x_l_chk)
        s_part_l_chk = -(2.0 / 3.0) * r02_chk * ht_chk[-1]
        int_e2a_htp = ci @ (e2a * ht_chk_p)
        s_frz = em2a * (e2a[-1] * s_part_l_chk + (2.0 / 3.0) * (int_e2a_htp[-1] - int_e2a_htp))
        # Verify S_frz actually satisfies the frozen ODE S' + 2 A' S + (2/3) hT' = 0
        frz_ode_res = d1_e @ s_frz + 2.0 * ap * s_frz + (2.0 / 3.0) * ht_chk_p
        frz_ode_scale = max(float(np.max(np.abs((2.0 / 3.0) * ht_chk_p))), 1e-30)
        frozen_ode_rel_err = float(np.max(np.abs(frz_ode_res)) / frz_ode_scale)
        # Plug actual S_frz into E^w_w|_{dsig=0} for both Closure B (p_w=0) and Closure A (p_w != 0)
        eww_frz_b = 0.5 * em2a * (
            3.0 * (k_chk**2) * s_frz
            + 2.0 * (k_chk**2) * ht_chk
            + 6.0 * kap5 * e2a * (r_can**2) * s_frz
            - 4.0 * e2a * ap * ht_chk_p
        )
        eww_frz_a = eww_frz_b - 3.0 * kap5 * pw_w
        scale_eww = max(float(np.max(np.abs((k_chk**2) * em2a * ht_chk))), 1e-30)
        frozen_eww_rel_viol_b = float(np.max(np.abs(eww_frz_b)) / scale_eww)
        frozen_eww_rel_viol_a = float(np.max(np.abs(eww_frz_a)) / scale_eww)
        s_chk_p = d1_e @ s_chk_b
        dphi_chk = (3.0 * s_chk_b * ap + ht_chk_p + 1.5 * s_chk_p) / (3.0 * kap5 * r_can)
        brane_bend_max = float(np.max(np.abs(dphi_chk)))

    # 3. Pole-subtracted Filon-Fourier transform with N_k=560 vs N_k=1120 refinement
    rs_src = 0.0002 * l_ads_ref

    def _run_filon_grid(n_k: int, r_eval_list: list[float]) -> dict[str, Any]:
        k_grid = np.geomspace(1e-4 / l_ads_ref, 12.0 / rs_src, n_k)
        phi_a_k = np.empty_like(k_grid)
        psi_a_k = np.empty_like(k_grid)
        phi_b_k = np.empty_like(k_grid)
        psi_b_k = np.empty_like(k_grid)
        gww_loc_max = 0.0
        for idx_k, kv in enumerate(k_grid):
            g_src = math.exp(-0.25 * ((float(kv) * rs_src) ** 2))
            if unwarped_control:
                p0, s0, _, _, _, gww_v = _solve_k_flat(float(kv))
                gww_loc_max = max(gww_loc_max, gww_v)
                phi_a_k[idx_k] = phi_b_k[idx_k] = p0 * g_src
                psi_a_k[idx_k] = psi_b_k[idx_k] = s0 * g_src
            else:
                pa0, sa0, pb0, sb0, _, _, _, _, _ = _solve_k_warped(float(kv))
                phi_a_k[idx_k] = pa0 * g_src
                psi_a_k[idx_k] = sa0 * g_src
                phi_b_k[idx_k] = pb0 * g_src
                psi_b_k[idx_k] = sb0 * g_src

        pole_k = (-4.0 * math.pi * g4_fe / (k_grid**2)) * np.exp(-0.25 * ((k_grid * rs_src) ** 2))
        dphi_a_k = phi_a_k - (0.0 if unwarped_control else pole_k)
        dpsi_a_k = psi_a_k - (0.0 if unwarped_control else pole_k)
        dphi_b_k = phi_b_k - (0.0 if unwarped_control else pole_k)
        dpsi_b_k = psi_b_k - (0.0 if unwarped_control else pole_k)

        def _ft_filon_real(f_k: np.ndarray, r_val: float) -> float:
            y = k_grid * f_k
            k0, k1 = k_grid[:-1], k_grid[1:]
            y0, y1 = y[:-1], y[1:]
            dk = k1 - k0
            slope = (y1 - y0) / dk
            seg = (y0 * np.cos(k0 * r_val) - y1 * np.cos(k1 * r_val)) / r_val + slope * (np.sin(k1 * r_val) - np.sin(k0 * r_val)) / (r_val**2)
            return float(np.sum(seg) / (2.0 * (math.pi**2) * r_val))

        out_r: dict[float, dict[str, float]] = {}
        for r_phys in r_eval_list:
            base_4d = 0.0 if unwarped_control else (-g4_fe * float(erf(r_phys / rs_src)) / r_phys)
            pha = base_4d + _ft_filon_real(dphi_a_k, r_phys)
            psa = base_4d + _ft_filon_real(dpsi_a_k, r_phys)
            phb = base_4d + _ft_filon_real(dphi_b_k, r_phys)
            psb = base_4d + _ft_filon_real(dpsi_b_k, r_phys)
            out_r[r_phys] = {
                "phi_a": pha,
                "psi_a": psa,
                "phi_b": phb,
                "psi_b": psb,
                "mp_phi_a": float(-r_phys * pha / g4_unfitted),
                "mp_psi_a": float(-r_phys * psa / g4_unfitted),
                "mp_phi_b": float(-r_phys * phb / g4_unfitted),
                "mp_psi_b": float(-r_phys * psb / g4_unfitted),
                "gamma_a": float(psa / pha) if abs(pha) > 1e-30 else float("nan"),
                "gamma_b": float(psb / phb) if abs(phb) > 1e-30 else float("nan"),
            }
        return {"pts": out_r, "gww_max_rel": gww_loc_max}

    r_ratios = [0.005, 0.0366, 0.5, 5.0, 10.0, 30.0]
    r_eval_std = [rr * l_ads_ref for rr in r_ratios]
    # Add 5 Arch2 distance-decade windows (Stage C v4d review Sec. 2) if requested
    arch2_decade_windows = [
        ("30_50", 30.0, 50.0),
        ("300_500", 300.0, 500.0),
        ("3000_5000", 3000.0, 5000.0),
        ("30000_50000", 30000.0, 50000.0),
        ("300000_500000", 300000.0, 500000.0),
    ]
    r_eval_all = list(r_eval_std)
    if compute_arch2_decades and not unwarped_control:
        for _, r_lo, r_hi in arch2_decade_windows:
            for r_pt in np.geomspace(r_lo, r_hi, 7):
                r_eval_all.append(float(r_pt))

    fil280 = _run_filon_grid(560, r_eval_all)
    fil560 = _run_filon_grid(1120, r_eval_all) if not unwarped_control else None
    flat_gww_max_rel = max(flat_gww_max_rel, fil280["gww_max_rel"])

    # Exact production Bessel argument bounds on this slab (H-R2-3)
    z_l_prod = math.exp(-float(a_vec[-1])) / k_ads if not unwarped_control else 0.0
    nu_s_prod = (1.0 + beta_ext / k_ads) if not unwarped_control else 0.0
    k_min_prod = 1e-4 / l_ads_ref
    k_max_prod = 12.0 / rs_src
    bessel_prod_domain = {
        "nu_s": nu_s_prod,
        "x_ir": k_ir * z_l_prod,
        "x_min": k_min_prod * z_l_prod,
        "x_max": k_max_prod * z_l_prod,
    }

    real_space = {}
    for rr, r_phys in zip(r_ratios, r_eval_std):
        rec = fil280["pts"][r_phys]
        gt_phi = 1.0 + 2.0 / (3.0 * (rr**2))
        gt_psi = 1.0 + 1.0 / (3.0 * (rr**2))
        real_space[f"r_{rr:.4f}_lAdS"] = {
            "r_over_lAdS": rr,
            "r_phys": r_phys,
            "minus_r_Phi_over_G4M": rec["mp_phi_b"],
            "minus_r_Psi_over_G4M": rec["mp_psi_b"],
            "gamma_ppn": rec["gamma_b"],
            "closureA_minus_r_Phi_over_G4M": rec["mp_phi_a"],
            "closureA_minus_r_Psi_over_G4M": rec["mp_psi_a"],
            "closureA_gamma_ppn": rec["gamma_a"],
            "closure_AB_gamma_diff": abs(rec["gamma_a"] - rec["gamma_b"]),
            "closure_AB_phi_rel_diff": abs(rec["mp_phi_a"] - rec["mp_phi_b"]) / max(abs(rec["mp_phi_b"]), 1e-30),
            "gt_pred_Phi": gt_phi,
            "gt_pred_Psi": gt_psi,
            "gt_measured_cPhi": (rec["mp_phi_b"] - 1.0) * (rr**2),
            "gt_measured_cPsi": (rec["mp_psi_b"] - 1.0) * (rr**2),
        }

    arch2_decades_out: dict[str, Any] = {}
    max_dec_fp_diff = 0.0
    max_dec_gam_diff = 0.0
    if compute_arch2_decades and not unwarped_control and fil560 is not None:
        for lbl, r_lo, r_hi in arch2_decade_windows:
            rs = np.geomspace(r_lo, r_hi, 7)
            r_mid = np.sqrt(rs[:-1] * rs[1:])
            ph_a = np.array([fil280["pts"][float(rv)]["phi_a"] for rv in rs])
            ph_b = np.array([fil280["pts"][float(rv)]["phi_b"] for rv in rs])
            fa_mid = -np.diff(ph_a) / np.diff(rs)
            fb_mid = -np.diff(ph_b) / np.diff(rs)
            n_force_a = float(-np.polyfit(np.log(r_mid), np.log(np.abs(fa_mid)), 1)[0])
            n_force_b = float(-np.polyfit(np.log(r_mid), np.log(np.abs(fb_mid)), 1)[0])
            ph_a560 = np.array([fil560["pts"][float(rv)]["phi_a"] for rv in rs])
            ph_b560 = np.array([fil560["pts"][float(rv)]["phi_b"] for rv in rs])
            fa_mid560 = -np.diff(ph_a560) / np.diff(rs)
            fb_mid560 = -np.diff(ph_b560) / np.diff(rs)
            n_force_a560 = float(-np.polyfit(np.log(r_mid), np.log(np.abs(fa_mid560)), 1)[0])
            n_force_b560 = float(-np.polyfit(np.log(r_mid), np.log(np.abs(fb_mid560)), 1)[0])
            r_c = float(rs[3])
            rec_c = fil280["pts"][r_c]
            rec_c560 = fil560["pts"][r_c]
            dfp_a = abs(n_force_a - n_force_a560)
            dfp_b = abs(n_force_b - n_force_b560)
            dgam_a = abs(rec_c["gamma_a"] - rec_c560["gamma_a"])
            dgam_b = abs(rec_c["gamma_b"] - rec_c560["gamma_b"])
            max_dec_fp_diff = max(max_dec_fp_diff, dfp_a, dfp_b)
            max_dec_gam_diff = max(max_dec_gam_diff, dgam_a, dgam_b)
            arch2_decades_out[lbl] = {
                "r_window": [r_lo, r_hi],
                "r_center": r_c,
                "r_center_over_lAdS": r_c / l_ads_ref,
                "force_power_closureA": n_force_a,
                "force_power_closureB": n_force_b,
                "gamma_ppn_center_closureA": rec_c["gamma_a"],
                "gamma_ppn_center_closureB": rec_c["gamma_b"],
                "minus_r_Phi_over_G4M_center_closureB": rec_c["mp_phi_b"],
                "closure_AB_force_power_diff": abs(n_force_a - n_force_b),
                "closure_AB_gamma_diff": abs(rec_c["gamma_a"] - rec_c["gamma_b"]),
                "filon_fine_force_power_diff_A": dfp_a,
                "filon_fine_force_power_diff_B": dfp_b,
                "filon_fine_gamma_diff_A": dgam_a,
                "filon_fine_gamma_diff_B": dgam_b,
            }

    filon_refinement: dict[str, Any] = {}
    if fil560 is not None:
        r10 = 10.0 * l_ads_ref
        r30 = 30.0 * l_ads_ref
        p10_280, p10_560 = fil280["pts"][r10], fil560["pts"][r10]
        p30_280, p30_560 = fil280["pts"][r30], fil560["pts"][r30]
        filon_refinement = {
            "nk_coarse": 560,
            "nk_fine": 1120,
            "r10_phi_amp_diff": abs(p10_280["mp_phi_b"] - p10_560["mp_phi_b"]),
            "r10_psi_amp_diff": abs(p10_280["mp_psi_b"] - p10_560["mp_psi_b"]),
            "r10_gamma_diff": abs(p10_280["gamma_b"] - p10_560["gamma_b"]),
            "r10_gamma_diff_closureA": abs(p10_280["gamma_a"] - p10_560["gamma_a"]),
            "r30_phi_amp_diff": abs(p30_280["mp_phi_b"] - p30_560["mp_phi_b"]),
            "r30_psi_amp_diff": abs(p30_280["mp_psi_b"] - p30_560["mp_psi_b"]),
            "r30_phi_amp_diff_closureA": abs(p30_280["mp_phi_a"] - p30_560["mp_phi_a"]),
            "r30_psi_amp_diff_closureA": abs(p30_280["mp_psi_a"] - p30_560["mp_psi_a"]),
            "r30_gamma_diff": abs(p30_280["gamma_b"] - p30_560["gamma_b"]),
            "r30_gamma_diff_closureA": abs(p30_280["gamma_a"] - p30_560["gamma_a"]),
            "r30_gt_cPhi_fine": (p30_560["mp_phi_b"] - 1.0) * (30.0**2),
            "r30_gt_cPsi_fine": (p30_560["mp_psi_b"] - 1.0) * (30.0**2),
            "r30_gt_cPhi_closureA_fine": (p30_560["mp_phi_a"] - 1.0) * (30.0**2),
            "r30_gt_cPsi_closureA_fine": (p30_560["mp_psi_a"] - 1.0) * (30.0**2),
        }
        if compute_arch2_decades:
            filon_refinement["arch2_5decade_max_force_power_diff"] = max_dec_fp_diff
            filon_refinement["arch2_5decade_max_gamma_diff"] = max_dec_gam_diff

    out: dict[str, Any] = {
        "slab_name": slab["name"],
        "unwarped_control": unwarped_control,
        "k_ads": k_ads,
        "l_ads": l_ads_ref,
        "i_tot": i_tot,
        "l_ads_over_i_tot": l_ads_ref / i_tot,
        "stage_c_action_norm_factor_cphi": float(slab.get("action_norm_factor_cphi", 1.0)),
        "source_normalization_bookkeeping": "G4 = 3 kap5 / (8 pi I_tot) in script source units; for Arch2 H=8, physical Stage-C action units carry the overall action factor c_Phi = 1.0391768840347302",
        "g4_unfitted": g4_unfitted,
        "k_ir_over_kAds": 1e-6,
        "g4_ir_ratio": g4_ir_ratio,
        "g4_ir_ratio_weak_consistent": g4_ir_ratio_fe,
        "gamma_ir_k": gamma_ir_k,
        "gamma_ir_k_closureA": gamma_ir_k_a,
        "closureA_pw_conservation_rel_err": pw_cons_err,
        "frozen_slab_ode_rel_err": frozen_ode_rel_err,
        "frozen_slab_eww_rel_violation": frozen_eww_rel_viol_b,
        "frozen_slab_eww_rel_violation_closureA": frozen_eww_rel_viol_a,
        "brane_bending_max_at_0p5kAds": brane_bend_max,
        "flat_coupled_gww_max_rel_res": flat_gww_max_rel,
        "bessel_prod_domain": bessel_prod_domain,
        "filon_refinement": filon_refinement,
        "real_space": real_space,
    }
    if arch2_decades_out:
        out["arch2_5decade_crossover"] = arch2_decades_out
    return out


def solve_2d_confined_em(
    slab: dict[str, Any],
    unconfined_z4_1: bool = False,
    nr: int = 240,
    nw: int = 120,
    wg_floor: float = 1e-14,
    domain_scale: float = 1.0,
    do_beta_tail_check: bool = False,
) -> dict[str, Any]:
    """
    Flux-conservative 2D (r, w) Coulomb A_0(r, w), localized magnetic dipole
    psi_M(r, w), and uniform-B0 BVP on a live physical warped slab, with
    sinh-stretched grids reaching
      w_max = 2000.0 * (H_grad_E / 8.0) * domain_scale,
      r_max = 60000.0 * (H_grad_E / 8.0) * domain_scale
    and IDENTICAL outer Dirichlet BC at w_max for both confined and unconfined runs (M7, L2).
    In the unconfined Z4=1 control, retains the exact F^{-1/3} factor (M7) so Z4 is isolated.
    Evaluates the localized EM stress anisotropy (C-R2-2) against an independently solved
    2D uniform-B0 PDE configuration (H-R3-2):
      - Equatorial dipole sign check: (T^th_th - T^r_r)|_{th=pi/2} = -W_g e^{-4A} (d_r psi_M / r)^2 < 0;
      - Exact S^2-averaged & S^2-integrated dipole anisotropy (T3):
          <T^th_th - T^r_r>_{S^2} = (2/3) W_g e^{-4A} (2 psi_M^2 / r^4 - (d_r psi_M)^2 / r^2) > 0,
          Phi_aniso(R) = 4 pi R^2 * int_0^{w_max} e^{4A} <T^th_th - T^r_r>_{S^2} dw ~ R^{-4},
      - Independently solved 2D uniform-B0 PDE through the same sparse magnetic operator
        with outer Dirichlet BC psi_M = (1/2) B0 r^2 and Stage-C B07 nonlinear Born-Infeld
        magnetic stress shift (R^0 local, R^{+2} sphere-integrated).
    Scope: localized EM stress-anisotropy decay removes the uniform-B0 B07 driving source
    without certifying a full 2D/3D gravitational shear flux equation.
    When do_beta_tail_check=True, performs BOTH:
      (a) zero-floor live-slab discrete Schur-complement + composite-Simpson Riccati-Debye
          exterior transfer at w_deep = 25000 (y_deep / y_L >> 1), spanning the Stage-C Sec. 6
          regularized-beta transition I_{u^2/(1+u^2)}(1/2, nu_em) across [0.24, 0.9999];
      (b) live 2D finite-floor box check at w ~ 15.4 << l_AdS against the discrete finite-y0
          live-slab Schur-Fourier numerical solution.
    """
    w_src = slab["w"]
    w_l_bg = float(w_src[-1])
    spl_a_w = make_interp_spline(w_src, slab["a_vec"], k=3)
    spl_wg_w = make_interp_spline(w_src, slab["w_gam"], k=3)
    spl_f_w = make_interp_spline(w_src, slab["f_vec"], k=3)
    a_end = float(slab["a_vec"][-1])
    k_ads_bg = slab["k_ads"]
    h_grad = slab["h_grad_e"]

    # Scale grid and radial probe window proportionally to slab width H_grad_E so both
    # Stage-A (H ~ 93.6, l_AdS ~ 1.85e5) and Arch2 (H ~ 8.0, l_AdS ~ 4097) probe H << r << l_AdS.
    scale_h = h_grad / 8.0
    w_max = 2000.0 * scale_h * domain_scale
    r_max = 60000.0 * scale_h * domain_scale
    r_win_lo = 50.0 * scale_h
    r_win_hi = 250.0 * scale_h
    r_probe_tgt = 150.0 * scale_h

    v_e = np.linspace(0.0, 1.0, nw + 1)
    w_edges = w_max * (np.sinh(6.0 * v_e) / math.sinh(6.0))
    w = 0.5 * (w_edges[:-1] + w_edges[1:])
    dw_cell = w_edges[1:] - w_edges[:-1]
    dw_mid = w[1:] - w[:-1]

    a_w = np.where(w <= w_l_bg, spl_a_w(np.minimum(w, w_l_bg)), a_end - k_ads_bg * (w - w_l_bg))
    e2a_w = np.exp(2.0 * a_w)
    f_w = np.where(w <= w_l_bg, np.maximum(spl_f_w(np.minimum(w, w_l_bg)), 1e-6), 1.0)
    if unconfined_z4_1:
        # Isolate Z4 -> 1 while preserving exact F^{-1/3} factor (M7)
        wg_w = f_w ** (-1.0 / 3.0)
        i_gam_ref = float(2.0 * np.sum(dw_cell * wg_w))
    else:
        # Smooth analytic exponential tail continuation beyond w_l_bg for beta-tail accuracy
        wg_end = max(float(slab["w_gam"][-1]), 0.0)
        beta_wg = 2.0 * slab["beta_ext"]
        wg_w = np.where(
            w <= w_l_bg,
            np.maximum(spl_wg_w(np.minimum(w, w_l_bg)), 0.0),
            wg_end * np.exp(-np.minimum(beta_wg * (w - w_l_bg), 700.0)),
        )
        i_gam_ref = slab["i_gam"]

    w_w = dw_cell
    wg_eff = np.maximum(wg_w, wg_floor)
    p_w_mid = 0.5 * (e2a_w[:-1] * wg_eff[:-1] + e2a_w[1:] * wg_eff[1:]) / dw_mid
    src_w = np.exp(-0.5 * ((w / (1.5 * scale_h)) ** 2))

    u_e = np.linspace(0.0, 1.0, nr + 1)
    r_edges = r_max * (np.sinh(7.5 * u_e) / math.sinh(7.5))
    r = 0.5 * (r_edges[:-1] + r_edges[1:])
    dr_cell = r_edges[1:] - r_edges[:-1]
    dr_mid = r[1:] - r[:-1]

    src_r_c = np.exp(-0.5 * ((r / (3.0 * scale_h)) ** 2))
    rho_2d = np.outer(src_r_c, src_w)
    q_tot = float(np.sum(4.0 * math.pi * (r[:, None] ** 2) * dr_cell[:, None] * 2.0 * w_w[None, :] * rho_2d))

    n_tot = nr * nw
    ii = np.repeat(np.arange(nr), nw)
    jj = np.tile(np.arange(nw), nr)
    kk = ii * nw + jj
    i_in = np.repeat(np.arange(nr - 1), nw)
    j_in = np.tile(np.arange(nw), nr - 1)
    k_l = i_in * nw + j_in
    k_r = (i_in + 1) * nw + j_in
    j_out = np.arange(nw)
    k_out = (nr - 1) * nw + j_out
    i_w = np.repeat(np.arange(nr), nw - 1)
    j_w = np.tile(np.arange(nw - 1), nr)
    kw_l = i_w * nw + j_w
    kw_r = i_w * nw + (j_w + 1)
    i_top = np.arange(nr)
    k_top = i_top * nw + (nw - 1)

    # --- COULOMB: identical outer Dirichlet BC at w = w_max for BOTH confined & unconfined (M7) ---
    rows_c, cols_c, vals_c = [], [], []
    diag_c = np.zeros(n_tot)
    c_rad = ((r_edges[i_in + 1] ** 2) / dr_mid[i_in]) * w_w[j_in] * wg_eff[j_in]
    rows_c.extend([k_l, k_r])
    cols_c.extend([k_r, k_l])
    vals_c.extend([-c_rad, -c_rad])
    np.add.at(diag_c, k_l, c_rad)
    np.add.at(diag_c, k_r, c_rad)
    diag_c[k_out] += ((r_edges[-1] ** 2) / (r_edges[-1] - r[-1])) * w_w[j_out] * wg_eff[j_out]
    c_w = (r[i_w] ** 2) * dr_cell[i_w] * p_w_mid[j_w]
    rows_c.extend([kw_l, kw_r])
    cols_c.extend([kw_r, kw_l])
    vals_c.extend([-c_w, -c_w])
    np.add.at(diag_c, kw_l, c_w)
    np.add.at(diag_c, kw_r, c_w)
    diag_c[k_top] += (r[i_top] ** 2) * dr_cell[i_top] * (e2a_w[-1] * wg_eff[-1] / (w_edges[-1] - w[-1]))
    rows_c.append(kk)
    cols_c.append(kk)
    vals_c.append(diag_c)
    a_coul = sparse.csc_matrix((np.concatenate(vals_c), (np.concatenate(rows_c), np.concatenate(cols_c))), shape=(n_tot, n_tot))
    rhs_c = ((r[:, None] ** 2) * dr_cell[:, None] * w_w[None, :] * rho_2d).reshape(-1)
    phi_coul = splu(a_coul).solve(rhs_c).reshape(nr, nw)

    # --- MAGNETIC DIPOLE: identical outer Dirichlet BC at w = w_max for BOTH confined & unconfined (M7) ---
    j_amp_2d = np.outer(r * src_r_c, src_w)
    dip_coeff_4d = float(np.sum((r[:, None] ** 3) * dr_cell[:, None] * 2.0 * w_w[None, :] * j_amp_2d) / (3.0 * i_gam_ref))

    rows_d, cols_d, vals_d = [], [], []
    diag_d = np.zeros(n_tot)
    c_rad_d = (1.0 / dr_mid[i_in]) * w_w[j_in] * wg_eff[j_in]
    rows_d.extend([k_l, k_r])
    cols_d.extend([k_r, k_l])
    vals_d.extend([-c_rad_d, -c_rad_d])
    np.add.at(diag_d, k_l, c_rad_d)
    np.add.at(diag_d, k_r, c_rad_d)
    diag_d[j_out] += (1.0 / r[0]) * w_w[j_out] * wg_eff[j_out]
    c_out_d = (1.0 / (r_edges[-1] - r[-1])) * w_w[j_out] * wg_eff[j_out]
    diag_d[k_out] += c_out_d
    diag_d += ((2.0 / (r[:, None] ** 2)) * dr_cell[:, None] * w_w[None, :] * wg_eff[None, :]).reshape(-1)
    c_wd = dr_cell[i_w] * p_w_mid[j_w]
    rows_d.extend([kw_l, kw_r])
    cols_d.extend([kw_r, kw_l])
    vals_d.extend([-c_wd, -c_wd])
    np.add.at(diag_d, kw_l, c_wd)
    np.add.at(diag_d, kw_r, c_wd)
    c_top_d = dr_cell[i_top] * (e2a_w[-1] * wg_eff[-1] / (w_edges[-1] - w[-1]))
    diag_d[k_top] += c_top_d
    rows_d.append(kk)
    cols_d.append(kk)
    vals_d.append(diag_d)
    a_dip = sparse.csc_matrix((np.concatenate(vals_d), (np.concatenate(rows_d), np.concatenate(cols_d))), shape=(n_tot, n_tot))
    lu_dip = splu(a_dip)
    rhs_d = (dr_cell[:, None] * w_w[None, :] * r[:, None] * j_amp_2d).reshape(-1)
    psi_dip = lu_dip.solve(rhs_d).reshape(nr, nw)

    # --- UNIFORM-B0 BVP SOLVED THROUGH THE SAME 2D MAGNETIC PDE OPERATOR (H-R3-2) ---
    b0_ref = 1.0
    b_bi_b07_ref = 2.0
    rhs_unif = np.zeros(n_tot)
    rhs_unif[k_out] += c_out_d * (0.5 * b0_ref * (r_edges[-1] ** 2))
    rhs_unif[k_top] += c_top_d * (0.5 * b0_ref * (r[i_top] ** 2))
    psi_unif = lu_dip.solve(rhs_unif).reshape(nr, nw)
    unif_pde_rel_res = float(
        np.linalg.norm(a_dip @ psi_unif.reshape(-1) - rhs_unif) / max(float(np.linalg.norm(rhs_unif)), 1e-30)
    )

    mask = (r >= r_win_lo) & (r <= r_win_hi)
    lr = np.log(r[mask])
    a0_br = phi_coul[mask, 0]
    psim_br = psi_dip[mask, 0]
    coul_slope = float(-np.polyfit(lr, np.log(np.abs(a0_br)), 1)[0])
    dip_slope = float(-np.polyfit(lr, np.log(np.abs(psim_br)), 1)[0])

    # Exact bulk-weighted localized dipole EM stress anisotropy (T3, C-R2-2):
    # At equator (th = pi/2), B is along theta, so T^th_th - T^r_r = -W_g e^{-4A} (d_r psi_M / r)^2 < 0.
    # Averaged over S^2 (exact angular integral in T3):
    #   <T^th_th - T^r_r>_{S^2} = (2/3) W_g e^{-4A} (2 psi_M^2 / r^4 - (d_r psi_M / r)^2) > 0 (scales as r^{-6}),
    #   Phi_aniso(R) = 4 pi R^2 * int_0^{w_max} e^{4A} <T^th_th - T^r_r>_{S^2} dw > 0 (scales as r^{-4}).
    dpsi_dr_2d = np.gradient(psi_dip, r, axis=0)
    eq_aniso_dip_loc = -np.sum(w_w[None, :] * wg_w[None, :] * ((dpsi_dr_2d / r[:, None]) ** 2), axis=1)
    s2_avg_aniso_dip = (2.0 / 3.0) * np.sum(
        w_w[None, :] * wg_w[None, :] * (2.0 * ((psi_dip / (r[:, None] ** 2)) ** 2) - ((dpsi_dr_2d / r[:, None]) ** 2)),
        axis=1,
    )
    s2_int_aniso_dip = 4.0 * math.pi * (r**2) * s2_avg_aniso_dip
    b2_eq = (dpsi_dr_2d[mask, 0] / r[mask]) ** 2
    b2_slope = float(-np.polyfit(lr, np.log(np.maximum(b2_eq, 1e-300)), 1)[0])
    dip_s2_avg_slope = float(np.polyfit(lr, np.log(np.maximum(np.abs(s2_avg_aniso_dip[mask]), 1e-300)), 1)[0])
    dip_s2_int_slope = float(np.polyfit(lr, np.log(np.maximum(np.abs(s2_int_aniso_dip[mask]), 1e-300)), 1)[0])

    # Independently solved uniform-B0 Stage-C B07 nonlinear Born-Infeld stress shift (H-R3-2):
    # From solved 2D field psi_unif(r, w): B_r = (2 psi_unif / r^2) cos(th), B_th = -(d_r psi_unif / r) sin(th),
    # evaluated with Stage-C Suite A0/B07 BI denominator sqrt(1 + F^{4/3} e^{-4A} B^2 / b_BI^2) via 8-pt GL in cos(th).
    unif_psi_max_rel_err = float(
        np.max(np.abs(psi_unif[mask, 0] - 0.5 * b0_ref * (r[mask] ** 2)) / (0.5 * b0_ref * (r[mask] ** 2)))
    )
    dpsi_unif_dr = np.gradient(psi_unif, r, axis=0)
    br0_u = 2.0 * psi_unif / (r[:, None] ** 2)
    bth0_u = dpsi_unif_dr / r[:, None]
    mu_gl, w_gl = np.polynomial.legendre.leggauss(8)
    unif_bi_b07_loc = np.zeros(nr)
    unif_bi_s2_avg = np.zeros(nr)
    f43_em4a_w = (f_w ** (4.0 / 3.0)) * np.exp(-4.0 * a_w)
    for mu_v, wt_m in zip(mu_gl, w_gl):
        b2_m = (br0_u**2) * (mu_v**2) + (bth0_u**2) * (1.0 - mu_v**2)
        rad_m = np.sqrt(1.0 + f43_em4a_w[None, :] * b2_m / (b_bi_b07_ref**2))
        unif_bi_b07_loc += 0.5 * wt_m * np.sum(w_w[None, :] * wg_w[None, :] * (b2_m / rad_m), axis=1)
        aniso_m = ((br0_u**2) * (mu_v**2) - (bth0_u**2) * (1.0 - mu_v**2)) / rad_m
        unif_bi_s2_avg += 0.5 * wt_m * np.sum(w_w[None, :] * wg_w[None, :] * aniso_m, axis=1)
    unif_bi_b07_sph = 4.0 * math.pi * (r**2) * unif_bi_b07_loc
    unif_aniso_local_slope = float(np.polyfit(lr, np.log(np.maximum(np.abs(unif_bi_b07_loc[mask]), 1e-300)), 1)[0])
    unif_aniso_sphere_slope = float(np.polyfit(lr, np.log(np.maximum(np.abs(unif_bi_b07_sph[mask]), 1e-300)), 1)[0])
    unif_s2_avg_slope = float(np.polyfit(lr, np.log(np.maximum(np.abs(unif_bi_s2_avg[mask]), 1e-300)), 1)[0])

    spl_coul_r = make_interp_spline(r, r * phi_coul[:, 0], k=3)
    spl_dip_r = make_interp_spline(r, r * psi_dip[:, 0], k=3)
    spl_eq_aniso = make_interp_spline(r, eq_aniso_dip_loc, k=3)
    spl_s2_aniso = make_interp_spline(r, s2_avg_aniso_dip, k=3)
    spl_unif_b07 = make_interp_spline(r, unif_bi_b07_loc, k=3)
    coul_4d_ratio = float(spl_coul_r(r_probe_tgt) / (q_tot / (4.0 * math.pi * i_gam_ref)))
    dip_4d_ratio = float(spl_dip_r(r_probe_tgt) / dip_coeff_4d)
    dip_eq_aniso_probe = float(spl_eq_aniso(r_probe_tgt))
    dip_s2_avg_probe = float(spl_s2_aniso(r_probe_tgt))
    dip_s2_int_probe = float(4.0 * math.pi * (r_probe_tgt**2) * dip_s2_avg_probe)
    unif_aniso_val = float(spl_unif_b07(r_probe_tgt))

    # Zero-floor large-y regularized-beta transition & small-kw finite-y0 cross-check (M-R2-1)
    beta_tail_check: dict[str, Any] = {}
    if do_beta_tail_check and not unconfined_z4_1:
        nu_em = 1.0 + slab["beta_ext"] / k_ads_bg
        n_1d = len(w_src)
        h_1d = slab["h"]
        a_1d = slab["a_vec"]
        wg_1d = slab["w_gam"]
        e2a_1d = np.exp(2.0 * a_1d)
        y_l_1d = math.exp(-float(a_1d[-1])) / k_ads_bg
        wt_1d = np.full(n_1d, h_1d)
        wt_1d[0] = 0.5 * h_1d
        wt_1d[-1] = 0.5 * h_1d
        rho_1d = np.exp(-0.5 * ((w_src / (1.5 * scale_h)) ** 2))
        rho_1d = rho_1d / (2.0 * float(np.sum(wt_1d * rho_1d)))
        p_em_mid = 0.5 * (e2a_1d[:-1] * wg_1d[:-1] + e2a_1d[1:] * wg_1d[1:]) / h_1d
        k_em_1d = np.zeros((n_1d, n_1d))
        for i_e in range(n_1d - 1):
            k_em_1d[i_e, i_e] += p_em_mid[i_e]
            k_em_1d[i_e + 1, i_e + 1] += p_em_mid[i_e]
            k_em_1d[i_e, i_e + 1] -= p_em_mid[i_e]
            k_em_1d[i_e + 1, i_e] -= p_em_mid[i_e]
        m_em_1d = wt_1d * wg_1d
        rhs_em_1d = wt_1d * rho_1d
        i_gam_fe = float(2.0 * np.sum(m_em_1d))

        def _solve_em_1d_schur(qv: float) -> np.ndarray:
            rat = _besselk_ratio_prev(nu_em, qv * y_l_1d)
            b_rob = math.exp(float(a_1d[-1])) * float(wg_1d[-1]) * qv * rat
            mv = m_em_1d.copy()
            mv[-1] += b_rob / (qv**2)
            mtot = float(np.sum(mv))
            rtot = float(np.sum(rhs_em_1d))
            m1 = mv[1:]
            a11 = k_em_1d[1:, 1:] + np.diag((qv**2) * m1)
            rhs1 = rhs_em_1d[1:] - (rtot / mtot) * m1
            y1 = np.linalg.solve(a11, rhs1)
            u1 = np.linalg.solve(a11, m1)
            den = 1.0 - (qv**2 / mtot) * float(np.dot(m1, u1))
            da1 = y1 + ((qv**2 / mtot) * float(np.dot(m1, y1)) / den) * u1
            c0 = (rtot - (qv**2) * float(np.dot(m1, da1))) / mtot
            out_v = np.empty(n_1d)
            out_v[0] = c0 / (qv**2)
            out_v[1:] = out_v[0] + da1
            return out_v

        def _ext_bessel_transfer(qv: float, y0: float, y1: float) -> float:
            # 49-node composite Simpson log-integral for (y1^nu K_nu(q y1)) / (y0^nu K_nu(q y0)) (zero W_g floor)
            ts = np.linspace(math.log(y0), math.log(y1), 49)
            ys = np.exp(ts)
            fv = np.array([-(qv * yv) * _besselk_ratio_prev(nu_em, qv * yv) for yv in ys])
            dt = ts[1] - ts[0]
            val = (dt / 3.0) * (fv[0] + fv[-1] + 4.0 * np.sum(fv[1:-1:2]) + 2.0 * np.sum(fv[2:-2:2]))
            return math.exp(max(val, -700.0))

        def _filon_em(qg: np.ndarray, fk: np.ndarray, rv: float) -> float:
            yg = qg * fk
            k0, k1 = qg[:-1], qg[1:]
            y0, y1 = yg[:-1], yg[1:]
            sl = (y1 - y0) / (k1 - k0)
            seg = (y0 * np.cos(k0 * rv) - y1 * np.cos(k1 * rv)) / rv + sl * (np.sin(k1 * rv) - np.sin(k0 * rv)) / (rv**2)
            return float(np.sum(seg) / (2.0 * (math.pi**2) * rv))

        # (a) Large-y (w_deep = 25000 * scale_h, y_deep / y_L ~ 444.5 >> 1) zero-floor beta transition
        w_deep = 25000.0 * scale_h
        y_deep = y_l_1d * math.exp(k_ads_bg * (w_deep - w_l_bg))
        r_char = y_deep / math.sqrt(2.0 * nu_em)
        s_pole = 0.35 * r_char
        q_deep = np.geomspace(1e-5 / r_char, 40.0 / r_char, 280)
        a_deep_k = np.empty_like(q_deep)
        for iq, qv in enumerate(q_deep):
            a_vec_q = _solve_em_1d_schur(float(qv))
            a_deep_k[iq] = float(a_vec_q[-1]) * _ext_bessel_transfer(float(qv), y_l_1d, y_deep)
        pole_deep = (1.0 / (i_gam_fe * (q_deep**2))) * np.exp(-0.25 * ((q_deep * s_pole) ** 2))
        da_deep = a_deep_k - pole_deep

        samples_bt: dict[str, Any] = {}
        max_bt_rel = 0.0
        ibeta_min = 1.0
        ibeta_max = 0.0
        for mult in (0.3, 0.7, 1.2, 2.0, 4.0):
            rv = mult * r_char
            num_a0 = float(erf(rv / s_pole)) / (4.0 * math.pi * i_gam_fe * rv) + _filon_em(q_deep, da_deep, rv)
            u_w = rv / y_deep
            x_beta = (u_w * u_w) / (1.0 + u_w * u_w)
            ib_val = float(betainc(0.5, nu_em, x_beta))
            pred_a0 = ib_val / (4.0 * math.pi * i_gam_ref * rv)
            rel_bt = abs(num_a0 - pred_a0) / max(abs(pred_a0), 1e-30)
            max_bt_rel = max(max_bt_rel, rel_bt)
            ibeta_min = min(ibeta_min, ib_val)
            ibeta_max = max(ibeta_max, ib_val)
            samples_bt[f"r_{mult:.1f}rchar"] = {
                "r_actual": rv,
                "u_r_over_y": u_w,
                "i_beta_factor": ib_val,
                "a0_num_unitQ": num_a0,
                "a0_beta_pred_unitQ": pred_a0,
                "rel_err": rel_bt,
            }

        # (b) Small-kw (w ~ 15.4 << l_AdS) live 2D finite-floor FD vs discrete finite-y0 Schur-Fourier check
        w_sm_tgt = 15.4 * scale_h
        jw_2d = int(np.argmin(np.abs(w - w_sm_tgt)))
        w_sm_act = float(w[jw_2d])
        jw_1d = int(np.argmin(np.abs(w_src - w_sm_act)))
        q_sm = np.geomspace(1e-5 / scale_h, 4.0 / scale_h, 240)
        sr_src = 3.0 * scale_h
        a_sm_k = np.empty_like(q_sm)
        for iq, qv in enumerate(q_sm):
            a_vec_q = _solve_em_1d_schur(float(qv))
            a_sm_k[iq] = float(a_vec_q[jw_1d]) * math.exp(-0.5 * ((sr_src * float(qv)) ** 2))
        s_pole_sm = math.sqrt(2.0) * sr_src
        pole_sm = (1.0 / (i_gam_fe * (q_sm**2))) * np.exp(-0.5 * ((sr_src * q_sm) ** 2))
        da_sm = a_sm_k - pole_sm
        small_kw_samples: dict[str, Any] = {}
        max_sm_rel = 0.0
        for rt in (15.0 * scale_h, 30.0 * scale_h, 50.0 * scale_h, 150.0 * scale_h):
            ir_2d = int(np.argmin(np.abs(r - rt)))
            rv_act = float(r[ir_2d])
            a0_2d_v = float(phi_coul[ir_2d, jw_2d])
            a0_schur_v = q_tot * (float(erf(rv_act / s_pole_sm)) / (4.0 * math.pi * i_gam_fe * rv_act) + _filon_em(q_sm, da_sm, rv_act))
            rel_sm = abs(a0_2d_v - a0_schur_v) / max(abs(a0_schur_v), 1e-30)
            max_sm_rel = max(max_sm_rel, rel_sm)
            small_kw_samples[f"r_{int(round(rt))}"] = {
                "r_actual": rv_act,
                "w_actual": w_sm_act,
                "a0_2d_fd": a0_2d_v,
                "a0_finite_y0_schur": a0_schur_v,
                "rel_err": rel_sm,
            }

        bessel_em_xmin = float(min(q_deep[0] * y_l_1d, q_sm[0] * y_l_1d))
        bessel_em_xmax = float(max(q_deep[-1] * y_deep, q_sm[-1] * y_l_1d))
        beta_tail_check = {
            "nu_em": nu_em,
            "w_deep": w_deep,
            "y_l_1d": y_l_1d,
            "y_deep": y_deep,
            "y_deep_over_yL": y_deep / y_l_1d,
            "r_char": r_char,
            "bessel_em_xmin": bessel_em_xmin,
            "bessel_em_xmax": bessel_em_xmax,
            "i_beta_min": ibeta_min,
            "i_beta_max": ibeta_max,
            "max_rel_err": max_bt_rel,
            "samples": samples_bt,
            "small_kw_w_actual": w_sm_act,
            "small_kw_max_rel_err": max_sm_rel,
            "small_kw_samples": small_kw_samples,
            "regime_note": "Stage-C Sec. 6 regularized-beta law applies at large y (y_deep/y_L >> 1, tested zero-floor across I_beta in [0.24, 0.9999] via discrete Schur-complement + 49-node composite Simpson exterior transfer); at w ~ 15 << l_AdS (y/y_L ~ 1.003), the live 2D box matches the discrete finite-y0 Schur-Fourier numerical solution.",
        }

    out: dict[str, Any] = {
        "slab_name": slab["name"],
        "unconfined_z4_1": unconfined_z4_1,
        "nr": nr,
        "nw": nw,
        "domain_scale": domain_scale,
        "w_max": w_max,
        "r_max": r_max,
        "wg_floor": wg_floor,
        "i_gam_ref": i_gam_ref,
        "r_window": [r_win_lo, r_win_hi],
        "r_probe": float(r_probe_tgt),
        "r_probe_over_lAdS": float(r_probe_tgt / slab["l_ads"]),
        "coulomb_slope": coul_slope,
        "coulomb_4d_ratio_at_probe": coul_4d_ratio,
        "dipole_psiM_slope": dip_slope,
        "dipole_4d_ratio_at_probe": dip_4d_ratio,
        "dipole_B2_stress_slope": b2_slope,
        "dipole_eq_aniso_at_probe": dip_eq_aniso_probe,
        "dipole_eq_aniso_all_negative": bool(np.all(eq_aniso_dip_loc[mask] < 0.0)),
        "dipole_s2_avg_aniso_at_probe": dip_s2_avg_probe,
        "dipole_s2_int_aniso_at_probe": dip_s2_int_probe,
        "dipole_s2_avg_aniso_all_positive": bool(np.all(s2_avg_aniso_dip[mask] > 0.0)),
        "dipole_s2_avg_aniso_slope": dip_s2_avg_slope,
        "dipole_s2_int_aniso_slope": dip_s2_int_slope,
        "uniform_B0_pde_rel_res": unif_pde_rel_res,
        "uniform_B0_psi_max_rel_err": unif_psi_max_rel_err,
        "uniform_B0_bi_b_ref": b_bi_b07_ref,
        "uniform_B0_aniso_local_val": unif_aniso_val,
        "uniform_B0_aniso_local_slope": unif_aniso_local_slope,
        "uniform_B0_aniso_sphere_slope": unif_aniso_sphere_slope,
        "uniform_B0_bi_s2_avg_slope": unif_s2_avg_slope,
        "g4_scope": "localized EM stress-anisotropy decay removes the 2D PDE-solved uniform-B0 Stage-C B07 Born-Infeld driving source without certifying a full 2D/3D gravitational shear flux equation",
    }
    if beta_tail_check:
        out["regularized_beta_tail_check"] = beta_tail_check
    return out


# ============================================================================
# MODULE P51B WORKER: 4TH-ORDER CONFORMAL INFINITE-AdS5 2D NONLINEAR SOLVER
# ============================================================================
def _build_conformal_stagea_bg_data(
    eps_bg: float = 0.08, kap5_val: float = 0.45, alp_f: float = 0.0
) -> dict[str, Any]:
    """Solves the exact 1D conformal Stage-A background with full Stage-C A00 Weyl K(sig), U_E(sig)."""
    l_w = 30.0
    d2v_sb = float(_stagea_u_all(np.array([STAGEA_SB]), eps_bg, pref=1.0)[2][0])

    def _ode(_w: np.ndarray, y: np.ndarray, p: np.ndarray) -> np.ndarray:
        s_, sp_, a_, ap_, _z = y
        l5 = p[0]
        _, _, _, _, k_s, dk_s, _, due = _stagea_weyl_funcs(s_, kap5_val, l5, eps_bg, alp_f)
        spp = (-4.0 * ap_ * k_s * sp_ - 0.5 * dk_s * (sp_**2) + due) / k_s
        return np.vstack([sp_, spp, ap_, -kap5_val * k_s * (sp_**2), np.exp(-a_)])

    def _bc(ya: np.ndarray, yb: np.ndarray, p: np.ndarray) -> np.ndarray:
        l5 = p[0]
        ka_ = -yb[3]
        m_e2 = d2v_sb - (40.0 / 3.0) * alp_f * l5 / STAGEA_XB
        beta_ = -2.0 * ka_ + math.sqrt(4.0 * ka_**2 + max(m_e2, 1e-12))
        ham_b = 2.0 * (ka_**2) + kap5_val * l5
        return np.array([ya[0], ya[2], ya[3], ya[4], yb[1] + beta_ * (yb[0] - STAGEA_SB), ham_b])

    w_init = np.linspace(0.0, l_w, 401)
    s_g = STAGEA_SB * np.tanh(0.8 * w_init)
    sp_g = STAGEA_SB * 0.8 / (np.cosh(0.8 * w_init) ** 2)
    ap_g = -kap5_val * np.cumsum(sp_g**2) * (l_w / 400.0)
    a_g = np.cumsum(ap_g) * (l_w / 400.0)
    z_g = np.cumsum(np.exp(-a_g)) * (l_w / 400.0)
    l5_g = -2.0 * (ap_g[-1] ** 2) / kap5_val
    sol = solve_bvp(
        _ode,
        _bc,
        w_init,
        np.vstack([s_g, sp_g, a_g, ap_g, z_g]),
        p=np.array([l5_g]),
        tol=1e-11,
        max_nodes=30000,
    )

    w_d = np.linspace(0.0, l_w, 4001)
    s_d, sp1_d, a_d, ap_d, z_d = sol.sol(w_d)
    lam5 = float(sol.p[0])
    k_ads = float(-ap_d[-1])
    z4_d, _, _, _, k_d, dk_d, ue_d, due_d = _stagea_weyl_funcs(s_d, kap5_val, lam5, eps_bg, alp_f)
    ham_max = float(np.max(np.abs(2.0 * (ap_d**2) - kap5_val * (0.5 * k_d * (sp1_d**2) - ue_d))))
    sp2_d = (-4.0 * ap_d * k_d * sp1_d - 0.5 * dk_d * (sp1_d**2) + due_d) / k_d
    e2a_d = np.exp(2.0 * a_d)
    i_tot = float(2.0 * _trapz_1d(e2a_d, w_d) + e2a_d[-1] / k_ads)
    return {
        "bvp_success": bool(sol.success),
        "kap5": kap5_val,
        "eps_bg": eps_bg,
        "alp_f": alp_f,
        "k_ads": k_ads,
        "l_ads": 1.0 / k_ads,
        "lam5": lam5,
        "i_tot": i_tot,
        "ham_max": ham_max,
        "k_sig_center": float(k_d[0]),
        "k_sig_max": float(np.max(k_d)),
        "z_d": z_d,
        "a_d": a_d,
        "az_d": np.exp(a_d) * ap_d,
        "azz_d": np.exp(2.0 * a_d) * (-kap5_val * k_d * (sp1_d**2) + ap_d**2),
        "s_d": s_d,
        "sz_d": np.exp(a_d) * sp1_d,
        "szz_d": np.exp(2.0 * a_d) * (sp2_d + ap_d * sp1_d),
        "w_d": w_d,
        "z4_d": z4_d,
    }


def _run_conformal_2d_job(job: dict[str, Any]) -> dict[str, Any]:
    """Top-level picklable worker for ProcessPoolExecutor (deterministic, zero RNG).

    Uses uniformly 4th-order operators (6-pt outer d2, M9), collision-free stride=7 untruncated
    complex-step Jacobians (C1, H-R2-2), 6th-order z=0 extrapolation (M9), exact nonlinear Komar
    mass M_K = R^2 e^{a-b} a' (H9), fixed-physical-radius cubic-spline extraction at
    R = 30, 60, 80 (plus R = 110 when ra[-2] > 110, H-R2-2), fixed-ball slab deformation
    energies (r <= 20, r <= 80), log-log splined localized BI EM stress anisotropy with exact
    Phi(R) = 4 pi R^2 J(R) consistency (C-R2-2), and both global & core (Z4 > 1e-4) max(E/b)
    diagnostics (H-R2-1).
    """
    t_s = time.perf_counter()
    nr = int(job["nr"])
    nz = int(job["nz"])
    l_r = float(job.get("l_r", 12.0))
    l_z = float(job.get("l_z", 5.0))
    c_list = list(job["c_list"])
    use_em = bool(job.get("use_em", False))
    q_em = float(job.get("q_em", 0.45))
    b_bi = float(job.get("b_bi", 0.50))
    eps_em_reg = float(job.get("eps_em_reg", 1e-8))
    bg = job["bg"]
    alp_f = float(bg["alp_f"])
    if "alp_f" in job and abs(float(job["alp_f"]) - alp_f) > 1e-15:
        raise ValueError("Job alp_f must exactly match background bg['alp_f']")

    kap5_val = bg["kap5"]
    eps_bg = bg["eps_bg"]
    k_ads = bg["k_ads"]
    lam5_f = bg["lam5"]
    i_tot = bg["i_tot"]
    z_d = bg["z_d"]
    z_l = float(z_d[-1])
    a_l = float(bg["a_d"][-1])

    spl_a = make_interp_spline(z_d, bg["a_d"], k=5)
    spl_az = make_interp_spline(z_d, bg["az_d"], k=5)
    spl_azz = make_interp_spline(z_d, bg["azz_d"], k=5)
    spl_s = make_interp_spline(z_d, bg["s_d"], k=5)
    spl_sz = make_interp_spline(z_d, bg["sz_d"], k=5)
    spl_szz = make_interp_spline(z_d, bg["szz_d"], k=5)

    def _eval_bg_z(za: np.ndarray) -> tuple[np.ndarray, ...]:
        ao, azo, azzo, so, szo, szzo = [np.empty_like(za) for _ in range(6)]
        mi = za <= z_l
        if np.any(mi):
            zi = za[mi]
            ao[mi] = spl_a(zi)
            azo[mi] = spl_az(zi)
            azzo[mi] = spl_azz(zi)
            so[mi] = spl_s(zi)
            szo[mi] = spl_sz(zi)
            szzo[mi] = spl_szz(zi)
        mo = ~mi
        if np.any(mo):
            zo = za[mo]
            ema = math.exp(-a_l) + k_ads * (zo - z_l)
            ao[mo] = -np.log(ema)
            azo[mo] = -k_ads / ema
            azzo[mo] = (k_ads / ema) ** 2
            so[mo] = STAGEA_SB
            szo[mo] = 0.0
            szzo[mo] = 0.0
        return ao, azo, azzo, so, szo, szzo

    nf = 8 if use_em else 7
    du = 1.0 / nr
    u = (np.arange(nr) + 0.5) * du
    r_1d = l_r * u / (1.0 - u * u)
    dr_du = l_r * (1.0 + u * u) / ((1.0 - u * u) ** 2)
    d2r_du2 = l_r * 2.0 * u * (3.0 + u * u) / ((1.0 - u * u) ** 3)

    dv = 1.0 / nz
    v = (np.arange(nz) + 0.5) * dv
    z_1d = l_z * v / (1.0 - v * v)
    dz_dv = l_z * (1.0 + v * v) / ((1.0 - v * v) ** 2)
    d2z_dv2 = l_z * 2.0 * v * (3.0 + v * v) / ((1.0 - v * v) ** 3)

    a0_1d, a0z_1d, a0zz_1d, s0_1d, s0z_1d, s0zz_1d = _eval_bg_z(z_1d)
    du1_e, du2_e = build_ops_1d_4th_cell_dir(nr, du, +1.0)
    du1_o, du2_o = build_ops_1d_4th_cell_dir(nr, du, -1.0)
    dv1_e, dv2_e = build_ops_1d_4th_cell_dir(nz, dv, +1.0)
    dv1_o, dv2_o = build_ops_1d_4th_cell_dir(nz, dv, -1.0)
    dr1_e = (1.0 / dr_du)[:, None] * du1_e
    dr2_e = (1.0 / (dr_du**2))[:, None] * du2_e - (d2r_du2 / (dr_du**3))[:, None] * du1_e
    dr1_o = (1.0 / dr_du)[:, None] * du1_o
    dr2_o = (1.0 / (dr_du**2))[:, None] * du2_o - (d2r_du2 / (dr_du**3))[:, None] * du1_o
    dz1_e = (1.0 / dz_dv)[:, None] * dv1_e
    dz2_e = (1.0 / (dz_dv**2))[:, None] * dv2_e - (d2z_dv2 / (dz_dv**3))[:, None] * dv1_e
    dz1_o = (1.0 / dz_dv)[:, None] * dv1_o
    dz2_o = (1.0 / (dz_dv**2))[:, None] * dv2_o - (d2z_dv2 / (dz_dv**3))[:, None] * dv1_o

    r_2d = r_1d[:, None] * np.ones((1, nz))
    a0_2d = np.ones((nr, 1)) * a0_1d[None, :]
    a0z_2d = np.ones((nr, 1)) * a0z_1d[None, :]
    a0zz_2d = np.ones((nr, 1)) * a0zz_1d[None, :]
    s0_2d = np.ones((nr, 1)) * s0_1d[None, :]
    s0z_2d = np.ones((nr, 1)) * s0z_1d[None, :]
    s0zz_2d = np.ones((nr, 1)) * s0zz_1d[None, :]

    names = ["a", "b", "c", "d", "f", "sig", "psi"] + (["A0"] if use_em else [])
    r_ops = [(dr1_e, dr2_e)] * 4 + [(dr1_o, dr2_o)] + [(dr1_e, dr2_e)] * (3 if use_em else 2)
    z_ops = [(dz1_e, dz2_e)] * 4 + [(dz1_o, dz2_o), (dz1_o, dz2_o), (dz1_e, dz2_e)] + ([(dz1_e, dz2_e)] if use_em else [])
    m_psi, m_ext, lam4, lam6, om = 1.0, 0.15, 2.5, 1.5, 0.80

    z4_1d = (1.0 - (s0_1d**2) / STAGEA_XB) ** 2
    dz4_1d = -4.0 * (s0_1d / STAGEA_XB) * (1.0 - (s0_1d**2) / STAGEA_XB)
    e2a_1d = np.exp(2.0 * a0_1d)
    h_z = -(z4_1d[:, None] * (dz2_e + (3.0 * a0z_1d)[:, None] * dz1_e) + (dz4_1d * s0z_1d)[:, None] * dz1_e) + np.diag(
        e2a_1d * (z4_1d * (m_psi**2) + m_ext**2)
    )
    act = np.where(z4_1d > 1e-4)[0]
    ev_z, evec_z = np.linalg.eig(np.linalg.solve(np.diag(z4_1d[act]), h_z[np.ix_(act, act)]))
    best_k = next(kk for kk in np.argsort(ev_z.real) if ev_z[kk].real > 0.0)
    chi0 = np.zeros(nz)
    chi0[act] = evec_z[:, best_k].real
    chi0 /= chi0[0]

    def _eval_x(xv: np.ndarray, c_v: float, need_raw: bool = False) -> Any:
        xm = xv.reshape(nf, nr, nz)
        fd: dict[str, tuple[np.ndarray, ...]] = {}
        for kk, nm in enumerate(names):
            fk = xm[kk]
            dr1, dr2 = r_ops[kk]
            dz1, dz2 = z_ops[kk]
            fr = dr1 @ fk
            frr = dr2 @ fk
            fz = fk @ dz1.T
            fzz = fk @ dz2.T
            frz = fr @ dz1.T
            if nm == "sig":
                fd[nm] = (s0_2d + fk, fr, s0z_2d + fz, frr, s0zz_2d + fzz, frz)
            else:
                fd[nm] = (fk, fr, fz, frr, fzz, frz)
        return eval_5d_conformal_bi(
            r_2d,
            a0_2d,
            a0z_2d,
            a0zz_2d,
            kap5_val,
            lam5_f,
            eps_bg,
            om,
            m_psi,
            lam4,
            lam6,
            m_ext,
            q_em,
            b_bi,
            alp_f,
            fd,
            c_gm=c_v,
            use_em=use_em,
            eps_em_reg=eps_em_reg,
            need_raw=need_raw,
        )

    bg_chk = _eval_x(np.zeros(nf * nr * nz), 0.0, need_raw=True)
    bg_max_res = float(np.max(np.abs(bg_chk["res"])))
    bg_max_xi = float(np.sqrt(np.max(np.abs(bg_chk["xi2"]))))
    bg_sqrt_g = bg_chk["sqrt_g_no_th"]
    bg_rho_sig = bg_chk["rho_sig_bg_meas"]

    # Fixed-BG Z4-Q-ball seed using exact complex-step stride=7 Jacobian
    x_arr = np.zeros((nf, nr, nz))
    p_cur = 1.0 * np.exp(-((r_1d[:, None] / 2.5) ** 2)) * chi0[None, :]
    for _ in range(18):
        x_arr[6] = p_cur
        rp = _eval_x(x_arr.reshape(-1), 0.0)[6]
        rm = float(np.max(np.abs(rp)))
        if rm < 1e-13:
            break
        rows, cols, vals = [], [], []
        for ci_c in range(7):
            for cj_c in range(7):
                ii_c = np.arange(ci_c, nr, 7)
                jj_c = np.arange(cj_c, nz, 7)
                if len(ii_c) == 0 or len(jj_c) == 0:
                    continue
                ii_m, jj_m = np.meshgrid(ii_c, jj_c, indexing="ij")
                xp = x_arr.astype(np.complex128)
                xp[6, ii_m, jj_m] += 1e-30j
                dr_p = _eval_x(xp.reshape(-1), 0.0)[6].imag / 1e-30
                for di_o in range(-2, 5):
                    for dj_o in range(-2, 5):
                        ti, tj = ii_m + di_o, jj_m + dj_o
                        mm = (ti >= 0) & (ti < nr) & (tj >= 0) & (tj < nz)
                        vv = dr_p[ti[mm], tj[mm]]
                        nm_m = np.abs(vv) > 0.0
                        if np.any(nm_m):
                            rows.append(ti[mm][nm_m] * nz + tj[mm][nm_m])
                            cols.append(ii_m[mm][nm_m] * nz + jj_m[mm][nm_m])
                            vals.append(vv[nm_m])
        dp = splu(sparse.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nr * nz, nr * nz))).solve(-rp.reshape(-1)).reshape(nr, nz)
        step = 1.0
        for _s in range(10):
            xc = x_arr.copy()
            xc[6] = p_cur + step * dp
            if float(np.max(np.abs(_eval_x(xc.reshape(-1), 0.0)[6]))) < rm or step < 1e-3:
                p_cur = p_cur + step * dp
                break
            step *= 0.5
    x_arr[6] = p_cur
    x_vec = x_arr.reshape(-1)
    qball_seed_res = float(np.max(np.abs(_eval_x(x_vec, 0.0)[6])))

    g4_inf = 3.0 * kap5_val / (8.0 * math.pi * i_tot)
    f_d = 1.0 + alp_f * bg["z4_d"]
    i_gam = float(2.0 * _trapz_1d(bg["z4_d"] * (f_d ** (-1.0 / 3.0)), bg["w_d"]))

    def _newton_solve(x_start: np.ndarray, c_v: float, max_it: int = 14) -> tuple[np.ndarray, int, float, bool, str]:
        xv = x_start.copy()
        n_tot_v = nf * nr * nz
        last_rm = 1e99
        it_done = 0
        fail_reason = ""
        for it in range(max_it):
            try:
                rg = _eval_x(xv, c_v)
            except ValueError as exc:
                fail_reason = str(exc)
                return xv, it_done, last_rm, False, fail_reason
            rm = float(np.max(np.abs(rg)))
            last_rm = rm
            it_done = it
            if rm < 1e-11:
                return xv, it_done, rm, True, ""
            rows, cols, vals = [], [], []
            for kf in range(nf):
                for ci_c in range(7):
                    for cj_c in range(7):
                        ii_c = np.arange(ci_c, nr, 7)
                        jj_c = np.arange(cj_c, nz, 7)
                        if len(ii_c) == 0 or len(jj_c) == 0:
                            continue
                        ii_m, jj_m = np.meshgrid(ii_c, jj_c, indexing="ij")
                        xp = xv.astype(np.complex128).reshape(nf, nr, nz)
                        xp[kf, ii_m, jj_m] += 1e-30j
                        dr_v = _eval_x(xp.reshape(-1), c_v).imag / 1e-30
                        for di_o in range(-2, 5):
                            for dj_o in range(-2, 5):
                                ti, tj = ii_m + di_o, jj_m + dj_o
                                mm = (ti >= 0) & (ti < nr) & (tj >= 0) & (tj < nz)
                                cidx = (kf * nr + ii_m[mm]) * nz + jj_m[mm]
                                for rf in range(nf):
                                    vv = dr_v[rf, ti[mm], tj[mm]]
                                    nm_m = np.abs(vv) > 0.0
                                    if np.any(nm_m):
                                        rows.append((rf * nr + ti[mm][nm_m]) * nz + tj[mm][nm_m])
                                        cols.append(cidx[nm_m])
                                        vals.append(vv[nm_m])
            dx = splu(sparse.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_tot_v, n_tot_v))).solve(-rg.reshape(-1))
            step = 1.0
            accepted = False
            step_err = ""
            for _s in range(12):
                try:
                    rc = float(np.max(np.abs(_eval_x(xv + step * dx, c_v))))
                except ValueError as exc:
                    step_err = str(exc)
                    rc = 1e99
                if rc < rm:
                    xv = xv + step * dx
                    accepted = True
                    it_done = it + 1
                    break
                step *= 0.5
            if not accepted:
                fail_reason = step_err if step_err else "Line search failed to decrease residual"
                return xv, it_done, last_rm, False, fail_reason
        try:
            rg_end = _eval_x(xv, c_v)
            last_rm = float(np.max(np.abs(rg_end)))
        except ValueError as exc:
            return xv, it_done, last_rm, False, str(exc)
        conv_end = bool(last_rm < 1e-10)
        return xv, it_done, last_rm, conv_end, ("" if conv_end else "Reached max Newton iterations")

    steps_out = []
    vol_w = 4.0 * math.pi * (dr_du[:, None] * du) * 2.0 * (dz_dv[None, :] * dv)
    for c_gm in c_list:
        x_vec, it_n, rm_f, conv, fail_msg = _newton_solve(x_vec, c_gm, max_it=14)
        if not conv:
            steps_out.append({
                "c_gm": float(c_gm),
                "converged": False,
                "newton_iters": int(it_n),
                "max_res": rm_f if math.isfinite(rm_f) else 1e99,
                "failure_reason": fail_msg,
                "r_samples": None,
                "em": None,
            })
            continue
        out = _eval_x(x_vec, c_gm, need_raw=True)
        xf = x_vec.reshape(nf, nr, nz)
        m_matter = float(np.sum(vol_w * out["sqrt_g_no_th"] * out["rho_tot"]))
        # Smooth cubic-spline radial integration to exact coordinate cutoffs r = 20 and r = 80 (M-R3-3):
        # avoids binary cell-center edge snapping (r_edge 68.9 vs 92.9 across 24/32/48 grids).
        dsig_shell_u = 4.0 * math.pi * dr_du * np.sum(
            (2.0 * dz_dv[None, :] * dv) * bg_sqrt_g * (out["rho_sig_bg_meas"] - bg_rho_sig),
            axis=1,
        )
        spl_dsig_u = make_interp_spline(
            np.concatenate([[0.0], u[:-1]]),
            np.concatenate([[0.0], dsig_shell_u[:-1]]),
            k=3,
        )
        u_cut_20 = (2.0 * 20.0) / (l_r + math.hypot(l_r, 40.0))
        u_cut_80 = (2.0 * 80.0) / (l_r + math.hypot(l_r, 160.0))
        delta_e_sig_r20 = float(spl_dsig_u.integrate(0.0, u_cut_20))
        delta_e_sig_r80 = float(spl_dsig_u.integrate(0.0, u_cut_80))
        nec_int = float(np.sum(vol_w * out["sqrt_g_no_th"] * out["nec_tot"]))
        nec_min = float(np.min(out["nec_tot"]))

        # 6th-order even z=0 extrapolation from cell centers z_0=0.5dv, z_1=1.5dv, z_2=2.5dv (M9)
        a_br = (150.0 * xf[0, :, 0] - 25.0 * xf[0, :, 1] + 3.0 * xf[0, :, 2]) / 128.0
        b_br = (150.0 * xf[1, :, 0] - 25.0 * xf[1, :, 1] + 3.0 * xf[1, :, 2]) / 128.0
        c_br = (150.0 * xf[2, :, 0] - 25.0 * xf[2, :, 1] + 3.0 * xf[2, :, 2]) / 128.0
        ra = r_1d * np.exp(c_br)
        dra = np.exp(c_br) * (1.0 + r_1d * (dr1_e @ c_br))
        m_ms = 0.5 * ra * (1.0 - np.exp(-2.0 * b_br) * (dra**2))
        # Exact nonlinear Komar mass M_K = R^2 e^{a-b} a' (H9)
        m_kom = (ra**2) * np.exp(a_br - b_br) * (dr1_e @ a_br)

        # Cubic-spline interpolation to EXACT fixed physical areal radii R = 30, 60, 80 (+ R = 110 on 32/48, H-R2-2)
        spl_mkom = make_interp_spline(ra[:-1], m_kom[:-1], k=3)
        spl_mms = make_interp_spline(ra[:-1], m_ms[:-1], k=3)
        spl_gam = make_interp_spline(ra[:-1], (m_ms / m_kom)[:-1], k=3)
        r_tgts = (30.0, 60.0, 80.0, 110.0) if float(ra[-2]) > 110.0 else (30.0, 60.0, 80.0)
        r_samples = {}
        for r_tgt in r_tgts:
            mk_r = float(spl_mkom(r_tgt))
            mm_r = float(spl_mms(r_tgt))
            gm_r = float(spl_gam(r_tgt))
            r_samples[f"R_{int(r_tgt)}"] = {
                "R_areal_fixed": float(r_tgt),
                "R_over_lAdS": float(r_tgt * k_ads),
                "M_Kom_over_G4M_matter": float(mk_r / (g4_inf * m_matter)),
                "M_MS_over_G4M_matter": float(mm_r / (g4_inf * m_matter)),
                "gamma_inv": gm_r,
            }

        step_rec: dict[str, Any] = {
            "c_gm": float(c_gm),
            "converged": True,
            "newton_iters": int(it_n),
            "max_res": rm_f,
            "failure_reason": "",
            "min_a": float(np.min(xf[0])),
            "min_e2a": float(np.exp(2.0 * np.min(xf[0]))),
            "max_dsig_over_sb": float(np.max(np.abs(xf[5])) / STAGEA_SB),
            "max_psi": float(np.max(np.abs(xf[6]))),
            "psi_z_end": float(np.max(np.abs(xf[6, :, -1]))),
            "max_ric2": float(np.max(out["ric2"])),
            "max_abs_xi": float(np.sqrt(np.max(np.abs(out["xi2"])))),
            "max_abs_raw_ein": float(np.max(np.abs(out["raw_res"]))),
            "G4_M_matter": float(g4_inf * m_matter),
            "delta_E_sigma_r20": delta_e_sig_r20,
            "delta_E_sigma_r80": delta_e_sig_r80,
            "nec_integral_5d": nec_int,
            "nec_min_5d": nec_min,
            "r_samples": r_samples,
        }
        if use_em:
            q_tot = float(np.sum(vol_w * out["sqrt_g_no_th"] * out["q_dens"]))
            a0_br = (150.0 * xf[7, :, 0] - 25.0 * xf[7, :, 1] + 3.0 * xf[7, :, 2]) / 128.0
            q4d = q_tot / (4.0 * math.pi * i_gam)
            spl_coul = make_interp_spline(ra[:-1], (-ra * a0_br / q4d)[:-1], k=3)
            # Bulk-weighted localized BI EM stress anisotropy (C-R2-2):
            #   J_aniso(R) = int_0^oo (sqrt(-g)/(r^2 sin th)) (T^th_th - T^r_r)_BI dz > 0 (scales as R^{-4})
            #   Phi_aniso(R) = 4 pi R^2 J_aniso(R) > 0 (scales as R^{-2}).
            # Spline log(J_aniso) vs log(R) so steep r^{-4} decay has zero cubic overshoot and
            # compute Phi_aniso(R) = 4 pi R^2 J_aniso(R) directly for exact ratio 1.0.
            em_aniso_loc = np.sum(
                (dz_dv[None, :] * dv) * (out["sqrt_g_no_th"] / (r_2d**2)) * out["t_bi_shear_signed"],
                axis=1,
            )
            em_aniso_sph = 4.0 * math.pi * (ra**2) * em_aniso_loc
            m_em = (ra[:-1] >= 20.0) & (ra[:-1] <= 80.0)
            lr_em = np.log(ra[:-1][m_em])
            j_loc_slope = float(np.polyfit(lr_em, np.log(np.maximum(np.abs(em_aniso_loc[:-1][m_em]), 1e-300)), 1)[0])
            phi_sph_slope = float(np.polyfit(lr_em, np.log(np.maximum(np.abs(em_aniso_sph[:-1][m_em]), 1e-300)), 1)[0])
            spl_log_j = make_interp_spline(np.log(ra[:-1]), np.log(np.maximum(em_aniso_loc[:-1], 1e-300)), k=3)
            j_r30 = math.exp(float(spl_log_j(math.log(30.0))))
            j_r80 = math.exp(float(spl_log_j(math.log(80.0))))
            phi_r30 = 4.0 * math.pi * (30.0**2) * j_r30
            phi_r80 = 4.0 * math.pi * (80.0**2) * j_r80
            er_arr = out["e_rat"]
            idx_g = np.unravel_index(int(np.argmax(er_arr)), er_arr.shape)
            z4_tot = (1.0 - ((s0_2d + xf[5]) ** 2) / STAGEA_XB) ** 2
            er_core = np.where(z4_tot > 1e-4, er_arr, 0.0)
            step_rec["em"] = {
                "Q_tot": q_tot,
                "I_gam": i_gam,
                "max_E_over_b": float(er_arr[idx_g]),
                "max_E_over_b_core": float(np.max(er_core)),
                "z_at_max_E_over_b": float(z_1d[idx_g[1]]),
                "z4_at_max_E_over_b": float(z4_tot[idx_g]),
                "coulomb_4d_ratio_R30": float(spl_coul(30.0)),
                "coulomb_4d_ratio_R60": float(spl_coul(60.0)),
                "coulomb_4d_ratio_R80": float(spl_coul(80.0)),
                "em_aniso_local_R30": j_r30,
                "em_aniso_local_R80": j_r80,
                "em_aniso_sphere_R30": phi_r30,
                "em_aniso_sphere_R80": phi_r80,
                "em_aniso_all_positive_in_window": bool(np.all(em_aniso_loc[:-1][m_em] > 0.0)),
                "em_aniso_local_decay_slope": j_loc_slope,
                "em_aniso_sphere_decay_slope": phi_sph_slope,
            }
        steps_out.append(step_rec)

    return {
        "job_id": job["job_id"],
        "nr": nr,
        "nz": nz,
        "use_em": use_em,
        "q_em": q_em,
        "b_bi": b_bi,
        "alp_f": alp_f,
        "eps_em_reg": eps_em_reg,
        "bg_max_res": bg_max_res,
        "bg_max_xi": bg_max_xi,
        "qball_seed_res": qball_seed_res,
        "steps": steps_out,
        "runtime_s": round(time.perf_counter() - t_s, 3),
    }


def eval_5d_throat_nec_quadrature(slab: dict[str, Any], r_phys_throat: float = 2.0) -> dict[str, Any]:
    """
    Independent raw 4th-order finite-difference 5D Christoffel, Riemann, & Ricci curvature
    quadrature of the T6 conditional flare-out identity on a constant-physical-radius warped 5D throat
      R(l, w) = sqrt(r_phys^2 e^{-2 A0(w)} + l^2),  Phi = 0,  beta = 0
    embedded in the live warped thick-brane background A0(w) (H8, M-R2-2).
    This throat keeps physical areal radius R_phys(0, w) = r_phys constant as w -> oo,
    giving exact angular sectional curvature K_{th,ph}|_{l=0} = 1 / r_phys^2 (verified directly
    from raw FD Riemann component R^th_{ph,th,ph} / g_{ph,ph}).
    Qualification: the exterior integral beyond w = L extrapolates the endpoint contraction
    analytically; global exterior AdS5 regularity is an explicit conditional hypothesis.
    """
    w = slab["w"]
    a0 = slab["a_vec"]
    kap5 = slab["kap5"]
    k_ads = slab["k_ads"]
    d1_e = slab["ops"]["d1_e"]
    nw = len(w)

    # 5-point 4th-order stencil in l around the throat l = 0
    dl = 1e-3
    e2a = np.exp(2.0 * a0)
    c1_l = np.array([1.0, -8.0, 0.0, 8.0, -1.0]) / (12.0 * dl)
    # Compute raw 4th-order FD in l using 9 l-points so both first
    # and second l-derivatives of g come purely from raw finite differences.
    l_pts9 = np.arange(-4, 5, dtype=float) * dl
    g9 = np.zeros((5, 5, 9, nw))
    g9[0, 0] = -e2a[None, :]
    g9[1, 1] = e2a[None, :]
    g9[2, 2] = (r_phys_throat**2) + e2a[None, :] * ((l_pts9[:, None]) ** 2)
    g9[3, 3] = g9[2, 2]
    g9[4, 4] = 1.0
    ginv9 = np.zeros_like(g9)
    for idx in range(5):
        ginv9[idx, idx] = 1.0 / g9[idx, idx]

    # First derivatives on inner 5 l-points (indices 2..6 of 9-point grid)
    dg_5 = np.zeros((5, 5, 5, 5, nw))
    for k_l in range(5):
        ic = k_l + 2
        dg_5[:, :, 1, k_l, :] = np.tensordot(c1_l, g9[:, :, ic - 2 : ic + 3, :], axes=([0], [2]))
        for m_i in range(5):
            dg_5[m_i, m_i, 4, k_l, :] = d1_e @ g9[m_i, m_i, ic, :]
    glow_5 = 0.5 * (dg_5 + np.transpose(dg_5, (0, 2, 1, 3, 4)) - np.transpose(dg_5, (2, 0, 1, 3, 4)))
    gam_5 = np.einsum("mskw,spqkw->mpqkw", ginv9[:, :, 2:7, :], glow_5)

    # At l = 0 (index 2 of gam_5): d_l Gamma via 5-pt FD, d_w Gamma via d1_e
    gam0 = gam_5[:, :, :, 2, :]
    dgam_l = np.tensordot(c1_l, gam_5, axes=([0], [3]))
    dgam_w = np.einsum("ij,mpqj->mpqi", d1_e, gam0)
    dgam0 = np.zeros((5, 5, 5, 5, nw))
    dgam0[:, :, :, 1, :] = dgam_l
    dgam0[:, :, :, 4, :] = dgam_w

    ric0 = (
        np.einsum("mpqmw->pqw", dgam0)
        - np.einsum("mpmqw->pqw", dgam0)
        + np.einsum("mmsw,spqw->pqw", gam0, gam0)
        - np.einsum("mqsw,spmw->pqw", gam0, gam0)
    )
    ric0[2, 2] += 1.0
    ric0[3, 3] += 1.0

    # Hybrid angular sectional curvature K_{th,ph}|_{l=0, th=pi/2} = R^2_{323} / g_{33}:
    # analytic intrinsic unit-sphere derivative d_th Gamma^2_{33} = +1 combined with FD radial/bulk Christoffels.
    r2323_fd = (
        1.0
        + np.einsum("sw,sw->w", gam0[2, 2], gam0[:, 3, 3])
        - np.einsum("sw,sw->w", gam0[2, 3], gam0[:, 3, 2])
    )
    k_ang_fd = r2323_fd / g9[3, 3, 4, :]
    k_ang_exact = 1.0 / (r_phys_throat**2)
    ang_curv_max = float(np.max(np.abs(k_ang_fd)))
    ang_curv_exact_err = float(np.max(np.abs(k_ang_fd - k_ang_exact)))

    # Radial null vector k^M = (e^{-A0}, e^{-A0}, 0, 0, 0) => G_{MN} k^M k^N = R_{MN} k^M k^N
    gn_kk_fd = np.exp(-2.0 * a0) * (ric0[0, 0] + ric0[1, 1])
    r0_sq = (r_phys_throat**2) * np.exp(-2.0 * a0)
    lhs_integrand_fd = -np.exp(4.0 * a0) * r0_sq * gn_kk_fd
    lhs_box_fd = float(2.0 * (slab["iw"] @ lhs_integrand_fd))
    # Analytic endpoint tail extrapolation beyond w = L (qualified in exterior_regularity_qualification)
    lhs_tail_fd = float((-r_phys_throat**2 * gn_kk_fd[-1]) * e2a[-1] / k_ads)
    lhs_tot_fd = lhs_box_fd + lhs_tail_fd

    # Independent T6 analytical flare-out integral: 2 * int_{-oo}^{oo} e^{2 A0} dw = 2 * I_tot
    t6_flare_pred = 2.0 * slab["i_tot"]
    # Required 5D NEC integral from Einstein equation G_{kk} = 3 kap5 T_{kk} => int W T_{kk} = -LHS / (3 kap5)
    nec_int_fd = -lhs_tot_fd / (3.0 * kap5)
    rel_err = abs(lhs_tot_fd - t6_flare_pred) / max(abs(t6_flare_pred), 1e-30)
    return {
        "slab_name": slab["name"],
        "throat_ansatz": "constant_physical_radius R(l,w) = sqrt(r_phys^2 e^{-2 A0(w)} + l^2)",
        "exterior_regularity_qualification": "exterior integral beyond w=L uses analytic endpoint extrapolation of gn_kk_fd[-1]; global asymptotic AdS5 regularity is a conditional hypothesis of T6, not independently proved here",
        "r_phys_throat": r_phys_throat,
        "max_abs_angular_curvature": ang_curv_max,
        "angular_curvature_vs_inv_rp2_err": ang_curv_exact_err,
        "gn_kk_fd_center": float(gn_kk_fd[0]),
        "gn_kk_fd_edge": float(gn_kk_fd[-1]),
        "flare_out_lhs_fd_integral": lhs_tot_fd,
        "t6_flare_out_pred_2Itot": t6_flare_pred,
        "required_5d_nec_integral": nec_int_fd,
        "identity_rel_err": rel_err,
        "violates_5d_nec": bool(nec_int_fd < 0.0),
    }


# ============================================================================
# MODULE P51B: ORCHESTRATE ALL LIVE NUMERICAL SUITES (USING AVAILABLE CPUS)
# ============================================================================
def run_p51b_numerics(stage_c_data: dict[str, Any]) -> dict[str, Any]:
    t_start = time.perf_counter()

    # 1. Live physical Stage-A and Arch2 H=8 slabs + mandatory fail-closed Stage-C cross-check
    slab_stagea = solve_physical_stage_a_slab(n_half=401)
    slab_arch2 = solve_physical_arch2_h8_slab(stage_c_data, n_half=401)
    sc_b = stage_c_data["suite_b_metrics"]
    ref_vals = {
        "stageA_kAds": float(sc_b["stageASlab"]["kAdsPhys"]),
        "stageA_iTot": float(sc_b["stageASlab"]["iTotPhys"]),
        "arch2_kAds": float(sc_b["slab"]["kAds"]),
        "arch2_iTot": float(sc_b["slab"]["iTot"]),
        "arch2_iGam": float(sc_b["photonDirac"]["iGamTot"]),
    }
    stage_c_ref = {
        "ref_values": ref_vals,
        "stageA_kAds_rel_err": abs(slab_stagea["k_ads"] - ref_vals["stageA_kAds"]) / ref_vals["stageA_kAds"],
        "stageA_iTot_rel_err": abs(slab_stagea["i_tot"] - ref_vals["stageA_iTot"]) / ref_vals["stageA_iTot"],
        "arch2_kAds_rel_err": abs(slab_arch2["k_ads"] - ref_vals["arch2_kAds"]) / ref_vals["arch2_kAds"],
        "arch2_iTot_rel_err": abs(slab_arch2["i_tot"] - ref_vals["arch2_iTot"]) / ref_vals["arch2_iTot"],
        "arch2_iGam_rel_err": abs(slab_arch2["i_gam"] - ref_vals["arch2_iGam"]) / ref_vals["arch2_iGam"],
    }

    # Multi-decade Garriga-Tanaka crossover (BOTH Closures A & B + 560/1120 Filon refinement + Arch2 5-decade table)
    gt_stagea = solve_multidecade_gt_on_slab(slab_stagea, unwarped_control=False, compute_arch2_decades=False)
    gt_arch2 = solve_multidecade_gt_on_slab(slab_arch2, unwarped_control=False, compute_arch2_decades=True)
    gt_unwarped = solve_multidecade_gt_on_slab(slab_arch2, unwarped_control=True, compute_arch2_decades=False)

    # 2. Live 2D (r, w) confined EM independently on BOTH physical Stage-A AND Arch2 H=8
    #    with SYMMETRIC grid, floor, and fixed-spacing outer-boundary refinements on BOTH slabs (M-R3-4),
    #    matched Arch2 Z4=1 control, live 2D PDE uniform-B0 BVP (H-R3-2), & zero-floor beta transition (M-R2-1)
    em2d_stagea = solve_2d_confined_em(slab_stagea, unconfined_z4_1=False, nr=240, nw=120, wg_floor=1e-14, domain_scale=1.0, do_beta_tail_check=False)
    em2d_stagea_fine = solve_2d_confined_em(slab_stagea, unconfined_z4_1=False, nr=320, nw=160, wg_floor=1e-14, domain_scale=1.0, do_beta_tail_check=False)
    em2d_stagea_dom1p5 = solve_2d_confined_em(slab_stagea, unconfined_z4_1=False, nr=360, nw=180, wg_floor=1e-14, domain_scale=1.5, do_beta_tail_check=False)
    em2d_stagea_floor16 = solve_2d_confined_em(slab_stagea, unconfined_z4_1=False, nr=240, nw=120, wg_floor=1e-16, domain_scale=1.0, do_beta_tail_check=False)

    em2d_arch2 = solve_2d_confined_em(slab_arch2, unconfined_z4_1=False, nr=240, nw=120, wg_floor=1e-14, domain_scale=1.0, do_beta_tail_check=True)
    em2d_arch2_fine = solve_2d_confined_em(slab_arch2, unconfined_z4_1=False, nr=320, nw=160, wg_floor=1e-14, domain_scale=1.0, do_beta_tail_check=False)
    em2d_arch2_dom1p5 = solve_2d_confined_em(slab_arch2, unconfined_z4_1=False, nr=360, nw=180, wg_floor=1e-14, domain_scale=1.5, do_beta_tail_check=False)
    em2d_arch2_floor16 = solve_2d_confined_em(slab_arch2, unconfined_z4_1=False, nr=240, nw=120, wg_floor=1e-16, domain_scale=1.0, do_beta_tail_check=False)
    em2d_z4_1 = solve_2d_confined_em(slab_arch2, unconfined_z4_1=True, nr=240, nw=120, wg_floor=1e-14, domain_scale=1.0, do_beta_tail_check=False)

    def _build_em_refinement(base_r: dict[str, Any], fine_r: dict[str, Any], flr_r: dict[str, Any], dom_r: dict[str, Any]) -> dict[str, float]:
        return {
            "grid_240x120_vs_320x160_coul_slope_diff": abs(base_r["coulomb_slope"] - fine_r["coulomb_slope"]),
            "grid_240x120_vs_320x160_coul_ratio_diff": abs(base_r["coulomb_4d_ratio_at_probe"] - fine_r["coulomb_4d_ratio_at_probe"]),
            "grid_240x120_vs_320x160_dip_slope_diff": abs(base_r["dipole_psiM_slope"] - fine_r["dipole_psiM_slope"]),
            "grid_240x120_vs_320x160_dip_ratio_diff": abs(base_r["dipole_4d_ratio_at_probe"] - fine_r["dipole_4d_ratio_at_probe"]),
            "floor_1e14_vs_1e16_coul_slope_diff": abs(base_r["coulomb_slope"] - flr_r["coulomb_slope"]),
            "floor_1e14_vs_1e16_coul_ratio_diff": abs(base_r["coulomb_4d_ratio_at_probe"] - flr_r["coulomb_4d_ratio_at_probe"]),
            "floor_1e14_vs_1e16_dip_slope_diff": abs(base_r["dipole_psiM_slope"] - flr_r["dipole_psiM_slope"]),
            "floor_1e14_vs_1e16_dip_ratio_diff": abs(base_r["dipole_4d_ratio_at_probe"] - flr_r["dipole_4d_ratio_at_probe"]),
            "boundary_1p0x_vs_1p5x_matched_spacing_coul_slope_diff": abs(base_r["coulomb_slope"] - dom_r["coulomb_slope"]),
            "boundary_1p0x_vs_1p5x_matched_spacing_coul_ratio_diff": abs(base_r["coulomb_4d_ratio_at_probe"] - dom_r["coulomb_4d_ratio_at_probe"]),
            "boundary_1p0x_vs_1p5x_matched_spacing_dip_slope_diff": abs(base_r["dipole_psiM_slope"] - dom_r["dipole_psiM_slope"]),
            "boundary_1p0x_vs_1p5x_matched_spacing_dip_ratio_diff": abs(base_r["dipole_4d_ratio_at_probe"] - dom_r["dipole_4d_ratio_at_probe"]),
        }

    stagea_em_refinement = _build_em_refinement(em2d_stagea, em2d_stagea_fine, em2d_stagea_floor16, em2d_stagea_dom1p5)
    arch2_em_refinement = _build_em_refinement(em2d_arch2, em2d_arch2_fine, em2d_arch2_floor16, em2d_arch2_dom1p5)

    # 3 & 4. Full 4th-order conformal infinite-AdS5 2D nonlinear Einstein-DeTurck suite (9 jobs across 8 CPUs)
    #        Two self-consistent backgrounds: alp_f = 0.0 (minimal EH) and alp_f = 0.30 (Weyl K(sig), U_E(sig))
    #        Includes 3-grid 24/32/48 convergence on BOTH neutral AND charged Weyl BI, neutral refinement through c=0.28,
    #        variational regulator checks (eps=1e-8 vs 1e-9) on BOTH the viable charged branch AND the converged
    #        same-grid 32x32 near-critical BI control (b_bi = 0.068, M-R3-2).
    bg_min = _build_conformal_stagea_bg_data(eps_bg=0.08, kap5_val=0.45, alp_f=0.0)
    bg_weyl = _build_conformal_stagea_bg_data(eps_bg=0.08, kap5_val=0.45, alp_f=0.30)
    jobs = [
        {
            "job_id": "conv_24x24",
            "nr": 24,
            "nz": 24,
            "c_list": [0.005],
            "use_em": False,
            "alp_f": 0.0,
            "bg": bg_min,
        },
        {
            "job_id": "neutral_strong_32x32",
            "nr": 32,
            "nz": 32,
            "c_list": [0.005, 0.08, 0.20, 0.28],
            "use_em": False,
            "alp_f": 0.0,
            "bg": bg_min,
        },
        {
            "job_id": "conv_and_strong_48x48",
            "nr": 48,
            "nz": 48,
            "c_list": [0.005, 0.08, 0.20, 0.28],
            "use_em": False,
            "alp_f": 0.0,
            "bg": bg_min,
        },
        {
            "job_id": "charged_weyl_bi_24x24",
            "nr": 24,
            "nz": 24,
            "c_list": [0.02, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.50,
            "alp_f": 0.30,
            "eps_em_reg": 1e-8,
            "bg": bg_weyl,
        },
        {
            "job_id": "charged_weyl_bi_32x32",
            "nr": 32,
            "nz": 32,
            "c_list": [0.02, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.50,
            "alp_f": 0.30,
            "eps_em_reg": 1e-8,
            "bg": bg_weyl,
        },
        {
            "job_id": "charged_weyl_bi_48x48",
            "nr": 48,
            "nz": 48,
            "c_list": [0.02, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.50,
            "alp_f": 0.30,
            "eps_em_reg": 1e-8,
            "bg": bg_weyl,
        },
        {
            "job_id": "charged_weyl_bi_regcheck_32x32",
            "nr": 32,
            "nz": 32,
            "c_list": [0.02, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.50,
            "alp_f": 0.30,
            "eps_em_reg": 1e-9,
            "bg": bg_weyl,
        },
        {
            "job_id": "control_near_critical_bi_32x32",
            "nr": 32,
            "nz": 32,
            "c_list": [0.02, 0.07, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.068,
            "alp_f": 0.30,
            "eps_em_reg": 1e-8,
            "bg": bg_weyl,
        },
        {
            "job_id": "control_near_critical_bi_regcheck_32x32",
            "nr": 32,
            "nz": 32,
            "c_list": [0.02, 0.07, 0.12],
            "use_em": True,
            "q_em": 0.45,
            "b_bi": 0.068,
            "alp_f": 0.30,
            "eps_em_reg": 1e-9,
            "bg": bg_weyl,
        },
    ]

    try:
        avail_cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        avail_cpus = os.cpu_count() or 1
    n_workers = max(1, min(avail_cpus, len(jobs)))

    job_results: dict[str, Any] = {}
    if n_workers > 1:
        mp_ctx = multiprocessing.get_context("spawn")
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=mp_ctx) as ex:
            futs = {ex.submit(_run_conformal_2d_job, jb): jb["job_id"] for jb in jobs}
            for fut in concurrent.futures.as_completed(futs):
                res_j = fut.result()
                job_results[res_j["job_id"]] = res_j
    else:
        for jb in jobs:
            res_j = _run_conformal_2d_job(jb)
            job_results[res_j["job_id"]] = res_j

    j24 = job_results["conv_24x24"]
    j32 = job_results["neutral_strong_32x32"]
    j48 = job_results["conv_and_strong_48x48"]
    jbi24 = job_results["charged_weyl_bi_24x24"]
    jbi = job_results["charged_weyl_bi_32x32"]
    jbi48 = job_results["charged_weyl_bi_48x48"]
    jbi_reg = job_results["charged_weyl_bi_regcheck_32x32"]
    jctrl_bi = job_results["control_near_critical_bi_32x32"]
    jctrl_bi_reg = job_results["control_near_critical_bi_regcheck_32x32"]

    def _step_ok(st: Any, need_em: bool = False) -> bool:
        if not isinstance(st, dict) or st.get("converged") is not True:
            return False
        if "max_abs_xi" not in st or "max_abs_raw_ein" not in st or not isinstance(st.get("r_samples"), dict) or "R_80" not in st["r_samples"]:
            return False
        if need_em and not isinstance(st.get("em"), dict):
            return False
        return True

    if _step_ok(j24["steps"][0]) and _step_ok(j32["steps"][0]) and _step_ok(j48["steps"][0]):
        xi_24, xi_32, xi_48 = j24["steps"][0]["max_abs_xi"], j32["steps"][0]["max_abs_xi"], j48["steps"][0]["max_abs_xi"]
        raw_24, raw_32, raw_48 = j24["steps"][0]["max_abs_raw_ein"], j32["steps"][0]["max_abs_raw_ein"], j48["steps"][0]["max_abs_raw_ein"]
        nconv_xi_red = xi_24 / max(xi_48, 1e-30)
        nconv_raw_red = raw_24 / max(raw_48, 1e-30)
        nconv_xi_mono = bool(xi_24 > xi_32 > xi_48)
        nconv_raw_mono = bool(raw_24 > raw_32 > raw_48)
    else:
        nconv_xi_red, nconv_raw_red, nconv_xi_mono, nconv_raw_mono = None, None, False, False

    def _strong_pair_ref(st32: dict[str, Any], st48: dict[str, Any]) -> dict[str, Any]:
        if not (_step_ok(st32) and _step_ok(st48)):
            return {
                "c_gm": float(st32.get("c_gm", 0.0)),
                "xi_32x32": None,
                "xi_48x48": None,
                "xi_reduction_32_to_48": None,
                "raw_32x32": None,
                "raw_48x48": None,
                "raw_reduction_32_to_48": None,
                "gamma_R80_32x32": None,
                "gamma_R80_48x48": None,
                "gamma_R80_diff": None,
            }
        return {
            "c_gm": float(st32["c_gm"]),
            "xi_32x32": st32["max_abs_xi"],
            "xi_48x48": st48["max_abs_xi"],
            "xi_reduction_32_to_48": st32["max_abs_xi"] / max(st48["max_abs_xi"], 1e-30),
            "raw_32x32": st32["max_abs_raw_ein"],
            "raw_48x48": st48["max_abs_raw_ein"],
            "raw_reduction_32_to_48": st32["max_abs_raw_ein"] / max(st48["max_abs_raw_ein"], 1e-30),
            "gamma_R80_32x32": st32["r_samples"]["R_80"]["gamma_inv"],
            "gamma_R80_48x48": st48["r_samples"]["R_80"]["gamma_inv"],
            "gamma_R80_diff": abs(st32["r_samples"]["R_80"]["gamma_inv"] - st48["r_samples"]["R_80"]["gamma_inv"]),
        }

    strong_c020_ref = _strong_pair_ref(j32["steps"][2], j48["steps"][2])
    strong_c028_ref = _strong_pair_ref(j32["steps"][3], j48["steps"][3])

    def _charged_3grid_step(idx_s: int) -> dict[str, Any]:
        s24, s32, s48 = jbi24["steps"][idx_s], jbi["steps"][idx_s], jbi48["steps"][idx_s]
        if not (_step_ok(s24, True) and _step_ok(s32, True) and _step_ok(s48, True)):
            return {
                "c_gm": float(s32.get("c_gm", 0.0)),
                "xi_reduction_24_to_48": None,
                "raw_reduction_24_to_48": None,
                "xi_monotonic": False,
                "raw_monotonic": False,
                "gamma_R80_32_to_48_diff": None,
                "coulomb_R80_32_to_48_diff": None,
            }
        x24, x32, x48 = s24["max_abs_xi"], s32["max_abs_xi"], s48["max_abs_xi"]
        r24, r32, r48 = s24["max_abs_raw_ein"], s32["max_abs_raw_ein"], s48["max_abs_raw_ein"]
        return {
            "c_gm": float(s32["c_gm"]),
            "xi_reduction_24_to_48": x24 / max(x48, 1e-30),
            "raw_reduction_24_to_48": r24 / max(r48, 1e-30),
            "xi_monotonic": bool(x24 > x32 > x48),
            "raw_monotonic": bool(r24 > r32 > r48),
            "gamma_R80_32_to_48_diff": abs(s32["r_samples"]["R_80"]["gamma_inv"] - s48["r_samples"]["R_80"]["gamma_inv"]),
            "coulomb_R80_32_to_48_diff": abs(s32["em"]["coulomb_4d_ratio_R80"] - s48["em"]["coulomb_4d_ratio_R80"]),
        }

    def _build_regcheck_pair(j_base: dict[str, Any], j_alt: dict[str, Any], idx_map: tuple[tuple[int, str], ...]) -> dict[str, Any]:
        out_rc: dict[str, Any] = {
            "eps_em_reg_base": float(j_base["eps_em_reg"]),
            "eps_em_reg_alt": float(j_alt["eps_em_reg"]),
        }
        for idx_c, pfx in idx_map:
            sb, sa = j_base["steps"][idx_c], j_alt["steps"][idx_c]
            ok_p = _step_ok(sb, True) and _step_ok(sa, True)
            out_rc[f"{pfx}_alt_converged"] = bool(sa.get("converged") is True)
            out_rc[f"{pfx}_coulomb_R80_diff"] = abs(sb["em"]["coulomb_4d_ratio_R80"] - sa["em"]["coulomb_4d_ratio_R80"]) if ok_p else None
            out_rc[f"{pfx}_gamma_R80_diff"] = abs(sb["r_samples"]["R_80"]["gamma_inv"] - sa["r_samples"]["R_80"]["gamma_inv"]) if ok_p else None
            out_rc[f"{pfx}_max_E_over_b_core_diff"] = abs(sb["em"]["max_E_over_b_core"] - sa["em"]["max_E_over_b_core"]) if ok_p else None
            out_rc[f"{pfx}_max_E_over_b_global_diff"] = abs(sb["em"]["max_E_over_b"] - sa["em"]["max_E_over_b"]) if ok_p else None
        return out_rc

    # Variational BI regulator sensitivity on BOTH viable charged branch AND near-critical BI control (M-R3-2)
    regcheck_summary = _build_regcheck_pair(jbi, jbi_reg, ((0, "c0p02"), (1, "c0p12")))
    ctrl_regcheck_summary = _build_regcheck_pair(jctrl_bi, jctrl_bi_reg, ((0, "c0p02"), (1, "c0p07"), (2, "c0p12")))

    # AdS5 exterior logarithmic running coefficient eps_em_reg / (k_AdS * I_gam) for Stage-A Weyl nonlinear setup (M-R3-1)
    i_gam_weyl_nl = float(jbi["steps"][0]["em"]["I_gam"]) if _step_ok(jbi["steps"][0], True) else 1.0
    ads5_log_running_coeff = 1e-8 / (float(bg_weyl["k_ads"]) * i_gam_weyl_nl)

    # 5. Raw-FD constant-physical-radius throat flare-out NEC & Riemann quadrature on both live physical slabs (H8, M-R2-2)
    throat_stagea = eval_5d_throat_nec_quadrature(slab_stagea, r_phys_throat=2.0)
    throat_arch2 = eval_5d_throat_nec_quadrature(slab_arch2, r_phys_throat=2.0)

    # 6. 50-digit forward-stable mpmath benchmark covering ALL live production Bessel endpoints + intermediate regimes (M-R3-4)
    bessel_bench = {}
    max_bess_err = 0.0
    dom_sa = gt_stagea["bessel_prod_domain"]
    dom_a2 = gt_arch2["bessel_prod_domain"]
    bt_a2 = em2d_arch2["regularized_beta_tail_check"]
    bench_pts = (
        ("inter_nu50_x1e-6", 50.0, 1e-6),
        ("inter_nu50_x0.05", 50.0, 0.05),
        ("inter_nu200_x2.0", 200.0, 2.0),
        ("inter_nu1000_x50.0", 1000.0, 50.0),
        ("prod_nu1_arch2_xmax", 1.0, dom_a2["x_max"]),
        ("prod_nu1_stagea_xmax", 1.0, dom_sa["x_max"]),
        ("prod_tensor_nu2_arch2_xmax", 2.0, dom_a2["x_max"]),
        ("prod_tensor_nu2_stagea_xmax", 2.0, dom_sa["x_max"]),
        ("prod_arch2_xir", dom_a2["nu_s"], dom_a2["x_ir"]),
        ("prod_arch2_xmin", dom_a2["nu_s"], dom_a2["x_min"]),
        ("prod_arch2_xmid", dom_a2["nu_s"], dom_a2["nu_s"]),
        ("prod_arch2_xmax", dom_a2["nu_s"], dom_a2["x_max"]),
        ("prod_stagea_xir", dom_sa["nu_s"], dom_sa["x_ir"]),
        ("prod_stagea_xmin", dom_sa["nu_s"], dom_sa["x_min"]),
        ("prod_stagea_xmid", dom_sa["nu_s"], dom_sa["nu_s"]),
        ("prod_stagea_xmax", dom_sa["nu_s"], dom_sa["x_max"]),
        ("prod_em_beta_xmin", bt_a2["nu_em"], bt_a2["bessel_em_xmin"]),
        ("prod_em_beta_xmax", bt_a2["nu_em"], bt_a2["bessel_em_xmax"]),
    )
    for key_b, nu_t, x_t in bench_pts:
        val_fast = _besselk_ratio_prev(nu_t, x_t)
        val_mp = _mp_besselk_ratio_prev(nu_t, x_t, dps=50)
        rel = abs(val_fast - val_mp) / max(abs(val_mp), 1e-300)
        max_bess_err = max(max_bess_err, rel)
        bessel_bench[key_b] = {"nu": float(nu_t), "x": float(x_t), "fast": val_fast, "mpmath_50dps": val_mp, "rel_err": rel}

    return {
        "n_workers_used": n_workers,
        "stage_c_cross_check": stage_c_ref,
        "bessel_riccati_debye_check": {"max_rel_err": max_bess_err, "samples": bessel_bench},
        "physical_slabs": {
            "stage_a": {
                "kap5": slab_stagea["kap5"],
                "k_ads": slab_stagea["k_ads"],
                "l_ads": slab_stagea["l_ads"],
                "beta_ext": slab_stagea["beta_ext"],
                "i_tot": slab_stagea["i_tot"],
                "i_gam": slab_stagea["i_gam"],
                "h_grad_e": slab_stagea["h_grad_e"],
                "ode_resid": slab_stagea["ode_resid"],
                "ode_converged": slab_stagea["ode_converged"],
                "ode_newton_iters": slab_stagea["ode_newton_iters"],
                "action_norm_factor_cphi": slab_stagea["action_norm_factor_cphi"],
            },
            "arch2_h8": {
                "kap5": slab_arch2["kap5"],
                "alpha_ind": slab_arch2["alpha_ind"],
                "k_ads": slab_arch2["k_ads"],
                "l_ads": slab_arch2["l_ads"],
                "beta_ext": slab_arch2["beta_ext"],
                "i_tot": slab_arch2["i_tot"],
                "i_gam": slab_arch2["i_gam"],
                "h_grad_e": slab_arch2["h_grad_e"],
                "ode_resid": slab_arch2["ode_resid"],
                "ode_converged": slab_arch2["ode_converged"],
                "ode_newton_iters": slab_arch2["ode_newton_iters"],
                "action_norm_factor_cphi": slab_arch2["action_norm_factor_cphi"],
            },
        },
        "multidecade_gt": {
            "stage_a_physical": gt_stagea,
            "arch2_h8_physical": gt_arch2,
            "control_unwarped_flat5d": gt_unwarped,
        },
        "confined_em_2d": {
            "stage_a_physical": em2d_stagea,
            "stage_a_refinement": stagea_em_refinement,
            "arch2_h8_physical": em2d_arch2,
            "arch2_refinement": arch2_em_refinement,
            "control_unconfined_Z4_1": em2d_z4_1,
        },
        "nonlinear_2d_conformal": {
            "mass_normalization_scope": "M_Kom_over_G4M_matter uses the matter-only denominator; cubic-spline clipped fixed-ball delta_E_sigma_r20 and delta_E_sigma_r80 integrate to exact coordinate radii r=20,80 while a converged total gravitational mass including full nonlinear slab binding energy remains open",
            "photon_regulator_scope": "Z_EM = Z_4 + eps_em_reg has divergent infinite-volume integral int (Z_4 + eps_em_reg) F^{-1/3} dw = oo for eps_em_reg > 0; in the asymptotically AdS_5 exterior, the decaying Maxwell mode y K_1(q y) produces exterior admittance eps_em_reg e^{A_L} q K_0(q y_L)/K_1(q y_L) ~ (eps_em_reg / k_AdS) q^2 log(1/(q y_L)), giving logarithmic running relative to I_gam q^2 (not a flat-space linear I_gam/eps_em_reg leak scale); core (Z_4 > 1e-4) max(E/b) is insensitive to eps_em_reg while the global peak sits at the Z_4 ~ eps_em_reg crossover layer",
            "ads5_log_running_coeff_eps_over_k_igam": ads5_log_running_coeff,
            "bg_minimal_eh": {
                "bvp_success": bg_min["bvp_success"],
                "alp_f": bg_min["alp_f"],
                "k_ads": bg_min["k_ads"],
                "l_ads": bg_min["l_ads"],
                "lam5": bg_min["lam5"],
                "i_tot": bg_min["i_tot"],
                "ham_max": bg_min["ham_max"],
            },
            "bg_weyl_f0p30": {
                "bvp_success": bg_weyl["bvp_success"],
                "alp_f": bg_weyl["alp_f"],
                "k_ads": bg_weyl["k_ads"],
                "l_ads": bg_weyl["l_ads"],
                "lam5": bg_weyl["lam5"],
                "i_tot": bg_weyl["i_tot"],
                "ham_max": bg_weyl["ham_max"],
                "k_sig_center": bg_weyl["k_sig_center"],
                "k_sig_max": bg_weyl["k_sig_max"],
            },
            "neutral_convergence_3grid": {
                "grid_24x24": j24,
                "grid_48x48": j48,
                "xi_reduction_24_to_48": nconv_xi_red,
                "raw_reduction_24_to_48": nconv_raw_red,
                "xi_monotonic": nconv_xi_mono,
                "raw_monotonic": nconv_raw_mono,
                "strong_c020_refinement": strong_c020_ref,
                "strong_c028_refinement": strong_c028_ref,
            },
            "neutral_strong_field_32x32": j32,
            "charged_convergence_3grid": {
                "grid_24x24": jbi24,
                "grid_48x48": jbi48,
                "c0p02_refinement": _charged_3grid_step(0),
                "c0p12_refinement": _charged_3grid_step(1),
            },
            "charged_weyl_bi_32x32": jbi,
            "charged_weyl_bi_regcheck_32x32": jbi_reg,
            "charged_bi_regcheck_summary": regcheck_summary,
            "control_near_critical_bi_32x32": jctrl_bi,
            "control_near_critical_bi_regcheck_32x32": jctrl_bi_reg,
            "control_bi_regcheck_summary": ctrl_regcheck_summary,
        },
        "throat_vs_compact_body_nec": {
            "throat_stage_a": throat_stagea,
            "throat_arch2_h8": throat_arch2,
            "compact_body_neutral_nec_int": j32["steps"][-1].get("nec_integral_5d"),
            "compact_body_neutral_nec_min": j32["steps"][-1].get("nec_min_5d"),
            "compact_body_neutral_48_nec_int": j48["steps"][-1].get("nec_integral_5d"),
            "compact_body_neutral_48_nec_min": j48["steps"][-1].get("nec_min_5d"),
            "compact_body_charged_nec_int": jbi["steps"][-1].get("nec_integral_5d"),
            "compact_body_charged_nec_min": jbi["steps"][-1].get("nec_min_5d"),
            "compact_body_charged_48_nec_int": jbi48["steps"][-1].get("nec_integral_5d"),
            "compact_body_charged_48_nec_min": jbi48["steps"][-1].get("nec_min_5d"),
        },
        "runtime_s": round(time.perf_counter() - t_start, 3),
    }


# ============================================================================
# MODULE P51C: RECURSIVE EVIDENCE INTEGRITY VALIDATOR & HONEST 10-ROW MATRIX
# ============================================================================
EXPECTED_P51A_KEYS = (
    "T1_linear_thick_brane_decoupling",
    "T2_gt_limits_and_frozen_slab_contradiction",
    "T3_2d_confined_em_dipole_separation",
    "T4_conformal_5d_einstein_deturck_and_conservation",
    "T5_5d_born_infeld_det_stress_and_nec",
    "T6_5d_metric_throat_flare_out_nogo",
    "T7_gauge_invariant_ppn_and_em_stress_contrast",
)

GATE_KEYS = (
    "G1_4D_IR_Gravity_G4_Gamma1",
    "G2_BraneBending_DeTurck_Conv",
    "G3_4D_Confined_EM_Coulomb_Dipole",
    "G4_Localized_EM_Stress_Decay_vs_B07",
    "G5_5D_NEC_Regular_Source",
    "G6_Nonlinear_StrongField_Subcritical_Existence",
)


def _is_real_num(x: Any) -> bool:
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return False
    try:
        return math.isfinite(float(x))
    except (OverflowError, ValueError, TypeError):
        return False


def _strict_deep_equal(a: Any, b: Any) -> bool:
    """Type-strict recursive equality (distinguishes bool True/False from int 1/0, M-R3-5)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if a.keys() != b.keys():
            return False
        return all(_strict_deep_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(_strict_deep_equal(x, y) for x, y in zip(a, b))
    if isinstance(a, float):
        return (math.isnan(a) and math.isnan(b)) or (a == b)
    return bool(a == b)


def _chk_keys(obj: Any, req: set[str], opt: set[str], path: str, reasons: list[str]) -> bool:
    if not isinstance(obj, dict):
        reasons.append(f"{path} is not a dict")
        return False
    ks = set(obj.keys())
    miss = sorted(req - ks)
    extra = sorted(ks - (req | opt))
    if miss:
        reasons.append(f"{path} missing keys: {miss}")
    if extra:
        reasons.append(f"{path} unexpected keys: {extra}")
    return not miss and not extra


def _chk_num(
    val: Any,
    path: str,
    reasons: list[str],
    lo: float | None = None,
    hi: float | None = None,
    strict_lo: bool = False,
    strict_hi: bool = False,
) -> float | None:
    if not _is_real_num(val):
        reasons.append(f"{path} is not a finite real number")
        return None
    fv = float(val)
    if lo is not None and ((fv <= lo) if strict_lo else (fv < lo)):
        reasons.append(f"{path}={fv} violates lower bound {'>' if strict_lo else '>='} {lo}")
        return None
    if hi is not None and ((fv >= hi) if strict_hi else (fv > hi)):
        reasons.append(f"{path}={fv} violates upper bound {'<' if strict_hi else '<='} {hi}")
        return None
    return fv


def _chk_int(val: Any, path: str, reasons: list[str], lo: int | None = None, hi: int | None = None, eq: int | None = None) -> int | None:
    if not isinstance(val, int) or isinstance(val, bool):
        reasons.append(f"{path} is not a strict int")
        return None
    if eq is not None and val != eq:
        reasons.append(f"{path}={val} != {eq}")
        return None
    if lo is not None and val < lo:
        reasons.append(f"{path}={val} < {lo}")
        return None
    if hi is not None and val > hi:
        reasons.append(f"{path}={val} > {hi}")
        return None
    return val


def _chk_bool(val: Any, path: str, reasons: list[str], eq: bool | None = None) -> bool | None:
    if not isinstance(val, bool):
        reasons.append(f"{path} is not a strict bool")
        return None
    if eq is not None and val is not eq:
        reasons.append(f"{path}={val} is not {eq}")
        return None
    return val


def _chk_str(val: Any, path: str, reasons: list[str], eq: str | None = None, nonempty: bool = True) -> str | None:
    if not isinstance(val, str):
        reasons.append(f"{path} is not a str")
        return None
    if eq is not None and val != eq:
        reasons.append(f"{path}={val!r} != {eq!r}")
        return None
    if nonempty and len(val.strip()) == 0:
        reasons.append(f"{path} is empty")
        return None
    return val


def _chk_close(val: Any, ref: float, tol: float, path: str, reasons: list[str]) -> None:
    fv = _chk_num(val, path, reasons)
    if fv is not None and abs(fv - ref) > tol:
        reasons.append(f"{path}={fv} mismatches recomputed {ref} (diff={abs(fv - ref):.3e} > {tol:.1e})")


def validate_evidence_integrity(p51a: Any, p51b: Any) -> dict[str, Any]:
    """Complete recursive fail-closed typed schema, parameter, range, and cross-record validator.

    Strictly separated from physical gate verdicts: ANY missing/extra key, wrong type,
    negative residual/error, parameter tampering, unconverged step (including controls),
    stale/tampered summary statistic, Stage-C cross-check failure, or non-finite value sets
    evidence_valid=False so malformed payloads never receive PASS or KILLED_AS_EXPECTED (C-R2-1).
    """
    reasons: list[str] = []
    if not isinstance(p51a, dict) or not isinstance(p51b, dict):
        return {"evidence_valid": False, "reasons": ["P51A or P51B is not a dict"]}

    # ------------------------------------------------------------------
    # 1. P51A exact recursive schema & inner theorem value verification
    # ------------------------------------------------------------------
    _chk_keys(p51a, {"all_passed", "passed_count", "total_count", "theorems"}, {"runtime_s"}, "P51A", reasons)
    if "runtime_s" in p51a:
        _chk_num(p51a["runtime_s"], "P51A.runtime_s", reasons, lo=0.0)
    _chk_bool(p51a.get("all_passed"), "P51A.all_passed", reasons, eq=True)
    _chk_int(p51a.get("passed_count"), "P51A.passed_count", reasons, eq=len(EXPECTED_P51A_KEYS))
    _chk_int(p51a.get("total_count"), "P51A.total_count", reasons, eq=len(EXPECTED_P51A_KEYS))

    theorems = p51a.get("theorems")
    if _chk_keys(theorems, set(EXPECTED_P51A_KEYS), set(), "P51A.theorems", reasons):
        t1 = theorems["T1_linear_thick_brane_decoupling"]
        t1_zero_keys = {
            "chi_eq_psi_minus_phi_res",
            "dsig_brane_bending_diff",
            "spin2_decouple_res",
            "linearized_bianchi_conserved_closures_res",
            "giovannini_sl_reduction_with_pw_res",
            "ads5_bessel_hT_res",
            "ads5_bessel_S_part_res",
            "ads5_bessel_S_hom_res",
        }
        if _chk_keys(t1, {"passed"} | t1_zero_keys, set(), "P51A.T1", reasons):
            _chk_bool(t1["passed"], "P51A.T1.passed", reasons, eq=True)
            for k in sorted(t1_zero_keys):
                _chk_str(t1[k], f"P51A.T1.{k}", reasons, eq="0")

        t2 = theorems["T2_gt_limits_and_frozen_slab_contradiction"]
        t2_exact_str = {
            "frozen_slab_eww_diff": "0",
            "frozen_vacuum_ads5_compatibility_res": "0",
            "k_space_log_coeff_hT": "-1/2",
            "k_space_log_coeff_Phi": "-2/3",
            "k_space_log_coeff_Psi": "-1/3",
            "fourier_3d_laplace_check_res": "0",
            "fourier_k_sin_lnk_limit": "-pi/(2*r_ft**2)",
            "gt_real_space_coeff_Phi": "2/3",
            "gt_real_space_coeff_Psi": "1/3",
            "gamma_uv_5d": "1/2",
            "gamma_ir_4d": "1",
            "bessel_k2_identity_res": "0",
        }
        t2_req = {"passed", "frozen_slab_gauge_scope", "gt_thin_brane_scope", "frozen_thick_brane_compatibility_obstructed"} | set(t2_exact_str.keys())
        if _chk_keys(t2, t2_req, set(), "P51A.T2", reasons):
            _chk_bool(t2["passed"], "P51A.T2.passed", reasons, eq=True)
            _chk_str(t2["frozen_slab_gauge_scope"], "P51A.T2.frozen_slab_gauge_scope", reasons)
            _chk_str(t2["gt_thin_brane_scope"], "P51A.T2.gt_thin_brane_scope", reasons)
            _chk_bool(t2["frozen_thick_brane_compatibility_obstructed"], "P51A.T2.frozen_thick_brane_compatibility_obstructed", reasons, eq=True)
            for k, exp_v in t2_exact_str.items():
                _chk_str(t2[k], f"P51A.T2.{k}", reasons, eq=exp_v)

        t3 = theorems["T3_2d_confined_em_dipole_separation"]
        t3_zeros = {
            "sin2_theta_separation_res",
            "dipole_radial_zero_mode_res",
            "equator_anisotropy_sign_res",
            "s2_angular_integral_identity_res",
            "s2_dipole_asymptotic_r4_res",
        }
        if _chk_keys(t3, {"passed"} | t3_zeros, set(), "P51A.T3", reasons):
            _chk_bool(t3["passed"], "P51A.T3.passed", reasons, eq=True)
            for k in sorted(t3_zeros):
                _chk_str(t3[k], f"P51A.T3.{k}", reasons, eq="0")

        t4 = theorems["T4_conformal_5d_einstein_deturck_and_conservation"]
        t4_req = {
            "passed",
            "verification_scope",
            "symbolic_diagonal_principal_symbol_exact",
            "numpy_vs_sympy_full_8eq_nonzero_kap5_diff",
            "numpy_vs_sympy_xi2_diff",
            "numpy_vs_sympy_bi_gauss_eA0_diff",
            "covariant_conservation_divT_err_nonzero_eps_reg",
            "tested_kap5",
            "tested_alp_f",
            "tested_eps_em_reg",
        }
        if _chk_keys(t4, t4_req, set(), "P51A.T4", reasons):
            _chk_bool(t4["passed"], "P51A.T4.passed", reasons, eq=True)
            _chk_str(t4["verification_scope"], "P51A.T4.verification_scope", reasons)
            _chk_bool(t4["symbolic_diagonal_principal_symbol_exact"], "P51A.T4.symbolic_diagonal_principal_symbol_exact", reasons, eq=True)
            _chk_num(t4["numpy_vs_sympy_full_8eq_nonzero_kap5_diff"], "P51A.T4.full_8eq_diff", reasons, lo=0.0, hi=1e-13, strict_hi=True)
            _chk_num(t4["numpy_vs_sympy_xi2_diff"], "P51A.T4.xi2_diff", reasons, lo=0.0, hi=1e-15, strict_hi=True)
            _chk_num(t4["numpy_vs_sympy_bi_gauss_eA0_diff"], "P51A.T4.eA0_diff", reasons, lo=0.0, hi=1e-13, strict_hi=True)
            _chk_num(t4["covariant_conservation_divT_err_nonzero_eps_reg"], "P51A.T4.divT_err", reasons, lo=0.0, hi=1e-25, strict_hi=True)
            _chk_close(t4["tested_kap5"], 0.45, 1e-12, "P51A.T4.tested_kap5", reasons)
            _chk_close(t4["tested_alp_f"], 0.30, 1e-12, "P51A.T4.tested_alp_f", reasons)
            _chk_close(t4["tested_eps_em_reg"], 1e-4, 1e-12, "P51A.T4.tested_eps_em_reg", reasons)

        t5 = theorems["T5_5d_born_infeld_det_stress_and_nec"]
        t5_req = {
            "passed",
            "verification_scope",
            "det_identity_f_nonzero_res",
            "stress_variation_max_err",
            "trace_identity_err",
            "dL_dsig_err",
            "dL_dAr_err",
            "null_vector_norm",
            "bi_nec_perfect_square_res",
            "bi_nec_sample_val",
        }
        if _chk_keys(t5, t5_req, set(), "P51A.T5", reasons):
            _chk_bool(t5["passed"], "P51A.T5.passed", reasons, eq=True)
            _chk_str(t5["verification_scope"], "P51A.T5.verification_scope", reasons)
            for k in ("det_identity_f_nonzero_res", "null_vector_norm", "bi_nec_perfect_square_res"):
                _chk_str(t5[k], f"P51A.T5.{k}", reasons, eq="0")
            for k in ("stress_variation_max_err", "trace_identity_err", "dL_dsig_err", "dL_dAr_err"):
                _chk_num(t5[k], f"P51A.T5.{k}", reasons, lo=0.0, hi=1e-25, strict_hi=True)
            _chk_num(t5["bi_nec_sample_val"], "P51A.T5.bi_nec_sample_val", reasons, lo=0.0, strict_lo=True)

        t6 = theorems["T6_5d_metric_throat_flare_out_nogo"]
        t6_req = {
            "passed",
            "conditional_hypotheses",
            "global_flare_out_total_div_identity_res",
            "morris_thorne_4d_limit_diff",
            "non_flaring_pinch_loophole",
        }
        if _chk_keys(t6, t6_req, set(), "P51A.T6", reasons):
            _chk_bool(t6["passed"], "P51A.T6.passed", reasons, eq=True)
            ch = t6["conditional_hypotheses"]
            if not isinstance(ch, list) or len(ch) != 4 or not all(isinstance(s, str) and len(s.strip()) > 0 for s in ch):
                reasons.append("P51A.T6.conditional_hypotheses invalid")
            _chk_str(t6["global_flare_out_total_div_identity_res"], "P51A.T6.global_flare_out_total_div_identity_res", reasons, eq="0")
            _chk_str(t6["morris_thorne_4d_limit_diff"], "P51A.T6.morris_thorne_4d_limit_diff", reasons, eq="0")
            _chk_str(t6["non_flaring_pinch_loophole"], "P51A.T6.non_flaring_pinch_loophole", reasons)

        t7 = theorems["T7_gauge_invariant_ppn_and_em_stress_contrast"]
        t7_exact = {
            "nonlinear_schwarzschild_areal_MK": "M_s",
            "nonlinear_schwarzschild_areal_MMS": "M_s",
            "nonlinear_schwarzschild_isotropic_MK": "M_s",
            "nonlinear_schwarzschild_isotropic_MMS": "M_s",
            "gamma_inv_4d_nonlinear_isotropic": "1",
            "gamma_inv_4d_nonlinear_areal": "1",
            "gamma_inv_5d_tangherlini_weak": "1/2",
        }
        t7_req = {"passed", "komar_definition", "em_stress_scope", "em_stress_anisotropy_powers"} | set(t7_exact.keys())
        if _chk_keys(t7, t7_req, set(), "P51A.T7", reasons):
            _chk_bool(t7["passed"], "P51A.T7.passed", reasons, eq=True)
            _chk_str(t7["komar_definition"], "P51A.T7.komar_definition", reasons)
            _chk_str(t7["em_stress_scope"], "P51A.T7.em_stress_scope", reasons)
            for k, exp_v in t7_exact.items():
                _chk_str(t7[k], f"P51A.T7.{k}", reasons, eq=exp_v)
            pows = t7["em_stress_anisotropy_powers"]
            exp_pows = {
                "uniform_B0_local": 0,
                "uniform_B0_sphere": 2,
                "localized_coulomb_local": -4,
                "localized_coulomb_sphere": -2,
                "localized_dipole_local": -6,
                "localized_dipole_sphere": -4,
            }
            if _chk_keys(pows, set(exp_pows.keys()), set(), "P51A.T7.em_stress_anisotropy_powers", reasons):
                for pk, pv in exp_pows.items():
                    _chk_int(pows[pk], f"P51A.T7.em_stress_anisotropy_powers.{pk}", reasons, eq=pv)

    # ------------------------------------------------------------------
    # 2. P51B top-level exact schema
    # ------------------------------------------------------------------
    p51b_req = {
        "stage_c_cross_check",
        "bessel_riccati_debye_check",
        "physical_slabs",
        "multidecade_gt",
        "confined_em_2d",
        "nonlinear_2d_conformal",
        "throat_vs_compact_body_nec",
    }
    _chk_keys(p51b, p51b_req, {"runtime_s", "n_workers_used"}, "P51B", reasons)
    if "runtime_s" in p51b:
        _chk_num(p51b["runtime_s"], "P51B.runtime_s", reasons, lo=0.0)
    if "n_workers_used" in p51b:
        _chk_int(p51b["n_workers_used"], "P51B.n_workers_used", reasons, lo=1)

    # 2a. Mandatory Stage-C cross-check (pinned to immutable Stage-C v4d constants & reconstructed from slabs, C-R3-1)
    sc = p51b.get("stage_c_cross_check")
    sc_err_keys = {"stageA_kAds_rel_err", "stageA_iTot_rel_err", "arch2_kAds_rel_err", "arch2_iTot_rel_err", "arch2_iGam_rel_err"}
    req_sc = {"ref_values"} | sc_err_keys
    ref_sc_keys = {"stageA_kAds", "stageA_iTot", "arch2_kAds", "arch2_iTot", "arch2_iGam"}
    sc_refs: dict[str, float] = {}
    if _chk_keys(sc, req_sc, set(), "P51B.stage_c_cross_check", reasons):
        rv_sc = sc["ref_values"]
        if _chk_keys(rv_sc, ref_sc_keys, set(), "P51B.stage_c_cross_check.ref_values", reasons):
            for rk in sorted(ref_sc_keys):
                exp_v = STAGE_C_REF_VALUES[rk]
                val_r = _chk_num(rv_sc[rk], f"P51B.stage_c_cross_check.ref_values.{rk}", reasons, lo=0.0, strict_lo=True)
                if val_r is not None:
                    _chk_close(val_r, exp_v, 1e-12 * max(1.0, abs(exp_v)), f"P51B.stage_c_cross_check.ref_values.{rk}_pin", reasons)
                    sc_refs[rk] = val_r
        for k_sc in sorted(sc_err_keys):
            _chk_num(sc[k_sc], f"P51B.stage_c_cross_check.{k_sc}", reasons, lo=0.0, hi=1e-6, strict_hi=True)

    # 2b. Physical slabs (pin defining preparation parameters & reconstruct Stage-C relative errors, C-R3-1)
    slabs = p51b.get("physical_slabs")
    if _chk_keys(slabs, {"stage_a", "arch2_h8"}, set(), "P51B.physical_slabs", reasons):
        base_slab_keys = {
            "kap5",
            "k_ads",
            "l_ads",
            "beta_ext",
            "i_tot",
            "i_gam",
            "h_grad_e",
            "ode_resid",
            "ode_converged",
            "ode_newton_iters",
            "action_norm_factor_cphi",
        }
        for sk, extra_k in (("stage_a", set()), ("arch2_h8", {"alpha_ind"})):
            sl = slabs[sk]
            if _chk_keys(sl, base_slab_keys | extra_k, set(), f"P51B.physical_slabs.{sk}", reasons):
                for pk in ("kap5", "k_ads", "l_ads", "beta_ext", "i_tot", "i_gam", "h_grad_e", "action_norm_factor_cphi"):
                    _chk_num(sl[pk], f"P51B.physical_slabs.{sk}.{pk}", reasons, lo=0.0, strict_lo=True)
                if sk == "stage_a":
                    _chk_close(sl["kap5"], STAGE_C_REF_VALUES["stageA_kap5"], 1e-15, "P51B.physical_slabs.stage_a.kap5_pin", reasons)
                    _chk_close(sl["action_norm_factor_cphi"], 1.0, 1e-12, "P51B.physical_slabs.stage_a.cphi_pin", reasons)
                    _chk_num(sl["h_grad_e"], "P51B.physical_slabs.stage_a.h_grad_e_range", reasons, lo=80.0, hi=110.0)
                else:
                    _chk_close(sl["kap5"], STAGE_C_REF_VALUES["arch2_kap5"], 1e-12, "P51B.physical_slabs.arch2_h8.kap5_pin", reasons)
                    _chk_close(sl["alpha_ind"], STAGE_C_REF_VALUES["arch2_alphaInd"], 1e-12, "P51B.physical_slabs.arch2_h8.alpha_ind_pin", reasons)
                    _chk_close(sl["action_norm_factor_cphi"], STAGE_C_REF_VALUES["arch2_cPhi"], 1e-12, "P51B.physical_slabs.arch2_h8.cphi_pin", reasons)
                    _chk_num(sl["h_grad_e"], "P51B.physical_slabs.arch2_h8.h_grad_e_range", reasons, lo=6.0, hi=10.0)
                _chk_num(sl["ode_resid"], f"P51B.physical_slabs.{sk}.ode_resid", reasons, lo=0.0, hi=1e-12, strict_hi=True)
                _chk_bool(sl["ode_converged"], f"P51B.physical_slabs.{sk}.ode_converged", reasons, eq=True)
                _chk_int(sl["ode_newton_iters"], f"P51B.physical_slabs.{sk}.ode_newton_iters", reasons, lo=0, hi=60)
                if _is_real_num(sl["k_ads"]) and float(sl["k_ads"]) > 0.0:
                    _chk_close(sl["l_ads"], 1.0 / float(sl["k_ads"]), 1e-8 * max(1.0, abs(1.0 / float(sl["k_ads"]))), f"P51B.physical_slabs.{sk}.l_ads", reasons)
        # Reconstruct all 5 Stage-C cross-check errors directly from live slabs vs pinned Stage-C reference values
        if isinstance(sc, dict) and len(sc_refs) == 5 and isinstance(slabs.get("stage_a"), dict) and isinstance(slabs.get("arch2_h8"), dict):
            sl_sa, sl_a2 = slabs["stage_a"], slabs["arch2_h8"]
            for err_k, sl_d, sl_field, ref_k in (
                ("stageA_kAds_rel_err", sl_sa, "k_ads", "stageA_kAds"),
                ("stageA_iTot_rel_err", sl_sa, "i_tot", "stageA_iTot"),
                ("arch2_kAds_rel_err", sl_a2, "k_ads", "arch2_kAds"),
                ("arch2_iTot_rel_err", sl_a2, "i_tot", "arch2_iTot"),
                ("arch2_iGam_rel_err", sl_a2, "i_gam", "arch2_iGam"),
            ):
                if err_k in sc and _is_real_num(sl_d.get(sl_field)):
                    re_sc = abs(float(sl_d[sl_field]) - sc_refs[ref_k]) / sc_refs[ref_k]
                    _chk_close(sc[err_k], re_sc, 1e-12, f"P51B.stage_c_cross_check.{err_k}_recomp", reasons)

    # 2c. Bessel 50-digit benchmark covering all 18 production & intermediate endpoints (recomputes _besselk_ratio_prev, C-R3-1 & M-R3-4)
    bb = p51b.get("bessel_riccati_debye_check")
    inter_bess_pins = {
        "inter_nu50_x1e-6": (50.0, 1e-6),
        "inter_nu50_x0.05": (50.0, 0.05),
        "inter_nu200_x2.0": (200.0, 2.0),
        "inter_nu1000_x50.0": (1000.0, 50.0),
    }
    exp_bess_keys = set(inter_bess_pins.keys()) | {
        "prod_nu1_arch2_xmax",
        "prod_nu1_stagea_xmax",
        "prod_tensor_nu2_arch2_xmax",
        "prod_tensor_nu2_stagea_xmax",
        "prod_arch2_xir",
        "prod_arch2_xmin",
        "prod_arch2_xmid",
        "prod_arch2_xmax",
        "prod_stagea_xir",
        "prod_stagea_xmin",
        "prod_stagea_xmid",
        "prod_stagea_xmax",
        "prod_em_beta_xmin",
        "prod_em_beta_xmax",
    }
    if _chk_keys(bb, {"max_rel_err", "samples"}, set(), "P51B.bessel_riccati_debye_check", reasons):
        samps = bb["samples"]
        if _chk_keys(samps, exp_bess_keys, set(), "P51B.bessel_riccati_debye_check.samples", reasons):
            recomp_b = 0.0
            for bk in sorted(exp_bess_keys):
                bv = samps[bk]
                if _chk_keys(bv, {"nu", "x", "fast", "mpmath_50dps", "rel_err"}, set(), f"P51B.bessel.{bk}", reasons):
                    nu_v = _chk_num(bv["nu"], f"P51B.bessel.{bk}.nu", reasons, lo=0.0, hi=1e9, strict_lo=True)
                    x_v = _chk_num(bv["x"], f"P51B.bessel.{bk}.x", reasons, lo=0.0, hi=1e15, strict_lo=True)
                    fv = _chk_num(bv["fast"], f"P51B.bessel.{bk}.fast", reasons, lo=0.0, strict_lo=True)
                    mv = _chk_num(bv["mpmath_50dps"], f"P51B.bessel.{bk}.mpmath_50dps", reasons, lo=0.0, strict_lo=True)
                    rv = _chk_num(bv["rel_err"], f"P51B.bessel.{bk}.rel_err", reasons, lo=0.0, hi=1e-9, strict_hi=True)
                    if bk in inter_bess_pins and nu_v is not None and x_v is not None:
                        _chk_close(nu_v, inter_bess_pins[bk][0], 1e-12, f"P51B.bessel.{bk}.nu_pin", reasons)
                        _chk_close(x_v, inter_bess_pins[bk][1], 1e-12 * max(1.0, inter_bess_pins[bk][1]), f"P51B.bessel.{bk}.x_pin", reasons)
                    if None not in (nu_v, x_v, fv, mv, rv):
                        live_fast = _besselk_ratio_prev(nu_v, x_v)
                        _chk_close(fv, live_fast, 1e-12 * max(1.0, abs(live_fast)), f"P51B.bessel.{bk}.fast_recomp", reasons)
                        ref_rel = abs(fv - mv) / max(abs(mv), 1e-300)
                        _chk_close(rv, ref_rel, 1e-12, f"P51B.bessel.{bk}.rel_err_recomp", reasons)
                        recomp_b = max(recomp_b, ref_rel)
            _chk_num(bb["max_rel_err"], "P51B.bessel.max_rel_err", reasons, lo=0.0, hi=1e-9, strict_hi=True)
            _chk_close(bb["max_rel_err"], recomp_b, 1e-12, "P51B.bessel.max_rel_err_recomp", reasons)

    # 2d. Multi-decade GT linear gravity (with cross-record slab, Bessel, Filon, & window locks, C-R3-1)
    gt = p51b.get("multidecade_gt")
    exp_rs_map = {
        "r_0.0050_lAdS": 0.005,
        "r_0.0366_lAdS": 0.0366,
        "r_0.5000_lAdS": 0.5,
        "r_5.0000_lAdS": 5.0,
        "r_10.0000_lAdS": 10.0,
        "r_30.0000_lAdS": 30.0,
    }
    exp_rs_keys = set(exp_rs_map.keys())
    exp_dec_map = {
        "30_50": (30.0, 50.0),
        "300_500": (300.0, 500.0),
        "3000_5000": (3000.0, 5000.0),
        "30000_50000": (30000.0, 50000.0),
        "300000_500000": (300000.0, 500000.0),
    }
    exp_dec_keys = set(exp_dec_map.keys())
    if _chk_keys(gt, {"stage_a_physical", "arch2_h8_physical", "control_unwarped_flat5d"}, set(), "P51B.multidecade_gt", reasons):
        gt_base_keys = {
            "slab_name",
            "unwarped_control",
            "k_ads",
            "l_ads",
            "i_tot",
            "l_ads_over_i_tot",
            "stage_c_action_norm_factor_cphi",
            "source_normalization_bookkeeping",
            "g4_unfitted",
            "k_ir_over_kAds",
            "g4_ir_ratio",
            "g4_ir_ratio_weak_consistent",
            "gamma_ir_k",
            "gamma_ir_k_closureA",
            "closureA_pw_conservation_rel_err",
            "frozen_slab_ode_rel_err",
            "frozen_slab_eww_rel_violation",
            "frozen_slab_eww_rel_violation_closureA",
            "brane_bending_max_at_0p5kAds",
            "flat_coupled_gww_max_rel_res",
            "bessel_prod_domain",
            "filon_refinement",
            "real_space",
        }
        for gk, is_ctrl, has_dec, slab_ref_k in (
            ("stage_a_physical", False, False, "stage_a"),
            ("arch2_h8_physical", False, True, "arch2_h8"),
            ("control_unwarped_flat5d", True, False, "arch2_h8"),
        ):
            grec = gt[gk]
            req_g = gt_base_keys | ({"arch2_5decade_crossover"} if has_dec else set())
            if not _chk_keys(grec, req_g, set(), f"P51B.gt.{gk}", reasons):
                continue
            _chk_str(grec["slab_name"], f"P51B.gt.{gk}.slab_name", reasons)
            _chk_str(grec["source_normalization_bookkeeping"], f"P51B.gt.{gk}.source_normalization_bookkeeping", reasons)
            _chk_bool(grec["unwarped_control"], f"P51B.gt.{gk}.unwarped_control", reasons, eq=is_ctrl)
            if is_ctrl:
                _chk_close(grec["k_ads"], 0.0, 1e-15, f"P51B.gt.{gk}.k_ads", reasons)
                _chk_num(grec["flat_coupled_gww_max_rel_res"], f"P51B.gt.{gk}.flat_coupled_gww_max_rel_res", reasons, lo=0.0, hi=1e-6, strict_hi=True)
            else:
                _chk_num(grec["k_ads"], f"P51B.gt.{gk}.k_ads", reasons, lo=0.0, strict_lo=True)
                _chk_num(grec["flat_coupled_gww_max_rel_res"], f"P51B.gt.{gk}.flat_coupled_gww_max_rel_res", reasons, lo=0.0)
            l_v = _chk_num(grec["l_ads"], f"P51B.gt.{gk}.l_ads", reasons, lo=0.0, strict_lo=True)
            i_v = _chk_num(grec["i_tot"], f"P51B.gt.{gk}.i_tot", reasons, lo=0.0, strict_lo=True)
            if l_v is not None and i_v is not None:
                _chk_close(grec["l_ads_over_i_tot"], l_v / i_v, 1e-12, f"P51B.gt.{gk}.l_ads_over_i_tot", reasons)
            _chk_num(grec["stage_c_action_norm_factor_cphi"], f"P51B.gt.{gk}.cphi", reasons, lo=0.0, strict_lo=True)
            _chk_num(grec["g4_unfitted"], f"P51B.gt.{gk}.g4_unfitted", reasons, lo=0.0, strict_lo=True)
            if isinstance(slabs, dict) and isinstance(slabs.get(slab_ref_k), dict):
                slr = slabs[slab_ref_k]
                if not is_ctrl and _is_real_num(slr.get("k_ads")):
                    _chk_close(grec["k_ads"], float(slr["k_ads"]), 1e-12, f"P51B.gt.{gk}.k_ads_vs_slab", reasons)
                if _is_real_num(slr.get("l_ads")):
                    _chk_close(grec["l_ads"], float(slr["l_ads"]), 1e-8 * max(1.0, abs(float(slr["l_ads"]))), f"P51B.gt.{gk}.l_ads_vs_slab", reasons)
                if _is_real_num(slr.get("i_tot")):
                    _chk_close(grec["i_tot"], float(slr["i_tot"]), 1e-8 * max(1.0, abs(float(slr["i_tot"]))), f"P51B.gt.{gk}.i_tot_vs_slab", reasons)
                if _is_real_num(slr.get("action_norm_factor_cphi")):
                    _chk_close(grec["stage_c_action_norm_factor_cphi"], float(slr["action_norm_factor_cphi"]), 1e-12, f"P51B.gt.{gk}.cphi_vs_slab", reasons)
                if _is_real_num(slr.get("kap5")) and _is_real_num(slr.get("i_tot")) and float(slr["i_tot"]) > 0.0:
                    g4_ref = 3.0 * float(slr["kap5"]) / (8.0 * math.pi * float(slr["i_tot"]))
                    _chk_close(grec["g4_unfitted"], g4_ref, 1e-12 * max(1.0, abs(g4_ref)), f"P51B.gt.{gk}.g4_vs_slab", reasons)
            _chk_close(grec["k_ir_over_kAds"], 1e-6, 1e-15, f"P51B.gt.{gk}.k_ir_over_kAds", reasons)
            for nk in ("g4_ir_ratio", "g4_ir_ratio_weak_consistent", "gamma_ir_k", "gamma_ir_k_closureA"):
                _chk_num(grec[nk], f"P51B.gt.{gk}.{nk}", reasons, lo=0.0)
            _chk_num(grec["closureA_pw_conservation_rel_err"], f"P51B.gt.{gk}.closureA_pw_cons", reasons, lo=0.0, hi=1e-4, strict_hi=True)
            _chk_num(grec["frozen_slab_ode_rel_err"], f"P51B.gt.{gk}.frozen_ode", reasons, lo=0.0, hi=1e-4, strict_hi=True)
            _chk_num(grec["frozen_slab_eww_rel_violation"], f"P51B.gt.{gk}.frozen_viol_B", reasons, lo=0.0)
            _chk_num(grec["frozen_slab_eww_rel_violation_closureA"], f"P51B.gt.{gk}.frozen_viol_A", reasons, lo=0.0)
            _chk_num(grec["brane_bending_max_at_0p5kAds"], f"P51B.gt.{gk}.brane_bend", reasons, lo=0.0)

            bpd = grec["bessel_prod_domain"]
            if _chk_keys(bpd, {"nu_s", "x_ir", "x_min", "x_max"}, set(), f"P51B.gt.{gk}.bessel_prod_domain", reasons):
                for bk in ("nu_s", "x_ir", "x_min", "x_max"):
                    _chk_num(bpd[bk], f"P51B.gt.{gk}.bessel_prod_domain.{bk}", reasons, lo=0.0, strict_lo=(not is_ctrl))
                if not is_ctrl and isinstance(slabs, dict) and isinstance(slabs.get(slab_ref_k), dict):
                    slr = slabs[slab_ref_k]
                    if _is_real_num(slr.get("beta_ext")) and _is_real_num(slr.get("k_ads")) and float(slr["k_ads"]) > 0.0:
                        _chk_close(bpd["nu_s"], 1.0 + float(slr["beta_ext"]) / float(slr["k_ads"]), 1e-8, f"P51B.gt.{gk}.bpd.nu_s_vs_slab", reasons)
                if not is_ctrl and isinstance(bb, dict) and isinstance(bb.get("samples"), dict):
                    sl_tag = "stagea" if gk == "stage_a_physical" else "arch2"
                    s_map = bb["samples"]
                    for sub_k, x_key in (("xir", "x_ir"), ("xmin", "x_min"), ("xmid", "nu_s"), ("xmax", "x_max")):
                        b_ent = s_map.get(f"prod_{sl_tag}_{sub_k}")
                        if isinstance(b_ent, dict) and _is_real_num(bpd["nu_s"]) and _is_real_num(bpd[x_key]):
                            _chk_close(b_ent.get("nu"), float(bpd["nu_s"]), 1e-8 * max(1.0, abs(float(bpd["nu_s"]))), f"P51B.bessel.prod_{sl_tag}_{sub_k}.nu_vs_prod", reasons)
                            _chk_close(b_ent.get("x"), float(bpd[x_key]), 1e-8 * max(1.0, abs(float(bpd[x_key]))), f"P51B.bessel.prod_{sl_tag}_{sub_k}.x_vs_prod", reasons)
                    for ord_k, ord_nu in ((f"prod_nu1_{sl_tag}_xmax", 1.0), (f"prod_tensor_nu2_{sl_tag}_xmax", 2.0)):
                        b_ent = s_map.get(ord_k)
                        if isinstance(b_ent, dict) and _is_real_num(bpd["x_max"]):
                            _chk_close(b_ent.get("nu"), ord_nu, 1e-12, f"P51B.bessel.{ord_k}.nu", reasons)
                            _chk_close(b_ent.get("x"), float(bpd["x_max"]), 1e-8 * max(1.0, abs(float(bpd["x_max"]))), f"P51B.bessel.{ord_k}.x_vs_prod", reasons)

            fref = grec["filon_refinement"]
            fref_ok = False
            if is_ctrl:
                _chk_keys(fref, set(), set(), f"P51B.gt.{gk}.filon_refinement", reasons)
            else:
                fr_req = {
                    "nk_coarse",
                    "nk_fine",
                    "r10_phi_amp_diff",
                    "r10_psi_amp_diff",
                    "r10_gamma_diff",
                    "r10_gamma_diff_closureA",
                    "r30_phi_amp_diff",
                    "r30_psi_amp_diff",
                    "r30_phi_amp_diff_closureA",
                    "r30_psi_amp_diff_closureA",
                    "r30_gamma_diff",
                    "r30_gamma_diff_closureA",
                    "r30_gt_cPhi_fine",
                    "r30_gt_cPsi_fine",
                    "r30_gt_cPhi_closureA_fine",
                    "r30_gt_cPsi_closureA_fine",
                }
                if has_dec:
                    fr_req |= {"arch2_5decade_max_force_power_diff", "arch2_5decade_max_gamma_diff"}
                if _chk_keys(fref, fr_req, set(), f"P51B.gt.{gk}.filon_refinement", reasons):
                    fref_ok = True
                    _chk_int(fref["nk_coarse"], f"P51B.gt.{gk}.filon.nk_coarse", reasons, eq=560)
                    _chk_int(fref["nk_fine"], f"P51B.gt.{gk}.filon.nk_fine", reasons, eq=1120)
                    for fk in (
                        "r10_phi_amp_diff",
                        "r10_psi_amp_diff",
                        "r10_gamma_diff",
                        "r10_gamma_diff_closureA",
                        "r30_phi_amp_diff",
                        "r30_psi_amp_diff",
                        "r30_phi_amp_diff_closureA",
                        "r30_psi_amp_diff_closureA",
                        "r30_gamma_diff",
                        "r30_gamma_diff_closureA",
                    ):
                        _chk_num(fref[fk], f"P51B.gt.{gk}.filon.{fk}", reasons, lo=0.0, hi=1e-4, strict_hi=True)
                    for ck in ("r30_gt_cPhi_fine", "r30_gt_cPsi_fine", "r30_gt_cPhi_closureA_fine", "r30_gt_cPsi_closureA_fine"):
                        _chk_num(fref[ck], f"P51B.gt.{gk}.filon.{ck}", reasons, lo=0.0, strict_lo=True)
                    if has_dec:
                        _chk_num(fref["arch2_5decade_max_force_power_diff"], f"P51B.gt.{gk}.filon.5dec_fp", reasons, lo=0.0, hi=3e-3, strict_hi=True)
                        _chk_num(fref["arch2_5decade_max_gamma_diff"], f"P51B.gt.{gk}.filon.5dec_gam", reasons, lo=0.0, hi=1e-4, strict_hi=True)

            rs = grec["real_space"]
            rs_fields = {
                "r_over_lAdS",
                "r_phys",
                "minus_r_Phi_over_G4M",
                "minus_r_Psi_over_G4M",
                "gamma_ppn",
                "closureA_minus_r_Phi_over_G4M",
                "closureA_minus_r_Psi_over_G4M",
                "closureA_gamma_ppn",
                "closure_AB_gamma_diff",
                "closure_AB_phi_rel_diff",
                "gt_pred_Phi",
                "gt_pred_Psi",
                "gt_measured_cPhi",
                "gt_measured_cPsi",
            }
            if _chk_keys(rs, exp_rs_keys, set(), f"P51B.gt.{gk}.real_space", reasons):
                for rk in sorted(exp_rs_keys):
                    rv = rs[rk]
                    if _chk_keys(rv, rs_fields, set(), f"P51B.gt.{gk}.rs.{rk}", reasons):
                        rr_v = _chk_num(rv["r_over_lAdS"], f"P51B.gt.{gk}.rs.{rk}.r_over_lAdS", reasons, lo=0.0, strict_lo=True)
                        if rr_v is not None:
                            _chk_close(rr_v, exp_rs_map[rk], 1e-12, f"P51B.gt.{gk}.rs.{rk}.r_over_lAdS_pin", reasons)
                        for pk in ("r_phys", "gt_pred_Phi", "gt_pred_Psi"):
                            _chk_num(rv[pk], f"P51B.gt.{gk}.rs.{rk}.{pk}", reasons, lo=0.0, strict_lo=True)
                        for nk in ("closure_AB_gamma_diff", "closure_AB_phi_rel_diff"):
                            _chk_num(rv[nk], f"P51B.gt.{gk}.rs.{rk}.{nk}", reasons, lo=0.0)
                        mp_pb = _chk_num(rv["minus_r_Phi_over_G4M"], f"P51B.gt.{gk}.rs.{rk}.minus_r_Phi_over_G4M", reasons)
                        mp_sb = _chk_num(rv["minus_r_Psi_over_G4M"], f"P51B.gt.{gk}.rs.{rk}.minus_r_Psi_over_G4M", reasons)
                        gb = _chk_num(rv["gamma_ppn"], f"P51B.gt.{gk}.rs.{rk}.gamma_ppn", reasons)
                        mp_pa = _chk_num(rv["closureA_minus_r_Phi_over_G4M"], f"P51B.gt.{gk}.rs.{rk}.closureA_minus_r_Phi_over_G4M", reasons)
                        mp_sa = _chk_num(rv["closureA_minus_r_Psi_over_G4M"], f"P51B.gt.{gk}.rs.{rk}.closureA_minus_r_Psi_over_G4M", reasons)
                        ga = _chk_num(rv["closureA_gamma_ppn"], f"P51B.gt.{gk}.rs.{rk}.closureA_gamma_ppn", reasons)
                        _chk_num(rv["gt_measured_cPhi"], f"P51B.gt.{gk}.rs.{rk}.gt_measured_cPhi", reasons)
                        _chk_num(rv["gt_measured_cPsi"], f"P51B.gt.{gk}.rs.{rk}.gt_measured_cPsi", reasons)
                        if rr_v is not None and l_v is not None:
                            _chk_close(rv["r_phys"], rr_v * l_v, 1e-8 * max(1.0, abs(rr_v * l_v)), f"P51B.gt.{gk}.rs.{rk}.r_phys_recomp", reasons)
                            _chk_close(rv["gt_pred_Phi"], 1.0 + 2.0 / (3.0 * (rr_v**2)), 1e-10, f"P51B.gt.{gk}.rs.{rk}.gt_pred_Phi_recomp", reasons)
                            _chk_close(rv["gt_pred_Psi"], 1.0 + 1.0 / (3.0 * (rr_v**2)), 1e-10, f"P51B.gt.{gk}.rs.{rk}.gt_pred_Psi_recomp", reasons)
                        # Enforce defining gamma = Psi / Phi identity on BOTH Closure B and Closure A (C-R3-1)
                        if mp_pb is not None and mp_sb is not None and abs(mp_pb) > 1e-30:
                            _chk_close(rv["gamma_ppn"], mp_sb / mp_pb, 1e-10 * max(1.0, abs(mp_sb / mp_pb)), f"P51B.gt.{gk}.rs.{rk}.gamma_B_recomp", reasons)
                        if mp_pa is not None and mp_sa is not None and abs(mp_pa) > 1e-30:
                            _chk_close(rv["closureA_gamma_ppn"], mp_sa / mp_pa, 1e-10 * max(1.0, abs(mp_sa / mp_pa)), f"P51B.gt.{gk}.rs.{rk}.gamma_A_recomp", reasons)
                        if ga is not None and gb is not None:
                            _chk_close(rv["closure_AB_gamma_diff"], abs(ga - gb), 1e-12, f"P51B.gt.{gk}.rs.{rk}.ab_gam_recomp", reasons)
                        if mp_pa is not None and mp_pb is not None:
                            _chk_close(rv["closure_AB_phi_rel_diff"], abs(mp_pa - mp_pb) / max(abs(mp_pb), 1e-30), 1e-12, f"P51B.gt.{gk}.rs.{rk}.ab_phi_recomp", reasons)
                        if rr_v is not None and mp_pb is not None and mp_sb is not None:
                            _chk_close(rv["gt_measured_cPhi"], (mp_pb - 1.0) * (rr_v**2), 1e-9 * max(1.0, abs((mp_pb - 1.0) * (rr_v**2))), f"P51B.gt.{gk}.rs.{rk}.cPhi_recomp", reasons)
                            _chk_close(rv["gt_measured_cPsi"], (mp_sb - 1.0) * (rr_v**2), 1e-9 * max(1.0, abs((mp_sb - 1.0) * (rr_v**2))), f"P51B.gt.{gk}.rs.{rk}.cPsi_recomp", reasons)
                # Cross-check fine-grid r=30*l_AdS GT coefficients directly against coarse real_space + Filon amp diffs (C-R3-1)
                if fref_ok and isinstance(rs.get("r_30.0000_lAdS"), dict):
                    r30d = rs["r_30.0000_lAdS"]
                    for fine_k, coarse_expr, diff_k in (
                        ("r30_gt_cPhi_fine", r30d.get("gt_measured_cPhi"), "r30_phi_amp_diff"),
                        ("r30_gt_cPsi_fine", r30d.get("gt_measured_cPsi"), "r30_psi_amp_diff"),
                        (
                            "r30_gt_cPhi_closureA_fine",
                            (float(r30d["closureA_minus_r_Phi_over_G4M"]) - 1.0) * 900.0 if _is_real_num(r30d.get("closureA_minus_r_Phi_over_G4M")) else None,
                            "r30_phi_amp_diff_closureA",
                        ),
                        (
                            "r30_gt_cPsi_closureA_fine",
                            (float(r30d["closureA_minus_r_Psi_over_G4M"]) - 1.0) * 900.0 if _is_real_num(r30d.get("closureA_minus_r_Psi_over_G4M")) else None,
                            "r30_psi_amp_diff_closureA",
                        ),
                    ):
                        if _is_real_num(fref.get(fine_k)) and _is_real_num(coarse_expr) and _is_real_num(fref.get(diff_k)):
                            _chk_close(
                                abs(float(fref[fine_k]) - float(coarse_expr)),
                                900.0 * float(fref[diff_k]),
                                1e-8 * max(1.0, 900.0 * float(fref[diff_k])),
                                f"P51B.gt.{gk}.filon.{fine_k}_vs_rs30",
                                reasons,
                            )

            if has_dec:
                dec = grec["arch2_5decade_crossover"]
                dec_fields = {
                    "r_window",
                    "r_center",
                    "r_center_over_lAdS",
                    "force_power_closureA",
                    "force_power_closureB",
                    "gamma_ppn_center_closureA",
                    "gamma_ppn_center_closureB",
                    "minus_r_Phi_over_G4M_center_closureB",
                    "closure_AB_force_power_diff",
                    "closure_AB_gamma_diff",
                    "filon_fine_force_power_diff_A",
                    "filon_fine_force_power_diff_B",
                    "filon_fine_gamma_diff_A",
                    "filon_fine_gamma_diff_B",
                }
                if _chk_keys(dec, exp_dec_keys, set(), "P51B.gt.arch2.decades", reasons):
                    re_fp = 0.0
                    re_gm = 0.0
                    for dk in sorted(exp_dec_keys):
                        dv = dec[dk]
                        exp_lo, exp_hi = exp_dec_map[dk]
                        if _chk_keys(dv, dec_fields, set(), f"P51B.gt.arch2.dec.{dk}", reasons):
                            rw = dv["r_window"]
                            if not isinstance(rw, list) or len(rw) != 2 or not all(_is_real_num(x) and float(x) > 0.0 for x in rw) or float(rw[0]) >= float(rw[1]):
                                reasons.append(f"P51B.gt.arch2.dec.{dk}.r_window invalid")
                            else:
                                _chk_close(rw[0], exp_lo, 1e-12 * exp_lo, f"P51B.gt.arch2.dec.{dk}.r_window_lo", reasons)
                                _chk_close(rw[1], exp_hi, 1e-12 * exp_hi, f"P51B.gt.arch2.dec.{dk}.r_window_hi", reasons)
                            rc_v = _chk_num(dv["r_center"], f"P51B.gt.arch2.dec.{dk}.r_center", reasons, lo=0.0, strict_lo=True)
                            if rc_v is not None:
                                exp_rc = math.sqrt(exp_lo * exp_hi)
                                _chk_close(rc_v, exp_rc, 1e-10 * exp_rc, f"P51B.gt.arch2.dec.{dk}.r_center_pin", reasons)
                            _chk_num(dv["r_center_over_lAdS"], f"P51B.gt.arch2.dec.{dk}.r_center_over_lAdS", reasons, lo=0.0, strict_lo=True)
                            fpa = _chk_num(dv["force_power_closureA"], f"P51B.gt.arch2.dec.{dk}.force_power_closureA", reasons, lo=0.0, strict_lo=True)
                            fpb = _chk_num(dv["force_power_closureB"], f"P51B.gt.arch2.dec.{dk}.force_power_closureB", reasons, lo=0.0, strict_lo=True)
                            gma = _chk_num(dv["gamma_ppn_center_closureA"], f"P51B.gt.arch2.dec.{dk}.gamma_ppn_center_closureA", reasons, lo=0.0, strict_lo=True)
                            gmb = _chk_num(dv["gamma_ppn_center_closureB"], f"P51B.gt.arch2.dec.{dk}.gamma_ppn_center_closureB", reasons, lo=0.0, strict_lo=True)
                            _chk_num(dv["minus_r_Phi_over_G4M_center_closureB"], f"P51B.gt.arch2.dec.{dk}.minus_r_Phi_over_G4M_center_closureB", reasons, lo=0.0, strict_lo=True)
                            for nk in ("closure_AB_force_power_diff", "closure_AB_gamma_diff"):
                                _chk_num(dv[nk], f"P51B.gt.arch2.dec.{dk}.{nk}", reasons, lo=0.0)
                            if rc_v is not None and l_v is not None:
                                _chk_close(dv["r_center_over_lAdS"], rc_v / l_v, 1e-12 * max(1.0, abs(rc_v / l_v)), f"P51B.gt.arch2.dec.{dk}.rc_over_l_recomp", reasons)
                            if fpa is not None and fpb is not None:
                                _chk_close(dv["closure_AB_force_power_diff"], abs(fpa - fpb), 1e-12, f"P51B.gt.arch2.dec.{dk}.ab_fp_recomp", reasons)
                            if gma is not None and gmb is not None:
                                _chk_close(dv["closure_AB_gamma_diff"], abs(gma - gmb), 1e-12, f"P51B.gt.arch2.dec.{dk}.ab_gm_recomp", reasons)
                            dfpa = _chk_num(dv["filon_fine_force_power_diff_A"], f"P51B.gt.arch2.dec.{dk}.dfpA", reasons, lo=0.0, hi=3e-3, strict_hi=True)
                            dfpb = _chk_num(dv["filon_fine_force_power_diff_B"], f"P51B.gt.arch2.dec.{dk}.dfpB", reasons, lo=0.0, hi=3e-3, strict_hi=True)
                            dgma = _chk_num(dv["filon_fine_gamma_diff_A"], f"P51B.gt.arch2.dec.{dk}.dgmA", reasons, lo=0.0, hi=1e-4, strict_hi=True)
                            dgmb = _chk_num(dv["filon_fine_gamma_diff_B"], f"P51B.gt.arch2.dec.{dk}.dgmB", reasons, lo=0.0, hi=1e-4, strict_hi=True)
                            if None not in (dfpa, dfpb, dgma, dgmb):
                                re_fp = max(re_fp, dfpa, dfpb)
                                re_gm = max(re_gm, dgma, dgmb)
                    if isinstance(fref, dict):
                        if "arch2_5decade_max_force_power_diff" in fref:
                            _chk_close(fref["arch2_5decade_max_force_power_diff"], re_fp, 1e-12, "P51B.gt.arch2.filon.5dec_fp_recomp", reasons)
                        if "arch2_5decade_max_gamma_diff" in fref:
                            _chk_close(fref["arch2_5decade_max_gamma_diff"], re_gm, 1e-12, "P51B.gt.arch2.filon.5dec_gm_recomp", reasons)

    # 2e. 2D confined EM, symmetric Stage-A & Arch2 refinements, live uniform-B0 PDE, and zero-floor beta-tail transition
    em = p51b.get("confined_em_2d")
    em_top_req = {"stage_a_physical", "stage_a_refinement", "arch2_h8_physical", "arch2_refinement", "control_unconfined_Z4_1"}
    if _chk_keys(em, em_top_req, set(), "P51B.confined_em_2d", reasons):
        em_base_keys = {
            "slab_name",
            "unconfined_z4_1",
            "nr",
            "nw",
            "domain_scale",
            "w_max",
            "r_max",
            "wg_floor",
            "i_gam_ref",
            "r_window",
            "r_probe",
            "r_probe_over_lAdS",
            "coulomb_slope",
            "coulomb_4d_ratio_at_probe",
            "dipole_psiM_slope",
            "dipole_4d_ratio_at_probe",
            "dipole_B2_stress_slope",
            "dipole_eq_aniso_at_probe",
            "dipole_eq_aniso_all_negative",
            "dipole_s2_avg_aniso_at_probe",
            "dipole_s2_int_aniso_at_probe",
            "dipole_s2_avg_aniso_all_positive",
            "dipole_s2_avg_aniso_slope",
            "dipole_s2_int_aniso_slope",
            "uniform_B0_pde_rel_res",
            "uniform_B0_psi_max_rel_err",
            "uniform_B0_bi_b_ref",
            "uniform_B0_aniso_local_val",
            "uniform_B0_aniso_local_slope",
            "uniform_B0_aniso_sphere_slope",
            "uniform_B0_bi_s2_avg_slope",
            "g4_scope",
        }
        for ek, is_unconf, has_bt, slab_em_k in (
            ("stage_a_physical", False, False, "stage_a"),
            ("arch2_h8_physical", False, True, "arch2_h8"),
            ("control_unconfined_Z4_1", True, False, "arch2_h8"),
        ):
            erec = em[ek]
            if not _chk_keys(erec, em_base_keys | ({"regularized_beta_tail_check"} if has_bt else set()), set(), f"P51B.em.{ek}", reasons):
                continue
            _chk_str(erec["slab_name"], f"P51B.em.{ek}.slab_name", reasons)
            _chk_str(erec["g4_scope"], f"P51B.em.{ek}.g4_scope", reasons)
            _chk_bool(erec["unconfined_z4_1"], f"P51B.em.{ek}.unconfined_z4_1", reasons, eq=is_unconf)
            _chk_int(erec["nr"], f"P51B.em.{ek}.nr", reasons, eq=240)
            _chk_int(erec["nw"], f"P51B.em.{ek}.nw", reasons, eq=120)
            _chk_close(erec["domain_scale"], 1.0, 1e-12, f"P51B.em.{ek}.domain_scale", reasons)
            _chk_close(erec["uniform_B0_bi_b_ref"], 2.0, 1e-12, f"P51B.em.{ek}.uniform_B0_bi_b_ref", reasons)
            _chk_num(erec["uniform_B0_pde_rel_res"], f"P51B.em.{ek}.uniform_B0_pde_rel_res", reasons, lo=0.0, hi=1e-8, strict_hi=True)
            _chk_num(erec["uniform_B0_psi_max_rel_err"], f"P51B.em.{ek}.uniform_B0_psi_max_rel_err", reasons, lo=0.0, hi=5e-3, strict_hi=True)
            for pk in ("w_max", "r_max", "wg_floor", "i_gam_ref", "r_probe", "r_probe_over_lAdS", "uniform_B0_aniso_local_val"):
                _chk_num(erec[pk], f"P51B.em.{ek}.{pk}", reasons, lo=0.0, strict_lo=True)
            slr = slabs.get(slab_em_k) if isinstance(slabs, dict) else None
            if isinstance(slr, dict):
                if not is_unconf and _is_real_num(slr.get("i_gam")):
                    _chk_close(erec["i_gam_ref"], float(slr["i_gam"]), 1e-10 * max(1.0, abs(float(slr["i_gam"]))), f"P51B.em.{ek}.i_gam_vs_slab", reasons)
                if _is_real_num(slr.get("l_ads")) and float(slr["l_ads"]) > 0.0 and _is_real_num(erec["r_probe"]):
                    _chk_close(erec["r_probe_over_lAdS"], float(erec["r_probe"]) / float(slr["l_ads"]), 1e-12, f"P51B.em.{ek}.r_probe_over_lAdS_recomp", reasons)
                if _is_real_num(slr.get("h_grad_e")) and float(slr["h_grad_e"]) > 0.0:
                    sc_h = float(slr["h_grad_e"]) / 8.0
                    _chk_close(erec["w_max"], 2000.0 * sc_h, 1e-8 * max(1.0, 2000.0 * sc_h), f"P51B.em.{ek}.w_max_vs_h", reasons)
                    _chk_close(erec["r_max"], 60000.0 * sc_h, 1e-8 * max(1.0, 60000.0 * sc_h), f"P51B.em.{ek}.r_max_vs_h", reasons)
                    _chk_close(erec["r_probe"], 150.0 * sc_h, 1e-8 * max(1.0, 150.0 * sc_h), f"P51B.em.{ek}.r_probe_vs_h", reasons)
            rw = erec["r_window"]
            if not isinstance(rw, list) or len(rw) != 2 or not all(_is_real_num(x) and float(x) > 0.0 for x in rw) or float(rw[0]) >= float(rw[1]):
                reasons.append(f"P51B.em.{ek}.r_window invalid")
            elif isinstance(slr, dict) and _is_real_num(slr.get("h_grad_e")) and float(slr["h_grad_e"]) > 0.0:
                sc_h = float(slr["h_grad_e"]) / 8.0
                _chk_close(rw[0], 50.0 * sc_h, 1e-8 * max(1.0, 50.0 * sc_h), f"P51B.em.{ek}.r_window_lo", reasons)
                _chk_close(rw[1], 250.0 * sc_h, 1e-8 * max(1.0, 250.0 * sc_h), f"P51B.em.{ek}.r_window_hi", reasons)
            for fn in (
                "coulomb_slope",
                "coulomb_4d_ratio_at_probe",
                "dipole_psiM_slope",
                "dipole_4d_ratio_at_probe",
                "dipole_B2_stress_slope",
                "dipole_eq_aniso_at_probe",
                "dipole_s2_avg_aniso_at_probe",
                "dipole_s2_int_aniso_at_probe",
                "dipole_s2_avg_aniso_slope",
                "dipole_s2_int_aniso_slope",
                "uniform_B0_aniso_local_slope",
                "uniform_B0_aniso_sphere_slope",
                "uniform_B0_bi_s2_avg_slope",
            ):
                _chk_num(erec[fn], f"P51B.em.{ek}.{fn}", reasons)
            eq_neg = _chk_bool(erec["dipole_eq_aniso_all_negative"], f"P51B.em.{ek}.dipole_eq_aniso_all_negative", reasons)
            s2_pos = _chk_bool(erec["dipole_s2_avg_aniso_all_positive"], f"P51B.em.{ek}.dipole_s2_avg_aniso_all_positive", reasons)
            # Enforce exact sign consistency between probe value and window sign flag (C-R3-1)
            if eq_neg is True and _is_real_num(erec["dipole_eq_aniso_at_probe"]) and float(erec["dipole_eq_aniso_at_probe"]) >= 0.0:
                reasons.append(f"P51B.em.{ek}.dipole_eq_aniso_at_probe >= 0 contradicts dipole_eq_aniso_all_negative=True")
            if s2_pos is True and _is_real_num(erec["dipole_s2_avg_aniso_at_probe"]) and float(erec["dipole_s2_avg_aniso_at_probe"]) <= 0.0:
                reasons.append(f"P51B.em.{ek}.dipole_s2_avg_aniso_at_probe <= 0 contradicts dipole_s2_avg_aniso_all_positive=True")
            if _is_real_num(erec["r_probe"]) and _is_real_num(erec["dipole_s2_avg_aniso_at_probe"]):
                exp_s2_int = 4.0 * math.pi * (float(erec["r_probe"]) ** 2) * float(erec["dipole_s2_avg_aniso_at_probe"])
                _chk_close(erec["dipole_s2_int_aniso_at_probe"], exp_s2_int, 1e-11 * max(1.0, abs(exp_s2_int)), f"P51B.em.{ek}.s2_int_identity", reasons)
            if _is_real_num(erec["dipole_s2_avg_aniso_slope"]) and _is_real_num(erec["dipole_s2_int_aniso_slope"]):
                _chk_close(float(erec["dipole_s2_int_aniso_slope"]) - float(erec["dipole_s2_avg_aniso_slope"]), 2.0, 1e-8, f"P51B.em.{ek}.s2_slope_diff_2", reasons)
            if _is_real_num(erec["uniform_B0_aniso_local_slope"]) and _is_real_num(erec["uniform_B0_aniso_sphere_slope"]):
                _chk_close(float(erec["uniform_B0_aniso_sphere_slope"]) - float(erec["uniform_B0_aniso_local_slope"]), 2.0, 1e-8, f"P51B.em.{ek}.unif_slope_diff_2", reasons)

            if has_bt:
                bt = erec["regularized_beta_tail_check"]
                bt_req = {
                    "nu_em",
                    "w_deep",
                    "y_l_1d",
                    "y_deep",
                    "y_deep_over_yL",
                    "r_char",
                    "bessel_em_xmin",
                    "bessel_em_xmax",
                    "i_beta_min",
                    "i_beta_max",
                    "max_rel_err",
                    "samples",
                    "small_kw_w_actual",
                    "small_kw_max_rel_err",
                    "small_kw_samples",
                    "regime_note",
                }
                if _chk_keys(bt, bt_req, set(), "P51B.em.arch2.beta_tail", reasons):
                    _chk_str(bt["regime_note"], "P51B.em.arch2.beta_tail.regime_note", reasons)
                    nu_bt = _chk_num(bt["nu_em"], "P51B.em.arch2.beta_tail.nu_em", reasons, lo=0.0, strict_lo=True)
                    wd_bt = _chk_num(bt["w_deep"], "P51B.em.arch2.beta_tail.w_deep", reasons, lo=0.0, strict_lo=True)
                    yl_bt = _chk_num(bt["y_l_1d"], "P51B.em.arch2.beta_tail.y_l_1d", reasons, lo=0.0, strict_lo=True)
                    yd_bt = _chk_num(bt["y_deep"], "P51B.em.arch2.beta_tail.y_deep", reasons, lo=0.0, strict_lo=True)
                    rc_bt = _chk_num(bt["r_char"], "P51B.em.arch2.beta_tail.r_char", reasons, lo=0.0, strict_lo=True)
                    bxmin_bt = _chk_num(bt["bessel_em_xmin"], "P51B.em.arch2.beta_tail.bessel_em_xmin", reasons, lo=0.0, strict_lo=True)
                    bxmax_bt = _chk_num(bt["bessel_em_xmax"], "P51B.em.arch2.beta_tail.bessel_em_xmax", reasons, lo=0.0, strict_lo=True)
                    wsm_bt = _chk_num(bt["small_kw_w_actual"], "P51B.em.arch2.beta_tail.small_kw_w_actual", reasons, lo=0.0, strict_lo=True)
                    _chk_num(bt["y_deep_over_yL"], "P51B.em.arch2.beta_tail.y_deep_over_yL", reasons, lo=100.0)
                    _chk_num(bt["i_beta_min"], "P51B.em.arch2.beta_tail.i_beta_min", reasons, lo=0.0, hi=0.35)
                    _chk_num(bt["i_beta_max"], "P51B.em.arch2.beta_tail.i_beta_max", reasons, lo=0.98, hi=1.0)
                    _chk_num(bt["max_rel_err"], "P51B.em.arch2.beta_tail.max_rel_err", reasons, lo=0.0, hi=5e-3, strict_hi=True)
                    _chk_num(bt["small_kw_max_rel_err"], "P51B.em.arch2.beta_tail.small_kw_max_rel_err", reasons, lo=0.0, hi=5e-3, strict_hi=True)
                    # Cross-check defining beta-tail parameters & Bessel EM endpoints (C-R3-1 & M-R3-4)
                    if isinstance(slr, dict):
                        if _is_real_num(slr.get("beta_ext")) and _is_real_num(slr.get("k_ads")) and float(slr["k_ads"]) > 0.0 and nu_bt is not None:
                            _chk_close(nu_bt, 1.0 + float(slr["beta_ext"]) / float(slr["k_ads"]), 1e-8, "P51B.em.bt.nu_em_vs_slab", reasons)
                        if _is_real_num(slr.get("h_grad_e")) and float(slr["h_grad_e"]) > 0.0 and wd_bt is not None:
                            _chk_close(wd_bt, 25000.0 * (float(slr["h_grad_e"]) / 8.0), 1e-8 * max(1.0, wd_bt), "P51B.em.bt.w_deep_vs_h", reasons)
                    if yl_bt is not None and yd_bt is not None:
                        _chk_close(bt["y_deep_over_yL"], yd_bt / yl_bt, 1e-10 * (yd_bt / yl_bt), "P51B.em.bt.yd_over_yl", reasons)
                    if yd_bt is not None and nu_bt is not None and rc_bt is not None:
                        _chk_close(rc_bt, yd_bt / math.sqrt(2.0 * nu_bt), 1e-10 * max(1.0, rc_bt), "P51B.em.bt.r_char_recomp", reasons)
                    if isinstance(bb, dict) and isinstance(bb.get("samples"), dict) and nu_bt is not None:
                        for b_key_em, x_val_em in (("prod_em_beta_xmin", bxmin_bt), ("prod_em_beta_xmax", bxmax_bt)):
                            b_ent = bb["samples"].get(b_key_em)
                            if isinstance(b_ent, dict) and x_val_em is not None:
                                _chk_close(b_ent.get("nu"), nu_bt, 1e-8 * max(1.0, nu_bt), f"P51B.bessel.{b_key_em}.nu_vs_em", reasons)
                                _chk_close(b_ent.get("x"), x_val_em, 1e-8 * max(1.0, x_val_em), f"P51B.bessel.{b_key_em}.x_vs_em", reasons)

                    bt_samps = bt["samples"]
                    exp_bt_mults = {"r_0.3rchar": 0.3, "r_0.7rchar": 0.7, "r_1.2rchar": 1.2, "r_2.0rchar": 2.0, "r_4.0rchar": 4.0}
                    if _chk_keys(bt_samps, set(exp_bt_mults.keys()), set(), "P51B.em.arch2.beta_tail.samples", reasons):
                        re_bt_max = 0.0
                        re_ib_min, re_ib_max = 1.0, 0.0
                        ig_ref_v = float(erec["i_gam_ref"]) if _is_real_num(erec["i_gam_ref"]) and float(erec["i_gam_ref"]) > 0.0 else None
                        for sk_b, mult_b in exp_bt_mults.items():
                            sv = bt_samps[sk_b]
                            if _chk_keys(sv, {"r_actual", "u_r_over_y", "i_beta_factor", "a0_num_unitQ", "a0_beta_pred_unitQ", "rel_err"}, set(), f"P51B.em.bt.{sk_b}", reasons):
                                ra_v = _chk_num(sv["r_actual"], f"P51B.em.bt.{sk_b}.r", reasons, lo=0.0, strict_lo=True)
                                u_v = _chk_num(sv["u_r_over_y"], f"P51B.em.bt.{sk_b}.u", reasons, lo=0.0, strict_lo=True)
                                ibv = _chk_num(sv["i_beta_factor"], f"P51B.em.bt.{sk_b}.ib", reasons, lo=0.0, hi=1.0)
                                anv = _chk_num(sv["a0_num_unitQ"], f"P51B.em.bt.{sk_b}.num", reasons, lo=0.0, strict_lo=True)
                                apv = _chk_num(sv["a0_beta_pred_unitQ"], f"P51B.em.bt.{sk_b}.pred", reasons, lo=0.0, strict_lo=True)
                                rlv = _chk_num(sv["rel_err"], f"P51B.em.bt.{sk_b}.rel", reasons, lo=0.0, hi=5e-3, strict_hi=True)
                                if ra_v is not None and rc_bt is not None:
                                    _chk_close(ra_v, mult_b * rc_bt, 1e-10 * max(1.0, mult_b * rc_bt), f"P51B.em.bt.{sk_b}.r_pin", reasons)
                                if ra_v is not None and yd_bt is not None and u_v is not None:
                                    _chk_close(u_v, ra_v / yd_bt, 1e-10 * max(1.0, ra_v / yd_bt), f"P51B.em.bt.{sk_b}.u_recomp", reasons)
                                if u_v is not None and nu_bt is not None and ibv is not None:
                                    exp_ib = float(betainc(0.5, nu_bt, (u_v * u_v) / (1.0 + u_v * u_v)))
                                    _chk_close(ibv, exp_ib, 1e-10, f"P51B.em.bt.{sk_b}.ib_recomp", reasons)
                                if ibv is not None and ra_v is not None and ig_ref_v is not None and apv is not None:
                                    exp_pred = ibv / (4.0 * math.pi * ig_ref_v * ra_v)
                                    _chk_close(apv, exp_pred, 1e-10 * max(1e-30, abs(exp_pred)), f"P51B.em.bt.{sk_b}.pred_recomp", reasons)
                                if None not in (ibv, anv, apv, rlv):
                                    ref_r = abs(anv - apv) / max(abs(apv), 1e-30)
                                    _chk_close(rlv, ref_r, 1e-12, f"P51B.em.bt.{sk_b}.rel_recomp", reasons)
                                    re_bt_max = max(re_bt_max, ref_r)
                                    re_ib_min = min(re_ib_min, ibv)
                                    re_ib_max = max(re_ib_max, ibv)
                        _chk_close(bt["max_rel_err"], re_bt_max, 1e-12, "P51B.em.bt.max_rel_recomp", reasons)
                        _chk_close(bt["i_beta_min"], re_ib_min, 1e-12, "P51B.em.bt.ib_min_recomp", reasons)
                        _chk_close(bt["i_beta_max"], re_ib_max, 1e-12, "P51B.em.bt.ib_max_recomp", reasons)

                    sm_samps = bt["small_kw_samples"]
                    exp_sm_targets = {"r_15": 15.0, "r_30": 30.0, "r_50": 50.0, "r_150": 150.0}
                    if _chk_keys(sm_samps, set(exp_sm_targets.keys()), set(), "P51B.em.arch2.beta_tail.small_kw_samples", reasons):
                        re_sm_max = 0.0
                        sc_h_sm = (float(slr["h_grad_e"]) / 8.0) if (isinstance(slr, dict) and _is_real_num(slr.get("h_grad_e"))) else None
                        for sk_m, rt_m in exp_sm_targets.items():
                            sv = sm_samps[sk_m]
                            if _chk_keys(sv, {"r_actual", "w_actual", "a0_2d_fd", "a0_finite_y0_schur", "rel_err"}, set(), f"P51B.em.sm.{sk_m}", reasons):
                                ra_m = _chk_num(sv["r_actual"], f"P51B.em.sm.{sk_m}.r", reasons, lo=0.0, strict_lo=True)
                                wa_m = _chk_num(sv["w_actual"], f"P51B.em.sm.{sk_m}.w", reasons, lo=0.0, strict_lo=True)
                                if ra_m is not None and sc_h_sm is not None:
                                    _chk_close(ra_m, rt_m * sc_h_sm, 0.08 * rt_m * sc_h_sm, f"P51B.em.sm.{sk_m}.r_near_target", reasons)
                                if wa_m is not None and wsm_bt is not None:
                                    _chk_close(wa_m, wsm_bt, 1e-12, f"P51B.em.sm.{sk_m}.w_match", reasons)
                                a2d = _chk_num(sv["a0_2d_fd"], f"P51B.em.sm.{sk_m}.2d", reasons, lo=0.0, strict_lo=True)
                                asc = _chk_num(sv["a0_finite_y0_schur"], f"P51B.em.sm.{sk_m}.schur", reasons, lo=0.0, strict_lo=True)
                                rlm = _chk_num(sv["rel_err"], f"P51B.em.sm.{sk_m}.rel", reasons, lo=0.0, hi=5e-3, strict_hi=True)
                                if None not in (a2d, asc, rlm):
                                    ref_m = abs(a2d - asc) / max(abs(asc), 1e-30)
                                    _chk_close(rlm, ref_m, 1e-12, f"P51B.em.sm.{sk_m}.rel_recomp", reasons)
                                    re_sm_max = max(re_sm_max, ref_m)
                        _chk_close(bt["small_kw_max_rel_err"], re_sm_max, 1e-12, "P51B.em.sm.max_rel_recomp", reasons)

        # Symmetric 12-metric EM refinement validation for BOTH Stage-A and Arch2 (M-R3-4)
        em_ref_keys = {
            "grid_240x120_vs_320x160_coul_slope_diff",
            "grid_240x120_vs_320x160_coul_ratio_diff",
            "grid_240x120_vs_320x160_dip_slope_diff",
            "grid_240x120_vs_320x160_dip_ratio_diff",
            "floor_1e14_vs_1e16_coul_slope_diff",
            "floor_1e14_vs_1e16_coul_ratio_diff",
            "floor_1e14_vs_1e16_dip_slope_diff",
            "floor_1e14_vs_1e16_dip_ratio_diff",
            "boundary_1p0x_vs_1p5x_matched_spacing_coul_slope_diff",
            "boundary_1p0x_vs_1p5x_matched_spacing_coul_ratio_diff",
            "boundary_1p0x_vs_1p5x_matched_spacing_dip_slope_diff",
            "boundary_1p0x_vs_1p5x_matched_spacing_dip_ratio_diff",
        }
        for ref_k_em in ("stage_a_refinement", "arch2_refinement"):
            em_r = em[ref_k_em]
            if _chk_keys(em_r, em_ref_keys, set(), f"P51B.em.{ref_k_em}", reasons):
                for rk in sorted(em_ref_keys):
                    _chk_num(em_r[rk], f"P51B.em.{ref_k_em}.{rk}", reasons, lo=0.0, hi=5e-3, strict_hi=True)

    # 2f. Nonlinear 2D conformal jobs (all 9 jobs, exact parameters, zero solver-failure reward, exact summaries)
    nl = p51b.get("nonlinear_2d_conformal")
    nl_req = {
        "mass_normalization_scope",
        "photon_regulator_scope",
        "ads5_log_running_coeff_eps_over_k_igam",
        "bg_minimal_eh",
        "bg_weyl_f0p30",
        "neutral_convergence_3grid",
        "neutral_strong_field_32x32",
        "charged_convergence_3grid",
        "charged_weyl_bi_32x32",
        "charged_weyl_bi_regcheck_32x32",
        "charged_bi_regcheck_summary",
        "control_near_critical_bi_32x32",
        "control_near_critical_bi_regcheck_32x32",
        "control_bi_regcheck_summary",
    }
    if _chk_keys(nl, nl_req, set(), "P51B.nonlinear_2d_conformal", reasons):
        _chk_str(nl["mass_normalization_scope"], "P51B.nl.mass_normalization_scope", reasons)
        _chk_str(nl["photon_regulator_scope"], "P51B.nl.photon_regulator_scope", reasons)
        _chk_num(nl["ads5_log_running_coeff_eps_over_k_igam"], "P51B.nl.ads5_log_running_coeff", reasons, lo=0.0, strict_lo=True)

        bg_base = {"bvp_success", "alp_f", "k_ads", "l_ads", "lam5", "i_tot", "ham_max"}
        bg_k_map: dict[str, float] = {}
        for bgk, exp_alp, extra_bg in (
            ("bg_minimal_eh", 0.0, set()),
            ("bg_weyl_f0p30", 0.30, {"k_sig_center", "k_sig_max"}),
        ):
            bgd = nl[bgk]
            if _chk_keys(bgd, bg_base | extra_bg, set(), f"P51B.nl.{bgk}", reasons):
                _chk_bool(bgd["bvp_success"], f"P51B.nl.{bgk}.bvp_success", reasons, eq=True)
                _chk_close(bgd["alp_f"], exp_alp, 1e-12, f"P51B.nl.{bgk}.alp_f", reasons)
                k_bg = _chk_num(bgd["k_ads"], f"P51B.nl.{bgk}.k_ads", reasons, lo=0.0, strict_lo=True)
                l_bg = _chk_num(bgd["l_ads"], f"P51B.nl.{bgk}.l_ads", reasons, lo=0.0, strict_lo=True)
                _chk_num(bgd["i_tot"], f"P51B.nl.{bgk}.i_tot", reasons, lo=0.0, strict_lo=True)
                if k_bg is not None and l_bg is not None:
                    _chk_close(l_bg, 1.0 / k_bg, 1e-10 * (1.0 / k_bg), f"P51B.nl.{bgk}.l_ads_recomp", reasons)
                    bg_k_map[bgk] = k_bg
                _chk_num(bgd["lam5"], f"P51B.nl.{bgk}.lam5", reasons, hi=0.0, strict_hi=True)
                _chk_num(bgd["ham_max"], f"P51B.nl.{bgk}.ham_max", reasons, lo=0.0, hi=1e-11, strict_hi=True)
                for xk in sorted(extra_bg):
                    _chk_num(bgd[xk], f"P51B.nl.{bgk}.{xk}", reasons, lo=0.0, strict_lo=True)

        def _check_converged_job(
            jobj: Any,
            exp_id: str,
            exp_nr: int,
            exp_c_list: list[float],
            exp_use_em: bool,
            exp_alp: float,
            exp_b_bi: float,
            exp_eps_reg: float,
            path: str,
            bg_key: str,
            is_ctrl_quality: bool = False,
        ) -> bool:
            job_req = {"job_id", "nr", "nz", "use_em", "q_em", "b_bi", "alp_f", "eps_em_reg", "bg_max_res", "bg_max_xi", "qball_seed_res", "steps"}
            if not _chk_keys(jobj, job_req, {"runtime_s"}, path, reasons):
                return False
            if "runtime_s" in jobj:
                _chk_num(jobj["runtime_s"], f"{path}.runtime_s", reasons, lo=0.0)
            _chk_str(jobj["job_id"], f"{path}.job_id", reasons, eq=exp_id)
            _chk_int(jobj["nr"], f"{path}.nr", reasons, eq=exp_nr)
            _chk_int(jobj["nz"], f"{path}.nz", reasons, eq=exp_nr)
            _chk_bool(jobj["use_em"], f"{path}.use_em", reasons, eq=exp_use_em)
            _chk_close(jobj["q_em"], 0.45, 1e-12, f"{path}.q_em", reasons)
            _chk_close(jobj["b_bi"], exp_b_bi, 1e-12, f"{path}.b_bi", reasons)
            _chk_close(jobj["alp_f"], exp_alp, 1e-12, f"{path}.alp_f", reasons)
            _chk_close(jobj["eps_em_reg"], exp_eps_reg, 1e-15, f"{path}.eps_em_reg", reasons)
            _chk_num(jobj["bg_max_res"], f"{path}.bg_max_res", reasons, lo=0.0, hi=1e-12, strict_hi=True)
            _chk_num(jobj["bg_max_xi"], f"{path}.bg_max_xi", reasons, lo=0.0, hi=1e-12, strict_hi=True)
            _chk_num(jobj["qball_seed_res"], f"{path}.qball_seed_res", reasons, lo=0.0, hi=1e-12, strict_hi=True)
            sts = jobj["steps"]
            if not isinstance(sts, list) or len(sts) != len(exp_c_list):
                reasons.append(f"{path}.steps count != {len(exp_c_list)}")
                return False
            step_base = {
                "c_gm",
                "converged",
                "newton_iters",
                "max_res",
                "failure_reason",
                "min_a",
                "min_e2a",
                "max_dsig_over_sb",
                "max_psi",
                "psi_z_end",
                "max_ric2",
                "max_abs_xi",
                "max_abs_raw_ein",
                "G4_M_matter",
                "delta_E_sigma_r20",
                "delta_E_sigma_r80",
                "nec_integral_5d",
                "nec_min_5d",
                "r_samples",
            }
            step_req = step_base | ({"em"} if exp_use_em else set())
            exp_rks = {"R_30", "R_60", "R_80"} if exp_nr == 24 else {"R_30", "R_60", "R_80", "R_110"}
            k_bg_ref = bg_k_map.get(bg_key)
            ok_j = True
            for si, (st, exp_c) in enumerate(zip(sts, exp_c_list)):
                sp_path = f"{path}.steps[{si}]"
                if not _chk_keys(st, step_req, set(), sp_path, reasons):
                    ok_j = False
                    continue
                _chk_close(st["c_gm"], exp_c, 1e-12, f"{sp_path}.c_gm", reasons)
                _chk_bool(st["converged"], f"{sp_path}.converged", reasons, eq=True)
                _chk_int(st["newton_iters"], f"{sp_path}.newton_iters", reasons, lo=0, hi=14)
                _chk_num(st["max_res"], f"{sp_path}.max_res", reasons, lo=0.0, hi=1e-10, strict_hi=True)
                _chk_str(st["failure_reason"], f"{sp_path}.failure_reason", reasons, eq="", nonempty=False)
                min_a_v = _chk_num(st["min_a"], f"{sp_path}.min_a", reasons, lo=-10.0, hi=10.0)
                _chk_num(st["min_e2a"], f"{sp_path}.min_e2a", reasons, lo=0.0, strict_lo=True)
                if min_a_v is not None:
                    _chk_close(st["min_e2a"], math.exp(2.0 * min_a_v), 1e-12 * max(1.0, math.exp(2.0 * min_a_v)), f"{sp_path}.min_e2a_recomp", reasons)
                for nnk in ("max_dsig_over_sb", "max_psi", "psi_z_end", "max_ric2"):
                    _chk_num(st[nnk], f"{sp_path}.{nnk}", reasons, lo=0.0)
                if is_ctrl_quality:
                    # Enforce clean PDE quality on near-critical BI controls (H-R3-1)
                    _chk_num(st["max_abs_xi"], f"{sp_path}.max_abs_xi", reasons, lo=0.0, hi=5e-3, strict_hi=True)
                    _chk_num(st["max_abs_raw_ein"], f"{sp_path}.max_abs_raw_ein", reasons, lo=0.0, hi=2e-2, strict_hi=True)
                    _chk_num(st["nec_integral_5d"], f"{sp_path}.nec_integral_5d", reasons, lo=0.0, strict_lo=True)
                    _chk_num(st["nec_min_5d"], f"{sp_path}.nec_min_5d", reasons, lo=-1e-14)
                else:
                    _chk_num(st["max_abs_xi"], f"{sp_path}.max_abs_xi", reasons, lo=0.0)
                    _chk_num(st["max_abs_raw_ein"], f"{sp_path}.max_abs_raw_ein", reasons, lo=0.0)
                    _chk_num(st["nec_integral_5d"], f"{sp_path}.nec_integral_5d", reasons)
                    _chk_num(st["nec_min_5d"], f"{sp_path}.nec_min_5d", reasons)
                _chk_num(st["G4_M_matter"], f"{sp_path}.G4_M_matter", reasons, lo=0.0, strict_lo=True)
                for fk in ("delta_E_sigma_r20", "delta_E_sigma_r80"):
                    _chk_num(st[fk], f"{sp_path}.{fk}", reasons)
                rs = st["r_samples"]
                if _chk_keys(rs, exp_rks, set(), f"{sp_path}.r_samples", reasons):
                    for rk in sorted(exp_rks):
                        rv = rs[rk]
                        if _chk_keys(rv, {"R_areal_fixed", "R_over_lAdS", "M_Kom_over_G4M_matter", "M_MS_over_G4M_matter", "gamma_inv"}, set(), f"{sp_path}.r.{rk}", reasons):
                            r_fix = float(rk.split("_")[1])
                            _chk_close(rv["R_areal_fixed"], r_fix, 1e-12, f"{sp_path}.r.{rk}.R_areal_fixed", reasons)
                            r_ol = _chk_num(rv["R_over_lAdS"], f"{sp_path}.r.{rk}.R_over_lAdS", reasons, lo=0.0, strict_lo=True)
                            if r_ol is not None and k_bg_ref is not None:
                                _chk_close(r_ol, r_fix * k_bg_ref, 1e-10 * max(1.0, r_fix * k_bg_ref), f"{sp_path}.r.{rk}.R_over_lAdS_recomp", reasons)
                            mk_v = _chk_num(rv["M_Kom_over_G4M_matter"], f"{sp_path}.r.{rk}.M_Kom_over_G4M_matter", reasons, lo=(0.0 if is_ctrl_quality else None), strict_lo=is_ctrl_quality)
                            mm_v = _chk_num(rv["M_MS_over_G4M_matter"], f"{sp_path}.r.{rk}.M_MS_over_G4M_matter", reasons, lo=(0.0 if is_ctrl_quality else None), strict_lo=is_ctrl_quality)
                            gm_v = _chk_num(rv["gamma_inv"], f"{sp_path}.r.{rk}.gamma_inv", reasons)
                            if mk_v is not None and mm_v is not None and gm_v is not None and mk_v > 0.0:
                                _chk_close(gm_v, mm_v / mk_v, 0.05 * max(1.0, abs(mm_v / mk_v)), f"{sp_path}.r.{rk}.gamma_vs_ratio", reasons)
                if exp_use_em:
                    ems = st["em"]
                    em_req = {
                        "Q_tot",
                        "I_gam",
                        "max_E_over_b",
                        "max_E_over_b_core",
                        "z_at_max_E_over_b",
                        "z4_at_max_E_over_b",
                        "coulomb_4d_ratio_R30",
                        "coulomb_4d_ratio_R60",
                        "coulomb_4d_ratio_R80",
                        "em_aniso_local_R30",
                        "em_aniso_local_R80",
                        "em_aniso_sphere_R30",
                        "em_aniso_sphere_R80",
                        "em_aniso_all_positive_in_window",
                        "em_aniso_local_decay_slope",
                        "em_aniso_sphere_decay_slope",
                    }
                    if _chk_keys(ems, em_req, set(), f"{sp_path}.em", reasons):
                        for pk in ("Q_tot", "I_gam", "em_aniso_local_R30", "em_aniso_local_R80", "em_aniso_sphere_R30", "em_aniso_sphere_R80"):
                            _chk_num(ems[pk], f"{sp_path}.em.{pk}", reasons, lo=0.0, strict_lo=True)
                        eb_g = _chk_num(ems["max_E_over_b"], f"{sp_path}.em.max_E_over_b", reasons, lo=0.0, hi=1.0, strict_hi=True)
                        eb_c = _chk_num(ems["max_E_over_b_core"], f"{sp_path}.em.max_E_over_b_core", reasons, lo=0.0, hi=1.0, strict_hi=True)
                        if eb_g is not None and eb_c is not None and eb_c > eb_g + 1e-12:
                            reasons.append(f"{sp_path}.em.max_E_over_b_core > max_E_over_b")
                        _chk_num(ems["z_at_max_E_over_b"], f"{sp_path}.em.z_at_max_E_over_b", reasons, lo=0.0)
                        _chk_num(ems["z4_at_max_E_over_b"], f"{sp_path}.em.z4_at_max_E_over_b", reasons, lo=0.0, hi=1.0 + 1e-12)
                        for ck in ("coulomb_4d_ratio_R30", "coulomb_4d_ratio_R60", "coulomb_4d_ratio_R80", "em_aniso_local_decay_slope", "em_aniso_sphere_decay_slope"):
                            _chk_num(ems[ck], f"{sp_path}.em.{ck}", reasons)
                        _chk_bool(ems["em_aniso_all_positive_in_window"], f"{sp_path}.em.em_aniso_all_positive_in_window", reasons)
                        if _is_real_num(ems["em_aniso_local_decay_slope"]) and _is_real_num(ems["em_aniso_sphere_decay_slope"]):
                            _chk_close(float(ems["em_aniso_sphere_decay_slope"]) - float(ems["em_aniso_local_decay_slope"]), 2.0, 1e-8, f"{sp_path}.em.aniso_slope_diff_2", reasons)
                        # Enforce exact Phi(R) = 4 pi R^2 J(R) identity (C-R2-2)
                        for r_val, lk, sk_p in ((30.0, "em_aniso_local_R30", "em_aniso_sphere_R30"), (80.0, "em_aniso_local_R80", "em_aniso_sphere_R80")):
                            if _is_real_num(ems[lk]) and float(ems[lk]) > 0.0:
                                exp_sph = 4.0 * math.pi * (r_val**2) * float(ems[lk])
                                _chk_close(ems[sk_p], exp_sph, 1e-11 * max(1.0, abs(exp_sph)), f"{sp_path}.em.{sk_p}_identity", reasons)
            return ok_j

        nconv = nl["neutral_convergence_3grid"]
        nconv_ok = _chk_keys(
            nconv,
            {"grid_24x24", "grid_48x48", "xi_reduction_24_to_48", "raw_reduction_24_to_48", "xi_monotonic", "raw_monotonic", "strong_c020_refinement", "strong_c028_refinement"},
            set(),
            "P51B.nl.neutral_convergence_3grid",
            reasons,
        )
        cconv = nl["charged_convergence_3grid"]
        cconv_ok = _chk_keys(
            cconv,
            {"grid_24x24", "grid_48x48", "c0p02_refinement", "c0p12_refinement"},
            set(),
            "P51B.nl.charged_convergence_3grid",
            reasons,
        )

        j24 = nconv.get("grid_24x24") if isinstance(nconv, dict) else None
        j32 = nl["neutral_strong_field_32x32"]
        j48 = nconv.get("grid_48x48") if isinstance(nconv, dict) else None
        jbi24 = cconv.get("grid_24x24") if isinstance(cconv, dict) else None
        jbi = nl["charged_weyl_bi_32x32"]
        jbi48 = cconv.get("grid_48x48") if isinstance(cconv, dict) else None
        jbi_reg = nl["charged_weyl_bi_regcheck_32x32"]
        jctrl = nl["control_near_critical_bi_32x32"]
        jctrl_reg = nl["control_near_critical_bi_regcheck_32x32"]

        ok_24 = _check_converged_job(j24, "conv_24x24", 24, [0.005], False, 0.0, 0.50, 1e-8, "P51B.nl.j24", "bg_minimal_eh")
        ok_32 = _check_converged_job(j32, "neutral_strong_32x32", 32, [0.005, 0.08, 0.20, 0.28], False, 0.0, 0.50, 1e-8, "P51B.nl.j32", "bg_minimal_eh")
        ok_48 = _check_converged_job(j48, "conv_and_strong_48x48", 48, [0.005, 0.08, 0.20, 0.28], False, 0.0, 0.50, 1e-8, "P51B.nl.j48", "bg_minimal_eh")
        ok_bi24 = _check_converged_job(jbi24, "charged_weyl_bi_24x24", 24, [0.02, 0.12], True, 0.30, 0.50, 1e-8, "P51B.nl.jbi24", "bg_weyl_f0p30")
        ok_bi32 = _check_converged_job(jbi, "charged_weyl_bi_32x32", 32, [0.02, 0.12], True, 0.30, 0.50, 1e-8, "P51B.nl.jbi32", "bg_weyl_f0p30")
        ok_bi48 = _check_converged_job(jbi48, "charged_weyl_bi_48x48", 48, [0.02, 0.12], True, 0.30, 0.50, 1e-8, "P51B.nl.jbi48", "bg_weyl_f0p30")
        ok_bireg = _check_converged_job(jbi_reg, "charged_weyl_bi_regcheck_32x32", 32, [0.02, 0.12], True, 0.30, 0.50, 1e-9, "P51B.nl.jbi_reg", "bg_weyl_f0p30")
        # ALL 3 steps of BOTH eps=1e-8 and eps=1e-9 near-critical BI controls MUST converge with clean PDE residuals (H-R3-1, M-R3-2)
        ok_ctrl = _check_converged_job(jctrl, "control_near_critical_bi_32x32", 32, [0.02, 0.07, 0.12], True, 0.30, 0.068, 1e-8, "P51B.nl.jctrl", "bg_weyl_f0p30", is_ctrl_quality=True)
        ok_ctrl_reg = _check_converged_job(jctrl_reg, "control_near_critical_bi_regcheck_32x32", 32, [0.02, 0.07, 0.12], True, 0.30, 0.068, 1e-9, "P51B.nl.jctrl_reg", "bg_weyl_f0p30", is_ctrl_quality=True)

        if ok_bi32 and "bg_weyl_f0p30" in bg_k_map and not reasons:
            exp_log_c = 1e-8 / (bg_k_map["bg_weyl_f0p30"] * float(jbi["steps"][0]["em"]["I_gam"]))
            _chk_close(nl["ads5_log_running_coeff_eps_over_k_igam"], exp_log_c, 1e-12 * max(1.0, abs(exp_log_c)), "P51B.nl.ads5_log_running_recomp", reasons)

        # Recompute ALL neutral & charged convergence summaries directly from raw steps
        if nconv_ok and ok_24 and ok_32 and ok_48 and not reasons:
            xi24, xi32, xi48 = j24["steps"][0]["max_abs_xi"], j32["steps"][0]["max_abs_xi"], j48["steps"][0]["max_abs_xi"]
            r24, r32, r48 = j24["steps"][0]["max_abs_raw_ein"], j32["steps"][0]["max_abs_raw_ein"], j48["steps"][0]["max_abs_raw_ein"]
            _chk_close(nconv["xi_reduction_24_to_48"], xi24 / max(xi48, 1e-30), 1e-9, "P51B.nl.nconv.xi_red", reasons)
            _chk_close(nconv["raw_reduction_24_to_48"], r24 / max(r48, 1e-30), 1e-9, "P51B.nl.nconv.raw_red", reasons)
            _chk_bool(nconv["xi_monotonic"], "P51B.nl.nconv.xi_mono", reasons, eq=bool(xi24 > xi32 > xi48))
            _chk_bool(nconv["raw_monotonic"], "P51B.nl.nconv.raw_mono", reasons, eq=bool(r24 > r32 > r48))
            s_ref_keys = {
                "c_gm",
                "xi_32x32",
                "xi_48x48",
                "xi_reduction_32_to_48",
                "raw_32x32",
                "raw_48x48",
                "raw_reduction_32_to_48",
                "gamma_R80_32x32",
                "gamma_R80_48x48",
                "gamma_R80_diff",
            }
            for s_key, st_idx, exp_c in (("strong_c020_refinement", 2, 0.20), ("strong_c028_refinement", 3, 0.28)):
                sr = nconv[s_key]
                if _chk_keys(sr, s_ref_keys, set(), f"P51B.nl.nconv.{s_key}", reasons):
                    s32, s48 = j32["steps"][st_idx], j48["steps"][st_idx]
                    _chk_close(sr["c_gm"], exp_c, 1e-12, f"P51B.nl.nconv.{s_key}.c_gm", reasons)
                    _chk_close(sr["xi_32x32"], s32["max_abs_xi"], 1e-12, f"P51B.nl.nconv.{s_key}.xi32", reasons)
                    _chk_close(sr["xi_48x48"], s48["max_abs_xi"], 1e-12, f"P51B.nl.nconv.{s_key}.xi48", reasons)
                    _chk_close(sr["xi_reduction_32_to_48"], s32["max_abs_xi"] / max(s48["max_abs_xi"], 1e-30), 1e-9, f"P51B.nl.nconv.{s_key}.xi_red", reasons)
                    _chk_close(sr["raw_32x32"], s32["max_abs_raw_ein"], 1e-12, f"P51B.nl.nconv.{s_key}.raw32", reasons)
                    _chk_close(sr["raw_48x48"], s48["max_abs_raw_ein"], 1e-12, f"P51B.nl.nconv.{s_key}.raw48", reasons)
                    _chk_close(sr["raw_reduction_32_to_48"], s32["max_abs_raw_ein"] / max(s48["max_abs_raw_ein"], 1e-30), 1e-9, f"P51B.nl.nconv.{s_key}.raw_red", reasons)
                    _chk_close(sr["gamma_R80_32x32"], s32["r_samples"]["R_80"]["gamma_inv"], 1e-12, f"P51B.nl.nconv.{s_key}.g32", reasons)
                    _chk_close(sr["gamma_R80_48x48"], s48["r_samples"]["R_80"]["gamma_inv"], 1e-12, f"P51B.nl.nconv.{s_key}.g48", reasons)
                    _chk_close(sr["gamma_R80_diff"], abs(s32["r_samples"]["R_80"]["gamma_inv"] - s48["r_samples"]["R_80"]["gamma_inv"]), 1e-12, f"P51B.nl.nconv.{s_key}.dg", reasons)

        if cconv_ok and ok_bi24 and ok_bi32 and ok_bi48 and not reasons:
            c_ref_keys = {
                "c_gm",
                "xi_reduction_24_to_48",
                "raw_reduction_24_to_48",
                "xi_monotonic",
                "raw_monotonic",
                "gamma_R80_32_to_48_diff",
                "coulomb_R80_32_to_48_diff",
            }
            for c_key, st_idx, exp_c in (("c0p02_refinement", 0, 0.02), ("c0p12_refinement", 1, 0.12)):
                cr = cconv[c_key]
                if _chk_keys(cr, c_ref_keys, set(), f"P51B.nl.cconv.{c_key}", reasons):
                    s24, s32, s48 = jbi24["steps"][st_idx], jbi["steps"][st_idx], jbi48["steps"][st_idx]
                    _chk_close(cr["c_gm"], exp_c, 1e-12, f"P51B.nl.cconv.{c_key}.c_gm", reasons)
                    _chk_close(cr["xi_reduction_24_to_48"], s24["max_abs_xi"] / max(s48["max_abs_xi"], 1e-30), 1e-9, f"P51B.nl.cconv.{c_key}.xi_red", reasons)
                    _chk_close(cr["raw_reduction_24_to_48"], s24["max_abs_raw_ein"] / max(s48["max_abs_raw_ein"], 1e-30), 1e-9, f"P51B.nl.cconv.{c_key}.raw_red", reasons)
                    _chk_bool(cr["xi_monotonic"], f"P51B.nl.cconv.{c_key}.xi_mono", reasons, eq=bool(s24["max_abs_xi"] > s32["max_abs_xi"] > s48["max_abs_xi"]))
                    _chk_bool(cr["raw_monotonic"], f"P51B.nl.cconv.{c_key}.raw_mono", reasons, eq=bool(s24["max_abs_raw_ein"] > s32["max_abs_raw_ein"] > s48["max_abs_raw_ein"]))
                    _chk_close(cr["gamma_R80_32_to_48_diff"], abs(s32["r_samples"]["R_80"]["gamma_inv"] - s48["r_samples"]["R_80"]["gamma_inv"]), 1e-12, f"P51B.nl.cconv.{c_key}.dg", reasons)
                    _chk_close(cr["coulomb_R80_32_to_48_diff"], abs(s32["em"]["coulomb_4d_ratio_R80"] - s48["em"]["coulomb_4d_ratio_R80"]), 1e-12, f"P51B.nl.cconv.{c_key}.dc", reasons)

        def _check_regcheck_summary(
            rc_obj: Any,
            j_base: Any,
            j_alt: Any,
            ok_pair: bool,
            idx_map: tuple[tuple[int, str], ...],
            rc_path: str,
        ) -> None:
            rc_req = {"eps_em_reg_base", "eps_em_reg_alt"}
            for _, pfx in idx_map:
                rc_req |= {
                    f"{pfx}_alt_converged",
                    f"{pfx}_coulomb_R80_diff",
                    f"{pfx}_gamma_R80_diff",
                    f"{pfx}_max_E_over_b_core_diff",
                    f"{pfx}_max_E_over_b_global_diff",
                }
            if _chk_keys(rc_obj, rc_req, set(), rc_path, reasons) and ok_pair and not reasons:
                eb_b = _chk_num(rc_obj["eps_em_reg_base"], f"{rc_path}.eps_base", reasons, lo=0.0, strict_lo=True)
                eb_a = _chk_num(rc_obj["eps_em_reg_alt"], f"{rc_path}.eps_alt", reasons, lo=0.0, strict_lo=True)
                if eb_b is not None and eb_a is not None:
                    _chk_close(eb_b, float(j_base["eps_em_reg"]), 1e-15, f"{rc_path}.eps_base", reasons)
                    _chk_close(eb_a, float(j_alt["eps_em_reg"]), 1e-15, f"{rc_path}.eps_alt", reasons)
                    if abs(eb_b - eb_a) <= 1e-12:
                        reasons.append(f"{rc_path}.eps_em_reg_base must differ from eps_em_reg_alt")
                for idx_c, pfx in idx_map:
                    _chk_bool(rc_obj[f"{pfx}_alt_converged"], f"{rc_path}.{pfx}_conv", reasons, eq=True)
                    s_base, s_alt = j_base["steps"][idx_c], j_alt["steps"][idx_c]
                    _chk_close(rc_obj[f"{pfx}_coulomb_R80_diff"], abs(s_base["em"]["coulomb_4d_ratio_R80"] - s_alt["em"]["coulomb_4d_ratio_R80"]), 1e-12, f"{rc_path}.{pfx}_dc", reasons)
                    _chk_close(rc_obj[f"{pfx}_gamma_R80_diff"], abs(s_base["r_samples"]["R_80"]["gamma_inv"] - s_alt["r_samples"]["R_80"]["gamma_inv"]), 1e-12, f"{rc_path}.{pfx}_dg", reasons)
                    _chk_close(rc_obj[f"{pfx}_max_E_over_b_core_diff"], abs(s_base["em"]["max_E_over_b_core"] - s_alt["em"]["max_E_over_b_core"]), 1e-12, f"{rc_path}.{pfx}_debc", reasons)
                    _chk_close(rc_obj[f"{pfx}_max_E_over_b_global_diff"], abs(s_base["em"]["max_E_over_b"] - s_alt["em"]["max_E_over_b"]), 1e-12, f"{rc_path}.{pfx}_debg", reasons)

        _check_regcheck_summary(nl["charged_bi_regcheck_summary"], jbi, jbi_reg, ok_bi32 and ok_bireg, ((0, "c0p02"), (1, "c0p12")), "P51B.nl.regcheck_summary")
        _check_regcheck_summary(nl["control_bi_regcheck_summary"], jctrl, jctrl_reg, ok_ctrl and ok_ctrl_reg, ((0, "c0p02"), (1, "c0p07"), (2, "c0p12")), "P51B.nl.ctrl_regcheck_summary")
        if ok_bi32 and ok_ctrl and not reasons:
            if float(jctrl["b_bi"]) >= float(jbi["b_bi"]):
                reasons.append("control_near_critical_bi_32x32.b_bi must be strictly below charged_weyl_bi_32x32.b_bi")

    # 2g. Raw-FD constant-physical-radius throat quadrature & compact-body NEC cross-check (C-R3-1, H-R3-1, M-R3-5)
    th = p51b.get("throat_vs_compact_body_nec")
    th_req = {
        "throat_stage_a",
        "throat_arch2_h8",
        "compact_body_neutral_nec_int",
        "compact_body_neutral_nec_min",
        "compact_body_neutral_48_nec_int",
        "compact_body_neutral_48_nec_min",
        "compact_body_charged_nec_int",
        "compact_body_charged_nec_min",
        "compact_body_charged_48_nec_int",
        "compact_body_charged_48_nec_min",
    }
    if _chk_keys(th, th_req, set(), "P51B.throat_vs_compact_body_nec", reasons):
        tr_req = {
            "slab_name",
            "throat_ansatz",
            "exterior_regularity_qualification",
            "r_phys_throat",
            "max_abs_angular_curvature",
            "angular_curvature_vs_inv_rp2_err",
            "gn_kk_fd_center",
            "gn_kk_fd_edge",
            "flare_out_lhs_fd_integral",
            "t6_flare_out_pred_2Itot",
            "required_5d_nec_integral",
            "identity_rel_err",
            "violates_5d_nec",
        }
        for tk, sk_sl in (("throat_stage_a", "stage_a"), ("throat_arch2_h8", "arch2_h8")):
            tr = th[tk]
            if _chk_keys(tr, tr_req, set(), f"P51B.throat.{tk}", reasons):
                _chk_str(tr["slab_name"], f"P51B.throat.{tk}.slab_name", reasons)
                _chk_str(tr["throat_ansatz"], f"P51B.throat.{tk}.throat_ansatz", reasons)
                _chk_str(tr["exterior_regularity_qualification"], f"P51B.throat.{tk}.ext_qual", reasons)
                # Guard r_phys_throat away from underflow before 1/rp^2 (M-R3-5)
                rp_v = _chk_num(tr["r_phys_throat"], f"P51B.throat.{tk}.rp", reasons, lo=1e-6, hi=1e6)
                ka_v = _chk_num(tr["max_abs_angular_curvature"], f"P51B.throat.{tk}.max_k_ang", reasons, lo=0.0, strict_lo=True)
                ka_err = _chk_num(tr["angular_curvature_vs_inv_rp2_err"], f"P51B.throat.{tk}.k_ang_err", reasons, lo=0.0, hi=1e-10, strict_hi=True)
                if rp_v is not None and ka_v is not None and ka_err is not None:
                    inv_rp2 = 1.0 / (rp_v * rp_v)
                    _chk_close(ka_v, inv_rp2, max(1e-10, ka_err + 1e-12), f"P51B.throat.{tk}.k_ang_val", reasons)
                _chk_num(tr["gn_kk_fd_center"], f"P51B.throat.{tk}.gn_kk_fd_center", reasons)
                _chk_num(tr["gn_kk_fd_edge"], f"P51B.throat.{tk}.gn_kk_fd_edge", reasons)
                fl_v = _chk_num(tr["flare_out_lhs_fd_integral"], f"P51B.throat.{tk}.flare_out_lhs_fd_integral", reasons)
                pr_v = _chk_num(tr["t6_flare_out_pred_2Itot"], f"P51B.throat.{tk}.t6_flare_out_pred_2Itot", reasons, lo=0.0, strict_lo=True)
                rq_v = _chk_num(tr["required_5d_nec_integral"], f"P51B.throat.{tk}.required_5d_nec_integral", reasons)
                ie_v = _chk_num(tr["identity_rel_err"], f"P51B.throat.{tk}.id_err", reasons, lo=0.0, hi=1e-7, strict_hi=True)
                if rq_v is not None:
                    _chk_bool(tr["violates_5d_nec"], f"P51B.throat.{tk}.violates", reasons, eq=bool(rq_v < 0.0))
                # Reconstruct BOTH defining throat equations from flare_out_lhs_fd_integral (C-R3-1)
                if fl_v is not None and pr_v is not None and ie_v is not None:
                    re_ie = abs(fl_v - pr_v) / max(abs(pr_v), 1e-30)
                    _chk_close(ie_v, re_ie, 1e-10, f"P51B.throat.{tk}.id_err_recomp", reasons)
                if isinstance(slabs, dict) and isinstance(slabs.get(sk_sl), dict):
                    sl_th = slabs[sk_sl]
                    if _is_real_num(sl_th.get("i_tot")):
                        _chk_close(tr["t6_flare_out_pred_2Itot"], 2.0 * float(sl_th["i_tot"]), 1e-9 * max(1.0, abs(2.0 * float(sl_th["i_tot"]))), f"P51B.throat.{tk}.pred_2Itot", reasons)
                    if fl_v is not None and rq_v is not None and _is_real_num(sl_th.get("kap5")) and float(sl_th["kap5"]) > 0.0:
                        re_nec = -fl_v / (3.0 * float(sl_th["kap5"]))
                        _chk_close(rq_v, re_nec, 1e-10 * max(1.0, abs(re_nec)), f"P51B.throat.{tk}.nec_def_recomp", reasons)
        if not reasons:
            j32_n = nl["neutral_strong_field_32x32"]["steps"][-1]
            j48_n = nl["neutral_convergence_3grid"]["grid_48x48"]["steps"][-1]
            jbi_n = nl["charged_weyl_bi_32x32"]["steps"][-1]
            jbi48_n = nl["charged_convergence_3grid"]["grid_48x48"]["steps"][-1]
            for k_th, v_ref in (
                ("compact_body_neutral_nec_int", j32_n["nec_integral_5d"]),
                ("compact_body_neutral_nec_min", j32_n["nec_min_5d"]),
                ("compact_body_neutral_48_nec_int", j48_n["nec_integral_5d"]),
                ("compact_body_neutral_48_nec_min", j48_n["nec_min_5d"]),
                ("compact_body_charged_nec_int", jbi_n["nec_integral_5d"]),
                ("compact_body_charged_nec_min", jbi_n["nec_min_5d"]),
                ("compact_body_charged_48_nec_int", jbi48_n["nec_integral_5d"]),
                ("compact_body_charged_48_nec_min", jbi48_n["nec_min_5d"]),
            ):
                _chk_close(th[k_th], float(v_ref), 1e-12, f"P51B.throat.{k_th}", reasons)

    return {"evidence_valid": len(reasons) == 0, "reasons": reasons}


def validate_payload_envelope(payload: Any, check_live_script: bool = False) -> dict[str, Any]:
    """Separate outer-envelope, provenance, digest, and type-strict P51C consistency validator (C-R3-1, M-R3-5)."""
    reasons: list[str] = []
    if not isinstance(payload, dict):
        return {"envelope_valid": False, "reasons": ["payload is not a dict"], "p51c_live": None, "run_valid_live": False}
    top_req = {"schema_version", "run_valid", "script_sha256", "provenance", "modules", "payload_sha256"}
    _chk_keys(payload, top_req, {"runtime_s"}, "payload", reasons)
    if "runtime_s" in payload:
        _chk_num(payload["runtime_s"], "payload.runtime_s", reasons, lo=0.0)
    _chk_str(payload.get("schema_version"), "payload.schema_version", reasons, eq=SCHEMA_VERSION)
    _chk_bool(payload.get("run_valid"), "payload.run_valid", reasons)
    hex64_re = re.compile(r"^[0-9a-f]{64}$")
    s_sha = _chk_str(payload.get("script_sha256"), "payload.script_sha256", reasons)
    if s_sha is not None and not hex64_re.match(s_sha):
        reasons.append("payload.script_sha256 is not a 64-char lowercase hex digest")
    if check_live_script and s_sha is not None:
        live_sha = _sha256_bytes(pathlib.Path(__file__).read_bytes())
        if s_sha != live_sha:
            reasons.append(f"payload.script_sha256={s_sha} mismatches live script {live_sha}")
    p_sha = _chk_str(payload.get("payload_sha256"), "payload.payload_sha256", reasons)
    if p_sha is not None and not hex64_re.match(p_sha):
        reasons.append("payload.payload_sha256 is not a 64-char lowercase hex digest")

    prov = payload.get("provenance")
    prov_req = {
        "python_version",
        "python_warnoptions",
        "numpy_version",
        "scipy_version",
        "sympy_version",
        "mpmath_version",
        "stage_c_reference_path",
        "stage_c_file_sha256",
        "stage_c_payload_sha256",
    }
    if _chk_keys(prov, prov_req, set(), "payload.provenance", reasons):
        for sk_p in ("python_version", "numpy_version", "scipy_version", "sympy_version", "mpmath_version", "stage_c_reference_path"):
            _chk_str(prov[sk_p], f"payload.provenance.{sk_p}", reasons)
        wo = prov["python_warnoptions"]
        if not isinstance(wo, list) or not all(isinstance(x, str) for x in wo):
            reasons.append("payload.provenance.python_warnoptions is not a list[str]")
        _chk_str(prov["stage_c_file_sha256"], "payload.provenance.stage_c_file_sha256", reasons, eq=EXPECTED_STAGE_C_FILE_SHA256)
        _chk_str(prov["stage_c_payload_sha256"], "payload.provenance.stage_c_payload_sha256", reasons, eq=EXPECTED_STAGE_C_PAYLOAD_SHA256)

    mods = payload.get("modules")
    if not _chk_keys(mods, {"P51A", "P51B", "P51C"}, set(), "payload.modules", reasons):
        return {"envelope_valid": False, "reasons": reasons, "p51c_live": None, "run_valid_live": False}

    p51a = mods["P51A"]
    p51b = mods["P51B"]
    p51c_cached = mods["P51C"]
    p51c_live = derive_p51c_matrix(p51a, p51b)
    integrity = p51c_live["evidence_integrity"]
    run_valid_live = bool(
        integrity["evidence_valid"] is True
        and p51c_live["viable_passed"] is True
        and p51c_live["controls_all_killed"] is True
        and p51c_live["each_gate_falsified"] is True
    )
    reasons.extend(integrity["reasons"])
    if not _strict_deep_equal(p51c_cached, p51c_live):
        reasons.append("cached P51C mismatches freshly recomputed derive_p51c_matrix (or contains type mismatch)")
    if type(payload.get("run_valid")) is not bool or payload.get("run_valid") is not run_valid_live:
        reasons.append("cached run_valid mismatches freshly recomputed verdict")
    if not reasons:
        core_re = {k: payload[k] for k in ("schema_version", "run_valid", "script_sha256", "provenance", "modules")}
        try:
            recomp_sha = _sha256_bytes(_canonical_json_bytes(core_re))
        except (TypeError, ValueError) as exc:
            reasons.append(f"canonical JSON serialization failed: {exc}")
        else:
            if p_sha != recomp_sha:
                reasons.append(f"payload_sha256={p_sha} mismatches recomputed {recomp_sha}")
    return {
        "envelope_valid": len(reasons) == 0,
        "reasons": reasons,
        "p51c_live": p51c_live,
        "run_valid_live": bool(run_valid_live and len(reasons) == 0),
    }


def derive_p51c_matrix(p51a: Any, p51b: Any) -> dict[str, Any]:
    """Derives the honest 10-row 6-gate verdict matrix (4 preparation-separated viable rows +
    6 independently solved must-fail controls). Unevaluated gates are explicitly None (C2, C3).
    Enforces physical admissibility across every resolution used as supporting evidence (H-R3-1).
    Any integrity failure yields INVALID_EVIDENCE for every row and never PASS or KILLED_AS_EXPECTED.
    """
    integrity = validate_evidence_integrity(p51a, p51b)
    row_specs = [
        ("Viable_Phys_StageA_LinearAndEM", "viable"),
        ("Viable_Phys_Arch2_H8_LinearAndEM", "viable"),
        ("Viable_NL_StageA_MinimalEH_QBall", "viable"),
        ("Viable_NL_StageA_Weyl_ChargedBI_QBall", "viable"),
        ("Kill_G1_Unwarped_Flat5D", "must_fail"),
        ("Kill_G2_FrozenSlab_NoBending", "must_fail"),
        ("Kill_G3_Unconfined_EM_Z4_1", "must_fail"),
        ("Kill_G4_UniformB0_StressObstruction", "must_fail"),
        ("Kill_G5_5D_Throat_NEC_Violation", "must_fail"),
        ("Kill_G6_NearCritical_BI_Ceiling", "must_fail"),
    ]
    if not integrity["evidence_valid"]:
        invalid_rows = []
        for name, role in row_specs:
            rdict: dict[str, Any] = {"candidate": name, "role": role, "verdict": "INVALID_EVIDENCE"}
            for gk in GATE_KEYS:
                rdict[gk] = None
            invalid_rows.append(rdict)
        return {
            "evidence_integrity": integrity,
            "rows": invalid_rows,
            "viable_passed": False,
            "controls_all_killed": False,
            "each_gate_falsified": False,
        }

    gt_sa = p51b["multidecade_gt"]["stage_a_physical"]
    gt_a2 = p51b["multidecade_gt"]["arch2_h8_physical"]
    gt_un = p51b["multidecade_gt"]["control_unwarped_flat5d"]
    em_sa = p51b["confined_em_2d"]["stage_a_physical"]
    em_a2 = p51b["confined_em_2d"]["arch2_h8_physical"]
    em_c = p51b["confined_em_2d"]["control_unconfined_Z4_1"]
    nl = p51b["nonlinear_2d_conformal"]
    nconv = nl["neutral_convergence_3grid"]
    cconv = nl["charged_convergence_3grid"]
    sref20 = nconv["strong_c020_refinement"]
    sref28 = nconv["strong_c028_refinement"]
    j24 = nconv["grid_24x24"]
    j32 = nl["neutral_strong_field_32x32"]
    j48 = nconv["grid_48x48"]
    jbi24 = cconv["grid_24x24"]
    jbi = nl["charged_weyl_bi_32x32"]
    jbi48 = cconv["grid_48x48"]
    jbi_reg = nl["charged_weyl_bi_regcheck_32x32"]
    rc = nl["charged_bi_regcheck_summary"]
    jctrl = nl["control_near_critical_bi_32x32"]
    jctrl_reg = nl["control_near_critical_bi_regcheck_32x32"]
    th = p51b["throat_vs_compact_body_nec"]

    def _all_masses_pos(jobs_seq: tuple[dict[str, Any], ...]) -> bool:
        return all(
            rv["M_Kom_over_G4M_matter"] > 0.0 and rv["M_MS_over_G4M_matter"] > 0.0
            for jb in jobs_seq
            for st in jb["steps"]
            for rv in st["r_samples"].values()
        )

    def _all_nec_pos(jobs_seq: tuple[dict[str, Any], ...]) -> bool:
        return all(
            st["nec_integral_5d"] > 0.0 and st["nec_min_5d"] >= -1e-14
            for jb in jobs_seq
            for st in jb["steps"]
        )

    # 1. Viable_Phys_StageA_LinearAndEM (Physical Stage-A linear Closures A&B + Stage-A 2D EM; G5/G6 unevaluated)
    sa_r30 = gt_sa["real_space"]["r_30.0000_lAdS"]
    sa_r005 = gt_sa["real_space"]["r_0.0050_lAdS"]
    sa_fr = gt_sa["filon_refinement"]
    v_sa_g1 = bool(
        abs(gt_sa["g4_ir_ratio_weak_consistent"] - 1.0) < 1e-9
        and abs(gt_sa["g4_ir_ratio"] - 1.0) < 1e-4
        and abs(sa_r30["gamma_ppn"] - 1.0) < 1e-3
        and abs(sa_r30["closureA_gamma_ppn"] - 1.0) < 1e-3
        and abs(sa_fr["r30_gt_cPhi_fine"] - (2.0 / 3.0)) < 0.025
        and abs(sa_fr["r30_gt_cPsi_fine"] - (1.0 / 3.0)) < 0.015
        and abs(sa_fr["r30_gt_cPhi_fine"] / sa_fr["r30_gt_cPsi_fine"] - 2.0) < 1e-3
        and abs(sa_fr["r30_gt_cPhi_closureA_fine"] - (2.0 / 3.0)) < 0.025
        and abs(sa_fr["r30_gt_cPsi_closureA_fine"] - (1.0 / 3.0)) < 0.015
        and abs(sa_fr["r30_gt_cPhi_closureA_fine"] / sa_fr["r30_gt_cPsi_closureA_fine"] - 2.0) < 1e-3
        and 0.48 < sa_r005["gamma_ppn"] < 0.55
    )
    v_sa_g2 = bool(gt_sa["brane_bending_max_at_0p5kAds"] > 1e-3 and sa_r30["closure_AB_gamma_diff"] < 1e-5)
    v_sa_g3 = bool(
        abs(em_sa["coulomb_slope"] - 1.0) < 0.02
        and abs(em_sa["coulomb_4d_ratio_at_probe"] - 1.0) < 0.03
        and abs(em_sa["dipole_psiM_slope"] - 1.0) < 0.02
        and abs(em_sa["dipole_4d_ratio_at_probe"] - 1.0) < 0.03
        and abs(em_sa["dipole_B2_stress_slope"] - 6.0) < 0.05
    )
    v_sa_g4 = bool(
        em_sa["dipole_eq_aniso_at_probe"] < 0.0
        and em_sa["dipole_eq_aniso_all_negative"] is True
        and em_sa["dipole_s2_avg_aniso_at_probe"] > 0.0
        and em_sa["dipole_s2_avg_aniso_all_positive"] is True
        and em_sa["dipole_s2_avg_aniso_slope"] < -5.5
        and em_sa["dipole_s2_int_aniso_slope"] < -3.5
    )

    # 2. Viable_Phys_Arch2_H8_LinearAndEM (Physical Arch2 H=8 linear Closures A&B 5 decades + Arch2 2D EM; G5/G6 unevaluated)
    a2_r30 = gt_a2["real_space"]["r_30.0000_lAdS"]
    a2_r0366 = gt_a2["real_space"]["r_0.0366_lAdS"]
    a2_fr = gt_a2["filon_refinement"]
    dec5 = gt_a2["arch2_5decade_crossover"]
    v_a2_g1 = bool(
        abs(gt_a2["g4_ir_ratio_weak_consistent"] - 1.0) < 1e-9
        and abs(gt_a2["g4_ir_ratio"] - 1.0) < 1e-4
        and abs(a2_r30["gamma_ppn"] - 1.0) < 1e-3
        and abs(a2_r30["closureA_gamma_ppn"] - 1.0) < 1e-3
        and abs(a2_fr["r30_gt_cPhi_fine"] - (2.0 / 3.0)) < 0.025
        and abs(a2_fr["r30_gt_cPsi_fine"] - (1.0 / 3.0)) < 0.015
        and abs(a2_fr["r30_gt_cPhi_fine"] / a2_fr["r30_gt_cPsi_fine"] - 2.0) < 1e-3
        and abs(a2_fr["r30_gt_cPhi_closureA_fine"] - (2.0 / 3.0)) < 0.025
        and abs(a2_fr["r30_gt_cPsi_closureA_fine"] - (1.0 / 3.0)) < 0.015
        and abs(a2_fr["r30_gt_cPhi_closureA_fine"] / a2_fr["r30_gt_cPsi_closureA_fine"] - 2.0) < 1e-3
        and 0.48 < a2_r0366["gamma_ppn"] < 0.56
        and abs(dec5["300000_500000"]["force_power_closureB"] - 2.0) < 0.01
        and abs(dec5["300000_500000"]["gamma_ppn_center_closureB"] - 1.0) < 1e-3
    )
    v_a2_g2 = bool(
        gt_a2["brane_bending_max_at_0p5kAds"] > 1e-3
        and dec5["30000_50000"]["closure_AB_gamma_diff"] < 1e-4
        and dec5["300000_500000"]["closure_AB_gamma_diff"] < 1e-5
    )
    v_a2_g3 = bool(
        abs(em_a2["coulomb_slope"] - 1.0) < 0.02
        and abs(em_a2["coulomb_4d_ratio_at_probe"] - 1.0) < 0.03
        and abs(em_a2["dipole_psiM_slope"] - 1.0) < 0.02
        and abs(em_a2["dipole_4d_ratio_at_probe"] - 1.0) < 0.03
        and abs(em_a2["dipole_B2_stress_slope"] - 6.0) < 0.05
    )
    v_a2_g4 = bool(
        em_a2["dipole_eq_aniso_at_probe"] < 0.0
        and em_a2["dipole_eq_aniso_all_negative"] is True
        and em_a2["dipole_s2_avg_aniso_at_probe"] > 0.0
        and em_a2["dipole_s2_avg_aniso_all_positive"] is True
        and em_a2["dipole_s2_avg_aniso_slope"] < -5.5
        and em_a2["dipole_s2_int_aniso_slope"] < -3.5
    )

    # 3. Viable_NL_StageA_MinimalEH_QBall (Nonlinear 2D conformal alp_f=0 neutral compact Q-ball; G3/G4 unevaluated)
    g80_24 = j24["steps"][0]["r_samples"]["R_80"]["gamma_inv"]
    g80_32 = j32["steps"][0]["r_samples"]["R_80"]["gamma_inv"]
    g80_48 = j48["steps"][0]["r_samples"]["R_80"]["gamma_inv"]
    st48_last = j48["steps"][-1]
    neut48_res_bounds = ((1e-5, 5e-5), (2e-4, 1e-3), (2e-3, 5e-3), (5e-3, 2e-2))
    v_nl_g1 = bool(
        _all_masses_pos((j24, j32, j48))
        and abs(g80_48 - 1.0) < 0.04
        and abs(g80_48 - 1.0) < abs(g80_32 - 1.0) < abs(g80_24 - 1.0)
        and all(abs(st["r_samples"]["R_80"]["gamma_inv"] - 1.0) < 0.04 for st in j48["steps"])
        and all(0.95 < st["r_samples"]["R_110"]["gamma_inv"] < 1.01 for st in j32["steps"])
        and all(0.95 < st["r_samples"]["R_110"]["gamma_inv"] < 1.01 for st in j48["steps"])
    )
    v_nl_g2 = bool(
        nconv["xi_monotonic"] is True
        and nconv["raw_monotonic"] is True
        and nconv["xi_reduction_24_to_48"] > 6.0
        and nconv["raw_reduction_24_to_48"] > 6.0
        and sref20["xi_reduction_32_to_48"] > 2.5
        and sref20["raw_reduction_32_to_48"] > 2.5
        and sref28["xi_reduction_32_to_48"] > 2.0
        and sref28["raw_reduction_32_to_48"] > 2.0
        and all(st["max_abs_xi"] < xi_lim and st["max_abs_raw_ein"] < raw_lim for st, (xi_lim, raw_lim) in zip(j48["steps"], neut48_res_bounds))
        and all(st["max_abs_xi"] < 2e-2 and st["max_abs_raw_ein"] < 6e-2 for st in j32["steps"])
    )
    v_nl_g5 = bool(
        _all_nec_pos((j24, j32, j48))
        and th["compact_body_neutral_nec_int"] > 0.0
        and th["compact_body_neutral_nec_min"] >= -1e-14
        and th["compact_body_neutral_48_nec_int"] > 0.0
        and th["compact_body_neutral_48_nec_min"] >= -1e-14
    )
    v_nl_g6 = bool(
        all(st["converged"] is True and st["max_res"] < 1e-10 for jb in (j24, j32, j48) for st in jb["steps"])
        and st48_last["min_a"] < -0.45
        and 0.10 < st48_last["max_dsig_over_sb"] < 0.40
        and st48_last["max_abs_xi"] < 5e-3
        and st48_last["max_abs_raw_ein"] < 2e-2
        and abs(st48_last["r_samples"]["R_80"]["gamma_inv"] - 1.0) < 0.04
    )

    # 4. Viable_NL_StageA_Weyl_ChargedBI_QBall (single exact Weyl-frame alp_f=0.30 K(sig)+U_E(sig)+BI action; all 6 gates across ALL resolutions)
    bi_jobs = (jbi24, jbi, jbi48, jbi_reg)
    bi1 = jbi["steps"][1]
    bi48_1 = jbi48["steps"][1]
    cr0, cr1 = cconv["c0p02_refinement"], cconv["c0p12_refinement"]
    v_bi_g1 = bool(
        _all_masses_pos(bi_jobs)
        and all(abs(st["r_samples"]["R_80"]["gamma_inv"] - 1.0) < 0.04 for st in jbi48["steps"])
        and abs(bi48_1["r_samples"]["R_80"]["gamma_inv"] - 1.0) < abs(bi1["r_samples"]["R_80"]["gamma_inv"] - 1.0) < abs(jbi24["steps"][1]["r_samples"]["R_80"]["gamma_inv"] - 1.0)
        and all(0.95 < st["r_samples"]["R_110"]["gamma_inv"] < 1.01 for jb in (jbi, jbi48, jbi_reg) for st in jb["steps"])
    )
    v_bi_g2 = bool(
        cr0["xi_monotonic"] is True
        and cr0["raw_monotonic"] is True
        and cr1["xi_monotonic"] is True
        and cr1["raw_monotonic"] is True
        and cr0["xi_reduction_24_to_48"] > 4.0
        and cr1["xi_reduction_24_to_48"] > 4.0
        and all(st["max_abs_xi"] < 5e-4 and st["max_abs_raw_ein"] < 2e-3 for st in jbi48["steps"])
        and all(st["max_abs_xi"] < 5e-3 and st["max_abs_raw_ein"] < 2e-2 for jb in (jbi, jbi_reg) for st in jb["steps"])
    )
    v_bi_g3 = bool(
        all(abs(st["em"]["coulomb_4d_ratio_R80"] - 1.0) < 0.02 for st in jbi24["steps"])
        and all(abs(st["em"]["coulomb_4d_ratio_R80"] - 1.0) < 0.01 for jb in (jbi, jbi48, jbi_reg) for st in jb["steps"])
    )
    v_bi_g4 = bool(
        all(
            st["em"]["em_aniso_all_positive_in_window"] is True
            and st["em"]["em_aniso_local_decay_slope"] < -3.7
            and st["em"]["em_aniso_sphere_decay_slope"] < -1.8
            for jb in bi_jobs
            for st in jb["steps"]
        )
    )
    v_bi_g5 = bool(
        _all_nec_pos(bi_jobs)
        and th["compact_body_charged_nec_int"] > 0.0
        and th["compact_body_charged_nec_min"] >= -1e-14
        and th["compact_body_charged_48_nec_int"] > 0.0
        and th["compact_body_charged_48_nec_min"] >= -1e-14
    )
    v_bi_g6 = bool(
        all(st["converged"] is True and st["max_res"] < 1e-10 for jb in bi_jobs for st in jb["steps"])
        and all(st["em"]["max_E_over_b"] < 0.95 and st["em"]["max_E_over_b_core"] < 0.80 for jb in bi_jobs for st in jb["steps"])
        and bi1["min_a"] < -0.25
        and bi48_1["min_a"] < -0.25
        and bi1["em"]["max_E_over_b"] > 0.20
        and bi1["em"]["max_E_over_b_core"] > 0.15
        and bi48_1["em"]["max_E_over_b"] > 0.20
        and bi48_1["em"]["max_E_over_b_core"] > 0.15
        and rc["c0p02_coulomb_R80_diff"] < 1e-4
        and rc["c0p02_gamma_R80_diff"] < 1e-4
        and rc["c0p02_max_E_over_b_core_diff"] < 1e-4
        and rc["c0p02_max_E_over_b_global_diff"] < 0.05
        and rc["c0p12_coulomb_R80_diff"] < 1e-4
        and rc["c0p12_gamma_R80_diff"] < 1e-4
        and rc["c0p12_max_E_over_b_core_diff"] < 1e-4
        and rc["c0p12_max_E_over_b_global_diff"] < 0.05
    )

    # 5-10. Six independently solved must-fail controls (one per gate; unevaluated gates = None, C3).
    # Control 1 (G1): Unwarped flat 5D coupled 2N x 2N Einstein solver -> gamma stays 0.500 (fails |gamma - 1| < 0.05)
    c1_g1 = bool(abs(gt_un["real_space"]["r_30.0000_lAdS"]["gamma_ppn"] - 1.0) < 0.05)
    # Control 2 (G2): Actual solved frozen-slab ODE S_frz plugged into E^w_w|_{dsig=0} -> huge violation (fails < 1e-2)
    c2_g2 = bool(gt_a2["frozen_slab_eww_rel_violation"] < 1e-2 and gt_a2["frozen_slab_eww_rel_violation_closureA"] < 1e-2)
    # Control 3 (G3): Unconfined Z4=1 (with identical outer BC and F^{-1/3}) -> 5D 1/r^2 decay (fails |slope - 1| < 0.05)
    c3_g3 = bool(abs(em_c["coulomb_slope"] - 1.0) < 0.05 and abs(em_c["dipole_psiM_slope"] - 1.0) < 0.05)
    # Control 4 (G4): Live 2D PDE-solved uniform-B0 Stage-C B07 nonlinear BI stress -> local ~ 0, sphere ~ +2 (fails decay < -1.0)
    c4_g4 = bool(em_a2["uniform_B0_aniso_local_slope"] < -1.0 and em_a2["uniform_B0_aniso_sphere_slope"] < -1.0)
    # Control 5 (G5): Raw-FD constant-physical-radius 5D metric throat -> requires negative 5D NEC integral
    c5_g5 = bool(
        th["throat_stage_a"]["required_5d_nec_integral"] >= 0.0
        and th["throat_arch2_h8"]["required_5d_nec_integral"] >= 0.0
    )
    # Control 6 (G6): Converged same-grid 32x32 lowered BI ceiling (b_bi=0.068, c=0.12) breaches BOTH global >= 0.95
    # AND regulator-independent core >= 0.80 at BOTH eps_em_reg = 1e-8 and 1e-9 (M-R3-2).
    ctrl_last = jctrl["steps"][-1]["em"]
    ctrl_reg_last = jctrl_reg["steps"][-1]["em"]
    ctrl_breaches_both_eps = bool(
        ctrl_last["max_E_over_b"] >= 0.95
        and ctrl_last["max_E_over_b_core"] >= 0.80
        and ctrl_reg_last["max_E_over_b"] >= 0.95
        and ctrl_reg_last["max_E_over_b_core"] >= 0.80
    )
    c6_g6 = not ctrl_breaches_both_eps

    raw_rows = [
        ("Viable_Phys_StageA_LinearAndEM", "viable", v_sa_g1, v_sa_g2, v_sa_g3, v_sa_g4, None, None),
        ("Viable_Phys_Arch2_H8_LinearAndEM", "viable", v_a2_g1, v_a2_g2, v_a2_g3, v_a2_g4, None, None),
        ("Viable_NL_StageA_MinimalEH_QBall", "viable", v_nl_g1, v_nl_g2, None, None, v_nl_g5, v_nl_g6),
        ("Viable_NL_StageA_Weyl_ChargedBI_QBall", "viable", v_bi_g1, v_bi_g2, v_bi_g3, v_bi_g4, v_bi_g5, v_bi_g6),
        ("Kill_G1_Unwarped_Flat5D", "must_fail", c1_g1, None, None, None, None, None),
        ("Kill_G2_FrozenSlab_NoBending", "must_fail", None, c2_g2, None, None, None, None),
        ("Kill_G3_Unconfined_EM_Z4_1", "must_fail", None, None, c3_g3, None, None, None),
        ("Kill_G4_UniformB0_StressObstruction", "must_fail", None, None, None, c4_g4, None, None),
        ("Kill_G5_5D_Throat_NEC_Violation", "must_fail", None, None, None, None, c5_g5, None),
        ("Kill_G6_NearCritical_BI_Ceiling", "must_fail", None, None, None, None, None, c6_g6),
    ]

    rows = []
    for name, role, g1, g2, g3, g4, g5, g6 in raw_rows:
        g_vals = (g1, g2, g3, g4, g5, g6)
        eval_vals = [v for v in g_vals if v is not None]
        if role == "viable":
            verdict = "PASS" if (len(eval_vals) > 0 and all(v is True for v in eval_vals)) else "FAIL_VIABLE"
        else:
            verdict = "KILLED_AS_EXPECTED" if (len(eval_vals) > 0 and any(v is False for v in eval_vals)) else "UNEXPECTED_SURVIVAL"
        rows.append({
            "candidate": name,
            "role": role,
            "verdict": verdict,
            "G1_4D_IR_Gravity_G4_Gamma1": g1,
            "G2_BraneBending_DeTurck_Conv": g2,
            "G3_4D_Confined_EM_Coulomb_Dipole": g3,
            "G4_Localized_EM_Stress_Decay_vs_B07": g4,
            "G5_5D_NEC_Regular_Source": g5,
            "G6_Nonlinear_StrongField_Subcritical_Existence": g6,
        })

    viable_passed = all(r["verdict"] == "PASS" for r in rows if r["role"] == "viable")
    controls_killed = all(r["verdict"] == "KILLED_AS_EXPECTED" for r in rows if r["role"] == "must_fail")
    each_gate_falsified = all(any(r[gk] is False for r in rows if r["role"] == "must_fail") for gk in GATE_KEYS)
    return {
        "evidence_integrity": integrity,
        "rows": rows,
        "viable_passed": viable_passed,
        "controls_all_killed": controls_killed,
        "each_gate_falsified": each_gate_falsified,
    }


def _fmt_gate(val: Any) -> str:
    if val is True:
        return "1"
    if val is False:
        return "0"
    return "-"


def format_stdout(payload: dict[str, Any], check_live_script: bool = False) -> str:
    """Validates outer envelope, digest, provenance, and fresh derive_p51c_matrix before formatting (C-R3-1, M-R3-5)."""
    try:
        env = validate_payload_envelope(payload, check_live_script=check_live_script)
        if not env["envelope_valid"]:
            lines = [
                "==============================================================================",
                f"PROBE 51 ({payload.get('schema_version', SCHEMA_VERSION) if isinstance(payload, dict) else SCHEMA_VERSION}) -- INVALID EVIDENCE REPORT",
                "==============================================================================",
                "Evidence Valid   : False",
                f"Failure Reasons  : {env['reasons']}",
                "Overall RUN_VALID: False",
                f"Payload SHA-256  : {payload.get('payload_sha256', '') if isinstance(payload, dict) else ''}",
            ]
            return "\n".join(lines) + "\n"

        mods = payload["modules"]
        p51a = mods["P51A"]
        p51b = mods["P51B"]
        p51c = env["p51c_live"]
        integrity = p51c["evidence_integrity"]
        run_valid_live = env["run_valid_live"]

        t4 = p51a["theorems"]["T4_conformal_5d_einstein_deturck_and_conservation"]
        t5 = p51a["theorems"]["T5_5d_born_infeld_det_stress_and_nec"]
        t6 = p51a["theorems"]["T6_5d_metric_throat_flare_out_nogo"]
        gt_sa = p51b["multidecade_gt"]["stage_a_physical"]
        gt_a2 = p51b["multidecade_gt"]["arch2_h8_physical"]
        gt_un = p51b["multidecade_gt"]["control_unwarped_flat5d"]
        em_sa = p51b["confined_em_2d"]["stage_a_physical"]
        em_sa_ref = p51b["confined_em_2d"]["stage_a_refinement"]
        em_a2 = p51b["confined_em_2d"]["arch2_h8_physical"]
        em_ref = p51b["confined_em_2d"]["arch2_refinement"]
        em_c = p51b["confined_em_2d"]["control_unconfined_Z4_1"]
        bt = em_a2["regularized_beta_tail_check"]
        nl = p51b["nonlinear_2d_conformal"]
        nconv = nl["neutral_convergence_3grid"]
        cconv = nl["charged_convergence_3grid"]
        sref20 = nconv["strong_c020_refinement"]
        sref28 = nconv["strong_c028_refinement"]
        j32 = nl["neutral_strong_field_32x32"]
        j48 = nconv["grid_48x48"]
        jbi24 = cconv["grid_24x24"]
        jbi = nl["charged_weyl_bi_32x32"]
        jbi48 = cconv["grid_48x48"]
        jctrl = nl["control_near_critical_bi_32x32"]
        jctrl_reg = nl["control_near_critical_bi_regcheck_32x32"]
        rc = nl["charged_bi_regcheck_summary"]
        th = p51b["throat_vs_compact_body_nec"]
        sc = p51b["stage_c_cross_check"]

        ctrl_em8 = jctrl["steps"][-1]["em"]
        ctrl_em9 = jctrl_reg["steps"][-1]["em"]
        op_g8 = ">=" if ctrl_em8["max_E_over_b"] >= 0.95 else "<"
        op_c8 = ">=" if ctrl_em8["max_E_over_b_core"] >= 0.80 else "<"
        op_g9 = ">=" if ctrl_em9["max_E_over_b"] >= 0.95 else "<"
        op_c9 = ">=" if ctrl_em9["max_E_over_b_core"] >= 0.80 else "<"

        lines = [
            "==============================================================================",
            f"PROBE 51 ({SCHEMA_VERSION}) -- E06-1 LIVE 5D WARPED SLAB COMPACT BODY & THROAT SUITE",
            "==============================================================================",
            f"Workers used   : {p51b.get('n_workers_used', 1)} CPU(s) | Total runtime: {payload.get('runtime_s', 0.0):.2f}s",
            f"P51A SymPy     : {p51a['passed_count']}/{p51a['total_count']} symbolic/jet modules passed ({p51a.get('runtime_s', 0.0):.2f}s)",
            (
                f"  T4 RawTensor : sym_principal_exact={t4['symbolic_diagonal_principal_symbol_exact']}, "
                f"NP_vs_Sym(8eq,kap5=0.45,alp=0.3,reg=1e-4)={t4['numpy_vs_sympy_full_8eq_nonzero_kap5_diff']:.2e}, "
                f"divT_r_err={t4['covariant_conservation_divT_err_nonzero_eps_reg']:.2e}"
            ),
            (
                f"  T5/T6 BI&Thr : BI_det={t5['det_identity_f_nonzero_res']}, "
                f"BI_NEC_sq={t5['bi_nec_perfect_square_res']}, "
                f"Throat_Cond_Id={t6['global_flare_out_total_div_identity_res']}"
            ),
            "",
            "--- P51B.1 LIVE PHYSICAL SLABS & MULTI-DECADE GARRIGA-TANAKA (CLOSURES A & B) ---",
            (
                f"  Stage C Match: StageA(kAds={sc['stageA_kAds_rel_err']:.2e}, iTot={sc['stageA_iTot_rel_err']:.2e}) | "
                f"Arch2(kAds={sc['arch2_kAds_rel_err']:.2e}, iTot={sc['arch2_iTot_rel_err']:.2e}, iGam={sc['arch2_iGam_rel_err']:.2e})"
            ),
            f"  Bessel Bench : 5-order Riccati-Debye vs 50-dps mpmath (18 pts covering all prod endpoints) max_rel_err={p51b['bessel_riccati_debye_check']['max_rel_err']:.2e}",
            (
                f"  Stage-A Phys : l_AdS={gt_sa['l_ads']:.1f}, ode_res={p51b['physical_slabs']['stage_a']['ode_resid']:.2e}, "
                f"gam(0.005 lA)={gt_sa['real_space']['r_0.0050_lAdS']['gamma_ppn']:.4f} -> "
                f"gam(30 lA)={gt_sa['real_space']['r_30.0000_lAdS']['gamma_ppn']:.6f} "
                f"(cPhi/cPsi={gt_sa['filon_refinement']['r30_gt_cPhi_fine']:.4f}/{gt_sa['filon_refinement']['r30_gt_cPsi_fine']:.4f}, "
                f"Filon_1120_dGam={gt_sa['filon_refinement']['r30_gamma_diff']:.2e})"
            ),
            (
                f"  Arch2 H=8    : l_AdS={gt_a2['l_ads']:.1f}, cPhi_act={gt_a2['stage_c_action_norm_factor_cphi']:.6f}, "
                f"ode_res={p51b['physical_slabs']['arch2_h8']['ode_resid']:.2e}, "
                f"frozen_ODE_err={gt_a2['frozen_slab_ode_rel_err']:.2e}, "
                f"frozen_Eww_viol(B/A)={gt_a2['frozen_slab_eww_rel_violation']:.1f}/{gt_a2['frozen_slab_eww_rel_violation_closureA']:.1f}, "
                f"5dec_Filon_max_dF={gt_a2['filon_refinement']['arch2_5decade_max_force_power_diff']:.2e}"
            ),
        ]
        for lbl in ("30_50", "300_500", "3000_5000", "30000_50000", "300000_500000"):
            drec = gt_a2["arch2_5decade_crossover"][lbl]
            lines.append(
                f"    Arch2 [{lbl:13s}]: F_pow(A/B)={drec['force_power_closureA']:.5f}/{drec['force_power_closureB']:.5f} "
                f"(dF1120={drec['filon_fine_force_power_diff_B']:.1e}), "
                f"gam(A/B)={drec['gamma_ppn_center_closureA']:.6f}/{drec['gamma_ppn_center_closureB']:.6f}, "
                f"-rPhi/G4M={drec['minus_r_Phi_over_G4M_center_closureB']:.5f}"
            )
        lines.extend([
            (
                f"  Ctrl Flat 5D : raw coupled 2Nx2N solver (max|Gww|={gt_un['flat_coupled_gww_max_rel_res']:.2e}): "
                f"gam(30 lA)={gt_un['real_space']['r_30.0000_lAdS']['gamma_ppn']:.6f}"
            ),
            "",
            "--- P51B.2 LIVE 2D CONFINED EM ON BOTH STAGE-A AND ARCH2 H=8 (MATCHED OUTER BC) ---",
            (
                f"  Stage-A Z4   : r/lA={em_sa['r_probe_over_lAdS']:.4f}: Coul_sl={em_sa['coulomb_slope']:.4f} "
                f"(4D={em_sa['coulomb_4d_ratio_at_probe']:.4f}), Dip_sl={em_sa['dipole_psiM_slope']:.4f} "
                f"(4D={em_sa['dipole_4d_ratio_at_probe']:.4f}), S2_aniso(avg/int)={em_sa['dipole_s2_avg_aniso_slope']:+.3f}/{em_sa['dipole_s2_int_aniso_slope']:+.3f}"
            ),
            (
                f"  Arch2 Z4     : r/lA={em_a2['r_probe_over_lAdS']:.4f}: Coul_sl={em_a2['coulomb_slope']:.4f} "
                f"(4D={em_a2['coulomb_4d_ratio_at_probe']:.4f}), Dip_sl={em_a2['dipole_psiM_slope']:.4f} "
                f"(4D={em_a2['dipole_4d_ratio_at_probe']:.4f}), S2_aniso(avg/int)={em_a2['dipole_s2_avg_aniso_slope']:+.3f}/{em_a2['dipole_s2_int_aniso_slope']:+.3f}"
            ),
            (
                f"  Beta Tail    : large-y (y/yL={bt['y_deep_over_yL']:.1f}, zero-floor) I_beta in [{bt['i_beta_min']:.3f}, {bt['i_beta_max']:.5f}] "
                f"max_rel={bt['max_rel_err']:.2e} | small-kw (w={bt['small_kw_w_actual']:.1f}) 2D_vs_Schur max_rel={bt['small_kw_max_rel_err']:.2e}"
            ),
            (
                f"  EM Ref/Ctrls : SA_320/dom/flr_dDip={em_sa_ref['grid_240x120_vs_320x160_dip_ratio_diff']:.1e}/{em_sa_ref['boundary_1p0x_vs_1p5x_matched_spacing_dip_ratio_diff']:.1e}/{em_sa_ref['floor_1e14_vs_1e16_dip_ratio_diff']:.1e}, "
                f"A2_320/dom/flr_dDip={em_ref['grid_240x120_vs_320x160_dip_ratio_diff']:.1e}/{em_ref['boundary_1p0x_vs_1p5x_matched_spacing_dip_ratio_diff']:.1e}/{em_ref['floor_1e14_vs_1e16_dip_ratio_diff']:.1e} | "
                f"Ctrl Z4=1 Coul/Dip={em_c['coulomb_slope']:.4f}/{em_c['dipole_psiM_slope']:.4f} | "
                f"2D-PDE UnifB0 (res={em_a2['uniform_B0_pde_rel_res']:.1e}) BI-B07(loc/sph)={em_a2['uniform_B0_aniso_local_slope']:+.3f}/{em_a2['uniform_B0_aniso_sphere_slope']:+.3f}"
            ),
            "",
            "--- P51B.3 4TH-ORDER CONFORMAL INFINITE-AdS5 2D NONLINEAR CONVERGENCE & STRONG FIELD ---",
            (
                f"  3-Grid c=.005: 24/32/48 all converged (48x48 res={j48['steps'][0]['max_res']:.1e}, it={j48['steps'][0]['newton_iters']}): "
                f"|xi|={nconv['grid_24x24']['steps'][0]['max_abs_xi']:.2e}->{j32['steps'][0]['max_abs_xi']:.2e}->{j48['steps'][0]['max_abs_xi']:.2e} ({nconv['xi_reduction_24_to_48']:.1f}x) | "
                f"|raw|={nconv['grid_24x24']['steps'][0]['max_abs_raw_ein']:.2e}->{j32['steps'][0]['max_abs_raw_ein']:.2e}->{j48['steps'][0]['max_abs_raw_ein']:.2e} ({nconv['raw_reduction_24_to_48']:.1f}x) | "
                f"gam(80)={nconv['grid_24x24']['steps'][0]['r_samples']['R_80']['gamma_inv']:.4f}->{j32['steps'][0]['r_samples']['R_80']['gamma_inv']:.4f}->{j48['steps'][0]['r_samples']['R_80']['gamma_inv']:.4f} "
                f"(gam110_48={j48['steps'][0]['r_samples']['R_110']['gamma_inv']:.4f})"
            ),
            (
                f"  Strong c=0.20: 32->48: |xi|={sref20['xi_32x32']:.2e}->{sref20['xi_48x48']:.2e} ({sref20['xi_reduction_32_to_48']:.2f}x), "
                f"|raw|={sref20['raw_32x32']:.2e}->{sref20['raw_48x48']:.2e} ({sref20['raw_reduction_32_to_48']:.2f}x), "
                f"gam(80)={sref20['gamma_R80_32x32']:.4f}->{sref20['gamma_R80_48x48']:.4f}"
            ),
            (
                f"  Strong c=0.28: 32->48: |xi|={sref28['xi_32x32']:.2e}->{sref28['xi_48x48']:.2e} ({sref28['xi_reduction_32_to_48']:.2f}x), "
                f"|raw|={sref28['raw_32x32']:.2e}->{sref28['raw_48x48']:.2e} ({sref28['raw_reduction_32_to_48']:.2f}x), "
                f"gam(80)={sref28['gamma_R80_32x32']:.4f}->{sref28['gamma_R80_48x48']:.4f}"
            ),
        ])
        for st in j48["steps"]:
            lines.append(
                f"  Neut48 c={st['c_gm']:5.3f}: res={st['max_res']:.1e} (it={st['newton_iters']}), min(a)={st['min_a']:.4f}, "
                f"|dsig|/sb={st['max_dsig_over_sb']:.4f}, |xi|={st['max_abs_xi']:.2e}, |raw|={st['max_abs_raw_ein']:.2e}, "
                f"gam(80/110)={st['r_samples']['R_80']['gamma_inv']:.4f}/{st['r_samples']['R_110']['gamma_inv']:.4f}, "
                f"dEsig(r<=20)={st['delta_E_sigma_r20']:+.4f}"
            )
        lines.extend([
            "",
            "--- P51B.4 WEYL-FRAME (alp=0.30, K(sig), U_E(sig)) 8-FIELD CHARGED BI SUITE ---",
            (
                f"  BI 3-Grid c.12: 24/32/48 all converged (48x48 res={jbi48['steps'][1]['max_res']:.1e}): "
                f"|xi|={jbi24['steps'][1]['max_abs_xi']:.2e}->{jbi['steps'][1]['max_abs_xi']:.2e}->{jbi48['steps'][1]['max_abs_xi']:.2e} ({cconv['c0p12_refinement']['xi_reduction_24_to_48']:.1f}x) | "
                f"|raw|={jbi24['steps'][1]['max_abs_raw_ein']:.2e}->{jbi['steps'][1]['max_abs_raw_ein']:.2e}->{jbi48['steps'][1]['max_abs_raw_ein']:.2e} ({cconv['c0p12_refinement']['raw_reduction_24_to_48']:.1f}x) | "
                f"gam(80)={jbi24['steps'][1]['r_samples']['R_80']['gamma_inv']:.4f}->{jbi['steps'][1]['r_samples']['R_80']['gamma_inv']:.4f}->{jbi48['steps'][1]['r_samples']['R_80']['gamma_inv']:.4f}"
            ),
        ])
        for st in jbi["steps"]:
            em_s = st["em"]
            lines.append(
                f"  WeylBI32 c={st['c_gm']:4.2f}: res={st['max_res']:.1e} (it={st['newton_iters']}), min(a)={st['min_a']:.4f}, "
                f"maxE/b(glob/core)={em_s['max_E_over_b']:.4f}/{em_s['max_E_over_b_core']:.4f}, Coul4D(80)={em_s['coulomb_4d_ratio_R80']:.5f}, "
                f"gam(80/110)={st['r_samples']['R_80']['gamma_inv']:.5f}/{st['r_samples']['R_110']['gamma_inv']:.5f}, "
                f"aniso(loc/sph)={em_s['em_aniso_local_decay_slope']:+.2f}/{em_s['em_aniso_sphere_decay_slope']:+.2f}"
            )
        lines.extend([
            (
                f"  VarReg Check : eps_em_reg 1e-8 vs 1e-9 (AdS5 log-running coeff={nl['ads5_log_running_coeff_eps_over_k_igam']:.2e}): "
                f"c=0.12 dCoul={rc['c0p12_coulomb_R80_diff']:.2e}, dGam={rc['c0p12_gamma_R80_diff']:.2e}, "
                f"dMaxEb(core/glob)={rc['c0p12_max_E_over_b_core_diff']:.2e}/{rc['c0p12_max_E_over_b_global_diff']:.2e}"
            ),
            (
                f"  Ctrl G6 BI32 : same-grid 32x32 b_bi={jctrl['b_bi']:.3f} (all steps converged, xi={jctrl['steps'][-1]['max_abs_xi']:.2e}, raw={jctrl['steps'][-1]['max_abs_raw_ein']:.2e}): "
                f"eps1e-8 glob={ctrl_em8['max_E_over_b']:.4f} {op_g8} 0.95 & core={ctrl_em8['max_E_over_b_core']:.4f} {op_c8} 0.80 | "
                f"eps1e-9 glob={ctrl_em9['max_E_over_b']:.4f} {op_g9} 0.95 & core={ctrl_em9['max_E_over_b_core']:.4f} {op_c9} 0.80"
            ),
            "",
            "--- P51B.5 RAW-FD CONSTANT-RADIUS 5D METRIC THROAT vs. COMPACT BODY NEC ---",
            (
                f"  Throat FD    : Stage-A req_NEC={th['throat_stage_a']['required_5d_nec_integral']:.3e} "
                f"(id_err={th['throat_stage_a']['identity_rel_err']:.2e}, K_ang_err={th['throat_stage_a']['angular_curvature_vs_inv_rp2_err']:.1e}), "
                f"Arch2 req_NEC={th['throat_arch2_h8']['required_5d_nec_integral']:.3e} "
                f"(id_err={th['throat_arch2_h8']['identity_rel_err']:.2e}, K_ang_err={th['throat_arch2_h8']['angular_curvature_vs_inv_rp2_err']:.1e})"
            ),
            (
                f"  Compact Body : Neutral NEC_int(32/48)={th['compact_body_neutral_nec_int']:+.3e}/{th['compact_body_neutral_48_nec_int']:+.3e} "
                f"(min={th['compact_body_neutral_48_nec_min']:.1e}), "
                f"Charged BI NEC_int(32/48)={th['compact_body_charged_nec_int']:+.3e}/{th['compact_body_charged_48_nec_int']:+.3e} "
                f"(min={th['compact_body_charged_48_nec_min']:.1e})"
            ),
            "",
            "--- P51C DERIVED 10-ROW VERDICT MATRIX (PREPARATION-SEPARATED; '-' = UNEVALUATED) ---",
        ])
        for r in p51c["rows"]:
            lines.append(
                f"  [{r['verdict']:18s}] {r['candidate']:38s} | "
                f"G1={_fmt_gate(r['G1_4D_IR_Gravity_G4_Gamma1'])} G2={_fmt_gate(r['G2_BraneBending_DeTurck_Conv'])} "
                f"G3={_fmt_gate(r['G3_4D_Confined_EM_Coulomb_Dipole'])} G4={_fmt_gate(r['G4_Localized_EM_Stress_Decay_vs_B07'])} "
                f"G5={_fmt_gate(r['G5_5D_NEC_Regular_Source'])} G6={_fmt_gate(r['G6_Nonlinear_StrongField_Subcritical_Existence'])}"
            )
        lines.extend([
            "",
            f"Evidence Valid   : {integrity['evidence_valid']}",
            f"Overall RUN_VALID: {run_valid_live}",
            f"Payload SHA-256  : {payload['payload_sha256']}",
        ])
        return "\n".join(lines) + "\n"
    except Exception as exc:
        return f"PROBE 51 ({SCHEMA_VERSION}) -- MALFORMED PAYLOAD ({type(exc).__name__}: {exc})\n"


def _load_and_verify_stage_c_reference() -> tuple[dict[str, Any], str, str]:
    """Single-read fail-closed loader & SHA-256 verifier for committed Stage-C v4d reference (M15, L3)."""
    if not STAGE_C_JSON.exists():
        raise FileNotFoundError(f"Mandatory Stage-C reference missing: {STAGE_C_JSON}")
    raw_bytes = STAGE_C_JSON.read_bytes()
    file_sha = _sha256_bytes(raw_bytes)
    if file_sha != EXPECTED_STAGE_C_FILE_SHA256:
        raise ValueError(f"Stage-C file SHA-256 mismatch: got {file_sha}, expected {EXPECTED_STAGE_C_FILE_SHA256}")
    data = json.loads(raw_bytes.decode("utf-8"))
    payload_sha = str(data.get("payload_sha256", ""))
    if payload_sha != EXPECTED_STAGE_C_PAYLOAD_SHA256:
        raise ValueError(f"Stage-C payload SHA-256 mismatch: got {payload_sha}, expected {EXPECTED_STAGE_C_PAYLOAD_SHA256}")
    return data, file_sha, payload_sha


def main() -> int:
    t0 = time.perf_counter()
    script_bytes = pathlib.Path(__file__).read_bytes()
    script_sha256 = _sha256_bytes(script_bytes)
    stage_c_data, stage_c_file_sha, stage_c_payload_sha = _load_and_verify_stage_c_reference()

    p51a = run_p51a_sympy_proofs()
    p51b = run_p51b_numerics(stage_c_data)
    p51c = derive_p51c_matrix(p51a, p51b)

    run_valid = bool(
        p51c["evidence_integrity"]["evidence_valid"] is True
        and p51c["viable_passed"] is True
        and p51c["controls_all_killed"] is True
        and p51c["each_gate_falsified"] is True
    )

    provenance = {
        "python_version": platform.python_version(),
        "python_warnoptions": list(sys.warnoptions),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "sympy_version": sp.__version__,
        "mpmath_version": mp.__version__,
        "stage_c_reference_path": str(STAGE_C_JSON.relative_to(REPO_ROOT)),
        "stage_c_file_sha256": stage_c_file_sha,
        "stage_c_payload_sha256": stage_c_payload_sha,
    }

    core_payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_valid": run_valid,
        "script_sha256": script_sha256,
        "provenance": provenance,
        "modules": {"P51A": p51a, "P51B": p51b, "P51C": p51c},
    }
    payload_sha256 = _sha256_bytes(_canonical_json_bytes(core_payload))
    full_payload = dict(core_payload)
    full_payload["runtime_s"] = round(time.perf_counter() - t0, 4)
    full_payload["payload_sha256"] = payload_sha256

    out_text = format_stdout(full_payload, check_live_script=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    tmp_json = JSON_OUT.with_name(f"{JSON_OUT.name}.tmp.{pid}")
    tmp_txt = STDOUT_OUT.with_name(f"{STDOUT_OUT.name}.tmp.{pid}")
    tmp_json.write_bytes((json.dumps(full_payload, indent=2, sort_keys=False, allow_nan=False) + "\n").encode("utf-8"))
    tmp_txt.write_bytes(out_text.encode("utf-8"))
    os.replace(tmp_json, JSON_OUT)
    os.replace(tmp_txt, STDOUT_OUT)
    sys.stdout.write(out_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
