#!/usr/bin/env python3
"""
Probe 58H-2B (`probe58h2b_v1`) — Controlled `(111, 001)` Resolution Screen & Full
3x3 Prepared-State Readout Grid on Periodic 5D Shared Voronoi Finite-Volume Geometries.

Follows GPT Pro's 18 Dec 2026 design review (`846342ee7`) of `Probe 58H-2A` (`c9c9238e1`),
built directly on immutable `probe58_optics_engine_v2`:

  - Grid: all 8 seeds (4 archived Pol4 `p58_vision_s0..s3` + 4 fresh `p58_haa_fresh_s0..s3`)
    across N in {144, 288, 576} at fixed physical box L = 4.0, m = 0.25, a = 0.60,
    r_W = 0.75, q = pi/2, operator `VR2`, `K0_fixed` primary + `log` secondary, d = 0.05.
  - Both Wilson length branches evaluated on shared geometries with read-only derivative
    arrays and fresh per-branch Hamiltonian allocations:
      (1) `fixed`:  ell_W = 0.65 (primary screen; constant smooth VR2 Delta = -3.483794),
      (2) `scaled`: ell_W(N) = 0.65 * (144 / N)^(1/5), compared against its own matched
          smooth VR2 continuum row computed directly from first principles at every N.
  - Preparations & full 9-cell readout grid R_p(s) for p, s in {-0.05, 0, +0.05}:
      - `raw`: A_s X at s in {-0.05, 0, +0.05} (reusing step-1 Voronoi faces),
      - `fresh_box_32`: L_p^{32} A_p X for each p in {-0.05, 0, +0.05}, read at all
        three readout boxes s in {-0.05, 0, +0.05} with identical fractional coordinates
        across each row p and rebuilt physical Voronoi faces/phases at every column s,
      - twists `001` & `111` (AP5) for full scalar+spinor optics, plus ALL 8 scalar twists
        (`000`..`111`) at s = 0 on `raw` and unstrained `fresh_box_32` via scalar-only N x N
        eigensystems.
  - Exact 3-term symmetric decomposition (applied to both log-ratio R and signed E):
      S_path - S_0 = (S_fixed - S_0) + B(0)/(2d) + [B(d) + B(-d) - 2 B(0)]/(4d),
    prespecified endpoint comparison e(576) - e(144) with paired 95% Student-t CIs,
    archived-4 / fresh-4 splits, leave-one-seed-out ranges, explicit Z_LOG_FLOOR omitting
    nonpositive/unresolved log slopes while retaining all seeds in signed analyses.
  - Hardened controls, provenance, & replay validator closing all Probe 58H-2A R2 items:
      - Shared-array read-only guard, branch order-independence (fixed-first, scaled-first,
        separate calls), and deliberate mutated-derivative MUST-FAIL check;
      - Proper 1 <-> 3 quarter-turn axis-swap test (s -> -s, Z_1 <-> Z_3) on nonzero-strain
        diagonal and off-diagonal states;
      - Strict nonfinite rejection before maxima, exact control coverage/uniqueness,
        independent continuum normalization + production-sum-coupled Fourier-block checks,
        prefix-nesting & column-coordinate invariance checks, exact N = 144 parity against
        committed Probe 58H-2A (`5090f84d...`);
      - Persisted per-state fractional coordinates, separate anchored manifest JSON,
        cross-BLAS numeric tolerances on regenerated continuum fields, live coordinate-to-
        optics replay inside `--validate-only`, and swapped-table MUST-FAIL tests.

Scope Boundary:
  Zero AST `Assert` nodes, zero direct RNG imports/calls, strict `python3 -B -W error`
  clean. Evaluates static Euclidean mixed metric-EM response across spatial resolution N
  and preparation history; Lloyd iteration defines no physical timescale, and propagating
  light, confinement, elongated-box wavelength scaling (`Probe 58H-2C`), walls, and
  two-mouth 0PN free fall (`E06-2`) remain open.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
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
from scipy.linalg import blas as spblas
import scipy.spatial as spspat
import scipy.special as sps
import scipy.stats as spstats

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import probe58_optics_engine as eng  # noqa: E402

PROBE58H2B_VERSION = "probe58h2b_v2"

# Immutable upstream provenance pins
EXPECTED_ENGINE_VERSION = "probe58_optics_engine_v2"
EXPECTED_ENGINE_SHA256 = "6f2e0d91f6d25a668f5b5305a8d42504a506395ea95346611ed10dd74511d5b5"
EXPECTED_P58H2A_PAYLOAD_SHA256 = "5090f84db311b74f3e1ae18c5a10878f12353a1f2555f9e39f671bb8eb73e508"
P58H2A_RESULTS_REL = pathlib.Path("research/substructure_gates/results/probe58h2a_strain_history_diagnostic_results.json")

# Frozen protocol constants
L_BOX = 4.0
N_BASE = 144
N_GRID = (144, 288, 576)
M_VAL = 0.25
A_CUT = 0.60
ELL_W_BASE = 0.65
R_W = 0.75
D_STRAIN = 0.05
STRAINS = (-0.05, 0.0, +0.05)
LLOYD_STEPS = 32
H_FD_PRIMARY = 0.03
H_FD_CHECK = 0.015
Z_LOG_FLOOR = 1e-12

REGS = ("K0_fixed", "log")
SECTORS = ("bos", "ferm", "tot")
BRANCHES = ("fixed", "scaled")
SCREEN_TWISTS = ("001", "111")
ALL_TWISTS = ("000", "001", "010", "011", "100", "101", "110", "111")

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

# Independent reference table from GPT Pro 58H-2B design review §2 (cross-check only, never used in computation)
GPT_SMOOTH_VR2_TABLE: dict[int, dict[str, float]] = {
    144: {"ell_W": 0.650000, "S_001": 5.463628, "S_111": 1.979834, "Delta": -3.483794},
    288: {"ell_W": 0.565858, "S_001": 4.553478, "S_111": 3.358600, "Delta": -1.194878},
    576: {"ell_W": 0.492608, "S_001": 3.754435, "S_111": 4.288417, "Delta": +0.533982},
}


# ==============================================================================
# 0. BASIC HELPERS, HASHING, & STRICT FINITE GUARDS
# ==============================================================================


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _canonical_sha256(obj: Any) -> str:
    return hashlib.sha256(_canonical_json_bytes(obj)).hexdigest()


def _is_finite_num(x: Any) -> bool:
    return (not isinstance(x, bool)) and isinstance(x, (int, float)) and math.isfinite(float(x))


def _strict_num(val: Any, label: str) -> float:
    """Reject strings (e.g. quoted 'NaN'), booleans, None, and non-finite numbers."""
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"Non-numeric value for {label}: {val!r}")
    f = float(val)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite number for {label}: {val!r}")
    return f


def _strict_int(val: Any, label: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"Non-integer value for {label}: {val!r}")
    return int(val)


def _expected_protocol() -> dict[str, Any]:
    return {
        "L_box": L_BOX,
        "N_base": N_BASE,
        "m": M_VAL,
        "a_cut": A_CUT,
        "ell_W_base": ELL_W_BASE,
        "r_W": R_W,
        "q": 2.0 * math.pi / L_BOX,
        "d_strain": D_STRAIN,
        "strains": list(STRAINS),
        "lloyd_steps": LLOYD_STEPS,
        "operator": "VR2",
        "regs": list(REGS),
        "branches": list(BRANCHES),
        "screen_twists": list(SCREEN_TWISTS),
        "scalar_s0_twists": list(ALL_TWISTS),
        "z_log_floor": Z_LOG_FLOOR,
        "h_fd_primary": H_FD_PRIMARY,
        "h_fd_check": H_FD_CHECK,
    }


def _require_finite(val: Any, label: str) -> float:
    if not _is_finite_num(val):
        raise ArithmeticError(f"Non-finite scalar value for {label}: {val!r}")
    return float(val)


def _require_finite_array(arr: np.ndarray, label: str) -> np.ndarray:
    if not np.all(np.isfinite(arr)):
        raise ArithmeticError(f"Non-finite array entries in {label}")
    return arr


def _skey(s: float) -> str:
    return "+0.000" if abs(s) < 1e-12 else f"{s:+.3f}"


def _box_Ls(s_strain: float) -> tuple[float, float, float, float, float]:
    return (L_BOX, L_BOX * math.exp(+s_strain), L_BOX, L_BOX * math.exp(-s_strain), L_BOX)


def _ell_w_for_branch(n_sites: int, branch: str) -> float:
    if branch == "fixed":
        return float(ELL_W_BASE)
    if branch == "scaled":
        return float(ELL_W_BASE * ((float(N_BASE) / float(n_sites)) ** 0.2))
    raise ValueError(f"Unknown Wilson branch: {branch!r}")


def _twist_bits_to_vec(bits: str) -> list[float]:
    if len(bits) != 3 or any(ch not in ("0", "1") for ch in bits):
        raise ValueError(f"Invalid twist bits: {bits!r}")
    return [
        math.pi,
        math.pi if bits[0] == "1" else 0.0,
        math.pi,
        math.pi if bits[1] == "1" else 0.0,
        math.pi if bits[2] == "1" else 0.0,
    ]


def _signed_E(z1: float, z3: float, s: float) -> float:
    return float(math.exp(-2.0 * s) * z3 - math.exp(+2.0 * s) * z1)


def _safe_log_ratio(z3: float, z1: float) -> float | None:
    if not (_is_finite_num(z1) and _is_finite_num(z3)):
        return None
    if float(z1) <= Z_LOG_FLOOR or float(z3) <= Z_LOG_FLOOR:
        return None
    return float(math.log(float(z3) / float(z1)))


def _zmm(a: np.ndarray, b: np.ndarray, trans_a: int = 0, trans_b: int = 0) -> np.ndarray:
    """Fast OpenBLAS64 complex128 matrix multiply via SciPy BLAS."""
    return spblas.zgemm(1.0, a, b, trans_a=trans_a, trans_b=trans_b)


def _coord_sha256(pts_frac: np.ndarray) -> str:
    arr = np.asarray(pts_frac, dtype=np.float64)
    _require_finite_array(arr, "pts_frac")
    return _canonical_sha256(arr.tolist())


# ==============================================================================
# 1. CONTINUUM REFERENCES (R1 MINIMAL + R2 PER-ELL_W SMOOTH VR2, COUPLED AUDIT)
# ==============================================================================


def _k0_phi_d1_d2(lam: np.ndarray, a_cut: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact phi(lam) = -2 K_0(2 a sqrt(lam)) and first two derivatives wrt lam."""
    lam_a = np.asarray(lam, dtype=np.float64)
    if np.any(lam_a <= 0.0) or not np.all(np.isfinite(lam_a)):
        raise ArithmeticError("Nonpositive or nonfinite eigenvalue in _k0_phi_d1_d2")
    s_l = np.sqrt(lam_a)
    u = 2.0 * a_cut * s_l
    k0 = sps.k0(u)
    k1 = sps.k1(u)
    phi = -2.0 * k0
    d1 = (2.0 * a_cut / s_l) * k1
    d2 = -(a_cut / (lam_a * s_l)) * (2.0 * k1 + u * k0)
    return phi, d1, d2


def _divdiff_k0(lam1: np.ndarray, lam2: np.ndarray, a_cut: float) -> np.ndarray:
    diff = lam1 - lam2
    mid = 0.5 * (lam1 + lam2)
    near = np.abs(diff) <= 1e-7 * np.maximum(1.0, mid)
    out = np.empty_like(mid, dtype=np.float64)
    far = ~near
    if np.any(far):
        _, d1_1, _ = _k0_phi_d1_d2(lam1[far], a_cut)
        _, d1_2, _ = _k0_phi_d1_d2(lam2[far], a_cut)
        out[far] = (d1_1 - d1_2) / diff[far]
    if np.any(near):
        _, _, d2_m = _k0_phi_d1_d2(mid[near], a_cut)
        out[near] = d2_m
    return out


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


def _independent_minimal_direct_sum_check(L: float, m_val: float, a_cut: float, tw: list[float], n_max: int = 7) -> dict[str, float]:
    """
    Independent direct 5D momentum-space normalization check of the minimal paired
    scalar + Dirac continuum amplitude at s = 0 (no proper-time identity used).
    Closes Codex R2 #4 normalization-scaling blind spot.
    """
    q = 2.0 * math.pi / L
    Vol = L ** 5
    idx = np.arange(-n_max, n_max + 1, dtype=np.float64)
    p_ax = [(2.0 * math.pi * idx + tw[mu]) / L for mu in range(5)]
    e04 = (
        (p_ax[0] ** 2)[:, None, None, None]
        + (p_ax[1] ** 2)[None, :, None, None]
        + (p_ax[3] ** 2)[None, None, :, None]
        + (p_ax[4] ** 2)[None, None, None, :]
    )
    p2_v = p_ax[2]
    p1_b = p_ax[1][None, :, None, None]
    p3_b = p_ax[3][None, None, :, None]

    zb1 = 0.0
    zb3 = 0.0
    zf1 = 0.0
    zf3 = 0.0
    for p2 in p2_v:
        e = e04 + p2 * p2
        ep = e04 + (p2 + q) ** 2
        lam = e + m_val * m_val
        lam_p = ep + m_val * m_val
        _, d1, _ = _k0_phi_d1_d2(lam, a_cut)
        dd = _divdiff_k0(lam, lam_p, a_cut)
        zb1 += float(np.sum(d1 * (1.0 / (q * q)) + 2.0 * ((p1_b / q) ** 2) * dd))
        zb3 += float(np.sum(d1 * (1.0 / (q * q)) + 2.0 * ((p3_b / q) ** 2) * dd))
        zf1 -= float(np.sum(d1 * (4.0 / (q * q)) + 2.0 * (4.0 * ((p1_b / q) ** 2 + 0.25)) * dd))
        zf3 -= float(np.sum(d1 * (4.0 / (q * q)) + 2.0 * (4.0 * ((p3_b / q) ** 2 + 0.25)) * dd))

    zb1 *= 4.0 / Vol
    zb3 *= 4.0 / Vol
    zf1 *= 1.0 / Vol
    zf3 *= 1.0 / Vol
    zt1_dir = zb1 + zf1
    zt3_dir = zb3 + zf3
    zt1_pt, zt3_pt = _cont_minimal_tot_single_twist(L, m_val, a_cut, 0.0, tw)
    zb1_pt, zb3_pt = _cont_bos_single_twist(L, m_val, a_cut, 0.0, tw)
    return {
        "z_bos_dir_vs_pt_rel": float(max(abs(zb1 - zb1_pt) / abs(zb1_pt), abs(zb3 - zb3_pt) / abs(zb3_pt))),
        "z_tot_dir_vs_pt_rel": float(max(abs(zt1_dir - zt1_pt) / abs(zt1_pt), abs(zt3_dir - zt3_pt) / abs(zt3_pt))),
    }


def _smooth_vr2_ferm_fiber_eval(
    e_perp: np.ndarray,
    p1_b: np.ndarray,
    p3_b: np.ndarray,
    p2_vec: np.ndarray,
    q: float,
    g11: float,
    g33: float,
    m_val: float,
    a_cut: float,
    alW: float,
) -> tuple[float, float]:
    """
    Shared production kernel evaluating the smooth VR2 fermion quadratic response sum
    over p2_vec for a batch of perpendicular momenta (used by BOTH the full 5D momentum
    summation AND the independent 1D Fourier-block SVD matrix check to prevent drift).
    """
    acc1 = 0.0
    acc3 = 0.0
    for p2 in p2_vec:
        e = e_perp + p2 * p2
        e_p = e_perp + (p2 + q) ** 2
        e_m = e_perp + (p2 - q) ** 2
        w = m_val + alW * (e ** 2)
        w_p = m_val + alW * (e_p ** 2)
        lam = e + w ** 2
        lam_p = e_p + w_p ** 2
        _, d1_f, _ = _k0_phi_d1_d2(lam, a_cut)
        dd_f = _divdiff_k0(lam, lam_p, a_cut)

        # pol = 1
        c_D1 = math.sqrt(g11) / (2.0 * q)
        c_Wp1 = alW * (g11 * p1_b / q) * (e_p + e)
        c_Wm1 = alW * (g11 * p1_b / q) * (e_m + e)
        h2_d1 = alW * (2.0 * e * (g11 / (q * q)) + 4.0 * ((g11 * p1_b / q) ** 2))
        tr_q2_1 = 8.0 * w * h2_d1 + 8.0 * (2.0 * c_D1 * c_D1 + c_Wp1 ** 2 + c_Wm1 ** 2)
        tr_q1_1 = 4.0 * (
            (2.0 * c_D1 * math.sqrt(g11) * p1_b + c_Wp1 * (w + w_p)) ** 2
            + (c_D1 * (w - w_p)) ** 2
            + (c_Wp1 * q) ** 2
            + (c_D1 * q) ** 2
        )
        acc1 -= float(np.sum(d1_f * tr_q2_1 + 2.0 * tr_q1_1 * dd_f))

        # pol = 3
        c_D3 = math.sqrt(g33) / (2.0 * q)
        c_Wp3 = alW * (g33 * p3_b / q) * (e_p + e)
        c_Wm3 = alW * (g33 * p3_b / q) * (e_m + e)
        h2_d3 = alW * (2.0 * e * (g33 / (q * q)) + 4.0 * ((g33 * p3_b / q) ** 2))
        tr_q2_3 = 8.0 * w * h2_d3 + 8.0 * (2.0 * c_D3 * c_D3 + c_Wp3 ** 2 + c_Wm3 ** 2)
        tr_q1_3 = 4.0 * (
            (2.0 * c_D3 * math.sqrt(g33) * p3_b + c_Wp3 * (w + w_p)) ** 2
            + (c_D3 * (w - w_p)) ** 2
            + (c_Wp3 * q) ** 2
            + (c_D3 * q) ** 2
        )
        acc3 -= float(np.sum(d1_f * tr_q2_3 + 2.0 * tr_q1_3 * dd_f))
    return acc1, acc3


def _cont_smooth_vr2_ferm_single_twist(
    L: float, m_val: float, a_cut: float, ell_w: float, r_w: float, s_strain: float, tw: list[float], n_max: int = 5
) -> tuple[float, float]:
    """Exact smooth fixed-ell_W VR2 Wilson fermion continuum Z_1, Z_3 via shared fiber kernel."""
    q = 2.0 * math.pi / L
    Vol = L ** 5
    g11 = math.exp(-2.0 * s_strain)
    g33 = math.exp(+2.0 * s_strain)
    alW = 0.25 * r_w * (ell_w ** 3)
    idx = np.arange(-n_max, n_max + 1, dtype=np.float64)
    p_ax = [(2.0 * math.pi * idx + tw[mu]) / L for mu in range(5)]
    e_perp = (
        (p_ax[0] ** 2)[:, None, None, None]
        + g11 * (p_ax[1] ** 2)[None, :, None, None]
        + g33 * (p_ax[3] ** 2)[None, None, :, None]
        + (p_ax[4] ** 2)[None, None, None, :]
    )
    acc1, acc3 = _smooth_vr2_ferm_fiber_eval(
        e_perp,
        p_ax[1][None, :, None, None],
        p_ax[3][None, None, :, None],
        p_ax[2],
        q,
        g11,
        g33,
        m_val,
        a_cut,
        alW,
    )
    return float(acc1 / Vol), float(acc3 / Vol)


def _independent_vr2_fourier_block_check(
    L: float, m_val: float, a_cut: float, r_w: float, ell_w_vals: list[float], s_strain: float = 0.05
) -> dict[str, Any]:
    """
    Independent 1D Fourier-block matrix SVD check directly coupled to the production
    `_smooth_vr2_ferm_fiber_eval` kernel across every tested ell_W, both twists (001, 111),
    and both polarizations.
    """
    q = 2.0 * math.pi / L
    M_cut = 6
    n2_vals = np.arange(-M_cut, M_cut + 1, dtype=np.float64)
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
    g_inv = np.array([1.0, math.exp(-2.0 * s_strain), 1.0, math.exp(+2.0 * s_strain), 1.0], dtype=np.float64)

    fibers = [
        ("001_fiber", _twist_bits_to_vec("001"), [0, 1, -1, 0]),
        ("111_fiber", _twist_bits_to_vec("111"), [0, 1, -1, 0]),
    ]
    max_rel_err = 0.0
    cases: list[dict[str, Any]] = []
    for ell_w in ell_w_vals:
        alW = 0.25 * r_w * (ell_w ** 3)
        for label, tw, n_perp in fibers:
            p0 = (2.0 * math.pi * n_perp[0] + tw[0]) / L
            p1 = (2.0 * math.pi * n_perp[1] + tw[1]) / L
            p3 = (2.0 * math.pi * n_perp[2] + tw[3]) / L
            p4 = (2.0 * math.pi * n_perp[3] + tw[4]) / L
            p2_vec = (2.0 * math.pi * n2_vals + tw[2]) / L
            e_perp = float(g_inv[0] * p0 ** 2 + g_inv[1] * p1 ** 2 + g_inv[3] * p3 ** 2 + g_inv[4] * p4 ** 2)

            z_an1, z_an3 = _smooth_vr2_ferm_fiber_eval(
                np.array([e_perp]), np.array([p1]), np.array([p3]), p2_vec,
                q, float(g_inv[1]), float(g_inv[3]), m_val, a_cut, alW,
            )

            def _fiber_ferm_gamma(pol_axis: int, f_val: float) -> float:
                p_pol = p1 if pol_axis == 1 else p3
                gii = float(g_inv[pol_axis])
                B_mat = np.diag(e_perp + p2_vec ** 2).astype(np.complex128)
                if f_val != 0.0:
                    B_mat = B_mat + gii * ((-2.0 * p_pol * f_val / q) * S_mat + ((f_val / q) ** 2) * S2_mat)
                H_mat = m_val * np.eye(4 * dim, dtype=np.complex128) + alW * np.kron(B_mat @ B_mat, I4)
                P_diag = [
                    math.sqrt(g_inv[0]) * p0 * np.eye(dim, dtype=np.complex128),
                    math.sqrt(g_inv[1]) * (p1 * np.eye(dim, dtype=np.complex128) - ((f_val / q) * S_mat if pol_axis == 1 else 0.0)),
                    np.diag(p2_vec).astype(np.complex128),
                    math.sqrt(g_inv[3]) * (p3 * np.eye(dim, dtype=np.complex128) - ((f_val / q) * S_mat if pol_axis == 3 else 0.0)),
                    math.sqrt(g_inv[4]) * p4 * np.eye(dim, dtype=np.complex128),
                ]
                for mu in range(5):
                    H_mat = H_mat + 1.0j * np.kron(P_diag[mu], eng.GAM5[mu])
                sv = np.maximum(sla.svdvals(H_mat, check_finite=False), 1e-15)
                return float(np.sum(sps.k0(2.0 * a_cut * sv)))

            g0 = _fiber_ferm_gamma(1, 0.0)
            for pol, z_an in ((1, z_an1), (3, z_an3)):
                z_fd = 4.0 * float(
                    np.dot(w_t2, [g0, _fiber_ferm_gamma(pol, 0.5 * h_fd), _fiber_ferm_gamma(pol, h_fd), _fiber_ferm_gamma(pol, 2.0 * h_fd)])
                )
                rel = _require_finite(abs(z_fd - z_an) / max(abs(z_an), 1e-30), f"block_rel_{ell_w}_{label}_{pol}")
                max_rel_err = max(max_rel_err, rel)
                cases.append({
                    "ell_W": float(ell_w), "fiber": label, "pol": int(pol),
                    "z_fd": float(z_fd), "z_an": float(z_an), "rel_err": float(rel),
                })

    return {"s_strain": float(s_strain), "max_rel_err": float(max_rel_err), "cases": cases}


def compute_continuum_references(n_grid: tuple[int, ...] = N_GRID) -> dict[str, Any]:
    """
    Compute and verify minimal paired continuum (including all 8 scalar twists at s=0
    and independent direct-sum normalization check) AND separate smooth VR2 continuum rows
    for every distinct ell_W across N_GRID.
    """
    # 1. Derivative audit
    x_t = np.array([0.0625, 0.5, 2.0, 8.0], dtype=np.float64)
    p0, d1, d2 = _k0_phi_d1_d2(x_t, A_CUT)
    e1, e2 = 1e-6 * x_t, 1e-4 * x_t
    pp1, d1p, _ = _k0_phi_d1_d2(x_t + e1, A_CUT)
    pm1, d1m, _ = _k0_phi_d1_d2(x_t - e1, A_CUT)
    pp2, _, _ = _k0_phi_d1_d2(x_t + e2, A_CUT)
    pm2, _, _ = _k0_phi_d1_d2(x_t - e2, A_CUT)
    deriv_err = _require_finite(
        max(
            float(np.max(np.abs(d1 - (pp1 - pm1) / (2.0 * e1)) / np.abs(d1))),
            float(np.max(np.abs(d2 - (d1p - d1m) / (2.0 * e1)) / np.abs(d2))),
            float(np.max(np.abs(d2 - (pp2 - 2.0 * p0 + pm2) / (e2 * e2)) / np.abs(d2))),
        ),
        "k0_deriv_err",
    )

    # 2. Proper-time convergence (160 vs 224) & independent direct-sum normalization check
    quad_conv = 0.0
    norm_chk_bos = 0.0
    norm_chk_tot = 0.0
    norm_chk_bos_prod = 0.0
    norm_chk_tot_prod = 0.0
    for lbl in SCREEN_TWISTS:
        tw = _twist_bits_to_vec(lbl)
        t1_a, t3_a = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, D_STRAIN, tw, n_quad=160)
        t1_b, t3_b = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, D_STRAIN, tw, n_quad=224)
        b1_a, b3_a = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, D_STRAIN, tw, n_quad=160)
        b1_b, b3_b = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, D_STRAIN, tw, n_quad=224)
        quad_conv = max(
            quad_conv,
            abs(t1_a - t1_b) / abs(t1_b), abs(t3_a - t3_b) / abs(t3_b),
            abs(b1_a - b1_b) / abs(b1_b), abs(b3_a - b3_b) / abs(b3_b),
        )
        nc_hi = _independent_minimal_direct_sum_check(L_BOX, M_VAL, 2.5 * A_CUT, tw, n_max=7)
        norm_chk_bos = max(norm_chk_bos, nc_hi["z_bos_dir_vs_pt_rel"])
        norm_chk_tot = max(norm_chk_tot, nc_hi["z_tot_dir_vs_pt_rel"])
        nc_pr = _independent_minimal_direct_sum_check(L_BOX, M_VAL, A_CUT, tw, n_max=7)
        norm_chk_bos_prod = max(norm_chk_bos_prod, nc_pr["z_bos_dir_vs_pt_rel"])
        norm_chk_tot_prod = max(norm_chk_tot_prod, nc_pr["z_tot_dir_vs_pt_rel"])

    # 3. Minimal paired continuum (001, 111 across strains + all 8 scalar twists at s=0)
    min_by_tw: dict[str, Any] = {}
    max_min_log_err = 0.0
    bos_cache: dict[tuple[str, str], tuple[float, float]] = {}
    for lbl in SCREEN_TWISTS:
        tw = _twist_bits_to_vec(lbl)
        per_s: dict[str, Any] = {}
        for s in STRAINS:
            sk = _skey(s)
            t1, t3 = _cont_minimal_tot_single_twist(L_BOX, M_VAL, A_CUT, s, tw)
            b1, b3 = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, s, tw)
            bos_cache[(lbl, sk)] = (b1, b3)
            f1, f3 = t1 - b1, t3 - b3
            max_min_log_err = max(max_min_log_err, abs(math.log(t3 / t1) - 4.0 * s))
            per_s[sk] = {
                "bos": {"Z_1": b1, "Z_3": b3, "E": _signed_E(b1, b3, s)},
                "ferm": {"Z_1": f1, "Z_3": f3, "E": _signed_E(f1, f3, s)},
                "tot": {"Z_1": t1, "Z_3": t3, "E": _signed_E(t1, t3, s)},
            }
        rp = math.log(per_s["+0.050"]["tot"]["Z_3"] / per_s["+0.050"]["tot"]["Z_1"])
        rm = math.log(per_s["-0.050"]["tot"]["Z_3"] / per_s["-0.050"]["tot"]["Z_1"])
        min_by_tw[lbl] = {
            "per_strain": per_s,
            "slope": float((rp - rm) / (2.0 * D_STRAIN)),
            "Z_0": {sp: float(0.5 * (per_s["+0.000"][sp]["Z_1"] + per_s["+0.000"][sp]["Z_3"])) for sp in SECTORS},
            "D_signed": {
                sp: float((per_s["+0.050"][sp]["E"] - per_s["-0.050"][sp]["E"]) / (2.0 * D_STRAIN)) for sp in SECTORS
            },
        }
    scalar_s0_all8: dict[str, float] = {}
    for lbl in ALL_TWISTS:
        b1, b3 = _cont_bos_single_twist(L_BOX, M_VAL, A_CUT, 0.0, _twist_bits_to_vec(lbl))
        scalar_s0_all8[lbl] = float(0.5 * (b1 + b3))
    scalar_s0_all8_mean = float(np.mean(list(scalar_s0_all8.values())))

    # 4. Separate smooth VR2 continuum row for every (N, branch) ell_W
    distinct_ellw = sorted({_ell_w_for_branch(n, br) for n in n_grid for br in BRANCHES})
    vr2_nmax_rel = 0.0
    vr2_by_ellw: dict[str, Any] = {}
    for ell_w in distinct_ellw:
        ekey = f"{ell_w:.6f}"
        by_tw: dict[str, Any] = {}
        for lbl in SCREEN_TWISTS:
            tw = _twist_bits_to_vec(lbl)
            per_s = {}
            for s in STRAINS:
                sk = _skey(s)
                b1, b3 = bos_cache[(lbl, sk)]
                vf1, vf3 = _cont_smooth_vr2_ferm_single_twist(L_BOX, M_VAL, A_CUT, ell_w, R_W, s, tw, n_max=5)
                if abs(s) > 1e-12:
                    vf1_6, vf3_6 = _cont_smooth_vr2_ferm_single_twist(L_BOX, M_VAL, A_CUT, ell_w, R_W, s, tw, n_max=6)
                    vr2_nmax_rel = max(
                        vr2_nmax_rel,
                        abs(vf1 - vf1_6) / max(abs(vf1_6), 1e-30),
                        abs(vf3 - vf3_6) / max(abs(vf3_6), 1e-30),
                    )
                vt1, vt3 = b1 + vf1, b3 + vf3
                per_s[sk] = {
                    "bos": {"Z_1": b1, "Z_3": b3, "E": _signed_E(b1, b3, s)},
                    "ferm": {"Z_1": vf1, "Z_3": vf3, "E": _signed_E(vf1, vf3, s)},
                    "tot": {"Z_1": vt1, "Z_3": vt3, "E": _signed_E(vt1, vt3, s)},
                }
            rp = math.log(per_s["+0.050"]["tot"]["Z_3"] / per_s["+0.050"]["tot"]["Z_1"])
            rm = math.log(per_s["-0.050"]["tot"]["Z_3"] / per_s["-0.050"]["tot"]["Z_1"])
            by_tw[lbl] = {
                "per_strain": per_s,
                "slope": float((rp - rm) / (2.0 * D_STRAIN)),
                "Z_0": {sp: float(0.5 * (per_s["+0.000"][sp]["Z_1"] + per_s["+0.000"][sp]["Z_3"])) for sp in SECTORS},
                "D_signed": {
                    sp: float((per_s["+0.050"][sp]["E"] - per_s["-0.050"][sp]["E"]) / (2.0 * D_STRAIN)) for sp in SECTORS
                },
            }
        delta_sm = float(by_tw["111"]["slope"] - by_tw["001"]["slope"])
        vr2_by_ellw[ekey] = {"ell_W": float(ell_w), "by_twist": by_tw, "Delta_111_minus_001": delta_sm}

    vr2_block_chk = _independent_vr2_fourier_block_check(L_BOX, M_VAL, A_CUT, R_W, distinct_ellw, D_STRAIN)

    # Cross-check scaled rows against GPT Pro's §2 table
    gpt_diffs: dict[str, float] = {}
    for n_val in n_grid:
        if n_val in GPT_SMOOTH_VR2_TABLE:
            ek = f"{_ell_w_for_branch(n_val, 'scaled'):.6f}"
            row = vr2_by_ellw[ek]
            ref = GPT_SMOOTH_VR2_TABLE[n_val]
            gpt_diffs[f"N{n_val}_S001"] = abs(row["by_twist"]["001"]["slope"] - ref["S_001"])
            gpt_diffs[f"N{n_val}_S111"] = abs(row["by_twist"]["111"]["slope"] - ref["S_111"])
            gpt_diffs[f"N{n_val}_Delta"] = abs(row["Delta_111_minus_001"] - ref["Delta"])
    max_gpt_diff = float(max(gpt_diffs.values())) if gpt_diffs else 0.0

    if (
        deriv_err > 1e-6
        or quad_conv > 1e-11
        or norm_chk_bos > 1e-10
        or norm_chk_tot > 1e-10
        or norm_chk_bos_prod > 1e-3
        or norm_chk_tot_prod > 1e-4
        or max_min_log_err > 1e-12
        or vr2_nmax_rel > 1e-11
        or vr2_block_chk["max_rel_err"] > 1e-6
        or max_gpt_diff > 1e-4
    ):
        raise ArithmeticError(
            f"Continuum audit failed: deriv={deriv_err:.2e} quad={quad_conv:.2e} "
            f"norm_hi=({norm_chk_bos:.2e},{norm_chk_tot:.2e}) norm_prod=({norm_chk_bos_prod:.2e},{norm_chk_tot_prod:.2e}) "
            f"min_log={max_min_log_err:.2e} nmax={vr2_nmax_rel:.2e} block={vr2_block_chk['max_rel_err']:.2e} gpt={max_gpt_diff:.2e}"
        )

    return {
        "k0_deriv_fd_rel_err": float(deriv_err),
        "proper_time_quad_rel_160_vs_224": float(quad_conv),
        "minimal_direct_sum_bos_rel_err": float(norm_chk_bos),
        "minimal_direct_sum_tot_rel_err": float(norm_chk_tot),
        "minimal_direct_sum_prod_bos_rel_err": float(norm_chk_bos_prod),
        "minimal_direct_sum_prod_tot_rel_err": float(norm_chk_tot_prod),
        "minimal_max_log_ratio_err": float(max_min_log_err),
        "vr2_ferm_nmax_rel_5_vs_6": float(vr2_nmax_rel),
        "vr2_fourier_block_check": vr2_block_chk,
        "vr2_max_abs_diff_vs_gpt_table": max_gpt_diff,
        "vr2_diffs_vs_gpt_table": gpt_diffs,
        "minimal_paired": {
            "by_twist": min_by_tw,
            "Delta_111_minus_001": float(min_by_tw["111"]["slope"] - min_by_tw["001"]["slope"]),
            "scalar_Z0_all8_twists": scalar_s0_all8,
            "scalar_Z0_all8_mean": scalar_s0_all8_mean,
        },
        "smooth_vr2_by_ellW": vr2_by_ellw,
    }


# ==============================================================================
# 2. EXACT 5D-SIMPLEX LLOYD STEP, REWRAP-INVARIANT FLIPS, & GEOMETRY AUDITS
# ==============================================================================


def _householder_null_5d(n_hat: np.ndarray) -> np.ndarray:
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
            u = verts @ plane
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
    rel_site_wrap: np.ndarray,
    ref_label: str,
) -> dict[str, Any]:
    k0 = _canonical_face_keys(faces_ref, None)
    k1 = _canonical_face_keys(faces_cur, rel_site_wrap)
    shared = k0 & k1
    added = k1 - k0
    removed = k0 - k1
    return {
        "n_ref": int(len(k0)),
        "n_cur": int(len(k1)),
        "n_shared": int(len(shared)),
        "n_added": int(len(added)),
        "n_removed": int(len(removed)),
        "flip_fraction": float((len(added) + len(removed)) / (2.0 * max(len(k0), 1))),
        "rewrap_invariant": True,
        "ref_label": ref_label,
    }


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
# 3. READ-ONLY MULTI-ELL_W ANALYTIC VR2 HESSIAN & SCALAR-ONLY 8-TWIST KERNEL
# ==============================================================================


def _build_strained_gauge_path_fn(s_strain: float, pol_axis: int) -> Any:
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


def _spectral_weights(ev: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    _require_finite_array(ev, "eigenvalues")
    if float(np.min(ev)) <= 0.0:
        raise ArithmeticError(f"Nonpositive eigenvalue in spectral weights: min={float(np.min(ev)):.3e}")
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
    _require_finite_array(d1_k, "d1_k")
    _require_finite_array(dd_k, "dd_k")
    return {"K0_fixed": (d1_k, dd_k), "log": (d1_l, dd_l)}


def _eval_vr2_analytic_multi_ellw(
    g_base: eng.PreparedOpticalGraph,
    phi_edges_map: dict[str, np.ndarray],
    tw: list[float],
    ell_branches: list[tuple[str, float]],
    *,
    simulate_aliasing_bug: bool = False,
    verify_readonly_locks: bool = False,
) -> dict[str, dict[str, dict[str, dict[str, float]]]]:
    """
    Exact zero-amplitude quadratic Hessian for VR2 evaluated across one or more
    (branch_name, ell_W) pairs sharing the exact same Voronoi operators (B, D, eB, UB).

    Protection against GPT Pro §4 aliasing bug:
      - All shared derivative arrays (D0, D1, D2, B0sq, B10, B20) are explicitly locked
        read-only via `.setflags(write=False)`.
      - Every branch allocates fresh H0, H1, H2 copies and recomputes its own spinor
        eigensystem (eQ, UQ).
      - `simulate_aliasing_bug=True` is ONLY for the paired MUST-FAIL control demonstrating
        that mutating D1 in-place across branches is caught loudly.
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

    B0, D0 = _build_B_and_D(t0, include_diag=True)
    B0sq = _zmm(B0, B0)
    MB0 = B0 + (M_VAL * M_VAL) * np.eye(n, dtype=np.complex128)
    eB, UB = sla.eigh(0.5 * (MB0 + MB0.conj().T), check_finite=False)
    wB = _spectral_weights(eB)

    if not simulate_aliasing_bug:
        D0.setflags(write=False)
        B0sq.setflags(write=False)

    pol_shared: dict[str, dict[str, Any]] = {}
    for lbl, phi_e in phi_edges_map.items():
        t1 = (1.0j * phi_e) * t0
        t2 = -(phi_e * phi_e) * t0
        B1, D1 = _build_B_and_D(t1, include_diag=False)
        B2, D2 = _build_B_and_D(t2, include_diag=False)
        B10 = _zmm(B1, B0) + _zmm(B0, B1)
        B20 = _zmm(B2, B0) + 2.0 * _zmm(B1, B1) + _zmm(B0, B2)
        B1_t = _zmm(UB, _zmm(B1, UB), trans_a=2)
        B2_diag = np.einsum("ij,ij->j", UB.conj(), _zmm(B2, UB)).real
        B1_abs2 = B1_t.real ** 2 + B1_t.imag ** 2

        zb_by_reg: dict[str, float] = {}
        for rn in REGS:
            wb1, wbd = wB[rn]
            tr2_b = float(np.dot(wb1, B2_diag) + np.sum(wbd * B1_abs2))
            zb_by_reg[rn] = _require_finite(2.0 * (2.0 / Vol) * tr2_b, f"zb_{lbl}_{rn}")

        if not simulate_aliasing_bug:
            D1.setflags(write=False)
            D2.setflags(write=False)
            B10.setflags(write=False)
            B20.setflags(write=False)
            if verify_readonly_locks:
                for arr_name, arr_ref in (
                    ("D0", D0), ("B0sq", B0sq), ("D1", D1), ("D2", D2), ("B10", B10), ("B20", B20)
                ):
                    blocked = False
                    try:
                        arr_ref[0, 0] += 0.0
                    except ValueError:
                        blocked = True
                    if not blocked:
                        raise ArithmeticError(f"Production shared array {arr_name} is NOT read-only locked")

        pol_shared[lbl] = {"D1": D1, "D2": D2, "B10": B10, "B20": B20, "zb": zb_by_reg}

    out_by_branch: dict[str, dict[str, dict[str, dict[str, float]]]] = {}
    for bname, ell_w in ell_branches:
        c_fac = 0.25 * R_W * (float(ell_w) ** 3)
        H0 = D0.copy()
        lap0 = c_fac * B0sq
        for r_i in range(4):
            H0[r_i::4, r_i::4] += lap0
        H0.flat[:: 4 * n + 1] += M_VAL
        Q0 = _zmm(H0, H0, trans_a=2)
        eQ, UQ = sla.eigh(0.5 * (Q0 + Q0.conj().T), check_finite=False)
        wQ = _spectral_weights(eQ)
        V0 = _zmm(H0, UQ)

        out_b: dict[str, dict[str, dict[str, float]]] = {}
        for lbl, sd in pol_shared.items():
            if simulate_aliasing_bug:
                H1 = sd["D1"]  # deliberate in-place mutation for MUST-FAIL test ONLY
                H2 = sd["D2"]
            else:
                H1 = sd["D1"].copy()
                H2 = sd["D2"].copy()
            lap1 = c_fac * sd["B10"]
            lap2 = c_fac * sd["B20"]
            for r_i in range(4):
                H1[r_i::4, r_i::4] += lap1
                H2[r_i::4, r_i::4] += lap2

            V1 = _zmm(H1, UQ)
            V2 = _zmm(H2, UQ)
            M10 = _zmm(V1, V0, trans_a=2)
            Q1_t = M10 + M10.conj().T
            Q2_diag = (
                2.0 * np.einsum("ij,ij->j", V2.conj(), V0).real
                + 2.0 * np.sum(V1.real ** 2 + V1.imag ** 2, axis=0)
            )
            Q1_abs2 = Q1_t.real ** 2 + Q1_t.imag ** 2

            out_b[lbl] = {}
            for rn in REGS:
                wq1, wqd = wQ[rn]
                tr2_q = float(np.dot(wq1, Q2_diag) + np.sum(wqd * Q1_abs2))
                zb = sd["zb"][rn]
                zf = _require_finite(2.0 * (-0.5 / Vol) * tr2_q, f"zf_{bname}_{lbl}_{rn}")
                out_b[lbl][rn] = {"bos": zb, "ferm": zf, "tot": _require_finite(zb + zf, f"ztot_{bname}_{lbl}_{rn}")}
        out_by_branch[bname] = out_b
    return out_by_branch


def _eval_scalar_only_twists(
    g_base: eng.PreparedOpticalGraph,
    phi_edges_map: dict[str, np.ndarray],
    twist_labels: tuple[str, ...],
) -> dict[str, dict[str, dict[str, float]]]:
    """
    Fast scalar-only N x N exact quadratic Hessian evaluator for preserving all 8 scalar
    twists at s = 0 without building any 4N x 4N spinor eigensystem.
    """
    n = g_base.pts.shape[0]
    Vol = g_base.volume
    i_idx = g_base.payload["i"]
    j_idx = g_base.payload["j"]
    cond = g_base.payload["cond"]
    vol = g_base.payload["cell_vol"]
    n_wrap = g_base.payload["n_wrap"]
    inv_sqv = 1.0 / np.sqrt(vol[i_idx] * vol[j_idx])
    diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol

    def _build_B(t_vec: np.ndarray, include_diag: bool) -> np.ndarray:
        W_sc = np.zeros((n, n), dtype=np.complex128)
        np.add.at(W_sc, (i_idx, j_idx), cond * t_vec)
        B = -W_sc - W_sc.conj().T
        if include_diag:
            B[np.arange(n), np.arange(n)] += diag_cond
        return B

    out: dict[str, dict[str, dict[str, float]]] = {}
    for tw_lbl in twist_labels:
        tw_arr = np.asarray(_twist_bits_to_vec(tw_lbl), dtype=np.float64)
        t0 = np.exp(-1.0j * (n_wrap @ tw_arr)) * inv_sqv
        B0 = _build_B(t0, include_diag=True)
        MB0 = B0 + (M_VAL * M_VAL) * np.eye(n, dtype=np.complex128)
        eB, UB = sla.eigh(0.5 * (MB0 + MB0.conj().T), check_finite=False)
        wB = _spectral_weights(eB)

        rec_tw: dict[str, dict[str, float]] = {rn: {} for rn in REGS}
        for pol_lbl, phi_e in phi_edges_map.items():
            B1 = _build_B((1.0j * phi_e) * t0, include_diag=False)
            B2 = _build_B(-(phi_e * phi_e) * t0, include_diag=False)
            B1_t = _zmm(UB, _zmm(B1, UB), trans_a=2)
            B2_diag = np.einsum("ij,ij->j", UB.conj(), _zmm(B2, UB)).real
            B1_abs2 = B1_t.real ** 2 + B1_t.imag ** 2
            zkey = "Z_1" if pol_lbl == "pol1" else "Z_3"
            for rn in REGS:
                wb1, wbd = wB[rn]
                tr2_b = float(np.dot(wb1, B2_diag) + np.sum(wbd * B1_abs2))
                rec_tw[rn][zkey] = _require_finite(2.0 * (2.0 / Vol) * tr2_b, f"sc_{tw_lbl}_{rn}_{zkey}")
        for rn in REGS:
            z1, z3 = rec_tw[rn]["Z_1"], rec_tw[rn]["Z_3"]
            rec_tw[rn]["Z_avg"] = float(0.5 * (z1 + z3))
            rec_tw[rn]["E"] = _signed_E(z1, z3, 0.0)
        out[tw_lbl] = rec_tw
    return out


def _eval_mesh_screen_vr2(
    pts: np.ndarray,
    s_strain: float,
    faces: dict[str, Any],
    n_sites: int,
    *,
    include_all8_scalar_s0: bool = False,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """
    Evaluate twists `001` and `111` for BOTH `fixed` and `scaled` Wilson branches on one
    physical mesh, optionally plus all 8 scalar-only twists at s = 0.
    """
    Ls = _box_Ls(s_strain)
    be1 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ELL_W_BASE, r_W=R_W,
        gauge_path_kind="p58h2b_pol1",
        gauge_path_fn=_build_strained_gauge_path_fn(s_strain, 1),
        allow_provisional_ops=True,
    )
    be3 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ELL_W_BASE, r_W=R_W,
        gauge_path_kind="p58h2b_pol3",
        gauge_path_fn=_build_strained_gauge_path_fn(s_strain, 3),
        allow_provisional_ops=True,
    )
    g1 = be1.prepare_graph(pts, Ls, wave_plane="F01_F21", harmonic_h=1, faces=faces)
    g3 = be3.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)
    phi_map = {"pol1": g1.payload["th_g"], "pol3": g3.payload["th_g"]}

    ell_fixed = _ell_w_for_branch(n_sites, "fixed")
    ell_scaled = _ell_w_for_branch(n_sites, "scaled")
    # Even at N=144 where ell_fixed == ell_scaled, evaluate both explicitly to test coincidence
    ell_branches = [("fixed", ell_fixed), ("scaled", ell_scaled)]

    by_branch: dict[str, Any] = {br: {} for br in BRANCHES}
    for tw_lbl in SCREEN_TWISTS:
        tw = _twist_bits_to_vec(tw_lbl)
        res = _eval_vr2_analytic_multi_ellw(g1, phi_map, tw, ell_branches)
        for br in BRANCHES:
            rec_tw: dict[str, Any] = {}
            for rn in REGS:
                rec_tw[rn] = {}
                for sp in SECTORS:
                    z1 = res[br]["pol1"][rn][sp]
                    z3 = res[br]["pol3"][rn][sp]
                    rec_tw[rn][sp] = {"Z_1": z1, "Z_3": z3, "E": _signed_E(z1, z3, s_strain)}
            by_branch[br][tw_lbl] = rec_tw

    scalar_all8 = None
    if include_all8_scalar_s0:
        if abs(s_strain) > 1e-12:
            raise ValueError("include_all8_scalar_s0 is only valid at s_strain == 0.0")
        t_sc0 = time.monotonic()
        sc_data = _eval_scalar_only_twists(g1, phi_map, ALL_TWISTS)
        sc_wall = float(time.monotonic() - t_sc0)
        # Cross-check scalar-only 001 & 111 against full multi-ellW evaluator
        max_sc_chk = 0.0
        for tw_lbl in SCREEN_TWISTS:
            for rn in REGS:
                for zk in ("Z_1", "Z_3"):
                    d_sc = abs(sc_data[tw_lbl][rn][zk] - by_branch["fixed"][tw_lbl][rn]["bos"][zk])
                    max_sc_chk = max(max_sc_chk, d_sc)
        if max_sc_chk > 1e-13:
            raise ArithmeticError(f"Scalar-only 8-twist evaluator disagrees with full evaluator: {max_sc_chk:.3e}")
        scalar_all8 = {
            "wall_seconds": sc_wall,
            "max_diff_vs_full_001_111": float(max_sc_chk),
            "by_twist": sc_data,
        }
    return by_branch, scalar_all8



# ==============================================================================
# 4. HARDENED CONTROLS (C1 ALIASING/ORDER, C2 1<->3 AXIS-SWAP, C3 FD/GAUGE/EVEN)
# ==============================================================================


def _extract_fd_nested_for_ellw(
    be: eng.VoronoiFVMOpticalBackend,
    g: eng.PreparedOpticalGraph,
    tw: list[float],
) -> dict[str, dict[str, dict[str, float]]]:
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
        _require_finite_array(res.eB, "fd_eB")
        _require_finite_array(res.eQ, "fd_eQ")
        for rn, pfn in (("K0_fixed", phi_k0), ("log", phi_log)):
            sb = _require_finite(2.0 * float(np.sum(pfn(res.eB))) / Vol, f"fd_sb_{rn}_{rtag}")
            sf = _require_finite(-0.5 * float(np.sum(pfn(res.eQ))) / Vol, f"fd_sf_{rn}_{rtag}")
            raw[rn]["bos"][rtag] = sb
            raw[rn]["ferm"][rtag] = sf
            raw[rn]["tot"][rtag] = _require_finite(sb + sf, f"fd_st_{rn}_{rtag}")

    V4 = np.array(
        [[1.0, 1.0, 1.0, 1.0], [0.0, 0.25, 1.0, 4.0], [0.0, 1.0 / 16.0, 1.0, 16.0], [0.0, 1.0 / 64.0, 1.0, 64.0]],
        dtype=np.float64,
    )
    w_unit = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0]))
    out: dict[str, dict[str, dict[str, float]]] = {}
    for rn in REGS:
        out[rn] = {}
        for sp in SECTORS:
            vp = np.array([raw[rn][sp]["0"], raw[rn][sp]["r1"], raw[rn][sp]["r2"], raw[rn][sp]["r3"]], dtype=np.float64)
            vc = np.array([raw[rn][sp]["0"], raw[rn][sp]["r0"], raw[rn][sp]["r1"], raw[rn][sp]["r2"]], dtype=np.float64)
            zp = _require_finite(4.0 * float(np.dot(w_unit, vp) / (H_FD_PRIMARY ** 2)), f"fd_zp_{rn}_{sp}")
            zc = _require_finite(4.0 * float(np.dot(w_unit, vc) / (H_FD_CHECK ** 2)), f"fd_zc_{rn}_{sp}")
            abs_d = _require_finite(abs(zp - zc), f"fd_abs_{rn}_{sp}")
            rel = _require_finite(abs_d / max(abs(zc), 1e-30), f"fd_rel_{rn}_{sp}")
            out[rn][sp] = {"Z_primary": zp, "Z_check": zc, "step_abs_diff": abs_d, "step_rel_diff": rel}
    return out


def _quarter_turn_1_3_swap(pts: np.ndarray, Ls: tuple[float, ...]) -> tuple[np.ndarray, tuple[float, ...]]:
    """
    Proper det = +1 quarter-turn in the (1, 3) plane:
      x'_0 = x_0, x'_1 = (L_3 - x_3) mod L_3, x'_2 = x_2, x'_3 = x_1, x'_4 = x_4,
    mapping box L(s) = (L, L_1, L, L_3, L) -> L(-s) = (L, L_3, L, L_1, L).
    """
    pts_a = np.asarray(pts, dtype=np.float64)
    L1, L3 = float(Ls[1]), float(Ls[3])
    pts_sw = np.empty_like(pts_a)
    pts_sw[:, 0] = pts_a[:, 0]
    x1p = np.mod(L3 - pts_a[:, 3], L3)
    pts_sw[:, 1] = np.where(x1p >= L3, 0.0, x1p)
    pts_sw[:, 2] = pts_a[:, 2]
    x3p = np.mod(pts_a[:, 1], L1)
    pts_sw[:, 3] = np.where(x3p >= L1, 0.0, x3p)
    pts_sw[:, 4] = pts_a[:, 4]
    Ls_sw = (float(Ls[0]), L3, float(Ls[2]), L1, float(Ls[4]))
    return pts_sw, Ls_sw


EXPECTED_C1_SPECS: dict[str, dict[str, Any]] = {
    "n144_s0_fresh_p05_s_p05": {"N": 144, "s": +0.05, "expect_coincident": True},
    "n288_s0_fresh_p05_s_p05": {"N": 288, "s": +0.05, "expect_coincident": False},
}

EXPECTED_C2_SPECS: dict[str, dict[str, Any]] = {
    "n144_s0_fresh_p05_s_p05_diag": {"N": 144, "prep_s": +0.05, "readout_s": +0.05},
    "n288_s0_fresh_p05_s_m05_offdiag": {"N": 288, "prep_s": +0.05, "readout_s": -0.05},
}

EXPECTED_C3_SPECS: dict[str, dict[str, Any]] = {
    "n144_s0_fresh_p05_s_p05": {
        "N": 144, "s": +0.05, "twists": ("001", "111"), "branches": ("fixed",),
        "run_fd_gauge": True, "run_evenness": True,
    },
    "n144_fresh0_fresh_m05_s_m05": {
        "N": 144, "s": -0.05, "twists": ("001", "111"), "branches": ("fixed",),
        "run_fd_gauge": True, "run_evenness": True,
    },
    "n288_s0_fresh_p05_s_p05": {
        "N": 288, "s": +0.05, "twists": ("001", "111"), "branches": ("fixed", "scaled"),
        "run_fd_gauge": True, "run_evenness": True,
    },
    "n288_s0_fresh_p05_s_m05": {
        "N": 288, "s": -0.05, "twists": ("001", "111"), "branches": ("fixed", "scaled"),
        "run_fd_gauge": False, "run_evenness": False,
    },
}


def _run_c1_branch_isolation_control(c1_meshes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """
    C1: Shared-array read-only lock, branch order-independence (fixed-first, scaled-first,
    separate calls), scalar independence across ell_W, N=144 exact coincidence, and
    deliberate mutated-derivative MUST-FAIL check (GPT Pro §4).
    """
    max_order_diff = 0.0
    max_sep_diff = 0.0
    max_scalar_branch_diff = 0.0
    max_n144_coinc_diff = 0.0
    aliasing_bug_ferm_diff = 0.0
    readonly_lock_raised = False
    readonly_locked_arrays: list[str] = ["D0", "B0sq", "D1", "D2", "B10", "B20"]
    cases: list[dict[str, Any]] = []

    for cname, rec in c1_meshes.items():
        n_val = int(rec["N"])
        s_val = float(rec["s"])
        pts = np.asarray(rec["pts"], dtype=np.float64)
        Ls = _box_Ls(s_val)
        faces = _build_voronoi_faces_fast(pts, Ls)
        be1 = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W_BASE, r_W=R_W, gauge_path_kind="c1_pol1",
            gauge_path_fn=_build_strained_gauge_path_fn(s_val, 1), allow_provisional_ops=True,
        )
        be3 = eng.VoronoiFVMOpticalBackend(
            ell_wilson=ELL_W_BASE, r_W=R_W, gauge_path_kind="c1_pol3",
            gauge_path_fn=_build_strained_gauge_path_fn(s_val, 3), allow_provisional_ops=True,
        )
        g1 = be1.prepare_graph(pts, Ls, wave_plane="F01_F21", harmonic_h=1, faces=faces)
        g3 = be3.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1, faces=faces)
        phi_map = {"pol1": g1.payload["th_g"], "pol3": g3.payload["th_g"]}
        ell_f = _ell_w_for_branch(n_val, "fixed")
        ell_s = _ell_w_for_branch(n_val, "scaled")

        for tw_lbl in SCREEN_TWISTS:
            tw = _twist_bits_to_vec(tw_lbl)
            r_fs = _eval_vr2_analytic_multi_ellw(
                g1, phi_map, tw, [("fixed", ell_f), ("scaled", ell_s)], verify_readonly_locks=True
            )
            readonly_lock_raised = True
            r_sf = _eval_vr2_analytic_multi_ellw(g1, phi_map, tw, [("scaled", ell_s), ("fixed", ell_f)])
            r_f1 = _eval_vr2_analytic_multi_ellw(g1, phi_map, tw, [("fixed", ell_f)])
            r_s1 = _eval_vr2_analytic_multi_ellw(g1, phi_map, tw, [("scaled", ell_s)])

            c_ord = 0.0
            c_sep = 0.0
            c_sc = 0.0
            c_coinc = 0.0
            for br, r_single in (("fixed", r_f1), ("scaled", r_s1)):
                for pk in ("pol1", "pol3"):
                    for rn in REGS:
                        for sp in SECTORS:
                            v_fs = _require_finite(r_fs[br][pk][rn][sp], f"c1_fs_{cname}_{tw_lbl}")
                            v_sf = _require_finite(r_sf[br][pk][rn][sp], f"c1_sf_{cname}_{tw_lbl}")
                            v_1 = _require_finite(r_single[br][pk][rn][sp], f"c1_1_{cname}_{tw_lbl}")
                            c_ord = max(c_ord, abs(v_fs - v_sf))
                            c_sep = max(c_sep, abs(v_fs - v_1))
            for pk in ("pol1", "pol3"):
                for rn in REGS:
                    vb_f = _require_finite(r_fs["fixed"][pk][rn]["bos"], "c1_sc_f")
                    vb_s = _require_finite(r_fs["scaled"][pk][rn]["bos"], "c1_sc_s")
                    c_sc = max(c_sc, abs(vb_f - vb_s))
                    if rec.get("expect_coincident", False):
                        for sp in SECTORS:
                            vf_v = _require_finite(r_fs["fixed"][pk][rn][sp], "c1_co_f")
                            vs_v = _require_finite(r_fs["scaled"][pk][rn][sp], "c1_co_s")
                            c_coinc = max(c_coinc, abs(vf_v - vs_v))

            max_order_diff = max(max_order_diff, c_ord)
            max_sep_diff = max(max_sep_diff, c_sep)
            max_scalar_branch_diff = max(max_scalar_branch_diff, c_sc)
            if rec.get("expect_coincident", False):
                max_n144_coinc_diff = max(max_n144_coinc_diff, c_coinc)

            bug_diff = None
            if not rec.get("expect_coincident", False):
                r_bug = _eval_vr2_analytic_multi_ellw(
                    g1, phi_map, tw, [("fixed", ell_f), ("scaled", ell_s)], simulate_aliasing_bug=True
                )
                bd = max(
                    abs(_require_finite(r_bug["scaled"][pk]["K0_fixed"]["ferm"], "c1_bug")
                        - _require_finite(r_s1["scaled"][pk]["K0_fixed"]["ferm"], "c1_ref"))
                    for pk in ("pol1", "pol3")
                )
                bug_diff = float(bd)
                aliasing_bug_ferm_diff = max(aliasing_bug_ferm_diff, bd)

            cases.append({
                "case": cname, "N": n_val, "s": s_val, "twist": tw_lbl,
                "order_max_abs_diff": float(c_ord),
                "separate_max_abs_diff": float(c_sep),
                "scalar_branch_max_abs_diff": float(c_sc),
                "n144_coincidence_max_abs_diff": float(c_coinc) if rec.get("expect_coincident", False) else None,
                "simulated_aliasing_bug_ferm_abs_diff": bug_diff,
            })

    has_noncoinc = any(not rec.get("expect_coincident", False) for rec in c1_meshes.values())
    passed = bool(
        readonly_lock_raised
        and max_order_diff < 1e-13
        and max_sep_diff < 1e-13
        and max_scalar_branch_diff < 1e-15
        and max_n144_coinc_diff < 1e-14
        and ((not has_noncoinc) or aliasing_bug_ferm_diff > 1e-4)
    )
    if not passed:
        raise ArithmeticError(
            f"C1 branch isolation control failed: lock={readonly_lock_raised} ord={max_order_diff:.2e} "
            f"sep={max_sep_diff:.2e} sc={max_scalar_branch_diff:.2e} coinc={max_n144_coinc_diff:.2e} "
            f"bug={aliasing_bug_ferm_diff:.2e}"
        )
    return {
        "passed": passed,
        "readonly_lock_verified": bool(readonly_lock_raised),
        "readonly_locked_arrays": readonly_locked_arrays,
        "max_order_diff": float(max_order_diff),
        "max_separate_diff": float(max_sep_diff),
        "max_scalar_branch_diff": float(max_scalar_branch_diff),
        "max_n144_coincidence_diff": float(max_n144_coinc_diff),
        "simulated_aliasing_bug_max_ferm_abs_diff": float(aliasing_bug_ferm_diff),
        "cases": cases,
    }


def _run_c2_axis_swap_control(c2_meshes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """
    C2: Proper det = +1 quarter-turn 1 <-> 3 axis-swap test (s -> -s, Z_1 <-> Z_3, E -> -E)
    rebuilding Voronoi faces on the swapped coordinates across nonzero-strain diagonal and
    off-diagonal states (GPT Pro §4).
    """
    max_z_swap_err = 0.0
    max_e_neg_err = 0.0
    cases: list[dict[str, Any]] = []

    for cname, rec in c2_meshes.items():
        n_val = int(rec["N"])
        s_orig = float(rec["readout_s"])
        s_swap = -s_orig
        pts_orig = np.asarray(rec["pts"], dtype=np.float64)
        Ls_orig = _box_Ls(s_orig)
        pts_sw, Ls_sw = _quarter_turn_1_3_swap(pts_orig, Ls_orig)
        if float(np.max(np.abs(np.asarray(Ls_sw) - np.asarray(_box_Ls(s_swap))))) > 1e-14:
            raise ArithmeticError(f"C2 box length mismatch under 1<->3 swap on {cname}")

        faces_orig = _build_voronoi_faces_fast(pts_orig, Ls_orig)
        faces_sw = _build_voronoi_faces_fast(pts_sw, Ls_sw)
        res_orig, _ = _eval_mesh_screen_vr2(pts_orig, s_orig, faces_orig, n_val, include_all8_scalar_s0=False)
        res_sw, _ = _eval_mesh_screen_vr2(pts_sw, s_swap, faces_sw, n_val, include_all8_scalar_s0=False)

        c_z_err = 0.0
        c_e_err = 0.0
        for br in BRANCHES:
            for tw_lbl in SCREEN_TWISTS:
                for rn in REGS:
                    for sp in SECTORS:
                        o = res_orig[br][tw_lbl][rn][sp]
                        w = res_sw[br][tw_lbl][rn][sp]
                        oz1 = _require_finite(o["Z_1"], f"c2_oz1_{cname}")
                        oz3 = _require_finite(o["Z_3"], f"c2_oz3_{cname}")
                        oe = _require_finite(o["E"], f"c2_oe_{cname}")
                        wz1 = _require_finite(w["Z_1"], f"c2_wz1_{cname}")
                        wz3 = _require_finite(w["Z_3"], f"c2_wz3_{cname}")
                        we = _require_finite(w["E"], f"c2_we_{cname}")
                        c_z_err = max(c_z_err, abs(oz1 - wz3), abs(oz3 - wz1))
                        c_e_err = max(c_e_err, abs(oe + we))
        max_z_swap_err = max(max_z_swap_err, c_z_err)
        max_e_neg_err = max(max_e_neg_err, c_e_err)
        cases.append({
            "case": cname,
            "N": n_val,
            "prep_s": float(rec["prep_s"]),
            "readout_s": s_orig,
            "swapped_s": s_swap,
            "n_faces_orig": int(len(faces_orig["i"])),
            "n_faces_swapped": int(len(faces_sw["i"])),
            "max_Z_swap_abs_err": float(c_z_err),
            "max_E_negation_abs_err": float(c_e_err),
        })

    passed = bool(max_z_swap_err < 1e-11 and max_e_neg_err < 1e-11)
    if not passed:
        raise ArithmeticError(
            f"C2 1<->3 axis-swap control failed: z_err={max_z_swap_err:.3e}, e_err={max_e_neg_err:.3e}"
        )
    return {
        "passed": passed,
        "max_Z_swap_abs_err": float(max_z_swap_err),
        "max_E_negation_abs_err": float(max_e_neg_err),
        "cases": cases,
    }


def _c3_single_task(task: dict[str, Any]) -> dict[str, Any]:
    """Worker for one (case, branch, twist) slice of C3 expanded controls."""
    cname = str(task["case"])
    n_val = int(task["N"])
    s_val = float(task["s"])
    br = str(task["branch"])
    tw_lbl = str(task["twist"])
    run_fd_gauge = bool(task["run_fd_gauge"])
    run_even = bool(task["run_evenness"])
    pts = np.asarray(task["pts"], dtype=np.float64)
    Ls = _box_Ls(s_val)
    Vol = float(math.prod(Ls))
    ell_w = _ell_w_for_branch(n_val, br)
    faces = _build_voronoi_faces_fast(pts, Ls)

    be1 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ell_w, r_W=R_W, gauge_path_kind="c3_pol1",
        gauge_path_fn=_build_strained_gauge_path_fn(s_val, 1), allow_provisional_ops=True,
    )
    be3 = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ell_w, r_W=R_W, gauge_path_kind="c3_pol3",
        gauge_path_fn=_build_strained_gauge_path_fn(s_val, 3), allow_provisional_ops=True,
    )
    be_pg = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ell_w, r_W=R_W, gauge_path_kind="c3_pure_gauge",
        gauge_path_fn=_pure_gauge_exact_fn, allow_provisional_ops=True,
    )
    be_bk = eng.VoronoiFVMOpticalBackend(
        ell_wilson=ell_w, r_W=R_W, gauge_path_kind="c3_broken_mid",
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
    tw = _twist_bits_to_vec(tw_lbl)
    an_res = _eval_vr2_analytic_multi_ellw(g1, phi_all, tw, [(br, ell_w)])[br]
    fd1 = _extract_fd_nested_for_ellw(be1, g1, tw)
    fd3 = _extract_fd_nested_for_ellw(be3, g3, tw)

    case_an_fd = 0.0
    case_fd_step_abs = 0.0
    case_fd_step = 0.0
    for rn in REGS:
        for sp in SECTORS:
            d1 = abs(_require_finite(an_res["pol1"][rn][sp], "c3_an1") - _require_finite(fd1[rn][sp]["Z_primary"], "c3_fd1"))
            d3 = abs(_require_finite(an_res["pol3"][rn][sp], "c3_an3") - _require_finite(fd3[rn][sp]["Z_primary"], "c3_fd3"))
            case_an_fd = max(case_an_fd, d1, d3)
            sa1 = _require_finite(fd1[rn][sp]["step_abs_diff"], "c3_sa1")
            sa3 = _require_finite(fd3[rn][sp]["step_abs_diff"], "c3_sa3")
            sr1 = _require_finite(fd1[rn][sp]["step_rel_diff"], "c3_sr1")
            sr3 = _require_finite(fd3[rn][sp]["step_rel_diff"], "c3_sr3")
            case_fd_step_abs = max(case_fd_step_abs, sa1, sa3)
            case_fd_step = max(case_fd_step, sr1, sr3)

    c_pg_an = 0.0
    c_bk_an = float("inf")
    for rn in REGS:
        for sp in SECTORS:
            zp = abs(_require_finite(an_res["pure"][rn][sp], "c3_pgan"))
            zb = abs(_require_finite(an_res["broken"][rn][sp], "c3_bkan"))
            c_pg_an = max(c_pg_an, zp)
            if rn == "K0_fixed" and sp in ("bos", "ferm"):
                c_bk_an = min(c_bk_an, zb)

    c_pg_fd = None
    c_bk_fd = None
    if run_fd_gauge:
        fd_pg = _extract_fd_nested_for_ellw(be_pg, g_pg, tw)
        fd_bk = _extract_fd_nested_for_ellw(be_bk, g_bk, tw)
        c_pg_fd = 0.0
        c_bk_fd = float("inf")
        for rn in REGS:
            for sp in SECTORS:
                zp = abs(_require_finite(fd_pg[rn][sp]["Z_primary"], "c3_pgfd"))
                zb = abs(_require_finite(fd_bk[rn][sp]["Z_primary"], "c3_bkfd"))
                c_pg_fd = max(c_pg_fd, zp)
                if rn == "K0_fixed" and sp in ("bos", "ferm"):
                    c_bk_fd = min(c_bk_fd, zb)

    ev_max = None
    if run_even:
        phi_k0 = eng.reg_phi_fn("K0", A_CUT)
        ev_max = 0.0
        for be_p, g_p in ((be1, g1), (be3, g3)):
            rp = be_p.eval_node_spectra(g_p, f_amp=0.0, g_amp=+H_FD_PRIMARY, twist_vec=tw, op_kind="VR2", m_val=M_VAL, xB_val=M_VAL * M_VAL)
            rm = be_p.eval_node_spectra(g_p, f_amp=0.0, g_amp=-H_FD_PRIMARY, twist_vec=tw, op_kind="VR2", m_val=M_VAL, xB_val=M_VAL * M_VAL)
            if rp.eQ is None or rm.eQ is None:
                raise ArithmeticError("missing fermion spectrum in evenness check")
            gp = _require_finite((2.0 * float(np.sum(phi_k0(rp.eB))) - 0.5 * float(np.sum(phi_k0(rp.eQ)))) / Vol, "c3_evp")
            gm = _require_finite((2.0 * float(np.sum(phi_k0(rm.eB))) - 0.5 * float(np.sum(phi_k0(rm.eQ)))) / Vol, "c3_evm")
            ev_max = max(ev_max, abs(gp - gm))

    return {
        "case": cname,
        "N": n_val,
        "s": s_val,
        "branch": br,
        "ell_W": float(ell_w),
        "twist": tw_lbl,
        "max_abs_diff": float(case_an_fd),
        "max_fd_step_abs_diff": float(case_fd_step_abs),
        "max_fd_step_rel_diff": float(case_fd_step),
        "pure_an_max": float(c_pg_an),
        "broken_an_min_k0_sec": float(c_bk_an),
        "pure_fd_max": None if c_pg_fd is None else float(c_pg_fd),
        "broken_fd_min_k0_sec": None if c_bk_fd is None else float(c_bk_fd),
        "evenness_max_abs_diff": None if ev_max is None else float(ev_max),
    }


def _run_c3_expanded_controls(c3_meshes: dict[str, dict[str, Any]], workers: int = 1) -> dict[str, Any]:
    """
    C3: Analytic-vs-FD parity, persisted per-case FD step-halving, U(1) pure-gauge null,
    MUST-FAIL broken-midpoint, and Gamma(+h) = Gamma(-h) evenness on nonaffine N=144 and N=288
    meshes exercising BOTH fixed and scaled Wilson lengths.
    """
    tasks: list[dict[str, Any]] = []
    for cname in sorted(c3_meshes.keys()):
        rec = c3_meshes[cname]
        for br in rec["branches"]:
            for tw_lbl in rec["twists"]:
                tasks.append({
                    "case": cname,
                    "N": int(rec["N"]),
                    "s": float(rec["s"]),
                    "branch": br,
                    "twist": tw_lbl,
                    "run_fd_gauge": bool(rec["run_fd_gauge"]),
                    "run_evenness": bool(rec["run_evenness"]),
                    "pts": np.asarray(rec["pts"], dtype=np.float64),
                })

    if workers > 1 and len(tasks) > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as ex:
            results = list(ex.map(_c3_single_task, tasks))
    else:
        results = [_c3_single_task(t) for t in tasks]

    max_an_fd = 0.0
    max_fd_step_abs = 0.0
    max_fd_step = 0.0
    pure_an_max = 0.0
    pure_fd_max = 0.0
    broken_an_min = float("inf")
    broken_fd_min = float("inf")
    even_max = 0.0

    for r in results:
        max_an_fd = max(max_an_fd, _require_finite(r["max_abs_diff"], "c3_agg_anfd"))
        max_fd_step_abs = max(max_fd_step_abs, _require_finite(r["max_fd_step_abs_diff"], "c3_agg_step_abs"))
        max_fd_step = max(max_fd_step, _require_finite(r["max_fd_step_rel_diff"], "c3_agg_step"))
        pure_an_max = max(pure_an_max, _require_finite(r["pure_an_max"], "c3_agg_pgan"))
        broken_an_min = min(broken_an_min, _require_finite(r["broken_an_min_k0_sec"], "c3_agg_bkan"))
        if r["pure_fd_max"] is not None:
            pure_fd_max = max(pure_fd_max, _require_finite(r["pure_fd_max"], "c3_agg_pgfd"))
        if r["broken_fd_min_k0_sec"] is not None:
            broken_fd_min = min(broken_fd_min, _require_finite(r["broken_fd_min_k0_sec"], "c3_agg_bkfd"))
        if r["evenness_max_abs_diff"] is not None:
            even_max = max(even_max, _require_finite(r["evenness_max_abs_diff"], "c3_agg_even"))

    pure_max_all = max(pure_an_max, pure_fd_max)
    broken_min_all = min(broken_an_min, broken_fd_min)
    ratio = _require_finite(broken_min_all / max(pure_max_all, 1e-30), "c3_ratio")

    passed = bool(
        max_an_fd < 1e-10
        and max_fd_step_abs < 1e-9
        and max_fd_step < 1e-5
        and pure_max_all < 1e-10
        and broken_min_all > 1e-6
        and ratio > 1e4
        and even_max < 1e-12
    )
    if not passed:
        raise ArithmeticError(
            f"C3 expanded controls failed: an_vs_fd={max_an_fd:.2e} step_abs={max_fd_step_abs:.2e} "
            f"step_rel={max_fd_step:.2e} pure={pure_max_all:.2e} broken={broken_min_all:.2e} "
            f"ratio={ratio:.2e} even={even_max:.2e}"
        )
    return {
        "passed": passed,
        "max_analytic_vs_fd_abs_diff": float(max_an_fd),
        "max_fd_step_abs_diff": float(max_fd_step_abs),
        "max_fd_step_rel_diff": float(max_fd_step),
        "pure_gauge_analytic_max_abs_Z": float(pure_an_max),
        "pure_gauge_fd_max_abs_Z": float(pure_fd_max),
        "broken_midpoint_analytic_min_abs_Z_K0_sec": float(broken_an_min),
        "broken_midpoint_fd_min_abs_Z_K0_sec": float(broken_fd_min),
        "broken_over_pure_ratio": float(ratio),
        "gamma_evenness_max_abs_diff": float(even_max),
        "cases": results,
    }


def run_all_controls(
    by_n_records: dict[str, dict[str, Any]],
    n_grid: tuple[int, ...],
    seeds: tuple[str, ...],
    workers: int = 1,
) -> dict[str, Any]:
    """Build deterministic control mesh specs from computed records and run C1, C2, C3."""
    def _get_pts(n_val: int, seed_id: str, prep_s: float, read_s: float) -> np.ndarray:
        rec_s = by_n_records[str(n_val)][seed_id]
        pf = np.asarray(rec_s["fresh_box_32_rows"][_skey(prep_s)]["pts_frac"], dtype=np.float64)
        return pf * np.asarray(_box_Ls(read_s), dtype=np.float64)[None, :]

    c1_meshes: dict[str, dict[str, Any]] = {}
    c2_meshes: dict[str, dict[str, Any]] = {}
    c3_meshes: dict[str, dict[str, Any]] = {}

    if 144 in n_grid and ARCHIVED_SEEDS[0] in seeds:
        p144_s0_pp = _get_pts(144, ARCHIVED_SEEDS[0], +0.05, +0.05)
        c1_meshes["n144_s0_fresh_p05_s_p05"] = {"N": 144, "s": +0.05, "expect_coincident": True, "pts": p144_s0_pp}
        c2_meshes["n144_s0_fresh_p05_s_p05_diag"] = {"N": 144, "prep_s": +0.05, "readout_s": +0.05, "pts": p144_s0_pp}
        c3_meshes["n144_s0_fresh_p05_s_p05"] = {**EXPECTED_C3_SPECS["n144_s0_fresh_p05_s_p05"], "pts": p144_s0_pp}

    if 144 in n_grid and FRESH_SEEDS[0] in seeds:
        p144_f0_mm = _get_pts(144, FRESH_SEEDS[0], -0.05, -0.05)
        c3_meshes["n144_fresh0_fresh_m05_s_m05"] = {**EXPECTED_C3_SPECS["n144_fresh0_fresh_m05_s_m05"], "pts": p144_f0_mm}

    if 288 in n_grid and ARCHIVED_SEEDS[0] in seeds:
        p288_s0_pp = _get_pts(288, ARCHIVED_SEEDS[0], +0.05, +0.05)
        p288_s0_pm = _get_pts(288, ARCHIVED_SEEDS[0], +0.05, -0.05)
        c1_meshes["n288_s0_fresh_p05_s_p05"] = {"N": 288, "s": +0.05, "expect_coincident": False, "pts": p288_s0_pp}
        c2_meshes["n288_s0_fresh_p05_s_m05_offdiag"] = {"N": 288, "prep_s": +0.05, "readout_s": -0.05, "pts": p288_s0_pm}
        c3_meshes["n288_s0_fresh_p05_s_p05"] = {**EXPECTED_C3_SPECS["n288_s0_fresh_p05_s_p05"], "pts": p288_s0_pp}
        c3_meshes["n288_s0_fresh_p05_s_m05"] = {**EXPECTED_C3_SPECS["n288_s0_fresh_p05_s_m05"], "pts": p288_s0_pm}

    if not c1_meshes or not c2_meshes or not c3_meshes:
        raise ValueError(f"Insufficient n_grid={n_grid} or seeds={seeds} to execute controls")

    t0 = time.monotonic()
    c1_out = _run_c1_branch_isolation_control(c1_meshes)
    c2_out = _run_c2_axis_swap_control(c2_meshes)
    c3_out = _run_c3_expanded_controls(c3_meshes, workers=workers)
    return {
        "passed": bool(c1_out["passed"] and c2_out["passed"] and c3_out["passed"]),
        "wall_seconds": float(time.monotonic() - t0),
        "full_grid_controls": bool(set(c3_meshes.keys()) == set(EXPECTED_C3_SPECS.keys())),
        "C1_branch_isolation": c1_out,
        "C2_axis_swap_1_3": c2_out,
        "C3_expanded_fd_gauge_evenness": c3_out,
    }


# ==============================================================================
# 5. 72-WAY (N, SEED, PREP) WORKER, ASSEMBLY, UPSTREAM PARITY, & AGGREGATION
# ==============================================================================


def _light_faces(faces: dict[str, Any]) -> dict[str, np.ndarray]:
    return {
        "i": np.asarray(faces["i"], dtype=np.int64),
        "j": np.asarray(faces["j"], dtype=np.int64),
        "n_wrap": np.asarray(faces["n_wrap"], dtype=np.int64),
    }


def _worker_n_seed_prep(task: tuple[int, str, float]) -> dict[str, Any]:
    """
    Independent parallel worker for one (N, seed_id, prep_s) trajectory:
      - Generates deterministic initial points in L(prep_s) preserving fractional coords,
      - Runs 32 exact 5D-simplex Lloyd steps (reusing step-1 Voronoi faces for `raw(prep_s)`),
      - Evaluates `raw(prep_s)` (plus all 8 scalar twists if prep_s == 0),
      - Evaluates ALL 3 readout boxes s in {-0.05, 0, +0.05} of `fresh_box_32(prep_s)`
        retaining identical fractional coordinates across columns and rebuilding physical
        Voronoi faces/phases at every column (plus all 8 scalar twists at p=0, s=0).
    """
    n_sites, seed_id, prep_s = int(task[0]), str(task[1]), float(task[2])
    t0 = time.monotonic()
    pk = _skey(prep_s)
    Ls_0 = _box_Ls(0.0)
    L_arr_0 = np.asarray(Ls_0, dtype=np.float64)
    Ls_p = _box_Ls(prep_s)
    L_arr_p = np.asarray(Ls_p, dtype=np.float64)

    pts_raw_0 = eng.det_uniform_5d(seed_id, n_sites, Ls_0)
    pts_raw_frac = pts_raw_0 / L_arr_0[None, :]
    pts_raw_p = pts_raw_frac * L_arr_p[None, :]
    raw_col_frac_err = float(np.max(np.abs(pts_raw_p / L_arr_p[None, :] - pts_raw_frac)))

    pts_cur = pts_raw_p.copy()
    wrap_fb = np.zeros((n_sites, 5), dtype=np.int64)
    shift_log: list[dict[str, Any]] = []
    faces_raw_p: dict[str, Any] | None = None
    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fb = 0

    for st in range(1, LLOYD_STEPS + 1):
        pts_next, inf, fc_cur = _lloyd_step_exact_5d(pts_cur, Ls_p)
        if st == 1:
            faces_raw_p = fc_cur
        max_vol_err = max(max_vol_err, inf["total_vol_sum_rel_err"])
        max_bis_err = max(max_bis_err, inf["max_face_bisector_abs_err"])
        max_cone_err = max(max_cone_err, inf["max_hull_cone_rel_err"])
        total_fb += inf["n_delaunay_fallback"]
        pts_cur = pts_next
        wrap_fb = wrap_fb + inf["delta_wrap"]
        if st in (1, 2, 4, 8, 16, 32):
            shift_log.append({
                "step": int(st),
                "mean_shift": float(inf["mean_shift"]),
                "max_shift": float(inf["max_shift"]),
                "vol_cv0_before": float(inf["vol_cv_ddof0_before_step"]),
            })

    if faces_raw_p is None:
        raise RuntimeError("faces_raw_p not captured on step 1")

    # Convert final Lloyd state to exact canonical fractional coordinates in [0, 1)^5
    pts_fresh_frac = pts_cur / L_arr_p[None, :]
    pts_fresh_frac = np.where(pts_fresh_frac >= 1.0, 0.0, pts_fresh_frac)
    if np.any(pts_fresh_frac < 0.0) or np.any(pts_fresh_frac >= 1.0):
        raise ArithmeticError(f"pts_fresh_frac out of [0, 1) on ({n_sites}, {seed_id}, {pk})")
    frac_roundtrip_err = float(np.max(np.abs(pts_fresh_frac * L_arr_p[None, :] - pts_cur)))
    if frac_roundtrip_err > 1e-13:
        raise ArithmeticError(f"pts_fresh_frac roundtrip error {frac_roundtrip_err:.3e} on ({n_sites}, {seed_id}, {pk})")

    # 1. Evaluate raw(prep_s) reusing step-1 Voronoi faces
    raw_geom = _geometry_and_directional_moments(pts_raw_p, Ls_p, faces_raw_p, prep_s)
    raw_opt, raw_sc8 = _eval_mesh_screen_vr2(
        pts_raw_p, prep_s, faces_raw_p, n_sites, include_all8_scalar_s0=(abs(prep_s) < 1e-12)
    )
    raw_rec: dict[str, Any] = {
        "prep_s": float(prep_s),
        "readout_s": float(prep_s),
        "step_count": 0,
        "box_Ls": [float(v) for v in Ls_p],
        "coord_sha256": _coord_sha256(pts_raw_frac),
        "col_frac_invariance_err": float(raw_col_frac_err),
        "geometry": raw_geom,
        "by_branch": raw_opt,
    }
    if raw_sc8 is not None:
        raw_rec["scalar_s0_all8"] = raw_sc8

    # 2. Evaluate all 3 readout columns s_read in (-0.05, 0.0, +0.05) of fresh_box_32(prep_s)
    zero_wrap = np.zeros((n_sites, 5), dtype=np.int64)
    fresh_cols: dict[str, dict[str, Any]] = {}
    fresh_faces_by_sk: dict[str, dict[str, np.ndarray]] = {}
    faces_own_prep: dict[str, Any] | None = None

    # Evaluate own-prep column first so we have reference faces for flips_vs_own_prep
    ordered_reads = [prep_s] + [sr for sr in STRAINS if abs(sr - prep_s) > 1e-12]
    for s_read in ordered_reads:
        sk = _skey(s_read)
        Ls_r = _box_Ls(s_read)
        L_arr_r = np.asarray(Ls_r, dtype=np.float64)
        pts_col = pts_fresh_frac * L_arr_r[None, :]
        col_frac_err = float(np.max(np.abs(pts_col / L_arr_r[None, :] - pts_fresh_frac)))
        if col_frac_err > 1e-14:
            raise ArithmeticError(f"Column frac invariance failed ({n_sites},{seed_id},{pk}->{sk}): {col_frac_err:.3e}")

        faces_col = _build_voronoi_faces_fast(pts_col, Ls_r)
        if abs(s_read - prep_s) < 1e-12:
            faces_own_prep = faces_col
        geom_col = _geometry_and_directional_moments(pts_col, Ls_r, faces_col, s_read)
        opt_col, sc8_col = _eval_mesh_screen_vr2(
            pts_col,
            s_read,
            faces_col,
            n_sites,
            include_all8_scalar_s0=(abs(prep_s) < 1e-12 and abs(s_read) < 1e-12),
        )
        col_rec: dict[str, Any] = {
            "prep_s": float(prep_s),
            "readout_s": float(s_read),
            "step_count": int(LLOYD_STEPS),
            "box_Ls": [float(v) for v in Ls_r],
            "coord_sha256": _coord_sha256(pts_fresh_frac),
            "col_frac_invariance_err": float(col_frac_err),
            "geometry": geom_col,
            "by_branch": opt_col,
        }
        if sc8_col is not None:
            col_rec["scalar_s0_all8"] = sc8_col
        if abs(s_read - prep_s) > 1e-12 and faces_own_prep is not None:
            col_rec["flips_vs_own_prep"] = _flip_stats(
                faces_own_prep, faces_col, zero_wrap, ref_label=f"fresh_p{pk}_s{pk}"
            )
        fresh_cols[sk] = col_rec
        fresh_faces_by_sk[sk] = _light_faces(faces_col)

    return {
        "N": n_sites,
        "seed_id": seed_id,
        "prep_s": float(prep_s),
        "prep_key": pk,
        "wall_seconds": float(time.monotonic() - t0),
        "pts_raw_frac": pts_raw_frac,
        "pts_fresh_frac": pts_fresh_frac,
        "frac_roundtrip_err": float(frac_roundtrip_err),
        "wrap_fb": wrap_fb,
        "shift_log": shift_log,
        "lloyd_conservation": {
            "max_total_vol_sum_rel_err": float(max_vol_err),
            "max_face_bisector_abs_err": float(max_bis_err),
            "max_hull_cone_rel_err": float(max_cone_err),
            "total_delaunay_fallback_facets": int(total_fb),
        },
        "raw_rec": raw_rec,
        "fresh_cols": {sk: fresh_cols[sk] for sk in (_skey(s) for s in STRAINS)},
        "_faces_raw_light": _light_faces(faces_raw_p),
        "_faces_fresh_light": fresh_faces_by_sk,
    }


def _assemble_n_seed_record(n_sites: int, seed_id: str, prep_outs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Assemble one (N, seed_id) record across the 3 preparation trajectories and compute cross-prep flips."""
    p0 = prep_outs["+0.000"]
    pts_raw_frac = p0["pts_raw_frac"]
    raw_coord_sha = _coord_sha256(pts_raw_frac)
    zero_wrap = np.zeros((n_sites, 5), dtype=np.int64)

    raw_by_s: dict[str, Any] = {}
    fresh_rows: dict[str, Any] = {}
    max_vol_err = 0.0
    max_bis_err = 0.0
    max_cone_err = 0.0
    total_fb = 0
    wall_sum = 0.0
    max_col_frac_err = 0.0

    for prep_s in STRAINS:
        pk = _skey(prep_s)
        po = prep_outs[pk]
        if float(np.max(np.abs(po["pts_raw_frac"] - pts_raw_frac))) > 0.0:
            raise ArithmeticError(f"raw fractional coordinates differ across prep_s on ({n_sites}, {seed_id}, {pk})")
        rr = po["raw_rec"]
        if abs(prep_s) > 1e-12:
            rr["flips_vs_raw_s0"] = _flip_stats(
                p0["_faces_raw_light"], po["_faces_raw_light"], zero_wrap, ref_label="raw_s0"
            )
        raw_by_s[pk] = rr
        max_col_frac_err = max(max_col_frac_err, float(rr["col_frac_invariance_err"]))

        cols = po["fresh_cols"]
        if abs(prep_s) > 1e-12:
            rel_wrap = po["wrap_fb"] - p0["wrap_fb"]
            cols[pk]["flips_vs_fresh_p0_s0"] = _flip_stats(
                p0["_faces_fresh_light"]["+0.000"], po["_faces_fresh_light"][pk], rel_wrap, ref_label="fresh_p+0.000_s+0.000"
            )
            cols[pk]["flips_vs_frozen_32_s"] = _flip_stats(
                p0["_faces_fresh_light"][pk], po["_faces_fresh_light"][pk], rel_wrap, ref_label=f"frozen_32_s{pk}"
            )
        for sk in (_skey(s) for s in STRAINS):
            max_col_frac_err = max(max_col_frac_err, float(cols[sk]["col_frac_invariance_err"]))

        fresh_rows[pk] = {
            "prep_s": float(prep_s),
            "step_count": int(LLOYD_STEPS),
            "coord_sha256": _coord_sha256(po["pts_fresh_frac"]),
            "frac_roundtrip_err": float(po["frac_roundtrip_err"]),
            "pts_frac": po["pts_fresh_frac"].tolist(),
            "shift_log": po["shift_log"],
            "readouts": cols,
        }
        lc = po["lloyd_conservation"]
        max_vol_err = max(max_vol_err, float(lc["max_total_vol_sum_rel_err"]))
        max_bis_err = max(max_bis_err, float(lc["max_face_bisector_abs_err"]))
        max_cone_err = max(max_cone_err, float(lc["max_hull_cone_rel_err"]))
        total_fb += int(lc["total_delaunay_fallback_facets"])
        wall_sum += float(po["wall_seconds"])

    return {
        "N": int(n_sites),
        "seed_id": seed_id,
        "seed_group": "archived_pol4" if seed_id in ARCHIVED_SEEDS else "fresh_heldout",
        "wall_seconds": float(wall_sum),
        "raw_coord_sha256": raw_coord_sha,
        "pts_raw_frac": pts_raw_frac.tolist(),
        "max_col_frac_invariance_err": float(max_col_frac_err),
        "lloyd_conservation": {
            "max_total_vol_sum_rel_err": float(max_vol_err),
            "max_face_bisector_abs_err": float(max_bis_err),
            "max_hull_cone_rel_err": float(max_cone_err),
            "total_delaunay_fallback_facets": int(total_fb),
        },
        "raw": raw_by_s,
        "fresh_box_32_rows": fresh_rows,
    }


def verify_prefix_nesting(by_n_records: dict[str, dict[str, Any]], n_grid: tuple[int, ...], seeds: tuple[str, ...]) -> dict[str, Any]:
    """Verify exact initial-prefix nesting across N for every seed (pts_N2[:N1] == pts_N1)."""
    sorted_n = sorted(n_grid)
    max_diff = 0.0
    n_pairs = 0
    for seed_id in seeds:
        for i in range(len(sorted_n) - 1):
            n1, n2 = sorted_n[i], sorted_n[i + 1]
            p1 = np.asarray(by_n_records[str(n1)][seed_id]["pts_raw_frac"], dtype=np.float64)
            p2 = np.asarray(by_n_records[str(n2)][seed_id]["pts_raw_frac"], dtype=np.float64)
            d = float(np.max(np.abs(p2[:n1] - p1)))
            max_diff = max(max_diff, d)
            n_pairs += 1
    if max_diff > 0.0:
        raise ArithmeticError(f"Initial prefix nesting failed across N: max_diff={max_diff:.3e}")
    return {"passed": True, "n_pairs_checked": int(n_pairs), "max_abs_diff": float(max_diff)}


def verify_upstream_p58h2a_parity(
    by_n_records: dict[str, dict[str, Any]],
    seeds: tuple[str, ...],
    p58h2a_path: pathlib.Path,
) -> dict[str, Any]:
    """
    Verify exact N = 144 amplitude parity against committed Probe 58H-2A (`5090f84d...`)
    across all overlapping `raw`, `frozen_32` (p=0 row), `fresh_box_32` (diagonal), and
    all-8 scalar s=0 states for every evaluated seed.
    """
    if "144" not in by_n_records:
        return {"checked": False, "reason": "N=144 not in n_grid"}
    if not p58h2a_path.exists():
        raise FileNotFoundError(f"Missing committed Probe 58H-2A archive: {p58h2a_path}")
    h2a_doc = json.loads(p58h2a_path.read_text(encoding="utf-8"))
    h2a_payload = h2a_doc["payload"]
    h2a_sha = _canonical_sha256(h2a_payload)
    if h2a_sha != EXPECTED_P58H2A_PAYLOAD_SHA256:
        raise ValueError(f"Probe 58H-2A payload SHA mismatch: got {h2a_sha}, expected {EXPECTED_P58H2A_PAYLOAD_SHA256}")
    if h2a_doc.get("payload_sha256") != EXPECTED_P58H2A_PAYLOAD_SHA256:
        raise ValueError("Probe 58H-2A header payload_sha256 mismatch")

    h2a_seeds_raw = h2a_payload["seeds"]
    h2a_by_seed = (
        {item["seed_id"]: item for item in h2a_seeds_raw}
        if isinstance(h2a_seeds_raw, list)
        else h2a_seeds_raw
    )

    max_diff_2tw = 0.0
    max_diff_sc8 = 0.0
    n_checked_2tw = 0
    n_checked_sc8 = 0

    for seed_id in seeds:
        rec_2b = by_n_records["144"][seed_id]
        h2a_hists = h2a_by_seed[seed_id]["histories"]

        # 1. Overlapping states: raw(s), frozen_32(s) = fresh_row(0, s), fresh_box_32(s) = fresh_row(s, s)
        state_pairs: list[tuple[dict[str, Any], dict[str, Any]]] = []
        for s in STRAINS:
            sk = _skey(s)
            state_pairs.append((rec_2b["raw"][sk], h2a_hists["raw"][sk]))
            state_pairs.append((rec_2b["fresh_box_32_rows"]["+0.000"]["readouts"][sk], h2a_hists["frozen_32"][sk]))
            if abs(s) > 1e-12:
                state_pairs.append((rec_2b["fresh_box_32_rows"][sk]["readouts"][sk], h2a_hists["fresh_box_32"][sk]))

        for st_2b, st_2a in state_pairs:
            for br in BRANCHES:
                for tw_lbl in SCREEN_TWISTS:
                    for rn in REGS:
                        for sp in SECTORS:
                            a = st_2b["by_branch"][br][tw_lbl][rn][sp]
                            b = st_2a["twists"][tw_lbl][rn][sp]
                            for zk in ("Z_1", "Z_3"):
                                d = abs(_require_finite(a[zk], "p2a_a") - _require_finite(b[zk], "p2a_b"))
                                max_diff_2tw = max(max_diff_2tw, d)
                                n_checked_2tw += 1

        # 2. All-8 scalar s=0 parity on raw and unstrained fresh_box_32
        for st_2b, h2a_name in (
            (rec_2b["raw"]["+0.000"], "raw"),
            (rec_2b["fresh_box_32_rows"]["+0.000"]["readouts"]["+0.000"], "fresh_box_32"),
        ):
            sc_2b = st_2b["scalar_s0_all8"]["by_twist"]
            st_2a = h2a_hists[h2a_name]["+0.000"]
            for tw_lbl in ALL_TWISTS:
                for rn in REGS:
                    for zk in ("Z_1", "Z_3"):
                        d = abs(
                            _require_finite(sc_2b[tw_lbl][rn][zk], "p2a_sc_a")
                            - _require_finite(st_2a["twists"][tw_lbl][rn]["bos"][zk], "p2a_sc_b")
                        )
                        max_diff_sc8 = max(max_diff_sc8, d)
                        n_checked_sc8 += 1

    max_all = max(max_diff_2tw, max_diff_sc8)
    if max_all > 1e-11:
        raise ArithmeticError(
            f"Upstream Probe 58H-2A N=144 parity failed: 2tw={max_diff_2tw:.3e}, sc8={max_diff_sc8:.3e}"
        )
    return {
        "checked": True,
        "passed": True,
        "upstream_payload_sha256": h2a_sha,
        "n_amplitudes_checked_2tw": int(n_checked_2tw),
        "n_amplitudes_checked_scalar_all8": int(n_checked_sc8),
        "max_abs_diff_2tw": float(max_diff_2tw),
        "max_abs_diff_scalar_all8": float(max_diff_sc8),
    }


def _stats_with_t_ci_and_loo(vals: list[float]) -> dict[str, Any]:
    """Mean, SD, SE, 95% Student-t CI, and leave-one-seed-out [min, max] mean range."""
    if len(vals) == 0:
        return {
            "n": 0, "mean": None, "sd": None, "se": None, "min": None, "max": None,
            "n_positive": 0, "ci95_t": None, "loo_mean_range": None,
        }
    arr = np.asarray([_require_finite(v, "stat_val") for v in vals], dtype=np.float64)
    n = int(len(arr))
    m = float(np.mean(arr))
    if n > 1:
        sd: float | None = float(np.std(arr, ddof=1))
        se: float | None = float(sd / math.sqrt(float(n)))
        t_crit = float(spstats.t.ppf(0.975, df=n - 1))
        ci95: list[float] | None = [float(m - t_crit * se), float(m + t_crit * se)]
        tot = float(np.sum(arr))
        loo = [(tot - float(arr[k])) / float(n - 1) for k in range(n)]
        loo_rng: list[float] | None = [float(min(loo)), float(max(loo))]
    else:
        sd = None
        se = None
        ci95 = None
        loo_rng = None
    return {
        "n": n,
        "mean": m,
        "sd": sd,
        "se": se,
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "n_positive": int(np.sum(arr > 0.0)),
        "ci95_t": ci95,
        "loo_mean_range": loo_rng,
    }


def _decomp_3term_from_grid(grid: dict[str, dict[str, float | None]]) -> dict[str, Any]:
    """
    Exact 3-term symmetric decomposition over the 3x3 prepared-state grid X_p(s)
    (p, s in {-0.050, +0.000, +0.050}):
      S_p     = [X_p(+d) - X_p(-d)] / (2d)
      S_path  = [X_+d(+d) - X_-d(-d)] / (2d)
      S_fixed = (S_+d + S_-d) / 2
      B(s)    = X_+d(s) - X_-d(s)
      S_path - S_0 = (S_fixed - S_0) + B(0)/(2d) + [B(+d) + B(-d) - 2 B(0)]/(4d).
    Returns valid=False cleanly if any required grid entry is None.
    """
    req = [
        grid[pk][sk]
        for pk in ("-0.050", "+0.000", "+0.050")
        for sk in ("-0.050", "+0.000", "+0.050")
    ]
    if any(v is None for v in req):
        return {"valid": False}
    xp_p = float(grid["+0.050"]["+0.050"])
    xp_0 = float(grid["+0.050"]["+0.000"])
    xp_m = float(grid["+0.050"]["-0.050"])
    x0_p = float(grid["+0.000"]["+0.050"])
    x0_m = float(grid["+0.000"]["-0.050"])
    xm_p = float(grid["-0.050"]["+0.050"])
    xm_0 = float(grid["-0.050"]["+0.000"])
    xm_m = float(grid["-0.050"]["-0.050"])

    s_0 = (x0_p - x0_m) / (2.0 * D_STRAIN)
    s_plus = (xp_p - xp_m) / (2.0 * D_STRAIN)
    s_minus = (xm_p - xm_m) / (2.0 * D_STRAIN)
    s_fixed = 0.5 * (s_plus + s_minus)
    s_path = (xp_p - xm_m) / (2.0 * D_STRAIN)

    b_p = xp_p - xm_p
    b_0 = xp_0 - xm_0
    b_m = xp_m - xm_m

    term1_fixed_shift = s_fixed - s_0
    term2_zero_offset = b_0 / (2.0 * D_STRAIN)
    term3_even_rem = (b_p + b_m - 2.0 * b_0) / (4.0 * D_STRAIN)
    prep_total = term2_zero_offset + term3_even_rem
    lhs = s_path - s_0
    rhs = term1_fixed_shift + prep_total
    id_err = abs(lhs - rhs)
    if id_err > 1e-12 * max(1.0, abs(lhs), abs(rhs)):
        raise ArithmeticError(f"3-term symmetric decomposition identity failed: err={id_err:.3e}")

    return {
        "valid": True,
        "S_0": float(s_0),
        "S_plus": float(s_plus),
        "S_minus": float(s_minus),
        "S_fixed": float(s_fixed),
        "S_path": float(s_path),
        "B_p05": float(b_p),
        "B_0": float(b_0),
        "B_m05": float(b_m),
        "S_path_minus_S0": float(lhs),
        "term1_S_fixed_minus_S0": float(term1_fixed_shift),
        "term2_zero_readout_offset": float(term2_zero_offset),
        "term3_even_remainder": float(term3_even_rem),
        "prep_contribution_sum": float(prep_total),
        "identity_abs_err": float(id_err),
    }


def aggregate_results(
    by_n_records: dict[str, dict[str, Any]],
    cont_refs: dict[str, Any],
    n_grid: tuple[int, ...],
    seeds: tuple[str, ...],
) -> dict[str, Any]:
    """
    Complete deterministic ensemble aggregation separating per-seed inference from
    pooled-amplitude (matched_mean) estimators, with explicit Z_LOG_FLOOR handling,
    archived-4 / fresh-4 splits, LOO ranges, exact 3-term R & E decompositions,
    8-twist scalar s=0 recovery, and prespecified endpoint comparison e(576) - e(144).
    """
    groups: dict[str, tuple[str, ...]] = {"all": tuple(seeds)}
    arch_present = tuple(s for s in ARCHIVED_SEEDS if s in seeds)
    fresh_present = tuple(s for s in FRESH_SEEDS if s in seeds)
    if arch_present:
        groups["archived_4"] = arch_present
    if fresh_present:
        groups["fresh_4"] = fresh_present

    by_n_agg: dict[str, Any] = {}
    # Store per-seed key metrics indexed by (n, br, rn, path_name, seed) for endpoint diffs
    per_seed_store: dict[tuple[int, str, str, str], dict[str, dict[str, float | None]]] = {}

    for n_val in n_grid:
        nk = str(n_val)
        n_agg: dict[str, Any] = {"N": int(n_val), "by_branch": {}, "scalar_s0_all8": {}, "geometry_summary": {}}

        # Geometry summary across seeds
        geom_sum: dict[str, Any] = {}
        for path_lbl, extractor in (
            ("raw_s0", lambda r: r["raw"]["+0.000"]["geometry"]),
            ("fresh_p0_s0", lambda r: r["fresh_box_32_rows"]["+0.000"]["readouts"]["+0.000"]["geometry"]),
            ("fresh_p05_s05", lambda r: r["fresh_box_32_rows"]["+0.050"]["readouts"]["+0.050"]["geometry"]),
            ("fresh_p05_s0", lambda r: r["fresh_box_32_rows"]["+0.050"]["readouts"]["+0.000"]["geometry"]),
        ):
            geom_sum[path_lbl] = {
                mk: _stats_with_t_ci_and_loo([float(extractor(by_n_records[nk][sid])[mk]) for sid in seeds])
                for mk in ("vol_cv_ddof0", "min_pair_dist", "lowest_shell_Sk", "ln_G3_over_G1", "ln_A3_over_A1", "ln_l1_over_l3")
            }
        # Rewrap-invariant flips summary
        geom_sum["flips_fresh_p05_vs_frozen_p05"] = _stats_with_t_ci_and_loo(
            [float(by_n_records[nk][sid]["fresh_box_32_rows"]["+0.050"]["readouts"]["+0.050"]["flips_vs_frozen_32_s"]["flip_fraction"]) for sid in seeds]
        )
        geom_sum["flips_fresh_p05_s0_vs_own_prep"] = _stats_with_t_ci_and_loo(
            [float(by_n_records[nk][sid]["fresh_box_32_rows"]["+0.050"]["readouts"]["+0.000"]["flips_vs_own_prep"]["flip_fraction"]) for sid in seeds]
        )
        n_agg["geometry_summary"] = geom_sum

        # 8-twist scalar s=0 summary on raw and unstrained fresh_box_32
        sc_cont_all8 = cont_refs["minimal_paired"]["scalar_Z0_all8_twists"]
        sc_cont_mean = float(cont_refs["minimal_paired"]["scalar_Z0_all8_mean"])
        for prep_lbl, getter in (
            ("raw", lambda r: r["raw"]["+0.000"]["scalar_s0_all8"]["by_twist"]),
            ("fresh_box_32_p0", lambda r: r["fresh_box_32_rows"]["+0.000"]["readouts"]["+0.000"]["scalar_s0_all8"]["by_twist"]),
        ):
            sc_out_p: dict[str, Any] = {}
            for rn in REGS:
                by_tw_sc: dict[str, Any] = {}
                seed_all8_means: list[float] = []
                for sid in seeds:
                    sc_d = getter(by_n_records[nk][sid])
                    seed_all8_means.append(float(np.mean([sc_d[tw][rn]["Z_avg"] for tw in ALL_TWISTS])))
                for tw in ALL_TWISTS:
                    vals_tw = [float(getter(by_n_records[nk][sid])[tw][rn]["Z_avg"]) for sid in seeds]
                    st_tw = _stats_with_t_ci_and_loo(vals_tw)
                    st_tw["smooth_Z0"] = float(sc_cont_all8[tw])
                    st_tw["mean_over_smooth_pct"] = (
                        float(100.0 * st_tw["mean"] / sc_cont_all8[tw]) if rn == "K0_fixed" else None
                    )
                    by_tw_sc[tw] = st_tw
                st_m = _stats_with_t_ci_and_loo(seed_all8_means)
                st_m["smooth_Z0"] = sc_cont_mean
                st_m["mean_over_smooth_pct"] = (
                    float(100.0 * st_m["mean"] / sc_cont_mean) if rn == "K0_fixed" else None
                )
                sc_out_p[rn] = {"all8_mean": st_m, "by_twist": by_tw_sc}
            n_agg["scalar_s0_all8"][prep_lbl] = sc_out_p

        # Main branches (fixed, scaled)
        for br in BRANCHES:
            ell_w = _ell_w_for_branch(n_val, br)
            ek = f"{ell_w:.6f}"
            sm_row = cont_refs["smooth_vr2_by_ellW"][ek]
            sm_001 = float(sm_row["by_twist"]["001"]["slope"])
            sm_111 = float(sm_row["by_twist"]["111"]["slope"])
            sm_delta = float(sm_row["Delta_111_minus_001"])

            br_agg: dict[str, Any] = {
                "ell_W": float(ell_w),
                "smooth_ref_key": ek,
                "smooth_S_001": sm_001,
                "smooth_S_111": sm_111,
                "smooth_Delta": sm_delta,
                "by_reg": {},
            }

            for rn in REGS:
                has_cont_ref = (rn == "K0_fixed")
                rn_agg: dict[str, Any] = {
                    "continuum_ref_status": "matched_smooth_vr2_k0" if has_cont_ref else "no_log_continuum_ref",
                    "paths": {},
                    "decomposition_R_tot": {},
                    "decomposition_E": {},
                    "sector_amplitudes_s0": {},
                }

                # Sector Z_0 (at s=0) and signed D_j for raw, frozen_32, fresh_box_32
                for prep_lbl, s0_get in (
                    ("raw", lambda r: r["raw"]["+0.000"]["by_branch"][br]),
                    ("fresh_box_32_p0", lambda r: r["fresh_box_32_rows"]["+0.000"]["readouts"]["+0.000"]["by_branch"][br]),
                ):
                    rn_agg["sector_amplitudes_s0"][prep_lbl] = {}
                    for tw in SCREEN_TWISTS:
                        rn_agg["sector_amplitudes_s0"][prep_lbl][tw] = {}
                        for sp in SECTORS:
                            vals_z0 = [
                                0.5 * (float(s0_get(by_n_records[nk][sid])[tw][rn][sp]["Z_1"])
                                       + float(s0_get(by_n_records[nk][sid])[tw][rn][sp]["Z_3"]))
                                for sid in seeds
                            ]
                            st_z = _stats_with_t_ci_and_loo(vals_z0)
                            sm_z0 = float(sm_row["by_twist"][tw]["Z_0"][sp])
                            st_z["smooth_vr2_Z0"] = sm_z0
                            st_z["minimal_Z0"] = float(cont_refs["minimal_paired"]["by_twist"][tw]["Z_0"][sp])
                            st_z["mean_over_smooth_vr2_pct"] = (
                                float(100.0 * st_z["mean"] / sm_z0) if (rn == "K0_fixed" and abs(sm_z0) > 1e-30) else None
                            )
                            rn_agg["sector_amplitudes_s0"][prep_lbl][tw][sp] = st_z

                # Three paths: raw, frozen_32 (p=0 row), fresh_box_32 (diagonal p==s)
                path_defs = {
                    "raw": (
                        lambda r: r["raw"]["+0.050"]["by_branch"][br],
                        lambda r: r["raw"]["-0.050"]["by_branch"][br],
                    ),
                    "frozen_32": (
                        lambda r: r["fresh_box_32_rows"]["+0.000"]["readouts"]["+0.050"]["by_branch"][br],
                        lambda r: r["fresh_box_32_rows"]["+0.000"]["readouts"]["-0.050"]["by_branch"][br],
                    ),
                    "fresh_box_32": (
                        lambda r: r["fresh_box_32_rows"]["+0.050"]["readouts"]["+0.050"]["by_branch"][br],
                        lambda r: r["fresh_box_32_rows"]["-0.050"]["readouts"]["-0.050"]["by_branch"][br],
                    ),
                }

                for pname, (get_p, get_m) in path_defs.items():
                    seed_metrics: dict[str, dict[str, float | None]] = {}
                    for sid in seeds:
                        rec_s = by_n_records[nk][sid]
                        tp = get_p(rec_s)
                        tm = get_m(rec_s)

                        s_vals: dict[str, float | None] = {}
                        for tw in SCREEN_TWISTS:
                            rp = _safe_log_ratio(tp[tw][rn]["tot"]["Z_3"], tp[tw][rn]["tot"]["Z_1"])
                            rm = _safe_log_ratio(tm[tw][rn]["tot"]["Z_3"], tm[tw][rn]["tot"]["Z_1"])
                            s_vals[tw] = None if (rp is None or rm is None) else float((rp - rm) / (2.0 * D_STRAIN))

                        s001, s111 = s_vals["001"], s_vals["111"]
                        if s001 is not None and s111 is not None:
                            delta_g = float(s111 - s001)
                            if has_cont_ref:
                                e001: float | None = float(s001 - sm_001)
                                e111: float | None = float(s111 - sm_111)
                                e_delta: float | None = float(delta_g - sm_delta)
                                rms_2tw: float | None = float(math.sqrt(0.5 * (e001 * e001 + e111 * e111)))
                            else:
                                e001 = e111 = e_delta = rms_2tw = None
                        else:
                            delta_g = e001 = e111 = e_delta = rms_2tw = None

                        row_m: dict[str, float | None] = {
                            "S_001": s001, "S_111": s111, "Delta": delta_g,
                            "e_001": e001, "e_111": e111, "e_Delta": e_delta, "rms_2tw": rms_2tw,
                        }
                        # Signed D_j always valid for every sector & twist
                        for tw in SCREEN_TWISTS:
                            for sp in SECTORS:
                                ep = float(tp[tw][rn][sp]["E"])
                                em = float(tm[tw][rn][sp]["E"])
                                row_m[f"D_{tw}_{sp}"] = float((ep - em) / (2.0 * D_STRAIN))
                        seed_metrics[sid] = row_m

                    per_seed_store[(n_val, br, rn, pname)] = seed_metrics

                    # Aggregate per-seed stats & separate matched_mean (pooled-amplitude) estimator by seed group
                    grp_out: dict[str, Any] = {}
                    for gname, gseeds in groups.items():
                        valid_s001 = [seed_metrics[s]["S_001"] for s in gseeds if seed_metrics[s]["S_001"] is not None]
                        valid_s111 = [seed_metrics[s]["S_111"] for s in gseeds if seed_metrics[s]["S_111"] is not None]
                        valid_both = [s for s in gseeds if seed_metrics[s]["Delta"] is not None]
                        inv_001 = len(gseeds) - len(valid_s001)
                        inv_111 = len(gseeds) - len(valid_s111)
                        inv_both = len(gseeds) - len(valid_both)

                        # Pooled-amplitude (matched_mean) estimator explicitly separated from per-seed mean
                        mm: dict[str, Any] = {}
                        for tw in SCREEN_TWISTS:
                            z1p = float(np.mean([get_p(by_n_records[nk][s])[tw][rn]["tot"]["Z_1"] for s in gseeds]))
                            z3p = float(np.mean([get_p(by_n_records[nk][s])[tw][rn]["tot"]["Z_3"] for s in gseeds]))
                            z1m = float(np.mean([get_m(by_n_records[nk][s])[tw][rn]["tot"]["Z_1"] for s in gseeds]))
                            z3m = float(np.mean([get_m(by_n_records[nk][s])[tw][rn]["tot"]["Z_3"] for s in gseeds]))
                            rp_m = _safe_log_ratio(z3p, z1p)
                            rm_m = _safe_log_ratio(z3m, z1m)
                            mm[f"S_{tw}"] = None if (rp_m is None or rm_m is None) else float((rp_m - rm_m) / (2.0 * D_STRAIN))
                        if mm["S_001"] is not None and mm["S_111"] is not None:
                            mm["Delta"] = float(mm["S_111"] - mm["S_001"])
                            if has_cont_ref:
                                mm["e_001"] = float(mm["S_001"] - sm_001)
                                mm["e_111"] = float(mm["S_111"] - sm_111)
                                mm["e_Delta"] = float(mm["Delta"] - sm_delta)
                                mm["rms_2tw"] = float(math.sqrt(0.5 * (mm["e_001"] ** 2 + mm["e_111"] ** 2)))
                            else:
                                mm["e_001"] = mm["e_111"] = mm["e_Delta"] = mm["rms_2tw"] = None
                        else:
                            mm["Delta"] = mm["e_001"] = mm["e_111"] = mm["e_Delta"] = mm["rms_2tw"] = None

                        d_signed_grp: dict[str, Any] = {}
                        for tw in SCREEN_TWISTS:
                            d_signed_grp[tw] = {
                                sp: _stats_with_t_ci_and_loo([float(seed_metrics[s][f"D_{tw}_{sp}"]) for s in gseeds])
                                for sp in SECTORS
                            }

                        grp_out[gname] = {
                            "n_seeds_total": len(gseeds),
                            "invalid_log_counts": {"001": inv_001, "111": inv_111, "both": inv_both},
                            "per_seed": {
                                "S_001": _stats_with_t_ci_and_loo([float(v) for v in valid_s001]),
                                "S_111": _stats_with_t_ci_and_loo([float(v) for v in valid_s111]),
                                "Delta": _stats_with_t_ci_and_loo([float(seed_metrics[s]["Delta"]) for s in valid_both]),
                                "e_001": _stats_with_t_ci_and_loo([float(seed_metrics[s]["e_001"]) for s in valid_both if seed_metrics[s]["e_001"] is not None]),
                                "e_111": _stats_with_t_ci_and_loo([float(seed_metrics[s]["e_111"]) for s in valid_both if seed_metrics[s]["e_111"] is not None]),
                                "e_Delta": _stats_with_t_ci_and_loo([float(seed_metrics[s]["e_Delta"]) for s in valid_both if seed_metrics[s]["e_Delta"] is not None]),
                                "rms_2tw": _stats_with_t_ci_and_loo([float(seed_metrics[s]["rms_2tw"]) for s in valid_both if seed_metrics[s]["rms_2tw"] is not None]),
                            },
                            "matched_mean": mm,
                            "signed_D": d_signed_grp,
                        }

                    rn_agg["paths"][pname] = {"by_group": grp_out, "per_seed_values": seed_metrics}

                # Exact 3-term symmetric decomposition on R (tot) and E (bos, ferm, tot)
                decomp_keys = (
                    "S_0", "S_plus", "S_minus", "S_fixed", "S_path",
                    "B_p05", "B_0", "B_m05",
                    "S_path_minus_S0", "term1_S_fixed_minus_S0",
                    "term2_zero_readout_offset", "term3_even_remainder", "prep_contribution_sum",
                )
                for tw in SCREEN_TWISTS:
                    # Log-ratio R on tot
                    per_seed_dr: dict[str, Any] = {}
                    for sid in seeds:
                        rows = by_n_records[nk][sid]["fresh_box_32_rows"]
                        r_grid = {
                            pk: {
                                sk: _safe_log_ratio(
                                    rows[pk]["readouts"][sk]["by_branch"][br][tw][rn]["tot"]["Z_3"],
                                    rows[pk]["readouts"][sk]["by_branch"][br][tw][rn]["tot"]["Z_1"],
                                )
                                for sk in ("-0.050", "+0.000", "+0.050")
                            }
                            for pk in ("-0.050", "+0.000", "+0.050")
                        }
                        per_seed_dr[sid] = _decomp_3term_from_grid(r_grid)

                    grp_dr: dict[str, Any] = {}
                    for gname, gseeds in groups.items():
                        val_s = [s for s in gseeds if per_seed_dr[s]["valid"]]
                        grp_dr[gname] = {
                            "n_seeds_total": len(gseeds),
                            "invalid_log_count": len(gseeds) - len(val_s),
                            "metrics": {
                                dk: _stats_with_t_ci_and_loo([float(per_seed_dr[s][dk]) for s in val_s])
                                for dk in decomp_keys
                            },
                        }
                    rn_agg["decomposition_R_tot"][tw] = {"by_group": grp_dr, "per_seed": per_seed_dr}

                    # Signed E on all 3 sectors (always 100% valid!)
                    rn_agg["decomposition_E"][tw] = {}
                    for sp in SECTORS:
                        per_seed_de: dict[str, Any] = {}
                        for sid in seeds:
                            rows = by_n_records[nk][sid]["fresh_box_32_rows"]
                            e_grid = {
                                pk: {
                                    sk: float(rows[pk]["readouts"][sk]["by_branch"][br][tw][rn][sp]["E"])
                                    for sk in ("-0.050", "+0.000", "+0.050")
                                }
                                for pk in ("-0.050", "+0.000", "+0.050")
                            }
                            per_seed_de[sid] = _decomp_3term_from_grid(e_grid)
                        grp_de: dict[str, Any] = {}
                        for gname, gseeds in groups.items():
                            grp_de[gname] = {
                                "n_seeds_total": len(gseeds),
                                "metrics": {
                                    dk: _stats_with_t_ci_and_loo([float(per_seed_de[s][dk]) for s in gseeds])
                                    for dk in decomp_keys
                                },
                            }
                        rn_agg["decomposition_E"][tw][sp] = {"by_group": grp_de, "per_seed": per_seed_de}

                # Also compute Delta = (111 - 001) 3-term decomposition for R_tot directly per seed
                delta_dr_per_seed: dict[str, Any] = {}
                for sid in seeds:
                    d001 = rn_agg["decomposition_R_tot"]["001"]["per_seed"][sid]
                    d111 = rn_agg["decomposition_R_tot"]["111"]["per_seed"][sid]
                    if d001["valid"] and d111["valid"]:
                        row_d = {"valid": True}
                        for dk in decomp_keys:
                            row_d[dk] = float(d111[dk] - d001[dk])
                        row_d["identity_abs_err"] = abs(
                            row_d["S_path_minus_S0"]
                            - (row_d["term1_S_fixed_minus_S0"] + row_d["prep_contribution_sum"])
                        )
                        delta_dr_per_seed[sid] = row_d
                    else:
                        delta_dr_per_seed[sid] = {"valid": False}
                grp_delta_dr: dict[str, Any] = {}
                for gname, gseeds in groups.items():
                    val_s = [s for s in gseeds if delta_dr_per_seed[s]["valid"]]
                    grp_delta_dr[gname] = {
                        "n_seeds_total": len(gseeds),
                        "invalid_log_count": len(gseeds) - len(val_s),
                        "metrics": {
                            dk: _stats_with_t_ci_and_loo([float(delta_dr_per_seed[s][dk]) for s in val_s])
                            for dk in decomp_keys
                        },
                    }
                rn_agg["decomposition_R_tot"]["Delta_111_minus_001"] = {
                    "by_group": grp_delta_dr,
                    "per_seed": delta_dr_per_seed,
                }

                br_agg["by_reg"][rn] = rn_agg
            n_agg["by_branch"][br] = br_agg
        by_n_agg[nk] = n_agg

    # Prespecified paired endpoint comparison: n_hi - n_lo (576 - 144 on full grid)
    sorted_n = sorted(n_grid)
    endpoint_comp: dict[str, Any] = {"available": False}
    if len(sorted_n) >= 2:
        n_lo, n_hi = sorted_n[0], sorted_n[-1]
        endpoint_comp = {"available": True, "n_lo": int(n_lo), "n_hi": int(n_hi), "by_branch": {}}
        for br in BRANCHES:
            endpoint_comp["by_branch"][br] = {}
            for rn in REGS:
                endpoint_comp["by_branch"][br][rn] = {}
                for pname in ("raw", "frozen_32", "fresh_box_32"):
                    st_lo = per_seed_store[(n_lo, br, rn, pname)]
                    st_hi = per_seed_store[(n_hi, br, rn, pname)]
                    grp_ep: dict[str, Any] = {}
                    for gname, gseeds in groups.items():
                        ep_m: dict[str, Any] = {}
                        for mkey in ("e_Delta", "e_001", "e_111", "rms_2tw", "Delta", "S_001", "S_111"):
                            diffs = [
                                float(st_hi[s][mkey] - st_lo[s][mkey])
                                for s in gseeds
                                if (st_hi[s][mkey] is not None and st_lo[s][mkey] is not None)
                            ]
                            abs_diffs = [
                                float(abs(st_hi[s][mkey]) - abs(st_lo[s][mkey]))
                                for s in gseeds
                                if (st_hi[s][mkey] is not None and st_lo[s][mkey] is not None)
                            ]
                            ep_m[mkey] = {
                                "diff_hi_minus_lo": _stats_with_t_ci_and_loo(diffs),
                                "abs_diff_hi_minus_lo": _stats_with_t_ci_and_loo(abs_diffs),
                                "n_invalid_pairs": len(gseeds) - len(diffs),
                            }
                        # Also signed D_tot endpoint diffs (always 100% valid)
                        for tw in SCREEN_TWISTS:
                            for sp in SECTORS:
                                dkey = f"D_{tw}_{sp}"
                                diffs_d = [float(st_hi[s][dkey] - st_lo[s][dkey]) for s in gseeds]
                                ep_m[dkey] = {"diff_hi_minus_lo": _stats_with_t_ci_and_loo(diffs_d)}
                        grp_ep[gname] = ep_m
                    endpoint_comp["by_branch"][br][rn][pname] = {"by_group": grp_ep}

    return {
        "by_N": by_n_agg,
        "endpoint_comparison": endpoint_comp,
    }



# ==============================================================================
# 6. ANCHORED MANIFEST, CROSS-BLAS VALIDATOR, LIVE REPLAY, & SWAPPED-TABLE TEST
# ==============================================================================


def _iter_all_state_entries(by_n_records: dict[str, dict[str, Any]], n_grid: tuple[int, ...], seeds: tuple[str, ...]):
    """Yield canonical tuples (state_key, n_val, seed_id, kind, prep_k, read_k, pts_frac_list, state_rec)."""
    for n_val in n_grid:
        nk = str(n_val)
        n_map = by_n_records.get(nk)
        if not isinstance(n_map, dict):
            continue
        for seed_id in seeds:
            srec = n_map.get(seed_id)
            if not isinstance(srec, dict):
                continue
            pts_raw_frac = srec.get("pts_raw_frac")
            raw_map = srec.get("raw")
            if isinstance(raw_map, dict):
                for s in STRAINS:
                    sk = _skey(s)
                    st = raw_map.get(sk)
                    if isinstance(st, dict):
                        yield (f"N{n_val}:{seed_id}:raw:p{sk}:s{sk}", n_val, seed_id, "raw", sk, sk, pts_raw_frac, st)
            rows = srec.get("fresh_box_32_rows")
            if isinstance(rows, dict):
                for p in STRAINS:
                    pk = _skey(p)
                    row = rows.get(pk)
                    if not isinstance(row, dict):
                        continue
                    pf = row.get("pts_frac")
                    r_map = row.get("readouts")
                    if isinstance(r_map, dict):
                        for s in STRAINS:
                            sk = _skey(s)
                            st = r_map.get(sk)
                            if isinstance(st, dict):
                                yield (f"N{n_val}:{seed_id}:fresh_box_32:p{pk}:s{sk}", n_val, seed_id, "fresh_box_32", pk, sk, pf, st)


def _state_raw_response_obj(st: dict[str, Any]) -> dict[str, Any]:
    obj: dict[str, Any] = {"by_branch": st.get("by_branch")}
    if "scalar_s0_all8" in st:
        sc = st["scalar_s0_all8"]
        obj["scalar_s0_all8_by_twist"] = sc.get("by_twist") if isinstance(sc, dict) else sc
    return obj


def _state_geometry_obj(st: dict[str, Any]) -> dict[str, Any]:
    obj: dict[str, Any] = {"geometry": st.get("geometry")}
    for fk in ("flips_vs_raw_s0", "flips_vs_own_prep", "flips_vs_fresh_p0_s0", "flips_vs_frozen_32_s"):
        if fk in st:
            obj[fk] = st[fk]
    return obj


def build_anchored_manifest(doc: dict[str, Any]) -> dict[str, Any]:
    """
    Build separate anchored provenance manifest binding every (N, seed, state_kind,
    prep_s, readout_s) state's coordinates, box, step count, geometry, and raw responses
    together with pinned code, protocol, and results payload digests (GPT Pro §4).
    """
    payload = doc["payload"]
    meta = payload["metadata"]
    n_grid = tuple(int(v) for v in meta["n_grid"])
    seeds = tuple(str(v) for v in meta["seeds"])
    by_n = payload["by_N"]

    states: dict[str, Any] = {}
    for skey, n_val, seed_id, kind, pk, rk, pts_frac, st in _iter_all_state_entries(by_n, n_grid, seeds):
        states[skey] = {
            "N": int(n_val),
            "seed_id": seed_id,
            "state_kind": kind,
            "prep_s": float(st["prep_s"]),
            "readout_s": float(st["readout_s"]),
            "step_count": int(st["step_count"]),
            "box_Ls": [float(v) for v in st["box_Ls"]],
            "harmonic_h": 1,
            "branches": list(BRANCHES),
            "twists": list(SCREEN_TWISTS),
            "regs": list(REGS),
            "coord_sha256": _canonical_sha256(pts_frac),
            "geometry_sha256": _canonical_sha256(_state_geometry_obj(st)),
            "raw_responses_sha256": _canonical_sha256(_state_raw_response_obj(st)),
        }

    m_payload = {
        "manifest_version": "probe58h2b_manifest_v1",
        "script_version": meta["script_version"],
        "script_sha256": meta["script_sha256"],
        "engine_version": meta["engine_version"],
        "engine_sha256": meta["engine_sha256"],
        "upstream_p58h2a_payload_sha256": meta.get("upstream_p58h2a_payload_sha256"),
        "results_payload_sha256": doc["payload_sha256"],
        "protocol": meta["protocol"],
        "n_grid": list(n_grid),
        "seeds": list(seeds),
        "n_states": int(len(states)),
        "states": states,
    }
    return {
        "manifest_payload_sha256": _canonical_sha256(m_payload),
        "manifest_payload": m_payload,
    }


def _check_finite_recursive(obj: Any, path: str, errors: list[str], max_errs: int = 30) -> None:
    if len(errors) >= max_errs:
        return
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return
    if isinstance(obj, (int, float)):
        if not math.isfinite(float(obj)):
            errors.append(f"non-finite number at {path}: {obj!r}")
        return
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            _check_finite_recursive(item, f"{path}[{idx}]", errors, max_errs)
            if len(errors) >= max_errs:
                return
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite_recursive(v, f"{path}.{k}", errors, max_errs)
            if len(errors) >= max_errs:
                return


def _compare_numeric_recursive(
    actual: Any,
    expected: Any,
    path: str,
    errors: list[str],
    *,
    rtol: float = 1e-10,
    atol: float = 1e-12,
    residual_caps: dict[str, float] | None = None,
    max_errs: int = 30,
) -> None:
    if len(errors) >= max_errs:
        return
    if isinstance(expected, dict):
        if not isinstance(actual, dict):
            errors.append(f"type mismatch at {path}: expected dict, got {type(actual).__name__}")
            return
        if set(actual.keys()) != set(expected.keys()):
            missing = sorted(set(expected.keys()) - set(actual.keys()))
            extra = sorted(set(actual.keys()) - set(expected.keys()))
            errors.append(f"keys mismatch at {path}: missing={missing[:5]}, extra={extra[:5]}")
            return
        for k in sorted(expected.keys()):
            _compare_numeric_recursive(
                actual[k], expected[k], f"{path}.{k}", errors,
                rtol=rtol, atol=atol, residual_caps=residual_caps, max_errs=max_errs,
            )
            if len(errors) >= max_errs:
                return
        return
    if isinstance(expected, list):
        if not isinstance(actual, list) or len(actual) != len(expected):
            errors.append(f"list mismatch at {path}: actual={type(actual).__name__}, expected_len={len(expected)}")
            return
        for i, (a, b) in enumerate(zip(actual, expected)):
            _compare_numeric_recursive(
                a, b, f"{path}[{i}]", errors,
                rtol=rtol, atol=atol, residual_caps=residual_caps, max_errs=max_errs,
            )
            if len(errors) >= max_errs:
                return
        return
    if isinstance(expected, bool) or expected is None or isinstance(expected, str):
        if actual != expected:
            errors.append(f"value mismatch at {path}: got {actual!r}, expected {expected!r}")
        return
    if isinstance(expected, (int, float)):
        if not _is_finite_num(actual):
            errors.append(f"non-finite or non-numeric value at {path}: {actual!r}")
            return
        fa, fb = float(actual), float(expected)
        if residual_caps is not None:
            leaf = path.rsplit(".", 1)[-1]
            if leaf in residual_caps:
                cap = residual_caps[leaf]
                if fa < 0.0 or fa > cap or fb < 0.0 or fb > cap:
                    errors.append(f"residual cap exceeded at {path}: actual={fa:.3e}, regen={fb:.3e}, cap={cap:.3e}")
                return
        tol = atol + rtol * max(abs(fa), abs(fb))
        if abs(fa - fb) > tol:
            errors.append(f"numeric mismatch at {path}: actual={fa:.15g}, expected={fb:.15g}, diff={abs(fa - fb):.3e} > tol={tol:.3e}")
        return
    if actual != expected:
        errors.append(f"mismatch at {path}: got {actual!r}, expected {expected!r}")


def _replay_single_state_task(task: dict[str, Any]) -> dict[str, Any]:
    """Worker: rebuild Voronoi faces & recompute full VR2 optics directly from persisted pts_frac."""
    skey = str(task["state_key"])
    n_val = int(task["N"])
    readout_s = float(task["readout_s"])
    pts_frac = np.asarray(task["pts_frac"], dtype=np.float64)
    incl_sc8 = bool(task["has_scalar_s0_all8"])
    stored_geom = task["stored_geometry"]
    stored_br = task["stored_by_branch"]
    stored_sc8 = task.get("stored_scalar_s0_all8")

    Ls = _box_Ls(readout_s)
    pts = pts_frac * np.asarray(Ls, dtype=np.float64)[None, :]
    faces = _build_voronoi_faces_fast(pts, Ls)
    geom = _geometry_and_directional_moments(pts, Ls, faces, readout_s)
    by_br, sc8 = _eval_mesh_screen_vr2(pts, readout_s, faces, n_val, include_all8_scalar_s0=incl_sc8)

    max_geom_diff = 0.0
    for k, v_exp in geom.items():
        if k not in stored_geom or not _is_finite_num(stored_geom[k]):
            return {"state_key": skey, "ok": False, "error": f"missing/nonfinite stored geometry[{k}]"}
        d = abs(float(stored_geom[k]) - float(v_exp))
        rel = d / max(abs(float(v_exp)), 1.0)
        max_geom_diff = max(max_geom_diff, rel)

    max_opt_diff = 0.0
    for br in BRANCHES:
        for tw in SCREEN_TWISTS:
            for rn in REGS:
                for sp in SECTORS:
                    a = stored_br[br][tw][rn][sp]
                    b = by_br[br][tw][rn][sp]
                    for fk in ("Z_1", "Z_3", "E"):
                        if not _is_finite_num(a.get(fk)):
                            return {"state_key": skey, "ok": False, "error": f"nonfinite stored {br}/{tw}/{rn}/{sp}/{fk}"}
                        d = abs(float(a[fk]) - float(b[fk]))
                        rel = d / max(abs(float(b[fk])), 1.0)
                        max_opt_diff = max(max_opt_diff, rel)

    max_sc8_diff = 0.0
    if incl_sc8:
        if not isinstance(stored_sc8, dict) or sc8 is None:
            return {"state_key": skey, "ok": False, "error": "missing scalar_s0_all8 on replay"}
        for tw in ALL_TWISTS:
            for rn in REGS:
                for zk in ("Z_1", "Z_3", "Z_avg", "E"):
                    av = stored_sc8["by_twist"][tw][rn][zk]
                    bv = sc8["by_twist"][tw][rn][zk]
                    if not _is_finite_num(av):
                        return {"state_key": skey, "ok": False, "error": f"nonfinite stored sc8 {tw}/{rn}/{zk}"}
                    rel = abs(float(av) - float(bv)) / max(abs(float(bv)), 1.0)
                    max_sc8_diff = max(max_sc8_diff, rel)

    ok = bool(max_geom_diff <= 1e-10 and max_opt_diff <= 1e-10 and max_sc8_diff <= 1e-10)
    return {
        "state_key": skey,
        "ok": ok,
        "max_geom_rel_diff": float(max_geom_diff),
        "max_opt_rel_diff": float(max_opt_diff),
        "max_sc8_rel_diff": float(max_sc8_diff),
        "error": None if ok else f"replay diff exceeded 1e-10: geom={max_geom_diff:.3e}, opt={max_opt_diff:.3e}, sc8={max_sc8_diff:.3e}",
    }


def _replay_full_lloyd_chain_task(task: dict[str, Any]) -> dict[str, Any]:
    """Worker: full end-to-end seed -> 32-step Lloyd -> 3 readout columns -> optics replay."""
    n_val = int(task["N"])
    seed_id = str(task["seed_id"])
    prep_s = float(task["prep_s"])
    stored_pts_frac = np.asarray(task["stored_pts_frac"], dtype=np.float64)
    stored_readouts = task["stored_readouts"]

    out = _worker_n_seed_prep((n_val, seed_id, prep_s))
    coord_diff = float(np.max(np.abs(out["pts_fresh_frac"] - stored_pts_frac)))
    max_opt_diff = 0.0
    for s in STRAINS:
        sk = _skey(s)
        a_br = stored_readouts[sk]["by_branch"]
        b_br = out["fresh_cols"][sk]["by_branch"]
        for br in BRANCHES:
            for tw in SCREEN_TWISTS:
                for rn in REGS:
                    for sp in SECTORS:
                        for fk in ("Z_1", "Z_3", "E"):
                            d = abs(float(a_br[br][tw][rn][sp][fk]) - float(b_br[br][tw][rn][sp][fk]))
                            rel = d / max(abs(float(b_br[br][tw][rn][sp][fk])), 1.0)
                            max_opt_diff = max(max_opt_diff, rel)
    ok = bool(coord_diff <= 1e-12 and max_opt_diff <= 1e-10)
    return {
        "chain_key": f"N{n_val}:{seed_id}:fresh_box_32:p{_skey(prep_s)}",
        "ok": ok,
        "coord_max_abs_diff": float(coord_diff),
        "opt_max_rel_diff": float(max_opt_diff),
        "error": None if ok else f"full Lloyd chain replay failed: coord={coord_diff:.3e}, opt={max_opt_diff:.3e}",
    }


def _select_replay_keys(
    all_entries: list[tuple[str, int, str, str, str, str, Any, dict[str, Any]]],
    n_grid: tuple[int, ...],
    seeds: tuple[str, ...],
    replay_mode: str,
) -> tuple[list[str], tuple[int, str, float] | None]:
    """Deterministically choose state keys for live coordinate-to-optics replay and 1 full Lloyd chain."""
    if replay_mode == "none":
        return [], None
    sorted_n = sorted(n_grid)
    n_lo, n_hi = sorted_n[0], sorted_n[-1]
    selected: list[str] = []
    seen: set[str] = set()

    def _add(k: str) -> None:
        if k not in seen:
            seen.add(k)
            selected.append(k)

    entry_map = {e[0]: e for e in all_entries}
    if replay_mode == "full-endpoints":
        # 100% of endpoint states (n_lo and n_hi, all seeds, all raw + all 9 fresh_box_32 cells)
        for e in all_entries:
            if e[1] in (n_lo, n_hi):
                _add(e[0])
        # Plus stratified sample of intermediate N states (cross-reads & diagonals across seed halves)
        mid_ns = [nv for nv in sorted_n if nv not in (n_lo, n_hi)]
        for mn in mid_ns:
            pick_seeds = [seeds[0], seeds[-1]] if len(seeds) > 1 else [seeds[0]]
            for sid in pick_seeds:
                for cand in (
                    f"N{mn}:{sid}:raw:p+0.000:s+0.000",
                    f"N{mn}:{sid}:fresh_box_32:p+0.050:s+0.050",
                    f"N{mn}:{sid}:fresh_box_32:p+0.050:s+0.000",
                    f"N{mn}:{sid}:fresh_box_32:p-0.050:s+0.050",
                ):
                    if cand in entry_map:
                        _add(cand)
    elif replay_mode == "stratified":
        # Deterministic stratified coverage across EVERY N, BOTH seed halves, raw, diag, off-diag, & s=0 sc8
        s_arch = next((s for s in ARCHIVED_SEEDS if s in seeds), seeds[0])
        s_fresh = next((s for s in FRESH_SEEDS if s in seeds), seeds[-1])
        for nv in sorted_n:
            for cand in (
                f"N{nv}:{s_arch}:raw:p+0.000:s+0.000",
                f"N{nv}:{s_arch}:fresh_box_32:p+0.050:s+0.050",
                f"N{nv}:{s_fresh}:fresh_box_32:p+0.050:s+0.000",
                f"N{nv}:{s_fresh}:fresh_box_32:p-0.050:s+0.050",
            ):
                if cand in entry_map:
                    _add(cand)
        # Ensure s=0 unstrained fresh_box_32 8-twist scalar is also replayed
        cand_sc8 = f"N{n_lo}:{s_fresh}:fresh_box_32:p+0.000:s+0.000"
        if cand_sc8 in entry_map:
            _add(cand_sc8)
    else:
        raise ValueError(f"Unknown replay_mode: {replay_mode!r}")

    # Full seed -> 32-step Lloyd -> optics chain at smallest N (prefer fresh_s0)
    chain_seed = next((s for s in FRESH_SEEDS if s in seeds), seeds[0])
    chain_spec = (n_lo, chain_seed, +0.05)
    return selected, chain_spec


def _swap_001_111_in_state(st: dict[str, Any]) -> None:
    for br in BRANCHES:
        b = st["by_branch"][br]
        b["001"], b["111"] = b["111"], b["001"]


def _verify_single_state_against_manifest(
    skey: str, pts_frac: Any, st: dict[str, Any], m_state: dict[str, Any], errors: list[str]
) -> None:
    if _canonical_sha256(pts_frac) != m_state.get("coord_sha256"):
        errors.append(f"manifest coord_sha256 mismatch on {skey}")
    if _canonical_sha256(_state_geometry_obj(st)) != m_state.get("geometry_sha256"):
        errors.append(f"manifest geometry_sha256 mismatch on {skey}")
    if _canonical_sha256(_state_raw_response_obj(st)) != m_state.get("raw_responses_sha256"):
        errors.append(f"manifest raw_responses_sha256 mismatch on {skey}")
    if int(st.get("step_count", -1)) != int(m_state.get("step_count", -2)):
        errors.append(f"manifest step_count mismatch on {skey}")
    if st.get("box_Ls") != m_state.get("box_Ls"):
        errors.append(f"manifest box_Ls mismatch on {skey}")


def validate_results_doc(
    doc: Any,
    *,
    manifest: dict[str, Any] | None = None,
    replay_mode: str = "stratified",
    replay_workers: int = 1,
    run_swapped_table_test: bool = True,
    p58h2a_path: pathlib.Path | None = None,
    check_live_code_hashes: bool = True,
) -> tuple[bool, list[str], dict[str, Any]]:
    """
    Hardened offline + live-replay validator closing all Probe 58H-2A R2 findings and
    GPT Pro §4 requirements. Returns (valid, errors, report) cleanly even on malformed input.
    """
    try:
        return _validate_results_doc_impl(
            doc,
            manifest=manifest,
            replay_mode=replay_mode,
            replay_workers=replay_workers,
            run_swapped_table_test=run_swapped_table_test,
            p58h2a_path=p58h2a_path,
            check_live_code_hashes=check_live_code_hashes,
        )
    except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, ArithmeticError, AttributeError) as exc:
        return False, [f"malformed document structure: {type(exc).__name__}: {exc}"], {"replay_mode": replay_mode}


def _validate_results_doc_impl(
    doc: Any,
    *,
    manifest: dict[str, Any] | None = None,
    replay_mode: str = "stratified",
    replay_workers: int = 1,
    run_swapped_table_test: bool = True,
    p58h2a_path: pathlib.Path | None = None,
    check_live_code_hashes: bool = True,
) -> tuple[bool, list[str], dict[str, Any]]:
    errors: list[str] = []
    report: dict[str, Any] = {
        "replay_mode": replay_mode,
        "states_replayed": 0,
        "total_states": 0,
        "coverage_fraction": 0.0,
        "endpoint_states_replayed": 0,
        "endpoint_states_total": 0,
        "lloyd_chain_replayed": None,
        "swapped_table_self_test": None,
    }

    if not isinstance(doc, dict) or not isinstance(doc.get("payload"), dict):
        return False, ["top-level document must be a dict with dict 'payload'"], report

    payload = doc["payload"]
    _check_finite_recursive(payload, "payload", errors)
    if errors:
        return False, errors, report

    # 1. Top-level canonical payload SHA-256, provenance, & frozen protocol (H1, M1)
    try:
        actual_sha = _canonical_sha256(payload)
    except Exception as exc:
        return False, [f"failed to serialize payload canonically: {exc}"], report
    if doc.get("payload_sha256") != actual_sha:
        errors.append(f"payload_sha256 mismatch: header={doc.get('payload_sha256')}, computed={actual_sha}")

    meta = payload.get("metadata")
    if not isinstance(meta, dict):
        return False, errors + ["missing metadata dict"], report
    if meta.get("script_version") != PROBE58H2B_VERSION:
        errors.append(f"script_version mismatch: got {meta.get('script_version')!r}")
    if meta.get("engine_version") != EXPECTED_ENGINE_VERSION:
        errors.append(f"engine_version mismatch: got {meta.get('engine_version')!r}")
    if meta.get("engine_sha256") != EXPECTED_ENGINE_SHA256:
        errors.append(f"engine_sha256 mismatch: got {meta.get('engine_sha256')!r}")
    if meta.get("upstream_p58h2a_payload_sha256") != EXPECTED_P58H2A_PAYLOAD_SHA256:
        errors.append("metadata.upstream_p58h2a_payload_sha256 mismatch")
    if meta.get("protocol") != _expected_protocol():
        errors.append("metadata.protocol does not match frozen protocol constants")

    if check_live_code_hashes:
        eng_path = HERE / "probe58_optics_engine.py"
        scr_path = pathlib.Path(__file__).resolve()
        if eng_path.exists() and _sha256_file(eng_path) != EXPECTED_ENGINE_SHA256:
            errors.append("live probe58_optics_engine.py SHA-256 differs from EXPECTED_ENGINE_SHA256")
        if scr_path.exists() and meta.get("script_sha256") != _sha256_file(scr_path):
            errors.append("metadata.script_sha256 differs from live script SHA-256")

    raw_ngrid = meta.get("n_grid")
    raw_seeds = meta.get("seeds")
    if not isinstance(raw_ngrid, list) or not raw_ngrid or not all(isinstance(v, int) and not isinstance(v, bool) and v > 0 for v in raw_ngrid):
        return False, errors + ["invalid metadata.n_grid"], report
    if len(set(raw_ngrid)) != len(raw_ngrid) or raw_ngrid != sorted(raw_ngrid):
        return False, errors + [f"metadata.n_grid must be strictly increasing without duplicates: {raw_ngrid!r}"], report
    if not isinstance(raw_seeds, list) or not raw_seeds or not all(isinstance(v, str) and bool(v) for v in raw_seeds):
        return False, errors + ["invalid metadata.seeds"], report
    if len(set(raw_seeds)) != len(raw_seeds):
        return False, errors + [f"duplicate seeds detected in metadata.seeds: {raw_seeds!r}"], report
    n_grid = tuple(int(v) for v in raw_ngrid)
    seeds = tuple(str(v) for v in raw_seeds)

    # 2. Separate anchored manifest verification against independently derived manifest (M1)
    if manifest is not None:
        if not isinstance(manifest, dict) or not isinstance(manifest.get("manifest_payload"), dict):
            errors.append("manifest must be a dict with 'manifest_payload'")
        else:
            mp = manifest["manifest_payload"]
            _check_finite_recursive(mp, "manifest_payload", errors)
            if manifest.get("manifest_payload_sha256") != _canonical_sha256(mp):
                errors.append("manifest_payload_sha256 mismatch")
            if mp.get("results_payload_sha256") != actual_sha:
                errors.append("manifest results_payload_sha256 does not match results payload_sha256")
            if mp.get("script_sha256") != meta.get("script_sha256"):
                errors.append("manifest script_sha256 mismatch")
            if mp.get("engine_sha256") != EXPECTED_ENGINE_SHA256:
                errors.append("manifest engine_sha256 mismatch")
            try:
                exp_mf = build_anchored_manifest(doc)["manifest_payload"]
                if mp != exp_mf:
                    errors.append("manifest_payload differs from independently derived anchored manifest")
            except Exception as exc:
                errors.append(f"failed to derive expected anchored manifest: {exc}")

    # 3. Cross-BLAS numeric regeneration of continuum_references + Fourier residual reconciliation (M5)
    cont_stored = payload.get("continuum_references")
    if not isinstance(cont_stored, dict):
        errors.append("missing continuum_references dict")
    else:
        try:
            cont_regen = compute_continuum_references(n_grid)
        except Exception as exc:
            errors.append(f"continuum regeneration failed: {exc}")
            cont_regen = None
        if cont_regen is not None:
            residual_caps = {
                "k0_deriv_fd_rel_err": 1e-6,
                "proper_time_quad_rel_160_vs_224": 1e-11,
                "minimal_direct_sum_bos_rel_err": 1e-10,
                "minimal_direct_sum_tot_rel_err": 1e-10,
                "minimal_direct_sum_prod_bos_rel_err": 1e-3,
                "minimal_direct_sum_prod_tot_rel_err": 1e-4,
                "minimal_max_log_ratio_err": 1e-12,
                "vr2_ferm_nmax_rel_5_vs_6": 1e-11,
                "max_rel_err": 1e-6,
                "rel_err": 1e-6,
                "vr2_max_abs_diff_vs_gpt_table": 1e-4,
            }
            c_st_main = {k: v for k, v in cont_stored.items() if k != "vr2_fourier_block_check"}
            c_rg_main = {k: v for k, v in cont_regen.items() if k != "vr2_fourier_block_check"}
            _compare_numeric_recursive(
                c_st_main, c_rg_main, "continuum_references", errors,
                rtol=1e-10, atol=1e-12, residual_caps=residual_caps,
            )
            fb_st = cont_stored.get("vr2_fourier_block_check")
            fb_rg = cont_regen.get("vr2_fourier_block_check")
            if not isinstance(fb_st, dict) or not isinstance(fb_st.get("cases"), list) or len(fb_st["cases"]) == 0:
                errors.append("continuum_references.vr2_fourier_block_check.cases missing or empty")
            else:
                _compare_numeric_recursive(
                    fb_st, fb_rg, "continuum_references.vr2_fourier_block_check", errors,
                    rtol=1e-6, atol=1e-11, residual_caps=residual_caps,
                )
                # M5: Independently recompute Fourier residuals from stored amplitudes & tighten z_an check
                if len(fb_st["cases"]) == len(fb_rg["cases"]):
                    recomp_rels: list[float] = []
                    for idx_c, (c_st, c_rg) in enumerate(zip(fb_st["cases"], fb_rg["cases"])):
                        if not isinstance(c_st, dict):
                            errors.append(f"fourier case[{idx_c}] not a dict")
                            continue
                        z_fd_s = _strict_num(c_st.get("z_fd"), f"fb[{idx_c}].z_fd")
                        z_an_s = _strict_num(c_st.get("z_an"), f"fb[{idx_c}].z_an")
                        rel_s = _strict_num(c_st.get("rel_err"), f"fb[{idx_c}].rel_err")
                        z_an_r = _strict_num(c_rg["z_an"], f"fb_rg[{idx_c}].z_an")
                        if abs(z_an_s - z_an_r) > 1e-13 + 1e-11 * max(abs(z_an_s), abs(z_an_r)):
                            errors.append(f"fourier case[{idx_c}] z_an mismatch vs regenerated analytic sum")
                        rel_recomp = abs(z_fd_s - z_an_s) / max(abs(z_an_s), 1e-30)
                        if abs(rel_recomp - rel_s) > 1e-14 or rel_recomp > 1e-6:
                            errors.append(
                                f"fourier case[{idx_c}] inconsistent rel_err: stored={rel_s:.3e}, recomputed={rel_recomp:.3e}"
                            )
                        recomp_rels.append(rel_recomp)
                    if recomp_rels:
                        max_rel_s = _strict_num(fb_st.get("max_rel_err"), "fb.max_rel_err")
                        if abs(max(recomp_rels) - max_rel_s) > 1e-14 or max_rel_s > 1e-6:
                            errors.append(
                                f"fourier max_rel_err inconsistent: stored={max_rel_s:.3e}, recomputed={max(recomp_rels):.3e}"
                            )

    # 4. Complete state-by-state structural, geometry, flip, trajectory, E/tot, & manifest checks (H3, M1, M2)
    by_n = payload.get("by_N")
    if not isinstance(by_n, dict) or set(by_n.keys()) != {str(n) for n in n_grid}:
        return False, errors + ["by_N keys do not match metadata.n_grid"], report

    all_entries = list(_iter_all_state_entries(by_n, n_grid, seeds))
    expected_total_states = len(n_grid) * len(seeds) * 12
    report["total_states"] = len(all_entries)
    if len(all_entries) != expected_total_states or len({e[0] for e in all_entries}) != expected_total_states:
        errors.append(f"state count mismatch: got {len(all_entries)}, expected {expected_total_states} unique states")

    if manifest is not None and isinstance(manifest.get("manifest_payload"), dict):
        m_states = manifest["manifest_payload"].get("states")
        if not isinstance(m_states, dict) or set(m_states.keys()) != {e[0] for e in all_entries}:
            errors.append("manifest state key set does not match results state keys")
        else:
            for skey, _nv, _sid, _kind, _pk, _rk, pts_frac, st in all_entries:
                _verify_single_state_against_manifest(skey, pts_frac, st, m_states[skey], errors)
                if len(errors) >= 30:
                    break

    req_geom_keys = {
        "n_faces", "nonmin_faces", "vol_sum_rel_err", "flux_balance_max_err",
        "fermion_slope_tensor_err", "scalar_slope_tensor_err", "vol_cv_ddof0",
        "vol_cv_ddof1", "vol_ratio_max_over_min", "min_pair_dist", "lowest_shell_Sk",
        "dist_min", "dist_p50", "dist_max", "cond_p05", "cond_p50", "cond_p95",
        "leading_id_max_err", "ln_G3_over_G1", "ln_A3_over_A1", "ln_l1_over_l3",
        "ln_M4_1_over_M4_3", "G1", "G3", "leff1", "leff3",
    }
    skey_to_strain = {_skey(s): float(s) for s in STRAINS}

    for n_val in n_grid:
        nk = str(n_val)
        n_map = by_n[nk]
        if not isinstance(n_map, dict) or set(n_map.keys()) != set(seeds):
            errors.append(f"by_N[{nk}] seed keys mismatch")
            continue
        for seed_id in seeds:
            srec = n_map[seed_id]
            if not isinstance(srec, dict):
                errors.append(f"by_N[{nk}][{seed_id}] not a dict")
                continue
            if _strict_int(srec.get("N"), f"by_N[{nk}][{seed_id}].N") != n_val or srec.get("seed_id") != seed_id:
                errors.append(f"N/seed_id header mismatch on ({n_val}, {seed_id})")
            exp_group = "archived_pol4" if seed_id in ARCHIVED_SEEDS else "fresh_heldout"
            if srec.get("seed_group") != exp_group:
                errors.append(f"seed_group mismatch on ({n_val}, {seed_id}): got {srec.get('seed_group')!r}")
            pts_rf = srec.get("pts_raw_frac")
            if not isinstance(pts_rf, list) or len(pts_rf) != n_val or any(
                not isinstance(r, list) or len(r) != 5 or any(not _is_finite_num(x) for x in r) for r in pts_rf
            ):
                errors.append(f"invalid pts_raw_frac shape/types on ({n_val}, {seed_id})")
            elif _canonical_sha256(pts_rf) != srec.get("raw_coord_sha256"):
                errors.append(f"raw_coord_sha256 mismatch on ({n_val}, {seed_id})")
            lc = srec.get("lloyd_conservation")
            if not isinstance(lc, dict):
                errors.append(f"missing lloyd_conservation on ({n_val}, {seed_id})")
            else:
                if _strict_num(lc.get("max_total_vol_sum_rel_err"), "lc_vol") > 1e-10 or _strict_num(lc.get("max_face_bisector_abs_err"), "lc_bis") > 1e-10:
                    errors.append(f"lloyd conservation threshold exceeded on ({n_val}, {seed_id})")
                if _strict_num(lc.get("max_hull_cone_rel_err"), "lc_cone") > 1e-9:
                    errors.append(f"lloyd hull cone error exceeded 1e-9 on ({n_val}, {seed_id})")
                if _strict_int(lc.get("total_delaunay_fallback_facets"), "lc_fb") < 0:
                    errors.append(f"negative fallback count on ({n_val}, {seed_id})")
            if _strict_num(srec.get("max_col_frac_invariance_err"), "max_col_frac") > 1e-14:
                errors.append(f"max_col_frac_invariance_err exceeded 1e-14 on ({n_val}, {seed_id})")

            rows = srec.get("fresh_box_32_rows")
            if not isinstance(rows, dict) or set(rows.keys()) != set(skey_to_strain.keys()):
                errors.append(f"invalid fresh_box_32_rows on ({n_val}, {seed_id})")
                continue
            for p in STRAINS:
                pk = _skey(p)
                row = rows.get(pk)
                if not isinstance(row, dict):
                    errors.append(f"missing fresh_box_32_rows[{pk}] on ({n_val}, {seed_id})")
                    continue
                if abs(_strict_num(row.get("prep_s"), "row.prep_s") - float(p)) > 1e-15 or _strict_int(row.get("step_count"), "row.step_count") != LLOYD_STEPS:
                    errors.append(f"invalid row prep_s/step_count on ({n_val}, {seed_id}, {pk})")
                pf = row.get("pts_frac")
                if not isinstance(pf, list) or len(pf) != n_val or any(
                    not isinstance(r, list) or len(r) != 5 or any(not _is_finite_num(x) for x in r) for r in pf
                ):
                    errors.append(f"invalid pts_frac on ({n_val}, {seed_id}, {pk})")
                else:
                    pf_arr = np.asarray(pf, dtype=np.float64)
                    if pf_arr.shape != (n_val, 5) or np.any(pf_arr < 0.0) or np.any(pf_arr >= 1.0):
                        errors.append(f"pts_frac out of [0,1) on ({n_val}, {seed_id}, {pk})")
                    if _canonical_sha256(pf) != row.get("coord_sha256"):
                        errors.append(f"row coord_sha256 mismatch on ({n_val}, {seed_id}, {pk})")
                slog = row.get("shift_log")
                if not isinstance(slog, list) or [
                    _strict_int(e.get("step"), "slog.step") for e in slog if isinstance(e, dict)
                ] != [1, 2, 4, 8, 16, 32] or len(slog) != 6:
                    errors.append(f"invalid shift_log on ({n_val}, {seed_id}, {pk})")
                elif any(
                    _strict_num(e.get("mean_shift"), "slog.ms") <= 0.0
                    or _strict_num(e.get("max_shift"), "slog.mxs") <= 0.0
                    or _strict_num(e.get("vol_cv0_before"), "slog.vcv") < 0.0
                    for e in slog
                ):
                    errors.append(f"nonpositive shift_log entry on ({n_val}, {seed_id}, {pk})")

    # Build quick lookup for state n_faces to cross-verify flip reference counts (M2)
    face_count_map: dict[str, int] = {}
    for skey, _nv, _sid, _kind, _pk, _rk, _pf, st in all_entries:
        g = st.get("geometry")
        if isinstance(g, dict) and isinstance(g.get("n_faces"), int) and not isinstance(g.get("n_faces"), bool):
            face_count_map[skey] = int(g["n_faces"])

    for skey, n_val, seed_id, kind, pk, rk, pts_frac, st in all_entries:
        if len(errors) >= 30:
            break
        exp_p = skey_to_strain[pk]
        exp_r = skey_to_strain[rk]
        exp_steps = 0 if kind == "raw" else LLOYD_STEPS
        s_p = _strict_num(st.get("prep_s"), f"{skey}.prep_s")
        s_r = _strict_num(st.get("readout_s"), f"{skey}.readout_s")
        st_steps = _strict_int(st.get("step_count"), f"{skey}.step_count")
        if abs(s_p - exp_p) > 1e-15 or abs(s_r - exp_r) > 1e-15 or st_steps != exp_steps:
            errors.append(f"state prep_s/readout_s/step_count mismatch on {skey}")
        exp_Ls = [float(v) for v in _box_Ls(exp_r)]
        got_Ls = st.get("box_Ls")
        if not isinstance(got_Ls, list) or len(got_Ls) != 5 or any(
            abs(_strict_num(a, f"{skey}.box_Ls[{i}]") - b) > 1e-14 for i, (a, b) in enumerate(zip(got_Ls, exp_Ls))
        ):
            errors.append(f"state box_Ls mismatch on {skey}")
        if st.get("coord_sha256") != _canonical_sha256(pts_frac):
            errors.append(f"state coord_sha256 mismatch on {skey}")
        if _strict_num(st.get("col_frac_invariance_err"), f"{skey}.col_frac_err") > 1e-14:
            errors.append(f"state col_frac_invariance_err > 1e-14 on {skey}")

        geom = st.get("geometry")
        if not isinstance(geom, dict) or not req_geom_keys.issubset(geom.keys()):
            errors.append(f"missing geometry fields on {skey}")
        else:
            nf = _strict_int(geom["n_faces"], f"{skey}.n_faces")
            nmf = _strict_int(geom["nonmin_faces"], f"{skey}.nonmin_faces")
            vse = _strict_num(geom["vol_sum_rel_err"], f"{skey}.vol_sum_rel_err")
            fbe = _strict_num(geom["flux_balance_max_err"], f"{skey}.flux_balance_max_err")
            fte = _strict_num(geom["fermion_slope_tensor_err"], f"{skey}.fermion_slope_tensor_err")
            ste = _strict_num(geom["scalar_slope_tensor_err"], f"{skey}.scalar_slope_tensor_err")
            lie = _strict_num(geom["leading_id_max_err"], f"{skey}.leading_id_max_err")
            vcv0 = _strict_num(geom["vol_cv_ddof0"], f"{skey}.vol_cv0")
            vcv1 = _strict_num(geom["vol_cv_ddof1"], f"{skey}.vol_cv1")
            vrat = _strict_num(geom["vol_ratio_max_over_min"], f"{skey}.vol_rat")
            mpd = _strict_num(geom["min_pair_dist"], f"{skey}.min_pair_dist")
            sk_v = _strict_num(geom["lowest_shell_Sk"], f"{skey}.Sk")
            dmin = _strict_num(geom["dist_min"], f"{skey}.dmin")
            dp50 = _strict_num(geom["dist_p50"], f"{skey}.dp50")
            dmax = _strict_num(geom["dist_max"], f"{skey}.dmax")
            cp05 = _strict_num(geom["cond_p05"], f"{skey}.cp05")
            cp50 = _strict_num(geom["cond_p50"], f"{skey}.cp50")
            cp95 = _strict_num(geom["cond_p95"], f"{skey}.cp95")
            g1_v = _strict_num(geom["G1"], f"{skey}.G1")
            g3_v = _strict_num(geom["G3"], f"{skey}.G3")
            l1_v = _strict_num(geom["leff1"], f"{skey}.leff1")
            l3_v = _strict_num(geom["leff3"], f"{skey}.leff3")
            ln_g = _strict_num(geom["ln_G3_over_G1"], f"{skey}.ln_G")
            ln_l = _strict_num(geom["ln_l1_over_l3"], f"{skey}.ln_l")
            _strict_num(geom["ln_A3_over_A1"], f"{skey}.ln_A")
            _strict_num(geom["ln_M4_1_over_M4_3"], f"{skey}.ln_M4")
            if (
                nf <= 0 or nmf < 0 or mpd <= 0.0 or vcv0 < 0.0 or vcv1 < vcv0 - 1e-15 or vrat < 1.0 - 1e-12
                or sk_v < 0.0 or not (0.0 < dmin <= dp50 <= dmax) or not (0.0 < cp05 <= cp50 <= cp95)
                or g1_v <= 0.0 or g3_v <= 0.0 or l1_v <= 0.0 or l3_v <= 0.0
            ):
                errors.append(f"impossible geometry values on {skey}")
            if max(vse, fbe, fte, ste, lie) > 1e-10:
                errors.append(f"geometry audit threshold exceeded on {skey}")
            if abs(ln_g - math.log(g3_v / g1_v)) > 1e-12 or abs(ln_l - math.log(l1_v / l3_v)) > 1e-12:
                errors.append(f"geometry directional log-ratio identity mismatch on {skey}")

        # M2: Require exact expected flip keys and cross-check reference face counts
        req_flips: dict[str, str] = {}
        if kind == "raw" and rk != "+0.000":
            req_flips["flips_vs_raw_s0"] = f"N{n_val}:{seed_id}:raw:p+0.000:s+0.000"
        elif kind == "fresh_box_32":
            if pk != rk:
                req_flips["flips_vs_own_prep"] = f"N{n_val}:{seed_id}:fresh_box_32:p{pk}:s{pk}"
            elif pk != "+0.000":
                req_flips["flips_vs_fresh_p0_s0"] = f"N{n_val}:{seed_id}:fresh_box_32:p+0.000:s+0.000"
                req_flips["flips_vs_frozen_32_s"] = f"N{n_val}:{seed_id}:fresh_box_32:p+0.000:s{rk}"
        for fk, ref_skey in req_flips.items():
            if fk not in st:
                errors.append(f"missing required flip record {fk} on {skey}")
                continue
            fl = st[fk]
            if not isinstance(fl, dict) or fl.get("rewrap_invariant") is not True:
                errors.append(f"invalid flip metadata {fk} on {skey}")
            else:
                n_ref = _strict_int(fl.get("n_ref"), f"{skey}.{fk}.n_ref")
                n_cur = _strict_int(fl.get("n_cur"), f"{skey}.{fk}.n_cur")
                n_sh = _strict_int(fl.get("n_shared"), f"{skey}.{fk}.n_shared")
                n_ad = _strict_int(fl.get("n_added"), f"{skey}.{fk}.n_added")
                n_rm = _strict_int(fl.get("n_removed"), f"{skey}.{fk}.n_removed")
                ff = _strict_num(fl.get("flip_fraction"), f"{skey}.{fk}.flip_fraction")
                if n_ref <= 0 or n_cur <= 0 or n_sh < 0 or n_ad < 0 or n_rm < 0 or n_sh + n_rm != n_ref or n_sh + n_ad != n_cur:
                    errors.append(f"inconsistent flip counts in {fk} on {skey}")
                if skey in face_count_map and n_cur != face_count_map[skey]:
                    errors.append(f"flip n_cur != state n_faces in {fk} on {skey}")
                if ref_skey in face_count_map and n_ref != face_count_map[ref_skey]:
                    errors.append(f"flip n_ref != reference n_faces in {fk} on {skey}")
                exp_ff = (n_ad + n_rm) / (2.0 * max(n_ref, 1))
                if abs(ff - exp_ff) > 1e-12 or ff < 0.0 or ff > 2.0:
                    errors.append(f"inconsistent flip_fraction in {fk} on {skey}")

        bb = st.get("by_branch")
        if not isinstance(bb, dict) or set(bb.keys()) != set(BRANCHES):
            errors.append(f"invalid by_branch on {skey}")
            continue
        for tw in SCREEN_TWISTS:
            for rn in REGS:
                for zk in ("Z_1", "Z_3"):
                    vb_f = _strict_num(bb["fixed"][tw][rn]["bos"][zk], f"{skey}.f.bos.{zk}")
                    vb_s = _strict_num(bb["scaled"][tw][rn]["bos"][zk], f"{skey}.s.bos.{zk}")
                    if abs(vb_f - vb_s) > 1e-14:
                        errors.append(f"scalar branch mismatch on {skey}/{tw}/{rn}/{zk}")
                for br in BRANCHES:
                    t_rec = bb[br][tw][rn]
                    for sp in SECTORS:
                        z1 = _strict_num(t_rec[sp]["Z_1"], f"{skey}.{br}.{tw}.{rn}.{sp}.Z1")
                        z3 = _strict_num(t_rec[sp]["Z_3"], f"{skey}.{br}.{tw}.{rn}.{sp}.Z3")
                        e_v = _strict_num(t_rec[sp]["E"], f"{skey}.{br}.{tw}.{rn}.{sp}.E")
                        if abs(e_v - _signed_E(z1, z3, s_r)) > 1e-12 * max(1.0, abs(z1), abs(z3)):
                            errors.append(f"E mismatch on {skey}/{br}/{tw}/{rn}/{sp}")
                    for zk in ("Z_1", "Z_3", "E"):
                        zt = _strict_num(t_rec["tot"][zk], f"{skey}.tot.{zk}")
                        zb = _strict_num(t_rec["bos"][zk], f"{skey}.bos.{zk}")
                        zf = _strict_num(t_rec["ferm"][zk], f"{skey}.ferm.{zk}")
                        if abs(zt - (zb + zf)) > 1e-12:
                            errors.append(f"tot != bos+ferm on {skey}/{br}/{tw}/{rn}/{zk}")
                if n_val == N_BASE:
                    for sp in SECTORS:
                        for zk in ("Z_1", "Z_3"):
                            vf = _strict_num(bb["fixed"][tw][rn][sp][zk], f"{skey}.n144.f")
                            vs = _strict_num(bb["scaled"][tw][rn][sp][zk], f"{skey}.n144.s")
                            if abs(vf - vs) > 1e-13:
                                errors.append(f"N=144 fixed != scaled on {skey}/{tw}/{rn}/{sp}/{zk}")

        # M2: Verify scalar_s0_all8 presence, ALL-8 Z_avg/E identities, & consistency with full 001/111
        expect_sc8 = (kind == "raw" and pk == "+0.000") or (kind == "fresh_box_32" and pk == "+0.000" and rk == "+0.000")
        if expect_sc8:
            sc8 = st.get("scalar_s0_all8")
            if not isinstance(sc8, dict) or not isinstance(sc8.get("by_twist"), dict) or set(sc8["by_twist"].keys()) != set(ALL_TWISTS):
                errors.append(f"missing/invalid scalar_s0_all8 on {skey}")
            else:
                for tw in ALL_TWISTS:
                    for rn in REGS:
                        s_tw = sc8["by_twist"][tw][rn]
                        z1 = _strict_num(s_tw["Z_1"], f"{skey}.sc8.{tw}.{rn}.Z1")
                        z3 = _strict_num(s_tw["Z_3"], f"{skey}.sc8.{tw}.{rn}.Z3")
                        zavg = _strict_num(s_tw["Z_avg"], f"{skey}.sc8.{tw}.{rn}.Zavg")
                        ev = _strict_num(s_tw["E"], f"{skey}.sc8.{tw}.{rn}.E")
                        if abs(zavg - 0.5 * (z1 + z3)) > 1e-13:
                            errors.append(f"scalar_s0_all8 Z_avg mismatch on {skey}/{tw}/{rn}")
                        if abs(ev - (z3 - z1)) > 1e-13:
                            errors.append(f"scalar_s0_all8 E mismatch on {skey}/{tw}/{rn}")
                for tw in SCREEN_TWISTS:
                    for rn in REGS:
                        for zk in ("Z_1", "Z_3"):
                            if abs(_strict_num(sc8["by_twist"][tw][rn][zk], "sc8_f") - _strict_num(bb["fixed"][tw][rn]["bos"][zk], "full_f")) > 1e-12:
                                errors.append(f"scalar_s0_all8 vs full mismatch on {skey}/{tw}/{rn}/{zk}")

    # 5. Prefix nesting check across N
    if len(n_grid) >= 2:
        try:
            pn_res = verify_prefix_nesting(by_n, n_grid, seeds)
            if payload.get("prefix_nesting") != pn_res:
                errors.append("prefix_nesting record mismatch")
        except Exception as exc:
            errors.append(f"prefix_nesting check failed: {exc}")

    # 6. Upstream Probe 58H-2A N=144 parity check — NEVER skip silently when N=144 is present (M6)
    up_path = p58h2a_path if p58h2a_path is not None else (REPO_ROOT / P58H2A_RESULTS_REL)
    if 144 in n_grid:
        if not up_path.exists():
            errors.append(f"missing required Probe 58H-2A upstream archive for N=144 parity: {up_path}")
        else:
            try:
                up_regen = verify_upstream_p58h2a_parity(by_n, seeds, up_path)
                up_stored = payload.get("upstream_p58h2a_parity")
                if not isinstance(up_stored, dict) or up_stored.get("checked") is not True or up_stored.get("passed") is not True:
                    errors.append("upstream_p58h2a_parity missing or not checked/passed")
                elif up_stored.get("upstream_payload_sha256") != EXPECTED_P58H2A_PAYLOAD_SHA256:
                    errors.append("upstream_p58h2a_parity header mismatch")
                elif _strict_int(up_stored.get("n_amplitudes_checked_2tw"), "up.2tw") != up_regen["n_amplitudes_checked_2tw"]:
                    errors.append("upstream_p58h2a_parity 2tw count mismatch")
                elif _strict_int(up_stored.get("n_amplitudes_checked_scalar_all8"), "up.sc8") != up_regen["n_amplitudes_checked_scalar_all8"]:
                    errors.append("upstream_p58h2a_parity sc8 count mismatch")
                elif _strict_num(up_stored.get("max_abs_diff_2tw"), "up.d2tw") > 1e-11 or _strict_num(up_stored.get("max_abs_diff_scalar_all8"), "up.dsc8") > 1e-11:
                    errors.append("upstream_p58h2a_parity max diff exceeded 1e-11")
            except Exception as exc:
                errors.append(f"upstream Probe 58H-2A parity failed: {exc}")

    # 7. Strict complete-tuple & child-status controls verification (H2, H3, L1)
    ctrl = payload.get("controls")
    if not isinstance(ctrl, dict) or ctrl.get("passed") is not True:
        errors.append("controls missing or not passed")
    else:
        c1 = ctrl.get("C1_branch_isolation")
        c2 = ctrl.get("C2_axis_swap_1_3")
        c3 = ctrl.get("C3_expanded_fd_gauge_evenness")

        # Derive exact expected control tuples for this (n_grid, seeds)
        exp_c1_tuples: list[tuple[str, int, float, str]] = []
        exp_c2_tuples: list[tuple[str, int, float, float]] = []
        exp_c3_tuples: list[tuple[str, int, float, str, str, bool, bool]] = []
        if 144 in n_grid and ARCHIVED_SEEDS[0] in seeds:
            for tw in SCREEN_TWISTS:
                exp_c1_tuples.append(("n144_s0_fresh_p05_s_p05", 144, +0.05, tw))
            exp_c2_tuples.append(("n144_s0_fresh_p05_s_p05_diag", 144, +0.05, +0.05))
            sp = EXPECTED_C3_SPECS["n144_s0_fresh_p05_s_p05"]
            for br in sp["branches"]:
                for tw in sp["twists"]:
                    exp_c3_tuples.append(("n144_s0_fresh_p05_s_p05", 144, +0.05, br, tw, True, True))
        if 144 in n_grid and FRESH_SEEDS[0] in seeds:
            sp = EXPECTED_C3_SPECS["n144_fresh0_fresh_m05_s_m05"]
            for br in sp["branches"]:
                for tw in sp["twists"]:
                    exp_c3_tuples.append(("n144_fresh0_fresh_m05_s_m05", 144, -0.05, br, tw, True, True))
        if 288 in n_grid and ARCHIVED_SEEDS[0] in seeds:
            for tw in SCREEN_TWISTS:
                exp_c1_tuples.append(("n288_s0_fresh_p05_s_p05", 288, +0.05, tw))
            exp_c2_tuples.append(("n288_s0_fresh_p05_s_m05_offdiag", 288, +0.05, -0.05))
            for cname in ("n288_s0_fresh_p05_s_p05", "n288_s0_fresh_p05_s_m05"):
                sp = EXPECTED_C3_SPECS[cname]
                for br in sp["branches"]:
                    for tw in sp["twists"]:
                        exp_c3_tuples.append((cname, 288, float(sp["s"]), br, tw, bool(sp["run_fd_gauge"]), bool(sp["run_evenness"])))

        # C1 verification
        if not isinstance(c1, dict) or c1.get("passed") is not True or not isinstance(c1.get("cases"), list) or len(c1["cases"]) == 0:
            errors.append("C1_branch_isolation missing, not passed, or empty cases")
        else:
            if c1.get("readonly_lock_verified") is not True or c1.get("readonly_locked_arrays") != ["D0", "B0sq", "D1", "D2", "B10", "B20"]:
                errors.append("C1 readonly_lock_verified or readonly_locked_arrays invalid")
            got_c1_tuples = [
                (str(r["case"]), _strict_int(r["N"], "c1.N"), _strict_num(r["s"], "c1.s"), str(r["twist"]))
                for r in c1["cases"]
            ]
            if len(got_c1_tuples) != len(exp_c1_tuples) or set(got_c1_tuples) != set(exp_c1_tuples):
                errors.append(f"C1 case tuple coverage mismatch: got {len(got_c1_tuples)}, expected {len(exp_c1_tuples)}")
            r_ord = max(_strict_num(r["order_max_abs_diff"], "c1.ord") for r in c1["cases"])
            r_sep = max(_strict_num(r["separate_max_abs_diff"], "c1.sep") for r in c1["cases"])
            r_sc = max(_strict_num(r["scalar_branch_max_abs_diff"], "c1.sc") for r in c1["cases"])
            coinc_vals = [_strict_num(r["n144_coincidence_max_abs_diff"], "c1.coinc") for r in c1["cases"] if r.get("n144_coincidence_max_abs_diff") is not None]
            r_coinc = max(coinc_vals) if coinc_vals else 0.0
            bug_vals = [_strict_num(r["simulated_aliasing_bug_ferm_abs_diff"], "c1.bug") for r in c1["cases"] if r.get("simulated_aliasing_bug_ferm_abs_diff") is not None]
            r_bug = max(bug_vals) if bug_vals else 0.0
            if abs(r_ord - _strict_num(c1.get("max_order_diff"), "c1.m_ord")) > 1e-15 or r_ord >= 1e-13:
                errors.append(f"C1 max_order_diff mismatch/exceeded: {r_ord:.3e}")
            if abs(r_sep - _strict_num(c1.get("max_separate_diff"), "c1.m_sep")) > 1e-15 or r_sep >= 1e-13:
                errors.append(f"C1 max_separate_diff mismatch/exceeded: {r_sep:.3e}")
            if abs(r_sc - _strict_num(c1.get("max_scalar_branch_diff"), "c1.m_sc")) > 1e-15 or r_sc >= 1e-15:
                errors.append(f"C1 max_scalar_branch_diff mismatch/exceeded: {r_sc:.3e}")
            if abs(r_coinc - _strict_num(c1.get("max_n144_coincidence_diff"), "c1.m_coinc")) > 1e-15 or r_coinc >= 1e-14:
                errors.append(f"C1 max_n144_coincidence_diff mismatch/exceeded: {r_coinc:.3e}")
            if abs(r_bug - _strict_num(c1.get("simulated_aliasing_bug_max_ferm_abs_diff"), "c1.m_bug")) > 1e-15:
                errors.append("C1 simulated_aliasing_bug_max_ferm_abs_diff mismatch")
            if 288 in n_grid and (not bug_vals or r_bug <= 1e-4):
                errors.append("C1 simulated aliasing bug MUST-FAIL did not exceed 1e-4")

        # C2 verification
        if not isinstance(c2, dict) or c2.get("passed") is not True or not isinstance(c2.get("cases"), list) or len(c2["cases"]) == 0:
            errors.append("C2_axis_swap_1_3 missing, not passed, or empty cases")
        else:
            got_c2_tuples = [
                (str(r["case"]), _strict_int(r["N"], "c2.N"), _strict_num(r["prep_s"], "c2.p"), _strict_num(r["readout_s"], "c2.r"))
                for r in c2["cases"]
            ]
            if len(got_c2_tuples) != len(exp_c2_tuples) or set(got_c2_tuples) != set(exp_c2_tuples):
                errors.append(f"C2 case tuple coverage mismatch: got {len(got_c2_tuples)}, expected {len(exp_c2_tuples)}")
            for r in c2["cases"]:
                if _strict_int(r.get("n_faces_orig"), "c2.nfo") <= 0 or _strict_int(r.get("n_faces_swapped"), "c2.nfs") <= 0:
                    errors.append("C2 nonpositive face counts")
                if abs(_strict_num(r.get("swapped_s"), "c2.sws") + _strict_num(r.get("readout_s"), "c2.rs")) > 1e-15:
                    errors.append("C2 swapped_s != -readout_s")
            rz = max(_strict_num(r["max_Z_swap_abs_err"], "c2.z") for r in c2["cases"])
            re_v = max(_strict_num(r["max_E_negation_abs_err"], "c2.e") for r in c2["cases"])
            if abs(rz - _strict_num(c2.get("max_Z_swap_abs_err"), "c2.mz")) > 1e-15 or rz >= 1e-11:
                errors.append(f"C2 max_Z_swap_abs_err mismatch/exceeded: {rz:.3e}")
            if abs(re_v - _strict_num(c2.get("max_E_negation_abs_err"), "c2.me")) > 1e-15 or re_v >= 1e-11:
                errors.append(f"C2 max_E_negation_abs_err mismatch/exceeded: {re_v:.3e}")

        # C3 verification
        if not isinstance(c3, dict) or c3.get("passed") is not True or not isinstance(c3.get("cases"), list) or len(c3["cases"]) == 0:
            errors.append("C3_expanded_fd_gauge_evenness missing, not passed, or empty cases")
        else:
            got_c3_tuples = [
                (
                    str(r["case"]), _strict_int(r["N"], "c3.N"), _strict_num(r["s"], "c3.s"),
                    str(r["branch"]), str(r["twist"]),
                    r.get("pure_fd_max") is not None, r.get("evenness_max_abs_diff") is not None,
                )
                for r in c3["cases"]
            ]
            if len(got_c3_tuples) != len(exp_c3_tuples) or set(got_c3_tuples) != set(exp_c3_tuples):
                errors.append(f"C3 case tuple coverage mismatch: got {len(got_c3_tuples)}, expected {len(exp_c3_tuples)}")
            r_anfd = max(_strict_num(r["max_abs_diff"], "c3.anfd") for r in c3["cases"])
            r_step_abs = max(_strict_num(r["max_fd_step_abs_diff"], "c3.sabs") for r in c3["cases"])
            r_step = max(_strict_num(r["max_fd_step_rel_diff"], "c3.srel") for r in c3["cases"])
            r_pgan = max(_strict_num(r["pure_an_max"], "c3.pgan") for r in c3["cases"])
            r_bkan = min(_strict_num(r["broken_an_min_k0_sec"], "c3.bkan") for r in c3["cases"])
            fd_pg_list = [_strict_num(r["pure_fd_max"], "c3.pgfd") for r in c3["cases"] if r.get("pure_fd_max") is not None]
            fd_bk_list = [_strict_num(r["broken_fd_min_k0_sec"], "c3.bkfd") for r in c3["cases"] if r.get("broken_fd_min_k0_sec") is not None]
            ev_list = [_strict_num(r["evenness_max_abs_diff"], "c3.even") for r in c3["cases"] if r.get("evenness_max_abs_diff") is not None]
            if not fd_pg_list or not fd_bk_list or not ev_list:
                errors.append("C3 missing FD gauge or evenness cases")
            else:
                r_pgfd = max(fd_pg_list)
                r_bkfd = min(fd_bk_list)
                r_ev = max(ev_list)
                r_ratio = min(r_bkan, r_bkfd) / max(max(r_pgan, r_pgfd), 1e-30)
                if abs(r_anfd - _strict_num(c3.get("max_analytic_vs_fd_abs_diff"), "c3.m_anfd")) > 1e-15 or r_anfd >= 1e-10:
                    errors.append(f"C3 max_analytic_vs_fd_abs_diff invalid: {r_anfd:.3e}")
                if abs(r_step_abs - _strict_num(c3.get("max_fd_step_abs_diff"), "c3.m_sabs")) > 1e-15 or r_step_abs >= 1e-9:
                    errors.append(f"C3 max_fd_step_abs_diff invalid: {r_step_abs:.3e}")
                if abs(r_step - _strict_num(c3.get("max_fd_step_rel_diff"), "c3.m_srel")) > 1e-15 or r_step >= 1e-5:
                    errors.append(f"C3 max_fd_step_rel_diff invalid: {r_step:.3e}")
                if abs(r_pgan - _strict_num(c3.get("pure_gauge_analytic_max_abs_Z"), "c3.m_pgan")) > 1e-15:
                    errors.append("C3 pure_gauge_analytic_max_abs_Z mismatch")
                if abs(r_pgfd - _strict_num(c3.get("pure_gauge_fd_max_abs_Z"), "c3.m_pgfd")) > 1e-15:
                    errors.append("C3 pure_gauge_fd_max_abs_Z mismatch")
                if abs(r_bkan - _strict_num(c3.get("broken_midpoint_analytic_min_abs_Z_K0_sec"), "c3.m_bkan")) > 1e-15:
                    errors.append("C3 broken_midpoint_analytic_min_abs_Z_K0_sec mismatch")
                if abs(r_bkfd - _strict_num(c3.get("broken_midpoint_fd_min_abs_Z_K0_sec"), "c3.m_bkfd")) > 1e-15:
                    errors.append("C3 broken_midpoint_fd_min_abs_Z_K0_sec mismatch")
                if abs(r_ev - _strict_num(c3.get("gamma_evenness_max_abs_diff"), "c3.m_ev")) > 1e-15 or r_ev >= 1e-12:
                    errors.append(f"C3 gamma_evenness_max_abs_diff mismatch/exceeded: {r_ev:.3e}")
                stored_rat = _strict_num(c3.get("broken_over_pure_ratio"), "c3.m_rat")
                if abs(r_ratio - stored_rat) > 1e-12 * max(1.0, abs(r_ratio)) or r_ratio <= 1e4:
                    errors.append(f"C3 broken_over_pure_ratio mismatch/exceeded: {r_ratio:.3e}")
                if max(r_pgan, r_pgfd) >= 1e-10 or min(r_bkan, r_bkfd) <= 1e-6:
                    errors.append("C3 gauge threshold failed")

    # 8. Full deterministic regeneration of aggregation
    if not errors and isinstance(cont_stored, dict):
        try:
            agg_regen = aggregate_results(by_n, cont_stored, n_grid, seeds)
            _compare_numeric_recursive(
                payload.get("aggregation"), agg_regen, "aggregation", errors,
                rtol=1e-11, atol=1e-13,
            )
        except Exception as exc:
            errors.append(f"aggregation regeneration failed: {exc}")

    # 9. Live coordinate-to-optics replay & full seed->Lloyd->optics chain
    replayed_keys: list[str] = []
    if not errors and replay_mode != "none":
        try:
            replayed_keys, chain_spec = _select_replay_keys(all_entries, n_grid, seeds, replay_mode)
        except Exception as exc:
            errors.append(f"failed to select replay states: {exc}")
            replayed_keys, chain_spec = [], None

        entry_map = {e[0]: e for e in all_entries}
        sorted_n = sorted(n_grid)
        ep_set = {sorted_n[0], sorted_n[-1]}
        ep_total = sum(1 for e in all_entries if e[1] in ep_set)
        ep_rep = sum(1 for k in replayed_keys if entry_map[k][1] in ep_set)

        replay_tasks: list[dict[str, Any]] = []
        # Submit largest N first (LPT)
        for k in sorted(replayed_keys, key=lambda x: (-entry_map[x][1], x)):
            _sk, nv, _sid, _kind, _pk, _rk, pts_frac, st = entry_map[k]
            replay_tasks.append({
                "state_key": k,
                "N": nv,
                "readout_s": float(st["readout_s"]),
                "pts_frac": pts_frac,
                "has_scalar_s0_all8": "scalar_s0_all8" in st,
                "stored_geometry": st["geometry"],
                "stored_by_branch": st["by_branch"],
                "stored_scalar_s0_all8": st.get("scalar_s0_all8"),
            })

        t_rep0 = time.monotonic()
        if replay_workers > 1 and (len(replay_tasks) > 1 or chain_spec is not None):
            with concurrent.futures.ProcessPoolExecutor(max_workers=replay_workers) as ex:
                chain_fut = None
                if chain_spec is not None:
                    cn, csid, cp = chain_spec
                    crow = by_n[str(cn)][csid]["fresh_box_32_rows"][_skey(cp)]
                    chain_fut = ex.submit(_replay_full_lloyd_chain_task, {
                        "N": cn, "seed_id": csid, "prep_s": cp,
                        "stored_pts_frac": crow["pts_frac"], "stored_readouts": crow["readouts"],
                    })
                st_futs = [ex.submit(_replay_single_state_task, t) for t in replay_tasks]
                st_results = [f.result() for f in st_futs]
                chain_res = chain_fut.result() if chain_fut is not None else None
        else:
            st_results = [_replay_single_state_task(t) for t in replay_tasks]
            chain_res = None
            if chain_spec is not None:
                cn, csid, cp = chain_spec
                crow = by_n[str(cn)][csid]["fresh_box_32_rows"][_skey(cp)]
                chain_res = _replay_full_lloyd_chain_task({
                    "N": cn, "seed_id": csid, "prep_s": cp,
                    "stored_pts_frac": crow["pts_frac"], "stored_readouts": crow["readouts"],
                })

        max_rep_geom = 0.0
        max_rep_opt = 0.0
        max_rep_sc8 = 0.0
        for rr in st_results:
            if not rr["ok"]:
                errors.append(f"live replay failed on {rr['state_key']}: {rr['error']}")
            else:
                max_rep_geom = max(max_rep_geom, float(rr["max_geom_rel_diff"]))
                max_rep_opt = max(max_rep_opt, float(rr["max_opt_rel_diff"]))
                max_rep_sc8 = max(max_rep_sc8, float(rr["max_sc8_rel_diff"]))
        if chain_res is not None and not chain_res["ok"]:
            errors.append(f"live Lloyd chain replay failed: {chain_res['error']}")

        report.update({
            "replay_wall_seconds": float(time.monotonic() - t_rep0),
            "states_replayed": len(st_results),
            "coverage_fraction": float(len(st_results) / max(len(all_entries), 1)),
            "endpoint_states_replayed": int(ep_rep),
            "endpoint_states_total": int(ep_total),
            "max_replay_geom_rel_diff": float(max_rep_geom),
            "max_replay_opt_rel_diff": float(max_rep_opt),
            "max_replay_sc8_rel_diff": float(max_rep_sc8),
            "lloyd_chain_replayed": chain_res,
        })

    # 10. Swapped-table MUST-FAIL self-test (sampled via replay + unsampled via separate manifest)
    if not errors and run_swapped_table_test and replay_mode != "none":
        entry_map = {e[0]: e for e in all_entries}
        sampled_key = replayed_keys[0] if replayed_keys else None
        unsampled_key = next((e[0] for e in all_entries if e[0] not in set(replayed_keys)), None)
        sw_report: dict[str, Any] = {"passed": False}

        # (a) Sampled-row swap with fully regenerated summaries & payload_sha256 -> caught by live replay
        if sampled_key is not None:
            _sk, nv, sid, kind, pk, rk, pts_frac, _st = entry_map[sampled_key]
            tampered_a = copy.deepcopy(doc)
            if kind == "raw":
                st_t = tampered_a["payload"]["by_N"][str(nv)][sid]["raw"][rk]
            else:
                st_t = tampered_a["payload"]["by_N"][str(nv)][sid]["fresh_box_32_rows"][pk]["readouts"][rk]
            _swap_001_111_in_state(st_t)
            tampered_a["payload"]["aggregation"] = aggregate_results(
                tampered_a["payload"]["by_N"], tampered_a["payload"]["continuum_references"], n_grid, seeds
            )
            tampered_a["payload_sha256"] = _canonical_sha256(tampered_a["payload"])
            # Replay that tampered single state directly (without manifest) -> MUST FAIL
            r_chk = _replay_single_state_task({
                "state_key": sampled_key, "N": nv, "readout_s": float(st_t["readout_s"]),
                "pts_frac": pts_frac, "has_scalar_s0_all8": "scalar_s0_all8" in st_t,
                "stored_geometry": st_t["geometry"], "stored_by_branch": st_t["by_branch"],
                "stored_scalar_s0_all8": st_t.get("scalar_s0_all8"),
            })
            sw_report["sampled_key"] = sampled_key
            sw_report["sampled_caught_by_replay"] = not bool(r_chk["ok"])
            if r_chk["ok"]:
                errors.append(f"swapped-table MUST-FAIL (sampled {sampled_key}) unexpectedly passed replay")

        # (b) Unsampled-row swap with fully regenerated summaries & payload_sha256 -> caught by separate manifest
        if manifest is not None:
            target_u = unsampled_key if unsampled_key is not None else sampled_key
            if target_u is not None:
                _sk, nv, sid, kind, pk, rk, pts_frac, _st = entry_map[target_u]
                tampered_b = copy.deepcopy(doc)
                if kind == "raw":
                    st_u = tampered_b["payload"]["by_N"][str(nv)][sid]["raw"][rk]
                else:
                    st_u = tampered_b["payload"]["by_N"][str(nv)][sid]["fresh_box_32_rows"][pk]["readouts"][rk]
                _swap_001_111_in_state(st_u)
                tampered_b["payload"]["aggregation"] = aggregate_results(
                    tampered_b["payload"]["by_N"], tampered_b["payload"]["continuum_references"], n_grid, seeds
                )
                tampered_b["payload_sha256"] = _canonical_sha256(tampered_b["payload"])
                ok_u, errs_u, _ = validate_results_doc(
                    tampered_b, manifest=manifest, replay_mode="none",
                    run_swapped_table_test=False, p58h2a_path=p58h2a_path,
                    check_live_code_hashes=check_live_code_hashes,
                )
                caught_manifest = (not ok_u) and any("manifest" in em for em in errs_u)
                sw_report["unsampled_key"] = target_u
                sw_report["unsampled_was_outside_replay"] = unsampled_key is not None
                sw_report["unsampled_caught_by_manifest"] = bool(caught_manifest)
                if not caught_manifest:
                    errors.append(f"swapped-table MUST-FAIL (unsampled {target_u}) not caught by separate manifest")

        sw_report["passed"] = bool(
            sw_report.get("sampled_caught_by_replay", False)
            and (manifest is None or sw_report.get("unsampled_caught_by_manifest", False))
        )
        report["swapped_table_self_test"] = sw_report

    return len(errors) == 0, errors, report


def run_adversarial_tamper_suite(
    doc: dict[str, Any], manifest: dict[str, Any], p58h2a_path: pathlib.Path | None = None
) -> dict[str, Any]:
    """
    Exhaustive 16-case in-memory adversarial mutation suite verifying all Codex R1/R2 +
    GPT Pro §4 failure modes are cleanly caught without uncaught exceptions.
    """
    n_grid = tuple(int(v) for v in doc["payload"]["metadata"]["n_grid"])
    seeds = tuple(str(v) for v in doc["payload"]["metadata"]["seeds"])
    n0 = str(n_grid[0])
    s0 = seeds[0]
    checks: list[dict[str, Any]] = []

    def _run_case(
        name: str,
        expect_ok: bool,
        mut_fn: Any,
        *,
        use_manifest: bool = True,
        manifest_mut_fn: Any = None,
        override_up_path: pathlib.Path | None = None,
    ) -> None:
        d_mut = copy.deepcopy(doc)
        mut_fn(d_mut)
        mf_use = copy.deepcopy(manifest) if use_manifest else None
        if mf_use is not None and manifest_mut_fn is not None:
            manifest_mut_fn(mf_use)
        ok, errs, _ = validate_results_doc(
            d_mut,
            manifest=mf_use,
            replay_mode="none",
            run_swapped_table_test=False,
            p58h2a_path=(override_up_path if override_up_path is not None else p58h2a_path),
        )
        passed = (ok is expect_ok)
        checks.append({
            "case": name, "expect_ok": expect_ok, "got_ok": ok, "passed": passed,
            "first_error": errs[0] if errs else None,
        })

    # 1a. Cross-BLAS consistent 1e-12 jitter on continuum SVD z_fd & recomputed residual -> MUST PASS
    def _m_blas_jitter(d: dict[str, Any]) -> None:
        fb = d["payload"]["continuum_references"]["vr2_fourier_block_check"]
        c0 = fb["cases"][0]
        c0["z_fd"] = float(c0["z_fd"]) * (1.0 + 1e-12)
        c0["rel_err"] = abs(c0["z_fd"] - c0["z_an"]) / max(abs(c0["z_an"]), 1e-30)
        fb["max_rel_err"] = max(float(c["rel_err"]) for c in fb["cases"])
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("cross_blas_consistent_jitter_accepted", True, _m_blas_jitter, use_manifest=False)

    # 1b. M5: Inconsistent Fourier residual (perturbed z_fd + zeroed rel_err) -> MUST FAIL
    def _m_fourier_inconsistent(d: dict[str, Any]) -> None:
        fb = d["payload"]["continuum_references"]["vr2_fourier_block_check"]
        fb["cases"][0]["z_fd"] = float(fb["cases"][0]["z_fd"]) * 1.0000009
        fb["cases"][0]["rel_err"] = 0.0
        fb["max_rel_err"] = 0.0
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("inconsistent_fourier_residual_rejected", False, _m_fourier_inconsistent, use_manifest=False)

    # 1c. 1% continuum tamper -> MUST FAIL
    def _m_cont_tamper(d: dict[str, Any]) -> None:
        ek = next(iter(d["payload"]["continuum_references"]["smooth_vr2_by_ellW"]))
        d["payload"]["continuum_references"]["smooth_vr2_by_ellW"][ek]["Delta_111_minus_001"] *= 1.01
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("continuum_1pct_tamper_rejected", False, _m_cont_tamper, use_manifest=False)

    # 2a. Numeric NaN injection -> MUST FAIL cleanly
    def _m_nan(d: dict[str, Any]) -> None:
        d["payload"]["controls"]["C3_expanded_fd_gauge_evenness"]["cases"][0]["max_abs_diff"] = float("nan")

    _run_case("nan_control_injection_rejected", False, _m_nan, use_manifest=False)

    # 2b. H3: Quoted "NaN" in controls & raw state -> MUST FAIL cleanly
    def _m_quoted_nan_ctrl(d: dict[str, Any]) -> None:
        d["payload"]["controls"]["C3_expanded_fd_gauge_evenness"]["cases"][0]["max_abs_diff"] = "NaN"
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("quoted_nan_control_rejected", False, _m_quoted_nan_ctrl, use_manifest=False)

    def _m_quoted_nan_state(d: dict[str, Any]) -> None:
        d["payload"]["by_N"][n0][s0]["raw"]["+0.050"]["by_branch"]["fixed"]["001"]["K0_fixed"]["bos"]["Z_1"] = "NaN"
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("quoted_nan_state_rejected", False, _m_quoted_nan_state, use_manifest=False)

    # 3. H1: Duplicate seed pseudoreplication -> MUST FAIL
    def _m_dup_seed(d: dict[str, Any]) -> None:
        d["payload"]["metadata"]["seeds"] = [s0] + list(d["payload"]["metadata"]["seeds"][:-1]) if len(seeds) > 1 else [s0, s0]
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("duplicate_seed_rejected", False, _m_dup_seed, use_manifest=False)

    # 4. H2: Removed control tuple & child passed=False -> MUST FAIL
    def _m_drop_ctrl(d: dict[str, Any]) -> None:
        c3 = d["payload"]["controls"]["C3_expanded_fd_gauge_evenness"]
        c3["passed"] = False
        c3["cases"] = c3["cases"][:-1]
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("removed_control_or_false_child_rejected", False, _m_drop_ctrl, use_manifest=False)

    # 5a. M1: Manifest header tamper (n_states=0) with regenerated manifest hash -> MUST FAIL
    def _m_manifest_tamper(mf: dict[str, Any]) -> None:
        mf["manifest_payload"]["n_states"] = 0
        mf["manifest_payload_sha256"] = _canonical_sha256(mf["manifest_payload"])

    _run_case("manifest_header_tamper_rejected", False, lambda _d: None, use_manifest=True, manifest_mut_fn=_m_manifest_tamper)

    # 5b. M1: Fabricated protocol constant -> MUST FAIL
    def _m_protocol_tamper(d: dict[str, Any]) -> None:
        d["payload"]["metadata"]["protocol"]["m"] = 99.0
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("protocol_tamper_rejected", False, _m_protocol_tamper, use_manifest=False)

    # 6. Coordinated swapped table + regenerated summaries + regenerated payload_sha256 -> MUST FAIL against manifest
    def _m_swap(d: dict[str, Any]) -> None:
        st = d["payload"]["by_N"][n0][s0]["fresh_box_32_rows"]["+0.050"]["readouts"]["-0.050"]
        _swap_001_111_in_state(st)
        d["payload"]["aggregation"] = aggregate_results(
            d["payload"]["by_N"], d["payload"]["continuum_references"], n_grid, seeds
        )
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("swapped_table_caught_by_manifest", False, _m_swap, use_manifest=True)

    # 7. M2: Geometry slope error, missing required flip, & scalar 010 Z_1 inconsistency -> MUST FAIL
    def _m_geom_flip_sc(d: dict[str, Any]) -> None:
        d["payload"]["by_N"][n0][s0]["raw"]["+0.050"]["geometry"]["fermion_slope_tensor_err"] = 2.0
        d["payload"]["by_N"][n0][s0]["fresh_box_32_rows"]["+0.050"]["readouts"]["-0.050"].pop("flips_vs_own_prep", None)
        d["payload"]["by_N"][n0][s0]["raw"]["+0.000"]["scalar_s0_all8"]["by_twist"]["010"]["K0_fixed"]["Z_1"] = 99.0
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("geom_flip_scalar_identities_rejected", False, _m_geom_flip_sc, use_manifest=False)

    # 8. M4: Malformed fresh_box_32_rows=[] -> MUST FAIL cleanly without uncaught exception
    def _m_malformed_rows(d: dict[str, Any]) -> None:
        d["payload"]["by_N"][n0][s0]["fresh_box_32_rows"] = []
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("malformed_rows_list_rejected_cleanly", False, _m_malformed_rows, use_manifest=False)

    # 9. Empty Fourier block cases -> MUST FAIL cleanly
    def _m_empty_fb(d: dict[str, Any]) -> None:
        d["payload"]["continuum_references"]["vr2_fourier_block_check"]["cases"] = []
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("empty_fourier_cases_rejected_cleanly", False, _m_empty_fb, use_manifest=False)

    # 10. M6: Nonexistent upstream 58H-2A path when N=144 present -> MUST FAIL
    _run_case(
        "missing_upstream_58h2a_rejected",
        False,
        lambda _d: None,
        use_manifest=False,
        override_up_path=pathlib.Path("/nonexistent/probe58h2a_missing.json"),
    )

    # 11. Mutated script_sha256 -> MUST FAIL
    def _m_script_sha(d: dict[str, Any]) -> None:
        d["payload"]["metadata"]["script_sha256"] = "0" * 64
        d["payload_sha256"] = _canonical_sha256(d["payload"])

    _run_case("mutated_script_sha256_rejected", False, _m_script_sha, use_manifest=False)

    all_passed = all(c["passed"] for c in checks)
    return {"all_passed": all_passed, "n_cases": len(checks), "checks": checks}


# ==============================================================================
# 7. ORCHESTRATION, SUMMARY PRINTING, & CLI ENTRYPOINT
# ==============================================================================


def _write_progress(path: pathlib.Path | None, info: dict[str, Any]) -> None:
    if path is None:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)


def run_screen(
    *,
    n_grid: tuple[int, ...] = N_GRID,
    seeds: tuple[str, ...] = ALL_SEEDS,
    workers: int = 4,
    out_json: pathlib.Path | None = None,
    out_manifest: pathlib.Path | None = None,
    progress_file: pathlib.Path | None = None,
    p58h2a_path: pathlib.Path | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    if not n_grid or len(set(n_grid)) != len(n_grid) or any(int(v) <= 0 for v in n_grid):
        raise ValueError(f"n_grid must contain distinct positive integers: {n_grid!r}")
    if not seeds or len(set(seeds)) != len(seeds):
        raise ValueError(f"seeds must be non-empty and distinct (no duplicate seeds): {seeds!r}")
    t_start = time.monotonic()
    eng_path = HERE / "probe58_optics_engine.py"
    scr_path = pathlib.Path(__file__).resolve()
    eng_sha = _sha256_file(eng_path)
    scr_sha = _sha256_file(scr_path)
    if eng.OPTICS_ENGINE_VERSION != EXPECTED_ENGINE_VERSION or eng_sha != EXPECTED_ENGINE_SHA256:
        raise ValueError(f"Engine provenance mismatch: version={eng.OPTICS_ENGINE_VERSION}, sha={eng_sha}")

    _write_progress(progress_file, {"stage": "continuum_references", "elapsed_s": 0.0})
    cont_refs = compute_continuum_references(n_grid)

    # Submit all (N, seed, prep) tasks in LPT order: largest N first so heavy N=576 tasks start at t=0
    tasks: list[tuple[int, str, float]] = [
        (n_val, sid, prep_s)
        for n_val in sorted(n_grid, reverse=True)
        for sid in seeds
        for prep_s in STRAINS
    ]
    total_tasks = len(tasks)
    _write_progress(progress_file, {
        "stage": "grid_execution", "completed": 0, "total": total_tasks,
        "workers": int(workers), "elapsed_s": float(time.monotonic() - t_start),
    })

    raw_results: dict[tuple[int, str, str], dict[str, Any]] = {}
    done_count = 0
    if workers > 1 and total_tasks > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(workers, total_tasks)) as ex:
            fut_map = {ex.submit(_worker_n_seed_prep, t): t for t in tasks}
            for fut in concurrent.futures.as_completed(fut_map):
                res = fut.result()
                raw_results[(res["N"], res["seed_id"], res["prep_key"])] = res
                done_count += 1
                _write_progress(progress_file, {
                    "stage": "grid_execution",
                    "completed": done_count,
                    "total": total_tasks,
                    "last_completed": f"N={res['N']} {res['seed_id']} p={res['prep_key']} ({res['wall_seconds']:.1f}s)",
                    "elapsed_s": float(time.monotonic() - t_start),
                })
    else:
        for t in tasks:
            res = _worker_n_seed_prep(t)
            raw_results[(res["N"], res["seed_id"], res["prep_key"])] = res
            done_count += 1
            _write_progress(progress_file, {
                "stage": "grid_execution", "completed": done_count, "total": total_tasks,
                "last_completed": f"N={res['N']} {res['seed_id']} p={res['prep_key']} ({res['wall_seconds']:.1f}s)",
                "elapsed_s": float(time.monotonic() - t_start),
            })

    # Assemble deterministic by_N records
    by_n: dict[str, dict[str, Any]] = {}
    for n_val in sorted(n_grid):
        nk = str(n_val)
        by_n[nk] = {}
        for sid in seeds:
            prep_outs = {sk: raw_results[(n_val, sid, sk)] for sk in (_skey(p) for p in STRAINS)}
            by_n[nk][sid] = _assemble_n_seed_record(n_val, sid, prep_outs)

    _write_progress(progress_file, {"stage": "prefix_and_upstream_parity", "elapsed_s": float(time.monotonic() - t_start)})
    prefix_res = verify_prefix_nesting(by_n, tuple(sorted(n_grid)), seeds)
    up_path = p58h2a_path if p58h2a_path is not None else (REPO_ROOT / P58H2A_RESULTS_REL)
    if 144 in n_grid and up_path.exists():
        upstream_res = verify_upstream_p58h2a_parity(by_n, seeds, up_path)
    else:
        upstream_res = {"checked": False, "reason": f"skipped (N=144 present={144 in n_grid}, file exists={up_path.exists()})"}

    _write_progress(progress_file, {"stage": "controls", "elapsed_s": float(time.monotonic() - t_start)})
    controls_res = run_all_controls(by_n, tuple(sorted(n_grid)), seeds, workers=workers)

    _write_progress(progress_file, {"stage": "aggregation", "elapsed_s": float(time.monotonic() - t_start)})
    agg = aggregate_results(by_n, cont_refs, tuple(sorted(n_grid)), seeds)

    total_wall = float(time.monotonic() - t_start)
    payload: dict[str, Any] = {
        "metadata": {
            "script_version": PROBE58H2B_VERSION,
            "script_sha256": scr_sha,
            "engine_version": eng.OPTICS_ENGINE_VERSION,
            "engine_sha256": eng_sha,
            "upstream_p58h2a_payload_sha256": EXPECTED_P58H2A_PAYLOAD_SHA256,
            "n_grid": [int(n) for n in sorted(n_grid)],
            "seeds": list(seeds),
            "workers": int(workers),
            "total_wall_seconds": total_wall,
            "protocol": _expected_protocol(),
        },
        "continuum_references": cont_refs,
        "prefix_nesting": prefix_res,
        "upstream_p58h2a_parity": upstream_res,
        "controls": controls_res,
        "aggregation": agg,
        "by_N": by_n,
    }
    doc = {"payload_sha256": _canonical_sha256(payload), "payload": payload}
    manifest = build_anchored_manifest(doc)

    # Fast offline structural self-check before writing outputs
    ok_self, errs_self, _ = validate_results_doc(
        doc, manifest=manifest, replay_mode="none", run_swapped_table_test=False, p58h2a_path=up_path
    )
    if not ok_self:
        raise ArithmeticError(f"Post-run self-validation failed: {errs_self[:5]}")

    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    if out_manifest is not None:
        out_manifest.parent.mkdir(parents=True, exist_ok=True)
        out_manifest.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")

    _write_progress(progress_file, {
        "stage": "done", "completed": total_tasks, "total": total_tasks,
        "elapsed_s": total_wall, "payload_sha256": doc["payload_sha256"],
        "manifest_payload_sha256": manifest["manifest_payload_sha256"],
    })
    return doc, manifest


def _fmt_ci(st: dict[str, Any] | None, prec: int = 4) -> str:
    if not isinstance(st, dict) or st.get("mean") is None:
        return "N/A"
    m = float(st["mean"])
    ci = st.get("ci95_t")
    if ci is None:
        return f"{m:+.{prec}f} [N/A]"
    lo, hi = ci
    return f"{m:+.{prec}f} [{lo:+.{prec}f}, {hi:+.{prec}f}]"


def _print_summary(doc: dict[str, Any], manifest: dict[str, Any] | None = None) -> None:
    p = doc["payload"]
    meta = p["metadata"]
    n_grid = meta["n_grid"]
    cont = p["continuum_references"]
    ctrl = p["controls"]
    agg = p["aggregation"]

    print(f"=== Probe 58H-2B ({meta['script_version']}) — Controlled (111, 001) Resolution Screen & 3x3 Readout Grid ===")
    print(f"payload_sha256  : {doc['payload_sha256']}")
    if manifest is not None:
        print(f"manifest_sha256 : {manifest['manifest_payload_sha256']} ({manifest['manifest_payload']['n_states']} anchored states)")
    print(f"engine_sha256   : {meta['engine_sha256']} ({meta['engine_version']})")
    print(f"script_sha256   : {meta['script_sha256']}")
    print(f"grid            : N={n_grid}, seeds={len(meta['seeds'])}, wall={meta['total_wall_seconds']:.1f}s (workers={meta['workers']})")
    print(
        f"continuum_audit : deriv={cont['k0_deriv_fd_rel_err']:.2e}, quad={cont['proper_time_quad_rel_160_vs_224']:.2e}, "
        f"dir_norm_hi=({cont['minimal_direct_sum_bos_rel_err']:.2e},{cont['minimal_direct_sum_tot_rel_err']:.2e}), "
        f"dir_norm_prod=({cont['minimal_direct_sum_prod_bos_rel_err']:.2e},{cont['minimal_direct_sum_prod_tot_rel_err']:.2e}), "
        f"nmax={cont['vr2_ferm_nmax_rel_5_vs_6']:.2e}, block={cont['vr2_fourier_block_check']['max_rel_err']:.2e}, "
        f"gpt_diff={cont['vr2_max_abs_diff_vs_gpt_table']:.2e}"
    )
    pn = p["prefix_nesting"]
    up = p["upstream_p58h2a_parity"]
    print(f"prefix_nesting  : passed={pn['passed']} ({pn['n_pairs_checked']} pairs, max_diff={pn['max_abs_diff']:.2e})")
    if up.get("checked"):
        print(
            f"upstream_58H2A  : passed={up['passed']} (2tw={up['n_amplitudes_checked_2tw']} max={up['max_abs_diff_2tw']:.2e}, "
            f"sc8={up['n_amplitudes_checked_scalar_all8']} max={up['max_abs_diff_scalar_all8']:.2e})"
        )
    c1, c2, c3 = ctrl["C1_branch_isolation"], ctrl["C2_axis_swap_1_3"], ctrl["C3_expanded_fd_gauge_evenness"]
    print(
        f"controls        : passed={ctrl['passed']} ({ctrl['wall_seconds']:.1f}s) | "
        f"C1(ord={c1['max_order_diff']:.2e}, sep={c1['max_separate_diff']:.2e}, sc={c1['max_scalar_branch_diff']:.2e}, "
        f"bug_diff={c1['simulated_aliasing_bug_max_ferm_abs_diff']:.2e}) | "
        f"C2(Z_swap={c2['max_Z_swap_abs_err']:.2e}, E_neg={c2['max_E_negation_abs_err']:.2e}) | "
        f"C3(an_fd={c3['max_analytic_vs_fd_abs_diff']:.2e}, step_abs={c3['max_fd_step_abs_diff']:.2e}, "
        f"step_rel={c3['max_fd_step_rel_diff']:.2e}, "
        f"pure={max(c3['pure_gauge_analytic_max_abs_Z'], c3['pure_gauge_fd_max_abs_Z']):.2e}, "
        f"broken_ratio={c3['broken_over_pure_ratio']:.2e}, even={c3['gamma_evenness_max_abs_diff']:.2e})"
    )

    print("\n--- Smooth VR2 Continuum References (K0_fixed, L=4, m=0.25, a=0.60, r_W=0.75) ---")
    for ek, row in cont["smooth_vr2_by_ellW"].items():
        print(
            f"  ell_W={ek}: S_001={row['by_twist']['001']['slope']:+.6f}, "
            f"S_111={row['by_twist']['111']['slope']:+.6f}, Delta={row['Delta_111_minus_001']:+.6f}"
        )

    for br in BRANCHES:
        print(f"\n--- Branch: {br} (K0_fixed, per-seed mean [95% t-CI] & pooled matched_mean) ---")
        for nv in n_grid:
            na = agg["by_N"][str(nv)]["by_branch"][br]
            print(f"  N={nv} (ell_W={na['ell_W']:.6f}, smooth Delta={na['smooth_Delta']:+.4f}):")
            for pname in ("raw", "frozen_32", "fresh_box_32"):
                pg = na["by_reg"]["K0_fixed"]["paths"][pname]["by_group"]["all"]
                ps = pg["per_seed"]
                mm = pg["matched_mean"]
                inv = pg["invalid_log_counts"]["both"]
                mm_d_s = "N/A" if mm["Delta"] is None else f"{mm['Delta']:+.4f}"
                print(
                    f"    {pname:12s}: Delta={_fmt_ci(ps['Delta'])} (mm={mm_d_s}) | "
                    f"e_Delta={_fmt_ci(ps['e_Delta'])} | e_001={_fmt_ci(ps['e_001'])} | "
                    f"e_111={_fmt_ci(ps['e_111'])} | rms2={_fmt_ci(ps['rms_2tw'])} | inv={inv}"
                )
            # 3-term decomposition for Delta
            dd = na["by_reg"]["K0_fixed"]["decomposition_R_tot"]["Delta_111_minus_001"]["by_group"]["all"]["metrics"]
            print(
                f"    3-term Delta: S_path-S0={_fmt_ci(dd['S_path_minus_S0'])} = "
                f"(S_fixed-S0)={_fmt_ci(dd['term1_S_fixed_minus_S0'])} + "
                f"B(0)/2d={_fmt_ci(dd['term2_zero_readout_offset'])} + "
                f"rem={_fmt_ci(dd['term3_even_remainder'])}"
            )

    print("\n--- All-8 Scalar Twist Z_0 at s=0 (K0_fixed, % of smooth minimal scalar Z_0) ---")
    for nv in n_grid:
        sc = agg["by_N"][str(nv)]["scalar_s0_all8"]
        r8 = sc["raw"]["K0_fixed"]
        f8 = sc["fresh_box_32_p0"]["K0_fixed"]
        print(
            f"  N={nv}: raw all8={r8['all8_mean']['mean_over_smooth_pct']:+.2f}% "
            f"(001:{r8['by_twist']['001']['mean_over_smooth_pct']:+.2f}%, 111:{r8['by_twist']['111']['mean_over_smooth_pct']:+.2f}%) | "
            f"fresh_p0 all8={f8['all8_mean']['mean_over_smooth_pct']:+.2f}% "
            f"(001:{f8['by_twist']['001']['mean_over_smooth_pct']:+.2f}%, 111:{f8['by_twist']['111']['mean_over_smooth_pct']:+.2f}%)"
        )

    ep = agg["endpoint_comparison"]
    if ep.get("available"):
        print(f"\n--- Prespecified Endpoint Comparison: N={ep['n_hi']} minus N={ep['n_lo']} (K0_fixed) ---")
        for br in BRANCHES:
            print(f"  Branch={br}:")
            for pname in ("raw", "frozen_32", "fresh_box_32"):
                eg_all = ep["by_branch"][br]["K0_fixed"][pname]["by_group"]["all"]
                ed = eg_all["e_Delta"]["diff_hi_minus_lo"]
                ead = eg_all["e_Delta"]["abs_diff_hi_minus_lo"]
                erms = eg_all["rms_2tw"]["diff_hi_minus_lo"]
                loo = ed["loo_mean_range"]
                halves = []
                for hname in ("archived_4", "fresh_4"):
                    if hname in ep["by_branch"][br]["K0_fixed"][pname]["by_group"]:
                        hm = ep["by_branch"][br]["K0_fixed"][pname]["by_group"][hname]["e_Delta"]["diff_hi_minus_lo"]["mean"]
                        if hm is not None:
                            halves.append(f"{hname}={hm:+.4f}")
                loo_s = "N/A" if loo is None else f"[{loo[0]:+.4f},{loo[1]:+.4f}]"
                print(
                    f"    {pname:12s}: d(e_Delta)={_fmt_ci(ed)} (LOO {loo_s}, {', '.join(halves)}) | "
                    f"d(|e_Delta|)={_fmt_ci(ead)} | d(rms2)={_fmt_ci(erms)}"
                )


def _parse_int_tuple(s: str) -> tuple[int, ...]:
    return tuple(int(tok.strip()) for tok in s.split(",") if tok.strip())


def _parse_str_tuple(s: str) -> tuple[str, ...]:
    return tuple(tok.strip() for tok in s.split(",") if tok.strip())


def main() -> int:
    ap = argparse.ArgumentParser(description="Probe 58H-2B: Controlled (111, 001) Resolution Screen & 3x3 Readout Grid")
    ap.add_argument("--workers", type=int, default=4, help="Parallel worker processes (default: 4)")
    ap.add_argument("--n-grid", type=str, default="144,288,576", help="Comma-separated N values (default: 144,288,576)")
    ap.add_argument("--seeds", type=str, default=",".join(ALL_SEEDS), help="Comma-separated seed IDs")
    ap.add_argument("--out-json", type=pathlib.Path, default=None, help="Output results JSON path")
    ap.add_argument("--out-manifest", type=pathlib.Path, default=None, help="Output separate anchored manifest JSON path")
    ap.add_argument("--progress-file", type=pathlib.Path, default=None, help="Atomic JSON progress file")
    ap.add_argument("--p58h2a-json", type=pathlib.Path, default=None, help="Path to committed Probe 58H-2A JSON for N=144 parity")
    ap.add_argument("--validate-only", type=pathlib.Path, default=None, help="Validate an existing results JSON")
    ap.add_argument("--manifest", type=pathlib.Path, default=None, help="Separate anchored manifest JSON for --validate-only")
    ap.add_argument(
        "--replay-mode", type=str, default="stratified", choices=("none", "stratified", "full-endpoints"),
        help="Live coordinate-to-optics replay coverage during --validate-only (default: stratified)",
    )
    ap.add_argument("--replay-workers", type=int, default=4, help="Worker processes for live replay (default: 4)")
    ap.add_argument("--run-tamper-suite", action="store_true", help="Run adversarial mutation suite during --validate-only")
    args = ap.parse_args()

    if args.validate_only is not None:
        try:
            doc = json.loads(args.validate_only.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError, ValueError) as exc:
            print(json.dumps({"valid": False, "errors": [f"failed to load results JSON: {exc}"], "report": {}}, indent=2, sort_keys=True))
            return 2
        mf = None
        if args.manifest is not None:
            try:
                mf = json.loads(args.manifest.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError, ValueError) as exc:
                print(json.dumps({"valid": False, "errors": [f"failed to load manifest JSON: {exc}"], "report": {}}, indent=2, sort_keys=True))
                return 2
        ok, errs, rep = validate_results_doc(
            doc,
            manifest=mf,
            replay_mode=args.replay_mode,
            replay_workers=args.replay_workers,
            run_swapped_table_test=(args.replay_mode != "none"),
            p58h2a_path=args.p58h2a_json,
        )
        out_obj: dict[str, Any] = {"valid": ok, "errors": errs, "report": rep}
        if args.run_tamper_suite:
            if mf is None:
                out_obj["valid"] = False
                out_obj["errors"] = list(errs) + ["--run-tamper-suite requires --manifest"]
                print(json.dumps(out_obj, indent=2, sort_keys=True))
                return 2
            ts = run_adversarial_tamper_suite(doc, mf, p58h2a_path=args.p58h2a_json)
            out_obj["tamper_suite"] = ts
            ok = ok and bool(ts["all_passed"])
            out_obj["valid"] = ok
        print(json.dumps(out_obj, indent=2, sort_keys=True))
        return 0 if ok else 2

    n_grid = _parse_int_tuple(args.n_grid)
    seeds = _parse_str_tuple(args.seeds)
    doc, manifest = run_screen(
        n_grid=n_grid,
        seeds=seeds,
        workers=args.workers,
        out_json=args.out_json,
        out_manifest=args.out_manifest,
        progress_file=args.progress_file,
        p58h2a_path=args.p58h2a_json,
    )
    _print_summary(doc, manifest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
