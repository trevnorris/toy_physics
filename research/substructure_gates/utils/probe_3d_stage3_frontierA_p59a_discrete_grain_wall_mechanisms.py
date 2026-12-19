#!/usr/bin/env python3
"""
Probe 59A (`probe59a_v2`) — Frontier A Stage 1: Microscopic Discrete-Grain Wall
Mechanisms, Exact Nonlocal Static Neutral Transfer Kernels, Discrete Manton vs.
Oscillatory Tail Forces, Transverse Stability, & Same-Rule Chiral / EM Excitations.

Scientific scope & origin:
  Follows the 19 Dec 2026 closeout of the homogeneous Voronoi optical-discretization
  campaign (`Grain_IR_closeout.md`, commit `89bc02c4e`) and opens Frontier A: finding
  what minimal dynamical microscopic grain variable — coupled directly to the shared
  5D `n_s = 2 n_f` discrete hopping rule with ZERO pasted-in continuum `V2B` polynomials
  — selects two inequivalent spin-0-favored bulk phases and earns a finite-thickness
  brane slab (`~5-12` grain pitches) with localized chiral and EM diagnostics.

  Pits 9 physical discrete-grain preparations head-to-head against 3 mandatory MUST-FAIL
  controls (12 rows total) on one unified 5D layered-grain solver (`h = 1.0`, `a = 0.60`,
  `r_W = 0.75`, `ell_W = 0.65`, `m_0 = 0.40`, `SmoothK0` proper-time regulator, exact
  5D `B_5` / 4D `B_4` / 3D `B_3` symmetry-reduced Bloch orbits + explicit real-space
  `N_w`-layer 1D transfer/slab solvers).

  Remediates every Codex R1 finding (`audit_probe59a_r1.md`, H1-H5, M1-M6, L1-L3):
    - H1: `N_W_EXACT_TRACE = 48` preserving local `N_w = 64` energy ordering on both
          `hop1` and `paired`, explicitly labeled as a fixed-profile nonlocal bracket
          (not a stationary nonlocal Euler-Lagrange solution).
    - H2: Single unified bare neutral wall action (`neutral_bare_stencil = 'hop1'`)
          used consistently across W2, W3, transverse `k_par`, and discrete Manton.
    - H3/H4/M6: Canonical mandatory execution & measurement schema derived strictly
          from candidate identity, solved `g_odd` equal-pressure binding, full recursive
          scientific payload comparison on replay (including controls C1-C4), strict
          type-checked protocol equality, duplicate-key JSON rejection, intermediate
          overflow checks, stdout verification, and 27-case regression tamper suite.
    - H5: Translation-mode projection (`f_opp_proj`) separating pure breathing compliance
          from mode-0 pinning contamination, exact `C(0)` normalization, and honest
          reporting vs. Section 139.
    - M1-M5/L1-L3: Constrained free-gradient archiving, measured finite-distance tail
          labels, positive-definite vs. non-softening transverse distinction (zero false
          buckling claim on `A3a`), direct chirality-sector SVD with stencil-specific
          Kaplan threshold `c_W b(pi)^2` and exact 1D Bloch bulk spectral gaps, explicit
          non-confining EM verdict wording, and small-grid / provenance guards.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import pathlib
import sys
import time
from math import factorial
from typing import Any

# Set single-thread BLAS defaults BEFORE importing NumPy/SciPy (Codex R1 L2)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.special as sp

SCRIPT_VERSION = "probe59a_v2"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
GATES_DIR = REPO_ROOT / "research" / "substructure_gates"

DEFAULT_RESULTS_OUT = GATES_DIR / "results" / "probe59a_discrete_grain_wall_mechanisms_results.json"
DEFAULT_MANIFEST_OUT = GATES_DIR / "results" / "probe59a_discrete_grain_wall_mechanisms_manifest.json"
DEFAULT_STDOUT_OUT = GATES_DIR / "results" / "probe59a_discrete_grain_wall_mechanisms_stdout.txt"

# Frozen microscopic constants (inherited from our `n_s = 2 n_f` SmoothK0 baseline)
H_PITCH = 1.0
A_CUT = 0.60
R_W = 0.75
ELL_W = 0.65
C_W = R_W * (ELL_W ** 3) / 4.0
M0_BASE = 0.40
P_SAT = 0.50
C_INF = 0.18
Y_FERM = 1.10

# Grid resolutions (deterministic, zero RNG)
M_PERP_PROD = 16       # 16^4 = 65,536 4D points in 330 B_4 orbits; 16^5 in 792 B_5 orbits
M_W_KERNEL = 64        # Exact discrete neutral kernel & real-space Green's function grid
M_PERP_EXACT_SLAB = 12 # 12^4 = 20,736 exact 4D points in 126 orbits for exact inhomogeneous trace
N_W_SLAB = 64          # Primary discrete 1D wall/slab solver length
N_W_SLAB_LARGE = 96    # Box-size convergence verification length
N_W_EXACT_TRACE = 48   # Exact full inhomogeneous 5D 1-loop trace length (preserves N_w=64 order!)
M_EM_GRID = 12         # 5D discrete lattice for exact gauge-invariant Z_EM (q = 2*pi/12)

CANDIDATE_KEYS = (
    "A1_pure1L",
    "A1_stiff_asym_raw",
    "A1_stiff_asym_eqp",
    "A1_stiff_paired_same_c",
    "A1_stiff_paired_eqp",
    "A2_bond_aniso",
    "A3a_lifshitz_neg",
    "A3b_biharm_pos",
    "A3b_samesign",
    "MF1_sym_partner",
    "MF2_same_sign_1hop",
    "MF3_locked_mass",
)
EXACT_TRACE_KEYS = ("A1_stiff_asym_eqp", "A1_stiff_paired_eqp")
BOX_CONV_KEYS = ("A1_stiff_asym_eqp", "A1_stiff_paired_eqp", "A3b_biharm_pos")
EM_STIFFNESS_KEYS = ("A1_stiff_asym_eqp", "A1_stiff_paired_eqp", "A3b_biharm_pos")


# ---------------------------------------------------------------------------
# Section 1: Strict Numeric Safety & Canonical Digest Helpers
# ---------------------------------------------------------------------------

def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _canonical_payload_sha256(obj: Any) -> str:
    return _sha256_bytes(_canonical_json_bytes(obj))


def _require_finite_float(val: Any, label: str) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
        raise ValueError(f"Non-numeric value for {label}: {val!r}")
    f = float(val)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite value for {label}: {val!r}")
    return f


def _require_nonneg_float(val: Any, label: str, upper: float | None = None) -> float:
    f = _require_finite_float(val, label)
    if f < 0.0:
        raise ValueError(f"Negative value for {label}: {f}")
    if upper is not None and f > upper:
        raise ValueError(f"Value for {label} exceeds upper bound {upper}: {f}")
    return f


def _require_strict_int(val: Any, label: str, lower: int | None = None, upper: int | None = None) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise ValueError(f"Non-integer value for {label}: {val!r}")
    iv = int(val)
    if lower is not None and iv < lower:
        raise ValueError(f"Integer {label}={iv} below lower bound {lower}")
    if upper is not None and iv > upper:
        raise ValueError(f"Integer {label}={iv} above upper bound {upper}")
    return iv


def _require_bool(val: Any, label: str) -> bool:
    if not isinstance(val, bool):
        raise ValueError(f"Expected bool for {label}, got {type(val).__name__}: {val!r}")
    return val


def _safe_max(values: list[float] | np.ndarray, label: str) -> float:
    seq = list(values)
    if len(seq) == 0:
        raise ValueError(f"Empty sequence for _safe_max({label})")
    best = _require_finite_float(seq[0], f"{label}[0]")
    for idx in range(1, len(seq)):
        v = _require_finite_float(seq[idx], f"{label}[{idx}]")
        if v > best:
            best = v
    return best


def _safe_min(values: list[float] | np.ndarray, label: str) -> float:
    seq = list(values)
    if len(seq) == 0:
        raise ValueError(f"Empty sequence for _safe_min({label})")
    best = _require_finite_float(seq[0], f"{label}[0]")
    for idx in range(1, len(seq)):
        v = _require_finite_float(seq[idx], f"{label}[{idx}]")
        if v < best:
            best = v
    return best


def _check_finite_strict(obj: Any, path: str = "root") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite_strict(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _check_finite_strict(v, f"{path}[{idx}]")
    elif isinstance(obj, (float, np.floating)):
        if not math.isfinite(float(obj)):
            raise ValueError(f"Non-finite float at {path}: {obj!r}")
    elif isinstance(obj, str):
        if obj.strip().lower() in ("nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"):
            raise ValueError(f"Stringified non-finite token at {path}: {obj!r}")


def _check_positive_finite_spectrum(evals: np.ndarray, label: str) -> float:
    if evals.size == 0:
        raise ValueError(f"Empty spectrum for {label}")
    if not bool(np.all(np.isfinite(evals))):
        raise ValueError(f"Non-finite eigenvalue in {label}")
    lmin = float(np.min(evals))
    if lmin <= 0.0:
        raise ValueError(f"Non-positive eigenvalue in {label}: {lmin}")
    return lmin


def _safe_mul(a: float, b: float, label: str) -> float:
    prod = a * b
    if not math.isfinite(prod):
        raise ValueError(f"Overflow/non-finite product in {label}: {a} * {b}")
    return prod


def _safe_div(num: float, den: float, label: str) -> float:
    if den == 0.0:
        raise ValueError(f"Zero denominator in {label}")
    q = num / den
    if not math.isfinite(q):
        raise ValueError(f"Overflow/non-finite quotient in {label}: {num} / {den}")
    return q


def _exact_json_equal(a: Any, b: Any) -> bool:
    """Type-strict JSON equality (rejecting Python True == 1 / False == 0)."""
    if type(a) is not type(b):
        if isinstance(a, bool) or isinstance(b, bool):
            return False
        if isinstance(a, (int, float)) and isinstance(b, (int, float)):
            return float(a) == float(b)
        return False
    if isinstance(a, dict):
        if set(a.keys()) != set(b.keys()):
            return False
        return all(_exact_json_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(_exact_json_equal(x, y) for x, y in zip(a, b))
    return bool(a == b)


def _loads_no_duplicate_keys(raw: str) -> Any:
    """Strict JSON loader that rejects duplicate object keys."""
    def _pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON object key: {k!r}")
            out[k] = v
        return out
    return json.loads(raw, object_pairs_hook=_pairs_hook)


def _strip_telemetry_wall_seconds(obj: Any) -> Any:
    """Return deep copy of a candidate or control record with wall_seconds stripped."""
    c = copy.deepcopy(obj)
    if isinstance(c, dict) and "wall_seconds" in c:
        c.pop("wall_seconds", None)
    return c


def _compare_scientific_records(
    stored: Any, fresh: Any, path: str, *, tol: float = 1e-10
) -> tuple[list[str], float]:
    """Recursively compare every field of two scientific records with strict types & tolerance."""
    errs: list[str] = []
    max_diff = 0.0
    if isinstance(stored, bool) or isinstance(fresh, bool):
        if type(stored) is not type(fresh) or stored != fresh:
            errs.append(f"{path}: bool mismatch stored={stored!r} vs fresh={fresh!r}")
        return errs, max_diff
    if isinstance(stored, (int, float)) and isinstance(fresh, (int, float)):
        sf = float(stored)
        ff = float(fresh)
        if not (math.isfinite(sf) and math.isfinite(ff)):
            errs.append(f"{path}: non-finite value stored={sf!r} vs fresh={ff!r}")
            return errs, max_diff
        d = abs(sf - ff)
        max_diff = d
        scale = max(1.0, abs(sf), abs(ff))
        if d > tol * scale:
            errs.append(f"{path}: numeric mismatch stored={sf:.12g} vs fresh={ff:.12g} (diff={d:.3e})")
        return errs, max_diff
    if type(stored) is not type(fresh):
        errs.append(f"{path}: type mismatch stored={type(stored).__name__} vs fresh={type(fresh).__name__}")
        return errs, max_diff
    if isinstance(stored, dict):
        sk, fk = set(stored.keys()), set(fresh.keys())
        if sk != fk:
            errs.append(f"{path}: key mismatch extra={sorted(sk - fk)} missing={sorted(fk - sk)}")
            return errs, max_diff
        for k in sorted(sk):
            e_sub, d_sub = _compare_scientific_records(stored[k], fresh[k], f"{path}.{k}", tol=tol)
            errs.extend(e_sub)
            if d_sub > max_diff:
                max_diff = d_sub
        return errs, max_diff
    if isinstance(stored, list):
        if len(stored) != len(fresh):
            errs.append(f"{path}: list len mismatch stored={len(stored)} vs fresh={len(fresh)}")
            return errs, max_diff
        for idx, (sv, fv) in enumerate(zip(stored, fresh)):
            e_sub, d_sub = _compare_scientific_records(sv, fv, f"{path}[{idx}]", tol=tol)
            errs.extend(e_sub)
            if d_sub > max_diff:
                max_diff = d_sub
        return errs, max_diff
    if stored != fresh:
        errs.append(f"{path}: value mismatch stored={stored!r} vs fresh={fresh!r}")
    return errs, max_diff


# ---------------------------------------------------------------------------
# Section 2: SmoothK0 Kernel, Stencils (1-hop & Paired 2-hop), & 4D B_4 Orbits
# ---------------------------------------------------------------------------

def _F_k0(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f(x) = -2 K_0(2 a sqrt(x)), strictly increasing and concave on x > 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to _F_k0")
    return -2.0 * sp.k0(2.0 * a_cut * np.sqrt(x))


def _Fp_k0(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f'(x) = +2 a K_1(2 a sqrt(x)) / sqrt(x) > 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to _Fp_k0")
    sx = np.sqrt(x)
    return 2.0 * a_cut * sp.k1(2.0 * a_cut * sx) / sx


def _Fpp_k0(x: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """f''(x) = -(2 a^2 / x) K_0(2 a sqrt(x)) - (2 a / x^{3/2}) K_1(2 a sqrt(x)) < 0."""
    if not bool(np.all(np.isfinite(x))) or float(np.min(x)) <= 0.0:
        raise ValueError("Non-finite or non-positive argument to _Fpp_k0")
    sx = np.sqrt(x)
    y = 2.0 * a_cut * sx
    return -2.0 * (a_cut ** 2) * sp.k0(y) / x - 2.0 * a_cut * sp.k1(y) / (x * sx)


def _dd_Fp_k0(x: np.ndarray, y: np.ndarray, a_cut: float = A_CUT) -> np.ndarray:
    """Exact divided difference (f'(x) - f'(y)) / (x - y), smooth limit f''(x)."""
    fx = _Fp_k0(x, a_cut)
    fy = _Fp_k0(y, a_cut)
    fpx = _Fpp_k0(x, a_cut)
    fpy = _Fpp_k0(y, a_cut)
    diff = x - y
    scale = 1.0 + np.abs(x) + np.abs(y)
    mask = np.abs(diff) > 1e-9 * scale
    safe_diff = np.where(mask, diff, 1.0)
    return np.where(mask, (fx - fy) / safe_diff, 0.5 * (fpx + fpy))


def stencil_1d_symbols(k: np.ndarray, stencil: str, h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """
    Return (b(k), s(k)) along one lattice axis of pitch h:
      - 'hop1'  : b(k) = (4/h^2) sin^2(k h / 2),       s(k) = (1/h) sin(k h)
      - 'paired': b*(k) = (4/h^2) sin^2(kh/2)(1 + (1/3) sin^2(kh/2)) = k^2 + O(k^6)
                  s*(k) = (1/h) sin(kh)(1 + (2/3) sin^2(kh/2))      = k   + O(k^5)
    """
    s2 = np.sin(0.5 * k * h) ** 2
    sk = np.sin(k * h)
    if stencil == "hop1":
        return (4.0 / (h ** 2)) * s2, (1.0 / h) * sk
    if stencil == "paired":
        return (4.0 / (h ** 2)) * s2 * (1.0 + s2 / 3.0), (1.0 / h) * sk * (1.0 + (2.0 / 3.0) * s2)
    raise ValueError(f"Unknown stencil: {stencil!r}")


def build_4d_b4_orbits(m_perp: int, h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """
    Build exact B_4 symmetry-reduced antiperiodic 4D Brillouin-zone orbits:
      k_mu in {(2 j + 1) pi / (m_perp h)}, 0 <= j_0 <= j_1 <= j_2 <= j_3 < m_perp/2.
    Sum of weights equals 1.0 identically; exact match to full m_perp^4 grid.
    """
    if m_perp % 2 != 0 or m_perp < 2:
        raise ValueError(f"m_perp must be even >= 2, got {m_perp}")
    half = m_perp // 2
    ks_1d = (2.0 * np.arange(half, dtype=np.float64) + 1.0) * math.pi / (m_perp * h)
    pts: list[tuple[float, float, float, float]] = []
    wts: list[float] = []
    for i0 in range(half):
        for i1 in range(i0, half):
            for i2 in range(i1, half):
                for i3 in range(i2, half):
                    cnt: dict[int, int] = {}
                    for v in (i0, i1, i2, i3):
                        cnt[v] = cnt.get(v, 0) + 1
                    perm = 24
                    for c in cnt.values():
                        perm //= factorial(c)
                    pts.append((float(ks_1d[i0]), float(ks_1d[i1]), float(ks_1d[i2]), float(ks_1d[i3])))
                    wts.append(float(perm * 16))
    pts_arr = np.asarray(pts, dtype=np.float64)
    wts_arr = np.asarray(wts, dtype=np.float64) / float(m_perp ** 4)
    return pts_arr, wts_arr


def build_5d_b5_orbits(m_5d: int, h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """
    Build exact B_5 hypercubic symmetry-reduced antiperiodic 5D Brillouin-zone orbits:
      k_a in {(2 j + 1) pi / (m_5d h)}, 0 <= j_0 <= j_1 <= j_2 <= j_3 <= j_4 < m_5d/2.
    For m_5d = 16 (16^5 = 1,048,576 exact 5D points), reduces identically to 792 orbits!
    """
    if m_5d % 2 != 0 or m_5d < 2:
        raise ValueError(f"m_5d must be even >= 2, got {m_5d}")
    half = m_5d // 2
    ks_1d = (2.0 * np.arange(half, dtype=np.float64) + 1.0) * math.pi / (m_5d * h)
    pts: list[tuple[float, float, float, float, float]] = []
    wts: list[float] = []
    for i0 in range(half):
        for i1 in range(i0, half):
            for i2 in range(i1, half):
                for i3 in range(i2, half):
                    for i4 in range(i3, half):
                        cnt: dict[int, int] = {}
                        for v in (i0, i1, i2, i3, i4):
                            cnt[v] = cnt.get(v, 0) + 1
                        perm = 120
                        for c in cnt.values():
                            perm //= factorial(c)
                        pts.append((float(ks_1d[i0]), float(ks_1d[i1]), float(ks_1d[i2]), float(ks_1d[i3]), float(ks_1d[i4])))
                        wts.append(float(perm * 32))
    pts_arr = np.asarray(pts, dtype=np.float64)
    wts_arr = np.asarray(wts, dtype=np.float64) / float(m_5d ** 5)
    return pts_arr, wts_arr


def build_5d_homogeneous_mesh(m_perp: int, m_w: int, stencil: str, h: float = H_PITCH) -> dict[str, Any]:
    """
    Precompute 5D homogeneous Bloch arrays:
      - Full (4D B_4 orbits) x (m_w explicit k_w) arrays (B5, K5, W5) for nonlocal K_neut(q_w) & aniso.
      - Exact isotropic 5D B_5 orbits (m_perp^5 reduced to C(m_perp/2+4, 5) orbits) in
        (B5_flat, K5_flat, W5_flat, cWB2_flat) for fast exact isotropic V_1L(phi) evaluation.
    """
    pts4, wts4 = build_4d_b4_orbits(m_perp, h=h)
    b4_parts, s4_parts = stencil_1d_symbols(pts4, stencil, h=h)
    b4 = np.sum(b4_parts, axis=1)
    s4sq = np.sum(s4_parts ** 2, axis=1)
    kw = (2.0 * np.arange(m_w, dtype=np.float64) + 1.0) * math.pi / (m_w * h) - math.pi / h
    bw, sw = stencil_1d_symbols(kw, stencil, h=h)
    B5 = b4[:, None] + bw[None, :]
    K5 = s4sq[:, None] + (sw[None, :] ** 2)
    W5 = np.broadcast_to(wts4[:, None] / float(m_w), B5.shape).copy()

    pts5, wts5 = build_5d_b5_orbits(m_perp, h=h)
    b5_parts, s5_parts = stencil_1d_symbols(pts5, stencil, h=h)
    B5_b5 = np.sum(b5_parts, axis=1)
    K5_b5 = np.sum(s5_parts ** 2, axis=1)
    return {
        "m_perp": m_perp,
        "m_w": m_w,
        "stencil": stencil,
        "h": h,
        "pts4": pts4,
        "wts4": wts4,
        "b4": b4,
        "s4sq": s4sq,
        "kw": kw,
        "bw": bw,
        "sw": sw,
        "B5": B5,
        "K5": K5,
        "W5": W5,
        "B5_flat": B5_b5,
        "K5_flat": K5_b5,
        "W5_flat": wts5,
        "cWB2_flat": C_W * (B5_b5 ** 2),
    }


# ---------------------------------------------------------------------------
# Section 3: Candidate Model Definitions & Exact 1-Loop Free Energy / Kernel
# ---------------------------------------------------------------------------

def scalar_gap_derivs(phi: np.ndarray, params: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact m_B^2(phi) and its first two derivatives wrt phi for mass-splitting models:
      - mode == 'split' : m_0^2 + (c_sat phi^2 + g_odd phi^3)/(1 + (phi/p_sat)^2) + c_inf phi^2
      - mode == 'locked': (m_0 + phi)^2
      - mode == 'aniso' : m_0^2 (constant; order parameter modulates inter-layer bond conductance)
    """
    mode = params["coupling_mode"]
    m0 = float(params["m0"])
    if mode == "split":
        c_sat = float(params["c_sat"])
        g_odd = float(params["g_odd"])
        ps = float(params["p_sat"])
        c_inf = float(params["c_inf"])
        u = (phi / ps) ** 2
        den = 1.0 + u
        num = c_sat * (phi ** 2) + g_odd * (phi ** 3)
        dnum = 2.0 * c_sat * phi + 3.0 * g_odd * (phi ** 2)
        d2num = 2.0 * c_sat + 6.0 * g_odd * phi
        dden = 2.0 * phi / (ps ** 2)
        d2den = 2.0 / (ps ** 2)
        ms2 = (m0 ** 2) + num / den + c_inf * (phi ** 2)
        dms2 = (dnum * den - num * dden) / (den ** 2) + 2.0 * c_inf * phi
        d2ms2 = (
            (d2num * den - num * d2den) / (den ** 2)
            - 2.0 * dden * (dnum * den - num * dden) / (den ** 3)
            + 2.0 * c_inf
        )
        return ms2, dms2, d2ms2
    if mode == "locked":
        m = m0 + phi
        return m ** 2, 2.0 * m, np.full_like(phi, 2.0)
    if mode == "aniso":
        z = np.zeros_like(phi)
        return np.full_like(phi, m0 ** 2), z, z
    raise ValueError(f"Unknown coupling_mode: {mode!r}")


def eval_V_1L_vec(phi_arr: np.ndarray, params: dict[str, Any], mesh5: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact 1-loop discrete 5D effective potential V_1L(phi), V'_1L(phi), V''_1L(phi)
    per unit 5-volume for a vector of homogeneous order-parameter values `phi_arr`.
    Zero bare polynomial V_bare === 0 across every candidate.
    """
    p = np.asarray(phi_arr, dtype=np.float64)
    mode = params["coupling_mode"]
    B5_f = mesh5["B5_flat"]
    K5_f = mesh5["K5_flat"]
    W5_f = mesh5["W5_flat"]

    if mode == "aniso":
        # Pure geometric inter-layer bond anisotropy t_w = exp(delta) along axis w
        m0 = float(params["m0"])
        b4_2d = mesh5["b4"][:, None]
        s4sq_2d = mesh5["s4sq"][:, None]
        bw_2d = mesh5["bw"][None, :]
        sw2_2d = (mesh5["sw"][None, :]) ** 2
        W5_2d = mesh5["W5"]
        vs = np.empty(len(p), dtype=np.float64)
        dvs = np.empty(len(p), dtype=np.float64)
        d2vs = np.empty(len(p), dtype=np.float64)
        for idx, dval in enumerate(p):
            tw = math.exp(float(dval))
            B_an = b4_2d + tw * bw_2d
            dB = tw * bw_2d
            d2B = tw * bw_2d
            K_an = s4sq_2d + (tw ** 2) * sw2_2d
            dK = 2.0 * (tw ** 2) * sw2_2d
            d2K = 4.0 * (tw ** 2) * sw2_2d
            qB = B_an + m0 ** 2
            W0 = m0 + C_W * (B_an ** 2)
            dW0 = 2.0 * C_W * B_an * dB
            d2W0 = 2.0 * C_W * (dB ** 2 + B_an * d2B)
            qF = K_an + W0 ** 2
            dqF = dK + 2.0 * W0 * dW0
            d2qF = d2K + 2.0 * (dW0 ** 2 + W0 * d2W0)
            vs[idx] = float(np.sum(W5_2d * (2.0 * _F_k0(qB) - 2.0 * _F_k0(qF))))
            dvs[idx] = float(np.sum(W5_2d * (2.0 * _Fp_k0(qB) * dB - 2.0 * _Fp_k0(qF) * dqF)))
            d2vs[idx] = float(
                np.sum(
                    W5_2d
                    * (
                        2.0 * (_Fpp_k0(qB) * (dB ** 2) + _Fp_k0(qB) * d2B)
                        - 2.0 * (_Fpp_k0(qF) * (dqF ** 2) + _Fp_k0(qF) * d2qF)
                    )
                )
            )
        return vs, dvs, d2vs

    p2 = p[:, None]
    ms2, dms2, d2ms2 = scalar_gap_derivs(p2, params)
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    cWB2_f = mesh5["cWB2_flat"]

    W0 = m0 + af * p2 + cWB2_f[None, :]
    qB = B5_f[None, :] + ms2
    qF = K5_f[None, :] + (W0 ** 2) + ((yf * p2) ** 2)
    dqF = 2.0 * W0 * af + 2.0 * (yf ** 2) * p2
    d2qF = 2.0 * (af ** 2 + yf ** 2)

    vs = (2.0 * _F_k0(qB) - 2.0 * _F_k0(qF)) @ W5_f
    dvs = (2.0 * _Fp_k0(qB) * dms2 - 2.0 * _Fp_k0(qF) * dqF) @ W5_f
    d2vs = (
        2.0 * (_Fpp_k0(qB) * (dms2 ** 2) + _Fp_k0(qB) * d2ms2)
        - 2.0 * (_Fpp_k0(qF) * (dqF ** 2) + _Fp_k0(qF) * d2qF)
    ) @ W5_f
    return vs, dvs, d2vs


def eval_nonlocal_neutral_kernel(
    qw_arr: np.ndarray, phi0: float, params: dict[str, Any], mesh5: dict[str, Any]
) -> dict[str, np.ndarray]:
    """
    Exact discrete 1-loop nonlocal static neutral response kernel K_neut(q_w) =
    K_bare(q_w) + Pi_B(q_w) + Pi_F(q_w) in homogeneous phase `phi0`.
    Evaluates the exact 4D-Bloch + 1D-w divided-difference bubble for both the
    scalar and flavor-doublet Dirac operator H = D x I_2 + W_3 x tau_3 + W_1 x tau_1,
    retaining all [W_3, D], [W_1, D], and [W_3, W_1] commutators.
    """
    mode = params["coupling_mode"]
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    stencil = mesh5["stencil"]
    neutral_bare_stencil = str(params.get("neutral_bare_stencil", "hop1"))
    h = float(mesh5["h"])
    bq_bare, _ = stencil_1d_symbols(qw_arr, neutral_bare_stencil, h=h)
    k_bare = c2 * bq_bare + c4 * (bq_bare ** 2)

    if mode == "aniso":
        # Exact 1-loop susceptibility for inter-layer bond modulation delta_w at homogeneous delta = phi0
        m0 = float(params["m0"])
        tw = math.exp(phi0)
        b4 = mesh5["b4"][:, None]
        s4sq = mesh5["s4sq"][:, None]
        kw = mesh5["kw"]
        bw1, sw1 = stencil_1d_symbols(kw, stencil, h=h)
        W5 = mesh5["W5"]
        B1 = b4 + tw * bw1[None, :]
        K1 = s4sq + (tw * sw1[None, :]) ** 2
        W01 = m0 + C_W * (B1 ** 2)
        qB1 = B1 + m0 ** 2
        qF1 = K1 + W01 ** 2
        pi_b = np.zeros(len(qw_arr), dtype=np.float64)
        pi_f = np.zeros(len(qw_arr), dtype=np.float64)
        # Note: for bond modulation delta_{w+1/2} = eps cos(q_w (w+1/2)),
        # <k+q| delta B |k> = tw * 4 sin((k+q/2)/2) sin(k/2) ... wait:
        # Exact vertex for link (w, w+1) with weight tw * exp(delta_w):
        # B_w = sum_w tw exp(delta_w) |e_{w+1} - e_w><e_{w+1} - e_w|
        # <k+q| B_1 |k> = tw * (e^{-i(k+q)} - 1)(e^{ik} - 1) e^{i q/2} = tw * 4 sin((k+q)/2) sin(k/2)
        # <k+q| B_2 |k> (q=0 contact) = tw * 4 sin^2(k/2) = tw * bw1!
        # Similarly for 1-hop D_w: <k+q| D_1 |k> = i tw * (sin(k+q/2) cos(q/2) -> exact: i tw * (e^{ik} e^{iq/2} - e^{-i(k+q)} e^{-iq/2})/2
        # Wait: (D_w)_{w, w+1} = +(1/2) tw exp(delta_w), (D_w)_{w+1, w} = -(1/2) tw exp(delta_w):
        # <k+q| D_1 |k> = tw * (1/2) (e^{ik} - e^{-i(k+q)}) e^{iq/2}? Check q=0: tw * i sin(k)!
        # Let's check: sum_w e^{-i(k+q)w} [ (1/2) e^{iq(w+1/2)} e^{ik(w+1)} - (1/2) e^{iq(w-1/2)} e^{ik(w-1)} ]
        # = (1/2) [ e^{i(k + q/2)} - e^{-i(k + q/2)} ] = i sin(k + q/2)!
        # Exact check at q=0: i sin(k) == i sw1!
        # And <k+q| B_1 |k>: sum_w e^{-i(k+q)w} [ e^{iq(w+1/2)}(e^{ikw} - e^{ik(w+1)}) + e^{iq(w-1/2)}(e^{ikw} - e^{ik(w-1)}) ]
        # = e^{iq/2}(1 - e^{ik}) + e^{-iq/2}(1 - e^{-ik}) = 2 cos(q/2) - 2 cos(k + q/2) = 4 sin((k+q)/2) sin(k/2) ... wait:
        # 2 cos(q/2) - 2 cos(k+q/2) = 4 sin((k+q)/2) sin(k/2) ONLY when q=0? Check:
        # 2 cos(a) - 2 cos(b) = 4 sin((b+a)/2) sin((b-a)/2) = 4 sin((k+q)/2) sin(k/2)! EXACT!
        for idx, qw in enumerate(qw_arr):
            kw2 = kw + float(qw)
            bw2, sw2 = stencil_1d_symbols(kw2, stencil, h=h)
            B2 = b4 + tw * bw2[None, :]
            K2 = s4sq + (tw * sw2[None, :]) ** 2
            W02 = m0 + C_W * (B2 ** 2)
            qB2 = B2 + m0 ** 2
            qF2 = K2 + W02 ** 2
            b1_mat = tw * (4.0 * np.sin(0.5 * kw2 * h) * np.sin(0.5 * kw * h))[None, :]
            d1_mat = tw * np.sin((kw + 0.5 * float(qw)) * h)[None, :]  # imaginary coeff of Gamma_w
            # Scalar: Q_B2 = tw*bw1, Q_B1 = b1_mat
            pi_b[idx] = float(np.sum(W5 * 2.0 * (_Fp_k0(qB1) * (tw * bw1[None, :]) + _dd_Fp_k0(qB1, qB2) * (b1_mat ** 2))))
            # Fermion: H = i s.Gamma + W0; H_1 = i d1_mat Gamma_w + C_W*(B1 + B2)*b1_mat
            # H_2 (q=0 contact): i tw*sw1 Gamma_w + C_W*(2 B1*(tw*bw1) + 2*(b1_mat_q0)^2)?
            # Wait: for q=0, exact d^2(H^dag H)/ddelta^2 = d2qF = 4 tw^2 sw1^2 + 2 dW0^2 + 2 W0 d2W0,
            # while at general q, Q_{F,1} = H_0(k+q)^dag H_1 + H_1^dag H_0(k),
            # Q_{F,2} = 2 H_1^dag H_1 + H_0^dag H_2 + H_2^dag H_0!
            # Notice H_1 = i d1 Gamma_w + w1 I_4 with w1 = C_W*(B1+B2)*b1_mat,
            # H_0(k) = i s_perp.Gamma_perp + i (tw*sw1) Gamma_w + W01 I_4:
            # H_0(k+q)^dag H_1 + H_1^dag H_0(k):
            #   I_4 coeff      : tw*(sw2 + sw1)*d1_mat + (W02 + W01)*w1
            #   i Gamma_w coeff: (W02 - W01)*d1_mat + tw*(sw1 - sw2)*w1
            #   Gamma_perp*Gamma_w coeff: s_perp * (d1_mat - d1_mat) = 0 (since d1_mat is real and commutes!)
            # Wait: check (-i s_perp.G_p)(i d1 G_w) + (-i d1 G_w)(i s_perp.G_p) = s_perp d1 (G_p G_w + G_w G_p) = 0!
            w1_mat = C_W * (B1 + B2) * b1_mat
            q1_I = tw * (sw2[None, :] + sw1[None, :]) * d1_mat + (W02 + W01) * w1_mat
            q1_Gw = (W02 - W01) * d1_mat + tw * (sw1[None, :] - sw2[None, :]) * w1_mat
            q1_sq = q1_I ** 2 + q1_Gw ** 2
            # Contact Q_{F,2}(q): H_2 at momentum shift 0 (exact diagonal expectation):
            # B_2(k) = tw*bw1, D_2(k) = i tw*sw1 Gamma_w, W_2(k) = C_W * (B_1(k,k+q)*B_1(k+q,k) + B_1(k,k-q)*B_1(k-q,k) + 2 B_1(k)*B_2(k))
            # Wait: for A2, let's check exact diagonal contact using B_1(k, k+-q) for exactness at all q!
            kwm = kw - float(qw)
            b1_m = tw * (4.0 * np.sin(0.5 * kwm * h) * np.sin(0.5 * kw * h))[None, :]
            d1_m = tw * np.sin((kw - 0.5 * float(qw)) * h)[None, :]
            # Wait: H(phi_0 + eps cos(q w)) = H_0 + eps (H_1^+ + H_1^-)/2 + (eps^2/2) H_2
            # For exp(delta_w) = 1 + delta_w + (1/2) delta_w^2, the q=0 piece of delta_w^2 is 1/2 (avg of cos^2)!
            # So in our complex-exponential convention (delta_w = e^{iqw}), <k| Q_2 |k> =
            #   (H_1(k+q,k)^dag H_1(k+q,k) + H_1(k-q,k)^dag H_1(k-q,k)) + (H_0(k)^dag H_2(k) + H_2(k)^dag H_0(k))
            # where H_2(k) = i tw*sw1 Gamma_w + C_W*(2 B1*(tw*bw1) + b1_mat^2 + b1_m^2)  [Wait: (B0 + B1)^2 has B1^2 at 2nd order!]
            # Check q=0: b1_mat = b1_m = tw*bw1 -> 2 B1*(tw*bw1) + 2*(tw*bw1)^2 -> matches d2W0 = 2 C_W*(dB^2 + B*d2B)!
            # And H_1^dag H_1 at q=0: 2*(d1^2 + w1^2) = 2*(tw^2 sw1^2 + (2 C_W B1 dB)^2) -> matches d2qF = 4 tw^2 sw1^2 + 2 dW0^2 + 2 W0 d2W0!
            bwm, _ = stencil_1d_symbols(kwm, stencil, h=h)
            Bm = b4 + tw * bwm[None, :]
            w1_m = C_W * (B1 + Bm) * b1_m
            q2_contact = (
                (d1_mat ** 2 + w1_mat ** 2)
                + (d1_m ** 2 + w1_m ** 2)
                + 2.0 * (tw * sw1[None, :]) ** 2
                + 2.0 * W01 * C_W * (2.0 * B1 * (tw * bw1[None, :]) + b1_mat ** 2 + b1_m ** 2)
            )
            pi_f[idx] = float(np.sum(W5 * (-2.0) * (_Fp_k0(qF1) * q2_contact + _dd_Fp_k0(qF1, qF2) * q1_sq)))
        return {"k_bare": k_bare, "pi_B": pi_b, "pi_F": pi_f, "K_neut": k_bare + pi_b + pi_f}

    # Mass-splitting ('split') or locked ('locked') modes
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    ms2_arr, dms2_arr, d2ms2_arr = scalar_gap_derivs(np.array([phi0], dtype=np.float64), params)
    ms2, dms2, d2ms2 = float(ms2_arr[0]), float(dms2_arr[0]), float(d2ms2_arr[0])

    b4 = mesh5["b4"][:, None]
    s4sq = mesh5["s4sq"][:, None]
    kw = mesh5["kw"]
    bw1, sw1 = mesh5["bw"][None, :], mesh5["sw"][None, :]
    B1 = mesh5["B5"]
    K1 = mesh5["K5"]
    W5 = mesh5["W5"]
    W3_1 = m0 + af * phi0 + C_W * (B1 ** 2)
    W1_0 = yf * phi0
    qB1 = B1 + ms2
    qF1 = K1 + (W3_1 ** 2) + (W1_0 ** 2)

    cB = 2.0 * _Fp_k0(qB1) * d2ms2
    cF = -2.0 * _Fp_k0(qF1) * (2.0 * (af ** 2 + yf ** 2))
    pi_b = np.zeros(len(qw_arr), dtype=np.float64)
    pi_f = np.zeros(len(qw_arr), dtype=np.float64)

    for idx, qw in enumerate(qw_arr):
        kw2 = kw + float(qw)
        bw2, sw2 = stencil_1d_symbols(kw2, stencil, h=h)
        B2 = b4 + bw2[None, :]
        K2 = s4sq + (sw2[None, :] ** 2)
        qB2 = B2 + ms2
        W3_2 = m0 + af * phi0 + C_W * (B2 ** 2)
        qF2 = K2 + (W3_2 ** 2) + (W1_0 ** 2)

        q1_sq_avg = (
            (af * (W3_2 + W3_1) + 2.0 * yf * W1_0) ** 2
            + (yf * (W3_2 - W3_1)) ** 2
            + ((sw1 - sw2[None, :]) ** 2) * (af ** 2 + yf ** 2)
        )
        mB = 2.0 * _dd_Fp_k0(qB1, qB2) * (dms2 ** 2)
        mF = -2.0 * _dd_Fp_k0(qF1, qF2) * q1_sq_avg
        pi_b[idx] = float(np.sum(W5 * (cB + mB)))
        pi_f[idx] = float(np.sum(W5 * (cF + mF)))

    return {"k_bare": k_bare, "pi_B": pi_b, "pi_F": pi_f, "K_neut": k_bare + pi_b + pi_f}


# ---------------------------------------------------------------------------
# Section 4: Exact Full Inhomogeneous 5D 1-Loop Trace & Chiral/EM Operators
# ---------------------------------------------------------------------------

def _build_1d_periodic_ops(
    n_w: int, stencil: str, h: float = H_PITCH, *, antiperiodic: bool = False
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact n_w x n_w periodic or antiperiodic real-space B_w (symmetric) and D_w (skew-symmetric)."""
    if n_w < 3:
        raise ValueError(f"n_w must be >= 3, got {n_w}")
    if stencil == "paired" and n_w < 5:
        raise ValueError(f"paired periodic stencil requires n_w >= 5 to avoid coincident 2-hop wrap, got {n_w}")
    wrap = -1.0 if antiperiodic else 1.0
    B1 = np.zeros((n_w, n_w), dtype=np.float64)
    D1 = np.zeros((n_w, n_w), dtype=np.float64)
    for i in range(n_w):
        B1[i, i] = 2.0
        ip1 = (i + 1) % n_w
        s1 = wrap if i == n_w - 1 else 1.0
        B1[i, ip1] += -s1
        B1[ip1, i] += -s1
        D1[i, ip1] += 0.5 * s1
        D1[ip1, i] += -0.5 * s1
    if stencil == "hop1":
        return B1 / (h ** 2), D1 / h
    if stencil == "paired":
        K1 = -(D1 @ D1)
        B_st = ((4.0 / 3.0) * B1 - (1.0 / 3.0) * K1) / (h ** 2)
        D2_step = np.zeros((n_w, n_w), dtype=np.float64)
        for i in range(n_w):
            ip2 = (i + 2) % n_w
            s2 = wrap if i >= n_w - 2 else 1.0
            D2_step[i, ip2] += 0.5 * s2
            D2_step[ip2, i] += -0.5 * s2
        D_st = ((4.0 / 3.0) * D1 - (1.0 / 6.0) * D2_step) / h
        return B_st, D_st
    raise ValueError(f"Unknown stencil: {stencil!r}")


def _build_1d_open_ops(n_w: int, stencil: str, h: float = H_PITCH) -> tuple[np.ndarray, np.ndarray]:
    """Open (Dirichlet-clamped bulk-boundary) 1D B_w and skew-symmetric D_w for chiral slab spectrum."""
    B1 = np.zeros((n_w, n_w), dtype=np.float64)
    D1 = np.zeros((n_w, n_w), dtype=np.float64)
    for i in range(n_w):
        B1[i, i] = 2.0
        if i + 1 < n_w:
            B1[i, i + 1] = -1.0
            D1[i, i + 1] = 0.5
        if i - 1 >= 0:
            B1[i, i - 1] = -1.0
            D1[i, i - 1] = -0.5
    if stencil == "hop1":
        return B1 / (h ** 2), D1 / h
    if stencil == "paired":
        B_st = np.zeros((n_w, n_w), dtype=np.float64)
        D_st = np.zeros((n_w, n_w), dtype=np.float64)
        for i in range(n_w):
            B_st[i, i] = 2.5
            if i + 1 < n_w:
                B_st[i, i + 1] = -4.0 / 3.0
                D_st[i, i + 1] = 2.0 / 3.0
            if i - 1 >= 0:
                B_st[i, i - 1] = -4.0 / 3.0
                D_st[i, i - 1] = -2.0 / 3.0
            if i + 2 < n_w:
                B_st[i, i + 2] = 1.0 / 12.0
                D_st[i, i + 2] = -1.0 / 12.0
            if i - 2 >= 0:
                B_st[i, i - 2] = 1.0 / 12.0
                D_st[i, i - 2] = 1.0 / 12.0
        return B_st / (h ** 2), D_st / h
    raise ValueError(f"Unknown stencil: {stencil!r}")


def _build_5d_clifford_gammas() -> list[np.ndarray]:
    """Exact Hermitian 4x4 Euclidean Clifford matrices {Gamma_mu, Gamma_nu} = 2 delta_{mu nu} I_4."""
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    return [
        np.kron(s1, i2),
        np.kron(s2, i2),
        np.kron(s3, s1),
        np.kron(s3, s2),
        np.kron(s3, s3),
    ]


def eval_exact_inhomogeneous_1loop_energy(
    phi_w: np.ndarray,
    params: dict[str, Any],
    m_perp: int,
    stencil: str,
    *,
    periodic_w: bool = True,
    antiperiodic_w: bool = False,
    return_min_eigs: bool = False,
) -> float | tuple[float, float, float]:
    """
    Exact full inhomogeneous 5D 1-loop free energy Gamma_1L[phi(w)] per unit 4D brane
    area (summed over all N_w layers) with ZERO LDA and ZERO gradient expansion!
    Uses exact unitary reduction of the 4x4 transverse Clifford block into 2 identical
    2x2 copies (verified to < 1e-13 against the unreduced 8 N_w x 8 N_w matrix in C1).
    """
    n_w = len(phi_w)
    pts4, wts4 = build_4d_b4_orbits(m_perp, h=H_PITCH)
    b4_p, s4_p = stencil_1d_symbols(pts4, stencil, h=H_PITCH)
    b4 = np.sum(b4_p, axis=1)
    s4_norm = np.sqrt(np.sum(s4_p ** 2, axis=1))

    B_w, D_w = _build_1d_periodic_ops(n_w, stencil, antiperiodic=antiperiodic_w) if periodic_w else _build_1d_open_ops(n_w, stencil)
    ms2_w, _, _ = scalar_gap_derivs(phi_w, params)
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    W3_diag = np.diag(m0 + af * phi_w)
    W1_diag = np.diag(yf * phi_w)

    # Reduced 2x2 spin x 2x2 flavor = 4x4 blocks:
    # H_red(k_perp) = (i |s_perp| sigma_1 + sigma_2 D_w) x I_2 + W_3 x I_2 x tau_3 + W_1 x I_2 x tau_1
    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    tau1 = sig1.copy()
    tau3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)

    # Precompute k_perp-independent pieces of H_red (4 N_w x 4 N_w)
    I_nw = np.eye(n_w, dtype=np.float64)
    term_Dw = np.kron(np.kron(sig2, i2), D_w)
    term_W1 = np.kron(np.kron(i2, tau1), W1_diag)
    kron_s1_i2_I = np.kron(np.kron(sig1, i2), I_nw)
    kron_i2_t3 = np.kron(i2, tau3)
    B_w_sq = B_w @ B_w
    ms2_mat = np.diag(ms2_w)

    total = 0.0
    min_b = float("inf")
    min_f = float("inf")
    for idx in range(len(wts4)):
        w4 = float(wts4[idx])
        bk = float(b4[idx])
        sk = float(s4_norm[idx])

        # Scalar Q_B (N_w x N_w real symmetric)
        B_tot = B_w + bk * I_nw
        Q_B = B_tot + ms2_mat
        eb = sla.eigvalsh(Q_B, check_finite=False)
        lb = _check_positive_finite_spectrum(eb, f"exact_inhom_QB_{idx}")
        if lb < min_b:
            min_b = lb

        # Fermion H_red (4 N_w x 4 N_w complex), Q_F = H_red^dag H_red
        # W_3 = W3_diag + C_W * (B_w + bk I)^2
        W3_tot = W3_diag + C_W * (B_w_sq + 2.0 * bk * B_w + (bk ** 2) * I_nw)
        H_red = (1j * sk) * kron_s1_i2_I + term_Dw + term_W1 + np.kron(kron_i2_t3, W3_tot)
        Q_F = H_red.conj().T @ H_red
        Q_F = 0.5 * (Q_F + Q_F.conj().T)
        ef = sla.eigvalsh(Q_F, check_finite=False)
        lf = _check_positive_finite_spectrum(ef, f"exact_inhom_QF_{idx}")
        if lf < min_f:
            min_f = lf

        # Normalization per 1 Dirac flavor (4 real scalars):
        # +2 sum F(eb) - (1/4) * 2 * sum F(ef) = +2 sum F(eb) - 0.5 sum F(ef)
        total += w4 * (2.0 * float(np.sum(_F_k0(eb))) - 0.5 * float(np.sum(_F_k0(ef))))

    if return_min_eigs:
        return float(total), float(min_b), float(min_f)
    return float(total)


def eval_chiral_dirac_slab_spectrum(
    phi_w: np.ndarray, params: dict[str, Any], stencil: str, *, y_kaplan: float = 0.25
) -> dict[str, Any]:
    """
    Gate W4a: Evaluate exact 4D-zero-momentum (k_perp = 0) real-space Dirac spectra on
    the solved discrete slab profile phi(w) (open bulk-clamped boundaries):
      1. `bulk_multiplet_dirac`: exact massive bulk `n_s = 2 n_f` flavor-doublet operator
         (retaining m_0 = 0.40, alpha_f, y_F = 1.10); tests bulk-multiplet trapping below
         exact 1D Bloch bulk spectral gaps.
      2. `kaplan_topological_chiral_probe`: same-operator single-flavor Kaplan probe
         H_KS = Gamma_w D_w + y_kaplan phi(w) + c_W B_w^2 solved via exact chirality-sector
         SVD of the decoupled real N_w x N_w operator M_+ = W_ks + D_w (eliminating
         degenerate-subspace basis ambiguity completely!). Reports stencil-specific Wilson
         threshold c_W b(pi)^2 and exact 1D Bloch bulk spectral gaps min_k sqrt(s^2 + (y phi + c_W b^2)^2).
      3. `massless_anticommuting_doublet_probe`: exact two-flavor m_0 = 0, y_F = 1.10 probe
         with anticommuting tau_3 Wilson mass c_W B_w^2 and tau_1 Yukawa y_F phi(w)
         (homogeneous spectrum s_w^2 + c_W^2 b_w^4 + y_F^2 phi^2; no Kaplan cancellation).
    """
    n_w = len(phi_w)
    B_w, D_w = _build_1d_open_ops(n_w, stencil)
    B_w_sq = B_w @ B_w
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])

    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    tau1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    tau3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    chi_4 = np.kron(np.kron(sig2, tau1), np.eye(n_w, dtype=np.complex128))
    i_lo = n_w // 4
    i_hi = n_w - i_lo

    # Exact 1D Brillouin-zone grid for true bulk spectral gaps (not only k_w = 0!)
    k_bz = np.linspace(-math.pi, math.pi, 513, dtype=np.float64)
    b_bz, s_bz = stencil_1d_symbols(k_bz, stencil, h=H_PITCH)
    b_pi = float(stencil_1d_symbols(np.array([math.pi]), stencil, h=H_PITCH)[0][0])
    w_pi_thresh = float(C_W * (b_pi ** 2))

    def _doublet_bulk_gap(phi_val: float, m0_eff: float, af_eff: float) -> float:
        disp = (s_bz ** 2) + ((m0_eff + af_eff * phi_val + C_W * (b_bz ** 2)) ** 2) + ((yf * phi_val) ** 2)
        return float(math.sqrt(max(float(np.min(disp)), 0.0)))

    def _kaplan_bulk_gap(phi_val: float, y_k: float) -> float:
        disp = (s_bz ** 2) + ((y_k * phi_val + C_W * (b_bz ** 2)) ** 2)
        return float(math.sqrt(max(float(np.min(disp)), 0.0)))

    def _diag_doublet(m0_eff: float, af_eff: float) -> dict[str, Any]:
        W3 = np.diag(m0_eff + af_eff * phi_w) + C_W * B_w_sq
        W1 = np.diag(yf * phi_w)
        H0 = np.kron(np.kron(sig2, i2), D_w) + np.kron(np.kron(i2, tau3), W3) + np.kron(np.kron(i2, tau1), W1)
        Q0 = H0.conj().T @ H0
        Q0 = 0.5 * (Q0 + Q0.conj().T)
        ev, U = sla.eigh(Q0, check_finite=False)
        lmin = float(ev[0])
        if not bool(np.all(np.isfinite(ev))) or lmin < -1e-12:
            raise ValueError(f"Invalid Dirac Q0 spectrum: min={lmin}")
        svals = np.sqrt(np.maximum(ev[:6], 0.0))
        v0 = U[:, 0]
        dens0 = np.sum(np.abs(v0.reshape(4, n_w)) ** 2, axis=0)
        dens0 = dens0 / float(np.sum(dens0))
        slab_frac = float(np.sum(dens0[i_lo:i_hi]))
        edge_dens = float(np.max(np.concatenate([dens0[:4], dens0[-4:]])))
        peak_layer = int(np.argmax(dens0))
        chi_0 = float(np.real(v0.conj().T @ (chi_4 @ v0)))
        bulk_gap_L = _doublet_bulk_gap(float(phi_w[0]), m0_eff, af_eff)
        bulk_gap_R = _doublet_bulk_gap(float(phi_w[-1]), m0_eff, af_eff)
        bulk_gap_min = min(bulk_gap_L, bulk_gap_R)
        return {
            "lowest_6_singular_values": [float(x) for x in svals],
            "E0": float(svals[0]),
            "E2_third_singular_value": float(svals[2]),
            "bulk_gap_L": float(bulk_gap_L),
            "bulk_gap_R": float(bulk_gap_R),
            "E0_over_bulk_gap": float(svals[0] / bulk_gap_min) if bulk_gap_min > 1e-12 else None,
            "slab_core_prob_fraction": slab_frac,
            "max_edge_density": edge_dens,
            "peak_layer_index": peak_layer,
            "chirality_expectation": chi_0,
            "localized_bound_mode": bool(slab_frac > 0.90 and edge_dens < 1e-4 and svals[0] < 0.5 * bulk_gap_min),
        }

    def _diag_kaplan_svd(y_k: float) -> dict[str, Any]:
        # Direct chirality-sector SVD of real N_w x N_w M_+ = W_ks + D_w (M_- = M_+^T):
        #   - Right singular vectors V (rows of Vt) have EXACT chirality chi = +1
        #   - Left  singular vectors U (cols of U)  have EXACT chirality chi = -1
        W_ks = np.diag(y_k * phi_w) + C_W * B_w_sq
        M_plus = W_ks + D_w
        U_m, s_desc, Vt_p = sla.svd(M_plus, full_matrices=True, check_finite=False)
        if not bool(np.all(np.isfinite(s_desc))):
            raise ValueError("Non-finite singular value in Kaplan SVD")
        s_asc = s_desc[::-1]
        # Lowest chi = +1 mode (right singular vector) and lowest chi = -1 mode (left singular vector)
        vp = Vt_p[-1, :]
        vm = U_m[:, -1]
        dp = (vp ** 2) / float(np.sum(vp ** 2))
        dm = (vm ** 2) / float(np.sum(vm ** 2))
        sf_p = float(np.sum(dp[i_lo:i_hi]))
        ed_p = float(np.max(np.concatenate([dp[:4], dp[-4:]])))
        pk_p = int(np.argmax(dp))
        sf_m = float(np.sum(dm[i_lo:i_hi]))
        ed_m = float(np.max(np.concatenate([dm[:4], dm[-4:]])))
        pk_m = int(np.argmax(dm))
        e0_val = float(s_asc[0])

        # Count open-boundary edge zero modes across both chirality sectors
        n_edge_zero = 0
        for idx_rev in range(min(3, n_w)):
            s_cur = float(s_asc[idx_rev])
            if s_cur >= 1e-3:
                break
            vp_k = Vt_p[-(idx_rev + 1), :]
            vm_k = U_m[:, -(idx_rev + 1)]
            dp_k = (vp_k ** 2) / float(np.sum(vp_k ** 2))
            dm_k = (vm_k ** 2) / float(np.sum(vm_k ** 2))
            if float(np.max(np.concatenate([dp_k[:4], dp_k[-4:]]))) > 0.05:
                n_edge_zero += 1
            if float(np.max(np.concatenate([dm_k[:4], dm_k[-4:]]))) > 0.05:
                n_edge_zero += 1

        # Select interior sector canonically: prefer chi=+1 unless chi=-1 is strictly more interior (reversed kink)
        if ed_p < 0.05 or ed_p <= ed_m:
            sf_sel, ed_sel, pk_sel, chi_sel = sf_p, ed_p, pk_p, 1.0
        else:
            sf_sel, ed_sel, pk_sel, chi_sel = sf_m, ed_m, pk_m, -1.0

        bulk_gap_L = _kaplan_bulk_gap(float(phi_w[0]), y_k)
        bulk_gap_R = _kaplan_bulk_gap(float(phi_w[-1]), y_k)
        bulk_gap_min = min(bulk_gap_L, bulk_gap_R)
        return {
            "y_kaplan": float(y_k),
            "kaplan_wilson_threshold_cW_bpi2": w_pi_thresh,
            "lowest_6_sector_singular_values": [float(x) for x in s_asc[:6]],
            "n_open_edge_zero_modes": int(n_edge_zero),
            "E0": e0_val,
            "bulk_gap_L": float(bulk_gap_L),
            "bulk_gap_R": float(bulk_gap_R),
            "E0_over_bulk_gap": float(e0_val / bulk_gap_min) if bulk_gap_min > 1e-12 else None,
            "slab_core_prob_fraction": sf_sel,
            "max_edge_density": ed_sel,
            "peak_layer_index": pk_sel,
            "chirality_expectation": chi_sel,
            "plus_sector_slab_prob": sf_p,
            "plus_sector_max_edge_density": ed_p,
            "minus_sector_slab_prob": sf_m,
            "minus_sector_max_edge_density": ed_m,
            "localized_bound_mode": bool(sf_sel > 0.90 and ed_sel < 1e-4 and e0_val < 0.5 * bulk_gap_min),
        }

    return {
        "n_w": n_w,
        "bulk_multiplet_dirac": _diag_doublet(m0, af),
        "kaplan_topological_chiral_probe": _diag_kaplan_svd(y_kaplan),
        "massless_anticommuting_doublet_probe": _diag_doublet(0.0, 0.0),
    }


def eval_homogeneous_em_stiffness(
    phi0: float,
    params: dict[str, Any],
    stencil: str,
    m_grid: int = M_EM_GRID,
    *,
    mode: str = "transverse",
) -> dict[str, Any]:
    """
    Gate W4b & Control C3: Exact 5D 1-loop U(1) electromagnetic stiffness Z_EM(phi0)
    directly from finite-field Peierls-coupled 5D lattice operators (via Richardson
    extrapolation of finite-field 1D-Bloch-mixed-space trace along probe axis x_1!):
      - mode == 'transverse'        : A_0(x_1) = (f/q) sin(q x_1)  (physical B_{01} = f cos(q x_1))
      - mode == 'pure_gauge'        : A_1(x_1) = (f/q) sin(q x_1)  (exact F_{mu nu} = 0 null!)
      - mode == 'broken_diamagnetic': Same pure-gauge A_1(x_1) with linearized non-unitary
                                      links (1 + i phi_link) dropping the O(A^2) diamagnetic
                                      seagull contact (MUST-FAIL Ward-identity violation!)
    Uses exact 3D B_3 symmetry reduction on spectator axes (x_2, x_3, w) x exact M_EM on x_0
    x exact M_EM x M_EM real-space Peierls chain along x_1 (zero perturbation-formula shortcuts!).
    """
    if m_grid % 2 != 0 or m_grid < 4:
        raise ValueError(f"m_grid must be even >= 4 for half-period k_0 reflection symmetry, got {m_grid}")
    if stencil == "paired" and m_grid < 6:
        raise ValueError(f"paired stencil requires even m_grid >= 6 to avoid 2-hop overlap, got {m_grid}")
    q = 2.0 * math.pi / float(m_grid)
    # 3D spectator orbits on (x_2, x_3, w) (antiperiodic, m_grid^3 -> tiny orbit count!)
    half = m_grid // 2
    ks_1d = (2.0 * np.arange(half, dtype=np.float64) + 1.0) * math.pi / float(m_grid)
    pts3: list[tuple[float, float, float]] = []
    wts3: list[float] = []
    for i0 in range(half):
        for i1 in range(i0, half):
            for i2 in range(i1, half):
                cnt: dict[int, int] = {}
                for v in (i0, i1, i2):
                    cnt[v] = cnt.get(v, 0) + 1
                perm = 6
                for c in cnt.values():
                    perm //= factorial(c)
                pts3.append((float(ks_1d[i0]), float(ks_1d[i1]), float(ks_1d[i2])))
                wts3.append(float(perm * 8))
    pts3_arr = np.asarray(pts3, dtype=np.float64)
    wts3_arr = np.asarray(wts3, dtype=np.float64) / float(m_grid ** 3)
    b3_p, s3_p = stencil_1d_symbols(pts3_arr, stencil, h=1.0)
    b3 = np.sum(b3_p, axis=1)
    s3sq = np.sum(s3_p ** 2, axis=1)

    # Axis 0 positive half-BZ momenta (exact k_0 -> -k_0 + half-period x_1 shift symmetry -> 2x exact reduction)
    k0_arr = ks_1d.copy()
    w0 = 2.0 / float(m_grid)

    ms2_arr, _, _ = scalar_gap_derivs(np.array([phi0], dtype=np.float64), params)
    ms2 = float(ms2_arr[0])
    m0 = float(params["m0"])
    af = float(params["alpha_f"])
    yf = float(params["y_f"])
    W3_0 = m0 + af * phi0
    W1_sq = (yf * phi0) ** 2

    # Antiperiodic 1D chain along x_1 of length m_grid
    x1 = np.arange(m_grid, dtype=np.float64)
    # Exact link phase integrals along x_1 for pure-gauge A_1(x_1) = (f/q) sin(q x_1)
    # Link (n -> n+1): int_n^{n+1} (f/q) sin(q x) dx = (f/q^2) (cos(q n) - cos(q(n+1)))
    phi_link_exact = (np.cos(q * x1) - np.cos(q * (x1 + 1.0))) / (q ** 2)
    # Transverse site shift along x_0: A_0(x_1) = (f/q) sin(q x_1)
    a0_site = np.sin(q * x1) / q

    # Antiperiodic twist factor on wrap link (m_grid-1 -> 0)
    wrap_sign = np.ones(m_grid, dtype=np.float64)
    wrap_sign[-1] = -1.0

    # Exact isospectral 4m -> 2m reduction (verified to < 1e-12 vs unreduced 4m x 4m in C1):
    # Since W1_0 is spatially uniform and s_rest sigma_3 anticommutes with (i s_0 sigma_1 + sigma_2 D_1)
    # while commuting with W_3(x_1), Q_F splits into two isospectral 2m x 2m blocks (H_+^dag H_+ and H_+ H_+^dag)
    # shifted by scalar (s_rest^2 + W1_0^2) I_{2m}!
    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    I_m = np.eye(m_grid, dtype=np.complex128)

    def _build_x1_ops(f_val: float) -> tuple[np.ndarray, np.ndarray]:
        if mode == "transverse":
            U1 = wrap_sign.astype(np.complex128)
        elif mode == "pure_gauge":
            U1 = wrap_sign * np.exp(1j * f_val * phi_link_exact)
        elif mode == "broken_diamagnetic":
            # Linearized non-unitary Peierls link (1 + i phi) drops the O(A^2) diamagnetic seagull
            U1 = wrap_sign * (1.0 + 1j * f_val * phi_link_exact)
        else:
            raise ValueError(f"Unknown EM mode: {mode!r}")
        B1 = 2.0 * np.eye(m_grid, dtype=np.complex128)
        D1 = np.zeros((m_grid, m_grid), dtype=np.complex128)
        for n in range(m_grid):
            np1 = (n + 1) % m_grid
            B1[n, np1] = -U1[n]
            B1[np1, n] = -np.conj(U1[n])
            D1[n, np1] = 0.5 * U1[n]
            D1[np1, n] = -0.5 * np.conj(U1[n])
        if stencil == "hop1":
            return B1, D1
        if stencil == "paired":
            # Exact gauge-covariant 2-hop paired stencil along x_1: U_{n->n+2} = U1[n]*U1[n+1]
            # Zero-field symbol: b*(k) = 2.5 - (8/3) cos(k) + (1/6) cos(2k), s*(k) = (4/3) sin(k) - (1/6) sin(2k)
            U2 = np.array([U1[n] * U1[(n + 1) % m_grid] for n in range(m_grid)], dtype=np.complex128)
            B_st = (4.0 / 3.0) * B1
            D_st = (4.0 / 3.0) * D1
            B_st[np.arange(m_grid), np.arange(m_grid)] = 2.5
            for n in range(m_grid):
                np2 = (n + 2) % m_grid
                B_st[n, np2] += (1.0 / 12.0) * U2[n]
                B_st[np2, n] += (1.0 / 12.0) * np.conj(U2[n])
                D_st[n, np2] -= (1.0 / 12.0) * U2[n]
                D_st[np2, n] += (1.0 / 12.0) * np.conj(U2[n])
            return B_st, D_st
        raise ValueError(f"Unknown stencil: {stencil!r}")

    def _trace_at_f(f_val: float) -> tuple[float, float, float]:
        B1, D1 = _build_x1_ops(f_val)
        gam_b = 0.0
        gam_f = 0.0
        min_lam = float("inf")
        kron_s2_D1 = np.kron(sig2, D1)
        for k0 in k0_arr:
            k0_eff = np.full(m_grid, float(k0), dtype=np.float64)
            if mode == "transverse":
                k0_eff = k0_eff - f_val * a0_site
            b0_diag, s0_diag = stencil_1d_symbols(k0_eff, stencil, h=1.0)
            B01 = B1 + np.diag(b0_diag.astype(np.complex128))
            B01_herm = 0.5 * (B01 + B01.conj().T)
            eb0 = sla.eigvalsh(B01_herm, check_finite=False)
            B01_sq = B01 @ B01
            A01 = np.kron(sig1, np.diag((1j * s0_diag).astype(np.complex128))) + kron_s2_D1
            for idx3 in range(len(wts3_arr)):
                wt = w0 * float(wts3_arr[idx3]) / float(m_grid)
                b3v = float(b3[idx3])
                s3v2 = float(s3sq[idx3])
                eb = eb0 + (b3v + ms2)
                lb = _check_positive_finite_spectrum(eb, "em_QB")
                if lb < min_lam:
                    min_lam = lb
                gam_b += wt * (2.0 * float(np.sum(_F_k0(eb))))

                W3_mat = (W3_0 + C_W * (b3v ** 2)) * I_m + C_W * (B01_sq + 2.0 * b3v * B01)
                H_plus = A01 + np.kron(i2, W3_mat)
                Q_plus = H_plus.conj().T @ H_plus
                Q_plus = 0.5 * (Q_plus + Q_plus.conj().T)
                ef = sla.eigvalsh(Q_plus, check_finite=False) + (s3v2 + W1_sq)
                lf = _check_positive_finite_spectrum(ef, "em_QF")
                if lf < min_lam:
                    min_lam = lf
                # Two isospectral flavor copies (tau_3 = +-1): -0.5 * 2 = -1.0
                gam_f += wt * (-1.0 * float(np.sum(_F_k0(ef))))
        return float(gam_b), float(gam_f), float(min_lam)

    # Richardson extrapolation of d^2 Gamma / df^2 at f = 0 (steps h1=0.04, h2=0.02; Z = 2 * d^2 Gamma / df^2)
    # Wait: for A_0 = (f/q) sin(q x_1), B_{01} = f cos(q x_1), so <B_{01}^2> = f^2 / 2,
    # and Gamma(f) = Gamma(0) + (1/4) Z_EM f^2 + O(f^4) -> Z_EM = 2 * d^2 Gamma / df^2!
    h1, h2 = 0.04, 0.02
    gb0, gf0, lm0 = _trace_at_f(0.0)
    gbp1, gfp1, lmp1 = _trace_at_f(h1)
    gbm1, gfm1, lmm1 = _trace_at_f(-h1)
    gbp2, gfp2, lmp2 = _trace_at_f(h2)
    gbm2, gfm2, lmm2 = _trace_at_f(-h2)
    min_lam_all = _safe_min([lm0, lmp1, lmm1, lmp2, lmm2], "em_min_lam")

    def _rich(g0: float, gp1: float, gm1: float, gp2: float, gm2: float) -> tuple[float, float, float]:
        s1 = 2.0 * (gp1 + gm1 - 2.0 * g0) / (h1 ** 2)
        s2 = 2.0 * (gp2 + gm2 - 2.0 * g0) / (h2 ** 2)
        z_r = (4.0 * s2 - s1) / 3.0
        even = _safe_max([abs(gp1 - gm1), abs(gp2 - gm2)], "em_even")
        return float(z_r), float(abs(s2 - s1)), float(even)

    z_b, step_b, even_b = _rich(gb0, gbp1, gbm1, gbp2, gbm2)
    z_f, step_f, even_f = _rich(gf0, gfp1, gfm1, gfp2, gfm2)
    return {
        "phi0": float(phi0),
        "mode": mode,
        "stencil": stencil,
        "m_grid": m_grid,
        "Z_EM_bos": z_b,
        "Z_EM_ferm": z_f,
        "Z_EM_tot": z_b + z_f,
        "step_diff_bos": step_b,
        "step_diff_ferm": step_f,
        "evenness_err": _safe_max([even_b, even_f], "em_even_all"),
        "min_lambda": min_lam_all,
    }


# ---------------------------------------------------------------------------
# Section 5: Discrete 1D Half-Wall, Manton Tail Prediction, & Coupled Slab Solver
# ---------------------------------------------------------------------------

def _build_1d_dirichlet_k_matrix(n_w: int, c2: float, c4: float) -> tuple[np.ndarray, np.ndarray]:
    """Build exact n_w x n_w energy matrix K_full = c2 D1^T D1 + c4 D2^T D2 and L1 = D1^T D1."""
    D1 = np.zeros((n_w - 1, n_w), dtype=np.float64)
    for i in range(n_w - 1):
        D1[i, i] = -1.0
        D1[i, i + 1] = 1.0
    D2 = np.zeros((n_w - 2, n_w), dtype=np.float64)
    for i in range(n_w - 2):
        D2[i, i] = 1.0
        D2[i, i + 1] = -2.0
        D2[i, i + 2] = 1.0
    L1 = D1.T @ D1
    K_full = c2 * L1 + c4 * (D2.T @ D2)
    return K_full, L1


def solve_discrete_1d_profile(
    n_w: int,
    c2: float,
    c4: float,
    phi_left: float,
    phi_right: float,
    phi_init: np.ndarray,
    params: dict[str, Any],
    mesh5: dict[str, Any],
    v_ref: float,
    *,
    v_tilt_linear: float = 0.0,
) -> dict[str, Any]:
    """
    Regularized damped Newton-Raphson solver for the exact discrete 1D Euler-Lagrange
    equations of E[phi] = (1/2) phi^T K_full phi + sum_w (V_1L(phi_w) - v_ref).
    Boundary layers (2 on each side) are clamped to (phi_left, phi_right).
    """
    K_full, L1_full = _build_1d_dirichlet_k_matrix(n_w, c2, c4)
    K_ii = K_full[2:-2, 2:-2]
    L1_ii = L1_full[2:-2, 2:-2]
    bc_L = np.array([phi_left, phi_left], dtype=np.float64)
    bc_R = np.array([phi_right, phi_right], dtype=np.float64)
    b_bc = K_full[2:-2, :2] @ bc_L + K_full[2:-2, -2:] @ bc_R
    x = np.asarray(phi_init[2:-2], dtype=np.float64).copy()
    n_int = len(x)
    w_lin = np.arange(n_int, dtype=np.float64) - 0.5 * (n_int - 1)

    def _eval(xv: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        ph = np.concatenate((bc_L, xv, bc_R))
        vs, dvs, d2vs = eval_V_1L_vec(xv, params, mesh5)
        E = 0.5 * float(ph @ (K_full @ ph)) + float(np.sum(vs - v_ref + v_tilt_linear * w_lin * xv))
        g = K_ii @ xv + b_bc + dvs + v_tilt_linear * w_lin
        H = K_ii + np.diag(d2vs)
        return E, g, H

    converged = False
    iters = 0
    for it in range(120):
        iters = it + 1
        E, g, H = _eval(x)
        gn = float(np.max(np.abs(g)))
        if gn < 1e-12:
            converged = True
            break
        ev, U = sla.eigh(H, check_finite=False)
        lam_min = float(ev[0])
        shift = max(0.0, -lam_min + 1e-4)
        denom = ev + shift
        # Guard against near-zero translation mode blowing up step size
        denom = np.where(np.abs(denom) < 1e-5, np.sign(denom + 1e-15) * 1e-5, denom)
        step = -(U @ ((U.T @ g) / denom))
        step_norm = float(np.max(np.abs(step)))
        if step_norm > 0.5:
            step = step * (0.5 / step_norm)
        alpha = 1.0
        accepted = False
        for _ in range(25):
            xn = x + alpha * step
            try:
                En, _, _ = _eval(xn)
            except ValueError:
                alpha *= 0.5
                continue
            if math.isfinite(En) and En <= E + 1e-13:
                x = xn
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            # Tiny gradient step fallback
            x = x - 1e-3 * g / max(float(np.max(np.abs(g))), 1e-12)

    E, g, H = _eval(x)
    gn = float(np.max(np.abs(g)))
    if gn < 1e-10:
        converged = True
    phi = np.concatenate((bc_L, x, bc_R))
    return {
        "phi": phi,
        "E": float(E),
        "max_grad": gn,
        "converged": bool(converged),
        "iters": iters,
        "H_0": H,
        "L1_ii": L1_ii,
    }


def _find_crossing(phi: np.ndarray, target: float, from_right: bool = False) -> float | None:
    n = len(phi)
    indices = range(n - 2, -1, -1) if from_right else range(n - 1)
    for i in indices:
        a_v = float(phi[i]) - target
        b_v = float(phi[i + 1]) - target
        if a_v == 0.0:
            return float(i)
        if a_v * b_v <= 0.0 and b_v != a_v:
            return float(i) - a_v / (b_v - a_v)
    return None


def analyze_isolated_half_walls_and_manton(
    params: dict[str, Any],
    mesh5: dict[str, Any],
    phi_L: float,
    phi_M: float,
    phi_R: float,
    v_bulk: float,
    v_mid: float,
    kappa_disc: float,
    n_w: int = N_W_SLAB,
) -> dict[str, Any]:
    """
    Solve the isolated Left half-wall (phi_L -> phi_M) and Right half-wall (phi_M -> phi_R)
    at zero middle-phase excess (subtracting ONLY the homogeneous bulk-vs-mid offset on a
    half-wall by shifting V -> V_deg so V(phi_L)=V(phi_M)=V(phi_R) ONLY to extract the
    pure isolated tail amplitudes A_L, A_R? NO — even cleaner and 100% honest:
    Measure A_L, A_R directly on a flat-topped trial half-wall solved with V_1L shifted by
    a smooth step or directly from the isolated kink at the exact degenerate point `c_sat_deg`
    where V(phi_L) = V(phi_M) = V(phi_R), AND check directly against finite-D constrained
    discrete slab energy E(D) for D in {6, 8, 10, 12, 14, 16}!).
    Wait: for exact Manton prediction at the actual model parameters (where dV_mid = V(M) - V(L) > 0),
    solve the isolated half-wall on the ACTUAL V_1L(phi) with a single-site pinning constraint at w_pin
    (or measure the exact exponential tail decay in the middle plateau of a wide D=16 constrained slab!).
    Even better: solve constrained slabs at D_pin = 16 (and D_pin = 18) where the two half-walls
    are separated by e^{-16 kappa} ~ 5e-5, extract the EXACT left/right tail amplitudes (A_L, A_R)
    and check their stability between D_pin = 16 and D_pin = 18, THEN predict F_Manton(D) across
    ALL D in {6, 8, 10, 12, 14} and compare against direct finite-difference force F_disc(D)!
    """
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    K_full, _ = _build_1d_dirichlet_k_matrix(n_w, c2, c4)
    K_ii = K_full[2:-2, 2:-2]
    bc_L = np.array([phi_L, phi_L], dtype=np.float64)
    bc_R = np.array([phi_R, phi_R], dtype=np.float64)
    b_bc = K_full[2:-2, :2] @ bc_L + K_full[2:-2, -2:] @ bc_R
    n_int = n_w - 4
    w_int = np.arange(n_int, dtype=np.float64)

    def _solve_constrained_width(D_target: float, pL_val: float, pR_val: float) -> dict[str, Any]:
        """Minimize E[phi] subject to smooth soft-pinning of wall crossings at w_c +- D_target/2."""
        wc = 0.5 * (n_int - 1)
        idx_L = int(round(wc - 0.5 * D_target))
        idx_R = int(round(wc + 0.5 * D_target))
        tgt_L = 0.5 * (pL_val + phi_M)
        tgt_R = 0.5 * (pR_val + phi_M)
        # Hard-clamp the two crossing sites (exact Lagrange constraint on discrete lattice!)
        free_mask = np.ones(n_int, dtype=bool)
        free_mask[idx_L] = False
        free_mask[idx_R] = False
        free_idx = np.where(free_mask)[0]

        w_full = np.arange(n_w, dtype=np.float64) - 0.5 * (n_w - 1)
        phi0 = (
            phi_M
            + 0.5 * (pL_val - phi_M) * (1.0 - np.tanh((w_full + 0.5 * D_target) / 1.5))
            + 0.5 * (pR_val - phi_M) * (1.0 + np.tanh((w_full - 0.5 * D_target) / 1.5))
        )
        x_full = phi0[2:-2].copy()
        x_full[idx_L] = tgt_L
        x_full[idx_R] = tgt_R
        bc_L_use = np.array([pL_val, pL_val], dtype=np.float64)
        bc_R_use = np.array([pR_val, pR_val], dtype=np.float64)
        b_bc_use = K_full[2:-2, :2] @ bc_L_use + K_full[2:-2, -2:] @ bc_R_use

        def _eval_free(xf: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
            xa = x_full.copy()
            xa[free_idx] = xf
            ph = np.concatenate((bc_L_use, xa, bc_R_use))
            vs, dvs, d2vs = eval_V_1L_vec(xa, params, mesh5)
            E = 0.5 * float(ph @ (K_full @ ph)) + float(np.sum(vs - v_bulk))
            g_all = K_ii @ xa + b_bc_use + dvs
            H_all = K_ii + np.diag(d2vs)
            return E, g_all[free_idx], H_all[np.ix_(free_idx, free_idx)], xa

        xf = x_full[free_idx].copy()
        for _ in range(80):
            E, gf, Hf, xa = _eval_free(xf)
            if float(np.max(np.abs(gf))) < 1e-12:
                break
            ev, U = sla.eigh(Hf, check_finite=False)
            shift = max(0.0, -float(ev[0]) + 1e-4)
            step = -(U @ ((U.T @ gf) / (ev + shift)))
            sn = float(np.max(np.abs(step)))
            if sn > 0.5:
                step *= 0.5 / sn
            alpha = 1.0
            for _ in range(20):
                xn = xf + alpha * step
                try:
                    En, _, _, _ = _eval_free(xn)
                except ValueError:
                    alpha *= 0.5
                    continue
                if math.isfinite(En) and En <= E + 1e-13:
                    xf = xn
                    break
                alpha *= 0.5
        E, gf, _, xa = _eval_free(xf)
        ph = np.concatenate((bc_L_use, xa, bc_R_use))
        return {
            "D_int": int(idx_R - idx_L),
            "idx_L": idx_L + 2,
            "idx_R": idx_R + 2,
            "E": float(E),
            "max_free_grad": float(np.max(np.abs(gf))),
            "phi": ph,
        }

    # Extract isolated linear tail amplitudes A_L, A_R from widely separated walls (D = 22 & 24, off = 7 sites)
    sol_22 = _solve_constrained_width(22.0, phi_L, phi_R)
    sol_24 = _solve_constrained_width(24.0, phi_L, phi_R)

    def _extract_tails(sol: dict[str, Any]) -> tuple[float, float]:
        ph = sol["phi"]
        iL = sol["idx_L"]
        iR = sol["idx_R"]
        off = 7
        aL = (float(ph[iL + off]) - phi_M) * math.exp(kappa_disc * off)
        aR = (float(ph[iR - off]) - phi_M) * math.exp(kappa_disc * off)
        return float(aL), float(aR)

    aL_22, aR_22 = _extract_tails(sol_22)
    aL_24, aR_24 = _extract_tails(sol_24)
    aL = aL_24
    aR = aR_24

    # Scan D in {6, 8, 10, 12, 14, 16} and compare direct discrete force vs exact discrete Manton prediction!
    d_grid = (6, 8, 10, 12, 14, 16)
    e_by_d: dict[int, float] = {}
    sols_by_d: dict[int, dict[str, Any]] = {}
    free_grads: list[float] = [float(sol_22["max_free_grad"]), float(sol_24["max_free_grad"])]
    for dv in d_grid:
        s_d = _solve_constrained_width(float(dv), phi_L, phi_R)
        e_by_d[s_d["D_int"]] = s_d["E"]
        sols_by_d[s_d["D_int"]] = s_d
        free_grads.append(float(s_d["max_free_grad"]))
    max_constr_grad = _safe_max(free_grads, "manton_max_free_grad")

    # Exact discrete Manton overlap force (c4 == 0, nearest-neighbor neutral bare action):
    #   E_int(D) = -2 c2 sinh(kappa) A_L A_R e^{-kappa D}
    #   Total net force F_net_pred(D) = F_overlap(D) - dV_mid  (where dV_mid = v_mid - v_bulk > 0 is inward load!)
    dV_mid = float(v_mid - v_bulk)
    d_eval = (8, 10, 12, 14)
    force_rows: list[dict[str, Any]] = []
    for dv in d_eval:
        f_disc = -(e_by_d[dv + 2] - e_by_d[dv - 2]) / 4.0
        # Discrete finite-difference of exact Manton energy: -[E_int(D+2) - E_int(D-2)] / 4
        e_int_p = -2.0 * c2 * math.sinh(kappa_disc) * aL * aR * math.exp(-kappa_disc * (dv + 2))
        e_int_m = -2.0 * c2 * math.sinh(kappa_disc) * aL * aR * math.exp(-kappa_disc * (dv - 2))
        f_overlap_disc_pred = -(e_int_p - e_int_m) / 4.0
        f_net_pred = f_overlap_disc_pred - dV_mid
        f_overlap_cont = -2.0 * c2 * (kappa_disc ** 2) * aL * aR * math.exp(-kappa_disc * dv)
        force_rows.append(
            {
                "D": dv,
                "E_D": float(e_by_d[dv]),
                "F_disc_measured": float(f_disc),
                "F_overlap_pred_disc": float(f_overlap_disc_pred),
                "F_net_pred_disc": float(f_net_pred),
                "F_overlap_pred_cont_form": float(f_overlap_cont),
                "sign_match": bool((f_disc > 0.0) == (f_net_pred > 0.0)),
            }
        )

    # Predicted asymptotic equilibrium D*_Manton where F_overlap(D*) == dV_mid (reported from both D=22 and D=24):
    pref24 = -2.0 * c2 * kappa_disc * math.sinh(kappa_disc) * aL_24 * aR_24
    pref22 = -2.0 * c2 * kappa_disc * math.sinh(kappa_disc) * aL_22 * aR_22
    d_star_pred = math.log(pref24 / dV_mid) / kappa_disc if (pref24 > 0.0 and dV_mid > 0.0) else None
    d_star_pred_22 = math.log(pref22 / dV_mid) / kappa_disc if (pref22 > 0.0 and dV_mid > 0.0) else None
    row_short = force_rows[0]
    row_long = force_rows[-1]
    asymp_signs_ok = bool(row_short["sign_match"] and row_long["sign_match"])
    return {
        "A_L_at_D22": aL_22,
        "A_R_at_D22": aR_22,
        "A_L_at_D24": aL_24,
        "A_R_at_D24": aR_24,
        "A_L_times_A_R": float(aL * aR),
        "opposite_sign_tails": bool(aL * aR < 0.0),
        "inward_load_dV_mid": dV_mid,
        "max_constrained_free_grad": max_constr_grad,
        "D_star_manton_pred_from_D22": float(d_star_pred_22) if d_star_pred_22 is not None else None,
        "D_star_manton_pred": float(d_star_pred) if d_star_pred is not None else None,
        "E_by_D": {str(k): float(v) for k, v in sorted(e_by_d.items())},
        "force_comparison": force_rows,
        "asymptotic_force_signs_matched": asymp_signs_ok,
        "constrained_profiles": {str(k): sols_by_d[k]["phi"] for k in (6, 8, 10, 12, 14)},
    }


def analyze_coupled_slab_dynamics_and_breathing(
    slab_sol: dict[str, Any],
    c2: float,
    c4: float,
    phi_L: float,
    phi_M: float,
    phi_R: float,
) -> dict[str, Any]:
    """
    Gate W3b: Measure slab width D*, 1D fluctuation modes (translation & breathing),
    isotropic 5D transverse k_par stability, and the Section 139 parallel-load
    (`together` vs `opposite`) breathing compliance split!
    """
    phi = slab_sol["phi"]
    H0 = slab_sol["H_0"]
    L1_ii = slab_sol["L1_ii"]
    n_int = H0.shape[0]
    n_w = len(phi)
    I_n = np.eye(n_int, dtype=np.float64)

    wL = _find_crossing(phi, 0.5 * (phi_L + phi_M), from_right=False)
    wR = _find_crossing(phi, 0.5 * (phi_R + phi_M), from_right=True)
    D_star = float(wR - wL) if (wL is not None and wR is not None) else 0.0
    min_dist_M = float(np.min(np.abs(phi - phi_M)))

    ev0, U0 = sla.eigh(H0, check_finite=False)
    if not bool(np.all(np.isfinite(ev0))):
        raise ValueError("Non-finite Hessian eigenvalue in slab dynamics")

    # Isotropic transverse k_par dispersion:
    # B_5D = L_w + k_par^2 -> c2(L_w + k_par^2) + c4(L_w + k_par^2)^2 + diag(V'')
    # = H0 + k_par^2 (c2 I + 2 c4 L_w) + c4 k_par^4 I
    kp_grid = (0.0, 0.005, 0.02, 0.05, 0.10, 0.30, 0.50, 0.80)
    min_eigs_kp: dict[str, float] = {}
    for kp in kp_grid:
        H_kp = H0 + (kp ** 2) * (c2 * I_n + 2.0 * c4 * L1_ii) + c4 * (kp ** 4) * I_n
        ev_k = sla.eigvalsh(H_kp, check_finite=False)
        min_eigs_kp[f"{kp:.3f}"] = float(ev_k[0])
    # Transverse k_par checks (Codex R1 M3: separate strict positive-definiteness from monotone non-softening!):
    transverse_positive_definite = bool(all(min_eigs_kp[f"{kp:.3f}"] > 0.0 for kp in kp_grid))
    transverse_monotone_non_softening = bool(
        all(min_eigs_kp[f"{kp:.3f}"] >= min_eigs_kp["0.000"] - 1e-9 for kp in kp_grid[1:])
        and min_eigs_kp["0.050"] > 0.0
        and min_eigs_kp["0.300"] > 0.0
    )

    # Parallel-load (`together` vs `opposite`) compliance & translation-projected breathing response (Codex R1 H5):
    dphi = 0.5 * (phi[3:-1] - phi[1:-3])
    wc_int = 0.5 * (wL + wR) - 2.0 if (wL is not None and wR is not None) else 0.5 * (n_int - 1)
    idx_int = np.arange(n_int, dtype=np.float64)
    sign_lr = np.tanh((idx_int - wc_int) / 0.5)
    f_tog = dphi.copy()
    f_opp = sign_lr * dphi
    n_tog = float(np.linalg.norm(f_tog))
    n_opp = float(np.linalg.norm(f_opp))

    breathing_split: dict[str, Any] = {"defined": False}
    if n_tog > 1e-6 and n_opp > 1e-6 and float(ev0[0]) > 1e-12 and D_star > 1.5:
        f_tog /= n_tog
        f_opp /= n_opp
        # Project f_opp orthogonal to soft translation/pinning mode U0[:, 0] to isolate genuine breathing!
        u0_vec = U0[:, 0]
        proj0_opp = float(u0_vec @ f_opp)
        f_opp_proj = f_opp - proj0_opp * u0_vec
        n_opp_proj = float(np.linalg.norm(f_opp_proj))
        if n_opp_proj > 1e-9:
            f_opp_proj /= n_opp_proj

        w_tog_m0 = float((u0_vec @ f_tog) ** 2)
        w_opp_m0 = float(proj0_opp ** 2)
        w_opp_m1 = float((U0[:, 1] @ f_opp) ** 2)
        w_opp_proj_m1 = float((U0[:, 1] @ f_opp_proj) ** 2)

        def _comp(f_vec: np.ndarray, kp: float) -> tuple[float | None, float, float]:
            H_kp = H0 + (kp ** 2) * (c2 * I_n + 2.0 * c4 * L1_ii) + c4 * (kp ** 4) * I_n
            ev_k, U_k = sla.eigh(H_kp, check_finite=False)
            if float(ev_k[0]) <= 1e-12:
                return None, float(ev_k[0]), float(ev_k[1])
            proj = U_k.T @ f_vec
            return float(np.sum((proj ** 2) / ev_k)), float(ev_k[0]), float(ev_k[1])

        c_tog_0, e0_0, e1_0 = _comp(f_tog, 0.0)
        c_opp_raw_0, _, _ = _comp(f_opp, 0.0)
        c_opp_proj_0, _, _ = _comp(f_opp_proj, 0.0)
        m0_c0_frac_raw_opp = (
            float((w_opp_m0 / float(ev0[0])) / c_opp_raw_0)
            if (c_opp_raw_0 is not None and c_opp_raw_0 > 0.0)
            else 0.0
        )

        split_by_kp: dict[str, Any] = {}
        for kp in (0.005, 0.02, 0.05, 0.10):
            ct, e0_k, e1_k = _comp(f_tog, kp)
            co_raw, _, _ = _comp(f_opp, kp)
            co_proj, _, _ = _comp(f_opp_proj, kp)
            split_by_kp[f"{kp:.3f}"] = {
                "tog_retained_fraction_vs_0": (ct / c_tog_0) if (ct is not None and c_tog_0 is not None) else None,
                "opp_raw_retained_fraction": (co_raw / c_opp_raw_0) if (co_raw is not None and c_opp_raw_0 is not None) else None,
                "opp_trans_projected_retained_fraction": (co_proj / c_opp_proj_0) if (co_proj is not None and c_opp_proj_0 is not None) else None,
                "mode0_pure_retention": float(e0_0 / e0_k) if e0_k > 0.0 else None,
                "mode1_pure_retention": float(e1_0 / e1_k) if e1_k > 0.0 else None,
                "opp_proj_over_tog_compliance_ratio": (co_proj / ct) if (co_proj is not None and ct is not None and ct > 0.0) else None,
            }
        breathing_split = {
            "defined": True,
            "mode0_weight_in_together_load": w_tog_m0,
            "mode0_weight_in_raw_opposite_load": w_opp_m0,
            "mode0_C0_fraction_in_raw_opposite_load": m0_c0_frac_raw_opp,
            "mode1_weight_in_raw_opposite_load": w_opp_m1,
            "mode1_weight_in_projected_opposite_load": w_opp_proj_m1,
            "m_breath_sq": float(ev0[1]),
            "m_trans_pinning_sq": float(ev0[0]),
            "by_k_par": split_by_kp,
        }

    return {
        "n_w": n_w,
        "slab_width_D_star": D_star,
        "w_left": wL,
        "w_right": wR,
        "min_dist_to_phi_M": min_dist_M,
        "slab_survived": bool(D_star > 2.0 and min_dist_M < 0.25),
        "positive_wall_tension": bool(slab_sol["E"] > 1e-9),
        "E_wall": float(slab_sol["E"]),
        "max_grad": float(slab_sol["max_grad"]),
        "converged": bool(slab_sol["converged"]),
        "lowest_4_hess_eigs": [float(x) for x in ev0[:4]],
        "min_eig_by_k_par": min_eigs_kp,
        "transverse_positive_definite": transverse_positive_definite,
        "transverse_monotone_non_softening": transverse_monotone_non_softening,
        "breathing_split": breathing_split,
    }


# ---------------------------------------------------------------------------
# Section 6: Candidate Evaluation Pipeline (Gates W1-W5)
# ---------------------------------------------------------------------------

def solve_equal_pressure_g_odd(params_base: dict[str, Any], mesh5: dict[str, Any]) -> float:
    """Solve uniquely for g_odd that equalizes bulk pressures V(phi_L) == V(phi_R) at alpha_f != 0."""
    def _bulk_diff(g_val: float) -> float:
        p_tmp = dict(params_base)
        p_tmp["g_odd"] = float(g_val)
        rL = sopt.minimize_scalar(lambda x: float(eval_V_1L_vec(np.array([x]), p_tmp, mesh5)[0][0]), bounds=(-3.2, -1.2), method="bounded")
        rR = sopt.minimize_scalar(lambda x: float(eval_V_1L_vec(np.array([x]), p_tmp, mesh5)[0][0]), bounds=(1.2, 3.2), method="bounded")
        return float(rL.fun - rR.fun)
    return float(sopt.brentq(_bulk_diff, -0.35, 0.35, xtol=1e-13))


def analyze_gate_w1_phases(params: dict[str, Any], mesh5: dict[str, Any]) -> dict[str, Any]:
    """Gate W1: Scan homogeneous 1-loop free energy V_1L(phi) and locate all local minima/barriers."""
    mode = params["coupling_mode"]
    if mode == "locked":
        grid = np.linspace(-0.35, 2.5, 115)
    elif mode == "aniso":
        grid = np.linspace(-2.5, 2.5, 101)
    else:
        grid = np.linspace(-3.2, 3.2, 161)

    vs, _, _ = eval_V_1L_vec(grid, params, mesh5)
    raw_mins = []
    for i in range(1, len(grid) - 1):
        if vs[i] < vs[i - 1] and vs[i] < vs[i + 1]:
            lo, hi = float(grid[i - 1]), float(grid[i + 1])
            r = sopt.minimize_scalar(lambda x: float(eval_V_1L_vec(np.array([x]), params, mesh5)[0][0]), bounds=(lo, hi), method="bounded", options={"xatol": 1e-12})
            v_r, dv_r, d2v_r = eval_V_1L_vec(np.array([r.x]), params, mesh5)
            raw_mins.append(
                {
                    "phi": float(r.x),
                    "V": float(v_r[0]),
                    "dV": float(dv_r[0]),
                    "d2V": float(d2v_r[0]),
                }
            )
    raw_mins.sort(key=lambda d: d["phi"])

    has_three = len(raw_mins) == 3
    out: dict[str, Any] = {
        "n_local_minima": len(raw_mins),
        "minima": raw_mins,
        "has_three_phases": has_three,
    }
    if has_three:
        mL, mM, mR = raw_mins[0], raw_mins[1], raw_mins[2]
        dU = float(mL["V"] - mR["V"])
        dV_L = float(mM["V"] - mL["V"])
        dV_R = float(mM["V"] - mR["V"])
        bulks_deeper_than_mid = bool(dV_L > 0.0 and dV_R > 0.0)
        # Inequivalent bulks: either unequal bulk energies |dU| > 1e-9 OR unequal bulk structure (|phi_L|-|phi_R| > 1e-3 or d2V mismatch > 1e-5)!
        inequiv_bulks = bool(
            abs(dU) > 1e-9
            or abs(abs(mL["phi"]) - abs(mR["phi"])) > 1e-3
            or abs(mL["d2V"] - mR["d2V"]) > 1e-5
        )
        out.update(
            {
                "phi_L": mL["phi"],
                "phi_M": mM["phi"],
                "phi_R": mR["phi"],
                "V_L": mL["V"],
                "V_M": mM["V"],
                "V_R": mR["V"],
                "d2V_L": mL["d2V"],
                "d2V_M": mM["d2V"],
                "d2V_R": mR["d2V"],
                "delta_U_L_minus_R": dU,
                "dV_mid_minus_L": dV_L,
                "dV_mid_minus_R": dV_R,
                "abs_phi_asymmetry": float(abs(mL["phi"]) - abs(mR["phi"])),
                "bulks_deeper_than_middle": bulks_deeper_than_mid,
                "inequivalent_bulks": inequiv_bulks,
                "passed_W1": bool(has_three and bulks_deeper_than_mid and inequiv_bulks),
            }
        )
    else:
        out["passed_W1"] = False
    return out


def analyze_gate_w2_neutral_kernel(
    phi_mid: float, params: dict[str, Any], mesh5: dict[str, Any]
) -> dict[str, Any]:
    """
    Gate W2: Exact nonlocal discrete static neutral kernel K_neut(q_w) in the middle phase,
    exact real-space discrete Green's function G_neut(w), exact slowest discrete decay rate
    kappa_eff(w) vs. continuum m_cont and local nearest-layer 2 asinh(m/2), and sign/oscillation count.
    """
    n_q = M_W_KERNEL
    qws = 2.0 * math.pi * np.arange(n_q, dtype=np.float64) / float(n_q)
    kern = eval_nonlocal_neutral_kernel(qws, phi_mid, params, mesh5)
    K_q = kern["K_neut"]
    min_K = _safe_min(K_q, "K_neut_qw")
    max_K = _safe_max(K_q, "K_neut_qw")
    middle_stable = bool(min_K > 0.0)

    # Leading small-q stiffness Z_eff = (K(q_1) - K(0)) / b_bare(q_1) (consistent neutral_bare_stencil!)
    neutral_bare_st = str(params.get("neutral_bare_stencil", "hop1"))
    bq1, _ = stencil_1d_symbols(np.array([qws[1]]), neutral_bare_st, h=H_PITCH)
    Z_eff = float((K_q[1] - K_q[0]) / float(bq1[0]))
    Z_1L = float(((kern["pi_B"][1] + kern["pi_F"][1]) - (kern["pi_B"][0] + kern["pi_F"][0])) / float(bq1[0]))
    m_cont = math.sqrt(float(K_q[0]) / Z_eff) if (Z_eff > 0.0 and float(K_q[0]) > 0.0) else None
    k_asinh = 2.0 * math.asinh(0.5 * m_cont) if m_cont is not None else None

    G_w = np.fft.ifft(1.0 / K_q).real if middle_stable else np.zeros(n_q)
    sign_flips = sum(1 for w in range(1, 17) if float(G_w[w]) * float(G_w[w + 1]) < 0.0)
    kappas_eff: list[float | None] = []
    for w in range(1, 13):
        if middle_stable and abs(float(G_w[w])) > 1e-15 and abs(float(G_w[w + 1])) > 1e-15:
            kappas_eff.append(float(-math.log(abs(float(G_w[w + 1]) / float(G_w[w])))))
        else:
            kappas_eff.append(None)

    # Exact discrete nearest-neighbor bare decay exponent for c4 == 0, c2 > 0 (consistent with neutral_bare_stencil='hop1')
    c2 = float(params["c2_bare"])
    c4 = float(params["c4_bare"])
    vpp0 = float(K_q[0])
    if c4 == 0.0 and c2 > 0.0 and vpp0 > 0.0:
        k_bare_asinh = 2.0 * math.asinh(0.5 * math.sqrt(vpp0 / c2))
    else:
        k_bare_asinh = None

    # Measured finite-distance Green's-function classification (Codex R1 M2: no unproven analytic singularity claims)
    if not middle_stable:
        tail_type = "UNSTABLE_MIDDLE_PHASE"
    elif sign_flips >= 2:
        tail_type = "OSCILLATORY_SIGN_FLIPPING_FINITE_DIST"
    elif c2 == 0.0 and c4 == 0.0:
        tail_type = "MONOTONE_FINITE_DIST_PURE_1LOOP"
    else:
        tail_type = "MONOTONE_FINITE_DIST_STIFFENED"

    # Effective decay rate at w = 8 pitches (far enough from core, well above roundoff)
    kappa_w8 = kappas_eff[7] if (len(kappas_eff) > 7 and kappas_eff[7] is not None) else None
    decay_len_pitches = (1.0 / kappa_w8) if (kappa_w8 is not None and kappa_w8 > 0.0) else None

    # Compare discrete vs continuum overlap factor at D = 8 pitches
    if m_cont is not None and kappa_w8 is not None:
        exp_shift_D8 = math.exp(-(kappa_w8 - m_cont) * 8.0)
    else:
        exp_shift_D8 = None

    return {
        "phi_mid": float(phi_mid),
        "K_neut_q0": float(K_q[0]),
        "K_neut_qpi": float(K_q[n_q // 2]),
        "K_neut_min": min_K,
        "K_neut_max": max_K,
        "middle_phase_stable": middle_stable,
        "Z_eff_total": Z_eff,
        "Z_eff_1loop_induced": Z_1L,
        "m_cont_eff": m_cont,
        "kappa_asinh_local": k_asinh,
        "kappa_bare_asinh": k_bare_asinh,
        "G_w_0_to_12": [float(G_w[w]) for w in range(13)],
        "kappa_eff_w1_to_12": kappas_eff,
        "kappa_eff_at_w8": kappa_w8,
        "decay_length_pitches_w8": decay_len_pitches,
        "overlap_factor_vs_cont_at_D8": exp_shift_D8,
        "G_sign_flips_w1_to_16": int(sign_flips),
        "tail_classification": tail_type,
        "passed_W2": bool(middle_stable),
    }


def build_candidate_specs(mesh5_hop1: dict[str, Any], mesh5_paired: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Build deterministic parameter specifications for all 12 candidate & control rows."""
    base_split = {
        "coupling_mode": "split",
        "m0": M0_BASE,
        "c_sat": 4.0,
        "p_sat": P_SAT,
        "c_inf": C_INF,
        "y_f": Y_FERM,
        "alpha_f": 0.05,
        "g_odd": 0.0,
        "c2_bare": 0.25,
        "c4_bare": 0.0,
        "stencil": "hop1",
        "neutral_bare_stencil": "hop1",
        "wall_bc_mode": "opposite_sign",
        "is_must_fail_control": False,
    }
    g_eq_hop1 = solve_equal_pressure_g_odd(base_split, mesh5_hop1)
    base_paired_same_c = dict(base_split, stencil="paired", c_sat=4.0)
    g_eq_paired_same_c = solve_equal_pressure_g_odd(base_paired_same_c, mesh5_paired)
    base_paired_bulk = dict(base_split, stencil="paired", c_sat=0.65)
    g_eq_paired_bulk = solve_equal_pressure_g_odd(base_paired_bulk, mesh5_paired)

    specs: dict[str, dict[str, Any]] = {
        "A1_pure1L": dict(base_split, c_sat=3.8, c2_bare=0.0, c4_bare=0.0, g_odd=0.0),
        "A1_stiff_asym_raw": dict(base_split, c_sat=4.0, c2_bare=0.25, c4_bare=0.0, g_odd=0.0),
        "A1_stiff_asym_eqp": dict(base_split, c_sat=4.0, c2_bare=0.25, c4_bare=0.0, g_odd=g_eq_hop1),
        "A1_stiff_paired_same_c": dict(base_paired_same_c, g_odd=g_eq_paired_same_c),
        "A1_stiff_paired_eqp": dict(base_paired_bulk, g_odd=g_eq_paired_bulk),
        "A2_bond_aniso": {
            "coupling_mode": "aniso",
            "m0": 0.25,
            "c_sat": 0.0,
            "p_sat": P_SAT,
            "c_inf": 0.0,
            "y_f": 0.0,
            "alpha_f": 0.0,
            "g_odd": 0.0,
            "c2_bare": 0.0,
            "c4_bare": 0.0,
            "stencil": "hop1",
            "neutral_bare_stencil": "hop1",
            "wall_bc_mode": "opposite_sign",
            "is_must_fail_control": False,
        },
        "A3a_lifshitz_neg": dict(base_split, c_sat=4.0, c2_bare=-0.04, c4_bare=0.15, g_odd=g_eq_hop1),
        "A3b_biharm_pos": dict(base_split, c_sat=4.0, c2_bare=0.05, c4_bare=0.25, g_odd=g_eq_hop1),
        "A3b_samesign": dict(base_split, c_sat=4.0, c2_bare=0.05, c4_bare=0.25, g_odd=g_eq_hop1, wall_bc_mode="same_sign_R"),
        "MF1_sym_partner": dict(base_split, c_sat=4.0, alpha_f=0.0, g_odd=0.0, c2_bare=0.25, c4_bare=0.0, is_must_fail_control=True),
        "MF2_same_sign_1hop": dict(base_split, c_sat=4.0, c2_bare=0.25, c4_bare=0.0, g_odd=g_eq_hop1, wall_bc_mode="same_sign_R", is_must_fail_control=True),
        "MF3_locked_mass": {
            "coupling_mode": "locked",
            "m0": M0_BASE,
            "c_sat": 0.0,
            "p_sat": P_SAT,
            "c_inf": 0.0,
            "y_f": 0.0,
            "alpha_f": 1.0,
            "g_odd": 0.0,
            "c2_bare": 0.25,
            "c4_bare": 0.0,
            "stencil": "hop1",
            "neutral_bare_stencil": "hop1",
            "wall_bc_mode": "opposite_sign",
            "is_must_fail_control": True,
        },
    }
    return specs


def evaluate_candidate(
    cand_key: str,
    params: dict[str, Any],
    mesh5: dict[str, Any],
    *,
    run_exact_inhom_trace: bool = False,
    run_box_conv: bool = False,
    run_em: bool = False,
) -> dict[str, Any]:
    """Run Gates W1-W4 (and W5 verdict) on one candidate/control row."""
    t0 = time.perf_counter()
    w1 = analyze_gate_w1_phases(params, mesh5)

    # Gate W2: evaluate in middle phase (or sole minimum if W1 failed)
    if w1["has_three_phases"]:
        phi_probe = float(w1["phi_M"])
    elif w1["n_local_minima"] > 0:
        phi_probe = float(w1["minima"][0]["phi"])
    else:
        phi_probe = 0.0
    w2 = analyze_gate_w2_neutral_kernel(phi_probe, params, mesh5)

    w3: dict[str, Any] = {"executed": False}
    w4: dict[str, Any] = {"executed": False}

    # Gate W3 & W4 when three bulk-favored phases exist (excluding middle-phase wetting!)
    if w1["has_three_phases"] and w1["bulks_deeper_than_middle"] and w2["middle_phase_stable"]:
        phi_L = float(w1["phi_L"])
        phi_M = float(w1["phi_M"])
        phi_R = float(w1["phi_R"])
        v_L = float(w1["V_L"])
        v_M = float(w1["V_M"])
        v_R = float(w1["V_R"])
        c2 = float(params["c2_bare"])
        c4 = float(params["c4_bare"])
        bc_mode = params["wall_bc_mode"]
        pL_bc = phi_R if bc_mode == "same_sign_R" else phi_L
        pR_bc = phi_R

        # Unequal bulk pressure check (raw g_odd = 0): measure flat-space pressure imbalance & required warp balance!
        dU_abs = abs(float(w1["delta_U_L_minus_R"]))
        equal_bulk_pressure = bool(dU_abs < 1e-10 or bc_mode == "same_sign_R")

        if c2 == 0.0 and c4 == 0.0:
            # Pure 1-loop (K_bare = 0): use exact nonlocal induced stiffness Z_1L for 1D trial slab
            # AND directly evaluate the EXACT full inhomogeneous 5D 1-loop trace Gamma_1L[phi(w)]!
            c2_eff = float(w2["Z_eff_1loop_induced"])
            w_arr = np.arange(N_W_EXACT_TRACE, dtype=np.float64) - 0.5 * (N_W_EXACT_TRACE - 1)
            # Test exact inhomogeneous 5D 1-loop trace across trial widths D = 4, 6, 8, 10, 12
            # Subtract linear bulk baseline V_L*(left) + V_R*(right) cleanly using half-box symmetric baseline
            v_avg_bulk = 0.5 * (v_L + v_R)
            exact_scan: list[dict[str, Any]] = []
            for dv in (4, 6, 8, 10, 12):
                # Periodic double-wall (two opposite-sign walls in periodic box -> exact zero net pressure!)
                # Wait: better — use OPEN boundaries (pL_bc on left, pR_bc on right) with fixed center!
                ph_d = (
                    phi_M
                    + 0.5 * (pL_bc - phi_M) * (1.0 - np.tanh((w_arr + 0.5 * dv) / 1.2))
                    + 0.5 * (pR_bc - phi_M) * (1.0 + np.tanh((w_arr - 0.5 * dv) / 1.2))
                )
                g_ex, lmb, lmf = eval_exact_inhomogeneous_1loop_energy(
                    ph_d, params, M_PERP_EXACT_SLAB, mesh5["stencil"], periodic_w=False, return_min_eigs=True
                )
                exact_scan.append(
                    {
                        "D_trial": dv,
                        "Gamma_1L_exact_open": float(g_ex),
                        "Gamma_excess_vs_avg_bulk": float(g_ex - N_W_EXACT_TRACE * v_avg_bulk),
                        "min_eig_B": float(lmb),
                        "min_eig_F": float(lmf),
                    }
                )
            w3 = {
                "executed": True,
                "regime": "pure_1loop_zero_bare_stiffness",
                "equal_bulk_pressure": equal_bulk_pressure,
                "delta_U_L_minus_R": float(w1["delta_U_L_minus_R"]),
                "Z_1loop_induced": c2_eff,
                "exact_inhomogeneous_5d_trace_scan": exact_scan,
                "passed_W3": False,  # Unequal pressure drifts in flat space & pure 1-loop decay is razor-thin unless stiffened
            }
        elif not equal_bulk_pressure:
            # Raw unequal bulk pressure (A1_stiff_asym_raw): explicitly test flat-space wall drift!
            w_arr = np.arange(N_W_SLAB, dtype=np.float64) - 0.5 * (N_W_SLAB - 1)
            phi_init = (
                phi_M
                + 0.5 * (pL_bc - phi_M) * (1.0 - np.tanh((w_arr + 4.0) / 1.5))
                + 0.5 * (pR_bc - phi_M) * (1.0 + np.tanh((w_arr - 4.0) / 1.5))
            )
            slab_raw = solve_discrete_1d_profile(
                N_W_SLAB, c2, c4, pL_bc, pR_bc, phi_init, params, mesh5, v_ref=v_R
            )
            wL_raw = _find_crossing(slab_raw["phi"], 0.5 * (pL_bc + phi_M), from_right=False)
            wR_raw = _find_crossing(slab_raw["phi"], 0.5 * (pR_bc + phi_M), from_right=True)
            center_shift = (0.5 * (wL_raw + wR_raw) - 0.5 * (N_W_SLAB - 1)) if (wL_raw is not None and wR_raw is not None) else None
            # Required 5D warp tension scale (Sec. 139: Delta U = 4 int A' chi'^2 -> k_warp ~ Delta U / (4 * E_kin))
            d1_raw = np.diff(slab_raw["phi"])
            e_kin_raw = 0.5 * c2 * float(np.sum(d1_raw ** 2))
            k_warp_needed = dU_abs / max(8.0 * e_kin_raw, 1e-15)
            w3 = {
                "executed": True,
                "regime": "flat_space_unequal_pressure_drift_diagnostic",
                "equal_bulk_pressure": False,
                "delta_U_L_minus_R": float(w1["delta_U_L_minus_R"]),
                "drifted_wall_center_shift_pitches": float(center_shift) if center_shift is not None else None,
                "w_left": wL_raw,
                "w_right": wR_raw,
                "e_kin_wall": e_kin_raw,
                "estimated_5d_warp_rate_for_balance": float(k_warp_needed),
                "confirms_sec139_unwarped_drift": bool(center_shift is not None and abs(center_shift) > 10.0),
                "passed_W3": False,  # Flat-space unwarped unequal-pressure slab drifts to the boundary (needs warp!)
            }
        else:
            # Stationary flat-space candidate or control (equal bulk pressure!)
            w_arr = np.arange(N_W_SLAB, dtype=np.float64) - 0.5 * (N_W_SLAB - 1)
            # For same-sign biharmonic (A3b_samesign), check site-centered shift to hit true local minimum!
            center_off = 0.5 if cand_key == "A3b_samesign" else 0.0
            phi_init = (
                phi_M
                + 0.5 * (pL_bc - phi_M) * (1.0 - np.tanh((w_arr - center_off + 4.0) / 1.5))
                + 0.5 * (pR_bc - phi_M) * (1.0 + np.tanh((w_arr - center_off - 4.0) / 1.5))
            )
            slab_sol = solve_discrete_1d_profile(
                N_W_SLAB, c2, c4, pL_bc, pR_bc, phi_init, params, mesh5, v_ref=v_R
            )
            dyn = analyze_coupled_slab_dynamics_and_breathing(slab_sol, c2, c4, pL_bc, phi_M, pR_bc)

            # Pre-slab Manton test for c4 == 0, c2 > 0 candidates (both opposite-sign and MF2 same-sign!)
            manton_info: dict[str, Any] | None = None
            if c4 == 0.0 and c2 > 0.0 and w2["kappa_bare_asinh"] is not None:
                manton_info = analyze_isolated_half_walls_and_manton(
                    params, mesh5, pL_bc, phi_M, pR_bc, v_R, v_M, float(w2["kappa_bare_asinh"]), n_w=N_W_SLAB
                )
                # Remove raw numpy profile arrays from JSON payload after using them
                saved_constr_profiles = manton_info.pop("constrained_profiles")
            else:
                saved_constr_profiles = {}

            # Box-size convergence verification (N_W_SLAB=64 vs N_W_SLAB_LARGE=96)
            box_conv: dict[str, Any] | None = None
            if run_box_conv and dyn["slab_survived"]:
                w_lg = np.arange(N_W_SLAB_LARGE, dtype=np.float64) - 0.5 * (N_W_SLAB_LARGE - 1)
                phi_lg_init = (
                    phi_M
                    + 0.5 * (pL_bc - phi_M) * (1.0 - np.tanh((w_lg - center_off + 4.0) / 1.5))
                    + 0.5 * (pR_bc - phi_M) * (1.0 + np.tanh((w_lg - center_off - 4.0) / 1.5))
                )
                sol_lg = solve_discrete_1d_profile(
                    N_W_SLAB_LARGE, c2, c4, pL_bc, pR_bc, phi_lg_init, params, mesh5, v_ref=v_R
                )
                wL_lg = _find_crossing(sol_lg["phi"], 0.5 * (pL_bc + phi_M), from_right=False)
                wR_lg = _find_crossing(sol_lg["phi"], 0.5 * (pR_bc + phi_M), from_right=True)
                D_lg = float(wR_lg - wL_lg) if (wL_lg is not None and wR_lg is not None) else 0.0
                box_conv = {
                    "n_w_large": N_W_SLAB_LARGE,
                    "D_star_large": D_lg,
                    "E_wall_large": float(sol_lg["E"]),
                    "D_star_abs_diff": abs(D_lg - dyn["slab_width_D_star"]),
                    "E_wall_abs_diff": abs(float(sol_lg["E"]) - dyn["E_wall"]),
                }

            # Exact full inhomogeneous 5D 1-loop trace fixed-profile bracket (ZERO LDA!) on N_w=48 slab (Codex R1 H1)!
            exact_inhom: dict[str, Any] | None = None
            if run_exact_inhom_trace and saved_constr_profiles and manton_info is not None:
                i0 = (N_W_SLAB - N_W_EXACT_TRACE) // 2
                i1 = i0 + N_W_EXACT_TRACE
                K_tr, _ = _build_1d_dirichlet_k_matrix(N_W_EXACT_TRACE, c2, c4)
                ex_rows: list[dict[str, Any]] = []
                crop_diffs: list[float] = []
                e_lda_crop_vals: list[float] = []
                e_lda_full_vals: list[float] = []
                for dv_k in ("6", "8", "10", "12", "14"):
                    ph_tr = saved_constr_profiles[dv_k][i0:i1]
                    g_1l, lmb, lmf = eval_exact_inhomogeneous_1loop_energy(
                        ph_tr, params, M_PERP_EXACT_SLAB, mesh5["stencil"], periodic_w=False, return_min_eigs=True
                    )
                    e_bare_k = 0.5 * float(ph_tr @ (K_tr @ ph_tr))
                    vs_lda, _, _ = eval_V_1L_vec(ph_tr, params, mesh5)
                    e_lda_crop = e_bare_k + float(np.sum(vs_lda - v_R))
                    e_lda_full = float(manton_info["E_by_D"][dv_k])
                    crop_diffs.append(abs(e_lda_crop - e_lda_full))
                    e_lda_crop_vals.append(e_lda_crop)
                    e_lda_full_vals.append(e_lda_full)
                    ex_rows.append(
                        {
                            "D": int(dv_k),
                            "E_exact_5d_tot_shifted": float(e_bare_k + g_1l - N_W_EXACT_TRACE * v_R),
                            "E_lda_tot_shifted": float(e_lda_crop),
                            "E_lda_full_N64": float(e_lda_full),
                            "E_nonlocal_1loop_diff": float((e_bare_k + g_1l - N_W_EXACT_TRACE * v_R) - e_lda_crop),
                            "min_eig_B": float(lmb),
                            "min_eig_F": float(lmf),
                        }
                    )
                e_ex_vals = [r["E_exact_5d_tot_shifted"] for r in ex_rows]
                min_idx_ex = int(np.argmin(e_ex_vals))
                min_idx_crop = int(np.argmin(e_lda_crop_vals))
                min_idx_full = int(np.argmin(e_lda_full_vals))
                max_crop_diff = _safe_max(crop_diffs, "exact_crop_diffs")
                left_bar = float(e_ex_vals[0] - e_ex_vals[min_idx_ex])
                right_bar = float(e_ex_vals[-1] - e_ex_vals[min_idx_ex])
                min_end_bar = float(min(left_bar, right_bar))
                crop_bracket_ok = bool(
                    (0 < min_idx_crop < len(ex_rows) - 1)
                    and (0 < min_idx_full < len(ex_rows) - 1)
                    and (max_crop_diff < 5e-4)
                    and (abs(e_lda_crop_vals[min_idx_crop] - e_lda_crop_vals[min_idx_full]) < 1e-4)
                    and (min_end_bar > 2.0 * max_crop_diff)
                )
                exact_inhom = {
                    "n_w": N_W_EXACT_TRACE,
                    "m_perp": M_PERP_EXACT_SLAB,
                    "is_stationary_nonlocal_solution": False,
                    "interpretation": "fixed_profile_nonlocal_energy_bracket",
                    "rows": ex_rows,
                    "min_at_D": ex_rows[min_idx_ex]["D"],
                    "has_interior_minimum": bool(0 < min_idx_ex < len(ex_rows) - 1),
                    "exact_left_barrier_vs_D6": left_bar,
                    "exact_right_barrier_vs_D14": right_bar,
                    "exact_min_endpoint_barrier": min_end_bar,
                    "lda_crop_min_at_D": ex_rows[min_idx_crop]["D"],
                    "lda_full_min_at_D": ex_rows[min_idx_full]["D"],
                    "crop_vs_full_E_lda_max_abs_diff": max_crop_diff,
                    "crop_preserves_interior_bracket": crop_bracket_ok,
                    "F_exact_at_D8_repulsive": bool(-(e_ex_vals[2] - e_ex_vals[0]) / 4.0 > 0.0),
                    "F_exact_at_D12_attractive": bool(-(e_ex_vals[4] - e_ex_vals[2]) / 4.0 < 0.0),
                    "exact_right_wall_rising_D12_to_D14": bool(e_ex_vals[4] > e_ex_vals[3]),
                }

            if manton_info is not None:
                d_pred = manton_info["D_star_manton_pred"]
                d_meas = dyn["slab_width_D_star"]
                manton_info["D_star_manton_rel_err"] = (
                    abs(d_pred - d_meas) / d_meas if (d_pred is not None and d_meas > 1e-9) else None
                )
            w3 = {
                "executed": True,
                "regime": "stationary_equal_pressure_discrete_slab",
                "equal_bulk_pressure": True,
                "delta_U_L_minus_R": float(w1["delta_U_L_minus_R"]),
                "slab_dynamics": dyn,
                "manton_pre_slab_check": manton_info,
                "box_convergence": box_conv,
                "exact_inhomogeneous_5d_trace": exact_inhom,
                "passed_W3": bool(
                    dyn["slab_survived"]
                    and dyn["positive_wall_tension"]
                    and dyn["converged"]
                    and dyn["transverse_positive_definite"]
                    and dyn["transverse_monotone_non_softening"]
                    and (
                        manton_info is None
                        or (
                            manton_info["opposite_sign_tails"]
                            and manton_info["asymptotic_force_signs_matched"]
                            and manton_info["D_star_manton_rel_err"] is not None
                            and manton_info["D_star_manton_rel_err"] < 0.15
                        )
                    )
                    and (
                        exact_inhom is None
                        or (exact_inhom["has_interior_minimum"] and exact_inhom["crop_preserves_interior_bracket"])
                    )
                ),
            }

            # Gate W4: Chiral Dirac trapping & 1-loop EM stiffness across phases on surviving slabs
            if dyn["slab_survived"]:
                chiral = eval_chiral_dirac_slab_spectrum(slab_sol["phi"], params, mesh5["stencil"])
                em_data: dict[str, Any] | None = None
                if run_em:
                    em_L = eval_homogeneous_em_stiffness(pL_bc, params, mesh5["stencil"], m_grid=M_EM_GRID, mode="transverse")
                    em_M = eval_homogeneous_em_stiffness(phi_M, params, mesh5["stencil"], m_grid=M_EM_GRID, mode="transverse")
                    em_R = eval_homogeneous_em_stiffness(pR_bc, params, mesh5["stencil"], m_grid=M_EM_GRID, mode="transverse")
                    em_data = {
                        "bulk_L": em_L,
                        "slab_M": em_M,
                        "bulk_R": em_R,
                        "Z_EM_slab_over_bulk_L": float(em_M["Z_EM_tot"] / em_L["Z_EM_tot"]),
                        "Z_EM_slab_over_bulk_R": float(em_M["Z_EM_tot"] / em_R["Z_EM_tot"]),
                        "bulk_Z_EM_nonzero_perturbative_1loop": bool(em_L["Z_EM_tot"] > 0.0 and em_R["Z_EM_tot"] > 0.0),
                    }
                kap = chiral["kaplan_topological_chiral_probe"]
                bm_d = chiral["bulk_multiplet_dirac"]
                kap_trapped = bool(
                    kap["localized_bound_mode"]
                    and float(kap["E0"]) < 1e-4
                    and abs(float(kap["chirality_expectation"])) > 0.999
                )
                w4 = {
                    "executed": True,
                    "chiral_dirac": chiral,
                    "em_stiffness_1loop": em_data,
                    "bulk_multiplet_trapped": bool(bm_d["localized_bound_mode"]),
                    "topological_chiral_zero_mode_trapped": kap_trapped,
                    "passed_W4_chiral": bool(bm_d["localized_bound_mode"] and kap_trapped),
                }

    verdict = _compute_expected_verdict(cand_key, w1, w2, w3, w4)
    return {
        "candidate_key": cand_key,
        "params": params,
        "gate_W1_phases": w1,
        "gate_W2_neutral_kernel": w2,
        "gate_W3_slab_mechanics": w3,
        "gate_W4_excitations": w4,
        "verdict": verdict,
    }


def _compute_expected_verdict(
    cand_key: str,
    w1: dict[str, Any],
    w2: dict[str, Any],
    w3: dict[str, Any],
    w4: dict[str, Any],
) -> str:
    """Single canonical verdict function shared by evaluate_candidate and validate_archive (Codex R1 H3/M5)."""
    if cand_key == "MF1_sym_partner":
        mf_ok = bool(
            w1.get("has_three_phases") is True
            and abs(float(w1.get("delta_U_L_minus_R", 1.0))) < 1e-14
            and w1.get("inequivalent_bulks") is False
        )
        return "MUST_FAIL_CONTROL_CONFIRMED_SYM_PARTNER" if mf_ok else "CONTROL_UNEXPECTED"
    if cand_key == "MF2_same_sign_1hop":
        dyn_mf2 = w3.get("slab_dynamics", {}) if isinstance(w3.get("slab_dynamics"), dict) else {}
        man_mf2 = w3.get("manton_pre_slab_check", {}) if isinstance(w3.get("manton_pre_slab_check"), dict) else {}
        f_rows = man_mf2.get("force_comparison", [])
        mf_ok = bool(
            w3.get("executed") is True
            and dyn_mf2.get("slab_survived") is False
            and abs(float(dyn_mf2.get("E_wall", 1.0))) < 1e-10
            and man_mf2.get("opposite_sign_tails") is False
            and len(f_rows) > 0
            and all(float(r["F_disc_measured"]) < 0.0 for r in f_rows)
        )
        return "MUST_FAIL_CONTROL_CONFIRMED_COLLAPSE" if mf_ok else "CONTROL_UNEXPECTED"
    if cand_key == "MF3_locked_mass":
        mf_ok = bool(w1.get("passed_W1") is False)
        return "MUST_FAIL_CONTROL_CONFIRMED_LOCKED_MASS" if mf_ok else "CONTROL_UNEXPECTED"
    if w1.get("passed_W1") is not True:
        return "KILLED_GATE_W1_PHASE_SELECTION"
    if w2.get("passed_W2") is not True:
        return "KILLED_GATE_W2_UNSTABLE_MIDDLE"
    # Never allow a non-executed W3 to pass (Codex R1 H3)!
    if w3.get("executed") is not True or w3.get("passed_W3") is not True:
        if w3.get("regime") == "flat_space_unequal_pressure_drift_diagnostic":
            return "DIAGNOSTIC_UNWARPED_PRESSURE_DRIFT_REQUIRES_WARP"
        if w3.get("regime") == "pure_1loop_zero_bare_stiffness":
            return "DIAGNOSTIC_PURE_1LOOP_MONOTONE_DECAY_REQUIRES_STIFFNESS"
        dyn = w3.get("slab_dynamics", {}) if isinstance(w3.get("slab_dynamics"), dict) else {}
        if dyn.get("positive_wall_tension") is False:
            return "KILLED_GATE_W3_NEGATIVE_WALL_TENSION"
        if dyn.get("transverse_positive_definite") is False:
            return "KILLED_GATE_W3_TRANSVERSE_INSTABILITY"
        if dyn.get("transverse_monotone_non_softening") is False:
            return "KILLED_GATE_W3_TRANSVERSE_SOFTENING"
        return "KILLED_GATE_W3_SLAB_MECHANICS"
    # Never allow a non-executed W4 to pass (Codex R1 H3)!
    if w4.get("executed") is not True or w4.get("passed_W4_chiral") is not True:
        return "KILLED_GATE_W4_NO_TOPOLOGICAL_CHIRAL_MODE"
    # Explicit scope separation (Codex R1 M5): local mechanical + chiral survivor, perturbative bulk EM non-confining
    return "LOCAL_SLAB_AND_CHIRAL_SURVIVOR_EM_NONCONFINING"


# ---------------------------------------------------------------------------
# Section 7: Mandatory Paired Controls (C1-C4)
# ---------------------------------------------------------------------------

def run_controls(specs: dict[str, dict[str, Any]], mesh5_hop1: dict[str, Any]) -> dict[str, Any]:
    """Run paired PASS + MUST-FAIL controls C1-C4 with complete per-case auditing."""
    # --- C1: Exact Algebra, Unitary 8N -> 4N Reduction, B_4 Orbits, & Real-Space FD Hessian ---
    p_ref = specs["A1_stiff_asym_eqp"]
    n_w_c1 = 10
    phi_test = np.linspace(-1.4, 1.3, n_w_c1) + 0.25 * np.sin(np.arange(n_w_c1))
    B_w, D_w = _build_1d_periodic_ops(n_w_c1, "hop1")
    gammas = _build_5d_clifford_gammas()
    i2 = np.eye(2, dtype=np.complex128)
    tau1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    tau3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    k4_test = np.array([0.41, 0.87, 1.23, 2.05], dtype=np.float64)
    b4_v = float(np.sum(4.0 * np.sin(0.5 * k4_test) ** 2))
    s4_vec = np.sin(k4_test)
    s4_n = float(np.linalg.norm(s4_vec))
    W3_m = np.diag(p_ref["m0"] + p_ref["alpha_f"] * phi_test) + C_W * ((B_w + b4_v * np.eye(n_w_c1)) @ (B_w + b4_v * np.eye(n_w_c1)))
    W1_m = np.diag(p_ref["y_f"] * phi_test)

    # Full unreduced 8 N_w x 8 N_w 5-gamma matrix
    D_perp_4 = sum(1j * float(s4_vec[mu]) * gammas[mu] for mu in range(4))
    H_full = (
        np.kron(np.kron(D_perp_4, i2), np.eye(n_w_c1))
        + np.kron(np.kron(gammas[4], i2), D_w)
        + np.kron(np.kron(np.eye(4), tau3), W3_m)
        + np.kron(np.kron(np.eye(4), tau1), W1_m)
    )
    Q_full = H_full.conj().T @ H_full
    Q_full = 0.5 * (Q_full + Q_full.conj().T)
    ev_full = sla.eigvalsh(Q_full, check_finite=False)

    # Reduced 4 N_w x 4 N_w block (each eigenvalue must appear with exact multiplicity 2 in ev_full!)
    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    H_red = (
        (1j * s4_n) * np.kron(np.kron(sig1, i2), np.eye(n_w_c1))
        + np.kron(np.kron(sig2, i2), D_w)
        + np.kron(np.kron(i2, tau3), W3_m)
        + np.kron(np.kron(i2, tau1), W1_m)
    )
    Q_red = H_red.conj().T @ H_red
    Q_red = 0.5 * (Q_red + Q_red.conj().T)
    ev_red = sla.eigvalsh(Q_red, check_finite=False)
    ev_red_doubled = np.sort(np.concatenate([ev_red, ev_red]))
    unitary_red_err = float(np.max(np.abs(ev_full - ev_red_doubled)))

    # MUST-FAIL broken Clifford (replace Gamma_4 with Gamma_0 so anticommutation breaks!)
    H_brk = (
        np.kron(np.kron(D_perp_4, i2), np.eye(n_w_c1))
        + np.kron(np.kron(gammas[0], i2), D_w)
        + np.kron(np.kron(np.eye(4), tau3), W3_m)
        + np.kron(np.kron(np.eye(4), tau1), W1_m)
    )
    ev_brk = sla.eigvalsh(0.5 * (H_brk.conj().T @ H_brk + (H_brk.conj().T @ H_brk).conj().T), check_finite=False)
    broken_clifford_diff = float(np.max(np.abs(ev_brk - ev_red_doubled)))

    # 4D B_4 orbit reduction vs full unreduced M=6 grid (6^4 = 1296 points)
    pts_orb, wts_orb = build_4d_b4_orbits(6, h=1.0)
    k1d_6 = (2.0 * np.arange(6, dtype=np.float64) + 1.0) * math.pi / 6.0 - math.pi
    g0, g1, g2, g3 = np.meshgrid(k1d_6, k1d_6, k1d_6, k1d_6, indexing="ij")
    b_full6 = 4.0 * (np.sin(0.5 * g0) ** 2 + np.sin(0.5 * g1) ** 2 + np.sin(0.5 * g2) ** 2 + np.sin(0.5 * g3) ** 2)
    b_orb6 = np.sum(4.0 * np.sin(0.5 * pts_orb) ** 2, axis=1)
    v_full6 = float(np.mean(_F_k0(b_full6 + 0.16)))
    v_orb6 = float(np.sum(wts_orb * _F_k0(b_orb6 + 0.16)))
    b4_orbit_err = abs(v_full6 - v_orb6)

    # Analytic Bloch Pi_1L(q_w) vs exact antiperiodic real-space Richardson FD of full inhomogeneous Gamma_1L on N_w = 12, M_perp = 6!
    n_fd = 12
    mesh_fd = build_5d_homogeneous_mesh(6, n_fd, "hop1")
    phi0_fd = 0.05
    qws_fd = np.array([0.0, 2.0 * math.pi / n_fd, 4.0 * math.pi / n_fd, math.pi], dtype=np.float64)
    p_fd = dict(p_ref, c2_bare=0.0, c4_bare=0.0)
    bloch_pi = eval_nonlocal_neutral_kernel(qws_fd, phi0_fd, p_fd, mesh_fd)["K_neut"]
    fd_pi_errs: list[float] = []
    h_fd1, h_fd2 = 1e-3, 5e-4
    g_base = eval_exact_inhomogeneous_1loop_energy(
        np.full(n_fd, phi0_fd), p_fd, 6, "hop1", periodic_w=True, antiperiodic_w=True
    )
    w_idx = np.arange(n_fd, dtype=np.float64)
    for idx_q, qw in enumerate(qws_fd):
        mode_cos = np.cos(float(qw) * w_idx)
        norm_sq = float(np.sum(mode_cos ** 2))
        gp1 = eval_exact_inhomogeneous_1loop_energy(phi0_fd + h_fd1 * mode_cos, p_fd, 6, "hop1", periodic_w=True, antiperiodic_w=True)
        gm1 = eval_exact_inhomogeneous_1loop_energy(phi0_fd - h_fd1 * mode_cos, p_fd, 6, "hop1", periodic_w=True, antiperiodic_w=True)
        gp2 = eval_exact_inhomogeneous_1loop_energy(phi0_fd + h_fd2 * mode_cos, p_fd, 6, "hop1", periodic_w=True, antiperiodic_w=True)
        gm2 = eval_exact_inhomogeneous_1loop_energy(phi0_fd - h_fd2 * mode_cos, p_fd, 6, "hop1", periodic_w=True, antiperiodic_w=True)
        s1_fd = (gp1 + gm1 - 2.0 * g_base) / ((h_fd1 ** 2) * norm_sq)
        s2_fd = (gp2 + gm2 - 2.0 * g_base) / ((h_fd2 ** 2) * norm_sq)
        d2_real = (4.0 * s2_fd - s1_fd) / 3.0
        fd_pi_errs.append(abs(d2_real - float(bloch_pi[idx_q])))
    max_pi_fd_err = _safe_max(fd_pi_errs, "c1_pi_fd_errs")

    # Exact 5D B_5 orbit reduction vs explicit 4D B_4 x M_w=16 mesh, plus M_w=16 vs M_w=64 convergence check
    mesh_16x16 = build_5d_homogeneous_mesh(M_PERP_PROD, M_PERP_PROD, "hop1")
    _, _, d2v_b5 = eval_V_1L_vec(np.array([0.02]), p_fd, mesh_16x16)
    pi0_16x16 = eval_nonlocal_neutral_kernel(np.array([0.0]), 0.02, p_fd, mesh_16x16)["K_neut"][0]
    pi0_vs_d2v_err = abs(float(d2v_b5[0]) - float(pi0_16x16))
    pi0_16x64 = eval_nonlocal_neutral_kernel(np.array([0.0]), 0.02, p_fd, mesh5_hop1)["K_neut"][0]
    b5_vs_16x64_diff = abs(float(d2v_b5[0]) - float(pi0_16x64))
    p_aniso = specs["A2_bond_aniso"]
    _, _, d2v_an = eval_V_1L_vec(np.array([0.35]), p_aniso, mesh5_hop1)
    pi0_an = eval_nonlocal_neutral_kernel(np.array([0.0]), 0.35, p_aniso, mesh5_hop1)["K_neut"][0]
    aniso_pi0_vs_d2v_err = abs(float(d2v_an[0]) - float(pi0_an))

    # Verify exact 4m -> 2m isospectral EM reduction & k0 symmetry vs unreduced 4m x 4m trace at m_grid=6
    def _em_unreduced_4m(phi0_v: float, pr_v: dict[str, Any], m_g: int = 6) -> tuple[float, float]:
        q_v = 2.0 * math.pi / float(m_g)
        half_v = m_g // 2
        ks_v = (2.0 * np.arange(half_v, dtype=np.float64) + 1.0) * math.pi / float(m_g)
        p3, w3_l = [], []
        for a0 in range(half_v):
            for a1 in range(a0, half_v):
                for a2 in range(a1, half_v):
                    cnt_v: dict[int, int] = {}
                    for vv in (a0, a1, a2):
                        cnt_v[vv] = cnt_v.get(vv, 0) + 1
                    pm_v = 6
                    for cc in cnt_v.values():
                        pm_v //= factorial(cc)
                    p3.append((float(ks_v[a0]), float(ks_v[a1]), float(ks_v[a2])))
                    w3_l.append(float(pm_v * 8))
        p3_a = np.asarray(p3, dtype=np.float64)
        w3_a = np.asarray(w3_l, dtype=np.float64) / float(m_g ** 3)
        b3_v = np.sum(stencil_1d_symbols(p3_a, "hop1", h=1.0)[0], axis=1)
        s3_v = np.sqrt(np.sum(stencil_1d_symbols(p3_a, "hop1", h=1.0)[1] ** 2, axis=1))
        k0_full = (2.0 * np.arange(m_g, dtype=np.float64) + 1.0) * math.pi / float(m_g) - math.pi
        ms2_v = float(scalar_gap_derivs(np.array([phi0_v]), pr_v)[0][0])
        w3_0 = float(pr_v["m0"]) + float(pr_v["alpha_f"]) * phi0_v
        w1_0 = float(pr_v["y_f"]) * phi0_v
        a0_v = np.sin(q_v * np.arange(m_g, dtype=np.float64)) / q_v
        ws = np.ones(m_g, dtype=np.float64)
        ws[-1] = -1.0
        B1_u = 2.0 * np.eye(m_g, dtype=np.complex128)
        D1_u = np.zeros((m_g, m_g), dtype=np.complex128)
        for nn in range(m_g):
            np1 = (nn + 1) % m_g
            B1_u[nn, np1] = -ws[nn]
            B1_u[np1, nn] = -ws[nn]
            D1_u[nn, np1] = 0.5 * ws[nn]
            D1_u[np1, nn] = -0.5 * ws[nn]
        s3m = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
        ks1, ks2, ks3 = np.kron(sig1, i2), np.kron(sig2, i2), np.kron(s3m, i2)
        kt3, kt1 = np.kron(i2, tau3), np.kron(i2, tau1)
        Im = np.eye(m_g, dtype=np.complex128)

        def _t_u(fv: float) -> tuple[float, float]:
            gb_u, gf_u = 0.0, 0.0
            for k0_v in k0_full:
                b0d, s0d = stencil_1d_symbols(k0_v - fv * a0_v, "hop1", h=1.0)
                B01_u = B1_u + np.diag(b0d.astype(np.complex128))
                S0_u = np.diag((1j * s0d).astype(np.complex128))
                for ii in range(len(w3_a)):
                    wt_u = float(w3_a[ii]) / float(m_g ** 2)
                    Bt_u = B01_u + float(b3_v[ii]) * Im
                    eb_u = sla.eigvalsh(0.5 * (Bt_u + Bt_u.conj().T) + ms2_v * Im, check_finite=False)
                    gb_u += wt_u * 2.0 * float(np.sum(_F_k0(eb_u)))
                    W3_u = w3_0 * Im + C_W * (Bt_u @ Bt_u)
                    H_u = (
                        np.kron(ks1, S0_u)
                        + np.kron(ks2, D1_u)
                        + (1j * float(s3_v[ii])) * np.kron(ks3, Im)
                        + np.kron(kt3, W3_u)
                        + w1_0 * np.kron(kt1, Im)
                    )
                    Qf_u = H_u.conj().T @ H_u
                    ef_u = sla.eigvalsh(0.5 * (Qf_u + Qf_u.conj().T), check_finite=False)
                    gf_u += wt_u * (-0.5) * float(np.sum(_F_k0(ef_u)))
            return gb_u, gf_u

        g0_u = _t_u(0.0)
        gp1_u, gm1_u = _t_u(0.04), _t_u(-0.04)
        gp2_u, gm2_u = _t_u(0.02), _t_u(-0.02)
        zb_u = (4.0 * 2.0 * (gp2_u[0] + gm2_u[0] - 2.0 * g0_u[0]) / 0.0004 - 2.0 * (gp1_u[0] + gm1_u[0] - 2.0 * g0_u[0]) / 0.0016) / 3.0
        zf_u = (4.0 * 2.0 * (gp2_u[1] + gm2_u[1] - 2.0 * g0_u[1]) / 0.0004 - 2.0 * (gp1_u[1] + gm1_u[1] - 2.0 * g0_u[1]) / 0.0016) / 3.0
        return float(zb_u), float(zf_u)

    em_red_m6 = eval_homogeneous_em_stiffness(1.2, p_ref, "hop1", m_grid=6, mode="transverse")
    zb_u6, zf_u6 = _em_unreduced_4m(1.2, p_ref, m_g=6)
    em_2m_vs_4m_err = _safe_max([abs(em_red_m6["Z_EM_bos"] - zb_u6), abs(em_red_m6["Z_EM_ferm"] - zf_u6)], "c1_em_red")

    c1_passed = bool(
        unitary_red_err < 1e-13
        and broken_clifford_diff > 1e-2
        and b4_orbit_err < 1e-14
        and max_pi_fd_err < 1e-8
        and pi0_vs_d2v_err < 1e-13
        and b5_vs_16x64_diff < 1e-6
        and aniso_pi0_vs_d2v_err < 1e-13
        and em_2m_vs_4m_err < 1e-11
    )

    # --- C2: Exact Discrete Manton Wronskian Identity on Pure 1D Double-Well / Triple-Well ---
    # Exact 1D benchmark: V(u) = (1/2) u^2 (u^2 - 1)^2, minima at u = -1, 0, +1 (exact equal depth V=0!),
    # V''(0) = 1.0, discrete kappa = 2 asinh(0.5 / sqrt(K)).
    # Verify BOTH opposite-sign (u_L=-1, u_R=+1 -> repulsion E_int > 0) AND same-sign (u_L=+1, u_R=+1 -> attraction E_int < 0)!
    K_m = 0.50
    kappa_m = 2.0 * math.asinh(0.5 / math.sqrt(K_m))
    # Solve exact discrete half-wall on N=60 from u=0 to u=1
    def _solve_1d_bench(n_s: int, uL: float, uR: float, D_pin: int) -> tuple[float, np.ndarray, int, int]:
        K_f, _ = _build_1d_dirichlet_k_matrix(n_s, K_m, 0.0)
        K_ii = K_f[2:-2, 2:-2]
        n_i = n_s - 4
        wc = n_i // 2
        iL = wc - D_pin // 2
        iR = iL + D_pin
        free_m = np.ones(n_i, dtype=bool)
        free_m[iL] = False
        free_m[iR] = False
        fidx = np.where(free_m)[0]
        w_f = np.arange(n_s, dtype=np.float64) - 0.5 * (n_s - 1)
        u0 = 0.5 * uL * (1.0 - np.tanh((w_f + 0.5 * D_pin) / 1.5)) + 0.5 * uR * (1.0 + np.tanh((w_f - 0.5 * D_pin) / 1.5))
        xa = u0[2:-2].copy()
        xa[iL] = 0.5 * uL
        xa[iR] = 0.5 * uR
        b_bc = K_f[2:-2, :2] @ np.array([uL, uL]) + K_f[2:-2, -2:] @ np.array([uR, uR])
        xf = xa[fidx].copy()
        for _ in range(60):
            xc = xa.copy()
            xc[fidx] = xf
            v = 0.5 * (xc ** 2) * ((xc ** 2 - 1.0) ** 2)
            dv = xc * (xc ** 2 - 1.0) * (3.0 * xc ** 2 - 1.0)
            d2v = 15.0 * (xc ** 4) - 12.0 * (xc ** 2) + 1.0
            g = (K_ii @ xc + b_bc + dv)[fidx]
            if float(np.max(np.abs(g))) < 1e-13:
                break
            H = (K_ii + np.diag(d2v))[np.ix_(fidx, fidx)]
            ev, U = sla.eigh(H, check_finite=False)
            sh = max(0.0, -float(ev[0]) + 1e-4)
            xf = xf - (U @ ((U.T @ g) / (ev + sh)))
        xc = xa.copy()
        xc[fidx] = xf
        ph = np.concatenate(([uL, uL], xc, [uR, uR]))
        E = 0.5 * float(ph @ (K_f @ ph)) + float(np.sum(0.5 * (xc ** 2) * ((xc ** 2 - 1.0) ** 2)))
        return E, ph, iL + 2, iR + 2

    e_opp_24, ph_24, iL24, iR24 = _solve_1d_bench(80, -1.0, 1.0, 24)
    aL_b = float(ph_24[iL24 + 6]) * math.exp(kappa_m * 6)
    aR_b = float(ph_24[iR24 - 6]) * math.exp(kappa_m * 6)
    e_opp_10, _, _, _ = _solve_1d_bench(80, -1.0, 1.0, 10)
    e_opp_12, _, _, _ = _solve_1d_bench(80, -1.0, 1.0, 12)
    e_same_10, _, _, _ = _solve_1d_bench(80, 1.0, 1.0, 10)
    e_same_12, _, _, _ = _solve_1d_bench(80, 1.0, 1.0, 12)
    dE_opp_meas = e_opp_10 - e_opp_12
    dE_same_meas = e_same_10 - e_same_12
    dE_opp_pred_disc = -2.0 * K_m * math.sinh(kappa_m) * aL_b * aR_b * (math.exp(-10 * kappa_m) - math.exp(-12 * kappa_m))
    # Compare with wrong continuum rate m = 1/sqrt(K_m) (fails by > 30%!)
    m_c_b = 1.0 / math.sqrt(K_m)
    dE_opp_pred_cont = -2.0 * K_m * m_c_b * aL_b * aR_b * (math.exp(-10 * m_c_b) - math.exp(-12 * m_c_b))
    rel_err_disc = abs(dE_opp_meas - dE_opp_pred_disc) / abs(dE_opp_meas)
    rel_err_cont = abs(dE_opp_meas - dE_opp_pred_cont) / abs(dE_opp_meas)
    c2_passed = bool(
        dE_opp_meas > 0.0
        and dE_same_meas < 0.0
        and rel_err_disc < 0.03
        and rel_err_cont > 0.30
    )

    # --- C3: Paired U(1) Pure-Gauge PASS vs Broken-Diamagnetic MUST-FAIL on EM Stiffness (both stencils!) ---
    c3_cases: list[dict[str, Any]] = []
    c3_pure_vals: list[float] = []
    c3_brk_vals: list[float] = []
    for st_name in ("hop1", "paired"):
        p_c3 = specs["A1_stiff_asym_eqp"] if st_name == "hop1" else specs["A1_stiff_paired_eqp"]
        res_tr = eval_homogeneous_em_stiffness(0.0, p_c3, st_name, m_grid=8, mode="transverse")
        res_pg = eval_homogeneous_em_stiffness(0.0, p_c3, st_name, m_grid=8, mode="pure_gauge")
        res_bk = eval_homogeneous_em_stiffness(0.0, p_c3, st_name, m_grid=8, mode="broken_diamagnetic")
        zp = _safe_max([abs(res_pg["Z_EM_bos"]), abs(res_pg["Z_EM_ferm"])], f"c3_pg_{st_name}")
        zb = _safe_min([abs(res_bk["Z_EM_bos"]), abs(res_bk["Z_EM_ferm"])], f"c3_bk_{st_name}")
        c3_pure_vals.append(zp)
        c3_brk_vals.append(zb)
        c3_cases.append(
            {
                "stencil": st_name,
                "m_grid": 8,
                "Z_transverse_bos": res_tr["Z_EM_bos"],
                "Z_transverse_ferm": res_tr["Z_EM_ferm"],
                "Z_transverse_tot": res_tr["Z_EM_tot"],
                "max_abs_Z_pure_gauge": zp,
                "min_abs_Z_broken_diamagnetic": zb,
                "broken_over_pure_ratio": zb / max(zp, 1e-16),
                "evenness_err": _safe_max([res_tr["evenness_err"], res_pg["evenness_err"], res_bk["evenness_err"]], f"c3_ev_{st_name}"),
                "positive_definite": bool(res_tr["min_lambda"] > 0.0 and res_pg["min_lambda"] > 0.0 and res_bk["min_lambda"] > 0.0),
                "min_lambda": _safe_min([res_tr["min_lambda"], res_pg["min_lambda"], res_bk["min_lambda"]], f"c3_lm_{st_name}"),
            }
        )
    c3_max_pure = _safe_max(c3_pure_vals, "c3_max_pure")
    c3_min_brk = _safe_min(c3_brk_vals, "c3_min_brk")
    c3_ratio = c3_min_brk / max(c3_max_pure, 1e-16)
    c3_passed = bool(
        all(r["positive_definite"] for r in c3_cases)
        and c3_max_pure < 1e-11
        and c3_min_brk > 1e-5
        and c3_ratio > 1e6
    )

    # --- C4: Kaplan Chiral Domain-Wall Zero-Mode PASS (kink) vs Constant-Mass MUST-FAIL Control ---
    w_c4 = np.arange(48, dtype=np.float64) - 23.5
    phi_kink = 2.0 * np.tanh(w_c4 / 2.0)
    phi_const = np.full(48, 2.0, dtype=np.float64)
    ch_kink = eval_chiral_dirac_slab_spectrum(phi_kink, p_ref, "hop1")["kaplan_topological_chiral_probe"]
    ch_const = eval_chiral_dirac_slab_spectrum(phi_const, p_ref, "hop1")["kaplan_topological_chiral_probe"]
    c4_passed = bool(
        ch_kink["E0"] < 1e-5
        and abs(ch_kink["chirality_expectation"]) > 0.999
        and ch_kink["localized_bound_mode"] is True
        and ch_const["E0"] > 0.45
        and ch_const["localized_bound_mode"] is False
    )

    return {
        "C1_algebra_and_fd_hessian": {
            "passed": c1_passed,
            "unitary_8N_vs_4N_max_abs_diff": unitary_red_err,
            "broken_clifford_must_fail_diff": broken_clifford_diff,
            "b4_orbit_vs_full_M6_abs_diff": b4_orbit_err,
            "bloch_Pi_vs_realspace_FD_max_abs_diff": max_pi_fd_err,
            "bloch_Pi_0_vs_d2V_abs_diff": pi0_vs_d2v_err,
            "b5_vs_16x64_finite_size_diff": b5_vs_16x64_diff,
            "aniso_Pi_0_vs_d2V_abs_diff": aniso_pi0_vs_d2v_err,
            "em_2m_vs_4m_abs_diff": em_2m_vs_4m_err,
        },
        "C2_discrete_manton_wronskian": {
            "passed": c2_passed,
            "K_bench": K_m,
            "kappa_disc": kappa_m,
            "m_cont": m_c_b,
            "A_L": aL_b,
            "A_R": aR_b,
            "dE_opp_measured": dE_opp_meas,
            "dE_opp_pred_discrete": dE_opp_pred_disc,
            "dE_opp_pred_continuum": dE_opp_pred_cont,
            "rel_err_discrete": rel_err_disc,
            "rel_err_continuum": rel_err_cont,
            "dE_same_sign_measured": dE_same_meas,
            "same_sign_attractive": bool(dE_same_meas < 0.0),
        },
        "C3_em_pure_gauge_vs_broken_diamagnetic": {
            "passed": c3_passed,
            "n_cases": len(c3_cases),
            "max_abs_Z_pure_gauge": c3_max_pure,
            "min_abs_Z_broken_diamagnetic": c3_min_brk,
            "broken_over_pure_ratio": c3_ratio,
            "cases": c3_cases,
        },
        "C4_chiral_kink_vs_constant_mass": {
            "passed": c4_passed,
            "kink_E0": ch_kink["E0"],
            "kink_chirality": ch_kink["chirality_expectation"],
            "kink_slab_prob": ch_kink["slab_core_prob_fraction"],
            "kink_localized": ch_kink["localized_bound_mode"],
            "kink_open_edge_zero_modes": ch_kink["n_open_edge_zero_modes"],
            "const_E0": ch_const["E0"],
            "const_localized": ch_const["localized_bound_mode"],
        },
    }


# ---------------------------------------------------------------------------
# Section 8: Anchored Manifest, Stdout Renderer, & R1-Hardened Validator
# ---------------------------------------------------------------------------

def _protocol_dict() -> dict[str, Any]:
    return {
        "script_version": SCRIPT_VERSION,
        "h_pitch": H_PITCH,
        "a_cut": A_CUT,
        "r_W": R_W,
        "ell_W": ELL_W,
        "c_W": C_W,
        "m0_base": M0_BASE,
        "p_sat": P_SAT,
        "c_inf": C_INF,
        "y_ferm": Y_FERM,
        "m_perp_prod": M_PERP_PROD,
        "m_w_kernel": M_W_KERNEL,
        "m_perp_exact_slab": M_PERP_EXACT_SLAB,
        "n_w_slab": N_W_SLAB,
        "n_w_slab_large": N_W_SLAB_LARGE,
        "n_w_exact_trace": N_W_EXACT_TRACE,
        "m_em_grid": M_EM_GRID,
        "candidate_keys": list(CANDIDATE_KEYS),
        "exact_trace_keys": list(EXACT_TRACE_KEYS),
        "box_conv_keys": list(BOX_CONV_KEYS),
        "em_stiffness_keys": list(EM_STIFFNESS_KEYS),
    }


def derive_anchored_manifest(payload: dict[str, Any], results_payload_sha256: str) -> dict[str, Any]:
    """Derive canonical anchored manifest binding every candidate record & control digest."""
    cand_anchors: dict[str, Any] = {}
    for ckey in sorted(payload["candidates"].keys()):
        rec = payload["candidates"][ckey]
        cand_anchors[ckey] = {
            "candidate_key": rec["candidate_key"],
            "verdict": rec["verdict"],
            "stencil": rec["params"]["stencil"],
            "coupling_mode": rec["params"]["coupling_mode"],
            "record_sha256": _canonical_payload_sha256(rec),
        }
    return {
        "script_version": SCRIPT_VERSION,
        "results_payload_sha256": results_payload_sha256,
        "script_sha256": payload["metadata"]["script_sha256"],
        "protocol_sha256": _canonical_payload_sha256(payload["metadata"]["protocol"]),
        "controls_sha256": _canonical_payload_sha256(payload["controls"]),
        "n_candidates": len(cand_anchors),
        "candidates": cand_anchors,
    }


def render_stdout_summary(payload: dict[str, Any], payload_sha: str, manifest_sha: str) -> str:
    lines: list[str] = []
    meta = payload["metadata"]
    ctrls = payload["controls"]
    lines.append(f"=== Probe 59A ({SCRIPT_VERSION}) — Frontier A Discrete Grain-Wall Mechanism Showdown ===")
    lines.append(f"payload_sha256  : {payload_sha}")
    lines.append(f"manifest_sha256 : {manifest_sha} (candidates={len(payload['candidates'])})")
    lines.append(f"script_sha256   : {meta['script_sha256']}")
    c1 = ctrls["C1_algebra_and_fd_hessian"]
    c2 = ctrls["C2_discrete_manton_wronskian"]
    c3 = ctrls["C3_em_pure_gauge_vs_broken_diamagnetic"]
    c4 = ctrls["C4_chiral_kink_vs_constant_mass"]
    lines.append(
        f"controls        : C1(passed={c1['passed']}, red={c1['unitary_8N_vs_4N_max_abs_diff']:.2e}, "
        f"brk={c1['broken_clifford_must_fail_diff']:.2e}, fdPi={c1['bloch_Pi_vs_realspace_FD_max_abs_diff']:.2e})"
    )
    lines.append(
        f"                  C2(passed={c2['passed']}, disc_err={100*c2['rel_err_discrete']:.2f}%, "
        f"cont_err={100*c2['rel_err_continuum']:.2f}%, same_attr={c2['same_sign_attractive']})"
    )
    lines.append(
        f"                  C3(passed={c3['passed']}, pure={c3['max_abs_Z_pure_gauge']:.2e}, "
        f"brk/pure={c3['broken_over_pure_ratio']:.2e}) | "
        f"C4(passed={c4['passed']}, kink_E0={c4['kink_E0']:.2e}, chi={c4['kink_chirality']:+.4f}, const_E0={c4['const_E0']:.3f})"
    )
    lines.append("")
    lines.append("--- Candidate & Control Showdown Summary (Gates W1-W5) ---")
    for ckey in CANDIDATE_KEYS:
        rec = payload["candidates"][ckey]
        w1 = rec["gate_W1_phases"]
        w2 = rec["gate_W2_neutral_kernel"]
        w3 = rec["gate_W3_slab_mechanics"]
        w4 = rec["gate_W4_excitations"]
        k_w8 = w2["kappa_eff_at_w8"]
        k_str = f"{k_w8:.4f}" if k_w8 is not None else "   nan"
        dyn = w3.get("slab_dynamics")
        if isinstance(dyn, dict):
            d_str = f"D*={dyn['slab_width_D_star']:6.2f} E={dyn['E_wall']:+.5f} trPD={str(dyn['transverse_positive_definite']):5s}"
        elif w3.get("regime") == "flat_space_unequal_pressure_drift_diagnostic":
            d_str = f"drift={w3['drifted_wall_center_shift_pitches']:+6.2f} kWarp={w3['estimated_5d_warp_rate_for_balance']:.4f}"
        elif w3.get("regime") == "pure_1loop_zero_bare_stiffness":
            d_str = f"Z_1L={w3['Z_1loop_induced']:.5f} (pure-1L)"
        else:
            d_str = "no_3phase_slab"
        ch_str = f"chiral={w4.get('passed_W4_chiral')}" if w4.get("executed") else "chiral=N/A"
        lines.append(
            f"  {ckey:22s} | W1={str(w1['passed_W1']):5s} (n={w1['n_local_minima']}) | "
            f"W2(k8={k_str}, flips={w2['G_sign_flips_w1_to_16']:2d}) | {d_str:34s} | {ch_str:12s} | {rec['verdict']}"
        )

    lines.append("")
    lines.append("--- Highlighted Mechanics & Excitation Measurements ---")
    for ckey in ("A1_stiff_asym_eqp", "A1_stiff_paired_eqp", "A3b_biharm_pos", "A3b_samesign"):
        rec = payload["candidates"][ckey]
        w2 = rec["gate_W2_neutral_kernel"]
        w3 = rec["gate_W3_slab_mechanics"]
        w4 = rec["gate_W4_excitations"]
        dyn = w3["slab_dynamics"]
        bs = dyn["breathing_split"]
        lines.append(
            f"  {ckey}: D*={dyn['slab_width_D_star']:.4f}, E={dyn['E_wall']:+.6f}, "
            f"ev0=({dyn['lowest_4_hess_eigs'][0]:.2e}, {dyn['lowest_4_hess_eigs'][1]:.2e}), "
            f"tail={w2['tail_classification']}, k_w8={w2['kappa_eff_at_w8']:.4f}"
        )
        if bs.get("defined"):
            sp05 = bs["by_k_par"]["0.050"]
            opp_p = sp05["opp_trans_projected_retained_fraction"]
            opp_r = sp05["opp_raw_retained_fraction"]
            tog_0 = sp05["tog_retained_fraction_vs_0"]
            m0_c = bs["mode0_C0_fraction_in_raw_opposite_load"]
            lines.append(
                f"    breathing@kp=0.05: opp_proj={100*opp_p:.2f}% (raw={100*opp_r:.2f}%, m0_contam={100*m0_c:.1f}%), "
                f"tog(vs 0)={100*tog_0:.2f}%, m1_pure={100*sp05['mode1_pure_retention']:.2f}%"
            )
        if w3.get("manton_pre_slab_check"):
            mc = w3["manton_pre_slab_check"]
            dp_s = f"{mc['D_star_manton_pred']:.3f}" if mc["D_star_manton_pred"] is not None else "None"
            re_s = f"{100*mc['D_star_manton_rel_err']:.2f}%" if mc.get("D_star_manton_rel_err") is not None else "N/A"
            lines.append(
                f"    Manton pre-slab: A_L={mc['A_L_at_D24']:+.4f}, A_R={mc['A_R_at_D24']:+.4f}, "
                f"D*_pred={dp_s} (rel_err={re_s}), asymp_signs={mc['asymptotic_force_signs_matched']}, max_g={mc['max_constrained_free_grad']:.2e}"
            )
        if w3.get("exact_inhomogeneous_5d_trace"):
            ex = w3["exact_inhomogeneous_5d_trace"]
            lines.append(
                f"    Exact 5D 1-loop fixed-profile bracket (zero LDA, N_w={ex['n_w']}): min@D={ex['min_at_D']}, "
                f"interior={ex['has_interior_minimum']}, crop_ok={ex['crop_preserves_interior_bracket']} "
                f"(min_bar={ex['exact_min_endpoint_barrier']:.2e}, crop_diff={ex['crop_vs_full_E_lda_max_abs_diff']:.2e}), "
                f"rep@8={ex['F_exact_at_D8_repulsive']}, rise12_14={ex['exact_right_wall_rising_D12_to_D14']}"
            )
        if w4.get("executed"):
            bm = w4["chiral_dirac"]["bulk_multiplet_dirac"]
            kap = w4["chiral_dirac"]["kaplan_topological_chiral_probe"]
            dbl = w4["chiral_dirac"]["massless_anticommuting_doublet_probe"]
            em = w4.get("em_stiffness_1loop")
            em_s = (
                f"Z_EM(slab/L,R)=({em['Z_EM_slab_over_bulk_L']:.2f}x, {em['Z_EM_slab_over_bulk_R']:.2f}x), "
                f"bulk_Z>0={em['bulk_Z_EM_nonzero_perturbative_1loop']}"
                if em is not None
                else "EM=N/A"
            )
            lines.append(
                f"    W4 Dirac/EM: bulk_mult E0={bm['E0']:.4f} (gap={bm['bulk_gap_L']:.3f}/{bm['bulk_gap_R']:.3f}, "
                f"slab={100*bm['slab_core_prob_fraction']:.1f}%), Kaplan_SVD E0={kap['E0']:.2e} (chi={kap['chirality_expectation']:+.1f}, "
                f"edge0={kap['n_open_edge_zero_modes']}, Wpi={kap['kaplan_wilson_threshold_cW_bpi2']:.3f}), dbl E0={dbl['E0']:.2e} | {em_s}"
            )
    return "\n".join(lines) + "\n"


def validate_archive(
    doc: Any,
    *,
    manifest_doc: Any = None,
    manifest_was_supplied: bool = False,
    stdout_text: str | None = None,
    stdout_was_supplied: bool = False,
    replay_mode: str = "none",
    script_path: pathlib.Path = pathlib.Path(__file__),
) -> tuple[bool, list[str], dict[str, Any]]:
    """
    R2-Hardened standalone archive validator closing every Codex R1 finding (H3, H4, M6, L2):
      - Rejects invalid replay_mode, non-dict payloads/manifests, non-finite/stringified NaN,
        Python bool/int protocol coercion (True == 1.0), and intermediate overflow.
      - Enforces a canonical mandatory execution & measurement schema derived strictly from
        each candidate key (zero optionality/skipped-gate bypasses).
      - Binds solved g_odd & W1 minima offline via direct 1-millisecond V_1L evaluation on
        exact 5D B_5 orbits (rejecting g_odd tampering and cross-candidate record transplants).
      - Reconciles every C1-C4 control bound (strict inequalities matching producer), W1-W4
        spectra/probabilities/chiralities/grids/residuals/EM sums, stdout summary bytes, and
        all 12 verdicts.
      - Performs full recursive scientific record comparison across controls + replayed
        candidates during live replay (stripping ONLY wall_seconds telemetry).
    """
    errors: list[str] = []
    report: dict[str, Any] = {"replay_mode": replay_mode, "replayed_keys": []}

    try:
        if replay_mode not in ("none", "stratified", "full"):
            return False, [f"invalid replay_mode: {replay_mode!r}"], report
        if not isinstance(doc, dict):
            return False, ["top-level results document must be a JSON object"], report
        if manifest_was_supplied and not isinstance(manifest_doc, dict):
            return False, ["explicitly supplied manifest must be a non-null JSON object"], report
        if stdout_was_supplied and not isinstance(stdout_text, str):
            return False, ["explicitly supplied stdout must be a string"], report
        _check_finite_strict(doc, "doc")
        if manifest_doc is not None:
            _check_finite_strict(manifest_doc, "manifest_doc")

        if "payload" not in doc or not isinstance(doc["payload"], dict):
            return False, ["missing or non-dict payload"], report
        payload = doc["payload"]
        actual_psha = _canonical_payload_sha256(payload)
        if doc.get("payload_sha256") != actual_psha:
            errors.append(f"payload_sha256 mismatch: stored={doc.get('payload_sha256')}, actual={actual_psha}")

        meta = payload.get("metadata")
        if not isinstance(meta, dict):
            return False, errors + ["missing or non-dict metadata"], report

        if not script_path.is_file():
            errors.append(f"script_path does not exist: {script_path}")
            live_script_sha = None
        else:
            live_script_sha = _sha256_file(script_path)
            if meta.get("script_sha256") != live_script_sha:
                errors.append("metadata.script_sha256 differs from live script SHA-256")

        if meta.get("script_version") != SCRIPT_VERSION:
            errors.append(f"metadata.script_version mismatch: {meta.get('script_version')!r}")
        if not _exact_json_equal(meta.get("protocol"), _protocol_dict()):
            errors.append("metadata.protocol does not match frozen protocol constants (type-strict)")

        # Manifest anchoring check
        derived_man = derive_anchored_manifest(payload, actual_psha)
        derived_msha = _canonical_payload_sha256(derived_man)
        if manifest_doc is not None:
            mp = manifest_doc.get("manifest_payload")
            if not isinstance(mp, dict):
                errors.append("manifest missing dict manifest_payload")
            else:
                if manifest_doc.get("manifest_payload_sha256") != _canonical_payload_sha256(mp):
                    errors.append("manifest_payload_sha256 mismatch inside manifest file")
                if mp.get("results_payload_sha256") != actual_psha:
                    errors.append("manifest results_payload_sha256 does not match results payload_sha256")
                if not _exact_json_equal(mp, derived_man):
                    errors.append("manifest_payload differs from independently derived anchored manifest")

        # Validate controls C1-C4 (strict inequalities matching producer!)
        ctrls = payload.get("controls")
        if not isinstance(ctrls, dict):
            errors.append("missing controls dict")
        else:
            expected_ctrl_keys = {
                "C1_algebra_and_fd_hessian",
                "C2_discrete_manton_wronskian",
                "C3_em_pure_gauge_vs_broken_diamagnetic",
                "C4_chiral_kink_vs_constant_mass",
            }
            if set(ctrls.keys()) != expected_ctrl_keys:
                errors.append(f"controls key set mismatch: {sorted(ctrls.keys())}")
            else:
                c1 = ctrls["C1_algebra_and_fd_hessian"]
                if _require_bool(c1.get("passed"), "c1.passed") is not True:
                    errors.append("C1 passed != True")
                if not (_require_nonneg_float(c1.get("unitary_8N_vs_4N_max_abs_diff"), "c1.red") < 1e-13):
                    errors.append("C1 unitary_8N_vs_4N_max_abs_diff >= 1e-13")
                if not (_require_nonneg_float(c1.get("broken_clifford_must_fail_diff"), "c1.brk") > 1e-2):
                    errors.append("C1 broken_clifford_must_fail_diff <= 1e-2")
                if not (_require_nonneg_float(c1.get("b4_orbit_vs_full_M6_abs_diff"), "c1.b4") < 1e-14):
                    errors.append("C1 b4_orbit_vs_full_M6_abs_diff >= 1e-14")
                if not (_require_nonneg_float(c1.get("bloch_Pi_vs_realspace_FD_max_abs_diff"), "c1.fdpi") < 1e-8):
                    errors.append("C1 bloch_Pi_vs_realspace_FD_max_abs_diff >= 1e-8")
                if not (_require_nonneg_float(c1.get("bloch_Pi_0_vs_d2V_abs_diff"), "c1.pi0") < 1e-13):
                    errors.append("C1 bloch_Pi_0_vs_d2V_abs_diff >= 1e-13")
                if not (_require_nonneg_float(c1.get("b5_vs_16x64_finite_size_diff"), "c1.b5fs") < 1e-6):
                    errors.append("C1 b5_vs_16x64_finite_size_diff >= 1e-6")
                if not (_require_nonneg_float(c1.get("aniso_Pi_0_vs_d2V_abs_diff"), "c1.aniso_pi0") < 1e-13):
                    errors.append("C1 aniso_Pi_0_vs_d2V_abs_diff >= 1e-13")
                if not (_require_nonneg_float(c1.get("em_2m_vs_4m_abs_diff"), "c1.em_red") < 1e-11):
                    errors.append("C1 em_2m_vs_4m_abs_diff >= 1e-11")

                c2 = ctrls["C2_discrete_manton_wronskian"]
                if _require_bool(c2.get("passed"), "c2.passed") is not True:
                    errors.append("C2 passed != True")
                if abs(_require_finite_float(c2.get("K_bench"), "c2.K_bench") - 0.5) > 1e-15:
                    errors.append("C2 K_bench must equal 0.5")
                exp_km = 2.0 * math.asinh(0.5 / math.sqrt(0.5))
                if abs(_require_finite_float(c2.get("kappa_disc"), "c2.kappa") - exp_km) > 1e-14:
                    errors.append("C2 kappa_disc inconsistent with K_bench=0.5")
                if abs(_require_finite_float(c2.get("m_cont"), "c2.m_cont") - math.sqrt(2.0)) > 1e-14:
                    errors.append("C2 m_cont inconsistent with K_bench=0.5")
                dE_om = _require_finite_float(c2.get("dE_opp_measured"), "c2.dE_opp")
                dE_pd = _require_finite_float(c2.get("dE_opp_pred_discrete"), "c2.dE_pd")
                dE_pc = _require_finite_float(c2.get("dE_opp_pred_continuum"), "c2.dE_pc")
                if dE_om <= 0.0:
                    errors.append("C2 dE_opp_measured must be > 0")
                if _require_finite_float(c2.get("dE_same_sign_measured"), "c2.dE_same") >= 0.0:
                    errors.append("C2 dE_same_sign_measured must be < 0")
                if _require_bool(c2.get("same_sign_attractive"), "c2.same_attr") is not True:
                    errors.append("C2 same_sign_attractive != True")
                rd_val = _require_nonneg_float(c2.get("rel_err_discrete"), "c2.rel_disc")
                rc_val = _require_nonneg_float(c2.get("rel_err_continuum"), "c2.rel_cont")
                if not (rd_val < 0.03) or abs(rd_val - _safe_div(abs(dE_om - dE_pd), abs(dE_om), "c2.rd")) > 1e-12:
                    errors.append("C2 rel_err_discrete inconsistent or >= 0.03")
                if not (rc_val > 0.30) or abs(rc_val - _safe_div(abs(dE_om - dE_pc), abs(dE_om), "c2.rc")) > 1e-12:
                    errors.append("C2 rel_err_continuum inconsistent or <= 0.30")

                c3 = ctrls["C3_em_pure_gauge_vs_broken_diamagnetic"]
                if _require_bool(c3.get("passed"), "c3.passed") is not True:
                    errors.append("C3 passed != True")
                c3_rows = c3.get("cases")
                if not isinstance(c3_rows, list) or len(c3_rows) != 2 or c3.get("n_cases") != 2:
                    errors.append("C3 cases must have exactly 2 rows (hop1, paired)")
                else:
                    got_st = set()
                    p_re, b_re = [], []
                    for row in c3_rows:
                        st_n = row.get("stencil")
                        got_st.add(st_n)
                        if _require_strict_int(row.get("m_grid"), f"c3.{st_n}.m_grid", lower=8, upper=8) != 8:
                            errors.append(f"C3 unexpected m_grid on {st_n}")
                        if _require_bool(row.get("positive_definite"), f"c3.{st_n}.pos") is not True:
                            errors.append(f"C3 positive_definite != True on {st_n}")
                        if _require_finite_float(row.get("min_lambda"), f"c3.{st_n}.lmin") <= 0.0:
                            errors.append(f"C3 min_lambda <= 0 on {st_n}")
                        zb_t = _require_finite_float(row.get("Z_transverse_bos"), f"c3.{st_n}.zb")
                        zf_t = _require_finite_float(row.get("Z_transverse_ferm"), f"c3.{st_n}.zf")
                        zt_t = _require_finite_float(row.get("Z_transverse_tot"), f"c3.{st_n}.zt")
                        if abs(zt_t - (zb_t + zf_t)) > 1e-13 * (1.0 + abs(zt_t)):
                            errors.append(f"C3 Z_transverse sum mismatch on {st_n}")
                        zp = _require_nonneg_float(row.get("max_abs_Z_pure_gauge"), f"c3.{st_n}.pure")
                        zb = _require_nonneg_float(row.get("min_abs_Z_broken_diamagnetic"), f"c3.{st_n}.brk")
                        if not (zp < 1e-11):
                            errors.append(f"C3 pure_gauge >= 1e-11 on {st_n}: {zp}")
                        if not (zb > 1e-5):
                            errors.append(f"C3 broken_diamagnetic <= 1e-5 on {st_n}: {zb}")
                        rat = _require_nonneg_float(row.get("broken_over_pure_ratio"), f"c3.{st_n}.rat")
                        if abs(rat - _safe_div(zb, max(zp, 1e-16), f"c3.{st_n}.rat")) > 1e-9 * max(1.0, rat):
                            errors.append(f"C3 row ratio mismatch on {st_n}")
                        if not (_require_nonneg_float(row.get("evenness_err"), f"c3.{st_n}.ev") < 1e-13):
                            errors.append(f"C3 evenness_err >= 1e-13 on {st_n}")
                        p_re.append(zp)
                        b_re.append(zb)
                    if got_st != {"hop1", "paired"}:
                        errors.append(f"C3 stencil coverage mismatch: {got_st}")
                    mp_re = _safe_max(p_re, "c3_p_re")
                    mb_re = _safe_min(b_re, "c3_b_re")
                    rat_re = _safe_div(mb_re, max(mp_re, 1e-16), "c3_rat_re")
                    if abs(_require_nonneg_float(c3.get("max_abs_Z_pure_gauge"), "c3.mp") - mp_re) > 1e-15 or not (mp_re < 1e-11):
                        errors.append("C3 max_abs_Z_pure_gauge inconsistent or >= 1e-11")
                    if abs(_require_nonneg_float(c3.get("min_abs_Z_broken_diamagnetic"), "c3.mb") - mb_re) > 1e-15:
                        errors.append("C3 min_abs_Z_broken_diamagnetic inconsistent with cases")
                    if abs(_require_nonneg_float(c3.get("broken_over_pure_ratio"), "c3.rat") - rat_re) > 1e-9 * max(1.0, rat_re) or not (rat_re > 1e6):
                        errors.append("C3 broken_over_pure_ratio inconsistent or <= 1e6")

                c4 = ctrls["C4_chiral_kink_vs_constant_mass"]
                if _require_bool(c4.get("passed"), "c4.passed") is not True:
                    errors.append("C4 passed != True")
                if not (_require_nonneg_float(c4.get("kink_E0"), "c4.kink_E0") < 1e-5):
                    errors.append("C4 kink_E0 >= 1e-5")
                c4_chi = _require_finite_float(c4.get("kink_chirality"), "c4.chi")
                if abs(c4_chi) > 1.0 + 1e-12 or abs(c4_chi) <= 0.999:
                    errors.append(f"C4 kink_chirality out of valid range: {c4_chi}")
                c4_prob = _require_nonneg_float(c4.get("kink_slab_prob"), "c4.prob", 1.0 + 1e-12)
                if c4_prob <= 0.90:
                    errors.append(f"C4 kink_slab_prob too small: {c4_prob}")
                _require_strict_int(c4.get("kink_open_edge_zero_modes"), "c4.edge0", lower=0, upper=6)
                if _require_bool(c4.get("kink_localized"), "c4.kloc") is not True:
                    errors.append("C4 kink_localized != True")
                if _require_finite_float(c4.get("const_E0"), "c4.cE0") <= 0.45:
                    errors.append("C4 const_E0 <= 0.45")
                if _require_bool(c4.get("const_localized"), "c4.cloc") is not False:
                    errors.append("C4 const_localized != False")

        # Build fast 5D B_5 meshes for offline 1ms V_1L binding of solved g_odd & W1 minima (Codex R1 H4!)
        mesh_b5_h1 = build_5d_homogeneous_mesh(M_PERP_PROD, 4, "hop1")
        mesh_b5_pr = build_5d_homogeneous_mesh(M_PERP_PROD, 4, "paired")

        # Validate all 12 canonical candidate & MUST-FAIL records with mandatory execution/measurement schema (Codex R1 H3/H4/M6)
        cands = payload.get("candidates")
        if not isinstance(cands, dict) or set(cands.keys()) != set(CANDIDATE_KEYS):
            errors.append(f"candidates key set mismatch: got {sorted(cands.keys()) if isinstance(cands, dict) else None}")
        else:
            # (cm, stencil, neutral_bare_st, bc, is_mf, m0, csat, psat, cinf, yf, af, c2, c4, g_odd_fixed_or_None)
            expected_meta_by_key = {
                "A1_pure1L": ("split", "hop1", "hop1", "opposite_sign", False, M0_BASE, 3.8, P_SAT, C_INF, Y_FERM, 0.05, 0.0, 0.0, 0.0),
                "A1_stiff_asym_raw": ("split", "hop1", "hop1", "opposite_sign", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.25, 0.0, 0.0),
                "A1_stiff_asym_eqp": ("split", "hop1", "hop1", "opposite_sign", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.25, 0.0, None),
                "A1_stiff_paired_same_c": ("split", "paired", "hop1", "opposite_sign", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.25, 0.0, None),
                "A1_stiff_paired_eqp": ("split", "paired", "hop1", "opposite_sign", False, M0_BASE, 0.65, P_SAT, C_INF, Y_FERM, 0.05, 0.25, 0.0, None),
                "A2_bond_aniso": ("aniso", "hop1", "hop1", "opposite_sign", False, 0.25, 0.0, P_SAT, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
                "A3a_lifshitz_neg": ("split", "hop1", "hop1", "opposite_sign", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, -0.04, 0.15, None),
                "A3b_biharm_pos": ("split", "hop1", "hop1", "opposite_sign", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.05, 0.25, None),
                "A3b_samesign": ("split", "hop1", "hop1", "same_sign_R", False, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.05, 0.25, None),
                "MF1_sym_partner": ("split", "hop1", "hop1", "opposite_sign", True, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.0, 0.25, 0.0, 0.0),
                "MF2_same_sign_1hop": ("split", "hop1", "hop1", "same_sign_R", True, M0_BASE, 4.0, P_SAT, C_INF, Y_FERM, 0.05, 0.25, 0.0, None),
                "MF3_locked_mass": ("locked", "hop1", "hop1", "opposite_sign", True, M0_BASE, 0.0, P_SAT, 0.0, 0.0, 1.0, 0.25, 0.0, 0.0),
            }
            # Canonical mandatory gate/measurement schema derived strictly from candidate key (Codex R1 H3!):
            # (w3_exec, w3_regime, needs_manton, needs_breathing, w4_exec)
            mandatory_schema_by_key = {
                "A1_pure1L": (True, "pure_1loop_zero_bare_stiffness", False, False, False),
                "A1_stiff_asym_raw": (True, "flat_space_unequal_pressure_drift_diagnostic", False, False, False),
                "A1_stiff_asym_eqp": (True, "stationary_equal_pressure_discrete_slab", True, True, True),
                "A1_stiff_paired_same_c": (False, None, False, False, False),
                "A1_stiff_paired_eqp": (True, "stationary_equal_pressure_discrete_slab", True, True, True),
                "A2_bond_aniso": (False, None, False, False, False),
                "A3a_lifshitz_neg": (True, "stationary_equal_pressure_discrete_slab", False, False, False),
                "A3b_biharm_pos": (True, "stationary_equal_pressure_discrete_slab", False, True, True),
                "A3b_samesign": (True, "stationary_equal_pressure_discrete_slab", False, True, True),
                "MF1_sym_partner": (True, "stationary_equal_pressure_discrete_slab", True, True, True),
                "MF2_same_sign_1hop": (True, "stationary_equal_pressure_discrete_slab", True, False, False),
                "MF3_locked_mass": (False, None, False, False, False),
            }

            for ckey in CANDIDATE_KEYS:
                rec = cands[ckey]
                if rec.get("candidate_key") != ckey:
                    errors.append(f"candidate_key mismatch inside {ckey}: {rec.get('candidate_key')}")
                pr = rec.get("params", {})
                (
                    exp_cm, exp_st, exp_nbst, exp_bc, exp_mf, exp_m0, exp_csat, exp_psat,
                    exp_cinf, exp_yf, exp_af, exp_c2, exp_c4, exp_godd,
                ) = expected_meta_by_key[ckey]
                exp_w3_ex, exp_w3_reg, needs_manton, needs_breath, exp_w4_ex = mandatory_schema_by_key[ckey]
                if (
                    pr.get("coupling_mode") != exp_cm
                    or pr.get("stencil") != exp_st
                    or pr.get("neutral_bare_stencil") != exp_nbst
                    or pr.get("wall_bc_mode") != exp_bc
                    or pr.get("is_must_fail_control") is not exp_mf
                    or abs(_require_finite_float(pr.get("m0"), f"{ckey}.m0") - exp_m0) > 1e-15
                    or abs(_require_finite_float(pr.get("c_sat"), f"{ckey}.csat") - exp_csat) > 1e-15
                    or abs(_require_finite_float(pr.get("p_sat"), f"{ckey}.psat") - exp_psat) > 1e-15
                    or abs(_require_finite_float(pr.get("c_inf"), f"{ckey}.cinf") - exp_cinf) > 1e-15
                    or abs(_require_finite_float(pr.get("y_f"), f"{ckey}.yf") - exp_yf) > 1e-15
                    or abs(_require_finite_float(pr.get("alpha_f"), f"{ckey}.af") - exp_af) > 1e-15
                    or abs(_require_finite_float(pr.get("c2_bare"), f"{ckey}.c2") - exp_c2) > 1e-15
                    or abs(_require_finite_float(pr.get("c4_bare"), f"{ckey}.c4") - exp_c4) > 1e-15
                ):
                    errors.append(f"canonical parameter binding mismatch on {ckey}")
                g_val_p = _require_finite_float(pr.get("g_odd"), f"{ckey}.g_odd")
                if exp_godd is not None and abs(g_val_p - exp_godd) > 1e-15:
                    errors.append(f"{ckey} g_odd mismatch: got {g_val_p}, expected {exp_godd}")

                w1 = rec["gate_W1_phases"]
                w2 = rec["gate_W2_neutral_kernel"]
                w3 = rec["gate_W3_slab_mechanics"]
                w4 = rec["gate_W4_excitations"]

                # W1 element-level & direct V_1L binding (closes g_odd=99, [None,None,None], & transplanted W1!)
                n_min = _require_strict_int(w1.get("n_local_minima"), f"{ckey}.w1.n", lower=0, upper=10)
                mins_list = w1.get("minima")
                if not isinstance(mins_list, list) or len(mins_list) != n_min:
                    errors.append(f"{ckey} w1 minima length mismatch")
                else:
                    prev_phi = -float("inf")
                    for mi_idx, m_row in enumerate(mins_list):
                        if not isinstance(m_row, dict):
                            errors.append(f"{ckey} w1.minima[{mi_idx}] is not a dict")
                            continue
                        mp_v = _require_finite_float(m_row.get("phi"), f"{ckey}.w1.min[{mi_idx}].phi")
                        mv_v = _require_finite_float(m_row.get("V"), f"{ckey}.w1.min[{mi_idx}].V")
                        mdv_v = _require_finite_float(m_row.get("dV"), f"{ckey}.w1.min[{mi_idx}].dV")
                        md2_v = _require_finite_float(m_row.get("d2V"), f"{ckey}.w1.min[{mi_idx}].d2V")
                        if mp_v <= prev_phi:
                            errors.append(f"{ckey} w1.minima not strictly sorted at {mi_idx}")
                        prev_phi = mp_v
                        if abs(mdv_v) > 1e-6 or md2_v <= 0.0:
                            errors.append(f"{ckey} w1.minima[{mi_idx}] not a valid local minimum (dV={mdv_v}, d2V={md2_v})")
                        # Direct 1ms physics check against exact V_1L(phi, params) on isotropic B_5 mesh!
                        if exp_cm in ("split", "locked"):
                            m_b5_use = mesh_b5_pr if exp_st == "paired" else mesh_b5_h1
                            vc, dvc, d2vc = eval_V_1L_vec(np.array([mp_v]), pr, m_b5_use)
                            if (
                                abs(float(vc[0]) - mv_v) > 1e-12 * (1.0 + abs(mv_v))
                                or abs(float(dvc[0]) - mdv_v) > 1e-11
                                or abs(float(d2vc[0]) - md2_v) > 1e-11 * (1.0 + abs(md2_v))
                            ):
                                errors.append(f"{ckey} w1.minima[{mi_idx}] disagrees with exact V_1L(params) (g_odd or transplant tamper)")
                has3 = _require_bool(w1.get("has_three_phases"), f"{ckey}.w1.has3")
                if has3 != (n_min == 3):
                    errors.append(f"{ckey} w1 has_three_phases inconsistent with n_local_minima")
                p_w1 = _require_bool(w1.get("passed_W1"), f"{ckey}.w1.pass")
                if has3:
                    vL = _require_finite_float(w1.get("V_L"), f"{ckey}.VL")
                    vM = _require_finite_float(w1.get("V_M"), f"{ckey}.VM")
                    vR = _require_finite_float(w1.get("V_R"), f"{ckey}.VR")
                    phiL = _require_finite_float(w1.get("phi_L"), f"{ckey}.phiL")
                    phiM = _require_finite_float(w1.get("phi_M"), f"{ckey}.phiM")
                    phiR = _require_finite_float(w1.get("phi_R"), f"{ckey}.phiR")
                    d2vL = _require_finite_float(w1.get("d2V_L"), f"{ckey}.d2VL")
                    d2vM = _require_finite_float(w1.get("d2V_M"), f"{ckey}.d2VM")
                    d2vR = _require_finite_float(w1.get("d2V_R"), f"{ckey}.d2VR")
                    if isinstance(mins_list, list) and len(mins_list) == 3 and all(isinstance(x, dict) for x in mins_list):
                        if (
                            abs(phiL - float(mins_list[0]["phi"])) > 1e-14
                            or abs(phiM - float(mins_list[1]["phi"])) > 1e-14
                            or abs(phiR - float(mins_list[2]["phi"])) > 1e-14
                            or abs(vL - float(mins_list[0]["V"])) > 1e-14
                            or abs(vM - float(mins_list[1]["V"])) > 1e-14
                            or abs(vR - float(mins_list[2]["V"])) > 1e-14
                        ):
                            errors.append(f"{ckey} w1 L/M/R fields disagree with minima[0..2]")
                    dU_val = _require_finite_float(w1.get("delta_U_L_minus_R"), f"{ckey}.dU")
                    if abs(dU_val - (vL - vR)) > 1e-14:
                        errors.append(f"{ckey} w1 delta_U_L_minus_R mismatch")
                    if exp_godd is None and abs(dU_val) > 1e-11:
                        errors.append(f"{ckey} solved equal-pressure candidate has |delta_U|={abs(dU_val):.3e} > 1e-11")
                    if abs(_require_finite_float(w1.get("dV_mid_minus_L"), f"{ckey}.dVL") - (vM - vL)) > 1e-14:
                        errors.append(f"{ckey} w1 dV_mid_minus_L mismatch")
                    if abs(_require_finite_float(w1.get("dV_mid_minus_R"), f"{ckey}.dVR") - (vM - vR)) > 1e-14:
                        errors.append(f"{ckey} w1 dV_mid_minus_R mismatch")
                    exp_bd = bool((vM - vL) > 0.0 and (vM - vR) > 0.0)
                    if _require_bool(w1.get("bulks_deeper_than_middle"), f"{ckey}.bd") != exp_bd:
                        errors.append(f"{ckey} w1 bulks_deeper_than_middle mismatch")
                    exp_ineq = bool(
                        abs(vL - vR) > 1e-9
                        or abs(abs(phiL) - abs(phiR)) > 1e-3
                        or abs(d2vL - d2vR) > 1e-5
                    )
                    if _require_bool(w1.get("inequivalent_bulks"), f"{ckey}.ineq") != exp_ineq:
                        errors.append(f"{ckey} w1 inequivalent_bulks mismatch")
                    if p_w1 != bool(exp_bd and exp_ineq):
                        errors.append(f"{ckey} w1 passed_W1 inconsistent")
                elif p_w1:
                    errors.append(f"{ckey} w1 passed_W1 True without 3 phases")

                # W2 strict array & numeric reconciliation
                k_min = _require_finite_float(w2.get("K_neut_min"), f"{ckey}.w2.kmin")
                k_max = _require_finite_float(w2.get("K_neut_max"), f"{ckey}.w2.kmax")
                k_q0 = _require_finite_float(w2.get("K_neut_q0"), f"{ckey}.w2.kq0")
                k_qpi = _require_finite_float(w2.get("K_neut_qpi"), f"{ckey}.w2.kqpi")
                if not (k_min <= k_q0 + 1e-15 and k_q0 <= k_max + 1e-15 and k_min <= k_qpi + 1e-15 and k_qpi <= k_max + 1e-15):
                    errors.append(f"{ckey} w2 K_neut extrema inconsistent with q0/qpi")
                _require_finite_float(w2.get("Z_eff_total"), f"{ckey}.w2.Zeff")
                _require_finite_float(w2.get("Z_eff_1loop_induced"), f"{ckey}.w2.Z1L")
                m_st = _require_bool(w2.get("middle_phase_stable"), f"{ckey}.w2.st")
                if m_st != (k_min > 0.0) or _require_bool(w2.get("passed_W2"), f"{ckey}.w2.p") != m_st:
                    errors.append(f"{ckey} w2 stability flag mismatch")
                gw_arr = w2.get("G_w_0_to_12")
                ke_arr = w2.get("kappa_eff_w1_to_12")
                if not isinstance(gw_arr, list) or len(gw_arr) != 13:
                    errors.append(f"{ckey} w2 G_w_0_to_12 must have length 13")
                else:
                    for gi, gv in enumerate(gw_arr):
                        _require_finite_float(gv, f"{ckey}.w2.G[{gi}]")
                if not isinstance(ke_arr, list) or len(ke_arr) != 12:
                    errors.append(f"{ckey} w2 kappa_eff_w1_to_12 must have length 12")
                else:
                    for ki, kv in enumerate(ke_arr):
                        if kv is not None:
                            _require_finite_float(kv, f"{ckey}.w2.kappa[{ki}]")
                    kw8 = w2.get("kappa_eff_at_w8")
                    if kw8 is not None:
                        _require_finite_float(kw8, f"{ckey}.w2.kw8")
                    if kw8 != ke_arr[7]:
                        errors.append(f"{ckey} w2 kappa_eff_at_w8 differs from kappa_eff_w1_to_12[7]")
                flips = _require_strict_int(w2.get("G_sign_flips_w1_to_16"), f"{ckey}.w2.flips", lower=0, upper=20)
                if not m_st:
                    exp_tail = "UNSTABLE_MIDDLE_PHASE"
                elif flips >= 2:
                    exp_tail = "OSCILLATORY_SIGN_FLIPPING_FINITE_DIST"
                elif exp_c2 == 0.0 and exp_c4 == 0.0:
                    exp_tail = "MONOTONE_FINITE_DIST_PURE_1LOOP"
                else:
                    exp_tail = "MONOTONE_FINITE_DIST_STIFFENED"
                if w2.get("tail_classification") != exp_tail:
                    errors.append(f"{ckey} w2 tail_classification mismatch: got {w2.get('tail_classification')}, expected {exp_tail}")

                # W3 mandatory execution & regime schema check (closes Codex R1 H3 completely!)
                w3_ex = _require_bool(w3.get("executed"), f"{ckey}.w3.exec")
                if w3_ex != exp_w3_ex:
                    errors.append(f"{ckey} w3.executed={w3_ex} violates canonical schema (expected {exp_w3_ex})")
                if not w3_ex:
                    if w3.get("passed_W3") is True:
                        errors.append(f"{ckey} w3.passed_W3 cannot be True when w3.executed is False")
                else:
                    reg = w3.get("regime")
                    if reg != exp_w3_reg:
                        errors.append(f"{ckey} w3.regime={reg!r} violates canonical schema (expected {exp_w3_reg!r})")
                    if reg == "stationary_equal_pressure_discrete_slab":
                        dyn = w3.get("slab_dynamics")
                        if not isinstance(dyn, dict):
                            errors.append(f"{ckey} w3 missing slab_dynamics")
                        else:
                            d_st = _require_finite_float(dyn.get("slab_width_D_star"), f"{ckey}.D*")
                            m_dm = _require_nonneg_float(dyn.get("min_dist_to_phi_M"), f"{ckey}.mdm")
                            wL_d = dyn.get("w_left")
                            wR_d = dyn.get("w_right")
                            if wL_d is not None and wR_d is not None:
                                if abs((_require_finite_float(wR_d, f"{ckey}.wR") - _require_finite_float(wL_d, f"{ckey}.wL")) - d_st) > 1e-12:
                                    errors.append(f"{ckey} w3 w_right - w_left != D*")
                            if _require_bool(dyn.get("slab_survived"), f"{ckey}.surv") != bool(d_st > 2.0 and m_dm < 0.25):
                                errors.append(f"{ckey} w3 slab_survived mismatch")
                            ew = _require_finite_float(dyn.get("E_wall"), f"{ckey}.Ew")
                            if _require_bool(dyn.get("positive_wall_tension"), f"{ckey}.pwt") != (ew > 1e-9):
                                errors.append(f"{ckey} w3 positive_wall_tension mismatch")
                            mg_v = _require_nonneg_float(dyn.get("max_grad"), f"{ckey}.max_grad")
                            conv_b = _require_bool(dyn.get("converged"), f"{ckey}.converged")
                            if conv_b != (mg_v < 1e-10):
                                errors.append(f"{ckey} w3 converged ({conv_b}) inconsistent with max_grad ({mg_v})")
                            eigs4 = dyn.get("lowest_4_hess_eigs")
                            if not isinstance(eigs4, list) or len(eigs4) != 4:
                                errors.append(f"{ckey} w3 lowest_4_hess_eigs must have len 4")
                            else:
                                e4_f = [_require_finite_float(x, f"{ckey}.ev4[{i}]") for i, x in enumerate(eigs4)]
                                if any(e4_f[i] > e4_f[i + 1] + 1e-12 for i in range(3)):
                                    errors.append(f"{ckey} w3 lowest_4_hess_eigs not sorted ascending")
                            me_kp = dyn.get("min_eig_by_k_par")
                            kp_keys_sorted = ("0.000", "0.005", "0.020", "0.050", "0.100", "0.300", "0.500", "0.800")
                            if not isinstance(me_kp, dict) or set(me_kp.keys()) != set(kp_keys_sorted):
                                errors.append(f"{ckey} w3 min_eig_by_k_par key set mismatch")
                            else:
                                # Non-short-circuiting validation of EVERY grid point!
                                kp_vals = {k: _require_finite_float(me_kp[k], f"{ckey}.kp.{k}") for k in kp_keys_sorted}
                                if isinstance(eigs4, list) and len(eigs4) == 4 and abs(kp_vals["0.000"] - float(eigs4[0])) > 1e-12:
                                    errors.append(f"{ckey} w3 min_eig_by_k_par['0.000'] != lowest_4_hess_eigs[0]")
                                exp_pd = bool(all(kp_vals[k] > 0.0 for k in kp_keys_sorted))
                                exp_ns = bool(
                                    all(kp_vals[k] >= kp_vals["0.000"] - 1e-9 for k in kp_keys_sorted[1:])
                                    and kp_vals["0.050"] > 0.0
                                    and kp_vals["0.300"] > 0.0
                                )
                                if _require_bool(dyn.get("transverse_positive_definite"), f"{ckey}.trpd") != exp_pd:
                                    errors.append(f"{ckey} w3 transverse_positive_definite mismatch")
                                if _require_bool(dyn.get("transverse_monotone_non_softening"), f"{ckey}.trns") != exp_ns:
                                    errors.append(f"{ckey} w3 transverse_monotone_non_softening mismatch")

                            # Mandatory breathing split check
                            bs = dyn.get("breathing_split")
                            if not isinstance(bs, dict):
                                errors.append(f"{ckey} w3 missing breathing_split dict")
                            else:
                                bs_def = _require_bool(bs.get("defined"), f"{ckey}.bs.def")
                                if needs_breath and not bs_def:
                                    errors.append(f"{ckey} w3 breathing_split.defined must be True")
                                if bs_def:
                                    for wk in (
                                        "mode0_weight_in_together_load",
                                        "mode0_weight_in_raw_opposite_load",
                                        "mode0_C0_fraction_in_raw_opposite_load",
                                        "mode1_weight_in_raw_opposite_load",
                                        "mode1_weight_in_projected_opposite_load",
                                    ):
                                        _require_nonneg_float(bs.get(wk), f"{ckey}.bs.{wk}", 1.0 + 1e-12)
                                    bkp = bs.get("by_k_par")
                                    if not isinstance(bkp, dict) or set(bkp.keys()) != {"0.005", "0.020", "0.050", "0.100"}:
                                        errors.append(f"{ckey} w3 breathing_split.by_k_par key mismatch")
                                    else:
                                        for bk_s, bk_row in bkp.items():
                                            for fk in (
                                                "tog_retained_fraction_vs_0",
                                                "opp_raw_retained_fraction",
                                                "opp_trans_projected_retained_fraction",
                                                "mode0_pure_retention",
                                                "mode1_pure_retention",
                                                "opp_proj_over_tog_compliance_ratio",
                                            ):
                                                _require_nonneg_float(bk_row.get(fk), f"{ckey}.bs.{bk_s}.{fk}")

                            # Mandatory Manton check
                            mc = w3.get("manton_pre_slab_check")
                            if needs_manton and not isinstance(mc, dict):
                                errors.append(f"{ckey} missing required manton_pre_slab_check")
                            elif isinstance(mc, dict):
                                aL_m = _require_finite_float(mc.get("A_L_at_D24"), f"{ckey}.aL")
                                aR_m = _require_finite_float(mc.get("A_R_at_D24"), f"{ckey}.aR")
                                prod_a = _safe_mul(aL_m, aR_m, f"{ckey}.aL*aR")
                                if abs(_require_finite_float(mc.get("A_L_times_A_R"), f"{ckey}.aLaR") - prod_a) > 1e-14 * (1.0 + abs(prod_a)):
                                    errors.append(f"{ckey} Manton A_L*A_R mismatch")
                                if _require_bool(mc.get("opposite_sign_tails"), f"{ckey}.ost") != (prod_a < 0.0):
                                    errors.append(f"{ckey} Manton opposite_sign_tails mismatch")
                                if _require_nonneg_float(mc.get("max_constrained_free_grad"), f"{ckey}.mcfg") >= 1e-10:
                                    errors.append(f"{ckey} Manton max_constrained_free_grad >= 1e-10")
                                e_by_d = mc.get("E_by_D")
                                if not isinstance(e_by_d, dict) or set(e_by_d.keys()) != {"6", "8", "10", "12", "14", "16"}:
                                    errors.append(f"{ckey} Manton E_by_D key set mismatch")
                                frows = mc.get("force_comparison", [])
                                if not isinstance(frows, list) or len(frows) != 4 or [r.get("D") for r in frows] != [8, 10, 12, 14]:
                                    errors.append(f"{ckey} Manton force_comparison grid mismatch")
                                else:
                                    for frow in frows:
                                        dv_r = int(frow["D"])
                                        fm = _require_finite_float(frow.get("F_disc_measured"), f"{ckey}.fm")
                                        if isinstance(e_by_d, dict) and str(dv_r + 2) in e_by_d and str(dv_r - 2) in e_by_d:
                                            exp_fm = -(float(e_by_d[str(dv_r + 2)]) - float(e_by_d[str(dv_r - 2)])) / 4.0
                                            if abs(fm - exp_fm) > 1e-13:
                                                errors.append(f"{ckey} Manton F_disc_measured mismatch at D={dv_r}")
                                        fp = _require_finite_float(frow.get("F_net_pred_disc"), f"{ckey}.fp")
                                        sm = bool((fm > 0.0) == (fp > 0.0))
                                        if _require_bool(frow.get("sign_match"), f"{ckey}.sm") != sm:
                                            errors.append(f"{ckey} Manton force row sign_match mismatch")
                                    exp_asymp = bool(frows[0]["sign_match"] and frows[-1]["sign_match"])
                                    if _require_bool(mc.get("asymptotic_force_signs_matched"), f"{ckey}.asymp") != exp_asymp:
                                        errors.append(f"{ckey} Manton asymptotic_force_signs_matched mismatch")
                                dp_m = mc.get("D_star_manton_pred")
                                re_m = mc.get("D_star_manton_rel_err")
                                if dp_m is not None and d_st > 1e-9:
                                    exp_re = _safe_div(abs(_require_finite_float(dp_m, f"{ckey}.dp") - d_st), d_st, f"{ckey}.dre")
                                    if abs(_require_nonneg_float(re_m, f"{ckey}.dre") - exp_re) > 1e-13:
                                        errors.append(f"{ckey} Manton D_star_manton_rel_err mismatch")
                                elif re_m is not None:
                                    errors.append(f"{ckey} Manton D_star_manton_rel_err should be None")

                            bc = w3.get("box_convergence")
                            if ckey in BOX_CONV_KEYS and not isinstance(bc, dict):
                                errors.append(f"{ckey} missing required box_convergence record")
                            elif isinstance(bc, dict):
                                if _require_strict_int(bc.get("n_w_large"), f"{ckey}.bc.nw", lower=N_W_SLAB_LARGE, upper=N_W_SLAB_LARGE) != N_W_SLAB_LARGE:
                                    errors.append(f"{ckey} box_convergence n_w_large mismatch")
                                d_lg = _require_finite_float(bc.get("D_star_large"), f"{ckey}.bc.D")
                                e_lg = _require_finite_float(bc.get("E_wall_large"), f"{ckey}.bc.E")
                                if abs(_require_nonneg_float(bc.get("D_star_abs_diff"), f"{ckey}.bc.dD") - abs(d_lg - d_st)) > 1e-13:
                                    errors.append(f"{ckey} box_convergence D_star_abs_diff mismatch")
                                if abs(_require_nonneg_float(bc.get("E_wall_abs_diff"), f"{ckey}.bc.dE") - abs(e_lg - ew)) > 1e-13:
                                    errors.append(f"{ckey} box_convergence E_wall_abs_diff mismatch")

                            ex5 = w3.get("exact_inhomogeneous_5d_trace")
                            if ckey in EXACT_TRACE_KEYS and not isinstance(ex5, dict):
                                errors.append(f"{ckey} missing required exact_inhomogeneous_5d_trace record")
                            elif isinstance(ex5, dict):
                                if _require_strict_int(ex5.get("n_w"), f"{ckey}.ex.nw", lower=N_W_EXACT_TRACE, upper=N_W_EXACT_TRACE) != N_W_EXACT_TRACE:
                                    errors.append(f"{ckey} exact_5d n_w mismatch")
                                if _require_strict_int(ex5.get("m_perp"), f"{ckey}.ex.mp", lower=M_PERP_EXACT_SLAB, upper=M_PERP_EXACT_SLAB) != M_PERP_EXACT_SLAB:
                                    errors.append(f"{ckey} exact_5d m_perp mismatch")
                                if _require_bool(ex5.get("is_stationary_nonlocal_solution"), f"{ckey}.ex.stat") is not False:
                                    errors.append(f"{ckey} exact_5d is_stationary_nonlocal_solution must be False")
                                ex_rows = ex5.get("rows", [])
                                if not isinstance(ex_rows, list) or len(ex_rows) != 5 or [r.get("D") for r in ex_rows] != [6, 8, 10, 12, 14]:
                                    errors.append(f"{ckey} exact_inhomogeneous_5d_trace D-grid must be [6, 8, 10, 12, 14]")
                                else:
                                    ev_list, crop_list, full_list, cdiffs = [], [], [], []
                                    for er in ex_rows:
                                        ev_s = _require_finite_float(er.get("E_exact_5d_tot_shifted"), f"{ckey}.ex.E")
                                        ev_lda = _require_finite_float(er.get("E_lda_tot_shifted"), f"{ckey}.ex.Elda")
                                        ev_full = _require_finite_float(er.get("E_lda_full_N64"), f"{ckey}.ex.Efull")
                                        if isinstance(mc, dict) and isinstance(mc.get("E_by_D"), dict):
                                            if abs(ev_full - float(mc["E_by_D"][str(er["D"])])) > 1e-13:
                                                errors.append(f"{ckey} exact_5d E_lda_full_N64 disagrees with Manton E_by_D")
                                        if abs(_require_finite_float(er.get("E_nonlocal_1loop_diff"), f"{ckey}.ex.diff") - (ev_s - ev_lda)) > 1e-13:
                                            errors.append(f"{ckey} exact_5d E_nonlocal_1loop_diff mismatch")
                                        if _require_finite_float(er.get("min_eig_B"), f"{ckey}.ex.lb") <= 0.0:
                                            errors.append(f"{ckey} exact_5d min_eig_B <= 0")
                                        if _require_finite_float(er.get("min_eig_F"), f"{ckey}.ex.lf") <= 0.0:
                                            errors.append(f"{ckey} exact_5d min_eig_F <= 0")
                                        ev_list.append(ev_s)
                                        crop_list.append(ev_lda)
                                        full_list.append(ev_full)
                                        cdiffs.append(abs(ev_lda - ev_full))
                                    mi_ex = int(np.argmin(ev_list))
                                    mi_crop = int(np.argmin(crop_list))
                                    mi_full = int(np.argmin(full_list))
                                    max_cd = _safe_max(cdiffs, "ex_cd")
                                    exp_lbar = float(ev_list[0] - ev_list[mi_ex])
                                    exp_rbar = float(ev_list[-1] - ev_list[mi_ex])
                                    exp_mbar = float(min(exp_lbar, exp_rbar))
                                    exp_cpr = bool(
                                        (0 < mi_crop < len(crop_list) - 1)
                                        and (0 < mi_full < len(full_list) - 1)
                                        and (max_cd < 5e-4)
                                        and (abs(crop_list[mi_crop] - crop_list[mi_full]) < 1e-4)
                                        and (exp_mbar > 2.0 * max_cd)
                                    )
                                    if ex5.get("min_at_D") != ex_rows[mi_ex]["D"]:
                                        errors.append(f"{ckey} exact_5d min_at_D mismatch")
                                    if _require_bool(ex5.get("has_interior_minimum"), f"{ckey}.ex.int") != bool(0 < mi_ex < len(ev_list) - 1):
                                        errors.append(f"{ckey} exact_5d has_interior_minimum mismatch")
                                    if abs(_require_finite_float(ex5.get("exact_left_barrier_vs_D6"), f"{ckey}.ex.lb6") - exp_lbar) > 1e-13:
                                        errors.append(f"{ckey} exact_5d exact_left_barrier_vs_D6 mismatch")
                                    if abs(_require_finite_float(ex5.get("exact_right_barrier_vs_D14"), f"{ckey}.ex.rb14") - exp_rbar) > 1e-13:
                                        errors.append(f"{ckey} exact_5d exact_right_barrier_vs_D14 mismatch")
                                    if abs(_require_finite_float(ex5.get("exact_min_endpoint_barrier"), f"{ckey}.ex.mb") - exp_mbar) > 1e-13:
                                        errors.append(f"{ckey} exact_5d exact_min_endpoint_barrier mismatch")
                                    if ex5.get("lda_crop_min_at_D") != ex_rows[mi_crop]["D"]:
                                        errors.append(f"{ckey} exact_5d lda_crop_min_at_D mismatch")
                                    if ex5.get("lda_full_min_at_D") != ex_rows[mi_full]["D"]:
                                        errors.append(f"{ckey} exact_5d lda_full_min_at_D mismatch")
                                    if abs(_require_nonneg_float(ex5.get("crop_vs_full_E_lda_max_abs_diff"), f"{ckey}.ex.cd") - max_cd) > 1e-13:
                                        errors.append(f"{ckey} exact_5d crop_vs_full_E_lda_max_abs_diff mismatch")
                                    if _require_bool(ex5.get("crop_preserves_interior_bracket"), f"{ckey}.ex.cpr") != exp_cpr:
                                        errors.append(f"{ckey} exact_5d crop_preserves_interior_bracket mismatch")
                                    if _require_bool(ex5.get("F_exact_at_D8_repulsive"), f"{ckey}.ex.f8") != bool(-(ev_list[2] - ev_list[0]) / 4.0 > 0.0):
                                        errors.append(f"{ckey} exact_5d F_exact_at_D8_repulsive mismatch")
                                    if _require_bool(ex5.get("F_exact_at_D12_attractive"), f"{ckey}.ex.f12") != bool(-(ev_list[4] - ev_list[2]) / 4.0 < 0.0):
                                        errors.append(f"{ckey} exact_5d F_exact_at_D12_attractive mismatch")
                                    if _require_bool(ex5.get("exact_right_wall_rising_D12_to_D14"), f"{ckey}.ex.r12") != bool(ev_list[4] > ev_list[3]):
                                        errors.append(f"{ckey} exact_5d exact_right_wall_rising_D12_to_D14 mismatch")

                            exp_p_w3 = bool(
                                dyn["slab_survived"]
                                and dyn["positive_wall_tension"]
                                and dyn["converged"]
                                and dyn["transverse_positive_definite"]
                                and dyn["transverse_monotone_non_softening"]
                                and (
                                    mc is None
                                    or (
                                        mc["opposite_sign_tails"]
                                        and mc["asymptotic_force_signs_matched"]
                                        and mc.get("D_star_manton_rel_err") is not None
                                        and float(mc["D_star_manton_rel_err"]) < 0.15
                                    )
                                )
                                and (
                                    ex5 is None
                                    or (ex5["has_interior_minimum"] and ex5["crop_preserves_interior_bracket"])
                                )
                            )
                            if _require_bool(w3.get("passed_W3"), f"{ckey}.pW3") != exp_p_w3:
                                errors.append(f"{ckey} passed_W3 mismatch")
                    elif reg == "flat_space_unequal_pressure_drift_diagnostic":
                        if _require_bool(w3.get("passed_W3"), f"{ckey}.pW3") is not False:
                            errors.append(f"{ckey} flat_space_unequal_pressure_drift_diagnostic passed_W3 must be False")
                        cs = w3.get("drifted_wall_center_shift_pitches")
                        exp_dr = bool(cs is not None and abs(_require_finite_float(cs, f"{ckey}.cs")) > 10.0)
                        if _require_bool(w3.get("confirms_sec139_unwarped_drift"), f"{ckey}.dr") != exp_dr:
                            errors.append(f"{ckey} confirms_sec139_unwarped_drift mismatch")
                    elif reg == "pure_1loop_zero_bare_stiffness":
                        if _require_bool(w3.get("passed_W3"), f"{ckey}.pW3") is not False:
                            errors.append(f"{ckey} pure_1loop_zero_bare_stiffness passed_W3 must be False")
                        ex_sc = w3.get("exact_inhomogeneous_5d_trace_scan", [])
                        if not isinstance(ex_sc, list) or len(ex_sc) != 5 or [r.get("D_trial") for r in ex_sc] != [4, 6, 8, 10, 12]:
                            errors.append(f"{ckey} pure_1loop exact_inhomogeneous_5d_trace_scan grid mismatch")
                        else:
                            for er in ex_sc:
                                if _require_finite_float(er.get("min_eig_B"), f"{ckey}.sc.lb") <= 0.0:
                                    errors.append(f"{ckey} pure_1loop scan min_eig_B <= 0")
                                if _require_finite_float(er.get("min_eig_F"), f"{ckey}.sc.lf") <= 0.0:
                                    errors.append(f"{ckey} pure_1loop scan min_eig_F <= 0")

                # W4 mandatory execution & complete spectral/probability/EM reconciliation (closes Codex R1 H3/M4/M6!)
                w4_ex = _require_bool(w4.get("executed"), f"{ckey}.w4.exec")
                if w4_ex != exp_w4_ex:
                    errors.append(f"{ckey} w4.executed={w4_ex} violates canonical schema (expected {exp_w4_ex})")
                if not w4_ex:
                    if w4.get("passed_W4_chiral") is True:
                        errors.append(f"{ckey} w4.passed_W4_chiral cannot be True when w4.executed is False")
                else:
                    ch = w4.get("chiral_dirac")
                    if not isinstance(ch, dict):
                        errors.append(f"{ckey} w4 missing chiral_dirac")
                    else:
                        b_pi_exp = float(stencil_1d_symbols(np.array([math.pi]), exp_st, h=H_PITCH)[0][0])
                        exp_w_pi = C_W * (b_pi_exp ** 2)
                        for sub_k in ("bulk_multiplet_dirac", "kaplan_topological_chiral_probe", "massless_anticommuting_doublet_probe"):
                            sub = ch[sub_k]
                            sf = _require_nonneg_float(sub.get("slab_core_prob_fraction"), f"{ckey}.{sub_k}.sf", 1.0 + 1e-12)
                            ed = _require_nonneg_float(sub.get("max_edge_density"), f"{ckey}.{sub_k}.ed", 1.0 + 1e-12)
                            chi_v = _require_finite_float(sub.get("chirality_expectation"), f"{ckey}.{sub_k}.chi")
                            if abs(chi_v) > 1.0 + 1e-12:
                                errors.append(f"{ckey} W4 {sub_k} chirality_expectation out of [-1, 1]: {chi_v}")
                            e0_v = _require_nonneg_float(sub.get("E0"), f"{ckey}.{sub_k}.E0")
                            spec_key = "lowest_6_sector_singular_values" if sub_k == "kaplan_topological_chiral_probe" else "lowest_6_singular_values"
                            spec_arr = sub.get(spec_key)
                            if not isinstance(spec_arr, list) or len(spec_arr) != 6:
                                errors.append(f"{ckey} W4 {sub_k}.{spec_key} must have len 6")
                            else:
                                sp_f = [_require_nonneg_float(x, f"{ckey}.{sub_k}.sv[{i}]") for i, x in enumerate(spec_arr)]
                                if abs(sp_f[0] - e0_v) > 1e-13:
                                    errors.append(f"{ckey} W4 {sub_k} E0 != spectrum[0]")
                            gL_v = _require_nonneg_float(sub.get("bulk_gap_L"), f"{ckey}.{sub_k}.gL")
                            gR_v = _require_nonneg_float(sub.get("bulk_gap_R"), f"{ckey}.{sub_k}.gR")
                            exp_loc = bool(sf > 0.90 and ed < 1e-4 and e0_v < 0.5 * min(gL_v, gR_v))
                            if _require_bool(sub.get("localized_bound_mode"), f"{ckey}.{sub_k}.loc") != exp_loc:
                                errors.append(f"{ckey} W4 {sub_k}.localized_bound_mode mismatch")
                            if sub_k == "kaplan_topological_chiral_probe":
                                if abs(_require_finite_float(sub.get("kaplan_wilson_threshold_cW_bpi2"), f"{ckey}.kap.wpi") - exp_w_pi) > 1e-14:
                                    errors.append(f"{ckey} W4 kaplan_wilson_threshold_cW_bpi2 mismatch for stencil={exp_st}")
                                _require_strict_int(sub.get("n_open_edge_zero_modes"), f"{ckey}.kap.edge0", lower=0, upper=6)
                        bm = ch["bulk_multiplet_dirac"]
                        kap = ch["kaplan_topological_chiral_probe"]
                        exp_bm_tr = bool(bm["localized_bound_mode"])
                        exp_kap_tr = bool(
                            kap["localized_bound_mode"]
                            and float(kap["E0"]) < 1e-4
                            and abs(float(kap["chirality_expectation"])) > 0.999
                        )
                        if _require_bool(w4.get("bulk_multiplet_trapped"), f"{ckey}.bmtr") != exp_bm_tr:
                            errors.append(f"{ckey} W4 bulk_multiplet_trapped mismatch")
                        if _require_bool(w4.get("topological_chiral_zero_mode_trapped"), f"{ckey}.cztr") != exp_kap_tr:
                            errors.append(f"{ckey} W4 topological_chiral_zero_mode_trapped mismatch")
                        if _require_bool(w4.get("passed_W4_chiral"), f"{ckey}.pW4") != bool(exp_bm_tr and exp_kap_tr):
                            errors.append(f"{ckey} W4 passed_W4_chiral mismatch")
                    em = w4.get("em_stiffness_1loop")
                    if ckey in EM_STIFFNESS_KEYS and not isinstance(em, dict):
                        errors.append(f"{ckey} missing required em_stiffness_1loop record")
                    elif isinstance(em, dict):
                        exp_em_phis = {
                            "bulk_L": float(w1["phi_R"] if exp_bc == "same_sign_R" else w1["phi_L"]),
                            "slab_M": float(w1["phi_M"]),
                            "bulk_R": float(w1["phi_R"]),
                        }
                        for ph_k, exp_p0 in exp_em_phis.items():
                            em_s = em[ph_k]
                            if em_s.get("mode") != "transverse" or em_s.get("stencil") != exp_st or em_s.get("m_grid") != M_EM_GRID:
                                errors.append(f"{ckey} W4 EM {ph_k} mode/stencil/m_grid mismatch")
                            if abs(_require_finite_float(em_s.get("phi0"), f"{ckey}.em.{ph_k}.phi0") - exp_p0) > 1e-12:
                                errors.append(f"{ckey} W4 EM {ph_k} phi0 mismatch")
                            zb_e = _require_finite_float(em_s.get("Z_EM_bos"), f"{ckey}.em.{ph_k}.zb")
                            zf_e = _require_finite_float(em_s.get("Z_EM_ferm"), f"{ckey}.em.{ph_k}.zf")
                            zt_e = _require_finite_float(em_s.get("Z_EM_tot"), f"{ckey}.em.{ph_k}.zt")
                            if abs(zt_e - (zb_e + zf_e)) > 1e-13 * (1.0 + abs(zt_e)):
                                errors.append(f"{ckey} W4 EM {ph_k} Z_EM_bos + Z_EM_ferm != Z_EM_tot")
                            if _require_finite_float(em_s.get("min_lambda"), f"{ckey}.em.{ph_k}.lm") <= 0.0:
                                errors.append(f"{ckey} W4 EM {ph_k} min_lambda <= 0")
                        zL = float(em["bulk_L"]["Z_EM_tot"])
                        zM = float(em["slab_M"]["Z_EM_tot"])
                        zR = float(em["bulk_R"]["Z_EM_tot"])
                        rL_exp = _safe_div(zM, zL, f"{ckey}.em.rL")
                        rR_exp = _safe_div(zM, zR, f"{ckey}.em.rR")
                        if abs(_require_finite_float(em["Z_EM_slab_over_bulk_L"], f"{ckey}.em.rL") - rL_exp) > 1e-12 * (1.0 + abs(rL_exp)):
                            errors.append(f"{ckey} W4 EM ratio L mismatch")
                        if abs(_require_finite_float(em["Z_EM_slab_over_bulk_R"], f"{ckey}.em.rR") - rR_exp) > 1e-12 * (1.0 + abs(rR_exp)):
                            errors.append(f"{ckey} W4 EM ratio R mismatch")
                        if _require_bool(em.get("bulk_Z_EM_nonzero_perturbative_1loop"), f"{ckey}.em.nz") != bool(zL > 0.0 and zR > 0.0):
                            errors.append(f"{ckey} W4 EM bulk_Z_EM_nonzero_perturbative_1loop mismatch")

                # Reconcile canonical verdict across ALL 12 keys
                exp_verd = _compute_expected_verdict(ckey, w1, w2, w3, w4)
                if rec.get("verdict") != exp_verd:
                    errors.append(f"{ckey} verdict mismatch: stored={rec.get('verdict')!r}, expected={exp_verd!r}")
                if ckey == "MF1_sym_partner" and rec.get("verdict") != "MUST_FAIL_CONTROL_CONFIRMED_SYM_PARTNER":
                    errors.append(f"MF1_sym_partner failed expected control verdict: {rec.get('verdict')}")
                if ckey == "MF2_same_sign_1hop" and rec.get("verdict") != "MUST_FAIL_CONTROL_CONFIRMED_COLLAPSE":
                    errors.append(f"MF2_same_sign_1hop failed expected control verdict: {rec.get('verdict')}")
                if ckey == "MF3_locked_mass" and rec.get("verdict") != "MUST_FAIL_CONTROL_CONFIRMED_LOCKED_MASS":
                    errors.append(f"MF3_locked_mass failed expected control verdict: {rec.get('verdict')}")

        # Optional rendered stdout byte-for-byte reconciliation (Codex R1 L2)
        if stdout_was_supplied and len(errors) == 0:
            expected_stdout = render_stdout_summary(payload, actual_psha, derived_msha)
            if stdout_text != expected_stdout:
                errors.append("supplied stdout summary differs from freshly rendered summary")
            report["stdout_verified"] = (stdout_text == expected_stdout)

        # Optional live replay with FULL recursive scientific comparison of controls + candidates (Codex R1 H4!)
        if replay_mode in ("stratified", "full") and len(errors) == 0:
            t_rep = time.perf_counter()
            mesh_h1 = build_5d_homogeneous_mesh(M_PERP_PROD, M_W_KERNEL, "hop1")
            mesh_pr = build_5d_homogeneous_mesh(M_PERP_PROD, M_W_KERNEL, "paired")
            canon_specs = build_candidate_specs(mesh_h1, mesh_pr)

            # Always replay all 4 controls C1-C4 (~1.5s) and compare every field recursively!
            fresh_controls = run_controls(canon_specs, mesh_h1)
            ctrl_errs, max_ctrl_diff = _compare_scientific_records(payload["controls"], fresh_controls, "controls", tol=1e-10)
            errors.extend(ctrl_errs)
            report["replayed_controls"] = True

            if replay_mode == "stratified":
                keys_to_replay = ("A1_stiff_asym_eqp", "A1_stiff_paired_eqp", "A2_bond_aniso", "A3b_biharm_pos", "MF2_same_sign_1hop")
            else:
                keys_to_replay = CANDIDATE_KEYS

            max_rep = max_ctrl_diff
            replayed_fresh: dict[str, dict[str, Any]] = {}
            for ckey in keys_to_replay:
                pr_c = canon_specs[ckey]
                m_use = mesh_pr if pr_c["stencil"] == "paired" else mesh_h1
                fresh = evaluate_candidate(
                    ckey,
                    pr_c,
                    m_use,
                    run_exact_inhom_trace=(ckey in EXACT_TRACE_KEYS),
                    run_box_conv=(ckey in BOX_CONV_KEYS),
                    run_em=(ckey in EM_STIFFNESS_KEYS),
                )
                replayed_fresh[ckey] = fresh
                stored_clean = _strip_telemetry_wall_seconds(payload["candidates"][ckey])
                fresh_clean = _strip_telemetry_wall_seconds(fresh)
                rec_errs, rec_diff = _compare_scientific_records(stored_clean, fresh_clean, f"candidates.{ckey}", tol=1e-10)
                errors.extend(rec_errs)
                if rec_diff > max_rep:
                    max_rep = rec_diff
                report["replayed_keys"].append(ckey)

            report["replay_max_abs_diff"] = float(max_rep)
            report["replay_wall_seconds"] = round(time.perf_counter() - t_rep, 3)

            # Honest swapped-table MUST-FAIL self-test routed through the ACTUAL recursive comparator (Codex R1 M6!)
            sampled_k = keys_to_replay[0]
            unsampled_candidates = [k for k in CANDIDATE_KEYS if k not in keys_to_replay]
            unsampled_k = unsampled_candidates[0] if unsampled_candidates else None

            d_mut_s = copy.deepcopy(doc)
            d_mut_s["payload"]["candidates"][sampled_k]["gate_W2_neutral_kernel"]["K_neut_q0"] += 1e-4
            d_mut_s["payload_sha256"] = _canonical_payload_sha256(d_mut_s["payload"])
            mut_errs, mut_diff = _compare_scientific_records(
                _strip_telemetry_wall_seconds(d_mut_s["payload"]["candidates"][sampled_k]),
                _strip_telemetry_wall_seconds(replayed_fresh[sampled_k]),
                f"self_test.{sampled_k}",
                tol=1e-10,
            )
            sampled_caught = len(mut_errs) > 0 and mut_diff > 1e-10

            swap_rep: dict[str, Any] = {
                "sampled_key": sampled_k,
                "sampled_live_replay_diff": float(mut_diff),
                "sampled_rejected_by_replay": bool(sampled_caught),
                "manifest_supplied": bool(manifest_doc is not None),
                "unsampled_key": unsampled_k,
            }
            if unsampled_k is not None:
                d_mut_u = copy.deepcopy(doc)
                d_mut_u["payload"]["candidates"][unsampled_k]["gate_W2_neutral_kernel"]["K_neut_q0"] += 1e-4
                d_mut_u["payload_sha256"] = _canonical_payload_sha256(d_mut_u["payload"])
                ok_u_noman, _, _ = validate_archive(
                    d_mut_u,
                    manifest_doc=None,
                    manifest_was_supplied=False,
                    replay_mode="none",
                    script_path=script_path,
                )
                swap_rep["unsampled_self_consistent_without_manifest"] = bool(ok_u_noman)
                if manifest_doc is not None:
                    ok_u_man, errs_u_man, _ = validate_archive(
                        d_mut_u,
                        manifest_doc=manifest_doc,
                        manifest_was_supplied=True,
                        replay_mode="none",
                        script_path=script_path,
                    )
                    man_caught = (not ok_u_man) and any("manifest" in e for e in errs_u_man)
                    swap_rep["unsampled_rejected_by_manifest"] = bool(man_caught)
                    swap_rep["passed"] = bool(sampled_caught and ok_u_noman and man_caught)
                else:
                    swap_rep["unsampled_rejected_by_manifest"] = False
                    swap_rep["passed"] = bool(sampled_caught)
            else:
                swap_rep["unsampled_rejected_by_manifest"] = None
                swap_rep["passed"] = bool(sampled_caught)
            report["swapped_table_self_test"] = swap_rep
            if not swap_rep["passed"]:
                errors.append("swapped_table_self_test failed")

        report["bound_digests"] = {
            "results_payload_sha256": actual_psha,
            "manifest_payload_sha256": derived_msha,
            "script_sha256": live_script_sha,
        }
    except Exception as exc:
        errors.append(f"malformed document structure: {type(exc).__name__}: {exc}")

    return len(errors) == 0, errors, report


def run_tamper_suite(
    doc: dict[str, Any],
    manifest_doc: dict[str, Any],
    *,
    script_path: pathlib.Path = pathlib.Path(__file__),
) -> dict[str, Any]:
    """26-case tamper suite explicitly regressing every Probe 58H-3 & Probe 59A R1 finding."""
    def _rehash(d: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
        psha = _canonical_payload_sha256(d["payload"])
        d["payload_sha256"] = psha
        mp = derive_anchored_manifest(d["payload"], psha)
        return d, {"manifest_payload": mp, "manifest_payload_sha256": _canonical_payload_sha256(mp)}

    checks: list[dict[str, Any]] = []

    def _run_case(
        name: str,
        expect_ok: bool,
        d_mod: Any,
        m_mod: Any,
        m_supplied: bool = True,
        spath: pathlib.Path = script_path,
        rmode: str = "none",
    ) -> None:
        ok, errs, _ = validate_archive(
            d_mod,
            manifest_doc=m_mod,
            manifest_was_supplied=m_supplied,
            replay_mode=rmode,
            script_path=spath,
        )
        checks.append(
            {
                "case": name,
                "expect_ok": expect_ok,
                "got_ok": ok,
                "passed": bool(ok == expect_ok),
                "first_error": errs[0] if errs else None,
            }
        )

    # 1. Clean archive passes
    _run_case("clean_archive_accepted", True, copy.deepcopy(doc), copy.deepcopy(manifest_doc))
    # 2. Swap candidate identity changing only candidate_key -> REJECTED!
    d2 = copy.deepcopy(doc)
    d2["payload"]["candidates"]["A1_stiff_paired_eqp"] = copy.deepcopy(d2["payload"]["candidates"]["A1_stiff_asym_eqp"])
    d2["payload"]["candidates"]["A1_stiff_paired_eqp"]["candidate_key"] = "A1_stiff_paired_eqp"
    d2, m2 = _rehash(d2)
    _run_case("H1_swapped_candidate_identity_rejected", False, d2, m2)
    # 3. Codex R1 H4: Transplant all 4 gate records from hop1 into paired keeping paired params -> REJECTED!
    d3 = copy.deepcopy(doc)
    for gk in ("gate_W1_phases", "gate_W2_neutral_kernel", "gate_W3_slab_mechanics", "gate_W4_excitations"):
        d3["payload"]["candidates"]["A1_stiff_paired_eqp"][gk] = copy.deepcopy(d3["payload"]["candidates"]["A1_stiff_asym_eqp"][gk])
    d3, m3 = _rehash(d3)
    _run_case("H4_transplanted_gate_records_rejected", False, d3, m3)
    # 4. Codex R1 H3: Skip W3/W4 execution while asserting survivor verdict -> REJECTED!
    d4 = copy.deepcopy(doc)
    d4["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W3_slab_mechanics"] = {"executed": False, "passed_W3": True}
    d4["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W4_excitations"] = {"executed": False, "passed_W4_chiral": True}
    d4, m4 = _rehash(d4)
    _run_case("H3_skipped_W3_W4_survivor_rejected", False, d4, m4)
    # 5. Codex R1 H3: Skip W4 on A3b_samesign to turn killed into survivor -> REJECTED!
    d5 = copy.deepcopy(doc)
    d5["payload"]["candidates"]["A3b_samesign"]["gate_W4_excitations"] = {"executed": False, "passed_W4_chiral": True}
    d5["payload"]["candidates"]["A3b_samesign"]["verdict"] = "LOCAL_SLAB_AND_CHIRAL_SURVIVOR_EM_NONCONFINING"
    d5, m5 = _rehash(d5)
    _run_case("H3_skipped_W4_samesign_promotion_rejected", False, d5, m5)
    # 6. Codex R1 H4: Mutate solved g_odd=99 -> REJECTED!
    d6 = copy.deepcopy(doc)
    d6["payload"]["candidates"]["A1_stiff_paired_eqp"]["params"]["g_odd"] = 99.0
    d6, m6 = _rehash(d6)
    _run_case("H4_tampered_solved_g_odd_99_rejected", False, d6, m6)
    # 7. Falsify W4 chiral flag without matching E0 -> REJECTED!
    d7 = copy.deepcopy(doc)
    d7["payload"]["candidates"]["A3b_samesign"]["gate_W4_excitations"]["passed_W4_chiral"] = True
    d7, m7 = _rehash(d7)
    _run_case("H2_falsified_W4_chiral_flag_rejected", False, d7, m7)
    # 8. Falsify MF2 collapse flag -> REJECTED!
    d8 = copy.deepcopy(doc)
    d8["payload"]["candidates"]["MF2_same_sign_1hop"]["gate_W3_slab_mechanics"]["slab_dynamics"]["slab_survived"] = True
    d8, m8 = _rehash(d8)
    _run_case("H2_falsified_MF2_collapse_flag_rejected", False, d8, m8)
    # 9. Null C3 positive_definite -> REJECTED!
    d9 = copy.deepcopy(doc)
    d9["payload"]["controls"]["C3_em_pure_gauge_vs_broken_diamagnetic"]["cases"][0]["positive_definite"] = None
    d9, m9 = _rehash(d9)
    _run_case("H3_null_C3_positive_definite_rejected", False, d9, m9)
    # 10. Drop C3 paired stencil case -> REJECTED!
    d10 = copy.deepcopy(doc)
    d10["payload"]["controls"]["C3_em_pure_gauge_vs_broken_diamagnetic"]["cases"].pop()
    d10, m10 = _rehash(d10)
    _run_case("H3_dropped_C3_case_rejected", False, d10, m10)
    # 11. Negative C3 min_lambda -> REJECTED!
    d11 = copy.deepcopy(doc)
    d11["payload"]["controls"]["C3_em_pure_gauge_vs_broken_diamagnetic"]["cases"][0]["min_lambda"] = -0.1
    d11, m11 = _rehash(d11)
    _run_case("H3_negative_C3_min_lambda_rejected", False, d11, m11)
    # 12. Codex R1 M6: W1 minima = [None, None, None] -> REJECTED!
    d12 = copy.deepcopy(doc)
    d12["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W1_phases"]["minima"] = [None, None, None]
    d12, m12 = _rehash(d12)
    _run_case("M6_null_W1_minima_elements_rejected", False, d12, m12)
    # 13. Codex R1 M6: W3 max_grad=90 with converged=True -> REJECTED!
    d13 = copy.deepcopy(doc)
    d13["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W3_slab_mechanics"]["slab_dynamics"]["max_grad"] = 90.0
    d13, m13 = _rehash(d13)
    _run_case("M6_large_max_grad_with_converged_rejected", False, d13, m13)
    # 14. Codex R1 M6: Chirality = 3.0 (> 1) -> REJECTED!
    d14 = copy.deepcopy(doc)
    d14["payload"]["controls"]["C4_chiral_kink_vs_constant_mass"]["kink_chirality"] = 3.0
    d14, m14 = _rehash(d14)
    _run_case("M6_unphysical_C4_chirality_3_rejected", False, d14, m14)
    # 15. Codex R1 M6: Protocol h_pitch = True (Python bool==1 coercion) -> REJECTED!
    d15 = copy.deepcopy(doc)
    d15["payload"]["metadata"]["protocol"]["h_pitch"] = True
    d15, m15 = _rehash(d15)
    _run_case("M6_bool_protocol_coercion_rejected", False, d15, m15)
    # 16. Codex R1 M6: C1 error exact boundary 1e-13 (producer requires strict <) -> REJECTED!
    d16 = copy.deepcopy(doc)
    d16["payload"]["controls"]["C1_algebra_and_fd_hessian"]["unitary_8N_vs_4N_max_abs_diff"] = 1e-13
    d16, m16 = _rehash(d16)
    _run_case("M6_C1_exact_boundary_equality_rejected", False, d16, m16)
    # 17. Codex R1 M6: C2 benchmark K_bench = -1 -> REJECTED!
    d17 = copy.deepcopy(doc)
    d17["payload"]["controls"]["C2_discrete_manton_wronskian"]["K_bench"] = -1.0
    d17, m17 = _rehash(d17)
    _run_case("M6_C2_tampered_K_bench_rejected", False, d17, m17)
    # 18. Codex R1 M6: Intermediate product overflow (1e308 * -1e308) -> REJECTED!
    d18 = copy.deepcopy(doc)
    d18["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W3_slab_mechanics"]["manton_pre_slab_check"]["A_L_at_D24"] = 1e308
    d18["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W3_slab_mechanics"]["manton_pre_slab_check"]["A_R_at_D24"] = -1e308
    d18, m18 = _rehash(d18)
    _run_case("M6_intermediate_mul_overflow_rejected", False, d18, m18)
    # 19. Codex R1 M6: Intermediate division overflow (zL = 5e-324, consistent bos+ferm) -> REJECTED!
    d19 = copy.deepcopy(doc)
    d19["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W4_excitations"]["em_stiffness_1loop"]["bulk_L"]["Z_EM_bos"] = 5e-324
    d19["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W4_excitations"]["em_stiffness_1loop"]["bulk_L"]["Z_EM_ferm"] = 0.0
    d19["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W4_excitations"]["em_stiffness_1loop"]["bulk_L"]["Z_EM_tot"] = 5e-324
    d19, m19 = _rehash(d19)
    _run_case("M6_intermediate_div_overflow_rejected", False, d19, m19)
    # 20. Codex R1 M6: Missing later transverse kp entry -> REJECTED!
    d20 = copy.deepcopy(doc)
    d20["payload"]["candidates"]["A3a_lifshitz_neg"]["gate_W3_slab_mechanics"]["slab_dynamics"]["min_eig_by_k_par"].pop("0.800")
    d20, m20 = _rehash(d20)
    _run_case("M6_missing_kp_grid_entry_rejected", False, d20, m20)
    # 21. Codex R1 M6: Invalid API replay_mode -> REJECTED!
    _run_case("M6_invalid_replay_mode_rejected", False, copy.deepcopy(doc), copy.deepcopy(manifest_doc), rmode="bogus")
    # 22. Quoted "NaN" string -> REJECTED!
    d22 = copy.deepcopy(doc)
    d22["payload"]["controls"]["C1_algebra_and_fd_hessian"]["b4_orbit_vs_full_M6_abs_diff"] = "NaN"
    _run_case("M1_quoted_nan_rejected", False, d22, manifest_doc)
    # 23. Direct _loads_no_duplicate_keys rejects duplicate JSON keys -> PASSED!
    dup_caught = False
    try:
        _loads_no_duplicate_keys('{"a": 1, "a": 2}')
    except ValueError:
        dup_caught = True
    checks.append(
        {
            "case": "M6_duplicate_json_keys_rejected",
            "expect_ok": True,
            "got_ok": dup_caught,
            "passed": dup_caught,
            "first_error": None if dup_caught else "duplicate JSON key accepted",
        }
    )
    # 24. Direct _check_positive_finite_spectrum rejects +Inf & _safe_min rejects NaN -> PASSED!
    guards_ok = True
    try:
        _check_positive_finite_spectrum(np.array([1.0, float("inf")]), "tamper_inf")
        guards_ok = False
    except ValueError:
        pass
    try:
        _safe_min([1.0, float("nan"), 0.5], "tamper_nan")
        guards_ok = False
    except ValueError:
        pass
    checks.append(
        {
            "case": "M2_spectrum_and_safe_min_guards",
            "expect_ok": True,
            "got_ok": guards_ok,
            "passed": guards_ok,
            "first_error": None if guards_ok else "numeric guard swallowed non-finite",
        }
    )
    # 25. Nonexistent script_path & null supplied manifest rejected -> REJECTED!
    _run_case("M3_nonexistent_script_path_rejected", False, copy.deepcopy(doc), copy.deepcopy(manifest_doc), spath=pathlib.Path("/nonexistent/probe59a.py"))
    # 26. Original manifest catches rehashed mutation -> REJECTED!
    d26 = copy.deepcopy(doc)
    d26["payload"]["candidates"]["A1_stiff_asym_eqp"]["gate_W2_neutral_kernel"]["K_neut_q0"] += 1e-4
    d26["payload_sha256"] = _canonical_payload_sha256(d26["payload"])
    _run_case("original_manifest_catches_rehashed_mutation", False, d26, manifest_doc)
    # 27. Codex R1 H1: Crop endpoint reversal on exact 5D trace (E_lda(14) shifted below min) -> REJECTED!
    d27 = copy.deepcopy(doc)
    ex27 = d27["payload"]["candidates"]["A1_stiff_paired_eqp"]["gate_W3_slab_mechanics"]["exact_inhomogeneous_5d_trace"]
    ex27["rows"][4]["E_lda_tot_shifted"] = ex27["rows"][3]["E_lda_tot_shifted"] - 0.002
    ex27["rows"][4]["E_nonlocal_1loop_diff"] = ex27["rows"][4]["E_exact_5d_tot_shifted"] - ex27["rows"][4]["E_lda_tot_shifted"]
    ex27["crop_vs_full_E_lda_max_abs_diff"] = max(abs(r["E_lda_tot_shifted"] - r["E_lda_full_N64"]) for r in ex27["rows"])
    ex27["lda_crop_min_at_D"] = 14
    d27, m27 = _rehash(d27)
    _run_case("H1_crop_endpoint_reversal_rejected", False, d27, m27)

    return {
        "n_cases": len(checks),
        "all_passed": all(c["passed"] for c in checks),
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Section 9: Main Execution & CLI
# ---------------------------------------------------------------------------

def run_full_probe(
    *,
    results_out: pathlib.Path,
    manifest_out: pathlib.Path,
    stdout_out: pathlib.Path,
) -> tuple[dict[str, Any], dict[str, Any], str]:
    t_start = time.perf_counter()
    print("[59A] Building 5D symmetry-reduced homogeneous Bloch meshes (hop1 & paired)...", flush=True)
    mesh5_hop1 = build_5d_homogeneous_mesh(M_PERP_PROD, M_W_KERNEL, "hop1")
    mesh5_paired = build_5d_homogeneous_mesh(M_PERP_PROD, M_W_KERNEL, "paired")

    print("[59A] Constructing canonical candidate & MUST-FAIL control specifications...", flush=True)
    specs = build_candidate_specs(mesh5_hop1, mesh5_paired)

    print("[59A] Running paired PASS / MUST-FAIL controls C1-C4...", flush=True)
    controls = run_controls(specs, mesh5_hop1)

    print(f"[59A] Evaluating all {len(CANDIDATE_KEYS)} candidates & controls across Gates W1-W5...", flush=True)
    candidates: dict[str, dict[str, Any]] = {}
    cand_wall_seconds: dict[str, float] = {}
    for ckey in CANDIDATE_KEYS:
        pr = specs[ckey]
        m_use = mesh5_paired if pr["stencil"] == "paired" else mesh5_hop1
        do_exact = ckey in EXACT_TRACE_KEYS
        do_box = ckey in BOX_CONV_KEYS
        do_em = ckey in EM_STIFFNESS_KEYS
        print(f"[59A]   evaluating {ckey} (stencil={pr['stencil']}, exact5D={do_exact}, boxConv={do_box}, EM={do_em})...", flush=True)
        t_c = time.perf_counter()
        candidates[ckey] = evaluate_candidate(
            ckey,
            pr,
            m_use,
            run_exact_inhom_trace=do_exact,
            run_box_conv=do_box,
            run_em=do_em,
        )
        cand_wall_seconds[ckey] = round(time.perf_counter() - t_c, 3)

    script_sha = _sha256_file(pathlib.Path(__file__))
    wall_total = round(time.perf_counter() - t_start, 3)

    # Keep payload 100% free of wall-clock timing so payload_sha256, manifest, and stdout are bit-exact across runs!
    payload: dict[str, Any] = {
        "metadata": {
            "script_version": SCRIPT_VERSION,
            "script_sha256": script_sha,
            "protocol": _protocol_dict(),
            "runtime_env": {
                "python_version": sys.version.split()[0],
                "numpy_version": np.__version__,
                "scipy_version": scipy.__version__,
            },
        },
        "controls": controls,
        "candidates": candidates,
    }
    payload_sha = _canonical_payload_sha256(payload)
    results_doc = {
        "payload_sha256": payload_sha,
        "payload": payload,
        "telemetry": {
            "wall_seconds": wall_total,
            "candidate_wall_seconds": cand_wall_seconds,
        },
    }
    manifest_payload = derive_anchored_manifest(payload, payload_sha)
    manifest_sha = _canonical_payload_sha256(manifest_payload)
    manifest_doc = {"manifest_payload_sha256": manifest_sha, "manifest_payload": manifest_payload}
    stdout_txt = render_stdout_summary(payload, payload_sha, manifest_sha)

    results_out.parent.mkdir(parents=True, exist_ok=True)
    manifest_out.parent.mkdir(parents=True, exist_ok=True)
    stdout_out.parent.mkdir(parents=True, exist_ok=True)
    results_out.write_text(json.dumps(results_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    manifest_out.write_text(json.dumps(manifest_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    stdout_out.write_text(stdout_txt, encoding="utf-8")
    return results_doc, manifest_doc, stdout_txt


def _load_json_structured(path: pathlib.Path, label: str) -> tuple[bool, Any, str | None]:
    try:
        raw = path.read_text(encoding="utf-8")
    except Exception as exc:
        return False, None, f"failed to read {label} ({path}): {exc}"
    try:
        obj = _loads_no_duplicate_keys(raw)
    except Exception as exc:
        return False, None, f"malformed JSON in {label} ({path}): {type(exc).__name__}: {exc}"
    return True, obj, None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=f"Probe 59A ({SCRIPT_VERSION}) Frontier A Grain-Wall Mechanisms")
    parser.add_argument("--results-out", type=pathlib.Path, default=DEFAULT_RESULTS_OUT)
    parser.add_argument("--manifest-out", type=pathlib.Path, default=DEFAULT_MANIFEST_OUT)
    parser.add_argument("--stdout-out", type=pathlib.Path, default=DEFAULT_STDOUT_OUT)
    parser.add_argument("--validate-only", type=pathlib.Path, default=None)
    parser.add_argument("--manifest", type=pathlib.Path, default=None)
    parser.add_argument("--stdout", type=pathlib.Path, default=None)
    parser.add_argument("--replay-mode", choices=("none", "stratified", "full"), default="none")
    parser.add_argument("--run-tamper-suite", action="store_true")
    args = parser.parse_args(argv)

    if args.validate_only is not None:
        ok_r, doc, err_r = _load_json_structured(args.validate_only, "results")
        if not ok_r:
            print(json.dumps({"valid": False, "errors": [err_r], "report": {}}, indent=2, sort_keys=True))
            return 2

        manifest_doc = None
        manifest_supplied = args.manifest is not None
        manifest_file_sha = None
        if manifest_supplied:
            ok_m, m_obj, err_m = _load_json_structured(args.manifest, "manifest")
            if not ok_m:
                print(json.dumps({"valid": False, "errors": [err_m], "report": {}}, indent=2, sort_keys=True))
                return 2
            manifest_doc = m_obj
            if args.manifest.is_file():
                manifest_file_sha = _sha256_file(args.manifest)

        stdout_txt_in = None
        stdout_supplied = args.stdout is not None
        stdout_file_sha = None
        if stdout_supplied:
            try:
                stdout_txt_in = args.stdout.read_text(encoding="utf-8")
                stdout_file_sha = _sha256_file(args.stdout)
            except Exception as exc:
                print(json.dumps({"valid": False, "errors": [f"failed to read stdout ({args.stdout}): {exc}"], "report": {}}, indent=2, sort_keys=True))
                return 2

        ok, errs, rep = validate_archive(
            doc,
            manifest_doc=manifest_doc,
            manifest_was_supplied=manifest_supplied,
            stdout_text=stdout_txt_in,
            stdout_was_supplied=stdout_supplied,
            replay_mode=args.replay_mode,
            script_path=pathlib.Path(__file__),
        )
        if args.validate_only.is_file():
            rep["results_file_sha256"] = _sha256_file(args.validate_only)
        if manifest_file_sha is not None:
            rep["manifest_file_sha256"] = manifest_file_sha
        if stdout_file_sha is not None:
            rep["stdout_file_sha256"] = stdout_file_sha

        out_obj: dict[str, Any] = {"valid": ok, "errors": errs, "report": rep}
        if args.run_tamper_suite and ok:
            m_for_ts = manifest_doc
            if m_for_ts is None:
                mp_d = derive_anchored_manifest(doc["payload"], doc["payload_sha256"])
                m_for_ts = {"manifest_payload": mp_d, "manifest_payload_sha256": _canonical_payload_sha256(mp_d)}
            ts = run_tamper_suite(doc, m_for_ts, script_path=pathlib.Path(__file__))
            out_obj["tamper_suite"] = ts
            if not ts["all_passed"]:
                out_obj["valid"] = False
                out_obj["errors"].append("one or more tamper_suite cases failed")

        print(json.dumps(out_obj, indent=2, sort_keys=True, allow_nan=False))
        return 0 if out_obj["valid"] else 2

    res_doc, man_doc, stdout_txt = run_full_probe(
        results_out=args.results_out,
        manifest_out=args.manifest_out,
        stdout_out=args.stdout_out,
    )
    print(stdout_txt, end="", flush=True)
    ok, errs, _ = validate_archive(
        res_doc,
        manifest_doc=man_doc,
        manifest_was_supplied=True,
        stdout_text=stdout_txt,
        stdout_was_supplied=True,
        replay_mode="none",
        script_path=pathlib.Path(__file__),
    )
    if not ok:
        print(f"Post-run validation failed: {errs}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
