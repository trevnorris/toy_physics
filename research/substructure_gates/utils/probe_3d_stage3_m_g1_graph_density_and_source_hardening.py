#!/usr/bin/env python3
"""
Probe 55 (probe55_v3): Track 1 Hardening -- Wilson Mass-Placement Reconciliation,
Falsifiable Rank-1 Density-Gradient Test, Squishy-Grain Flat-Space Compression
Waves, Metric-Gauge Completion, and Direct Trapped-Packet Source Derivatives.

Directly resolves every microscopic graph and source question raised in the
independent reviews of Probes 50 -> 53 -> 54 and the squishy-grain compression
wave hypothesis, on the exact frozen Probe 50 and Probe 53 graph realizations:

Modules:
  P55A   : 5 exact SymPy derivations (T1-T5):
           (T1) Exact Wilson mass-placement identity Q_pasted - Q_50 = m r_W ell L_sp^cov
                in BOTH D=4 (even) and D=5 (odd) without requiring [D, R] = 0, plus
                continuum dense Gaussian dispersion slopes Z_kin = 1 (Q_50) vs
                1 + m r_W ell (Q_pasted);
           (T2) Exact two-parameter decomposition of Delta H = H_raw - H_remap =
                alpha u u^T + beta (u w^T + w u^T) constrained by v_vp^T Delta H v_vp = 0
                on the volume-preserving ripple v_vp = (-d, 1), pure rank-1 ratio 1:d:d^2
                (1:3:9 in D=4, 1:4:16 in D=5), and exact gamma-shift identity;
           (T3) Exact flat-space periodic coordinate change y = z + (eps/q) sin(q z),
                R === 0, continuum degree-normalized potential (I-W)/t = -Delta + (Delta p)/p,
                and exact 1D k=+-1 degeneracy split e^{-t}(1 - e^{-4t})/t -> 4;
           (T4) Full diagonal Killing-metric EH quadratic action in D=4,5: exact
                longitudinal h_zz decoupling, zero-free-parameter transverse shear
                H_tt = M_D q^2 = -2 H_ps / (d-1) (H_hh = H_tt/4), and gauge-breaking
                counterterm invisible on (phi, psi) yet shifting H_tt and H_LL;
           (T5) Exact Lorentzian source derivatives rho = +dE/dphi|_Q, j = +dE/dpsi|_Q,
                gamma = 1/(d - 2 - j/rho), rigid-box massless photon j/rho = -1 (gamma=1/2,
                active mass rho + 3P = 2 rho), and Derrick/Laue balance j_tot = 0 (gamma=1)
                for self-consistently confined light-in-a-box and 3D Q-ball solitons.
  P55B.1 : Wilson mass-placement reconciliation (Q_50 vs Q_pasted vs Q_pasted_Zkin_matched):
           exact entrywise identity on curved D=4 & D=5 graphs, exact 6-seed Probe 50
           D=5 benchmark reproduction (N=192, L=4, ell=0.6, m=r_W=0.7), full (phi, psi)
           Hessians on frozen Probe 53 D=4 & D=5 (8 seeds each), and equal-mass
           degenerate-sea vacuum shift Gamma(m) - Gamma(m_ref) + first two mass
           derivatives under graph refinement (D=4 & D=5 N=160->240->320 + odd-sided tie-free
           D=4 3^4 & 5^4 crystals).
  P55B.2 : Falsifiable rank-1 Delta H = H_raw - H_remap test & proper-volume quadrature
           weighting on frozen Probe 53 D=4 & D=5 (8 seeds each, use_c0=True, common
           H(0) subtraction) at q1 and 2*q1: paired signed entries, alpha/beta
           rank-1/rank-2 decomposition, volume-preserving ripple (-d, 1), det(H),
           genuine model vs measured-denominator gamma-shift tests, all-8-seed
           eps=0.005 convergence, and comparison against proper-volume weighting
           d_i = sum_j K_ij J_j, W_ij = K_ij sqrt(J_i J_j / (d_i d_j)).
  P55B.3 : Flat-space periodic coordinate change & squishy-grain compression-wave test:
           (a) separable 1D/5D torus benchmark (K_ii=1) reproducing (n, q*ell) = (128, 0.5),
           (512, 0.125), (1024, 0.125), (1024, 0.0625) + dense-vs-sparse full trace sweep;
           (b) full balanced n_s = 2 n_f disordered D=4 & D=5 RGGs (8 seeds each,
           q1 and 2*q1) comparing relabeled grains (exact null), fixed coordinate
           sites (squishy-grain bulk compressibility C_comp), and proper-volume
           quadrature weighting (scalar, spinor, and total separately).
  P55B.4 : Metric-gauge completion on frozen Probe 53 D=4 & D=5 (8 seeds each, same
           use_c0=True volume and H(0) subtraction): transverse shear H_tt vs
           -2 H_ps/(d-1), pure longitudinal h_zz decoupling (H_LL, H_pL, H_sL, H_TL)
           under remap_z vs vol_weight vs raw, and rotated momentum (q along x_1 vs z)
           on cubic D=4 boxes.
  P55B.5 : Direct trapped-packet source derivatives (rho, j, j/rho, gamma) at fixed Q:
           standalone Gaussian KG packets (m=10, 3, 1 in 1D & 3D), exact Probe 53 G5b
           synchronized 2-body initial preparations (10/10, 10/15, 18/18), rigid-box
           3D massless photon (wall excluded -> j/rho = -1, gamma = 1/2), equilibrium
           3D MIT bag and elastic-shell light-in-a-box (j_tot = 0, gamma = 1), and
           live numerical 3D spherical relativistic Q-ball soliton (2x refined,
           equilibrium vs squeezed must-fail control).
  P55C   : Derived diagnostic verdict table + strict defensive standalone validator.
"""

from __future__ import annotations

import argparse
import builtins
import concurrent.futures as cf
import hashlib
import importlib.util
import json
import math
import os
import platform
import re
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.special as sps
import sympy as sp

PROBE_ID = "probe55_v3"
REPO_ROOT = Path(__file__).resolve().parents[3]
SCRIPT_PATH = Path(__file__).resolve()
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
DEFAULT_JSON_PATH = RESULTS_DIR / "probe55_3d_stage3_m_g1_graph_density_and_source_hardening_results.json"
DEFAULT_STDOUT_PATH = RESULTS_DIR / "probe55_3d_stage3_m_g1_graph_density_and_source_hardening_stdout.txt"

UPSTREAM_P50_PY = REPO_ROOT / "research" / "substructure_gates" / "utils" / "probe_3d_stage3_stageB_finite_grain_graphs.py"
UPSTREAM_P50_JSON = RESULTS_DIR / "probe50_3d_stage3_stageB_finite_grain_graphs_results.json"
UPSTREAM_P53_PY = REPO_ROOT / "research" / "substructure_gates" / "utils" / "probe_3d_stage3_m_g1_grain_graph_backreaction.py"
UPSTREAM_P53_JSON = RESULTS_DIR / "probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json"

PINNED_P50_PY_SHA256 = "4f112effc1775de62962f6b8e1512c701205d6612ef78de94d4fe0a1b10b5dd5"
PINNED_P50_JSON_SHA256 = "0ba76769bea353fd7588dfe2e0a467542fb9953603f252370d9b07f8d7af4b46"
PINNED_P50_PAYLOAD_SHA256 = "73fc1dfc8cf16f158c7dc4bb3b70726badba7617a6d0a3bddb4d2558907946be"
PINNED_P53_PY_SHA256 = "2df466c210e77816e767d8e016a564f88c5ddd04bad168dd0449597442454324"
PINNED_P53_JSON_SHA256 = "6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390"
PINNED_P53_PAYLOAD_SHA256 = "9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f"

GL12_X, GL12_W_RAW = np.polynomial.legendre.leggauss(12)
GL12_S = 0.5 * (GL12_X + 1.0)
GL12_W = 0.5 * GL12_W_RAW
GL8_X, GL8_W_RAW = np.polynomial.legendre.leggauss(8)
GL8_S1 = 0.25 * (GL8_X + 1.0)
GL8_W1 = 0.25 * GL8_W_RAW
GL8_S2 = 0.5 + 0.25 * (GL8_X + 1.0)
GL8_W2 = 0.25 * GL8_W_RAW

_VER_RE = re.compile(r"^[0-9]+\.[0-9]+(?:\.[0-9]+)?(?:(?:a|b|rc)[0-9]+|\.post[0-9]+|\.dev[0-9]+)?\Z", re.ASCII)
_HEX64_RE = re.compile(r"^[0-9a-f]{64}\Z", re.ASCII)
_WARN_CAT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*\Z", re.ASCII)
_ASCII_DIGITS_RE = re.compile(r"^[0-9]+\Z", re.ASCII)
_MAX_CONTAINER_DEPTH = 48
_MAX_SAFE_INT = 1 << 53
_MAX_SAFE_FLOAT = 1e100
_MAX_WORKERS = 8
_MAX_RUNTIME_S = 1e7

# Frozen Probe 53 D=4 and D=5 box parameters
P53_D4_TAG = "p53_d4_big"
P53_D4_N = 320
P53_D4_LS = [5.2, 5.2, 5.2, 7.2]
P53_D4_ELL = 0.65
P53_D4_M0 = 1.4
P53_D4_RW = 0.7
P53_D4_ACUT = 0.65

P53_D5_TAG = "p53_d5_big"
P53_D5_N = 320
P53_D5_LS = [4.6, 4.6, 4.6, 4.6, 6.4]
P53_D5_ELL = 0.62
P53_D5_M0 = 1.4
P53_D5_RW = 0.7
P53_D5_ACUT = 0.62

N_SEEDS_MAIN = 8
N_SEEDS_REFINE = 4
N_SEEDS_ROT = 4
EPS_METRIC = 0.04


# ==============================================================================
# UTILITY, TYPE-EXACTNESS & PROVENANCE HELPERS
# ==============================================================================


def _is_int(x: Any) -> bool:
    return type(x) is int and abs(x) <= _MAX_SAFE_INT


def _is_num(x: Any) -> bool:
    if type(x) is int:
        return abs(x) <= _MAX_SAFE_INT
    if type(x) is float:
        return math.isfinite(x) and abs(x) <= _MAX_SAFE_FLOAT
    return False


def _is_nonneg_num(x: Any) -> bool:
    return _is_num(x) and float(x) >= 0.0


def _floats_match(sv: Any, rv: float, rel_tol: float = 1e-9, abs_tol: float = 1e-13) -> bool:
    if not _is_num(sv):
        return False
    sf = float(sv)
    if rv == 0.0:
        return abs(sf) <= abs_tol
    if abs(rv) > abs_tol and ((sf > 0.0) != (rv > 0.0)):
        return False
    return abs(sf - rv) <= rel_tol * abs(rv) + abs_tol


def _check_depth_and_types(obj: Any, depth: int = 0) -> bool:
    if depth > _MAX_CONTAINER_DEPTH:
        return False
    t = type(obj)
    if obj is None or t is bool or t is str:
        return True
    if t is int:
        return abs(obj) <= _MAX_SAFE_INT
    if t is float:
        return math.isfinite(obj) and abs(obj) <= _MAX_SAFE_FLOAT
    if t is list:
        return all(_check_depth_and_types(v, depth + 1) for v in obj)
    if t is dict:
        return all(type(k) is str and _check_depth_and_types(v, depth + 1) for k, v in obj.items())
    return False


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _strip_exact_runtime_paths(modules: dict[str, Any]) -> dict[str, Any]:
    """Strip ONLY explicitly enumerated runtime fields: P55A.runtime_s and P55B.runtime_s."""
    out: dict[str, Any] = {}
    for k, v in modules.items():
        if k in ("P55A", "P55B") and type(v) is dict:
            out[k] = {sk: sv for sk, sv in v.items() if sk != "runtime_s"}
        else:
            out[k] = v
    return out


def _compute_payload_sha256(modules: dict[str, Any]) -> str:
    return hashlib.sha256(_canonical_json_bytes(_strip_exact_runtime_paths(modules))).hexdigest()


def _compute_envelope_digest(
    probe_id: str, provenance: dict[str, Any], n_workers_used: int, payload_sha256: str
) -> str:
    obj = {
        "probe_id": probe_id,
        "provenance": provenance,
        "n_workers_used": int(n_workers_used),
        "payload_sha256": payload_sha256,
    }
    return hashlib.sha256(_canonical_json_bytes(obj)).hexdigest()


def _mean_se(vals: list[float] | np.ndarray) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=np.float64)
    m = float(np.mean(arr))
    if arr.size <= 1:
        return m, 0.0
    return m, float(np.std(arr, ddof=1) / math.sqrt(arr.size))


def _jackknife_ratio_se(num: np.ndarray, den: np.ndarray) -> float | None:
    n = num.size
    if n <= 1:
        return None
    s_num = float(np.sum(num))
    s_den = float(np.sum(den))
    jvals = []
    for i in range(n):
        dn = s_den - float(den[i])
        if abs(dn) <= 1e-18:
            return None
        jvals.append((s_num - float(num[i])) / dn)
    arr = np.asarray(jvals, dtype=np.float64)
    jm = float(np.mean(arr))
    return float(math.sqrt(((n - 1.0) / n) * float(np.sum((arr - jm) ** 2))))


def _jackknife_fn_se(arr: np.ndarray, fn) -> float | None:
    n = arr.shape[0]
    if n <= 1:
        return None
    s_all = np.sum(arr, axis=0)
    jvals = []
    for i in range(n):
        m_i = (s_all - arr[i]) / float(n - 1)
        v = fn(m_i)
        if v is None or not math.isfinite(v):
            return None
        jvals.append(v)
    ja = np.asarray(jvals, dtype=np.float64)
    jm = float(np.mean(ja))
    return float(math.sqrt(((n - 1.0) / n) * float(np.sum((ja - jm) ** 2))))


def _det_uniform_box(tag: str, n_pts: int, Ls: list[float]) -> np.ndarray:
    """Exact Probe 53 deterministic SHA-256 counter-mode coordinate sampler."""
    dim = len(Ls)
    out = np.empty((n_pts, dim), dtype=np.float64)
    for i in range(n_pts):
        for c in range(dim):
            h = hashlib.sha256(f"{tag}:{i}:{c}".encode("utf-8")).digest()
            u = int.from_bytes(h[:8], "big") / float(1 << 64)
            out[i, c] = u * Ls[c]
    return out


def _crystal_nd(n_side: int, Ls: list[float]) -> np.ndarray:
    grids = [np.linspace(0.0, L, n_side, endpoint=False) for L in Ls]
    mg = np.meshgrid(*grids, indexing="ij")
    return np.stack([g.ravel() for g in mg], axis=1)


def _trapz_dx(y: np.ndarray, dx: float) -> float:
    return float(dx * (np.sum(y) - 0.5 * (y[0] + y[-1])))


def _min_image_box(d: np.ndarray, Ls: np.ndarray) -> np.ndarray:
    return d - Ls * np.round(d / Ls)


def _check_warnoptions_strict(warnopts: Any) -> bool:
    if type(warnopts) is not list or len(warnopts) == 0:
        return False
    has_global_error = False
    for entry in warnopts:
        if type(entry) is not str or "\n" in entry or "\r" in entry:
            return False
        s = entry.strip()
        if s == "error":
            has_global_error = True
            continue
        parts = s.split(":")
        if len(parts) > 5 or parts[0].strip() != "error":
            return False
        if len(parts) >= 3 and parts[2].strip() != "":
            cat_name = parts[2].strip()
            if not _WARN_CAT_RE.fullmatch(cat_name):
                return False
            cat_cls = getattr(builtins, cat_name, None)
            if not (isinstance(cat_cls, type) and issubclass(cat_cls, Warning)):
                return False
        if len(parts) == 5 and parts[4].strip() != "":
            ln_str = parts[4].strip()
            if not _ASCII_DIGITS_RE.fullmatch(ln_str) or len(ln_str) > 7 or int(ln_str) > 1_000_000:
                return False
    return has_global_error


def _check_version_str(v: Any) -> bool:
    return type(v) is str and bool(_VER_RE.fullmatch(v))


def _check_upstream_pins() -> dict[str, Any]:
    missing = [str(p) for p in (UPSTREAM_P50_PY, UPSTREAM_P50_JSON, UPSTREAM_P53_PY, UPSTREAM_P53_JSON) if not p.is_file()]
    if missing:
        return {"verified": False, "missing": missing}
    s50 = _file_sha256(UPSTREAM_P50_PY)
    s50j = _file_sha256(UPSTREAM_P50_JSON)
    j50 = json.loads(UPSTREAM_P50_JSON.read_text(encoding="utf-8"))
    p50_payload = str(j50.get("payload_sha256", ""))
    p50_valid = bool(j50.get("run_valid") is True)
    s53 = _file_sha256(UPSTREAM_P53_PY)
    s53j = _file_sha256(UPSTREAM_P53_JSON)
    j53 = json.loads(UPSTREAM_P53_JSON.read_text(encoding="utf-8"))
    p53_payload = str(j53.get("payload_sha256", ""))
    p53_valid = bool(j53.get("results", {}).get("P53C", {}).get("run_valid") is True)
    verified = bool(
        s50 == PINNED_P50_PY_SHA256
        and s50j == PINNED_P50_JSON_SHA256
        and p50_payload == PINNED_P50_PAYLOAD_SHA256
        and p50_valid
        and s53 == PINNED_P53_PY_SHA256
        and s53j == PINNED_P53_JSON_SHA256
        and p53_payload == PINNED_P53_PAYLOAD_SHA256
        and p53_valid
    )
    return {
        "probe50_py_sha256": s50,
        "probe50_json_sha256": s50j,
        "probe50_payload_sha256": p50_payload,
        "probe50_run_valid": p50_valid,
        "probe53_py_sha256": s53,
        "probe53_json_sha256": s53j,
        "probe53_payload_sha256": p53_payload,
        "probe53_run_valid": p53_valid,
        "verified": verified,
    }


def _load_module_readonly(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load module spec for {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# ==============================================================================
# P55A: EXACT SYMPY DERIVATIONS (T1 - T5)
# ==============================================================================


def run_p55a_symbolic() -> dict[str, Any]:
    t0 = time.perf_counter()
    proofs: dict[str, Any] = {}

    # T1: Exact Wilson mass-placement identity in D=4 (even) and D=5 (odd) + continuum Z_kin
    m, r_W, ell, p = sp.symbols("m r_W ell p", real=True, positive=True)
    # (1a) General non-commuting abstract operator proofs (NO [D, R] = 0 assumption):
    D_nc, R_nc, g4_nc = sp.symbols("D_nc R_nc g4_nc", commutative=False)
    # Odd D: D_nc^H = -D_nc (anti-Hermitian), R_nc^H = +R_nc (Hermitian):
    # Q_pasted = (-D_nc + R_nc + m)*(D_nc + R_nc + m), Q_50 = (-D_nc + R_nc)*(D_nc + R_nc) + m^2
    t1_abs_odd_res = sp.expand((-D_nc + R_nc + m) * (D_nc + R_nc + m) - ((-D_nc + R_nc) * (D_nc + R_nc) + m**2) - 2 * m * R_nc)
    # Even D: Hermitian H_pasted = D_nc + R_nc*g4_nc + m*g4_nc, H_m0 = D_nc + R_nc*g4_nc
    # Using ONLY g4^2 = 1, g4*D = -D*g4, g4*R = R*g4 (and NEVER commuting D with R!):
    diff_even_raw = sp.expand((D_nc + R_nc * g4_nc + m * g4_nc) ** 2 - ((D_nc + R_nc * g4_nc) ** 2 + m**2))
    # Reduce canonical order by moving g4_nc right via g4*D -> -D*g4, g4*R -> R*g4, g4^2 -> 1
    diff_even_red = diff_even_raw.subs(g4_nc * D_nc, -D_nc * g4_nc).subs(g4_nc * R_nc, R_nc * g4_nc).subs(g4_nc**2, 1)
    diff_even_red = sp.expand(diff_even_red).subs(g4_nc**2, 1)
    t1_abs_even_res = sp.expand(diff_even_red - 2 * m * R_nc)

    # (1b) Concrete non-commuting symbolic matrix checks in odd & even D
    a1, a2, b1, b2, c1, c2 = sp.symbols("a1 a2 b1 b2 c1 c2", real=True)
    D5 = sp.Matrix([[sp.I * a1, b1 + sp.I * b2], [-b1 + sp.I * b2, sp.I * a2]])
    R5 = sp.Matrix([[c1, c2], [c2, -c1]])
    I2 = sp.eye(2)
    Q50_odd = (D5 + R5).H * (D5 + R5) + m**2 * I2
    Qp_odd = (D5 + R5 + m * I2).H * (D5 + R5 + m * I2)
    t1_odd_res = sp.simplify(Qp_odd - Q50_odd - 2 * m * R5)
    t1_odd_noncomm = bool(sp.simplify(D5 * R5 - R5 * D5) != sp.zeros(2))

    Z2 = sp.zeros(2)
    g4_s = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    B_blk = sp.Matrix([[a1 + sp.I * a2, b1], [b2, c1 + sp.I * c2]])
    D4 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, B_blk), sp.Matrix.hstack(B_blk.H, Z2))
    R4 = sp.Matrix.vstack(sp.Matrix.hstack(R5, Z2), sp.Matrix.hstack(Z2, R5))
    H_pasted_4 = D4 + (m * sp.eye(4) + R4) * g4_s
    H_m0_4 = D4 + R4 * g4_s
    Q50_even = H_m0_4 * H_m0_4 + m**2 * sp.eye(4)
    Qp_even = H_pasted_4 * H_pasted_4
    t1_even_res = sp.simplify(Qp_even - Q50_even - 2 * m * R4)
    t1_even_noncomm = bool(sp.simplify(D4 * R4 - R4 * D4) != sp.zeros(4))

    # Continuum dense Gaussian dispersion
    tp = sp.exp(-ell**2 * p**2 / 2)
    lam_sc = (2 / ell**2) * (1 - tp) + m**2
    lam_50 = p**2 * tp**2 + (r_W / ell) ** 2 * (1 - tp) ** 2 + m**2
    lam_pasted = p**2 * tp**2 + (m + (r_W / ell) * (1 - tp)) ** 2
    z_sc = sp.simplify(sp.series(lam_sc, p, 0, 4).removeO().coeff(p, 2))
    z_50 = sp.simplify(sp.series(lam_50, p, 0, 4).removeO().coeff(p, 2))
    z_pasted = sp.simplify(sp.series(lam_pasted, p, 0, 4).removeO().coeff(p, 2))
    z_p50_val = float(z_pasted.subs({m: sp.Rational(7, 10), r_W: sp.Rational(7, 10), ell: sp.Rational(3, 5)}))
    t1_ok = bool(
        t1_abs_odd_res == 0
        and t1_abs_even_res == 0
        and t1_odd_res == sp.zeros(2)
        and t1_odd_noncomm
        and t1_even_res == sp.zeros(4)
        and t1_even_noncomm
        and z_sc == 1
        and z_50 == 1
        and sp.simplify(z_pasted - (1 + m * r_W * ell)) == 0
        and abs(z_p50_val - 1.294) < 1e-12
    )
    proofs["T1_wilson_mass_placement_and_continuum_zkin"] = {
        "passed": t1_ok,
        "abstract_odd_D_noncommuting_identity_zero": bool(t1_abs_odd_res == 0),
        "abstract_even_D_noncommuting_identity_zero": bool(t1_abs_even_res == 0),
        "odd_D_noncommuting_identity_zero": bool(t1_odd_res == sp.zeros(2)),
        "even_D_noncommuting_identity_zero": bool(t1_even_res == sp.zeros(4)),
        "Z_kin_scalar": str(z_sc),
        "Z_kin_Q50": str(z_50),
        "Z_kin_Qpasted": str(z_pasted),
        "Z_kin_Qpasted_at_P50_params": z_p50_val,
    }

    # T2: Arbitrary symmetric 2x2 converse + two-parameter density-shift decomposition + exact gamma-shift identities
    d_s, alp, bet, hpp_r, hps_r, hss_r = sp.symbols("d alp bet hpp_r hps_r hss_r", real=True)
    A_m, B_m, C_m = sp.symbols("A_m B_m C_m", real=True)
    q_s = sp.Symbol("q", real=True, positive=True)
    u_vec = sp.Matrix([1, d_s])
    w_vec = sp.Matrix([0, 1])
    v_vp = sp.Matrix([-d_s, 1])
    # Converse proof: start from an ARBITRARY symmetric 2x2 matrix M = [[A, B], [B, C]] and impose ONLY v_vp^T M v_vp = 0
    M_arb = sp.Matrix([[A_m, B_m], [B_m, C_m]])
    vp_eq = sp.expand((v_vp.T * M_arb * v_vp)[0, 0])
    C_sol = sp.solve(vp_eq, C_m)[0]
    M_constrained = M_arb.subs(C_m, C_sol)
    dH_gen = alp * (u_vec * u_vec.T) + bet * (u_vec * w_vec.T + w_vec * u_vec.T)
    converse_res = sp.simplify(M_constrained - dH_gen.subs({alp: A_m, bet: B_m - d_s * A_m}))
    vp_quad = sp.simplify((v_vp.T * dH_gen * v_vp)[0, 0])
    # Rank-1 entries & ratio check
    dH_r1 = alp * q_s**2 * (u_vec * u_vec.T)
    r1_d3 = [int(x) for x in [dH_r1[0, 0].subs({alp: 1, q_s: 1, d_s: 3}), dH_r1[0, 1].subs({alp: 1, q_s: 1, d_s: 3}), dH_r1[1, 1].subs({alp: 1, q_s: 1, d_s: 3})]]
    r1_d4 = [int(x) for x in [dH_r1[0, 0].subs({alp: 1, q_s: 1, d_s: 4}), dH_r1[0, 1].subs({alp: 1, q_s: 1, d_s: 4}), dH_r1[1, 1].subs({alp: 1, q_s: 1, d_s: 4})]]
    # Exact gamma shift under rank-1 hypothesis AND general two-parameter form (using genuine model denominators!)
    gam_rem = hps_r / hss_r
    gam_raw_r1 = (hps_r + d_s * alp) / (hss_r + d_s**2 * alp)
    shift_r1_res = sp.simplify((gam_raw_r1 - gam_rem) - d_s * alp * (1 - d_s * gam_rem) / (hss_r + d_s**2 * alp))
    gam_raw_gen = (hps_r + d_s * alp + bet) / (hss_r + d_s**2 * alp + 2 * d_s * bet)
    shift_gen_res = sp.simplify(
        (gam_raw_gen - gam_rem)
        - (d_s * alp * (1 - d_s * gam_rem) + bet * (1 - 2 * d_s * gam_rem)) / (hss_r + d_s**2 * alp + 2 * d_s * bet)
    )
    beta_rel_res = sp.simplify((dH_gen[1, 1] - d_s**2 * dH_gen[0, 0]) - 2 * d_s * (dH_gen[0, 1] - d_s * dH_gen[0, 0]))
    t2_ok = bool(
        converse_res == sp.zeros(2)
        and sp.simplify(C_sol - (2 * d_s * B_m - d_s**2 * A_m)) == 0
        and vp_quad == 0
        and r1_d3 == [1, 3, 9]
        and r1_d4 == [1, 4, 16]
        and shift_r1_res == 0
        and shift_gen_res == 0
        and beta_rel_res == 0
    )
    proofs["T2_rank1_and_two_param_density_shift"] = {
        "passed": t2_ok,
        "arbitrary_sym_converse_zero": bool(converse_res == sp.zeros(2)),
        "vp_constrained_C_formula": str(C_sol),
        "vp_quad_annihilated": str(vp_quad),
        "rank1_ratios_D4_d3": r1_d3,
        "rank1_ratios_D5_d4": r1_d4,
        "rank1_gamma_shift_res": str(shift_r1_res),
        "general_two_param_gamma_shift_res": str(shift_gen_res),
        "beta_relation_res": str(beta_rel_res),
    }

    # T3: Flat periodic coordinate change R === 0, continuum degree-normalized potential, & derived k=+-1 Fourier perturbation split
    z_v, t_v, eps_v = sp.symbols("z_v t_v eps_v", real=True, positive=True)
    coords3 = [sp.Symbol(f"c{k}", real=True) for k in range(4)]
    zf = coords3[3]
    Jf = 1 + eps_v * sp.cos(q_s * zf)
    gf = sp.diag(1, 1, 1, Jf**2)
    gfi = gf.inv()
    Gamf = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(4):
                acc = sp.Integer(0)
                for mu in range(4):
                    if gfi[a, mu] != 0:
                        acc += sp.Rational(1, 2) * gfi[a, mu] * (
                            sp.diff(gf[mu, b], coords3[c]) + sp.diff(gf[mu, c], coords3[b]) - sp.diff(gf[b, c], coords3[mu])
                        )
                Gamf[a][b][c] = sp.simplify(acc)
    R4_flat = sp.Integer(0)
    for b in range(4):
        for c in range(4):
            if gfi[b, c] == 0:
                continue
            Rbc = sp.Integer(0)
            for a in range(4):
                Rbc += sp.diff(Gamf[a][b][c], coords3[a]) - sp.diff(Gamf[a][b][a], coords3[c])
                for mu in range(4):
                    Rbc += Gamf[a][a][mu] * Gamf[mu][b][c] - Gamf[a][c][mu] * Gamf[mu][b][a]
            R4_flat += gfi[b, c] * Rbc
    R4_flat = sp.simplify(R4_flat)

    # Continuum degree-normalized operator expansion (I - S T S)/t = -Delta + (Delta p)/p + O(t)
    p_fn = sp.Function("p_fn")(z_v)
    f_fn = sp.Function("f_fn")(z_v)
    S_exp = 1 - (t_v / 2) * sp.diff(p_fn, z_v, 2) / p_fn
    Sf = sp.expand(S_exp * f_fn)
    TSf = Sf + t_v * sp.diff(Sf, z_v, 2)
    STSf = sp.expand(S_exp * TSf)
    op_lim = sp.simplify(sp.series((f_fn - STSf) / t_v, t_v, 0, 1).removeO())
    op_res = sp.simplify(op_lim - (-sp.diff(f_fn, z_v, 2) + (sp.diff(p_fn, z_v, 2) / p_fn) * f_fn))

    # First-order Fourier perturbation derivation of the k = +-1 split for q = 2 on L = 2 pi:
    # Proper-coordinate density p(y) = 1/J(z(y)) = 1 - eps cos(2 y) + O(eps^2);
    # Heat operator T = exp(t d_y^2) acts on exp(i k y) with eigenvalue exp(-t k^2);
    # S(y) = sqrt(p / (T p)) = 1 + c_S cos(2 y) + O(eps^2), with c_S derived from series of sqrt(p/(T p)).
    y_v = sp.Symbol("y_v", real=True)
    p_y = 1 - eps_v * sp.cos(2 * y_v)
    Tp_y = 1 - eps_v * sp.exp(-4 * t_v) * sp.cos(2 * y_v)
    S_y_1 = sp.series(sp.sqrt(p_y / Tp_y), eps_v, 0, 2).removeO()
    # Apply L_t = (I - S T S)/t to e^{-i y}: rewrite S_y_1 * e^{-i y} in Fourier harmonics {e^{-3iy}, e^{-iy}, e^{iy}}
    psi_m1 = sp.exp(-sp.I * y_v)
    S_psi = sp.expand(S_y_1.rewrite(sp.exp) * psi_m1)
    # Apply exact heat operator T (mode k -> exp(-t k^2)) to each harmonic e^{i k y}
    def _apply_T_harmonics(expr):
        res_t = sp.Integer(0)
        for k_m in (-3, -1, 1, 3):
            ck = sp.simplify(sp.integrate(expr * sp.exp(-sp.I * k_m * y_v), (y_v, 0, 2 * sp.pi)) / (2 * sp.pi))
            res_t += ck * sp.exp(-t_v * k_m**2) * sp.exp(sp.I * k_m * y_v)
        return res_t
    TS_psi = _apply_T_harmonics(S_psi)
    STS_psi = sp.series(sp.expand(S_y_1.rewrite(sp.exp) * TS_psi), eps_v, 0, 2).removeO()
    L_psi = sp.expand((psi_m1 - STS_psi) / t_v)
    offdiag_pm1 = sp.simplify(sp.integrate(sp.exp(-sp.I * y_v) * L_psi, (y_v, 0, 2 * sp.pi)) / (2 * sp.pi))
    # First-order degenerate splitting between k=+1 and k=-1 is 2 * |offdiag_pm1| / eps_v
    split_derived = sp.simplify(2 * offdiag_pm1 / eps_v)
    split_target = sp.exp(-t_v) * (1 - sp.exp(-4 * t_v)) / t_v
    split_match = sp.simplify(split_derived - split_target)
    split_lim0 = sp.limit(split_derived, t_v, 0)
    t3_ok = bool(R4_flat == 0 and op_res == 0 and split_match == 0 and split_lim0 == 4)
    proofs["T3_flat_coord_change_and_degree_norm_potential"] = {
        "passed": t3_ok,
        "ricci_4d_flat_coord_change": str(R4_flat),
        "continuum_degree_norm_potential_res": str(op_res),
        "fourier_offdiag_pm1": str(offdiag_pm1),
        "k_pm1_split_derived_formula": str(split_derived),
        "k_pm1_split_t0_limit": int(split_lim0),
    }

    # T4: Full diagonal metric EH quadratic action (D=4, D=5) derived DIRECTLY from metric Christoffels
    M_D = sp.symbols("M_D", real=True, positive=True)
    t4_dims: dict[str, Any] = {}
    t4_ok = True
    for dv in (3, 4):
        D = dv + 1
        cxs = [sp.Symbol(f"x{k}", real=True) for k in range(D)]
        zv = cxs[-1]
        lams = [sp.Symbol(f"lam{k}", real=True) for k in range(dv)]
        bet_z = sp.Symbol("bet_z", real=True)
        g_diag = sp.diag(*[sp.exp(2 * eps_v * lams[k] * sp.cos(q_s * zv)) for k in range(dv)], sp.exp(2 * eps_v * bet_z * sp.cos(q_s * zv)))
        gi_diag = g_diag.inv()
        sg_diag = sp.exp(eps_v * (sum(lams) + bet_z) * sp.cos(q_s * zv))
        # Direct Christoffel-to-Ricci computation from g_diag & gi_diag (no hand-entered Ricci formula)
        Gam_d = [[[sp.Integer(0) for _ in range(D)] for _ in range(D)] for _ in range(D)]
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    acc = sp.Integer(0)
                    for mu in range(D):
                        if gi_diag[a, mu] != 0:
                            d1 = sp.diff(g_diag[mu, b], cxs[c]) if c == D - 1 else 0
                            d2 = sp.diff(g_diag[mu, c], cxs[b]) if b == D - 1 else 0
                            d3 = sp.diff(g_diag[b, c], cxs[mu]) if mu == D - 1 else 0
                            if d1 != 0 or d2 != 0 or d3 != 0:
                                acc += sp.Rational(1, 2) * gi_diag[a, mu] * (d1 + d2 - d3)
                    if acc != 0:
                        Gam_d[a][b][c] = sp.simplify(acc)
        R_diag = sp.Integer(0)
        for b in range(D):
            Rbb = sp.Integer(0)
            for a in range(D):
                if a == D - 1:
                    Rbb += sp.diff(Gam_d[a][b][b], zv)
                if b == D - 1:
                    Rbb -= sp.diff(Gam_d[a][b][a], zv)
                for mu in range(D):
                    Rbb += Gam_d[a][a][mu] * Gam_d[mu][b][b] - Gam_d[a][b][mu] * Gam_d[mu][b][a]
            R_diag += gi_diag[b, b] * Rbb
        sR_diag = sg_diag * R_diag
        c2_d = sp.expand(sp.series(sR_diag, eps_v, 0, 3).removeO().coeff(eps_v, 2))
        avg_d = sp.simplify(sp.integrate(c2_d, (zv, 0, 2 * sp.pi / q_s)) * q_s / (2 * sp.pi))
        SE_d = sp.expand(-sp.Rational(1, 2) * M_D * avg_d)
        target_SE = sp.expand(sp.Rational(1, 4) * M_D * q_s**2 * (sum(x**2 for x in lams) - sum(lams) ** 2))
        se_res = sp.simplify(SE_d - target_SE)
        h_LL = sp.simplify(sp.diff(SE_d, bet_z, 2))
        t_sh = sp.Symbol("t_sh", real=True)
        subs_sh = {lams[0]: 0, lams[1]: t_sh, lams[2]: -t_sh, bet_z: 0}
        if dv == 4:
            subs_sh[lams[3]] = 0
        H_tt_e = sp.simplify(sp.diff(SE_d.subs(subs_sh), t_sh, 2))
        ph_s, ps_s = sp.symbols("ph_s ps_s", real=True)
        subs_pp = {lams[0]: ph_s, bet_z: ps_s}
        for k in range(1, dv):
            subs_pp[lams[k]] = ps_s
        H_ps_e = sp.simplify(sp.diff(SE_d.subs(subs_pp), ph_s, ps_s))
        sh_ratio_res = sp.simplify(H_tt_e - (-sp.Rational(2, dv - 1) * H_ps_e))

        T_tr = sum(lams) + bet_z
        ct_avg = sp.expand(
            sp.Rational(1, 2)
            * q_s**2
            * ((sum(x**2 for x in lams) + bet_z**2) - dv * (dv + 1) * bet_z**2 + 2 * dv * bet_z * T_tr - T_tr**2)
        )
        ct_on_pp = sp.simplify(ct_avg.subs(subs_pp))
        ct_on_tt = sp.simplify(sp.diff(ct_avg.subs(subs_sh), t_sh, 2))
        ct_on_LL = sp.simplify(sp.diff(ct_avg.subs({**{x: 0 for x in lams}}), bet_z, 2))
        d_ok = bool(se_res == 0 and h_LL == 0 and sh_ratio_res == 0 and ct_on_pp == 0 and ct_on_tt != 0 and ct_on_LL != 0)
        t4_ok = t4_ok and d_ok
        t4_dims[f"D{D}_d{dv}"] = {
            "SE_matches_formula": bool(se_res == 0),
            "derived_from_christoffels": True,
            "H_LL": str(h_LL),
            "H_tt": str(H_tt_e),
            "H_ps": str(H_ps_e),
            "H_tt_eq_neg2_over_dm1_H_ps": bool(sh_ratio_res == 0),
            "ct_on_phi_psi": str(ct_on_pp),
            "ct_shift_H_tt": str(ct_on_tt),
            "ct_shift_H_LL": str(ct_on_LL),
        }
    proofs["T4_full_diagonal_eh_shear_and_counterterm"] = {"passed": t4_ok, "dims": t4_dims}

    # T5: Direct source derivatives (rho, j), EH linear saddle derivation of gamma, & 3D Derrick virial derivation
    K_s, G_s, V_s, phi_s, psi_s, dv_s = sp.symbols("K_s G_s V_s phi_s psi_s dv_s", real=True, positive=True)
    rho_sym, j_sym, lam_sc_d = sp.symbols("rho_sym j_sym lam_sc_d", real=True, positive=True)
    phi_m, psi_m = sp.symbols("phi_m psi_m", real=True)
    # (5a) Derive gamma = -psi_m / phi_m = 1 / (d - 2 - j/rho) directly from linear EH saddle:
    # Total Euclidean/static-Lorentzian quadratic action for (phi_m, psi_m) coupled to (rho_sym, j_sym):
    # S_lin = (1/2) M_D q^2 [ -2 (d-1) phi_m psi_m - (d-1)(d-2) psi_m^2 ] + rho_sym phi_m + j_sym psi_m
    S_eh_src = sp.Rational(1, 2) * M_D * q_s**2 * (-2 * (dv_s - 1) * phi_m * psi_m - (dv_s - 1) * (dv_s - 2) * psi_m**2) + rho_sym * phi_m + j_sym * psi_m
    sol_saddle = sp.solve([sp.diff(S_eh_src, phi_m), sp.diff(S_eh_src, psi_m)], [phi_m, psi_m])
    gamma_derived_eh = sp.simplify(-sol_saddle[psi_m] / sol_saddle[phi_m])
    gamma_eh_res = sp.simplify(gamma_derived_eh - 1 / (dv_s - 2 - j_sym / rho_sym))

    # (5b) Canonical Hamiltonian E(phi, psi) at fixed (Psi, Pi) -> fixed charge Q:
    E_ham = sp.exp(phi_s - dv_s * psi_s) * K_s + sp.exp(phi_s + (dv_s - 2) * psi_s) * G_s + sp.exp(phi_s + dv_s * psi_s) * V_s
    rho_expr = sp.simplify(sp.diff(E_ham, phi_s).subs({phi_s: 0, psi_s: 0}))
    j_expr = sp.simplify(sp.diff(E_ham, psi_s).subs({phi_s: 0, psi_s: 0}))
    j_onshell = sp.simplify(j_expr.subs(K_s, G_s + V_s))
    j_over_rho_massless = sp.simplify((j_onshell / rho_expr.subs(K_s, G_s + V_s)).subs(V_s, 0))
    gam_massless_4d = sp.simplify(gamma_derived_eh.subs({dv_s: 3, j_sym: j_over_rho_massless * rho_sym}))

    # (5c) Derive 3D Derrick virial identity directly from spatial dilation u_lam(r) = u(lam r) at fixed Q:
    # E_3d(lam) = lam^3 K + lam^{-1} G + lam^{-3} V; stationarity dE_3d/dlam|_{lam=1} = 0 => 3 K - G - 3 V = 0
    E_derrick = lam_sc_d**3 * K_s + lam_sc_d**(-1) * G_s + lam_sc_d**(-3) * V_s
    derrick_eq = sp.simplify(sp.diff(E_derrick, lam_sc_d).subs(lam_sc_d, 1))
    G_derrick_sol = sp.solve(derrick_eq, G_s)[0]
    j_derrick_3d = sp.simplify(j_expr.subs({dv_s: 3, G_s: G_derrick_sol}))
    gam_derrick_4d = sp.simplify(gamma_derived_eh.subs({dv_s: 3, j_sym: j_derrick_3d, rho_sym: rho_expr.subs(dv_s, 3)}))
    t5_ok = bool(
        gamma_eh_res == 0
        and sp.simplify(rho_expr - (K_s + G_s + V_s)) == 0
        and sp.simplify(j_onshell + 2 * G_s) == 0
        and j_over_rho_massless == -1
        and gam_massless_4d == sp.Rational(1, 2)
        and sp.simplify(derrick_eq - (3 * K_s - G_s - 3 * V_s)) == 0
        and j_derrick_3d == 0
        and gam_derrick_4d == 1
    )
    proofs["T5_source_derivatives_and_laue_derrick_balance"] = {
        "passed": t5_ok,
        "gamma_derived_from_eh_saddle": str(gamma_derived_eh),
        "derrick_stationarity_eq": str(derrick_eq),
        "rho_formula": str(rho_expr),
        "j_onshell_free_kg": str(j_onshell),
        "j_over_rho_rigid_massless_box": str(j_over_rho_massless),
        "gamma_rigid_massless_box_4d": str(gam_massless_4d),
        "j_derrick_balanced_3d": str(j_derrick_3d),
        "gamma_derrick_balanced_4d": str(gam_derrick_4d),
    }

    return {
        "all_passed": all(v["passed"] for v in proofs.values()),
        "passed_count": sum(1 for v in proofs.values() if v["passed"]),
        "total_count": len(proofs),
        "proofs": proofs,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# UNIFIED GENERAL DIAGONAL KILLING-METRIC GRAPH OPERATOR BUILDER
# ==============================================================================


def _gamma_mats(D: int) -> tuple[list[np.ndarray], np.ndarray]:
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    if D == 3:
        return [s1, s2, s3], I2
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    I4 = np.eye(4, dtype=np.complex128)
    if D == 4:
        return [g0, g1, g2, g3], I4
    g4 = np.block([[I2, Z2], [Z2, -I2]])
    return [g0, g1, g2, g3, g4], I4


def _spin_exp_from_a(a_list: list[np.ndarray], gen_z: list[np.ndarray], Id: np.ndarray, sign: float) -> np.ndarray:
    norm = np.sqrt(sum(ak * ak for ak in a_list))
    c = np.cos(norm)
    sc = np.sinc(norm / math.pi)
    U = c[:, :, None, None] * Id[None, None, :, :]
    for ak, gk in zip(a_list, gen_z):
        U = U + (sign * sc * ak)[:, :, None, None] * gk[None, None, :, :]
    return U


def _exact_bessel_const_vol_z_map_general(
    u_z: np.ndarray, Lz: float, q: float, A_vol: float, D: int
) -> tuple[np.ndarray, float, float]:
    """Invert u = (1/I0(A)) int_0^z exp(A cos(q z')) dz' to machine precision."""
    if q == 0.0 or abs(A_vol) < 1e-15:
        c0 = -A_vol / float(D) if q == 0.0 else 0.0
        return u_z.copy(), float(c0), 0.0
    I0 = float(sps.iv(0, A_vol))
    c0 = -math.log(I0) / float(D)
    ns = np.arange(1, 21, dtype=np.float64)
    In_over_n = np.array([float(sps.iv(int(n), A_vol)) / n for n in ns], dtype=np.float64)
    z = u_z.copy()
    for _ in range(14):
        f = z + (2.0 / (q * I0)) * np.sum(In_over_n[None, :] * np.sin(q * z[:, None] * ns[None, :]), axis=1) - u_z
        fp = np.exp(A_vol * np.cos(q * z)) / I0
        dz = f / fp
        z -= dz
        if float(np.max(np.abs(dz))) < 1e-14:
            break
    inv_res = float(
        np.max(
            np.abs(
                z + (2.0 / (q * I0)) * np.sum(In_over_n[None, :] * np.sin(q * z[:, None] * ns[None, :]), axis=1) - u_z
            )
        )
    )
    return z, float(c0), inv_res


def _build_general_diag_rgg_operators(
    u_pts: np.ndarray,
    Ls: list[float],
    ell: float,
    m0: float,
    r_W: float,
    q: float,
    c_trans: list[float],
    c_z: float,
    remap_z: bool,
    use_c0: bool,
    vol_weight: bool = False,
    xi: float = 1.0,
    need_pasted: bool = True,
    need_q50: bool = True,
    need_lsp: bool = False,
) -> dict[str, Any]:
    """
    Unified general diagonal Killing-metric builder for
        ds^2 = sum_{a=0}^{d-1} exp(2*(c_trans[a]*cos(q*z) + c0)) (dx^a)^2
               + exp(2*(c_z*cos(q*z) + c0)) dz^2
    on a finite D-dimensional RGG (D = d+1 in {4, 5}).

    Reproduces Probe 53's _build_D_rgg_operators numerically to < 1e-12 when
    c_trans = [ep, es, ..., es], c_z = es, vol_weight = False.
    Also returns BOTH Q_pasted and Q_50 constituents (L_sc, D_op, R_op, L_sp_cov)
    so Wilson conventions can be compared on identical operators with zero drift.
    """
    N, D = u_pts.shape
    dv = D - 1
    if len(c_trans) != dv:
        raise ValueError(f"Expected {dv} transverse amplitudes, got {len(c_trans)}")
    Ls_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    pts = u_pts.copy()
    A_vol = float(sum(c_trans) + c_z)
    z_mapped, c0_exact, inv_res_raw = _exact_bessel_const_vol_z_map_general(u_pts[:, -1], Ls[-1], q, A_vol, D)
    if remap_z:
        pts[:, -1] = z_mapped
    c0 = c0_exact if use_c0 else 0.0
    inv_res = inv_res_raw if remap_z else 0.0

    dx = _min_image_box(pts[None, :, :] - pts[:, None, :], Ls_arr)
    d_tr = [dx[:, :, a] for a in range(dv)]
    dz = dx[:, :, -1]
    z_i = pts[:, -1][:, None]

    if q == 0.0:
        al_c = [ca + c0 for ca in c_trans]
        be_c = c_z + c0
        d2 = sum((d_tr[a] ** 2) * math.exp(2.0 * al_c[a]) for a in range(dv)) + (dz**2) * math.exp(2.0 * be_c)
        e_list = [math.exp(al_c[a]) * d_tr[a] for a in range(dv)] + [math.exp(be_c) * dz]
        a_h1 = [np.zeros((N, N), dtype=np.float64) for _ in range(dv)]
        a_h2 = [np.zeros((N, N), dtype=np.float64) for _ in range(dv)]
    else:
        z_s = z_i[:, :, None] + dz[:, :, None] * GL12_S[None, None, :]
        cos_zs = np.cos(q * z_s)
        al_s = [ca * cos_zs + c0 for ca in c_trans]
        be_s = c_z * cos_zs + c0

        arg = (q * dz[:, :, None] * GL12_S[None, None, :]) / (2.0 * math.pi)
        G_s = (
            -q
            * GL12_S[None, None, :]
            * np.sin(q * (z_i[:, :, None] + 0.5 * dz[:, :, None] * GL12_S[None, None, :]))
            * np.sinc(arg)
        )
        G_mean = np.sum(G_s * GL12_W[None, None, :], axis=2, keepdims=True)
        quad_drive = sum(c_trans[a] * (d_tr[a][:, :, None] ** 2) for a in range(dv)) - c_z * (dz[:, :, None] ** 2)
        z1p_s = (G_s - G_mean) * quad_drive

        inv_e2al = [np.sum(np.exp(-2.0 * al_s[a]) * GL12_W[None, None, :], axis=2) for a in range(dv)]
        e2be_avg = np.sum(np.exp(2.0 * be_s) * GL12_W[None, None, :], axis=2)
        dz_corr = np.sum((z1p_s**2) * GL12_W[None, None, :], axis=2)
        d2_raw = sum((d_tr[a] ** 2) / inv_e2al[a] for a in range(dv)) + (dz**2) * e2be_avg - dz_corr
        d2 = np.maximum(0.5 * (d2_raw + d2_raw.T), 0.0)

        z_m = z_i + 0.5 * dz
        cos_zm = np.cos(q * z_m)
        al_m = [ca * cos_zm + c0 for ca in c_trans]
        be_m = c_z * cos_zm + c0
        G_m = -q * 0.5 * np.sin(q * (z_i + 0.25 * dz)) * np.sinc((q * dz * 0.5) / (2.0 * math.pi))
        z1p_m = (G_m - G_mean[:, :, 0]) * (sum(c_trans[a] * (d_tr[a] ** 2) for a in range(dv)) - c_z * (dz**2))
        z1p_m = 0.5 * (z1p_m - z1p_m.T)

        e_list = [np.exp(-al_m[a]) * (d_tr[a] / inv_e2al[a]) for a in range(dv)] + [np.exp(be_m) * (dz + z1p_m)]
        e_list = [0.5 * (em - em.T) for em in e_list]
        e2_sum = sum(em * em for em in e_list)
        t_mask = e2_sum > 1e-18
        t_scale = np.where(t_mask, np.sqrt(d2 / np.where(t_mask, e2_sum, 1.0)), 1.0)
        e_list = [em * t_scale for em in e_list]

        def _int_a(sn: np.ndarray, wn: np.ndarray) -> list[np.ndarray]:
            zs = z_i[:, :, None] + dz[:, :, None] * sn[None, None, :]
            cz = np.cos(q * zs)
            sz = np.sin(q * zs)
            bes = c_z * cz + c0
            res = []
            for a in range(dv):
                ca = c_trans[a]
                if ca == 0.0:
                    res.append(np.zeros((N, N), dtype=np.float64))
                else:
                    als = ca * cz + c0
                    alps = -ca * q * sz
                    wa = np.sum(np.exp(-als - bes) * alps * wn[None, None, :], axis=2)
                    res.append(xi * 0.5 * (d_tr[a] / inv_e2al[a]) * wa)
            return res

        raw_h1 = _int_a(GL8_S1, GL8_W1)
        raw_h2 = _int_a(GL8_S2, GL8_W2)
        a_h1 = [0.5 * (h1 - h2.T) for h1, h2 in zip(raw_h1, raw_h2)]
        a_h2 = [0.5 * (h2 - h1.T) for h1, h2 in zip(raw_h1, raw_h2)]

    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    if vol_weight:
        if q == 0.0:
            J_site = np.full(N, math.exp(A_vol + D * c0), dtype=np.float64)
        else:
            J_site = np.exp(A_vol * np.cos(q * pts[:, -1]) + D * c0)
        deg = K @ J_site
        fac = np.sqrt(J_site / deg)
        Wn = K * fac[:, None] * fac[None, :]
    else:
        deg = np.sum(K, axis=1)
        inv_sq = 1.0 / np.sqrt(deg)
        Wn = K * inv_sq[:, None] * inv_sq[None, :]
    L_sc = (2.0 / (ell * ell)) * (np.eye(N) - Wn)

    g_dirs, Id = _gamma_mats(D)
    g_z = g_dirs[-1]
    gen_z = [g_dirs[k] @ g_z for k in range(dv)]
    U_h1 = _spin_exp_from_a(a_h1, gen_z, Id, +1.0)
    U_h2 = _spin_exp_from_a(a_h2, gen_z, Id, +1.0)
    U_full = U_h1 @ U_h2

    E_mat = sum(e_list[k][:, :, None, None] * g_dirs[k] for k in range(D))
    w_coef = r_W / ell
    idx = np.arange(N)
    sdim = Id.shape[0]
    # Covariant spinor Laplacian L_sp^cov = (2/ell^2) (I - Wn U_full) (built only when explicitly requested)
    L_sp_cov = None
    if need_lsp and r_W > 0.0:
        R_raw_blk = -w_coef * Wn[:, :, None, None] * U_full
        R_raw_blk[idx, idx] += w_coef * Id
        L_sp_cov = ((2.0 / (r_W * ell)) * R_raw_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)

    H_m0 = None
    H_pasted = None
    if D == 4:
        g4 = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128)
        K_blk = (1j / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
        W_m0_blk = -w_coef * Wn[:, :, None, None] * (g4 @ U_full)
        W_m0_blk[idx, idx] += w_coef * g4
        if need_q50:
            H_m0 = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
        if need_pasted:
            W_m0_blk[idx, idx] += m0 * g4
            H_pasted = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
    else:
        K_blk = (1.0 / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
        W_m0_blk = -w_coef * Wn[:, :, None, None] * U_full
        W_m0_blk[idx, idx] += w_coef * Id
        if need_q50:
            H_m0 = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
        if need_pasted:
            W_m0_blk[idx, idx] += m0 * Id
            H_pasted = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)

    return {
        "L_sc": L_sc,
        "H_m0": H_m0,
        "H_pasted": H_pasted,
        "L_sp_cov": L_sp_cov,
        "mean_deg": float(np.mean(deg)),
        "inv_res": float(inv_res),
    }


def _eval_actions_from_ops(
    ops: dict[str, Any], D: int, Vol: float, ell: float, m0: float, r_W: float, a_cut: float, modes: tuple[str, ...]
) -> dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]]:
    """
    Evaluate (TrLog, SmoothK0) scalar/dirac/total densities for requested Wilson modes:
      - 'pasted': Q_pasted = H_pasted^H H_pasted
      - 'q50':    Q_50     = H_m0^H H_m0 + m0^2 I
      - 'zkin':   Q_pasted rescaled to unit continuum kinetic slope Z_kin = 1:
                  e_eff = m0^2 + (e_pasted - m0^2) / (1 + m0 r_W ell)
    """
    L_sc = ops["L_sc"]
    e_sc = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.T), lower=True, check_finite=False, overwrite_a=True), 0.0)
    c_uv_b = 2.0 / (ell * ell) + m0 * m0
    n_sc_real = 4.0
    gb_log = 0.5 * n_sc_real * float(np.sum(np.log((e_sc + m0 * m0) / c_uv_b))) / Vol
    gb_k0 = -n_sc_real * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(e_sc + m0 * m0)))) / Vol

    out: dict[str, tuple[tuple[float, float, float], tuple[float, float, float]]] = {}
    need_pasted = ("pasted" in modes) or ("zkin" in modes)
    if need_pasted:
        Hp = ops["H_pasted"]
        if D == 4:
            ef = sla.eigvalsh(0.5 * (Hp + Hp.conj().T), lower=True, check_finite=False, overwrite_a=True)
            ep2 = np.maximum(ef * ef, 1e-30)
        else:
            Qp = blas.zherk(1.0, Hp, trans=2, lower=1)
            ep2 = np.maximum(sla.eigvalsh(Qp, lower=True, check_finite=False, overwrite_a=True), 1e-30)
        c_uv_f = (m0 + r_W / ell) ** 2
        if "pasted" in modes:
            gf_l = -0.5 * float(np.sum(np.log(ep2 / c_uv_f))) / Vol
            gf_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(ep2)))) / Vol
            out["pasted"] = ((gb_log, gf_l, gb_log + gf_l), (gb_k0, gf_k, gb_k0 + gf_k))
        if "zkin" in modes:
            z_kin = 1.0 + m0 * r_W * ell
            ez2 = np.maximum(m0 * m0 + (ep2 - m0 * m0) / z_kin, 1e-30)
            c_uv_z = m0 * m0 + (c_uv_f - m0 * m0) / z_kin
            gf_l = -0.5 * float(np.sum(np.log(ez2 / c_uv_z))) / Vol
            gf_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(ez2)))) / Vol
            out["zkin"] = ((gb_log, gf_l, gb_log + gf_l), (gb_k0, gf_k, gb_k0 + gf_k))

    if "q50" in modes:
        Hm = ops["H_m0"]
        if D == 4:
            ef0 = sla.eigvalsh(0.5 * (Hm + Hm.conj().T), lower=True, check_finite=False, overwrite_a=True)
            e50 = np.maximum(ef0 * ef0 + m0 * m0, 1e-30)
        else:
            Q50 = blas.zherk(1.0, Hm, trans=2, lower=1)
            Q50.flat[:: Q50.shape[0] + 1] += m0 * m0
            e50 = np.maximum(sla.eigvalsh(Q50, lower=True, check_finite=False, overwrite_a=True), 1e-30)
        c_uv_50 = (r_W / ell) ** 2 + m0 * m0
        gf_l = -0.5 * float(np.sum(np.log(e50 / c_uv_50))) / Vol
        gf_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(e50)))) / Vol
        out["q50"] = ((gb_log, gf_l, gb_log + gf_l), (gb_k0, gf_k, gb_k0 + gf_k))

    return out


# ==============================================================================
# WORKER FUNCTIONS FOR PARALLEL DETERMINISTIC EVALUATION
# ==============================================================================


def _worker_p55b2_seed(args: tuple) -> dict[str, Any]:
    """
    Unified per-seed worker for P55B.2: evaluates a00 ONCE and shares it across q0,
    q1_{remap,raw,volw}, and q2_{remap,raw,volw}, passing exact need_pasted/need_q50
    flags so unused spinor operators are never built or diagonalized.
    """
    tag, seed, N, Ls, ell, m0, r_W, a_cut, eps = args
    u_pts = _det_uniform_box(f"{tag}_s{seed}", N, Ls)
    D = len(Ls)
    dv = D - 1
    Vol = float(np.prod(Ls))
    q1 = 2.0 * math.pi / Ls[-1]
    q2 = 2.0 * q1
    e_vp = eps / float(dv)

    modes_q1 = ("pasted", "q50", "zkin")
    modes_q2 = ("pasted",)
    stencil_nz = [
        (eps, 0.0), (-eps, 0.0), (0.0, eps), (0.0, -eps),
        (eps, eps), (eps, -eps), (-eps, eps), (-eps, -eps),
    ]
    vp_pts = [(-dv * e_vp, +e_vp), (+dv * e_vp, -e_vp)]

    def _eval_pt(qv: float, ep: float, es: float, rz: bool, vw: bool, modes: tuple[str, ...]) -> tuple[dict[str, Any], float, float]:
        np_flag = ("pasted" in modes) or ("zkin" in modes)
        nq_flag = "q50" in modes
        c_tr = [ep] + [es] * (dv - 1)
        ops = _build_general_diag_rgg_operators(
            u_pts, Ls, ell, m0, r_W, qv, c_tr, es, rz, True, vw, 1.0, np_flag, nq_flag, False
        )
        acts = _eval_actions_from_ops(ops, D, Vol, ell, m0, r_W, a_cut, modes)
        return acts, ops["mean_deg"], ops["inv_res"]

    a00, deg0, _ = _eval_pt(0.0, 0.0, 0.0, True, False, modes_q1)

    def _eval_block(qv: float, rz: bool, vw: bool, modes: tuple[str, ...], do_vp: bool) -> dict[str, Any]:
        pts_list = stencil_nz + (vp_pts if do_vp else [])
        vals_by_mode: dict[str, list[tuple[tuple[float, float, float], tuple[float, float, float]]]] = {
            m: [a00[m]] for m in modes
        }
        max_inv = 0.0
        for ep, es in pts_list:
            acts, _, ires = _eval_pt(qv, ep, es, rz, vw, modes)
            max_inv = max(max_inv, ires)
            for m in modes:
                vals_by_mode[m].append(acts[m])

        blk: dict[str, Any] = {"deg0": deg0, "max_inv_res": max_inv, "modes": {}}
        for m in modes:
            vlist = vals_by_mode[m]
            res_m: dict[str, Any] = {}
            for rname, ri in [("trlog", 0), ("smooth_k0", 1)]:
                H = np.zeros((3, 3), dtype=np.float64)
                vp_vec = np.zeros(3, dtype=np.float64)
                for si in range(3):
                    v00, vp, vm, sp1, sm1, vpp, vpm, vmp, vmm = [vlist[k][ri][si] for k in range(9)]
                    H[si] = [
                        (vp - 2.0 * v00 + vm) / (eps * eps),
                        (vpp - vpm - vmp + vmm) / (4.0 * eps * eps),
                        (sp1 - 2.0 * v00 + sm1) / (eps * eps),
                    ]
                    if do_vp:
                        vvp_p = vlist[9][ri][si]
                        vvp_m = vlist[10][ri][si]
                        vp_vec[si] = (vvp_p - 2.0 * v00 + vvp_m) / (e_vp * e_vp)
                res_m[rname] = {"H": H, "H_vp": vp_vec if do_vp else None}
            blk["modes"][m] = res_m
        return blk

    return {
        "q0": _eval_block(0.0, True, False, modes_q1, True),
        "q1_remap": _eval_block(q1, True, False, modes_q1, True),
        "q1_raw": _eval_block(q1, False, False, modes_q1, True),
        "q1_volw": _eval_block(q1, False, True, modes_q1, True),
        "q2_remap": _eval_block(q2, True, False, modes_q2, False),
        "q2_raw": _eval_block(q2, False, False, modes_q2, False),
        "q2_volw": _eval_block(q2, False, True, modes_q2, False),
    }


def _worker_flat_coord_rgg(args: tuple) -> dict[str, Any]:
    """
    Exact flat periodic coordinate change y = z + (eps/q) sin(q z), J = 1 + eps cos(q z),
    ds^2 = dx_perp^2 + dy^2 (R === 0, zero spin connection) on disordered RGGs.
    Evaluates ALL 3 controls on the exact same seed:
      - 'relabel': inverse map z_i = y^{-1}(u_i) -> identical proper coords y_i == u_i (exact null)
      - 'raw':     fixed coordinate sites z_i = u_i, y_i = z_i + (eps/q) sin(q z_i), raw degree norm
      - 'volw':    fixed coordinate sites z_i = u_i, y_i = z_i + (eps/q) sin(q z_i), proper-volume quadrature J_i
    """
    tag, seed, N, Ls, ell, m0, r_W, a_cut, q_mode, eps, modes = args
    u_pts = _det_uniform_box(f"{tag}_s{seed}", N, Ls)
    D = len(Ls)
    Vol = float(np.prod(Ls))
    Ls_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    qv = q_mode * 2.0 * math.pi / Ls[-1]
    g_dirs, Id = _gamma_mats(D)
    sdim = Id.shape[0]
    w_coef = r_W / ell
    idx = np.arange(N)
    g4 = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128) if D == 4 else None
    need_pasted = ("pasted" in modes) or ("zkin" in modes)
    need_q50 = "q50" in modes

    def _inv_y(u_z: np.ndarray, ev: float) -> tuple[np.ndarray, float]:
        z = u_z.copy()
        for _ in range(14):
            f = z + (ev / qv) * np.sin(qv * z) - u_z
            fp = 1.0 + ev * np.cos(qv * z)
            dz = f / fp
            z -= dz
            if float(np.max(np.abs(dz))) < 1e-15:
                break
        res = float(np.max(np.abs(z + (ev / qv) * np.sin(qv * z) - u_z)))
        return z, res

    def _eval_flat_ops(y_pts: np.ndarray, J_site: np.ndarray | None) -> dict[str, Any]:
        dy = _min_image_box(y_pts[None, :, :] - y_pts[:, None, :], Ls_arr)
        d2 = np.sum(dy * dy, axis=2)
        K = np.exp(-d2 / (2.0 * ell * ell))
        np.fill_diagonal(K, 0.0)
        if J_site is not None:
            deg = K @ J_site
            fac = np.sqrt(J_site / deg)
            Wn = K * fac[:, None] * fac[None, :]
        else:
            deg = np.sum(K, axis=1)
            inv_sq = 1.0 / np.sqrt(deg)
            Wn = K * inv_sq[:, None] * inv_sq[None, :]
        L_sc = (2.0 / (ell * ell)) * (np.eye(N) - Wn)
        E_mat = sum(dy[:, :, k][:, :, None, None] * g_dirs[k] for k in range(D))
        H_m0 = None
        H_pasted = None
        if D == 4:
            K_blk = (1j / (ell * ell)) * Wn[:, :, None, None] * E_mat
            W_m0_blk = -w_coef * Wn[:, :, None, None] * g4[None, None, :, :]
            W_m0_blk[idx, idx] += w_coef * g4
            if need_q50:
                H_m0 = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
            if need_pasted:
                W_m0_blk[idx, idx] += m0 * g4
                H_pasted = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
        else:
            K_blk = (1.0 / (ell * ell)) * Wn[:, :, None, None] * E_mat
            W_m0_blk = -w_coef * Wn[:, :, None, None] * Id[None, None, :, :]
            W_m0_blk[idx, idx] += w_coef * Id
            if need_q50:
                H_m0 = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
            if need_pasted:
                W_m0_blk[idx, idx] += m0 * Id
                H_pasted = (K_blk + W_m0_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
        return _eval_actions_from_ops({"L_sc": L_sc, "H_m0": H_m0, "H_pasted": H_pasted}, D, Vol, ell, m0, r_W, a_cut, modes)

    a0 = _eval_flat_ops(u_pts, None)
    out_ctrl: dict[str, dict[str, dict[str, list[float]]]] = {}
    max_inv_y = 0.0
    for cname in ("relabel", "raw", "volw"):
        ap_d = None
        am_d = None
        for sgn_i, ev in [(+1, +eps), (-1, -eps)]:
            pts_y = u_pts.copy()
            if cname == "relabel":
                z_inv, ires = _inv_y(u_pts[:, -1], ev)
                max_inv_y = max(max_inv_y, ires)
                pts_y[:, -1] = z_inv + (ev / qv) * np.sin(qv * z_inv)
                Js = None
            else:
                z_fix = u_pts[:, -1]
                pts_y[:, -1] = z_fix + (ev / qv) * np.sin(qv * z_fix)
                Js = (1.0 + ev * np.cos(qv * z_fix)) if cname == "volw" else None
            act = _eval_flat_ops(pts_y, Js)
            if sgn_i > 0:
                ap_d = act
            else:
                am_d = act
        out_ctrl[cname] = {}
        for m in modes:
            out_ctrl[cname][m] = {}
            for rname, ri in [("trlog", 0), ("smooth_k0", 1)]:
                c2 = [
                    float((ap_d[m][ri][si] - 2.0 * a0[m][ri][si] + am_d[m][ri][si]) / (eps * eps))
                    for si in range(3)
                ]
                out_ctrl[cname][m][rname] = c2
    return {"controls": out_ctrl, "max_inv_y_res": max_inv_y}


def _worker_p55b4_seed(args: tuple) -> dict[str, Any]:
    """
    Unified per-seed worker for P55B.4: shares flat a00 and ALL q=0 static baselines
    across remap, volw, and raw (mathematically identical at q=0), evaluating transverse
    shear H_tt and longitudinal h_zz (H_LL, H_pL, H_sL, H_TL) at q=q1 for each preparation.
    """
    tag, seed, N, Ls, ell, m0, r_W, a_cut, eps = args
    u_pts = _det_uniform_box(f"{tag}_s{seed}", N, Ls)
    D = len(Ls)
    dv = D - 1
    Vol = float(np.prod(Ls))
    qv = 2.0 * math.pi / Ls[-1]
    modes_g = ("pasted", "q50")
    z_tr = [0.0] * dv

    def _sh_tr(tv: float) -> list[float]:
        v = [0.0] * dv
        v[1] = +tv
        v[2] = -tv
        return v

    def _phi_tr(ev: float) -> list[float]:
        v = [0.0] * dv
        v[0] = ev
        return v

    def _psip_tr(ev: float) -> list[float]:
        return [0.0] + [ev] * (dv - 1)

    def _eval_cfg(q_val: float, c_tr: list[float], c_z: float, rz: bool, vw: bool, modes: tuple[str, ...]) -> dict[str, Any]:
        np_flag = ("pasted" in modes) or ("zkin" in modes)
        nq_flag = "q50" in modes
        ops = _build_general_diag_rgg_operators(
            u_pts, Ls, ell, m0, r_W, q_val, c_tr, c_z, rz, True, vw, 1.0, np_flag, nq_flag, False
        )
        return _eval_actions_from_ops(ops, D, Vol, ell, m0, r_W, a_cut, modes)

    def _cross(q_val: float, tr_fn, z_add: float, rz: bool, vw: bool, modes: tuple[str, ...]) -> tuple[dict, dict, dict, dict]:
        return (
            _eval_cfg(q_val, tr_fn(+eps), +z_add, rz, vw, modes),
            _eval_cfg(q_val, tr_fn(+eps), -z_add, rz, vw, modes),
            _eval_cfg(q_val, tr_fn(-eps), +z_add, rz, vw, modes),
            _eval_cfg(q_val, tr_fn(-eps), -z_add, rz, vw, modes),
        )

    # Shared q = 0 baseline (identical across remap, volw, raw!)
    a00 = _eval_cfg(0.0, z_tr, 0.0, True, False, modes_g)
    sh_q0_p = _eval_cfg(0.0, _sh_tr(+eps), 0.0, True, False, modes_g)
    sh_q0_m = _eval_cfg(0.0, _sh_tr(-eps), 0.0, True, False, modes_g)
    ll_q0_p = _eval_cfg(0.0, z_tr, +eps, True, False, modes_g)
    ll_q0_m = _eval_cfg(0.0, z_tr, -eps, True, False, modes_g)
    pL_q0 = _cross(0.0, _phi_tr, eps, True, False, modes_g)
    sL_q0 = _cross(0.0, _psip_tr, eps, True, False, modes_g)
    TL_q0 = _cross(0.0, _sh_tr, eps, True, False, modes_g)

    def _eval_prep(rz: bool, vw: bool, modes: tuple[str, ...]) -> dict[str, Any]:
        sh_q1_p = _eval_cfg(qv, _sh_tr(+eps), 0.0, rz, vw, modes)
        sh_q1_m = _eval_cfg(qv, _sh_tr(-eps), 0.0, rz, vw, modes)
        ll_q1_p = _eval_cfg(qv, z_tr, +eps, rz, vw, modes)
        ll_q1_m = _eval_cfg(qv, z_tr, -eps, rz, vw, modes)
        pL_q1 = _cross(qv, _phi_tr, eps, rz, vw, modes)
        sL_q1 = _cross(qv, _psip_tr, eps, rz, vw, modes)
        TL_q1 = _cross(qv, _sh_tr, eps, rz, vw, modes)

        out_p: dict[str, Any] = {"modes": {}}
        for m in modes:
            out_p["modes"][m] = {}
            for rn, ri in [("trlog", 0), ("smooth_k0", 1)]:
                def _d2(ap, am, si):
                    return float((ap[m][ri][si] - 2.0 * a00[m][ri][si] + am[m][ri][si]) / (eps * eps))

                def _d11(quad, si):
                    vpp, vpm, vmp, vmm = [q_it[m][ri][si] for q_it in quad]
                    return float((vpp - vpm - vmp + vmm) / (4.0 * eps * eps))

                rec_sp: dict[str, Any] = {}
                for sn, si in [("sc", 0), ("dirac", 1), ("mult", 2)]:
                    htt_0, htt_1 = _d2(sh_q0_p, sh_q0_m, si), _d2(sh_q1_p, sh_q1_m, si)
                    hll_0, hll_1 = _d2(ll_q0_p, ll_q0_m, si), _d2(ll_q1_p, ll_q1_m, si)
                    hpL_0, hpL_1 = _d11(pL_q0, si), _d11(pL_q1, si)
                    hsL_0, hsL_1 = _d11(sL_q0, si), _d11(sL_q1, si)
                    hTL_0, hTL_1 = _d11(TL_q0, si), _d11(TL_q1, si)
                    rec_sp[sn] = {
                        "H_tt_raw": htt_1, "H_tt_H0": htt_0, "H_tt_sub": htt_1 - 0.5 * htt_0,
                        "H_LL_raw": hll_1, "H_LL_H0": hll_0, "H_LL_sub": hll_1 - 0.5 * hll_0,
                        "H_pL_raw": hpL_1, "H_pL_H0": hpL_0, "H_pL_sub": hpL_1 - 0.5 * hpL_0,
                        "H_sL_raw": hsL_1, "H_sL_H0": hsL_0, "H_sL_sub": hsL_1 - 0.5 * hsL_0,
                        "H_TL_raw": hTL_1, "H_TL_H0": hTL_0, "H_TL_sub": hTL_1 - 0.5 * hTL_0,
                    }
                out_p["modes"][m][rn] = rec_sp
        return out_p

    return {
        "remap": _eval_prep(True, False, modes_g),
        "volw": _eval_prep(False, True, modes_g),
        "raw": _eval_prep(False, False, ("pasted",)),
    }


def _worker_p55b4_cubic_rot_seed(args: tuple) -> dict[str, Any]:
    """
    Rotated-momentum test on one cubic D=4 seed comparing q along z vs q along x_1:
    computes (phi, psi) 2x2 Hessian, transverse shear H_tt, and longitudinal H_LL
    for both axes while sharing flat a00.
    """
    tag, seed, N, Ls, ell, m0, r_W, a_cut, eps = args
    u_base = _det_uniform_box(f"{tag}_s{seed}", N, Ls)
    D = len(Ls)
    dv = D - 1
    Vol = float(np.prod(Ls))
    qv = 2.0 * math.pi / Ls[-1]
    modes = ("pasted",)
    z_tr = [0.0] * dv
    stencil_nz = [
        (eps, 0.0), (-eps, 0.0), (0.0, eps), (0.0, -eps),
        (eps, eps), (eps, -eps), (-eps, eps), (-eps, -eps),
    ]

    def _sh_tr(tv: float) -> list[float]:
        v = [0.0] * dv
        v[1] = +tv
        v[2] = -tv
        return v

    def _run_axis(u_ax: np.ndarray) -> dict[str, Any]:
        def _ev(q_val: float, c_tr: list[float], c_z: float) -> dict[str, Any]:
            ops = _build_general_diag_rgg_operators(
                u_ax, Ls, ell, m0, r_W, q_val, c_tr, c_z, True, True, False, 1.0, True, False, False
            )
            return _eval_actions_from_ops(ops, D, Vol, ell, m0, r_W, a_cut, modes)

        a00 = _ev(0.0, z_tr, 0.0)
        sh0_p, sh0_m = _ev(0.0, _sh_tr(+eps), 0.0), _ev(0.0, _sh_tr(-eps), 0.0)
        sh1_p, sh1_m = _ev(qv, _sh_tr(+eps), 0.0), _ev(qv, _sh_tr(-eps), 0.0)
        ll0_p, ll0_m = _ev(0.0, z_tr, +eps), _ev(0.0, z_tr, -eps)
        ll1_p, ll1_m = _ev(qv, z_tr, +eps), _ev(qv, z_tr, -eps)

        pp_q0_vs = [a00] + [_ev(0.0, [ep] + [es] * (dv - 1), es) for ep, es in stencil_nz]
        pp_q1_vs = [a00] + [_ev(qv, [ep] + [es] * (dv - 1), es) for ep, es in stencil_nz]

        res_ax: dict[str, Any] = {}
        for rn, ri in [("trlog", 0), ("smooth_k0", 1)]:
            si = 2  # mult
            v00 = a00["pasted"][ri][si]
            htt0 = (sh0_p["pasted"][ri][si] - 2.0 * v00 + sh0_m["pasted"][ri][si]) / (eps * eps)
            htt1 = (sh1_p["pasted"][ri][si] - 2.0 * v00 + sh1_m["pasted"][ri][si]) / (eps * eps)
            hll0 = (ll0_p["pasted"][ri][si] - 2.0 * v00 + ll0_m["pasted"][ri][si]) / (eps * eps)
            hll1 = (ll1_p["pasted"][ri][si] - 2.0 * v00 + ll1_m["pasted"][ri][si]) / (eps * eps)
            H_pair = []
            for vs in (pp_q0_vs, pp_q1_vs):
                u00, vp, vm, sp1, sm1, vpp, vpm, vmp, vmm = [vs[k]["pasted"][ri][si] for k in range(9)]
                H_pair.append(
                    np.array(
                        [
                            (vp - 2.0 * u00 + vm) / (eps * eps),
                            (vpp - vpm - vmp + vmm) / (4.0 * eps * eps),
                            (sp1 - 2.0 * u00 + sm1) / (eps * eps),
                        ],
                        dtype=np.float64,
                    )
                )
            res_ax[rn] = {
                "H_sub": H_pair[1] - 0.5 * H_pair[0],
                "H_tt_sub": float(htt1 - 0.5 * htt0),
                "H_LL_sub": float(hll1 - 0.5 * hll0),
            }
        return res_ax

    u_rot = u_base.copy()
    u_rot[:, [1, -1]] = u_rot[:, [-1, 1]]
    return {"qz": _run_axis(u_base), "qx1": _run_axis(u_rot)}


def _worker_equal_mass_shift(args: tuple) -> dict[str, Any]:
    """
    Evaluate raw degenerate-sea vacuum density Gamma(m) - Gamma(m_ref) and its first
    two mass derivatives (dGamma/dm, d^2Gamma/dm^2) on a flat graph for Q_50, Q_pasted,
    and Q_pasted_Zkin_matched before any vacuum subtraction.
    """
    tag, seed, N, Ls, ell, m_ref, dm, r_W, a_cut, is_crystal = args
    D = len(Ls)
    Vol = float(np.prod(Ls))
    if is_crystal:
        n_side = int(round(N ** (1.0 / D)))
        u_pts = _crystal_nd(n_side, Ls)
    else:
        u_pts = _det_uniform_box(f"{tag}_s{seed}", N, Ls)

    z_tr = [0.0] * (D - 1)
    ops0 = _build_general_diag_rgg_operators(u_pts, Ls, ell, m_ref, r_W, 0.0, z_tr, 0.0, False, False, False, 1.0, False, True, False)
    L_sc = ops0["L_sc"]
    e_sc = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.T), lower=True, check_finite=False, overwrite_a=True), 0.0)
    H_m0 = ops0["H_m0"]
    if D == 4:
        ef0 = sla.eigvalsh(0.5 * (H_m0 + H_m0.conj().T), lower=True, check_finite=False, overwrite_a=True)
        e_m0_sq = ef0 * ef0
    else:
        Q0 = blas.zherk(1.0, H_m0, trans=2, lower=1)
        e_m0_sq = np.maximum(sla.eigvalsh(Q0, lower=True, check_finite=False, overwrite_a=True), 0.0)

    if D == 4:
        g4_blk = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128)
        mass_op = np.kron(np.eye(N, dtype=np.complex128), g4_blk)
    else:
        mass_op = np.eye(H_m0.shape[0], dtype=np.complex128)

    def _gam_at_m(mv: float) -> dict[str, dict[str, float]]:
        c_uv_b = 2.0 / (ell * ell) + m_ref * m_ref
        gb_l = 2.0 * float(np.sum(np.log((e_sc + mv * mv) / c_uv_b))) / Vol
        gb_k = -4.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(e_sc + mv * mv)))) / Vol

        e50 = np.maximum(e_m0_sq + mv * mv, 1e-30)
        c_uv_50 = (r_W / ell) ** 2 + m_ref * m_ref
        gf50_l = -0.5 * float(np.sum(np.log(e50 / c_uv_50))) / Vol
        gf50_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(e50)))) / Vol

        Hp_m = H_m0 + mv * mass_op
        if D == 4:
            efp = sla.eigvalsh(0.5 * (Hp_m + Hp_m.conj().T), lower=True, check_finite=False, overwrite_a=True)
            ep2 = np.maximum(efp * efp, 1e-30)
        else:
            Qp = blas.zherk(1.0, Hp_m, trans=2, lower=1)
            ep2 = np.maximum(sla.eigvalsh(Qp, lower=True, check_finite=False, overwrite_a=True), 1e-30)
        c_uv_p = (m_ref + r_W / ell) ** 2
        gfp_l = -0.5 * float(np.sum(np.log(ep2 / c_uv_p))) / Vol
        gfp_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(ep2)))) / Vol

        zk = 1.0 + mv * r_W * ell
        ez2 = np.maximum(mv * mv + (ep2 - mv * mv) / zk, 1e-30)
        zk_ref = 1.0 + m_ref * r_W * ell
        c_uv_z = m_ref * m_ref + (c_uv_p - m_ref * m_ref) / zk_ref
        gfz_l = -0.5 * float(np.sum(np.log(ez2 / c_uv_z))) / Vol
        gfz_k = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(ez2)))) / Vol

        return {
            "q50": {"trlog": gb_l + gf50_l, "smooth_k0": gb_k + gf50_k},
            "pasted": {"trlog": gb_l + gfp_l, "smooth_k0": gb_k + gfp_k},
            "zkin": {"trlog": gb_l + gfz_l, "smooth_k0": gb_k + gfz_k},
        }

    g0 = _gam_at_m(m_ref)
    gp = _gam_at_m(m_ref + dm)
    gm = _gam_at_m(m_ref - dm)
    out: dict[str, Any] = {}
    for wname in ("q50", "pasted", "zkin"):
        out[wname] = {}
        for rn in ("trlog", "smooth_k0"):
            v0, vp, vm = g0[wname][rn], gp[wname][rn], gm[wname][rn]
            out[wname][rn] = {
                "shift_plus_dm": float(vp - v0),
                "dG_dm": float((vp - vm) / (2.0 * dm)),
                "d2G_dm2": float((vp - 2.0 * v0 + vm) / (dm * dm)),
            }
    return out


# ==============================================================================
# AGGREGATION HELPERS
# ==============================================================================


def _summarize_hessian(H_arr: np.ndarray, dv: int, q: float) -> dict[str, Any]:
    ns = H_arr.shape[0]
    mc = [float(x) for x in np.mean(H_arr, axis=0)]
    sec = [float(x) for x in (np.std(H_arr, axis=0, ddof=1) / math.sqrt(ns))]
    hpp, hps, hss = mc
    det_h = hpp * hss - hps * hps
    det_se = _jackknife_fn_se(H_arr, lambda m: float(m[0] * m[2] - m[1] * m[1]))
    gam = float(hps / hss) if abs(hss) > 1e-18 else None
    gam_se = _jackknife_ratio_se(H_arr[:, 1], H_arr[:, 2])
    m_ind = float(-2.0 * hps / ((dv - 1) * q * q)) if q > 0.0 else 0.0
    m_ind_se = float(2.0 * sec[1] / ((dv - 1) * q * q)) if q > 0.0 else 0.0
    return {
        "mean": mc,
        "se": sec,
        "det_H": float(det_h),
        "det_H_se": det_se,
        "gamma": gam,
        "gamma_se": gam_se,
        "M_ind": m_ind,
        "M_ind_se": m_ind_se,
    }


def _pack_hessian_pair(
    res0: list[dict[str, Any]], resq: list[dict[str, Any]], dv: int, q: float, modes: tuple[str, ...], has_vp: bool
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "n_seeds": len(resq),
        "mean_deg": float(np.mean([r["deg0"] for r in resq])),
        "max_inv_res": float(max(max(r["max_inv_res"] for r in resq), max(r["max_inv_res"] for r in res0))),
    }
    for m in modes:
        out[m] = {}
        for rn in ("trlog", "smooth_k0"):
            H0 = np.array([r["modes"][m][rn]["H"] for r in res0], dtype=np.float64)
            Hq = np.array([r["modes"][m][rn]["H"] for r in resq], dtype=np.float64)
            Hsub = Hq - 0.5 * H0
            sp_d: dict[str, Any] = {}
            for sn, si in [("sc", 0), ("dirac", 1), ("mult", 2)]:
                entry: dict[str, Any] = {
                    "raw": _summarize_hessian(Hq[:, si, :], dv, q),
                    "H0": _summarize_hessian(H0[:, si, :], dv, 0.0),
                    "sub": _summarize_hessian(Hsub[:, si, :], dv, q),
                    "H0_seeds": [[float(x) for x in row] for row in H0[:, si, :]],
                    "Hq_seeds": [[float(x) for x in row] for row in Hq[:, si, :]],
                }
                if has_vp:
                    vp0 = np.array([r["modes"][m][rn]["H_vp"][si] for r in res0], dtype=np.float64)
                    vpq = np.array([r["modes"][m][rn]["H_vp"][si] for r in resq], dtype=np.float64)
                    vps = vpq - 0.5 * vp0
                    m_vp, se_vp = _mean_se(vps)
                    entry["H_vp_sub_mean"] = m_vp
                    entry["H_vp_sub_se"] = se_vp
                    entry["H_vp_sub_seeds"] = [float(x) for x in vps]
                sp_d[sn] = entry
            out[m][rn] = sp_d
    return out


# ==============================================================================
# P55B.1: WILSON RECONCILIATION & EQUAL-MASS VACUUM SHIFT
# ==============================================================================


def run_p55b1_wilson_and_mass_shift(ex: cf.ProcessPoolExecutor, p50_mod: Any) -> dict[str, Any]:
    # (a) Exact entrywise operator identity ||Q_pasted - Q_50 - m r_W ell L_sp^cov||_max on curved D=4 and D=5
    op_ident: dict[str, Any] = {}
    for label, tag, N, Ls, ell, m0, r_W in [
        ("D4_curved_s0", P53_D4_TAG, P53_D4_N, P53_D4_LS, P53_D4_ELL, P53_D4_M0, P53_D4_RW),
        ("D5_curved_s0", P53_D5_TAG, P53_D5_N, P53_D5_LS, P53_D5_ELL, P53_D5_M0, P53_D5_RW),
    ]:
        D = len(Ls)
        u_pts = _det_uniform_box(f"{tag}_s0", N, Ls)
        qv = 2.0 * math.pi / Ls[-1]
        c_tr = [0.04] + [-0.03] * (D - 2)
        ops = _build_general_diag_rgg_operators(u_pts, Ls, ell, m0, r_W, qv, c_tr, -0.03, True, True, False, 1.0, True, True, True)
        Hp, Hm, Lsp = ops["H_pasted"], ops["H_m0"], ops["L_sp_cov"]
        Qp = (Hp @ Hp) if D == 4 else (Hp.conj().T @ Hp)
        Q50 = (Hm @ Hm if D == 4 else Hm.conj().T @ Hm) + (m0 * m0) * np.eye(Hm.shape[0])
        diff = Qp - Q50
        ident_res = float(np.max(np.abs(diff - (m0 * r_W * ell) * Lsp)))
        frob_ratio = float(np.linalg.norm(diff, "fro") / np.linalg.norm(Q50, "fro"))
        op_ident[label] = {
            "D": D, "N": N, "m0": m0, "r_W": r_W, "ell": ell,
            "Z_kin_pasted": float(1.0 + m0 * r_W * ell),
            "identity_max_abs_err": ident_res,
            "rel_frob_diff": frob_ratio,
        }

    # (b) Exact Probe 50 6-seed D=5 benchmark (N=192, L=4, ell=0.6, m=r_W=0.7, a=0.5/0.7)
    N5, L5, ell5, m5, rW5 = 192, 4.0, 0.60, 0.70, 0.70
    a5 = 0.5 / 0.7
    Vol5 = L5**5
    q1_5 = 2.0 * math.pi / L5
    q2_5 = 2.0 * q1_5
    h5 = 5e-3
    zk5 = 1.0 + m5 * rW5 * ell5
    pts_p50 = [p50_mod._det_uniform_points(f"p50_5d_ens_s{s}", N5, 5, L5) for s in range(6)]
    ctxs_p50 = [p50_mod._RGG5DContext(pts, L5, ell5, "proper_dist") for pts in pts_p50]

    p50_ident_max = 0.0
    p50_frob_ratios: list[float] = []
    # Track TrLog & SmoothK0 TT responses at q1 and 2*q1 for Q_50, Q_pasted, Q_pasted_Zkin
    tt_data: dict[str, dict[str, dict[str, list[float]]]] = {
        rn: {qn: {wn: [] for wn in ("q50", "pasted", "zkin")} for qn in ("q1", "q2")}
        for rn in ("trlog", "smooth_k0")
    }
    eqmass_p50: dict[str, list[float]] = {"q50": [], "pasted": [], "zkin": []}

    for ctx in ctxs_p50:
        Lap0, _, Lsp0, MW0, _, _ = p50_mod._assemble_5d_rgg_operators(ctx, rW5, 1.0, q_grav=0.0, eps_grav=0.0)
        Q50_0 = MW0.conj().T @ MW0 + (m5 * m5) * np.eye(4 * N5)
        Mp0 = MW0 + (1.0j * m5) * np.eye(4 * N5)
        Qp_0 = Mp0.conj().T @ Mp0
        p50_ident_max = max(p50_ident_max, float(np.max(np.abs(Qp_0 - Q50_0 - (m5 * rW5 * ell5) * Lsp0))))
        p50_frob_ratios.append(float(np.linalg.norm(Qp_0 - Q50_0, "fro") / np.linalg.norm(Q50_0, "fro")))

        def _p50_eval_grav(qv: float, eps_g: float, mv: float) -> dict[str, dict[str, float]]:
            Lg, _, Lsp_g, Mg, _, _ = p50_mod._assemble_5d_rgg_operators(ctx, rW5, 1.0, q_grav=qv, eps_grav=eps_g)
            eB = np.maximum(sla.eigvalsh(0.5 * (Lg + Lg.conj().T), lower=True, check_finite=False, overwrite_a=True), 0.0)
            fb_l = 2.0 * float(np.sum(np.log(eB + mv * mv))) / Vol5
            fb_k = -4.0 * float(np.sum(sps.k0(2.0 * a5 * np.sqrt(eB + mv * mv)))) / Vol5

            Q50_g = blas.zherk(1.0, Mg, trans=2, lower=1)
            Q50_g.flat[:: Q50_g.shape[0] + 1] += mv * mv
            e50 = np.maximum(sla.eigvalsh(Q50_g, lower=True, check_finite=False, overwrite_a=True), 1e-30)
            Mp_g = Mg + (1.0j * mv) * np.eye(4 * N5)
            Qp_g = blas.zherk(1.0, Mp_g, trans=2, lower=1)
            ep = np.maximum(sla.eigvalsh(Qp_g, lower=True, check_finite=False, overwrite_a=True), 1e-30)
            zkm = 1.0 + mv * rW5 * ell5
            ez = np.maximum(mv * mv + (ep - mv * mv) / zkm, 1e-30)
            res = {}
            for wn, ev in [("q50", e50), ("pasted", ep), ("zkin", ez)]:
                ff_l = -0.5 * float(np.sum(np.log(ev))) / Vol5
                ff_k = +1.0 * float(np.sum(sps.k0(2.0 * a5 * np.sqrt(ev)))) / Vol5
                res[wn] = {"trlog": fb_l + ff_l, "smooth_k0": fb_k + ff_k}
            return res

        v0 = _p50_eval_grav(0.0, 0.0, m5)
        v_mhi = _p50_eval_grav(0.0, 0.0, 0.735)
        for wn in ("q50", "pasted", "zkin"):
            eqmass_p50[wn].append(float(v_mhi[wn]["smooth_k0"] - v0[wn]["smooth_k0"]))

        for qn, qv in [("q1", q1_5), ("q2", q2_5)]:
            vp = _p50_eval_grav(qv, +h5, m5)
            vm = _p50_eval_grav(qv, -h5, m5)
            for rn in ("trlog", "smooth_k0"):
                for wn in ("q50", "pasted", "zkin"):
                    tt_data[rn][qn][wn].append(float((vp[wn][rn] - 2.0 * v0[wn][rn] + vm[wn][rn]) / (h5 * h5)))

    p50_bench: dict[str, Any] = {
        "N": N5, "L5": L5, "ell5": ell5, "m0": m5, "r_W": rW5, "a_cut": a5, "Z_kin_pasted": zk5,
        "n_seeds": 6,
        "identity_max_abs_err": p50_ident_max,
        "rel_frob_min": float(min(p50_frob_ratios)),
        "rel_frob_max": float(max(p50_frob_ratios)),
        "equal_mass_shift_0p700_to_0p735_smooth_k0": {
            wn: {"mean": _mean_se(eqmass_p50[wn])[0], "se": _mean_se(eqmass_p50[wn])[1], "seeds": eqmass_p50[wn]}
            for wn in ("q50", "pasted", "zkin")
        },
        "tt_responses": {},
    }
    for rn in ("trlog", "smooth_k0"):
        p50_bench["tt_responses"][rn] = {}
        for qn in ("q1", "q2"):
            a50 = np.array(tt_data[rn][qn]["q50"])
            ap = np.array(tt_data[rn][qn]["pasted"])
            az = np.array(tt_data[rn][qn]["zkin"])
            dp_m, dp_se = _mean_se(ap - a50)
            dz_m, dz_se = _mean_se(az - a50)
            p50_bench["tt_responses"][rn][qn] = {
                "q50_mean": _mean_se(a50)[0], "q50_se": _mean_se(a50)[1], "q50_seeds": [float(x) for x in a50],
                "pasted_mean": _mean_se(ap)[0], "pasted_se": _mean_se(ap)[1], "pasted_seeds": [float(x) for x in ap],
                "zkin_mean": _mean_se(az)[0], "zkin_se": _mean_se(az)[1], "zkin_seeds": [float(x) for x in az],
                "pasted_minus_q50_mean": dp_m, "pasted_minus_q50_se": dp_se,
                "pasted_rel_change_pct": float(100.0 * (np.mean(ap) - np.mean(a50)) / np.mean(a50)),
                "zkin_minus_q50_mean": dz_m, "zkin_minus_q50_se": dz_se,
                "zkin_rel_change_pct": float(100.0 * (np.mean(az) - np.mean(a50)) / np.mean(a50)),
            }

    # Read upstream Probe 50 archived TrLog q1/q2 TT targets directly from pinned JSON (no hard-coded magic numbers)
    j50_up = json.loads(UPSTREAM_P50_JSON.read_text(encoding="utf-8"))
    p50_grav_up = j50_up["modules"]["P50B"]["models_5d"]["Viable_5D_ProperDist_Spin5_RGG"]["gravity"]
    p50_bench["upstream_p50_trlog_targets"] = {
        "q1_mean": float(p50_grav_up["pi_tt_q1_tot_mean"]),
        "q2_mean": float(p50_grav_up["pi_tt_q2_tot_mean"]),
    }

    # (c) Equal-mass degenerate-sea vacuum shift under graph refinement (D=4 & D=5 + odd-sided tie-free D=4 crystals)
    ms_futs: dict[str, list[cf.Future]] = {}
    for label, tag, ns, N, Ls, ell, m0, dm, rW, ac, is_c in [
        ("D4_N160", "p55_ms_d4_160", N_SEEDS_REFINE, 160, P53_D4_LS, P53_D4_ELL, P53_D4_M0, 0.05, P53_D4_RW, P53_D4_ACUT, False),
        ("D4_N240", "p55_ms_d4_240", N_SEEDS_REFINE, 240, P53_D4_LS, P53_D4_ELL, P53_D4_M0, 0.05, P53_D4_RW, P53_D4_ACUT, False),
        ("D4_N320", "p55_ms_d4_320", N_SEEDS_REFINE, 320, P53_D4_LS, P53_D4_ELL, P53_D4_M0, 0.05, P53_D4_RW, P53_D4_ACUT, False),
        ("D4_crystal_81", "p55_ms_d4_crys3", 1, 81, P53_D4_LS, P53_D4_ELL, P53_D4_M0, 0.05, P53_D4_RW, P53_D4_ACUT, True),
        ("D4_crystal_625", "p55_ms_d4_crys5", 1, 625, P53_D4_LS, P53_D4_ELL, P53_D4_M0, 0.05, P53_D4_RW, P53_D4_ACUT, True),
        ("D5_N160", "p55_ms_d5_160", N_SEEDS_REFINE, 160, P53_D5_LS, P53_D5_ELL, P53_D5_M0, 0.05, P53_D5_RW, P53_D5_ACUT, False),
        ("D5_N240", "p55_ms_d5_240", N_SEEDS_REFINE, 240, P53_D5_LS, P53_D5_ELL, P53_D5_M0, 0.05, P53_D5_RW, P53_D5_ACUT, False),
        ("D5_N320", "p55_ms_d5_320", N_SEEDS_REFINE, 320, P53_D5_LS, P53_D5_ELL, P53_D5_M0, 0.05, P53_D5_RW, P53_D5_ACUT, False),
    ]:
        ms_futs[label] = [ex.submit(_worker_equal_mass_shift, (tag, s, N, Ls, ell, m0, dm, rW, ac, is_c)) for s in range(ns)]

    ms_summary: dict[str, Any] = {}
    for label, fl in ms_futs.items():
        rows = [f.result() for f in fl]
        rec: dict[str, Any] = {"n_seeds": len(rows)}
        if "crystal" in label:
            rec["antipodal_convention"] = "odd_sided_tie_free"
        for wn in ("q50", "pasted", "zkin"):
            rec[wn] = {}
            for rn in ("trlog", "smooth_k0"):
                s_v = [float(r[wn][rn]["shift_plus_dm"]) for r in rows]
                d1_v = [float(r[wn][rn]["dG_dm"]) for r in rows]
                d2_v = [float(r[wn][rn]["d2G_dm2"]) for r in rows]
                rec[wn][rn] = {
                    "shift_plus_dm_mean": _mean_se(s_v)[0], "shift_plus_dm_se": _mean_se(s_v)[1], "shift_plus_dm_seeds": s_v,
                    "dG_dm_mean": _mean_se(d1_v)[0], "dG_dm_se": _mean_se(d1_v)[1], "dG_dm_seeds": d1_v,
                    "d2G_dm2_mean": _mean_se(d2_v)[0], "d2G_dm2_se": _mean_se(d2_v)[1], "d2G_dm2_seeds": d2_v,
                }
        ms_summary[label] = rec

    return {
        "curved_operator_identities": op_ident,
        "probe50_6seed_d5_benchmark": p50_bench,
        "equal_mass_refinement_ladder": ms_summary,
    }


# ==============================================================================
# P55B.2: RANK-1 DELTA_H TEST, PROPER-VOLUME WEIGHTING, & WILSON FULL-HESSIAN
# ==============================================================================


def _analyze_delta_h_pair(blk_raw: dict[str, Any], blk_remap: dict[str, Any], dv: int, wmode: str) -> dict[str, Any]:
    """
    Compute exact paired signed differences Delta H = H_raw - H_remap on common H(0)-subtracted
    entries, test GPT Pro's rank-1 1:d:d^2 hypothesis AND the two-parameter (alpha, beta)
    decomposition, check volume-preserving ripple (-d, 1), and test the exact rank-1 vs
    two-parameter gamma-shift formulas.
    """
    out: dict[str, Any] = {}
    for rn in ("trlog", "smooth_k0"):
        out[rn] = {}
        for sn in ("sc", "dirac", "mult"):
            H0_r = np.array(blk_remap[wmode][rn][sn]["H0_seeds"], dtype=np.float64)
            H_rem = np.array(blk_remap[wmode][rn][sn]["Hq_seeds"], dtype=np.float64) - 0.5 * H0_r
            H_raw = np.array(blk_raw[wmode][rn][sn]["Hq_seeds"], dtype=np.float64) - 0.5 * H0_r
            dH = H_raw - H_rem  # shape (n_seeds, 3): [dH_pp, dH_ps, dH_ss]

            alp_s = dH[:, 0]
            res_ps_s = dH[:, 1] - dv * dH[:, 0]         # = beta if v_vp^T dH v_vp == 0
            res_ss_s = dH[:, 2] - (dv * dv) * dH[:, 0]  # = 2 d beta if v_vp^T dH v_vp == 0
            vp_quad_s = (dv * dv) * dH[:, 0] - 2.0 * dv * dH[:, 1] + dH[:, 2]

            dH_m = [float(x) for x in np.mean(dH, axis=0)]
            dH_se = [float(x) for x in (np.std(dH, axis=0, ddof=1) / math.sqrt(dH.shape[0]))]
            rps_m, rps_se = _mean_se(res_ps_s)
            rss_m, rss_se = _mean_se(res_ss_s)
            vpq_m, vpq_se = _mean_se(vp_quad_s)

            # Compare ensemble means and gamma shifts
            m_rem = np.mean(H_rem, axis=0)
            m_raw = np.mean(H_raw, axis=0)
            gam_rem = float(m_rem[1] / m_rem[2]) if abs(m_rem[2]) > 1e-18 else None
            gam_raw = float(m_raw[1] / m_raw[2]) if abs(m_raw[2]) > 1e-18 else None
            dgam_obs = float(gam_raw - gam_rem) if (gam_rem is not None and gam_raw is not None) else None

            # (1) Genuine T2 MODEL predictions (NO observed H_ss_raw in denominator!):
            #   Rank-1 model:     Delta_gamma_1 = (a + d alpha)/(b + d^2 alpha) - a/b
            #   Two-param model:  Delta_gamma_2 = (a + d alpha + beta)/(b + d^2 alpha + 2 d beta) - a/b
            a_r, b_r = float(m_rem[1]), float(m_rem[2])
            den_r1 = b_r + (dv * dv) * dH_m[0]
            den_2p = b_r + (dv * dv) * dH_m[0] + 2.0 * dv * rps_m
            dgam_r1_model = (
                float((a_r + dv * dH_m[0]) / den_r1 - gam_rem)
                if (gam_rem is not None and abs(den_r1) > 1e-18)
                else None
            )
            dgam_2p_model = (
                float((a_r + dv * dH_m[0] + rps_m) / den_2p - gam_rem)
                if (gam_rem is not None and abs(den_2p) > 1e-18)
                else None
            )
            r1_model_err = float(dgam_obs - dgam_r1_model) if (dgam_obs is not None and dgam_r1_model is not None) else None
            tp_model_err = float(dgam_obs - dgam_2p_model) if (dgam_obs is not None and dgam_2p_model is not None) else None

            # Paired jackknife SE on genuine model prediction errors (obs - model)
            H_pair_6 = np.hstack([H_rem, H_raw])

            def _r1_err_fn(v6: np.ndarray) -> float | None:
                ar, br, arw, brw = float(v6[1]), float(v6[2]), float(v6[4]), float(v6[5])
                al = float(v6[3] - v6[0])
                d1 = br + (dv * dv) * al
                if abs(br) <= 1e-18 or abs(brw) <= 1e-18 or abs(d1) <= 1e-18:
                    return None
                return float((arw / brw) - (ar + dv * al) / d1)

            def _tp_err_fn(v6: np.ndarray) -> float | None:
                ar, br, arw, brw = float(v6[1]), float(v6[2]), float(v6[4]), float(v6[5])
                al = float(v6[3] - v6[0])
                bt = float((arw - ar) - dv * al)
                d2 = br + (dv * dv) * al + 2.0 * dv * bt
                if abs(br) <= 1e-18 or abs(brw) <= 1e-18 or abs(d2) <= 1e-18:
                    return None
                return float((arw / brw) - (ar + dv * al + bt) / d2)

            r1_model_err_se = _jackknife_fn_se(H_pair_6, _r1_err_fn)
            tp_model_err_se = _jackknife_fn_se(H_pair_6, _tp_err_fn)

            # (2) Measured-denominator algebraic decomposition (explicitly separated from model predictions):
            #     delta_gamma_obs === (d alpha (1 - d gam_r) + beta (1 - 2 d gam_r) - gam_r vp_quad) / H_ss_raw
            md_r1 = (
                float(dv * dH_m[0] * (1.0 - dv * gam_rem) / float(m_raw[2]))
                if (gam_rem is not None and abs(float(m_raw[2])) > 1e-18)
                else None
            )
            md_2p = (
                float((dv * dH_m[0] * (1.0 - dv * gam_rem) + rps_m * (1.0 - 2.0 * dv * gam_rem)) / float(m_raw[2]))
                if (gam_rem is not None and abs(float(m_raw[2])) > 1e-18)
                else None
            )
            md_vpq_corr = (
                float(-gam_rem * vpq_m / float(m_raw[2]))
                if (gam_rem is not None and abs(float(m_raw[2])) > 1e-18)
                else None
            )
            md_alg_res = (
                float((dgam_obs - md_2p) - md_vpq_corr)
                if (dgam_obs is not None and md_2p is not None and md_vpq_corr is not None)
                else None
            )

            if "H_vp_sub_seeds" in blk_remap[wmode][rn][sn] and "H_vp_sub_seeds" in blk_raw[wmode][rn][sn]:
                vp_rem = np.array(blk_remap[wmode][rn][sn]["H_vp_sub_seeds"], dtype=np.float64)
                vp_raw = np.array(blk_raw[wmode][rn][sn]["H_vp_sub_seeds"], dtype=np.float64)
                dvp_m, dvp_se = _mean_se(vp_raw - vp_rem)
                dvp_max = float(np.max(np.abs(vp_raw - vp_rem)))
            else:
                dvp_m, dvp_se, dvp_max = None, None, None
            ratios = (
                [1.0, float(dH_m[1] / dH_m[0]), float(dH_m[2] / dH_m[0])]
                if abs(dH_m[0]) > 1e-18
                else None
            )
            out[rn][sn] = {
                "dH_mean": dH_m,
                "dH_se": dH_se,
                "dH_ratios_vs_pp": ratios,
                "alpha_mean": _mean_se(alp_s)[0],
                "alpha_se": _mean_se(alp_s)[1],
                "rank1_res_ps_mean": rps_m,
                "rank1_res_ps_se": rps_se,
                "rank1_res_ps_z": float(rps_m / rps_se) if rps_se > 1e-18 else 0.0,
                "rank1_res_ss_mean": rss_m,
                "rank1_res_ss_se": rss_se,
                "rank1_res_ss_z": float(rss_m / rss_se) if rss_se > 1e-18 else 0.0,
                "vp_quad_from_dH_mean": vpq_m,
                "vp_quad_from_dH_se": vpq_se,
                "direct_vp_ripple_diff_mean": dvp_m,
                "direct_vp_ripple_diff_se": dvp_se,
                "direct_vp_ripple_max_abs": dvp_max,
                "det_H_remap": float(m_rem[0] * m_rem[2] - m_rem[1] ** 2),
                "det_H_raw": float(m_raw[0] * m_raw[2] - m_raw[1] ** 2),
                "H_remap_mean": [float(x) for x in m_rem],
                "H_raw_mean": [float(x) for x in m_raw],
                "gamma_remap": gam_rem,
                "gamma_raw": gam_raw,
                "delta_gamma_obs": dgam_obs,
                "delta_gamma_rank1_model": dgam_r1_model,
                "delta_gamma_rank1_model_err": r1_model_err,
                "delta_gamma_rank1_model_err_se": r1_model_err_se,
                "delta_gamma_two_param_model": dgam_2p_model,
                "delta_gamma_two_param_model_err": tp_model_err,
                "delta_gamma_two_param_model_err_se": tp_model_err_se,
                "measured_denom_decomp_rank1": md_r1,
                "measured_denom_decomp_two_param": md_2p,
                "measured_denom_decomp_vpq_corr": md_vpq_corr,
                "measured_denom_decomp_alg_res": md_alg_res,
            }
    return out


def _worker_p55b2_small_eps(args: tuple) -> dict[str, Any]:
    """
    Small-step (eps_small = 0.005) check of Delta H = H_raw - H_remap across ALL 8 seeds
    (no seed selection) to separate O(eps^2) finite-step vp_quad truncation from genuine beta != 0.
    """
    tag, seed, N, Ls, ell, m0, r_W, a_cut, eps_small = args
    u_pts = _det_uniform_box(f"{tag}_s{seed}", N, Ls)
    D = len(Ls)
    dv = D - 1
    Vol = float(np.prod(Ls))
    q1 = 2.0 * math.pi / Ls[-1]
    stencil_nz = [
        (eps_small, 0.0), (-eps_small, 0.0), (0.0, eps_small), (0.0, -eps_small),
        (eps_small, eps_small), (eps_small, -eps_small), (-eps_small, eps_small), (-eps_small, -eps_small),
    ]
    ops0 = _build_general_diag_rgg_operators(u_pts, Ls, ell, m0, r_W, 0.0, [0.0] * dv, 0.0, True, True, False, 1.0, True, False, False)
    a00 = _eval_actions_from_ops(ops0, D, Vol, ell, m0, r_W, a_cut, ("pasted",))["pasted"]

    def _get_H(rz: bool) -> dict[str, np.ndarray]:
        vs = [a00]
        for ep, es in stencil_nz:
            ops = _build_general_diag_rgg_operators(u_pts, Ls, ell, m0, r_W, q1, [ep] + [es] * (dv - 1), es, rz, True, False, 1.0, True, False, False)
            vs.append(_eval_actions_from_ops(ops, D, Vol, ell, m0, r_W, a_cut, ("pasted",))["pasted"])
        res_h: dict[str, np.ndarray] = {}
        for rn, ri in [("trlog", 0), ("smooth_k0", 1)]:
            H = np.zeros((3, 3), dtype=np.float64)
            for si in range(3):
                v00, vp, vm, sp1, sm1, vpp, vpm, vmp, vmm = [vs[k][ri][si] for k in range(9)]
                H[si] = [
                    (vp - 2.0 * v00 + vm) / (eps_small * eps_small),
                    (vpp - vpm - vmp + vmm) / (4.0 * eps_small * eps_small),
                    (sp1 - 2.0 * v00 + sm1) / (eps_small * eps_small),
                ]
            res_h[rn] = H
        return res_h

    H_rem = _get_H(True)
    H_raw = _get_H(False)
    out: dict[str, Any] = {"seed": int(seed), "eps_small": float(eps_small)}
    for rn in ("trlog", "smooth_k0"):
        out[rn] = {}
        for sn, si in [("sc", 0), ("dirac", 1), ("mult", 2)]:
            dH = H_raw[rn][si] - H_rem[rn][si]
            vpq = float(dv * dv * dH[0] - 2.0 * dv * dH[1] + dH[2])
            beta = float(dH[1] - dv * dH[0])
            out[rn][sn] = {
                "dH": [float(x) for x in dH],
                "beta_ps": beta,
                "vp_quad": vpq,
            }
    return out


def run_p55b2_rank1_and_volweight(ex: cf.ProcessPoolExecutor) -> dict[str, Any]:
    """
    Runs all 3 preparations (remap, raw, vol_weight) on frozen Probe 53 D=4 & D=5
    (8 seeds each, use_c0=True, common H(0)) at q1 (with Q_pasted, Q_50, Q_pasted_Zkin
    + volume-preserving ripple (-d, 1)) and 2*q1 (with Q_pasted), plus an unbiased
    ALL-8-SEED small-step (eps=0.005) O(eps^2) convergence check in both D=4 and D=5.
    """
    modes_q1 = ("pasted", "q50", "zkin")
    modes_q2 = ("pasted",)
    futs: dict[str, list[cf.Future]] = {}
    eps_small_futs: dict[str, list[cf.Future]] = {}
    for dtag, tag, N, Ls, ell, m0, rW, ac in [
        ("D4", P53_D4_TAG, P53_D4_N, P53_D4_LS, P53_D4_ELL, P53_D4_M0, P53_D4_RW, P53_D4_ACUT),
        ("D5", P53_D5_TAG, P53_D5_N, P53_D5_LS, P53_D5_ELL, P53_D5_M0, P53_D5_RW, P53_D5_ACUT),
    ]:
        futs[dtag] = [
            ex.submit(_worker_p55b2_seed, (tag, s, N, Ls, ell, m0, rW, ac, EPS_METRIC))
            for s in range(N_SEEDS_MAIN)
        ]
        eps_small_futs[dtag] = [
            ex.submit(_worker_p55b2_small_eps, (tag, s, N, Ls, ell, m0, rW, ac, 0.005))
            for s in range(N_SEEDS_MAIN)
        ]

    out: dict[str, Any] = {}
    for dtag, Ls in [("D4", P53_D4_LS), ("D5", P53_D5_LS)]:
        rows = [f.result() for f in futs[dtag]]
        se_rows = [f.result() for f in eps_small_futs[dtag]]
        dv = len(Ls) - 1
        q1 = 2.0 * math.pi / Ls[-1]
        q2 = 2.0 * q1
        r0 = [r["q0"] for r in rows]
        b_rem1 = _pack_hessian_pair(r0, [r["q1_remap"] for r in rows], dv, q1, modes_q1, True)
        b_raw1 = _pack_hessian_pair(r0, [r["q1_raw"] for r in rows], dv, q1, modes_q1, True)
        b_vol1 = _pack_hessian_pair(r0, [r["q1_volw"] for r in rows], dv, q1, modes_q1, True)
        b_rem2 = _pack_hessian_pair(r0, [r["q2_remap"] for r in rows], dv, q2, modes_q2, False)
        b_raw2 = _pack_hessian_pair(r0, [r["q2_raw"] for r in rows], dv, q2, modes_q2, False)
        b_vol2 = _pack_hessian_pair(r0, [r["q2_volw"] for r in rows], dv, q2, modes_q2, False)

        # Unbiased ALL-8-SEED paired small-step convergence (eps = 0.005 vs EPS_METRIC = 0.04)
        se_summary: dict[str, Any] = {"n_seeds": len(se_rows), "eps_small": 0.005, "eps_big": EPS_METRIC}
        for rn in ("trlog", "smooth_k0"):
            se_summary[rn] = {}
            for sn in ("sc", "dirac", "mult"):
                dH_sm = np.array([r[rn][sn]["dH"] for r in se_rows], dtype=np.float64)
                beta_sm = np.array([r[rn][sn]["beta_ps"] for r in se_rows], dtype=np.float64)
                vpq_sm = np.array([r[rn][sn]["vp_quad"] for r in se_rows], dtype=np.float64)
                H_rem_big = np.array(b_rem1["pasted"][rn][sn]["Hq_seeds"], dtype=np.float64)
                H_raw_big = np.array(b_raw1["pasted"][rn][sn]["Hq_seeds"], dtype=np.float64)
                dH_big = H_raw_big - H_rem_big
                beta_big = dH_big[:, 1] - dv * dH_big[:, 0]
                vpq_big = (dv * dv) * dH_big[:, 0] - 2.0 * dv * dH_big[:, 1] + dH_big[:, 2]

                dH_sm_m = [float(x) for x in np.mean(dH_sm, axis=0)]
                b_sm_m, b_sm_se = _mean_se(beta_sm)
                b_bg_m, b_bg_se = _mean_se(beta_big)
                v_sm_m, v_sm_se = _mean_se(vpq_sm)
                v_bg_m, v_bg_se = _mean_se(vpq_big)
                db_m, db_se = _mean_se(beta_sm - beta_big)
                se_summary[rn][sn] = {
                    "dH_small_mean": dH_sm_m,
                    "dH_small_ratios_vs_pp": [1.0, float(dH_sm_m[1] / dH_sm_m[0]), float(dH_sm_m[2] / dH_sm_m[0])],
                    "dH_small_seeds": [[float(x) for x in row] for row in dH_sm],
                    "beta_small_mean": b_sm_m, "beta_small_se": b_sm_se,
                    "beta_small_z": float(b_sm_m / b_sm_se) if b_sm_se > 1e-18 else 0.0,
                    "beta_big_mean": b_bg_m, "beta_big_se": b_bg_se,
                    "beta_diff_small_minus_big_mean": db_m, "beta_diff_small_minus_big_se": db_se,
                    "beta_mean_ratio_small_over_big": float(b_sm_m / b_bg_m) if abs(b_bg_m) > 1e-18 else None,
                    "vpq_small_mean": v_sm_m, "vpq_small_se": v_sm_se,
                    "vpq_big_mean": v_bg_m, "vpq_big_se": v_bg_se,
                    "vpq_mean_ratio_small_over_big": float(v_sm_m / v_bg_m) if abs(v_bg_m) > 1e-18 else None,
                    "vpq_mean_ratio_se": _jackknife_ratio_se(vpq_sm, vpq_big),
                }

        out[dtag] = {
            "d": dv,
            "q1": q1,
            "q2": q2,
            "q1_remap": b_rem1,
            "q1_raw": b_raw1,
            "q1_volw": b_vol1,
            "q2_remap": b_rem2,
            "q2_raw": b_raw2,
            "q2_volw": b_vol2,
            "delta_H_raw_minus_remap_q1_pasted": _analyze_delta_h_pair(b_raw1, b_rem1, dv, "pasted"),
            "delta_H_raw_minus_remap_q1_q50": _analyze_delta_h_pair(b_raw1, b_rem1, dv, "q50"),
            "delta_H_volw_minus_remap_q1_pasted": _analyze_delta_h_pair(b_vol1, b_rem1, dv, "pasted"),
            "delta_H_volw_minus_remap_q1_q50": _analyze_delta_h_pair(b_vol1, b_rem1, dv, "q50"),
            "delta_H_raw_minus_remap_q2_pasted": _analyze_delta_h_pair(b_raw2, b_rem2, dv, "pasted"),
            "delta_H_volw_minus_remap_q2_pasted": _analyze_delta_h_pair(b_vol2, b_rem2, dv, "pasted"),
            "eps_step_convergence": se_summary,
        }
    return out


# ==============================================================================
# P55B.3: FLAT PERIODIC COORDINATE CHANGE & SQUISHY-GRAIN COMPRESSION WAVES
# ==============================================================================


def run_p55b3_flat_coord_and_squishy_compression(ex: cf.ProcessPoolExecutor) -> dict[str, Any]:
    # (a) Separable 1D/5D torus benchmark reproducing GPT Pro's 4-row table
    L_tor = 2.0 * math.pi
    q_tor = 2.0
    eps_tor = 1e-3
    torus_rows: list[dict[str, Any]] = []
    for n_sites, q_ell in [(128, 0.5), (512, 0.125), (1024, 0.125), (1024, 0.0625)]:
        ell_t = q_ell / q_tor
        t_val = 0.5 * ell_t * ell_t
        z_g = np.linspace(0.0, L_tor, n_sites, endpoint=False)
        y_g = z_g + (eps_tor / q_tor) * np.sin(q_tor * z_g)
        J_g = 1.0 + eps_tor * np.cos(q_tor * z_g)
        dy = y_g[None, :] - y_g[:, None]
        dy -= L_tor * np.round(dy / L_tor)
        # Periodized 1D Gaussian quadrature kernel (m in {-2,-1,0,1,2}, keeping m=0 self-link K_ii = 1)
        K_mat = np.zeros((n_sites, n_sites), dtype=np.float64)
        for m_im in (-2, -1, 0, 1, 2):
            d_m = dy + m_im * L_tor
            K_mat += np.exp(-(d_m * d_m) / (2.0 * ell_t * ell_t))

        # Raw degree normalization
        d_raw = np.sum(K_mat, axis=1)
        is_raw = 1.0 / np.sqrt(d_raw)
        W_raw = K_mat * is_raw[:, None] * is_raw[None, :]
        L_raw = (np.eye(n_sites) - W_raw) / t_val
        ev_raw = sla.eigvalsh(0.5 * (L_raw + L_raw.T), lower=True, check_finite=False, overwrite_a=True)
        split_raw = float((ev_raw[2] - ev_raw[1]) / abs(eps_tor))

        # Proper-volume weighted quadrature d_i = sum_j K_ij J_j, W_ij = K_ij sqrt(J_i J_j / (d_i d_j))
        d_vw = K_mat @ J_g
        f_vw = np.sqrt(J_g / d_vw)
        W_vw = K_mat * f_vw[:, None] * f_vw[None, :]
        L_vw = (np.eye(n_sites) - W_vw) / t_val
        ev_vw = sla.eigvalsh(0.5 * (L_vw + L_vw.T), lower=True, check_finite=False, overwrite_a=True)
        split_vw = float((ev_vw[2] - ev_vw[1]) / abs(eps_tor))

        dense_pred = float(math.exp(-t_val) * (1.0 - math.exp(-4.0 * t_val)) / t_val)
        torus_rows.append(
            {
                "n": int(n_sites),
                "q_ell": float(q_ell),
                "ell": float(ell_t),
                "raw_split_over_eps": split_raw,
                "dense_prediction": dense_pred,
                "raw_vs_dense_abs_diff": float(abs(split_raw - dense_pred)),
                "vol_weighted_split_over_eps": split_vw,
                "suppression_factor": float(split_raw / max(split_vw, 1e-30)),
            }
        )

    # (a2) Dense-vs-sparse full spectral trace sweep (dz/ell = 1.57 -> 0.20 at ell=0.25)
    # Demonstrates why volw cancels the FULL SmoothK0 trace to ~1e-10 when dz/ell <= 0.4
    # yet leaves a finite sparse-quadrature residual when dz/ell >= 1.5 (matching RGG dx/ell > 2).
    trace_sweep: list[dict[str, Any]] = []
    ell_sw = 0.25
    t_sw = 0.5 * ell_sw * ell_sw
    for n_sw in (16, 32, 64, 128):
        z_sw = np.linspace(0.0, L_tor, n_sw, endpoint=False)

        def _eval_sw(ev_s: float, use_vw: bool) -> tuple[float, float]:
            y_s = z_sw + (ev_s / q_tor) * np.sin(q_tor * z_sw)
            J_s = 1.0 + ev_s * np.cos(q_tor * z_sw)
            dy_s = y_s[None, :] - y_s[:, None]
            dy_s -= L_tor * np.round(dy_s / L_tor)
            K_s = sum(np.exp(-((dy_s + m_im * L_tor) ** 2) / (2.0 * ell_sw * ell_sw)) for m_im in (-2, -1, 0, 1, 2))
            if use_vw:
                d_s = K_s @ J_s
                f_s = np.sqrt(J_s / d_s)
                W_s = K_s * f_s[:, None] * f_s[None, :]
            else:
                d_s = np.sum(K_s, axis=1)
                f_s = 1.0 / np.sqrt(d_s)
                W_s = K_s * f_s[:, None] * f_s[None, :]
            ev_L = np.maximum(sla.eigvalsh((np.eye(n_sw) - W_s) / t_sw, lower=True, check_finite=False, overwrite_a=True), 0.0)
            tr_k0 = float(np.sum(sps.k0(2.0 * P53_D4_ACUT * np.sqrt(ev_L + P53_D4_M0**2)))) / L_tor
            return tr_k0, float(ev_L[2] - ev_L[1])

        r0, _ = _eval_sw(0.0, False)
        rp, sp_r = _eval_sw(+eps_tor, False)
        rm, _ = _eval_sw(-eps_tor, False)
        v0, _ = _eval_sw(0.0, True)
        vp, sp_v = _eval_sw(+eps_tor, True)
        vm, _ = _eval_sw(-eps_tor, True)
        trace_sweep.append(
            {
                "n": int(n_sw),
                "dz_over_ell": float((L_tor / n_sw) / ell_sw),
                "raw_split_over_eps": float(sp_r / eps_tor),
                "volw_split_over_eps": float(sp_v / eps_tor),
                "raw_d2_TrK0_deps2": float((rp - 2.0 * r0 + rm) / (eps_tor * eps_tor)),
                "volw_d2_TrK0_deps2": float((vp - 2.0 * v0 + vm) / (eps_tor * eps_tor)),
            }
        )

    # (b) Full balanced n_s = 2 n_f disordered D=4 & D=5 RGGs at q1 and 2*q1
    futs: dict[str, list[cf.Future]] = {}
    for dtag, tag, N, Ls, ell, m0, rW, ac in [
        ("D4", P53_D4_TAG, P53_D4_N, P53_D4_LS, P53_D4_ELL, P53_D4_M0, P53_D4_RW, P53_D4_ACUT),
        ("D5", P53_D5_TAG, P53_D5_N, P53_D5_LS, P53_D5_ELL, P53_D5_M0, P53_D5_RW, P53_D5_ACUT),
    ]:
        futs[f"{dtag}_q1"] = [
            ex.submit(_worker_flat_coord_rgg, (tag, s, N, Ls, ell, m0, rW, ac, 1, EPS_METRIC, ("pasted", "q50")))
            for s in range(N_SEEDS_MAIN)
        ]
        futs[f"{dtag}_q2"] = [
            ex.submit(_worker_flat_coord_rgg, (tag, s, N, Ls, ell, m0, rW, ac, 2, EPS_METRIC, ("pasted",)))
            for s in range(N_SEEDS_MAIN)
        ]

    rgg_out: dict[str, Any] = {}
    for key, fl in futs.items():
        rows = [f.result() for f in fl]
        dtag = key.split("_")[0]
        Ls = P53_D4_LS if dtag == "D4" else P53_D5_LS
        q_mult = 1 if key.endswith("q1") else 2
        qv = q_mult * 2.0 * math.pi / Ls[-1]
        modes = ("pasted", "q50") if q_mult == 1 else ("pasted",)
        blk: dict[str, Any] = {
            "q": qv,
            "n_seeds": len(rows),
            "max_inv_y_res": float(max(r["max_inv_y_res"] for r in rows)),
        }
        for cname in ("relabel", "raw", "volw"):
            blk[cname] = {}
            for m in modes:
                blk[cname][m] = {}
                for rn in ("trlog", "smooth_k0"):
                    arr = np.array([r["controls"][cname][m][rn] for r in rows], dtype=np.float64)
                    sp_d: dict[str, Any] = {}
                    for sn, si in [("sc", 0), ("dirac", 1), ("mult", 2)]:
                        mv, sev = _mean_se(arr[:, si])
                        sp_d[sn] = {
                            "mean": mv,
                            "se": sev,
                            "z": float(mv / sev) if sev > 1e-18 else 0.0,
                            "per_q2_mean": float(mv / (qv * qv)),
                            "max_abs": float(np.max(np.abs(arr[:, si]))),
                            "seeds": [float(x) for x in arr[:, si]],
                        }
                    blk[cname][m][rn] = sp_d
        rgg_out[key] = blk

    # Compute q^2 scaling ratios C(2*q1) / (4 * C(q1)) for squishy-grain compression wave ('raw')
    comp_scaling: dict[str, Any] = {}
    for dtag in ("D4", "D5"):
        comp_scaling[dtag] = {}
        for rn in ("trlog", "smooth_k0"):
            c1_sc = rgg_out[f"{dtag}_q1"]["raw"]["pasted"][rn]["sc"]["mean"]
            c2_sc = rgg_out[f"{dtag}_q2"]["raw"]["pasted"][rn]["sc"]["mean"]
            c1_di = rgg_out[f"{dtag}_q1"]["raw"]["pasted"][rn]["dirac"]["mean"]
            c2_di = rgg_out[f"{dtag}_q2"]["raw"]["pasted"][rn]["dirac"]["mean"]
            c1_mu = rgg_out[f"{dtag}_q1"]["raw"]["pasted"][rn]["mult"]["mean"]
            c2_mu = rgg_out[f"{dtag}_q2"]["raw"]["pasted"][rn]["mult"]["mean"]
            v1_mu = rgg_out[f"{dtag}_q1"]["volw"]["pasted"][rn]["mult"]["mean"]
            comp_scaling[dtag][rn] = {
                "sc_q2_over_4q1": float(c2_sc / (4.0 * c1_sc)) if abs(c1_sc) > 1e-18 else None,
                "dirac_q2_over_4q1": float(c2_di / (4.0 * c1_di)) if abs(c1_di) > 1e-18 else None,
                "mult_q2_over_4q1": float(c2_mu / (4.0 * c1_mu)) if abs(c1_mu) > 1e-18 else None,
                "volw_over_raw_mult_q1": float(v1_mu / c1_mu) if abs(c1_mu) > 1e-18 else None,
            }

    return {
        "separable_torus_benchmark": torus_rows,
        "dense_vs_sparse_full_trace_sweep": trace_sweep,
        "disordered_rgg_flat_coord": rgg_out,
        "squishy_compression_q2_scaling": comp_scaling,
    }


# ==============================================================================
# P55B.4: METRIC-GAUGE COMPLETION (SHEAR H_tt, LONGITUDINAL h_zz, ROTATED q)
# ==============================================================================


def _aggregate_gauge_block(rows: list[dict[str, Any]], blk_pp: dict[str, Any] | None, dv: int, modes: tuple[str, ...]) -> dict[str, Any]:
    out: dict[str, Any] = {"n_seeds": len(rows)}
    for m in modes:
        out[m] = {}
        for rn in ("trlog", "smooth_k0"):
            out[m][rn] = {}
            for sn in ("sc", "dirac", "mult"):
                rec: dict[str, Any] = {}
                for field in (
                    "H_tt_raw", "H_tt_H0", "H_tt_sub",
                    "H_LL_raw", "H_LL_H0", "H_LL_sub",
                    "H_pL_sub", "H_sL_sub", "H_TL_sub",
                ):
                    vals = [r["modes"][m][rn][sn][field] for r in rows]
                    mv, sev = _mean_se(vals)
                    rec[f"{field}_mean"] = mv
                    rec[f"{field}_se"] = sev
                    if field in ("H_tt_sub", "H_LL_sub", "H_pL_sub", "H_sL_sub", "H_TL_sub"):
                        rec[f"{field}_seeds"] = [float(x) for x in vals]
                # Compare H_tt_sub against zero-free-parameter EH prediction -2 H_ps_sub / (d-1)
                if blk_pp is not None:
                    H0_s = np.array(blk_pp[m][rn][sn]["H0_seeds"], dtype=np.float64)
                    Hq_s = np.array(blk_pp[m][rn][sn]["Hq_seeds"], dtype=np.float64)
                    hps_sub = (Hq_s - 0.5 * H0_s)[:, 1]
                    htt_pred_s = -2.0 * hps_sub / float(dv - 1)
                    htt_obs_s = np.array(rec["H_tt_sub_seeds"], dtype=np.float64)
                    pred_m, pred_se = _mean_se(htt_pred_s)
                    diff_m, diff_se = _mean_se(htt_obs_s - htt_pred_s)
                    ratio_m = float(np.mean(htt_obs_s) / np.mean(htt_pred_s)) if abs(np.mean(htt_pred_s)) > 1e-18 else None
                    ratio_se = _jackknife_ratio_se(htt_obs_s, htt_pred_s)
                    rec["H_tt_EH_pred_mean"] = pred_m
                    rec["H_tt_EH_pred_se"] = pred_se
                    rec["H_tt_minus_pred_mean"] = diff_m
                    rec["H_tt_minus_pred_se"] = diff_se
                    rec["H_tt_over_EH_pred"] = ratio_m
                    rec["H_tt_over_EH_pred_se"] = ratio_se
                    rec["H_hh_sub_mean"] = 0.25 * rec["H_tt_sub_mean"]
                    rec["H_LL_over_H_tt"] = (
                        float(rec["H_LL_sub_mean"] / rec["H_tt_sub_mean"])
                        if abs(rec["H_tt_sub_mean"]) > 1e-18
                        else None
                    )
                out[m][rn][sn] = rec
    return out


def run_p55b4_gauge_completion(ex: cf.ProcessPoolExecutor, p55b2_out: dict[str, Any]) -> dict[str, Any]:
    modes_g = ("pasted", "q50")
    futs_main: dict[str, list[cf.Future]] = {}
    for dtag, tag, N, Ls, ell, m0, rW, ac in [
        ("D4", P53_D4_TAG, P53_D4_N, P53_D4_LS, P53_D4_ELL, P53_D4_M0, P53_D4_RW, P53_D4_ACUT),
        ("D5", P53_D5_TAG, P53_D5_N, P53_D5_LS, P53_D5_ELL, P53_D5_M0, P53_D5_RW, P53_D5_ACUT),
    ]:
        futs_main[dtag] = [
            ex.submit(_worker_p55b4_seed, (tag, s, N, Ls, ell, m0, rW, ac, EPS_METRIC))
            for s in range(N_SEEDS_MAIN)
        ]

    # Rotated momentum test on cubic D=4 box [5.6, 5.6, 5.6, 5.6], N=320, 4 seeds (q along z vs q along x_1)
    Ls_cub = [5.6, 5.6, 5.6, 5.6]
    futs_cub = [
        ex.submit(_worker_p55b4_cubic_rot_seed, ("p55_cub_d4", s, 320, Ls_cub, 0.65, 1.4, 0.7, 0.65, EPS_METRIC))
        for s in range(N_SEEDS_ROT)
    ]

    out: dict[str, Any] = {}
    for dtag, dv in [("D4", 3), ("D5", 4)]:
        rows = [f.result() for f in futs_main[dtag]]
        out[dtag] = {
            "remap": _aggregate_gauge_block([r["remap"] for r in rows], p55b2_out[dtag]["q1_remap"], dv, modes_g),
            "volw": _aggregate_gauge_block([r["volw"] for r in rows], p55b2_out[dtag]["q1_volw"], dv, modes_g),
            "raw": _aggregate_gauge_block([r["raw"] for r in rows], p55b2_out[dtag]["q1_raw"], dv, ("pasted",)),
        }

    # Summarize rotated momentum on cubic D=4 box
    cub_rows = [f.result() for f in futs_cub]
    q_cub = 2.0 * math.pi / Ls_cub[-1]
    rot_cmp: dict[str, Any] = {"Ls": Ls_cub, "q": q_cub, "n_seeds": N_SEEDS_ROT}
    for rn in ("trlog", "smooth_k0"):
        qz_Hsub = np.array([r["qz"][rn]["H_sub"] for r in cub_rows], dtype=np.float64)
        qx_Hsub = np.array([r["qx1"][rn]["H_sub"] for r in cub_rows], dtype=np.float64)
        qz_tt = np.array([r["qz"][rn]["H_tt_sub"] for r in cub_rows], dtype=np.float64)
        qx_tt = np.array([r["qx1"][rn]["H_tt_sub"] for r in cub_rows], dtype=np.float64)
        qz_LL = np.array([r["qz"][rn]["H_LL_sub"] for r in cub_rows], dtype=np.float64)
        qx_LL = np.array([r["qx1"][rn]["H_LL_sub"] for r in cub_rows], dtype=np.float64)
        sz = _summarize_hessian(qz_Hsub, 3, q_cub)
        sx = _summarize_hessian(qx_Hsub, 3, q_cub)
        dtt_m, dtt_se = _mean_se(qx_tt - qz_tt)
        dhps_m, dhps_se = _mean_se(qx_Hsub[:, 1] - qz_Hsub[:, 1])
        rot_cmp[rn] = {
            "qz_H_ps": sz["mean"][1], "qz_H_ps_se": sz["se"][1],
            "qx1_H_ps": sx["mean"][1], "qx1_H_ps_se": sx["se"][1],
            "diff_H_ps_mean": dhps_m, "diff_H_ps_se": dhps_se,
            "qz_gamma": sz["gamma"], "qz_gamma_se": sz["gamma_se"],
            "qx1_gamma": sx["gamma"], "qx1_gamma_se": sx["gamma_se"],
            "qz_H_tt": _mean_se(qz_tt)[0], "qz_H_tt_se": _mean_se(qz_tt)[1],
            "qx1_H_tt": _mean_se(qx_tt)[0], "qx1_H_tt_se": _mean_se(qx_tt)[1],
            "diff_H_tt_mean": dtt_m, "diff_H_tt_se": dtt_se,
            "qz_H_LL": _mean_se(qz_LL)[0], "qx1_H_LL": _mean_se(qx_LL)[0],
            "qz_H_sub_seeds": [[float(x) for x in row] for row in qz_Hsub],
            "qx1_H_sub_seeds": [[float(x) for x in row] for row in qx_Hsub],
            "qz_H_tt_seeds": [float(x) for x in qz_tt],
            "qx1_H_tt_seeds": [float(x) for x in qx_tt],
            "qz_H_LL_seeds": [float(x) for x in qz_LL],
            "qx1_H_LL_seeds": [float(x) for x in qx_LL],
        }
    out["D4_rotated_momentum_cubic"] = rot_cmp
    return out


# ==============================================================================
# P55B.5: DIRECT TRAPPED-PACKET SOURCE METRIC DERIVATIVES & LAUE BALANCE
# ==============================================================================


def run_p55b5_source_derivatives() -> dict[str, Any]:
    """
    Directly differentiate total source energy E(phi, psi) with respect to uniform
    metric amplitudes (phi, psi) at fixed conserved U(1) charge / occupation Q via
    centered finite differences (delta = 1e-5) across 5 preparations:
      1. Standalone Gaussian KG wavepackets (m = 10, 3, 1; sig_p = 1.0, Q = 1) in 1D and 3D;
      2. Exact Probe 53 G5b synchronized 2-body initial preparations (10/10, 10/15, 18/18),
         reproducing Probe 53's archived init_spatial_stress_to_energy_ratio to < 1e-12
         alongside their uniform integrated metric derivative j/rho;
      3. Rigid-box confined 3D massless wave / photon (wall excluded -> j/rho = -1, gamma = 1/2);
      4. Self-consistently confined equilibrium 3D light-in-a-box (MIT bag & elastic shell);
      5. Continuous 3D relativistic spherical Q-ball soliton (with 2x radial refinement,
         equilibrium vs squeezed must-fail control).
    """
    delta = 1e-5

    def _num_derivs(e_fn) -> dict[str, Any]:
        e0 = float(e_fn(0.0, 0.0))
        rho = float((e_fn(+delta, 0.0) - e_fn(-delta, 0.0)) / (2.0 * delta))
        j = float((e_fn(0.0, +delta) - e_fn(0.0, -delta)) / (2.0 * delta))
        j_over_rho = float(j / rho)
        d4_den = 1.0 - j_over_rho
        d5_den = 2.0 - j_over_rho
        if abs(d4_den) < 1e-7:
            gam_4d, st_4d = None, "singular_denominator"
        else:
            gam_4d, st_4d = float(1.0 / d4_den), "finite"
        if abs(d5_den) < 1e-7:
            gam_5d, st_5d = None, "singular_denominator"
        else:
            gam_5d, st_5d = float(1.0 / d5_den), "finite"
        return {
            "E0": e0,
            "rho": rho,
            "j": j,
            "j_over_rho": j_over_rho,
            "active_mass_ratio_4d": float(d4_den),
            "gamma_4d_EH": gam_4d,
            "gamma_4d_status": st_4d,
            "gamma_5d_EH": gam_5d,
            "gamma_5d_status": st_5d,
        }

    # 1. Standalone Gaussian KG wavepackets (m = 10, 3, 1; sig_p = 1.0; unit charge Q = 1)
    L_g5 = 16.0
    N_g5 = 512
    dz_g5 = L_g5 / N_g5
    z_g5 = np.linspace(-0.5 * L_g5, 0.5 * L_g5, N_g5, endpoint=False)
    sig_p = 1.0
    standalone_kg: dict[str, Any] = {}
    for mw in (10.0, 3.0, 1.0):
        psi_1d = np.exp(-0.5 * (z_g5 / sig_p) ** 2).astype(np.complex128)
        ks_1d = 2.0 * math.pi * np.fft.fftfreq(N_g5, d=dz_g5)
        om_1d = np.sqrt(ks_1d * ks_1d + mw * mw)
        psi_k = np.fft.fft(psi_1d)
        pi_1d = np.fft.ifft(-1j * om_1d * psi_k)
        q_1d = float(np.sum(-2.0 * np.imag(np.conj(psi_1d) * pi_1d)) * dz_g5)
        psi_1d /= math.sqrt(q_1d)
        pi_1d /= math.sqrt(q_1d)
        K1 = float(np.sum(np.abs(pi_1d) ** 2) * dz_g5)
        G1 = float(np.sum((ks_1d**2) * (np.abs(np.fft.fft(psi_1d)) ** 2)) * (dz_g5 / N_g5))
        V1 = float((mw * mw) * np.sum(np.abs(psi_1d) ** 2) * dz_g5)

        def _e_1d(ph: float, ps: float, K=K1, G=G1, V=V1) -> float:
            return math.exp(ph - ps) * K + math.exp(ph - ps) * G + math.exp(ph + ps) * V

        k_rad = np.linspace(0.0, 30.0, 6001)
        dk_r = k_rad[1] - k_rad[0]
        w_k = (k_rad**2) * np.exp(-(k_rad**2) * (sig_p**2))
        om_3 = np.sqrt(k_rad**2 + mw**2)
        norm_q3 = _trapz_dx(2.0 * om_3 * w_k, dk_r)
        K3 = _trapz_dx((om_3**2) * w_k, dk_r) / norm_q3
        G3 = _trapz_dx((k_rad**2) * w_k, dk_r) / norm_q3
        V3 = _trapz_dx((mw**2) * w_k, dk_r) / norm_q3

        def _e_3d(ph: float, ps: float, K=K3, G=G3, V=V3) -> float:
            return math.exp(ph - 3.0 * ps) * K + math.exp(ph + ps) * G + math.exp(ph + 3.0 * ps) * V

        pi_rest = (-1j * mw) * psi_1d
        q_rest = float(np.sum(-2.0 * np.imag(np.conj(psi_1d) * pi_rest)) * dz_g5)
        scale_r = 1.0 / q_rest
        K1_r = float(np.sum(np.abs(pi_rest) ** 2) * dz_g5 * scale_r)
        G1_r = float(np.sum(np.abs(np.roll(psi_1d, -1) - psi_1d) ** 2) / dz_g5 * scale_r)
        V1_r = float((mw * mw) * np.sum(np.abs(psi_1d) ** 2) * dz_g5 * scale_r)

        def _e_1d_rest(ph: float, ps: float, K=K1_r, G=G1_r, V=V1_r) -> float:
            return math.exp(ph - ps) * K + math.exp(ph - ps) * G + math.exp(ph + ps) * V

        standalone_kg[f"m_{int(mw)}"] = {
            "m": mw,
            "sig_p": sig_p,
            "packet_1d_onshell": _num_derivs(_e_1d),
            "packet_1d_rest_init": _num_derivs(_e_1d_rest),
            "packet_3d_isotropic_onshell": _num_derivs(_e_3d),
        }

    # 2. Exact Probe 53 G5b synchronized 2-body initial preparations (reproducing U53:1856-1915 verbatim)
    j53 = json.loads(UPSTREAM_P53_JSON.read_text(encoding="utf-8"))
    b1_53 = j53["results"]["P53B"]["P53B1"]
    b2_53 = j53["results"]["P53B"]["P53B2"]
    g5b_53 = j53["results"]["P53B"]["P53B3"]["g5b_live_2body_reciprocal_pde"]
    d4_bloch_modes = [
        (float(r["q"]), float(r["species"]["mult"]["H_pp"]), float(r["species"]["mult"]["H_ps"]), float(r["species"]["mult"]["H_ss"]))
        for r in b1_53["D4_L16_modes_1_to_5"]
    ]
    rgg4_m = b2_53["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["raw"]["mean"]
    d4_rgg_modes = [(float(b2_53["D4_N320_Lp5p2_Lz7p2"]["q"]), float(rgg4_m[0]), float(rgg4_m[1]), float(rgg4_m[2]))]

    p53_g5b_exact: dict[str, Any] = {}
    for cname, mode_hs, L_b, m1_v, m2_v, g_c, z1_0, z2_0, sig_b in [
        ("Live2Body_Bloch_D4_EqualMass", d4_bloch_modes, 16.0, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85),
        ("Live2Body_Bloch_D4_UnequalMass", d4_bloch_modes, 16.0, 10.0, 15.0, 2.5e-5, -2.5, +2.5, 0.85),
        ("Live2Body_FiniteRGG_D4_Raw_EqualMass", d4_rgg_modes, 7.2, 18.0, 18.0, 4.0e-5, -1.2, +1.2, 0.45),
    ]:
        N_gr = 512
        dz_b = L_b / N_gr
        z_b = np.linspace(-0.5 * L_b, 0.5 * L_b, N_gr, endpoint=False)
        inv_dz2 = 1.0 / (dz_b * dz_b)

        def _init_p53(z0_v: float, mw_v: float) -> np.ndarray:
            arr = np.exp(-0.5 * ((z_b - z0_v) / sig_b) ** 2).astype(np.complex128)
            dp = np.roll(arr, -1) - arr
            ef = float(0.5 * np.sum((mw_v * mw_v) * (np.abs(arr) ** 2) + (np.abs(dp) ** 2) * inv_dz2 + (mw_v * mw_v) * (np.abs(arr) ** 2)) * dz_b)
            return arr * math.sqrt(mw_v / ef)

        p1_b = _init_p53(z1_0, m1_v)
        p2_b = _init_p53(z2_0, m2_v)
        cos_m = np.array([np.cos(qm * z_b) for qm, *_ in mode_hs], dtype=np.float64)
        sin_m = np.array([np.sin(qm * z_b) for qm, *_ in mode_hs], dtype=np.float64)

        N_f = np.ones(N_gr, dtype=np.float64)
        c_f = np.ones(N_gr, dtype=np.float64)
        proj_stress_ratio = 0.0
        for _ in range(6):
            P1_b = (-1j * (N_f / c_f) * m1_v) * p1_b
            P2_b = (-1j * (N_f / c_f) * m2_v) * p2_b
            cm = 0.5 * (c_f + np.roll(c_f, -1))
            g1 = cm * (np.abs(np.roll(p1_b, -1) - p1_b) ** 2) * inv_dz2
            g2 = cm * (np.abs(np.roll(p2_b, -1) - p2_b) ** 2) * inv_dz2
            g1_c = 0.5 * (g1 + np.roll(g1, 1))
            g2_c = 0.5 * (g2 + np.roll(g2, 1))
            k1 = c_f * (np.abs(P1_b) ** 2)
            k2 = c_f * (np.abs(P2_b) ** 2)
            m_1 = ((N_f * N_f) / c_f) * (m1_v * m1_v) * (np.abs(p1_b) ** 2)
            m_2 = ((N_f * N_f) / c_f) * (m2_v * m2_v) * (np.abs(p2_b) ** 2)
            rho_arr = g_c * 0.5 * (k1 + g1_c + m_1 + k2 + g2_c + m_2)
            s_arr = g_c * 0.5 * (-k1 - g1_c + m_1 - k2 - g2_c + m_2)
            U_b = np.zeros(N_gr, dtype=np.float64)
            V_b = np.zeros(N_gr, dtype=np.float64)
            e_n2, s_n2 = 0.0, 0.0
            for im, (_, hpp, hps, hss) in enumerate(mode_hs):
                rc = (2.0 / L_b) * float(np.sum(rho_arr * cos_m[im]) * dz_b)
                rs = (2.0 / L_b) * float(np.sum(rho_arr * sin_m[im]) * dz_b)
                sc_v = (2.0 / L_b) * float(np.sum(s_arr * cos_m[im]) * dz_b)
                ss_v = (2.0 / L_b) * float(np.sum(s_arr * sin_m[im]) * dz_b)
                e_n2 += rc * rc + rs * rs
                s_n2 += sc_v * sc_v + ss_v * ss_v
                det = hpp * hss - hps * hps
                U_b += (rc * hss / det) * cos_m[im] + (rs * hss / det) * sin_m[im]
                V_b += (rc * hps / det) * cos_m[im] + (rs * hps / det) * sin_m[im]
            proj_stress_ratio = math.sqrt(s_n2 / e_n2) if e_n2 > 1e-30 else 0.0
            N_f = np.exp(-U_b)
            c_f = np.exp(-(U_b + V_b))
        P1_b = (-1j * (N_f / c_f) * m1_v) * p1_b
        P2_b = (-1j * (N_f / c_f) * m2_v) * p2_b
        # Uniform metric shift (phi, psi) on the exact synchronized 2-body initial canonical data:
        # N -> N_f * e^phi, c -> c_f * e^{phi - psi} => K_sync ~ e^{phi-psi}, G_sync ~ e^{phi-psi}, M_sync ~ e^{phi+psi}
        cm = 0.5 * (c_f + np.roll(c_f, -1))
        K_sync = float(0.5 * np.sum(c_f * (np.abs(P1_b) ** 2 + np.abs(P2_b) ** 2)) * dz_b)
        G_sync = float(0.5 * np.sum(cm * (np.abs(np.roll(p1_b, -1) - p1_b) ** 2 + np.abs(np.roll(p2_b, -1) - p2_b) ** 2) * inv_dz2) * dz_b)
        V_sync = float(0.5 * np.sum(((N_f * N_f) / c_f) * ((m1_v * m1_v) * np.abs(p1_b) ** 2 + (m2_v * m2_v) * np.abs(p2_b) ** 2)) * dz_b)
        up_ratio = float(g5b_53[cname]["init_spatial_stress_to_energy_ratio"])
        p53_g5b_exact[cname] = {
            "L_box": L_b, "m1": m1_v, "m2": m2_v, "sig_p": sig_b, "g_cpl": g_c,
            "reproduced_p53_init_stress_ratio": float(proj_stress_ratio),
            "upstream_p53_init_stress_ratio": up_ratio,
            "reproduction_abs_err": float(abs(proj_stress_ratio - up_ratio)),
            "uniform_metric_derivs_1d_synced": _num_derivs(
                lambda ph, ps, K=K_sync, G=G_sync, V=V_sync: math.exp(ph - ps) * K + math.exp(ph - ps) * G + math.exp(ph + ps) * V
            ),
        }

    # 3. Rigid-box confined 3D massless wave / photon (wall stress EXCLUDED)
    L_box = 1.0
    rigid_modes: dict[str, Any] = {}
    for m_lbl, (nx, ny, nz) in [("mode_111", (1, 1, 1)), ("mode_211", (2, 1, 1))]:
        k2 = (math.pi / L_box) ** 2 * (nx * nx + ny * ny + nz * nz)
        om = math.sqrt(k2)

        def _e_rigid(ph: float, ps: float, kv=om) -> float:
            return 0.5 * kv * (math.exp(ph - 3.0 * ps) + math.exp(ph + ps))

        d_canon = _num_derivs(_e_rigid)
        d_adiab = _num_derivs(lambda ph, ps, kv=om: math.exp(ph - ps) * kv)
        rigid_modes[m_lbl] = {
            "k_norm": om,
            "canonical_fixed_Q": d_canon,
            "adiabatic_eigenmode": d_adiab,
            "canon_vs_adiab_j_over_rho_diff": float(abs(d_canon["j_over_rho"] - d_adiab["j_over_rho"])),
        }

    # 4. Self-consistently confined equilibrium 3D "light-in-a-box" (MIT bag & elastic surface-tension shell)
    c_mode = math.pi * math.sqrt(3.0)
    B_bag = 1.0
    R0_bag = (c_mode / (3.0 * B_bag)) ** 0.25
    e_bag_light = lambda ph, ps: math.exp(ph) * (c_mode / (math.exp(ps) * R0_bag))
    e_bag_wall = lambda ph, ps: math.exp(ph) * (B_bag * (math.exp(ps) * R0_bag) ** 3)
    e_bag_tot = lambda ph, ps: e_bag_light(ph, ps) + e_bag_wall(ph, ps)
    bag_res = {
        "R0_eq": float(R0_bag),
        "light_only": _num_derivs(e_bag_light),
        "wall_only": _num_derivs(e_bag_wall),
        "combined_equilibrium": _num_derivs(e_bag_tot),
    }

    sig_s = 1.0
    R0_sh = (c_mode / (2.0 * sig_s)) ** (1.0 / 3.0)
    e_sh_light = lambda ph, ps: math.exp(ph) * (c_mode / (math.exp(ps) * R0_sh))
    e_sh_wall = lambda ph, ps: math.exp(ph) * (sig_s * (math.exp(ps) * R0_sh) ** 2)
    e_sh_tot = lambda ph, ps: e_sh_light(ph, ps) + e_sh_wall(ph, ps)
    shell_res = {
        "R0_eq": float(R0_sh),
        "light_only": _num_derivs(e_sh_light),
        "wall_only": _num_derivs(e_sh_wall),
        "combined_equilibrium": _num_derivs(e_sh_tot),
    }

    # 5. Continuous 3D relativistic spherical Q-ball soliton (no box walls!) + 2x radial & box refinement
    m_q, om_q, lam4, lam6 = 1.0, 0.70, 2.0, 1.0

    def _solve_qball_grid(R_max_g: float, N_r_g: int) -> dict[str, Any]:
        dr_g = R_max_g / N_r_g
        r_arr = np.linspace(0.0, R_max_g, N_r_g + 1)

        def _f(uv: float) -> float:
            return (m_q * m_q - om_q * om_q) * uv - lam4 * (uv**3) + lam6 * (uv**5)

        def _shoot(u0: float) -> tuple[np.ndarray, np.ndarray, int]:
            u = np.zeros(N_r_g + 1, dtype=np.float64)
            up = np.zeros(N_r_g + 1, dtype=np.float64)
            u[0] = u0
            up[0] = 0.0
            u2_0 = _f(u0) / 3.0
            u[1] = u0 + 0.5 * u2_0 * dr_g * dr_g
            up[1] = u2_0 * dr_g
            flag = 0
            for i in range(1, N_r_g):
                ri, ui, vi = r_arr[i], u[i], up[i]
                k1u, k1v = vi, _f(ui) - (2.0 / ri) * vi
                rm = ri + 0.5 * dr_g
                um, vm = ui + 0.5 * dr_g * k1u, vi + 0.5 * dr_g * k1v
                k2u, k2v = vm, _f(um) - (2.0 / rm) * vm
                um2, vm2 = ui + 0.5 * dr_g * k2u, vi + 0.5 * dr_g * k2v
                k3u, k3v = vm2, _f(um2) - (2.0 / rm) * vm2
                re, ue, ve = ri + dr_g, ui + dr_g * k3u, vi + dr_g * k3v
                k4u, k4v = ve, _f(ue) - (2.0 / re) * ve
                u_next = ui + (dr_g / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
                v_next = vi + (dr_g / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
                u[i + 1] = u_next
                up[i + 1] = v_next
                if u_next < 0.0:
                    flag = -1
                    u[i + 1 :] = 0.0
                    up[i + 1 :] = 0.0
                    break
                if v_next > 0.0:
                    flag = +1
                    u[i + 1 :] = u_next
                    up[i + 1 :] = 0.0
                    break
            return u, up, flag

        u_lo, u_hi = 0.80, 1.3038
        _, _, f_lo = _shoot(u_lo)
        _, _, f_hi = _shoot(u_hi)
        if not (f_lo == +1 and f_hi == -1):
            raise RuntimeError(f"Q-ball bracket failed: {f_lo}, {f_hi}")
        for _ in range(56):
            u_mid = 0.5 * (u_lo + u_hi)
            _, _, fl = _shoot(u_mid)
            if fl > 0:
                u_lo = u_mid
            else:
                u_hi = u_mid
        u0_s = 0.5 * (u_lo + u_hi)
        u_sol, up_sol, fl_fin = _shoot(u0_s)
        i_start = max(1, int(round(2.0 / dr_g)))
        i_min = int(np.argmin(np.abs(u_sol[i_start:])) + i_start)
        u_pre_cut = float(u_sol[max(i_min - 1, 0)])
        u_sol[i_min:] = 0.0
        up_sol[i_min:] = 0.0
        w_r = 4.0 * math.pi * (r_arr * r_arr)
        u2 = u_sol * u_sol
        U_pot = (m_q * m_q) * u2 - 0.5 * lam4 * (u2**2) + (lam6 / 3.0) * (u2**3)
        Kq = _trapz_dx(w_r * (om_q * om_q) * u2, dr_g)
        Gq = _trapz_dx(w_r * (up_sol * up_sol), dr_g)
        Vq = _trapz_dx(w_r * U_pot, dr_g)
        Qq = _trapz_dx(w_r * (2.0 * om_q) * u2, dr_g)
        eq_d = _num_derivs(lambda ph, ps: math.exp(ph - 3.0 * ps) * Kq + math.exp(ph + ps) * Gq + math.exp(ph + 3.0 * ps) * Vq)
        sample_idx = [int(round(k * N_r_g / 25.0)) for k in range(26)]
        return {
            "R_max": float(R_max_g), "N_r": int(N_r_g), "u0_star": float(u0_s), "shooting_flag": int(fl_fin),
            "r_tail_cut": float(r_arr[i_min]), "u_tail_cut": u_pre_cut,
            "Q_charge": float(Qq), "K_kin": float(Kq), "G_grad": float(Gq), "V_pot": float(Vq),
            "j_kin_plus_grad": float(-3.0 * Kq + Gq), "j_pot": float(3.0 * Vq),
            "derrick_virial_rel_err": float(abs(-3.0 * Kq + Gq + 3.0 * Vq) / (Kq + Gq + Vq)),
            "equilibrium": eq_d,
            "profile_samples_r_u": [[float(r_arr[idx]), float(u_sol[idx])] for idx in sample_idx],
        }

    qb_base = _solve_qball_grid(25.0, 2500)
    qb_ref = _solve_qball_grid(30.0, 5000)
    lam_sq = 1.25
    K_sq = (lam_sq**3) * qb_base["K_kin"]
    G_sq = (lam_sq**-1) * qb_base["G_grad"]
    V_sq = (lam_sq**-3) * qb_base["V_pot"]
    qb_squeezed = _num_derivs(lambda ph, ps: math.exp(ph - 3.0 * ps) * K_sq + math.exp(ph + ps) * G_sq + math.exp(ph + 3.0 * ps) * V_sq)

    return {
        "standalone_gaussian_kg_packets": standalone_kg,
        "p53_g5b_exact_initial_packets": p53_g5b_exact,
        "rigid_box_3d_massless_photon": rigid_modes,
        "equilibrium_3d_mit_bag_light_in_box": bag_res,
        "equilibrium_3d_elastic_shell_light_in_box": shell_res,
        "continuous_3d_qball_soliton": {
            "params": {"m": m_q, "omega": om_q, "lam4": lam4, "lam6": lam6, "R_max": 25.0, "N_r": 2500, "squeeze_lambda": lam_sq},
            **qb_base,
            "must_fail_squeezed_1p25": qb_squeezed,
            "radial_refinement_N5000_R30": qb_ref,
        },
    }


# ==============================================================================
# P55C: DERIVED VERDICT TABLE & STRICT DEFENSIVE STANDALONE VALIDATOR
# ==============================================================================


def derive_p55c_verdicts(p55a: dict[str, Any], p55b: dict[str, Any], upstream: dict[str, Any]) -> dict[str, Any]:
    b1 = p55b["P55B_1_wilson_and_mass_shift"]
    b2 = p55b["P55B_2_rank1_and_volweight"]
    b3 = p55b["P55B_3_flat_coord_and_squishy"]
    b4 = p55b["P55B_4_gauge_completion"]
    b5 = p55b["P55B_5_source_derivatives"]

    # Check 1: Symbolic proofs T1-T5 + upstream pins
    c_sym = bool(p55a["all_passed"] is True and upstream["verified"] is True)

    # Check 2: Exact Wilson operator identity (<1e-13) & Probe 50 6-seed TrLog + SmoothK0 benchmark reproduction
    id_max = max(
        b1["curved_operator_identities"]["D4_curved_s0"]["identity_max_abs_err"],
        b1["curved_operator_identities"]["D5_curved_s0"]["identity_max_abs_err"],
        b1["probe50_6seed_d5_benchmark"]["identity_max_abs_err"],
    )
    pb = b1["probe50_6seed_d5_benchmark"]
    p50_tr_q1 = pb["tt_responses"]["trlog"]["q1"]
    p50_tr_q2 = pb["tt_responses"]["trlog"]["q2"]
    p50_sm_q1 = pb["tt_responses"]["smooth_k0"]["q1"]
    up_tr = pb["upstream_p50_trlog_targets"]
    p50_eq_q50 = pb["equal_mass_shift_0p700_to_0p735_smooth_k0"]["q50"]["mean"]
    p50_eq_pas = pb["equal_mass_shift_0p700_to_0p735_smooth_k0"]["pasted"]["mean"]
    tr_q1_err = abs(p50_tr_q1["q50_mean"] - up_tr["q1_mean"])
    tr_q2_err = abs(p50_tr_q2["q50_mean"] - up_tr["q2_mean"])
    c_wilson_id = bool(
        id_max < 1e-13
        and tr_q1_err < 1e-9
        and tr_q2_err < 1e-9
        and p50_sm_q1["pasted_mean"] < 0.6 * p50_sm_q1["q50_mean"]
        and p50_eq_q50 < -5e-4
        and p50_eq_pas < -5e-4
    )

    # Check 3: Rank-1 vs two-parameter Delta H test, exact VP ripple annihilation (<1e-11),
    # measured-denominator algebraic identity (<1e-11), AND unbiased ALL-8-SEED O(eps^2) convergence
    vp_vals = [
        b2[d]["delta_H_raw_minus_remap_q1_pasted"][rn]["mult"]["direct_vp_ripple_max_abs"]
        for d in ("D4", "D5") for rn in ("trlog", "smooth_k0")
    ]
    alg_vals = [
        b2[d]["delta_H_raw_minus_remap_q1_pasted"][rn]["mult"]["measured_denom_decomp_alg_res"]
        for d in ("D4", "D5") for rn in ("trlog", "smooth_k0")
    ]
    if any(not _is_num(v) for v in vp_vals + alg_vals):
        vp_max_err = float("inf")
        alg_res_max = float("inf")
        c_rank1_diag = False
    else:
        vp_max_err = float(max(vp_vals))
        alg_res_max = float(max(abs(v) for v in alg_vals))
        eps_conv_ok = True
        for d in ("D4", "D5"):
            ec = b2[d]["eps_step_convergence"]["smooth_k0"]["mult"]
            vr = ec.get("vpq_mean_ratio_small_over_big")
            br = ec.get("beta_mean_ratio_small_over_big")
            if not (_is_num(vr) and _is_num(br) and 0.0 < float(vr) < 0.03 and 0.7 < float(br) < 1.3):
                eps_conv_ok = False
        c_rank1_diag = bool(vp_max_err < 1e-11 and alg_res_max < 1e-11 and eps_conv_ok)

    # Check 4: Flat periodic coordinate change torus reproduction + dense/sparse trace sweep + RGG relabel null
    t_rows = b3["separable_torus_benchmark"]
    sw_rows = b3["dense_vs_sparse_full_trace_sweep"]
    c_torus = bool(
        len(t_rows) == 4
        and len(sw_rows) == 4
        and all(r["raw_vs_dense_abs_diff"] < 1e-4 for r in t_rows)
        and abs(t_rows[3]["raw_split_over_eps"] - 3.99415) < 2e-4
        and t_rows[3]["vol_weighted_split_over_eps"] < 1e-8
        and t_rows[2]["vol_weighted_split_over_eps"] < 1e-9
        and abs(sw_rows[-1]["volw_d2_TrK0_deps2"]) < 1e-8
        and abs(sw_rows[0]["volw_d2_TrK0_deps2"]) > 1e-3
    )
    relabel_max = float(
        max(
            b3["disordered_rgg_flat_coord"][k]["relabel"]["pasted"][rn]["mult"]["max_abs"]
            for k in ("D4_q1", "D5_q1", "D4_q2", "D5_q2") for rn in ("trlog", "smooth_k0")
        )
    )
    c_relabel_null = bool(relabel_max < 1e-11)

    # Check 5: Metric-gauge completion across BOTH D4 & D5 (longitudinal h_zz decoupling + shear H_tt vs EH pred)
    ll_rem_d4 = abs(b4["D4"]["remap"]["pasted"]["smooth_k0"]["mult"]["H_LL_sub_mean"])
    ll_raw_d4 = abs(b4["D4"]["raw"]["pasted"]["smooth_k0"]["mult"]["H_LL_sub_mean"])
    ll_rem_d5 = abs(b4["D5"]["remap"]["pasted"]["smooth_k0"]["mult"]["H_LL_sub_mean"])
    ll_raw_d5 = abs(b4["D5"]["raw"]["pasted"]["smooth_k0"]["mult"]["H_LL_sub_mean"])
    sh_d4 = b4["D4"]["remap"]["pasted"]["smooth_k0"]["mult"]
    sh_d5 = b4["D5"]["remap"]["pasted"]["smooth_k0"]["mult"]
    sh_z_d4 = abs(sh_d4["H_tt_minus_pred_mean"]) / max(sh_d4["H_tt_minus_pred_se"], 1e-18)
    sh_z_d5 = abs(sh_d5["H_tt_minus_pred_mean"]) / max(sh_d5["H_tt_minus_pred_se"], 1e-18)
    long_z_ok = all(
        abs(b4[d]["remap"]["pasted"]["smooth_k0"]["mult"][f"{ch}_mean"])
        / max(b4[d]["remap"]["pasted"]["smooth_k0"]["mult"][f"{ch}_se"], 1e-18)
        < 2.5
        for d in ("D4", "D5")
        for ch in ("H_LL_sub", "H_pL_sub", "H_sL_sub", "H_TL_sub")
    )
    c_gauge = bool(
        ll_rem_d4 < 0.05 * max(ll_raw_d4, 1e-12)
        and ll_rem_d5 < 0.05 * max(ll_raw_d5, 1e-12)
        and long_z_ok
        and sh_z_d4 < 2.5
        and sh_z_d5 < 2.5
    )

    # Check 6: Source derivatives, exact Probe 53 G5b reproduction, singular-denominator handling, & Laue/Derrick theorem
    rb111 = b5["rigid_box_3d_massless_photon"]["mode_111"]["canonical_fixed_Q"]
    rb211 = b5["rigid_box_3d_massless_photon"]["mode_211"]["canonical_fixed_Q"]
    bag_eq = b5["equilibrium_3d_mit_bag_light_in_box"]["combined_equilibrium"]
    sh_eq = b5["equilibrium_3d_elastic_shell_light_in_box"]["combined_equilibrium"]
    sh_wall = b5["equilibrium_3d_elastic_shell_light_in_box"]["wall_only"]
    qb = b5["continuous_3d_qball_soliton"]
    qb_ref = qb["radial_refinement_N5000_R30"]
    g5b_repro_max = max(v["reproduction_abs_err"] for v in b5["p53_g5b_exact_initial_packets"].values())
    c_source = bool(
        abs(rb111["j_over_rho"] + 1.0) < 1e-8
        and _is_num(rb111["gamma_4d_EH"]) and abs(rb111["gamma_4d_EH"] - 0.5) < 1e-8
        and abs(rb211["j_over_rho"] + 1.0) < 1e-8
        and _is_num(rb211["gamma_4d_EH"]) and abs(rb211["gamma_4d_EH"] - 0.5) < 1e-8
        and abs(bag_eq["j_over_rho"]) < 1e-9
        and _is_num(bag_eq["gamma_4d_EH"]) and abs(bag_eq["gamma_4d_EH"] - 1.0) < 1e-9
        and abs(sh_eq["j_over_rho"]) < 1e-9
        and _is_num(sh_eq["gamma_4d_EH"]) and abs(sh_eq["gamma_4d_EH"] - 1.0) < 1e-9
        and sh_wall["gamma_5d_EH"] is None and sh_wall["gamma_5d_status"] == "singular_denominator"
        and qb["derrick_virial_rel_err"] < 1e-8
        and qb_ref["derrick_virial_rel_err"] < 1e-8
        and abs(qb["equilibrium"]["j_over_rho"]) < 1e-8
        and _is_num(qb["equilibrium"]["gamma_4d_EH"]) and abs(qb["equilibrium"]["gamma_4d_EH"] - 1.0) < 1e-8
        and abs(qb["must_fail_squeezed_1p25"]["j_over_rho"]) > 1.0
        and g5b_repro_max < 1e-11
    )

    checks = {
        "G1_sympy_proofs_and_upstream_pins": c_sym,
        "G2_wilson_identity_and_p50_reproduction": c_wilson_id,
        "G3_rank1_vs_two_param_vp_and_eps_convergence": c_rank1_diag,
        "G4_flat_torus_trace_sweep_and_rgg_relabel_null": bool(c_torus and c_relabel_null),
        "G5_metric_gauge_completion_d4_d5": c_gauge,
        "G6_source_derivatives_p53_g5b_and_laue_derrick": c_source,
    }
    return {
        "checks": checks,
        "passed_count": sum(1 for v in checks.values() if v),
        "total_count": len(checks),
        "run_valid": all(checks.values()),
        "key_diagnostics": {
            "wilson_identity_max_abs_err": float(id_max),
            "p50_trlog_q1_q2_abs_errs": [float(tr_q1_err), float(tr_q2_err)],
            "vp_ripple_max_abs_diff": float(vp_max_err),
            "measured_denom_alg_res_max": float(alg_res_max),
            "rank1_rejection_z_d4_d5_smooth_k0": [
                float(b2["D4"]["delta_H_raw_minus_remap_q1_pasted"]["smooth_k0"]["mult"]["rank1_res_ps_z"]),
                float(b2["D5"]["delta_H_raw_minus_remap_q1_pasted"]["smooth_k0"]["mult"]["rank1_res_ps_z"]),
            ],
            "eps_step_8seed_vpq_ratios_d4_d5": [
                b2["D4"]["eps_step_convergence"]["smooth_k0"]["mult"]["vpq_mean_ratio_small_over_big"],
                b2["D5"]["eps_step_convergence"]["smooth_k0"]["mult"]["vpq_mean_ratio_small_over_big"],
            ],
            "rgg_relabel_null_max_abs": float(relabel_max),
            "d4_d5_H_LL_remap_vs_raw_smooth_k0": [[ll_rem_d4, ll_raw_d4], [ll_rem_d5, ll_raw_d5]],
            "d4_d5_shear_z_vs_EH_pred_smooth_k0": [float(sh_z_d4), float(sh_z_d5)],
            "p53_g5b_stress_ratio_repro_max_err": float(g5b_repro_max),
            "qball_derrick_virial_rel_errs_2500_5000": [qb["derrick_virial_rel_err"], qb_ref["derrick_virial_rel_err"]],
            "qball_eq_gamma_4d": qb["equilibrium"]["gamma_4d_EH"],
            "qball_squeezed_gamma_4d": qb["must_fail_squeezed_1p25"]["gamma_4d_EH"],
        },
    }


def _is_num_list(obj: Any, expected_len: int | None = None) -> bool:
    if type(obj) is not list:
        return False
    if expected_len is not None and len(obj) != expected_len:
        return False
    return all(_is_num(x) for x in obj)


def _is_num_matrix(obj: Any, n_rows: int, n_cols: int) -> bool:
    if type(obj) is not list or len(obj) != n_rows:
        return False
    return all(_is_num_list(row, n_cols) for row in obj)


def _validate_deriv_rec(rec: Any, label: str, errs: list[str]) -> None:
    req = {"E0", "rho", "j", "j_over_rho", "active_mass_ratio_4d", "gamma_4d_EH", "gamma_4d_status", "gamma_5d_EH", "gamma_5d_status"}
    if type(rec) is not dict or set(rec.keys()) != req:
        errs.append(f"{label}: schema mismatch")
        return
    for k in ("E0", "rho", "j", "j_over_rho", "active_mass_ratio_4d"):
        if not _is_num(rec[k]):
            errs.append(f"{label}.{k}: not a finite number")
            return
    if not _floats_match(rec["j_over_rho"], float(rec["j"]) / float(rec["rho"]), 1e-8, 1e-12):
        errs.append(f"{label}: j_over_rho != j/rho")
    if not _floats_match(rec["active_mass_ratio_4d"], 1.0 - float(rec["j_over_rho"]), 1e-8, 1e-12):
        errs.append(f"{label}: active_mass_ratio_4d mismatch")
    for dk, sk, offset in [("gamma_4d_EH", "gamma_4d_status", 1.0), ("gamma_5d_EH", "gamma_5d_status", 2.0)]:
        st = rec[sk]
        gv = rec[dk]
        den = offset - float(rec["j_over_rho"])
        if st == "singular_denominator":
            if gv is not None or abs(den) >= 1e-6:
                errs.append(f"{label}.{dk}: invalid singular_denominator state")
        elif st == "finite":
            if not _is_num(gv) or not _floats_match(gv, 1.0 / den, 1e-7, 1e-10):
                errs.append(f"{label}.{dk}: finite gamma mismatch")
        else:
            errs.append(f"{label}.{sk}: invalid status {st!r}")


def validate_probe55_payload(payload: dict[str, Any], check_local_files: bool = True) -> tuple[bool, list[str]]:
    """
    Strict defensive validator for Probe 55 JSON archives.
    Never raises uncaught KeyError/TypeError on malformed payloads; returns (structural_ok, errors).
    When check_local_files=True (default for production and --validate-only), independently
    verifies local script_sha256 and every pinned upstream file/payload SHA-256 on disk.
    """
    errs: list[str] = []
    if type(payload) is not dict or not _check_depth_and_types(payload):
        return False, ["payload not a valid finite JSON dict"]
    req_top = {
        "probe_id", "provenance", "n_workers_used", "runtime_s",
        "payload_sha256", "envelope_digest", "run_valid", "modules",
    }
    if set(payload.keys()) != req_top:
        return False, [f"top-level key mismatch: {sorted(payload.keys())}"]
    if payload["probe_id"] != PROBE_ID:
        errs.append("probe_id mismatch")
    if type(payload["run_valid"]) is not bool:
        errs.append("run_valid is not bool")
    if not _is_int(payload["n_workers_used"]) or not (1 <= payload["n_workers_used"] <= _MAX_WORKERS):
        errs.append("invalid n_workers_used")
    if not _is_nonneg_num(payload["runtime_s"]) or float(payload["runtime_s"]) > _MAX_RUNTIME_S:
        errs.append("invalid runtime_s")

    prov = payload["provenance"]
    req_prov = {"script_path", "script_sha256", "python", "numpy", "scipy", "sympy", "warnoptions", "upstream_pins"}
    req_up = {
        "probe50_py_sha256", "probe50_json_sha256", "probe50_payload_sha256", "probe50_run_valid",
        "probe53_py_sha256", "probe53_json_sha256", "probe53_payload_sha256", "probe53_run_valid",
        "verified",
    }
    if type(prov) is not dict or set(prov.keys()) != req_prov:
        return False, errs + ["invalid provenance schema"]
    if type(prov["script_path"]) is not str or prov["script_path"] != str(SCRIPT_PATH.relative_to(REPO_ROOT)):
        errs.append("provenance.script_path mismatch")
    if type(prov["script_sha256"]) is not str or not _HEX64_RE.fullmatch(prov["script_sha256"]):
        errs.append("invalid provenance.script_sha256")
    elif check_local_files:
        local_sha = _file_sha256(SCRIPT_PATH)
        if prov["script_sha256"] != local_sha:
            errs.append(f"provenance.script_sha256 does not match local script ({local_sha})")
    if not _check_warnoptions_strict(prov["warnoptions"]):
        errs.append("warnoptions does not enforce -W error")
    for vk in ("python", "numpy", "scipy", "sympy"):
        if not _check_version_str(prov[vk]):
            errs.append(f"invalid version string provenance.{vk}")
    up = prov["upstream_pins"]
    if type(up) is not dict or set(up.keys()) != req_up:
        errs.append("upstream_pins schema mismatch")
    else:
        for hk in (
            "probe50_py_sha256", "probe50_json_sha256", "probe50_payload_sha256",
            "probe53_py_sha256", "probe53_json_sha256", "probe53_payload_sha256",
        ):
            if type(up[hk]) is not str or not _HEX64_RE.fullmatch(up[hk]):
                errs.append(f"invalid upstream_pins.{hk}")
        if type(up["probe50_run_valid"]) is not bool or type(up["probe53_run_valid"]) is not bool or type(up["verified"]) is not bool:
            errs.append("upstream_pins boolean fields invalid")
        if up["verified"] is not True:
            errs.append("upstream_pins not verified")
        if check_local_files:
            live_up = _check_upstream_pins()
            if up != live_up:
                errs.append("upstream_pins do not match verified local upstream files")

    mods = payload["modules"]
    if type(mods) is not dict or set(mods.keys()) != {"P55A", "P55B", "P55C"}:
        return False, errs + ["modules key mismatch"]

    # Strict validation of P55A (including runtime_s excluded from payload_sha256!)
    p55a = mods["P55A"]
    req_a = {"all_passed", "passed_count", "total_count", "proofs", "runtime_s"}
    req_proofs = {
        "T1_wilson_mass_placement_and_continuum_zkin",
        "T2_rank1_and_two_param_density_shift",
        "T3_flat_coord_change_and_degree_norm_potential",
        "T4_full_diagonal_eh_shear_and_counterterm",
        "T5_source_derivatives_and_laue_derrick_balance",
    }
    if type(p55a) is not dict or set(p55a.keys()) != req_a:
        errs.append("P55A schema mismatch")
    else:
        if not _is_nonneg_num(p55a["runtime_s"]) or float(p55a["runtime_s"]) > _MAX_RUNTIME_S:
            errs.append("invalid P55A.runtime_s")
        if type(p55a["all_passed"]) is not bool or not _is_int(p55a["passed_count"]) or not _is_int(p55a["total_count"]):
            errs.append("invalid P55A summary types")
        elif type(p55a["proofs"]) is not dict or set(p55a["proofs"].keys()) != req_proofs:
            errs.append("P55A.proofs key mismatch")
        else:
            p_flags = []
            for pk in sorted(req_proofs):
                pr = p55a["proofs"][pk]
                if type(pr) is not dict or type(pr.get("passed")) is not bool:
                    errs.append(f"P55A.proofs.{pk}.passed invalid")
                else:
                    p_flags.append(pr["passed"])
            if len(p_flags) == 5:
                if p55a["total_count"] != 5 or p55a["passed_count"] != sum(1 for x in p_flags if x):
                    errs.append("P55A passed_count/total_count mismatch")
                if p55a["all_passed"] is not all(p_flags):
                    errs.append("P55A all_passed mismatch")

    # Strict validation of P55B top-level & runtime_s
    p55b = mods["P55B"]
    req_b = {
        "P55B_1_wilson_and_mass_shift",
        "P55B_2_rank1_and_volweight",
        "P55B_3_flat_coord_and_squishy",
        "P55B_4_gauge_completion",
        "P55B_5_source_derivatives",
        "runtime_s",
    }
    if type(p55b) is not dict or set(p55b.keys()) != req_b:
        return False, errs + ["P55B key mismatch"]
    if not _is_nonneg_num(p55b["runtime_s"]) or float(p55b["runtime_s"]) > _MAX_RUNTIME_S:
        errs.append("invalid P55B.runtime_s")

    # Cryptographic digest checks
    recomp_sha = _compute_payload_sha256(mods)
    if payload["payload_sha256"] != recomp_sha:
        errs.append("payload_sha256 mismatch")
    recomp_env = _compute_envelope_digest(payload["probe_id"], prov, int(payload["n_workers_used"]) if _is_int(payload["n_workers_used"]) else -1, recomp_sha)
    if payload["envelope_digest"] != recomp_env:
        errs.append("envelope_digest mismatch")

    # Validate P55B.1
    b1 = p55b["P55B_1_wilson_and_mass_shift"]
    if type(b1) is not dict or set(b1.keys()) != {"curved_operator_identities", "probe50_6seed_d5_benchmark", "equal_mass_refinement_ladder"}:
        errs.append("P55B.1 key mismatch")
    else:
        cid = b1["curved_operator_identities"]
        if type(cid) is not dict or set(cid.keys()) != {"D4_curved_s0", "D5_curved_s0"}:
            errs.append("P55B.1 curved_operator_identities key mismatch")
        else:
            for k in ("D4_curved_s0", "D5_curved_s0"):
                if type(cid[k]) is not dict or not _is_nonneg_num(cid[k].get("identity_max_abs_err")):
                    errs.append(f"P55B.1 {k} invalid")
        pb = b1["probe50_6seed_d5_benchmark"]
        if type(pb) is not dict or pb.get("n_seeds") != 6 or not _is_nonneg_num(pb.get("identity_max_abs_err")):
            errs.append("P55B.1 probe50_6seed_d5_benchmark header invalid")
        else:
            up_t = pb.get("upstream_p50_trlog_targets")
            if type(up_t) is not dict or not _is_num(up_t.get("q1_mean")) or not _is_num(up_t.get("q2_mean")):
                errs.append("P55B.1 upstream_p50_trlog_targets invalid")
            ttr = pb.get("tt_responses")
            if type(ttr) is not dict or set(ttr.keys()) != {"trlog", "smooth_k0"}:
                errs.append("P55B.1 tt_responses key mismatch")
            else:
                for rn in ("trlog", "smooth_k0"):
                    if type(ttr[rn]) is not dict or set(ttr[rn].keys()) != {"q1", "q2"}:
                        errs.append(f"P55B.1 tt_responses.{rn} invalid")
                        continue
                    for qn in ("q1", "q2"):
                        rr = ttr[rn][qn]
                        if type(rr) is not dict:
                            errs.append(f"P55B.1 p50 {rn} {qn} not dict")
                            continue
                        for wn in ("q50", "pasted", "zkin"):
                            sds = rr.get(f"{wn}_seeds")
                            if not _is_num_list(sds, 6):
                                errs.append(f"P55B.1 p50 {rn} {qn} {wn}_seeds invalid")
                            else:
                                m_re, se_re = _mean_se(sds)
                                if not _floats_match(rr.get(f"{wn}_mean"), m_re) or not _floats_match(rr.get(f"{wn}_se"), se_re):
                                    errs.append(f"P55B.1 p50 {rn} {qn} {wn} mean/se mismatch")
            eqm = pb.get("equal_mass_shift_0p700_to_0p735_smooth_k0")
            if type(eqm) is not dict or set(eqm.keys()) != {"q50", "pasted", "zkin"}:
                errs.append("P55B.1 equal_mass_shift invalid")
            else:
                for wn in ("q50", "pasted", "zkin"):
                    sds = eqm[wn].get("seeds") if type(eqm[wn]) is dict else None
                    if not _is_num_list(sds, 6):
                        errs.append(f"P55B.1 eqm {wn} seeds invalid")
                    else:
                        m_re, se_re = _mean_se(sds)
                        if not _floats_match(eqm[wn].get("mean"), m_re) or not _floats_match(eqm[wn].get("se"), se_re):
                            errs.append(f"P55B.1 eqm {wn} mean/se mismatch")
        msl = b1["equal_mass_refinement_ladder"]
        exp_ms = {
            "D4_N160": N_SEEDS_REFINE, "D4_N240": N_SEEDS_REFINE, "D4_N320": N_SEEDS_REFINE,
            "D4_crystal_81": 1, "D4_crystal_625": 1,
            "D5_N160": N_SEEDS_REFINE, "D5_N240": N_SEEDS_REFINE, "D5_N320": N_SEEDS_REFINE,
        }
        if type(msl) is not dict or set(msl.keys()) != set(exp_ms.keys()):
            errs.append("P55B.1 equal_mass_refinement_ladder keys mismatch")
        else:
            for lbl, nexp in exp_ms.items():
                rec = msl[lbl]
                if type(rec) is not dict or rec.get("n_seeds") != nexp:
                    errs.append(f"P55B.1 ladder {lbl} n_seeds invalid")
                    continue
                for wn in ("q50", "pasted", "zkin"):
                    for rn in ("trlog", "smooth_k0"):
                        sub = rec.get(wn, {}).get(rn) if type(rec.get(wn)) is dict else None
                        if type(sub) is not dict:
                            errs.append(f"P55B.1 ladder {lbl} {wn} {rn} missing")
                            continue
                        for fk in ("shift_plus_dm", "dG_dm", "d2G_dm2"):
                            sds = sub.get(f"{fk}_seeds")
                            if not _is_num_list(sds, nexp):
                                errs.append(f"P55B.1 ladder {lbl} {wn} {rn} {fk}_seeds invalid")
                            else:
                                m_re, se_re = _mean_se(sds)
                                if not _floats_match(sub.get(f"{fk}_mean"), m_re) or not _floats_match(sub.get(f"{fk}_se"), se_re):
                                    errs.append(f"P55B.1 ladder {lbl} {wn} {rn} {fk} mean/se mismatch")

    # Validate P55B.2
    b2 = p55b["P55B_2_rank1_and_volweight"]
    if type(b2) is not dict or set(b2.keys()) != {"D4", "D5"}:
        errs.append("P55B.2 key mismatch")
    else:
        for dtag, dv in [("D4", 3), ("D5", 4)]:
            db = b2[dtag]
            req_d2 = {
                "d", "q1", "q2", "q1_remap", "q1_raw", "q1_volw", "q2_remap", "q2_raw", "q2_volw",
                "delta_H_raw_minus_remap_q1_pasted", "delta_H_raw_minus_remap_q1_q50",
                "delta_H_volw_minus_remap_q1_pasted", "delta_H_volw_minus_remap_q1_q50",
                "delta_H_raw_minus_remap_q2_pasted", "delta_H_volw_minus_remap_q2_pasted",
                "eps_step_convergence",
            }
            if type(db) is not dict or set(db.keys()) != req_d2 or db.get("d") != dv:
                errs.append(f"P55B.2 {dtag} schema mismatch")
                continue
            # Check seed arrays across all 6 Hessian blocks
            blocks_ok = True
            for pk, mds, has_vp in [
                ("q1_remap", ("pasted", "q50", "zkin"), True),
                ("q1_raw", ("pasted", "q50", "zkin"), True),
                ("q1_volw", ("pasted", "q50", "zkin"), True),
                ("q2_remap", ("pasted",), False),
                ("q2_raw", ("pasted",), False),
                ("q2_volw", ("pasted",), False),
            ]:
                blk = db[pk]
                if type(blk) is not dict or blk.get("n_seeds") != N_SEEDS_MAIN:
                    errs.append(f"P55B.2 {dtag}.{pk} n_seeds invalid")
                    blocks_ok = False
                    continue
                for wm in mds:
                    for rn in ("trlog", "smooth_k0"):
                        for sn in ("sc", "dirac", "mult"):
                            ent = blk.get(wm, {}).get(rn, {}).get(sn) if type(blk.get(wm)) is dict and type(blk.get(wm, {}).get(rn)) is dict else None
                            if type(ent) is not dict:
                                errs.append(f"P55B.2 {dtag}.{pk}.{wm}.{rn}.{sn} missing")
                                blocks_ok = False
                                continue
                            if not _is_num_matrix(ent.get("H0_seeds"), N_SEEDS_MAIN, 3) or not _is_num_matrix(ent.get("Hq_seeds"), N_SEEDS_MAIN, 3):
                                errs.append(f"P55B.2 {dtag}.{pk}.{wm}.{rn}.{sn} seed matrices invalid")
                                blocks_ok = False
                                continue
                            if has_vp:
                                vps = ent.get("H_vp_sub_seeds")
                                if not _is_num_list(vps, N_SEEDS_MAIN):
                                    errs.append(f"P55B.2 {dtag}.{pk}.{wm}.{rn}.{sn} H_vp_sub_seeds invalid")
                                    blocks_ok = False
                                else:
                                    vm, vse = _mean_se(vps)
                                    if not _floats_match(ent.get("H_vp_sub_mean"), vm) or not _floats_match(ent.get("H_vp_sub_se"), vse):
                                        errs.append(f"P55B.2 {dtag}.{pk}.{wm}.{rn}.{sn} H_vp mean/se mismatch")
            if blocks_ok:
                for dkey, lk, rk, wm in [
                    ("delta_H_raw_minus_remap_q1_pasted", "q1_raw", "q1_remap", "pasted"),
                    ("delta_H_raw_minus_remap_q1_q50", "q1_raw", "q1_remap", "q50"),
                    ("delta_H_volw_minus_remap_q1_pasted", "q1_volw", "q1_remap", "pasted"),
                    ("delta_H_volw_minus_remap_q1_q50", "q1_volw", "q1_remap", "q50"),
                    ("delta_H_raw_minus_remap_q2_pasted", "q2_raw", "q2_remap", "pasted"),
                    ("delta_H_volw_minus_remap_q2_pasted", "q2_volw", "q2_remap", "pasted"),
                ]:
                    re_dH = _analyze_delta_h_pair(db[lk], db[rk], dv, wm)
                    for rn in ("trlog", "smooth_k0"):
                        for sn in ("sc", "dirac", "mult"):
                            s_rec = db[dkey].get(rn, {}).get(sn) if type(db[dkey]) is dict and type(db[dkey].get(rn)) is dict else None
                            r_rec = re_dH[rn][sn]
                            if type(s_rec) is not dict:
                                errs.append(f"P55B.2 {dtag}.{dkey}.{rn}.{sn} missing")
                                continue
                            for idx in range(3):
                                if not _is_num_list(s_rec.get("dH_mean"), 3) or not _floats_match(s_rec["dH_mean"][idx], r_rec["dH_mean"][idx]):
                                    errs.append(f"P55B.2 {dtag}.{dkey}.{rn}.{sn} dH_mean[{idx}] mismatch")
                            for fk in (
                                "rank1_res_ps_mean", "rank1_res_ps_se", "vp_quad_from_dH_mean",
                                "delta_gamma_obs", "delta_gamma_rank1_model", "delta_gamma_two_param_model",
                                "measured_denom_decomp_alg_res",
                            ):
                                rv = r_rec[fk]
                                if rv is None:
                                    if s_rec.get(fk) is not None:
                                        errs.append(f"P55B.2 {dtag}.{dkey}.{rn}.{sn}.{fk} expected None")
                                elif not _floats_match(s_rec.get(fk), rv, 1e-8, 1e-12):
                                    errs.append(f"P55B.2 {dtag}.{dkey}.{rn}.{sn}.{fk} mismatch")
                            if r_rec["direct_vp_ripple_max_abs"] is not None:
                                if not _floats_match(s_rec.get("direct_vp_ripple_max_abs"), r_rec["direct_vp_ripple_max_abs"], 1e-8, 1e-12):
                                    errs.append(f"P55B.2 {dtag}.{dkey}.{rn}.{sn} direct_vp_ripple_max_abs mismatch")
                # Re-verify ALL-8-SEED eps_step_convergence
                ec = db["eps_step_convergence"]
                if type(ec) is not dict or ec.get("n_seeds") != N_SEEDS_MAIN:
                    errs.append(f"P55B.2 {dtag}.eps_step_convergence n_seeds invalid")
                else:
                    for rn in ("trlog", "smooth_k0"):
                        for sn in ("sc", "dirac", "mult"):
                            er = ec.get(rn, {}).get(sn) if type(ec.get(rn)) is dict else None
                            if type(er) is not dict or not _is_num_matrix(er.get("dH_small_seeds"), N_SEEDS_MAIN, 3):
                                errs.append(f"P55B.2 {dtag}.eps_step_convergence.{rn}.{sn} invalid")
                                continue
                            dH_sm = np.array(er["dH_small_seeds"], dtype=np.float64)
                            H_rem_big = np.array(db["q1_remap"]["pasted"][rn][sn]["Hq_seeds"], dtype=np.float64)
                            H_raw_big = np.array(db["q1_raw"]["pasted"][rn][sn]["Hq_seeds"], dtype=np.float64)
                            dH_big = H_raw_big - H_rem_big
                            b_sm_m, b_sm_se = _mean_se(dH_sm[:, 1] - dv * dH_sm[:, 0])
                            v_sm_m, _ = _mean_se((dv * dv) * dH_sm[:, 0] - 2.0 * dv * dH_sm[:, 1] + dH_sm[:, 2])
                            b_bg_m, _ = _mean_se(dH_big[:, 1] - dv * dH_big[:, 0])
                            v_bg_m, _ = _mean_se((dv * dv) * dH_big[:, 0] - 2.0 * dv * dH_big[:, 1] + dH_big[:, 2])
                            if not _floats_match(er.get("beta_small_mean"), b_sm_m) or not _floats_match(er.get("beta_small_se"), b_sm_se):
                                errs.append(f"P55B.2 {dtag}.eps_step.{rn}.{sn} beta_small mismatch")
                            if not _floats_match(er.get("vpq_small_mean"), v_sm_m):
                                errs.append(f"P55B.2 {dtag}.eps_step.{rn}.{sn} vpq_small mismatch")
                            if abs(v_bg_m) > 1e-18 and not _floats_match(er.get("vpq_mean_ratio_small_over_big"), v_sm_m / v_bg_m, 1e-8, 1e-12):
                                errs.append(f"P55B.2 {dtag}.eps_step.{rn}.{sn} vpq_ratio mismatch")
                            if abs(b_bg_m) > 1e-18 and not _floats_match(er.get("beta_mean_ratio_small_over_big"), b_sm_m / b_bg_m, 1e-8, 1e-12):
                                errs.append(f"P55B.2 {dtag}.eps_step.{rn}.{sn} beta_ratio mismatch")

    # Validate P55B.3
    b3_full = p55b["P55B_3_flat_coord_and_squishy"]
    req_b3 = {"separable_torus_benchmark", "dense_vs_sparse_full_trace_sweep", "disordered_rgg_flat_coord", "squishy_compression_q2_scaling"}
    if type(b3_full) is not dict or set(b3_full.keys()) != req_b3:
        errs.append("P55B.3 key mismatch")
    else:
        if type(b3_full["separable_torus_benchmark"]) is not list or len(b3_full["separable_torus_benchmark"]) != 4:
            errs.append("P55B.3 separable_torus_benchmark length != 4")
        if type(b3_full["dense_vs_sparse_full_trace_sweep"]) is not list or len(b3_full["dense_vs_sparse_full_trace_sweep"]) != 4:
            errs.append("P55B.3 dense_vs_sparse_full_trace_sweep length != 4")
        b3 = b3_full["disordered_rgg_flat_coord"]
        if type(b3) is not dict or set(b3.keys()) != {"D4_q1", "D4_q2", "D5_q1", "D5_q2"}:
            errs.append("P55B.3 disordered_rgg_flat_coord keys mismatch")
        else:
            for k in ("D4_q1", "D4_q2", "D5_q1", "D5_q2"):
                if type(b3[k]) is not dict or b3[k].get("n_seeds") != N_SEEDS_MAIN or not _is_num(b3[k].get("q")):
                    errs.append(f"P55B.3 {k} header invalid")
                    continue
                qv = float(b3[k]["q"])
                modes_k = ("pasted", "q50") if k.endswith("q1") else ("pasted",)
                for cn in ("relabel", "raw", "volw"):
                    for wm in modes_k:
                        for rn in ("trlog", "smooth_k0"):
                            for sn in ("sc", "dirac", "mult"):
                                rec = b3[k].get(cn, {}).get(wm, {}).get(rn, {}).get(sn) if type(b3[k].get(cn)) is dict and type(b3[k].get(cn, {}).get(wm)) is dict and type(b3[k].get(cn, {}).get(wm, {}).get(rn)) is dict else None
                                if type(rec) is not dict or not _is_num_list(rec.get("seeds"), N_SEEDS_MAIN):
                                    errs.append(f"P55B.3 {k}.{cn}.{wm}.{rn}.{sn} seeds invalid")
                                    continue
                                m_re, se_re = _mean_se(rec["seeds"])
                                ma_re = float(np.max(np.abs(np.asarray(rec["seeds"], dtype=np.float64))))
                                if not _floats_match(rec.get("mean"), m_re) or not _floats_match(rec.get("se"), se_re) or not _floats_match(rec.get("max_abs"), ma_re):
                                    errs.append(f"P55B.3 {k}.{cn}.{wm}.{rn}.{sn} stats mismatch")
                                if not _floats_match(rec.get("per_q2_mean"), m_re / (qv * qv)):
                                    errs.append(f"P55B.3 {k}.{cn}.{wm}.{rn}.{sn} per_q2_mean mismatch")
            cs = b3_full["squishy_compression_q2_scaling"]
            if type(cs) is not dict or set(cs.keys()) != {"D4", "D5"}:
                errs.append("P55B.3 squishy_compression_q2_scaling keys mismatch")
            else:
                for dtag in ("D4", "D5"):
                    for rn in ("trlog", "smooth_k0"):
                        sc_r = cs[dtag].get(rn) if type(cs[dtag]) is dict else None
                        if type(sc_r) is not dict:
                            errs.append(f"P55B.3 scaling {dtag}.{rn} missing")
                            continue
                        for sn, rk in [("sc", "sc_q2_over_4q1"), ("dirac", "dirac_q2_over_4q1"), ("mult", "mult_q2_over_4q1")]:
                            c1 = b3[f"{dtag}_q1"]["raw"]["pasted"][rn][sn]["mean"]
                            c2 = b3[f"{dtag}_q2"]["raw"]["pasted"][rn][sn]["mean"]
                            if abs(c1) > 1e-18 and not _floats_match(sc_r.get(rk), c2 / (4.0 * c1), 1e-8, 1e-12):
                                errs.append(f"P55B.3 scaling {dtag}.{rn}.{rk} mismatch")

    # Validate P55B.4
    b4 = p55b["P55B_4_gauge_completion"]
    if type(b4) is not dict or set(b4.keys()) != {"D4", "D5", "D4_rotated_momentum_cubic"}:
        errs.append("P55B.4 key mismatch")
    else:
        for dtag, dv in [("D4", 3), ("D5", 4)]:
            if type(b4[dtag]) is not dict or set(b4[dtag].keys()) != {"remap", "volw", "raw"}:
                errs.append(f"P55B.4 {dtag} keys mismatch")
                continue
            for prep in ("remap", "volw", "raw"):
                if type(b4[dtag][prep]) is not dict or b4[dtag][prep].get("n_seeds") != N_SEEDS_MAIN:
                    errs.append(f"P55B.4 {dtag}.{prep} n_seeds invalid")
                    continue
                for wm in (("pasted", "q50") if prep != "raw" else ("pasted",)):
                    for rn in ("trlog", "smooth_k0"):
                        for sn in ("sc", "dirac", "mult"):
                            r = b4[dtag][prep].get(wm, {}).get(rn, {}).get(sn) if type(b4[dtag][prep].get(wm)) is dict and type(b4[dtag][prep].get(wm, {}).get(rn)) is dict else None
                            if type(r) is not dict:
                                errs.append(f"P55B.4 {dtag}.{prep}.{wm}.{rn}.{sn} missing")
                                continue
                            for ch in ("H_tt_sub", "H_LL_sub", "H_pL_sub", "H_sL_sub", "H_TL_sub"):
                                sds = r.get(f"{ch}_seeds")
                                if not _is_num_list(sds, N_SEEDS_MAIN):
                                    errs.append(f"P55B.4 {dtag}.{prep}.{wm}.{rn}.{sn}.{ch}_seeds invalid")
                                else:
                                    cm, cse = _mean_se(sds)
                                    if not _floats_match(r.get(f"{ch}_mean"), cm) or not _floats_match(r.get(f"{ch}_se"), cse):
                                        errs.append(f"P55B.4 {dtag}.{prep}.{wm}.{rn}.{sn}.{ch} mean/se mismatch")
                            if type(b2) is dict and dtag in b2 and type(b2[dtag].get(f"q1_{prep}")) is dict:
                                blk_pp = b2[dtag][f"q1_{prep}"][wm][rn][sn]
                                if _is_num_matrix(blk_pp.get("Hq_seeds"), N_SEEDS_MAIN, 3) and _is_num_matrix(blk_pp.get("H0_seeds"), N_SEEDS_MAIN, 3):
                                    hps_sub = (np.array(blk_pp["Hq_seeds"]) - 0.5 * np.array(blk_pp["H0_seeds"]))[:, 1]
                                    pred_re, pred_se = _mean_se(-2.0 * hps_sub / float(dv - 1))
                                    if not _floats_match(r.get("H_tt_EH_pred_mean"), pred_re) or not _floats_match(r.get("H_tt_EH_pred_se"), pred_se):
                                        errs.append(f"P55B.4 {dtag}.{prep}.{wm}.{rn}.{sn} H_tt_EH_pred mismatch")
        rc = b4["D4_rotated_momentum_cubic"]
        if type(rc) is not dict or rc.get("n_seeds") != N_SEEDS_ROT or not _is_num_list(rc.get("Ls"), 4):
            errs.append("P55B.4 D4_rotated_momentum_cubic header invalid")
        else:
            for rn in ("trlog", "smooth_k0"):
                rr = rc.get(rn)
                if type(rr) is not dict:
                    errs.append(f"P55B.4 cubic.{rn} missing")
                    continue
                if not (_is_num_matrix(rr.get("qz_H_sub_seeds"), N_SEEDS_ROT, 3) and _is_num_matrix(rr.get("qx1_H_sub_seeds"), N_SEEDS_ROT, 3)
                        and _is_num_list(rr.get("qz_H_tt_seeds"), N_SEEDS_ROT) and _is_num_list(rr.get("qx1_H_tt_seeds"), N_SEEDS_ROT)
                        and _is_num_list(rr.get("qz_H_LL_seeds"), N_SEEDS_ROT) and _is_num_list(rr.get("qx1_H_LL_seeds"), N_SEEDS_ROT)):
                    errs.append(f"P55B.4 cubic.{rn} seed arrays invalid")
                else:
                    qz_h = np.array(rr["qz_H_sub_seeds"], dtype=np.float64)
                    qx_h = np.array(rr["qx1_H_sub_seeds"], dtype=np.float64)
                    if not _floats_match(rr.get("qz_H_ps"), float(np.mean(qz_h[:, 1]))) or not _floats_match(rr.get("qx1_H_ps"), float(np.mean(qx_h[:, 1]))):
                        errs.append(f"P55B.4 cubic.{rn} H_ps mismatch")
                    if not _floats_match(rr.get("qz_H_tt"), float(np.mean(rr["qz_H_tt_seeds"]))) or not _floats_match(rr.get("qx1_H_tt"), float(np.mean(rr["qx1_H_tt_seeds"]))):
                        errs.append(f"P55B.4 cubic.{rn} H_tt mismatch")

    # Validate P55B.5
    b5 = p55b["P55B_5_source_derivatives"]
    req_b5 = {
        "standalone_gaussian_kg_packets", "p53_g5b_exact_initial_packets",
        "rigid_box_3d_massless_photon", "equilibrium_3d_mit_bag_light_in_box",
        "equilibrium_3d_elastic_shell_light_in_box", "continuous_3d_qball_soliton",
    }
    if type(b5) is not dict or set(b5.keys()) != req_b5:
        errs.append("P55B.5 key mismatch")
    else:
        kg = b5["standalone_gaussian_kg_packets"]
        if type(kg) is not dict or set(kg.keys()) != {"m_10", "m_3", "m_1"}:
            errs.append("P55B.5 standalone_gaussian_kg_packets keys mismatch")
        else:
            for mk in ("m_10", "m_3", "m_1"):
                if type(kg[mk]) is not dict:
                    errs.append(f"P55B.5 kg.{mk} invalid")
                    continue
                for sk in ("packet_1d_onshell", "packet_1d_rest_init", "packet_3d_isotropic_onshell"):
                    _validate_deriv_rec(kg[mk].get(sk), f"P55B.5.kg.{mk}.{sk}", errs)
        g5 = b5["p53_g5b_exact_initial_packets"]
        exp_g5 = {"Live2Body_Bloch_D4_EqualMass", "Live2Body_Bloch_D4_UnequalMass", "Live2Body_FiniteRGG_D4_Raw_EqualMass"}
        if type(g5) is not dict or set(g5.keys()) != exp_g5:
            errs.append("P55B.5 p53_g5b_exact_initial_packets keys mismatch")
        else:
            for cn in sorted(exp_g5):
                rec = g5[cn]
                if type(rec) is not dict or not (_is_num(rec.get("reproduced_p53_init_stress_ratio")) and _is_num(rec.get("upstream_p53_init_stress_ratio")) and _is_nonneg_num(rec.get("reproduction_abs_err"))):
                    errs.append(f"P55B.5 g5b.{cn} invalid")
                else:
                    if not _floats_match(rec["reproduction_abs_err"], abs(float(rec["reproduced_p53_init_stress_ratio"]) - float(rec["upstream_p53_init_stress_ratio"])), 1e-8, 1e-14):
                        errs.append(f"P55B.5 g5b.{cn} reproduction_abs_err mismatch")
                    _validate_deriv_rec(rec.get("uniform_metric_derivs_1d_synced"), f"P55B.5.g5b.{cn}", errs)
        rb = b5["rigid_box_3d_massless_photon"]
        if type(rb) is not dict or set(rb.keys()) != {"mode_111", "mode_211"}:
            errs.append("P55B.5 rigid_box keys mismatch")
        else:
            for ml in ("mode_111", "mode_211"):
                if type(rb[ml]) is not dict:
                    errs.append(f"P55B.5 rigid.{ml} invalid")
                else:
                    _validate_deriv_rec(rb[ml].get("canonical_fixed_Q"), f"P55B.5.rigid.{ml}.canon", errs)
                    _validate_deriv_rec(rb[ml].get("adiabatic_eigenmode"), f"P55B.5.rigid.{ml}.adiab", errs)
        for bk in ("equilibrium_3d_mit_bag_light_in_box", "equilibrium_3d_elastic_shell_light_in_box"):
            br = b5[bk]
            if type(br) is not dict or not _is_num(br.get("R0_eq")) or float(br["R0_eq"]) <= 0.0:
                errs.append(f"P55B.5 {bk} invalid")
            else:
                for sk in ("light_only", "wall_only", "combined_equilibrium"):
                    _validate_deriv_rec(br.get(sk), f"P55B.5.{bk}.{sk}", errs)
        qb = b5["continuous_3d_qball_soliton"]
        if type(qb) is not dict:
            errs.append("P55B.5 qball not dict")
        else:
            for lbl_q, qrec in [("base", qb), ("refined", qb.get("radial_refinement_N5000_R30"))]:
                if type(qrec) is not dict:
                    errs.append(f"P55B.5 qball.{lbl_q} missing")
                    continue
                for fk in ("K_kin", "G_grad", "Q_charge", "u0_star"):
                    if not _is_num(qrec.get(fk)) or float(qrec[fk]) <= 0.0:
                        errs.append(f"P55B.5 qball.{lbl_q}.{fk} must be positive number")
                if not _is_num(qrec.get("V_pot")) or not _is_nonneg_num(qrec.get("derrick_virial_rel_err")):
                    errs.append(f"P55B.5 qball.{lbl_q} V_pot/virial invalid")
                elif all(_is_num(qrec.get(fk)) for fk in ("K_kin", "G_grad", "V_pot")):
                    Kq, Gq, Vq = float(qrec["K_kin"]), float(qrec["G_grad"]), float(qrec["V_pot"])
                    if not _floats_match(qrec.get("j_kin_plus_grad"), -3.0 * Kq + Gq, 1e-8, 1e-11):
                        errs.append(f"P55B.5 qball.{lbl_q} j_kin_plus_grad mismatch")
                    if not _floats_match(qrec.get("j_pot"), 3.0 * Vq, 1e-8, 1e-11):
                        errs.append(f"P55B.5 qball.{lbl_q} j_pot mismatch")
                    if not _floats_match(qrec.get("derrick_virial_rel_err"), abs(-3.0 * Kq + Gq + 3.0 * Vq) / (Kq + Gq + Vq), 1e-8, 1e-12):
                        errs.append(f"P55B.5 qball.{lbl_q} derrick_virial_rel_err mismatch")
                _validate_deriv_rec(qrec.get("equilibrium"), f"P55B.5.qball.{lbl_q}.eq", errs)
            _validate_deriv_rec(qb.get("must_fail_squeezed_1p25"), "P55B.5.qball.squeezed", errs)
            if all(_is_num(qb.get(fk)) for fk in ("K_kin", "G_grad", "V_pot")) and type(qb.get("must_fail_squeezed_1p25")) is dict and _is_num(qb["must_fail_squeezed_1p25"].get("j_over_rho")):
                lam_s = 1.25
                Ks, Gs, Vs = (lam_s**3) * float(qb["K_kin"]), (lam_s**-1) * float(qb["G_grad"]), (lam_s**-3) * float(qb["V_pot"])
                j_over_r_sq = (-3.0 * Ks + Gs + 3.0 * Vs) / (Ks + Gs + Vs)
                if not _floats_match(qb["must_fail_squeezed_1p25"]["j_over_rho"], j_over_r_sq, 1e-7, 1e-10):
                    errs.append("P55B.5 qball squeezed j_over_rho inconsistent with (K_kin, G_grad, V_pot)")

    # Recompute P55C verdicts independently ONLY if structural prerequisites passed without schema errors
    p55c = mods["P55C"]
    if type(p55c) is not dict or set(p55c.keys()) != {"checks", "passed_count", "total_count", "run_valid", "key_diagnostics"}:
        errs.append("P55C schema mismatch")
    elif len(errs) == 0:
        p55c_re = derive_p55c_verdicts(mods["P55A"], mods["P55B"], prov["upstream_pins"])
        if p55c["checks"] != p55c_re["checks"] or p55c["passed_count"] != p55c_re["passed_count"] or p55c["total_count"] != p55c_re["total_count"] or p55c["run_valid"] is not p55c_re["run_valid"]:
            errs.append("P55C derived checks mismatch")
        if payload["run_valid"] is not p55c_re["run_valid"]:
            errs.append("top-level run_valid mismatch")

    return len(errs) == 0, errs


# ==============================================================================
# FORMATTING & MAIN DRIVER
# ==============================================================================


def _fmt_summary(payload: dict[str, Any]) -> str:
    lines: list[str] = []
    p55a = payload["modules"]["P55A"]
    p55b = payload["modules"]["P55B"]
    p55c = payload["modules"]["P55C"]
    b1 = p55b["P55B_1_wilson_and_mass_shift"]
    b2 = p55b["P55B_2_rank1_and_volweight"]
    b3 = p55b["P55B_3_flat_coord_and_squishy"]
    b4 = p55b["P55B_4_gauge_completion"]
    b5 = p55b["P55B_5_source_derivatives"]

    lines.append("=" * 88)
    lines.append(f"PROBE 55 ({PROBE_ID}): GRAPH DENSITY, WILSON, SQUISHY COMPRESSION & SOURCE HARDENING")
    lines.append("=" * 88)
    lines.append(f"Run Valid        : {payload['run_valid']} ({p55c['passed_count']}/{p55c['total_count']} checks)")
    lines.append(f"Workers Used     : {payload['n_workers_used']}")
    lines.append(f"Payload SHA-256  : {payload['payload_sha256']}")
    lines.append(f"Upstream Pins OK : {payload['provenance']['upstream_pins']['verified']}")
    lines.append("")

    lines.append("[P55A] SymPy Proofs (T1-T5): " + f"{p55a['passed_count']}/{p55a['total_count']} passed")
    for k in (
        "T1_wilson_mass_placement_and_continuum_zkin",
        "T2_rank1_and_two_param_density_shift",
        "T3_flat_coord_change_and_degree_norm_potential",
        "T4_full_diagonal_eh_shear_and_counterterm",
        "T5_source_derivatives_and_laue_derrick_balance",
    ):
        lines.append(f"  - {k}: passed={p55a['proofs'][k]['passed']}")
    lines.append("")

    lines.append("[P55B.1] Wilson Mass-Placement Reconciliation (Q_50 vs Q_pasted vs Q_pasted_Zkin):")
    for k in ("D4_curved_s0", "D5_curved_s0"):
        v = b1["curved_operator_identities"][k]
        lines.append(f"  {k}: identErr={v['identity_max_abs_err']:.3e} relFrob={v['rel_frob_diff']:.4f} Z_kin={v['Z_kin_pasted']:.4f}")
    pb = b1["probe50_6seed_d5_benchmark"]
    lines.append(f"  Probe 50 6-seed D=5 (N=192, L=4, ell=0.6, m=rW=0.7): identErr={pb['identity_max_abs_err']:.3e} relFrob=[{pb['rel_frob_min']:.4f}, {pb['rel_frob_max']:.4f}]")
    for rn in ("trlog", "smooth_k0"):
        for qn in ("q1", "q2"):
            r = pb["tt_responses"][rn][qn]
            lines.append(
                f"    {rn:9s} {qn}: Q50={r['q50_mean']:.6f} | Qpasted={r['pasted_mean']:.6f} ({r['pasted_rel_change_pct']:+.2f}%) | Qzkin={r['zkin_mean']:.6f} ({r['zkin_rel_change_pct']:+.2f}%)"
            )
    eqm = pb["equal_mass_shift_0p700_to_0p735_smooth_k0"]
    lines.append(
        f"    Equal-mass 0.700->0.735 (SmoothK0): Q50={eqm['q50']['mean']:+.6f} | Qpasted={eqm['pasted']['mean']:+.6f} | Qzkin={eqm['zkin']['mean']:+.6f}"
    )
    lines.append("  Equal-mass refinement ladder (dG/dm, SmoothK0; odd-sided tie-free crystals):")
    for lbl in ("D4_N160", "D4_N240", "D4_N320", "D4_crystal_81", "D4_crystal_625", "D5_N160", "D5_N240", "D5_N320"):
        rec = b1["equal_mass_refinement_ladder"][lbl]
        lines.append(
            f"    {lbl:14s}: Q50={rec['q50']['smooth_k0']['dG_dm_mean']:+.5f}±{rec['q50']['smooth_k0']['dG_dm_se']:.5f} | "
            f"Qpasted={rec['pasted']['smooth_k0']['dG_dm_mean']:+.5f}±{rec['pasted']['smooth_k0']['dG_dm_se']:.5f} | "
            f"Qzkin={rec['zkin']['smooth_k0']['dG_dm_mean']:+.5f}±{rec['zkin']['smooth_k0']['dG_dm_se']:.5f}"
        )
    lines.append("")

    lines.append("[P55B.2] Wilson Full (phi,psi) Comparison + Falsifiable Rank-1 Delta H = H_raw - H_remap + Proper-Volume Weighting:")
    for dtag in ("D4", "D5"):
        d = b2[dtag]
        lines.append(f"  --- {dtag} (d={d['d']}, q1={d['q1']:.4f}) [SmoothK0, mult, sub] ---")
        for prep_lbl, pkey in [("remap", "q1_remap"), ("raw  ", "q1_raw"), ("volw ", "q1_volw")]:
            for wm in ("pasted", "q50", "zkin"):
                s = d[pkey][wm]["smooth_k0"]["mult"]["sub"]
                gstr = f"{s['gamma']:.4f}±{s['gamma_se']:.4f}" if (s["gamma"] is not None and s["gamma_se"] is not None) else str(s["gamma"])
                lines.append(
                    f"    {prep_lbl} {wm:6s}: H=[{s['mean'][0]:+.5f}, {s['mean'][1]:+.5f}, {s['mean'][2]:+.5f}] det={s['det_H']:+.3e} gamma={gstr} M_ind={s['M_ind']:+.5f}"
                )
        for rn in ("trlog", "smooth_k0"):
            for sn in ("sc", "dirac", "mult"):
                dh = d["delta_H_raw_minus_remap_q1_pasted"][rn][sn]
                rat_s = f"[{dh['dH_ratios_vs_pp'][0]:.2f}:{dh['dH_ratios_vs_pp'][1]:.2f}:{dh['dH_ratios_vs_pp'][2]:.2f}]" if dh["dH_ratios_vs_pp"] else "n/a"
                lines.append(
                    f"    DeltaH(raw-remap) q1 {rn:9s} {sn:5s}: dH=[{dh['dH_mean'][0]:+.5f}, {dh['dH_mean'][1]:+.5f}, {dh['dH_mean'][2]:+.5f}] "
                    f"ratio={rat_s} beta_ps={dh['rank1_res_ps_mean']:+.5f}±{dh['rank1_res_ps_se']:.5f} (z={dh['rank1_res_ps_z']:+.2f}) "
                    f"vpMax={dh['direct_vp_ripple_max_abs']:.2e}"
                )
                if sn == "mult":
                    lines.append(
                        f"      gamma_shift({rn}): obs={dh['delta_gamma_obs']:.6f} | r1_model={dh['delta_gamma_rank1_model']:.6f} "
                        f"(err={dh['delta_gamma_rank1_model_err']:+.6f}±{dh['delta_gamma_rank1_model_err_se']:.6f}) | "
                        f"2p_model={dh['delta_gamma_two_param_model']:.6f} (err={dh['delta_gamma_two_param_model_err']:+.6f}±{dh['delta_gamma_two_param_model_err_se']:.6f}) | "
                        f"md_alg_res={dh['measured_denom_decomp_alg_res']:.2e}"
                    )
        ec = d["eps_step_convergence"]
        ecm = ec["smooth_k0"]["mult"]
        lines.append(
            f"    All-{ec['n_seeds']}-seed eps={ec['eps_small']} (SmoothK0 mult): ratios=[1.00:{ecm['dH_small_ratios_vs_pp'][1]:.3f}:{ecm['dH_small_ratios_vs_pp'][2]:.3f}] "
            f"beta={ecm['beta_small_mean']:+.5e}±{ecm['beta_small_se']:.5e} (z={ecm['beta_small_z']:+.2f}, ratio={ecm['beta_mean_ratio_small_over_big']:.3f}) "
            f"vpq_ratio={ecm['vpq_mean_ratio_small_over_big']:.4f}±{ecm['vpq_mean_ratio_se']:.4f}"
        )
    lines.append("")

    lines.append("[P55B.3] Flat Periodic Coordinate Change & Squishy-Grain Compression Wave:")
    lines.append("  Separable torus benchmark (L=2pi, q=2, eps=1e-3, K_ii=1):")
    for r in b3["separable_torus_benchmark"]:
        lines.append(
            f"    n={r['n']:4d} q*ell={r['q_ell']:.4f}: raw={r['raw_split_over_eps']:.6f} (dense={r['dense_prediction']:.6f}) | volw={r['vol_weighted_split_over_eps']:.3e}"
        )
    lines.append("  Dense-vs-sparse full SmoothK0 trace sweep (ell=0.25, L=2pi, q=2, eps=1e-3):")
    for r in b3["dense_vs_sparse_full_trace_sweep"]:
        lines.append(
            f"    n={r['n']:3d} dz/ell={r['dz_over_ell']:.2f}: raw_Tr={r['raw_d2_TrK0_deps2']:+.3e} | volw_Tr={r['volw_d2_TrK0_deps2']:+.3e} (volw_split={r['volw_split_over_eps']:.2e})"
        )
    lines.append("  Disordered RGG balanced multiplet C_comp = d^2 Gamma / d eps^2 (pasted, SmoothK0):")
    for key in ("D4_q1", "D4_q2", "D5_q1", "D5_q2"):
        blk = b3["disordered_rgg_flat_coord"][key]
        rel = blk["relabel"]["pasted"]["smooth_k0"]["mult"]
        raw_sc = blk["raw"]["pasted"]["smooth_k0"]["sc"]
        raw_di = blk["raw"]["pasted"]["smooth_k0"]["dirac"]
        raw_mu = blk["raw"]["pasted"]["smooth_k0"]["mult"]
        vw_mu = blk["volw"]["pasted"]["smooth_k0"]["mult"]
        lines.append(
            f"    {key}: relabel_max={rel['max_abs']:.2e} | raw(sc/di/tot)={raw_sc['mean']:+.5f}/{raw_di['mean']:+.5f}/{raw_mu['mean']:+.5f}±{raw_mu['se']:.5f} (z={raw_mu['z']:+.2f}) | volw_tot={vw_mu['mean']:+.5f}±{vw_mu['se']:.5f}"
        )
    for dtag in ("D4", "D5"):
        sc_d = b3["squishy_compression_q2_scaling"][dtag]["smooth_k0"]
        lines.append(
            f"    {dtag} SmoothK0 C(2q1)/(4*C(q1)) sc/di/mult = {sc_d['sc_q2_over_4q1']} / {sc_d['dirac_q2_over_4q1']} / {sc_d['mult_q2_over_4q1']}"
        )
    lines.append("")

    lines.append("[P55B.4] Metric-Gauge Completion (Shear H_tt vs -2 H_ps/(d-1), Longitudinal h_zz, Rotated q):")
    for dtag in ("D4", "D5"):
        for prep in ("remap", "volw", "raw"):
            m_list = ("pasted", "q50") if prep != "raw" else ("pasted",)
            for wm in m_list:
                r = b4[dtag][prep][wm]["smooth_k0"]["mult"]
                lines.append(
                    f"    {dtag} {prep:5s} {wm:6s} (SmoothK0): H_tt={r['H_tt_sub_mean']:+.5f}±{r['H_tt_sub_se']:.5f} "
                    f"vs EH_pred={r['H_tt_EH_pred_mean']:+.5f} (ratio={r['H_tt_over_EH_pred']:.4f}) | "
                    f"H_LL={r['H_LL_sub_mean']:+.5f}±{r['H_LL_sub_se']:.5f} | H_pL={r['H_pL_sub_mean']:+.5f} H_sL={r['H_sL_sub_mean']:+.5f}"
                )
    rc = b4["D4_rotated_momentum_cubic"]["smooth_k0"]
    lines.append(
        f"    D4 cubic rotated q (SmoothK0): qz H_ps={rc['qz_H_ps']:+.5f} gamma={rc['qz_gamma']:.4f} H_tt={rc['qz_H_tt']:+.5f} | "
        f"qx1 H_ps={rc['qx1_H_ps']:+.5f} gamma={rc['qx1_gamma']:.4f} H_tt={rc['qx1_H_tt']:+.5f}"
    )
    lines.append("")

    lines.append("[P55B.5] Direct Trapped-Packet Source Derivatives (rho, j, j/rho, gamma_4d):")
    for mk in ("m_10", "m_3", "m_1"):
        mv = b5["standalone_gaussian_kg_packets"][mk]
        p1 = mv["packet_1d_onshell"]
        p3 = mv["packet_3d_isotropic_onshell"]
        lines.append(
            f"    Standalone KG {mk:4s} (sig=1): 1D j/rho={p1['j_over_rho']:+.6f} (gam4={p1['gamma_4d_EH']:.5f}) | 3D j/rho={p3['j_over_rho']:+.6f} (gam4={p3['gamma_4d_EH']:.5f})"
        )
    for cn in ("Live2Body_Bloch_D4_EqualMass", "Live2Body_Bloch_D4_UnequalMass", "Live2Body_FiniteRGG_D4_Raw_EqualMass"):
        gv = b5["p53_g5b_exact_initial_packets"][cn]
        ud = gv["uniform_metric_derivs_1d_synced"]
        lines.append(
            f"    P53 G5b {cn:36s}: p53_proj={gv['reproduced_p53_init_stress_ratio']:.6f} (err={gv['reproduction_abs_err']:.2e}) | unif j/rho={ud['j_over_rho']:+.6f}"
        )
    rb = b5["rigid_box_3d_massless_photon"]["mode_111"]["canonical_fixed_Q"]
    lines.append(f"    Rigid 3D massless box (no wall): j/rho={rb['j_over_rho']:+.6f} active_mass={rb['active_mass_ratio_4d']:.6f} gamma_4d={rb['gamma_4d_EH']:.6f}")
    bg = b5["equilibrium_3d_mit_bag_light_in_box"]["combined_equilibrium"]
    sh = b5["equilibrium_3d_elastic_shell_light_in_box"]["combined_equilibrium"]
    shw = b5["equilibrium_3d_elastic_shell_light_in_box"]["wall_only"]
    lines.append(f"    3D MIT Bag equilibrium         : j/rho={bg['j_over_rho']:+.3e} gamma_4d={bg['gamma_4d_EH']:.6f}")
    lines.append(f"    3D Elastic Shell equilibrium   : j/rho={sh['j_over_rho']:+.3e} gamma_4d={sh['gamma_4d_EH']:.6f} (wall_only 5D: {shw['gamma_5d_status']})")
    qb = b5["continuous_3d_qball_soliton"]
    qbr = qb["radial_refinement_N5000_R30"]
    lines.append(
        f"    3D Q-ball soliton (u0={qb['u0_star']:.5f}): eq j/rho={qb['equilibrium']['j_over_rho']:+.3e} (N5000 virial={qbr['derrick_virial_rel_err']:.2e}) | "
        f"squeezed(1.25) j/rho={qb['must_fail_squeezed_1p25']['j_over_rho']:+.5f} gamma_4d={qb['must_fail_squeezed_1p25']['gamma_4d_EH']:.5f}"
    )
    lines.append("")
    lines.append(f"Runtime (s): {payload['runtime_s']:.3f}")
    lines.append("=" * 88)
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description="Probe 55: Track 1 Graph Density, Wilson, Compression & Source Hardening")
    parser.add_argument("--output-json", type=Path, default=DEFAULT_JSON_PATH)
    parser.add_argument("--output-stdout", type=Path, default=DEFAULT_STDOUT_PATH)
    parser.add_argument("--validate-only", type=Path, default=None)
    parser.add_argument("--allow-failed-run", action="store_true", help="Allow --validate-only exit 0 on structurally valid run_valid=False archives")
    parser.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, _MAX_WORKERS))
    args = parser.parse_args()

    if args.validate_only is not None:
        raw = json.loads(args.validate_only.read_text(encoding="utf-8"))
        structural_ok, errs = validate_probe55_payload(raw, check_local_files=True)
        run_valid = bool(raw.get("run_valid") is True) if type(raw) is dict else False
        print(f"VALIDATE_ONLY: structural_ok={structural_ok} run_valid={run_valid} errors={errs}")
        return 0 if (structural_ok and (run_valid or args.allow_failed_run)) else 1

    n_workers = max(1, min(int(args.workers), _MAX_WORKERS))
    t_all = time.perf_counter()

    upstream = _check_upstream_pins()
    if not upstream["verified"]:
        print(f"FATAL: upstream pin check failed: {upstream}", file=sys.stderr)
        return 2

    p50_mod = _load_module_readonly("_probe50_readonly", UPSTREAM_P50_PY)

    p55a = run_p55a_symbolic()

    t_b = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=n_workers) as ex:
        b1 = run_p55b1_wilson_and_mass_shift(ex, p50_mod)
        b2 = run_p55b2_rank1_and_volweight(ex)
        b3 = run_p55b3_flat_coord_and_squishy_compression(ex)
        b4 = run_p55b4_gauge_completion(ex, b2)
    b5 = run_p55b5_source_derivatives()
    p55b = {
        "P55B_1_wilson_and_mass_shift": b1,
        "P55B_2_rank1_and_volweight": b2,
        "P55B_3_flat_coord_and_squishy": b3,
        "P55B_4_gauge_completion": b4,
        "P55B_5_source_derivatives": b5,
        "runtime_s": round(time.perf_counter() - t_b, 3),
    }
    p55c = derive_p55c_verdicts(p55a, p55b, upstream)

    modules = {"P55A": p55a, "P55B": p55b, "P55C": p55c}
    payload_sha256 = _compute_payload_sha256(modules)
    provenance = {
        "script_path": str(SCRIPT_PATH.relative_to(REPO_ROOT)),
        "script_sha256": _file_sha256(SCRIPT_PATH),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sympy": sp.__version__,
        "warnoptions": list(sys.warnoptions),
        "upstream_pins": upstream,
    }
    envelope_digest = _compute_envelope_digest(PROBE_ID, provenance, n_workers, payload_sha256)
    payload: dict[str, Any] = {
        "probe_id": PROBE_ID,
        "provenance": provenance,
        "n_workers_used": n_workers,
        "runtime_s": round(time.perf_counter() - t_all, 3),
        "payload_sha256": payload_sha256,
        "envelope_digest": envelope_digest,
        "run_valid": bool(p55c["run_valid"]),
        "modules": modules,
    }

    ok, errs = validate_probe55_payload(payload, check_local_files=True)
    if not ok:
        print(f"FATAL: self-validation failed: {errs}", file=sys.stderr)
        return 3

    summary_txt = _fmt_summary(payload)
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    tmp_j = args.output_json.with_suffix(".json.tmp")
    tmp_s = args.output_stdout.with_suffix(".txt.tmp")
    tmp_j.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    tmp_j.replace(args.output_json)
    tmp_s.write_text(summary_txt, encoding="utf-8")
    tmp_s.replace(args.output_stdout)
    print(summary_txt, end="")
    return 0 if payload["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
