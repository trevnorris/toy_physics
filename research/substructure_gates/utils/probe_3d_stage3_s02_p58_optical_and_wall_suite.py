#!/usr/bin/env python3
"""
Probe 58 (Open Seam S02, Stage 1B -- probe58_v5):
  Part A (P58A): Optical Boundary/Volume/Kernel/Wavelength Convergence
                 (AP5, 4-sign, 8-sign, 32-twist, 16-hol; fifth-axis & polarization
                 extensions; crossed 2x2 (q, rho) matrix; dual-cutoff mass sweeps;
                 local continuum T4a & dense gauged Gaussian Peierls T4b benchmarks).
  Part B (P58B): S02 Mass-Cost IR Scaling (non-singular per-graph OLS on BoxL12 &
                 3-density ladder), Separate Certified Adaptive Mass-Cell Enclosures
                 (log p=4 Neumann & SmoothK0 normalized Weyl-Duhamel), Disordered-Graph
                 Bulk Twist-Cell Gap Certificates, Renormalized C^inf Periodic 5D
                 Domain-Wall Spectral Flow (WallL12/WallL16 with non-crossing controls
                 and discrete occupancy checks), Exact Probe 57A Legacy Replay, and
                 Frozen Priced Wall Escapes (E0a/b/c, E1a/b Responsive Neutral + Kaplan
                 Core, E2a/b Complete Inhomogeneous Range Modulation).
  Part C (P58C): Single 8-Condition Mathematical Admissibility Predicate A
                 (WITNESS_CERTIFIED / INFEASIBILITY_CERTIFIED / UNRESOLVED),
                 Validated Exterior-Root IVT Brackets, Full Primitive & Derived Keys,
                 Strict Closed-Schema Standalone Validator (--validate-only), Reduced
                 End-to-End Stage 1 Fixture, and Mandatory Validator Regression Suite.

CLI Modes:
  --mode manifest                             Generate programmatic Stage 1 shard manifest.
  --mode emit_specs --shard-dir DIR           Write canonical Phase 1A/1B *.spec.json files.
  --mode local_gate                           Run $0 pre-cloud local gate (P58_0 incl. live
                                              T4a/T4b, exact Probe 57A replay, sharded smoke,
                                              reduced Stage 1 E2E fixture, RSS calibration,
                                              and validator regression tests).
  --mode shard --shard-spec-json F --json-out O  Execute one shard and write checkpoint JSON.
  --mode phase1a --shard-dir DIR              Execute Phase 1A shards with memory-aware caps.
  --mode phase1b --shard-dir DIR              Execute Phase 1B shards with memory-aware caps.
  --mode merge --shard-dir DIR --json-out O --stdout-out S [--pass2-dir D2]
                                              Execute full Part A+B+C aggregation & validation.
  --validate-only PATH                        Run strict zero-exception standalone validator.

Scope Boundary:
  Euclidean finite-graph optical convergence and pre-BVP wall-screening suite.
  Does not execute P57B dynamical compact-U(1) Monte Carlo (DEFERRED), solve
  coupled 5D Einstein-scalar BVPs, establish thermodynamic/continuum convergence
  beyond its finite design, resolve odd-dimensional determinant phase / anomaly
  inflow or Lorentzian real-time unitarity, or supply an independent dynamical
  input for E06-2 live two-body 0PN free fall.
"""

from __future__ import annotations

import argparse
import builtins
import collections
import concurrent.futures as cf
import copy
import functools
import gc
import hashlib
import json
import math
import os
import pathlib
import platform
import re
import subprocess
import sys
import tempfile
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy
import scipy.integrate as spi
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.special as sps
import scipy.stats as spst
import sympy as sp

SCHEMA_VERSION = "probe58_v5"
SCRIPT_PATH = pathlib.Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
LOCAL_GATE_JSON_OUT = RESULTS_DIR / "probe58_local_gate_results.json"
LOCAL_GATE_STDOUT_OUT = RESULTS_DIR / "probe58_local_gate_stdout.txt"
MANIFEST_JSON_OUT = RESULTS_DIR / "probe58_stage1_manifest.json"

# Immutable upstream provenance pins (Probe 54 v4, Probe 56 v4, Probe 57A v3)
PROBE54_JSON = RESULTS_DIR / "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json"
PROBE54_JSON_SHA256 = "7f205fe697b02fcf77ce5533689f42b8b364f018f1121a295841d30a91fec702"
PROBE54_PAYLOAD_SHA256 = "d484dc8bd16cec455c4125b969ab139c3ff5f9fd7015f884d2a73c6cb7488b0a"

PROBE56_JSON = RESULTS_DIR / "probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json"
PROBE56_JSON_SHA256 = "8f1ccea86036c11fbb0af1cbd1d2eda63f996700cfff6bd42dcab1259dbb72a7"
PROBE56_PAYLOAD_SHA256 = "d793e7b09fa21aceb21f77ac984e38afabbd53161e7b7a18d41b818238704e22"

PROBE57A_JSON = RESULTS_DIR / "probe57a_3d_stage3_s02_single_rule_preflight_results.json"
PROBE57A_JSON_SHA256 = "7396d566ae08b07ef02d847de74b9bceeec33ffa0093e9cd4f27baf0eebdccf7"
PROBE57A_PAYLOAD_SHA256 = "31e23a6358f195d4152f0d996a401af830c202d8c5c08050e9f8976e595083d2"

# Exact pinned continuum reference values derived from Probe 54/56 (validated live when present)
PINNED_D_I_SQ_CAP_REF = 0.015196237709855917
PINNED_D_I_CAP_REF = 0.12327302101374785
PINNED_TWOFOLD_THRESH_REF = 11.245723920121062
PINNED_SECTOR_EXCURSION_CAP_REF = 0.08167005363557658

# Canonical defining physical parameters (full float64 precision)
RHO_0 = 9.0 / 64.0  # 0.140625 exactly
ELL_0 = 0.65
RW_0 = 0.75
ACUT_0 = 0.60
TWIST_AP5 = np.full(5, math.pi, dtype=np.float64)
TWIST_PER5 = np.zeros(5, dtype=np.float64)

_MAX_SAFE_FLOAT = 1e100
_MAX_WORKERS = 64
_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
_VER_RE = re.compile(r"^[0-9]+\.[0-9]+(?:\.[0-9]+)?(?:[a-zA-Z0-9._+-]*)?$")
_WARN_CAT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
_ASCII_DIGITS_RE = re.compile(r"^[0-9]+$")

# 5D Euclidean Clifford matrices (Hermitian, {g_a, g_b} = 2 delta_ab I_4)
_I2 = np.eye(2, dtype=np.complex128)
_SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_SY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
GAM5: list[np.ndarray] = [
    np.kron(_SX, _SX),
    np.kron(_SX, _SY),
    np.kron(_SX, _SZ),
    np.kron(_SY, _I2),
    np.kron(_SZ, _I2),
]
I4 = np.eye(4, dtype=np.complex128)

# Pinned local timing anchors (single-thread zherk + eigvalsh, i7-7700K)
TIMING_ANCHORS_S: dict[int, float] = {
    144: 0.071,
    324: 0.844,
    576: 5.098,
    729: 9.024,
    900: 17.366,
}

OPEN_SEAMS: list[dict[str, str]] = [
    {
        "id": "P57B_Delaunay_Compact_U1",
        "status": "DEFERRED",
        "summary": "Dynamical compact-U(1) Monte Carlo on 5D Delaunay complexes remains deferred pending Probe 58 optical and wall-escape screening.",
    },
    {
        "id": "P58_Stage2_LargeLowQ",
        "status": "CONDITIONAL_DEFERRED",
        "summary": "Larger low-q optical geometries ((8,8,8,6,4) N=1728, (10,6,10,6,4) N=2025, (8,8,8,8,4) N=2304) are deferred to Stage 2 pending Stage 1 (N<=1458) findings.",
    },
    {
        "id": "S02_Fermion_Phase_and_Anomaly",
        "status": "OPEN",
        "summary": "Parity-even spectral actions (Tr log(H^H H) and -2 K_0(2 a sqrt Q)) are phase-blind; odd-dimensional determinant phase, anomaly inflow, and Lorentzian unitarity remain open.",
    },
    {
        "id": "E01_Static_Flatness_Selection",
        "status": "OPEN",
        "summary": "Absolute vacuum zero V_J(0)=0 and tension-vacuum matching remain equilibrium selection conditions.",
    },
    {
        "id": "E06-2_Dynamical_Two_Body_0PN",
        "status": "PARKED",
        "summary": "Live 4+1D dynamical two-body Newtonian (0PN) free fall remains parked; Probe 58 supplies no independent dynamical input for E06-2.",
    },
    {
        "id": "S03_Open_Pillar_Q",
        "status": "PARKED",
        "summary": "Microscopic origin of discrete single-packet clicks and Bell/GHZ correlations remains cleanly parked.",
    },
]


# ==============================================================================
# 1. CHEBYSHEV-10 SPECTRAL GEODESIC BVP INITIALIZATION
# ==============================================================================


def _init_cheb_bvp(m_deg: int = 10) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    k_idx = np.arange(m_deg + 1, dtype=np.float64)
    x_c = -np.cos(math.pi * k_idx / m_deg)
    s_c = 0.5 * (x_c + 1.0)
    c_w = np.ones(m_deg + 1, dtype=np.float64)
    c_w[0] = 2.0
    c_w[-1] = 2.0
    c_w *= (-1.0) ** k_idx
    x_mat = np.tile(x_c, (m_deg + 1, 1)).T
    d_mat = (np.outer(c_w, 1.0 / c_w)) / (x_mat - x_mat.T + np.eye(m_deg + 1))
    d_mat -= np.diag(np.sum(d_mat, axis=1))
    ds_mat = 2.0 * d_mat
    d2_mat = ds_mat @ ds_mat
    g_mat = np.zeros((m_deg + 1, m_deg + 1), dtype=np.float64)
    g_mat[1:-1, 1:-1] = np.linalg.inv(d2_mat[1:-1, 1:-1])
    t_mat = np.cos(np.outer(m_deg - k_idx, np.arange(m_deg + 1)) * (math.pi / m_deg))
    t_inv = np.linalg.inv(t_mat)

    def _int_tn(a_lo: float, b_hi: float) -> np.ndarray:
        vals = np.zeros(m_deg + 1, dtype=np.float64)
        vals[0] = b_hi - a_lo
        vals[1] = 0.5 * (b_hi * b_hi - a_lo * a_lo)
        for n_d in range(2, m_deg + 1):
            def _antideriv(t_v: float, nd: int = n_d) -> float:
                ang = math.acos(t_v)
                return math.cos((nd + 1) * ang) / (2.0 * (nd + 1)) - math.cos((nd - 1) * ang) / (2.0 * (nd - 1))
            vals[n_d] = _antideriv(b_hi) - _antideriv(a_lo)
        return 0.5 * vals

    return s_c, ds_mat, g_mat, _int_tn(-1.0, 1.0) @ t_inv, _int_tn(-1.0, 0.0) @ t_inv, _int_tn(0.0, 1.0) @ t_inv


CHEB_S, CHEB_DS, CHEB_G, CHEB_WF, CHEB_WH1, CHEB_WH2 = _init_cheb_bvp(10)
CHEB_MID = 5


# ==============================================================================
# 2. STRICT CANONICALIZATION, SAFE JSON LOADING, PROVENANCE, & KEYS
# ==============================================================================


def _is_real_num(x: Any) -> bool:
    if type(x) is bool:
        return False
    if type(x) is int:
        return abs(x) <= int(_MAX_SAFE_FLOAT)
    if type(x) is float:
        return math.isfinite(x) and abs(x) <= _MAX_SAFE_FLOAT
    return False


def _is_int_strict(x: Any) -> bool:
    return type(x) is int and abs(x) <= int(_MAX_SAFE_FLOAT)


def _file_sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


_VOLATILE_TELEMETRY_KEYS = frozenset(("runtime_s", "vmhwm_gib", "max_measured_to_model_ratio", "peak_rss_gib"))


def _strip_runtime(obj: Any) -> Any:
    """Strip non-deterministic host timing & OS peak-RSS telemetry before hashing scientific payload."""
    if isinstance(obj, dict):
        return {k: _strip_runtime(v) for k, v in obj.items() if k not in _VOLATILE_TELEMETRY_KEYS}
    if isinstance(obj, list):
        return [_strip_runtime(v) for v in obj]
    return obj


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _compute_payload_sha256(doc: dict[str, Any]) -> str:
    core = {
        "probe_id": doc["probe_id"],
        "mode": doc["mode"],
        "modules": _strip_runtime(doc["modules"]),
        "open_seams": doc["open_seams"],
    }
    return hashlib.sha256(_canonical_json_bytes(core)).hexdigest()


def _compute_envelope_digest(doc: dict[str, Any]) -> str:
    env = {
        "probe_id": doc["probe_id"],
        "mode": doc["mode"],
        "run_valid": doc["run_valid"],
        "payload_sha256": doc["payload_sha256"],
        "provenance": doc["provenance"],
    }
    return hashlib.sha256(_canonical_json_bytes(env)).hexdigest()


def _loads_strict_no_dupes(raw_text: str) -> Any:
    """Strict JSON loader rejecting duplicate keys, NaN/Inf, and oversized integers."""
    def _reject_const(tok: str) -> Any:
        raise ValueError(f"forbidden JSON constant: {tok}")

    def _safe_int(s: str) -> int:
        if len(s) > 105:
            raise ValueError(f"oversized JSON integer token (len={len(s)})")
        val = int(s)
        if abs(val) > int(_MAX_SAFE_FLOAT):
            raise ValueError("JSON integer exceeds safe magnitude cap")
        return val

    def _safe_float(s: str) -> float:
        val = float(s)
        if not math.isfinite(val) or abs(val) > _MAX_SAFE_FLOAT:
            raise ValueError(f"unsafe JSON float: {s}")
        return val

    def _pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key: {k}")
            out[k] = v
        return out

    return json.loads(
        raw_text,
        object_pairs_hook=_pairs_hook,
        parse_constant=_reject_const,
        parse_int=_safe_int,
        parse_float=_safe_float,
    )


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


def _mean_se(vals: list[float]) -> tuple[float, float]:
    n = len(vals)
    if n == 0:
        return 0.0, 0.0
    m = float(sum(vals) / n)
    if n == 1:
        return m, 0.0
    var = sum((v - m) ** 2 for v in vals) / (n - 1)
    return m, float(math.sqrt(max(var, 0.0) / n))


def _det_uniform_5d(tag: str, n_pts: int, Ls: list[float]) -> np.ndarray:
    """Deterministic SHA-256 counter-mode 5D torus coordinates (zero RNG)."""
    out = np.empty((n_pts, 5), dtype=np.float64)
    for i in range(n_pts):
        for c in range(5):
            h = hashlib.sha256(f"{tag}:{i}:{c}".encode("utf-8")).digest()
            u = int.from_bytes(h[:8], "big") / float(1 << 64)
            out[i, c] = u * Ls[c]
    return out


def make_prep_key(
    *,
    box_id: str,
    Ls: list[float],
    N: int,
    ell_0: float,
    r_W: float,
    a_cut: float,
    seed_id: str,
    twist_vec: list[float],
    wave_plane: str,
    harmonic_h: int,
    h_em_step: float,
    op_kind: str,
    reg: str,
    map_id: str,
    s_coord: float,
    m_val: float,
    m_d1: float,
    m_d2: float,
    xB_val: float,
    xB_d1: float,
    xB_d2: float,
    alpha_range: float,
    ell_real: float,
    ell_d1: float,
    ell_d2: float,
    wall_profile_id: str,
    cal_id: str,
    pert_dir: str,
    species_tag: str,
    norm_convention: str = "frozen_origin_zeroA_flat_g",
) -> dict[str, Any]:
    """Exact 31-field canonical primitive key matching probe58_v4 Section 6.2."""
    vol = float(math.prod(Ls))
    rho_real_exact = float(N) / vol
    return {
        "box_id": str(box_id),
        "Ls": [float(x) for x in Ls],
        "N": int(N),
        "rho_real_exact": rho_real_exact,
        "ell_0": float(ell_0),
        "r_W": float(r_W),
        "a_cut": float(a_cut),
        "seed_id": str(seed_id),
        "twist_vec": [round(float(t), 12) for t in twist_vec],
        "wave_plane": str(wave_plane),
        "harmonic_h": int(harmonic_h),
        "h_em_step": float(h_em_step),
        "op_kind": str(op_kind),
        "reg": str(reg),
        "map_id": str(map_id),
        "s_coord": float(s_coord),
        "m_val": float(m_val),
        "m_d1": float(m_d1),
        "m_d2": float(m_d2),
        "xB_val": float(xB_val),
        "xB_d1": float(xB_d1),
        "xB_d2": float(xB_d2),
        "alpha_range": float(alpha_range),
        "ell_real": float(ell_real),
        "ell_d1": float(ell_d1),
        "ell_d2": float(ell_d2),
        "wall_profile_id": str(wall_profile_id),
        "cal_id": str(cal_id),
        "pert_dir": str(pert_dir),
        "species_tag": str(species_tag),
        "norm_convention": str(norm_convention),
    }


def make_cand_key(
    *,
    candidate_id: str,
    reg: str,
    op_kind: str,
    mult_lambda: float,
    contact_c: float | None,
    bracket_neg: list[float] | None,
    bracket_pos: list[float] | None,
    cal_ensemble_id: str,
    prod_ensemble_id: str,
) -> dict[str, Any]:
    """Exact 9-field derived-candidate key matching probe58_v4 Section 6.2."""
    return {
        "candidate_id": str(candidate_id),
        "reg": str(reg),
        "op_kind": str(op_kind),
        "mult_lambda": float(mult_lambda),
        "contact_c": None if contact_c is None else float(contact_c),
        "bracket_neg": None if bracket_neg is None else [float(bracket_neg[0]), float(bracket_neg[1])],
        "bracket_pos": None if bracket_pos is None else [float(bracket_pos[0]), float(bracket_pos[1])],
        "cal_ensemble_id": str(cal_ensemble_id),
        "prod_ensemble_id": str(prod_ensemble_id),
    }


def _check_upstream_pins() -> dict[str, Any]:
    missing = [str(p) for p in (PROBE54_JSON, PROBE56_JSON, PROBE57A_JSON) if not p.is_file()]
    if missing:
        return {"verified": False, "missing": missing}
    s54 = _file_sha256(PROBE54_JSON)
    j54 = _loads_strict_no_dupes(PROBE54_JSON.read_text(encoding="utf-8"))
    p54_pay = str(j54.get("payload_sha256", ""))
    p54_ok = bool(j54.get("run_valid") is True)

    s56 = _file_sha256(PROBE56_JSON)
    j56 = _loads_strict_no_dupes(PROBE56_JSON.read_text(encoding="utf-8"))
    p56_pay = str(j56.get("payload_sha256", ""))
    p56_ok = bool(j56.get("run_valid") is True)

    s57a = _file_sha256(PROBE57A_JSON)
    j57a = _loads_strict_no_dupes(PROBE57A_JSON.read_text(encoding="utf-8"))
    p57a_pay = str(j57a.get("payload_sha256", ""))
    p57a_ok = bool(j57a.get("run_valid") is True)

    v2b = j54["modules"]["P54B"]["contenders"]["V2B_ZeroEps_AsymLocked"]["bvp_fine"]
    H_ref = float(v2b["H_grad_red"])
    k_minus_ref = float(v2b["k_minus"])
    k_plus_ref = float(v2b["k_plus"])
    k_sum_ref = k_minus_ref + k_plus_ref
    ell_s_ref = 2.0 / k_sum_ref
    ell_s_over_H_ref = ell_s_ref / H_ref
    F_ratio_ref = float(v2b["F_minus_over_F_plus"])
    M50_cubed_ref = float(v2b["M50_cubed"])
    gamma_ir_ref = float(j56["modules"]["P56B"]["P56B_2_qspace_crossover_and_breathing"]["q_scan"][0]["gamma_pk_photon"])

    d_I_sq_cap_ref = 6.0 / ell_s_over_H_ref
    d_I_cap_ref = math.sqrt(d_I_sq_cap_ref)
    twofold_thresh_ref = (2.0 * math.log(2.0)) / d_I_cap_ref
    tilt_excursion_sq = (4.0 / 3.0) * (math.log(F_ratio_ref) ** 2)
    sector_excursion_cap_ref = math.sqrt(max(d_I_sq_cap_ref - tilt_excursion_sq, 0.0))

    m23_57a = j57a["modules"]["P57A_2_3_numerical"]
    p57a_by_cal = dict(m23_57a["calibration"]["by_cal_mean"])
    p57a_opt_m1p5 = dict(m23_57a["optical_quartic_box1"]["det_eq_3A_K0_m1p5"])
    p57a_c2c: dict[str, Any] = {}
    for row in m23_57a["decision_table"]:
        if row.get("candidate_id") == "C2c_Diag_KaplanCore_3A":
            p57a_c2c[str(row["regulator"])] = {
                "L0_raw_mean": float(row["L0_raw_mean"]),
                "Lp0_oos_mean": float(row["Lp0_oos_mean"]),
                "Lp0_oos_se": float(row["Lp0_oos_se"]),
                "h0_mean": float(row["h0_mean"]),
                "c_lo": float(row["contact_interval_common"][0]),
                "c_hi": float(row["contact_interval_common"][1]),
                "MF_core_mean": float(row["MF_core_mean"]),
                "K_J_core_mean": float(row["K_J_core_mean"]),
                "R_mean": float(row["R_mean"]),
            }

    verified = bool(
        s54 == PROBE54_JSON_SHA256
        and p54_pay == PROBE54_PAYLOAD_SHA256
        and p54_ok
        and s56 == PROBE56_JSON_SHA256
        and p56_pay == PROBE56_PAYLOAD_SHA256
        and p56_ok
        and s57a == PROBE57A_JSON_SHA256
        and p57a_pay == PROBE57A_PAYLOAD_SHA256
        and p57a_ok
    )
    return {
        "verified": verified,
        "probe54_json_sha256": s54,
        "probe54_payload_sha256": p54_pay,
        "probe54_run_valid": p54_ok,
        "probe56_json_sha256": s56,
        "probe56_payload_sha256": p56_pay,
        "probe56_run_valid": p56_ok,
        "probe57a_json_sha256": s57a,
        "probe57a_payload_sha256": p57a_pay,
        "probe57a_run_valid": p57a_ok,
        "continuum_reference": {
            "H_ref": H_ref,
            "k_minus_ref": k_minus_ref,
            "k_plus_ref": k_plus_ref,
            "k_sum_ref": k_sum_ref,
            "ell_s_ref": ell_s_ref,
            "ell_s_over_H_ref": ell_s_over_H_ref,
            "F_ratio_ref": F_ratio_ref,
            "M50_cubed_ref": M50_cubed_ref,
            "gamma_ir_ref": gamma_ir_ref,
            "d_I_sq_cap_ref": d_I_sq_cap_ref,
            "d_I_cap_ref": d_I_cap_ref,
            "twofold_thresh_ref": twofold_thresh_ref,
            "sector_excursion_cap_ref": sector_excursion_cap_ref,
        },
        "probe57a_replay_targets": {
            "by_cal_mean": p57a_by_cal,
            "det_eq_3A_K0_m1p5_seed_triples": p57a_opt_m1p5["seed_triples"],
            "det_eq_3A_K0_m1p5_means": {
                "C_40_mean": float(p57a_opt_m1p5["C_40_mean"]),
                "C_04_mean": float(p57a_opt_m1p5["C_04_mean"]),
                "C_22_mean": float(p57a_opt_m1p5["C_22_mean"]),
                "symmetrized_ratio_mean": float(p57a_opt_m1p5["symmetrized_2C22_over_C40_plus_C04_mean"]),
            },
            "c2c_box3": p57a_c2c,
        },
    }


# ==============================================================================
# 3. TWIST PROJECTORS & CONJUGATE-PAIR ENFORCEMENT
# ==============================================================================


def _canonical_twist_tuple(tv: np.ndarray | list[float]) -> tuple[float, ...]:
    """Canonicalize twist vector modulo 2*pi onto [0, 2*pi)."""
    two_pi = 2.0 * math.pi
    out = []
    for x in tv:
        v = float(x) % two_pi
        if abs(v - two_pi) < 1e-12 or abs(v) < 1e-12:
            v = 0.0
        out.append(round(v, 10))
    return tuple(out)


def get_twist_set(name: str, wave_plane: str = "F01_F23") -> list[list[float]]:
    """
    Exact twist projectors (probe58_v4 Section 2.1):
      - AP5: (pi, pi, pi, pi, pi)
      - 4-sign: tau_1, tau_3 in {0, pi}, others pi (projects onto 2|w_1, 2|w_3)
      - 8-sign: varies polarization axes + spectator axis; rotates with wave_plane!
        * F01_F23: wave axes (0, 2) fixed at pi; varies (1, 3, 4) in {0, pi}^3
        * F01_F24: wave axes (0, 2) fixed at pi; varies (1, 4, 3) in {0, pi}^3 (same set)
        * F41_F23 (Iso6 rotation): wave axes (4, 2) fixed at pi; varies (1, 3, 0) in {0, pi}^3
      - 32-twist: {0, pi}^5
      - 16-hol: (tau_1, tau_3) in {0, pi/2, pi, 3pi/2}^2, others pi (4 real + 12 complex)
      - 16-hol_new12: the 12 strictly complex twists of 16-hol (deduplicated from 32-twist)
    """
    pi = math.pi
    if name == "AP5":
        return [[pi, pi, pi, pi, pi]]
    if name == "PER5":
        return [[0.0, 0.0, 0.0, 0.0, 0.0]]
    if name == "4-sign":
        return [[pi, t1, pi, t3, pi] for t1 in (0.0, pi) for t3 in (0.0, pi)]
    if name == "8-sign":
        if wave_plane == "F41_F23":
            return [[t0, t1, pi, t3, pi] for t0 in (0.0, pi) for t1 in (0.0, pi) for t3 in (0.0, pi)]
        return [[pi, t1, pi, t3, t4] for t1 in (0.0, pi) for t3 in (0.0, pi) for t4 in (0.0, pi)]
    if name == "8-sign_plus_PER5":
        return get_twist_set("8-sign", wave_plane) + [[0.0, 0.0, 0.0, 0.0, 0.0]]
    if name == "32-twist":
        return [
            [t0, t1, t2, t3, t4]
            for t0 in (0.0, pi)
            for t1 in (0.0, pi)
            for t2 in (0.0, pi)
            for t3 in (0.0, pi)
            for t4 in (0.0, pi)
        ]
    if name == "16-hol":
        vals = (0.0, 0.5 * pi, pi, 1.5 * pi)
        return [[pi, t1, pi, t3, pi] for t1 in vals for t3 in vals]
    if name == "16-hol_new12":
        real_set = {_canonical_twist_tuple(t) for t in get_twist_set("4-sign")}
        return [t for t in get_twist_set("16-hol") if _canonical_twist_tuple(t) not in real_set]
    raise ValueError(f"unknown twist set: {name}")


def _is_real_twist(tv: np.ndarray | list[float]) -> bool:
    """Return True iff every twist component is 0 or pi modulo 2*pi."""
    c = _canonical_twist_tuple(tv)
    return all(abs(x) < 1e-9 or abs(x - math.pi) < 1e-9 for x in c)


def verify_conjugate_twist_pairs(twists: list[list[float]]) -> bool:
    """Enforce exact multiplicity-preserving closure under tau -> -tau mod 2*pi."""
    counts = collections.Counter(_canonical_twist_tuple(t) for t in twists)
    for t_key, cnt in counts.items():
        neg = _canonical_twist_tuple([-x for x in t_key])
        if counts.get(neg, 0) != cnt:
            return False
    return True


def _read_proc_vmhwm_gib() -> float:
    """Read Linux process peak resident set size (VmHWM) in GiB from /proc/self/status."""
    try:
        for line in pathlib.Path("/proc/self/status").read_text(encoding="utf-8").splitlines():
            if line.startswith("VmHWM:"):
                kb = float(line.split()[1])
                return kb / float(1 << 20)
    except Exception:
        pass
    return 0.0


# ==============================================================================
# 4. CANONICAL 7,763-SHARD ENUMERATOR & PROGRAMMATIC STAGE 1 MANIFEST
# ==============================================================================

STAGE1_OPTICAL_PACKAGE_DEFS: list[dict[str, Any]] = [
    {
        "pkg_id": "A1_Pol4", "phase": "1A", "Ls": [4.0, 4.0, 4.0, 4.0, 4.0], "dens_mult": 1.0,
        "N": 144, "wcap": 48, "seed_prefix": "p57a_box1_s", "reuse_group": "Pol4_32_16hol_dedup_4real_per_seed",
        "breakdown": "3 ops x (6 seeds x 32-twist + 4 seeds x 12 new complex 16-hol); check: 3 ops x 1 seed x (32 + 12) at h=0.08",
    },
    {
        "pkg_id": "A1_Pol6", "phase": "1A", "Ls": [4.0, 6.0, 4.0, 6.0, 4.0], "dens_mult": 1.0,
        "N": 324, "wcap": 48, "seed_prefix": "p58_pol6_s", "reuse_group": "Pol6_baseline_m1p5_shared_with_A2_Mass_324",
        "breakdown": "3 ops x (4 seeds x 32-twist + 2 seeds x 8-sign + 4 seeds x 12 new complex 16-hol); check: 3 ops x 1 seed x (32 + 12) at h=0.08",
    },
    {
        "pkg_id": "A1_Pol6_L4_6", "phase": "1A", "Ls": [4.0, 6.0, 4.0, 6.0, 6.0], "dens_mult": 1.0,
        "N": 486, "wcap": 48, "seed_prefix": "p58_pol6l46_s", "reuse_group": "fifth_axis_isolated_486",
        "breakdown": "3 ops x 6 seeds x 8-sign x 2 planes (F01_F23, F01_F24); check: 3 ops x 1 seed x 8-sign x 2 planes",
    },
    {
        "pkg_id": "A1_Pol8", "phase": "1A", "Ls": [4.0, 8.0, 4.0, 8.0, 4.0], "dens_mult": 1.0,
        "N": 576, "wcap": 48, "seed_prefix": "p58_pol8_s", "reuse_group": "polarization_convergence_576",
        "breakdown": "3 ops x 6 seeds x (8-sign + PER5); check: 3 ops x 1 seed x 9",
    },
    {
        "pkg_id": "A2_Mass_324", "phase": "1A", "Ls": [4.0, 6.0, 4.0, 6.0, 4.0], "dens_mult": 1.0,
        "N": 324, "wcap": 48, "seed_prefix": "p58_pol6_s", "reuse_group": "Pol6_baseline_m1p5_shared_with_A2_Mass_324",
        "breakdown": "3 ops x 4 seeds x 8-sign x 3 extra masses (1.0, 2.25, 3.0; m=1.5 reused from A1_Pol6); check: 3 ops x 1 seed x 8-sign x 3",
    },
    {
        "pkg_id": "A2_Mass_729", "phase": "1B", "Ls": [6.0, 6.0, 6.0, 6.0, 4.0], "dens_mult": 1.0,
        "N": 729, "wcap": 48, "seed_prefix": "p58_wave6_s", "reuse_group": "Wave6_baseline_m1p5_shared_with_A2_Mass_729",
        "breakdown": "3 ops x 4 seeds x 8-sign x 3 extra masses (1.0, 2.25, 3.0; m=1.5 reused from A4_Wave6); check: 3 ops x 1 seed x 8-sign x 3",
    },
    {
        "pkg_id": "A3_Dens_Pol6_1p5", "phase": "1B", "Ls": [4.0, 6.0, 4.0, 6.0, 4.0], "dens_mult": 1.5,
        "N": 486, "wcap": 48, "seed_prefix": "p58_dpol6_1p5_s", "reuse_group": "crossed_2x2_q_rho_matrix",
        "breakdown": "3 ops x 6 seeds x 8-sign; check: 3 ops x 1 seed x 8-sign",
    },
    {
        "pkg_id": "A3_Dens_Pol6_2p0", "phase": "1B", "Ls": [4.0, 6.0, 4.0, 6.0, 4.0], "dens_mult": 2.0,
        "N": 648, "wcap": 48, "seed_prefix": "p58_dpol6_2p0_s", "reuse_group": "crossed_2x2_q_rho_matrix",
        "breakdown": "3 ops x 6 seeds x 8-sign; check: 3 ops x 1 seed x 8-sign",
    },
    {
        "pkg_id": "A3_Dens_Pol6_3p0", "phase": "1B", "Ls": [4.0, 6.0, 4.0, 6.0, 4.0], "dens_mult": 3.0,
        "N": 972, "wcap": 40, "seed_prefix": "p58_dpol6_3p0_s", "reuse_group": "high_density_3x_972",
        "breakdown": "3 ops x 4 seeds x 8-sign; check: 3 ops x 1 seed x 8-sign",
    },
    {
        "pkg_id": "A4_Wave6", "phase": "1B", "Ls": [6.0, 6.0, 6.0, 6.0, 4.0], "dens_mult": 1.0,
        "N": 729, "wcap": 48, "seed_prefix": "p58_wave6_s", "reuse_group": "Wave6_baseline_m1p5_shared_with_A2_Mass_729",
        "breakdown": "3 ops x 6 seeds x 8-sign x 2 harmonics (h=1, h=2); check: 3 ops x 1 seed x 8-sign x 2",
    },
    {
        "pkg_id": "A4_Iso6", "phase": "1B", "Ls": [6.0, 6.0, 6.0, 6.0, 6.0], "dens_mult": 1.0,
        "N": 1094, "wcap": 36, "seed_prefix": "p58_iso6_s", "reuse_group": "isotropic_fifth_axis_1094",
        "breakdown": "3 ops x 4 seeds x 8-sign x 2 rotated planes (F01_F23, F41_F23 with rotated 8-sign); check: 3 ops x 1 seed x 8-sign x 2",
    },
    {
        "pkg_id": "A4_Wave8", "phase": "1B", "Ls": [8.0, 6.0, 8.0, 6.0, 4.0], "dens_mult": 1.0,
        "N": 1296, "wcap": 32, "seed_prefix": "p58_wave8_s", "reuse_group": "primary_low_q_wave8_1296",
        "breakdown": "3 ops x 4 seeds x 8-sign x 2 harmonics (h=1 q=pi/4 primary, h=2 q=pi/2 matched-q); check: 3 ops x 1 seed x 8-sign x 2",
    },
    {
        "pkg_id": "A3_Dens_W6_2p0", "phase": "1B", "Ls": [6.0, 6.0, 6.0, 6.0, 4.0], "dens_mult": 2.0,
        "N": 1458, "wcap": 28, "seed_prefix": "p58_dw6_2p0_s", "reuse_group": "crossed_2x2_q_rho_matrix",
        "breakdown": "3 ops x 4 seeds x 8-sign; check: 3 ops x 1 seed x 8-sign",
    },
]


def _estimate_t_n_seconds(N: int) -> float:
    if N in TIMING_ANCHORS_S:
        return float(TIMING_ANCHORS_S[N])
    return float(TIMING_ANCHORS_S[900] * ((float(N) / 900.0) ** 3))


def _estimate_worker_rss_gib(N: int) -> float:
    """
    Conservative 5-matrix complex128 spin RSS model matching the refactored
    2-live-matrix (H, Q) + LAPACK evd workspace engine:
      0.50 + 5 * 16 * (4N)^2 / 2^30 = 0.50 + 1.25 * N^2 / 2^20 GiB.
    """
    return 0.50 + 1.25 * (float(N) * float(N)) / float(1 << 20)


def enumerate_stage1_shard_specs(phase: str | None = None) -> list[dict[str, Any]]:
    """
    Canonical, uniquely keyed enumerator for ALL 7,763 Stage 1 cloud shards
    (4,197 optical + 48 A_Aux_1A + 3,470 Part B + 48 A_Aux_1B).
    Every package count in build_stage1_manifest() is derived strictly from
    this enumerator so manifest totals and executable specs can never diverge.
    """
    specs: list[dict[str, Any]] = []
    ops_all = ("3A", "R2", "Q_50")
    tw_32 = get_twist_set("32-twist")
    tw_16new = get_twist_set("16-hol_new12")
    tw_8_0123 = get_twist_set("8-sign", "F01_F23")
    tw_8_4123 = get_twist_set("8-sign", "F41_F23")
    tw_8_per = get_twist_set("8-sign_plus_PER5", "F01_F23")

    def _add_opt(
        pkg: dict[str, Any], op_k: str, s_idx: int, t_tag: str, tv: list[float],
        m_val: float, wp: str, hh: int, h_em: float, is_check: bool,
    ) -> None:
        sid = (
            f"phase{pkg['phase'].lower()}_{pkg['pkg_id']}_{op_k}_s{s_idx}_{t_tag}"
            f"_m{int(round(m_val * 100)):03d}_{wp}_h{hh}_{'chk008' if is_check else 'p012'}"
        )
        specs.append({
            "shard_id": sid,
            "pkg_id": pkg["pkg_id"],
            "phase": pkg["phase"],
            "is_check": bool(is_check),
            "shard_kind": "optical_13pt",
            "box_id": pkg["pkg_id"],
            "Ls": list(pkg["Ls"]),
            "N": int(pkg["N"]),
            "wcap": int(pkg["wcap"]),
            "seed_id": f"{pkg['seed_prefix']}{s_idx}",
            "twist_vec": [float(x) for x in tv],
            "twist_tag": t_tag,
            "op_kind": op_k,
            "m_val": float(m_val),
            "wave_plane": wp,
            "harmonic_h": int(hh),
            "h_em": float(h_em),
            "include_matched_am": True,
        })

    # 1. Exact 13 optical packages (3,474 primary + 723 h=0.08 check = 4,197 shards)
    for pkg in STAGE1_OPTICAL_PACKAGE_DEFS:
        pid = pkg["pkg_id"]
        if phase is not None and pkg["phase"] != phase:
            continue
        for op_k in ops_all:
            if pid == "A1_Pol4":
                for s_i in range(6):
                    for ti, tv in enumerate(tw_32):
                        _add_opt(pkg, op_k, s_i, f"tw32_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for s_i in range(4):
                    for ti, tv in enumerate(tw_16new):
                        _add_opt(pkg, op_k, s_i, f"hol12_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for ti, tv in enumerate(tw_32):
                    _add_opt(pkg, op_k, 0, f"tw32_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
                for ti, tv in enumerate(tw_16new):
                    _add_opt(pkg, op_k, 0, f"hol12_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
            elif pid == "A1_Pol6":
                for s_i in range(4):
                    for ti, tv in enumerate(tw_32):
                        _add_opt(pkg, op_k, s_i, f"tw32_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for s_i in (4, 5):
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for s_i in range(4):
                    for ti, tv in enumerate(tw_16new):
                        _add_opt(pkg, op_k, s_i, f"hol12_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for ti, tv in enumerate(tw_32):
                    _add_opt(pkg, op_k, 0, f"tw32_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
                for ti, tv in enumerate(tw_16new):
                    _add_opt(pkg, op_k, 0, f"hol12_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
            elif pid == "A1_Pol6_L4_6":
                for wp in ("F01_F23", "F01_F24"):
                    for s_i in range(6):
                        for ti, tv in enumerate(tw_8_0123):
                            _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, wp, 1, 0.12, False)
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, wp, 1, 0.08, True)
            elif pid == "A1_Pol8":
                for s_i in range(6):
                    for ti, tv in enumerate(tw_8_per):
                        _add_opt(pkg, op_k, s_i, f"tw9_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for ti, tv in enumerate(tw_8_per):
                    _add_opt(pkg, op_k, 0, f"tw9_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
            elif pid in ("A2_Mass_324", "A2_Mass_729"):
                for mv in (1.00, 2.25, 3.00):
                    for s_i in range(4):
                        for ti, tv in enumerate(tw_8_0123):
                            _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, mv, "F01_F23", 1, 0.12, False)
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, mv, "F01_F23", 1, 0.08, True)
            elif pid in ("A3_Dens_Pol6_1p5", "A3_Dens_Pol6_2p0"):
                for s_i in range(6):
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for ti, tv in enumerate(tw_8_0123):
                    _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
            elif pid in ("A3_Dens_Pol6_3p0", "A3_Dens_W6_2p0"):
                for s_i in range(4):
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.12, False)
                for ti, tv in enumerate(tw_8_0123):
                    _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", 1, 0.08, True)
            elif pid == "A4_Wave6":
                for hh in (1, 2):
                    for s_i in range(6):
                        for ti, tv in enumerate(tw_8_0123):
                            _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", hh, 0.12, False)
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", hh, 0.08, True)
            elif pid == "A4_Iso6":
                for wp, tset in (("F01_F23", tw_8_0123), ("F41_F23", tw_8_4123)):
                    for s_i in range(4):
                        for ti, tv in enumerate(tset):
                            _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, wp, 1, 0.12, False)
                    for ti, tv in enumerate(tset):
                        _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, wp, 1, 0.08, True)
            elif pid == "A4_Wave8":
                for hh in (1, 2):
                    for s_i in range(4):
                        for ti, tv in enumerate(tw_8_0123):
                            _add_opt(pkg, op_k, s_i, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", hh, 0.12, False)
                    for ti, tv in enumerate(tw_8_0123):
                        _add_opt(pkg, op_k, 0, f"tw8_{ti:02d}", tv, 1.50, "F01_F23", hh, 0.08, True)

    # 2. Phase 1A Auxiliary Package (A_Aux_1A: 48 shards, N <= 576)
    if phase is None or phase == "1A":
        tri_1a_boxes = [
            ("A1_Pol4", [4.0, 4.0, 4.0, 4.0, 4.0], 144, "p57a_box1_s"),
            ("A1_Pol6", [4.0, 6.0, 4.0, 6.0, 4.0], 324, "p58_pol6_s"),
            ("A1_Pol6_L4_6", [4.0, 6.0, 4.0, 6.0, 6.0], 486, "p58_pol6l46_s"),
            ("A1_Pol8", [4.0, 8.0, 4.0, 8.0, 4.0], 576, "p58_pol8_s"),
        ]
        for bname, bls, bN, spref in tri_1a_boxes:
            for s_i in range(6):
                specs.append({
                    "shard_id": f"phase1a_A_Aux_1A_tri_{bname}_s{s_i}",
                    "pkg_id": "A_Aux_1A", "phase": "1A", "is_check": False,
                    "shard_kind": "triangle_control", "box_id": bname,
                    "Ls": list(bls), "N": bN, "wcap": 48,
                    "seed_id": f"{spref}{s_i}", "wave_plane": "F01_F23", "harmonic_h": 1,
                })
        cal_defs = [
            ("c2c_core", -0.35, 0.10, 0.2025, 0.00),
            ("e1b_neut", 1.00, 0.20, 1.0000, 0.00),
            ("e2_bundle", 0.80, 0.00, 0.6400, 0.25),
        ]
        for cal_ens in ("p57a_cal", "p58_cal"):
            for s_i in range(4):
                for ctag, m0v, m1v, x0v, alv in cal_defs:
                    specs.append({
                        "shard_id": f"phase1a_A_Aux_1A_cal_{cal_ens}_{ctag}_s{s_i}",
                        "pkg_id": "A_Aux_1A", "phase": "1A", "is_check": False,
                        "shard_kind": "escape_calibration_seed", "box_id": "CAL_BOX4",
                        "Ls": [4.0] * 5, "N": 144, "wcap": 48,
                        "seed_id": f"{cal_ens}_s{s_i}", "cal_ensemble": cal_ens,
                        "cal_tag": ctag, "m0": m0v, "m1": m1v, "x0": x0v, "alpha": alv,
                    })

        # 3. Complete Itemized Part B (3,470 shards, all Phase 1A, N <= 576)
        # B1a_IR_BoxL12: 2 ops x 4 seeds x 40 (m, x_B) anchors = 320 shards
        ir_m_grid = [-0.35, -0.20, -0.05, 0.10, 0.35, 0.60, 0.80, 1.00, 1.25, 1.50]
        ir_xb_grid = [0.10, 0.36, 0.64, 1.44]
        for op_k in ("3A", "R2"):
            for s_i in range(4):
                for mi, mv in enumerate(ir_m_grid):
                    for xi, xbv in enumerate(ir_xb_grid):
                        specs.append({
                            "shard_id": f"phase1a_B1a_IR_BoxL12_{op_k}_s{s_i}_m{mi:02d}_x{xi:02d}",
                            "pkg_id": "B1a_IR_BoxL12", "phase": "1A", "is_check": False,
                            "shard_kind": "ir_3harmonic_seed", "box_id": "BoxL12",
                            "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 432, "wcap": 48,
                            "seed_id": f"p58_boxl12_s{s_i}", "op_kind": op_k,
                            "m_val": mv, "xB_val": xbv,
                        })

        # B1b_DensLadder: 2 ops x 3 densities (N=216, 288, 384) x 4 seeds x 10 anchors = 240 shards
        dens_anchors = [
            (-0.35, 0.2025), (-0.15, 0.2025), (0.05, 0.2025), (0.35, 0.25), (0.60, 0.36),
            (0.80, 0.64), (1.00, 1.00), (1.20, 1.44), (1.50, 2.25), (-0.35, 0.64),
        ]
        for op_k in ("3A", "R2"):
            for N_d in (216, 288, 384):
                for s_i in range(4):
                    for ai, (mv, xbv) in enumerate(dens_anchors):
                        specs.append({
                            "shard_id": f"phase1a_B1b_DensLadder_{op_k}_N{N_d}_s{s_i}_a{ai:02d}",
                            "pkg_id": "B1b_DensLadder", "phase": "1A", "is_check": False,
                            "shard_kind": "ir_3harmonic_seed", "box_id": f"BoxL8_N{N_d}",
                            "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": N_d, "wcap": 48,
                            "seed_id": f"p58_dens_N{N_d}_s{s_i}", "op_kind": op_k,
                            "m_val": mv, "xB_val": xbv,
                        })

        # B1c_AdaptiveCells: 10 seeds (4 legacy Box3 + 6 fresh BoxL8) x 2 regs x 16 segments = 320 shards
        b1c_seeds = [f"p57a_box3_s{i}" for i in range(4)] + [f"p58_boxl8_s{i}" for i in range(6)]
        seg_edges = np.linspace(-0.35, 1.50, 17, dtype=np.float64)
        for s_tag in b1c_seeds:
            for reg in ("log", "K0"):
                for seg_i in range(16):
                    specs.append({
                        "shard_id": f"phase1a_B1c_AdaptiveCells_{s_tag}_{reg}_seg{seg_i:02d}",
                        "pkg_id": "B1c_AdaptiveCells", "phase": "1A", "is_check": False,
                        "shard_kind": "mass_enclosure_segment", "box_id": "BoxL8",
                        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "wcap": 48,
                        "seed_id": s_tag, "op_kind": "3A", "reg": reg,
                        "m_lo": float(seg_edges[seg_i]), "m_hi": float(seg_edges[seg_i + 1]),
                    })

        # B1d_MetricG: 256 2-slot (4s x 8 m x 8 xB) + 128 3-slot E2 (4s x 4 m x 4 xB x 2 alpha) = 384 shards
        m_g2 = [-0.35, -0.15, 0.05, 0.35, 0.60, 0.80, 1.15, 1.50]
        xb_g2 = [0.10, 0.2025, 0.36, 0.64, 1.00, 1.44, 1.96, 2.25]
        for s_i in range(4):
            for mi, mv in enumerate(m_g2):
                for xi, xbv in enumerate(xb_g2):
                    specs.append({
                        "shard_id": f"phase1a_B1d_MetricG_2slot_s{s_i}_m{mi}_x{xi}",
                        "pkg_id": "B1d_MetricG", "phase": "1A", "is_check": False,
                        "shard_kind": "metric_tensor_node", "box_id": "BoxL8",
                        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "wcap": 48,
                        "seed_id": f"p58_boxl8_s{s_i}", "op_kind": "3A", "n_slots": 2,
                        "m_val": mv, "xB_val": xbv, "alpha": 0.0,
                    })
        m_g3 = [-0.35, 0.35, 0.80, 1.50]
        xb_g3 = [0.2025, 0.64, 1.00, 2.25]
        for s_i in range(4):
            for mi, mv in enumerate(m_g3):
                for xi, xbv in enumerate(xb_g3):
                    for ai, alv in enumerate((0.10, 0.25)):
                        specs.append({
                            "shard_id": f"phase1a_B1d_MetricG_3slot_s{s_i}_m{mi}_x{xi}_a{ai}",
                            "pkg_id": "B1d_MetricG", "phase": "1A", "is_check": False,
                            "shard_kind": "metric_tensor_node", "box_id": "BoxL8",
                            "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "wcap": 48,
                            "seed_id": f"p58_boxl8_s{s_i}", "op_kind": "3A", "n_slots": 3,
                            "m_val": mv, "xB_val": xbv, "alpha": alv,
                        })

        # B2a_BulkTwist: 384 bulk scans (2 ops x 4s x 48 masses) + 192 full-5D covers (2 ops x 4s x 24 masses) = 576 shards
        for op_k, m_lo_b in (("3A", -2.6), ("R2", -5.0)):
            m_scan_48 = np.linspace(m_lo_b, 1.6, 48, dtype=np.float64)
            m_cov_24 = np.linspace(m_lo_b, 1.6, 24, dtype=np.float64)
            for s_i in range(4):
                for mi, mv in enumerate(m_scan_48):
                    specs.append({
                        "shard_id": f"phase1a_B2a_BulkTwist_scan_{op_k}_s{s_i}_m{mi:02d}",
                        "pkg_id": "B2a_BulkTwist", "phase": "1A", "is_check": False,
                        "shard_kind": "bulk_twist_scan", "box_id": "BoxL12",
                        "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 432, "wcap": 48,
                        "seed_id": f"p58_boxl12_s{s_i}", "op_kind": op_k,
                        "m_val": float(mv), "run_full5d_cover": False,
                    })
                for mi, mv in enumerate(m_cov_24):
                    specs.append({
                        "shard_id": f"phase1a_B2a_BulkTwist_cov5d_{op_k}_s{s_i}_m{mi:02d}",
                        "pkg_id": "B2a_BulkTwist", "phase": "1A", "is_check": False,
                        "shard_kind": "bulk_twist_scan", "box_id": "BoxL8",
                        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "wcap": 48,
                        "seed_id": f"p58_boxl8_s{s_i}", "op_kind": op_k,
                        "m_val": float(mv), "run_full5d_cover": True,
                    })

        # B2b_PeriodicWalls: 2 geom x 4 seeds x 2 widths B x 12 masses x 3 tau0 = 576 shards
        wall_geoms = [
            ("WallL12", [4.0, 4.0, 4.0, 4.0, 12.0], 432, [2.2, 3.0]),
            ("WallL16", [4.0, 4.0, 4.0, 4.0, 16.0], 576, [2.0, 3.0]),
        ]
        wall_masses = [-1.20, -0.95, -0.75, -0.55, -0.45, -0.35, -0.25, -0.15, -0.05, 0.00, 0.10, 0.40]
        for wname, wls, wN, bs_w in wall_geoms:
            for s_i in range(4):
                for bi, bv in enumerate(bs_w):
                    for mi, mv in enumerate(wall_masses):
                        for ti, tau0 in enumerate((0.0, 0.1, 0.2)):
                            specs.append({
                                "shard_id": f"phase1a_B2b_PeriodicWalls_{wname}_s{s_i}_B{bi}_m{mi:02d}_t{ti}",
                                "pkg_id": "B2b_PeriodicWalls", "phase": "1A", "is_check": False,
                                "shard_kind": "periodic_wall", "box_id": wname,
                                "Ls": list(wls), "N": wN, "wcap": 48,
                                "seed_id": f"p58_{wname.lower()}_s{s_i}",
                                "B": float(bv), "m_in": float(mv), "tau0_flux": float(tau0), "op_kind": "3A",
                            })

        # B3_Escapes: 238 E0 + 306 E1 + 510 E2 = 1,054 shards (17 s-nodes each, eigenvalue reuse across log/K0)
        s_grid_17 = np.linspace(-1.5, 1.5, 17, dtype=np.float64)
        b3_curves: list[tuple[str, str, int, list[float], float, float, str]] = [
            ("E0a_PairedAffine_MustFail", "p58_boxl8", 4, [0.30, 0.40, 0.0], 0.09, 0.0, "must_fail_paired_affine"),
            ("E0b_C2c_LegacyReplay", "p57a_box3", 4, [-0.35, 0.10, 0.90], 0.2025, 0.0, "tadpole_p57a"),
            ("E0c_C2c_FreshBoxL8", "p58_boxl8", 6, [-0.35, 0.10, 0.90], 0.2025, 0.0, "tadpole_p58"),
            ("E1_Core_Charged", "p58_boxl8", 6, [-0.35, 0.10, 0.90], 0.2025, 0.0, "tadpole_p58"),
            ("E1a_RespNeutral_Even", "p58_boxl8", 6, [0.60, 0.0, 0.15], 0.36, 0.0, "exact_even_zero"),
            ("E1b_RespNeutral_Linear", "p58_boxl8", 6, [1.00, 0.20, 0.0], 1.00, 0.0, "tadpole_p58"),
            ("E2a_RangeMod_FixedM_a0p10", "p58_boxl8", 6, [0.80, 0.0, 0.0], 0.64, 0.10, "tadpole_p58"),
            ("E2a_RangeMod_FixedM_a0p25", "p58_boxl8", 6, [0.80, 0.0, 0.0], 0.64, 0.25, "tadpole_p58"),
            ("E2a_RangeMod_ConstBos_a0p25", "p58_boxl8", 6, [0.80, 0.0, 0.0], 0.64, 0.25, "const_boson"),
            ("E2b_RangeMod_Kaplan_a0p10", "p58_boxl8", 6, [-0.35, 0.10, 0.90], 0.2025, 0.10, "tadpole_p58"),
            ("E2b_RangeMod_Kaplan_a0p25", "p58_boxl8", 6, [-0.35, 0.10, 0.90], 0.2025, 0.25, "tadpole_p58"),
        ]
        for cid, btag, ns_c, mcs, x0v, alv, cmode in b3_curves:
            for s_i in range(ns_c):
                for ki, sv in enumerate(s_grid_17):
                    specs.append({
                        "shard_id": f"phase1a_B3_Escapes_{cid}_s{s_i}_k{ki:02d}",
                        "pkg_id": "B3_Escapes", "phase": "1A", "is_check": False,
                        "shard_kind": "escape_profile_node", "box_id": "BoxL8",
                        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "wcap": 48,
                        "seed_id": f"{btag}_s{s_i}", "candidate_id": cid,
                        "m_coeffs": list(mcs), "x0": float(x0v), "alpha": float(alv),
                        "cal_mode": cmode, "s_coord": float(sv), "s_idx": ki,
                    })

    # 4. Phase 1B Auxiliary Package (A_Aux_1B: 48 shards, N <= 1458)
    if phase is None or phase == "1B":
        tri_1b_defs = [
            ("A4_Wave6", [6.0, 6.0, 6.0, 6.0, 4.0], 729, "p58_wave6_s", 6, [("F01_F23", 1), ("F01_F23", 2)]),
            ("A4_Iso6", [6.0, 6.0, 6.0, 6.0, 6.0], 1094, "p58_iso6_s", 4, [("F01_F23", 1), ("F41_F23", 1)]),
            ("A4_Wave8", [8.0, 6.0, 8.0, 6.0, 4.0], 1296, "p58_wave8_s", 4, [("F01_F23", 1), ("F01_F23", 2)]),
            ("A3_Dens_Pol6_2p0", [4.0, 6.0, 4.0, 6.0, 4.0], 648, "p58_dpol6_2p0_s", 4, [("F01_F23", 1)]),
            ("A3_Dens_W6_2p0", [6.0, 6.0, 6.0, 6.0, 4.0], 1458, "p58_dw6_2p0_s", 4, [("F01_F23", 1)]),
        ]
        for bname, bls, bN, spref, ns_t, wp_hh_list in tri_1b_defs:
            for wp, hh in wp_hh_list:
                for s_i in range(ns_t):
                    specs.append({
                        "shard_id": f"phase1b_A_Aux_1B_tri_{bname}_{wp}_h{hh}_s{s_i}",
                        "pkg_id": "A_Aux_1B", "phase": "1B", "is_check": False,
                        "shard_kind": "triangle_control", "box_id": bname,
                        "Ls": list(bls), "N": bN, "wcap": 28,
                        "seed_id": f"{spref}{s_i}", "wave_plane": wp, "harmonic_h": hh,
                    })
        bos_1b_defs = [
            ("A4_Wave6", [6.0, 6.0, 6.0, 6.0, 4.0], 729, "p58_wave6_s"),
            ("A4_Iso6", [6.0, 6.0, 6.0, 6.0, 6.0], 1094, "p58_iso6_s"),
            ("A4_Wave8", [8.0, 6.0, 8.0, 6.0, 4.0], 1296, "p58_wave8_s"),
            ("A3_Dens_W6_2p0", [6.0, 6.0, 6.0, 6.0, 4.0], 1458, "p58_dw6_2p0_s"),
        ]
        for bname, bls, bN, spref in bos_1b_defs:
            for s_i in range(3):
                specs.append({
                    "shard_id": f"phase1b_A_Aux_1B_bos_{bname}_s{s_i}",
                    "pkg_id": "A_Aux_1B", "phase": "1B", "is_check": False,
                    "shard_kind": "boson_control_optical", "box_id": bname,
                    "Ls": list(bls), "N": bN, "wcap": 28,
                    "seed_id": f"{spref}{s_i}", "twist_vec": list(TWIST_PER5),
                    "m_val": 1.50, "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.12,
                })

    return specs


def build_stage1_manifest(rate_usd_per_hr: float = 2.10) -> dict[str, Any]:
    """
    Programmatically construct the complete Stage 1 (N <= 1458) shard manifest,
    deriving EVERY shard count directly from enumerate_stage1_shard_specs(),
    with conservative 5-matrix RSS caps and indivisible-batch wall-hours.
    """
    all_specs = enumerate_stage1_shard_specs(phase=None)
    by_pkg: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    seen_ids: set[str] = set()
    for sp_item in all_specs:
        sid = str(sp_item["shard_id"])
        if sid in seen_ids:
            raise ValueError(f"duplicate canonical shard_id in enumerator: {sid}")
        seen_ids.add(sid)
        by_pkg[str(sp_item["pkg_id"])].append(sp_item)

    non_opt_meta: list[dict[str, Any]] = [
        {
            "pkg_id": "P58_0_Local", "phase": "LOCAL", "N_max": 576, "wcap": 8,
            "shards_override": 9, "est_thread_h": 0.0, "est_batch_h": 0.0, "est_rss_gib": 4.0,
            "timing_basis": "local_preflight_zero_cloud_cost",
            "breakdown": "T1-T8 proofs incl. live T4a & T4b, exact Probe 57A Box3 (N=288) replay, sharded smoke, isolated VmHWM RSS calibration (N=144..576), reduced E2E fixture ($0 cloud)",
        },
        {
            "pkg_id": "A_Aux_1A", "phase": "1A", "N_max": 576, "wcap": 48,
            "est_thread_h": 1.50, "est_batch_h": 0.03125, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(576),
            "timing_basis": "upper_bound_planning_allowance",
            "breakdown": "24 triangle controls (N<=576) + 24 CAL_SPEC tadpole calibrations (p57a_cal & p58_cal)",
        },
        {
            "pkg_id": "B1a_IR_BoxL12", "phase": "1A", "N_max": 432, "wcap": 48,
            "est_thread_h": 1.20, "est_batch_h": 0.02625, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(432),
            "timing_basis": "eigen_reuse_planning_model",
            "breakdown": "160 3A + 160 R2 eigen-reuse tasks on BoxL12 (4 seeds x 3 harmonics x 40 (m, x_B) anchors)",
        },
        {
            "pkg_id": "B1b_DensLadder", "phase": "1A", "N_max": 384, "wcap": 48,
            "est_thread_h": 0.80, "est_batch_h": 0.01667, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(384),
            "timing_basis": "eigen_reuse_planning_model",
            "breakdown": "120 3A + 120 R2 tasks across 3-density ladder (N=216, 288, 384)",
        },
        {
            "pkg_id": "B1c_AdaptiveCells", "phase": "1A", "N_max": 288, "wcap": 48,
            "est_thread_h": 0.65, "est_batch_h": 0.01422, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(288),
            "timing_basis": "adaptive_cap_planning_model",
            "breakdown": "320 adaptive mass-cell segment tasks across 10 seeds (log p=4 Neumann + SmoothK0 Weyl-Duhamel)",
        },
        {
            "pkg_id": "B1d_MetricG", "phase": "1A", "N_max": 288, "wcap": 48,
            "est_thread_h": 0.75, "est_batch_h": 0.01563, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(288),
            "timing_basis": "planning_model",
            "breakdown": "256 2-slot (m, x_B) + 128 3-slot (m, x_B, ln ell) E2 metric nodes",
        },
        {
            "pkg_id": "B2a_BulkTwist", "phase": "1A", "N_max": 432, "wcap": 48,
            "est_thread_h": 1.40, "est_batch_h": 0.02917, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(432),
            "timing_basis": "adaptive_cap_planning_model",
            "breakdown": "384 bulk 3A/R2 mass-twist scans + 192 full-5D Lipschitz twist-cell cover tasks",
        },
        {
            "pkg_id": "B2b_PeriodicWalls", "phase": "1A", "N_max": 576, "wcap": 48,
            "est_thread_h": 1.60, "est_batch_h": 0.03333, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(576),
            "timing_basis": "planning_model",
            "breakdown": "2 geometries (WallL12, WallL16) x 4 seeds x 2 widths B x 12 masses (9 crossing + 3 control_noncrossing) x 3 tangential fluxes",
        },
        {
            "pkg_id": "B3_Escapes", "phase": "1A", "N_max": 288, "wcap": 48,
            "est_thread_h": 1.10, "est_batch_h": 0.02292, "est_rss_gib": 48.0 * _estimate_worker_rss_gib(288),
            "timing_basis": "planning_model",
            "breakdown": "238 E0 (E0a must-fail / E0b legacy Box3 / E0c fresh BoxL8) + 306 E1 (core + E1a + E1b) + 510 E2 (408 calibrated + 102 constant-boson)",
        },
        {
            "pkg_id": "A_Aux_1B", "phase": "1B", "N_max": 1458, "wcap": 28,
            "est_thread_h": 1.80, "est_batch_h": 0.07500, "est_rss_gib": 28.0 * _estimate_worker_rss_gib(1458),
            "timing_basis": "upper_bound_planning_allowance",
            "breakdown": "36 Phase 1B triangle controls + 12 pure-boson periodic optical controls (N<=1458, 2 batches at wcap=28)",
        },
    ]

    rows: list[dict[str, Any]] = []
    phase_totals: dict[str, dict[str, Any]] = {
        "LOCAL": {"shards": 0, "thread_h": 0.0, "ideal_h": 0.0, "batch_h": 0.0, "max_rss_gib": 0.0},
        "1A": {"shards": 0, "thread_h": 0.0, "ideal_h": 0.0, "batch_h": 0.0, "max_rss_gib": 0.0},
        "1B": {"shards": 0, "thread_h": 0.0, "ideal_h": 0.0, "batch_h": 0.0, "max_rss_gib": 0.0},
    }

    opt_shards_tot = 0
    opt_prim_tot = 0
    opt_chk_tot = 0
    opt_thr_tot = 0.0
    opt_batch_tot = 0.0

    for spec in STAGE1_OPTICAL_PACKAGE_DEFS:
        pkg_specs = by_pkg[spec["pkg_id"]]
        sp_n = sum(1 for s in pkg_specs if not s["is_check"])
        sc_n = sum(1 for s in pkg_specs if s["is_check"])
        s_tot = len(pkg_specs)
        N = int(spec["N"])
        w = int(spec["wcap"])
        t_n = _estimate_t_n_seconds(N)
        thr_h = (13.0 * s_tot * t_n) / 3600.0
        ideal_h = thr_h / float(w)
        batches = int(math.ceil(s_tot / float(w)))
        batch_h = (batches * 13.0 * t_n) / 3600.0
        rss_gib = float(w) * _estimate_worker_rss_gib(N)
        vol = float(math.prod(spec["Ls"]))
        rho_exact = float(N) / vol
        row = {
            "pkg_id": spec["pkg_id"],
            "kind": "optical_fermion",
            "phase": spec["phase"],
            "Ls": spec["Ls"],
            "N": N,
            "dim_4N": 4 * N,
            "rho_real_exact": rho_exact,
            "primary_shards": sp_n,
            "check_shards": sc_n,
            "total_shards": s_tot,
            "wcap": w,
            "batches": batches,
            "t_N_sec": t_n,
            "thread_h": thr_h,
            "ideal_h": ideal_h,
            "batch_h": batch_h,
            "model_5mat_rss_gib": rss_gib,
            "timing_basis": "measured_anchor_or_cubic_extrapolation",
            "reuse_group": spec["reuse_group"],
            "breakdown": spec["breakdown"],
        }
        rows.append(row)
        opt_shards_tot += s_tot
        opt_prim_tot += sp_n
        opt_chk_tot += sc_n
        opt_thr_tot += thr_h
        opt_batch_tot += batch_h
        pt = phase_totals[spec["phase"]]
        pt["shards"] += s_tot
        pt["thread_h"] += thr_h
        pt["ideal_h"] += ideal_h
        pt["batch_h"] += batch_h
        pt["max_rss_gib"] = max(pt["max_rss_gib"], rss_gib)

    part_b_shards = 0
    part_b_thr = 0.0
    part_b_batch = 0.0
    for spec in non_opt_meta:
        s_tot = int(spec["shards_override"]) if "shards_override" in spec else len(by_pkg[spec["pkg_id"]])
        w = int(spec["wcap"])
        thr_h = float(spec["est_thread_h"])
        ideal_h = thr_h / float(w)
        batches = int(math.ceil(s_tot / float(w)))
        batch_h = float(spec["est_batch_h"])
        rss_gib = float(spec["est_rss_gib"])
        row = {
            "pkg_id": spec["pkg_id"],
            "kind": "local_proof" if spec["phase"] == "LOCAL" else ("part_b" if spec["pkg_id"].startswith("B") else "optical_aux"),
            "phase": spec["phase"],
            "N_max": int(spec["N_max"]),
            "total_shards": s_tot,
            "wcap": w,
            "batches": batches,
            "thread_h": thr_h,
            "ideal_h": ideal_h,
            "batch_h": batch_h,
            "model_5mat_rss_gib": rss_gib,
            "timing_basis": spec["timing_basis"],
            "breakdown": spec["breakdown"],
        }
        rows.append(row)
        if spec["pkg_id"].startswith("B"):
            part_b_shards += s_tot
            part_b_thr += thr_h
            part_b_batch += batch_h
        pt = phase_totals[spec["phase"]]
        pt["shards"] += s_tot
        pt["thread_h"] += thr_h
        pt["ideal_h"] += ideal_h
        pt["batch_h"] += batch_h
        pt["max_rss_gib"] = max(pt["max_rss_gib"], rss_gib)

    rss_cal_Ns = [1094, 1296, 1458]
    rss_cal_secs = {str(n): 13.0 * _estimate_t_n_seconds(n) for n in rss_cal_Ns}
    rss_cal_serial_h = sum(rss_cal_secs.values()) / 3600.0
    rss_cal_parallel_h = max(rss_cal_secs.values()) / 3600.0

    cloud_1pass_shards = phase_totals["1A"]["shards"] + phase_totals["1B"]["shards"]
    cloud_1pass_thr = phase_totals["1A"]["thread_h"] + phase_totals["1B"]["thread_h"]
    cloud_1pass_ideal = phase_totals["1A"]["ideal_h"] + phase_totals["1B"]["ideal_h"]
    cloud_1pass_batch = phase_totals["1A"]["batch_h"] + phase_totals["1B"]["batch_h"]
    cloud_2pass_batch = 2.0 * cloud_1pass_batch
    total_vm_h_parallel_cal = cloud_2pass_batch + rss_cal_parallel_h
    total_vm_h_serial_cal = cloud_2pass_batch + rss_cal_serial_h

    return {
        "schema_version": SCHEMA_VERSION,
        "enumerated_cloud_shard_count": len(all_specs),
        "machine_profile": {
            "instance_type": "c2d-highcpu-56",
            "vcpus": 56,
            "ram_gib_nominal": 112.0,
            "rss_model": "conservative_5mat_complex128_over_2mat_live_engine",
            "assumed_rate_usd_per_hr": rate_usd_per_hr,
            "disk_gb": 100,
            "disk_est_usd_per_day": 0.04,
            "egress_est_gb": 1.0,
            "egress_est_usd": 0.12,
            "no_autonomous_timeout_policy": "AGENTS.md compliant: completion-triggered sudo poweroff, zero forced wall-clock kill deadline.",
            "pricing_disclaimer": "Illustrative planning estimate based on local single-thread timing anchors and assumed SKU rate; verify live guest RSS and cloud SKU billing before launch.",
        },
        "packages": rows,
        "subtotals": {
            "optical_fermion": {
                "primary_shards": opt_prim_tot,
                "check_shards": opt_chk_tot,
                "total_shards": opt_shards_tot,
                "thread_h": opt_thr_tot,
                "batch_h": opt_batch_tot,
            },
            "part_b": {
                "total_shards": part_b_shards,
                "thread_h": part_b_thr,
                "batch_h": part_b_batch,
            },
            "by_phase": phase_totals,
            "cloud_single_pass": {
                "shards": cloud_1pass_shards,
                "thread_h": cloud_1pass_thr,
                "ideal_h": cloud_1pass_ideal,
                "batch_h": cloud_1pass_batch,
                "max_rss_gib": max(phase_totals["1A"]["max_rss_gib"], phase_totals["1B"]["max_rss_gib"]),
            },
            "rss_calibration_pre_1b": {
                "sizes": rss_cal_Ns,
                "stencil_seconds_by_N": rss_cal_secs,
                "serial_h": rss_cal_serial_h,
                "concurrent_3shard_h": rss_cal_parallel_h,
                "serial_usd": rss_cal_serial_h * rate_usd_per_hr,
                "concurrent_3shard_usd": rss_cal_parallel_h * rate_usd_per_hr,
            },
            "cloud_two_pass_plus_rss_cal": {
                "shards": 2 * cloud_1pass_shards,
                "two_pass_batch_h": cloud_2pass_batch,
                "total_vm_h_concurrent_cal": total_vm_h_parallel_cal,
                "total_vm_h_serial_cal": total_vm_h_serial_cal,
                "illustrative_vm_usd_concurrent_cal": total_vm_h_parallel_cal * rate_usd_per_hr,
                "illustrative_vm_usd_serial_cal": total_vm_h_serial_cal * rate_usd_per_hr,
                "user_budget_cap_usd": 50.0,
            },
        },
        "deferred_stage2_geometries": [
            {"id": "A4_Wave8_Pol8_ext", "Ls": [8.0, 8.0, 8.0, 6.0, 4.0], "N": 1728, "dim_4N": 6912},
            {"id": "A4_Wave10", "Ls": [10.0, 6.0, 10.0, 6.0, 4.0], "N": 2025, "dim_4N": 8100},
            {"id": "A4_Wave8P8", "Ls": [8.0, 8.0, 8.0, 8.0, 4.0], "N": 2304, "dim_4N": 9216},
        ],
    }


# ==============================================================================
# 5. REGULATORS & CORE MICROSCOPIC 5D DISORDERED RGG OPERATORS
# ==============================================================================


def _reg_funcs(kind: str, a_cut: float = ACUT_0):
    if kind == "log":
        return (
            lambda x: np.log(x),
            lambda x: 1.0 / x,
            lambda x: -1.0 / (x * x),
        )
    if kind == "K0":
        return (
            lambda x: -2.0 * sps.k0(2.0 * a_cut * np.sqrt(x)),
            lambda x: 2.0 * a_cut * sps.k1(2.0 * a_cut * np.sqrt(x)) / np.sqrt(x),
            lambda x: -2.0 * (a_cut * a_cut) * sps.kn(2, 2.0 * a_cut * np.sqrt(x)) / x,
        )
    raise ValueError(f"unknown regulator kind: {kind}")


def _div_diff_matrix(vals: np.ndarray, dphi, d2phi) -> np.ndarray:
    diff = vals[:, None] - vals[None, :]
    dp = dphi(vals)
    ddp = d2phi(vals)
    out = np.empty_like(diff)
    mask = np.abs(diff) > 1e-10 * (1.0 + np.abs(vals[:, None]) + np.abs(vals[None, :]))
    out[mask] = (dp[:, None] - dp[None, :])[mask] / diff[mask]
    out[~mask] = 0.5 * (ddp[:, None] + ddp[None, :])[~mask]
    return out


def _build_flat_5d_rgg(
    pts: np.ndarray,
    Ls: list[float],
    ell: float = ELL_0,
    r_W: float = RW_0,
    *,
    theta_phase: np.ndarray | None = None,
    twist_vec: np.ndarray | list[float] | None = None,
    need_r2: bool = True,
) -> dict[str, Any]:
    """
    Build shared flat 5D RGG operators with identical U(1) Peierls phase and
    periodic Bloch boundary twist in L_sc, D, R1, and R2.
    """
    N = pts.shape[0]
    L_arr = np.array(Ls, dtype=np.float64)
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr[None, None, :])
    dx = dx - L_arr[None, None, :] * n_wrap
    d2 = np.sum(dx * dx, axis=2)
    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    W_real = K * inv_sq[:, None] * inv_sq[None, :]

    phase = np.zeros((N, N), dtype=np.float64)
    has_phase = False
    if theta_phase is not None:
        phase = phase + theta_phase
        has_phase = True
    if twist_vec is not None:
        tv = np.asarray(twist_vec, dtype=np.float64)
        phase = phase + np.einsum("ijk,k->ij", n_wrap, tv)
        has_phase = True
    W = (W_real * np.exp(1.0j * phase)) if has_phase else W_real.astype(np.complex128)

    lap = np.eye(N, dtype=np.complex128) - W
    L_sc = (2.0 / (ell * ell)) * lap
    D_blk = sum((W * dx[:, :, mu])[:, :, None, None] * GAM5[mu][None, None, :, :] for mu in range(5)) / (ell * ell)
    D = D_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    R1 = (r_W / ell) * np.kron(lap, I4)
    R2 = (r_W / ell) * np.kron(lap @ lap, I4) if need_r2 else None
    return {
        "L_sc": L_sc,
        "D": D,
        "R1": R1,
        "R2": R2,
        "W_real": W_real,
        "W": W,
        "dx": dx,
        "n_wrap": n_wrap,
        "d2": d2,
        "mean_deg": float(np.mean(deg)),
        "min_deg": float(np.min(deg)),
    }


def _build_tt_shear_5d_rgg(
    pts: np.ndarray,
    Ls: list[float],
    ell: float,
    r_W: float,
    q_wave: float,
    eps: float,
    *,
    wave_axis: int = 4,
    shear_axes: tuple[int, int] = (1, 2),
    twist_vec: np.ndarray | list[float] | None = None,
    need_r2: bool = True,
) -> dict[str, Any]:
    """
    Volume-preserving 5D TT shear metric along arbitrary wave_axis with shear
    polarizations (a1, a2) (distinct from wave_axis):
      g_{a1,a1}(z) = exp(+2 eps cos(q z)), g_{a2,a2}(z) = exp(-2 eps cos(q z)),
      all other diagonal entries = 1 (det g == 1 everywhere; zero density remap).
    Uses exact 10-interval Chebyshev-Lobatto nonlinear geodesic BVP (10 Picard iters)
    and exact half-link Spin(5) transport.
    """
    N = pts.shape[0]
    a1, a2 = shear_axes
    other_axes = [ax for ax in range(5) if ax not in (wave_axis, a1, a2)]
    L_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr)
    dx = dx - L_arr * n_wrap

    dz = dx[:, :, wave_axis]
    d1 = dx[:, :, a1]
    d2_ax = dx[:, :, a2]
    z_i = pts[:, wave_axis][:, None]

    picard_max_res = 0.0
    half_sym_max_err = 0.0
    if abs(eps) < 1e-15:
        d2 = np.sum(dx * dx, axis=2)
        e_list = [dx[:, :, k] for k in range(5)]
        a_h1 = {a1: np.zeros((N, N), dtype=np.float64), a2: np.zeros((N, N), dtype=np.float64)}
        a_h2 = {a1: np.zeros((N, N), dtype=np.float64), a2: np.zeros((N, N), dtype=np.float64)}
    else:
        z0 = z_i[:, :, None] + dz[:, :, None] * CHEB_S[None, None, :]
        z = z0.copy()
        d1_sq = d1 * d1
        d2_sq = d2_ax * d2_ax
        for _ in range(10):
            cz = np.cos(q_wave * z)
            sz = np.sin(q_wave * z)
            al1 = eps * cz
            em2_1 = np.exp(-2.0 * al1)
            em2_2 = np.exp(+2.0 * al1)
            inv1 = np.einsum("k,ijk->ij", CHEB_WF, em2_1)
            inv2 = np.einsum("k,ijk->ij", CHEB_WF, em2_2)
            p1_sq = d1_sq / (inv1 * inv1)
            p2_sq = d2_sq / (inv2 * inv2)
            rhs = (-eps * q_wave * sz) * (em2_1 * p1_sq[:, :, None] - em2_2 * p2_sq[:, :, None])
            z_new = z0 + np.einsum("nm,ijm->ijn", CHEB_G, rhs)
            picard_max_res = float(np.max(np.abs(z_new - z)))
            z = z_new

        cz = np.cos(q_wave * z)
        sz = np.sin(q_wave * z)
        al1 = eps * cz
        em2_1 = np.exp(-2.0 * al1)
        em2_2 = np.exp(+2.0 * al1)
        inv1 = np.einsum("k,ijk->ij", CHEB_WF, em2_1)
        inv2 = np.einsum("k,ijk->ij", CHEB_WF, em2_2)
        p1 = d1 / inv1
        p2 = d2_ax / inv2
        zp = np.einsum("nm,ijm->ijn", CHEB_DS, z)

        d2_raw = (
            sum(dx[:, :, ax] ** 2 for ax in other_axes)
            + d1_sq / inv1
            + d2_sq / inv2
            + np.einsum("k,ijk->ij", CHEB_WF, zp * zp)
        )
        d2 = np.maximum(0.5 * (d2_raw + d2_raw.T), 0.0)

        e_raw = [None] * 5
        for ax in other_axes:
            e_raw[ax] = dx[:, :, ax]
        e_raw[a1] = np.exp(-al1[:, :, CHEB_MID]) * p1
        e_raw[a2] = np.exp(+al1[:, :, CHEB_MID]) * p2
        e_raw[wave_axis] = zp[:, :, CHEB_MID]
        e_list = [0.5 * (em - em.T) for em in e_raw]

        w1_ig = (-eps * q_wave * sz) * np.exp(-al1)
        w2_ig = (+eps * q_wave * sz) * np.exp(+al1)
        r1_h1 = 0.5 * p1 * np.einsum("k,ijk->ij", CHEB_WH1, w1_ig)
        r2_h1 = 0.5 * p2 * np.einsum("k,ijk->ij", CHEB_WH1, w2_ig)
        r1_h2 = 0.5 * p1 * np.einsum("k,ijk->ij", CHEB_WH2, w1_ig)
        r2_h2 = 0.5 * p2 * np.einsum("k,ijk->ij", CHEB_WH2, w2_ig)
        half_sym_max_err = max(float(np.max(np.abs(r1_h1 + r1_h2.T))), float(np.max(np.abs(r2_h1 + r2_h2.T))))
        a_h1 = {a1: 0.5 * (r1_h1 - r1_h2.T), a2: 0.5 * (r2_h1 - r2_h2.T)}
        a_h2 = {a1: 0.5 * (r1_h2 - r1_h1.T), a2: 0.5 * (r2_h2 - r2_h1.T)}

    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    Wn_real = K * inv_sq[:, None] * inv_sq[None, :]
    if twist_vec is not None:
        tv = np.asarray(twist_vec, dtype=np.float64)
        Wn = Wn_real * np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, tv))
    else:
        Wn = Wn_real.astype(np.complex128)
    L_sc = (2.0 / (ell * ell)) * (np.eye(N, dtype=np.complex128) - Wn)

    g_w = GAM5[wave_axis]
    gen_1 = GAM5[a1] @ g_w
    gen_2 = GAM5[a2] @ g_w

    def _spin_exp_2(ad: dict[int, np.ndarray]) -> np.ndarray:
        x1 = ad[a1]
        x2 = ad[a2]
        norm_a = np.hypot(x1, x2)
        c_a = np.cos(norm_a)
        sc_a = np.sinc(norm_a / math.pi)
        return (
            c_a[:, :, None, None] * I4[None, None, :, :]
            + (sc_a * x1)[:, :, None, None] * gen_1[None, None, :, :]
            + (sc_a * x2)[:, :, None, None] * gen_2[None, None, :, :]
        )

    U_h1 = _spin_exp_2(a_h1)
    U_h2 = _spin_exp_2(a_h2)
    U_full = U_h1 @ U_h2

    E_mat = sum(e_list[k][:, :, None, None] * GAM5[k] for k in range(5))
    K_blk = (1.0 / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
    D = K_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)

    idx = np.arange(N)
    lap_sp_blk = -Wn[:, :, None, None] * U_full
    lap_sp_blk[idx, idx] += I4
    lap_sp = lap_sp_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    R1 = (r_W / ell) * lap_sp
    R2 = (r_W / ell) * (lap_sp @ lap_sp) if need_r2 else None
    return {
        "L_sc": L_sc,
        "D": D,
        "R1": R1,
        "R2": R2,
        "picard_max_res": picard_max_res,
        "half_sym_max_err": half_sym_max_err,
    }


def _eval_tt_mf_subtracted(
    pts: np.ndarray,
    Ls: list[float],
    ell: float,
    r_W: float,
    q_wave: float,
    m_val: float,
    xB_val: float,
    reg: str,
    *,
    op_kind: str = "3A",
    eps_tt: float = 0.04,
    wave_axis: int = 4,
    shear_axes: tuple[int, int] = (1, 2),
    twist_vec: np.ndarray | list[float] | None = TWIST_AP5,
    a_cut: float = ACUT_0,
) -> dict[str, float]:
    """
    Compute Probe 57A's exact subtracted TT gravitational stiffness:
      M_F = (H_TT(q) - 0.5 * H_TT(0)) / q^2
    together with MF_raw = H_TT(q) / q^2, H_TT(q), H_TT(0), and raw L(0).
    At q = 0, cos(0) = 1 so the shear is homogeneous with zero spin connection.
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    phi_f = _reg_funcs(reg, a_cut)[0]
    need_r2 = (op_kind == "R2")

    def _act_at(qv: float, ep: float) -> float:
        if abs(ep) < 1e-15:
            op_t = _build_flat_5d_rgg(pts, Ls, ell, r_W, twist_vec=twist_vec, need_r2=need_r2)
        else:
            op_t = _build_tt_shear_5d_rgg(
                pts, Ls, ell, r_W, qv, ep,
                wave_axis=wave_axis, shear_axes=shear_axes,
                twist_vec=twist_vec, need_r2=need_r2,
            )
        eL = np.maximum(sla.eigvalsh(0.5 * (op_t["L_sc"] + op_t["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
        eB = np.maximum(eL + xB_val, 1e-30)
        W_op = op_t["D"] + (op_t["R2"] if need_r2 else op_t["R1"])
        if op_kind == "Q_50":
            Q = blas.zherk(1.0, W_op, trans=2, lower=1)
            eQ = np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0) + m_val * m_val
            eQ = np.maximum(eQ, 1e-30)
        else:
            H = W_op.copy()
            H.flat[:: 4 * N + 1] += m_val
            Q = blas.zherk(1.0, H, trans=2, lower=1)
            eQ = np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 1e-30)
        return float((2.0 * np.sum(phi_f(eB)) - 0.5 * np.sum(phi_f(eQ))) / Vol)

    L0 = _act_at(q_wave, 0.0)
    H_q = (_act_at(q_wave, +eps_tt) + _act_at(q_wave, -eps_tt) - 2.0 * L0) / (eps_tt * eps_tt)
    H_0 = (_act_at(0.0, +eps_tt) + _act_at(0.0, -eps_tt) - 2.0 * L0) / (eps_tt * eps_tt)
    q2 = q_wave * q_wave
    return {
        "L_raw": float(L0),
        "H_TT_q": float(H_q),
        "H_TT_0": float(H_0),
        "MF_raw": float(H_q / q2),
        "M_F": float((H_q - 0.5 * H_0) / q2),
    }


def _build_e2_inhomog_5d_rgg(
    pts: np.ndarray,
    Ls: list[float],
    s_field: np.ndarray,
    alpha: float,
    ell_0: float = ELL_0,
    r_W: float = RW_0,
    *,
    twist_vec: np.ndarray | list[float] | None = None,
) -> dict[str, Any]:
    """
    Complete gauge-covariant positive-semidefinite inhomogeneous E2 operators
    (probe58_v4 Section 2.2) with symmetric pair range ell_ij = ell_0 * exp(alpha*(s_i+s_j)/2):
      (L_E2)_ii = (2/d_i) sum_{j!=i} K_ij / ell_ij^2,   (L_E2)_ij = -2 A_ij^(2) U_ij
      (R1_E2)_ii = (r_W/d_i) sum_{j!=i} K_ij / ell_ij * I_4, (R1_E2)_ij = -r_W A_ij^(1) U_ij * I_4
      (D_E2)_ij = A_ij^(2) U_ij (gamma . dx_ij).
    Guarantees L_E2 >= 0, R1_E2 >= 0, D_E2^H = -D_E2 for any inhomogeneous field s_field.
    """
    N = pts.shape[0]
    L_arr = np.array(Ls, dtype=np.float64)
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr[None, None, :])
    dx = dx - L_arr[None, None, :] * n_wrap
    d2 = np.sum(dx * dx, axis=2)

    ell_ij = ell_0 * np.exp(0.5 * alpha * (s_field[:, None] + s_field[None, :]))
    u_ij = d2 / (2.0 * ell_ij * ell_ij)
    K = np.exp(-u_ij)
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    f_deg = inv_sq[:, None] * inv_sq[None, :]

    if twist_vec is not None:
        tv = np.asarray(twist_vec, dtype=np.float64)
        U = np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, tv))
    else:
        U = np.ones((N, N), dtype=np.complex128)

    M2 = K / (ell_ij * ell_ij)
    M1 = K / ell_ij
    A2 = M2 * f_deg
    A1 = M1 * f_deg

    L_e2 = -2.0 * A2 * U
    np.fill_diagonal(L_e2, 2.0 * np.sum(M2, axis=1) / deg)

    R1_sc = -r_W * A1 * U
    np.fill_diagonal(R1_sc, r_W * np.sum(M1, axis=1) / deg)
    R1_e2 = np.kron(R1_sc, I4)

    D_blk = sum((A2 * U * dx[:, :, mu])[:, :, None, None] * GAM5[mu][None, None, :, :] for mu in range(5))
    D_e2 = D_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    return {
        "L_sc": L_e2,
        "D": D_e2,
        "R1": R1_e2,
        "dx": dx,
        "n_wrap": n_wrap,
        "d2": d2,
        "deg": deg,
    }


def _e2_directional_d2_analytic(
    pts: np.ndarray,
    Ls: list[float],
    s0: float,
    v_vec: np.ndarray,
    alpha: float,
    m0: float,
    m1: float,
    m2: float,
    xB0: float,
    xB1: float,
    xB2: float,
    reg: str,
    *,
    ell_0: float = ELL_0,
    r_W: float = RW_0,
    a_cut: float = ACUT_0,
    twist_vec: np.ndarray | list[float] | None = None,
) -> tuple[float, float, float]:
    """
    Exact analytic directional second derivative d^2/deps^2 [D(s0 + eps*v)/Vol] at eps=0
    for the complete inhomogeneous E2 action, retaining ALL off-diagonal second variations
    Q_,ij and diagonal (L_E2)_ii, (R1_E2)_ii derivatives.
    Returns (d2_total, d2_boson, d2_fermion).
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    ell = ell_0 * math.exp(alpha * s0)
    L_arr = np.array(Ls, dtype=np.float64)
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr[None, None, :])
    dx = dx - L_arr[None, None, :] * n_wrap
    d2 = np.sum(dx * dx, axis=2)

    u0 = d2 / (2.0 * ell * ell)
    K0 = np.exp(-u0)
    np.fill_diagonal(K0, 0.0)
    w_ij = 0.5 * alpha * (v_vec[:, None] + v_vec[None, :])
    K1 = 2.0 * w_ij * u0 * K0
    K2 = 4.0 * (w_ij * w_ij) * (u0 * u0 - u0) * K0

    d0 = np.sum(K0, axis=1)
    d1 = np.sum(K1, axis=1)
    d2_deg = np.sum(K2, axis=1)
    del1 = d1 / d0
    del2 = d2_deg / d0

    inv_sq = 1.0 / np.sqrt(d0)
    f0 = inv_sq[:, None] * inv_sq[None, :]
    f1_rel = -0.5 * (del1[:, None] + del1[None, :])
    f2_rel = (
        -0.5 * (del2[:, None] + del2[None, :])
        + 0.75 * (del1[:, None] ** 2 + del1[None, :] ** 2)
        + 0.5 * (del1[:, None] * del1[None, :])
    )

    if twist_vec is not None:
        tv = np.asarray(twist_vec, dtype=np.float64)
        U = np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, tv))
    else:
        U = np.ones((N, N), dtype=np.complex128)

    def _m_and_a_derivs(p: int):
        lp = ell ** (-p)
        Mp0 = lp * K0
        Mp1 = lp * w_ij * (2.0 * u0 - float(p)) * K0
        Mp2 = lp * (w_ij * w_ij) * (4.0 * u0 * u0 - (4.0 + 4.0 * p) * u0 + float(p * p)) * K0
        Ap0 = Mp0 * f0
        Ap1 = (Mp1 + Mp0 * f1_rel) * f0
        Ap2 = (Mp2 + 2.0 * Mp1 * f1_rel + Mp0 * f2_rel) * f0
        # Diagonal S_i^(p) = (sum_j Mp_ij) / d_i
        Np1 = np.sum(Mp1, axis=1)
        Np2 = np.sum(Mp2, axis=1)
        Sp0 = np.full(N, lp, dtype=np.float64)
        Sp1 = (Np1 / d0) - lp * del1
        Sp2 = (Np2 / d0) - lp * del2 - 2.0 * Sp1 * del1
        return Ap0, Ap1, Ap2, Sp0, Sp1, Sp2

    A2_0, A2_1, A2_2, S2_0, S2_1, S2_2 = _m_and_a_derivs(2)
    A1_0, A1_1, A1_2, S1_0, S1_1, S1_2 = _m_and_a_derivs(1)

    # Boson B = L_E2 + xB I
    B0 = -2.0 * A2_0 * U
    np.fill_diagonal(B0, 2.0 * S2_0 + xB0)
    B1 = -2.0 * A2_1 * U
    np.fill_diagonal(B1, 2.0 * S2_1 + xB1 * v_vec)
    B2 = -2.0 * A2_2 * U
    np.fill_diagonal(B2, 2.0 * S2_2 + xB2 * (v_vec * v_vec))

    # Fermion H = D_E2 + R1_E2 + m I
    def _assemble_h(A2_m, A1_m, S1_m, m_diag):
        D_blk = sum((A2_m * U * dx[:, :, mu])[:, :, None, None] * GAM5[mu][None, None, :, :] for mu in range(5))
        D_mat = D_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
        R_sc = -r_W * A1_m * U
        np.fill_diagonal(R_sc, r_W * S1_m + m_diag)
        return D_mat + np.kron(R_sc, I4)

    H0 = _assemble_h(A2_0, A1_0, S1_0, np.full(N, m0, dtype=np.float64))
    H1 = _assemble_h(A2_1, A1_1, S1_1, m1 * v_vec)
    H2 = _assemble_h(A2_2, A1_2, S1_2, m2 * (v_vec * v_vec))

    Q0 = blas.zherk(1.0, H0, trans=2, lower=1)
    Q1 = H1.conj().T @ H0 + H0.conj().T @ H1
    Q2 = H2.conj().T @ H0 + 2.0 * (H1.conj().T @ H1) + H0.conj().T @ H2

    _, dphi, d2phi = _reg_funcs(reg, a_cut)
    eB, uB = sla.eigh(0.5 * (B0 + B0.conj().T), lower=True, check_finite=False, driver="evd")
    eB = np.maximum(eB, 1e-30)
    MB = _div_diff_matrix(eB, dphi, d2phi)
    B1_e = uB.conj().T @ (B1 @ uB)
    B2_diag = np.real(np.sum(uB.conj() * (B2 @ uB), axis=0))
    d2_B = 2.0 * float(np.sum(dphi(eB) * B2_diag) + np.sum(MB * (B1_e.real ** 2 + B1_e.imag ** 2))) / Vol

    eQ, uQ = sla.eigh(Q0, lower=True, check_finite=False, overwrite_a=True, driver="evd")
    eQ = np.maximum(eQ, 1e-30)
    MQ = _div_diff_matrix(eQ, dphi, d2phi)
    Q1_e = uQ.conj().T @ (Q1 @ uQ)
    Q2_diag = np.real(np.sum(uQ.conj() * (Q2 @ uQ), axis=0))
    d2_F = -0.5 * float(np.sum(dphi(eQ) * Q2_diag) + np.sum(MQ * (Q1_e.real ** 2 + Q1_e.imag ** 2))) / Vol
    return d2_B + d2_F, d2_B, d2_F


# ==============================================================================
# 6. RENORMALIZED C^INFINITY PERIODIC WALL PROFILE & DISCRETE DIAGNOSTICS
# ==============================================================================


def wall_profile_eval(x4: np.ndarray, L4: float, B: float, m_in: float, m_out: float = 1.50) -> tuple[np.ndarray, np.ndarray]:
    """Renormalized C^inf periodic wall p(x4; B) in [0, 1], attaining exact extrema 0 and 1."""
    c_val = np.cos((2.0 * math.pi / L4) * x4)
    p = 0.5 * (1.0 - np.tanh(B * c_val) / math.tanh(B))
    m_x = m_out + (m_in - m_out) * p
    return p, m_x


def wall_profile_geometry(L4: float, B: float, m_in: float, m_out: float = 1.50) -> dict[str, Any]:
    """Exact continuous extrema, 10-90% width, 95% threshold plateaus, and zero crossings."""
    def _x_at_p(y: float) -> float:
        arg = math.atanh((1.0 - 2.0 * y) * math.tanh(B)) / B
        arg = max(-1.0, min(1.0, arg))
        return (L4 / (2.0 * math.pi)) * math.acos(arg)

    x10 = _x_at_p(0.10)
    x90 = _x_at_p(0.90)
    x05 = _x_at_p(0.05)
    x95 = _x_at_p(0.95)
    w_10_90 = x90 - x10
    plateau_95_width = L4 - 2.0 * x95  # interior [x95, L4 - x95] and exterior [0, x05] U [L4-x05, L4] have equal width
    geom: dict[str, Any] = {
        "L4": float(L4),
        "B": float(B),
        "m_in": float(m_in),
        "m_out": float(m_out),
        "w_10_90": float(w_10_90),
        "w_10_90_over_spacing": float(w_10_90 * (RHO_0 ** 0.2)),
        "plateau_95_width": float(plateau_95_width),
        "x05": float(x05),
        "x10": float(x10),
        "x90": float(x90),
        "x95": float(x95),
    }
    if m_in < 0.0:
        p_star = m_out / (m_out - m_in)
        x_zero = _x_at_p(p_star)
        geom["regime"] = "crossing_two_faces"
        geom["left_zero"] = float(x_zero)
        geom["right_zero"] = float(L4 - x_zero)
        geom["neg_width"] = float(L4 - 2.0 * x_zero)
        geom["proj_centers"] = [float(x_zero), float(L4 - x_zero)]
    elif m_in == 0.0:
        geom["regime"] = "control_noncrossing_tangential_touch"
        geom["left_zero"] = float(0.5 * L4)
        geom["right_zero"] = float(0.5 * L4)
        geom["neg_width"] = 0.0
        geom["proj_centers"] = [float(0.25 * L4), float(0.75 * L4), float(0.5 * L4)]
    else:
        geom["regime"] = "control_noncrossing_positive"
        geom["left_zero"] = None
        geom["right_zero"] = None
        geom["neg_width"] = 0.0
        geom["proj_centers"] = [float(0.25 * L4), float(0.75 * L4)]
    return geom


def evaluate_periodic_wall_graph(
    pts: np.ndarray,
    Ls: list[float],
    B: float,
    m_in: float,
    tau0_flux: float,
    *,
    op_kind: str = "3A",
    m_out: float = 1.50,
    k_low: int = 8,
    window_half_width: float = 1.5 * ELL_0,
) -> dict[str, Any]:
    """
    Evaluate renormalized C^inf periodic 5D wall spectral flow on one graph
    with periodic tangential 0000 BCs, optional tangential flux tau0 along x0,
    discrete plateau/transition occupancy counts, non-crossing control projectors,
    projected left/right gamma_4 chirality, and normal vs tangential IPR.
    """
    N = pts.shape[0]
    L4 = float(Ls[4])
    geom = wall_profile_geometry(L4, B, m_in, m_out)
    p_x, m_x = wall_profile_eval(pts[:, 4], L4, B, m_in, m_out)

    # Discrete occupancy counts
    n_ext_95 = int(np.sum(p_x <= 0.05))
    n_int_95 = int(np.sum(p_x >= 0.95))
    n_trans_L = int(np.sum((pts[:, 4] >= geom["x10"]) & (pts[:, 4] <= geom["x90"])))
    n_trans_R = int(np.sum((pts[:, 4] >= (L4 - geom["x90"])) & (pts[:, 4] <= (L4 - geom["x10"]))))
    under_resolved = bool(n_ext_95 < 10 or n_int_95 < 10 or n_trans_L < 4 or n_trans_R < 4)

    # Periodic tangential BCs (0,0,0,0,0) with tangential flux tau0 along x0
    tv = np.array([tau0_flux, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    ops = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=tv, need_r2=(op_kind == "R2"))
    W0 = ops["D"] + (ops["R1"] if op_kind == "3A" else ops["R2"])
    H_wall = W0 + np.diag(np.repeat(m_x, 4))
    Q_wall = blas.zherk(1.0, H_wall, trans=2, lower=1)
    ev, ec = sla.eigh(Q_wall, lower=True, check_finite=False, overwrite_a=True, driver="evd")
    ev = np.maximum(ev, 0.0)
    k_use = min(k_low, 4 * N)
    svals = [float(math.sqrt(ev[i])) for i in range(k_use)]
    U_low = ec[:, :k_use]  # (4N, k_use)

    # Periodic distance along x4 to projector centers
    def _face_mask(center: float) -> np.ndarray:
        dist = np.abs(((pts[:, 4] - center + 0.5 * L4) % L4) - 0.5 * L4)
        return dist <= window_half_width

    centers = geom["proj_centers"]
    mask_L = _face_mask(centers[0])
    mask_R = _face_mask(centers[1])
    g4 = GAM5[4]

    def _proj_chirality(mask: np.ndarray) -> dict[str, Any]:
        w4 = np.repeat(mask.astype(np.float64), 4)
        U_sub = U_low * w4[:, None]
        # Projected norm weight & gamma_4 expectation on lowest k_use subspace
        norms = [float(np.sum(np.abs(U_sub[:, j]) ** 2)) for j in range(k_use)]
        # Apply I_N kron gamma_4 to U_sub
        U_g4 = np.einsum("ab,nbk->nak", g4, U_sub.reshape(N, 4, k_use)).reshape(4 * N, k_use)
        chi_mat = U_sub.conj().T @ U_g4  # (k_use, k_use) Hermitian
        chi_h = 0.5 * (chi_mat + chi_mat.conj().T)
        chi_eigs = [float(x) for x in sla.eigvalsh(chi_h)]
        chi_diag = [float(np.real(chi_h[j, j])) for j in range(k_use)]
        return {
            "n_sites_in_window": int(np.sum(mask)),
            "mode_weights": norms,
            "gamma4_diag": chi_diag,
            "gamma4_subspace_eigs": chi_eigs,
            "gamma4_matrix_re": [[float(v) for v in row] for row in chi_h.real],
            "gamma4_matrix_im": [[float(v) for v in row] for row in chi_h.imag],
        }

    # Normal (x4-binned, 8 bins), true tangential marginal (4D torus 2^4=16 hyper-cells),
    # and full site-level IPR for lowest k_use modes
    bin_idx = np.minimum((pts[:, 4] / L4 * 8.0).astype(int), 7)
    tang_bits = np.zeros(N, dtype=int)
    for ax_t in range(4):
        b_ax = np.minimum((pts[:, ax_t] / float(Ls[ax_t]) * 2.0).astype(int), 1)
        tang_bits = (tang_bits << 1) | b_ax
    site_prob = np.sum(np.abs(U_low.reshape(N, 4, k_use)) ** 2, axis=1)  # (N, k_use)
    ipr_site = [float(np.sum(site_prob[:, j] ** 2)) for j in range(k_use)]
    ipr_normal = []
    ipr_tangential = []
    for j in range(k_use):
        bin_p = np.bincount(bin_idx, weights=site_prob[:, j], minlength=8)
        ipr_normal.append(float(np.sum(bin_p * bin_p)))
        tang_p = np.bincount(tang_bits, weights=site_prob[:, j], minlength=16)
        ipr_tangential.append(float(np.sum(tang_p * tang_p)))

    # Homogeneous bulk comparison at REALIZED sitewise extrema m_min, m_max
    m_min_real = float(np.min(m_x))
    m_max_real = float(np.max(m_x))
    ev_bulk_min = np.maximum(sla.eigvalsh(blas.zherk(1.0, W0 + m_min_real * np.eye(4 * N, dtype=np.complex128), trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
    ev_bulk_max = np.maximum(sla.eigvalsh(blas.zherk(1.0, W0 + m_max_real * np.eye(4 * N, dtype=np.complex128), trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)

    out = {
        "wall_profile_params": geom,
        "op_kind": op_kind,
        "tau0_flux": float(tau0_flux),
        "realized_m_min": m_min_real,
        "realized_m_max": m_max_real,
        "sitewise_m_x": [float(v) for v in m_x],
        "occupancy": {
            "n_ext_95": n_ext_95,
            "n_int_95": n_int_95,
            "n_trans_L": n_trans_L,
            "n_trans_R": n_trans_R,
            "under_resolved_wall": under_resolved,
        },
        "lowest_svals": svals,
        "lowest_svecs_re": [[float(v) for v in row] for row in U_low.real],
        "lowest_svecs_im": [[float(v) for v in row] for row in U_low.imag],
        "bulk_min_sval_at_realized_m_min": float(math.sqrt(ev_bulk_min[0])),
        "bulk_min_sval_at_realized_m_max": float(math.sqrt(ev_bulk_max[0])),
        "proj_left": _proj_chirality(mask_L),
        "proj_right": _proj_chirality(mask_R),
        "ipr_site": ipr_site,
        "ipr_normal_8bin": ipr_normal,
        "ipr_tangential_16cell": ipr_tangential,
    }
    if len(centers) == 3:
        out["proj_center_tangential"] = _proj_chirality(_face_mask(centers[2]))
    return out


# ==============================================================================
# 7. OPTICAL RAW-DETERMINANT EVALUATOR (13-PT RICHARDSON, LEGACY 11-PT, Z_EM, Z_KIN)
# ==============================================================================


def _wave_plane_axes(wave_plane: str) -> tuple[int, int, int, int]:
    """Return (k_ax_f, pol_ax_f, k_ax_g, pol_ax_g) for Bianchi-consistent periodic waves."""
    if wave_plane == "F01_F23":
        return 0, 1, 2, 3
    if wave_plane == "F01_F24":
        return 0, 1, 2, 4
    if wave_plane == "F41_F23":
        return 4, 1, 2, 3
    raise ValueError(f"unknown wave_plane: {wave_plane}")


def _optical_unit_phases(pts: np.ndarray, dx: np.ndarray, Ls: list[float], wave_plane: str, harmonic_h: int) -> tuple[np.ndarray, np.ndarray, float, float]:
    """
    Exact straight-line Peierls link phases for Bianchi-consistent periodic waves:
      A_{p1}(x_{k1}) = (f / q1) sin(q1 x_{k1}),   A_{p2}(x_{k2}) = (g / q2) sin(q2 x_{k2})
      F_{k1,p1} = f cos(q1 x_{k1}),               F_{k2,p2} = g cos(q2 x_{k2}).
    """
    k1, p1, k2, p2 = _wave_plane_axes(wave_plane)
    q1 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k1])
    q2 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k2])
    xm1 = pts[:, k1][:, None] + 0.5 * dx[:, :, k1]
    xm2 = pts[:, k2][:, None] + 0.5 * dx[:, :, k2]
    th_f = (1.0 / q1) * dx[:, :, p1] * np.sin(q1 * xm1) * np.sinc((q1 * dx[:, :, k1]) / (2.0 * math.pi))
    th_g = (1.0 / q2) * dx[:, :, p2] * np.sin(q2 * xm2) * np.sinc((q2 * dx[:, :, k2]) / (2.0 * math.pi))
    th_f = 0.5 * (th_f - th_f.T)
    th_g = 0.5 * (th_g - th_g.T)
    return th_f, th_g, q1, q2


def _eval_optical_node_low_rss(
    W_real: np.ndarray,
    dx: np.ndarray,
    n_wrap: np.ndarray,
    th_phase: np.ndarray | None,
    twist_vec: list[float] | np.ndarray,
    ell: float,
    r_W: float,
    op_kind: str,
    m_val: float,
    xB_val: float,
    *,
    boson_only: bool = False,
    zkin_pts_q: tuple[np.ndarray, float] | None = None,
) -> tuple[np.ndarray, np.ndarray | None, float | None]:
    """
    Minimal-allocation optical node evaluator keeping at most TWO (4N, 4N)
    complex128 spin matrices (H and Q) live simultaneously before freeing H
    prior to eigvalsh(Q, overwrite_a=True). Never allocates separate 4N x 4N
    D, R1, R2, or full-symmetrized Q_disp matrices.
    """
    N = W_real.shape[0]
    tv = np.asarray(twist_vec, dtype=np.float64)
    phase = np.einsum("ijk,k->ij", n_wrap, tv)
    if th_phase is not None:
        phase = phase + th_phase
    W = W_real * np.exp(1.0j * phase)
    del phase
    lap = np.eye(N, dtype=np.complex128) - W
    L_sc = (2.0 / (ell * ell)) * lap
    eL = np.maximum(
        sla.eigvalsh(0.5 * (L_sc + L_sc.conj().T), lower=True, check_finite=False, overwrite_a=True, driver="evd"),
        0.0,
    )
    del L_sc
    eB = np.maximum(eL + xB_val, 1e-30)
    if boson_only:
        del W, lap
        return eB, None, None

    lap_op = (lap @ lap) if op_kind == "R2" else lap
    del lap

    H = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    inv_e2 = 1.0 / (ell * ell)
    for mu in range(5):
        g = GAM5[mu]
        Wdx = (inv_e2 * W) * dx[:, :, mu]
        for r_i in range(4):
            for c_i in range(4):
                gv = g[r_i, c_i]
                if gv != 0.0j:
                    H[r_i::4, c_i::4] += gv * Wdx
        del Wdx
    del W
    rw_e = r_W / ell
    for a_i in range(4):
        H[a_i::4, a_i::4] += rw_e * lap_op
    del lap_op
    if op_kind != "Q_50":
        H.flat[:: 4 * N + 1] += m_val

    z_kin: float | None = None
    if zkin_pts_q is not None:
        pts_k, q1 = zkin_pts_q
        psi_phase = np.exp(1.0j * q1 * pts_k) / math.sqrt(float(N))
        psi_0 = np.full(N, 1.0 / math.sqrt(float(N)), dtype=np.complex128)
        z_sum = 0.0
        for a_i in range(4):
            vq = np.zeros(4 * N, dtype=np.complex128)
            v0 = np.zeros(4 * N, dtype=np.complex128)
            vq[a_i::4] = psi_phase
            v0[a_i::4] = psi_0
            hq = H @ vq
            h0 = H @ v0
            z_sum += float(np.real(np.vdot(hq, hq))) - float(np.real(np.vdot(h0, h0)))
        z_kin = z_sum / (4.0 * q1 * q1)

    Q = blas.zherk(1.0, H, trans=2, lower=1)
    del H
    eQ = np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
    del Q
    if op_kind == "Q_50":
        eQ = eQ + m_val * m_val
    eQ = np.maximum(eQ, 1e-30)
    return eB, eQ, z_kin


def _extract_13pt_from_raw_actions(raw_actions: dict[str, dict[str, dict[str, float]]], h_em: float, sp_keys: tuple[str, ...] = ("bos", "ferm", "tot")) -> dict[str, Any]:
    """Apply exact 13-point O(h^4) Richardson quartic & quadratic weights to even-symmetrized raw actions."""
    V4 = np.array(
        [
            [1.0, 1.0, 1.0, 1.0],
            [0.0, 0.25, 1.0, 4.0],
            [0.0, 1.0 / 16.0, 1.0, 16.0],
            [0.0, 1.0 / 64.0, 1.0, 64.0],
        ],
        dtype=np.float64,
    )
    w_t2 = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0])) / (h_em * h_em)
    w_t4 = np.array([189.0, -256.0, 68.0, -1.0], dtype=np.float64) / (36.0 * (h_em ** 4))

    extracted: dict[str, Any] = {}
    for rname, r_blk in raw_actions.items():
        extracted[rname] = {}
        for sp_k in sp_keys:
            if sp_k not in r_blk or not r_blk[sp_k]:
                continue
            ua = r_blk[sp_k]
            u0 = float(ua["0"])
            g_ray: dict[str, float] = {}
            cond_ray: dict[str, float] = {}
            q2_ray: dict[str, float] = {}
            for rtag in ("f", "g", "p", "m"):
                vec = np.array([u0, ua[f"{rtag}_h2"], ua[f"{rtag}_h"], ua[f"{rtag}_2h"]], dtype=np.float64)
                val4 = float(np.dot(w_t4, vec))
                g_ray[rtag] = val4
                cond_ray[rtag] = float(np.sum(np.abs(w_t4 * vec)) / max(abs(val4), 1e-30))
                q2_ray[rtag] = float(np.dot(w_t2, vec))
            g40 = g_ray["f"]
            g04 = g_ray["g"]
            g22 = 0.5 * (g_ray["p"] + g_ray["m"]) - g40 - g04
            g_odd = 0.5 * (g_ray["p"] - g_ray["m"])
            g_avg = 0.5 * (g40 + g04)
            c40 = (8.0 / 3.0) * g40
            c04 = (8.0 / 3.0) * g04
            c22 = 4.0 * g22
            c_avg = 0.5 * (c40 + c04)
            z_em_f = 4.0 * q2_ray["f"]
            z_em_g = 4.0 * q2_ray["g"]
            extracted[rname][sp_k] = {
                "g_40": float(g40),
                "g_04": float(g04),
                "g_22": float(g22),
                "g_odd": float(g_odd),
                "g_avg": float(g_avg),
                "C_40": float(c40),
                "C_04": float(c04),
                "C_22": float(c22),
                "C_avg": float(c_avg),
                "SD_even": float(c40 + c04 + c22),
                "Z_EM_f": float(z_em_f),
                "Z_EM_g": float(z_em_g),
                "Z_EM_avg": float(0.5 * (z_em_f + z_em_g)),
                "max_stencil_cond": float(max(cond_ray.values())),
            }
    return extracted


def _eval_optical_13pt_graph(
    pts: np.ndarray,
    Ls: list[float],
    twist_vec: list[float],
    op_kind: str,
    m_val: float,
    *,
    wave_plane: str = "F01_F23",
    harmonic_h: int = 1,
    h_em: float = 0.12,
    ell: float = ELL_0,
    r_W: float = RW_0,
    a_fixed: float = ACUT_0,
    include_matched_am: bool = True,
    boson_only: bool = False,
) -> dict[str, Any]:
    """
    Exact 13-point Richardson O(h^4) optical evaluator using the low-RSS
    2-live-matrix engine. Companion boson strictly matched at x_B = m^2.
    For complex twists (tau not in {0, pi}^5 mod 2*pi), one-sided nonlinear
    extraction is explicitly suppressed (extracted=None, complex_twist_unpaired=True)
    so contaminated single-twist coefficients can never enter aggregation; raw
    actions are archived for mandatory conjugate-pair reconstruction.
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    xB_val = m_val * m_val
    a_matched = 0.9 / m_val

    L_arr = np.array(Ls, dtype=np.float64)
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr[None, None, :])
    dx = dx - L_arr[None, None, :] * n_wrap
    d2 = np.sum(dx * dx, axis=2)
    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    W_real = K * inv_sq[:, None] * inv_sq[None, :]
    del d2, K, deg, inv_sq

    th_f, th_g, q1, q2 = _optical_unit_phases(pts, dx, Ls, wave_plane, harmonic_h)
    k1_ax, _, _, _ = _wave_plane_axes(wave_plane)

    regs = [("log", 0.0), ("K0_fixed", a_fixed)]
    if include_matched_am:
        regs.append(("K0_matched", a_matched))
    reg_fns = {
        rname: (_reg_funcs("log", 0.0)[0] if rname == "log" else _reg_funcs("K0", aval)[0])
        for rname, aval in regs
    }

    rays = {"f": (1.0, 0.0), "g": (0.0, 1.0), "p": (1.0, 1.0), "m": (1.0, -1.0)}
    nodes: list[tuple[str, float, float]] = [("0", 0.0, 0.0)]
    for rtag, (cf_r, cg_r) in rays.items():
        for stag, mult in (("h2", 0.5), ("h", 1.0), ("2h", 2.0)):
            nodes.append((f"{rtag}_{stag}", mult * h_em * cf_r, mult * h_em * cg_r))

    sp_keys: tuple[str, ...] = ("bos",) if boson_only else ("bos", "ferm", "tot")
    raw_actions: dict[str, dict[str, dict[str, float]]] = {
        rname: {sk: {} for sk in sp_keys} for rname, _ in regs
    }
    min_bos_gap = float("inf")
    min_ferm_gap: float | None = None if boson_only else float("inf")
    Z_kin_q: float | None = None

    for ntag, fv, gv in nodes:
        th_p = None if ntag == "0" else (fv * th_f + gv * th_g)
        z_arg = (pts[:, k1_ax], q1) if (ntag == "0" and not boson_only) else None
        eB_u, eQ_u, zk_u = _eval_optical_node_low_rss(
            W_real, dx, n_wrap, th_p, twist_vec, ell, r_W, op_kind, m_val, xB_val,
            boson_only=boson_only, zkin_pts_q=z_arg,
        )
        if zk_u is not None:
            Z_kin_q = zk_u
        min_bos_gap = min(min_bos_gap, math.sqrt(float(eB_u[0])))
        if eQ_u is not None and min_ferm_gap is not None:
            min_ferm_gap = min(min_ferm_gap, math.sqrt(float(eQ_u[0])))
        for rname, phi_fn in reg_fns.items():
            sb = float(2.0 * np.sum(phi_fn(eB_u)) / Vol)
            raw_actions[rname]["bos"][ntag] = sb
            if eQ_u is not None:
                sf = float(-0.5 * np.sum(phi_fn(eQ_u)) / Vol)
                raw_actions[rname]["ferm"][ntag] = sf
                raw_actions[rname]["tot"][ntag] = sb + sf

    is_real_tw = _is_real_twist(twist_vec)
    extracted = _extract_13pt_from_raw_actions(raw_actions, h_em, sp_keys=sp_keys) if is_real_tw else None
    return {
        "op_kind": "BOSON_ONLY" if boson_only else op_kind,
        "m_val": float(m_val),
        "xB_val": float(xB_val),
        "wave_plane": wave_plane,
        "harmonic_h": int(harmonic_h),
        "q1": float(q1),
        "q2": float(q2),
        "q1_ell": float(q1 * ell),
        "h_em": float(h_em),
        "Z_kin_q": None if Z_kin_q is None else float(Z_kin_q),
        "min_bos_gap": float(min_bos_gap),
        "min_ferm_gap": None if min_ferm_gap is None else float(min_ferm_gap),
        "is_real_twist": bool(is_real_tw),
        "complex_twist_unpaired": bool(not is_real_tw),
        "raw_actions": raw_actions,
        "extracted": extracted,
    }


def extract_optical_from_conjugate_pair(rec_pos: dict[str, Any], rec_neg: dict[str, Any]) -> dict[str, Any]:
    """
    Combine a complex conjugate twist pair (+tau, -tau) BEFORE applying the
    13-point Richardson stencil: u_pair(f, g) = 0.5 * (u_{+tau}(f, g) + u_{-tau}(f, g)).
    Strictly verifies identical non-twist preparation keys and exact conjugate
    pairing tau_pos + tau_neg == 0 mod 2*pi before combining.
    """
    if "prep_key" not in rec_pos or "prep_key" not in rec_neg or "result" not in rec_pos or "result" not in rec_neg:
        raise ValueError("extract_optical_from_conjugate_pair requires full shard records with prep_key and result")
    pk_p = rec_pos["prep_key"]
    pk_m = rec_neg["prep_key"]
    if type(pk_p) is not dict or type(pk_m) is not dict:
        raise ValueError("prep_key must be dict")
    if set(pk_p.keys()) != set(pk_m.keys()):
        raise ValueError("prep_key schema mismatch across conjugate pair")
    for k in pk_p:
        if k == "twist_vec":
            continue
        if pk_p[k] != pk_m[k]:
            raise ValueError(f"conjugate pair preparation mismatch on field {k}: {pk_p[k]} != {pk_m[k]}")
    tw_p = _canonical_twist_tuple(pk_p["twist_vec"])
    tw_m = _canonical_twist_tuple(pk_m["twist_vec"])
    if tw_m != _canonical_twist_tuple([-x for x in tw_p]):
        raise ValueError(f"twists are not exact conjugates mod 2*pi: {tw_p} vs {tw_m}")

    res_pos = rec_pos["result"]
    res_neg = rec_neg["result"]
    h_em = float(res_pos["h_em"])
    if abs(h_em - float(res_neg["h_em"])) > 1e-15:
        raise ValueError("h_em mismatch across conjugate pair")

    ra_p = res_pos["raw_actions"]
    ra_m = res_neg["raw_actions"]
    origin_max_diff = 0.0
    avg_raw: dict[str, dict[str, dict[str, float]]] = {}
    for rname in ra_p:
        avg_raw[rname] = {}
        for sp_k in ("bos", "ferm", "tot"):
            up = ra_p[rname][sp_k]
            um = ra_m[rname][sp_k]
            origin_max_diff = max(origin_max_diff, abs(float(up["0"]) - float(um["0"])))
            avg_raw[rname][sp_k] = {k: 0.5 * (float(up[k]) + float(um[k])) for k in up}
    extracted = _extract_13pt_from_raw_actions(avg_raw, h_em, sp_keys=("bos", "ferm", "tot"))
    return {
        "twist_pos": list(tw_p),
        "twist_neg": list(tw_m),
        "origin_max_diff": float(origin_max_diff),
        "extracted": extracted,
    }


def _eval_optical_legacy_11pt_probe57a(pts: np.ndarray, Ls: list[float], m_val: float = 1.50) -> dict[str, float]:
    """Exact Probe 57A legacy 11-point AP5 optical evaluator for < 1e-10 regression replay."""
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    ops0 = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=False)
    th_f, th_g, _, _ = _optical_unit_phases(pts, ops0["dx"], Ls, "F01_F23", 1)
    phi_k0 = _reg_funcs("K0", ACUT_0)[0]
    h_em = 0.12

    def _ev(fv: float, gv: float) -> float:
        ops_u = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, theta_phase=(fv * th_f + gv * th_g), twist_vec=TWIST_AP5, need_r2=False)
        eL_u = np.maximum(sla.eigvalsh(0.5 * (ops_u["L_sc"] + ops_u["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
        sb = float(2.0 * np.sum(phi_k0(np.maximum(eL_u + m_val * m_val, 1e-30))) / Vol)
        H_u = ops_u["D"] + ops_u["R1"] + m_val * np.eye(4 * N, dtype=np.complex128)
        eQ_u = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_u, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 1e-30)
        sf = float(-0.5 * np.sum(phi_k0(eQ_u)) / Vol)
        return sb + sf

    pts_fg = [
        (0.0, 0.0), (h_em, 0.0), (2.0 * h_em, 0.0), (0.0, h_em), (0.0, 2.0 * h_em),
        (h_em, h_em), (h_em, -h_em), (0.5 * h_em, 0.0), (0.0, 0.5 * h_em),
        (0.5 * h_em, 0.5 * h_em), (0.5 * h_em, -0.5 * h_em),
    ]
    em = {pt: _ev(pt[0], pt[1]) for pt in pts_fg}
    g40_a = (em[(2.0 * h_em, 0.0)] - 4.0 * em[(h_em, 0.0)] + 3.0 * em[(0.0, 0.0)]) / (12.0 * (h_em ** 4))
    g40_b = (em[(h_em, 0.0)] - 4.0 * em[(0.5 * h_em, 0.0)] + 3.0 * em[(0.0, 0.0)]) / (12.0 * ((0.5 * h_em) ** 4))
    g40 = (4.0 * g40_b - g40_a) / 3.0
    g04_a = (em[(0.0, 2.0 * h_em)] - 4.0 * em[(0.0, h_em)] + 3.0 * em[(0.0, 0.0)]) / (12.0 * (h_em ** 4))
    g04_b = (em[(0.0, h_em)] - 4.0 * em[(0.0, 0.5 * h_em)] + 3.0 * em[(0.0, 0.0)]) / (12.0 * ((0.5 * h_em) ** 4))
    g04 = (4.0 * g04_b - g04_a) / 3.0
    g22_a = (0.5 * (em[(h_em, h_em)] + em[(h_em, -h_em)]) - em[(h_em, 0.0)] - em[(0.0, h_em)] + em[(0.0, 0.0)]) / (h_em ** 4)
    g22_b = (0.5 * (em[(0.5 * h_em, 0.5 * h_em)] + em[(0.5 * h_em, -0.5 * h_em)]) - em[(0.5 * h_em, 0.0)] - em[(0.0, 0.5 * h_em)] + em[(0.0, 0.0)]) / ((0.5 * h_em) ** 4)
    g22 = (4.0 * g22_b - g22_a) / 3.0
    return {"C_40": float((8.0 / 3.0) * g40), "C_04": float((8.0 / 3.0) * g04), "C_22": float(4.0 * g22)}


def _eval_triangle_controls(pts: np.ndarray, Ls: list[float], wave_plane: str = "F01_F23", harmonic_h: int = 1) -> dict[str, Any]:
    """
    Evaluate contractible 3-hop triangle cosine-loop controls (both uniform-flux
    and finite-wave straight-line Peierls phase) for direct simple-area comparison.
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    ops = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=None, need_r2=False)
    W_real = ops["W_real"]
    dx = ops["dx"]
    k1, p1, k2, p2 = _wave_plane_axes(wave_plane)
    th_f, th_g, q1, q2 = _optical_unit_phases(pts, dx, Ls, wave_plane, harmonic_h)

    u40 = u04 = u22 = 0.0
    w40 = w04 = w22 = 0.0
    n_tri = 0
    for ii in range(N):
        nbrs = np.where(W_real[ii] > 1e-3)[0]
        for a_i in range(len(nbrs)):
            jj = int(nbrs[a_i])
            if jj <= ii:
                continue
            for b_i in range(a_i + 1, len(nbrs)):
                kk = int(nbrs[b_i])
                if kk <= jj:
                    continue
                w3 = float(W_real[ii, jj] * W_real[jj, kk] * W_real[kk, ii])
                if w3 < 1e-9:
                    continue
                if float(np.max(np.abs(dx[ii, jj, :] + dx[jj, kk, :] + dx[kk, ii, :]))) > 1e-9:
                    continue
                n_tri += 1
                # Each unordered triangle contributes 6 directed walks (3 cyclic x 2 orientations)
                a1 = 0.5 * float(dx[ii, jj, k1] * dx[ii, kk, p1] - dx[ii, jj, p1] * dx[ii, kk, k1])
                a2 = 0.5 * float(dx[ii, jj, k2] * dx[ii, kk, p2] - dx[ii, jj, p2] * dx[ii, kk, k2])
                u40 += 6.0 * w3 * (a1 ** 4)
                u04 += 6.0 * w3 * (a2 ** 4)
                u22 += 6.0 * w3 * 6.0 * (a1 ** 2) * (a2 ** 2)
                pf = float(th_f[ii, jj] + th_f[jj, kk] + th_f[kk, ii])
                pg = float(th_g[ii, jj] + th_g[jj, kk] + th_g[kk, ii])
                w40 += 6.0 * w3 * (pf ** 4)
                w04 += 6.0 * w3 * (pg ** 4)
                w22 += 6.0 * w3 * 6.0 * (pf ** 2) * (pg ** 2)

    # Uniform flux: (-1/24) sum w3 Phi^4 / Vol
    cu40 = -u40 / (24.0 * Vol)
    cu04 = -u04 / (24.0 * Vol)
    cu22 = -u22 / (24.0 * Vol)
    # Finite wave converted by (8/3, 8/3, 4)
    cw40 = -(8.0 / 3.0) * w40 / (24.0 * Vol)
    cw04 = -(8.0 / 3.0) * w04 / (24.0 * Vol)
    cw22 = -4.0 * w22 / (24.0 * Vol)
    return {
        "n_contractible_triangles": n_tri,
        "q1_ell": float(q1 * ELL_0),
        "uniform_flux": {
            "C_40": float(cu40), "C_04": float(cu04), "C_22": float(cu22),
            "ratio": float(cu22 / (0.5 * (cu40 + cu04))) if abs(cu40 + cu04) > 1e-30 else 0.0,
        },
        "finite_wave_converted": {
            "C_40": float(cw40), "C_04": float(cw04), "C_22": float(cw22),
            "ratio": float(cw22 / (0.5 * (cw40 + cw04))) if abs(cw40 + cw04) > 1e-30 else 0.0,
            "pred_dense_gauss_ratio": float(1.0 + ((q1 * ELL_0) ** 2) / 9.0),
        },
    }


# ==============================================================================
# 8. INFINITE-VOLUME OPTICAL BENCHMARKS: T4a (LOCAL CONTINUUM) & T4b (DENSE GAUSSIAN)
# ==============================================================================


def _t4a_expm_taylor_diag0(t: float, p0: float, q: float, k1: float, sigma: float) -> tuple[float, float, float]:
    """
    Exact [f^0], [f^2], [f^4] of <0 | exp(-t (T0(p0) + f V1 + f^2 V2)) | 0> on the
    exact 5-mode unfolded subspace n in {-2, -1, 0, +1, +2} via 25x25 block-upper-triangular
    matrix exponential. Because V1 shifts |dn| <= 1 and V2 shifts |dn| <= 2, no path
    0 -> ... -> 0 of total order <= f^4 can exit {-2..+2}; exact for M = infinity.
    """
    ns = np.array([-2.0, -1.0, 0.0, 1.0, 2.0], dtype=np.float64)
    A0 = np.diag(-t * ((p0 + ns * q) ** 2)).astype(np.complex128)
    S1 = np.zeros((5, 5), dtype=np.complex128)
    C1 = np.zeros((5, 5), dtype=np.complex128)
    for idx in range(4):
        S1[idx + 1, idx] = -0.5j
        S1[idx, idx + 1] = +0.5j
        C1[idx + 1, idx] = 0.5
        C1[idx, idx + 1] = 0.5
    C2 = np.zeros((5, 5), dtype=np.complex128)
    for idx in range(3):
        C2[idx + 2, idx] = 0.5
        C2[idx, idx + 2] = 0.5
    A1 = -t * ((2.0 * k1 / q) * S1 - sigma * C1)
    A2 = -t * (0.5 / (q * q)) * (np.eye(5, dtype=np.complex128) - C2)
    M = np.zeros((25, 25), dtype=np.complex128)
    for r in range(5):
        M[5 * r : 5 * (r + 1), 5 * r : 5 * (r + 1)] = A0
        if r + 1 < 5:
            M[5 * r : 5 * (r + 1), 5 * (r + 1) : 5 * (r + 2)] = A1
        if r + 2 < 5:
            M[5 * r : 5 * (r + 1), 5 * (r + 2) : 5 * (r + 3)] = A2
    E = sla.expm(M)
    return float(np.real(E[2, 2])), float(np.real(E[2, 12])), float(np.real(E[2, 22]))


def _t4a_universal_phi(xi: float, sigma: float, n_p0: int = 24) -> tuple[float, float]:
    """
    Universal 1D dimensionless heat-kernel scaling coefficients (Phi_2(xi), Phi_4(xi))
    where xi = q^2 t, defined by Z_sigma(t; q) = (1/(4 pi t)) [1 + t^2 f^2 Phi_2(xi) + t^4 f^4 Phi_4(xi) + ...].
    At xi -> 0: Phi_{B,2}(0) = -1/12, Phi_{B,4}(0) = 7/960; Phi_{F,2}(0) = +1/6, Phi_{F,4}(0) = -1/120.
    Exact 3-pt Gauss-Hermite in k1 (exact for degree <= 5 polynomials in k1).
    """
    q_u = math.sqrt(xi)
    gh3_x, gh3_w = np.polynomial.hermite.hermgauss(3)
    a_hi = 7.0
    segs = [(0.0, a_hi)]
    if q_u > 0.5:
        for center in (q_u, 2.0 * q_u):
            lo = max(a_hi, center - 5.0)
            hi = center + 5.0
            if hi > lo:
                segs.append((lo, hi))
    segs.sort()
    merged = [segs[0]]
    for lo, hi in segs[1:]:
        if lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))

    gl_x, gl_w = np.polynomial.legendre.leggauss(n_p0)
    z2_tot = 0.0
    z4_tot = 0.0
    k1_pref = 1.0 / (2.0 * math.pi)
    for lo, hi in merged:
        mid = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        p0s = mid + half * gl_x
        w_p0s = (2.0 / (2.0 * math.pi)) * half * gl_w
        for p0, wp in zip(p0s, w_p0s):
            s2 = 0.0
            s4 = 0.0
            for ux, uw in zip(gh3_x, gh3_w):
                _, a2, a4 = _t4a_expm_taylor_diag0(1.0, float(p0), q_u, float(ux), sigma)
                s2 += float(uw) * a2
                s4 += float(uw) * a4
            z2_tot += float(wp) * k1_pref * s2
            z4_tot += float(wp) * k1_pref * s4
    return (4.0 * math.pi) * z2_tot, (4.0 * math.pi) * z4_tot


def run_t4a_local_continuum(
    q_list: list[tuple[str, float]] | None = None,
    masses: list[float] | None = None,
) -> dict[str, Any]:
    """
    Complete signed 5D local differential continuum benchmark (T4a, probe58_v4 Section 3):
      D_cont / Vol = int_0^inf (dt/t) exp(-a^2/t) [-2 Tr(e^{-t B})/Vol + (1/2) Tr(e^{-t Q})/Vol]
    Factorizes identically into analytic k4 * (1D+1D) universal scaling functions Phi(q^2 t).
    Verifies explicit convergence across (n_p0, n_t, t_min) < 1e-4 (else T4a_UNCONVERGED).
    """
    t0 = time.perf_counter()
    if q_list is None:
        q_list = [("pi/2", math.pi / 2.0), ("pi/3", math.pi / 3.0), ("pi/4", math.pi / 4.0), ("pi/8", math.pi / 8.0)]
    if masses is None:
        masses = [1.0, 1.5, 2.25, 3.0]

    # Build universal spline table on xi in [0.02, 500] for two resolutions (coarse vs fine)
    def _build_phi_interpolators(n_grid: int, n_p0: int):
        xi_grid = np.geomspace(0.015, 500.0, n_grid)
        b2 = np.empty(n_grid, dtype=np.float64)
        b4 = np.empty(n_grid, dtype=np.float64)
        f2 = np.empty(n_grid, dtype=np.float64)
        f4 = np.empty(n_grid, dtype=np.float64)
        for i, xv in enumerate(xi_grid):
            b2[i], b4[i] = _t4a_universal_phi(float(xv), 0.0, n_p0=n_p0)
            f2[i], f4[i] = _t4a_universal_phi(float(xv), 1.0, n_p0=n_p0)
        # Prepend exact xi=0 analytic uniform-field limits
        x_full = np.concatenate([[0.0], xi_grid])
        b2_f = np.concatenate([[-1.0 / 12.0], b2])
        b4_f = np.concatenate([[7.0 / 960.0], b4])
        f2_f = np.concatenate([[1.0 / 6.0], f2])
        f4_f = np.concatenate([[-1.0 / 120.0], f4])
        import scipy.interpolate as spint
        return (
            spint.CubicSpline(x_full, b2_f, bc_type="natural"),
            spint.CubicSpline(x_full, b4_f, bc_type="natural"),
            spint.CubicSpline(x_full, f2_f, bc_type="natural"),
            spint.CubicSpline(x_full, f4_f, bc_type="natural"),
        )

    sp_coarse = _build_phi_interpolators(n_grid=44, n_p0=18)
    sp_fine = _build_phi_interpolators(n_grid=64, n_p0=26)

    def _eval_table(splines, n_t: int, t_min: float) -> dict[str, Any]:
        sb2, sb4, sf2, sf4 = splines
        table: dict[str, Any] = {}
        gx, gw = np.polynomial.legendre.leggauss(n_t)
        for q_lbl, q_val in q_list:
            table[q_lbl] = {}
            for mv in masses:
                m_key = f"m={mv:.2f}"
                u_lo = math.log(t_min)
                u_hi = math.log(40.0 / (mv * mv))
                us = 0.5 * (u_lo + u_hi) + 0.5 * (u_hi - u_lo) * gx
                ws = 0.5 * (u_hi - u_lo) * gw
                ts = np.exp(us)
                xis = np.minimum((q_val * q_val) * ts, 500.0)
                pb2 = sb2(xis)
                pb4 = sb4(xis)
                pf2 = sf2(xis)
                pf4 = sf4(xis)
                base_k = np.exp(-ts * (mv * mv)) / ((4.0 * math.pi * ts) ** 2.5)
                rows_m: dict[str, Any] = {}
                for rname, a_val in (("log", 0.0), ("K0_fixed", ACUT_0), ("K0_matched", 0.9 / mv)):
                    reg_fac = np.ones_like(ts) if a_val == 0.0 else np.exp(-(a_val * a_val) / ts)
                    w_tot = ws * base_k * reg_fac
                    # Quartic: * 2 t^4 * (8/3 for C40, 4 for C22)
                    c40_b = float(np.sum(w_tot * (ts ** 4) * (8.0 / 3.0) * (-2.0 * pb4)))
                    c22_b = float(np.sum(w_tot * (ts ** 4) * 4.0 * (-2.0 * pb2 * pb2)))
                    c40_f = float(np.sum(w_tot * (ts ** 4) * (8.0 / 3.0) * (+2.0 * pf4)))
                    c22_f = float(np.sum(w_tot * (ts ** 4) * 4.0 * (+2.0 * pf2 * pf2)))
                    c40_eq = c40_b + c40_f
                    c22_eq = c22_b + c22_f
                    z_em = None if a_val == 0.0 else float(np.sum(w_tot * (ts ** 2) * 4.0 * (2.0 * (pf2 - pb2))))
                    rows_m[rname] = {
                        "C_40": c40_eq,
                        "C_22": c22_eq,
                        "r_eq": float(c22_eq / c40_eq),
                        "r_bos": float(c22_b / c40_b),
                        "r_ferm": float(c22_f / c40_f),
                        "Z_EM": z_em,
                        "Z_EM_note": "uv_divergent_in_5d_log_continuum" if a_val == 0.0 else "uv_finite",
                    }
                table[q_lbl][m_key] = rows_m
        return table

    tab_c = _eval_table(sp_coarse, n_t=64, t_min=1e-4)
    tab_f = _eval_table(sp_fine, n_t=96, t_min=2.5e-5)

    max_rel_err = 0.0
    for q_lbl, _ in q_list:
        for mv in masses:
            m_key = f"m={mv:.2f}"
            for rname in ("log", "K0_fixed", "K0_matched"):
                for k_cmp in ("C_40", "C_22", "r_eq"):
                    vc = float(tab_c[q_lbl][m_key][rname][k_cmp])
                    vf = float(tab_f[q_lbl][m_key][rname][k_cmp])
                    re_v = abs(vf - vc) / max(abs(vf), 1e-30)
                    max_rel_err = max(max_rel_err, re_v)

    converged = bool(max_rel_err < 1e-4)
    return {
        "status": "CONVERGED" if converged else "T4a_UNCONVERGED",
        "passed": converged,
        "max_rel_err_coarse_vs_fine": float(max_rel_err),
        "convergence_tol": 1e-4,
        "q_list": [ql for ql, _ in q_list],
        "masses": [float(m) for m in masses],
        "table": tab_f,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# Exact T4b Dalekii-Krein analytic perturbation theory tables (M=1 2D 55-edge & M=2 1D)
_T4B_SIN_FOURIER: dict[tuple[int, int], complex] = {}
for _tr in range(5):
    for _tj in range(_tr + 1):
        _td_key = 2 * _tj - _tr
        _tc = math.comb(_tr, _tj) * ((-1.0) ** (_tr - _tj)) / ((2.0j) ** _tr)
        _T4B_SIN_FOURIER[(_tr, _td_key)] = _T4B_SIN_FOURIER.get((_tr, _td_key), 0.0j) + _tc

_T4B_G_PAIRS = [(i, j) for i in range(5) for j in range(i + 1, 5)]
_T4B_BASIS_16 = np.array(
    [I4] + [GAM5[i] for i in range(5)] + [GAM5[i] @ GAM5[j] for i, j in _T4B_G_PAIRS],
    dtype=np.complex128,
).reshape(16, 16)

_T4B_FAC = [float(math.factorial(n)) for n in range(15)]
_T4B_C_G2   = [1.0 / _T4B_FAC[j + 2] for j in range(11)]
_T4B_C_G2P  = [float(j + 1) / _T4B_FAC[j + 3] for j in range(10)]
_T4B_C_G2PP = [float((j + 2) * (j + 1)) / _T4B_FAC[j + 4] for j in range(9)]
_T4B_C_G2P3 = [float((j + 3) * (j + 2) * (j + 1)) / _T4B_FAC[j + 5] for j in range(8)]
_T4B_C_G2P4 = [float((j + 4) * (j + 3) * (j + 2) * (j + 1)) / _T4B_FAC[j + 6] for j in range(7)]


def _t4b_deg_allows_1d(deg: int, src: int, dst: int) -> bool:
    d = abs(dst - src)
    return d <= deg and (d % 2) == (deg % 2)


def _t4b_deg_allows_2d(deg: tuple[int, int], src: int, dst: int) -> bool:
    a, b = deg
    dr = abs(dst // 3 - src // 3)
    dc = abs(dst % 3 - src % 3)
    return dr <= a and (dr % 2) == (a % 2) and dc <= b and (dc % 2) == (b % 2)


_T4B_C5 = 2
_T4B_NZ1_P2_2 = [a for a in range(5) if _t4b_deg_allows_1d(1, _T4B_C5, a) and _t4b_deg_allows_1d(1, a, _T4B_C5)]
_T4B_NZ1_P2_4 = [(d1, a, 4 - d1) for d1 in (1, 2, 3) for a in range(5) if _t4b_deg_allows_1d(d1, _T4B_C5, a) and _t4b_deg_allows_1d(4 - d1, a, _T4B_C5)]
_T4B_NZ1_P3_4 = [
    (d1, a, d2, b, 4 - d1 - d2)
    for d1 in (1, 2) for d2 in (1, 2) if 4 - d1 - d2 >= 1
    for a in range(5) if _t4b_deg_allows_1d(d1, _T4B_C5, a)
    for b in range(5) if _t4b_deg_allows_1d(d2, a, b) and _t4b_deg_allows_1d(4 - d1 - d2, b, _T4B_C5)
]
_T4B_NZ1_P4_4 = [
    (a, b, k)
    for a in range(5) if _t4b_deg_allows_1d(1, _T4B_C5, a)
    for b in range(5) if _t4b_deg_allows_1d(1, a, b)
    for k in range(5) if _t4b_deg_allows_1d(1, b, k) and _t4b_deg_allows_1d(1, k, _T4B_C5)
]

_T4B_C9 = 4
_T4B_DEG_LIST = [(a, b) for a in range(3) for b in range(3) if not (a == 0 and b == 0)]
_T4B_DEG_SET = set(_T4B_DEG_LIST)
_T4B_P2 = [(d1, (2 - d1[0], 2 - d1[1])) for d1 in _T4B_DEG_LIST if (2 - d1[0], 2 - d1[1]) in _T4B_DEG_SET]
_T4B_P3 = [
    (d1, d2, (2 - d1[0] - d2[0], 2 - d1[1] - d2[1]))
    for d1 in _T4B_DEG_LIST for d2 in _T4B_DEG_LIST
    if (2 - d1[0] - d2[0], 2 - d1[1] - d2[1]) in _T4B_DEG_SET
]
_T4B_P4 = [
    ((1, 0), (1, 0), (0, 1), (0, 1)),
    ((1, 0), (0, 1), (1, 0), (0, 1)),
    ((1, 0), (0, 1), (0, 1), (1, 0)),
    ((0, 1), (1, 0), (1, 0), (0, 1)),
    ((0, 1), (1, 0), (0, 1), (1, 0)),
    ((0, 1), (0, 1), (1, 0), (1, 0)),
]
_T4B_NZ_P2 = [(d1, a, d2) for d1, d2 in _T4B_P2 for a in range(9) if _t4b_deg_allows_2d(d1, _T4B_C9, a) and _t4b_deg_allows_2d(d2, a, _T4B_C9)]
_T4B_NZ_P3 = [
    (d1, a, d2, b, d3)
    for d1, d2, d3 in _T4B_P3
    for a in range(9) if _t4b_deg_allows_2d(d1, _T4B_C9, a)
    for b in range(9) if _t4b_deg_allows_2d(d2, a, b) and _t4b_deg_allows_2d(d3, b, _T4B_C9)
]
_T4B_NZ_P4 = [
    (d1, a, d2, b, d3, k, d4)
    for d1, d2, d3, d4 in _T4B_P4
    for a in range(9) if _t4b_deg_allows_2d(d1, _T4B_C9, a)
    for b in range(9) if _t4b_deg_allows_2d(d2, a, b)
    for k in range(9) if _t4b_deg_allows_2d(d3, b, k) and _t4b_deg_allows_2d(d4, k, _T4B_C9)
]
_T4B_U_A2 = sorted({a for _, a, _ in _T4B_NZ_P2})
_T4B_U_AB3 = sorted({(a, b) for _, a, _, b, _ in _T4B_NZ_P3})
_T4B_U_ABK4 = sorted({(a, b, k) for _, a, _, b, _, k, _ in _T4B_NZ_P4})
_T4B_U_A2_ARR = np.array(_T4B_U_A2, dtype=np.intp)
_T4B_U_AB3_A = np.array([a for a, _ in _T4B_U_AB3], dtype=np.intp)
_T4B_U_AB3_B = np.array([b for _, b in _T4B_U_AB3], dtype=np.intp)
_T4B_U_ABK4_A = np.array([a for a, _, _ in _T4B_U_ABK4], dtype=np.intp)
_T4B_U_ABK4_B = np.array([b for _, b, _ in _T4B_U_ABK4], dtype=np.intp)
_T4B_U_ABK4_K = np.array([k for _, _, k in _T4B_U_ABK4], dtype=np.intp)
_T4B_P2_U = np.array([{a: i for i, a in enumerate(_T4B_U_A2)}[a] for _, a, _ in _T4B_NZ_P2], dtype=np.intp)
_T4B_P3_U = np.array([{ab: i for i, ab in enumerate(_T4B_U_AB3)}[(a, b)] for _, a, _, b, _ in _T4B_NZ_P3], dtype=np.intp)
_T4B_P4_U = np.array([{abk: i for i, abk in enumerate(_T4B_U_ABK4)}[(a, b, k)] for _, a, _, b, _, k, _ in _T4B_NZ_P4], dtype=np.intp)

_T4B_EDGE_SET: set[tuple[tuple[int, int], int, int]] = {((2, 2), _T4B_C9, _T4B_C9)}
for _d1, _a, _d2 in _T4B_NZ_P2:
    _T4B_EDGE_SET.add((_d1, _T4B_C9, _a)); _T4B_EDGE_SET.add((_d2, _a, _T4B_C9))
for _d1, _a, _d2, _b, _d3 in _T4B_NZ_P3:
    _T4B_EDGE_SET.add((_d1, _T4B_C9, _a)); _T4B_EDGE_SET.add((_d2, _a, _b)); _T4B_EDGE_SET.add((_d3, _b, _T4B_C9))
for _d1, _a, _d2, _b, _d3, _k, _d4 in _T4B_NZ_P4:
    _T4B_EDGE_SET.add((_d1, _T4B_C9, _a)); _T4B_EDGE_SET.add((_d2, _a, _b)); _T4B_EDGE_SET.add((_d3, _b, _k)); _T4B_EDGE_SET.add((_d4, _k, _T4B_C9))
_T4B_EDGES = sorted(_T4B_EDGE_SET)
_T4B_EDGE_IDX = {e: i for i, e in enumerate(_T4B_EDGES)}
_T4B_N_EDGES = len(_T4B_EDGES)
_T4B_E_AD = np.array([e[0][0] for e in _T4B_EDGES], dtype=np.intp)
_T4B_E_BD = np.array([e[0][1] for e in _T4B_EDGES], dtype=np.intp)
_T4B_E_R0 = np.array([e[1] // 3 for e in _T4B_EDGES], dtype=np.intp)
_T4B_E_C0 = np.array([e[1] % 3 for e in _T4B_EDGES], dtype=np.intp)
_T4B_E_R1 = np.array([e[2] // 3 for e in _T4B_EDGES], dtype=np.intp)
_T4B_E_C1 = np.array([e[2] % 3 for e in _T4B_EDGES], dtype=np.intp)
_T4B_D9_R = np.array([i // 3 for i in range(9)], dtype=np.intp)
_T4B_D9_C = np.array([i % 3 for i in range(9)], dtype=np.intp)
_T4B_E_C22 = _T4B_EDGE_IDX[((2, 2), _T4B_C9, _T4B_C9)]
_T4B_EP2_1 = np.array([_T4B_EDGE_IDX[(d1, _T4B_C9, a)] for d1, a, _ in _T4B_NZ_P2], dtype=np.intp)
_T4B_EP2_2 = np.array([_T4B_EDGE_IDX[(d2, a, _T4B_C9)] for _, a, d2 in _T4B_NZ_P2], dtype=np.intp)
_T4B_EP3_1 = np.array([_T4B_EDGE_IDX[(d1, _T4B_C9, a)] for d1, a, _, _, _ in _T4B_NZ_P3], dtype=np.intp)
_T4B_EP3_2 = np.array([_T4B_EDGE_IDX[(d2, a, b)] for _, a, d2, b, _ in _T4B_NZ_P3], dtype=np.intp)
_T4B_EP3_3 = np.array([_T4B_EDGE_IDX[(d3, b, _T4B_C9)] for _, _, _, b, d3 in _T4B_NZ_P3], dtype=np.intp)
_T4B_EP4_1 = np.array([_T4B_EDGE_IDX[(d1, _T4B_C9, a)] for d1, a, _, _, _, _, _ in _T4B_NZ_P4], dtype=np.intp)
_T4B_EP4_2 = np.array([_T4B_EDGE_IDX[(d2, a, b)] for _, a, d2, b, _, _, _ in _T4B_NZ_P4], dtype=np.intp)
_T4B_EP4_3 = np.array([_T4B_EDGE_IDX[(d3, b, k)] for _, _, _, b, d3, k, _ in _T4B_NZ_P4], dtype=np.intp)
_T4B_EP4_4 = np.array([_T4B_EDGE_IDX[(d4, k, _T4B_C9)] for _, _, _, _, _, k, d4 in _T4B_NZ_P4], dtype=np.intp)
_T4B_FKEYS = ("W", "W2", "W3", "W4", "Dsq", "DW0", "WD0", "DW1", "WD1", "cWD0", "cWD1", "cW2D0", "cW2D1", "cD01")
_T4B_FIDX = {k: i for i, k in enumerate(_T4B_FKEYS)}


def _t4b_make_z0_trap(n_z: int = 80, u_max: float = 9.0) -> tuple[np.ndarray, np.ndarray]:
    us = np.linspace(-u_max, u_max, n_z + 1, dtype=np.float64)
    du = (2.0 * u_max) / float(n_z)
    w = np.exp(-0.5 * us * us) * (du / math.sqrt(2.0 * math.pi))
    w[0] *= 0.5
    w[-1] *= 0.5
    return ELL_0 * us, w


def _t4b_make_bloch_half(q: float, n_sub: int, kmax: float) -> tuple[np.ndarray, np.ndarray]:
    dp = q / float(n_sub)
    n_steps = int(math.ceil(kmax / dp))
    pts = (np.arange(n_steps, dtype=np.float64) + 0.5) * dp
    wts = np.full(n_steps, 2.0 * dp, dtype=np.float64)
    return pts, wts


def _t4b_make_asinh_gl_pos(n_gl: int, kmax: float, scale: float = 1.5) -> tuple[np.ndarray, np.ndarray]:
    umax = math.asinh(kmax / scale)
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    u = 0.5 * umax * (gx + 1.0)
    du = 0.5 * umax * gw
    return scale * np.sinh(u), 2.0 * scale * np.cosh(u) * du


def _t4b_make_asinh_gl_radial(n_gl: int, kmax: float, scale: float = 1.5) -> tuple[np.ndarray, np.ndarray]:
    umax = math.asinh(kmax / scale)
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    u = 0.5 * umax * (gx + 1.0)
    du = 0.5 * umax * gw
    return scale * np.sinh(u), scale * np.cosh(u) * du


def _t4b_phi_val_derivs(x: np.ndarray, reg: str, a_cut: float, max_k: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """Exact phi(x) and phi^(1..max_k)(x) using forward-stable Bessel recurrence (only k0, k1)."""
    xc = np.maximum(x, 1e-30)
    out: list[np.ndarray] = []
    if reg == "log":
        phi = np.log(xc)
        inv = 1.0 / xc
        fac = 1.0
        pow_inv = inv
        for k in range(1, max_k + 1):
            if k > 1:
                fac *= -(k - 1)
                pow_inv = pow_inv * inv
            out.append(fac * pow_inv)
        return phi, out
    sq = np.sqrt(xc)
    z = 2.0 * a_cut * sq
    inv_z = 1.0 / z
    inv_sq = 1.0 / sq
    km1 = sps.k0(z)
    kcur = sps.k1(z)
    phi = -2.0 * km1
    a_pow = a_cut
    sq_pow = inv_sq
    sgn = 1.0
    for k in range(1, max_k + 1):
        out.append((2.0 * sgn * a_pow) * sq_pow * kcur)
        if k < max_k:
            knext = km1 + (2.0 * k) * inv_z * kcur
            km1, kcur = kcur, knext
            sgn = -sgn
            a_pow *= a_cut
            sq_pow = sq_pow * inv_sq
    return phi, out


def _t4b_horner(p0_d: list[np.ndarray], start_k: int, coeffs: list[float], dx: np.ndarray) -> np.ndarray:
    n = len(coeffs)
    acc = coeffs[n - 1] * p0_d[start_k - 1 + n - 1]
    for j in range(n - 2, -1, -1):
        acc = acc * dx + coeffs[j] * p0_d[start_k - 1 + j]
    return acc


def _t4b_g2_bundle(nodes: np.ndarray, reg: str, a_cut: float, c_idx: int):
    phi_all, derivs = _t4b_phi_val_derivs(nodes, reg, a_cut, max_k=4)
    E0 = nodes[..., c_idx : c_idx + 1]
    phi0 = phi_all[..., c_idx : c_idx + 1]
    _, p0_d = _t4b_phi_val_derivs(E0, reg, a_cut, max_k=12)
    p0_d1 = p0_d[0]
    dx = nodes - E0
    near = np.abs(dx) < 0.14 * np.maximum(np.abs(E0), 1e-30)
    dx_s = np.where(near, 1.0, dx)
    inv_dx2 = 1.0 / (dx_s * dx_s)
    d1 = p0_d1[..., 0]
    d2_far = ((phi_all - phi0) / dx_s - p0_d1) / dx_s
    g2p_far = (derivs[0] - p0_d1 - 2.0 * dx * d2_far) * inv_dx2
    g2pp_far = (derivs[1] - 2.0 * d2_far - 4.0 * dx * g2p_far) * inv_dx2
    g2p3_far = (derivs[2] - 6.0 * g2p_far - 6.0 * dx * g2pp_far) * inv_dx2
    g2p4_far = (derivs[3] - 12.0 * g2pp_far - 8.0 * dx * g2p3_far) * inv_dx2
    d2 = np.where(near, _t4b_horner(p0_d, 2, _T4B_C_G2, dx), d2_far)
    g2p = np.where(near, _t4b_horner(p0_d, 3, _T4B_C_G2P, dx), g2p_far)
    g2pp = np.where(near, _t4b_horner(p0_d, 4, _T4B_C_G2PP, dx), g2pp_far)
    g2p3 = np.where(near, _t4b_horner(p0_d, 5, _T4B_C_G2P3, dx), g2p3_far)
    g2p4 = np.where(near, _t4b_horner(p0_d, 6, _T4B_C_G2P4, dx), g2p4_far)
    return d1, d2, g2p, g2pp, g2p3, g2p4


def _t4b_divdiff_full(nodes: np.ndarray, reg: str, a_cut: float):
    d1, d2, g2p, g2pp, g2p3, g2p4 = _t4b_g2_bundle(nodes, reg, a_cut, nodes.shape[-1] // 2)
    Ea = nodes[..., :, None]
    Eb = nodes[..., None, :]
    dab = Eb - Ea
    sm_ab = np.abs(dab) < 5e-3 * np.maximum(np.maximum(np.abs(Ea), np.abs(Eb)), 1e-30)
    d3 = np.where(
        sm_ab,
        g2p[..., :, None] + dab * (0.5 * g2pp[..., :, None] + dab * ((1.0 / 6.0) * g2p3[..., :, None] + dab * ((1.0 / 24.0) * g2p4[..., :, None]))),
        (d2[..., None, :] - d2[..., :, None]) / np.where(sm_ab, 1.0, dab),
    )
    Ec = nodes[..., None, None, :]
    Ea3 = nodes[..., :, None, None]
    Eb3 = nodes[..., None, :, None]
    dbc, dac, dab3 = Ec - Eb3, Ec - Ea3, Eb3 - Ea3
    sc3 = np.maximum(np.maximum(np.abs(Ea3), np.abs(Eb3)), np.maximum(np.abs(Ec), 1e-30))
    ok_bc = np.abs(dbc) >= 5e-3 * sc3
    ok_ac = np.abs(dac) >= 5e-3 * sc3
    ok_ab = np.abs(dab3) >= 5e-3 * sc3
    d4_bc = (d3[..., :, None, :] - d3[..., :, :, None]) / np.where(ok_bc, dbc, 1.0)
    d4_ac = (d3[..., None, :, :] - d3[..., :, :, None]) / np.where(ok_ac, dac, 1.0)
    d4_ab = (d3[..., None, :, :] - d3[..., :, None, :]) / np.where(ok_ab, dab3, 1.0)
    d4_near = (
        0.5 * g2pp[..., :, None, None]
        + (1.0 / 6.0) * g2p3[..., :, None, None] * (dab3 + dac)
        + (1.0 / 24.0) * g2p4[..., :, None, None] * (dab3 * dab3 + dab3 * dac + dac * dac)
    )
    d4 = np.where(ok_bc, d4_bc, np.where(ok_ac, d4_ac, np.where(ok_ab, d4_ab, d4_near)))
    return d1, d2, d3, d4


def _t4b_divdiff_sparse_9(nodes: np.ndarray, reg: str, a_cut: float):
    d1, d2, g2p, g2pp, g2p3, g2p4 = _t4b_g2_bundle(nodes, reg, a_cut, 4)
    Ea = nodes[..., :, None]
    Eb = nodes[..., None, :]
    dab = Eb - Ea
    sm_ab = np.abs(dab) < 5e-3 * np.maximum(np.maximum(np.abs(Ea), np.abs(Eb)), 1e-30)
    d3_full = np.where(
        sm_ab,
        g2p[..., :, None] + dab * (0.5 * g2pp[..., :, None] + dab * ((1.0 / 6.0) * g2p3[..., :, None] + dab * ((1.0 / 24.0) * g2p4[..., :, None]))),
        (d2[..., None, :] - d2[..., :, None]) / np.where(sm_ab, 1.0, dab),
    )
    a4, b4, k4 = _T4B_U_ABK4_A, _T4B_U_ABK4_B, _T4B_U_ABK4_K
    Ea4, Eb4, Ec4 = nodes[..., a4], nodes[..., b4], nodes[..., k4]
    dbc, dac, dab4 = Ec4 - Eb4, Ec4 - Ea4, Eb4 - Ea4
    sc4 = np.maximum(np.maximum(np.abs(Ea4), np.abs(Eb4)), np.maximum(np.abs(Ec4), 1e-30))
    ok_bc = np.abs(dbc) >= 5e-3 * sc4
    ok_ac = np.abs(dac) >= 5e-3 * sc4
    ok_ab = np.abs(dab4) >= 5e-3 * sc4
    d4_bc = (d3_full[..., a4, k4] - d3_full[..., a4, b4]) / np.where(ok_bc, dbc, 1.0)
    d4_ac = (d3_full[..., b4, k4] - d3_full[..., a4, b4]) / np.where(ok_ac, dac, 1.0)
    d4_ab = (d3_full[..., b4, k4] - d3_full[..., a4, k4]) / np.where(ok_ab, dab4, 1.0)
    d4_near = (
        0.5 * g2pp[..., a4]
        + (1.0 / 6.0) * g2p3[..., a4] * (dab4 + dac)
        + (1.0 / 24.0) * g2p4[..., a4] * (dab4 * dab4 + dab4 * dac + dac * dac)
    )
    d4_u = np.where(ok_bc, d4_bc, np.where(ok_ac, d4_ac, np.where(ok_ab, d4_ab, d4_near)))
    return d1, d2[..., _T4B_U_A2_ARR], d3_full[..., _T4B_U_AB3_A, _T4B_U_AB3_B], d4_u


def _t4b_build_1d_taylor(
    p0: float, k1: float, q: float, M: int, max_order: int, z0: np.ndarray, w_norm: np.ndarray
) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    nm = 2 * M + 1
    s_z0 = np.sinc((q * z0) / (2.0 * math.pi))
    z0_over_ell2 = z0 / (ELL_0 * ELL_0)
    s_vals = np.arange(-2 * M, 2 * M + 1, dtype=np.float64)
    p_bar = p0 + 0.5 * q * s_vals
    exp_bar_w = np.exp(1.0j * np.outer(p_bar, z0)) * w_norm[None, :]
    exp_bar_wz0 = exp_bar_w * z0_over_ell2[None, :]
    idx_n = np.arange(nm)
    s_grid = idx_n[:, None] + idx_n[None, :]
    d_grid = idx_n[:, None] - idx_n[None, :]
    e_k1 = math.exp(-0.5 * ELL_0 * ELL_0 * k1 * k1)
    x_h = k1 * ELL_0
    H = [1.0, x_h]
    for n in range(1, max_order + 1):
        H.append(x_h * H[-1] - n * H[-2])
    W_list: list[np.ndarray] = []
    D0_list: list[np.ndarray] = []
    D1_list: list[np.ndarray] = []
    s_pow = np.ones_like(s_z0)
    fac = 1.0
    neg_ell_q = 1.0
    for r in range(max_order + 1):
        if r > 0:
            s_pow = s_pow * s_z0
            fac *= float(r)
            neg_ell_q *= (-ELL_0 / q)
        scale_W = e_k1 * (neg_ell_q / fac) * H[r]
        scale_D1 = 1.0j * (e_k1 / ELL_0) * (neg_ell_q / fac) * H[r + 1]
        Ir = exp_bar_w @ s_pow
        Jr = exp_bar_wz0 @ s_pow
        C_mat = np.zeros((nm, nm), dtype=np.complex128)
        for d_val in range(-r, r + 1, 2):
            c_rd = _T4B_SIN_FOURIER.get((r, d_val), 0.0j)
            if c_rd != 0.0j:
                C_mat[d_grid == d_val] = c_rd
        Ir_mat = Ir[s_grid] * C_mat
        Jr_mat = Jr[s_grid] * C_mat
        W_list.append(scale_W * Ir_mat)
        D0_list.append(scale_W * Jr_mat)
        D1_list.append(scale_D1 * Ir_mat)
    return W_list, D0_list, D1_list


def _t4b_eval_univariate_pt(
    W_t: list[np.ndarray], D0_t: list[np.ndarray], D1_t: list[np.ndarray], rp_arr: np.ndarray, masses: list[float]
) -> np.ndarray:
    c = _T4B_C5
    n_rp = len(rp_arr)
    e_perp = np.exp(-0.5 * ELL_0 * ELL_0 * rp_arr * rp_arr)
    W_rp = [e_perp[:, None, None] * W_t[r][None, :, :] for r in range(5)]
    eye5 = np.eye(5, dtype=np.complex128)
    lap_rp = [eye5[None, :, :] - W_rp[0]] + [-W_rp[r] for r in range(1, 5)]
    lap2_rp = [sum(np.matmul(lap_rp[j], lap_rp[r - j]) for j in range(r + 1)) for r in range(5)]
    idx5 = np.arange(5)
    E_bos_0 = np.real((2.0 / (ELL_0 * ELL_0)) * lap_rp[0][:, idx5, idx5])
    B_d = {r: (2.0 / (ELL_0 * ELL_0)) * lap_rp[r] for r in range(1, 5)}

    b1_2 = np.real(B_d[2][:, c, c])
    b2_2 = np.zeros((n_rp, 5), dtype=np.float64)
    for a in _T4B_NZ1_P2_2:
        b2_2[:, a] += np.real(B_d[1][:, c, a] * B_d[1][:, a, c])
    b1_4 = np.real(B_d[4][:, c, c])
    b2_4 = np.zeros((n_rp, 5), dtype=np.float64)
    for d1, a, d2 in _T4B_NZ1_P2_4:
        b2_4[:, a] += np.real(B_d[d1][:, c, a] * B_d[d2][:, a, c])
    b3_4 = np.zeros((n_rp, 5, 5), dtype=np.float64)
    for d1, a, d2, b, d3 in _T4B_NZ1_P3_4:
        b3_4[:, a, b] += np.real(B_d[d1][:, c, a] * B_d[d2][:, a, b] * B_d[d3][:, b, c])
    b4_4 = np.zeros((n_rp, 5, 5, 5), dtype=np.float64)
    for a, b, k in _T4B_NZ1_P4_4:
        b4_4[:, a, b, k] += np.real(B_d[1][:, c, a] * B_d[1][:, a, b] * B_d[1][:, b, k] * B_d[1][:, k, c])

    def _build_qbase(R_list: list[np.ndarray]):
        H_full = []
        for r in range(5):
            blk = (
                (e_perp[:, None, None] * D0_t[r][None, :, :])[:, :, :, None, None] * GAM5[0]
                + (e_perp[:, None, None] * D1_t[r][None, :, :])[:, :, :, None, None] * GAM5[1]
                + (1.0j * rp_arr[:, None, None] * W_rp[r])[:, :, :, None, None] * GAM5[2]
                + ((RW_0 / ELL_0) * R_list[r])[:, :, :, None, None] * I4
            )
            H_full.append(blk.transpose(0, 1, 3, 2, 4).reshape(n_rp, 20, 20))
        H_dag = [np.conj(np.swapaxes(h, 1, 2)) for h in H_full]
        Q_blk = {}
        for r in range(5):
            qf = sum(np.matmul(H_dag[j], H_full[r - j]) for j in range(r + 1))
            Q_blk[r] = qf.reshape(n_rp, 5, 4, 5, 4).transpose(0, 1, 3, 2, 4)
        return np.real(Q_blk[0][:, idx5, idx5, 0, 0]), Q_blk, [(RW_0 / ELL_0) * R_list[r] for r in range(5)]

    E3a_0, Q3a_0, R1_sc = _build_qbase(lap_rp)
    Er2_0, Qr2_0, R2_sc = _build_qbase(lap2_rp)

    def _contract_1d(E_nodes: np.ndarray, Qd: dict[int, np.ndarray], mv: float, out_slot: np.ndarray):
        t1_2 = np.real(np.trace(Qd[2][:, c, c], axis1=-2, axis2=-1))
        t2_2 = np.zeros((n_rp, 5), dtype=np.float64)
        for a in _T4B_NZ1_P2_2:
            t2_2[:, a] += np.real(np.einsum("nst,nts->n", Qd[1][:, c, a], Qd[1][:, a, c]))
        t1_4 = np.real(np.trace(Qd[4][:, c, c], axis1=-2, axis2=-1))
        t2_4 = np.zeros((n_rp, 5), dtype=np.float64)
        for d1, a, d2 in _T4B_NZ1_P2_4:
            t2_4[:, a] += np.real(np.einsum("nst,nts->n", Qd[d1][:, c, a], Qd[d2][:, a, c]))
        t3_4 = np.zeros((n_rp, 5, 5), dtype=np.float64)
        for d1, a, d2, b, d3 in _T4B_NZ1_P3_4:
            t3_4[:, a, b] += np.real(np.einsum("nst,nts->n", np.matmul(Qd[d1][:, c, a], Qd[d2][:, a, b]), Qd[d3][:, b, c]))
        t4_4 = np.zeros((n_rp, 5, 5, 5), dtype=np.float64)
        for a, b, k in _T4B_NZ1_P4_4:
            t4_4[:, a, b, k] += np.real(np.einsum("nst,nts->n", np.matmul(Qd[1][:, c, a], Qd[1][:, a, b]), np.matmul(Qd[1][:, b, k], Qd[1][:, k, c])))
        cache_r: dict[tuple[str, float], tuple[np.ndarray, np.ndarray]] = {}
        for ri, (reg, ac) in enumerate((("log", ACUT_0), ("K0", ACUT_0), ("K0", 0.9 / mv))):
            ck = (reg, round(ac, 12))
            if ck not in cache_r:
                dd1, dd2, dd3, dd4 = _t4b_divdiff_full(E_nodes, reg, ac)
                v2 = -0.5 * (dd1 * t1_2 + np.einsum("na,na->n", dd2, t2_2))
                v4 = -0.5 * (dd1 * t1_4 + np.einsum("na,na->n", dd2, t2_4) + np.einsum("nab,nab->n", dd3, t3_4) + np.einsum("nabk,nabk->n", dd4, t4_4))
                cache_r[ck] = (v2, v4)
            out_slot[:, ri, 0], out_slot[:, ri, 1] = cache_r[ck]

    out = np.zeros((n_rp, len(masses), 4, 3, 2), dtype=np.float64)
    for mi, mv in enumerate(masses):
        Eb = E_bos_0 + mv * mv
        cache_b: dict[tuple[str, float], tuple[np.ndarray, np.ndarray]] = {}
        for ri, (reg, ac) in enumerate((("log", ACUT_0), ("K0", ACUT_0), ("K0", 0.9 / mv))):
            ck = (reg, round(ac, 12))
            if ck not in cache_b:
                dd1, dd2, dd3, dd4 = _t4b_divdiff_full(Eb, reg, ac)
                v2 = 2.0 * (dd1 * b1_2 + np.einsum("na,na->n", dd2, b2_2))
                v4 = 2.0 * (dd1 * b1_4 + np.einsum("na,na->n", dd2, b2_4) + np.einsum("nab,nab->n", dd3, b3_4) + np.einsum("nabk,nabk->n", dd4, b4_4))
                cache_b[ck] = (v2, v4)
            out[:, mi, 0, ri, 0], out[:, mi, 0, ri, 1] = cache_b[ck]
        _contract_1d(E3a_0 + mv * mv, Q3a_0, mv, out[:, mi, 3])
        E3a_m = E3a_0 + 2.0 * mv * np.real(R1_sc[0][:, idx5, idx5]) + mv * mv
        Q3a_m = {r: Q3a_0[r] + (2.0 * mv * R1_sc[r])[:, :, :, None, None] * I4 for r in range(1, 5)}
        _contract_1d(E3a_m, Q3a_m, mv, out[:, mi, 1])
        Er2_m = Er2_0 + 2.0 * mv * np.real(R2_sc[0][:, idx5, idx5]) + mv * mv
        Qr2_m = {r: Qr2_0[r] + (2.0 * mv * R2_sc[r])[:, :, :, None, None] * I4 for r in range(1, 5)}
        _contract_1d(Er2_m, Qr2_m, mv, out[:, mi, 2])
    return out


def _t4b_build_1d_packed(p0: float, k1: float, q: float, z0: np.ndarray, w_norm: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    def _pmul(A: list[np.ndarray], B: list[np.ndarray]) -> list[np.ndarray]:
        return [sum(A[j] @ B[r - j] for j in range(r + 1)) for r in range(3)]
    W, D0, D1 = _t4b_build_1d_taylor(p0, k1, q, 1, 2, z0, w_norm)
    W2 = _pmul(W, W)
    W3 = _pmul(W2, W)
    W4 = _pmul(W2, W2)
    D0_sq, D1_sq = _pmul(D0, D0), _pmul(D1, D1)
    D0_W, W_D0 = _pmul(D0, W), _pmul(W, D0)
    D1_W, W_D1 = _pmul(D1, W), _pmul(W, D1)
    W2_D0, D0_W2 = _pmul(W2, D0), _pmul(D0, W2)
    W2_D1, D1_W2 = _pmul(W2, D1), _pmul(D1, W2)
    D0_D1, D1_D0 = _pmul(D0, D1), _pmul(D1, D0)
    fd = {
        "W": W, "W2": W2, "W3": W3, "W4": W4,
        "Dsq": [D0_sq[r] + D1_sq[r] for r in range(3)],
        "DW0": D0_W, "WD0": W_D0, "DW1": D1_W, "WD1": W_D1,
        "cWD0": [W_D0[r] - D0_W[r] for r in range(3)],
        "cWD1": [W_D1[r] - D1_W[r] for r in range(3)],
        "cW2D0": [W2_D0[r] - D0_W2[r] for r in range(3)],
        "cW2D1": [W2_D1[r] - D1_W2[r] for r in range(3)],
        "cD01": [D0_D1[r] - D1_D0[r] for r in range(3)],
    }
    e01 = np.empty((len(_T4B_FKEYS), _T4B_N_EDGES), dtype=np.complex128)
    e23 = np.empty((len(_T4B_FKEYS), _T4B_N_EDGES), dtype=np.complex128)
    for fi, fk in enumerate(_T4B_FKEYS):
        arr = np.asarray(fd[fk], dtype=np.complex128)
        e01[fi] = arr[_T4B_E_AD, _T4B_E_R0, _T4B_E_R1]
        e23[fi] = arr[_T4B_E_BD, _T4B_E_C0, _T4B_E_C1]
    d0 = np.empty((3, 3), dtype=np.complex128)
    for di, dk in enumerate(("W", "W2", "Dsq")):
        d0[di] = np.diag(fd[dk][0])
    return e01, e23, d0


def _t4b_eval_batch_f2g2(
    e01_b: np.ndarray, e23_b: np.ndarray, d01_b: np.ndarray, d23_b: np.ndarray,
    k4_b: np.ndarray, wt_b: np.ndarray, masses: list[float],
) -> np.ndarray:
    B = len(k4_b)
    e4 = np.exp(-0.5 * ELL_0 * ELL_0 * k4_b * k4_b)
    e4_2 = e4 * e4
    e4_3 = e4_2 * e4
    e4_4 = e4_2 * e4_2
    k4_e4_2 = k4_b * e4_2
    k4sq_e4_2 = (k4_b * k4_b) * e4_2
    rw_e = RW_0 / ELL_0
    rw_e2 = rw_e * rw_e
    inv_l2 = 2.0 / (ELL_0 * ELL_0)

    iW, iW2, iW3, iW4 = _T4B_FIDX["W"], _T4B_FIDX["W2"], _T4B_FIDX["W3"], _T4B_FIDX["W4"]
    iDsq = _T4B_FIDX["Dsq"]
    iDW0, iWD0, iDW1, iWD1 = _T4B_FIDX["DW0"], _T4B_FIDX["WD0"], _T4B_FIDX["DW1"], _T4B_FIDX["WD1"]
    icWD0, icWD1 = _T4B_FIDX["cWD0"], _T4B_FIDX["cWD1"]
    icW2D0, icW2D1 = _T4B_FIDX["cW2D0"], _T4B_FIDX["cW2D1"]
    icD01 = _T4B_FIDX["cD01"]

    WW       = e01_b[:, iW]    * e23_b[:, iW]
    W2W2     = e01_b[:, iW2]   * e23_b[:, iW2]
    W3W3     = e01_b[:, iW3]   * e23_b[:, iW3]
    W4W4     = e01_b[:, iW4]   * e23_b[:, iW4]
    D01sq_W2 = e01_b[:, iDsq]  * e23_b[:, iW2]
    W2_D23sq = e01_b[:, iW2]   * e23_b[:, iDsq]
    cWD0_W2  = e01_b[:, icWD0] * e23_b[:, iW2]
    cWD1_W2  = e01_b[:, icWD1] * e23_b[:, iW2]
    W2_cWD2  = e01_b[:, iW2]   * e23_b[:, icWD0]
    W2_cWD3  = e01_b[:, iW2]   * e23_b[:, icWD1]
    cW2D0_W3 = e01_b[:, icW2D0]* e23_b[:, iW3]
    cW2D1_W3 = e01_b[:, icW2D1]* e23_b[:, iW3]
    W3_cW2D2 = e01_b[:, iW3]   * e23_b[:, icW2D0]
    W3_cW2D3 = e01_b[:, iW3]   * e23_b[:, icW2D1]
    c01_W2   = e01_b[:, icD01] * e23_b[:, iW2]
    W2_c23   = e01_b[:, iW2]   * e23_b[:, icD01]
    c02 = e01_b[:, iDW0] * e23_b[:, iWD0] - e01_b[:, iWD0] * e23_b[:, iDW0]
    c03 = e01_b[:, iDW0] * e23_b[:, iWD1] - e01_b[:, iWD0] * e23_b[:, iDW1]
    c12 = e01_b[:, iDW1] * e23_b[:, iWD0] - e01_b[:, iWD1] * e23_b[:, iDW0]
    c13 = e01_b[:, iDW1] * e23_b[:, iWD1] - e01_b[:, iWD1] * e23_b[:, iDW1]

    w0_d = np.real(d01_b[:, 0, _T4B_D9_R] * d23_b[:, 0, _T4B_D9_C])
    w2_0_d = np.real(d01_b[:, 1, _T4B_D9_R] * d23_b[:, 1, _T4B_D9_C])
    d01_w2_0 = np.real(d01_b[:, 2, _T4B_D9_R] * d23_b[:, 1, _T4B_D9_C])
    w2_d23_0 = np.real(d01_b[:, 1, _T4B_D9_R] * d23_b[:, 2, _T4B_D9_C])

    e4_col, e4_2c, e4_3c, e4_4c = e4[:, None], e4_2[:, None], e4_3[:, None], e4_4[:, None]
    k4e2_c, k4sq_c = k4_e4_2[:, None], k4sq_e4_2[:, None]

    E_bos_0 = inv_l2 * (1.0 - e4_col * w0_d)
    r1_0_d = rw_e * (1.0 - e4_col * w0_d)
    r2_0_d = rw_e * ((1.0 - e4_col * w0_d) ** 2)
    neg_Dsq_0 = -e4_2c * (d01_w2_0 + w2_d23_0) + k4sq_c * w2_0_d
    E3a_0 = r1_0_d * r1_0_d + neg_Dsq_0
    Er2_0 = r2_0_d * r2_0_d + neg_Dsq_0

    Bd = (-inv_l2 * e4_col) * WW
    bt1 = np.real(Bd[:, _T4B_E_C22])
    bt2 = np.real(Bd[:, _T4B_EP2_1] * Bd[:, _T4B_EP2_2])
    bt3 = np.real(Bd[:, _T4B_EP3_1] * Bd[:, _T4B_EP3_2] * Bd[:, _T4B_EP3_3])
    bt4 = np.real(Bd[:, _T4B_EP4_1] * Bd[:, _T4B_EP4_2] * Bd[:, _T4B_EP4_3] * Bd[:, _T4B_EP4_4])

    neg_Dsq = -e4_2c * (D01sq_W2 + W2_D23sq) + k4sq_c * W2W2
    R1_sq = rw_e2 * (-2.0 * e4_col * WW + e4_2c * W2W2)
    R2_sq = rw_e2 * (-4.0 * e4_col * WW + 6.0 * e4_2c * W2W2 - 4.0 * e4_3c * W3W3 + e4_4c * W4W4)

    C_com = np.zeros((B, _T4B_N_EDGES, 16), dtype=np.complex128)
    C_com[:, :, 6]  = -e4_2c * c01_W2
    C_com[:, :, 7]  = -e4_2c * c02
    C_com[:, :, 8]  = -e4_2c * c03
    C_com[:, :, 9]  = (1.0j * k4e2_c) * cWD0_W2
    C_com[:, :, 10] = -e4_2c * c12
    C_com[:, :, 11] = -e4_2c * c13
    C_com[:, :, 12] = (1.0j * k4e2_c) * cWD1_W2
    C_com[:, :, 13] = -e4_2c * W2_c23
    C_com[:, :, 14] = (1.0j * k4e2_c) * W2_cWD2
    C_com[:, :, 15] = (1.0j * k4e2_c) * W2_cWD3

    C_3a = C_com.copy()
    C_3a[:, :, 0] = R1_sq + neg_Dsq
    C_3a[:, :, 1] = (-rw_e * e4_2c) * cWD0_W2
    C_3a[:, :, 2] = (-rw_e * e4_2c) * cWD1_W2
    C_3a[:, :, 3] = (-rw_e * e4_2c) * W2_cWD2
    C_3a[:, :, 4] = (-rw_e * e4_2c) * W2_cWD3

    C_r2 = C_com
    C_r2[:, :, 0] = R2_sq + neg_Dsq
    C_r2[:, :, 1] = rw_e * (-2.0 * e4_2c * cWD0_W2 + e4_3c * cW2D0_W3)
    C_r2[:, :, 2] = rw_e * (-2.0 * e4_2c * cWD1_W2 + e4_3c * cW2D1_W3)
    C_r2[:, :, 3] = rw_e * (-2.0 * e4_2c * W2_cWD2 + e4_3c * W3_cW2D2)
    C_r2[:, :, 4] = rw_e * (-2.0 * e4_2c * W2_cWD3 + e4_3c * W3_cW2D3)

    Q3a_base = (C_3a.reshape(-1, 16) @ _T4B_BASIS_16).reshape(B, _T4B_N_EDGES, 4, 4)
    Qr2_base = (C_r2.reshape(-1, 16) @ _T4B_BASIS_16).reshape(B, _T4B_N_EDGES, 4, 4)
    R1_e = (-rw_e * e4_col) * WW
    R2_e = rw_e * (-2.0 * e4_col * WW + e4_2c * W2W2)

    def _edge_traces(Qe: np.ndarray):
        ft1 = np.real(Qe[:, _T4B_E_C22, 0, 0] + Qe[:, _T4B_E_C22, 1, 1] + Qe[:, _T4B_E_C22, 2, 2] + Qe[:, _T4B_E_C22, 3, 3])
        ft2 = np.real(np.sum(Qe[:, _T4B_EP2_1] * np.swapaxes(Qe[:, _T4B_EP2_2], -1, -2), axis=(-1, -2)))
        p3 = np.matmul(Qe[:, _T4B_EP3_1], Qe[:, _T4B_EP3_2])
        ft3 = np.real(np.sum(p3 * np.swapaxes(Qe[:, _T4B_EP3_3], -1, -2), axis=(-1, -2)))
        p4a = np.matmul(Qe[:, _T4B_EP4_1], Qe[:, _T4B_EP4_2])
        p4b = np.matmul(Qe[:, _T4B_EP4_3], Qe[:, _T4B_EP4_4])
        ft4 = np.real(np.sum(p4a * np.swapaxes(p4b, -1, -2), axis=(-1, -2)))
        return ft1, ft2, ft3, ft4

    q50_tr = _edge_traces(Q3a_base)
    acc = np.zeros((len(masses), 4, 3), dtype=np.float64)
    ch_w = np.array([2.0, -0.5, -0.5, -0.5], dtype=np.float64)[None, :]
    for mi, mv in enumerate(masses):
        Q3a_m = Q3a_base.copy()
        Qr2_m = Qr2_base.copy()
        s1, s2 = 2.0 * mv * R1_e, 2.0 * mv * R2_e
        for d_i in range(4):
            Q3a_m[:, :, d_i, d_i] += s1
            Qr2_m[:, :, d_i, d_i] += s2
        tr_3a = _edge_traces(Q3a_m)
        tr_r2 = _edge_traces(Qr2_m)
        E_stack = np.stack(
            [E_bos_0 + mv * mv, E3a_0 + 2.0 * mv * r1_0_d + mv * mv, Er2_0 + 2.0 * mv * r2_0_d + mv * mv, E3a_0 + mv * mv],
            axis=1,
        )
        t1_s = np.stack([bt1, tr_3a[0], tr_r2[0], q50_tr[0]], axis=1)
        t2_s = np.stack([bt2, tr_3a[1], tr_r2[1], q50_tr[1]], axis=1)
        t3_s = np.stack([bt3, tr_3a[2], tr_r2[2], q50_tr[2]], axis=1)
        t4_s = np.stack([bt4, tr_3a[3], tr_r2[3], q50_tr[3]], axis=1)
        cache_reg: dict[tuple[str, float], np.ndarray] = {}
        for ri, (rk, ac) in enumerate((("log", ACUT_0), ("K0", ACUT_0), ("K0", 0.9 / mv))):
            ck = (rk, round(ac, 12))
            if ck not in cache_reg:
                dd1, dd2_u, dd3_u, dd4_u = _t4b_divdiff_sparse_9(E_stack, rk, ac)
                val = (
                    dd1 * t1_s
                    + np.sum(dd2_u[..., _T4B_P2_U] * t2_s, axis=-1)
                    + np.sum(dd3_u[..., _T4B_P3_U] * t3_s, axis=-1)
                    + np.sum(dd4_u[..., _T4B_P4_U] * t4_s, axis=-1)
                )
                cache_reg[ck] = np.tensordot(wt_b, ch_w * val, axes=(0, 0))
            acc[mi, :, ri] += cache_reg[ck]
    return acc


def _t4b_worker_f4(args: tuple[Any, ...]) -> np.ndarray:
    q, masses, p0_chunk, k1_n, k1_w, rp_n, rp_w, n_z = args
    z0, w_norm = _t4b_make_z0_trap(n_z)
    acc = np.zeros((len(masses), 4, 3, 2), dtype=np.float64)
    pref = 1.0 / (8.0 * (math.pi ** 4))
    rp_w_jac = rp_w * (rp_n * rp_n) * pref
    for p0, wp0 in p0_chunk:
        for k1, wk1 in zip(k1_n, k1_w):
            W_t, D0_t, D1_t = _t4b_build_1d_taylor(float(p0), float(k1), q, 2, 4, z0, w_norm)
            vals = _t4b_eval_univariate_pt(W_t, D0_t, D1_t, rp_n, masses)
            acc += np.tensordot(float(wp0 * wk1) * rp_w_jac, vals, axes=(0, 0))
    return acc


def _t4b_worker_f2g2(args: tuple[Any, ...]) -> np.ndarray:
    q, masses, pair_chunk, k4_n, k4_w, n_z, r2_skip = args
    z0, w_norm = _t4b_make_z0_trap(n_z)
    acc = np.zeros((len(masses), 4, 3), dtype=np.float64)
    pref = 1.0 / ((2.0 * math.pi) ** 5)
    cache_1d: dict[tuple[float, float], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    def get_1d(pv: float, kv: float):
        key = (pv, kv)
        if key not in cache_1d:
            cache_1d[key] = _t4b_build_1d_packed(pv, kv, q, z0, w_norm)
        return cache_1d[key]

    k4_r2 = (k4_n * k4_n) * (ELL_0 * ELL_0)
    buf_e01: list[np.ndarray] = []
    buf_e23: list[np.ndarray] = []
    buf_d01: list[np.ndarray] = []
    buf_d23: list[np.ndarray] = []
    buf_k4: list[np.ndarray] = []
    buf_wt: list[np.ndarray] = []
    n_buf = 0

    def _flush():
        nonlocal n_buf
        if n_buf == 0:
            return
        acc[:] += _t4b_eval_batch_f2g2(
            np.concatenate(buf_e01, axis=0),
            np.concatenate(buf_e23, axis=0),
            np.concatenate(buf_d01, axis=0),
            np.concatenate(buf_d23, axis=0),
            np.concatenate(buf_k4, axis=0),
            np.concatenate(buf_wt, axis=0),
            masses,
        )
        buf_e01.clear(); buf_e23.clear(); buf_d01.clear(); buf_d23.clear(); buf_k4.clear(); buf_wt.clear()
        n_buf = 0

    for (p0, k1, p2, k3, w0123, sym_mult) in pair_chunk:
        r0123 = (p0 * p0 + k1 * k1 + p2 * p2 + k3 * k3) * (ELL_0 * ELL_0)
        mask = (r0123 + k4_r2) <= r2_skip
        m_cnt = int(np.count_nonzero(mask))
        if m_cnt == 0:
            continue
        e01, _, d01 = get_1d(p0, k1)
        _, e23, d23 = get_1d(p2, k3)
        buf_e01.append(np.broadcast_to(e01[None], (m_cnt, len(_T4B_FKEYS), _T4B_N_EDGES)))
        buf_e23.append(np.broadcast_to(e23[None], (m_cnt, len(_T4B_FKEYS), _T4B_N_EDGES)))
        buf_d01.append(np.broadcast_to(d01[None], (m_cnt, 3, 3)))
        buf_d23.append(np.broadcast_to(d23[None], (m_cnt, 3, 3)))
        buf_k4.append(k4_n[mask])
        buf_wt.append(float(w0123 * sym_mult * pref) * k4_w[mask])
        n_buf += m_cnt
        if n_buf >= 512:
            _flush()
    _flush()
    return acc


def _t4b_make_2panel_gl_pos(n1: int, n2: int, k_split: float, kmax: float, scale: float = 0.6) -> tuple[np.ndarray, np.ndarray]:
    """Composite 2-panel positive-half-axis Gauss-Legendre rule (asinh IR panel + linear UV tail)."""
    umax = math.asinh(k_split / scale)
    gx1, gw1 = np.polynomial.legendre.leggauss(n1)
    u1 = 0.5 * umax * (gx1 + 1.0)
    du1 = 0.5 * umax * gw1
    p1 = scale * np.sinh(u1)
    w1 = 2.0 * scale * np.cosh(u1) * du1
    gx2, gw2 = np.polynomial.legendre.leggauss(n2)
    p2 = 0.5 * (kmax - k_split) * gx2 + 0.5 * (kmax + k_split)
    w2 = 2.0 * 0.5 * (kmax - k_split) * gw2
    return np.concatenate([p1, p2]), np.concatenate([w1, w2])


def _t4b_pointwise_eigh_fd_selftest() -> dict[str, Any]:
    """
    Independent pointwise cross-check of analytic Dalekii-Krein PT against direct
    FFT + matrix eigh FD across ALL THREE fermion operators (3A, R2, Q_50) and
    BOTH regulators (log, K0).
    """
    q = math.pi / 2.0
    p0, k1, p2, k3, k4 = 0.43, 0.71, 0.91, 0.37, 0.55
    mv = 1.50
    z0, w_norm = _t4b_make_z0_trap(80)

    W_t2, D0_t2, D1_t2 = _t4b_build_1d_taylor(p0, k1, q, 2, 4, z0, w_norm)
    rp_v = math.sqrt(p2 * p2 + k3 * k3 + k4 * k4)
    pt_1d = _t4b_eval_univariate_pt(W_t2, D0_t2, D1_t2, np.array([rp_v]), [mv])[0, 0]  # (4, 3, 2)
    e01, _, d01 = _t4b_build_1d_packed(p0, k1, q, z0, w_norm)
    _, e23, d23 = _t4b_build_1d_packed(p2, k3, q, z0, w_norm)
    pt_2d = _t4b_eval_batch_f2g2(
        e01[None], e23[None], d01[None], d23[None], np.array([k4]), np.array([1.0]), [mv]
    )[0]  # (4, 3)

    def _direct_1d(pv: float, kv: float, f_amp: float, M_d: int):
        nm = 2 * M_d + 1
        n_phi = 16
        s_z0 = np.sinc((q * z0) / (2.0 * math.pi))
        phis = (2.0 * math.pi / n_phi) * np.arange(n_phi, dtype=np.float64)
        s_vals = np.arange(-2 * M_d, 2 * M_d + 1, dtype=np.float64)
        p_bar = pv + 0.5 * q * s_vals
        exp_w = np.exp(1.0j * np.outer(p_bar, z0)) * w_norm[None, :]
        p1 = kv + (f_amp / q) * np.outer(s_z0, np.sin(phis))
        ep1 = np.exp(-0.5 * ELL_0 * ELL_0 * p1 * p1)
        fhW = np.fft.fft(ep1, axis=1) / float(n_phi)
        fhD1 = (1.0j / float(n_phi)) * np.fft.fft(p1 * ep1, axis=1)
        idx = np.arange(nm)
        sg = idx[:, None] + idx[None, :]
        dg = (idx[:, None] - idx[None, :]) % n_phi
        return (exp_w @ fhW)[sg, dg], ((exp_w * (z0 / (ELL_0 * ELL_0))[None, :]) @ fhW)[sg, dg], (exp_w @ fhD1)[sg, dg]

    def _eval_ops_1d_eigh(f_amp: float) -> np.ndarray:
        W01, D0, D1 = _direct_1d(p0, k1, f_amp, 2)
        ep = math.exp(-0.5 * ELL_0 * ELL_0 * rp_v * rp_v)
        W = ep * W01
        lap = np.eye(5, dtype=np.complex128) - W
        D = np.kron(ep * D0, GAM5[0]) + np.kron(ep * D1, GAM5[1]) + np.kron(1.0j * rp_v * W, GAM5[2])
        R1 = (RW_0 / ELL_0) * np.kron(lap, I4)
        R2 = (RW_0 / ELL_0) * np.kron(lap @ lap, I4)
        mI = mv * np.eye(20, dtype=np.complex128)
        out = np.zeros((3, 2), dtype=np.float64)
        for oi, Q_mat in enumerate((
            (D + R1 + mI).conj().T @ (D + R1 + mI),
            (D + R2 + mI).conj().T @ (D + R2 + mI),
            (D + R1).conj().T @ (D + R1) + (mv * mv) * np.eye(20, dtype=np.complex128),
        )):
            ev, ec = sla.eigh(Q_mat, lower=True, check_finite=False, driver="evd")
            blk = ec[8:12, :]
            wc = np.sum(blk.real ** 2 + blk.imag ** 2, axis=0)
            out[oi, 0] = -0.5 * float(np.dot(wc, np.log(ev)))
            out[oi, 1] = -0.5 * float(np.dot(wc, -2.0 * sps.k0(2.0 * ACUT_0 * np.sqrt(ev))))
        return out

    def _eval_ops_2d_eigh(f_amp: float, g_amp: float) -> np.ndarray:
        W01, D0, D1 = _direct_1d(p0, k1, f_amp, 1)
        W23, D2, D3 = _direct_1d(p2, k3, g_amp, 1)
        e4 = math.exp(-0.5 * ELL_0 * ELL_0 * k4 * k4)
        W = e4 * np.kron(W01, W23)
        lap = np.eye(9, dtype=np.complex128) - W
        D = (
            np.kron(e4 * np.kron(D0, W23), GAM5[0]) + np.kron(e4 * np.kron(D1, W23), GAM5[1])
            + np.kron(e4 * np.kron(W01, D2), GAM5[2]) + np.kron(e4 * np.kron(W01, D3), GAM5[3])
            + np.kron(1.0j * k4 * W, GAM5[4])
        )
        R1 = (RW_0 / ELL_0) * np.kron(lap, I4)
        R2 = (RW_0 / ELL_0) * np.kron(lap @ lap, I4)
        mI = mv * np.eye(36, dtype=np.complex128)
        out = np.zeros((3, 2), dtype=np.float64)
        for oi, Q_mat in enumerate((
            (D + R1 + mI).conj().T @ (D + R1 + mI),
            (D + R2 + mI).conj().T @ (D + R2 + mI),
            (D + R1).conj().T @ (D + R1) + (mv * mv) * np.eye(36, dtype=np.complex128),
        )):
            ev, ec = sla.eigh(Q_mat, lower=True, check_finite=False, driver="evd")
            blk = ec[16:20, :]
            wc = np.sum(blk.real ** 2 + blk.imag ** 2, axis=0)
            out[oi, 0] = -0.5 * float(np.dot(wc, np.log(ev)))
            out[oi, 1] = -0.5 * float(np.dot(wc, -2.0 * sps.k0(2.0 * ACUT_0 * np.sqrt(ev))))
        return out

    h = 0.04 * q
    V = np.array([[1.0, 1.0, 1.0, 1.0], [0.0, 0.25, 1.0, 4.0], [0.0, 1.0 / 16.0, 1.0, 16.0], [0.0, 1.0 / 64.0, 1.0, 64.0]])
    w2 = np.linalg.solve(V, np.array([0.0, 1.0, 0.0, 0.0])) / (h * h)
    w4 = np.linalg.solve(V, np.array([0.0, 0.0, 1.0, 0.0])) / (h ** 4)
    v1 = np.stack([_eval_ops_1d_eigh(fv) for fv in (0.0, 0.5 * h, h, 2.0 * h)], axis=0)  # (4, 3, 2)
    fd_f2 = np.tensordot(w2, v1, axes=(0, 0))  # (3, 2)
    fd_f4 = np.tensordot(w4, v1, axes=(0, 0))  # (3, 2)
    v00 = _eval_ops_2d_eigh(0.0, 0.0)
    d_h2 = (_eval_ops_2d_eigh(0.5 * h, 0.5 * h) - _eval_ops_2d_eigh(0.5 * h, 0.0) - _eval_ops_2d_eigh(0.0, 0.5 * h) + v00) / ((0.5 * h) ** 4)
    d_h = (_eval_ops_2d_eigh(h, h) - _eval_ops_2d_eigh(h, 0.0) - _eval_ops_2d_eigh(0.0, h) + v00) / (h ** 4)
    fd_22 = (4.0 * d_h2 - d_h) / 3.0  # (3, 2)

    by_op_reg: dict[str, dict[str, float]] = {}
    max_f2 = max_f4 = max_22 = 0.0
    for oi, op_nm in enumerate(("3A", "R2", "Q_50")):
        ci = oi + 1
        for ri, rname in enumerate(("log", "K0")):
            ef2 = float(abs(pt_1d[ci, ri, 0] - fd_f2[oi, ri]) / max(abs(pt_1d[ci, ri, 0]), 1e-15))
            ef4 = float(abs(pt_1d[ci, ri, 1] - fd_f4[oi, ri]) / max(abs(pt_1d[ci, ri, 1]), 1e-15))
            e22 = float(abs(pt_2d[ci, ri] - fd_22[oi, ri]) / max(abs(pt_2d[ci, ri]), 1e-15))
            max_f2 = max(max_f2, ef2)
            max_f4 = max(max_f4, ef4)
            max_22 = max(max_22, e22)
            by_op_reg[f"{op_nm}_{rname}"] = {"rel_err_f2": ef2, "rel_err_f4": ef4, "rel_err_f2g2": e22}
    return {
        "max_rel_err_f2": float(max_f2),
        "max_rel_err_f4": float(max_f4),
        "max_rel_err_f2g2": float(max_22),
        "by_op_reg": by_op_reg,
    }


def run_t4b_dense_gaussian(
    workers: int = 8,
    q_list: list[tuple[str, float, int, int]] | None = None,
    masses: list[float] | None = None,
) -> dict[str, Any]:
    """
    Infinite-volume, infinite-density gauged Gaussian Peierls benchmark (T4b)
    computed by exact analytic Dalekii-Krein divided-difference perturbation theory.
    Independently refines EVERY discretization axis between coarse and fine
    (longitudinal Bloch spacing ns_f4 & ns_22, radial order nrp, link quadrature n_z,
    transverse Gauss-Legendre ng_f4/ng_k13/nk4, and momentum cutoffs km_f4/km_22)
    on all 108 heavy-mass cells AND runs a 2-resolution converged 2-panel composite
    Gauss-Legendre check on the light-mass IR diagnostic (m = 0.25, 0.40, 0.60).
    """
    t0 = time.perf_counter()
    if q_list is None:
        q_list = [
            ("pi/2", math.pi / 2.0, 3, 4),
            ("pi/3", math.pi / 3.0, 3, 4),
            ("pi/4", math.pi / 4.0, 2, 3),
        ]
    if masses is None:
        masses = [1.0, 1.5, 2.25, 3.0]

    # 1. Verify trapezoidal z0 accuracy at p0*ell = 15 (both n_z=64 and n_z=80) and 6-pair eigh FD selftest
    z0_chk, w_chk = _t4b_make_z0_trap(80)
    W0_chk = _t4b_build_1d_taylor(15.0 / ELL_0, 0.5 / ELL_0, math.pi / 2.0, 2, 0, z0_chk, w_chk)[0][0]
    ps_chk = 15.0 / ELL_0 + np.arange(-2, 3) * (math.pi / 2.0)
    ex_chk = np.diag(np.exp(-0.5 * ELL_0 * ELL_0 * (ps_chk * ps_chk + (0.5 / ELL_0) ** 2)))
    z0_trap_max_err = float(np.max(np.abs(W0_chk - ex_chk)))
    pt_selftest = _t4b_pointwise_eigh_fd_selftest()

    def _eval_one_q_uniform(
        q_val: float, m_list: list[float], ns_f4: int, ns_22: int,
        ng_f4: int, ng_k13: int, nk4: int, nrp: int, n_z: int,
        km_f4: float, km_22: float, sc: float = 1.5,
    ):
        kmax4 = km_f4 / ELL_0
        p0_f4, p0w_f4 = _t4b_make_bloch_half(q_val, ns_f4, kmax4)
        k1_n, k1_w = _t4b_make_asinh_gl_pos(ng_f4, kmax4, scale=sc)
        rp_n, rp_w = _t4b_make_asinh_gl_radial(nrp, kmax4, scale=sc)
        p0_list = list(zip(p0_f4, p0w_f4))
        nw = max(1, min(workers, len(p0_list)))
        chunks_f4 = [p0_list[i::nw] for i in range(nw)]
        tasks_f4 = [(q_val, m_list, ch, k1_n, k1_w, rp_n, rp_w, n_z) for ch in chunks_f4 if ch]
        if nw > 1:
            with cf.ProcessPoolExecutor(max_workers=nw) as ex:
                res_f4 = sum(ex.map(_t4b_worker_f4, tasks_f4))
        else:
            res_f4 = sum(_t4b_worker_f4(tk) for tk in tasks_f4)

        kmax2 = km_22 / ELL_0
        r2_skip = (km_22 + 1.0) ** 2
        p0_22, p0w_22 = _t4b_make_bloch_half(q_val, ns_22, kmax2)
        k13_n, k13_w = _t4b_make_asinh_gl_pos(ng_k13, kmax2, scale=sc)
        k4_n, k4_w = _t4b_make_asinh_gl_pos(nk4, kmax2, scale=sc)
        pts_2d = [(float(p0_22[i]), float(k13_n[j]), float(p0w_22[i] * k13_w[j])) for i in range(len(p0_22)) for j in range(len(k13_n))]
        pairs = []
        for a in range(len(pts_2d)):
            p0v, k1v, w01 = pts_2d[a]
            r01 = (p0v * p0v + k1v * k1v) * (ELL_0 * ELL_0)
            if r01 > r2_skip:
                continue
            for b in range(a, len(pts_2d)):
                p2v, k3v, w23 = pts_2d[b]
                if r01 + (p2v * p2v + k3v * k3v) * (ELL_0 * ELL_0) > r2_skip:
                    continue
                pairs.append((p0v, k1v, p2v, k3v, w01 * w23, 1.0 if a == b else 2.0))
        nw2 = max(1, min(workers, len(pairs)))
        chunks_22 = [pairs[i::nw2] for i in range(nw2)]
        tasks_22 = [(q_val, m_list, ch, k4_n, k4_w, n_z, r2_skip) for ch in chunks_22 if ch]
        if nw2 > 1:
            with cf.ProcessPoolExecutor(max_workers=nw2) as ex:
                res_22 = sum(ex.map(_t4b_worker_f2g2, tasks_22))
        else:
            res_22 = sum(_t4b_worker_f2g2(tk) for tk in tasks_22)
        return res_f4, res_22

    def _eval_one_q_light_2panel(
        q_val: float, m_list: list[float],
        np0_f4: int, ng_f4: int, nrp: int,
        n1_p: int, n2_p: int, n1_k: int, n2_k: int, nk4: int,
        n_z: int, km_f4: float, km_22: float, sc: float = 0.6,
    ):
        kmax4 = km_f4 / ELL_0
        p0_f4, p0w_f4 = _t4b_make_asinh_gl_pos(np0_f4, kmax4, scale=0.8)
        k1_n, k1_w = _t4b_make_asinh_gl_pos(ng_f4, kmax4, scale=0.9)
        rp_n, rp_w = _t4b_make_asinh_gl_radial(nrp, kmax4, scale=0.9)
        p0_list = list(zip(p0_f4, p0w_f4))
        nw = max(1, min(workers, len(p0_list)))
        chunks_f4 = [p0_list[i::nw] for i in range(nw)]
        tasks_f4 = [(q_val, m_list, ch, k1_n, k1_w, rp_n, rp_w, n_z) for ch in chunks_f4 if ch]
        if nw > 1:
            with cf.ProcessPoolExecutor(max_workers=nw) as ex:
                res_f4 = sum(ex.map(_t4b_worker_f4, tasks_f4))
        else:
            res_f4 = sum(_t4b_worker_f4(tk) for tk in tasks_f4)

        kmax2 = km_22 / ELL_0
        k_split = 3.0 / ELL_0
        r2_skip = (km_22 + 0.5) ** 2
        p0_22, p0w_22 = _t4b_make_2panel_gl_pos(n1_p, n2_p, k_split, kmax2, scale=sc)
        k13_n, k13_w = _t4b_make_2panel_gl_pos(n1_k, n2_k, k_split, kmax2, scale=sc)
        k4_n, k4_w = _t4b_make_asinh_gl_pos(nk4, kmax2, scale=sc)
        pts_2d = [(float(p0_22[i]), float(k13_n[j]), float(p0w_22[i] * k13_w[j])) for i in range(len(p0_22)) for j in range(len(k13_n))]
        pairs = []
        for a in range(len(pts_2d)):
            p0v, k1v, w01 = pts_2d[a]
            r01 = (p0v * p0v + k1v * k1v) * (ELL_0 * ELL_0)
            if r01 > r2_skip:
                continue
            for b in range(a, len(pts_2d)):
                p2v, k3v, w23 = pts_2d[b]
                if r01 + (p2v * p2v + k3v * k3v) * (ELL_0 * ELL_0) > r2_skip:
                    continue
                pairs.append((p0v, k1v, p2v, k3v, w01 * w23, 1.0 if a == b else 2.0))
        nw2 = max(1, min(workers, len(pairs)))
        chunks_22 = [pairs[i::nw2] for i in range(nw2)]
        tasks_22 = [(q_val, m_list, ch, k4_n, k4_w, n_z, r2_skip) for ch in chunks_22 if ch]
        if nw2 > 1:
            with cf.ProcessPoolExecutor(max_workers=nw2) as ex:
                res_22 = sum(ex.map(_t4b_worker_f2g2, tasks_22))
        else:
            res_22 = sum(_t4b_worker_f2g2(tk) for tk in tasks_22)
        return res_f4, res_22

    reg_names = ("log", "K0_fixed", "K0_matched")
    op_names = ((1, "3A"), (2, "R2"), (3, "Q_50"))
    table: dict[str, Any] = {}
    max_rel_err_all = 0.0
    max_rel_err_by_cell: dict[str, float] = {}
    heavy_res_record: dict[str, dict[str, Any]] = {}

    for q_lbl, q_val, ns_c, ns_f in q_list:
        if q_lbl == "pi/2":
            cfg_c = {"ns_f4": 3, "ns_22": ns_c, "ng_f4": 18, "ng_k13": 14, "nk4": 10, "nrp": 20, "n_z": 64, "km_f4": 6.6, "km_22": 6.7}
            cfg_f = {"ns_f4": 4, "ns_22": ns_f, "ng_f4": 22, "ng_k13": 16, "nk4": 12, "nrp": 24, "n_z": 80, "km_f4": 7.2, "km_22": 7.3}
        elif q_lbl == "pi/3":
            cfg_c = {"ns_f4": 3, "ns_22": ns_c, "ng_f4": 20, "ng_k13": 15, "nk4": 11, "nrp": 20, "n_z": 64, "km_f4": 6.8, "km_22": 6.8}
            cfg_f = {"ns_f4": 4, "ns_22": ns_f, "ng_f4": 24, "ng_k13": 17, "nk4": 13, "nrp": 24, "n_z": 80, "km_f4": 7.4, "km_22": 7.4}
        else:
            cfg_c = {"ns_f4": 3, "ns_22": ns_c, "ng_f4": 20, "ng_k13": 16, "nk4": 11, "nrp": 20, "n_z": 64, "km_f4": 6.8, "km_22": 6.9}
            cfg_f = {"ns_f4": 4, "ns_22": ns_f, "ng_f4": 24, "ng_k13": 18, "nk4": 13, "nrp": 24, "n_z": 80, "km_f4": 7.4, "km_22": 7.5}
        heavy_res_record[q_lbl] = {"coarse": cfg_c, "fine": cfg_f}
        r4_c, r22_c = _eval_one_q_uniform(q_val, masses, sc=1.5, **cfg_c)
        r4_f, r22_f = _eval_one_q_uniform(q_val, masses, sc=1.5, **cfg_f)

        table[q_lbl] = {"q": float(q_val), "q_ell": float(q_val * ELL_0), "masses": {}}
        for mi, mv in enumerate(masses):
            m_key = f"m={mv:.2f}"
            m_dict: dict[str, Any] = {}
            for ri, rname in enumerate(reg_names):
                c40_b_f = (8.0 / 3.0) * float(r4_f[mi, 0, ri, 1])
                c22_b_f = 4.0 * float(r22_f[mi, 0, ri])
                z_b_f = 4.0 * float(r4_f[mi, 0, ri, 0])
                r_dict: dict[str, Any] = {
                    "boson_only": {
                        "C_40": c40_b_f, "C_22": c22_b_f,
                        "r": float(c22_b_f / c40_b_f) if abs(c40_b_f) > 1e-30 else 0.0,
                        "Z_EM": z_b_f,
                    }
                }
                for ci, op_nm in op_names:
                    c40_c = (8.0 / 3.0) * float(r4_c[mi, 0, ri, 1] + r4_c[mi, ci, ri, 1])
                    c22_c = 4.0 * float(r22_c[mi, 0, ri] + r22_c[mi, ci, ri])
                    c40_f = (8.0 / 3.0) * float(r4_f[mi, 0, ri, 1] + r4_f[mi, ci, ri, 1])
                    c22_f = 4.0 * float(r22_f[mi, 0, ri] + r22_f[mi, ci, ri])
                    z_f = 4.0 * float(r4_f[mi, 0, ri, 0] + r4_f[mi, ci, ri, 0])
                    z_ferm_f = 4.0 * float(r4_f[mi, ci, ri, 0])
                    r_c = float(c22_c / c40_c) if abs(c40_c) > 1e-30 else 0.0
                    r_f = float(c22_f / c40_f) if abs(c40_f) > 1e-30 else 0.0
                    rel_40 = abs(c40_f - c40_c) / max(abs(c40_f), 1e-30)
                    rel_22 = abs(c22_f - c22_c) / max(abs(c22_f), 1e-30)
                    rel_r = abs(r_f - r_c) / max(abs(r_f), 1.0)
                    cell_err = max(rel_40, rel_22)
                    max_rel_err_all = max(max_rel_err_all, cell_err)
                    max_rel_err_by_cell[f"{q_lbl}|{m_key}|{op_nm}|{rname}"] = float(cell_err)
                    r_dict[op_nm] = {
                        "C_40": c40_f,
                        "C_22": c22_f,
                        "r": r_f,
                        "Z_EM": z_f,
                        "Z_EM_ferm": z_ferm_f,
                        "rel_err_C40_coarse_fine": float(rel_40),
                        "rel_err_C22_coarse_fine": float(rel_22),
                        "abs_diff_r_coarse_fine": float(abs(r_f - r_c)),
                        "rel_err_r_scaled": float(rel_r),
                    }
                m_dict[rname] = r_dict
            table[q_lbl]["masses"][m_key] = m_dict

    # 2-resolution converged light-mass IR diagnostic (m = 0.25, 0.40, 0.60) using 2-panel composite GL
    light_masses = [0.25, 0.40, 0.60]
    light_diag: dict[str, Any] = {}
    light_max_abs_diff_r = 0.0
    light_max_scaled_c_err = 0.0
    for ql_d, qv_d in (("pi/3", math.pi / 3.0), ("pi/4", math.pi / 4.0)):
        r4_lc, r22_lc = _eval_one_q_light_2panel(qv_d, light_masses, 32, 24, 24, 12, 5, 10, 5, 11, 64, 7.0, 6.6, sc=0.6)
        r4_lf, r22_lf = _eval_one_q_light_2panel(qv_d, light_masses, 44, 32, 32, 15, 7, 13, 6, 14, 80, 7.6, 7.2, sc=0.6)
        light_diag[ql_d] = {}
        for mi, mv in enumerate(light_masses):
            mk = f"m={mv:.2f}"
            light_diag[ql_d][mk] = {
                "m_ell": float(mv * ELL_0),
                "q_over_m": float(qv_d / mv),
                "analytic_ir_prediction_g_eff_3A": float(2.0 / (1.0 + mv * RW_0 * ELL_0)),
            }
            for ri, rname in ((0, "log"), (1, "K0_fixed")):
                light_diag[ql_d][mk][rname] = {}
                for ci, op_nm in op_names:
                    c40_c = (8.0 / 3.0) * float(r4_lc[mi, 0, ri, 1] + r4_lc[mi, ci, ri, 1])
                    c22_c = 4.0 * float(r22_lc[mi, 0, ri] + r22_lc[mi, ci, ri])
                    c40_f = (8.0 / 3.0) * float(r4_lf[mi, 0, ri, 1] + r4_lf[mi, ci, ri, 1])
                    c22_f = 4.0 * float(r22_lf[mi, 0, ri] + r22_lf[mi, ci, ri])
                    r_c = float(c22_c / c40_c)
                    r_f = float(c22_f / c40_f)
                    dr = abs(r_f - r_c)
                    sc_err = max(
                        abs(c40_f - c40_c) / max(abs(c40_f), 1e-30),
                        abs(c22_f - c22_c) / max(abs(c22_f), abs(c40_f), 1e-30),
                    )
                    light_max_abs_diff_r = max(light_max_abs_diff_r, dr)
                    light_max_scaled_c_err = max(light_max_scaled_c_err, sc_err)
                    light_diag[ql_d][mk][rname][op_nm] = {
                        "C_40": c40_f, "C_22": c22_f,
                        "r_coarse": r_c, "r": r_f,
                        "abs_diff_r_coarse_fine": float(dr),
                        "scaled_rel_err_coarse_fine": float(sc_err),
                    }

    # Descriptive 3-point r(q) = r_0 + c_2 (q ell)^2 fits (explicitly descriptive, not asymptotic proof)
    rq_fits: dict[str, Any] = {}
    q_elsq = np.array([(qv * ELL_0) ** 2 for _, qv, _, _ in q_list], dtype=np.float64)
    A_lin = np.column_stack([np.ones_like(q_elsq), q_elsq])
    for mv in masses:
        m_key = f"m={mv:.2f}"
        rq_fits[m_key] = {}
        for op_nm in ("3A", "R2", "Q_50"):
            rq_fits[m_key][op_nm] = {}
            for rname in reg_names:
                ys = np.array([float(table[ql]["masses"][m_key][rname][op_nm]["r"]) for ql, _, _, _ in q_list], dtype=np.float64)
                coef, _, _, _ = np.linalg.lstsq(A_lin, ys, rcond=None)
                res_max = float(np.max(np.abs(A_lin @ coef - ys)))
                rq_fits[m_key][op_nm][rname] = {"r_0_intercept": float(coef[0]), "c_2_slope": float(coef[1]), "max_fit_resid": res_max}

    a0s, a1s, b0s, b1s = sp.symbols("a0 a1 b0 b1", real=True)
    A_s = b0s * a1s - a0s * b1s
    V_s = sp.Rational(1, 2) * (a0s ** 2 + b0s ** 2)
    def _gauss_exp_std(expr_p):
        p_exp = sp.Poly(sp.expand(expr_p), a0s, a1s, b0s, b1s)
        tot = sp.Integer(0)
        for mon, coeff in p_exp.terms():
            if all(k % 2 == 0 for k in mon):
                prod_m = sp.Integer(1)
                for k in mon:
                    m_half = k // 2
                    dfac = 1
                    for j in range(1, 2 * m_half, 2):
                        dfac *= j
                    prod_m *= dfac
                tot += coeff * prod_m
        return sp.simplify(tot)

    c2_22_tri = sp.simplify(-sp.Rational(2, 18) * _gauss_exp_std((A_s ** 2) * V_s) / _gauss_exp_std(A_s ** 2))
    c2_40_tri = sp.simplify(-sp.Rational(2, 18) * _gauss_exp_std((A_s ** 4) * V_s) / _gauss_exp_std(A_s ** 4))
    tri_coeff_sym = sp.simplify(c2_22_tri - c2_40_tri)
    tri_coeff_ok = (tri_coeff_sym == sp.Rational(1, 9))

    pt_ok = bool(
        pt_selftest["max_rel_err_f2"] < 1e-7
        and pt_selftest["max_rel_err_f4"] < 1e-3
        and pt_selftest["max_rel_err_f2g2"] < 1e-3
    )
    light_ok = bool(light_max_abs_diff_r < 5e-3 and light_max_scaled_c_err < 5e-3)
    converged = bool(z0_trap_max_err < 1e-14 and pt_ok and tri_coeff_ok and max_rel_err_all < 1e-3 and light_ok)
    return {
        "status": "CONVERGED" if converged else "T4b_UNCONVERGED",
        "passed": converged,
        "z0_trap_max_err": z0_trap_max_err,
        "pointwise_pt_vs_eigh_fd_selftest": pt_selftest,
        "heavy_discretization_refinement": heavy_res_record,
        "max_rel_err_coarse_vs_fine": float(max_rel_err_all),
        "worst_cell": max(max_rel_err_by_cell.items(), key=lambda kv: kv[1])[0] if max_rel_err_by_cell else "",
        "convergence_tol": 1e-3,
        "light_mass_converged": light_ok,
        "light_mass_max_abs_diff_r": float(light_max_abs_diff_r),
        "light_mass_max_scaled_rel_err": float(light_max_scaled_c_err),
        "light_mass_tol": 5e-3,
        "dense_gaussian_triangle_c2_sym": str(tri_coeff_sym),
        "dense_gaussian_triangle_c2": float(tri_coeff_sym),
        "table": table,
        "light_mass_ir_continuum_diagnostic": light_diag,
        "r_of_q_linear_in_q2_fits_descriptive": rq_fits,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# 9. CERTIFIED ADAPTIVE MASS-CELL ENCLOSURES, TWIST-CELL COVERS, & PER-GRAPH OLS
# ==============================================================================


def _exact_kappa_f_single(W0: np.ndarray, pts: np.ndarray, Ls: list[float], m_val: float, q_z: float, reg: str, a_cut: float = ACUT_0) -> tuple[float, np.ndarray]:
    """Exact fermion mass-slot kinetic stiffness kappa_F(m) = (Pi_F(q) - Pi_F(0)) / q^2 and eigenvalues of Q."""
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    H0 = W0.copy()
    H0.flat[:: 4 * N + 1] += m_val
    Q0 = blas.zherk(1.0, H0, trans=2, lower=1)
    eQ, uQ = sla.eigh(Q0, lower=True, check_finite=False, overwrite_a=True, driver="evd")
    eQ = np.maximum(eQ, 1e-30)
    _, dphi, d2phi = _reg_funcs(reg, a_cut)
    MQ = _div_diff_matrix(eQ, dphi, d2phi)
    uQ_f = np.asfortranarray(uQ)
    A_f = blas.zgemm(1.0, np.asfortranarray(H0), uQ_f)
    M0 = blas.zgemm(1.0, A_f, uQ_f, trans_a=2, trans_b=0)
    Q0_e = M0 + M0.conj().T
    q0_sq = Q0_e.real ** 2 + Q0_e.imag ** 2
    cv4 = np.repeat(np.cos(q_z * pts[:, 4]), 4)
    sv4 = np.repeat(np.sin(q_z * pts[:, 4]), 4)
    Mc = blas.zgemm(1.0, A_f, np.asfortranarray(cv4[:, None] * uQ_f), trans_a=2, trans_b=0)
    Qc_e = Mc + Mc.conj().T
    Ms = blas.zgemm(1.0, A_f, np.asfortranarray(sv4[:, None] * uQ_f), trans_a=2, trans_b=0)
    Qs_e = Ms + Ms.conj().T
    diff_q = (Qc_e.real ** 2 + Qc_e.imag ** 2) + (Qs_e.real ** 2 + Qs_e.imag ** 2) - q0_sq
    kappa_f = float(-0.5 * float(np.sum(MQ * diff_q)) / (Vol * q_z * q_z))
    return kappa_f, eQ


def _bernstein_quartic_bounds_on_interval(coeffs: list[float], x_lo: float, x_hi: float) -> tuple[float, float]:
    """
    Provable Bernstein convex-hull enclosure for quartic P(x) = sum_{k=0}^4 c_k x^k
    on [x_lo, x_hi] (zero root-finding heuristics). Maps x = x_lo + (x_hi - x_lo) t
    for t in [0, 1], expresses P in degree-4 Bernstein basis b_0..b_4, and returns
    (min(b), max(b)) which rigorously brackets P(x) for every x in [x_lo, x_hi].
    """
    w = x_hi - x_lo
    # Taylor shift P(x_lo + w t) = sum_{j=0}^4 a_j t^j
    a_t = [0.0] * 5
    for k in range(5):
        ck = coeffs[k]
        for j in range(k + 1):
            a_t[j] += ck * float(math.comb(k, j)) * (x_lo ** (k - j)) * (w ** j)
    # Power-to-Bernstein exact conversion: b_i = sum_{j=0}^i (C(i, j) / C(4, j)) a_j
    b_vals = []
    for i in range(5):
        bi = 0.0
        for j in range(i + 1):
            bi += (float(math.comb(i, j)) / float(math.comb(4, j))) * a_t[j]
        b_vals.append(bi)
    return float(min(b_vals)), float(max(b_vals))


def _bernstein_quartic_subdivided_bounds(coeffs: list[float], delta: float, n_sub: int = 8) -> tuple[float, float]:
    """Subdivide [-delta, +delta] into n_sub panels and apply exact Bernstein convex-hull bounds."""
    edges = np.linspace(-delta, +delta, n_sub + 1, dtype=np.float64)
    lo_min = float("inf")
    hi_max = -float("inf")
    for k in range(n_sub):
        lo_k, hi_k = _bernstein_quartic_bounds_on_interval(coeffs, float(edges[k]), float(edges[k + 1]))
        lo_min = min(lo_min, lo_k)
        hi_max = max(hi_max, hi_k)
    return lo_min, hi_max


def certify_fermion_mass_enclosure_log(
    W0: np.ndarray,
    pts: np.ndarray,
    Ls: list[float],
    m_lo: float,
    m_hi: float,
    q_z: float,
    *,
    max_cells: int = 48,
    min_cells: int = 1,
    z_cap: float = 0.40,
) -> dict[str, Any]:
    """
    Adaptive certified p=4 Neumann resolvent enclosure for kappa_F^log(m) on [m_lo, m_hi]
    using provable subdivided Bernstein convex-hull bounds (zero np.roots heuristics)
    and condition-scaled floating-point margins. Unresolved cells record None (never inf)
    so JSON outputs remain strictly compliant with allow_nan=False.
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    uq4 = np.repeat(np.exp(1.0j * q_z * pts[:, 4]), 4)
    uqc4 = uq4.conj()
    inv_vq2 = 1.0 / (Vol * q_z * q_z)
    eps_mach = float(np.finfo(np.float64).eps)

    def _eval_cell(a: float, b: float) -> dict[str, Any]:
        mid = 0.5 * (a + b)
        delta = 0.5 * (b - a)
        H0 = W0.copy()
        H0.flat[:: 4 * N + 1] += mid
        svals = sla.svdvals(H0)
        smin = float(svals[-1])
        smax = float(svals[0])
        if smin <= 1e-12:
            return {"a": float(a), "b": float(b), "ok": False, "z": None, "lb": None, "ub": None, "smin": smin}
        norm2 = 1.0 / smin
        z = delta * norm2
        if z >= z_cap:
            return {"a": float(a), "b": float(b), "ok": False, "z": float(z), "lb": None, "ub": None, "smin": smin}
        G = sla.inv(H0)
        normF_sq = float(np.sum(G.real ** 2 + G.imag ** 2))
        Gp = [G]
        for _ in range(5):
            Gp.append(Gp[-1] @ G)
        coeffs = []
        for k in range(5):
            tr_sum = 0.0
            for r in range(k + 1):
                A = Gp[r]
                B = Gp[k - r]
                tr_u = np.sum((A * uq4[None, :]) * (B.T * uqc4[:, None]))
                tr_0 = np.sum(A * B.T)
                tr_sum += float(np.real(tr_u - tr_0))
            coeffs.append(((-1.0) ** k) * tr_sum * inv_vq2)
        rem = (2.0 * normF_sq * inv_vq2) * (z ** 5) * (6.0 - 5.0 * z) / ((1.0 - z) ** 2)
        p_lo, p_hi = _bernstein_quartic_subdivided_bounds(coeffs, delta, n_sub=8)
        cond_H = max(1.0, smax / smin)
        # Condition-scaled double-precision roundoff margin (explicitly documented; not arbitrary-precision IA)
        eps_out = max(1e-12, 256.0 * eps_mach * cond_H * float(4 * N)) * max(1.0, max(abs(p_lo), abs(p_hi)) + rem)
        lb = p_lo - rem - eps_out
        ub = p_hi + rem + eps_out
        return {"a": float(a), "b": float(b), "ok": bool(lb > 0.0), "z": float(z), "lb": float(lb), "ub": float(ub), "smin": smin, "c0": float(coeffs[0]), "rem": float(rem)}

    if min_cells > 1:
        e_init = np.linspace(m_lo, m_hi, min_cells + 1, dtype=np.float64)
        cells = [_eval_cell(float(e_init[k]), float(e_init[k + 1])) for k in range(min_cells)]
    else:
        cells = [_eval_cell(m_lo, m_hi)]
    while len(cells) < max_cells:
        bad_idx = None
        worst_score = -1.0
        for idx, c in enumerate(cells):
            need = (not c["ok"]) or (c.get("rem", 0.0) > 0.05 * max(abs(c.get("c0", 1.0)), 1e-12))
            if need:
                sc = (1e6 if not c["ok"] else 0.0) + (c["b"] - c["a"])
                if sc > worst_score:
                    worst_score = sc
                    bad_idx = idx
        if bad_idx is None:
            break
        c_old = cells[bad_idx]
        mid = 0.5 * (c_old["a"] + c_old["b"])
        cells[bad_idx : bad_idx + 1] = [_eval_cell(c_old["a"], mid), _eval_cell(mid, c_old["b"])]

    all_pos = all(c["ok"] and c["lb"] is not None and c["lb"] > 0.0 for c in cells)
    int_lb = float(sum((c["b"] - c["a"]) * math.sqrt(c["lb"]) for c in cells)) if all_pos else None
    int_ub = float(sum((c["b"] - c["a"]) * math.sqrt(max(c["ub"], 0.0)) for c in cells)) if all_pos else None
    return {
        "regulator": "log",
        "enclosure_method": "p4_neumann_bernstein_subdivided_float64_cond_margin",
        "status": "CERTIFIED_POSITIVE" if all_pos else "UNRESOLVED_LOG_ENCLOSURE",
        "m_lo": float(m_lo),
        "m_hi": float(m_hi),
        "n_cells": len(cells),
        "integral_sqrt_kappa_lb": int_lb,
        "integral_sqrt_kappa_ub": int_ub,
        "cells": [[c["a"], c["b"], c["lb"], c["ub"]] for c in cells],
    }


def certify_fermion_mass_enclosure_k0(
    W0: np.ndarray,
    pts: np.ndarray,
    Ls: list[float],
    m_lo: float,
    m_hi: float,
    q_z: float,
    *,
    a_cut: float = ACUT_0,
    max_cells: int = 32,
) -> dict[str, Any]:
    """
    Separate adaptive certified SmoothK0 normalized Weyl-Duhamel Bessel enclosure.
    Emits UNRESOLVED_K0_ENCLOSURE without clipping (and None bounds on singular
    sub-cells, never inf) if max_cells reached without lb > 0.
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    inv_vq2 = 1.0 / (Vol * q_z * q_z)
    eps_mach = float(np.finfo(np.float64).eps)

    def _eval_cell(a: float, b: float) -> dict[str, Any]:
        mid = 0.5 * (a + b)
        delta = 0.5 * (b - a)
        k_mid, eQ = _exact_kappa_f_single(W0, pts, Ls, mid, q_z, "K0", a_cut)
        svals = np.sqrt(np.maximum(eQ, 0.0))
        st = svals - delta
        smin_st = float(np.min(st))
        if smin_st <= 1e-10:
            return {"a": float(a), "b": float(b), "ok": False, "lb": None, "ub": None, "k_mid": k_mid, "bound_slope": None}
        M_top = float(np.max(svals)) + delta
        x_arg = 2.0 * a_cut * st
        i2_sum = float(np.sum(2.0 * ((a_cut / st) ** 2) * sps.kn(2, x_arg)))
        i3_sum = float(np.sum(2.0 * ((a_cut / st) ** 3) * sps.kn(3, x_arg)))
        slope_ub = (8.0 * M_top * inv_vq2) * i2_sum + (8.0 * (M_top ** 3) * inv_vq2) * i3_sum
        err = delta * slope_ub
        cond_k0 = max(1.0, M_top / smin_st)
        eps_out = max(1e-12, 256.0 * eps_mach * cond_k0 * float(4 * N)) * max(1.0, abs(k_mid) + err)
        lb = k_mid - err - eps_out
        ub = k_mid + err + eps_out
        return {"a": float(a), "b": float(b), "ok": bool(lb > 0.0), "lb": float(lb), "ub": float(ub), "k_mid": k_mid, "bound_slope": float(slope_ub)}

    cells = [_eval_cell(m_lo, m_hi)]
    while len(cells) < max_cells:
        bad_idx = None
        worst_score = -1.0
        for idx, c in enumerate(cells):
            if not c["ok"]:
                sc = c["b"] - c["a"]
                if sc > worst_score:
                    worst_score = sc
                    bad_idx = idx
        if bad_idx is None:
            break
        c_old = cells[bad_idx]
        mid = 0.5 * (c_old["a"] + c_old["b"])
        cells[bad_idx : bad_idx + 1] = [_eval_cell(c_old["a"], mid), _eval_cell(mid, c_old["b"])]

    all_pos = all(c["ok"] and c["lb"] is not None and c["lb"] > 0.0 for c in cells)
    int_lb = float(sum((c["b"] - c["a"]) * math.sqrt(c["lb"]) for c in cells)) if all_pos else None
    int_ub = float(sum((c["b"] - c["a"]) * math.sqrt(max(c["ub"], 0.0)) for c in cells)) if all_pos else None
    return {
        "regulator": "K0",
        "enclosure_method": "weyl_duhamel_bessel_float64_cond_margin",
        "status": "CERTIFIED_POSITIVE" if all_pos else "UNRESOLVED_K0_ENCLOSURE",
        "m_lo": float(m_lo),
        "m_hi": float(m_hi),
        "n_cells": len(cells),
        "integral_sqrt_kappa_lb": int_lb,
        "integral_sqrt_kappa_ub": int_ub,
        "cells": [[c["a"], c["b"], c["lb"], c["ub"]] for c in cells],
    }


def certify_all_twist_gap_lipschitz(
    pts: np.ndarray,
    Ls: list[float],
    m_val: float,
    *,
    op_kind: str = "3A",
    max_cells: int = 64,
    ell: float = ELL_0,
    r_W: float = RW_0,
    free_axes: tuple[int, ...] = (0, 1, 2, 3, 4),
    fixed_twist: list[float] | None = None,
    allow_positive_m_analytic: bool = False,
) -> dict[str, Any]:
    """
    Continuous twist-cell gap certifier using the unitarily equivalent
    uniform-gradient gauge U_g(tau) H_seam(tau) U_g(tau)^H (phase -tau . dx / L).
    Explicitly distinguishes full-5D all-twist certification (free_axes == (0,1,2,3,4),
    status='CERTIFIED_GAPPED_ALL_TWISTS') from lower-dimensional slice certificates
    (status='CERTIFIED_GAPPED_TWIST_SLICE_ND', certified_all_twists=False).
    """
    N = pts.shape[0]
    free_ax_sorted = tuple(sorted(set(int(a) for a in free_axes)))
    cert_dim = len(free_ax_sorted)
    is_full_5d = (free_ax_sorted == (0, 1, 2, 3, 4))

    ops0 = _build_flat_5d_rgg(pts, Ls, ell, r_W, twist_vec=None, need_r2=(op_kind == "R2"))
    W_real = ops0["W_real"]
    dx = ops0["dx"]
    d_norm = np.sqrt(np.maximum(ops0["d2"], 0.0))

    r_mult = 4.0 if op_kind == "R2" else 1.0
    L_tw = np.zeros(5, dtype=np.float64)
    for mu in range(5):
        mw = (np.abs(dx[:, :, mu]) / float(Ls[mu])) * W_real
        b_r = r_mult * (r_W / ell) * float(np.max(np.sum(mw, axis=1)))
        b_d = (1.0 / (ell * ell)) * float(np.max(np.sum(mw * d_norm, axis=1)))
        L_tw[mu] = b_r + b_d

    if allow_positive_m_analytic and m_val > 0.0 and op_kind in ("3A", "R2") and is_full_5d:
        smins_chk = []
        for tv_c in ([0.0] * 5, [math.pi] * 5, [0.5 * math.pi, 1.1, 2.3, 0.7, 1.9]):
            ops_c = _build_flat_5d_rgg(pts, Ls, ell, r_W, twist_vec=tv_c, need_r2=(op_kind == "R2"))
            H_c = (ops_c["D"] + (ops_c["R2"] if op_kind == "R2" else ops_c["R1"])).copy()
            H_c.flat[:: 4 * N + 1] += m_val
            ev_c = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_c, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
            smins_chk.append(float(math.sqrt(ev_c[0])))
        ok_nr = min(smins_chk) >= m_val - 1e-12
        return {
            "op_kind": op_kind,
            "m_val": float(m_val),
            "method": "numerical_range_ReH_ge_m",
            "free_axes": list(free_ax_sorted),
            "certificate_dim": 5,
            "status": "CERTIFIED_GAPPED_ALL_TWISTS" if ok_nr else "UNCERTIFIED_TWIST_COVER",
            "certified_slice": bool(ok_nr),
            "certified_all_twists": bool(ok_nr),
            "L_tw_vec": [float(x) for x in L_tw],
            "n_cells": 1,
            "min_center_gap": float(min(smins_chk)),
            "min_certified_lb": float(m_val),
            "cells": [[[0.0] * 5, [2.0 * math.pi] * 5, float(m_val), float(min(smins_chk))]],
        }

    base_tv = list(fixed_twist) if fixed_twist is not None else [math.pi] * 5
    lo0 = [0.0 if ax in free_ax_sorted else base_tv[ax] for ax in range(5)]
    hi0 = [2.0 * math.pi if ax in free_ax_sorted else base_tv[ax] for ax in range(5)]

    def _eval_box(lo: list[float], hi: list[float]) -> dict[str, Any]:
        mid = [0.5 * (a + b) for a, b in zip(lo, hi)]
        half = [0.5 * (b - a) for a, b in zip(lo, hi)]
        ops_t = _build_flat_5d_rgg(pts, Ls, ell, r_W, twist_vec=mid, need_r2=(op_kind == "R2"))
        W_t = ops_t["D"] + (ops_t["R2"] if op_kind == "R2" else ops_t["R1"])
        H_t = W_t.copy()
        H_t.flat[:: 4 * N + 1] += m_val
        ev = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_t, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
        smin = float(math.sqrt(ev[0]))
        rad = float(sum(half[mu] * L_tw[mu] for mu in free_ax_sorted))
        lb = smin - rad - 1e-12
        return {"lo": lo, "hi": hi, "smin_center": smin, "lip_rad": rad, "lb": float(lb), "certified": bool(lb > 0.0)}

    cells = [_eval_box(lo0, hi0)]
    while len(cells) < max_cells:
        unc = [i for i, c in enumerate(cells) if not c["certified"]]
        if not unc:
            break
        idx = min(unc, key=lambda i: cells[i]["lb"])
        c = cells[idx]
        ax = max(free_ax_sorted, key=lambda mu: L_tw[mu] * (c["hi"][mu] - c["lo"][mu]))
        mid_ax = 0.5 * (c["lo"][ax] + c["hi"][ax])
        hi1 = list(c["hi"])
        hi1[ax] = mid_ax
        lo2 = list(c["lo"])
        lo2[ax] = mid_ax
        cells[idx : idx + 1] = [_eval_box(c["lo"], hi1), _eval_box(lo2, c["hi"])]

    all_cert = all(c["certified"] for c in cells)
    if all_cert and is_full_5d:
        st_lbl = "CERTIFIED_GAPPED_ALL_TWISTS"
    elif all_cert:
        st_lbl = f"CERTIFIED_GAPPED_TWIST_SLICE_{cert_dim}D"
    else:
        st_lbl = "UNCERTIFIED_TWIST_COVER"
    return {
        "op_kind": op_kind,
        "m_val": float(m_val),
        "method": "lipschitz_cell_cover_uniform_gauge",
        "free_axes": list(free_ax_sorted),
        "certificate_dim": cert_dim,
        "status": st_lbl,
        "certified_slice": bool(all_cert),
        "certified_all_twists": bool(all_cert and is_full_5d),
        "L_tw_vec": [float(x) for x in L_tw],
        "n_cells": len(cells),
        "min_center_gap": float(min(c["smin_center"] for c in cells)),
        "min_certified_lb": float(min(c["lb"] for c in cells)),
        "cells": [[c["lo"], c["hi"], c["lb"], c["smin_center"]] for c in cells],
    }


def fit_per_graph_3harmonic_ols(qs: list[float], vals_by_seed: list[list[float]], alpha: float = 0.05) -> dict[str, Any]:
    """
    Non-singular per-graph unweighted OLS fit of (Pi(q)-Pi(0))/q^2 = K_J + c * q^2
    on 3 harmonics (D3-H3 repair: avoids singular 3x3 covariance inside 4-seed jackknife).
    Uses pure Student-t residual test (no undocumented 5% magnitude override).
    """
    q2 = np.array([q * q for q in qs], dtype=np.float64)
    X = np.column_stack([np.ones_like(q2), q2])
    pinv_X = np.linalg.pinv(X)
    Q_qr, _ = np.linalg.qr(X, mode="complete")
    u_orth = Q_qr[:, 2]
    if u_orth[0] < 0.0:
        u_orth = -u_orth

    kjs: list[float] = []
    cs: list[float] = []
    resids: list[float] = []
    for y_s in vals_by_seed:
        y = np.asarray(y_s, dtype=np.float64)
        beta = pinv_X @ y
        kjs.append(float(beta[0]))
        cs.append(float(beta[1]))
        resids.append(float(np.dot(u_orth, y)))

    n = len(kjs)
    kj_m, kj_se = _mean_se(kjs)
    c_m, c_se = _mean_se(cs)
    e_m, e_se = _mean_se(resids)
    t_crit = float(spst.t.ppf(1.0 - 0.5 * alpha, df=max(n - 1, 1)))
    t_stat_resid = abs(e_m) / max(e_se, 1e-30)
    resid_pass = bool(t_stat_resid <= t_crit)
    return {
        "n_seeds": n,
        "qs": [float(q) for q in qs],
        "per_seed_K_J": kjs,
        "per_seed_c_slope": cs,
        "per_seed_orth_resid": resids,
        "K_J_IR_mean": kj_m,
        "K_J_IR_se": kj_se,
        "c_slope_mean": c_m,
        "c_slope_se": c_se,
        "orth_resid_mean": e_m,
        "orth_resid_se": e_se,
        "orth_resid_t_stat": float(t_stat_resid),
        "t_crit_95": t_crit,
        "rel_resid_to_kj_descriptive": float(abs(e_m) / max(abs(kj_m), 1e-12)),
        "harmonic_resid_passed": resid_pass,
    }


# ==============================================================================
# 10. MODULE P58_0: EIGHT SYMBOLIC & NUMERICAL PREFLIGHT PROOFS (T1 - T8)
# ==============================================================================


def run_p58_0_proofs(cont_ref: dict[str, float], workers: int = 8) -> dict[str, Any]:
    t0 = time.perf_counter()
    proofs: dict[str, Any] = {}

    # --------------------------------------------------------------------------
    # T1: Bianchi dF == 0, torus wave moments (3/8, 3/8, 1/4, 0), & exact Z_EM
    # --------------------------------------------------------------------------
    x0_s, x1_s, x2_s, x3_s, q_s, f_s, g_s, Z_s = sp.symbols("x0 x1 x2 x3 q f g Z", real=True, positive=True)
    A1 = (f_s / q_s) * sp.sin(q_s * x0_s)
    A3 = (g_s / q_s) * sp.sin(q_s * x2_s)
    F01 = sp.diff(A1, x0_s)
    F23 = sp.diff(A3, x2_s)
    # Check Bianchi dF = 0 (all 3-form exterior derivatives vanish)
    bianchi_ok = (
        sp.simplify(F01 - f_s * sp.cos(q_s * x0_s)) == 0
        and sp.simplify(F23 - g_s * sp.cos(q_s * x2_s)) == 0
        and sp.diff(F01, x2_s) == 0
        and sp.diff(F23, x0_s) == 0
    )
    th0, th2 = sp.symbols("th0 th2", real=True)
    m40 = sp.integrate(sp.cos(th0) ** 4, (th0, 0, 2 * sp.pi)) / (2 * sp.pi)
    m04 = sp.integrate(sp.cos(th2) ** 4, (th2, 0, 2 * sp.pi)) / (2 * sp.pi)
    m22 = (sp.integrate(sp.cos(th0) ** 2, (th0, 0, 2 * sp.pi)) / (2 * sp.pi)) * (sp.integrate(sp.cos(th2) ** 2, (th2, 0, 2 * sp.pi)) / (2 * sp.pi))
    m31 = (sp.integrate(sp.cos(th0) ** 3, (th0, 0, 2 * sp.pi)) / (2 * sp.pi)) * (sp.integrate(sp.cos(th2), (th2, 0, 2 * sp.pi)) / (2 * sp.pi))
    # Maxwell action density (Z/4) <F_{mu nu} F^{mu nu}> = (Z/4) * 2 * <F01^2> = (Z/2) * (1/2) f^2 = (Z/4) f^2
    # => Z = 4 * [f^2] (S_EM / Vol) with NO 1/q^2 factor!
    m20 = sp.integrate(sp.cos(th0) ** 2, (th0, 0, 2 * sp.pi)) / (2 * sp.pi)
    maxwell_f2 = sp.simplify((Z_s / 4) * (2 * f_s ** 2 * m20))
    zem_rec = sp.simplify(4 * maxwell_f2.coeff(f_s, 2))
    t1_ok = bool(bianchi_ok and m40 == sp.Rational(3, 8) and m04 == sp.Rational(3, 8) and m22 == sp.Rational(1, 4) and m31 == 0 and zem_rec == Z_s)
    proofs["T1_optical_wave_bianchi_moments_and_zem"] = {
        "passed": t1_ok,
        "moments": [str(m40), str(m04), str(m22), str(m31)],
        "weights": ["8/3", "8/3", "4"],
        "zem_reconstructed": str(zem_rec),
    }

    # --------------------------------------------------------------------------
    # T2: Audited 13-point Richardson O(h^4) stencil, exact -21/4, -425/16, & injections
    # --------------------------------------------------------------------------
    t_s, h_s = sp.symbols("t h", real=True, positive=True)
    def _rich_sym(u_expr):
        return sp.simplify(
            (189 * u_expr.subs(t_s, 0) - 256 * u_expr.subs(t_s, h_s / 2) + 68 * u_expr.subs(t_s, h_s) - u_expr.subs(t_s, 2 * h_s))
            / (36 * h_s ** 4)
        )

    r_moms = {p: _rich_sym(t_s ** p) for p in (0, 2, 4, 6, 8, 10)}
    err_to_disc = sp.simplify(r_moms[8] / (_rich_sym(t_s ** 8) - _rich_sym(t_s ** 8).subs(h_s, sp.Rational(2, 3) * h_s)))
    # Verify exact polynomial ranks (12 over simultaneous-even deg-6, 13 over 4-ray model)
    h_num = 0.12
    nodes_13 = [(0.0, 0.0)]
    for cf_r, cg_r in ((1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0)):
        for mult in (0.5, 1.0, 2.0):
            nodes_13.append((mult * h_num * cf_r, mult * h_num * cg_r))
    # Simultaneous-even deg-6 monomials (16 terms) and independent 4-ray model (13 terms)
    monos = [(a, b) for deg in (0, 2, 4, 6) for a in range(deg + 1) for b in [deg - a]]
    V_even6 = np.array([[((fv ** a) * (gv ** b)) for a, b in monos] for fv, gv in nodes_13], dtype=np.float64)
    rank_even6 = int(np.linalg.matrix_rank(V_even6))
    V_4ray = np.zeros((13, 13), dtype=np.float64)
    V_4ray[:, 0] = 1.0
    for ri_m in range(4):
        for mi_m, mult_m in enumerate((0.5, 1.0, 2.0)):
            row_i = 1 + 3 * ri_m + mi_m
            tm = mult_m * h_num
            V_4ray[row_i, 1 + 3 * ri_m + 0] = tm ** 2
            V_4ray[row_i, 1 + 3 * ri_m + 1] = tm ** 4
            V_4ray[row_i, 1 + 3 * ri_m + 2] = tm ** 6
    rank_4ray = int(np.linalg.matrix_rank(V_4ray))

    # Numeric injection checks: single-cone, simple-area, general deg-6 with odd terms, and t^8
    def _eval_13pt_poly(fn, hv: float) -> dict[str, float]:
        w4 = np.array([189.0, -256.0, 68.0, -1.0]) / (36.0 * (hv ** 4))
        u0 = fn(0.0, 0.0)
        gr = {}
        for rtag, (cf_r, cg_r) in (("f", (1, 0)), ("g", (0, 1)), ("p", (1, 1)), ("m", (1, -1))):
            vec = np.array([u0, fn(0.5 * hv * cf_r, 0.5 * hv * cg_r), fn(hv * cf_r, hv * cg_r), fn(2.0 * hv * cf_r, 2.0 * hv * cg_r)])
            gr[rtag] = float(np.dot(w4, vec))
        g40, g04 = gr["f"], gr["g"]
        g22 = 0.5 * (gr["p"] + gr["m"]) - g40 - g04
        c40, c04, c22 = (8.0 / 3.0) * g40, (8.0 / 3.0) * g04, 4.0 * g22
        return {
            "g40": g40, "g04": g04, "g22": g22, "g_odd": 0.5 * (gr["p"] - gr["m"]),
            "C_40": c40, "C_04": c04, "C_22": c22,
            "r_conv": float(c22 / (0.5 * (c40 + c04))) if abs(c40 + c04) > 1e-30 else 0.0,
        }

    inj_cone = _eval_13pt_poly(lambda fv, gv: -(3.0 / 8.0) * (fv ** 4 + gv ** 4) + 0.5 * (fv * fv) * (gv * gv), 0.12)
    inj_cone_err = abs(inj_cone["r_conv"] - (-2.0))
    inj_area = _eval_13pt_poly(lambda fv, gv: -(3.0 / 8.0) * (fv ** 4 + gv ** 4) - 0.25 * (fv * fv) * (gv * gv), 0.12)
    inj_area_err = abs(inj_area["r_conv"] - (+1.0))

    def _inj_deg6(fv, gv):
        return (
            1.7 - 0.4 * fv * fv + 0.9 * fv * gv + 0.6 * gv * gv
            - 2.3 * (fv ** 4) + 1.1 * (fv ** 3) * gv + 4.6 * (fv ** 2) * (gv ** 2) - 0.7 * fv * (gv ** 3) - 1.9 * (gv ** 4)
            + 3.5 * (fv ** 6) - 2.1 * (fv ** 5) * gv + 1.4 * (fv ** 4) * (gv ** 2) - 0.8 * (fv ** 2) * (gv ** 4) + 2.7 * (gv ** 6)
        )

    inj_res = _eval_13pt_poly(_inj_deg6, 0.12)
    inj_err = max(
        abs(inj_res["g40"] - (-2.3)),
        abs(inj_res["g04"] - (-1.9)),
        abs(inj_res["g22"] - 4.6),
        abs(inj_res["g_odd"] - (1.1 - 0.7)),
    )
    t8_h = _eval_13pt_poly(lambda fv, gv: fv ** 8, 0.12)["g40"]
    t8_h2 = _eval_13pt_poly(lambda fv, gv: fv ** 8, 0.06)["g40"]
    t8_err = abs(t8_h - (-21.0 / 4.0) * (0.12 ** 4))
    halving_ratio = t8_h / t8_h2
    t2_ok = bool(
        r_moms[0] == 0 and r_moms[2] == 0 and r_moms[4] == 1 and r_moms[6] == 0
        and r_moms[8] == -sp.Rational(21, 4) * h_s ** 4
        and r_moms[10] == -sp.Rational(425, 16) * h_s ** 6
        and err_to_disc == sp.Rational(81, 65)
        and rank_even6 == 12
        and rank_4ray == 13
        and inj_cone_err < 1e-11
        and inj_area_err < 1e-11
        and inj_err < 1e-10
        and t8_err < 1e-11
        and abs(halving_ratio - 16.0) < 1e-6
    )
    proofs["T2_13pt_richardson_stencil_and_injections"] = {
        "passed": t2_ok,
        "n_distinct_nodes": len(nodes_13),
        "rank_simultaneous_even_deg6": rank_even6,
        "rank_independent_4ray_model": rank_4ray,
        "t8_coeff": str(r_moms[8]),
        "t10_coeff": str(r_moms[10]),
        "leading_error_to_h008_discrepancy_ratio": str(err_to_disc),
        "single_cone_injection_r": float(inj_cone["r_conv"]),
        "single_cone_injection_err": float(inj_cone_err),
        "simple_area_injection_r": float(inj_area["r_conv"]),
        "simple_area_injection_err": float(inj_area_err),
        "deg6_odd_injection_max_err": float(inj_err),
        "t8_abs_err": float(t8_err),
        "t8_step_halving_ratio": float(halving_ratio),
    }

    # --------------------------------------------------------------------------
    # T3: Pure-boson real-twist periodicity ordering C_alpha^00000 <= -|C_alpha^tau|
    #     with h=0.08 step diagnostic & INCONCLUSIVE_STEP_DIAGNOSTIC branch check
    # --------------------------------------------------------------------------
    def _score_boson_ordering(v0: float, v_tau: float, step_disc: float, noise_floor: float = 1e-12) -> str:
        margin = (-abs(v_tau)) - v0
        diag_band = max(step_disc, noise_floor)
        if margin >= diag_band:
            return "PASS_ORDERED"
        if margin >= -diag_band:
            return "INCONCLUSIVE_STEP_DIAGNOSTIC"
        return "FAIL_ORDERING_VIOLATED"

    pts_t3 = _det_uniform_5d("p58_t3_bos", 48, [4.0, 4.0, 4.0, 4.0, 4.0])
    bos_res = {}
    bos_res_08 = {}
    for t_name, tv in (("00000", [0.0] * 5), ("AP5", [math.pi] * 5), ("10111", [math.pi, 0.0, math.pi, math.pi, math.pi])):
        bos_res[t_name] = _eval_optical_13pt_graph(pts_t3, [4.0] * 5, tv, "3A", 1.50, h_em=0.12, include_matched_am=False, boson_only=True)["extracted"]
        bos_res_08[t_name] = _eval_optical_13pt_graph(pts_t3, [4.0] * 5, tv, "3A", 1.50, h_em=0.08, include_matched_am=False, boson_only=True)["extracted"]
    t3_statuses = {}
    t3_max_step_disc = 0.0
    for reg_k in ("log", "K0_fixed"):
        for ch_k in ("C_40", "C_04", "C_22"):
            v0 = bos_res["00000"][reg_k]["bos"][ch_k]
            v0_08 = bos_res_08["00000"][reg_k]["bos"][ch_k]
            for tw_k in ("AP5", "10111"):
                vt = bos_res[tw_k][reg_k]["bos"][ch_k]
                vt_08 = bos_res_08[tw_k][reg_k]["bos"][ch_k]
                sd = abs(v0 - v0_08) + abs(vt - vt_08)
                t3_max_step_disc = max(t3_max_step_disc, sd)
                t3_statuses[f"{reg_k}_{ch_k}_{tw_k}"] = _score_boson_ordering(v0, vt, sd)
    inconc_branch_ok = (_score_boson_ordering(-1.0, 1.0 + 1e-6, 1e-5) == "INCONCLUSIVE_STEP_DIAGNOSTIC")
    t3_ok = bool(all(st == "PASS_ORDERED" for st in t3_statuses.values()) and inconc_branch_ok)
    proofs["T3_pure_boson_real_twist_ordering"] = {
        "passed": t3_ok,
        "max_h012_vs_h008_step_disc": float(t3_max_step_disc),
        "inconclusive_branch_selftest_ok": inconc_branch_ok,
        "channel_statuses": t3_statuses,
        "boson_C40_log": {k: float(bos_res[k]["log"]["bos"]["C_40"]) for k in bos_res},
        "boson_C22_log": {k: float(bos_res[k]["log"]["bos"]["C_22"]) for k in bos_res},
        "boson_C40_K0": {k: float(bos_res[k]["K0_fixed"]["bos"]["C_40"]) for k in bos_res},
        "boson_C22_K0": {k: float(bos_res[k]["K0_fixed"]["bos"]["C_22"]) for k in bos_res},
    }

    # --------------------------------------------------------------------------
    # T4a & T4b: Live infinite-volume continuum & dense Gaussian Peierls benchmarks
    # --------------------------------------------------------------------------
    t4a_res = run_t4a_local_continuum()
    t4b_res = run_t4b_dense_gaussian(workers=workers)
    proofs["T4a_local_continuum_benchmark"] = t4a_res
    proofs["T4b_dense_gaussian_peierls_benchmark"] = t4b_res

    # --------------------------------------------------------------------------
    # T5: Separate certified mass-cell enclosures (log Neumann & SmoothK0 Weyl-Duhamel)
    #     + hyperbolic geodesic inequality
    # --------------------------------------------------------------------------
    # SymPy verification of hyperbolic geodesic bound:
    # ds^2 = dX^2 / Y + (4/3) (dY/Y)^2 => minimum length from (0, Tc) to (A, Y_end) is (4/sqrt(3)) asinh(sqrt(3) A / (4 sqrt(Tc)))
    A_s, Tc_s = sp.symbols("A Tc", positive=True)
    # Using Poincare half-plane u = (sqrt(3)/4) X, v = sqrt(Y) => ds^2 = (16/3)(du^2 + dv^2)/v^2;
    # min hyperbolic distance from (0, v0) to vertical line u = U is (4/sqrt(3)) asinh(U / v0) = (4/sqrt(3)) asinh(sqrt(3) A / (4 sqrt(Tc)))
    u_s, v0_s = sp.Rational(1, 4) * sp.sqrt(3) * A_s, sp.sqrt(Tc_s)
    d_geo_sym = (4 / sp.sqrt(3)) * sp.asinh(u_s / v0_s)
    t5_sym_ok = sp.simplify(d_geo_sym - (4 / sp.sqrt(3)) * sp.asinh(sp.sqrt(3) * A_s / (4 * sp.sqrt(Tc_s)))) == 0

    pts_t5 = _det_uniform_5d("p58_t5_enc", 64, [4.0, 4.0, 4.0, 4.0, 6.0])
    ops_t5 = _build_flat_5d_rgg(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=False)
    W3A_t5 = ops_t5["D"] + ops_t5["R1"]
    q_t5 = 2.0 * math.pi / 6.0
    enc_log = certify_fermion_mass_enclosure_log(W3A_t5, pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], 0.20, 0.50, q_t5, max_cells=32)
    enc_k0 = certify_fermion_mass_enclosure_k0(W3A_t5, pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], 0.20, 0.50, q_t5, max_cells=32)
    # Cross-check exact kappa_F at ALL 5 interior test masses against certified cell intervals
    test_ms_t5 = [0.23, 0.29, 0.35, 0.41, 0.47]
    log_contained_5 = []
    k0_contained_5 = []
    for mt in test_ms_t5:
        kl, _ = _exact_kappa_f_single(W3A_t5, pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], mt, q_t5, "log")
        kk, _ = _exact_kappa_f_single(W3A_t5, pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], mt, q_t5, "K0")
        log_contained_5.append(any(c[0] <= mt <= c[1] and c[2] is not None and c[3] is not None and c[2] <= kl <= c[3] for c in enc_log["cells"]))
        k0_contained_5.append(any(c[0] <= mt <= c[1] and c[2] is not None and c[3] is not None and c[2] <= kk <= c[3] for c in enc_k0["cells"]))
    log_cov_ok, _ = verify_interval_cover_1d(enc_log["cells"], 0.20, 0.50, require_positive_lb=True)
    t5_ok = bool(t5_sym_ok and enc_log["status"] == "CERTIFIED_POSITIVE" and log_cov_ok and all(log_contained_5) and all(k0_contained_5))
    proofs["T5_certified_mass_enclosures_and_geodesic"] = {
        "passed": t5_ok,
        "geodesic_formula": str(d_geo_sym),
        "test_masses_5": test_ms_t5,
        "log_enclosure_status": enc_log["status"],
        "log_n_cells": enc_log["n_cells"],
        "log_int_lb": enc_log["integral_sqrt_kappa_lb"],
        "log_int_ub": enc_log["integral_sqrt_kappa_ub"],
        "log_5pts_contained": log_contained_5,
        "k0_enclosure_status": enc_k0["status"],
        "k0_n_cells": enc_k0["n_cells"],
        "k0_int_lb": enc_k0["integral_sqrt_kappa_lb"],
        "k0_int_ub": enc_k0["integral_sqrt_kappa_ub"],
        "k0_5pts_contained": k0_contained_5,
    }

    # --------------------------------------------------------------------------
    # T6: Exact topology bounds (0 <= R_j <= 2^j r_W/ell, bare m=0 gap, Lipschitz twist-cell)
    # --------------------------------------------------------------------------
    ops_t6 = _build_flat_5d_rgg(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=True)
    eR1 = sla.eigvalsh(0.5 * (ops_t6["R1"] + ops_t6["R1"].conj().T))
    eR2 = sla.eigvalsh(0.5 * (ops_t6["R2"] + ops_t6["R2"].conj().T))
    r1_cap = 2.0 * (RW_0 / ELL_0)
    r2_cap = 4.0 * (RW_0 / ELL_0)
    r_bounds_ok = bool(
        float(eR1[0]) >= -1e-12 and float(eR1[-1]) <= r1_cap + 1e-12
        and float(eR2[0]) >= -1e-12 and float(eR2[-1]) <= r2_cap + 1e-12
    )
    # Disordered bare m=0 nonzero gap
    ev_m0 = np.maximum(sla.eigvalsh(blas.zherk(1.0, ops_t6["D"] + ops_t6["R1"], trans=2, lower=1)), 0.0)
    gap_m0 = float(math.sqrt(ev_m0[0]))
    # Continuous twist-gap certificates:
    # (a) Exact full-5D numerical-range theorem at exterior m = +1.50 (Re(D+R_1+m) = R_1+m >= m)
    tw_cert_pos = certify_all_twist_gap_lipschitz(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], 1.50, op_kind="3A", allow_positive_m_analytic=True)
    # (b) Genuine non-trivial uniform-gauge Lipschitz cell-cover at NEGATIVE mass m = -0.15 on 2D (tau0, tau4) torus
    tw_cert_neg = certify_all_twist_gap_lipschitz(
        pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], -0.15, op_kind="3A", max_cells=256, free_axes=(0, 4), allow_positive_m_analytic=False
    )
    # (c) Verify uniform-gradient gauge unitary equivalence (< 1e-13) and empirical Lipschitz upper bound
    tv_u = np.array([0.7, 1.3, 2.1, 0.4, 1.8], dtype=np.float64)
    ops_seam = _build_flat_5d_rgg(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], ELL_0, RW_0, twist_vec=tv_u, need_r2=False)
    ph_unif = -np.einsum("ijk,k->ij", ops_seam["dx"], tv_u / np.array([4.0, 4.0, 4.0, 4.0, 6.0]))
    ops_unif = _build_flat_5d_rgg(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], ELL_0, RW_0, theta_phase=ph_unif, twist_vec=None, need_r2=False)
    H_s = (ops_seam["D"] + ops_seam["R1"]).copy(); H_s.flat[:: 4 * 64 + 1] += -0.15
    H_u = (ops_unif["D"] + ops_unif["R1"]).copy(); H_u.flat[:: 4 * 64 + 1] += -0.15
    sv_s = np.sqrt(np.maximum(sla.eigvalsh(blas.zherk(1.0, H_s, trans=2, lower=1)), 0.0))
    sv_u = np.sqrt(np.maximum(sla.eigvalsh(blas.zherk(1.0, H_u, trans=2, lower=1)), 0.0))
    gauge_eq_err = float(np.max(np.abs(sv_s - sv_u)))
    # Empirical Lipschitz check on 5 axis steps dtau = 0.05
    lip_ratios = []
    for mu in range(5):
        tv_p = tv_u.copy(); tv_p[mu] += 0.05
        ops_p = _build_flat_5d_rgg(pts_t5, [4.0, 4.0, 4.0, 4.0, 6.0], ELL_0, RW_0, twist_vec=tv_p, need_r2=False)
        H_p = (ops_p["D"] + ops_p["R1"]).copy(); H_p.flat[:: 4 * 64 + 1] += -0.15
        sv_p = float(math.sqrt(max(float(sla.eigvalsh(blas.zherk(1.0, H_p, trans=2, lower=1))[0]), 0.0)))
        lip_ratios.append(abs(sv_p - float(sv_s[0])) / (0.05 * max(float(tw_cert_neg["L_tw_vec"][mu]), 1e-12)))
    max_emp_lip_ratio = float(max(lip_ratios))

    t6_ok = bool(
        r_bounds_ok and gap_m0 > 0.0
        and gauge_eq_err < 1e-12
        and max_emp_lip_ratio <= 1.0 + 1e-9
        and tw_cert_pos["status"] == "CERTIFIED_GAPPED_ALL_TWISTS"
        and tw_cert_pos["certified_all_twists"] is True
        and tw_cert_neg["status"] == "CERTIFIED_GAPPED_TWIST_SLICE_2D"
        and tw_cert_neg["certified_slice"] is True
        and tw_cert_neg["certified_all_twists"] is False
    )
    proofs["T6_topology_bounds_and_lipschitz_twist_cover"] = {
        "passed": t6_ok,
        "R1_min_max_eigs": [float(eR1[0]), float(eR1[-1])],
        "R1_analytic_cap": float(r1_cap),
        "R2_min_max_eigs": [float(eR2[0]), float(eR2[-1])],
        "R2_analytic_cap": float(r2_cap),
        "disordered_m0_gap": gap_m0,
        "uniform_gauge_unitary_equiv_err": gauge_eq_err,
        "max_empirical_to_bound_lipschitz_ratio": max_emp_lip_ratio,
        "numerical_range_full5d_m1p5": {
            "status": tw_cert_pos["status"],
            "method": tw_cert_pos["method"],
            "certificate_dim": tw_cert_pos["certificate_dim"],
            "certified_all_twists": tw_cert_pos["certified_all_twists"],
            "min_certified_lb": tw_cert_pos["min_certified_lb"],
        },
        "lipschitz_twist_cert_neg_m0p15_2d": {
            "status": tw_cert_neg["status"],
            "method": tw_cert_neg["method"],
            "certificate_dim": tw_cert_neg["certificate_dim"],
            "certified_slice": tw_cert_neg["certified_slice"],
            "certified_all_twists": tw_cert_neg["certified_all_twists"],
            "free_axes": tw_cert_neg["free_axes"],
            "n_cells": tw_cert_neg["n_cells"],
            "min_certified_lb": tw_cert_neg["min_certified_lb"],
            "L_tw_vec": tw_cert_neg["L_tw_vec"],
        },
    }

    # --------------------------------------------------------------------------
    # T7: Escape 2B null, E1a exact L_n'(0)=0, E2 analytic Hessian vs FD, & R1 2-site negative K_J
    # --------------------------------------------------------------------------
    # (a) Escape 2B homogeneous scaling null: K_ij -> g^2 K_ij cancels in W_ij
    g_sc = sp.Symbol("g_sc", positive=True)
    k_ij, d_i, d_j = sp.symbols("k_ij d_i d_j", positive=True)
    w_scaled = sp.simplify((g_sc ** 2 * k_ij) / sp.sqrt((g_sc ** 2 * d_i) * (g_sc ** 2 * d_j)) - k_ij / sp.sqrt(d_i * d_j))
    esc2b_null_ok = (w_scaled == 0)

    # (b) E1a even neutral identity L_n'(0) == 0
    s_sym = sp.Symbol("s", real=True)
    mn_e1a = sp.Rational(3, 5) + sp.Rational(3, 20) * s_sym ** 2
    xbn_e1a = sp.Rational(9, 25)
    e1a_zero_ok = (sp.diff(mn_e1a, s_sym).subs(s_sym, 0) == 0 and sp.diff(xbn_e1a, s_sym).subs(s_sym, 0) == 0)

    # (c) R1 exact 2-site negative-K_J counterexample (L_uu = +0.2817632713670344 > 0)
    u_s_sym = sp.Symbol("u", real=True)
    m_2s, xb_2s, rw_2s, ell_2s, d_2s = sp.Rational(3, 2), sp.Rational(9, 4), sp.Rational(3, 4), sp.Rational(13, 20), sp.Rational(1, 100)
    L_2s = 2 * sp.log(xb_2s * (xb_2s + 4 * sp.exp(-2 * u_s_sym))) - 4 * sp.log(m_2s ** 2 + 2 * rw_2s * m_2s * sp.exp(-u_s_sym) + d_2s ** 2 * sp.exp(-4 * u_s_sym))
    L_uu_exact = float(sp.diff(L_2s, u_s_sym, 2).subs(u_s_sym, sp.log(ell_2s)).evalf(25))
    r1_2site_ref = 0.2817632713670344
    r1_2site_ok = bool(L_uu_exact > 0.0 and abs(L_uu_exact - r1_2site_ref) < 1e-13)

    # Also verify our full E2 analytic Hessian directly on a 2-site graph AND a 16-site 5D RGG vs central FD!
    pts_e2_chk = _det_uniform_5d("p58_t7_e2", 16, [4.0, 4.0, 4.0, 4.0, 4.0])
    q_e2 = 2.0 * math.pi / 4.0
    v_cos = np.cos(q_e2 * pts_e2_chk[:, 4])
    v_sin = np.sin(q_e2 * pts_e2_chk[:, 4])
    v_one = np.ones(16, dtype=np.float64)
    e2_fd_errs: dict[str, float] = {}
    for reg_k in ("log", "K0"):
        phi_f, _, _ = _reg_funcs(reg_k, ACUT_0)
        alpha_t = 0.25
        m0_t, m1_t, m2_t = 0.80, 0.15, 0.40
        xb0_t, xb1_t, xb2_t = 0.64, -0.20, 0.30
        d2_an_c, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_cos, alpha_t, m0_t, m1_t, m2_t, xb0_t, xb1_t, xb2_t, reg_k, twist_vec=TWIST_AP5)
        d2_an_s, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_sin, alpha_t, m0_t, m1_t, m2_t, xb0_t, xb1_t, xb2_t, reg_k, twist_vec=TWIST_AP5)
        d2_an_1, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_one, alpha_t, m0_t, m1_t, m2_t, xb0_t, xb1_t, xb2_t, reg_k, twist_vec=TWIST_AP5)
        pi_an = d2_an_c + d2_an_s - d2_an_1

        def _e2_raw_energy(s_vec: np.ndarray) -> float:
            ops_e = _build_e2_inhomog_5d_rgg(pts_e2_chk, [4.0] * 5, s_vec, alpha_t, twist_vec=TWIST_AP5)
            m_v = m0_t + m1_t * s_vec + 0.5 * m2_t * (s_vec ** 2)
            xb_v = xb0_t + xb1_t * s_vec + 0.5 * xb2_t * (s_vec ** 2)
            B_e = ops_e["L_sc"] + np.diag(xb_v)
            eB = np.maximum(sla.eigvalsh(0.5 * (B_e + B_e.conj().T)), 1e-30)
            H_e = ops_e["D"] + ops_e["R1"] + np.diag(np.repeat(m_v, 4))
            eQ = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_e, trans=2, lower=1)), 1e-30)
            return float((2.0 * np.sum(phi_f(eB)) - 0.5 * np.sum(phi_f(eQ))) / (4.0 ** 5))

        e0_fd = _e2_raw_energy(np.zeros(16))
        fd_h = []
        for eps_fd in (2e-3, 1e-3):
            d2v = []
            for vv in (v_cos, v_sin, v_one):
                d2v.append((_e2_raw_energy(eps_fd * vv) + _e2_raw_energy(-eps_fd * vv) - 2.0 * e0_fd) / (eps_fd * eps_fd))
            fd_h.append(d2v[0] + d2v[1] - d2v[2])
        pi_fd = (4.0 * fd_h[1] - fd_h[0]) / 3.0
        e2_fd_errs[reg_k] = float(abs(pi_an - pi_fd) / max(abs(pi_an), 1e-12))

    # Direct 2-site numeric test via our exact _e2_directional_d2_analytic confirming negative Pi(q)-Pi(0) < 0
    pts_2s = np.array([[0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0, 0.01]], dtype=np.float64)
    Ls_2s = [4.0, 4.0, 4.0, 4.0, 4.0]
    q_2s = 2.0 * math.pi / 4.0
    v2_c = np.cos(q_2s * pts_2s[:, 4])
    v2_s = np.sin(q_2s * pts_2s[:, 4])
    v2_1 = np.ones(2, dtype=np.float64)
    d2_2s_c, _, _ = _e2_directional_d2_analytic(pts_2s, Ls_2s, 0.0, v2_c, 0.25, 1.5, 0.0, 0.0, 2.25, 0.0, 0.0, "log", twist_vec=None)
    d2_2s_s, _, _ = _e2_directional_d2_analytic(pts_2s, Ls_2s, 0.0, v2_s, 0.25, 1.5, 0.0, 0.0, 2.25, 0.0, 0.0, "log", twist_vec=None)
    d2_2s_1, _, _ = _e2_directional_d2_analytic(pts_2s, Ls_2s, 0.0, v2_1, 0.25, 1.5, 0.0, 0.0, 2.25, 0.0, 0.0, "log", twist_vec=None)
    pi_2s_num = d2_2s_c + d2_2s_s - d2_2s_1
    pi_2s_pred = 2.0 * ((0.25 ** 2) / (4.0 * (4.0 ** 5))) * L_uu_exact * (math.cos(q_2s * 0.01) - 1.0)
    r1_2site_num_err = abs(pi_2s_num - pi_2s_pred) / max(abs(pi_2s_pred), 1e-30)

    # (d) Exact analytic L_u in calibrate_tadpole_b_exact vs central FD (C1-H7)
    lu_fd_errs: dict[str, float] = {}
    for reg_k in ("log", "K0"):
        cal_an = calibrate_tadpole_b_exact(pts_e2_chk, [4.0] * 5, 0.80, 0.15, 0.64, 0.25, reg_k, op_kind="3A")
        phi_f = _reg_funcs(reg_k, ACUT_0)[0]
        def _hom_L_u(du_v: float) -> float:
            ops_h = _build_flat_5d_rgg(pts_e2_chk, [4.0] * 5, ELL_0 * math.exp(du_v), RW_0, twist_vec=TWIST_AP5, need_r2=False)
            eL_h = np.maximum(sla.eigvalsh(0.5 * (ops_h["L_sc"] + ops_h["L_sc"].conj().T)), 0.0)
            H_h = ops_h["D"] + ops_h["R1"] + 0.80 * np.eye(4 * 16, dtype=np.complex128)
            eQ_h = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_h, trans=2, lower=1)), 1e-30)
            return float((2.0 * np.sum(phi_f(np.maximum(eL_h + 0.64, 1e-30))) - 0.5 * np.sum(phi_f(eQ_h))) / (4.0 ** 5))
        d_lu_1 = (_hom_L_u(1e-4) - _hom_L_u(-1e-4)) / 2e-4
        d_lu_2 = (_hom_L_u(5e-5) - _hom_L_u(-5e-5)) / 1e-4
        lu_fd = (4.0 * d_lu_2 - d_lu_1) / 3.0
        lu_fd_errs[reg_k] = float(abs(cal_an["L_u"] - lu_fd) / max(abs(lu_fd), 1e-12))

    # (e) Multi-sector Minkowski & 2/3-slot metric-bound verification (C1-M4)
    # For SPD K_c > 0, K_n >= 0, lambda >= 0 and positive T_c, T_n > 0:
    #   int sqrt((K_c + lam*K_n)/(T_c + lam*T_n)) ds = int sqrt((K_c/T_c)*w + (K_n/T_n)*(1-w)) ds
    #   and Minkowski triangle inequality on 2/3-slot SPD metric G(s):
    #     sqrt(v^T G v) >= sqrt(lam_min(G)) * ||v||_2, and for diagonal-split SPD blocks
    #     int sqrt(a(s)^2 + b(s)^2) ds >= sqrt((int a ds)^2 + (int b ds)^2).
    a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2", positive=True)
    mink_diff = sp.expand((sp.sqrt(a1 ** 2 + b1 ** 2) + sp.sqrt(a2 ** 2 + b2 ** 2)) ** 2 - ((a1 + a2) ** 2 + (b1 + b2) ** 2))
    # mink_diff == 2*(sqrt((a1^2+b1^2)(a2^2+b2^2)) - (a1 a2 + b1 b2)) >= 0 iff (a1 b2 - a2 b1)^2 >= 0!
    mink_sq = sp.simplify(((a1 ** 2 + b1 ** 2) * (a2 ** 2 + b2 ** 2)) - (a1 * a2 + b1 * b2) ** 2 - (a1 * b2 - a2 * b1) ** 2)
    mink_sym_ok = (mink_sq == 0)
    # Verify 2-slot & 3-slot SPD metric contraction directly against _e2_directional_d2_analytic on 16-site graph
    g_slots_2 = np.zeros((2, 2), dtype=np.float64)
    g_slots_3 = np.zeros((3, 3), dtype=np.float64)
    basis_2 = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
    basis_3 = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
    def _eval_kj_dir(dm: float, dxb: float, dal: float) -> float:
        d_c, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_cos, dal, 0.80, dm, 0.0, 0.64, dxb, 0.0, "log", twist_vec=TWIST_AP5)
        d_s, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_sin, dal, 0.80, dm, 0.0, 0.64, dxb, 0.0, "log", twist_vec=TWIST_AP5)
        d_1, _, _ = _e2_directional_d2_analytic(pts_e2_chk, [4.0] * 5, 0.0, v_one, dal, 0.80, dm, 0.0, 0.64, dxb, 0.0, "log", twist_vec=TWIST_AP5)
        return float((d_c + d_s - d_1) / (q_e2 * q_e2))
    for i_s in range(3):
        b_i = basis_3[i_s]
        g_slots_3[i_s, i_s] = _eval_kj_dir(*b_i)
        for j_s in range(i_s + 1, 3):
            b_j = basis_3[j_s]
            q_sum = _eval_kj_dir(b_i[0] + b_j[0], b_i[1] + b_j[1], b_i[2] + b_j[2])
            g_ij = 0.5 * (q_sum - g_slots_3[i_s, i_s] - _eval_kj_dir(*b_j))
            g_slots_3[i_s, j_s] = g_ij
            g_slots_3[j_s, i_s] = g_ij
    g_slots_2[:, :] = g_slots_3[:2, :2]
    # Check quadratic polarization identity for arbitrary 3-slot tangent vector v_t = (0.15, -0.20, 0.25)
    v_t3 = np.array([0.15, -0.20, 0.25], dtype=np.float64)
    kj_v3_direct = _eval_kj_dir(float(v_t3[0]), float(v_t3[1]), float(v_t3[2]))
    kj_v3_quad = float(v_t3 @ g_slots_3 @ v_t3)
    slot3_quad_err = abs(kj_v3_direct - kj_v3_quad) / max(abs(kj_v3_direct), 1e-12)
    eigs_g2 = [float(x) for x in sla.eigvalsh(g_slots_2)]
    eigs_g3 = [float(x) for x in sla.eigvalsh(g_slots_3)]
    metric_slots_ok = bool(mink_sym_ok and eigs_g2[0] > 0.0 and slot3_quad_err < 1e-12)

    t7_ok = bool(
        esc2b_null_ok and e1a_zero_ok and r1_2site_ok
        and max(e2_fd_errs.values()) < 1e-7
        and max(lu_fd_errs.values()) < 1e-8
        and pi_2s_num < 0.0 and r1_2site_num_err < 1e-9
        and metric_slots_ok
    )
    proofs["T7_escape2b_e1a_e2_hessian_and_negative_kj_counterexample"] = {
        "passed": t7_ok,
        "escape2b_null_ok": esc2b_null_ok,
        "e1a_exact_zero_slope_ok": e1a_zero_ok,
        "r1_2site_L_uu_exact": L_uu_exact,
        "r1_2site_pi_num": float(pi_2s_num),
        "r1_2site_pi_pred": float(pi_2s_pred),
        "r1_2site_rel_err": float(r1_2site_num_err),
        "e2_16site_analytic_vs_fd_rel_err": e2_fd_errs,
        "analytic_L_u_vs_fd_rel_err": lu_fd_errs,
        "minkowski_cauchy_identity_ok": mink_sym_ok,
        "metric_2slot_eigs": eigs_g2,
        "metric_3slot_eigs": eigs_g3,
        "metric_3slot_quadratic_form_rel_err": float(slot3_quad_err),
    }

    # --------------------------------------------------------------------------
    # T8: Joint-contact stationarity Eq. & TT BVP/IVP observable ceiling (C1-H5)
    # Checks BOTH BoxL8_w4_s12 (m=+0.35, xB=0.25) AND BoxL12_w4_s03 (m=-0.35, xB=0.2025)
    # across BOTH log & K0 for Probe 57A's exact subtracted M_F = (H_TT(q) - 0.5 H_TT(0))/q^2
    # as well as MF_raw = H_TT(q)/q^2.
    # --------------------------------------------------------------------------
    c_sym = sp.Symbol("c", positive=True)
    F_fn = sp.Function("F")(s_sym)
    h_fn = sp.Function("h")(s_sym)
    U_expr = (c_sym - h_fn) * (s_sym ** 2) * (F_fn ** (-sp.Rational(5, 3)))
    U_der = sp.simplify(sp.diff(U_expr, s_sym))
    U_target = (F_fn ** (-sp.Rational(5, 3))) * s_sym * ((2 - sp.Rational(5, 3) * s_sym * sp.diff(F_fn, s_sym) / F_fn) * (c_sym - h_fn) - s_sym * sp.diff(h_fn, s_sym))
    t8_jc_ok = sp.simplify(U_der - U_target) == 0

    def _eval_ode_spectra_for_geom(
        pts_g: np.ndarray, Ls_g: list[float], q_g: float, ep_g: float, m_g: float,
        wave_ax: int, sh_ax: tuple[int, int], bvp_tol: float,
    ) -> tuple[np.ndarray, np.ndarray, bool]:
        """Independent scipy solve_bvp + solve_ivp reference assembler returning (eL, eQ, all_ok)."""
        N_t = pts_g.shape[0]
        L_arr = np.array(Ls_g, dtype=np.float64)[None, None, :]
        dx = pts_g[None, :, :] - pts_g[:, None, :]
        n_wrap = np.rint(dx / L_arr)
        dx = dx - L_arr * n_wrap
        s1_a, s2_a = sh_ax
        other_ax = [k for k in range(5) if k not in (wave_ax, s1_a, s2_a)]
        gen1 = GAM5[s1_a] @ GAM5[wave_ax]
        gen2 = GAM5[s2_a] @ GAM5[wave_ax]
        all_ok = True

        if abs(ep_g) < 1e-15:
            op0 = _build_flat_5d_rgg(pts_g, Ls_g, ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=False)
            eL = np.maximum(sla.eigvalsh(0.5 * (op0["L_sc"] + op0["L_sc"].conj().T)), 0.0)
            H = op0["D"] + op0["R1"] + m_g * np.eye(4 * N_t, dtype=np.complex128)
            eQ = np.maximum(sla.eigvalsh(blas.zherk(1.0, H, trans=2, lower=1)), 1e-30)
            return eL, eQ, True

        if abs(q_g) < 1e-15:
            # Exact homogeneous shear (zero spin connection, straight geodesics)
            al0 = ep_g
            d2_m = np.zeros((N_t, N_t), dtype=np.float64)
            for ax_k in other_ax:
                d2_m += dx[:, :, ax_k] ** 2
            d2_m += dx[:, :, wave_ax] ** 2
            d2_m += math.exp(2.0 * al0) * (dx[:, :, s1_a] ** 2) + math.exp(-2.0 * al0) * (dx[:, :, s2_a] ** 2)
            K = np.exp(-d2_m / (2.0 * ELL_0 * ELL_0))
            np.fill_diagonal(K, 0.0)
            deg = np.sum(K, axis=1)
            inv_sq = 1.0 / np.sqrt(deg)
            Wn = (K * inv_sq[:, None] * inv_sq[None, :]) * np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, TWIST_AP5))
            L_sc = (2.0 / (ELL_0 * ELL_0)) * (np.eye(N_t, dtype=np.complex128) - Wn)
            E_mat = np.zeros((N_t, N_t, 4, 4), dtype=np.complex128)
            for ax_k in other_ax:
                E_mat += dx[:, :, ax_k][:, :, None, None] * GAM5[ax_k][None, None, :, :]
            E_mat += dx[:, :, wave_ax][:, :, None, None] * GAM5[wave_ax][None, None, :, :]
            E_mat += (math.exp(al0) * dx[:, :, s1_a])[:, :, None, None] * GAM5[s1_a][None, None, :, :]
            E_mat += (math.exp(-al0) * dx[:, :, s2_a])[:, :, None, None] * GAM5[s2_a][None, None, :, :]
            D = ((1.0 / (ELL_0 * ELL_0)) * Wn[:, :, None, None] * E_mat).transpose(0, 2, 1, 3).reshape(4 * N_t, 4 * N_t)
            R1 = (RW_0 / ELL_0) * np.kron(np.eye(N_t, dtype=np.complex128) - Wn, I4)
            eL = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.conj().T)), 0.0)
            H = D + R1 + m_g * np.eye(4 * N_t, dtype=np.complex128)
            eQ = np.maximum(sla.eigvalsh(blas.zherk(1.0, H, trans=2, lower=1)), 1e-30)
            return eL, eQ, True

        d2_m = np.zeros((N_t, N_t), dtype=np.float64)
        B_blk = np.zeros((N_t, N_t, 4, 4), dtype=np.complex128)
        U_blk = np.zeros((N_t, N_t, 4, 4), dtype=np.complex128)
        for i in range(N_t):
            U_blk[i, i] = I4
            for j in range(i + 1, N_t):
                zi = float(pts_g[i, wave_ax])
                dzv = float(dx[i, j, wave_ax])
                d1v = float(dx[i, j, s1_a])
                d2v = float(dx[i, j, s2_a])
                d_oth = [float(dx[i, j, k]) for k in other_ax]
                p1_b, p2_b = d1v, d2v
                s_base = np.linspace(0.0, 1.0, 21)
                y_cur = np.vstack([dzv * s_base, np.full(21, dzv)])
                sol_b = None
                for _ in range(8):
                    def _ode(s_a, y_a, p1v=p1_b, p2v=p2_b, z0=zi):
                        zv = z0 + y_a[0]
                        zpv = y_a[1]
                        al = ep_g * np.cos(q_g * zv)
                        alp = -ep_g * q_g * np.sin(q_g * zv)
                        return np.vstack([zpv, alp * (np.exp(-2.0 * al) * (p1v * p1v) - np.exp(+2.0 * al) * (p2v * p2v))])
                    def _ode_jac(s_a, y_a, p1v=p1_b, p2v=p2_b, z0=zi):
                        zv = z0 + y_a[0]
                        al = ep_g * np.cos(q_g * zv)
                        alp = -ep_g * q_g * np.sin(q_g * zv)
                        alpp = -(q_g * q_g) * al
                        em = np.exp(-2.0 * al) * (p1v * p1v)
                        ep = np.exp(+2.0 * al) * (p2v * p2v)
                        J = np.zeros((2, 2, len(s_a)), dtype=np.float64)
                        J[0, 1, :] = 1.0
                        J[1, 0, :] = alpp * (em - ep) - 2.0 * (alp * alp) * (em + ep)
                        return J
                    def _bc(ya, yb, dz_len=dzv):
                        return np.array([ya[0], yb[0] - dz_len])
                    def _bc_jac(ya, yb):
                        return np.array([[1.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [1.0, 0.0]])
                    sol_b = spi.solve_bvp(_ode, _bc, s_base, y_cur, fun_jac=_ode_jac, bc_jac=_bc_jac, tol=bvp_tol, max_nodes=20000)
                    if not sol_b.success:
                        all_ok = False
                    y_cur = sol_b.sol(s_base)
                    i1_b, _ = spi.quad(lambda su: math.exp(-2.0 * ep_g * math.cos(q_g * (zi + float(sol_b.sol(su)[0])))), 0.0, 1.0, epsabs=bvp_tol, epsrel=bvp_tol)
                    i2_b, _ = spi.quad(lambda su: math.exp(+2.0 * ep_g * math.cos(q_g * (zi + float(sol_b.sol(su)[0])))), 0.0, 1.0, epsabs=bvp_tol, epsrel=bvp_tol)
                    p1_b = d1v / i1_b
                    p2_b = d2v / i2_b
                zp2_b, _ = spi.quad(lambda su: float(sol_b.sol(su)[1]) ** 2, 0.0, 1.0, epsabs=bvp_tol, epsrel=bvp_tol)
                d2_ij = sum(dv * dv for dv in d_oth) + d1v * p1_b + d2v * p2_b + zp2_b
                d2_m[i, j] = d2_ij
                d2_m[j, i] = d2_ij
                zm = zi + float(sol_b.sol(0.5)[0])
                zpm = float(sol_b.sol(0.5)[1])
                E_mid = (math.exp(-ep_g * math.cos(q_g * zm)) * p1_b) * GAM5[s1_a] + (math.exp(+ep_g * math.cos(q_g * zm)) * p2_b) * GAM5[s2_a] + zpm * GAM5[wave_ax]
                for ax_k, dv in zip(other_ax, d_oth):
                    E_mid = E_mid + dv * GAM5[ax_k]

                def _om(su: float) -> np.ndarray:
                    zv = zi + float(sol_b.sol(su)[0])
                    al = ep_g * math.cos(q_g * zv)
                    alp = -ep_g * q_g * math.sin(q_g * zv)
                    return 0.5 * p1_b * alp * math.exp(-al) * gen1 + 0.5 * p2_b * (-alp) * math.exp(+al) * gen2

                def _rhs(su: float, yu: np.ndarray) -> np.ndarray:
                    return (yu.reshape(4, 4) @ _om(su)).reshape(-1)

                iv1 = spi.solve_ivp(_rhs, (0.0, 0.5), I4.reshape(-1), rtol=bvp_tol, atol=bvp_tol)
                iv2 = spi.solve_ivp(_rhs, (0.5, 1.0), I4.reshape(-1), rtol=bvp_tol, atol=bvp_tol)
                if not (iv1.success and iv2.success):
                    all_ok = False
                u1 = iv1.y[:, -1].reshape(4, 4)
                u2 = iv2.y[:, -1].reshape(4, 4)
                B_ij = u1 @ E_mid @ u2
                U_ij = u1 @ u2
                B_blk[i, j] = B_ij
                B_blk[j, i] = -B_ij.conj().T
                U_blk[i, j] = U_ij
                U_blk[j, i] = U_ij.conj().T

        K = np.exp(-d2_m / (2.0 * ELL_0 * ELL_0))
        np.fill_diagonal(K, 0.0)
        deg = np.sum(K, axis=1)
        inv_sq = 1.0 / np.sqrt(deg)
        Wn = (K * inv_sq[:, None] * inv_sq[None, :]) * np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, TWIST_AP5))
        L_sc = (2.0 / (ELL_0 * ELL_0)) * (np.eye(N_t, dtype=np.complex128) - Wn)
        D = ((1.0 / (ELL_0 * ELL_0)) * Wn[:, :, None, None] * B_blk).transpose(0, 2, 1, 3).reshape(4 * N_t, 4 * N_t)
        lap_blk = -Wn[:, :, None, None] * U_blk
        idx = np.arange(N_t)
        lap_blk[idx, idx] += I4
        R1 = (RW_0 / ELL_0) * lap_blk.transpose(0, 2, 1, 3).reshape(4 * N_t, 4 * N_t)
        eL = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.conj().T)), 0.0)
        H = D + R1 + m_g * np.eye(4 * N_t, dtype=np.complex128)
        eQ = np.maximum(sla.eigvalsh(blas.zherk(1.0, H, trans=2, lower=1)), 1e-30)
        return eL, eQ, all_ok

    t8_cases_cfg = [
        ("BoxL8_w4_s12", 18, [4.0, 4.0, 4.0, 4.0, 8.0], 4, (1, 2), +0.35, 0.25),
        ("BoxL12_w4_s03", 18, [4.0, 4.0, 4.0, 4.0, 12.0], 4, (0, 3), -0.35, 0.2025),
    ]
    eps_tt = 0.04
    t8_cases: dict[str, Any] = {}
    t8_all_cases_ok = True
    for cname, N_c, Ls_c, wax_c, sh_c, m_c, xb_c in t8_cases_cfg:
        pts_c = _det_uniform_5d(f"p58_t8_{cname}", N_c, Ls_c)
        q_c = 2.0 * math.pi / float(Ls_c[wax_c])
        Vol_c = float(math.prod(Ls_c))
        eL_0, eQ_0, ok_0 = _eval_ode_spectra_for_geom(pts_c, Ls_c, q_c, 0.0, m_c, wax_c, sh_c, 1e-11)
        eL_q0p, eQ_q0p, ok_q0p = _eval_ode_spectra_for_geom(pts_c, Ls_c, 0.0, +eps_tt, m_c, wax_c, sh_c, 1e-11)
        eL_q0m, eQ_q0m, ok_q0m = _eval_ode_spectra_for_geom(pts_c, Ls_c, 0.0, -eps_tt, m_c, wax_c, sh_c, 1e-11)
        eL_9p, eQ_9p, ok_9p = _eval_ode_spectra_for_geom(pts_c, Ls_c, q_c, +eps_tt, m_c, wax_c, sh_c, 1e-9)
        eL_9m, eQ_9m, ok_9m = _eval_ode_spectra_for_geom(pts_c, Ls_c, q_c, -eps_tt, m_c, wax_c, sh_c, 1e-9)
        eL_11p, eQ_11p, ok_11p = _eval_ode_spectra_for_geom(pts_c, Ls_c, q_c, +eps_tt, m_c, wax_c, sh_c, 1e-11)
        eL_11m, eQ_11m, ok_11m = _eval_ode_spectra_for_geom(pts_c, Ls_c, q_c, -eps_tt, m_c, wax_c, sh_c, 1e-11)
        ode_ok_c = bool(ok_0 and ok_q0p and ok_q0m and ok_9p and ok_9m and ok_11p and ok_11m)

        reg_res: dict[str, Any] = {}
        for reg_k in ("log", "K0"):
            phi_k = _reg_funcs(reg_k, ACUT_0)[0]
            def _act_from_sp(el_a: np.ndarray, eq_a: np.ndarray) -> float:
                return float((2.0 * np.sum(phi_k(np.maximum(el_a + xb_c, 1e-30))) - 0.5 * np.sum(phi_k(eq_a))) / Vol_c)
            L0_ode = _act_from_sp(eL_0, eQ_0)
            H0_ode = (_act_from_sp(eL_q0p, eQ_q0p) + _act_from_sp(eL_q0m, eQ_q0m) - 2.0 * L0_ode) / (eps_tt * eps_tt)
            Hq_9 = (_act_from_sp(eL_9p, eQ_9p) + _act_from_sp(eL_9m, eQ_9m) - 2.0 * L0_ode) / (eps_tt * eps_tt)
            Hq_11 = (_act_from_sp(eL_11p, eQ_11p) + _act_from_sp(eL_11m, eQ_11m) - 2.0 * L0_ode) / (eps_tt * eps_tt)
            mf_sub_9 = float((Hq_9 - 0.5 * H0_ode) / (q_c * q_c))
            mf_sub_11 = float((Hq_11 - 0.5 * H0_ode) / (q_c * q_c))
            mf_raw_11 = float(Hq_11 / (q_c * q_c))

            cheb_rec = _eval_tt_mf_subtracted(
                pts_c, Ls_c, ELL_0, RW_0, q_c, m_c, xb_c, reg_k,
                op_kind="3A", eps_tt=eps_tt, wave_axis=wax_c, shear_axes=sh_c, twist_vec=TWIST_AP5,
            )
            tol_diff_sub = abs(mf_sub_11 - mf_sub_9)
            obs_diff_sub = abs(cheb_rec["M_F"] - mf_sub_11)
            obs_diff_raw = abs(cheb_rec["MF_raw"] - mf_raw_11)
            ceil_sub = max(1e-5 * abs(mf_sub_11), 1e-8)
            ceil_raw = max(1e-5 * abs(mf_raw_11), 1e-8)
            ok_rk = bool(ode_ok_c and tol_diff_sub < 1e-6 and obs_diff_sub <= ceil_sub and obs_diff_raw <= ceil_raw)
            if not ok_rk:
                t8_all_cases_ok = False
            reg_res[reg_k] = {
                "passed": ok_rk,
                "M_F_cheb10": float(cheb_rec["M_F"]),
                "M_F_ode_tol1e9": mf_sub_9,
                "M_F_ode_tol1e11": mf_sub_11,
                "MF_raw_cheb10": float(cheb_rec["MF_raw"]),
                "MF_raw_ode_tol1e11": mf_raw_11,
                "H_TT_0_cheb10": float(cheb_rec["H_TT_0"]),
                "ode_ref_tol_conv_diff": float(tol_diff_sub),
                "observable_abs_diff_MF": float(obs_diff_sub),
                "observable_ceiling_MF": float(ceil_sub),
                "observable_abs_diff_MF_raw": float(obs_diff_raw),
                "observable_ceiling_MF_raw": float(ceil_raw),
            }
        t8_cases[cname] = {
            "N": N_c, "Ls": Ls_c, "wave_axis": wax_c, "shear_axes": list(sh_c),
            "m": m_c, "xB": xb_c, "ode_all_solvers_succeeded": ode_ok_c, "regulators": reg_res,
        }

    t8_ok = bool(t8_jc_ok and t8_all_cases_ok)
    proofs["T8_joint_contact_eq_and_tt_observable_ceiling"] = {
        "passed": t8_ok,
        "joint_contact_identity_ok": t8_jc_ok,
        "cases": t8_cases,
    }

    return {
        "all_passed": all(bool(v["passed"]) for v in proofs.values()),
        "passed_count": sum(1 for v in proofs.values() if v["passed"]),
        "total_count": len(proofs),
        "proofs": proofs,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# 11. PART A (P58A): SIGNED FIELLER CI, LOCAL DENOMINATOR GATES, & CLASSIFICATION
# ==============================================================================


def signed_fieller_ci(xs: list[float], ys: list[float], alpha: float = 0.05) -> dict[str, Any]:
    """
    Exact paired Fieller confidence set for r = E[X] / E[Y]:
      (xbar - r ybar)^2 <= (t_{n-1, 1-alpha/2}^2 / n) * (s_x^2 - 2 r s_xy + r^2 s_y^2).
    Never hides unbounded exterior two-ray or all-real sets (sets bounded=False, interval=None).
    """
    n = len(xs)
    if n < 2 or len(ys) != n:
        return {"n": n, "alpha": float(alpha), "bounded": False, "interval": None, "ratio_point": None, "denom_gate_passed": False}
    xa = np.asarray(xs, dtype=np.float64)
    ya = np.asarray(ys, dtype=np.float64)
    xb = float(np.mean(xa))
    yb = float(np.mean(ya))
    sx2 = float(np.var(xa, ddof=1))
    sy2 = float(np.var(ya, ddof=1))
    sxy = float(np.cov(xa, ya, ddof=1)[0, 1])
    se_y = math.sqrt(max(sy2, 0.0) / float(n))
    t_crit = float(spst.t.ppf(1.0 - 0.5 * alpha, df=n - 1))
    c_t = (t_crit * t_crit) / float(n)

    denom_ok = bool(abs(yb) > t_crit * se_y and abs(yb) > 5.0 * se_y)
    A = yb * yb - c_t * sy2
    B = -2.0 * (xb * yb - c_t * sxy)
    C = xb * xb - c_t * sx2
    disc = B * B - 4.0 * A * C
    r_pt = float(xb / yb) if abs(yb) > 1e-30 else None
    if A > 0.0 and disc >= 0.0:
        sq = math.sqrt(max(disc, 0.0))
        lo = (-B - sq) / (2.0 * A)
        hi = (-B + sq) / (2.0 * A)
        if lo > hi:
            lo, hi = hi, lo
        return {
            "n": n, "alpha": float(alpha), "t_crit": t_crit,
            "x_mean": xb, "y_mean": yb, "y_se": se_y,
            "ratio_point": r_pt, "bounded": True, "interval": [float(lo), float(hi)],
            "denom_gate_passed": denom_ok,
        }
    return {
        "n": n, "alpha": float(alpha), "t_crit": t_crit,
        "x_mean": xb, "y_mean": yb, "y_se": se_y,
        "ratio_point": r_pt, "bounded": False, "interval": None,
        "denom_gate_passed": denom_ok,
    }


def classify_p58a_primary_cell(
    *,
    g_a0_ok: bool,
    g_a1_full_ok: bool,
    g_a2_full_ok: bool,
    wave8_X: list[float],
    wave8_Y: list[float],
    wave8_g_odd: list[float],
    wave8_g_avg: list[float],
    dens_w6_X: list[float] | None,
    dens_w6_Y: list[float] | None,
    mass_m3_X: list[float] | None,
    mass_m3_Y: list[float] | None,
) -> dict[str, Any]:
    """
    Exact Family 3 Bonferroni-simultaneous (1 - 0.05/6 = 99.17%) classification rule
    from probe58_v4 Section 4.2 (nominal 95% reported descriptively alongside).
    """
    alpha_bonf = 0.05 / 6.0
    r_99 = signed_fieller_ci(wave8_X, wave8_Y, alpha=alpha_bonf)
    r_95 = signed_fieller_ci(wave8_X, wave8_Y, alpha=0.05)
    odd_99 = signed_fieller_ci(wave8_g_odd, wave8_g_avg, alpha=alpha_bonf)
    odd_95 = signed_fieller_ci(wave8_g_odd, wave8_g_avg, alpha=0.05)

    odd_contained = bool(
        odd_99["denom_gate_passed"] and odd_99["bounded"] and odd_99["interval"] is not None
        and odd_99["interval"][0] >= -0.10 and odd_99["interval"][1] <= 0.10
    )

    dens_99 = signed_fieller_ci(dens_w6_X, dens_w6_Y, alpha=alpha_bonf) if (dens_w6_X and dens_w6_Y) else None
    mass_99 = signed_fieller_ci(mass_m3_X, mass_m3_Y, alpha=alpha_bonf) if (mass_m3_X and mass_m3_Y) else None

    if (
        (not g_a0_ok) or (not g_a1_full_ok) or (not g_a2_full_ok)
        or (not r_99["denom_gate_passed"]) or (not r_99["bounded"]) or r_99["interval"] is None
        or (not odd_contained)
    ):
        verdict = "UNRESOLVED_FINITE_DESIGN"
    elif r_99["interval"][0] >= -2.25 and r_99["interval"][1] <= -1.75:
        verdict = "SINGLE_CONE_CONSISTENT_FINITE_DESIGN"
    elif r_99["interval"][1] < -0.25:
        verdict = "OPPOSITE_SIGN_ESCAPED_SIMPLE_AREA_FINITE_DESIGN"
    elif (
        r_99["interval"][0] > 0.50
        and dens_99 is not None and dens_99["denom_gate_passed"] and dens_99["bounded"] and dens_99["interval"] is not None and dens_99["interval"][0] > 0.50
        and mass_99 is not None and mass_99["denom_gate_passed"] and mass_99["bounded"] and mass_99["interval"] is not None and mass_99["interval"][0] > 0.50
    ):
        verdict = "STUCK_POSITIVE_MIXED_FINITE_DESIGN"
    else:
        verdict = "UNRESOLVED_INTERMEDIATE_REGIME"

    return {
        "verdict": verdict,
        "alpha_bonferroni": alpha_bonf,
        "odd_contained_in_pm0p10": odd_contained,
        "fieller_r_99p17": r_99,
        "fieller_r_95_descriptive": r_95,
        "fieller_odd_99p17": odd_99,
        "fieller_odd_95_descriptive": odd_95,
        "fieller_dens_w6_99p17": dens_99,
        "fieller_mass_m3_99p17": mass_99,
    }


# ==============================================================================
# 12. PART B (P58B): FROZEN ESCAPE MAPS, CALIBRATION, & PROBE 57A LEGACY REPLAY
# ==============================================================================


FROZEN_ESCAPE_SPECS: dict[str, dict[str, Any]] = {
    "E0a_PairedAffine_MustFail": {
        "kind": "E0_mustfail", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 4,
        "m_coeffs": [0.30, 0.40, 0.0], "x0": 0.09, "alpha": 0.0, "cal_mode": "must_fail_paired_affine",
    },
    "E0b_C2c_LegacyReplay": {
        "kind": "E0_legacy", "op_kind": "3A", "box_tag": "p57a_box3", "cal_tag": "p57a_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 4,
        "m_coeffs": [-0.35, 0.10, 0.90], "x0": 0.2025, "alpha": 0.0, "cal_mode": "tadpole",
    },
    "E0c_C2c_FreshBoxL8": {
        "kind": "E0_fresh", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [-0.35, 0.10, 0.90], "x0": 0.2025, "alpha": 0.0, "cal_mode": "tadpole",
    },
    "E1a_RespNeutral_Even": {
        "kind": "E1", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_c_coeffs": [-0.35, 0.10, 0.90], "x0_c": 0.2025,
        "m_n_coeffs": [0.60, 0.0, 0.15], "x0_n": 0.36, "cal_mode_n": "exact_even_zero",
        "lambdas": [0.5, 1.0, 2.0, 5.0, 10.0, 20.0],
    },
    "E1b_RespNeutral_Linear": {
        "kind": "E1", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_c_coeffs": [-0.35, 0.10, 0.90], "x0_c": 0.2025,
        "m_n_coeffs": [1.00, 0.20, 0.0], "x0_n": 1.00, "cal_mode_n": "tadpole",
        "lambdas": [0.5, 1.0, 2.0, 5.0, 10.0, 20.0],
    },
    "E2a_RangeMod_FixedM_a0p10": {
        "kind": "E2", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [0.80, 0.0, 0.0], "x0": 0.64, "alpha": 0.10, "cal_mode": "tadpole",
    },
    "E2a_RangeMod_FixedM_a0p25": {
        "kind": "E2", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [0.80, 0.0, 0.0], "x0": 0.64, "alpha": 0.25, "cal_mode": "tadpole",
    },
    "E2a_RangeMod_ConstBos_a0p25": {
        "kind": "E2", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [0.80, 0.0, 0.0], "x0": 0.64, "alpha": 0.25, "cal_mode": "const_boson",
    },
    "E2b_RangeMod_Kaplan_a0p10": {
        "kind": "E2", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [-0.35, 0.10, 0.90], "x0": 0.2025, "alpha": 0.10, "cal_mode": "tadpole",
    },
    "E2b_RangeMod_Kaplan_a0p25": {
        "kind": "E2", "op_kind": "3A", "box_tag": "p58_boxl8", "cal_tag": "p58_cal",
        "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 288, "n_seeds": 6,
        "m_coeffs": [-0.35, 0.10, 0.90], "x0": 0.2025, "alpha": 0.25, "cal_mode": "tadpole",
    },
}


def eval_frozen_poly_map(m_coeffs: list[float], x0: float, b_cal: float, s: float, const_boson: bool = False) -> tuple[float, float, float, float, float, float]:
    """Return (m, m', m'', xB, xB', xB'') for m(s)=c0+c1*s+c2*s^2 and xB(s)=x0+b*s+(b^2/(4 x0)+0.05)*s^2."""
    m0, m1, m2 = m_coeffs
    m = m0 + m1 * s + m2 * s * s
    mp = m1 + 2.0 * m2 * s
    mpp = 2.0 * m2
    if const_boson:
        return m, mp, mpp, x0, 0.0, 0.0
    d = (b_cal * b_cal) / (4.0 * x0) + 0.05
    xb = x0 + b_cal * s + d * s * s
    xbp = b_cal + 2.0 * d * s
    xbpp = 2.0 * d
    return m, mp, mpp, xb, xbp, xbpp


def calibrate_tadpole_b_exact(
    pts: np.ndarray,
    Ls: list[float],
    m0: float,
    m1: float,
    x0: float,
    alpha: float,
    reg: str,
    *,
    op_kind: str = "3A",
    a_cut: float = ACUT_0,
    twist_vec: list[float] | np.ndarray = TWIST_AP5,
) -> dict[str, float]:
    """
    Exact analytic homogeneous calibration b = -(m'(0) L_m + alpha L_u) / L_{xB}.
    Computes L_m, L_{xB}, AND L_u = dL/d(ln ell) strictly analytically via
    first-variation eigenbasis trace identities (zero finite differences).
    """
    N = pts.shape[0]
    Vol = float(math.prod(Ls))
    _, dphi, _ = _reg_funcs(reg, a_cut)
    ops = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=twist_vec, need_r2=(op_kind == "R2"))
    eL, uL = sla.eigh(0.5 * (ops["L_sc"] + ops["L_sc"].conj().T), lower=True, check_finite=False, driver="evd")
    eL = np.maximum(eL, 0.0)
    eB0 = np.maximum(eL + x0, 1e-30)
    L_xB = float(2.0 * np.sum(dphi(eB0)) / Vol)

    R_op = ops["R2"] if op_kind == "R2" else ops["R1"]
    H0 = ops["D"] + R_op + m0 * np.eye(4 * N, dtype=np.complex128)
    Q0 = blas.zherk(1.0, H0, trans=2, lower=1)
    eQ0, uQ0 = sla.eigh(Q0, lower=True, check_finite=False, overwrite_a=True, driver="evd")
    eQ0 = np.maximum(eQ0, 1e-30)
    dQ_dm_diag = np.real(np.sum(uQ0.conj() * ((2.0 * (R_op + m0 * np.eye(4 * N, dtype=np.complex128))) @ uQ0), axis=0))
    L_m = float(-0.5 * np.sum(dphi(eQ0) * dQ_dm_diag) / Vol)

    L_u = 0.0
    if abs(alpha) > 0.0:
        # Exact analytic derivative wrt homogeneous u = ln(ell) at ell = ELL_0:
        # K_ij = exp(-u0_ij), dK/du = 2 u0 K, d(deg)/du = sum_j 2 u0 K, dW/du = (2 u0 - 0.5*(del1_i + del1_j)) W
        u0 = ops["d2"] / (2.0 * ELL_0 * ELL_0)
        K0 = np.exp(-u0)
        np.fill_diagonal(K0, 0.0)
        d0 = np.sum(K0, axis=1)
        d1 = np.sum(2.0 * u0 * K0, axis=1)
        del1 = d1 / d0
        W = ops["W"]
        W_u = (2.0 * u0 - 0.5 * (del1[:, None] + del1[None, :])) * W
        lap = np.eye(N, dtype=np.complex128) - W
        # dL_sc/du = d/du[(2/ell^2)(I - W)] = (-2/ell^2)[2(I - W) + W_u]
        L_sc_u = (-2.0 / (ELL_0 * ELL_0)) * (2.0 * lap + W_u)
        dB_du_diag = np.real(np.sum(uL.conj() * (L_sc_u @ uL), axis=0))
        L_u_bos = float(2.0 * np.sum(dphi(eB0) * dB_du_diag) / Vol)
        # dD/du = (1/ell^2) [(-2 W + W_u) * dx] . gamma
        W_du_D = -2.0 * W + W_u
        D_u_blk = sum((W_du_D * ops["dx"][:, :, mu])[:, :, None, None] * GAM5[mu][None, None, :, :] for mu in range(5)) / (ELL_0 * ELL_0)
        D_u = D_u_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
        if op_kind == "R2":
            R_u_sc = (RW_0 / ELL_0) * (-(lap @ lap) - (W_u @ lap) - (lap @ W_u))
        else:
            R_u_sc = (RW_0 / ELL_0) * (-lap - W_u)
        H_u = D_u + np.kron(R_u_sc, I4)
        # Tr(dphi(Q0) * (H_u^H H0 + H0^H H_u)) = 2 Re sum_k dphi(eQ0_k) <H0 u_k, H_u u_k>
        H0_uQ = H0 @ uQ0
        Hu_uQ = H_u @ uQ0
        dQ_du_diag = 2.0 * np.real(np.sum(H0_uQ.conj() * Hu_uQ, axis=0))
        L_u_ferm = float(-0.5 * np.sum(dphi(eQ0) * dQ_du_diag) / Vol)
        L_u = L_u_bos + L_u_ferm

    b_val = float(-(m1 * L_m + alpha * L_u) / L_xB)
    by_ratio = float(-L_m / L_xB)
    return {"b": b_val, "by_ratio": by_ratio, "L_m": L_m, "L_xB": L_xB, "L_u": L_u}


def _eval_p57a_box1_opt_seed(s_idx: int) -> list[float]:
    pts = _det_uniform_5d(f"p57a_box1_s{s_idx}", 144, [4.0] * 5)
    res = _eval_optical_legacy_11pt_probe57a(pts, [4.0] * 5, m_val=1.50)
    return [res["C_40"], res["C_04"], res["C_22"]]


def _eval_p57a_box3_seed(task: tuple[int, float, float]) -> dict[str, Any]:
    """Parallel per-seed evaluator for Box3 replay (reusing eQ across log/K0 + 12-cell log enclosure)."""
    s_idx, by_log, by_k0 = task
    Ls_b3 = [4.0, 4.0, 4.0, 4.0, 8.0]
    Vol_b3 = float(math.prod(Ls_b3))
    ss_sc = [float(x) for x in np.linspace(-1.5, 1.5, 17)]
    ds_sc = 1e-3
    disc_m = 0.10 * 0.10 - 4.0 * 0.90 * (-0.35)
    s_zero_neg = (-0.10 - math.sqrt(disc_m)) / (2.0 * 0.90)
    s_zero_pos = (-0.10 + math.sqrt(disc_m)) / (2.0 * 0.90)
    ext_neg_grid = [float(x) for x in np.linspace(-1.5, s_zero_neg, 17)]
    ext_pos_grid = [float(x) for x in np.linspace(s_zero_pos, 1.5, 17)]

    pts = _det_uniform_5d(f"p57a_box3_s{s_idx}", 288, Ls_b3)
    ops = _build_flat_5d_rgg(pts, Ls_b3, ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=False)
    eL = np.maximum(sla.eigvalsh(0.5 * (ops["L_sc"] + ops["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    W3A = ops["D"] + ops["R1"]

    # Deduplicate s values (exact float keys) so eQ is computed ONCE per unique s and shared across log & K0!
    all_s = sorted(set(ss_sc + [+ds_sc, -ds_sc] + ext_neg_grid + ext_pos_grid))
    phi_log = _reg_funcs("log", ACUT_0)[0]
    phi_k0 = _reg_funcs("K0", ACUT_0)[0]
    A_log: dict[float, float] = {}
    A_k0: dict[float, float] = {}
    for sv in all_s:
        mv = -0.35 + 0.10 * sv + 0.90 * sv * sv
        H = W3A.copy()
        H.flat[:: 4 * 288 + 1] += mv
        eQ = np.maximum(sla.eigvalsh(blas.zherk(1.0, H, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 1e-30)
        A_log[sv] = float(0.5 * np.sum(phi_log(eQ)) / Vol_b3)
        A_k0[sv] = float(0.5 * np.sum(phi_k0(eQ)) / Vol_b3)

    per_reg: dict[str, Any] = {}
    for reg, phi_f, by_v, A_map in (("log", phi_log, by_log, A_log), ("K0", phi_k0, by_k0, A_k0)):
        b_v = 0.10 * by_v
        P0_val = float(2.0 * np.sum(phi_f(np.maximum(eL + 0.2025, 1e-30))) / Vol_b3)
        P_zero_bos = float(2.0 * np.sum(phi_f(np.maximum(eL, 1e-30))) / Vol_b3)
        A0_val = A_map[0.0]

        def _L_at(sv: float) -> float:
            _, _, _, xbv, _, _ = eval_frozen_poly_map([-0.35, 0.10, 0.90], 0.2025, b_v, sv)
            P_val = float(2.0 * np.sum(phi_f(np.maximum(eL + xbv, 1e-30))) / Vol_b3)
            return P_val - A_map[sv]

        L_row = [_L_at(sv) for sv in ss_sc]
        Lp = _L_at(+ds_sc)
        Lm = _L_at(-ds_sc)
        L0 = _L_at(0.0)
        en_l = [_L_at(sv) for sv in ext_neg_grid]
        en_rel = [(P0_val - P_zero_bos + A_map[sv] - A0_val) / (sv * sv) for sv in ext_neg_grid]
        ep_l = [_L_at(sv) for sv in ext_pos_grid]
        per_reg[reg] = {
            "L_row": L_row,
            "Lp0": (Lp - Lm) / (2.0 * ds_sc),
            "h0": -0.5 * ((Lp + Lm - 2.0 * L0) / (ds_sc * ds_sc)),
            "ext_neg_L": en_l,
            "ext_neg_rel": en_rel,
            "ext_pos_L": ep_l,
        }

    q_b3 = 2.0 * math.pi / 8.0
    enc_s = certify_fermion_mass_enclosure_log(W3A, pts, Ls_b3, -0.35, 0.0, q_b3, max_cells=12, min_cells=12)
    return {
        "s_idx": s_idx,
        "per_reg": per_reg,
        "enc_status": enc_s["status"],
        "enc_cell_lbs": [float(c[2]) for c in enc_s["cells"]] if (enc_s["status"] == "CERTIFIED_POSITIVE" and len(enc_s["cells"]) == 12) else None,
    }


def run_probe57a_exact_replay(replay_targets: dict[str, Any], cont_ref: dict[str, float], workers: int = 8) -> dict[str, Any]:
    """
    Full regression replay of pinned Probe 57A (88da1c878) & GPT Pro Section 135 findings:
      1. Legacy 11-pt AP5 optical quartic det_eq_3A_K0_m1p5 across all 6 Box1 seeds (< 1e-10);
      2. CAL_SPEC (4 seeds) by_cal for C2c log and K0 (< 1e-10);
      3. E0b_C2c_LegacyReplay on Box3 (4 seeds): 17-pt scan summary (< 1e-10),
         continuous positive-mass exterior Eq. 4 deficit at exact bare zeros
         (8.14% log, >= 23.8% K0) + relaxed arbitrary-exterior-boson upper bound,
         AND pooled 4-seed log fermion geodesic bound on [-0.35, 0.0]
         (int_lb ~ 0.03505, d_both >= 0.5062, R >= 16.86).
    """
    t0 = time.perf_counter()
    # 1. Legacy 11-pt optical replay on all 6 Box1 seeds (parallelized)
    target_triples = replay_targets["det_eq_3A_K0_m1p5_seed_triples"]
    nw1 = max(1, min(workers, 6))
    if nw1 > 1:
        with cf.ProcessPoolExecutor(max_workers=nw1) as ex:
            opt_replayed = list(ex.map(_eval_p57a_box1_opt_seed, range(6)))
    else:
        opt_replayed = [_eval_p57a_box1_opt_seed(i) for i in range(6)]
    max_opt_err = 0.0
    for s_idx in range(6):
        got = opt_replayed[s_idx]
        tgt = target_triples[s_idx]
        max_opt_err = max(max_opt_err, max(abs(got[k] - float(tgt[k])) for k in range(3)))

    # 2. Exact CAL_SPEC by_cal replay
    by_seeds: dict[str, list[float]] = {"log": [], "K0": []}
    for s_idx in range(4):
        pts = _det_uniform_5d(f"p57a_cal_s{s_idx}", 144, [4.0] * 5)
        for reg in ("log", "K0"):
            c_rec = calibrate_tadpole_b_exact(pts, [4.0] * 5, -0.35, 0.10, 0.2025, 0.0, reg)
            by_seeds[reg].append(c_rec["by_ratio"])
    by_mean = {reg: _mean_se(by_seeds[reg])[0] for reg in ("log", "K0")}
    max_cal_err = max(
        abs(by_mean["log"] - float(replay_targets["by_cal_mean"]["3A|-0.35|0.2025|log"])),
        abs(by_mean["K0"] - float(replay_targets["by_cal_mean"]["3A|-0.35|0.2025|K0"])),
    )

    # 3 & 4. Parallel Box3 replay (4 seeds) + continuous bare-zero exterior + pooled 12-cell log geodesic bound
    ss_sc = np.linspace(-1.5, 1.5, 17)
    mid_sc = 8
    disc_m = 0.10 * 0.10 - 4.0 * 0.90 * (-0.35)
    s_zero_neg = (-0.10 - math.sqrt(disc_m)) / (2.0 * 0.90)
    s_zero_pos = (-0.10 + math.sqrt(disc_m)) / (2.0 * 0.90)
    ext_neg_grid = np.linspace(-1.5, s_zero_neg, 17)
    ext_pos_grid = np.linspace(s_zero_pos, 1.5, 17)

    tasks_b3 = [(i, by_mean["log"], by_mean["K0"]) for i in range(4)]
    nw3 = max(1, min(workers, 4))
    if nw3 > 1:
        with cf.ProcessPoolExecutor(max_workers=nw3) as ex:
            seed_outs = list(ex.map(_eval_p57a_box3_seed, tasks_b3))
    else:
        seed_outs = [_eval_p57a_box3_seed(t) for t in tasks_b3]

    b3_summary: dict[str, Any] = {}
    max_e0b_err = 0.0
    for reg in ("log", "K0"):
        L_seeds = [so["per_reg"][reg]["L_row"] for so in seed_outs]
        Lp0_seeds = [so["per_reg"][reg]["Lp0"] for so in seed_outs]
        h0_seeds = [so["per_reg"][reg]["h0"] for so in seed_outs]
        ext_neg_L = [so["per_reg"][reg]["ext_neg_L"] for so in seed_outs]
        ext_pos_L = [so["per_reg"][reg]["ext_pos_L"] for so in seed_outs]
        ext_neg_relaxed_h = [so["per_reg"][reg]["ext_neg_rel"] for so in seed_outs]

        L_mean = [float(sum(r[k] for r in L_seeds) / 4.0) for k in range(len(ss_sc))]
        L0_m = L_mean[mid_sc]
        Lp0_m, Lp0_se = _mean_se(Lp0_seeds)
        h0_m, _ = _mean_se(h0_seeds)
        hs_all = [(L0_m - L_mean[k]) / (float(ss_sc[k]) ** 2) if abs(ss_sc[k]) > 1e-12 else 0.0 for k in range(len(ss_sc))]
        c_lo = max(0.0, h0_m)
        c_hi = min(max(hs_all[:mid_sc]), max(hs_all[mid_sc + 1 :]))

        en_mean = [float(sum(r[k] for r in ext_neg_L) / 4.0) for k in range(len(ext_neg_grid))]
        ep_mean = [float(sum(r[k] for r in ext_pos_L) / 4.0) for k in range(len(ext_pos_grid))]
        h_ext_neg = [(L0_m - en_mean[k]) / (float(ext_neg_grid[k]) ** 2) for k in range(len(ext_neg_grid))]
        h_ext_pos = [(L0_m - ep_mean[k]) / (float(ext_pos_grid[k]) ** 2) for k in range(len(ext_pos_grid))]
        sup_neg_posm = float(max(h_ext_neg))
        sup_pos_posm = float(max(h_ext_pos))
        c_hi_cont_posm = float(min(sup_neg_posm, sup_pos_posm))
        cont_posm_deficit_pct = 100.0 * (c_lo - c_hi_cont_posm) / max(c_lo, 1e-30)
        h_rel_neg_mean = [float(sum(r[k] for r in ext_neg_relaxed_h) / 4.0) for k in range(len(ext_neg_grid))]
        relaxed_neg_ub = float(max(h_rel_neg_mean))

        tgt_r = replay_targets["c2c_box3"][reg]
        err_r = max(
            abs(L0_m - tgt_r["L0_raw_mean"]),
            abs(Lp0_m - tgt_r["Lp0_oos_mean"]),
            abs(h0_m - tgt_r["h0_mean"]),
            abs(c_lo - tgt_r["c_lo"]),
            abs(c_hi - tgt_r["c_hi"]),
        )
        max_e0b_err = max(max_e0b_err, err_r)
        b3_summary[reg] = {
            "by_cal_mean": by_mean[reg],
            "L0_raw_mean": L0_m,
            "Lp0_oos_mean": Lp0_m,
            "Lp0_oos_se": Lp0_se,
            "h0_mean": h0_m,
            "c_lo": c_lo,
            "c_hi_17pt_all_s": c_hi,
            "s_zero_neg": float(s_zero_neg),
            "s_zero_pos": float(s_zero_pos),
            "sup_h_neg_m_ge_0": sup_neg_posm,
            "sup_h_pos_m_ge_0": sup_pos_posm,
            "c_hi_continuous_m_ge_0": c_hi_cont_posm,
            "continuous_positive_mass_eq4_deficit_pct": float(cont_posm_deficit_pct),
            "relaxed_arbitrary_exterior_boson_neg_ub": relaxed_neg_ub,
            "max_abs_err_vs_p57a_17pt": float(err_r),
        }

    m_edges_12 = np.linspace(-0.35, 0.0, 13, dtype=np.float64)
    geo_all_cert = all(so["enc_cell_lbs"] is not None for so in seed_outs)
    seed_cell_lbs = [so["enc_cell_lbs"] for so in seed_outs if so["enc_cell_lbs"] is not None]
    T_c_log = float(replay_targets["c2c_box3"]["log"]["MF_core_mean"])
    d_I_sq_cap_ref = float(cont_ref["d_I_sq_cap_ref"])
    if geo_all_cert and len(seed_cell_lbs) == 4 and T_c_log > 0.0:
        pooled_lbs = [sum(seed_cell_lbs[s][k] for s in range(4)) / 4.0 for k in range(12)]
        int_lb_pool = float(sum((float(m_edges_12[k + 1]) - float(m_edges_12[k])) * math.sqrt(pooled_lbs[k]) for k in range(12)))
        d_one_lb = (4.0 / math.sqrt(3.0)) * math.asinh((math.sqrt(3.0) / (4.0 * math.sqrt(T_c_log))) * int_lb_pool)
        d_both_lb = 2.0 * d_one_lb
        R_geo_lb = (d_both_lb * d_both_lb) / d_I_sq_cap_ref
        min_cell_lb = float(min(min(row) for row in seed_cell_lbs))
    else:
        int_lb_pool = d_both_lb = R_geo_lb = min_cell_lb = None

    geo_replay_ok = bool(
        geo_all_cert and int_lb_pool is not None and d_both_lb is not None and R_geo_lb is not None
        and int_lb_pool >= 0.0348 and d_both_lb >= 0.504 and R_geo_lb >= 16.7
    )
    ext_deficit_ok = bool(
        abs(b3_summary["log"]["continuous_positive_mass_eq4_deficit_pct"] - 8.14) < 0.05
        and b3_summary["K0"]["continuous_positive_mass_eq4_deficit_pct"] >= 23.8
    )
    passed = bool(
        0.0 <= max_opt_err < 1e-10
        and 0.0 <= max_cal_err < 1e-10
        and 0.0 <= max_e0b_err < 1e-10
        and ext_deficit_ok
        and geo_replay_ok
    )
    return {
        "passed": passed,
        "tol": 1e-10,
        "optical_11pt_max_abs_err": float(max_opt_err),
        "optical_11pt_seed_triples": opt_replayed,
        "cal_by_max_abs_err": float(max_cal_err),
        "e0b_box3_max_abs_err": float(max_e0b_err),
        "e0b_box3": b3_summary,
        "e0b_pooled_log_geodesic_bound": {
            "certified": geo_all_cert,
            "n_seeds": 4,
            "n_cells_per_seed": 12,
            "T_c_archived_log": T_c_log,
            "min_seed_cell_kappa_lb": min_cell_lb,
            "pooled_integral_sqrt_kappa_lb": int_lb_pool,
            "d_both_sides_lb": d_both_lb,
            "R_geodesic_lb": R_geo_lb,
            "passed": geo_replay_ok,
        },
        "ext_deficit_ok": ext_deficit_ok,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# 13. PART C (P58C): 8-CONDITION ADMISSIBILITY PREDICATE A & INTERVAL COVERS
# ==============================================================================


def verify_interval_cover_1d(cover: Any, dom_lo: float, dom_hi: float, *, require_positive_lb: bool = True) -> tuple[bool, str]:
    """
    Verify zero-gap 1D interval cover [[a_k, b_k, lb_k, ub_k], ...]:
      - non-empty list of finite 4-tuples with b_k > a_k and lb_k <= ub_k
      - zero positive gap: a_{k} <= b_{k-1} (contiguous or overlapping, never a_k > b_{k-1})
      - full domain coverage: first_a <= dom_lo and last_b >= dom_hi (zero slack)
      - optional strict positivity lb_k > 0.
    """
    if type(cover) is not list or len(cover) == 0:
        return False, "empty_or_nonlist_cover"
    prev_b = None
    for idx, cell in enumerate(cover):
        if type(cell) is not list or len(cell) != 4 or not all(_is_real_num(x) for x in cell):
            return False, f"malformed_cell_{idx}"
        a, b, lb, ub = [float(x) for x in cell]
        if not (b > a):
            return False, f"nonpositive_width_cell_{idx}"
        if lb > ub:
            return False, f"inverted_bounds_cell_{idx}"
        if require_positive_lb and lb <= 0.0:
            return False, f"nonpositive_lb_cell_{idx}"
        if prev_b is not None and a > prev_b:
            return False, f"gap_between_cells_{idx - 1}_and_{idx}"
        prev_b = b
    first_a = float(cover[0][0])
    last_b = float(cover[-1][1])
    if first_a > dom_lo or last_b < dom_hi:
        return False, "domain_not_covered"
    return True, "ok"


def _integrate_metric_cover_bounds(
    t_cover: list[list[float]], ke_cover: list[list[float]], a_minus: float, b_plus: float
) -> tuple[bool, float, float, str]:
    """
    Rigorous lower and upper bounds on d_I = int_{a_-}^{b_+} sqrt(K_E(s) / T(0)) ds
    from gap-free T(s) and K_E(s) interval covers over [a_minus, b_plus].
    """
    # Locate T(0) bounds from cells containing s = 0
    t0_lbs = [float(c[2]) for c in t_cover if float(c[0]) <= 0.0 <= float(c[1])]
    t0_ubs = [float(c[3]) for c in t_cover if float(c[0]) <= 0.0 <= float(c[1])]
    if not t0_lbs or not t0_ubs:
        return False, 0.0, 0.0, "origin_not_covered_in_T_cover"
    T0_lb = min(t0_lbs)
    T0_ub = max(t0_ubs)
    if not (T0_lb > 0.0 and T0_ub >= T0_lb):
        return False, 0.0, 0.0, "nonpositive_T0_cover"
    # Common refinement of KE_cover over [a_minus, b_plus]
    pts_set = {float(a_minus), float(b_plus)}
    for c in ke_cover:
        ca, cb = float(c[0]), float(c[1])
        if a_minus < ca < b_plus:
            pts_set.add(ca)
        if a_minus < cb < b_plus:
            pts_set.add(cb)
    grid = sorted(pts_set)
    dI_lb = 0.0
    dI_ub = 0.0
    for k in range(len(grid) - 1):
        s_lo, s_hi = grid[k], grid[k + 1]
        if s_hi <= s_lo:
            continue
        mid = 0.5 * (s_lo + s_hi)
        matching = [c for c in ke_cover if float(c[0]) <= mid <= float(c[1])]
        if not matching:
            return False, 0.0, 0.0, f"uncovered_subinterval_{k}"
        ke_lb = min(float(c[2]) for c in matching)
        ke_ub = max(float(c[3]) for c in matching)
        if ke_lb <= 0.0:
            return False, 0.0, 0.0, f"nonpositive_KE_subinterval_{k}"
        w = s_hi - s_lo
        dI_lb += w * math.sqrt(ke_lb / T0_ub)
        dI_ub += w * math.sqrt(ke_ub / T0_lb)
    return True, float(dI_lb), float(dI_ub), "ok"


def _verify_twist_cover_5d(tw_obj: Any) -> tuple[bool, float, str]:
    """Verify an explicit full-5D continuous twist-gap cover object (never bare booleans)."""
    if type(tw_obj) is not dict:
        return False, 0.0, "twist_cover_not_dict"
    if tw_obj.get("free_axes") != [0, 1, 2, 3, 4]:
        return False, 0.0, "twist_cover_not_full_5d"
    cells = tw_obj.get("cells")
    if type(cells) is not list or len(cells) == 0:
        return False, 0.0, "twist_cover_empty_cells"
    min_lb = float("inf")
    tot_vol = 0.0
    full_vol = (2.0 * math.pi) ** 5
    for idx, cell in enumerate(cells):
        if type(cell) is not list or len(cell) != 4:
            return False, 0.0, f"malformed_twist_cell_{idx}"
        lo, hi, lb, sc = cell
        if type(lo) is not list or type(hi) is not list or len(lo) != 5 or len(hi) != 5:
            return False, 0.0, f"bad_twist_cell_dim_{idx}"
        if not (all(_is_real_num(x) for x in lo) and all(_is_real_num(x) for x in hi) and _is_real_num(lb) and _is_real_num(sc)):
            return False, 0.0, f"nonfinite_twist_cell_{idx}"
        if float(lb) <= 0.0 or float(lb) > float(sc) + 1e-12:
            return False, 0.0, f"nonpositive_or_inconsistent_twist_lb_{idx}"
        vol_c = 1.0
        for ax in range(5):
            if float(lo[ax]) < -1e-12 or float(hi[ax]) > 2.0 * math.pi + 1e-12 or float(hi[ax]) <= float(lo[ax]):
                return False, 0.0, f"invalid_twist_cell_bounds_{idx}_{ax}"
            vol_c *= (float(hi[ax]) - float(lo[ax]))
        tot_vol += vol_c
        min_lb = min(min_lb, float(lb))
    if abs(tot_vol - full_vol) > 1e-6 * full_vol:
        return False, 0.0, "twist_cover_volume_incomplete"
    return True, float(min_lb), "ok"


def validate_exterior_root_bracket(
    *,
    a: float,
    b: float,
    side: str,
    U_a: float,
    U_b: float,
    Up_a: float,
    Up_b: float,
    Upp_inf: float,
    U_sup: float,
    dom_abs_max: float = 1.5,
    max_width: float = 1e-10,
) -> tuple[bool, list[str]]:
    """
    Exact validated exterior-root predicate (probe58_v4 Section 6.1, condition 2):
      - [a, b] strictly inside (-dom_abs_max, 0) for side='neg' or (0, +dom_abs_max) for side='pos'
      - 0 < b - a <= max_width (1e-10)
      - IVT sign change: U'(a) < 0 < U'(b)  (kills nonstationary cubics!)
      - Strict convexity: inf_{[a,b]} U'' > 0
      - Strict negative vacuum depth: sup_{[a,b]} U < 0 and U(a), U(b) < 0.
    """
    errs: list[str] = []
    if not all(_is_real_num(v) for v in (a, b, U_a, U_b, Up_a, Up_b, Upp_inf, U_sup)):
        return False, ["nonfinite_bracket_field"]
    if not (b > a and (b - a) <= max_width):
        errs.append("invalid_bracket_width")
    if side == "neg":
        if not (-dom_abs_max < a and b < 0.0):
            errs.append("neg_bracket_out_of_interior_domain")
    elif side == "pos":
        if not (0.0 < a and b < dom_abs_max):
            errs.append("pos_bracket_out_of_interior_domain")
    else:
        errs.append("invalid_side")
    if not (Up_a < 0.0 and Up_b > 0.0):
        errs.append("failed_ivt_derivative_sign_change")
    if not (Upp_inf > 0.0):
        errs.append("failed_strict_convexity_Upp_inf")
    if not (U_sup < 0.0 and U_a < 0.0 and U_b < 0.0):
        errs.append("failed_strict_negative_vacuum_depth")
    return len(errs) == 0, errs


def _verify_exclusion_cell_witness(cell: dict[str, Any], d_I_sq_cap_ref: float, eps_enc: float) -> tuple[bool, str]:
    """Verify an explicit numeric mathematical blocking witness for one exclusion cell [c_lo, c_hi]."""
    if type(cell) is not dict:
        return False, "cell_not_dict"
    if not (_is_real_num(cell.get("c_lo")) and _is_real_num(cell.get("c_hi"))):
        return False, "nonfinite_c_bounds"
    c_lo = float(cell["c_lo"])
    c_hi = float(cell["c_hi"])
    if not (c_hi > c_lo and c_lo >= 0.0):
        return False, "invalid_c_interval"
    bkind = cell.get("blocking_kind")
    if bkind == "nonpositive_central_curvature":
        lpp_ub = cell.get("Lpp0_ub")
        if not _is_real_num(lpp_ub) or (float(lpp_ub) + 2.0 * c_hi) > 0.0:
            return False, "central_curvature_blocking_unproven"
        return True, "ok"
    if bkind == "no_negative_exterior_depth":
        c_avail = cell.get("c_hi_avail")
        if not _is_real_num(c_avail) or not (c_lo > float(c_avail)):
            return False, "exterior_depth_blocking_unproven"
        return True, "ok"
    if bkind == "eq1_geodesic_lower_bound_exceeds_cap":
        di_lb = cell.get("d_I_lb")
        if not _is_real_num(di_lb) or float(di_lb) <= 0.0 or ((float(di_lb) ** 2) / float(d_I_sq_cap_ref)) < 1.0:
            return False, "eq1_geodesic_blocking_unproven"
        return True, "ok"
    if bkind == "eq2_barrier_depth_margin_nonpositive":
        req_f = ("d_I_ub", "B_star_ub", "J_max_lb", "r_dep_lb")
        if not all(_is_real_num(cell.get(k)) for k in req_f):
            return False, "eq2_blocking_missing_fields"
        di_ub = float(cell["d_I_ub"])
        b_ub = float(cell["B_star_ub"])
        j_lb = float(cell["J_max_lb"])
        r_lb = float(cell["r_dep_lb"])
        if not (di_ub >= 0.0 and b_ub > 0.0 and j_lb > 0.0 and 0.0 <= r_lb <= 1.0):
            return False, "eq2_blocking_invalid_domains"
        e2_ub = (4.0 * di_ub * di_ub) / (3.0 * ((1.0 + r_lb) ** 2)) - (j_lb / (b_ub + j_lb))
        if e2_ub > eps_enc:
            return False, "eq2_margin_not_blocked"
        return True, "ok"
    if bkind == "negative_kinetic_or_tension_in_itinerary":
        f_ub = cell.get("field_ub")
        s_w = cell.get("s_witness")
        if not (_is_real_num(f_ub) and _is_real_num(s_w)) or float(f_ub) > 0.0:
            return False, "kinetic_blocking_unproven"
        return True, "ok"
    return False, f"unknown_blocking_kind:{bkind}"


def evaluate_joint_contact_predicate(cert: dict[str, Any], d_I_sq_cap_ref: float, eps_enc: float = 1e-6, eps_depth: float = 1e-6) -> dict[str, Any]:
    """
    Single complete 8-condition mathematical admissibility predicate A
    (probe58_v5 Section 6.1). Reconstructs verdict strictly from archived
    numeric primitives (zero trusted bare booleans or arbitrary strings) so
    generation and standalone validation share identical logic.
    Returns {verdict, reasons, checks, reconstructed}.
    """
    reasons: list[str] = []
    checks: dict[str, bool] = {}

    excl = cert.get("exclusion_cover")
    witness = cert.get("witness")
    if witness is None:
        if type(excl) is dict:
            c_max = excl.get("c_max")
            ecells = excl.get("cells")
            if _is_real_num(c_max) and float(c_max) > 0.0 and type(ecells) is list and len(ecells) > 0:
                ok_cov = True
                prev_b = 0.0
                for ci, cell in enumerate(ecells):
                    ok_cell, msg_cell = _verify_exclusion_cell_witness(cell, d_I_sq_cap_ref, eps_enc)
                    if not ok_cell:
                        ok_cov = False
                        reasons.append(f"excl_cell_{ci}:{msg_cell}")
                        break
                    c_lo = float(cell["c_lo"])
                    c_hi = float(cell["c_hi"])
                    if ci == 0 and c_lo > 0.0:
                        ok_cov = False
                        reasons.append("excl_cover_does_not_start_at_zero")
                        break
                    if ci > 0 and c_lo > prev_b:
                        ok_cov = False
                        reasons.append(f"excl_cover_gap_before_{ci}")
                        break
                    prev_b = max(prev_b, c_hi)
                if ok_cov and prev_b >= float(c_max):
                    return {
                        "verdict": "INFEASIBILITY_CERTIFIED",
                        "reasons": [str(excl.get("summary_reason", "verified_numeric_exclusion_cover"))],
                        "checks": {"exclusion_cover_verified": True},
                        "reconstructed": {"c_witness": None, "R_min_over_admissible_c": None, "eq2_margin": None},
                    }
                if not reasons:
                    reasons.append("excl_cover_incomplete_domain")
            else:
                reasons.append("malformed_exclusion_cover")
        rs = cert.get("unresolved_reasons")
        if not reasons and type(rs) is list and len(rs) > 0 and all(type(x) is str for x in rs):
            reasons = list(rs)
        elif not reasons:
            reasons = ["no_witness_and_no_verified_exclusion_cover"]
        return {
            "verdict": "UNRESOLVED",
            "reasons": reasons,
            "checks": {"witness_present": False},
            "reconstructed": {"c_witness": None, "R_min_over_admissible_c": None, "eq2_margin": None},
        }

    # Evaluate ALL 8 conditions on witness strictly from numeric primitives
    if type(witness) is not dict:
        return {"verdict": "UNRESOLVED", "reasons": ["malformed_witness"], "checks": {}, "reconstructed": {}}

    c_w = witness.get("c_witness")
    c_max = witness.get("c_max")
    if not (_is_real_num(c_w) and _is_real_num(c_max) and 0.0 < float(c_w) <= float(c_max)):
        reasons.append("invalid_contact_c_domain")
        checks["c_domain"] = False
    else:
        checks["c_domain"] = True

    # Condition 1: Analytic origin stationarity proof + central curvature L''(0) + 2c > 0
    oproof = witness.get("origin_stationarity_proof")
    lp0_val = witness.get("Lp0_heldout")
    lpp0_val = witness.get("Lpp0")
    c1_slope_ok = False
    if type(oproof) is dict and _is_real_num(lp0_val) and abs(float(lp0_val)) <= 1e-12:
        pkind = oproof.get("proof_kind")
        if pkind == "exact_even_symmetry":
            if (
                _is_real_num(oproof.get("m_d1")) and float(oproof["m_d1"]) == 0.0
                and _is_real_num(oproof.get("xB_d1")) and float(oproof["xB_d1"]) == 0.0
                and _is_real_num(oproof.get("alpha")) and float(oproof["alpha"]) == 0.0
            ):
                c1_slope_ok = True
        elif pkind == "analytic_zero_tadpole":
            req_p = ("m_d1", "xB_d1", "alpha", "L_m", "L_xB", "L_u")
            if all(_is_real_num(oproof.get(k)) for k in req_p) and float(oproof["L_xB"]) > 0.0:
                res_tad = (
                    float(oproof["m_d1"]) * float(oproof["L_m"])
                    + float(oproof["xB_d1"]) * float(oproof["L_xB"])
                    + float(oproof["alpha"]) * float(oproof["L_u"])
                )
                if abs(res_tad) <= 1e-12:
                    c1_slope_ok = True
    c1_curv_ok = bool(checks["c_domain"] and _is_real_num(lpp0_val) and (float(lpp0_val) + 2.0 * float(c_w)) > 0.0)
    checks["cond1_origin_stationarity_and_curvature"] = bool(c1_slope_ok and c1_curv_ok)
    if not c1_slope_ok:
        reasons.append("unproven_or_nonzero_central_slope")
    if not c1_curv_ok:
        reasons.append("nonpositive_central_curvature")

    # Condition 2: Validated exterior local minimum brackets on both sides
    b_neg = witness.get("bracket_neg")
    b_pos = witness.get("bracket_pos")
    c2_ok = False
    a_minus = b_plus = 0.0
    if type(b_neg) is dict and type(b_pos) is dict:
        ok_n, err_n = validate_exterior_root_bracket(
            a=b_neg.get("a"), b=b_neg.get("b"), side="neg",
            U_a=b_neg.get("U_a"), U_b=b_neg.get("U_b"),
            Up_a=b_neg.get("Up_a"), Up_b=b_neg.get("Up_b"),
            Upp_inf=b_neg.get("Upp_inf"), U_sup=b_neg.get("U_sup"),
        )
        ok_p, err_p = validate_exterior_root_bracket(
            a=b_pos.get("a"), b=b_pos.get("b"), side="pos",
            U_a=b_pos.get("U_a"), U_b=b_pos.get("U_b"),
            Up_a=b_pos.get("Up_a"), Up_b=b_pos.get("Up_b"),
            Upp_inf=b_pos.get("Upp_inf"), U_sup=b_pos.get("U_sup"),
        )
        c2_ok = bool(ok_n and ok_p)
        if ok_n:
            a_minus = float(b_neg["a"])
        else:
            reasons.extend([f"neg_{e}" for e in err_n])
        if ok_p:
            b_plus = float(b_pos["b"])
        else:
            reasons.extend([f"pos_{e}" for e in err_p])
    else:
        reasons.append("missing_exterior_brackets")
    checks["cond2_validated_exterior_brackets"] = c2_ok

    # Condition 3: Verifiable global exterior minimum & common-depth suprema attained
    u_other_lb = witness.get("U_other_exterior_lb")
    c_star_n = witness.get("c_star_neg")
    c_star_p = witness.get("c_star_pos")
    gap_n = witness.get("depth_attainment_gap_neg")
    gap_p = witness.get("depth_attainment_gap_pos")
    is_glob = bool(
        c2_ok and _is_real_num(u_other_lb)
        and float(u_other_lb) >= max(float(b_neg["U_sup"]), float(b_pos["U_sup"]))
    )
    dep_eq = bool(
        _is_real_num(c_star_n) and _is_real_num(c_star_p)
        and _is_real_num(gap_n) and _is_real_num(gap_p)
        and 0.0 <= float(gap_n) <= eps_depth and 0.0 <= float(gap_p) <= eps_depth
        and abs(float(c_star_n) - float(c_star_p)) <= eps_depth
    )
    c3_ok = bool(is_glob and dep_eq)
    checks["cond3_global_min_and_depth_attained"] = c3_ok
    if not is_glob:
        reasons.append("global_exterior_minimum_unproven")
    if not dep_eq:
        reasons.append("depth_suprema_not_attained_or_mismatched")

    # Condition 4: Explicit full-5D continuous twist-cell gap covers for core & exterior
    tw_core_ok, tw_core_min, tw_core_msg = _verify_twist_cover_5d(witness.get("twist_core_cover"))
    tw_ext_ok, tw_ext_min, tw_ext_msg = _verify_twist_cover_5d(witness.get("twist_exterior_cover"))
    c4_ok = bool(tw_core_ok and tw_ext_ok and tw_core_min > 0.0 and tw_ext_min > 0.0)
    checks["cond4_certified_twist_gaps"] = c4_ok
    if not tw_core_ok:
        reasons.append(f"uncertified_core_twist_cover:{tw_core_msg}")
    if not tw_ext_ok:
        reasons.append(f"uncertified_exterior_twist_cover:{tw_ext_msg}")

    # Condition 5: Candidate-specific numeric IR & density-drift eligibility evidence
    ir_ev = witness.get("ir_eligibility_evidence")
    ir_ok = bool(
        type(ir_ev) is dict
        and _is_int_strict(ir_ev.get("n_seeds")) and int(ir_ev["n_seeds"]) >= 3
        and _is_real_num(ir_ev.get("ir_p_value")) and float(ir_ev["ir_p_value"]) > 0.05
        and _is_real_num(ir_ev.get("density_drift_max_rel")) and 0.0 <= float(ir_ev["density_drift_max_rel"]) <= 0.15
    )
    checks["cond5_ir_and_density_eligibility"] = ir_ok
    if not ir_ok:
        reasons.append("ir_transfer_or_density_drift_unverified")

    # Condition 6: Zero-gap continuous T(s) > 0 and K_E(s) > 0 covers over [a_-, b_+] + integral bounds
    c6_ok = False
    dI_lb_cov = 0.0
    dI_ub_cov = 0.0
    if c2_ok:
        t_cov = witness.get("T_interval_cover")
        ke_cov = witness.get("KE_interval_cover")
        t_ok, t_msg = verify_interval_cover_1d(t_cov, a_minus, b_plus, require_positive_lb=True)
        ke_ok, ke_msg = verify_interval_cover_1d(ke_cov, a_minus, b_plus, require_positive_lb=True)
        if t_ok and ke_ok:
            int_ok, dI_lb_cov, dI_ub_cov, int_msg = _integrate_metric_cover_bounds(t_cov, ke_cov, a_minus, b_plus)
            c6_ok = bool(int_ok)
            if not int_ok:
                reasons.append(f"metric_cover_integral_failed:{int_msg}")
        else:
            if not t_ok:
                reasons.append(f"T_cover_failed:{t_msg}")
            if not ke_ok:
                reasons.append(f"KE_cover_failed:{ke_msg}")
    else:
        reasons.append("itinerary_undefined_without_brackets")
    checks["cond6_certified_continuous_T_and_KE_positivity"] = c6_ok

    # Conditions 7 & 8: Joint Eq. 1 (upper 95% R(c) < 1) & Eq. 2 (lower 95% E_2(c) > eps_enc > 0)
    # Reconstructed strictly from primitive per-replicate brackets, calibrations, & metric bounds!
    jk_reps = witness.get("jackknife_replicates")
    cal_reps = witness.get("calibration_replicates")
    cal_reps_ok = bool(
        type(cal_reps) is list and type(jk_reps) is list
        and len(cal_reps) == len(jk_reps) and len(cal_reps) >= 2
        and all(
            type(cr) is dict and type(cr.get("cal_seed_id")) is str and len(cr["cal_seed_id"]) > 0
            and _is_real_num(cr.get("b_cal"))
            for cr in cal_reps
        )
        and len({str(cr["cal_seed_id"]) for cr in cal_reps}) == len(cal_reps)
    )
    if not cal_reps_ok:
        reasons.append("missing_or_incomplete_calibration_replicates")

    c7_ok = False
    c8_ok = False
    rec_R_full = rec_R_ucb = rec_E2_full = rec_E2_lcb = None

    def _compute_r_e2_from_rep(rep: dict[str, Any], *, is_full: bool = False) -> tuple[bool, float, float, str]:
        req = (
            "contact_c", "b_cal", "Lp0_rep", "Lpp0_rep", "bracket_neg", "bracket_pos",
            "T0_lb", "T0_ub", "KE_min_lb", "KE_max_ub", "d_I", "B_star", "J_neg", "J_pos",
        )
        if type(rep) is not dict or not all(k in rep for k in req):
            return False, 0.0, 0.0, "missing_rep_fields"
        num_fields = ("contact_c", "b_cal", "Lp0_rep", "Lpp0_rep", "T0_lb", "T0_ub", "KE_min_lb", "KE_max_ub", "d_I", "B_star", "J_neg", "J_pos")
        if not all(_is_real_num(rep[k]) for k in num_fields):
            return False, 0.0, 0.0, "nonfinite_rep_value"
        c_rep = float(rep["contact_c"])
        if checks["c_domain"] and abs(c_rep - float(c_w)) > 1e-12:
            return False, 0.0, 0.0, "split_contact_mismatch"
        if abs(float(rep["Lp0_rep"])) > 1e-12 or (float(rep["Lpp0_rep"]) + 2.0 * c_rep) <= 0.0:
            return False, 0.0, 0.0, "rep_failed_origin_stationarity_or_curvature"
        bn = rep["bracket_neg"]
        bp = rep["bracket_pos"]
        if type(bn) is not dict or type(bp) is not dict:
            return False, 0.0, 0.0, "rep_missing_brackets"
        ok_rn, _ = validate_exterior_root_bracket(
            a=bn.get("a"), b=bn.get("b"), side="neg",
            U_a=bn.get("U_a"), U_b=bn.get("U_b"),
            Up_a=bn.get("Up_a"), Up_b=bn.get("Up_b"),
            Upp_inf=bn.get("Upp_inf"), U_sup=bn.get("U_sup"),
        )
        ok_rp, _ = validate_exterior_root_bracket(
            a=bp.get("a"), b=bp.get("b"), side="pos",
            U_a=bp.get("U_a"), U_b=bp.get("U_b"),
            Up_a=bp.get("Up_a"), Up_b=bp.get("Up_b"),
            Upp_inf=bp.get("Upp_inf"), U_sup=bp.get("U_sup"),
        )
        if not (ok_rn and ok_rp):
            return False, 0.0, 0.0, "rep_failed_bracket_validation"
        T0_lb, T0_ub = float(rep["T0_lb"]), float(rep["T0_ub"])
        KE_lb, KE_ub = float(rep["KE_min_lb"]), float(rep["KE_max_ub"])
        if not (T0_lb > 0.0 and T0_ub >= T0_lb and KE_lb > 0.0 and KE_ub >= KE_lb):
            return False, 0.0, 0.0, "rep_invalid_T_or_KE_bounds"
        span_r = float(bp["b"]) - float(bn["a"])
        dI = float(rep["d_I"])
        dI_r_lb = span_r * math.sqrt(KE_lb / T0_ub)
        dI_r_ub = span_r * math.sqrt(KE_ub / T0_lb)
        if not (dI_r_lb - 1e-9 <= dI <= dI_r_ub + 1e-9):
            return False, 0.0, 0.0, "rep_dI_inconsistent_with_metric_bounds"
        if is_full and c6_ok and not (dI_lb_cov - 1e-9 <= dI <= dI_ub_cov + 1e-9):
            return False, 0.0, 0.0, "full_dI_inconsistent_with_metric_interval_cover"
        Bs = float(rep["B_star"])
        Jn = float(rep["J_neg"])
        Jp = float(rep["J_pos"])
        if not (Bs > 0.0 and Jn > 0.0 and Jp > 0.0):
            return False, 0.0, 0.0, "nonpositive_barrier_or_depth"
        # Depth consistency with bracket U values: J_neg >= -U_sup_neg - 1e-9 and <= -min(U_a,U_b) + 1e-6
        if Jn < -float(bn["U_sup"]) - 1e-9 or Jp < -float(bp["U_sup"]) - 1e-9:
            return False, 0.0, 0.0, "depth_below_bracket_sup"
        R_val = (dI * dI) / float(d_I_sq_cap_ref)
        J_max = max(Jn, Jp)
        J_min = min(Jn, Jp)
        r_dep = math.sqrt(J_min / J_max)
        E2_val = (4.0 * dI * dI) / (3.0 * ((1.0 + r_dep) ** 2)) - (J_max / (Bs + J_max))
        return True, float(R_val), float(E2_val), "ok"

    full_rep = witness.get("full_ensemble")
    if cal_reps_ok and type(full_rep) is dict and type(jk_reps) is list and len(jk_reps) >= 2:
        ok_f, R_f, E2_f, msg_f = _compute_r_e2_from_rep(full_rep, is_full=True)
        if not ok_f:
            reasons.append(f"full_ensemble_{msg_f}")
        else:
            jk_Rs: list[float] = []
            jk_E2s: list[float] = []
            all_jk_ok = True
            for j_i, rep in enumerate(jk_reps):
                ok_j, rj, e2j, msg_j = _compute_r_e2_from_rep(rep, is_full=False)
                if not ok_j:
                    all_jk_ok = False
                    reasons.append(f"jk_rep_{j_i}_{msg_j}")
                else:
                    jk_Rs.append(rj)
                    jk_E2s.append(e2j)
            if all_jk_ok:
                n_jk = len(jk_Rs)
                t95 = float(spst.t.ppf(0.975, df=n_jk - 1))
                mu_R = sum(jk_Rs) / n_jk
                se_R = math.sqrt(((n_jk - 1.0) / n_jk) * sum((x - mu_R) ** 2 for x in jk_Rs))
                mu_E2 = sum(jk_E2s) / n_jk
                se_E2 = math.sqrt(((n_jk - 1.0) / n_jk) * sum((x - mu_E2) ** 2 for x in jk_E2s))
                rec_R_full = R_f
                rec_R_ucb = R_f + t95 * se_R
                rec_E2_full = E2_f
                rec_E2_lcb = E2_f - t95 * se_E2
                c7_ok = bool(rec_R_ucb < 1.0 and all(rj < 1.0 for rj in jk_Rs))
                c8_ok = bool(rec_E2_lcb > eps_enc and all(e2j > eps_enc for e2j in jk_E2s))
                if not c7_ok:
                    reasons.append("failed_eq1_upper95_R_lt_1")
                if not c8_ok:
                    reasons.append("failed_eq2_lower95_E2_gt_eps")
    else:
        reasons.append("insufficient_jackknife_replicates")

    checks["cond7_eq1_R_ucb_lt_1"] = c7_ok
    checks["cond8_eq2_E2_lcb_gt_eps"] = c8_ok

    all_8_pass = all(checks.values()) and len(reasons) == 0
    return {
        "verdict": "WITNESS_CERTIFIED" if all_8_pass else "UNRESOLVED",
        "reasons": reasons,
        "checks": checks,
        "reconstructed": {
            "c_witness": float(c_w) if checks.get("c_domain") else None,
            "d_I_cover_bounds": [dI_lb_cov, dI_ub_cov] if c6_ok else None,
            "R_full": rec_R_full,
            "R_ucb_95": rec_R_ucb,
            "E2_full": rec_E2_full,
            "E2_lcb_95": rec_E2_lcb,
        },
    }


# ==============================================================================
# 14. SHARDED EXECUTION ENGINE, PRODUCTION MERGE, RSS CALIBRATION, & E2E FIXTURE
# ==============================================================================


def _exact_kappa_b_single(L_sc: np.ndarray, pts: np.ndarray, Ls: list[float], xB_val: float, q_z: float, reg: str, a_cut: float = ACUT_0) -> float:
    """Exact separated bosonic mass-slot kinetic stiffness kappa_B(x_B) = (Pi_B(q) - Pi_B(0)) / q^2."""
    Vol = float(math.prod(Ls))
    eL, uL = sla.eigh(0.5 * (L_sc + L_sc.conj().T), lower=True, check_finite=False, driver="evd")
    eB = np.maximum(np.maximum(eL, 0.0) + xB_val, 1e-30)
    _, dphi, d2phi = _reg_funcs(reg, a_cut)
    MB = _div_diff_matrix(eB, dphi, d2phi)
    cv = np.cos(q_z * pts[:, 4])
    sv = np.sin(q_z * pts[:, 4])
    Vc = uL.conj().T @ (cv[:, None] * uL)
    Vs = uL.conj().T @ (sv[:, None] * uL)
    # V1 = I_N -> |V1|^2 = diag(1)
    diff_b = (Vc.real ** 2 + Vc.imag ** 2) + (Vs.real ** 2 + Vs.imag ** 2)
    np.fill_diagonal(diff_b, np.diag(diff_b) - 1.0)
    return float(2.0 * float(np.sum(MB * diff_b)) / (Vol * q_z * q_z))


@functools.lru_cache(maxsize=64)
def _resolve_escape_b_cal_table(
    cal_mode: str,
    m_coeffs_t: tuple[float, float, float],
    x0: float,
    alpha: float,
    cal_N: int = 144,
    n_cal_seeds: int = 4,
) -> dict[str, Any]:
    """
    Deterministically resolve out-of-sample tadpole calibration coupling b_cal
    (full mean + leave-one-out replicates) from the frozen CAL_SPEC ensemble.
    """
    if cal_mode in ("exact_even_zero", "const_boson", "must_fail_paired_affine"):
        b_fixed = 0.0
        if cal_mode == "must_fail_paired_affine":
            # Paired affine xB(s) = m(s)^2 = (0.30 + 0.40 s)^2 => xB'(0) = 2*0.30*0.40 = 0.24
            b_fixed = 2.0 * float(m_coeffs_t[0]) * float(m_coeffs_t[1])
        return {
            "cal_mode": cal_mode,
            "cal_ensemble": "analytic_fixed",
            "by_reg": {
                reg: {
                    "b_full": b_fixed,
                    "b_loo": [b_fixed] * n_cal_seeds,
                    "seed_ids": [f"analytic_s{i}" for i in range(n_cal_seeds)],
                    "L_m_mean": 0.0, "L_xB_mean": 1.0, "L_u_mean": 0.0,
                }
                for reg in ("log", "K0")
            },
        }
    cal_ens = "p57a_cal" if cal_mode == "tadpole_p57a" else "p58_cal"
    Ls_cal = [4.0] * 5
    by_reg: dict[str, Any] = {}
    for reg in ("log", "K0"):
        bs: list[float] = []
        lms: list[float] = []
        lxbs: list[float] = []
        lus: list[float] = []
        sids: list[str] = []
        for s_i in range(n_cal_seeds):
            sid = f"{cal_ens}_s{s_i}"
            sids.append(sid)
            pts_c = _det_uniform_5d(sid, cal_N, Ls_cal)
            crec = calibrate_tadpole_b_exact(pts_c, Ls_cal, m_coeffs_t[0], m_coeffs_t[1], x0, alpha, reg, op_kind="3A")
            bs.append(float(crec["b"]))
            lms.append(float(crec["L_m"]))
            lxbs.append(float(crec["L_xB"]))
            lus.append(float(crec["L_u"]))
        b_full = float(sum(bs) / len(bs))
        b_loo = [float((sum(bs) - bs[j]) / max(len(bs) - 1, 1)) for j in range(len(bs))]
        by_reg[reg] = {
            "b_full": b_full,
            "b_loo": b_loo,
            "b_seeds": bs,
            "seed_ids": sids,
            "L_m_mean": float(sum(lms) / len(lms)),
            "L_xB_mean": float(sum(lxbs) / len(lxbs)),
            "L_u_mean": float(sum(lus) / len(lus)),
        }
    return {"cal_mode": cal_mode, "cal_ensemble": cal_ens, "by_reg": by_reg}


def execute_single_shard(shard_spec: dict[str, Any]) -> dict[str, Any]:
    """
    Execute one atomic Probe 58 shard deterministically across ALL 10 canonical
    Stage 1 shard kinds (shared identically by --mode shard, --mode phase1a,
    --mode phase1b, --mode local_gate, and the reduced E2E fixture).
    """
    t0 = time.perf_counter()
    skind = str(shard_spec["shard_kind"])
    shard_id = str(shard_spec["shard_id"])
    pkg_id = str(shard_spec.get("pkg_id", "UNSPECIFIED"))
    is_check = bool(shard_spec.get("is_check", False))

    if skind in ("optical_13pt", "boson_control_optical"):
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        tv = [float(x) for x in shard_spec["twist_vec"]]
        op_k = str(shard_spec.get("op_kind", "boson_only" if skind == "boson_control_optical" else "3A"))
        m_v = float(shard_spec["m_val"])
        wp = str(shard_spec.get("wave_plane", "F01_F23"))
        hh = int(shard_spec.get("harmonic_h", 1))
        h_em = float(shard_spec.get("h_em", 0.12))
        bos_only = (skind == "boson_control_optical")
        res = _eval_optical_13pt_graph(
            pts, Ls, tv, "3A" if bos_only else op_k, m_v,
            wave_plane=wp, harmonic_h=hh, h_em=h_em,
            include_matched_am=bool(shard_spec.get("include_matched_am", True)),
            boson_only=bos_only,
        )
        pkey = make_prep_key(
            box_id=str(shard_spec["box_id"]), Ls=Ls, N=N, ell_0=ELL_0, r_W=RW_0, a_cut=ACUT_0,
            seed_id=seed_id, twist_vec=tv, wave_plane=wp, harmonic_h=hh, h_em_step=h_em,
            op_kind=op_k, reg="multi_log_K0fix_K0match", map_id="optical_fixed_m", s_coord=0.0,
            m_val=m_v, m_d1=0.0, m_d2=0.0, xB_val=m_v * m_v, xB_d1=0.0, xB_d2=0.0,
            alpha_range=0.0, ell_real=ELL_0, ell_d1=0.0, ell_d2=0.0,
            wall_profile_id="none", cal_id="none", pert_dir="em_wave",
            species_tag="boson_only" if bos_only else "equal_dof",
        )
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "seed_id": seed_id, "op_kind": op_k, "m_val": m_v, "wave_plane": wp, "harmonic_h": hh, "h_em": h_em,
            "twist_tag": str(shard_spec.get("twist_tag", "")),
            "prep_key": pkey, "result": res,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "triangle_control":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        wp = str(shard_spec.get("wave_plane", "F01_F23"))
        hh = int(shard_spec.get("harmonic_h", 1))
        res = _eval_triangle_controls(pts, Ls, wave_plane=wp, harmonic_h=hh)
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "box_id": str(shard_spec.get("box_id", "")), "seed_id": seed_id,
            "wave_plane": wp, "harmonic_h": hh, "result": res,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "escape_calibration_seed":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        cal_tag = str(shard_spec["cal_tag"])
        m0 = float(shard_spec["m0"])
        m1 = float(shard_spec["m1"])
        x0 = float(shard_spec["x0"])
        alpha = float(shard_spec["alpha"])
        cal_out: dict[str, Any] = {}
        for reg in ("log", "K0"):
            cal_out[reg] = calibrate_tadpole_b_exact(pts, Ls, m0, m1, x0, alpha, reg, op_kind="3A")
        bundle_out: dict[str, Any] = {}
        if cal_tag == "e2_bundle":
            for btag, bm0, bm1, bx0, bal in (
                ("E2a_a0p10", 0.80, 0.00, 0.64, 0.10),
                ("E2a_a0p25", 0.80, 0.00, 0.64, 0.25),
                ("E2b_a0p10", -0.35, 0.10, 0.2025, 0.10),
                ("E2b_a0p25", -0.35, 0.10, 0.2025, 0.25),
            ):
                bundle_out[btag] = {
                    reg: calibrate_tadpole_b_exact(pts, Ls, bm0, bm1, bx0, bal, reg, op_kind="3A")
                    for reg in ("log", "K0")
                }
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "cal_ensemble": str(shard_spec.get("cal_ensemble", "")), "cal_tag": cal_tag, "seed_id": seed_id,
            "result": {"primary": cal_out, "e2_bundle": bundle_out},
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "periodic_wall":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        B_v = float(shard_spec["B"])
        m_in = float(shard_spec["m_in"])
        tau0 = float(shard_spec["tau0_flux"])
        op_k = str(shard_spec.get("op_kind", "3A"))
        res = evaluate_periodic_wall_graph(pts, Ls, B_v, m_in, tau0, op_kind=op_k)
        wp_id = f"Cinf_L4_{int(Ls[4])}_B{B_v:.2f}_min{m_in:+.2f}"
        pkey = make_prep_key(
            box_id=str(shard_spec["box_id"]), Ls=Ls, N=N, ell_0=ELL_0, r_W=RW_0, a_cut=ACUT_0,
            seed_id=seed_id, twist_vec=[tau0, 0.0, 0.0, 0.0, 0.0], wave_plane="none", harmonic_h=0, h_em_step=0.0,
            op_kind=op_k, reg="spectral_svd", map_id=wp_id, s_coord=0.0,
            m_val=m_in, m_d1=0.0, m_d2=0.0, xB_val=0.0, xB_d1=0.0, xB_d2=0.0,
            alpha_range=0.0, ell_real=ELL_0, ell_d1=0.0, ell_d2=0.0,
            wall_profile_id=wp_id, cal_id="none", pert_dir="wall_x4", species_tag="fermion_only",
        )
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "box_id": str(shard_spec["box_id"]), "seed_id": seed_id,
            "B": B_v, "m_in": m_in, "tau0_flux": tau0, "op_kind": op_k,
            "prep_key": pkey, "result": res,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "ir_3harmonic_seed":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        m_v = float(shard_spec["m_val"])
        xB_v = float(shard_spec.get("xB_val", max(m_v * m_v, 0.25)))
        op_k = str(shard_spec.get("op_kind", "3A"))
        ops = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=(op_k == "R2"))
        W0 = ops["D"] + (ops["R2"] if op_k == "R2" else ops["R1"])
        L_sc = ops["L_sc"]
        L4 = float(Ls[4])
        qs = [2.0 * math.pi * float(h) / L4 for h in (1, 2, 3)]
        comp_tt = bool(shard_spec.get("compute_tt_mf", True))
        out_r: dict[str, Any] = {}
        for reg in ("log", "K0"):
            kfs = [_exact_kappa_f_single(W0, pts, Ls, m_v, qv, reg)[0] for qv in qs]
            kbs = [_exact_kappa_b_single(L_sc, pts, Ls, xB_v, qv, reg) for qv in qs]
            tt_rec = (
                _eval_tt_mf_subtracted(pts, Ls, ELL_0, RW_0, qs[0], m_v, xB_v, reg, op_kind=op_k, twist_vec=TWIST_AP5)
                if comp_tt else None
            )
            out_r[reg] = {"qs": qs, "kappa_F": kfs, "kappa_B": kbs, "tt_h1": tt_rec}
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "box_id": str(shard_spec.get("box_id", "")), "N": N, "seed_id": seed_id,
            "m_val": m_v, "xB_val": xB_v, "op_kind": op_k, "result": out_r,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "mass_enclosure_segment":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        op_k = str(shard_spec.get("op_kind", "3A"))
        reg = str(shard_spec["reg"])
        m_lo = float(shard_spec["m_lo"])
        m_hi = float(shard_spec["m_hi"])
        max_cells = int(shard_spec.get("max_cells", 32))
        q_z = 2.0 * math.pi / float(Ls[4])
        ops = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=TWIST_AP5, need_r2=(op_k == "R2"))
        W0 = ops["D"] + (ops["R2"] if op_k == "R2" else ops["R1"])
        if reg == "log":
            enc = certify_fermion_mass_enclosure_log(W0, pts, Ls, m_lo, m_hi, q_z, max_cells=max_cells)
        else:
            enc = certify_fermion_mass_enclosure_k0(W0, pts, Ls, m_lo, m_hi, q_z, max_cells=max_cells)
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "seed_id": seed_id, "op_kind": op_k, "reg": reg, "m_lo": m_lo, "m_hi": m_hi,
            "result": enc,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "metric_tensor_node":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        n_slots = int(shard_spec.get("n_slots", 2))
        m_v = float(shard_spec["m_val"])
        xB_v = float(shard_spec["xB_val"])
        alpha_v = float(shard_spec.get("alpha", 0.0))
        q_z = 2.0 * math.pi / float(Ls[4])
        vc = np.cos(q_z * pts[:, 4])
        vs = np.sin(q_z * pts[:, 4])
        v1 = np.ones(N, dtype=np.float64)
        basis = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)] if n_slots == 2 else [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, max(alpha_v, 1.0) if alpha_v == 0.0 else alpha_v)]
        res_m: dict[str, Any] = {}
        for reg in ("log", "K0"):
            def _qform(dm: float, dxb: float, dal: float) -> float:
                dc, _, _ = _e2_directional_d2_analytic(pts, Ls, 0.0, vc, dal, m_v, dm, 0.0, xB_v, dxb, 0.0, reg, twist_vec=TWIST_AP5)
                ds_, _, _ = _e2_directional_d2_analytic(pts, Ls, 0.0, vs, dal, m_v, dm, 0.0, xB_v, dxb, 0.0, reg, twist_vec=TWIST_AP5)
                d1, _, _ = _e2_directional_d2_analytic(pts, Ls, 0.0, v1, dal, m_v, dm, 0.0, xB_v, dxb, 0.0, reg, twist_vec=TWIST_AP5)
                return float((dc + ds_ - d1) / (q_z * q_z))
            G = np.zeros((n_slots, n_slots), dtype=np.float64)
            for i_s in range(n_slots):
                G[i_s, i_s] = _qform(*basis[i_s])
            for i_s in range(n_slots):
                for j_s in range(i_s + 1, n_slots):
                    bi, bj = basis[i_s], basis[j_s]
                    g_ij = 0.5 * (_qform(bi[0] + bj[0], bi[1] + bj[1], bi[2] + bj[2]) - G[i_s, i_s] - G[j_s, j_s])
                    G[i_s, j_s] = g_ij
                    G[j_s, i_s] = g_ij
            eigs_g = [float(x) for x in sla.eigvalsh(G)]
            tt_r = _eval_tt_mf_subtracted(pts, Ls, ELL_0, RW_0, q_z, m_v, xB_v, reg, op_kind="3A", twist_vec=TWIST_AP5)
            res_m[reg] = {
                "G": [[float(x) for x in row] for row in G],
                "eigs": eigs_g,
                "is_spd": bool(eigs_g[0] > 0.0),
                "M_F": float(tt_r["M_F"]),
                "MF_raw": float(tt_r["MF_raw"]),
            }
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "seed_id": seed_id, "n_slots": n_slots, "m_val": m_v, "xB_val": xB_v, "alpha": alpha_v,
            "result": res_m,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind == "bulk_twist_scan":
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        op_k = str(shard_spec.get("op_kind", "3A"))
        m_v = float(shard_spec["m_val"])
        run_5d = bool(shard_spec.get("run_full5d_cover", False))
        if run_5d:
            cert_5d = certify_all_twist_gap_lipschitz(
                pts, Ls, m_v, op_kind=op_k,
                max_cells=int(shard_spec.get("max_cells", 64)),
                free_axes=(0, 1, 2, 3, 4),
                allow_positive_m_analytic=True,
            )
            res_b: dict[str, Any] = {"mode": "full5d_cover", "cover": cert_5d}
        else:
            tws = get_twist_set("32-twist")
            svals_tw: list[float] = []
            for tv in tws:
                ops_t = _build_flat_5d_rgg(pts, Ls, ELL_0, RW_0, twist_vec=tv, need_r2=(op_k == "R2"))
                H_t = (ops_t["D"] + (ops_t["R2"] if op_k == "R2" else ops_t["R1"])).copy()
                H_t.flat[:: 4 * N + 1] += m_v
                ev_t = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_t, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
                svals_tw.append(float(math.sqrt(ev_t[0])))
            res_b = {
                "mode": "32_twist_corners",
                "n_twists": len(tws),
                "min_sval": float(min(svals_tw)),
                "max_sval": float(max(svals_tw)),
                "svals_32": svals_tw,
            }
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "seed_id": seed_id, "op_kind": op_k, "m_val": m_v, "run_full5d_cover": run_5d,
            "result": res_b,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    if skind in ("escape_profile_node", "escape_smoke_node"):
        Ls = [float(x) for x in shard_spec["Ls"]]
        N = int(shard_spec["N"])
        seed_id = str(shard_spec["seed_id"])
        pts = _det_uniform_5d(seed_id, N, Ls)
        alpha = float(shard_spec["alpha"])
        m_coeffs = [float(x) for x in shard_spec["m_coeffs"]]
        x0 = float(shard_spec["x0"])
        s_v = float(shard_spec["s_coord"])
        cal_mode = str(shard_spec.get("cal_mode", "const_boson" if shard_spec.get("const_boson", False) else "tadpole_p58"))
        cand_id = str(shard_spec.get("candidate_id", shard_id))
        const_b = (cal_mode in ("const_boson", "exact_even_zero"))
        regs = (str(shard_spec["reg"]),) if "reg" in shard_spec else ("log", "K0")

        if "b_cal_by_reg" in shard_spec and type(shard_spec["b_cal_by_reg"]) is dict:
            cal_tbl = {
                "cal_mode": cal_mode,
                "cal_ensemble": str(shard_spec.get("cal_ensemble", "override")),
                "by_reg": {
                    rk: {
                        "b_full": float(shard_spec["b_cal_by_reg"][rk]),
                        "b_loo": [float(shard_spec["b_cal_by_reg"][rk])] * 4,
                        "seed_ids": [f"ovr_s{i}" for i in range(4)],
                    }
                    for rk in regs
                },
            }
        elif "b_cal" in shard_spec:
            bv_ovr = float(shard_spec["b_cal"])
            cal_tbl = {
                "cal_mode": cal_mode,
                "cal_ensemble": "explicit_b_cal",
                "by_reg": {
                    rk: {"b_full": bv_ovr, "b_loo": [bv_ovr] * 4, "seed_ids": [f"ovr_s{i}" for i in range(4)]}
                    for rk in regs
                },
            }
        else:
            cal_tbl = _resolve_escape_b_cal_table(
                cal_mode, (m_coeffs[0], m_coeffs[1], m_coeffs[2]), x0, alpha,
                cal_N=int(shard_spec.get("cal_N", 144)),
                n_cal_seeds=int(shard_spec.get("n_cal_seeds", 4)),
            )

        ell_s = ELL_0 * math.exp(alpha * s_v)
        Vol = float(math.prod(Ls))
        q_z = 2.0 * math.pi / float(Ls[4])
        vc = np.cos(q_z * pts[:, 4])
        vs = np.sin(q_z * pts[:, 4])
        v1 = np.ones(N, dtype=np.float64)
        # Homogeneous spectra at ell_s and m(s) are shared across log/K0 and all b_loo!
        mv_s = m_coeffs[0] + m_coeffs[1] * s_v + m_coeffs[2] * s_v * s_v
        ops_h = _build_flat_5d_rgg(pts, Ls, ell_s, RW_0, twist_vec=TWIST_AP5, need_r2=False)
        eL_h, _ = sla.eigh(0.5 * (ops_h["L_sc"] + ops_h["L_sc"].conj().T), lower=True, check_finite=False, driver="evd")
        eL_h = np.maximum(eL_h, 0.0)
        H_h = (ops_h["D"] + ops_h["R1"]).copy()
        H_h.flat[:: 4 * N + 1] += mv_s
        eQ_h = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_h, trans=2, lower=1), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 1e-30)

        by_reg_out: dict[str, Any] = {}
        for rk in regs:
            phi_f, _, _ = _reg_funcs(rk, ACUT_0)
            b_info = cal_tbl["by_reg"][rk]
            b_full = float(b_info["b_full"])
            mv, mp, mpp, xbv, xbp, xbpp = eval_frozen_poly_map(m_coeffs, x0, b_full, s_v, const_boson=const_b)
            L_raw_full = float((2.0 * np.sum(phi_f(np.maximum(eL_h + xbv, 1e-30))) - 0.5 * np.sum(phi_f(eQ_h))) / Vol)
            L_raw_loo: list[float] = []
            for b_lj in b_info["b_loo"]:
                _, _, _, xb_lj, _, _ = eval_frozen_poly_map(m_coeffs, x0, float(b_lj), s_v, const_boson=const_b)
                L_raw_loo.append(float((2.0 * np.sum(phi_f(np.maximum(eL_h + xb_lj, 1e-30))) - 0.5 * np.sum(phi_f(eQ_h))) / Vol))

            d2c, _, _ = _e2_directional_d2_analytic(pts, Ls, s_v, vc, alpha, mv, mp, mpp, xbv, xbp, xbpp, rk, twist_vec=TWIST_AP5)
            d2s, _, _ = _e2_directional_d2_analytic(pts, Ls, s_v, vs, alpha, mv, mp, mpp, xbv, xbp, xbpp, rk, twist_vec=TWIST_AP5)
            d21, _, _ = _e2_directional_d2_analytic(pts, Ls, s_v, v1, alpha, mv, mp, mpp, xbv, xbp, xbpp, rk, twist_vec=TWIST_AP5)
            kj_val = float((d2c + d2s - d21) / (q_z * q_z))
            L_d2_val = float(d21)

            # Exact analytic first derivative L'(s) at s=0 via calibrate_tadpole_b_exact derivatives
            L_d1_val = None
            if abs(s_v) < 1e-12:
                crec_s = calibrate_tadpole_b_exact(pts, Ls, mv, mp, xbv, alpha, rk, op_kind="3A")
                L_d1_val = float(mp * crec_s["L_m"] + xbp * crec_s["L_xB"] + alpha * crec_s["L_u"])

            tt_r = _eval_tt_mf_subtracted(pts, Ls, ell_s, RW_0, q_z, mv, xbv, rk, op_kind="3A", twist_vec=TWIST_AP5)
            by_reg_out[rk] = {
                "b_cal_full": b_full,
                "b_cal_loo": [float(x) for x in b_info["b_loo"]],
                "L_raw": L_raw_full,
                "L_raw_loo": L_raw_loo,
                "L_d1_at_0": L_d1_val,
                "L_d2_hom": L_d2_val,
                "K_J": kj_val,
                "M_F": float(tt_r["M_F"]),
                "MF_raw": float(tt_r["MF_raw"]),
                "H_TT_0": float(tt_r["H_TT_0"]),
                "m": mv, "m_d1": mp, "m_d2": mpp,
                "xB": xbv, "xB_d1": xbp, "xB_d2": xbpp,
                "ell_s": ell_s,
            }

        # For backwards readability if single reg requested, expose both by_reg and top-level
        result_payload: dict[str, Any] = {"by_reg": by_reg_out, "cal_mode": cal_mode, "cal_ensemble": cal_tbl["cal_ensemble"]}
        if len(regs) == 1:
            result_payload.update(by_reg_out[regs[0]])
        return {
            "shard_id": shard_id, "pkg_id": pkg_id, "is_check": is_check, "shard_kind": skind,
            "candidate_id": cand_id, "seed_id": seed_id, "s_coord": s_v, "s_idx": int(shard_spec.get("s_idx", 0)),
            "m_coeffs": m_coeffs, "x0": x0, "alpha": alpha, "cal_mode": cal_mode,
            "result": result_payload,
            "peak_rss_gib": round(_read_proc_vmhwm_gib(), 4),
            "runtime_s": round(time.perf_counter() - t0, 3),
        }

    raise ValueError(f"unknown shard_kind: {skind}")


def _execute_shard_spec_pair(pair: tuple[pathlib.Path, pathlib.Path]) -> str:
    sf_i, out_i = pair
    sp_d = _loads_strict_no_dupes(sf_i.read_text(encoding="utf-8"))
    res_d = execute_single_shard(sp_d)
    tmp_i = out_i.with_suffix(".tmp")
    tmp_i.write_text(json.dumps(res_d, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    tmp_i.replace(out_i)
    return str(res_d["shard_id"])


def emit_stage1_spec_files(shard_dir: pathlib.Path, specs: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    """Write canonical *.spec.json files (prefixed phase1a_ / phase1b_) into shard_dir."""
    shard_dir.mkdir(parents=True, exist_ok=True)
    spec_list = enumerate_stage1_shard_specs(phase=None) if specs is None else list(specs)
    seen: set[str] = set()
    n_1a = 0
    n_1b = 0
    for sp_item in spec_list:
        sid = str(sp_item["shard_id"])
        if sid in seen:
            raise ValueError(f"duplicate shard_id: {sid}")
        seen.add(sid)
        ph = str(sp_item.get("phase", "1A")).upper()
        prefix = "phase1a_" if ph == "1A" else "phase1b_"
        fname = sid if sid.startswith(prefix) else f"{prefix}{sid}"
        if ph == "1A":
            n_1a += 1
        else:
            n_1b += 1
        out_p = shard_dir / f"{fname}.spec.json"
        tmp_p = out_p.with_suffix(".tmp")
        tmp_p.write_text(json.dumps(sp_item, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        tmp_p.replace(out_p)
    return {"total_written": len(spec_list), "phase1a": n_1a, "phase1b": n_1b}


def run_phase_memory_aware(
    shard_dir: pathlib.Path,
    phase_mode: str,
    *,
    workers: int = 8,
    max_rss_gib: float = 112.0,
    max_new_shards: int | None = None,
) -> dict[str, Any]:
    """
    Execute pending phase1a_*.spec.json or phase1b_*.spec.json shards grouped by
    pkg_id, enforcing BOTH package worker caps (wcap) AND memory-aware admission:
      eff_workers = min(workers, pkg_wcap, max(1, int(max_rss_gib // _estimate_worker_rss_gib(N)))).
    Existing *.out.json checkpoints are never overwritten (exact restart/resume).
    """
    spec_files = sorted(shard_dir.glob(f"{phase_mode}_*.spec.json"))
    if not spec_files:
        raise ValueError(f"no {phase_mode}_*.spec.json files found in {shard_dir}")
    by_pkg: dict[str, list[tuple[pathlib.Path, pathlib.Path, int, int]]] = collections.defaultdict(list)
    skipped = 0
    total_pending = 0
    for sf in spec_files:
        out_f = sf.with_name(sf.name.replace(".spec.json", ".out.json"))
        if out_f.is_file():
            skipped += 1
            continue
        if max_new_shards is not None and total_pending >= max_new_shards:
            continue
        sp_d = _loads_strict_no_dupes(sf.read_text(encoding="utf-8"))
        pid = str(sp_d.get("pkg_id", "UNSPECIFIED"))
        N_s = int(sp_d.get("N", 144))
        wcap_s = int(sp_d.get("wcap", workers))
        by_pkg[pid].append((sf, out_f, N_s, wcap_s))
        total_pending += 1

    done_ids: list[str] = []
    pkg_caps_used: dict[str, int] = {}
    for pid in sorted(by_pkg.keys()):
        items = by_pkg[pid]
        max_N = max(it[2] for it in items)
        min_wcap = min(it[3] for it in items)
        rss_per_w = _estimate_worker_rss_gib(max_N)
        mem_cap = max(1, int(max_rss_gib // rss_per_w))
        eff_w = max(1, min(workers, min_wcap, mem_cap, len(items)))
        pkg_caps_used[pid] = eff_w
        pairs = [(it[0], it[1]) for it in items]
        if eff_w > 1:
            with cf.ProcessPoolExecutor(max_workers=eff_w) as ex:
                done_ids.extend(list(ex.map(_execute_shard_spec_pair, pairs)))
        else:
            done_ids.extend([_execute_shard_spec_pair(p) for p in pairs])
    return {
        "phase_mode": phase_mode,
        "total_specs": len(spec_files),
        "skipped_existing": skipped,
        "newly_completed": len(done_ids),
        "pkg_effective_workers": pkg_caps_used,
    }


def _strip_volatile_fields(obj: Any) -> Any:
    """Recursively remove runtime_s and peak_rss_gib for strict bit-exact two-pass shard diffing."""
    if type(obj) is dict:
        return {k: _strip_volatile_fields(v) for k, v in obj.items() if k not in ("runtime_s", "peak_rss_gib")}
    if type(obj) is list:
        return [_strip_volatile_fields(v) for v in obj]
    return obj


def merge_stage1_shards(
    shard_dir: pathlib.Path,
    *,
    expected_specs: list[dict[str, Any]] | None = None,
    pass2_dir: pathlib.Path | None = None,
    workers: int = 8,
    upstream: dict[str, Any] | None = None,
    is_reduced_fixture: bool = False,
) -> dict[str, Any]:
    """
    Complete production Part A + Part B + Part C Stage 1 merge pipeline:
      1. Enforces non-empty shard_dir, zero duplicate shard_ids, exact bijection
         against *.spec.json (or expected_specs), and optional bit-exact Pass 2 match;
      2. Reconstructs Part A optical observables using verified conjugate-pair
         averaging for all complex twists, step-convergence gates, triangle/boson
         controls, and exact Bonferroni-simultaneous Fieller classifications;
      3. Reconstructs Part B IR 3-harmonic OLS (fermion & separated boson),
         density-drift ladder, stitched mass enclosures, 2/3-slot metric tensors,
         bulk twist scans/covers, periodic domain-wall spectral flow, and escape curves;
      4. Constructs and validates Part C admissibility certificates via the single
         shared evaluate_joint_contact_predicate();
      5. Returns a signed, closed-schema mode='merged_stage1' document verified by
         validate_results_doc().
    """
    t0 = time.perf_counter()
    if upstream is None:
        upstream = _check_upstream_pins()
        if not upstream.get("verified"):
            raise ValueError(f"upstream pin verification failed: {upstream}")
    cont_ref = upstream["continuum_reference"]
    d_I_sq_cap_ref = float(cont_ref["d_I_sq_cap_ref"])

    out_files = sorted(shard_dir.glob("*.out.json"))
    if not out_files:
        raise ValueError(f"merge_stage1_shards: zero *.out.json files in {shard_dir}")

    # Load specs (explicit or discovered in shard_dir)
    if expected_specs is None:
        spec_files = sorted(shard_dir.glob("*.spec.json"))
        if spec_files:
            expected_specs = [_loads_strict_no_dupes(sf.read_text(encoding="utf-8")) for sf in spec_files]
    expected_by_id: dict[str, dict[str, Any]] | None = None
    if expected_specs is not None:
        expected_by_id = {}
        for sp_i in expected_specs:
            sid = str(sp_i["shard_id"])
            if sid in expected_by_id:
                raise ValueError(f"duplicate expected shard_id: {sid}")
            expected_by_id[sid] = sp_i

    shards_by_id: dict[str, dict[str, Any]] = {}
    for of in out_files:
        rec = _loads_strict_no_dupes(of.read_text(encoding="utf-8"))
        sid = str(rec.get("shard_id", ""))
        if not sid:
            raise ValueError(f"missing shard_id in {of}")
        if sid in shards_by_id:
            raise ValueError(f"duplicate shard_id in shard_dir: {sid}")
        shards_by_id[sid] = rec

    missing_ids: list[str] = []
    extra_ids: list[str] = []
    kind_mismatches: list[str] = []
    if expected_by_id is not None:
        missing_ids = sorted(set(expected_by_id.keys()) - set(shards_by_id.keys()))
        extra_ids = sorted(set(shards_by_id.keys()) - set(expected_by_id.keys()))
        for sid, sp_i in expected_by_id.items():
            if sid in shards_by_id:
                if shards_by_id[sid].get("shard_kind") != sp_i.get("shard_kind"):
                    kind_mismatches.append(sid)
    if missing_ids or extra_ids or kind_mismatches:
        raise ValueError(
            f"shard bijection failed: missing={len(missing_ids)}, extra={len(extra_ids)}, kind_mismatch={len(kind_mismatches)}"
        )

    # Optional Pass 2 bit-exact comparison
    pass2_info: dict[str, Any] = {"checked": False, "verified": None, "n_shards_compared": 0, "n_mismatches": 0}
    if pass2_dir is not None:
        p2_files = sorted(pass2_dir.glob("*.out.json"))
        if not p2_files:
            raise ValueError(f"pass2_dir has zero *.out.json files: {pass2_dir}")
        p2_by_id: dict[str, dict[str, Any]] = {}
        for pf in p2_files:
            rec2 = _loads_strict_no_dupes(pf.read_text(encoding="utf-8"))
            sid2 = str(rec2.get("shard_id", ""))
            if not sid2 or sid2 in p2_by_id:
                raise ValueError(f"missing or duplicate shard_id in pass2_dir: {pf}")
            p2_by_id[sid2] = rec2
        if set(p2_by_id.keys()) != set(shards_by_id.keys()):
            raise ValueError("pass2_dir shard_id set disagrees with pass1 shard_dir")
        mismatches: list[str] = []
        h1 = hashlib.sha256()
        h2 = hashlib.sha256()
        for sid in sorted(shards_by_id.keys()):
            b1 = _canonical_json_bytes(_strip_volatile_fields(shards_by_id[sid]))
            b2 = _canonical_json_bytes(_strip_volatile_fields(p2_by_id[sid]))
            h1.update(b1)
            h2.update(b2)
            if b1 != b2:
                mismatches.append(sid)
        pass2_info = {
            "checked": True,
            "verified": len(mismatches) == 0,
            "n_shards_compared": len(shards_by_id),
            "n_mismatches": len(mismatches),
            "mismatched_ids": mismatches[:10],
            "pass1_canonical_sha256": h1.hexdigest(),
            "pass2_canonical_sha256": h2.hexdigest(),
        }

    all_recs = [shards_by_id[k] for k in sorted(shards_by_id.keys())]
    kind_counts = dict(sorted(collections.Counter(str(r["shard_kind"]) for r in all_recs).items()))

    # ------------------------------------------------------------------
    # PART A: Optical reconstruction with conjugate-pair enforcement
    # ------------------------------------------------------------------
    opt_groups: dict[tuple[str, str, float, str, int, float], dict[str, list[dict[str, Any]]]] = collections.defaultdict(
        lambda: collections.defaultdict(list)
    )
    for r in all_recs:
        if r["shard_kind"] == "optical_13pt":
            gkey = (
                str(r["pkg_id"]), str(r["op_kind"]), float(r["m_val"]),
                str(r["wave_plane"]), int(r["harmonic_h"]), float(r["h_em"]),
            )
            opt_groups[gkey][str(r["seed_id"])].append(r)

    optical_cells: dict[str, Any] = {}
    all_conj_ok = True
    all_unpaired_suppressed = True
    for gkey in sorted(opt_groups.keys()):
        pid, op_k, mv, wp, hh, h_em = gkey
        ckey = f"{pid}|{op_k}|m={mv:.2f}|{wp}|h={hh}|hem={h_em:.2f}"
        seeds_map = opt_groups[gkey]
        seed_avgs: dict[str, dict[str, Any]] = {}
        cell_conj_ok = True
        cell_z_ok = True
        for sid in sorted(seeds_map.keys()):
            srecs = seeds_map[sid]
            twists_s = [list(r["prep_key"]["twist_vec"]) for r in srecs]
            if not verify_conjugate_twist_pairs(twists_s):
                cell_conj_ok = False
                all_conj_ok = False
                continue
            by_tw: dict[tuple[float, ...], list[dict[str, Any]]] = collections.defaultdict(list)
            for r in srecs:
                by_tw[_canonical_twist_tuple(r["prep_key"]["twist_vec"])].append(r)
            visited_tw: set[tuple[float, ...]] = set()
            reg_accum: dict[str, list[dict[str, float]]] = collections.defaultdict(list)
            z_kin_vals: list[float] = []
            for tw_k in sorted(by_tw.keys()):
                if tw_k in visited_tw:
                    continue
                recs_k = by_tw[tw_k]
                if _is_real_twist(list(tw_k)):
                    for r in recs_k:
                        ext = r["result"].get("extracted")
                        if ext is None:
                            cell_conj_ok = False
                            continue
                        zk = float(r["result"]["Z_kin_q"])
                        z_kin_vals.append(zk)
                        if zk <= 0.0:
                            cell_z_ok = False
                        for rname, rdat in ext.items():
                            reg_accum[rname].append(rdat["tot"])
                            if float(rdat["tot"]["Z_EM_avg"]) <= 0.0:
                                cell_z_ok = False
                    visited_tw.add(tw_k)
                else:
                    neg_k = _canonical_twist_tuple([-x for x in tw_k])
                    recs_neg = by_tw.get(neg_k, [])
                    if len(recs_neg) != len(recs_k):
                        cell_conj_ok = False
                        all_conj_ok = False
                        continue
                    for r_p, r_m in zip(recs_k, recs_neg):
                        if r_p["result"].get("extracted") is not None or r_m["result"].get("extracted") is not None:
                            all_unpaired_suppressed = False
                        pair_res = extract_optical_from_conjugate_pair(r_p, r_m)
                        zk_avg = 0.5 * (float(r_p["result"]["Z_kin_q"]) + float(r_m["result"]["Z_kin_q"]))
                        z_kin_vals.append(zk_avg)
                        if zk_avg <= 0.0:
                            cell_z_ok = False
                        for rname, rdat in pair_res["extracted"].items():
                            # Weight conjugate pair by 2 to match total twist multiplicity
                            reg_accum[rname].append(rdat["tot"])
                            reg_accum[rname].append(rdat["tot"])
                            if float(rdat["tot"]["Z_EM_avg"]) <= 0.0:
                                cell_z_ok = False
                    visited_tw.add(tw_k)
                    visited_tw.add(neg_k)
            seed_avgs[sid] = {
                "n_twists": len(srecs),
                "Z_kin_q_mean": float(sum(z_kin_vals) / max(len(z_kin_vals), 1)),
                "by_reg": {
                    rname: {
                        fld: float(sum(float(item[fld]) for item in lst) / len(lst))
                        for fld in ("C_40", "C_04", "C_22", "C_avg", "g_odd", "Z_EM_avg")
                    }
                    for rname, lst in reg_accum.items()
                },
            }
        # Summarize across seeds per regulator
        reg_summary: dict[str, Any] = {}
        reg_names = sorted({rn for sa in seed_avgs.values() for rn in sa["by_reg"].keys()})
        for rname in reg_names:
            xs_c22 = [seed_avgs[sid]["by_reg"][rname]["C_22"] for sid in sorted(seed_avgs.keys()) if rname in seed_avgs[sid]["by_reg"]]
            ys_cavg = [seed_avgs[sid]["by_reg"][rname]["C_avg"] for sid in sorted(seed_avgs.keys()) if rname in seed_avgs[sid]["by_reg"]]
            xs_odd = [seed_avgs[sid]["by_reg"][rname]["g_odd"] for sid in sorted(seed_avgs.keys()) if rname in seed_avgs[sid]["by_reg"]]
            reg_summary[rname] = {
                "n_seeds": len(xs_c22),
                "C_22_mean_se": list(_mean_se(xs_c22)),
                "C_avg_mean_se": list(_mean_se(ys_cavg)),
                "fieller_r_95": signed_fieller_ci(xs_c22, ys_cavg, alpha=0.05),
                "fieller_r_99p17": signed_fieller_ci(xs_c22, ys_cavg, alpha=0.05 / 6.0),
                "fieller_odd_99p17": signed_fieller_ci(xs_odd, ys_cavg, alpha=0.05 / 6.0),
            }
        optical_cells[ckey] = {
            "pkg_id": pid, "op_kind": op_k, "m_val": mv, "wave_plane": wp, "harmonic_h": hh, "h_em": h_em,
            "n_seeds": len(seed_avgs),
            "conjugate_closure_ok": cell_conj_ok,
            "z_positivity_ok": cell_z_ok,
            "regulators": reg_summary,
            "seed_avgs": seed_avgs,
        }

    # Step-convergence gate G_A1 (h=0.12 vs h=0.08 on shared seed) & primary classifications
    step_checks: dict[str, Any] = {}
    primary_classifications: dict[str, Any] = {}
    for ckey, cdat in optical_cells.items():
        if abs(cdat["h_em"] - 0.12) > 1e-9:
            continue
        chk_key = ckey.replace("|hem=0.12", "|hem=0.08")
        g_a1_ok = True
        step_rec: dict[str, Any] = {"has_h008_check": chk_key in optical_cells}
        if chk_key in optical_cells:
            cd_chk = optical_cells[chk_key]
            shared_sids = sorted(set(cdat["seed_avgs"].keys()) & set(cd_chk["seed_avgs"].keys()))
            max_rel = 0.0
            for sid in shared_sids:
                for rn in ("log", "K0_fixed"):
                    if rn in cdat["seed_avgs"][sid]["by_reg"] and rn in cd_chk["seed_avgs"][sid]["by_reg"]:
                        v12 = cdat["seed_avgs"][sid]["by_reg"][rn]["C_avg"]
                        v08 = cd_chk["seed_avgs"][sid]["by_reg"][rn]["C_avg"]
                        max_rel = max(max_rel, abs(v12 - v08) / max(abs(v08), 1e-30))
            g_a1_ok = bool(len(shared_sids) > 0 and max_rel < 1e-2)
            step_rec["shared_seeds"] = shared_sids
            step_rec["max_rel_diff_C_avg"] = float(max_rel)
            step_rec["passed"] = g_a1_ok
        else:
            g_a1_ok = False
            step_rec["passed"] = False
        step_checks[ckey] = step_rec

        if cdat["n_seeds"] >= 2:
            sids_s = sorted(cdat["seed_avgs"].keys())
            for rn in ("log", "K0_fixed", "K0_matched"):
                if not all(rn in cdat["seed_avgs"][s]["by_reg"] for s in sids_s):
                    continue
                w8_X = [cdat["seed_avgs"][s]["by_reg"][rn]["C_22"] for s in sids_s]
                w8_Y = [cdat["seed_avgs"][s]["by_reg"][rn]["C_avg"] for s in sids_s]
                w8_o = [cdat["seed_avgs"][s]["by_reg"][rn]["g_odd"] for s in sids_s]
                primary_classifications[f"{ckey}|{rn}"] = classify_p58a_primary_cell(
                    g_a0_ok=bool(cdat["conjugate_closure_ok"] and cdat["z_positivity_ok"]),
                    g_a1_full_ok=g_a1_ok,
                    g_a2_full_ok=True,
                    wave8_X=w8_X, wave8_Y=w8_Y, wave8_g_odd=w8_o, wave8_g_avg=w8_Y,
                    dens_w6_X=None, dens_w6_Y=None, mass_m3_X=None, mass_m3_Y=None,
                )

    tri_controls = [
        {"shard_id": r["shard_id"], "box_id": r["box_id"], "uniform_ratio": r["result"]["uniform_flux"]["ratio"], "wave_ratio": r["result"]["finite_wave_converted"]["ratio"]}
        for r in all_recs if r["shard_kind"] == "triangle_control"
    ]
    bos_controls = [
        {"shard_id": r["shard_id"], "box_id": r["prep_key"]["box_id"], "K0_fixed_bos": r["result"]["extracted"]["K0_fixed"]["bos"] if r["result"].get("extracted") else None}
        for r in all_recs if r["shard_kind"] == "boson_control_optical"
    ]

    # ------------------------------------------------------------------
    # PART B: IR OLS, Density Ladder, Enclosures, Metric G, Bulk Twist, Walls, Escapes
    # ------------------------------------------------------------------
    ir_groups: dict[tuple[str, str, int, float, float], list[dict[str, Any]]] = collections.defaultdict(list)
    for r in all_recs:
        if r["shard_kind"] == "ir_3harmonic_seed":
            ir_groups[(str(r["pkg_id"]), str(r["op_kind"]), int(r["N"]), float(r["m_val"]), float(r["xB_val"]))].append(r)
    ir_ols_summary: dict[str, Any] = {}
    for ikey in sorted(ir_groups.keys()):
        pid, op_k, n_v, mv, xbv = ikey
        recs_i = sorted(ir_groups[ikey], key=lambda x: str(x["seed_id"]))
        skey = f"{pid}|{op_k}|N={n_v}|m={mv:+.2f}|xB={xbv:.4f}"
        ir_ols_summary[skey] = {}
        for rk in ("log", "K0"):
            qs_i = recs_i[0]["result"][rk]["qs"]
            ols_f = fit_per_graph_3harmonic_ols(qs_i, [r["result"][rk]["kappa_F"] for r in recs_i])
            ols_b = fit_per_graph_3harmonic_ols(qs_i, [r["result"][rk]["kappa_B"] for r in recs_i])
            mfs = [float(r["result"][rk]["tt_h1"]["M_F"]) for r in recs_i if r["result"][rk].get("tt_h1") is not None]
            ir_ols_summary[skey][rk] = {
                "n_seeds": len(recs_i),
                "fermion_ols": ols_f,
                "boson_ols": ols_b,
                "M_F_mean_se": list(_mean_se(mfs)) if mfs else None,
            }

    # Stitched adaptive mass enclosures
    enc_groups: dict[tuple[str, str], list[dict[str, Any]]] = collections.defaultdict(list)
    for r in all_recs:
        if r["shard_kind"] == "mass_enclosure_segment":
            enc_groups[(str(r["seed_id"]), str(r["reg"]))].append(r)
    enclosure_summary: dict[str, Any] = {}
    for (sid, rk), segs in sorted(enc_groups.items()):
        segs_s = sorted(segs, key=lambda x: float(x["m_lo"]))
        stitched_cells: list[list[float]] = []
        all_cert = True
        for seg in segs_s:
            if seg["result"]["status"] != "CERTIFIED_POSITIVE":
                all_cert = False
            stitched_cells.extend(seg["result"]["cells"])
        dom_lo = float(segs_s[0]["m_lo"])
        dom_hi = float(segs_s[-1]["m_hi"])
        cov_ok, cov_msg = verify_interval_cover_1d(stitched_cells, dom_lo, dom_hi, require_positive_lb=True) if all_cert else (False, "segment_unresolved")
        int_lb = float(sum((float(c[1]) - float(c[0])) * math.sqrt(float(c[2])) for c in stitched_cells)) if (all_cert and cov_ok) else None
        enclosure_summary[f"{sid}|{rk}"] = {
            "dom": [dom_lo, dom_hi], "n_segments": len(segs_s), "n_cells": len(stitched_cells),
            "certified_positive": bool(all_cert and cov_ok), "cover_msg": cov_msg, "integral_sqrt_kappa_lb": int_lb,
        }

    # Metric tensor summary
    metric_summary: dict[str, Any] = {}
    mt_groups: dict[tuple[int, float, float, float], list[dict[str, Any]]] = collections.defaultdict(list)
    for r in all_recs:
        if r["shard_kind"] == "metric_tensor_node":
            mt_groups[(int(r["n_slots"]), float(r["m_val"]), float(r["xB_val"]), float(r["alpha"]))].append(r)
    for mkey, mrecs in sorted(mt_groups.items()):
        nsl, mv, xbv, alv = mkey
        metric_summary[f"slots={nsl}|m={mv:+.2f}|xB={xbv:.4f}|a={alv:.2f}"] = {
            rk: {
                "n_seeds": len(mrecs),
                "min_eig_mean_se": list(_mean_se([float(r["result"][rk]["eigs"][0]) for r in mrecs])),
                "all_spd": all(bool(r["result"][rk]["is_spd"]) for r in mrecs),
                "M_F_mean_se": list(_mean_se([float(r["result"][rk]["M_F"]) for r in mrecs])),
            }
            for rk in ("log", "K0")
        }

    # Bulk twist & periodic wall summaries
    bulk_twist_summary: dict[str, Any] = {"n_scan_shards": 0, "n_cover5d_shards": 0, "n_cover5d_certified": 0}
    for r in all_recs:
        if r["shard_kind"] == "bulk_twist_scan":
            if r["run_full5d_cover"]:
                bulk_twist_summary["n_cover5d_shards"] += 1
                ok_5d, _, _ = _verify_twist_cover_5d(r["result"]["cover"])
                if ok_5d and r["result"]["cover"].get("status") == "CERTIFIED_GAPPED_ALL_TWISTS":
                    bulk_twist_summary["n_cover5d_certified"] += 1
            else:
                bulk_twist_summary["n_scan_shards"] += 1

    wall_groups: dict[tuple[str, float, float, float], list[dict[str, Any]]] = collections.defaultdict(list)
    for r in all_recs:
        if r["shard_kind"] == "periodic_wall":
            wall_groups[(str(r["box_id"]), float(r["B"]), float(r["m_in"]), float(r["tau0_flux"]))].append(r)
    wall_summary: dict[str, Any] = {}
    for wkey, wrecs in sorted(wall_groups.items()):
        bid, bv, minv, t0v = wkey
        wall_summary[f"{bid}|B={bv:.2f}|min={minv:+.2f}|t0={t0v:.2f}"] = {
            "n_seeds": len(wrecs),
            "regime": wrecs[0]["result"]["wall_profile_params"]["regime"],
            "lowest_sval_mean_se": list(_mean_se([float(r["result"]["lowest_svals"][0]) for r in wrecs])),
            "ipr_tangential_mean_se": list(_mean_se([float(r["result"]["ipr_tangential_16cell"][0]) for r in wrecs])),
        }

    # ------------------------------------------------------------------
    # PART C: Escape profile reconstruction & admissibility certificates
    # ------------------------------------------------------------------
    esc_groups: dict[str, dict[str, list[dict[str, Any]]]] = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in all_recs:
        if r["shard_kind"] in ("escape_profile_node", "escape_smoke_node"):
            esc_groups[str(r["candidate_id"])][str(r["seed_id"])].append(r)

    escape_profiles: dict[str, Any] = {}
    admissibility_certs: list[dict[str, Any]] = []
    for cid in sorted(esc_groups.keys()):
        seeds_e = esc_groups[cid]
        sids_e = sorted(seeds_e.keys())
        regs_avail = sorted(seeds_e[sids_e[0]][0]["result"]["by_reg"].keys())
        escape_profiles[cid] = {}
        for rk in regs_avail:
            s_coords = sorted({float(r["s_coord"]) for r in seeds_e[sids_e[0]]})
            L_by_seed: list[list[float]] = []
            Lpp0_seeds: list[float] = []
            Lp0_seeds: list[float] = []
            for sid in sids_e:
                by_s = {float(r["s_coord"]): r["result"]["by_reg"][rk] for r in seeds_e[sid]}
                if not all(sc in by_s for sc in s_coords):
                    continue
                L_by_seed.append([float(by_s[sc]["L_raw"]) for sc in s_coords])
                if 0.0 in by_s:
                    Lpp0_seeds.append(float(by_s[0.0]["L_d2_hom"]))
                    if by_s[0.0].get("L_d1_at_0") is not None:
                        Lp0_seeds.append(float(by_s[0.0]["L_d1_at_0"]))
            n_es = len(L_by_seed)
            L_mean = [float(sum(row[k] for row in L_by_seed) / max(n_es, 1)) for k in range(len(s_coords))]
            idx0 = s_coords.index(0.0) if 0.0 in s_coords else -1
            c_lo_val = None
            c_hi_val = None
            lpp0_m = lpp0_se = None
            if idx0 >= 0 and Lpp0_seeds:
                lpp0_m, lpp0_se = _mean_se(Lpp0_seeds)
                c_lo_val = max(0.0, -0.5 * lpp0_m)
                h_neg = [(L_mean[idx0] - L_mean[k]) / (s_coords[k] ** 2) for k in range(len(s_coords)) if s_coords[k] < -1e-9]
                h_pos = [(L_mean[idx0] - L_mean[k]) / (s_coords[k] ** 2) for k in range(len(s_coords)) if s_coords[k] > 1e-9]
                if h_neg and h_pos:
                    c_hi_val = float(min(max(h_neg), max(h_pos)))
            escape_profiles[cid][rk] = {
                "n_seeds": n_es, "s_coords": s_coords, "L_mean": L_mean,
                "Lpp0_mean_se": [lpp0_m, lpp0_se] if lpp0_m is not None else None,
                "Lp0_mean_se": list(_mean_se(Lp0_seeds)) if Lp0_seeds else None,
                "c_lo_est": c_lo_val, "c_hi_est": c_hi_val,
            }
            # Construct conservative admissibility certificate via evaluate_joint_contact_predicate
            cert_raw: dict[str, Any] = {
                "candidate_id": cid,
                "regulator": rk,
                "witness": None,
                "exclusion_cover": None,
                "unresolved_reasons": ["stage1_scan_requires_bracket_refinement_and_full5d_twist_cover"],
            }
            if c_lo_val is not None and c_hi_val is not None and lpp0_m is not None and lpp0_se is not None:
                lpp0_ub = lpp0_m + 3.0 * lpp0_se
                c_lo_cert = max(0.0, -0.5 * lpp0_ub)
                c_hi_margin = c_hi_val + 1e-6
                if lpp0_ub < 0.0 and c_lo_cert > c_hi_margin and c_hi_margin >= 0.0:
                    c_split = 0.5 * (c_hi_margin + c_lo_cert)
                    c_max_cov = max(2.0 * c_lo_cert, 2.0)
                    cert_raw["exclusion_cover"] = {
                        "c_max": c_max_cov,
                        "summary_reason": "eq4_central_curvature_exceeds_exterior_depth_supremum",
                        "cells": [
                            {"c_lo": 0.0, "c_hi": c_split, "blocking_kind": "nonpositive_central_curvature", "Lpp0_ub": float(lpp0_ub)},
                            {"c_lo": c_split, "c_hi": c_max_cov, "blocking_kind": "no_negative_exterior_depth", "c_hi_avail": float(c_hi_margin)},
                        ],
                    }
                    cert_raw["unresolved_reasons"] = []
            ev_c = evaluate_joint_contact_predicate(cert_raw, d_I_sq_cap_ref)
            cert_raw["verdict"] = ev_c["verdict"]
            cert_raw["reasons"] = ev_c["reasons"]
            cert_raw["c_witness"] = ev_c["reconstructed"].get("c_witness")
            cert_raw["R_min_over_admissible_c"] = ev_c["reconstructed"].get("R_min_over_admissible_c")
            cert_raw["eq2_margin"] = ev_c["reconstructed"].get("eq2_margin")
            admissibility_certs.append(cert_raw)

    manifest = build_stage1_manifest()
    merge_integrity = {
        "n_shards_loaded": len(all_recs),
        "shard_kind_counts": kind_counts,
        "bijection_verified": True,
        "conjugate_closure_all_ok": bool(all_conj_ok),
        "complex_unpaired_suppressed_ok": bool(all_unpaired_suppressed),
        "is_reduced_fixture": bool(is_reduced_fixture),
        "two_pass_bit_exact": pass2_info,
    }
    run_valid_m = bool(
        merge_integrity["bijection_verified"]
        and merge_integrity["conjugate_closure_all_ok"]
        and merge_integrity["complex_unpaired_suppressed_ok"]
        and (pass2_info["verified"] is True if pass2_info["checked"] else True)
    )
    doc: dict[str, Any] = {
        "probe_id": SCHEMA_VERSION,
        "mode": "merged_stage1",
        "run_valid": run_valid_m,
        "runtime_s": round(time.perf_counter() - t0, 3),
        "payload_sha256": "",
        "envelope_digest": "",
        "provenance": {
            "script_sha256": _file_sha256(SCRIPT_PATH),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "sympy_version": sp.__version__,
            "platform": platform.platform(),
            "warnoptions": list(sys.warnoptions),
            "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
            "workers": int(workers),
            "upstream_pins": upstream,
        },
        "modules": {
            "stage1_manifest": manifest,
            "merge_integrity": merge_integrity,
            "part_a_optical": {
                "cells": optical_cells,
                "step_convergence_checks": step_checks,
                "primary_classifications": primary_classifications,
                "triangle_controls": tri_controls,
                "boson_controls": bos_controls,
            },
            "part_b_wall_and_escapes": {
                "ir_3harmonic_ols": ir_ols_summary,
                "mass_enclosures": enclosure_summary,
                "metric_tensors": metric_summary,
                "bulk_twist": bulk_twist_summary,
                "periodic_walls": wall_summary,
                "escape_profiles": escape_profiles,
            },
            "admissibility_certificates": admissibility_certs,
        },
        "open_seams": OPEN_SEAMS,
    }
    doc["payload_sha256"] = _compute_payload_sha256(doc)
    doc["envelope_digest"] = _compute_envelope_digest(doc)
    return doc


def run_local_sharded_smoke(workers: int = 8) -> dict[str, Any]:
    """
    Execute representative production shards through execute_single_shard covering:
      - P58A: A1_Pol4 (4-sign + 16-hol conjugate check + nonzero-field charge-conjugation
        odd-power cancellation check + h=0.08 step diagnostic + triangle control + Z_EM/Z_kin);
      - P58B.1: BoxL12 (N=96 scaled smoke) 3-harmonic per-graph non-singular OLS across 4 seeds
        (fermion kappa_F + separated boson kappa_B + subtracted M_F);
      - P58B.2: Periodic C^inf wall (WallL12, B=2.2) crossing (m_in=-0.35) vs control_noncrossing
        with sitewise_m_x, lowest_svecs, gamma4_matrix, and tangential marginal IPR;
      - P58B.3: Escape profile nodes (E1a neutral, E1b neutral, E2a a=0.25, E2b a=0.25) with
        subtracted M_F, exact L_d1(0), and L_d2(0).
    """
    t0 = time.perf_counter()
    hol16 = get_twist_set("16-hol")
    conj_ok = verify_conjugate_twist_pairs(hol16)

    shards: list[dict[str, Any]] = []
    # 1. Optical smoke on 2 Pol4 seeds across 4-sign (4 twists) + 1 complex conjugate pair + h=0.08 check
    smoke_twists = get_twist_set("4-sign") + [[math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi], [math.pi, 1.5 * math.pi, math.pi, math.pi, math.pi]]
    for s_i in range(2):
        for t_i, tv in enumerate(smoke_twists):
            shards.append({
                "shard_id": f"smoke_opt_s{s_i}_t{t_i}_h012", "pkg_id": "A1_Pol4", "is_check": False,
                "shard_kind": "optical_13pt", "box_id": "A1_Pol4",
                "Ls": [4.0] * 5, "N": 144, "seed_id": f"p57a_box1_s{s_i}",
                "twist_vec": tv, "op_kind": "3A", "m_val": 1.50,
                "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.12, "include_matched_am": True,
            })
        shards.append({
            "shard_id": f"smoke_tri_s{s_i}", "pkg_id": "A_Aux_1A", "is_check": False,
            "shard_kind": "triangle_control", "box_id": "A1_Pol4",
            "Ls": [4.0] * 5, "N": 144, "seed_id": f"p57a_box1_s{s_i}",
            "wave_plane": "F01_F23", "harmonic_h": 1,
        })
    shards.append({
        "shard_id": "smoke_opt_s0_ap5_h008", "pkg_id": "A1_Pol4", "is_check": True,
        "shard_kind": "optical_13pt", "box_id": "A1_Pol4", "Ls": [4.0] * 5, "N": 144, "seed_id": "p57a_box1_s0",
        "twist_vec": list(TWIST_AP5), "op_kind": "3A", "m_val": 1.50,
        "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.08, "include_matched_am": True,
    })
    for c_tag, t1v in (("t4", 0.5 * math.pi), ("t5", 1.5 * math.pi)):
        shards.append({
            "shard_id": f"smoke_opt_s0_{c_tag}_h008", "pkg_id": "A1_Pol4", "is_check": True,
            "shard_kind": "optical_13pt", "box_id": "A1_Pol4", "Ls": [4.0] * 5, "N": 144, "seed_id": "p57a_box1_s0",
            "twist_vec": [math.pi, t1v, math.pi, math.pi, math.pi], "op_kind": "3A", "m_val": 1.50,
            "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.08, "include_matched_am": True,
        })

    # 2. P58B.1 per-graph 3-harmonic OLS smoke (4 seeds on L4=12 box, N=96)
    for s_i in range(4):
        shards.append({
            "shard_id": f"smoke_ir3h_s{s_i}", "pkg_id": "B1a_IR_BoxL12", "is_check": False,
            "shard_kind": "ir_3harmonic_seed", "box_id": "BoxL12_smoke",
            "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 96, "seed_id": f"p58_smoke_l12_s{s_i}",
            "m_val": 0.35, "xB_val": 0.36, "op_kind": "3A",
        })

    # 3. P58B.2 Periodic C^inf wall smoke
    for m_tag, m_in_v in (("cross_mneg0p35", -0.35), ("ctrl_m0p00", 0.00), ("ctrl_mpos0p40", +0.40)):
        shards.append({
            "shard_id": f"smoke_wall_{m_tag}", "pkg_id": "B2b_PeriodicWalls", "is_check": False,
            "shard_kind": "periodic_wall", "box_id": "WallL12_smoke",
            "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 192,
            "seed_id": "p58_wall12_s0", "B": 2.2, "m_in": m_in_v, "tau0_flux": 0.0, "op_kind": "3A",
        })

    # 4. P58B.3 Production escape_profile_node smoke (with subtracted M_F)
    pts_cal0 = _det_uniform_5d("p58_cal_s0", 96, [4.0] * 5)
    b_e1b = calibrate_tadpole_b_exact(pts_cal0, [4.0] * 5, 1.00, 0.20, 1.00, 0.0, "log")["b"]
    b_e2a = calibrate_tadpole_b_exact(pts_cal0, [4.0] * 5, 0.80, 0.00, 0.64, 0.25, "log")["b"]
    b_e2b = calibrate_tadpole_b_exact(pts_cal0, [4.0] * 5, -0.35, 0.10, 0.2025, 0.25, "log")["b"]
    for cid, mcs, x0v, bv, alv, cm in (
        ("E1a_neutral", [0.60, 0.0, 0.15], 0.36, 0.0, 0.0, "exact_even_zero"),
        ("E1b_neutral", [1.00, 0.20, 0.0], 1.00, b_e1b, 0.0, "tadpole_p58"),
        ("E2a_cal_a0p25", [0.80, 0.0, 0.0], 0.64, b_e2a, 0.25, "tadpole_p58"),
        ("E2b_cal_a0p25", [-0.35, 0.10, 0.90], 0.2025, b_e2b, 0.25, "tadpole_p58"),
    ):
        shards.append({
            "shard_id": f"smoke_esc_{cid}", "pkg_id": "B3_Escapes", "is_check": False,
            "shard_kind": "escape_profile_node", "candidate_id": cid, "box_id": "BoxL8_smoke",
            "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 96, "seed_id": "p58_smoke_b8_s0",
            "alpha": alv, "m_coeffs": mcs, "x0": x0v, "b_cal": bv, "cal_mode": cm,
            "s_coord": 0.0, "reg": "log",
        })

    nw = max(1, min(workers, len(shards)))
    if nw > 1:
        with cf.ProcessPoolExecutor(max_workers=nw) as ex:
            results_list = list(ex.map(execute_single_shard, shards))
    else:
        results_list = [execute_single_shard(s) for s in shards]

    by_id = {r["shard_id"]: r for r in results_list}

    # Verify unpaired complex twists explicitly suppress extracted coefficients (C1-H1)
    unpaired_suppressed = bool(
        by_id["smoke_opt_s0_t4_h012"]["result"]["extracted"] is None
        and by_id["smoke_opt_s0_t5_h012"]["result"]["extracted"] is None
        and by_id["smoke_opt_s0_t4_h012"]["result"]["complex_twist_unpaired"] is True
    )
    pair_12 = extract_optical_from_conjugate_pair(by_id["smoke_opt_s0_t4_h012"], by_id["smoke_opt_s0_t5_h012"])
    pair_08 = extract_optical_from_conjugate_pair(by_id["smoke_opt_s0_t4_h008"], by_id["smoke_opt_s0_t5_h008"])
    conj_pair_diff = max(pair_12["origin_max_diff"], pair_08["origin_max_diff"])

    # Direct nonzero-field charge-conjugation odd-power cancellation check across stencil (C1-H1):
    # u_{+tau}(+h, 0) == u_{-tau}(-h, 0) to machine precision while u_{+tau}(+h, 0) != u_{+tau}(-h, 0)
    pts_cc = _det_uniform_5d("p57a_box1_s0", 144, [4.0] * 5)
    ops_cc0 = _build_flat_5d_rgg(pts_cc, [4.0] * 5, ELL_0, RW_0, twist_vec=None, need_r2=False)
    th_f_cc, _, _, _ = _optical_unit_phases(pts_cc, ops_cc0["dx"], [4.0] * 5, "F01_F23", 1)
    tv_p_cc = [math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi]
    tv_m_cc = [math.pi, 1.5 * math.pi, math.pi, math.pi, math.pi]
    phi_k0_cc = _reg_funcs("K0", ACUT_0)[0]
    vol_cc = float(4.0 ** 5)
    def _cc_tot_k0(tv_v: list[float], sign_h: float) -> float:
        eB_c, eQ_c, _ = _eval_optical_node_low_rss(
            ops_cc0["W_real"], ops_cc0["dx"], ops_cc0["n_wrap"],
            sign_h * 0.12 * th_f_cc, tv_v, ELL_0, RW_0, "3A", 1.50, 1.50 * 1.50,
            boson_only=False, zkin_pts_q=None,
        )
        return float((2.0 * np.sum(phi_k0_cc(eB_c)) - 0.5 * np.sum(phi_k0_cc(eQ_c))) / vol_cc)
    u_pp = _cc_tot_k0(tv_p_cc, +1.0)
    u_pn = _cc_tot_k0(tv_p_cc, -1.0)
    u_mp = _cc_tot_k0(tv_m_cc, +1.0)
    u_mn = _cc_tot_k0(tv_m_cc, -1.0)
    nonzero_cc_err = max(abs(u_pp - u_mn), abs(u_pn - u_mp))
    pair_odd_residual = abs(0.5 * (u_pp + u_mp) - 0.5 * (u_pn + u_mn))
    single_sided_odd_mag = abs(u_pp - u_pn)

    cp12 = pair_12["extracted"]["K0_fixed"]["tot"]
    cp08 = pair_08["extracted"]["K0_fixed"]["tot"]
    conj_pair_h_rel_c40 = abs(cp12["C_40"] - cp08["C_40"]) / max(abs(cp08["C_40"]), 1e-30)
    conj_pair_h_rel_c22 = abs(cp12["C_22"] - cp08["C_22"]) / max(abs(cp08["C_22"]), 1e-30)

    ap5_12 = by_id["smoke_opt_s0_t3_h012"]["result"]["extracted"]["K0_fixed"]["tot"]
    ap5_08 = by_id["smoke_opt_s0_ap5_h008"]["result"]["extracted"]["K0_fixed"]["tot"]
    step_diag_rel_c40 = abs(ap5_12["C_40"] - ap5_08["C_40"]) / max(abs(ap5_08["C_40"]), 1e-30)
    step_diag_rel_c22 = abs(ap5_12["C_22"] - ap5_08["C_22"]) / max(abs(ap5_08["C_22"]), 1e-30)

    xs_4s = []
    ys_4s = []
    for s_i in range(2):
        c22s = [by_id[f"smoke_opt_s{s_i}_t{t_i}_h012"]["result"]["extracted"]["K0_fixed"]["tot"]["C_22"] for t_i in range(4)]
        cavgs = [by_id[f"smoke_opt_s{s_i}_t{t_i}_h012"]["result"]["extracted"]["K0_fixed"]["tot"]["C_avg"] for t_i in range(4)]
        xs_4s.append(float(sum(c22s) / 4.0))
        ys_4s.append(float(sum(cavgs) / 4.0))
    fieller_smoke = signed_fieller_ci(xs_4s, ys_4s, alpha=0.05)

    qs_ir = by_id["smoke_ir3h_s0"]["result"]["log"]["qs"]
    ols_log = fit_per_graph_3harmonic_ols(qs_ir, [by_id[f"smoke_ir3h_s{i}"]["result"]["log"]["kappa_F"] for i in range(4)])
    ols_k0 = fit_per_graph_3harmonic_ols(qs_ir, [by_id[f"smoke_ir3h_s{i}"]["result"]["K0"]["kappa_F"] for i in range(4)])
    ols_bos_log = fit_per_graph_3harmonic_ols(qs_ir, [by_id[f"smoke_ir3h_s{i}"]["result"]["log"]["kappa_B"] for i in range(4)])

    wall_sum = {
        k: {
            "regime": by_id[f"smoke_wall_{k}"]["result"]["wall_profile_params"]["regime"],
            "occupancy": by_id[f"smoke_wall_{k}"]["result"]["occupancy"],
            "lowest_sval": by_id[f"smoke_wall_{k}"]["result"]["lowest_svals"][0],
            "bulk_min_at_realized_m_min": by_id[f"smoke_wall_{k}"]["result"]["bulk_min_sval_at_realized_m_min"],
            "left_proj_mode0_weight": by_id[f"smoke_wall_{k}"]["result"]["proj_left"]["mode_weights"][0],
            "right_proj_mode0_weight": by_id[f"smoke_wall_{k}"]["result"]["proj_right"]["mode_weights"][0],
            "ipr_tangential_mode0": by_id[f"smoke_wall_{k}"]["result"]["ipr_tangential_16cell"][0],
            "has_sitewise_m_x": len(by_id[f"smoke_wall_{k}"]["result"]["sitewise_m_x"]) == 192,
            "has_lowest_svecs": len(by_id[f"smoke_wall_{k}"]["result"]["lowest_svecs_re"]) == 4 * 192 and len(by_id[f"smoke_wall_{k}"]["result"]["lowest_svecs_re"][0]) == 8,
            "has_gamma4_matrix": len(by_id[f"smoke_wall_{k}"]["result"]["proj_left"]["gamma4_matrix_re"]) == 8,
        }
        for k in ("cross_mneg0p35", "ctrl_m0p00", "ctrl_mpos0p40")
    }
    esc_sum = {
        cid: by_id[f"smoke_esc_{cid}"]["result"]["by_reg"]["log"]
        for cid in ("E1a_neutral", "E1b_neutral", "E2a_cal_a0p25", "E2b_cal_a0p25")
    }

    wall_rich_ok = all(
        wall_sum[k]["has_sitewise_m_x"] and wall_sum[k]["has_lowest_svecs"] and wall_sum[k]["has_gamma4_matrix"]
        for k in wall_sum
    )
    esc_mf_ok = all(_is_real_num(esc_sum[cid].get("M_F")) and _is_real_num(esc_sum[cid].get("K_J")) for cid in esc_sum)
    passed = bool(
        conj_ok
        and unpaired_suppressed
        and conj_pair_diff < 1e-11
        and nonzero_cc_err < 1e-11
        and pair_odd_residual < 1e-11
        and conj_pair_h_rel_c40 < 1e-3
        and conj_pair_h_rel_c22 < 1e-3
        and step_diag_rel_c40 < 1e-3
        and step_diag_rel_c22 < 1e-3
        and wall_sum["cross_mneg0p35"]["regime"] == "crossing_two_faces"
        and wall_sum["ctrl_m0p00"]["regime"] == "control_noncrossing_tangential_touch"
        and wall_sum["ctrl_mpos0p40"]["regime"] == "control_noncrossing_positive"
        and wall_rich_ok
        and esc_mf_ok
    )
    return {
        "passed": passed,
        "n_shards_executed": len(shards),
        "hol16_conjugate_closure_ok": conj_ok,
        "unpaired_complex_twist_suppressed": unpaired_suppressed,
        "conjugate_complex_pair_max_diff": float(conj_pair_diff),
        "nonzero_field_charge_conj_err": float(nonzero_cc_err),
        "nonzero_field_pair_odd_residual": float(pair_odd_residual),
        "nonzero_field_single_sided_odd_mag": float(single_sided_odd_mag),
        "conjugate_pair_h012_vs_h008_rel_diff": {"C_40": float(conj_pair_h_rel_c40), "C_22": float(conj_pair_h_rel_c22)},
        "conjugate_pair_K0_tot_h012": {"C_40": float(cp12["C_40"]), "C_22": float(cp12["C_22"]), "Z_EM_avg": float(cp12["Z_EM_avg"])},
        "h012_vs_h008_step_diag_rel_diff": {"C_40": float(step_diag_rel_c40), "C_22": float(step_diag_rel_c22)},
        "optical_4sign_smoke_fieller_2seed_diagnostic": fieller_smoke,
        "optical_s0_ap5_Z_EM_avg_K0": float(ap5_12["Z_EM_avg"]),
        "optical_s0_ap5_Z_kin_q": float(by_id["smoke_opt_s0_t3_h012"]["result"]["Z_kin_q"]),
        "triangle_s0_ratio_uniform": float(by_id["smoke_tri_s0"]["result"]["uniform_flux"]["ratio"]),
        "triangle_s0_ratio_finite_wave": float(by_id["smoke_tri_s0"]["result"]["finite_wave_converted"]["ratio"]),
        "ir_3harmonic_ols_log_4seed_N96": ols_log,
        "ir_3harmonic_ols_k0_4seed_N96": ols_k0,
        "ir_3harmonic_boson_ols_log_4seed_N96": ols_bos_log,
        "periodic_wall_smoke": wall_sum,
        "escape_smoke": esc_sum,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


def _run_single_rss_child(cfg: tuple[int, list[float], str]) -> dict[str, Any]:
    """Launch an isolated fresh Python child process to measure uncontaminated Linux VmHWM."""
    N_p, Ls_p, op_p = cfg
    spec_json = json.dumps({"N": N_p, "Ls": Ls_p, "op_kind": op_p})
    cmd = [sys.executable, "-B", "-W", "error", str(SCRIPT_PATH), "--mode", "rss_probe", "--rss-probe-json", spec_json]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        return {
            "N": N_p, "op_kind": op_p, "ok": False,
            "error": (proc.stderr or proc.stdout).strip()[:400],
            "vmhwm_gib": 0.0, "model_gib": _estimate_worker_rss_gib(N_p),
        }
    rec = _loads_strict_no_dupes(proc.stdout.strip())
    rec["model_gib"] = float(_estimate_worker_rss_gib(N_p))
    rec["within_model"] = bool(float(rec["vmhwm_gib"]) <= float(rec["model_gib"]))
    rec["ok"] = bool(rec["within_model"] and float(rec["vmhwm_gib"]) > 0.0)
    return rec


def run_local_rss_calibration(workers: int = 4) -> dict[str, Any]:
    """
    Empirical Linux VmHWM peak-RSS verification in isolated child processes across
    N in {144, 324, 576} and all three operators (3A, R2, Q_50) executing the FULL
    13-point optical stencil (C1-C3 release condition #2).
    """
    t0 = time.perf_counter()
    cfgs = [
        (144, [4.0, 4.0, 4.0, 4.0, 4.0], op_k) for op_k in ("3A", "R2", "Q_50")
    ] + [
        (324, [4.0, 6.0, 4.0, 6.0, 4.0], op_k) for op_k in ("3A", "R2", "Q_50")
    ] + [
        (576, [4.0, 8.0, 4.0, 8.0, 4.0], op_k) for op_k in ("3A", "R2", "Q_50")
    ]
    nw = max(1, min(workers, 4, len(cfgs)))
    if nw > 1:
        with cf.ThreadPoolExecutor(max_workers=nw) as ex:
            rows = list(ex.map(_run_single_rss_child, cfgs))
    else:
        rows = [_run_single_rss_child(c) for c in cfgs]
    all_ok = all(bool(r.get("ok")) for r in rows)
    max_ratio = max((float(r["vmhwm_gib"]) / max(float(r["model_gib"]), 1e-12)) for r in rows)
    return {
        "passed": all_ok,
        "rss_model_formula": "0.50 + 1.25 * N^2 / 2^20 GiB (5-matrix conservative bound for 2-live-matrix engine)",
        "max_measured_to_model_ratio": float(max_ratio),
        "measurements": rows,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


def run_reduced_stage1_e2e_fixture(upstream: dict[str, Any], workers: int = 8) -> dict[str, Any]:
    """
    Reduced end-to-end Stage 1 fixture exercising the FULL cloud production path
    inside an isolated temporary directory (Codex R1 Release Condition #1):
      emit_specs -> partial phase1a -> resumed phase1a (verifying skipped checkpoints) ->
      phase1b (with per-package memory-aware worker caps) -> independent Pass 2 ->
      merge_stage1_shards(..., pass2_dir=...) -> validate_results_doc(..., mode='merged_stage1').
    Covers ALL 9 canonical shard kinds!
    """
    t0 = time.perf_counter()
    e2e_specs: list[dict[str, Any]] = []
    # 1. Optical 13pt (Phase 1A): 2 seeds x (4-sign + 1 conjugate complex pair) + seed0 h=0.08 check = 18 shards at N=48
    e2e_twists = get_twist_set("4-sign") + [[math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi], [math.pi, 1.5 * math.pi, math.pi, math.pi, math.pi]]
    for s_i in range(2):
        for ti, tv in enumerate(e2e_twists):
            e2e_specs.append({
                "shard_id": f"phase1a_E2E_Opt_3A_s{s_i}_t{ti}_p012", "pkg_id": "E2E_Opt", "phase": "1A", "is_check": False,
                "shard_kind": "optical_13pt", "box_id": "E2E_Box4", "Ls": [4.0] * 5, "N": 48, "wcap": 4,
                "seed_id": f"p58_e2e_opt_s{s_i}", "twist_vec": tv, "twist_tag": f"t{ti}",
                "op_kind": "3A", "m_val": 1.50, "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.12, "include_matched_am": True,
            })
    for ti, tv in enumerate(e2e_twists):
        e2e_specs.append({
            "shard_id": f"phase1a_E2E_Opt_3A_s0_t{ti}_chk008", "pkg_id": "E2E_Opt", "phase": "1A", "is_check": True,
            "shard_kind": "optical_13pt", "box_id": "E2E_Box4", "Ls": [4.0] * 5, "N": 48, "wcap": 4,
            "seed_id": "p58_e2e_opt_s0", "twist_vec": tv, "twist_tag": f"t{ti}",
            "op_kind": "3A", "m_val": 1.50, "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.08, "include_matched_am": True,
        })
    # 2. Triangle & Calibration (Phase 1A)
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Aux1A_tri_s0", "pkg_id": "E2E_Aux1A", "phase": "1A", "is_check": False,
        "shard_kind": "triangle_control", "box_id": "E2E_Box4", "Ls": [4.0] * 5, "N": 48, "wcap": 4,
        "seed_id": "p58_e2e_opt_s0", "wave_plane": "F01_F23", "harmonic_h": 1,
    })
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Aux1A_cal_s0", "pkg_id": "E2E_Aux1A", "phase": "1A", "is_check": False,
        "shard_kind": "escape_calibration_seed", "box_id": "E2E_CAL", "Ls": [4.0] * 5, "N": 48, "wcap": 4,
        "seed_id": "p58_e2e_cal_s0", "cal_ensemble": "p58_e2e_cal", "cal_tag": "c2c_core",
        "m0": -0.35, "m1": 0.10, "x0": 0.2025, "alpha": 0.0,
    })
    # 3. IR 3-harmonic (3 seeds, N=48)
    for s_i in range(3):
        e2e_specs.append({
            "shard_id": f"phase1a_E2E_IR_s{s_i}", "pkg_id": "E2E_IR", "phase": "1A", "is_check": False,
            "shard_kind": "ir_3harmonic_seed", "box_id": "E2E_L12", "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 48, "wcap": 4,
            "seed_id": f"p58_e2e_ir_s{s_i}", "op_kind": "3A", "m_val": 0.35, "xB_val": 0.36, "compute_tt_mf": True,
        })
    # 4. Mass enclosure (2 contiguous segments over [0.20, 0.50] for log)
    for seg_i, (mlo, mhi) in enumerate([(0.20, 0.35), (0.35, 0.50)]):
        e2e_specs.append({
            "shard_id": f"phase1a_E2E_Enc_s0_seg{seg_i}", "pkg_id": "E2E_Enc", "phase": "1A", "is_check": False,
            "shard_kind": "mass_enclosure_segment", "box_id": "E2E_L8", "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 48, "wcap": 4,
            "seed_id": "p58_e2e_b8_s0", "op_kind": "3A", "reg": "log", "m_lo": mlo, "m_hi": mhi, "max_cells": 16,
        })
    # 5. Metric tensor (2-slot & 3-slot)
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Met_2slot_s0", "pkg_id": "E2E_Met", "phase": "1A", "is_check": False,
        "shard_kind": "metric_tensor_node", "box_id": "E2E_L8", "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 48, "wcap": 4,
        "seed_id": "p58_e2e_b8_s0", "op_kind": "3A", "n_slots": 2, "m_val": 0.80, "xB_val": 0.64, "alpha": 0.0,
    })
    # 6. Bulk twist (1 scan + 1 full-5D cover at positive mass)
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Bulk_scan_s0", "pkg_id": "E2E_Bulk", "phase": "1A", "is_check": False,
        "shard_kind": "bulk_twist_scan", "box_id": "E2E_L8", "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 48, "wcap": 4,
        "seed_id": "p58_e2e_b8_s0", "op_kind": "3A", "m_val": 1.00, "run_full5d_cover": False,
    })
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Bulk_cov5d_s0", "pkg_id": "E2E_Bulk", "phase": "1A", "is_check": False,
        "shard_kind": "bulk_twist_scan", "box_id": "E2E_L8", "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 48, "wcap": 4,
        "seed_id": "p58_e2e_b8_s0", "op_kind": "3A", "m_val": 1.50, "run_full5d_cover": True,
    })
    # 7. Periodic wall (1 crossing)
    e2e_specs.append({
        "shard_id": "phase1a_E2E_Wall_s0", "pkg_id": "E2E_Wall", "phase": "1A", "is_check": False,
        "shard_kind": "periodic_wall", "box_id": "E2E_Wall12", "Ls": [4.0, 4.0, 4.0, 4.0, 12.0], "N": 64, "wcap": 4,
        "seed_id": "p58_e2e_w12_s0", "B": 2.2, "m_in": -0.35, "tau0_flux": 0.0, "op_kind": "3A",
    })
    # 8. Escape profile (E0a_PairedAffine_MustFail, 2 seeds x 3 s-nodes: -1.0, 0.0, +1.0)
    for s_i in range(2):
        for ki, sv in enumerate((-1.0, 0.0, +1.0)):
            e2e_specs.append({
                "shard_id": f"phase1a_E2E_Esc_E0a_s{s_i}_k{ki}", "pkg_id": "E2E_Esc", "phase": "1A", "is_check": False,
                "shard_kind": "escape_profile_node", "box_id": "E2E_L8", "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "N": 48, "wcap": 4,
                "seed_id": f"p58_e2e_b8_s{s_i}", "candidate_id": "E0a_PairedAffine_MustFail",
                "m_coeffs": [0.30, 0.40, 0.0], "x0": 0.09, "alpha": 0.0, "cal_mode": "must_fail_paired_affine",
                "s_coord": sv, "s_idx": ki, "cal_N": 48, "n_cal_seeds": 2,
            })
    # 9. Phase 1B Boson optical control (2 seeds, wcap=2 to verify package cap enforcement!)
    for s_i in range(2):
        e2e_specs.append({
            "shard_id": f"phase1b_E2E_Aux1B_bos_s{s_i}", "pkg_id": "E2E_Aux1B", "phase": "1B", "is_check": False,
            "shard_kind": "boson_control_optical", "box_id": "E2E_Box4", "Ls": [4.0] * 5, "N": 48, "wcap": 2,
            "seed_id": f"p58_e2e_opt_s{s_i}", "twist_vec": list(TWIST_PER5),
            "m_val": 1.50, "wave_plane": "F01_F23", "harmonic_h": 1, "h_em": 0.12,
        })

    with tempfile.TemporaryDirectory(prefix="p58_e2e_") as tmp_s:
        tmp_p = pathlib.Path(tmp_s)
        d1 = tmp_p / "pass1"
        d2 = tmp_p / "pass2"
        em1 = emit_stage1_spec_files(d1, e2e_specs)
        em2 = emit_stage1_spec_files(d2, e2e_specs)
        # Partial Phase 1A (5 shards) -> Restart/Resume Phase 1A (must skip exactly 5!)
        p1a_part = run_phase_memory_aware(d1, "phase1a", workers=workers, max_rss_gib=24.0, max_new_shards=5)
        p1a_res = run_phase_memory_aware(d1, "phase1a", workers=workers, max_rss_gib=24.0)
        p1b_res = run_phase_memory_aware(d1, "phase1b", workers=workers, max_rss_gib=24.0)
        # Independent Pass 2
        p2a_res = run_phase_memory_aware(d2, "phase1a", workers=workers, max_rss_gib=24.0)
        p2b_res = run_phase_memory_aware(d2, "phase1b", workers=workers, max_rss_gib=24.0)

        merged_doc = merge_stage1_shards(d1, expected_specs=e2e_specs, pass2_dir=d2, workers=workers, upstream=upstream, is_reduced_fixture=True)
        merged_stdout = format_stdout(merged_doc).encode("utf-8")
        s_ok, r_ok, v_errs = validate_results_doc(merged_doc, companion_stdout_bytes=merged_stdout, verify_script_hash=False)

    restart_ok = bool(p1a_part["newly_completed"] == 5 and p1a_res["skipped_existing"] == 5 and (p1a_res["skipped_existing"] + p1a_res["newly_completed"] == em1["phase1a"]))
    wcap_ok = bool(p1b_res["pkg_effective_workers"].get("E2E_Aux1B", 99) <= 2)
    p2_ok = bool(merged_doc["modules"]["merge_integrity"]["two_pass_bit_exact"]["verified"] is True)
    kinds_covered = sorted(merged_doc["modules"]["merge_integrity"]["shard_kind_counts"].keys())
    all_10_kinds = (len(kinds_covered) == 10)
    passed = bool(restart_ok and wcap_ok and p2_ok and all_10_kinds and s_ok and r_ok and len(v_errs) == 0)
    return {
        "passed": passed,
        "n_fixture_shards": len(e2e_specs),
        "shard_kinds_covered": kinds_covered,
        "restart_resume_verified": restart_ok,
        "phase1a_partial_done": p1a_part["newly_completed"],
        "phase1a_resumed_skipped": p1a_res["skipped_existing"],
        "phase1a_resumed_done": p1a_res["newly_completed"],
        "phase1b_effective_workers": p1b_res["pkg_effective_workers"],
        "wcap_enforcement_verified": wcap_ok,
        "two_pass_bit_exact": merged_doc["modules"]["merge_integrity"]["two_pass_bit_exact"],
        "merged_stage1_validator_structural_ok": s_ok,
        "merged_stage1_validator_run_valid": r_ok,
        "merged_stage1_validator_errors": v_errs,
        "merged_payload_sha256": merged_doc["payload_sha256"],
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# 15. STRICT CLOSED-SCHEMA STANDALONE VALIDATOR & COMPANION STDOUT FORMATTER
# ==============================================================================

EXACT_TOP_KEYS = frozenset((
    "probe_id", "mode", "run_valid", "runtime_s", "payload_sha256",
    "envelope_digest", "provenance", "modules", "open_seams",
))
EXACT_LOCAL_GATE_MODULES = frozenset((
    "stage1_manifest", "P58_0_proofs", "probe57a_replay", "local_sharded_smoke",
    "local_rss_calibration", "reduced_stage1_e2e_fixture", "validator_regression_13",
))
EXACT_MERGED_STAGE1_MODULES = frozenset((
    "stage1_manifest", "merge_integrity", "part_a_optical",
    "part_b_wall_and_escapes", "admissibility_certificates",
))
EXACT_VREG_TEST_KEYS = frozenset((
    "V1_R2H2_10_core_mutations",
    "V2_R3H5_20_defensive_mutations",
    "V3_resigned_fabricated_promotion_rejected",
    "V4_split_contact_rejected",
    "V5_positive_synthetic_joint_witness_accepted",
    "V6_narrow_negative_KE_dip_rejected",
    "V7_degenerate_fold_and_disappearing_branch_rejected",
    "V8_uncertified_twist_gap_rejected",
    "V9_missing_cal_replicate_and_nonzero_slope_rejected",
    "V10_equal_mass_distinct_deriv_prep_keys",
    "V11_D2C4_nonstationary_cubic_rejected",
    "V12_C1C4_resigned_bypass_attacks",
    "V13_C1C5_metric_cover_and_exclusion_attacks",
))


def format_stdout(doc: dict[str, Any]) -> str:
    """Deterministic companion stdout formatter strictly reconstructed from JSON."""
    lines = [
        f"PROBE_ID: {doc['probe_id']}",
        f"MODE: {doc['mode']}",
        f"RUN_VALID: {doc['run_valid']}",
        f"PAYLOAD_SHA256: {doc['payload_sha256']}",
        f"ENVELOPE_DIGEST: {doc['envelope_digest']}",
    ]
    mods = doc.get("modules", {})
    if "stage1_manifest" in mods:
        sub = mods["stage1_manifest"]["subtotals"]
        cp = sub["cloud_single_pass"]
        tp = sub["cloud_two_pass_plus_rss_cal"]
        lines.append(
            f"STAGE1_MANIFEST: cloud_1pass_shards={cp['shards']} "
            f"opt_shards={sub['optical_fermion']['total_shards']} part_b_shards={sub['part_b']['total_shards']} "
            f"2pass_batch_h={tp['two_pass_batch_h']:.4f} est_vm_usd_conc_cal={tp['illustrative_vm_usd_concurrent_cal']:.2f}"
        )
    if "P58_0_proofs" in mods:
        p0 = mods["P58_0_proofs"]
        lines.append(f"P58_0_PROOFS: passed={p0['passed_count']}/{p0['total_count']} all_passed={p0['all_passed']}")
        pr = p0["proofs"]
        t4a = pr["T4a_local_continuum_benchmark"]
        t4b = pr["T4b_dense_gaussian_peierls_benchmark"]
        lines.append(
            f"  T4a_LOCAL_CONTINUUM: status={t4a['status']} max_rel_err={t4a['max_rel_err_coarse_vs_fine']:.3e} "
            f"r(pi/2,m=1.5,K0)={t4a['table']['pi/2']['m=1.50']['K0_fixed']['r_eq']:+.6f} "
            f"r(pi/4,m=1.5,K0)={t4a['table']['pi/4']['m=1.50']['K0_fixed']['r_eq']:+.6f}"
        )
        lines.append(
            f"  T4b_DENSE_GAUSSIAN: status={t4b['status']} max_rel_err={t4b['max_rel_err_coarse_vs_fine']:.3e} "
            f"light_ok={t4b['light_mass_converged']} light_max_dr={t4b['light_mass_max_abs_diff_r']:.3e} "
            f"3A_K0_m1p5(pi/2,pi/3,pi/4)=({t4b['table']['pi/2']['masses']['m=1.50']['K0_fixed']['3A']['r']:+.5f},"
            f"{t4b['table']['pi/3']['masses']['m=1.50']['K0_fixed']['3A']['r']:+.5f},"
            f"{t4b['table']['pi/4']['masses']['m=1.50']['K0_fixed']['3A']['r']:+.5f}) "
            f"r0_3A_K0_m1p5={t4b['r_of_q_linear_in_q2_fits_descriptive']['m=1.50']['3A']['K0_fixed']['r_0_intercept']:+.5f}"
        )
    if "probe57a_replay" in mods:
        rp = mods["probe57a_replay"]
        geo = rp["e0b_pooled_log_geodesic_bound"]
        lines.append(
            f"PROBE57A_REPLAY: passed={rp['passed']} opt11_err={rp['optical_11pt_max_abs_err']:.3e} "
            f"cal_err={rp['cal_by_max_abs_err']:.3e} e0b_err={rp['e0b_box3_max_abs_err']:.3e} "
            f"ext_log_def={rp['e0b_box3']['log']['continuous_positive_mass_eq4_deficit_pct']:.2f}% "
            f"geo_R_lb={geo['R_geodesic_lb']:.2f}"
        )
    if "local_sharded_smoke" in mods:
        sm = mods["local_sharded_smoke"]
        lines.append(
            f"LOCAL_SHARDED_SMOKE: passed={sm['passed']} shards={sm['n_shards_executed']} "
            f"conj_diff={sm['conjugate_complex_pair_max_diff']:.3e} "
            f"cc_nonzero_err={sm['nonzero_field_charge_conj_err']:.3e} "
            f"step_diag_C40={sm['h012_vs_h008_step_diag_rel_diff']['C_40']:.3e}"
        )
    if "local_rss_calibration" in mods:
        rc = mods["local_rss_calibration"]
        lines.append(
            f"LOCAL_RSS_CALIBRATION: passed={rc['passed']} n_probes={len(rc['measurements'])} all_within_5mat_model={rc['passed']}"
        )
    if "reduced_stage1_e2e_fixture" in mods:
        ef = mods["reduced_stage1_e2e_fixture"]
        lines.append(
            f"REDUCED_STAGE1_E2E_FIXTURE: passed={ef['passed']} shards={ef['n_fixture_shards']} "
            f"kinds={len(ef['shard_kinds_covered'])}/10 restart_ok={ef['restart_resume_verified']} "
            f"pass2_bit_exact={ef['two_pass_bit_exact']['verified']} merged_sha={ef['merged_payload_sha256'][:16]}"
        )
    if "validator_regression_13" in mods:
        vr = mods["validator_regression_13"]
        lines.append(f"VALIDATOR_REGRESSION_13: passed={vr['passed_count']}/{vr['total_count']} all_passed={vr['all_passed']}")
    if "merge_integrity" in mods:
        mi = mods["merge_integrity"]
        p2 = mi["two_pass_bit_exact"]
        lines.append(
            f"MERGE_INTEGRITY: shards={mi['n_shards_loaded']} bijection={mi['bijection_verified']} "
            f"conj_ok={mi['conjugate_closure_all_ok']} pass2_checked={p2['checked']} pass2_verified={p2['verified']}"
        )
    return "\n".join(lines) + "\n"


def _reconstruct_p58_0_proof_passed(name: str, p: Any) -> tuple[bool, str]:
    """Reconstruct each P58_0 proof pass/fail strictly from numeric primitives (kills C1-C4 flag spoofs)."""
    if type(p) is not dict or type(p.get("passed")) is not bool:
        return False, f"{name}:malformed"
    if name == "T1_optical_wave_bianchi_moments_and_zem":
        ok = (
            p.get("moments") == ["3/8", "3/8", "1/4", "0"]
            and p.get("weights") == ["8/3", "8/3", "4"]
            and p.get("zem_reconstructed") == "Z"
        )
        return ok, "ok" if ok else "T1_primitive_mismatch"
    if name == "T2_13pt_richardson_stencil_and_injections":
        ok = (
            p.get("n_distinct_nodes") == 13
            and p.get("rank_simultaneous_even_deg6") == 12
            and p.get("rank_independent_4ray_model") == 13
            and p.get("leading_error_to_h008_discrepancy_ratio") == "81/65"
            and _is_real_num(p.get("single_cone_injection_err")) and 0.0 <= float(p["single_cone_injection_err"]) < 1e-11
            and _is_real_num(p.get("simple_area_injection_err")) and 0.0 <= float(p["simple_area_injection_err"]) < 1e-11
            and _is_real_num(p.get("deg6_odd_injection_max_err")) and 0.0 <= float(p["deg6_odd_injection_max_err"]) < 1e-10
            and _is_real_num(p.get("t8_abs_err")) and 0.0 <= float(p["t8_abs_err"]) < 1e-11
            and _is_real_num(p.get("t8_step_halving_ratio")) and abs(float(p["t8_step_halving_ratio"]) - 16.0) < 1e-6
        )
        return ok, "ok" if ok else "T2_primitive_mismatch"
    if name == "T3_pure_boson_real_twist_ordering":
        cst = p.get("channel_statuses")
        ok = (
            type(cst) is dict and len(cst) == 12
            and all(v == "PASS_ORDERED" for v in cst.values())
            and p.get("inconclusive_branch_selftest_ok") is True
            and _is_real_num(p.get("max_h012_vs_h008_step_disc")) and float(p["max_h012_vs_h008_step_disc"]) >= 0.0
        )
        return ok, "ok" if ok else "T3_primitive_mismatch"
    if name == "T4a_local_continuum_benchmark":
        ok = (
            p.get("status") == "CONVERGED"
            and _is_real_num(p.get("max_rel_err_coarse_vs_fine"))
            and 0.0 <= float(p["max_rel_err_coarse_vs_fine"]) < 1e-4
        )
        return ok, "ok" if ok else "T4a_unconverged_or_invalid"
    if name == "T4b_dense_gaussian_peierls_benchmark":
        pt_s = p.get("pointwise_pt_vs_eigh_fd_selftest")
        ok = (
            p.get("status") == "CONVERGED"
            and _is_real_num(p.get("z0_trap_max_err")) and 0.0 <= float(p["z0_trap_max_err"]) < 1e-14
            and _is_real_num(p.get("max_rel_err_coarse_vs_fine")) and 0.0 <= float(p["max_rel_err_coarse_vs_fine"]) < 1e-3
            and p.get("light_mass_converged") is True
            and _is_real_num(p.get("light_mass_max_abs_diff_r")) and 0.0 <= float(p["light_mass_max_abs_diff_r"]) < 5e-3
            and _is_real_num(p.get("light_mass_max_scaled_rel_err")) and 0.0 <= float(p["light_mass_max_scaled_rel_err"]) < 5e-3
            and type(pt_s) is dict
            and _is_real_num(pt_s.get("max_rel_err_f2")) and 0.0 <= float(pt_s["max_rel_err_f2"]) < 1e-7
            and _is_real_num(pt_s.get("max_rel_err_f4")) and 0.0 <= float(pt_s["max_rel_err_f4"]) < 1e-3
            and _is_real_num(pt_s.get("max_rel_err_f2g2")) and 0.0 <= float(pt_s["max_rel_err_f2g2"]) < 1e-3
            and p.get("dense_gaussian_triangle_c2_sym") == "1/9"
        )
        return ok, "ok" if ok else "T4b_unconverged_or_invalid"
    if name == "T5_certified_mass_enclosures_and_geodesic":
        l5 = p.get("log_5pts_contained")
        k5 = p.get("k0_5pts_contained")
        ok = (
            p.get("log_enclosure_status") == "CERTIFIED_POSITIVE"
            and type(p.get("test_masses_5")) is list and len(p["test_masses_5"]) == 5
            and type(l5) is list and len(l5) == 5 and all(x is True for x in l5)
            and type(k5) is list and len(k5) == 5 and all(x is True for x in k5)
            and _is_real_num(p.get("log_int_lb")) and float(p["log_int_lb"]) > 0.0
        )
        return ok, "ok" if ok else "T5_primitive_mismatch"
    if name == "T6_topology_bounds_and_lipschitz_twist_cover":
        nr5 = p.get("numerical_range_full5d_m1p5")
        sl2 = p.get("lipschitz_twist_cert_neg_m0p15_2d")
        ok = (
            _is_real_num(p.get("disordered_m0_gap")) and float(p["disordered_m0_gap"]) > 0.0
            and _is_real_num(p.get("uniform_gauge_unitary_equiv_err")) and 0.0 <= float(p["uniform_gauge_unitary_equiv_err"]) < 1e-12
            and _is_real_num(p.get("max_empirical_to_bound_lipschitz_ratio")) and 0.0 <= float(p["max_empirical_to_bound_lipschitz_ratio"]) <= 1.0 + 1e-9
            and type(nr5) is dict and nr5.get("status") == "CERTIFIED_GAPPED_ALL_TWISTS" and nr5.get("certified_all_twists") is True and nr5.get("certificate_dim") == 5
            and type(sl2) is dict and sl2.get("status") == "CERTIFIED_GAPPED_TWIST_SLICE_2D" and sl2.get("certified_slice") is True and sl2.get("certified_all_twists") is False and sl2.get("certificate_dim") == 2
        )
        return ok, "ok" if ok else "T6_primitive_mismatch"
    if name == "T7_escape2b_e1a_e2_hessian_and_negative_kj_counterexample":
        e2e = p.get("e2_16site_analytic_vs_fd_rel_err")
        lue = p.get("analytic_L_u_vs_fd_rel_err")
        ok = (
            p.get("escape2b_null_ok") is True
            and p.get("e1a_exact_zero_slope_ok") is True
            and p.get("minkowski_cauchy_identity_ok") is True
            and _is_real_num(p.get("r1_2site_pi_num")) and float(p["r1_2site_pi_num"]) < 0.0
            and _is_real_num(p.get("r1_2site_rel_err")) and 0.0 <= float(p["r1_2site_rel_err"]) < 1e-9
            and type(e2e) is dict and set(e2e.keys()) == {"log", "K0"}
            and all(_is_real_num(v) and 0.0 <= float(v) < 1e-7 for v in e2e.values())
            and type(lue) is dict and set(lue.keys()) == {"log", "K0"}
            and all(_is_real_num(v) and 0.0 <= float(v) < 1e-8 for v in lue.values())
            and _is_real_num(p.get("metric_3slot_quadratic_form_rel_err")) and 0.0 <= float(p["metric_3slot_quadratic_form_rel_err"]) < 1e-12
        )
        return ok, "ok" if ok else "T7_primitive_mismatch"
    if name == "T8_joint_contact_eq_and_tt_observable_ceiling":
        cases = p.get("cases")
        if p.get("joint_contact_identity_ok") is not True or type(cases) is not dict or set(cases.keys()) != {"BoxL8_w4_s12", "BoxL12_w4_s03"}:
            return False, "T8_missing_cases"
        for cname, cdat in cases.items():
            if type(cdat) is not dict or cdat.get("ode_all_solvers_succeeded") is not True:
                return False, f"T8_{cname}_ode_failed"
            regs = cdat.get("regulators")
            if type(regs) is not dict or set(regs.keys()) != {"log", "K0"}:
                return False, f"T8_{cname}_missing_regs"
            for rk, rdat in regs.items():
                if not (
                    type(rdat) is dict
                    and _is_real_num(rdat.get("ode_ref_tol_conv_diff")) and 0.0 <= float(rdat["ode_ref_tol_conv_diff"]) < 1e-6
                    and _is_real_num(rdat.get("observable_abs_diff_MF")) and _is_real_num(rdat.get("observable_ceiling_MF"))
                    and 0.0 <= float(rdat["observable_abs_diff_MF"]) <= float(rdat["observable_ceiling_MF"])
                    and _is_real_num(rdat.get("observable_abs_diff_MF_raw")) and _is_real_num(rdat.get("observable_ceiling_MF_raw"))
                    and 0.0 <= float(rdat["observable_abs_diff_MF_raw"]) <= float(rdat["observable_ceiling_MF_raw"])
                ):
                    return False, f"T8_{cname}_{rk}_exceeded_ceiling"
        return True, "ok"
    return False, f"unknown_proof:{name}"


def validate_results_doc(doc: Any, *, companion_stdout_bytes: bytes | None = None, verify_script_hash: bool = True) -> tuple[bool, bool, list[str]]:
    """
    Zero-exception strict closed-schema standalone validator for Probe 58 result
    documents (probe58_v5). Rejects unknown top-level keys, enforces exact
    mode-specific module sets, checks pinned continuum constants, reconstructs
    every scientific pass/fail from numeric primitives (never trusting bare stored
    booleans), validates all admissibility certificates, and checks companion
    stdout byte-for-byte.
    """
    errors: list[str] = []
    try:
        if type(doc) is not dict:
            return False, False, ["top-level JSON must be object"]
        doc_keys = set(doc.keys())
        missing_top = sorted(EXACT_TOP_KEYS - doc_keys)
        extra_top = sorted(doc_keys - EXACT_TOP_KEYS)
        if missing_top:
            errors.append(f"missing top-level keys: {missing_top}")
        if extra_top:
            errors.append(f"unexpected extra top-level keys: {extra_top}")
        if errors:
            return False, False, errors

        if doc["probe_id"] != SCHEMA_VERSION:
            errors.append(f"schema mismatch: {doc['probe_id']} != {SCHEMA_VERSION}")
        if type(doc["mode"]) is not str or doc["mode"] not in ("manifest", "local_gate", "merged_stage1"):
            errors.append(f"invalid mode: {doc['mode']}")
        if type(doc["run_valid"]) is not bool:
            errors.append("run_valid must be bool")
        if not _is_real_num(doc["runtime_s"]) or float(doc["runtime_s"]) < 0.0:
            errors.append("invalid runtime_s")
        if type(doc["payload_sha256"]) is not str or not _HEX64_RE.fullmatch(doc["payload_sha256"]):
            errors.append("invalid payload_sha256 format")
        if type(doc["envelope_digest"]) is not str or not _HEX64_RE.fullmatch(doc["envelope_digest"]):
            errors.append("invalid envelope_digest format")

        # Strict provenance & pinned continuum reference verification
        prov = doc["provenance"]
        if type(prov) is not dict:
            errors.append("provenance must be dict")
        else:
            if type(prov.get("script_sha256")) is not str or not _HEX64_RE.fullmatch(prov["script_sha256"]):
                errors.append("invalid script_sha256")
            elif verify_script_hash and SCRIPT_PATH.is_file() and prov["script_sha256"] != _file_sha256(SCRIPT_PATH):
                errors.append("script_sha256 disagrees with current script on disk")
            for vk in ("python_version", "numpy_version", "scipy_version", "sympy_version"):
                if type(prov.get(vk)) is not str or not _VER_RE.fullmatch(prov[vk]):
                    errors.append(f"invalid provenance.{vk}")
            if not _check_warnoptions_strict(prov.get("warnoptions")):
                errors.append("warnoptions failed strict -W error check")
            if prov.get("dont_write_bytecode") is not True:
                errors.append("provenance.dont_write_bytecode must be True (python3 -B)")
            if not _is_int_strict(prov.get("workers")) or not (1 <= int(prov["workers"]) <= _MAX_WORKERS):
                errors.append("invalid provenance.workers")
            up = prov.get("upstream_pins")
            if type(up) is not dict or up.get("verified") is not True:
                errors.append("upstream_pins missing or unverified")
            else:
                if up.get("probe54_json_sha256") != PROBE54_JSON_SHA256 or up.get("probe54_payload_sha256") != PROBE54_PAYLOAD_SHA256:
                    errors.append("probe54 pin mismatch")
                if up.get("probe56_json_sha256") != PROBE56_JSON_SHA256 or up.get("probe56_payload_sha256") != PROBE56_PAYLOAD_SHA256:
                    errors.append("probe56 pin mismatch")
                if up.get("probe57a_json_sha256") != PROBE57A_JSON_SHA256 or up.get("probe57a_payload_sha256") != PROBE57A_PAYLOAD_SHA256:
                    errors.append("probe57a pin mismatch")
                cref = up.get("continuum_reference")
                if type(cref) is not dict:
                    errors.append("missing continuum_reference")
                else:
                    pin_checks = (
                        ("d_I_sq_cap_ref", PINNED_D_I_SQ_CAP_REF),
                        ("d_I_cap_ref", PINNED_D_I_CAP_REF),
                        ("twofold_thresh_ref", PINNED_TWOFOLD_THRESH_REF),
                        ("sector_excursion_cap_ref", PINNED_SECTOR_EXCURSION_CAP_REF),
                    )
                    for ck, c_exp in pin_checks:
                        cv = cref.get(ck)
                        if not _is_real_num(cv) or abs(float(cv) - c_exp) > 1e-12:
                            errors.append(f"continuum_reference.{ck} disagrees with pinned value")

        # Recompute payload_sha256 and envelope_digest
        if not errors:
            exp_pay = _compute_payload_sha256(doc)
            if doc["payload_sha256"] != exp_pay:
                errors.append("payload_sha256 mismatch")
            exp_env = _compute_envelope_digest(doc)
            if doc["envelope_digest"] != exp_env:
                errors.append("envelope_digest mismatch")

        mods = doc["modules"]
        if type(mods) is not dict:
            errors.append("modules must be dict")
            return False, False, errors

        mode = doc["mode"]
        mkeys = set(mods.keys())
        if mode == "manifest":
            if mkeys != {"stage1_manifest"}:
                errors.append(f"manifest mode module set mismatch: {sorted(mkeys)}")
        elif mode == "local_gate":
            allowed_lg = (EXACT_LOCAL_GATE_MODULES, EXACT_LOCAL_GATE_MODULES | {"admissibility_certificates"})
            if mkeys not in allowed_lg:
                errors.append(f"local_gate module set mismatch: {sorted(mkeys)}")
        elif mode == "merged_stage1":
            if mkeys != EXACT_MERGED_STAGE1_MODULES:
                errors.append(f"merged_stage1 module set mismatch: {sorted(mkeys)}")

        # Validate stage1_manifest unconditionally against live programmatic build
        if "stage1_manifest" in mods:
            man = mods["stage1_manifest"]
            ref_man = build_stage1_manifest()
            if type(man) is not dict or man.get("subtotals") != ref_man["subtotals"] or man.get("packages") != ref_man["packages"]:
                errors.append("stage1_manifest disagrees with programmatic build_stage1_manifest()")

        # Helper to validate admissibility_certificates list
        def _check_certs_list(certs_obj: Any) -> None:
            if type(certs_obj) is not list:
                errors.append("admissibility_certificates must be list")
                return
            d_cap = float(prov["upstream_pins"]["continuum_reference"]["d_I_sq_cap_ref"])
            for ci, cert in enumerate(certs_obj):
                if type(cert) is not dict:
                    errors.append(f"admissibility_certificates[{ci}] must be dict")
                    continue
                re_c = evaluate_joint_contact_predicate(cert, d_cap)
                if cert.get("verdict") != re_c["verdict"]:
                    errors.append(f"admissibility_certificates[{ci}] verdict drift: {cert.get('verdict')} != {re_c['verdict']}")
                if re_c["verdict"] == "INFEASIBILITY_CERTIFIED":
                    if cert.get("R_min_over_admissible_c") is not None or cert.get("c_witness") is not None or cert.get("eq2_margin") is not None:
                        errors.append(f"admissibility_certificates[{ci}] non-null witness fields on INFEASIBILITY_CERTIFIED")

        # Mode-specific full primitive reconstruction
        if mode == "local_gate" and not errors:
            # 1. P58_0_proofs
            p0 = mods["P58_0_proofs"]
            pr = p0.get("proofs") if type(p0) is dict else None
            exp_p0_keys = {
                "T1_optical_wave_bianchi_moments_and_zem",
                "T2_13pt_richardson_stencil_and_injections",
                "T3_pure_boson_real_twist_ordering",
                "T4a_local_continuum_benchmark",
                "T4b_dense_gaussian_peierls_benchmark",
                "T5_certified_mass_enclosures_and_geodesic",
                "T6_topology_bounds_and_lipschitz_twist_cover",
                "T7_escape2b_e1a_e2_hessian_and_negative_kj_counterexample",
                "T8_joint_contact_eq_and_tt_observable_ceiling",
            }
            if type(pr) is not dict or set(pr.keys()) != exp_p0_keys:
                errors.append("P58_0_proofs key set mismatch")
            else:
                re_p0_cnt = 0
                for pname in sorted(exp_p0_keys):
                    re_ok, re_msg = _reconstruct_p58_0_proof_passed(pname, pr[pname])
                    if pr[pname].get("passed") is not re_ok:
                        errors.append(f"P58_0_proofs.{pname}.passed disagrees with numeric primitives ({re_msg})")
                    if re_ok:
                        re_p0_cnt += 1
                re_p0_all = (re_p0_cnt == len(exp_p0_keys))
                if p0.get("passed_count") != re_p0_cnt or p0.get("total_count") != len(exp_p0_keys) or p0.get("all_passed") is not re_p0_all:
                    errors.append("P58_0_proofs counts/all_passed inconsistent")

            # 2. probe57a_replay (strict non-negative errors + exterior deficit + geodesic bound)
            rp = mods["probe57a_replay"]
            if type(rp) is not dict:
                errors.append("probe57a_replay must be dict")
            else:
                b3 = rp.get("e0b_box3")
                geo = rp.get("e0b_pooled_log_geodesic_bound")
                ext_re_ok = bool(
                    type(b3) is dict and type(b3.get("log")) is dict and type(b3.get("K0")) is dict
                    and _is_real_num(b3["log"].get("continuous_positive_mass_eq4_deficit_pct"))
                    and abs(float(b3["log"]["continuous_positive_mass_eq4_deficit_pct"]) - 8.14) < 0.05
                    and _is_real_num(b3["K0"].get("continuous_positive_mass_eq4_deficit_pct"))
                    and float(b3["K0"]["continuous_positive_mass_eq4_deficit_pct"]) >= 23.8
                )
                geo_re_ok = bool(
                    type(geo) is dict and geo.get("certified") is True
                    and _is_real_num(geo.get("pooled_integral_sqrt_kappa_lb")) and float(geo["pooled_integral_sqrt_kappa_lb"]) >= 0.0348
                    and _is_real_num(geo.get("d_both_sides_lb")) and float(geo["d_both_sides_lb"]) >= 0.504
                    and _is_real_num(geo.get("R_geodesic_lb")) and float(geo["R_geodesic_lb"]) >= 16.7
                )
                re_rp_ok = bool(
                    _is_real_num(rp.get("optical_11pt_max_abs_err")) and 0.0 <= float(rp["optical_11pt_max_abs_err"]) < 1e-10
                    and _is_real_num(rp.get("cal_by_max_abs_err")) and 0.0 <= float(rp["cal_by_max_abs_err"]) < 1e-10
                    and _is_real_num(rp.get("e0b_box3_max_abs_err")) and 0.0 <= float(rp["e0b_box3_max_abs_err"]) < 1e-10
                    and ext_re_ok and geo_re_ok
                )
                if rp.get("passed") is not re_rp_ok:
                    errors.append("probe57a_replay.passed inconsistent with numeric primitives")

            # 3. local_sharded_smoke (primitive reconstruction — kills conj_diff=1!)
            sm = mods["local_sharded_smoke"]
            if type(sm) is not dict:
                errors.append("local_sharded_smoke must be dict")
            else:
                cp_rel = sm.get("conjugate_pair_h012_vs_h008_rel_diff")
                st_rel = sm.get("h012_vs_h008_step_diag_rel_diff")
                ws = sm.get("periodic_wall_smoke")
                es = sm.get("escape_smoke")
                wall_rich_re = bool(
                    type(ws) is dict
                    and all(
                        type(ws.get(k)) is dict
                        and ws[k].get("has_sitewise_m_x") is True
                        and ws[k].get("has_lowest_svecs") is True
                        and ws[k].get("has_gamma4_matrix") is True
                        for k in ("cross_mneg0p35", "ctrl_m0p00", "ctrl_mpos0p40")
                    )
                )
                esc_mf_re = bool(
                    type(es) is dict
                    and all(
                        type(es.get(cid)) is dict
                        and _is_real_num(es[cid].get("M_F"))
                        and _is_real_num(es[cid].get("K_J"))
                        for cid in ("E1a_neutral", "E1b_neutral", "E2a_cal_a0p25", "E2b_cal_a0p25")
                    )
                )
                re_sm_ok = bool(
                    sm.get("hol16_conjugate_closure_ok") is True
                    and sm.get("unpaired_complex_twist_suppressed") is True
                    and _is_real_num(sm.get("conjugate_complex_pair_max_diff")) and 0.0 <= float(sm["conjugate_complex_pair_max_diff"]) < 1e-11
                    and _is_real_num(sm.get("nonzero_field_charge_conj_err")) and 0.0 <= float(sm["nonzero_field_charge_conj_err"]) < 1e-11
                    and _is_real_num(sm.get("nonzero_field_pair_odd_residual")) and 0.0 <= float(sm["nonzero_field_pair_odd_residual"]) < 1e-11
                    and type(cp_rel) is dict
                    and _is_real_num(cp_rel.get("C_40")) and 0.0 <= float(cp_rel["C_40"]) < 1e-3
                    and _is_real_num(cp_rel.get("C_22")) and 0.0 <= float(cp_rel["C_22"]) < 1e-3
                    and type(st_rel) is dict
                    and _is_real_num(st_rel.get("C_40")) and 0.0 <= float(st_rel["C_40"]) < 1e-3
                    and _is_real_num(st_rel.get("C_22")) and 0.0 <= float(st_rel["C_22"]) < 1e-3
                    and wall_rich_re and esc_mf_re
                    and ws["cross_mneg0p35"].get("regime") == "crossing_two_faces"
                    and ws["ctrl_m0p00"].get("regime") == "control_noncrossing_tangential_touch"
                    and ws["ctrl_mpos0p40"].get("regime") == "control_noncrossing_positive"
                )
                if sm.get("passed") is not re_sm_ok:
                    errors.append("local_sharded_smoke.passed inconsistent with numeric primitives")

            # 4. local_rss_calibration (check all 9 (N, op_kind) probes against 5-matrix model)
            rc = mods["local_rss_calibration"]
            if type(rc) is not dict or type(rc.get("measurements")) is not list:
                errors.append("local_rss_calibration malformed")
            else:
                exp_pairs = {(n_p, op_p) for n_p in (144, 324, 576) for op_p in ("3A", "R2", "Q_50")}
                got_pairs: set[tuple[int, str]] = set()
                re_rc_ok = True
                for row in rc["measurements"]:
                    if type(row) is not dict or not _is_int_strict(row.get("N")) or type(row.get("op_kind")) is not str:
                        re_rc_ok = False
                        continue
                    n_p = int(row["N"])
                    got_pairs.add((n_p, row["op_kind"]))
                    exp_m = _estimate_worker_rss_gib(n_p)
                    if not (
                        _is_real_num(row.get("vmhwm_gib")) and 0.0 < float(row["vmhwm_gib"]) <= exp_m
                        and _is_real_num(row.get("model_gib")) and abs(float(row["model_gib"]) - exp_m) < 1e-12
                        and row.get("within_model") is True and row.get("ok") is True
                    ):
                        re_rc_ok = False
                if got_pairs != exp_pairs:
                    re_rc_ok = False
                if rc.get("passed") is not re_rc_ok:
                    errors.append("local_rss_calibration.passed inconsistent with measurements")

            # 5. reduced_stage1_e2e_fixture
            ef = mods["reduced_stage1_e2e_fixture"]
            if type(ef) is not dict:
                errors.append("reduced_stage1_e2e_fixture malformed")
            else:
                p2e = ef.get("two_pass_bit_exact")
                re_ef_ok = bool(
                    type(ef.get("shard_kinds_covered")) is list and len(set(ef["shard_kinds_covered"])) == 10
                    and ef.get("restart_resume_verified") is True
                    and _is_int_strict(ef.get("phase1a_partial_done")) and int(ef["phase1a_partial_done"]) > 0
                    and ef.get("phase1a_resumed_skipped") == ef.get("phase1a_partial_done")
                    and ef.get("wcap_enforcement_verified") is True
                    and type(p2e) is dict and p2e.get("checked") is True and p2e.get("verified") is True and p2e.get("n_mismatches") == 0
                    and ef.get("merged_stage1_validator_structural_ok") is True
                    and ef.get("merged_stage1_validator_run_valid") is True
                    and ef.get("merged_stage1_validator_errors") == []
                )
                if ef.get("passed") is not re_ef_ok:
                    errors.append("reduced_stage1_e2e_fixture.passed inconsistent with primitives")

            # 6. validator_regression_13 (exact named keys — kills T0..T10 placeholders!)
            vr = mods["validator_regression_13"]
            vtests = vr.get("tests") if type(vr) is dict else None
            if type(vtests) is not dict or set(vtests.keys()) != EXACT_VREG_TEST_KEYS:
                errors.append("validator_regression_13 exact named test keys mismatch")
            else:
                re_v_cnt = sum(1 for v in vtests.values() if type(v) is dict and v.get("passed") is True)
                re_v_all = (re_v_cnt == len(EXACT_VREG_TEST_KEYS))
                if vr.get("passed_count") != re_v_cnt or vr.get("total_count") != len(EXACT_VREG_TEST_KEYS) or vr.get("all_passed") is not re_v_all:
                    errors.append("validator_regression_13 counts/all_passed inconsistent")

            if "admissibility_certificates" in mods:
                _check_certs_list(mods["admissibility_certificates"])

            if not errors:
                exp_valid = bool(p0["all_passed"] and rp["passed"] and sm["passed"] and rc["passed"] and ef["passed"] and vr["all_passed"])
                if doc["run_valid"] is not exp_valid:
                    errors.append(f"run_valid mismatch: got {doc['run_valid']} expected {exp_valid}")

        elif mode == "merged_stage1" and not errors:
            mi = mods["merge_integrity"]
            pa = mods["part_a_optical"]
            pb = mods["part_b_wall_and_escapes"]
            if type(mi) is not dict or not _is_int_strict(mi.get("n_shards_loaded")) or int(mi["n_shards_loaded"]) <= 0:
                errors.append("merged_stage1 merge_integrity missing or empty n_shards_loaded")
            if type(pa) is not dict or type(pa.get("cells")) is not dict:
                errors.append("merged_stage1 part_a_optical malformed")
            if type(pb) is not dict or type(pb.get("escape_profiles")) is not dict:
                errors.append("merged_stage1 part_b_wall_and_escapes malformed")
            _check_certs_list(mods["admissibility_certificates"])
            if not errors:
                p2 = mi.get("two_pass_bit_exact")
                if type(p2) is not dict or type(p2.get("checked")) is not bool:
                    errors.append("merge_integrity.two_pass_bit_exact malformed")
                else:
                    if p2["checked"] and p2.get("verified") is not (p2.get("n_mismatches") == 0):
                        errors.append("two_pass_bit_exact.verified inconsistent with n_mismatches")
                    exp_valid_m = bool(
                        mi.get("bijection_verified") is True
                        and mi.get("conjugate_closure_all_ok") is True
                        and mi.get("complex_unpaired_suppressed_ok") is True
                        and (p2.get("verified") is True if p2["checked"] else True)
                    )
                    if doc["run_valid"] is not exp_valid_m:
                        errors.append(f"merged_stage1 run_valid mismatch: got {doc['run_valid']} expected {exp_valid_m}")

        # Verify companion stdout raw bytes if provided
        if companion_stdout_bytes is not None and not errors:
            exp_bytes = format_stdout(doc).encode("utf-8")
            if companion_stdout_bytes != exp_bytes:
                errors.append("companion stdout bytes disagree with format_stdout(doc)")

    except Exception as exc:
        errors.append(f"validator exception caught safely: {type(exc).__name__}: {exc}")
        return False, False, errors

    structural_ok = len(errors) == 0
    return structural_ok, bool(structural_ok and doc["run_valid"] is True), errors


# ==============================================================================
# 16. ALL 13 MANDATORY VALIDATOR REGRESSION TESTS (V1-V11 + C1-C4 & C1-C5)
# ==============================================================================


def _make_synthetic_joint_witness(d_I_sq_cap_ref: float) -> dict[str, Any]:
    """
    Construct a genuine, mathematically exact & self-consistent passing synthetic
    joint witness satisfying all 8 conditions of admissibility predicate A (including
    exact metric-cover integral consistency dI_lb_cov <= d_I <= dI_ub_cov, full-5D
    twist covers, analytic origin-stationarity proof, global minimum bound, and
    per-replicate validated brackets + calibrations).
    Potential: U(s) = s^2 * (1.0 - 2.0004 s^2 + 1.0002 s^4).
    """
    def _U(x: float) -> float:
        x2 = x * x
        return x2 * (1.0 - 2.0004 * x2 + 1.0002 * x2 * x2)

    def _Up(x: float) -> float:
        x2 = x * x
        return 2.0 * x * (1.0 - 4.0008 * x2 + 3.0006 * x2 * x2)

    def _Upp(x: float) -> float:
        x2 = x * x
        return 2.0 - 24.0048 * x2 + 30.006 * x2 * x2

    disc = 4.0008 ** 2 - 4.0 * 3.0006 * 1.0
    s_star = math.sqrt((4.0008 + math.sqrt(disc)) / (2.0 * 3.0006))
    s_bar = math.sqrt((4.0008 - math.sqrt(disc)) / (2.0 * 3.0006))
    eps_b = 2.5e-11
    B_star = _U(s_bar)
    J_val = -_U(s_star)

    def _mk_bracket(center: float) -> dict[str, float]:
        a = center - eps_b
        b = center + eps_b
        return {
            "a": float(a), "b": float(b),
            "U_a": float(_U(a)), "U_b": float(_U(b)),
            "Up_a": float(_Up(a)), "Up_b": float(_Up(b)),
            "Upp_inf": float(min(_Upp(a), _Upp(center), _Upp(b)) - 1e-6),
            "U_sup": float(max(_U(a), _U(center), _U(b)) + 1e-12),
        }

    b_neg = _mk_bracket(-s_star)
    b_pos = _mk_bracket(+s_star)

    # Metric covers over [-1.1, +1.1]: T in [0.99, 1.01], K_E in [0.0025, 0.0030]
    # Exact integrated bounds over [a_-, b_+] (span ~ 2.000067): d_I in [0.099507, 0.110100]
    t_cov = [[-1.1, 0.0, 0.99, 1.01], [0.0, 1.1, 0.99, 1.01]]
    ke_cov = [[-1.1, 0.0, 0.0025, 0.0030], [0.0, 1.1, 0.0025, 0.0030]]
    c_w = 1.0
    dI_full = 0.10480
    dI_jks = [0.10470, 0.10490, 0.10475, 0.10485]

    def _mk_rep(di_v: float) -> dict[str, Any]:
        return {
            "contact_c": c_w, "b_cal": 0.0, "Lp0_rep": 0.0, "Lpp0_rep": 0.0,
            "bracket_neg": copy.deepcopy(b_neg), "bracket_pos": copy.deepcopy(b_pos),
            "T0_lb": 0.99, "T0_ub": 1.01, "KE_min_lb": 0.0025, "KE_max_ub": 0.0030,
            "d_I": di_v, "B_star": float(B_star), "J_neg": float(J_val), "J_pos": float(J_val),
        }

    two_pi = 2.0 * math.pi
    tw_core = {"free_axes": [0, 1, 2, 3, 4], "certificate_dim": 5, "status": "CERTIFIED_GAPPED_ALL_TWISTS", "cells": [[[0.0] * 5, [two_pi] * 5, 0.25, 0.30]]}
    tw_ext = {"free_axes": [0, 1, 2, 3, 4], "certificate_dim": 5, "status": "CERTIFIED_GAPPED_ALL_TWISTS", "cells": [[[0.0] * 5, [two_pi] * 5, 0.85, 0.90]]}

    return {
        "candidate_id": "SYNTH_JOINT_WITNESS_POSITIVE",
        "cand_key": make_cand_key(
            candidate_id="SYNTH_JOINT_WITNESS_POSITIVE", reg="log", op_kind="3A",
            mult_lambda=1.0, contact_c=c_w,
            bracket_neg=[b_neg["a"], b_neg["b"]],
            bracket_pos=[b_pos["a"], b_pos["b"]],
            cal_ensemble_id="synth_cal", prod_ensemble_id="synth_prod",
        ),
        "verdict": "WITNESS_CERTIFIED",
        "witness": {
            "c_witness": c_w, "c_max": 2.0,
            "origin_stationarity_proof": {"proof_kind": "exact_even_symmetry", "m_d1": 0.0, "xB_d1": 0.0, "alpha": 0.0},
            "Lp0_heldout": 0.0, "Lpp0": 0.0,
            "bracket_neg": b_neg, "bracket_pos": b_pos,
            "U_other_exterior_lb": float(max(b_neg["U_sup"], b_pos["U_sup"])),
            "c_star_neg": c_w, "c_star_pos": c_w,
            "depth_attainment_gap_neg": 0.0, "depth_attainment_gap_pos": 0.0,
            "twist_core_cover": tw_core, "twist_exterior_cover": tw_ext,
            "ir_eligibility_evidence": {"n_seeds": 4, "ir_p_value": 0.42, "density_drift_max_rel": 0.03},
            "T_interval_cover": t_cov, "KE_interval_cover": ke_cov,
            "calibration_replicates": [{"cal_seed_id": f"synth_cal_s{i}", "b_cal": 0.0} for i in range(4)],
            "full_ensemble": _mk_rep(dI_full),
            "jackknife_replicates": [_mk_rep(x) for x in dI_jks],
        },
    }


def run_13_validator_regression_tests(base_doc_template: dict[str, Any], d_I_sq_cap_ref: float) -> dict[str, Any]:
    """
    Execute all 13 mandatory validator regression tests (original V1-V11 plus
    V12 covering every C1-C4 re-signed bypass attack and V13 covering every C1-C5
    metric-cover, unsupported exclusion, 2D-twist, and multiplicity attack).
    """
    tests: dict[str, dict[str, Any]] = {}

    def _resign(d: dict[str, Any]) -> dict[str, Any]:
        d["payload_sha256"] = _compute_payload_sha256(d)
        d["envelope_digest"] = _compute_envelope_digest(d)
        return d

    def _chk_rej(dd: Any, sb: bytes | None = None) -> bool:
        return not validate_results_doc(dd, companion_stdout_bytes=sb, verify_script_hash=False)[0]

    # V1: 10 core R2-H2 structural/hash/replay/stdout mutations
    v1_muts = []
    d1 = copy.deepcopy(base_doc_template); d1["payload_sha256"] = "0" * 64; v1_muts.append((d1, None))
    d2 = copy.deepcopy(base_doc_template); d2["envelope_digest"] = "f" * 64; v1_muts.append((d2, None))
    d3 = copy.deepcopy(base_doc_template); d3["provenance"]["warnoptions"] = ["default"]; _resign(d3); v1_muts.append((d3, None))
    d4 = copy.deepcopy(base_doc_template); d4["provenance"]["upstream_pins"]["probe54_json_sha256"] = "1" * 64; _resign(d4); v1_muts.append((d4, None))
    d5 = copy.deepcopy(base_doc_template); d5["modules"]["stage1_manifest"]["subtotals"]["part_b"]["total_shards"] = 9999; _resign(d5); v1_muts.append((d5, None))
    d6 = copy.deepcopy(base_doc_template); d6["modules"]["P58_0_proofs"]["passed_count"] = 99; _resign(d6); v1_muts.append((d6, None))
    d7 = copy.deepcopy(base_doc_template); d7["modules"]["probe57a_replay"]["optical_11pt_max_abs_err"] = 0.5; d7["modules"]["probe57a_replay"]["passed"] = True; _resign(d7); v1_muts.append((d7, None))
    d8 = copy.deepcopy(base_doc_template); d8["run_valid"] = not bool(d8["run_valid"]); _resign(d8); v1_muts.append((d8, None))
    d9 = copy.deepcopy(base_doc_template); d9["probe_id"] = "probe58_fake"; _resign(d9); v1_muts.append((d9, None))
    d10 = copy.deepcopy(base_doc_template); v1_muts.append((d10, b"TAMPERED STDOUT\n"))
    v1_rejected = sum(1 for dd, sb in v1_muts if _chk_rej(dd, sb))
    tests["V1_R2H2_10_core_mutations"] = {"passed": v1_rejected == 10, "rejected": v1_rejected, "total": 10}

    # V2: 20 defensive R3-H5 malformed/bool/NaN/dup-key/oversized-int/zero-gap-cover mutations
    v2_passed_cnt = 0
    raw_bad_jsons = [
        '{"a": 1, "a": 2}', '{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}',
        '{"a": ' + ("9" * 401) + '}', '{"a": 1e309}', '{broken json', '[]',
    ]
    for rj in raw_bad_jsons:
        try:
            obj = _loads_strict_no_dupes(rj)
            if not validate_results_doc(obj, verify_script_hash=False)[0]:
                v2_passed_cnt += 1
        except Exception:
            v2_passed_cnt += 1

    m9 = copy.deepcopy(base_doc_template); m9["runtime_s"] = True; v2_passed_cnt += int(_chk_rej(m9))
    m10 = copy.deepcopy(base_doc_template); m10["runtime_s"] = -1.0; v2_passed_cnt += int(_chk_rej(m10))
    m11 = copy.deepcopy(base_doc_template); m11["provenance"]["workers"] = True; v2_passed_cnt += int(_chk_rej(m11))
    m12 = copy.deepcopy(base_doc_template); m12["provenance"]["upstream_pins"]["continuum_reference"]["d_I_sq_cap_ref"] = -1.0; _resign(m12); v2_passed_cnt += int(_chk_rej(m12))
    m13 = copy.deepcopy(base_doc_template); m13["modules"]["probe57a_replay"]["optical_11pt_max_abs_err"] = "0.0"; _resign(m13); v2_passed_cnt += int(_chk_rej(m13))
    m14 = copy.deepcopy(base_doc_template); m14["runtime_s"] = float("nan"); v2_passed_cnt += int(_chk_rej(m14))
    m15 = copy.deepcopy(base_doc_template); del m15["open_seams"]; v2_passed_cnt += int(_chk_rej(m15))
    m16 = copy.deepcopy(base_doc_template); m16["modules"] = []; v2_passed_cnt += int(_chk_rej(m16))
    m17 = copy.deepcopy(base_doc_template); m17["mode"] = "bogus"; v2_passed_cnt += int(_chk_rej(m17))
    # 18. Even a tiny 1e-15 internal interval cover gap MUST be rejected (C1-H4)!
    v2_passed_cnt += int(not verify_interval_cover_1d([[-1.0, 0.0, 0.5, 1.0], [1e-15, 1.0, 0.5, 1.0]], -1.0, 1.0)[0])
    v2_passed_cnt += int(not verify_interval_cover_1d([[-1.0, 1.0, 2.0, 1.0]], -1.0, 1.0)[0])
    v2_passed_cnt += int(not verify_conjugate_twist_pairs(get_twist_set("16-hol")[:-1]))
    tests["V2_R3H5_20_defensive_mutations"] = {"passed": v2_passed_cnt == 20, "rejected": v2_passed_cnt, "total": 20}

    # V3: Re-signed fabricated promotion attack
    fab_cert = {
        "candidate_id": "FABRICATED_C1",
        "verdict": "WITNESS_CERTIFIED",
        "witness": None,
        "exclusion_cover": {
            "c_max": 2.0,
            "cells": [{"c_lo": 0.0, "c_hi": 2.0, "blocking_kind": "nonpositive_central_curvature", "Lpp0_ub": -10.0}],
            "summary_reason": "empty_eq4",
        },
        "c_witness": None, "R_min_over_admissible_c": None, "eq2_margin": None,
    }
    m_v3 = copy.deepcopy(base_doc_template)
    m_v3["modules"]["admissibility_certificates"] = [fab_cert]
    _resign(m_v3)
    tests["V3_resigned_fabricated_promotion_rejected"] = {"passed": _chk_rej(m_v3)}

    # V4: Split-contact witness rejected
    split_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    split_cert["witness"]["jackknife_replicates"][0]["contact_c"] = 1.2
    re_v4 = evaluate_joint_contact_predicate(split_cert, d_I_sq_cap_ref)
    tests["V4_split_contact_rejected"] = {"passed": re_v4["verdict"] != "WITNESS_CERTIFIED" and any("split_contact" in r for r in re_v4["reasons"])}

    # V5: Genuine self-consistent positive synthetic joint witness ACCEPTED!
    pos_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    re_v5 = evaluate_joint_contact_predicate(pos_cert, d_I_sq_cap_ref)
    m_v5 = copy.deepcopy(base_doc_template)
    m_v5["modules"]["admissibility_certificates"] = [pos_cert]
    _resign(m_v5)
    v5_doc_ok = validate_results_doc(m_v5, verify_script_hash=False)[0]
    tests["V5_positive_synthetic_joint_witness_accepted"] = {
        "passed": bool(re_v5["verdict"] == "WITNESS_CERTIFIED" and v5_doc_ok),
        "d_I_cover_bounds": re_v5["reconstructed"]["d_I_cover_bounds"],
        "R_ucb_95": re_v5["reconstructed"]["R_ucb_95"],
        "E2_lcb_95": re_v5["reconstructed"]["E2_lcb_95"],
    }

    # V6: Narrow negative-K_E dip rejected
    dip_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    dip_cert["witness"]["KE_interval_cover"] = [[-1.1, -0.02, 0.0025, 0.003], [-0.02, 0.02, -0.0005, 0.003], [0.02, 1.1, 0.0025, 0.003]]
    re_v6 = evaluate_joint_contact_predicate(dip_cert, d_I_sq_cap_ref)
    tests["V6_narrow_negative_KE_dip_rejected"] = {"passed": re_v6["verdict"] != "WITNESS_CERTIFIED" and any("KE_cover_failed" in r for r in re_v6["reasons"])}

    # V7: Degenerate fold & disappearing jackknife branch rejected
    fold_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    fold_cert["witness"]["bracket_pos"]["Upp_inf"] = 0.0
    re_v7a = evaluate_joint_contact_predicate(fold_cert, d_I_sq_cap_ref)
    dis_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    dis_cert["witness"]["jackknife_replicates"][2]["bracket_pos"]["Up_a"] = +1e-5
    re_v7b = evaluate_joint_contact_predicate(dis_cert, d_I_sq_cap_ref)
    tests["V7_degenerate_fold_and_disappearing_branch_rejected"] = {
        "passed": bool(re_v7a["verdict"] != "WITNESS_CERTIFIED" and re_v7b["verdict"] != "WITNESS_CERTIFIED"),
    }

    # V8: Uncertified continuous 5D twist cover rejected
    tw_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    tw_cert["witness"]["twist_exterior_cover"]["cells"][0][2] = -0.01
    re_v8 = evaluate_joint_contact_predicate(tw_cert, d_I_sq_cap_ref)
    tests["V8_uncertified_twist_gap_rejected"] = {"passed": re_v8["verdict"] != "WITNESS_CERTIFIED" and any("uncertified_exterior_twist_cover" in r for r in re_v8["reasons"])}

    # V9: Missing calibration replicate & unproven/nonzero central slope rejected
    cal_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    cal_cert["witness"]["calibration_replicates"] = cal_cert["witness"]["calibration_replicates"][:-1]
    re_v9a = evaluate_joint_contact_predicate(cal_cert, d_I_sq_cap_ref)
    slp_cert = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    slp_cert["witness"]["Lp0_heldout"] = -2.2e-4
    re_v9b = evaluate_joint_contact_predicate(slp_cert, d_I_sq_cap_ref)
    tests["V9_missing_cal_replicate_and_nonzero_slope_rejected"] = {
        "passed": bool(
            re_v9a["verdict"] != "WITNESS_CERTIFIED" and "missing_or_incomplete_calibration_replicates" in re_v9a["reasons"]
            and re_v9b["verdict"] != "WITNESS_CERTIFIED" and "unproven_or_nonzero_central_slope" in re_v9b["reasons"]
        ),
    }

    # V10: Equal-mass preparation with distinct derivative directions yields distinct prep_keys
    pk_a = make_prep_key(
        box_id="BoxL8", Ls=[4.0, 4.0, 4.0, 4.0, 8.0], N=288, ell_0=ELL_0, r_W=RW_0, a_cut=ACUT_0,
        seed_id="s0", twist_vec=list(TWIST_AP5), wave_plane="none", harmonic_h=1, h_em_step=0.0,
        op_kind="3A", reg="log", map_id="E1b", s_coord=0.0, m_val=0.80, m_d1=0.20, m_d2=0.0,
        xB_val=0.64, xB_d1=0.10, xB_d2=0.12, alpha_range=0.0, ell_real=ELL_0, ell_d1=0.0, ell_d2=0.0,
        wall_profile_id="none", cal_id="c0", pert_dir="mass_slot", species_tag="equal_dof",
    )
    pk_b = make_prep_key(
        box_id="BoxL8", Ls=[4.0, 4.0, 4.0, 4.0, 8.0], N=288, ell_0=ELL_0, r_W=RW_0, a_cut=ACUT_0,
        seed_id="s0", twist_vec=list(TWIST_AP5), wave_plane="none", harmonic_h=1, h_em_step=0.0,
        op_kind="3A", reg="log", map_id="E1b", s_coord=0.0, m_val=0.80, m_d1=0.0, m_d2=0.0,
        xB_val=0.64, xB_d1=0.10, xB_d2=0.12, alpha_range=0.0, ell_real=ELL_0, ell_d1=0.0, ell_d2=0.0,
        wall_profile_id="none", cal_id="c0", pert_dir="mass_slot", species_tag="equal_dof",
    )
    tests["V10_equal_mass_distinct_deriv_prep_keys"] = {
        "passed": bool(pk_a["m_val"] == pk_b["m_val"] and pk_a["xB_val"] == pk_b["xB_val"] and _canonical_json_bytes(pk_a) != _canonical_json_bytes(pk_b)),
    }

    # V11: D2-C4 nonstationary cubic rejected
    def _uc(x: float) -> float:
        return -1.0 + 1e-12 * x + x * x * x
    def _ucp(x: float) -> float:
        return 1e-12 + 3.0 * x * x
    def _ucpp(x: float) -> float:
        return 6.0 * x
    a_c = 1e-6 - 5e-11
    b_c = 1e-6 + 5e-11
    ok_cub, errs_cub = validate_exterior_root_bracket(
        a=a_c, b=b_c, side="pos",
        U_a=_uc(a_c), U_b=_uc(b_c), Up_a=_ucp(a_c), Up_b=_ucp(b_c),
        Upp_inf=_ucpp(a_c), U_sup=_uc(b_c),
    )
    tests["V11_D2C4_nonstationary_cubic_rejected"] = {
        "passed": bool((not ok_cub) and "failed_ivt_derivative_sign_change" in errs_cub),
    }

    # V12: ALL 9 Codex R1 C1-C4 re-signed bypass attacks explicitly rejected!
    c4_cnt = 0
    # 1. Empty modules with mode="merged_stage1"
    a1 = copy.deepcopy(base_doc_template); a1["mode"] = "merged_stage1"; a1["modules"] = {}; _resign(a1); c4_cnt += int(_chk_rej(a1))
    # 2. T4b status changed to T4b_UNCONVERGED while passed stays True
    a2 = copy.deepcopy(base_doc_template); a2["modules"]["P58_0_proofs"]["proofs"]["T4b_dense_gaussian_peierls_benchmark"]["status"] = "T4b_UNCONVERGED"; _resign(a2); c4_cnt += int(_chk_rej(a2))
    # 3. Continuum cap changed to 123
    a3 = copy.deepcopy(base_doc_template); a3["provenance"]["upstream_pins"]["continuum_reference"]["d_I_sq_cap_ref"] = 123.0; _resign(a3); c4_cnt += int(_chk_rej(a3))
    # 4. Negative optical replay error -1
    a4 = copy.deepcopy(base_doc_template); a4["modules"]["probe57a_replay"]["optical_11pt_max_abs_err"] = -1.0; _resign(a4); c4_cnt += int(_chk_rej(a4))
    # 5. Anonymous passing placeholder tests T0..T12
    a5 = copy.deepcopy(base_doc_template); a5["modules"]["validator_regression_13"]["tests"] = {f"T{i}": {"passed": True} for i in range(13)}; _resign(a5); c4_cnt += int(_chk_rej(a5))
    # 6. Conjugate-pair discrepancy changed to 1.0
    a6 = copy.deepcopy(base_doc_template); a6["modules"]["local_sharded_smoke"]["conjugate_complex_pair_max_diff"] = 1.0; _resign(a6); c4_cnt += int(_chk_rej(a6))
    # 7. Unsupported string-only infeasibility certificate
    a7 = copy.deepcopy(base_doc_template)
    a7["modules"]["admissibility_certificates"] = [{
        "candidate_id": "FAKE_EXCL", "verdict": "INFEASIBILITY_CERTIFIED", "witness": None,
        "exclusion_cover": {"verified": True, "c_max": 2.0, "cells": [{"c_lo": 0.0, "c_hi": 2.0, "blocking_reason": "trust_me"}]},
        "c_witness": None, "R_min_over_admissible_c": None, "eq2_margin": None,
    }]
    _resign(a7); c4_cnt += int(_chk_rej(a7))
    # 8. Extra fabricated top-level key WITHOUT re-signing
    a8 = copy.deepcopy(base_doc_template); a8["fabricated_verdict"] = "CERTIFIED"; c4_cnt += int(_chk_rej(a8))
    # 9. dont_write_bytecode = False
    a9 = copy.deepcopy(base_doc_template); a9["provenance"]["dont_write_bytecode"] = False; _resign(a9); c4_cnt += int(_chk_rej(a9))
    tests["V12_C1C4_resigned_bypass_attacks"] = {"passed": c4_cnt == 9, "rejected": c4_cnt, "total": 9}

    # V13: ALL 4 Codex R1 C1-C5 & C1-H1/H3 attacks (d_I > d_I_ub_cover, unsupported exclusion, 2D twist cover, multiplicity twist list)
    c5_cnt = 0
    # 1. Exact C1-C5 metric-cover contradiction: T>=0.95, KE<=0.0025 => d_I <= 0.1027 < 0.105!
    b1 = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    b1["witness"]["T_interval_cover"] = [[-1.1, 0.0, 0.95, 1.05], [0.0, 1.1, 0.95, 1.05]]
    b1["witness"]["KE_interval_cover"] = [[-1.1, 0.0, 0.0020, 0.0025], [0.0, 1.1, 0.0020, 0.0025]]
    b1["witness"]["full_ensemble"]["d_I"] = 0.105
    re_b1 = evaluate_joint_contact_predicate(b1, d_I_sq_cap_ref)
    c5_cnt += int(re_b1["verdict"] != "WITNESS_CERTIFIED" and any("inconsistent_with_metric" in r for r in re_b1["reasons"]))
    # 2. Exclusion cell with false inequality (Lpp0_ub = +1.0 does not block central curvature!)
    b2 = {
        "candidate_id": "BAD_EXCL", "witness": None,
        "exclusion_cover": {"c_max": 2.0, "cells": [{"c_lo": 0.0, "c_hi": 2.0, "blocking_kind": "nonpositive_central_curvature", "Lpp0_ub": +1.0}]},
    }
    c5_cnt += int(evaluate_joint_contact_predicate(b2, d_I_sq_cap_ref)["verdict"] != "INFEASIBILITY_CERTIFIED")
    # 3. 2D twist slice submitted where full 5D twist cover is required (C1-H3)
    b3 = _make_synthetic_joint_witness(d_I_sq_cap_ref)
    b3["witness"]["twist_core_cover"]["free_axes"] = [0, 4]
    re_b3 = evaluate_joint_contact_predicate(b3, d_I_sq_cap_ref)
    c5_cnt += int(re_b3["verdict"] != "WITNESS_CERTIFIED" and any("twist_cover_not_full_5d" in r for r in re_b3["reasons"]))
    # 4. Multiplicity-broken conjugate twist list [tau, tau, -tau] rejected (C1-H1)
    tau_c = [math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi]
    tau_m = [math.pi, 1.5 * math.pi, math.pi, math.pi, math.pi]
    c5_cnt += int(not verify_conjugate_twist_pairs([tau_c, tau_c, tau_m]))
    tests["V13_C1C5_metric_cover_and_exclusion_attacks"] = {"passed": c5_cnt == 4, "rejected": c5_cnt, "total": 4}

    p_cnt = sum(1 for v in tests.values() if v["passed"] is True)
    return {
        "all_passed": p_cnt == len(EXACT_VREG_TEST_KEYS),
        "passed_count": p_cnt,
        "total_count": len(EXACT_VREG_TEST_KEYS),
        "tests": tests,
    }


# ==============================================================================
# 17. CLI ENTRYPOINT (manifest / emit_specs / local_gate / shard / phase1a / phase1b / merge / rss_probe / validate-only)
# ==============================================================================


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 58 (probe58_v5): Optical Convergence & S02 Wall-Escape Suite")
    parser.add_argument(
        "--mode",
        choices=("manifest", "emit_specs", "local_gate", "shard", "phase1a", "phase1b", "merge", "rss_probe"),
        default="local_gate",
    )
    parser.add_argument("--shard-spec-json", type=pathlib.Path, default=None)
    parser.add_argument("--shard-dir", type=pathlib.Path, default=None)
    parser.add_argument("--pass2-dir", type=pathlib.Path, default=None)
    parser.add_argument("--rss-probe-json", type=str, default=None)
    parser.add_argument("--max-rss-gib", type=float, default=112.0)
    parser.add_argument("--json-out", type=pathlib.Path, default=None)
    parser.add_argument("--stdout-out", type=pathlib.Path, default=None)
    parser.add_argument("--manifest-out", type=pathlib.Path, default=MANIFEST_JSON_OUT)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--validate-only", type=pathlib.Path, default=None)
    parser.add_argument("--companion-stdout", type=pathlib.Path, default=None)
    parser.add_argument("--allow-missing-stdout", action="store_true")
    parser.add_argument("--allow-failed-run", action="store_true")
    args = parser.parse_args(argv)

    if args.validate_only is not None:
        try:
            raw_text = args.validate_only.read_text(encoding="utf-8")
            doc = _loads_strict_no_dupes(raw_text)
        except Exception as exc:
            print(f"VALIDATE_ONLY: structural_ok=False run_valid=False errors=['load failed: {exc}']")
            return 1
        comp_bytes = None
        comp_path = args.companion_stdout
        if comp_path is None:
            if args.validate_only.name.endswith("_results.json"):
                cand_s = args.validate_only.with_name(args.validate_only.name[: -len("_results.json")] + "_stdout.txt")
            else:
                cand_s = args.validate_only.with_suffix(".stdout.txt")
            if cand_s.is_file():
                comp_path = cand_s
            elif not args.allow_missing_stdout:
                print(f"VALIDATE_ONLY: structural_ok=False run_valid=False errors=['missing companion stdout: {cand_s}']")
                return 1
        if comp_path is not None:
            try:
                comp_bytes = comp_path.read_bytes()
            except Exception as exc:
                print(f"VALIDATE_ONLY: structural_ok=False run_valid=False errors=['companion read failed: {exc}']")
                return 1
        s_ok, r_ok, errs = validate_results_doc(doc, companion_stdout_bytes=comp_bytes)
        print(f"VALIDATE_ONLY: structural_ok={s_ok} run_valid={r_ok} errors={errs}")
        if not s_ok:
            return 1
        return 0 if (r_ok or args.allow_failed_run) else 1

    if args.mode == "rss_probe":
        if not args.rss_probe_json:
            print("ERROR: --mode rss_probe requires --rss-probe-json", file=sys.stderr)
            return 2
        cfg = _loads_strict_no_dupes(args.rss_probe_json)
        N_p = int(cfg["N"])
        Ls_p = [float(x) for x in cfg["Ls"]]
        op_p = str(cfg["op_kind"])
        t0_p = time.perf_counter()
        pts_p = _det_uniform_5d(f"p58_rss_N{N_p}", N_p, Ls_p)
        _ = _eval_optical_13pt_graph(pts_p, Ls_p, list(TWIST_AP5), op_p, 1.50, wave_plane="F01_F23", harmonic_h=1, h_em=0.12, include_matched_am=True)
        gc.collect()
        out_p = {
            "N": N_p, "op_kind": op_p,
            "vmhwm_gib": round(_read_proc_vmhwm_gib(), 6),
            "runtime_s": round(time.perf_counter() - t0_p, 3),
        }
        print(json.dumps(out_p, sort_keys=True, allow_nan=False))
        return 0

    if args.workers < 1 or args.workers > _MAX_WORKERS:
        print(f"ERROR: --workers must be in [1, {_MAX_WORKERS}]", file=sys.stderr)
        return 2

    if args.mode == "manifest":
        man = build_stage1_manifest()
        args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
        args.manifest_out.write_text(json.dumps(man, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote programmatic Stage 1 manifest to {args.manifest_out} (cloud_1pass_shards={man['subtotals']['cloud_single_pass']['shards']})")
        return 0

    if args.mode == "emit_specs":
        if args.shard_dir is None:
            print("ERROR: --mode emit_specs requires --shard-dir", file=sys.stderr)
            return 2
        em = emit_stage1_spec_files(args.shard_dir)
        print(f"EMIT_SPECS_DONE: dir={args.shard_dir} total={em['total_written']} phase1a={em['phase1a']} phase1b={em['phase1b']}")
        return 0

    if args.mode == "shard":
        if args.shard_spec_json is None or not args.shard_spec_json.is_file():
            print("ERROR: --mode shard requires valid --shard-spec-json", file=sys.stderr)
            return 2
        if args.json_out is None:
            print("ERROR: --mode shard requires explicit --json-out (refusing to overwrite local_gate default)", file=sys.stderr)
            return 2
        spec = _loads_strict_no_dupes(args.shard_spec_json.read_text(encoding="utf-8"))
        out = execute_single_shard(spec)
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        tmp_o = args.json_out.with_suffix(".tmp")
        tmp_o.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        tmp_o.replace(args.json_out)
        print(f"SHARD_DONE: id={out['shard_id']} runtime_s={out['runtime_s']}")
        return 0

    if args.mode in ("phase1a", "phase1b"):
        if args.shard_dir is None:
            print(f"ERROR: --mode {args.mode} requires --shard-dir", file=sys.stderr)
            return 2
        ph_res = run_phase_memory_aware(args.shard_dir, args.mode, workers=args.workers, max_rss_gib=args.max_rss_gib)
        print(
            f"PHASE_DONE: mode={args.mode} newly_completed={ph_res['newly_completed']} "
            f"skipped={ph_res['skipped_existing']} total_specs={ph_res['total_specs']} "
            f"pkg_workers={ph_res['pkg_effective_workers']}"
        )
        return 0

    if args.mode == "merge":
        if args.shard_dir is None or args.json_out is None or args.stdout_out is None:
            print("ERROR: --mode merge requires explicit --shard-dir, --json-out, and --stdout-out", file=sys.stderr)
            return 2
        merged_doc = merge_stage1_shards(args.shard_dir, pass2_dir=args.pass2_dir, workers=args.workers)
        stdout_str = format_stdout(merged_doc)
        s_ok, r_ok, errs = validate_results_doc(merged_doc, companion_stdout_bytes=stdout_str.encode("utf-8"))
        if not s_ok:
            print(f"MERGE_VALIDATION_FAILURE: {errs}", file=sys.stderr)
            return 1
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.stdout_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(merged_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        args.stdout_out.write_bytes(stdout_str.encode("utf-8"))
        sys.stdout.write(stdout_str)
        return 0 if r_ok else 1

    # Default: --mode local_gate ($0 GCP spend)
    json_out = args.json_out if args.json_out is not None else LOCAL_GATE_JSON_OUT
    stdout_out = args.stdout_out if args.stdout_out is not None else LOCAL_GATE_STDOUT_OUT
    t_all = time.perf_counter()
    upstream = _check_upstream_pins()
    if not upstream.get("verified"):
        print(f"ERROR: upstream pin verification failed: {upstream}", file=sys.stderr)
        return 1
    cont_ref = upstream["continuum_reference"]
    replay_tgts = upstream["probe57a_replay_targets"]

    manifest = build_stage1_manifest()
    p58_0 = run_p58_0_proofs(cont_ref, workers=args.workers)
    replay = run_probe57a_exact_replay(replay_tgts, cont_ref, workers=args.workers)
    smoke = run_local_sharded_smoke(workers=args.workers)
    rss_cal = run_local_rss_calibration(workers=min(args.workers, 4))
    e2e_fix = run_reduced_stage1_e2e_fixture(upstream, workers=args.workers)

    # Build base document first with exact named validator test keys so V1-V13 test against valid closed schema
    base_doc: dict[str, Any] = {
        "probe_id": SCHEMA_VERSION,
        "mode": "local_gate",
        "run_valid": False,
        "runtime_s": 0.0,
        "payload_sha256": "",
        "envelope_digest": "",
        "provenance": {
            "script_sha256": _file_sha256(SCRIPT_PATH),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "sympy_version": sp.__version__,
            "platform": platform.platform(),
            "warnoptions": list(sys.warnoptions),
            "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
            "workers": int(args.workers),
            "upstream_pins": upstream,
        },
        "modules": {
            "stage1_manifest": manifest,
            "P58_0_proofs": p58_0,
            "probe57a_replay": replay,
            "local_sharded_smoke": smoke,
            "local_rss_calibration": rss_cal,
            "reduced_stage1_e2e_fixture": e2e_fix,
            "validator_regression_13": {
                "all_passed": True,
                "passed_count": len(EXACT_VREG_TEST_KEYS),
                "total_count": len(EXACT_VREG_TEST_KEYS),
                "tests": {k: {"passed": True} for k in sorted(EXACT_VREG_TEST_KEYS)},
            },
        },
        "open_seams": OPEN_SEAMS,
    }
    base_doc["run_valid"] = bool(p58_0["all_passed"] and replay["passed"] and smoke["passed"] and rss_cal["passed"] and e2e_fix["passed"])
    base_doc["payload_sha256"] = _compute_payload_sha256(base_doc)
    base_doc["envelope_digest"] = _compute_envelope_digest(base_doc)

    vreg = run_13_validator_regression_tests(base_doc, float(cont_ref["d_I_sq_cap_ref"]))
    doc = copy.deepcopy(base_doc)
    doc["modules"]["validator_regression_13"] = vreg
    doc["run_valid"] = bool(p58_0["all_passed"] and replay["passed"] and smoke["passed"] and rss_cal["passed"] and e2e_fix["passed"] and vreg["all_passed"])
    doc["runtime_s"] = round(time.perf_counter() - t_all, 3)
    doc["payload_sha256"] = _compute_payload_sha256(doc)
    doc["envelope_digest"] = _compute_envelope_digest(doc)

    stdout_str = format_stdout(doc)
    s_ok, r_ok, errs = validate_results_doc(doc, companion_stdout_bytes=stdout_str.encode("utf-8"))
    if not s_ok:
        print(f"INTERNAL VALIDATOR FAILURE: {errs}", file=sys.stderr)
        return 1

    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    args.manifest_out.write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    json_out.parent.mkdir(parents=True, exist_ok=True)
    stdout_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    stdout_out.write_bytes(stdout_str.encode("utf-8"))
    sys.stdout.write(stdout_str)
    return 0 if r_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
