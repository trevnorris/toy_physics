#!/usr/bin/env python3
"""
Probe 58H-3 (`probe58h3_v1`) — Disordered Voronoi VR2 Operator-Intervention Diagnostic:
Stage 1 Withheld-Seed Scalar-Size (B vs K) Replication & Stage 2 Spinor Sigma = C_s + C_W
Amplitude Decomposition at s = 0 with Ordered D_5 Exact-Additivity Control.

Scientific scope & origin:
  Follows GPT Pro's independent review of Probe 58H-2B (`312621b33`, `Probe58H2B_review.md`).
  Uses ONLY saved fractional coordinates from the committed Probe 58H-2B archive (`af71e499...`,
  verified against its pinned manifest `23271a92...`) and rebuilds physical 5D Voronoi meshes
  through the immutable `probe58_optics_engine.py` (`6f2e0d91...`). Elongated Probe 58H-2C,
  walls, new species, P57B, and E06-2 remain held.

  - Stage 1 (all 8 N=576 seeds = 48 physical meshes, explicitly segregating pilot (0, 4),
    GPT confirmation (1, 5), withheld replication pair 1 (2, 6), and withheld replication
    pair 2 (3, 7)): compares scalar-size N x N orbital `B + W^2` and spin-trace `K + W^2`
    against first-principles smooth orbital references and archived full VR2 (`K0_fixed`).
    Tests prespecified directional sign predictions:
      * scaled fresh: D_B = (-, +), D_K = (+, -)
      * scaled raw  : D_K = (-, +)
      * fixed       : D_B misses smooth orbital (+, -) on both raw and fresh.

  - Stage 2 (gated on Stage 1 withheld pairs (2, 6) and (3, 7) replicating):
    Decomposes Q = H^dagger H = (K + W^2) x I_4 + C_s + C_W, where
      C_s = -sum_{mu < nu} [D_mu, D_nu] x (Gamma_mu Gamma_nu)   (spin-curvature commutator)
      C_W = [W x I_4, sum_mu D_mu x Gamma_mu]                   (Wilson-gradient commutator)
    at s = 0 on:
      * Ordered D_5 Voronoi control (M = 4, N = 512, 10,240 faces), requiring exact additivity
        R_nonadd = Z_full - Z_{C_s} - Z_{C_W} + Z_K = 0 and matching independent Bloch D_5;
      * Primary disordered pair: p58_vision_s0 (raw + fresh_box_32, N = 576, s = 0);
      * Second disordered seed: p58_haa_fresh_s0 (raw + fresh_box_32, N = 576, s = 0);
    evaluating BOTH K-base (`K`, `K+C_s`, `K+C_W`, `Full`) AND B-base (`B`, `B+C_s`, `B+C_W`,
    `B+Sigma`), checking strict positivity (recording any nonpositive modified spectrum as
    `INDEFINITE_FAILED_DIAGNOSTIC` without projecting eigenvalues).

  - Controls (C1-C5, paired PASS + MUST-FAIL across operators):
      C1: Algebraic split identity Q_d == (K_d + (W^2)_d)xI_4 + C_{s,d} + C_{W,d}, Hermiticity,
          spin-tracelessness, and B chain-rule vs direct Hessian parity.
      C2: Direct finite-field Richardson FD check on N=144 disordered (raw & fresh, fixed &
          scaled ell_W) and ordered D_5 (M=2, N=16) across all positive operators + evenness.
      C3: Exact U(1) pure-gauge invariance (analytic & eigenvalue) vs MUST-FAIL broken midpoint.
      C4: Proper 1 <-> 3 quarter-turn rotation symmetry on strained N=144 (s = +/-0.05).
      C5: Ordered D_5 (M=4, N=512) Halfspace/ConvexHull face-weight audit, zero-field
          commutativity, Bloch parity, and exact K-base & B-base additivity.

  - Hardening (incorporating all Probe 58H-2B R2 findings):
      Zero AST Assert nodes; zero direct RNG; strict NaN-before-max on every operand; non-null
      manifest enforcement when supplied; structured exit code 2 on malformed JSON before tamper
      suite; per-case control tuple coverage; seed provenance & uniqueness checks; and replay
      receipts binding archive, manifest, script, engine, upstream, and state digests.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import copy
import hashlib
import importlib.util
import json
import math
import os
import pathlib
import sys
import time
from itertools import product
from typing import Any

import numpy as np
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.special as sp
from scipy.spatial import ConvexHull, HalfspaceIntersection

SCRIPT_VERSION = "probe58h3_v1"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
GATES_DIR = REPO_ROOT / "research" / "substructure_gates"

DEFAULT_ENGINE_PATH = GATES_DIR / "utils" / "probe58_optics_engine.py"
DEFAULT_UPSTREAM_RESULTS_PATH = GATES_DIR / "results" / "probe58h2b_resolution_screen_results.json"
DEFAULT_UPSTREAM_MANIFEST_PATH = GATES_DIR / "results" / "probe58h2b_resolution_screen_manifest.json"
DEFAULT_RESULTS_OUT = GATES_DIR / "results" / "probe58h3_operator_intervention_results.json"
DEFAULT_MANIFEST_OUT = GATES_DIR / "results" / "probe58h3_operator_intervention_manifest.json"
DEFAULT_STDOUT_OUT = GATES_DIR / "results" / "probe58h3_operator_intervention_stdout.txt"

PINNED_ENGINE_SHA256 = "6f2e0d91f6d25a668f5b5305a8d42504a506395ea95346611ed10dd74511d5b5"
PINNED_UPSTREAM_RESULTS_FILE_SHA256 = "fb875f15144c0c383ae9a153edabb7f80e0751d93bc0003a97bcee5ed72becda"
PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256 = "af71e4993e3f503ebc3d2169d9acacd0b6f00c9e738800901ccc66954fbbc97f"
PINNED_UPSTREAM_MANIFEST_FILE_SHA256 = "eba9757c3e83401a22623443d6208ad0c7c56cf9a8446828e342265f355585f1"
PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256 = "23271a925930c07a14cbd20a66db0414661410ec91a0698072c7a16c02e6fb60"

# Frozen physical constants (inherited unchanged from Probe 58H-2B)
L_BOX = 4.0
VOL_5D = L_BOX ** 5  # 1024.0
Q_WAVE = 2.0 * math.pi / L_BOX  # pi / 2
M_VAL = 0.25
A_CUT = 0.60
R_W = 0.75
ELL_W_FIXED = 0.65
ELL_W_SCALED_576 = ELL_W_FIXED * ((144.0 / 576.0) ** 0.2)
STRAIN_D = 0.05
STRAINS = (-0.05, 0.0, 0.05)
STRAIN_KEYS = ("-0.050", "+0.000", "+0.050")
TWISTS = ("001", "111")
BRANCHES = ("fixed", "scaled")
PREPS = ("raw", "fresh_box_32")

ALL_SEEDS = (
    "p58_vision_s0",
    "p58_vision_s1",
    "p58_vision_s2",
    "p58_vision_s3",
    "p58_haa_fresh_s0",
    "p58_haa_fresh_s1",
    "p58_haa_fresh_s2",
    "p58_haa_fresh_s3",
)
SEED_INDEX_MAP = {s: idx for idx, s in enumerate(ALL_SEEDS)}
SEED_GROUPS = {
    "pilot_pair_0_4": ("p58_vision_s0", "p58_haa_fresh_s0"),
    "gpt_confirm_pair_1_5": ("p58_vision_s1", "p58_haa_fresh_s1"),
    "withheld_pair_2_6": ("p58_vision_s2", "p58_haa_fresh_s2"),
    "withheld_pair_3_7": ("p58_vision_s3", "p58_haa_fresh_s3"),
    "all_withheld_2_3_6_7": ("p58_vision_s2", "p58_vision_s3", "p58_haa_fresh_s2", "p58_haa_fresh_s3"),
    "archived_4": ("p58_vision_s0", "p58_vision_s1", "p58_vision_s2", "p58_vision_s3"),
    "fresh_4": ("p58_haa_fresh_s0", "p58_haa_fresh_s1", "p58_haa_fresh_s2", "p58_haa_fresh_s3"),
    "all_8": ALL_SEEDS,
}
STAGE2_DISORDERED_SEEDS = ("p58_vision_s0", "p58_haa_fresh_s0")

STAGE2_K_OPS = ("K", "K_Cs", "K_CW", "Full")
STAGE2_B_OPS = ("B", "B_Cs", "B_CW", "B_Sigma")
STAGE2_ALL_OPS = STAGE2_K_OPS + STAGE2_B_OPS
CONTROL_ALL_OPS = ("bos",) + STAGE2_B_OPS + STAGE2_K_OPS

# 5D Euclidean Hermitian Clifford matrices matching probe58_optics_engine.py
_I2 = np.eye(2, dtype=np.complex128)
_SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_SY = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
GAM5 = tuple(
    arr.copy()
    for arr in (
        np.kron(_SX, _I2),
        np.kron(_SY, _I2),
        np.kron(_SZ, _SX),
        np.kron(_SZ, _SY),
        np.kron(_SZ, _SZ),
    )
)
for _g in GAM5:
    _g.setflags(write=False)

GAM_PAIRS = tuple(
    (mu, nu, (GAM5[mu] @ GAM5[nu]).copy())
    for mu in range(5)
    for nu in range(mu + 1, 5)
)
for _, _, _gp in GAM_PAIRS:
    _gp.setflags(write=False)


# ---------------------------------------------------------------------------
# Section 1: Strict validation, finite-before-reduction, and digest helpers
# ---------------------------------------------------------------------------

def _is_strict_number(val: Any) -> bool:
    return isinstance(val, (int, float, np.integer, np.floating)) and not isinstance(val, bool)


def _require_finite_float(val: Any, label: str) -> float:
    if not _is_strict_number(val):
        raise ValueError(f"Non-numeric value for {label}: {val!r}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"Non-finite number for {label}: {fval!r}")
    return fval


def _require_nonneg_float(val: Any, label: str, upper: float | None = None) -> float:
    fval = _require_finite_float(val, label)
    if fval < 0.0:
        raise ValueError(f"Negative value for {label}: {fval!r}")
    if upper is not None and fval > upper:
        raise ValueError(f"Value for {label} exceeds upper bound {upper}: {fval!r}")
    return fval


def _require_strict_int(val: Any, label: str, lower: int | None = None, upper: int | None = None) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise ValueError(f"Non-integer value for {label}: {val!r}")
    ival = int(val)
    if lower is not None and ival < lower:
        raise ValueError(f"Integer {label}={ival} below lower bound {lower}")
    if upper is not None and ival > upper:
        raise ValueError(f"Integer {label}={ival} above upper bound {upper}")
    return ival


def _safe_max(values: list[Any] | tuple[Any, ...], label: str) -> float:
    """Validate every operand for strict finiteness BEFORE taking the maximum (closes R2 M1)."""
    if len(values) == 0:
        raise ValueError(f"Empty sequence passed to _safe_max for {label}")
    checked = [_require_finite_float(v, f"{label}[{idx}]") for idx, v in enumerate(values)]
    best = checked[0]
    for v in checked[1:]:
        if v > best:
            best = v
    return best


def _safe_min(values: list[Any] | tuple[Any, ...], label: str) -> float:
    """Validate every operand for strict finiteness BEFORE taking the minimum (closes R2 M1)."""
    if len(values) == 0:
        raise ValueError(f"Empty sequence passed to _safe_min for {label}")
    checked = [_require_finite_float(v, f"{label}[{idx}]") for idx, v in enumerate(values)]
    best = checked[0]
    for v in checked[1:]:
        if v < best:
            best = v
    return best


def _check_finite_strict(obj: Any, path: str = "root") -> None:
    if obj is None or isinstance(obj, bool):
        return
    if isinstance(obj, (int, float, np.integer, np.floating)):
        if not math.isfinite(float(obj)):
            raise ValueError(f"Non-finite number at {path}: {obj!r}")
        return
    if isinstance(obj, str):
        low = obj.strip().lower()
        if low in ("nan", "+nan", "-nan", "inf", "+inf", "-inf", "infinity", "+infinity", "-infinity"):
            raise ValueError(f"Stringified non-finite token at {path}: {obj!r}")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite_strict(v, f"{path}.{k}")
        return
    if isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            _check_finite_strict(v, f"{path}[{idx}]")
        return
    raise ValueError(f"Unsupported JSON object type at {path}: {type(obj).__name__}")


def _canonical_json_bytes(obj: Any) -> bytes:
    _check_finite_strict(obj, "canonical_payload")
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _canonical_payload_sha256(obj: Any) -> str:
    return _sha256_bytes(_canonical_json_bytes(obj))


def _array_digest(arr: np.ndarray) -> str:
    a = np.asarray(arr, dtype=np.float64)
    if not np.all(np.isfinite(a)):
        raise ValueError("Non-finite entry in array passed to _array_digest")
    return _canonical_payload_sha256(a.tolist())


def _ell_w_for_branch(branch: str, n_sites: int = 576) -> float:
    if branch == "fixed":
        return float(ELL_W_FIXED)
    if branch == "scaled":
        return float(ELL_W_FIXED * ((144.0 / float(n_sites)) ** 0.2))
    raise ValueError(f"Unknown branch: {branch!r}")


def _c_wilson(ell_w: float) -> float:
    return float(R_W * (ell_w ** 3) / 4.0)


def _strain_key(s: float) -> str:
    return f"{float(s):+.3f}"


def _box_ls_for_strain(s: float) -> np.ndarray:
    return np.array([L_BOX, L_BOX * math.exp(s), L_BOX, L_BOX * math.exp(-s), L_BOX], dtype=np.float64)


def _twist_bits_int(tw: str) -> np.ndarray:
    if len(tw) != 3 or any(ch not in ("0", "1") for ch in tw):
        raise ValueError(f"Invalid twist label: {tw!r}")
    return np.array([1, int(tw[0]), 1, int(tw[1]), int(tw[2])], dtype=np.int64)


def _twist_vec_float(tw: str) -> np.ndarray:
    return math.pi * _twist_bits_int(tw).astype(np.float64)


def _protocol_dict() -> dict[str, Any]:
    return {
        "script_version": SCRIPT_VERSION,
        "L_box": L_BOX,
        "volume_5d": VOL_5D,
        "q_wave": Q_WAVE,
        "m": M_VAL,
        "a": A_CUT,
        "r_W": R_W,
        "ell_W_fixed": ELL_W_FIXED,
        "ell_W_scaled_576": ELL_W_SCALED_576,
        "strain_d": STRAIN_D,
        "strains": list(STRAINS),
        "twists": list(TWISTS),
        "branches": list(BRANCHES),
        "preps": list(PREPS),
        "seeds": list(ALL_SEEDS),
        "stage1_N": 576,
        "stage2_disordered_N": 576,
        "stage2_disordered_seeds": list(STAGE2_DISORDERED_SEEDS),
        "stage2_ordered_D5_M": 4,
        "stage2_ordered_D5_N": 512,
        "primary_regulator": "K0_fixed",
        "pinned_engine_sha256": PINNED_ENGINE_SHA256,
        "pinned_upstream_58h2b_results_file_sha256": PINNED_UPSTREAM_RESULTS_FILE_SHA256,
        "pinned_upstream_58h2b_results_payload_sha256": PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256,
        "pinned_upstream_58h2b_manifest_file_sha256": PINNED_UPSTREAM_MANIFEST_FILE_SHA256,
        "pinned_upstream_58h2b_manifest_payload_sha256": PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256,
    }


def _stats_summary(values: list[float], label: str) -> dict[str, Any]:
    vals = [_require_finite_float(v, f"{label}[{i}]") for i, v in enumerate(values)]
    n = len(vals)
    if n == 0:
        raise ValueError(f"Empty sample in _stats_summary for {label}")
    mean = float(sum(vals) / n)
    vmin = _safe_min(vals, f"{label}.min")
    vmax = _safe_max(vals, f"{label}.max")
    n_pos = int(sum(1 for v in vals if v > 0.0))
    n_neg = int(sum(1 for v in vals if v < 0.0))
    if n == 1:
        return {
            "n": 1,
            "mean": mean,
            "sd": None,
            "se": None,
            "ci95_t": None,
            "loo_mean_range": None,
            "min": vmin,
            "max": vmax,
            "n_positive": n_pos,
            "n_negative": n_neg,
        }
    var = float(sum((v - mean) ** 2 for v in vals) / (n - 1))
    sd = math.sqrt(var)
    se = sd / math.sqrt(n)
    t_crit = float(sp.stdtrit(n - 1, 0.975))
    ci = [float(mean - t_crit * se), float(mean + t_crit * se)]
    loo = [float((sum(vals) - vals[i]) / (n - 1)) for i in range(n)]
    loo_range = [_safe_min(loo, f"{label}.loo_min"), _safe_max(loo, f"{label}.loo_max")]
    return {
        "n": n,
        "mean": mean,
        "sd": float(sd),
        "se": float(se),
        "ci95_t": ci,
        "loo_mean_range": loo_range,
        "min": vmin,
        "max": vmax,
        "n_positive": n_pos,
        "n_negative": n_neg,
    }


# ---------------------------------------------------------------------------
# Section 2: Immutable engine loader & Probe 58H-2B archive+manifest loader
# ---------------------------------------------------------------------------

_ENGINE_CACHE: dict[str, Any] = {}


def load_pinned_engine(engine_path: pathlib.Path = DEFAULT_ENGINE_PATH) -> Any:
    key = str(engine_path.resolve())
    if key in _ENGINE_CACHE:
        return _ENGINE_CACHE[key]
    if not engine_path.is_file():
        raise FileNotFoundError(f"Missing probe58_optics_engine.py: {engine_path}")
    actual_sha = _sha256_file(engine_path)
    if actual_sha != PINNED_ENGINE_SHA256:
        raise ValueError(
            f"Engine SHA-256 mismatch: got {actual_sha}, expected {PINNED_ENGINE_SHA256}"
        )
    spec = importlib.util.spec_from_file_location("probe58_optics_engine_pinned", engine_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load module spec from {engine_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["probe58_optics_engine_pinned"] = mod
    spec.loader.exec_module(mod)
    _ENGINE_CACHE[key] = mod
    return mod


def load_pinned_58h2b_archive(
    results_path: pathlib.Path = DEFAULT_UPSTREAM_RESULTS_PATH,
    manifest_path: pathlib.Path = DEFAULT_UPSTREAM_MANIFEST_PATH,
) -> tuple[dict[str, Any], dict[str, Any]]:
    if not results_path.is_file():
        raise FileNotFoundError(f"Missing upstream 58H-2B results: {results_path}")
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing upstream 58H-2B manifest: {manifest_path}")
    r_file_sha = _sha256_file(results_path)
    if r_file_sha != PINNED_UPSTREAM_RESULTS_FILE_SHA256:
        raise ValueError(
            f"Upstream 58H-2B results file SHA-256 mismatch: {r_file_sha} != {PINNED_UPSTREAM_RESULTS_FILE_SHA256}"
        )
    m_file_sha = _sha256_file(manifest_path)
    if m_file_sha != PINNED_UPSTREAM_MANIFEST_FILE_SHA256:
        raise ValueError(
            f"Upstream 58H-2B manifest file SHA-256 mismatch: {m_file_sha} != {PINNED_UPSTREAM_MANIFEST_FILE_SHA256}"
        )
    r_doc = json.loads(results_path.read_text(encoding="utf-8"))
    m_doc = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(r_doc, dict) or not isinstance(m_doc, dict):
        raise ValueError("Upstream 58H-2B results or manifest is not a JSON object")
    r_payload_sha = _canonical_payload_sha256(r_doc["payload"])
    if r_payload_sha != PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256:
        raise ValueError(
            f"Upstream 58H-2B payload SHA-256 mismatch: {r_payload_sha} != {PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256}"
        )
    m_payload_sha = _canonical_payload_sha256(m_doc["manifest_payload"])
    if m_payload_sha != PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256:
        raise ValueError(
            f"Upstream 58H-2B manifest payload SHA-256 mismatch: {m_payload_sha} != {PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256}"
        )
    if m_doc["manifest_payload"]["results_payload_sha256"] != r_payload_sha:
        raise ValueError("Upstream 58H-2B manifest does not anchor results payload")
    return r_doc["payload"], m_doc["manifest_payload"]


def extract_58h2b_state(
    up_payload: dict[str, Any],
    up_manifest: dict[str, Any],
    n_sites: int,
    seed_id: str,
    prep: str,
    s_val: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any], str]:
    """Extract verified fractional coordinates, box lengths, state dict, and manifest key."""
    n_str = str(int(n_sites))
    s_key = _strain_key(s_val)
    seed_rec = up_payload["by_N"][n_str][seed_id]
    if prep == "raw":
        pts_frac = np.asarray(seed_rec["pts_raw_frac"], dtype=np.float64)
        st = seed_rec["raw"][s_key]
        m_key = f"N{n_sites}:{seed_id}:raw:p{s_key}:s{s_key}"
    elif prep == "fresh_box_32":
        row = seed_rec["fresh_box_32_rows"][s_key]
        pts_frac = np.asarray(row["pts_frac"], dtype=np.float64)
        st = row["readouts"][s_key]
        m_key = f"N{n_sites}:{seed_id}:fresh_box_32:p{s_key}:s{s_key}"
    else:
        raise ValueError(f"Unsupported prep: {prep!r}")

    if pts_frac.shape != (n_sites, 5):
        raise ValueError(f"Unexpected coordinate shape for {m_key}: {pts_frac.shape}")
    if not np.all(np.isfinite(pts_frac)):
        raise ValueError(f"Non-finite coordinates for {m_key}")
    if float(np.min(pts_frac)) < 0.0 or float(np.max(pts_frac)) >= 1.0:
        raise ValueError(f"Out-of-range fractional coordinates for {m_key}")
    coord_sha = _array_digest(pts_frac)
    man_entry = up_manifest["states"][m_key]
    if man_entry["coord_sha256"] != coord_sha:
        raise ValueError(f"Coordinate digest mismatch against 58H-2B manifest for {m_key}")
    box_ls = np.asarray(st["box_Ls"], dtype=np.float64)
    expected_ls = _box_ls_for_strain(s_val)
    if float(np.max(np.abs(box_ls - expected_ls))) > 1e-13:
        raise ValueError(f"Box lengths mismatch for {m_key}")
    return pts_frac, box_ls, st, m_key


# ---------------------------------------------------------------------------
# Section 3: First-principles smooth continuum references (orbital & full VR2)
# ---------------------------------------------------------------------------

def _k0_weights(lam: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """For f(lam) = -2 K_0(2 a sqrt(lam)), returns g = f'(lam) > 0 and dg = f''(lam) < 0."""
    if np.any(~np.isfinite(lam)) or np.any(lam <= 0.0):
        raise ValueError("Non-positive or non-finite eigenvalue in _k0_weights")
    sq = np.sqrt(lam)
    y = 2.0 * A_CUT * sq
    g = (2.0 * A_CUT * sp.k1(y)) / sq
    dg = -(2.0 * (A_CUT ** 2) * sp.k0(y) + g) / lam
    if np.any(~np.isfinite(g)) or np.any(~np.isfinite(dg)):
        raise ValueError("Non-finite Bessel weight in _k0_weights")
    return g, dg


def _smooth_orbital_z(s_val: float, tw: str, ell_w: float, pol_axis: int, nmax: int = 9) -> float:
    """Exact 5D continuum orbital Q_orb(k) = |k|^2 + (m + c|k|^4)^2 response (fac = -4)."""
    c = _c_wilson(ell_w)
    ls = _box_ls_for_strain(s_val)
    bits = _twist_bits_int(tw)
    hs = [2.0 * math.pi * (np.arange(0, nmax + 1, dtype=np.float64) + 0.5 * bits[mu]) / ls[mu] for mu in (0, 1, 3, 4)]
    ms = [
        np.where(np.arange(0, nmax + 1) == 0, 1.0 if bits[mu] == 0 else 2.0, 2.0)
        for mu in (0, 1, 3, 4)
    ]
    g0, g1, g3, g4 = np.meshgrid(*hs, indexing="ij")
    w0, w1, w3, w4 = np.meshgrid(*ms, indexing="ij")
    mult4 = (w0 * w1 * w3 * w4).ravel()
    kperp2 = (g0 * g0 + g1 * g1 + g3 * g3 + g4 * g4).ravel()
    kp2 = (g1 * g1 if pol_axis == 1 else g3 * g3).ravel()
    k2_arr = 2.0 * math.pi * (np.arange(-nmax, nmax + 1, dtype=np.float64) + 0.5 * bits[2]) / ls[2]

    total = 0.0
    for k2 in k2_arr:
        b1 = kperp2 + k2 * k2
        b2 = kperp2 + (k2 + Q_WAVE) ** 2
        w_1 = M_VAL + c * b1 * b1
        w_2 = M_VAL + c * b2 * b2
        lam1 = b1 + w_1 * w_1
        lam2 = b2 + w_2 * w_2
        g_1, dg_1 = _k0_weights(lam1)
        g_2, _ = _k0_weights(lam2)
        hp1 = 1.0 + 4.0 * c * b1 * w_1
        hp2 = 1.0 + 4.0 * c * b2 * w_2
        hpp1 = 4.0 * c * (w_1 + 2.0 * c * b1 * b1)
        phi_p1 = g_1 * hp1
        phi_p2 = g_2 * hp2
        phi_pp1 = dg_1 * (hp1 * hp1) + g_1 * hpp1
        diff = b1 - b2
        near = np.abs(diff) < 1e-10 * (1.0 + 0.5 * (b1 + b2))
        dd = np.where(near, phi_pp1, (phi_p1 - phi_p2) / np.where(near, 1.0, diff))
        total += float(np.sum(mult4 * (phi_p1 + 2.0 * kp2 * dd)))

    pref = (-4.0 / VOL_5D) * ((L_BOX / (ls[pol_axis] * Q_WAVE)) ** 2)
    return _require_finite_float(pref * total, "smooth_orbital_z")


def _smooth_full_vr2_z(s_val: float, tw: str, ell_w: float, pol_axis: int, nmax: int = 9) -> float:
    """Exact 5D continuum full VR2 fermion response (spin-traced analytic momentum Hessian)."""
    c = _c_wilson(ell_w)
    ls = _box_ls_for_strain(s_val)
    bits = _twist_bits_int(tw)
    hs = [2.0 * math.pi * (np.arange(0, nmax + 1, dtype=np.float64) + 0.5 * bits[mu]) / ls[mu] for mu in (0, 1, 3, 4)]
    ms = [
        np.where(np.arange(0, nmax + 1) == 0, 1.0 if bits[mu] == 0 else 2.0, 2.0)
        for mu in (0, 1, 3, 4)
    ]
    g0, g1, g3, g4 = np.meshgrid(*hs, indexing="ij")
    w0, w1, w3, w4 = np.meshgrid(*ms, indexing="ij")
    mult4 = (w0 * w1 * w3 * w4).ravel()
    kperp2 = (g0 * g0 + g1 * g1 + g3 * g3 + g4 * g4).ravel()
    kp2 = (g1 * g1 if pol_axis == 1 else g3 * g3).ravel()
    k2_arr = 2.0 * math.pi * (np.arange(-nmax, nmax + 1, dtype=np.float64) + 0.5 * bits[2]) / ls[2]

    # Exact spin-traced 2nd-order kernel for H(A) = i gamma.(k+A) + m + c|k+A|^4 under
    # A_p(x) = alpha sin(q x_2), alpha = L_0 / (L_p q), coupling k (X=|k|^2, R=m+cX^2)
    # to k' = k +/- q e_2 (Y=|k'|^2, S=m+cY^2). Orthogonal Clifford grades 0, 1, 2 yield:
    #   diag = 1 + 4 j_u^2 + 4 c R (X + 2 k_p^2),   j_u = c (X + Y) k_p
    #   bub  = 2 [ (j_u (R + S) + k_p)^2 + (S - R)^2 / 4 + j_u^2 q^2 + q^2 / 4 ].
    total = 0.0
    q2 = Q_WAVE * Q_WAVE
    for k2 in k2_arr:
        X = kperp2 + k2 * k2
        Y = kperp2 + (k2 + Q_WAVE) ** 2
        R = M_VAL + c * X * X
        S = M_VAL + c * Y * Y
        lam1 = X + R * R
        lam2 = Y + S * S
        g1_w, dg1_w = _k0_weights(lam1)
        g2_w, _ = _k0_weights(lam2)
        diff = lam1 - lam2
        near = np.abs(diff) < 1e-10 * (1.0 + 0.5 * (lam1 + lam2))
        dd = np.where(near, dg1_w, (g1_w - g2_w) / np.where(near, 1.0, diff))
        ju2 = (c * (X + Y)) ** 2 * kp2
        ju_rs_kp_sq = (c * (X + Y) * (R + S) + 1.0) ** 2 * kp2
        diag = 1.0 + 4.0 * ju2 + 4.0 * c * R * (X + 2.0 * kp2)
        bub = 2.0 * (ju_rs_kp_sq + 0.25 * ((S - R) ** 2) + ju2 * q2 + 0.25 * q2)
        total += float(np.sum(mult4 * (g1_w * diag + dd * bub)))

    pref = (-4.0 / VOL_5D) * ((L_BOX / (ls[pol_axis] * Q_WAVE)) ** 2)
    return _require_finite_float(pref * total, "smooth_full_vr2_z")


def _smooth_orbital_fd_check(s_val: float, tw: str, ell_w: float, pol_axis: int, nmax: int = 6) -> float:
    """Independent finite-field Richardson FD check of smooth orbital on 1D depth chain."""
    c = _c_wilson(ell_w)
    ls = _box_ls_for_strain(s_val)
    bits = _twist_bits_int(tw)
    hs = [2.0 * math.pi * (np.arange(0, nmax + 1, dtype=np.float64) + 0.5 * bits[mu]) / ls[mu] for mu in (0, 1, 3, 4)]
    ms = [
        np.where(np.arange(0, nmax + 1) == 0, 1.0 if bits[mu] == 0 else 2.0, 2.0)
        for mu in (0, 1, 3, 4)
    ]
    g0, g1, g3, g4 = np.meshgrid(*hs, indexing="ij")
    w0, w1, w3, w4 = np.meshgrid(*ms, indexing="ij")
    mult4 = (w0 * w1 * w3 * w4).ravel()
    kperp2 = (g0 * g0 + g1 * g1 + g3 * g3 + g4 * g4).ravel()
    kp = (g1 if pol_axis == 1 else g3).ravel()
    k2_grid = 2.0 * math.pi * (np.arange(-nmax, nmax + 1, dtype=np.float64) + 0.5 * bits[2]) / ls[2]
    m2 = len(k2_grid)
    alpha = L_BOX / (ls[pol_axis] * Q_WAVE)

    # Assemble 1D chain matrix for B(F) on each transverse mode:
    # B(F)_{j, j} = kperp^2 + k2_j^2 + (1/2) (F alpha)^2
    # B(F)_{j+1, j} = -i F alpha kp, B(F)_{j-1, j} = +i F alpha kp
    # B(F)_{j+2, j} = -(1/4) (F alpha)^2, B(F)_{j-2, j} = -(1/4) (F alpha)^2
    idx0 = np.arange(m2)
    off1_r, off1_c = idx0[:-1], idx0[1:]
    off2_r, off2_c = idx0[:-2], idx0[2:]

    def eval_trace(f_amp: float) -> float:
        fa = f_amp * alpha
        fa2 = fa * fa
        acc = 0.0
        # Batch over transverse modes with fixed m2 x m2 Hermitian matrices
        B_base = np.zeros((m2, m2), dtype=np.complex128)
        B_base[off2_r, off2_c] = -0.25 * fa2
        B_base[off2_c, off2_r] = -0.25 * fa2
        for k2_val, kp_val, wt in zip(kperp2, kp, mult4):
            B_mat = B_base.copy()
            B_mat[idx0, idx0] = k2_val + k2_grid * k2_grid + 0.5 * fa2
            B_mat[off1_r, off1_c] = 1.0j * fa * kp_val
            B_mat[off1_c, off1_r] = -1.0j * fa * kp_val
            e_b = sla.eigvalsh(B_mat, check_finite=False)
            lam = e_b + (M_VAL + c * e_b * e_b) ** 2
            acc += float(wt) * float(np.sum(sp.k0(2.0 * A_CUT * np.sqrt(lam))))
        return (4.0 / VOL_5D) * acc

    # Use nmax=5 subset for fast exact check against analytical sum with same nmax!
    h1 = 0.02
    h2 = 0.01
    t0 = eval_trace(0.0)
    s1 = 2.0 * (eval_trace(h1) + eval_trace(-h1) - 2.0 * t0) / (h1 * h1)
    s2 = 2.0 * (eval_trace(h2) + eval_trace(-h2) - 2.0 * t0) / (h2 * h2)
    return _require_finite_float((4.0 * s2 - s1) / 3.0, "smooth_orbital_fd")


def compute_continuum_references(up_payload: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"by_branch": {}, "audits": {}}
    nmax_diffs: list[float] = []
    full_vs_58h2b_diffs: list[float] = []

    for br in BRANCHES:
        ell_w = _ell_w_for_branch(br, 576)
        ekey = f"{ell_w:.6f}"
        up_sm = up_payload["continuum_references"]["smooth_vr2_by_ellW"][ekey]
        by_tw: dict[str, Any] = {}
        for tw in TWISTS:
            orb_per_s: dict[str, Any] = {}
            full_per_s: dict[str, Any] = {}
            for s_val in STRAINS:
                sk = _strain_key(s_val)
                z1_orb = _smooth_orbital_z(s_val, tw, ell_w, 1, nmax=9)
                z3_orb = _smooth_orbital_z(s_val, tw, ell_w, 3, nmax=9)
                z1_orb_8 = _smooth_orbital_z(s_val, tw, ell_w, 1, nmax=8)
                nmax_diffs.append(abs(z1_orb - z1_orb_8))
                e_orb = math.exp(-2.0 * s_val) * z3_orb - math.exp(2.0 * s_val) * z1_orb
                orb_per_s[sk] = {
                    "Z_1": z1_orb,
                    "Z_3": z3_orb,
                    "Z_avg": 0.5 * (z1_orb + z3_orb),
                    "E": e_orb,
                }

                z1_f = _smooth_full_vr2_z(s_val, tw, ell_w, 1, nmax=9)
                z3_f = _smooth_full_vr2_z(s_val, tw, ell_w, 3, nmax=9)
                z1_f_8 = _smooth_full_vr2_z(s_val, tw, ell_w, 1, nmax=8)
                nmax_diffs.append(abs(z1_f - z1_f_8))
                e_f = math.exp(-2.0 * s_val) * z3_f - math.exp(2.0 * s_val) * z1_f
                full_per_s[sk] = {
                    "Z_1": z1_f,
                    "Z_3": z3_f,
                    "Z_avg": 0.5 * (z1_f + z3_f),
                    "E": e_f,
                }

                # Cross-check against committed 58H-2B smooth VR2 fermion values
                up_s = up_sm["by_twist"][tw]["per_strain"][sk]["ferm"]
                full_vs_58h2b_diffs.append(abs(z1_f - float(up_s["Z_1"])))
                full_vs_58h2b_diffs.append(abs(z3_f - float(up_s["Z_3"])))

            d_orb = (orb_per_s["+0.050"]["E"] - orb_per_s["-0.050"]["E"]) / (2.0 * STRAIN_D)
            d_full = (full_per_s["+0.050"]["E"] - full_per_s["-0.050"]["E"]) / (2.0 * STRAIN_D)
            by_tw[tw] = {
                "Z0_orb": orb_per_s["+0.000"]["Z_avg"],
                "D_orb": d_orb,
                "Z0_full": full_per_s["+0.000"]["Z_avg"],
                "D_full": d_full,
                "orb_per_strain": orb_per_s,
                "full_per_strain": full_per_s,
            }
        out["by_branch"][br] = {"ell_W": ell_w, "by_twist": by_tw}

    # Finite-field smooth orbital FD audit at nmax=4 (fast & exact)
    fd_an_001 = _smooth_orbital_z(0.05, "001", ELL_W_FIXED, 1, nmax=4)
    fd_num_001 = _smooth_orbital_fd_check(0.05, "001", ELL_W_FIXED, 1, nmax=4)
    fd_an_111 = _smooth_orbital_z(0.0, "111", ELL_W_SCALED_576, 3, nmax=4)
    fd_num_111 = _smooth_orbital_fd_check(0.0, "111", ELL_W_SCALED_576, 3, nmax=4)
    orb_fd_max = _safe_max([abs(fd_an_001 - fd_num_001), abs(fd_an_111 - fd_num_111)], "orb_fd_diff")

    nmax_max = _safe_max(nmax_diffs, "nmax_diffs")
    vs_58h2b_max = _safe_max(full_vs_58h2b_diffs, "full_vs_58h2b_diffs")
    out["audits"] = {
        "nmax8_vs_nmax9_max_abs_diff": nmax_max,
        "full_vr2_vs_58h2b_max_abs_diff": vs_58h2b_max,
        "orbital_fd_vs_analytic_nmax4_max_abs_diff": orb_fd_max,
        "passed": bool(nmax_max < 1e-11 and vs_58h2b_max < 1e-11 and orb_fd_max < 1e-8),
    }
    if not out["audits"]["passed"]:
        raise RuntimeError(f"Continuum reference audit failed: {out['audits']}")
    return out


# ---------------------------------------------------------------------------
# Section 4: Ordered D_5 Voronoi mesh builder, Halfspace audit, & Bloch solver
# ---------------------------------------------------------------------------

def build_ordered_d5_mesh(m_grid: int, eng: Any) -> dict[str, Any]:
    """
    Construct exact periodic D_5 Voronoi mesh at s = 0 (L = 4 isotropic, N = M^5 / 2).
    Sites: integer points in {0..M-1}^5 with sum(n) % 2 == 0, scaled by h = L / M.
    Each site has 40 Voronoi faces along (+/-h, +/-h, 0, 0, 0) permutations, with exact
    cell volume V_cell = 2 h^5, directed weight w = 1/(8 h^2), conductance g_e = V_cell * w = h^3 / 4.
    """
    if m_grid < 2 or m_grid % 2 != 0:
        raise ValueError(f"D_5 requires even M >= 2, got {m_grid}")
    h = L_BOX / float(m_grid)
    ls = np.full(5, L_BOX, dtype=np.float64)
    coords_int = [
        pt for pt in product(range(m_grid), repeat=5) if (sum(pt) % 2) == 0
    ]
    n_sites = len(coords_int)
    idx_map = {pt: k for k, pt in enumerate(coords_int)}
    pts = np.asarray(coords_int, dtype=np.float64) * h

    # Halfspace / ConvexHull independent verification of D_5 Voronoi cell face weights
    # (zero hardcoded geometry formula trusted without independent polytope check)
    cand_dirs = []
    for c in product((-1, 0, 1), repeat=5):
        if any(c) and (sum(c) % 2 == 0):
            cand_dirs.append(c)
    for ax in range(5):
        v_p = [0] * 5
        v_p[ax] = 2
        v_m = [0] * 5
        v_m[ax] = -2
        cand_dirs.append(tuple(v_p))
        cand_dirs.append(tuple(v_m))
    cand_arr = np.asarray(cand_dirs, dtype=np.float64) * h
    halfspaces = np.column_stack([cand_arr, -0.5 * np.sum(cand_arr * cand_arr, axis=1)])
    hs_inter = HalfspaceIntersection(halfspaces, np.zeros(5, dtype=np.float64))
    verts = hs_inter.intersections
    poly_vol = float(ConvexHull(verts).volume)
    expected_vol = 2.0 * (h ** 5)
    vol_rel_err = abs(poly_vol - expected_vol) / expected_vol

    active_weights: dict[tuple[int, ...], float] = {}
    for d_int, h_row in zip(cand_dirs, halfspaces):
        on_face = verts[np.abs(verts @ h_row[:5] + h_row[5]) < 1e-8 * h]
        if len(on_face) < 5:
            continue
        if np.linalg.matrix_rank(on_face[1:] - on_face[0], tol=1e-9 * h) < 4:
            continue
        ns = sla.null_space(h_row[:5].reshape(1, 5))
        area = float(ConvexHull(on_face @ ns).volume)
        norm_e = float(np.linalg.norm(h_row[:5]))
        # Conductance g_e = area / norm_e
        active_weights[d_int] = area / norm_e

    if len(active_weights) != 40:
        raise RuntimeError(f"Expected 40 active D_5 Voronoi faces, got {len(active_weights)}")
    analytic_cond = (h ** 3) / 4.0
    halfspace_weight_err = _safe_max(
        [abs(val - analytic_cond) / analytic_cond for val in active_weights.values()],
        "d5_halfspace_weight_err",
    )

    # Enumerate undirected periodic faces cleanly (avoid double-counting opposite pairs)
    # Note: for M=2, a displacement (+1,+1,0,0,0) and (-1,-1,0,0,0) connect the SAME pair of sites
    # via distinct periodic wraps! So canonicalize each directed edge by (i, j, tuple(n_wrap)) vs
    # its reverse (j, i, tuple(-n_wrap)), taking the lexicographically smaller!
    face_records = []
    seen = set()
    for i_idx, p_int in enumerate(coords_int):
        for d_int, cond_val in active_weights.items():
            raw_dest = tuple(p_int[a] + d_int[a] for a in range(5))
            dest_mod = tuple(raw_dest[a] % m_grid for a in range(5))
            n_wrap = tuple((raw_dest[a] - dest_mod[a]) // m_grid for a in range(5))
            j_idx = idx_map[dest_mod]
            fwd = (i_idx, j_idx, n_wrap)
            rev = (j_idx, i_idx, tuple(-w for w in n_wrap))
            if fwd in seen or rev in seen:
                continue
            seen.add(fwd)
            disp = np.asarray(d_int, dtype=np.float64) * h
            flux = cond_val * disp
            face_records.append((i_idx, j_idx, disp, flux, n_wrap, cond_val))

    if len(face_records) != 20 * n_sites:
        raise RuntimeError(f"Expected {20 * n_sites} undirected D_5 faces, got {len(face_records)}")

    faces = {
        "i": np.asarray([r[0] for r in face_records], dtype=np.int64),
        "j": np.asarray([r[1] for r in face_records], dtype=np.int64),
        "disp": np.asarray([r[2] for r in face_records], dtype=np.float64),
        "flux": np.asarray([r[3] for r in face_records], dtype=np.float64),
        "n_wrap": np.asarray([r[4] for r in face_records], dtype=np.int64),
        "cond": np.asarray([r[5] for r in face_records], dtype=np.float64),
        "cell_vol": np.full(n_sites, expected_vol, dtype=np.float64),
    }
    geom_audit = eng.audit_voronoi_geometry(pts, ls, faces)
    if not geom_audit["audit_passed"]:
        raise RuntimeError(f"Ordered D_5 failed engine geometry audit: {geom_audit}")

    return {
        "M": m_grid,
        "N": n_sites,
        "pts": pts,
        "pts_frac": pts / ls,
        "box_Ls": ls,
        "faces": faces,
        "geom_audit": geom_audit,
        "halfspace_vol_rel_err": float(vol_rel_err),
        "halfspace_weight_rel_err": float(halfspace_weight_err),
        "n_active_dirs": len(active_weights),
    }


def bloch_d5_exact_z0(m_grid: int, tw: str, ell_w: float) -> dict[str, float]:
    """
    Independent momentum-space Bloch Hessian for ordered D_5 at s = 0 (zero real-space
    matrices used). Computes exact boson, full fermion, and orbital B+W^2 / K+W^2 / C_s / C_W
    components directly from Bloch symbols.
    """
    h = L_BOX / float(m_grid)
    c = _c_wilson(ell_w)
    # 40 directed D_5 links at s = 0
    dirs = []
    for i in range(5):
        for j in range(i):
            for s1, s2 in product((-1.0, 1.0), repeat=2):
                v = np.zeros(5, dtype=np.float64)
                v[i] = s1
                v[j] = s2
                dirs.append(v)
    d_arr = np.asarray(dirs, dtype=np.float64)
    e_arr = d_arr * h
    w_arr = np.full(len(dirs), 1.0 / (8.0 * h * h), dtype=np.float64)

    bits = _twist_bits_int(tw)
    ns = [np.arange(int(b), m_grid + 1, 2, dtype=np.int64) for b in bits]
    ns[2] = np.arange(1, 2 * m_grid, 2, dtype=np.int64)
    grid = np.array(np.meshgrid(*ns, indexing="ij")).reshape(5, -1).T
    mult = np.where((grid == 0) | (grid == m_grid), 1.0, 2.0)
    mult[:, 2] = 1.0
    u_wt = 0.5 * np.prod(mult, axis=1)
    p_arr = grid.astype(np.float64) * (math.pi / float(m_grid))

    k_phase = p_arr @ d_arr.T
    shift = Q_WAVE * e_arr[:, 2]
    j_edge = e_arr[:, 1] * np.sinc(shift / (2.0 * math.pi))

    w0 = w_arr
    v0 = w_arr[:, None] * e_arr * 0.5
    w1 = w_arr * j_edge
    v1 = w1[:, None] * e_arr * 0.5
    w2 = w_arr * (j_edge * j_edge)
    v2 = w2[:, None] * e_arr * 0.5

    X = (1.0 - np.cos(k_phase)) @ w0
    Y = (1.0 - np.cos(k_phase + shift)) @ w0
    P = np.sin(k_phase) @ v0
    T = np.sin(k_phase + shift) @ v0
    U = np.sin(k_phase + 0.5 * shift) @ w1
    C_vec = np.cos(k_phase + 0.5 * shift) @ v1
    B_c = np.cos(k_phase) @ w2
    F_vec = -np.sin(k_phase) @ v2

    R = M_VAL + c * X * X
    S = M_VAL + c * Y * Y
    pref = u_wt * (4.0 / (VOL_5D * Q_WAVE * Q_WAVE))

    def _dd_k0(lam1: np.ndarray, lam2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g1, dg1 = _k0_weights(lam1)
        g2, _ = _k0_weights(lam2)
        diff = lam1 - lam2
        near = np.abs(diff) < 1e-10 * (1.0 + 0.5 * (lam1 + lam2))
        dd = np.where(near, dg1, (g1 - g2) / np.where(near, 1.0, diff))
        return g1, dd

    # Boson (fac = +4)
    gb, ddb = _dd_k0(X + M_VAL * M_VAL, Y + M_VAL * M_VAL)
    # Note: in our _k0_weights, g = +2a K1/sqrt(lam) = -2 * regular.py kp!
    # Check signs: f(lam) = -2 K0 => f'(lam) = +g > 0, f''(lam) = dg < 0.
    # For boson, Z_bos = (+4/V) d^2/dF^2 Tr[f(B+m^2)].
    # In Bloch: B_2(k) = +(1/q^2) * 2 B_c? Let's match exact pref:
    # From regular.py: b_contact = -f * kp * B_c = +f * (g/2) * B_c, b_bubble = -f * h_kp * U^2 = +f * (dd/2) * U^2.
    z_bos = float(np.sum(pref * 0.5 * (gb * B_c + ddb * (U * U))))

    # Full VR2 fermion (fac = -1 on 4N => -4 spin trace)
    P2 = np.sum(P * P, axis=1)
    T2 = np.sum(T * T, axis=1)
    gf, ddf = _dd_k0(P2 + R * R, T2 + S * S)
    J = c * (X + Y) * U
    dif = T - P
    dp_pt_c = np.sum((P + T) * C_vec, axis=1)
    dp_c_dif = np.sum(C_vec * dif, axis=1)
    n2_c = np.sum(C_vec * C_vec, axis=1)
    n2_dif = np.sum(dif * dif, axis=1)
    cw_vec = (S - R)[:, None] * C_vec - J[:, None] * dif
    n2_cw = np.sum(cw_vec * cw_vec, axis=1)
    dp_p_f = np.sum(P * F_vec, axis=1)

    # Exact grade-0 (K+W^2), grade-1 (C_W), grade-2 (C_s) decomposition on ordered D_5!
    # Contact split:
    #   diag_K_W = 2 * [ R*c*(2*X*B_c + 2*U^2) + J^2 + n2_c + dp_p_f ]
    #   (all contact terms belong to K + W^2 because Tr_spin(C_s2) = Tr_spin(C_W2) = 0!)
    # Bubble split:
    #   grade 0 (K + W^2) : (J*(R+S) + dp_pt_c)^2
    #   grade 1 (C_W)     : n2_cw = |(S-R)*C - J*(T-P)|^2
    #   grade 2 (C_s)     : n2_c*n2_dif - dp_c_dif^2 = |C ^ (T-P)|^2
    diag_all = 2.0 * (R * c * (2.0 * X * B_c + 2.0 * U * U) + J * J + n2_c + dp_p_f)
    bub_k = (J * (R + S) + dp_pt_c) ** 2
    bub_cw = n2_cw
    bub_cs = n2_c * n2_dif - dp_c_dif * dp_c_dif

    z_k = float(np.sum(-pref * 0.5 * (gf * diag_all + ddf * bub_k)))
    dz_cw = float(np.sum(-pref * 0.5 * (ddf * bub_cw)))
    dz_cs = float(np.sum(-pref * 0.5 * (ddf * bub_cs)))
    z_full = z_k + dz_cw + dz_cs

    return {
        "Z0_bos": z_bos,
        "Z0_K": z_k,
        "dZ0_CW": dz_cw,
        "dZ0_Cs": dz_cs,
        "Z0_full": z_full,
    }


# ---------------------------------------------------------------------------
# Section 5: Core real-space operators, exact derivatives, & spectral Hessian
# ---------------------------------------------------------------------------

def build_voronoi_mesh_from_coords(
    pts_frac: np.ndarray, box_ls: np.ndarray, eng: Any
) -> dict[str, Any]:
    pts = pts_frac * box_ls
    faces = dict(eng.build_periodic_voronoi_faces(pts, box_ls))
    geom_audit = eng.audit_voronoi_geometry(pts, box_ls, faces)
    if not geom_audit["audit_passed"]:
        raise RuntimeError(f"Voronoi geometry audit failed: {geom_audit}")
    faces["cond"] = np.linalg.norm(faces["flux"], axis=1) / np.linalg.norm(faces["disp"], axis=1)
    faces["cell_vol"] = np.asarray(geom_audit["cell_vol"], dtype=np.float64)
    return {
        "N": int(pts.shape[0]),
        "pts": pts,
        "pts_frac": pts_frac,
        "box_Ls": box_ls,
        "faces": faces,
        "geom_audit": geom_audit,
    }


def _wave_edge_phase(mesh: dict[str, Any], pol_axis: int, broken_midpoint: bool = False) -> np.ndarray:
    """Exact straight-path Peierls phase (or deliberate broken-midpoint phase for MUST-FAIL)."""
    pts = mesh["pts"]
    faces = mesh["faces"]
    i_idx = faces["i"]
    disp = faces["disp"]
    ls = mesh["box_Ls"]
    x2_mid = pts[i_idx, 2] + 0.5 * disp[:, 2]
    scale = (L_BOX / float(ls[pol_axis])) * disp[:, pol_axis] / Q_WAVE
    if broken_midpoint:
        return scale * np.sin(Q_WAVE * x2_mid)
    return scale * np.sin(Q_WAVE * x2_mid) * np.sinc(Q_WAVE * disp[:, 2] / (2.0 * math.pi))


def _pure_gauge_edge_phase(mesh: dict[str, Any], broken_midpoint: bool = False) -> np.ndarray:
    """
    Deterministic periodic pure-gauge scalar potential chi(x) = cos(q x_2) + 0.37 sin(2 pi x_1 / L_1).
    Exact link integral is chi(x_j) - chi(x_i); broken midpoint uses l . grad chi(x_mid).
    """
    pts = mesh["pts"]
    faces = mesh["faces"]
    i_idx = faces["i"]
    j_idx = faces["j"]
    disp = faces["disp"]
    ls = mesh["box_Ls"]
    k1 = 2.0 * math.pi / float(ls[1])
    if not broken_midpoint:
        chi = np.cos(Q_WAVE * pts[:, 2]) + 0.37 * np.sin(k1 * pts[:, 1])
        return chi[j_idx] - chi[i_idx]
    x_mid = pts[i_idx] + 0.5 * disp
    dchi_dx1 = 0.37 * k1 * np.cos(k1 * x_mid[:, 1])
    dchi_dx2 = -Q_WAVE * np.sin(Q_WAVE * x_mid[:, 2])
    return disp[:, 1] * dchi_dx1 + disp[:, 2] * dchi_dx2


def assemble_site_blocks_and_derivs(
    mesh: dict[str, Any],
    tw: str,
    phi_by_pol: dict[int, np.ndarray],
) -> dict[str, Any]:
    """
    Assemble dense N x N matrices B^{(d)} and D_mu^{(d)} (mu=0..4, d=0,1,2) for each polarization.
    Convention:
      u_e(F) = twist_sign_e / sqrt(v_i v_j) * exp(i F phi_e)
      B(F)   = diag(sum_{e ni i} g_e / v_i) - sum_{e=(i,j)} g_e u_e |i><j| - h.c.
      D_mu(F)= (1/2) sum_{e=(i,j)} f_{e,mu} (u_e |i><j| - u_e^* |j><i|)   (anti-Hermitian!)
    """
    faces = mesh["faces"]
    n = int(mesh["N"])
    i_idx = faces["i"]
    j_idx = faces["j"]
    flux = faces["flux"]
    cond = faces["cond"]
    vol = faces["cell_vol"]
    n_wrap = faces["n_wrap"]

    t_bits = _twist_bits_int(tw)
    twist_sign = 1.0 - 2.0 * ((n_wrap @ t_bits) % 2).astype(np.float64)
    base_u = twist_sign / np.sqrt(vol[i_idx] * vol[j_idx])
    diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol

    def _build_b_and_d(u_arr: np.ndarray, add_diag: bool) -> tuple[np.ndarray, list[np.ndarray]]:
        w_sc = np.zeros((n, n), dtype=np.complex128)
        np.add.at(w_sc, (i_idx, j_idx), cond * u_arr)
        b_mat = -(w_sc + w_sc.conj().T)
        if add_diag:
            b_mat.flat[:: n + 1] += diag_cond
        d_list: list[np.ndarray] = []
        w_dir = np.zeros((n, n), dtype=np.complex128)
        for mu in range(5):
            w_dir.fill(0.0j)
            np.add.at(w_dir, (i_idx, j_idx), flux[:, mu] * u_arr)
            d_list.append(0.5 * (w_dir - w_dir.conj().T))
        return b_mat, d_list

    B0, D0 = _build_b_and_d(base_u.astype(np.complex128), add_diag=True)
    # At F = 0, B0 is real symmetric and D0[mu] is real skew-symmetric
    B0_real = np.ascontiguousarray(B0.real, dtype=np.float64)
    B0_real.setflags(write=False)
    for d_m in D0:
        d_m.setflags(write=False)

    pol_derivs: dict[int, dict[str, Any]] = {}
    for pol, phi in phi_by_pol.items():
        u1 = base_u * (1.0j * phi)
        u2 = base_u * (-(phi * phi))
        B1, D1 = _build_b_and_d(u1, add_diag=False)
        B2, D2 = _build_b_and_d(u2, add_diag=False)
        B1.setflags(write=False)
        B2.setflags(write=False)
        for d_m in D1:
            d_m.setflags(write=False)
        for d_m in D2:
            d_m.setflags(write=False)
        pol_derivs[pol] = {"B1": B1, "B2": B2, "D1": D1, "D2": D2}

    return {
        "N": n,
        "B0": B0_real,
        "D0": D0,
        "pol": pol_derivs,
        "base_u": base_u,
        "diag_cond": diag_cond,
    }


def assemble_finite_field_blocks(
    mesh: dict[str, Any],
    tw: str,
    phi: np.ndarray,
    f_amp: float,
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Direct finite-field assembly of B(F) and D_mu(F) for independent FD controls."""
    faces = mesh["faces"]
    n = int(mesh["N"])
    i_idx = faces["i"]
    j_idx = faces["j"]
    flux = faces["flux"]
    cond = faces["cond"]
    vol = faces["cell_vol"]
    n_wrap = faces["n_wrap"]
    t_bits = _twist_bits_int(tw)
    twist_sign = 1.0 - 2.0 * ((n_wrap @ t_bits) % 2).astype(np.float64)
    u_arr = (twist_sign / np.sqrt(vol[i_idx] * vol[j_idx])) * np.exp(1.0j * f_amp * phi)
    diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol

    w_sc = np.zeros((n, n), dtype=np.complex128)
    np.add.at(w_sc, (i_idx, j_idx), cond * u_arr)
    B_f = np.diag(diag_cond).astype(np.complex128) - w_sc - w_sc.conj().T
    D_f: list[np.ndarray] = []
    w_dir = np.zeros((n, n), dtype=np.complex128)
    for mu in range(5):
        w_dir.fill(0.0j)
        np.add.at(w_dir, (i_idx, j_idx), flux[:, mu] * u_arr)
        D_f.append(0.5 * (w_dir - w_dir.conj().T))
    return B_f, D_f


def build_finite_field_operator_matrix(
    B_f: np.ndarray,
    D_f: list[np.ndarray],
    ell_w: float,
    op_name: str,
) -> np.ndarray:
    """Build explicit finite-field Hermitian matrix M(F) for any Stage 1/2 operator."""
    n = B_f.shape[0]
    if op_name == "bos":
        M = B_f + (M_VAL * M_VAL) * np.eye(n, dtype=np.complex128)
        return 0.5 * (M + M.conj().T)

    c = _c_wilson(ell_w)
    W_f = M_VAL * np.eye(n, dtype=np.complex128) + c * (B_f @ B_f)
    W2_f = W_f @ W_f
    if op_name == "B":
        M = B_f + W2_f
        return 0.5 * (M + M.conj().T)

    K_f = sum((dm.conj().T @ dm for dm in D_f), np.zeros((n, n), dtype=np.complex128))
    if op_name == "K":
        M = K_f + W2_f
        return 0.5 * (M + M.conj().T)

    def _add_kron(dst: np.ndarray, mat_n: np.ndarray, g4: np.ndarray) -> None:
        for r_i in range(4):
            for c_i in range(4):
                gv = g4[r_i, c_i]
                if gv != 0.0j:
                    dst[r_i::4, c_i::4] += gv * mat_n

    base_n = (K_f + W2_f) if op_name in ("K_Cs", "K_CW", "Full") else (B_f + W2_f)
    M4 = np.zeros((4 * n, 4 * n), dtype=np.complex128)
    for k in range(4):
        M4[k::4, k::4] = base_n

    if op_name in ("K_Cs", "B_Cs", "Full", "B_Sigma"):
        for mu, nu, gpair in GAM_PAIRS:
            comm = D_f[mu] @ D_f[nu] - D_f[nu] @ D_f[mu]
            _add_kron(M4, -comm, gpair)

    if op_name in ("K_CW", "B_CW", "Full", "B_Sigma"):
        for mu in range(5):
            comm_w = W_f @ D_f[mu] - D_f[mu] @ W_f
            _add_kron(M4, comm_w, GAM5[mu])

    return 0.5 * (M4 + M4.conj().T)


def _zmm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Fast BLAS zgemm complex128 matrix product A @ B."""
    return blas.zgemm(1.0, np.ascontiguousarray(a, dtype=np.complex128), np.ascontiguousarray(b, dtype=np.complex128))


def _zmm_ah(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Fast BLAS zgemm complex128 matrix product A^dagger @ B."""
    return blas.zgemm(
        1.0,
        np.ascontiguousarray(a, dtype=np.complex128),
        np.ascontiguousarray(b, dtype=np.complex128),
        trans_a=2,
    )


def eval_hermitian_spectral_hessian(
    M0: np.ndarray,
    derivs_by_pol: dict[int, tuple[np.ndarray, np.ndarray]],
    fac: float,
    *,
    is_real_m0: bool = False,
) -> dict[str, Any]:
    """
    Evaluate exact 2nd derivative Z_p = (fac / V) * d^2/dF^2 Tr[-2 K_0(2 a sqrt(M(F)))] |_{F=0}
    for a Hermitian operator family M(F) = M0 + F M1 + (1/2) F^2 M2 + O(F^3).

    Strict positivity check: if lambda_min(M0) <= 0, returns status = INDEFINITE_FAILED_DIAGNOSTIC
    with Z_p = None (never clips or projects eigenvalues).
    """
    if is_real_m0:
        M0_sym = 0.5 * (M0.real + M0.real.T)
        e, U = sla.eigh(M0_sym, driver="evd", check_finite=False)
    else:
        M0_herm = 0.5 * (M0 + M0.conj().T)
        e, U = sla.eigh(M0_herm, driver="evd", check_finite=False)

    if not np.all(np.isfinite(e)):
        raise ValueError("Non-finite eigenvalues returned by eigh")
    lam_min = float(e[0])
    lam_max = float(e[-1])
    n_nonpos = int(np.sum(e <= 0.0))
    if lam_min <= 0.0:
        return {
            "status": "INDEFINITE_FAILED_DIAGNOSTIC",
            "positive_definite": False,
            "lambda_min": lam_min,
            "lambda_max": lam_max,
            "n_nonpositive": n_nonpos,
            "by_pol": {str(p): None for p in derivs_by_pol},
            "Z_1": None,
            "Z_3": None,
            "Z_0": None,
        }

    g, dg = _k0_weights(e)
    gap = e[:, None] - e[None, :]
    near = np.abs(gap) < 1e-8 * (1.0 + 0.5 * np.abs(e[:, None] + e[None, :]))
    dd_mat = np.divide(
        g[:, None] - g[None, :],
        np.where(near, 1.0, gap),
    )
    dd_mat = np.where(near, 0.5 * (dg[:, None] + dg[None, :]), dd_mat)

    Uc = np.ascontiguousarray(U, dtype=np.complex128)
    by_pol: dict[str, dict[str, float]] = {}
    for pol, (M1, M2) in derivs_by_pol.items():
        # Contact: sum_a g_a (U^dag M2 U)_aa
        M2U = _zmm(M2, Uc)
        m2_diag = np.einsum("ij,ij->j", Uc.conj(), M2U).real
        z_contact = float((fac / VOL_5D) * float(np.dot(g, m2_diag)))
        # Mixing: sum_{a,b} dd_mat[a,b] |(U^dag M1 U)_{a,b}|^2
        M1_eig = _zmm_ah(Uc, _zmm(M1, Uc))
        abs2 = M1_eig.real * M1_eig.real + M1_eig.imag * M1_eig.imag
        z_mixing = float((fac / VOL_5D) * float(np.sum(dd_mat * abs2)))
        z_tot = _require_finite_float(z_contact + z_mixing, f"Z_pol_{pol}")
        by_pol[str(pol)] = {
            "Z": z_tot,
            "contact": _require_finite_float(z_contact, f"contact_{pol}"),
            "mixing": _require_finite_float(z_mixing, f"mixing_{pol}"),
        }

    z1 = by_pol["1"]["Z"] if "1" in by_pol else None
    z3 = by_pol["3"]["Z"] if "3" in by_pol else None
    z0 = (0.5 * (z1 + z3)) if (z1 is not None and z3 is not None) else None
    return {
        "status": "OK_POSITIVE",
        "positive_definite": True,
        "lambda_min": lam_min,
        "lambda_max": lam_max,
        "n_nonpositive": 0,
        "by_pol": by_pol,
        "Z_1": z1,
        "Z_3": z3,
        "Z_0": z0,
    }


def _build_site_k_and_w_derivs(blocks: dict[str, Any], ell_w: float) -> dict[str, Any]:
    """Build exact N x N matrices B, W, W^2, K and their 1st/2nd field derivatives."""
    n = int(blocks["N"])
    B0 = blocks["B0"]  # float64
    D0 = blocks["D0"]  # list of 5 complex128 (pure real skew-sym)
    c = _c_wilson(ell_w)

    B0sq = B0 @ B0
    W0 = M_VAL * np.eye(n, dtype=np.float64) + c * B0sq
    W2_0 = W0 @ W0
    K0 = sum((dm.conj().T @ dm for dm in D0), np.zeros((n, n), dtype=np.complex128)).real

    pol_out: dict[int, dict[str, np.ndarray]] = {}
    for pol, pd in blocks["pol"].items():
        B1 = pd["B1"]
        B2 = pd["B2"]
        D1 = pd["D1"]
        D2 = pd["D2"]

        W1 = c * (B0 @ B1 + B1 @ B0)
        W2 = c * (B0 @ B2 + B2 @ B0 + 2.0 * (B1 @ B1))
        W2_1 = W0 @ W1 + W1 @ W0
        W2_2 = W0 @ W2 + W2 @ W0 + 2.0 * (W1 @ W1)

        K1 = np.zeros((n, n), dtype=np.complex128)
        K2 = np.zeros((n, n), dtype=np.complex128)
        for mu in range(5):
            d0m = D0[mu]
            d1m = D1[mu]
            d2m = D2[mu]
            K1 += d0m.conj().T @ d1m + d1m.conj().T @ d0m
            K2 += d0m.conj().T @ d2m + d2m.conj().T @ d0m + 2.0 * (d1m.conj().T @ d1m)

        pol_out[pol] = {
            "W1": W1,
            "W2": W2,
            "W2_1": W2_1,
            "W2_2": W2_2,
            "K1": K1,
            "K2": K2,
        }

    return {
        "N": n,
        "ell_W": ell_w,
        "c": c,
        "B0": B0,
        "W0": W0,
        "W2_0": W2_0,
        "K0": K0,
        "pol": pol_out,
    }


def _assemble_4n_kron(n: int, base_n: np.ndarray, extra_terms: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    """Assemble 4N x 4N matrix = base_n (x) I_4 + sum (mat_n (x) g4)."""
    out = np.zeros((4 * n, 4 * n), dtype=np.complex128)
    for k in range(4):
        out[k::4, k::4] = base_n
    for mat_n, g4 in extra_terms:
        for r_i in range(4):
            for c_i in range(4):
                gv = g4[r_i, c_i]
                if gv != 0.0j:
                    out[r_i::4, c_i::4] += gv * mat_n
    return out


def build_stage2_4n_components(
    blocks: dict[str, Any], kw: dict[str, Any]
) -> dict[str, Any]:
    """
    Build exact 4N x 4N Hermitian components C_s^{(d)} and C_W^{(d)} (d=0,1,2) and
    verify algebraic operator-split identity against direct Q = H^dag H to machine precision.
    """
    n = int(blocks["N"])
    D0 = blocks["D0"]
    W0 = kw["W0"]

    # Zero-field commutators
    cs0_terms = []
    for mu, nu, gpair in GAM_PAIRS:
        comm0 = D0[mu] @ D0[nu] - D0[nu] @ D0[mu]
        cs0_terms.append((-comm0, gpair))
    cw0_terms = []
    for mu in range(5):
        commw0 = W0 @ D0[mu] - D0[mu] @ W0
        cw0_terms.append((commw0, GAM5[mu]))

    Cs0 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cs0_terms)
    CW0 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cw0_terms)

    # Check zero-field norms, Hermiticity, spin-tracelessness, and H^dag H identity
    herm_errs = [
        float(np.max(np.abs(Cs0 - Cs0.conj().T))),
        float(np.max(np.abs(CW0 - CW0.conj().T))),
    ]
    trspin_errs = [
        float(np.max(np.abs(sum(Cs0[k::4, k::4] for k in range(4))))),
        float(np.max(np.abs(sum(CW0[k::4, k::4] for k in range(4))))),
    ]
    H0 = _assemble_4n_kron(n, W0, [(D0[mu], GAM5[mu]) for mu in range(5)])
    Q0_direct = _zmm_ah(H0, H0)
    Q0_split = _assemble_4n_kron(n, kw["K0"] + kw["W2_0"], []) + Cs0 + CW0
    split_errs = [float(np.max(np.abs(Q0_direct - Q0_split)))]

    pol_4n: dict[int, dict[str, np.ndarray]] = {}
    for pol, pd in blocks["pol"].items():
        D1 = pd["D1"]
        D2 = pd["D2"]
        W1 = kw["pol"][pol]["W1"]
        W2 = kw["pol"][pol]["W2"]

        cs1_terms = []
        cs2_terms = []
        for mu, nu, gpair in GAM_PAIRS:
            x1 = (
                (D1[mu] @ D0[nu] - D0[nu] @ D1[mu])
                + (D0[mu] @ D1[nu] - D1[nu] @ D0[mu])
            )
            x2 = (
                (D2[mu] @ D0[nu] - D0[nu] @ D2[mu])
                + 2.0 * (D1[mu] @ D1[nu] - D1[nu] @ D1[mu])
                + (D0[mu] @ D2[nu] - D2[nu] @ D0[mu])
            )
            cs1_terms.append((-x1, gpair))
            cs2_terms.append((-x2, gpair))

        cw1_terms = []
        cw2_terms = []
        for mu in range(5):
            y1 = (W1 @ D0[mu] - D0[mu] @ W1) + (W0 @ D1[mu] - D1[mu] @ W0)
            y2 = (
                (W2 @ D0[mu] - D0[mu] @ W2)
                + 2.0 * (W1 @ D1[mu] - D1[mu] @ W1)
                + (W0 @ D2[mu] - D2[mu] @ W0)
            )
            cw1_terms.append((y1, GAM5[mu]))
            cw2_terms.append((y2, GAM5[mu]))

        Cs1 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cs1_terms)
        Cs2 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cs2_terms)
        CW1 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cw1_terms)
        CW2 = _assemble_4n_kron(n, np.zeros((n, n), dtype=np.complex128), cw2_terms)

        herm_errs.extend(
            [
                float(np.max(np.abs(Cs1 - Cs1.conj().T))),
                float(np.max(np.abs(Cs2 - Cs2.conj().T))),
                float(np.max(np.abs(CW1 - CW1.conj().T))),
                float(np.max(np.abs(CW2 - CW2.conj().T))),
            ]
        )
        trspin_errs.extend(
            [
                float(np.max(np.abs(sum(Cs1[k::4, k::4] for k in range(4))))),
                float(np.max(np.abs(sum(Cs2[k::4, k::4] for k in range(4))))),
                float(np.max(np.abs(sum(CW1[k::4, k::4] for k in range(4))))),
                float(np.max(np.abs(sum(CW2[k::4, k::4] for k in range(4))))),
            ]
        )

        # Verify exact algebraic split against direct H1, H2 derivatives
        H1 = _assemble_4n_kron(n, W1, [(D1[mu], GAM5[mu]) for mu in range(5)])
        H2 = _assemble_4n_kron(n, W2, [(D2[mu], GAM5[mu]) for mu in range(5)])
        Q1_direct = _zmm_ah(H0, H1) + _zmm_ah(H1, H0)
        Q2_direct = _zmm_ah(H0, H2) + _zmm_ah(H2, H0) + 2.0 * _zmm_ah(H1, H1)
        kw1_4 = _assemble_4n_kron(n, kw["pol"][pol]["K1"] + kw["pol"][pol]["W2_1"], [])
        kw2_4 = _assemble_4n_kron(n, kw["pol"][pol]["K2"] + kw["pol"][pol]["W2_2"], [])
        split_errs.append(float(np.max(np.abs(Q1_direct - (kw1_4 + Cs1 + CW1)))))
        split_errs.append(float(np.max(np.abs(Q2_direct - (kw2_4 + Cs2 + CW2)))))

        pol_4n[pol] = {
            "Cs1": Cs1,
            "Cs2": Cs2,
            "CW1": CW1,
            "CW2": CW2,
        }

    return {
        "Cs0": Cs0,
        "CW0": CW0,
        "pol": pol_4n,
        "commutator_norms": {
            "Cs0_rms_frob": float(np.linalg.norm(Cs0) / math.sqrt(4.0 * n)),
            "CW0_rms_frob": float(np.linalg.norm(CW0) / math.sqrt(4.0 * n)),
            "Cs0_max_abs": float(np.max(np.abs(Cs0))),
            "CW0_max_abs": float(np.max(np.abs(CW0))),
        },
        "algebraic_audit": {
            "max_hermiticity_err": _safe_max(herm_errs, "herm_errs"),
            "max_spin_trace_err": _safe_max(trspin_errs, "trspin_errs"),
            "max_Q_split_identity_err": _safe_max(split_errs, "split_errs"),
        },
    }


def eval_stage1_scalar_pair(
    mesh: dict[str, Any],
    tw: str,
    branches: tuple[str, ...] = BRANCHES,
    n_ref_for_scaled: int = 576,
    pols: tuple[int, ...] = (1, 3),
    phi_override: dict[int, np.ndarray] | None = None,
) -> dict[str, Any]:
    """
    Evaluate scalar-size N x N operators: boson (`B + m^2`, fac=+4), orbital `B` (`B + W^2`,
    fac=-4, with direct-vs-chain-rule audit), and spin-trace `K` (`K + W^2`, fac=-4).
    """
    phi_map = (
        phi_override
        if phi_override is not None
        else {p: _wave_edge_phase(mesh, p, broken_midpoint=False) for p in pols}
    )
    blocks = assemble_site_blocks_and_derivs(mesh, tw, phi_map)
    n = int(blocks["N"])
    B0 = blocks["B0"]

    # Boson (independent of ell_W)
    bos_res = eval_hermitian_spectral_hessian(
        B0 + (M_VAL * M_VAL) * np.eye(n, dtype=np.float64),
        {p: (blocks["pol"][p]["B1"], blocks["pol"][p]["B2"]) for p in pols},
        fac=4.0,
        is_real_m0=True,
    )

    # Also compute B eigenbasis once for independent chain-rule cross-check of orbital B + W^2
    e_b, u_b = sla.eigh(0.5 * (B0 + B0.T), driver="evd", check_finite=False)
    b_gap = e_b[:, None] - e_b[None, :]
    b_near = np.abs(b_gap) < 1e-8 * (1.0 + 0.5 * np.abs(e_b[:, None] + e_b[None, :]))
    b_meas = {}
    for p in pols:
        b1_eig = u_b.T @ (blocks["pol"][p]["B1"] @ u_b)
        b1_abs2 = b1_eig.real * b1_eig.real + b1_eig.imag * b1_eig.imag
        b2_diag = np.einsum("ij,ij->j", u_b, (blocks["pol"][p]["B2"].real @ u_b))
        b_meas[p] = (b1_abs2, b2_diag)

    by_branch: dict[str, Any] = {}
    for br in branches:
        ell_w = _ell_w_for_branch(br, n_ref_for_scaled)
        kw = _build_site_k_and_w_derivs(blocks, ell_w)
        c = kw["c"]

        # Direct Hermitian Hessian on B + W^2
        b_res = eval_hermitian_spectral_hessian(
            B0 + kw["W2_0"],
            {p: (blocks["pol"][p]["B1"] + kw["pol"][p]["W2_1"], blocks["pol"][p]["B2"] + kw["pol"][p]["W2_2"]) for p in pols},
            fac=-4.0,
            is_real_m0=True,
        )

        # Independent chain-rule check on B eigenbasis
        w_e = M_VAL + c * e_b * e_b
        lam_e = e_b + w_e * w_e
        g_e, dg_e = _k0_weights(lam_e)
        hp_e = 1.0 + 4.0 * c * e_b * w_e
        hpp_e = 4.0 * c * (w_e + 2.0 * c * e_b * e_b)
        phi_p = g_e * hp_e
        phi_pp = dg_e * (hp_e * hp_e) + g_e * hpp_e
        dd_phi = np.divide(phi_p[:, None] - phi_p[None, :], np.where(b_near, 1.0, b_gap))
        dd_phi = np.where(b_near, 0.5 * (phi_pp[:, None] + phi_pp[None, :]), dd_phi)
        chain_diffs = []
        for p in pols:
            b1_abs2, b2_diag = b_meas[p]
            z_chain = (-4.0 / VOL_5D) * (float(np.dot(phi_p, b2_diag)) + float(np.sum(dd_phi * b1_abs2)))
            chain_diffs.append(abs(z_chain - b_res["by_pol"][str(p)]["Z"]))
        b_chain_err = _safe_max(chain_diffs, f"b_chain_err_{br}")

        # Direct Hermitian Hessian on K + W^2
        k_res = eval_hermitian_spectral_hessian(
            kw["K0"] + kw["W2_0"],
            {p: (kw["pol"][p]["K1"] + kw["pol"][p]["W2_1"], kw["pol"][p]["K2"] + kw["pol"][p]["W2_2"]) for p in pols},
            fac=-4.0,
            is_real_m0=True,
        )
        by_branch[br] = {
            "ell_W": ell_w,
            "B": b_res,
            "K": k_res,
            "B_direct_vs_chain_max_abs_diff": b_chain_err,
        }

    return {"bos": bos_res, "by_branch": by_branch}


def eval_stage2_full_decomposition(
    mesh: dict[str, Any],
    tw: str,
    branches: tuple[str, ...] = BRANCHES,
    n_ref_for_scaled: int = 576,
    pols: tuple[int, ...] = (1, 3),
    phi_override: dict[int, np.ndarray] | None = None,
) -> dict[str, Any]:
    """
    Evaluate all 8 Stage 2 operators (K-base: K, K_Cs, K_CW, Full; B-base: B, B_Cs, B_CW, B_Sigma)
    plus boson, exact algebraic-split audits, commutator norms, increments, and non-additive remainders.
    """
    phi_map = (
        phi_override
        if phi_override is not None
        else {p: _wave_edge_phase(mesh, p, broken_midpoint=False) for p in pols}
    )
    blocks = assemble_site_blocks_and_derivs(mesh, tw, phi_map)
    n = int(blocks["N"])
    B0 = blocks["B0"]

    bos_res = eval_hermitian_spectral_hessian(
        B0 + (M_VAL * M_VAL) * np.eye(n, dtype=np.float64),
        {p: (blocks["pol"][p]["B1"], blocks["pol"][p]["B2"]) for p in pols},
        fac=4.0,
        is_real_m0=True,
    )

    by_branch: dict[str, Any] = {}
    for br in branches:
        ell_w = _ell_w_for_branch(br, n_ref_for_scaled)
        kw = _build_site_k_and_w_derivs(blocks, ell_w)
        comp = build_stage2_4n_components(blocks, kw)

        # Scalar-size endpoints (fac=-4)
        res_K = eval_hermitian_spectral_hessian(
            kw["K0"] + kw["W2_0"],
            {p: (kw["pol"][p]["K1"] + kw["pol"][p]["W2_1"], kw["pol"][p]["K2"] + kw["pol"][p]["W2_2"]) for p in pols},
            fac=-4.0,
            is_real_m0=True,
        )
        res_B = eval_hermitian_spectral_hessian(
            B0 + kw["W2_0"],
            {p: (blocks["pol"][p]["B1"] + kw["pol"][p]["W2_1"], blocks["pol"][p]["B2"] + kw["pol"][p]["W2_2"]) for p in pols},
            fac=-4.0,
            is_real_m0=True,
        )

        # Build 4N x 4N K-base & B-base diagonal blocks once
        K_base_0 = _assemble_4n_kron(n, kw["K0"] + kw["W2_0"], [])
        B_base_0 = _assemble_4n_kron(n, B0 + kw["W2_0"], [])
        K_base_1 = {p: _assemble_4n_kron(n, kw["pol"][p]["K1"] + kw["pol"][p]["W2_1"], []) for p in pols}
        K_base_2 = {p: _assemble_4n_kron(n, kw["pol"][p]["K2"] + kw["pol"][p]["W2_2"], []) for p in pols}
        B_base_1 = {p: _assemble_4n_kron(n, blocks["pol"][p]["B1"] + kw["pol"][p]["W2_1"], []) for p in pols}
        B_base_2 = {p: _assemble_4n_kron(n, blocks["pol"][p]["B2"] + kw["pol"][p]["W2_2"], []) for p in pols}

        Cs0, CW0 = comp["Cs0"], comp["CW0"]
        p4 = comp["pol"]

        # 6 spinor 4N x 4N solves (fac=-1)
        res_K_Cs = eval_hermitian_spectral_hessian(
            K_base_0 + Cs0,
            {p: (K_base_1[p] + p4[p]["Cs1"], K_base_2[p] + p4[p]["Cs2"]) for p in pols},
            fac=-1.0,
        )
        res_K_CW = eval_hermitian_spectral_hessian(
            K_base_0 + CW0,
            {p: (K_base_1[p] + p4[p]["CW1"], K_base_2[p] + p4[p]["CW2"]) for p in pols},
            fac=-1.0,
        )
        res_Full = eval_hermitian_spectral_hessian(
            K_base_0 + Cs0 + CW0,
            {
                p: (
                    K_base_1[p] + p4[p]["Cs1"] + p4[p]["CW1"],
                    K_base_2[p] + p4[p]["Cs2"] + p4[p]["CW2"],
                )
                for p in pols
            },
            fac=-1.0,
        )
        res_B_Cs = eval_hermitian_spectral_hessian(
            B_base_0 + Cs0,
            {p: (B_base_1[p] + p4[p]["Cs1"], B_base_2[p] + p4[p]["Cs2"]) for p in pols},
            fac=-1.0,
        )
        res_B_CW = eval_hermitian_spectral_hessian(
            B_base_0 + CW0,
            {p: (B_base_1[p] + p4[p]["CW1"], B_base_2[p] + p4[p]["CW2"]) for p in pols},
            fac=-1.0,
        )
        res_B_Sigma = eval_hermitian_spectral_hessian(
            B_base_0 + Cs0 + CW0,
            {
                p: (
                    B_base_1[p] + p4[p]["Cs1"] + p4[p]["CW1"],
                    B_base_2[p] + p4[p]["Cs2"] + p4[p]["CW2"],
                )
                for p in pols
            },
            fac=-1.0,
        )

        ops = {
            "K": res_K,
            "K_Cs": res_K_Cs,
            "K_CW": res_K_CW,
            "Full": res_Full,
            "B": res_B,
            "B_Cs": res_B_Cs,
            "B_CW": res_B_CW,
            "B_Sigma": res_B_Sigma,
        }

        def _decomp_summary(base_k: str, cs_k: str, cw_k: str, tot_k: str) -> dict[str, Any]:
            z_b = ops[base_k]["Z_0"]
            z_cs = ops[cs_k]["Z_0"]
            z_cw = ops[cw_k]["Z_0"]
            z_t = ops[tot_k]["Z_0"]
            d_cs = (z_cs - z_b) if (z_cs is not None and z_b is not None) else None
            d_cw = (z_cw - z_b) if (z_cw is not None and z_b is not None) else None
            d_sig = (z_t - z_b) if (z_t is not None and z_b is not None) else None
            rem = (
                (z_t - z_cs - z_cw + z_b)
                if (z_t is not None and z_cs is not None and z_cw is not None and z_b is not None)
                else None
            )
            return {
                "all_positive_definite": bool(
                    ops[base_k]["positive_definite"]
                    and ops[cs_k]["positive_definite"]
                    and ops[cw_k]["positive_definite"]
                    and ops[tot_k]["positive_definite"]
                ),
                "Z0_base": z_b,
                "Z0_plus_Cs": z_cs,
                "Z0_plus_CW": z_cw,
                "Z0_plus_Sigma": z_t,
                "dZ0_Cs": d_cs,
                "dZ0_CW": d_cw,
                "dZ0_Sigma": d_sig,
                "R_nonadd": rem,
            }

        k_dec = _decomp_summary("K", "K_Cs", "K_CW", "Full")
        b_dec = _decomp_summary("B", "B_Cs", "B_CW", "B_Sigma")
        cross_interaction = {
            "dZ0_Sigma_K_minus_B": (
                (k_dec["dZ0_Sigma"] - b_dec["dZ0_Sigma"])
                if (k_dec["dZ0_Sigma"] is not None and b_dec["dZ0_Sigma"] is not None)
                else None
            ),
            "dZ0_Cs_K_minus_B": (
                (k_dec["dZ0_Cs"] - b_dec["dZ0_Cs"])
                if (k_dec["dZ0_Cs"] is not None and b_dec["dZ0_Cs"] is not None)
                else None
            ),
            "dZ0_CW_K_minus_B": (
                (k_dec["dZ0_CW"] - b_dec["dZ0_CW"])
                if (k_dec["dZ0_CW"] is not None and b_dec["dZ0_CW"] is not None)
                else None
            ),
            "R_nonadd_K_minus_B": (
                (k_dec["R_nonadd"] - b_dec["R_nonadd"])
                if (k_dec["R_nonadd"] is not None and b_dec["R_nonadd"] is not None)
                else None
            ),
        }

        by_branch[br] = {
            "ell_W": ell_w,
            "algebraic_audit": comp["algebraic_audit"],
            "commutator_norms": comp["commutator_norms"],
            "operators": ops,
            "K_base_decomposition": k_dec,
            "B_base_decomposition": b_dec,
            "cross_base_interaction": cross_interaction,
        }

    return {"bos": bos_res, "by_branch": by_branch}


# ---------------------------------------------------------------------------
# Section 6: Controls C1-C5 (paired PASS + MUST-FAIL across all operators)
# ---------------------------------------------------------------------------

def _finite_field_richardson_z(
    mesh: dict[str, Any],
    tw: str,
    phi: np.ndarray,
    ell_w: float,
    op_name: str,
    h1: float = 0.02,
    h2: float = 0.01,
) -> dict[str, Any]:
    """Independent finite-field Richardson 2nd-derivative check of Tr[-2 K_0(2a sqrt(M(F)))]."""
    fac = 4.0 if op_name == "bos" else (-4.0 if op_name in ("B", "K") else -1.0)

    def _tr(f_amp: float) -> tuple[float, float]:
        B_f, D_f = assemble_finite_field_blocks(mesh, tw, phi, f_amp)
        M_f = build_finite_field_operator_matrix(B_f, D_f, ell_w, op_name)
        e_f = sla.eigvalsh(M_f, check_finite=False)
        lam_min = float(e_f[0])
        if lam_min <= 0.0:
            return float("nan"), lam_min
        val = float((-2.0 * fac / VOL_5D) * float(np.sum(sp.k0(2.0 * A_CUT * np.sqrt(e_f)))))
        return val, lam_min

    t0, lmin0 = _tr(0.0)
    if lmin0 <= 0.0 or not math.isfinite(t0):
        return {"positive_definite": False, "lambda_min_0": lmin0, "Z_fd": None, "evenness_err": None}

    tp1, lmp1 = _tr(h1)
    tm1, lmm1 = _tr(-h1)
    tp2, lmp2 = _tr(h2)
    tm2, lmm2 = _tr(-h2)
    if min(lmp1, lmm1, lmp2, lmm2) <= 0.0:
        return {
            "positive_definite": False,
            "lambda_min_0": lmin0,
            "Z_fd": None,
            "evenness_err": None,
        }
    s1 = (tp1 + tm1 - 2.0 * t0) / (h1 * h1)
    s2 = (tp2 + tm2 - 2.0 * t0) / (h2 * h2)
    z_rich = _require_finite_float((4.0 * s2 - s1) / 3.0, f"fd_rich_{op_name}")
    even_err = _safe_max([abs(tp1 - tm1), abs(tp2 - tm2)], f"fd_even_{op_name}")
    step_abs = abs(s2 - s1)
    return {
        "positive_definite": True,
        "lambda_min_0": lmin0,
        "Z_fd": z_rich,
        "evenness_err": even_err,
        "step_abs_diff": step_abs,
    }


def _rotate_13_quarter_turn_coords(pts_frac: np.ndarray) -> np.ndarray:
    """Proper SO(5) quarter-turn in (1, 3): (x0, x1, x2, x3, x4) -> (x0, (1 - x3) % 1, x2, x1, x4)."""
    out = pts_frac.copy()
    out[:, 1] = np.mod(1.0 - pts_frac[:, 3], 1.0)
    out[:, 3] = pts_frac[:, 1]
    return out


def run_controls_c2_c3_c4(
    up_payload: dict[str, Any],
    up_manifest: dict[str, Any],
    eng: Any,
) -> dict[str, Any]:
    """
    Run C2 (finite-field Richardson FD), C3 (exact U(1) pure-gauge vs MUST-FAIL broken midpoint),
    and C4 (proper 1 <-> 3 quarter-turn rotation) across all operators on N=144 & D_5 M=2.
    """
    # Build N=144 raw s=0, fresh s=0, fresh s=+0.05, plus D_5 M=2 (N=16)
    p_r0, l_r0, _, _ = extract_58h2b_state(up_payload, up_manifest, 144, "p58_vision_s0", "raw", 0.0)
    p_f0, l_f0, _, _ = extract_58h2b_state(up_payload, up_manifest, 144, "p58_vision_s0", "fresh_box_32", 0.0)
    p_fp, l_fp, _, _ = extract_58h2b_state(up_payload, up_manifest, 144, "p58_vision_s0", "fresh_box_32", 0.05)

    mesh_r0 = build_voronoi_mesh_from_coords(p_r0, l_r0, eng)
    mesh_f0 = build_voronoi_mesh_from_coords(p_f0, l_f0, eng)
    mesh_fp = build_voronoi_mesh_from_coords(p_fp, l_fp, eng)
    mesh_fm_rot = build_voronoi_mesh_from_coords(
        _rotate_13_quarter_turn_coords(p_fp), _box_ls_for_strain(-0.05), eng
    )
    mesh_d5_16 = build_ordered_d5_mesh(2, eng)

    # --- C2: Direct finite-field Richardson FD check ---
    c2_cases: list[dict[str, Any]] = []
    c2_an_fd_diffs: list[float] = []
    c2_even_errs: list[float] = []
    c2_targets = [
        ("D5_M2_N16", mesh_d5_16, "001", "fixed", ELL_W_FIXED, 1),
        ("D5_M2_N16", mesh_d5_16, "111", "scaled", ELL_W_SCALED_576, 3),
        ("N144_raw_s0", mesh_r0, "001", "fixed", ELL_W_FIXED, 1),
        ("N144_fresh_s0", mesh_f0, "111", "fixed", ELL_W_FIXED, 3),
        ("N144_fresh_s0", mesh_f0, "001", "scaled", ELL_W_SCALED_576, 1),
    ]
    for label, mesh, tw, br_lbl, ell_w, pol in c2_targets:
        phi_p = _wave_edge_phase(mesh, pol, broken_midpoint=False)
        st2 = eval_stage2_full_decomposition(
            mesh,
            tw,
            branches=(br_lbl,),
            n_ref_for_scaled=576,
            pols=(pol,),
            phi_override={pol: phi_p},
        )
        ops_an = {"bos": st2["bos"], **st2["by_branch"][br_lbl]["operators"]}
        for op_name in CONTROL_ALL_OPS:
            an_rec = ops_an[op_name]
            fd_rec = _finite_field_richardson_z(mesh, tw, phi_p, ell_w, op_name)
            if an_rec["positive_definite"] != fd_rec["positive_definite"]:
                raise RuntimeError(
                    f"C2 positivity mismatch on {label}/{tw}/{br_lbl}/{op_name}"
                )
            if an_rec["positive_definite"]:
                z_an = float(an_rec["by_pol"][str(pol)]["Z"])
                z_fd = float(fd_rec["Z_fd"])
                diff = abs(z_an - z_fd)
                c2_an_fd_diffs.append(diff)
                c2_even_errs.append(float(fd_rec["evenness_err"]))
            else:
                z_an = None
                z_fd = None
                diff = None
            c2_cases.append(
                {
                    "mesh_label": label,
                    "twist": tw,
                    "branch": br_lbl,
                    "ell_W": ell_w,
                    "pol": pol,
                    "operator": op_name,
                    "positive_definite": an_rec["positive_definite"],
                    "lambda_min": an_rec["lambda_min"],
                    "Z_analytic": z_an,
                    "Z_fd": z_fd,
                    "abs_diff": diff,
                    "evenness_err": fd_rec["evenness_err"],
                }
            )

    c2_max_diff = _safe_max(c2_an_fd_diffs, "c2_an_fd_diffs")
    c2_max_even = _safe_max(c2_even_errs, "c2_even_errs")
    c2_passed = bool(len(c2_an_fd_diffs) >= 30 and c2_max_diff < 1e-8 and c2_max_even < 1e-13)

    # --- C3: Exact U(1) pure-gauge invariance vs MUST-FAIL broken midpoint ---
    c3_cases: list[dict[str, Any]] = []
    c3_pure_vals: list[float] = []
    c3_eig_inv_errs: list[float] = []
    c3_broken_vals: list[float] = []
    c3_targets = [
        ("N144_raw_s0", mesh_r0, "001", "fixed", ELL_W_FIXED),
        ("N144_fresh_s0", mesh_f0, "111", "scaled", ELL_W_SCALED_576),
    ]
    for label, mesh, tw, br_lbl, ell_w in c3_targets:
        phi_pure = _pure_gauge_edge_phase(mesh, broken_midpoint=False)
        phi_broken = _pure_gauge_edge_phase(mesh, broken_midpoint=True)
        st_pure = eval_stage2_full_decomposition(
            mesh, tw, branches=(br_lbl,), n_ref_for_scaled=576, pols=(1,), phi_override={1: phi_pure}
        )
        st_brk = eval_stage2_full_decomposition(
            mesh, tw, branches=(br_lbl,), n_ref_for_scaled=576, pols=(1,), phi_override={1: phi_broken}
        )
        ops_p = {"bos": st_pure["bos"], **st_pure["by_branch"][br_lbl]["operators"]}
        ops_b = {"bos": st_brk["bos"], **st_brk["by_branch"][br_lbl]["operators"]}
        # Also verify exact finite-field eigenvalue invariance under F = 0.37 pure gauge!
        B0_f, D0_f = assemble_finite_field_blocks(mesh, tw, phi_pure, 0.0)
        Bp_f, Dp_f = assemble_finite_field_blocks(mesh, tw, phi_pure, 0.37)
        for op_name in CONTROL_ALL_OPS:
            e0 = sla.eigvalsh(build_finite_field_operator_matrix(B0_f, D0_f, ell_w, op_name), check_finite=False)
            ep = sla.eigvalsh(build_finite_field_operator_matrix(Bp_f, Dp_f, ell_w, op_name), check_finite=False)
            eig_err = float(np.max(np.abs(ep - e0)))
            c3_eig_inv_errs.append(eig_err)
            an_p = ops_p[op_name]
            an_b = ops_b[op_name]
            if an_p["positive_definite"]:
                zp = abs(float(an_p["by_pol"]["1"]["Z"]))
                zb = abs(float(an_b["by_pol"]["1"]["Z"]))
                c3_pure_vals.append(zp)
                c3_broken_vals.append(zb)
            else:
                zp = None
                zb = None
            c3_cases.append(
                {
                    "mesh_label": label,
                    "twist": tw,
                    "branch": br_lbl,
                    "ell_W": ell_w,
                    "operator": op_name,
                    "positive_definite": an_p["positive_definite"],
                    "eig_invariance_F037_max_abs_diff": eig_err,
                    "abs_Z_pure_gauge": zp,
                    "abs_Z_broken_midpoint": zb,
                }
            )

    c3_max_pure = _safe_max(c3_pure_vals, "c3_pure_vals")
    c3_max_eig = _safe_max(c3_eig_inv_errs, "c3_eig_inv_errs")
    c3_min_broken = _safe_min(c3_broken_vals, "c3_broken_vals")
    c3_ratio = c3_min_broken / max(c3_max_pure, 1e-16)
    c3_passed = bool(c3_max_pure < 1e-10 and c3_max_eig < 1e-11 and c3_min_broken > 5e-7 and c3_ratio > 1e4)

    # --- C4: Proper 1 <-> 3 quarter-turn rotation on strained N=144 (s = +0.05 vs -0.05) ---
    c4_cases: list[dict[str, Any]] = []
    c4_z_swap_errs: list[float] = []
    c4_e_neg_errs: list[float] = []
    for tw in TWISTS:
        st_p = eval_stage2_full_decomposition(mesh_fp, tw, branches=("fixed",), n_ref_for_scaled=576, pols=(1, 3))
        st_m = eval_stage2_full_decomposition(mesh_fm_rot, tw, branches=("fixed",), n_ref_for_scaled=576, pols=(1, 3))
        ops_p = {"bos": st_p["bos"], **st_p["by_branch"]["fixed"]["operators"]}
        ops_m = {"bos": st_m["bos"], **st_m["by_branch"]["fixed"]["operators"]}
        for op_name in CONTROL_ALL_OPS:
            rp = ops_p[op_name]
            rm = ops_m[op_name]
            if rp["positive_definite"] != rm["positive_definite"]:
                raise RuntimeError(f"C4 positivity mismatch under 1<->3 rotation on {tw}/{op_name}")
            if rp["positive_definite"]:
                z1p, z3p = float(rp["Z_1"]), float(rp["Z_3"])
                z1m, z3m = float(rm["Z_1"]), float(rm["Z_3"])
                ep = math.exp(-0.1) * z3p - math.exp(0.1) * z1p
                em = math.exp(0.1) * z3m - math.exp(-0.1) * z1m
                z_err = _safe_max([abs(z1p - z3m), abs(z3p - z1m)], f"c4_z_{tw}_{op_name}")
                e_err = abs(ep + em)
                c4_z_swap_errs.append(z_err)
                c4_e_neg_errs.append(e_err)
            else:
                z_err = None
                e_err = None
            c4_cases.append(
                {
                    "twist": tw,
                    "branch": "fixed",
                    "ell_W": ELL_W_FIXED,
                    "operator": op_name,
                    "positive_definite": rp["positive_definite"],
                    "Z_swap_max_abs_diff": z_err,
                    "E_negation_abs_diff": e_err,
                }
            )

    c4_max_z = _safe_max(c4_z_swap_errs, "c4_z_swap_errs")
    c4_max_e = _safe_max(c4_e_neg_errs, "c4_e_neg_errs")
    c4_passed = bool(c4_max_z < 1e-12 and c4_max_e < 1e-12)

    return {
        "C2_finite_field_fd": {
            "passed": c2_passed,
            "n_cases": len(c2_cases),
            "n_positive_checked": len(c2_an_fd_diffs),
            "max_an_vs_fd_abs_diff": c2_max_diff,
            "max_evenness_err": c2_max_even,
            "cases": c2_cases,
        },
        "C3_pure_gauge_vs_broken_midpoint": {
            "passed": c3_passed,
            "n_cases": len(c3_cases),
            "max_abs_Z_pure_gauge": c3_max_pure,
            "max_eig_invariance_F037": c3_max_eig,
            "min_abs_Z_broken_midpoint": c3_min_broken,
            "broken_over_pure_ratio": c3_ratio,
            "cases": c3_cases,
        },
        "C4_axis_swap_quarter_turn": {
            "passed": c4_passed,
            "n_cases": len(c4_cases),
            "max_Z_swap_abs_diff": c4_max_z,
            "max_E_negation_abs_diff": c4_max_e,
            "cases": c4_cases,
        },
    }


# ---------------------------------------------------------------------------
# Section 7: Parallel Stage 1 & Stage 2 workers + Aggregation
# ---------------------------------------------------------------------------

def _stage1_worker(
    task: tuple[str, str, float, np.ndarray, np.ndarray, dict[str, Any], str, bool, str],
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    seed_id, prep, s_val, pts_frac, box_ls, up_by_branch, m_key, keep_mesh, eng_path_str = task
    eng = load_pinned_engine(pathlib.Path(eng_path_str))
    mesh = build_voronoi_mesh_from_coords(pts_frac, box_ls, eng)
    coord_sha = _array_digest(pts_frac)

    by_twist: dict[str, Any] = {}
    bos_parity_errs: list[float] = []
    b_chain_errs: list[float] = []
    for tw in TWISTS:
        res = eval_stage1_scalar_pair(mesh, tw, branches=BRANCHES, n_ref_for_scaled=576, pols=(1, 3))
        # Verify exact boson parity against committed 58H-2B archive on both branches & pols
        for br in BRANCHES:
            up_bos = up_by_branch[br][tw]["K0_fixed"]["bos"]
            bos_parity_errs.append(abs(float(res["bos"]["Z_1"]) - float(up_bos["Z_1"])))
            bos_parity_errs.append(abs(float(res["bos"]["Z_3"]) - float(up_bos["Z_3"])))
            b_chain_errs.append(float(res["by_branch"][br]["B_direct_vs_chain_max_abs_diff"]))
        # Store compact exact Z_1, Z_3, Z_0, E, lambda_min + archived VR2 reference
        tw_out: dict[str, Any] = {
            "bos": {
                "Z_1": res["bos"]["Z_1"],
                "Z_3": res["bos"]["Z_3"],
                "Z_0": res["bos"]["Z_0"],
                "E": math.exp(-2.0 * s_val) * float(res["bos"]["Z_3"]) - math.exp(2.0 * s_val) * float(res["bos"]["Z_1"]),
                "lambda_min": res["bos"]["lambda_min"],
            },
            "by_branch": {},
        }
        for br in BRANCHES:
            br_r = res["by_branch"][br]
            up_ferm = up_by_branch[br][tw]["K0_fixed"]["ferm"]
            z1_vr2 = float(up_ferm["Z_1"])
            z3_vr2 = float(up_ferm["Z_3"])
            tw_out["by_branch"][br] = {
                "ell_W": br_r["ell_W"],
                "B": {
                    "Z_1": br_r["B"]["Z_1"],
                    "Z_3": br_r["B"]["Z_3"],
                    "Z_0": br_r["B"]["Z_0"],
                    "E": math.exp(-2.0 * s_val) * float(br_r["B"]["Z_3"]) - math.exp(2.0 * s_val) * float(br_r["B"]["Z_1"]),
                    "lambda_min": br_r["B"]["lambda_min"],
                    "positive_definite": br_r["B"]["positive_definite"],
                },
                "K": {
                    "Z_1": br_r["K"]["Z_1"],
                    "Z_3": br_r["K"]["Z_3"],
                    "Z_0": br_r["K"]["Z_0"],
                    "E": math.exp(-2.0 * s_val) * float(br_r["K"]["Z_3"]) - math.exp(2.0 * s_val) * float(br_r["K"]["Z_1"]),
                    "lambda_min": br_r["K"]["lambda_min"],
                    "positive_definite": br_r["K"]["positive_definite"],
                },
                "VR2_archived": {
                    "Z_1": z1_vr2,
                    "Z_3": z3_vr2,
                    "Z_0": 0.5 * (z1_vr2 + z3_vr2),
                    "E": math.exp(-2.0 * s_val) * z3_vr2 - math.exp(2.0 * s_val) * z1_vr2,
                },
                "B_direct_vs_chain_max_abs_diff": br_r["B_direct_vs_chain_max_abs_diff"],
            }
        by_twist[tw] = tw_out

    rec = {
        "state_key": m_key,
        "N": 576,
        "seed_id": seed_id,
        "seed_index": SEED_INDEX_MAP[seed_id],
        "prep": prep,
        "strain": s_val,
        "strain_key": _strain_key(s_val),
        "coord_sha256": coord_sha,
        "box_Ls": [float(x) for x in box_ls],
        "geom_audit": {
            "n_faces": int(mesh["geom_audit"]["n_faces"]),
            "nonmin_faces": int(mesh["geom_audit"]["nonminimum_face_count"]),
            "vol_sum_rel_err": float(mesh["geom_audit"]["vol_sum_rel_err"]),
            "flux_balance_max_err": float(mesh["geom_audit"]["flux_balance_max_err"]),
            "fermion_slope_tensor_err": float(mesh["geom_audit"]["fermion_slope_tensor_err"]),
            "scalar_slope_tensor_err": float(mesh["geom_audit"]["scalar_slope_tensor_err"]),
            "audit_passed": bool(mesh["geom_audit"]["audit_passed"]),
        },
        "max_bos_parity_err_vs_58h2b": _safe_max(bos_parity_errs, f"bos_parity_{m_key}"),
        "max_B_chain_err": _safe_max(b_chain_errs, f"b_chain_{m_key}"),
        "by_twist": by_twist,
    }
    return rec, (mesh if keep_mesh else None)


def aggregate_stage1(
    stage1_states: dict[str, dict[str, Any]],
    continuum: dict[str, Any],
) -> dict[str, Any]:
    """
    Compute per-seed (Z0, D) for B, K, VR2_archived across all 8 seeds x 2 preps x 2 twists x 2 branches,
    score all 4 prespecified sign predictions per seed and per segregated seed group, and summarize.
    """
    per_seed_rows: list[dict[str, Any]] = []
    # Index states by (seed_id, prep, strain_key)
    by_tuple: dict[tuple[str, str, str], dict[str, Any]] = {}
    for st in stage1_states.values():
        by_tuple[(st["seed_id"], st["prep"], st["strain_key"])] = st

    for seed_id in ALL_SEEDS:
        s_idx = SEED_INDEX_MAP[seed_id]
        for prep in PREPS:
            st_m = by_tuple[(seed_id, prep, "-0.050")]
            st_0 = by_tuple[(seed_id, prep, "+0.000")]
            st_p = by_tuple[(seed_id, prep, "+0.050")]
            for br in BRANCHES:
                sm_br = continuum["by_branch"][br]["by_twist"]
                row_tw = {}
                for tw in TWISTS:
                    b0 = st_0["by_twist"][tw]["by_branch"][br]
                    bm = st_m["by_twist"][tw]["by_branch"][br]
                    bp = st_p["by_twist"][tw]["by_branch"][br]
                    row_tw[tw] = {
                        "Z0_B": float(b0["B"]["Z_0"]),
                        "Z0_K": float(b0["K"]["Z_0"]),
                        "Z0_VR2": float(b0["VR2_archived"]["Z_0"]),
                        "Z0_smooth_orb": float(sm_br[tw]["Z0_orb"]),
                        "Z0_smooth_full": float(sm_br[tw]["Z0_full"]),
                        "D_B": float((bp["B"]["E"] - bm["B"]["E"]) / (2.0 * STRAIN_D)),
                        "D_K": float((bp["K"]["E"] - bm["K"]["E"]) / (2.0 * STRAIN_D)),
                        "D_VR2": float((bp["VR2_archived"]["E"] - bm["VR2_archived"]["E"]) / (2.0 * STRAIN_D)),
                        "D_smooth_orb": float(sm_br[tw]["D_orb"]),
                        "D_smooth_full": float(sm_br[tw]["D_full"]),
                    }

                # Evaluate prespecified directional sign predictions cleanly
                db_001, db_111 = row_tw["001"]["D_B"], row_tw["111"]["D_B"]
                dk_001, dk_111 = row_tw["001"]["D_K"], row_tw["111"]["D_K"]
                dv_001, dv_111 = row_tw["001"]["D_VR2"], row_tw["111"]["D_VR2"]
                if br == "scaled" and prep == "fresh_box_32":
                    pred_ok = {
                        "D_B_matches_smooth_orb_minus_plus": bool(db_001 < 0.0 and db_111 > 0.0),
                        "D_K_flips_plus_minus": bool(dk_001 > 0.0 and dk_111 < 0.0),
                        "D_K_matches_VR2_signs": bool((dk_001 * dv_001 > 0.0) and (dk_111 * dv_111 > 0.0)),
                    }
                elif br == "scaled" and prep == "raw":
                    pred_ok = {
                        "D_B_matches_smooth_orb_minus_plus": bool(db_001 < 0.0 and db_111 > 0.0),
                        "D_K_matches_smooth_orb_minus_plus": bool(dk_001 < 0.0 and dk_111 > 0.0),
                        "D_K_matches_VR2_signs": bool((dk_001 * dv_001 > 0.0) and (dk_111 * dv_111 > 0.0)),
                    }
                else:
                    # fixed branch: smooth orbital is (+, -); predicted D_B misses with (-, +)
                    pred_ok = {
                        "D_B_misses_smooth_orb_as_minus_plus": bool(db_001 < 0.0 and db_111 > 0.0),
                        "D_K_misses_smooth_orb_as_minus_plus": bool(dk_001 < 0.0 and dk_111 > 0.0),
                        "D_K_matches_VR2_signs": bool((dk_001 * dv_001 > 0.0) and (dk_111 * dv_111 > 0.0)),
                    }
                all_ok = all(pred_ok.values())
                per_seed_rows.append(
                    {
                        "seed_id": seed_id,
                        "seed_index": s_idx,
                        "prep": prep,
                        "branch": br,
                        "ell_W": _ell_w_for_branch(br, 576),
                        "by_twist": row_tw,
                        "predictions": pred_ok,
                        "all_predictions_passed": all_ok,
                    }
                )

    # Group summaries (segregating pilot, GPT confirm, withheld (2,6), withheld (3,7), all_8)
    by_group: dict[str, Any] = {}
    for gname, gseeds in SEED_GROUPS.items():
        gset = set(gseeds)
        g_rows = [r for r in per_seed_rows if r["seed_id"] in gset]
        g_summary: dict[str, Any] = {"seeds": list(gseeds), "by_prep_branch": {}}
        n_total_checks = 0
        n_passed_checks = 0
        for prep in PREPS:
            for br in BRANCHES:
                sub = [r for r in g_rows if r["prep"] == prep and r["branch"] == br]
                key = f"{prep}:{br}"
                n_pass = sum(1 for r in sub if r["all_predictions_passed"])
                n_total_checks += len(sub)
                n_passed_checks += n_pass
                tw_stats = {}
                for tw in TWISTS:
                    tw_stats[tw] = {
                        metric: _stats_summary(
                            [float(r["by_twist"][tw][metric]) for r in sub],
                            f"{gname}.{key}.{tw}.{metric}",
                        )
                        for metric in ("Z0_B", "Z0_K", "Z0_VR2", "D_B", "D_K", "D_VR2")
                    }
                    tw_stats[tw]["Z0_smooth_orb"] = float(continuum["by_branch"][br]["by_twist"][tw]["Z0_orb"])
                    tw_stats[tw]["D_smooth_orb"] = float(continuum["by_branch"][br]["by_twist"][tw]["D_orb"])
                    tw_stats[tw]["Z0_smooth_full"] = float(continuum["by_branch"][br]["by_twist"][tw]["Z0_full"])
                    tw_stats[tw]["D_smooth_full"] = float(continuum["by_branch"][br]["by_twist"][tw]["D_full"])
                g_summary["by_prep_branch"][key] = {
                    "n_seeds": len(sub),
                    "n_all_predictions_passed": n_pass,
                    "all_passed": bool(n_pass == len(sub)),
                    "by_twist": tw_stats,
                }
        g_summary["total_seed_branch_prep_checks"] = n_total_checks
        g_summary["passed_seed_branch_prep_checks"] = n_passed_checks
        g_summary["all_passed"] = bool(n_passed_checks == n_total_checks)
        by_group[gname] = g_summary

    withheld_26_ok = bool(by_group["withheld_pair_2_6"]["all_passed"])
    withheld_37_ok = bool(by_group["withheld_pair_3_7"]["all_passed"])
    stage2_gate_passed = bool(withheld_26_ok and withheld_37_ok)

    return {
        "per_seed_rows": per_seed_rows,
        "by_group": by_group,
        "withheld_pair_2_6_passed": withheld_26_ok,
        "withheld_pair_3_7_passed": withheld_37_ok,
        "stage2_gate_passed": stage2_gate_passed,
    }


def _stage2_worker(
    task: tuple[
        str,
        str,
        str,
        str,
        str,
        dict[str, Any] | None,
        np.ndarray | None,
        np.ndarray | None,
        dict[str, Any] | None,
        str | None,
    ],
) -> dict[str, Any]:
    """Run one (mesh_id, tw) Stage 2 4N x 4N decomposition across both fixed & scaled branches."""
    mesh_kind, seed_id, prep, tw, eng_path_str, prebuilt_mesh, pts_frac, box_ls, up_by_branch, up_m_key = task
    eng = load_pinned_engine(pathlib.Path(eng_path_str))

    t0 = time.perf_counter()
    if mesh_kind == "ordered_D5":
        mesh = prebuilt_mesh if prebuilt_mesh is not None else build_ordered_d5_mesh(4, eng)
        coord_sha = _array_digest(mesh["pts_frac"])
        state_key = f"D5_M4_N512:ordered:s+0.000:{tw}"
        up_by_branch = None
        bloch_refs = {br: bloch_d5_exact_z0(4, tw, _ell_w_for_branch(br, 576)) for br in BRANCHES}
        extra_meta = {
            "halfspace_vol_rel_err": mesh["halfspace_vol_rel_err"],
            "halfspace_weight_rel_err": mesh["halfspace_weight_rel_err"],
            "n_active_dirs": mesh["n_active_dirs"],
        }
    elif mesh_kind == "disordered_576":
        if prebuilt_mesh is not None:
            mesh = prebuilt_mesh
            coord_sha = _array_digest(mesh["pts_frac"])
        else:
            if pts_frac is None or box_ls is None:
                raise ValueError("disordered_576 requires either prebuilt_mesh or (pts_frac, box_ls)")
            mesh = build_voronoi_mesh_from_coords(pts_frac, box_ls, eng)
            coord_sha = _array_digest(pts_frac)
        if up_m_key is None or up_by_branch is None:
            raise ValueError("disordered_576 requires upstream state key and archived branch refs")
        state_key = f"{up_m_key}:{tw}"
        bloch_refs = None
        extra_meta = {"upstream_state_key": up_m_key}
    else:
        raise ValueError(f"Unknown Stage 2 mesh_kind: {mesh_kind!r}")

    decomp = eval_stage2_full_decomposition(mesh, tw, branches=BRANCHES, n_ref_for_scaled=576, pols=(1, 3))

    # Parity verification against 58H-2B archive (disordered) or Bloch D_5 (ordered)
    parity_checks: dict[str, Any] = {}
    for br in BRANCHES:
        br_rec = decomp["by_branch"][br]
        ops = br_rec["operators"]
        if up_by_branch is not None:
            up_b = up_by_branch[br][tw]["K0_fixed"]["bos"]
            up_f = up_by_branch[br][tw]["K0_fixed"]["ferm"]
            bos_err = _safe_max(
                [abs(float(decomp["bos"]["Z_1"]) - float(up_b["Z_1"])),
                 abs(float(decomp["bos"]["Z_3"]) - float(up_b["Z_3"]))],
                f"s2_bos_par_{state_key}_{br}",
            )
            full_err = _safe_max(
                [abs(float(ops["Full"]["Z_1"]) - float(up_f["Z_1"])),
                 abs(float(ops["Full"]["Z_3"]) - float(up_f["Z_3"]))],
                f"s2_full_par_{state_key}_{br}",
            )
            parity_checks[br] = {
                "bos_vs_58h2b_max_abs_diff": bos_err,
                "Full_vs_58h2b_max_abs_diff": full_err,
                "passed": bool(bos_err < 1e-12 and full_err < 1e-12),
            }
        else:
            bref = bloch_refs[br]
            k_dec = br_rec["K_base_decomposition"]
            b_dec = br_rec["B_base_decomposition"]
            bos_err = abs(float(decomp["bos"]["Z_0"]) - bref["Z0_bos"])
            k_err = abs(float(k_dec["Z0_base"]) - bref["Z0_K"])
            cs_err = abs(float(k_dec["dZ0_Cs"]) - bref["dZ0_Cs"])
            cw_err = abs(float(k_dec["dZ0_CW"]) - bref["dZ0_CW"])
            full_err = abs(float(k_dec["Z0_plus_Sigma"]) - bref["Z0_full"])
            rem_k = abs(float(k_dec["R_nonadd"]))
            rem_b = abs(float(b_dec["R_nonadd"])) if b_dec["R_nonadd"] is not None else None
            c0_max = _safe_max(
                [br_rec["commutator_norms"]["Cs0_max_abs"], br_rec["commutator_norms"]["CW0_max_abs"]],
                f"d5_comm0_{tw}_{br}",
            )
            parity_checks[br] = {
                "bloch_ref": bref,
                "bos_vs_bloch_abs_diff": bos_err,
                "Z0_K_vs_bloch_abs_diff": k_err,
                "dZ0_Cs_vs_bloch_abs_diff": cs_err,
                "dZ0_CW_vs_bloch_abs_diff": cw_err,
                "Z0_Full_vs_bloch_abs_diff": full_err,
                "abs_R_nonadd_K_base": rem_k,
                "abs_R_nonadd_B_base": rem_b,
                "zero_field_commutator_max_abs": c0_max,
                "passed": bool(
                    bos_err < 1e-11
                    and k_err < 1e-11
                    and cs_err < 1e-11
                    and cw_err < 1e-11
                    and full_err < 1e-11
                    and rem_k < 1e-12
                    and (rem_b is not None and rem_b < 1e-12)
                    and c0_max < 1e-13
                ),
            }

    return {
        "state_key": state_key,
        "mesh_kind": mesh_kind,
        "N": int(mesh["N"]),
        "seed_id": seed_id,
        "prep": prep,
        "twist": tw,
        "coord_sha256": coord_sha,
        "geom_audit": {
            "n_faces": int(mesh["geom_audit"]["n_faces"]),
            "nonmin_faces": int(mesh["geom_audit"]["nonminimum_face_count"]),
            "vol_sum_rel_err": float(mesh["geom_audit"]["vol_sum_rel_err"]),
            "flux_balance_max_err": float(mesh["geom_audit"]["flux_balance_max_err"]),
            "fermion_slope_tensor_err": float(mesh["geom_audit"]["fermion_slope_tensor_err"]),
            "scalar_slope_tensor_err": float(mesh["geom_audit"]["scalar_slope_tensor_err"]),
            "audit_passed": bool(mesh["geom_audit"]["audit_passed"]),
        },
        "extra_meta": extra_meta,
        "bos": decomp["bos"],
        "by_branch": decomp["by_branch"],
        "parity_checks": parity_checks,
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Section 8: Anchored Manifest, Stdout Renderer, & R2-Hardened Validator
# ---------------------------------------------------------------------------

def derive_anchored_manifest(
    payload: dict[str, Any], results_payload_sha256: str
) -> dict[str, Any]:
    """Independently derive the canonical anchored manifest from a results payload."""
    s1_anchors: dict[str, Any] = {}
    for skey in sorted(payload["stage1"]["states"].keys()):
        st = payload["stage1"]["states"][skey]
        s1_anchors[skey] = {
            "N": st["N"],
            "seed_id": st["seed_id"],
            "seed_index": st["seed_index"],
            "prep": st["prep"],
            "strain_key": st["strain_key"],
            "coord_sha256": st["coord_sha256"],
            "geom_digest": _canonical_payload_sha256(st["geom_audit"]),
            "twists_digest": _canonical_payload_sha256(st["by_twist"]),
        }

    s2_anchors: dict[str, Any] = {}
    for skey in sorted(payload["stage2"]["states"].keys()):
        st = payload["stage2"]["states"][skey]
        s2_anchors[skey] = {
            "mesh_kind": st["mesh_kind"],
            "N": st["N"],
            "seed_id": st["seed_id"],
            "prep": st["prep"],
            "twist": st["twist"],
            "coord_sha256": st["coord_sha256"],
            "geom_digest": _canonical_payload_sha256(st["geom_audit"]),
            "by_branch_digest": _canonical_payload_sha256(st["by_branch"]),
        }

    return {
        "schema_version": f"{SCRIPT_VERSION}_manifest",
        "results_payload_sha256": results_payload_sha256,
        "script_sha256": payload["metadata"]["script_sha256"],
        "engine_sha256": payload["metadata"]["engine_sha256"],
        "upstream_58h2b_payload_sha256": payload["metadata"]["upstream_58h2b_payload_sha256"],
        "upstream_58h2b_manifest_payload_sha256": payload["metadata"]["upstream_58h2b_manifest_payload_sha256"],
        "protocol": payload["metadata"]["protocol"],
        "n_stage1_states": len(s1_anchors),
        "n_stage2_states": len(s2_anchors),
        "stage1_states": s1_anchors,
        "stage2_states": s2_anchors,
    }


def render_stdout_summary(
    payload: dict[str, Any], payload_sha: str, manifest_payload_sha: str
) -> str:
    lines: list[str] = []
    meta = payload["metadata"]
    lines.append(f"=== Probe 58H-3 ({SCRIPT_VERSION}) — VR2 Operator Intervention (B vs K & Sigma = C_s + C_W) ===")
    lines.append(f"payload_sha256  : {payload_sha}")
    lines.append(f"manifest_sha256 : {manifest_payload_sha} (stage1={len(payload['stage1']['states'])}, stage2={len(payload['stage2']['states'])})")
    lines.append(f"engine_sha256   : {meta['engine_sha256']} (probe58_optics_engine_v2)")
    lines.append(f"script_sha256   : {meta['script_sha256']}")
    lines.append(f"upstream_58H2B  : {meta['upstream_58h2b_payload_sha256']} (manifest {meta['upstream_58h2b_manifest_payload_sha256']})")

    ca = payload["continuum_references"]["audits"]
    lines.append(
        f"continuum_audit : passed={ca['passed']} (nmax8v9={ca['nmax8_vs_nmax9_max_abs_diff']:.2e}, "
        f"vs_58H2B={ca['full_vr2_vs_58h2b_max_abs_diff']:.2e}, orb_fd={ca['orbital_fd_vs_analytic_nmax4_max_abs_diff']:.2e})"
    )

    c1 = payload["controls"]["C1_algebraic_identities"]
    c2 = payload["controls"]["C2_finite_field_fd"]
    c3 = payload["controls"]["C3_pure_gauge_vs_broken_midpoint"]
    c4 = payload["controls"]["C4_axis_swap_quarter_turn"]
    c5 = payload["controls"]["C5_ordered_D5_additivity"]
    lines.append(
        f"controls        : C1(passed={c1['passed']}, split={c1['max_Q_split_identity_err']:.2e}, herm={c1['max_hermiticity_err']:.2e}, tr={c1['max_spin_trace_err']:.2e}, Bchain={c1['max_B_chain_err']:.2e})"
    )
    lines.append(
        f"                  C2(passed={c2['passed']}, an_fd={c2['max_an_vs_fd_abs_diff']:.2e}, even={c2['max_evenness_err']:.2e}, pos={c2['n_positive_checked']}/{c2['n_cases']}) | "
        f"C3(passed={c3['passed']}, pure={c3['max_abs_Z_pure_gauge']:.2e}, eig={c3['max_eig_invariance_F037']:.2e}, brk/pure={c3['broken_over_pure_ratio']:.2e})"
    )
    lines.append(
        f"                  C4(passed={c4['passed']}, Z_swap={c4['max_Z_swap_abs_diff']:.2e}, E_neg={c4['max_E_negation_abs_diff']:.2e}) | "
        f"C5(passed={c5['passed']}, D5_hs={c5['halfspace_weight_rel_err']:.2e}, bloch={c5['max_bloch_abs_diff']:.2e}, R_K={c5['max_abs_R_nonadd_K']:.2e}, R_B={c5['max_abs_R_nonadd_B']:.2e}, comm0={c5['max_zero_field_commutator']:.2e})"
    )
    lines.append("")

    # Smooth references
    lines.append("--- Smooth Continuum References at N=576 (10^3 units, K0_fixed) ---")
    for br in BRANCHES:
        bref = payload["continuum_references"]["by_branch"][br]
        t0 = bref["by_twist"]["001"]
        t1 = bref["by_twist"]["111"]
        lines.append(
            f"  {br:6s} (ell_W={bref['ell_W']:.6f}): "
            f"orb Z0=({t0['Z0_orb']*1e3:+.3f}, {t1['Z0_orb']*1e3:+.3f}) D=({t0['D_orb']*1e3:+.3f}, {t1['D_orb']*1e3:+.3f}) | "
            f"full Z0=({t0['Z0_full']*1e3:+.3f}, {t1['Z0_full']*1e3:+.3f}) D=({t0['D_full']*1e3:+.3f}, {t1['D_full']*1e3:+.3f})"
        )
    lines.append("")

    # Stage 1
    s1 = payload["stage1"]
    agg = s1["aggregation"]
    lines.append(
        f"--- Stage 1: Scalar-Size N x N (B vs K) Replication on N=576 (48 meshes, 10^3 D_j units) ---"
    )
    lines.append(
        f"  withheld_pair_2_6_passed={agg['withheld_pair_2_6_passed']} | "
        f"withheld_pair_3_7_passed={agg['withheld_pair_3_7_passed']} | "
        f"stage2_gate_passed={agg['stage2_gate_passed']} | "
        f"max_bos_parity={s1['max_bos_parity_err_vs_58h2b']:.2e}"
    )
    for gname in ("pilot_pair_0_4", "gpt_confirm_pair_1_5", "withheld_pair_2_6", "withheld_pair_3_7", "all_8"):
        g = agg["by_group"][gname]
        lines.append(f"  Group {gname} (passed={g['passed_seed_branch_prep_checks']}/{g['total_seed_branch_prep_checks']}):")
        for br in ("scaled", "fixed"):
            for prep in ("fresh_box_32", "raw"):
                pb = g["by_prep_branch"][f"{prep}:{br}"]
                t0 = pb["by_twist"]["001"]
                t1 = pb["by_twist"]["111"]
                lines.append(
                    f"    {br:6s} {prep:12s} ({pb['n_all_predictions_passed']}/{pb['n_seeds']}): "
                    f"D_B=({t0['D_B']['mean']*1e3:+.3f}, {t1['D_B']['mean']*1e3:+.3f}) | "
                    f"D_K=({t0['D_K']['mean']*1e3:+.3f}, {t1['D_K']['mean']*1e3:+.3f}) | "
                    f"D_VR2=({t0['D_VR2']['mean']*1e3:+.3f}, {t1['D_VR2']['mean']*1e3:+.3f})"
                )
    lines.append("")

    # Stage 2
    lines.append("--- Stage 2: Sigma = C_s + C_W Amplitude Decomposition at s=0 (10^3 Z_0 units, K0_fixed) ---")
    if not payload["stage2"]["executed"]:
        lines.append("  Stage 2 SKIPPED (Stage 1 withheld gate did not pass).")
    else:
        ordered_keys = [
            "D5_M4_N512:ordered:s+0.000:001",
            "D5_M4_N512:ordered:s+0.000:111",
            "N576:p58_vision_s0:raw:p+0.000:s+0.000:001",
            "N576:p58_vision_s0:raw:p+0.000:s+0.000:111",
            "N576:p58_vision_s0:fresh_box_32:p+0.000:s+0.000:001",
            "N576:p58_vision_s0:fresh_box_32:p+0.000:s+0.000:111",
            "N576:p58_haa_fresh_s0:raw:p+0.000:s+0.000:001",
            "N576:p58_haa_fresh_s0:raw:p+0.000:s+0.000:111",
            "N576:p58_haa_fresh_s0:fresh_box_32:p+0.000:s+0.000:001",
            "N576:p58_haa_fresh_s0:fresh_box_32:p+0.000:s+0.000:111",
        ]

        def _fmt(v: float | None) -> str:
            return "  INDEF" if v is None else f"{v * 1e3:+7.3f}"

        for br in BRANCHES:
            lines.append(f"  Branch={br} (ell_W={_ell_w_for_branch(br, 576):.6f}):")
            lines.append("    [K-base: Z_K, dZ_Cs, dZ_CW, R_nonadd, Z_Full | min_lam(K_Cs, K_CW)]")
            for sk in ordered_keys:
                st = payload["stage2"]["states"][sk]
                b = st["by_branch"][br]
                kd = b["K_base_decomposition"]
                op = b["operators"]
                tag = f"{st['seed_id']}:{st['prep'][:5]}:{st['twist']}"
                lines.append(
                    f"      {tag:28s}: K={_fmt(kd['Z0_base'])} dCs={_fmt(kd['dZ0_Cs'])} "
                    f"dCW={_fmt(kd['dZ0_CW'])} rem={_fmt(kd['R_nonadd'])} Full={_fmt(kd['Z0_plus_Sigma'])} | "
                    f"lmin=({op['K_Cs']['lambda_min']:+.3e}, {op['K_CW']['lambda_min']:+.3e})"
                )
            lines.append("    [B-base: Z_B, dZ_Cs, dZ_CW, R_nonadd, Z_B+Sig | min_lam(B_Cs, B_CW, B_Sig)]")
            for sk in ordered_keys:
                st = payload["stage2"]["states"][sk]
                b = st["by_branch"][br]
                bd = b["B_base_decomposition"]
                op = b["operators"]
                tag = f"{st['seed_id']}:{st['prep'][:5]}:{st['twist']}"
                lines.append(
                    f"      {tag:28s}: B={_fmt(bd['Z0_base'])} dCs={_fmt(bd['dZ0_Cs'])} "
                    f"dCW={_fmt(bd['dZ0_CW'])} rem={_fmt(bd['R_nonadd'])} BSig={_fmt(bd['Z0_plus_Sigma'])} | "
                    f"lmin=({op['B_Cs']['lambda_min']:+.3e}, {op['B_CW']['lambda_min']:+.3e}, {op['B_Sigma']['lambda_min']:+.3e})"
                )
    return "\n".join(lines) + "\n"


def validate_archive(
    doc: Any,
    *,
    manifest_doc: Any = None,
    manifest_was_supplied: bool = False,
    replay_mode: str = "none",
    engine_path: pathlib.Path = DEFAULT_ENGINE_PATH,
    upstream_results_path: pathlib.Path = DEFAULT_UPSTREAM_RESULTS_PATH,
    upstream_manifest_path: pathlib.Path = DEFAULT_UPSTREAM_MANIFEST_PATH,
    script_path: pathlib.Path = pathlib.Path(__file__),
    skip_continuum_recompute: bool = False,
    cached_continuum: dict[str, Any] | None = None,
) -> tuple[bool, list[str], dict[str, Any]]:
    """
    R2-hardened validator:
      - Rejects non-dict JSON, stringified NaNs, negative error bounds, dropped/mutated control tuples,
        duplicate seeds/coordinate sets, null supplied manifest, and script/engine/upstream drift.
      - Recomputes all Stage 1 aggregation & Stage 2 increments/remainders independently.
      - Optional live replay (`stratified` or `full`) rebuilds physical Voronoi faces from saved
        coordinates and checks Stage 1 & Stage 2 spectra + swapped-table MUST-FAIL.
    """
    errors: list[str] = []
    report: dict[str, Any] = {"replay_mode": replay_mode, "replayed_keys": []}

    try:
        if not isinstance(doc, dict):
            return False, ["top-level results document must be a JSON object"], report
        if manifest_was_supplied and not isinstance(manifest_doc, dict):
            return False, ["explicitly supplied manifest must be a non-null JSON object"], report
        _check_finite_strict(doc, "doc")
        if manifest_doc is not None:
            _check_finite_strict(manifest_doc, "manifest_doc")

        if "payload" not in doc or not isinstance(doc["payload"], dict):
            return False, ["missing or non-dict payload"], report
        payload = doc["payload"]
        stored_psha = doc.get("payload_sha256")
        actual_psha = _canonical_payload_sha256(payload)
        if stored_psha != actual_psha:
            errors.append(f"payload_sha256 mismatch: stored={stored_psha}, actual={actual_psha}")

        meta = payload.get("metadata")
        if not isinstance(meta, dict):
            return False, errors + ["missing or non-dict metadata"], report

        # Script, engine, upstream, & protocol pins
        live_script_sha = _sha256_file(script_path)
        if meta.get("script_sha256") != live_script_sha:
            errors.append("metadata.script_sha256 differs from live script SHA-256")
        if meta.get("engine_sha256") != PINNED_ENGINE_SHA256:
            errors.append("metadata.engine_sha256 differs from pinned engine SHA-256")
        if meta.get("upstream_58h2b_payload_sha256") != PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256:
            errors.append("metadata.upstream_58h2b_payload_sha256 mismatch")
        if meta.get("upstream_58h2b_manifest_payload_sha256") != PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256:
            errors.append("metadata.upstream_58h2b_manifest_payload_sha256 mismatch")
        if meta.get("protocol") != _protocol_dict():
            errors.append("metadata.protocol does not match frozen protocol constants")

        # Load & verify upstream 58H-2B archive + manifest (mandatory!)
        try:
            up_payload, up_manifest = load_pinned_58h2b_archive(
                upstream_results_path, upstream_manifest_path
            )
        except Exception as exc:
            return False, errors + [f"upstream 58H-2B verification failed: {exc}"], report

        # Manifest anchoring check
        derived_man = derive_anchored_manifest(payload, actual_psha)
        derived_msha = _canonical_payload_sha256(derived_man)
        if manifest_doc is not None:
            if "manifest_payload" not in manifest_doc or not isinstance(manifest_doc["manifest_payload"], dict):
                errors.append("manifest missing dict manifest_payload")
            else:
                mp = manifest_doc["manifest_payload"]
                if manifest_doc.get("manifest_payload_sha256") != _canonical_payload_sha256(mp):
                    errors.append("manifest_payload_sha256 mismatch inside manifest file")
                if mp.get("results_payload_sha256") != actual_psha:
                    errors.append("manifest results_payload_sha256 does not match results payload_sha256")
                if mp != derived_man:
                    errors.append("manifest_payload differs from independently derived anchored manifest")

        # Continuum verification (numeric tolerance for cross-BLAS, exact structure)
        if skip_continuum_recompute and cached_continuum is not None:
            ref_cont = cached_continuum
        else:
            ref_cont = compute_continuum_references(up_payload)
        stored_cont = payload.get("continuum_references")
        if not isinstance(stored_cont, dict):
            errors.append("missing continuum_references")
        else:
            ca = stored_cont.get("audits", {})
            if not isinstance(ca, dict) or ca.get("passed") is not True:
                errors.append("continuum_references.audits.passed is not True")
            else:
                _require_nonneg_float(ca.get("nmax8_vs_nmax9_max_abs_diff"), "ca.nmax", 1e-11)
                _require_nonneg_float(ca.get("full_vr2_vs_58h2b_max_abs_diff"), "ca.58h2b", 1e-11)
                _require_nonneg_float(ca.get("orbital_fd_vs_analytic_nmax4_max_abs_diff"), "ca.fd", 1e-8)
            for br in BRANCHES:
                for tw in TWISTS:
                    s_tw = stored_cont["by_branch"][br]["by_twist"][tw]
                    r_tw = ref_cont["by_branch"][br]["by_twist"][tw]
                    for fld in ("Z0_orb", "D_orb", "Z0_full", "D_full"):
                        sv = _require_finite_float(s_tw.get(fld), f"cont.{br}.{tw}.{fld}")
                        rv = float(r_tw[fld])
                        if abs(sv - rv) > 1e-10 * (1.0 + abs(rv)):
                            errors.append(f"continuum mismatch at {br}/{tw}/{fld}: {sv} vs {rv}")

        # Stage 1 state coverage, coordinate provenance against 58H-2B manifest, uniqueness, & aggregation
        s1 = payload.get("stage1")
        re_agg: dict[str, Any] | None = None
        s1_bos_errs_all: list[float] = []
        s1_bchain_errs_all: list[float] = []
        if not isinstance(s1, dict) or not isinstance(s1.get("states"), dict):
            errors.append("missing stage1.states")
        else:
            expected_s1_keys = set()
            for sid in ALL_SEEDS:
                for pr in PREPS:
                    for sv in STRAINS:
                        sk = _strain_key(sv)
                        expected_s1_keys.add(f"N576:{sid}:{pr}:p{sk}:s{sk}")
            actual_s1_keys = set(s1["states"].keys())
            if s1.get("n_states") != len(expected_s1_keys):
                errors.append(f"stage1.n_states mismatch: {s1.get('n_states')} != {len(expected_s1_keys)}")
            if actual_s1_keys != expected_s1_keys:
                errors.append(
                    f"stage1 state keys mismatch: got {len(actual_s1_keys)}, expected {len(expected_s1_keys)}"
                )
            else:
                # Verify distinctness of prepared coordinate sets (8 raw + 24 fresh = 32 distinct coord hashes!)
                # For raw, all 3 strains share the same pts_raw_frac (8 unique raw coord sets);
                # for fresh_box_32, each (seed, strain) has its own Lloyd box (24 unique fresh coord sets) -> 32 unique!
                raw_hashes = set()
                fresh_hashes = set()
                for skey in sorted(expected_s1_keys):
                    st = s1["states"][skey]
                    if st["state_key"] != skey:
                        errors.append(f"stage1 key field mismatch: {skey}")
                    up_m_entry = up_manifest["states"].get(skey)
                    if up_m_entry is None:
                        errors.append(f"stage1 key absent in 58H-2B manifest: {skey}")
                    elif st["coord_sha256"] != up_m_entry["coord_sha256"]:
                        errors.append(f"stage1 coord_sha256 differs from 58H-2B manifest: {skey}")
                    if st["prep"] == "raw":
                        raw_hashes.add(st["coord_sha256"])
                    else:
                        fresh_hashes.add(st["coord_sha256"])
                    ga = st["geom_audit"]
                    if ga.get("audit_passed") is not True:
                        errors.append(f"stage1 geom_audit not passed on {skey}")
                    n_f = _require_strict_int(ga.get("n_faces"), f"{skey}.n_faces", lower=1000)
                    nm_f = _require_strict_int(ga.get("nonmin_faces"), f"{skey}.nonmin_faces", lower=0, upper=n_f)
                    _require_nonneg_float(ga.get("vol_sum_rel_err"), f"{skey}.vol_err", 1e-11)
                    _require_nonneg_float(ga.get("flux_balance_max_err"), f"{skey}.flux_err", 1e-11)
                    _require_nonneg_float(ga.get("fermion_slope_tensor_err"), f"{skey}.fslope", 1e-11)
                    _require_nonneg_float(ga.get("scalar_slope_tensor_err"), f"{skey}.sslope", 1e-11)
                    st_bos_par = _require_nonneg_float(st.get("max_bos_parity_err_vs_58h2b"), f"{skey}.bos_par", 1e-11)
                    st_bchain = _require_nonneg_float(st.get("max_B_chain_err"), f"{skey}.bchain", 1e-11)
                    s1_bos_errs_all.append(st_bos_par)
                    s1_bchain_errs_all.append(st_bchain)
                    # Check E & Z_0 identities & upstream bos/VR2 parity
                    _, _, up_st_row, _ = extract_58h2b_state(
                        up_payload, up_manifest, 576, st["seed_id"], st["prep"], float(st["strain"])
                    )
                    s_val = float(st["strain"])
                    st_bos_diffs_re: list[float] = []
                    st_bch_re: list[float] = []
                    for tw in TWISTS:
                        trec = st["by_twist"][tw]
                        bos_r = trec["bos"]
                        bz1 = _require_finite_float(bos_r["Z_1"], f"{skey}.{tw}.bos.Z_1")
                        bz3 = _require_finite_float(bos_r["Z_3"], f"{skey}.{tw}.bos.Z_3")
                        bz0 = _require_finite_float(bos_r["Z_0"], f"{skey}.{tw}.bos.Z_0")
                        bev = _require_finite_float(bos_r["E"], f"{skey}.{tw}.bos.E")
                        if abs(bz0 - 0.5 * (bz1 + bz3)) > 1e-14 * (1.0 + abs(bz0)):
                            errors.append(f"stage1 bos Z_0 identity mismatch on {skey}/{tw}")
                        be_exp = math.exp(-2.0 * s_val) * bz3 - math.exp(2.0 * s_val) * bz1
                        if abs(bev - be_exp) > 1e-14 * (1.0 + abs(be_exp)):
                            errors.append(f"stage1 bos E identity mismatch on {skey}/{tw}")
                        for br in BRANCHES:
                            brec = trec["by_branch"][br]
                            expected_ell = _ell_w_for_branch(br, 576)
                            if abs(_require_finite_float(brec.get("ell_W"), f"{skey}.{tw}.{br}.ell") - expected_ell) > 1e-12:
                                errors.append(f"stage1 ell_W mismatch on {skey}/{tw}/{br}")
                            up_b = up_st_row["by_branch"][br][tw]["K0_fixed"]["bos"]
                            st_bos_diffs_re.append(abs(bz1 - float(up_b["Z_1"])))
                            st_bos_diffs_re.append(abs(bz3 - float(up_b["Z_3"])))
                            st_bch_re.append(
                                _require_nonneg_float(
                                    brec.get("B_direct_vs_chain_max_abs_diff"), f"{skey}.{tw}.{br}.bch", 1e-11
                                )
                            )
                            up_f = up_st_row["by_branch"][br][tw]["K0_fixed"]["ferm"]
                            if abs(_require_finite_float(brec["VR2_archived"]["Z_1"], "vr2_z1") - float(up_f["Z_1"])) > 1e-12:
                                errors.append(f"stage1 VR2_archived Z_1 mismatch on {skey}/{tw}/{br}")
                            if abs(_require_finite_float(brec["VR2_archived"]["Z_3"], "vr2_z3") - float(up_f["Z_3"])) > 1e-12:
                                errors.append(f"stage1 VR2_archived Z_3 mismatch on {skey}/{tw}/{br}")
                            for ch in ("B", "K", "VR2_archived"):
                                cr = brec[ch]
                                z1 = _require_finite_float(cr["Z_1"], f"{skey}.{tw}.{br}.{ch}.Z_1")
                                z3 = _require_finite_float(cr["Z_3"], f"{skey}.{tw}.{br}.{ch}.Z_3")
                                z0 = _require_finite_float(cr["Z_0"], f"{skey}.{tw}.{br}.{ch}.Z_0")
                                ev = _require_finite_float(cr["E"], f"{skey}.{tw}.{br}.{ch}.E")
                                if abs(z0 - 0.5 * (z1 + z3)) > 1e-14 * (1.0 + abs(z0)):
                                    errors.append(f"stage1 Z_0 identity mismatch on {skey}/{tw}/{br}/{ch}")
                                e_exp = math.exp(-2.0 * s_val) * z3 - math.exp(2.0 * s_val) * z1
                                if abs(ev - e_exp) > 1e-14 * (1.0 + abs(e_exp)):
                                    errors.append(f"stage1 E identity mismatch on {skey}/{tw}/{br}/{ch}")
                    if abs(st_bos_par - _safe_max(st_bos_diffs_re, f"s1_bos_re_{skey}")) > 1e-15:
                        errors.append(f"stage1 state max_bos_parity_err_vs_58h2b inconsistent on {skey}")
                    if abs(st_bchain - _safe_max(st_bch_re, f"s1_bch_re_{skey}")) > 1e-15:
                        errors.append(f"stage1 state max_B_chain_err inconsistent on {skey}")

                if abs(_require_nonneg_float(s1.get("max_bos_parity_err_vs_58h2b"), "s1.max_bos", 1e-11) - _safe_max(s1_bos_errs_all, "s1_bos_all")) > 1e-15:
                    errors.append("stage1 top-level max_bos_parity_err_vs_58h2b inconsistent with states")
                if abs(_require_nonneg_float(s1.get("max_B_chain_err"), "s1.max_bch", 1e-11) - _safe_max(s1_bchain_errs_all, "s1_bch_all")) > 1e-15:
                    errors.append("stage1 top-level max_B_chain_err inconsistent with states")

                if len(raw_hashes) != 8:
                    errors.append(f"stage1 raw coordinate sets not distinct: {len(raw_hashes)} != 8")
                if len(fresh_hashes) != 24:
                    errors.append(f"stage1 fresh coordinate sets not distinct: {len(fresh_hashes)} != 24")
                if raw_hashes.intersection(fresh_hashes):
                    errors.append("stage1 raw and fresh coordinate sets overlap")

                # Recompute Stage 1 aggregation from scratch and compare numerically
                re_agg = aggregate_stage1(s1["states"], ref_cont)
                st_agg = s1.get("aggregation")
                if not isinstance(st_agg, dict):
                    errors.append("missing stage1.aggregation")
                else:
                    for bkey in ("withheld_pair_2_6_passed", "withheld_pair_3_7_passed", "stage2_gate_passed"):
                        if st_agg.get(bkey) != re_agg[bkey]:
                            errors.append(f"stage1 aggregation flag mismatch at {bkey}")
                    if len(st_agg.get("per_seed_rows", [])) != len(re_agg["per_seed_rows"]):
                        errors.append("stage1 per_seed_rows length mismatch")
                    else:
                        for idx, (sr, rr) in enumerate(zip(st_agg["per_seed_rows"], re_agg["per_seed_rows"])):
                            if (
                                sr.get("seed_id") != rr["seed_id"]
                                or sr.get("prep") != rr["prep"]
                                or sr.get("branch") != rr["branch"]
                                or sr.get("predictions") != rr["predictions"]
                                or sr.get("all_predictions_passed") != rr["all_predictions_passed"]
                            ):
                                errors.append(f"stage1 per_seed_rows[{idx}] metadata/prediction mismatch")
                            for tw in TWISTS:
                                for fld in ("Z0_B", "Z0_K", "Z0_VR2", "D_B", "D_K", "D_VR2"):
                                    sv = _require_finite_float(sr["by_twist"][tw][fld], f"s1row.{idx}.{tw}.{fld}")
                                    rv = float(rr["by_twist"][tw][fld])
                                    if abs(sv - rv) > 1e-12 * (1.0 + abs(rv)):
                                        errors.append(f"stage1 per_seed_rows[{idx}] value mismatch at {tw}/{fld}")

                    for gname in SEED_GROUPS:
                        sg = st_agg["by_group"][gname]
                        rg = re_agg["by_group"][gname]
                        if sg.get("all_passed") != rg["all_passed"] or sg.get("passed_seed_branch_prep_checks") != rg["passed_seed_branch_prep_checks"]:
                            errors.append(f"stage1 group {gname} pass count mismatch")
                        for pbk in rg["by_prep_branch"]:
                            for tw in TWISTS:
                                for mtr in ("Z0_B", "Z0_K", "Z0_VR2", "D_B", "D_K", "D_VR2"):
                                    sm_stat = sg["by_prep_branch"][pbk]["by_twist"][tw][mtr]
                                    rm_stat = rg["by_prep_branch"][pbk]["by_twist"][tw][mtr]
                                    for sfld in ("mean", "sd", "se", "min", "max"):
                                        rv = rm_stat[sfld]
                                        sv = sm_stat.get(sfld)
                                        if rv is None:
                                            if sv is not None:
                                                errors.append(f"stage1 stat {sfld} expected None at {gname}/{pbk}/{tw}/{mtr}")
                                        else:
                                            sf = _require_finite_float(sv, f"grp.{gname}.{pbk}.{tw}.{mtr}.{sfld}")
                                            if abs(sf - float(rv)) > 1e-12 * (1.0 + abs(float(rv))):
                                                errors.append(f"stage1 stat {sfld} mismatch at {gname}/{pbk}/{tw}/{mtr}")
                                    for rfld in ("ci95_t", "loo_mean_range"):
                                        rr = rm_stat[rfld]
                                        sr = sm_stat.get(rfld)
                                        if rr is None:
                                            if sr is not None:
                                                errors.append(f"stage1 stat {rfld} expected None at {gname}/{pbk}/{tw}/{mtr}")
                                        else:
                                            if not isinstance(sr, list) or len(sr) != 2:
                                                errors.append(f"stage1 stat {rfld} malformed at {gname}/{pbk}/{tw}/{mtr}")
                                            else:
                                                for bi in (0, 1):
                                                    sf = _require_finite_float(sr[bi], f"grp.{gname}.{pbk}.{tw}.{mtr}.{rfld}[{bi}]")
                                                    if abs(sf - float(rr[bi])) > 1e-12 * (1.0 + abs(float(rr[bi]))):
                                                        errors.append(f"stage1 stat {rfld}[{bi}] mismatch at {gname}/{pbk}/{tw}/{mtr}")
                                    for ifld in ("n", "n_positive", "n_negative"):
                                        if sm_stat.get(ifld) != rm_stat[ifld]:
                                            errors.append(f"stage1 stat {ifld} mismatch at {gname}/{pbk}/{tw}/{mtr}")

        # Stage 2 coverage, positivity/decomposition algebra, & ordered D_5 additivity
        s2 = payload.get("stage2")
        s2_split_errs: list[float] = []
        s2_herm_errs: list[float] = []
        s2_trspin_errs: list[float] = []
        if not isinstance(s2, dict) or not isinstance(s2.get("states"), dict):
            errors.append("missing stage2.states")
        else:
            expected_s2_keys = {
                "D5_M4_N512:ordered:s+0.000:001",
                "D5_M4_N512:ordered:s+0.000:111",
            }
            for sid in STAGE2_DISORDERED_SEEDS:
                for pr in PREPS:
                    for tw in TWISTS:
                        expected_s2_keys.add(f"N576:{sid}:{pr}:p+0.000:s+0.000:{tw}")
            if re_agg is not None and s2.get("executed") != bool(re_agg["stage2_gate_passed"]):
                errors.append(
                    f"stage2.executed ({s2.get('executed')}) inconsistent with stage2_gate_passed ({re_agg['stage2_gate_passed']})"
                )
            if s2.get("n_states") != len(s2["states"]):
                errors.append(f"stage2.n_states mismatch: {s2.get('n_states')} != {len(s2['states'])}")
            if s2.get("executed") is False:
                if len(s2["states"]) != 0:
                    errors.append("stage2.executed is False but stage2.states is non-empty")
            elif s2.get("executed") is True:
                if set(s2["states"].keys()) != expected_s2_keys:
                    errors.append(
                        f"stage2 state keys mismatch: got {len(s2['states'])}, expected {len(expected_s2_keys)}"
                    )
                else:
                    for skey in sorted(expected_s2_keys):
                        st = s2["states"][skey]
                        if st.get("state_key") != skey:
                            errors.append(f"stage2 state_key field mismatch: {skey}")
                        ga = st["geom_audit"]
                        if ga.get("audit_passed") is not True:
                            errors.append(f"stage2 geom_audit not passed on {skey}")
                        n_f2 = _require_strict_int(ga.get("n_faces"), f"s2.{skey}.n_faces", lower=1000)
                        _require_strict_int(ga.get("nonmin_faces"), f"s2.{skey}.nonmin_faces", lower=0, upper=n_f2)
                        _require_nonneg_float(ga.get("vol_sum_rel_err"), f"s2.{skey}.vol_err", 1e-11)
                        _require_nonneg_float(ga.get("flux_balance_max_err"), f"s2.{skey}.flux_err", 1e-11)
                        _require_nonneg_float(ga.get("fermion_slope_tensor_err"), f"s2.{skey}.fslope", 1e-11)
                        _require_nonneg_float(ga.get("scalar_slope_tensor_err"), f"s2.{skey}.sslope", 1e-11)
                        if st["mesh_kind"] == "disordered_576":
                            up_k = skey.rsplit(":", 1)[0]
                            if st["coord_sha256"] != up_manifest["states"][up_k]["coord_sha256"]:
                                errors.append(f"stage2 coord_sha256 mismatch vs 58H-2B manifest: {skey}")
                        for br in BRANCHES:
                            brec = st["by_branch"][br]
                            expected_ell = _ell_w_for_branch(br, 576)
                            if abs(_require_finite_float(brec.get("ell_W"), f"s2.{skey}.{br}.ell") - expected_ell) > 1e-12:
                                errors.append(f"stage2 ell_W mismatch on {skey}/{br}")
                            aa = brec["algebraic_audit"]
                            s2_herm_errs.append(_require_nonneg_float(aa.get("max_hermiticity_err"), f"s2.{skey}.{br}.herm", 1e-12))
                            s2_trspin_errs.append(_require_nonneg_float(aa.get("max_spin_trace_err"), f"s2.{skey}.{br}.trspin", 1e-12))
                            s2_split_errs.append(_require_nonneg_float(aa.get("max_Q_split_identity_err"), f"s2.{skey}.{br}.split", 1e-11))
                            ops = brec["operators"]
                            for op_k in STAGE2_ALL_OPS:
                                orec = ops[op_k]
                                lmin = _require_finite_float(orec.get("lambda_min"), f"s2.{skey}.{br}.{op_k}.lmin")
                                if lmin <= 0.0:
                                    if orec.get("positive_definite") is not False or orec.get("status") != "INDEFINITE_FAILED_DIAGNOSTIC" or orec.get("Z_0") is not None:
                                        errors.append(f"stage2 indefinite diagnostic improperly reported on {skey}/{br}/{op_k}")
                                else:
                                    if orec.get("positive_definite") is not True or orec.get("status") != "OK_POSITIVE":
                                        errors.append(f"stage2 positive status mismatch on {skey}/{br}/{op_k}")
                                    z1 = _require_finite_float(orec["Z_1"], f"{skey}.{br}.{op_k}.Z_1")
                                    z3 = _require_finite_float(orec["Z_3"], f"{skey}.{br}.{op_k}.Z_3")
                                    z0 = _require_finite_float(orec["Z_0"], f"{skey}.{br}.{op_k}.Z_0")
                                    if abs(z0 - 0.5 * (z1 + z3)) > 1e-14 * (1.0 + abs(z0)):
                                        errors.append(f"stage2 Z_0 average mismatch on {skey}/{br}/{op_k}")
                                    for pk_s in ("1", "3"):
                                        pr_pol = orec["by_pol"][pk_s]
                                        zc = _require_finite_float(pr_pol["contact"], f"{skey}.{br}.{op_k}.{pk_s}.c")
                                        zm = _require_finite_float(pr_pol["mixing"], f"{skey}.{br}.{op_k}.{pk_s}.m")
                                        zp = _require_finite_float(pr_pol["Z"], f"{skey}.{br}.{op_k}.{pk_s}.z")
                                        if abs(zp - (zc + zm)) > 1e-13 * (1.0 + abs(zp)):
                                            errors.append(f"stage2 contact+mixing mismatch on {skey}/{br}/{op_k}/{pk_s}")

                            # Independently verify K-base, B-base, and cross-base decomposition arithmetic
                            for dk_name, bk, csk, cwk, tk in (
                                ("K_base_decomposition", "K", "K_Cs", "K_CW", "Full"),
                                ("B_base_decomposition", "B", "B_Cs", "B_CW", "B_Sigma"),
                            ):
                                drec = brec[dk_name]
                                zb = ops[bk]["Z_0"]
                                zcs = ops[csk]["Z_0"]
                                zcw = ops[cwk]["Z_0"]
                                zt = ops[tk]["Z_0"]
                                if zb is not None and zcs is not None and zcw is not None and zt is not None:
                                    for fld, exp_v in (
                                        ("dZ0_Cs", zcs - zb),
                                        ("dZ0_CW", zcw - zb),
                                        ("dZ0_Sigma", zt - zb),
                                        ("R_nonadd", zt - zcs - zcw + zb),
                                    ):
                                        sv = _require_finite_float(drec.get(fld), f"s2.{skey}.{br}.{dk_name}.{fld}")
                                        if abs(sv - exp_v) > 1e-13 * (1.0 + abs(exp_v)):
                                            errors.append(f"stage2 decomposition mismatch at {skey}/{br}/{dk_name}/{fld}")
                            kdec_s = brec["K_base_decomposition"]
                            bdec_s = brec["B_base_decomposition"]
                            xint_s = brec["cross_base_interaction"]
                            for xfld, dfld in (
                                ("dZ0_Sigma_K_minus_B", "dZ0_Sigma"),
                                ("dZ0_Cs_K_minus_B", "dZ0_Cs"),
                                ("dZ0_CW_K_minus_B", "dZ0_CW"),
                                ("R_nonadd_K_minus_B", "R_nonadd"),
                            ):
                                kv, bv = kdec_s.get(dfld), bdec_s.get(dfld)
                                if kv is not None and bv is not None:
                                    sv = _require_finite_float(xint_s.get(xfld), f"s2.{skey}.{br}.xint.{xfld}")
                                    if abs(sv - (float(kv) - float(bv))) > 1e-13 * (1.0 + abs(float(kv) - float(bv))):
                                        errors.append(f"stage2 cross_base_interaction mismatch at {skey}/{br}/{xfld}")
                            if st["mesh_kind"] == "disordered_576":
                                up_k_full = skey.rsplit(":", 1)[0]
                                _, _, up_st_s2, _ = extract_58h2b_state(
                                    up_payload, up_manifest, 576, st["seed_id"], st["prep"], 0.0
                                )
                                up_b2 = up_st_s2["by_branch"][br][st["twist"]]["K0_fixed"]["bos"]
                                up_f2 = up_st_s2["by_branch"][br][st["twist"]]["K0_fixed"]["ferm"]
                                if abs(float(st["bos"]["Z_1"]) - float(up_b2["Z_1"])) > 1e-12 or abs(float(st["bos"]["Z_3"]) - float(up_b2["Z_3"])) > 1e-12:
                                    errors.append(f"stage2 bos vs 58H-2B archive mismatch on {skey}/{br}")
                                if abs(float(ops["Full"]["Z_1"]) - float(up_f2["Z_1"])) > 1e-12 or abs(float(ops["Full"]["Z_3"]) - float(up_f2["Z_3"])) > 1e-12:
                                    errors.append(f"stage2 Full vs 58H-2B archive mismatch on {skey}/{br}")
                                if isinstance(s1, dict) and isinstance(s1.get("states"), dict) and up_k_full in s1["states"]:
                                    s1_br = s1["states"][up_k_full]["by_twist"][st["twist"]]["by_branch"][br]
                                    for ch in ("B", "K"):
                                        if abs(float(ops[ch]["Z_1"]) - float(s1_br[ch]["Z_1"])) > 1e-12 or abs(float(ops[ch]["Z_3"]) - float(s1_br[ch]["Z_3"])) > 1e-12:
                                            errors.append(f"stage2 {ch} vs stage1 s=0 mismatch on {skey}/{br}")
                            elif st["mesh_kind"] == "ordered_D5":
                                bref = bloch_d5_exact_z0(4, st["twist"], expected_ell)
                                if abs(float(st["bos"]["Z_0"]) - bref["Z0_bos"]) > 1e-11:
                                    errors.append(f"stage2 D5 bos vs Bloch mismatch on {skey}/{br}")
                                if abs(float(ops["K"]["Z_0"]) - bref["Z0_K"]) > 1e-11:
                                    errors.append(f"stage2 D5 K vs Bloch mismatch on {skey}/{br}")
                                if abs(float(kdec_s["dZ0_Cs"]) - bref["dZ0_Cs"]) > 1e-11:
                                    errors.append(f"stage2 D5 dZ0_Cs vs Bloch mismatch on {skey}/{br}")
                                if abs(float(kdec_s["dZ0_CW"]) - bref["dZ0_CW"]) > 1e-11:
                                    errors.append(f"stage2 D5 dZ0_CW vs Bloch mismatch on {skey}/{br}")
                                if abs(float(ops["Full"]["Z_0"]) - bref["Z0_full"]) > 1e-11:
                                    errors.append(f"stage2 D5 Full vs Bloch mismatch on {skey}/{br}")
                                if abs(float(kdec_s["R_nonadd"])) > 1e-12 or abs(float(bdec_s["R_nonadd"])) > 1e-12:
                                    errors.append(f"stage2 D5 exact additivity violated on {skey}/{br}")
                            if st["parity_checks"][br].get("passed") is not True:
                                errors.append(f"stage2 parity_checks not passed on {skey}/{br}")
            else:
                errors.append(f"stage2.executed must be boolean, got {s2.get('executed')!r}")

        # Per-case control coverage enforcement (closing R2 H2 completely!)
        ctrls = payload.get("controls")
        if not isinstance(ctrls, dict):
            errors.append("missing controls dict")
        else:
            for cname in (
                "C1_algebraic_identities",
                "C2_finite_field_fd",
                "C3_pure_gauge_vs_broken_midpoint",
                "C4_axis_swap_quarter_turn",
                "C5_ordered_D5_additivity",
            ):
                if not isinstance(ctrls.get(cname), dict) or ctrls[cname].get("passed") is not True:
                    errors.append(f"control {cname} missing or passed != True")
            if isinstance(ctrls.get("C1_algebraic_identities"), dict):
                c1 = ctrls["C1_algebraic_identities"]
                c1_sp = _require_nonneg_float(c1.get("max_Q_split_identity_err"), "c1.split", 1e-11)
                c1_hm = _require_nonneg_float(c1.get("max_hermiticity_err"), "c1.herm", 1e-12)
                c1_tr = _require_nonneg_float(c1.get("max_spin_trace_err"), "c1.tr", 1e-12)
                c1_bc = _require_nonneg_float(c1.get("max_B_chain_err"), "c1.bchain", 1e-11)
                if s2_split_errs:
                    if c1.get("n_stage2_branch_checks") != len(s2_split_errs):
                        errors.append("C1 n_stage2_branch_checks inconsistent with stage2 states")
                    if abs(c1_sp - _safe_max(s2_split_errs, "c1_sp_re")) > 1e-15:
                        errors.append("C1 max_Q_split_identity_err inconsistent with stage2 states")
                    if abs(c1_hm - _safe_max(s2_herm_errs, "c1_hm_re")) > 1e-15:
                        errors.append("C1 max_hermiticity_err inconsistent with stage2 states")
                    if abs(c1_tr - _safe_max(s2_trspin_errs, "c1_tr_re")) > 1e-15:
                        errors.append("C1 max_spin_trace_err inconsistent with stage2 states")
                if s1_bchain_errs_all:
                    if abs(c1_bc - _safe_max(s1_bchain_errs_all, "c1_bc_re")) > 1e-15:
                        errors.append("C1 max_B_chain_err inconsistent with stage1 states")
            if isinstance(ctrls.get("C2_finite_field_fd"), dict):
                c2 = ctrls["C2_finite_field_fd"]
                exp_c2 = {
                    (lbl, tw, br, op)
                    for lbl, tw, br in (
                        ("D5_M2_N16", "001", "fixed"),
                        ("D5_M2_N16", "111", "scaled"),
                        ("N144_raw_s0", "001", "fixed"),
                        ("N144_fresh_s0", "111", "fixed"),
                        ("N144_fresh_s0", "001", "scaled"),
                    )
                    for op in CONTROL_ALL_OPS
                }
                got_c2 = set()
                c2_diffs_re = []
                c2_evens_re = []
                c2_rows = c2.get("cases", [])
                if not isinstance(c2_rows, list) or len(c2_rows) != len(exp_c2) or c2.get("n_cases") != len(exp_c2):
                    errors.append(f"C2 cases count mismatch: got {len(c2_rows) if isinstance(c2_rows, list) else None}, expected {len(exp_c2)}")
                for row in (c2_rows if isinstance(c2_rows, list) else []):
                    tup = (row.get("mesh_label"), row.get("twist"), row.get("branch"), row.get("operator"))
                    got_c2.add(tup)
                    expected_ell = _ell_w_for_branch(str(row.get("branch")), 576)
                    if abs(_require_finite_float(row.get("ell_W"), f"c2.{tup}.ell") - expected_ell) > 1e-12:
                        errors.append(f"C2 ell_W mismatch on {tup}")
                    if row.get("positive_definite") is True:
                        za = _require_finite_float(row.get("Z_analytic"), f"c2.{tup}.za")
                        zf = _require_finite_float(row.get("Z_fd"), f"c2.{tup}.zf")
                        ad = _require_nonneg_float(row.get("abs_diff"), f"c2.{tup}.diff", 1e-8)
                        if abs(ad - abs(za - zf)) > 1e-14 * (1.0 + ad):
                            errors.append(f"C2 abs_diff inconsistent with |Z_an - Z_fd| on {tup}")
                        ev = _require_nonneg_float(row.get("evenness_err"), f"c2.{tup}.even", 1e-13)
                        c2_diffs_re.append(ad)
                        c2_evens_re.append(ev)
                if got_c2 != exp_c2:
                    errors.append(f"C2 control tuple coverage mismatch: got {len(got_c2)}, expected {len(exp_c2)}")
                if c2.get("n_positive_checked") != len(c2_diffs_re) or len(c2_diffs_re) < 30:
                    errors.append(f"C2 n_positive_checked mismatch or < 30: {c2.get('n_positive_checked')} vs {len(c2_diffs_re)}")
                if c2_diffs_re:
                    if abs(_require_nonneg_float(c2.get("max_an_vs_fd_abs_diff"), "c2.maxd", 1e-8) - _safe_max(c2_diffs_re, "c2_d")) > 1e-15:
                        errors.append("C2 max_an_vs_fd_abs_diff inconsistent with cases")
                    if abs(_require_nonneg_float(c2.get("max_evenness_err"), "c2.maxe", 1e-13) - _safe_max(c2_evens_re, "c2_e")) > 1e-15:
                        errors.append("C2 max_evenness_err inconsistent with cases")
            if isinstance(ctrls.get("C3_pure_gauge_vs_broken_midpoint"), dict):
                c3 = ctrls["C3_pure_gauge_vs_broken_midpoint"]
                exp_c3 = {
                    (lbl, tw, br, op)
                    for lbl, tw, br in (("N144_raw_s0", "001", "fixed"), ("N144_fresh_s0", "111", "scaled"))
                    for op in CONTROL_ALL_OPS
                }
                got_c3 = set()
                c3_p_re, c3_e_re, c3_b_re = [], [], []
                c3_rows = c3.get("cases", [])
                if not isinstance(c3_rows, list) or len(c3_rows) != len(exp_c3) or c3.get("n_cases") != len(exp_c3):
                    errors.append(f"C3 cases count mismatch: got {len(c3_rows) if isinstance(c3_rows, list) else None}, expected {len(exp_c3)}")
                for row in (c3_rows if isinstance(c3_rows, list) else []):
                    tup = (row.get("mesh_label"), row.get("twist"), row.get("branch"), row.get("operator"))
                    got_c3.add(tup)
                    expected_ell = _ell_w_for_branch(str(row.get("branch")), 576)
                    if abs(_require_finite_float(row.get("ell_W"), f"c3.{tup}.ell") - expected_ell) > 1e-12:
                        errors.append(f"C3 ell_W mismatch on {tup}")
                    c3_e_re.append(_require_nonneg_float(row.get("eig_invariance_F037_max_abs_diff"), f"c3.{tup}.eig", 1e-11))
                    if row.get("positive_definite") is True:
                        zp = _require_nonneg_float(row.get("abs_Z_pure_gauge"), f"c3.{tup}.pure", 1e-10)
                        zb = _require_nonneg_float(row.get("abs_Z_broken_midpoint"), f"c3.{tup}.brk")
                        if zb <= 5e-7:
                            errors.append(f"C3 broken_midpoint too small on {tup}: {zb}")
                        c3_p_re.append(zp)
                        c3_b_re.append(zb)
                if got_c3 != exp_c3:
                    errors.append(f"C3 control tuple coverage mismatch: got {len(got_c3)}, expected {len(exp_c3)}")
                if c3_p_re and c3_b_re:
                    mp_re = _safe_max(c3_p_re, "c3_p")
                    mb_re = _safe_min(c3_b_re, "c3_b")
                    me_re = _safe_max(c3_e_re, "c3_e")
                    rat_re = mb_re / max(mp_re, 1e-16)
                    if abs(_require_nonneg_float(c3.get("max_abs_Z_pure_gauge"), "c3.mp", 1e-10) - mp_re) > 1e-15:
                        errors.append("C3 max_abs_Z_pure_gauge inconsistent with cases")
                    if abs(_require_nonneg_float(c3.get("min_abs_Z_broken_midpoint"), "c3.mb") - mb_re) > 1e-15:
                        errors.append("C3 min_abs_Z_broken_midpoint inconsistent with cases")
                    if abs(_require_nonneg_float(c3.get("max_eig_invariance_F037"), "c3.me", 1e-11) - me_re) > 1e-15:
                        errors.append("C3 max_eig_invariance_F037 inconsistent with cases")
                    if abs(_require_nonneg_float(c3.get("broken_over_pure_ratio"), "c3.rat") - rat_re) > 1e-9 * max(1.0, rat_re) or rat_re <= 1e4:
                        errors.append("C3 broken_over_pure_ratio inconsistent or <= 1e4")
            if isinstance(ctrls.get("C4_axis_swap_quarter_turn"), dict):
                c4 = ctrls["C4_axis_swap_quarter_turn"]
                exp_c4 = {(tw, op) for tw in TWISTS for op in CONTROL_ALL_OPS}
                got_c4 = set()
                c4_z_re, c4_e_re = [], []
                c4_rows = c4.get("cases", [])
                if not isinstance(c4_rows, list) or len(c4_rows) != len(exp_c4) or c4.get("n_cases") != len(exp_c4):
                    errors.append(f"C4 cases count mismatch: got {len(c4_rows) if isinstance(c4_rows, list) else None}, expected {len(exp_c4)}")
                for row in (c4_rows if isinstance(c4_rows, list) else []):
                    tup = (row.get("twist"), row.get("operator"))
                    got_c4.add(tup)
                    if abs(_require_finite_float(row.get("ell_W"), f"c4.{tup}.ell") - ELL_W_FIXED) > 1e-12:
                        errors.append(f"C4 ell_W mismatch on {tup}")
                    if row.get("positive_definite") is True:
                        c4_z_re.append(_require_nonneg_float(row.get("Z_swap_max_abs_diff"), f"c4.{tup}.z", 1e-12))
                        c4_e_re.append(_require_nonneg_float(row.get("E_negation_abs_diff"), f"c4.{tup}.e", 1e-12))
                if got_c4 != exp_c4:
                    errors.append(f"C4 control tuple coverage mismatch: got {len(got_c4)}, expected {len(exp_c4)}")
                if c4_z_re:
                    if abs(_require_nonneg_float(c4.get("max_Z_swap_abs_diff"), "c4.mz", 1e-12) - _safe_max(c4_z_re, "c4_z")) > 1e-15:
                        errors.append("C4 max_Z_swap_abs_diff inconsistent with cases")
                    if abs(_require_nonneg_float(c4.get("max_E_negation_abs_diff"), "c4.me", 1e-12) - _safe_max(c4_e_re, "c4_e")) > 1e-15:
                        errors.append("C4 max_E_negation_abs_diff inconsistent with cases")
            if isinstance(ctrls.get("C5_ordered_D5_additivity"), dict):
                c5 = ctrls["C5_ordered_D5_additivity"]
                c5_hv = _require_nonneg_float(c5.get("halfspace_vol_rel_err"), "c5.hv", 1e-10)
                c5_hw = _require_nonneg_float(c5.get("halfspace_weight_rel_err"), "c5.hs", 1e-10)
                c5_bl = _require_nonneg_float(c5.get("max_bloch_abs_diff"), "c5.bloch", 1e-11)
                c5_rk = _require_nonneg_float(c5.get("max_abs_R_nonadd_K"), "c5.rk", 1e-12)
                c5_rb = _require_nonneg_float(c5.get("max_abs_R_nonadd_B"), "c5.rb", 1e-12)
                c5_c0 = _require_nonneg_float(c5.get("max_zero_field_commutator"), "c5.comm0", 1e-13)
                d5_keys_v = ("D5_M4_N512:ordered:s+0.000:001", "D5_M4_N512:ordered:s+0.000:111")
                if isinstance(s2, dict) and isinstance(s2.get("states"), dict) and all(k in s2["states"] for k in d5_keys_v):
                    s2s = s2["states"]
                    hv_re = _safe_max([s2s[k]["extra_meta"]["halfspace_vol_rel_err"] for k in d5_keys_v], "c5_hv_re")
                    hw_re = _safe_max([s2s[k]["extra_meta"]["halfspace_weight_rel_err"] for k in d5_keys_v], "c5_hw_re")
                    bl_re = _safe_max(
                        [
                            s2s[k]["parity_checks"][br][fld]
                            for k in d5_keys_v
                            for br in BRANCHES
                            for fld in (
                                "bos_vs_bloch_abs_diff",
                                "Z0_K_vs_bloch_abs_diff",
                                "dZ0_Cs_vs_bloch_abs_diff",
                                "dZ0_CW_vs_bloch_abs_diff",
                                "Z0_Full_vs_bloch_abs_diff",
                            )
                        ],
                        "c5_bl_re",
                    )
                    rk_re = _safe_max([s2s[k]["parity_checks"][br]["abs_R_nonadd_K_base"] for k in d5_keys_v for br in BRANCHES], "c5_rk_re")
                    rb_re = _safe_max([s2s[k]["parity_checks"][br]["abs_R_nonadd_B_base"] for k in d5_keys_v for br in BRANCHES], "c5_rb_re")
                    c0_re = _safe_max([s2s[k]["parity_checks"][br]["zero_field_commutator_max_abs"] for k in d5_keys_v for br in BRANCHES], "c5_c0_re")
                    for nm, sv, rv in (
                        ("halfspace_vol_rel_err", c5_hv, hv_re),
                        ("halfspace_weight_rel_err", c5_hw, hw_re),
                        ("max_bloch_abs_diff", c5_bl, bl_re),
                        ("max_abs_R_nonadd_K", c5_rk, rk_re),
                        ("max_abs_R_nonadd_B", c5_rb, rb_re),
                        ("max_zero_field_commutator", c5_c0, c0_re),
                    ):
                        if abs(sv - rv) > 1e-15:
                            errors.append(f"C5 {nm} inconsistent with D5_M4_N512 stage2 states")

        # Optional live replay (stratified or full)
        if replay_mode in ("stratified", "full") and len(errors) == 0:
            eng = load_pinned_engine(engine_path)
            t_rep = time.perf_counter()
            if replay_mode == "stratified":
                s1_keys_to_replay = [
                    "N576:p58_vision_s2:fresh_box_32:p+0.050:s+0.050",
                    "N576:p58_haa_fresh_s2:raw:p-0.050:s-0.050",
                    "N576:p58_vision_s3:fresh_box_32:p-0.050:s-0.050",
                    "N576:p58_haa_fresh_s3:fresh_box_32:p+0.000:s+0.000",
                ]
                s2_keys_to_replay = [
                    "D5_M4_N512:ordered:s+0.000:001",
                    "N576:p58_vision_s0:fresh_box_32:p+0.000:s+0.000:001",
                    "N576:p58_haa_fresh_s0:raw:p+0.000:s+0.000:111",
                ]
            else:
                s1_keys_to_replay = sorted(payload["stage1"]["states"].keys())
                s2_keys_to_replay = sorted(payload["stage2"]["states"].keys())

            s1_rep_diffs: list[float] = []
            s2_rep_diffs: list[float] = []
            replayed_s1_fresh: dict[str, dict[str, Any]] = {}
            for skey in s1_keys_to_replay:
                st = payload["stage1"]["states"][skey]
                pts_f, bls, up_st_r, up_mk = extract_58h2b_state(
                    up_payload, up_manifest, 576, st["seed_id"], st["prep"], float(st["strain"])
                )
                fresh, _ = _stage1_worker(
                    (
                        st["seed_id"],
                        st["prep"],
                        float(st["strain"]),
                        pts_f,
                        bls,
                        up_st_r["by_branch"],
                        up_mk,
                        False,
                        str(engine_path),
                    )
                )
                replayed_s1_fresh[skey] = fresh
                for tw in TWISTS:
                    for br in BRANCHES:
                        for ch in ("B", "K"):
                            for fld in ("Z_1", "Z_3"):
                                d = abs(
                                    float(fresh["by_twist"][tw]["by_branch"][br][ch][fld])
                                    - float(st["by_twist"][tw]["by_branch"][br][ch][fld])
                                )
                                s1_rep_diffs.append(d)
                report["replayed_keys"].append(f"stage1:{skey}")

            for skey in s2_keys_to_replay:
                st = payload["stage2"]["states"][skey]
                if st["mesh_kind"] == "disordered_576":
                    pts_f, bls, up_st_r, up_mk = extract_58h2b_state(
                        up_payload, up_manifest, 576, st["seed_id"], st["prep"], 0.0
                    )
                    up_bb = up_st_r["by_branch"]
                else:
                    pts_f, bls, up_bb, up_mk = None, None, None, None
                fresh = _stage2_worker(
                    (
                        st["mesh_kind"],
                        st["seed_id"],
                        st["prep"],
                        st["twist"],
                        str(engine_path),
                        None,
                        pts_f,
                        bls,
                        up_bb,
                        up_mk,
                    )
                )
                for br in BRANCHES:
                    for op_k in STAGE2_ALL_OPS:
                        fop = fresh["by_branch"][br]["operators"][op_k]
                        sop = st["by_branch"][br]["operators"][op_k]
                        if fop["positive_definite"] != sop["positive_definite"]:
                            errors.append(f"live replay positivity mismatch on {skey}/{br}/{op_k}")
                        elif fop["positive_definite"]:
                            s2_rep_diffs.append(abs(float(fop["Z_1"]) - float(sop["Z_1"])))
                            s2_rep_diffs.append(abs(float(fop["Z_3"]) - float(sop["Z_3"])))
                report["replayed_keys"].append(f"stage2:{skey}")

            max_s1_d = _safe_max(s1_rep_diffs, "s1_rep_diffs")
            max_s2_d = _safe_max(s2_rep_diffs, "s2_rep_diffs")
            if max_s1_d > 1e-11:
                errors.append(f"stage1 live replay max abs diff {max_s1_d:.3e} > 1e-11")
            if max_s2_d > 1e-11:
                errors.append(f"stage2 live replay max abs diff {max_s2_d:.3e} > 1e-11")
            report["stage1_replay_max_abs_diff"] = max_s1_d
            report["stage2_replay_max_abs_diff"] = max_s2_d
            report["replay_wall_seconds"] = round(time.perf_counter() - t_rep, 3)

            # Swapped-table MUST-FAIL self-test (self-consistently forged K table caught by live replay & manifest!)
            def _make_consistent_forged_copy(base_doc: dict[str, Any], target_key: str, delta: float) -> dict[str, Any]:
                d_mut = copy.deepcopy(base_doc)
                st_m = d_mut["payload"]["stage1"]["states"][target_key]
                sv_m = float(st_m["strain"])
                k_rec = st_m["by_twist"]["001"]["by_branch"]["scaled"]["K"]
                k_rec["Z_1"] = float(k_rec["Z_1"]) + delta
                k_rec["Z_0"] = 0.5 * (float(k_rec["Z_1"]) + float(k_rec["Z_3"]))
                k_rec["E"] = math.exp(-2.0 * sv_m) * float(k_rec["Z_3"]) - math.exp(2.0 * sv_m) * float(k_rec["Z_1"])
                d_mut["payload"]["stage1"]["aggregation"] = aggregate_stage1(
                    d_mut["payload"]["stage1"]["states"], ref_cont
                )
                d_mut["payload_sha256"] = _canonical_payload_sha256(d_mut["payload"])
                return d_mut

            sampled_k = s1_keys_to_replay[0]
            unsampled_k = next(
                (
                    k
                    for k in sorted(payload["stage1"]["states"].keys())
                    if k not in s1_keys_to_replay and "s+0.000" not in k
                ),
                next(k for k in sorted(payload["stage1"]["states"].keys()) if "s+0.000" not in k),
            )
            doc_swap_s = _make_consistent_forged_copy(doc, sampled_k, 1e-5)
            forged_z1_s = float(doc_swap_s["payload"]["stage1"]["states"][sampled_k]["by_twist"]["001"]["by_branch"]["scaled"]["K"]["Z_1"])
            live_z1_s = float(replayed_s1_fresh[sampled_k]["by_twist"]["001"]["by_branch"]["scaled"]["K"]["Z_1"])
            sampled_caught_by_replay = abs(live_z1_s - forged_z1_s) > 1e-11

            doc_swap_u = _make_consistent_forged_copy(doc, unsampled_k, 1e-5)
            ok_u_noman, _, _ = validate_archive(
                doc_swap_u,
                manifest_doc=None,
                manifest_was_supplied=False,
                replay_mode="none",
                skip_continuum_recompute=True,
                cached_continuum=ref_cont,
                engine_path=engine_path,
                upstream_results_path=upstream_results_path,
                upstream_manifest_path=upstream_manifest_path,
                script_path=script_path,
            )
            ok_u_man, errs_u_man, _ = validate_archive(
                doc_swap_u,
                manifest_doc=manifest_doc,
                manifest_was_supplied=(manifest_doc is not None),
                replay_mode="none",
                skip_continuum_recompute=True,
                cached_continuum=ref_cont,
                engine_path=engine_path,
                upstream_results_path=upstream_results_path,
                upstream_manifest_path=upstream_manifest_path,
                script_path=script_path,
            )
            manifest_caught_u = (manifest_doc is None) or (
                (not ok_u_man) and any("manifest" in e for e in errs_u_man)
            )
            report["swapped_table_self_test"] = {
                "sampled_key": sampled_k,
                "sampled_live_replay_diff": abs(live_z1_s - forged_z1_s),
                "sampled_rejected_by_replay": bool(sampled_caught_by_replay),
                "unsampled_key": unsampled_k,
                "unsampled_self_consistent_without_manifest": bool(ok_u_noman),
                "unsampled_rejected_by_manifest": bool(manifest_caught_u),
                "passed": bool(sampled_caught_by_replay and ok_u_noman and manifest_caught_u),
            }
            if not report["swapped_table_self_test"]["passed"]:
                errors.append("swapped_table_self_test failed")

        # Bind provenance digests into every validation receipt (GPT Pro §1 recommendation)
        report["bound_digests"] = {
            "results_payload_sha256": actual_psha,
            "manifest_payload_sha256": derived_msha,
            "script_sha256": live_script_sha,
            "engine_sha256": PINNED_ENGINE_SHA256,
            "upstream_58h2b_payload_sha256": PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256,
            "upstream_58h2b_manifest_payload_sha256": PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256,
        }

    except Exception as exc:
        errors.append(f"malformed document structure: {type(exc).__name__}: {exc}")

    return len(errors) == 0, errors, report


def run_tamper_suite(
    doc: dict[str, Any],
    manifest_doc: dict[str, Any],
    *,
    engine_path: pathlib.Path = DEFAULT_ENGINE_PATH,
    upstream_results_path: pathlib.Path = DEFAULT_UPSTREAM_RESULTS_PATH,
    upstream_manifest_path: pathlib.Path = DEFAULT_UPSTREAM_MANIFEST_PATH,
    script_path: pathlib.Path = pathlib.Path(__file__),
) -> dict[str, Any]:
    """16-case adversarial tamper suite covering every Probe 58H-2B R1 & R2 defect class."""
    up_payload, _ = load_pinned_58h2b_archive(upstream_results_path, upstream_manifest_path)
    cached_cont = compute_continuum_references(up_payload)

    def _rehash(d: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
        psha = _canonical_payload_sha256(d["payload"])
        d["payload_sha256"] = psha
        mp = derive_anchored_manifest(d["payload"], psha)
        return d, {"manifest_payload": mp, "manifest_payload_sha256": _canonical_payload_sha256(mp)}

    checks: list[dict[str, Any]] = []

    def _run_case(name: str, expect_ok: bool, d_mod: Any, m_mod: Any, m_supplied: bool = True) -> None:
        ok, errs, _ = validate_archive(
            d_mod,
            manifest_doc=m_mod,
            manifest_was_supplied=m_supplied,
            replay_mode="none",
            skip_continuum_recompute=True,
            cached_continuum=cached_cont,
            engine_path=engine_path,
            upstream_results_path=upstream_results_path,
            upstream_manifest_path=upstream_manifest_path,
            script_path=script_path,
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

    # 1. Cross-BLAS tiny continuum jitter accepted
    d1 = copy.deepcopy(doc)
    d1["payload"]["continuum_references"]["by_branch"]["fixed"]["by_twist"]["001"]["D_orb"] += 1e-14
    d1, m1 = _rehash(d1)
    _run_case("cross_blas_tiny_jitter_accepted", True, d1, m1)

    # 2. 1% continuum tamper rejected
    d2 = copy.deepcopy(doc)
    d2["payload"]["continuum_references"]["by_branch"]["fixed"]["by_twist"]["001"]["D_orb"] *= 1.01
    d2, m2 = _rehash(d2)
    _run_case("continuum_1pct_tamper_rejected", False, d2, m2)

    # 3. Null explicitly supplied manifest rejected (R2 M3!)
    _run_case("null_supplied_manifest_rejected", False, copy.deepcopy(doc), None, m_supplied=True)

    # 4. Quoted "NaN" in C2 control rejected (R1 H3 / R2 H2!)
    d4 = copy.deepcopy(doc)
    d4["payload"]["controls"]["C2_finite_field_fd"]["cases"][0]["ell_W"] = "NaN"
    _run_case("quoted_nan_control_rejected", False, d4, manifest_doc)

    # 5. Mutated C2 ell_W (0.65 on scaled row) rejected (R2 H2!)
    d5 = copy.deepcopy(doc)
    for row in d5["payload"]["controls"]["C2_finite_field_fd"]["cases"]:
        if row["branch"] == "scaled":
            row["ell_W"] = 0.65
            break
    d5, m5 = _rehash(d5)
    _run_case("mutated_c2_scaled_ellW_rejected", False, d5, m5)

    # 6. Dropped C3 broken-midpoint control case rejected (R2 H2!)
    d6 = copy.deepcopy(doc)
    d6["payload"]["controls"]["C3_pure_gauge_vs_broken_midpoint"]["cases"].pop()
    d6, m6 = _rehash(d6)
    _run_case("dropped_c3_case_rejected", False, d6, m6)

    # 7. Copied-preparation pseudoreplication (H1!) rejected via 58H-2B manifest & distinctness
    d7 = copy.deepcopy(doc)
    k_src = "N576:p58_haa_fresh_s1:fresh_box_32:p+0.050:s+0.050"
    k_dst = "N576:p58_haa_fresh_s2:fresh_box_32:p+0.050:s+0.050"
    d7["payload"]["stage1"]["states"][k_dst]["coord_sha256"] = d7["payload"]["stage1"]["states"][k_src]["coord_sha256"]
    d7, m7 = _rehash(d7)
    _run_case("copied_preparation_pseudoreplication_rejected", False, d7, m7)

    # 8. Negative geometry error field rejected (R2 M2!)
    d8 = copy.deepcopy(doc)
    d8["payload"]["stage1"]["states"][k_src]["geom_audit"]["fermion_slope_tensor_err"] = -1.0
    d8, m8 = _rehash(d8)
    _run_case("negative_geom_error_rejected", False, d8, m8)

    # 9. Impossible nonmin_faces > n_faces rejected (R2 M2!)
    d9 = copy.deepcopy(doc)
    d9["payload"]["stage1"]["states"][k_src]["geom_audit"]["nonmin_faces"] = 9999999
    d9, m9 = _rehash(d9)
    _run_case("impossible_nonmin_faces_rejected", False, d9, m9)

    # 10. Nonfinite-before-max direct helper test (R2 M1!)
    m1_caught = False
    try:
        _safe_max([1.0, float("nan"), 2.0], "tamper_nan")
    except ValueError:
        m1_caught = True
    checks.append(
        {
            "case": "safe_max_rejects_nan_before_reduction",
            "expect_ok": True,
            "got_ok": m1_caught,
            "passed": m1_caught,
            "first_error": None if m1_caught else "_safe_max swallowed NaN",
        }
    )

    # 11. Stage 2 R_nonadd falsification rejected
    d11 = copy.deepcopy(doc)
    d11["payload"]["stage2"]["states"]["N576:p58_vision_s0:fresh_box_32:p+0.000:s+0.000:001"]["by_branch"]["fixed"]["K_base_decomposition"]["R_nonadd"] = 0.0
    d11, m11 = _rehash(d11)
    _run_case("stage2_falsified_R_nonadd_rejected", False, d11, m11)

    # 12. Stage 2 indefinite spectrum mislabeled OK_POSITIVE rejected
    d12 = copy.deepcopy(doc)
    op12 = d12["payload"]["stage2"]["states"]["N576:p58_vision_s0:fresh_box_32:p+0.000:s+0.000:001"]["by_branch"]["scaled"]["operators"]["K_Cs"]
    op12["lambda_min"] = -0.1
    op12["positive_definite"] = True
    op12["status"] = "OK_POSITIVE"
    d12, m12 = _rehash(d12)
    _run_case("stage2_indefinite_mislabeled_positive_rejected", False, d12, m12)

    # 13. Stage 1 aggregation tampering rejected
    d13 = copy.deepcopy(doc)
    d13["payload"]["stage1"]["aggregation"]["by_group"]["withheld_pair_2_6"]["by_prep_branch"]["fresh_box_32:scaled"]["by_twist"]["001"]["D_K"]["mean"] = -1.0
    d13, m13 = _rehash(d13)
    _run_case("stage1_tampered_group_mean_rejected", False, d13, m13)

    # 14. Protocol mutation rejected
    d14 = copy.deepcopy(doc)
    d14["payload"]["metadata"]["protocol"]["m"] = 99.0
    d14, m14 = _rehash(d14)
    _run_case("protocol_tamper_rejected", False, d14, m14)

    # 15. Original manifest catches rehashed payload mutation
    d15 = copy.deepcopy(doc)
    d15["payload"]["stage1"]["states"][k_src]["by_twist"]["001"]["by_branch"]["fixed"]["K"]["Z_1"] += 1e-4
    d15["payload_sha256"] = _canonical_payload_sha256(d15["payload"])
    _run_case("original_manifest_catches_rehashed_mutation", False, d15, manifest_doc)

    # 16. Malformed top-level {} rejected cleanly (R2 L1!)
    _run_case("malformed_empty_dict_rejected_cleanly", False, {}, manifest_doc)

    return {
        "n_cases": len(checks),
        "all_passed": all(c["passed"] for c in checks),
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Section 9: Main execution & CLI
# ---------------------------------------------------------------------------

def run_full_probe(
    *,
    workers: int,
    engine_path: pathlib.Path,
    upstream_results_path: pathlib.Path,
    upstream_manifest_path: pathlib.Path,
    results_out: pathlib.Path,
    manifest_out: pathlib.Path,
    stdout_out: pathlib.Path,
) -> tuple[dict[str, Any], dict[str, Any], str]:
    t_start = time.perf_counter()
    eng = load_pinned_engine(engine_path)
    up_payload, up_manifest = load_pinned_58h2b_archive(upstream_results_path, upstream_manifest_path)

    print(f"[58H-3] Computing first-principles smooth continuum references...", flush=True)
    continuum = compute_continuum_references(up_payload)

    print(f"[58H-3] Running controls C2 (FD), C3 (pure gauge vs broken midpoint), C4 (1<->3 rotation)...", flush=True)
    ctrls = run_controls_c2_c3_c4(up_payload, up_manifest, eng)

    print(f"[58H-3] Pre-extracting all 48 verified N=576 states from pinned 58H-2B archive...", flush=True)
    s2_reuse_keys = {
        f"N576:{sid}:{pr}:p+0.000:s+0.000"
        for sid in STAGE2_DISORDERED_SEEDS
        for pr in PREPS
    }
    s1_tasks = []
    up_by_branch_cache: dict[str, dict[str, Any]] = {}
    for sid in ALL_SEEDS:
        for pr in PREPS:
            for sv in STRAINS:
                pts_f, bls, up_st_r, up_mk = extract_58h2b_state(
                    up_payload, up_manifest, 576, sid, pr, sv
                )
                keep_mesh = up_mk in s2_reuse_keys
                if keep_mesh:
                    up_by_branch_cache[up_mk] = up_st_r["by_branch"]
                s1_tasks.append(
                    (sid, pr, sv, pts_f, bls, up_st_r["by_branch"], up_mk, keep_mesh, str(engine_path))
                )

    print(f"[58H-3] Running Stage 1 (48 N=576 meshes, workers={workers})...", flush=True)
    s1_states: dict[str, dict[str, Any]] = {}
    reused_meshes: dict[str, dict[str, Any]] = {}
    if workers <= 1:
        s1_results = [_stage1_worker(t) for t in s1_tasks]
    else:
        with cf.ProcessPoolExecutor(max_workers=workers) as pool:
            s1_results = list(pool.map(_stage1_worker, s1_tasks))
    for st, mesh_opt in s1_results:
        s1_states[st["state_key"]] = st
        if mesh_opt is not None:
            reused_meshes[st["state_key"]] = mesh_opt

    s1_agg = aggregate_stage1(s1_states, continuum)
    max_s1_bos = _safe_max([st["max_bos_parity_err_vs_58h2b"] for st in s1_states.values()], "s1_bos_par")
    max_s1_bchain = _safe_max([st["max_B_chain_err"] for st in s1_states.values()], "s1_bchain")
    print(
        f"[58H-3] Stage 1 done: withheld_2_6={s1_agg['withheld_pair_2_6_passed']}, "
        f"withheld_3_7={s1_agg['withheld_pair_3_7_passed']}, gate={s1_agg['stage2_gate_passed']}",
        flush=True,
    )

    s2_states: dict[str, dict[str, Any]] = {}
    s2_executed = False
    if s1_agg["stage2_gate_passed"]:
        s2_executed = True
        print(f"[58H-3] Stage 1 gate PASSED — running Stage 2 (D_5 N=512 + 4 reused N=576 s=0 meshes, workers={workers})...", flush=True)
        d5_mesh = build_ordered_d5_mesh(4, eng)
        s2_tasks = [
            ("ordered_D5", "ordered_D5", "ordered", tw, str(engine_path), d5_mesh, None, None, None, None)
            for tw in TWISTS
        ] + [
            (
                "disordered_576",
                sid,
                pr,
                tw,
                str(engine_path),
                reused_meshes[f"N576:{sid}:{pr}:p+0.000:s+0.000"],
                None,
                None,
                up_by_branch_cache[f"N576:{sid}:{pr}:p+0.000:s+0.000"],
                f"N576:{sid}:{pr}:p+0.000:s+0.000",
            )
            for sid in STAGE2_DISORDERED_SEEDS
            for pr in PREPS
            for tw in TWISTS
        ]
        if workers <= 1:
            s2_results = [_stage2_worker(t) for t in s2_tasks]
        else:
            with cf.ProcessPoolExecutor(max_workers=workers) as pool:
                s2_results = list(pool.map(_stage2_worker, s2_tasks))
        for st in s2_results:
            s2_states[st["state_key"]] = st
        print(f"[58H-3] Stage 2 done ({len(s2_states)} states).", flush=True)
    else:
        print("[58H-3] Stage 1 withheld gate FAILED — skipping Stage 2 per protocol.", flush=True)

    # Assemble C1 (algebraic identities across all Stage 1 & Stage 2 states) & C5 (ordered D_5 additivity)
    split_errs = []
    herm_errs = []
    trspin_errs = []
    for st in s2_states.values():
        for br in BRANCHES:
            aa = st["by_branch"][br]["algebraic_audit"]
            split_errs.append(aa["max_Q_split_identity_err"])
            herm_errs.append(aa["max_hermiticity_err"])
            trspin_errs.append(aa["max_spin_trace_err"])
    c1_max_split = _safe_max(split_errs, "c1_split") if split_errs else 0.0
    c1_max_herm = _safe_max(herm_errs, "c1_herm") if herm_errs else 0.0
    c1_max_tr = _safe_max(trspin_errs, "c1_tr") if trspin_errs else 0.0
    ctrls["C1_algebraic_identities"] = {
        "passed": bool(
            len(split_errs) > 0
            and c1_max_split < 1e-11
            and c1_max_herm < 1e-12
            and c1_max_tr < 1e-12
            and max_s1_bchain < 1e-11
        ),
        "n_stage2_branch_checks": len(split_errs),
        "max_Q_split_identity_err": c1_max_split,
        "max_hermiticity_err": c1_max_herm,
        "max_spin_trace_err": c1_max_tr,
        "max_B_chain_err": max_s1_bchain,
    }

    d5_keys = ["D5_M4_N512:ordered:s+0.000:001", "D5_M4_N512:ordered:s+0.000:111"]
    if all(k in s2_states for k in d5_keys):
        d5_hs_w = _safe_max([s2_states[k]["extra_meta"]["halfspace_weight_rel_err"] for k in d5_keys], "d5_hs_w")
        d5_hs_v = _safe_max([s2_states[k]["extra_meta"]["halfspace_vol_rel_err"] for k in d5_keys], "d5_hs_v")
        d5_bloch = _safe_max(
            [
                s2_states[k]["parity_checks"][br][fld]
                for k in d5_keys
                for br in BRANCHES
                for fld in (
                    "bos_vs_bloch_abs_diff",
                    "Z0_K_vs_bloch_abs_diff",
                    "dZ0_Cs_vs_bloch_abs_diff",
                    "dZ0_CW_vs_bloch_abs_diff",
                    "Z0_Full_vs_bloch_abs_diff",
                )
            ],
            "d5_bloch",
        )
        d5_rk = _safe_max(
            [s2_states[k]["parity_checks"][br]["abs_R_nonadd_K_base"] for k in d5_keys for br in BRANCHES],
            "d5_rk",
        )
        d5_rb = _safe_max(
            [s2_states[k]["parity_checks"][br]["abs_R_nonadd_B_base"] for k in d5_keys for br in BRANCHES],
            "d5_rb",
        )
        d5_c0 = _safe_max(
            [s2_states[k]["parity_checks"][br]["zero_field_commutator_max_abs"] for k in d5_keys for br in BRANCHES],
            "d5_c0",
        )
        c5_passed = bool(
            d5_hs_w < 1e-10
            and d5_hs_v < 1e-10
            and d5_bloch < 1e-11
            and d5_rk < 1e-12
            and d5_rb < 1e-12
            and d5_c0 < 1e-13
        )
    else:
        d5_hs_w = d5_hs_v = d5_bloch = d5_rk = d5_rb = d5_c0 = 1.0
        c5_passed = False

    ctrls["C5_ordered_D5_additivity"] = {
        "passed": c5_passed,
        "halfspace_vol_rel_err": d5_hs_v,
        "halfspace_weight_rel_err": d5_hs_w,
        "max_bloch_abs_diff": d5_bloch,
        "max_abs_R_nonadd_K": d5_rk,
        "max_abs_R_nonadd_B": d5_rb,
        "max_zero_field_commutator": d5_c0,
    }

    script_sha = _sha256_file(pathlib.Path(__file__))
    wall_total = round(time.perf_counter() - t_start, 3)

    payload: dict[str, Any] = {
        "metadata": {
            "script_version": SCRIPT_VERSION,
            "script_sha256": script_sha,
            "engine_sha256": PINNED_ENGINE_SHA256,
            "upstream_58h2b_results_file_sha256": PINNED_UPSTREAM_RESULTS_FILE_SHA256,
            "upstream_58h2b_payload_sha256": PINNED_UPSTREAM_RESULTS_PAYLOAD_SHA256,
            "upstream_58h2b_manifest_file_sha256": PINNED_UPSTREAM_MANIFEST_FILE_SHA256,
            "upstream_58h2b_manifest_payload_sha256": PINNED_UPSTREAM_MANIFEST_PAYLOAD_SHA256,
            "protocol": _protocol_dict(),
            "telemetry": {"workers": int(workers), "wall_seconds": wall_total},
        },
        "continuum_references": continuum,
        "controls": ctrls,
        "stage1": {
            "n_states": len(s1_states),
            "max_bos_parity_err_vs_58h2b": max_s1_bos,
            "max_B_chain_err": max_s1_bchain,
            "states": {k: s1_states[k] for k in sorted(s1_states)},
            "aggregation": s1_agg,
        },
        "stage2": {
            "executed": s2_executed,
            "n_states": len(s2_states),
            "states": {k: s2_states[k] for k in sorted(s2_states)},
        },
    }

    payload_sha = _canonical_payload_sha256(payload)
    results_doc = {"payload_sha256": payload_sha, "payload": payload}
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
        obj = json.loads(raw)
    except Exception as exc:
        return False, None, f"malformed JSON in {label} ({path}): {type(exc).__name__}: {exc}"
    return True, obj, None


def main(argv: list[str] | None = None) -> int:
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")

    parser = argparse.ArgumentParser(description=f"Probe 58H-3 ({SCRIPT_VERSION}) Operator Intervention")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--engine", type=pathlib.Path, default=DEFAULT_ENGINE_PATH)
    parser.add_argument("--upstream-results", type=pathlib.Path, default=DEFAULT_UPSTREAM_RESULTS_PATH)
    parser.add_argument("--upstream-manifest", type=pathlib.Path, default=DEFAULT_UPSTREAM_MANIFEST_PATH)
    parser.add_argument("--results-out", type=pathlib.Path, default=DEFAULT_RESULTS_OUT)
    parser.add_argument("--manifest-out", type=pathlib.Path, default=DEFAULT_MANIFEST_OUT)
    parser.add_argument("--stdout-out", type=pathlib.Path, default=DEFAULT_STDOUT_OUT)
    parser.add_argument("--validate-only", type=pathlib.Path, default=None)
    parser.add_argument("--manifest", type=pathlib.Path, default=None)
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

        ok, errs, rep = validate_archive(
            doc,
            manifest_doc=manifest_doc,
            manifest_was_supplied=manifest_supplied,
            replay_mode=args.replay_mode,
            engine_path=args.engine,
            upstream_results_path=args.upstream_results,
            upstream_manifest_path=args.upstream_manifest,
            script_path=pathlib.Path(__file__),
        )
        if args.validate_only.is_file():
            rep["results_file_sha256"] = _sha256_file(args.validate_only)
        if manifest_file_sha is not None:
            rep["manifest_file_sha256"] = manifest_file_sha

        out_obj: dict[str, Any] = {"valid": ok, "errors": errs, "report": rep}
        # R2 L1 fix: NEVER execute tamper suite on an invalid input document!
        if args.run_tamper_suite and ok:
            if manifest_doc is None:
                manifest_doc = {
                    "manifest_payload": derive_anchored_manifest(doc["payload"], doc["payload_sha256"]),
                }
                manifest_doc["manifest_payload_sha256"] = _canonical_payload_sha256(manifest_doc["manifest_payload"])
            ts = run_tamper_suite(
                doc,
                manifest_doc,
                engine_path=args.engine,
                upstream_results_path=args.upstream_results,
                upstream_manifest_path=args.upstream_manifest,
                script_path=pathlib.Path(__file__),
            )
            out_obj["tamper_suite"] = ts
            if not ts["all_passed"]:
                out_obj["valid"] = False
                out_obj["errors"].append("one or more tamper_suite cases failed")

        print(json.dumps(out_obj, indent=2, sort_keys=True, allow_nan=False))
        return 0 if out_obj["valid"] else 2

    res_doc, man_doc, stdout_txt = run_full_probe(
        workers=args.workers,
        engine_path=args.engine,
        upstream_results_path=args.upstream_results,
        upstream_manifest_path=args.upstream_manifest,
        results_out=args.results_out,
        manifest_out=args.manifest_out,
        stdout_out=args.stdout_out,
    )
    print(stdout_txt, end="", flush=True)
    ok, errs, _ = validate_archive(
        res_doc,
        manifest_doc=man_doc,
        manifest_was_supplied=True,
        replay_mode="none",
        engine_path=args.engine,
        upstream_results_path=args.upstream_results,
        upstream_manifest_path=args.upstream_manifest,
        script_path=pathlib.Path(__file__),
    )
    if not ok:
        print(f"Post-run validation failed: {errs}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
