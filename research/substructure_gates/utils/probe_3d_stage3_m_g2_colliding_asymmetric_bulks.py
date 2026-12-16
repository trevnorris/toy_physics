#!/usr/bin/env python3
"""
Probe 54 (Track 2 / M-G2 -- probe54_v3): Colliding Asymmetric Spin-0 / Spin-1/2
4D Bulks -- Coupled Jordan-Frame 5D Gravity-Scalar BVPs, Zero-Bare-Lambda_5
and Zero-C4-Flux Bulk Warping, Asymmetry-Locked Zero-Core-Lift Slabs, Stability,
4D Universality, Coupled Mutually-Adjoint Dirac Pair, Short-Range Chiral Splitting,
Asymmetric RS2 Crossover, and Finite 5D Graph Cross-Check.

Scope and Epistemic Framing:
  - Uses Stage A's shared minimal-length proper-time regulator rho(s) = exp(-1/s)
    on equal-DOF n_s = 2 n_f multiplets (4 real minimal scalars + 1 4-component
    5D Dirac fermion) inside an explicit shared-regulator multi-sector effective
    realization (not a single bare determinant with one species):
      * Version 2B (V2B): three-sector effective ledger under rho(s) = exp(-1/s):
        (1) finer degenerate bulk gravity sea (N_bulk = 35 at Lambda_B = 20 Lambda_slab,
            x_B_bulk = x_F_bulk = X0*(1 + eta_b*s/SB)^2 => V_1L_bulk === 0 identically),
        (2) CW slab-condensation multiplet (N_cw = 1 at Lambda_slab = 1),
        (3) spin-0-favored asymmetric bulk-splitting multiplet (N_sp = 1 at Lambda_slab = 1).
        All three sectors enter both M_5^3(s) (Jordan F(s)) and V_J(s) consistently.
        Both bare Lambda_5 and C4 flux are imposed as zero (0.0); V2B_ZeroEps_AsymLocked
        additionally sets the explicit core lift eps_core = 0.0.
      * Version 1 (V1): slab-normalized phenomenological comparison model pairing
        opposite-side spin-0 (-w) vs. spin-1/2 (+w) bulk stiffness (carrying
        W_BULK_GRAV = 280,000) with a slab-unit-normalized odd potential (not
        35 * 20^5 = 1.12e8, which would require a separate microscopic subtraction law),
        CW slab wall, positive-definite brane-charged C4 flux (q_5(s)^2/2 > 0 everywhere),
        and negative bulk baseline -Lambda_J.
      * Version 2A (V2A): opposite-side spin-0 (-w) vs. spin-1/2 (+w) bulk at zero
        bare Lambda_5 and zero C4 flux (prescribed-mass positive-vacuum sign-wall obstruction).
      * Stage-C phenomenological slab couplings: unclipped bulk-vacuum-aligned Maxwell
        profile Z_4(s) = ((s - s_min)*(s_pls - s)/(-s_min*s_pls))^2 (strictly vanishing
        to second order at both true bulk vacua so the 4D photon zero mode is normalizable
        on the full real line) and bilayer Yukawa mass M_eff(s).
  - Coordinate and unit conventions: BVP ODEs run in reduced Einstein proper distance w_red
    (w_phys = SCALE_W_PHYS * w_red, SCALE_W_PHYS = (4 pi)^{5/4} = 23.65986869118245).
    Imposed reciprocal-distance parameters DIRAC_MB = 1.5 and TT_UV_P_RED = 0.25 are in
    reciprocal reduced-distance units (corresponding to 0.06339849 and 0.01056641 in
    reciprocal physical-distance units). Dimensionless ratios (l_AdS/H, k_+/k_-, F_-/F_+,
    QL/QR, GL/GR, G_TT ratios, c_G/c_F) are coordinate-invariant; geometric warp integrals
    int e^{2A} dw_red are reported alongside physical M_Pl,4^2 = M_{5,0}^3 * SCALE_W_PHYS * int e^{2A} dw_red.
    V2B_Arch2Match_ZeroLam5_ZeroC4 is an approximate (~3.9%) thick-slab l_AdS/H ratio comparison
    against Stage C Arch2.
  - Explicitly tracks remaining open seams (E01 static-flatness selection of delta_0,
    shared-regulator effective ledger vs. single microscopic determinant, bulk-sea degeneracy
    protection, finite-box SL and Dirac continuum spectra, M-G3 sourced screening, and E06-2
    live 4+1D two-body 0PN free fall).
"""

from __future__ import annotations

import concurrent.futures
import functools
import hashlib
import json
import math
import os
import pathlib
import platform
import re
import sys
import time
from typing import Any

import numpy as np
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as sspec
import sympy as sp

SCHEMA_VERSION = "probe54_v4"
SCRIPT_PATH = pathlib.Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json"
STDOUT_OUT = RESULTS_DIR / "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_stdout.txt"

# Pinned upstream files, SHA-256 digests, and reference scalars
STAGE_C_JSON = RESULTS_DIR / "step4_unified_5d_mathematica_formalization_results.json"
STAGE_C_FILE_SHA256 = "d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f"
STAGE_C_PAYLOAD_SHA256 = "5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c"
STAGE_C_ARCH2_H = 8.0
STAGE_C_ARCH2_KADS = 0.000244076655638766
STAGE_C_STAGEA_HGRADE = 93.55104008666024
STAGE_C_STAGEA_KADS = 5.414287966707842e-06

PROBE48_JSON = RESULTS_DIR / "probe48_3d_stage3_asymmetric_spin0_spin12_bulk_results.json"
PROBE48_FILE_SHA256 = "f48dc0f3e1d89dac8d88b2b6e1c1cd1e1a1580bf6e37217b2970d2db3c129404"
PROBE48_PAYLOAD_SHA256 = "2b536fb8f688fe8756b9d104bc5641686b506416967dfa9019858442fd757dd4"
PROBE48_M53_RATIO = 1.7791528254016304
PROBE48_K_RATIO_JOR = 1.6162593323863175
PROBE48_THIN_KINK_RMS = 1.1537494918361095

PROBE53_JSON = RESULTS_DIR / "probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json"
PROBE53_FILE_SHA256 = "6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390"
PROBE53_PAYLOAD_SHA256 = "9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f"

# Stage-A exact microscopic constants (in Lambda_slab = 1 units)
LOOP_PREF = (4.0 * math.pi) ** (-2.5)
SCALE_W_PHYS = (4.0 * math.pi) ** 1.25
SQRT_PI = math.sqrt(math.pi)
X0 = 0.25
YB_CW = 2.0
YF_CW = 1.0
XB = 0.4
SB = math.sqrt(XB)
N_BULK_STAGE_A = 35.0
FINER_BULK_RATIO = 20.0
N_CW = 1.0
N_SP = 1.0
W_BULK_GRAV = N_BULK_STAGE_A * (FINER_BULK_RATIO ** 3)  # 280,000.0
DIRAC_MB = 1.5  # reciprocal reduced-distance units (DIRAC_MB / SCALE_W_PHYS = 0.06339849 in reciprocal physical units)
DIRAC_WILSON_R = 2.5  # 4th-order negative symmetric Wilson stabilizer strength (r_W > 1.5 eliminates all doublers & edge modes)
TT_UV_P_RED = 0.25  # reciprocal reduced-distance units (TT_UV_P_RED / SCALE_W_PHYS = 0.01056641 in reciprocal physical units)
FLAT5D_REF_K = 2.5e-4  # fixed canonical reference inverse length scale for the unwarped flat-5D control
GRAPH_N_NODES = 128
GRAPH_D = 5
GRAPH_L_BOX = 3.2
GRAPH_ELL = 1.0
GRAPH_SEEDS: tuple[int, ...] = tuple(5401 + 17 * k for k in range(8))

# Exact 1-loop Schwinger O(F^4) rational coefficients (derived symbolically in P54A T6)
K1_SC_EXACT = 7.0 / 45.0
K2_SC_EXACT = 1.0 / 45.0
K1_DI_EXACT = 8.0 / 45.0
K2_DI_EXACT = 14.0 / 45.0

# Canonical 5.0-decade RS2 radial grid (r / l_eff) and vectorized Gauss-Legendre rule (cutoff 400*pi)
RS2_CANONICAL_RATIOS: tuple[float, ...] = (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
RS2_QUADRATURE_S_MAX = 400.0 * math.pi
_GL12_S_RAW, _GL12_W_RAW = np.polynomial.legendre.leggauss(12)
_GL12_S = 0.5 * (_GL12_S_RAW + 1.0)
_GL12_W = 0.5 * _GL12_W_RAW
_RS2_EDGES = np.concatenate(([0.0], np.geomspace(1e-8, math.pi, 40), np.linspace(math.pi, RS2_QUADRATURE_S_MAX, 800)[1:]))
_RS2_SMAT = _RS2_EDGES[:-1, None] + (_RS2_EDGES[1:, None] - _RS2_EDGES[:-1, None]) * _GL12_S[None, :]
_RS2_S_FLAT = _RS2_SMAT.ravel()
_RS2_W_FLAT = ((_RS2_EDGES[1:, None] - _RS2_EDGES[:-1, None]) * _GL12_W[None, :] * np.cos(_RS2_SMAT)).ravel()

# Canonical immutable scope metadata
CANONICAL_OPEN_SEAMS: tuple[str, ...] = (
    "E01_RS2_flatness_selection: Zero-bare-Lambda_5 Version 2B eliminates bare Lambda_5, C4 flux, and (in V2B_ZeroEps) explicit eps_core, but exact static 4D flatness (H_4 = 0) still imposes a necessary equilibrium condition selecting bulk spin-0/spin-1/2 splitting delta_0_* via the asymmetric RS2 sum rule (fixed-tension thin-wall derivative d(H_4^2)/d(ln delta_0) = -k_- k_+; global parameter uniqueness is not proven).",
    "M-G2_shared_regulator_effective_ledger: Version 2B is a shared-regulator three-sector effective realization (N_bulk = 35 degenerate finer bulk sea + N_cw = 1 CW slab multiplet + N_sp = 1 bulk-splitting multiplet, all included in both F(s) and V_J(s), with phenomenological Stage-C Z_4 and bilayer Yukawa M_eff); V1 pairs W_BULK_GRAV = 280,000 stiffness with a slab-unit-normalized odd potential rather than 35 * 20^5 = 1.12e8. Consolidating all sectors and EM couplings into one microscopic determinant remains open.",
    "M-G2_bulk_degeneracy_protection: The finer bulk gravity sea preserves boson-fermion degeneracy (V_1L_bulk = 0) while carrying bulk-to-bulk mass asymmetry; if the finer bulk multiplets split directly instead of N_sp = 1, the equilibrium splitting drops from O(1e-4) to O(1e-13).",
    "M-G2_finite_box_spectral_continuum: Scalar Sturm-Liouville positivity is established on finite core and extended Dirichlet domains (m_0^2 shifts by up to 8.2% on extension), and the 4th-order square mutually-adjoint Dirac eigenpair is established on matched finite boxes; full-line continuum scalar mass gaps and warped conformal-distance Dirac resonance/decay widths remain open.",
    "M-G3_sourced_susceptibility_and_screening: Full thick-wall 4+1D asymmetric PPN crossover beyond the thin-wall exterior surrogate, sourced gravitational thickness susceptibility d(ln H)/d(Phi), extended-body breathing-mode screening, and Stage-C open BI/frame-dragging completions remain open.",
    "E06-2_dynamical_0PN_free_fall: Live 4+1D dynamical two-body Newtonian (0PN) free fall and Millikan hover on the warped asymmetric slab remain open; Probe 54 supplies no independent derivation of E06-2.",
)

CANONICAL_SPECIES_CONVENTION = (
    "Shared minimal-length proper-time regulator rho(s) = exp(-1/s) on equal-DOF n_s = 2 n_f multiplets "
    "(4 real minimal scalars + 1 4-component 5D Dirac fermion): V_1L = 2 (4 pi)^(-5/2) [-J_{7/2}(x_B) + J_{7/2}(x_F)], "
    "M_5^3 = (4 pi)^(-5/2) [(2/3) J_{5/2}(x_B) + (1/3) J_{5/2}(x_F)], Z_EM = (4 pi)^(-5/2) [(2/3) J_{3/2}(x_B) + (4/3) J_{3/2}(x_F)]. "
    "V2B combines three consistent sectors (N_bulk=35 degenerate bulk sea at Lambda_B=20, N_cw=1 CW slab multiplet, N_sp=1 split multiplet) "
    "entering both F(s) and V_J(s); V1 pairs bulk stiffness W_BULK_GRAV=280,000 with a slab-unit-normalized odd potential and positive C4 flux; "
    "both are paired with Stage-C bulk-vacuum-aligned Z_4(s) and bilayer Dirac Yukawa M_eff(s) (DIRAC_MB=1.5, p_UV=0.25 in reciprocal reduced-distance units)."
)

CANONICAL_CANDIDATE_ORDER: tuple[str, ...] = (
    "V2B_ZeroEps_AsymLocked",
    "V2B_Arch2Match_ZeroLam5_ZeroC4",
    "V1_OppositeSides_C4JordanBal",
    "V1_OppositeSides_C4EinBal",
    "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4",
    "Kill_V2A_OppositeTilt_ZeroFlux",
    "Kill_SymZ2_ZeroEps_Unbounded",
    "Kill_Overcrit_Asym_Delocalized",
    "Kill_Ghost_NegativeF_Gravity",
    "Kill_Unwarped_Flat5D_NoRS2",
)

CANONICAL_ASYM_RATIOS: tuple[float, ...] = (0.80, 0.65, 0.50, 0.35)
CANONICAL_SCALE_RATIOS: tuple[float, ...] = (10.0, 14.0, 17.0, 20.0)
CANONICAL_SYM_EPS_SEQ: tuple[float, ...] = (2.5e-3, 5e-4, 1e-4, 2e-5)

MAX_WORKERS_CAP = 8
MAX_ABS_NUMERIC = 1e100
_PYVER_RE = re.compile(r"^\d+\.\d+\.\d+$")
_HEX_CHARS = frozenset("0123456789abcdef")


# ==============================================================================
# SAFE PRIMITIVE UTILITIES (ZERO ASSERTS, ZERO UNIT-FLOOR TOLERANCES, STRICT TYPES)
# ==============================================================================
def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _is_hex64(v: Any) -> bool:
    return isinstance(v, str) and len(v) == 64 and all(ch in _HEX_CHARS for ch in v)


def _is_python_version_str(v: Any) -> bool:
    return isinstance(v, str) and bool(_PYVER_RE.fullmatch(v)) and ("\n" not in v) and ("\r" not in v)


def _is_strict_error_warnoptions(wopts: Any) -> bool:
    return isinstance(wopts, list) and wopts == ["error"]


def _is_real_number(v: Any) -> bool:
    if isinstance(v, bool):
        return False
    if not isinstance(v, (int, float)):
        return False
    try:
        fv = float(v)
    except (OverflowError, ValueError, TypeError):
        return False
    return math.isfinite(fv) and abs(fv) <= MAX_ABS_NUMERIC


def _is_exact_bool(v: Any) -> bool:
    return isinstance(v, bool)


def _is_exact_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _strict_eq(a: Any, b: Any) -> bool:
    """Type-strict deep equality (rejects bool/int confusion such as 1 == True)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if a.keys() != b.keys():
            return False
        return all(_strict_eq(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(_strict_eq(x, y) for x, y in zip(a, b))
    return a == b


def _check_depth_and_types(obj: Any, max_depth: int = 32, _depth: int = 0) -> bool:
    if _depth > max_depth:
        return False
    if obj is None or isinstance(obj, (bool, str)):
        return True
    if isinstance(obj, int):
        return abs(obj) <= (1 << 100)
    if isinstance(obj, float):
        return math.isfinite(obj) and abs(obj) <= MAX_ABS_NUMERIC
    if isinstance(obj, list):
        return all(_check_depth_and_types(x, max_depth, _depth + 1) for x in obj)
    if isinstance(obj, dict):
        return all(
            isinstance(k, str) and _check_depth_and_types(val, max_depth, _depth + 1)
            for k, val in obj.items()
        )
    return False


def _canonical_json_bytes(obj: Any) -> bytes:
    if not _check_depth_and_types(obj):
        raise ValueError("Invalid type, non-finite/oversized number, or excessive nesting depth")
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _floats_match(a: Any, b: Any, rtol: float = 1e-8, atol: float = 0.0) -> bool:
    if not (_is_real_number(a) and _is_real_number(b)):
        return False
    fa = float(a)
    fb = float(b)
    if atol > 0.0 and abs(fa) <= atol and abs(fb) <= atol:
        return True
    if fa == 0.0 and fb == 0.0:
        return True
    if (fa > 0.0) != (fb > 0.0):
        return False
    denom = max(abs(fa), abs(fb))
    if denom == 0.0:
        return True
    return abs(fa - fb) <= rtol * denom + atol


def _safe_fmt(v: Any, fmt: str = ".4e") -> str:
    if not _is_real_number(v):
        return "N/A"
    try:
        return format(float(v), fmt)
    except (ValueError, OverflowError, TypeError):
        return "N/A"


# ==============================================================================
# STAGE-A PROPER-TIME INTEGRALS AND CW POTENTIAL HELPERS
# ==============================================================================
def _J32(x: np.ndarray | float) -> np.ndarray | float:
    sx = np.sqrt(np.maximum(x, 0.0))
    return SQRT_PI * np.exp(-2.0 * sx)


def _J52(x: np.ndarray | float) -> np.ndarray | float:
    sx = np.sqrt(np.maximum(x, 0.0))
    return SQRT_PI * np.exp(-2.0 * sx) * (0.5 + sx)


def _J72(x: np.ndarray | float) -> np.ndarray | float:
    sx = np.sqrt(np.maximum(x, 0.0))
    return SQRT_PI * np.exp(-2.0 * sx) * (0.75 + 1.5 * sx + x)


def _dJ32_dx(x: np.ndarray | float) -> np.ndarray | float:
    sx = np.sqrt(np.maximum(x, 1e-30))
    return -SQRT_PI * np.exp(-2.0 * sx) / sx


def _Jm12(x: np.ndarray | float) -> np.ndarray | float:
    sx = np.sqrt(np.maximum(x, 1e-30))
    return SQRT_PI * np.exp(-2.0 * sx) * (1.0 + 2.0 * sx) / (2.0 * (sx ** 3))


def _v1_cw(u: np.ndarray | float) -> np.ndarray | float:
    return -2.0 * (_J72(X0 + (YB_CW ** 2) * u) - _J72(X0)) + 2.0 * (_J72(X0 + (YF_CW ** 2) * u) - _J72(X0))


def _dv1_cw(u: np.ndarray | float) -> np.ndarray | float:
    return 2.0 * (YB_CW ** 2) * _J52(X0 + (YB_CW ** 2) * u) - 2.0 * (YF_CW ** 2) * _J52(X0 + (YF_CW ** 2) * u)


C4_CW = float((_v1_cw(XB) - XB * _dv1_cw(XB)) / (XB ** 2))
C2_CW = float((XB * _dv1_cw(XB) - 2.0 * _v1_cw(XB)) / XB)
J52_0 = float(_J52(X0))
J72_0 = float(_J72(X0))
M50_STAGE_A_BULK_ONLY = float(W_BULK_GRAV * LOOP_PREF * J52_0)
# Consistent three-sector total M_{5,0}^3 for V2B (W_BULK_GRAV + N_CW + N_SP = 280,002)
M50_V2B_TOTAL = float((W_BULK_GRAV + N_CW + N_SP) * LOOP_PREF * J52_0)
# Two-sector total M_{5,0}^3 for V1 (W_BULK_GRAV + N_CW = 280,001)
M50_V1_TOTAL = float((W_BULK_GRAV + N_CW) * LOOP_PREF * J52_0)

# Authoritative canonical contender specifications (shared by runner and action-bound validator)
CANONICAL_CONTENDER_SPECS: dict[str, dict[str, Any]] = {
    "V2B_ZeroEps_AsymLocked": {
        "kind": "v2b",
        "eta_b": 0.08,
        "asym_ratio": 0.80,
        "M50_cubed": M50_V2B_TOTAL,
        "eps_core_red": 0.0,
        "L1": 36.0,
        "L2": 44.0,
        "n_coarse": 181,
        "n_fine": 361,
        "sl_core_hw": 9.0,
        "sl_ext_hw": 13.0,
        "continuation_eps": (2.5e-3, 5e-4, 1e-4, 2e-5),
    },
    "V2B_Arch2Match_ZeroLam5_ZeroC4": {
        "kind": "v2b",
        "eta_b": 0.10,
        "asym_ratio": 0.50,
        "M50_cubed": M50_V2B_TOTAL,
        "eps_core_red": 2.5e-3,
        "L1": 24.0,
        "L2": 30.0,
        "n_coarse": 161,
        "n_fine": 321,
        "sl_core_hw": 5.5,
        "sl_ext_hw": 8.0,
        "continuation_eps": (),
    },
    "V1_OppositeSides_C4JordanBal": {
        "kind": "v1",
        "eta_asym": 0.45,
        "M50_cubed": M50_V1_TOTAL,
        "eps_core_red": 2.5e-3,
        "einstein_bal": False,
        "L1": 30.0,
        "L2": 36.0,
        "n_coarse": 161,
        "n_fine": 321,
        "sl_core_hw": 7.5,
        "sl_ext_hw": 10.5,
        "continuation_eps": (),
    },
    "V1_OppositeSides_C4EinBal": {
        "kind": "v1",
        "eta_asym": 0.45,
        "M50_cubed": M50_V1_TOTAL,
        "eps_core_red": 2.5e-3,
        "einstein_bal": True,
        "L1": 30.0,
        "L2": 36.0,
        "n_coarse": 161,
        "n_fine": 321,
        "sl_core_hw": 7.5,
        "sl_ext_hw": 10.5,
        "continuation_eps": (),
    },
    "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4": {
        "kind": "v2b",
        "eta_b": 0.0,
        "asym_ratio": 0.0,
        "M50_cubed": M50_V2B_TOTAL,
        "eps_core_red": 2.5e-3,
        "L1": 24.0,
        "L2": 30.0,
        "n_coarse": 161,
        "n_fine": 321,
        "sl_core_hw": 3.2,
        "sl_ext_hw": 5.5,
        "continuation_eps": (),
    },
}


# ==============================================================================
# UPSTREAM PIN VERIFICATION
# ==============================================================================
def verify_upstream_pins() -> dict[str, Any]:
    out: dict[str, Any] = {
        "all_verified": False,
        "stage_c": {},
        "probe48": {},
        "probe53": {},
    }
    try:
        sc_fsha = _sha256_file(STAGE_C_JSON)
        sc_data = json.loads(STAGE_C_JSON.read_text(encoding="utf-8"))
        sc_psha = str(sc_data.get("payload_sha256", ""))
        sc_slab = sc_data["suite_b_metrics"]["slab"]
        sc_sa = sc_data["suite_b_metrics"]["stageASlab"]
        sc_ok = (
            sc_fsha == STAGE_C_FILE_SHA256
            and sc_psha == STAGE_C_PAYLOAD_SHA256
            and _floats_match(sc_slab["hTarget"], STAGE_C_ARCH2_H, rtol=1e-12)
            and _floats_match(sc_slab["kAds"], STAGE_C_ARCH2_KADS, rtol=1e-10)
            and _floats_match(sc_sa["m5PhysCubed"], M50_STAGE_A_BULK_ONLY, rtol=1e-10)
            and _floats_match(sc_sa["hGradEPhys"], STAGE_C_STAGEA_HGRADE, rtol=1e-10)
            and _floats_match(sc_sa["kAdsPhys"], STAGE_C_STAGEA_KADS, rtol=1e-10)
        )
        out["stage_c"] = {
            "file_sha256": sc_fsha,
            "payload_sha256": sc_psha,
            "arch2_H": float(sc_slab["hTarget"]),
            "arch2_kAds": float(sc_slab["kAds"]),
            "arch2_lAdS_over_H": float((1.0 / float(sc_slab["kAds"])) / float(sc_slab["hTarget"])),
            "stageA_m5PhysCubed": float(sc_sa["m5PhysCubed"]),
            "stageA_hGradEPhys": float(sc_sa["hGradEPhys"]),
            "stageA_kAdsPhys": float(sc_sa["kAdsPhys"]),
            "stageA_lAdS_over_H": float((1.0 / float(sc_sa["kAdsPhys"])) / float(sc_sa["hGradEPhys"])),
            "verified": bool(sc_ok),
        }

        p48_fsha = _sha256_file(PROBE48_JSON)
        p48_data = json.loads(PROBE48_JSON.read_text(encoding="utf-8"))
        p48_psha = str(p48_data.get("payload_sha256", ""))
        p48_b = p48_data["modules"]["P48B"]
        p48_ok = (
            p48_fsha == PROBE48_FILE_SHA256
            and p48_psha == PROBE48_PAYLOAD_SHA256
            and _floats_match(p48_b["bulk_1loop"]["M53_ratio_minus_over_plus"], PROBE48_M53_RATIO, rtol=1e-10)
            and _floats_match(p48_b["bulk_1loop"]["k_plus_over_k_minus_JordanBal"], PROBE48_K_RATIO_JOR, rtol=1e-10)
            and _floats_match(
                p48_b["asym_jordan_bal_L8_n201"]["modes"]["photon_weighted_rms_mass_split"],
                PROBE48_THIN_KINK_RMS,
                rtol=1e-10,
            )
        )
        out["probe48"] = {
            "file_sha256": p48_fsha,
            "payload_sha256": p48_psha,
            "M53_ratio_minus_over_plus": float(p48_b["bulk_1loop"]["M53_ratio_minus_over_plus"]),
            "k_plus_over_k_minus_JordanBal": float(p48_b["bulk_1loop"]["k_plus_over_k_minus_JordanBal"]),
            "thin_kink_photon_rms_mass_split": float(p48_b["asym_jordan_bal_L8_n201"]["modes"]["photon_weighted_rms_mass_split"]),
            "verified": bool(p48_ok),
        }

        p53_fsha = _sha256_file(PROBE53_JSON)
        p53_data = json.loads(PROBE53_JSON.read_text(encoding="utf-8"))
        p53_psha = str(p53_data.get("payload_sha256", ""))
        p53_ok = (p53_fsha == PROBE53_FILE_SHA256 and p53_psha == PROBE53_PAYLOAD_SHA256)
        out["probe53"] = {
            "file_sha256": p53_fsha,
            "payload_sha256": p53_psha,
            "verified": bool(p53_ok),
        }
        out["all_verified"] = bool(sc_ok and p48_ok and p53_ok)
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"
        out["all_verified"] = False
    return out


# ==============================================================================
# P54A: 6 EXACT FIRST-PRINCIPLES SYMPY PROOFS (ZERO SHORTCUTS)
# ==============================================================================
def run_p54a_sympy_proofs() -> dict[str, Any]:
    t0 = time.perf_counter()

    # T1: Single-operator smooth proper-time integrals J_{3/2}, J_{5/2}, J_{7/2},
    #     exact derivatives, odd-sign V_1L theorem, and exact 2:1 spin-0 vs spin-1/2 gravity weight.
    s_t, x_s, xL_s, xH_s = sp.symbols("s_t x_s xL_s xH_s", positive=True)
    u_i = sp.Symbol("u_i", positive=True)
    j32_raw = sp.simplify(sp.integrate(2 * sp.exp(-(u_i ** 2) - x_s / (u_i ** 2)), (u_i, 0, sp.oo)))
    j52_raw = sp.simplify(sp.integrate(2 * (u_i ** 2) * sp.exp(-(u_i ** 2) - x_s / (u_i ** 2)), (u_i, 0, sp.oo)))
    j72_raw = sp.simplify(sp.integrate(2 * (u_i ** 4) * sp.exp(-(u_i ** 2) - x_s / (u_i ** 2)), (u_i, 0, sp.oo)))
    j32_closed = sp.sqrt(sp.pi) * sp.exp(-2 * sp.sqrt(x_s))
    j52_closed = sp.sqrt(sp.pi) * sp.exp(-2 * sp.sqrt(x_s)) * (sp.Rational(1, 2) + sp.sqrt(x_s))
    j72_closed = sp.sqrt(sp.pi) * sp.exp(-2 * sp.sqrt(x_s)) * (sp.Rational(3, 4) + sp.Rational(3, 2) * sp.sqrt(x_s) + x_s)

    t1_int_ok = (
        sp.simplify(j32_raw.rewrite(sp.exp) - j32_closed) == 0
        and sp.simplify(j52_raw.rewrite(sp.exp) - j52_closed) == 0
        and sp.simplify(j72_raw.rewrite(sp.exp) - j72_closed) == 0
    )
    t1_diff_ok = (
        sp.simplify(sp.diff(j72_closed, x_s) + j52_closed) == 0
        and sp.simplify(sp.diff(j52_closed, x_s) + j32_closed) == 0
    )
    I5_f = sp.Function("I5_f")
    m5_minus = sp.Rational(2, 3) * I5_f(xL_s) + sp.Rational(1, 3) * I5_f(xH_s)
    m5_plus = sp.Rational(2, 3) * I5_f(xH_s) + sp.Rational(1, 3) * I5_f(xL_s)
    t1_ratio_2to1 = sp.simplify(m5_minus.subs(I5_f(xH_s), 0) / m5_plus.subs(I5_f(xH_s), 0)) == 2
    t1_diff_grav = sp.simplify((m5_minus - m5_plus) - sp.Rational(1, 3) * (I5_f(xL_s) - I5_f(xH_s))) == 0
    v1l_core_zero = sp.simplify(-j72_closed + j72_closed) == 0
    a_p, d_p = sp.symbols("a_p d_p", positive=True)
    dj72_diff = sp.simplify(
        (j72_closed.subs(x_s, a_p ** 2) - j72_closed.subs(x_s, (a_p + d_p) ** 2))
        - sp.integrate(j52_closed.subs(x_s, u_i ** 2) * 2 * u_i, (u_i, a_p, a_p + d_p))
    )
    t1_ok = bool(t1_int_ok and t1_diff_ok and t1_ratio_2to1 and t1_diff_grav and v1l_core_zero and dj72_diff == 0)

    # T2: Raw 125-Christoffel 5D Jordan-to-Einstein Weyl transformation and exact on-shell Hamiltonian conservation.
    tC, xC, yC, zC, wC = sp.symbols("tC xC yC zC wC", real=True)
    coords5 = [tC, xC, yC, zC, wC]
    A_w = sp.Function("A_w")(wC)
    N_w = sp.Function("N_w")(wC)
    sig_w = sp.Function("sig_w")(wC)
    F_s = sp.Function("F_s")
    VJ_s = sp.Function("VJ_s")
    M50 = sp.Symbol("M50", positive=True)

    F_w = F_s(sig_w)
    gE = sp.diag(-sp.exp(2 * A_w), sp.exp(2 * A_w), sp.exp(2 * A_w), sp.exp(2 * A_w), N_w ** 2)
    gJ = sp.simplify(F_w ** (-sp.Rational(2, 3)) * gE)
    gJ_inv = sp.simplify(gJ.inv())
    sqrt_neg_gJ = sp.simplify(F_w ** (-sp.Rational(5, 3)) * N_w * sp.exp(4 * A_w))

    gam5 = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for m_i in range(5):
        for p_i in range(5):
            for q_i in range(5):
                s_val = sp.Integer(0)
                for r_i in range(5):
                    if gJ_inv[m_i, r_i] != 0:
                        term = (
                            sp.diff(gJ[r_i, p_i], coords5[q_i])
                            + sp.diff(gJ[r_i, q_i], coords5[p_i])
                            - sp.diff(gJ[p_i, q_i], coords5[r_i])
                        )
                        if term != 0:
                            s_val += sp.Rational(1, 2) * gJ_inv[m_i, r_i] * term
                gam5[m_i][p_i][q_i] = sp.simplify(s_val)

    ricci_diag = []
    for p_i in range(5):
        r_pp = sp.Integer(0)
        for m_i in range(5):
            r_pp += sp.diff(gam5[m_i][p_i][p_i], coords5[m_i]) - sp.diff(gam5[m_i][p_i][m_i], coords5[p_i])
            for r_i in range(5):
                r_pp += gam5[m_i][m_i][r_i] * gam5[r_i][p_i][p_i] - gam5[m_i][p_i][r_i] * gam5[r_i][p_i][m_i]
        ricci_diag.append(sp.simplify(r_pp))
    R_J = sp.simplify(sum(gJ_inv[p_i, p_i] * ricci_diag[p_i] for p_i in range(5)))

    L_J = sp.simplify(
        sqrt_neg_gJ * (sp.Rational(1, 2) * M50 * F_w * R_J - sp.Rational(1, 2) * gJ_inv[4, 4] * (sp.diff(sig_w, wC) ** 2) - VJ_s(sig_w))
    )
    Fp_w = sp.diff(F_s(sig_w), sig_w)
    bdy_J = M50 * (sp.exp(4 * A_w) / N_w) * (4 * sp.diff(A_w, wC) - sp.Rational(4, 3) * (Fp_w / F_w) * sp.diff(sig_w, wC))
    K_E_expr = 1 / F_w + sp.Rational(4, 3) * M50 * ((Fp_w / F_w) ** 2)
    U_E_expr = (F_w ** (-sp.Rational(5, 3))) * VJ_s(sig_w)
    L_E = sp.exp(4 * A_w) * (
        6 * M50 * (sp.diff(A_w, wC) ** 2) / N_w
        - sp.Rational(1, 2) * K_E_expr * (sp.diff(sig_w, wC) ** 2) / N_w
        - N_w * U_E_expr
    )
    weyl_diff = sp.simplify(L_J + sp.diff(bdy_J, wC) - L_E)

    K_fn = sp.Function("K_fn")
    U_fn = sp.Function("U_fn")
    sp_1 = sp.diff(sig_w, wC)
    sp_2 = sp.diff(sig_w, wC, 2)
    Ap_1 = sp.diff(A_w, wC)
    Ap_2 = sp.diff(A_w, wC, 2)
    H_E = 6 * M50 * (Ap_1 ** 2) - sp.Rational(1, 2) * K_fn(sig_w) * (sp_1 ** 2) + U_fn(sig_w)
    eom_subs = {
        Ap_2: -K_fn(sig_w) * (sp_1 ** 2) / (3 * M50),
        sp_2: (sp.diff(U_fn(sig_w), sig_w) - sp.Rational(1, 2) * sp.diff(K_fn(sig_w), sig_w) * (sp_1 ** 2) - 4 * Ap_1 * K_fn(sig_w) * sp_1) / K_fn(sig_w),
    }
    dH_onshell = sp.simplify(sp.diff(H_E, wC).subs(eom_subs))
    t2_ok = bool(weyl_diff == 0 and dH_onshell == 0)

    # T3: Asymmetric 5D Localization Sum/Difference Rules, Exact Asymmetric Thin-Wall Flatness Derivative
    #     d(H_4^2)/d(ln delta) = -k_- k_+, V2A Sign-Wall Obstruction, and V1 C4 Balance Laws.
    km_s, kp_s, Sig_s, Um_abs, Up_abs = sp.symbols("km_s kp_s Sig_s Um_abs Up_abs", positive=True)
    sol_k = sp.solve(
        [
            sp.Eq(km_s + kp_s, Sig_s / (3 * M50)),
            sp.Eq(km_s ** 2 - kp_s ** 2, (Um_abs - Up_abs) / (6 * M50)),
        ],
        [km_s, kp_s],
        dict=True,
    )[0]
    km_target = Sig_s / (6 * M50) + (Um_abs - Up_abs) / (4 * Sig_s)
    kp_target = Sig_s / (6 * M50) - (Um_abs - Up_abs) / (4 * Sig_s)
    sum_rule_ok = (
        sp.simplify(sol_k[km_s] - km_target) == 0
        and sp.simplify(sol_k[kp_s] - kp_target) == 0
        and sp.simplify(
            sp.expand((sp.sqrt(Um_abs) + sp.sqrt(Up_abs)) ** 2).subs({Um_abs: 6 * M50 * (km_s ** 2), Up_abs: 6 * M50 * (kp_s ** 2)})
            - 6 * M50 * ((km_s + kp_s) ** 2)
        ) == 0
    )
    crit_diff_ok = sp.simplify(kp_target.subs(Um_abs - Up_abs, 2 * (Sig_s ** 2) / (3 * M50))) == 0
    # Asymmetric thin-wall Israel junction condition for dS_4 brane Hubble H_4^2 under common scaling
    # U_pm -> (1 + eps_d) U_pm (k_pm^2 -> (1 + eps_d) k_pm^2) at fixed tension Sigma = 3 M50 (km + kp):
    #   sqrt(H_4^2 + (1+eps_d) km^2) + sqrt(H_4^2 + (1+eps_d) kp^2) = km + kp.
    eps_d = sp.Symbol("eps_d", real=True)
    H4sq_fn = sp.Function("H4sq_fn")(eps_d)
    junc_eq = sp.sqrt(H4sq_fn + (1 + eps_d) * (km_s ** 2)) + sp.sqrt(H4sq_fn + (1 + eps_d) * (kp_s ** 2)) - (km_s + kp_s)
    djunc = sp.diff(junc_eq, eps_d).subs(eps_d, 0).subs(H4sq_fn.subs(eps_d, 0), 0)
    dH4sq_sol = sp.simplify(sp.solve(sp.Eq(djunc, 0), sp.diff(H4sq_fn, eps_d).subs(eps_d, 0))[0])
    asym_flat_deriv_ok = sp.simplify(dH4sq_sol + km_s * kp_s) == 0

    U_pos = sp.Symbol("U_pos", positive=True)
    ap2_real = sp.Symbol("ap2_real", real=True)
    ap2_v2a = sp.solve(sp.Eq(6 * M50 * ap2_real + U_pos, 0), ap2_real)[0]
    v2a_no_pos_sol = len(sp.solve(sp.Eq(6 * M50 * x_s + U_pos, 0), x_s)) == 0
    v2a_neg_ok = bool(sp.simplify(ap2_v2a + U_pos / (6 * M50)) == 0 and v2a_no_pos_sol)

    Fm_s, Fp_s, LamJ_s, dV_s, qL2_s, qR2_s = sp.symbols("Fm_s Fp_s LamJ_s dV_s qL2_s qR2_s", positive=True)
    qL2_jor = sp.solve(sp.Eq(-LamJ_s, -LamJ_s - dV_s + sp.Rational(1, 2) * (qL2_s - qR2_s)), qL2_s)[0]
    qL2_ein = sp.solve(
        sp.Eq((Fp_s ** (-sp.Rational(5, 3))) * (-LamJ_s), (Fm_s ** (-sp.Rational(5, 3))) * (-LamJ_s - dV_s + sp.Rational(1, 2) * (qL2_s - qR2_s))),
        qL2_s,
    )[0]
    k_jor_rat = sp.simplify(sp.sqrt((Fp_s ** (-sp.Rational(5, 3))) * LamJ_s / (6 * M50)) / sp.sqrt((Fm_s ** (-sp.Rational(5, 3))) * LamJ_s / (6 * M50)))
    v1_c4_ok = (
        sp.simplify(qL2_jor - (qR2_s + 2 * dV_s)) == 0
        and sp.simplify(k_jor_rat - ((Fm_s / Fp_s) ** sp.Rational(5, 6))) == 0
        and sp.simplify(qL2_ein - (qR2_s + 2 * dV_s + 2 * LamJ_s * (1 - (Fm_s / Fp_s) ** sp.Rational(5, 3)))) == 0
    )
    t3_ok = bool(sum_rule_ok and crit_diff_ok and asym_flat_deriv_ok and v2a_neg_ok and v1_c4_ok)

    # T4: Local Core-Crossing Obstruction (Symmetric Z2) & Exact Constant-Friction Linearized Trajectory.
    #     Proves the local core-crossing relation s'(0)^2 = (12 M_5^3 / K_0) A'(0)^2 and the exact
    #     constant-friction linearized solution; differentiates the supplied leading asymptotic width
    #     expression H_asym (global branch behavior and stress-weighted width scaling are inferred
    #     numerically from the 4-point continuation in P54B rather than proven globally here).
    K0_s, m0_s, Ap0_s, sp0_s, w_lin = sp.symbols("K0_s m0_s Ap0_s sp0_s w_lin", positive=True)
    sp0_sq = sp.solve(sp.Eq(6 * M50 * (Ap0_s ** 2) - sp.Rational(1, 2) * K0_s * (sp0_s ** 2), 0), sp0_s ** 2)[0]
    sp0_asym_ok = sp.simplify(sp0_sq - 12 * M50 * (Ap0_s ** 2) / K0_s) == 0
    sp0_sym_zero_ok = sp.simplify(sp0_sq.subs(Ap0_s, 0)) == 0
    # Exact constant-friction linearized core ODE: s'' + 4 Ap0 s' - m0^2 s = 0, s(0) = 0, s'(0) = sp0_s.
    om_s = sp.sqrt(m0_s ** 2 + 4 * (Ap0_s ** 2))
    sig_exact_fric = (sp0_s / om_s) * sp.exp(-2 * Ap0_s * w_lin) * sp.sinh(om_s * w_lin)
    fric_ode_ok = (
        sp.simplify(sp.diff(sig_exact_fric, w_lin, 2) + 4 * Ap0_s * sp.diff(sig_exact_fric, w_lin) - (m0_s ** 2) * sig_exact_fric) == 0
        and sp.simplify(sig_exact_fric.subs(w_lin, 0)) == 0
        and sp.simplify(sp.diff(sig_exact_fric, w_lin).subs(w_lin, 0) - sp0_s) == 0
    )
    s_star = sp.Symbol("s_star", positive=True)
    H_asym = (2 / m0_s) * sp.log(2 * m0_s * s_star / sp.sqrt(12 * M50 * (Ap0_s ** 2) / K0_s))
    dH_dAp0 = sp.simplify(sp.diff(H_asym, Ap0_s))
    t4_ok = bool(sp0_asym_ok and sp0_sym_zero_ok and fric_ode_ok and sp.simplify(dH_dAp0 + 2 / (m0_s * Ap0_s)) == 0)

    # T5: Exact Non-Canonical Jordan->Einstein Fixed-Lambda_5 Scalar SL Pure-Gauge Zero Mode L_v[A'] == 0.
    r2_w = K_fn(sig_w) * (sp_1 ** 2)
    P_sl = sp.exp(-2 * A_w) / r2_w
    flux_sl = sp.simplify((P_sl * Ap_2).subs(Ap_2, -r2_w / (3 * M50)))
    Lv_Ap = sp.simplify(-sp.diff(flux_sl, wC) + (2 / (3 * M50)) * sp.exp(-2 * A_w) * Ap_1)
    t5_ok = bool(Lv_Ap == 0)

    # T6: Bulk-Vacuum-Aligned Normalizable Z_4(s), Covariant Maxwell/TT/Dirac + Exact Quartic Weight
    #     Z_4 * F * e^{-4A}, Unequal-Mass O(F^4) Birefringence, and Asymmetric RS2 Bessel Identity R'(z).
    Z4_w = sp.Function("Z4_w")(wC)
    chi_w = sp.Function("chi_w")(wC)
    C0_s, h0_s = sp.symbols("C0_s h0_s", positive=True)
    sm_s, sp_s, s_sym = sp.symbols("sm_s sp_s s_sym", real=True)
    # Bulk-vacuum-aligned unclipped Z4(s) = ((s + sm_s)*(sp_s - s) / (sm_s * sp_s))^2 (with s_min = -sm_s < 0, s_pls = sp_s > 0)
    z4_poly = (((s_sym + sm_s) * (sp_s - s_sym)) / (sm_s * sp_s)) ** 2
    z4_aligned_ok = (
        sp.simplify(z4_poly.subs(s_sym, 0) - 1) == 0
        and sp.simplify(z4_poly.subs(s_sym, -sm_s)) == 0
        and sp.simplify(sp.diff(z4_poly, s_sym).subs(s_sym, -sm_s)) == 0
        and sp.simplify(z4_poly.subs(s_sym, sp_s)) == 0
        and sp.simplify(sp.diff(z4_poly, s_sym).subs(s_sym, sp_s)) == 0
        and sp.simplify(z4_poly.subs(sm_s, sp_s) - ((1 - (s_sym / sp_s) ** 2) ** 2)) == 0
    )
    W_gam_sym = sp.simplify((F_w ** (-sp.Rational(5, 3))) * (F_w ** sp.Rational(4, 3)) * Z4_w)
    # Exact 4D tangential quartic projection weight: sqrt(-g_J) * Z4 * (g_J^{mu nu})^4 = (F^{-5/3} e^{4A}) * Z4 * (F^{8/3} e^{-8A}) = Z4 * F * e^{-4A}
    W_quart_sym = sp.simplify((F_w ** (-sp.Rational(5, 3))) * sp.exp(4 * A_w) * Z4_w * ((F_w ** sp.Rational(2, 3)) * sp.exp(-2 * A_w)) ** 4)
    P_gam_sym = sp.simplify(sp.exp(4 * A_w) * sp.exp(-2 * A_w) * W_gam_sym)
    ph_zm_ok = sp.diff(P_gam_sym * sp.diff(C0_s, wC), wC) == 0
    tt_zm_ok = sp.diff(sp.exp(4 * A_w) * sp.diff(h0_s, wC), wC) == 0
    dirac_lhs = sp.simplify(
        sp.exp(sp.Rational(5, 2) * A_w)
        * (sp.diff(sp.exp(-sp.Rational(3, 2) * A_w) * chi_w, wC) + 2 * Ap_1 * sp.exp(-sp.Rational(3, 2) * A_w) * chi_w)
    )
    dirac_mid = sp.simplify(sp.exp(sp.Rational(1, 2) * A_w) * sp.diff(sp.exp(sp.Rational(1, 2) * A_w) * chi_w, wC))
    dirac_rhs = sp.simplify(sp.exp(A_w) * (sp.diff(chi_w, wC) + sp.Rational(1, 2) * Ap_1 * chi_w))
    dirac_ok = sp.simplify(dirac_lhs - dirac_mid) == 0 and sp.simplify(dirac_mid - dirac_rhs) == 0

    a_e, b_e, JB_s, JF_s, k1_s, k2_s = sp.symbols("a_e b_e JB_s JF_s k1_s k2_s", positive=True)
    sc4 = sp.expand(sp.series(-2 * (s_t * a_e / sp.sinh(s_t * a_e)) * (s_t * b_e / sp.sinh(s_t * b_e)), s_t, 0, 5).removeO().coeff(s_t, 4))
    di4 = sp.expand(sp.series(+2 * (s_t * a_e / sp.tanh(s_t * a_e)) * (s_t * b_e / sp.tanh(s_t * b_e)), s_t, 0, 5).removeO().coeff(s_t, 4))
    sol_sc = sp.solve(
        [
            sp.Poly(sp.expand(-sc4) - (k1_s * (((a_e ** 2 + b_e ** 2) / 2) ** 2) - k2_s * (a_e ** 2) * (b_e ** 2)), a_e, b_e).coeff_monomial(a_e ** 4),
            sp.Poly(sp.expand(-sc4) - (k1_s * (((a_e ** 2 + b_e ** 2) / 2) ** 2) - k2_s * (a_e ** 2) * (b_e ** 2)), a_e, b_e).coeff_monomial((a_e ** 2) * (b_e ** 2)),
        ],
        [k1_s, k2_s],
    )
    sol_di = sp.solve(
        [
            sp.Poly(sp.expand(-di4) - (k1_s * (((a_e ** 2 + b_e ** 2) / 2) ** 2) - k2_s * (a_e ** 2) * (b_e ** 2)), a_e, b_e).coeff_monomial(a_e ** 4),
            sp.Poly(sp.expand(-di4) - (k1_s * (((a_e ** 2 + b_e ** 2) / 2) ** 2) - k2_s * (a_e ** 2) * (b_e ** 2)), a_e, b_e).coeff_monomial((a_e ** 2) * (b_e ** 2)),
        ],
        [k1_s, k2_s],
    )
    cF_comb = sol_sc[k1_s] * JB_s + sol_di[k1_s] * JF_s
    cG_comb = sol_sc[k2_s] * JB_s + sol_di[k2_s] * JF_s
    jm12_deriv = sp.simplify(sp.diff(j32_closed, x_s, 2))
    jm12_closed = sp.sqrt(sp.pi) * sp.exp(-2 * sp.sqrt(x_s)) * (1 + 2 * sp.sqrt(x_s)) / (2 * (x_s ** sp.Rational(3, 2)))
    of4_ok = (
        sol_sc[k1_s] == sp.Rational(7, 45)
        and sol_sc[k2_s] == sp.Rational(1, 45)
        and sol_di[k1_s] == sp.Rational(8, 45)
        and sol_di[k2_s] == sp.Rational(14, 45)
        and sp.simplify((cG_comb / cF_comb) - (JB_s + 14 * JF_s) / (7 * JB_s + 8 * JF_s)) == 0
        and sp.simplify((cG_comb / cF_comb).subs(JB_s, JF_s) - 1) == 0
        and sp.simplify(jm12_deriv - jm12_closed) == 0
    )
    # Exact Bessel derivative for asymmetric RS2 kernel R(z) = K_1(z)/K_2(z): R'(z) = R(z)^2 + (3/z) R(z) - 1
    z_b = sp.Symbol("z_b", positive=True)
    R_bes = sp.besselk(1, z_b) / sp.besselk(2, z_b)
    rs2_bes_ok = sp.simplify(sp.diff(R_bes, z_b) - (R_bes ** 2 + (3 / z_b) * R_bes - 1)) == 0

    t6_ok = bool(
        z4_aligned_ok
        and W_gam_sym == Z4_w * (F_w ** (-sp.Rational(1, 3)))
        and W_quart_sym == Z4_w * F_w * sp.exp(-4 * A_w)
        and ph_zm_ok
        and tt_zm_ok
        and dirac_ok
        and of4_ok
        and rs2_bes_ok
    )

    proofs = {
        "T1_SharedRegulator_Jp_VacuumSign_And_2to1_GravityWeight": bool(t1_ok),
        "T2_Raw125Christoffel_5D_JordanToEinstein_And_HamConservation": bool(t2_ok),
        "T3_Asymmetric_5D_Localization_SumRule_FlatDeriv_V2A_And_V1_C4": bool(t3_ok),
        "T4_LocalCoreCrossing_Obstruction_And_FrictionAsymTrajectory": bool(t4_ok),
        "T5_NonCanonical_JordanToEinstein_FixedLam5_SL_PureGaugeZeroMode": bool(t5_ok),
        "T6_AlignedZ4_QuarticWeight_CovariantModes_OF4_And_AsymRS2Bessel": bool(t6_ok),
    }
    return {
        "proofs": proofs,
        "all_passed": all(proofs.values()),
        "n_passed": sum(1 for v in proofs.values() if v),
        "n_total": len(proofs),
        "exact_ratios": {
            "extreme_decoupled_M53_ratio": 2.0,
            "pure_scalar_cG_over_cF": float(1.0 / 7.0),
            "pure_dirac_cG_over_cF": float(7.0 / 4.0),
            "balanced_core_cG_over_cF": 1.0,
        },
        "runtime_s": float(time.perf_counter() - t0),
    }


# ==============================================================================
# P54B: COUPLED JORDAN-FRAME 5D BVP ENGINE AND DOWNSTREAM OBSERVABLES
# ==============================================================================
def _make_v2b_model(
    eta_b: float,
    asym_ratio: float,
    M50_cubed: float,
    eps_core_red: float,
    w_bulk_grav: float = W_BULK_GRAV,
) -> dict[str, Any]:
    """
    Consistent three-sector Version 2B model under shared regulator rho(s) = exp(-1/s):
      - Zero bare Lambda_5 (0.0), zero C4 flux (0.0).
      - Sector 1 (bulk sea, weight w_bulk_grav): degenerate x_B = x_F = X0*(1 + eta_b*s/SB)^2 (V_1L = 0).
      - Sector 2 (CW slab multiplet, weight N_CW = 1): x_B = X0 + 4 s^2, x_F = X0 + s^2.
      - Sector 3 (split multiplet, weight N_SP = 1): x_B = X0, x_F = X0 + delta_0 * (s/SB)^2 * (1 - asym*s/SB).
      ALL THREE sectors enter BOTH F(s; delta_0) AND V_J(s; delta_0) consistently.
    """
    w_tot = w_bulk_grav + N_CW + N_SP

    def F_derivs(s: np.ndarray, delta_0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        sh = s / SB
        # Sector 1: degenerate finer bulk sea
        xb_b = X0 * ((1.0 + eta_b * sh) ** 2)
        dxb_b = 2.0 * X0 * (eta_b / SB) * (1.0 + eta_b * sh)
        d2xb_b = 2.0 * X0 * ((eta_b / SB) ** 2)
        F_b = _J52(xb_b)
        dF_b = -_J32(xb_b) * dxb_b
        d2F_b = -_dJ32_dx(xb_b) * (dxb_b ** 2) - _J32(xb_b) * d2xb_b

        # Sector 2: CW slab multiplet
        xb_cw = X0 + (YB_CW ** 2) * (s ** 2)
        xf_cw = X0 + (YF_CW ** 2) * (s ** 2)
        dxb_cw = 2.0 * (YB_CW ** 2) * s
        dxf_cw = 2.0 * (YF_CW ** 2) * s
        d2xb_cw = 2.0 * (YB_CW ** 2)
        d2xf_cw = 2.0 * (YF_CW ** 2)
        F_cw = (2.0 / 3.0) * _J52(xb_cw) + (1.0 / 3.0) * _J52(xf_cw)
        dF_cw = (2.0 / 3.0) * (-_J32(xb_cw)) * dxb_cw + (1.0 / 3.0) * (-_J32(xf_cw)) * dxf_cw
        d2F_cw = (
            (2.0 / 3.0) * (-_dJ32_dx(xb_cw) * (dxb_cw ** 2) - _J32(xb_cw) * d2xb_cw)
            + (1.0 / 3.0) * (-_dJ32_dx(xf_cw) * (dxf_cw ** 2) - _J32(xf_cw) * d2xf_cw)
        )

        # Sector 3: spin-0-favored asymmetric bulk-splitting multiplet (consistently included in F).
        xf_sp = X0 + delta_0 * (sh ** 2) * (1.0 - asym_ratio * sh)
        dxf_sp = (delta_0 / SB) * (2.0 * sh - 3.0 * asym_ratio * (sh ** 2))
        d2xf_sp = (delta_0 / XB) * (2.0 - 6.0 * asym_ratio * sh)
        F_sp = (2.0 / 3.0) * J52_0 + (1.0 / 3.0) * _J52(xf_sp)
        dF_sp = (1.0 / 3.0) * (-_J32(xf_sp)) * dxf_sp
        d2F_sp = (1.0 / 3.0) * (-_dJ32_dx(xf_sp) * (dxf_sp ** 2) - _J32(xf_sp) * d2xf_sp)

        norm = w_tot * J52_0
        return (
            (w_bulk_grav * F_b + N_CW * F_cw + N_SP * F_sp) / norm,
            (w_bulk_grav * dF_b + N_CW * dF_cw + N_SP * dF_sp) / norm,
            (w_bulk_grav * d2F_b + N_CW * d2F_cw + N_SP * d2F_sp) / norm,
        )

    def K_derivs(s: np.ndarray, delta_0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        F, dF, d2F = F_derivs(s, delta_0)
        K = 1.0 / F + (4.0 / 3.0) * M50_cubed * ((dF / F) ** 2)
        dK = -dF / (F ** 2) + (8.0 / 3.0) * M50_cubed * (dF / F) * ((d2F * F - dF ** 2) / (F ** 2))
        return F, dF, K, dK

    def VJ_derivs(s: np.ndarray, delta_0: float) -> tuple[np.ndarray, np.ndarray]:
        u = s * s
        v_cw = _v1_cw(u) + C2_CW * u + C4_CW * (u * u)
        dv_cw = 2.0 * s * (_dv1_cw(u) + C2_CW + 2.0 * C4_CW * u)
        v_eps = eps_core_red * ((1.0 - u / XB) ** 2)
        dv_eps = eps_core_red * (-4.0 * s / XB) * (1.0 - u / XB)
        sh = s / SB
        xf_sp = X0 + delta_0 * (sh ** 2) * (1.0 - asym_ratio * sh)
        dxf_sp = (delta_0 / SB) * (2.0 * sh - 3.0 * asym_ratio * (sh ** 2))
        v_sp = 2.0 * (-_J72(X0) + _J72(xf_sp))
        dv_sp = 2.0 * (-_J52(xf_sp)) * dxf_sp
        return v_cw + v_eps + v_sp, dv_cw + dv_eps + dv_sp

    def split_masses(s: np.ndarray, delta_0: float) -> tuple[np.ndarray, np.ndarray]:
        sh = s / SB
        xB_v = np.full_like(s, X0, dtype=float)
        xF_v = X0 + delta_0 * (sh ** 2) * (1.0 - asym_ratio * sh)
        return xB_v, xF_v

    s_g = np.linspace(-SB, SB, 1001)
    F_g, _, K_g, _ = K_derivs(s_g, 0.0)
    V_g, _ = VJ_derivs(s_g, 0.0)
    U_g = np.maximum((F_g ** (-5.0 / 3.0)) * V_g, 0.0)
    sig_est = float(spi.trapezoid(np.sqrt(2.0 * K_g * U_g), s_g))
    Fm0, Fp0 = float(F_g[0]), float(F_g[-1])
    c_m = math.sqrt((Fm0 ** (-5.0 / 3.0)) * 2.0 * J52_0 * (1.0 + asym_ratio))
    c_p = math.sqrt((Fp0 ** (-5.0 / 3.0)) * 2.0 * J52_0 * (1.0 - asym_ratio))
    delta_init = ((sig_est * math.sqrt(2.0 / (3.0 * M50_cubed))) / (c_m + c_p)) ** 2
    L_auto = max(24.0, 12.0 * math.sqrt(float(np.mean(K_g))))
    K_at_0 = float(K_derivs(np.array([0.0]), 0.0)[2][0])
    def UE_derivs(s: np.ndarray, par: float) -> tuple[np.ndarray, np.ndarray]:
        F, dF, _ = F_derivs(s, par)
        VJ, dVJ = VJ_derivs(s, par)
        Fm53 = F ** (-5.0 / 3.0)
        return Fm53 * VJ, Fm53 * dVJ - (5.0 / 3.0) * (F ** (-8.0 / 3.0)) * dF * VJ

    return {
        "M50_cubed": float(M50_cubed),
        "F_derivs": F_derivs,
        "K_derivs": K_derivs,
        "VJ_derivs": VJ_derivs,
        "UE_derivs": UE_derivs,
        "split_masses": split_masses,
        "param_init": float(delta_init),
        "L_auto": float(L_auto),
        "Fm0": Fm0,
        "Fp0": Fp0,
        "K_at_0_exact": float(K_at_0),
        "bare_Lam5_red": 0.0,
        "c4_flux_jump_red": 0.0,
        "eps_core_red": float(eps_core_red),
    }


def _make_v1_model(
    eta_asym: float,
    M50_cubed: float,
    eps_core_red: float,
    einstein_bal: bool,
) -> dict[str, Any]:
    """
    Two-sector opposite-side Version 1 model with strictly positive C4 flux energy everywhere:
      - Opposite-side spin-0 (-w) vs. spin-1/2 (+w) bulk stiffness combined with CW slab wall.
      - Strictly positive reference background flux q_bg^2/2 = Delta_V_odd > 0 so that
        q_5(s)^2/2 = q_bg^2/2 + q_jump(s) > 0 strictly at BOTH solved bulk vacua s_min, s_pls
        and across the entire real line (closing R1 H3 negative nominal flux energy).
      - Explicitly preserves the pointwise profile-cancellation idealization and reports the
        ~5,000x flux-vs-Lambda_J fine-tuning penalty transparently.
    """
    w_tot = W_BULK_GRAV + N_CW
    xL = X0 * ((1.0 - eta_asym) ** 2)
    xH = X0 * ((1.0 + eta_asym) ** 2)
    V_odd_plus = float(2.0 * (-_J72(xH) + _J72(xL)))
    Delta_V_odd = 2.0 * V_odd_plus
    q_bg_sq_half = Delta_V_odd  # strictly positive background flux reference (> 0 everywhere)

    def F_derivs(s: np.ndarray, _par: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        xb_ = X0 * ((1.0 + eta_asym * s / SB) ** 2)
        xf_ = X0 * ((1.0 - eta_asym * s / SB) ** 2)
        dxb_ = 2.0 * X0 * (eta_asym / SB) * (1.0 + eta_asym * s / SB)
        dxf_ = -2.0 * X0 * (eta_asym / SB) * (1.0 - eta_asym * s / SB)
        d2xb_ = 2.0 * X0 * ((eta_asym / SB) ** 2)
        d2xf_ = 2.0 * X0 * ((eta_asym / SB) ** 2)
        F_b = (2.0 / 3.0) * _J52(xb_) + (1.0 / 3.0) * _J52(xf_)
        dF_b = (2.0 / 3.0) * (-_J32(xb_)) * dxb_ + (1.0 / 3.0) * (-_J32(xf_)) * dxf_
        d2F_b = (
            (2.0 / 3.0) * (-_dJ32_dx(xb_) * (dxb_ ** 2) - _J32(xb_) * d2xb_)
            + (1.0 / 3.0) * (-_dJ32_dx(xf_) * (dxf_ ** 2) - _J32(xf_) * d2xf_)
        )

        xb_cw = X0 + (YB_CW ** 2) * (s ** 2)
        xf_cw = X0 + (YF_CW ** 2) * (s ** 2)
        dxb_cw = 2.0 * (YB_CW ** 2) * s
        dxf_cw = 2.0 * (YF_CW ** 2) * s
        d2xb_cw = 2.0 * (YB_CW ** 2)
        d2xf_cw = 2.0 * (YF_CW ** 2)
        F_cw = (2.0 / 3.0) * _J52(xb_cw) + (1.0 / 3.0) * _J52(xf_cw)
        dF_cw = (2.0 / 3.0) * (-_J32(xb_cw)) * dxb_cw + (1.0 / 3.0) * (-_J32(xf_cw)) * dxf_cw
        d2F_cw = (
            (2.0 / 3.0) * (-_dJ32_dx(xb_cw) * (dxb_cw ** 2) - _J32(xb_cw) * d2xb_cw)
            + (1.0 / 3.0) * (-_dJ32_dx(xf_cw) * (dxf_cw ** 2) - _J32(xf_cw) * d2xf_cw)
        )
        norm = w_tot * J52_0
        return (
            (W_BULK_GRAV * F_b + N_CW * F_cw) / norm,
            (W_BULK_GRAV * dF_b + N_CW * dF_cw) / norm,
            (W_BULK_GRAV * d2F_b + N_CW * d2F_cw) / norm,
        )

    def K_derivs(s: np.ndarray, par: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        F, dF, d2F = F_derivs(s, par)
        K = 1.0 / F + (4.0 / 3.0) * M50_cubed * ((dF / F) ** 2)
        dK = -dF / (F ** 2) + (8.0 / 3.0) * M50_cubed * (dF / F) * ((d2F * F - dF ** 2) / (F ** 2))
        return F, dF, K, dK

    Fm0 = float(F_derivs(np.array([-SB]), 0.0)[0][0])
    Fp0 = float(F_derivs(np.array([+SB]), 0.0)[0][0])
    r_f53 = (Fm0 / Fp0) ** (5.0 / 3.0)

    def q5_sq_half_profile(s: np.ndarray, Lam_J: float) -> tuple[np.ndarray, np.ndarray]:
        xb_ = X0 * ((1.0 + eta_asym * s / SB) ** 2)
        xf_ = X0 * ((1.0 - eta_asym * s / SB) ** 2)
        dxb_ = 2.0 * X0 * (eta_asym / SB) * (1.0 + eta_asym * s / SB)
        dxf_ = -2.0 * X0 * (eta_asym / SB) * (1.0 - eta_asym * s / SB)
        v_odd = 2.0 * (-_J72(xb_) + _J72(xf_))
        dv_odd = 2.0 * (_J52(xb_) * dxb_ - _J52(xf_) * dxf_)
        phi_odd = (V_odd_plus - v_odd) / Delta_V_odd
        dphi_odd = -dv_odd / Delta_V_odd
        q_jump_half = Delta_V_odd if not einstein_bal else (Delta_V_odd + Lam_J * (1.0 - r_f53))
        q5_h = q_bg_sq_half + q_jump_half * phi_odd
        dq5_h = q_jump_half * dphi_odd
        return q5_h, dq5_h

    def VJ_derivs(s: np.ndarray, Lam_J: float) -> tuple[np.ndarray, np.ndarray]:
        u = s * s
        v_cw = _v1_cw(u) + C2_CW * u + C4_CW * (u * u)
        dv_cw = 2.0 * s * (_dv1_cw(u) + C2_CW + 2.0 * C4_CW * u)
        v_eps = eps_core_red * ((1.0 - u / XB) ** 2)
        dv_eps = eps_core_red * (-4.0 * s / XB) * (1.0 - u / XB)
        xb_ = X0 * ((1.0 + eta_asym * s / SB) ** 2)
        xf_ = X0 * ((1.0 - eta_asym * s / SB) ** 2)
        dxb_ = 2.0 * X0 * (eta_asym / SB) * (1.0 + eta_asym * s / SB)
        dxf_ = -2.0 * X0 * (eta_asym / SB) * (1.0 - eta_asym * s / SB)
        v_odd = 2.0 * (-_J72(xb_) + _J72(xf_))
        dv_odd = 2.0 * (_J52(xb_) * dxb_ - _J52(xf_) * dxf_)
        q5_h, dq5_h = q5_sq_half_profile(s, Lam_J)
        bare_offset = -(V_odd_plus + q_bg_sq_half + Lam_J)
        v_c4 = v_odd + q5_h + bare_offset
        dv_c4 = dv_odd + dq5_h
        return v_cw + v_eps + v_c4, dv_cw + dv_eps + dv_c4

    def split_masses(s: np.ndarray, _par: float) -> tuple[np.ndarray, np.ndarray]:
        sh = s / SB
        return X0 * ((1.0 + eta_asym * sh) ** 2), X0 * ((1.0 - eta_asym * sh) ** 2)

    s_g = np.linspace(-SB, SB, 1001)
    F_g, _, K_g, _ = K_derivs(s_g, 0.0)
    V_g, _ = VJ_derivs(s_g, 0.0)
    U_g = np.maximum((F_g ** (-5.0 / 3.0)) * V_g, 0.0)
    sig_est = float(spi.trapezoid(np.sqrt(2.0 * K_g * U_g), s_g))
    c_m = math.sqrt((Fm0 ** (-5.0 / 3.0)) if not einstein_bal else (Fp0 ** (-5.0 / 3.0)))
    c_p = math.sqrt(Fp0 ** (-5.0 / 3.0))
    Lam_init = ((sig_est * math.sqrt(2.0 / (3.0 * M50_cubed))) / (c_m + c_p)) ** 2
    L_auto = max(24.0, 12.0 * math.sqrt(float(np.mean(K_g))))
    K_at_0 = float(K_derivs(np.array([0.0]), 0.0)[2][0])
    def UE_derivs(s: np.ndarray, par: float) -> tuple[np.ndarray, np.ndarray]:
        F, dF, _ = F_derivs(s, par)
        VJ, dVJ = VJ_derivs(s, par)
        Fm53 = F ** (-5.0 / 3.0)
        return Fm53 * VJ, Fm53 * dVJ - (5.0 / 3.0) * (F ** (-8.0 / 3.0)) * dF * VJ

    return {
        "M50_cubed": float(M50_cubed),
        "F_derivs": F_derivs,
        "K_derivs": K_derivs,
        "VJ_derivs": VJ_derivs,
        "UE_derivs": UE_derivs,
        "q5_sq_half_profile": q5_sq_half_profile,
        "split_masses": split_masses,
        "param_init": float(Lam_init),
        "L_auto": float(L_auto),
        "Fm0": Fm0,
        "Fp0": Fp0,
        "K_at_0_exact": float(K_at_0),
        "V_odd_plus_red": V_odd_plus,
        "Delta_V_odd_red": Delta_V_odd,
        "q_bg_sq_half_red": float(q_bg_sq_half),
        "r_f53": float(r_f53),
        "einstein_bal": bool(einstein_bal),
        "eps_core_red": float(eps_core_red),
    }


def _solve_coupled_jordan_bvp(
    model: dict[str, Any],
    L_red: float,
    n_half: int,
    prev_sol: Any = None,
    h_seed_mult: float = 4.0,
) -> dict[str, Any]:
    """Solve the 8-component folded full-line coupled Jordan-frame 5D gravity-scalar BVP on [-L_red, L_red]."""
    M50 = model["M50_cubed"]
    F_derivs = model["F_derivs"]
    K_derivs = model["K_derivs"]
    VJ_derivs = model["VJ_derivs"]
    param_init = model["param_init"]

    def UE_derivs(s: np.ndarray, par: float) -> tuple[np.ndarray, np.ndarray]:
        F, dF, _ = F_derivs(s, par)
        VJ, dVJ = VJ_derivs(s, par)
        UE = (F ** (-5.0 / 3.0)) * VJ
        dUE = (F ** (-5.0 / 3.0)) * dVJ - (5.0 / 3.0) * (F ** (-8.0 / 3.0)) * dF * VJ
        return UE, dUE

    def find_minima(par: float) -> tuple[float, float]:
        def _find_near(s_center: float, s_lo: float, s_hi: float) -> float:
            grid = np.linspace(s_lo, s_hi, 81)
            vals = UE_derivs(grid, par)[1]
            best: float | None = None
            for i in range(len(grid) - 1):
                if vals[i] <= 0.0 and vals[i + 1] >= 0.0:
                    root = float(
                        spo.brentq(
                            lambda sv: float(UE_derivs(np.array([sv]), par)[1][0]),
                            float(grid[i]),
                            float(grid[i + 1]),
                            xtol=1e-14,
                        )
                    )
                    if best is None or abs(root - s_center) < abs(best - s_center):
                        best = root
            if best is None:
                raise RuntimeError(f"No bulk minimum found near {s_center} for par={par}")
            return best

        return _find_near(-SB, -1.6 * SB, -0.55 * SB), _find_near(+SB, +0.55 * SB, +1.6 * SB)

    u_grid = np.linspace(0.0, L_red, n_half)

    def ode(_uv: np.ndarray, y: np.ndarray, p: np.ndarray) -> np.ndarray:
        par = param_init * math.exp(float(np.clip(p[0], -15.0, 15.0)))
        sR, spR, AR, ApR, sL, spL, AL, ApL = y
        _, _, KR, dKR = K_derivs(sR, par)
        _, dUER = UE_derivs(sR, par)
        sppR = (dUER - 0.5 * dKR * (spR ** 2) - 4.0 * ApR * KR * spR) / KR
        AppR = -(KR * (spR ** 2)) / (3.0 * M50)

        _, _, KL, dKL = K_derivs(sL, par)
        _, dUEL = UE_derivs(sL, par)
        sppL = (dUEL - 0.5 * dKL * (spL ** 2) - 4.0 * ApL * KL * spL) / KL
        AppL = -(KL * (spL ** 2)) / (3.0 * M50)
        return np.vstack([spR, sppR, ApR, AppR, -spL, -sppL, -ApL, -AppL])

    def bc(ya: np.ndarray, yb: np.ndarray, p: np.ndarray) -> np.ndarray:
        par = param_init * math.exp(float(np.clip(p[0], -15.0, 15.0)))
        s_min, s_pls = find_minima(par)
        UE_min = float(UE_derivs(np.array([s_min]), par)[0][0])
        UE_pls = float(UE_derivs(np.array([s_pls]), par)[0][0])
        eps_fd = 1e-6
        d2UE_min = float(
            (UE_derivs(np.array([s_min + eps_fd]), par)[1][0] - UE_derivs(np.array([s_min - eps_fd]), par)[1][0])
            / (2.0 * eps_fd)
        )
        d2UE_pls = float(
            (UE_derivs(np.array([s_pls + eps_fd]), par)[1][0] - UE_derivs(np.array([s_pls - eps_fd]), par)[1][0])
            / (2.0 * eps_fd)
        )
        K_min = float(K_derivs(np.array([s_min]), par)[2][0])
        K_pls = float(K_derivs(np.array([s_pls]), par)[2][0])
        k_min = math.sqrt(max(-UE_min / (6.0 * M50), 1e-30))
        k_pls = math.sqrt(max(-UE_pls / (6.0 * M50), 1e-30))
        beta_min = -2.0 * k_min + math.sqrt(4.0 * (k_min ** 2) + max(d2UE_min / K_min, 1e-12))
        beta_pls = -2.0 * k_pls + math.sqrt(4.0 * (k_pls ** 2) + max(d2UE_pls / K_pls, 1e-12))
        K_R_end = float(K_derivs(np.array([yb[0]]), par)[2][0])
        U_R_end = float(UE_derivs(np.array([yb[0]]), par)[0][0])
        rad_R = max((0.5 * K_R_end * (yb[1] ** 2) - U_R_end) / (6.0 * M50), 1e-30)
        return np.array(
            [
                ya[0],
                ya[4],
                ya[1] - ya[5],
                ya[2],
                ya[6],
                ya[3] - ya[7],
                yb[1] + beta_pls * (yb[0] - s_pls),
                yb[5] - beta_min * (yb[4] - s_min),
                yb[3] + math.sqrt(rad_R),
            ]
        )

    if prev_sol is None:
        s_g = np.linspace(-SB, SB, 1001)
        _, _, K_g, _ = K_derivs(s_g, param_init)
        k_scale = math.sqrt(float(np.mean(K_g)))
        UE_m0 = float(UE_derivs(np.array([-SB]), param_init)[0][0])
        UE_p0 = float(UE_derivs(np.array([+SB]), param_init)[0][0])
        k_m_est = math.sqrt(max(-UE_m0 / (6.0 * M50), 1e-12))
        k_p_est = math.sqrt(max(-UE_p0 / (6.0 * M50), 1e-12))
        h_seed = h_seed_mult * k_scale
        sR0 = SB * 0.5 * (
            np.tanh((0.8 / k_scale) * (u_grid - 0.5 * h_seed)) + np.tanh((0.8 / k_scale) * (u_grid + 0.5 * h_seed))
        )
        spR0 = np.gradient(sR0, u_grid)
        sL0 = -sR0
        spL0 = spR0.copy()
        Ap_mid = 0.5 * (k_m_est - k_p_est)
        Ap_half = 0.5 * (k_m_est + k_p_est)
        ApR0 = Ap_mid - Ap_half * np.tanh((0.5 / k_scale) * u_grid)
        AR0 = spi.cumulative_trapezoid(ApR0, u_grid, initial=0.0)
        ApL0 = Ap_mid + Ap_half * np.tanh((0.5 / k_scale) * u_grid)
        AL0 = spi.cumulative_trapezoid(-ApL0, u_grid, initial=0.0)
        y_init = np.vstack([sR0, spR0, AR0, ApR0, sL0, spL0, AL0, ApL0])
        p_init = np.array([0.0])
    else:
        y_init = prev_sol.sol(u_grid)
        p_init = np.array([math.log(max(prev_sol._par_sol / param_init, 1e-12))])

    sol = spi.solve_bvp(ode, bc, u_grid, y_init, p=p_init, tol=1e-10, max_nodes=14000)
    par_sol = param_init * math.exp(float(np.clip(sol.p[0], -15.0, 15.0)))
    sol._par_sol = par_sol
    y = sol.sol(u_grid)
    w = np.concatenate((-u_grid[:0:-1], u_grid))
    s = np.concatenate((y[4, :0:-1], y[0]))
    sp_v = np.concatenate((y[5, :0:-1], y[1]))
    A = np.concatenate((y[6, :0:-1], y[2]))
    Ap = np.concatenate((y[7, :0:-1], y[3]))
    A_raw_max = float(np.max(A))
    A -= A_raw_max
    F_v, _, K_v, _ = K_derivs(s, par_sol)
    UE_v, _ = UE_derivs(s, par_sol)
    ham_v = 6.0 * M50 * (Ap ** 2) - 0.5 * K_v * (sp_v ** 2) + UE_v
    k_plus = float(-Ap[-1])
    k_minus = float(+Ap[0])
    ham_rel = float(np.max(np.abs(ham_v))) / max(6.0 * M50 * (max(abs(k_plus), abs(k_minus)) ** 2), 1e-30)

    wall_wt = K_v * (sp_v ** 2)
    sig_wall = float(spi.trapezoid(wall_wt, w))
    H_grad = float(2.0 * spi.trapezoid(np.abs(w) * wall_wt, w) / max(sig_wall, 1e-30))
    wall_wt_warp = np.exp(2.0 * A) * wall_wt
    wall_centroid = float(spi.trapezoid(w * wall_wt_warp, w) / max(float(spi.trapezoid(wall_wt_warp, w)), 1e-30))
    k_avg = 0.5 * (k_plus + k_minus)
    k_eff = float((2.0 * k_minus * k_plus) / (k_minus + k_plus)) if (k_minus > 0.0 and k_plus > 0.0) else None
    l_over_H = float((1.0 / k_avg) / H_grad) if (k_minus > 0.0 and k_plus > 0.0 and H_grad > 0.0) else None
    s_min, s_pls = find_minima(par_sol)
    UE_min = float(UE_derivs(np.array([s_min]), par_sol)[0][0])
    UE_pls = float(UE_derivs(np.array([s_pls]), par_sol)[0][0])
    eps_fd = 1e-6
    d2UE_min = float((UE_derivs(np.array([s_min + eps_fd]), par_sol)[1][0] - UE_derivs(np.array([s_min - eps_fd]), par_sol)[1][0]) / (2.0 * eps_fd))
    d2UE_pls = float((UE_derivs(np.array([s_pls + eps_fd]), par_sol)[1][0] - UE_derivs(np.array([s_pls - eps_fd]), par_sol)[1][0]) / (2.0 * eps_fd))
    K_min = float(K_derivs(np.array([s_min]), par_sol)[2][0])
    K_pls = float(K_derivs(np.array([s_pls]), par_sol)[2][0])
    beta_min = float(-2.0 * max(k_minus, 0.0) + math.sqrt(4.0 * (max(k_minus, 0.0) ** 2) + max(d2UE_min / K_min, 1e-12)))
    beta_pls = float(-2.0 * max(k_plus, 0.0) + math.sqrt(4.0 * (max(k_plus, 0.0) ** 2) + max(d2UE_pls / K_pls, 1e-12)))

    mpl4_geom_box = float(spi.trapezoid(np.exp(2.0 * A), w))
    if k_minus > 0.0 and k_plus > 0.0:
        mpl4_geom_tail = float(math.exp(2.0 * A[0]) / (2.0 * k_minus) + math.exp(2.0 * A[-1]) / (2.0 * k_plus))
        mpl4_geom_tot: float | None = float(mpl4_geom_box + mpl4_geom_tail)
        mpl4_phys_sq_tot: float | None = float(M50 * SCALE_W_PHYS * mpl4_geom_tot)
    else:
        mpl4_geom_tot = None
        mpl4_phys_sq_tot = None

    sum_rule_lhs = float(k_minus + k_plus)
    sum_rule_rhs = float(sig_wall / (3.0 * M50))
    diff_rule_lhs = float(k_minus - k_plus)
    diff_rule_rhs = float((-UE_min - (-UE_pls)) / (2.0 * max(sig_wall, 1e-30)))

    return {
        "_sol": sol,
        "_A_raw_max": float(A_raw_max),
        "_arrays": {"w": w, "s": s, "sp": sp_v, "A": A, "Ap": Ap, "F": F_v, "K": K_v, "UE": UE_v},
        "summary": {
            "L_red": float(L_red),
            "n_half": int(n_half),
            "M50_cubed": float(M50),
            "converged": bool(sol.success),
            "eq_param": float(par_sol),
            "s_min": float(s_min),
            "s_pls": float(s_pls),
            "UE_min": float(UE_min),
            "UE_pls": float(UE_pls),
            "beta_min": float(beta_min),
            "beta_pls": float(beta_pls),
            "K_at_0": float(K_v[n_half - 1]),
            "UE_at_0": float(UE_v[n_half - 1]),
            "F_minus": float(F_v[0]),
            "F_plus": float(F_v[-1]),
            "F_minus_over_F_plus": float(F_v[0] / F_v[-1]),
            "min_F": float(np.min(F_v)),
            "min_K": float(np.min(K_v)),
            "k_minus": float(k_minus),
            "k_plus": float(k_plus),
            "k_avg": float(k_avg),
            "k_eff_harmonic": k_eff,
            "k_plus_over_k_minus": float(k_plus / k_minus) if k_minus != 0.0 else None,
            "sig_wall": float(sig_wall),
            "H_grad_red": float(H_grad),
            "H_grad_phys": float(H_grad * SCALE_W_PHYS),
            "l_AdS_over_H": l_over_H,
            "ham_rel_max": float(ham_rel),
            "A_prime_at_0": float(Ap[n_half - 1]),
            "s_prime_at_0": float(sp_v[n_half - 1]),
            "w_warp_peak": float(w[int(np.argmax(A))]),
            "wall_stress_centroid": float(wall_centroid),
            "Mpl4_geom_box": float(mpl4_geom_box),
            "Mpl4_geom_tot": mpl4_geom_tot,
            "Mpl4_phys_sq_tot": mpl4_phys_sq_tot,
            "sum_rule_rel_err": float(abs(sum_rule_lhs - sum_rule_rhs) / max(abs(sum_rule_rhs), 1e-30)),
            "diff_rule_rel_err": float(abs(diff_rule_lhs - diff_rule_rhs) / max(abs(sum_rule_lhs), 1e-30)),
        },
    }


def _eval_sol_on_grid(bvp_res: dict[str, Any], w_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate continuous C1 coupled-BVP solution on arbitrary sorted grid w_arr in [-L, L]."""
    sol = bvp_res["_sol"]
    A_shift = float(bvp_res["_A_raw_max"])
    u_pos = w_arr[w_arr >= 0.0]
    u_neg = -w_arr[w_arr < 0.0]
    y_pos = sol.sol(u_pos)
    y_neg = sol.sol(u_neg)
    s_v = np.concatenate([y_neg[4], y_pos[0]])
    sp_v = np.concatenate([y_neg[5], y_pos[1]])
    A_v = np.concatenate([y_neg[6], y_pos[2]]) - A_shift
    Ap_v = np.concatenate([y_neg[7], y_pos[3]])
    return s_v, sp_v, A_v, Ap_v


def _eval_sl_stability(bvp_res: dict[str, Any], model: dict[str, Any], sl_halfwidth: float, n_sl: int) -> dict[str, float]:
    """
    Exact non-canonical Jordan->Einstein fixed-Lambda_5 gauge-invariant scalar SL spectrum.
    Uses exact continuous BVP midpoint coefficients P(w_{i+1/2}) and exact O(N) symmetric
    tridiagonal solver (eigvalsh_tridiagonal) to keep gauge_mode_rel_res < 0.05 on both
    core and extended SL boxes while verifying O(dw^2) refinement cleanly.
    """
    M50 = float(bvp_res["summary"]["M50_cubed"])
    par = float(bvp_res["summary"]["eq_param"])
    ws = np.linspace(-sl_halfwidth, sl_halfwidth, n_sl)
    dw = float(ws[1] - ws[0])
    s_v, sp_v, As, Aps = _eval_sol_on_grid(bvp_res, ws)
    F_v, Fp_v, _ = model["F_derivs"](s_v, par)
    Ks = 1.0 / F_v + (4.0 / 3.0) * M50 * ((Fp_v / F_v) ** 2)
    r2 = Ks * (sp_v ** 2)

    wm = 0.5 * (ws[:-1] + ws[1:])
    sm, spm, Am, _ = _eval_sol_on_grid(bvp_res, wm)
    Fm, Fpm, _ = model["F_derivs"](sm, par)
    Km = 1.0 / Fm + (4.0 / 3.0) * M50 * ((Fpm / Fm) ** 2)
    P_half = np.exp(-2.0 * Am) / (Km * (spm ** 2))

    Q_int = np.exp(-4.0 * As[1:-1]) / r2[1:-1]
    Ns = len(ws) - 2
    diag_h = (P_half[:-1] + P_half[1:]) / (dw * dw) + (2.0 / (3.0 * M50)) * np.exp(-2.0 * As[1:-1])
    off_h = -P_half[1:-1] / (dw * dw)
    inv_sq = 1.0 / np.sqrt(Q_int)
    d_tri = diag_h * (inv_sq ** 2)
    e_tri = off_h * inv_sq[:-1] * inv_sq[1:]
    eigs = sla.eigvalsh_tridiagonal(d_tri, e_tri, select="i", select_range=(0, 2))
    vg = Aps
    lv = -(P_half[1:] * (vg[2:] - vg[1:-1]) - P_half[:-1] * (vg[1:-1] - vg[:-2])) / (dw * dw) + (2.0 / (3.0 * M50)) * np.exp(-2.0 * As[1:-1]) * vg[1:-1]
    denom = float(np.linalg.norm((2.0 / (3.0 * M50)) * np.exp(-2.0 * As[1:-1]) * vg[1:-1]))
    g_res = float(np.linalg.norm(lv) / max(denom, 1e-30))
    return {
        "sl_halfwidth_actual": float(ws[-1]),
        "n_interior": int(Ns),
        "min_r2": float(np.min(r2)),
        "m0_sq": float(eigs[0]),
        "m1_sq": float(eigs[1]),
        "m2_sq": float(eigs[2]),
        "gauge_mode_rel_res": float(g_res),
    }


def _eval_modes_dirac_green_biref(bvp_res: dict[str, Any], model: dict[str, Any]) -> dict[str, float]:
    """
    Evaluate:
      1. Spin-2 TT zero mode (-d_w(e^{4A} h') = m^2 e^{2A} h).
      2. Normalizable full-line covariant Maxwell zero mode using unclipped bulk-vacuum-aligned
         Z_4(s) = ((s - s_min)*(s_pls - s)/(-s_min*s_pls))^2 (strictly vanishing at both true bulk
         vacua so W_gam(+-inf) === 0 and I_gam_tot = I_gam_box + I_gam_tail < inf).
      3. Single square (N-2)x(N-2) mutually-adjoint bilayer Dirac operator D on shared interior
         vertices w[1:-1] using 4th-order centered interior derivatives (truncated Dirichlet closure
         at boundaries) and a negative symmetric bi-Laplacian Wilson stabilizer W_4 = -(r_W/8) L_1^2
         (r_W = 2.5 shifts the Nyquist mode by -5 for the tested mass regime |M_eff| <= 1.5 without
         claiming continuum doubler decoupling; verified via coupled residuals, smoothness, and edge weight).
      4. Shared-box 5D static TT Green's function G_TT(w, w'; p) at IR p=1e-6 and UV p=0.25.
      5. Stage-C physical quartic EM projection weight W_4(w) = Z_4(s) * F(s) * e^{-4A(w)} * psi_0(w)^4
         alongside the quadratic-weight mass diagnostic.
    """
    arr = bvp_res["_arrays"]
    sm = bvp_res["summary"]
    par = sm["eq_param"]
    s_min, s_pls = sm["s_min"], sm["s_pls"]
    beta_min, beta_pls = sm["beta_min"], sm["beta_pls"]
    w, s, A, F = arr["w"], arr["s"], arr["A"], arr["F"]
    N = len(w)
    dw = float(w[1] - w[0])
    e4A = np.exp(4.0 * A)
    e2A = np.exp(2.0 * A)

    # 1. Spin-2 TT eigenmodes
    e4A_h = 0.5 * (e4A[:-1] + e4A[1:])
    diag_tt = np.zeros(N, dtype=float)
    diag_tt[:-1] += e4A_h / (dw * dw)
    diag_tt[1:] += e4A_h / (dw * dw)
    off_tt = -e4A_h / (dw * dw)
    wm_tt = e2A.copy()
    wm_tt[0] *= 0.5
    wm_tt[-1] *= 0.5
    inv_stt = 1.0 / np.sqrt(wm_tt)
    H_tt_sym = (
        np.diag(diag_tt * (inv_stt ** 2))
        + np.diag(off_tt * inv_stt[:-1] * inv_stt[1:], 1)
        + np.diag(off_tt * inv_stt[:-1] * inv_stt[1:], -1)
    )
    ev_tt, vec_tt = sla.eigh(H_tt_sym)
    h0_raw = vec_tt[:, 0] * inv_stt
    if h0_raw[N // 2] < 0.0:
        h0_raw = -h0_raw
    h0 = h0_raw / math.sqrt(float(spi.trapezoid(e2A * (h0_raw ** 2), w)))

    # 2. Unclipped bulk-vacuum-aligned normalizable 5D Maxwell zero mode
    Z4_v = (((s - s_min) * (s_pls - s)) / (-s_min * s_pls)) ** 2
    W_gam = Z4_v * (F ** (-1.0 / 3.0))
    i_gam_box = float(spi.trapezoid(W_gam, w))
    # Exponential asymptotic tail: (s - s_pm)^2 ~ e^{-2 beta_pm |w|} => int_L^inf W_gam ~ W_gam(+-L) / (2 beta_pm)
    i_gam_tail = float(W_gam[0] / (2.0 * max(beta_min, 1e-12)) + W_gam[-1] / (2.0 * max(beta_pls, 1e-12)))
    i_gam_tot = float(i_gam_box + i_gam_tail)
    pos = np.where(W_gam > 1e-14)[0]
    wA, WA, e2AA = w[pos], W_gam[pos], e2A[pos]
    PA = e2AA * WA
    PA_h = 0.5 * (PA[:-1] + PA[1:])
    nA = len(wA)
    diag_ph = np.zeros(nA, dtype=float)
    diag_ph[:-1] += PA_h / (dw * dw)
    diag_ph[1:] += PA_h / (dw * dw)
    off_ph = -PA_h / (dw * dw)
    wm_ph = WA.copy()
    wm_ph[0] *= 0.5
    wm_ph[-1] *= 0.5
    inv_sph = 1.0 / np.sqrt(wm_ph)
    H_ph_sym = (
        np.diag(diag_ph * (inv_sph ** 2))
        + np.diag(off_ph * inv_sph[:-1] * inv_sph[1:], 1)
        + np.diag(off_ph * inv_sph[:-1] * inv_sph[1:], -1)
    )
    ev_ph, vec_ph = sla.eigh(H_ph_sym)
    psi_raw = vec_ph[:, 0] * inv_sph
    if psi_raw[nA // 2] < 0.0:
        psi_raw = -psi_raw
    psi_ph0_A = psi_raw / math.sqrt(float(spi.trapezoid(WA * (psi_raw ** 2), wA)))
    psi_ph0 = np.interp(w, wA, psi_ph0_A, left=0.0, right=0.0)

    # 3. Single square (N-2)x(N-2) mutually-adjoint bilayer Dirac operator D on shared interior w[1:-1]:
    #      D = e^{A/2} ( d_w^{(4)} + M_eff(w) - (r_W / 8) L_1^2 ) e^{A/2}
    #    Properties: (a) square -> zero dimension-forced cokernel; (b) exact mutual adjointness
    #    D v_L = m_D v_R and D^T v_R = m_D v_L with one shared singular value m_D; (c) exact parity
    #    P D P = D^T on Sym_Z2; (d) 4th-order centered interior stencil with truncated Dirichlet
    #    boundary closure, plus finite-h Nyquist mass shift -2 r_W = -5 lifting the elementary
    #    checkerboard mode for |M_eff| <= 1.5 (accompanied by explicit edge-weight & smoothness diagnostics).
    M_v = DIRAC_MB * (1.0 - 2.0 * ((s / SB) ** 2)) * (F ** (-1.0 / 3.0))
    Mi = M_v[1:-1]
    eA2_i = np.exp(0.5 * A[1:-1])
    M_int = N - 2
    D1_o4 = (
        np.diag(np.full(M_int - 1, +8.0 / (12.0 * dw)), 1)
        + np.diag(np.full(M_int - 1, -8.0 / (12.0 * dw)), -1)
        + np.diag(np.full(M_int - 2, -1.0 / (12.0 * dw)), 2)
        + np.diag(np.full(M_int - 2, +1.0 / (12.0 * dw)), -2)
    )
    L1_dir = np.diag(np.full(M_int, -2.0)) + np.diag(np.ones(M_int - 1), 1) + np.diag(np.ones(M_int - 1), -1)
    W4_wil = -(DIRAC_WILSON_R / 8.0) * (L1_dir @ L1_dir)
    D_mat = (eA2_i[:, None]) * (D1_o4 + np.diag(Mi) + W4_wil) * (eA2_i[None, :])
    UD, svD, VtD = sla.svd(D_mat, full_matrices=False)
    mD0, mD1 = float(svD[-1]), float(svD[-2])
    vL_raw = VtD[-1, :]
    vR_raw = UD[:, -1]
    dirac_res_LR = float(np.linalg.norm(D_mat @ vL_raw - mD0 * vR_raw))
    dirac_res_RL = float(np.linalg.norm(D_mat.T @ vR_raw - mD0 * vL_raw))

    chiL = np.zeros(N, dtype=float)
    chiR = np.zeros(N, dtype=float)
    chiL[1:-1] = vL_raw
    chiR[1:-1] = vR_raw
    if chiL[int(np.argmax(np.abs(chiL)))] < 0.0:
        chiL = -chiL
        chiR = -chiR
    chiL /= math.sqrt(float(spi.trapezoid(chiL ** 2, w)))
    chiR /= math.sqrt(float(spi.trapezoid(chiR ** 2, w)))
    edge_mask = np.abs(w) >= 0.9 * float(sm["L_red"])
    dirac_edge_weight_L = float(spi.trapezoid((chiL ** 2) * edge_mask, w))
    dirac_edge_weight_R = float(spi.trapezoid((chiR ** 2) * edge_mask, w))
    dirac_smoothness_L = float(np.linalg.norm(np.diff(chiL)) / max(float(np.linalg.norm(chiL)), 1e-30))
    dirac_smoothness_R = float(np.linalg.norm(np.diff(chiR)) / max(float(np.linalg.norm(chiR)), 1e-30))

    wL_mean = float(spi.trapezoid(w * (chiL ** 2), w))
    wR_mean = float(spi.trapezoid(w * (chiR ** 2), w))
    qL = float(spi.trapezoid((chiL ** 2) * psi_ph0, w))
    qR = float(spi.trapezoid((chiR ** 2) * psi_ph0, w))
    g0L = float(spi.trapezoid((chiL ** 2) * h0, w))
    g0R = float(spi.trapezoid((chiR ** 2) * h0, w))
    eAL = float(spi.trapezoid((chiL ** 2) * np.exp(A), w))
    eAR = float(spi.trapezoid((chiR ** 2) * np.exp(A), w))

    # 4. Shared-box 5D static TT Green's function G_TT(w, w'; p) on the exact same w grid for chiL and chiR
    rhsL = (chiL ** 2).copy()
    rhsL[0] *= 0.5
    rhsL[-1] *= 0.5
    rhsR = (chiR ** 2).copy()
    rhsR[0] *= 0.5
    rhsR[-1] *= 0.5

    def g_tt_ratio(p_mom: float) -> float:
        ab_v = np.zeros((3, N), dtype=float)
        ab_v[0, 1:] = off_tt
        ab_v[1, :] = diag_tt + (p_mom * p_mom) * wm_tt
        ab_v[2, :-1] = off_tt
        gL_f = sla.solve_banded((1, 1), ab_v, rhsL)
        gR_f = sla.solve_banded((1, 1), ab_v, rhsR)
        G_LL = float(spi.trapezoid((chiL ** 2) * gL_f, w))
        G_RR = float(spi.trapezoid((chiR ** 2) * gR_f, w))
        return G_LL / G_RR

    g_ir = g_tt_ratio(1e-6)
    g_uv = g_tt_ratio(0.25)

    # 5. Exact Stage-C physical quartic EM projection W_4 = Z_4 * F * e^{-4A} * psi_0^4 (+ quadratic diagnostic)
    xB_v, xF_v = model["split_masses"](s, par)
    JB_v = _Jm12(xB_v)
    JF_v = _Jm12(xF_v)
    W_quart = Z4_v * F * np.exp(-4.0 * A) * (psi_ph0 ** 4)
    cF_q4 = float(spi.trapezoid(W_quart * (K1_SC_EXACT * JB_v + K1_DI_EXACT * JF_v), w))
    cG_q4 = float(spi.trapezoid(W_quart * (K2_SC_EXACT * JB_v + K2_DI_EXACT * JF_v), w))
    cG_over_cF_q4 = float(cG_q4 / max(cF_q4, 1e-30))

    cF_quad = float(spi.trapezoid(W_gam * (K1_SC_EXACT * JB_v + K1_DI_EXACT * JF_v), w))
    cG_quad = float(spi.trapezoid(W_gam * (K2_SC_EXACT * JB_v + K2_DI_EXACT * JF_v), w))
    cG_over_cF_quad = float(cG_quad / max(cF_quad, 1e-30))

    sh = s / SB
    core_flat_01 = float(spi.trapezoid(W_gam * (np.abs(sh) < 0.1), w) / max(i_gam_box, 1e-30))
    rms_mass_split = math.sqrt(float(spi.trapezoid(W_gam * (((xF_v - xB_v) / X0) ** 2), w) / max(i_gam_box, 1e-30)))

    return {
        "tt_m0_sq": float(ev_tt[0]),
        "ph_m0_sq": float(ev_ph[0]),
        "W_gam_left_end": float(W_gam[0]),
        "W_gam_right_end": float(W_gam[-1]),
        "I_gam_box": float(i_gam_box),
        "I_gam_tail": float(i_gam_tail),
        "I_gam_tot": float(i_gam_tot),
        "mD0": float(mD0),
        "mD1": float(mD1),
        "dirac_res_LR": float(dirac_res_LR),
        "dirac_res_RL": float(dirac_res_RL),
        "dirac_edge_weight_L": float(dirac_edge_weight_L),
        "dirac_edge_weight_R": float(dirac_edge_weight_R),
        "dirac_smoothness_L": float(dirac_smoothness_L),
        "dirac_smoothness_R": float(dirac_smoothness_R),
        "wL_mean": float(wL_mean),
        "wR_mean": float(wR_mean),
        "QL_over_QR": float(qL / qR),
        "GL_over_GR": float(g0L / g0R),
        "G_TT_LL_over_RR_p1e6_IR": float(g_ir),
        "G_TT_LL_over_RR_p0p25_UV": float(g_uv),
        "delta_G_TT_UV": float(g_uv - 1.0),
        "eAL_over_eAR": float(eAL / eAR),
        "core_flat_frac_0p1": float(core_flat_01),
        "photon_rms_x_split": float(rms_mass_split),
        "cG_over_cF_quartic_proj": float(cG_over_cF_q4),
        "cG_over_cF_quartic_abs_dev": float(abs(cG_over_cF_q4 - 1.0)),
        "cG_over_cF_quad_diag": float(cG_over_cF_quad),
    }


def _bessel_R12_and_deriv(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return R(z) = K_1(z)/K_2(z) and dR/dz = R^2 + (3/z) R - 1 stably across all z > 0."""
    R = np.empty_like(z)
    dR = np.empty_like(z)
    m_lo = z < 1e-4
    m_hi = z > 80.0
    m_md = ~(m_lo | m_hi)
    if np.any(m_lo):
        zl = z[m_lo]
        lg = np.log(0.5 * zl) + 0.5772156649015329
        denom = 1.0 - 0.5 * (zl ** 2) * lg
        R[m_lo] = (0.5 * zl) / denom
        dR[m_lo] = (0.5 * denom + 0.5 * zl * (zl * lg + 0.5 * zl)) / (denom ** 2)
    if np.any(m_hi):
        zh = z[m_hi]
        invz = 1.0 / zh
        R[m_hi] = 1.0 - 1.5 * invz + 1.875 * (invz ** 2) - 1.875 * (invz ** 3) + (135.0 / 128.0) * (invz ** 4)
        dR[m_hi] = 1.5 * (invz ** 2) - 3.75 * (invz ** 3) + 5.625 * (invz ** 4) - (540.0 / 128.0) * (invz ** 5)
    if np.any(m_md):
        zm = z[m_md]
        k01 = sspec.k0e(zm) / sspec.k1e(zm)
        Rm = 1.0 / (k01 + 2.0 / zm)
        R[m_md] = Rm
        dR[m_md] = Rm * Rm + (3.0 / zm) * Rm - 1.0
    return R, dR


@functools.lru_cache(maxsize=64)
def _asym_rs2_kk_terms_cached(k_minus: float, k_plus: float, r_tuple: tuple[float, ...]) -> tuple[tuple[float, float, float], ...]:
    """
    Exact asymmetric two-sided thin-wall RS2 tensor+brane-bending crossover surrogate:
      G_5(p) = 2 / [p * (R(p/k_-) + R(p/k_+))],  k_eff = 2 k_- k_+ / (k_- + k_+).
    Reduces identically to symmetric Garriga-Tanaka RS2 when k_- == k_+.
    """
    k_eff = 2.0 * k_minus * k_plus / (k_minus + k_plus)
    out: list[tuple[float, float, float]] = []
    for r in r_tuple:
        p = _RS2_S_FLAT / r
        zm = p / k_minus
        zp = p / k_plus
        Rm, dRm = _bessel_R12_and_deriv(zm)
        Rp, dRp = _bessel_R12_and_deriv(zp)
        S = Rm + Rp
        dS_dp = dRm / k_minus + dRp / k_plus
        f_kk_p = np.empty_like(p)
        m_small = np.maximum(zm, zp) < 1e-3
        if np.any(m_small):
            zms = zm[m_small]
            zps = zp[m_small]
            lgm = np.log(0.5 * zms) + 0.5772156649015329
            lgp = np.log(0.5 * zps) + 0.5772156649015329
            f_kk_p[m_small] = -0.5 * (k_eff ** 2) * ((lgm + 1.0) / (k_minus ** 3) + (lgp + 1.0) / (k_plus ** 3))
        m_reg = ~m_small
        if np.any(m_reg):
            pm = p[m_reg]
            f_kk_p[m_reg] = -2.0 * dS_dp[m_reg] / (S[m_reg] ** 2) + 2.0 * k_eff / (pm ** 2)
        i_kk = float(np.dot(f_kk_p / r, _RS2_W_FLAT))
        g4_t = k_eff / (2.0 * math.pi * r)
        kk_t = i_kk / (2.0 * (math.pi ** 2) * (r ** 2))
        g5_t = g4_t + kk_t
        phi_t = -(4.0 / 3.0) * g5_t + (1.0 / 3.0) * g4_t
        psi_t = -(2.0 / 3.0) * g5_t - (1.0 / 3.0) * g4_t
        out.append((float(g4_t), float(kk_t), float(psi_t / phi_t)))
    return tuple(out)


def _eval_asym_rs2_crossover(k_minus: float, k_plus: float, warped: bool) -> dict[str, Any]:
    """
    Evaluate the 5.0-decade asymmetric two-sided thin-wall RS2 surrogate across r/l_eff in [0.01, 1000].
    The analytical thin-wall kernel G_5(p) = 2/[p(R(p/k_-)+R(p/k_+))] is exact within thin-wall
    assumptions; the numerical inverse transform uses composite 12-point Gauss-Legendre quadrature
    truncated at s_max = 400*pi (leading omitted tail ~5e-5 in 10^6 G_KK/G_4 at r/l_eff = 1000).
    """
    if not (k_minus > 0.0 and k_plus > 0.0):
        return {
            "surrogate_scope": "delocalized_no_4d_rs2_crossover",
            "quadrature_s_max": float(RS2_QUADRATURE_S_MAX),
            "warped": False,
            "k_minus": float(k_minus),
            "k_plus": float(k_plus),
            "k_eff": None,
            "l_eff": None,
            "gamma_uv_0p01": None,
            "gamma_mid_1p0": None,
            "gamma_ir_1000": None,
            "radii": [],
        }
    k_eff = (2.0 * k_minus * k_plus) / (k_minus + k_plus)
    l_eff = 1.0 / max(k_eff, 1e-12)
    r_vals = tuple(float(rr * l_eff) for rr in RS2_CANONICAL_RATIOS)
    rows: list[dict[str, float]] = []
    if not warped:
        for rr, r in zip(RS2_CANONICAL_RATIOS, r_vals):
            phi_r = -(4.0 / 3.0) / (2.0 * (math.pi ** 2) * (r ** 2))
            psi_r = -(2.0 / 3.0) / (2.0 * (math.pi ** 2) * (r ** 2))
            rows.append(
                {
                    "r_over_l_eff": float(rr),
                    "r": float(r),
                    "g4_term": 0.0,
                    "kk_term": float(1.0 / (2.0 * (math.pi ** 2) * (r ** 2))),
                    "gamma_ppn": float(psi_r / phi_r),
                }
            )
    else:
        res = _asym_rs2_kk_terms_cached(float(k_minus), float(k_plus), r_vals)
        for rr, r, (g4_t, kk_t, gam_v) in zip(RS2_CANONICAL_RATIOS, r_vals, res):
            rows.append(
                {
                    "r_over_l_eff": float(rr),
                    "r": float(r),
                    "g4_term": float(g4_t),
                    "kk_term": float(kk_t),
                    "gamma_ppn": float(gam_v),
                }
            )
    return {
        "surrogate_scope": "asymmetric_two_sided_thin_wall_tensor_and_bending_surrogate" if warped else "unwarped_flat_5d_tensor_control",
        "quadrature_s_max": float(RS2_QUADRATURE_S_MAX),
        "warped": bool(warped),
        "k_minus": float(k_minus),
        "k_plus": float(k_plus),
        "k_eff": float(k_eff),
        "l_eff": float(l_eff),
        "gamma_uv_0p01": float(rows[0]["gamma_ppn"]),
        "gamma_mid_1p0": float(rows[2]["gamma_ppn"]),
        "gamma_ir_1000": float(rows[-1]["gamma_ppn"]),
        "radii": rows,
    }


def _solve_overcrit_delocalized_control(L_vals: tuple[float, float] = (10.0, 14.0)) -> dict[str, Any]:
    """
    Live 8-component folded 5D asymmetric gravity-scalar BVP in the over-critical regime
    (|c_over| = 1.05 > 2/3 localization bound), forcing k_- < 0 (anti-warped on the -w exterior)
    and exponential growth of the geometric 4D Planck integral Mpl4_geom_box(L) with box size L.
    """
    kap_p48 = 1.0
    alpha_d = 1.0
    sb_d = 1.0
    c_over = 1.05
    runs: dict[str, dict[str, Any]] = {}
    for L_box in L_vals:
        n_h = int(round(12.5 * L_box)) + 1
        u = np.linspace(0.0, L_box, n_h)

        def W(p: np.ndarray) -> np.ndarray:
            return alpha_d * (p - (p ** 3) / (3.0 * (sb_d ** 2))) + c_over

        def Wp(p: np.ndarray) -> np.ndarray:
            return alpha_d * (1.0 - (p ** 2) / (sb_d ** 2))

        def Wpp(p: np.ndarray) -> np.ndarray:
            return -2.0 * alpha_d * p / (sb_d ** 2)

        def V(p: np.ndarray) -> np.ndarray:
            return 0.5 * (Wp(p) ** 2) - (2.0 * kap_p48 / 3.0) * (W(p) ** 2)

        def Vp(p: np.ndarray) -> np.ndarray:
            return Wp(p) * Wpp(p) - (4.0 * kap_p48 / 3.0) * W(p) * Wp(p)

        def ode(_uv: np.ndarray, y: np.ndarray) -> np.ndarray:
            pR, ppR, AR, ApR, pL, ppL, AL, ApL = y
            return np.vstack(
                [
                    ppR,
                    -4.0 * ApR * ppR + Vp(pR),
                    ApR,
                    -(kap_p48 / 3.0) * (ppR ** 2),
                    -ppL,
                    -(-4.0 * ApL * ppL + Vp(pL)),
                    -ApL,
                    -(-(kap_p48 / 3.0) * (ppL ** 2)),
                ]
            )

        pR0 = sb_d * np.tanh(alpha_d * u / sb_d)
        ppR0 = alpha_d / (np.cosh(alpha_d * u / sb_d) ** 2)
        pL0 = -pR0
        ppL0 = ppR0
        ApR0 = -(kap_p48 / 3.0) * W(pR0)
        AR0 = spi.cumulative_trapezoid(ApR0, u, initial=0.0)
        ApL0 = -(kap_p48 / 3.0) * W(pL0)
        AL0 = spi.cumulative_trapezoid(-ApL0, u, initial=0.0)

        def bc(ya: np.ndarray, yb: np.ndarray) -> np.ndarray:
            return np.array([ya[0], ya[4], ya[1] - ya[5], ya[2], ya[6], ya[3] - ya[7], yb[0] - pR0[-1], yb[4] - pL0[-1]])

        y_init = np.vstack([0.92 * pR0, 0.92 * ppR0, 0.92 * AR0, 0.92 * ApR0, 0.92 * pL0, 0.92 * ppL0, 0.92 * AL0, 0.92 * ApL0])
        sol = spi.solve_bvp(ode, bc, u, y_init, tol=1e-9, max_nodes=4000)
        y = sol.sol(u)
        w = np.concatenate((-u[:0:-1], u))
        p = np.concatenate((y[4, :0:-1], y[0]))
        pp = np.concatenate((y[5, :0:-1], y[1]))
        A = np.concatenate((y[6, :0:-1], y[2]))
        Ap = np.concatenate((y[7, :0:-1], y[3]))
        core_mask = np.abs(w) <= 2.0
        A -= float(np.max(A[core_mask]))
        ham_v = 6.0 * (Ap ** 2) - 0.5 * kap_p48 * (pp ** 2) + kap_p48 * V(p)
        k_plus = float(-Ap[-1])
        k_minus = float(+Ap[0])
        mpl4_box = float(spi.trapezoid(np.exp(2.0 * A), w))
        runs[f"L{int(L_box)}"] = {
            "L": float(L_box),
            "converged": bool(sol.success),
            "k_minus": float(k_minus),
            "k_plus": float(k_plus),
            "ham_max": float(np.max(np.abs(ham_v))),
            "Mpl4_geom_box": float(mpl4_box),
        }
    k1 = f"L{int(L_vals[0])}"
    k2 = f"L{int(L_vals[1])}"
    return {
        "control_type": "live_folded_5d_bvp",
        "c_overcrit": float(c_over),
        "c_bound": float(2.0 / 3.0),
        "runs": runs,
        "Mpl4_L2_over_L1": float(runs[k2]["Mpl4_geom_box"] / max(runs[k1]["Mpl4_geom_box"], 1e-30)),
    }


def _eval_one_5d_graph_seed(seed: int) -> dict[str, Any]:
    """
    Deterministic finite disordered 5D grain graph (N=128) comparing genuine 5D hopping Dirac D_kin^2
    vs. scalar Laplacian Lap relative to the balanced core (m_B = m_F = sqrt(X0)).
    """
    N_g = GRAPH_N_NODES
    L_g = GRAPH_L_BOX
    ell_g = GRAPH_ELL
    pts = np.zeros((N_g, GRAPH_D), dtype=float)
    state = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
    for i in range(N_g):
        for d in range(GRAPH_D):
            state = (state * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            pts[i, d] = ((state >> 11) * (1.0 / (1 << 53))) * L_g

    diff = pts[:, None, :] - pts[None, :, :]
    diff -= L_g * np.round(diff / L_g)
    r2 = np.sum(diff ** 2, axis=-1)
    W_g = np.exp(-r2 / (2.0 * (ell_g ** 2)))
    np.fill_diagonal(W_g, 0.0)
    deg = np.sum(W_g, axis=1)
    c_norm = float(np.mean(np.sum(W_g * (diff[:, :, 0] ** 2), axis=1)))
    Lap = (np.diag(deg) - W_g) / (0.5 * c_norm)

    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    gam = [
        np.block([[Z2, sx], [sx, Z2]]),
        np.block([[Z2, sy], [sy, Z2]]),
        np.block([[Z2, sz], [sz, Z2]]),
        np.block([[Z2, -1j * I2], [1j * I2, Z2]]),
        np.block([[I2, Z2], [Z2, -I2]]),
    ]
    cliff_err = 0.0
    for a in range(5):
        for b in range(5):
            tgt = (2.0 if a == b else 0.0) * np.eye(4, dtype=complex)
            cliff_err = max(cliff_err, float(np.max(np.abs(gam[a] @ gam[b] + gam[b] @ gam[a] - tgt))))

    D_kin = np.zeros((4 * N_g, 4 * N_g), dtype=complex)
    for a in range(5):
        K_a = (W_g * diff[:, :, a]) / c_norm
        D_kin += np.kron(1j * K_a, gam[a])
    herm_err = float(np.max(np.abs(D_kin - D_kin.conj().T)))

    eigs_lap = np.maximum(sla.eigvalsh(Lap), 0.0)
    eigs_D2 = np.maximum(sla.eigvalsh(D_kin @ D_kin), 0.0)
    vol5 = L_g ** 5

    def eval_pair(mB2: float, mF2: float) -> tuple[float, float]:
        vB_k0 = -4.0 * float(np.sum(sspec.kn(0, 2.0 * np.sqrt(eigs_lap + mB2)) - sspec.kn(0, 2.0 * np.sqrt(eigs_lap + X0)))) / vol5
        vF_k0 = +1.0 * float(np.sum(sspec.kn(0, 2.0 * np.sqrt(eigs_D2 + mF2)) - sspec.kn(0, 2.0 * np.sqrt(eigs_D2 + X0)))) / vol5
        vB_lg = +2.0 * float(np.sum(np.log(eigs_lap + mB2) - np.log(eigs_lap + X0))) / vol5
        vF_lg = -0.5 * float(np.sum(np.log(eigs_D2 + mF2) - np.log(eigs_D2 + X0))) / vol5
        return float(vB_k0 + vF_k0), float(vB_lg + vF_lg)

    regimes = {
        "spin0_light_minus_w": eval_pair(0.15, 0.35),
        "v2b_asym_minus_w": eval_pair(0.25, 0.37),
        "v2b_asym_plus_w": eval_pair(0.25, 0.29),
        "balanced_core_w0": eval_pair(0.25, 0.25),
        "spin12_light_plus_w": eval_pair(0.35, 0.15),
    }
    return {
        "seed": int(seed),
        "cliff_err": float(cliff_err),
        "herm_err": float(herm_err),
        "mean_deg": float(np.mean(deg)),
        "SmoothK0": {k: float(v[0]) for k, v in regimes.items()},
        "TrLog": {k: float(v[1]) for k, v in regimes.items()},
    }


def _evaluate_contender_bundle(
    name: str,
    model: dict[str, Any],
    L1: float,
    L2: float,
    n_coarse: int,
    n_fine: int,
    sl_core_hw: float,
    sl_ext_hw: float,
    continuation_eps: tuple[float, ...] = (),
    eta_b_for_cont: float = 0.08,
    asym_for_cont: float = 0.80,
) -> dict[str, Any]:
    """
    Solve one contender across:
      - (L1, n_coarse) coarse grid
      - (L1, n_fine)   fine grid (same box -> pure grid refinement for BVP, SL, Dirac, and G_TT)
      - (L2, n_box2)   enlarged box with MATCHED fine spacing dw_fine -> pure box-extension test
    plus dual-domain SL stability (core + extended box), symmetric Dirac/Green modes, and exact
    asymmetric two-sided thin-wall RS2 crossover.
    """
    dw_fine = L1 / (n_fine - 1.0)
    n_box2 = int(round(L2 / dw_fine)) + 1

    prev_L1 = None
    prev_L2 = None
    if continuation_eps:
        for ev in continuation_eps:
            m_step = _make_v2b_model(eta_b_for_cont, asym_for_cont, model["M50_cubed"], ev)
            prev_L1 = _solve_coupled_jordan_bvp(m_step, L1, n_coarse, prev_sol=prev_L1)["_sol"]
            prev_L2 = _solve_coupled_jordan_bvp(m_step, L2, n_coarse, prev_sol=prev_L2)["_sol"]

    res_coarse = _solve_coupled_jordan_bvp(model, L1, n_coarse, prev_sol=prev_L1)
    res_fine = _solve_coupled_jordan_bvp(model, L1, n_fine, prev_sol=res_coarse["_sol"])
    res_box2 = _solve_coupled_jordan_bvp(model, L2, n_box2, prev_sol=prev_L2 if prev_L2 is not None else res_coarse["_sol"])

    sl_coarse = _eval_sl_stability(res_coarse, model, sl_core_hw, n_sl=801)
    sl_fine = _eval_sl_stability(res_fine, model, sl_core_hw, n_sl=1601)
    sl_ext = _eval_sl_stability(res_fine, model, sl_ext_hw, n_sl=2001)

    modes_coarse = _eval_modes_dirac_green_biref(res_coarse, model)
    modes_fine = _eval_modes_dirac_green_biref(res_fine, model)
    modes_box2 = _eval_modes_dirac_green_biref(res_box2, model)

    bf = res_fine["summary"]
    bc = res_coarse["summary"]
    bb = res_box2["summary"]
    rs2_fine = _eval_asym_rs2_crossover(bf["k_minus"], bf["k_plus"], warped=bool(bf["k_minus"] > 0.0 and bf["k_plus"] > 0.0))

    mpl4_box_ratio = (
        float(bb["Mpl4_geom_tot"] / max(bf["Mpl4_geom_tot"], 1e-30))
        if (bb["Mpl4_geom_tot"] is not None and bf["Mpl4_geom_tot"] is not None)
        else None
    )
    h_grid_rel_diff = float(abs(bf["H_grad_red"] - bc["H_grad_red"]) / max(abs(bf["H_grad_red"]), 1e-30))
    h_box_rel_diff = float(abs(bb["H_grad_red"] - bf["H_grad_red"]) / max(abs(bf["H_grad_red"]), 1e-30))
    sl_m0_grid_rel_diff = float(abs(sl_fine["m0_sq"] - sl_coarse["m0_sq"]) / max(abs(sl_fine["m0_sq"]), 1e-30))
    sl_m0_ext_rel_diff = float(abs(sl_ext["m0_sq"] - sl_fine["m0_sq"]) / max(abs(sl_fine["m0_sq"]), 1e-30))
    expected_ref = ((sl_fine["n_interior"] + 1.0) / (sl_coarse["n_interior"] + 1.0)) ** 2
    gauge_ref_factor = float(sl_coarse["gauge_mode_rel_res"] / max(sl_fine["gauge_mode_rel_res"], 1e-30))

    # Signal-relative chiral convergence (comparing delta_G = G_TT_UV - 1, NOT the full ratio near 1)
    dG_c = modes_coarse["delta_G_TT_UV"]
    dG_f = modes_fine["delta_G_TT_UV"]
    dG_b = modes_box2["delta_G_TT_UV"]
    sig_denom = max(abs(dG_f), 1e-12)
    dG_grid_rel_shift = float(abs(dG_f - dG_c) / sig_denom)
    dG_box_rel_shift = float(abs(dG_b - dG_f) / sig_denom)
    dG_same_sign_grid = bool(dG_f * dG_c > 0.0)
    dG_same_sign_box = bool(dG_f * dG_b > 0.0)
    dirac_mD0_grid_rel_diff = float(abs(modes_fine["mD0"] - modes_coarse["mD0"]) / max(abs(modes_fine["mD0"]), 1e-30))
    dirac_mD0_box_rel_diff = float(abs(modes_box2["mD0"] - modes_fine["mD0"]) / max(abs(modes_fine["mD0"]), 1e-30))
    warp_sig_f = modes_fine["eAL_over_eAR"] - 1.0
    warp_sig_b = modes_box2["eAL_over_eAR"] - 1.0
    warp_box_sig_shift = float(abs(warp_sig_b - warp_sig_f) / max(abs(warp_sig_f), 1e-12))

    out: dict[str, Any] = {
        "name": name,
        "bare_Lam5_red": float(model.get("bare_Lam5_red", 0.0)),
        "c4_flux_jump_red": float(model.get("c4_flux_jump_red", 0.0)),
        "eps_core_red": float(model["eps_core_red"]),
        "bvp_coarse": bc,
        "bvp_fine": bf,
        "bvp_box2": bb,
        "sl_coarse": sl_coarse,
        "sl_fine": sl_fine,
        "sl_ext": sl_ext,
        "modes_coarse": modes_coarse,
        "modes_fine": modes_fine,
        "modes_box2": modes_box2,
        "rs2_crossover": rs2_fine,
        "convergence": {
            "Mpl4_tot_L2_over_L1": mpl4_box_ratio,
            "H_grid_rel_diff": float(h_grid_rel_diff),
            "H_box_rel_diff": float(h_box_rel_diff),
            "sl_m0_grid_rel_diff": float(sl_m0_grid_rel_diff),
            "sl_m0_ext_rel_diff": float(sl_m0_ext_rel_diff),
            "gauge_res_refinement_factor": float(gauge_ref_factor),
            "gauge_res_expected_o2_factor": float(expected_ref),
            "delta_G_UV_grid_sig_rel_shift": float(dG_grid_rel_shift),
            "delta_G_UV_box_sig_rel_shift": float(dG_box_rel_shift),
            "delta_G_UV_same_sign_grid": bool(dG_same_sign_grid),
            "delta_G_UV_same_sign_box": bool(dG_same_sign_box),
            "dirac_mD0_grid_rel_diff": float(dirac_mD0_grid_rel_diff),
            "dirac_mD0_box_rel_diff": float(dirac_mD0_box_rel_diff),
            "warp_sig_box_rel_shift": float(warp_box_sig_shift),
        },
    }
    if "Delta_V_odd_red" in model:
        Lam_sol = bf["eq_param"]
        e_bal = bool(model["einstein_bal"])
        r_f53 = float(model["r_f53"])
        dv_odd = float(model["Delta_V_odd_red"])
        q_bg_h = float(model["q_bg_sq_half_red"])
        q_jump_h = dv_odd if not e_bal else (dv_odd + Lam_sol * (1.0 - r_f53))
        q5_prof = model["q5_sq_half_profile"](res_fine["_arrays"]["s"], Lam_sol)[0]
        q5_at_min = float(model["q5_sq_half_profile"](np.array([bf["s_min"]]), Lam_sol)[0][0])
        q5_at_pls = float(model["q5_sq_half_profile"](np.array([bf["s_pls"]]), Lam_sol)[0][0])
        out["bare_Lam5_red"] = float(-(model["V_odd_plus_red"] + q_bg_h + Lam_sol))
        out["c4_flux_jump_red"] = float(2.0 * q_jump_h)
        pred_k = float((model["Fm0"] / model["Fp0"]) ** (5.0 / 6.0) if not e_bal else 1.0)
        out["v1_flux_audit"] = {
            "einstein_bal": bool(e_bal),
            "V_odd_plus_red": float(model["V_odd_plus_red"]),
            "Delta_V_odd_red": float(dv_odd),
            "q_bg_sq_half_red": float(q_bg_h),
            "q_jump_sq_half_red": float(q_jump_h),
            "q5_sq_diff_solved_vacua_red": float(2.0 * (q5_at_min - q5_at_pls)),
            "min_q5_sq_half_on_solution": float(np.min(q5_prof)),
            "q5_sq_half_at_s_min": float(q5_at_min),
            "q5_sq_half_at_s_pls": float(q5_at_pls),
            "Lam_J_red": float(Lam_sol),
            "c4_over_LamJ_cancellation_ratio": float(q_jump_h / max(Lam_sol, 1e-30)),
            "pred_k_plus_over_k_minus": float(pred_k),
            "k_ratio_pred_rel_err": float(abs(bf["k_plus_over_k_minus"] - pred_k) / max(pred_k, 1e-30)),
        }
    return out


def run_p54b_numerics(n_workers: int) -> dict[str, Any]:
    t0 = time.perf_counter()

    # 1. Five live coupled Jordan-frame 5D BVP contenders
    m_v2b_arch2 = _make_v2b_model(eta_b=0.10, asym_ratio=0.50, M50_cubed=M50_V2B_TOTAL, eps_core_red=2.5e-3)
    m_v2b_zero_eps = _make_v2b_model(eta_b=0.08, asym_ratio=0.80, M50_cubed=M50_V2B_TOTAL, eps_core_red=0.0)
    m_v1_jor = _make_v1_model(eta_asym=0.45, M50_cubed=M50_V1_TOTAL, eps_core_red=2.5e-3, einstein_bal=False)
    m_v1_ein = _make_v1_model(eta_asym=0.45, M50_cubed=M50_V1_TOTAL, eps_core_red=2.5e-3, einstein_bal=True)
    m_sym_z2 = _make_v2b_model(eta_b=0.0, asym_ratio=0.0, M50_cubed=M50_V2B_TOTAL, eps_core_red=2.5e-3)

    # Core SL half-widths cover the active wall core (keeping gauge_mode_rel_res < 0.05) plus extended SL half-width check.
    bvp_v2b_arch2 = _evaluate_contender_bundle(
        "V2B_Arch2Match_ZeroLam5_ZeroC4", m_v2b_arch2, L1=24.0, L2=30.0, n_coarse=161, n_fine=321, sl_core_hw=5.5, sl_ext_hw=8.0
    )
    bvp_v2b_zero_eps = _evaluate_contender_bundle(
        "V2B_ZeroEps_AsymLocked",
        m_v2b_zero_eps,
        L1=36.0,
        L2=44.0,
        n_coarse=181,
        n_fine=361,
        sl_core_hw=9.0,
        sl_ext_hw=13.0,
        continuation_eps=(2.5e-3, 5e-4, 1e-4, 2e-5),
        eta_b_for_cont=0.08,
        asym_for_cont=0.80,
    )
    bvp_v1_jor = _evaluate_contender_bundle(
        "V1_OppositeSides_C4JordanBal", m_v1_jor, L1=30.0, L2=36.0, n_coarse=161, n_fine=321, sl_core_hw=7.5, sl_ext_hw=10.5
    )
    bvp_v1_ein = _evaluate_contender_bundle(
        "V1_OppositeSides_C4EinBal", m_v1_ein, L1=30.0, L2=36.0, n_coarse=161, n_fine=321, sl_core_hw=7.5, sl_ext_hw=10.5
    )
    bvp_sym_z2 = _evaluate_contender_bundle(
        "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4", m_sym_z2, L1=24.0, L2=30.0, n_coarse=161, n_fine=321, sl_core_hw=3.2, sl_ext_hw=5.5
    )

    # 2. Naturalness & l_AdS/H scaling scan over Lambda_B/Lambda_slab in {10, 14, 17, 20}
    scale_scan: list[dict[str, Any]] = []
    for r_bulk in (10.0, 14.0, 17.0, 20.0):
        w_bg = N_BULK_STAGE_A * (r_bulk ** 3)
        m5_tot = (w_bg + N_CW + N_SP) * LOOP_PREF * J52_0
        m_sc = _make_v2b_model(eta_b=0.10, asym_ratio=0.50, M50_cubed=m5_tot, eps_core_red=2.5e-3, w_bulk_grav=w_bg)
        r_sc = _solve_coupled_jordan_bvp(m_sc, L_red=max(24.0, m_sc["L_auto"]), n_half=181)
        s_sc = r_sc["summary"]
        delta_bulk_equiv = float(s_sc["eq_param"] / (N_BULK_STAGE_A * (r_bulk ** 5)))
        scale_scan.append(
            {
                "finer_bulk_ratio": float(r_bulk),
                "M50_cubed": float(m5_tot),
                "Lam_slab_over_M5": float(m5_tot ** (-1.0 / 3.0)),
                "converged": bool(s_sc["converged"]),
                "H_grad_red": float(s_sc["H_grad_red"]),
                "k_avg": float(s_sc["k_avg"]),
                "l_AdS_over_H": float(s_sc["l_AdS_over_H"]),
                "delta_0_slab": float(s_sc["eq_param"]),
                "delta_0_bulk_equiv": float(delta_bulk_equiv),
                "ham_rel_max": float(s_sc["ham_rel_max"]),
            }
        )

    # 3. Direct numerical continuation of T4 (Asymmetry-Locked Zero-eps_core Logarithmic Width Scaling)
    asym_curve: list[dict[str, Any]] = []
    prev_ac = None
    for asym_v in CANONICAL_ASYM_RATIOS:
        if prev_ac is None:
            ps = None
            for ev in (2.5e-3, 5e-4, 1e-4, 2e-5, 0.0):
                ms = _make_v2b_model(eta_b=0.08, asym_ratio=asym_v, M50_cubed=M50_V2B_TOTAL, eps_core_red=ev)
                out_s = _solve_coupled_jordan_bvp(ms, L_red=44.0, n_half=241, prev_sol=ps)
                ps = out_s["_sol"]
            prev_ac = ps
            s_ac = out_s["summary"]
        else:
            ms = _make_v2b_model(eta_b=0.08, asym_ratio=asym_v, M50_cubed=M50_V2B_TOTAL, eps_core_red=0.0)
            out_s = _solve_coupled_jordan_bvp(ms, L_red=44.0, n_half=241, prev_sol=prev_ac)
            prev_ac = out_s["_sol"]
            s_ac = out_s["summary"]
        eps_fd_ac = 1e-6
        d2U_0 = float(
            (ms["UE_derivs"](np.array([+eps_fd_ac]), s_ac["eq_param"])[1][0] - ms["UE_derivs"](np.array([-eps_fd_ac]), s_ac["eq_param"])[1][0])
            / (2.0 * eps_fd_ac)
        )
        m0_sq_c = float(d2U_0 / max(float(s_ac["K_at_0"]), 1e-30))
        asym_curve.append(
            {
                "asym_ratio": float(asym_v),
                "converged": bool(s_ac["converged"]),
                "eq_param": float(s_ac["eq_param"]),
                "K_at_0": float(s_ac["K_at_0"]),
                "m0_sq_core": float(m0_sq_c),
                "H_grad_red": float(s_ac["H_grad_red"]),
                "l_AdS_over_H": float(s_ac["l_AdS_over_H"]),
                "A_prime_at_0": float(s_ac["A_prime_at_0"]),
                "s_prime_at_0": float(s_ac["s_prime_at_0"]),
                "ham_rel_max": float(s_ac["ham_rel_max"]),
            }
        )

    # 4. Exact derived asymmetric thin-wall RS2 flatness sensitivity (P54A T3: d(H_4^2)/d(ln delta) = -k_- k_+)
    bf_a2 = bvp_v2b_arch2["bvp_fine"]
    km_a2, kp_a2, ka_a2 = bf_a2["k_minus"], bf_a2["k_plus"], bf_a2["k_avg"]
    dH4sq_dln = float(-km_a2 * kp_a2)
    dH4sq_norm = float(dH4sq_dln / (ka_a2 ** 2))
    rs2_flatness_audit = {
        "delta_0_eq_slab": float(bf_a2["eq_param"]),
        "delta_0_eq_bulk_equiv": float(bf_a2["eq_param"] / (N_BULK_STAGE_A * (FINER_BULK_RATIO ** 5))),
        "d_H4sq_d_lndelta_thinwall": float(dH4sq_dln),
        "d_H4sq_over_kavg2_d_lndelta_thinwall": float(dH4sq_norm),
        "H4sq_at_1pct_detune_red": float(0.01 * dH4sq_dln),
    }

    # 5. Finite disordered 5D grain-graph cross-check (N=128, 8 seeds, genuine 5D hopping Dirac D_kin^2 vs Lap)
    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            graph_seeds = list(ex.map(_eval_one_5d_graph_seed, GRAPH_SEEDS))
    else:
        graph_seeds = [_eval_one_5d_graph_seed(sd) for sd in GRAPH_SEEDS]

    reg_keys = ("spin0_light_minus_w", "v2b_asym_minus_w", "v2b_asym_plus_w", "balanced_core_w0", "spin12_light_plus_w")
    graph_agg: dict[str, dict[str, dict[str, Any]]] = {"SmoothK0": {}, "TrLog": {}}
    for reg_name in ("SmoothK0", "TrLog"):
        for rk in reg_keys:
            vals = np.array([g[reg_name][rk] for g in graph_seeds], dtype=float)
            graph_agg[reg_name][rk] = {
                "mean": float(np.mean(vals)),
                "se": float(np.std(vals, ddof=1) / math.sqrt(len(vals))),
                "min": float(np.min(vals)),
                "max": float(np.max(vals)),
                "n_negative": int(np.sum(vals < 0.0)),
                "n_positive": int(np.sum(vals > 0.0)),
                "n_exact_zero": int(np.sum(vals == 0.0)),
            }

    graph_5d_crosscheck = {
        "preparation_note": "Relative-to-core (m_B=m_F=sqrt(X0)) vacuum energy difference across 8 deterministic 5D RGGs comparing hopping Dirac D_kin^2 vs. scalar Lap; tests sign ordering of mass perturbations rather than absolute unsubtracted boson-fermion cancellation.",
        "N_nodes": GRAPH_N_NODES,
        "D": GRAPH_D,
        "L_box": GRAPH_L_BOX,
        "ell_gaussian": GRAPH_ELL,
        "n_seeds": len(GRAPH_SEEDS),
        "max_cliff_err": float(max(g["cliff_err"] for g in graph_seeds)),
        "max_herm_err": float(max(g["herm_err"] for g in graph_seeds)),
        "mean_deg": float(np.mean([g["mean_deg"] for g in graph_seeds])),
        "per_seed": graph_seeds,
        "aggregate": graph_agg,
    }

    # 6. Five paired MUST-FAIL controls (explicitly typed: 2 live BVP + 3 analytical/surrogate controls)
    eta_v2a = 0.45
    xL_2a = X0 * ((1.0 - eta_v2a) ** 2)
    xH_2a = X0 * ((1.0 + eta_v2a) ** 2)
    V_2a_minus = float(2.0 * (-_J72(xL_2a) + _J72(xH_2a)))
    V_2a_plus = float(2.0 * (-_J72(xH_2a) + _J72(xL_2a)))
    F_2a_plus = float(((2.0 / 3.0) * _J52(xH_2a) + (1.0 / 3.0) * _J52(xL_2a)) / J52_0)
    UE_2a_plus = float((F_2a_plus ** (-5.0 / 3.0)) * V_2a_plus)
    Ap2_2a_plus = float(-UE_2a_plus / (6.0 * M50_V1_TOTAL))
    kill_v2a = {
        "control_type": "analytical_prescribed_mass_obstruction",
        "eta_asym": float(eta_v2a),
        "bare_Lam5_red": 0.0,
        "c4_flux_jump_red": 0.0,
        "V_vac_minus_w_red": float(V_2a_minus),
        "V_vac_plus_w_red": float(V_2a_plus),
        "UE_plus_w_red": float(UE_2a_plus),
        "Ap_sq_plus_w": float(Ap2_2a_plus),
        "bulk_dS_curvature_scale": float(math.sqrt(max(UE_2a_plus / (6.0 * M50_V1_TOTAL), 0.0))),
    }

    sym_eps_seq: list[dict[str, Any]] = []
    prev_se = None
    for ev in (2.5e-3, 5e-4, 1e-4, 2e-5):
        m_se = _make_v2b_model(eta_b=0.0, asym_ratio=0.0, M50_cubed=M50_V2B_TOTAL, eps_core_red=ev)
        r_se = _solve_coupled_jordan_bvp(m_se, L_red=44.0, n_half=241, prev_sol=prev_se)
        prev_se = r_se["_sol"]
        ss = r_se["summary"]
        sym_eps_seq.append(
            {
                "eps_core_red": float(ev),
                "converged": bool(ss["converged"]),
                "H_grad_red": float(ss["H_grad_red"]),
                "A_prime_at_0": float(ss["A_prime_at_0"]),
                "s_prime_at_0": float(ss["s_prime_at_0"]),
                "ham_rel_max": float(ss["ham_rel_max"]),
            }
        )
    kill_sym_zero_eps = {
        "control_type": "live_folded_5d_bvp_continuation",
        "bare_Lam5_red": 0.0,
        "c4_flux_jump_red": 0.0,
        "eps_core_target": 0.0,
        "continuation": sym_eps_seq,
        "H_growth_factor_2p5e3_to_2e5": float(sym_eps_seq[-1]["H_grad_red"] / max(sym_eps_seq[0]["H_grad_red"], 1e-30)),
        "sp0_decay_factor_2p5e3_to_2e5": float(sym_eps_seq[0]["s_prime_at_0"] / max(sym_eps_seq[-1]["s_prime_at_0"], 1e-30)),
        "max_abs_Ap0": float(max(abs(x["A_prime_at_0"]) for x in sym_eps_seq)),
    }

    kill_overcrit = _solve_overcrit_delocalized_control(L_vals=(10.0, 14.0))

    kill_ghost_negF = {
        "control_type": "analytical_wrong_sign_tensor_kinetic_check",
        "F_core": -1.0,
        "F_minus": float(-m_v2b_arch2["Fm0"]),
        "F_plus": float(-m_v2b_arch2["Fp0"]),
        "M5_eff_cubed_core": float(-M50_V2B_TOTAL),
    }

    kill_flat5d = _eval_asym_rs2_crossover(FLAT5D_REF_K, FLAT5D_REF_K, warped=False)

    return {
        "contenders": {
            "V2B_ZeroEps_AsymLocked": bvp_v2b_zero_eps,
            "V2B_Arch2Match_ZeroLam5_ZeroC4": bvp_v2b_arch2,
            "V1_OppositeSides_C4JordanBal": bvp_v1_jor,
            "V1_OppositeSides_C4EinBal": bvp_v1_ein,
            "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4": bvp_sym_z2,
        },
        "scale_naturalness_scan": scale_scan,
        "v2b_zero_eps_asym_curve": asym_curve,
        "rs2_flatness_audit": rs2_flatness_audit,
        "graph_5d_crosscheck": graph_5d_crosscheck,
        "controls": {
            "Kill_V2A_OppositeTilt_ZeroFlux": kill_v2a,
            "Kill_SymZ2_ZeroEps_Unbounded": kill_sym_zero_eps,
            "Kill_Overcrit_Asym_Delocalized": kill_overcrit,
            "Kill_Ghost_NegativeF_Gravity": kill_ghost_negF,
            "Kill_Unwarped_Flat5D_NoRS2": kill_flat5d,
        },
        "runtime_s": float(time.perf_counter() - t0),
    }


# ==============================================================================
# P54C: UNIFORM 6-GATE DERIVED 10-ROW VERDICT MATRIX & BULLETPROOF VALIDATOR
# ==============================================================================
def _recompute_5d_graph_sign_ok(g5: Any) -> bool:
    if not isinstance(g5, dict):
        return False
    agg = g5.get("aggregate")
    n_seeds = g5.get("n_seeds")
    if not (isinstance(agg, dict) and _is_exact_int(n_seeds) and n_seeds >= 4):
        return False
    max_cliff = g5.get("max_cliff_err")
    max_herm = g5.get("max_herm_err")
    if not (_is_real_number(max_cliff) and _is_real_number(max_herm)):
        return False
    if float(max_cliff) >= 1e-12 or float(max_herm) >= 1e-12:
        return False
    for reg in ("SmoothK0", "TrLog"):
        ra = agg.get(reg)
        if not isinstance(ra, dict):
            return False
        s0 = ra.get("spin0_light_minus_w")
        vm = ra.get("v2b_asym_minus_w")
        vp = ra.get("v2b_asym_plus_w")
        bc = ra.get("balanced_core_w0")
        s12 = ra.get("spin12_light_plus_w")
        if not all(isinstance(x, dict) for x in (s0, vm, vp, bc, s12)):
            return False
        if not (
            s0.get("n_negative") == n_seeds
            and vm.get("n_negative") == n_seeds
            and vp.get("n_negative") == n_seeds
            and bc.get("n_exact_zero") == n_seeds
            and s12.get("n_positive") == n_seeds
            and _is_real_number(vm.get("mean"))
            and _is_real_number(vp.get("mean"))
            and float(vm["mean"]) < float(vp["mean"]) < 0.0
        ):
            return False
    return True


def _asym_curve_scaling_ok(asym_curve: Any) -> bool:
    """Verify converged 4-point zero-eps_core asymmetric continuation and logarithmic width invariant."""
    if not isinstance(asym_curve, list) or len(asym_curve) != len(CANONICAL_ASYM_RATIOS):
        return False
    hs: list[float] = []
    aps: list[float] = []
    m0s: list[float] = []
    for row, exp_a in zip(asym_curve, CANONICAL_ASYM_RATIOS):
        if not isinstance(row, dict) or row.get("converged") is not True:
            return False
        if not all(
            k in row and _is_real_number(row[k])
            for k in ("asym_ratio", "eq_param", "K_at_0", "m0_sq_core", "H_grad_red", "l_AdS_over_H", "A_prime_at_0", "s_prime_at_0", "ham_rel_max")
        ):
            return False
        if not _floats_match(row["asym_ratio"], exp_a, rtol=1e-9):
            return False
        if not (
            float(row["ham_rel_max"]) < 1e-6
            and float(row["H_grad_red"]) > 0.0
            and float(row["l_AdS_over_H"]) > 0.0
            and float(row["K_at_0"]) > 0.0
            and float(row["m0_sq_core"]) > 0.0
            and abs(float(row["A_prime_at_0"])) > 1e-6
            and float(row["s_prime_at_0"]) > 1e-5
        ):
            return False
        hs.append(float(row["H_grad_red"]))
        aps.append(abs(float(row["A_prime_at_0"])))
        m0s.append(math.sqrt(float(row["m0_sq_core"])))
    if not all(hs[i] < hs[i + 1] for i in range(len(hs) - 1)):
        return False
    m0_ref = m0s[0]
    inv_vals = [h + (2.0 / m0_ref) * math.log(ap) for h, ap in zip(hs, aps)]
    return (max(inv_vals) - min(inv_vals)) < 0.05


def _eval_contender_gates_safe(
    c: Any,
    graph_ok: bool,
    require_zero_eps: bool,
    asym_curve_ok: bool = True,
) -> tuple[bool, bool, bool, bool, bool, bool]:
    """Defensive gate evaluator returning 6 exact booleans (never raises on malformed partial input)."""
    if not isinstance(c, dict):
        return (False, False, False, False, False, False)
    bf = c.get("bvp_fine")
    bc = c.get("bvp_coarse")
    bb = c.get("bvp_box2")
    sf = c.get("sl_fine")
    sc = c.get("sl_coarse")
    se = c.get("sl_ext")
    mc = c.get("modes_coarse")
    mf = c.get("modes_fine")
    mb = c.get("modes_box2")
    rs2 = c.get("rs2_crossover")
    cv = c.get("convergence")
    if not all(isinstance(x, dict) for x in (bf, bc, bb, sf, sc, se, mc, mf, mb, rs2, cv)):
        return (False, False, False, False, False, False)

    g1 = bool(
        bf.get("converged") is True
        and bc.get("converged") is True
        and bb.get("converged") is True
        and _is_real_number(bf.get("ham_rel_max"))
        and float(bf["ham_rel_max"]) < 1e-8
        and _is_real_number(bf.get("k_minus"))
        and _is_real_number(bf.get("k_plus"))
        and float(bf["k_minus"]) > 0.0
        and float(bf["k_plus"]) > 0.0
        and _is_real_number(bf.get("min_F"))
        and _is_real_number(bf.get("min_K"))
        and float(bf["min_F"]) > 0.0
        and float(bf["min_K"]) > 0.0
        and _is_real_number(bf.get("UE_min"))
        and _is_real_number(bf.get("UE_pls"))
        and float(bf["UE_min"]) < 0.0
        and float(bf["UE_pls"]) < 0.0
        and _is_real_number(bf.get("sum_rule_rel_err"))
        and _is_real_number(bf.get("diff_rule_rel_err"))
        and float(bf["sum_rule_rel_err"]) < 1e-6
        and float(bf["diff_rule_rel_err"]) < 1e-5
        and _is_real_number(cv.get("Mpl4_tot_L2_over_L1"))
        and abs(float(cv["Mpl4_tot_L2_over_L1"]) - 1.0) < 0.02
        and _is_real_number(cv.get("H_grid_rel_diff"))
        and float(cv["H_grid_rel_diff"]) < 1e-3
        and _is_real_number(cv.get("H_box_rel_diff"))
        and float(cv["H_box_rel_diff"]) < 5e-3
    )
    if "v1_flux_audit" in c and isinstance(c["v1_flux_audit"], dict):
        va = c["v1_flux_audit"]
        if not (_is_real_number(va.get("min_q5_sq_half_on_solution")) and float(va["min_q5_sq_half_on_solution"]) > 0.0):
            g1 = False

    g2 = bool(
        _is_real_number(c.get("bare_Lam5_red"))
        and _is_real_number(c.get("c4_flux_jump_red"))
        and float(c["bare_Lam5_red"]) == 0.0
        and float(c["c4_flux_jump_red"]) == 0.0
    )

    g3 = bool(
        _is_real_number(sf.get("m0_sq"))
        and _is_real_number(sc.get("m0_sq"))
        and _is_real_number(se.get("m0_sq"))
        and _is_real_number(sf.get("gauge_mode_rel_res"))
        and _is_real_number(se.get("gauge_mode_rel_res"))
        and _is_real_number(cv.get("sl_m0_grid_rel_diff"))
        and _is_real_number(cv.get("sl_m0_ext_rel_diff"))
        and _is_real_number(cv.get("gauge_res_refinement_factor"))
        and float(sf["m0_sq"]) > 0.0
        and float(sc["m0_sq"]) > 0.0
        and float(se["m0_sq"]) > 0.0
        and float(se["m0_sq"]) <= float(sf["m0_sq"]) * (1.0 + 1e-4)
        and float(cv["sl_m0_grid_rel_diff"]) < 1e-2
        and float(cv["sl_m0_ext_rel_diff"]) < 0.12
        and float(sf["gauge_mode_rel_res"]) < 0.05
        and float(se["gauge_mode_rel_res"]) < 0.05
        and float(cv["gauge_res_refinement_factor"]) > 3.5
    )

    g4 = bool(
        _is_real_number(bf.get("beta_min"))
        and _is_real_number(bf.get("beta_pls"))
        and _is_real_number(bf.get("k_minus"))
        and _is_real_number(bf.get("k_plus"))
        and 2.0 * float(bf["beta_min"]) > 4.0 * float(bf["k_minus"])
        and 2.0 * float(bf["beta_pls"]) > 4.0 * float(bf["k_plus"])
        and _is_real_number(mf.get("tt_m0_sq"))
        and _is_real_number(mf.get("ph_m0_sq"))
        and _is_real_number(mf.get("W_gam_left_end"))
        and _is_real_number(mf.get("W_gam_right_end"))
        and _is_real_number(mf.get("I_gam_box"))
        and _is_real_number(mf.get("I_gam_tot"))
        and all(
            _is_real_number(md_g.get("dirac_res_LR"))
            and _is_real_number(md_g.get("dirac_res_RL"))
            and _is_real_number(md_g.get("mD0"))
            and _is_real_number(md_g.get("dirac_edge_weight_L"))
            and _is_real_number(md_g.get("dirac_edge_weight_R"))
            and _is_real_number(md_g.get("dirac_smoothness_L"))
            and _is_real_number(md_g.get("dirac_smoothness_R"))
            and float(md_g["mD0"]) > 0.0
            and 0.0 <= float(md_g["dirac_res_LR"]) < 1e-10
            and 0.0 <= float(md_g["dirac_res_RL"]) < 1e-10
            and max(float(md_g["dirac_res_LR"]), float(md_g["dirac_res_RL"])) < 1e-2 * float(md_g["mD0"])
            and 0.0 <= float(md_g["dirac_edge_weight_L"]) < 1e-6
            and 0.0 <= float(md_g["dirac_edge_weight_R"]) < 1e-6
            and 0.0 <= float(md_g["dirac_smoothness_L"]) < 0.5
            and 0.0 <= float(md_g["dirac_smoothness_R"]) < 0.5
            for md_g in (mc, mf, mb)
        )
        and _is_real_number(mf.get("wL_mean"))
        and _is_real_number(mf.get("wR_mean"))
        and _is_real_number(mf.get("mD1"))
        and _is_real_number(mf.get("QL_over_QR"))
        and _is_real_number(mf.get("GL_over_GR"))
        and _is_real_number(mf.get("G_TT_LL_over_RR_p1e6_IR"))
        and _is_real_number(cv.get("dirac_mD0_grid_rel_diff"))
        and _is_real_number(cv.get("dirac_mD0_box_rel_diff"))
        and _is_real_number(rs2.get("gamma_uv_0p01"))
        and _is_real_number(rs2.get("gamma_ir_1000"))
        and abs(float(mf["tt_m0_sq"])) < 1e-10
        and abs(float(mf["ph_m0_sq"])) < 1e-10
        and 0.0 <= float(mf["W_gam_left_end"]) < 1e-12
        and 0.0 <= float(mf["W_gam_right_end"]) < 1e-12
        and float(mf["I_gam_box"]) > 0.0
        and float(mf["I_gam_tot"]) >= float(mf["I_gam_box"])
        and float(mf["wL_mean"]) < 0.0
        and float(mf["wR_mean"]) > 0.0
        and float(mf["mD0"]) < 1e-2 * float(mf["mD1"])
        and float(cv["dirac_mD0_grid_rel_diff"]) < 0.05
        and float(cv["dirac_mD0_box_rel_diff"]) < 1e-2
        and abs(float(mf["QL_over_QR"]) - 1.0) < 1e-6
        and abs(float(mf["GL_over_GR"]) - 1.0) < 1e-6
        and abs(float(mf["G_TT_LL_over_RR_p1e6_IR"]) - 1.0) < 1e-4
        and rs2.get("warped") is True
        and float(rs2["gamma_uv_0p01"]) < 0.55
        and float(rs2["gamma_ir_1000"]) > 0.9999
    )

    asym_present = bool(
        _is_real_number(bf.get("F_minus_over_F_plus"))
        and _is_real_number(bf.get("wall_stress_centroid"))
        and _is_real_number(mc.get("G_TT_LL_over_RR_p0p25_UV"))
        and _is_real_number(mf.get("G_TT_LL_over_RR_p0p25_UV"))
        and _is_real_number(mb.get("G_TT_LL_over_RR_p0p25_UV"))
        and float(mc["G_TT_LL_over_RR_p0p25_UV"]) > 0.0
        and float(mf["G_TT_LL_over_RR_p0p25_UV"]) > 0.0
        and float(mb["G_TT_LL_over_RR_p0p25_UV"]) > 0.0
        and _is_real_number(mf.get("delta_G_TT_UV"))
        and _is_real_number(cv.get("delta_G_UV_grid_sig_rel_shift"))
        and _is_real_number(cv.get("delta_G_UV_box_sig_rel_shift"))
        and _is_real_number(cv.get("warp_sig_box_rel_shift"))
        and abs(float(bf["F_minus_over_F_plus"]) - 1.0) > 1e-2
        and abs(float(bf["wall_stress_centroid"])) > 1e-5
        and abs(float(mf["delta_G_TT_UV"])) > 1e-4
        and cv.get("delta_G_UV_same_sign_grid") is True
        and cv.get("delta_G_UV_same_sign_box") is True
        and float(cv["delta_G_UV_grid_sig_rel_shift"]) < 0.05
        and float(cv["delta_G_UV_box_sig_rel_shift"]) < 0.02
        and float(cv["warp_sig_box_rel_shift"]) < 0.01
    )
    core_of4_ok = bool(
        _is_real_number(mf.get("cG_over_cF_quartic_proj"))
        and float(mf["cG_over_cF_quartic_proj"]) > 0.0
        and _is_real_number(mf.get("cG_over_cF_quartic_abs_dev"))
        and float(mf["cG_over_cF_quartic_abs_dev"]) < 1e-3
        and graph_ok
    )
    g5 = bool(asym_present and core_of4_ok)

    g6 = bool(
        _is_real_number(c.get("eps_core_red"))
        and _is_real_number(bf.get("H_grad_red"))
        and _is_real_number(bf.get("L_red"))
        and float(c["eps_core_red"]) == 0.0
        and float(bf["H_grad_red"]) > 0.0
        and float(bf["H_grad_red"]) < 0.5 * float(bf["L_red"])
    )
    if require_zero_eps:
        g6 = bool(
            g6
            and _is_real_number(bf.get("A_prime_at_0"))
            and _is_real_number(bf.get("s_prime_at_0"))
            and abs(float(bf["A_prime_at_0"])) > 1e-6
            and float(bf["s_prime_at_0"]) > 1e-5
            and asym_curve_ok
        )
    return g1, g2, g3, g4, g5, g6


def derive_p54c_matrix(p54a: Any, p54b: Any) -> dict[str, Any]:
    """
    Derive the 10-row 6-gate verdict matrix purely from numeric/symbolic payload data.
    Defensive against malformed or partial inputs (never raises uncaught exceptions).
    Controls require valid converged evidence to be scored as KILLED_* (never counting
    failed execution as a physical obstruction).
    """
    if not (isinstance(p54a, dict) and isinstance(p54b, dict)):
        return {
            "rows": [],
            "n_rows": 0,
            "n_controls_killed": 0,
            "n_controls_total": 5,
            "primary_v2b_cleared": False,
            "all_controls_killed": False,
            "graph_5d_sign_verified": False,
        }
    sym_ok = bool(p54a.get("all_passed") is True)
    contenders = p54b.get("contenders") if isinstance(p54b.get("contenders"), dict) else {}
    controls = p54b.get("controls") if isinstance(p54b.get("controls"), dict) else {}
    graph_ok = _recompute_5d_graph_sign_ok(p54b.get("graph_5d_crosscheck"))
    asym_curve_ok = _asym_curve_scaling_ok(p54b.get("v2b_zero_eps_asym_curve"))
    rows: list[dict[str, Any]] = []

    def add_row(
        cand: str,
        g1: bool | None,
        g2: bool | None,
        g3: bool | None,
        g4: bool | None,
        g5: bool | None,
        g6: bool | None,
        verdict: str,
        note: str,
    ) -> None:
        rows.append(
            {
                "candidate": cand,
                "G1_static_localized_5D_BVP": g1,
                "G2_zero_bare_Lam5_and_zero_C4": g2,
                "G3_fixedLam5_SL_stable_no_tachyon": g3,
                "G4_4D_universality_and_RS2_GR": g4,
                "G5_asymmetric_chiral_split_and_core_OF4": g5,
                "G6_zero_eps_core_self_locked": g6,
                "verdict": verdict,
                "note": note,
            }
        )

    def _dynamic_note(verdict: str, expected_full_verdict: str, full_note: str) -> str:
        if verdict == expected_full_verdict:
            return full_note
        if verdict == "VIABLE_PARTIAL_CONDITIONAL":
            return "Passed core localized stability/universality gates only; one or more preparation-specific gates (G2, G5, or G6) did not pass."
        if verdict == "VIABLE_REQUIRES_C4_WALL_BIREF_TENSION":
            return "Localized Jordan-frame Version 1 equilibrium requiring C4 flux jump and negative bulk baseline; fails G5 wall-birefringence bound."
        if verdict == "VIABLE_ZERO_LAM5_ZERO_C4":
            return "Localized asymmetric equilibrium with zero bare Lambda_5 and zero C4 flux."
        return f"Failed one or more required gates (verdict={verdict})."

    # Row 1: V2B_ZeroEps_AsymLocked
    g1, g2, g3, g4, g5, g6 = _eval_contender_gates_safe(
        contenders.get("V2B_ZeroEps_AsymLocked"), graph_ok, require_zero_eps=True, asym_curve_ok=asym_curve_ok
    )
    if sym_ok and g1 and g2 and g3 and g4 and g5 and g6:
        v1_str = "VIABLE_ZERO_LAM5_ZERO_C4_ZERO_EPS"
    elif sym_ok and g1 and g2 and g3 and g4:
        v1_str = "VIABLE_PARTIAL_CONDITIONAL"
    else:
        v1_str = "KILLED_SCOPED"
    add_row(
        "V2B_ZeroEps_AsymLocked",
        g1,
        g2,
        g3,
        g4,
        g5,
        g6,
        v1_str,
        _dynamic_note(
            v1_str,
            "VIABLE_ZERO_LAM5_ZERO_C4_ZERO_EPS",
            "Asymmetric spin-0-favored colliding bulks; self-locks finite balanced slab with zero bare Lambda_5, zero C4 flux, and zero explicit eps_core (verified across 4-point continuation).",
        ),
    )

    # Row 2: V2B_Arch2Match_ZeroLam5_ZeroC4
    g1, g2, g3, g4, g5, g6 = _eval_contender_gates_safe(contenders.get("V2B_Arch2Match_ZeroLam5_ZeroC4"), graph_ok, require_zero_eps=False)
    if sym_ok and g1 and g2 and g3 and g4 and g5:
        v2_str = "VIABLE_ZERO_LAM5_ZERO_C4"
    elif sym_ok and g1 and g3 and g4:
        v2_str = "VIABLE_PARTIAL_CONDITIONAL"
    else:
        v2_str = "KILLED_SCOPED"
    add_row(
        "V2B_Arch2Match_ZeroLam5_ZeroC4",
        g1,
        g2,
        g3,
        g4,
        g5,
        g6,
        v2_str,
        _dynamic_note(
            v2_str,
            "VIABLE_ZERO_LAM5_ZERO_C4",
            "Asymmetric spin-0-favored colliding bulks giving an approximate (~3.9%) Arch2 l_AdS/H comparison with zero bare Lambda_5 and zero C4 flux.",
        ),
    )

    # Row 3: V1_OppositeSides_C4JordanBal
    g1, g2, g3, g4, g5, g6 = _eval_contender_gates_safe(contenders.get("V1_OppositeSides_C4JordanBal"), graph_ok, require_zero_eps=False)
    if sym_ok and g1 and g3 and g4 and g5 and (not g2):
        v3_str = "VIABLE_REQUIRES_C4_AND_LAM5"
    elif sym_ok and g1 and g2 and g3 and g4 and g5:
        v3_str = "VIABLE_ZERO_LAM5_ZERO_C4"
    elif sym_ok and g1 and g3 and g4:
        v3_str = "VIABLE_REQUIRES_C4_WALL_BIREF_TENSION"
    else:
        v3_str = "KILLED_SCOPED"
    add_row(
        "V1_OppositeSides_C4JordanBal",
        g1,
        g2,
        g3,
        g4,
        g5,
        g6,
        v3_str,
        _dynamic_note(
            v3_str,
            "VIABLE_REQUIRES_C4_AND_LAM5",
            "Opposite-side spin-0 vs. spin-1/2 colliding bulks on coupled Jordan-frame BVP; requires positive tuned C4 flux jump and negative bulk baseline.",
        ),
    )

    # Row 4: V1_OppositeSides_C4EinBal
    g1, g2, g3, g4, g5, g6 = _eval_contender_gates_safe(contenders.get("V1_OppositeSides_C4EinBal"), graph_ok, require_zero_eps=False)
    if sym_ok and g1 and g3 and g4 and g5 and (not g2):
        v4_str = "VIABLE_REQUIRES_C4_AND_LAM5"
    elif sym_ok and g1 and g3 and g4:
        v4_str = "VIABLE_REQUIRES_C4_WALL_BIREF_TENSION"
    else:
        v4_str = "KILLED_SCOPED"
    add_row(
        "V1_OppositeSides_C4EinBal",
        g1,
        g2,
        g3,
        g4,
        g5,
        g6,
        v4_str,
        _dynamic_note(
            v4_str,
            "VIABLE_REQUIRES_C4_AND_LAM5",
            "Einstein-frame equal-warp variant of Version 1; requires positive tuned C4 flux jump and negative bulk baseline.",
        ),
    )

    # Row 5: Sym_Z2_EpsLocked_ZeroLam5_ZeroC4 (requires null chiral signal across all 3 grids for baseline clearance)
    c_sym = contenders.get("Sym_Z2_EpsLocked_ZeroLam5_ZeroC4")
    g1, g2, g3, g4, g5, g6 = _eval_contender_gates_safe(c_sym, graph_ok, require_zero_eps=False)
    sym_null_ok = False
    if isinstance(c_sym, dict):
        sym_null_ok = all(
            isinstance(c_sym.get(mt), dict)
            and _is_real_number(c_sym[mt].get("delta_G_TT_UV"))
            and abs(float(c_sym[mt]["delta_G_TT_UV"])) < 1e-10
            for mt in ("modes_coarse", "modes_fine", "modes_box2")
        )
    if sym_ok and g1 and g2 and g3 and g4 and (not g5) and sym_null_ok:
        v5_str = "VIABLE_SYMMETRIC_BASELINE"
    elif sym_ok and g1 and g2 and g3 and g4 and g5:
        v5_str = "VIABLE_ZERO_LAM5_ZERO_C4"
    else:
        v5_str = "KILLED_SCOPED"
    add_row(
        "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4",
        g1,
        g2,
        g3,
        g4,
        g5,
        g6,
        v5_str,
        _dynamic_note(
            v5_str,
            "VIABLE_SYMMETRIC_BASELINE",
            "Symmetric Z2 colliding-bulk reference baseline; zero bare Lambda_5 and zero C4, machine-zero chiral asymmetry across all grids, requires nonzero eps_core.",
        ),
    )

    # Row 6: Kill_V2A_OppositeTilt_ZeroFlux (strict Ap_sq_plus_w < 0 required for KILLED_SIGN_WALL)
    k_2a = controls.get("Kill_V2A_OppositeTilt_ZeroFlux")
    if isinstance(k_2a, dict) and _is_real_number(k_2a.get("Ap_sq_plus_w")) and _is_real_number(k_2a.get("bare_Lam5_red")) and _is_real_number(k_2a.get("c4_flux_jump_red")):
        ap2 = float(k_2a["Ap_sq_plus_w"])
        g2_2a = bool(float(k_2a["bare_Lam5_red"]) == 0.0 and float(k_2a["c4_flux_jump_red"]) == 0.0)
        if ap2 < 0.0:
            g1_2a: bool | None = False
            v6_str = "KILLED_SIGN_WALL"
        elif ap2 > 0.0:
            g1_2a = True
            v6_str = "UNEXPECTED_PASS"
        else:
            g1_2a = None
            v6_str = "INCONCLUSIVE_CONTROL"
    else:
        g1_2a, g2_2a, v6_str = None, None, "INCONCLUSIVE_CONTROL"
    add_row(
        "Kill_V2A_OppositeTilt_ZeroFlux",
        g1_2a,
        g2_2a,
        None,
        None,
        None,
        None,
        v6_str,
        "Analytical opposite-side spin-1/2 vacuum sign check; KILLED_SIGN_WALL requires strictly negative (A'(+inf))^2 < 0." if v6_str == "KILLED_SIGN_WALL" else f"Control verdict: {v6_str}.",
    )

    # Row 7: Kill_SymZ2_ZeroEps_Unbounded (all 4 continuation solves must converge cleanly).
    k_sz = controls.get("Kill_SymZ2_ZeroEps_Unbounded")
    if isinstance(k_sz, dict) and isinstance(k_sz.get("continuation"), list) and len(k_sz["continuation"]) == 4:
        seq = k_sz["continuation"]
        seq_conv = all(
            isinstance(x, dict)
            and x.get("converged") is True
            and _is_real_number(x.get("ham_rel_max"))
            and float(x["ham_rel_max"]) < 1e-8
            for x in seq
        )
        g2_sz = bool(
            _is_real_number(k_sz.get("bare_Lam5_red"))
            and _is_real_number(k_sz.get("c4_flux_jump_red"))
            and float(k_sz["bare_Lam5_red"]) == 0.0
            and float(k_sz["c4_flux_jump_red"]) == 0.0
        )
        if not seq_conv or not (_is_real_number(k_sz.get("H_growth_factor_2p5e3_to_2e5")) and _is_real_number(k_sz.get("sp0_decay_factor_2p5e3_to_2e5"))):
            g6_sz: bool | None = None
            v7_str = "INCONCLUSIVE_SOLVER_FAIL"
        elif float(k_sz["H_growth_factor_2p5e3_to_2e5"]) > 1.5 and float(k_sz["sp0_decay_factor_2p5e3_to_2e5"]) > 5.0:
            g6_sz = False
            v7_str = "KILLED_UNBOUNDED_WIDTH"
        else:
            g6_sz = True
            v7_str = "UNEXPECTED_PASS"
    else:
        g2_sz, g6_sz, v7_str = None, None, "INCONCLUSIVE_SOLVER_FAIL"
    add_row(
        "Kill_SymZ2_ZeroEps_Unbounded",
        None,
        g2_sz,
        None,
        None,
        False if v7_str == "KILLED_UNBOUNDED_WIDTH" else None,
        g6_sz,
        v7_str,
        "Live symmetric Z2 continuation confirming A'(0) = 0, s'(0) -> 0, and diverging H(eps) as eps_core -> 0." if v7_str == "KILLED_UNBOUNDED_WIDTH" else f"Control verdict: {v7_str}.",
    )

    # Row 8: Kill_Overcrit_Asym_Delocalized (both L10 and L14 must converge cleanly to demonstrate delocalization).
    k_oc = controls.get("Kill_Overcrit_Asym_Delocalized")
    if isinstance(k_oc, dict) and isinstance(k_oc.get("runs"), dict) and "L10" in k_oc["runs"] and "L14" in k_oc["runs"]:
        r1 = k_oc["runs"]["L10"]
        r2 = k_oc["runs"]["L14"]
        both_conv = (
            isinstance(r1, dict)
            and isinstance(r2, dict)
            and r1.get("converged") is True
            and r2.get("converged") is True
            and _is_real_number(r1.get("ham_max"))
            and _is_real_number(r2.get("ham_max"))
            and float(r1["ham_max"]) < 1e-8
            and float(r2["ham_max"]) < 1e-8
            and _is_real_number(r2.get("k_minus"))
            and _is_real_number(r2.get("k_plus"))
            and _is_real_number(k_oc.get("Mpl4_L2_over_L1"))
        )
        if not both_conv:
            g1_oc: bool | None = None
            v8_str = "INCONCLUSIVE_SOLVER_FAIL"
        elif (float(r2["k_minus"]) < 0.0 or float(r2["k_plus"]) < 0.0) and float(k_oc["Mpl4_L2_over_L1"]) > 1.5:
            g1_oc = False
            v8_str = "KILLED_DELOCALIZED"
        else:
            g1_oc = True
            v8_str = "UNEXPECTED_PASS"
    else:
        g1_oc, v8_str = None, "INCONCLUSIVE_SOLVER_FAIL"
    add_row(
        "Kill_Overcrit_Asym_Delocalized",
        g1_oc,
        False if v8_str == "KILLED_DELOCALIZED" else None,
        None,
        None,
        None,
        None,
        v8_str,
        "Live over-critical folded BVP confirming flipped exterior warp (k_- < 0) and growing Planck integral Mpl4(L)." if v8_str == "KILLED_DELOCALIZED" else f"Control verdict: {v8_str}.",
    )

    # Row 9: Kill_Ghost_NegativeF_Gravity (wrong-sign tensor kinetic term F < 0, M5_eff^3 < 0)
    k_gh = controls.get("Kill_Ghost_NegativeF_Gravity")
    if isinstance(k_gh, dict) and _is_real_number(k_gh.get("F_core")) and _is_real_number(k_gh.get("M5_eff_cubed_core")):
        fc = float(k_gh["F_core"])
        mc = float(k_gh["M5_eff_cubed_core"])
        if fc < 0.0 and mc < 0.0:
            g1_gh: bool | None = False
            v9_str = "KILLED_GHOST"
        elif fc > 0.0 and mc > 0.0:
            g1_gh = True
            v9_str = "UNEXPECTED_PASS"
        else:
            g1_gh = None
            v9_str = "INCONCLUSIVE_CONTROL"
    else:
        g1_gh, v9_str = None, "INCONCLUSIVE_CONTROL"
    add_row(
        "Kill_Ghost_NegativeF_Gravity",
        g1_gh,
        None,
        False if v9_str == "KILLED_GHOST" else None,
        None,
        None,
        None,
        v9_str,
        "Analytical wrong-sign induced gravity stiffness (F < 0, M_5^3 < 0) giving a tensor ghost." if v9_str == "KILLED_GHOST" else f"Control verdict: {v9_str}.",
    )

    # Row 10: Kill_Unwarped_Flat5D_NoRS2
    k_fl = controls.get("Kill_Unwarped_Flat5D_NoRS2")
    if isinstance(k_fl, dict) and _is_exact_bool(k_fl.get("warped")) and _is_real_number(k_fl.get("gamma_ir_1000")):
        if (k_fl["warped"] is False) and abs(float(k_fl["gamma_ir_1000"]) - 0.5) < 1e-6:
            g4_fl: bool | None = False
            v10_str = "KILLED_NO_4D_GR"
        elif k_fl["warped"] is True and float(k_fl["gamma_ir_1000"]) > 0.9999:
            g4_fl = True
            v10_str = "UNEXPECTED_PASS"
        else:
            g4_fl = None
            v10_str = "INCONCLUSIVE_CONTROL"
    else:
        g4_fl, v10_str = None, "INCONCLUSIVE_CONTROL"
    add_row(
        "Kill_Unwarped_Flat5D_NoRS2",
        False if v10_str == "KILLED_NO_4D_GR" else None,
        True if v10_str == "KILLED_NO_4D_GR" else None,
        None,
        g4_fl,
        None,
        None,
        v10_str,
        "Unwarped flat 5D bulk locks gamma_PPN = 0.500 across all radii and fails 4D GR crossover." if v10_str == "KILLED_NO_4D_GR" else f"Control verdict: {v10_str}.",
    )

    n_controls_killed = sum(1 for r in rows[5:] if str(r["verdict"]).startswith("KILLED_"))
    primary_v2b_ok = (
        rows[0]["verdict"] == "VIABLE_ZERO_LAM5_ZERO_C4_ZERO_EPS"
        and rows[1]["verdict"] == "VIABLE_ZERO_LAM5_ZERO_C4"
    )
    return {
        "rows": rows,
        "n_rows": len(rows),
        "n_controls_killed": int(n_controls_killed),
        "n_controls_total": 5,
        "primary_v2b_cleared": bool(primary_v2b_ok),
        "all_controls_killed": bool(n_controls_killed == 5),
        "graph_5d_sign_verified": bool(graph_ok),
    }


@functools.lru_cache(maxsize=64)
def _v2b_zero_eps_asym_vacua_cached(asym_ratio: float, par_ac: float) -> tuple[float, float, float | None, float | None, float | None, float | None]:
    """Cached exact action reconstruction for v2b_zero_eps_asym_curve core curvature and bulk vacua."""
    ms_ac = _make_v2b_model(eta_b=0.08, asym_ratio=asym_ratio, M50_cubed=M50_V2B_TOTAL, eps_core_red=0.0)
    K0_ac = float(ms_ac["K_derivs"](np.array([0.0]), par_ac)[2][0])
    eps_fd_ac = 1e-6
    d2U_ac = float(
        (ms_ac["UE_derivs"](np.array([+eps_fd_ac]), par_ac)[1][0] - ms_ac["UE_derivs"](np.array([-eps_fd_ac]), par_ac)[1][0])
        / (2.0 * eps_fd_ac)
    )
    m0_sq_exp = d2U_ac / K0_ac

    def _find_ac_min(s_center: float, s_lo: float, s_hi: float) -> float | None:
        g_s = np.linspace(s_lo, s_hi, 81)
        v_s = ms_ac["UE_derivs"](g_s, par_ac)[1]
        best_r: float | None = None
        for i_g in range(len(g_s) - 1):
            if v_s[i_g] <= 0.0 and v_s[i_g + 1] >= 0.0:
                r_cand = float(
                    spo.brentq(
                        lambda sv: float(ms_ac["UE_derivs"](np.array([sv]), par_ac)[1][0]),
                        float(g_s[i_g]),
                        float(g_s[i_g + 1]),
                        xtol=1e-12,
                    )
                )
                if best_r is None or abs(r_cand - s_center) < abs(best_r - s_center):
                    best_r = r_cand
        return best_r

    r_m_ac = _find_ac_min(-SB, -1.6 * SB, -0.55 * SB)
    r_p_ac = _find_ac_min(+SB, +0.55 * SB, +1.6 * SB)
    um_ac = float(ms_ac["UE_derivs"](np.array([r_m_ac]), par_ac)[0][0]) if r_m_ac is not None else None
    up_ac = float(ms_ac["UE_derivs"](np.array([r_p_ac]), par_ac)[0][0]) if r_p_ac is not None else None
    return K0_ac, m0_sq_exp, r_m_ac, r_p_ac, um_ac, up_ac


def _validate_evidence_integrity(
    upstream: Any,
    p54a: Any,
    p54b: Any,
    p54c: Any,
    open_seams: Any,
    species_convention: Any,
) -> tuple[bool, list[str]]:
    """
    Validate internal mathematical consistency, physical domains, canonical preparations,
    cross-field identities (endpoint & core Hamiltonians, sum/diff rules, V1 flux balance,
    asymmetric RS2 quadrature, 5D graph reconstruction), and type-strict matrix equality
    WITHOUT coupling evidence validity to physical pass/fail outcomes.
    """
    errs: list[str] = []

    if not isinstance(open_seams, list) or tuple(open_seams) != CANONICAL_OPEN_SEAMS:
        errs.append("open_seams_mismatch")
    if species_convention != CANONICAL_SPECIES_CONVENTION:
        errs.append("species_convention_mismatch")

    # 1. Upstream provenance & pinned scalar checks (R1 M5)
    if not isinstance(upstream, dict):
        errs.append("upstream_not_dict")
    else:
        for req_k in ("all_verified", "stage_c", "probe48", "probe53"):
            if req_k not in upstream:
                errs.append(f"upstream_missing_{req_k}")
        if not _is_exact_bool(upstream.get("all_verified")):
            errs.append("upstream_all_verified_not_bool")
        sc = upstream.get("stage_c")
        if isinstance(sc, dict):
            if sc.get("file_sha256") != STAGE_C_FILE_SHA256 or sc.get("payload_sha256") != STAGE_C_PAYLOAD_SHA256:
                errs.append("upstream_stage_c_digest_mismatch")
            if not (
                _floats_match(sc.get("arch2_H"), STAGE_C_ARCH2_H, rtol=1e-12)
                and _floats_match(sc.get("arch2_kAds"), STAGE_C_ARCH2_KADS, rtol=1e-10)
                and _floats_match(sc.get("arch2_lAdS_over_H"), (1.0 / STAGE_C_ARCH2_KADS) / STAGE_C_ARCH2_H, rtol=1e-9)
                and _floats_match(sc.get("stageA_m5PhysCubed"), M50_STAGE_A_BULK_ONLY, rtol=1e-10)
                and _floats_match(sc.get("stageA_hGradEPhys"), STAGE_C_STAGEA_HGRADE, rtol=1e-10)
                and _floats_match(sc.get("stageA_kAdsPhys"), STAGE_C_STAGEA_KADS, rtol=1e-10)
                and _floats_match(sc.get("stageA_lAdS_over_H"), (1.0 / STAGE_C_STAGEA_KADS) / STAGE_C_STAGEA_HGRADE, rtol=1e-9)
            ):
                errs.append("upstream_stage_c_scalars_mismatch")
            if sc.get("verified") is not True:
                errs.append("upstream_stage_c_not_verified")
        else:
            errs.append("upstream_stage_c_not_dict")

        p48 = upstream.get("probe48")
        if isinstance(p48, dict):
            if p48.get("file_sha256") != PROBE48_FILE_SHA256 or p48.get("payload_sha256") != PROBE48_PAYLOAD_SHA256:
                errs.append("upstream_probe48_digest_mismatch")
            if not (
                _floats_match(p48.get("M53_ratio_minus_over_plus"), PROBE48_M53_RATIO, rtol=1e-10)
                and _floats_match(p48.get("k_plus_over_k_minus_JordanBal"), PROBE48_K_RATIO_JOR, rtol=1e-10)
                and _floats_match(p48.get("thin_kink_photon_rms_mass_split"), PROBE48_THIN_KINK_RMS, rtol=1e-10)
            ):
                errs.append("upstream_probe48_scalars_mismatch")
            if p48.get("verified") is not True:
                errs.append("upstream_probe48_not_verified")
        else:
            errs.append("upstream_probe48_not_dict")

        p53 = upstream.get("probe53")
        if isinstance(p53, dict):
            if p53.get("file_sha256") != PROBE53_FILE_SHA256 or p53.get("payload_sha256") != PROBE53_PAYLOAD_SHA256:
                errs.append("upstream_probe53_digest_mismatch")
            if p53.get("verified") is not True:
                errs.append("upstream_probe53_not_verified")
        else:
            errs.append("upstream_probe53_not_dict")

        if upstream.get("all_verified") is not True:
            errs.append("upstream_not_all_verified")

    # 2. P54A checks
    expected_proof_keys = (
        "T1_SharedRegulator_Jp_VacuumSign_And_2to1_GravityWeight",
        "T2_Raw125Christoffel_5D_JordanToEinstein_And_HamConservation",
        "T3_Asymmetric_5D_Localization_SumRule_FlatDeriv_V2A_And_V1_C4",
        "T4_LocalCoreCrossing_Obstruction_And_FrictionAsymTrajectory",
        "T5_NonCanonical_JordanToEinstein_FixedLam5_SL_PureGaugeZeroMode",
        "T6_AlignedZ4_QuarticWeight_CovariantModes_OF4_And_AsymRS2Bessel",
    )
    if not isinstance(p54a, dict):
        errs.append("p54a_not_dict")
    else:
        proofs = p54a.get("proofs")
        if not isinstance(proofs, dict) or set(proofs.keys()) != set(expected_proof_keys):
            errs.append("p54a_proof_keys_invalid")
        else:
            if not all(_is_exact_bool(proofs[k]) for k in expected_proof_keys):
                errs.append("p54a_proof_values_not_bool")
            else:
                n_pass = sum(1 for k in expected_proof_keys if proofs[k])
                if not (_is_exact_int(p54a.get("n_passed")) and p54a["n_passed"] == n_pass):
                    errs.append("p54a_n_passed_inconsistent")
                if not (_is_exact_int(p54a.get("n_total")) and p54a["n_total"] == len(expected_proof_keys)):
                    errs.append("p54a_n_total_inconsistent")
                if p54a.get("all_passed") is not (n_pass == len(expected_proof_keys)):
                    errs.append("p54a_all_passed_inconsistent")
        er = p54a.get("exact_ratios")
        if not isinstance(er, dict):
            errs.append("p54a_exact_ratios_missing")
        else:
            if not (
                _floats_match(er.get("extreme_decoupled_M53_ratio"), 2.0, rtol=1e-12)
                and _floats_match(er.get("pure_scalar_cG_over_cF"), 1.0 / 7.0, rtol=1e-12)
                and _floats_match(er.get("pure_dirac_cG_over_cF"), 7.0 / 4.0, rtol=1e-12)
                and _floats_match(er.get("balanced_core_cG_over_cF"), 1.0, rtol=1e-12)
            ):
                errs.append("p54a_exact_ratios_corrupted")
        if not (_is_real_number(p54a.get("runtime_s")) and float(p54a["runtime_s"]) >= 0.0):
            errs.append("p54a_runtime_invalid")

    # 3. P54B checks
    if not isinstance(p54b, dict):
        errs.append("p54b_not_dict")
    else:
        for req_sec in ("contenders", "scale_naturalness_scan", "v2b_zero_eps_asym_curve", "rs2_flatness_audit", "graph_5d_crosscheck", "controls", "runtime_s"):
            if req_sec not in p54b:
                errs.append(f"p54b_missing_{req_sec}")
        if not (_is_real_number(p54b.get("runtime_s")) and float(p54b["runtime_s"]) >= 0.0):
            errs.append("p54b_runtime_invalid")

        # 3a. Contenders structural, physical-domain, and cross-field algebraic validation (R1 C2, H6, M5, M8)
        contenders = p54b.get("contenders")
        expected_contenders = (
            "V2B_ZeroEps_AsymLocked",
            "V2B_Arch2Match_ZeroLam5_ZeroC4",
            "V1_OppositeSides_C4JordanBal",
            "V1_OppositeSides_C4EinBal",
            "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4",
        )
        if not isinstance(contenders, dict) or set(contenders.keys()) != set(expected_contenders):
            errs.append("p54b_contenders_keys_invalid")
        else:
            for cname in expected_contenders:
                c = contenders.get(cname)
                if not isinstance(c, dict):
                    errs.append(f"{cname}_not_dict")
                    continue
                if c.get("name") != cname:
                    errs.append(f"{cname}_name_mismatch")
                for ck in (
                    "bare_Lam5_red", "c4_flux_jump_red", "eps_core_red",
                    "bvp_coarse", "bvp_fine", "bvp_box2",
                    "sl_coarse", "sl_fine", "sl_ext",
                    "modes_coarse", "modes_fine", "modes_box2",
                    "rs2_crossover", "convergence",
                ):
                    if ck not in c:
                        errs.append(f"{cname}_missing_{ck}")
                scalar_flags_ok = all(k in c and _is_real_number(c[k]) for k in ("bare_Lam5_red", "c4_flux_jump_red", "eps_core_red"))
                if not scalar_flags_ok:
                    errs.append(f"{cname}_scalar_flags_invalid")

                # Reconstruct the canonical effective-action model bound to this contender (R2-C1)
                spec_c = CANONICAL_CONTENDER_SPECS[cname]
                m_rec_c: dict[str, Any] | None = None
                if scalar_flags_ok:
                    eps_c = float(c["eps_core_red"])
                    if eps_c < 0.0:
                        errs.append(f"{cname}_eps_core_negative")
                    else:
                        if spec_c["kind"] == "v2b":
                            m_rec_c = _make_v2b_model(
                                eta_b=spec_c["eta_b"],
                                asym_ratio=spec_c["asym_ratio"],
                                M50_cubed=spec_c["M50_cubed"],
                                eps_core_red=eps_c,
                            )
                        else:
                            m_rec_c = _make_v1_model(
                                eta_asym=spec_c["eta_asym"],
                                M50_cubed=spec_c["M50_cubed"],
                                eps_core_red=eps_c,
                                einstein_bal=spec_c["einstein_bal"],
                            )

                bvp_ok_all = True
                for btag in ("bvp_coarse", "bvp_fine", "bvp_box2"):
                    b = c.get(btag)
                    if not isinstance(b, dict):
                        errs.append(f"{cname}_{btag}_not_dict")
                        bvp_ok_all = False
                        continue
                    b_req_floats = (
                        "L_red", "M50_cubed", "eq_param", "s_min", "s_pls", "UE_min", "UE_pls",
                        "beta_min", "beta_pls", "K_at_0", "UE_at_0",
                        "F_minus", "F_plus", "F_minus_over_F_plus", "min_F", "min_K",
                        "k_minus", "k_plus", "k_avg", "sig_wall",
                        "H_grad_red", "H_grad_phys", "ham_rel_max",
                        "A_prime_at_0", "s_prime_at_0", "w_warp_peak", "wall_stress_centroid",
                        "Mpl4_geom_box", "sum_rule_rel_err", "diff_rule_rel_err",
                    )
                    if not _is_exact_bool(b.get("converged")) or not _is_exact_int(b.get("n_half")) or b["n_half"] < 21:
                        errs.append(f"{cname}_{btag}_meta_invalid")
                        bvp_ok_all = False
                        continue
                    if not all(k in b and _is_real_number(b[k]) for k in b_req_floats):
                        errs.append(f"{cname}_{btag}_floats_invalid")
                        bvp_ok_all = False
                        continue
                    for opt_k in ("k_eff_harmonic", "k_plus_over_k_minus", "l_AdS_over_H", "Mpl4_geom_tot", "Mpl4_phys_sq_tot"):
                        if opt_k not in b:
                            errs.append(f"{cname}_{btag}_missing_{opt_k}")
                            bvp_ok_all = False
                    if not bvp_ok_all:
                        continue

                    L_b = float(b["L_red"])
                    M50_b = float(b["M50_cubed"])
                    par_b = float(b["eq_param"])
                    km_b = float(b["k_minus"])
                    kp_b = float(b["k_plus"])
                    ka_b = float(b["k_avg"])
                    sig_b = float(b["sig_wall"])
                    ue_m = float(b["UE_min"])
                    ue_p = float(b["UE_pls"])
                    H_b = float(b["H_grad_red"])

                    # Unconditional positive physical and geometric domain bounds (R1 C2, R2 C1, R3 C1, R3 M2, R3 M3)
                    s_min_b = float(b["s_min"])
                    s_pls_b = float(b["s_pls"])
                    ap0_b = float(b["A_prime_at_0"])
                    wpk_b = float(b["w_warp_peak"])
                    if not (
                        L_b > 0.0
                        and _floats_match(M50_b, spec_c["M50_cubed"], rtol=1e-9)
                        and 0.0 < par_b < 1e3
                        and float(b["F_minus"]) > 0.0
                        and float(b["F_plus"]) > 0.0
                        and 0.0 < float(b["min_F"]) <= min(float(b["F_minus"]), float(b["F_plus"])) * (1.0 + 1e-9)
                        and float(b["K_at_0"]) > 0.0
                        and 0.0 < float(b["min_K"]) <= float(b["K_at_0"]) * (1.0 + 1e-9)
                        and sig_b > 0.0
                        and 0.0 < H_b <= 2.0 * L_b
                        and 0.0 < float(b["Mpl4_geom_box"]) <= 2.0 * L_b * (1.0 + 1e-9)
                        and -L_b <= wpk_b <= L_b
                        and -L_b < float(b["wall_stress_centroid"]) < L_b
                        and -10.0 < s_min_b < 0.0 < s_pls_b < 10.0
                        and float(b["beta_min"]) > 0.0
                        and float(b["beta_pls"]) > 0.0
                        and float(b["ham_rel_max"]) >= 0.0
                    ):
                        errs.append(f"{cname}_{btag}_domain_invalid")
                        bvp_ok_all = False
                        continue

                    # Concavity slope ordering (-k_+ <= A'(0) <= k_-) and warp-peak geometry (R3-C1 & R3-M2)
                    if not (-kp_b - 1e-9 <= ap0_b <= km_b + 1e-9):
                        errs.append(f"{cname}_{btag}_concavity_slope_ordering_invalid")
                        bvp_ok_all = False
                        continue
                    if km_b > 0.0 and kp_b > 0.0:
                        if not (-L_b < wpk_b < L_b):
                            errs.append(f"{cname}_{btag}_localized_warp_peak_not_interior")
                            bvp_ok_all = False
                            continue
                        if (ap0_b > 1e-9 and wpk_b < -1e-9) or (ap0_b < -1e-9 and wpk_b > 1e-9):
                            errs.append(f"{cname}_{btag}_warp_peak_wrong_side_for_slope")
                            bvp_ok_all = False
                            continue
                    elif kp_b < 0.0 and km_b > 0.0:
                        if not _floats_match(wpk_b, +L_b, rtol=1e-9):
                            errs.append(f"{cname}_{btag}_deloc_right_warp_peak_expected_plus_L")
                            bvp_ok_all = False
                            continue
                    elif km_b < 0.0 and kp_b > 0.0:
                        if not _floats_match(wpk_b, -L_b, rtol=1e-9):
                            errs.append(f"{cname}_{btag}_deloc_left_warp_peak_expected_minus_L")
                            bvp_ok_all = False
                            continue

                    # Independent effective-action reconstruction at core and solved vacua + beta_+- reconstruction (R2-C1 & R3-H2)
                    if m_rec_c is not None:
                        s_pts = np.array([s_min_b, 0.0, s_pls_b], dtype=float)
                        F_rec, _, K_rec, _ = m_rec_c["K_derivs"](s_pts, par_b)
                        UE_rec, dUE_rec = m_rec_c["UE_derivs"](s_pts, par_b)
                        eps_fd_v = 1e-6
                        d2UE_m_rec = float(
                            (m_rec_c["UE_derivs"](np.array([s_min_b + eps_fd_v]), par_b)[1][0] - m_rec_c["UE_derivs"](np.array([s_min_b - eps_fd_v]), par_b)[1][0])
                            / (2.0 * eps_fd_v)
                        )
                        d2UE_p_rec = float(
                            (m_rec_c["UE_derivs"](np.array([s_pls_b + eps_fd_v]), par_b)[1][0] - m_rec_c["UE_derivs"](np.array([s_pls_b - eps_fd_v]), par_b)[1][0])
                            / (2.0 * eps_fd_v)
                        )
                        beta_m_rec = float(-2.0 * km_b + math.sqrt(4.0 * (km_b ** 2) + max(d2UE_m_rec / float(K_rec[0]), 1e-12)))
                        beta_p_rec = float(-2.0 * kp_b + math.sqrt(4.0 * (kp_b ** 2) + max(d2UE_p_rec / float(K_rec[2]), 1e-12)))
                        if not (
                            _floats_match(b["F_minus"], float(F_rec[0]), rtol=1e-6)
                            and _floats_match(b["F_plus"], float(F_rec[2]), rtol=1e-6)
                            and _floats_match(b["K_at_0"], float(K_rec[1]), rtol=1e-6)
                            and _floats_match(b["UE_at_0"], float(UE_rec[1]), rtol=1e-6, atol=1e-12)
                            and _floats_match(ue_m, float(UE_rec[0]), rtol=1e-5, atol=1e-12)
                            and _floats_match(ue_p, float(UE_rec[2]), rtol=1e-5, atol=1e-12)
                            and abs(float(dUE_rec[0])) < 1e-5
                            and abs(float(dUE_rec[2])) < 1e-5
                            and _floats_match(b["beta_min"], beta_m_rec, rtol=1e-4)
                            and _floats_match(b["beta_pls"], beta_p_rec, rtol=1e-4)
                        ):
                            errs.append(f"{cname}_{btag}_action_reconstruction_mismatch")
                            bvp_ok_all = False
                            continue

                    if not _floats_match(b["F_minus_over_F_plus"], float(b["F_minus"]) / float(b["F_plus"]), rtol=1e-9):
                        errs.append(f"{cname}_{btag}_F_ratio_inconsistent")
                    if not _floats_match(ka_b, 0.5 * (km_b + kp_b), rtol=1e-9, atol=1e-15):
                        errs.append(f"{cname}_{btag}_k_avg_inconsistent")
                    if abs(km_b) > 1e-30:
                        if not _floats_match(b["k_plus_over_k_minus"], kp_b / km_b, rtol=1e-9, atol=1e-15):
                            errs.append(f"{cname}_{btag}_k_ratio_inconsistent")
                    elif b["k_plus_over_k_minus"] is not None:
                        errs.append(f"{cname}_{btag}_k_ratio_expected_none")
                    if not _floats_match(b["H_grad_phys"], H_b * SCALE_W_PHYS, rtol=1e-9):
                        errs.append(f"{cname}_{btag}_H_phys_inconsistent")
                    if km_b > 1e-30 and kp_b > 1e-30:
                        ka_pos = 0.5 * (km_b + kp_b)
                        if not _floats_match(b["l_AdS_over_H"], (1.0 / ka_pos) / H_b, rtol=1e-9):
                            errs.append(f"{cname}_{btag}_l_over_H_inconsistent")
                    elif b["l_AdS_over_H"] is not None:
                        errs.append(f"{cname}_{btag}_l_over_H_expected_none")

                    # Unconditional asymptotic endpoint Hamiltonians (6 M50 k^2 == -U_E(s_+-) holds for both signs of k, R2-M3)
                    if not (ue_m <= 0.0 and ue_p <= 0.0):
                        errs.append(f"{cname}_{btag}_vacuum_energy_positive")
                    else:
                        if not _floats_match(6.0 * M50_b * (km_b ** 2), -ue_m, rtol=1e-4, atol=1e-14):
                            errs.append(f"{cname}_{btag}_left_endpoint_ham_inconsistent")
                        if not _floats_match(6.0 * M50_b * (kp_b ** 2), -ue_p, rtol=1e-4, atol=1e-14):
                            errs.append(f"{cname}_{btag}_right_endpoint_ham_inconsistent")

                    # Exact localized vs delocalized endpoint consistency & concavity two-sided Planck bounds (R3-C1)
                    if km_b > 1e-30 and kp_b > 1e-30:
                        if not (ue_m < 0.0 and ue_p < 0.0):
                            errs.append(f"{cname}_{btag}_localized_vacuum_not_negative")
                        if not _floats_match(b["k_eff_harmonic"], (2.0 * km_b * kp_b) / (km_b + kp_b), rtol=1e-9):
                            errs.append(f"{cname}_{btag}_k_eff_inconsistent")
                        k_star_b = max(km_b, kp_b)
                        decay_lb = math.exp(-min(4.0 * L_b * k_star_b, 700.0))
                        box_lb = 2.0 * L_b * decay_lb * (1.0 - 1e-6)
                        tail_upper = (1.0 / (2.0 * km_b)) + (1.0 / (2.0 * kp_b))
                        tot_lb = decay_lb * (2.0 * L_b + tail_upper) * (1.0 - 1e-6)
                        if not (box_lb <= float(b["Mpl4_geom_box"]) <= 2.0 * L_b * (1.0 + 1e-9)):
                            errs.append(f"{cname}_{btag}_mpl4_box_concavity_bound_invalid")
                        if not (
                            _is_real_number(b["Mpl4_geom_tot"])
                            and _is_real_number(b["Mpl4_phys_sq_tot"])
                            and float(b["Mpl4_geom_tot"]) >= tot_lb
                            and float(b["Mpl4_geom_box"]) < float(b["Mpl4_geom_tot"]) <= float(b["Mpl4_geom_box"]) + tail_upper * (1.0 + 1e-6)
                            and _floats_match(b["Mpl4_phys_sq_tot"], M50_b * SCALE_W_PHYS * float(b["Mpl4_geom_tot"]), rtol=1e-9)
                        ):
                            errs.append(f"{cname}_{btag}_mpl4_tot_inconsistent")
                    else:
                        if not (b["Mpl4_geom_tot"] is None and b["Mpl4_phys_sq_tot"] is None and b["k_eff_harmonic"] is None):
                            errs.append(f"{cname}_{btag}_delocalized_expected_none")

                    # Exact core Hamiltonian consistency at w=0: 6 M50 A'(0)^2 - 0.5 K(0) s'(0)^2 + U_E(0) == 0 (R1 C2).
                    core_ham = 6.0 * M50_b * (float(b["A_prime_at_0"]) ** 2) - 0.5 * float(b["K_at_0"]) * (float(b["s_prime_at_0"]) ** 2) + float(b["UE_at_0"])
                    core_scale = max(6.0 * M50_b * (max(abs(km_b), abs(kp_b)) ** 2), 0.5 * float(b["K_at_0"]) * (float(b["s_prime_at_0"]) ** 2), 1e-12)
                    if abs(core_ham) > max(1e-5, 10.0 * float(b["ham_rel_max"])) * core_scale:
                        errs.append(f"{cname}_{btag}_core_hamiltonian_inconsistent")

                    # Signed localization sum and difference rules (no abs(UE) masking).
                    sr_rhs = sig_b / (3.0 * M50_b)
                    sr_err = abs((km_b + kp_b) - sr_rhs) / max(abs(sr_rhs), 1e-30)
                    if not _floats_match(b["sum_rule_rel_err"], sr_err, rtol=1e-6, atol=1e-14):
                        errs.append(f"{cname}_{btag}_sum_rule_err_inconsistent")
                    dr_rhs = ((-ue_m) - (-ue_p)) / (2.0 * sig_b)
                    dr_err = abs((km_b - kp_b) - dr_rhs) / max(abs(km_b + kp_b), 1e-30)
                    if not _floats_match(b["diff_rule_rel_err"], dr_err, rtol=1e-6, atol=1e-14):
                        errs.append(f"{cname}_{btag}_diff_rule_err_inconsistent")

                # Grid and box preparation ordering (R1 H6)
                if bvp_ok_all:
                    bf, bc, bb = c["bvp_fine"], c["bvp_coarse"], c["bvp_box2"]
                    if not (bf["n_half"] > bc["n_half"] and _floats_match(bf["L_red"], bc["L_red"], rtol=1e-12)):
                        errs.append(f"{cname}_grid_refinement_prep_invalid")
                    if not (bb["L_red"] > bf["L_red"]):
                        errs.append(f"{cname}_box_extension_prep_invalid")
                    dw_f = float(bf["L_red"]) / (bf["n_half"] - 1.0)
                    dw_b = float(bb["L_red"]) / (bb["n_half"] - 1.0)
                    if not _floats_match(dw_b, dw_f, rtol=2e-2):
                        errs.append(f"{cname}_box2_dw_not_matched_to_fine")

                # SL stability & domain extension validation (R1 H6, R2 H2, R3 H3: canonical grids, BVP interior bound, 3-level monotonicity)
                sl_ok_all = True
                L_sl_max = float(c["bvp_fine"]["L_red"]) if bvp_ok_all else 1e6
                sl_canon = {
                    "sl_coarse": (799, float(spec_c["sl_core_hw"])),
                    "sl_fine": (1599, float(spec_c["sl_core_hw"])),
                    "sl_ext": (1999, float(spec_c["sl_ext_hw"])),
                }
                for stag in ("sl_coarse", "sl_fine", "sl_ext"):
                    sl = c.get(stag)
                    exp_n_int, exp_hw = sl_canon[stag]
                    if not isinstance(sl, dict):
                        errs.append(f"{cname}_{stag}_not_dict")
                        sl_ok_all = False
                        continue
                    if not (_is_exact_int(sl.get("n_interior")) and sl["n_interior"] == exp_n_int):
                        errs.append(f"{cname}_{stag}_n_interior_invalid")
                        sl_ok_all = False
                    if not all(k in sl and _is_real_number(sl[k]) for k in ("sl_halfwidth_actual", "min_r2", "m0_sq", "m1_sq", "m2_sq", "gauge_mode_rel_res")):
                        errs.append(f"{cname}_{stag}_floats_invalid")
                        sl_ok_all = False
                    else:
                        if not (
                            0.0 < float(sl["sl_halfwidth_actual"]) < L_sl_max
                            and _floats_match(sl["sl_halfwidth_actual"], exp_hw, rtol=1e-9)
                            and float(sl["min_r2"]) > 0.0
                            and float(sl["gauge_mode_rel_res"]) >= 0.0
                        ):
                            errs.append(f"{cname}_{stag}_domain_invalid")
                            sl_ok_all = False
                        if not (float(sl["m0_sq"]) <= float(sl["m1_sq"]) + 1e-12 and float(sl["m1_sq"]) <= float(sl["m2_sq"]) + 1e-12):
                            errs.append(f"{cname}_{stag}_eigenvalue_order_invalid")
                            sl_ok_all = False
                if sl_ok_all:
                    if not (
                        c["sl_fine"]["n_interior"] > c["sl_coarse"]["n_interior"]
                        and _floats_match(c["sl_fine"]["sl_halfwidth_actual"], c["sl_coarse"]["sl_halfwidth_actual"], rtol=1e-9)
                        and c["sl_ext"]["sl_halfwidth_actual"] > c["sl_fine"]["sl_halfwidth_actual"]
                        and all(float(c["sl_ext"][mk]) <= float(c["sl_fine"][mk]) * (1.0 + 1e-4) for mk in ("m0_sq", "m1_sq", "m2_sq"))
                    ):
                        errs.append(f"{cname}_sl_prep_or_monotonicity_invalid")

                # Modes validation (R1 H6, R2 H1/H2, R3 H2/H3/M1: strict physical domains, interior support, operator bounds, Schwinger & TT bounds).
                modes_ok_all = True
                m_req = (
                    "tt_m0_sq", "ph_m0_sq", "W_gam_left_end", "W_gam_right_end",
                    "I_gam_box", "I_gam_tail", "I_gam_tot",
                    "mD0", "mD1", "dirac_res_LR", "dirac_res_RL",
                    "dirac_edge_weight_L", "dirac_edge_weight_R",
                    "dirac_smoothness_L", "dirac_smoothness_R",
                    "wL_mean", "wR_mean",
                    "QL_over_QR", "GL_over_GR", "G_TT_LL_over_RR_p1e6_IR",
                    "G_TT_LL_over_RR_p0p25_UV", "delta_G_TT_UV", "eAL_over_eAR",
                    "core_flat_frac_0p1", "photon_rms_x_split",
                    "cG_over_cF_quartic_proj", "cG_over_cF_quartic_abs_dev", "cG_over_cF_quad_diag",
                )
                for mtag, btag in (("modes_coarse", "bvp_coarse"), ("modes_fine", "bvp_fine"), ("modes_box2", "bvp_box2")):
                    md = c.get(mtag)
                    if not isinstance(md, dict) or not all(k in md and _is_real_number(md[k]) for k in m_req):
                        errs.append(f"{cname}_{mtag}_invalid")
                        modes_ok_all = False
                        continue
                    L_chk = float(c[btag]["L_red"]) if bvp_ok_all else 1e6
                    tail_ok = True
                    w_int_lim = L_chk
                    mD1_ub = 1e6
                    tt_uv_ok = True
                    tt_ir_ok = True
                    if bvp_ok_all:
                        bm_ref = c[btag]
                        dw_m = float(bm_ref["L_red"]) / (bm_ref["n_half"] - 1.0)
                        w_int_lim = float(bm_ref["L_red"]) - dw_m + 1e-12
                        mD1_ub = (
                            (8.0 / (6.0 * dw_m))
                            + (2.0 / (12.0 * dw_m))
                            + DIRAC_MB * (float(bm_ref["min_F"]) ** (-1.0 / 3.0))
                            + 2.0 * DIRAC_WILSON_R
                        ) * (1.0 + 1e-6)
                        exp_tail = (
                            float(md["W_gam_left_end"]) / (2.0 * max(float(bm_ref["beta_min"]), 1e-12))
                            + float(md["W_gam_right_end"]) / (2.0 * max(float(bm_ref["beta_pls"]), 1e-12))
                        )
                        tail_ok = _floats_match(md["I_gam_tail"], exp_tail, rtol=1e-9, atol=1e-35)
                        if float(bm_ref["k_minus"]) > 0.0 and float(bm_ref["k_plus"]) > 0.0:
                            k_st = max(float(bm_ref["k_minus"]), float(bm_ref["k_plus"]))
                            n_tot = 2 * bm_ref["n_half"] - 1
                            e_min_w = math.exp(-min(4.0 * float(bm_ref["L_red"]) * k_st, 700.0))
                            kap_uv = n_tot * (4.0 / (dw_m ** 2) + TT_UV_P_RED ** 2) / ((TT_UV_P_RED ** 2) * e_min_w)
                            kap_ir = n_tot * (4.0 / (dw_m ** 2) + 1e-12) / (1e-12 * e_min_w)
                            g_uv_v = float(md["G_TT_LL_over_RR_p0p25_UV"])
                            g_ir_v = float(md["G_TT_LL_over_RR_p1e6_IR"])
                            tt_uv_ok = (1.0 / kap_uv) <= g_uv_v <= kap_uv
                            tt_ir_ok = (1.0 / kap_ir) <= g_ir_v <= kap_ir
                    # Exact Schwinger algebraic bounds [1/7, 7/4] + V2B sign-definite bound <= 1 (x_F >= x_B on [s_min, s_pls])
                    q4_v = float(md["cG_over_cF_quartic_proj"])
                    qd_v = float(md["cG_over_cF_quad_diag"])
                    schw_hi = (1.0 + 1e-12) if spec_c["kind"] == "v2b" else (7.0 / 4.0 + 1e-12)
                    schw_ok = ((1.0 / 7.0 - 1e-12) <= q4_v <= schw_hi) and ((1.0 / 7.0 - 1e-12) <= qd_v <= schw_hi)
                    if not (
                        float(md["W_gam_left_end"]) >= 0.0
                        and float(md["W_gam_right_end"]) >= 0.0
                        and float(md["I_gam_box"]) > 0.0
                        and float(md["I_gam_tail"]) >= 0.0
                        and tail_ok
                        and _floats_match(md["I_gam_tot"], float(md["I_gam_box"]) + float(md["I_gam_tail"]), rtol=1e-10)
                        and 0.0 < float(md["mD0"]) < float(md["mD1"]) <= mD1_ub
                        and float(md["dirac_res_LR"]) >= 0.0
                        and float(md["dirac_res_RL"]) >= 0.0
                        and 0.0 <= float(md["dirac_edge_weight_L"]) <= 1.0 + 1e-9
                        and 0.0 <= float(md["dirac_edge_weight_R"]) <= 1.0 + 1e-9
                        and 0.0 <= float(md["dirac_smoothness_L"]) <= 2.0 + 1e-9
                        and 0.0 <= float(md["dirac_smoothness_R"]) <= 2.0 + 1e-9
                        and -w_int_lim <= float(md["wL_mean"]) <= w_int_lim
                        and -w_int_lim <= float(md["wR_mean"]) <= w_int_lim
                        and float(md["QL_over_QR"]) > 0.0
                        and float(md["GL_over_GR"]) > 0.0
                        and float(md["eAL_over_eAR"]) > 0.0
                        and float(md["G_TT_LL_over_RR_p1e6_IR"]) > 0.0
                        and float(md["G_TT_LL_over_RR_p0p25_UV"]) > 0.0
                        and tt_uv_ok
                        and tt_ir_ok
                        and _floats_match(md["delta_G_TT_UV"], float(md["G_TT_LL_over_RR_p0p25_UV"]) - 1.0, rtol=1e-9, atol=1e-15)
                        and 0.0 <= float(md["core_flat_frac_0p1"]) <= 1.0
                        and float(md["photon_rms_x_split"]) >= 0.0
                        and schw_ok
                        and _floats_match(md["cG_over_cF_quartic_abs_dev"], abs(q4_v - 1.0), rtol=1e-9, atol=1e-15)
                    ):
                        errs.append(f"{cname}_{mtag}_domain_or_identity_invalid")
                        modes_ok_all = False

                # Asymmetric RS2 crossover validation (R1 H5, H6, M6, M8 & R2 M5: all fields including surrogate_scope & quadrature_s_max).
                rs2 = c.get("rs2_crossover")
                bvp_is_loc = bool(bvp_ok_all and float(c["bvp_fine"]["k_minus"]) > 0.0 and float(c["bvp_fine"]["k_plus"]) > 0.0)
                if (
                    not isinstance(rs2, dict)
                    or not _is_exact_bool(rs2.get("warped"))
                    or not isinstance(rs2.get("radii"), list)
                    or not _floats_match(rs2.get("quadrature_s_max"), RS2_QUADRATURE_S_MAX, rtol=1e-12)
                ):
                    errs.append(f"{cname}_rs2_structure_invalid")
                elif bvp_ok_all and not bvp_is_loc:
                    if not (
                        rs2.get("surrogate_scope") == "delocalized_no_4d_rs2_crossover"
                        and rs2.get("warped") is False
                        and _is_real_number(rs2.get("k_minus"))
                        and _is_real_number(rs2.get("k_plus"))
                        and _floats_match(rs2["k_minus"], c["bvp_fine"]["k_minus"], rtol=1e-9, atol=1e-15)
                        and _floats_match(rs2["k_plus"], c["bvp_fine"]["k_plus"], rtol=1e-9, atol=1e-15)
                        and rs2.get("k_eff") is None
                        and rs2.get("l_eff") is None
                        and rs2.get("gamma_uv_0p01") is None
                        and rs2.get("gamma_mid_1p0") is None
                        and rs2.get("gamma_ir_1000") is None
                        and rs2["radii"] == []
                    ):
                        errs.append(f"{cname}_rs2_delocalized_inconsistent")
                elif len(rs2["radii"]) != len(RS2_CANONICAL_RATIOS):
                    errs.append(f"{cname}_rs2_structure_invalid")
                else:
                    exp_scope = "asymmetric_two_sided_thin_wall_tensor_and_bending_surrogate" if rs2["warped"] else "unwarped_flat_5d_tensor_control"
                    if rs2.get("surrogate_scope") != exp_scope:
                        errs.append(f"{cname}_rs2_surrogate_scope_mismatch")
                    if not all(k in rs2 and _is_real_number(rs2[k]) and float(rs2[k]) > 0.0 for k in ("k_minus", "k_plus", "k_eff", "l_eff")):
                        errs.append(f"{cname}_rs2_k_params_invalid")
                    else:
                        km_r = float(rs2["k_minus"])
                        kp_r = float(rs2["k_plus"])
                        ke_r = float(rs2["k_eff"])
                        if bvp_ok_all:
                            if not (_floats_match(km_r, c["bvp_fine"]["k_minus"], rtol=1e-9) and _floats_match(kp_r, c["bvp_fine"]["k_plus"], rtol=1e-9)):
                                errs.append(f"{cname}_rs2_k_mismatch_bvp")
                        if not _floats_match(ke_r, (2.0 * km_r * kp_r) / (km_r + kp_r), rtol=1e-9):
                            errs.append(f"{cname}_rs2_k_eff_inconsistent")
                        if not _floats_match(rs2["l_eff"], 1.0 / ke_r, rtol=1e-9):
                            errs.append(f"{cname}_rs2_l_eff_inconsistent")
                        rs2_rows_ok = True
                        for idx_r, (rr_row, exp_ratio) in enumerate(zip(rs2["radii"], RS2_CANONICAL_RATIOS)):
                            if not isinstance(rr_row, dict) or not all(k in rr_row and _is_real_number(rr_row[k]) for k in ("r_over_l_eff", "r", "g4_term", "kk_term", "gamma_ppn")):
                                errs.append(f"{cname}_rs2_row_{idx_r}_invalid")
                                rs2_rows_ok = False
                                break
                            r_val = float(rr_row["r"])
                            if not (0.0 < r_val < 1e30) or not _floats_match(rr_row["r_over_l_eff"], exp_ratio, rtol=1e-9) or not _floats_match(r_val * ke_r, exp_ratio, rtol=1e-9):
                                errs.append(f"{cname}_rs2_row_{idx_r}_r_inconsistent")
                                rs2_rows_ok = False
                                break
                            g4_t = float(rr_row["g4_term"])
                            kk_t = float(rr_row["kk_term"])
                            if rs2["warped"]:
                                g4_exp = ke_r / (2.0 * math.pi * r_val)
                                if not _floats_match(g4_t, g4_exp, rtol=1e-9):
                                    errs.append(f"{cname}_rs2_row_{idx_r}_g4_inconsistent")
                                g5_t = g4_t + kk_t
                                phi_t = -(4.0 / 3.0) * g5_t + (1.0 / 3.0) * g4_t
                                psi_t = -(2.0 / 3.0) * g5_t - (1.0 / 3.0) * g4_t
                                if phi_t == 0.0 or not _floats_match(rr_row["gamma_ppn"], psi_t / phi_t, rtol=1e-9):
                                    errs.append(f"{cname}_rs2_row_{idx_r}_gamma_inconsistent")
                                kk_exact = _asym_rs2_kk_terms_cached(km_r, kp_r, (r_val,))[0][1]
                                if not _floats_match(kk_t, kk_exact, rtol=1e-7):
                                    errs.append(f"{cname}_rs2_row_{idx_r}_kk_recompute_mismatch")
                        if rs2_rows_ok:
                            if not _floats_match(rs2.get("gamma_uv_0p01"), rs2["radii"][0]["gamma_ppn"], rtol=1e-12):
                                errs.append(f"{cname}_rs2_uv_summary_mismatch")
                            if not _floats_match(rs2.get("gamma_mid_1p0"), rs2["radii"][2]["gamma_ppn"], rtol=1e-12):
                                errs.append(f"{cname}_rs2_mid_summary_mismatch")
                            if not _floats_match(rs2.get("gamma_ir_1000"), rs2["radii"][-1]["gamma_ppn"], rtol=1e-12):
                                errs.append(f"{cname}_rs2_ir_summary_mismatch")

                # Convergence cross-field checks (R1 H6, R2 H1, R2 M5)
                cv = c.get("convergence")
                cv_floats = (
                    "H_grid_rel_diff", "H_box_rel_diff", "sl_m0_grid_rel_diff", "sl_m0_ext_rel_diff",
                    "gauge_res_refinement_factor", "gauge_res_expected_o2_factor",
                    "delta_G_UV_grid_sig_rel_shift", "delta_G_UV_box_sig_rel_shift",
                    "dirac_mD0_grid_rel_diff", "dirac_mD0_box_rel_diff", "warp_sig_box_rel_shift",
                )
                cv_bools = ("delta_G_UV_same_sign_grid", "delta_G_UV_same_sign_box")
                if not isinstance(cv, dict) or not all(k in cv and _is_real_number(cv[k]) for k in cv_floats) or not all(k in cv and _is_exact_bool(cv[k]) for k in cv_bools) or ("Mpl4_tot_L2_over_L1" not in cv):
                    errs.append(f"{cname}_convergence_invalid")
                elif bvp_ok_all and sl_ok_all and modes_ok_all:
                    bf, bc, bb = c["bvp_fine"], c["bvp_coarse"], c["bvp_box2"]
                    sf, sc, se = c["sl_fine"], c["sl_coarse"], c["sl_ext"]
                    mc, mf, mb = c["modes_coarse"], c["modes_fine"], c["modes_box2"]
                    if _is_real_number(bf["Mpl4_geom_tot"]) and _is_real_number(bb["Mpl4_geom_tot"]) and float(bf["Mpl4_geom_tot"]) > 0.0 and float(bb["Mpl4_geom_tot"]) > 0.0:
                        if not _floats_match(cv["Mpl4_tot_L2_over_L1"], float(bb["Mpl4_geom_tot"]) / float(bf["Mpl4_geom_tot"]), rtol=1e-8):
                            errs.append(f"{cname}_conv_mpl4_inconsistent")
                    elif bf["Mpl4_geom_tot"] is None and bb["Mpl4_geom_tot"] is None:
                        if cv["Mpl4_tot_L2_over_L1"] is not None:
                            errs.append(f"{cname}_conv_mpl4_expected_none")
                    else:
                        errs.append(f"{cname}_conv_mpl4_type_invalid")
                    if not _floats_match(cv["H_grid_rel_diff"], abs(bf["H_grad_red"] - bc["H_grad_red"]) / max(abs(bf["H_grad_red"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_H_grid_inconsistent")
                    if not _floats_match(cv["H_box_rel_diff"], abs(bb["H_grad_red"] - bf["H_grad_red"]) / max(abs(bf["H_grad_red"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_H_box_inconsistent")
                    if not _floats_match(cv["sl_m0_grid_rel_diff"], abs(sf["m0_sq"] - sc["m0_sq"]) / max(abs(sf["m0_sq"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_sl_m0_inconsistent")
                    if not _floats_match(cv["sl_m0_ext_rel_diff"], abs(se["m0_sq"] - sf["m0_sq"]) / max(abs(sf["m0_sq"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_sl_ext_inconsistent")
                    if not _floats_match(cv["gauge_res_refinement_factor"], sc["gauge_mode_rel_res"] / max(sf["gauge_mode_rel_res"], 1e-30), rtol=1e-8):
                        errs.append(f"{cname}_conv_gauge_ref_inconsistent")
                    exp_o2 = ((sf["n_interior"] + 1.0) / (sc["n_interior"] + 1.0)) ** 2
                    if not _floats_match(cv["gauge_res_expected_o2_factor"], exp_o2, rtol=1e-9):
                        errs.append(f"{cname}_conv_o2_factor_inconsistent")
                    dG_c, dG_f, dG_b = mc["delta_G_TT_UV"], mf["delta_G_TT_UV"], mb["delta_G_TT_UV"]
                    s_den = max(abs(dG_f), 1e-12)
                    if not _floats_match(cv["delta_G_UV_grid_sig_rel_shift"], abs(dG_f - dG_c) / s_den, rtol=1e-8, atol=1e-14):
                        errs.append(f"{cname}_conv_dG_grid_inconsistent")
                    if not _floats_match(cv["delta_G_UV_box_sig_rel_shift"], abs(dG_b - dG_f) / s_den, rtol=1e-8, atol=1e-14):
                        errs.append(f"{cname}_conv_dG_box_inconsistent")
                    if cv["delta_G_UV_same_sign_grid"] is not (dG_f * dG_c > 0.0):
                        errs.append(f"{cname}_conv_dG_sign_grid_inconsistent")
                    if cv["delta_G_UV_same_sign_box"] is not (dG_f * dG_b > 0.0):
                        errs.append(f"{cname}_conv_dG_sign_box_inconsistent")
                    if not _floats_match(cv["dirac_mD0_grid_rel_diff"], abs(mf["mD0"] - mc["mD0"]) / max(abs(mf["mD0"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_mD0_grid_inconsistent")
                    if not _floats_match(cv["dirac_mD0_box_rel_diff"], abs(mb["mD0"] - mf["mD0"]) / max(abs(mf["mD0"]), 1e-30), rtol=1e-8, atol=1e-15):
                        errs.append(f"{cname}_conv_mD0_box_inconsistent")
                    ws_f = mf["eAL_over_eAR"] - 1.0
                    ws_b = mb["eAL_over_eAR"] - 1.0
                    if not _floats_match(cv["warp_sig_box_rel_shift"], abs(ws_b - ws_f) / max(abs(ws_f), 1e-12), rtol=1e-8, atol=1e-14):
                        errs.append(f"{cname}_conv_warp_sig_inconsistent")

                # Validate V1 flux audit directly against canonical V1 effective action (R1 H3, M5 & R2 H4)
                if cname.startswith("V1_"):
                    va = c.get("v1_flux_audit")
                    va_req = (
                        "V_odd_plus_red", "Delta_V_odd_red", "q_bg_sq_half_red", "q_jump_sq_half_red",
                        "q5_sq_diff_solved_vacua_red",
                        "min_q5_sq_half_on_solution", "q5_sq_half_at_s_min", "q5_sq_half_at_s_pls",
                        "Lam_J_red", "c4_over_LamJ_cancellation_ratio", "pred_k_plus_over_k_minus", "k_ratio_pred_rel_err",
                    )
                    if not isinstance(va, dict) or not _is_exact_bool(va.get("einstein_bal")) or not all(k in va and _is_real_number(va[k]) for k in va_req):
                        errs.append(f"{cname}_v1_flux_audit_invalid")
                    elif bvp_ok_all and scalar_flags_ok and m_rec_c is not None:
                        bf = c["bvp_fine"]
                        e_bal_exp = bool(spec_c["einstein_bal"])
                        Lam_b = float(bf["eq_param"])
                        if va["einstein_bal"] is not e_bal_exp:
                            errs.append(f"{cname}_v1_einstein_bal_mismatch")
                        if not _floats_match(va["V_odd_plus_red"], float(m_rec_c["V_odd_plus_red"]), rtol=1e-9):
                            errs.append(f"{cname}_v1_Vodd_action_mismatch")
                        if not _floats_match(va["Delta_V_odd_red"], float(m_rec_c["Delta_V_odd_red"]), rtol=1e-9):
                            errs.append(f"{cname}_v1_deltaV_inconsistent")
                        if not _floats_match(va["q_bg_sq_half_red"], float(m_rec_c["q_bg_sq_half_red"]), rtol=1e-9):
                            errs.append(f"{cname}_v1_qbg_action_mismatch")
                        if not _floats_match(va["Lam_J_red"], Lam_b, rtol=1e-9):
                            errs.append(f"{cname}_v1_LamJ_inconsistent")
                        r_f53_rec = float(m_rec_c["r_f53"])
                        exp_qj = float(m_rec_c["Delta_V_odd_red"]) if not e_bal_exp else (float(m_rec_c["Delta_V_odd_red"]) + Lam_b * (1.0 - r_f53_rec))
                        if not _floats_match(va["q_jump_sq_half_red"], exp_qj, rtol=1e-9):
                            errs.append(f"{cname}_v1_balance_law_inconsistent")
                        if not _floats_match(va["c4_over_LamJ_cancellation_ratio"], exp_qj / max(Lam_b, 1e-30), rtol=1e-8):
                            errs.append(f"{cname}_v1_cancel_ratio_inconsistent")
                        if not _floats_match(c["c4_flux_jump_red"], 2.0 * exp_qj, rtol=1e-9):
                            errs.append(f"{cname}_v1_c4_flux_inconsistent")
                        if not _floats_match(c["bare_Lam5_red"], -(float(m_rec_c["V_odd_plus_red"]) + float(m_rec_c["q_bg_sq_half_red"]) + Lam_b), rtol=1e-9):
                            errs.append(f"{cname}_v1_bare_lam5_inconsistent")
                        q5_min_rec = float(m_rec_c["q5_sq_half_profile"](np.array([float(bf["s_min"])]), Lam_b)[0][0])
                        q5_pls_rec = float(m_rec_c["q5_sq_half_profile"](np.array([float(bf["s_pls"])]), Lam_b)[0][0])
                        q5_sol_v = float(va["min_q5_sq_half_on_solution"])
                        if not (
                            _floats_match(va["q5_sq_half_at_s_min"], q5_min_rec, rtol=1e-9)
                            and _floats_match(va["q5_sq_half_at_s_pls"], q5_pls_rec, rtol=1e-9)
                            and _floats_match(va["q5_sq_diff_solved_vacua_red"], 2.0 * (q5_min_rec - q5_pls_rec), rtol=1e-9)
                            and q5_min_rec > q5_pls_rec > 0.0
                            and q5_sol_v > 0.0
                            and abs(q5_sol_v - q5_pls_rec) <= 1e-5
                        ):
                            errs.append(f"{cname}_v1_min_q5_inconsistent")
                        pred_k_exp = float((m_rec_c["Fm0"] / m_rec_c["Fp0"]) ** (5.0 / 6.0) if not e_bal_exp else 1.0)
                        if not _floats_match(va["pred_k_plus_over_k_minus"], pred_k_exp, rtol=1e-9):
                            errs.append(f"{cname}_v1_pred_k_ratio_mismatch")
                        elif _is_real_number(bf.get("k_plus_over_k_minus")):
                            exp_kerr = abs(float(bf["k_plus_over_k_minus"]) - pred_k_exp) / pred_k_exp
                            if not _floats_match(va["k_ratio_pred_rel_err"], exp_kerr, rtol=1e-7, atol=1e-14):
                                errs.append(f"{cname}_v1_k_ratio_err_mismatch")

        # 3b. Scale scan & asym curve & RS2 flatness audit (R1 M4, M5 & R2 H3, M5)
        s_scan = p54b.get("scale_naturalness_scan")
        if not isinstance(s_scan, list) or len(s_scan) != len(CANONICAL_SCALE_RATIOS):
            errs.append("scale_scan_len_invalid")
        else:
            for idx_s, (row_s, exp_rb) in enumerate(zip(s_scan, CANONICAL_SCALE_RATIOS)):
                if not isinstance(row_s, dict) or not _is_exact_bool(row_s.get("converged")):
                    errs.append(f"scale_scan_{idx_s}_invalid")
                    continue
                if not all(k in row_s and _is_real_number(row_s[k]) for k in ("finer_bulk_ratio", "M50_cubed", "Lam_slab_over_M5", "H_grad_red", "k_avg", "l_AdS_over_H", "delta_0_slab", "delta_0_bulk_equiv", "ham_rel_max")):
                    errs.append(f"scale_scan_{idx_s}_floats_invalid")
                    continue
                rb = float(row_s["finer_bulk_ratio"])
                m5_s = float(row_s["M50_cubed"])
                if not (rb > 0.0 and _floats_match(rb, exp_rb, rtol=1e-12) and m5_s > 0.0 and float(row_s["ham_rel_max"]) >= 0.0 and float(row_s["delta_0_slab"]) > 0.0):
                    errs.append(f"scale_scan_{idx_s}_domain_invalid")
                    continue
                m5_exp = (N_BULK_STAGE_A * (rb ** 3) + N_CW + N_SP) * LOOP_PREF * J52_0
                if not _floats_match(m5_s, m5_exp, rtol=1e-9):
                    errs.append(f"scale_scan_{idx_s}_m5_inconsistent")
                if not _floats_match(row_s["Lam_slab_over_M5"], m5_s ** (-1.0 / 3.0), rtol=1e-9):
                    errs.append(f"scale_scan_{idx_s}_lam_over_m5_inconsistent")
                if float(row_s["k_avg"]) <= 0.0 or not (0.0 < float(row_s["H_grad_red"]) <= 72.0) or not _floats_match(row_s["l_AdS_over_H"], (1.0 / float(row_s["k_avg"])) / float(row_s["H_grad_red"]), rtol=1e-9):
                    errs.append(f"scale_scan_{idx_s}_l_over_H_inconsistent")
                if not _floats_match(row_s["delta_0_bulk_equiv"], float(row_s["delta_0_slab"]) / (N_BULK_STAGE_A * (rb ** 5)), rtol=1e-9):
                    errs.append(f"scale_scan_{idx_s}_bulk_equiv_inconsistent")

        a_curve = p54b.get("v2b_zero_eps_asym_curve")
        if not isinstance(a_curve, list) or len(a_curve) != len(CANONICAL_ASYM_RATIOS):
            errs.append("asym_curve_len_invalid")
        else:
            for idx_a, (row_a, exp_asym) in enumerate(zip(a_curve, CANONICAL_ASYM_RATIOS)):
                if not isinstance(row_a, dict) or not _is_exact_bool(row_a.get("converged")) or not all(
                    k in row_a and _is_real_number(row_a[k])
                    for k in ("asym_ratio", "eq_param", "K_at_0", "m0_sq_core", "H_grad_red", "l_AdS_over_H", "A_prime_at_0", "s_prime_at_0", "ham_rel_max")
                ):
                    errs.append(f"asym_curve_{idx_a}_invalid")
                    continue
                if not (
                    _floats_match(row_a["asym_ratio"], exp_asym, rtol=1e-12)
                    and 0.0 < float(row_a["eq_param"]) < 1e3
                    and float(row_a["K_at_0"]) > 0.0
                    and float(row_a["m0_sq_core"]) > 0.0
                    and 0.0 < float(row_a["H_grad_red"]) <= 88.0
                    and float(row_a["l_AdS_over_H"]) > 0.0
                    and float(row_a["s_prime_at_0"]) >= 0.0
                    and float(row_a["ham_rel_max"]) >= 0.0
                ):
                    errs.append(f"asym_curve_{idx_a}_domain_invalid")
                    continue
                # Action-bound core + vacuum reconstruction, concavity slope ordering, l_AdS/H, and exact zero-eps core Hamiltonian (R2-H3 & R3-H1)
                par_ac = float(row_a["eq_param"])
                K0_ac, m0_sq_exp, r_m_ac, r_p_ac, um_ac, up_ac = _v2b_zero_eps_asym_vacua_cached(exp_asym, par_ac)
                if not (_floats_match(row_a["K_at_0"], K0_ac, rtol=1e-6) and _floats_match(row_a["m0_sq_core"], m0_sq_exp, rtol=1e-5)):
                    errs.append(f"asym_curve_{idx_a}_action_core_mismatch")
                if r_m_ac is None or r_p_ac is None or um_ac is None or up_ac is None:
                    errs.append(f"asym_curve_{idx_a}_vacua_not_found")
                elif not (um_ac < 0.0 and up_ac < 0.0):
                    errs.append(f"asym_curve_{idx_a}_vacua_not_negative")
                else:
                    km_ac = math.sqrt(-um_ac / (6.0 * M50_V2B_TOTAL))
                    kp_ac = math.sqrt(-up_ac / (6.0 * M50_V2B_TOTAL))
                    ka_ac = 0.5 * (km_ac + kp_ac)
                    if not (-kp_ac - 1e-9 <= float(row_a["A_prime_at_0"]) <= km_ac + 1e-9):
                        errs.append(f"asym_curve_{idx_a}_concavity_slope_invalid")
                    if not _floats_match(row_a["l_AdS_over_H"], (1.0 / ka_ac) / float(row_a["H_grad_red"]), rtol=1e-3):
                        errs.append(f"asym_curve_{idx_a}_l_over_H_inconsistent")
                lhs_ac = 6.0 * M50_V2B_TOTAL * (float(row_a["A_prime_at_0"]) ** 2)
                rhs_ac = 0.5 * float(row_a["K_at_0"]) * (float(row_a["s_prime_at_0"]) ** 2)
                if not _floats_match(lhs_ac, rhs_ac, rtol=1e-5, atol=1e-12):
                    errs.append(f"asym_curve_{idx_a}_core_ham_inconsistent")

        rfa = p54b.get("rs2_flatness_audit")
        if not isinstance(rfa, dict) or not all(
            k in rfa and _is_real_number(rfa[k])
            for k in ("delta_0_eq_slab", "delta_0_eq_bulk_equiv", "d_H4sq_d_lndelta_thinwall", "d_H4sq_over_kavg2_d_lndelta_thinwall", "H4sq_at_1pct_detune_red")
        ):
            errs.append("rs2_flatness_audit_invalid")
        else:
            if not _floats_match(rfa["delta_0_eq_bulk_equiv"], float(rfa["delta_0_eq_slab"]) / (N_BULK_STAGE_A * (FINER_BULK_RATIO ** 5)), rtol=1e-9):
                errs.append("rs2_flatness_bulk_equiv_inconsistent")
            if not _floats_match(rfa["H4sq_at_1pct_detune_red"], 0.01 * float(rfa["d_H4sq_d_lndelta_thinwall"]), rtol=1e-9):
                errs.append("rs2_flatness_1pct_inconsistent")
            if isinstance(contenders, dict) and isinstance(contenders.get("V2B_Arch2Match_ZeroLam5_ZeroC4"), dict):
                bf_a2 = contenders["V2B_Arch2Match_ZeroLam5_ZeroC4"].get("bvp_fine")
                if isinstance(bf_a2, dict) and all(k in bf_a2 and _is_real_number(bf_a2[k]) for k in ("k_minus", "k_plus", "k_avg", "eq_param")):
                    exp_dh = -float(bf_a2["k_minus"]) * float(bf_a2["k_plus"])
                    if not _floats_match(rfa["delta_0_eq_slab"], bf_a2["eq_param"], rtol=1e-9):
                        errs.append("rs2_flatness_delta_mismatch_bvp")
                    if not _floats_match(rfa["d_H4sq_d_lndelta_thinwall"], exp_dh, rtol=1e-9):
                        errs.append("rs2_flatness_deriv_mismatch_bvp")
                    if float(bf_a2["k_avg"]) > 1e-30 and not _floats_match(rfa["d_H4sq_over_kavg2_d_lndelta_thinwall"], exp_dh / (float(bf_a2["k_avg"]) ** 2), rtol=1e-9):
                        errs.append("rs2_flatness_norm_deriv_mismatch")

        # 3c. Finite 5D graph cross-check reconstruction (R1 M5, M6 & R2 M5)
        g5 = p54b.get("graph_5d_crosscheck")
        if not isinstance(g5, dict):
            errs.append("graph_5d_not_dict")
        else:
            if not (isinstance(g5.get("preparation_note"), str) and len(g5["preparation_note"]) >= 20):
                errs.append("graph_5d_preparation_note_invalid")
            ps_list = g5.get("per_seed")
            agg = g5.get("aggregate")
            n_seeds = g5.get("n_seeds")
            if not (
                _is_exact_int(n_seeds)
                and n_seeds == len(GRAPH_SEEDS)
                and isinstance(ps_list, list)
                and len(ps_list) == n_seeds
                and isinstance(agg, dict)
            ):
                errs.append("graph_5d_structure_invalid")
            else:
                if not (
                    g5.get("N_nodes") == GRAPH_N_NODES
                    and g5.get("D") == GRAPH_D
                    and _floats_match(g5.get("L_box"), GRAPH_L_BOX, rtol=1e-12)
                    and _floats_match(g5.get("ell_gaussian"), GRAPH_ELL, rtol=1e-12)
                ):
                    errs.append("graph_5d_params_invalid")
                got_seeds = [x.get("seed") if isinstance(x, dict) else None for x in ps_list]
                if tuple(got_seeds) != GRAPH_SEEDS:
                    errs.append("graph_5d_seed_sequence_mismatch")
                reg_keys = ("spin0_light_minus_w", "v2b_asym_minus_w", "v2b_asym_plus_w", "balanced_core_w0", "spin12_light_plus_w")
                per_seed_ok = True
                for si, sd in enumerate(ps_list):
                    if (
                        not isinstance(sd, dict)
                        or not all(k in sd and _is_real_number(sd[k]) for k in ("cliff_err", "herm_err", "mean_deg"))
                        or float(sd["cliff_err"]) < 0.0
                        or float(sd["herm_err"]) < 0.0
                        or float(sd["mean_deg"]) <= 0.0
                    ):
                        errs.append(f"graph_5d_seed_{si}_meta_invalid")
                        per_seed_ok = False
                        continue
                    for rn in ("SmoothK0", "TrLog"):
                        rm = sd.get(rn)
                        if not isinstance(rm, dict) or not all(rk in rm and _is_real_number(rm[rk]) for rk in reg_keys):
                            errs.append(f"graph_5d_seed_{si}_{rn}_invalid")
                            per_seed_ok = False
                if per_seed_ok:
                    max_c = max(float(sd["cliff_err"]) for sd in ps_list)
                    max_h = max(float(sd["herm_err"]) for sd in ps_list)
                    mean_d = float(np.mean([float(sd["mean_deg"]) for sd in ps_list]))
                    if not _floats_match(g5.get("max_cliff_err"), max_c, rtol=1e-10, atol=1e-16):
                        errs.append("graph_5d_max_cliff_inconsistent")
                    if not _floats_match(g5.get("max_herm_err"), max_h, rtol=1e-10, atol=1e-16):
                        errs.append("graph_5d_max_herm_inconsistent")
                    if not _floats_match(g5.get("mean_deg"), mean_d, rtol=1e-10):
                        errs.append("graph_5d_mean_deg_inconsistent")
                    for rn in ("SmoothK0", "TrLog"):
                        ra = agg.get(rn)
                        if not isinstance(ra, dict):
                            errs.append(f"graph_5d_agg_{rn}_missing")
                            continue
                        for rk in reg_keys:
                            rv = ra.get(rk)
                            if not isinstance(rv, dict):
                                errs.append(f"graph_5d_agg_{rn}_{rk}_missing")
                                continue
                            vals = np.array([float(sd[rn][rk]) for sd in ps_list], dtype=float)
                            m_rec = float(np.mean(vals))
                            se_rec = float(np.std(vals, ddof=1) / math.sqrt(len(vals)))
                            if not (
                                _floats_match(rv.get("mean"), m_rec, rtol=1e-10, atol=1e-16)
                                and _floats_match(rv.get("se"), se_rec, rtol=1e-10, atol=1e-16)
                                and _floats_match(rv.get("min"), float(np.min(vals)), rtol=1e-10, atol=1e-16)
                                and _floats_match(rv.get("max"), float(np.max(vals)), rtol=1e-10, atol=1e-16)
                                and _is_exact_int(rv.get("n_negative"))
                                and rv["n_negative"] == int(np.sum(vals < 0.0))
                                and _is_exact_int(rv.get("n_positive"))
                                and rv["n_positive"] == int(np.sum(vals > 0.0))
                                and _is_exact_int(rv.get("n_exact_zero"))
                                and rv["n_exact_zero"] == int(np.sum(vals == 0.0))
                            ):
                                errs.append(f"graph_5d_agg_{rn}_{rk}_recompute_mismatch")

        # 3d. Canonical action-bound controls validation (R2 H3, R2 M3, R2 M5)
        ctrls = p54b.get("controls")
        expected_ctrls = (
            "Kill_V2A_OppositeTilt_ZeroFlux",
            "Kill_SymZ2_ZeroEps_Unbounded",
            "Kill_Overcrit_Asym_Delocalized",
            "Kill_Ghost_NegativeF_Gravity",
            "Kill_Unwarped_Flat5D_NoRS2",
        )
        if not isinstance(ctrls, dict) or set(ctrls.keys()) != set(expected_ctrls):
            errs.append("controls_keys_invalid")
        else:
            k2a = ctrls["Kill_V2A_OppositeTilt_ZeroFlux"]
            if (
                not isinstance(k2a, dict)
                or k2a.get("control_type") != "analytical_prescribed_mass_obstruction"
                or not all(
                    k in k2a and _is_real_number(k2a[k])
                    for k in ("eta_asym", "bare_Lam5_red", "c4_flux_jump_red", "V_vac_minus_w_red", "V_vac_plus_w_red", "UE_plus_w_red", "Ap_sq_plus_w", "bulk_dS_curvature_scale")
                )
            ):
                errs.append("ctrl_v2a_invalid")
            else:
                eta_2a = float(k2a["eta_asym"])
                if not (_floats_match(eta_2a, 0.45, rtol=1e-12) and float(k2a["bare_Lam5_red"]) == 0.0 and float(k2a["c4_flux_jump_red"]) == 0.0):
                    errs.append("ctrl_v2a_canonical_params_invalid")
                else:
                    xL_r = X0 * ((1.0 - eta_2a) ** 2)
                    xH_r = X0 * ((1.0 + eta_2a) ** 2)
                    V_m_exp = float(2.0 * (-_J72(xL_r) + _J72(xH_r)))
                    V_p_exp = float(2.0 * (-_J72(xH_r) + _J72(xL_r)))
                    F_p_exp = float(((2.0 / 3.0) * _J52(xH_r) + (1.0 / 3.0) * _J52(xL_r)) / J52_0)
                    UE_p_exp = float((F_p_exp ** (-5.0 / 3.0)) * V_p_exp)
                    Ap2_exp = float(-UE_p_exp / (6.0 * M50_V1_TOTAL))
                    exp_ds = math.sqrt(max(UE_p_exp / (6.0 * M50_V1_TOTAL), 0.0))
                    if not (
                        _floats_match(k2a["V_vac_minus_w_red"], V_m_exp, rtol=1e-9, atol=1e-15)
                        and _floats_match(k2a["V_vac_plus_w_red"], V_p_exp, rtol=1e-9, atol=1e-15)
                        and _floats_match(k2a["UE_plus_w_red"], UE_p_exp, rtol=1e-9, atol=1e-15)
                        and _floats_match(k2a["Ap_sq_plus_w"], Ap2_exp, rtol=1e-9, atol=1e-15)
                        and _floats_match(k2a["bulk_dS_curvature_scale"], exp_ds, rtol=1e-9, atol=1e-15)
                    ):
                        errs.append("ctrl_v2a_action_reconstruction_mismatch")

            ksz = ctrls["Kill_SymZ2_ZeroEps_Unbounded"]
            if (
                not isinstance(ksz, dict)
                or ksz.get("control_type") != "live_folded_5d_bvp_continuation"
                or not isinstance(ksz.get("continuation"), list)
                or len(ksz["continuation"]) != len(CANONICAL_SYM_EPS_SEQ)
                or not all(
                    k in ksz and _is_real_number(ksz[k])
                    for k in ("bare_Lam5_red", "c4_flux_jump_red", "eps_core_target", "H_growth_factor_2p5e3_to_2e5", "sp0_decay_factor_2p5e3_to_2e5", "max_abs_Ap0")
                )
                or float(ksz["bare_Lam5_red"]) != 0.0
                or float(ksz["c4_flux_jump_red"]) != 0.0
                or float(ksz["eps_core_target"]) != 0.0
            ):
                errs.append("ctrl_sym_zero_eps_invalid")
            else:
                seq = ksz["continuation"]
                if not all(
                    isinstance(x, dict)
                    and _is_exact_bool(x.get("converged"))
                    and all(k in x and _is_real_number(x[k]) for k in ("eps_core_red", "H_grad_red", "A_prime_at_0", "s_prime_at_0", "ham_rel_max"))
                    and _floats_match(x["eps_core_red"], exp_ev, rtol=1e-12)
                    and 0.0 < float(x["H_grad_red"]) <= 88.0
                    and float(x["s_prime_at_0"]) > 0.0
                    and float(x["ham_rel_max"]) >= 0.0
                    and abs(float(x["A_prime_at_0"])) < 1e-8
                    and _floats_match(float(x["s_prime_at_0"]), math.sqrt(2.0 * exp_ev), rtol=1e-4)
                    for x, exp_ev in zip(seq, CANONICAL_SYM_EPS_SEQ)
                ):
                    errs.append("ctrl_sym_zero_eps_seq_invalid")
                else:
                    if not _floats_match(ksz["H_growth_factor_2p5e3_to_2e5"], float(seq[-1]["H_grad_red"]) / float(seq[0]["H_grad_red"]), rtol=1e-8):
                        errs.append("ctrl_sym_zero_eps_H_growth_inconsistent")
                    if not _floats_match(ksz["sp0_decay_factor_2p5e3_to_2e5"], float(seq[0]["s_prime_at_0"]) / float(seq[-1]["s_prime_at_0"]), rtol=1e-8):
                        errs.append("ctrl_sym_zero_eps_sp0_decay_inconsistent")
                    if not _floats_match(ksz["max_abs_Ap0"], max(abs(float(x["A_prime_at_0"])) for x in seq), rtol=1e-9, atol=1e-16):
                        errs.append("ctrl_sym_zero_eps_Ap0_inconsistent")
                    if all(x["converged"] is True for x in seq):
                        if not all(float(seq[i]["H_grad_red"]) < float(seq[i + 1]["H_grad_red"]) for i in range(len(seq) - 1)):
                            errs.append("ctrl_sym_zero_eps_H_not_monotone")

            koc = ctrls["Kill_Overcrit_Asym_Delocalized"]
            if (
                not isinstance(koc, dict)
                or koc.get("control_type") != "live_folded_5d_bvp"
                or not _floats_match(koc.get("c_bound"), 2.0 / 3.0, rtol=1e-12)
                or not _floats_match(koc.get("c_overcrit"), 1.05, rtol=1e-12)
                or not isinstance(koc.get("runs"), dict)
                or set(koc["runs"].keys()) != {"L10", "L14"}
                or not _is_real_number(koc.get("Mpl4_L2_over_L1"))
            ):
                errs.append("ctrl_overcrit_invalid")
            else:
                ok_runs = True
                km_an = (2.0 / 3.0 - 1.05) / 3.0
                kp_an = (2.0 / 3.0 + 1.05) / 3.0
                for lk, exp_L in (("L10", 10.0), ("L14", 14.0)):
                    rl = koc["runs"][lk]
                    if (
                        not isinstance(rl, dict)
                        or not _is_exact_bool(rl.get("converged"))
                        or not all(k in rl and _is_real_number(rl[k]) for k in ("L", "k_minus", "k_plus", "ham_max", "Mpl4_geom_box"))
                        or not _floats_match(rl["L"], exp_L, rtol=1e-12)
                        or not _floats_match(rl["k_minus"], km_an, rtol=1e-2)
                        or not _floats_match(rl["k_plus"], kp_an, rtol=1e-2)
                        or float(rl["ham_max"]) < 0.0
                        or float(rl["Mpl4_geom_box"]) <= 0.0
                    ):
                        errs.append(f"ctrl_overcrit_{lk}_invalid")
                        ok_runs = False
                if ok_runs:
                    if not _floats_match(koc["Mpl4_L2_over_L1"], float(koc["runs"]["L14"]["Mpl4_geom_box"]) / float(koc["runs"]["L10"]["Mpl4_geom_box"]), rtol=1e-8):
                        errs.append("ctrl_overcrit_mpl4_ratio_inconsistent")

            kgh = ctrls["Kill_Ghost_NegativeF_Gravity"]
            if (
                not isinstance(kgh, dict)
                or kgh.get("control_type") != "analytical_wrong_sign_tensor_kinetic_check"
                or not all(k in kgh and _is_real_number(kgh[k]) for k in ("F_core", "F_minus", "F_plus", "M5_eff_cubed_core"))
            ):
                errs.append("ctrl_ghost_invalid")
            elif not _floats_match(kgh["M5_eff_cubed_core"], float(kgh["F_core"]) * M50_V2B_TOTAL, rtol=1e-9):
                errs.append("ctrl_ghost_M5_inconsistent")

            kfl = ctrls["Kill_Unwarped_Flat5D_NoRS2"]
            if (
                not isinstance(kfl, dict)
                or not _is_exact_bool(kfl.get("warped"))
                or kfl.get("surrogate_scope") != ("asymmetric_two_sided_thin_wall_tensor_and_bending_surrogate" if kfl["warped"] else "unwarped_flat_5d_tensor_control")
                or not _floats_match(kfl.get("quadrature_s_max"), RS2_QUADRATURE_S_MAX, rtol=1e-12)
                or not all(k in kfl and _is_real_number(kfl[k]) and float(kfl[k]) > 0.0 for k in ("k_minus", "k_plus", "k_eff", "l_eff"))
                or not isinstance(kfl.get("radii"), list)
                or len(kfl["radii"]) != len(RS2_CANONICAL_RATIOS)
            ):
                errs.append("ctrl_flat5d_invalid")
            else:
                km_f, kp_f, ke_f = float(kfl["k_minus"]), float(kfl["k_plus"]), float(kfl["k_eff"])
                if not (
                    _floats_match(km_f, FLAT5D_REF_K, rtol=1e-12)
                    and _floats_match(kp_f, FLAT5D_REF_K, rtol=1e-12)
                    and _floats_match(ke_f, (2.0 * km_f * kp_f) / (km_f + kp_f), rtol=1e-9)
                    and _floats_match(kfl["l_eff"], 1.0 / ke_f, rtol=1e-9)
                ):
                    errs.append("ctrl_flat5d_k_params_inconsistent")
                fl_rows_ok = True
                for idx_f, (row_f, exp_ratio) in enumerate(zip(kfl["radii"], RS2_CANONICAL_RATIOS)):
                    if not isinstance(row_f, dict) or not all(k in row_f and _is_real_number(row_f[k]) for k in ("r_over_l_eff", "r", "g4_term", "kk_term", "gamma_ppn")):
                        errs.append(f"ctrl_flat5d_row_{idx_f}_invalid")
                        fl_rows_ok = False
                        break
                    r_f = float(row_f["r"])
                    if not (0.0 < r_f < 1e30) or not _floats_match(row_f["r_over_l_eff"], exp_ratio, rtol=1e-9) or not _floats_match(r_f * ke_f, exp_ratio, rtol=1e-9):
                        errs.append(f"ctrl_flat5d_row_{idx_f}_r_inconsistent")
                        fl_rows_ok = False
                        break
                    if not kfl["warped"]:
                        exp_kk = 1.0 / (2.0 * (math.pi ** 2) * (r_f ** 2))
                        if not (float(row_f["g4_term"]) == 0.0 and _floats_match(row_f["kk_term"], exp_kk, rtol=1e-9) and _floats_match(row_f["gamma_ppn"], 0.5, rtol=1e-12)):
                            errs.append(f"ctrl_flat5d_row_{idx_f}_flat_physics_inconsistent")
                            fl_rows_ok = False
                            break
                if fl_rows_ok:
                    if not (
                        _floats_match(kfl.get("gamma_uv_0p01"), kfl["radii"][0]["gamma_ppn"], rtol=1e-12)
                        and _floats_match(kfl.get("gamma_mid_1p0"), kfl["radii"][2]["gamma_ppn"], rtol=1e-12)
                        and _floats_match(kfl.get("gamma_ir_1000"), kfl["radii"][-1]["gamma_ppn"], rtol=1e-12)
                    ):
                        errs.append("ctrl_flat5d_summary_mismatch")

    # 4. Type-strict P54C consistency against freshly re-derived matrix (R1 M7).
    if not isinstance(p54c, dict):
        errs.append("p54c_not_dict")
    else:
        rows = p54c.get("rows")
        if not isinstance(rows, list) or len(rows) != len(CANONICAL_CANDIDATE_ORDER):
            errs.append("p54c_rows_len_invalid")
        else:
            cand_names = [r.get("candidate") if isinstance(r, dict) else None for r in rows]
            if tuple(cand_names) != CANONICAL_CANDIDATE_ORDER:
                errs.append("p54c_candidate_order_mismatch")
        if len(errs) == 0:
            re_p54c = derive_p54c_matrix(p54a, p54b)
            if not _strict_eq(p54c, re_p54c):
                errs.append("p54c_matrix_strict_mismatch_rederived")

    return len(errs) == 0, errs


def compute_payload_sha256(core_payload: dict[str, Any]) -> str:
    return _sha256_bytes(_canonical_json_bytes(core_payload))


def compute_envelope_digest_sha256(envelope: dict[str, Any]) -> str:
    digest_obj = {
        "schema_version": envelope["schema_version"],
        "script_sha256": envelope["script_sha256"],
        "payload_sha256": envelope["payload_sha256"],
        "execution_valid": envelope["execution_valid"],
        "evidence_valid": envelope["evidence_valid"],
        "run_valid": envelope["run_valid"],
        "n_workers_used": envelope["n_workers_used"],
        "python_flags": envelope["python_flags"],
    }
    return _sha256_bytes(_canonical_json_bytes(digest_obj))


def validate_envelope(envelope: Any) -> dict[str, Any]:
    """Validate full Probe 54 output envelope safely against malformed, mutated, or partial inputs (0 exceptions)."""
    try:
        errs: list[str] = []
        if not isinstance(envelope, dict):
            return {"valid": False, "evidence_valid": False, "errors": ["envelope_not_dict"]}
        if not _check_depth_and_types(envelope, max_depth=32):
            return {"valid": False, "evidence_valid": False, "errors": ["envelope_invalid_types_or_depth"]}

        required_top = (
            "schema_version",
            "script_sha256",
            "python_version",
            "platform",
            "python_flags",
            "n_workers_used",
            "execution_valid",
            "evidence_valid",
            "run_valid",
            "runtime_s",
            "species_convention",
            "open_seams",
            "upstream_pins",
            "modules",
            "payload_sha256",
            "envelope_digest_sha256",
        )
        for k in required_top:
            if k not in envelope:
                errs.append(f"missing_top_key_{k}")

        if envelope.get("schema_version") != SCHEMA_VERSION:
            errs.append("schema_version_mismatch")
        if not _is_hex64(envelope.get("script_sha256")):
            errs.append("script_sha256_invalid_hex64")
        elif SCRIPT_PATH.exists() and envelope["script_sha256"] != _sha256_file(SCRIPT_PATH):
            errs.append("script_sha256_live_mismatch")
        if not _is_hex64(envelope.get("payload_sha256")):
            errs.append("payload_sha256_invalid_hex64")
        if not _is_hex64(envelope.get("envelope_digest_sha256")):
            errs.append("envelope_digest_sha256_invalid_hex64")
        if not _is_python_version_str(envelope.get("python_version")):
            errs.append("python_version_invalid")
        if not (isinstance(envelope.get("platform"), str) and len(envelope["platform"]) >= 3 and "\n" not in envelope["platform"]):
            errs.append("platform_invalid")
        nw = envelope.get("n_workers_used")
        if not (_is_exact_int(nw) and 1 <= nw <= MAX_WORKERS_CAP):
            errs.append("n_workers_used_invalid")
        if not (_is_real_number(envelope.get("runtime_s")) and float(envelope["runtime_s"]) >= 0.0):
            errs.append("runtime_s_invalid")
        for bk in ("execution_valid", "evidence_valid", "run_valid"):
            if not _is_exact_bool(envelope.get(bk)):
                errs.append(f"{bk}_not_bool")

        pf = envelope.get("python_flags")
        pf_ok = (
            isinstance(pf, dict)
            and set(pf.keys()) == {"isolated", "dont_write_bytecode", "warnoptions"}
            and _is_exact_bool(pf.get("isolated"))
            and _is_exact_bool(pf.get("dont_write_bytecode"))
            and isinstance(pf.get("warnoptions"), list)
            and all(isinstance(w_opt, str) for w_opt in pf["warnoptions"])
        )
        if not pf_ok:
            errs.append("python_flags_invalid")
        elif envelope.get("execution_valid") is True:
            if not (pf["isolated"] is True and pf["dont_write_bytecode"] is True and _is_strict_error_warnoptions(pf["warnoptions"])):
                errs.append("python_flags_not_isolated_strict")

        mods = envelope.get("modules")
        if not isinstance(mods, dict) or set(mods.keys()) != {"P54A", "P54B", "P54C"}:
            errs.append("modules_keys_invalid")
            ev_ok = False
        else:
            ev_ok, ev_errs = _validate_evidence_integrity(
                envelope.get("upstream_pins"),
                mods.get("P54A"),
                mods.get("P54B"),
                mods.get("P54C"),
                envelope.get("open_seams"),
                envelope.get("species_convention"),
            )
            errs.extend(ev_errs)

            # Bind execution_valid directly to upstream_pins.all_verified, P54A.all_passed, and strict python_flags (R1 M7 & R2 M4).
            up_v = isinstance(envelope.get("upstream_pins"), dict) and envelope["upstream_pins"].get("all_verified") is True
            p54a_v = isinstance(mods.get("P54A"), dict) and mods["P54A"].get("all_passed") is True
            pf_strict = bool(pf_ok and pf["isolated"] is True and pf["dont_write_bytecode"] is True and _is_strict_error_warnoptions(pf["warnoptions"]))
            exp_exec = bool(up_v and p54a_v and pf_strict)
            if _is_exact_bool(envelope.get("execution_valid")) and envelope["execution_valid"] is not exp_exec:
                errs.append("execution_valid_flag_mismatch")

        if _is_exact_bool(envelope.get("evidence_valid")) and envelope["evidence_valid"] is not ev_ok:
            errs.append("evidence_valid_flag_mismatch")

        if (
            isinstance(mods, dict)
            and set(mods.keys()) == {"P54A", "P54B", "P54C"}
            and isinstance(mods["P54A"], dict)
            and isinstance(mods["P54B"], dict)
            and "upstream_pins" in envelope
            and "open_seams" in envelope
            and "species_convention" in envelope
        ):
            p54a_clean = {k: v for k, v in mods["P54A"].items() if k != "runtime_s"}
            p54b_clean = {k: v for k, v in mods["P54B"].items() if k != "runtime_s"}
            core_payload = {
                "schema_version": envelope.get("schema_version"),
                "species_convention": envelope.get("species_convention"),
                "open_seams": envelope.get("open_seams"),
                "upstream_pins": envelope.get("upstream_pins"),
                "P54A": p54a_clean,
                "P54B": p54b_clean,
                "P54C": mods["P54C"],
            }
            exp_psha = compute_payload_sha256(core_payload)
            if envelope.get("payload_sha256") != exp_psha:
                errs.append("payload_sha256_mismatch")

        if all(
            k in envelope
            for k in ("schema_version", "script_sha256", "payload_sha256", "execution_valid", "evidence_valid", "run_valid", "n_workers_used", "python_flags")
        ):
            exp_edig = compute_envelope_digest_sha256(envelope)
            if envelope.get("envelope_digest_sha256") != exp_edig:
                errs.append("envelope_digest_sha256_mismatch")

        if _is_exact_bool(envelope.get("run_valid")) and _is_exact_bool(envelope.get("execution_valid")) and _is_exact_bool(envelope.get("evidence_valid")):
            exp_rv = bool(envelope["execution_valid"] and envelope["evidence_valid"])
            if envelope["run_valid"] is not exp_rv:
                errs.append("run_valid_flag_mismatch")

        return {"valid": len(errs) == 0, "evidence_valid": bool(ev_ok), "errors": errs}
    except Exception as exc:
        return {"valid": False, "evidence_valid": False, "errors": [f"validator_exception_{type(exc).__name__}"]}


def format_stdout(envelope: Any) -> str:
    """Safely render deterministic, restrained academic summary stdout (neutral against adverse mutations, 0 exceptions)."""
    try:
        if not isinstance(envelope, dict):
            return "PROBE 54 INVALID ENVELOPE\n"
        mods = envelope.get("modules") if isinstance(envelope.get("modules"), dict) else {}
        p54a = mods.get("P54A") if isinstance(mods.get("P54A"), dict) else {}
        p54b = mods.get("P54B") if isinstance(mods.get("P54B"), dict) else {}
        p54c = mods.get("P54C") if isinstance(mods.get("P54C"), dict) else {}
        conts = p54b.get("contenders") if isinstance(p54b.get("contenders"), dict) else {}
        ctrls = p54b.get("controls") if isinstance(p54b.get("controls"), dict) else {}
        g5 = p54b.get("graph_5d_crosscheck") if isinstance(p54b.get("graph_5d_crosscheck"), dict) else {}

        lines: list[str] = [
            "================================================================================",
            f"Probe 54 (Track 2 / M-G2 -- {envelope.get('schema_version', 'UNKNOWN')}): Colliding Asymmetric Spin-0 / Spin-1/2 Bulks",
            "================================================================================",
            f"RUN_VALID: {envelope.get('run_valid')} (execution_valid={envelope.get('execution_valid')}, evidence_valid={envelope.get('evidence_valid')})",
            f"PAYLOAD_SHA256:  {envelope.get('payload_sha256', 'MISSING')}",
            f"ENVELOPE_DIGEST: {envelope.get('envelope_digest_sha256', 'MISSING')}",
            f"RUNTIME_S: {_safe_fmt(envelope.get('runtime_s'), '.3f')} (P54A={_safe_fmt(p54a.get('runtime_s'), '.3f')}, P54B={_safe_fmt(p54b.get('runtime_s'), '.3f')}, workers={envelope.get('n_workers_used')})",
            f"P54A SymPy Proofs: {p54a.get('n_passed', '?')}/{p54a.get('n_total', '?')} passed (all_passed={p54a.get('all_passed')})",
            "",
            "--- P54B.1-B.3: Coupled Jordan-Frame 5D BVPs, Dual-Box SL Stability, Modes, & Asym RS2 ---",
        ]
        for cname in (
            "V2B_ZeroEps_AsymLocked",
            "V2B_Arch2Match_ZeroLam5_ZeroC4",
            "V1_OppositeSides_C4JordanBal",
            "V1_OppositeSides_C4EinBal",
            "Sym_Z2_EpsLocked_ZeroLam5_ZeroC4",
        ):
            c = conts.get(cname) if isinstance(conts.get(cname), dict) else {}
            bf = c.get("bvp_fine") if isinstance(c.get("bvp_fine"), dict) else {}
            sf = c.get("sl_fine") if isinstance(c.get("sl_fine"), dict) else {}
            mf = c.get("modes_fine") if isinstance(c.get("modes_fine"), dict) else {}
            cv = c.get("convergence") if isinstance(c.get("convergence"), dict) else {}
            rs2 = c.get("rs2_crossover") if isinstance(c.get("rs2_crossover"), dict) else {}
            lines.append(
                f"  {cname:32s}: ok={bf.get('converged')} | F-/F+={_safe_fmt(bf.get('F_minus_over_F_plus'), '.4f')} "
                f"k+/k-={_safe_fmt(bf.get('k_plus_over_k_minus'), '.4f')} | H_r={_safe_fmt(bf.get('H_grad_red'), '.3f')} "
                f"l/H={_safe_fmt(bf.get('l_AdS_over_H'), '.1f')} | ham={_safe_fmt(bf.get('ham_rel_max'), '.2e')} "
                f"| m0^2_SL={_safe_fmt(sf.get('m0_sq'), '.3e')} (gres={_safe_fmt(sf.get('gauge_mode_rel_res'), '.3f')}, ref={_safe_fmt(cv.get('gauge_res_refinement_factor'), '.2f')}x)"
            )
            lines.append(
                f"    -> QL/QR={_safe_fmt(mf.get('QL_over_QR'), '.8f')} GL/GR={_safe_fmt(mf.get('GL_over_GR'), '.8f')} "
                f"dG_UV={_safe_fmt(mf.get('delta_G_TT_UV'), '+.3e')} (box_sh={_safe_fmt(cv.get('delta_G_UV_box_sig_rel_shift'), '.2e')}) "
                f"|cG/cF_q4-1|={_safe_fmt(mf.get('cG_over_cF_quartic_abs_dev'), '.2e')} "
                f"RS2(1/1000)={_safe_fmt(rs2.get('gamma_mid_1p0'), '.4f')}/{_safe_fmt(rs2.get('gamma_ir_1000'), '.6f')}"
            )

        lines.append("")
        lines.append("--- P54B.4: Finite Disordered 5D Hopping-Dirac vs. Scalar Grain Graph (8 Seeds) ---")
        agg = g5.get("aggregate") if isinstance(g5.get("aggregate"), dict) else {}
        for rn in ("SmoothK0", "TrLog"):
            ra = agg.get(rn) if isinstance(agg.get(rn), dict) else {}

            def _gm(rk: str) -> Any:
                sub = ra.get(rk)
                return sub.get("mean") if isinstance(sub, dict) else None

            lines.append(
                f"  [{rn:8s}] spin0_light={_safe_fmt(_gm('spin0_light_minus_w'), '+.4e')} | "
                f"v2b_-w={_safe_fmt(_gm('v2b_asym_minus_w'), '+.4e')} | "
                f"v2b_+w={_safe_fmt(_gm('v2b_asym_plus_w'), '+.4e')} | "
                f"core={_safe_fmt(_gm('balanced_core_w0'), '+.1e')} | "
                f"spin12_light={_safe_fmt(_gm('spin12_light_plus_w'), '+.4e')}"
            )

        lines.append("")
        lines.append("--- P54B.5: Paired Must-Fail Controls (2 Live BVP + 3 Analytical/Surrogate) ---")
        k2a = ctrls.get("Kill_V2A_OppositeTilt_ZeroFlux") if isinstance(ctrls.get("Kill_V2A_OppositeTilt_ZeroFlux"), dict) else {}
        ksz = ctrls.get("Kill_SymZ2_ZeroEps_Unbounded") if isinstance(ctrls.get("Kill_SymZ2_ZeroEps_Unbounded"), dict) else {}
        koc = ctrls.get("Kill_Overcrit_Asym_Delocalized") if isinstance(ctrls.get("Kill_Overcrit_Asym_Delocalized"), dict) else {}
        kfl = ctrls.get("Kill_Unwarped_Flat5D_NoRS2") if isinstance(ctrls.get("Kill_Unwarped_Flat5D_NoRS2"), dict) else {}
        lines.append(
            f"  V2A_ZeroFlux: Ap^2(+inf)={_safe_fmt(k2a.get('Ap_sq_plus_w'), '+.3e')} (dS_scale={_safe_fmt(k2a.get('bulk_dS_curvature_scale'), '.3e')}) | "
            f"SymZ2_ZeroEps: H_growth={_safe_fmt(ksz.get('H_growth_factor_2p5e3_to_2e5'), '.2f')}x | "
            f"Overcrit: Mpl4(L14/L10)={_safe_fmt(koc.get('Mpl4_L2_over_L1'), '.2f')}x | "
            f"Flat5D: gamma_IR={_safe_fmt(kfl.get('gamma_ir_1000'), '.6f')}"
        )

        lines.append("")
        lines.append("--- P54C: Uniform 6-Gate 10-Row Derived Verdict Matrix ---")
        rows = p54c.get("rows") if isinstance(p54c.get("rows"), list) else []
        for r in rows:
            if not isinstance(r, dict):
                continue
            gs = []
            for gk in (
                "G1_static_localized_5D_BVP",
                "G2_zero_bare_Lam5_and_zero_C4",
                "G3_fixedLam5_SL_stable_no_tachyon",
                "G4_4D_universality_and_RS2_GR",
                "G5_asymmetric_chiral_split_and_core_OF4",
                "G6_zero_eps_core_self_locked",
            ):
                gv = r.get(gk)
                gs.append("1" if gv is True else ("0" if gv is False else "-"))
            lines.append(f"  {str(r.get('candidate', '?')):34s} | G1..G6=[{','.join(gs)}] | {r.get('verdict', '?')}")

        lines.append(
            f"Summary: primary_v2b_cleared={p54c.get('primary_v2b_cleared')}, "
            f"controls_killed={p54c.get('n_controls_killed')}/{p54c.get('n_controls_total')}, "
            f"graph_5d_sign_verified={p54c.get('graph_5d_sign_verified')}"
        )
        return "\n".join(lines) + "\n"
    except Exception:
        return "PROBE 54 FORMATTER FALLBACK: MALFORMED ENVELOPE\n"


def main() -> int:
    t_start = time.perf_counter()
    env_w = os.environ.get("PROBE54_WORKERS")
    if env_w is not None:
        try:
            n_workers = max(1, min(int(env_w), MAX_WORKERS_CAP))
        except ValueError:
            n_workers = 1
    else:
        n_workers = max(1, min(os.cpu_count() or 1, MAX_WORKERS_CAP))

    upstream = verify_upstream_pins()
    p54a = run_p54a_sympy_proofs()
    p54b = run_p54b_numerics(n_workers=n_workers)
    p54c = derive_p54c_matrix(p54a, p54b)

    open_seams_list = list(CANONICAL_OPEN_SEAMS)
    ev_ok, ev_errs = _validate_evidence_integrity(
        upstream, p54a, p54b, p54c, open_seams_list, CANONICAL_SPECIES_CONVENTION
    )

    p54a_clean = {k: v for k, v in p54a.items() if k != "runtime_s"}
    p54b_clean = {k: v for k, v in p54b.items() if k != "runtime_s"}
    core_payload = {
        "schema_version": SCHEMA_VERSION,
        "species_convention": CANONICAL_SPECIES_CONVENTION,
        "open_seams": open_seams_list,
        "upstream_pins": upstream,
        "P54A": p54a_clean,
        "P54B": p54b_clean,
        "P54C": p54c,
    }
    payload_sha = compute_payload_sha256(core_payload)
    script_sha = _sha256_file(SCRIPT_PATH)
    pf_strict_run = bool(sys.flags.isolated and sys.flags.dont_write_bytecode and _is_strict_error_warnoptions(list(sys.warnoptions)))
    exec_ok = bool(upstream.get("all_verified") is True and p54a.get("all_passed") is True and pf_strict_run)
    run_valid = bool(exec_ok and ev_ok)

    envelope: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "script_sha256": script_sha,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "python_flags": {
            "isolated": bool(sys.flags.isolated),
            "dont_write_bytecode": bool(sys.flags.dont_write_bytecode),
            "warnoptions": list(sys.warnoptions),
        },
        "n_workers_used": int(n_workers),
        "execution_valid": bool(exec_ok),
        "evidence_valid": bool(ev_ok),
        "run_valid": bool(run_valid),
        "runtime_s": float(time.perf_counter() - t_start),
        "species_convention": CANONICAL_SPECIES_CONVENTION,
        "open_seams": open_seams_list,
        "upstream_pins": upstream,
        "modules": {"P54A": p54a, "P54B": p54b, "P54C": p54c},
        "payload_sha256": payload_sha,
        "envelope_digest_sha256": "",
    }
    envelope["envelope_digest_sha256"] = compute_envelope_digest_sha256(envelope)

    val_check = validate_envelope(envelope)
    if not val_check["valid"]:
        envelope["evidence_valid"] = False
        envelope["run_valid"] = False
        envelope["envelope_digest_sha256"] = compute_envelope_digest_sha256(envelope)
        sys.stderr.write(f"Probe 54 internal validation failed: {val_check['errors']}\n")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(envelope, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    stdout_text = format_stdout(envelope)
    STDOUT_OUT.write_text(stdout_text, encoding="utf-8")
    sys.stdout.write(stdout_text)
    if ev_errs:
        sys.stderr.write(f"Evidence errors: {ev_errs}\n")
    return 0 if (envelope["run_valid"] and val_check["valid"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
