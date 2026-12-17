#!/usr/bin/env python3
"""
Probe 56 (Track 3 / M-G3 -- probe56_v4): Asymmetric Thick-Wall Conserved-Source
4D PPN Gamma (S/D -> -1/6), Live Euclidean Slab-Breathing Resonance Extraction,
Gauge-Invariant Proper Thickness Susceptibility, and Extended-Body Thin-Shell
Screening on V2B_ZeroEps_AsymLocked.

Builds directly on pinned upstream Probe 54 v4 (commit 6d8a2d011) and Stage C2 v3
(commit d459bf9c5) without modifying any upstream artifact. Evaluates the coupled
linearized 5D Einstein-scalar perturbation system (Phi, Psi, Chi, dsig) on the
actual asymmetric colliding-bulk thick wall V2B_ZeroEps_AsymLocked (bareLam5 = 0,
c4Flux = 0, epsCore = 0) with exact two-sided exterior AdS_5 Bessel Robin boundary
conditions, conserved matter sources, and zero imposed gravitational slip.

Scope and Epistemic Framing:
  - Linearized static single-body 5D perturbations on the asymmetric V2B_ZeroEps
    background (M-G3). Does NOT establish live 4+1D dynamical two-body Newtonian
    free fall (E06-2 remains explicitly open), static flatness selection (E01),
    microscopic single-determinant consolidation (S02), Open Pillar Q (S03), or
    full infinite-domain analytic pole isolation of the breathing mode (S04).
  - For Scalar_Z4_Ground, the zero-transfer stress profile and Laue virial
    identity are derived on-shell from the 5D scalar EOM (T4); its finite-q
    extension (T^1_1=T^2_2=T^3_3=p_iso, T^1_4=-i q e^{-2A} Q_w, J_sig(q)=J_sig0
    + q^2 e^{-2A} Q_w/s0') is explicitly qualified as a minimal 5D-conserved
    isotropic closure hypothesis (omitting O(q^2) Breit-frame internal form-factor
    corrections).
  - Real-space potentials and gamma(r) are verified across WarpPeak_ClosureA,
    Scalar_Z4_Ground, and Dirac_Ground_Bilayer by two independent Fourier methods:
    (1) analytic complex-ray contour q = s exp(i theta) at theta = pi/4 and pi/6,
    and (2) Gaussian-matched real-q pole+Yukawa-subtracted Filon quadrature.
  - Extended-body spherical-ball screening integrates the live thick-wall q-space
    Green's function with the exact 3D uniform-sphere form factor F_ball(q R) and
    evaluates illustrative macroscopic Yukawa force-ratio benchmarks (explicitly
    distinguished from apparatus-specific experimental predictions).
"""

from __future__ import annotations

import argparse
import cmath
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

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.optimize as spo
from scipy import sparse
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import splu
from scipy.special import erf, erfcx, kve
import sympy as sp

SCHEMA_VERSION = "probe56_v4"
SCRIPT_PATH = pathlib.Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
UTILS_DIR = REPO_ROOT / "research" / "substructure_gates" / "utils"
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json"
STDOUT_OUT = RESULTS_DIR / "probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_stdout.txt"

if str(UTILS_DIR) not in sys.path:
    sys.path.insert(0, str(UTILS_DIR))

import probe_3d_stage3_m_g2_colliding_asymmetric_bulks as p54  # noqa: E402

# Immutable upstream provenance pins (Probe 54 v4 & Stage C2 v3)
PROBE54_SCRIPT = UTILS_DIR / "probe_3d_stage3_m_g2_colliding_asymmetric_bulks.py"
PROBE54_SCRIPT_SHA256 = "57dab23c58eda121608947ef0051b31f18aff44122e8907ecab663420e88fddf"
PROBE54_JSON = RESULTS_DIR / "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json"
PROBE54_JSON_SHA256 = "7f205fe697b02fcf77ce5533689f42b8b364f018f1121a295841d30a91fec702"
PROBE54_PAYLOAD_SHA256 = "d484dc8bd16cec455c4125b969ab139c3ff5f9fd7015f884d2a73c6cb7488b0a"

STAGEC2_JSON = RESULTS_DIR / "step5_v2b_colliding_bulk_mathematica_results.json"
STAGEC2_JSON_SHA256 = "4b49ff9425d7b34ebdf206e6098df39e72c0ebfbe240195668911f2bfae78589"
STAGEC2_PAYLOAD_SHA256 = "2c6d1dca785633560982e58f07a400b77ed3f07ef810dd44720c7bf38a9282d8"

# Numerical constants and grids
L_PROD = 18.0
L_BOX2 = 22.0
N_COARSE = 361
N_PROD = 541
N_FINE = 721
N_PDE = 1441
N_BOX2 = 661
SCALAR_M_EXT = 0.25
BALL_QMAX_D0 = 50.0
FILON_RS_OVER_LEFF = 3e-4
Q_SCAN_RATIOS: tuple[float, ...] = (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 50.0, 200.0)
R_SCAN_RATIOS: tuple[float, ...] = (0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0, 100.0, 1000.0)
CH_Q_GRID: tuple[float, ...] = (1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2)
BALL_MR_GRID: tuple[float, ...] = (0.5, 5.0, 50.0)
BALL_MD_GRID: tuple[float, ...] = (0.0, 2.0, 10.0)
K1_Q_RATIOS: tuple[float, ...] = (1e-3, 1.0, 100.0)
BREATH_WIN_A_QS: tuple[float, ...] = (1e-4, 5e-3, 1e-2, 2e-2)
BREATH_WIN_B_QS: tuple[float, ...] = (5e-4, 2e-3, 8e-3)

SCALAR_CLOSURE_ASSUMPTION = "minimal_5d_conserved_isotropic_finite_q_hypothesis_omitting_O_q2_breit_frame_internal_form_factors"
BREATHING_SPECTRAL_QUAL = "euclidean_q2_gt_0_yukawa_resonance_scale_matching_W02_finite_dirichlet_SL_infinite_domain_pole_isolation_open_S04"
UV_COINCIDENT_QUAL = "ir_4d_limit_uses_physical_photon_profile_uv_5d_half_limit_uses_coincident_matter_overlap_due_to_transverse_profile_separation"
DUAL_INVERSION_QUAL = "contour_evaluates_point_source_filon_applies_gaussian_rs_3e-4_leff_matched_width_ray_pi6_gauss_isolates_pure_quadrature_error"
K4_SRC_QUAL = "prescribed_conserved_transverse_traceless_stress_control_not_isolated_laue_body"
K4_CTRL_QUAL = "prescribed_conserved_transverse_traceless_T_eq_0_stress_control_not_isolated_laue_body"
BENCHMARK_INTERP = "illustrative_uniform_sphere_yukawa_force_ratio_benchmark_not_apparatus_specific_prediction"

P56A_CLASSIFICATIONS: dict[str, str] = {
    "T1_asymmetric_5d_einstein_scalar_decoupling_and_all6_eqs": "direct_metric_and_scalar_eom_derivation_from_5d_einstein_scalar_system",
    "T2_gauge_invariant_overlap_proper_thickness_and_exchange_map": "direct_5d_diffeo_invariance_derivation_and_conditional_exchange_map_benchmark",
    "T3_two_sided_asymmetric_ads5_bessels_and_gt_enhancement": "direct_exterior_ads5_bessel_ode_and_small_q_asymptotic_derivation",
    "T4_exact_onshell_dirac_scalar_photon_conservation": "direct_zero_transfer_onshell_eom_conservation_and_laue_virial_derivation",
    "T5_extended_sphere_thin_shell_yukawa_screening": "direct_3d_spherical_yukawa_integration_and_massive_helmholtz_pde_derivation",
    "T6_frozen_slab_and_brans_dicke_obstructions": "direct_frozen_slab_compatibility_obstruction_and_conditional_brans_dicke_benchmark",
}

# Physical reference constants for illustrative macroscopic Yukawa benchmarks (SI / natural)
HBAR_C_GEV_M = 1.973269804e-16
ARCH2_LAMBDA_GEV = 3.459e15  # Probe 41 Arch2_U1Y_v12_f1e6
EOTWASH_GAP_M = 38.6e-6
EARTH_RADIUS_M = 6.371e6
MICROSCOPE_ALT_M = 7.10e5
CASSINI_GAMMA_BOUND = 2.3e-5

MAX_ABS_NUMERIC = 1e100
_HEX_CHARS = frozenset("0123456789abcdef")
_PYVER_RE = re.compile(r"^\d+\.\d+\.\d+$")
_LIBVER_RE = re.compile(r"^\d+\.\d+(?:\.\d+)?(?:[A-Za-z0-9._+-]*)$")

CANONICAL_OPEN_SEAMS: tuple[str, ...] = (
    "E01_RS2_flatness_selection: Probe 56 inherits V2B_ZeroEps_AsymLocked's static flatness equilibrium condition delta_0_*; dynamical cosmological relaxation and Weinberg's late-time vacuum-shift wall remain open.",
    "S02_microscopic_consolidation: V2B_ZeroEps remains a shared-regulator three-sector effective ledger paired with vacuum-aligned Z4(s) and bilayer Yukawa M_eff(s); consolidating all sectors into a single microscopic determinant and deriving non-perturbative bulk confinement Z4(s_pm)=0 remain open.",
    "S03_open_pillar_Q: Classical/EFT 5D perturbations do not derive discrete single-photon Fock occupation, single-click collapse, or Bell nonlocality (Track Q-Light remains parked post-M-G3).",
    "S04_infinite_domain_spectral_isolation: Euclidean q^2 > 0 resonance fits extract the Yukawa breathing scale m_b^2 = 1.716e-4 matching Stage C2 W02's finite-Dirichlet Sturm-Liouville eigenvalue, but full infinite-domain scattering-pole analytic continuation remains open.",
    "E06-2_dynamical_0PN_free_fall: Probe 56 establishes linearized static single-body 4D gamma -> 1 (S/D -> -1/6) and extended-body screening on the actual asymmetric thick wall, but supplies no independent derivation of live 4+1D dynamical two-body Newtonian free fall or Millikan hover.",
)


# ==============================================================================
# SAFE PRIMITIVE UTILITIES (ZERO ASSERTS, ZERO RNG, STRICT TYPE CHECKING)
# ==============================================================================
def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _is_hex64(v: Any) -> bool:
    return isinstance(v, str) and len(v) == 64 and all(ch in _HEX_CHARS for ch in v)


def _is_real(v: Any) -> bool:
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    try:
        fv = float(v)
    except (OverflowError, TypeError, ValueError):
        return False
    return math.isfinite(fv) and abs(fv) <= MAX_ABS_NUMERIC


def _is_exact_bool(v: Any) -> bool:
    return isinstance(v, bool)


def _is_exact_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def _check_json_tree(obj: Any, max_depth: int = 32, _depth: int = 0) -> bool:
    if _depth > max_depth:
        return False
    if obj is None or isinstance(obj, bool):
        return True
    if isinstance(obj, str):
        try:
            obj.encode("utf-8")
            return True
        except UnicodeEncodeError:
            return False
    if isinstance(obj, int):
        return abs(obj) <= (1 << 100)
    if isinstance(obj, float):
        return math.isfinite(obj) and abs(obj) <= MAX_ABS_NUMERIC
    if isinstance(obj, list):
        return all(_check_json_tree(x, max_depth, _depth + 1) for x in obj)
    if isinstance(obj, dict):
        for k, val in obj.items():
            if not isinstance(k, str):
                return False
            try:
                k.encode("utf-8")
            except UnicodeEncodeError:
                return False
            if not _check_json_tree(val, max_depth, _depth + 1):
                return False
        return True
    return False


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate_json_key:{k}")
        out[k] = v
    return out


def _strip_designated_runtimes(modules: dict[str, Any]) -> dict[str, Any]:
    """Strip runtime_s strictly at designated top-level module keys (P56A.runtime_s and P56B.runtime_s)."""
    out: dict[str, Any] = {}
    for mk, mv in modules.items():
        if mk in ("P56A", "P56B") and isinstance(mv, dict):
            out[mk] = {k: v for k, v in mv.items() if k != "runtime_s"}
        else:
            out[mk] = mv
    return out


def _k5_killed_predicate(cas_sc: float, cas_01: float) -> bool:
    return bool(cas_sc > 1e4 and cas_01 > 1e2)


def _canonical_bytes(obj: Any) -> bytes:
    if not _check_json_tree(obj):
        raise ValueError("Non-canonical type, non-finite value, or excessive nesting in JSON payload")
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _rel_match(a: Any, b: Any, rtol: float = 1e-8, atol: float = 1e-12) -> bool:
    if not (_is_real(a) and _is_real(b)):
        return False
    fa, fb = float(a), float(b)
    return abs(fa - fb) <= atol + rtol * max(abs(fa), abs(fb))


def _safe_fmt(v: Any, fmt: str = ".6f") -> str:
    if not _is_real(v):
        return "N/A"
    try:
        return format(float(v), fmt)
    except (ValueError, OverflowError, TypeError):
        return "N/A"


def _besselk_ratio_prev_c(nu: float, x: complex) -> complex:
    """Analytic K_{nu-1}(x)/K_nu(x) across Re(x) > 0 via scipy kve (nu <= 2.5) and 5-order Debye-Riccati."""
    if nu <= 2.5 and abs(x) <= 500.0:
        return complex(kve(nu - 1.0, x) / kve(nu, x))
    if abs(x) < 1e-3 * nu and nu > 2.5:
        u = (x / (2.0 * (nu - 1.0))) * (1.0 - (x * x) / (4.0 * (nu - 1.0) * (nu - 2.0)))
        return complex(u)
    sq = cmath.sqrt(nu * nu + x * x)
    t = nu / sq
    t2 = t * t
    inv_sq = 1.0 / sq
    g1 = 0.5
    g2 = -0.125 * (1.0 - 5.0 * t2)
    g3 = 0.125 * (1.0 - 12.0 * t2 + 15.0 * t2 * t2)
    g4 = -(1.0 / 128.0) * (25.0 - 531.0 * t2 + 1547.0 * (t2**2) - 1105.0 * (t2**3))
    g5 = (1.0 / 32.0) * (13.0 - 426.0 * t2 + 2124.0 * (t2**2) - 3390.0 * (t2**3) + 1695.0 * (t2**4))
    corr = (((g5 * inv_sq + g4) * inv_sq + g3) * inv_sq + g2) * inv_sq + g1
    return complex(x / (sq + nu) + (x / (sq * sq)) * corr)


def _yukawa_gauss_real(r: float, m: float, rs: float) -> float:
    """Overflow-free exact 3D inverse FT of 4*pi*exp(-q^2*rs^2/4)/(q^2 + m^2)."""
    if m <= 0.0:
        return float(erf(r / rs) / r)
    u_p = 0.5 * m * rs + r / rs
    u_m = 0.5 * m * rs - r / rs
    if u_m >= 0.0:
        arg = -(r / rs) ** 2
        e_r = math.exp(arg) if arg > -700.0 else 0.0
        return float(e_r * (erfcx(u_m) - erfcx(u_p)) / (2.0 * r))
    exp_arg = 0.25 * (m * rs) ** 2 - m * r
    t1 = (math.exp(exp_arg) / r) if exp_arg > -700.0 else 0.0
    r_rat = r / rs
    t2 = (math.exp(-(r_rat**2)) * (erfcx(-u_m) + erfcx(u_p)) / (2.0 * r)) if r_rat < 26.0 else 0.0
    return float(t1 - t2)


def _build_fd4_sparse(n_pts: int, l_half: float) -> tuple[np.ndarray, float, sparse.csc_matrix, sparse.csc_matrix, np.ndarray]:
    """4th-order interior / 4th-order one-sided boundary finite-difference operators on [-L, L]."""
    w = np.linspace(-l_half, l_half, n_pts)
    h = 2.0 * l_half / (n_pts - 1.0)
    r1: list[int] = []
    c1: list[int] = []
    v1: list[float] = []
    r2: list[int] = []
    c2: list[int] = []
    v2: list[float] = []

    def _add(rs: list[int], cs: list[int], vs: list[float], i: int, cols: list[int], vals: list[float]) -> None:
        for col, val in zip(cols, vals):
            rs.append(i)
            cs.append(col)
            vs.append(val)

    for i in range(2, n_pts - 2):
        _add(r1, c1, v1, i, [i - 2, i - 1, i + 1, i + 2], [1.0, -8.0, 8.0, -1.0])
        _add(r2, c2, v2, i, [i - 2, i - 1, i, i + 1, i + 2], [-1.0, 16.0, -30.0, 16.0, -1.0])
    _add(r1, c1, v1, 0, [0, 1, 2, 3, 4], [-25.0, 48.0, -36.0, 16.0, -3.0])
    _add(r1, c1, v1, 1, [0, 1, 2, 3, 4], [-3.0, -10.0, 18.0, -6.0, 1.0])
    _add(r1, c1, v1, n_pts - 2, [n_pts - 5, n_pts - 4, n_pts - 3, n_pts - 2, n_pts - 1], [-1.0, 6.0, -18.0, 10.0, 3.0])
    _add(r1, c1, v1, n_pts - 1, [n_pts - 5, n_pts - 4, n_pts - 3, n_pts - 2, n_pts - 1], [3.0, -16.0, 36.0, -48.0, 25.0])
    _add(r2, c2, v2, 0, [0, 1, 2, 3, 4, 5], [45.0, -154.0, 214.0, -156.0, 61.0, -10.0])
    _add(r2, c2, v2, 1, [0, 1, 2, 3, 4, 5], [10.0, -15.0, -4.0, 14.0, -6.0, 1.0])
    _add(r2, c2, v2, n_pts - 2, [n_pts - 6, n_pts - 5, n_pts - 4, n_pts - 3, n_pts - 2, n_pts - 1], [1.0, -6.0, 14.0, -4.0, -15.0, 10.0])
    _add(r2, c2, v2, n_pts - 1, [n_pts - 6, n_pts - 5, n_pts - 4, n_pts - 3, n_pts - 2, n_pts - 1], [-10.0, 61.0, -156.0, 214.0, -154.0, 45.0])

    d1 = sparse.csc_matrix((np.array(v1, dtype=float) / (12.0 * h), (r1, c1)), shape=(n_pts, n_pts))
    d2 = sparse.csc_matrix((np.array(v2, dtype=float) / (12.0 * h * h), (r2, c2)), shape=(n_pts, n_pts))
    wt = np.full(n_pts, h, dtype=float)
    wt[0] = 0.5 * h
    wt[-1] = 0.5 * h
    return w, h, d1, d2, wt


# ==============================================================================
# UPSTREAM PROVENANCE VERIFICATION
# ==============================================================================
def verify_upstream_pins() -> dict[str, Any]:
    out: dict[str, Any] = {
        "verified": False,
        "probe54_script_sha256": None,
        "probe54_json_sha256": None,
        "probe54_payload_sha256": None,
        "probe54_run_valid": False,
        "stagec2_json_sha256": None,
        "stagec2_payload_sha256": None,
        "stagec2_run_valid": False,
        "reference_scalars": {},
        "errors": [],
    }
    try:
        p54_py_sha = _sha256_file(PROBE54_SCRIPT)
        p54_json_sha = _sha256_file(PROBE54_JSON)
        c2_json_sha = _sha256_file(STAGEC2_JSON)
        out["probe54_script_sha256"] = p54_py_sha
        out["probe54_json_sha256"] = p54_json_sha
        out["stagec2_json_sha256"] = c2_json_sha
        if p54_py_sha != PROBE54_SCRIPT_SHA256:
            out["errors"].append("probe54_script_sha256_mismatch")
        if p54_json_sha != PROBE54_JSON_SHA256:
            out["errors"].append("probe54_json_sha256_mismatch")
        if c2_json_sha != STAGEC2_JSON_SHA256:
            out["errors"].append("stagec2_json_sha256_mismatch")

        d54 = json.loads(PROBE54_JSON.read_text(encoding="utf-8"))
        dC2 = json.loads(STAGEC2_JSON.read_text(encoding="utf-8"))
        p54_pay = d54.get("payload_sha256")
        c2_pay = dC2.get("payload_sha256")
        out["probe54_payload_sha256"] = p54_pay
        out["probe54_run_valid"] = bool(d54.get("run_valid") is True)
        out["stagec2_payload_sha256"] = c2_pay
        out["stagec2_run_valid"] = bool(dC2.get("run_valid") is True)
        if p54_pay != PROBE54_PAYLOAD_SHA256:
            out["errors"].append("probe54_payload_sha256_mismatch")
        if c2_pay != STAGEC2_PAYLOAD_SHA256:
            out["errors"].append("stagec2_payload_sha256_mismatch")
        if not out["probe54_run_valid"]:
            out["errors"].append("probe54_run_valid_false")
        if not out["stagec2_run_valid"]:
            out["errors"].append("stagec2_run_valid_false")

        v54 = d54["modules"]["P54B"]["contenders"]["V2B_ZeroEps_AsymLocked"]
        sb = dC2["suite_b_metrics"]
        out["reference_scalars"] = {
            "p54_H_grad_red": float(v54["bvp_fine"]["H_grad_red"]),
            "p54_k_minus": float(v54["bvp_fine"]["k_minus"]),
            "p54_k_plus": float(v54["bvp_fine"]["k_plus"]),
            "p54_k_eff": float(v54["bvp_fine"]["k_eff_harmonic"]),
            "p54_Mpl4_geom_tot": float(v54["bvp_fine"]["Mpl4_geom_tot"]),
            "p54_sl_ext_m0_sq": float(v54["sl_ext"]["m0_sq"]),
            "p54_mD0": float(v54["modes_fine"]["mD0"]),
            "p54_I_gam_tot": float(v54["modes_fine"]["I_gam_tot"]),
            "p54_rs2_gamma_0p01": float(v54["rs2_crossover"]["gamma_uv_0p01"]),
            "p54_rs2_gamma_1p0": float(v54["rs2_crossover"]["gamma_mid_1p0"]),
            "p54_rs2_gamma_1000": float(v54["rs2_crossover"]["gamma_ir_1000"]),
            "c2_sl_ext_m0_sq": float(sb["sl_ext"]["m0Sq"]),
            "c2_k_minus": float(sb["rs2_zero_eps"]["k_minus"]),
            "c2_k_plus": float(sb["rs2_zero_eps"]["k_plus"]),
            "c2_k_eff": float(sb["rs2_zero_eps"]["k_eff"]),
        }
    except Exception as exc:
        out["errors"].append(f"upstream_load_exception:{type(exc).__name__}")
    out["verified"] = len(out["errors"]) == 0
    return out


# ==============================================================================
# MODULE P56A: SYMPY DERIVATIONS & CONDITIONAL BENCHMARKS (T1-T6)
# ==============================================================================
def run_p56a_sympy_proofs() -> dict[str, Any]:
    t0 = time.perf_counter()
    proofs: dict[str, Any] = {}

    w, q, M = sp.symbols("w q M", positive=True)
    eps, x = sp.symbols("eps x", real=True)
    A = sp.Function("A")(w)
    s0 = sp.Function("s0")(w)
    K = sp.Function("K")(s0)
    U = sp.Function("U")(s0)
    Phi = sp.Function("Phi")(w)
    Psi = sp.Function("Psi")(w)
    Chi = sp.Function("Chi")(w)
    dsig = sp.Function("dsig")(w)
    rho = sp.Function("rho")(w)
    pp = sp.Function("pp")(w)
    pw = sp.Function("pw")(w)
    hT = sp.Function("hT")(w)
    S = sp.Function("S")(w)

    # ------------------------------------------------------------------
    # T1: Direct Metric -> Christoffel -> Ricci -> All 6 Linearized 5D
    #     Einstein-Scalar Equations on Arbitrary Asymmetric Wall K(s)
    # ------------------------------------------------------------------
    ex = sp.exp(sp.I * q * x)
    e2A = sp.exp(2 * A)
    g = sp.diag(
        -e2A * (1 + 2 * eps * Phi * ex),
        e2A * (1 - 2 * eps * Psi * ex),
        e2A * (1 - 2 * eps * Psi * ex),
        e2A * (1 - 2 * eps * Psi * ex),
        1 + 2 * eps * Chi * ex,
    )
    coords = [sp.Symbol("t"), x, sp.Symbol("y"), sp.Symbol("z"), w]
    ginv = sp.diag(*[1 / g[i, i] for i in range(5)])
    dg = [[[sp.diff(g[i, j], coords[m]) for m in range(5)] for j in range(5)] for i in range(5)]
    gam = [
        [
            [
                sp.series(sp.Rational(1, 2) * ginv[m, m] * (dg[m][a][b] + dg[m][b][a] - dg[a][b][m]), eps, 0, 2).removeO()
                for b in range(5)
            ]
            for a in range(5)
        ]
        for m in range(5)
    ]

    def _ric(a: int, b: int) -> sp.Expr:
        expr = sp.Integer(0)
        for m in range(5):
            expr += sp.diff(gam[m][a][b], coords[m]) - sp.diff(gam[m][a][m], coords[b])
            for r_i in range(5):
                expr += gam[m][m][r_i] * gam[r_i][a][b] - gam[m][b][r_i] * gam[r_i][a][m]
        return sp.series(expr, eps, 0, 2).removeO()

    ric_d = [_ric(i, i) for i in range(5)]
    ric_14 = _ric(1, 4)
    r_sc = sp.series(sum(ginv[i, i] * ric_d[i] for i in range(5)), eps, 0, 2).removeO()
    g_mix = [sp.series(ginv[i, i] * ric_d[i] - sp.Rational(1, 2) * r_sc, eps, 0, 2).removeO() for i in range(5)]
    g_14 = sp.series(ginv[1, 1] * ric_14, eps, 0, 2).removeO()

    sig = s0 + eps * dsig * ex
    k_v, u_v = K.subs(s0, sig), U.subs(s0, sig)
    ds = [sp.diff(sig, c) for c in coords]
    kin = sum(ginv[i, i] * ds[i] ** 2 for i in range(5))
    t_s = [sp.series(k_v * ginv[i, i] * ds[i] ** 2 - (sp.Rational(1, 2) * k_v * kin + u_v), eps, 0, 2).removeO() for i in range(5)]
    t_14 = sp.series(k_v * ginv[1, 1] * ds[1] * ds[4], eps, 0, 2).removeO()

    def _lin1(expr: sp.Expr) -> sp.Expr:
        return sp.simplify(sp.diff(expr, eps).subs(eps, 0) / ex)

    Ap, App = sp.diff(A, w), sp.diff(A, w, 2)
    sp1, sp2 = sp.diff(s0, w), sp.diff(s0, w, 2)
    Kp, Up = sp.diff(K, s0), sp.diff(U, s0)
    bg = {
        App: -K * sp1**2 / (3 * M),
        Up: K * sp2 + sp.Rational(1, 2) * Kp * sp1**2 + 4 * Ap * K * sp1,
        U: sp.Rational(1, 2) * K * sp1**2 - 6 * M * Ap**2,
    }
    bg3 = dict(bg)
    bg3[sp.diff(A, w, 3)] = sp.diff(-K * sp1**2 / (3 * M), w)
    bg3[sp.diff(U, s0, 2)] = sp.diff(bg[Up], w).subs(bg) / sp1

    bg_e00 = sp.simplify((M * g_mix[0].subs(eps, 0) - t_s[0].subs(eps, 0)).subs(bg))
    bg_eww = sp.simplify((M * g_mix[4].subs(eps, 0) - t_s[4].subs(eps, 0)).subs(bg))

    piso = sp.Function("piso")(w)
    Qw = sp.Function("Qw")(w)
    qw_cons = {sp.diff(Qw, w): piso - 4 * Ap * Qw}

    e00 = sp.simplify((M * _lin1(g_mix[0]) - _lin1(t_s[0]) - (-rho)).subs(bg))
    e11 = sp.simplify((M * _lin1(g_mix[1]) - _lin1(t_s[1]) - piso).subs(bg))
    e22 = sp.simplify((M * _lin1(g_mix[2]) - _lin1(t_s[2]) - (piso + pp)).subs(bg))
    e33 = sp.simplify((M * _lin1(g_mix[3]) - _lin1(t_s[3]) - (piso + pp)).subs(bg))
    eww = sp.simplify((M * _lin1(g_mix[4]) - _lin1(t_s[4]) - pw).subs(bg))
    exw = sp.simplify((M * _lin1(g_14) - _lin1(t_14) - (-sp.I * q * sp.exp(-2 * A) * Qw)).subs(bg))

    chi_sol = sp.simplify(sp.solve(e11 - e22, Chi)[0])
    chi_expected = Psi - Phi - pp * e2A / (M * q**2)
    chi_diff = sp.simplify(chi_sol - chi_expected)

    dsig_sol = sp.simplify(sp.solve(exw, dsig)[0])
    ht_sub = {Phi: hT - S / 2, Psi: hT + S / 2, Chi: S - pp * e2A / (M * q**2)}
    e00_m_e22 = sp.simplify((e00 - e22).subs(ht_sub).doit())
    ht_pp_sol = sp.simplify(sp.solve(e00_m_e22, sp.diff(hT, w, 2))[0])
    ht_pp_exp = q**2 * sp.exp(-2 * A) * hT - 4 * Ap * sp.diff(hT, w) + (rho + piso + pp) / (2 * M)
    ht_diff = sp.simplify(ht_pp_sol - ht_pp_exp)

    eww_s = sp.simplify(
        eww.subs(dsig, dsig_sol).doit().subs(ht_sub).doit().subs(sp.diff(hT, w, 2), ht_pp_exp).subs(qw_cons).subs(bg3).subs(bg)
    )
    rp_over_r_sym = sp2 / sp1 + Kp * sp1 / (2 * K)
    lhs_s_exp = (
        -sp.diff(S, w, 2)
        + 2 * (rp_over_r_sym - Ap) * sp.diff(S, w)
        + (q**2 * sp.exp(-2 * A) + sp.Rational(4, 3) * K * sp1**2 / M + 4 * Ap * rp_over_r_sym) * S
    )
    rhs_s_exp = (
        -sp.Rational(4, 3) * (Ap + rp_over_r_sym) * sp.diff(hT, w)
        + (rho + 3 * piso + pp + 2 * pw) / (3 * M)
        - sp.Rational(4, 3) * (4 * Ap + rp_over_r_sym) * Qw / M
        + (e2A / (M * q**2))
        * (-2 * Ap * sp.diff(pp, w) + 4 * Ap * (rp_over_r_sym - Ap) * pp + sp.Rational(4, 3) * K * sp1**2 * pp / M)
    )
    eww_ratio = sp.simplify(eww_s / (lhs_s_exp - rhs_s_exp))
    eww_match = sp.simplify(eww_s - sp.Rational(3, 2) * M * (lhs_s_exp - rhs_s_exp))

    s_pp_sub = sp.solve(eww_s, sp.diff(S, w, 2))[0]
    e00_rem = sp.simplify(
        e00.subs(dsig, dsig_sol).doit().subs(ht_sub).doit().subs(sp.diff(hT, w, 2), ht_pp_exp).subs(sp.diff(S, w, 2), s_pp_sub).subs(qw_cons).subs(bg3).subs(bg)
    )
    e11_rem = sp.simplify(
        e11.subs(dsig, dsig_sol).doit().subs(ht_sub).doit().subs(sp.diff(hT, w, 2), ht_pp_exp).subs(sp.diff(S, w, 2), s_pp_sub).subs(qw_cons).subs(bg3).subs(bg)
    )
    e33_m_e22 = sp.simplify(e33 - e22)

    # Exact wall-displacement identity at pp = 0, Qw = 0: xi_wall = dsig/s0' = (3M/2) P_sl (V' + (2/3) e^{2A} hT')
    V_sym = e2A * S
    P_sl = sp.exp(-2 * A) / (K * sp1**2)
    xi_p0 = sp.simplify(
        (dsig_sol.subs(ht_sub).subs({pp: 0, Qw: 0}) / sp1) - sp.Rational(3, 2) * M * P_sl * (sp.diff(V_sym, w) + sp.Rational(2, 3) * e2A * sp.diff(hT, w))
    )

    # Exact contracted 5D Bianchi / linearized scalar EOM identity:
    # Linearizing (-1/sqrt(-g)) d_M(sqrt(-g) K g^{MN} d_N sig) + (1/2) K'(sig) (d sig)^2 + U'(sig) = +Jsig
    # (under nabla_M T_matter^M_w = +Jsig s0') gives:
    #   d_w(e^{4A} eww) - e^{4A} A'(e00 + e11 + e22 + e33) + i q e^{4A} exw = e^{4A} (delta E_sig - Jsig) s0' = 0.
    sqg = sp.exp(4 * A) * (1 + eps * (Phi - 3 * Psi + Chi) * ex)
    eom_sig_full = (
        -sum(sp.diff(sqg * k_v * ginv[i, i] * ds[i], coords[i]) for i in range(5)) / sqg
        + sp.Rational(1, 2) * sp.diff(K, s0).subs(s0, sig) * kin
        + sp.diff(U, s0).subs(s0, sig)
    )
    eom_sig_lin = _lin1(eom_sig_full).doit()
    # Matter conservation implies e^{4A} Jsig s0' = d_w(e^{4A} pw) + e^{4A} A'(rho - 3 piso - 2 pp) + q^2 e^{2A} Qw
    # Verify Bianchi: d_w(e^{4A} eww) - e^{4A} A'(e00 + e11 + e22 + e33) + i q e^{4A} exw == e^{4A} eom_sig_lin * sp1 - e4A_jsig_cons
    bianchi_lhs = (
        sp.diff(sp.exp(4 * A) * eww, w)
        - sp.exp(4 * A) * Ap * (e00 + e11 + e22 + e33)
        + sp.I * q * sp.exp(4 * A) * exw
    )
    e4A_jsig_cons = sp.diff(sp.exp(4 * A) * pw, w) + sp.exp(4 * A) * Ap * (rho - 3 * piso - 2 * pp) + q**2 * sp.exp(2 * A) * Qw
    bianchi_res = sp.simplify(
        (bianchi_lhs - (sp.exp(4 * A) * eom_sig_lin * sp1 - e4A_jsig_cons))
        .doit()
        .subs(sp.diff(U, s0, 2), sp.diff(bg[Up], w).subs(bg) / sp1)
        .subs(bg3)
        .subs(bg)
    )

    t1_ok = all(expr == 0 for expr in (bg_e00, bg_eww, chi_diff, ht_diff, eww_match, e00_rem, e11_rem, e33_m_e22, xi_p0, bianchi_res))
    proofs["T1_asymmetric_5d_einstein_scalar_decoupling_and_all6_eqs"] = {
        "passed": bool(t1_ok),
        "classification": "direct_metric_and_scalar_eom_derivation_from_5d_einstein_scalar_system",
        "bg_e00_res": str(bg_e00),
        "bg_eww_res": str(bg_eww),
        "chi_diff": str(chi_diff),
        "ht_decouple_diff": str(ht_diff),
        "eww_sl_match_diff": str(eww_match),
        "eww_factor": str(eww_ratio),
        "e00_auto_satisfied_res": str(e00_rem),
        "e11_auto_satisfied_res": str(e11_rem),
        "e33_minus_e22_res": str(e33_m_e22),
        "xi_wall_identity_diff": str(xi_p0),
        "bianchi_scalar_eom_res": str(bianchi_res),
    }

    # ------------------------------------------------------------------
    # T2: Exact 5D Gauge Invariance of Probe Overlap & Proper Thickness
    #     + Exact Exchange Amplitude Map S_exc/D = 1/(1+gamma) - 2/3
    # ------------------------------------------------------------------
    eta = sp.Function("eta")(w)
    xi_f = sp.Function("xi_f")(w)
    rho2, piso2, pp2, pw2, Qw2 = (
        sp.Function("rho2")(w),
        sp.Function("piso2")(w),
        sp.Function("pp2")(w),
        sp.Function("pw2")(w),
        sp.Function("Qw2")(w),
    )
    # 5D conservation for probe 2 with both isotropic (piso2, Qw2) and transverse (pp2) stress:
    #   d/dw(e^{4A} pw2) + e^{4A} A' (rho2 - 3 piso2 - 2 pp2) + q^2 e^{2A} Qw2 = e^{4A} Jsig2(q) s0'
    e4A_js2_sp = sp.diff(sp.exp(4 * A) * pw2, w) + sp.exp(4 * A) * Ap * (rho2 - 3 * piso2 - 2 * pp2) + q**2 * sp.exp(2 * A) * Qw2
    # Action interaction integrand I = e^{4A} [ rho2 Phi + (3 piso2 + 2 pp2) Psi - pw2 Chi - Jsig2(q) dsig ]
    # Under w -> w + eta e^{iqx}: Phi -> Phi + A' eta, Psi -> Psi - A' eta, Chi -> Chi + eta',
    # dsig -> dsig + s0' eta, and delta g_{xw} = i q eta adds +q^2 e^{2A} Qw2 eta.
    delta_I = (
        sp.exp(4 * A) * (rho2 * Ap * eta - (3 * piso2 + 2 * pp2) * Ap * eta - pw2 * sp.diff(eta, w))
        - e4A_js2_sp * eta
        + q**2 * sp.exp(2 * A) * Qw2 * eta
    )
    delta_I_totdiv = sp.simplify(delta_I + sp.diff(sp.exp(4 * A) * pw2 * eta, w))

    # Unitary-gauge form (at Qw2 = 0): I_raw = e^{4A}[rho2 Phi_u + (3 piso2 + 2 pp2) Psi_u - pw2 Chi_u] - d/dw(e^{4A} pw2 xi)
    I_raw = sp.exp(4 * A) * (rho2 * Phi + (3 * piso2 + 2 * pp2) * Psi - pw2 * Chi) - e4A_js2_sp.subs(Qw2, 0) * xi_f
    I_uni = (
        sp.exp(4 * A) * (rho2 * (Phi - Ap * xi_f) + (3 * piso2 + 2 * pp2) * (Psi + Ap * xi_f) - pw2 * (Chi - sp.diff(xi_f, w)))
        - sp.diff(sp.exp(4 * A) * pw2 * xi_f, w)
    )
    uni_diff = sp.simplify(I_raw - I_uni)

    # Proper slab thickness integrand chi_u = Chi - xi': delta_eta(Chi - xi') = eta' - eta' = 0
    chi_u_gauge = sp.simplify((Chi + sp.diff(eta, w)) - sp.diff(xi_f + eta, w) - (Chi - sp.diff(xi_f, w)))

    # Exchange amplitude map A = D (T_mn T'^mn - T T'/3) + S_exc T T'
    D_amp, S_amp, r_a, r_b = sp.symbols("D_amp S_amp r_a r_b", positive=True)
    # Static dust: T00 = r_a, T = -r_a => T_mn T'^mn - T T'/3 = (2/3) r_a r_b, T T' = r_a r_b
    A_mm = (sp.Rational(2, 3) * D_amp + S_amp) * r_a * r_b
    # Dust + null photon (T'00 = T'zz = r_b, T' = 0): T_mn T'^mn - T T'/3 = r_a r_b, T T' = 0
    A_mg = D_amp * r_a * r_b
    gam_exc = sp.simplify(A_mg / A_mm - 1)
    sd_from_gam = sp.simplify(1 / (1 + gam_exc) - sp.Rational(2, 3) - S_amp / D_amp)
    gam_uv_5d = sp.simplify(gam_exc.subs(S_amp, 0))
    gam_ir_4d = sp.simplify(gam_exc.subs(S_amp, -sp.Rational(1, 6) * D_amp))

    # Prescribed transverse traceless stress (T_00 = r_a, T_22 = T_33 = r_a/2 => T = 0) probed by dust & photon in 4D GR (S_exc = -D/6):
    # In the 4D GR limit (S_exc = -D/6): source-dust = D * r_a r_b vs dust-dust = (1/2) D * r_a r_b => active mass = 2.
    # For hT sourced by (rho + pp) = (3/2) rho, 2 hT = (3/2) * (2 Phi_N) = 3 Phi_N while Phi = 2 Phi_N => gamma_metric = (2 hT / Phi) - 1 = 1/2.
    A_tt_dust_4d = D_amp * (r_a * r_b) + (-sp.Rational(1, 6) * D_amp) * 0
    A_dust_dust_4d = A_mm.subs(S_amp, -sp.Rational(1, 6) * D_amp)
    active_mass_tt = sp.simplify(A_tt_dust_4d / A_dust_dust_4d)
    ht2_over_phi_tt = sp.simplify((sp.Rational(3, 2) * D_amp * r_a * r_b) / A_tt_dust_4d)
    gam_tt_4d = sp.simplify(ht2_over_phi_tt - 1)

    t2_ok = bool(
        delta_I_totdiv == 0
        and uni_diff == 0
        and chi_u_gauge == 0
        and sd_from_gam == 0
        and gam_uv_5d == sp.Rational(1, 2)
        and gam_ir_4d == 1
        and active_mass_tt == 2
        and gam_tt_4d == sp.Rational(1, 2)
    )
    proofs["T2_gauge_invariant_overlap_proper_thickness_and_exchange_map"] = {
        "passed": t2_ok,
        "classification": "direct_5d_diffeo_invariance_derivation_and_conditional_exchange_map_benchmark",
        "overlap_gauge_totdiv_res": str(delta_I_totdiv),
        "unitary_gauge_overlap_diff": str(uni_diff),
        "proper_thickness_gauge_diff": str(chi_u_gauge),
        "sd_from_gamma_identity_res": str(sd_from_gam),
        "gamma_uv_5d": str(gam_uv_5d),
        "gamma_ir_4d": str(gam_ir_4d),
        "transverse_traceless_active_mass_4d": str(active_mass_tt),
        "transverse_traceless_gamma_4d": str(gam_tt_4d),
    }

    # ------------------------------------------------------------------
    # T3: Two-Sided Asymmetric AdS_5 Exterior Bessels & Asymmetric
    #     Garriga-Tanaka Enhancement Factor eta_asym = (k_eff^3/2)(k_-^-3 + k_+^-3)
    # ------------------------------------------------------------------
    kp, km, bp, bm = sp.symbols("kp km bp bm", positive=True)
    bess_res: dict[str, str] = {}
    t3_bess_ok = True
    for side, k_s, b_s, sgn in (("right", kp, bp, +1), ("left", km, bm, -1)):
        a_ext = -sgn * k_s * w
        z_ext = sp.exp(-a_ext) / k_s
        ht_b = (z_ext**2) * sp.besselk(2, q * z_ext)
        ht_r = sp.simplify((sp.diff(ht_b, w, 2) + 4 * sp.diff(a_ext, w) * sp.diff(ht_b, w) - q**2 * sp.exp(-2 * a_ext) * ht_b).rewrite(sp.besselk))
        p_log = 2 * sgn * (k_s + b_s)

        def _ext_op(sc: sp.Expr) -> sp.Expr:
            vc = sp.exp(2 * a_ext) * sc
            return -sp.diff(vc, w, 2) - p_log * sp.diff(vc, w) + q**2 * sp.exp(-2 * a_ext) * vc

        s_pt = -sp.Rational(2, 3) * (z_ext**2) * sp.besselk(0, q * z_ext)
        sp_r = sp.simplify((_ext_op(s_pt) - sp.Rational(2, 3) * sp.exp(2 * a_ext) * p_log * sp.diff(ht_b, w)).rewrite(sp.besselk))
        nu = 1 + b_s / k_s
        s_hm = (z_ext ** (1 - b_s / k_s)) * sp.besselk(nu, q * z_ext)
        xb = q * z_ext
        sh_r = sp.simplify(
            _ext_op(s_hm)
            .subs({
                sp.besselk(nu + 2, xb): sp.besselk(nu, xb) + (2 * (nu + 1) / xb) * sp.besselk(nu + 1, xb),
                sp.besselk(nu - 2, xb): sp.besselk(nu, xb) - (2 * (nu - 1) / xb) * sp.besselk(nu - 1, xb),
            })
            .subs(sp.besselk(nu + 1, xb), sp.besselk(nu - 1, xb) + (2 * nu / xb) * sp.besselk(nu, xb))
        )
        # Verify exact logarithmic derivative formulas used by production code
        r12_sym = sp.besselk(1, xb) / sp.besselk(2, xb)
        r02_sym = sp.besselk(0, xb) / sp.besselk(2, xb)
        rnu_sym = sp.besselk(nu - 1, xb) / sp.besselk(nu, xb)
        dht_diff = sp.simplify((sp.diff(ht_b, w) / ht_b - (-sgn * q * sp.exp(-a_ext) * r12_sym)).rewrite(sp.besselk))
        dsh_diff = sp.simplify(
            (sp.diff(s_hm, w) / s_hm - (-sgn * (2 * b_s + q * sp.exp(-a_ext) * rnu_sym))).subs(
                sp.besselk(nu + 1, xb), sp.besselk(nu - 1, xb) + (2 * nu / xb) * sp.besselk(nu, xb)
            )
        )
        dsp_diff = sp.simplify(
            (sp.diff(s_pt, w) / ht_b - (-sp.Rational(2, 3) * sgn * (2 * k_s * r02_sym - q * sp.exp(-a_ext) * r12_sym))).rewrite(sp.besselk)
        )
        bess_res[f"{side}_hT_res"] = str(ht_r)
        bess_res[f"{side}_Spart_res"] = str(sp_r)
        bess_res[f"{side}_Shom_res"] = str(sh_r)
        bess_res[f"{side}_robin_diffs"] = [str(dht_diff), str(dsh_diff), str(dsp_diff)]
        if any(v != 0 for v in (ht_r, sp_r, sh_r, dht_diff, dsh_diff, dsp_diff)):
            t3_bess_ok = False

    # Asymmetric Garriga-Tanaka enhancement factor from small-q Bessel expansion of G_5(q) = 2/[q(R(q/k_-) + R(q/k_+))]
    k_eff_s = 2 * km * kp / (km + kp)
    L_q = sp.Symbol("L_q")
    R_ser_m = sp.series((sp.besselk(1, q / km) / sp.besselk(2, q / km)), q, 0, 4).removeO()
    R_ser_p = sp.series((sp.besselk(1, q / kp) / sp.besselk(2, q / kp)), q, 0, 4).removeO()
    G5_ser = sp.series(2 / (q * (R_ser_m + R_ser_p)), q, 0, 1).removeO()
    # Extract coefficient of q^{-2} (4D pole = 2 k_eff / q^2) and coefficient of ln(q) in G5_ser
    pole_coeff = sp.simplify(sp.limit(q**2 * G5_ser, q, 0))
    pole_ok = sp.simplify(pole_coeff - 2 * k_eff_s) == 0
    g5_sub_log = sp.expand(G5_ser.subs({sp.log(q / km): L_q - sp.log(km), sp.log(q / kp): L_q - sp.log(kp), sp.log(q): L_q}))
    c_log_g5 = sp.simplify(sp.diff(g5_sub_log, L_q))
    # Compare against symmetric thin-wall log coefficient (-1/k_eff) * eta_asym:
    eta_asym = sp.Rational(1, 2) * (k_eff_s**3) * (km ** (-3) + kp ** (-3))
    # In G5(q) = 2 k_eff / q^2 * [1 - (1/2) eta_asym (q/k_eff)^2 ln(q) + ...] => log coeff of G5 is -eta_asym / k_eff
    log_asym_res = sp.simplify(c_log_g5 - (-eta_asym / k_eff_s))
    eta_sym_val = sp.simplify(eta_asym.subs(kp, km))
    # Therefore cPhi_asym = (2/3) eta_asym, cPsi_asym = (1/3) eta_asym (cPhi / cPsi = 2)
    c_phi_asym = sp.Rational(2, 3) * eta_asym
    c_psi_asym = sp.Rational(1, 3) * eta_asym

    t3_ok = bool(t3_bess_ok and pole_ok and log_asym_res == 0 and eta_sym_val == 1 and sp.simplify(c_phi_asym / c_psi_asym - 2) == 0)
    proofs["T3_two_sided_asymmetric_ads5_bessels_and_gt_enhancement"] = {
        "passed": t3_ok,
        "classification": "direct_exterior_ads5_bessel_ode_and_small_q_asymptotic_derivation",
        **bess_res,
        "harmonic_pole_exact": bool(pole_ok),
        "asym_gt_log_coeff_res": str(log_asym_res),
        "eta_asym_symmetric_limit": str(eta_sym_val),
        "cPhi_over_cPsi": str(sp.simplify(c_phi_asym / c_psi_asym)),
    }

    # ------------------------------------------------------------------
    # T4: Exact On-Shell Conservation for Dirac, Z4-Bound Scalar (+ Laue
    #     Virial), Confined Null Photon, & Asymmetric Closure-A Obstruction
    # ------------------------------------------------------------------
    chiL, chiR = sp.Function("chiL")(w), sp.Function("chiR")(w)
    Meff = sp.Function("Meff")(s0)
    mD = sp.Symbol("mD", positive=True)
    dir_eom = {
        sp.diff(chiR, w): -mD * sp.exp(-A) * chiL + Meff * chiR,
        sp.diff(chiL, w): +mD * sp.exp(-A) * chiR - Meff * chiL,
    }
    e4A_rho_D = mD * sp.exp(-A) * (chiL**2 + chiR**2)
    e4A_pw_D = e4A_rho_D - 2 * Meff * chiL * chiR
    e4A_Jsig_sp_D = -2 * sp.diff(Meff, s0) * sp1 * chiL * chiR
    dir_cons_res = sp.simplify((sp.diff(e4A_pw_D, w) + Ap * e4A_rho_D - e4A_Jsig_sp_D).subs(dir_eom))

    f_m = sp.Function("f_m")(w)
    Z4 = sp.Function("Z4")(s0)
    om, m_ext_s = sp.symbols("om m_ext_s", positive=True)
    fp = sp.diff(f_m, w)
    e4A_rho_sc = sp.Rational(1, 2) * sp.exp(4 * A) * (Z4 * sp.exp(-2 * A) * om**2 * f_m**2 + Z4 * fp**2 + m_ext_s**2 * f_m**2)
    e4A_p_sc = sp.Rational(1, 2) * sp.exp(4 * A) * (Z4 * sp.exp(-2 * A) * om**2 * f_m**2 - Z4 * fp**2 - m_ext_s**2 * f_m**2)
    e4A_pw_sc = sp.Rational(1, 2) * sp.exp(4 * A) * (Z4 * sp.exp(-2 * A) * om**2 * f_m**2 + Z4 * fp**2 - m_ext_s**2 * f_m**2)
    e4A_Jsig_sc = sp.Rational(1, 2) * sp.exp(4 * A) * sp.diff(Z4, s0) * (sp.exp(-2 * A) * om**2 * f_m**2 - fp**2)
    eom_f = sp.diff(sp.exp(4 * A) * Z4 * fp, w) + sp.exp(4 * A) * (Z4 * sp.exp(-2 * A) * om**2 - m_ext_s**2) * f_m
    fpp_sub = sp.solve(eom_f, sp.diff(f_m, w, 2))[0]
    sc_cons_res = sp.simplify(
        (sp.diff(e4A_pw_sc, w) + Ap * (e4A_rho_sc - 3 * e4A_p_sc) - e4A_Jsig_sc * sp1).subs(sp.diff(f_m, w, 2), fpp_sub)
    )
    sc_virial_res = sp.simplify(2 * e4A_p_sc - (f_m * eom_f - sp.diff(sp.exp(4 * A) * Z4 * f_m * fp, w)))

    # Confined null photon zero mode stress: T^0_0 = -rho_g, T^z_z = +rho_g, T^x_x = T^y_y = T^w_w = 0, J_sig = 0
    # 5D w-conservation: d/dw(e^{4A} T^w_w) - e^{4A} A'(T^0_0 + T^x_x + T^y_y + T^z_z) = 0
    rho_g = sp.Function("rho_g")(w)
    phot_t00, phot_tzz = -rho_g, +rho_g
    phot_cons_res = sp.simplify(-sp.exp(4 * A) * Ap * (phot_t00 + phot_tzz))
    # Interaction: e^{4A}[(-T^0_0) Phi + T^z_z Psi] = 2 e^{4A} rho_g hT (purely spin-2)
    phot_int_res = sp.simplify((-phot_t00) * (hT - S / 2) + phot_tzz * (hT + S / 2) - 2 * rho_g * hT)

    # Asymmetric Closure-A global obstruction: when J_sig = 0 and p_perp = 0, d/dw(e^{4A} pw) = -e^{4A} A' rho,
    # so pw(+-inf) = 0 forces int_{-inf}^{+inf} e^{4A} A' rho dw = 0 (automatically satisfied only by parity on Z2 walls).
    t4_ok = all(expr == 0 for expr in (dir_cons_res, sc_cons_res, sc_virial_res, phot_cons_res, phot_int_res))
    proofs["T4_exact_onshell_dirac_scalar_photon_conservation"] = {
        "passed": bool(t4_ok),
        "classification": "direct_zero_transfer_onshell_eom_conservation_and_laue_virial_derivation",
        "dirac_5d_conservation_res": str(dir_cons_res),
        "scalar_z4_5d_conservation_res": str(sc_cons_res),
        "scalar_z4_4d_laue_virial_res": str(sc_virial_res),
        "photon_5d_conservation_res": str(phot_cons_res),
        "photon_pure_hT_coupling_res": str(phot_int_res),
    }

    # ------------------------------------------------------------------
    # T5: Exact 3D Uniform-Sphere Yukawa Thin-Shell Screening &
    #     Exact 3D Gaussian-Yukawa Fourier Identity
    # ------------------------------------------------------------------
    r_p, R_b, m_b, d_g = sp.symbols("r_p R_b m_b d_g", positive=True)
    # Direct 3D integration of (1 / ((4/3) pi R^3)) int_{ball} exp(-m |r - r'|)/|r - r'| d^3 r' for r > R:
    # Integrate spherical shell at radius s_r (0 < s_r < R) over polar angle u = cos(theta) in [-1, 1]:
    #   dist = sqrt(r^2 + s^2 - 2 r s u), d(dist)/du = -r s / dist => int_{-1}^1 e^{-m dist}/dist du = (e^{-m(r-s)} - e^{-m(r+s)}) / (m r s)
    s_r = sp.Symbol("s_r", positive=True)
    shell_int = (sp.exp(-m_b * (r_p - s_r)) - sp.exp(-m_b * (r_p + s_r))) / (m_b * r_p * s_r)
    ball_pot = sp.simplify(
        (3 / (4 * sp.pi * R_b**3)) * 2 * sp.pi * sp.integrate((s_r**2) * shell_int, (s_r, 0, R_b))
    )
    x_b = m_b * R_b
    phi_ball_exp = 3 * (x_b * sp.cosh(x_b) - sp.sinh(x_b)) / (x_b**3)
    ball_pot_res = sp.simplify((ball_pot - phi_ball_exp * sp.exp(-m_b * r_p) / r_p).rewrite(sp.exp))
    # Exact force ratio F_Yuk / F_Newt = (-d V_ball / dr) / (1/r^2) at r = R + d:
    f_yuk_ball = sp.simplify((-sp.diff(ball_pot, r_p)) * (r_p**2))
    f_surf = sp.simplify(f_yuk_ball.subs(r_p, R_b))
    # Large m R limit at surface r = R+: f_surf * (m R) -> 3/2
    f_surf_asym = sp.limit(sp.simplify(f_surf.rewrite(sp.exp)) * (m_b * R_b), R_b, sp.oo)
    # Large m R limit at fixed exterior gap d > 0 (r = R + d):
    f_gap = sp.simplify(f_yuk_ball.subs(r_p, R_b + d_g).rewrite(sp.exp))
    f_gap_asym = sp.limit(f_gap * (m_b * R_b) * sp.exp(m_b * d_g), R_b, sp.oo)
    # Also verify exact small-mR limit Phi_ball(x) -> 1 (point-source limit)
    phi_ball_pt = sp.limit(phi_ball_exp, m_b, 0)
    # Exact massive 3D Yukawa-Gaussian Helmholtz PDE check for arbitrary m_b > 0, rs_s > 0:
    #   (nabla^2 - m_b^2) V_YG(r) = -4 pi rho_Gauss(r) = -(4/(sqrt(pi) rs^3)) exp(-r^2/rs^2), plus m -> 0 limit erf(r/rs)/r.
    rs_s = sp.Symbol("rs_s", positive=True)
    yg_expr = (
        sp.exp(m_b**2 * rs_s**2 / 4)
        * (sp.exp(-m_b * r_p) * sp.erfc(m_b * rs_s / 2 - r_p / rs_s) - sp.exp(m_b * r_p) * sp.erfc(m_b * rs_s / 2 + r_p / rs_s))
        / (2 * r_p)
    )
    yg_helmholtz_res = sp.simplify(
        sp.diff(r_p * yg_expr, r_p, 2) / r_p
        - (m_b**2) * yg_expr
        + (4 / (sp.sqrt(sp.pi) * (rs_s**3))) * sp.exp(-(r_p**2) / (rs_s**2))
    )
    yg_m0 = sp.simplify((sp.limit(yg_expr, m_b, 0) - sp.erf(r_p / rs_s) / r_p).rewrite(sp.erf))

    t5_ok = bool(
        ball_pot_res == 0
        and f_surf_asym == sp.Rational(3, 2)
        and f_gap_asym == sp.Rational(3, 2)
        and phi_ball_pt == 1
        and yg_helmholtz_res == 0
        and yg_m0 == 0
    )
    proofs["T5_extended_sphere_thin_shell_yukawa_screening"] = {
        "passed": t5_ok,
        "classification": "direct_3d_spherical_yukawa_integration_and_massive_helmholtz_pde_derivation",
        "ball_potential_diff": str(ball_pot_res),
        "surface_thin_shell_coeff": str(f_surf_asym),
        "gap_thin_shell_coeff": str(f_gap_asym),
        "point_source_limit": str(phi_ball_pt),
        "yukawa_gauss_helmholtz_res": str(yg_helmholtz_res),
        "yukawa_gauss_m0_diff": str(yg_m0),
    }

    # ------------------------------------------------------------------
    # T6: Frozen-Slab (dsig = 0) Compatibility Obstruction & Massless
    #     Brans-Dicke Scalar Slip Obstruction gamma_BD = (1-a^2)/(1+a^2)
    # ------------------------------------------------------------------
    # Frozen dsig = 0 in Exw = 0 (at pp = 0, piso = 0, Qw = 0) forces S' + 2 A' S + (2/3) hT' = 0:
    s_p_frz = -2 * Ap * S - sp.Rational(2, 3) * sp.diff(hT, w)
    eww_frz = sp.simplify(
        eww.subs({dsig: 0, sp.diff(dsig, w): 0}).subs(ht_sub).doit().subs({pp: 0, piso: 0, pw: 0, Qw: 0}).subs(sp.diff(S, w), s_p_frz).subs(bg)
    )
    s_alg_frz = sp.solve(eww_frz, S)[0]
    compat_frz = sp.simplify(
        (sp.diff(s_alg_frz, w) - s_p_frz.subs(S, s_alg_frz))
        .subs(sp.diff(hT, w, 2), ht_pp_exp.subs({pp: 0, piso: 0}))
        .subs(bg)
    )
    compat_vac = sp.simplify(compat_frz.subs({sp1: 0, sp2: 0, rho: 0}))
    frz_obstructed = bool(compat_frz != 0 and compat_vac == 0)

    # Massless scalar (m_b = 0) with coupling alpha to dust (zero to photons):
    # Phi_eff = (1 + alpha^2) Phi_N, 2 hT = 2 Phi_N => gamma_BD = 2/(1 + alpha^2) - 1 = (1 - alpha^2)/(1 + alpha^2)
    alp_s = sp.Symbol("alp_s", positive=True)
    gam_bd = sp.simplify(2 / (1 + alp_s**2) - 1)
    gam_bd_diff = sp.simplify(gam_bd - (1 - alp_s**2) / (1 + alp_s**2))
    # Equivalently S_exc/D = -1/6 + (1/2) alpha^2 (since Phi = (1/2 + alpha^2/2) D_scale vs 2 hT = D_scale => 1/(1+gam) - 2/3 = (1+a^2)/2 - 2/3 = -1/6 + a^2/2)
    sd_bd = sp.simplify(1 / (1 + gam_bd) - sp.Rational(2, 3) - (-sp.Rational(1, 6) + alp_s**2 / 2))

    t6_ok = bool(frz_obstructed and gam_bd_diff == 0 and sd_bd == 0)
    proofs["T6_frozen_slab_and_brans_dicke_obstructions"] = {
        "passed": t6_ok,
        "classification": "direct_frozen_slab_compatibility_obstruction_and_conditional_brans_dicke_benchmark",
        "frozen_thick_wall_obstructed": frz_obstructed,
        "frozen_vacuum_ads5_compat_res": str(compat_vac),
        "brans_dicke_gamma_diff": str(gam_bd_diff),
        "brans_dicke_sd_diff": str(sd_bd),
    }

    return {
        "proofs": proofs,
        "all_passed": all(p["passed"] for p in proofs.values()),
        "passed_count": sum(1 for p in proofs.values() if p["passed"]),
        "total_count": len(proofs),
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# LIVE V2B_ZeroEps BACKGROUND, EXACT BVP SOURCES, & SPARSE COUPLED 5D SOLVER
# ==============================================================================
def _solve_v2b_background(l_bvp: float = 24.0, n_half_bvp: int = 301) -> tuple[dict[str, Any], dict[str, Any]]:
    spec = p54.CANONICAL_CONTENDER_SPECS["V2B_ZeroEps_AsymLocked"]
    model = p54._make_v2b_model(spec["eta_b"], spec["asym_ratio"], spec["M50_cubed"], spec["eps_core_red"])
    prev = None
    for eps_step in spec["continuation_eps"]:
        m_tmp = p54._make_v2b_model(spec["eta_b"], spec["asym_ratio"], spec["M50_cubed"], eps_step)
        prev = p54._solve_coupled_jordan_bvp(
            m_tmp, L_red=spec["L1"], n_half=spec["n_coarse"], prev_sol=None if prev is None else prev["_sol"]
        )
    bvp = p54._solve_coupled_jordan_bvp(model, L_red=l_bvp, n_half=n_half_bvp, prev_sol=prev["_sol"])
    return model, bvp


def _build_slab_bundle(model: dict[str, Any], bvp: dict[str, Any], n_pts: int, l_half: float) -> dict[str, Any]:
    sm = bvp["summary"]
    par = float(sm["eq_param"])
    M50 = float(sm["M50_cubed"])
    s_min, s_pls = float(sm["s_min"]), float(sm["s_pls"])
    w, h, d1, d2, wt = _build_fd4_sparse(n_pts, l_half)
    s, sp_v, A, Ap = p54._eval_sol_on_grid(bvp, w)
    F_v, Fp_v, _ = model["F_derivs"](s, par)
    _, _, K_v, dK_v = model["K_derivs"](s, par)
    VJ_v, dVJ_v = model["VJ_derivs"](s, par)
    dUE_v = (F_v ** (-5.0 / 3.0)) * dVJ_v - (5.0 / 3.0) * (F_v ** (-8.0 / 3.0)) * Fp_v * VJ_v
    spp_v = (dUE_v - 0.5 * dK_v * (sp_v**2) - 4.0 * Ap * K_v * sp_v) / K_v
    r_can = np.sqrt(K_v) * sp_v
    rp_over_r = spp_v / sp_v + 0.5 * (dK_v / K_v) * sp_v
    e2A, e4A, em2A = np.exp(2.0 * A), np.exp(4.0 * A), np.exp(-2.0 * A)
    Z4 = (((s - s_min) * (s_pls - s)) / (-s_min * s_pls)) ** 2
    dZ4_ds = 2.0 * (((s - s_min) * (s_pls - s)) / (-s_min * s_pls)) * ((s_min + s_pls - 2.0 * s) / (-s_min * s_pls))
    W_gam = Z4 * (F_v ** (-1.0 / 3.0))
    I_gam_box = float(np.sum(wt * W_gam))
    rho_gam = W_gam / (e4A * I_gam_box)

    k_m, k_p = float(sm["k_minus"]), float(sm["k_plus"])
    b_m, b_p = float(sm["beta_min"]), float(sm["beta_pls"])
    k_eff = float(sm["k_eff_harmonic"])
    l_eff = 1.0 / k_eff
    I_tot_fe = float(np.sum(wt * e2A) + e2A[0] / (2.0 * k_m) + e2A[-1] / (2.0 * k_p))
    G4 = 1.0 / (8.0 * math.pi * M50 * I_tot_fe)

    e4A_mid = 0.5 * (e4A[:-1] + e4A[1:]) / h
    diag_kh = np.zeros(n_pts, dtype=float)
    diag_kh[:-1] += e4A_mid
    diag_kh[1:] += e4A_mid
    K_h_sp = sparse.diags([-e4A_mid, diag_kh, -e4A_mid], [-1, 0, 1], format="csc")
    M_h_diag = wt * e2A
    L_S_base = (
        -d2
        + sparse.diags(2.0 * (rp_over_r - Ap)) @ d1
        + sparse.diags((4.0 / (3.0 * M50)) * (r_can**2) + 4.0 * Ap * rp_over_r)
    ).tolil()

    # Exact continuous face interval s(w_L) = -0.5*SB, s(w_R) = +0.5*SB for grid-independent proper thickness
    s_half = 0.5 * p54.SB
    w_L = float(spo.brentq(lambda x: float(p54._eval_sol_on_grid(bvp, np.array([x]))[0][0]) + s_half, -12.0, 0.0, xtol=1e-13))
    w_R = float(spo.brentq(lambda x: float(p54._eval_sol_on_grid(bvp, np.array([x]))[0][0]) - s_half, 0.0, 12.0, xtol=1e-13))
    H_face = w_R - w_L

    return {
        "n_pts": n_pts,
        "l_half": l_half,
        "w": w,
        "h": h,
        "d1": d1,
        "d2": d2,
        "wt": wt,
        "s": s,
        "sp": sp_v,
        "spp": spp_v,
        "A": A,
        "Ap": Ap,
        "F": F_v,
        "Fp": Fp_v,
        "K": K_v,
        "dK": dK_v,
        "r_can": r_can,
        "rp_over_r": rp_over_r,
        "e2A": e2A,
        "e4A": e4A,
        "em2A": em2A,
        "Z4": Z4,
        "dZ4_ds": dZ4_ds,
        "W_gam": W_gam,
        "I_gam_box": I_gam_box,
        "rho_gam": rho_gam,
        "M50": M50,
        "par": par,
        "s_min": s_min,
        "s_pls": s_pls,
        "k_m": k_m,
        "k_p": k_p,
        "b_m": b_m,
        "b_p": b_p,
        "nu_m": 1.0 + b_m / k_m,
        "nu_p": 1.0 + b_p / k_p,
        "k_eff": k_eff,
        "l_eff": l_eff,
        "I_tot_fe": I_tot_fe,
        "G4": G4,
        "K_h_sp": K_h_sp,
        "M_h_diag": M_h_diag,
        "L_S_base": L_S_base,
        "w_L": w_L,
        "w_R": w_R,
        "H_face": H_face,
        "i0": n_pts // 2,
        "idx_o": np.array([i for i in range(n_pts) if i != n_pts // 2], dtype=int),
    }


def _build_physical_sources(model: dict[str, Any], bvp: dict[str, Any], sb: dict[str, Any]) -> dict[str, dict[str, Any]]:
    w, h, d1, wt = sb["w"], sb["h"], sb["d1"], sb["wt"]
    s, sp_v, A, Ap = sb["s"], sb["sp"], sb["A"], sb["Ap"]
    F_v, Fp_v, e4A, em2A, Z4, dZ4_ds = sb["F"], sb["Fp"], sb["e4A"], sb["em2A"], sb["Z4"], sb["dZ4_ds"]
    par, s_min, s_pls = sb["par"], sb["s_min"], sb["s_pls"]
    l_half = sb["l_half"]
    n_pts = sb["n_pts"]

    def _cons_err_fd4(src: dict[str, Any]) -> float:
        # Static (q=0) 5D w-conservation for combined isotropic (piso) + transverse (pp) stress:
        #   d/dw(e^{4A} pw) + e^{4A} A' (rho - 3 piso - 2 pp) - e^{4A} Jsig s' = 0
        res = d1 @ (e4A * src["pw"]) + e4A * Ap * (src["rho"] - 3.0 * src["piso"] - 2.0 * src["pp"]) - e4A * src["Jsig"] * sp_v
        return float(np.max(np.abs(res)) / max(float(np.max(np.abs(e4A * src["rho"]))), 1e-30))

    z_arr = np.zeros(n_pts)
    sources: dict[str, dict[str, Any]] = {}

    # 1. WarpPeak_ClosureA: J_sig = 0, p_w(+-L) = 0, self-consistently centered at equilibrium w_eq
    wc_eq = float(spo.brentq(lambda wc: float(np.sum(wt * e4A * Ap * np.exp(-0.5 * ((w - wc) / 1.5) ** 2))), 5.0, 7.5, xtol=1e-13))
    raw_pk = np.exp(-0.5 * ((w - wc_eq) / 1.5) ** 2)
    rho_pk = raw_pk / float(np.sum(wt * e4A * raw_pk))
    e4A_pw_pk = spi.cumulative_trapezoid(-e4A * Ap * rho_pk, w, initial=0.0)
    pw_pk = e4A_pw_pk / e4A
    src_pk_d = {"rho": rho_pk, "piso": z_arr, "pp": z_arr, "pw": pw_pk, "Qw": z_arr, "Jsig": z_arr, "c0_cont": 0.0, "c2_cont": 0.0}
    sources["WarpPeak_ClosureA"] = {
        "name": "WarpPeak_ClosureA",
        **src_pk_d,
        "meta": {
            "w_eq": wc_eq,
            "centroid_w": float(np.sum(wt * w * e4A * rho_pk)),
            "pw_right_leak_rel": float(abs(pw_pk[-1]) / max(float(np.max(np.abs(pw_pk))), 1e-30)),
            "cons_err_fd4": _cons_err_fd4(src_pk_d),
        },
    }

    # 2 & 3. LeftFace_ClosureB (w = -5.5) & RightFace_ClosureB (w = +5.5)
    for nm, w0 in (("LeftFace_ClosureB", -5.5), ("RightFace_ClosureB", +5.5)):
        raw = np.exp(-0.5 * ((w - w0) / 1.5) ** 2)
        rho_c = raw / float(np.sum(wt * e4A * raw))
        js_c = Ap * rho_c / sp_v
        src_c = {"rho": rho_c, "piso": z_arr, "pp": z_arr, "pw": z_arr, "Qw": z_arr, "Jsig": js_c, "c0_cont": 0.0, "c2_cont": 0.0}
        sources[nm] = {
            "name": nm,
            **src_c,
            "meta": {
                "center_w": float(w0),
                "centroid_w": float(np.sum(wt * w * e4A * rho_c)),
                "cons_err_fd4": _cons_err_fd4(src_c),
            },
        }

    # 4. Exact Wilson-free on-shell Z4-bound 5D massive scalar (solve_bvp)
    w_seed = np.linspace(-l_half, l_half, 401)
    s_sd, _, A_sd, _ = p54._eval_sol_on_grid(bvp, w_seed)
    Z4_sd = (((s_sd - s_min) * (s_pls - s_sd)) / (-s_min * s_pls)) ** 2

    def _sc_ode(wv: np.ndarray, y: np.ndarray, p_arr: np.ndarray) -> np.ndarray:
        om2 = p_arr[0]
        sv, _, Av, _ = p54._eval_sol_on_grid(bvp, wv)
        z4v = (((sv - s_min) * (s_pls - sv)) / (-s_min * s_pls)) ** 2
        e4 = np.exp(4.0 * Av)
        e2 = np.exp(2.0 * Av)
        fv, pv, _ = y
        return np.vstack([pv / (e4 * z4v), -e4 * (z4v * np.exp(-2.0 * Av) * om2 - SCALAR_M_EXT**2) * fv, e2 * z4v * (fv**2)])

    def _sc_bc(ya: np.ndarray, yb: np.ndarray, _p: np.ndarray) -> np.ndarray:
        return np.array([ya[0], yb[0], ya[2], yb[2] - 1.0])

    f_sd = np.cos(0.5 * math.pi * w_seed / l_half) * np.exp(-0.5 * (w_seed / 4.0) ** 2)
    f_sd /= math.sqrt(float(spi.trapezoid(np.exp(2.0 * A_sd) * Z4_sd * (f_sd**2), w_seed)))
    P_sd = np.exp(4.0 * A_sd) * Z4_sd * np.gradient(f_sd, w_seed)
    N_sd = spi.cumulative_trapezoid(np.exp(2.0 * A_sd) * Z4_sd * (f_sd**2), w_seed, initial=0.0)
    sol_sc = spi.solve_bvp(_sc_ode, _sc_bc, w_seed, np.vstack([f_sd, P_sd, N_sd]), p=np.array([0.276**2]), tol=1e-11, max_nodes=12000)
    om0 = math.sqrt(float(sol_sc.p[0]))
    yS = sol_sc.sol(w)
    f0 = yS[0]
    fp0 = yS[1] / (e4A * Z4)
    rho_sc = 0.5 * (Z4 * em2A * (om0**2) * (f0**2) + Z4 * (fp0**2) + (SCALAR_M_EXT**2) * (f0**2))
    p_iso = 0.5 * (Z4 * em2A * (om0**2) * (f0**2) - Z4 * (fp0**2) - (SCALAR_M_EXT**2) * (f0**2))
    pw_sc = 0.5 * (Z4 * em2A * (om0**2) * (f0**2) + Z4 * (fp0**2) - (SCALAR_M_EXT**2) * (f0**2))
    Jsig_sc = 0.5 * dZ4_ds * (em2A * (om0**2) * (f0**2) - (fp0**2))
    M4_sc = float(np.sum(wt * e4A * rho_sc))
    rho_sc /= M4_sc
    p_iso /= M4_sc
    pw_sc /= M4_sc
    Jsig_sc /= M4_sc
    # Exact 5D-conserved isotropic Laue-virialized stress: T^1_1=T^2_2=T^3_3=p_iso, T^1_4=-i q e^{-2A} Qw
    # with e^{4A} Qw(w) = int_{-L}^w e^{4A} p_iso du (vanishing at +-L iff Laue virial int e^{4A} p_iso = 0).
    e4A_Qw_sc = spi.cumulative_trapezoid(e4A * p_iso, w, initial=0.0)
    Qw_sc = e4A_Qw_sc / e4A
    qw_leak_sc = float(abs(e4A_Qw_sc[-1]) / max(float(np.max(np.abs(e4A_Qw_sc))), 1e-30))
    cons_x_sc = float(np.max(np.abs(d1 @ (e4A * Qw_sc) - e4A * p_iso)) / max(float(np.max(np.abs(e4A * rho_sc))), 1e-30))
    # Complete local contact polynomial (c0_cont + c2_cont * q^2, identically zero in real space for r > 0):
    # includes both the algebraic Qw/(K s') term and the exact analytic q->inf limit of -q^2 e^{-2A} (Qw/s') * dsig_{O(1/q^2)}.
    hT1_sc = -sb["e2A"] * (rho_sc + p_iso) / (2.0 * sb["M50"])
    S1_sc = sb["e2A"] * (
        (rho_sc + 3.0 * p_iso + 2.0 * pw_sc) / (3.0 * sb["M50"])
        - (4.0 / (3.0 * sb["M50"])) * (4.0 * Ap + sb["rp_over_r"]) * Qw_sc
    )
    dsig1_sc = sb["M50"] * (3.0 * S1_sc * Ap + (d1 @ hT1_sc) + 1.5 * (d1 @ S1_sc)) / (sb["K"] * sp_v)
    c0_alg_sc = float(np.sum(wt * e4A * (-Jsig_sc * Qw_sc / (sb["K"] * sp_v))))
    c0_uv_sc = float(np.sum(wt * e4A * (-em2A * (Qw_sc / sp_v) * dsig1_sc)))
    c0_cont_sc = c0_alg_sc + c0_uv_sc
    c2_cont_sc = float(np.sum(wt * e4A * (-em2A * (Qw_sc**2) / (sb["K"] * (sp_v**2)))))
    src_sc = {"rho": rho_sc, "piso": p_iso, "pp": z_arr, "pw": pw_sc, "Qw": Qw_sc, "Jsig": Jsig_sc, "c0_cont": c0_cont_sc, "c2_cont": c2_cont_sc}
    sources["Scalar_Z4_Ground"] = {
        "name": "Scalar_Z4_Ground",
        **src_sc,
        "meta": {
            "bvp_converged": bool(sol_sc.success),
            "omega0": float(om0),
            "m_ext": float(SCALAR_M_EXT),
            "max_ode_res": float(np.max(np.abs(sol_sc.rms_residuals))),
            "virial_int_p": float(np.sum(wt * e4A * p_iso)),
            "Qw_right_leak_rel": qw_leak_sc,
            "cons_x_err_fd4": cons_x_sc,
            "centroid_w": float(np.sum(wt * w * e4A * rho_sc)),
            "cons_err_fd4": _cons_err_fd4(src_sc),
            "c0_cont_alg": c0_alg_sc,
            "c0_cont_uv": c0_uv_sc,
            "c0_cont_total": c0_cont_sc,
            "c2_cont": c2_cont_sc,
            "closure_assumption": SCALAR_CLOSURE_ASSUMPTION,
        },
    }

    # 5. Exact Wilson-free on-shell V2B Dirac bilayer ground state (solve_bvp)
    def _dir_ode(wv: np.ndarray, y: np.ndarray, p_arr: np.ndarray) -> np.ndarray:
        mD = p_arr[0]
        sv, _, Av, _ = p54._eval_sol_on_grid(bvp, wv)
        Fv, _, _ = model["F_derivs"](sv, par)
        Me = p54.DIRAC_MB * (1.0 - 2.0 * ((sv / p54.SB) ** 2)) * (Fv ** (-1.0 / 3.0))
        e_mA = np.exp(-Av)
        cL, cR, _ = y
        return np.vstack([-Me * cL + mD * e_mA * cR, +Me * cR - mD * e_mA * cL, cL**2 + cR**2])

    def _dir_bc(ya: np.ndarray, yb: np.ndarray, _p: np.ndarray) -> np.ndarray:
        return np.array([ya[1], yb[0], ya[2], yb[2] - 1.0])

    L0 = np.exp(-0.5 * ((w_seed + 6.0) / 1.5) ** 2)
    R0 = -np.exp(-0.5 * ((w_seed - 6.0) / 1.5) ** 2)
    n0 = math.sqrt(float(spi.trapezoid(L0**2 + R0**2, w_seed)))
    L0 /= n0
    R0 /= n0
    N0 = spi.cumulative_trapezoid(L0**2 + R0**2, w_seed, initial=0.0)
    sol_D = spi.solve_bvp(_dir_ode, _dir_bc, w_seed, np.vstack([L0, R0, N0]), p=np.array([6.8e-9]), tol=1e-10, max_nodes=12000)
    mD0 = float(sol_D.p[0])
    yD = sol_D.sol(w)
    chiL, chiR = yD[0], yD[1]
    Me = p54.DIRAC_MB * (1.0 - 2.0 * ((s / p54.SB) ** 2)) * (F_v ** (-1.0 / 3.0))
    dMe = p54.DIRAC_MB * (
        (-4.0 * s / (p54.SB**2)) * (F_v ** (-1.0 / 3.0))
        - (1.0 / 3.0) * (1.0 - 2.0 * ((s / p54.SB) ** 2)) * (F_v ** (-4.0 / 3.0)) * Fp_v
    )
    e4A_rho_D = mD0 * np.exp(-A) * (chiL**2 + chiR**2)
    M4_D = float(np.sum(wt * e4A_rho_D))
    rho_D = (e4A_rho_D / M4_D) / e4A
    pw_D = ((e4A_rho_D - 2.0 * Me * chiL * chiR) / M4_D) / e4A
    Jsig_D = ((-2.0 * dMe * chiL * chiR) / M4_D) / e4A
    src_D = {"rho": rho_D, "piso": z_arr, "pp": z_arr, "pw": pw_D, "Qw": z_arr, "Jsig": Jsig_D, "c0_cont": 0.0, "c2_cont": 0.0}
    # Analytic conservation check using exact BVP ODE derivatives dL, dR
    dL_ex = -Me * chiL + mD0 * np.exp(-A) * chiR
    dR_ex = +Me * chiR - mD0 * np.exp(-A) * chiL
    d_e4Apw_ex = (
        -Ap * e4A_rho_D
        + 2.0 * mD0 * np.exp(-A) * (chiL * dL_ex + chiR * dR_ex)
        - 2.0 * dMe * sp_v * chiL * chiR
        - 2.0 * Me * (dL_ex * chiR + chiL * dR_ex)
    ) / M4_D
    cons_D_analytic = float(np.max(np.abs(d_e4Apw_ex + e4A * Ap * rho_D - e4A * Jsig_D * sp_v)) / float(np.max(np.abs(e4A * rho_D))))
    sources["Dirac_Ground_Bilayer"] = {
        "name": "Dirac_Ground_Bilayer",
        **src_D,
        "meta": {
            "bvp_converged": bool(sol_D.success),
            "mD0": float(mD0),
            "max_ode_res": float(np.max(np.abs(sol_D.rms_residuals))),
            "centroid_w": float(np.sum(wt * w * e4A * rho_D)),
            "cons_err_analytic": cons_D_analytic,
            "cons_err_fd4": _cons_err_fd4(src_D),
        },
    }

    # 6. Must-fail control K4 source: Prescribed conserved transverse traceless stress
    #    (T^1_1=0, T^2_2=T^3_3=pp=0.5*rho => 4D trace T^mu_mu = 0; non-localized stress-preparation control, not an isolated Laue body).
    raw_tt = np.exp(-0.5 * (w / 2.0) ** 2)
    rho_tt = raw_tt / float(np.sum(wt * e4A * raw_tt))
    src_tt = {"rho": rho_tt, "piso": z_arr, "pp": 0.5 * rho_tt, "pw": z_arr, "Qw": z_arr, "Jsig": z_arr, "c0_cont": 0.0, "c2_cont": 0.0}
    sources["Kill_TransverseTraceless_Conserved"] = {
        "name": "Kill_TransverseTraceless_Conserved",
        **src_tt,
        "meta": {
            "centroid_w": float(np.sum(wt * w * e4A * rho_tt)),
            "cons_err_fd4": _cons_err_fd4(src_tt),
            "qualification": K4_SRC_QUAL,
        },
    }

    # 7. Centered Closure-B dust test apple at w = 0 (for probing K4 transverse traceless control)
    src_dust0 = {"rho": rho_tt, "piso": z_arr, "pp": z_arr, "pw": z_arr, "Qw": z_arr, "Jsig": Ap * rho_tt / sp_v, "c0_cont": 0.0, "c2_cont": 0.0}
    sources["DustProbe_w0"] = {
        "name": "DustProbe_w0",
        **src_dust0,
        "meta": {"centroid_w": float(np.sum(wt * w * e4A * rho_tt)), "cons_err_fd4": _cons_err_fd4(src_dust0)},
    }
    return sources


def _solve_q_batch(sb: dict[str, Any], q: complex, srcs: list[dict[str, Any]]) -> list[dict[str, np.ndarray]]:
    """Solve coupled asymmetric thick-wall (hT, S, Phi, Psi, Chi, dsig) at complex or real q for a batch of sources."""
    n_pts = sb["n_pts"]
    d1, wt = sb["d1"], sb["wt"]
    A, Ap, sp_v, K_v, r_can, rp_over_r = sb["A"], sb["Ap"], sb["sp"], sb["K"], sb["r_can"], sb["rp_over_r"]
    e2A, e4A, em2A, M50 = sb["e2A"], sb["e4A"], sb["em2A"], sb["M50"]
    k_m, k_p, b_m, b_p, nu_m, nu_p = sb["k_m"], sb["k_p"], sb["b_m"], sb["b_p"], sb["nu_m"], sb["nu_p"]
    idx_o = sb["idx_o"]

    z_m, z_p = math.exp(-A[0]) / k_m, math.exp(-A[-1]) / k_p
    x_m, x_p = q * z_m, q * z_p
    r12_m, r12_p = _besselk_ratio_prev_c(2.0, x_m), _besselk_ratio_prev_c(2.0, x_p)
    r02_m, r02_p = _besselk_ratio_prev_c(1.0, x_m) * r12_m, _besselk_ratio_prev_c(1.0, x_p) * r12_p
    rnu_m, rnu_p = _besselk_ratio_prev_c(nu_m, x_m), _besselk_ratio_prev_c(nu_p, x_p)

    b_m_h = e4A[0] * q * math.exp(-A[0]) * r12_m
    b_p_h = e4A[-1] * q * math.exp(-A[-1]) * r12_p
    q2 = q * q

    m_ext = sb["M_h_diag"].astype(complex)
    m_ext[0] += b_m_h / q2
    m_ext[-1] += b_p_h / q2
    m_tot = complex(np.sum(m_ext))
    m1 = m_ext[idx_o]
    a11 = sb["K_h_sp"][idx_o, :][:, idx_o].astype(complex) + sparse.diags(q2 * m1, format="csc")
    lu11 = splu(a11)
    u1 = lu11.solve(m1)
    denom = 1.0 - (q2 / m_tot) * complex(np.dot(m1, u1))

    l_s = (sb["L_S_base"].astype(complex) + sparse.diags(q2 * em2A)).tolil()
    lam_m = +2.0 * b_m + q * math.exp(-A[0]) * rnu_m
    lam_p = -2.0 * b_p - q * math.exp(-A[-1]) * rnu_p
    l_s[0, :] = d1[0, :]
    l_s[0, 0] -= lam_m
    l_s[-1, :] = d1[-1, :]
    l_s[-1, -1] -= lam_p
    lu_s = splu(l_s.tocsc())

    outs: list[dict[str, np.ndarray]] = []
    for src in srcs:
        piso = src["piso"]
        pp = src["pp"]
        Qw = src["Qw"]
        rhs_h = -(1.0 / (2.0 * M50)) * wt * e4A * (src["rho"] + piso + pp)
        rhs_tot = complex(np.sum(rhs_h))
        rhs1 = rhs_h[idx_o] - (rhs_tot / m_tot) * m1
        y1 = lu11.solve(rhs1)
        dh1 = y1 + ((q2 / m_tot) * complex(np.dot(m1, y1)) / denom) * u1
        c0_hat = (rhs_tot - q2 * complex(np.dot(m1, dh1))) / m_tot
        dh = np.zeros(n_pts, dtype=complex)
        dh[idx_o] = dh1
        hT = c0_hat / q2 + dh
        hT_p = d1 @ dh

        pp_p = d1 @ pp
        rhs_s = (
            -(4.0 / 3.0) * (Ap + rp_over_r) * hT_p
            + (1.0 / (3.0 * M50)) * (src["rho"] + 3.0 * piso + pp + 2.0 * src["pw"])
            - (4.0 / (3.0 * M50)) * (4.0 * Ap + rp_over_r) * Qw
            + (e2A / (M50 * q2))
            * (-2.0 * Ap * pp_p + 4.0 * Ap * (rp_over_r - Ap) * pp + (4.0 / (3.0 * M50)) * (r_can**2) * pp)
        )
        sp_m = -(2.0 / 3.0) * r02_m * hT[0]
        spp_m = +(2.0 / 3.0) * (2.0 * k_m * r02_m - q * math.exp(-A[0]) * r12_m) * hT[0]
        rhs_s[0] = spp_m - lam_m * sp_m
        sp_p = -(2.0 / 3.0) * r02_p * hT[-1]
        spp_p = -(2.0 / 3.0) * (2.0 * k_p * r02_p - q * math.exp(-A[-1]) * r12_p) * hT[-1]
        rhs_s[-1] = spp_p - lam_p * sp_p
        S = lu_s.solve(rhs_s)

        Phi = hT - 0.5 * S
        Psi = hT + 0.5 * S
        Chi = S - e2A * pp / (M50 * q2)
        Phi_p = hT_p - 0.5 * (d1 @ S)
        Psi_p = hT_p + 0.5 * (d1 @ S)
        dsig = (M50 * (3.0 * Chi * Ap - Phi_p + 2.0 * Psi_p) + Qw) / (K_v * sp_v)
        outs.append({"q": q, "hT": hT, "hT_p": hT_p, "S": S, "Phi": Phi, "Psi": Psi, "Chi": Chi, "dsig": dsig})
    return outs


def _overlap_amp(sb: dict[str, Any], sol1: dict[str, Any], src2: dict[str, Any], subtract_contact: bool = False) -> complex:
    q = complex(sol1["q"])
    q2 = q * q
    js2_q = src2["Jsig"] + q2 * sb["em2A"] * src2["Qw"] / sb["sp"]
    amp = complex(
        np.sum(
            sb["wt"]
            * sb["e4A"]
            * (
                src2["rho"] * sol1["Phi"]
                + (3.0 * src2["piso"] + 2.0 * src2["pp"]) * sol1["Psi"]
                - src2["pw"] * sol1["Chi"]
                - js2_q * sol1["dsig"]
            )
        )
    )
    if subtract_contact:
        amp -= src2["c0_cont"] + q2 * src2["c2_cont"]
    return amp


def _photon_amp(sb: dict[str, Any], sol1: dict[str, np.ndarray]) -> complex:
    return complex(np.sum(sb["wt"] * sb["e4A"] * sb["rho_gam"] * (sol1["Phi"] + sol1["Psi"])))


def _coincident_hT_amp(sb: dict[str, Any], sol1: dict[str, np.ndarray], src2: dict[str, Any]) -> complex:
    return complex(np.sum(sb["wt"] * sb["e4A"] * src2["rho"] * (sol1["Phi"] + sol1["Psi"])))


def _proper_dlnH(sb: dict[str, Any], sol: dict[str, np.ndarray]) -> complex:
    xi = sol["dsig"] / sb["sp"]
    chi_u = sol["Chi"] - (sb["d1"] @ xi)
    cs_r = CubicSpline(sb["w"], chi_u.real, bc_type="not-a-knot")
    cs_i = CubicSpline(sb["w"], chi_u.imag, bc_type="not-a-knot")
    return complex(float(cs_r.integrate(sb["w_L"], sb["w_R"])), float(cs_i.integrate(sb["w_L"], sb["w_R"]))) / sb["H_face"]


def _verify_raw_5_einstein_residuals(
    sb: dict[str, Any], q_val: float, src: dict[str, Any], sol: dict[str, Any], omit_pp: bool = False
) -> dict[str, float]:
    """Independently evaluate all 5 raw linearized 5D Einstein equations (E00, E11, E22, Eww, Exw)
    with equation-specific operator scales, source-normalized scales, algebraic stress combinations
    (E00-E22, E11-E22), and independent 2nd-order central-difference Exw_fd2."""
    d1, d2, h = sb["d1"], sb["d2"], sb["h"]
    A, Ap, sp_v, spp_v, K_v, dK_v, em2A, M50 = sb["A"], sb["Ap"], sb["sp"], sb["spp"], sb["K"], sb["dK"], sb["em2A"], sb["M50"]
    App = -K_v * (sp_v**2) / (3.0 * M50)
    dUE = K_v * spp_v + 0.5 * dK_v * (sp_v**2) + 4.0 * Ap * K_v * sp_v
    q2 = q_val * q_val

    Phi, Psi, Chi, dsig = sol["Phi"].real, sol["Psi"].real, sol["Chi"].real, sol["dsig"].real
    hT_p = sol["hT_p"].real
    S = sol["S"].real
    S_p = d1 @ S
    S_pp = d2 @ S
    hT_pp = d1 @ hT_p
    Phi_p, Psi_p = hT_p - 0.5 * S_p, hT_p + 0.5 * S_p
    Phi_pp, Psi_pp = hT_pp - 0.5 * S_pp, hT_pp + 0.5 * S_pp
    Chi_p = d1 @ Chi
    dsig_p = d1 @ dsig

    # Raw linearized scalar stress dT^M_N(sig)
    dT00_s = -K_v * sp_v * dsig_p + K_v * (sp_v**2) * Chi - (0.5 * dK_v * (sp_v**2) + dUE) * dsig
    dTww_s = +K_v * sp_v * dsig_p - K_v * (sp_v**2) * Chi + (0.5 * dK_v * (sp_v**2) - dUE) * dsig

    # Raw linearized 5D Einstein tensor dG^M_N (matching T1 exact SymPy formulas)
    dG00 = -3.0 * Psi_pp - 12.0 * Ap * Psi_p - 3.0 * Ap * Chi_p - (12.0 * Ap**2 + 6.0 * App) * Chi + em2A * q2 * (2.0 * Psi - Chi)
    dG11 = (Phi_pp - 2.0 * Psi_pp) + 4.0 * Ap * (Phi_p - 2.0 * Psi_p) - 3.0 * Ap * Chi_p - (12.0 * Ap**2 + 6.0 * App) * Chi
    dG22 = dG11 + em2A * q2 * (Psi - Phi - Chi)
    dGww = 3.0 * Ap * (Phi_p - 3.0 * Psi_p) - 12.0 * (Ap**2) * Chi + em2A * q2 * (2.0 * Psi - Phi)

    # Independent 2nd-order central-difference derivative on reconstructed Phi, Psi for Exw (decoupled from FD4 solver)
    Phi_p2 = (Phi[2:] - Phi[:-2]) / (2.0 * h)
    Psi_p2 = (Psi[2:] - Psi[:-2]) / (2.0 * h)
    Exw_fd2 = M50 * (3.0 * Chi[1:-1] * Ap[1:-1] - Phi_p2 + 2.0 * Psi_p2) + src["Qw"][1:-1] - K_v[1:-1] * sp_v[1:-1] * dsig[1:-1]

    pp_used = np.zeros_like(src["pp"]) if omit_pp else src["pp"]
    E00_res = M50 * dG00 - dT00_s + src["rho"]
    E11_res = M50 * dG11 - dT00_s - src["piso"]
    E22_res = M50 * dG22 - dT00_s - src["piso"] - pp_used
    Eww_res = M50 * dGww - dTww_s - src["pw"]
    E00_m_E22_res = M50 * (dG00 - dG22) + src["rho"] + src["piso"] + pp_used
    E11_m_E22_res = M50 * (dG11 - dG22) + pp_used

    sl = slice(4, -4)
    sc_src = max(
        float(np.max(np.abs(src["rho"][sl]))),
        float(np.max(np.abs(src["piso"][sl]))),
        float(np.max(np.abs(src["pp"][sl]))),
        float(np.max(np.abs(src["pw"][sl]))),
        1e-30,
    )
    sc_e00 = max(float(np.max(np.abs(M50 * dG00[sl]))), float(np.max(np.abs(dT00_s[sl]))), sc_src)
    sc_e11 = max(float(np.max(np.abs(M50 * dG11[sl]))), float(np.max(np.abs(dT00_s[sl]))), sc_src)
    sc_e22 = max(float(np.max(np.abs(M50 * dG22[sl]))), float(np.max(np.abs(dT00_s[sl]))), sc_src)
    sc_eww = max(float(np.max(np.abs(M50 * dGww[sl]))), float(np.max(np.abs(dTww_s[sl]))), sc_src)
    sc_xw = max(float(np.max(np.abs(K_v[sl] * sp_v[sl] * dsig[sl]))), 1e-30)
    return {
        "n_pts": int(sb["n_pts"]),
        "q": float(q_val),
        "src_scale": sc_src,
        "op_scale_e00": sc_e00,
        "op_scale_e11": sc_e11,
        "op_scale_e22": sc_e22,
        "op_scale_eww": sc_eww,
        "exw_scale": sc_xw,
        "E00_rel_op": float(np.max(np.abs(E00_res[sl])) / sc_e00),
        "E11_rel_op": float(np.max(np.abs(E11_res[sl])) / sc_e11),
        "E22_rel_op": float(np.max(np.abs(E22_res[sl])) / sc_e22),
        "Eww_rel_op": float(np.max(np.abs(Eww_res[sl])) / sc_eww),
        "E00_rel_src": float(np.max(np.abs(E00_res[sl])) / sc_src),
        "E11_rel_src": float(np.max(np.abs(E11_res[sl])) / sc_src),
        "E22_rel_src": float(np.max(np.abs(E22_res[sl])) / sc_src),
        "Eww_rel_src": float(np.max(np.abs(Eww_res[sl])) / sc_src),
        "E00_m_E22_rel_src": float(np.max(np.abs(E00_m_E22_res[sl])) / sc_src),
        "E11_m_E22_rel_src": float(np.max(np.abs(E11_m_E22_res[sl])) / sc_src),
        "Exw_rel_fd2": float(np.max(np.abs(Exw_fd2[3:-3])) / sc_xw),
    }


def _solve_flat5d_raw_coupled(n_pts: int, l_half: float, M50: float, q_val: float, rho_w: np.ndarray) -> dict[str, float]:
    """Raw 2N x 2N coupled flat-5D longitudinal-gauge Einstein solver (Chi = Psi - Phi, A === 0, zero hardcoded gamma)."""
    w = np.linspace(-l_half, l_half, n_pts)
    h = 2.0 * l_half / (n_pts - 1.0)
    wt = np.full(n_pts, h)
    wt[0] = wt[-1] = 0.5 * h
    e_mid = np.full(n_pts - 1, 1.0 / h)
    diag_k = np.zeros(n_pts)
    diag_k[:-1] += e_mid
    diag_k[1:] += e_mid
    K_r = sparse.diags([-e_mid, diag_k, -e_mid], [-1, 0, 1], format="lil")
    K_r[0, 0] += q_val
    K_r[-1, -1] += q_val
    K_r = K_r.tocsc()
    M_sp = sparse.diags(wt, format="csc")
    A_op = K_r + (q_val**2) * M_sp
    # Eq 1 (M G^0_0 = -rho):    M [ q^2 M_sp Phi + (3 K_r + q^2 M_sp) Psi ] = -wt * rho
    # Eq 2 (-G^2_2 - G^w_w = 0): A_op Phi - 2 A_op Psi = 0 (under implemented sign conventions)
    b11 = M50 * (q_val**2) * M_sp
    b12 = M50 * (3.0 * K_r + (q_val**2) * M_sp)
    mat = sparse.bmat([[b11, b12], [A_op, -2.0 * A_op]], format="csc")
    rhs = np.concatenate([-wt * rho_w, np.zeros(n_pts)])
    sol = splu(mat).solve(rhs)
    phi_v, psi_v = sol[:n_pts], sol[n_pts:]
    phi_eff = float(np.sum(wt * rho_w * phi_v))
    ht2_eff = float(np.sum(wt * rho_w * (phi_v + psi_v)))
    gam = ht2_eff / phi_eff - 1.0
    sd = 1.0 / (1.0 + gam) - 2.0 / 3.0
    gww_res = float(np.max(np.abs((q_val**2) * (2.0 * psi_v - phi_v))) / max(float(np.max(np.abs((q_val**2) * phi_v))), 1e-30))
    return {"q": float(q_val), "phi_eff": phi_eff, "ht2_eff": ht2_eff, "gamma": gam, "S_over_D": sd, "gww_rel_res": gww_res}


# ==============================================================================
# MODULE P56B: LIVE ASYMMETRIC THICK-WALL M-G3 COMPUTATIONS
# ==============================================================================
def run_p56b_numerics(up_pins: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    model, bvp = _solve_v2b_background(l_bvp=24.0, n_half_bvp=301)
    sm = bvp["summary"]
    ref = up_pins["reference_scalars"]

    # Build primary (N=541, L=18), coarse (N=361, L=18), fine (N=721, L=18), high-res PDE (N=1441, L=18), and extended-box (N=661, L=22) bundles
    sb = _build_slab_bundle(model, bvp, N_PROD, L_PROD)
    sb_coarse = _build_slab_bundle(model, bvp, N_COARSE, L_PROD)
    sb_fine = _build_slab_bundle(model, bvp, N_FINE, L_PROD)
    sb_pde = _build_slab_bundle(model, bvp, N_PDE, L_PROD)
    sb_box2 = _build_slab_bundle(model, bvp, N_BOX2, L_BOX2)

    srcs = _build_physical_sources(model, bvp, sb)
    srcs_coarse = _build_physical_sources(model, bvp, sb_coarse)
    srcs_fine = _build_physical_sources(model, bvp, sb_fine)
    srcs_pde = _build_physical_sources(model, bvp, sb_pde)
    srcs_box2 = _build_physical_sources(model, bvp, sb_box2)

    src_pk = srcs["WarpPeak_ClosureA"]
    src_L = srcs["LeftFace_ClosureB"]
    src_R = srcs["RightFace_ClosureB"]
    src_sc = srcs["Scalar_Z4_Ground"]
    src_D0 = srcs["Dirac_Ground_Bilayer"]
    src_tt = srcs["Kill_TransverseTraceless_Conserved"]
    src_dust0 = srcs["DustProbe_w0"]
    primary_list = [src_pk, src_L, src_R, src_sc, src_D0]

    # ------------------------------------------------------------------
    # P56B.1: Background Cross-Check, Sources, & All-5 Raw Einstein PDE Checks
    # ------------------------------------------------------------------
    bg_xcheck = {
        "M50_cubed": sb["M50"],
        "H_grad_red": float(sm["H_grad_red"]),
        "H_grad_rel_diff_p54": abs(float(sm["H_grad_red"]) - ref["p54_H_grad_red"]) / ref["p54_H_grad_red"],
        "k_minus": sb["k_m"],
        "k_plus": sb["k_p"],
        "k_eff": sb["k_eff"],
        "l_eff": sb["l_eff"],
        "k_eff_rel_diff_p54": abs(sb["k_eff"] - ref["p54_k_eff"]) / ref["p54_k_eff"],
        "k_eff_rel_diff_c2": abs(sb["k_eff"] - ref["c2_k_eff"]) / ref["c2_k_eff"],
        "I_tot_fe": sb["I_tot_fe"],
        "I_tot_rel_diff_p54": abs(sb["I_tot_fe"] - ref["p54_Mpl4_geom_tot"]) / ref["p54_Mpl4_geom_tot"],
        "G4_unfitted": sb["G4"],
        "H_face_proper": sb["H_face"],
        "mD0_bvp": srcs["Dirac_Ground_Bilayer"]["meta"]["mD0"],
        "mD0_rel_diff_p54": abs(srcs["Dirac_Ground_Bilayer"]["meta"]["mD0"] - ref["p54_mD0"]) / ref["p54_mD0"],
        "I_gam_box": sb["I_gam_box"],
        "I_gam_rel_diff_p54": abs(sb["I_gam_box"] - ref["p54_I_gam_tot"]) / ref["p54_I_gam_tot"],
        "ham_rel_max": float(sm["ham_rel_max"]),
    }

    # Evaluate raw 5-Eq Einstein residuals on N_PDE = 1441 (< 1e-6 operator-normalized for 2nd-order diagonal
    # E00/E11/E22, < 1e-3 for 1st-order Eww & Exw_fd2, and < 5e-3 source-normalized across all 4 equations),
    # plus 3-grid convergence (541 -> 721 -> 1441) and deliberately-omitted-pp negative check on K4.
    q_pde_chk = 1.0 * sb["k_eff"]
    sols_pde = _solve_q_batch(
        sb_pde,
        complex(q_pde_chk),
        [
            srcs_pde["WarpPeak_ClosureA"],
            srcs_pde["Scalar_Z4_Ground"],
            srcs_pde["Dirac_Ground_Bilayer"],
            srcs_pde["Kill_TransverseTraceless_Conserved"],
        ],
    )
    pde_residuals = {
        "WarpPeak_ClosureA": _verify_raw_5_einstein_residuals(sb_pde, q_pde_chk, srcs_pde["WarpPeak_ClosureA"], sols_pde[0]),
        "Scalar_Z4_Ground": _verify_raw_5_einstein_residuals(sb_pde, q_pde_chk, srcs_pde["Scalar_Z4_Ground"], sols_pde[1]),
        "Dirac_Ground_Bilayer": _verify_raw_5_einstein_residuals(sb_pde, q_pde_chk, srcs_pde["Dirac_Ground_Bilayer"], sols_pde[2]),
        "Kill_TransverseTraceless_Conserved": _verify_raw_5_einstein_residuals(
            sb_pde, q_pde_chk, srcs_pde["Kill_TransverseTraceless_Conserved"], sols_pde[3]
        ),
    }
    # Deliberately-omitted-stress negative test: omit pp from E22 checker on K4 to prove source-level sensitivity
    pde_k4_omit_pp = _verify_raw_5_einstein_residuals(
        sb_pde, q_pde_chk, srcs_pde["Kill_TransverseTraceless_Conserved"], sols_pde[3], omit_pp=True
    )
    omitted_stress_check = {
        "E22_with_pp_rel_src": pde_residuals["Kill_TransverseTraceless_Conserved"]["E22_rel_src"],
        "E22_omit_pp_rel_src": pde_k4_omit_pp["E22_rel_src"],
        "E22_omit_jump_factor": pde_k4_omit_pp["E22_rel_src"] / max(pde_residuals["Kill_TransverseTraceless_Conserved"]["E22_rel_src"], 1e-30),
        "E11_m_E22_with_pp_rel_src": pde_residuals["Kill_TransverseTraceless_Conserved"]["E11_m_E22_rel_src"],
        "E11_m_E22_omit_pp_rel_src": pde_k4_omit_pp["E11_m_E22_rel_src"],
    }
    sol_pk_541_chk = _solve_q_batch(sb, complex(q_pde_chk), [src_pk])[0]
    sol_pk_721_chk = _solve_q_batch(sb_fine, complex(q_pde_chk), [srcs_fine["WarpPeak_ClosureA"]])[0]
    pde_res_541_pk = _verify_raw_5_einstein_residuals(sb, q_pde_chk, src_pk, sol_pk_541_chk)
    pde_res_721_pk = _verify_raw_5_einstein_residuals(sb_fine, q_pde_chk, srcs_fine["WarpPeak_ClosureA"], sol_pk_721_chk)
    pde_ratio_541_721 = pde_res_541_pk["E00_rel_op"] / max(pde_res_721_pk["E00_rel_op"], 1e-30)
    pde_order_541_721 = math.log(pde_ratio_541_721) / math.log(720.0 / 540.0)
    pde_ratio_721_1441 = pde_res_721_pk["E00_rel_op"] / max(pde_residuals["WarpPeak_ClosureA"]["E00_rel_op"], 1e-30)
    pde_order_721_1441 = math.log(pde_ratio_721_1441) / math.log(1440.0 / 720.0)

    p56b1 = {
        "background_cross_check": bg_xcheck,
        "sources_meta": {nm: s_obj["meta"] for nm, s_obj in srcs.items()},
        "raw_5_einstein_residuals": pde_residuals,
        "omitted_stress_negative_check": omitted_stress_check,
        "raw_5_einstein_convergence_pk": {
            "E00_rel_op_541": pde_res_541_pk["E00_rel_op"],
            "E00_rel_op_721": pde_res_721_pk["E00_rel_op"],
            "E00_rel_op_1441": pde_residuals["WarpPeak_ClosureA"]["E00_rel_op"],
            "ratio_541_to_721": pde_ratio_541_721,
            "observed_order_541_721": pde_order_541_721,
            "ratio_721_to_1441": pde_ratio_721_1441,
            "observed_order_721_1441": pde_order_721_1441,
        },
    }

    # ------------------------------------------------------------------
    # P56B.2: Momentum-Space S/D -> -1/6, Reciprocity, Gauge Invariance,
    #         Grid/Box Convergence, & Live Breathing Pole Extraction
    # ------------------------------------------------------------------
    q_scan_rows: list[dict[str, Any]] = []
    for qr in Q_SCAN_RATIOS:
        qv = qr * sb["k_eff"]
        sols_q = _solve_q_batch(sb, complex(qv), primary_list)
        sPk, sL, sR, sSc, sD0 = sols_q
        a_pk = _overlap_amp(sb, sPk, src_pk).real
        a_LL = _overlap_amp(sb, sL, src_L).real
        a_RR = _overlap_amp(sb, sR, src_R).real
        a_LR = _overlap_amp(sb, sL, src_R).real
        a_RL = _overlap_amp(sb, sR, src_L).real
        a_sc = _overlap_amp(sb, sSc, src_sc).real
        a_d0 = _overlap_amp(sb, sD0, src_D0).real
        a_d0_sc = _overlap_amp(sb, sD0, src_sc).real
        a_sc_d0 = _overlap_amp(sb, sSc, src_D0).real

        p_pk_gam = _photon_amp(sb, sPk).real
        p_pk_coinc = _coincident_hT_amp(sb, sPk, src_pk).real
        p_L_coinc = _coincident_hT_amp(sb, sL, src_L).real
        p_sc_gam = _photon_amp(sb, sSc).real
        p_d0_gam = _photon_amp(sb, sD0).real

        gam_pk_coinc = p_pk_coinc / a_pk - 1.0
        gam_pk_gam = p_pk_gam / a_pk - 1.0
        gam_L_coinc = p_L_coinc / a_LL - 1.0
        gam_sc_gam = p_sc_gam / a_sc - 1.0
        gam_d0_gam = p_d0_gam / a_d0 - 1.0

        q_scan_rows.append(
            {
                "q_over_keff": float(qr),
                "q": float(qv),
                "a_pk": a_pk,
                "a_LL": a_LL,
                "a_RR": a_RR,
                "a_LR": a_LR,
                "a_RL": a_RL,
                "a_sc": a_sc,
                "a_d0": a_d0,
                "a_d0_sc": a_d0_sc,
                "a_sc_d0": a_sc_d0,
                "p_pk_gam": p_pk_gam,
                "p_pk_coinc": p_pk_coinc,
                "p_L_coinc": p_L_coinc,
                "p_sc_gam": p_sc_gam,
                "p_d0_gam": p_d0_gam,
                "gamma_pk_coinc": gam_pk_coinc,
                "SD_pk_coinc": 1.0 / (1.0 + gam_pk_coinc) - 2.0 / 3.0,
                "gamma_pk_photon": gam_pk_gam,
                "SD_pk_photon": 1.0 / (1.0 + gam_pk_gam) - 2.0 / 3.0,
                "gamma_L_coinc": gam_L_coinc,
                "SD_L_coinc": 1.0 / (1.0 + gam_L_coinc) - 2.0 / 3.0,
                "gamma_sc_photon": gam_sc_gam,
                "SD_sc_photon": 1.0 / (1.0 + gam_sc_gam) - 2.0 / 3.0,
                "gamma_d0_photon": gam_d0_gam,
                "SD_d0_photon": 1.0 / (1.0 + gam_d0_gam) - 2.0 / 3.0,
                "reciprocity_LR_rel": abs(a_LR - a_RL) / max(abs(a_LR), 1e-30),
                "reciprocity_D0_Sc0_rel": abs(a_d0_sc - a_sc_d0) / max(abs(a_d0_sc), 1e-30),
                "wep_LL_RR_rel": abs(a_LL - a_RR) / max(abs(a_LL), 1e-30),
            }
        )

    # Numerical 5D w-diffeomorphism gauge-invariance check at q = k_eff on BOTH
    # LeftFace_ClosureB (pw=Qw=0) AND Scalar_Z4_Ground (piso!=0, pw!=0, Qw!=0, incl. delta g_{xw} = i q eta).
    sPk_g, _ = _solve_q_batch(sb, complex(sb["k_eff"]), [src_pk, src_L])
    scale_g = abs(float(sPk_g["Phi"][sb["i0"]].real))
    eta_g = 0.35 * scale_g * np.exp(-((sb["w"] - 1.2) ** 2) / 16.0) / max(abs(float(sb["Ap"][sb["i0"]])), 1e-12)
    eta_gp = sb["d1"] @ eta_g
    sPk_shifted = {
        "q": sPk_g["q"],
        "hT": sPk_g["hT"],
        "S": sPk_g["S"] - 2.0 * sb["Ap"] * eta_g,
        "Phi": sPk_g["Phi"] + sb["Ap"] * eta_g,
        "Psi": sPk_g["Psi"] - sb["Ap"] * eta_g,
        "Chi": sPk_g["Chi"] + eta_gp,
        "dsig": sPk_g["dsig"] + sb["sp"] * eta_g,
    }
    ov_orig = _overlap_amp(sb, sPk_g, src_L).real
    ov_shifted = _overlap_amp(sb, sPk_shifted, src_L).real
    ov_sc_orig = _overlap_amp(sb, sPk_g, src_sc).real
    # Gauge shift of delta g_{xw} = i q eta adds +int e^{2A} q^2 Qw eta dw to the covariant action overlap
    ov_sc_shifted = _overlap_amp(sb, sPk_shifted, src_sc).real + float(
        np.sum(sb["wt"] * sb["e2A"] * (sb["k_eff"] ** 2) * src_sc["Qw"] * eta_g)
    )
    pt0_orig = float(sPk_g["Phi"][sb["i0"]].real)
    pt0_shifted = float(sPk_shifted["Phi"][sb["i0"]].real)
    dH_orig = _proper_dlnH(sb, sPk_g).real
    dH_shifted = _proper_dlnH(sb, sPk_shifted).real
    gauge_test = {
        "q": float(sb["k_eff"]),
        "overlap_orig": ov_orig,
        "overlap_shifted": ov_shifted,
        "overlap_rel_change": abs(ov_shifted - ov_orig) / max(abs(ov_orig), 1e-30),
        "scalar_overlap_orig": ov_sc_orig,
        "scalar_overlap_shifted": ov_sc_shifted,
        "scalar_overlap_rel_change": abs(ov_sc_shifted - ov_sc_orig) / max(abs(ov_sc_orig), 1e-30),
        "single_point_Phi0_orig": pt0_orig,
        "single_point_Phi0_shifted": pt0_shifted,
        "single_point_Phi0_rel_change": abs(pt0_shifted - pt0_orig) / max(abs(pt0_orig), 1e-30),
        "proper_dlnH_orig": dH_orig,
        "proper_dlnH_shifted": dH_shifted,
        "proper_dlnH_rel_change": abs(dH_shifted - dH_orig) / max(abs(dH_orig), 1e-30),
    }

    # Grid (361 -> 541 -> 721) and box (L=18 -> 22) convergence at q = 1.0 * k_eff
    # Separate observed orders reported for gamma_pk (FEM O(h^2)) and proper_dlnH_pk alongside FD4 E00 residual (P56B.1).
    refinement: dict[str, Any] = {}
    for tag, sb_r, sr_r in (
        ("coarse_361_L18", sb_coarse, srcs_coarse),
        ("prod_541_L18", sb, srcs),
        ("fine_721_L18", sb_fine, srcs_fine),
        ("box2_661_L22", sb_box2, srcs_box2),
    ):
        sPk_r, sSc_r, sD0_r = _solve_q_batch(sb_r, complex(sb_r["k_eff"]), [sr_r["WarpPeak_ClosureA"], sr_r["Scalar_Z4_Ground"], sr_r["Dirac_Ground_Bilayer"]])
        ap_r = _overlap_amp(sb_r, sPk_r, sr_r["WarpPeak_ClosureA"]).real
        gp_r = _photon_amp(sb_r, sPk_r).real / ap_r - 1.0
        asc_r = _overlap_amp(sb_r, sSc_r, sr_r["Scalar_Z4_Ground"]).real
        ad0_r = _overlap_amp(sb_r, sD0_r, sr_r["Dirac_Ground_Bilayer"]).real
        dH_r = _proper_dlnH(sb_r, sPk_r).real
        refinement[tag] = {
            "n_pts": sb_r["n_pts"],
            "l_half": sb_r["l_half"],
            "gamma_pk_q_keff": gp_r,
            "a_pk_q_keff": ap_r,
            "a_sc_q_keff": asc_r,
            "a_d0_q_keff": ad0_r,
            "proper_dlnH_pk_q_keff": dH_r,
        }
    dg_361_541 = abs(refinement["coarse_361_L18"]["gamma_pk_q_keff"] - refinement["prod_541_L18"]["gamma_pk_q_keff"])
    dg_541_721 = abs(refinement["prod_541_L18"]["gamma_pk_q_keff"] - refinement["fine_721_L18"]["gamma_pk_q_keff"])
    ddH_361_541 = abs(refinement["coarse_361_L18"]["proper_dlnH_pk_q_keff"] - refinement["prod_541_L18"]["proper_dlnH_pk_q_keff"])
    ddH_541_721_abs = abs(refinement["prod_541_L18"]["proper_dlnH_pk_q_keff"] - refinement["fine_721_L18"]["proper_dlnH_pk_q_keff"])
    ddH_541_721 = ddH_541_721_abs / max(abs(refinement["fine_721_L18"]["proper_dlnH_pk_q_keff"]), 1e-30)
    refinement["gamma_grid_diff_361_541"] = dg_361_541
    refinement["gamma_grid_diff_541_721"] = dg_541_721
    refinement["gamma_grid_ratio_361_541_721"] = dg_361_541 / max(dg_541_721, 1e-30)
    refinement["gamma_box_diff_L18_L22"] = abs(refinement["prod_541_L18"]["gamma_pk_q_keff"] - refinement["box2_661_L22"]["gamma_pk_q_keff"])
    refinement["proper_dlnH_grid_diff_361_541"] = ddH_361_541
    refinement["proper_dlnH_grid_rel_diff_541_721"] = ddH_541_721
    refinement["proper_dlnH_grid_ratio_361_541_721"] = ddH_361_541 / max(ddH_541_721_abs, 1e-30)

    # Live Euclidean q^2 > 0 breathing-resonance extraction:
    # 3-point Lorentzian+constant fit y(q) = C0 + alpha^2 / (q^2 + m_b^2) at Window A (1e-4, 5e-3, 1e-2) + held-out q4 = 2e-2,
    # using constant-contact-invariant (y(q) -> y(q) + C0, given prescribed analytic c2_cont) difference-normalized errors,
    # genuine independent shared-mass q2/q4 held-out checks, two independent difference-based rank-1 pairs (q1,q3) and (q2,q4),
    # and archived Window B (5e-4, 2e-3, 8e-3) ordinates.
    q_b1, q_b2, q_b3, q_b4 = BREATH_WIN_A_QS
    pole_pts: dict[str, dict[str, float]] = {}
    for q_lbl, qv in (("q1", q_b1), ("q2", q_b2), ("q3", q_b3), ("q4", q_b4)):
        sPk_b, sSc_b, sD0_b = _solve_q_batch(sb, complex(qv), [src_pk, src_sc, src_D0])
        aPk = _overlap_amp(sb, sPk_b, src_pk).real
        aSc = _overlap_amp(sb, sSc_b, src_sc, subtract_contact=True).real
        aD0 = _overlap_amp(sb, sD0_b, src_D0).real
        aX = _overlap_amp(sb, sD0_b, src_sc).real - _overlap_amp(sb, sPk_b, src_sc).real
        norm_g = -4.0 * math.pi * sb["G4"]
        pole_pts[q_lbl] = {
            "q": qv,
            "y_D0": (aD0 - aPk) / norm_g,
            "y_Sc0": (aSc - aPk) / norm_g,
            "y_cross": aX / norm_g,
        }

    def _fit_yukawa_3pt_pts(qa: float, qb: float, qc: float, qd: float, ya: float, yb: float, yc: float, yd: float) -> dict[str, float]:
        ratio_r = ((ya - yb) / (yb - yc)) * ((qc**2 - qb**2) / (qb**2 - qa**2))
        mb2 = (qc**2 - ratio_r * (qa**2)) / (ratio_r - 1.0)
        alp2 = (ya - yb) * (qa**2 + mb2) * (qb**2 + mb2) / (qb**2 - qa**2)
        c0_v = ya - alp2 / (qa**2 + mb2)
        pred4 = c0_v + alp2 / (qd**2 + mb2)
        abs_err = abs(pred4 - yd)
        span_14 = abs(ya - yd)
        return {
            "m_b_sq": mb2,
            "m_b": math.sqrt(max(mb2, 0.0)),
            "alpha_sq": alp2,
            "alpha_abs": math.sqrt(max(alp2, 0.0)),
            "c0_const": c0_v,
            "q4_pred": pred4,
            "q4_obs": yd,
            "q4_abs_err": abs_err,
            "q4_diff_rel_err": abs_err / max(span_14, 1e-30),
        }

    fit_d0 = _fit_yukawa_3pt_pts(q_b1, q_b2, q_b3, q_b4, pole_pts["q1"]["y_D0"], pole_pts["q2"]["y_D0"], pole_pts["q3"]["y_D0"], pole_pts["q4"]["y_D0"])
    fit_sc = _fit_yukawa_3pt_pts(q_b1, q_b2, q_b3, q_b4, pole_pts["q1"]["y_Sc0"], pole_pts["q2"]["y_Sc0"], pole_pts["q3"]["y_Sc0"], pole_pts["q4"]["y_Sc0"])
    fit_cross = _fit_yukawa_3pt_pts(q_b1, q_b2, q_b3, q_b4, pole_pts["q1"]["y_cross"], pole_pts["q2"]["y_cross"], pole_pts["q3"]["y_cross"], pole_pts["q4"]["y_cross"])

    # Window B sensitivity on Dirac_Ground_Bilayer: canonical BREATH_WIN_B_QS with archived ordinates for independent reconstruction
    qw_b = BREATH_WIN_B_QS
    yw_d0: list[float] = []
    for qv in qw_b:
        sPk_w, sD0_w = _solve_q_batch(sb, complex(qv), [src_pk, src_D0])
        yw_d0.append((_overlap_amp(sb, sD0_w, src_D0).real - _overlap_amp(sb, sPk_w, src_pk).real) / (-4.0 * math.pi * sb["G4"]))
    fit_d0_winB = _fit_yukawa_3pt_pts(qw_b[0], qw_b[1], qw_b[2], q_b4, yw_d0[0], yw_d0[1], yw_d0[2], pole_pts["q4"]["y_D0"])
    win_sens_mb2 = abs(fit_d0_winB["m_b_sq"] - fit_d0["m_b_sq"]) / abs(fit_d0["m_b_sq"])

    # Shared-mass held-out test: fix m_b^2 = fit_d0["m_b_sq"], fit only (C0, alpha^2) from (q1, q3),
    # then predict genuinely independent held-out ordinates at q2 and q4 (contact-invariant difference normalization).
    mb2_shared = fit_d0["m_b_sq"]
    inv_df = 1.0 / (q_b1**2 + mb2_shared) - 1.0 / (q_b3**2 + mb2_shared)
    dy13_d0 = pole_pts["q1"]["y_D0"] - pole_pts["q3"]["y_D0"]
    dy13_sc = pole_pts["q1"]["y_Sc0"] - pole_pts["q3"]["y_Sc0"]
    dy13_cr = pole_pts["q1"]["y_cross"] - pole_pts["q3"]["y_cross"]
    alp2_d0_shared = dy13_d0 / inv_df
    alp2_sc_shared = dy13_sc / inv_df
    alp2_cr_shared = dy13_cr / inv_df
    c0_sc_sh = pole_pts["q1"]["y_Sc0"] - alp2_sc_shared / (q_b1**2 + mb2_shared)
    c0_cr_sh = pole_pts["q1"]["y_cross"] - alp2_cr_shared / (q_b1**2 + mb2_shared)
    sc0_sh_q2_err = abs((c0_sc_sh + alp2_sc_shared / (q_b2**2 + mb2_shared)) - pole_pts["q2"]["y_Sc0"]) / abs(dy13_sc)
    sc0_sh_q4_err = abs((c0_sc_sh + alp2_sc_shared / (q_b4**2 + mb2_shared)) - pole_pts["q4"]["y_Sc0"]) / abs(pole_pts["q1"]["y_Sc0"] - pole_pts["q4"]["y_Sc0"])
    cr_sh_q2_err = abs((c0_cr_sh + alp2_cr_shared / (q_b2**2 + mb2_shared)) - pole_pts["q2"]["y_cross"]) / abs(dy13_cr)
    cr_sh_q4_err = abs((c0_cr_sh + alp2_cr_shared / (q_b4**2 + mb2_shared)) - pole_pts["q4"]["y_cross"]) / abs(pole_pts["q1"]["y_cross"] - pole_pts["q4"]["y_cross"])

    dy24_d0 = pole_pts["q2"]["y_D0"] - pole_pts["q4"]["y_D0"]
    dy24_sc = pole_pts["q2"]["y_Sc0"] - pole_pts["q4"]["y_Sc0"]
    dy24_cr = pole_pts["q2"]["y_cross"] - pole_pts["q4"]["y_cross"]
    rank1_diff_q1_q3 = (dy13_cr**2) / (dy13_d0 * dy13_sc)
    rank1_diff_q2_q4 = (dy24_cr**2) / (dy24_d0 * dy24_sc)
    rank1_free_residue = (fit_cross["alpha_sq"] ** 2) / (fit_d0["alpha_sq"] * fit_sc["alpha_sq"])

    breathing_pole = {
        "samples": pole_pts,
        "Dirac_Ground_Bilayer": fit_d0,
        "Scalar_Z4_Ground": fit_sc,
        "Cross_D0_Sc0": fit_cross,
        "shared_mass_fit": {
            "m_b_sq_shared": mb2_shared,
            "alpha_sq_D0_shared": alp2_d0_shared,
            "alpha_sq_Sc0_shared": alp2_sc_shared,
            "alpha_sq_Cross_shared": alp2_cr_shared,
            "sc0_q2_diff_rel_err": sc0_sh_q2_err,
            "sc0_q4_diff_rel_err": sc0_sh_q4_err,
            "cross_q2_diff_rel_err": cr_sh_q2_err,
            "cross_q4_diff_rel_err": cr_sh_q4_err,
        },
        "window_sensitivity_D0": {
            "window_B_qs": list(qw_b),
            "window_B_y_D0": yw_d0,
            "window_B_m_b_sq": fit_d0_winB["m_b_sq"],
            "m_b_sq_rel_shift_A_vs_B": win_sens_mb2,
        },
        "rank1_factorization_diff_q1_q3": rank1_diff_q1_q3,
        "rank1_factorization_diff_q2_q4": rank1_diff_q2_q4,
        "rank1_fitted_residue_free_mass": rank1_free_residue,
        "m_b_sq_vs_c2_W02_rel_diff": abs(fit_d0["m_b_sq"] - ref["c2_sl_ext_m0_sq"]) / ref["c2_sl_ext_m0_sq"],
        "m_b_sq_vs_p54_sl_ext_rel_diff": abs(fit_d0["m_b_sq"] - ref["p54_sl_ext_m0_sq"]) / ref["p54_sl_ext_m0_sq"],
        "lambda_breath_red": 1.0 / fit_d0["m_b"],
        "l_eff_over_lambda_breath": sb["l_eff"] * fit_d0["m_b"],
        "spectral_qualification": BREATHING_SPECTRAL_QUAL,
    }

    p56b2 = {
        "uv_coincident_qualification": UV_COINCIDENT_QUAL,
        "q_scan": q_scan_rows,
        "gauge_invariance_test": gauge_test,
        "refinement": refinement,
        "breathing_resonance": breathing_pole,
    }

    # ------------------------------------------------------------------
    # P56B.3: Real-Space 5-Decade Thick-Wall gamma(r), Asymmetric GT
    #         (cPhi, cPsi), Complex-Ray (pi/4 vs pi/6) & Filon Cross-Check
    # ------------------------------------------------------------------
    gl_x, gl_w = np.polynomial.legendre.leggauss(12)
    gl_x = 0.5 * (gl_x + 1.0)
    gl_w = 0.5 * gl_w
    s_edges = np.concatenate(([0.0], np.geomspace(1e-8 * sb["k_eff"], 2.0, 48)))
    s_nodes = (s_edges[:-1, None] + (s_edges[1:, None] - s_edges[:-1, None]) * gl_x[None, :]).ravel()
    s_weights = ((s_edges[1:, None] - s_edges[:-1, None]) * gl_w[None, :]).ravel()

    mb2_d0, alp2_d0, mb_d0 = fit_d0["m_b_sq"], fit_d0["alpha_sq"], fit_d0["m_b"]
    mb2_sc, alp2_sc, mb_sc = fit_sc["m_b_sq"], fit_sc["alpha_sq"], fit_sc["m_b"]

    def _run_complex_ray(theta: float) -> dict[str, np.ndarray]:
        rot = cmath.exp(1j * theta)
        q_ray = s_nodes * rot
        n_q = len(q_ray)
        out_arrs = {
            k: np.empty(n_q, dtype=complex)
            for k in ("df_pk", "dht_pk", "df_L", "dht_L", "df_R", "df_sc_rem", "dht_sc", "df_d0_rem", "dht_d0")
        }
        for idx, qv in enumerate(q_ray):
            sPk_r, sL_r, sR_r, sSc_r, sD0_r = _solve_q_batch(sb, complex(qv), primary_list)
            pole = -4.0 * math.pi * sb["G4"] / (qv * qv)
            yuk_sc = -4.0 * math.pi * sb["G4"] * alp2_sc / (qv * qv + mb2_sc)
            yuk_d0 = -4.0 * math.pi * sb["G4"] * alp2_d0 / (qv * qv + mb2_d0)
            a_pk = _overlap_amp(sb, sPk_r, src_pk)
            a_L = _overlap_amp(sb, sL_r, src_L)
            a_R = _overlap_amp(sb, sR_r, src_R)
            a_sc = _overlap_amp(sb, sSc_r, src_sc, subtract_contact=True)
            a_d0 = _overlap_amp(sb, sD0_r, src_D0)
            out_arrs["df_pk"][idx] = a_pk - pole
            out_arrs["dht_pk"][idx] = 0.5 * _photon_amp(sb, sPk_r) - pole
            out_arrs["df_L"][idx] = a_L - pole
            out_arrs["dht_L"][idx] = 0.5 * _photon_amp(sb, sL_r) - pole
            out_arrs["df_R"][idx] = a_R - pole
            out_arrs["df_sc_rem"][idx] = (a_sc - a_pk) - yuk_sc
            out_arrs["dht_sc"][idx] = 0.5 * _photon_amp(sb, sSc_r) - pole
            out_arrs["df_d0_rem"][idx] = (a_d0 - a_pk) - yuk_d0
            out_arrs["dht_d0"][idx] = 0.5 * _photon_amp(sb, sD0_r) - pole
        out_arrs["q_ray"] = q_ray
        out_arrs["rot"] = np.array([rot])
        return out_arrs

    ray_pi4 = _run_complex_ray(math.pi / 4.0)
    # Independent angle check at theta = pi/6
    ray_pi6 = _run_complex_ray(math.pi / 6.0)

    def _eval_ray_rem(ray: dict[str, np.ndarray], key: str, r_v: float, rs_gauss: float | None = None) -> float:
        q_ray = ray["q_ray"]
        rot = complex(ray["rot"][0])
        phase = 1j * q_ray * r_v if rs_gauss is None else 1j * q_ray * r_v - 0.25 * ((q_ray * rs_gauss) ** 2)
        mask = phase.real > -700.0
        val = np.sum(s_weights[mask] * (rot * rot) * s_nodes[mask] * np.exp(phase[mask]) * ray[key][mask])
        return float(val.imag) / (2.0 * (math.pi**2) * r_v)

    # Independent real-q Gaussian-matched pole+Yukawa-subtracted C^2 cubic-spline Filon cross-check across ALL THREE sources
    # (WarpPeak, Scalar_Z4, Dirac_Ground; N_k = 720, rs = FILON_RS_OVER_LEFF * l_eff), using exact _yukawa_gauss_real.
    # Comparing Filon against point-source ray_pi4 measures finite-width smoothing (exp(m_b^2 rs^2/4)-1) plus quadrature;
    # comparing Filon against matched-width ray_pi6_gauss (same rs along theta=pi/6 where Re(q^2)>0) isolates pure quadrature error.
    rs_fil = FILON_RS_OVER_LEFF * sb["l_eff"]
    k_fil = np.geomspace(1e-5 * sb["k_eff"], 12.0 / rs_fil, 720)
    f_pk_fil = np.empty_like(k_fil)
    h_pk_fil = np.empty_like(k_fil)
    f_sc_rem_fil = np.empty_like(k_fil)
    h_sc_fil = np.empty_like(k_fil)
    f_d0_rem_fil = np.empty_like(k_fil)
    h_d0_fil = np.empty_like(k_fil)
    for idx, kv in enumerate(k_fil):
        g_s = math.exp(-0.25 * ((kv * rs_fil) ** 2))
        sPk_f, sSc_f, sD0_f = _solve_q_batch(sb, complex(kv), [src_pk, src_sc, src_D0])
        pole = -4.0 * math.pi * sb["G4"] / (kv * kv)
        yuk_sc = -4.0 * math.pi * sb["G4"] * alp2_sc / (kv * kv + mb2_sc)
        yuk_d0 = -4.0 * math.pi * sb["G4"] * alp2_d0 / (kv * kv + mb2_d0)
        a_pk = _overlap_amp(sb, sPk_f, src_pk).real
        a_sc = _overlap_amp(sb, sSc_f, src_sc, subtract_contact=True).real
        a_d0 = _overlap_amp(sb, sD0_f, src_D0).real
        f_pk_fil[idx] = (a_pk - pole) * g_s
        h_pk_fil[idx] = (0.5 * _photon_amp(sb, sPk_f).real - pole) * g_s
        f_sc_rem_fil[idx] = ((a_sc - a_pk) - yuk_sc) * g_s
        h_sc_fil[idx] = (0.5 * _photon_amp(sb, sSc_f).real - pole) * g_s
        f_d0_rem_fil[idx] = ((a_d0 - a_pk) - yuk_d0) * g_s
        h_d0_fil[idx] = (0.5 * _photon_amp(sb, sD0_f).real - pole) * g_s

    def _eval_filon_rem(df_k: np.ndarray, r_v: float) -> float:
        # Exact analytical integration of C^2 CubicSpline(k_fil, k_fil * df_k) * sin(k * r_v) dk
        y = k_fil * df_k
        cs = CubicSpline(k_fil, y, bc_type="not-a-knot")
        k0, k1 = k_fil[:-1], k_fil[1:]
        hk = k1 - k0
        c3, c2, c1, c0 = cs.c[0], cs.c[1], cs.c[2], cs.c[3]
        p0 = c0
        p1 = ((c3 * hk + c2) * hk + c1) * hk + c0
        dp0 = c1
        dp1 = (3.0 * c3 * hk + 2.0 * c2) * hk + c1
        d2p0 = 2.0 * c2
        d2p1 = 6.0 * c3 * hk + 2.0 * c2
        d3p = 6.0 * c3
        s0, c_0 = np.sin(k0 * r_v), np.cos(k0 * r_v)
        s1, c_1 = np.sin(k1 * r_v), np.cos(k1 * r_v)
        ir = 1.0 / r_v
        ir2 = ir * ir
        ir3 = ir2 * ir
        ir4 = ir3 * ir
        seg = (
            (-p1 * c_1 + p0 * c_0) * ir
            + (dp1 * s1 - dp0 * s0) * ir2
            + (d2p1 * c_1 - d2p0 * c_0) * ir3
            - d3p * (s1 - s0) * ir4
        )
        k_a, y_a = float(k_fil[0]), float(y[0])
        seg0 = (-y_a * math.cos(k_a * r_v)) * ir + (y_a / k_a) * math.sin(k_a * r_v) * ir2
        return float((seg0 + float(np.sum(seg))) / (2.0 * (math.pi**2) * r_v))

    # Analytical asymmetric Garriga-Tanaka expectation
    eta_asym_val = 0.5 * (sb["k_eff"] ** 3) * (sb["k_m"] ** (-3) + sb["k_p"] ** (-3))
    c_phi_asym_thin = (2.0 / 3.0) * eta_asym_val
    c_psi_asym_thin = (1.0 / 3.0) * eta_asym_val
    c_phi_asym_thick_pred = c_phi_asym_thin * (sb["l_eff"] / sb["I_tot_fe"])
    c_psi_asym_thick_pred = c_psi_asym_thin * (sb["l_eff"] / sb["I_tot_fe"])

    thin_rs2_tuple = p54._asym_rs2_kk_terms_cached(sb["k_m"], sb["k_p"], tuple(rr * sb["l_eff"] for rr in R_SCAN_RATIOS))
    real_rows: list[dict[str, Any]] = []
    max_angle_gam_diff_all = 0.0
    max_angle_phi_rel_all = 0.0
    max_filon_gam_diff_all_0p1_100 = 0.0
    max_filon_phi_rel_all_0p1_100 = 0.0
    max_matched_quad_gam_diff_all = 0.0
    max_matched_quad_phi_rel_all = 0.0

    for rr, tr in zip(R_SCAN_RATIOS, thin_rs2_tuple):
        r_v = rr * sb["l_eff"]
        base_pt = -sb["G4"] / r_v
        ph_pk = base_pt + _eval_ray_rem(ray_pi4, "df_pk", r_v)
        ht_pk = base_pt + _eval_ray_rem(ray_pi4, "dht_pk", r_v)
        ps_pk = 2.0 * ht_pk - ph_pk
        gam_pk = ps_pk / ph_pk

        ph_pk_6 = base_pt + _eval_ray_rem(ray_pi6, "df_pk", r_v)
        ht_pk_6 = base_pt + _eval_ray_rem(ray_pi6, "dht_pk", r_v)
        gam_pk_6 = 2.0 * ht_pk_6 / ph_pk_6 - 1.0

        ph_L = base_pt + _eval_ray_rem(ray_pi4, "df_L", r_v)
        ht_L = base_pt + _eval_ray_rem(ray_pi4, "dht_L", r_v)
        ph_R = base_pt + _eval_ray_rem(ray_pi4, "df_R", r_v)
        gam_L = 2.0 * ht_L / ph_L - 1.0

        yuk_sc_r = -sb["G4"] * alp2_sc * (math.exp(-mb_sc * r_v) if mb_sc * r_v < 700.0 else 0.0) / r_v
        rem_sc_r = _eval_ray_rem(ray_pi4, "df_sc_rem", r_v)
        ph_sc = ph_pk + yuk_sc_r + rem_sc_r
        ht_sc = base_pt + _eval_ray_rem(ray_pi4, "dht_sc", r_v)
        gam_sc = 2.0 * ht_sc / ph_sc - 1.0
        ph_sc_6 = ph_pk_6 + yuk_sc_r + _eval_ray_rem(ray_pi6, "df_sc_rem", r_v)
        ht_sc_6 = base_pt + _eval_ray_rem(ray_pi6, "dht_sc", r_v)
        gam_sc_6 = 2.0 * ht_sc_6 / ph_sc_6 - 1.0

        yuk_d0_r = -sb["G4"] * alp2_d0 * (math.exp(-mb_d0 * r_v) if mb_d0 * r_v < 700.0 else 0.0) / r_v
        rem_d0_r = _eval_ray_rem(ray_pi4, "df_d0_rem", r_v)
        ph_d0 = ph_pk + yuk_d0_r + rem_d0_r
        ht_d0 = base_pt + _eval_ray_rem(ray_pi4, "dht_d0", r_v)
        gam_d0 = 2.0 * ht_d0 / ph_d0 - 1.0
        ph_d0_6 = ph_pk_6 + yuk_d0_r + _eval_ray_rem(ray_pi6, "df_d0_rem", r_v)
        ht_d0_6 = base_pt + _eval_ray_rem(ray_pi6, "dht_d0", r_v)
        gam_d0_6 = 2.0 * ht_d0_6 / ph_d0_6 - 1.0

        ang_gam_max = max(abs(gam_pk - gam_pk_6), abs(gam_sc - gam_sc_6), abs(gam_d0 - gam_d0_6))
        ang_phi_max = max(
            abs(ph_pk - ph_pk_6) / max(abs(ph_pk), 1e-30),
            abs(ph_sc - ph_sc_6) / max(abs(ph_sc), 1e-30),
            abs(ph_d0 - ph_d0_6) / max(abs(ph_d0), 1e-30),
        )
        max_angle_gam_diff_all = max(max_angle_gam_diff_all, ang_gam_max)
        max_angle_phi_rel_all = max(max_angle_phi_rel_all, ang_phi_max)

        # Gaussian-matched real-q Filon cross-check (finite width rs_fil) across WarpPeak, Scalar_Z4, and Dirac_Ground
        base_fil = -sb["G4"] * float(erf(r_v / rs_fil)) / r_v
        ph_pk_fil = base_fil + _eval_filon_rem(f_pk_fil, r_v)
        ht_pk_fil = base_fil + _eval_filon_rem(h_pk_fil, r_v)
        gam_pk_fil = 2.0 * ht_pk_fil / ph_pk_fil - 1.0

        yuk_sc_fil = -sb["G4"] * alp2_sc * _yukawa_gauss_real(r_v, mb_sc, rs_fil)
        ph_sc_fil = ph_pk_fil + yuk_sc_fil + _eval_filon_rem(f_sc_rem_fil, r_v)
        ht_sc_fil = base_fil + _eval_filon_rem(h_sc_fil, r_v)
        gam_sc_fil = 2.0 * ht_sc_fil / ph_sc_fil - 1.0

        yuk_d0_fil = -sb["G4"] * alp2_d0 * _yukawa_gauss_real(r_v, mb_d0, rs_fil)
        ph_d0_fil = ph_pk_fil + yuk_d0_fil + _eval_filon_rem(f_d0_rem_fil, r_v)
        ht_d0_fil = base_fil + _eval_filon_rem(h_d0_fil, r_v)
        gam_d0_fil = 2.0 * ht_d0_fil / ph_d0_fil - 1.0

        # Matched-width complex contour at theta=pi/6 (Re(q^2)>0 => super-exponential Gaussian decay, zero smoothing mismatch)
        ph_pk_6g = base_fil + _eval_ray_rem(ray_pi6, "df_pk", r_v, rs_gauss=rs_fil)
        ht_pk_6g = base_fil + _eval_ray_rem(ray_pi6, "dht_pk", r_v, rs_gauss=rs_fil)
        gam_pk_6g = 2.0 * ht_pk_6g / ph_pk_6g - 1.0
        ph_sc_6g = ph_pk_6g + yuk_sc_fil + _eval_ray_rem(ray_pi6, "df_sc_rem", r_v, rs_gauss=rs_fil)
        ht_sc_6g = base_fil + _eval_ray_rem(ray_pi6, "dht_sc", r_v, rs_gauss=rs_fil)
        gam_sc_6g = 2.0 * ht_sc_6g / ph_sc_6g - 1.0
        ph_d0_6g = ph_pk_6g + yuk_d0_fil + _eval_ray_rem(ray_pi6, "df_d0_rem", r_v, rs_gauss=rs_fil)
        ht_d0_6g = base_fil + _eval_ray_rem(ray_pi6, "dht_d0", r_v, rs_gauss=rs_fil)
        gam_d0_6g = 2.0 * ht_d0_6g / ph_d0_6g - 1.0

        fil_gam_max = max(abs(gam_pk - gam_pk_fil), abs(gam_sc - gam_sc_fil), abs(gam_d0 - gam_d0_fil))
        fil_phi_max = max(
            abs(ph_pk - ph_pk_fil) / max(abs(ph_pk), 1e-30),
            abs(ph_sc - ph_sc_fil) / max(abs(ph_sc), 1e-30),
            abs(ph_d0 - ph_d0_fil) / max(abs(ph_d0), 1e-30),
        )
        mq_gam_max = max(abs(gam_pk_6g - gam_pk_fil), abs(gam_sc_6g - gam_sc_fil), abs(gam_d0_6g - gam_d0_fil))
        mq_phi_max = max(
            abs(ph_pk_6g - ph_pk_fil) / max(abs(ph_pk_6g), 1e-30),
            abs(ph_sc_6g - ph_sc_fil) / max(abs(ph_sc_6g), 1e-30),
            abs(ph_d0_6g - ph_d0_fil) / max(abs(ph_d0_6g), 1e-30),
        )
        max_matched_quad_gam_diff_all = max(max_matched_quad_gam_diff_all, mq_gam_max)
        max_matched_quad_phi_rel_all = max(max_matched_quad_phi_rel_all, mq_phi_max)
        if 0.1 <= rr <= 100.0:
            max_filon_gam_diff_all_0p1_100 = max(max_filon_gam_diff_all_0p1_100, fil_gam_max)
            max_filon_phi_rel_all_0p1_100 = max(max_filon_phi_rel_all_0p1_100, fil_phi_max)

        mp_phi = -r_v * ph_pk / sb["G4"]
        mp_psi = -r_v * ps_pk / sb["G4"]
        c_phi_meas = (mp_phi - 1.0) * (rr**2)
        c_psi_meas = (mp_psi - 1.0) * (rr**2)

        real_rows.append(
            {
                "r_over_leff": float(rr),
                "r_red": float(r_v),
                "mb_r": float(mb_d0 * r_v),
                "thin_rs2_gamma": float(tr[2]),
                "phi_pk": ph_pk,
                "psi_pk": ps_pk,
                "ht_pk": ht_pk,
                "gamma_pk": gam_pk,
                "SD_pk": 1.0 / (1.0 + gam_pk) - 2.0 / 3.0,
                "phi_pk_pi6": ph_pk_6,
                "gamma_pk_pi6": gam_pk_6,
                "phi_pk_pi6_gauss": ph_pk_6g,
                "gamma_pk_pi6_gauss": gam_pk_6g,
                "phi_pk_filon": ph_pk_fil,
                "gamma_pk_filon": gam_pk_fil,
                "gamma_L": gam_L,
                "wep_L_R_rel": abs(ph_L - ph_R) / max(abs(ph_L), 1e-30),
                "phi_sc": ph_sc,
                "ht_sc": ht_sc,
                "gamma_sc": gam_sc,
                "phi_sc_pi6": ph_sc_6,
                "gamma_sc_pi6": gam_sc_6,
                "phi_sc_pi6_gauss": ph_sc_6g,
                "gamma_sc_pi6_gauss": gam_sc_6g,
                "phi_sc_filon": ph_sc_fil,
                "gamma_sc_filon": gam_sc_fil,
                "yuk_sc_over_pk": yuk_sc_r / ph_pk,
                "rem_sc_over_pk": rem_sc_r / ph_pk,
                "wep_sc_pk_rel": abs(ph_sc - ph_pk) / max(abs(ph_pk), 1e-30),
                "phi_d0": ph_d0,
                "ht_d0": ht_d0,
                "gamma_d0": gam_d0,
                "phi_d0_pi6": ph_d0_6,
                "gamma_d0_pi6": gam_d0_6,
                "phi_d0_pi6_gauss": ph_d0_6g,
                "gamma_d0_pi6_gauss": gam_d0_6g,
                "phi_d0_filon": ph_d0_fil,
                "gamma_d0_filon": gam_d0_fil,
                "yuk_d0_over_pk": yuk_d0_r / ph_pk,
                "rem_d0_over_pk": rem_d0_r / ph_pk,
                "wep_d0_pk_rel": abs(ph_d0 - ph_pk) / max(abs(ph_pk), 1e-30),
                "d_cPhi_d0_rem": (rem_d0_r / ph_pk) * (rr**2),
                "angle_gamma_diff_max3": ang_gam_max,
                "angle_phi_rel_max3": ang_phi_max,
                "filon_gamma_diff_max3": fil_gam_max,
                "filon_phi_rel_max3": fil_phi_max,
                "matched_quad_gamma_diff_max3": mq_gam_max,
                "matched_quad_phi_rel_max3": mq_phi_max,
                "c_phi_meas": c_phi_meas,
                "c_psi_meas": c_psi_meas,
                "c_phi_over_c_psi": c_phi_meas / c_psi_meas,
            }
        )

    p56b3 = {
        "eta_asym": eta_asym_val,
        "c_phi_asym_thin": c_phi_asym_thin,
        "c_psi_asym_thin": c_psi_asym_thin,
        "c_phi_asym_thick_pred": c_phi_asym_thick_pred,
        "c_psi_asym_thick_pred": c_psi_asym_thick_pred,
        "dual_inversion_qualification": DUAL_INVERSION_QUAL,
        "filon_rs_over_leff": FILON_RS_OVER_LEFF,
        "expected_gauss_yukawa_shift_sc": math.expm1(0.25 * ((mb_sc * rs_fil) ** 2)),
        "expected_gauss_yukawa_shift_d0": math.expm1(0.25 * ((mb_d0 * rs_fil) ** 2)),
        "max_contour_angle_gamma_diff_all": max_angle_gam_diff_all,
        "max_contour_angle_phi_rel_all": max_angle_phi_rel_all,
        "max_filon_gamma_diff_all_0p1_to_100": max_filon_gam_diff_all_0p1_100,
        "max_filon_phi_rel_all_0p1_to_100": max_filon_phi_rel_all_0p1_100,
        "max_matched_quad_gamma_diff_all": max_matched_quad_gam_diff_all,
        "max_matched_quad_phi_rel_all": max_matched_quad_phi_rel_all,
        "radii": real_rows,
    }

    # ------------------------------------------------------------------
    # P56B.4: Sourced Gauge-Invariant Proper Slab-Thickness Susceptibility
    #         c_H(q) & Live 3D Uniform-Sphere Thin-Shell Screening
    # ------------------------------------------------------------------
    ch_rows: list[dict[str, float]] = []
    for qv in CH_Q_GRID:
        sPk_c, sSc_c, sD0_c = _solve_q_batch(sb, complex(qv), [src_pk, src_sc, src_D0])
        phiN = -4.0 * math.pi * sb["G4"] / (qv * qv)
        dH_pk = _proper_dlnH(sb, sPk_c).real
        dH_sc = _proper_dlnH(sb, sSc_c).real
        dH_d0 = _proper_dlnH(sb, sD0_c).real
        ch_rows.append(
            {
                "q": float(qv),
                "dH_pk": dH_pk,
                "cH_pk_over_PhiN": dH_pk / phiN,
                "dH_sc": dH_sc,
                "cH_sc_over_PhiN": dH_sc / phiN,
                "dH_d0": dH_d0,
                "cH_d0_over_PhiN": dH_d0 / phiN,
            }
        )

    # Zero-spline, zero-Gibbs live complex-ray 3D uniform-sphere thin-shell integration directly on the
    # thick-wall breathing Green's function (Dirac_Ground_Bilayer, the strongest physical source |alp| ~ 9768,
    # zero local Qw contact term), plus finite-gap Scalar_Z4_Ground cross-check at (mR=50, md=2).
    # Exact identity: (sin(qr) - qr cos(qr))(sin(qR) - qR cos(qR))
    #   = (1/2) Re[ (1 - iqr)(1 + iqR) e^{iq(r-R)} - (1 - iqr)(1 - iqR) e^{iq(r+R)} ].
    # On [0, q0] (q0 <= 0.25/r) evaluate directly on real q; on [q0, inf) deform oscillating exponentials
    # onto the upper-half-plane ray q = q0 + s e^{i pi/4} (strictly below the pole q = i m_b).
    gl16_x, gl16_w = np.polynomial.legendre.leggauss(16)
    gl16_x = 0.5 * (gl16_x + 1.0)
    gl16_w = 0.5 * gl16_w
    norm_g4 = -4.0 * math.pi * sb["G4"]
    ei_pi4 = complex(math.cos(math.pi / 4.0), math.sin(math.pi / 4.0))

    def _eval_live_y_d0_sc(sb_use: dict[str, Any], srcs_use: dict[str, Any], q_val: complex) -> tuple[complex, complex]:
        sPk_b, sSc_b, sD0_b = _solve_q_batch(sb_use, q_val, [srcs_use["WarpPeak_ClosureA"], srcs_use["Scalar_Z4_Ground"], srcs_use["Dirac_Ground_Bilayer"]])
        aPk = _overlap_amp(sb_use, sPk_b, srcs_use["WarpPeak_ClosureA"])
        aSc = _overlap_amp(sb_use, sSc_b, srcs_use["Scalar_Z4_Ground"], subtract_contact=True)
        aD0 = _overlap_amp(sb_use, sD0_b, srcs_use["Dirac_Ground_Bilayer"])
        ng = -4.0 * math.pi * sb_use["G4"]
        return (aD0 - aPk) / ng, (aSc - aPk) / ng

    def _t5_ball_vals(mR: float, md: float, alp2_val: float) -> tuple[float, float, float]:
        e_2mR = math.exp(-2.0 * mR) if 2.0 * mR < 700.0 else 0.0
        e_md = math.exp(-md) if md < 700.0 else 0.0
        t5_exact = alp2_val * (1.5 / (mR**3)) * ((mR - 1.0) + (mR + 1.0) * e_2mR) * (1.0 + mR + md) * e_md
        e_mr = math.exp(-(mR + md)) if (mR + md) < 700.0 else 0.0
        pt_exact = alp2_val * (1.0 + mR + md) * e_mr
        thin_shell_asym = 1.5 * alp2_val / mR * (1.0 + md / mR) * e_md
        return t5_exact, thin_shell_asym, pt_exact

    def _live_ball_contour(
        mR: float,
        md: float,
        use_sc: bool = False,
        qmax_d0: float = BALL_QMAX_D0,
        sb_use: dict[str, Any] | None = None,
        srcs_use: dict[str, Any] | None = None,
    ) -> dict[str, float]:
        sb_loc = sb if sb_use is None else sb_use
        sr_loc = srcs if srcs_use is None else srcs_use
        m_val = mb_d0
        alp2_val = alp2_sc if use_sc else alp2_d0
        R_v = mR / m_val
        r_v = (mR + md) / m_val
        q0 = min(0.25 / r_v, 0.25 * m_val)
        acc = 0.0
        for qv, wv in zip(q0 * gl16_x, q0 * gl16_w):
            yd0, ysc = _eval_live_y_d0_sc(sb_loc, sr_loc, complex(float(qv)))
            yv = ysc if use_sc else yd0
            qr, qR = float(qv) * r_v, float(qv) * R_v
            fb = 1.0 - (qR**2) / 10.0 + (qR**4) / 280.0 if qR < 1e-3 else 3.0 * (math.sin(qR) - qR * math.cos(qR)) / (qR**3)
            kern = (2.0 / math.pi) * float(qv) * (math.sin(qr) - qr * math.cos(qr)) * fb
            acc += float(wv) * kern * yv.real
        if md > 0.0:
            s_edges = np.concatenate(([0.0], np.geomspace(1e-4 / (r_v + R_v), 45.0 / (md / m_val), 6)))
            s_nd = (s_edges[:-1, None] + (s_edges[1:, None] - s_edges[:-1, None]) * gl16_x[None, :]).ravel()
            s_wt = ((s_edges[1:, None] - s_edges[:-1, None]) * gl16_w[None, :]).ravel()
            for sv, wv in zip(s_nd, s_wt):
                q_c = q0 + float(sv) * ei_pi4
                yd0, ysc = _eval_live_y_d0_sc(sb_loc, sr_loc, q_c)
                yv = ysc if use_sc else yd0
                t1 = (1.0 - 1j * q_c * r_v) * (1.0 + 1j * q_c * R_v) * cmath.exp(1j * q_c * (r_v - R_v))
                t2 = (1.0 - 1j * q_c * r_v) * (1.0 - 1j * q_c * R_v) * cmath.exp(1j * q_c * (r_v + R_v))
                fac = (3.0 / (math.pi * (R_v**3))) * ((t1 - t2) / (q_c * q_c)) * ei_pi4
                acc += float(wv) * (fac * yv).real
        else:
            q_edges = np.geomspace(q0, max(50.0 / R_v, qmax_d0), 8)
            q_nd = (q_edges[:-1, None] + (q_edges[1:, None] - q_edges[:-1, None]) * gl16_x[None, :]).ravel()
            q_wt = ((q_edges[1:, None] - q_edges[:-1, None]) * gl16_w[None, :]).ravel()
            for qv, wv in zip(q_nd, q_wt):
                yd0, ysc = _eval_live_y_d0_sc(sb_loc, sr_loc, complex(float(qv)))
                yv = ysc if use_sc else yd0
                fac1 = (3.0 / (math.pi * (R_v**3))) * ((1.0 + (float(qv) * R_v) ** 2) / (float(qv) ** 2))
                acc += float(wv) * fac1 * yv.real
            s_edges = np.concatenate(([0.0], np.geomspace(1e-4 / R_v, 30.0 / R_v, 5)))
            s_nd = (s_edges[:-1, None] + (s_edges[1:, None] - s_edges[:-1, None]) * gl16_x[None, :]).ravel()
            s_wt = ((s_edges[1:, None] - s_edges[:-1, None]) * gl16_w[None, :]).ravel()
            for sv, wv in zip(s_nd, s_wt):
                q_c = q0 + float(sv) * ei_pi4
                yd0, ysc = _eval_live_y_d0_sc(sb_loc, sr_loc, q_c)
                yv = ysc if use_sc else yd0
                fac2 = -(3.0 / (math.pi * (R_v**3))) * (((1.0 - 1j * q_c * R_v) ** 2) * cmath.exp(2j * q_c * R_v) / (q_c * q_c)) * ei_pi4
                acc += float(wv) * (fac2 * yv).real

        t5_exact, thin_shell_asym, pt_exact = _t5_ball_vals(mR, md, alp2_val)
        return {
            "m_b_R": float(mR),
            "m_b_d": float(md),
            "live_contour_ratio": float(acc),
            "t5_exact_yukawa_ratio": t5_exact,
            "thin_shell_asym_ratio": thin_shell_asym,
            "point_source_ratio": pt_exact,
            "live_vs_t5_rel_diff": abs(float(acc) - t5_exact) / max(abs(t5_exact), 1e-30),
        }

    ball_screening_d0: list[dict[str, float]] = []
    for mR in BALL_MR_GRID:
        for md in BALL_MD_GRID:
            ball_screening_d0.append(_live_ball_contour(mR, md, use_sc=False))
    # Explicit d=0 UV cutoff refinement (qmax = 5 vs 50) + analytic Yukawa tail formula + 3-grid (361 -> 541 -> 721) convergence
    b_mR50_q5 = _live_ball_contour(50.0, 0.0, use_sc=False, qmax_d0=5.0)
    b_mR50_q50 = next(r for r in ball_screening_d0 if r["m_b_R"] == 50.0 and r["m_b_d"] == 0.0)
    b_mR50_coarse = _live_ball_contour(50.0, 0.0, use_sc=False, qmax_d0=BALL_QMAX_D0, sb_use=sb_coarse, srcs_use=srcs_coarse)
    b_mR50_fine = _live_ball_contour(50.0, 0.0, use_sc=False, qmax_d0=BALL_QMAX_D0, sb_use=sb_fine, srcs_use=srcs_fine)
    t_tail_5 = mb_d0 / 5.0
    t_tail_50 = mb_d0 / BALL_QMAX_D0
    yuk_tail_5 = (3.0 * alp2_d0 / (math.pi * (50.0**3))) * (t_tail_5 + (50.0**2 - 1.0) * math.atan(t_tail_5))
    yuk_tail_50 = (3.0 * alp2_d0 / (math.pi * (50.0**3))) * (t_tail_50 + (50.0**2 - 1.0) * math.atan(t_tail_50))
    b_d35 = abs(b_mR50_coarse["live_contour_ratio"] - b_mR50_q50["live_contour_ratio"])
    b_d57 = abs(b_mR50_q50["live_contour_ratio"] - b_mR50_fine["live_contour_ratio"])
    d0_uv_and_grid_check = {
        "m_b_R": 50.0,
        "live_qmax5": b_mR50_q5["live_contour_ratio"],
        "live_qmax50": b_mR50_q50["live_contour_ratio"],
        "live_qmax50_coarse361": b_mR50_coarse["live_contour_ratio"],
        "live_qmax50_fine721": b_mR50_fine["live_contour_ratio"],
        "analytic_yukawa_tail_qmax5_rel": yuk_tail_5 / b_mR50_q50["t5_exact_yukawa_ratio"],
        "analytic_yukawa_tail_qmax50_rel": yuk_tail_50 / b_mR50_q50["t5_exact_yukawa_ratio"],
        "grid_rel_diff_361_541": b_d35 / max(abs(b_mR50_q50["live_contour_ratio"]), 1e-30),
        "grid_rel_diff_541_721": b_d57 / max(abs(b_mR50_fine["live_contour_ratio"]), 1e-30),
        "grid_ratio_361_541_721": b_d35 / max(b_d57, 1e-30),
    }

    # Scalar_Z4_Ground finite-gap cross-check at R = 50 / m_b(D0), d = 2 / m_b(D0):
    # Report BOTH common-mass (m_b(D0)) AND channel-specific (m_b(Sc0)) benchmarks separately.
    ball_sc_common = _live_ball_contour(50.0, 2.0, use_sc=True)
    mR_sc_ch = 50.0 * (mb_sc / mb_d0)
    md_sc_ch = 2.0 * (mb_sc / mb_d0)
    t5_sc_ch, ts_sc_ch, pt_sc_ch = _t5_ball_vals(mR_sc_ch, md_sc_ch, alp2_sc)
    ball_screening_sc_gap = {
        **ball_sc_common,
        "channel_specific_m_b_R": mR_sc_ch,
        "channel_specific_m_b_d": md_sc_ch,
        "channel_specific_t5_ratio": t5_sc_ch,
        "channel_specific_rel_diff": abs(ball_sc_common["live_contour_ratio"] - t5_sc_ch) / max(abs(t5_sc_ch), 1e-30),
    }

    # Illustrative macroscopic Yukawa force-ratio benchmarks (explicitly NOT apparatus-specific differential-acceleration predictions;
    # all exponentially suppressed gap/orbital ratios reported in exact non-underflowing log10 form rather than underflowed 0.0).
    scale_w = p54.SCALE_W_PHYS
    m_b_phys_gut_inv_m = mb_d0 / (scale_w * (HBAR_C_GEV_M / ARCH2_LAMBDA_GEV))
    lambda_b_submm_m = EOTWASH_GAP_M / breathing_pole["l_eff_over_lambda_breath"]
    m_b_submm_inv_m = 1.0 / lambda_b_submm_m
    inv_ln10 = 1.0 / math.log(10.0)

    def _lab_bench(m_inv_m: float, label: str) -> dict[str, Any]:
        m_R_earth = m_inv_m * EARTH_RADIUS_M
        m_d_micro = m_inv_m * MICROSCOPE_ALT_M
        m_d_ew = m_inv_m * EOTWASH_GAP_M
        surf_sc_earth = 1.5 * alp2_sc / m_R_earth
        surf_d0_earth = 1.5 * alp2_d0 / m_R_earth
        m_R_ew = m_inv_m * 0.01
        log10_ew_exp = -m_d_ew * inv_ln10
        log10_mic_exp = -m_d_micro * inv_ln10
        log10_ew_sc = math.log10((1.5 * alp2_sc / m_R_ew) * (1.0 + EOTWASH_GAP_M / 0.01)) + log10_ew_exp
        log10_ew_d0 = math.log10((1.5 * alp2_d0 / m_R_ew) * (1.0 + EOTWASH_GAP_M / 0.01)) + log10_ew_exp
        log10_mic_d0 = math.log10((1.5 * alp2_d0 / m_R_earth) * (1.0 + MICROSCOPE_ALT_M / EARTH_RADIUS_M)) + log10_mic_exp
        return {
            "regime": label,
            "interpretation": BENCHMARK_INTERP,
            "lambda_breath_m": 1.0 / m_inv_m,
            "m_b_R_earth": m_R_earth,
            "m_b_d_eotwash": m_d_ew,
            "m_b_d_microscope": m_d_micro,
            "earth_surface_d0_thin_shell_Sc0": surf_sc_earth,
            "earth_surface_d0_thin_shell_D0": surf_d0_earth,
            "log10_eotwash_exp_suppression": log10_ew_exp,
            "log10_eotwash_gap_38p6um_Sc0": log10_ew_sc,
            "log10_eotwash_gap_38p6um_D0": log10_ew_d0,
            "eotwash_underflows_float64": bool(log10_ew_d0 < -308.0),
            "log10_microscope_exp_suppression": log10_mic_exp,
            "log10_microscope_orbit_D0": log10_mic_d0,
            "microscope_underflows_float64": bool(log10_mic_d0 < -308.0),
        }

    lab_benchmarks = {
        "GUT_scale_Arch2_Lambda": _lab_bench(m_b_phys_gut_inv_m, "GUT_scale_Lambda_3.459e15_GeV"),
        "Submm_RS2_Boundary_38p6um": _lab_bench(m_b_submm_inv_m, "WorstCase_Submm_leff_38.6um"),
    }

    p56b4 = {
        "proper_slab_thickness_cH_q": ch_rows,
        "extended_sphere_screening_D0": ball_screening_d0,
        "d0_uv_and_grid_check": d0_uv_and_grid_check,
        "extended_sphere_screening_Sc0_gap": ball_screening_sc_gap,
        "illustrative_yukawa_benchmarks": lab_benchmarks,
    }

    # ------------------------------------------------------------------
    # P56B.5: 5 Independent Paired Must-Fail Kill Controls (K1-K5)
    # ------------------------------------------------------------------
    # K1: Unwarped Flat-5D Raw Coupled 2N x 2N Solver
    k1_rows = []
    rho_flat = np.exp(-0.5 * (sb["w"] / 2.0) ** 2)
    rho_flat /= float(np.sum(sb["wt"] * rho_flat))
    for qr in K1_Q_RATIOS:
        k1_rows.append(_solve_flat5d_raw_coupled(sb["n_pts"], sb["l_half"], sb["M50"], qr * sb["k_eff"], rho_flat))
    k1_max_gam_err = max(abs(r["gamma"] - 0.5) for r in k1_rows)
    k1_max_gww = max(r["gww_rel_res"] for r in k1_rows)
    k1_mono_ok = bool(k1_rows[0]["phi_eff"] < k1_rows[1]["phi_eff"] < k1_rows[2]["phi_eff"] < 0.0)

    # K2: Frozen Slab (dsig = 0) on Live Asymmetric V2B_ZeroEps at q = 0.5 * k_eff
    q_frz = 0.5 * sb["k_eff"]
    sPk_frz = _solve_q_batch(sb, complex(q_frz), [src_pk])[0]
    hT_f = sPk_frz["hT"].real
    hT_pf = sPk_frz["hT_p"].real
    # Solve exact frozen constraint ODE S' + 2 A' S = -(2/3) hT' from +L inward using exterior S_part(+L)
    z_pf = math.exp(-sb["A"][-1]) / sb["k_p"]
    x_pf = q_frz * z_pf
    r02_pf = (_besselk_ratio_prev_c(1.0, complex(x_pf)) * _besselk_ratio_prev_c(2.0, complex(x_pf))).real
    s_part_R = -(2.0 / 3.0) * r02_pf * hT_f[-1]
    int_e2_hp = spi.cumulative_trapezoid(sb["e2A"] * hT_pf, sb["w"], initial=0.0)
    S_frz = sb["em2A"] * (sb["e2A"][-1] * s_part_R + (2.0 / 3.0) * (int_e2_hp[-1] - int_e2_hp))
    frz_ode_res = float(
        np.max(np.abs((sb["d1"] @ S_frz + 2.0 * sb["Ap"] * S_frz + (2.0 / 3.0) * hT_pf)[4:-4]))
        / max(float(np.max(np.abs((2.0 / 3.0) * hT_pf[4:-4]))), 1e-30)
    )
    # Plug S_frz into E^w_w|_{dsig=0} = M * (1/2) e^{-2A} [3 q^2 S + 2 q^2 hT + (2/M) e^{2A} r_can^2 S - 4 e^{2A} A' hT'] - pw
    eww_frz = (
        0.5
        * sb["M50"]
        * sb["em2A"]
        * (
            3.0 * (q_frz**2) * S_frz
            + 2.0 * (q_frz**2) * hT_f
            + (2.0 / sb["M50"]) * sb["e2A"] * (sb["r_can"] ** 2) * S_frz
            - 4.0 * sb["e2A"] * sb["Ap"] * hT_pf
        )
        - src_pk["pw"]
    )
    scale_frz = max(float(np.max(np.abs(sb["M50"] * (q_frz**2) * sb["em2A"][4:-4] * hT_f[4:-4]))), 1e-30)
    k2_eww_viol = float(np.max(np.abs(eww_frz[4:-4])) / scale_frz)

    # K3: Non-Conserved Off-Peak Closure A (J_sig = 0) at w = 0 and Left Face w = -5.5 on Asymmetric Wall
    k3_cases: dict[str, dict[str, float]] = {}
    for nm, w0 in (("center_w0", 0.0), ("left_face_m5p5", -5.5)):
        raw_k3 = np.exp(-0.5 * ((sb["w"] - w0) / 1.5) ** 2)
        rho_k3 = raw_k3 / float(np.sum(sb["wt"] * sb["e4A"] * raw_k3))
        int_ar = float(np.sum(sb["wt"] * sb["e4A"] * sb["Ap"] * rho_k3))
        pw_k3 = spi.cumulative_trapezoid(-sb["e4A"] * sb["Ap"] * rho_k3, sb["w"], initial=0.0) / sb["e4A"]
        leak_rel = abs(float(pw_k3[-1])) / max(float(np.max(np.abs(pw_k3))), 1e-30)
        k3_cases[nm] = {"w0": w0, "global_int_e4A_Ap_rho": int_ar, "pw_right_leak_rel": leak_rel}

    # K4: Prescribed conserved transverse traceless stress (T^1_1=0, T^2_2=T^3_3=pp=0.5*rho => T=0) solved through LIVE asymmetric thick-wall solver
    q_k4 = 1e-4 * sb["k_eff"]
    sTT_k4, sPk_k4 = _solve_q_batch(sb, complex(q_k4), [src_tt, src_pk])
    phi_tt_dust = _overlap_amp(sb, sTT_k4, src_dust0).real
    phi_pk_dust = _overlap_amp(sb, sPk_k4, src_dust0).real
    phot_tt = _photon_amp(sb, sTT_k4).real
    active_mass_k4 = phi_tt_dust / phi_pk_dust
    gamma_k4 = phot_tt / phi_tt_dust - 1.0

    # K5: Unscreened Massless Breathing Scalar (m_b = 0) at live Scalar_Z4_0 coupling (and reference alpha = 0.1)
    gam_bd_sc = (1.0 - alp2_sc) / (1.0 + alp2_sc)
    gam_bd_0p1 = (1.0 - 0.01) / (1.0 + 0.01)
    cas_sc_v = abs(gam_bd_sc - 1.0) / CASSINI_GAMMA_BOUND
    cas_01_v = abs(gam_bd_0p1 - 1.0) / CASSINI_GAMMA_BOUND
    k5_ctrl = {
        "alpha_sq_Sc0": alp2_sc,
        "gamma_massless_Sc0": gam_bd_sc,
        "cassini_excess_Sc0": cas_sc_v,
        "gamma_massless_alpha0p1": gam_bd_0p1,
        "cassini_excess_alpha0p1": cas_01_v,
        "wep_massless_Sc0_vs_pk": alp2_sc / (1.0 + alp2_sc),
    }

    p56b5 = {
        "K1_Unwarped_Flat5D_RawCoupled": {
            "rows": k1_rows,
            "max_abs_gamma_minus_half": k1_max_gam_err,
            "killed_4d_gr": bool(k1_max_gam_err < 1e-4 and k1_max_gww < 1e-4 and k1_mono_ok),
        },
        "K2_Frozen_Slab_dsig0": {
            "q": float(q_frz),
            "frozen_ode_rel_err": frz_ode_res,
            "eww_constraint_rel_violation": k2_eww_viol,
            "killed_frozen_slab": bool(frz_ode_res < 1e-4 and k2_eww_viol > 100.0),
        },
        "K3_NonConserved_OffPeak_ClosureA": {
            "cases": k3_cases,
            "killed_offpeak_Jsig0": bool(k3_cases["center_w0"]["pw_right_leak_rel"] > 0.5 and k3_cases["left_face_m5p5"]["pw_right_leak_rel"] > 0.5),
        },
        "K4_Transverse_Traceless_Source": {
            "q": float(q_k4),
            "qualification": K4_CTRL_QUAL,
            "phi_tt_dust": phi_tt_dust,
            "phi_pk_dust": phi_pk_dust,
            "phot_tt": phot_tt,
            "active_mass_ratio": active_mass_k4,
            "gamma_metric": gamma_k4,
            "killed_gamma1": bool(abs(active_mass_k4 - 2.0) < 1e-3 and abs(gamma_k4 - 0.5) < 1e-3),
        },
        "K5_Unscreened_Massless_Breathing": {
            **k5_ctrl,
            "killed_massless_scalar": _k5_killed_predicate(cas_sc_v, cas_01_v),
        },
    }

    return {
        "P56B_1_background_sources_and_pde": p56b1,
        "P56B_2_qspace_crossover_and_breathing": p56b2,
        "P56B_3_realspace_crossover_and_gt": p56b3,
        "P56B_4_thickness_cH_and_extended_screening": p56b4,
        "P56B_5_paired_kill_controls": p56b5,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# MODULE P56C: GATE ADJUDICATION, AUDIT-HARDENED VALIDATOR, & STDOUT RENDERER
# ==============================================================================
def evaluate_p56c_gates(up_pins: dict[str, Any], p56a: dict[str, Any], p56b: dict[str, Any]) -> dict[str, Any]:
    b1 = p56b["P56B_1_background_sources_and_pde"]
    b2 = p56b["P56B_2_qspace_crossover_and_breathing"]
    b3 = p56b["P56B_3_realspace_crossover_and_gt"]
    b4 = p56b["P56B_4_thickness_cH_and_extended_screening"]
    b5 = p56b["P56B_5_paired_kill_controls"]

    bg = b1["background_cross_check"]
    ref = up_pins["reference_scalars"]
    g1 = bool(
        up_pins["verified"]
        and p56a["all_passed"]
        and p56a["passed_count"] == 6
        and bg["ham_rel_max"] < 1e-8
        and bg["H_grad_rel_diff_p54"] < 1e-4
        and abs(bg["k_minus"] - ref["p54_k_minus"]) / ref["p54_k_minus"] < 1e-4
        and abs(bg["k_plus"] - ref["p54_k_plus"]) / ref["p54_k_plus"] < 1e-4
        and bg["k_eff_rel_diff_p54"] < 1e-4
        and bg["k_eff_rel_diff_c2"] < 1e-4
        and bg["I_tot_rel_diff_p54"] < 1e-4
        and bg["mD0_rel_diff_p54"] < 2e-3
    )

    sm_meta = b1["sources_meta"]
    pde_r = b1["raw_5_einstein_residuals"]
    max_pde_op_2nd = max(
        max(rec[k] for k in ("E00_rel_op", "E11_rel_op", "E22_rel_op"))
        for rec in pde_r.values()
    )
    max_eww_op = max(rec["Eww_rel_op"] for rec in pde_r.values())
    max_pde_src = max(
        max(rec[k] for k in ("E00_rel_src", "E11_rel_src", "E22_rel_src", "Eww_rel_src"))
        for rec in pde_r.values()
    )
    max_pde_alg = max(
        max(rec[k] for k in ("E00_m_E22_rel_src", "E11_m_E22_rel_src"))
        for rec in pde_r.values()
    )
    max_exw_fd2 = max(rec["Exw_rel_fd2"] for rec in pde_r.values())
    omit_chk = b1["omitted_stress_negative_check"]
    conv_pk = b1["raw_5_einstein_convergence_pk"]
    g2 = bool(
        max_pde_op_2nd < 1e-5
        and max_eww_op < 1e-3
        and max_pde_src < 1e-2
        and max_pde_alg < 1e-3
        and max_exw_fd2 < 1e-3
        and omit_chk["E22_omit_jump_factor"] > 50.0
        and omit_chk["E11_m_E22_omit_pp_rel_src"] > 0.25
        and conv_pk["observed_order_541_721"] > 3.5
        and conv_pk["observed_order_721_1441"] > 3.5
        and sm_meta["Scalar_Z4_Ground"]["bvp_converged"] is True
        and sm_meta["Scalar_Z4_Ground"]["max_ode_res"] < 1e-8
        and abs(sm_meta["Scalar_Z4_Ground"]["virial_int_p"]) < 1e-10
        and sm_meta["Scalar_Z4_Ground"]["Qw_right_leak_rel"] < 1e-10
        and sm_meta["Scalar_Z4_Ground"]["cons_x_err_fd4"] < 1e-3
        and sm_meta["Dirac_Ground_Bilayer"]["bvp_converged"] is True
        and sm_meta["Dirac_Ground_Bilayer"]["max_ode_res"] < 1e-8
        and sm_meta["Dirac_Ground_Bilayer"]["cons_err_analytic"] < 1e-12
        and sm_meta["WarpPeak_ClosureA"]["pw_right_leak_rel"] < 1e-12
        and sm_meta["WarpPeak_ClosureA"]["cons_err_fd4"] < 1e-5
        and all(sm_meta[nm]["cons_err_fd4"] < 1e-4 for nm in sm_meta)
    )

    q_ir = b2["q_scan"][0]
    q_uv = b2["q_scan"][-1]
    gt = b2["gauge_invariance_test"]
    rf = b2["refinement"]
    br = b2["breathing_resonance"]
    sh = br["shared_mass_fit"]
    g3 = bool(
        abs(q_ir["gamma_pk_photon"] - 1.0) < 1e-5
        and abs(q_ir["SD_pk_photon"] - (-1.0 / 6.0)) < 1e-5
        and abs(q_ir["gamma_L_coinc"] - 1.0) < 1e-5
        and abs(q_ir["gamma_sc_photon"] - 1.0) < 1e-5
        and abs(q_ir["gamma_d0_photon"] - 1.0) < 5e-4
        and abs(q_uv["gamma_pk_coinc"] - 0.5) < 0.02
        and q_ir["reciprocity_LR_rel"] < 1e-11
        and q_ir["wep_LL_RR_rel"] < 1e-9
        and gt["overlap_rel_change"] < 1e-11
        and gt["scalar_overlap_rel_change"] < 1e-5
        and gt["single_point_Phi0_rel_change"] > 0.1
        and rf["gamma_grid_diff_541_721"] < 1e-5
        and rf["gamma_box_diff_L18_L22"] < 1e-5
        and rf["proper_dlnH_grid_rel_diff_541_721"] < 1e-2
        and rf["proper_dlnH_grid_ratio_361_541_721"] > 2.2
        and br["m_b_sq_vs_c2_W02_rel_diff"] < 1e-2
        and br["window_sensitivity_D0"]["m_b_sq_rel_shift_A_vs_B"] < 1e-3
        and abs(br["rank1_factorization_diff_q1_q3"] - 1.0) < 1e-2
        and abs(br["rank1_factorization_diff_q2_q4"] - 1.0) < 1e-2
        and br["Dirac_Ground_Bilayer"]["q4_diff_rel_err"] < 1e-2
        and br["Cross_D0_Sc0"]["q4_diff_rel_err"] < 2e-2
        and sh["sc0_q2_diff_rel_err"] < 1e-2
        and sh["sc0_q4_diff_rel_err"] < 1e-2
        and sh["cross_q4_diff_rel_err"] < 1e-2
    )

    r_0p01 = b3["radii"][0]
    r_1p0 = next(r for r in b3["radii"] if abs(r["r_over_leff"] - 1.0) < 1e-9)
    r_1000 = b3["radii"][-1]
    c_phi_rel = abs(r_1000["c_phi_meas"] - b3["c_phi_asym_thick_pred"]) / b3["c_phi_asym_thick_pred"]
    c_psi_rel = abs(r_1000["c_psi_meas"] - b3["c_psi_asym_thick_pred"]) / b3["c_psi_asym_thick_pred"]
    g4 = bool(
        abs(r_0p01["gamma_pk"] - 0.5) < 0.02
        and abs(r_1p0["gamma_pk"] - r_1p0["thin_rs2_gamma"]) < 5e-3
        and abs(r_1000["gamma_pk"] - 1.0) < 1e-5
        and abs(r_1000["SD_pk"] - (-1.0 / 6.0)) < 1e-5
        and abs(r_1000["gamma_sc"] - 1.0) < 1e-5
        and abs(r_1000["gamma_d0"] - 1.0) < 1e-5
        and r_1000["wep_sc_pk_rel"] < 1e-7
        and r_1000["wep_d0_pk_rel"] < 1e-7
        and c_phi_rel < 5e-3
        and c_psi_rel < 5e-3
        and b3["max_contour_angle_gamma_diff_all"] < 1e-6
        and b3["max_contour_angle_phi_rel_all"] < 1e-6
        and b3["max_filon_gamma_diff_all_0p1_to_100"] < 1e-3
        and b3["max_filon_phi_rel_all_0p1_to_100"] < 1e-3
        and b3["max_matched_quad_gamma_diff_all"] < 2e-4
        and b3["max_matched_quad_phi_rel_all"] < 2e-4
    )

    ch_q0 = b4["proper_slab_thickness_cH_q"][0]
    ball_mR50_d0 = next(r for r in b4["extended_sphere_screening_D0"] if r["m_b_R"] == 50.0 and r["m_b_d"] == 0.0)
    ball_mR50_d10 = next(r for r in b4["extended_sphere_screening_D0"] if r["m_b_R"] == 50.0 and r["m_b_d"] == 10.0)
    ball_sc_gap = b4["extended_sphere_screening_Sc0_gap"]
    uv_chk = b4["d0_uv_and_grid_check"]
    lab_gut = b4["illustrative_yukawa_benchmarks"]["GUT_scale_Arch2_Lambda"]
    obs_uv_shift = (uv_chk["live_qmax50"] - uv_chk["live_qmax5"]) / ball_mR50_d0["t5_exact_yukawa_ratio"]
    ana_uv_shift = uv_chk["analytic_yukawa_tail_qmax5_rel"] - uv_chk["analytic_yukawa_tail_qmax50_rel"]
    g5 = bool(
        gt["proper_dlnH_rel_change"] < 1e-11
        and abs(ch_q0["cH_pk_over_PhiN"]) < 1e-6
        and abs(ch_q0["cH_sc_over_PhiN"]) < 1e-5
        and abs(ch_q0["cH_d0_over_PhiN"]) < 1e-2
        and ball_mR50_d0["live_vs_t5_rel_diff"] < 1e-3
        and ball_mR50_d10["live_vs_t5_rel_diff"] < 1e-2
        and uv_chk["grid_rel_diff_541_721"] < 1e-3
        and abs(obs_uv_shift - ana_uv_shift) / max(abs(ana_uv_shift), 1e-30) < 0.2
        and ball_sc_gap["live_vs_t5_rel_diff"] < 0.05
        and ball_sc_gap["channel_specific_rel_diff"] < 5e-3
        and ball_mR50_d0["live_contour_ratio"] > 1e15 * max(ball_mR50_d0["point_source_ratio"], 1e-300)
        and lab_gut["earth_surface_d0_thin_shell_D0"] < 1e-20
        and lab_gut["m_b_d_eotwash"] > 700.0
    )

    g6 = bool(
        b5["K1_Unwarped_Flat5D_RawCoupled"]["killed_4d_gr"] is True
        and b5["K2_Frozen_Slab_dsig0"]["killed_frozen_slab"] is True
        and b5["K3_NonConserved_OffPeak_ClosureA"]["killed_offpeak_Jsig0"] is True
        and b5["K4_Transverse_Traceless_Source"]["killed_gamma1"] is True
        and b5["K5_Unscreened_Massless_Breathing"]["killed_massless_scalar"] is True
    )

    checks = {
        "G1_sympy_proofs_and_upstream_pins": g1,
        "G2_raw_5_einstein_residuals_and_bvp_sources": g2,
        "G3_qspace_SD_to_minus_1_6_gauge_reciprocity_and_breathing": g3,
        "G4_realspace_5dec_crossover_gt_and_dual_method": g4,
        "G5_proper_thickness_cH_and_extended_sphere_screening": g5,
        "G6_five_paired_must_fail_controls": g6,
    }
    passed = sum(1 for v in checks.values() if v)
    return {
        "checks": checks,
        "passed_count": passed,
        "total_count": len(checks),
        "run_valid": bool(passed == len(checks)),
        "key_diagnostics": {
            "max_raw_5_einstein_rel_op_2nd": max_pde_op_2nd,
            "max_raw_5_einstein_eww_op": max_eww_op,
            "max_raw_5_einstein_rel_src": max_pde_src,
            "k4_omitted_pp_jump_factor": omit_chk["E22_omit_jump_factor"],
            "q_ir_gamma_pk": q_ir["gamma_pk_photon"],
            "q_ir_SD_pk": q_ir["SD_pk_photon"],
            "q_ir_reciprocity_LR": q_ir["reciprocity_LR_rel"],
            "gauge_overlap_rel_change": gt["overlap_rel_change"],
            "gauge_scalar_overlap_rel_change": gt["scalar_overlap_rel_change"],
            "gauge_single_point_rel_change": gt["single_point_Phi0_rel_change"],
            "breathing_m_b_sq": br["Dirac_Ground_Bilayer"]["m_b_sq"],
            "breathing_m_b_sq_rel_diff_c2": br["m_b_sq_vs_c2_W02_rel_diff"],
            "breathing_rank1_diff_q1_q3": br["rank1_factorization_diff_q1_q3"],
            "breathing_rank1_diff_q2_q4": br["rank1_factorization_diff_q2_q4"],
            "r1000_gamma_pk": r_1000["gamma_pk"],
            "r1000_SD_pk": r_1000["SD_pk"],
            "r1000_c_phi_meas": r_1000["c_phi_meas"],
            "r1000_c_psi_meas": r_1000["c_psi_meas"],
            "c_phi_thick_pred": b3["c_phi_asym_thick_pred"],
            "c_psi_thick_pred": b3["c_psi_asym_thick_pred"],
            "max_contour_angle_gamma_diff_all": b3["max_contour_angle_gamma_diff_all"],
            "max_contour_angle_phi_rel_all": b3["max_contour_angle_phi_rel_all"],
            "max_filon_gamma_diff_all": b3["max_filon_gamma_diff_all_0p1_to_100"],
            "max_filon_phi_rel_all": b3["max_filon_phi_rel_all_0p1_to_100"],
            "max_matched_quad_gamma_diff_all": b3["max_matched_quad_gamma_diff_all"],
            "max_matched_quad_phi_rel_all": b3["max_matched_quad_phi_rel_all"],
            "k4_transverse_traceless_active_mass": b5["K4_Transverse_Traceless_Source"]["active_mass_ratio"],
            "k4_transverse_traceless_gamma": b5["K4_Transverse_Traceless_Source"]["gamma_metric"],
        },
    }


def validate_evidence_integrity(doc: Any, *, check_env: bool = True) -> tuple[bool, bool, list[str]]:
    """Fail-closed standalone validator checking complete recursive schemas on every nested
    dictionary and list, strict scalar types and physical domains, exact provenance & upstream pins,
    cryptographic digests, exhaustive arithmetic cross-links with dimensionally appropriate tolerances,
    all P56A predicates, all G1-G6 gates, and UTF-8 stdout rendering."""
    errors: list[str] = []
    if not isinstance(doc, dict):
        return False, False, ["root_not_dict"]
    if not _check_json_tree(doc):
        return False, False, ["invalid_json_tree_types_or_nonfinite"]

    req_top = {"probe_id", "provenance", "modules", "run_valid", "runtime_s", "payload_sha256", "envelope_digest", "open_seams"}
    if set(doc.keys()) != req_top:
        errors.append("top_level_key_mismatch")
        return False, False, errors
    if doc["probe_id"] != SCHEMA_VERSION:
        errors.append("schema_version_mismatch")
    if not _is_exact_bool(doc["run_valid"]):
        errors.append("run_valid_not_bool")
    if not (_is_real(doc["runtime_s"]) and float(doc["runtime_s"]) >= 0.0):
        errors.append("invalid_runtime_s")
    if not (_is_hex64(doc["payload_sha256"]) and _is_hex64(doc["envelope_digest"])):
        errors.append("invalid_digest_format")
    if doc["open_seams"] != list(CANONICAL_OPEN_SEAMS):
        errors.append("open_seams_mismatch")

    mods = doc["modules"]
    prov = doc["provenance"]
    if not isinstance(mods, dict) or not isinstance(prov, dict):
        return False, False, errors + ["modules_or_provenance_not_dict"]

    # Reject any unexpected runtime_s key ANYWHERE in the entire document tree outside the 3 designated slots
    _ALLOWED_RT_PATHS = {("runtime_s",), ("modules", "P56A", "runtime_s"), ("modules", "P56B", "runtime_s")}

    def _has_stray_runtime(obj: Any, path: tuple[str, ...]) -> bool:
        if isinstance(obj, dict):
            for k, v in obj.items():
                p_next = path + (k,)
                if k == "runtime_s" and p_next not in _ALLOWED_RT_PATHS:
                    return True
                if _has_stray_runtime(v, p_next):
                    return True
        elif isinstance(obj, list):
            for x in obj:
                if _has_stray_runtime(x, path):
                    return True
        return False

    if _has_stray_runtime(doc, ()):
        errors.append("stray_nested_runtime_s_key")

    # Verify cryptographic digests using strictly designated runtime stripping
    try:
        calc_payload_sha = _sha256_bytes(_canonical_bytes(_strip_designated_runtimes(mods)))
        if calc_payload_sha != doc["payload_sha256"]:
            errors.append("payload_sha256_mismatch")
        env_obj = {
            "probe_id": doc["probe_id"],
            "provenance": prov,
            "open_seams": doc["open_seams"],
            "payload_sha256": doc["payload_sha256"],
            "run_valid": doc["run_valid"],
        }
        calc_env_sha = _sha256_bytes(_canonical_bytes(env_obj))
        if calc_env_sha != doc["envelope_digest"]:
            errors.append("envelope_digest_mismatch")
    except Exception as exc:
        errors.append(f"digest_exception:{type(exc).__name__}")
        return False, False, errors

    def _req_real(val: Any, tag: str) -> float:
        if not _is_real(val):
            raise TypeError(f"nonreal:{tag}")
        return float(val)

    def _req_nonneg(val: Any, tag: str) -> float:
        fv = _req_real(val, tag)
        if fv < 0.0:
            raise ValueError(f"negative:{tag}")
        return fv

    def _req_pos(val: Any, tag: str, lo: float = 1e-30, hi: float = 1e30) -> float:
        fv = _req_real(val, tag)
        if not (lo <= fv <= hi):
            raise ValueError(f"out_of_domain:{tag}")
        return fv

    def _check_exact_dict(obj: Any, spec: dict[str, Any], tag: str) -> bool:
        """Enforce exact dictionary key set and strict scalar/container types for every single field."""
        if not isinstance(obj, dict) or set(obj.keys()) != set(spec.keys()):
            errors.append(f"schema_keys_mismatch:{tag}")
            return False
        ok = True
        for k, rule in spec.items():
            v = obj[k]
            if rule == "real":
                if not _is_real(v):
                    errors.append(f"schema_type_real:{tag}:{k}")
                    ok = False
            elif rule == "nonneg":
                if not (_is_real(v) and float(v) >= 0.0):
                    errors.append(f"schema_type_nonneg:{tag}:{k}")
                    ok = False
            elif rule == "pos":
                if not (_is_real(v) and float(v) > 0.0):
                    errors.append(f"schema_type_pos:{tag}:{k}")
                    ok = False
            elif rule == "int":
                if not _is_exact_int(v):
                    errors.append(f"schema_type_int:{tag}:{k}")
                    ok = False
            elif rule == "bool":
                if not _is_exact_bool(v):
                    errors.append(f"schema_type_bool:{tag}:{k}")
                    ok = False
            elif rule == "str":
                if not (isinstance(v, str) and len(v) > 0):
                    errors.append(f"schema_type_str:{tag}:{k}")
                    ok = False
            elif rule == "dict":
                if not isinstance(v, dict):
                    errors.append(f"schema_type_dict:{tag}:{k}")
                    ok = False
            elif rule == "list":
                if not isinstance(v, list):
                    errors.append(f"schema_type_list:{tag}:{k}")
                    ok = False
            elif isinstance(rule, tuple) and len(rule) == 2 and rule[0] == "eq":
                exp_v = rule[1]
                if isinstance(exp_v, bool):
                    if v is not exp_v:
                        errors.append(f"schema_val_mismatch:{tag}:{k}")
                        ok = False
                elif isinstance(exp_v, int):
                    if not (_is_exact_int(v) and v == exp_v):
                        errors.append(f"schema_val_mismatch:{tag}:{k}")
                        ok = False
                elif v != exp_v:
                    errors.append(f"schema_val_mismatch:{tag}:{k}")
                    ok = False
            else:
                raise ValueError(f"unknown_schema_rule:{rule}")
        return ok

    # Verify complete provenance schema, runtime environment versions, script path & hash, and upstream pins
    _check_exact_dict(
        prov,
        {
            "script_path": ("eq", str(SCRIPT_PATH.relative_to(REPO_ROOT))),
            "script_sha256": ("eq", _sha256_file(SCRIPT_PATH)),
            "python": "str",
            "numpy": "str",
            "scipy": "str",
            "sympy": "str",
            "warnoptions": ("eq", ["error"]),
            "upstream_pins": "dict",
        },
        "provenance",
    )
    if not (isinstance(prov.get("python"), str) and bool(_PYVER_RE.fullmatch(prov["python"]))):
        errors.append("invalid_python_version")
    for lib_k in ("numpy", "scipy", "sympy"):
        if not (isinstance(prov.get(lib_k), str) and bool(_LIBVER_RE.fullmatch(prov[lib_k]))):
            errors.append(f"invalid_lib_version:{lib_k}")
    if check_env:
        live_vers = {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sympy": sp.__version__,
        }
        for vk, v_live in live_vers.items():
            if prov.get(vk) != v_live:
                errors.append(f"env_version_mismatch:{vk}")

    live_up = verify_upstream_pins()
    up_rec = prov.get("upstream_pins")
    if not isinstance(up_rec, dict) or not live_up["verified"]:
        errors.append("upstream_pins_unverified")
    else:
        _check_exact_dict(
            up_rec,
            {
                "verified": ("eq", True),
                "probe54_script_sha256": ("eq", live_up["probe54_script_sha256"]),
                "probe54_json_sha256": ("eq", live_up["probe54_json_sha256"]),
                "probe54_payload_sha256": ("eq", live_up["probe54_payload_sha256"]),
                "probe54_run_valid": ("eq", True),
                "stagec2_json_sha256": ("eq", live_up["stagec2_json_sha256"]),
                "stagec2_payload_sha256": ("eq", live_up["stagec2_payload_sha256"]),
                "stagec2_run_valid": ("eq", True),
                "reference_scalars": "dict",
                "errors": ("eq", []),
            },
            "upstream_pins",
        )
        ref_rec = up_rec.get("reference_scalars")
        if isinstance(ref_rec, dict):
            _check_exact_dict(ref_rec, {k: "pos" for k in live_up["reference_scalars"]}, "upstream_reference_scalars")
            for k, v_live in live_up["reference_scalars"].items():
                if not _rel_match(ref_rec.get(k), v_live, rtol=1e-12, atol=0.0):
                    errors.append(f"upstream_ref_scalar_mismatch:{k}")

    if not _check_exact_dict(mods, {"P56A": "dict", "P56B": "dict", "P56C": "dict"}, "modules"):
        return False, False, errors
    p56a, p56b, p56c = mods["P56A"], mods["P56B"], mods["P56C"]

    # P56A complete schema, exact canonical classifications, & exhaustive proof-predicate verification
    _check_exact_dict(
        p56a,
        {"proofs": "dict", "all_passed": "bool", "passed_count": "int", "total_count": ("eq", 6), "runtime_s": "nonneg"},
        "P56A",
    )
    p56a_expected: dict[str, dict[str, Any]] = {
        "T1_asymmetric_5d_einstein_scalar_decoupling_and_all6_eqs": {
            "bg_e00_res": "0",
            "bg_eww_res": "0",
            "chi_diff": "0",
            "ht_decouple_diff": "0",
            "eww_sl_match_diff": "0",
            "eww_factor": "3*M/2",
            "e00_auto_satisfied_res": "0",
            "e11_auto_satisfied_res": "0",
            "e33_minus_e22_res": "0",
            "xi_wall_identity_diff": "0",
            "bianchi_scalar_eom_res": "0",
        },
        "T2_gauge_invariant_overlap_proper_thickness_and_exchange_map": {
            "overlap_gauge_totdiv_res": "0",
            "unitary_gauge_overlap_diff": "0",
            "proper_thickness_gauge_diff": "0",
            "sd_from_gamma_identity_res": "0",
            "gamma_uv_5d": "1/2",
            "gamma_ir_4d": "1",
            "transverse_traceless_active_mass_4d": "2",
            "transverse_traceless_gamma_4d": "1/2",
        },
        "T3_two_sided_asymmetric_ads5_bessels_and_gt_enhancement": {
            "left_hT_res": "0",
            "left_Spart_res": "0",
            "left_Shom_res": "0",
            "left_robin_diffs": ["0", "0", "0"],
            "right_hT_res": "0",
            "right_Spart_res": "0",
            "right_Shom_res": "0",
            "right_robin_diffs": ["0", "0", "0"],
            "harmonic_pole_exact": True,
            "asym_gt_log_coeff_res": "0",
            "eta_asym_symmetric_limit": "1",
            "cPhi_over_cPsi": "2",
        },
        "T4_exact_onshell_dirac_scalar_photon_conservation": {
            "dirac_5d_conservation_res": "0",
            "scalar_z4_5d_conservation_res": "0",
            "scalar_z4_4d_laue_virial_res": "0",
            "photon_5d_conservation_res": "0",
            "photon_pure_hT_coupling_res": "0",
        },
        "T5_extended_sphere_thin_shell_yukawa_screening": {
            "ball_potential_diff": "0",
            "surface_thin_shell_coeff": "3/2",
            "gap_thin_shell_coeff": "3/2",
            "point_source_limit": "1",
            "yukawa_gauss_helmholtz_res": "0",
            "yukawa_gauss_m0_diff": "0",
        },
        "T6_frozen_slab_and_brans_dicke_obstructions": {
            "frozen_thick_wall_obstructed": True,
            "frozen_vacuum_ads5_compat_res": "0",
            "brans_dicke_gamma_diff": "0",
            "brans_dicke_sd_diff": "0",
        },
    }
    proofs = p56a.get("proofs")
    if isinstance(proofs, dict) and _check_exact_dict(proofs, {tn: "dict" for tn in p56a_expected}, "P56A.proofs"):
        for tn, req_map in p56a_expected.items():
            td = proofs[tn]
            td_spec: dict[str, Any] = {"passed": "bool", "classification": ("eq", P56A_CLASSIFICATIONS[tn])}
            for ek, ev in req_map.items():
                td_spec[ek] = "bool" if isinstance(ev, bool) else ("list" if isinstance(ev, list) else "str")
            if not _check_exact_dict(td, td_spec, f"P56A.{tn}"):
                continue
            # Validate nested list predicate schemas unconditionally (even for failed proofs)
            list_schema_ok = True
            for ek, ev in req_map.items():
                if isinstance(ev, list):
                    got_l = td.get(ek)
                    if not (isinstance(got_l, list) and len(got_l) == len(ev) and all(isinstance(x, str) and len(x) > 0 for x in got_l)):
                        errors.append(f"p56a_list_predicate_malformed:{tn}:{ek}")
                        list_schema_ok = False
            if not list_schema_ok:
                continue
            all_preds_ok = all(td.get(ek) == ev and (not isinstance(ev, bool) or td.get(ek) is ev) for ek, ev in req_map.items())
            if td["passed"] is not all_preds_ok:
                errors.append(f"p56a_passed_flag_predicate_mismatch:{tn}")
        cnt = sum(1 for td in proofs.values() if isinstance(td, dict) and td.get("passed") is True)
        if not (_is_exact_int(p56a.get("passed_count")) and p56a["passed_count"] == cnt):
            errors.append("p56a_passed_count_mismatch")
        if not (_is_exact_bool(p56a.get("all_passed")) and p56a["all_passed"] == (cnt == 6)):
            errors.append("p56a_all_passed_mismatch")

    # P56B complete schema & arithmetic cross-link verification
    if not _check_exact_dict(
        p56b,
        {
            "P56B_1_background_sources_and_pde": "dict",
            "P56B_2_qspace_crossover_and_breathing": "dict",
            "P56B_3_realspace_crossover_and_gt": "dict",
            "P56B_4_thickness_cH_and_extended_screening": "dict",
            "P56B_5_paired_kill_controls": "dict",
            "runtime_s": "nonneg",
        },
        "P56B",
    ):
        return False, False, errors

    try:
        b1 = p56b["P56B_1_background_sources_and_pde"]
        b2 = p56b["P56B_2_qspace_crossover_and_breathing"]
        b3 = p56b["P56B_3_realspace_crossover_and_gt"]
        b4 = p56b["P56B_4_thickness_cH_and_extended_screening"]
        b5 = p56b["P56B_5_paired_kill_controls"]
        ref_l = live_up["reference_scalars"]

        # ---- P56B.1 ----
        _check_exact_dict(
            b1,
            {
                "background_cross_check": "dict",
                "sources_meta": "dict",
                "raw_5_einstein_residuals": "dict",
                "omitted_stress_negative_check": "dict",
                "raw_5_einstein_convergence_pk": "dict",
            },
            "P56B_1",
        )
        bg = b1["background_cross_check"]
        _check_exact_dict(
            bg,
            {
                "M50_cubed": "pos",
                "H_grad_red": "pos",
                "H_grad_rel_diff_p54": "nonneg",
                "k_minus": "pos",
                "k_plus": "pos",
                "k_eff": "pos",
                "l_eff": "pos",
                "k_eff_rel_diff_p54": "nonneg",
                "k_eff_rel_diff_c2": "nonneg",
                "I_tot_fe": "pos",
                "I_tot_rel_diff_p54": "nonneg",
                "G4_unfitted": "pos",
                "H_face_proper": "pos",
                "mD0_bvp": "pos",
                "mD0_rel_diff_p54": "nonneg",
                "I_gam_box": "pos",
                "I_gam_rel_diff_p54": "nonneg",
                "ham_rel_max": "nonneg",
            },
            "P56B_1.bg",
        )
        M50_v = _req_pos(bg["M50_cubed"], "M50_cubed", lo=1.0, hi=1e12)
        k_m_v = _req_pos(bg["k_minus"], "k_minus", lo=1e-12, hi=1e6)
        k_p_v = _req_pos(bg["k_plus"], "k_plus", lo=1e-12, hi=1e6)
        k_eff_c = 2.0 * k_m_v * k_p_v / (k_m_v + k_p_v)
        l_eff_c = 1.0 / k_eff_c
        i_tot_v = _req_pos(bg["I_tot_fe"], "I_tot_fe", lo=1e-10, hi=1e15)
        G4_v = _req_pos(bg["G4_unfitted"], "G4_unfitted", lo=1e-30, hi=1e20)
        h_face_v = _req_pos(bg["H_face_proper"], "H_face_proper", lo=1e-6, hi=24.0)
        h_grad_v = _req_pos(bg["H_grad_red"], "H_grad_red", lo=1e-6, hi=24.0)
        spec_m50 = float(p54.CANONICAL_CONTENDER_SPECS["V2B_ZeroEps_AsymLocked"]["M50_cubed"])
        if not (
            _rel_match(M50_v, spec_m50, rtol=1e-3, atol=0.0)
            and k_m_v > k_p_v
            and _rel_match(k_m_v, ref_l["p54_k_minus"], rtol=1e-4, atol=0.0)
            and _rel_match(k_p_v, ref_l["p54_k_plus"], rtol=1e-4, atol=0.0)
            and _rel_match(bg["k_eff"], k_eff_c, rtol=1e-10, atol=0.0)
            and _rel_match(bg["l_eff"], l_eff_c, rtol=1e-10, atol=0.0)
            and _rel_match(G4_v, 1.0 / (8.0 * math.pi * M50_v * i_tot_v), rtol=1e-10, atol=0.0)
            and 0.0 < h_face_v < 24.0
            and 0.0 < h_grad_v < 24.0
        ):
            errors.append("b1_bg_identities_mismatch")
        for f_val, f_diff, r_key in (
            ("H_grad_red", "H_grad_rel_diff_p54", "p54_H_grad_red"),
            ("k_eff", "k_eff_rel_diff_p54", "p54_k_eff"),
            ("k_eff", "k_eff_rel_diff_c2", "c2_k_eff"),
            ("I_tot_fe", "I_tot_rel_diff_p54", "p54_Mpl4_geom_tot"),
            ("mD0_bvp", "mD0_rel_diff_p54", "p54_mD0"),
            ("I_gam_box", "I_gam_rel_diff_p54", "p54_I_gam_tot"),
        ):
            exp_d = abs(_req_pos(bg[f_val], f_val, lo=1e-20, hi=1e20) - ref_l[r_key]) / ref_l[r_key]
            if not _rel_match(bg[f_diff], exp_d, rtol=1e-9, atol=1e-15):
                errors.append(f"b1_bg_diff_mismatch:{f_diff}")

        sm_m = b1["sources_meta"]
        _check_exact_dict(
            sm_m,
            {
                "WarpPeak_ClosureA": "dict",
                "LeftFace_ClosureB": "dict",
                "RightFace_ClosureB": "dict",
                "Scalar_Z4_Ground": "dict",
                "Dirac_Ground_Bilayer": "dict",
                "Kill_TransverseTraceless_Conserved": "dict",
                "DustProbe_w0": "dict",
            },
            "P56B_1.sources_meta",
        )
        _check_exact_dict(sm_m["WarpPeak_ClosureA"], {"w_eq": "real", "centroid_w": "real", "pw_right_leak_rel": "nonneg", "cons_err_fd4": "nonneg"}, "src.WarpPeak")
        _check_exact_dict(sm_m["LeftFace_ClosureB"], {"center_w": "real", "centroid_w": "real", "cons_err_fd4": "nonneg"}, "src.LeftFace")
        _check_exact_dict(sm_m["RightFace_ClosureB"], {"center_w": "real", "centroid_w": "real", "cons_err_fd4": "nonneg"}, "src.RightFace")
        _check_exact_dict(
            sm_m["Scalar_Z4_Ground"],
            {
                "bvp_converged": "bool",
                "omega0": "pos",
                "m_ext": "pos",
                "max_ode_res": "nonneg",
                "virial_int_p": "real",
                "Qw_right_leak_rel": "nonneg",
                "cons_x_err_fd4": "nonneg",
                "centroid_w": "real",
                "cons_err_fd4": "nonneg",
                "c0_cont_alg": "real",
                "c0_cont_uv": "real",
                "c0_cont_total": "real",
                "c2_cont": "real",
                "closure_assumption": ("eq", SCALAR_CLOSURE_ASSUMPTION),
            },
            "src.Scalar_Z4",
        )
        sc_m = sm_m["Scalar_Z4_Ground"]
        if not (
            _rel_match(sc_m["c0_cont_total"], float(sc_m["c0_cont_alg"]) + float(sc_m["c0_cont_uv"]), rtol=1e-12, atol=1e-15)
            and _rel_match(sc_m["m_ext"], SCALAR_M_EXT, rtol=1e-12, atol=0.0)
            and float(sc_m["c2_cont"]) < 0.0
            and 0.0 <= float(sc_m["Qw_right_leak_rel"]) <= 1.0
        ):
            errors.append("b1_scalar_meta_physical_bounds_mismatch")
        if not (
            5.0 <= float(sm_m["WarpPeak_ClosureA"]["w_eq"]) <= 7.5
            and 0.0 <= float(sm_m["WarpPeak_ClosureA"]["pw_right_leak_rel"]) <= 1.0
            and _rel_match(sm_m["LeftFace_ClosureB"]["center_w"], -5.5, rtol=1e-12, atol=0.0)
            and _rel_match(sm_m["RightFace_ClosureB"]["center_w"], +5.5, rtol=1e-12, atol=0.0)
        ):
            errors.append("b1_source_centers_or_leak_bounds_mismatch")
        for sn_c, sm_c in sm_m.items():
            if not (-L_PROD <= float(sm_c["centroid_w"]) <= L_PROD):
                errors.append(f"b1_source_centroid_out_of_box:{sn_c}")
        _check_exact_dict(
            sm_m["Dirac_Ground_Bilayer"],
            {
                "bvp_converged": "bool",
                "mD0": "pos",
                "max_ode_res": "nonneg",
                "centroid_w": "real",
                "cons_err_analytic": "nonneg",
                "cons_err_fd4": "nonneg",
            },
            "src.Dirac",
        )
        if not _rel_match(sm_m["Dirac_Ground_Bilayer"]["mD0"], bg["mD0_bvp"], rtol=1e-12, atol=0.0):
            errors.append("b1_dirac_mD0_crosslink_mismatch")
        _check_exact_dict(
            sm_m["Kill_TransverseTraceless_Conserved"],
            {"centroid_w": "real", "cons_err_fd4": "nonneg", "qualification": ("eq", K4_SRC_QUAL)},
            "src.K4",
        )
        _check_exact_dict(sm_m["DustProbe_w0"], {"centroid_w": "real", "cons_err_fd4": "nonneg"}, "src.Dust0")

        req_pde_srcs = ("WarpPeak_ClosureA", "Scalar_Z4_Ground", "Dirac_Ground_Bilayer", "Kill_TransverseTraceless_Conserved")
        pde_r = b1["raw_5_einstein_residuals"]
        if _check_exact_dict(pde_r, {sn: "dict" for sn in req_pde_srcs}, "P56B_1.pde"):
            pde_row_spec = {
                "n_pts": ("eq", N_PDE),
                "q": "pos",
                "src_scale": "pos",
                "op_scale_e00": "pos",
                "op_scale_e11": "pos",
                "op_scale_e22": "pos",
                "op_scale_eww": "pos",
                "exw_scale": "pos",
                "E00_rel_op": "nonneg",
                "E11_rel_op": "nonneg",
                "E22_rel_op": "nonneg",
                "Eww_rel_op": "nonneg",
                "E00_rel_src": "nonneg",
                "E11_rel_src": "nonneg",
                "E22_rel_src": "nonneg",
                "Eww_rel_src": "nonneg",
                "E00_m_E22_rel_src": "nonneg",
                "E11_m_E22_rel_src": "nonneg",
                "Exw_rel_fd2": "nonneg",
            }
            for snm_r in req_pde_srcs:
                rr_r = pde_r[snm_r]
                if not _check_exact_dict(rr_r, pde_row_spec, f"pde.{snm_r}"):
                    continue
                if not _rel_match(rr_r["q"], k_eff_c, rtol=1e-10, atol=0.0):
                    errors.append(f"b1_pde_q_mismatch:{snm_r}")
                sc_s = float(rr_r["src_scale"])
                for eq_k, op_k in (("E00", "op_scale_e00"), ("E11", "op_scale_e11"), ("E22", "op_scale_e22"), ("Eww", "op_scale_eww")):
                    lhs_abs = float(rr_r[f"{eq_k}_rel_op"]) * float(rr_r[op_k])
                    rhs_abs = float(rr_r[f"{eq_k}_rel_src"]) * sc_s
                    if not _rel_match(lhs_abs, rhs_abs, rtol=1e-10, atol=0.0):
                        errors.append(f"b1_pde_op_src_crosslink_mismatch:{snm_r}:{eq_k}")
                # Reverse-triangle and triangle norm inequalities on E00 - E22 and E11 - E22
                e00_s, e11_s, e22_s = float(rr_r["E00_rel_src"]), float(rr_r["E11_rel_src"]), float(rr_r["E22_rel_src"])
                e02_s, e12_s = float(rr_r["E00_m_E22_rel_src"]), float(rr_r["E11_m_E22_rel_src"])
                if not (
                    abs(e00_s - e22_s) - 1e-12 <= e02_s <= e00_s + e22_s + 1e-12
                    and abs(e11_s - e22_s) - 1e-12 <= e12_s <= e11_s + e22_s + 1e-12
                ):
                    errors.append(f"b1_pde_triangle_ineq_violated:{snm_r}")

        om_chk = b1["omitted_stress_negative_check"]
        if _check_exact_dict(
            om_chk,
            {
                "E22_with_pp_rel_src": "nonneg",
                "E22_omit_pp_rel_src": "nonneg",
                "E22_omit_jump_factor": "nonneg",
                "E11_m_E22_with_pp_rel_src": "nonneg",
                "E11_m_E22_omit_pp_rel_src": "nonneg",
            },
            "P56B_1.omit_pp",
        ):
            om_with = float(om_chk["E22_with_pp_rel_src"])
            om_no = float(om_chk["E22_omit_pp_rel_src"])
            if not _rel_match(om_chk["E22_omit_jump_factor"], om_no / max(om_with, 1e-30), rtol=1e-9, atol=0.0):
                errors.append("b1_omitted_stress_jump_mismatch")
            if isinstance(pde_r, dict) and "Kill_TransverseTraceless_Conserved" in pde_r:
                k4_rec = pde_r["Kill_TransverseTraceless_Conserved"]
                k4_e11_s = float(k4_rec["E11_rel_src"])
                om_alg_no = float(om_chk["E11_m_E22_omit_pp_rel_src"])
                if not (
                    _rel_match(om_with, k4_rec["E22_rel_src"], rtol=1e-12, atol=0.0)
                    and _rel_match(om_chk["E11_m_E22_with_pp_rel_src"], k4_rec["E11_m_E22_rel_src"], rtol=1e-12, atol=0.0)
                    and abs(k4_e11_s - om_no) - 1e-12 <= om_alg_no <= k4_e11_s + om_no + 1e-12
                ):
                    errors.append("b1_omitted_stress_source_mismatch")

        cv_pk = b1["raw_5_einstein_convergence_pk"]
        if _check_exact_dict(
            cv_pk,
            {
                "E00_rel_op_541": "pos",
                "E00_rel_op_721": "pos",
                "E00_rel_op_1441": "pos",
                "ratio_541_to_721": "pos",
                "observed_order_541_721": "real",
                "ratio_721_to_1441": "pos",
                "observed_order_721_1441": "real",
            },
            "P56B_1.conv",
        ):
            e541, e721, e1441 = float(cv_pk["E00_rel_op_541"]), float(cv_pk["E00_rel_op_721"]), float(cv_pk["E00_rel_op_1441"])
            r541 = e541 / e721
            p541 = math.log(r541) / math.log(720.0 / 540.0)
            r721 = e721 / e1441
            p721 = math.log(r721) / math.log(1440.0 / 720.0)
            if not (
                _rel_match(cv_pk["ratio_541_to_721"], r541, rtol=1e-9, atol=0.0)
                and _rel_match(cv_pk["observed_order_541_721"], p541, rtol=1e-9, atol=1e-12)
                and _rel_match(cv_pk["ratio_721_to_1441"], r721, rtol=1e-9, atol=0.0)
                and _rel_match(cv_pk["observed_order_721_1441"], p721, rtol=1e-9, atol=1e-12)
                and _rel_match(e1441, pde_r["WarpPeak_ClosureA"]["E00_rel_op"], rtol=1e-12, atol=0.0)
            ):
                errors.append("b1_pde_convergence_mismatch")

        # ---- P56B.2 ----
        _check_exact_dict(
            b2,
            {
                "uv_coincident_qualification": ("eq", UV_COINCIDENT_QUAL),
                "q_scan": "list",
                "gauge_invariance_test": "dict",
                "refinement": "dict",
                "breathing_resonance": "dict",
            },
            "P56B_2",
        )
        q_rows = b2["q_scan"]
        q_row_spec = {
            "q_over_keff": "pos",
            "q": "pos",
            "a_pk": "real",
            "a_LL": "real",
            "a_RR": "real",
            "a_LR": "real",
            "a_RL": "real",
            "a_sc": "real",
            "a_d0": "real",
            "a_d0_sc": "real",
            "a_sc_d0": "real",
            "p_pk_gam": "real",
            "p_pk_coinc": "real",
            "p_L_coinc": "real",
            "p_sc_gam": "real",
            "p_d0_gam": "real",
            "gamma_pk_coinc": "real",
            "SD_pk_coinc": "real",
            "gamma_pk_photon": "real",
            "SD_pk_photon": "real",
            "gamma_L_coinc": "real",
            "SD_L_coinc": "real",
            "gamma_sc_photon": "real",
            "SD_sc_photon": "real",
            "gamma_d0_photon": "real",
            "SD_d0_photon": "real",
            "reciprocity_LR_rel": "nonneg",
            "reciprocity_D0_Sc0_rel": "nonneg",
            "wep_LL_RR_rel": "nonneg",
        }
        if not isinstance(q_rows, list) or len(q_rows) != len(Q_SCAN_RATIOS):
            errors.append("b2_q_scan_length_mismatch")
        else:
            for i_q, (row, qr_exp) in enumerate(zip(q_rows, Q_SCAN_RATIOS)):
                if not _check_exact_dict(row, q_row_spec, f"q_scan[{i_q}]"):
                    continue
                if not (_rel_match(row["q_over_keff"], qr_exp, rtol=1e-12, atol=0.0) and _rel_match(row["q"], qr_exp * k_eff_c, rtol=1e-10, atol=0.0)):
                    errors.append(f"b2_q_scan_grid_mismatch:{i_q}")
                for a_k, p_k, g_k, sd_k in (
                    ("a_pk", "p_pk_coinc", "gamma_pk_coinc", "SD_pk_coinc"),
                    ("a_pk", "p_pk_gam", "gamma_pk_photon", "SD_pk_photon"),
                    ("a_LL", "p_L_coinc", "gamma_L_coinc", "SD_L_coinc"),
                    ("a_sc", "p_sc_gam", "gamma_sc_photon", "SD_sc_photon"),
                    ("a_d0", "p_d0_gam", "gamma_d0_photon", "SD_d0_photon"),
                ):
                    av, pv = float(row[a_k]), float(row[p_k])
                    if abs(av) <= 1e-30:
                        errors.append(f"b2_q_scan_bad_amp:{a_k}")
                        continue
                    g_calc = pv / av - 1.0
                    sd_calc = 1.0 / (1.0 + g_calc) - 2.0 / 3.0 if abs(1.0 + g_calc) > 1e-30 else float("nan")
                    if not _rel_match(row[g_k], g_calc, rtol=1e-10, atol=1e-12):
                        errors.append(f"b2_q_scan_gamma_mismatch:{g_k}")
                    if not (math.isfinite(sd_calc) and _rel_match(row[sd_k], sd_calc, rtol=1e-10, atol=1e-12)):
                        errors.append(f"b2_q_scan_sd_mismatch:{sd_k}")
                aLR, aRL = float(row["a_LR"]), float(row["a_RL"])
                if not _rel_match(row["reciprocity_LR_rel"], abs(aLR - aRL) / max(abs(aLR), 1e-30), rtol=1e-10, atol=1e-15):
                    errors.append("b2_recip_LR_mismatch")
                aDS, aSD = float(row["a_d0_sc"]), float(row["a_sc_d0"])
                if not _rel_match(row["reciprocity_D0_Sc0_rel"], abs(aDS - aSD) / max(abs(aDS), 1e-30), rtol=1e-10, atol=1e-15):
                    errors.append("b2_recip_D0_Sc0_mismatch")
                aLL, aRR = float(row["a_LL"]), float(row["a_RR"])
                if not _rel_match(row["wep_LL_RR_rel"], abs(aLL - aRR) / max(abs(aLL), 1e-30), rtol=1e-10, atol=1e-15):
                    errors.append("b2_wep_LL_RR_mismatch")

        gt = b2["gauge_invariance_test"]
        if _check_exact_dict(
            gt,
            {
                "q": "pos",
                "overlap_orig": "real",
                "overlap_shifted": "real",
                "overlap_rel_change": "nonneg",
                "scalar_overlap_orig": "real",
                "scalar_overlap_shifted": "real",
                "scalar_overlap_rel_change": "nonneg",
                "single_point_Phi0_orig": "real",
                "single_point_Phi0_shifted": "real",
                "single_point_Phi0_rel_change": "nonneg",
                "proper_dlnH_orig": "real",
                "proper_dlnH_shifted": "real",
                "proper_dlnH_rel_change": "nonneg",
            },
            "P56B_2.gauge",
        ):
            if not _rel_match(gt["q"], k_eff_c, rtol=1e-10, atol=0.0):
                errors.append("b2_gauge_q_mismatch")
            for orig_k, sh_k, rel_k in (
                ("overlap_orig", "overlap_shifted", "overlap_rel_change"),
                ("scalar_overlap_orig", "scalar_overlap_shifted", "scalar_overlap_rel_change"),
                ("single_point_Phi0_orig", "single_point_Phi0_shifted", "single_point_Phi0_rel_change"),
                ("proper_dlnH_orig", "proper_dlnH_shifted", "proper_dlnH_rel_change"),
            ):
                o_v, s_v = float(gt[orig_k]), float(gt[sh_k])
                if not _rel_match(gt[rel_k], abs(s_v - o_v) / max(abs(o_v), 1e-30), rtol=1e-10, atol=1e-15):
                    errors.append(f"b2_gauge_mismatch:{rel_k}")

        rf = b2["refinement"]
        if _check_exact_dict(
            rf,
            {
                "coarse_361_L18": "dict",
                "prod_541_L18": "dict",
                "fine_721_L18": "dict",
                "box2_661_L22": "dict",
                "gamma_grid_diff_361_541": "nonneg",
                "gamma_grid_diff_541_721": "nonneg",
                "gamma_grid_ratio_361_541_721": "nonneg",
                "gamma_box_diff_L18_L22": "nonneg",
                "proper_dlnH_grid_diff_361_541": "nonneg",
                "proper_dlnH_grid_rel_diff_541_721": "nonneg",
                "proper_dlnH_grid_ratio_361_541_721": "nonneg",
            },
            "P56B_2.refinement",
        ):
            for gk, exp_n, exp_l in (
                ("coarse_361_L18", N_COARSE, L_PROD),
                ("prod_541_L18", N_PROD, L_PROD),
                ("fine_721_L18", N_FINE, L_PROD),
                ("box2_661_L22", N_BOX2, L_BOX2),
            ):
                _check_exact_dict(
                    rf[gk],
                    {
                        "n_pts": ("eq", exp_n),
                        "l_half": "pos",
                        "gamma_pk_q_keff": "real",
                        "a_pk_q_keff": "real",
                        "a_sc_q_keff": "real",
                        "a_d0_q_keff": "real",
                        "proper_dlnH_pk_q_keff": "real",
                    },
                    f"refinement.{gk}",
                )
                if not _rel_match(rf[gk]["l_half"], exp_l, rtol=1e-12, atol=0.0):
                    errors.append(f"b2_ref_lhalf_mismatch:{gk}")
            g_crs, g_prod, g_fine, g_box2 = (
                float(rf["coarse_361_L18"]["gamma_pk_q_keff"]),
                float(rf["prod_541_L18"]["gamma_pk_q_keff"]),
                float(rf["fine_721_L18"]["gamma_pk_q_keff"]),
                float(rf["box2_661_L22"]["gamma_pk_q_keff"]),
            )
            dh_crs, dh_prod, dh_fine = (
                float(rf["coarse_361_L18"]["proper_dlnH_pk_q_keff"]),
                float(rf["prod_541_L18"]["proper_dlnH_pk_q_keff"]),
                float(rf["fine_721_L18"]["proper_dlnH_pk_q_keff"]),
            )
            dg35, dg57 = abs(g_crs - g_prod), abs(g_prod - g_fine)
            ddh35, ddh57 = abs(dh_crs - dh_prod), abs(dh_prod - dh_fine)
            # Cross-link prod_541_L18 refinement values directly to q_scan[q/keff=1.0] & gauge_invariance_test
            if isinstance(q_rows, list) and len(q_rows) == len(Q_SCAN_RATIOS):
                q1_idx = Q_SCAN_RATIOS.index(1.0)
                q1_r = q_rows[q1_idx]
                p541_r = rf["prod_541_L18"]
                if not (
                    _rel_match(p541_r["gamma_pk_q_keff"], q1_r["gamma_pk_photon"], rtol=1e-12, atol=0.0)
                    and _rel_match(p541_r["a_pk_q_keff"], q1_r["a_pk"], rtol=1e-12, atol=0.0)
                    and _rel_match(p541_r["a_sc_q_keff"], q1_r["a_sc"], rtol=1e-12, atol=0.0)
                    and _rel_match(p541_r["a_d0_q_keff"], q1_r["a_d0"], rtol=1e-12, atol=0.0)
                    and _rel_match(p541_r["proper_dlnH_pk_q_keff"], gt["proper_dlnH_orig"], rtol=1e-12, atol=0.0)
                ):
                    errors.append("b2_refinement_prod_crosslink_mismatch")
            if not (
                _rel_match(rf["gamma_grid_diff_361_541"], dg35, rtol=1e-9, atol=1e-15)
                and _rel_match(rf["gamma_grid_diff_541_721"], dg57, rtol=1e-9, atol=1e-15)
                and _rel_match(rf["gamma_grid_ratio_361_541_721"], dg35 / max(dg57, 1e-30), rtol=1e-9, atol=0.0)
                and _rel_match(rf["gamma_box_diff_L18_L22"], abs(g_prod - g_box2), rtol=1e-9, atol=1e-15)
                and _rel_match(rf["proper_dlnH_grid_diff_361_541"], ddh35, rtol=1e-9, atol=1e-15)
                and _rel_match(rf["proper_dlnH_grid_rel_diff_541_721"], ddh57 / max(abs(dh_fine), 1e-30), rtol=1e-9, atol=1e-15)
                and _rel_match(rf["proper_dlnH_grid_ratio_361_541_721"], ddh35 / max(ddh57, 1e-30), rtol=1e-9, atol=0.0)
            ):
                errors.append("b2_refinement_diff_mismatch")

        br = b2["breathing_resonance"]
        _check_exact_dict(
            br,
            {
                "samples": "dict",
                "Dirac_Ground_Bilayer": "dict",
                "Scalar_Z4_Ground": "dict",
                "Cross_D0_Sc0": "dict",
                "shared_mass_fit": "dict",
                "window_sensitivity_D0": "dict",
                "rank1_factorization_diff_q1_q3": "real",
                "rank1_factorization_diff_q2_q4": "real",
                "rank1_fitted_residue_free_mass": "real",
                "m_b_sq_vs_c2_W02_rel_diff": "nonneg",
                "m_b_sq_vs_p54_sl_ext_rel_diff": "nonneg",
                "lambda_breath_red": "pos",
                "l_eff_over_lambda_breath": "pos",
                "spectral_qualification": ("eq", BREATHING_SPECTRAL_QUAL),
            },
            "P56B_2.breathing",
        )
        sp_b = br["samples"]
        _check_exact_dict(sp_b, {"q1": "dict", "q2": "dict", "q3": "dict", "q4": "dict"}, "breathing.samples")
        for ql, q_exp in zip(("q1", "q2", "q3", "q4"), BREATH_WIN_A_QS):
            _check_exact_dict(sp_b[ql], {"q": "pos", "y_D0": "real", "y_Sc0": "real", "y_cross": "real"}, f"breathing.samples.{ql}")
            if not _rel_match(sp_b[ql]["q"], q_exp, rtol=1e-12, atol=0.0):
                errors.append(f"b2_breathing_q_mismatch:{ql}")
        q1v, q2v, q3v, q4v = BREATH_WIN_A_QS
        fit_spec = {
            "m_b_sq": "pos",
            "m_b": "pos",
            "alpha_sq": "pos",
            "alpha_abs": "pos",
            "c0_const": "real",
            "q4_pred": "real",
            "q4_obs": "real",
            "q4_abs_err": "nonneg",
            "q4_diff_rel_err": "nonneg",
        }
        for nm_b, y_k in (("Dirac_Ground_Bilayer", "y_D0"), ("Scalar_Z4_Ground", "y_Sc0"), ("Cross_D0_Sc0", "y_cross")):
            rec_b = br[nm_b]
            if not _check_exact_dict(rec_b, fit_spec, f"breathing.{nm_b}"):
                continue
            y1, y2, y3, y4 = (float(sp_b[k][y_k]) for k in ("q1", "q2", "q3", "q4"))
            if min(abs(y1 - y2), abs(y2 - y3), abs(y1 - y4)) <= 1e-30:
                errors.append(f"b2_breathing_degenerate_y:{nm_b}")
                continue
            ratio_r = ((y1 - y2) / (y2 - y3)) * ((q3v**2 - q2v**2) / (q2v**2 - q1v**2))
            if abs(ratio_r - 1.0) <= 1e-30:
                errors.append(f"b2_breathing_degenerate_ratio:{nm_b}")
                continue
            mb2_c = (q3v**2 - ratio_r * (q1v**2)) / (ratio_r - 1.0)
            if mb2_c <= 0.0:
                errors.append(f"b2_breathing_nonpos_mb2:{nm_b}")
                continue
            a2_c = (y1 - y2) * (q1v**2 + mb2_c) * (q2v**2 + mb2_c) / (q2v**2 - q1v**2)
            c0_c = y1 - a2_c / (q1v**2 + mb2_c)
            pred4_c = c0_c + a2_c / (q4v**2 + mb2_c)
            abs4_c = abs(pred4_c - y4)
            drel4_c = abs4_c / abs(y1 - y4)
            if not (
                _rel_match(rec_b["m_b_sq"], mb2_c, rtol=1e-9, atol=0.0)
                and _rel_match(rec_b["m_b"], math.sqrt(mb2_c), rtol=1e-9, atol=0.0)
                and _rel_match(rec_b["alpha_sq"], a2_c, rtol=1e-9, atol=0.0)
                and _rel_match(rec_b["alpha_abs"], math.sqrt(max(a2_c, 0.0)), rtol=1e-9, atol=0.0)
                and _rel_match(rec_b["c0_const"], c0_c, rtol=1e-9, atol=1e-12)
                and _rel_match(rec_b["q4_pred"], pred4_c, rtol=1e-9, atol=0.0)
                and _rel_match(rec_b["q4_obs"], y4, rtol=1e-12, atol=0.0)
                and _rel_match(rec_b["q4_abs_err"], abs4_c, rtol=1e-9, atol=1e-12)
                and _rel_match(rec_b["q4_diff_rel_err"], drel4_c, rtol=1e-9, atol=1e-15)
            ):
                errors.append(f"b2_breathing_fit_mismatch:{nm_b}")

        mb2_d0_v = _req_pos(br["Dirac_Ground_Bilayer"]["m_b_sq"], "mb2_d0", lo=1e-20, hi=1e10)
        mb_d0_v = math.sqrt(mb2_d0_v)
        mb2_sc_v = _req_pos(br["Scalar_Z4_Ground"]["m_b_sq"], "mb2_sc", lo=1e-20, hi=1e10)
        mb_sc_v = math.sqrt(mb2_sc_v)
        alp2_d0_v = _req_pos(br["Dirac_Ground_Bilayer"]["alpha_sq"], "alp2_d0", lo=1e-20, hi=1e20)
        alp2_sc_v = _req_pos(br["Scalar_Z4_Ground"]["alpha_sq"], "alp2_sc", lo=1e-20, hi=1e20)
        alp2_cr_v = _req_pos(br["Cross_D0_Sc0"]["alpha_sq"], "alp2_cr", lo=1e-20, hi=1e20)

        dy13_d0_c = float(sp_b["q1"]["y_D0"]) - float(sp_b["q3"]["y_D0"])
        dy13_sc_c = float(sp_b["q1"]["y_Sc0"]) - float(sp_b["q3"]["y_Sc0"])
        dy13_cr_c = float(sp_b["q1"]["y_cross"]) - float(sp_b["q3"]["y_cross"])
        dy24_d0_c = float(sp_b["q2"]["y_D0"]) - float(sp_b["q4"]["y_D0"])
        dy24_sc_c = float(sp_b["q2"]["y_Sc0"]) - float(sp_b["q4"]["y_Sc0"])
        dy24_cr_c = float(sp_b["q2"]["y_cross"]) - float(sp_b["q4"]["y_cross"])
        r1_13_c = (dy13_cr_c**2) / (dy13_d0_c * dy13_sc_c)
        r1_24_c = (dy24_cr_c**2) / (dy24_d0_c * dy24_sc_c)
        r1_free_c = (alp2_cr_v**2) / (alp2_d0_v * alp2_sc_v)

        inv_df_c = 1.0 / (q1v**2 + mb2_d0_v) - 1.0 / (q3v**2 + mb2_d0_v)
        a2_d0_sh_c = dy13_d0_c / inv_df_c
        a2_sc_sh_c = dy13_sc_c / inv_df_c
        a2_cr_sh_c = dy13_cr_c / inv_df_c
        c0_sc_sh_c = float(sp_b["q1"]["y_Sc0"]) - a2_sc_sh_c / (q1v**2 + mb2_d0_v)
        c0_cr_sh_c = float(sp_b["q1"]["y_cross"]) - a2_cr_sh_c / (q1v**2 + mb2_d0_v)
        sc_q2_e_c = abs((c0_sc_sh_c + a2_sc_sh_c / (q2v**2 + mb2_d0_v)) - float(sp_b["q2"]["y_Sc0"])) / abs(dy13_sc_c)
        sc_q4_e_c = abs((c0_sc_sh_c + a2_sc_sh_c / (q4v**2 + mb2_d0_v)) - float(sp_b["q4"]["y_Sc0"])) / abs(float(sp_b["q1"]["y_Sc0"]) - float(sp_b["q4"]["y_Sc0"]))
        cr_q2_e_c = abs((c0_cr_sh_c + a2_cr_sh_c / (q2v**2 + mb2_d0_v)) - float(sp_b["q2"]["y_cross"])) / abs(dy13_cr_c)
        cr_q4_e_c = abs((c0_cr_sh_c + a2_cr_sh_c / (q4v**2 + mb2_d0_v)) - float(sp_b["q4"]["y_cross"])) / abs(float(sp_b["q1"]["y_cross"]) - float(sp_b["q4"]["y_cross"]))
        sh_m = br["shared_mass_fit"]
        if _check_exact_dict(
            sh_m,
            {
                "m_b_sq_shared": "pos",
                "alpha_sq_D0_shared": "pos",
                "alpha_sq_Sc0_shared": "pos",
                "alpha_sq_Cross_shared": "pos",
                "sc0_q2_diff_rel_err": "nonneg",
                "sc0_q4_diff_rel_err": "nonneg",
                "cross_q2_diff_rel_err": "nonneg",
                "cross_q4_diff_rel_err": "nonneg",
            },
            "breathing.shared_mass_fit",
        ):
            if not (
                _rel_match(sh_m["m_b_sq_shared"], mb2_d0_v, rtol=1e-12, atol=0.0)
                and _rel_match(sh_m["alpha_sq_D0_shared"], a2_d0_sh_c, rtol=1e-9, atol=0.0)
                and _rel_match(sh_m["alpha_sq_Sc0_shared"], a2_sc_sh_c, rtol=1e-9, atol=0.0)
                and _rel_match(sh_m["alpha_sq_Cross_shared"], a2_cr_sh_c, rtol=1e-9, atol=0.0)
                and _rel_match(sh_m["sc0_q2_diff_rel_err"], sc_q2_e_c, rtol=1e-9, atol=1e-15)
                and _rel_match(sh_m["sc0_q4_diff_rel_err"], sc_q4_e_c, rtol=1e-9, atol=1e-15)
                and _rel_match(sh_m["cross_q2_diff_rel_err"], cr_q2_e_c, rtol=1e-9, atol=1e-15)
                and _rel_match(sh_m["cross_q4_diff_rel_err"], cr_q4_e_c, rtol=1e-9, atol=1e-15)
            ):
                errors.append("b2_shared_mass_fit_mismatch")

        ws = br["window_sensitivity_D0"]
        if _check_exact_dict(
            ws,
            {"window_B_qs": "list", "window_B_y_D0": "list", "window_B_m_b_sq": "pos", "m_b_sq_rel_shift_A_vs_B": "nonneg"},
            "breathing.window_B",
        ):
            wqs, wys = ws["window_B_qs"], ws["window_B_y_D0"]
            if len(wqs) != 3 or len(wys) != 3 or not all(_is_real(v) for v in wqs + wys):
                errors.append("b2_window_B_list_invalid")
            elif not all(_rel_match(q_got, q_exp, rtol=1e-12, atol=0.0) for q_got, q_exp in zip(wqs, BREATH_WIN_B_QS)):
                errors.append("b2_window_B_qs_mismatch")
            else:
                qb1, qb2, qb3 = (float(x) for x in wqs)
                yb1, yb2, yb3 = (float(x) for x in wys)
                if min(abs(yb1 - yb2), abs(yb2 - yb3)) <= 1e-30:
                    errors.append("b2_window_B_degenerate_y")
                elif not (yb1 > yb2 > yb3 > 0.0):
                    errors.append("b2_window_B_sign_or_monotonicity_invalid")
                else:
                    rat_b = ((yb1 - yb2) / (yb2 - yb3)) * ((qb3**2 - qb2**2) / (qb2**2 - qb1**2))
                    if abs(rat_b - 1.0) <= 1e-30:
                        errors.append("b2_window_B_degenerate_ratio")
                    else:
                        mb2_b_c = (qb3**2 - rat_b * (qb1**2)) / (rat_b - 1.0)
                        alp2_b_c = (yb1 - yb2) * (qb1**2 + mb2_b_c) * (qb2**2 + mb2_b_c) / (qb2**2 - qb1**2)
                        if mb2_b_c <= 0.0 or alp2_b_c <= 0.0 or not (
                            _rel_match(alp2_b_c, alp2_d0_v, rtol=1e-2, atol=0.0)
                            and _rel_match(ws["window_B_m_b_sq"], mb2_b_c, rtol=1e-9, atol=0.0)
                            and _rel_match(ws["m_b_sq_rel_shift_A_vs_B"], abs(mb2_b_c - mb2_d0_v) / mb2_d0_v, rtol=1e-9, atol=1e-15)
                        ):
                            errors.append("b2_window_sensitivity_mismatch")

        if not (
            _rel_match(br["rank1_factorization_diff_q1_q3"], r1_13_c, rtol=1e-9, atol=0.0)
            and _rel_match(br["rank1_factorization_diff_q2_q4"], r1_24_c, rtol=1e-9, atol=0.0)
            and _rel_match(br["rank1_fitted_residue_free_mass"], r1_free_c, rtol=1e-9, atol=0.0)
            and _rel_match(br["m_b_sq_vs_c2_W02_rel_diff"], abs(mb2_d0_v - ref_l["c2_sl_ext_m0_sq"]) / ref_l["c2_sl_ext_m0_sq"], rtol=1e-9, atol=1e-15)
            and _rel_match(br["m_b_sq_vs_p54_sl_ext_rel_diff"], abs(mb2_d0_v - ref_l["p54_sl_ext_m0_sq"]) / ref_l["p54_sl_ext_m0_sq"], rtol=1e-9, atol=1e-15)
            and _rel_match(br["lambda_breath_red"], 1.0 / mb_d0_v, rtol=1e-9, atol=0.0)
            and _rel_match(br["l_eff_over_lambda_breath"], l_eff_c * mb_d0_v, rtol=1e-9, atol=0.0)
        ):
            errors.append("b2_breathing_summary_mismatch")

        # ---- P56B.3 ----
        _check_exact_dict(
            b3,
            {
                "eta_asym": "pos",
                "c_phi_asym_thin": "pos",
                "c_psi_asym_thin": "pos",
                "c_phi_asym_thick_pred": "pos",
                "c_psi_asym_thick_pred": "pos",
                "dual_inversion_qualification": ("eq", DUAL_INVERSION_QUAL),
                "filon_rs_over_leff": "pos",
                "expected_gauss_yukawa_shift_sc": "nonneg",
                "expected_gauss_yukawa_shift_d0": "nonneg",
                "max_contour_angle_gamma_diff_all": "nonneg",
                "max_contour_angle_phi_rel_all": "nonneg",
                "max_filon_gamma_diff_all_0p1_to_100": "nonneg",
                "max_filon_phi_rel_all_0p1_to_100": "nonneg",
                "max_matched_quad_gamma_diff_all": "nonneg",
                "max_matched_quad_phi_rel_all": "nonneg",
                "radii": "list",
            },
            "P56B_3",
        )
        eta_c = 0.5 * (k_eff_c**3) * (k_m_v ** (-3) + k_p_v ** (-3))
        cp_th_c = (2.0 / 3.0) * eta_c * (l_eff_c / i_tot_v)
        cs_th_c = (1.0 / 3.0) * eta_c * (l_eff_c / i_tot_v)
        rs_fil_c = FILON_RS_OVER_LEFF * l_eff_c
        if not (
            _rel_match(b3["eta_asym"], eta_c, rtol=1e-9, atol=0.0)
            and _rel_match(b3["c_phi_asym_thin"], (2.0 / 3.0) * eta_c, rtol=1e-9, atol=0.0)
            and _rel_match(b3["c_psi_asym_thin"], (1.0 / 3.0) * eta_c, rtol=1e-9, atol=0.0)
            and _rel_match(b3["c_phi_asym_thick_pred"], cp_th_c, rtol=1e-9, atol=0.0)
            and _rel_match(b3["c_psi_asym_thick_pred"], cs_th_c, rtol=1e-9, atol=0.0)
            and _rel_match(b3["filon_rs_over_leff"], FILON_RS_OVER_LEFF, rtol=1e-12, atol=0.0)
            and _rel_match(b3["expected_gauss_yukawa_shift_sc"], math.expm1(0.25 * ((mb_sc_v * rs_fil_c) ** 2)), rtol=1e-9, atol=1e-15)
            and _rel_match(b3["expected_gauss_yukawa_shift_d0"], math.expm1(0.25 * ((mb_d0_v * rs_fil_c) ** 2)), rtol=1e-9, atol=1e-15)
        ):
            errors.append("b3_asym_gt_theory_mismatch")

        r_rows = b3["radii"]
        r_row_spec = {
            "r_over_leff": "pos",
            "r_red": "pos",
            "mb_r": "pos",
            "thin_rs2_gamma": "real",
            "phi_pk": "real",
            "psi_pk": "real",
            "ht_pk": "real",
            "gamma_pk": "real",
            "SD_pk": "real",
            "phi_pk_pi6": "real",
            "gamma_pk_pi6": "real",
            "phi_pk_pi6_gauss": "real",
            "gamma_pk_pi6_gauss": "real",
            "phi_pk_filon": "real",
            "gamma_pk_filon": "real",
            "gamma_L": "real",
            "wep_L_R_rel": "nonneg",
            "phi_sc": "real",
            "ht_sc": "real",
            "gamma_sc": "real",
            "phi_sc_pi6": "real",
            "gamma_sc_pi6": "real",
            "phi_sc_pi6_gauss": "real",
            "gamma_sc_pi6_gauss": "real",
            "phi_sc_filon": "real",
            "gamma_sc_filon": "real",
            "yuk_sc_over_pk": "real",
            "rem_sc_over_pk": "real",
            "wep_sc_pk_rel": "nonneg",
            "phi_d0": "real",
            "ht_d0": "real",
            "gamma_d0": "real",
            "phi_d0_pi6": "real",
            "gamma_d0_pi6": "real",
            "phi_d0_pi6_gauss": "real",
            "gamma_d0_pi6_gauss": "real",
            "phi_d0_filon": "real",
            "gamma_d0_filon": "real",
            "yuk_d0_over_pk": "real",
            "rem_d0_over_pk": "real",
            "wep_d0_pk_rel": "nonneg",
            "d_cPhi_d0_rem": "real",
            "angle_gamma_diff_max3": "nonneg",
            "angle_phi_rel_max3": "nonneg",
            "filon_gamma_diff_max3": "nonneg",
            "filon_phi_rel_max3": "nonneg",
            "matched_quad_gamma_diff_max3": "nonneg",
            "matched_quad_phi_rel_max3": "nonneg",
            "c_phi_meas": "real",
            "c_psi_meas": "real",
            "c_phi_over_c_psi": "real",
        }
        if not isinstance(r_rows, list) or len(r_rows) != len(R_SCAN_RATIOS):
            errors.append("b3_radii_length_mismatch")
        else:
            thin_rs2_exp = p54._asym_rs2_kk_terms_cached(k_m_v, k_p_v, tuple(rr * l_eff_c for rr in R_SCAN_RATIOS))
            p54_thin_pins = {0.01: ref_l["p54_rs2_gamma_0p01"], 1.0: ref_l["p54_rs2_gamma_1p0"], 1000.0: ref_l["p54_rs2_gamma_1000"]}
            max_ang_g_c, max_ang_p_c = 0.0, 0.0
            max_fil_g_c, max_fil_p_c = 0.0, 0.0
            max_mq_g_c, max_mq_p_c = 0.0, 0.0
            for i_r, (row, rr_e, tr_e) in enumerate(zip(r_rows, R_SCAN_RATIOS, thin_rs2_exp)):
                if not _check_exact_dict(row, r_row_spec, f"radii[{i_r}]"):
                    continue
                r_v = float(row["r_red"])
                if not (
                    _rel_match(row["r_over_leff"], rr_e, rtol=1e-12, atol=0.0)
                    and _rel_match(r_v, rr_e * l_eff_c, rtol=1e-10, atol=0.0)
                    and _rel_match(row["mb_r"], mb_d0_v * r_v, rtol=1e-10, atol=0.0)
                    and _rel_match(row["thin_rs2_gamma"], float(tr_e[2]), rtol=1e-10, atol=0.0)
                ):
                    errors.append(f"b3_r_grid_or_thin_rs2_mismatch:{i_r}")
                if rr_e in p54_thin_pins and not _rel_match(row["thin_rs2_gamma"], p54_thin_pins[rr_e], rtol=1e-4, atol=0.0):
                    errors.append(f"b3_p54_thin_rs2_pin_mismatch:{i_r}")
                ph_p, ps_p, ht_p = float(row["phi_pk"]), float(row["psi_pk"]), float(row["ht_pk"])
                if abs(ph_p) <= 1e-30:
                    errors.append(f"b3_zero_phi_pk:{i_r}")
                    continue
                # Pure relative tolerance (atol=0.0) on physical potential amplitudes
                if not _rel_match(ps_p, 2.0 * ht_p - ph_p, rtol=1e-10, atol=0.0):
                    errors.append(f"b3_psi_pk_identity_mismatch:{i_r}")
                g_c = ps_p / ph_p
                sd_c = 1.0 / (1.0 + g_c) - 2.0 / 3.0
                if not (_rel_match(row["gamma_pk"], g_c, rtol=1e-10, atol=1e-12) and _rel_match(row["SD_pk"], sd_c, rtol=1e-10, atol=1e-12)):
                    errors.append(f"b3_gamma_sd_pk_mismatch:{i_r}")
                ph_sc, ht_sc = float(row["phi_sc"]), float(row["ht_sc"])
                ph_d0, ht_d0 = float(row["phi_d0"]), float(row["ht_d0"])
                g_sc_c = 2.0 * ht_sc / ph_sc - 1.0
                g_d0_c = 2.0 * ht_d0 / ph_d0 - 1.0
                if not (_rel_match(row["gamma_sc"], g_sc_c, rtol=1e-10, atol=1e-12) and _rel_match(row["gamma_d0"], g_d0_c, rtol=1e-10, atol=1e-12)):
                    errors.append(f"b3_gamma_sc_d0_mismatch:{i_r}")
                yuk_sc_c = -G4_v * alp2_sc_v * (math.exp(-mb_sc_v * r_v) if mb_sc_v * r_v < 700.0 else 0.0) / r_v
                yuk_d0_c = -G4_v * alp2_d0_v * (math.exp(-mb_d0_v * r_v) if mb_d0_v * r_v < 700.0 else 0.0) / r_v
                if not (
                    _rel_match(row["yuk_sc_over_pk"], yuk_sc_c / ph_p, rtol=1e-9, atol=1e-300)
                    and _rel_match(row["yuk_d0_over_pk"], yuk_d0_c / ph_p, rtol=1e-9, atol=1e-300)
                    and _rel_match(ph_sc / ph_p - 1.0, float(row["yuk_sc_over_pk"]) + float(row["rem_sc_over_pk"]), rtol=1e-9, atol=1e-13)
                    and _rel_match(ph_d0 / ph_p - 1.0, float(row["yuk_d0_over_pk"]) + float(row["rem_d0_over_pk"]), rtol=1e-9, atol=1e-13)
                    and _rel_match(row["wep_sc_pk_rel"], abs(ph_sc - ph_p) / abs(ph_p), rtol=1e-9, atol=1e-15)
                    and _rel_match(row["wep_d0_pk_rel"], abs(ph_d0 - ph_p) / abs(ph_p), rtol=1e-9, atol=1e-15)
                    and _rel_match(row["d_cPhi_d0_rem"], float(row["rem_d0_over_pk"]) * (rr_e**2), rtol=1e-9, atol=1e-15)
                ):
                    errors.append(f"b3_wep_or_decomp_recompute_mismatch:{i_r}")
                cp_c = (-r_v * ph_p / G4_v - 1.0) * (rr_e**2)
                cs_c = (-r_v * ps_p / G4_v - 1.0) * (rr_e**2)
                if not (
                    _rel_match(row["c_phi_meas"], cp_c, rtol=1e-9, atol=1e-12)
                    and _rel_match(row["c_psi_meas"], cs_c, rtol=1e-9, atol=1e-12)
                    and _rel_match(row["c_phi_over_c_psi"], cp_c / cs_c, rtol=1e-9, atol=1e-12)
                ):
                    errors.append(f"b3_cphi_cpsi_mismatch:{i_r}")
                ag_m = max(abs(g_c - float(row["gamma_pk_pi6"])), abs(g_sc_c - float(row["gamma_sc_pi6"])), abs(g_d0_c - float(row["gamma_d0_pi6"])))
                ap_m = max(
                    abs(ph_p - float(row["phi_pk_pi6"])) / abs(ph_p),
                    abs(ph_sc - float(row["phi_sc_pi6"])) / abs(ph_sc),
                    abs(ph_d0 - float(row["phi_d0_pi6"])) / abs(ph_d0),
                )
                fg_m = max(abs(g_c - float(row["gamma_pk_filon"])), abs(g_sc_c - float(row["gamma_sc_filon"])), abs(g_d0_c - float(row["gamma_d0_filon"])))
                fp_m = max(
                    abs(ph_p - float(row["phi_pk_filon"])) / abs(ph_p),
                    abs(ph_sc - float(row["phi_sc_filon"])) / abs(ph_sc),
                    abs(ph_d0 - float(row["phi_d0_filon"])) / abs(ph_d0),
                )
                p6g_pk, p6g_sc, p6g_d0 = float(row["phi_pk_pi6_gauss"]), float(row["phi_sc_pi6_gauss"]), float(row["phi_d0_pi6_gauss"])
                mq_g = max(
                    abs(float(row["gamma_pk_pi6_gauss"]) - float(row["gamma_pk_filon"])),
                    abs(float(row["gamma_sc_pi6_gauss"]) - float(row["gamma_sc_filon"])),
                    abs(float(row["gamma_d0_pi6_gauss"]) - float(row["gamma_d0_filon"])),
                )
                mq_p = max(
                    abs(p6g_pk - float(row["phi_pk_filon"])) / max(abs(p6g_pk), 1e-30),
                    abs(p6g_sc - float(row["phi_sc_filon"])) / max(abs(p6g_sc), 1e-30),
                    abs(p6g_d0 - float(row["phi_d0_filon"])) / max(abs(p6g_d0), 1e-30),
                )
                if not (
                    _rel_match(row["angle_gamma_diff_max3"], ag_m, rtol=1e-9, atol=1e-15)
                    and _rel_match(row["angle_phi_rel_max3"], ap_m, rtol=1e-9, atol=1e-15)
                    and _rel_match(row["filon_gamma_diff_max3"], fg_m, rtol=1e-9, atol=1e-15)
                    and _rel_match(row["filon_phi_rel_max3"], fp_m, rtol=1e-9, atol=1e-15)
                    and _rel_match(row["matched_quad_gamma_diff_max3"], mq_g, rtol=1e-9, atol=1e-15)
                    and _rel_match(row["matched_quad_phi_rel_max3"], mq_p, rtol=1e-9, atol=1e-15)
                ):
                    errors.append(f"b3_dual_method_row_mismatch:{i_r}")
                max_ang_g_c = max(max_ang_g_c, ag_m)
                max_ang_p_c = max(max_ang_p_c, ap_m)
                max_mq_g_c = max(max_mq_g_c, mq_g)
                max_mq_p_c = max(max_mq_p_c, mq_p)
                if 0.1 <= rr_e <= 100.0:
                    max_fil_g_c = max(max_fil_g_c, fg_m)
                    max_fil_p_c = max(max_fil_p_c, fp_m)
            if not (
                _rel_match(b3["max_contour_angle_gamma_diff_all"], max_ang_g_c, rtol=1e-9, atol=1e-15)
                and _rel_match(b3["max_contour_angle_phi_rel_all"], max_ang_p_c, rtol=1e-9, atol=1e-15)
                and _rel_match(b3["max_filon_gamma_diff_all_0p1_to_100"], max_fil_g_c, rtol=1e-9, atol=1e-15)
                and _rel_match(b3["max_filon_phi_rel_all_0p1_to_100"], max_fil_p_c, rtol=1e-9, atol=1e-15)
                and _rel_match(b3["max_matched_quad_gamma_diff_all"], max_mq_g_c, rtol=1e-9, atol=1e-15)
                and _rel_match(b3["max_matched_quad_phi_rel_all"], max_mq_p_c, rtol=1e-9, atol=1e-15)
            ):
                errors.append("b3_dual_method_max_mismatch")

        # ---- P56B.4 ----
        _check_exact_dict(
            b4,
            {
                "proper_slab_thickness_cH_q": "list",
                "extended_sphere_screening_D0": "list",
                "d0_uv_and_grid_check": "dict",
                "extended_sphere_screening_Sc0_gap": "dict",
                "illustrative_yukawa_benchmarks": "dict",
            },
            "P56B_4",
        )
        ch_rows = b4["proper_slab_thickness_cH_q"]
        if not isinstance(ch_rows, list) or len(ch_rows) != len(CH_Q_GRID):
            errors.append("b4_cH_grid_length_mismatch")
        else:
            ch_spec = {
                "q": "pos",
                "dH_pk": "real",
                "cH_pk_over_PhiN": "real",
                "dH_sc": "real",
                "cH_sc_over_PhiN": "real",
                "dH_d0": "real",
                "cH_d0_over_PhiN": "real",
            }
            for i_c, (crow, q_exp) in enumerate(zip(ch_rows, CH_Q_GRID)):
                if not _check_exact_dict(crow, ch_spec, f"cH[{i_c}]"):
                    continue
                qv_c = float(crow["q"])
                if not _rel_match(qv_c, q_exp, rtol=1e-12, atol=0.0):
                    errors.append(f"b4_cH_grid_val_mismatch:{i_c}")
                phiN_c = -4.0 * math.pi * G4_v / (qv_c * qv_c)
                for dh_k, ch_k in (("dH_pk", "cH_pk_over_PhiN"), ("dH_sc", "cH_sc_over_PhiN"), ("dH_d0", "cH_d0_over_PhiN")):
                    if not _rel_match(crow[ch_k], float(crow[dh_k]) / phiN_c, rtol=1e-9, atol=0.0):
                        errors.append(f"b4_cH_mismatch:{ch_k}")

        d0_balls = b4["extended_sphere_screening_D0"]
        exp_pairs = [(mR, md) for mR in BALL_MR_GRID for md in BALL_MD_GRID]
        ball_spec = {
            "m_b_R": "pos",
            "m_b_d": "nonneg",
            "live_contour_ratio": "real",
            "t5_exact_yukawa_ratio": "pos",
            "thin_shell_asym_ratio": "pos",
            "point_source_ratio": "nonneg",
            "live_vs_t5_rel_diff": "nonneg",
        }
        ball_50_0_live: float | None = None
        ball_50_0_t5: float | None = None
        if not isinstance(d0_balls, list) or len(d0_balls) != len(exp_pairs):
            errors.append("b4_ball_grid_length_mismatch")
        else:
            for i_b, (row_b, (mR_e, md_e)) in enumerate(zip(d0_balls, exp_pairs)):
                if not _check_exact_dict(row_b, ball_spec, f"ball_D0[{i_b}]"):
                    continue
                mR_v = _req_pos(row_b["m_b_R"], "m_b_R", lo=1e-6, hi=1e6)
                md_v = _req_nonneg(row_b["m_b_d"], "m_b_d")
                if not (_rel_match(mR_v, mR_e, rtol=1e-12, atol=0.0) and _rel_match(md_v, md_e, rtol=1e-12, atol=0.0)):
                    errors.append(f"b4_ball_grid_pair_mismatch:{i_b}")
                e_2mR = math.exp(-2.0 * mR_v) if 2.0 * mR_v < 700.0 else 0.0
                e_md = math.exp(-md_v) if md_v < 700.0 else 0.0
                e_mr = math.exp(-(mR_v + md_v)) if (mR_v + md_v) < 700.0 else 0.0
                t5_c = alp2_d0_v * (1.5 / (mR_v**3)) * ((mR_v - 1.0) + (mR_v + 1.0) * e_2mR) * (1.0 + mR_v + md_v) * e_md
                pt_c = alp2_d0_v * (1.0 + mR_v + md_v) * e_mr
                ts_c = 1.5 * alp2_d0_v / mR_v * (1.0 + md_v / mR_v) * e_md
                rel_c = abs(float(row_b["live_contour_ratio"]) - t5_c) / abs(t5_c)
                if not (
                    _rel_match(row_b["t5_exact_yukawa_ratio"], t5_c, rtol=1e-9, atol=0.0)
                    and _rel_match(row_b["point_source_ratio"], pt_c, rtol=1e-9, atol=1e-300)
                    and _rel_match(row_b["thin_shell_asym_ratio"], ts_c, rtol=1e-9, atol=0.0)
                    and _rel_match(row_b["live_vs_t5_rel_diff"], rel_c, rtol=1e-9, atol=1e-15)
                ):
                    errors.append(f"b4_ball_t5_recompute_mismatch:{i_b}")
                if mR_e == 50.0 and md_e == 0.0:
                    ball_50_0_live = float(row_b["live_contour_ratio"])
                    ball_50_0_t5 = t5_c

        uv_c = b4["d0_uv_and_grid_check"]
        if _check_exact_dict(
            uv_c,
            {
                "m_b_R": "pos",
                "live_qmax5": "pos",
                "live_qmax50": "pos",
                "live_qmax50_coarse361": "pos",
                "live_qmax50_fine721": "pos",
                "analytic_yukawa_tail_qmax5_rel": "nonneg",
                "analytic_yukawa_tail_qmax50_rel": "nonneg",
                "grid_rel_diff_361_541": "nonneg",
                "grid_rel_diff_541_721": "nonneg",
                "grid_ratio_361_541_721": "nonneg",
            },
            "P56B_4.uv_check",
        ):
            lq50 = float(uv_c["live_qmax50"])
            lqc = float(uv_c["live_qmax50_coarse361"])
            lqf = float(uv_c["live_qmax50_fine721"])
            bd35, bd57 = abs(lqc - lq50), abs(lq50 - lqf)
            t5_u = mb_d0_v / 5.0
            t50_u = mb_d0_v / BALL_QMAX_D0
            yt5 = (3.0 * alp2_d0_v / (math.pi * (50.0**3))) * (t5_u + (50.0**2 - 1.0) * math.atan(t5_u))
            yt50 = (3.0 * alp2_d0_v / (math.pi * (50.0**3))) * (t50_u + (50.0**2 - 1.0) * math.atan(t50_u))
            if not (
                _rel_match(uv_c["m_b_R"], 50.0, rtol=1e-12, atol=0.0)
                and 0.0 < float(uv_c["live_qmax5"]) < lq50
                and (ball_50_0_live is None or _rel_match(lq50, ball_50_0_live, rtol=1e-12, atol=0.0))
                and (ball_50_0_t5 is None or (
                    _rel_match(uv_c["analytic_yukawa_tail_qmax5_rel"], yt5 / ball_50_0_t5, rtol=1e-9, atol=0.0)
                    and _rel_match(uv_c["analytic_yukawa_tail_qmax50_rel"], yt50 / ball_50_0_t5, rtol=1e-9, atol=0.0)
                ))
                and _rel_match(uv_c["grid_rel_diff_361_541"], bd35 / abs(lq50), rtol=1e-9, atol=1e-15)
                and _rel_match(uv_c["grid_rel_diff_541_721"], bd57 / abs(lqf), rtol=1e-9, atol=1e-15)
                and _rel_match(uv_c["grid_ratio_361_541_721"], bd35 / max(bd57, 1e-30), rtol=1e-9, atol=0.0)
            ):
                errors.append("b4_uv_grid_diff_mismatch")

        sc_gap = b4["extended_sphere_screening_Sc0_gap"]
        sc_gap_spec = {
            **ball_spec,
            "channel_specific_m_b_R": "pos",
            "channel_specific_m_b_d": "nonneg",
            "channel_specific_t5_ratio": "pos",
            "channel_specific_rel_diff": "nonneg",
        }
        if _check_exact_dict(sc_gap, sc_gap_spec, "P56B_4.sc_gap"):
            mR_sg = _req_pos(sc_gap["m_b_R"], "sc_mR", lo=1e-6, hi=1e6)
            md_sg = _req_nonneg(sc_gap["m_b_d"], "sc_md")
            if not (_rel_match(mR_sg, 50.0, rtol=1e-12, atol=0.0) and _rel_match(md_sg, 2.0, rtol=1e-12, atol=0.0)):
                errors.append("b4_sc_gap_pair_mismatch")
            e_2s = math.exp(-2.0 * mR_sg) if 2.0 * mR_sg < 700.0 else 0.0
            e_ds = math.exp(-md_sg) if md_sg < 700.0 else 0.0
            e_mrs = math.exp(-(mR_sg + md_sg)) if (mR_sg + md_sg) < 700.0 else 0.0
            t5_sg_c = alp2_sc_v * (1.5 / (mR_sg**3)) * ((mR_sg - 1.0) + (mR_sg + 1.0) * e_2s) * (1.0 + mR_sg + md_sg) * e_ds
            pt_sg_c = alp2_sc_v * (1.0 + mR_sg + md_sg) * e_mrs
            ts_sg_c = 1.5 * alp2_sc_v / mR_sg * (1.0 + md_sg / mR_sg) * e_ds
            mR_ch = mR_sg * (mb_sc_v / mb_d0_v)
            md_ch = md_sg * (mb_sc_v / mb_d0_v)
            e_2ch = math.exp(-2.0 * mR_ch) if 2.0 * mR_ch < 700.0 else 0.0
            e_dch = math.exp(-md_ch) if md_ch < 700.0 else 0.0
            t5_ch_c = alp2_sc_v * (1.5 / (mR_ch**3)) * ((mR_ch - 1.0) + (mR_ch + 1.0) * e_2ch) * (1.0 + mR_ch + md_ch) * e_dch
            live_sg = float(sc_gap["live_contour_ratio"])
            if not (
                _rel_match(sc_gap["t5_exact_yukawa_ratio"], t5_sg_c, rtol=1e-9, atol=0.0)
                and _rel_match(sc_gap["point_source_ratio"], pt_sg_c, rtol=1e-9, atol=1e-300)
                and _rel_match(sc_gap["thin_shell_asym_ratio"], ts_sg_c, rtol=1e-9, atol=0.0)
                and _rel_match(sc_gap["live_vs_t5_rel_diff"], abs(live_sg - t5_sg_c) / abs(t5_sg_c), rtol=1e-9, atol=1e-15)
                and _rel_match(sc_gap["channel_specific_m_b_R"], mR_ch, rtol=1e-9, atol=0.0)
                and _rel_match(sc_gap["channel_specific_m_b_d"], md_ch, rtol=1e-9, atol=0.0)
                and _rel_match(sc_gap["channel_specific_t5_ratio"], t5_ch_c, rtol=1e-9, atol=0.0)
                and _rel_match(sc_gap["channel_specific_rel_diff"], abs(live_sg - t5_ch_c) / abs(t5_ch_c), rtol=1e-9, atol=1e-15)
            ):
                errors.append("b4_sc_gap_recompute_mismatch")

        labs = b4["illustrative_yukawa_benchmarks"]
        if _check_exact_dict(labs, {"GUT_scale_Arch2_Lambda": "dict", "Submm_RS2_Boundary_38p6um": "dict"}, "P56B_4.labs"):
            m_gut_c = mb_d0_v / (p54.SCALE_W_PHYS * (HBAR_C_GEV_M / ARCH2_LAMBDA_GEV))
            m_sub_c = (l_eff_c * mb_d0_v) / EOTWASH_GAP_M
            inv_ln10 = 1.0 / math.log(10.0)
            for lk, m_exp, reg_exp in (
                ("GUT_scale_Arch2_Lambda", m_gut_c, "GUT_scale_Lambda_3.459e15_GeV"),
                ("Submm_RS2_Boundary_38p6um", m_sub_c, "WorstCase_Submm_leff_38.6um"),
            ):
                lr = labs[lk]
                if not _check_exact_dict(
                    lr,
                    {
                        "regime": ("eq", reg_exp),
                        "interpretation": ("eq", BENCHMARK_INTERP),
                        "lambda_breath_m": "pos",
                        "m_b_R_earth": "pos",
                        "m_b_d_eotwash": "pos",
                        "m_b_d_microscope": "pos",
                        "earth_surface_d0_thin_shell_Sc0": "pos",
                        "earth_surface_d0_thin_shell_D0": "pos",
                        "log10_eotwash_exp_suppression": "real",
                        "log10_eotwash_gap_38p6um_Sc0": "real",
                        "log10_eotwash_gap_38p6um_D0": "real",
                        "eotwash_underflows_float64": "bool",
                        "log10_microscope_exp_suppression": "real",
                        "log10_microscope_orbit_D0": "real",
                        "microscope_underflows_float64": "bool",
                    },
                    f"labs.{lk}",
                ):
                    continue
                mR_e_c = m_exp * EARTH_RADIUS_M
                md_ew_c = m_exp * EOTWASH_GAP_M
                md_mic_c = m_exp * MICROSCOPE_ALT_M
                mR_ew_c = m_exp * 0.01
                l10_ew_e = -md_ew_c * inv_ln10
                l10_mic_e = -md_mic_c * inv_ln10
                l10_ew_sc = math.log10((1.5 * alp2_sc_v / mR_ew_c) * (1.0 + EOTWASH_GAP_M / 0.01)) + l10_ew_e
                l10_ew_d0 = math.log10((1.5 * alp2_d0_v / mR_ew_c) * (1.0 + EOTWASH_GAP_M / 0.01)) + l10_ew_e
                l10_mic_d0 = math.log10((1.5 * alp2_d0_v / mR_e_c) * (1.0 + MICROSCOPE_ALT_M / EARTH_RADIUS_M)) + l10_mic_e
                if not (
                    _rel_match(lr["lambda_breath_m"], 1.0 / m_exp, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["m_b_R_earth"], mR_e_c, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["m_b_d_eotwash"], md_ew_c, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["m_b_d_microscope"], md_mic_c, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["earth_surface_d0_thin_shell_Sc0"], 1.5 * alp2_sc_v / mR_e_c, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["earth_surface_d0_thin_shell_D0"], 1.5 * alp2_d0_v / mR_e_c, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["log10_eotwash_exp_suppression"], l10_ew_e, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["log10_eotwash_gap_38p6um_Sc0"], l10_ew_sc, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["log10_eotwash_gap_38p6um_D0"], l10_ew_d0, rtol=1e-9, atol=0.0)
                    and lr["eotwash_underflows_float64"] is (l10_ew_d0 < -308.0)
                    and _rel_match(lr["log10_microscope_exp_suppression"], l10_mic_e, rtol=1e-9, atol=0.0)
                    and _rel_match(lr["log10_microscope_orbit_D0"], l10_mic_d0, rtol=1e-9, atol=0.0)
                    and lr["microscope_underflows_float64"] is (l10_mic_d0 < -308.0)
                ):
                    errors.append(f"b4_lab_recompute_mismatch:{lk}")

        # ---- P56B.5 ----
        _check_exact_dict(
            b5,
            {
                "K1_Unwarped_Flat5D_RawCoupled": "dict",
                "K2_Frozen_Slab_dsig0": "dict",
                "K3_NonConserved_OffPeak_ClosureA": "dict",
                "K4_Transverse_Traceless_Source": "dict",
                "K5_Unscreened_Massless_Breathing": "dict",
            },
            "P56B_5",
        )
        k1 = b5["K1_Unwarped_Flat5D_RawCoupled"]
        if _check_exact_dict(k1, {"rows": "list", "max_abs_gamma_minus_half": "nonneg", "killed_4d_gr": "bool"}, "K1"):
            if len(k1["rows"]) != len(K1_Q_RATIOS):
                errors.append("b5_k1_rows_length_mismatch")
            else:
                k1_err_c = 0.0
                k1_gww_max = 0.0
                k1_phis: list[float] = []
                for i_k1, (r1, qr1) in enumerate(zip(k1["rows"], K1_Q_RATIOS)):
                    if not _check_exact_dict(
                        r1,
                        {"q": "pos", "phi_eff": "real", "ht2_eff": "real", "gamma": "real", "S_over_D": "real", "gww_rel_res": "nonneg"},
                        f"K1.rows[{i_k1}]",
                    ):
                        continue
                    if not _rel_match(r1["q"], qr1 * k_eff_c, rtol=1e-10, atol=0.0):
                        errors.append(f"b5_k1_q_grid_mismatch:{i_k1}")
                    pe1, he1 = float(r1["phi_eff"]), float(r1["ht2_eff"])
                    if pe1 >= 0.0 or abs(pe1) <= 1e-30:
                        errors.append("b5_k1_nonneg_or_zero_phi_eff")
                        continue
                    k1_phis.append(pe1)
                    k1_gww_max = max(k1_gww_max, float(r1["gww_rel_res"]))
                    g1_c = he1 / pe1 - 1.0
                    sd1_c = 1.0 / (1.0 + g1_c) - 2.0 / 3.0
                    if not (_rel_match(r1["gamma"], g1_c, rtol=1e-10, atol=1e-12) and _rel_match(r1["S_over_D"], sd1_c, rtol=1e-10, atol=1e-12)):
                        errors.append(f"b5_k1_row_ratio_mismatch:{i_k1}")
                    k1_err_c = max(k1_err_c, abs(g1_c - 0.5))
                k1_mono_c = len(k1_phis) == 3 and (k1_phis[0] < k1_phis[1] < k1_phis[2] < 0.0)
                if not k1_mono_c:
                    errors.append("b5_k1_phi_not_strictly_monotone")
                if not (
                    _rel_match(k1["max_abs_gamma_minus_half"], k1_err_c, rtol=1e-9, atol=1e-15)
                    and k1["killed_4d_gr"] is (k1_err_c < 1e-4 and k1_gww_max < 1e-4 and k1_mono_c)
                ):
                    errors.append("b5_k1_recompute_mismatch")

        k2 = b5["K2_Frozen_Slab_dsig0"]
        if _check_exact_dict(k2, {"q": "pos", "frozen_ode_rel_err": "nonneg", "eww_constraint_rel_violation": "nonneg", "killed_frozen_slab": "bool"}, "K2"):
            if not _rel_match(k2["q"], 0.5 * k_eff_c, rtol=1e-10, atol=0.0):
                errors.append("b5_k2_q_mismatch")
            if k2["killed_frozen_slab"] is not (float(k2["frozen_ode_rel_err"]) < 1e-4 and float(k2["eww_constraint_rel_violation"]) > 100.0):
                errors.append("b5_k2_flag_mismatch")

        k3 = b5["K3_NonConserved_OffPeak_ClosureA"]
        if _check_exact_dict(k3, {"cases": "dict", "killed_offpeak_Jsig0": "bool"}, "K3"):
            k3_c = k3["cases"]
            if _check_exact_dict(k3_c, {"center_w0": "dict", "left_face_m5p5": "dict"}, "K3.cases"):
                for cname, w0_exp in (("center_w0", 0.0), ("left_face_m5p5", -5.5)):
                    _check_exact_dict(k3_c[cname], {"w0": "real", "global_int_e4A_Ap_rho": "real", "pw_right_leak_rel": "nonneg"}, f"K3.{cname}")
                    if not _rel_match(k3_c[cname]["w0"], w0_exp, rtol=1e-12, atol=1e-15):
                        errors.append(f"b5_k3_w0_mismatch:{cname}")
                l_w0 = float(k3_c["center_w0"]["pw_right_leak_rel"])
                l_m5 = float(k3_c["left_face_m5p5"]["pw_right_leak_rel"])
                if not (0.0 <= l_w0 <= 1.0 and 0.0 <= l_m5 <= 1.0):
                    errors.append("b5_k3_leak_out_of_unit_bound")
                if k3["killed_offpeak_Jsig0"] is not (l_w0 > 0.5 and l_m5 > 0.5):
                    errors.append("b5_k3_flag_mismatch")

        k4 = b5["K4_Transverse_Traceless_Source"]
        if _check_exact_dict(
            k4,
            {
                "q": "pos",
                "qualification": ("eq", K4_CTRL_QUAL),
                "phi_tt_dust": "real",
                "phi_pk_dust": "real",
                "phot_tt": "real",
                "active_mass_ratio": "real",
                "gamma_metric": "real",
                "killed_gamma1": "bool",
            },
            "K4",
        ):
            if not _rel_match(k4["q"], 1e-4 * k_eff_c, rtol=1e-10, atol=0.0):
                errors.append("b5_k4_q_mismatch")
            p_tt, p_pk, ph_tt = float(k4["phi_tt_dust"]), float(k4["phi_pk_dust"]), float(k4["phot_tt"])
            if abs(p_tt) <= 1e-30 or abs(p_pk) <= 1e-30:
                errors.append("b5_k4_zero_amp")
            else:
                am_k4_c = p_tt / p_pk
                gm_k4_c = ph_tt / p_tt - 1.0
                if not (
                    _rel_match(k4["active_mass_ratio"], am_k4_c, rtol=1e-10, atol=0.0)
                    and _rel_match(k4["gamma_metric"], gm_k4_c, rtol=1e-10, atol=1e-12)
                    and k4["killed_gamma1"] is (abs(am_k4_c - 2.0) < 1e-3 and abs(gm_k4_c - 0.5) < 1e-3)
                ):
                    errors.append("b5_k4_recompute_mismatch")

        k5 = b5["K5_Unscreened_Massless_Breathing"]
        if _check_exact_dict(
            k5,
            {
                "alpha_sq_Sc0": "pos",
                "gamma_massless_Sc0": "real",
                "cassini_excess_Sc0": "nonneg",
                "gamma_massless_alpha0p1": "real",
                "cassini_excess_alpha0p1": "nonneg",
                "wep_massless_Sc0_vs_pk": "real",
                "killed_massless_scalar": "bool",
            },
            "K5",
        ):
            gbd_sc_c = (1.0 - alp2_sc_v) / (1.0 + alp2_sc_v)
            gbd_01_c = (1.0 - 0.01) / (1.0 + 0.01)
            cas_sc_c = abs(gbd_sc_c - 1.0) / CASSINI_GAMMA_BOUND
            cas_01_c = abs(gbd_01_c - 1.0) / CASSINI_GAMMA_BOUND
            if not (
                _rel_match(k5["alpha_sq_Sc0"], alp2_sc_v, rtol=1e-9, atol=0.0)
                and _rel_match(k5["gamma_massless_Sc0"], gbd_sc_c, rtol=1e-9, atol=1e-12)
                and _rel_match(k5["gamma_massless_alpha0p1"], gbd_01_c, rtol=1e-9, atol=1e-12)
                and _rel_match(k5["cassini_excess_Sc0"], cas_sc_c, rtol=1e-9, atol=0.0)
                and _rel_match(k5["cassini_excess_alpha0p1"], cas_01_c, rtol=1e-9, atol=0.0)
                and _rel_match(k5["wep_massless_Sc0_vs_pk"], alp2_sc_v / (1.0 + alp2_sc_v), rtol=1e-9, atol=0.0)
                and k5["killed_massless_scalar"] is _k5_killed_predicate(cas_sc_c, cas_01_c)
            ):
                errors.append("b5_k5_recompute_mismatch")

        # ---- P56C ----
        _check_exact_dict(
            p56c,
            {"checks": "dict", "passed_count": "int", "total_count": ("eq", 6), "run_valid": "bool", "key_diagnostics": "dict"},
            "P56C",
        )
        if not errors:
            re_p56c = evaluate_p56c_gates(live_up, p56a, p56b)
            chk_rec = p56c["checks"]
            _check_exact_dict(chk_rec, {gn: ("eq", gv) for gn, gv in re_p56c["checks"].items()}, "P56C.checks")
            if p56c["passed_count"] != re_p56c["passed_count"]:
                errors.append("p56c_counts_mismatch")
            if p56c["run_valid"] is not re_p56c["run_valid"] or doc["run_valid"] is not re_p56c["run_valid"]:
                errors.append("p56c_run_valid_mismatch")
            kd_rec = p56c["key_diagnostics"]
            nonneg_kds = {
                "max_raw_5_einstein_rel_op_2nd",
                "max_raw_5_einstein_eww_op",
                "max_raw_5_einstein_rel_src",
                "k4_omitted_pp_jump_factor",
                "q_ir_reciprocity_LR",
                "gauge_overlap_rel_change",
                "gauge_scalar_overlap_rel_change",
                "gauge_single_point_rel_change",
                "breathing_m_b_sq",
                "breathing_m_b_sq_rel_diff_c2",
                "max_contour_angle_gamma_diff_all",
                "max_contour_angle_phi_rel_all",
                "max_filon_gamma_diff_all",
                "max_filon_phi_rel_all",
                "max_matched_quad_gamma_diff_all",
                "max_matched_quad_phi_rel_all",
            }
            kd_spec = {kk: ("nonneg" if kk in nonneg_kds else "real") for kk in re_p56c["key_diagnostics"]}
            if _check_exact_dict(kd_rec, kd_spec, "P56C.key_diagnostics"):
                for kk, kv_exp in re_p56c["key_diagnostics"].items():
                    atol_k = 0.0 if abs(float(kv_exp)) > 1e-18 else 1e-20
                    if not _rel_match(kd_rec[kk], kv_exp, rtol=1e-9, atol=atol_k):
                        errors.append(f"p56c_key_diag_mismatch:{kk}")
            # Verify deterministic stdout renderer produces valid UTF-8 output
            rendered = format_stdout(doc)
            if not isinstance(rendered, str) or len(rendered) < 200:
                errors.append("format_stdout_render_invalid")
            else:
                rendered.encode("utf-8")
    except (KeyError, TypeError, ValueError, ZeroDivisionError, AttributeError, StopIteration, IndexError, OverflowError, UnicodeEncodeError) as exc:
        errors.append(f"structural_validation_error:{type(exc).__name__}")

    structural_ok = len(errors) == 0
    run_valid = bool(structural_ok and doc.get("run_valid") is True)
    return structural_ok, run_valid, errors


def format_stdout(doc: dict[str, Any]) -> str:
    """Deterministic stdout formatter regenerated strictly from the persisted JSON envelope."""
    mods = doc["modules"]
    p56a = mods["P56A"]
    b1 = mods["P56B"]["P56B_1_background_sources_and_pde"]
    b2 = mods["P56B"]["P56B_2_qspace_crossover_and_breathing"]
    b3 = mods["P56B"]["P56B_3_realspace_crossover_and_gt"]
    b4 = mods["P56B"]["P56B_4_thickness_cH_and_extended_screening"]
    b5 = mods["P56B"]["P56B_5_paired_kill_controls"]
    p56c = mods["P56C"]
    bg = b1["background_cross_check"]

    lines: list[str] = []
    lines.append("=" * 98)
    lines.append(f"PROBE 56 ({doc['probe_id']}): M-G3 ASYMMETRIC THICK-WALL 4D GAMMA (S/D -> -1/6) & SCREENING")
    lines.append("=" * 98)
    lines.append(f"Run Valid        : {doc['run_valid']} ({p56c['passed_count']}/{p56c['total_count']} checks)")
    lines.append(f"Payload SHA-256  : {doc['payload_sha256']}")
    lines.append(f"Envelope Digest  : {doc['envelope_digest']}")
    lines.append(f"Upstream Pins OK : {doc['provenance']['upstream_pins']['verified']}")
    lines.append("")
    lines.append(f"[P56A] SymPy Derivations & Conditional Benchmarks (T1-T6): {p56a['passed_count']}/{p56a['total_count']} passed")
    for tn in sorted(p56a["proofs"]):
        td = p56a["proofs"][tn]
        lines.append(f"  - {tn}: passed={td['passed']} ({td['classification']})")
    lines.append("")
    lines.append("[P56B.1] Live V2B_ZeroEps_AsymLocked Background, Conserved Sources, & Raw 5D Einstein Residuals (N=1441):")
    lines.append(
        f"  Background: H={bg['H_grad_red']:.5f} (dP54={bg['H_grad_rel_diff_p54']:.2e}) | "
        f"k-/k+={bg['k_minus']:.6e}/{bg['k_plus']:.6e} | k_eff={bg['k_eff']:.6e} (dC2={bg['k_eff_rel_diff_c2']:.2e}) | "
        f"I_tot={bg['I_tot_fe']:.3f} | H_face={bg['H_face_proper']:.4f}"
    )
    sm_m = b1["sources_meta"]
    lines.append(
        f"  Dirac_Ground_Bilayer (BVP): mD0={sm_m['Dirac_Ground_Bilayer']['mD0']:.6e} (dP54={bg['mD0_rel_diff_p54']:.2e}) | "
        f"ode_res={sm_m['Dirac_Ground_Bilayer']['max_ode_res']:.2e} | cons_an={sm_m['Dirac_Ground_Bilayer']['cons_err_analytic']:.2e}"
    )
    lines.append(
        f"  Scalar_Z4_Ground     (BVP): om0={sm_m['Scalar_Z4_Ground']['omega0']:.6f} | "
        f"virial_int_p={sm_m['Scalar_Z4_Ground']['virial_int_p']:+.2e} | cons_x={sm_m['Scalar_Z4_Ground']['cons_x_err_fd4']:.2e} cons_w={sm_m['Scalar_Z4_Ground']['cons_err_fd4']:.2e} | "
        f"c0_uv={sm_m['Scalar_Z4_Ground']['c0_cont_uv']:+.4f}"
    )
    lines.append(
        f"  WarpPeak_ClosureA         : w_eq={sm_m['WarpPeak_ClosureA']['w_eq']:.6f} | "
        f"pw_leak={sm_m['WarpPeak_ClosureA']['pw_right_leak_rel']:.2e} | cons_fd4={sm_m['WarpPeak_ClosureA']['cons_err_fd4']:.2e}"
    )
    for snm in sorted(b1["raw_5_einstein_residuals"]):
        rr = b1["raw_5_einstein_residuals"][snm]
        lines.append(
            f"  Raw 5-Eq ({snm:34s}): /op E00={rr['E00_rel_op']:.2e} E22={rr['E22_rel_op']:.2e} | "
            f"/src E00={rr['E00_rel_src']:.2e} E22={rr['E22_rel_src']:.2e} Eww={rr['Eww_rel_src']:.2e} E00-E22={rr['E00_m_E22_rel_src']:.2e} Exw_fd2={rr['Exw_rel_fd2']:.2e}"
        )
    om = b1["omitted_stress_negative_check"]
    cv = b1["raw_5_einstein_convergence_pk"]
    lines.append(
        f"  Omitted-pp Kill Check (K4): E22_with_pp/src={om['E22_with_pp_rel_src']:.2e} -> omit_pp={om['E22_omit_pp_rel_src']:.2e} ({om['E22_omit_jump_factor']:.1f}x jump)"
    )
    lines.append(
        f"  Raw 5-Eq FD4 Convergence (pk): E00/op 541={cv['E00_rel_op_541']:.2e} -> 721={cv['E00_rel_op_721']:.2e} -> 1441={cv['E00_rel_op_1441']:.2e} "
        f"(p={cv['observed_order_541_721']:.2f}/{cv['observed_order_721_1441']:.2f})"
    )
    lines.append("")
    lines.append("[P56B.2] Momentum-Space Thick-Wall S/D -> -1/6 (Physical Photon vs Coincident Matter), Gauge Invariance, & Breathing:")
    for row in b2["q_scan"]:
        lines.append(
            f"  q/keff={row['q_over_keff']:7.4g} | pk(phot): gam={row['gamma_pk_photon']:.6f} S/D={row['SD_pk_photon']:+.6f} | "
            f"pk(coinc): gam={row['gamma_pk_coinc']:.6f} | Sc0(ph)={row['gamma_sc_photon']:+.5f} | D0(ph)={row['gamma_d0_photon']:+.5f} | "
            f"recip={row['reciprocity_LR_rel']:.2e}"
        )
    gt = b2["gauge_invariance_test"]
    lines.append(
        f"  5D Gauge Test (w->w+eta): ClosureB_ov_d={gt['overlap_rel_change']:.2e} | ScalarZ4_ov_d(incl g_xw)={gt['scalar_overlap_rel_change']:.2e} | "
        f"proper_dlnH_d={gt['proper_dlnH_rel_change']:.2e} | naive_Phi(0)_d={gt['single_point_Phi0_rel_change']:.3f}"
    )
    rf = b2["refinement"]
    lines.append(
        f"  Convergence (q=keff): grid(541 vs 721) dgam={rf['gamma_grid_diff_541_721']:.2e} (3-grid ratio={rf['gamma_grid_ratio_361_541_721']:.2f}x FEM O(h^2)) | "
        f"dH_rel={rf['proper_dlnH_grid_rel_diff_541_721']:.2e} ({rf['proper_dlnH_grid_ratio_361_541_721']:.2f}x O(h^2)) | box(L18 vs L22) dgam={rf['gamma_box_diff_L18_L22']:.2e}"
    )
    br = b2["breathing_resonance"]
    sh = br["shared_mass_fit"]
    lines.append(
        f"  Euclidean Breathing Resonance: D0 m_b^2={br['Dirac_Ground_Bilayer']['m_b_sq']:.6e} (dW02={br['m_b_sq_vs_c2_W02_rel_diff']:.2e}, winAB={br['window_sensitivity_D0']['m_b_sq_rel_shift_A_vs_B']:.2e}, |alp|={br['Dirac_Ground_Bilayer']['alpha_abs']:.1f}) | "
        f"Sc0 m_b^2={br['Scalar_Z4_Ground']['m_b_sq']:.6e} (|alp|={br['Scalar_Z4_Ground']['alpha_abs']:.2f})"
    )
    lines.append(
        f"  Constant-Contact-Invariant Breathing (given c2_cont): rank1(q13/q24/free)={br['rank1_factorization_diff_q1_q3']:.5f}/{br['rank1_factorization_diff_q2_q4']:.5f}/{br['rank1_fitted_residue_free_mass']:.5f} | "
        f"shared-mass held-out Sc0(q2/q4)={sh['sc0_q2_diff_rel_err']:.2e}/{sh['sc0_q4_diff_rel_err']:.2e} Cross(q4)={sh['cross_q4_diff_rel_err']:.2e}"
    )
    lines.append("")
    lines.append("[P56B.3] Real-Space 5-Decade Asymmetric Thick-Wall Crossover & Multi-Source Dual Inversion:")
    lines.append(
        f"  Asym GT Theory: eta_asym={b3['eta_asym']:.5f} | thin=(cPhi={b3['c_phi_asym_thin']:.5f}, cPsi={b3['c_psi_asym_thin']:.5f}) | "
        f"thick_pred=({b3['c_phi_asym_thick_pred']:.5f}, {b3['c_psi_asym_thick_pred']:.5f})"
    )
    lines.append(
        f"  Dual Inversion (all 3 sources): angle(pi/4 vs pi/6) dgam={b3['max_contour_angle_gamma_diff_all']:.2e} dphi={b3['max_contour_angle_phi_rel_all']:.2e} | "
        f"matched-width pure quad(all 9 r) dgam={b3['max_matched_quad_gamma_diff_all']:.2e} dphi={b3['max_matched_quad_phi_rel_all']:.2e} | "
        f"finite-width Filon(0.1..100) dgam={b3['max_filon_gamma_diff_all_0p1_to_100']:.2e} dphi={b3['max_filon_phi_rel_all_0p1_to_100']:.2e}"
    )
    for row in b3["radii"]:
        lines.append(
            f"  r/leff={row['r_over_leff']:7.2f} | thinRS2={row['thin_rs2_gamma']:.6f} | "
            f"pk={row['gamma_pk']:.6f} (S/D={row['SD_pk']:+.6f}, cP={row['c_phi_meas']:.4f}, cS={row['c_psi_meas']:.4f}) | "
            f"Sc0={row['gamma_sc']:+.5f} (wep={row['wep_sc_pk_rel']:.2e}) | D0={row['gamma_d0']:+.5f} (wep={row['wep_d0_pk_rel']:.2e})"
        )
    lines.append("")
    lines.append("[P56B.4] Gauge-Invariant Proper Thickness Susceptibility c_H(q) & Extended-Sphere Thin-Shell Screening:")
    for row in b4["proper_slab_thickness_cH_q"]:
        lines.append(
            f"  q={row['q']:7.1e} | cH(pk)={row['cH_pk_over_PhiN']:+.3e} | "
            f"cH(Sc0)={row['cH_sc_over_PhiN']:+.3e} | cH(D0)={row['cH_d0_over_PhiN']:+.3e}"
        )
    uv = b4["d0_uv_and_grid_check"]
    lines.append(
        f"  Live Complex-Ray 3D Spherical-Ball Screening (Dirac_Ground_Bilayer, qmax_d0={BALL_QMAX_D0:.0f}, "
        f"tail_5->50={uv['analytic_yukawa_tail_qmax5_rel']:.2e}->{uv['analytic_yukawa_tail_qmax50_rel']:.2e}, "
        f"grid541_721={uv['grid_rel_diff_541_721']:.2e}, 3-grid ratio={uv['grid_ratio_361_541_721']:.2f}x):"
    )
    for row in b4["extended_sphere_screening_D0"]:
        if row["m_b_d"] in (0.0, 10.0):
            lines.append(
                f"    mR={row['m_b_R']:4.1f} md={row['m_b_d']:4.1f} | live={row['live_contour_ratio']:.4e} | "
                f"T5_exact={row['t5_exact_yukawa_ratio']:.4e} (rel={row['live_vs_t5_rel_diff']:.2e}) | "
                f"thin_shell={row['thin_shell_asym_ratio']:.4e} | pt_src={row['point_source_ratio']:.4e}"
            )
    sc_g = b4["extended_sphere_screening_Sc0_gap"]
    lines.append(
        f"  Live Finite-Gap Cross-Check (Scalar_Z4_Ground mR={sc_g['m_b_R']:.1f} md={sc_g['m_b_d']:.1f}): "
        f"live={sc_g['live_contour_ratio']:.4e} | common_mD0_T5={sc_g['t5_exact_yukawa_ratio']:.4e} (rel={sc_g['live_vs_t5_rel_diff']:.2e}) | "
        f"channel_mSc0_T5={sc_g['channel_specific_t5_ratio']:.4e} (rel={sc_g['channel_specific_rel_diff']:.2e})"
    )
    for k_lab in sorted(b4["illustrative_yukawa_benchmarks"]):
        l_rec = b4["illustrative_yukawa_benchmarks"][k_lab]
        lines.append(
            f"  Benchmark ({k_lab:25s}): lam_b={l_rec['lambda_breath_m']:.2e} m | "
            f"Earth(d=0) Sc0/D0={l_rec['earth_surface_d0_thin_shell_Sc0']:.2e}/{l_rec['earth_surface_d0_thin_shell_D0']:.2e} | "
            f"log10_gap(38.6um)={l_rec['log10_eotwash_gap_38p6um_D0']:.2e} | log10_orbit={l_rec['log10_microscope_orbit_D0']:.2e}"
        )
    lines.append("")
    lines.append("[P56B.5] Five Paired Must-Fail Kill Controls (K1-K5):")
    k1 = b5["K1_Unwarped_Flat5D_RawCoupled"]
    k2 = b5["K2_Frozen_Slab_dsig0"]
    k3 = b5["K3_NonConserved_OffPeak_ClosureA"]
    k4 = b5["K4_Transverse_Traceless_Source"]
    k5 = b5["K5_Unscreened_Massless_Breathing"]
    lines.append(f"  K1 Unwarped Flat-5D Raw 2Nx2N       : max|gam-0.5|={k1['max_abs_gamma_minus_half']:.2e} | killed={k1['killed_4d_gr']}")
    lines.append(f"  K2 Frozen Slab (dsig = 0)           : ode_res={k2['frozen_ode_rel_err']:.2e} | Eww_viol={k2['eww_constraint_rel_violation']:.1f}x | killed={k2['killed_frozen_slab']}")
    lines.append(
        f"  K3 Off-Peak ClosureA (Jsig = 0)     : w0 leak={k3['cases']['center_w0']['pw_right_leak_rel']:.3f} | "
        f"w=-5.5 leak={k3['cases']['left_face_m5p5']['pw_right_leak_rel']:.3f} | killed={k3['killed_offpeak_Jsig0']}"
    )
    lines.append(
        f"  K4 Transverse Traceless (T=0 ctrl)  : active_mass={k4['active_mass_ratio']:.6f} | "
        f"gamma={k4['gamma_metric']:.6f} | killed={k4['killed_gamma1']}"
    )
    lines.append(
        f"  K5 Massless Breathing Scalar (m=0)  : gam(Sc0)={k5['gamma_massless_Sc0']:.6f} (Cassini={k5['cassini_excess_Sc0']:.2e}x) | "
        f"gam(a=0.1)={k5['gamma_massless_alpha0p1']:.6f} ({k5['cassini_excess_alpha0p1']:.1f}x) | killed={k5['killed_massless_scalar']}"
    )
    lines.append("")
    lines.append("[P56C] Gate Summary:")
    for gn in sorted(p56c["checks"]):
        gv = p56c["checks"][gn]
        lines.append(f"  - {gn}: {gv}")
    lines.append(f"Runtime (s): {_safe_fmt(doc['runtime_s'], '.3f')}")
    lines.append("=" * 98)
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 56 (M-G3): Asymmetric thick-wall 4D gamma & screening.")
    parser.add_argument("--validate-only", type=str, default=None, help="Validate an existing results JSON file.")
    parser.add_argument("--stdout-check", type=str, default=None, help="Verify companion stdout archive byte-for-byte in --validate-only mode.")
    parser.add_argument("--skip-env-check", action="store_true", help="Skip live Python/NumPy/SciPy/SymPy exact version match in --validate-only mode.")
    parser.add_argument("--allow-failed-run", action="store_true", help="Exit 0 in --validate-only for structurally valid failed runs.")
    parser.add_argument("--json-out", type=str, default=str(JSON_OUT), help="Output path for results JSON.")
    parser.add_argument("--stdout-out", type=str, default=str(STDOUT_OUT), help="Output path for stdout archive.")
    args = parser.parse_args(argv)

    if args.validate_only is not None:
        v_path = pathlib.Path(args.validate_only)
        try:
            raw_text = v_path.read_text(encoding="utf-8")
            doc = json.loads(raw_text, object_pairs_hook=_reject_duplicate_keys)
        except Exception as exc:
            print(f"VALIDATE_ONLY: structural_ok=False run_valid=False errors=['json_load_error:{type(exc).__name__}']")
            return 1
        s_ok, r_ok, errs = validate_evidence_integrity(doc, check_env=not args.skip_env_check)
        # Verify companion stdout archive byte-for-byte when --stdout-check is passed or a paired _stdout.txt exists
        stdout_chk_path: pathlib.Path | None = None
        if args.stdout_check is not None:
            stdout_chk_path = pathlib.Path(args.stdout_check)
        elif v_path.name.endswith("_results.json"):
            cand = v_path.with_name(v_path.name.replace("_results.json", "_stdout.txt"))
            if cand.exists():
                stdout_chk_path = cand
        if s_ok and stdout_chk_path is not None:
            try:
                archived_bytes = stdout_chk_path.read_bytes()
                if format_stdout(doc).encode("utf-8") != archived_bytes:
                    errs.append("companion_stdout_byte_mismatch")
                    s_ok = False
                    r_ok = False
            except Exception as exc:
                errs.append(f"companion_stdout_read_error:{type(exc).__name__}")
                s_ok = False
                r_ok = False
        print(f"VALIDATE_ONLY: structural_ok={s_ok} run_valid={r_ok} errors={errs}")
        if s_ok and (r_ok or args.allow_failed_run):
            return 0
        return 1

    t_all = time.perf_counter()
    up_pins = verify_upstream_pins()
    p56a = run_p56a_sympy_proofs()
    p56b = run_p56b_numerics(up_pins)
    p56c = evaluate_p56c_gates(up_pins, p56a, p56b)

    modules = {"P56A": p56a, "P56B": p56b, "P56C": p56c}
    payload_sha = _sha256_bytes(_canonical_bytes(_strip_designated_runtimes(modules)))
    provenance = {
        "script_path": str(SCRIPT_PATH.relative_to(REPO_ROOT)),
        "script_sha256": _sha256_file(SCRIPT_PATH),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sympy": sp.__version__,
        "warnoptions": list(sys.warnoptions),
        "upstream_pins": up_pins,
    }
    env_obj = {
        "probe_id": SCHEMA_VERSION,
        "provenance": provenance,
        "open_seams": list(CANONICAL_OPEN_SEAMS),
        "payload_sha256": payload_sha,
        "run_valid": p56c["run_valid"],
    }
    env_digest = _sha256_bytes(_canonical_bytes(env_obj))

    doc = {
        "probe_id": SCHEMA_VERSION,
        "provenance": provenance,
        "open_seams": list(CANONICAL_OPEN_SEAMS),
        "modules": modules,
        "run_valid": p56c["run_valid"],
        "runtime_s": round(time.perf_counter() - t_all, 3),
        "payload_sha256": payload_sha,
        "envelope_digest": env_digest,
    }

    s_ok, r_ok, errs = validate_evidence_integrity(doc)
    if not s_ok:
        sys.stderr.write(f"Self-validation failed: {errs}\n")
        return 1

    json_path = pathlib.Path(args.json_out)
    stdout_path = pathlib.Path(args.stdout_out)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    stdout_path.parent.mkdir(parents=True, exist_ok=True)
    json_text = json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n"
    json_path.write_text(json_text, encoding="utf-8")
    out_text = format_stdout(json.loads(json_text))
    stdout_path.write_text(out_text, encoding="utf-8")
    sys.stdout.write(out_text)
    return 0 if r_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
