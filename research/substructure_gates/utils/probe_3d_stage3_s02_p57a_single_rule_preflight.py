#!/usr/bin/env python3
"""
Probe 57A (Open Seam S02, Stage 1 -- probe57a_v3): Single-Rule Discrete Grain
Unification Preflight Falsification & Bare Finite-Graph Response Screening.

Implements the Stage 1 preflight protocol documented in
research/substructure_gates/PROBE57_SINGLE_RULE_GRAIN_PLAN.md before launching
any coupled 5D Einstein-scalar BVP or 5D Delaunay compact-U(1) Monte Carlo
(Stage 2 / P57B). Keeps pinned Probe 54 v4 (commit 6d8a2d011) and Probe 56 v4
(commit 9b6361bc8) V2B_ZeroEps_AsymLocked continuum results strictly untouched
as the immutable reference comparison case.

Modules:
  P57A_1 : Seven SymPy, numerical quadrature, and BVP preflight checks (T1-T7):
           (T1) Cauchy-Schwarz canonical-excursion bound d_I^2 <= 3 W (k_-+k_+)
                and tension-vacuum depth inequality J_*/(B_*+J_*) <= 4 delta^2/[3(1+r)^2],
                direct 5D metric-to-Ricci normalization for TT shear H_tt, exact
                Chebyshev half-interval moments, Picard convergence control, and
                horizontal + oblique + mixed-direction complete 4x4 Dirac block
                verification against scipy.integrate.solve_bvp + solve_ivp;
           (T2) Matched common-mass continuum benchmark: J_{3/2}, J_{5/2} quadrature
                verification, exact square completion dchi^2/M = [13/16 + (4/3)(p-5/8)^2]
                (d ln Z_J)^2, ell_s/W <= 96/[13 TV(ln Z_J)^2] caps, and inert-neutral
                no-overlap bound (f <= 0.02215 vs f >= 0.07689);
           (T3) One-curve positive-contact scan Eq. (4), concavity elimination of paired
                common-spectrum affine ramps, and non-commuting 3A Wilson sign identity
                Q(m) - Q(m_c) = (m - m_c)[2 R + (m + m_c) I];
           (T4) Exact diagonal cancellation in Pi(q) - Pi(0) = D_c^2 G + D_s^2 G - D_1^2 G,
                exact zero core stiffness K_J(0) = K_E(0) = 0 for even local mass slots,
                finite-graph tadpole balance, and 2x2 Hermitian divided-difference identity;
           (T5) Nonuniform 3A Dirac Q(m) expansion, contracting-homotopy no-go against
                any linear matrix-level Q_50 chiral rescue, repaired-3B 2xQ_50 isospectrality,
                literal-3B spectrum failure, and 1D periodic chain control (3A, R_2, rep-3B);
           (T6) Warped AdS_5 finite-charge inverse propagator D_T^{-1}(q) logarithmic
                asymptotic sampling (1/[r ln r] leakage) and Proca/Higgs zero-mode energy kill
                (assuming vanishing boundary term, W > 0, m_A^2 >= 0, nontrivial m_A^2 > 0);
           (T7) Euclidean optical quartic discriminator (C_40 = C_04, C_22 = -2 C_40,
                [t^4] S_E(t, +-t) = 0 with C_40 != 0), 4D (1/15) & 5D (1/35) simple-area
                orientation averages (C_22 = +C_40 obstruction), periodic wave normalization
                (3/8, 1/4), and self-dual heat-kernel cancellation.
  P57A_2 : Frozen 10-row candidate screening on shared deterministic 5D RGG ensembles
           (zero RNG imports, 0 AST asserts, exact Peierls U(1) + Spin(5) transport):
           calibration of b/y once on dedicated calibration seeds, out-of-sample
           matched-box homogeneous scans (V_J(0), V_J'(0), Eq. (4) contact interval,
           strict interior stationary Einstein-frame Eq. (2) vacua), and sampled 8-twist
           singular-gap checks at exact candidate endpoint masses across both log and K_0.
  P57A_3 : Linked bare finite-graph response measurements on identical seeds across
           fixed-density elongated boxes (Box1 Lz=4, Box2 Lz=6, Box3 Lz=8) + single-step
           +33.3% density sensitivity check (BoxRes) + rotated x_0 direction:
           - K_J(sigma) via exact eigenbasis divided differences cross-checked against
             paired central finite differences with step halving and free-q^4 IR fit;
           - M F(sigma) via volume-preserving Spin(5) TT shear H_tt (zero remap_z drift)
             with resolved Wilson-band interior sampling on C2b/C3/C4/C5;
           - Bare Z_J(sigma) via exact straight-line Peierls wave + pure-gauge Ward check;
           - Euclidean optical quartic (C_40, C_22, C_04) for full equal-DOF determinant
             vs. simple-area 3-hop cosine loop truncation at finite q*ell = 1.021;
           - Primary pre-BVP rejection statistic R = d_I^2 / [3 W_max (k_- + k_+)] with
             coupled matched-box leave-one-out jackknife uncertainties and 2-SE LCB(R).
  P57A_4 : Six derived verification gates (G1-G6) + strict defensive standalone validator.

Scope and Epistemic Framing:
  - Evaluates the parity-even real-magnitude spectral action
    S = S_contact + S_norm + N_mult [2 Tr phi(B) - (1/2) Tr phi(Q)] at fixed background
    links. Does NOT perform dynamical compact-U(1) Monte Carlo (Stage 2 / P57B), solve a
    coupled 5D BVP, establish thermodynamic/continuum convergence or all-twist topological
    invariants, establish real-time unitarity, account for the odd-dimensional fermion
    determinant phase / anomaly inflow, or derive E06-2 dynamical two-body 0PN free fall.
"""

from __future__ import annotations

import argparse
import builtins
import concurrent.futures as cf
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
import scipy.interpolate as spint
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.special as sps
import sympy as sp

SCHEMA_VERSION = "probe57a_v3"
SCRIPT_PATH = pathlib.Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
JSON_OUT = RESULTS_DIR / "probe57a_3d_stage3_s02_single_rule_preflight_results.json"
STDOUT_OUT = RESULTS_DIR / "probe57a_3d_stage3_s02_single_rule_preflight_stdout.txt"

# Immutable upstream provenance pins (Probe 54 v4 & Probe 56 v4)
PROBE54_JSON = RESULTS_DIR / "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json"
PROBE54_JSON_SHA256 = "7f205fe697b02fcf77ce5533689f42b8b364f018f1121a295841d30a91fec702"
PROBE54_PAYLOAD_SHA256 = "d484dc8bd16cec455c4125b969ab139c3ff5f9fd7015f884d2a73c6cb7488b0a"

PROBE56_JSON = RESULTS_DIR / "probe56_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening_results.json"
PROBE56_JSON_SHA256 = "8f1ccea86036c11fbb0af1cbd1d2eda63f996700cfff6bd42dcab1259dbb72a7"
PROBE56_PAYLOAD_SHA256 = "d793e7b09fa21aceb21f77ac984e38afabbd53161e7b7a18d41b818238704e22"

# Frozen 5D RGG geometry and operator parameters (percolation-safe ell=0.65, r_W=0.75, L_perp/ell = 6.15, r_W/ell = 1.154)
# Antiperiodic AP5 = (pi)^5 Bloch boundary signs (-1)^{sum n_wrap} preserve exact C- and T-parity (real +-1 phases)
# while eliminating the 1/Vol periodic k=0 scalar zero-mode artifact and BoxRes near-singular fermion mode.
ELL_GRAPH = 0.65
RW_STD = 0.75
ACUT_K0 = 0.60
TWIST_AP5 = np.full(5, math.pi, dtype=np.float64)
# Fixed-density box ladder (rho = 144 / (4.0^4 * 4.0) = 0.140625) + 1.333x resolution check
BOX_SPECS: dict[str, dict[str, Any]] = {
    "Box1": {"N": 144, "Ls": [4.0, 4.0, 4.0, 4.0, 4.0], "n_seeds": 6, "tag": "p57a_box1"},
    "Box2": {"N": 216, "Ls": [4.0, 4.0, 4.0, 4.0, 6.0], "n_seeds": 4, "tag": "p57a_box2"},
    "Box3": {"N": 288, "Ls": [4.0, 4.0, 4.0, 4.0, 8.0], "n_seeds": 4, "tag": "p57a_box3"},
    "BoxRes": {"N": 288, "Ls": [4.0, 4.0, 4.0, 4.0, 6.0], "n_seeds": 2, "tag": "p57a_boxres"},
}
CAL_SPEC: dict[str, Any] = {"N": 144, "Ls": [4.0, 4.0, 4.0, 4.0, 4.0], "n_seeds": 4, "tag": "p57a_cal"}

# 10-interval (11-node) Chebyshev-Lobatto spectral geodesic BVP solver matrices on s in [0, 1]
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
    # V[k, n] = T_n(x_c[k]) = cos(n * pi * (m_deg - k) / m_deg) because x_c = -cos(pi*k/m_deg)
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

_MAX_SAFE_FLOAT = 1e100
_MAX_WORKERS = 8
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

# Frozen candidate definitions (exact priors, operator choices, ranges, and declared costs)
CANDIDATE_SPECS: list[dict[str, Any]] = [
    {
        "id": "C0a_Kill_EvenSlots",
        "tier": "MUST_FAIL_CONTROL",
        "op_kind": "3A",
        "declared_cost": "negative_control_even_slots_one_contact",
        "mc": 0.35,
        "y": 0.0,
        "a_f": 0.70,  # m(s) = mc*(1 - 2 s^2) = 0.35 - 0.70 s^2
        "xBc": 0.35 * 0.35,
        "b_mode": "zero",
        "d_add": 0.50,
        "s_max": 1.0,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "REJECTED_ZERO_CORE_STIFFNESS_AND_WILSON_SIGN",
    },
    {
        "id": "C0b_Kill_PairedAffine",
        "tier": "MUST_FAIL_CONTROL",
        "op_kind": "PAIRED_COMMON",
        "declared_cost": "negative_control_paired_common_spectrum_affine_ramps",
        "mc": 0.35,
        "y": 0.0,
        "a_f": 0.0,
        "xBc": 0.35 * 0.35,
        "b_mode": "zero",
        "d_add": 0.0,
        "s_max": 1.5,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "affine_pairs": [[1.0, 0.25], [0.25, 1.0]],
        "two_face_target": False,
        "expected_outcome": "REJECTED_EMPTY_CONTACT_INTERVAL_CONCAVITY",
    },
    {
        "id": "C0c_Kill_Repaired3B",
        "tier": "MUST_FAIL_CONTROL",
        "op_kind": "REPAIRED_3B",
        "declared_cost": "negative_control_doubled_homotopy_no_chiral_winding",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.00,
        "xBc": 0.25,
        "b_mode": "zero",
        "d_add": 0.05,
        "s_max": 1.5,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "REJECTED_HOMOTOPY_OBSTRUCTION_NO_CHIRAL_WINDING",
    },
    {
        "id": "C1_Strict_SignedLinear_3A",
        "tier": "STRICT_SINGLE_MULTIPLET",
        "op_kind": "3A",
        "declared_cost": "1_contact_plus_1_calibrated_tadpole_relation_single_crossing",
        "mc": 0.35,
        "y": 0.25,
        "a_f": 0.0,
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.05,
        "s_max": 1.5,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": False,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C2a_Diag_TwoCross_3A_InWindow",
        "tier": "DIAGNOSTIC_DEFORMATION",
        "op_kind": "3A",
        "declared_cost": "nonlinear_yukawa_in_single_wilson_window_plus_1_tadpole_relation",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.00,  # m(+-1) = -0.60, -0.70 inside (-rW/ell = -1.20, -0.35)
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.02,
        "s_max": 1.0,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C2b_Diag_TwoCross_3A_DeepNeg",
        "tier": "DIAGNOSTIC_DEFORMATION",
        "op_kind": "3A",
        "declared_cost": "nonlinear_yukawa_extended_past_neg_rW_over_ell_plus_1_tadpole_relation",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.60,  # m(+-2) = -5.95, -6.15 -> tests Eq. (4) vs spurious Wilson gap closure
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.02,
        "s_max": 2.0,
        "n_scan": 21,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C2c_Diag_KaplanCore_3A",
        "tier": "DIAGNOSTIC_DEFORMATION",
        "op_kind": "3A",
        "declared_cost": "topological_slab_core_mc_neg_trivial_bulk_plus_1_tadpole_relation",
        "mc": -0.35,
        "y": 0.10,
        "a_f": -0.90,  # m(s) = -0.35 + 0.10 s + 0.90 s^2 (note formula m = mc + y s - a_f s^2)
        "xBc": 0.2025,
        "b_mode": "tadpole_cal",
        "d_add": 0.05,
        "s_max": 1.5,
        "n_scan": 17,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C3_Diag_TwoCross_R2",
        "tier": "DIAGNOSTIC_DEFORMATION",
        "op_kind": "R2",
        "declared_cost": "higher_derivative_O_p4_wilson_R2_plus_nonlinear_yukawa_plus_1_tadpole",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.60,
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.02,
        "s_max": 2.0,
        "n_scan": 21,
        "f_charged": 1.0,
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C4_Relax_NeutralPlusCharged",
        "tier": "PRICED_RELAXATION",
        "op_kind": "3A",
        "declared_cost": "charged_fraction_f_sweep_with_inert_neutral_gravity_sector",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.60,
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.02,
        "s_max": 2.0,
        "n_scan": 21,
        "f_charged": 0.05,
        "f_sweep": [0.02, 0.05, 0.10, 0.25],
        "k_bare": 0.0,
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
    {
        "id": "C5_Relax_TreeKineticOrderField",
        "tier": "PRICED_RELAXATION",
        "op_kind": "3A",
        "declared_cost": "explicit_tree_level_sigma_hopping_K_bare_on_same_RGG_links",
        "mc": 0.35,
        "y": 0.05,
        "a_f": 1.60,
        "xBc": 0.25,
        "b_mode": "tadpole_cal",
        "d_add": 0.02,
        "s_max": 2.0,
        "n_scan": 21,
        "f_charged": 1.0,
        "k_bare": 0.50,
        "k_bare_sweep": [0.0, 0.50, 2.00],
        "r_W": RW_STD,
        "two_face_target": True,
        "expected_outcome": "TESTED_EMPIRICALLY",
    },
]

OPEN_SEAMS: list[dict[str, str]] = [
    {
        "id": "P57B_Delaunay_Compact_U1",
        "status": "DEFERRED_UNTIL_P57A_SURVIVOR",
        "summary": "Periodic oriented 5D Delaunay simplicial complex compact-U(1) Monte Carlo, homogeneous multiplicity window n_c(core) < n < min(n_c(-), n_c(+)), connected gauge feedback -Cov(S_,i, S_,j) into (V, K, F), and inhomogeneous film transverse correlator Delta_ab(q).",
    },
    {
        "id": "S02_Fermion_Phase_and_Anomaly",
        "status": "OPEN",
        "summary": "Parity-even spectral actions (Tr log(H^H H) and K_0(sqrt Q)) are phase-blind; odd-dimensional determinant phase, anomaly inflow, and real-time unitarity remain open.",
    },
    {
        "id": "E01_Static_Flatness_Selection",
        "status": "OPEN",
        "summary": "Absolute vacuum zero V_J(0) = 0 and tension-vacuum matching (Eq. 2) remain equilibrium/flatness selection conditions.",
    },
    {
        "id": "E06-2_Dynamical_Two_Body_0PN",
        "status": "PARKED",
        "summary": "Live 4+1D dynamical two-body Newtonian (0PN) free fall and Millikan hover on the warped asymmetric slab remain parked pending discrete-grain unification.",
    },
    {
        "id": "S03_Open_Pillar_Q",
        "status": "PARKED",
        "summary": "Microscopic origin of discrete single-packet clicks and Bell/GHZ correlations remains cleanly parked.",
    },
]


# ==============================================================================
# UTILITY, CANONICALIZATION & PROVENANCE HELPERS
# ==============================================================================


def _is_real_num(x: Any) -> bool:
    return (type(x) is int or type(x) is float) and math.isfinite(float(x)) and abs(float(x)) <= _MAX_SAFE_FLOAT


def _file_sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def _strip_runtime(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _strip_runtime(v) for k, v in obj.items() if k != "runtime_s"}
    if isinstance(obj, list):
        return [_strip_runtime(v) for v in obj]
    return obj


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _compute_payload_sha256(doc: dict[str, Any]) -> str:
    core = {
        "probe_id": doc["probe_id"],
        "modules": _strip_runtime(doc["modules"]),
        "open_seams": doc["open_seams"],
    }
    return hashlib.sha256(_canonical_json_bytes(core)).hexdigest()


def _compute_envelope_digest(doc: dict[str, Any]) -> str:
    env = {
        "probe_id": doc["probe_id"],
        "run_valid": doc["run_valid"],
        "payload_sha256": doc["payload_sha256"],
        "provenance": doc["provenance"],
    }
    return hashlib.sha256(_canonical_json_bytes(env)).hexdigest()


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


def _check_upstream_pins() -> dict[str, Any]:
    missing = [str(p) for p in (PROBE54_JSON, PROBE56_JSON) if not p.is_file()]
    if missing:
        return {"verified": False, "missing": missing}
    s54 = _file_sha256(PROBE54_JSON)
    j54 = json.loads(PROBE54_JSON.read_text(encoding="utf-8"))
    p54_pay = str(j54.get("payload_sha256", ""))
    p54_ok = bool(j54.get("run_valid") is True)

    s56 = _file_sha256(PROBE56_JSON)
    j56 = json.loads(PROBE56_JSON.read_text(encoding="utf-8"))
    p56_pay = str(j56.get("payload_sha256", ""))
    p56_ok = bool(j56.get("run_valid") is True)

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

    verified = bool(
        s54 == PROBE54_JSON_SHA256
        and p54_pay == PROBE54_PAYLOAD_SHA256
        and p54_ok
        and s56 == PROBE56_JSON_SHA256
        and p56_pay == PROBE56_PAYLOAD_SHA256
        and p56_ok
    )
    return {
        "verified": verified,
        "probe54_json_sha256": s54,
        "probe54_payload_sha256": p54_pay,
        "probe54_run_valid": p54_ok,
        "probe56_json_sha256": s56,
        "probe56_payload_sha256": p56_pay,
        "probe56_run_valid": p56_ok,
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
            "d_I_sq_cap_ref": 3.0 * H_ref * k_sum_ref,
            "d_I_cap_ref": math.sqrt(3.0 * H_ref * k_sum_ref),
        },
    }


# ==============================================================================
# P57A_1: SEVEN EXACT SYMPY & SYNTHETIC PREFLIGHT PROOFS (T1 - T7)
# ==============================================================================


def run_p57a_1_symbolic(cont_ref: dict[str, float]) -> dict[str, Any]:
    t0 = time.perf_counter()
    proofs: dict[str, Any] = {}

    # --------------------------------------------------------------------------
    # T1: Cauchy-Schwarz excursion bound Eq. (1), tension-vacuum bound Eq. (2),
    #     and exact 5D TT shear Ricci normalization H_tt = M_5^3 q^2
    # --------------------------------------------------------------------------
    M_s, kM_s, kP_s, W_s, d_s, B_s, J_s, r_s = sp.symbols(
        "M k_m k_p W delta B_star J_star r", real=True, positive=True
    )
    # Einstein-scalar: A'' = -chi'^2 / (3 M) => int chi'^2 dw = -3 M [A'(+inf) - A'(-inf)] = 3 M (k_- + k_+)
    int_chip2 = 3 * M_s * (kM_s + kP_s)
    ell_s_sym = 2 / (kM_s + kP_s)
    # Cauchy-Schwarz: (int_I |chi'| dw)^2 <= W * int_I chi'^2 dw <= W * 3 M (k_- + k_+)
    dI_sq_cap = sp.simplify(W_s * int_chip2 / M_s)
    dI_sq_cap_ells = sp.simplify(6 * W_s / ell_s_sym)
    t1_cs_ok = sp.simplify(dI_sq_cap - dI_sq_cap_ells) == 0

    # Secondary TV(ln F) bound when K_J >= 0: K_E/M >= (4/3)(d ln F / d sig)^2
    # => (2/sqrt(3)) TV_I(ln F) <= sqrt(3 W (k_- + k_+)) => TV_I(ln F) <= (3/2) sqrt(W (k_- + k_+))
    tv_ratio = sp.simplify(sp.sqrt(3) / 2 * sp.sqrt(3 * W_s * (kM_s + kP_s)) - sp.Rational(3, 2) * sp.sqrt(W_s * (kM_s + kP_s)))
    t1_tv_ok = tv_ratio == 0

    # Eq. (2): 3 M (k_- + k_+) <= sqrt(M) * delta * sqrt(2 (B_* + J_*))
    # With k_max = sqrt(J_*/(6 M)) and k_- + k_+ = (1 + r) k_max:
    # 9 M^2 (1+r)^2 (J_*/(6 M)) <= M delta^2 * 2 (B_* + J_*) => J_*/(B_* + J_*) <= 4 delta^2 / [3 (1+r)^2]
    lhs_eq2 = sp.simplify(9 * M_s ** 2 * (1 + r_s) ** 2 * (J_s / (6 * M_s)) / (2 * M_s * (B_s + J_s)))
    rhs_eq2 = sp.simplify(lhs_eq2 / (J_s / (B_s + J_s)))
    bound_eq2 = sp.simplify(d_s ** 2 / rhs_eq2)
    t1_eq2_ok = sp.simplify(bound_eq2 - 4 * d_s ** 2 / (3 * (1 + r_s) ** 2)) == 0

    # Direct 5D metric -> Christoffel -> Ricci derivation for TT shear metric:
    # ds^2 = dx0^2 + e^{2 eps cos(q z)} dx1^2 + e^{-2 eps cos(q z)} dx2^2 + dx3^2 + dz^2
    z_s, ep_s = sp.symbols("z eps", real=True)
    q_s = sp.Symbol("q", positive=True)
    al = ep_s * sp.cos(q_s * z_s)
    g5_diag = [sp.Integer(1), sp.exp(2 * al), sp.exp(-2 * al), sp.Integer(1), sp.Integer(1)]
    g5_inv = [1 / g for g in g5_diag]
    # Diagonal metric depending only on z = coord 4:
    # Gamma^4_{aa} = -1/2 g_{aa}' , Gamma^a_{a4} = +1/2 g_{aa}' / g_{aa}
    # R = sum_a (-g_{aa}''/g_{aa} + (1/2)(g_{aa}'/g_{aa})^2) - (1/2) (sum_a g_{aa}'/g_{aa})^2 + ...
    # Compute exact Ricci scalar from Christoffel symbols directly:
    coords = sp.symbols("x0 x1 x2 x3 z", real=True)
    # Replace z_s with coords[4]
    g_m = [sp.Integer(1), sp.exp(2 * ep_s * sp.cos(q_s * coords[4])), sp.exp(-2 * ep_s * sp.cos(q_s * coords[4])), sp.Integer(1), sp.Integer(1)]
    g_inv_m = [1 / x for x in g_m]
    Gamma = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for lam in range(5):
        for mu in range(5):
            for nu in range(5):
                val = sp.Integer(0)
                if mu == nu:
                    val -= sp.diff(g_m[mu], coords[lam])
                if lam == mu:
                    val += sp.diff(g_m[lam], coords[nu])
                if lam == nu:
                    val += sp.diff(g_m[lam], coords[mu])
                Gamma[lam][mu][nu] = sp.simplify(sp.Rational(1, 2) * g_inv_m[lam] * val)
    Ricci_s = sp.Integer(0)
    for mu in range(5):
        R_mm = sp.Integer(0)
        for lam in range(5):
            R_mm += sp.diff(Gamma[lam][mu][mu], coords[lam]) - sp.diff(Gamma[lam][mu][lam], coords[mu])
            for sig in range(5):
                R_mm += Gamma[lam][lam][sig] * Gamma[sig][mu][mu] - Gamma[lam][mu][sig] * Gamma[sig][lam][mu]
        Ricci_s += g_inv_m[mu] * R_mm
    Ricci_s = sp.simplify(Ricci_s)
    # For Euclidean EH action S_EH = -(M_5^3 / 2) int sqrt(g) R d^5x, sqrt(g) = 1:
    # Average over one period of cos^2(q z) = 1/2, sin^2(q z) = 1/2:
    # S_EH / V = -(M_5^3 / 2) * <R> = +(M_5^3 / 2) * 2 eps^2 q^2 * (1/2) = +(1/2) M_5^3 eps^2 q^2
    # => d^2 (S_EH / V) / d eps^2 = +M_5^3 q^2.
    r_series = sp.series(Ricci_s, ep_s, 0, 3).removeO()
    r_coeff_ep2 = sp.simplify(r_series.coeff(ep_s, 2))
    r_avg_ep2 = sp.simplify(sp.integrate(r_coeff_ep2, (coords[4], 0, 2 * sp.pi / q_s)) * q_s / (2 * sp.pi))
    htt_coeff = sp.simplify(-M_s * r_avg_ep2)  # d^2/deps^2 [-(M/2) <R>] = -M <r_coeff_ep2>
    t1_htt_ok = sp.simplify(htt_coeff - M_s * q_s ** 2) == 0

    # Exact Chebyshev-10 half-interval and full-interval moment checks (fixes R2-C1 orientation)
    cheb_wh1_moment_err = abs(float(np.dot(CHEB_WH1, CHEB_S)) - 0.125)
    cheb_wh2_moment_err = abs(float(np.dot(CHEB_WH2, CHEB_S)) - 0.375)
    cheb_wf_moment_err = abs(float(np.dot(CHEB_WF, CHEB_S)) - 0.5)

    # Independent numerical verification of Chebyshev-10 spectral TT geodesic BVP solver (10 Picard iters)
    # against scipy.integrate.solve_bvp + exact path-ordered matrix spin transport (scipy.integrate.solve_ivp)
    # across horizontal, oblique-x1 (R2-C1 link), and mixed-direction oblique links through the complete 4x4
    # Dirac block B_ij = U_h1 E_mid U_h2 and weighted kernel exp(-d^2/(2 ell^2)) B_ij second derivatives.
    q_chk = 0.5 * math.pi
    gen_z_chk = [GAM5[k] @ GAM5[4] for k in range(4)]

    def _spin_exp_1link(a1_v: float, a2_v: float) -> np.ndarray:
        na_v = math.hypot(a1_v, a2_v)
        sc_v = float(np.sinc(na_v / math.pi))
        return math.cos(na_v) * I4 + (sc_v * a1_v) * gen_z_chk[1] + (sc_v * a2_v) * gen_z_chk[2]

    def _eval_link_exact_bvp_ivp(zi_v: float, dz_v: float, dx1_v: float, dx2_v: float, ep_v: float) -> tuple[float, np.ndarray, float]:
        if abs(ep_v) < 1e-15:
            return (
                dx1_v * dx1_v + dx2_v * dx2_v + dz_v * dz_v,
                dx1_v * GAM5[1] + dx2_v * GAM5[2] + dz_v * GAM5[4],
                0.0,
            )
        p1_b = dx1_v
        p2_b = dx2_v
        sol_b = None
        for _ in range(12):
            def _ode(s_arg, y_arg, p1v=p1_b, p2v=p2_b):
                zv, zpv = y_arg
                al1v = ep_v * np.cos(q_chk * zv)
                alp1v = -ep_v * q_chk * np.sin(q_chk * zv)
                return np.vstack([zpv, alp1v * (np.exp(-2.0 * al1v) * (p1v * p1v) - np.exp(2.0 * al1v) * (p2v * p2v))])
            def _bc(ya, yb):
                return np.array([ya[0] - zi_v, yb[0] - (zi_v + dz_v)])
            s_init = np.linspace(0.0, 1.0, 41)
            sol_b = spi.solve_bvp(_ode, _bc, s_init, np.vstack([zi_v + dz_v * s_init, np.full(41, dz_v)]), tol=1e-13)
            i1_b, _ = spi.quad(lambda s_u: math.exp(-2.0 * ep_v * math.cos(q_chk * float(sol_b.sol(s_u)[0]))), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
            i2_b, _ = spi.quad(lambda s_u: math.exp(+2.0 * ep_v * math.cos(q_chk * float(sol_b.sol(s_u)[0]))), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
            p1_b = dx1_v / i1_b
            p2_b = dx2_v / i2_b
        zp2_b, _ = spi.quad(lambda s_u: float(sol_b.sol(s_u)[1]) ** 2, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        d2_b = dx1_v * p1_b + dx2_v * p2_b + zp2_b
        zm_b = float(sol_b.sol(0.5)[0])
        zpm_b = float(sol_b.sol(0.5)[1])
        E_b = (math.exp(-ep_v * math.cos(q_chk * zm_b)) * p1_b) * GAM5[1] + (math.exp(+ep_v * math.cos(q_chk * zm_b)) * p2_b) * GAM5[2] + zpm_b * GAM5[4]

        def _omega_fn(s_u: float) -> np.ndarray:
            zv = float(sol_b.sol(s_u)[0])
            al1v = ep_v * math.cos(q_chk * zv)
            alp1v = -ep_v * q_chk * math.sin(q_chk * zv)
            return 0.5 * p1_b * alp1v * math.exp(-al1v) * gen_z_chk[1] + 0.5 * p2_b * (-alp1v) * math.exp(+al1v) * gen_z_chk[2]

        def _rhs_u(s_u: float, y_u: np.ndarray) -> np.ndarray:
            return (y_u.reshape(4, 4) @ _omega_fn(s_u)).reshape(-1)

        u1_b = spi.solve_ivp(_rhs_u, (0.0, 0.5), I4.reshape(-1), rtol=1e-13, atol=1e-13).y[:, -1].reshape(4, 4)
        u2_b = spi.solve_ivp(_rhs_u, (0.5, 1.0), I4.reshape(-1), rtol=1e-13, atol=1e-13).y[:, -1].reshape(4, 4)
        a1_h1_b, _ = spi.quad(
            lambda s_u: 0.5 * p1_b * (-ep_v * q_chk * math.sin(q_chk * float(sol_b.sol(s_u)[0]))) * math.exp(-ep_v * math.cos(q_chk * float(sol_b.sol(s_u)[0]))),
            0.0,
            0.5,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        return float(d2_b), u1_b @ E_b @ u2_b, float(a1_h1_b)

    def _eval_link_cheb10(zi_v: float, dz_v: float, dx1_v: float, dx2_v: float, ep_v: float) -> tuple[float, np.ndarray, float, float]:
        if abs(ep_v) < 1e-15:
            return (
                dx1_v * dx1_v + dx2_v * dx2_v + dz_v * dz_v,
                dx1_v * GAM5[1] + dx2_v * GAM5[2] + dz_v * GAM5[4],
                0.0,
                0.0,
            )
        z0_c = zi_v + dz_v * CHEB_S
        z_c = z0_c.copy()
        pic_res = 0.0
        for _ in range(10):
            al1_c = ep_v * np.cos(q_chk * z_c)
            alp1_c = -ep_v * q_chk * np.sin(q_chk * z_c)
            i1_c = float(np.dot(CHEB_WF, np.exp(-2.0 * al1_c)))
            i2_c = float(np.dot(CHEB_WF, np.exp(+2.0 * al1_c)))
            p1_c = dx1_v / i1_c
            p2_c = dx2_v / i2_c
            z_new = z0_c + CHEB_G @ (alp1_c * (np.exp(-2.0 * al1_c) * (p1_c * p1_c) - np.exp(+2.0 * al1_c) * (p2_c * p2_c)))
            pic_res = float(np.max(np.abs(z_new - z_c)))
            z_c = z_new
        al1_c = ep_v * np.cos(q_chk * z_c)
        alp1_c = -ep_v * q_chk * np.sin(q_chk * z_c)
        i1_c = float(np.dot(CHEB_WF, np.exp(-2.0 * al1_c)))
        i2_c = float(np.dot(CHEB_WF, np.exp(+2.0 * al1_c)))
        p1_c = dx1_v / i1_c
        p2_c = dx2_v / i2_c
        zp_c = CHEB_DS @ z_c
        d2_c = dx1_v * p1_c + dx2_v * p2_c + float(np.dot(CHEB_WF, zp_c * zp_c))
        E_c = (math.exp(-al1_c[CHEB_MID]) * p1_c) * GAM5[1] + (math.exp(+al1_c[CHEB_MID]) * p2_c) * GAM5[2] + zp_c[CHEB_MID] * GAM5[4]
        w1_c = alp1_c * np.exp(-al1_c)
        w2_c = (-alp1_c) * np.exp(+al1_c)
        a1_h1_c = 0.5 * p1_c * float(np.dot(CHEB_WH1, w1_c))
        a2_h1_c = 0.5 * p2_c * float(np.dot(CHEB_WH1, w2_c))
        a1_h2_c = 0.5 * p1_c * float(np.dot(CHEB_WH2, w1_c))
        a2_h2_c = 0.5 * p2_c * float(np.dot(CHEB_WH2, w2_c))
        return float(d2_c), _spin_exp_1link(a1_h1_c, a2_h1_c) @ E_c @ _spin_exp_1link(a1_h2_c, a2_h2_c), float(a1_h1_c), pic_res

    picard10_max_res = 0.0
    horiz_dist_err_ep2 = 0.0
    horiz_dirac_d2_err = 0.0
    obx1_dist_err_ep2 = 0.0
    obx1_spin_err_ep2 = 0.0
    obx1_dirac_d2_err = 0.0
    obx1_kernel_d2_err = 0.0
    obmix_dist_err_ep2 = 0.0
    obmix_dirac_errs: dict[float, float] = {}
    for link_tag, (zi_v, dz_v, dx1_v, dx2_v) in (
        ("horiz", (0.5, 0.0, 1.0, 0.0)),
        ("oblique_x1", (0.0, 1.0, 1.0, 0.0)),
        ("oblique_mix", (0.0, 1.0, 1.0, 0.5)),
    ):
        d20_e, B0_e, _ = _eval_link_exact_bvp_ivp(zi_v, dz_v, dx1_v, dx2_v, 0.0)
        d20_c, B0_c, _, _ = _eval_link_cheb10(zi_v, dz_v, dx1_v, dx2_v, 0.0)
        K0_e = math.exp(-d20_e / (2.0 * ELL_GRAPH * ELL_GRAPH)) * B0_e
        K0_c = math.exp(-d20_c / (2.0 * ELL_GRAPH * ELL_GRAPH)) * B0_c
        for ep_chk in (0.04, 0.02, 0.01):
            d2p_e, Bp_e, a1p_e = _eval_link_exact_bvp_ivp(zi_v, dz_v, dx1_v, dx2_v, +ep_chk)
            d2m_e, Bm_e, _ = _eval_link_exact_bvp_ivp(zi_v, dz_v, dx1_v, dx2_v, -ep_chk)
            d2p_c, Bp_c, a1p_c, pr_p = _eval_link_cheb10(zi_v, dz_v, dx1_v, dx2_v, +ep_chk)
            d2m_c, Bm_c, _, pr_m = _eval_link_cheb10(zi_v, dz_v, dx1_v, dx2_v, -ep_chk)
            picard10_max_res = max(picard10_max_res, pr_p, pr_m)
            d2_err_ep2 = abs(d2p_c - d2p_e) / (ep_chk * ep_chk)
            a1_err_ep2 = abs(a1p_c - a1p_e) / (ep_chk * ep_chk)
            ddB_err = float(np.max(np.abs(((Bp_c + Bm_c - 2.0 * B0_c) - (Bp_e + Bm_e - 2.0 * B0_e)) / (ep_chk * ep_chk))))
            Kp_e = math.exp(-d2p_e / (2.0 * ELL_GRAPH * ELL_GRAPH)) * Bp_e
            Km_e = math.exp(-d2m_e / (2.0 * ELL_GRAPH * ELL_GRAPH)) * Bm_e
            Kp_c = math.exp(-d2p_c / (2.0 * ELL_GRAPH * ELL_GRAPH)) * Bp_c
            Km_c = math.exp(-d2m_c / (2.0 * ELL_GRAPH * ELL_GRAPH)) * Bm_c
            ddK_err = float(np.max(np.abs(((Kp_c + Km_c - 2.0 * K0_c) - (Kp_e + Km_e - 2.0 * K0_e)) / (ep_chk * ep_chk))))
            if link_tag == "horiz":
                horiz_dist_err_ep2 = max(horiz_dist_err_ep2, d2_err_ep2)
                horiz_dirac_d2_err = max(horiz_dirac_d2_err, ddB_err)
            elif link_tag == "oblique_x1":
                obx1_dist_err_ep2 = max(obx1_dist_err_ep2, d2_err_ep2)
                obx1_spin_err_ep2 = max(obx1_spin_err_ep2, a1_err_ep2)
                obx1_dirac_d2_err = max(obx1_dirac_d2_err, ddB_err)
                obx1_kernel_d2_err = max(obx1_kernel_d2_err, ddK_err)
            else:
                obmix_dist_err_ep2 = max(obmix_dist_err_ep2, d2_err_ep2)
                obmix_dirac_errs[ep_chk] = ddB_err

    obmix_magnus_ratio = float(obmix_dirac_errs[0.04] / max(obmix_dirac_errs[0.02], 1e-30))
    t1_bvp_ok = bool(
        cheb_wh1_moment_err < 1e-12
        and cheb_wh2_moment_err < 1e-12
        and cheb_wf_moment_err < 1e-12
        and picard10_max_res < 1e-12
        and horiz_dist_err_ep2 < 1e-6
        and horiz_dirac_d2_err < 1e-6
        and obx1_dist_err_ep2 < 1e-6
        and obx1_spin_err_ep2 < 1e-6
        and obx1_dirac_d2_err < 1e-6
        and obx1_kernel_d2_err < 1e-6
        and obmix_dist_err_ep2 < 1e-6
        and obmix_dirac_errs[0.04] < 2e-5
        and obmix_dirac_errs[0.01] < 1e-6
        and 3.9 < obmix_magnus_ratio < 4.1
    )

    proofs["T1_cauchy_schwarz_excursion_tension_and_htt"] = {
        "passed": bool(t1_cs_ok and t1_tv_ok and t1_eq2_ok and t1_htt_ok and t1_bvp_ok),
        "proof_type": "symbolic_identity_plus_bvp_ivp_numerical_verification",
        "hypotheses": "Proper Einstein-frame wall width W, positive canonical kinetic metric K_E > 0, positive F > 0, smooth TT shear metric; Magnus-1 half-link transport matches exact path-ordered ODE through O(eps^2) with O(eps^2) commutator residual in d^2 B/deps^2 on mixed links.",
        "dI_sq_cap": str(dI_sq_cap),
        "eq2_bound": str(bound_eq2),
        "ricci_tt_exact": str(Ricci_s),
        "htt_over_M_q2": str(sp.simplify(htt_coeff / (M_s * q_s ** 2))),
        "cheb_wh1_moment_err": float(cheb_wh1_moment_err),
        "cheb_wh2_moment_err": float(cheb_wh2_moment_err),
        "cheb_wf_moment_err": float(cheb_wf_moment_err),
        "picard10_max_res": float(picard10_max_res),
        "horiz_bvp_dist_err_over_eps2": float(horiz_dist_err_ep2),
        "horiz_bvp_dirac_d2_err": float(horiz_dirac_d2_err),
        "oblique_x1_bvp_dist_err_over_eps2": float(obx1_dist_err_ep2),
        "oblique_x1_bvp_spin_err_over_eps2": float(obx1_spin_err_ep2),
        "oblique_x1_bvp_dirac_d2_err": float(obx1_dirac_d2_err),
        "oblique_x1_bvp_kernel_d2_err": float(obx1_kernel_d2_err),
        "oblique_mix_bvp_dist_err_over_eps2": float(obmix_dist_err_ep2),
        "oblique_mix_bvp_dirac_d2_err_ep004": float(obmix_dirac_errs[0.04]),
        "oblique_mix_bvp_dirac_d2_err_ep001": float(obmix_dirac_errs[0.01]),
        "oblique_mix_magnus_eps2_ratio": float(obmix_magnus_ratio),
    }

    # --------------------------------------------------------------------------
    # T2: Matched common-mass continuum benchmark Eq. (3) & inert-neutral wall
    # --------------------------------------------------------------------------
    t_s = sp.symbols("t", positive=True)
    j3_sym = sp.sqrt(sp.pi) * sp.exp(-2 * t_s)
    j5_sym = (sp.Rational(1, 2) + t_s) * j3_sym
    metric_t = 2 * j3_sym / j5_sym + sp.Rational(4, 3) * (sp.diff(j5_sym, t_s) / j5_sym) ** 2
    p_s = 1 / (1 + 2 * t_s)
    sq_comp_res = sp.simplify(metric_t / 4 - sp.Rational(13, 16) - sp.Rational(4, 3) * (p_s - sp.Rational(5, 8)) ** 2)
    t2_sq_ok = sq_comp_res == 0

    # Independent numerical quadrature check of J_{3/2}(t^2) and J_{5/2}(t^2)
    quad_max_err = 0.0
    for tv in (0.25, 0.5, 0.5 + 0.5 * math.log(2.0)):
        for pwr, expr in ((1.5, j3_sym), (2.5, j5_sym)):
            val_q, _ = spi.quad(lambda s: (s ** (-pwr)) * math.exp(-1.0 / s - s * tv * tv), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)
            val_ex = float(expr.subs(t_s, tv))
            quad_max_err = max(quad_max_err, abs(val_q - val_ex) / abs(val_ex))

    ratio_ref = cont_ref["ell_s_over_H_ref"]
    f_ratio_ref = cont_ref["F_ratio_ref"]
    max_tv_lnZ_ref = math.sqrt(96.0 / (13.0 * ratio_ref))
    min_sym_b_ref = math.exp(-0.5 * max_tv_lnZ_ref)
    max_ells_over_W_b_half = 96.0 / (13.0 * (2.0 * math.log(2.0)) ** 2)
    max_ells_over_W_half_gap = 96.0 / 13.0
    # Inert neutral fraction f: drop to b=0.5 on both sides at t_c=0.5 => p_c=0.5
    f_max_charged = 6.0 / (ratio_ref * 16.0 * 0.5 * (1.0 - math.sqrt(0.5)) ** 2)
    f_min_for_F_asym = 1.0 - 1.0 / f_ratio_ref
    t2_no_overlap_ok = f_max_charged < f_min_for_F_asym

    proofs["T2_common_mass_continuum_obstruction_and_neutral_split"] = {
        "passed": bool(t2_sq_ok and quad_max_err < 1e-11 and t2_no_overlap_ok),
        "proof_type": "symbolic_identity_plus_quadrature_and_reference_bound",
        "hypotheses": "Matched common-mass K_0 continuum heat-kernel benchmark; inert neutral split uses fixed Probe 54/56 reference ell_s/H and F-/F+.",
        "square_completion_residual": str(sq_comp_res),
        "quadrature_max_rel_err": float(quad_max_err),
        "max_ells_over_W_twofold_drop": float(max_ells_over_W_b_half),
        "max_tv_lnZ_at_ref_ratio": float(max_tv_lnZ_ref),
        "min_sym_Z_retention_at_ref_ratio": float(min_sym_b_ref),
        "max_ells_over_W_m_0p5_to_0p25_twice": float(max_ells_over_W_half_gap),
        "inert_neutral_f_max_for_b0p5": float(f_max_charged),
        "inert_neutral_f_min_for_F_ratio": float(f_min_for_F_asym),
        "neutral_window_empty": bool(t2_no_overlap_ok),
    }

    # --------------------------------------------------------------------------
    # T3: One-curve contact interval Eq. (4), paired affine elimination, & 3A sign
    # --------------------------------------------------------------------------
    D_nc, R_nc = sp.symbols("D_nc R_nc", commutative=False)
    m_s, mc_s = sp.symbols("m m_c", real=True)
    # D^H = -D, R^H = +R => Q(m) = (-D + R + m)(D + R + m)
    q_m = sp.expand((-D_nc + R_nc + m_s) * (D_nc + R_nc + m_s))
    q_mc = sp.expand((-D_nc + R_nc + mc_s) * (D_nc + R_nc + mc_s))
    diff_3a = sp.expand(q_m - q_mc - (m_s - mc_s) * (2 * R_nc + (m_s + mc_s)))
    diff_pm = sp.expand(q_m - q_m.subs(m_s, -m_s) - 4 * m_s * R_nc)
    # Paired affine concavity test for phi(x) = ln(x) on positive x0, a, b, s:
    x0_s, a_p, b_p, s_p = sp.symbols("x0 a_p b_p s_p", positive=True)
    h_aff = (sp.log(x0_s + b_p * s_p ** 2) - sp.log(x0_s + a_p * s_p ** 2)) / s_p ** 2
    h0_aff = sp.limit(h_aff, s_p, 0)
    dh_aff_ds = sp.simplify(sp.diff(h_aff, s_p))
    # For b_p > a_p, integrand 1/(x0 + v s^2) decreases strictly in s => h_aff < h0_aff.
    # Check symbolically via integral representation derivative: d/ds int_a^b 1/(x0 + v s^2) dv < 0
    v_s = sp.symbols("v_s", positive=True)
    d_integrand = sp.simplify(sp.diff(1 / (x0_s + v_s * s_p ** 2), s_p))
    t3_ok = bool(
        diff_3a == 0
        and diff_pm == 0
        and sp.simplify(h0_aff - (b_p - a_p) / x0_s) == 0
        and sp.simplify(d_integrand + 2 * v_s * s_p / (x0_s + v_s * s_p ** 2) ** 2) == 0
    )
    proofs["T3_contact_interval_paired_affine_and_3a_wilson_sign"] = {
        "passed": t3_ok,
        "proof_type": "symbolic_identity_noncommutative_and_concavity",
        "hypotheses": "Noncommuting D^H=-D, R^H=R; paired affine ramp concavity shown explicitly for log and extends to any strictly increasing concave regulator phi.",
        "q_m_minus_q_mc_res": str(diff_3a),
        "q_plus_minus_q_minus_res": str(diff_pm),
        "paired_affine_h0": str(h0_aff),
        "paired_affine_integrand_deriv": str(d_integrand),
    }

    # --------------------------------------------------------------------------
    # T4: Diagonal cancellation in Pi(q)-Pi(0), zero core K_E(0), tadpole, & 2x2 div-diff
    # --------------------------------------------------------------------------
    th1, th2, g11, g12, g22 = sp.symbols("th1 th2 g11 g12 g22", real=True)
    c_vec = sp.Matrix([sp.cos(th1), sp.cos(th2)])
    s_vec = sp.Matrix([sp.sin(th1), sp.sin(th2)])
    o_vec = sp.Matrix([1, 1])
    G_mat = sp.Matrix([[g11, g12], [g12, g22]])
    pi_diff = sp.trigsimp((c_vec.T * G_mat * c_vec + s_vec.T * G_mat * s_vec - o_vec.T * G_mat * o_vec)[0])
    pi_target = 2 * g12 * (sp.cos(th1 - th2) - 1)
    t4_diag_ok = sp.trigsimp(pi_diff - pi_target) == 0

    # Exact 2x2 Hermitian divided-difference check for Tr log(A(eps)) at eps = 0:
    lam1, lam2, a11, a22, ar, ai, b11, b22 = sp.symbols("lam1 lam2 a11 a22 ar ai b11 b22", real=True)
    lam1_p, lam2_p = sp.symbols("lam1_p lam2_p", positive=True)
    A0 = sp.diag(lam1_p, lam2_p)
    A1 = sp.Matrix([[a11, ar + sp.I * ai], [ar - sp.I * ai, a22]])
    A2 = sp.Matrix([[b11, 0], [0, b22]])
    A_ep = A0 + ep_s * A1 + sp.Rational(1, 2) * ep_s ** 2 * A2
    d2_trlog = sp.simplify(sp.diff(sp.log(A_ep.det()), ep_s, 2).subs(ep_s, 0))
    # Divided difference for phi(x)=log(x): phi'(x)=1/x, phi'^[1](x,y) = (1/x - 1/y)/(x-y) = -1/(x y)
    dd_formula = (
        b11 / lam1_p
        + b22 / lam2_p
        - (a11 ** 2) / (lam1_p ** 2)
        - (a22 ** 2) / (lam2_p ** 2)
        - 2 * (ar ** 2 + ai ** 2) / (lam1_p * lam2_p)
    )
    t4_dd_ok = sp.simplify(d2_trlog - dd_formula) == 0
    proofs["T4_diag_cancellation_zero_core_stiffness_and_divdiff"] = {
        "passed": bool(t4_diag_ok and t4_dd_ok),
        "proof_type": "symbolic_identity",
        "hypotheses": "Local even mass slots without an independent tree-level hopping kinetic rule give K_J(0)=K_E(0)=0.",
        "pi_diff_2site": str(pi_diff),
        "divdiff_2x2_res": str(sp.simplify(d2_trlog - dd_formula)),
    }

    # --------------------------------------------------------------------------
    # T5: Nonuniform 3A expansion, homotopy no-go, repaired/literal 3B, & 1D chain
    # --------------------------------------------------------------------------
    M_nc = sp.symbols("M_nc", commutative=False)  # Hermitian M_nc^H = M_nc
    q_nonunif = sp.expand((-D_nc + R_nc + M_nc) * (D_nc + R_nc + M_nc))
    q_target = sp.expand(
        -D_nc ** 2 + R_nc ** 2 + (R_nc * D_nc - D_nc * R_nc)
        + M_nc ** 2 + (R_nc * M_nc + M_nc * R_nc) + (M_nc * D_nc - D_nc * M_nc)
    )
    t5_nonunif_ok = sp.expand(q_nonunif - q_target) == 0

    # Contracting homotopy for H_s = s H_0 + m B with B^H B = 1, B^H H_0 + H_0^H B = 0:
    H0_nc, H0d_nc, B_nc, Bd_nc = sp.symbols("H0 H0d B Bd", commutative=False)
    s_h = sp.symbols("s_h", real=True)
    hs_sq = sp.expand((s_h * H0d_nc + m_s * Bd_nc) * (s_h * H0_nc + m_s * B_nc))
    # Substitute B^H B -> 1 and B^H H_0 -> -H_0^H B
    hs_red = sp.expand(hs_sq.subs(Bd_nc * B_nc, 1).subs(Bd_nc * H0_nc, -H0d_nc * B_nc))
    t5_homo_ok = sp.expand(hs_red - (s_h ** 2 * H0d_nc * H0_nc + m_s ** 2)) == 0

    # Literal 3B spectrum check: A = i k sigma_x + r sigma_z + m sigma_y
    k_s, r_w_s = sp.symbols("k_s r_w_s", real=True, positive=True)
    A_lit = sp.I * k_s * sp.Matrix([[0, 1], [1, 0]]) + r_w_s * sp.Matrix([[1, 0], [0, -1]]) + m_s * sp.Matrix([[0, -sp.I], [sp.I, 0]])
    eigs_lit = sorted((A_lit.H * A_lit).eigenvals().keys(), key=lambda ex: float(ex.subs({k_s: 0.8, r_w_s: 0.6, m_s: 0.5})))
    t5_lit_ok = (
        sp.simplify(eigs_lit[0] - (k_s - sp.sqrt(r_w_s ** 2 + m_s ** 2)) ** 2) == 0
        and sp.simplify(eigs_lit[1] - (k_s + sp.sqrt(r_w_s ** 2 + m_s ** 2)) ** 2) == 0
    )

    # 1D periodic chain control (N = 32, 64, 128, m = 0.5): 3A vs R_2 vs repaired 3B
    chain_rows: list[dict[str, Any]] = []
    m_ch = 0.5
    for n_ch in (32, 64, 128):
        eye_c = np.eye(n_ch)
        sh = np.roll(eye_c, -1, axis=0)
        Dc = 0.5 * (sh - sh.T)
        Rc = eye_c - 0.5 * (sh + sh.T)
        Mc = np.diag(np.where(np.arange(n_ch) < n_ch // 2, m_ch, -m_ch))
        h3b = np.kron(np.eye(2), Dc) + np.kron(np.diag([1.0, -1.0]), Rc) + np.kron(np.array([[0.0, 1.0], [1.0, 0.0]]), Mc)
        s3a = float(sla.svdvals(Dc + Rc + Mc)[-1])
        sr2 = float(sla.svdvals(Dc + Rc @ Rc + Mc)[-1])
        s3b = float(sla.svdvals(h3b)[-1])
        chain_rows.append({"N": n_ch, "min_sv_3A": s3a, "min_sv_R2": sr2, "min_sv_repaired3B": s3b})
    gap_3b_exact = math.sqrt(1.0 + m_ch * m_ch) - 1.0
    t5_chain_ok = (
        chain_rows[-1]["min_sv_3A"] < 1e-10
        and chain_rows[-1]["min_sv_R2"] < 1e-12
        and abs(chain_rows[-1]["min_sv_repaired3B"] - gap_3b_exact) < 1e-12
    )
    proofs["T5_nonuniform_3a_homotopy_nogo_and_1d_chain"] = {
        "passed": bool(t5_nonunif_ok and t5_homo_ok and t5_lit_ok and t5_chain_ok),
        "proof_type": "symbolic_identity_plus_1d_synthetic_control",
        "hypotheses": "Contracting homotopy holds under linear gapped B^H B=I, B^H H_0 + H_0^H B=0; 1D periodic chain control is preparation-specific (m=0.5).",
        "homotopy_reduced": str(hs_red),
        "repaired3B_exact_gap": float(gap_3b_exact),
        "chain_rows": chain_rows,
    }

    # --------------------------------------------------------------------------
    # T6: Warped finite-charge logarithmic leakage & Proca/Higgs zero-mode kill
    # --------------------------------------------------------------------------
    leak_rows: list[dict[str, float]] = []
    for xv in (1e-4, 1e-6, 1e-8):
        exact_v = float(sps.kve(0, xv) / (xv * sps.kve(1, xv)))
        asym_v = math.log(2.0 / xv) - float(np.euler_gamma)
        rel_e = abs(exact_v / asym_v - 1.0)
        leak_rows.append({"q_over_k": xv, "exact": exact_v, "log_asym": asym_v, "rel_err": rel_e})
    # SymPy check of Proca/Higgs energy identity: integration by parts of -(e^{2A} W psi')' + e^{2A} W m_A^2 psi = 0
    w_s = sp.symbols("w_s", real=True)
    A_fn = sp.Function("A")(w_s)
    W_fn = sp.Function("W")(w_s)
    mA_fn = sp.Function("mA")(w_s)
    psi_fn = sp.Function("psi")(w_s)
    eom_proca = -sp.diff(sp.exp(2 * A_fn) * W_fn * sp.diff(psi_fn, w_s), w_s) + sp.exp(2 * A_fn) * W_fn * mA_fn ** 2 * psi_fn
    ibp_diff = sp.simplify(
        psi_fn * eom_proca
        + sp.diff(sp.exp(2 * A_fn) * W_fn * psi_fn * sp.diff(psi_fn, w_s), w_s)
        - sp.exp(2 * A_fn) * W_fn * (sp.diff(psi_fn, w_s) ** 2 + mA_fn ** 2 * psi_fn ** 2)
    )
    t6_ok = bool(leak_rows[-1]["rel_err"] < 1e-12 and ibp_diff == 0)
    proofs["T6_warped_logarithmic_leakage_and_proca_higgs_kill"] = {
        "passed": t6_ok,
        "proof_type": "symbolic_ibp_identity_plus_asymptotic_sampling",
        "hypotheses": "Bessel ratio samples warped AdS5 Neumann asymptotic at small q/k; Proca IBP zero-mode exclusion assumes vanishing boundary term, W>0, m_A^2>=0, and a nontrivial region with m_A^2>0.",
        "leak_rows": leak_rows,
        "proca_ibp_residual": str(ibp_diff),
    }

    # --------------------------------------------------------------------------
    # T7: Optical quartic discriminator, simple-area obstruction, wave norms, & heat kernel
    # --------------------------------------------------------------------------
    # 4D isotropic simple-area orientation average (<Phi^4> = A^4(f^4 + f^2 g^2 + g^4)/15) AND
    # 5D isotropic simple-area orientation average via independent 5D Gaussian triangle edges u, v:
    # For u, v ~ N(0, I_5): B_01 = (u0 v1 - u1 v0)/2, B_23 = (u2 v3 - u3 v2)/2,
    # E[B_01^4] = 24/16 = 3/2, E[6 B_01^2 B_23^2] = 6*(2/4)*(2/4) = 3/2 => C_22/C_40 = +1, and
    # normalizing by E[(A_5D)^4] = E[(|u|^2 |v|^2 - (u.v)^2)^2] / 16 = 52.5 gives exact 5D fixed-area coeff 1/35.
    x_u, y_u, f_s, g_s, a_q, b_q = sp.symbols("x_u y_u f_s g_s a_q b_q", real=True)
    flux = ((f_s + g_s) * x_u + (f_s - g_s) * y_u) / 2
    moment4_4d = sp.expand(sp.integrate(sp.expand(flux ** 4), (x_u, -1, 1), (y_u, -1, 1)) / 4)
    moment4_4d_ok = sp.expand(moment4_4d - (f_s ** 4 + f_s ** 2 * g_s ** 2 + g_s ** 4) / 15) == 0
    # Exact 5D Grassmannian Gr(2, 5) fixed-area coefficient:
    # For an isotropic 2-plane spanned by orthonormal e1, e2 in R^5, the 5th-component squared norm is
    # r5^2 = e1_5^2 + e2_5^2 ~ Beta(1, 3/2) on [0, 1], so the 4D-projected area squared is (1 - r5^2) ~ Beta(3/2, 1).
    # Thus E[(1 - r5^2)^2] = (3/2 * 5/2) / (5/2 * 7/2) = 3/7, and (1/15) * (3/7) = 1/35 exactly.
    u_b = sp.Symbol("u_b", positive=True)
    # Beta(3/2, 1) density is (3/2) u^{1/2} on [0, 1]; E[u^2] = int_0^1 (3/2) u^{5/2} du = (3/2)/(7/2) = 3/7
    proj5_factor = sp.integrate(sp.Rational(3, 2) * u_b ** sp.Rational(5, 2), (u_b, 0, 1))
    moment4_5d = sp.expand(proj5_factor * moment4_4d)
    moment4_5d_ok = sp.expand(moment4_5d - (f_s ** 4 + f_s ** 2 * g_s ** 2 + g_s ** 4) / 35) == 0

    # Euclidean continuation of L = a(E^2 - B^2)^2 + b(E.B)^2 -> S_E^(4) = -a(f^2+g^2)^2 + b f^2 g^2
    se4 = sp.expand(-a_q * (f_s ** 2 + g_s ** 2) ** 2 + b_q * f_s ** 2 * g_s ** 2)
    c40_s = se4.coeff(f_s, 4)
    c04_s = se4.coeff(g_s, 4)
    c22_s = se4.coeff(f_s, 2).coeff(g_s, 2)
    sd_ray = sp.simplify(se4.subs(g_s, f_s))
    # Single-cone b = 4 a => C_22 = -2 C_40 and S_E(t, +-t) = 0
    t7_cone_ok = (
        sp.simplify(c40_s - c04_s) == 0
        and sp.simplify((c22_s + 2 * c40_s).subs(b_q, 4 * a_q)) == 0
        and sp.simplify(sd_ray.subs(b_q, 4 * a_q)) == 0
    )

    # Periodic wave normalization: F_01 = f cos(th0), F_23 = g cos(th2)
    th0, th2_s = sp.symbols("th0 th2_s", real=True)
    avg_c4 = sp.integrate(sp.cos(th0) ** 4, (th0, 0, 2 * sp.pi)) / (2 * sp.pi)
    avg_c2c2 = (
        sp.integrate(sp.cos(th0) ** 2, (th0, 0, 2 * sp.pi))
        * sp.integrate(sp.cos(th2_s) ** 2, (th2_s, 0, 2 * sp.pi))
        / (4 * sp.pi ** 2)
    )
    t7_wave_ok = avg_c4 == sp.Rational(3, 8) and avg_c2c2 == sp.Rational(1, 4)

    # Self-dual proper-time heat kernel: [x^4][a (x coth x)^2 - b (x / sinh x)^2] = (a - b) / 15
    hk4 = sp.simplify((a_q * (x_u * sp.coth(x_u)) ** 2 - b_q * (x_u / sp.sinh(x_u)) ** 2).series(x_u, 0, 6).removeO().coeff(x_u, 4))
    t7_hk_ok = sp.simplify(hk4 - (a_q - b_q) / 15) == 0

    proofs["T7_optical_quartic_discriminator_and_simple_area_obstruction"] = {
        "passed": bool(moment4_4d_ok and moment4_5d_ok and t7_cone_ok and t7_wave_ok and t7_hk_ok),
        "proof_type": "symbolic_identity",
        "hypotheses": "Local quartic Euler-Heisenberg expansion (q << m << 1/ell); isotropic simple-area fixed-area prefactor is 1/15 in 4D and 1/35 in 5D (C_22/C_40 = +1 in both).",
        "simple_area_moment4_4d": str(moment4_4d),
        "simple_area_moment4_5d": str(moment4_5d),
        "single_cone_c22_over_c40": -2,
        "simple_area_c22_over_c40": 1,
        "wave_norm_cos4": str(avg_c4),
        "wave_norm_cos2cos2": str(avg_c2c2),
        "self_dual_heat_kernel_x4": str(hk4),
    }

    return {
        "all_passed": all(v["passed"] for v in proofs.values()),
        "passed_count": sum(1 for v in proofs.values() if v["passed"]),
        "total_count": len(proofs),
        "proofs": proofs,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# 5D DISORDERED RGG OPERATORS (SHARED FLAT, PEIERLS U(1), & SPIN(5) TT SHEAR)
# ==============================================================================


def _reg_funcs(kind: str, a_cut: float):
    if kind == "log":
        return (
            lambda x: np.log(x),
            lambda x: 1.0 / x,
            lambda x: -1.0 / (x * x),
        )
    # phi(x) = -2 K_0(2 a sqrt(x))
    return (
        lambda x: -2.0 * sps.k0(2.0 * a_cut * np.sqrt(x)),
        lambda x: 2.0 * a_cut * sps.k1(2.0 * a_cut * np.sqrt(x)) / np.sqrt(x),
        lambda x: -2.0 * (a_cut * a_cut) * sps.kn(2, 2.0 * a_cut * np.sqrt(x)) / x,
    )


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
    ell: float,
    r_W: float,
    *,
    theta_phase: np.ndarray | None = None,
    twist_vec: np.ndarray | None = None,
) -> dict[str, Any]:
    """
    Build shared flat 5D RGG operators with identical U(1) Peierls phase (and optional
    periodic boundary twist) in L_sc, D_kin, R_1, and R_2.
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
    if theta_phase is not None:
        phase = phase + theta_phase
    if twist_vec is not None:
        # Periodic boundary twist exp(i sum_mu twist_mu * n_wrap_mu)
        phase = phase + np.einsum("ijk,k->ij", n_wrap, twist_vec)
    U = np.exp(1.0j * phase) if (theta_phase is not None or twist_vec is not None) else None
    W = (W_real * U) if U is not None else W_real.astype(np.complex128)

    lap = np.eye(N, dtype=np.complex128) - W
    L_sc = (2.0 / (ell * ell)) * lap
    D_blk = sum((W * dx[:, :, mu])[:, :, None, None] * GAM5[mu][None, None, :, :] for mu in range(5)) / (ell * ell)
    D = D_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    R1 = (r_W / ell) * np.kron(lap, I4)
    lap2 = lap @ lap
    R2 = (r_W / ell) * np.kron(lap2, I4)
    return {
        "L_sc": L_sc,
        "D": D,
        "R1": R1,
        "R2": R2,
        "W_real": W_real,
        "dx": dx,
        "mean_deg": float(np.mean(deg)),
        "min_deg": float(np.min(deg)),
    }


def _build_tt_shear_5d_rgg(
    pts: np.ndarray,
    Ls: list[float],
    ell: float,
    r_W: float,
    q_z: float,
    eps: float,
    *,
    twist_vec: np.ndarray | None = None,
) -> dict[str, Any]:
    """
    Volume-preserving 5D TT shear metric with exact 10-interval Chebyshev-Lobatto
    nonlinear geodesic BVP solver (10 vectorized Picard iterations with residual check)
    and exact midpoint tangent + half-link Spin(5) transport + optional Bloch boundary twist:
      ds^2 = dx0^2 + e^{2 eps cos(q z)} dx1^2 + e^{-2 eps cos(q z)} dx2^2 + dx3^2 + dz^2
    (A_vol = 0, c0 = 0 => zero coordinate-density remap needed).
    """
    N = pts.shape[0]
    L_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    dx = pts[None, :, :] - pts[:, None, :]
    n_wrap = np.rint(dx / L_arr)
    dx = dx - L_arr * n_wrap
    d_tr = [dx[:, :, a] for a in range(4)]
    dz = dx[:, :, 4]
    z_i = pts[:, 4][:, None]

    picard_max_res = 0.0
    half_sym_max_err = 0.0
    if abs(eps) < 1e-15:
        d2 = sum(d_tr[a] ** 2 for a in range(4)) + dz ** 2
        e_list = [d_tr[a] for a in range(4)] + [dz]
        a_h1 = [np.zeros((N, N), dtype=np.float64) for _ in range(4)]
        a_h2 = [np.zeros((N, N), dtype=np.float64) for _ in range(4)]
    else:
        z0 = z_i[:, :, None] + dz[:, :, None] * CHEB_S[None, None, :]
        z = z0.copy()
        d1_sq = d_tr[1] * d_tr[1]
        d2_sq = d_tr[2] * d_tr[2]
        for _ in range(10):
            cz = np.cos(q_z * z)
            sz = np.sin(q_z * z)
            al1 = eps * cz
            al2 = -eps * cz
            em2_1 = np.exp(-2.0 * al1)
            em2_2 = np.exp(-2.0 * al2)
            inv1 = np.einsum("k,ijk->ij", CHEB_WF, em2_1)
            inv2 = np.einsum("k,ijk->ij", CHEB_WF, em2_2)
            p1_sq = d1_sq / (inv1 * inv1)
            p2_sq = d2_sq / (inv2 * inv2)
            rhs = (-eps * q_z * sz) * (em2_1 * p1_sq[:, :, None] - em2_2 * p2_sq[:, :, None])
            z_new = z0 + np.einsum("nm,ijm->ijn", CHEB_G, rhs)
            picard_max_res = float(np.max(np.abs(z_new - z)))
            z = z_new

        cz = np.cos(q_z * z)
        sz = np.sin(q_z * z)
        al1 = eps * cz
        al2 = -eps * cz
        em2_1 = np.exp(-2.0 * al1)
        em2_2 = np.exp(-2.0 * al2)
        inv1 = np.einsum("k,ijk->ij", CHEB_WF, em2_1)
        inv2 = np.einsum("k,ijk->ij", CHEB_WF, em2_2)
        p1 = d_tr[1] / inv1
        p2 = d_tr[2] / inv2
        zp = np.einsum("nm,ijm->ijn", CHEB_DS, z)

        d2_raw = (
            d_tr[0] * d_tr[0]
            + d_tr[3] * d_tr[3]
            + d1_sq / inv1
            + d2_sq / inv2
            + np.einsum("k,ijk->ij", CHEB_WF, zp * zp)
        )
        d2 = np.maximum(0.5 * (d2_raw + d2_raw.T), 0.0)

        e_raw = [
            d_tr[0],
            np.exp(-al1[:, :, CHEB_MID]) * p1,
            np.exp(-al2[:, :, CHEB_MID]) * p2,
            d_tr[3],
            zp[:, :, CHEB_MID],
        ]
        e_list = [0.5 * (em - em.T) for em in e_raw]

        w1_ig = (-eps * q_z * sz) * np.exp(-al1)
        w2_ig = (+eps * q_z * sz) * np.exp(-al2)
        z_zero = np.zeros((N, N), dtype=np.float64)
        raw_h1 = [
            z_zero,
            0.5 * p1 * np.einsum("k,ijk->ij", CHEB_WH1, w1_ig),
            0.5 * p2 * np.einsum("k,ijk->ij", CHEB_WH1, w2_ig),
            z_zero,
        ]
        raw_h2 = [
            z_zero,
            0.5 * p1 * np.einsum("k,ijk->ij", CHEB_WH2, w1_ig),
            0.5 * p2 * np.einsum("k,ijk->ij", CHEB_WH2, w2_ig),
            z_zero,
        ]
        half_sym_max_err = max(float(np.max(np.abs(h1 + h2.T))) for h1, h2 in zip(raw_h1, raw_h2))
        a_h1 = [0.5 * (h1 - h2.T) for h1, h2 in zip(raw_h1, raw_h2)]
        a_h2 = [0.5 * (h2 - h1.T) for h1, h2 in zip(raw_h1, raw_h2)]

    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    Wn_real = K * inv_sq[:, None] * inv_sq[None, :]
    if twist_vec is not None:
        U_tw = np.exp(1.0j * np.einsum("ijk,k->ij", n_wrap, twist_vec))
        Wn = Wn_real * U_tw
    else:
        Wn = Wn_real.astype(np.complex128)
    L_sc = (2.0 / (ell * ell)) * (np.eye(N, dtype=np.complex128) - Wn)

    g_z = GAM5[4]
    gen_z = [GAM5[k] @ g_z for k in range(4)]

    def _spin_exp(a_list: list[np.ndarray]) -> np.ndarray:
        norm_a = np.sqrt(sum(ak * ak for ak in a_list))
        c_a = np.cos(norm_a)
        sc_a = np.sinc(norm_a / math.pi)
        U_s = c_a[:, :, None, None] * I4[None, None, :, :]
        for ak, gk in zip(a_list, gen_z):
            U_s = U_s + (sc_a * ak)[:, :, None, None] * gk[None, None, :, :]
        return U_s

    U_h1 = _spin_exp(a_h1)
    U_h2 = _spin_exp(a_h2)
    U_full = U_h1 @ U_h2

    E_mat = sum(e_list[k][:, :, None, None] * GAM5[k] for k in range(5))
    K_blk = (1.0 / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
    D = K_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)

    idx = np.arange(N)
    lap_sp_blk = -Wn[:, :, None, None] * U_full
    lap_sp_blk[idx, idx] += I4
    lap_sp = lap_sp_blk.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    R1 = (r_W / ell) * lap_sp
    R2 = (r_W / ell) * (lap_sp @ lap_sp)
    return {
        "L_sc": L_sc,
        "D": D,
        "R1": R1,
        "R2": R2,
        "picard_max_res": picard_max_res,
        "half_sym_max_err": half_sym_max_err,
    }


def _eigs_q_from_w0(W0: np.ndarray, m_val: float) -> np.ndarray:
    H = W0.copy()
    H.flat[:: H.shape[0] + 1] += m_val
    Q = blas.zherk(1.0, H, trans=2, lower=1)
    return np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 1e-30)


def _eval_loop_density(eL: np.ndarray, W0: np.ndarray, m_val: float, xB_val: float, Vol: float, kind: str) -> tuple[float, float, float]:
    """Return (L_density, min_boson_gap, min_fermion_gap) for 3A or R2 operator W0 = D + R."""
    phi, _, _ = _reg_funcs(kind, ACUT_K0)
    eB = np.maximum(eL + xB_val, 1e-30)
    eQ = _eigs_q_from_w0(W0, m_val)
    L_val = float((2.0 * np.sum(phi(eB)) - 0.5 * np.sum(phi(eQ))) / Vol)
    return L_val, math.sqrt(float(eB[0])), math.sqrt(float(eQ[0]))


def _eval_cand_maps(spec: dict[str, Any], s: float, by_cal: float) -> tuple[float, float, float, float, float]:
    """Return (m, m', xB, xB', d_coeff) for a frozen candidate at scalar coordinate s."""
    mc = float(spec["mc"])
    y = float(spec["y"])
    a_f = float(spec["a_f"])
    xBc = float(spec["xBc"])
    b = (y * by_cal) if spec["b_mode"] == "tadpole_cal" else 0.0
    d = (b * b) / (4.0 * xBc) + float(spec["d_add"]) if spec["b_mode"] == "tadpole_cal" else float(spec["d_add"])
    m = mc + y * s - a_f * s * s
    mp = y - 2.0 * a_f * s
    xB = xBc + b * s + d * s * s
    xBp = b + 2.0 * d * s
    return m, mp, xB, xBp, d


# ==============================================================================
# WORKER FUNCTIONS FOR PARALLEL DETERMINISTIC SEED EVALUATION
# ==============================================================================


def _worker_calibrate_tadpole(args: tuple[Any, ...]) -> dict[str, Any]:
    seed_idx, spec_box = args
    N = spec_box["N"]
    Ls = spec_box["Ls"]
    tag = f"{spec_box['tag']}_s{seed_idx}"
    pts = _det_uniform_5d(tag, N, Ls)
    ops = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, twist_vec=TWIST_AP5)
    eL = np.maximum(sla.eigvalsh(0.5 * (ops["L_sc"] + ops["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    res: dict[str, Any] = {"seed": seed_idx, "mean_deg": ops["mean_deg"], "min_deg": ops["min_deg"], "by": {}}
    # Compute exact tadpole ratio b/y = Tr[phi'(Q_c)(R + m_c I)] / (2 Tr[phi'(B_c)]) for each distinct (op_kind, mc, xBc)
    keys = [
        ("3A", 0.35, 0.25),
        ("3A", -0.35, 0.2025),
        ("R2", 0.35, 0.25),
    ]
    for op_kind, mc, xBc in keys:
        R = ops["R1"] if op_kind == "3A" else ops["R2"]
        H0 = ops["D"] + R + mc * np.eye(4 * N, dtype=np.complex128)
        Q0 = blas.zherk(1.0, H0, trans=2, lower=1)
        eQ0, uQ0 = sla.eigh(Q0, lower=True, check_finite=False, overwrite_a=True, driver="evd")
        eQ0 = np.maximum(eQ0, 1e-30)
        eB0 = np.maximum(eL + xBc, 1e-30)
        dQ_diag = np.real(np.sum(uQ0.conj() * ((R + mc * np.eye(4 * N, dtype=np.complex128)) @ uQ0), axis=0))
        for kind in ("log", "K0"):
            _, dphi, _ = _reg_funcs(kind, ACUT_K0)
            by = float(np.sum(dphi(eQ0) * dQ_diag)) / (2.0 * float(np.sum(dphi(eB0))))
            res["by"][f"{op_kind}|{mc}|{xBc}|{kind}"] = by
    return res


def _worker_box1_seed_scan(args: tuple[Any, ...]) -> dict[str, Any]:
    """
    On one Box1 production seed:
      - Homogeneous scan for all 10 candidates (both log and K0): L(s), L'(0), L''(0), Eq.(4) interval, min gaps.
      - Exact boundary-twist bulk gap scan at endpoints & crossings for 3A & R2.
      - Direct finite-difference cross-check of K_J(0) (even slots C0a vs linear C2b) on seed 0.
      - Full-determinant vs simple-area 3-hop cosine loop optical quartic (C_40, C_22, C_04) at core.
      - Repaired 3B exact 2xQ_50 isospectrality check on curved/gauged 5D RGG.
    """
    seed_idx, spec_box, by_cal_map = args
    N = spec_box["N"]
    Ls = spec_box["Ls"]
    Vol = float(math.prod(Ls))
    tag = f"{spec_box['tag']}_s{seed_idx}"
    pts = _det_uniform_5d(tag, N, Ls)
    ops = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, twist_vec=TWIST_AP5)
    L_sc = ops["L_sc"]
    D = ops["D"]
    R1 = ops["R1"]
    R2 = ops["R2"]
    W_real = ops["W_real"]
    eL = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    W3A = D + R1
    WR2 = D + R2

    # 1. Exact Repaired-3B 2xQ_50 isospectrality check with nontrivial U(1) links under AP5 twist
    th_rand = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in range(i + 1, N):
            h = hashlib.sha256(f"p57a_u1:{seed_idx}:{i}:{j}".encode("utf-8")).digest()
            v = (int.from_bytes(h[:4], "big") / float(1 << 32) - 0.5) * 0.6
            th_rand[i, j] = v
            th_rand[j, i] = -v
    ops_g = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=th_rand, twist_vec=TWIST_AP5)
    W_g = ops_g["D"] + ops_g["R1"]
    m_iso = 0.35
    e_q50 = np.maximum(sla.eigvalsh(blas.zherk(1.0, W_g, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 0.0) + m_iso * m_iso
    H3b_g = np.kron(_I2, ops_g["D"]) + np.kron(_SZ, ops_g["R1"]) + m_iso * np.kron(_SX, np.eye(4 * N, dtype=np.complex128))
    e_3b = np.maximum(sla.eigvalsh(blas.zherk(1.0, H3b_g, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 0.0)
    iso_err_3b = float(np.max(np.abs(e_3b - np.repeat(e_q50, 2))))
    # Non-commuting check [D, R] != 0
    comm_dr_norm = float(sla.norm(ops_g["D"] @ ops_g["R1"] - ops_g["R1"] @ ops_g["D"]))

    # 2. Candidate homogeneous scans across log and K0
    cand_scans: dict[str, Any] = {}
    for spec in CANDIDATE_SPECS:
        cid = spec["id"]
        op_kind = spec["op_kind"]
        cand_scans[cid] = {}
        if op_kind == "PAIRED_COMMON":
            # Common spectrum eL for both bosons & fermions, two orderings [aB, aF]
            for kind in ("log", "K0"):
                phi, _, _ = _reg_funcs(kind, ACUT_K0)
                pair_rows = []
                for aB, aF in spec["affine_pairs"]:
                    x0 = float(spec["xBc"])
                    ss = np.linspace(-spec["s_max"], spec["s_max"], spec["n_scan"])
                    vals = [
                        float((2.0 * np.sum(phi(eL + x0 + aB * s * s)) - 2.0 * np.sum(phi(eL + x0 + aF * s * s))) / Vol)
                        for s in ss
                    ]
                    mid = len(ss) // 2
                    L0 = vals[mid]
                    hs = [(L0 - vals[k]) / (ss[k] ** 2) if abs(ss[k]) > 1e-12 else 0.0 for k in range(len(ss))]
                    h_neg = max(hs[:mid])
                    h_pos = max(hs[mid + 1 :])
                    ds = 1e-3
                    def _ev_p(sv: float) -> float:
                        return float((2.0 * np.sum(phi(eL + x0 + aB * sv * sv)) - 2.0 * np.sum(phi(eL + x0 + aF * sv * sv))) / Vol)
                    Lpp = (_ev_p(ds) + _ev_p(-ds) - 2.0 * L0) / (ds * ds)
                    h0 = -0.5 * Lpp
                    pair_rows.append(
                        {
                            "aB": aB,
                            "aF": aF,
                            "L0_raw": L0,
                            "h0": h0,
                            "sup_neg": h_neg,
                            "sup_pos": h_pos,
                            "c_lo": max(0.0, h0),
                            "c_hi": min(h_neg, h_pos),
                            "contact_nonempty": bool(min(h_neg, h_pos) > max(0.0, h0)),
                        }
                    )
                cand_scans[cid][kind] = {"pairs": pair_rows}
            continue

        W0 = WR2 if op_kind == "R2" else W3A
        if op_kind == "REPAIRED_3B":
            # Effective 1-copy spectrum is Q_50(m^2) = W3A^H W3A + m^2 I
            eQ_base = np.maximum(sla.eigvalsh(blas.zherk(1.0, W3A, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 0.0)
            for kind in ("log", "K0"):
                phi, _, _ = _reg_funcs(kind, ACUT_K0)
                ss = np.linspace(-spec["s_max"], spec["s_max"], spec["n_scan"])
                vals = []
                min_gb, min_gf = float("inf"), float("inf")
                for s in ss:
                    mv, _, xbv, _, _ = _eval_cand_maps(spec, float(s), 0.0)
                    eB = np.maximum(eL + xbv, 1e-30)
                    eQ = np.maximum(eQ_base + mv * mv, 1e-30)
                    vals.append(float((2.0 * np.sum(phi(eB)) - 0.5 * np.sum(phi(eQ))) / Vol))
                    min_gb = min(min_gb, math.sqrt(float(eB[0])))
                    min_gf = min(min_gf, math.sqrt(float(eQ[0])))
                mid = len(ss) // 2
                L0 = vals[mid]
                hs = [(L0 - vals[k]) / (ss[k] ** 2) if abs(ss[k]) > 1e-12 else 0.0 for k in range(len(ss))]
                cand_scans[cid][kind] = {
                    "L0_raw": L0,
                    "sup_neg": max(hs[:mid]),
                    "sup_pos": max(hs[mid + 1 :]),
                    "min_gap_boson": min_gb,
                    "min_gap_fermion": min_gf,
                    "iso_err_3b": iso_err_3b,
                }
            continue

        for kind in ("log", "K0"):
            cal_key = f"{op_kind}|{spec['mc']}|{spec['xBc']}|{kind}"
            by_val = float(by_cal_map.get(cal_key, 0.0)) if spec["b_mode"] == "tadpole_cal" else 0.0
            ss = np.linspace(-spec["s_max"], spec["s_max"], spec["n_scan"])
            vals: list[float] = []
            gb_list: list[float] = []
            gf_list: list[float] = []
            m_list: list[float] = []
            for s in ss:
                mv, _, xbv, _, _ = _eval_cand_maps(spec, float(s), by_val)
                Lv, gb, gf = _eval_loop_density(eL, W0, mv, xbv, Vol, kind)
                vals.append(Lv)
                gb_list.append(gb)
                gf_list.append(gf)
                m_list.append(mv)
            mid = len(ss) // 2
            L0 = vals[mid]
            hs = [(L0 - vals[k]) / (ss[k] ** 2) if abs(ss[k]) > 1e-12 else 0.0 for k in range(len(ss))]
            h_neg = max(hs[:mid])
            h_pos = max(hs[mid + 1 :])
            # Central 1st & 2nd derivatives (out-of-sample tadpole residual L'(0) and curvature L''(0))
            ds = 1e-3
            mp_s, _, xbp_s, _, d_coeff = _eval_cand_maps(spec, +ds, by_val)
            mm_s, _, xbm_s, _, _ = _eval_cand_maps(spec, -ds, by_val)
            Lp_v, _, _ = _eval_loop_density(eL, W0, mp_s, xbp_s, Vol, kind)
            Lm_v, _, _ = _eval_loop_density(eL, W0, mm_s, xbm_s, Vol, kind)
            Lp0 = (Lp_v - Lm_v) / (2.0 * ds)
            Lpp0 = (Lp_v + Lm_v - 2.0 * L0) / (ds * ds)
            h0 = -0.5 * Lpp0
            c_lo = max(0.0, h0)
            c_hi = min(h_neg, h_pos)
            nonempty = bool(c_hi > c_lo + 1e-12)
            # If nonempty, choose canonical midpoint contact c_mid = 0.5*(c_lo + c_hi) and locate extrema/barrier/depth
            c_mid = 0.5 * (c_lo + c_hi) if nonempty else max(0.0, h0) + 0.05
            v_prof = [vals[k] - L0 + c_mid * (ss[k] ** 2) for k in range(len(ss))]
            idx_min_neg = int(np.argmin(v_prof[:mid]))
            idx_min_pos = mid + 1 + int(np.argmin(v_prof[mid + 1 :]))
            v_min_neg = float(v_prof[idx_min_neg])
            v_min_pos = float(v_prof[idx_min_pos])
            s_min_neg = float(ss[idx_min_neg])
            s_min_pos = float(ss[idx_min_pos])
            # Barriers between 0 and each minimum
            bar_neg = float(max(v_prof[idx_min_neg : mid + 1])) if idx_min_neg < mid else 0.0
            bar_pos = float(max(v_prof[mid : idx_min_pos + 1])) if idx_min_pos > mid else 0.0
            B_star = max(bar_neg, bar_pos, 0.0)
            J_star = max(-v_min_neg, -v_min_pos, 0.0)
            cand_scans[cid][kind] = {
                "by_used": by_val,
                "d_coeff": d_coeff,
                "s_grid": [float(x) for x in ss],
                "L_vals": [float(x) for x in vals],
                "L0_raw": L0,
                "Lp0_oos": Lp0,
                "Lpp0": Lpp0,
                "h0": h0,
                "sup_neg": h_neg,
                "sup_pos": h_pos,
                "c_lo": c_lo,
                "c_hi": c_hi,
                "contact_nonempty": nonempty,
                "c_mid": c_mid,
                "s_min_neg": s_min_neg,
                "s_min_pos": s_min_pos,
                "V_min_neg": v_min_neg,
                "V_min_pos": v_min_pos,
                "B_star": B_star,
                "J_star": J_star,
                "m_at_s_min_neg": float(m_list[idx_min_neg]),
                "m_at_s_min_pos": float(m_list[idx_min_pos]),
                "min_gap_boson": float(min(gb_list)),
                "min_gap_fermion": float(min(gf_list)),
                "gap_fermion_core": float(gf_list[mid]),
                "gap_fermion_end_neg": float(gf_list[idx_min_neg]),
                "gap_fermion_end_pos": float(gf_list[idx_min_pos]),
            }

    # 3. Periodic boundary-twist gap scan (0, quarter-twist (pi/2)^5, all 5 axes pi twists, and AP5 diagonal (pi)^5)
    #    spanning both exterior deep-bulk masses (m = -6.0, -4.8, +1.5, +2.0) and interior Wilson crossings.
    twist_vecs = (
        [np.zeros(5), np.full(5, 0.5 * math.pi, dtype=np.float64)]
        + [np.eye(5)[k] * math.pi for k in range(5)]
        + [TWIST_AP5]
    )
    twist_ops = [_build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, twist_vec=tv) for tv in twist_vecs]
    m_grid_twist = [-6.0, -4.8, -2.2, -1.8, -1.5, -1.2, -0.9, -0.6, -0.35, 0.0, 0.35, 0.6, 1.5, 2.0]
    twist_gaps: dict[str, list[dict[str, float]]] = {"3A": [], "R2": []}
    for op_tag in ("3A", "R2"):
        for mv in m_grid_twist:
            g_min = float("inf")
            for to in twist_ops:
                W_t = to["D"] + (to["R1"] if op_tag == "3A" else to["R2"])
                eQ_t = _eigs_q_from_w0(W_t, mv)
                g_min = min(g_min, math.sqrt(float(eQ_t[0])))
            twist_gaps[op_tag].append({"m": mv, "min_gap_all_twists": g_min})

    # 4. Direct finite-difference step-halving verification of K_J(0) on seed 0 (C0a even vs C2b linear)
    fd_verify: dict[str, Any] = {}
    if seed_idx == 0:
        q_z = 2.0 * math.pi / Ls[4]
        c_v = np.cos(q_z * pts[:, 4])
        s_v = np.sin(q_z * pts[:, 4])
        o_v = np.ones(N)
        for cid_chk in ("C0a_Kill_EvenSlots", "C2b_Diag_TwoCross_3A_DeepNeg"):
            spec_chk = [s for s in CANDIDATE_SPECS if s["id"] == cid_chk][0]
            fd_verify[cid_chk] = {}
            for kind in ("log", "K0"):
                phi, dphi, d2phi = _reg_funcs(kind, ACUT_K0)
                cal_key = f"3A|{spec_chk['mc']}|{spec_chk['xBc']}|{kind}"
                by_val = float(by_cal_map.get(cal_key, 0.0)) if spec_chk["b_mode"] == "tadpole_cal" else 0.0
                mc, mp, xBc, xBp, d_coeff = _eval_cand_maps(spec_chk, 0.0, by_val)
                # Exact eigenbasis formula
                B0 = L_sc + xBc * np.eye(N, dtype=np.complex128)
                eB, uB = sla.eigh(0.5 * (B0 + B0.conj().T), lower=True, check_finite=False, driver="evd")
                eB = np.maximum(eB, 1e-30)
                H0 = W3A + mc * np.eye(4 * N, dtype=np.complex128)
                eQ, uQ = sla.eigh(blas.zherk(1.0, H0, trans=2, lower=1), lower=True, check_finite=False, driver="evd")
                eQ = np.maximum(eQ, 1e-30)
                MB = _div_diff_matrix(eB, dphi, d2phi)
                MQ = _div_diff_matrix(eQ, dphi, d2phi)

                def _eig_d2(v: np.ndarray) -> float:
                    tB = 0.0
                    if abs(xBp) > 0.0:
                        Bp = uB.conj().T @ ((xBp * v)[:, None] * uB)
                        tB = 2.0 * float(np.sum(MB * (np.abs(Bp) ** 2)))
                    tQ = 0.0
                    if abs(mp) > 0.0:
                        v4 = np.repeat(mp * v, 4)
                        Qp = H0.conj().T * v4[None, :] + v4[:, None] * H0
                        Qp_e = uQ.conj().T @ (Qp @ uQ)
                        tQ = -0.5 * float(np.sum(MQ * (np.abs(Qp_e) ** 2)))
                    return (tB + tQ) / Vol

                eig_pi_diff = _eig_d2(c_v) + _eig_d2(s_v) - _eig_d2(o_v)

                # Independent finite differences with step halving (dt = 0.02, 0.01, 0.005)
                def _energy_field(u_vec: np.ndarray) -> float:
                    b_c = (spec_chk["y"] * by_val) if spec_chk["b_mode"] == "tadpole_cal" else 0.0
                    m_vec = spec_chk["mc"] + spec_chk["y"] * u_vec - spec_chk["a_f"] * (u_vec ** 2)
                    xB_vec = spec_chk["xBc"] + b_c * u_vec + d_coeff * (u_vec ** 2)
                    B_u = L_sc + np.diag(xB_vec)
                    eBu = np.maximum(sla.eigvalsh(0.5 * (B_u + B_u.conj().T), lower=True, check_finite=False, driver="evd"), 1e-30)
                    H_u = W3A + np.diag(np.repeat(m_vec, 4))
                    eQu = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_u, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 1e-30)
                    return float((2.0 * np.sum(phi(eBu)) - 0.5 * np.sum(phi(eQu))) / Vol)

                E0_fd = _energy_field(np.zeros(N))
                hist_fd: list[float] = []
                for dt in (0.02, 0.01, 0.005):
                    d2s = []
                    for v in (c_v, s_v, o_v):
                        d2s.append((_energy_field(dt * v) + _energy_field(-dt * v) - 2.0 * E0_fd) / (dt * dt))
                    hist_fd.append(d2s[0] + d2s[1] - d2s[2])
                extrap_fd = (4.0 * hist_fd[-1] - hist_fd[-2]) / 3.0
                fd_verify[cid_chk][kind] = {
                    "eig_pi_diff": float(eig_pi_diff),
                    "fd_hist": [float(x) for x in hist_fd],
                    "fd_extrap": float(extrap_fd),
                    "abs_err_eig_vs_fd": float(abs(eig_pi_diff - extrap_fd)),
                    "rel_err_eig_vs_fd": float(abs(eig_pi_diff - extrap_fd) / max(abs(eig_pi_diff), 1e-12)),
                }

    # 5. Optical quartic discriminator (C_40, C_22, C_04) on smooth periodic zero-net-flux waves:
    #    A_1(x_0) = (f / q0) sin(q0 x_0), A_3(x_2) = (g / q2) sin(q2 x_2)
    #    Exact straight-line Peierls link phase:
    #    theta_ij = (f/q0) dx1 sin(q0 xm0) sinc(q0 dx0 / (2 pi)) + (g/q2) dx3 sin(q2 xm2) sinc(q2 dx2 / (2 pi))
    q0_em = 2.0 * math.pi / Ls[0]
    q2_em = 2.0 * math.pi / Ls[2]
    dx = ops["dx"]
    # Periodic midpoint x_j + 0.5 * (x_i - x_j)_minimage; antisymmetrize theta_ij = -theta_ji.
    xm0_tor = pts[:, 0][:, None] + 0.5 * dx[:, :, 0]
    xm2_tor = pts[:, 2][:, None] + 0.5 * dx[:, :, 2]
    th_f_unit = (1.0 / q0_em) * dx[:, :, 1] * np.sin(q0_em * xm0_tor) * np.sinc((q0_em * dx[:, :, 0]) / (2.0 * math.pi))
    th_g_unit = (1.0 / q2_em) * dx[:, :, 3] * np.sin(q2_em * xm2_tor) * np.sinc((q2_em * dx[:, :, 2]) / (2.0 * math.pi))
    th_f_unit = 0.5 * (th_f_unit - th_f_unit.T)
    th_g_unit = 0.5 * (th_g_unit - th_g_unit.T)

    # Pure-gauge U(1) Ward check: A_mu = d_mu [ alpha cos(q0 x_0) ] => exact phase difference alpha (cos(q0 x_i) - cos(q0 x_j))
    pg_phi = 0.35 * (np.cos(q0_em * pts[:, 0])[:, None] - np.cos(q0_em * pts[:, 0])[None, :])
    ops_pg = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=pg_phi, twist_vec=TWIST_AP5)
    eL_pg = np.maximum(sla.eigvalsh(0.5 * (ops_pg["L_sc"] + ops_pg["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    L_ref_0, _, _ = _eval_loop_density(eL, W3A, 0.35, 0.25, Vol, "K0")
    L_pg_0, _, _ = _eval_loop_density(eL_pg, ops_pg["D"] + ops_pg["R1"], 0.35, 0.25, Vol, "K0")
    pure_gauge_err = abs(L_pg_0 - L_ref_0)

    # Quartic stencil in (f, g) using step h_em = 0.12 with parity-symmetrized (h, +-h) stencil
    # cancelling disorder-induced O(f*g) cross terms to machine precision, plus 2-step Richardson (h, h/2).
    # Also compute exact local contractible 3-hop triangle cosine-loop quartic (excluding torus-winding loops).
    h_em = 0.12
    phi_k0, _, _ = _reg_funcs("K0", ACUT_K0)

    # (a) Local contractible 3-hop simple-area cosine loop: (1/Vol) sum_{local i,j,k} W_ij W_jk W_ki (1 - cos(Phi_ijk))
    #     with exact uniform-flux area Phi_ijk = f A_01 + g A_23 => quartic (-1/24)(f^4 A01^4 + 6 f^2 g^2 A01^2 A23^2 + g^4 A23^4).
    t40_loc = 0.0
    t04_loc = 0.0
    t22_loc = 0.0
    for ii in range(N):
        nbrs = np.where(W_real[ii] > 1e-3)[0]
        for a_i in range(len(nbrs)):
            jj = int(nbrs[a_i])
            for b_i in range(a_i + 1, len(nbrs)):
                kk = int(nbrs[b_i])
                w3 = float(W_real[ii, jj] * W_real[jj, kk] * W_real[kk, ii])
                if w3 < 1e-9:
                    continue
                # Contractible loop check: dx_ij + dx_jk + dx_ki == 0 (no torus winding)
                loop_closure = dx[ii, jj, :] + dx[jj, kk, :] + dx[kk, ii, :]
                if float(np.max(np.abs(loop_closure))) > 1e-9:
                    continue
                a01 = 0.5 * float(dx[ii, jj, 0] * dx[ii, kk, 1] - dx[ii, jj, 1] * dx[ii, kk, 0])
                a23 = 0.5 * float(dx[ii, jj, 2] * dx[ii, kk, 3] - dx[ii, jj, 3] * dx[ii, kk, 2])
                t40_loc += 2.0 * w3 * (a01 ** 4)
                t04_loc += 2.0 * w3 * (a23 ** 4)
                t22_loc += 2.0 * w3 * 6.0 * (a01 ** 2) * (a23 ** 2)
    c40_tri = -t40_loc / (24.0 * Vol)
    c04_tri = -t04_loc / (24.0 * Vol)
    c22_tri = -t22_loc / (24.0 * Vol)
    cavg_tri = 0.5 * (c40_tri + c04_tri)
    sd_tri = c40_tri + c04_tri + c22_tri

    def _eval_em_det(fv: float, gv: float) -> dict[str, float]:
        th = fv * th_f_unit + gv * th_g_unit
        ops_u = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=th, twist_vec=TWIST_AP5)
        eL_u = np.maximum(sla.eigvalsh(0.5 * (ops_u["L_sc"] + ops_u["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
        W_u3a = ops_u["D"] + ops_u["R1"]
        # (b) Winding-suppressed mass m = 1.50 (m*L = 6.0): Boson-only, Naive Dirac (r_W=0), and Equal-DOF 3A (r_W=RW_STD)
        sb_15 = float(2.0 * np.sum(phi_k0(np.maximum(eL_u + 1.5 * 1.5, 1e-30))) / Vol)
        H_r0 = ops_u["D"] + 1.5 * np.eye(4 * N, dtype=np.complex128)
        eQ_r0 = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_r0, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 1e-30)
        sf_r0_15 = float(-0.5 * np.sum(phi_k0(eQ_r0)) / Vol)
        H_3a15 = W_u3a + 1.5 * np.eye(4 * N, dtype=np.complex128)
        eQ_3a15 = np.maximum(sla.eigvalsh(blas.zherk(1.0, H_3a15, trans=2, lower=1), lower=True, check_finite=False, driver="evd"), 1e-30)
        sf_3a_15 = float(-0.5 * np.sum(phi_k0(eQ_3a15)) / Vol)
        # (c) Core mass m = 0.35 equal-DOF 3A (x_B = 0.35^2) AND matched C2b core (x_B = 0.25)
        g_core_k0, _, _ = _eval_loop_density(eL_u, W_u3a, 0.35, 0.35 * 0.35, Vol, "K0")
        g_c2b_k0, _, _ = _eval_loop_density(eL_u, W_u3a, 0.35, 0.25, Vol, "K0")
        return {
            "det_bos_K0_m1p5": sb_15,
            "det_ferm_rW0_m1p5": sf_r0_15,
            "det_eq_3A_K0_m1p5": sb_15 + sf_3a_15,
            "det_eq_3A_K0_core": g_core_k0,
            "det_c2b_3A_K0_core": g_c2b_k0,
        }

    pts_fg = [
        (0.0, 0.0),
        (h_em, 0.0),
        (2.0 * h_em, 0.0),
        (0.0, h_em),
        (0.0, 2.0 * h_em),
        (h_em, h_em),
        (h_em, -h_em),
        (0.5 * h_em, 0.0),
        (0.0, 0.5 * h_em),
        (0.5 * h_em, 0.5 * h_em),
        (0.5 * h_em, -0.5 * h_em),
    ]
    em_vals = {pt: _eval_em_det(pt[0], pt[1]) for pt in pts_fg}
    quartic_out: dict[str, dict[str, float]] = {
        "tri_loop_local": {
            "C_40": float(c40_tri),
            "C_04": float(c04_tri),
            "C_22": float(c22_tri),
            "symmetrized_2C22_over_C40_plus_C04": float(c22_tri / cavg_tri) if abs(cavg_tri) > 1e-18 else 0.0,
            "literal_C22_over_C40": float(c22_tri / c40_tri) if abs(c40_tri) > 1e-18 else 0.0,
            "self_dual_t4": float(sd_tri),
            "self_dual_ratio": float(sd_tri / abs(cavg_tri)) if abs(cavg_tri) > 1e-18 else 0.0,
            "quad_f2": 0.0,
        }
    }
    for ch in ("det_bos_K0_m1p5", "det_ferm_rW0_m1p5", "det_eq_3A_K0_m1p5", "det_eq_3A_K0_core", "det_c2b_3A_K0_core"):
        v00 = em_vals[(0.0, 0.0)][ch]
        v10 = em_vals[(h_em, 0.0)][ch]
        v20 = em_vals[(2.0 * h_em, 0.0)][ch]
        v01 = em_vals[(0.0, h_em)][ch]
        v02 = em_vals[(0.0, 2.0 * h_em)][ch]
        v11p = em_vals[(h_em, h_em)][ch]
        v11m = em_vals[(h_em, -h_em)][ch]
        vh0 = em_vals[(0.5 * h_em, 0.0)][ch]
        v0h = em_vals[(0.0, 0.5 * h_em)][ch]
        vhhp = em_vals[(0.5 * h_em, 0.5 * h_em)][ch]
        vhhm = em_vals[(0.5 * h_em, -0.5 * h_em)][ch]
        # Exact parity-symmetrized Richardson O(h^4) extractions:
        g40_a = (v20 - 4.0 * v10 + 3.0 * v00) / (12.0 * (h_em ** 4))
        g40_b = (v10 - 4.0 * vh0 + 3.0 * v00) / (12.0 * ((0.5 * h_em) ** 4))
        g40 = (4.0 * g40_b - g40_a) / 3.0
        g04_a = (v02 - 4.0 * v01 + 3.0 * v00) / (12.0 * (h_em ** 4))
        g04_b = (v01 - 4.0 * v0h + 3.0 * v00) / (12.0 * ((0.5 * h_em) ** 4))
        g04 = (4.0 * g04_b - g04_a) / 3.0
        g22_a = (0.5 * (v11p + v11m) - v10 - v01 + v00) / (h_em ** 4)
        g22_b = (0.5 * (vhhp + vhhm) - vh0 - v0h + v00) / ((0.5 * h_em) ** 4)
        g22 = (4.0 * g22_b - g22_a) / 3.0
        # Convert wave-averaged coefficients to uniform-field (C_40, C_22, C_04) via exact (8/3, 4, 8/3)
        c40 = (8.0 / 3.0) * g40
        c04 = (8.0 / 3.0) * g04
        c22 = 4.0 * g22
        c_avg = 0.5 * (c40 + c04)
        sd_t4 = c40 + c04 + c22
        quartic_out[ch] = {
            "C_40": float(c40),
            "C_04": float(c04),
            "C_22": float(c22),
            "symmetrized_2C22_over_C40_plus_C04": float(c22 / c_avg) if abs(c_avg) > 1e-18 else 0.0,
            "literal_C22_over_C40": float(c22 / c40) if abs(c40) > 1e-18 else 0.0,
            "self_dual_t4": float(sd_t4),
            "self_dual_ratio": float(sd_t4 / abs(c_avg)) if abs(c_avg) > 1e-18 else 0.0,
            "quad_f2": float((v10 - v00 - g40 * h_em ** 4) / (h_em ** 2)),
        }

    return {
        "seed": seed_idx,
        "mean_deg": ops["mean_deg"],
        "min_deg": ops["min_deg"],
        "iso_err_3b": iso_err_3b,
        "comm_dr_norm": comm_dr_norm,
        "pure_gauge_err": pure_gauge_err,
        "cand_scans": cand_scans,
        "twist_gaps": twist_gaps,
        "fd_verify": fd_verify,
        "quartic": quartic_out,
    }


def _worker_exact_twist_gaps(args: tuple[Any, ...]) -> dict[str, Any]:
    """
    Evaluate exact 8-twist finite-graph singular gap on one Box1 seed at a specified
    list of exact (op_kind, m_val) pairs (closes R2-H4 nearest-grid approximation).
    """
    seed_idx, spec_box, query_pairs = args
    N = spec_box["N"]
    Ls = spec_box["Ls"]
    tag = f"{spec_box['tag']}_s{seed_idx}"
    pts = _det_uniform_5d(tag, N, Ls)
    twist_vecs = (
        [np.zeros(5), np.full(5, 0.5 * math.pi, dtype=np.float64)]
        + [np.eye(5)[k] * math.pi for k in range(5)]
        + [TWIST_AP5]
    )
    twist_ops = [_build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, twist_vec=tv) for tv in twist_vecs]
    w_by_op = {
        "3A": [to["D"] + to["R1"] for to in twist_ops],
        "R2": [to["D"] + to["R2"] for to in twist_ops],
    }
    out_gaps: dict[str, float] = {}
    for op_tag, mv in query_pairs:
        g_min = float("inf")
        for W_t in w_by_op[op_tag]:
            eQ_t = _eigs_q_from_w0(W_t, float(mv))
            g_min = min(g_min, math.sqrt(float(eQ_t[0])))
        out_gaps[f"{op_tag}|{float(mv):.8f}"] = float(g_min)
    return {"seed": seed_idx, "gaps": out_gaps}


def _worker_linked_response_seed(args: tuple[Any, ...]) -> dict[str, Any]:
    """
    On one seed of any box (Box1, Box2, Box3, BoxRes):
    Measure linked bare (K_J(s), M_5^3 F(s), Z_J(s)) across sample s points along the
    primary candidate profiles, plus multi-wavelength (q1, q2) and rotated x0 K_J checks.
    """
    box_name, seed_idx, spec_box, by_cal_map, eval_points_by_cand = args
    N = spec_box["N"]
    Ls = spec_box["Ls"]
    Vol = float(math.prod(Ls))
    tag = f"{spec_box['tag']}_s{seed_idx}"
    pts = _det_uniform_5d(tag, N, Ls)
    ops0 = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, twist_vec=TWIST_AP5)
    L_sc0 = ops0["L_sc"]
    D0 = ops0["D"]
    R10 = ops0["R1"]
    R20 = ops0["R2"]
    W_real0 = ops0["W_real"]
    eL0, uL0 = sla.eigh(0.5 * (L_sc0 + L_sc0.conj().T), lower=True, check_finite=False, driver="evd")
    eL0 = np.maximum(eL0, 0.0)
    W3A0 = D0 + R10
    WR20 = D0 + R20

    q1_z = 2.0 * math.pi / Ls[4]
    q2_z = 4.0 * math.pi / Ls[4]
    q1_x0 = 2.0 * math.pi / Ls[0]

    # Build exact Chebyshev-10 TT shear operators at +-eps_g for BOTH q=q1_z and q=0 under AP5 twist
    eps_g = 0.04
    ops_gp = _build_tt_shear_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, q1_z, +eps_g, twist_vec=TWIST_AP5)
    ops_gm = _build_tt_shear_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, q1_z, -eps_g, twist_vec=TWIST_AP5)
    ops_g0p = _build_tt_shear_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, 0.0, +eps_g, twist_vec=TWIST_AP5)
    ops_g0m = _build_tt_shear_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, 0.0, -eps_g, twist_vec=TWIST_AP5)
    max_tt_picard_res = max(ops_gp["picard_max_res"], ops_gm["picard_max_res"], ops_g0p["picard_max_res"], ops_g0m["picard_max_res"])
    max_tt_half_sym_err = max(ops_gp["half_sym_max_err"], ops_gm["half_sym_max_err"], ops_g0p["half_sym_max_err"], ops_g0m["half_sym_max_err"])
    eL_gp = np.maximum(sla.eigvalsh(0.5 * (ops_gp["L_sc"] + ops_gp["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_gm = np.maximum(sla.eigvalsh(0.5 * (ops_gm["L_sc"] + ops_gm["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_g0p = np.maximum(sla.eigvalsh(0.5 * (ops_g0p["L_sc"] + ops_g0p["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_g0m = np.maximum(sla.eigvalsh(0.5 * (ops_g0m["L_sc"] + ops_g0m["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    W3A_gp = ops_gp["D"] + ops_gp["R1"]
    W3A_gm = ops_gm["D"] + ops_gm["R1"]
    W3A_g0p = ops_g0p["D"] + ops_g0p["R1"]
    W3A_g0m = ops_g0m["D"] + ops_g0m["R1"]
    WR2_gp = ops_gp["D"] + ops_gp["R2"]
    WR2_gm = ops_gm["D"] + ops_gm["R2"]
    WR2_g0p = ops_g0p["D"] + ops_g0p["R2"]
    WR2_g0m = ops_g0m["D"] + ops_g0m["R2"]
    del ops_gp, ops_gm, ops_g0p, ops_g0m

    # Build exact Peierls transverse wave A_1(z) = eps_a cos(q1_z z) AND q=0 Hosotani control under AP5 twist
    eps_a = 0.05
    dx = ops0["dx"]
    zm = pts[:, 4][:, None] + 0.5 * dx[:, :, 4]
    th_a1 = dx[:, :, 1] * np.cos(q1_z * zm) * np.sinc((q1_z * dx[:, :, 4]) / (2.0 * math.pi))
    th_a1 = 0.5 * (th_a1 - th_a1.T)
    th_a0 = 0.5 * (dx[:, :, 1] - dx[:, :, 1].T)
    ops_ap = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=+eps_a * th_a1, twist_vec=TWIST_AP5)
    ops_am = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=-eps_a * th_a1, twist_vec=TWIST_AP5)
    ops_a0p = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=+eps_a * th_a0, twist_vec=TWIST_AP5)
    ops_a0m = _build_flat_5d_rgg(pts, Ls, ELL_GRAPH, RW_STD, theta_phase=-eps_a * th_a0, twist_vec=TWIST_AP5)
    eL_ap = np.maximum(sla.eigvalsh(0.5 * (ops_ap["L_sc"] + ops_ap["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_am = np.maximum(sla.eigvalsh(0.5 * (ops_am["L_sc"] + ops_am["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_a0p = np.maximum(sla.eigvalsh(0.5 * (ops_a0p["L_sc"] + ops_a0p["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    eL_a0m = np.maximum(sla.eigvalsh(0.5 * (ops_a0m["L_sc"] + ops_a0m["L_sc"].conj().T), lower=True, check_finite=False, driver="evd"), 0.0)
    W3A_ap = ops_ap["D"] + ops_ap["R1"]
    W3A_am = ops_am["D"] + ops_am["R1"]
    W3A_a0p = ops_a0p["D"] + ops_a0p["R1"]
    W3A_a0m = ops_a0m["D"] + ops_a0m["R1"]
    WR2_ap = ops_ap["D"] + ops_ap["R2"]
    WR2_am = ops_am["D"] + ops_am["R2"]
    WR2_a0p = ops_a0p["D"] + ops_a0p["R2"]
    WR2_a0m = ops_a0m["D"] + ops_a0m["R2"]
    del ops_ap, ops_am, ops_a0p, ops_a0m

    # Cosine/sine wave vectors for K_J
    waves = {
        "q1z": (q1_z, np.cos(q1_z * pts[:, 4]), np.sin(q1_z * pts[:, 4])),
        "q2z": (q2_z, np.cos(q2_z * pts[:, 4]), np.sin(q2_z * pts[:, 4])),
        "q1x0": (q1_x0, np.cos(q1_x0 * pts[:, 0]), np.sin(q1_x0 * pts[:, 0])),
    }

    # Lightweight 1D eigenvalue caches (KB-scale) + core-only (s=0) overlap cache so
    # large (4N x 4N) eigenvector matrices are never accumulated across distinct masses.
    eQ_val_cache: dict[tuple[str, float], np.ndarray] = {}
    q_grav_cache: dict[tuple[str, float], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    q_em_cache: dict[tuple[str, float], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    core_qp_cache: dict[tuple[str, float, str], np.ndarray] = {}

    def _get_eQ_vals(op_kind: str, mv: float) -> np.ndarray:
        key = (op_kind, round(mv, 10))
        if key not in eQ_val_cache:
            W0 = WR20 if op_kind == "R2" else W3A0
            eQ_val_cache[key] = _eigs_q_from_w0(W0, mv)
        return eQ_val_cache[key]

    def _compute_eigQ_and_qp(op_kind: str, mv: float, wave_keys: tuple[str, ...], cache_core: bool) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        key = (op_kind, round(mv, 10))
        if key in eQ_val_cache and all((key[0], key[1], wn) in core_qp_cache for wn in wave_keys):
            return eQ_val_cache[key], {wn: core_qp_cache[(key[0], key[1], wn)] for wn in wave_keys}
        W0 = WR20 if op_kind == "R2" else W3A0
        H0 = W0.copy()
        H0.flat[:: H0.shape[0] + 1] += mv
        Q0 = blas.zherk(1.0, H0, trans=2, lower=1)
        eQ, uQ = sla.eigh(Q0, lower=True, check_finite=False, overwrite_a=True, driver="evd")
        eQ = np.maximum(eQ, 1e-30)
        eQ_val_cache[key] = eQ
        uQ_f = np.asfortranarray(uQ)
        A_f = blas.zgemm(1.0, np.asfortranarray(H0), uQ_f)
        M0 = blas.zgemm(1.0, A_f, uQ_f, trans_a=2, trans_b=0)
        Q0_e = M0 + M0.conj().T
        q0_sq = Q0_e.real * Q0_e.real + Q0_e.imag * Q0_e.imag
        del H0, Q0, uQ, M0, Q0_e
        diff_map: dict[str, np.ndarray] = {}
        for wn in wave_keys:
            _, cv, sv_w = waves[wn]
            c4 = np.repeat(cv, 4)
            Mc = blas.zgemm(1.0, A_f, np.asfortranarray(c4[:, None] * uQ_f), trans_a=2, trans_b=0)
            Qc_e = Mc + Mc.conj().T
            s4 = np.repeat(sv_w, 4)
            Ms = blas.zgemm(1.0, A_f, np.asfortranarray(s4[:, None] * uQ_f), trans_a=2, trans_b=0)
            Qs_e = Ms + Ms.conj().T
            diff_q = (
                (Qc_e.real * Qc_e.real + Qc_e.imag * Qc_e.imag)
                + (Qs_e.real * Qs_e.real + Qs_e.imag * Qs_e.imag)
                - q0_sq
            )
            diff_map[wn] = diff_q
            if cache_core:
                core_qp_cache[(key[0], key[1], wn)] = diff_q
            del Mc, Qc_e, Ms, Qs_e
        del uQ_f, A_f, q0_sq
        return eQ, diff_map

    # Precompute unit-amplitude bosonic squared eigenbasis overlaps |uL^H diag(v) uL|^2 once per seed
    uL_f = np.asfortranarray(uL0)
    bp_sq_diff_cache: dict[str, np.ndarray] = {}
    for wname, (_, cv, sv_w) in waves.items():
        Bc = blas.zgemm(1.0, uL_f, np.asfortranarray(cv[:, None] * uL_f), trans_a=2, trans_b=0)
        Bs = blas.zgemm(1.0, uL_f, np.asfortranarray(sv_w[:, None] * uL_f), trans_a=2, trans_b=0)
        diff_b = (Bc.real * Bc.real + Bc.imag * Bc.imag) + (Bs.real * Bs.real + Bs.imag * Bs.imag) - np.eye(N)
        bp_sq_diff_cache[wname] = diff_b

    def _get_q_grav(op_kind: str, mv: float):
        key = (op_kind, round(mv, 10))
        if key not in q_grav_cache:
            Wp = WR2_gp if op_kind == "R2" else W3A_gp
            Wm = WR2_gm if op_kind == "R2" else W3A_gm
            W0p = WR2_g0p if op_kind == "R2" else W3A_g0p
            W0m = WR2_g0m if op_kind == "R2" else W3A_g0m
            q_grav_cache[key] = (
                _eigs_q_from_w0(Wp, mv),
                _eigs_q_from_w0(Wm, mv),
                _eigs_q_from_w0(W0p, mv),
                _eigs_q_from_w0(W0m, mv),
            )
        return q_grav_cache[key]

    def _get_q_em(op_kind: str, mv: float):
        key = (op_kind, round(mv, 10))
        if key not in q_em_cache:
            Wp = WR2_ap if op_kind == "R2" else W3A_ap
            Wm = WR2_am if op_kind == "R2" else W3A_am
            W0p = WR2_a0p if op_kind == "R2" else W3A_a0p
            W0m = WR2_a0m if op_kind == "R2" else W3A_a0m
            q_em_cache[key] = (
                _eigs_q_from_w0(Wp, mv),
                _eigs_q_from_w0(Wm, mv),
                _eigs_q_from_w0(W0p, mv),
                _eigs_q_from_w0(W0m, mv),
            )
        return q_em_cache[key]

    # Exact combinatorial pair-difference graph Laplacian L_pair = (2/ell^2)*(diag(W_real @ 1) - W_real)
    # satisfies L_pair @ 1 == 0 identically (zero spurious constant-mode shift for scalar hopping).
    # With ordered-pair action S_micro / Vol = (k_micro / Vol) * sig^T A sig (A = diag(W 1) - W)
    # and tree-kinetic normalization S_tree / Vol = (K_bare / (2 N)) * sig^T L_pair sig
    # = (K_bare / (N * ell^2)) * sig^T A sig, equality requires K_bare / k_micro = (N / Vol) * ell^2 = rho * ell^2.
    L_pair = (2.0 / (ELL_GRAPH * ELL_GRAPH)) * (np.diag(np.sum(W_real0, axis=1)) - W_real0)
    tree_kj_q: dict[str, float] = {}
    for wname, (qv, cv, sv) in waves.items():
        val_t = float((cv @ (L_pair @ cv) + sv @ (L_pair @ sv)) / (N * qv * qv))
        tree_kj_q[wname] = val_t

    cand_out: dict[str, Any] = {}
    scan_out: dict[str, Any] = {}

    for cid, s_pts in eval_points_by_cand.items():
        spec = [sp_c for sp_c in CANDIDATE_SPECS if sp_c["id"] == cid][0]
        op_kind = spec["op_kind"]
        cand_out[cid] = {"log": [], "K0": []}
        # Outer loop over s_pts, inner loop over ("log", "K0"): m(s) and m'(s) are regulator-independent,
        # so each off-core (4N x 4N) fermionic overlap matrix is computed once and immediately freed.
        for sv in s_pts:
            sv_f = float(sv)
            mv_ref, mp_ref, _, _, _ = _eval_cand_maps(spec, sv_f, 0.0)
            is_core = abs(sv_f) < 1e-12
            wave_keys: tuple[str, ...] = ("q1z", "q2z", "q1x0") if is_core else ("q1z",)
            if abs(mp_ref) > 0.0:
                eQ0, qp_diff_map = _compute_eigQ_and_qp(op_kind, mv_ref, wave_keys, cache_core=is_core)
            else:
                eQ0 = _get_eQ_vals(op_kind, mv_ref)
                qp_diff_map = {}
            eQp_g, eQm_g, eQ0p_g, eQ0m_g = _get_q_grav(op_kind, mv_ref)
            eQp_a, eQm_a, eQ0p_a, eQ0m_a = _get_q_em(op_kind, mv_ref)
            for kind in ("log", "K0"):
                phi, dphi, d2phi = _reg_funcs(kind, ACUT_K0)
                cal_key = f"{op_kind}|{spec['mc']}|{spec['xBc']}|{kind}"
                by_val = float(by_cal_map.get(cal_key, 0.0)) if spec["b_mode"] == "tadpole_cal" else 0.0
                mv, mp, xbv, xbp, _ = _eval_cand_maps(spec, sv_f, by_val)
                eB0 = np.maximum(eL0 + xbv, 1e-30)
                L_val = float((2.0 * np.sum(phi(eB0)) - 0.5 * np.sum(phi(eQ0))) / Vol)
                Gp = float((2.0 * np.sum(phi(np.maximum(eL_gp + xbv, 1e-30))) - 0.5 * np.sum(phi(eQp_g))) / Vol)
                Gm = float((2.0 * np.sum(phi(np.maximum(eL_gm + xbv, 1e-30))) - 0.5 * np.sum(phi(eQm_g))) / Vol)
                G0p = float((2.0 * np.sum(phi(np.maximum(eL_g0p + xbv, 1e-30))) - 0.5 * np.sum(phi(eQ0p_g))) / Vol)
                G0m = float((2.0 * np.sum(phi(np.maximum(eL_g0m + xbv, 1e-30))) - 0.5 * np.sum(phi(eQ0m_g))) / Vol)
                htt_q = (Gp + Gm - 2.0 * L_val) / (eps_g * eps_g)
                htt_0 = (G0p + G0m - 2.0 * L_val) / (eps_g * eps_g)
                MF_raw = htt_q / (q1_z * q1_z)
                MF_val = (htt_q - 0.5 * htt_0) / (q1_z * q1_z)
                Ap = float((2.0 * np.sum(phi(np.maximum(eL_ap + xbv, 1e-30))) - 0.5 * np.sum(phi(eQp_a))) / Vol)
                Am = float((2.0 * np.sum(phi(np.maximum(eL_am + xbv, 1e-30))) - 0.5 * np.sum(phi(eQm_a))) / Vol)
                A0p = float((2.0 * np.sum(phi(np.maximum(eL_a0p + xbv, 1e-30))) - 0.5 * np.sum(phi(eQ0p_a))) / Vol)
                A0m = float((2.0 * np.sum(phi(np.maximum(eL_a0m + xbv, 1e-30))) - 0.5 * np.sum(phi(eQ0m_a))) / Vol)
                pi_em_q = (Ap + Am - 2.0 * L_val) / (eps_a * eps_a)
                pi_em_0 = (A0p + A0m - 2.0 * L_val) / (eps_a * eps_a)
                Z_raw = 2.0 * pi_em_q / (q1_z * q1_z)
                Z_val = 2.0 * (pi_em_q - 0.5 * pi_em_0) / (q1_z * q1_z)

                MB = _div_diff_matrix(eB0, dphi, d2phi)
                MQ = _div_diff_matrix(eQ0, dphi, d2phi) if abs(mp) > 0.0 else None
                kj_waves: dict[str, dict[str, float]] = {}
                for wname in wave_keys:
                    qv = waves[wname][0]
                    dPi_b = (2.0 * (xbp * xbp) * float(np.sum(MB * bp_sq_diff_cache[wname])) / Vol) if abs(xbp) > 0.0 else 0.0
                    dPi_f = (
                        (-0.5 * (mp * mp) * float(np.sum(MQ * qp_diff_map[wname])) / Vol)
                        if (MQ is not None and abs(mp) > 0.0)
                        else 0.0
                    )
                    dPi_tot = dPi_b + dPi_f
                    kj_waves[wname] = {
                        "q": float(qv),
                        "q_ell": float(qv * ELL_GRAPH),
                        "K_J_loop": float(dPi_tot / (qv * qv)),
                        "K_B": float(dPi_b / (qv * qv)),
                        "K_F": float(dPi_f / (qv * qv)),
                        "tree_unit": float(tree_kj_q[wname]),
                    }
                cand_out[cid][kind].append(
                    {
                        "s": sv_f,
                        "m": float(mv),
                        "xB": float(xbv),
                        "L_val": L_val,
                        "MF": float(MF_val),
                        "MF_raw": float(MF_raw),
                        "Z_J": float(Z_val),
                        "Z_J_raw": float(Z_raw),
                        "K_J_waves": kj_waves,
                    }
                )
            del qp_diff_map

        # Matched-seed homogeneous potential scan on Box1 and Box3 (eliminates Box1-vs-Box3 potential mismatch)
        if box_name in ("Box1", "Box3"):
            scan_out[cid] = {}
            ss_sc = np.linspace(-spec["s_max"], spec["s_max"], spec["n_scan"])
            mid_sc = len(ss_sc) // 2
            ds_sc = 1e-3
            for kind in ("log", "K0"):
                phi, _, _ = _reg_funcs(kind, ACUT_K0)
                cal_key = f"{op_kind}|{spec['mc']}|{spec['xBc']}|{kind}"
                by_val = float(by_cal_map.get(cal_key, 0.0)) if spec["b_mode"] == "tadpole_cal" else 0.0
                vals_sc: list[float] = []
                gb_sc: list[float] = []
                gf_sc: list[float] = []
                for sv_sc in ss_sc:
                    mv_sc, _, xbv_sc, _, _ = _eval_cand_maps(spec, float(sv_sc), by_val)
                    eB_sc = np.maximum(eL0 + xbv_sc, 1e-30)
                    eQ_sc = _get_eQ_vals(op_kind, mv_sc)
                    vals_sc.append(float((2.0 * np.sum(phi(eB_sc)) - 0.5 * np.sum(phi(eQ_sc))) / Vol))
                    gb_sc.append(math.sqrt(float(eB_sc[0])))
                    gf_sc.append(math.sqrt(float(eQ_sc[0])))
                L0_sc = vals_sc[mid_sc]
                mp_s, _, xbp_s, _, _ = _eval_cand_maps(spec, +ds_sc, by_val)
                mm_s, _, xbm_s, _, _ = _eval_cand_maps(spec, -ds_sc, by_val)
                Lp_v = float((2.0 * np.sum(phi(np.maximum(eL0 + xbp_s, 1e-30))) - 0.5 * np.sum(phi(_get_eQ_vals(op_kind, mp_s)))) / Vol)
                Lm_v = float((2.0 * np.sum(phi(np.maximum(eL0 + xbm_s, 1e-30))) - 0.5 * np.sum(phi(_get_eQ_vals(op_kind, mm_s)))) / Vol)
                Lp0_sc = (Lp_v - Lm_v) / (2.0 * ds_sc)
                Lpp0_sc = (Lp_v + Lm_v - 2.0 * L0_sc) / (ds_sc * ds_sc)
                h0_sc = -0.5 * Lpp0_sc
                hs_sc = [(L0_sc - vals_sc[k]) / (float(ss_sc[k]) ** 2) if abs(ss_sc[k]) > 1e-12 else 0.0 for k in range(len(ss_sc))]
                c_lo_sc = max(0.0, h0_sc)
                c_hi_sc = min(max(hs_sc[:mid_sc]), max(hs_sc[mid_sc + 1 :]))
                scan_out[cid][kind] = {
                    "by_used": by_val,
                    "s_grid": [float(x) for x in ss_sc],
                    "L_vals": [float(x) for x in vals_sc],
                    "L0_raw": float(L0_sc),
                    "Lp0_oos": float(Lp0_sc),
                    "Lpp0": float(Lpp0_sc),
                    "h0": float(h0_sc),
                    "c_lo": float(c_lo_sc),
                    "c_hi": float(c_hi_sc),
                    "contact_nonempty": bool(c_hi_sc > c_lo_sc + 1e-12),
                    "min_gap_boson": float(min(gb_sc)),
                    "min_gap_fermion": float(min(gf_sc)),
                }

    return {
        "box": box_name,
        "seed": seed_idx,
        "mean_deg": ops0["mean_deg"],
        "min_deg": ops0["min_deg"],
        "q1z_ell": float(q1_z * ELL_GRAPH),
        "max_tt_picard_res": float(max_tt_picard_res),
        "max_tt_half_sym_err": float(max_tt_half_sym_err),
        "cand_out": cand_out,
        "scan_out": scan_out,
    }


# ==============================================================================
# P57A_2 & P57A_3: ORCHESTRATION, EXCURSION INTEGRALS & DECISION TABLE
# ==============================================================================


def _reconstruct_noncontrol_verdict(row: dict[str, Any]) -> tuple[list[str], str]:
    """
    Pure deterministic reconstruction of exclusion reasons and verdict from archived
    numerical measurements on any operator-bearing candidate row (used identically during
    generation and inside validate_results_doc so verdict/reasons cannot drift).
    """
    tier = row["tier"]
    reasons: list[str] = []
    ke0 = row.get("K_E_core_mean")
    mf_min = row.get("MF_min_across_profile")
    mf_min_se = row.get("MF_min_se")
    ke_min = row.get("K_E_min_across_profile")
    ke_min_se = row.get("K_E_min_se")
    has_valid_mf = bool(_is_real_num(mf_min) and float(mf_min) > 0.0 and row.get("all_jk_MF_positive") is True)
    mf_certified_2se = bool(
        has_valid_mf
        and _is_real_num(mf_min_se)
        and float(mf_min_se) >= 0.0
        and (float(mf_min) - 2.0 * float(mf_min_se)) > 0.0
    )
    has_valid_ke = bool(has_valid_mf and _is_real_num(ke_min) and float(ke_min) > 0.0 and row.get("all_jk_KE_positive") is True)
    ke_certified_2se = bool(
        has_valid_ke
        and _is_real_num(ke_min_se)
        and float(ke_min_se) >= 0.0
        and (float(ke_min) - 2.0 * float(ke_min_se)) > 0.0
    )
    has_canonical = bool(has_valid_ke and _is_real_num(row.get("R_mean")) and _is_real_num(row.get("R_lcb")))

    if _is_real_num(ke0) and abs(float(ke0)) < 1e-10:
        reasons.append("zero_core_stiffness_K_E_0")

    if not has_valid_mf:
        if _is_real_num(mf_min) and _is_real_num(mf_min_se) and (float(mf_min) + 2.0 * float(mf_min_se)) <= 0.0:
            reasons.append("established_nonpositive_gravitational_stiffness_MF")
        else:
            reasons.append("unresolved_gravitational_positivity_MF_within_2SE")
    elif not mf_certified_2se:
        reasons.append("unresolved_gravitational_positivity_MF_within_2SE")

    if has_valid_mf and not has_valid_ke:
        if _is_real_num(ke_min) and _is_real_num(ke_min_se) and (float(ke_min) + 2.0 * float(ke_min_se)) < 0.0:
            reasons.append("established_negative_kinetic_stiffness_K_E")
        else:
            reasons.append("unresolved_kinetic_positivity_K_E_within_2SE")
    elif has_valid_ke and not ke_certified_2se:
        reasons.append("unresolved_kinetic_positivity_K_E_within_2SE")

    if row.get("contact_common_nonempty") is not True:
        reasons.append("empty_common_contact_interval_Eq4")
    elif has_canonical:
        if row.get("einstein_vacua_stationary") is not True or row.get("eq2_best_margin") is None:
            reasons.append("no_interior_stationary_Einstein_vacua_in_domain")
        else:
            eq2_m = float(row["eq2_best_margin"])
            eq2_se = float(row["eq2_best_margin_se"])
            if (eq2_m + 2.0 * eq2_se) < 0.0:
                reasons.append("violates_Einstein_frame_Eq2_over_all_admissible_contacts")
            elif eq2_m < 0.0:
                reasons.append("unresolved_Einstein_frame_Eq2_within_2SE")

    if has_canonical and mf_certified_2se and ke_certified_2se and float(row["R_lcb"]) > 1.0:
        reasons.append("exceeds_Cauchy_Schwarz_excursion_bound_R_lcb_gt_1")
    elif has_canonical and float(row["R_mean"]) > 1.0:
        reasons.append("unresolved_Cauchy_Schwarz_R_mean_gt_1_or_positivity_within_2SE")

    ext_gap = row.get("twist_exterior_min_gap")
    if not _is_real_num(ext_gap) or float(ext_gap) <= 0.02:
        reasons.append("exterior_bulk_gap_not_demonstrated")

    if row.get("crossed_spurious_wilson") is True:
        reasons.append("diagnostic_crosses_smooth_Wilson_threshold_neg_rW_over_ell")

    hard_reasons = [rs for rs in reasons if not rs.startswith("unresolved_") and not rs.startswith("diagnostic_")]
    if len(reasons) == 0:
        verdict = "KEEP_FOR_P57B"
    elif tier == "MUST_FAIL_CONTROL" and len(hard_reasons) > 0:
        verdict = "REJECTED_MUST_FAIL_CONTROL_AS_EXPECTED"
    elif len(hard_reasons) == 0:
        verdict = "UNRESOLVED_PRE_BVP"
    else:
        verdict = "REJECTED_PRE_BVP"
    return reasons, verdict


def _eval_einstein_profile_from_arrays(
    ss_arr: np.ndarray,
    mf_m: np.ndarray,
    kj_m: np.ndarray,
    tr_m: np.ndarray,
    z_m: np.ndarray,
    ss_scan: np.ndarray,
    L_unscaled_scan: np.ndarray,
    h0_unscaled: float,
    f_ch: float,
    k_bare: float,
    d_I_sq_cap_ref: float,
) -> dict[str, Any]:
    """
    Pure deterministic Einstein-frame profile evaluator shared identically between
    production aggregation (full ensemble + coupled jackknife replicates) and the
    standalone validator (reconstructing every summary from archived primitive arrays).
    """
    idx_c = int(np.argmin(np.abs(ss_arr)))
    mid_scan = len(ss_scan) // 2
    L_eff_scan = f_ch * L_unscaled_scan
    L0_eff = float(L_eff_scan[mid_scan])
    h0_eff = float(f_ch * h0_unscaled)
    h_eff = [
        (L0_eff - float(L_eff_scan[k])) / (float(ss_scan[k]) ** 2) if abs(ss_scan[k]) > 1e-12 else 0.0
        for k in range(len(ss_scan))
    ]
    c_lo_ens = float(max(0.0, h0_eff))
    c_hi_ens = float(min(max(h_eff[:mid_scan]), max(h_eff[mid_scan + 1 :])))
    contact_nonempty = bool(c_hi_ens > c_lo_ens + 1e-12)

    mf_core = float(mf_m[idx_c])
    mf_eff = (1.0 - f_ch) * mf_core + f_ch * mf_m
    kj_eff = f_ch * kj_m + k_bare * tr_m
    M0 = float(mf_eff[idx_c])
    idx_mf_min = int(np.argmin(mf_eff))
    out_d: dict[str, Any] = {
        "L0_eff": L0_eff,
        "h0_eff": h0_eff,
        "c_lo_ens": c_lo_ens,
        "c_hi_ens": c_hi_ens,
        "contact_nonempty": contact_nonempty,
        "einstein_vacua_stationary": False,
        "excursion_domain_type": (
            "nominal_domain_no_interior_vacua" if contact_nonempty else "nominal_domain_empty_contact_interval"
        ),
        "MF0": M0,
        "MF_min": float(mf_eff[idx_mf_min]),
        "s_at_MF_min": float(ss_arr[idx_mf_min]),
        "KJ0": float(kj_eff[idx_c]),
        "KE0": float("nan"),
        "KE_min": float("nan"),
        "s_at_KE_min": float("nan"),
        "d_I": float("nan"),
        "R": float("nan"),
        "R_min_over_c": float("nan"),
        "F_asym": float("nan"),
        "tv_lnF": float("nan"),
        "Z_neg_ratio": float("nan"),
        "Z_pos_ratio": float("nan"),
        "tv_lnZ": float("nan"),
        "eq2_lhs": float("nan"),
        "eq2_rhs": float("nan"),
        "eq2_margin": float("nan"),
        "c_best_eq2": float("nan"),
        "c_for_min_R": float("nan"),
        "s_vac_neg": float(ss_arr[0]),
        "s_vac_pos": float(ss_arr[-1]),
        "B_star_E": float("nan"),
        "J_star_E": float("nan"),
    }
    # Compute core K_E(0) whenever the core itself has positive local neighborhood MF > 0
    if M0 > 0.0 and idx_c > 0 and idx_c < len(ss_arr) - 1 and mf_eff[idx_c - 1] > 0.0 and mf_eff[idx_c + 1] > 0.0:
        ds_loc = ss_arr[idx_c + 1] - ss_arr[idx_c - 1]
        dlnf0 = (math.log(mf_eff[idx_c + 1] / M0) - math.log(mf_eff[idx_c - 1] / M0)) / ds_loc
        out_d["KE0"] = float(kj_eff[idx_c] + (4.0 * M0 / 3.0) * dlnf0 * dlnf0)

    z0 = float(z_m[idx_c])
    if z0 > 0.0 and float(np.min(z_m)) > 0.0:
        out_d["Z_neg_ratio"] = float(z_m[0] / z0)
        out_d["Z_pos_ratio"] = float(z_m[-1] / z0)
        out_d["tv_lnZ"] = float(np.sum(np.abs(np.diff(np.log(z_m)))))

    if M0 <= 0.0 or float(np.min(mf_eff)) <= 0.0:
        return out_d

    F_arr = mf_eff / M0
    lnF = np.log(F_arr)
    dlnF_ds = np.gradient(lnF, ss_arr, edge_order=2) if len(ss_arr) >= 3 else np.gradient(lnF, ss_arr)
    KE_arr = kj_eff / F_arr + (4.0 * M0 / 3.0) * (dlnF_ds ** 2)
    idx_ke_min = int(np.argmin(KE_arr))
    out_d["KE0"] = float(KE_arr[idx_c])
    out_d["KE_min"] = float(KE_arr[idx_ke_min])
    out_d["s_at_KE_min"] = float(ss_arr[idx_ke_min])
    out_d["F_asym"] = float(F_arr[0] / F_arr[-1])
    out_d["tv_lnF"] = float(np.sum(np.abs(np.diff(lnF))))

    # Strict zero-clipping rule: real canonical observables require K_E > 0 everywhere.
    if float(KE_arr[idx_ke_min]) <= 0.0:
        return out_d

    ss_fine = np.linspace(float(ss_arr[0]), float(ss_arr[-1]), 401)
    mid_f = len(ss_fine) // 2
    lnF_fine = spint.PchipInterpolator(ss_arr, lnF)(ss_fine)
    F_fine = np.exp(lnF_fine)
    KE_fine = spint.PchipInterpolator(ss_arr, KE_arr)(ss_fine)
    if float(np.min(KE_fine)) <= 0.0:
        return out_d
    ig_fine = np.sqrt(KE_fine / M0)
    cum_d = np.zeros_like(ss_fine)
    cum_d[1:] = np.cumsum(0.5 * (ig_fine[1:] + ig_fine[:-1]) * (ss_fine[1:] - ss_fine[:-1]))
    d_I_full = float(cum_d[-1])

    if contact_nonempty:
        # Strict R2-H1 rule: evaluate Einstein-frame potential U(s; c) across 101 contacts spanning
        # [c_lo + 1e-4*(c_hi - c_lo), c_hi - 1e-4*(c_hi - c_lo)] and require STRICT INTERIOR
        # stationary negative minima (0 < i_neg < mid_f, mid_f < i_pos < N-1).
        L_fine = spint.PchipInterpolator(ss_scan, L_eff_scan)(ss_fine)
        L0_f = float(L_fine[mid_f])
        span_c = c_hi_ens - c_lo_ens
        c_grid = np.linspace(c_lo_ens + 1e-4 * span_c, c_hi_ens - 1e-4 * span_c, 101)
        best_margin = -float("inf")
        best_eq2_rec: tuple[float, float, float, float, float, float] | None = None
        min_R_c = float("inf")
        best_minR_rec: tuple[float, float, float, float, float, float] | None = None
        for cv in c_grid:
            U_e = (L_fine - L0_f + float(cv) * (ss_fine ** 2)) / (F_fine ** (5.0 / 3.0))
            neg_cands = [i for i in range(1, mid_f) if U_e[i] < 0.0 and U_e[i] < U_e[i - 1] and U_e[i] <= U_e[i + 1]]
            pos_cands = [
                i for i in range(mid_f + 1, len(ss_fine) - 1) if U_e[i] < 0.0 and U_e[i] <= U_e[i - 1] and U_e[i] < U_e[i + 1]
            ]
            if not neg_cands or not pos_cands:
                continue
            i_neg = min(neg_cands, key=lambda idx_u: float(U_e[idx_u]))
            i_pos = min(pos_cands, key=lambda idx_u: float(U_e[idx_u]))
            u_neg = float(U_e[i_neg])
            u_pos = float(U_e[i_pos])
            b_neg = float(np.max(U_e[i_neg : mid_f + 1]))
            b_pos = float(np.max(U_e[mid_f : i_pos + 1]))
            b_star = max(b_neg, b_pos, 0.0)
            j_star = max(-u_neg, -u_pos, 0.0)
            if b_star <= 0.0 or j_star <= 0.0:
                continue
            delta_c = float(cum_d[i_pos] - cum_d[i_neg])
            r_k = math.sqrt(min(-u_neg, -u_pos) / max(-u_neg, -u_pos))
            lhs_c = j_star / (b_star + j_star)
            rhs_c = (4.0 * delta_c * delta_c) / (3.0 * (1.0 + r_k) ** 2)
            margin_c = rhs_c - lhs_c
            R_c = (delta_c * delta_c) / d_I_sq_cap_ref
            if R_c < min_R_c:
                min_R_c = R_c
                best_minR_rec = (
                    delta_c,
                    R_c,
                    float(cv),
                    float(ss_fine[i_neg]),
                    float(ss_fine[i_pos]),
                    float(F_fine[i_neg] / F_fine[i_pos]),
                )
            if margin_c > best_margin:
                best_margin = margin_c
                best_eq2_rec = (lhs_c, rhs_c, margin_c, float(cv), b_star, j_star)
        if best_minR_rec is not None and best_eq2_rec is not None:
            out_d["einstein_vacua_stationary"] = True
            out_d["excursion_domain_type"] = "interior_stationary_vacua_min_R_contact"
            out_d["d_I"] = best_minR_rec[0]
            out_d["R"] = best_minR_rec[1]
            out_d["R_min_over_c"] = best_minR_rec[1]
            out_d["c_for_min_R"] = best_minR_rec[2]
            out_d["s_vac_neg"] = best_minR_rec[3]
            out_d["s_vac_pos"] = best_minR_rec[4]
            out_d["F_asym"] = best_minR_rec[5]
            out_d["eq2_lhs"] = best_eq2_rec[0]
            out_d["eq2_rhs"] = best_eq2_rec[1]
            out_d["eq2_margin"] = best_eq2_rec[2]
            out_d["c_best_eq2"] = best_eq2_rec[3]
            out_d["B_star_E"] = best_eq2_rec[4]
            out_d["J_star_E"] = best_eq2_rec[5]
            return out_d

    # No interior stationary vacuum pair in domain (either empty contact interval or boundary-rolling potential):
    # report nominal-domain canonical excursion (exact lower bound on any wider excursion when K_E > 0) and null Eq. 2.
    out_d["d_I"] = d_I_full
    out_d["R"] = (d_I_full * d_I_full) / d_I_sq_cap_ref
    out_d["R_min_over_c"] = out_d["R"]
    return out_d


def _compute_excursion_and_decision(
    cid: str,
    spec: dict[str, Any],
    kind: str,
    scan_seeds: list[dict[str, Any]],
    resp_box1: list[dict[str, Any]],
    resp_box3: list[dict[str, Any]],
    cont_ref: dict[str, float],
    twist_agg: dict[str, list[dict[str, float]]],
    f_charged_override: float | None = None,
    k_bare_override: float | None = None,
) -> dict[str, Any]:
    """
    Aggregate matched-box seed measurements for one candidate row under antiperiodic AP5 twist:
      - Matched-seed Box3 loop potential L(s) and contact interval (c_lo, c_hi) co-varying inside
        every leave-one-out jackknife replicate alongside (MF, K_J, Z_J);
      - Strict zero-clipping Einstein-frame evaluation U(s; c) requiring strict interior stationary
        vacua for Eq. (2) and conservative minimum-R contact selection;
      - Exact endpoint masses recorded for post-pass 8-twist gap evaluation on Box1.
    """
    f_ch = float(spec["f_charged"]) if f_charged_override is None else float(f_charged_override)
    k_bare = float(spec["k_bare"]) if k_bare_override is None else float(k_bare_override)
    op_kind = spec["op_kind"]

    if op_kind == "PAIRED_COMMON":
        p0_ok = [s["cand_scans"][cid][kind]["pairs"][0]["contact_nonempty"] for s in scan_seeds]
        p1_ok = [s["cand_scans"][cid][kind]["pairs"][1]["contact_nonempty"] for s in scan_seeds]
        c_hi_0, _ = _mean_se([s["cand_scans"][cid][kind]["pairs"][0]["c_hi"] for s in scan_seeds])
        c_lo_0, _ = _mean_se([s["cand_scans"][cid][kind]["pairs"][0]["c_lo"] for s in scan_seeds])
        c_hi_1, _ = _mean_se([s["cand_scans"][cid][kind]["pairs"][1]["c_hi"] for s in scan_seeds])
        c_lo_1, _ = _mean_se([s["cand_scans"][cid][kind]["pairs"][1]["c_lo"] for s in scan_seeds])
        return {
            "candidate_id": cid,
            "regulator": kind,
            "tier": spec["tier"],
            "declared_cost": spec["declared_cost"],
            "contact_nonempty_count": int(sum(p0_ok) + sum(p1_ok)),
            "contact_interval_pair0": [c_lo_0, c_hi_0],
            "contact_interval_pair1": [c_lo_1, c_hi_1],
            "K_E_core_mean": 0.0,
            "R_mean": None,
            "R_lcb": None,
            "verdict": "REJECTED_MUST_FAIL_CONTROL_EMPTY_EQ4",
            "reasons": ["paired_common_spectrum_affine_ramps_fail_Eq4_by_concavity"],
        }

    if op_kind == "REPAIRED_3B":
        iso_max = max(s["iso_err_3b"] for s in scan_seeds)
        min_gf = min(s["cand_scans"][cid][kind]["min_gap_fermion"] for s in scan_seeds)
        return {
            "candidate_id": cid,
            "regulator": kind,
            "tier": spec["tier"],
            "declared_cost": spec["declared_cost"],
            "iso_err_3b_max": float(iso_max),
            "min_gap_fermion": float(min_gf),
            "R_mean": None,
            "R_lcb": None,
            "verdict": "REJECTED_MUST_FAIL_CONTROL_HOMOTOPY_OBSTRUCTION",
            "reasons": ["repaired_3B_is_isospectral_to_2xQ50_with_zero_protected_net_chiral_winding"],
        }

    resp_list = resp_box3 if (cid in resp_box3[0]["cand_out"]) else resp_box1
    primary_box_name = resp_list[0]["box"]
    d_I_sq_cap_ref = cont_ref["d_I_sq_cap_ref"]

    # Matched-seed homogeneous scans from the exact same seeds as the response profiles
    scans = [rs["scan_out"][cid][kind] for rs in resp_list]
    ss_scan = np.array(scans[0]["s_grid"], dtype=np.float64)
    mid_scan = len(ss_scan) // 2
    L_unscaled_mat = np.array([x["L_vals"] for x in scans], dtype=np.float64)
    h0_unscaled_arr = np.array([float(x["h0"]) for x in scans], dtype=np.float64)
    L_unscaled_ens = np.mean(L_unscaled_mat, axis=0)
    h0_unscaled_mean = float(np.mean(h0_unscaled_arr))

    L0_mean = float(L_unscaled_ens[mid_scan] * f_ch)
    _, L0_se = _mean_se([float(x["L0_raw"]) * f_ch for x in scans])
    Lp0_mean, Lp0_se = _mean_se([float(x["Lp0_oos"]) * f_ch for x in scans])
    Lp0_tstat = float(abs(Lp0_mean) / max(Lp0_se, 1e-18))
    h0_mean = float(h0_unscaled_mean * f_ch)
    _, h0_se = _mean_se([float(x["h0"]) * f_ch for x in scans])

    # Linear-detrended sensitivity check alongside common ensemble interval
    h_det = [
        (L0_mean + Lp0_mean * float(ss_scan[k]) - float(L_unscaled_ens[k] * f_ch)) / (float(ss_scan[k]) ** 2)
        if abs(ss_scan[k]) > 1e-12
        else 0.0
        for k in range(len(ss_scan))
    ]
    c_hi_det = float(min(max(h_det[:mid_scan]), max(h_det[mid_scan + 1 :])))
    c_lo_inter = float(max(float(x["c_lo"]) * f_ch for x in scans))
    c_hi_inter = float(min(float(x["c_hi"]) * f_ch for x in scans))
    nonempty_count = sum(1 for x in scans if x["contact_nonempty"])
    min_gb = min(x["min_gap_boson"] for x in scans)
    min_gf = min(x["min_gap_fermion"] for x in scans)

    def _extract_profile_arrays(rlist: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        profs = [sorted(rs["cand_out"][cid][kind], key=lambda p: p["s"]) for rs in rlist]
        ss_arr = np.array([p["s"] for p in profs[0]], dtype=np.float64)
        mf_mat = np.array([[p["MF"] for p in pr] for pr in profs], dtype=np.float64)
        kj_mat = np.array([[p["K_J_waves"]["q1z"]["K_J_loop"] for p in pr] for pr in profs], dtype=np.float64)
        tr_mat = np.array([[p["K_J_waves"]["q1z"]["tree_unit"] for p in pr] for pr in profs], dtype=np.float64)
        z_mat = np.array([[p["Z_J"] for p in pr] for pr in profs], dtype=np.float64)
        return ss_arr, mf_mat, kj_mat, tr_mat, z_mat

    def _jk_se(vals: list[float]) -> float:
        n_v = len(vals)
        if n_v < 2:
            return 0.0
        mu = sum(vals) / n_v
        return float(math.sqrt(((n_v - 1.0) / n_v) * sum((x - mu) ** 2 for x in vals)))

    ss_p, mf_mat, kj_mat, tr_mat, z_mat = _extract_profile_arrays(resp_list)
    n_s = mf_mat.shape[0]
    mf_ens_arr = np.mean(mf_mat, axis=0)
    kj_ens_arr = np.mean(kj_mat, axis=0)
    tr_ens_arr = np.mean(tr_mat, axis=0)
    z_ens_arr = np.mean(z_mat, axis=0)

    full_est = _eval_einstein_profile_from_arrays(
        ss_p, mf_ens_arr, kj_ens_arr, tr_ens_arr, z_ens_arr, ss_scan, L_unscaled_ens, h0_unscaled_mean, f_ch, k_bare, d_I_sq_cap_ref
    )
    c_lo_ens = float(full_est["c_lo_ens"])
    c_hi_ens = float(full_est["c_hi_ens"])
    contact_common_nonempty = bool(full_est["contact_nonempty"])
    contact_detrended_nonempty = bool(c_hi_det > c_lo_ens + 1e-12)

    # Coupled leave-one-out jackknife: L(s), h0, (c_lo, c_hi), U(s; c), MF, K_J, Z_J ALL co-vary on identical seeds
    jk_ests: list[dict[str, Any]] = []
    for drop_i in range(n_s):
        mask = [k for k in range(n_s) if k != drop_i]
        jk_ests.append(
            _eval_einstein_profile_from_arrays(
                ss_p,
                np.mean(mf_mat[mask], axis=0),
                np.mean(kj_mat[mask], axis=0),
                np.mean(tr_mat[mask], axis=0),
                np.mean(z_mat[mask], axis=0),
                ss_scan,
                np.mean(L_unscaled_mat[mask], axis=0),
                float(np.mean(h0_unscaled_arr[mask])),
                f_ch,
                k_bare,
                d_I_sq_cap_ref,
            )
        )

    # Independent Box1 6-seed matched-potential cross-check
    box1_R_ens: float | None = None
    box1_KE_min: float | None = None
    box1_MF_min: float | None = None
    if cid in resp_box1[0]["cand_out"]:
        ss_b1, mf_b1, kj_b1, tr_b1, z_b1 = _extract_profile_arrays(resp_box1)
        scans_b1 = [rs["scan_out"][cid][kind] for rs in resp_box1]
        ss_sc_b1 = np.array(scans_b1[0]["s_grid"], dtype=np.float64)
        L_b1_ens = np.mean(np.array([x["L_vals"] for x in scans_b1], dtype=np.float64), axis=0)
        h0_b1_m = float(np.mean([float(x["h0"]) for x in scans_b1]))
        b1_est = _eval_einstein_profile_from_arrays(
            ss_b1, np.mean(mf_b1, axis=0), np.mean(kj_b1, axis=0), np.mean(tr_b1, axis=0), np.mean(z_b1, axis=0),
            ss_sc_b1, L_b1_ens, h0_b1_m, f_ch, k_bare, d_I_sq_cap_ref,
        )
        if math.isfinite(b1_est["R"]):
            box1_R_ens = float(b1_est["R"])
        if math.isfinite(b1_est["KE_min"]):
            box1_KE_min = float(b1_est["KE_min"])
        if math.isfinite(b1_est["MF_min"]):
            box1_MF_min = float(b1_est["MF_min"])

    all_jk_mf_pos = bool(full_est["MF_min"] > 0.0 and all(x["MF_min"] > 0.0 for x in jk_ests))
    all_jk_ke_pos = bool(
        all_jk_mf_pos
        and math.isfinite(full_est["KE_min"])
        and full_est["KE_min"] > 0.0
        and all(math.isfinite(x["KE_min"]) and x["KE_min"] > 0.0 for x in jk_ests)
    )
    valid_R_jk = [float(x["R"]) for x in jk_ests if math.isfinite(x["R"])]
    valid_dI_jk = [float(x["d_I"]) for x in jk_ests if math.isfinite(x["d_I"])]
    valid_KE0_jk = [float(x["KE0"]) for x in jk_ests if math.isfinite(x["KE0"])]
    valid_KEmin_jk = [float(x["KE_min"]) for x in jk_ests if math.isfinite(x["KE_min"])]
    valid_MFmin_jk = [float(x["MF_min"]) for x in jk_ests if math.isfinite(x["MF_min"])]
    valid_eq2_jk = [float(x["eq2_margin"]) for x in jk_ests if x["einstein_vacua_stationary"] and math.isfinite(x["eq2_margin"])]

    has_valid_canonical = bool(all_jk_ke_pos and math.isfinite(full_est["R"]) and len(valid_R_jk) == n_s)
    R_mean = float(full_est["R"]) if has_valid_canonical else None
    R_se = _jk_se(valid_R_jk) if has_valid_canonical else None
    R_lcb = float(R_mean - 2.0 * R_se) if (R_mean is not None and R_se is not None) else None
    dI_mean = float(full_est["d_I"]) if has_valid_canonical else None
    dI_se = _jk_se(valid_dI_jk) if has_valid_canonical else None
    KE0_mean = float(full_est["KE0"]) if math.isfinite(full_est["KE0"]) else None
    KE0_se = _jk_se(valid_KE0_jk) if len(valid_KE0_jk) == n_s else None
    KE_min_val = float(full_est["KE_min"]) if math.isfinite(full_est["KE_min"]) else None
    KE_min_se = _jk_se(valid_KEmin_jk) if len(valid_KEmin_jk) == n_s else None
    MF_min_val = float(full_est["MF_min"])
    MF_min_se = _jk_se(valid_MFmin_jk)
    KJ0_mean = float(full_est["KJ0"])
    KJ0_se = _jk_se([float(x["KJ0"]) for x in jk_ests])
    MF0_mean = float(full_est["MF0"])
    MF0_se = _jk_se([float(x["MF0"]) for x in jk_ests])

    vac_stat = bool(full_est["einstein_vacua_stationary"] is True)
    has_eq2 = bool(has_valid_canonical and contact_common_nonempty and vac_stat and len(valid_eq2_jk) == n_s)
    eq2_lhs = float(full_est["eq2_lhs"]) if has_eq2 else None
    eq2_rhs = float(full_est["eq2_rhs"]) if has_eq2 else None
    eq2_margin = float(full_est["eq2_margin"]) if has_eq2 else None
    eq2_margin_se = _jk_se(valid_eq2_jk) if has_eq2 else None
    eq2_ok = bool(eq2_margin is not None and eq2_margin_se is not None and (eq2_margin + 2.0 * eq2_margin_se) >= 0.0) if has_eq2 else None

    # Exact endpoint masses (for exact 8-twist finite-graph singular gap post-pass on Box1)
    s_vn = float(full_est["s_vac_neg"])
    s_vp = float(full_est["s_vac_pos"])
    cal_by_used = float(scans[0]["by_used"])
    m_vn, _, _, _, _ = _eval_cand_maps(spec, s_vn, cal_by_used)
    m_vp, _, _, _, _ = _eval_cand_maps(spec, s_vp, cal_by_used)
    rw_over_ell = float(spec["r_W"]) / ELL_GRAPH
    w_mult = 2.0 if op_kind == "3A" else 4.0

    def _analytic_gap_lb(mv: float) -> float:
        if mv >= 0.0:
            return float(mv)
        return float(max(0.0, abs(mv) - w_mult * rw_over_ell))

    ext_gap_lb = min(_analytic_gap_lb(m_vn), _analytic_gap_lb(m_vp))
    m_path = [spec["mc"] + spec["y"] * sv - spec["a_f"] * sv * sv for sv in np.linspace(s_vn, s_vp, 41)]
    m_lo_p, m_hi_p = min(m_path), max(m_path)
    in_band_pts = [r["min_gap_worst"] for r in twist_agg[op_kind] if m_lo_p <= r["m"] <= m_hi_p] if op_kind in ("3A", "R2") else [1.0]
    twist_interior_gap = float(min(in_band_pts)) if in_band_pts else 1.0
    crossed_spurious_wilson = bool(min(m_vn, m_vp) <= -rw_over_ell)

    row: dict[str, Any] = {
        "candidate_id": cid,
        "regulator": kind,
        "tier": spec["tier"],
        "declared_cost": spec["declared_cost"],
        "primary_box": primary_box_name,
        "f_charged": f_ch,
        "k_bare": k_bare,
        "L0_raw_mean": L0_mean,
        "L0_raw_se": L0_se,
        "Lp0_oos_mean": Lp0_mean,
        "Lp0_oos_se": Lp0_se,
        "Lp0_oos_tstat": Lp0_tstat,
        "h0_mean": h0_mean,
        "h0_se": h0_se,
        "contact_interval_common": [c_lo_ens, c_hi_ens],
        "contact_interval_detrended_hi": c_hi_det,
        "contact_interval_seed_intersection": [c_lo_inter, c_hi_inter],
        "contact_common_nonempty": contact_common_nonempty,
        "contact_detrended_nonempty": contact_detrended_nonempty,
        "contact_nonempty_seeds": f"{nonempty_count}/{len(scans)}",
        "contact_all_nonempty": bool(nonempty_count == len(scans)),
        "einstein_vacua_stationary": vac_stat,
        "excursion_domain_type": str(full_est["excursion_domain_type"]),
        "s_extrema_einstein": [s_vn, s_vp],
        "m_at_extrema": [float(m_vn), float(m_vp)],
        "B_star_einstein": float(full_est["B_star_E"]) if has_eq2 else None,
        "J_star_einstein": float(full_est["J_star_E"]) if has_eq2 else None,
        "c_best_eq2": float(full_est["c_best_eq2"]) if has_eq2 else None,
        "c_for_min_R": float(full_est["c_for_min_R"]) if (has_valid_canonical and vac_stat and math.isfinite(full_est["c_for_min_R"])) else None,
        "eq2_lhs": eq2_lhs,
        "eq2_rhs": eq2_rhs,
        "eq2_best_margin": eq2_margin,
        "eq2_best_margin_se": eq2_margin_se,
        "eq2_ok": eq2_ok,
        "K_J_core_mean": KJ0_mean,
        "K_J_core_se": KJ0_se,
        "K_E_core_mean": KE0_mean,
        "K_E_core_se": KE0_se,
        "K_E_min_across_profile": KE_min_val,
        "K_E_min_se": KE_min_se,
        "s_at_K_E_min": float(full_est["s_at_KE_min"]) if math.isfinite(full_est["s_at_KE_min"]) else None,
        "K_E_min_box1": box1_KE_min,
        "all_jk_KE_positive": all_jk_ke_pos,
        "MF_core_mean": MF0_mean,
        "MF_core_se": MF0_se,
        "MF_min_across_profile": MF_min_val,
        "MF_min_se": MF_min_se,
        "s_at_MF_min": float(full_est["s_at_MF_min"]),
        "MF_min_box1": box1_MF_min,
        "all_jk_MF_positive": all_jk_mf_pos,
        "F_neg_over_F_pos_mean": float(full_est["F_asym"]) if math.isfinite(full_est["F_asym"]) else None,
        "Z_neg_over_Z0_mean": float(full_est["Z_neg_ratio"]) if math.isfinite(full_est["Z_neg_ratio"]) else None,
        "Z_pos_over_Z0_mean": float(full_est["Z_pos_ratio"]) if math.isfinite(full_est["Z_pos_ratio"]) else None,
        "TV_lnZ_mean": float(full_est["tv_lnZ"]) if math.isfinite(full_est["tv_lnZ"]) else None,
        "TV_lnF_mean": float(full_est["tv_lnF"]) if math.isfinite(full_est["tv_lnF"]) else None,
        "min_gap_boson": float(min_gb),
        "min_gap_fermion": float(min_gf),
        "twist_core_min_gap": None,
        "twist_exterior_min_gap": None,
        "twist_gap_note": "exact_endpoint_mass_8_twist_Box1_diagnostic_not_all_twist_topological_proof",
        "analytic_exterior_gap_lb": float(ext_gap_lb),
        "twist_interior_min_gap": float(twist_interior_gap),
        "crossed_spurious_wilson": crossed_spurious_wilson,
        "d_I_mean": dI_mean,
        "d_I_se": dI_se,
        "d_I_cap_ref": float(cont_ref["d_I_cap_ref"]),
        "R_mean": R_mean,
        "R_se": R_se,
        "R_lcb": R_lcb,
        "R_lcb_note": "two_SE_coupled_jackknife_screening_statistic_unclipped_conditional_on_calibration_grid_and_stencil",
        "R_min_over_admissible_c": float(full_est["R_min_over_c"]) if (has_valid_canonical and math.isfinite(full_est["R_min_over_c"])) else None,
        "R_jk_samples": [float(x) for x in valid_R_jk] if has_valid_canonical else [],
        "R_box1_ens": box1_R_ens,
        "ell_s_over_W_max_implied": float(6.0 / (dI_mean * dI_mean)) if (dI_mean is not None and dI_mean > 1e-12) else None,
        "ensemble_profile_summary": {
            "s": [float(x) for x in ss_p],
            "MF_mean": [float(x) for x in mf_ens_arr],
            "K_J_mean": [float(x) for x in kj_ens_arr],
            "tree_unit_mean": [float(x) for x in tr_ens_arr],
            "Z_J_mean": [float(x) for x in z_ens_arr],
            "scan_s": [float(x) for x in ss_scan],
            "scan_L_mean": [float(x) for x in L_unscaled_ens],
        },
        "verdict": "",
        "reasons": [],
    }
    return row


def run_p57a_numerical(cont_ref: dict[str, float], workers: int) -> dict[str, Any]:
    t0 = time.perf_counter()

    # Step 1: Calibration ensemble (4 dedicated seeds under AP5 twist, never reused in production)
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        cal_res = list(ex.map(_worker_calibrate_tadpole, [(s, CAL_SPEC) for s in range(CAL_SPEC["n_seeds"])]))
    cal_keys = list(cal_res[0]["by"].keys())
    by_cal_map: dict[str, float] = {}
    by_cal_se: dict[str, float] = {}
    for k in cal_keys:
        m_v, s_v = _mean_se([r["by"][k] for r in cal_res])
        by_cal_map[k] = m_v
        by_cal_se[k] = s_v

    # Step 2: Box1 production scan across 6 fresh out-of-sample seeds under AP5 twist
    box1_args = [(s, BOX_SPECS["Box1"], by_cal_map) for s in range(BOX_SPECS["Box1"]["n_seeds"])]
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        box1_scans = list(ex.map(_worker_box1_seed_scan, box1_args))

    # Aggregate twist gap curves across Box1 seeds
    twist_agg: dict[str, list[dict[str, float]]] = {"3A": [], "R2": []}
    for op_tag in ("3A", "R2"):
        n_m = len(box1_scans[0]["twist_gaps"][op_tag])
        for idx_m in range(n_m):
            mv = box1_scans[0]["twist_gaps"][op_tag][idx_m]["m"]
            vals = [s["twist_gaps"][op_tag][idx_m]["min_gap_all_twists"] for s in box1_scans]
            m_g, se_g = _mean_se(vals)
            twist_agg[op_tag].append({"m": mv, "min_gap_mean": m_g, "min_gap_se": se_g, "min_gap_worst": float(min(vals))})

    # Aggregate optical quartic discriminator across Box1 seeds (6 channels + per-seed triples for exact reconstruction)
    quartic_agg: dict[str, Any] = {
        "scope_note": "Finite-wave AP5 optical discriminator at q_em*ell = 1.0210176; uniform-field conversion is conditional on locality and sign separation does not by itself establish single-cone propagation.",
        "q_em_ell": float((2.0 * math.pi / BOX_SPECS["Box1"]["Ls"][0]) * ELL_GRAPH),
    }
    for ch in (
        "tri_loop_local",
        "det_bos_K0_m1p5",
        "det_ferm_rW0_m1p5",
        "det_eq_3A_K0_m1p5",
        "det_eq_3A_K0_core",
        "det_c2b_3A_K0_core",
    ):
        seed_triples = [
            [float(s["quartic"][ch]["C_40"]), float(s["quartic"][ch]["C_04"]), float(s["quartic"][ch]["C_22"])]
            for s in box1_scans
        ]
        c40_m, c40_se = _mean_se([t[0] for t in seed_triples])
        c04_m, c04_se = _mean_se([t[1] for t in seed_triples])
        c22_m, c22_se = _mean_se([t[2] for t in seed_triples])
        sym_rat_m, sym_rat_se = _mean_se([s["quartic"][ch]["symmetrized_2C22_over_C40_plus_C04"] for s in box1_scans])
        lit_rat_m, lit_rat_se = _mean_se([s["quartic"][ch]["literal_C22_over_C40"] for s in box1_scans])
        sd_t4_m, sd_t4_se = _mean_se([s["quartic"][ch]["self_dual_t4"] for s in box1_scans])
        sd_m, sd_se = _mean_se([s["quartic"][ch]["self_dual_ratio"] for s in box1_scans])
        quartic_agg[ch] = {
            "seed_triples": seed_triples,
            "C_40_mean": c40_m,
            "C_40_se": c40_se,
            "C_04_mean": c04_m,
            "C_04_se": c04_se,
            "C_22_mean": c22_m,
            "C_22_se": c22_se,
            "symmetrized_2C22_over_C40_plus_C04_mean": sym_rat_m,
            "symmetrized_2C22_over_C40_plus_C04_se": sym_rat_se,
            "literal_C22_over_C40_mean": lit_rat_m,
            "literal_C22_over_C40_se": lit_rat_se,
            "self_dual_t4_mean": sd_t4_m,
            "self_dual_t4_se": sd_t4_se,
            "self_dual_ratio_mean": sd_m,
            "self_dual_ratio_se": sd_se,
        }

    # Step 3: Linked bare response measurements across full [-s_max, +s_max] domains on Box3/Box1 + core on Box2/BoxRes
    # Resolve the interior Wilson branch band on C2b (17 pts: +-0.95, +-1.00, +-1.05, +-1.10) and C3 (13 pts: +-0.95, +-1.05).
    eval_points_all: dict[str, list[float]] = {
        "C0a_Kill_EvenSlots": [-1.0, -0.5, 0.0, 0.5, 1.0],
        "C1_Strict_SignedLinear_3A": [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5],
        "C2a_Diag_TwoCross_3A_InWindow": [-1.0, -0.8, -0.6, -0.3, 0.0, 0.3, 0.6, 0.8, 1.0],
        "C2b_Diag_TwoCross_3A_DeepNeg": [
            -2.0, -1.6, -1.2, -1.1, -1.05, -1.0, -0.95, -0.6, 0.0, 0.6, 0.95, 1.0, 1.05, 1.1, 1.2, 1.6, 2.0
        ],
        "C2c_Diag_KaplanCore_3A": [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5],
        "C3_Diag_TwoCross_R2": [-2.0, -1.6, -1.2, -1.05, -0.95, -0.6, 0.0, 0.6, 0.95, 1.05, 1.2, 1.6, 2.0],
    }
    eval_points_core_scaling: dict[str, list[float]] = {
        "C0a_Kill_EvenSlots": [0.0],
        "C1_Strict_SignedLinear_3A": [0.0],
        "C2b_Diag_TwoCross_3A_DeepNeg": [0.0],
        "C2c_Diag_KaplanCore_3A": [0.0],
        "C3_Diag_TwoCross_R2": [0.0],
    }
    # Schedule heaviest Box3 seeds first (LPT) so Box1/Box2/BoxRes complete in parallel with zero tail latency
    linked_tasks: list[tuple[Any, ...]] = []
    for bname, ev_map in (
        ("Box3", eval_points_all),
        ("Box1", eval_points_all),
        ("Box2", eval_points_core_scaling),
        ("BoxRes", eval_points_core_scaling),
    ):
        bspec = BOX_SPECS[bname]
        for s_i in range(bspec["n_seeds"]):
            linked_tasks.append((bname, s_i, bspec, by_cal_map, ev_map))

    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        linked_raw = list(ex.map(_worker_linked_response_seed, linked_tasks))

    by_box: dict[str, list[dict[str, Any]]] = {"Box1": [], "Box2": [], "Box3": [], "BoxRes": []}
    for r in linked_raw:
        by_box[r["box"]].append(r)
    for bname in by_box:
        by_box[bname].sort(key=lambda r: r["seed"])
        for r in by_box[bname]:
            if "C2b_Diag_TwoCross_3A_DeepNeg" in r["cand_out"]:
                r["cand_out"]["C4_Relax_NeutralPlusCharged"] = r["cand_out"]["C2b_Diag_TwoCross_3A_DeepNeg"]
                r["cand_out"]["C5_Relax_TreeKineticOrderField"] = r["cand_out"]["C2b_Diag_TwoCross_3A_DeepNeg"]
            if "C2b_Diag_TwoCross_3A_DeepNeg" in r["scan_out"]:
                r["scan_out"]["C4_Relax_NeutralPlusCharged"] = r["scan_out"]["C2b_Diag_TwoCross_3A_DeepNeg"]
                r["scan_out"]["C5_Relax_TreeKineticOrderField"] = r["scan_out"]["C2b_Diag_TwoCross_3A_DeepNeg"]

    # Step 4: Finite-box AP5 fixed-density matched-momentum (+-15%), isotropy (+-15%), and single-step +33.3% density (+-20%) screen
    kj_scaling: dict[str, Any] = {
        "scope_note": "Finite-box AP5 fixed-density matched-momentum (+-15%), isotropy (+-15%), and single-step +33.3% density sensitivity (+-20% screening threshold) screen; NOT a thermodynamic or continuum convergence proof.",
    }
    for cid_sc in ("C1_Strict_SignedLinear_3A", "C2b_Diag_TwoCross_3A_DeepNeg", "C2c_Diag_KaplanCore_3A", "C3_Diag_TwoCross_R2"):
        kj_scaling[cid_sc] = {}
        for kind in ("log", "K0"):
            q_pts: list[dict[str, float]] = []
            # Order: 0=Box3 q1z, 1=Box2 q1z, 2=Box1 q1z, 3=Box3 q2z, 4=Box3 q1x0, 5=BoxRes q1z
            for bname, wkey in (
                ("Box3", "q1z"),
                ("Box2", "q1z"),
                ("Box1", "q1z"),
                ("Box3", "q2z"),
                ("Box3", "q1x0"),
                ("BoxRes", "q1z"),
            ):
                rows_b = by_box[bname]
                vals_tot, vals_b, vals_f = [], [], []
                q_ell_v = 0.0
                q_v = 0.0
                for rb in rows_b:
                    p0 = [p for p in rb["cand_out"][cid_sc][kind] if abs(p["s"]) < 1e-12][0]
                    w = p0["K_J_waves"][wkey]
                    vals_tot.append(w["K_J_loop"])
                    vals_b.append(w["K_B"])
                    vals_f.append(w["K_F"])
                    q_ell_v = w["q_ell"]
                    q_v = w["q"]
                mt, st = _mean_se(vals_tot)
                mb, _ = _mean_se(vals_b)
                mf, _ = _mean_se(vals_f)
                q_pts.append(
                    {
                        "box": bname,
                        "wave": wkey,
                        "q": q_v,
                        "q_ell": q_ell_v,
                        "K_J_mean": mt,
                        "K_J_se": st,
                        "K_B_mean": mb,
                        "K_F_mean": mf,
                    }
                )
            fd_pts = q_pts[:3]
            xs = np.array([p["q"] ** 2 for p in fd_pts], dtype=np.float64)
            ys = np.array([p["K_J_mean"] for p in fd_pts], dtype=np.float64)
            ses = np.array([p["K_J_se"] for p in fd_pts], dtype=np.float64)
            x_bar = float(np.mean(xs))
            sxx = float(np.sum((xs - x_bar) ** 2))
            slope_k4 = float(np.sum((xs - x_bar) * (ys - float(np.mean(ys)))) / sxx)
            intercept_ir = float(np.mean(ys) - slope_k4 * x_bar)
            a_weights = (1.0 / len(xs)) - x_bar * (xs - x_bar) / sxx
            intercept_se = float(math.sqrt(float(np.sum((a_weights * ses) ** 2))))

            def _ratio_se(num_m: float, num_s: float, den_m: float, den_s: float) -> tuple[float, float]:
                if abs(den_m) <= 1e-18:
                    return 0.0, 0.0
                rat = float(num_m / den_m)
                rse = float(abs(rat) * math.hypot(num_s / max(abs(num_m), 1e-30), den_s / abs(den_m)))
                return rat, rse

            vol_ratio_q2, vol_ratio_se = _ratio_se(q_pts[3]["K_J_mean"], q_pts[3]["K_J_se"], q_pts[2]["K_J_mean"], q_pts[2]["K_J_se"])
            iso_ratio, iso_ratio_se = _ratio_se(q_pts[4]["K_J_mean"], q_pts[4]["K_J_se"], q_pts[3]["K_J_mean"], q_pts[3]["K_J_se"])
            res_ratio, res_ratio_se = _ratio_se(q_pts[5]["K_J_mean"], q_pts[5]["K_J_se"], q_pts[1]["K_J_mean"], q_pts[1]["K_J_se"])
            res_shift_se = float(
                (q_pts[5]["K_J_mean"] - q_pts[1]["K_J_mean"]) / max(math.hypot(q_pts[5]["K_J_se"], q_pts[1]["K_J_se"]), 1e-30)
            )
            ir_ok = bool(
                intercept_ir > 0.0
                and (intercept_ir - 2.0 * intercept_se) > 0.0
                and fd_pts[0]["K_J_mean"] > 0.0
                and 0.85 <= vol_ratio_q2 <= 1.15
                and 0.85 <= iso_ratio <= 1.15
                and 0.80 <= res_ratio <= 1.20
            )
            kj_scaling[cid_sc][kind] = {
                "points": q_pts,
                "free_q4_fit_K_J_IR": float(intercept_ir),
                "free_q4_fit_K_J_IR_se": float(intercept_se),
                "free_q4_fit_K4_slope": float(slope_k4),
                "matched_q_volume_ratio_B3q2_over_B1q1": float(vol_ratio_q2),
                "matched_q_volume_ratio_se": float(vol_ratio_se),
                "isotropy_ratio_B3x0_over_B3q2": float(iso_ratio),
                "isotropy_ratio_se": float(iso_ratio_se),
                "resolution_ratio_Res_over_B2": float(res_ratio),
                "resolution_ratio_se": float(res_ratio_se),
                "resolution_shift_in_se": float(res_shift_se),
                "ir_screen_passed": ir_ok,
            }

    # Step 5: Build complete candidate decision table (10 primary rows x 2 regulators) + conditional relaxation sweeps
    decision_table: list[dict[str, Any]] = []
    for spec in CANDIDATE_SPECS:
        cid = spec["id"]
        for kind in ("log", "K0"):
            row = _compute_excursion_and_decision(
                cid, spec, kind, box1_scans, by_box["Box1"], by_box["Box3"], cont_ref, twist_agg
            )
            decision_table.append(row)

    c4_spec = [s for s in CANDIDATE_SPECS if s["id"] == "C4_Relax_NeutralPlusCharged"][0]
    c5_spec = [s for s in CANDIDATE_SPECS if s["id"] == "C5_Relax_TreeKineticOrderField"][0]
    c4_sweep_k0 = [
        _compute_excursion_and_decision(
            "C4_Relax_NeutralPlusCharged", c4_spec, "K0", box1_scans, by_box["Box1"], by_box["Box3"], cont_ref, twist_agg, f_charged_override=fv
        )
        for fv in c4_spec["f_sweep"]
    ]
    c4_sweep_log = [
        _compute_excursion_and_decision(
            "C4_Relax_NeutralPlusCharged", c4_spec, "log", box1_scans, by_box["Box1"], by_box["Box3"], cont_ref, twist_agg, f_charged_override=fv
        )
        for fv in c4_spec["f_sweep"]
    ]
    c5_sweep_k0 = [
        _compute_excursion_and_decision(
            "C5_Relax_TreeKineticOrderField", c5_spec, "K0", box1_scans, by_box["Box1"], by_box["Box3"], cont_ref, twist_agg, k_bare_override=kv
        )
        for kv in c5_spec["k_bare_sweep"]
    ]
    c5_sweep_log = [
        _compute_excursion_and_decision(
            "C5_Relax_TreeKineticOrderField", c5_spec, "log", box1_scans, by_box["Box1"], by_box["Box3"], cont_ref, twist_agg, k_bare_override=kv
        )
        for kv in c5_spec["k_bare_sweep"]
    ]

    # Step 5b: Exact 8-twist Box1 singular-gap evaluation at EVERY candidate's exact endpoint & core masses (R2-H4)
    spec_by_id = {sp_c["id"]: sp_c for sp_c in CANDIDATE_SPECS}
    all_op_rows = [
        r
        for r in (decision_table + c4_sweep_k0 + c4_sweep_log + c5_sweep_k0 + c5_sweep_log)
        if "contact_common_nonempty" in r
    ]
    unique_mass_queries: set[tuple[str, float]] = set()
    for r in all_op_rows:
        op_k = spec_by_id[r["candidate_id"]]["op_kind"]
        if op_k in ("3A", "R2"):
            unique_mass_queries.add((op_k, round(float(spec_by_id[r["candidate_id"]]["mc"]), 8)))
            unique_mass_queries.add((op_k, round(float(r["m_at_extrema"][0]), 8)))
            unique_mass_queries.add((op_k, round(float(r["m_at_extrema"][1]), 8)))
    query_list = sorted(unique_mass_queries)
    with cf.ProcessPoolExecutor(max_workers=workers) as ex:
        exact_twist_raw = list(
            ex.map(_worker_exact_twist_gaps, [(s, BOX_SPECS["Box1"], query_list) for s in range(BOX_SPECS["Box1"]["n_seeds"])])
        )
    exact_twist_raw.sort(key=lambda x: x["seed"])
    exact_endpoint_twist_gaps: dict[str, Any] = {}
    for op_k, mv in query_list:
        gkey = f"{op_k}|{mv:.8f}"
        s_vals = [float(x["gaps"][gkey]) for x in exact_twist_raw]
        gm, gse = _mean_se(s_vals)
        exact_endpoint_twist_gaps[gkey] = {
            "op_kind": op_k,
            "m": float(mv),
            "seed_min_gaps": s_vals,
            "min_gap_mean": gm,
            "min_gap_se": gse,
            "min_gap_worst": float(min(s_vals)),
        }
    for r in all_op_rows:
        sp_c = spec_by_id[r["candidate_id"]]
        op_k = sp_c["op_kind"]
        k_core = f"{op_k}|{round(float(sp_c['mc']), 8):.8f}"
        k_vn = f"{op_k}|{round(float(r['m_at_extrema'][0]), 8):.8f}"
        k_vp = f"{op_k}|{round(float(r['m_at_extrema'][1]), 8):.8f}"
        r["twist_core_min_gap"] = float(exact_endpoint_twist_gaps[k_core]["min_gap_worst"])
        r["twist_exterior_min_gap"] = float(
            min(exact_endpoint_twist_gaps[k_vn]["min_gap_worst"], exact_endpoint_twist_gaps[k_vp]["min_gap_worst"])
        )
        reasons, verdict = _reconstruct_noncontrol_verdict(r)
        r["reasons"] = reasons
        r["verdict"] = verdict

    # Collect compact summary diagnostics
    max_pure_gauge_err = max(s["pure_gauge_err"] for s in box1_scans)
    max_iso_err_3b = max(s["iso_err_3b"] for s in box1_scans)
    min_comm_dr_norm = min(s["comm_dr_norm"] for s in box1_scans)
    max_tt_picard_res = max(r["max_tt_picard_res"] for r in linked_raw)
    max_tt_half_sym_err = max(r["max_tt_half_sym_err"] for r in linked_raw)
    fd_verify_s0 = box1_scans[0]["fd_verify"]
    rho_std = float(BOX_SPECS["Box1"]["N"] / math.prod(BOX_SPECS["Box1"]["Ls"]))
    box_deg_summary = {
        bname: {
            "N": BOX_SPECS[bname]["N"],
            "Ls": BOX_SPECS[bname]["Ls"],
            "density": float(BOX_SPECS[bname]["N"] / math.prod(BOX_SPECS[bname]["Ls"])),
            "q1z_ell": float(2.0 * math.pi * ELL_GRAPH / BOX_SPECS[bname]["Ls"][4]),
            "mean_deg": float(np.mean([r["mean_deg"] for r in by_box[bname]])),
            "min_deg": float(min(r["min_deg"] for r in by_box[bname])),
        }
        for bname in ("Box1", "Box2", "Box3", "BoxRes")
    }

    survivors = [r["candidate_id"] + ":" + r["regulator"] for r in decision_table if r["verdict"] == "KEEP_FOR_P57B"]

    return {
        "boundary_condition": {
            "name": "Antiperiodic_AP5_real_pi_twist",
            "twist_vec": [float(x) for x in TWIST_AP5],
            "rationale": "Real (-1)^{sum n_wrap} antiperiodic Bloch signs preserve exact C- and T-parity while eliminating the 1/Vol periodic k=0 zero-mode artifact and BoxRes near-singular fermion mode, improving matched-momentum volume agreement.",
        },
        "tree_hopping_normalization": {
            "operator": "combinatorial_pair_difference_L_pair = (2/ell^2)*(diag(W_real @ 1) - W_real)",
            "constant_mode_annihilation": "exact_L_pair_1_eq_0",
            "micro_to_continuum_K_bare_over_k_micro": float(rho_std * ELL_GRAPH * ELL_GRAPH),
        },
        "calibration": {
            "n_seeds": CAL_SPEC["n_seeds"],
            "by_cal_mean": by_cal_map,
            "by_cal_se": by_cal_se,
            "scope_note": "Calibration ratios b/y are held fixed during out-of-sample production; calibration SE is not propagated into production jackknife SEs, and C2c log retains an out-of-sample linear tadpole residual.",
        },
        "box_geometry_summary": box_deg_summary,
        "diagnostics": {
            "max_pure_gauge_err": float(max_pure_gauge_err),
            "max_iso_err_repaired3b": float(max_iso_err_3b),
            "min_comm_DR_norm": float(min_comm_dr_norm),
            "max_tt_picard_res": float(max_tt_picard_res),
            "max_tt_half_sym_err": float(max_tt_half_sym_err),
            "fd_vs_eigenbasis_seed0": fd_verify_s0,
        },
        "twist_gap_curves": twist_agg,
        "exact_endpoint_twist_gaps": exact_endpoint_twist_gaps,
        "optical_quartic_box1": quartic_agg,
        "kj_ir_scaling": kj_scaling,
        "decision_table": decision_table,
        "relaxation_sweeps": {
            "scope_note": "Conditional sensitivity calculations at fixed deep-negative C2b bare profile with explicit multiplicity scaling L_eff=f_ch*L for inert-neutral C4 and zero-constant-mode pair-difference Laplacian (K_bare/k_micro = rho*ell^2) for C5; responsive neutrals and explicit total-action N_mult-vs-g scaling remain open.",
            "C4_f_charged_K0": c4_sweep_k0,
            "C4_f_charged_log": c4_sweep_log,
            "C5_k_bare_K0": c5_sweep_k0,
            "C5_k_bare_log": c5_sweep_log,
        },
        "p57a_survivors_for_p57b": survivors,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# P57A_4: DERIVED VERIFICATION GATES (G1 - G6) & DEFENSIVE VALIDATOR
# ==============================================================================


def evaluate_gates(
    upstream: dict[str, Any],
    p1: dict[str, Any],
    p23: dict[str, Any],
) -> dict[str, Any]:
    diag = p23["diagnostics"]
    fd0 = diag["fd_vs_eigenbasis_seed0"]
    dt = p23["decision_table"]
    q_opt = p23["optical_quartic_box1"]
    kj_sc = p23["kj_ir_scaling"]
    sw = p23["relaxation_sweeps"]

    # G1: All 7 SymPy/quadrature/BVP-IVP checks + upstream pins + production TT Picard/half-link symmetry verified
    g1 = bool(
        upstream.get("verified") is True
        and upstream.get("probe54_run_valid") is True
        and upstream.get("probe56_run_valid") is True
        and p1.get("all_passed") is True
        and p1.get("passed_count") == 7
        and _is_real_num(diag.get("max_tt_picard_res"))
        and float(diag["max_tt_picard_res"]) < 1e-10
        and _is_real_num(diag.get("max_tt_half_sym_err"))
        and float(diag["max_tt_half_sym_err"]) < 1e-10
    )

    # G2: All 3 mandatory must-fail controls cleanly rejected for their exact mathematical reasons
    c0a_rows = [r for r in dt if r["candidate_id"] == "C0a_Kill_EvenSlots"]
    c0b_rows = [r for r in dt if r["candidate_id"] == "C0b_Kill_PairedAffine"]
    c0c_rows = [r for r in dt if r["candidate_id"] == "C0c_Kill_Repaired3B"]
    g2 = bool(
        len(c0a_rows) == 2
        and all(
            r["verdict"] == "REJECTED_MUST_FAIL_CONTROL_AS_EXPECTED"
            and _is_real_num(r.get("K_E_core_mean"))
            and abs(float(r["K_E_core_mean"])) < 1e-12
            and r.get("contact_common_nonempty") is False
            for r in c0a_rows
        )
        and len(c0b_rows) == 2
        and all(
            r["verdict"] == "REJECTED_MUST_FAIL_CONTROL_EMPTY_EQ4"
            and r.get("reasons") == ["paired_common_spectrum_affine_ramps_fail_Eq4_by_concavity"]
            and r["contact_nonempty_count"] == 0
            for r in c0b_rows
        )
        and len(c0c_rows) == 2
        and all(
            r["verdict"] == "REJECTED_MUST_FAIL_CONTROL_HOMOTOPY_OBSTRUCTION"
            and r.get("reasons") == ["repaired_3B_is_isospectral_to_2xQ50_with_zero_protected_net_chiral_winding"]
            and r["iso_err_3b_max"] < 1e-12
            for r in c0c_rows
        )
        and diag["min_comm_DR_norm"] > 1.0
    )

    # G3: Exact eigenbasis K_J vs paired finite-difference step-halving verification + pure-gauge Ward
    g3 = bool(
        diag["max_pure_gauge_err"] < 1e-12
        and abs(fd0["C0a_Kill_EvenSlots"]["log"]["eig_pi_diff"]) < 1e-14
        and abs(fd0["C0a_Kill_EvenSlots"]["log"]["fd_extrap"]) < 1e-8
        and abs(fd0["C0a_Kill_EvenSlots"]["K0"]["eig_pi_diff"]) < 1e-14
        and abs(fd0["C0a_Kill_EvenSlots"]["K0"]["fd_extrap"]) < 1e-8
        and fd0["C2b_Diag_TwoCross_3A_DeepNeg"]["log"]["rel_err_eig_vs_fd"] < 1e-4
        and fd0["C2b_Diag_TwoCross_3A_DeepNeg"]["K0"]["rel_err_eig_vs_fd"] < 1e-4
    )

    # G4: Finite-box AP5 fixed-density matched-momentum (+-15%), isotropy (+-15%), & single-step +33.3% density (+-20%) screen
    g4 = bool(
        all(
            kj_sc[cid][kind]["ir_screen_passed"] is True
            and len(kj_sc[cid][kind]["points"]) == 6
            for cid in ("C1_Strict_SignedLinear_3A", "C2b_Diag_TwoCross_3A_DeepNeg", "C2c_Diag_KaplanCore_3A", "C3_Diag_TwoCross_R2")
            for kind in ("log", "K0")
        )
    )

    # G5: Finite-wave optical quartic sign separation under C-parity-preserving AP5=(pi)^5 (q_em*ell = 1.021):
    #     (a) contractible 3-hop simple-area loop reproduces C_40 < 0 and 0.75 < 2*C_22/(C_40+C_04) < 1.25 (+1 obstruction),
    #     (b) opposite-sign Pauli C_22 flip between bosons (<0) and naive Dirac r_W=0 (>0) at m=1.50, and
    #     (c) full equal-DOF 3A determinant at m=1.50 achieves C_40 < 0, C_22 > 0, and 2*C_22/(C_40+C_04) < -0.50.
    tri_r = q_opt["tri_loop_local"]["symmetrized_2C22_over_C40_plus_C04_mean"]
    eq_3a_r = q_opt["det_eq_3A_K0_m1p5"]["symmetrized_2C22_over_C40_plus_C04_mean"]
    g5 = bool(
        q_opt["tri_loop_local"]["C_40_mean"] < 0.0
        and 0.75 < tri_r < 1.25
        and q_opt["det_bos_K0_m1p5"]["C_22_mean"] < 0.0
        and q_opt["det_ferm_rW0_m1p5"]["C_22_mean"] > 0.0
        and q_opt["det_eq_3A_K0_m1p5"]["C_40_mean"] < 0.0
        and q_opt["det_eq_3A_K0_m1p5"]["C_22_mean"] > 0.0
        and eq_3a_r < -0.50
    )

    # G6: Complete 20-row candidate decision table + dual-regulator conditional sweeps, zero clipped K_E,
    #     exact endpoint 8-twist gaps, exact verdict reconstruction, and positive core MF(0) on all non-control rows.
    non_ctrl = [r for r in dt if r["tier"] != "MUST_FAIL_CONTROL"]
    g6 = bool(
        len(dt) == 20
        and len(non_ctrl) == 14
        and len(p23.get("exact_endpoint_twist_gaps", {})) > 0
        and all(
            _is_real_num(r.get("MF_core_mean"))
            and float(r["MF_core_mean"]) > 0.0
            and _is_real_num(r.get("twist_exterior_min_gap"))
            and r["verdict"] in ("KEEP_FOR_P57B", "REJECTED_PRE_BVP", "UNRESOLVED_PRE_BVP")
            and _reconstruct_noncontrol_verdict(r) == (r["reasons"], r["verdict"])
            and (
                (r["all_jk_KE_positive"] is True and _is_real_num(r["R_mean"]) and _is_real_num(r["R_lcb"]))
                or (r["all_jk_KE_positive"] is False and r["R_mean"] is None and r["R_lcb"] is None)
            )
            for r in non_ctrl
        )
        and len(sw["C4_f_charged_K0"]) == 4
        and len(sw["C4_f_charged_log"]) == 4
        and len(sw["C5_k_bare_K0"]) == 3
        and len(sw["C5_k_bare_log"]) == 3
    )

    gates = {
        "G1_sympy_bvp_proofs_and_upstream_pins": g1,
        "G2_three_mandatory_must_fail_controls": g2,
        "G3_eigenbasis_vs_fd_kj_and_pure_gauge_ward": g3,
        "G4_multibox_ap5_fixed_density_and_resolution_screen": g4,
        "G5_optical_quartic_simple_area_vs_full_det": g5,
        "G6_complete_unclipped_einstein_decision_table": g6,
    }
    return {
        "gates": gates,
        "passed_count": sum(1 for v in gates.values() if v),
        "total_count": len(gates),
        "all_passed": all(gates.values()),
    }


def format_stdout(doc: dict[str, Any]) -> str:
    p1 = doc["modules"]["P57A_1_symbolic"]
    p23 = doc["modules"]["P57A_2_3_numerical"]
    p4 = doc["modules"]["P57A_4_gates"]
    up = doc["provenance"]["upstream_pins"]
    ref = up["continuum_reference"]
    diag = p23["diagnostics"]
    q_opt = p23["optical_quartic_box1"]
    lines: list[str] = []
    lines.append("=" * 112)
    lines.append(f"PROBE 57A ({doc['probe_id']}): S02 SINGLE-RULE DISCRETE GRAIN UNIFICATION PREFLIGHT FALSIFICATION")
    lines.append("=" * 112)
    lines.append(f"Run Valid        : {doc['run_valid']} ({p4['passed_count']}/{p4['total_count']} gates)")
    lines.append(f"Payload SHA-256  : {doc['payload_sha256']}")
    lines.append(f"Envelope Digest  : {doc['envelope_digest']}")
    lines.append(
        f"Upstream Pins OK : {up['verified']} | Ref V2B_ZeroEps: H={ref['H_ref']:.5f} "
        f"ell_s/H={ref['ell_s_over_H_ref']:.3f} d_I_cap={ref['d_I_cap_ref']:.5f} F-/F+={ref['F_ratio_ref']:.4f}"
    )
    lines.append("")
    t1 = p1["proofs"]["T1_cauchy_schwarz_excursion_tension_and_htt"]
    lines.append(
        f"[P57A_1] Symbolic, Quadrature & BVP-IVP Checks (T1-T7): {p1['passed_count']}/{p1['total_count']} passed "
        f"(obx1_d2B={t1['oblique_x1_bvp_dirac_d2_err']:.2e}, obmix_ep01={t1['oblique_mix_bvp_dirac_d2_err_ep001']:.2e}, pic10={t1['picard10_max_res']:.2e})"
    )
    for name, item in p1["proofs"].items():
        lines.append(f"  - {name} [{item['proof_type']}]: passed={item['passed']}")
    t2 = p1["proofs"]["T2_common_mass_continuum_obstruction_and_neutral_split"]
    lines.append(
        f"  Continuum Caps: b=0.5 -> ell_s/W<={t2['max_ells_over_W_twofold_drop']:.3f} | "
        f"ref ell_s/H -> Z_face>={100.0*t2['min_sym_Z_retention_at_ref_ratio']:.2f}% | "
        f"inert neutral f<={t2['inert_neutral_f_max_for_b0p5']:.5f} vs f>={t2['inert_neutral_f_min_for_F_ratio']:.5f} (empty={t2['neutral_window_empty']})"
    )
    lines.append("")
    lines.append("[P57A_2] 5D RGG Geometry (AP5 Antiperiodic Twist), Calibration (4 seeds), Ward, FD & Sampled 8-Twist Gaps:")
    for bname, binfo in p23["box_geometry_summary"].items():
        lines.append(
            f"  {bname:6s}: N={binfo['N']:3d} Ls={binfo['Ls']} rho={binfo['density']:.4f} "
            f"q1z*ell={binfo['q1z_ell']:.4f} deg={binfo['mean_deg']:.2f} (min={binfo['min_deg']:.2f})"
        )
    fd_c0 = diag["fd_vs_eigenbasis_seed0"]["C0a_Kill_EvenSlots"]
    fd_c2 = diag["fd_vs_eigenbasis_seed0"]["C2b_Diag_TwoCross_3A_DeepNeg"]
    lines.append(
        f"  Ward pure_gauge={diag['max_pure_gauge_err']:.2e} | Rep3B iso_err={diag['max_iso_err_repaired3b']:.2e} "
        f"|[D,R]|={diag['min_comm_DR_norm']:.2f} | TT pic10={diag['max_tt_picard_res']:.2e} hsym={diag['max_tt_half_sym_err']:.2e}"
    )
    lines.append(
        f"  Eig-vs-FD(s0): C0a_even log={fd_c0['log']['fd_extrap']:.2e} K0={fd_c0['K0']['fd_extrap']:.2e} | "
        f"C2b rel_err log={fd_c2['log']['rel_err_eig_vs_fd']:.2e} K0={fd_c2['K0']['rel_err_eig_vs_fd']:.2e} | "
        f"K_bare/k_micro={p23['tree_hopping_normalization']['micro_to_continuum_K_bare_over_k_micro']:.8f}"
    )
    for op_t in ("3A", "R2"):
        g_str = " ".join(f"{r['m']:+.2f}:{r['min_gap_worst']:.3f}" for r in p23["twist_gap_curves"][op_t])
        lines.append(f"  8-Twist Min-Gap ({op_t}): {g_str}")
    lines.append("")
    lines.append("[P57A_3a] Finite-Box AP5 IR K_J Screen (Matched-q Vol, Isotropy, +33% Res) & Optical Quartic (q*ell=1.021):")
    for cid_sc in ("C1_Strict_SignedLinear_3A", "C2b_Diag_TwoCross_3A_DeepNeg", "C2c_Diag_KaplanCore_3A", "C3_Diag_TwoCross_R2"):
        reg_d = p23["kj_ir_scaling"][cid_sc]
        s_l = reg_d["log"]
        s_k = reg_d["K0"]
        lines.append(
            f"  {cid_sc:30s} | log: IR={s_l['free_q4_fit_K_J_IR']:+.3e}+-{s_l['free_q4_fit_K_J_IR_se']:.2e} "
            f"vol={s_l['matched_q_volume_ratio_B3q2_over_B1q1']:.3f} iso={s_l['isotropy_ratio_B3x0_over_B3q2']:.3f} "
            f"res={s_l['resolution_ratio_Res_over_B2']:.3f}+-{s_l['resolution_ratio_se']:.3f} | "
            f"K0: IR={s_k['free_q4_fit_K_J_IR']:+.3e}+-{s_k['free_q4_fit_K_J_IR_se']:.2e} "
            f"vol={s_k['matched_q_volume_ratio_B3q2_over_B1q1']:.3f} res={s_k['resolution_ratio_Res_over_B2']:.3f}+-{s_k['resolution_ratio_se']:.3f}"
        )
    for ch in ("tri_loop_local", "det_bos_K0_m1p5", "det_ferm_rW0_m1p5", "det_eq_3A_K0_m1p5", "det_eq_3A_K0_core", "det_c2b_3A_K0_core"):
        q = q_opt[ch]
        lines.append(
            f"  Optical {ch:18s}: C_40={q['C_40_mean']:+.4e} C_22={q['C_22_mean']:+.4e} "
            f"SD_t4={q['self_dual_t4_mean']:+.4e}+-{q['self_dual_t4_se']:.2e} "
            f"2C22/(C40+C04)={q['symmetrized_2C22_over_C40_plus_C04_mean']:+.3f}+-{q['symmetrized_2C22_over_C40_plus_C04_se']:.3f} "
            f"(C22/C40={q['literal_C22_over_C40_mean']:+.3f})"
        )
    lines.append("")
    lines.append("[P57A_3b] Candidate Pre-BVP Decision Table (Matched-Box Unclipped Einstein-Frame Excursion & Screening R):")
    lines.append(
        "  Candidate                      Reg  Eq4    K_E(0)     MF(0)    K_E_min     d_I      R +- SE (2SE-LCB)    Verdict"
    )
    for r in p23["decision_table"]:
        cid = r["candidate_id"]
        reg = r["regulator"]
        if "contact_common_nonempty" not in r:
            eq4_s = "0/12" if "contact_nonempty_count" in r else "n/a"
            lines.append(f"  {cid:30s} {reg:3s}  {eq4_s:5s}  {'--':9s}  {'--':7s}  {'--':10s}  {'--':7s}  {'--':20s}  {r['verdict']}")
        else:
            eq4_s = "YES" if r["contact_common_nonempty"] else "NO"
            ke_s = f"{r['K_E_core_mean']:+.2e}" if _is_real_num(r.get("K_E_core_mean")) else f"{'--':9s}"
            mf_s = f"{r['MF_core_mean']:.4f}" if _is_real_num(r.get("MF_core_mean")) else f"{'--':7s}"
            kmin_s = f"{r['K_E_min_across_profile']:+.2e}" if _is_real_num(r.get("K_E_min_across_profile")) else f"{'undef(MF)':10s}"
            if r["R_mean"] is None:
                lines.append(f"  {cid:30s} {reg:3s}  {eq4_s:5s}  {ke_s:9s}  {mf_s:7s}  {kmin_s:10s}  {'undef':7s}  {'undef':20s}  {r['verdict']}")
            else:
                r_s = f"{r['R_mean']:6.2f}+-{r['R_se']:4.2f} ({r['R_lcb']:5.2f})"
                lines.append(
                    f"  {cid:30s} {reg:3s}  {eq4_s:5s}  {ke_s:9s}  {mf_s:7s}  {kmin_s:10s}  {r['d_I_mean']:7.4f}  {r_s:20s}  {r['verdict']}"
                )

    def _fmt(v: Any, spec_f: str) -> str:
        return format(float(v), spec_f) if _is_real_num(v) else "undef"

    for skey, slabel in (
        ("C4_f_charged_K0", "C4 (f_charged, K0)"),
        ("C4_f_charged_log", "C4 (f_charged, log)"),
    ):
        lines.append(f"  Conditional Sweep {slabel}:")
        for r in p23["relaxation_sweeps"][skey]:
            lines.append(
                f"    f={_fmt(r['f_charged'], '.2f')}: F-/F+={_fmt(r['F_neg_over_F_pos_mean'], '.4f')} "
                f"KE_min={_fmt(r['K_E_min_across_profile'], '+.2e')} d_I={_fmt(r['d_I_mean'], '.4f')} "
                f"R={_fmt(r['R_mean'], '.2f')}+-{_fmt(r['R_se'], '.2f')} (LCB={_fmt(r['R_lcb'], '.2f')}) -> {r['verdict']}"
            )
    for skey, slabel in (
        ("C5_k_bare_K0", "C5 (K_bare, K0)"),
        ("C5_k_bare_log", "C5 (K_bare, log)"),
    ):
        lines.append(f"  Conditional Sweep {slabel}:")
        for r in p23["relaxation_sweeps"][skey]:
            lines.append(
                f"    K_bare={_fmt(r['k_bare'], '.2f')}: KE(0)={_fmt(r['K_E_core_mean'], '+.2e')} "
                f"KE_min={_fmt(r['K_E_min_across_profile'], '+.2e')} d_I={_fmt(r['d_I_mean'], '.4f')} "
                f"R={_fmt(r['R_mean'], '.2f')}+-{_fmt(r['R_se'], '.2f')} (LCB={_fmt(r['R_lcb'], '.2f')}) -> {r['verdict']}"
            )
    lines.append(f"  P57A Survivors Promoted to P57B: {p23['p57a_survivors_for_p57b']}")
    lines.append("")
    lines.append("[P57A_4] Gate Summary:")
    for gk, gv in p4["gates"].items():
        lines.append(f"  - {gk}: {gv}")
    lines.append(f"Runtime (s): {doc['runtime_s']:.3f}")
    lines.append("=" * 112)
    return "\n".join(lines) + "\n"


def _loads_strict_no_dupes(raw_text: str) -> Any:
    def _reject_dup_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key: {k}")
            out[k] = v
        return out
    return json.loads(raw_text, object_pairs_hook=_reject_dup_keys)


def validate_results_doc(doc: Any, companion_stdout_bytes: bytes | None = None) -> tuple[bool, bool, list[str]]:
    """
    Strict defensive standalone validator: type-exact, script-hash-checked, digest-recomputing,
    upstream-reference-checking, T1/T2/T6-checking, AP5/hopping-checking, optical seed-reconstructing,
    OLS-and-geometry-reconstructing, full Einstein-profile-reconstructing, and stdout-verifying.
    """
    errors: list[str] = []
    if type(doc) is not dict:
        return False, False, ["root document must be a JSON object"]
    req_top = {"probe_id", "run_valid", "runtime_s", "payload_sha256", "envelope_digest", "provenance", "modules", "open_seams"}
    if set(doc.keys()) != req_top:
        errors.append(f"top-level keys mismatch: got {sorted(doc.keys())}")
        return False, False, errors
    if doc["probe_id"] != SCHEMA_VERSION:
        errors.append(f"probe_id mismatch: {doc['probe_id']}")
    if type(doc["run_valid"]) is not bool:
        errors.append("run_valid must be bool")
    if not _is_real_num(doc["runtime_s"]) or float(doc["runtime_s"]) < 0.0:
        errors.append("runtime_s invalid")
    if type(doc["payload_sha256"]) is not str or not _HEX64_RE.fullmatch(doc["payload_sha256"]):
        errors.append("payload_sha256 invalid hex64")
    if type(doc["envelope_digest"]) is not str or not _HEX64_RE.fullmatch(doc["envelope_digest"]):
        errors.append("envelope_digest invalid hex64")

    # Check provenance (including exact on-disk script_sha256 equality)
    prov = doc["provenance"]
    if type(prov) is not dict:
        errors.append("provenance must be dict")
        return False, False, errors
    req_prov = {"script_sha256", "python_version", "numpy_version", "scipy_version", "sympy_version", "platform", "warnoptions", "workers", "upstream_pins"}
    if set(prov.keys()) != req_prov:
        errors.append(f"provenance keys mismatch: {sorted(prov.keys())}")
        return False, False, errors
    if type(prov["script_sha256"]) is not str or not _HEX64_RE.fullmatch(prov["script_sha256"]):
        errors.append("script_sha256 invalid")
    elif SCRIPT_PATH.is_file() and prov["script_sha256"] != _file_sha256(SCRIPT_PATH):
        errors.append("script_sha256 does not match current script file")
    for vk in ("python_version", "numpy_version", "scipy_version", "sympy_version"):
        if type(prov[vk]) is not str or not _VER_RE.fullmatch(prov[vk]):
            errors.append(f"{vk} invalid")
    if type(prov["platform"]) is not str or len(prov["platform"]) == 0:
        errors.append("platform invalid")
    if not _check_warnoptions_strict(prov["warnoptions"]):
        errors.append("warnoptions not strict -W error")
    if type(prov["workers"]) is not int or prov["workers"] < 1 or prov["workers"] > _MAX_WORKERS:
        errors.append("workers invalid")

    up = prov["upstream_pins"]
    req_up = {
        "verified",
        "probe54_json_sha256",
        "probe54_payload_sha256",
        "probe54_run_valid",
        "probe56_json_sha256",
        "probe56_payload_sha256",
        "probe56_run_valid",
        "continuum_reference",
    }
    if type(up) is not dict or set(up.keys()) != req_up:
        errors.append("upstream_pins keys mismatch")
        return False, False, errors
    if up["verified"] is not True or up["probe54_run_valid"] is not True or up["probe56_run_valid"] is not True:
        errors.append("upstream_pins run_valid/verified must all be True")
    if up["probe54_json_sha256"] != PROBE54_JSON_SHA256 or up["probe54_payload_sha256"] != PROBE54_PAYLOAD_SHA256:
        errors.append("probe54 pin mismatch")
    if up["probe56_json_sha256"] != PROBE56_JSON_SHA256 or up["probe56_payload_sha256"] != PROBE56_PAYLOAD_SHA256:
        errors.append("probe56 pin mismatch")
    cref = up["continuum_reference"]
    req_cref = {
        "H_ref",
        "k_minus_ref",
        "k_plus_ref",
        "k_sum_ref",
        "ell_s_ref",
        "ell_s_over_H_ref",
        "F_ratio_ref",
        "M50_cubed_ref",
        "gamma_ir_ref",
        "d_I_sq_cap_ref",
        "d_I_cap_ref",
    }
    if type(cref) is not dict or set(cref.keys()) != req_cref or not all(_is_real_num(v) for v in cref.values()):
        errors.append("continuum_reference schema/values invalid")
        return False, False, errors
    # Strictly positive physical reference scales (closes R2-H2 opposite-curvature sign bypass)
    for pos_k in ("H_ref", "k_minus_ref", "k_plus_ref", "k_sum_ref", "ell_s_ref", "ell_s_over_H_ref", "F_ratio_ref", "M50_cubed_ref", "gamma_ir_ref"):
        if float(cref[pos_k]) <= 0.0:
            errors.append(f"continuum_reference nonpositive {pos_k}")
    if abs((float(cref["k_minus_ref"]) + float(cref["k_plus_ref"])) - float(cref["k_sum_ref"])) > 1e-12:
        errors.append("continuum_reference k_sum_ref mismatch")
    if float(cref["k_sum_ref"]) > 0.0 and float(cref["H_ref"]) > 0.0:
        if abs((2.0 / float(cref["k_sum_ref"])) - float(cref["ell_s_ref"])) > 1e-10:
            errors.append("continuum_reference ell_s_ref mismatch")
        if abs((float(cref["ell_s_ref"]) / float(cref["H_ref"])) - float(cref["ell_s_over_H_ref"])) > 1e-10:
            errors.append("continuum_reference ell_s_over_H_ref mismatch")
        if abs((3.0 * float(cref["H_ref"]) * float(cref["k_sum_ref"])) - float(cref["d_I_sq_cap_ref"])) > 1e-12:
            errors.append("continuum_reference d_I_sq_cap_ref mismatch")
        if abs(math.sqrt(float(cref["d_I_sq_cap_ref"])) - float(cref["d_I_cap_ref"])) > 1e-12:
            errors.append("continuum_reference d_I_cap_ref mismatch")
    if PROBE54_JSON.is_file() and PROBE56_JSON.is_file():
        live_up = _check_upstream_pins()
        if not live_up.get("verified") or live_up["continuum_reference"] != cref:
            errors.append("continuum_reference disagrees with pinned on-disk Probe 54 / Probe 56 files")

    # Check modules structure, finite nonnegative module runtime_s, and no stray runtime_s
    mods = doc["modules"]
    if type(mods) is not dict or set(mods.keys()) != {"P57A_1_symbolic", "P57A_2_3_numerical", "P57A_4_gates"}:
        errors.append("modules keys mismatch")
        return False, False, errors

    def _scan_stray_runtime(obj: Any, path: str) -> None:
        if type(obj) is dict:
            for k, v in obj.items():
                if k == "runtime_s":
                    if path not in ("", "modules.P57A_1_symbolic", "modules.P57A_2_3_numerical"):
                        errors.append(f"stray runtime_s at {path}.{k}")
                    elif not _is_real_num(v) or float(v) < 0.0:
                        errors.append(f"invalid runtime_s at {path}.{k}")
                _scan_stray_runtime(v, f"{path}.{k}" if path else k)
        elif type(obj) is list:
            for idx, v in enumerate(obj):
                _scan_stray_runtime(v, f"{path}[{idx}]")

    _scan_stray_runtime(doc, "")

    if doc["open_seams"] != OPEN_SEAMS:
        errors.append("open_seams does not match frozen OPEN_SEAMS")

    try:
        if _compute_payload_sha256(doc) != doc["payload_sha256"]:
            errors.append("payload_sha256 mismatch")
        if _compute_envelope_digest(doc) != doc["envelope_digest"]:
            errors.append("envelope_digest mismatch")
    except Exception as exc:
        errors.append(f"digest recomputation failed: {exc}")
        return False, False, errors

    # Independent scientific reconstruction of P57A_1, P57A_2_3, sweeps, optical, OLS fits, profiles, and P57A_4
    try:
        p1 = mods["P57A_1_symbolic"]
        p23 = mods["P57A_2_3_numerical"]
        p4 = mods["P57A_4_gates"]
        if type(p1) is not dict or type(p23) is not dict or type(p4) is not dict:
            errors.append("module entries must be dicts")
            return False, False, errors
        if not _is_real_num(p1.get("runtime_s")) or float(p1["runtime_s"]) < 0.0:
            errors.append("P57A_1 missing/invalid runtime_s")
        if not _is_real_num(p23.get("runtime_s")) or float(p23["runtime_s"]) < 0.0:
            errors.append("P57A_2_3 missing/invalid runtime_s")

        # Verify P57A_1 summary, T1 BVP/moment/Picard thresholds, T2 reference bounds, and T6
        exp_p1_keys = {
            "T1_cauchy_schwarz_excursion_tension_and_htt",
            "T2_common_mass_continuum_obstruction_and_neutral_split",
            "T3_contact_interval_paired_affine_and_3a_wilson_sign",
            "T4_diag_cancellation_zero_core_stiffness_and_divdiff",
            "T5_nonuniform_3a_homotopy_nogo_and_1d_chain",
            "T6_warped_logarithmic_leakage_and_proca_higgs_kill",
            "T7_optical_quartic_discriminator_and_simple_area_obstruction",
        }
        if type(p1.get("proofs")) is not dict or set(p1["proofs"].keys()) != exp_p1_keys:
            errors.append("P57A_1 proofs keys mismatch")
        else:
            p1_cnt = sum(1 for v in p1["proofs"].values() if type(v) is dict and v.get("passed") is True)
            if p1.get("passed_count") != p1_cnt or p1.get("total_count") != 7 or p1.get("all_passed") is not (p1_cnt == 7):
                errors.append("P57A_1 summary mismatch")
            t1_d = p1["proofs"]["T1_cauchy_schwarz_excursion_tension_and_htt"]
            if type(t1_d) is dict and t1_d.get("passed") is True:
                t1_bounds = (
                    ("cheb_wh1_moment_err", 1e-12),
                    ("cheb_wh2_moment_err", 1e-12),
                    ("cheb_wf_moment_err", 1e-12),
                    ("picard10_max_res", 1e-12),
                    ("horiz_bvp_dist_err_over_eps2", 1e-6),
                    ("horiz_bvp_dirac_d2_err", 1e-6),
                    ("oblique_x1_bvp_dist_err_over_eps2", 1e-6),
                    ("oblique_x1_bvp_spin_err_over_eps2", 1e-6),
                    ("oblique_x1_bvp_dirac_d2_err", 1e-6),
                    ("oblique_x1_bvp_kernel_d2_err", 1e-6),
                    ("oblique_mix_bvp_dist_err_over_eps2", 1e-6),
                    ("oblique_mix_bvp_dirac_d2_err_ep004", 2e-5),
                    ("oblique_mix_bvp_dirac_d2_err_ep001", 1e-6),
                )
                for tk, tlim in t1_bounds:
                    tv = t1_d.get(tk)
                    if not _is_real_num(tv) or float(tv) < 0.0 or float(tv) >= tlim:
                        errors.append(f"T1 numerical threshold violated for {tk}={tv}")
                mr = t1_d.get("oblique_mix_magnus_eps2_ratio")
                if not _is_real_num(mr) or not (3.9 < float(mr) < 4.1):
                    errors.append(f"T1 oblique_mix_magnus_eps2_ratio out of bounds: {mr}")
            t2_d = p1["proofs"]["T2_common_mass_continuum_obstruction_and_neutral_split"]
            if type(t2_d) is dict:
                r_ref = float(cref["ell_s_over_H_ref"])
                fr_ref = float(cref["F_ratio_ref"])
                exp_tv = math.sqrt(96.0 / (13.0 * r_ref))
                exp_fmax = 6.0 / (r_ref * 16.0 * 0.5 * (1.0 - math.sqrt(0.5)) ** 2)
                exp_fmin = 1.0 - 1.0 / fr_ref
                if abs(float(t2_d.get("max_tv_lnZ_at_ref_ratio", -1.0)) - exp_tv) > 1e-10:
                    errors.append("T2 max_tv_lnZ disagrees with continuum_reference")
                if abs(float(t2_d.get("inert_neutral_f_max_for_b0p5", -1.0)) - exp_fmax) > 1e-10:
                    errors.append("T2 inert_neutral_f_max disagrees with continuum_reference")
                if abs(float(t2_d.get("inert_neutral_f_min_for_F_ratio", -1.0)) - exp_fmin) > 1e-10:
                    errors.append("T2 inert_neutral_f_min disagrees with continuum_reference")
                if t2_d.get("passed") is True and (not _is_real_num(t2_d.get("quadrature_max_rel_err")) or float(t2_d["quadrature_max_rel_err"]) >= 1e-11):
                    errors.append("T2 quadrature_max_rel_err exceeds threshold")
            t6_d = p1["proofs"]["T6_warped_logarithmic_leakage_and_proca_higgs_kill"]
            if type(t6_d) is dict and t6_d.get("passed") is True:
                lrs = t6_d.get("leak_rows")
                if type(lrs) is not list or len(lrs) == 0 or not _is_real_num(lrs[-1].get("rel_err")) or float(lrs[-1]["rel_err"]) >= 1e-12 or t6_d.get("proca_ibp_residual") != "0":
                    errors.append("T6 numerical/symbolic pass thresholds violated")

        # Verify AP5 boundary condition (closes R2-H2 periodic twist bypass)
        bc = p23.get("boundary_condition")
        if type(bc) is not dict or bc.get("name") != "Antiperiodic_AP5_real_pi_twist":
            errors.append("boundary_condition name must be Antiperiodic_AP5_real_pi_twist")
        else:
            tv_bc = bc.get("twist_vec")
            if type(tv_bc) is not list or len(tv_bc) != 5 or not all(_is_real_num(x) and abs(float(x) - math.pi) < 1e-12 for x in tv_bc):
                errors.append("boundary_condition twist_vec must equal [pi]*5")

        # Verify exact microscopic hopping normalization K_bare / k_micro = rho * ell^2 (R2-M1)
        rho_std = float(BOX_SPECS["Box1"]["N"] / math.prod(BOX_SPECS["Box1"]["Ls"]))
        thn = p23.get("tree_hopping_normalization")
        if type(thn) is not dict or not _is_real_num(thn.get("micro_to_continuum_K_bare_over_k_micro")) or abs(float(thn["micro_to_continuum_K_bare_over_k_micro"]) - rho_std * ELL_GRAPH * ELL_GRAPH) > 1e-12:
            errors.append("tree_hopping_normalization micro_to_continuum_K_bare_over_k_micro mismatch")

        # Reconstruct all 6 optical quartic channels from archived per-seed triples (closes R2-H2 optical fabrication)
        q_opt = p23.get("optical_quartic_box1")
        exp_opt_chs = (
            "tri_loop_local",
            "det_bos_K0_m1p5",
            "det_ferm_rW0_m1p5",
            "det_eq_3A_K0_m1p5",
            "det_eq_3A_K0_core",
            "det_c2b_3A_K0_core",
        )
        if type(q_opt) is not dict or not all(ch in q_opt for ch in exp_opt_chs):
            errors.append("optical_quartic_box1 missing required channels")
        else:
            for ch in exp_opt_chs:
                qd = q_opt[ch]
                st = qd.get("seed_triples") if type(qd) is dict else None
                if type(st) is not list or len(st) != BOX_SPECS["Box1"]["n_seeds"] or not all(type(t) is list and len(t) == 3 and all(_is_real_num(x) for x in t) for t in st):
                    errors.append(f"optical_quartic_box1[{ch}] invalid seed_triples")
                    continue
                c40_s = [float(t[0]) for t in st]
                c04_s = [float(t[1]) for t in st]
                c22_s = [float(t[2]) for t in st]
                sym_s = [t[2] / (0.5 * (t[0] + t[1])) if abs(0.5 * (t[0] + t[1])) > 1e-18 else 0.0 for t in st]
                lit_s = [t[2] / t[0] if abs(t[0]) > 1e-18 else 0.0 for t in st]
                sd_s = [t[0] + t[1] + t[2] for t in st]
                sdr_s = [(t[0] + t[1] + t[2]) / abs(0.5 * (t[0] + t[1])) if abs(0.5 * (t[0] + t[1])) > 1e-18 else 0.0 for t in st]
                for key_p, arr_p in (
                    ("C_40", c40_s),
                    ("C_04", c04_s),
                    ("C_22", c22_s),
                    ("symmetrized_2C22_over_C40_plus_C04", sym_s),
                    ("literal_C22_over_C40", lit_s),
                    ("self_dual_t4", sd_s),
                    ("self_dual_ratio", sdr_s),
                ):
                    mm, mse = _mean_se(arr_p)
                    if (
                        not _is_real_num(qd.get(f"{key_p}_mean"))
                        or not _is_real_num(qd.get(f"{key_p}_se"))
                        or abs(mm - float(qd[f"{key_p}_mean"])) > 1e-10
                        or abs(mse - float(qd[f"{key_p}_se"])) > 1e-10
                    ):
                        errors.append(f"optical_quartic_box1[{ch}] {key_p} disagrees with seed_triples")

        # Validate exact_endpoint_twist_gaps primitive table
        etg = p23.get("exact_endpoint_twist_gaps")
        if type(etg) is not dict or len(etg) == 0:
            errors.append("exact_endpoint_twist_gaps missing/empty")
        else:
            for gkey, gval in etg.items():
                if type(gval) is not dict:
                    errors.append(f"exact_endpoint_twist_gaps[{gkey}] must be dict")
                    continue
                sg = gval.get("seed_min_gaps")
                if type(sg) is not list or len(sg) != BOX_SPECS["Box1"]["n_seeds"] or not all(_is_real_num(x) and float(x) >= 0.0 for x in sg):
                    errors.append(f"exact_endpoint_twist_gaps[{gkey}] invalid seed_min_gaps")
                    continue
                gm, gse = _mean_se([float(x) for x in sg])
                gw = min(float(x) for x in sg)
                if (
                    not _is_real_num(gval.get("min_gap_mean"))
                    or not _is_real_num(gval.get("min_gap_se"))
                    or not _is_real_num(gval.get("min_gap_worst"))
                    or abs(gm - float(gval["min_gap_mean"])) > 1e-12
                    or abs(gse - float(gval["min_gap_se"])) > 1e-12
                    or abs(gw - float(gval["min_gap_worst"])) > 1e-12
                ):
                    errors.append(f"exact_endpoint_twist_gaps[{gkey}] summary disagrees with seed_min_gaps")

        # Reconstruct all 8 OLS IR regressions, exact box/wave/q geometry, and ratio SEs (closes R2-H2 #8)
        kj_sc = p23.get("kj_ir_scaling")
        exp_sc_cids = ("C1_Strict_SignedLinear_3A", "C2b_Diag_TwoCross_3A_DeepNeg", "C2c_Diag_KaplanCore_3A", "C3_Diag_TwoCross_R2")
        exp_kj_geom = [
            ("Box3", "q1z", 2.0 * math.pi / BOX_SPECS["Box3"]["Ls"][4]),
            ("Box2", "q1z", 2.0 * math.pi / BOX_SPECS["Box2"]["Ls"][4]),
            ("Box1", "q1z", 2.0 * math.pi / BOX_SPECS["Box1"]["Ls"][4]),
            ("Box3", "q2z", 4.0 * math.pi / BOX_SPECS["Box3"]["Ls"][4]),
            ("Box3", "q1x0", 2.0 * math.pi / BOX_SPECS["Box3"]["Ls"][0]),
            ("BoxRes", "q1z", 2.0 * math.pi / BOX_SPECS["BoxRes"]["Ls"][4]),
        ]
        if type(kj_sc) is not dict or not set(exp_sc_cids).issubset(set(kj_sc.keys())):
            errors.append("kj_ir_scaling candidate keys mismatch")
        else:
            for cid_sc in exp_sc_cids:
                for kind in ("log", "K0"):
                    rec = kj_sc[cid_sc].get(kind) if type(kj_sc[cid_sc]) is dict else None
                    if type(rec) is not dict or type(rec.get("points")) is not list or len(rec["points"]) != 6:
                        errors.append(f"kj_ir_scaling invalid points on {cid_sc}:{kind}")
                        continue
                    pts_k = rec["points"]
                    geom_ok = True
                    for pt_i, (eb, ew, eq) in enumerate(exp_kj_geom):
                        pt = pts_k[pt_i]
                        if (
                            type(pt) is not dict
                            or pt.get("box") != eb
                            or pt.get("wave") != ew
                            or not _is_real_num(pt.get("q"))
                            or not _is_real_num(pt.get("q_ell"))
                            or not _is_real_num(pt.get("K_J_mean"))
                            or not _is_real_num(pt.get("K_J_se"))
                            or float(pt["K_J_se"]) < 0.0
                            or abs(float(pt["q"]) - eq) > 1e-12
                            or abs(float(pt["q_ell"]) - eq * ELL_GRAPH) > 1e-12
                        ):
                            errors.append(f"kj_ir_scaling geometry/point mismatch at {cid_sc}:{kind}[{pt_i}]")
                            geom_ok = False
                    if not geom_ok:
                        continue
                    xs = np.array([float(p["q"]) ** 2 for p in pts_k[:3]], dtype=np.float64)
                    ys = np.array([float(p["K_J_mean"]) for p in pts_k[:3]], dtype=np.float64)
                    ses = np.array([float(p["K_J_se"]) for p in pts_k[:3]], dtype=np.float64)
                    xb = float(np.mean(xs))
                    sxx = float(np.sum((xs - xb) ** 2))
                    slp = float(np.sum((xs - xb) * (ys - float(np.mean(ys)))) / sxx)
                    icp = float(np.mean(ys) - slp * xb)
                    aw = (1.0 / len(xs)) - xb * (xs - xb) / sxx
                    ise = float(math.sqrt(float(np.sum((aw * ses) ** 2))))

                    def _chk_rse(nm: float, ns: float, dm: float, ds: float) -> tuple[float, float]:
                        rat = float(nm / dm)
                        rse = float(abs(rat) * math.hypot(ns / max(abs(nm), 1e-30), ds / abs(dm)))
                        return rat, rse

                    vr, vrse = _chk_rse(pts_k[3]["K_J_mean"], pts_k[3]["K_J_se"], pts_k[2]["K_J_mean"], pts_k[2]["K_J_se"])
                    ir, irse = _chk_rse(pts_k[4]["K_J_mean"], pts_k[4]["K_J_se"], pts_k[3]["K_J_mean"], pts_k[3]["K_J_se"])
                    rr, rrse = _chk_rse(pts_k[5]["K_J_mean"], pts_k[5]["K_J_se"], pts_k[1]["K_J_mean"], pts_k[1]["K_J_se"])
                    rsh = float((pts_k[5]["K_J_mean"] - pts_k[1]["K_J_mean"]) / max(math.hypot(pts_k[5]["K_J_se"], pts_k[1]["K_J_se"]), 1e-30))
                    exp_ok = bool(icp > 0.0 and (icp - 2.0 * ise) > 0.0 and pts_k[0]["K_J_mean"] > 0.0 and 0.85 <= vr <= 1.15 and 0.85 <= ir <= 1.15 and 0.80 <= rr <= 1.20)
                    if (
                        abs(icp - float(rec["free_q4_fit_K_J_IR"])) > 1e-10
                        or abs(ise - float(rec["free_q4_fit_K_J_IR_se"])) > 1e-10
                        or abs(slp - float(rec["free_q4_fit_K4_slope"])) > 1e-10
                        or abs(vr - float(rec["matched_q_volume_ratio_B3q2_over_B1q1"])) > 1e-10
                        or abs(vrse - float(rec["matched_q_volume_ratio_se"])) > 1e-10
                        or abs(ir - float(rec["isotropy_ratio_B3x0_over_B3q2"])) > 1e-10
                        or abs(irse - float(rec["isotropy_ratio_se"])) > 1e-10
                        or abs(rr - float(rec["resolution_ratio_Res_over_B2"])) > 1e-10
                        or abs(rrse - float(rec["resolution_ratio_se"])) > 1e-10
                        or abs(rsh - float(rec["resolution_shift_in_se"])) > 1e-10
                        or rec["ir_screen_passed"] is not exp_ok
                    ):
                        errors.append(f"kj_ir_scaling regression/ratio mismatch on {cid_sc}:{kind}")

        spec_by_id = {sp_c["id"]: sp_c for sp_c in CANDIDATE_SPECS}
        by_cal_doc = p23.get("calibration", {}).get("by_cal_mean", {})

        def _validate_operator_row(r: Any, label: str) -> None:
            if type(r) is not dict:
                errors.append(f"{label} must be dict")
                return
            cid_r = r.get("candidate_id")
            reg_r = r.get("regulator")
            if cid_r not in spec_by_id or reg_r not in ("log", "K0"):
                errors.append(f"invalid candidate_id/regulator on {label}")
                return
            spec_r = spec_by_id[cid_r]
            if r.get("tier") != spec_r["tier"]:
                errors.append(f"tier mismatch on {label}")
            if r.get("d_I_cap_ref") is None or abs(float(r["d_I_cap_ref"]) - float(cref["d_I_cap_ref"])) > 1e-12:
                errors.append(f"d_I_cap_ref mismatch on {label}")
            if not _is_real_num(r.get("f_charged")) or float(r["f_charged"]) <= 0.0 or not _is_real_num(r.get("k_bare")) or float(r["k_bare"]) < 0.0:
                errors.append(f"invalid f_charged/k_bare on {label}")
                return
            if not _is_real_num(r.get("h0_mean")) or not _is_real_num(r.get("MF_min_se")) or float(r["MF_min_se"]) < 0.0:
                errors.append(f"invalid h0_mean/MF_min_se on {label}")
                return

            # Full independent reconstruction from archived primitive ensemble_profile_summary (closes R2-H2 #1, #6, #10)
            epsum = r.get("ensemble_profile_summary")
            if type(epsum) is not dict:
                errors.append(f"missing ensemble_profile_summary on {label}")
                return
            req_ep_keys = ("s", "MF_mean", "K_J_mean", "tree_unit_mean", "Z_J_mean", "scan_s", "scan_L_mean")
            if not all(type(epsum.get(k)) is list and len(epsum[k]) >= 5 and all(_is_real_num(v) for v in epsum[k]) for k in req_ep_keys):
                errors.append(f"invalid ensemble_profile_summary arrays on {label}")
                return
            n_p = len(epsum["s"])
            n_sc = len(epsum["scan_s"])
            if not all(len(epsum[k]) == n_p for k in ("MF_mean", "K_J_mean", "tree_unit_mean", "Z_J_mean")) or len(epsum["scan_L_mean"]) != n_sc or n_sc % 2 != 1:
                errors.append(f"mismatched ensemble_profile_summary lengths on {label}")
                return
            ss_arr = np.array(epsum["s"], dtype=np.float64)
            ss_sc = np.array(epsum["scan_s"], dtype=np.float64)
            if not (np.all(np.diff(ss_arr) > 0.0) and np.all(np.diff(ss_sc) > 0.0) and abs(float(ss_sc[n_sc // 2])) < 1e-12 and float(np.min(np.abs(ss_arr))) < 1e-12):
                errors.append(f"invalid s/scan_s ordering or missing core s=0 on {label}")
                return

            f_ch_v = float(r["f_charged"])
            k_b_v = float(r["k_bare"])
            h0_unsc = float(r["h0_mean"]) / f_ch_v
            rec_e = _eval_einstein_profile_from_arrays(
                ss_arr,
                np.array(epsum["MF_mean"], dtype=np.float64),
                np.array(epsum["K_J_mean"], dtype=np.float64),
                np.array(epsum["tree_unit_mean"], dtype=np.float64),
                np.array(epsum["Z_J_mean"], dtype=np.float64),
                ss_sc,
                np.array(epsum["scan_L_mean"], dtype=np.float64),
                h0_unsc,
                f_ch_v,
                k_b_v,
                float(cref["d_I_sq_cap_ref"]),
            )
            # Check contact interval consistency
            cic = r.get("contact_interval_common")
            if (
                type(cic) is not list
                or len(cic) != 2
                or not all(_is_real_num(x) for x in cic)
                or float(cic[0]) < 0.0
                or abs(float(cic[0]) - float(rec_e["c_lo_ens"])) > 1e-9
                or abs(float(cic[1]) - float(rec_e["c_hi_ens"])) > 1e-9
                or r.get("contact_common_nonempty") is not bool(rec_e["contact_nonempty"])
                or abs(float(r["L0_raw_mean"]) - float(rec_e["L0_eff"])) > 1e-9
            ):
                errors.append(f"contact_interval_common / L0_raw_mean mismatch on {label}")

            # Check reconstructed MF and K_J / K_E summaries
            if (
                not _is_real_num(r.get("MF_core_mean"))
                or abs(float(r["MF_core_mean"]) - float(rec_e["MF0"])) > 1e-9
                or not _is_real_num(r.get("MF_min_across_profile"))
                or abs(float(r["MF_min_across_profile"]) - float(rec_e["MF_min"])) > 1e-9
                or not _is_real_num(r.get("s_at_MF_min"))
                or abs(float(r["s_at_MF_min"]) - float(rec_e["s_at_MF_min"])) > 1e-9
                or not _is_real_num(r.get("K_J_core_mean"))
                or abs(float(r["K_J_core_mean"]) - float(rec_e["KJ0"])) > 1e-9
            ):
                errors.append(f"MF/KJ summary disagrees with ensemble_profile_summary on {label}")

            if float(rec_e["MF_min"]) <= 0.0 and (r.get("all_jk_MF_positive") is not False or r.get("all_jk_KE_positive") is not False):
                errors.append(f"nonpositive MF_min contradicts all_jk_MF_positive/all_jk_KE_positive on {label}")

            if math.isfinite(rec_e["KE0"]):
                if not _is_real_num(r.get("K_E_core_mean")) or abs(float(r["K_E_core_mean"]) - float(rec_e["KE0"])) > 1e-9:
                    errors.append(f"K_E_core_mean mismatch on {label}")
            elif r.get("K_E_core_mean") is not None:
                errors.append(f"expected null K_E_core_mean on {label}")

            if math.isfinite(rec_e["KE_min"]):
                if not _is_real_num(r.get("K_E_min_across_profile")) or abs(float(r["K_E_min_across_profile"]) - float(rec_e["KE_min"])) > 1e-9:
                    errors.append(f"K_E_min_across_profile mismatch on {label}")
                if float(rec_e["KE_min"]) <= 0.0 and r.get("all_jk_KE_positive") is not False:
                    errors.append(f"nonpositive KE_min contradicts all_jk_KE_positive on {label}")
            else:
                if r.get("K_E_min_across_profile") is not None or r.get("all_jk_KE_positive") is not False:
                    errors.append(f"expected null K_E_min / False all_jk_KE_positive on {label}")

            if r.get("K_E_min_se") is not None and (not _is_real_num(r["K_E_min_se"]) or float(r["K_E_min_se"]) < 0.0):
                errors.append(f"invalid K_E_min_se on {label}")

            if r.get("einstein_vacua_stationary") is not bool(rec_e["einstein_vacua_stationary"]):
                errors.append(f"einstein_vacua_stationary mismatch on {label}")
            if r.get("excursion_domain_type") != str(rec_e["excursion_domain_type"]):
                errors.append(f"excursion_domain_type mismatch on {label}")

            # Check canonical excursion, R, jackknife SE, and Eq. 2 against reconstructed values
            rjk = r.get("R_jk_samples")
            if type(rjk) is not list or not all(_is_real_num(x) for x in rjk):
                errors.append(f"invalid R_jk_samples on {label}")
            elif r.get("R_mean") is None:
                if not (r.get("d_I_mean") is None and r.get("R_se") is None and r.get("R_lcb") is None and len(rjk) == 0 and r.get("all_jk_KE_positive") is False):
                    errors.append(f"inconsistent null canonical observables on {label}")
            else:
                if r.get("all_jk_KE_positive") is not True or r.get("all_jk_MF_positive") is not True:
                    errors.append(f"finite R_mean despite nonpositive MF/KE on {label}")
                if not math.isfinite(rec_e["d_I"]) or not _is_real_num(r.get("d_I_mean")) or abs(float(r["d_I_mean"]) - float(rec_e["d_I"])) > 1e-8:
                    errors.append(f"d_I_mean disagrees with reconstructed PCHIP integral on {label}")
                else:
                    di_v = float(r["d_I_mean"])
                    exp_R = (di_v * di_v) / float(cref["d_I_sq_cap_ref"])
                    if abs(exp_R - float(r["R_mean"])) > 1e-9 or abs(float(rec_e["R"]) - float(r["R_mean"])) > 1e-8:
                        errors.append(f"R_mean mismatch on {label}")
                    if di_v > 1e-12:
                        exp_ew = 6.0 / (di_v * di_v)
                        if not _is_real_num(r.get("ell_s_over_W_max_implied")) or abs(exp_ew - float(r["ell_s_over_W_max_implied"])) > 1e-9:
                            errors.append(f"ell_s_over_W_max_implied mismatch on {label}")
                if len(rjk) < 2:
                    errors.append(f"insufficient R_jk_samples on {label}")
                else:
                    n_jk = len(rjk)
                    mu_jk = sum(float(x) for x in rjk) / n_jk
                    rse_c = math.sqrt(((n_jk - 1.0) / n_jk) * sum((float(x) - mu_jk) ** 2 for x in rjk))
                    if abs(rse_c - float(r["R_se"])) > 1e-10:
                        errors.append(f"R_se jackknife mismatch on {label}")
                    if abs((float(r["R_mean"]) - 2.0 * rse_c) - float(r["R_lcb"])) > 1e-10:
                        errors.append(f"R_lcb mismatch on {label}")

            # Reconstruct Eq. 2 bounds and stationary-vacuum requirement (closes R2-H2 #6)
            if r.get("eq2_best_margin") is None:
                if any(r.get(k) is not None for k in ("eq2_lhs", "eq2_rhs", "eq2_best_margin_se", "eq2_ok", "B_star_einstein", "J_star_einstein", "c_best_eq2")):
                    errors.append(f"non-null Eq. 2 field with null eq2_best_margin on {label}")
            else:
                if r.get("einstein_vacua_stationary") is not True or not math.isfinite(rec_e["eq2_margin"]):
                    errors.append(f"non-null Eq. 2 despite non-stationary vacua on {label}")
                else:
                    lhs_v = r.get("eq2_lhs")
                    rhs_v = r.get("eq2_rhs")
                    mse_v = r.get("eq2_best_margin_se")
                    bs_v = r.get("B_star_einstein")
                    js_v = r.get("J_star_einstein")
                    if (
                        not all(_is_real_num(v) for v in (lhs_v, rhs_v, mse_v, bs_v, js_v))
                        or not (0.0 <= float(lhs_v) <= 1.0)
                        or float(rhs_v) < 0.0
                        or float(mse_v) < 0.0
                        or float(bs_v) <= 0.0
                        or float(js_v) <= 0.0
                        or abs(float(js_v) / (float(bs_v) + float(js_v)) - float(lhs_v)) > 1e-10
                        or abs(float(lhs_v) - float(rec_e["eq2_lhs"])) > 1e-8
                        or abs(float(rhs_v) - float(rec_e["eq2_rhs"])) > 1e-8
                        or abs((float(rhs_v) - float(lhs_v)) - float(r["eq2_best_margin"])) > 1e-10
                    ):
                        errors.append(f"Eq. 2 values out of range or mismatch reconstruction on {label}")
                    else:
                        exp_eq2_ok = bool((float(r["eq2_best_margin"]) + 2.0 * float(mse_v)) >= 0.0)
                        if r.get("eq2_ok") is not exp_eq2_ok:
                            errors.append(f"eq2_ok mismatch on {label}")

            # Verify exact endpoint extrema, masses, and exact 8-twist gaps
            sext = r.get("s_extrema_einstein")
            mext = r.get("m_at_extrema")
            if (
                type(sext) is not list
                or len(sext) != 2
                or type(mext) is not list
                or len(mext) != 2
                or not all(_is_real_num(x) for x in sext + mext)
                or abs(float(sext[0]) - float(rec_e["s_vac_neg"])) > 1e-9
                or abs(float(sext[1]) - float(rec_e["s_vac_pos"])) > 1e-9
            ):
                errors.append(f"s_extrema_einstein / m_at_extrema mismatch on {label}")
            else:
                op_k = spec_r["op_kind"]
                cal_key = f"{op_k}|{spec_r['mc']}|{spec_r['xBc']}|{reg_r}"
                by_v = float(by_cal_doc.get(cal_key, 0.0)) if spec_r["b_mode"] == "tadpole_cal" else 0.0
                em_n = _eval_cand_maps(spec_r, float(sext[0]), by_v)[0]
                em_p = _eval_cand_maps(spec_r, float(sext[1]), by_v)[0]
                if abs(em_n - float(mext[0])) > 1e-8 or abs(em_p - float(mext[1])) > 1e-8:
                    errors.append(f"m_at_extrema disagrees with _eval_cand_maps on {label}")
                if op_k in ("3A", "R2") and type(etg) is dict:
                    kc = f"{op_k}|{round(float(spec_r['mc']), 8):.8f}"
                    kn = f"{op_k}|{round(float(mext[0]), 8):.8f}"
                    kp = f"{op_k}|{round(float(mext[1]), 8):.8f}"
                    if kc not in etg or kn not in etg or kp not in etg:
                        errors.append(f"missing exact_endpoint_twist_gaps entry for {label}")
                    else:
                        exp_core_g = float(etg[kc]["min_gap_worst"])
                        exp_ext_g = min(float(etg[kn]["min_gap_worst"]), float(etg[kp]["min_gap_worst"]))
                        if (
                            not _is_real_num(r.get("twist_core_min_gap"))
                            or abs(float(r["twist_core_min_gap"]) - exp_core_g) > 1e-12
                            or not _is_real_num(r.get("twist_exterior_min_gap"))
                            or abs(float(r["twist_exterior_min_gap"]) - exp_ext_g) > 1e-12
                        ):
                            errors.append(f"twist_core/exterior_min_gap disagrees with exact_endpoint_twist_gaps on {label}")

            # Exact deterministic verdict & reasons reconstruction
            rec_reas, rec_verd = _reconstruct_noncontrol_verdict(r)
            if r.get("reasons") != rec_reas or r.get("verdict") != rec_verd:
                errors.append(f"verdict/reasons mismatch on {label}: got ({r.get('verdict')}, {r.get('reasons')}) expected ({rec_verd}, {rec_reas})")

        # Validate exact 20 (candidate_id, regulator) pairs in decision_table (including mandatory controls C0b, C0c)
        dt = p23.get("decision_table")
        exp_pairs = [(sp_c["id"], reg) for sp_c in CANDIDATE_SPECS for reg in ("log", "K0")]
        if type(dt) is not list or len(dt) != 20:
            errors.append("decision_table must have 20 rows")
        else:
            got_pairs = [(r.get("candidate_id"), r.get("regulator")) if type(r) is dict else (None, None) for r in dt]
            if got_pairs != exp_pairs:
                errors.append("decision_table candidate_id/regulator identities or ordering mismatch")
            for r in dt:
                if type(r) is not dict:
                    continue
                cid_r = r.get("candidate_id")
                lbl = f"{cid_r}:{r.get('regulator')}"
                if cid_r == "C0b_Kill_PairedAffine":
                    if (
                        r.get("tier") != "MUST_FAIL_CONTROL"
                        or r.get("verdict") != "REJECTED_MUST_FAIL_CONTROL_EMPTY_EQ4"
                        or r.get("reasons") != ["paired_common_spectrum_affine_ramps_fail_Eq4_by_concavity"]
                        or r.get("contact_nonempty_count") != 0
                        or type(r.get("contact_interval_pair0")) is not list
                        or len(r["contact_interval_pair0"]) != 2
                        or float(r["contact_interval_pair0"][1]) >= float(r["contact_interval_pair0"][0])
                        or type(r.get("contact_interval_pair1")) is not list
                        or len(r["contact_interval_pair1"]) != 2
                        or float(r["contact_interval_pair1"][1]) >= float(r["contact_interval_pair1"][0])
                    ):
                        errors.append(f"mandatory control C0b validation failed on {lbl}")
                elif cid_r == "C0c_Kill_Repaired3B":
                    if (
                        r.get("tier") != "MUST_FAIL_CONTROL"
                        or r.get("verdict") != "REJECTED_MUST_FAIL_CONTROL_HOMOTOPY_OBSTRUCTION"
                        or r.get("reasons") != ["repaired_3B_is_isospectral_to_2xQ50_with_zero_protected_net_chiral_winding"]
                        or not _is_real_num(r.get("iso_err_3b_max"))
                        or float(r["iso_err_3b_max"]) >= 1e-12
                    ):
                        errors.append(f"mandatory control C0c validation failed on {lbl}")
                elif "contact_common_nonempty" in r:
                    _validate_operator_row(r, lbl)
                else:
                    errors.append(f"unexpected row format on {lbl}")

        # Validate all 4 conditional relaxation sweeps + exact parameter schedules (closes R2-H2 #3)
        sw = p23.get("relaxation_sweeps")
        if type(sw) is not dict:
            errors.append("relaxation_sweeps must be dict")
        else:
            sweep_specs = (
                ("C4_f_charged_K0", "C4_Relax_NeutralPlusCharged", "K0", "f_charged", [0.02, 0.05, 0.10, 0.25], "k_bare", 0.0),
                ("C4_f_charged_log", "C4_Relax_NeutralPlusCharged", "log", "f_charged", [0.02, 0.05, 0.10, 0.25], "k_bare", 0.0),
                ("C5_k_bare_K0", "C5_Relax_TreeKineticOrderField", "K0", "k_bare", [0.0, 0.50, 2.00], "f_charged", 1.0),
                ("C5_k_bare_log", "C5_Relax_TreeKineticOrderField", "log", "k_bare", [0.0, 0.50, 2.00], "f_charged", 1.0),
            )
            for skey, exp_cid, exp_reg, vary_k, exp_vals, fix_k, exp_fix in sweep_specs:
                srows = sw.get(skey)
                if type(srows) is not list or len(srows) != len(exp_vals):
                    errors.append(f"relaxation_sweeps[{skey}] invalid length")
                    continue
                for idx_sw, (sr, ev) in enumerate(zip(srows, exp_vals)):
                    if (
                        type(sr) is not dict
                        or sr.get("candidate_id") != exp_cid
                        or sr.get("regulator") != exp_reg
                        or not _is_real_num(sr.get(vary_k))
                        or abs(float(sr[vary_k]) - ev) > 1e-12
                        or not _is_real_num(sr.get(fix_k))
                        or abs(float(sr[fix_k]) - exp_fix) > 1e-12
                    ):
                        errors.append(f"relaxation_sweeps[{skey}][{idx_sw}] parameter/identity mismatch")
                    _validate_operator_row(sr, f"{skey}[{idx_sw}]")

        # Reconstruct p57a_survivors_for_p57b
        if type(dt) is list:
            exp_surv = [r["candidate_id"] + ":" + r["regulator"] for r in dt if type(r) is dict and r.get("verdict") == "KEEP_FOR_P57B"]
            if p23.get("p57a_survivors_for_p57b") != exp_surv:
                errors.append("p57a_survivors_for_p57b disagrees with decision_table verdicts")

        # Recompute gates independently (including passed_count and total_count)
        re_p4 = evaluate_gates(up, p1, p23)
        if (
            re_p4["gates"] != p4.get("gates")
            or re_p4["passed_count"] != p4.get("passed_count")
            or re_p4["total_count"] != p4.get("total_count")
            or re_p4["all_passed"] is not p4.get("all_passed")
        ):
            errors.append("recomputed gates mismatch archived P57A_4_gates")
        if doc["run_valid"] is not re_p4["all_passed"]:
            errors.append("run_valid disagrees with recomputed all_passed")
    except Exception as exc:
        errors.append(f"gate/schema reconstruction failed: {exc}")
        return False, False, errors

    # Verify companion stdout raw bytes if provided
    if companion_stdout_bytes is not None:
        try:
            expected_bytes = format_stdout(doc).encode("utf-8")
            if companion_stdout_bytes != expected_bytes:
                errors.append("companion stdout bytes do not match format_stdout(doc)")
        except Exception as exc:
            errors.append(f"companion stdout formatting failed: {exc}")

    structural_ok = len(errors) == 0
    return structural_ok, bool(structural_ok and doc["run_valid"] is True), errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 57A: S02 Single-Rule Grain Unification Preflight")
    parser.add_argument("--json-out", type=pathlib.Path, default=JSON_OUT)
    parser.add_argument("--stdout-out", type=pathlib.Path, default=STDOUT_OUT)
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
                cand_stdout = args.validate_only.with_name(args.validate_only.name[: -len("_results.json")] + "_stdout.txt")
            else:
                cand_stdout = args.validate_only.with_suffix(".stdout.txt")
            if cand_stdout.is_file():
                comp_path = cand_stdout
            elif not args.allow_missing_stdout:
                print(f"VALIDATE_ONLY: structural_ok=False run_valid=False errors=['missing companion stdout: {cand_stdout}']")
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

    if args.workers < 1 or args.workers > _MAX_WORKERS:
        print(f"ERROR: --workers must be in [1, {_MAX_WORKERS}]", file=sys.stderr)
        return 2

    t_all = time.perf_counter()
    upstream = _check_upstream_pins()
    if not upstream.get("verified"):
        print(f"ERROR: upstream pin verification failed: {upstream}", file=sys.stderr)
        return 1
    cont_ref = upstream["continuum_reference"]

    p1 = run_p57a_1_symbolic(cont_ref)
    p23 = run_p57a_numerical(cont_ref, args.workers)
    p4 = evaluate_gates(upstream, p1, p23)

    doc: dict[str, Any] = {
        "probe_id": SCHEMA_VERSION,
        "run_valid": bool(p4["all_passed"]),
        "runtime_s": round(time.perf_counter() - t_all, 3),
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
            "workers": int(args.workers),
            "upstream_pins": upstream,
        },
        "modules": {
            "P57A_1_symbolic": p1,
            "P57A_2_3_numerical": p23,
            "P57A_4_gates": p4,
        },
        "open_seams": OPEN_SEAMS,
    }
    doc["payload_sha256"] = _compute_payload_sha256(doc)
    doc["envelope_digest"] = _compute_envelope_digest(doc)

    stdout_str = format_stdout(doc)
    s_ok, r_ok, errs = validate_results_doc(doc, companion_stdout_bytes=stdout_str.encode("utf-8"))
    if not s_ok:
        print(f"INTERNAL VALIDATOR FAILURE: {errs}", file=sys.stderr)
        return 1

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.stdout_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    args.stdout_out.write_bytes(stdout_str.encode("utf-8"))
    sys.stdout.write(stdout_str)
    return 0 if r_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
