#!/usr/bin/env python3
"""
Probe 52 (probe52_v3) -- Microscopic Gravity-Mechanism Sector Showdown:
  Contender I   (1+3+5) : Relational Loaded Disordered Hop-Network
  Contender II  (2)     : Local Volumetric Grain Crowding / Density Pileup
  Contender III (4)     : Bulk-Reordering Slab Cushion (5D Interface Bulge)
  Combined Assembly     : (1+3+5) Bulk Hop-Network + (4) Bulk-Reordering Slab Bulge

Epistemic scope:
  This probe runs six sector-level mathematical and numerical tests (G1-G6)
  comparing candidate microscopic mechanisms against nine head-to-head controls.
  Live operator/PDE tests (G1, G3, G4) are explicitly distinguished from
  conditional sector benchmarks (G2, G5) and prescribed ceiling comparisons (G6).
  A surviving candidate receives CONDITIONAL_SECTOR_PASS across these benchmarks;
  it does not claim a closed single-coupling derivation from one discrete graph
  action. Four explicit open microscopic seams (M-G1, M-G2, M-G3, E06-2) record
  what remains unclosed.

Modules:
  - P52A   : 6 symbolic SymPy derivations (T1 4D-box SR dispersion & Doppler
             balance; T2 Shrink-Both weak-field metric & Laue pressure condition;
             T3 harmonic-gauge free-parallel vs antiparallel vs boxed light;
             T4 constant-volume +/x quadrupole obstruction vs directional link
             loading & Euclidean gravitomagnetic Peierls identity; T5 D=d+1
             static trace dilution gamma=1/(d-2) & RS2 brane-bending shift;
             T6 raw 5D longitudinal-gauge Einstein-scalar breathing master ODE,
             isotropic Schwarzschild expansion, & in-slab alpha_EM derivative).
  - P52B.1 : Live 4th-order real-space complex massless 4D-box wave PDE centered
             at Lx/2 measuring conserved Noether wave action Q, energy E/Q,
             momentum P/Q, relativistic invariant, and comoving phase clock
             (plus Nw=32->48 refinement); live 1D symplectic trapped-box free
             fall & prescribed-lapse relational flash-exchange clock; enlarged
             L=80 2D massless photon fixed-time centroid shift showdown across
             5 prescribed (alpha, beta) laws against pure analytic straight-ray
             WKB (plus N=320->400 refinement); and 4th-order static null-cone
             refractive-speed benchmark for parallel vs antiparallel light.
  - P52B.2 : Live finite real-space 3D disordered n_s = 2 n_f random-geometric
             grain graphs (SHA-256 counter coordinates, zero RNG, Spin(3) RK4
             intertwining check) with corrected cosine normalization
             M = (2 Pi(q) - Pi(0)) / q^2 at fixed density across two volumes
             (N=192 L=7.0 x 8 seeds; N=288 L=8.013 x 4 seeds) plus two-momentum
             q1 vs 2*q1 scaling, bosonic gravitomagnetic Peierls stiffness vs
             unitary pure-gauge longitudinal control, Candidate 2 scalar
             determinant crowding (+/x zero vs static compression curvature),
             and 6^3 rigid cubic crystal anisotropy control.
  - P52B.3 : Live exact Stage-C Arch2 H=8 physical thick-slab BVP (kap5,
             alphaInd, eps from committed Stage C v4d), physical eps-variation
             derivative d(ln I_gam)/d(ln H), live SymPy-derived 5D gauge-
             invariant breathing-mode mass m_breath (plus n_half=401->501
             refinement), exact optical-clock (|d ln alpha / d Phi|) and
             Damour-Donoghue Ti-Pt Eotvos (eta_Ti_Pt) comparisons vs conditional
             linear point/shell Yukawa screening, and RS2/Garriga-Tanaka
             thin-brane propagator benchmark evaluated at physical Arch2 k_AdS.
  - P52B.4 : Prescribed finite-budget ceiling comparison (SR 4D-box, transverse
             Born-Infeld background phase speed, isotropic Schwarzschild link
             loading) and explicit 4-seam accounting (M-G1, M-G2, M-G3, E06-2).
  - P52C   : Fail-closed cross-record evidence validator, separate outer
             envelope verifier, and 9-row head-to-head sector showdown matrix.
"""

from __future__ import annotations

import concurrent.futures as cf
import functools
import hashlib
import json
import math
import os
import pathlib
import re
import sys
import time
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.special as sspec
import sympy as sp
from scipy.linalg import blas

SCHEMA_VERSION = "probe52_v3"

ROOT = pathlib.Path(__file__).resolve().parents[3]
STAGE_C_PATH = (
    ROOT
    / "research/substructure_gates/results/step4_unified_5d_mathematica_formalization_results.json"
)
PROBE_51_PATH = (
    ROOT
    / "research/substructure_gates/results/probe_3d_stage3_e06_1_live_5d_slab_compact_body_results.json"
)
OUT_JSON_PATH = (
    ROOT
    / "research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_results.json"
)
OUT_STDOUT_PATH = (
    ROOT
    / "research/substructure_gates/results/probe52_3d_stage3_gravity_mechanism_showdown_stdout.txt"
)

# Pinned committed upstream artifact and extracted-record digests
PINNED_UPSTREAM = {
    "stage_c_file_sha256": "d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f",
    "stage_c_payload_sha256": "5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c",
    "stage_c_slab_ref_sha256": "0409299a26a277dfbb812e6d513997fa8e3240ce5efe4433f3848905dec12bb7",
    "probe51_file_sha256": "063ca945452496c647ee25cc998056ed9e74ae6a9aa80263f9091d7ea3fff0bc",
    "probe51_payload_sha256": "fc3b913e2b7b5733a4736c780708acc6a2e09223f6aada581e49df2933ff9b04",
    "p51_ref_sha256": "f0e9e0f8f79e02ed1edb9671624a10bbda0317321d07191d280f82488d55f6ea",
}

HEX64_RE = re.compile(r"\A[0-9a-f]{64}\Z")
VERSION_RE = re.compile(r"\A\d+\.\d+(?:\.\d+)?(?:[a-zA-Z0-9._+-]*)?\Z")
GATES_ORDER = ["G1", "G2", "G3", "G4", "G5", "G6"]
GATE_TIERS = {
    "G1": "derived_live_pde_and_prescribed_clock",
    "G2": "conditional_sector_test",
    "G3": "derived_live_graph_and_static_null_cone",
    "G4": "derived_live_graph_fixed_density",
    "G5": "derived_slab_spectrum_and_point_yukawa_attenuation",
    "G6": "prescribed_benchmark",
}
ROW_ORDER = [
    "Cand_135_Plus_4_Unified",
    "Cand_135_BulkEngine_Only",
    "Cand_4_SlabCushion_Only",
    "Elim_G2_Micro1A_WaitOnly",
    "Elim_G2_Micro1B_DetourOnly",
    "Elim_G2_G3_G5_Cand2_Crowding",
    "Elim_G2_FrozenSlab_NoCand4",
    "Elim_G4_RigidCubicCrystal",
    "Elim_G3_ParallelLightNoStaticWell",
]
EXPECTED_SEAMS = (
    "M-G1: Background-free discrete graph backreaction deriving (N, Omega) and nonlinear ceilings directly from trapped wave stress without prescribed continuum metric laws.",
    "M-G2: Microscopic origin of the bulk AdS5 curvature scale l_AdS ~ 512 H without a bare Lambda_5 / flux input.",
    "M-G3: Sourced gravitational susceptibility d(ln H)/d(Phi), extended-body linear/nonlinear breathing-mode screening, dynamical off-diagonal light-light encounter, fermionic Peierls sign, and Stage-C open BI/frame-dragging completions.",
    "E06-2: Live 4+1D dynamical two-body 0PN free fall and Millikan hover on the warped slab.",
)

# Fixed canonical 12-point and 48-point Gauss-Legendre rules on [0, 1]
_GL12_S_RAW, _GL12_W_RAW = np.polynomial.legendre.leggauss(12)
GL12_S = 0.5 * (_GL12_S_RAW + 1.0)
GL12_W = 0.5 * _GL12_W_RAW

_GL48_S_RAW, _GL48_W_RAW = np.polynomial.legendre.leggauss(48)
GL48_S = 0.5 * (_GL48_S_RAW + 1.0)
GL48_W = 0.5 * _GL48_W_RAW

# Precomputed canonical quadrature nodes/weights for RS2 Bessel integration by parts
_RS2_EDGES = np.concatenate(([0.0], np.geomspace(1e-8, math.pi, 40), np.linspace(math.pi, 160.0 * math.pi, 320)[1:]))
_RS2_SMAT = _RS2_EDGES[:-1, None] + (_RS2_EDGES[1:, None] - _RS2_EDGES[:-1, None]) * GL12_S[None, :]
_RS2_S_FLAT = _RS2_SMAT.ravel()
_RS2_W_FLAT = ((_RS2_EDGES[1:, None] - _RS2_EDGES[:-1, None]) * GL12_W[None, :] * np.cos(_RS2_SMAT)).ravel()


# ==============================================================================
# UTILITIES: DETERMINISTIC HASHING, COORDINATES, & STRICT VALUE CHECKS
# ==============================================================================


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode(
        "utf-8"
    )


def _strip_runtime(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {
            k: _strip_runtime(v)
            for k, v in obj.items()
            if k not in ("runtime_s", "p52a_runtime_s", "p52b_runtime_s", "n_workers_used")
        }
    if isinstance(obj, list):
        return [_strip_runtime(v) for v in obj]
    return obj


def _compute_payload_sha256(payload: dict[str, Any]) -> str:
    core = {
        k: v
        for k, v in payload.items()
        if k not in ("payload_sha256", "runtime_s", "n_workers_used")
    }
    return _sha256_bytes(_canonical_json_bytes(_strip_runtime(core)))


def _strict_deep_equal(a: Any, b: Any) -> bool:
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
        if math.isnan(a) or math.isnan(b):
            return False
        return a == b
    return a == b


def _det_uniform_points(tag: str, n_pts: int, dim: int, L: float) -> np.ndarray:
    """Zero-RNG SHA-256 counter-mode deterministic uniform coordinates in [0, L)^dim."""
    total = n_pts * dim
    buf = bytearray()
    ctr = 0
    while len(buf) < total * 8:
        buf.extend(hashlib.sha256(f"{tag}:{ctr}".encode("utf-8")).digest())
        ctr += 1
    u64 = np.frombuffer(bytes(buf[: total * 8]), dtype="<u8").reshape(n_pts, dim)
    return (u64 >> np.uint64(11)).astype(np.float64) * (2.0**-53) * L


def _min_image(dx: np.ndarray, L: float) -> np.ndarray:
    return dx - L * np.round(dx / L)


def _mean_se(arr: list[float]) -> tuple[float, float]:
    m_v = float(np.mean(arr))
    s_v = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return m_v, s_v


def _load_and_verify_upstream() -> dict[str, Any]:
    """Single-read verification of committed Stage-C v4d and Probe 51 artifacts."""
    sc_bytes = STAGE_C_PATH.read_bytes()
    sc_file_sha = _sha256_bytes(sc_bytes)
    sc_data = json.loads(sc_bytes.decode("utf-8"))
    sc_payload_sha = str(sc_data.get("payload_sha256", ""))
    sc_slab = sc_data["suite_b_metrics"]["slab"]
    stage_c_slab_ref = {
        "kap5": float(sc_slab["kap5"]),
        "alphaInd": float(sc_slab["alphaInd"]),
        "eps": float(sc_slab["eps"]),
        "arch2ActionNormFactorCPhi": float(sc_slab["arch2ActionNormFactorCPhi"]),
    }
    sc_slab_sha = _sha256_bytes(_canonical_json_bytes(stage_c_slab_ref))

    p51_bytes = PROBE_51_PATH.read_bytes()
    p51_file_sha = _sha256_bytes(p51_bytes)
    p51_data = json.loads(p51_bytes.decode("utf-8"))
    p51_payload_sha = str(p51_data.get("payload_sha256", ""))

    p51_b = p51_data["modules"]["P51B"]
    p51_slabs = p51_b["physical_slabs"]
    a2_slab = p51_slabs["arch2_h8"]
    sa_slab = p51_slabs["stage_a"]
    a2_gt_blk = p51_b["multidecade_gt"]["arch2_h8_physical"]
    a2_gt = a2_gt_blk["arch2_5decade_crossover"]
    a2_em = p51_b["confined_em_2d"]["arch2_h8_physical"]
    p51_ref = {
        "arch2_H": float(a2_slab["h_grad_e"]),
        "arch2_l_ads": float(a2_slab["l_ads"]),
        "arch2_k_ads": float(a2_slab["k_ads"]),
        "arch2_i_tot": float(a2_slab["i_tot"]),
        "arch2_i_gam": float(a2_slab["i_gam"]),
        "arch2_gam_30_50": float(a2_gt["30_50"]["gamma_ppn_center_closureB"]),
        "arch2_gam_300k_500k": float(a2_gt["300000_500000"]["gamma_ppn_center_closureB"]),
        "arch2_frozen_eww_viol": float(a2_gt_blk["frozen_slab_eww_rel_violation"]),
        "arch2_em_r_probe": float(a2_em["r_probe"]),
        "arch2_em_coul_4d_norm": float(a2_em["coulomb_4d_ratio_at_probe"]),
        "arch2_em_dip_4d_norm": float(a2_em["dipole_4d_ratio_at_probe"]),
        "stage_a_H": float(sa_slab["h_grad_e"]),
        "stage_a_l_ads": float(sa_slab["l_ads"]),
    }
    p51_ref_sha = _sha256_bytes(_canonical_json_bytes(p51_ref))

    verified = (
        sc_file_sha == PINNED_UPSTREAM["stage_c_file_sha256"]
        and sc_payload_sha == PINNED_UPSTREAM["stage_c_payload_sha256"]
        and sc_slab_sha == PINNED_UPSTREAM["stage_c_slab_ref_sha256"]
        and p51_file_sha == PINNED_UPSTREAM["probe51_file_sha256"]
        and p51_payload_sha == PINNED_UPSTREAM["probe51_payload_sha256"]
        and p51_ref_sha == PINNED_UPSTREAM["p51_ref_sha256"]
    )
    return {
        "stage_c_file_sha256": sc_file_sha,
        "stage_c_payload_sha256": sc_payload_sha,
        "stage_c_slab_ref_sha256": sc_slab_sha,
        "probe51_file_sha256": p51_file_sha,
        "probe51_payload_sha256": p51_payload_sha,
        "p51_ref_sha256": p51_ref_sha,
        "upstream_verified": bool(verified),
        "stage_c_slab_ref": stage_c_slab_ref,
        "p51_ref": p51_ref,
    }


# ==============================================================================
# P52A: 6 SYMBOLIC SYMPY DERIVATIONS (T1-T6)
# ==============================================================================


def run_p52a_sympy_proofs() -> dict[str, Any]:
    t0 = time.perf_counter()

    # T1: 4D-box trapped speed-c wave -> SR dispersion, comoving phase, & Doppler cavity balance
    c, H, kx, v, f0, s_p = sp.symbols("c H kx v f0 s_p", positive=True, real=True)
    beta_s = ((1 + s_p) ** 2 - 1) / ((1 + s_p) ** 2 + 1)
    kw = sp.pi / H
    om = c * sp.sqrt(kx**2 + kw**2)
    v_grp = sp.simplify(sp.diff(om, kx))
    kx_of_v = sp.solve(sp.Eq(v_grp, v), kx)[0]
    om_v = sp.simplify(sp.factor(om.subs(kx, kx_of_v).subs(v, c * beta_s)))
    om0 = c * kw
    om_comov = sp.simplify(sp.factor((om - kx * v_grp).subs(kx, kx_of_v).subs(v, c * beta_s)))
    sr_clock_exact = sp.simplify(sp.factor(sp.sqrt(1 - beta_s**2)))
    sr_gamma_exact = sp.simplify(sp.factor(1 / sr_clock_exact))
    t1_clock_err = sp.simplify(om_comov / om0 - sr_clock_exact)
    t1_freq_err = sp.simplify(om_v / om0 - sr_gamma_exact)
    # Action-normalized momentum ratio (kx / kw) = gamma * beta
    p_rat = sp.simplify(sp.factor((kx_of_v.subs(v, c * beta_s)) / kw))
    t1_mom_err = sp.simplify(p_rat - beta_s * sr_gamma_exact)
    # Relativistic dispersion invariant (om/om0)^2 - (kx/kw)^2 = 1
    t1_inv_err = sp.simplify((om_v / om0) ** 2 - p_rat**2 - 1)

    # Longitudinal Doppler cavity energy & momentum balance at fixed photon number
    f_plus = sp.simplify(sp.factor(f0 * sp.sqrt((1 + beta_s) / (1 - beta_s))))
    f_minus = sp.simplify(sp.factor(f0 * sp.sqrt((1 - beta_s) / (1 + beta_s))))
    cav_E_err = sp.simplify(sp.Rational(1, 2) * (f_plus + f_minus) - f0 * sr_gamma_exact)
    cav_P_err = sp.simplify(
        sp.Rational(1, 2) * (f_plus - f_minus) / c - f0 * beta_s * sr_gamma_exact / c
    )
    t1_pass = all(
        expr == 0
        for expr in (t1_clock_err, t1_freq_err, t1_mom_err, t1_inv_err, cav_E_err, cav_P_err)
    )

    # T2: Prescribed weak-field metric expansion + conditional Laue cancellation & crowding ratios
    eps_s, ca, cb, D_dim = sp.symbols("eps_s ca cb D_dim", positive=True, real=True)
    al = ca * eps_s
    be = cb * eps_s
    N_sym = sp.exp(-al)
    Om_sym = sp.exp(be)
    c_coord = sp.series(N_sym / Om_sym, eps_s, 0, 2).removeO()
    n_eff = sp.series(Om_sym / N_sym, eps_s, 0, 2).removeO()
    t2_c_coord_err = sp.simplify(c_coord - (1 - (ca + cb) * eps_s))
    t2_n_eff_err = sp.simplify(n_eff - (1 + (ca + cb) * eps_s))
    t2_cloc_err = sp.simplify((Om_sym / N_sym) * (N_sym / Om_sym) - 1)
    rho_m, P_tr, E_ph, vv, al_p, be_p = sp.symbols("rho_m P_tr E_ph vv al_p be_p", real=True)
    f_general = al_p * rho_m + be_p * P_tr
    f_photon = f_general.subs({rho_m: E_ph, P_tr: E_ph})
    f_laue_rest = f_general.subs({P_tr: 0})
    f_laue_mov = f_general.subs({rho_m: E_ph, P_tr: E_ph * vv**2})
    t2_laue_rest_err = sp.simplify(f_laue_rest - al_p * rho_m)
    t2_photon_err = sp.simplify(f_photon - (al_p + be_p) * E_ph)
    t2_mov_err = sp.simplify(f_laue_mov / (E_ph * al_p) - (1 + (be_p / al_p) * vv**2))
    gam_wait = sp.Rational(0, 1)
    gam_crowd_D = sp.simplify(1 / D_dim)
    t2_crowd3_err = sp.simplify(gam_crowd_D.subs(D_dim, 3) - sp.Rational(1, 3))
    t2_crowd4_err = sp.simplify(gam_crowd_D.subs(D_dim, 4) - sp.Rational(1, 4))
    t2_pass = all(
        expr == 0
        for expr in (
            t2_c_coord_err,
            t2_n_eff_err,
            t2_cloc_err,
            t2_laue_rest_err,
            t2_photon_err,
            t2_mov_err,
            t2_crowd3_err,
            t2_crowd4_err,
        )
    ) and (gam_wait == 0)

    # T3: Harmonic-gauge free parallel vs antiparallel vs boxed-light instantaneous contractions
    Phi_N = sp.symbols("Phi_N", real=True)
    eta_m = sp.diag(-1, 1, 1, 1)

    def _h_from_T(T_mat: sp.Matrix) -> sp.Matrix:
        hbar = -4 * Phi_N * T_mat
        tr_hbar = sum(eta_m[a, a] * hbar[a, a] for a in range(4))
        return sp.simplify(hbar - sp.Rational(1, 2) * eta_m * tr_hbar)

    T_plus = sp.Matrix([[1, -1, 0, 0], [-1, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    T_minus = sp.Matrix([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    T_wall = sp.Matrix([[0, 0, 0, 0], [0, -1, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    T_dust = sp.Matrix([[1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    h_plus = _h_from_T(T_plus)
    h_box = _h_from_T(sp.Rational(1, 2) * T_plus + sp.Rational(1, 2) * T_minus + T_wall)
    h_dust = _h_from_T(T_dust)
    k_par = sp.Matrix([1, 1, 0, 0])
    k_anti = sp.Matrix([1, -1, 0, 0])
    k_rest = sp.Matrix([1, 0, 0, 0])
    u_par = sp.simplify(sp.Rational(1, 2) * (k_par.T * h_plus * k_par)[0])
    u_anti = sp.simplify(sp.Rational(1, 2) * (k_anti.T * h_plus * k_anti)[0])
    u_dust_rest = sp.simplify(sp.Rational(1, 2) * (k_rest.T * h_dust * k_rest)[0])
    u_dust_photon = sp.simplify(sp.Rational(1, 2) * (k_par.T * h_dust * k_par)[0])
    t3_par_zero = sp.simplify(u_par)
    # Instantaneous antiparallel contraction ratio = 8x Newtonian = 4x starlight
    t3_anti_inst_vs_star_err = sp.simplify(u_anti / u_dust_photon - 4)
    t3_starlight_ratio = sp.simplify(u_dust_photon / u_dust_rest - 2)
    t3_box_eq_dust = sp.simplify(h_box - h_dust)
    t3_pass = (
        t3_par_zero == 0
        and t3_anti_inst_vs_star_err == 0
        and t3_starlight_ratio == 0
        and t3_box_eq_dust == sp.zeros(4, 4)
    )

    # T4: Constant-volume +/x obstruction for scalar crowding f(rho) vs directional loading & Peierls
    ep, rho0 = sp.symbols("ep rho0", real=True)
    f_rho = sp.Function("f_rho")
    J_plus = sp.diag(sp.exp(ep), sp.exp(-ep), 1)
    J_cross = sp.Matrix([[sp.cosh(ep), sp.sinh(ep), 0], [sp.sinh(ep), sp.cosh(ep), 0], [0, 0, 1]])
    det_plus = sp.simplify(J_plus.det() - 1)
    det_cross = sp.simplify(J_cross.det() - 1)
    rho_plus = rho0 / J_plus.det()
    rho_cross = rho0 / J_cross.det()
    c2_quad_plus = sp.simplify(sp.diff(f_rho(rho_plus), ep, 2).subs(ep, 0))
    c2_quad_cross = sp.simplify(sp.diff(f_rho(rho_cross), ep, 2).subs(ep, 0))
    th = sp.symbols("th", real=True)
    avg_plus = sp.integrate((sp.cos(th) ** 2 - sp.sin(th) ** 2) ** 2, (th, 0, 2 * sp.pi)) / (
        2 * sp.pi
    )
    avg_cross = sp.integrate((2 * sp.cos(th) * sp.sin(th)) ** 2, (th, 0, 2 * sp.pi)) / (
        2 * sp.pi
    )
    t4_iso_err = sp.simplify(avg_plus - avg_cross)
    h_gm, k0_s, ky_s = sp.symbols("h_gm k0_s ky_s", real=True)
    gE_2 = sp.Matrix([[1, h_gm], [h_gm, 1 + h_gm**2]])
    t4_gm_det_err = sp.simplify(gE_2.det() - 1)
    gE_inv = sp.simplify(gE_2.inv())
    quad_metric = sp.simplify(
        gE_inv[0, 0] * k0_s**2 + 2 * gE_inv[0, 1] * k0_s * ky_s + gE_inv[1, 1] * ky_s**2
    )
    quad_peierls = sp.simplify(k0_s**2 + (ky_s - k0_s * h_gm) ** 2)
    t4_peierls_err = sp.simplify(quad_metric - quad_peierls)
    t4_pass = (
        det_plus == 0
        and det_cross == 0
        and c2_quad_plus == 0
        and c2_quad_cross == 0
        and t4_iso_err == 0
        and avg_plus == sp.Rational(1, 2)
        and t4_gm_det_err == 0
        and t4_peierls_err == 0
    )

    # T5: D = d + 1 static trace dilution gamma_D = 1/(d - 2) and RS2/GT brane-bending shift
    A_s, d_sp = sp.symbols("A_s d_sp", positive=True, real=True)
    h00_D = sp.simplify(A_s - (1 / (d_sp - 1)) * (-1) * (-A_s))
    hii_D = sp.simplify(0 - (1 / (d_sp - 1)) * (+1) * (-A_s))
    gam_D = sp.simplify(hii_D / h00_D)
    t5_d3_err = sp.simplify(gam_D.subs(d_sp, 3) - 1)
    t5_d4_err = sp.simplify(gam_D.subs(d_sp, 4) - sp.Rational(1, 2))
    xi_shift = sp.Rational(1, 6) * A_s
    h00_gt = sp.simplify(h00_D.subs(d_sp, 4) - xi_shift)
    hii_gt = sp.simplify(hii_D.subs(d_sp, 4) + xi_shift)
    t5_gt_err = sp.simplify(hii_gt / h00_gt - 1)
    t5_pass = t5_d3_err == 0 and t5_d4_err == 0 and t5_gt_err == 0

    # T6: First-principles 5D longitudinal-gauge Einstein-scalar breathing master ODE,
    #     isotropic Schwarzschild expansion, and in-slab alpha_EM derivative
    w_s, t_s, m2_s, kap5_s, ep_s = sp.symbols("w_s t_s m2_s kap5_s ep_s", real=True)
    A_f = sp.Function("A_f")(w_s)
    chi0_f = sp.Function("chi0_f")(w_s)
    Phi_f = sp.Function("Phi_f")(w_s)
    dchi_f = sp.Function("dchi_f")(w_s)
    f_t = sp.Function("f_t")(t_s)
    V_f = sp.Function("V_f")
    coords5 = (t_s, sp.Symbol("x1_s"), sp.Symbol("x2_s"), sp.Symbol("x3_s"), w_s)
    e2A = sp.exp(2 * A_f)
    g5 = sp.diag(
        -e2A * (1 + 2 * ep_s * Phi_f * f_t),
        e2A * (1 + 2 * ep_s * Phi_f * f_t),
        e2A * (1 + 2 * ep_s * Phi_f * f_t),
        e2A * (1 + 2 * ep_s * Phi_f * f_t),
        1 - 4 * ep_s * Phi_f * f_t,
    )
    g5i = sp.diag(*[sp.series(1 / g5[i, i], ep_s, 0, 2).removeO() for i in range(5)])
    Gam5 = [[[sp.Integer(0) for _ in range(5)] for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c_i in range(b, 5):
                val = (
                    sp.Rational(1, 2)
                    * g5i[a, a]
                    * (
                        sp.diff(g5[a, b], coords5[c_i])
                        + sp.diff(g5[a, c_i], coords5[b])
                        - sp.diff(g5[b, c_i], coords5[a])
                    )
                )
                sv = sp.expand(sp.series(val, ep_s, 0, 2).removeO())
                Gam5[a][b][c_i] = sv
                Gam5[a][c_i][b] = sv

    def _ric5(b: int, c_i: int) -> sp.Expr:
        out_r = sp.Integer(0)
        for a in range(5):
            out_r += sp.diff(Gam5[a][b][c_i], coords5[a]) - sp.diff(Gam5[a][b][a], coords5[c_i])
            for d in range(5):
                out_r += Gam5[a][a][d] * Gam5[d][b][c_i] - Gam5[a][c_i][d] * Gam5[d][b][a]
        return sp.expand(sp.series(out_r, ep_s, 0, 2).removeO())

    R00_5 = _ric5(0, 0)
    R11_5 = _ric5(1, 1)
    R44_5 = _ric5(4, 4)
    R04_5 = _ric5(0, 4)
    Rsc_5 = sp.expand(
        sp.series(g5i[0, 0] * R00_5 + 3 * g5i[1, 1] * R11_5 + g5i[4, 4] * R44_5, ep_s, 0, 2).removeO()
    )
    G44_5 = sp.expand(sp.series(R44_5 - sp.Rational(1, 2) * g5[4, 4] * Rsc_5, ep_s, 0, 2).removeO())
    chi5 = chi0_f + ep_s * dchi_f * f_t
    dchi_sq5 = sp.expand(
        sp.series(
            g5i[0, 0] * sp.diff(chi5, t_s) ** 2 + g5i[4, 4] * sp.diff(chi5, w_s) ** 2, ep_s, 0, 2
        ).removeO()
    )
    Vexp5 = V_f(chi0_f) + ep_s * sp.diff(V_f(chi0_f), chi0_f) * dchi_f * f_t
    T04_5 = sp.expand(sp.series(sp.diff(chi5, t_s) * sp.diff(chi5, w_s), ep_s, 0, 2).removeO())
    T44_5 = sp.expand(
        sp.series(
            sp.diff(chi5, w_s) ** 2 - g5[4, 4] * (sp.Rational(1, 2) * dchi_sq5 + Vexp5),
            ep_s,
            0,
            2,
        ).removeO()
    )
    eq04_5 = sp.simplify(sp.diff(R04_5 - 3 * kap5_s * T04_5, ep_s).subs(ep_s, 0) / sp.diff(f_t, t_s))
    dchi_sol5 = sp.solve(eq04_5, dchi_f)[0]
    eq44_5 = sp.expand(
        sp.diff(G44_5 - 3 * kap5_s * T44_5, ep_s)
        .subs(ep_s, 0)
        .subs(sp.diff(f_t, t_s, 2), -m2_s * f_t)
        / f_t
    )
    eq44_5 = eq44_5.subs(dchi_f, dchi_sol5).doit()
    eq44_5 = eq44_5.subs(
        {
            sp.diff(V_f(chi0_f), chi0_f): sp.diff(chi0_f, w_s, 2)
            + 4 * sp.diff(A_f, w_s) * sp.diff(chi0_f, w_s),
            V_f(chi0_f): sp.Rational(1, 2) * sp.diff(chi0_f, w_s) ** 2
            - 2 * sp.diff(A_f, w_s) ** 2 / kap5_s,
        }
    )
    eq44_5 = sp.simplify(eq44_5.subs(sp.diff(A_f, w_s, 2), -kap5_s * sp.diff(chi0_f, w_s) ** 2) / 3)
    # Target master ODE: Phi'' + (2 A' - 2 chi0''/chi0') Phi' + (4 A'' - 4 A' chi0''/chi0') Phi + m^2 e^{-2A} Phi = 0
    r_rat = sp.diff(chi0_f, w_s, 2) / sp.diff(chi0_f, w_s)
    master_target = (
        sp.diff(Phi_f, w_s, 2)
        + (2 * sp.diff(A_f, w_s) - 2 * r_rat) * sp.diff(Phi_f, w_s)
        + (-4 * kap5_s * sp.diff(chi0_f, w_s) ** 2 - 4 * sp.diff(A_f, w_s) * r_rat) * Phi_f
        + m2_s * sp.exp(-2 * A_f) * Phi_f
    )
    t6_radion_ode_err = sp.simplify(eq44_5 - master_target)

    u_s, cH_s, Phi_s = sp.symbols("u_s cH_s Phi_s", real=True)
    N_schw = (1 - u_s) / (1 + u_s)
    Om_schw = (1 + u_s) ** 2
    t6_hor_err = sp.simplify(N_schw.subs(u_s, 1))
    n_schw_series = sp.series(Om_schw / N_schw, u_s, 0, 2).removeO()
    t6_2x_err = sp.simplify(n_schw_series - (1 + 4 * u_s))
    t6_cloc_err = sp.simplify((Om_schw / N_schw) * (N_schw / Om_schw) - 1)
    p_pow, H0_s = sp.symbols("p_pow H0_s", positive=True, real=True)
    alpha_H = 1 / (H0_s * (1 + cH_s * Phi_s)) ** p_pow
    dalpha_rel = sp.series(alpha_H / (1 / H0_s**p_pow) - 1, Phi_s, 0, 2).removeO()
    t6_wep_err = sp.simplify(dalpha_rel + p_pow * cH_s * Phi_s)
    t6_pass = (
        t6_radion_ode_err == 0
        and t6_hor_err == 0
        and t6_2x_err == 0
        and t6_cloc_err == 0
        and t6_wep_err == 0
    )

    all_passed = all((t1_pass, t2_pass, t3_pass, t4_pass, t5_pass, t6_pass))
    return {
        "T1_4d_box_sr_curve": {
            "passed": bool(t1_pass),
            "clock_residual": str(t1_clock_err),
            "freq_residual": str(t1_freq_err),
            "momentum_residual": str(t1_mom_err),
            "dispersion_inv_residual": str(t1_inv_err),
            "doppler_E_residual": str(cav_E_err),
            "doppler_P_residual": str(cav_P_err),
        },
        "T2_shrink_both_and_laue": {
            "passed": bool(t2_pass),
            "c_coord_residual": str(t2_c_coord_err),
            "n_eff_residual": str(t2_n_eff_err),
            "c_loc_residual": str(t2_cloc_err),
            "laue_rest_residual": str(t2_laue_rest_err),
            "photon_bend_residual": str(t2_photon_err),
            "moving_box_residual": str(t2_mov_err),
            "gamma_wait_only": 0.0,
            "gamma_3d_crowding": 1.0 / 3.0,
            "gamma_4d_crowding": 0.25,
        },
        "T3_free_vs_trapped_light": {
            "passed": bool(t3_pass),
            "parallel_potential": str(t3_par_zero),
            "antiparallel_inst_vs_star_err": str(t3_anti_inst_vs_star_err),
            "starlight_ratio_err": str(t3_starlight_ratio),
            "trapped_box_eq_dust_zero": bool(t3_box_eq_dust == sp.zeros(4, 4)),
        },
        "T4_quadrupole_and_gm_peierls": {
            "passed": bool(t4_pass),
            "det_plus_err": str(det_plus),
            "det_cross_err": str(det_cross),
            "scalar_crowding_plus_stiff": str(c2_quad_plus),
            "scalar_crowding_cross_stiff": str(c2_quad_cross),
            "directional_iso_err": str(t4_iso_err),
            "directional_avg_val": float(avg_plus),
            "gm_det_err": str(t4_gm_det_err),
            "gm_peierls_err": str(t4_peierls_err),
        },
        "T5_5d_dilution_and_cand4_lift": {
            "passed": bool(t5_pass),
            "gamma_d3": 1.0,
            "gamma_d4_flat": 0.5,
            "gamma_d4_with_cand4_gt": 1.0,
            "d3_err": str(t5_d3_err),
            "d4_err": str(t5_d4_err),
            "gt_lift_err": str(t5_gt_err),
        },
        "T6_radion_ode_ceilings_and_wep": {
            "passed": bool(t6_pass),
            "radion_master_ode_err": str(t6_radion_ode_err),
            "schw_horizon_err": str(t6_hor_err),
            "schw_2x_bend_err": str(t6_2x_err),
            "schw_cloc_err": str(t6_cloc_err),
            "wep_dalpha_err": str(t6_wep_err),
        },
        "n_passed": int(sum((t1_pass, t2_pass, t3_pass, t4_pass, t5_pass, t6_pass))),
        "n_total": 6,
        "all_passed": bool(all_passed),
        "p52a_runtime_s": float(time.perf_counter() - t0),
    }


# ==============================================================================
# P52B.1: LIVE COMPLEX 4D-BOX NOETHER SR PDE & PRESCRIBED-METRIC WAVE SHOWDOWN
# ==============================================================================


def _run_4d_box_complex_single(k_rat: float, Nw: int = 32) -> dict[str, Any]:
    """Live 4th-order real-space complex massless wave psi(x,w,t) conserving Noether (E, Q, P)."""
    Lx, H = 80.0, 2.0
    Nx = 512
    dx = Lx / Nx
    dw = H / Nw
    x = np.arange(Nx) * dx
    w = np.arange(1, Nw) * dw
    kw = math.pi / H
    kx = k_rat * kw
    x0 = 0.5 * Lx
    sig_x = 5.0
    d_x = x - x0
    s_w = np.sin(kw * w)[None, :]

    # Smooth centered Gaussian packet (seam value exp(-32) ~ 1.3e-14) with pure positive-frequency
    # initial velocity matched to the exact discrete 4th-order spatial operator.
    psi0_x = np.exp(-0.5 * (d_x / sig_x) ** 2) * np.exp(1j * kx * d_x)
    k_fft = 2.0 * math.pi * np.fft.fftfreq(Nx, d=dx)
    lam_x = (30.0 - 32.0 * np.cos(k_fft * dx) + 2.0 * np.cos(2.0 * k_fft * dx)) / (12.0 * dx**2)
    lam_w = (30.0 - 32.0 * np.cos(kw * dw) + 2.0 * np.cos(2.0 * kw * dw)) / (12.0 * dw**2)
    om_k = np.sqrt(np.maximum(lam_x + lam_w, 0.0))
    pi0_x = np.fft.ifft(-1j * om_k * np.fft.fft(psi0_x))
    psi = psi0_x[:, None] * s_w
    pi = pi0_x[:, None] * s_w

    def _d1x(f: np.ndarray) -> np.ndarray:
        return (
            -np.roll(f, -2, axis=0)
            + 8.0 * np.roll(f, -1, axis=0)
            - 8.0 * np.roll(f, 1, axis=0)
            + np.roll(f, 2, axis=0)
        ) / (12.0 * dx)

    def _lap2d(f: np.ndarray) -> np.ndarray:
        uxx = (
            -np.roll(f, -2, axis=0)
            + 16.0 * np.roll(f, -1, axis=0)
            - 30.0 * f
            + 16.0 * np.roll(f, 1, axis=0)
            - np.roll(f, 2, axis=0)
        ) / (12.0 * dx**2)
        pad = np.empty((Nx, Nw + 3), dtype=f.dtype)
        pad[:, 2:-2] = f
        pad[:, 1] = 0.0
        pad[:, 0] = -f[:, 0]
        pad[:, -2] = 0.0
        pad[:, -1] = -f[:, -1]
        uww = (
            -pad[:, 4:]
            + 16.0 * pad[:, 3:-1]
            - 30.0 * pad[:, 2:-2]
            + 16.0 * pad[:, 1:-3]
            - pad[:, :-4]
        ) / (12.0 * dw**2)
        return uxx + uww

    th_x = 2.0 * math.pi * x / Lx
    sin_th = np.sin(th_x)
    cos_th = np.cos(th_x)

    def _centroid_x(f: np.ndarray) -> float:
        wx = np.sum(np.abs(f) ** 2, axis=1)
        ang = math.atan2(float(np.sum(wx * sin_th)), float(np.sum(wx * cos_th))) % (2.0 * math.pi)
        return ang * Lx / (2.0 * math.pi)

    def _noether(f: np.ndarray, v: np.ndarray) -> tuple[float, float, float]:
        lap = _lap2d(f)
        E_v = 0.5 * float(np.sum(np.abs(v) ** 2 - np.real(np.conj(f) * lap))) * dx * dw
        Q_v = -float(np.sum(np.imag(np.conj(f) * v))) * dx * dw
        P_v = -float(np.sum(np.real(np.conj(v) * _d1x(f)))) * dx * dw
        return E_v, Q_v, P_v

    dt = 0.015 if Nw <= 32 else 0.010
    T_dur = 18.0
    nsteps = int(round(T_dur / dt))
    stride = 20 if Nw <= 32 else 30
    E0, Q0, P0 = _noether(psi, pi)
    xc0 = _centroid_x(psi)
    iw_mid = Nw // 2 - 1

    phases: list[float] = []
    ts: list[float] = []
    x_unw = xc0
    x_prev = xc0
    for step in range(nsteps):
        a1 = _lap2d(psi)
        pi_h = pi + 0.5 * dt * a1
        psi = psi + dt * pi_h
        a2 = _lap2d(psi)
        pi = pi_h + 0.5 * dt * a2
        if (step + 1) % stride == 0:
            xc = _centroid_x(psi)
            dxc = xc - x_prev
            if dxc < -0.5 * Lx:
                dxc += Lx
            elif dxc > 0.5 * Lx:
                dxc -= Lx
            x_unw += dxc
            x_prev = xc
            fx = (xc / dx) % Nx
            i0 = int(math.floor(fx)) % Nx
            i1 = (i0 + 1) % Nx
            fr = fx - math.floor(fx)
            vc = (1.0 - fr) * psi[i0, iw_mid] + fr * psi[i1, iw_mid]
            phases.append(math.atan2(float(vc.imag), float(vc.real)))
            ts.append((step + 1) * dt)

    E1, Q1, P1 = _noether(psi, pi)
    ph_u = np.unwrap(np.array(phases, dtype=np.float64))
    slope, _ = np.polyfit(np.array(ts, dtype=np.float64), ph_u, 1)
    om_comov = float(-slope)
    v_meas = float((x_unw - xc0) / T_dur)
    return {
        "k_rat": float(k_rat),
        "Nw": int(Nw),
        "v_meas": v_meas,
        "om_comov": om_comov,
        "E_per_Q": float(E1 / Q1),
        "P_per_Q": float(P1 / Q1),
        "energy_rel_drift": float(abs(E1 - E0) / E0),
        "action_rel_drift": float(abs(Q1 - Q0) / Q0),
        "momentum_energy_norm_drift": float(abs(P1 - P0) / E0),
        "n_phase_samples": int(len(ts)),
    }


def _flash_transit_exact(c_alpha: float, c_beta: float) -> float:
    """Exact 12-point Gauss-Legendre static one-way flash transit time from r=12 to r=24."""
    r_base, r_roof, r_soft, eps_g = 12.0, 24.0, 2.0, 0.02
    rs_path = r_base + (r_roof - r_base) * GL12_S
    us_path = eps_g / np.sqrt(rs_path**2 + r_soft**2)
    return float(np.sum(np.exp((c_alpha + c_beta) * us_path) * GL12_W) * (r_roof - r_base))


def _run_trapped_fall_and_relational_clock(
    c_alpha: float, c_beta: float, Nx: int = 1024
) -> dict[str, Any]:
    """Live symplectic 1D trapped w-box free-fall + prescribed-lapse relational flash-exchange clock."""
    Lx = 100.0
    dx = Lx / Nx
    x = np.arange(Nx) * dx
    x_src = 20.0
    x0 = 36.0
    r0 = x0 - x_src
    r_soft = 2.0
    eps_g = 0.02
    r_x = x - x_src
    r_x = r_x - Lx * np.round(r_x / Lx)
    u_prof = eps_g / np.sqrt(r_x**2 + r_soft**2)
    a_N_ref = -eps_g * r0 / ((r0**2 + r_soft**2) ** 1.5)

    N_f = np.exp(-c_alpha * u_prof)
    Om_f = np.exp(c_beta * u_prof)
    kw0 = 2.5
    sig_x = 2.5
    w_mass = (Om_f**3) / N_f
    c_grad = N_f * Om_f
    k_pot = N_f * (Om_f**3) * (kw0**2)

    phi = np.exp(-0.5 * ((x - x0) / sig_x) ** 2)
    pi = np.zeros_like(phi)
    dt = 0.02 if Nx <= 1024 else 0.01
    nsteps = int(round(12.0 / dt))

    c_ph = 0.5 * (c_grad + np.roll(c_grad, -1))
    c_mh = 0.5 * (c_grad + np.roll(c_grad, 1))

    def accel(p: np.ndarray) -> np.ndarray:
        div_f = (c_ph * (np.roll(p, -1) - p) - c_mh * (p - np.roll(p, 1))) / (dx**2)
        return (div_f - k_pot * p) / w_mass

    def energy(p: np.ndarray, v_p: np.ndarray) -> float:
        dp = (np.roll(p, -1) - p) / dx
        return 0.5 * float(np.sum(w_mass * v_p**2 + c_ph * dp**2 + k_pot * p**2)) * dx

    E0 = energy(phi, pi)
    ts: list[float] = []
    xcs: list[float] = []
    stride = 10 if Nx <= 1024 else 20
    for st in range(nsteps + 1):
        if st % stride == 0:
            dp = (np.roll(phi, -1) - phi) / dx
            ed = 0.5 * (
                w_mass * pi**2
                + 0.5 * (c_ph * dp**2 + np.roll(c_ph * dp**2, 1))
                + k_pot * phi**2
            )
            ts.append(st * dt)
            xcs.append(float(np.sum(x * ed) / np.sum(ed)))
        if st < nsteps:
            a1 = accel(phi)
            pi_h = pi + 0.5 * dt * a1
            phi = phi + dt * pi_h
            a2 = accel(phi)
            pi = pi_h + 0.5 * dt * a2
    E1 = energy(phi, pi)
    coef = np.polyfit(np.array(ts), np.array(xcs), 2)
    a_meas = 2.0 * float(coef[0])
    apple_fall_rat = a_meas / a_N_ref

    # Prescribed-lapse relational flash-exchange check between roof (r=24) and basement (r=12):
    # Roof oscillator emits flashes at successive full periods; each flash arrives at basement
    # delayed by static transit time t_flight, which cancels in inter-arrival intervals.
    r_base, r_roof = 12.0, 24.0
    u_base = eps_g / math.sqrt(r_base**2 + r_soft**2)
    u_roof = eps_g / math.sqrt(r_roof**2 + r_soft**2)
    t_flight = _flash_transit_exact(c_alpha, c_beta)
    om_roof = math.exp(-c_alpha * u_roof) * kw0
    om_base = math.exp(-c_alpha * u_base) * kw0
    dt_c = 0.005
    n_c = 8000
    yr, vr = 1.0, 0.0
    yb, vb = 1.0, 0.0
    z_r: list[float] = []
    z_b: list[float] = []
    for st in range(n_c):
        yr_old, yb_old = yr, yb
        vr_h = vr - 0.5 * dt_c * (om_roof**2) * yr
        yr = yr + dt_c * vr_h
        vr = vr_h - 0.5 * dt_c * (om_roof**2) * yr
        vb_h = vb - 0.5 * dt_c * (om_base**2) * yb
        yb = yb + dt_c * vb_h
        vb = vb_h - 0.5 * dt_c * (om_base**2) * yb
        if yr_old * yr <= 0.0 and yr_old != yr:
            z_r.append((st + abs(yr_old) / abs(yr - yr_old)) * dt_c)
        if yb_old * yb <= 0.0 and yb_old != yb:
            z_b.append((st + abs(yb_old) / abs(yb - yb_old)) * dt_c)
    # Arrival times of 5 successive roof flashes at basement (t_emit + t_flight)
    t_arr = [z_r[2 * k] + t_flight for k in range(5)]
    # Average basement ticks per roof flash interval = (inter-arrival interval) / (basement full period)
    dt_arr_mean = float(np.mean(np.diff(t_arr)))
    T_base_meas = 2.0 * (z_b[-1] - z_b[0]) / (len(z_b) - 1)
    rel_clock_shift = (dt_arr_mean / T_base_meas) - 1.0
    pred_clock_shift = math.exp(-c_alpha * (u_base - u_roof)) - 1.0

    return {
        "Nx": int(Nx),
        "apple_fall_rat": float(apple_fall_rat),
        "energy_rel_drift": float(abs(E1 - E0) / E0),
        "flash_transit_time": float(t_flight),
        "rel_clock_shift_meas": float(rel_clock_shift),
        "rel_clock_shift_pred": float(pred_clock_shift),
        "rel_clock_shift_err": float(abs(rel_clock_shift - pred_clock_shift)),
    }


def _wkb_1x_photon_reference() -> tuple[float, float]:
    """Pure analytic straight-ray 1x WKB fixed-time centroid shift reference on L=80 over T=36."""
    x_i, y_i = 22.0, 40.0
    xm, ym = 40.0, 24.0
    b = y_i - ym
    eps2 = 0.04
    r_soft = 2.0
    T_flight = 36.0
    xs = x_i + T_flight * GL48_S
    rx = xs - xm
    r_sq = rx**2 + b**2 + r_soft**2
    u_v = eps2 / np.sqrt(r_sq)
    du_dy = -eps2 * b / (r_sq**1.5)
    dx_shap_1x = -float(np.sum(u_v * GL48_W) * T_flight)
    dy_bend_1x = float(np.sum((1.0 - GL48_S) * du_dy * GL48_W) * (T_flight**2))
    return dx_shap_1x, dy_bend_1x


def _run_2d_photon_wave(c_alpha: float, c_beta: float, N2: int = 320) -> dict[str, Any]:
    """Live 4th-order 2D massless photon wave packet on enlarged L=80 box (fixed-time centroid shift)."""
    L2 = 80.0
    d2 = L2 / N2
    g = np.arange(N2) * d2
    X, Y = np.meshgrid(g, g, indexing="ij")
    xm, ym = 40.0, 24.0
    rx = X - xm
    rx = rx - L2 * np.round(rx / L2)
    ry = Y - ym
    ry = ry - L2 * np.round(ry / L2)
    eps2 = 0.04
    r_soft = 2.0
    u2 = eps2 / np.sqrt(rx**2 + ry**2 + r_soft**2)
    Nf = np.exp(-c_alpha * u2)
    Omf = np.exp(c_beta * u2)
    wm = (Omf**3) / Nf
    cg = Nf * Omf
    cloc = Nf / Omf

    x_i, y_i = 22.0, 40.0
    kx0 = 2.0
    sig = 2.6
    env = np.exp(-0.5 * (((X - x_i) ** 2 + (Y - y_i) ** 2) / sig**2))
    phi_c = env * np.exp(1j * kx0 * (X - x_i))
    phi = phi_c.real

    def _d1(arr: np.ndarray, ax: int) -> np.ndarray:
        return (
            -np.roll(arr, -2, axis=ax)
            + 8.0 * np.roll(arr, -1, axis=ax)
            - 8.0 * np.roll(arr, 1, axis=ax)
            + np.roll(arr, 2, axis=ax)
        ) / (12.0 * d2)

    def _d2(arr: np.ndarray, ax: int) -> np.ndarray:
        return (
            -np.roll(arr, -2, axis=ax)
            + 16.0 * np.roll(arr, -1, axis=ax)
            - 30.0 * arr
            + 16.0 * np.roll(arr, 1, axis=ax)
            - np.roll(arr, 2, axis=ax)
        ) / (12.0 * d2**2)

    # Exact 2D discrete forward-branch initialization scaled by local speed c_loc(X, Y)
    kx_f = 2.0 * math.pi * np.fft.fftfreq(N2, d=d2)
    ky_f = 2.0 * math.pi * np.fft.fftfreq(N2, d=d2)
    KXF, KYF = np.meshgrid(kx_f, ky_f, indexing="ij")
    lam_x = (30.0 - 32.0 * np.cos(KXF * d2) + 2.0 * np.cos(2.0 * KXF * d2)) / (12.0 * d2**2)
    lam_y = (30.0 - 32.0 * np.cos(KYF * d2) + 2.0 * np.cos(2.0 * KYF * d2)) / (12.0 * d2**2)
    om2_disc = np.sqrt(np.maximum(lam_x + lam_y, 0.0))
    pi = cloc * np.fft.ifft2(-1j * om2_disc * np.fft.fft2(phi_c)).real
    cg_x = _d1(cg, 0)
    cg_y = _d1(cg, 1)

    dt = 0.06 if N2 <= 320 else 0.048
    nsteps = int(round(36.0 / dt))

    def _div_op(p: np.ndarray) -> np.ndarray:
        return cg * (_d2(p, 0) + _d2(p, 1)) + cg_x * _d1(p, 0) + cg_y * _d1(p, 1)

    def acc2(p: np.ndarray) -> np.ndarray:
        return _div_op(p) / wm

    def en2(p: np.ndarray, v_p: np.ndarray) -> float:
        # Operator-consistent discrete quadratic energy matching the 4th-order wave operator
        return 0.5 * float(np.sum(wm * v_p**2 - p * _div_op(p))) * (d2**2)

    E0 = en2(phi, pi)
    for _ in range(nsteps):
        a1 = acc2(phi)
        pi_h = pi + 0.5 * dt * a1
        phi = phi + dt * pi_h
        a2 = acc2(phi)
        pi = pi_h + 0.5 * dt * a2
    E1 = en2(phi, pi)

    px = _d1(phi, 0)
    py = _d1(phi, 1)
    ed = 0.5 * (wm * pi**2 + cg * (px**2 + py**2))
    etot = float(np.sum(ed))
    x_end = float(np.sum(X * ed) / etot)
    y_end = float(np.sum(Y * ed) / etot)
    return {
        "N2": int(N2),
        "x_end": x_end,
        "y_end": y_end,
        "energy_rel_drift": float(abs(E1 - E0) / E0),
    }


def _run_static_null_cone_light_benchmark() -> dict[str, Any]:
    """4th-order static null-cone refractive-speed benchmark solving g00 + 2 g0x v + gxx v^2 = 0.

    Measures instantaneous transverse deflection ratios on static beam speed profiles; dynamical
    moving-source off-diagonal light-light encounters remain in open seam M-G3.
    """
    L2 = 80.0
    N2 = 200
    d2 = L2 / N2
    g = np.arange(N2) * d2
    X, Y = np.meshgrid(g, g, indexing="ij")
    xm, ym = 40.0, 24.0
    rx = X - xm
    rx = rx - L2 * np.round(rx / L2)
    ry = Y - ym
    ry = ry - L2 * np.round(ry / L2)
    eps2 = 0.02
    r_soft = 2.0
    u2 = eps2 / np.sqrt(rx**2 + ry**2 + r_soft**2)

    def _null_speed(g00: np.ndarray, g0x: np.ndarray, gxx: np.ndarray, direction: int) -> np.ndarray:
        disc = np.sqrt(np.maximum(g0x**2 - g00 * gxx, 0.0))
        v_root = (-g0x + disc) / gxx if direction > 0 else (-g0x - disc) / gxx
        return np.abs(v_root)

    def _d1(arr: np.ndarray, ax: int) -> np.ndarray:
        return (
            -np.roll(arr, -2, axis=ax)
            + 8.0 * np.roll(arr, -1, axis=ax)
            - 8.0 * np.roll(arr, 1, axis=ax)
            + np.roll(arr, 2, axis=ax)
        ) / (12.0 * d2)

    def _d2(arr: np.ndarray, ax: int) -> np.ndarray:
        return (
            -np.roll(arr, -2, axis=ax)
            + 16.0 * np.roll(arr, -1, axis=ax)
            - 30.0 * arr
            + 16.0 * np.roll(arr, 1, axis=ax)
            - np.roll(arr, 2, axis=ax)
        ) / (12.0 * d2**2)

    def _run_c4(c_field: np.ndarray, t_dur: float) -> tuple[float, float]:
        x_i, y_i = 24.0, 40.0
        kx0 = 2.0
        sig = 2.6
        env = np.exp(-0.5 * (((X - x_i) ** 2 + (Y - y_i) ** 2) / sig**2))
        phi = env * np.cos(kx0 * (X - x_i))
        pi = -c_field * _d1(phi, 0)
        c2 = c_field**2
        c2x = _d1(c2, 0)
        c2y = _d1(c2, 1)
        dt = 0.08
        nsteps = int(round(t_dur / dt))
        for _ in range(nsteps):
            a1 = c2 * (_d2(phi, 0) + _d2(phi, 1)) + c2x * _d1(phi, 0) + c2y * _d1(phi, 1)
            pi_h = pi + 0.5 * dt * a1
            phi = phi + dt * pi_h
            a2 = c2 * (_d2(phi, 0) + _d2(phi, 1)) + c2x * _d1(phi, 0) + c2y * _d1(phi, 1)
            pi = pi_h + 0.5 * dt * a2
        px = _d1(phi, 0)
        py = _d1(phi, 1)
        ed = 0.5 * (pi**2 + c2 * (px**2 + py**2))
        etot = float(np.sum(ed))
        return float(np.sum(X * ed) / etot), float(np.sum(Y * ed) / etot)

    zeros = np.zeros_like(u2)
    c_flat = _null_speed(-np.ones_like(u2), zeros, np.ones_like(u2), +1)
    c_star = _null_speed(-((1.0 - u2) ** 2), zeros, (1.0 + u2) ** 2, +1)
    c_par = _null_speed(-1.0 + 4.0 * u2, -4.0 * u2, 1.0 + 4.0 * u2, +1)
    c_anti = _null_speed(-1.0 + 4.0 * u2, -4.0 * u2, 1.0 + 4.0 * u2, -1)

    x_flat, y_flat = _run_c4(c_flat, 32.0)
    _, y_star = _run_c4(c_star, 32.0)
    _, y_par = _run_c4(c_par, 32.0)
    _, y_anti = _run_c4(c_anti, 32.0)
    dy_star = y_star - y_flat
    dy_par = y_par - y_flat
    dy_anti = y_anti - y_flat
    return {
        "benchmark_scope": "static_null_cone_refractive_speed",
        "v_flat_group": float((x_flat - 24.0) / 32.0),
        "y_flat": float(y_flat),
        "dy_starlight_2x": float(dy_star),
        "dy_parallel": float(dy_par),
        "parallel_vs_starlight": float(dy_par / dy_star),
        "dy_antiparallel_inst": float(dy_anti),
        "antiparallel_inst_vs_starlight": float(dy_anti / dy_star),
    }


def run_p52b1_wave_showdown(pool: cf.ProcessPoolExecutor) -> dict[str, Any]:
    k_rats = [0.0, 0.25, 0.55, 0.90, 1.35]
    fut_sr = [pool.submit(_run_4d_box_complex_single, kr, 32) for kr in k_rats]
    fut_sr_ref0 = pool.submit(_run_4d_box_complex_single, 0.0, 48)
    fut_sr_ref9 = pool.submit(_run_4d_box_complex_single, 0.90, 48)

    laws = [
        ("ShrinkBoth_1to1", 1.0, 1.0),
        ("Micro_1A_WaitOnly", 1.0, 0.0),
        ("Micro_1B_DetourOnly", 0.0, 1.0),
        ("Cand2_3DCrowding", 3.0, 1.0),
        ("Cand135_Flat5D", 1.0, 0.5),
    ]
    fut_fall = {nm: pool.submit(_run_trapped_fall_and_relational_clock, ca, cb, 1024) for nm, ca, cb in laws}
    fut_fall_ref = pool.submit(_run_trapped_fall_and_relational_clock, 1.0, 1.0, 2048)
    fut_ph_flat = pool.submit(_run_2d_photon_wave, 0.0, 0.0, 320)
    fut_ph = {nm: pool.submit(_run_2d_photon_wave, ca, cb, 320) for nm, ca, cb in laws}
    fut_ph_flat_ref = pool.submit(_run_2d_photon_wave, 0.0, 0.0, 400)
    fut_ph_sb_ref = pool.submit(_run_2d_photon_wave, 1.0, 1.0, 400)
    fut_par = pool.submit(_run_static_null_cone_light_benchmark)

    sr_raw = [f.result() for f in fut_sr]
    m_rest_32 = sr_raw[0]["E_per_Q"]
    om0_32 = sr_raw[0]["om_comov"]
    sr_rows: list[dict[str, Any]] = []
    for r in sr_raw:
        vm = r["v_meas"]
        sc = math.sqrt(max(1.0 - vm**2, 0.0))
        sg = 1.0 / sc
        sp_p = sg * vm
        c_rat = r["om_comov"] / om0_32
        e_rat = r["E_per_Q"] / m_rest_32
        p_rat = r["P_per_Q"] / m_rest_32
        inv_err = abs(e_rat**2 - p_rat**2 - 1.0)
        sr_rows.append(
            {
                "k_rat": r["k_rat"],
                "Nw": r["Nw"],
                "v_meas": vm,
                "clock_rat_meas": float(c_rat),
                "sr_clock_pred": float(sc),
                "clock_abs_err": float(abs(c_rat - sc)),
                "energy_per_action_rat": float(e_rat),
                "sr_energy_pred": float(sg),
                "energy_per_action_abs_err": float(abs(e_rat - sg)),
                "momentum_per_action_rat": float(p_rat),
                "sr_momentum_pred": float(sp_p),
                "momentum_per_action_abs_err": float(abs(p_rat - sp_p)),
                "dispersion_inv_err": float(inv_err),
                "energy_rel_drift": r["energy_rel_drift"],
                "action_rel_drift": r["action_rel_drift"],
                "momentum_energy_norm_drift": r["momentum_energy_norm_drift"],
                "n_phase_samples": r["n_phase_samples"],
            }
        )

    sr_r0_48 = fut_sr_ref0.result()
    sr_r9_48 = fut_sr_ref9.result()
    c_48 = sr_r9_48["om_comov"] / sr_r0_48["om_comov"]
    e_48 = sr_r9_48["E_per_Q"] / sr_r0_48["E_per_Q"]
    sr_b9 = sr_rows[3]

    ph_flat = fut_ph_flat.result()
    ph_flat_ref = fut_ph_flat_ref.result()
    ph_sb_ref = fut_ph_sb_ref.result()
    dx_wkb_1x, dy_wkb_1x = _wkb_1x_photon_reference()

    law_results: dict[str, Any] = {}
    for nm, ca, cb in laws:
        fr = fut_fall[nm].result()
        pr = fut_ph[nm].result()
        dy_m = pr["y_end"] - ph_flat["y_end"]
        dx_m = pr["x_end"] - ph_flat["x_end"]
        bend_vs_1x = dy_m / dy_wkb_1x
        shap_vs_1x = dx_m / dx_wkb_1x
        af = fr["apple_fall_rat"]
        gam_eff = (bend_vs_1x / af - 1.0) if abs(af) > 0.05 else None
        law_results[nm] = {
            "c_alpha": float(ca),
            "c_beta": float(cb),
            "apple_fall_rat": float(af),
            "fall_energy_drift": float(fr["energy_rel_drift"]),
            "flash_transit_time": float(fr["flash_transit_time"]),
            "rel_clock_shift_meas": float(fr["rel_clock_shift_meas"]),
            "rel_clock_shift_pred": float(fr["rel_clock_shift_pred"]),
            "rel_clock_shift_err": float(fr["rel_clock_shift_err"]),
            "photon_x_end": float(pr["x_end"]),
            "photon_y_end": float(pr["y_end"]),
            "photon_bend_vs_1x_wkb": float(bend_vs_1x),
            "photon_shapiro_vs_1x_wkb": float(shap_vs_1x),
            "photon_energy_drift": float(pr["energy_rel_drift"]),
            "gamma_eff": None if gam_eff is None else float(gam_eff),
        }

    fall_ref = fut_fall_ref.result()
    bend_sb_400 = (ph_sb_ref["y_end"] - ph_flat_ref["y_end"]) / dy_wkb_1x
    shap_sb_400 = (ph_sb_ref["x_end"] - ph_flat_ref["x_end"]) / dx_wkb_1x
    gam_sb_400 = bend_sb_400 / fall_ref["apple_fall_rat"] - 1.0

    return {
        "sr_4d_box": {
            "velocities": sr_rows,
            "max_clock_err": float(max(r["clock_abs_err"] for r in sr_rows)),
            "max_energy_per_action_err": float(max(r["energy_per_action_abs_err"] for r in sr_rows)),
            "max_momentum_per_action_err": float(max(r["momentum_per_action_abs_err"] for r in sr_rows)),
            "max_dispersion_inv_err": float(max(r["dispersion_inv_err"] for r in sr_rows)),
            "max_energy_drift": float(max(r["energy_rel_drift"] for r in sr_rows)),
            "max_action_drift": float(max(r["action_rel_drift"] for r in sr_rows)),
            "max_momentum_energy_norm_drift": float(max(r["momentum_energy_norm_drift"] for r in sr_rows)),
            "refinement_Nw48_k0p90": {
                "clock_rat_Nw32": float(sr_b9["clock_rat_meas"]),
                "clock_rat_Nw48": float(c_48),
                "clock_diff": float(abs(c_48 - sr_b9["clock_rat_meas"])),
                "energy_per_action_Nw32": float(sr_b9["energy_per_action_rat"]),
                "energy_per_action_Nw48": float(e_48),
                "energy_diff": float(abs(e_48 - sr_b9["energy_per_action_rat"])),
            },
        },
        "shrink_both_showdown": {
            "wkb_1x_analytic_ref": {"dx_shapiro_1x": float(dx_wkb_1x), "dy_bend_1x": float(dy_wkb_1x)},
            "flat_baseline_320": {
                "x_end": float(ph_flat["x_end"]),
                "y_end": float(ph_flat["y_end"]),
                "energy_rel_drift": float(ph_flat["energy_rel_drift"]),
            },
            "flat_baseline_400": {
                "x_end": float(ph_flat_ref["x_end"]),
                "y_end": float(ph_flat_ref["y_end"]),
                "energy_rel_drift": float(ph_flat_ref["energy_rel_drift"]),
            },
            "laws": law_results,
            "shrink_both_refinement": {
                "apple_fall_1024": float(law_results["ShrinkBoth_1to1"]["apple_fall_rat"]),
                "apple_fall_2048": float(fall_ref["apple_fall_rat"]),
                "apple_fall_diff": float(
                    abs(fall_ref["apple_fall_rat"] - law_results["ShrinkBoth_1to1"]["apple_fall_rat"])
                ),
                "photon_x_end_400": float(ph_sb_ref["x_end"]),
                "photon_y_end_400": float(ph_sb_ref["y_end"]),
                "photon_bend_320": float(law_results["ShrinkBoth_1to1"]["photon_bend_vs_1x_wkb"]),
                "photon_bend_400": float(bend_sb_400),
                "photon_bend_diff": float(
                    abs(bend_sb_400 - law_results["ShrinkBoth_1to1"]["photon_bend_vs_1x_wkb"])
                ),
                "photon_shapiro_320": float(law_results["ShrinkBoth_1to1"]["photon_shapiro_vs_1x_wkb"]),
                "photon_shapiro_400": float(shap_sb_400),
                "photon_shapiro_diff": float(
                    abs(shap_sb_400 - law_results["ShrinkBoth_1to1"]["photon_shapiro_vs_1x_wkb"])
                ),
                "gamma_eff_400": float(gam_sb_400),
                "gamma_eff_diff": float(
                    abs(gam_sb_400 - float(law_results["ShrinkBoth_1to1"]["gamma_eff"]))
                ),
            },
        },
        "parallel_vs_trapped_light": fut_par.result(),
    }


# ==============================================================================
# P52B.2: FINITE REAL-SPACE 3D n_s = 2 n_f GRAIN GRAPHS (FIXED-DENSITY SCALING)
# ==============================================================================


def _spin3_rk4_intertwining_check() -> dict[str, Any]:
    """Independent RK4 Spin(3) parallel-transport intertwining verification (xi=+1 vs -1 vs 0)."""
    S = [
        np.array([[0, 1], [1, 0]], dtype=np.complex128),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    eps, qz = 0.08, 1.3
    z0, dz, dx, dy = 0.4, 0.7, 0.5, -0.3
    hs_g = eps * np.cos(qz * (z0 + GL12_S * dz))
    inv_xx = float(np.sum(np.exp(-hs_g) * GL12_W))
    inv_yy = float(np.sum(np.exp(hs_g) * GL12_W))
    px, py = dx / inv_xx, dy / inv_yy

    n_rk = 1600
    ds = 1.0 / n_rk
    V0 = np.array([0.3, -0.5, 0.8], dtype=np.float64)
    V = V0.copy()
    U = np.eye(2, dtype=np.complex128)
    for k in range(n_rk):
        s = k * ds

        def _om(sv: float) -> tuple[np.ndarray, np.ndarray]:
            hv = eps * math.cos(qz * (z0 + sv * dz))
            hp = -eps * qz * math.sin(qz * (z0 + sv * dz))
            w13 = 0.5 * hp * math.exp(-0.5 * hv) * px
            w23 = -0.5 * hp * math.exp(0.5 * hv) * py
            Om = np.array([[0.0, 0.0, w13], [0.0, 0.0, w23], [-w13, -w23, 0.0]])
            As = 0.5 * w13 * (-1j * S[1]) + 0.5 * w23 * (1j * S[0])
            return Om, As

        O1, A1 = _om(s)
        O2, A2 = _om(s + 0.5 * ds)
        O4, A4 = _om(s + ds)
        k1 = -O1 @ V
        k2 = -O2 @ (V + 0.5 * ds * k1)
        k3 = -O2 @ (V + 0.5 * ds * k2)
        k4 = -O4 @ (V + ds * k3)
        V = V + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        u1 = -A1 @ U
        u2 = -A2 @ (U + 0.5 * ds * u1)
        u3 = -A2 @ (U + 0.5 * ds * u2)
        u4 = -A4 @ (U + ds * u3)
        U = U + (ds / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4)

    V0_s = V0[0] * S[0] + V0[1] * S[1] + V0[2] * S[2]
    V1_s = V[0] * S[0] + V[1] * S[1] + V[2] * S[2]
    rk4_err = float(np.max(np.abs(U @ V0_s @ U.conj().T - V1_s)))

    hps_g = -eps * qz * np.sin(qz * (z0 + GL12_S * dz))
    a1 = 0.25 * py * float(np.sum(hps_g * np.exp(0.5 * hs_g) * GL12_W))
    a2 = 0.25 * px * float(np.sum(hps_g * np.exp(-0.5 * hs_g) * GL12_W))
    an = math.hypot(a1, a2)
    U_pos = math.cos(an) * np.eye(2) + 1j * (math.sin(an) / an) * (a1 * S[0] + a2 * S[1])
    U_neg = U_pos.conj().T
    err_xi_pos = float(np.max(np.abs(U_pos @ V0_s @ U_pos.conj().T - V1_s)))
    err_xi_neg = float(np.max(np.abs(U_neg @ V0_s @ U_neg.conj().T - V1_s)))
    err_xi_0 = float(np.max(np.abs(V0_s - V1_s)))
    return {
        "rk4_exact_err": float(rk4_err),
        "magnus_xi_pos1_err": float(err_xi_pos),
        "magnus_xi_neg1_err": float(err_xi_neg),
        "no_transport_xi0_err": float(err_xi_0),
    }


def _eval_3d_mult_quad(
    pts: np.ndarray, L: float, ell: float, m0: float, r_W: float, qz: float, eps: float, pol: str
) -> tuple[float, float, float]:
    """3D n_s = 2 n_f (1 complex scalar + 1 twisted-Wilson Spin(3) Dirac) on finite graph."""
    N = pts.shape[0]
    dx = _min_image(pts[None, :, :] - pts[:, None, :], L)
    z_i = pts[:, 2][:, None]
    dz = dx[:, :, 2]
    z_s = z_i[:, :, None] + dz[:, :, None] * GL12_S[None, None, :]
    h_s = eps * np.cos(qz * z_s)
    hp_s = -eps * qz * np.sin(qz * z_s)
    ux, uy = dx[:, :, 0], dx[:, :, 1]
    hm = eps * np.cos(qz * (z_i + 0.5 * dz))

    if pol == "plus":
        inv_xx = np.sum(np.exp(-h_s) * GL12_W[None, None, :], axis=2)
        inv_yy = np.sum(np.exp(h_s) * GL12_W[None, None, :], axis=2)
        px = ux / inv_xx
        py = uy / inv_yy
        d2 = ux * px + uy * py + dz**2
        ex = np.exp(-0.5 * hm) * px
        ey = np.exp(0.5 * hm) * py
        ez = dz
        ang_1 = -0.25 * py * np.sum(hp_s * np.exp(0.5 * h_s) * GL12_W[None, None, :], axis=2)
        ang_2 = -0.25 * px * np.sum(hp_s * np.exp(-0.5 * h_s) * GL12_W[None, None, :], axis=2)
    else:
        inv_s2 = 1.0 / math.sqrt(2.0)
        up = (ux + uy) * inv_s2
        um = (-ux + uy) * inv_s2
        inv_pp = np.sum(np.exp(-h_s) * GL12_W[None, None, :], axis=2)
        inv_mm = np.sum(np.exp(h_s) * GL12_W[None, None, :], axis=2)
        pp = up / inv_pp
        pm = um / inv_mm
        d2 = up * pp + um * pm + dz**2
        ep = np.exp(-0.5 * hm) * pp
        em = np.exp(0.5 * hm) * pm
        ex = (ep - em) * inv_s2
        ey = (ep + em) * inv_s2
        ez = dz
        a_p = -0.25 * pm * np.sum(hp_s * np.exp(0.5 * h_s) * GL12_W[None, None, :], axis=2)
        a_m = -0.25 * pp * np.sum(hp_s * np.exp(-0.5 * h_s) * GL12_W[None, None, :], axis=2)
        ang_1 = (a_p - a_m) * inv_s2
        ang_2 = (a_p + a_m) * inv_s2

    W = np.exp(-d2 / (2.0 * ell**2))
    np.fill_diagonal(W, 0.0)
    deg = np.sum(W, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    Wn = W * inv_sq[:, None] * inv_sq[None, :]

    L_sc = (2.0 / ell**2) * (np.eye(N) - Wn)
    c_sc = sla.cholesky(L_sc + (m0**2) * np.eye(N), lower=True, check_finite=False)
    gam_sc = 2.0 * float(np.sum(np.log(np.diag(c_sc))))

    ang_n = np.sqrt(ang_1**2 + ang_2**2)
    ca = np.cos(ang_n)
    sa_over = np.where(
        ang_n > 1e-12,
        np.sin(ang_n) / np.where(ang_n > 1e-12, ang_n, 1.0),
        1.0 - ang_n**2 / 6.0,
    )
    U00 = ca
    U01 = sa_over * (1j * ang_1 + ang_2)
    U10 = sa_over * (1j * ang_1 - ang_2)
    U11 = ca

    E00 = ez
    E01 = ex - 1j * ey
    E10 = ex + 1j * ey
    E11 = -ez
    A00 = 0.5 * ((E00 * U00 + E01 * U10) + (U00 * E00 + U01 * E10))
    A01 = 0.5 * ((E00 * U01 + E01 * U11) + (U00 * E01 + U01 * E11))
    A10 = 0.5 * ((E10 * U00 + E11 * U10) + (U10 * E00 + U11 * E10))
    A11 = 0.5 * ((E10 * U01 + E11 * U11) + (U10 * E01 + U11 * E11))

    c_d = 1j / (ell**2)
    c_w = 2.0 * r_W / ell
    M = np.empty((2 * N, 2 * N), dtype=np.complex128)
    eyeN = np.eye(N)
    M[0::2, 0::2] = c_d * Wn * A00 + 1j * c_w * (eyeN - Wn * U00)
    M[0::2, 1::2] = c_d * Wn * A01 - 1j * c_w * (Wn * U01)
    M[1::2, 0::2] = c_d * Wn * A10 - 1j * c_w * (Wn * U10)
    M[1::2, 1::2] = c_d * Wn * A11 + 1j * c_w * (eyeN - Wn * U11)
    H_f = blas.zherk(1.0, M, trans=2, lower=1)
    H_f.flat[:: 2 * N + 1] += m0**2
    c_f = sla.cholesky(H_f, lower=True, check_finite=False)
    gam_f = -1.0 * float(np.sum(np.log(np.diag(c_f).real)))
    return gam_sc, gam_f, gam_sc + gam_f


def _eval_3d_gm_peierls(
    pts: np.ndarray, L: float, ell: float, m0: float, q1: float, eps: float
) -> dict[str, float]:
    """Bosonic gravitomagnetic Peierls stiffness vs longitudinal unitary pure-gauge control.

    Evaluates the scalar Peierls determinant with cosine normalization M_gm = 2 * pi_trans / q1^2;
    fermionic Peierls sign evaluation is left to future work.
    """
    N = pts.shape[0]
    dx = _min_image(pts[None, :, :] - pts[:, None, :], L)
    d2 = np.sum(dx**2, axis=2)
    W0 = np.exp(-d2 / (2.0 * ell**2))
    np.fill_diagonal(W0, 0.0)
    deg = np.sum(W0, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    Wn = W0 * inv_sq[:, None] * inv_sq[None, :]
    eyeN = np.eye(N, dtype=np.complex128)
    xm = pts[:, 0][:, None] + 0.5 * dx[:, :, 0]
    ym = pts[:, 1][:, None] + 0.5 * dx[:, :, 1]
    dx0 = dx[:, :, 0]
    dy0 = dx[:, :, 1]

    k0_v = 6.0 * GL12_S
    k0_w = 6.0 * GL12_W * (2.0 / (2.0 * math.pi))

    def _run_phase(theta_unit: np.ndarray, e_val: float) -> float:
        tot = 0.0
        for k0, kw in zip(k0_v, k0_w):
            ph = np.exp(1j * k0 * e_val * theta_unit)
            H = (2.0 / ell**2) * (eyeN - Wn * ph) + (k0**2 + m0**2) * eyeN
            c = sla.cholesky(H, lower=True, check_finite=False)
            tot += kw * 2.0 * float(np.sum(np.log(np.diag(c).real)))
        return tot / (L**3)

    th_trans = dy0 * np.cos(q1 * xm) * np.sinc((q1 * dx0) / (2.0 * math.pi))
    th_long = dy0 * np.cos(q1 * ym) * np.sinc((q1 * dy0) / (2.0 * math.pi))

    f0 = _run_phase(np.zeros_like(dy0), 0.0)
    pi_trans = (_run_phase(th_trans, eps) + _run_phase(th_trans, -eps) - 2.0 * f0) / (eps**2)
    pi_long = (_run_phase(th_long, eps) + _run_phase(th_long, -eps) - 2.0 * f0) / (eps**2)
    return {
        "pi_gm_trans": float(pi_trans),
        "M_gm_trans": float(2.0 * pi_trans / (q1**2)),
        "pi_gm_long_pure_gauge": float(pi_long),
    }


def _eval_cand2_density_crowding_on_graph(
    pts: np.ndarray, L: float, ell: float, m0: float, qz: float, eps: float
) -> dict[str, float]:
    """Candidate 2 scalar determinant crowding: 0 on constant-volume +/x vs >0 static compression."""
    N = pts.shape[0]
    dx = _min_image(pts[None, :, :] - pts[:, None, :], L)
    d2_0 = np.sum(dx**2, axis=2)
    W0 = np.exp(-d2_0 / (2.0 * ell**2))
    np.fill_diagonal(W0, 0.0)
    deg0 = np.sum(W0, axis=1)
    inv0 = 1.0 / np.sqrt(deg0)
    Wn0 = W0 * inv0[:, None] * inv0[None, :]
    z_i = pts[:, 2]

    def _eval_crowding(det_g_i: np.ndarray) -> float:
        j_fac = np.sqrt(np.sqrt(det_g_i))
        L_c = (2.0 / ell**2) * (np.diag(np.sqrt(det_g_i)) - Wn0 * j_fac[:, None] * j_fac[None, :])
        c = sla.cholesky(L_c + (m0**2) * np.eye(N), lower=True, check_finite=False)
        return 2.0 * float(np.sum(np.log(np.diag(c)))) / (L**3)

    det_plus_p = np.exp(eps * np.cos(qz * z_i)) * np.exp(-eps * np.cos(qz * z_i))
    det_plus_m = np.exp(-eps * np.cos(qz * z_i)) * np.exp(eps * np.cos(qz * z_i))
    det_cross_p = np.cosh(eps * np.cos(qz * z_i)) ** 2 - np.sinh(eps * np.cos(qz * z_i)) ** 2
    det_cross_m = np.cosh(-eps * np.cos(qz * z_i)) ** 2 - np.sinh(-eps * np.cos(qz * z_i)) ** 2
    det_comp_p = np.exp(2.0 * eps * np.cos(qz * z_i))
    det_comp_m = np.exp(-2.0 * eps * np.cos(qz * z_i))
    f0 = _eval_crowding(np.ones(N))
    pi_c2_plus = (_eval_crowding(det_plus_p) + _eval_crowding(det_plus_m) - 2.0 * f0) / (eps**2)
    pi_c2_cross = (_eval_crowding(det_cross_p) + _eval_crowding(det_cross_m) - 2.0 * f0) / (eps**2)
    pi_c2_comp = (_eval_crowding(det_comp_p) + _eval_crowding(det_comp_m) - 2.0 * f0) / (eps**2)
    return {
        "max_det_plus_err": float(
            max(np.max(np.abs(det_plus_p - 1.0)), np.max(np.abs(det_plus_m - 1.0)))
        ),
        "max_det_cross_err": float(
            max(np.max(np.abs(det_cross_p - 1.0)), np.max(np.abs(det_cross_m - 1.0)))
        ),
        "pi_c2_plus": float(pi_c2_plus),
        "pi_c2_cross": float(pi_c2_cross),
        "pi_c2_static_compression_curv": float(pi_c2_comp),
    }


def _eval_rgg_seed_job(
    seed: int, N: int, L: float, ell: float, m0: float, r_W: float, do_q2: bool = False
) -> dict[str, Any]:
    pts = _det_uniform_points(f"p52_rgg_N{N}_s{seed}", N, 3, L)
    q1 = 2.0 * math.pi / L
    eps = 0.02
    eps_gm = 0.05
    g0 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, 0.0, 0.0, "plus")
    out: dict[str, Any] = {"seed": int(seed), "N": int(N), "L": float(L)}
    for pol in ("plus", "cross"):
        gp0 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, 0.0, eps, pol)
        gm0 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, 0.0, -eps, pol)
        gp1 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, q1, eps, pol)
        gm1 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, q1, -eps, pol)
        pi0 = (gp0[2] + gm0[2] - 2.0 * g0[2]) / (eps**2 * L**3)
        pi1 = (gp1[2] + gm1[2] - 2.0 * g0[2]) / (eps**2 * L**3)
        # Exact cosine-normalized stiffness: M(q) = (2 * Pi(q) - Pi(0)) / q^2
        m_tot = (2.0 * pi1 - pi0) / (q1**2)
        out[pol] = {"pi0": float(pi0), "pi1": float(pi1), "M_tot": float(m_tot)}
        if do_q2:
            gp2 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, 2.0 * q1, eps, pol)
            gm2 = _eval_3d_mult_quad(pts, L, ell, m0, r_W, 2.0 * q1, -eps, pol)
            pi2 = (gp2[2] + gm2[2] - 2.0 * g0[2]) / (eps**2 * L**3)
            out[pol]["pi2"] = float(pi2)
            out[pol]["M_q2"] = float((2.0 * pi2 - pi0) / ((2.0 * q1) ** 2))
            out[pol]["ratio_q2_over_q1"] = float((2.0 * pi2 - pi0) / (2.0 * pi1 - pi0))
    out["gm"] = _eval_3d_gm_peierls(pts, L, ell, m0, q1, eps_gm)
    if seed == 0 and N == 192:
        out["cand2_crowding"] = _eval_cand2_density_crowding_on_graph(pts, L, ell, m0, q1, eps)
    return out


def _eval_cubic_crystal_job(L: float, ell: float, m0: float, r_W: float) -> dict[str, Any]:
    g1 = np.linspace(0.0, L, 6, endpoint=False)
    X, Y, Z = np.meshgrid(g1, g1, g1, indexing="ij")
    cpts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    q1 = 2.0 * math.pi / L
    eps = 0.02
    g0 = _eval_3d_mult_quad(cpts, L, ell, m0, r_W, 0.0, 0.0, "plus")
    res: dict[str, Any] = {"N_crystal": int(cpts.shape[0])}
    for pol in ("plus", "cross"):
        gp0 = _eval_3d_mult_quad(cpts, L, ell, m0, r_W, 0.0, eps, pol)
        gm0 = _eval_3d_mult_quad(cpts, L, ell, m0, r_W, 0.0, -eps, pol)
        gp1 = _eval_3d_mult_quad(cpts, L, ell, m0, r_W, q1, eps, pol)
        gm1 = _eval_3d_mult_quad(cpts, L, ell, m0, r_W, q1, -eps, pol)
        pi0 = (gp0[2] + gm0[2] - 2.0 * g0[2]) / (eps**2 * L**3)
        pi1 = (gp1[2] + gm1[2] - 2.0 * g0[2]) / (eps**2 * L**3)
        res[pol] = {"pi0": float(pi0), "pi1": float(pi1)}
    res["anisotropy_sign_opposite"] = bool(res["plus"]["pi0"] * res["cross"]["pi0"] < 0.0)
    return res


def run_p52b2_finite_graphs(pool: cf.ProcessPoolExecutor) -> dict[str, Any]:
    L1, ell, m0, r_W = 7.0, 0.70, 0.70, 0.70
    # Exact fixed-density second volume: rho = 192 / 7^3 = 288 / L2^3
    L2 = L1 * ((288.0 / 192.0) ** (1.0 / 3.0))
    fut_spin = pool.submit(_spin3_rk4_intertwining_check)
    fut_192 = [pool.submit(_eval_rgg_seed_job, sd, 192, L1, ell, m0, r_W, False) for sd in range(8)]
    fut_288 = [
        pool.submit(_eval_rgg_seed_job, sd, 288, L2, ell, m0, r_W, sd == 0) for sd in range(4)
    ]
    fut_crys = pool.submit(_eval_cubic_crystal_job, L1, ell, m0, r_W)

    r192 = [f.result() for f in fut_192]
    r288 = [f.result() for f in fut_288]
    crys = fut_crys.result()
    spin_chk = fut_spin.result()

    def _agg(rows: list[dict[str, Any]], N_val: int, L_val: float) -> dict[str, Any]:
        p0_m, p0_se = _mean_se([r["plus"]["pi0"] for r in rows])
        c0_m, c0_se = _mean_se([r["cross"]["pi0"] for r in rows])
        mp_m, mp_se = _mean_se([r["plus"]["M_tot"] for r in rows])
        mc_m, mc_se = _mean_se([r["cross"]["M_tot"] for r in rows])
        gm_m, gm_se = _mean_se([r["gm"]["M_gm_trans"] for r in rows])
        gl_max = float(max(abs(r["gm"]["pi_gm_long_pure_gauge"]) for r in rows))
        iso_rel = abs(mp_m - mc_m) / max(0.5 * (abs(mp_m) + abs(mc_m)), 1e-12)
        return {
            "N": int(N_val),
            "L": float(L_val),
            "density": float(N_val / (L_val**3)),
            "q1": float(2.0 * math.pi / L_val),
            "n_seeds": int(len(rows)),
            "pi0_plus_mean": float(p0_m),
            "pi0_plus_se": float(p0_se),
            "pi0_cross_mean": float(c0_m),
            "pi0_cross_se": float(c0_se),
            "M_plus_mean": float(mp_m),
            "M_plus_se": float(mp_se),
            "M_cross_mean": float(mc_m),
            "M_cross_se": float(mc_se),
            "plus_cross_iso_rel_diff": float(iso_rel),
            "M_gm_mean": float(gm_m),
            "M_gm_se": float(gm_se),
            "gm_pure_gauge_max_abs": float(gl_max),
            "per_seed": [
                {
                    "seed": r["seed"],
                    "pi0_plus": r["plus"]["pi0"],
                    "pi0_cross": r["cross"]["pi0"],
                    "M_plus": r["plus"]["M_tot"],
                    "M_cross": r["cross"]["M_tot"],
                    "M_gm": r["gm"]["M_gm_trans"],
                    "pi_gm_long": r["gm"]["pi_gm_long_pure_gauge"],
                }
                for r in rows
            ],
        }

    s0_288 = r288[0]
    mom_scale = {
        "N": 288,
        "L": float(L2),
        "seed": 0,
        "q1": float(2.0 * math.pi / L2),
        "q2": float(4.0 * math.pi / L2),
        "M_plus_q1": float(s0_288["plus"]["M_tot"]),
        "M_plus_q2": float(s0_288["plus"]["M_q2"]),
        "ratio_plus_q2_over_q1": float(s0_288["plus"]["ratio_q2_over_q1"]),
        "M_cross_q1": float(s0_288["cross"]["M_tot"]),
        "M_cross_q2": float(s0_288["cross"]["M_q2"]),
        "ratio_cross_q2_over_q1": float(s0_288["cross"]["ratio_q2_over_q1"]),
    }

    return {
        "params": {
            "L1": L1,
            "L2_fixed_rho": float(L2),
            "density": float(192.0 / (L1**3)),
            "ell": ell,
            "m0": m0,
            "r_W": r_W,
        },
        "spin3_intertwining": spin_chk,
        "rgg_N192_L7_8seeds": _agg(r192, 192, L1),
        "rgg_N288_fixed_rho_4seeds": _agg(r288, 288, L2),
        "momentum_scaling_N288_s0": mom_scale,
        "cand2_crowding_on_graph": r192[0]["cand2_crowding"],
        "rigid_cubic_crystal_6x6x6": crys,
    }


# ==============================================================================
# P52B.3: EXACT STAGE-C ARCH2 PHYSICAL THICK-SLAB BVP, BREATHING MODE, & WEP
# ==============================================================================


def _i_half_vec(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    arr = np.maximum(np.asarray(x, dtype=float), 0.0)
    sx = np.sqrt(arr)
    ex = np.exp(-arr)
    i32 = 2.0 * (ex - math.sqrt(math.pi) * sx * sspec.erfc(sx))
    i52 = (2.0 / 3.0) * (ex - arr * i32)
    i72 = (2.0 / 5.0) * (ex - arr * i52)
    return i32, i52, i72


def _build_grid_ops_w(n_half: int, l_dom: float) -> dict[str, Any]:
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
        "d1_o": d1_o,
        "d2_o": d2_o,
        "d1_e": d1_e,
        "d2_e": d2_e,
        "ci": ci,
        "iw": ci[-1],
    }


def _solve_physical_arch2_slab(
    kap5_a: float, alpha_a: float, eps_a: float, n_half: int = 401, l_dom: float = 20.0
) -> dict[str, Any]:
    """Exact Stage-C Arch2 H=8 unified-Z4 non-minimal thick-slab BVP + T6 breathing eigensolver."""
    cw_cf, cw_cb, cw_y, cw_xb = 1.0, 0.2, 3.0, 0.4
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
        v = (
            cw_a2 * x
            + cw_a4 * (x**2)
            + cw_cf * (f7 - 0.4)
            - cw_cb * (b7 - 0.4)
            + eps_v * ((1.0 - x / cw_xb) ** 2)
        )
        dvdx = (
            cw_a2
            + 2.0 * cw_a4 * x
            - cw_cf * f5
            + cw_cb * (cw_y**2) * b5
            - (2.0 * eps_v / cw_xb) * (1.0 - x / cw_xb)
        )
        d2vdx2 = 2.0 * cw_a4 + cw_cf * f3 - cw_cb * (cw_y**4) * b3 + 2.0 * eps_v / (cw_xb**2)
        return v, 2.0 * sv * dvdx, 2.0 * dvdx + 4.0 * x * d2vdx2

    ops = _build_grid_ops_w(n_half, l_dom)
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

    for _ in range(60):
        res, sp1, sp2, kv, dkv, d2kv, fv, dfv, d2fv, ap, k_ads, lam5, vtot, dvr, d2vr, sq_b, beta = _eval_res(s)
        if float(np.max(np.abs(res))) < 1e-12:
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

    res, sp1, sp2, kv, dkv, _, fv, _, _, ap, k_ads, _, _, _, _, _, beta = _eval_res(s)
    ode_resid = float(np.max(np.abs(res)))
    if not math.isfinite(ode_resid) or ode_resid >= 1e-11:
        raise RuntimeError(f"Arch2 BVP Newton solver did not converge: resid={ode_resid}")
    a_vec = ci @ ap
    e2a = np.exp(2.0 * a_vec)
    i_tot = float(2.0 * (iw @ e2a) + e2a[-1] / k_ads)
    sig_ge = float(2.0 * (iw @ (kv * sp1**2)))
    h_grad_e = float(4.0 * (iw @ (w * kv * sp1**2)) / sig_ge)
    z4_vec = (1.0 - (s**2) / cw_xb) ** 2
    w_gam = z4_vec * (fv ** (-1.0 / 3.0))
    i_gam = float(2.0 * (iw @ w_gam) + 2.0 * w_gam[-1] / (2.0 * beta))

    # Live 5D longitudinal-gauge Einstein-scalar breathing eigenvalue (T6 master ODE):
    #   L Phi = m^2 e^{-2A} Phi  ==>  e^{+2A} L Phi = m^2 Phi
    # where L = -(d_w^2 + (2 A' - 2 r'/r) d_w + (4 A'' - 4 A' r'/r)).
    # Even Phi corresponds to odd dS (thickness breathing mode); odd Phi has no bound tachyon.
    r_can = np.sqrt(kv) * sp1
    rp_can = np.sqrt(kv) * sp2 + 0.5 * (dkv / np.sqrt(kv)) * (sp1**2)
    rr = np.where(r_can > 1e-12, rp_can / np.maximum(r_can, 1e-30), -beta)
    app = -kap5_a * (r_can**2)
    d1e, d2e = ops["d1_e"], ops["d2_e"]
    L_even = -(d2e + (2.0 * ap - 2.0 * rr)[:, None] * d1e + np.diag(4.0 * app - 4.0 * ap * rr))
    M_even = np.exp(+2.0 * a_vec)[:, None] * L_even
    evals_e, evecs_e = np.linalg.eig(M_even[:-1, :-1])
    ord_e = np.argsort(evals_e.real)
    lam_e0 = evals_e[ord_e[0]]
    vec_e0 = evecs_e[:, ord_e[0]]
    even_eig_resid = float(
        np.linalg.norm(M_even[:-1, :-1] @ vec_e0 - lam_e0 * vec_e0) / np.linalg.norm(vec_e0)
    )
    L_odd = -(d2 + (2.0 * ap - 2.0 * rr)[:, None] * d1 + np.diag(4.0 * app - 4.0 * ap * rr))
    M_odd = np.exp(+2.0 * a_vec)[:, None] * L_odd
    evals_o = np.linalg.eigvals(M_odd[1:-1, 1:-1])
    ord_o = np.argsort(evals_o.real)
    lam_o0 = evals_o[ord_o[0]]
    m2_breath = float(lam_e0.real)
    m_breath = math.sqrt(max(m2_breath, 0.0))

    return {
        "n_half": int(n_half),
        "l_dom": float(l_dom),
        "kap5": float(kap5_a),
        "h_grad_e": float(h_grad_e),
        "k_ads": float(k_ads),
        "l_ads": float(1.0 / k_ads),
        "l_ads_over_H": float((1.0 / k_ads) / h_grad_e),
        "i_gam": float(i_gam),
        "i_tot": float(i_tot),
        "ode_resid": float(ode_resid),
        "m2_breath": m2_breath,
        "m2_breath_imag_abs": float(abs(lam_e0.imag)),
        "even_eig_resid": even_eig_resid,
        "m_breath": float(m_breath),
        "m_breath_times_H": float(m_breath * h_grad_e),
        "even_second_m2": float(evals_e[ord_e[1]].real),
        "odd_lowest_m2": float(lam_o0.real),
        "odd_lowest_imag_abs": float(abs(lam_o0.imag)),
    }


@functools.lru_cache(maxsize=64)
def _rs2_warped_kk_terms_cached(k_ads: float, r_tuple: tuple[float, ...]) -> tuple[tuple[float, float, float], ...]:
    """Pure vectorized RS2/Garriga-Tanaka Bessel integration-by-parts returning (g4, kk, gamma) tuples."""
    out: list[tuple[float, float, float]] = []
    for r in r_tuple:
        a_kr = k_ads * r
        x = _RS2_S_FLAT / a_kr
        gp = np.empty_like(x)
        m_lo = x < 1e-6
        m_hi = x > 40.0
        m_md = ~(m_lo | m_hi)
        xl = x[m_lo]
        gp[m_lo] = (-np.log(0.5 * xl) - 0.5772156649015329 - 1.0) / a_kr
        xh = x[m_hi]
        gp[m_hi] = (0.5 / (xh**2) - 0.75 / (xh**3) + 1.125 / (xh**4)) / a_kr
        xm = x[m_md]
        rat = sspec.k0e(xm) / sspec.k1e(xm)
        gp[m_md] = (rat * rat + rat / xm - 1.0) / a_kr
        i_kk_dimless = float(np.dot(gp, _RS2_W_FLAT))
        g4_term = k_ads / (2.0 * math.pi * r)
        kk_term = i_kk_dimless / (2.0 * math.pi**2 * r**2)
        g5_r = g4_term + kk_term
        phi_r = -(4.0 / 3.0) * g5_r + (1.0 / 3.0) * g4_term
        psi_r = -(2.0 / 3.0) * g5_r - (1.0 / 3.0) * g4_term
        out.append((float(g4_term), float(kk_term), float(psi_r / phi_r)))
    return tuple(out)


def _solve_rs2_thin_brane_crossover(
    k_ads: float, r_vals: list[float], warped: bool
) -> dict[str, Any]:
    """RS2 / Garriga-Tanaka thin-brane propagator benchmark evaluated at physical Arch2 k_AdS."""
    out_r: list[dict[str, float]] = []
    if not warped:
        for r in r_vals:
            phi_v = -(4.0 / 3.0) / (2.0 * math.pi**2 * r**2)
            psi_v = -(2.0 / 3.0) / (2.0 * math.pi**2 * r**2)
            out_r.append(
                {"r": float(r), "r_over_l_ads": float(r * k_ads), "gamma_ppn": float(psi_v / phi_v)}
            )
    else:
        res_t = _rs2_warped_kk_terms_cached(float(k_ads), tuple(float(r) for r in r_vals))
        for r, (g4_term, kk_term, gamma_v) in zip(r_vals, res_t):
            out_r.append(
                {
                    "r": float(r),
                    "r_over_l_ads": float(k_ads * r),
                    "g4_term": g4_term,
                    "kk_term": kk_term,
                    "gamma_ppn": gamma_v,
                }
            )
    return {
        "benchmark_model": "rs2_thin_brane_propagator" if warped else "flat_5d_propagator",
        "warped": bool(warped),
        "k_ads": float(k_ads),
        "radii": out_r,
    }


def run_p52b3_slab_bulk_showdown(upstream: dict[str, Any]) -> dict[str, Any]:
    sc_r = upstream["stage_c_slab_ref"]
    kap5_a = sc_r["kap5"]
    alpha_a = sc_r["alphaInd"]
    eps_a = sc_r["eps"]

    # 1. Exact Stage-C Arch2 physical thick-slab BVP (401, 501 grid ref, L=26 domain ref, +-1% eps family)
    s_401 = _solve_physical_arch2_slab(kap5_a, alpha_a, eps_a, n_half=401, l_dom=20.0)
    s_501 = _solve_physical_arch2_slab(kap5_a, alpha_a, eps_a, n_half=501, l_dom=20.0)
    s_l26 = _solve_physical_arch2_slab(kap5_a, alpha_a, eps_a, n_half=521, l_dom=26.0)
    s_ep = _solve_physical_arch2_slab(kap5_a, alpha_a, eps_a * 1.01, n_half=401, l_dom=20.0)
    s_em = _solve_physical_arch2_slab(kap5_a, alpha_a, eps_a * 0.99, n_half=401, l_dom=20.0)
    # Material background slope along the eps-family (Lambda_5 adjusts along the background family;
    # sourced gravitational susceptibility c_H = d(ln H)/d(Phi) remains open in M-G3).
    dlnI_dlnH = (math.log(s_ep["i_gam"]) - math.log(s_em["i_gam"])) / (
        math.log(s_ep["h_grad_e"]) - math.log(s_em["h_grad_e"])
    )

    # 2. RS2 / Garriga-Tanaka thin-brane propagator benchmark at physical Arch2 k_AdS vs flat 5D
    r_grid = [40.0, 150.0, 400.0, 4000.0, 40000.0, 400000.0]
    cr_warped = _solve_rs2_thin_brane_crossover(s_401["k_ads"], r_grid, warped=True)
    cr_flat = _solve_rs2_thin_brane_crossover(s_401["k_ads"], r_grid, warped=False)

    # 3. Matched-observable conditional WEP & optical atomic-clock comparisons:
    #    (a) Lange et al. (2021, PRL 126, 011102): k_alpha = (14 +- 11)e-9 => 2-sigma bound 3.6e-8.
    #    (b) MICROSCOPE (Touboul et al. 2022, PRL 129, 121102): eta_TiPt = [-1.5 +- 2.3_stat +- 1.5_syst]e-15
    #        => combined 1-sigma = 2.746e-15, 2-sigma upper scale = 7.0e-15.
    #    (c) Damour-Donoghue (2010, arXiv:1007.2792) reduced electrostatic Eq. (88):
    #        Q^alpha(Z, A) = 0.77e-3 * Z*(Z-1)/A^(4/3).
    #    (d) Candidate 2 unscreened benchmark assumes c_H = |d(ln H)/d(Phi)| = 1.0 (conditional);
    #        Candidate 4 evaluates exact differentiated POINT-SOURCE linear Yukawa force attenuation
    #        F_point(m r) = (1 + m r) exp(-m r) at r = 1000 H (thin shell at r = R+ is NOT exponentially
    #        screened; sourced c_H and extended-body screening remain open in M-G3).
    c_H_bench = 1.0
    p_mat = abs(dlnI_dlnH)
    abs_dln_alpha_cH1 = p_mat * c_H_bench
    clock_2sig_bound = 3.6e-8
    q_ti = 0.77e-3 * (22.0 * 21.0) / (48.0 ** (4.0 / 3.0))
    q_pt = 0.77e-3 * (78.0 * 77.0) / (195.0 ** (4.0 / 3.0))
    dq_ti_pt = abs(q_pt - q_ti)
    cand2_eta_cH1 = dq_ti_pt * abs_dln_alpha_cH1
    microscope_2sig_bound = 7.0e-15
    m_breath = s_401["m_breath"]
    mr_1000H = m_breath * 1000.0 * s_401["h_grad_e"]
    cand4_point_force_atten = (1.0 + mr_1000H) * math.exp(-mr_1000H)
    cand4_eta_point_cond_cH1 = cand2_eta_cH1 * cand4_point_force_atten

    p51_r = upstream["p51_ref"]
    p51_scale_split = p51_r["arch2_l_ads"] / p51_r["arch2_H"]

    return {
        "live_arch2_physical_slab": s_401,
        "breathing_convergence": {
            "m_breath_401": float(s_401["m_breath"]),
            "m_breath_501": float(s_501["m_breath"]),
            "ode_resid_501": float(s_501["ode_resid"]),
            "m_breath_grid_diff": float(abs(s_501["m_breath"] - s_401["m_breath"])),
            "m_breath_L26": float(s_l26["m_breath"]),
            "ode_resid_L26": float(s_l26["ode_resid"]),
            "m_breath_domain_diff": float(abs(s_l26["m_breath"] - s_401["m_breath"])),
        },
        "eps_family_material_slope": {
            "eps_plus_H": float(s_ep["h_grad_e"]),
            "eps_plus_i_gam": float(s_ep["i_gam"]),
            "eps_plus_ode_resid": float(s_ep["ode_resid"]),
            "eps_minus_H": float(s_em["h_grad_e"]),
            "eps_minus_i_gam": float(s_em["i_gam"]),
            "eps_minus_ode_resid": float(s_em["ode_resid"]),
            "dlnI_gam_dlnH": float(dlnI_dlnH),
        },
        "rs2_thin_brane_warped_benchmark": cr_warped,
        "flat_5d_benchmark": cr_flat,
        "wep_and_clock_comparison": {
            "c_H_benchmark": float(c_H_bench),
            "cand2_abs_dln_alpha_dPhi_cH1": float(abs_dln_alpha_cH1),
            "clock_k_alpha_2sigma_bound": float(clock_2sig_bound),
            "cand2_exceeds_clock_2sigma_by": float(abs_dln_alpha_cH1 / clock_2sig_bound),
            "max_unscreened_cH_clock_2sigma": float(clock_2sig_bound / p_mat),
            "Q_Ti_alpha_eq88": float(q_ti),
            "Q_Pt_alpha_eq88": float(q_pt),
            "delta_Q_Ti_Pt": float(dq_ti_pt),
            "cand2_eta_Ti_Pt_cH1": float(cand2_eta_cH1),
            "microscope_eta_2sigma_bound": float(microscope_2sig_bound),
            "cand2_exceeds_microscope_2sigma_by": float(cand2_eta_cH1 / microscope_2sig_bound),
            "max_unscreened_cH_microscope_2sigma": float(microscope_2sig_bound / (dq_ti_pt * p_mat)),
            "cand4_live_m_breath": float(m_breath),
            "cand4_point_yukawa_force_atten_1000H": float(cand4_point_force_atten),
            "cand4_eta_Ti_Pt_point_cond_cH1": float(cand4_eta_point_cond_cH1),
        },
        "p51_cross_check": {
            "p51_arch2_H": float(p51_r["arch2_H"]),
            "p51_arch2_l_ads": float(p51_r["arch2_l_ads"]),
            "p51_arch2_i_gam": float(p51_r["arch2_i_gam"]),
            "p51_arch2_i_tot": float(p51_r["arch2_i_tot"]),
            "p51_scale_split_l_ads_over_H": float(p51_scale_split),
            "live_scale_split_l_ads_over_H": float(s_401["l_ads_over_H"]),
            "scale_split_rel_diff": float(
                abs(s_401["l_ads_over_H"] - p51_scale_split) / p51_scale_split
            ),
            "i_gam_rel_diff": float(
                abs(s_401["i_gam"] - p51_r["arch2_i_gam"]) / p51_r["arch2_i_gam"]
            ),
            "i_tot_rel_diff": float(
                abs(s_401["i_tot"] - p51_r["arch2_i_tot"]) / p51_r["arch2_i_tot"]
            ),
            "p51_frozen_slab_eww_viol": float(p51_r["arch2_frozen_eww_viol"]),
            "p51_em_4d_at_r150": float(p51_r["arch2_em_coul_4d_norm"]),
            "rs2_grav_gamma_at_r150": float(cr_warped["radii"][1]["gamma_ppn"]),
            "rs2_grav_gamma_at_r400k": float(cr_warped["radii"][-1]["gamma_ppn"]),
        },
    }


# ==============================================================================
# P52B.4: PRESCRIBED FINITE-BUDGET CEILING COMPARISON & 4 EXPLICIT OPEN SEAMS
# ==============================================================================


def run_p52b4_finite_budget_ceilings() -> dict[str, Any]:
    """Prescribed ceiling comparison (SR 4D-box, pure-electric BI phase speed, isotropic Schwarzschild)."""
    xs = np.linspace(0.0, 0.98, 20)
    rows: list[dict[str, float]] = []
    max_cloc_err = 0.0
    for x in xs:
        xv = float(x)
        sr_tick = math.sqrt(1.0 - xv**2)
        # Perpendicular-propagation Born-Infeld phase speed in a pure static electric background |E|/b_BI = x
        # (a pure transverse magnetic background instead gives 1 / sqrt(1 + (B/b_BI)^2)).
        bi_speed = math.sqrt(1.0 - xv**2)
        J_rat = (1.0 - xv) / (1.0 + xv)
        a_rat = 1.0 / ((1.0 + xv) ** 2)
        c_coord = J_rat * a_rat
        c_loc = (c_coord / a_rat) / J_rat
        max_cloc_err = max(max_cloc_err, abs(c_loc - 1.0))
        rows.append(
            {
                "load_frac": xv,
                "sr_4d_box_clock": float(sr_tick),
                "bi_electric_perp_phase_speed": float(bi_speed),
                "grav_J_clock_rate": float(J_rat),
                "grav_a_step_reach": float(a_rat),
                "grav_c_coord": float(c_coord),
                "grav_c_loc": float(c_loc),
            }
        )
    u_w = 1e-4
    dc_du = (1.0 - ((1.0 - u_w) / ((1.0 + u_w) ** 3))) / u_w
    dJ_du = (1.0 - ((1.0 - u_w) / (1.0 + u_w))) / u_w
    return {
        "benchmark_scope": "prescribed_functional_comparison_not_jointly_derived",
        "samples": rows,
        "max_c_loc_err": float(max_cloc_err),
        "horizon_clock_at_0p98": float(rows[-1]["grav_J_clock_rate"]),
        "sr_clock_at_0p98": float(rows[-1]["sr_4d_box_clock"]),
        "bi_speed_at_0p98": float(rows[-1]["bi_electric_perp_phase_speed"]),
        "weak_field_c_to_clock_slope_ratio": float(dc_du / dJ_du),
        "open_microscopic_seams": list(EXPECTED_SEAMS),
    }


# ==============================================================================
# P52C: FAIL-CLOSED EVIDENCE VALIDATOR, SEPARATE ENVELOPE, & 9-ROW MATRIX
# ==============================================================================


def _is_real_num(x: Any) -> bool:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    try:
        v = float(x)
    except (OverflowError, ValueError):
        return False
    return math.isfinite(v)


def _chk_num(
    d: Any,
    key: str,
    errs: list[str],
    ctx: str,
    lo: float | None = None,
    hi: float | None = None,
) -> float | None:
    if not isinstance(d, dict) or key not in d:
        errs.append(f"{ctx}.{key}: missing")
        return None
    val = d[key]
    if not _is_real_num(val):
        errs.append(f"{ctx}.{key}: not finite real")
        return None
    fv = float(val)
    if lo is not None and fv < lo:
        errs.append(f"{ctx}.{key}: {fv} < {lo}")
        return None
    if hi is not None and fv > hi:
        errs.append(f"{ctx}.{key}: {fv} > {hi}")
        return None
    return fv


def _chk_int(
    d: Any, key: str, errs: list[str], ctx: str, lo: int | None = None, hi: int | None = None
) -> int | None:
    if not isinstance(d, dict) or key not in d:
        errs.append(f"{ctx}.{key}: missing")
        return None
    val = d[key]
    if isinstance(val, bool) or not isinstance(val, int):
        errs.append(f"{ctx}.{key}: not int")
        return None
    if (lo is not None and val < lo) or (hi is not None and val > hi):
        errs.append(f"{ctx}.{key}: out of bounds [{lo}, {hi}]")
        return None
    return val


def _chk_bool(d: Any, key: str, errs: list[str], ctx: str) -> bool | None:
    if not isinstance(d, dict) or key not in d:
        errs.append(f"{ctx}.{key}: missing")
        return None
    val = d[key]
    if not isinstance(val, bool):
        errs.append(f"{ctx}.{key}: not bool")
        return None
    return val


def _chk_keys_exact(d: Any, expected: set[str], errs: list[str], ctx: str) -> bool:
    if not isinstance(d, dict):
        errs.append(f"{ctx}: not dict")
        return False
    got = set(d.keys())
    if got != expected:
        miss = sorted(repr(k) for k in (expected - got))
        extra = sorted(repr(k) for k in (got - expected))
        errs.append(f"{ctx}: key mismatch missing={miss} extra={extra}")
        return False
    return True


def _chk_close(a: Any, b: Any, tol: float, errs: list[str], label: str) -> None:
    if a is None or b is None:
        return
    if not (_is_real_num(a) and _is_real_num(b)):
        errs.append(f"{label}: non-real operand")
        return
    fa, fb = float(a), float(b)
    if abs(fa - fb) > tol:
        errs.append(f"{label}: mismatch {fa} vs {fb} (tol={tol})")


def validate_evidence_integrity(modules: Any, upstream: Any) -> tuple[bool, list[str]]:
    """Fail-closed semantic & cross-record integrity check over upstream + P52A + P52B."""
    errs: list[str] = []
    if not _chk_keys_exact(
        upstream,
        {
            "stage_c_file_sha256",
            "stage_c_payload_sha256",
            "stage_c_slab_ref_sha256",
            "probe51_file_sha256",
            "probe51_payload_sha256",
            "p51_ref_sha256",
            "upstream_verified",
            "stage_c_slab_ref",
            "p51_ref",
        },
        errs,
        "upstream",
    ):
        return False, errs
    for hk, pin in PINNED_UPSTREAM.items():
        if upstream.get(hk) != pin:
            errs.append(f"upstream.{hk}: digest mismatch")
    if _chk_bool(upstream, "upstream_verified", errs, "upstream") is not True:
        errs.append("upstream.upstream_verified: must be True")

    # Cryptographically authenticate every extracted upstream scalar in-memory
    scr = upstream["stage_c_slab_ref"]
    if _chk_keys_exact(
        scr, {"kap5", "alphaInd", "eps", "arch2ActionNormFactorCPhi"}, errs, "upstream.stage_c_slab_ref"
    ):
        for k in ("kap5", "alphaInd", "eps", "arch2ActionNormFactorCPhi"):
            _chk_num(scr, k, errs, "upstream.stage_c_slab_ref", lo=0.0, hi=10.0)
        try:
            if _sha256_bytes(_canonical_json_bytes(scr)) != PINNED_UPSTREAM["stage_c_slab_ref_sha256"]:
                errs.append("upstream.stage_c_slab_ref: canonical digest mismatch")
        except (TypeError, ValueError, OverflowError):
            errs.append("upstream.stage_c_slab_ref: canonicalization error")

    p51r = upstream["p51_ref"]
    if _chk_keys_exact(
        p51r,
        {
            "arch2_H",
            "arch2_l_ads",
            "arch2_k_ads",
            "arch2_i_tot",
            "arch2_i_gam",
            "arch2_gam_30_50",
            "arch2_gam_300k_500k",
            "arch2_frozen_eww_viol",
            "arch2_em_r_probe",
            "arch2_em_coul_4d_norm",
            "arch2_em_dip_4d_norm",
            "stage_a_H",
            "stage_a_l_ads",
        },
        errs,
        "upstream.p51_ref",
    ):
        for k in p51r:
            _chk_num(p51r, k, errs, "upstream.p51_ref", lo=0.0, hi=1e7)
        try:
            if _sha256_bytes(_canonical_json_bytes(p51r)) != PINNED_UPSTREAM["p51_ref_sha256"]:
                errs.append("upstream.p51_ref: canonical digest mismatch")
        except (TypeError, ValueError, OverflowError):
            errs.append("upstream.p51_ref: canonicalization error")

    if not isinstance(modules, dict):
        errs.append("modules: not dict")
        return False, errs
    mkeys = set(modules.keys())
    if not {"P52A", "P52B"}.issubset(mkeys) or not mkeys.issubset({"P52A", "P52B", "P52C"}):
        errs.append("modules: invalid key set")
        return False, errs

    A = modules["P52A"]
    B = modules["P52B"]

    # --- P52A validation ---
    if not _chk_keys_exact(
        A,
        {
            "T1_4d_box_sr_curve",
            "T2_shrink_both_and_laue",
            "T3_free_vs_trapped_light",
            "T4_quadrupole_and_gm_peierls",
            "T5_5d_dilution_and_cand4_lift",
            "T6_radion_ode_ceilings_and_wep",
            "n_passed",
            "n_total",
            "all_passed",
            "p52a_runtime_s",
        },
        errs,
        "P52A",
    ):
        return False, errs
    t_expected_keys: dict[str, set[str]] = {
        "T1_4d_box_sr_curve": {
            "passed",
            "clock_residual",
            "freq_residual",
            "momentum_residual",
            "dispersion_inv_residual",
            "doppler_E_residual",
            "doppler_P_residual",
        },
        "T2_shrink_both_and_laue": {
            "passed",
            "c_coord_residual",
            "n_eff_residual",
            "c_loc_residual",
            "laue_rest_residual",
            "photon_bend_residual",
            "moving_box_residual",
            "gamma_wait_only",
            "gamma_3d_crowding",
            "gamma_4d_crowding",
        },
        "T3_free_vs_trapped_light": {
            "passed",
            "parallel_potential",
            "antiparallel_inst_vs_star_err",
            "starlight_ratio_err",
            "trapped_box_eq_dust_zero",
        },
        "T4_quadrupole_and_gm_peierls": {
            "passed",
            "det_plus_err",
            "det_cross_err",
            "scalar_crowding_plus_stiff",
            "scalar_crowding_cross_stiff",
            "directional_iso_err",
            "directional_avg_val",
            "gm_det_err",
            "gm_peierls_err",
        },
        "T5_5d_dilution_and_cand4_lift": {
            "passed",
            "gamma_d3",
            "gamma_d4_flat",
            "gamma_d4_with_cand4_gt",
            "d3_err",
            "d4_err",
            "gt_lift_err",
        },
        "T6_radion_ode_ceilings_and_wep": {
            "passed",
            "radion_master_ode_err",
            "schw_horizon_err",
            "schw_2x_bend_err",
            "schw_cloc_err",
            "wep_dalpha_err",
        },
    }
    n_ok = 0
    for tk, exp_k in t_expected_keys.items():
        if _chk_keys_exact(A[tk], exp_k, errs, f"P52A.{tk}"):
            p_t = _chk_bool(A[tk], "passed", errs, f"P52A.{tk}")
            if p_t is True:
                n_ok += 1
            elif p_t is False:
                errs.append(f"P52A.{tk}: failed")
    np_a = _chk_int(A, "n_passed", errs, "P52A", lo=0, hi=6)
    nt_a = _chk_int(A, "n_total", errs, "P52A", lo=6, hi=6)
    ap_a = _chk_bool(A, "all_passed", errs, "P52A")
    _chk_num(A, "p52a_runtime_s", errs, "P52A", lo=0.0, hi=1e6)
    if np_a != n_ok or nt_a != 6 or ap_a is not (n_ok == 6):
        errs.append("P52A: summary count mismatch")
    if isinstance(A["T1_4d_box_sr_curve"], dict):
        for f_nm in (
            "clock_residual",
            "freq_residual",
            "momentum_residual",
            "dispersion_inv_residual",
            "doppler_E_residual",
            "doppler_P_residual",
        ):
            if A["T1_4d_box_sr_curve"].get(f_nm) != "0":
                errs.append(f"P52A.T1.{f_nm}: nonzero")
    if isinstance(A["T2_shrink_both_and_laue"], dict):
        t2d = A["T2_shrink_both_and_laue"]
        for f_nm in (
            "c_coord_residual",
            "n_eff_residual",
            "c_loc_residual",
            "laue_rest_residual",
            "photon_bend_residual",
            "moving_box_residual",
        ):
            if t2d.get(f_nm) != "0":
                errs.append(f"P52A.T2.{f_nm}: nonzero")
        _chk_close(_chk_num(t2d, "gamma_wait_only", errs, "P52A.T2", lo=0.0, hi=1.0), 0.0, 1e-12, errs, "P52A.T2.gw")
        _chk_close(_chk_num(t2d, "gamma_3d_crowding", errs, "P52A.T2", lo=0.0, hi=1.0), 1.0 / 3.0, 1e-12, errs, "P52A.T2.g3")
        _chk_close(_chk_num(t2d, "gamma_4d_crowding", errs, "P52A.T2", lo=0.0, hi=1.0), 0.25, 1e-12, errs, "P52A.T2.g4")
    if isinstance(A["T3_free_vs_trapped_light"], dict):
        t3d = A["T3_free_vs_trapped_light"]
        for f_nm in ("parallel_potential", "antiparallel_inst_vs_star_err", "starlight_ratio_err"):
            if t3d.get(f_nm) != "0":
                errs.append(f"P52A.T3.{f_nm}: nonzero")
        if _chk_bool(t3d, "trapped_box_eq_dust_zero", errs, "P52A.T3") is not True:
            errs.append("P52A.T3.trapped_box_eq_dust_zero: not True")
    if isinstance(A["T4_quadrupole_and_gm_peierls"], dict):
        t4d = A["T4_quadrupole_and_gm_peierls"]
        for f_nm in (
            "det_plus_err",
            "det_cross_err",
            "scalar_crowding_plus_stiff",
            "scalar_crowding_cross_stiff",
            "directional_iso_err",
            "gm_det_err",
            "gm_peierls_err",
        ):
            if t4d.get(f_nm) != "0":
                errs.append(f"P52A.T4.{f_nm}: nonzero")
        _chk_close(_chk_num(t4d, "directional_avg_val", errs, "P52A.T4", lo=0.0, hi=1.0), 0.5, 1e-12, errs, "P52A.T4.avg")
    if isinstance(A["T5_5d_dilution_and_cand4_lift"], dict):
        t5d = A["T5_5d_dilution_and_cand4_lift"]
        for f_nm in ("d3_err", "d4_err", "gt_lift_err"):
            if t5d.get(f_nm) != "0":
                errs.append(f"P52A.T5.{f_nm}: nonzero")
        _chk_close(_chk_num(t5d, "gamma_d3", errs, "P52A.T5", lo=0.0, hi=2.0), 1.0, 1e-12, errs, "P52A.T5.gd3")
        _chk_close(_chk_num(t5d, "gamma_d4_flat", errs, "P52A.T5", lo=0.0, hi=2.0), 0.5, 1e-12, errs, "P52A.T5.gd4f")
        _chk_close(_chk_num(t5d, "gamma_d4_with_cand4_gt", errs, "P52A.T5", lo=0.0, hi=2.0), 1.0, 1e-12, errs, "P52A.T5.gd4g")
    if isinstance(A["T6_radion_ode_ceilings_and_wep"], dict):
        for f_nm in ("radion_master_ode_err", "schw_horizon_err", "schw_2x_bend_err", "schw_cloc_err", "wep_dalpha_err"):
            if A["T6_radion_ode_ceilings_and_wep"].get(f_nm) != "0":
                errs.append(f"P52A.T6.{f_nm}: nonzero")

    # --- P52B top-level validation ---
    if not _chk_keys_exact(
        B,
        {"wave_showdown", "finite_graphs", "slab_bulk_showdown", "finite_budget_ceilings", "p52b_runtime_s"},
        errs,
        "P52B",
    ):
        return False, errs
    _chk_num(B, "p52b_runtime_s", errs, "P52B", lo=0.0, hi=1e6)

    # --- P52B.1 wave_showdown ---
    ws = B["wave_showdown"]
    if not _chk_keys_exact(ws, {"sr_4d_box", "shrink_both_showdown", "parallel_vs_trapped_light"}, errs, "P52B.1"):
        return False, errs

    sr = ws["sr_4d_box"]
    if not _chk_keys_exact(
        sr,
        {
            "velocities",
            "max_clock_err",
            "max_energy_per_action_err",
            "max_momentum_per_action_err",
            "max_dispersion_inv_err",
            "max_energy_drift",
            "max_action_drift",
            "max_momentum_energy_norm_drift",
            "refinement_Nw48_k0p90",
        },
        errs,
        "P52B.1.sr",
    ):
        return False, errs
    vels = sr["velocities"]
    if not isinstance(vels, list) or len(vels) != 5:
        errs.append("P52B.1.sr.velocities: need 5 items")
    else:
        exp_k = [0.0, 0.25, 0.55, 0.90, 1.35]
        c_errs, e_errs, p_errs, i_errs, ed_l, ad_l, pd_l, v_list = [], [], [], [], [], [], [], []
        for idx, (row, ek) in enumerate(zip(vels, exp_k)):
            ctx = f"P52B.1.sr.vel[{idx}]"
            if not _chk_keys_exact(
                row,
                {
                    "k_rat",
                    "Nw",
                    "v_meas",
                    "clock_rat_meas",
                    "sr_clock_pred",
                    "clock_abs_err",
                    "energy_per_action_rat",
                    "sr_energy_pred",
                    "energy_per_action_abs_err",
                    "momentum_per_action_rat",
                    "sr_momentum_pred",
                    "momentum_per_action_abs_err",
                    "dispersion_inv_err",
                    "energy_rel_drift",
                    "action_rel_drift",
                    "momentum_energy_norm_drift",
                    "n_phase_samples",
                },
                errs,
                ctx,
            ):
                continue
            kr = _chk_num(row, "k_rat", errs, ctx, lo=0.0, hi=2.0)
            _chk_close(kr, ek, 1e-12, errs, f"{ctx}.k_rat_pin")
            _chk_int(row, "Nw", errs, ctx, lo=32, hi=32)
            vm = _chk_num(row, "v_meas", errs, ctx, lo=-0.02, hi=0.95)
            cm = _chk_num(row, "clock_rat_meas", errs, ctx, lo=0.1, hi=1.2)
            cp = _chk_num(row, "sr_clock_pred", errs, ctx, lo=0.1, hi=1.01)
            ce = _chk_num(row, "clock_abs_err", errs, ctx, lo=0.0, hi=1.0)
            em = _chk_num(row, "energy_per_action_rat", errs, ctx, lo=0.8, hi=5.0)
            ep = _chk_num(row, "sr_energy_pred", errs, ctx, lo=0.99, hi=5.0)
            ee = _chk_num(row, "energy_per_action_abs_err", errs, ctx, lo=0.0, hi=1.0)
            pm = _chk_num(row, "momentum_per_action_rat", errs, ctx, lo=-0.1, hi=5.0)
            pp = _chk_num(row, "sr_momentum_pred", errs, ctx, lo=-0.1, hi=5.0)
            pe = _chk_num(row, "momentum_per_action_abs_err", errs, ctx, lo=0.0, hi=1.0)
            ie = _chk_num(row, "dispersion_inv_err", errs, ctx, lo=0.0, hi=1.0)
            ed = _chk_num(row, "energy_rel_drift", errs, ctx, lo=0.0, hi=1e-2)
            ad = _chk_num(row, "action_rel_drift", errs, ctx, lo=0.0, hi=1e-2)
            pd = _chk_num(row, "momentum_energy_norm_drift", errs, ctx, lo=0.0, hi=1e-2)
            # Fixed Nw=32 preparation: T=18.0, dt=0.015 (1200 steps), stride=20 -> exactly 60 samples (H4)
            _chk_int(row, "n_phase_samples", errs, ctx, lo=60, hi=60)
            if idx == 0:
                # Rest preparation self-normalization identities (H4)
                _chk_close(vm, 0.0, 1e-6, errs, f"{ctx}.rest_v_zero")
                _chk_close(cm, 1.0, 1e-12, errs, f"{ctx}.rest_clock_unity")
                _chk_close(em, 1.0, 1e-12, errs, f"{ctx}.rest_energy_unity")
            if vm is not None and abs(vm) < 0.99:
                sc = math.sqrt(max(1.0 - vm**2, 0.0))
                sg = 1.0 / sc
                _chk_close(cp, sc, 1e-12, errs, f"{ctx}.sr_clock_pred_id")
                _chk_close(ep, sg, 1e-12, errs, f"{ctx}.sr_energy_pred_id")
                _chk_close(pp, sg * vm, 1e-12, errs, f"{ctx}.sr_mom_pred_id")
                v_list.append(vm)
            if cm is not None and cp is not None:
                _chk_close(ce, abs(cm - cp), 1e-12, errs, f"{ctx}.clock_abs_err_id")
            if em is not None and ep is not None:
                _chk_close(ee, abs(em - ep), 1e-12, errs, f"{ctx}.energy_abs_err_id")
            if pm is not None and pp is not None:
                _chk_close(pe, abs(pm - pp), 1e-12, errs, f"{ctx}.mom_abs_err_id")
            if em is not None and pm is not None:
                _chk_close(ie, abs(em**2 - pm**2 - 1.0), 1e-12, errs, f"{ctx}.disp_inv_id")
            if ce is not None:
                c_errs.append(ce)
            if ee is not None:
                e_errs.append(ee)
            if pe is not None:
                p_errs.append(pe)
            if ie is not None:
                i_errs.append(ie)
            if ed is not None:
                ed_l.append(ed)
            if ad is not None:
                ad_l.append(ad)
            if pd is not None:
                pd_l.append(pd)
        if len(v_list) == 5:
            if abs(v_list[0]) > 1e-6 or not all(v_list[i] < v_list[i + 1] for i in range(4)):
                errs.append("P52B.1.sr.velocities: v_meas must start at ~0 and strictly increase")
        for arr_l, key_m, hi_m in (
            (c_errs, "max_clock_err", 1.0),
            (e_errs, "max_energy_per_action_err", 1.0),
            (p_errs, "max_momentum_per_action_err", 1.0),
            (i_errs, "max_dispersion_inv_err", 1.0),
            (ed_l, "max_energy_drift", 1e-2),
            (ad_l, "max_action_drift", 1e-2),
            (pd_l, "max_momentum_energy_norm_drift", 1e-2),
        ):
            mv = _chk_num(sr, key_m, errs, "P52B.1.sr", lo=0.0, hi=hi_m)
            if len(arr_l) == 5:
                _chk_close(mv, max(arr_l), 1e-12, errs, f"P52B.1.sr.{key_m}_id")
        sref = sr["refinement_Nw48_k0p90"]
        if _chk_keys_exact(
            sref,
            {"clock_rat_Nw32", "clock_rat_Nw48", "clock_diff", "energy_per_action_Nw32", "energy_per_action_Nw48", "energy_diff"},
            errs,
            "P52B.1.sr.ref",
        ):
            c32 = _chk_num(sref, "clock_rat_Nw32", errs, "P52B.1.sr.ref", lo=0.1, hi=1.2)
            c48 = _chk_num(sref, "clock_rat_Nw48", errs, "P52B.1.sr.ref", lo=0.1, hi=1.2)
            cd = _chk_num(sref, "clock_diff", errs, "P52B.1.sr.ref", lo=0.0, hi=1e-2)
            e32 = _chk_num(sref, "energy_per_action_Nw32", errs, "P52B.1.sr.ref", lo=0.8, hi=5.0)
            e48 = _chk_num(sref, "energy_per_action_Nw48", errs, "P52B.1.sr.ref", lo=0.8, hi=5.0)
            ed2 = _chk_num(sref, "energy_diff", errs, "P52B.1.sr.ref", lo=0.0, hi=1e-2)
            if len(vels) == 5 and isinstance(vels[3], dict):
                _chk_close(c32, vels[3].get("clock_rat_meas"), 1e-12, errs, "P52B.1.sr.ref.c32_link")
                _chk_close(e32, vels[3].get("energy_per_action_rat"), 1e-12, errs, "P52B.1.sr.ref.e32_link")
            if c32 is not None and c48 is not None:
                _chk_close(cd, abs(c48 - c32), 1e-12, errs, "P52B.1.sr.ref.cdiff_id")
            if e32 is not None and e48 is not None:
                _chk_close(ed2, abs(e48 - e32), 1e-12, errs, "P52B.1.sr.ref.ediff_id")

    sb = ws["shrink_both_showdown"]
    if not _chk_keys_exact(
        sb,
        {"wkb_1x_analytic_ref", "flat_baseline_320", "flat_baseline_400", "laws", "shrink_both_refinement"},
        errs,
        "P52B.1.sb",
    ):
        return False, errs
    dx_wkb_exp, dy_wkb_exp = _wkb_1x_photon_reference()
    wkb_d = sb["wkb_1x_analytic_ref"]
    if _chk_keys_exact(wkb_d, {"dx_shapiro_1x", "dy_bend_1x"}, errs, "P52B.1.sb.wkb"):
        dx_w = _chk_num(wkb_d, "dx_shapiro_1x", errs, "P52B.1.sb.wkb", lo=-1.0, hi=-1e-4)
        dy_w = _chk_num(wkb_d, "dy_bend_1x", errs, "P52B.1.sb.wkb", lo=-1.0, hi=-1e-4)
        _chk_close(dx_w, dx_wkb_exp, 1e-12, errs, "P52B.1.sb.wkb.dx_exact")
        _chk_close(dy_w, dy_wkb_exp, 1e-12, errs, "P52B.1.sb.wkb.dy_exact")
    else:
        dx_w, dy_w = None, None

    fb320 = sb["flat_baseline_320"]
    fb400 = sb["flat_baseline_400"]
    xf320 = yf320 = xf400 = yf400 = None
    if _chk_keys_exact(fb320, {"x_end", "y_end", "energy_rel_drift"}, errs, "P52B.1.sb.flat320"):
        xf320 = _chk_num(fb320, "x_end", errs, "P52B.1.sb.flat320", lo=50.0, hi=62.0)
        yf320 = _chk_num(fb320, "y_end", errs, "P52B.1.sb.flat320", lo=39.0, hi=41.0)
        # Flat-space y reflection symmetry forces y_flat == y_i = 40.0 exactly (H4)
        _chk_close(yf320, 40.0, 1e-10, errs, "P52B.1.sb.flat320.y_sym")
        _chk_num(fb320, "energy_rel_drift", errs, "P52B.1.sb.flat320", lo=0.0, hi=1e-2)
    if _chk_keys_exact(fb400, {"x_end", "y_end", "energy_rel_drift"}, errs, "P52B.1.sb.flat400"):
        xf400 = _chk_num(fb400, "x_end", errs, "P52B.1.sb.flat400", lo=50.0, hi=62.0)
        yf400 = _chk_num(fb400, "y_end", errs, "P52B.1.sb.flat400", lo=39.0, hi=41.0)
        _chk_close(yf400, 40.0, 1e-10, errs, "P52B.1.sb.flat400.y_sym")
        _chk_num(fb400, "energy_rel_drift", errs, "P52B.1.sb.flat400", lo=0.0, hi=1e-2)

    expected_laws = {
        "ShrinkBoth_1to1": (1.0, 1.0),
        "Micro_1A_WaitOnly": (1.0, 0.0),
        "Micro_1B_DetourOnly": (0.0, 1.0),
        "Cand2_3DCrowding": (3.0, 1.0),
        "Cand135_Flat5D": (1.0, 0.5),
    }
    if _chk_keys_exact(sb["laws"], set(expected_laws.keys()), errs, "P52B.1.sb.laws"):
        for lnm, (eca, ecb) in expected_laws.items():
            lr = sb["laws"][lnm]
            ctx = f"P52B.1.sb.laws.{lnm}"
            if not _chk_keys_exact(
                lr,
                {
                    "c_alpha",
                    "c_beta",
                    "apple_fall_rat",
                    "fall_energy_drift",
                    "flash_transit_time",
                    "rel_clock_shift_meas",
                    "rel_clock_shift_pred",
                    "rel_clock_shift_err",
                    "photon_x_end",
                    "photon_y_end",
                    "photon_bend_vs_1x_wkb",
                    "photon_shapiro_vs_1x_wkb",
                    "photon_energy_drift",
                    "gamma_eff",
                },
                errs,
                ctx,
            ):
                continue
            _chk_close(_chk_num(lr, "c_alpha", errs, ctx, lo=0.0, hi=5.0), eca, 1e-12, errs, f"{ctx}.ca")
            _chk_close(_chk_num(lr, "c_beta", errs, ctx, lo=0.0, hi=5.0), ecb, 1e-12, errs, f"{ctx}.cb")
            af = _chk_num(lr, "apple_fall_rat", errs, ctx, lo=-0.5, hi=5.0)
            _chk_num(lr, "fall_energy_drift", errs, ctx, lo=0.0, hi=1e-2)
            ftt = _chk_num(lr, "flash_transit_time", errs, ctx, lo=12.0, hi=30.0)
            _chk_close(ftt, _flash_transit_exact(eca, ecb), 1e-11, errs, f"{ctx}.flash_exact")
            rcm = _chk_num(lr, "rel_clock_shift_meas", errs, ctx, lo=-0.1, hi=0.05)
            rcp = _chk_num(lr, "rel_clock_shift_pred", errs, ctx, lo=-0.1, hi=0.05)
            rce = _chk_num(lr, "rel_clock_shift_err", errs, ctx, lo=0.0, hi=1e-3)
            if rcm is not None and rcp is not None:
                _chk_close(rce, abs(rcm - rcp), 1e-12, errs, f"{ctx}.clock_err_id")
            u_b = 0.02 / math.sqrt(12.0**2 + 4.0)
            u_r = 0.02 / math.sqrt(24.0**2 + 4.0)
            _chk_close(rcp, math.exp(-eca * (u_b - u_r)) - 1.0, 1e-12, errs, f"{ctx}.clock_pred_pin")
            pxe = _chk_num(lr, "photon_x_end", errs, ctx, lo=48.0, hi=62.0)
            pye = _chk_num(lr, "photon_y_end", errs, ctx, lo=36.0, hi=42.0)
            pb = _chk_num(lr, "photon_bend_vs_1x_wkb", errs, ctx, lo=-0.5, hi=6.0)
            ps = _chk_num(lr, "photon_shapiro_vs_1x_wkb", errs, ctx, lo=-0.5, hi=6.0)
            if None not in (pye, yf320, dy_w):
                _chk_close(pb, (pye - yf320) / dy_w, 1e-10, errs, f"{ctx}.bend_raw_id")
            if None not in (pxe, xf320, dx_w):
                _chk_close(ps, (pxe - xf320) / dx_w, 1e-10, errs, f"{ctx}.shap_raw_id")
            _chk_num(lr, "photon_energy_drift", errs, ctx, lo=0.0, hi=1e-2)
            ge = lr["gamma_eff"]
            if af is not None and abs(af) > 0.05:
                if not _is_real_num(ge):
                    errs.append(f"{ctx}.gamma_eff: expected finite real")
                elif pb is not None:
                    _chk_close(float(ge), pb / af - 1.0, 1e-10, errs, f"{ctx}.gamma_eff_id")
            else:
                if ge is not None:
                    errs.append(f"{ctx}.gamma_eff: expected None when |apple_fall| <= 0.05")

    sbr = sb["shrink_both_refinement"]
    if _chk_keys_exact(
        sbr,
        {
            "apple_fall_1024",
            "apple_fall_2048",
            "apple_fall_diff",
            "photon_x_end_400",
            "photon_y_end_400",
            "photon_bend_320",
            "photon_bend_400",
            "photon_bend_diff",
            "photon_shapiro_320",
            "photon_shapiro_400",
            "photon_shapiro_diff",
            "gamma_eff_400",
            "gamma_eff_diff",
        },
        errs,
        "P52B.1.sb.ref",
    ):
        a1 = _chk_num(sbr, "apple_fall_1024", errs, "P52B.1.sb.ref", lo=0.5, hi=1.5)
        a2 = _chk_num(sbr, "apple_fall_2048", errs, "P52B.1.sb.ref", lo=0.5, hi=1.5)
        ad = _chk_num(sbr, "apple_fall_diff", errs, "P52B.1.sb.ref", lo=0.0, hi=0.05)
        px4 = _chk_num(sbr, "photon_x_end_400", errs, "P52B.1.sb.ref", lo=48.0, hi=62.0)
        py4 = _chk_num(sbr, "photon_y_end_400", errs, "P52B.1.sb.ref", lo=36.0, hi=42.0)
        p1 = _chk_num(sbr, "photon_bend_320", errs, "P52B.1.sb.ref", lo=1.5, hi=2.5)
        p2 = _chk_num(sbr, "photon_bend_400", errs, "P52B.1.sb.ref", lo=1.5, hi=2.5)
        pd = _chk_num(sbr, "photon_bend_diff", errs, "P52B.1.sb.ref", lo=0.0, hi=0.05)
        s1 = _chk_num(sbr, "photon_shapiro_320", errs, "P52B.1.sb.ref", lo=1.5, hi=2.5)
        s2 = _chk_num(sbr, "photon_shapiro_400", errs, "P52B.1.sb.ref", lo=1.5, hi=2.5)
        sd = _chk_num(sbr, "photon_shapiro_diff", errs, "P52B.1.sb.ref", lo=0.0, hi=0.05)
        g2 = _chk_num(sbr, "gamma_eff_400", errs, "P52B.1.sb.ref", lo=0.5, hi=1.5)
        gd = _chk_num(sbr, "gamma_eff_diff", errs, "P52B.1.sb.ref", lo=0.0, hi=0.05)
        if None not in (py4, yf400, dy_w):
            _chk_close(p2, (py4 - yf400) / dy_w, 1e-10, errs, "P52B.1.sb.ref.p2_raw")
        if None not in (px4, xf400, dx_w):
            _chk_close(s2, (px4 - xf400) / dx_w, 1e-10, errs, "P52B.1.sb.ref.s2_raw")
        if isinstance(sb.get("laws"), dict) and isinstance(sb["laws"].get("ShrinkBoth_1to1"), dict):
            lsb = sb["laws"]["ShrinkBoth_1to1"]
            _chk_close(a1, lsb.get("apple_fall_rat"), 1e-12, errs, "P52B.1.sb.ref.a1_link")
            _chk_close(p1, lsb.get("photon_bend_vs_1x_wkb"), 1e-12, errs, "P52B.1.sb.ref.p1_link")
            _chk_close(s1, lsb.get("photon_shapiro_vs_1x_wkb"), 1e-12, errs, "P52B.1.sb.ref.s1_link")
            g1 = lsb.get("gamma_eff")
            if _is_real_num(g1) and g2 is not None:
                _chk_close(gd, abs(g2 - float(g1)), 1e-10, errs, "P52B.1.sb.ref.gd_id")
        if a1 is not None and a2 is not None:
            _chk_close(ad, abs(a2 - a1), 1e-12, errs, "P52B.1.sb.ref.ad_id")
        if p1 is not None and p2 is not None:
            _chk_close(pd, abs(p2 - p1), 1e-12, errs, "P52B.1.sb.ref.pd_id")
        if s1 is not None and s2 is not None:
            _chk_close(sd, abs(s2 - s1), 1e-12, errs, "P52B.1.sb.ref.sd_id")
        if a2 is not None and p2 is not None:
            _chk_close(g2, p2 / a2 - 1.0, 1e-10, errs, "P52B.1.sb.ref.g2_id")

    pt = ws["parallel_vs_trapped_light"]
    if _chk_keys_exact(
        pt,
        {
            "benchmark_scope",
            "v_flat_group",
            "y_flat",
            "dy_starlight_2x",
            "dy_parallel",
            "parallel_vs_starlight",
            "dy_antiparallel_inst",
            "antiparallel_inst_vs_starlight",
        },
        errs,
        "P52B.1.par",
    ):
        if pt["benchmark_scope"] != "static_null_cone_refractive_speed":
            errs.append("P52B.1.par.benchmark_scope: mismatch")
        _chk_num(pt, "v_flat_group", errs, "P52B.1.par", lo=0.90, hi=1.05)
        _chk_num(pt, "y_flat", errs, "P52B.1.par", lo=38.0, hi=42.0)
        dys = _chk_num(pt, "dy_starlight_2x", errs, "P52B.1.par", lo=-2.0, hi=-1e-4)
        dyp = _chk_num(pt, "dy_parallel", errs, "P52B.1.par", lo=-1.0, hi=1.0)
        pvs = _chk_num(pt, "parallel_vs_starlight", errs, "P52B.1.par", lo=-1.0, hi=1.0)
        dya = _chk_num(pt, "dy_antiparallel_inst", errs, "P52B.1.par", lo=-5.0, hi=-1e-4)
        ais = _chk_num(pt, "antiparallel_inst_vs_starlight", errs, "P52B.1.par", lo=0.0, hi=10.0)
        if dys is not None and dyp is not None:
            _chk_close(pvs, dyp / dys, 1e-12, errs, "P52B.1.par.pvs_id")
        if dys is not None and dya is not None:
            _chk_close(ais, dya / dys, 1e-12, errs, "P52B.1.par.ais_id")

    # --- P52B.2 finite_graphs ---
    fg = B["finite_graphs"]
    if not _chk_keys_exact(
        fg,
        {
            "params",
            "spin3_intertwining",
            "rgg_N192_L7_8seeds",
            "rgg_N288_fixed_rho_4seeds",
            "momentum_scaling_N288_s0",
            "cand2_crowding_on_graph",
            "rigid_cubic_crystal_6x6x6",
        },
        errs,
        "P52B.2",
    ):
        return False, errs
    L2_exp = 7.0 * ((288.0 / 192.0) ** (1.0 / 3.0))
    rho_exp = 192.0 / (7.0**3)
    if _chk_keys_exact(fg["params"], {"L1", "L2_fixed_rho", "density", "ell", "m0", "r_W"}, errs, "P52B.2.params"):
        _chk_close(_chk_num(fg["params"], "L1", errs, "P52B.2.params", lo=7.0, hi=7.0), 7.0, 1e-12, errs, "P52B.2.params.L1")
        _chk_close(_chk_num(fg["params"], "L2_fixed_rho", errs, "P52B.2.params", lo=7.0, hi=9.0), L2_exp, 1e-11, errs, "P52B.2.params.L2")
        _chk_close(_chk_num(fg["params"], "density", errs, "P52B.2.params", lo=0.1, hi=2.0), rho_exp, 1e-11, errs, "P52B.2.params.rho")
        _chk_num(fg["params"], "ell", errs, "P52B.2.params", lo=0.7, hi=0.7)
        _chk_num(fg["params"], "m0", errs, "P52B.2.params", lo=0.7, hi=0.7)
        _chk_num(fg["params"], "r_W", errs, "P52B.2.params", lo=0.7, hi=0.7)

    si = fg["spin3_intertwining"]
    if _chk_keys_exact(si, {"rk4_exact_err", "magnus_xi_pos1_err", "magnus_xi_neg1_err", "no_transport_xi0_err"}, errs, "P52B.2.spin3"):
        _chk_num(si, "rk4_exact_err", errs, "P52B.2.spin3", lo=0.0, hi=1e-12)
        ep1 = _chk_num(si, "magnus_xi_pos1_err", errs, "P52B.2.spin3", lo=0.0, hi=1e-5)
        en1 = _chk_num(si, "magnus_xi_neg1_err", errs, "P52B.2.spin3", lo=1e-3, hi=1.0)
        e0 = _chk_num(si, "no_transport_xi0_err", errs, "P52B.2.spin3", lo=1e-3, hi=1.0)
        if ep1 is not None and en1 is not None and ep1 >= en1:
            errs.append("P52B.2.spin3: pos1 must be tighter than neg1")
        if ep1 is not None and e0 is not None and ep1 >= e0:
            errs.append("P52B.2.spin3: pos1 must be tighter than xi=0")

    for tag, n_exp, N_exp, L_exp in (
        ("rgg_N192_L7_8seeds", 8, 192, 7.0),
        ("rgg_N288_fixed_rho_4seeds", 4, 288, L2_exp),
    ):
        ag = fg[tag]
        ctx = f"P52B.2.{tag}"
        if not _chk_keys_exact(
            ag,
            {
                "N",
                "L",
                "density",
                "q1",
                "n_seeds",
                "pi0_plus_mean",
                "pi0_plus_se",
                "pi0_cross_mean",
                "pi0_cross_se",
                "M_plus_mean",
                "M_plus_se",
                "M_cross_mean",
                "M_cross_se",
                "plus_cross_iso_rel_diff",
                "M_gm_mean",
                "M_gm_se",
                "gm_pure_gauge_max_abs",
                "per_seed",
            },
            errs,
            ctx,
        ):
            continue
        _chk_int(ag, "N", errs, ctx, lo=N_exp, hi=N_exp)
        _chk_close(_chk_num(ag, "L", errs, ctx, lo=6.0, hi=10.0), L_exp, 1e-11, errs, f"{ctx}.L_pin")
        _chk_close(_chk_num(ag, "density", errs, ctx, lo=0.1, hi=2.0), rho_exp, 1e-11, errs, f"{ctx}.rho_pin")
        _chk_close(_chk_num(ag, "q1", errs, ctx, lo=0.1, hi=2.0), 2.0 * math.pi / L_exp, 1e-11, errs, f"{ctx}.q1_pin")
        _chk_int(ag, "n_seeds", errs, ctx, lo=n_exp, hi=n_exp)
        ps = ag["per_seed"]
        if not isinstance(ps, list) or len(ps) != n_exp:
            errs.append(f"{ctx}.per_seed: wrong length")
            continue
        p0_p, p0_c, mp_l, mc_l, mg_l, gl_l = [], [], [], [], [], []
        for idx, sr_i in enumerate(ps):
            sctx = f"{ctx}.per_seed[{idx}]"
            if not _chk_keys_exact(sr_i, {"seed", "pi0_plus", "pi0_cross", "M_plus", "M_cross", "M_gm", "pi_gm_long"}, errs, sctx):
                continue
            _chk_int(sr_i, "seed", errs, sctx, lo=idx, hi=idx)
            v1 = _chk_num(sr_i, "pi0_plus", errs, sctx, lo=-0.1, hi=0.1)
            v2 = _chk_num(sr_i, "pi0_cross", errs, sctx, lo=-0.1, hi=0.1)
            v3 = _chk_num(sr_i, "M_plus", errs, sctx, lo=-0.2, hi=0.2)
            v4 = _chk_num(sr_i, "M_cross", errs, sctx, lo=-0.2, hi=0.2)
            v5 = _chk_num(sr_i, "M_gm", errs, sctx, lo=-0.2, hi=0.2)
            v6 = _chk_num(sr_i, "pi_gm_long", errs, sctx, lo=-1e-6, hi=1e-6)
            if None not in (v1, v2, v3, v4, v5, v6):
                p0_p.append(v1)
                p0_c.append(v2)
                mp_l.append(v3)
                mc_l.append(v4)
                mg_l.append(v5)
                gl_l.append(abs(v6))
        if len(p0_p) == n_exp:
            for arr, mk, sk in (
                (p0_p, "pi0_plus_mean", "pi0_plus_se"),
                (p0_c, "pi0_cross_mean", "pi0_cross_se"),
                (mp_l, "M_plus_mean", "M_plus_se"),
                (mc_l, "M_cross_mean", "M_cross_se"),
                (mg_l, "M_gm_mean", "M_gm_se"),
            ):
                rm, rs = _mean_se(arr)
                _chk_close(_chk_num(ag, mk, errs, ctx, lo=-0.2, hi=0.2), rm, 1e-12, errs, f"{ctx}.{mk}_id")
                _chk_close(_chk_num(ag, sk, errs, ctx, lo=0.0, hi=0.2), rs, 1e-12, errs, f"{ctx}.{sk}_id")
            mp_r = float(np.mean(mp_l))
            mc_r = float(np.mean(mc_l))
            iso_r = abs(mp_r - mc_r) / max(0.5 * (abs(mp_r) + abs(mc_r)), 1e-12)
            _chk_close(_chk_num(ag, "plus_cross_iso_rel_diff", errs, ctx, lo=0.0, hi=2.0), iso_r, 1e-12, errs, f"{ctx}.iso_id")
            _chk_close(_chk_num(ag, "gm_pure_gauge_max_abs", errs, ctx, lo=0.0, hi=1e-6), max(gl_l), 1e-12, errs, f"{ctx}.gl_id")

    ms = fg["momentum_scaling_N288_s0"]
    if _chk_keys_exact(
        ms,
        {"N", "L", "seed", "q1", "q2", "M_plus_q1", "M_plus_q2", "ratio_plus_q2_over_q1", "M_cross_q1", "M_cross_q2", "ratio_cross_q2_over_q1"},
        errs,
        "P52B.2.mom",
    ):
        _chk_int(ms, "N", errs, "P52B.2.mom", lo=288, hi=288)
        _chk_close(_chk_num(ms, "L", errs, "P52B.2.mom", lo=7.0, hi=9.0), L2_exp, 1e-11, errs, "P52B.2.mom.L")
        _chk_int(ms, "seed", errs, "P52B.2.mom", lo=0, hi=0)
        q1m = _chk_num(ms, "q1", errs, "P52B.2.mom", lo=0.1, hi=2.0)
        q2m = _chk_num(ms, "q2", errs, "P52B.2.mom", lo=0.2, hi=4.0)
        _chk_close(q1m, 2.0 * math.pi / L2_exp, 1e-11, errs, "P52B.2.mom.q1")
        _chk_close(q2m, 4.0 * math.pi / L2_exp, 1e-11, errs, "P52B.2.mom.q2")
        mp1 = _chk_num(ms, "M_plus_q1", errs, "P52B.2.mom", lo=1e-4, hi=0.2)
        mp2 = _chk_num(ms, "M_plus_q2", errs, "P52B.2.mom", lo=1e-4, hi=0.2)
        rp = _chk_num(ms, "ratio_plus_q2_over_q1", errs, "P52B.2.mom", lo=1.5, hi=5.0)
        mc1 = _chk_num(ms, "M_cross_q1", errs, "P52B.2.mom", lo=1e-4, hi=0.2)
        mc2 = _chk_num(ms, "M_cross_q2", errs, "P52B.2.mom", lo=1e-4, hi=0.2)
        rc = _chk_num(ms, "ratio_cross_q2_over_q1", errs, "P52B.2.mom", lo=1.5, hi=5.0)
        if mp1 is not None and mp2 is not None:
            _chk_close(rp, 4.0 * mp2 / mp1, 1e-10, errs, "P52B.2.mom.rp_id")
        if mc1 is not None and mc2 is not None:
            _chk_close(rc, 4.0 * mc2 / mc1, 1e-10, errs, "P52B.2.mom.rc_id")
        r288_ps = fg["rgg_N288_fixed_rho_4seeds"].get("per_seed", []) if isinstance(fg.get("rgg_N288_fixed_rho_4seeds"), dict) else []
        if isinstance(r288_ps, list) and len(r288_ps) > 0 and isinstance(r288_ps[0], dict):
            _chk_close(mp1, r288_ps[0].get("M_plus"), 1e-12, errs, "P52B.2.mom.mp1_link")
            _chk_close(mc1, r288_ps[0].get("M_cross"), 1e-12, errs, "P52B.2.mom.mc1_link")

    c2g = fg["cand2_crowding_on_graph"]
    if _chk_keys_exact(c2g, {"max_det_plus_err", "max_det_cross_err", "pi_c2_plus", "pi_c2_cross", "pi_c2_static_compression_curv"}, errs, "P52B.2.cand2"):
        _chk_num(c2g, "max_det_plus_err", errs, "P52B.2.cand2", lo=0.0, hi=1e-12)
        _chk_num(c2g, "max_det_cross_err", errs, "P52B.2.cand2", lo=0.0, hi=1e-12)
        # Constant-volume determinant identity (max_det_err < 1e-12) mathematically enforces |pi_c2| < 1e-6 (H4)
        _chk_num(c2g, "pi_c2_plus", errs, "P52B.2.cand2", lo=-1e-6, hi=1e-6)
        _chk_num(c2g, "pi_c2_cross", errs, "P52B.2.cand2", lo=-1e-6, hi=1e-6)
        _chk_num(c2g, "pi_c2_static_compression_curv", errs, "P52B.2.cand2", lo=1e-4, hi=10.0)

    cr = fg["rigid_cubic_crystal_6x6x6"]
    if _chk_keys_exact(cr, {"N_crystal", "plus", "cross", "anisotropy_sign_opposite"}, errs, "P52B.2.crystal"):
        _chk_int(cr, "N_crystal", errs, "P52B.2.crystal", lo=216, hi=216)
        for pol in ("plus", "cross"):
            if _chk_keys_exact(cr[pol], {"pi0", "pi1"}, errs, f"P52B.2.crystal.{pol}"):
                _chk_num(cr[pol], "pi0", errs, f"P52B.2.crystal.{pol}", lo=-1.0, hi=1.0)
                _chk_num(cr[pol], "pi1", errs, f"P52B.2.crystal.{pol}", lo=-1.0, hi=1.0)
        opp = _chk_bool(cr, "anisotropy_sign_opposite", errs, "P52B.2.crystal")
        if isinstance(cr.get("plus"), dict) and isinstance(cr.get("cross"), dict):
            p0a, p0b = cr["plus"].get("pi0"), cr["cross"].get("pi0")
            if _is_real_num(p0a) and _is_real_num(p0b) and opp is not (float(p0a) * float(p0b) < 0.0):
                errs.append("P52B.2.crystal.anisotropy_sign_opposite: mismatch")

    # --- P52B.3 slab_bulk_showdown ---
    sb3 = B["slab_bulk_showdown"]
    if not _chk_keys_exact(
        sb3,
        {
            "live_arch2_physical_slab",
            "breathing_convergence",
            "eps_family_material_slope",
            "rs2_thin_brane_warped_benchmark",
            "flat_5d_benchmark",
            "wep_and_clock_comparison",
            "p51_cross_check",
        },
        errs,
        "P52B.3",
    ):
        return False, errs
    ls = sb3["live_arch2_physical_slab"]
    Ht = ka = mb = i_gam_l = i_tot_l = None
    if _chk_keys_exact(
        ls,
        {
            "n_half",
            "l_dom",
            "kap5",
            "h_grad_e",
            "k_ads",
            "l_ads",
            "l_ads_over_H",
            "i_gam",
            "i_tot",
            "ode_resid",
            "m2_breath",
            "m2_breath_imag_abs",
            "even_eig_resid",
            "m_breath",
            "m_breath_times_H",
            "even_second_m2",
            "odd_lowest_m2",
            "odd_lowest_imag_abs",
        },
        errs,
        "P52B.3.slab",
    ):
        _chk_int(ls, "n_half", errs, "P52B.3.slab", lo=401, hi=401)
        _chk_close(_chk_num(ls, "l_dom", errs, "P52B.3.slab", lo=10.0, hi=40.0), 20.0, 1e-12, errs, "P52B.3.slab.ldom")
        _chk_close(_chk_num(ls, "kap5", errs, "P52B.3.slab", lo=1e-5, hi=1.0), scr.get("kap5") if isinstance(scr, dict) else None, 1e-12, errs, "P52B.3.slab.kap5_pin")
        Ht = _chk_num(ls, "h_grad_e", errs, "P52B.3.slab", lo=7.0, hi=9.0)
        ka = _chk_num(ls, "k_ads", errs, "P52B.3.slab", lo=1e-5, hi=1e-2)
        la = _chk_num(ls, "l_ads", errs, "P52B.3.slab", lo=100.0, hi=1e5)
        loH = _chk_num(ls, "l_ads_over_H", errs, "P52B.3.slab", lo=10.0, hi=1e4)
        i_gam_l = _chk_num(ls, "i_gam", errs, "P52B.3.slab", lo=1.0, hi=20.0)
        i_tot_l = _chk_num(ls, "i_tot", errs, "P52B.3.slab", lo=100.0, hi=1e5)
        _chk_num(ls, "ode_resid", errs, "P52B.3.slab", lo=0.0, hi=1e-11)
        m2b = _chk_num(ls, "m2_breath", errs, "P52B.3.slab", lo=1e-6, hi=1.0)
        _chk_num(ls, "m2_breath_imag_abs", errs, "P52B.3.slab", lo=0.0, hi=1e-12)
        _chk_num(ls, "even_eig_resid", errs, "P52B.3.slab", lo=0.0, hi=1e-9)
        mb = _chk_num(ls, "m_breath", errs, "P52B.3.slab", lo=1e-3, hi=1.0)
        mbH = _chk_num(ls, "m_breath_times_H", errs, "P52B.3.slab", lo=1e-2, hi=10.0)
        _chk_num(ls, "even_second_m2", errs, "P52B.3.slab", lo=0.5, hi=5.0)
        _chk_num(ls, "odd_lowest_m2", errs, "P52B.3.slab", lo=0.5, hi=5.0)
        _chk_num(ls, "odd_lowest_imag_abs", errs, "P52B.3.slab", lo=0.0, hi=1e-12)
        if ka is not None:
            _chk_close(la, 1.0 / ka, 1e-8, errs, "P52B.3.slab.l_ads_id")
        if la is not None and Ht is not None:
            _chk_close(loH, la / Ht, 1e-9, errs, "P52B.3.slab.l_ads_over_H_id")
        if m2b is not None:
            _chk_close(mb, math.sqrt(m2b), 1e-12, errs, "P52B.3.slab.mb_id")
        if mb is not None and Ht is not None:
            _chk_close(mbH, mb * Ht, 1e-12, errs, "P52B.3.slab.mbH_id")

    bref = sb3["breathing_convergence"]
    if _chk_keys_exact(
        bref,
        {"m_breath_401", "m_breath_501", "ode_resid_501", "m_breath_grid_diff", "m_breath_L26", "ode_resid_L26", "m_breath_domain_diff"},
        errs,
        "P52B.3.bref",
    ):
        b4 = _chk_num(bref, "m_breath_401", errs, "P52B.3.bref", lo=1e-3, hi=1.0)
        b5 = _chk_num(bref, "m_breath_501", errs, "P52B.3.bref", lo=1e-3, hi=1.0)
        _chk_num(bref, "ode_resid_501", errs, "P52B.3.bref", lo=0.0, hi=1e-11)
        bd = _chk_num(bref, "m_breath_grid_diff", errs, "P52B.3.bref", lo=0.0, hi=1e-3)
        bl26 = _chk_num(bref, "m_breath_L26", errs, "P52B.3.bref", lo=1e-3, hi=1.0)
        _chk_num(bref, "ode_resid_L26", errs, "P52B.3.bref", lo=0.0, hi=1e-11)
        bld = _chk_num(bref, "m_breath_domain_diff", errs, "P52B.3.bref", lo=0.0, hi=1e-3)
        if mb is not None:
            _chk_close(b4, mb, 1e-12, errs, "P52B.3.bref.b4_link")
        if b4 is not None and b5 is not None:
            _chk_close(bd, abs(b5 - b4), 1e-12, errs, "P52B.3.bref.bd_id")
        if b4 is not None and bl26 is not None:
            _chk_close(bld, abs(bl26 - b4), 1e-12, errs, "P52B.3.bref.bld_id")

    esl = sb3["eps_family_material_slope"]
    dln = None
    if _chk_keys_exact(
        esl,
        {"eps_plus_H", "eps_plus_i_gam", "eps_plus_ode_resid", "eps_minus_H", "eps_minus_i_gam", "eps_minus_ode_resid", "dlnI_gam_dlnH"},
        errs,
        "P52B.3.eps_slope",
    ):
        hp = _chk_num(esl, "eps_plus_H", errs, "P52B.3.eps_slope", lo=7.0, hi=9.0)
        ip = _chk_num(esl, "eps_plus_i_gam", errs, "P52B.3.eps_slope", lo=1.0, hi=20.0)
        _chk_num(esl, "eps_plus_ode_resid", errs, "P52B.3.eps_slope", lo=0.0, hi=1e-11)
        hm = _chk_num(esl, "eps_minus_H", errs, "P52B.3.eps_slope", lo=7.0, hi=9.0)
        im = _chk_num(esl, "eps_minus_i_gam", errs, "P52B.3.eps_slope", lo=1.0, hi=20.0)
        _chk_num(esl, "eps_minus_ode_resid", errs, "P52B.3.eps_slope", lo=0.0, hi=1e-11)
        dln = _chk_num(esl, "dlnI_gam_dlnH", errs, "P52B.3.eps_slope", lo=0.1, hi=5.0)
        if None not in (hp, ip, hm, im) and abs(hp - hm) > 1e-6:
            dln_exp = (math.log(ip) - math.log(im)) / (math.log(hp) - math.log(hm))
            _chk_close(dln, dln_exp, 1e-11, errs, "P52B.3.eps_slope.dln_id")

    for cname, wflag, exp_bm in (
        ("rs2_thin_brane_warped_benchmark", True, "rs2_thin_brane_propagator"),
        ("flat_5d_benchmark", False, "flat_5d_propagator"),
    ):
        co = sb3[cname]
        ctx = f"P52B.3.{cname}"
        if _chk_keys_exact(co, {"benchmark_model", "warped", "k_ads", "radii"}, errs, ctx):
            if co["benchmark_model"] != exp_bm:
                errs.append(f"{ctx}.benchmark_model: mismatch")
            if _chk_bool(co, "warped", errs, ctx) is not wflag:
                errs.append(f"{ctx}.warped: flag mismatch")
            ck = _chk_num(co, "k_ads", errs, ctx, lo=1e-5, hi=1e-2)
            if ka is not None:
                _chk_close(ck, ka, 1e-12, errs, f"{ctx}.k_ads_link")
            rads = co["radii"]
            exp_rs = [40.0, 150.0, 400.0, 4000.0, 40000.0, 400000.0]
            if not isinstance(rads, list) or len(rads) != len(exp_rs):
                errs.append(f"{ctx}.radii: wrong length")
            else:
                # Reconstruct exact RS2 Bessel propagator values when warped=True & ck valid (H4)
                ref_rs2 = _solve_rs2_thin_brane_crossover(ck, exp_rs, warped=True)["radii"] if (wflag and ck is not None) else None
                gam_seq, kk_seq, kk_rat_seq = [], [], []
                for i_r, (rr, er) in enumerate(zip(rads, exp_rs)):
                    rctx = f"{ctx}.radii[{i_r}]"
                    req_k = {"r", "r_over_l_ads", "g4_term", "kk_term", "gamma_ppn"} if wflag else {"r", "r_over_l_ads", "gamma_ppn"}
                    if _chk_keys_exact(rr, req_k, errs, rctx):
                        rv = _chk_num(rr, "r", errs, rctx, lo=1.0, hi=1e7)
                        _chk_close(rv, er, 1e-12, errs, f"{rctx}.r_pin")
                        rl = _chk_num(rr, "r_over_l_ads", errs, rctx, lo=0.0, hi=1e4)
                        if rv is not None and ck is not None:
                            _chk_close(rl, rv * ck, 1e-11, errs, f"{rctx}.rl_id")
                        gm = _chk_num(rr, "gamma_ppn", errs, rctx, lo=0.0, hi=2.0)
                        if wflag:
                            g4t = _chk_num(rr, "g4_term", errs, rctx, lo=1e-15, hi=1.0)
                            kkt = _chk_num(rr, "kk_term", errs, rctx, lo=1e-18, hi=1.0)
                            if ck is not None and rv is not None:
                                _chk_close(g4t, ck / (2.0 * math.pi * rv), 1e-12, errs, f"{rctx}.g4_exact")
                            if ref_rs2 is not None:
                                _chk_close(kkt, ref_rs2[i_r]["kk_term"], 1e-12, errs, f"{rctx}.kk_exact")
                            if g4t is not None and kkt is not None:
                                g5t = g4t + kkt
                                ph_t = -(4.0 / 3.0) * g5t + (1.0 / 3.0) * g4t
                                ps_t = -(2.0 / 3.0) * g5t - (1.0 / 3.0) * g4t
                                if abs(ph_t) <= 1e-30:
                                    errs.append(f"{rctx}.ph_t: zero denominator")
                                else:
                                    _chk_close(gm, ps_t / ph_t, 1e-11, errs, f"{rctx}.gamma_id")
                                kk_seq.append(kkt)
                                if g4t > 0.0:
                                    kk_rat_seq.append(kkt / g4t)
                            if gm is not None:
                                gam_seq.append(gm)
                        else:
                            _chk_close(gm, 0.5, 1e-12, errs, f"{rctx}.flat_gamma_id")
                if wflag and len(gam_seq) == 6 and len(kk_seq) == 6 and len(kk_rat_seq) == 6:
                    if not all(gam_seq[i] < gam_seq[i + 1] for i in range(5)):
                        errs.append(f"{ctx}.gamma_ppn: must strictly increase across crossover")
                    if not all(kk_seq[i] > kk_seq[i + 1] for i in range(5)):
                        errs.append(f"{ctx}.kk_term: must strictly decrease with radius")
                    if not all(kk_rat_seq[i] > kk_rat_seq[i + 1] for i in range(5)):
                        errs.append(f"{ctx}.kk_over_g4: must strictly decrease with radius")

    wc = sb3["wep_and_clock_comparison"]
    if _chk_keys_exact(
        wc,
        {
            "c_H_benchmark",
            "cand2_abs_dln_alpha_dPhi_cH1",
            "clock_k_alpha_2sigma_bound",
            "cand2_exceeds_clock_2sigma_by",
            "max_unscreened_cH_clock_2sigma",
            "Q_Ti_alpha_eq88",
            "Q_Pt_alpha_eq88",
            "delta_Q_Ti_Pt",
            "cand2_eta_Ti_Pt_cH1",
            "microscope_eta_2sigma_bound",
            "cand2_exceeds_microscope_2sigma_by",
            "max_unscreened_cH_microscope_2sigma",
            "cand4_live_m_breath",
            "cand4_point_yukawa_force_atten_1000H",
            "cand4_eta_Ti_Pt_point_cond_cH1",
        },
        errs,
        "P52B.3.wep",
    ):
        chb = _chk_num(wc, "c_H_benchmark", errs, "P52B.3.wep", lo=0.5, hi=2.0)
        _chk_close(chb, 1.0, 1e-12, errs, "P52B.3.wep.ch_pin")
        da = _chk_num(wc, "cand2_abs_dln_alpha_dPhi_cH1", errs, "P52B.3.wep", lo=0.0, hi=10.0)
        cb_w = _chk_num(wc, "clock_k_alpha_2sigma_bound", errs, "P52B.3.wep", lo=1e-9, hi=1e-5)
        cx_w = _chk_num(wc, "cand2_exceeds_clock_2sigma_by", errs, "P52B.3.wep", lo=0.0, hi=1e12)
        mch_c = _chk_num(wc, "max_unscreened_cH_clock_2sigma", errs, "P52B.3.wep", lo=0.0, hi=1.0)
        qti = _chk_num(wc, "Q_Ti_alpha_eq88", errs, "P52B.3.wep", lo=0.0, hi=0.1)
        qpt = _chk_num(wc, "Q_Pt_alpha_eq88", errs, "P52B.3.wep", lo=0.0, hi=0.1)
        dq = _chk_num(wc, "delta_Q_Ti_Pt", errs, "P52B.3.wep", lo=0.0, hi=0.1)
        eta2 = _chk_num(wc, "cand2_eta_Ti_Pt_cH1", errs, "P52B.3.wep", lo=0.0, hi=1.0)
        mb_w = _chk_num(wc, "microscope_eta_2sigma_bound", errs, "P52B.3.wep", lo=1e-17, hi=1e-13)
        exm = _chk_num(wc, "cand2_exceeds_microscope_2sigma_by", errs, "P52B.3.wep", lo=0.0, hi=1e16)
        mch_m = _chk_num(wc, "max_unscreened_cH_microscope_2sigma", errs, "P52B.3.wep", lo=0.0, hi=1.0)
        mb_l = _chk_num(wc, "cand4_live_m_breath", errs, "P52B.3.wep", lo=1e-3, hi=1.0)
        yk4 = _chk_num(wc, "cand4_point_yukawa_force_atten_1000H", errs, "P52B.3.wep", lo=0.0, hi=1.0)
        eta4 = _chk_num(wc, "cand4_eta_Ti_Pt_point_cond_cH1", errs, "P52B.3.wep", lo=0.0, hi=1.0)
        if dln is not None and chb is not None:
            _chk_close(da, abs(dln) * chb, 1e-12, errs, "P52B.3.wep.da_id")
        _chk_close(cb_w, 3.6e-8, 1e-16, errs, "P52B.3.wep.cb_pin")
        _chk_close(mb_w, 7.0e-15, 1e-22, errs, "P52B.3.wep.mb_pin")
        if da is not None and cb_w is not None:
            _chk_close(cx_w, da / cb_w, 1e-5, errs, "P52B.3.wep.cx_id")
        if dln is not None and cb_w is not None:
            _chk_close(mch_c, cb_w / abs(dln), 1e-16, errs, "P52B.3.wep.mch_c_id")
        qti_exp = 0.77e-3 * (22.0 * 21.0) / (48.0 ** (4.0 / 3.0))
        qpt_exp = 0.77e-3 * (78.0 * 77.0) / (195.0 ** (4.0 / 3.0))
        _chk_close(qti, qti_exp, 1e-12, errs, "P52B.3.wep.qti_id")
        _chk_close(qpt, qpt_exp, 1e-12, errs, "P52B.3.wep.qpt_id")
        _chk_close(dq, abs(qpt_exp - qti_exp), 1e-12, errs, "P52B.3.wep.dq_id")
        if dq is not None and da is not None:
            _chk_close(eta2, dq * da, 1e-12, errs, "P52B.3.wep.eta2_id")
        if eta2 is not None and mb_w is not None:
            _chk_close(exm, eta2 / mb_w, 1e-2, errs, "P52B.3.wep.exm_id")
        if dq is not None and dln is not None and mb_w is not None:
            _chk_close(mch_m, mb_w / (dq * abs(dln)), 1e-20, errs, "P52B.3.wep.mch_m_id")
        # Use ONLY validated Ht and mb (never unvalidated raw dict values) to prevent exp OverflowError (M1)
        if mb is not None:
            _chk_close(mb_l, mb, 1e-12, errs, "P52B.3.wep.mb_link")
        if mb_l is not None and Ht is not None:
            mr_v = mb_l * 1000.0 * Ht
            yk_exp = (1.0 + mr_v) * math.exp(-mr_v)
            _chk_close(yk4, yk_exp, max(1e-120, 1e-10 * yk_exp), errs, "P52B.3.wep.yk4_id")
        if eta2 is not None and yk4 is not None:
            _chk_close(eta4, eta2 * yk4, max(1e-125, 1e-10 * eta2 * yk4), errs, "P52B.3.wep.eta4_id")

    pc = sb3["p51_cross_check"]
    if _chk_keys_exact(
        pc,
        {
            "p51_arch2_H",
            "p51_arch2_l_ads",
            "p51_arch2_i_gam",
            "p51_arch2_i_tot",
            "p51_scale_split_l_ads_over_H",
            "live_scale_split_l_ads_over_H",
            "scale_split_rel_diff",
            "i_gam_rel_diff",
            "i_tot_rel_diff",
            "p51_frozen_slab_eww_viol",
            "p51_em_4d_at_r150",
            "rs2_grav_gamma_at_r150",
            "rs2_grav_gamma_at_r400k",
        },
        errs,
        "P52B.3.p51cc",
    ):
        pH = _chk_num(pc, "p51_arch2_H", errs, "P52B.3.p51cc", lo=6.0, hi=10.0)
        pL = _chk_num(pc, "p51_arch2_l_ads", errs, "P52B.3.p51cc", lo=1000.0, hi=10000.0)
        pI = _chk_num(pc, "p51_arch2_i_gam", errs, "P52B.3.p51cc", lo=1.0, hi=20.0)
        pT = _chk_num(pc, "p51_arch2_i_tot", errs, "P52B.3.p51cc", lo=100.0, hi=1e5)
        pS = _chk_num(pc, "p51_scale_split_l_ads_over_H", errs, "P52B.3.p51cc", lo=100.0, hi=2000.0)
        lS = _chk_num(pc, "live_scale_split_l_ads_over_H", errs, "P52B.3.p51cc", lo=100.0, hi=2000.0)
        sD = _chk_num(pc, "scale_split_rel_diff", errs, "P52B.3.p51cc", lo=0.0, hi=0.5)
        iD = _chk_num(pc, "i_gam_rel_diff", errs, "P52B.3.p51cc", lo=0.0, hi=0.5)
        tD = _chk_num(pc, "i_tot_rel_diff", errs, "P52B.3.p51cc", lo=0.0, hi=0.5)
        _chk_num(pc, "p51_frozen_slab_eww_viol", errs, "P52B.3.p51cc", lo=0.0, hi=1e6)
        _chk_num(pc, "p51_em_4d_at_r150", errs, "P52B.3.p51cc", lo=0.5, hi=1.5)
        g150 = _chk_num(pc, "rs2_grav_gamma_at_r150", errs, "P52B.3.p51cc", lo=0.0, hi=2.0)
        g400k = _chk_num(pc, "rs2_grav_gamma_at_r400k", errs, "P52B.3.p51cc", lo=0.0, hi=2.0)
        if pH is not None and pL is not None:
            _chk_close(pS, pL / pH, 1e-9, errs, "P52B.3.p51cc.pS_id")
        if isinstance(ls, dict):
            _chk_close(lS, ls.get("l_ads_over_H"), 1e-10, errs, "P52B.3.p51cc.lS_link")
        if pI is not None and i_gam_l is not None:
            _chk_close(iD, abs(i_gam_l - pI) / pI, 1e-10, errs, "P52B.3.p51cc.iD_id")
        if pT is not None and i_tot_l is not None:
            _chk_close(tD, abs(i_tot_l - pT) / pT, 1e-10, errs, "P52B.3.p51cc.tD_id")
        if pS is not None and lS is not None:
            _chk_close(sD, abs(lS - pS) / pS, 1e-10, errs, "P52B.3.p51cc.sD_id")
        if isinstance(p51r, dict):
            _chk_close(pH, p51r.get("arch2_H"), 1e-12, errs, "P52B.3.p51cc.pH_up")
            _chk_close(pL, p51r.get("arch2_l_ads"), 1e-12, errs, "P52B.3.p51cc.pL_up")
            _chk_close(pI, p51r.get("arch2_i_gam"), 1e-12, errs, "P52B.3.p51cc.pI_up")
            _chk_close(pT, p51r.get("arch2_i_tot"), 1e-12, errs, "P52B.3.p51cc.pT_up")
            _chk_close(pc.get("p51_frozen_slab_eww_viol"), p51r.get("arch2_frozen_eww_viol"), 1e-10, errs, "P52B.3.p51cc.eww_up")
            _chk_close(pc.get("p51_em_4d_at_r150"), p51r.get("arch2_em_coul_4d_norm"), 1e-12, errs, "P52B.3.p51cc.em_up")
        w_blk = sb3["rs2_thin_brane_warped_benchmark"]
        w_rads = w_blk.get("radii", []) if isinstance(w_blk, dict) else []
        if isinstance(w_rads, list) and len(w_rads) == 6:
            if isinstance(w_rads[1], dict):
                _chk_close(g150, w_rads[1].get("gamma_ppn"), 1e-12, errs, "P52B.3.p51cc.g150_link")
            if isinstance(w_rads[-1], dict):
                _chk_close(g400k, w_rads[-1].get("gamma_ppn"), 1e-12, errs, "P52B.3.p51cc.g400k_link")

    # --- P52B.4 finite_budget_ceilings ---
    fb = B["finite_budget_ceilings"]
    if not _chk_keys_exact(
        fb,
        {
            "benchmark_scope",
            "samples",
            "max_c_loc_err",
            "horizon_clock_at_0p98",
            "sr_clock_at_0p98",
            "bi_speed_at_0p98",
            "weak_field_c_to_clock_slope_ratio",
            "open_microscopic_seams",
        },
        errs,
        "P52B.4",
    ):
        return False, errs
    if fb["benchmark_scope"] != "prescribed_functional_comparison_not_jointly_derived":
        errs.append("P52B.4.benchmark_scope: mismatch")
    samps = fb["samples"]
    if not isinstance(samps, list) or len(samps) != 20:
        errs.append("P52B.4.samples: need 20 items")
    else:
        cl_errs = []
        for idx, sm in enumerate(samps):
            sctx = f"P52B.4.samples[{idx}]"
            if not _chk_keys_exact(
                sm,
                {"load_frac", "sr_4d_box_clock", "bi_electric_perp_phase_speed", "grav_J_clock_rate", "grav_a_step_reach", "grav_c_coord", "grav_c_loc"},
                errs,
                sctx,
            ):
                continue
            lf = _chk_num(sm, "load_frac", errs, sctx, lo=0.0, hi=0.9800001)
            sr_c = _chk_num(sm, "sr_4d_box_clock", errs, sctx, lo=0.0, hi=1.01)
            bi_c = _chk_num(sm, "bi_electric_perp_phase_speed", errs, sctx, lo=0.0, hi=1.01)
            gj = _chk_num(sm, "grav_J_clock_rate", errs, sctx, lo=0.0, hi=1.01)
            ga = _chk_num(sm, "grav_a_step_reach", errs, sctx, lo=0.0, hi=1.01)
            gc = _chk_num(sm, "grav_c_coord", errs, sctx, lo=0.0, hi=1.01)
            gl = _chk_num(sm, "grav_c_loc", errs, sctx, lo=0.9, hi=1.1)
            if lf is not None:
                exp_x = 0.98 * idx / 19.0
                _chk_close(lf, exp_x, 1e-12, errs, f"{sctx}.lf_pin")
                _chk_close(sr_c, math.sqrt(1.0 - lf**2), 1e-12, errs, f"{sctx}.sr_id")
                _chk_close(bi_c, math.sqrt(1.0 - lf**2), 1e-12, errs, f"{sctx}.bi_id")
                _chk_close(gj, (1.0 - lf) / (1.0 + lf), 1e-12, errs, f"{sctx}.gj_id")
                _chk_close(ga, 1.0 / ((1.0 + lf) ** 2), 1e-12, errs, f"{sctx}.ga_id")
                if gj is not None and ga is not None:
                    _chk_close(gc, gj * ga, 1e-12, errs, f"{sctx}.gc_id")
            if gl is not None:
                cl_errs.append(abs(gl - 1.0))
        if len(cl_errs) == 20 and isinstance(samps[-1], dict):
            _chk_close(_chk_num(fb, "max_c_loc_err", errs, "P52B.4", lo=0.0, hi=1e-10), max(cl_errs), 1e-14, errs, "P52B.4.cloc_id")
            _chk_close(_chk_num(fb, "horizon_clock_at_0p98", errs, "P52B.4", lo=0.0, hi=1.0), samps[-1].get("grav_J_clock_rate"), 1e-12, errs, "P52B.4.hor_link")
            _chk_close(_chk_num(fb, "sr_clock_at_0p98", errs, "P52B.4", lo=0.0, hi=1.0), samps[-1].get("sr_4d_box_clock"), 1e-12, errs, "P52B.4.sr_link")
            _chk_close(_chk_num(fb, "bi_speed_at_0p98", errs, "P52B.4", lo=0.0, hi=1.0), samps[-1].get("bi_electric_perp_phase_speed"), 1e-12, errs, "P52B.4.bi_link")
    u_w = 1e-4
    exp_weak_rat = ((1.0 - (1.0 - u_w) / ((1.0 + u_w) ** 3)) / u_w) / ((1.0 - (1.0 - u_w) / (1.0 + u_w)) / u_w)
    _chk_close(_chk_num(fb, "weak_field_c_to_clock_slope_ratio", errs, "P52B.4", lo=1.9, hi=2.1), exp_weak_rat, 1e-12, errs, "P52B.4.weak_id")
    seams = fb["open_microscopic_seams"]
    # Exact canonical seam verification prevents falsifying open-seam descriptions (H4)
    if not isinstance(seams, list) or tuple(seams) != EXPECTED_SEAMS:
        errs.append("P52B.4.open_microscopic_seams: does not match canonical open seams")

    return len(errs) == 0, errs


def derive_p52c_matrix(modules: Any, upstream: Any) -> dict[str, Any]:
    ev_ok, ev_errs = validate_evidence_integrity(modules, upstream)
    if not ev_ok:
        rows = [
            {
                "name": nm,
                "verdict": "INVALID_EVIDENCE",
                "gates": {g: None for g in GATES_ORDER},
                "note": "Evidence integrity check failed",
            }
            for nm in ROW_ORDER
        ]
        return {
            "evidence_valid": False,
            "evidence_errors": ev_errs,
            "gate_epistemic_tiers": dict(GATE_TIERS),
            "rows": rows,
            "run_valid": False,
        }

    B = modules["P52B"]
    ws = B["wave_showdown"]
    sr = ws["sr_4d_box"]
    sb = ws["shrink_both_showdown"]
    pt = ws["parallel_vs_trapped_light"]
    fg = B["finite_graphs"]
    sb3 = B["slab_bulk_showdown"]
    fb = B["finite_budget_ceilings"]

    # G1: Live complex 4D-box Noether SR curve + prescribed-lapse relational clock
    g1_sr_ok = (
        sr["max_clock_err"] < 0.015
        and sr["max_energy_per_action_err"] < 0.015
        and sr["max_momentum_per_action_err"] < 0.015
        and sr["max_dispersion_inv_err"] < 0.015
        and sr["max_energy_drift"] < 1e-5
        and sr["max_action_drift"] < 1e-10
        and sr["max_momentum_energy_norm_drift"] < 1e-10
        and sr["refinement_Nw48_k0p90"]["clock_diff"] < 2e-3
        and sr["refinement_Nw48_k0p90"]["energy_diff"] < 2e-3
        and sb["laws"]["ShrinkBoth_1to1"]["rel_clock_shift_err"] < 2e-4
    )

    # G2: Conditional Shrink-Both 1:1 wave-packet benchmark + RS2 thin-brane crossover
    law_sb = sb["laws"]["ShrinkBoth_1to1"]
    sbr = sb["shrink_both_refinement"]
    g2_unified_ok = (
        abs(law_sb["apple_fall_rat"] - 1.0) < 0.03
        and abs(law_sb["photon_bend_vs_1x_wkb"] - 2.0) < 0.06
        and abs(law_sb["photon_shapiro_vs_1x_wkb"] - 2.0) < 0.12
        and abs(float(law_sb["gamma_eff"]) - 1.0) < 0.04
        and sbr["apple_fall_diff"] < 0.015
        and sbr["photon_bend_diff"] < 0.03
        and sbr["photon_shapiro_diff"] < 0.03
        and abs(sbr["gamma_eff_400"] - 1.0) < 0.04
        and abs(sb3["p51_cross_check"]["rs2_grav_gamma_at_r400k"] - 1.0) < 1e-3
    )

    # G3: Live fixed-density 3D graph +/x quadrupole, q1->2q1 scaling, bosonic Peierls, & static null-cone
    r192 = fg["rgg_N192_L7_8seeds"]
    r288 = fg["rgg_N288_fixed_rho_4seeds"]
    ms = fg["momentum_scaling_N288_s0"]
    g3_rgg_ok = (
        r192["M_plus_mean"] > 0.0
        and r192["M_plus_mean"] > 4.0 * r192["M_plus_se"]
        and r192["M_cross_mean"] > 0.0
        and r192["M_cross_mean"] > 4.0 * r192["M_cross_se"]
        and r192["plus_cross_iso_rel_diff"] < 0.35
        and r288["M_plus_mean"] > 0.0
        and r288["M_cross_mean"] > 0.0
        and ms["M_plus_q2"] > 0.0
        and ms["M_cross_q2"] > 0.0
        and ms["ratio_plus_q2_over_q1"] > 2.0
        and ms["ratio_cross_q2_over_q1"] > 2.0
        and r192["M_gm_mean"] > 0.0
        and r192["M_gm_mean"] > 5.0 * r192["M_gm_se"]
        and r192["gm_pure_gauge_max_abs"] < 1e-11
        and r288["M_gm_mean"] > 0.0
        and r288["gm_pure_gauge_max_abs"] < 1e-11
        and abs(pt["parallel_vs_starlight"]) < 1e-10
        and abs(pt["antiparallel_inst_vs_starlight"] - 4.0) < 0.25
    )

    # G4: Disordered-graph static-shear suppression relative to rigid 6^3 cubic crystal
    crys = fg["rigid_cubic_crystal_6x6x6"]
    crys_shear = abs(crys["plus"]["pi0"])
    g4_rgg_ok = (
        abs(r192["pi0_plus_mean"]) < 0.25 * crys_shear
        and abs(r192["pi0_cross_mean"]) < 0.25 * crys_shear
        and abs(r288["pi0_plus_mean"]) < 0.25 * crys_shear
        and abs(r288["pi0_cross_mean"]) < 0.25 * crys_shear
    )

    # G5: Exact Arch2 thick-slab scale split + live T6 (+2A) breathing gap + point-source Yukawa force attenuation
    p51cc = sb3["p51_cross_check"]
    wep = sb3["wep_and_clock_comparison"]
    bref = sb3["breathing_convergence"]
    ls = sb3["live_arch2_physical_slab"]
    g5_cand4_ok = (
        p51cc["live_scale_split_l_ads_over_H"] > 100.0
        and p51cc["scale_split_rel_diff"] < 1e-5
        and p51cc["i_gam_rel_diff"] < 1e-5
        and p51cc["i_tot_rel_diff"] < 1e-5
        and abs(p51cc["p51_em_4d_at_r150"] - 1.0) < 0.01
        and p51cc["rs2_grav_gamma_at_r150"] < 0.65
        and ls["even_eig_resid"] < 1e-9
        and ls["m2_breath_imag_abs"] < 1e-12
        and bref["m_breath_grid_diff"] < 1e-4
        and bref["m_breath_domain_diff"] < 1e-4
        and wep["cand4_live_m_breath"] > 0.01
        and wep["cand4_point_yukawa_force_atten_1000H"] < 1e-30
    )

    # G6: Prescribed finite-budget ceiling comparison
    g6_ceil_ok = (
        fb["max_c_loc_err"] < 1e-12
        and fb["horizon_clock_at_0p98"] < 0.02
        and fb["sr_clock_at_0p98"] < 0.25
        and fb["bi_speed_at_0p98"] < 0.25
        and abs(fb["weak_field_c_to_clock_slope_ratio"] - 2.0) < 1e-3
    )

    # Control gate evaluations (True = passes physical criterion; False = eliminated in sector)
    law_1a = sb["laws"]["Micro_1A_WaitOnly"]
    ctrl_1a_g2 = (
        abs(law_1a["apple_fall_rat"] - 1.0) < 0.05
        and law_1a["gamma_eff"] is not None
        and abs(float(law_1a["gamma_eff"]) - 1.0) < 0.05
    )

    law_1b = sb["laws"]["Micro_1B_DetourOnly"]
    # Resting apples must float (~0g) AND clock shift must vanish (~0); violating EITHER fails control (H4)
    ctrl_1b_g2 = abs(law_1b["apple_fall_rat"]) > 0.15 or abs(law_1b["rel_clock_shift_meas"]) > 1e-4

    law_c2 = sb["laws"]["Cand2_3DCrowding"]
    ctrl_c2_g2 = law_c2["gamma_eff"] is not None and abs(float(law_c2["gamma_eff"]) - 1.0) < 0.05
    c2g = fg["cand2_crowding_on_graph"]
    ctrl_c2_g3 = abs(c2g["pi_c2_plus"]) > 1e-5 or abs(c2g["pi_c2_cross"]) > 1e-5
    ctrl_c2_g5 = (
        wep["cand2_abs_dln_alpha_dPhi_cH1"] < wep["clock_k_alpha_2sigma_bound"]
        and wep["cand2_eta_Ti_Pt_cH1"] < wep["microscope_eta_2sigma_bound"]
    )

    law_f5 = sb["laws"]["Cand135_Flat5D"]
    flat_g_end = sb3["flat_5d_benchmark"]["radii"][-1]["gamma_ppn"]
    cand135_flat_g2 = (
        law_f5["gamma_eff"] is not None
        and abs(float(law_f5["gamma_eff"]) - 1.0) < 0.05
        and abs(flat_g_end - 1.0) < 0.05
    )

    ctrl_frozen_g2 = p51cc["p51_frozen_slab_eww_viol"] < 1.0

    # Rigid crystal fails isotropy specifically via large opposite-sign +/x static shear (H4)
    ctrl_crys_g4 = (not crys["anisotropy_sign_opposite"]) or (
        abs(crys["plus"]["pi0"]) < 5e-3 and abs(crys["cross"]["pi0"]) < 5e-3
    )

    ctrl_par_g3 = abs(pt["parallel_vs_starlight"] - 0.5) < 0.05

    def _row(name: str, gates: dict[str, bool | None], role: str, note: str) -> dict[str, Any]:
        evals = [v for v in gates.values() if v is not None]
        if role == "viable":
            verdict = "CONDITIONAL_SECTOR_PASS" if all(evals) else "FAIL_CANDIDATE"
        elif role == "needs_partner":
            verdict = (
                "NEEDS_PARTNER_4"
                if (gates["G1"] and gates["G3"] and gates["G4"] and gates["G6"] and gates["G2"] is False)
                else "UNEXPECTED_OUTCOME"
            )
        elif role == "partner_only":
            verdict = "PARTNER_ONLY_INCOMPLETE" if gates["G5"] else "FAIL_PARTNER"
        else:
            verdict = "ELIMINATED_IN_SECTOR" if (len(evals) > 0 and all(v is False for v in evals)) else "UNEXPECTED_SURVIVAL"
        return {"name": name, "verdict": verdict, "gates": gates, "note": note}

    rows = [
        _row(
            "Cand_135_Plus_4_Unified",
            {"G1": g1_sr_ok, "G2": g2_unified_ok, "G3": g3_rgg_ok, "G4": g4_rgg_ok, "G5": g5_cand4_ok, "G6": g6_ceil_ok},
            "viable",
            "Survives all 6 conditional sector benchmarks; open couplings logged in M-G1..M-G3 and E06-2",
        ),
        _row(
            "Cand_135_BulkEngine_Only",
            {"G1": g1_sr_ok, "G2": cand135_flat_g2, "G3": g3_rgg_ok, "G4": g4_rgg_ok, "G5": None, "G6": g6_ceil_ok},
            "needs_partner",
            "Flat 4D bulk engine alone dilutes to gamma=0.5 in tested preparation (5D closure needed)",
        ),
        _row(
            "Cand_4_SlabCushion_Only",
            {"G1": None, "G2": None, "G3": None, "G4": None, "G5": g5_cand4_ok, "G6": None},
            "partner_only",
            "5D slab-interface architecture only; does not supply the microscopic bulk wave/graph sector",
        ),
        _row(
            "Elim_G2_Micro1A_WaitOnly",
            {"G1": None, "G2": ctrl_1a_g2, "G3": None, "G4": None, "G5": None, "G6": None},
            "elim",
            "Hop-slowing only: apples fall 1g, light bends only 1x (gamma~0)",
        ),
        _row(
            "Elim_G2_Micro1B_DetourOnly",
            {"G1": None, "G2": ctrl_1b_g2, "G3": None, "G4": None, "G5": None, "G6": None},
            "elim",
            "Spatial detour only: zero clock redshift, resting apples float (0g)",
        ),
        _row(
            "Elim_G2_G3_G5_Cand2_Crowding",
            {"G1": None, "G2": ctrl_c2_g2, "G3": ctrl_c2_g3, "G4": None, "G5": ctrl_c2_g5, "G6": None},
            "elim",
            "Volumetric crowding: 3x density trap (gamma=1/3), 0 +/x stiffness, unscreened clock/Eotvos breach",
        ),
        _row(
            "Elim_G2_FrozenSlab_NoCand4",
            {"G1": None, "G2": ctrl_frozen_g2, "G3": None, "G4": None, "G5": None, "G6": None},
            "elim",
            "Freezing Cand 4 slab reordering violates E^w_w by >1900x (Probe 51)",
        ),
        _row(
            "Elim_G4_RigidCubicCrystal",
            {"G1": None, "G2": None, "G3": None, "G4": ctrl_crys_g4, "G5": None, "G6": None},
            "elim",
            "Fixed cubic crystal breaks rotational isotropy with opposite-sign +/x static shear",
        ),
        _row(
            "Elim_G3_ParallelLightNoStaticWell",
            {"G1": None, "G2": None, "G3": ctrl_par_g3, "G4": None, "G5": None, "G6": None},
            "elim",
            "Static null-cone benchmark: parallel light has 0 transverse force (boxed/trapped energy required)",
        ),
    ]

    expected_verdicts = {
        "Cand_135_Plus_4_Unified": "CONDITIONAL_SECTOR_PASS",
        "Cand_135_BulkEngine_Only": "NEEDS_PARTNER_4",
        "Cand_4_SlabCushion_Only": "PARTNER_ONLY_INCOMPLETE",
        "Elim_G2_Micro1A_WaitOnly": "ELIMINATED_IN_SECTOR",
        "Elim_G2_Micro1B_DetourOnly": "ELIMINATED_IN_SECTOR",
        "Elim_G2_G3_G5_Cand2_Crowding": "ELIMINATED_IN_SECTOR",
        "Elim_G2_FrozenSlab_NoCand4": "ELIMINATED_IN_SECTOR",
        "Elim_G4_RigidCubicCrystal": "ELIMINATED_IN_SECTOR",
        "Elim_G3_ParallelLightNoStaticWell": "ELIMINATED_IN_SECTOR",
    }
    run_valid = all(r["verdict"] == expected_verdicts[r["name"]] for r in rows)
    return {
        "evidence_valid": True,
        "evidence_errors": [],
        "gate_epistemic_tiers": dict(GATE_TIERS),
        "rows": rows,
        "run_valid": bool(run_valid),
    }


def validate_payload_envelope(
    payload: Any, check_live_script: bool = False
) -> tuple[bool, list[str]]:
    """Separate outer envelope, digest, provenance, and matrix consistency validator."""
    errs: list[str] = []
    req_top = {
        "schema_version",
        "run_valid",
        "script_sha256",
        "provenance",
        "upstream",
        "modules",
        "runtime_s",
        "n_workers_used",
        "payload_sha256",
    }
    if not _chk_keys_exact(payload, req_top, errs, "envelope"):
        return False, errs
    if payload["schema_version"] != SCHEMA_VERSION:
        errs.append("envelope.schema_version: mismatch")
    rv = _chk_bool(payload, "run_valid", errs, "envelope")
    ss = payload["script_sha256"]
    if not isinstance(ss, str) or HEX64_RE.match(ss) is None:
        errs.append("envelope.script_sha256: invalid 64-hex")
    elif check_live_script:
        live_sha = _sha256_file(pathlib.Path(__file__).resolve())
        if ss != live_sha:
            errs.append("envelope.script_sha256: does not match live script")
    _chk_num(payload, "runtime_s", errs, "envelope", lo=0.0, hi=1e6)
    _chk_int(payload, "n_workers_used", errs, "envelope", lo=1, hi=256)

    prov = payload["provenance"]
    if _chk_keys_exact(
        prov,
        {"python_version", "numpy_version", "scipy_version", "sympy_version", "python_warnoptions"},
        errs,
        "envelope.provenance",
    ):
        for k in ("python_version", "numpy_version", "scipy_version", "sympy_version"):
            if not isinstance(prov[k], str) or VERSION_RE.match(prov[k]) is None:
                errs.append(f"envelope.provenance.{k}: invalid version string")
        wo = prov["python_warnoptions"]
        valid_actions = {"error", "always", "default", "module", "once"}
        if not isinstance(wo, list) or len(wo) == 0 or not all(isinstance(x, str) for x in wo):
            errs.append("envelope.provenance.python_warnoptions: must be non-empty list of strings")
        else:
            has_error = False
            for x in wo:
                xs = x.strip()
                act = xs.split(":", 1)[0].lower() if xs else ""
                if act not in valid_actions:
                    errs.append(f"envelope.provenance.python_warnoptions: disallowed action {act!r}")
                if act == "error":
                    has_error = True
            if not has_error:
                errs.append("envelope.provenance.python_warnoptions: missing error directive")

    psha = payload["payload_sha256"]
    if not isinstance(psha, str) or HEX64_RE.match(psha) is None:
        errs.append("envelope.payload_sha256: invalid 64-hex")
    else:
        try:
            calc_sha = _compute_payload_sha256(payload)
            if calc_sha != psha:
                errs.append("envelope.payload_sha256: digest mismatch")
        except (TypeError, ValueError, OverflowError) as exc:
            errs.append(f"envelope.payload_sha256: canonicalization error {exc}")

    mods = payload["modules"]
    if not _chk_keys_exact(mods, {"P52A", "P52B", "P52C"}, errs, "envelope.modules"):
        return False, errs

    re_p52c = derive_p52c_matrix(mods, payload["upstream"])
    if not _strict_deep_equal(mods["P52C"], re_p52c):
        errs.append("envelope.P52C: stored matrix does not match re-derived P52C")
    if rv is not re_p52c["run_valid"]:
        errs.append("envelope.run_valid: disagrees with re-derived P52C")

    return len(errs) == 0, errs


def format_stdout(payload: dict[str, Any], check_live_script: bool = False) -> str:
    env_ok, env_errs = validate_payload_envelope(payload, check_live_script=check_live_script)
    ev_ok = (
        env_ok
        and isinstance(payload, dict)
        and isinstance(payload.get("modules"), dict)
        and isinstance(payload["modules"].get("P52C"), dict)
        and payload["modules"]["P52C"].get("evidence_valid") is True
    )
    if not ev_ok:
        ev_errs = (
            payload["modules"]["P52C"].get("evidence_errors", [])
            if (
                env_ok
                and isinstance(payload, dict)
                and isinstance(payload.get("modules"), dict)
                and isinstance(payload["modules"].get("P52C"), dict)
            )
            else []
        )
        all_errs = env_errs if not env_ok else ev_errs
        lines = [
            "==============================================================================",
            f"PROBE 52 ({SCHEMA_VERSION}) -- INVALID / MALFORMED PAYLOAD",
            "==============================================================================",
            f"Envelope Valid   : {env_ok}",
            f"Evidence Valid   : False ({len(all_errs)} error(s))",
        ]
        for e in all_errs[:12]:
            lines.append(f"  - {e}")
        lines.append("Overall RUN_VALID: False")
        return "\n".join(lines) + "\n"

    A = payload["modules"]["P52A"]
    B = payload["modules"]["P52B"]
    C = payload["modules"]["P52C"]
    ws = B["wave_showdown"]
    sr = ws["sr_4d_box"]
    sb = ws["shrink_both_showdown"]
    pt = ws["parallel_vs_trapped_light"]
    fg = B["finite_graphs"]
    sb3 = B["slab_bulk_showdown"]
    fb = B["finite_budget_ceilings"]
    r192 = fg["rgg_N192_L7_8seeds"]
    r288 = fg["rgg_N288_fixed_rho_4seeds"]
    ms = fg["momentum_scaling_N288_s0"]
    c2g = fg["cand2_crowding_on_graph"]
    cr = fg["rigid_cubic_crystal_6x6x6"]
    ls = sb3["live_arch2_physical_slab"]
    bref = sb3["breathing_convergence"]
    esl = sb3["eps_family_material_slope"]
    wep = sb3["wep_and_clock_comparison"]
    p51cc = sb3["p51_cross_check"]
    seam_tags = ", ".join(s.split(":", 1)[0] for s in fb["open_microscopic_seams"])

    lines = [
        "==============================================================================",
        f"PROBE 52 ({SCHEMA_VERSION}) -- MICROSCOPIC GRAVITY-MECHANISM SECTOR SHOWDOWN",
        "==============================================================================",
        f"Workers used   : {payload['n_workers_used']} CPU(s) | Total runtime: {payload['runtime_s']:.2f}s",
        f"Upstream Pin   : Stage-C v4d & Probe 51 files + extracts SHA-256 verified={payload['upstream']['upstream_verified']}",
        f"P52A SymPy     : {A['n_passed']}/{A['n_total']} symbolic derivations passed ({A['p52a_runtime_s']:.2f}s)",
        "",
        "--- P52B.1 LIVE COMPLEX 4D-BOX NOETHER SR PDE & PRESCRIBED-METRIC WAVE SHOWDOWN ---",
        (
            f"  4D-Box SR    : 5 velocities (v=0..{sr['velocities'][-1]['v_meas']:.3f}c): "
            f"clk_err={sr['max_clock_err']:.2e}, (E/Q)_err={sr['max_energy_per_action_err']:.2e}, "
            f"(P/Q)_err={sr['max_momentum_per_action_err']:.2e}, inv_err={sr['max_dispersion_inv_err']:.2e}, "
            f"Q_drift={sr['max_action_drift']:.1e}, Nw32->48 dE={sr['refinement_Nw48_k0p90']['energy_diff']:.2e}"
        ),
    ]
    for lnm in ("ShrinkBoth_1to1", "Micro_1A_WaitOnly", "Micro_1B_DetourOnly", "Cand2_3DCrowding", "Cand135_Flat5D"):
        lr = sb["laws"][lnm]
        g_str = "undef(0g)" if lr["gamma_eff"] is None else f"{lr['gamma_eff']:+.4f}"
        lines.append(
            f"  {lnm:20s}: apple={lr['apple_fall_rat']:+.4f}, bend={lr['photon_bend_vs_1x_wkb']:+.4f}, "
            f"shap={lr['photon_shapiro_vs_1x_wkb']:+.4f}, gam={g_str}, dClk={lr['rel_clock_shift_meas']:+.3e}"
        )
    sbr = sb["shrink_both_refinement"]
    lines.extend(
        [
            (
                f"  Refinement   : ShrinkBoth apple(1024->2048) d={sbr['apple_fall_diff']:.2e}, "
                f"bend(320->400) d={sbr['photon_bend_diff']:.2e}, shap(320->400) d={sbr['photon_shapiro_diff']:.2e}, "
                f"gam400={sbr['gamma_eff_400']:.4f}"
            ),
            (
                f"  Static Null  : v_flat={pt['v_flat_group']:.4f}c, parallel/star={pt['parallel_vs_starlight']:.2e} (0 exact), "
                f"antiparallel_inst/star={pt['antiparallel_inst_vs_starlight']:.3f} (pred 4.000 = 8x Newton inst)"
            ),
            "",
            "--- P52B.2 FINITE 3D n_s=2n_f GRAIN GRAPHS (FIXED DENSITY, NORMALIZED M=(2Pi1-Pi0)/q^2) ---",
            (
                f"  Spin(3) RK4  : rk4={fg['spin3_intertwining']['rk4_exact_err']:.2e}, "
                f"xi=+1={fg['spin3_intertwining']['magnus_xi_pos1_err']:.2e} vs "
                f"xi=-1={fg['spin3_intertwining']['magnus_xi_neg1_err']:.2e}, xi=0={fg['spin3_intertwining']['no_transport_xi0_err']:.2e}"
            ),
            (
                f"  RGG N=192(8s): rho={r192['density']:.4f}, Pi0(+/x)={r192['pi0_plus_mean']:+.2e}/{r192['pi0_cross_mean']:+.2e}, "
                f"M(+/x)={r192['M_plus_mean']:+.3e}+/-{r192['M_plus_se']:.1e} / "
                f"{r192['M_cross_mean']:+.3e}+/-{r192['M_cross_se']:.1e} (iso={r192['plus_cross_iso_rel_diff']:.2f})"
            ),
            (
                f"  RGG N=288(4s): rho={r288['density']:.4f}, Pi0(+/x)={r288['pi0_plus_mean']:+.2e}/{r288['pi0_cross_mean']:+.2e}, "
                f"M(+/x)={r288['M_plus_mean']:+.3e}/{r288['M_cross_mean']:+.3e}, "
                f"M_GM={r288['M_gm_mean']:+.3e} (pure_gauge={r288['gm_pure_gauge_max_abs']:.2e})"
            ),
            (
                f"  q1->2q1(288) : M+(q1/2q1)={ms['M_plus_q1']:+.3e}/{ms['M_plus_q2']:+.3e} "
                f"(resp_ratio={ms['ratio_plus_q2_over_q1']:.2f}, M_ratio={ms['M_plus_q2']/ms['M_plus_q1']:.2f}), "
                f"Mx(q1/2q1)={ms['M_cross_q1']:+.3e}/{ms['M_cross_q2']:+.3e} "
                f"(resp_ratio={ms['ratio_cross_q2_over_q1']:.2f}, M_ratio={ms['M_cross_q2']/ms['M_cross_q1']:.2f})"
            ),
            (
                f"  GM Boson(192): M_GM={r192['M_gm_mean']:+.3e}+/-{r192['M_gm_se']:.1e}, "
                f"pure_gauge_max={r192['gm_pure_gauge_max_abs']:.2e}"
            ),
            (
                f"  Cand2 Crowd  : Pi_C2(+/x)={c2g['pi_c2_plus']:.2e}/{c2g['pi_c2_cross']:.2e} (exact 0), "
                f"static_comp_curv={c2g['pi_c2_static_compression_curv']:+.3e}"
            ),
            (
                f"  Crystal 6^3  : Pi0(+/x)={cr['plus']['pi0']:+.3e}/{cr['cross']['pi0']:+.3e} "
                f"(opposite_sign={cr['anisotropy_sign_opposite']})"
            ),
            "",
            "--- P52B.3 EXACT ARCH2 PHYSICAL SLAB, T6 (+2A) BREATHING MASS, & CONDITIONAL WEP/CLOCK ---",
            (
                f"  Arch2 BVP    : kap5={ls['kap5']:.6f}, H={ls['h_grad_e']:.6f}, l_AdS/H={ls['l_ads_over_H']:.3f} "
                f"(P51 diff={p51cc['scale_split_rel_diff']:.2e}), I_gam/I_tot diff={p51cc['i_gam_rel_diff']:.2e}/{p51cc['i_tot_rel_diff']:.2e}, resid={ls['ode_resid']:.1e}"
            ),
            (
                f"  5D Breathing : m_breath={ls['m_breath']:.5f} (m*H={ls['m_breath_times_H']:.4f}, eig_resid={ls['even_eig_resid']:.1e}, "
                f"401->501 d={bref['m_breath_grid_diff']:.1e}, L20->26 d={bref['m_breath_domain_diff']:.1e}); "
                f"even2={ls['even_second_m2']:.3f}, odd1={ls['odd_lowest_m2']:.3f}"
            ),
            (
                f"  RS2 Bench    : Flat5D gam(400k)={sb3['flat_5d_benchmark']['radii'][-1]['gamma_ppn']:.6f} -> "
                f"RS2(Arch2 k_AdS) gam(150/400k)={p51cc['rs2_grav_gamma_at_r150']:.4f}/{p51cc['rs2_grav_gamma_at_r400k']:.6f} "
                f"(P51 EM_4D@150={p51cc['p51_em_4d_at_r150']:.4f}, Frozen Eww={p51cc['p51_frozen_slab_eww_viol']:.1f}x)"
            ),
            (
                f"  Clock & WEP  : eps-slope p={esl['dlnI_gam_dlnH']:.4f} -> at cH=1: |dln(a)/dPhi|={wep['cand2_abs_dln_alpha_dPhi_cH1']:.3f} "
                f"({wep['cand2_exceeds_clock_2sigma_by']:.2e}x Lange 2sig), eta_TiPt={wep['cand2_eta_Ti_Pt_cH1']:.2e} "
                f"({wep['cand2_exceeds_microscope_2sigma_by']:.2e}x MICRO 2sig); Cand4 pt F_atten(1000H)={wep['cand4_point_yukawa_force_atten_1000H']:.2e} "
                f"(eta_pt_cH1={wep['cand4_eta_Ti_Pt_point_cond_cH1']:.2e})"
            ),
            "",
            "--- P52B.4 PRESCRIBED FINITE-BUDGET CEILINGS & OPEN MICROSCOPIC SEAMS ---",
            (
                f"  3 Ceilings   : x=0.98: SR_clk={fb['sr_clock_at_0p98']:.4f}, BI_v={fb['bi_speed_at_0p98']:.4f}, "
                f"Grav_J={fb['horizon_clock_at_0p98']:.4f}; max|c_loc-1|={fb['max_c_loc_err']:.1e}, "
                f"weak_c/J={fb['weak_field_c_to_clock_slope_ratio']:.5f}"
            ),
            f"  Open Seams   : {len(fb['open_microscopic_seams'])} explicit seams logged ({seam_tags})",
            "",
            "--- P52C DERIVED 9-ROW HEAD-TO-HEAD SECTOR SHOWDOWN MATRIX ('-' = UNEVALUATED) ---",
        ]
    )
    for r in C["rows"]:
        g_str = " ".join(
            f"{g}={'-' if r['gates'][g] is None else ('1' if r['gates'][g] else '0')}"
            for g in GATES_ORDER
        )
        lines.append(f"  [{r['verdict']:23s}] {r['name']:34s} | {g_str}")
    lines.extend(
        [
            "",
            f"Evidence Valid   : {C['evidence_valid']}",
            f"Overall RUN_VALID: {payload['run_valid']}",
            f"Payload SHA-256  : {payload['payload_sha256']}",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> int:
    t_start = time.perf_counter()
    n_workers = max(1, min(8, os.cpu_count() or 1))
    upstream = _load_and_verify_upstream()
    p52a = run_p52a_sympy_proofs()

    t_b0 = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=n_workers) as pool:
        ws = run_p52b1_wave_showdown(pool)
        fg = run_p52b2_finite_graphs(pool)
    sb3 = run_p52b3_slab_bulk_showdown(upstream)
    fb4 = run_p52b4_finite_budget_ceilings()
    p52b = {
        "wave_showdown": ws,
        "finite_graphs": fg,
        "slab_bulk_showdown": sb3,
        "finite_budget_ceilings": fb4,
        "p52b_runtime_s": float(time.perf_counter() - t_b0),
    }

    modules: dict[str, Any] = {"P52A": p52a, "P52B": p52b}
    p52c = derive_p52c_matrix(modules, upstream)
    modules["P52C"] = p52c

    import scipy

    payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_valid": bool(p52c["run_valid"]),
        "script_sha256": _sha256_file(pathlib.Path(__file__).resolve()),
        "provenance": {
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "sympy_version": sp.__version__,
            "python_warnoptions": list(sys.warnoptions),
        },
        "upstream": upstream,
        "modules": modules,
        "runtime_s": float(time.perf_counter() - t_start),
        "n_workers_used": int(n_workers),
    }
    payload["payload_sha256"] = _compute_payload_sha256(payload)

    OUT_JSON_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON_PATH.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    out_txt = format_stdout(payload, check_live_script=True)
    OUT_STDOUT_PATH.write_text(out_txt, encoding="utf-8")
    sys.stdout.write(out_txt)
    return 0 if payload["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
