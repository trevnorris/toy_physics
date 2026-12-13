#!/usr/bin/env python3
"""
Probe 42 (Step 3 / Gap 3 — Effective 3+1D Reduction, v3): Live Self-Sourced 3+1D
Coupled Two-Body PDE from the Unified 5D-Covariant Warped CW Slab Action
====================================================================================

Tests the effective 3+1D weak-field coupled PDE reduction of the surviving Probe 41
unified 5D-covariant Jordan-frame action on two localized relativistic charged scalar
Q-ball test bodies carrying the 5D-derived dimensionless couplings (kappa_{1,L},
kappa_{1,R}, and scalar-to-KK1 mass ratio m_R / m_{gamma 1}):
  S = int d^5x sqrt(-g_5) [
        (M_5^3 / 2) F(sigma) R_5 - Lambda_5(Q)
        - (c_phi / 2) (d sigma)^2 - c_phi V_CW(sigma)
        - (1 / (4 g_5^2)) Z_4(sigma) F_{MN} F^{MN}
        + L_mat(g_5, A_M, sigma)
      ]

EXPLICIT SCOPE BOUNDARIES (honest engineering & physics ledger):
  - Directly inherited dimensionless 5D slab ratios from P42A into P42B:
      (1) Odd-parity KK1 chiral overlaps kappa_{1,L} = sqrt(I_gamma) c_{1,L} and
          kappa_{1,R} = sqrt(I_gamma) c_{1,R} (preserving their ~6e-6 parity mismatch),
      (2) Warped slab scalar-breathing to KK1-photon mass ratio r_m = m_{R,box} / m_{gamma 1}.
  - Rescaled lattice-regime simulation parameters in P42B (not a single physical-unit map
    from the GUT/Planck Arch2 slab): G_4 = 5e-6, tuned Millikan hover g_4^2, alpha_breath = 0.5,
    and m_{kk1} in {0.25 (close), 3.0 (macro)} chosen to resolve finite-size 3+1D wavepackets
    in the weak-field regime (G_4 M / R ~ 10^-4).
  - Matter preparation: P42B evolves two 3+1D complex scalar Q-balls (U(s) = s - s^2 + s^3/3)
    carrying assigned chiral KK1 weights (pure L-L, pure L-R, and a 50/50 vectorlike L+R mix
    control showing odd-parity cancellation). Full 4+1D w-resolved two-body Geo-3 Dirac
    scattering, two draining mouths, full retarded 1PN GR / Lorenz radiation, and 5D RS2
    short-distance bulk tensor-continuum corrections (k_AdS R << 1) remain outside this
    effective 3+1D reduction.
  - Gravity/EM field sector: instantaneous quasi-static weak-field potentials (Phi, Psi, h_{0x},
    phi_e, A_x, phi_{kk1}) recomputed at every RK4 stage from the evolving matter state, PLUS a
    LIVE DYNAMICAL 3+1D Klein-Gordon slab-breathing scalar field (chi_R, pi_chi) evolved via
    d_t^2 chi_R = nabla^2 chi_R - m_R^2 chi_R - 8 pi G_4 alpha (T^{00} - T^{ii}) in 4-stage RK4.

Architecture (100% self-contained, 8 genuine non-tautological SymPy derivations + live 5D
Arch2 warped slab + live 3+1D open-space Hockney-Eastwood coupled PDE, paired PASS/MUST-FAIL):

  P42A: First-Principles 5D -> 4D Reduction & Live Warped Slab Profile Extraction
        - 8 genuine non-tautological SymPy proofs (P42A_SYMPY_KEYS):
            1. 5D Jordan -> Einstein Weyl transformation g^{(E)} = F^{2/3} g^{(J)} deriving
               I_tot = int e^{2 A_E} dw_E (G_4 = 1/(8 pi M_5^3 I_tot)) and warped 3C Maxwell
               measure W(w_E) = Z_4 F^{-1/3} (g_4^2 = g_5^2 / I_gamma).
            2. Raw O(eps) metric & covariant-derivative expansion of L_mat yielding all 6
               matter couplings and all 4 metric weights (wt, ws, sd, g0x) used in _rhs_one.
            3. Direct Christoffel + Ricci scalar expansion of sqrt(-g) R for static scalar
               (Phi, Psi) AND gravitomagnetic h_{0x}(z), deriving all 3 GR Poisson equations:
               nabla^2 Psi = 4 pi G T^{00}, nabla^2 Phi = 4 pi G (T^{00}+T^{ii}),
               nabla^2 h_{0x} = +16 pi G T^{0x}.
            4. Direct derivation of boosted two-body interaction force F_z = -dV/dR chained
               directly from Proof 2's L1 and Proof 3's Poisson solutions with boosted currents
               (T^{00}=gamma M, T^{0x}=gamma M v, T^{ii}=gamma M v^2, J^0=q, J^x=q v), proving
               +4 gamma^2 GM vs -1 Mag and instantaneous cancellation of even v^2 terms in (pp-ap)/2.
            5. Exact 3D Q-ball Laue virial identity (int T^{ii} = 0) & signed Derrick
               compressed-defect ratio T^{ii}/E = -(lam^2 - 1) f_grad / ((1-f_grad)+lam^2 f_grad).
            6. Euler-Lagrange variation of breathing-scalar Lagrangian, spherical radial ODE
               verification of chi_R(r) = -2 G alpha M exp(-m_R r)/r & central flux, Yukawa
               force law, AND exterior-shell spherical Yukawa form-factor integral sinh(m r')/(m r').
            7. Parity theorem for arbitrary odd KK1 eigenfunction psi_1(-w)=-psi_1(w) and
               arbitrary mirrored chiral density rho_R(w)=rho_L(-w) via symbolic Integral.transform
               proving c_{1,R} = -c_{1,L}, plus 5D mode-sum LL/LR split.
            8. Raw linearized tetrad torsion T_{c_3} variation deriving TEGR (c_3=-1 -> 1.0 G_4)
               and Type-2 (c_3=+1 -> 3/2 G_4 at int T^{ii}=0), AND unique 4D spherical Laplace
               solution (1/r^3) d_r(r^3 (C r^{-p})') = 0 for p > 0 -> p = 2, F_4D(R) ~ 1/R^3.
        - Solves Probe 41's surviving sub-M_5 Arch2_U1Y_v12_f1e6 4th-order covariant CW slab
          using Probe 41's exact 6-point O(dw^4) endpoint stencil & cubic-cell quadrature,
          warped 3C photon KK1 (I_gamma_box, I_gamma_tail, I_gamma_tot, m_gamma1), warped
          Mukhanov-Sasaki breathing scalar box eigenvalue (m_R_box, ratio m_R_box / m_gamma1),
          open-BC staggered Geo-3 Dirac overlaps (q_L, q_R, c1_L, c1_R, kappa1_L, kappa1_R),
          and canonical 3D relativistic Q-ball profiles + exterior-shell Yukawa form factors.

  P42B: Live Self-Sourced 3+1D Coupled Two-Body PDE (48x48x96, h=0.50, Open-Space FFT)
        - Full 4-stage coupled RK4 with zero prescribed external potentials and zero geodesic
          or Lorentz-force axioms:
            1. Single-defect self-force controls (only1, only2) & both single-body (psi1, pi1)
               and 6-field coupled two-body (psi1, pi1, psi2, pi2, chi_R, pi_chi) reversibility.
            2. Pure 0PN mutual free fall (R0=14 T=1.60 centroid + T=0.80 R=14/18 1/R^2 scaling,
               dt=0.05 vs 0.025 refinement, and SAME-BOX 24x24x48 spatial refinement h=0.60 vs 0.50).
            3. Pure self-sourced 3C Coulomb (like & opposite) & Exact Millikan Hover (T=1.60
               centroid + same-horizon T=0.80 baseline).
            4. Live Self-Sourced Quasi-Static Gravitomagnetism vs. 3C Magnetism at Hover:
               - TWO speeds (v=0.10 & v=0.20) testing quadratic v^2 and gamma^2 scaling,
               - Moving null-vector controls at BOTH speeds (null_pp, null_ap with gm=0, mag=0),
               - Full action-reaction & per-trajectory reciprocity on BOTH defect 1 and defect 2.
            5. Live 5D Bilayer Chiral Splitting (L-L, L-R, AND 50/50 vectorlike L+R control)
               + LIVE DYNAMICAL Klein-Gordon Slab-Breathing Field (chi_R, pi_chi) using
               P42A's exact kappa1_L, kappa1_R, and mass ratio m_R_box / m_gamma1 at both
               macroscopic screening (preserving absolute Millikan hover on both bodies) and close
               approach (matching exterior-shell Yukawa form-factor predictions at same horizon T=0.80).
            6. Five paired MUST-FAIL controls through the exact same 3+1D solver:
               (a) Type-2 c_3=+1 elasticity (~1.50x Newtonian),
               (b) Unrelaxed initial stress response (compressed scale=1.25 vs eq scale=1.0,
                   pre-bounce T=0.10 in ruler-only Psi),
               (c) Wrong-sign spin-1 vector gravitomagnetic control (gm_mult = -0.25),
               (d) Flat 4D kernel unconfined-photon control (R_ref=14 fixed, ~1/R^3 scaling),
               (e) Massless dynamical Klein-Gordon breathing scalar fifth force (m_R=0 breaking hover).

  P42C: Pure Role-Validated 7 x 5 Effective-Reduction Matrix, Unified Hardened Validator,
        Atomic Fail-Safe Persistence, & Byte-Exact Formatter
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import os
import pathlib
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.special as sps
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe42_3d_stage3_gap3_coupled_5d_bilayer_two_defect_pde_results.json"
STDOUT_OUT = RESULTS_DIR / "probe42_3d_stage3_gap3_coupled_5d_bilayer_two_defect_pde_stdout.txt"

SCHEMA_VERSION = "probe42_v3"
HEX_CHARS = frozenset("0123456789abcdef")
SAFE_FLOAT_ABS_MAX = 1.0e120
P42_SCOPE_NOTE = (
    "Effective 3+1D weak-field scalar-body PDE using inherited dimensionless 5D slab ratios "
    "(kappa1_L, kappa1_R, m_R/m_gamma1) in rescaled lattice units; full 4+1D w-resolved Geo-3 "
    "Dirac defects, draining mouths, retarded 1PN GR, and k_AdS R<<1 RS2 tensor continuum are outside scope."
)

# Probe 41 unified 5D CW slab constants (Arch2_U1Y_v12_f1e6 sub-M_5 corridor)
CW_CF = 1.0
CW_CB = 0.2
CW_Y = 3.0
CW_XB = 0.4
CW_L_BASE = 20.0
CW_DIRAC_MB = 2.0
ARCH2_N_GAP_REF = 12
ARCH2_F_LOC = 1.0e-6
ARCH2_N_Y = 385
SM_N_GAUGE = 12.0
SM_N_DIRAC_EQUIV = 22.5
SM_N_HIGGS_REAL = 4.0

# Shared 3+1D coupled PDE lattice-regime simulation constants
P42_W1 = 0.85
P42_W2 = 0.78
P42_G4 = 5.0e-6
P42_R0 = 14.0
P42_R0_ALT = 18.0
P42_NX = 48
P42_NY = 48
P42_NZ = 96
P42_H = 0.50
P42_COARSE_NX = 40
P42_COARSE_NY = 40
P42_COARSE_NZ = 80
P42_COARSE_H = 0.60  # Exact same 24 x 24 x 48 physical box as 48x48x96 @ h=0.50!
P42_DT = 0.05
P42_NSTEPS = 16
P42_NSTEPS_CENTROID = 32
P42_NSTEPS_VIRIAL = 2
P42_V_BOOST = 0.20
P42_V_BOOST_LOW = 0.10
P42_MKK_MACRO = 3.0
P42_MKK_CLOSE = 0.25
P42_ALPHA_BREATH = 0.50
P42_COMPRESS_SCALE = 1.25
P42_WRONG_GM_MULT = -0.25

P42A_SYMPY_KEYS: Tuple[str, ...] = (
    "proof1_5d_weyl_gravity_and_3c_maxwell_reduction",
    "proof2_coupled_matter_L1_and_metric_weights",
    "proof3_linearized_eh_scalar_and_gravitomagnetic_poissons",
    "proof4_boosted_force_4_to_neg1_and_pp_ap_cancellation",
    "proof5_qball_laue_virial_and_signed_derrick_scaling",
    "proof6_breathing_el_radial_yukawa_and_shell_form_factor",
    "proof7_5d_bilayer_odd_kk1_parity_theorem_and_splitting",
    "proof8_type2_c3_poisson_and_4d_laplace_r_cubed",
)

P42C_GATE_KEYS: Tuple[str, ...] = (
    "G1_SymPy_5D_Slab_Reduction",
    "G2_Live_0PN_Gravity_Laue_Conv",
    "G3_Live_3C_Coulomb_Millikan",
    "G4_Live_GM_vs_Mag_Spin2_4to1",
    "G5_Live_5D_Bilayer_DynBreath",
)

P42C_MECHANISM_ORDER: Tuple[str, ...] = (
    "Effective_3p1D_5D_Bilayer_LL",
    "Effective_3p1D_5D_Bilayer_LR",
    "Kill_Type2_Elasticity_c3_Plus1",
    "Kill_Unrelaxed_Initial_Stress_Response",
    "Kill_WrongSpin_Gravitomag_Control",
    "Kill_Flat4D_Kernel_Unconfined_Control",
    "Kill_Massless_Breathing_FifthForce",
)

P42C_EXPECTED_ROLES: Dict[str, str] = {
    "Effective_3p1D_5D_Bilayer_LL": "VIABLE_EFFECTIVE_3P1D_REDUCTION",
    "Effective_3p1D_5D_Bilayer_LR": "VIABLE_EFFECTIVE_3P1D_REDUCTION",
    "Kill_Type2_Elasticity_c3_Plus1": "KILLED_SCOPED",
    "Kill_Unrelaxed_Initial_Stress_Response": "KILLED_SCOPED",
    "Kill_WrongSpin_Gravitomag_Control": "KILLED_SCOPED",
    "Kill_Flat4D_Kernel_Unconfined_Control": "KILLED_SCOPED",
    "Kill_Massless_Breathing_FifthForce": "KILLED_SCOPED",
}

P42C_ALLOWED_CELLS = frozenset({"PASS", "FAIL", "INAPPLICABLE", "UNTESTED_PREEMPTED"})
P42C_ALLOWED_STATUSES = frozenset({"VIABLE_EFFECTIVE_3P1D_REDUCTION", "KILLED_SCOPED", "UNRESOLVED_PREEMPTED"})


# =============================================================================
# SHARED UTILITIES, CANONICAL DIGESTS & DEFENSIVE GUARDS
# =============================================================================

def compute_script_sha256(path: pathlib.Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compute_payload_sha256(payload: Dict[str, Any]) -> str:
    canon = {
        "schema_version": payload.get("schema_version"),
        "script_sha256": payload.get("script_sha256"),
        "modules": payload.get("modules"),
    }
    raw = json.dumps(canon, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _is_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_)):
        return False
    if not isinstance(val, (int, float, np.integer, np.floating)):
        return False
    try:
        fv = float(val)
    except (OverflowError, ValueError, TypeError):
        return False
    return math.isfinite(fv) and abs(fv) <= SAFE_FLOAT_ABS_MAX


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_strict_ratio(val: Any, ref: float, rtol: float = 1.0e-10) -> bool:
    if not _is_finite_real(val) or not _is_finite_real(ref):
        return False
    fv = float(val)
    rv = float(ref)
    if rv == 0.0:
        return fv == 0.0
    if (fv > 0.0) != (rv > 0.0):
        return False
    return abs(fv - rv) <= rtol * abs(rv)


def _is_hex64(val: Any) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(ch in HEX_CHARS for ch in val)


def _has_exact_keys(obj: Any, expected: Tuple[str, ...]) -> bool:
    return type(obj) is dict and set(obj.keys()) == set(expected)


def _cumint_4th_1d(h: float, y: np.ndarray) -> np.ndarray:
    """Exact 4th-order cubic-cell cumulative integral on a uniform grid (matches Probe 41 identically)."""
    n = len(y)
    out = np.zeros(n, dtype=np.float64)
    if n < 5:
        out[1:] = np.cumsum(0.5 * (y[:-1] + y[1:]) * h)
        return out
    cells = np.empty(n - 1, dtype=np.float64)
    cells[0] = (9.0 * y[0] + 19.0 * y[1] - 5.0 * y[2] + y[3]) * (h / 24.0)
    cells[1:-1] = (-y[:-3] + 13.0 * y[1:-2] + 13.0 * y[2:-1] - y[3:]) * (h / 24.0)
    cells[-1] = (9.0 * y[-1] + 19.0 * y[-2] - 5.0 * y[-3] + y[-4]) * (h / 24.0)
    out[1:] = np.cumsum(cells)
    return out


def _int_4th(w: np.ndarray, y: np.ndarray) -> float:
    """Exact 4th-order cubic-cell quadrature on a uniform grid (matches Probe 41 identically)."""
    return float(_cumint_4th_1d(float(w[1] - w[0]), y)[-1])


# =============================================================================
# PART 1: SELF-CONTAINED PROBE 41 5D WARPED CW SLAB + 3C PHOTON + GEO-3 DIRAC
# =============================================================================

def _i_half_int(x: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    arr = np.maximum(np.asarray(x, dtype=np.float64), 0.0)
    sx = np.sqrt(arr)
    ex = np.exp(-arr)
    xI12 = math.sqrt(math.pi) * sx * sps.erfc(sx)
    I32 = 2.0 * (ex - xI12)
    I52 = (2.0 / 3.0) * (ex - arr * I32)
    I72 = (2.0 / 5.0) * (ex - arr * I52)
    return I32, I52, I72


@functools.lru_cache(maxsize=4)
def _cw_triple_well_coeffs() -> Tuple[float, float, float]:
    _, i52f, i72f = _i_half_int(CW_XB)
    _, i52b, i72b = _i_half_int((CW_Y ** 2) * CW_XB)
    rhs1 = -(CW_CF * (float(i72f) - 0.4) - CW_CB * (float(i72b) - 0.4))
    rhs2 = CW_CF * float(i52f) - CW_CB * (CW_Y ** 2) * float(i52b)
    a4 = float((rhs2 * CW_XB - rhs1) / (CW_XB * CW_XB))
    a2 = float(rhs2 - 2.0 * a4 * CW_XB)
    return a2, a4, math.sqrt(CW_XB)


def _V_cw(s: Any, eps: float) -> Any:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    _, _, f7 = _i_half_int(x)
    _, _, b7 = _i_half_int((CW_Y ** 2) * x)
    return a2 * x + a4 * (x * x) + CW_CF * (f7 - 0.4) - CW_CB * (b7 - 0.4) + eps * ((1.0 - x / CW_XB) ** 2)


def _dV_cw(s: Any, eps: float) -> Any:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    _, f5, _ = _i_half_int(x)
    _, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    return 2.0 * s * dVdx


def _d2V_cw(s: Any, eps: float) -> Any:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    f3, f5, _ = _i_half_int(x)
    b3, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    d2Vdx2 = 2.0 * a4 + CW_CF * f3 - CW_CB * (CW_Y ** 4) * b3 + 2.0 * eps / (CW_XB * CW_XB)
    return 2.0 * dVdx + 4.0 * x * d2Vdx2


def _F_cov(s: Any, alpha: float) -> Any:
    u = 1.0 - (s * s) / CW_XB
    return 1.0 + alpha * (u * u)


def _dF_cov(s: Any, alpha: float) -> Any:
    u = 1.0 - (s * s) / CW_XB
    return -4.0 * alpha * (s / CW_XB) * u


def _d2F_cov(s: Any, alpha: float) -> Any:
    return (-4.0 * alpha / CW_XB) * (1.0 - 3.0 * (s * s) / CW_XB)


def _K_cov(s: Any, kap5: float, alpha: float) -> Any:
    F = _F_cov(s, alpha)
    if alpha == 0.0:
        return np.ones_like(F)
    dF = _dF_cov(s, alpha)
    return 1.0 / F + (4.0 / (9.0 * kap5)) * ((dF / F) ** 2)


def _dK_cov(s: Any, kap5: float, alpha: float) -> Any:
    if alpha == 0.0:
        return np.zeros_like(np.asarray(s, dtype=np.float64))
    F = _F_cov(s, alpha)
    dF = _dF_cov(s, alpha)
    d2F = _d2F_cov(s, alpha)
    r = dF / F
    dr = (d2F * F - dF * dF) / (F * F)
    return -dF / (F * F) + (8.0 / (9.0 * kap5)) * r * dr


def _schwinger_W(x: float) -> float:
    return float(sps.expn(2, x))


@functools.lru_cache(maxsize=16)
def _solve_njl_gap_vstar(n_gap_ref: int) -> float:
    """Exact proper-time NJL gap root n_gap_ref * E_2(v*^2) = 8."""
    lo, hi = 1.0e-5, 3.0
    target = 8.0 / float(n_gap_ref)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _schwinger_W(mid * mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _njl_vcond_general(n_chi: int, v_star: float) -> float:
    x = v_star * v_star
    e2 = float(sps.expn(2, x))
    e3 = float(sps.expn(3, x))
    return float((float(n_chi) / (8.0 * (math.pi ** 2))) * (0.5 - e3 - x * e2))


def _d1_4th_1d(y: np.ndarray, h: float, even_0: bool = False, odd_0: bool = False) -> np.ndarray:
    d = np.empty_like(y)
    d[2:-2] = (-y[4:] + 8.0 * y[3:-1] - 8.0 * y[1:-3] + y[:-4]) / (12.0 * h)
    if odd_0:
        d[0] = (16.0 * y[1] - 2.0 * y[2]) / (12.0 * h)
        d[1] = (-y[3] + 8.0 * y[2] - 8.0 * y[0] - y[1]) / (12.0 * h)
    elif even_0:
        d[0] = 0.0
        d[1] = (-y[3] + 8.0 * y[2] - 8.0 * y[0] + y[1]) / (12.0 * h)
    else:
        d[0] = (-25.0 * y[0] + 48.0 * y[1] - 36.0 * y[2] + 16.0 * y[3] - 3.0 * y[4]) / (12.0 * h)
        d[1] = (-3.0 * y[0] - 10.0 * y[1] + 18.0 * y[2] - 6.0 * y[3] + y[4]) / (12.0 * h)
    d[-2] = (-y[-5] + 6.0 * y[-4] - 18.0 * y[-3] + 10.0 * y[-2] + 3.0 * y[-1]) / (12.0 * h)
    d[-1] = (3.0 * y[-5] - 16.0 * y[-4] + 36.0 * y[-3] - 48.0 * y[-2] + 25.0 * y[-1]) / (12.0 * h)
    return d


def _d2_4th_1d(y: np.ndarray, h: float, odd_0: bool = False) -> np.ndarray:
    """Exact 4th-order O(h^4) second derivative at EVERY grid point (6-point endpoint stencil, matches Probe 41!)."""
    d2 = np.empty_like(y)
    d2[2:-2] = (-y[4:] + 16.0 * y[3:-1] - 30.0 * y[2:-2] + 16.0 * y[1:-3] - y[:-4]) / (12.0 * h * h)
    if odd_0:
        d2[0] = 0.0
        d2[1] = (-y[3] + 16.0 * y[2] - 30.0 * y[1] + 16.0 * y[0] + y[1]) / (12.0 * h * h)
    else:
        d2[0] = (45.0 * y[0] - 154.0 * y[1] + 214.0 * y[2] - 156.0 * y[3] + 61.0 * y[4] - 10.0 * y[5]) / (12.0 * h * h)
        d2[1] = (10.0 * y[0] - 15.0 * y[1] - 4.0 * y[2] + 14.0 * y[3] - 6.0 * y[4] + y[5]) / (12.0 * h * h)
    d2[-2] = (10.0 * y[-1] - 15.0 * y[-2] - 4.0 * y[-3] + 14.0 * y[-4] - 6.0 * y[-5] + y[-6]) / (12.0 * h * h)
    d2[-1] = (45.0 * y[-1] - 154.0 * y[-2] + 214.0 * y[-3] - 156.0 * y[-4] + 61.0 * y[-5] - 10.0 * y[-6]) / (12.0 * h * h)
    return d2


def _solve_covariant_cw_bvp_4th(
    kap5: float,
    alpha: float,
    eps: float,
    n_half: int = 401,
    l_dom: float = CW_L_BASE,
    s_init: np.ndarray | None = None,
    max_iter: int = 40,
    tol: float = 1.0e-12,
) -> Dict[str, Any]:
    """4th-order covariant 5D CW slab BVP solver (matches Probe 41 identically)."""
    _, _, sb = _cw_triple_well_coeffs()
    w = np.linspace(0.0, l_dom, n_half, dtype=np.float64)
    dw = float(w[1] - w[0])

    if s_init is not None:
        s = np.interp(w, np.linspace(0.0, l_dom, len(s_init)), s_init).astype(np.float64)
    else:
        s = sb * 0.5 * (np.tanh(0.8 * (w - 3.0)) + np.tanh(0.8 * (w + 3.0)))
    s[0] = 0.0

    def _eval_state(sv: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, float]:
        sp1 = _d1_4th_1d(sv, dw, odd_0=True)
        K = _K_cov(sv, kap5, alpha)
        if kap5 == 0.0:
            Ap = np.zeros_like(sv)
            k_ads = 0.0
            lam5 = 0.0
        else:
            Ap = -kap5 * _cumint_4th_1d(dw, K * (sp1 ** 2))
            k_ads = float(-Ap[-1])
            lam5 = float(-2.0 * (k_ads ** 2) / kap5)
        F = _F_cov(sv, alpha)
        dF = _dF_cov(sv, alpha)
        V_raw = _V_cw(sv, eps) + lam5
        dV_raw = _dV_cw(sv, eps)
        dUE = dV_raw * (F ** (-5.0 / 3.0)) - (5.0 / 3.0) * V_raw * dF * (F ** (-8.0 / 3.0))
        dK = _dK_cov(sv, kap5, alpha)
        s2 = _d2_4th_1d(sv, dw, odd_0=True)
        res = np.zeros_like(sv)
        res[0] = sv[0]
        res[1:-1] = K[1:-1] * s2[1:-1] + 0.5 * dK[1:-1] * (sp1[1:-1] ** 2) + 4.0 * Ap[1:-1] * K[1:-1] * sp1[1:-1] - dUE[1:-1]
        m_E2 = float(_d2V_cw(sb, eps) - (40.0 / 3.0) * alpha * lam5 / CW_XB)
        beta_ext = -2.0 * k_ads + math.sqrt(4.0 * (k_ads ** 2) + max(m_E2, 1.0e-12))
        res[-1] = sp1[-1] + beta_ext * (sv[-1] - sb)
        return res, Ap, sp1, K, k_ads, lam5, m_E2

    converged = False
    iters = 0
    for it in range(max_iter):
        iters = it + 1
        res, _, _, _, _, _, _ = _eval_state(s)
        maxr = float(np.max(np.abs(res)))
        if maxr < tol:
            converged = True
            break
        delta = 1.0e-7
        if kap5 == 0.0 or (maxr > 1.0e-5 and it < 12):
            bw = 4
            ab = np.zeros((2 * bw + 1, n_half), dtype=np.float64)
            for mod in range(2 * bw + 1):
                pert = s.copy()
                cols = np.arange(mod, n_half, 2 * bw + 1)
                pert[cols] += delta
                r_p = _eval_state(pert)[0]
                dr = (r_p - res) / delta
                for c in cols:
                    r_lo = max(0, c - bw)
                    r_hi = min(n_half - 1, c + bw)
                    for r_i in range(r_lo, r_hi + 1):
                        ab[bw + r_i - c, c] = dr[r_i]
            ds = sla.solve_banded((bw, bw), ab, -res)
        else:
            J = np.zeros((n_half, n_half), dtype=np.float64)
            for j in range(n_half):
                pert = s.copy()
                pert[j] += delta
                J[:, j] = (_eval_state(pert)[0] - res) / delta
            ds = sla.solve(J, -res)
        step = 1.0
        for _ in range(10):
            cand = s + step * ds
            cand[0] = 0.0
            if float(np.max(np.abs(_eval_state(cand)[0]))) < maxr or step < 1.0e-3:
                s = cand
                break
            step *= 0.5

    res, Ap, sp1, K, k_ads, lam5, m_E2 = _eval_state(s)
    A = _cumint_4th_1d(dw, Ap)
    F = _F_cov(s, alpha)
    U_E = (_V_cw(s, eps) + lam5) * (F ** (-5.0 / 3.0))
    ham = (Ap ** 2) - 0.5 * kap5 * (0.5 * K * (sp1 ** 2) - U_E) if kap5 > 0.0 else 0.5 * (sp1 ** 2) - _V_cw(s, eps)
    ham_max = float(np.max(np.abs(ham)))
    ham_rel_k2 = float(ham_max / max(k_ads * k_ads, 1.0e-30)) if kap5 > 0.0 else ham_max

    e2A = np.exp(2.0 * A)
    u_prof = 1.0 - (s * s) / CW_XB
    sig_grad_E = float(2.0 * _int_4th(w, K * (sp1 ** 2)))
    h_grad_E = float(4.0 * _int_4th(w, w * K * (sp1 ** 2)) / max(sig_grad_E, 1.0e-30))
    i_F_J_raw = float(2.0 * _int_4th(w, e2A * (u_prof ** 2) / F))
    i_tot_box = float(2.0 * _int_4th(w, e2A))
    i_tot_tail = float(math.exp(2.0 * float(A[-1])) / k_ads) if k_ads > 0.0 else 0.0
    i_tot = i_tot_box + i_tot_tail
    i_bulk_box = float(2.0 * _int_4th(w, e2A / F))
    i_bulk = i_bulk_box + i_tot_tail
    f_bulk = float(i_bulk / i_tot)
    beta_ext = float(-2.0 * k_ads + math.sqrt(4.0 * (k_ads ** 2) + max(m_E2, 1.0e-12)))

    return {
        "kap5": float(kap5),
        "alpha_ind": float(alpha),
        "eps": float(eps),
        "n_half": int(n_half),
        "converged": bool(converged),
        "iters": int(iters),
        "ode_resid": float(np.max(np.abs(res))),
        "ham_max_resid": ham_max,
        "ham_rel_k_ads_sq": ham_rel_k2,
        "h_grad_E": h_grad_E,
        "sig_grad_E": sig_grad_E,
        "i_F_J_raw": i_F_J_raw,
        "k_ads": k_ads,
        "lam5": lam5,
        "i_tot": i_tot,
        "i_bulk": i_bulk,
        "f_bulk": f_bulk,
        "beta_ext": beta_ext,
        "m_E2_ext": m_E2,
        "_arrays": {"w": w, "dw": dw, "s": s, "sp": sp1, "A": A, "Ap": Ap, "F": F, "K": K},
    }


def _cw_slab_envelope(w: np.ndarray, w_cut: float = 6.0, dw_edge: float = 0.25) -> np.ndarray:
    """Box-size-independent CW slab-core support envelope (matches Probe 41 identically)."""
    return 0.5 * (np.tanh((w + w_cut) / dw_edge) - np.tanh((w - w_cut) / dw_edge))


def _solve_eps_for_h6_4th(kap5: float, alpha: float, n_half: int = 401, eps_guess: float = 4.02e-4) -> Dict[str, Any]:
    eps = eps_guess
    s_cur = None
    sol = _solve_covariant_cw_bvp_4th(kap5, alpha, eps, n_half=n_half)
    for _ in range(10):
        f0 = float(sol["h_grad_E"]) - 6.0
        if abs(f0) < 1.0e-10:
            break
        s_cur = sol["_arrays"]["s"]
        de = max(1.0e-7, 1.0e-4 * abs(eps))
        sol_p = _solve_covariant_cw_bvp_4th(kap5, alpha, eps + de, n_half=n_half, s_init=s_cur)
        df = (float(sol_p["h_grad_E"]) - float(sol["h_grad_E"])) / de
        eps = max(1.0e-7, eps - f0 / df)
        sol = _solve_covariant_cw_bvp_4th(kap5, alpha, eps, n_half=n_half, s_init=s_cur)
    return sol


def _solve_arch2_subm5_warped_slab(n_half: int = 401) -> Dict[str, Any]:
    """
    Solve the surviving Probe 41 sub-M_5 Arch2_U1Y_v12_f1e6 4th-order covariant CW slab
    live from raw parameters (v_12, n_y=385, f_loc=1e-6), plus warped 3C photon KK1 & Geo-3 Dirac!
    """
    flat = _solve_eps_for_h6_4th(0.0, 0.0, n_half=n_half)
    sig_flat = float(flat["sig_grad_E"])
    i_f_flat = float(flat["i_F_J_raw"])

    v_star = _solve_njl_gap_vstar(ARCH2_N_GAP_REF)
    w_v = _schwinger_W(v_star * v_star)
    v_cond = _njl_vcond_general(ARCH2_N_Y, v_star)
    c_phi = 2.0 * v_cond / sig_flat

    def _solve_photon_and_dirac(sol_bg: Dict[str, Any], n_dirac: int = 641) -> Tuple[Dict[str, Any], Dict[str, Any]]:
        arr = sol_bg["_arrays"]
        w_h, dw, s_h, A_h, F_h = arr["w"], float(arr["dw"]), arr["s"], arr["A"], arr["F"]
        _, _, sb = _cw_triple_well_coeffs()
        beta_ext = float(sol_bg["beta_ext"])
        Z4_h = np.maximum(1.0 - (s_h / sb) ** 2, 0.0)
        W_h = Z4_h * (F_h ** (-1.0 / 3.0))
        i_gam_box = 2.0 * _int_4th(w_h, W_h)
        i_gam_tail = float(2.0 * float(W_h[-1]) / max(beta_ext, 1.0e-12))
        I_gam_tot = float(i_gam_box + i_gam_tail)

        # Exact Probe 41 warped Maxwell Sturm-Liouville operator: -d_w (e^{2A} W d_w psi) = m^2 W psi
        w_full = np.concatenate([-w_h[:0:-1], w_h])
        W_full = np.concatenate([W_h[:0:-1], W_h])
        e2A_full = np.exp(2.0 * np.concatenate([A_h[:0:-1], A_h]))
        mask = W_full > 1.0e-14
        w_a = w_full[mask]
        W_a = W_full[mask]
        P_a = W_a * e2A_full[mask]
        n_a = len(w_a)
        Pm_mid = 0.5 * (P_a[:-1] + P_a[1:])
        Kd = np.zeros(n_a, dtype=np.float64)
        Kd[:-1] += Pm_mid / (dw * dw)
        Kd[1:] += Pm_mid / (dw * dw)
        Ko = -Pm_mid / (dw * dw)
        inv_sW = 1.0 / np.sqrt(W_a)
        evals, vecs = sla.eigh_tridiagonal(Kd * (inv_sW ** 2), Ko * inv_sW[:-1] * inv_sW[1:])
        evals = np.maximum(evals, 0.0)
        # Continuum-normalized eigenfunctions int W(w) psi_m(w)^2 dw = 1:
        psi0 = vecs[:, 0] * inv_sW / math.sqrt(dw)
        if psi0[n_a // 2] < 0.0:
            psi0 = -psi0
        psi1 = vecs[:, 1] * inv_sW / math.sqrt(dw)
        if psi1[3 * n_a // 4] < 0.0:
            psi1 = -psi1
        m_gam1 = math.sqrt(max(float(evals[1]), 0.0))
        env_p = _cw_slab_envelope(w_a)
        P_ph = np.sum(env_p[:, None] * (vecs ** 2), axis=0)
        c_ph_w = float(-4.0 * float(P_ph[0]) - 3.0 * float(np.sum(P_ph[1:] * sps.expn(2, evals[1:]))))

        # Open-BC staggered Geo-3 Dirac SVD on full [-L, L] (matches Probe 41 identically)
        w_f = np.linspace(-CW_L_BASE, CW_L_BASE, n_dirac, dtype=np.float64)
        dw_f = float(w_f[1] - w_f[0])
        w_mid = 0.5 * (w_f[:-1] + w_f[1:])
        s_mid = np.sign(w_mid) * np.interp(np.abs(w_mid), w_h, s_h)
        A_f = np.interp(np.abs(w_f), w_h, A_h)
        A_mid = np.interp(np.abs(w_mid), w_h, A_h)
        F_mid = _F_cov(s_mid, float(sol_bg["alpha_ind"]))
        em_f = np.exp(0.5 * A_f)
        em_mid = np.exp(0.5 * A_mid)
        M_eff = CW_DIRAC_MB * (1.0 - 2.0 * ((s_mid / sb) ** 2)) * (F_mid ** (-1.0 / 3.0))
        m_sz = n_dirac - 1
        B_mat = np.zeros((m_sz, m_sz), dtype=np.float64)
        ix = np.arange(m_sz)
        B_mat[ix, ix] = em_mid * (-1.0 / dw_f + 0.5 * M_eff) * em_f[:-1]
        B_mat[ix[:-1], ix[:-1] + 1] = em_mid[:-1] * (1.0 / dw_f + 0.5 * M_eff[:-1]) * em_f[1:-1]
        U_s, sv, Vt_s = sla.svd(B_mat)
        v0 = Vt_s[-1, :]
        u0 = U_s[:, -1]
        rho_L = (v0 ** 2) / dw_f
        rho_R = (u0 ** 2) / dw_f
        w_L = w_f[:-1]
        w_R = w_mid

        # Gauge charge universality & odd-parity KK1 overlaps!
        psi0_L = np.interp(w_L, w_a, psi0, left=0.0, right=0.0)
        psi0_R = np.interp(w_R, w_a, psi0, left=0.0, right=0.0)
        psi1_L = np.interp(w_L, w_a, psi1, left=0.0, right=0.0)
        psi1_R = np.interp(w_R, w_a, psi1, left=0.0, right=0.0)
        q_L_over_g4 = float(np.sum(rho_L * psi0_L) * dw_f * math.sqrt(I_gam_tot))
        q_R_over_g4 = float(np.sum(rho_R * psi0_R) * dw_f * math.sqrt(I_gam_tot))
        c1_L = float(np.sum(rho_L * psi1_L) * dw_f)
        c1_R = float(np.sum(rho_R * psi1_R) * dw_f)
        mean_w_L = float(np.sum(w_L * rho_L) * dw_f)
        mean_w_R = float(np.sum(w_R * rho_R) * dw_f)

        x_f = (sv[::-1]) ** 2
        u_rev = U_s[:, ::-1]
        v_rev = Vt_s[::-1, :].T
        env_L = _cw_slab_envelope(w_L)
        env_R = _cw_slab_envelope(w_R)
        P_f = 0.5 * (np.sum(env_L[:, None] * (v_rev ** 2), axis=0) + np.sum(env_R[:, None] * (u_rev ** 2), axis=0))
        c_f1_w = float(2.0 * float(np.sum(P_f * sps.expn(2, x_f))))

        ph_out = {
            "I_gamma_g5_eq_1": I_gam_tot,
            "I_gamma_box": float(i_gam_box),
            "I_gamma_tail": i_gam_tail,
            "g4_over_g5": 1.0 / math.sqrt(I_gam_tot),
            "m_gamma0_sq": float(evals[0]),
            "m_gamma1": m_gam1,
            "c_ph_warped": c_ph_w,
        }
        dr_out = {
            "n_full": int(n_dirac),
            "m_D0_tunneling": float(sv[-1]),
            "m_D1_finite_box": float(sv[-2]),
            "q_L_over_g4": q_L_over_g4,
            "q_R_over_g4": q_R_over_g4,
            "mean_w_L": mean_w_L,
            "mean_w_R": mean_w_R,
            "c1_L": c1_L,
            "c1_R": c1_R,
            "kappa1_L": float(math.sqrt(I_gam_tot) * c1_L),
            "kappa1_R": float(math.sqrt(I_gam_tot) * c1_R),
            "kappa1_sq_L": float(I_gam_tot * c1_L * c1_L),
            "kappa1_sq_R": float(I_gam_tot * c1_R * c1_R),
            "c1_parity_rel_diff": float(abs(c1_L + c1_R) / max(abs(c1_L), 1.0e-30)),
            "c_f1_warped": c_f1_w,
        }
        return ph_out, dr_out

    def _solve_scalar_breathing_box(sol_bg: Dict[str, Any]) -> Dict[str, Any]:
        """Exact Probe 41 Mukhanov-Sasaki warped scalar breathing Neumann box mode m_{R,box}."""
        arr = sol_bg["_arrays"]
        w_h, dw, s_h, sp1, A_h, Ap_h, F_h, K_h = (
            arr["w"], float(arr["dw"]), arr["s"], arr["sp"], arr["A"], arr["Ap"], arr["F"], arr["K"]
        )
        kap5_b = float(sol_bg["kap5"])
        alpha_b = float(sol_bg["alpha_ind"])
        eps_b = float(sol_bg["eps"])
        lam5_b = float(sol_bg["lam5"])
        k_ads_b = float(sol_bg["k_ads"])
        beta_ext_b = float(sol_bg["beta_ext"])
        chi_w = np.sqrt(K_h) * sp1
        V_raw = _V_cw(s_h, eps_b) + lam5_b
        dV_raw = _dV_cw(s_h, eps_b)
        d2V_raw = _d2V_cw(s_h, eps_b)
        dF = _dF_cov(s_h, alpha_b)
        d2F = _d2F_cov(s_h, alpha_b)
        fm53 = F_h ** (-5.0 / 3.0)
        fm83 = F_h ** (-8.0 / 3.0)
        fm113 = F_h ** (-11.0 / 3.0)
        dUE = dV_raw * fm53 - (5.0 / 3.0) * V_raw * dF * fm83
        d2UE = (
            d2V_raw * fm53
            - (10.0 / 3.0) * dV_raw * dF * fm83
            - (5.0 / 3.0) * V_raw * d2F * fm83
            + (40.0 / 9.0) * V_raw * (dF ** 2) * fm113
        )
        dK = _dK_cov(s_h, kap5_b, alpha_b)
        U_chi = dUE / np.sqrt(K_h)
        U_chichi = d2UE / K_h - (dK / (2.0 * (K_h ** 2))) * dUE
        asym_ratio = -(beta_ext_b + 4.0 * k_ads_b)
        is_ext = (w_h > 8.0) & (chi_w < 1.0e-4)
        ratio = np.where(is_ext, asym_ratio, U_chi / np.maximum(chi_w, 1.0e-30))
        ratio[0] = 0.0
        VS_w = np.exp(2.0 * A_h) * (
            8.75 * (Ap_h ** 2)
            - 10.0 * Ap_h * ratio
            + 2.0 * (ratio ** 2)
            - U_chichi
            - 0.5 * kap5_b * (chi_w ** 2)
        )
        n_h = len(w_h)
        eA_mid = np.exp(0.5 * (A_h[:-1] + A_h[1:]))
        K_d = np.zeros(n_h, dtype=np.float64)
        K_d[:-1] += eA_mid / (dw * dw)
        K_d[1:] += eA_mid / (dw * dw)
        K_o = -eA_mid / (dw * dw)
        wt_n = np.exp(-A_h)
        wt_n[0] *= 0.5
        wt_n[-1] *= 0.5
        inv_sw = 1.0 / np.sqrt(wt_n)
        evs_neu, _ = sla.eigh_tridiagonal(
            (K_d + wt_n * VS_w) * (inv_sw ** 2), K_o * inv_sw[:-1] * inv_sw[1:], select="i", select_range=(0, 2)
        )
        min_ev = float(evs_neu[0])
        m_R_box = math.sqrt(max(min_ev, 0.0))
        return {"min_ev_neumann_box": min_ev, "m_R_box": m_R_box}

    # Self-consistent 2-pass outer loop (matches Probe 41's native warped c_ph_warped & c_f1_warped)
    ph_cur, dr_cur = _solve_photon_and_dirac(flat, n_dirac=321)
    c_ph_cur = float(ph_cur["c_ph_warped"])
    c_f1_cur = float(dr_cur["c_f1_warped"])
    s_cur = flat["_arrays"]["s"]
    sol_w = flat
    lam_loc = 0.0
    lk = 0.0
    la = 0.0
    ep = float(flat["eps"])

    arch_match_max_res = 1.0
    outer_spectral_delta = 1.0
    for outer_it in range(5):
        C_eff = 2.0 * ARCH2_N_Y * w_v + SM_N_GAUGE * c_ph_cur + SM_N_DIRAC_EQUIV * c_f1_cur + SM_N_HIGGS_REAL
        lam_loc = math.sqrt(96.0 * (math.pi ** 2) / C_eff)
        rhs_tgt = 3.0 / (c_phi * ARCH2_F_LOC * (lam_loc ** 2))
        if outer_it == 0:
            lam_eff_g = lam_loc * math.sqrt(ARCH2_F_LOC)
            kap5_g = math.sqrt(4.0 * c_phi * (lam_eff_g ** 2) / (3.0 * sig_flat))
            i_tot_g = 4.0 / (kap5_g * sig_flat)
            alpha_g = max(ARCH2_F_LOC * i_tot_g / i_f_flat, 1.0e-9)
            lk, la, ep = math.log(kap5_g), math.log(alpha_g), float(flat["eps"])

        def _arch_res(lk_: float, la_: float, ep_: float, s_seed: np.ndarray | None = None) -> Tuple[np.ndarray, Dict[str, Any]]:
            k5 = math.exp(lk_)
            al = math.exp(la_)
            sol_t = _solve_covariant_cw_bvp_4th(k5, al, ep_, n_half=n_half, s_init=s_seed)
            if not sol_t["converged"]:
                raise RuntimeError(f"Inner 4th-order BVP failed to converge: ode_resid={sol_t['ode_resid']}")
            i_slab = float(sol_t["i_F_J_raw"]) / i_f_flat
            r1 = math.log(float(sol_t["i_tot"]) / (k5 * i_slab)) - math.log(rhs_tgt)
            r2 = math.log(max(1.0 - float(sol_t["f_bulk"]), 1.0e-30)) - math.log(ARCH2_F_LOC)
            r3 = float(sol_t["h_grad_E"]) - 6.0
            return np.array([r1, r2, r3], dtype=np.float64), sol_t

        r_vec, sol_w = _arch_res(lk, la, ep, s_seed=s_cur)
        for _ in range(15):
            s_cur = sol_w["_arrays"]["s"]
            arch_match_max_res = float(np.max(np.abs(r_vec)))
            if arch_match_max_res < 1.0e-11:
                break
            J3 = np.zeros((3, 3), dtype=np.float64)
            for j in range(3):
                p_vec = [lk, la, ep]
                step_j = 1.0e-6 * max(abs(p_vec[j]), 1.0e-3)
                p_vec[j] += step_j
                r_p, _ = _arch_res(p_vec[0], p_vec[1], p_vec[2], s_seed=s_cur)
                J3[:, j] = (r_p - r_vec) / step_j
            dx = sla.solve(J3, -r_vec)
            lk += float(dx[0])
            la += float(dx[1])
            ep += float(dx[2])
            r_vec, sol_w = _arch_res(lk, la, ep, s_seed=s_cur)
        arch_match_max_res = float(np.max(np.abs(r_vec)))
        if arch_match_max_res >= 1.0e-8:
            raise RuntimeError(f"3-eq slab match did not converge: max_res={arch_match_max_res}")

        ph_w, dr_w = _solve_photon_and_dirac(sol_w, n_dirac=641)
        outer_spectral_delta = abs(float(ph_w["c_ph_warped"]) - c_ph_cur) + abs(float(dr_w["c_f1_warped"]) - c_f1_cur)
        c_ph_cur = float(ph_w["c_ph_warped"])
        c_f1_cur = float(dr_w["c_f1_warped"])
        if outer_it >= 1 and outer_spectral_delta < 1.0e-8:
            break
    if outer_spectral_delta >= 1.0e-6:
        raise RuntimeError(f"Outer warped spectral loop did not converge: delta={outer_spectral_delta}")

    # Coarse grid n_half=201 comparison for 4th-order BVP convergence
    sol_201 = _solve_covariant_cw_bvp_4th(math.exp(lk), math.exp(la), ep, n_half=201, s_init=sol_w["_arrays"]["s"])
    if not sol_201["converged"]:
        raise RuntimeError(f"Coarse n_half=201 BVP failed to converge: ode_resid={sol_201['ode_resid']}")
    br_box = _solve_scalar_breathing_box(sol_w)
    m_R_over_m_gam1 = float(br_box["m_R_box"] / ph_w["m_gamma1"])
    m5_over_lam = float((c_phi / (3.0 * float(sol_w["kap5"]))) ** (1.0 / 3.0))
    i_slab_j = float(sol_w["i_F_J_raw"]) / i_f_flat
    f_bulk_meas = float(sol_w["f_bulk"])
    G4_from_5d_lam_units = float(1.0 / (8.0 * math.pi * (m5_over_lam ** 3) * float(sol_w["i_tot"])))

    return {
        "n_half": int(n_half),
        "kap5": float(sol_w["kap5"]),
        "alpha_ind": float(sol_w["alpha_ind"]),
        "eps": float(sol_w["eps"]),
        "k_ads": float(sol_w["k_ads"]),
        "i_tot": float(sol_w["i_tot"]),
        "i_bulk": float(sol_w["i_bulk"]),
        "i_slab_J": i_slab_j,
        "lam_over_m5": float(1.0 / m5_over_lam),
        "f_loc_target": ARCH2_F_LOC,
        "f_bulk_measured": f_bulk_meas,
        "ode_resid": float(sol_w["ode_resid"]),
        "arch_match_max_res": arch_match_max_res,
        "outer_spectral_delta": outer_spectral_delta,
        "ham_rel_k2_n401": float(sol_w["ham_rel_k_ads_sq"]),
        "ham_rel_k2_n201": float(sol_201["ham_rel_k_ads_sq"]),
        "ham_reduction_201_to_401": float(sol_201["ham_rel_k_ads_sq"] / max(sol_w["ham_rel_k_ads_sq"], 1.0e-30)),
        "G4_5d_formula_in_lam_units": G4_from_5d_lam_units,
        "warped_scalar_breathing_box": {
            "min_ev_neumann_box": float(br_box["min_ev_neumann_box"]),
            "m_R_box": float(br_box["m_R_box"]),
            "m_R_box_over_m_gamma1": m_R_over_m_gam1,
        },
        "warped_3c_photon": ph_w,
        "warped_geo3_dirac": dr_w,
    }


# =============================================================================
# PART 2: 8 RAW FIRST-PRINCIPLES SYMPY PROOFS (P42A_SYMPY_KEYS)
# =============================================================================

def _p42a_sympy_proofs() -> Dict[str, bool]:
    """8 genuine non-tautological variational & PDE SymPy derivations for the unified Step 3 reduction."""
    # Proof 1: Genuine 5D Jordan -> Einstein Weyl transformation g^{(E)}_{MN} = F^{2/3} g^{(J)}_{MN}
    # Start from Jordan warped metric ds_J^2 = e^{2 A_J} eta_{mu nu} dx^mu dx^nu + dw_J^2:
    # Under g^{(E)} = F^{2/3} g^{(J)}, we have e^{2 A_E} = F^{2/3} e^{2 A_J} and dw_E = F^{1/3} dw_J.
    # Compute 5D Jordan Einstein-Hilbert 4D-curvature measure sqrt(-g_5^{(J)}) F g^{(J) mu nu} dw_J
    # and 5D 3C Maxwell kinetic measure sqrt(-g_5^{(J)}) Z_4 g^{(J) mu al} g^{(J) nu be} dw_J directly!
    M5, I_tot, g5, I_gam, F_s, Z4_s, AE_s = sp.symbols("M5 I_tot g5 I_gam F_s Z4_s AE_s", positive=True)
    # Jordan metric in terms of (AE_s, F_s) with dw_J = F_s^{-1/3} dw_E:
    e2AJ = sp.exp(2 * AE_s) * F_s ** (-sp.Rational(2, 3))
    gJ = sp.diag(-e2AJ, e2AJ, e2AJ, e2AJ, F_s ** (-sp.Rational(2, 3)))  # in coordinate w_E!
    sdet_J = sp.simplify(sp.sqrt(-gJ.det()))
    gJ_inv = gJ.inv()
    # Measure multiplying R_4(eta): sqrt(-g_5^{(J)}) F g^{(J) 11} (since R_4 = g^{(J) mu nu} R_{mu nu}^{(4)}):
    eh_measure = sp.simplify(sdet_J * F_s * gJ_inv[1, 1])
    # Measure multiplying F_{mu nu} F^{mu nu}: sqrt(-g_5^{(J)}) Z_4 (g^{(J) 11})^2:
    em_measure = sp.simplify(sdet_J * Z4_s * (gJ_inv[1, 1] ** 2))
    G4_sym, g4sq_sym = sp.symbols("G4_sym g4sq_sym", positive=True)
    G4_sol = sp.solve(sp.Eq(M5 ** 3 * I_tot / 2, 1 / (16 * sp.pi * G4_sym)), G4_sym)[0]
    g4sq_sol = sp.solve(sp.Eq(I_gam / (4 * g5 ** 2), 1 / (4 * g4sq_sym)), g4sq_sym)[0]
    p1 = bool(
        sp.simplify(eh_measure - sp.exp(2 * AE_s)) == 0
        and sp.simplify(em_measure - Z4_s * F_s ** (-sp.Rational(1, 3))) == 0
        and sp.simplify(G4_sol - 1 / (8 * sp.pi * M5 ** 3 * I_tot)) == 0
        and sp.simplify(g4sq_sol - g5 ** 2 / I_gam) == 0
    )

    # Proof 2: Raw O(eps) expansion of coupled relativistic charged scalar Lagrangian in (Phi, Psi, h0x, phi_e, Ax, chi_R)
    eps, Phi, Psi, h0x, phi_e, Ax, q, al_b, chi_R = sp.symbols("eps Phi Psi h0x phi_e Ax q al_b chi_R", real=True)
    dt_r, dt_i, dx_r, dx_i, dy_r, dy_i, dz_r, dz_i, pr, pi_s, U_s = sp.symbols(
        "dt_r dt_i dx_r dx_i dy_r dy_i dz_r dz_i pr pi_s U_s", real=True
    )
    conf = 1 + 2 * eps * al_b * chi_R
    g_m = conf * sp.Matrix([
        [-(1 + 2 * eps * Phi), eps * h0x, 0, 0],
        [eps * h0x, 1 - 2 * eps * Psi, 0, 0],
        [0, 0, 1 - 2 * eps * Psi, 0],
        [0, 0, 0, 1 - 2 * eps * Psi],
    ])
    ginv = g_m.inv()
    sdet = sp.sqrt(-g_m.det())
    psi_c = pr + sp.I * pi_s
    dpsi = [dt_r + sp.I * dt_i, dx_r + sp.I * dx_i, dy_r + sp.I * dy_i, dz_r + sp.I * dz_i]
    A_cov = [-eps * phi_e, eps * Ax, 0, 0]
    Dpsi = [dpsi[m] - sp.I * q * A_cov[m] * psi_c for m in range(4)]
    kin = sum(ginv[m, n] * sp.conjugate(Dpsi[m]) * Dpsi[n] for m in range(4) for n in range(4))
    L_mat = -sdet * (kin + U_s)
    L1 = sp.simplify(sp.diff(L_mat, eps).subs(eps, 0))
    T00 = (dt_r ** 2 + dt_i ** 2) + (dx_r ** 2 + dx_i ** 2 + dy_r ** 2 + dy_i ** 2 + dz_r ** 2 + dz_i ** 2) + U_s
    Tii = 3 * (dt_r ** 2 + dt_i ** 2) - (dx_r ** 2 + dx_i ** 2 + dy_r ** 2 + dy_i ** 2 + dz_r ** 2 + dz_i ** 2) - 3 * U_s
    T0x = -2 * (dt_r * dx_r + dt_i * dx_i)
    J0 = 2 * q * (pi_s * dt_r - pr * dt_i)
    Jx = -2 * q * (pi_s * dx_r - pr * dx_i)
    L1_tgt = -Phi * T00 - Psi * Tii + h0x * T0x - phi_e * J0 + Ax * Jx - al_b * chi_R * (T00 - Tii)
    wt_1 = sp.series(sdet * (-ginv[0, 0]), eps, 0, 2).removeO()
    ws_1 = sp.series(sdet * ginv[1, 1], eps, 0, 2).removeO()
    sd_1 = sp.series(sdet, eps, 0, 2).removeO()
    g0x_1 = sp.series(sdet * ginv[0, 1], eps, 0, 2).removeO()
    p2 = bool(
        sp.simplify(L1 - L1_tgt) == 0
        and sp.simplify(wt_1 - (1 + eps * (-Phi - 3 * Psi + 2 * al_b * chi_R))) == 0
        and sp.simplify(ws_1 - (1 + eps * (Phi - Psi + 2 * al_b * chi_R))) == 0
        and sp.simplify(sd_1 - (1 + eps * (Phi - 3 * Psi + 4 * al_b * chi_R))) == 0
        and sp.simplify(g0x_1 - eps * h0x) == 0
    )

    # Proof 3: Direct Christoffel + Ricci scalar computation of (sqrt(-g) R)_2 for ALL THREE static weak-field
    # sectors (Phi(z), Psi(z), h0x(z)) simultaneously -> deriving all 3 GR Poisson equations from raw R!
    z = sp.Symbol("z", real=True)
    Phi_f = sp.Function("Phi_f")(z)
    Psi_f = sp.Function("Psi_f")(z)
    h_fn = sp.Function("h_fn")(z)
    g_lin = sp.Matrix([
        [-(1 + 2 * eps * Phi_f), eps * h_fn, 0, 0],
        [eps * h_fn, 1 - 2 * eps * Psi_f, 0, 0],
        [0, 0, 1 - 2 * eps * Psi_f, 0],
        [0, 0, 0, 1 - 2 * eps * Psi_f],
    ])
    coords = [sp.Symbol("t"), sp.Symbol("x"), sp.Symbol("y"), z]
    gi_lin = g_lin.inv()
    Gam = [[[sp.Rational(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for la in range(4):
        for mu in range(4):
            for nu in range(4):
                v_g = sum(
                    gi_lin[la, sg] * (sp.diff(g_lin[sg, mu], coords[nu]) + sp.diff(g_lin[sg, nu], coords[mu]) - sp.diff(g_lin[mu, nu], coords[sg]))
                    for sg in range(4)
                ) / 2
                Gam[la][mu][nu] = sp.series(v_g, eps, 0, 3).removeO()
    Rmn = [[sp.Rational(0) for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            v_r = sum(
                sp.diff(Gam[la][mu][nu], coords[la]) - sp.diff(Gam[la][mu][la], coords[nu])
                + sum(Gam[la][la][sg] * Gam[sg][mu][nu] - Gam[la][nu][sg] * Gam[sg][mu][la] for sg in range(4))
                for la in range(4)
            )
            Rmn[mu][nu] = sp.series(v_r, eps, 0, 3).removeO()
    Rsc = sp.series(sum(gi_lin[m, n] * Rmn[m][n] for m in range(4) for n in range(4)), eps, 0, 3).removeO()
    sd_lin = sp.series(sp.sqrt(-g_lin.det()), eps, 0, 3).removeO()
    L_eh_2 = sp.expand(sp.series(sd_lin * Rsc, eps, 0, 3).removeO()).coeff(eps, 2)
    # Integrate by parts (f * g'' -> -f' * g') on every second-derivative quadratic term:
    Pp, Ppp = sp.diff(Phi_f, z), sp.diff(Phi_f, z, 2)
    Sp, Spp = sp.diff(Psi_f, z), sp.diff(Psi_f, z, 2)
    hp, hpp = sp.diff(h_fn, z), sp.diff(h_fn, z, 2)
    L_eh_ibp = sp.simplify(
        L_eh_2.subs({
            Phi_f * Ppp: -Pp ** 2,
            Psi_f * Spp: -Sp ** 2,
            Phi_f * Spp: -Pp * Sp,
            Psi_f * Ppp: -Pp * Sp,
            h_fn * hpp: -hp ** 2,
        })
    )
    # Exact quadratic Einstein-Hilbert action: L_eh_ibp == 2 (Psi')^2 - 4 Phi' Psi' + (1/2) (h')^2!
    # Euler-Lagrange of (1/(16 pi G)) L_eh_ibp + (-Phi T00 - Psi Tii + h T0x):
    G_s, T00_s, Tii_s, T0x_s = sp.symbols("G_s T00_s Tii_s T0x_s", real=True)
    L_tot_3 = L_eh_ibp / (16 * sp.pi * G_s) - Phi_f * T00_s - Psi_f * Tii_s + h_fn * T0x_s
    el_Phi = sp.simplify(sp.diff(L_tot_3, Phi_f) - sp.diff(sp.diff(L_tot_3, Pp), z))
    el_Psi = sp.simplify(sp.diff(L_tot_3, Psi_f) - sp.diff(sp.diff(L_tot_3, Sp), z))
    el_h = sp.simplify(sp.diff(L_tot_3, h_fn) - sp.diff(sp.diff(L_tot_3, hp), z))
    sol_poissons = sp.solve([el_Phi, el_Psi, el_h], [Ppp, Spp, hpp])
    p3 = bool(
        sp.simplify(L_eh_ibp - (2 * Sp ** 2 - 4 * Pp * Sp + sp.Rational(1, 2) * hp ** 2)) == 0
        and sp.simplify(sol_poissons[Spp] - 4 * sp.pi * G_s * T00_s) == 0
        and sp.simplify(sol_poissons[Ppp] - 4 * sp.pi * G_s * (T00_s + Tii_s)) == 0
        and sp.simplify(sol_poissons[hpp] - 16 * sp.pi * G_s * T0x_s) == 0
    )

    # Proof 4: Genuine chained derivation of boosted quasi-static force F_z = -dV/dR directly from Proof 2 & Proof 3!
    # Extract the exact Poisson source weights DIRECTLY from Proof 3's sol_poissons (never manually transcribed!)
    # and the exact linear coupling signs DIRECTLY from Proof 2's L1!
    c_Psi_00 = sp.simplify(sol_poissons[Spp] / (4 * sp.pi * G_s * T00_s))
    c_Phi_00 = sp.simplify(sol_poissons[Ppp].subs(Tii_s, 0) / (4 * sp.pi * G_s * T00_s))
    c_Phi_ii = sp.simplify(sol_poissons[Ppp].subs(T00_s, 0) / (4 * sp.pi * G_s * Tii_s))
    c_h_0x = sp.simplify(sol_poissons[hpp] / (4 * sp.pi * G_s * T0x_s))
    # Verify Proof 2 linear coupling signs via symbolic differentiation of L1:
    sgn_Phi = sp.simplify(sp.diff(L1, Phi) / T00)
    sgn_Psi = sp.simplify(sp.diff(L1, Psi) / Tii)
    sgn_h = sp.simplify(sp.diff(L1, h0x) / T0x)
    sgn_phie = sp.simplify(sp.diff(L1, phi_e) / J0)
    sgn_Ax = sp.simplify(sp.diff(L1, Ax) / Jx)
    # Solve radial Green's functions nabla^2 f = 4 pi S -> f(R) = -S / R (with Maxwell nabla^2 phi_e = -g_4^2 J^0 -> +g_4^2 J^0/(4 pi R)):
    G_p, g4_s, M1_s, M2_s, q1_s, q2_s, v_s, R_s = sp.symbols("G_p g4_s M1_s M2_s q1_s q2_s v_s R_s", positive=True)
    gam_s = sp.Symbol("gam_s", positive=True)
    def _F_from_chained_L1(v1, v2, gm_on, mag_on):
        T00_1, Tii_1, T0x_1 = gam_s * M1_s, gam_s * M1_s * (v1 ** 2), gam_s * M1_s * v1
        T00_2, Tii_2, T0x_2 = gam_s * M2_s, gam_s * M2_s * (v2 ** 2), gam_s * M2_s * v2
        J0_1, Jx_1 = q1_s, q1_s * v1
        J0_2, Jx_2 = q2_s, q2_s * v2
        Psi_1 = -G_p * (c_Psi_00 * T00_1) / R_s
        Phi_1 = -G_p * (c_Phi_00 * T00_1 + c_Phi_ii * Tii_1) / R_s
        h0x_1 = -G_p * gm_on * (c_h_0x * T0x_1) / R_s
        phie_1 = g4_s ** 2 * J0_1 / (4 * sp.pi * R_s)
        Ax_1 = g4_s ** 2 * mag_on * Jx_1 / (4 * sp.pi * R_s)
        L1_2 = sgn_Phi * Phi_1 * T00_2 + sgn_Psi * Psi_1 * Tii_2 + sgn_h * h0x_1 * T0x_2 + sgn_phie * phie_1 * J0_2 + sgn_Ax * Ax_1 * Jx_2
        V_int = -L1_2
        return sp.simplify(-sp.diff(V_int, R_s))

    F_N_s = G_p * M1_s * M2_s / R_s ** 2
    sub_hover = {g4_s ** 2: 4 * sp.pi * G_p * M1_s * M2_s / (q1_s * q2_s)}
    iso_null = sp.simplify(sp.Rational(1, 2) * (_F_from_chained_L1(v_s, v_s, 0, 0) - _F_from_chained_L1(v_s, -v_s, 0, 0)).subs(sub_hover))
    iso_mag = sp.simplify(sp.Rational(1, 2) * (_F_from_chained_L1(v_s, v_s, 0, 1) - _F_from_chained_L1(v_s, -v_s, 0, 1)).subs(sub_hover))
    iso_gm = sp.simplify(sp.Rational(1, 2) * (_F_from_chained_L1(v_s, v_s, 1, 0) - _F_from_chained_L1(v_s, -v_s, 1, 0)).subs(sub_hover))
    iso_all = sp.simplify(sp.Rational(1, 2) * (_F_from_chained_L1(v_s, v_s, 1, 1) - _F_from_chained_L1(v_s, -v_s, 1, 1)).subs(sub_hover))
    p4 = bool(
        iso_null == 0
        and sp.simplify(iso_mag / (F_N_s * v_s ** 2) + 1) == 0
        and sp.simplify(iso_gm / (F_N_s * gam_s ** 2 * v_s ** 2) - 4) == 0
        and sp.simplify(iso_all / (F_N_s * v_s ** 2) - (4 * gam_s ** 2 - 1)) == 0
        and sp.simplify(iso_gm / iso_mag + 4 * gam_s ** 2) == 0
    )

    # Proof 5: Exact 3D Q-ball Laue virial identity (int T^{ii} = 0) & signed Derrick scaling
    lam_d, I_t, I_g, I_u = sp.symbols("lam_d I_t I_g I_u", positive=True)
    S_lam = lam_d ** (-3) * I_t - lam_d ** (-1) * I_g - lam_d ** (-3) * I_u
    vir_eq = sp.simplify(-sp.diff(S_lam, lam_d).subs(lam_d, 1))
    E_lam = lam_d ** (-3) * I_t + lam_d ** (-1) * I_g + lam_d ** (-3) * I_u
    Tii_lam = 3 * lam_d ** (-3) * I_t - lam_d ** (-1) * I_g - 3 * lam_d ** (-3) * I_u
    fg_s = sp.Symbol("fg_s", positive=True)
    sub_der = {
        I_t: I_g * (sp.Rational(1, 2) * (1 - fg_s) / fg_s + sp.Rational(1, 6)),
        I_u: I_g * (sp.Rational(1, 2) * (1 - fg_s) / fg_s - sp.Rational(1, 6)),
    }
    rat_der_clean = sp.simplify((Tii_lam / E_lam).subs(sub_der))
    tgt_der = -(lam_d ** 2 - 1) * fg_s / ((1 - fg_s) + lam_d ** 2 * fg_s)
    p5 = bool(
        sp.simplify(vir_eq - (3 * I_t - I_g - 3 * I_u)) == 0
        and sp.simplify(rat_der_clean - tgt_der) == 0
    )

    # Proof 6: Genuine Euler-Lagrange variation of breathing scalar + spherical Yukawa ODE + central flux + exterior shell integral (R > r')!
    m_R_s, al_s, r_var, rp_s, s_var = sp.symbols("m_R_s al_s r_var rp_s s_var", positive=True)
    tr_s = sp.Symbol("tr_s", real=True)
    chi_f = sp.Function("chi_f")(z)
    L_chi = -(sp.Rational(1, 2) * sp.diff(chi_f, z) ** 2 + sp.Rational(1, 2) * m_R_s ** 2 * chi_f ** 2) / (8 * sp.pi * G_p) - al_s * chi_f * tr_s
    el_chi = sp.simplify(sp.diff(L_chi, chi_f) - sp.diff(sp.diff(L_chi, sp.diff(chi_f, z)), z))
    sol_chipp = sp.solve(el_chi, sp.diff(chi_f, z, 2))[0]
    chi_r = -2 * G_p * al_s * M1_s * sp.exp(-m_R_s * r_var) / r_var
    rad_ode = sp.simplify((1 / r_var ** 2) * sp.diff(r_var ** 2 * sp.diff(chi_r, r_var), r_var) - m_R_s ** 2 * chi_r)
    gauss_flux = sp.limit(4 * sp.pi * r_var ** 2 * sp.diff(chi_r, r_var), r_var, 0)
    F_breath = sp.simplify(-al_s * M2_s * sp.diff(chi_r, r_var).subs(r_var, R_s))
    F_breath_tgt = -2 * (al_s ** 2) * G_p * M1_s * M2_s * (1 + m_R_s * R_s) * sp.exp(-m_R_s * R_s) / (R_s ** 2)
    # Exterior spherical-shell average valid for R > r':
    shell_avg = sp.simplify(sp.integrate(sp.exp(-m_R_s * s_var), (s_var, R_s - rp_s, R_s + rp_s)) / (2 * R_s * rp_s))
    shell_tgt = (sp.sinh(m_R_s * rp_s) / (m_R_s * rp_s)) * sp.exp(-m_R_s * R_s) / R_s
    p6 = bool(
        sp.simplify(sol_chipp - (m_R_s ** 2 * chi_f + 8 * sp.pi * G_p * al_s * tr_s)) == 0
        and rad_ode == 0
        and sp.simplify(gauss_flux - 8 * sp.pi * G_p * al_s * M1_s) == 0
        and sp.simplify(F_breath - F_breath_tgt) == 0
        and sp.simplify((shell_avg - shell_tgt).rewrite(sp.exp)) == 0
    )

    # Proof 7: General symbolic parity theorem for ARBITRARY mirrored density rho_R(w) = rho_L(-w) and ARBITRARY odd mode psi_1(-w) = -psi_1(w)!
    # Uses SymPy's exact change-of-variables Integral.transform(-w_s, u_s) and chains the symbolic Integral directly into the 5D mode sum!
    w_s, u_s = sp.symbols("w_s u_s", real=True)
    L_s, m1_s = sp.symbols("L_s m1_s", positive=True)
    rho_L_fn = sp.Function("rho_L_fn")
    psi_1_fn = sp.Function("psi_1_fn")
    c1L_int = sp.Integral(rho_L_fn(w_s) * psi_1_fn(w_s), (w_s, -L_s, L_s))
    c1R_int = sp.Integral(rho_L_fn(-w_s) * psi_1_fn(w_s), (w_s, -L_s, L_s))
    # Exact change of variables u_s = -w_s on c1R_int, then apply oddness psi_1(-u) = -psi_1(u) and relabel u_s -> w_s:
    c1R_xform = c1R_int.transform(-w_s, u_s)
    c1R_odd = sp.Integral(c1R_xform.function.subs(psi_1_fn(-u_s), -psi_1_fn(u_s)), *c1R_xform.limits).transform(u_s, w_s)
    parity_zero = sp.simplify(c1R_odd + c1L_int) == 0
    # Mode sum substituting c1L_int and c1R_odd directly (zero separate dummy symbols):
    G0_R = 1 / (4 * sp.pi * R_s)
    G1_R = sp.exp(-m1_s * R_s) / (4 * sp.pi * R_s)
    g5sq_sub = g4_s ** 2 * I_gam
    V_LL = g5sq_sub * q1_s * q2_s * ((1 / I_gam) * G0_R + (c1L_int * c1L_int) * G1_R)
    V_LR = g5sq_sub * q1_s * q2_s * ((1 / I_gam) * G0_R + (c1L_int * c1R_odd) * G1_R)
    F_LL = -sp.diff(V_LL, R_s)
    F_LR = -sp.diff(V_LR, R_s)
    F_C_s = g4_s ** 2 * q1_s * q2_s / (4 * sp.pi * R_s ** 2)
    split_expr = sp.simplify((F_LL - F_LR) / (2 * F_C_s))
    split_tgt = (I_gam * c1L_int ** 2) * (1 + m1_s * R_s) * sp.exp(-m1_s * R_s)
    p7 = bool(parity_zero and sp.simplify(split_expr - split_tgt) == 0)

    # Proof 8: Direct derivation of Type-2 c_3=+1 G_eff = 3/2 G_4 from raw linearized tetrad torsion T_{c3},
    # PLUS unique solution of the 4D spatial Laplace equation (1/r^3) d_r(r^3 (C r^{-p})') = 0 -> p = 2 -> F_4D ~ 1/R^3!
    eta = sp.diag(-1, 1, 1, 1)
    c3_s = sp.Symbol("c3_s", real=True)
    e_lin = sp.diag(1 + eps * Phi_f, 1 - eps * Psi_f, 1 - eps * Psi_f, 1 - eps * Psi_f)
    T_lmn = [
        [
            [
                eta[la, la] * (sp.diff(e_lin[la, nu], coords[mu]) - sp.diff(e_lin[la, mu], coords[nu]))
                for nu in range(4)
            ]
            for mu in range(4)
        ]
        for la in range(4)
    ]
    T_q1 = sp.Integer(0)
    T_q2 = sp.Integer(0)
    for la in range(4):
        for mu in range(4):
            for nu in range(4):
                wt_t = eta[la, la] * eta[mu, mu] * eta[nu, nu]
                T_q1 += wt_t * (T_lmn[la][mu][nu] ** 2)
                T_q2 += wt_t * T_lmn[la][mu][nu] * T_lmn[nu][mu][la]
    T_vsq = sp.Integer(0)
    for mu in range(4):
        vm = sum(eta[la, la] * T_lmn[la][la][mu] for la in range(4))
        T_vsq += eta[mu, mu] * (vm ** 2)
    T_c3 = sp.Rational(1, 4) * T_q1 + sp.Rational(1, 2) * T_q2 + c3_s * T_vsq
    L_grav_c3 = sp.expand(-T_c3 / (16 * sp.pi * G_s)).coeff(eps, 2)
    L_tegr_t = L_grav_c3.subs(c3_s, -1) - Phi_f * T00_s - Psi_f * Tii_s
    L_c3pos_t = L_grav_c3.subs(c3_s, +1) - Phi_f * T00_s - Psi_f * Tii_s
    sol_tegr_t = sp.solve(
        [
            sp.diff(L_tegr_t, Phi_f) - sp.diff(sp.diff(L_tegr_t, Pp), z),
            sp.diff(L_tegr_t, Psi_f) - sp.diff(sp.diff(L_tegr_t, Sp), z),
        ],
        [Ppp, Spp],
    )
    sol_c3pos_t = sp.solve(
        [
            sp.diff(L_c3pos_t, Phi_f) - sp.diff(sp.diff(L_c3pos_t, Pp), z),
            sp.diff(L_c3pos_t, Psi_f) - sp.diff(sp.diff(L_c3pos_t, Sp), z),
        ],
        [Ppp, Spp],
    )
    g_eff_ratio_c3pos = sp.simplify(sol_c3pos_t[Ppp].subs(Tii_s, 0) / (4 * sp.pi * G_s * T00_s))
    # Uniquely solve 4D spatial radial Laplace equation (1/r^3) d_r(r^3 d_r(C r^{-p})) = 0 for p > 0!
    p_exp, C4_s, R1_s, R2_s = sp.symbols("p_exp C4_s R1_s R2_s", positive=True)
    V_pow = C4_s * (r_var ** (-p_exp))
    lap_4d_eq = sp.simplify((1 / r_var ** 3) * sp.diff(r_var ** 3 * sp.diff(V_pow, r_var), r_var))
    p_sols = sp.solve(sp.Eq(lap_4d_eq, 0), p_exp)
    V_4d_derived = V_pow.subs(p_exp, p_sols[0])
    F4_1 = -sp.diff(V_4d_derived, r_var).subs(r_var, R1_s)
    F4_2 = -sp.diff(V_4d_derived, r_var).subs(r_var, R2_s)
    p8 = bool(
        sp.simplify(sol_tegr_t[Ppp] - 4 * sp.pi * G_s * (T00_s + Tii_s)) == 0
        and sp.simplify(sol_tegr_t[Spp] - 4 * sp.pi * G_s * T00_s) == 0
        and sp.simplify(sol_c3pos_t[Ppp] - 4 * sp.pi * G_s * (sp.Rational(3, 2) * T00_s + sp.Rational(1, 2) * Tii_s)) == 0
        and sp.simplify(sol_c3pos_t[Spp] - 4 * sp.pi * G_s * (sp.Rational(1, 2) * T00_s + sp.Rational(1, 2) * Tii_s)) == 0
        and sp.simplify(g_eff_ratio_c3pos - sp.Rational(3, 2)) == 0
        and p_sols == [2]
        and sp.simplify((F4_1 / F4_2) - (R2_s / R1_s) ** 3) == 0
    )

    return {
        P42A_SYMPY_KEYS[0]: p1,
        P42A_SYMPY_KEYS[1]: p2,
        P42A_SYMPY_KEYS[2]: p3,
        P42A_SYMPY_KEYS[3]: p4,
        P42A_SYMPY_KEYS[4]: p5,
        P42A_SYMPY_KEYS[5]: p6,
        P42A_SYMPY_KEYS[6]: p7,
        P42A_SYMPY_KEYS[7]: p8,
    }


# =============================================================================
# PART 3: EXACT 3D Q-BALL SOLVER & LIVE 3+1D OPEN-SPACE COUPLED PDE ENGINE
# =============================================================================

def _solve_qball_1d(omega: float, m_breath_close: float, r_max: float = 28.0, n: int = 1201) -> Dict[str, Any]:
    """
    Solve exact global 3D relativistic Q-ball f'' + (2/r) f' + (omega^2 - (1-f^2)^2) f = 0
    (U(s) = s - s^2 + s^3/3) via pure-float RK4 shooting + global Newton polish to < 1e-12.
    """
    r = np.linspace(0.0, r_max, n, dtype=np.float64)
    h = float(r[1] - r[0])
    kap = math.sqrt(1.0 - omega * omega)

    def _shoot_sgn(f0_val: float) -> float:
        dr = 0.025
        n_s = int(round(r_max / dr))
        up0 = (1.0 - f0_val * f0_val) ** 2 - omega * omega
        fv = f0_val + up0 * f0_val * dr * dr / 6.0
        fpv = up0 * f0_val * dr / 3.0
        rv = dr
        for _ in range(1, n_s):
            def _rhs(rr: float, f_: float, fp_: float) -> Tuple[float, float]:
                ss = f_ * f_
                return fp_, -2.0 * fp_ / rr + ((1.0 - ss) ** 2 - omega * omega) * f_
            k1f, k1p = _rhs(rv, fv, fpv)
            k2f, k2p = _rhs(rv + 0.5 * dr, fv + 0.5 * dr * k1f, fpv + 0.5 * dr * k1p)
            k3f, k3p = _rhs(rv + 0.5 * dr, fv + 0.5 * dr * k2f, fpv + 0.5 * dr * k2p)
            k4f, k4p = _rhs(rv + dr, fv + dr * k3f, fpv + dr * k3p)
            fv += (dr / 6.0) * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
            fpv += (dr / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            rv += dr
            if fv < 0.0:
                return -1.0
            if fv > 2.0:
                return +1.0
        return 1.0 if fv > 0.0 else -1.0

    lo, hi = 1.10, 1.40
    s_lo = _shoot_sgn(lo)
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if _shoot_sgn(mid) * s_lo > 0.0:
            lo = mid
        else:
            hi = mid
    f0 = 0.5 * (lo + hi)

    f = np.zeros(n, dtype=np.float64)
    f[0] = f0
    up0 = (1.0 - f0 * f0) ** 2 - omega * omega
    f[1] = f0 + up0 * f0 * h * h / 6.0
    fpv = up0 * f0 * h / 3.0
    fv = f[1]
    rv = h
    cut = n
    for k in range(2, n):
        def _rhs(rr: float, f_: float, fp_: float) -> Tuple[float, float]:
            ss = f_ * f_
            return fp_, -2.0 * fp_ / rr + ((1.0 - ss) ** 2 - omega * omega) * f_
        k1f, k1p = _rhs(rv, fv, fpv)
        k2f, k2p = _rhs(rv + 0.5 * h, fv + 0.5 * h * k1f, fpv + 0.5 * h * k1p)
        k3f, k3p = _rhs(rv + 0.5 * h, fv + 0.5 * h * k2f, fpv + 0.5 * h * k2p)
        k4f, k4p = _rhs(rv + h, fv + h * k3f, fpv + h * k3p)
        fv += (h / 6.0) * (k1f + 2.0 * k2f + 2.0 * k3f + k4f)
        fpv += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        rv += h
        if fv <= 0.0 or fpv > 0.0:
            cut = k
            break
        f[k] = fv
    if cut < n:
        rc, fc = float(r[cut - 1]), float(f[cut - 1])
        f[cut:] = fc * (rc / r[cut:]) * np.exp(-kap * (r[cut:] - rc))

    c_rob = kap + 1.0 / r_max
    ode_res = 1.0
    for _ in range(12):
        s = f * f
        up = (1.0 - s) ** 2
        d_term = up - omega * omega
        dd_term = up - omega * omega - 4.0 * s * (1.0 - s)
        res = np.zeros(n, dtype=np.float64)
        res[0] = 6.0 * (f[1] - f[0]) / (h * h) - d_term[0] * f[0]
        res[1:-1] = (f[2:] - 2.0 * f[1:-1] + f[:-2]) / (h * h) + (2.0 / r[1:-1]) * (f[2:] - f[:-2]) / (2.0 * h) - d_term[1:-1] * f[1:-1]
        res[-1] = (f[-1] - f[-2]) / h + c_rob * f[-1]
        ode_res = float(np.max(np.abs(res)))
        if ode_res < 1.0e-12:
            break
        ab = np.zeros((3, n), dtype=np.float64)
        ab[1, 0] = -6.0 / (h * h) - dd_term[0]
        ab[0, 1] = 6.0 / (h * h)
        ab[2, :-2] = 1.0 / (h * h) - 1.0 / (h * r[1:-1])
        ab[1, 1:-1] = -2.0 / (h * h) - dd_term[1:-1]
        ab[0, 2:] = 1.0 / (h * h) + 1.0 / (h * r[1:-1])
        ab[2, -2] = -1.0 / h
        ab[1, -1] = 1.0 / h + c_rob
        f = f + sla.solve_banded((1, 1), ab, -res)

    fp = _d1_4th_1d(f, h, even_0=True)
    s = f * f
    U = s - s * s + (s * s * s) / 3.0
    T00 = (omega ** 2) * s + fp ** 2 + U
    Tii = 3.0 * (omega ** 2) * s - fp ** 2 - 3.0 * U
    E = 4.0 * math.pi * _int_4th(r, (r ** 2) * T00)
    vir = 4.0 * math.pi * _int_4th(r, (r ** 2) * Tii)
    Q = 4.0 * math.pi * _int_4th(r, (r ** 2) * (2.0 * omega * s))
    I_grad = 4.0 * math.pi * _int_4th(r, (r ** 2) * (fp ** 2))
    r_rms = math.sqrt(4.0 * math.pi * _int_4th(r, (r ** 4) * T00) / E)
    # Exact spherical-shell Yukawa form factors F(m) = int r^2 rho(r) (sinh(m r)/(m r)) dr / int r^2 rho(r) dr
    def _yuk_ff(rho_arr: np.ndarray, m_val: float) -> float:
        mr = m_val * r
        sh = np.where(mr > 1.0e-8, np.sinh(mr) / np.maximum(mr, 1.0e-8), 1.0 + (mr * mr) / 6.0)
        return float(_int_4th(r, (r ** 2) * rho_arr * sh) / _int_4th(r, (r ** 2) * rho_arr))

    ff_charge_close = _yuk_ff(2.0 * omega * s, P42_MKK_CLOSE)
    ff_trace_close = _yuk_ff(T00 - Tii, m_breath_close)
    return {
        "omega": float(omega),
        "f0": float(f[0]),
        "E": float(E),
        "Q": float(Q),
        "virial_over_E": float(vir / E),
        "f_grad": float(I_grad / E),
        "r_rms": float(r_rms),
        "yukawa_ff_charge_close": ff_charge_close,
        "yukawa_ff_trace_close": ff_trace_close,
        "ode_resid": float(ode_res),
        "_r": r,
        "_f": f,
        "_fp": fp,
    }


class _OpenSpace3DSolver:
    """Reusable open-space 3D Hockney-Eastwood FFT Poisson / Yukawa / 4D-unconfined solver."""

    def __init__(self, nx: int, ny: int, nz: int, h: float):
        self.nx, self.ny, self.nz, self.h = int(nx), int(ny), int(nz), float(h)
        self.px, self.py, self.pz = 2 * nx, 2 * ny, 2 * nz
        self.x = (np.arange(nx) - 0.5 * (nx - 1)) * h
        self.y = (np.arange(ny) - 0.5 * (ny - 1)) * h
        self.z = (np.arange(nz) - 0.5 * (nz - 1)) * h
        self.X, self.Y, self.Z = np.meshgrid(self.x, self.y, self.z, indexing="ij")
        self._pad = np.zeros((self.px, self.py, self.pz), dtype=np.float64)

        ix = np.fft.fftfreq(self.px) * self.px * h
        iy = np.fft.fftfreq(self.py) * self.py * h
        iz = np.fft.fftfreq(self.pz) * self.pz * h
        RX, RY, RZ = np.meshgrid(ix, iy, iz, indexing="ij")
        self._R_pad = np.sqrt(RX * RX + RY * RY + RZ * RZ)
        self._kernels: Dict[Tuple[str, float], np.ndarray] = {}
        self.K0 = self.get_kernel("coulomb", 0.0)

    def get_kernel(self, kind: str, param: float) -> np.ndarray:
        key = (kind, round(float(param), 10))
        if key in self._kernels:
            return self._kernels[key]
        R = self._R_pad
        h = self.h
        G = np.zeros_like(R)
        nz_m = R > 0.0
        if kind == "coulomb":
            G[nz_m] = 1.0 / (4.0 * math.pi * R[nz_m])
            G[0, 0, 0] = (3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi) / (4.0 * math.pi * h)
        elif kind == "yukawa":
            m = float(param)
            if m <= 0.0:
                return self.get_kernel("coulomb", 0.0)
            G[nz_m] = np.exp(-m * R[nz_m]) / (4.0 * math.pi * R[nz_m])
            req = h * ((3.0 / (4.0 * math.pi)) ** (1.0 / 3.0))
            mr = m * req
            G[0, 0, 0] = (1.0 - (1.0 + mr) * math.exp(-mr)) / (m * m * (h ** 3))
        elif kind == "unconfined_4d":
            # 4D spatial Green's function ~ 1/(4 pi r^2) scaled by R_ref = param so units match at R_ref!
            r_ref = float(param)
            G[nz_m] = r_ref / (4.0 * math.pi * (R[nz_m] ** 2))
            req = h * ((3.0 / (4.0 * math.pi)) ** (1.0 / 3.0))
            # Cell average of r_ref / (4 pi r^2) over ball of radius req: (r_ref * req) / h^3
            G[0, 0, 0] = (r_ref * req) / (h ** 3)
        else:
            raise ValueError(f"Unknown kernel kind={kind!r}")
        K_hat = np.fft.rfftn(G)
        self._kernels[key] = K_hat
        return K_hat

    def solve(self, src: np.ndarray, K_hat: np.ndarray) -> np.ndarray:
        self._pad.fill(0.0)
        self._pad[: self.nx, : self.ny, : self.nz] = src
        out = np.fft.irfftn(np.fft.rfftn(self._pad) * K_hat, s=(self.px, self.py, self.pz))
        return out[: self.nx, : self.ny, : self.nz] * (self.h ** 3)

    def d1(self, arr: np.ndarray, axis: int) -> np.ndarray:
        h = self.h
        out = np.zeros_like(arr)
        if axis == 0:
            out[2:-2, :, :] = (-arr[4:, :, :] + 8.0 * arr[3:-1, :, :] - 8.0 * arr[1:-3, :, :] + arr[:-4, :, :]) / (12.0 * h)
        elif axis == 1:
            out[:, 2:-2, :] = (-arr[:, 4:, :] + 8.0 * arr[:, 3:-1, :] - 8.0 * arr[:, 1:-3, :] + arr[:, :-4, :]) / (12.0 * h)
        else:
            out[:, :, 2:-2] = (-arr[:, :, 4:] + 8.0 * arr[:, :, 3:-1] - 8.0 * arr[:, :, 1:-3] + arr[:, :, :-4]) / (12.0 * h)
        return out

    def lap(self, arr: np.ndarray) -> np.ndarray:
        h2 = self.h * self.h
        out = np.zeros_like(arr)
        out[2:-2, :, :] += (-arr[4:, :, :] + 16.0 * arr[3:-1, :, :] - 30.0 * arr[2:-2, :, :] + 16.0 * arr[1:-3, :, :] - arr[:-4, :, :]) / (12.0 * h2)
        out[:, 2:-2, :] += (-arr[:, 4:, :] + 16.0 * arr[:, 3:-1, :] - 30.0 * arr[:, 2:-2, :] + 16.0 * arr[:, 1:-3, :] - arr[:, :-4, :]) / (12.0 * h2)
        out[:, :, 2:-2] += (-arr[:, :, 4:] + 16.0 * arr[:, :, 3:-1] - 30.0 * arr[:, :, 2:-2] + 16.0 * arr[:, :, 1:-3] - arr[:, :, :-4]) / (12.0 * h2)
        return out

    def init_boosted_defect(
        self,
        qb: Dict[str, Any],
        z0: float,
        vx: float = 0.0,
        spatial_scale: float = 1.0,
    ) -> Tuple[np.ndarray, np.ndarray]:
        gam = 1.0 / math.sqrt(1.0 - vx * vx)
        omega = float(qb["omega"])
        xp = gam * self.X
        yp = self.Y
        zp = self.Z - z0
        rp = np.sqrt(xp * xp + yp * yp + zp * zp)
        rs = spatial_scale * rp
        fv = np.interp(rs, qb["_r"], qb["_f"], right=0.0)
        fpv = spatial_scale * np.interp(rs, qb["_r"], qb["_fp"], right=0.0)
        ph = np.exp(1j * gam * omega * vx * self.X)
        inv_rp = np.where(rp > 1.0e-12, 1.0 / np.maximum(rp, 1.0e-12), 0.0)
        psi = fv * ph
        dt_psi = (-gam * vx * (xp * inv_rp) * fpv - 1j * gam * omega * fv) * ph
        return psi, dt_psi

    def compute_sources(
        self, psi: np.ndarray, dt_psi: np.ndarray, q_val: float, Ax: np.ndarray | None = None
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        dxp = self.d1(psi, 0)
        if Ax is not None and q_val != 0.0:
            dxp = dxp - 1j * q_val * Ax * psi
        dyp = self.d1(psi, 1)
        dzp = self.d1(psi, 2)
        s = np.abs(psi) ** 2
        U = s - s * s + (s * s * s) / 3.0
        dt2 = np.abs(dt_psi) ** 2
        gr2 = np.abs(dxp) ** 2 + np.abs(dyp) ** 2 + np.abs(dzp) ** 2
        T00 = dt2 + gr2 + U
        Tii = 3.0 * dt2 - gr2 - 3.0 * U
        T0x = -2.0 * np.real(np.conj(dt_psi) * dxp)
        J0 = 2.0 * q_val * np.imag(np.conj(psi) * (-dt_psi))
        Jx = 2.0 * q_val * np.imag(np.conj(psi) * dxp)
        return T00, Tii, T0x, J0, Jx

    def run_coupled_evolution(
        self,
        qb1: Dict[str, Any] | None,
        qb2: Dict[str, Any] | None,
        *,
        G4: float = P42_G4,
        g4_sq: float = 0.0,
        q1: float = 0.0,
        q2: float = 0.0,
        vx1: float = 0.0,
        vx2: float = 0.0,
        R0: float = P42_R0,
        gm_mult: float = 1.0,
        mag_mult: float = 1.0,
        gravity_mode: str = "tegr",
        em_kernel_kind: str = "coulomb",
        kk1_eff1: float = 0.0,
        kk1_eff2: float = 0.0,
        kk1_mass: float = 0.0,
        alpha_breath: float = 0.0,
        m_breath: float = 0.0,
        dynamic_breathing: bool = True,
        scale1: float = 1.0,
        scale2: float = 1.0,
        n_steps: int = P42_NSTEPS,
        dt: float = P42_DT,
        check_reversibility: bool = False,
    ) -> Dict[str, Any]:
        """
        Live 3+1D coupled self-sourced 4-stage RK4 PDE evolution of 1 or 2 relativistic scalar bodies.
        - Quasi-static weak-field potentials (Phi, Psi, h0x, phi_e, Ax, phi_kk1) are recomputed at
          every RK4 stage directly from the evolving matter state (zero external potentials, zero
          geodesic or Lorentz-force axioms).
        - When alpha_breath != 0 and dynamic_breathing=True, the breathing scalar (chi_R, pi_chi)
          is evolved LIVE as a 3+1D dynamical Klein-Gordon field in the same 4-stage RK4 integrator:
            d_t chi_R = pi_chi,   d_t pi_chi = nabla^2 chi_R - m_R^2 chi_R - 8 pi G_4 alpha (T00 - Tii).
        """
        h3 = self.h ** 3
        zeros = np.zeros((self.nx, self.ny, self.nz), dtype=np.float64)
        z_cpx = np.zeros((self.nx, self.ny, self.nz), dtype=np.complex128)
        has1 = qb1 is not None
        has2 = qb2 is not None
        has_kk1 = (kk1_eff1 != 0.0 or kk1_eff2 != 0.0) and g4_sq != 0.0
        has_br = alpha_breath != 0.0 and G4 != 0.0

        psi1, dt1 = self.init_boosted_defect(qb1, -0.5 * R0, vx1, scale1) if has1 else (z_cpx.copy(), z_cpx.copy())
        psi2, dt2 = self.init_boosted_defect(qb2, +0.5 * R0, vx2, scale2) if has2 else (z_cpx.copy(), z_cpx.copy())

        # Fixed reference scale P42_R0 (never varying R0!) for flat-4D unconfined photon kernel control
        K_em = self.get_kernel("unconfined_4d", P42_R0) if em_kernel_kind == "unconfined_4d" else self.K0
        K_kk1 = self.get_kernel("yukawa", kk1_mass) if has_kk1 else None
        K_br = self.get_kernel("yukawa", m_breath) if has_br else None

        def _get_fields_and_trace(
            p1: np.ndarray, dp1: np.ndarray, p2: np.ndarray, dp2: np.ndarray, compute_chi_eq: bool
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
            T00 = zeros.copy()
            Tii = zeros.copy()
            T0x = zeros.copy()
            J0 = zeros.copy()
            Jx = zeros.copy()
            J0_kk = zeros.copy()
            if has1:
                a, b, c, d, e = self.compute_sources(p1, dp1, q1)
                T00 += a
                Tii += b
                T0x += c
                J0 += d
                Jx += e
                if K_kk1 is not None:
                    J0_kk += kk1_eff1 * d
            if has2:
                a, b, c, d, e = self.compute_sources(p2, dp2, q2)
                T00 += a
                Tii += b
                T0x += c
                J0 += d
                Jx += e
                if K_kk1 is not None:
                    J0_kk += kk1_eff2 * d

            trace_src = T00 - Tii
            if G4 != 0.0:
                if gravity_mode == "tegr":
                    Psi = -4.0 * math.pi * G4 * self.solve(T00, self.K0)
                    Phi = -4.0 * math.pi * G4 * self.solve(T00 + Tii, self.K0)
                elif gravity_mode == "type2_c3_plus1":
                    Psi = -4.0 * math.pi * G4 * self.solve(0.5 * (T00 + Tii), self.K0)
                    Phi = -4.0 * math.pi * G4 * self.solve(1.5 * T00 + 0.5 * Tii, self.K0)
                elif gravity_mode == "ruler_only":
                    Psi = -4.0 * math.pi * G4 * self.solve(T00, self.K0)
                    Phi = zeros
                else:
                    raise ValueError(f"Unknown gravity_mode={gravity_mode!r}")
                h0x = -16.0 * math.pi * G4 * gm_mult * self.solve(T0x, self.K0) if (gm_mult != 0.0 and (vx1 != 0.0 or vx2 != 0.0)) else zeros
                chi_eq = -8.0 * math.pi * G4 * alpha_breath * self.solve(trace_src, K_br) if (K_br is not None and compute_chi_eq) else zeros
            else:
                Phi, Psi, h0x, chi_eq = zeros, zeros, zeros, zeros

            if g4_sq != 0.0 and (q1 != 0.0 or q2 != 0.0):
                phi_e = g4_sq * self.solve(J0, K_em)
                Ax = g4_sq * mag_mult * self.solve(Jx, self.K0) if (mag_mult != 0.0 and (vx1 != 0.0 or vx2 != 0.0)) else zeros
                phi_kk1 = g4_sq * self.solve(J0_kk, K_kk1) if K_kk1 is not None else zeros
            else:
                phi_e, Ax, phi_kk1 = zeros, zeros, zeros

            return Phi, Psi, h0x, phi_e, Ax, phi_kk1, chi_eq, trace_src

        Phi, Psi, h0x, phi_e, Ax, phi_kk1, chi_R, _ = _get_fields_and_trace(psi1, dt1, psi2, dt2, compute_chi_eq=True)
        chi_R_init = chi_R.copy()
        pi_chi = zeros.copy()

        def _make_pi(p: np.ndarray, dp: np.ndarray, qv: float, phi_eff: np.ndarray) -> np.ndarray:
            wt = 1.0 - Phi - 3.0 * Psi + 2.0 * alpha_breath * chi_R
            return wt * (dp + 1j * qv * phi_eff * p) - h0x * (self.d1(p, 0) - 1j * qv * Ax * p)

        phi_eff1 = phi_e + kk1_eff1 * phi_kk1
        phi_eff2 = phi_e + kk1_eff2 * phi_kk1
        pi1 = _make_pi(psi1, dt1, q1, phi_eff1) if has1 else z_cpx.copy()
        pi2 = _make_pi(psi2, dt2, q2, phi_eff2) if has2 else z_cpx.copy()

        def _rhs_one(
            p: np.ndarray,
            pi_f: np.ndarray,
            qv: float,
            Phi_: np.ndarray,
            Psi_: np.ndarray,
            h0x_: np.ndarray,
            phi_eff_: np.ndarray,
            Ax_: np.ndarray,
            chi_R_: np.ndarray,
        ) -> Tuple[np.ndarray, np.ndarray]:
            wt_ = 1.0 - Phi_ - 3.0 * Psi_ + 2.0 * alpha_breath * chi_R_
            ws_ = 1.0 + Phi_ - Psi_ + 2.0 * alpha_breath * chi_R_
            sd_ = 1.0 + Phi_ - 3.0 * Psi_ + 4.0 * alpha_breath * chi_R_
            dpx = self.d1(p, 0)
            dpy = self.d1(p, 1)
            dpz = self.d1(p, 2)
            Dx_p = dpx - 1j * qv * Ax_ * p if (qv != 0.0 and Ax_ is not zeros) else dpx
            Dt_p = (pi_f + h0x_ * Dx_p) / wt_ if (h0x_ is not zeros) else (pi_f / wt_)
            dp_dt = Dt_p - 1j * qv * phi_eff_ * p if qv != 0.0 else Dt_p
            div_ws = ws_ * self.lap(p) + self.d1(ws_, 0) * dpx + self.d1(ws_, 1) * dpy + self.d1(ws_, 2) * dpz
            if qv != 0.0 and Ax_ is not zeros:
                div_ws = div_ws - 1j * qv * (self.d1(ws_ * Ax_, 0) * p + 2.0 * ws_ * Ax_ * dpx) - (qv * qv) * ws_ * (Ax_ * Ax_) * p
            if h0x_ is not zeros:
                Dx_hDt = self.d1(h0x_ * Dt_p, 0) - (1j * qv * Ax_ * h0x_ * Dt_p if (qv != 0.0 and Ax_ is not zeros) else 0.0)
            else:
                Dx_hDt = 0.0
            s = np.abs(p) ** 2
            dpi_dt = (-1j * qv * phi_eff_ * pi_f if qv != 0.0 else 0.0) + div_ws + Dx_hDt - sd_ * ((1.0 - s) ** 2) * p
            return dp_dt, dpi_dt

        def _rhs_coupled(
            p1_: np.ndarray, pi1_: np.ndarray, p2_: np.ndarray, pi2_: np.ndarray, cR_: np.ndarray, pc_: np.ndarray
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
            # Weak-field O(eps)-accurate source evaluation using canonical pi (= D_t p + O(eps)), yielding O(eps^2) potentials.
            Ph_, Ps_, h0_, pe_, Ax_, pk_, chi_eq_, tr_src_ = _get_fields_and_trace(
                p1_, pi1_, p2_, pi2_, compute_chi_eq=(has_br and not dynamic_breathing)
            )
            chi_use = cR_ if (has_br and dynamic_breathing) else chi_eq_
            pe1_ = pe_ + kk1_eff1 * pk_
            pe2_ = pe_ + kk1_eff2 * pk_
            dp1_, di1_ = _rhs_one(p1_, pi1_, q1, Ph_, Ps_, h0_, pe1_, Ax_, chi_use) if has1 else (z_cpx, z_cpx)
            dp2_, di2_ = _rhs_one(p2_, pi2_, q2, Ph_, Ps_, h0_, pe2_, Ax_, chi_use) if has2 else (z_cpx, z_cpx)
            if has_br and dynamic_breathing:
                dcR_ = pc_.copy()
                dpc_ = self.lap(cR_) - (m_breath * m_breath) * cR_ - (8.0 * math.pi * G4 * alpha_breath) * tr_src_
                # Hold outer 2-cell stencil rim fixed at equilibrium boundary values (zero rim jump)
                dcR_[:2, :, :] = 0.0; dcR_[-2:, :, :] = 0.0; dcR_[:, :2, :] = 0.0; dcR_[:, -2:, :] = 0.0; dcR_[:, :, :2] = 0.0; dcR_[:, :, -2:] = 0.0
                dpc_[:2, :, :] = 0.0; dpc_[-2:, :, :] = 0.0; dpc_[:, :2, :] = 0.0; dpc_[:, -2:, :] = 0.0; dpc_[:, :, :2] = 0.0; dpc_[:, :, -2:] = 0.0
            else:
                dcR_, dpc_ = zeros, zeros
            return dp1_, di1_, dp2_, di2_, dcR_, dpc_

        def _measure_diag(
            p: np.ndarray,
            pi_f: np.ndarray,
            qv: float,
            Ph_: np.ndarray,
            Ps_: np.ndarray,
            h0_: np.ndarray,
            Ax_: np.ndarray,
            cR_: np.ndarray,
        ) -> Tuple[float, float, float, float, float]:
            wt_ = 1.0 - Ph_ - 3.0 * Ps_ + 2.0 * alpha_breath * cR_
            Ax_use = Ax_ if (qv != 0.0 and Ax_ is not zeros) else None
            Dx_p = self.d1(p, 0) - 1j * qv * Ax_ * p if Ax_use is not None else self.d1(p, 0)
            # Continuum U(1) gauge-covariant Dt_p & Dx_p (to 4th-order interior finite-difference accuracy in selected gauge;
            # Pz_ is canonical matter momentum in the selected gauge).
            Dt_p = (pi_f + h0_ * Dx_p) / wt_
            T00_, Tii_, _, J0_, _ = self.compute_sources(p, Dt_p, qv, Ax=Ax_use)
            M_ = float(np.sum(T00_) * h3)
            Q_ = float(np.sum(J0_) * h3)
            vir_ = float(np.sum(Tii_) * h3)
            zc_ = float(np.sum(self.Z * T00_) * h3 / max(M_, 1.0e-30))
            Pz_ = float(-2.0 * np.sum(np.real(np.conj(pi_f) * self.d1(p, 2))) * h3)
            return zc_, Pz_, M_, Q_, vir_

        z1_0, P1_0, M1_0, Q1_0, vir1_0 = _measure_diag(psi1, pi1, q1, Phi, Psi, h0x, Ax, chi_R) if has1 else (0.0, 0.0, 0.0, 0.0, 0.0)
        z2_0, P2_0, M2_0, Q2_0, vir2_0 = _measure_diag(psi2, pi2, q2, Phi, Psi, h0x, Ax, chi_R) if has2 else (0.0, 0.0, 0.0, 0.0, 0.0)
        psi1_init = psi1.copy() if check_reversibility else None
        pi1_init = pi1.copy() if check_reversibility else None
        psi2_init = psi2.copy() if (check_reversibility and has2) else None
        pi2_init = pi2.copy() if (check_reversibility and has2) else None
        max_abs_chi_R = float(np.max(np.abs(chi_R)))
        max_abs_pi_chi = 0.0

        def _advance_steps(
            p1_: np.ndarray, pi1_: np.ndarray, p2_: np.ndarray, pi2_: np.ndarray, cR_: np.ndarray, pc_: np.ndarray, n_st: int, dt_s: float
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
            m_chi = max_abs_chi_R
            m_pchi = max_abs_pi_chi
            for _ in range(n_st):
                k1p1, k1i1, k1p2, k1i2, k1c, k1pc = _rhs_coupled(p1_, pi1_, p2_, pi2_, cR_, pc_)
                k2p1, k2i1, k2p2, k2i2, k2c, k2pc = _rhs_coupled(
                    p1_ + 0.5 * dt_s * k1p1, pi1_ + 0.5 * dt_s * k1i1,
                    p2_ + 0.5 * dt_s * k1p2, pi2_ + 0.5 * dt_s * k1i2,
                    cR_ + 0.5 * dt_s * k1c, pc_ + 0.5 * dt_s * k1pc,
                )
                k3p1, k3i1, k3p2, k3i2, k3c, k3pc = _rhs_coupled(
                    p1_ + 0.5 * dt_s * k2p1, pi1_ + 0.5 * dt_s * k2i1,
                    p2_ + 0.5 * dt_s * k2p2, pi2_ + 0.5 * dt_s * k2i2,
                    cR_ + 0.5 * dt_s * k2c, pc_ + 0.5 * dt_s * k2pc,
                )
                k4p1, k4i1, k4p2, k4i2, k4c, k4pc = _rhs_coupled(
                    p1_ + dt_s * k3p1, pi1_ + dt_s * k3i1,
                    p2_ + dt_s * k3p2, pi2_ + dt_s * k3i2,
                    cR_ + dt_s * k3c, pc_ + dt_s * k3pc,
                )
                if has1:
                    p1_ = p1_ + (dt_s / 6.0) * (k1p1 + 2.0 * k2p1 + 2.0 * k3p1 + k4p1)
                    pi1_ = pi1_ + (dt_s / 6.0) * (k1i1 + 2.0 * k2i1 + 2.0 * k3i1 + k4i1)
                if has2:
                    p2_ = p2_ + (dt_s / 6.0) * (k1p2 + 2.0 * k2p2 + 2.0 * k3p2 + k4p2)
                    pi2_ = pi2_ + (dt_s / 6.0) * (k1i2 + 2.0 * k2i2 + 2.0 * k3i2 + k4i2)
                if has_br and dynamic_breathing:
                    cR_ = cR_ + (dt_s / 6.0) * (k1c + 2.0 * k2c + 2.0 * k3c + k4c)
                    pc_ = pc_ + (dt_s / 6.0) * (k1pc + 2.0 * k2pc + 2.0 * k3pc + k4pc)
                    m_chi = max(m_chi, float(np.max(np.abs(cR_))))
                    m_pchi = max(m_pchi, float(np.max(np.abs(pc_))))
            return p1_, pi1_, p2_, pi2_, cR_, pc_, m_chi, m_pchi

        psi1, pi1, psi2, pi2, chi_R, pi_chi, max_abs_chi_R, max_abs_pi_chi = _advance_steps(
            psi1, pi1, psi2, pi2, chi_R, pi_chi, n_steps, dt
        )
        Phi_f, Psi_f, h0x_f, _, Ax_f, _, chi_eq_f, _ = _get_fields_and_trace(
            psi1, pi1, psi2, pi2, compute_chi_eq=(has_br and not dynamic_breathing)
        )
        chi_R_f = chi_R if (has_br and dynamic_breathing) else chi_eq_f
        z1_f, P1_f, M1_f, Q1_f, _ = _measure_diag(psi1, pi1, q1, Phi_f, Psi_f, h0x_f, Ax_f, chi_R_f) if has1 else (0.0, 0.0, 0.0, 0.0, 0.0)
        z2_f, P2_f, M2_f, Q2_f, _ = _measure_diag(psi2, pi2, q2, Phi_f, Psi_f, h0x_f, Ax_f, chi_R_f) if has2 else (0.0, 0.0, 0.0, 0.0, 0.0)

        T_tot = float(n_steps) * dt
        F1 = (P1_f - P1_0) / T_tot
        F2 = (P2_f - P2_0) / T_tot
        a1 = 2.0 * (z1_f - z1_0) / (T_tot * T_tot)
        a2 = 2.0 * (z2_f - z2_0) / (T_tot * T_tot)
        chi_drift = (
            float(np.linalg.norm(chi_R_f - chi_R_init) / max(float(np.linalg.norm(chi_R_init)), 1.0e-30))
            if has_br else 0.0
        )

        out: Dict[str, Any] = {
            "F1": float(F1),
            "F2": float(F2),
            "a1": float(a1),
            "a2": float(a2),
            "M1_init": float(M1_0),
            "M2_init": float(M2_0),
            "M1_rel_drift": float(abs(M1_f - M1_0) / max(M1_0, 1.0e-30)) if has1 else 0.0,
            "M2_rel_drift": float(abs(M2_f - M2_0) / max(M2_0, 1.0e-30)) if has2 else 0.0,
            "Q1_init": float(Q1_0),
            "Q2_init": float(Q2_0),
            "vir1_over_M1": float(vir1_0 / max(M1_0, 1.0e-30)) if has1 else 0.0,
            "max_abs_chi_R": float(max_abs_chi_R),
            "max_abs_pi_chi": float(max_abs_pi_chi),
            "chi_R_rel_drift_vs_init": float(chi_drift),
        }

        if check_reversibility and has1 and psi1_init is not None and pi1_init is not None:
            p1_b, pi1_b, p2_b, pi2_b, cR_b, pc_b, _, _ = _advance_steps(psi1, pi1, psi2, pi2, chi_R, pi_chi, n_steps, -dt)
            rev_p1 = float(np.linalg.norm(p1_b - psi1_init) / max(float(np.linalg.norm(psi1_init)), 1.0e-30))
            rev_pi1 = float(np.linalg.norm(pi1_b - pi1_init) / max(float(np.linalg.norm(pi1_init)), 1.0e-30))
            out["time_reversibility_rel_err"] = max(rev_p1, rev_pi1)
            if has2 and psi2_init is not None and pi2_init is not None:
                rev_p2 = float(np.linalg.norm(p2_b - psi2_init) / max(float(np.linalg.norm(psi2_init)), 1.0e-30))
                rev_pi2 = float(np.linalg.norm(pi2_b - pi2_init) / max(float(np.linalg.norm(pi2_init)), 1.0e-30))
                errs = [rev_p1, rev_pi1, rev_p2, rev_pi2]
                if has_br and dynamic_breathing:
                    rev_cR = float(np.linalg.norm(cR_b - chi_R_init) / max(float(np.linalg.norm(chi_R_init)), 1.0e-30))
                    rev_pc = float(np.linalg.norm(pc_b) / max(float(np.linalg.norm(chi_R_init)), 1.0e-30))
                    errs.extend([rev_cR, rev_pc])
                out["two_body_reversibility_rel_err"] = max(errs)
        return out


# =============================================================================
# PART 4: MODULES P42A, P42B, AND P42C
# =============================================================================

def _run_p42a(cache: Dict[str, Any]) -> Dict[str, Any]:
    sym = _p42a_sympy_proofs()
    slab = _solve_arch2_subm5_warped_slab(n_half=401)
    r_m = float(slab["warped_scalar_breathing_box"]["m_R_box_over_m_gamma1"])
    m_breath_close = r_m * P42_MKK_CLOSE
    qb1 = _solve_qball_1d(P42_W1, m_breath_close)
    qb2 = _solve_qball_1d(P42_W2, m_breath_close)
    cache["slab"] = slab
    cache["qb1"] = qb1
    cache["qb2"] = qb2

    def _clean_qb(qb: Dict[str, Any]) -> Dict[str, float]:
        return {k: float(v) for k, v in qb.items() if not k.startswith("_")}

    return {
        "sympy_proofs": sym,
        "warped_subm5_slab_arch2": slab,
        "qball_defect_1": _clean_qb(qb1),
        "qball_defect_2": _clean_qb(qb2),
        "mass_ratio_M2_over_M1": float(qb2["E"] / qb1["E"]),
    }


def _run_p42b(p42a: Dict[str, Any], cache: Dict[str, Any]) -> Dict[str, Any]:
    qb1 = cache["qb1"]
    qb2 = cache["qb2"]
    slab = cache["slab"]
    kap1_L = float(slab["warped_geo3_dirac"]["kappa1_L"])
    kap1_R = float(slab["warped_geo3_dirac"]["kappa1_R"])
    kap1_mix = 0.5 * (kap1_L + kap1_R)
    r_m = float(slab["warped_scalar_breathing_box"]["m_R_box_over_m_gamma1"])
    mr_close = r_m * P42_MKK_CLOSE
    mr_macro = r_m * P42_MKK_MACRO

    solver = _OpenSpace3DSolver(P42_NX, P42_NY, P42_NZ, P42_H)
    G4 = P42_G4
    R0 = P42_R0
    R0_alt = P42_R0_ALT

    # 1. Pure 0PN gravity: T=1.60 centroid + same-horizon (T=0.80) R=14/18, dt & SAME-BOX (24x24x48) h=0.60 vs 0.50!
    g_14 = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, n_steps=P42_NSTEPS_CENTROID, dt=P42_DT)
    g_14_t08 = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, n_steps=P42_NSTEPS, dt=P42_DT)
    g_14_fine_dt = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, n_steps=2 * P42_NSTEPS, dt=0.5 * P42_DT)
    g_18 = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0_alt, n_steps=P42_NSTEPS, dt=P42_DT)
    coarse = _OpenSpace3DSolver(P42_COARSE_NX, P42_COARSE_NY, P42_COARSE_NZ, P42_COARSE_H)
    g_14_coarse_h = coarse.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, n_steps=P42_NSTEPS, dt=P42_DT)

    M1, M2 = g_14["M1_init"], g_14["M2_init"]
    F_N14 = G4 * M1 * M2 / (R0 * R0)
    F_N18 = G4 * g_18["M1_init"] * g_18["M2_init"] / (R0_alt * R0_alt)
    a1_N14 = G4 * M2 / (R0 * R0)
    a2_N14 = -G4 * M1 / (R0 * R0)

    # Single-defect self-force controls + single-body (psi1, pi1) AND 6-field coupled two-body+dynamical-breathing reversibility!
    only1 = solver.run_coupled_evolution(qb1, None, G4=G4, R0=R0, n_steps=8, dt=P42_DT, check_reversibility=True)
    only2 = solver.run_coupled_evolution(None, qb2, G4=G4, R0=R0, n_steps=8, dt=P42_DT)
    two_rev = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, R0=R0, alpha_breath=P42_ALPHA_BREATH, m_breath=mr_close,
        dynamic_breathing=True, n_steps=4, dt=P42_DT, check_reversibility=True,
    )

    # 2. Pure 3C Coulomb (like & opposite) + Exact Millikan Hover (T=1.60 centroid + same-horizon T=0.80 baseline)
    psi1_0, dt1_0 = solver.init_boosted_defect(qb1, -0.5 * R0, 0.0)
    psi2_0, dt2_0 = solver.init_boosted_defect(qb2, +0.5 * R0, 0.0)
    Q1_3d = float(np.sum(solver.compute_sources(psi1_0, dt1_0, 1.0)[3]) * (P42_H ** 3))
    Q2_3d = float(np.sum(solver.compute_sources(psi2_0, dt2_0, 1.0)[3]) * (P42_H ** 3))
    g4_sq_hover = 4.0 * math.pi * G4 * (M1 * M2) / (Q1_3d * Q2_3d)

    c_like = solver.run_coupled_evolution(qb1, qb2, G4=0.0, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0)
    c_opp = solver.run_coupled_evolution(qb1, qb2, G4=0.0, g4_sq=g4_sq_hover, q1=1.0, q2=-1.0, R0=R0)
    hover = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0, n_steps=P42_NSTEPS_CENTROID)
    hover_t08 = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0, n_steps=P42_NSTEPS)

    # 3. Live Self-Sourced Quasi-Static Gravitomagnetism vs. 3C Magnetism at Hover (TWO speeds v=0.20 & v=0.10 + BOTH nulls + per-trajectory reciprocity!)
    v = P42_V_BOOST
    gam2 = 1.0 / (1.0 - v * v)
    null_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=+v, gm_mult=0.0, mag_mult=0.0, R0=R0)
    null_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=-v, gm_mult=0.0, mag_mult=0.0, R0=R0)
    mag_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=+v, gm_mult=0.0, mag_mult=1.0, R0=R0)
    mag_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=-v, gm_mult=0.0, mag_mult=1.0, R0=R0)
    gm_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=+v, gm_mult=1.0, mag_mult=0.0, R0=R0)
    gm_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=-v, gm_mult=1.0, mag_mult=0.0, R0=R0)
    both_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=+v, gm_mult=1.0, mag_mult=1.0, R0=R0)
    both_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=-v, gm_mult=1.0, mag_mult=1.0, R0=R0)

    v_lo = P42_V_BOOST_LOW
    gam2_lo = 1.0 / (1.0 - v_lo * v_lo)
    null_lo_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=+v_lo, gm_mult=0.0, mag_mult=0.0, R0=R0)
    null_lo_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=-v_lo, gm_mult=0.0, mag_mult=0.0, R0=R0)
    mag_lo_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=+v_lo, gm_mult=0.0, mag_mult=1.0, R0=R0)
    mag_lo_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=-v_lo, gm_mult=0.0, mag_mult=1.0, R0=R0)
    gm_lo_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=+v_lo, gm_mult=1.0, mag_mult=0.0, R0=R0)
    gm_lo_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v_lo, vx2=-v_lo, gm_mult=1.0, mag_mult=0.0, R0=R0)

    iso_null_2 = 0.5 * (null_pp["F2"] - null_ap["F2"])
    iso_null_1 = -0.5 * (null_pp["F1"] - null_ap["F1"])
    iso_mag_2 = 0.5 * (mag_pp["F2"] - mag_ap["F2"])
    iso_mag_1 = -0.5 * (mag_pp["F1"] - mag_ap["F1"])
    iso_gm_2 = 0.5 * (gm_pp["F2"] - gm_ap["F2"])
    iso_gm_1 = -0.5 * (gm_pp["F1"] - gm_ap["F1"])
    iso_both_2 = 0.5 * (both_pp["F2"] - both_ap["F2"])
    iso_both_1 = -0.5 * (both_pp["F1"] - both_ap["F1"])
    iso_null_lo_2 = 0.5 * (null_lo_pp["F2"] - null_lo_ap["F2"])
    iso_null_lo_1 = -0.5 * (null_lo_pp["F1"] - null_lo_ap["F1"])
    iso_mag_lo_2 = 0.5 * (mag_lo_pp["F2"] - mag_lo_ap["F2"])
    iso_mag_lo_1 = -0.5 * (mag_lo_pp["F1"] - mag_lo_ap["F1"])
    iso_gm_lo_2 = 0.5 * (gm_lo_pp["F2"] - gm_lo_ap["F2"])
    iso_gm_lo_1 = -0.5 * (gm_lo_pp["F1"] - gm_lo_ap["F1"])

    # 4. Live 5D Bilayer Chiral Splitting (L-L, L-R, & 50/50 vectorlike suppression control) + LIVE Dynamical Klein-Gordon Breathing!
    ll_macro = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        kk1_eff1=kap1_L, kk1_eff2=kap1_L, kk1_mass=P42_MKK_MACRO,
        alpha_breath=P42_ALPHA_BREATH, m_breath=mr_macro, dynamic_breathing=True,
    )
    lr_macro = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        kk1_eff1=kap1_L, kk1_eff2=kap1_R, kk1_mass=P42_MKK_MACRO,
        alpha_breath=P42_ALPHA_BREATH, m_breath=mr_macro, dynamic_breathing=True,
    )
    ll_close = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        kk1_eff1=kap1_L, kk1_eff2=kap1_L, kk1_mass=P42_MKK_CLOSE,
        alpha_breath=P42_ALPHA_BREATH, m_breath=mr_close, dynamic_breathing=True,
    )
    lr_close = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        kk1_eff1=kap1_L, kk1_eff2=kap1_R, kk1_mass=P42_MKK_CLOSE,
        alpha_breath=P42_ALPHA_BREATH, m_breath=mr_close, dynamic_breathing=True,
    )
    mix_close = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        kk1_eff1=kap1_mix, kk1_eff2=kap1_mix, kk1_mass=P42_MKK_CLOSE,
        alpha_breath=P42_ALPHA_BREATH, m_breath=mr_close, dynamic_breathing=True,
    )
    # Exterior-shell Yukawa form-factor approximation (non-overlapping shell product, accurate to <0.5% at R=14):
    ff_q_prod = float(qb1["yukawa_ff_charge_close"]) * float(qb2["yukawa_ff_charge_close"])
    ff_tr_prod = float(qb1["yukawa_ff_trace_close"]) * float(qb2["yukawa_ff_trace_close"])
    vir_tr_factor = (1.0 - float(qb1["virial_over_E"])) * (1.0 - float(qb2["virial_over_E"]))
    kap1_split_eff = 0.5 * (kap1_L * kap1_L - kap1_L * kap1_R)
    mR_cl = P42_MKK_CLOSE * R0
    split_pred_close = float(kap1_split_eff * ff_q_prod * (1.0 + mR_cl) * math.exp(-mR_cl))
    split_live_close = float((ll_close["F2"] - lr_close["F2"]) / (2.0 * F_N14))
    split_live_macro = float((ll_macro["F2"] - lr_macro["F2"]) / (2.0 * F_N14))
    mRb_cl = mr_close * R0
    breath_pred_close = float(-2.0 * (P42_ALPHA_BREATH ** 2) * vir_tr_factor * ff_tr_prod * (1.0 + mRb_cl) * math.exp(-mRb_cl))
    breath_live_close = float((0.5 * (ll_close["F2"] + lr_close["F2"]) - hover_t08["F2"]) / F_N14)
    mix_vs_avg_diff = float((mix_close["F2"] - 0.5 * (ll_close["F2"] + lr_close["F2"])) / F_N14)

    # 5. FIVE Paired MUST-FAIL Broken Controls (Exact Same 3+1D Solver!)
    k_type2 = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, gravity_mode="type2_c3_plus1")
    ruler_eq = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, gravity_mode="ruler_only", scale1=1.0, n_steps=P42_NSTEPS_VIRIAL)
    ruler_comp = solver.run_coupled_evolution(qb1, qb2, G4=G4, R0=R0, gravity_mode="ruler_only", scale1=P42_COMPRESS_SCALE, n_steps=P42_NSTEPS_VIRIAL)
    f_grad_1 = float(qb1["f_grad"])
    derrick_pred = float(-((P42_COMPRESS_SCALE ** 2 - 1.0) * f_grad_1) / ((1.0 - f_grad_1) + (P42_COMPRESS_SCALE ** 2) * f_grad_1))
    F_N_comp = G4 * ruler_comp["M1_init"] * ruler_comp["M2_init"] / (R0 * R0)
    wgm_pp = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=+v, gm_mult=P42_WRONG_GM_MULT, mag_mult=0.0, R0=R0)
    wgm_ap = solver.run_coupled_evolution(qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, vx1=+v, vx2=-v, gm_mult=P42_WRONG_GM_MULT, mag_mult=0.0, R0=R0)
    iso_wgm_2 = 0.5 * (wgm_pp["F2"] - wgm_ap["F2"])
    u4d_14 = solver.run_coupled_evolution(qb1, qb2, G4=0.0, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0, em_kernel_kind="unconfined_4d")
    u4d_18 = solver.run_coupled_evolution(qb1, qb2, G4=0.0, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0_alt, em_kernel_kind="unconfined_4d")
    u4d_ratio = float(u4d_14["F2"] / u4d_18["F2"])
    u4d_power = float(math.log(u4d_ratio) / math.log(R0_alt / R0))
    k_massless_br = solver.run_coupled_evolution(
        qb1, qb2, G4=G4, g4_sq=g4_sq_hover, q1=1.0, q2=1.0, R0=R0,
        alpha_breath=P42_ALPHA_BREATH, m_breath=0.0, dynamic_breathing=True,
    )
    massless_inc_shift = float((k_massless_br["F2"] - hover_t08["F2"]) / F_N14)
    f1_fine_t08 = float(g_14_t08["F1"] / F_N14)
    f1_coarse_t08 = float(g_14_coarse_h["F1"] / (G4 * g_14_coarse_h["M1_init"] * g_14_coarse_h["M2_init"] / (R0 * R0)))

    return {
        "grid_params": {
            "nx": P42_NX, "ny": P42_NY, "nz": P42_NZ, "h": P42_H,
            "coarse_nx": P42_COARSE_NX, "coarse_ny": P42_COARSE_NY, "coarse_nz": P42_COARSE_NZ, "coarse_h": P42_COARSE_H,
            "dt": P42_DT, "n_steps": P42_NSTEPS, "n_steps_centroid": P42_NSTEPS_CENTROID,
            "G4_lattice": G4, "g4_sq_hover_lattice": g4_sq_hover,
            "R0": R0, "R0_alt": R0_alt, "v_boost": v, "v_boost_low": v_lo,
            "inherited_5d_kappa1_L": kap1_L, "inherited_5d_kappa1_R": kap1_R,
            "inherited_5d_mR_over_mgam1": r_m,
            "scope_note": P42_SCOPE_NOTE,
        },
        "self_force_and_reversibility": {
            "only1_F_over_FN": float(only1["F1"] / F_N14),
            "only2_F_over_FN": float(only2["F2"] / F_N14),
            "only1_time_reversibility_rel_err": float(only1["time_reversibility_rel_err"]),
            "two_body_reversibility_rel_err": float(two_rev["two_body_reversibility_rel_err"]),
            "only1_M_rel_drift": float(only1["M1_rel_drift"]),
        },
        "pure_0pn_gravity": {
            "M1_3d": float(M1),
            "M2_3d": float(M2),
            "F_N_14": float(F_N14),
            "F1_over_FN_14": float(g_14["F1"] / F_N14),
            "negF2_over_FN_14": float(-g_14["F2"] / F_N14),
            "F1_over_FN_14_t08": f1_fine_t08,
            "a1_over_a1N_14": float(g_14["a1"] / a1_N14),
            "a2_over_a2N_14": float(g_14["a2"] / a2_N14),
            "action_reaction_rel_diff": float(abs(g_14["F1"] + g_14["F2"]) / F_N14),
            "F1_over_FN_18": float(g_18["F1"] / F_N18),
            "negF2_over_FN_18": float(-g_18["F2"] / F_N18),
            "r_scaling_ratio_14_to_18": float(g_14_t08["F1"] / g_18["F1"]),
            "r_scaling_expected_sq": float((R0_alt / R0) ** 2),
            "r_scaling_eff_power": float(math.log(g_14_t08["F1"] / g_18["F1"]) / math.log(R0_alt / R0)),
            "dt_refinement_F1_over_FN": float(g_14_fine_dt["F1"] / F_N14),
            "dt_refinement_rel_diff": float(abs(g_14_t08["F1"] - g_14_fine_dt["F1"]) / abs(g_14_fine_dt["F1"])),
            "coarse_samebox_h0p60_F1_over_FN": f1_coarse_t08,
            "spatial_samebox_refinement_rel_diff": float(abs(f1_fine_t08 - f1_coarse_t08) / abs(f1_fine_t08)),
            "M1_rel_drift": float(g_14["M1_rel_drift"]),
            "M2_rel_drift": float(g_14["M2_rel_drift"]),
        },
        "coulomb_and_millikan_hover": {
            "Q1_3d": float(Q1_3d),
            "Q2_3d": float(Q2_3d),
            "coulomb_like_F2_over_FN": float(c_like["F2"] / F_N14),
            "coulomb_like_negF1_over_FN": float(-c_like["F1"] / F_N14),
            "coulomb_opp_F1_over_FN": float(c_opp["F1"] / F_N14),
            "coulomb_opp_negF2_over_FN": float(-c_opp["F2"] / F_N14),
            "hover_F1_over_FN": float(hover["F1"] / F_N14),
            "hover_F2_over_FN": float(hover["F2"] / F_N14),
            "hover_t08_F2_over_FN": float(hover_t08["F2"] / F_N14),
            "hover_a1_over_a1N": float(hover["a1"] / a1_N14),
            "hover_a2_over_a2N": float(hover["a2"] / a2_N14),
        },
        "live_gravitomag_vs_magnetism": {
            "v_boost": float(v),
            "gamma_sq": float(gam2),
            "null_iso_F2_over_FN_v2": float(iso_null_2 / (F_N14 * v * v)),
            "null_iso_F1_over_FN_v2": float(iso_null_1 / (F_N14 * v * v)),
            "mag_iso_F2_over_FN_v2": float(iso_mag_2 / (F_N14 * v * v)),
            "mag_iso_F1_over_FN_v2": float(iso_mag_1 / (F_N14 * v * v)),
            "gm_iso_F2_over_FN_gam2_v2": float(iso_gm_2 / (F_N14 * gam2 * v * v)),
            "gm_iso_F1_over_FN_gam2_v2": float(iso_gm_1 / (F_N14 * gam2 * v * v)),
            "both_iso_F2_over_FN_v2": float(iso_both_2 / (F_N14 * v * v)),
            "both_iso_F1_over_FN_v2": float(iso_both_1 / (F_N14 * v * v)),
            "both_pp_reciprocity_rel_diff": float(abs(both_pp["F1"] + both_pp["F2"]) / F_N14),
            "both_ap_reciprocity_rel_diff": float(abs(both_ap["F1"] + both_ap["F2"]) / F_N14),
            "both_expected_4gam2_minus_1": float(4.0 * gam2 - 1.0),
            "gm_over_mag_ratio": float(iso_gm_2 / iso_mag_2),
            "gm_over_mag_expected": float(-4.0 * gam2),
            "superposition_rel_err": float(abs(iso_both_2 - (iso_gm_2 + iso_mag_2)) / max(abs(iso_both_2), 1.0e-30)),
            "superposition_rel_err_F1": float(abs(iso_both_1 - (iso_gm_1 + iso_mag_1)) / max(abs(iso_both_1), 1.0e-30)),
            "v_boost_low": float(v_lo),
            "gamma_sq_low": float(gam2_lo),
            "null_low_iso_F2_over_FN_v2": float(iso_null_lo_2 / (F_N14 * v_lo * v_lo)),
            "null_low_iso_F1_over_FN_v2": float(iso_null_lo_1 / (F_N14 * v_lo * v_lo)),
            "mag_low_iso_F2_over_FN_v2": float(iso_mag_lo_2 / (F_N14 * v_lo * v_lo)),
            "mag_low_iso_F1_over_FN_v2": float(iso_mag_lo_1 / (F_N14 * v_lo * v_lo)),
            "gm_low_iso_F2_over_FN_gam2_v2": float(iso_gm_lo_2 / (F_N14 * gam2_lo * v_lo * v_lo)),
            "gm_low_iso_F1_over_FN_gam2_v2": float(iso_gm_lo_1 / (F_N14 * gam2_lo * v_lo * v_lo)),
            "gm_over_mag_ratio_low": float(iso_gm_lo_2 / iso_mag_lo_2),
            "gm_over_mag_expected_low": float(-4.0 * gam2_lo),
            "two_speed_gamma2_ratio_live": float((iso_gm_2 / iso_mag_2) / (iso_gm_lo_2 / iso_mag_lo_2)),
            "two_speed_gamma2_ratio_expected": float(gam2 / gam2_lo),
        },
        "live_5d_bilayer_kk_and_breathing": {
            "kappa1_L_from_p42a": float(kap1_L),
            "kappa1_R_from_p42a": float(kap1_R),
            "mR_over_mgam1_from_p42a": float(r_m),
            "mkk_macro": P42_MKK_MACRO,
            "mkk_close": P42_MKK_CLOSE,
            "mr_macro": float(mr_macro),
            "mr_close": float(mr_close),
            "alpha_breath": P42_ALPHA_BREATH,
            "macro_LL_F1_over_FN": float(ll_macro["F1"] / F_N14),
            "macro_LR_F1_over_FN": float(lr_macro["F1"] / F_N14),
            "macro_LL_F2_over_FN": float(ll_macro["F2"] / F_N14),
            "macro_LR_F2_over_FN": float(lr_macro["F2"] / F_N14),
            "macro_chiral_split_over_2FC": split_live_macro,
            "close_LL_F2_over_FN": float(ll_close["F2"] / F_N14),
            "close_LR_F2_over_FN": float(lr_close["F2"] / F_N14),
            "close_mix5050_F2_over_FN": float(mix_close["F2"] / F_N14),
            "close_mix5050_vs_avg_diff": mix_vs_avg_diff,
            "close_chiral_split_live": split_live_close,
            "close_chiral_split_pred": split_pred_close,
            "close_chiral_split_rel_err": float(abs(split_live_close - split_pred_close) / split_pred_close),
            "close_breathing_shift_live": breath_live_close,
            "close_breathing_shift_pred": breath_pred_close,
            "close_breathing_shift_rel_err": float(abs(breath_live_close - breath_pred_close) / abs(breath_pred_close)),
            "close_max_abs_chi_R_LL": float(ll_close["max_abs_chi_R"]),
            "close_max_abs_chi_R_LR": float(lr_close["max_abs_chi_R"]),
            "close_chi_R_rel_drift_LL": float(ll_close["chi_R_rel_drift_vs_init"]),
            "close_chi_R_rel_drift_LR": float(lr_close["chi_R_rel_drift_vs_init"]),
            "close_max_abs_pi_chi_LL": float(ll_close["max_abs_pi_chi"]),
            "close_max_abs_pi_chi_LR": float(lr_close["max_abs_pi_chi"]),
            "close_M1_rel_drift_LL": float(ll_close["M1_rel_drift"]),
            "close_M1_rel_drift_LR": float(lr_close["M1_rel_drift"]),
        },
        "controls_must_fail": {
            "kill_type2_c3_plus1": {
                "F1_over_FN": float(k_type2["F1"] / F_N14),
                "negF2_over_FN": float(-k_type2["F2"] / F_N14),
                "expected_ratio": 1.5,
                "rel_err_vs_1p5": float(abs((k_type2["F1"] / F_N14) - 1.5) / 1.5),
            },
            "kill_unrelaxed_virial": {
                "compress_scale": P42_COMPRESS_SCALE,
                "n_steps_virial": P42_NSTEPS_VIRIAL,
                "eq_ruler_only_F1_over_FN": float(ruler_eq["F1"] / F_N14),
                "comp_ruler_only_F1_over_FN": float(ruler_comp["F1"] / F_N_comp),
                "comp_vir1_over_M1": float(ruler_comp["vir1_over_M1"]),
                "derrick_pred_F1_over_FN": derrick_pred,
                "comp_rel_err_vs_derrick": float(abs((ruler_comp["F1"] / F_N_comp) - derrick_pred) / abs(derrick_pred)),
            },
            "kill_wrong_spin_gravitomag": {
                "wrong_gm_mult": P42_WRONG_GM_MULT,
                "wgm_iso_F2_over_FN_gam2_v2": float(iso_wgm_2 / (F_N14 * gam2 * v * v)),
                "wgm_over_mag_ratio": float(iso_wgm_2 / iso_mag_2),
                "wgm_over_mag_expected": float(+gam2),
                "rel_err_vs_expected": float(abs((iso_wgm_2 / iso_mag_2) - gam2) / gam2),
            },
            "kill_unconfined_4d_photon": {
                "F2_14": float(u4d_14["F2"]),
                "F2_18": float(u4d_18["F2"]),
                "ratio_14_to_18": u4d_ratio,
                "expected_cubed": float((R0_alt / R0) ** 3),
                "eff_power": u4d_power,
                "abs_err_vs_3": float(abs(u4d_power - 3.0)),
            },
            "kill_massless_breathing": {
                "alpha_breath": P42_ALPHA_BREATH,
                "m_breath": 0.0,
                "hover_F2_over_FN": float(k_massless_br["F2"] / F_N14),
                "incremental_shift_F2_over_FN": massless_inc_shift,
                "expected_shift": float(-2.0 * (P42_ALPHA_BREATH ** 2)),
                "rel_err_vs_expected": float(abs(massless_inc_shift - (-2.0 * (P42_ALPHA_BREATH ** 2))) / (2.0 * (P42_ALPHA_BREATH ** 2))),
                "chi_R_rel_drift_vs_init": float(k_massless_br["chi_R_rel_drift_vs_init"]),
            },
        },
    }


def _check_all_leaves_typed_finite(obj: Any, max_depth: int = 20) -> bool:
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth:
            return False
        if cur is None:
            return False
        if isinstance(cur, (bool, np.bool_)):
            continue
        if isinstance(cur, (int, float, np.integer, np.floating)):
            if not _is_finite_real(cur):
                return False
            continue
        if isinstance(cur, str):
            if "\x00" in cur:
                return False
            continue
        if type(cur) is list:
            for item in cur:
                stack.append((item, depth + 1))
            continue
        if type(cur) is dict:
            for k, v in cur.items():
                if type(k) is not str:
                    return False
                stack.append((v, depth + 1))
            continue
        return False
    return True


def _check_p42a(mod: Any) -> bool:
    if not _has_exact_keys(mod, ("sympy_proofs", "warped_subm5_slab_arch2", "qball_defect_1", "qball_defect_2", "mass_ratio_M2_over_M1")):
        return False
    sym = mod["sympy_proofs"]
    if not _has_exact_keys(sym, P42A_SYMPY_KEYS) or not all(sym[k] is True for k in P42A_SYMPY_KEYS):
        return False

    sl = mod["warped_subm5_slab_arch2"]
    req_sl = (
        "n_half", "kap5", "alpha_ind", "eps", "k_ads", "i_tot", "i_bulk", "i_slab_J",
        "lam_over_m5", "f_loc_target", "f_bulk_measured", "ode_resid",
        "arch_match_max_res", "outer_spectral_delta",
        "ham_rel_k2_n401", "ham_rel_k2_n201", "ham_reduction_201_to_401",
        "G4_5d_formula_in_lam_units", "warped_scalar_breathing_box",
        "warped_3c_photon", "warped_geo3_dirac",
    )
    if not _has_exact_keys(sl, req_sl) or not (_is_int(sl["n_half"]) and sl["n_half"] == 401):
        return False
    if (
        not _in_range(sl["kap5"], 1.0e-4, 1.0e-1)
        or not _in_range(sl["alpha_ind"], 1.0e-5, 1.0e-1)
        or not _in_range(sl["eps"], 3.0e-4, 5.0e-4)
        or not _in_range(sl["k_ads"], 1.0e-5, 1.0e-2)
        or not _in_range(sl["i_tot"], 100.0, 1.0e5)
        or not _in_range(sl["i_bulk"], 100.0, 1.0e5)
        or not (float(sl["i_bulk"]) < float(sl["i_tot"]))
        or not _in_range(sl["i_slab_J"], 0.985, 1.0005)
        or not _in_range(sl["lam_over_m5"], 0.05, 0.50)
        or not _close_strict_ratio(sl["f_loc_target"], ARCH2_F_LOC, 1.0e-12)
        or not _in_range(sl["f_bulk_measured"], 1.0 - ARCH2_F_LOC - 1.0e-7, 1.0 - ARCH2_F_LOC + 1.0e-7)
        or not _close_strict_ratio(sl["f_bulk_measured"], float(sl["i_bulk"]) / float(sl["i_tot"]), 1.0e-11)
        or not _in_range(sl["ode_resid"], 0.0, 1.0e-10)
        or not _in_range(sl["arch_match_max_res"], 0.0, 1.0e-8)
        or not _in_range(sl["outer_spectral_delta"], 0.0, 1.0e-6)
        or not _in_range(sl["ham_rel_k2_n401"], 0.0, 2.0e-3)
        or not _in_range(sl["ham_rel_k2_n201"], 0.0, 5.0e-2)
        or not _in_range(sl["ham_reduction_201_to_401"], 10.0, 40.0)
        or not _close_strict_ratio(sl["ham_reduction_201_to_401"], float(sl["ham_rel_k2_n201"]) / max(float(sl["ham_rel_k2_n401"]), 1.0e-30), 1.0e-9)
        or not _close_strict_ratio(sl["G4_5d_formula_in_lam_units"], 1.0 / (8.0 * math.pi * ((1.0 / float(sl["lam_over_m5"])) ** 3) * float(sl["i_tot"])), 1.0e-9)
    ):
        return False

    ph = sl["warped_3c_photon"]
    if not _has_exact_keys(ph, ("I_gamma_g5_eq_1", "I_gamma_box", "I_gamma_tail", "g4_over_g5", "m_gamma0_sq", "m_gamma1", "c_ph_warped")):
        return False
    if (
        not _in_range(ph["I_gamma_box"], 6.0, 10.0)
        or not _in_range(ph["I_gamma_tail"], 0.0, 1.0e-4)
        or not _in_range(ph["I_gamma_g5_eq_1"], 6.0, 10.0)
        or not _close_strict_ratio(ph["I_gamma_g5_eq_1"], float(ph["I_gamma_box"]) + float(ph["I_gamma_tail"]), 1.0e-12)
        or not _close_strict_ratio(ph["g4_over_g5"], 1.0 / math.sqrt(float(ph["I_gamma_g5_eq_1"])), 1.0e-11)
        or not _in_range(ph["m_gamma0_sq"], 0.0, 1.0e-8)
        or not _in_range(ph["m_gamma1"], 0.2, 0.6)
        or not _in_range(ph["c_ph_warped"], -15.0, -5.0)
    ):
        return False

    br = sl["warped_scalar_breathing_box"]
    if not _has_exact_keys(br, ("min_ev_neumann_box", "m_R_box", "m_R_box_over_m_gamma1")):
        return False
    if (
        not _in_range(br["min_ev_neumann_box"], 1.0e-4, 0.1)
        or not _close_strict_ratio(br["m_R_box"], math.sqrt(float(br["min_ev_neumann_box"])), 1.0e-12)
        or not _close_strict_ratio(br["m_R_box_over_m_gamma1"], float(br["m_R_box"]) / float(ph["m_gamma1"]), 1.0e-11)
        or not _in_range(br["m_R_box_over_m_gamma1"], 0.1, 0.6)
    ):
        return False

    dr = sl["warped_geo3_dirac"]
    req_dr = (
        "n_full", "m_D0_tunneling", "m_D1_finite_box", "q_L_over_g4", "q_R_over_g4",
        "mean_w_L", "mean_w_R", "c1_L", "c1_R", "kappa1_L", "kappa1_R",
        "kappa1_sq_L", "kappa1_sq_R", "c1_parity_rel_diff", "c_f1_warped",
    )
    if not _has_exact_keys(dr, req_dr) or not (_is_int(dr["n_full"]) and dr["n_full"] == 641):
        return False
    if (
        not _in_range(dr["m_D0_tunneling"], 1.0e-12, 1.0e-3)
        or not _in_range(dr["m_D1_finite_box"], 0.5, 5.0)
        or not _in_range(dr["q_L_over_g4"], 1.0 - 1.0e-6, 1.0 + 1.0e-6)
        or not _in_range(dr["q_R_over_g4"], 1.0 - 1.0e-6, 1.0 + 1.0e-6)
        or not _in_range(dr["mean_w_L"], -10.0, 10.0)
        or not _in_range(dr["mean_w_R"], -10.0, 10.0)
        or not _in_range(dr["c1_L"], -5.0, 5.0)
        or not _in_range(dr["c1_R"], -5.0, 5.0)
    ):
        return False
    ig = float(ph["I_gamma_g5_eq_1"])
    c1l, c1r = float(dr["c1_L"]), float(dr["c1_R"])
    if (
        float(dr["mean_w_L"]) * float(dr["mean_w_R"]) >= 0.0
        or c1l * c1r >= 0.0
        or not _close_strict_ratio(dr["kappa1_L"], math.sqrt(ig) * c1l, 1.0e-11)
        or not _close_strict_ratio(dr["kappa1_R"], math.sqrt(ig) * c1r, 1.0e-11)
        or not _close_strict_ratio(dr["kappa1_sq_L"], ig * c1l * c1l, 1.0e-11)
        or not _close_strict_ratio(dr["kappa1_sq_R"], ig * c1r * c1r, 1.0e-11)
        or not _close_strict_ratio(dr["c1_parity_rel_diff"], abs(c1l + c1r) / abs(c1l), 1.0e-9)
        or not _in_range(dr["c1_parity_rel_diff"], 0.0, 1.0e-4)
        or not _in_range(dr["c_f1_warped"], 0.5, 5.0)
    ):
        return False

    # Exact slab-match identity (R2 H2): I_slab_J == I_tot * f_loc * lam_loc^2 / (Lam/M5)^3!
    v_star_ref = _solve_njl_gap_vstar(ARCH2_N_GAP_REF)
    w_v_ref = _schwinger_W(v_star_ref * v_star_ref)
    c_eff_ref = 2.0 * ARCH2_N_Y * w_v_ref + SM_N_GAUGE * float(ph["c_ph_warped"]) + SM_N_DIRAC_EQUIV * float(dr["c_f1_warped"]) + SM_N_HIGGS_REAL
    if c_eff_ref <= 0.0:
        return False
    lam_loc_sq_ref = 96.0 * (math.pi ** 2) / c_eff_ref
    i_slab_j_exp = float(sl["i_tot"]) * ARCH2_F_LOC * lam_loc_sq_ref / (float(sl["lam_over_m5"]) ** 3)
    if not _close_strict_ratio(sl["i_slab_J"], i_slab_j_exp, 1.0e-7):
        return False

    req_qb = ("omega", "f0", "E", "Q", "virial_over_E", "f_grad", "r_rms", "yukawa_ff_charge_close", "yukawa_ff_trace_close", "ode_resid")
    qb1, qb2 = mod["qball_defect_1"], mod["qball_defect_2"]
    for qb, exp_w in ((qb1, P42_W1), (qb2, P42_W2)):
        if not _has_exact_keys(qb, req_qb):
            return False
        if (
            not _close_strict_ratio(qb["omega"], exp_w, 1.0e-12)
            or not _in_range(qb["f0"], 1.0, 1.5)
            or not _in_range(qb["E"], 50.0, 500.0)
            or not _in_range(qb["Q"], 50.0, 500.0)
            or not _in_range(qb["virial_over_E"], -1.0e-4, 1.0e-4)
            or not _in_range(qb["f_grad"], 0.05, 0.40)
            or not _in_range(qb["r_rms"], 1.5, 6.0)
            or not _in_range(qb["yukawa_ff_charge_close"], 1.0, 1.5)
            or not _in_range(qb["yukawa_ff_trace_close"], 1.0, 1.5)
            or not _in_range(qb["ode_resid"], 0.0, 1.0e-10)
        ):
            return False
        # Exact shared-quadrature Q-ball identity (R2 H2): 3 omega Q / E == 3 + vir/E - 2 f_grad!
        lhs_qb = 3.0 * float(qb["omega"]) * float(qb["Q"]) / float(qb["E"])
        rhs_qb = 3.0 + float(qb["virial_over_E"]) - 2.0 * float(qb["f_grad"])
        if not _close_strict_ratio(lhs_qb, rhs_qb, 1.0e-10):
            return False
    if not _close_strict_ratio(mod["mass_ratio_M2_over_M1"], float(qb2["E"]) / float(qb1["E"]), 1.0e-11):
        return False
    return True


def _valid_p42b_grid(gp: Any, p42a: Dict[str, Any]) -> bool:
    req_gp = (
        "nx", "ny", "nz", "h", "coarse_nx", "coarse_ny", "coarse_nz", "coarse_h",
        "dt", "n_steps", "n_steps_centroid", "G4_lattice", "g4_sq_hover_lattice",
        "R0", "R0_alt", "v_boost", "v_boost_low",
        "inherited_5d_kappa1_L", "inherited_5d_kappa1_R", "inherited_5d_mR_over_mgam1", "scope_note",
    )
    if not _has_exact_keys(gp, req_gp):
        return False
    dr_a = p42a["warped_subm5_slab_arch2"]["warped_geo3_dirac"]
    br_a = p42a["warped_subm5_slab_arch2"]["warped_scalar_breathing_box"]
    return bool(
        _is_int(gp["nx"]) and gp["nx"] == P42_NX
        and _is_int(gp["ny"]) and gp["ny"] == P42_NY
        and _is_int(gp["nz"]) and gp["nz"] == P42_NZ
        and _is_int(gp["coarse_nx"]) and gp["coarse_nx"] == P42_COARSE_NX
        and _is_int(gp["coarse_ny"]) and gp["coarse_ny"] == P42_COARSE_NY
        and _is_int(gp["coarse_nz"]) and gp["coarse_nz"] == P42_COARSE_NZ
        and _close_strict_ratio(gp["h"], P42_H, 1.0e-12)
        and _close_strict_ratio(gp["coarse_h"], P42_COARSE_H, 1.0e-12)
        and _close_strict_ratio(gp["dt"], P42_DT, 1.0e-12)
        and _is_int(gp["n_steps"]) and gp["n_steps"] == P42_NSTEPS
        and _is_int(gp["n_steps_centroid"]) and gp["n_steps_centroid"] == P42_NSTEPS_CENTROID
        and _close_strict_ratio(gp["G4_lattice"], P42_G4, 1.0e-12)
        and _in_range(gp["g4_sq_hover_lattice"], 1.0e-8, 1.0e-1)
        and _close_strict_ratio(gp["R0"], P42_R0, 1.0e-12)
        and _close_strict_ratio(gp["R0_alt"], P42_R0_ALT, 1.0e-12)
        and _close_strict_ratio(gp["v_boost"], P42_V_BOOST, 1.0e-12)
        and _close_strict_ratio(gp["v_boost_low"], P42_V_BOOST_LOW, 1.0e-12)
        and _close_strict_ratio(gp["inherited_5d_kappa1_L"], float(dr_a["kappa1_L"]), 1.0e-12)
        and _close_strict_ratio(gp["inherited_5d_kappa1_R"], float(dr_a["kappa1_R"]), 1.0e-12)
        and _close_strict_ratio(gp["inherited_5d_mR_over_mgam1"], float(br_a["m_R_box_over_m_gamma1"]), 1.0e-12)
        and gp["scope_note"] == P42_SCOPE_NOTE
    )


def _eval_block_g2_0pn(sf: Any, g0: Any, p42a: Dict[str, Any]) -> Tuple[str, str]:
    req_sf = ("only1_F_over_FN", "only2_F_over_FN", "only1_time_reversibility_rel_err", "two_body_reversibility_rel_err", "only1_M_rel_drift")
    req_g0 = (
        "M1_3d", "M2_3d", "F_N_14", "F1_over_FN_14", "negF2_over_FN_14", "F1_over_FN_14_t08",
        "a1_over_a1N_14", "a2_over_a2N_14", "action_reaction_rel_diff",
        "F1_over_FN_18", "negF2_over_FN_18", "r_scaling_ratio_14_to_18",
        "r_scaling_expected_sq", "r_scaling_eff_power",
        "dt_refinement_F1_over_FN", "dt_refinement_rel_diff",
        "coarse_samebox_h0p60_F1_over_FN", "spatial_samebox_refinement_rel_diff",
        "M1_rel_drift", "M2_rel_drift",
    )
    if not (_has_exact_keys(sf, req_sf) and _has_exact_keys(g0, req_g0)):
        return "UNTESTED_PREEMPTED", "incomplete 0PN/self-force schema"
    if not (all(_is_finite_real(sf[k]) for k in req_sf) and all(_is_finite_real(g0[k]) for k in req_g0)):
        return "UNTESTED_PREEMPTED", "non-finite 0PN/self-force leaf"
    E1_1d = float(p42a["qball_defect_1"]["E"])
    E2_1d = float(p42a["qball_defect_2"]["E"])
    if not (_close_strict_ratio(g0["M1_3d"], E1_1d, 0.01) and _close_strict_ratio(g0["M2_3d"], E2_1d, 0.01)):
        return "UNTESTED_PREEMPTED", "3D/1D mass mismatch"
    F_N14_exp = P42_G4 * float(g0["M1_3d"]) * float(g0["M2_3d"]) / (P42_R0 ** 2)
    r_sq_exp = (P42_R0_ALT / P42_R0) ** 2
    if (
        not _close_strict_ratio(g0["F_N_14"], F_N14_exp, 1.0e-11)
        or not _close_strict_ratio(g0["r_scaling_expected_sq"], r_sq_exp, 1.0e-12)
        or float(g0["r_scaling_ratio_14_to_18"]) <= 0.0
        or float(g0["dt_refinement_F1_over_FN"]) == 0.0
        or float(g0["F1_over_FN_14_t08"]) == 0.0
        or not _close_strict_ratio(g0["action_reaction_rel_diff"], abs(float(g0["F1_over_FN_14"]) - float(g0["negF2_over_FN_14"])), 1.0e-9)
        or not _close_strict_ratio(g0["r_scaling_eff_power"], math.log(float(g0["r_scaling_ratio_14_to_18"])) / math.log(P42_R0_ALT / P42_R0), 1.0e-9)
        or not _close_strict_ratio(g0["dt_refinement_rel_diff"], abs(float(g0["F1_over_FN_14_t08"]) - float(g0["dt_refinement_F1_over_FN"])) / abs(float(g0["dt_refinement_F1_over_FN"])), 1.0e-9)
        or not _close_strict_ratio(g0["spatial_samebox_refinement_rel_diff"], abs(float(g0["F1_over_FN_14_t08"]) - float(g0["coarse_samebox_h0p60_F1_over_FN"])) / abs(float(g0["F1_over_FN_14_t08"])), 1.0e-9)
        or any(float(x) < 0.0 for x in (sf["only1_time_reversibility_rel_err"], sf["two_body_reversibility_rel_err"], sf["only1_M_rel_drift"], g0["action_reaction_rel_diff"], g0["dt_refinement_rel_diff"], g0["spatial_samebox_refinement_rel_diff"], g0["M1_rel_drift"], g0["M2_rel_drift"]))
    ):
        return "UNTESTED_PREEMPTED", "inconsistent 0PN/refinement algebraic identity"
    if (
        _in_range(sf["only1_F_over_FN"], -0.005, 0.005)
        and _in_range(sf["only2_F_over_FN"], -0.005, 0.005)
        and _in_range(sf["only1_time_reversibility_rel_err"], 0.0, 1.0e-4)
        and _in_range(sf["two_body_reversibility_rel_err"], 0.0, 1.0e-4)
        and _in_range(sf["only1_M_rel_drift"], 0.0, 1.0e-3)
        and _in_range(g0["F1_over_FN_14"], 0.985, 1.015)
        and _in_range(g0["negF2_over_FN_14"], 0.985, 1.015)
        and _in_range(g0["F1_over_FN_14_t08"], 0.985, 1.015)
        and _in_range(g0["a1_over_a1N_14"], 0.95, 1.05)
        and _in_range(g0["a2_over_a2N_14"], 0.95, 1.05)
        and _in_range(g0["action_reaction_rel_diff"], 0.0, 0.005)
        and _in_range(g0["F1_over_FN_18"], 0.98, 1.02)
        and _in_range(g0["negF2_over_FN_18"], 0.98, 1.02)
        and _in_range(g0["r_scaling_eff_power"], 1.98, 2.02)
        and _in_range(g0["dt_refinement_F1_over_FN"], 0.985, 1.015)
        and _in_range(g0["dt_refinement_rel_diff"], 0.0, 0.005)
        and _in_range(g0["coarse_samebox_h0p60_F1_over_FN"], 0.96, 1.04)
        and _in_range(g0["spatial_samebox_refinement_rel_diff"], 0.0, 0.03)
        and _in_range(g0["M1_rel_drift"], 0.0, 1.0e-3)
        and _in_range(g0["M2_rel_drift"], 0.0, 1.0e-3)
    ):
        return "PASS", f"F1/FN={float(g0['F1_over_FN_14']):.4f}, p={float(g0['r_scaling_eff_power']):.4f}, a1/aN={float(g0['a1_over_a1N_14']):.3f}, rev2={float(sf['two_body_reversibility_rel_err']):.1e}"
    return "FAIL", f"0PN gravity check failed (F1/FN={float(g0['F1_over_FN_14']):.4f}, p={float(g0['r_scaling_eff_power']):.4f})"


def _eval_block_g3_coul_hover(gp: Dict[str, Any], g0: Any, cm: Any, p42a: Dict[str, Any]) -> Tuple[str, str]:
    req_cm = (
        "Q1_3d", "Q2_3d", "coulomb_like_F2_over_FN", "coulomb_like_negF1_over_FN",
        "coulomb_opp_F1_over_FN", "coulomb_opp_negF2_over_FN",
        "hover_F1_over_FN", "hover_F2_over_FN", "hover_t08_F2_over_FN", "hover_a1_over_a1N", "hover_a2_over_a2N",
    )
    if not (_has_exact_keys(cm, req_cm) and isinstance(g0, dict) and _is_finite_real(g0.get("M1_3d")) and _is_finite_real(g0.get("M2_3d"))):
        return "UNTESTED_PREEMPTED", "incomplete Coulomb/Millikan schema"
    if not all(_is_finite_real(cm[k]) for k in req_cm):
        return "UNTESTED_PREEMPTED", "non-finite Coulomb/Millikan leaf"
    if not (_close_strict_ratio(cm["Q1_3d"], float(p42a["qball_defect_1"]["Q"]), 0.01) and _close_strict_ratio(cm["Q2_3d"], float(p42a["qball_defect_2"]["Q"]), 0.01)):
        return "UNTESTED_PREEMPTED", "3D/1D charge mismatch"
    g4_sq_exp = 4.0 * math.pi * P42_G4 * (float(g0["M1_3d"]) * float(g0["M2_3d"])) / (float(cm["Q1_3d"]) * float(cm["Q2_3d"]))
    if not _close_strict_ratio(gp["g4_sq_hover_lattice"], g4_sq_exp, 1.0e-11):
        return "UNTESTED_PREEMPTED", "hover g4_sq algebraic mismatch"
    if (
        _in_range(cm["coulomb_like_F2_over_FN"], 0.985, 1.015)
        and _in_range(cm["coulomb_like_negF1_over_FN"], 0.985, 1.015)
        and _in_range(cm["coulomb_opp_F1_over_FN"], 0.985, 1.015)
        and _in_range(cm["coulomb_opp_negF2_over_FN"], 0.985, 1.015)
        and _in_range(cm["hover_F1_over_FN"], -0.015, 0.015)
        and _in_range(cm["hover_F2_over_FN"], -0.015, 0.015)
        and _in_range(cm["hover_t08_F2_over_FN"], -0.015, 0.015)
        and _in_range(cm["hover_a1_over_a1N"], -0.03, 0.03)
        and _in_range(cm["hover_a2_over_a2N"], -0.03, 0.03)
    ):
        return "PASS", f"Coul_like={float(cm['coulomb_like_F2_over_FN']):.4f}, hover_F2/FN={float(cm['hover_F2_over_FN']):+.4f}"
    return "FAIL", f"Coulomb/hover failed (cl={float(cm['coulomb_like_F2_over_FN']):.4f}, hf2={float(cm['hover_F2_over_FN']):+.4f})"


def _eval_block_g4_gm_mag(gm: Any) -> Tuple[str, str]:
    req_gm = (
        "v_boost", "gamma_sq", "null_iso_F2_over_FN_v2", "null_iso_F1_over_FN_v2",
        "mag_iso_F2_over_FN_v2", "mag_iso_F1_over_FN_v2",
        "gm_iso_F2_over_FN_gam2_v2", "gm_iso_F1_over_FN_gam2_v2",
        "both_iso_F2_over_FN_v2", "both_iso_F1_over_FN_v2",
        "both_pp_reciprocity_rel_diff", "both_ap_reciprocity_rel_diff",
        "both_expected_4gam2_minus_1", "gm_over_mag_ratio",
        "gm_over_mag_expected", "superposition_rel_err", "superposition_rel_err_F1",
        "v_boost_low", "gamma_sq_low",
        "null_low_iso_F2_over_FN_v2", "null_low_iso_F1_over_FN_v2",
        "mag_low_iso_F2_over_FN_v2", "mag_low_iso_F1_over_FN_v2",
        "gm_low_iso_F2_over_FN_gam2_v2", "gm_low_iso_F1_over_FN_gam2_v2",
        "gm_over_mag_ratio_low", "gm_over_mag_expected_low",
        "two_speed_gamma2_ratio_live", "two_speed_gamma2_ratio_expected",
    )
    if not _has_exact_keys(gm, req_gm) or not all(_is_finite_real(gm[k]) for k in req_gm):
        return "UNTESTED_PREEMPTED", "incomplete GM vs Mag schema"
    gam2_exp = 1.0 / (1.0 - P42_V_BOOST ** 2)
    gam2_lo_exp = 1.0 / (1.0 - P42_V_BOOST_LOW ** 2)
    both_exp = 4.0 * gam2_exp - 1.0
    if (
        not _close_strict_ratio(gm["v_boost"], P42_V_BOOST, 1.0e-12)
        or not _close_strict_ratio(gm["gamma_sq"], gam2_exp, 1.0e-12)
        or not _close_strict_ratio(gm["v_boost_low"], P42_V_BOOST_LOW, 1.0e-12)
        or not _close_strict_ratio(gm["gamma_sq_low"], gam2_lo_exp, 1.0e-12)
        or not _close_strict_ratio(gm["both_expected_4gam2_minus_1"], both_exp, 1.0e-12)
        or not _close_strict_ratio(gm["gm_over_mag_expected"], -4.0 * gam2_exp, 1.0e-12)
        or not _close_strict_ratio(gm["gm_over_mag_expected_low"], -4.0 * gam2_lo_exp, 1.0e-12)
        or not _close_strict_ratio(gm["two_speed_gamma2_ratio_expected"], gam2_exp / gam2_lo_exp, 1.0e-12)
        or float(gm["mag_iso_F2_over_FN_v2"]) == 0.0
        or float(gm["mag_low_iso_F2_over_FN_v2"]) == 0.0
        or float(gm["both_iso_F2_over_FN_v2"]) == 0.0
        or float(gm["both_iso_F1_over_FN_v2"]) == 0.0
        or float(gm["gm_over_mag_ratio_low"]) == 0.0
        or any(float(gm[k]) < 0.0 for k in ("both_pp_reciprocity_rel_diff", "both_ap_reciprocity_rel_diff", "superposition_rel_err", "superposition_rel_err_F1"))
    ):
        return "UNTESTED_PREEMPTED", "malformed GM vs Mag algebraic domain"
    rat_exp = (float(gm["gm_iso_F2_over_FN_gam2_v2"]) * gam2_exp) / float(gm["mag_iso_F2_over_FN_v2"])
    rat_lo_exp = (float(gm["gm_low_iso_F2_over_FN_gam2_v2"]) * gam2_lo_exp) / float(gm["mag_low_iso_F2_over_FN_v2"])
    sup2_exp = abs(float(gm["both_iso_F2_over_FN_v2"]) - (float(gm["gm_iso_F2_over_FN_gam2_v2"]) * gam2_exp + float(gm["mag_iso_F2_over_FN_v2"]))) / abs(float(gm["both_iso_F2_over_FN_v2"]))
    sup1_exp = abs(float(gm["both_iso_F1_over_FN_v2"]) - (float(gm["gm_iso_F1_over_FN_gam2_v2"]) * gam2_exp + float(gm["mag_iso_F1_over_FN_v2"]))) / abs(float(gm["both_iso_F1_over_FN_v2"]))
    if (
        not _close_strict_ratio(gm["gm_over_mag_ratio"], rat_exp, 1.0e-10)
        or not _close_strict_ratio(gm["gm_over_mag_ratio_low"], rat_lo_exp, 1.0e-10)
        or not _close_strict_ratio(gm["two_speed_gamma2_ratio_live"], rat_exp / rat_lo_exp, 1.0e-10)
        or not _close_strict_ratio(gm["superposition_rel_err"], sup2_exp, 1.0e-9)
        or not _close_strict_ratio(gm["superposition_rel_err_F1"], sup1_exp, 1.0e-9)
    ):
        return "UNTESTED_PREEMPTED", "inconsistent GM vs Mag algebraic identity"
    if (
        _in_range(gm["null_iso_F2_over_FN_v2"], -0.02, 0.02)
        and _in_range(gm["null_iso_F1_over_FN_v2"], -0.02, 0.02)
        and _in_range(gm["null_low_iso_F2_over_FN_v2"], -0.02, 0.02)
        and _in_range(gm["null_low_iso_F1_over_FN_v2"], -0.02, 0.02)
        and _in_range(gm["mag_iso_F2_over_FN_v2"], -1.03, -0.97)
        and _in_range(gm["mag_iso_F1_over_FN_v2"], -1.03, -0.97)
        and _in_range(gm["gm_iso_F2_over_FN_gam2_v2"], 3.92, 4.08)
        and _in_range(gm["gm_iso_F1_over_FN_gam2_v2"], 3.92, 4.08)
        and _in_range(gm["both_iso_F2_over_FN_v2"], both_exp * 0.97, both_exp * 1.03)
        and _in_range(gm["both_iso_F1_over_FN_v2"], both_exp * 0.97, both_exp * 1.03)
        and abs(float(gm["both_iso_F1_over_FN_v2"]) - float(gm["both_iso_F2_over_FN_v2"])) / abs(float(gm["both_iso_F2_over_FN_v2"])) < 0.01
        and _in_range(gm["both_pp_reciprocity_rel_diff"], 0.0, 0.005)
        and _in_range(gm["both_ap_reciprocity_rel_diff"], 0.0, 0.005)
        and _in_range(gm["superposition_rel_err"], 0.0, 0.01)
        and _in_range(gm["superposition_rel_err_F1"], 0.0, 0.01)
        and _in_range(gm["mag_low_iso_F2_over_FN_v2"], -1.03, -0.97)
        and _in_range(gm["mag_low_iso_F1_over_FN_v2"], -1.03, -0.97)
        and _in_range(gm["gm_low_iso_F2_over_FN_gam2_v2"], 3.92, 4.08)
        and _in_range(gm["gm_low_iso_F1_over_FN_gam2_v2"], 3.92, 4.08)
        and _in_range(gm["gm_over_mag_ratio"], -4.0 * gam2_exp * 1.03, -4.0 * gam2_exp * 0.97)
        and _in_range(gm["gm_over_mag_ratio_low"], -4.0 * gam2_lo_exp * 1.03, -4.0 * gam2_lo_exp * 0.97)
        and _in_range(gm["two_speed_gamma2_ratio_live"], (gam2_exp / gam2_lo_exp) * 0.985, (gam2_exp / gam2_lo_exp) * 1.015)
    ):
        return "PASS", f"Mag={float(gm['mag_iso_F2_over_FN_v2']):+.3f}, GM={float(gm['gm_iso_F2_over_FN_gam2_v2']):+.3f}, GM/Mag={float(gm['gm_over_mag_ratio']):+.3f} (v0.1:{float(gm['gm_over_mag_ratio_low']):+.3f})"
    return "FAIL", f"GM vs Mag check failed (Mag={float(gm['mag_iso_F2_over_FN_v2']):+.3f}, GM={float(gm['gm_iso_F2_over_FN_gam2_v2']):+.3f})"


def _eval_block_g5_bilayer(cm: Any, bl: Any, p42a: Dict[str, Any]) -> Tuple[str, str]:
    req_bl = (
        "kappa1_L_from_p42a", "kappa1_R_from_p42a", "mR_over_mgam1_from_p42a",
        "mkk_macro", "mkk_close", "mr_macro", "mr_close", "alpha_breath",
        "macro_LL_F1_over_FN", "macro_LR_F1_over_FN", "macro_LL_F2_over_FN", "macro_LR_F2_over_FN", "macro_chiral_split_over_2FC",
        "close_LL_F2_over_FN", "close_LR_F2_over_FN", "close_mix5050_F2_over_FN", "close_mix5050_vs_avg_diff",
        "close_chiral_split_live", "close_chiral_split_pred", "close_chiral_split_rel_err",
        "close_breathing_shift_live", "close_breathing_shift_pred", "close_breathing_shift_rel_err",
        "close_max_abs_chi_R_LL", "close_max_abs_chi_R_LR",
        "close_chi_R_rel_drift_LL", "close_chi_R_rel_drift_LR",
        "close_max_abs_pi_chi_LL", "close_max_abs_pi_chi_LR",
        "close_M1_rel_drift_LL", "close_M1_rel_drift_LR",
    )
    if not (_has_exact_keys(bl, req_bl) and isinstance(cm, dict) and _is_finite_real(cm.get("hover_t08_F2_over_FN"))):
        return "UNTESTED_PREEMPTED", "incomplete 5D bilayer/breathing schema"
    if not all(_is_finite_real(bl[k]) for k in req_bl):
        return "UNTESTED_PREEMPTED", "non-finite 5D bilayer/breathing leaf"
    dr_a = p42a["warped_subm5_slab_arch2"]["warped_geo3_dirac"]
    br_a = p42a["warped_subm5_slab_arch2"]["warped_scalar_breathing_box"]
    k1l_a, k1r_a = float(dr_a["kappa1_L"]), float(dr_a["kappa1_R"])
    rm_a = float(br_a["m_R_box_over_m_gamma1"])
    mr_cl_exp = rm_a * P42_MKK_CLOSE
    mr_ma_exp = rm_a * P42_MKK_MACRO
    ff_q_prod = float(p42a["qball_defect_1"]["yukawa_ff_charge_close"]) * float(p42a["qball_defect_2"]["yukawa_ff_charge_close"])
    ff_tr_prod = float(p42a["qball_defect_1"]["yukawa_ff_trace_close"]) * float(p42a["qball_defect_2"]["yukawa_ff_trace_close"])
    vir_tr_f = (1.0 - float(p42a["qball_defect_1"]["virial_over_E"])) * (1.0 - float(p42a["qball_defect_2"]["virial_over_E"]))
    kap1_split_eff = 0.5 * (k1l_a * k1l_a - k1l_a * k1r_a)
    sp_pred_exp = kap1_split_eff * ff_q_prod * (1.0 + P42_MKK_CLOSE * P42_R0) * math.exp(-P42_MKK_CLOSE * P42_R0)
    br_pred_exp = -2.0 * (P42_ALPHA_BREATH ** 2) * vir_tr_f * ff_tr_prod * (1.0 + mr_cl_exp * P42_R0) * math.exp(-mr_cl_exp * P42_R0)
    if (
        not _close_strict_ratio(bl["kappa1_L_from_p42a"], k1l_a, 1.0e-12)
        or not _close_strict_ratio(bl["kappa1_R_from_p42a"], k1r_a, 1.0e-12)
        or not _close_strict_ratio(bl["mR_over_mgam1_from_p42a"], rm_a, 1.0e-12)
        or not _close_strict_ratio(bl["mkk_macro"], P42_MKK_MACRO, 1.0e-12)
        or not _close_strict_ratio(bl["mkk_close"], P42_MKK_CLOSE, 1.0e-12)
        or not _close_strict_ratio(bl["mr_macro"], mr_ma_exp, 1.0e-11)
        or not _close_strict_ratio(bl["mr_close"], mr_cl_exp, 1.0e-11)
        or not _close_strict_ratio(bl["alpha_breath"], P42_ALPHA_BREATH, 1.0e-12)
        or not _close_strict_ratio(bl["macro_chiral_split_over_2FC"], 0.5 * (float(bl["macro_LL_F2_over_FN"]) - float(bl["macro_LR_F2_over_FN"])), 1.0e-7)
        or not _close_strict_ratio(bl["close_mix5050_vs_avg_diff"], float(bl["close_mix5050_F2_over_FN"]) - 0.5 * (float(bl["close_LL_F2_over_FN"]) + float(bl["close_LR_F2_over_FN"])), 1.0e-7)
        or not _close_strict_ratio(bl["close_chiral_split_live"], 0.5 * (float(bl["close_LL_F2_over_FN"]) - float(bl["close_LR_F2_over_FN"])), 1.0e-10)
        or not _close_strict_ratio(bl["close_chiral_split_pred"], sp_pred_exp, 1.0e-11)
        or not _close_strict_ratio(bl["close_chiral_split_rel_err"], abs(float(bl["close_chiral_split_live"]) - sp_pred_exp) / sp_pred_exp, 1.0e-9)
        or not _close_strict_ratio(bl["close_breathing_shift_live"], 0.5 * (float(bl["close_LL_F2_over_FN"]) + float(bl["close_LR_F2_over_FN"])) - float(cm["hover_t08_F2_over_FN"]), 1.0e-9)
        or not _close_strict_ratio(bl["close_breathing_shift_pred"], br_pred_exp, 1.0e-11)
        or not _close_strict_ratio(bl["close_breathing_shift_rel_err"], abs(float(bl["close_breathing_shift_live"]) - br_pred_exp) / abs(br_pred_exp), 1.0e-9)
        or any(float(bl[k]) < 0.0 for k in ("close_chiral_split_rel_err", "close_breathing_shift_rel_err", "close_max_abs_chi_R_LL", "close_max_abs_chi_R_LR", "close_chi_R_rel_drift_LL", "close_chi_R_rel_drift_LR", "close_max_abs_pi_chi_LL", "close_max_abs_pi_chi_LR", "close_M1_rel_drift_LL", "close_M1_rel_drift_LR"))
    ):
        return "UNTESTED_PREEMPTED", "inconsistent 5D bilayer/breathing identity"
    # Strictly positive dynamical KG motion (R2 H2: reject frozen-field zero-motion records!)
    if (
        _in_range(bl["macro_LL_F1_over_FN"], -0.015, 0.015)
        and _in_range(bl["macro_LR_F1_over_FN"], -0.015, 0.015)
        and _in_range(bl["macro_LL_F2_over_FN"], -0.015, 0.015)
        and _in_range(bl["macro_LR_F2_over_FN"], -0.015, 0.015)
        and _in_range(bl["macro_chiral_split_over_2FC"], -1.0e-4, 1.0e-4)
        and abs(float(bl["macro_chiral_split_over_2FC"])) / max(abs(float(bl["close_chiral_split_live"])), 1.0e-30) < 1.0e-3
        and _in_range(bl["close_LL_F2_over_FN"], -2.0, 2.0)
        and _in_range(bl["close_LR_F2_over_FN"], -2.0, 2.0)
        and _in_range(bl["close_mix5050_F2_over_FN"], -2.0, 2.0)
        and _in_range(bl["close_mix5050_vs_avg_diff"], -0.005, 0.005)
        and _in_range(bl["close_chiral_split_rel_err"], 0.0, 0.03)
        and _in_range(bl["close_breathing_shift_rel_err"], 0.0, 0.05)
        and _in_range(bl["close_max_abs_chi_R_LL"], 1.0e-8, 1.0e-2)
        and _in_range(bl["close_max_abs_chi_R_LR"], 1.0e-8, 1.0e-2)
        and _in_range(bl["close_chi_R_rel_drift_LL"], 1.0e-6, 0.05)
        and _in_range(bl["close_chi_R_rel_drift_LR"], 1.0e-6, 0.05)
        and _in_range(bl["close_max_abs_pi_chi_LL"], 1.0e-9, 1.0e-2)
        and _in_range(bl["close_max_abs_pi_chi_LR"], 1.0e-9, 1.0e-2)
        and _in_range(bl["close_M1_rel_drift_LL"], 0.0, 1.0e-3)
        and _in_range(bl["close_M1_rel_drift_LR"], 0.0, 1.0e-3)
    ):
        return "PASS", f"macro_split={float(bl['macro_chiral_split_over_2FC']):.1e}, close_split={float(bl['close_chiral_split_live']):.4f}(err={float(bl['close_chiral_split_rel_err']):.2e}), breath_err={float(bl['close_breathing_shift_rel_err']):.2e}, chi_drift={float(bl['close_chi_R_rel_drift_LL']):.2e}"
    return "FAIL", f"5D bilayer/breathing check failed (se={float(bl['close_chiral_split_rel_err']):.2e}, be={float(bl['close_breathing_shift_rel_err']):.2e}, pi={float(bl['close_max_abs_pi_chi_LL']):.1e})"


def _eval_kill_type2(kt: Any, g0: Any) -> Tuple[str, str]:
    req_k1 = ("F1_over_FN", "negF2_over_FN", "expected_ratio", "rel_err_vs_1p5")
    if not (_has_exact_keys(kt, req_k1) and all(_is_finite_real(kt[k]) for k in req_k1)):
        return "UNTESTED_PREEMPTED", "missing Type-2 c_3=+1 control"
    if not (isinstance(g0, dict) and _in_range(g0.get("F1_over_FN_14"), 0.985, 1.015)):
        return "UNTESTED_PREEMPTED", "missing paired 0PN baseline for Type-2 control"
    if (
        not _close_strict_ratio(kt["expected_ratio"], 1.5, 1.0e-12)
        or not _close_strict_ratio(kt["rel_err_vs_1p5"], abs(float(kt["F1_over_FN"]) - 1.5) / 1.5, 1.0e-9)
        or float(kt["F1_over_FN"]) <= 0.0 or float(kt["negF2_over_FN"]) <= 0.0
    ):
        return "UNTESTED_PREEMPTED", "inconsistent Type-2 c_3=+1 control"
    if _in_range(kt["F1_over_FN"], 1.47, 1.53) and _in_range(kt["negF2_over_FN"], 1.47, 1.53) and _in_range(kt["rel_err_vs_1p5"], 0.0, 0.02):
        return "FAIL", f"Type-2 c3=+1 anomalous 0PN gravity F/FN={float(kt['F1_over_FN']):.4f} (~1.5x vs 0PN={float(g0['F1_over_FN_14']):.4f})"
    return "UNTESTED_PREEMPTED", f"unexpected Type-2 ratio {float(kt['F1_over_FN']):.4f}"


def _eval_kill_virial(ku: Any, p42a: Dict[str, Any], g0: Any) -> Tuple[str, str]:
    req_k2 = ("compress_scale", "n_steps_virial", "eq_ruler_only_F1_over_FN", "comp_ruler_only_F1_over_FN", "comp_vir1_over_M1", "derrick_pred_F1_over_FN", "comp_rel_err_vs_derrick")
    if not (_has_exact_keys(ku, req_k2) and _is_int(ku["n_steps_virial"]) and ku["n_steps_virial"] == P42_NSTEPS_VIRIAL):
        return "UNTESTED_PREEMPTED", "missing unrelaxed stress control"
    if not all(_is_finite_real(ku[k]) for k in req_k2 if k != "n_steps_virial"):
        return "UNTESTED_PREEMPTED", "non-finite unrelaxed stress control"
    if not (isinstance(g0, dict) and _in_range(g0.get("F1_over_FN_14"), 0.985, 1.015)):
        return "UNTESTED_PREEMPTED", "missing paired 0PN baseline for stress control"
    fg1 = float(p42a["qball_defect_1"]["f_grad"])
    der_exp = -((P42_COMPRESS_SCALE ** 2 - 1.0) * fg1) / ((1.0 - fg1) + (P42_COMPRESS_SCALE ** 2) * fg1)
    if (
        not _close_strict_ratio(ku["compress_scale"], P42_COMPRESS_SCALE, 1.0e-12)
        or not _close_strict_ratio(ku["derrick_pred_F1_over_FN"], der_exp, 1.0e-11)
        or not _close_strict_ratio(ku["comp_rel_err_vs_derrick"], abs(float(ku["comp_ruler_only_F1_over_FN"]) - der_exp) / abs(der_exp), 1.0e-9)
    ):
        return "UNTESTED_PREEMPTED", "inconsistent unrelaxed stress control"
    if (
        _in_range(ku["eq_ruler_only_F1_over_FN"], -0.005, 0.005)
        and _in_range(ku["comp_ruler_only_F1_over_FN"], -0.50, -0.06)
        and _in_range(ku["comp_vir1_over_M1"], -0.50, -0.05)
        and _in_range(ku["comp_rel_err_vs_derrick"], 0.0, 0.10)
    ):
        return "FAIL", f"unrelaxed initial stress ruler-only force={float(ku['comp_ruler_only_F1_over_FN']):+.4f} vs eq={float(ku['eq_ruler_only_F1_over_FN']):+.4f} (Derrick={der_exp:+.4f})"
    return "UNTESTED_PREEMPTED", f"unexpected stress control (comp={float(ku['comp_ruler_only_F1_over_FN']):.4f})"


def _eval_kill_wgm(kw: Any, gm: Any) -> Tuple[str, str]:
    req_k3 = ("wrong_gm_mult", "wgm_iso_F2_over_FN_gam2_v2", "wgm_over_mag_ratio", "wgm_over_mag_expected", "rel_err_vs_expected")
    if not (_has_exact_keys(kw, req_k3) and all(_is_finite_real(kw[k]) for k in req_k3)):
        return "UNTESTED_PREEMPTED", "missing wrong-spin GM control"
    if not (isinstance(gm, dict) and _in_range(gm.get("mag_iso_F2_over_FN_v2"), -1.03, -0.97)):
        return "UNTESTED_PREEMPTED", "missing paired magnetic comparison run for wrong-spin GM control"
    gam2_exp = 1.0 / (1.0 - P42_V_BOOST ** 2)
    rat_exp = (float(kw["wgm_iso_F2_over_FN_gam2_v2"]) * gam2_exp) / float(gm["mag_iso_F2_over_FN_v2"])
    if (
        not _close_strict_ratio(kw["wrong_gm_mult"], P42_WRONG_GM_MULT, 1.0e-12)
        or not _close_strict_ratio(kw["wgm_over_mag_expected"], gam2_exp, 1.0e-12)
        or not _close_strict_ratio(kw["wgm_over_mag_ratio"], rat_exp, 1.0e-10)
        or not _close_strict_ratio(kw["rel_err_vs_expected"], abs(float(kw["wgm_over_mag_ratio"]) - gam2_exp) / gam2_exp, 1.0e-9)
    ):
        return "UNTESTED_PREEMPTED", "inconsistent wrong-spin GM control"
    if _in_range(kw["wgm_iso_F2_over_FN_gam2_v2"], -1.2, -0.8) and float(kw["wgm_over_mag_ratio"]) > 0.5 and _in_range(kw["rel_err_vs_expected"], 0.0, 0.05):
        return "FAIL", f"wrong-sign spin-1 GM gives GM/Mag={float(kw['wgm_over_mag_ratio']):+.3f} (wrong sign vs -4 gamma^2)"
    return "UNTESTED_PREEMPTED", f"unexpected wrong-spin GM ratio {float(kw['wgm_over_mag_ratio']):+.3f}"


def _eval_kill_u4d(ku4: Any, cm: Any) -> Tuple[str, str]:
    req_k4 = ("F2_14", "F2_18", "ratio_14_to_18", "expected_cubed", "eff_power", "abs_err_vs_3")
    if not (_has_exact_keys(ku4, req_k4) and all(_is_finite_real(ku4[k]) for k in req_k4)):
        return "UNTESTED_PREEMPTED", "missing flat-4D unconfined kernel control"
    if not (isinstance(cm, dict) and _in_range(cm.get("coulomb_like_F2_over_FN"), 0.985, 1.015)):
        return "UNTESTED_PREEMPTED", "missing paired 3C Coulomb baseline for flat-4D control"
    if (
        not _in_range(ku4["F2_14"], 1.0e-8, 1.0)
        or not _in_range(ku4["F2_18"], 1.0e-8, 1.0)
        or not _close_strict_ratio(ku4["ratio_14_to_18"], float(ku4["F2_14"]) / float(ku4["F2_18"]), 1.0e-10)
        or not _close_strict_ratio(ku4["expected_cubed"], (P42_R0_ALT / P42_R0) ** 3, 1.0e-12)
        or not _close_strict_ratio(ku4["eff_power"], math.log(float(ku4["ratio_14_to_18"])) / math.log(P42_R0_ALT / P42_R0), 1.0e-9)
        or not _close_strict_ratio(ku4["abs_err_vs_3"], abs(float(ku4["eff_power"]) - 3.0), 1.0e-9)
    ):
        return "UNTESTED_PREEMPTED", "inconsistent flat-4D unconfined kernel control"
    if _in_range(ku4["eff_power"], 2.85, 3.20) and _in_range(ku4["abs_err_vs_3"], 0.0, 0.20):
        return "FAIL", f"flat 4D kernel yields 1/R^{float(ku4['eff_power']):.3f} across R=14,18 (fails 3D 1/R^2)"
    return "UNTESTED_PREEMPTED", f"unexpected flat-4D power {float(ku4['eff_power']):.3f}"


def _eval_kill_massless(kmb: Any, cm: Any) -> Tuple[str, str]:
    req_k5 = ("alpha_breath", "m_breath", "hover_F2_over_FN", "incremental_shift_F2_over_FN", "expected_shift", "rel_err_vs_expected", "chi_R_rel_drift_vs_init")
    if not (_has_exact_keys(kmb, req_k5) and all(_is_finite_real(kmb[k]) for k in req_k5)):
        return "UNTESTED_PREEMPTED", "missing massless breathing control"
    if not (isinstance(cm, dict) and _in_range(cm.get("hover_t08_F2_over_FN"), -0.015, 0.015)):
        return "UNTESTED_PREEMPTED", "missing paired T=0.80 hover baseline for massless breathing control"
    sh_exp = -2.0 * (P42_ALPHA_BREATH ** 2)
    inc_exp = float(kmb["hover_F2_over_FN"]) - float(cm["hover_t08_F2_over_FN"])
    if (
        not _close_strict_ratio(kmb["alpha_breath"], P42_ALPHA_BREATH, 1.0e-12)
        or float(kmb["m_breath"]) != 0.0
        or not _close_strict_ratio(kmb["expected_shift"], sh_exp, 1.0e-12)
        or not _close_strict_ratio(kmb["incremental_shift_F2_over_FN"], inc_exp, 1.0e-9)
        or not _close_strict_ratio(kmb["rel_err_vs_expected"], abs(float(kmb["incremental_shift_F2_over_FN"]) - sh_exp) / abs(sh_exp), 1.0e-9)
    ):
        return "UNTESTED_PREEMPTED", "inconsistent massless breathing control"
    if (
        _in_range(kmb["incremental_shift_F2_over_FN"], sh_exp * 1.05, sh_exp * 0.95)
        and _in_range(kmb["rel_err_vs_expected"], 0.0, 0.05)
        and _in_range(kmb["chi_R_rel_drift_vs_init"], 1.0e-6, 0.05)
    ):
        return "FAIL", f"massless dynamical breathing scalar breaks hover by {float(kmb['incremental_shift_F2_over_FN']):+.4f} F_N (expected {sh_exp:+.3f})"
    return "UNTESTED_PREEMPTED", f"unexpected massless breathing shift {float(kmb['incremental_shift_F2_over_FN']):+.4f}"


def _derive_p42c_matrix(p42a: Any, p42b: Any) -> Dict[str, Any]:
    """
    Pure, forge-proof 7 x 5 effective-3+1D Step-3 matrix derivation.
    Validates EVERY single P42A leaf (via _check_p42a) and EVERY single P42B block leaf & paired
    baseline comparison run; deleting or corrupting any numeric leaf preempts the affected rows.
    """
    g1_ok = isinstance(p42a, dict) and _check_all_leaves_typed_finite(p42a) and _check_p42a(p42a)
    if g1_ok:
        sl = p42a["warped_subm5_slab_arch2"]
        dr = sl["warped_geo3_dirac"]
        br = sl["warped_scalar_breathing_box"]
        g1_note = f"8/8 SymPy, Lam/M5={float(sl['lam_over_m5']):.4f}, ham/k2={float(sl['ham_rel_k2_n401']):.2e}, kap1^2={float(dr['kappa1_sq_L']):.3f}, mR/mg1={float(br['m_R_box_over_m_gamma1']):.3f}"
    else:
        g1_note = "missing/invalid P42A foundational verification"

    gp = p42b.get("grid_params") if isinstance(p42b, dict) else None
    sf = p42b.get("self_force_and_reversibility") if isinstance(p42b, dict) else None
    g0 = p42b.get("pure_0pn_gravity") if isinstance(p42b, dict) else None
    cm = p42b.get("coulomb_and_millikan_hover") if isinstance(p42b, dict) else None
    gm = p42b.get("live_gravitomag_vs_magnetism") if isinstance(p42b, dict) else None
    bl = p42b.get("live_5d_bilayer_kk_and_breathing") if isinstance(p42b, dict) else None
    ct = p42b.get("controls_must_fail") if isinstance(p42b, dict) else None
    gp_ok = g1_ok and _valid_p42b_grid(gp, p42a)

    rows: List[Dict[str, Any]] = []
    for mech in P42C_MECHANISM_ORDER:
        if not g1_ok or not gp_ok:
            g1 = g2 = g3 = g4 = g5 = "UNTESTED_PREEMPTED"
            pre_msg = g1_note if not g1_ok else "missing/invalid P42B grid_params provenance"
            n1 = n2 = n3 = n4 = n5 = pre_msg
        elif mech in ("Effective_3p1D_5D_Bilayer_LL", "Effective_3p1D_5D_Bilayer_LR"):
            g1, n1 = "PASS", g1_note
            g2, n2 = _eval_block_g2_0pn(sf, g0, p42a)
            g3, n3 = _eval_block_g3_coul_hover(gp, g0, cm, p42a)
            g4, n4 = _eval_block_g4_gm_mag(gm)
            g5, n5 = _eval_block_g5_bilayer(cm, bl, p42a)
        elif mech == "Kill_Type2_Elasticity_c3_Plus1":
            g1, n1 = "PASS", g1_note
            g2, n2 = _eval_kill_type2(ct.get("kill_type2_c3_plus1") if isinstance(ct, dict) else None, g0)
            g3 = g4 = g5 = "INAPPLICABLE"
            n3 = n4 = n5 = "killed at G2 (Type-2 c3=+1)"
        elif mech == "Kill_Unrelaxed_Initial_Stress_Response":
            g1, n1 = "PASS", g1_note
            g2, n2 = _eval_kill_virial(ct.get("kill_unrelaxed_virial") if isinstance(ct, dict) else None, p42a, g0)
            g3 = g4 = g5 = "INAPPLICABLE"
            n3 = n4 = n5 = "killed at G2 (unrelaxed initial stress)"
        elif mech == "Kill_WrongSpin_Gravitomag_Control":
            g1, n1 = "PASS", g1_note
            g2, n2 = "INAPPLICABLE", "gravitomagnetic control"
            g3, n3 = "INAPPLICABLE", "gravitomagnetic control"
            g4, n4 = _eval_kill_wgm(ct.get("kill_wrong_spin_gravitomag") if isinstance(ct, dict) else None, gm)
            g5, n5 = "INAPPLICABLE", "killed at G4 (wrong-spin GM)"
        elif mech == "Kill_Flat4D_Kernel_Unconfined_Control":
            g1, n1 = "PASS", g1_note
            g2, n2 = "INAPPLICABLE", "flat-4D unconfined kernel control"
            g3, n3 = _eval_kill_u4d(ct.get("kill_unconfined_4d_photon") if isinstance(ct, dict) else None, cm)
            g4 = g5 = "INAPPLICABLE"
            n4 = n5 = "killed at G3 (flat-4D unconfined kernel)"
        elif mech == "Kill_Massless_Breathing_FifthForce":
            g1, n1 = "PASS", g1_note
            g2 = g3 = g4 = "INAPPLICABLE"
            n2 = n3 = n4 = "massless breathing control"
            g5, n5 = _eval_kill_massless(ct.get("kill_massless_breathing") if isinstance(ct, dict) else None, cm)
        else:
            raise ValueError(f"Unexpected mechanism {mech!r}")

        gates = {
            P42C_GATE_KEYS[0]: g1,
            P42C_GATE_KEYS[1]: g2,
            P42C_GATE_KEYS[2]: g3,
            P42C_GATE_KEYS[3]: g4,
            P42C_GATE_KEYS[4]: g5,
        }
        vals = list(gates.values())
        if "UNTESTED_PREEMPTED" in vals:
            status = "UNRESOLVED_PREEMPTED"
        elif "FAIL" in vals:
            status = "KILLED_SCOPED"
        else:
            status = "VIABLE_EFFECTIVE_3P1D_REDUCTION"
        rows.append({
            "mechanism": mech,
            "gates": gates,
            "overall_status": status,
            "scope_note": f"G1:{n1} | G2:{n2} | G3:{n3} | G4:{n4} | G5:{n5}",
        })

    viable = [r["mechanism"] for r in rows if r["overall_status"] == "VIABLE_EFFECTIVE_3P1D_REDUCTION"]
    killed = [r["mechanism"] for r in rows if r["overall_status"] == "KILLED_SCOPED"]
    unres = [r["mechanism"] for r in rows if r["overall_status"] == "UNRESOLVED_PREEMPTED"]
    return {
        "rows": rows,
        "n_viable": len(viable),
        "n_killed": len(killed),
        "n_unresolved": len(unres),
        "viable_mechanisms": viable,
        "killed_mechanisms": killed,
        "unresolved_mechanisms": unres,
    }


def _run_p42c(p42a: Dict[str, Any], p42b: Dict[str, Any]) -> Dict[str, Any]:
    return {"step3_dynamics_matrix": _derive_p42c_matrix(p42a, p42b)}


def _check_p42b(mod: Any, p42a: Dict[str, Any]) -> bool:
    req_b = (
        "grid_params",
        "self_force_and_reversibility",
        "pure_0pn_gravity",
        "coulomb_and_millikan_hover",
        "live_gravitomag_vs_magnetism",
        "live_5d_bilayer_kk_and_breathing",
        "controls_must_fail",
    )
    if not _has_exact_keys(mod, req_b):
        return False
    gp = mod["grid_params"]
    sf = mod["self_force_and_reversibility"]
    g0 = mod["pure_0pn_gravity"]
    cm = mod["coulomb_and_millikan_hover"]
    gm = mod["live_gravitomag_vs_magnetism"]
    bl = mod["live_5d_bilayer_kk_and_breathing"]
    ct = mod["controls_must_fail"]
    req_ct = (
        "kill_type2_c3_plus1", "kill_unrelaxed_virial", "kill_wrong_spin_gravitomag",
        "kill_unconfined_4d_photon", "kill_massless_breathing",
    )
    if not (_valid_p42b_grid(gp, p42a) and _has_exact_keys(ct, req_ct)):
        return False
    return bool(
        _eval_block_g2_0pn(sf, g0, p42a)[0] == "PASS"
        and _eval_block_g3_coul_hover(gp, g0, cm, p42a)[0] == "PASS"
        and _eval_block_g4_gm_mag(gm)[0] == "PASS"
        and _eval_block_g5_bilayer(cm, bl, p42a)[0] == "PASS"
        and _eval_kill_type2(ct["kill_type2_c3_plus1"], g0)[0] == "FAIL"
        and _eval_kill_virial(ct["kill_unrelaxed_virial"], p42a, g0)[0] == "FAIL"
        and _eval_kill_wgm(ct["kill_wrong_spin_gravitomag"], gm)[0] == "FAIL"
        and _eval_kill_u4d(ct["kill_unconfined_4d_photon"], cm)[0] == "FAIL"
        and _eval_kill_massless(ct["kill_massless_breathing"], cm)[0] == "FAIL"
    )


def _check_p42c(mod: Any, p42a: Dict[str, Any], p42b: Dict[str, Any]) -> bool:
    """Verify exact matrix derivation AND expected regression roles (2 viable effective-3+1D, 5 scoped kills, 0 unresolved)."""
    if not _has_exact_keys(mod, ("step3_dynamics_matrix",)):
        return False
    mat = mod["step3_dynamics_matrix"]
    if not _has_exact_keys(mat, ("rows", "n_viable", "n_killed", "n_unresolved", "viable_mechanisms", "killed_mechanisms", "unresolved_mechanisms")):
        return False
    if not (_is_int(mat["n_viable"]) and _is_int(mat["n_killed"]) and _is_int(mat["n_unresolved"])):
        return False
    re_mat = _derive_p42c_matrix(p42a, p42b)
    if mat != re_mat:
        return False
    if mat["n_viable"] != 2 or mat["n_killed"] != 5 or mat["n_unresolved"] != 0:
        return False
    for row in mat["rows"]:
        mech = row["mechanism"]
        if row["overall_status"] != P42C_EXPECTED_ROLES[mech]:
            return False
        for gk in P42C_GATE_KEYS:
            if row["gates"][gk] not in P42C_ALLOWED_CELLS:
                return False
    return True


def validate_results(payload: Any, verify_digest: bool = True) -> Tuple[bool, int, int]:
    try:
        if not _has_exact_keys(payload, ("schema_version", "script_sha256", "payload_sha256", "runtime_s", "modules")):
            return False, 0, 3
        if payload["schema_version"] != SCHEMA_VERSION:
            return False, 0, 3
        if not (_is_hex64(payload["script_sha256"]) and _is_hex64(payload["payload_sha256"])):
            return False, 0, 3
        if not _in_range(payload["runtime_s"], 0.0, 1.0e7):
            return False, 0, 3
        if not _check_all_leaves_typed_finite(payload):
            return False, 0, 3
        mods = payload["modules"]
        if not _has_exact_keys(mods, ("P42A", "P42B", "P42C")):
            return False, 0, 3
        p_a = _check_p42a(mods["P42A"])
        p_b = p_a and _check_p42b(mods["P42B"], mods["P42A"])
        p_c = p_b and _check_p42c(mods["P42C"], mods["P42A"], mods["P42B"])
        passed = int(p_a) + int(p_b) + int(p_c)
        digest_ok = True
        if verify_digest:
            digest_ok = (
                payload["script_sha256"] == compute_script_sha256()
                and payload["payload_sha256"] == compute_payload_sha256(payload)
            )
        return bool(p_a and p_b and p_c and digest_ok), passed, 3
    except Exception:
        return False, 0, 3


def format_stdout(payload: Any, verify_digest: bool = True) -> str:
    ok, passed, total = validate_results(payload, verify_digest=verify_digest)
    lines: List[str] = []
    if not ok:
        lines.append("[INVALID PAYLOAD - VALIDATION FAILED]")
    lines.extend([
        "========================================================================",
        "PROBE 42 (STEP 3 — EFFECTIVE 3+1D REDUCTION, v3): LIVE SELF-SOURCED",
        "   COUPLED TWO-BODY PDE FROM THE UNIFIED 5D WARPED CW SLAB ACTION",
        "========================================================================",
    ])
    if not isinstance(payload, dict) or not isinstance(payload.get("modules"), dict):
        lines.append(f"MODULES_PASSED: {passed}/{total}")
        lines.append(f"RUN_VALID: {ok}")
        return "\n".join(lines) + "\n"

    mods = payload["modules"]
    p42a = mods.get("P42A") if isinstance(mods.get("P42A"), dict) else {}
    p42b = mods.get("P42B") if isinstance(mods.get("P42B"), dict) else {}
    p42c = mods.get("P42C") if isinstance(mods.get("P42C"), dict) else {}

    def _sfmt(v: Any, fmt: str = ".6g") -> str:
        return format(float(v), fmt) if _is_finite_real(v) else "INVALID"

    def _sint(v: Any) -> str:
        return str(v) if (_is_int(v) and abs(v) <= 10 ** 18) else "INVALID"

    def _sstr(v: Any, max_len: int = 128) -> str:
        return v[:max_len] if isinstance(v, str) else "INVALID"

    sym = p42a.get("sympy_proofs") if isinstance(p42a.get("sympy_proofs"), dict) else {}
    n_sym = sum(1 for v in sym.values() if v is True)
    sl = p42a.get("warped_subm5_slab_arch2") if isinstance(p42a.get("warped_subm5_slab_arch2"), dict) else {}
    ph = sl.get("warped_3c_photon") if isinstance(sl.get("warped_3c_photon"), dict) else {}
    dr = sl.get("warped_geo3_dirac") if isinstance(sl.get("warped_geo3_dirac"), dict) else {}
    br = sl.get("warped_scalar_breathing_box") if isinstance(sl.get("warped_scalar_breathing_box"), dict) else {}
    lines.append(
        f"[P42A] SymPy={n_sym}/{len(sym)} | Arch2 Slab Lam/M5={_sfmt(sl.get('lam_over_m5'), '.4f')}, "
        f"ham/k^2={_sfmt(sl.get('ham_rel_k2_n401'), '.2e')} (x{_sfmt(sl.get('ham_reduction_201_to_401'), '.1f')}) | "
        f"I_gamma={_sfmt(ph.get('I_gamma_g5_eq_1'), '.4f')}, mR/mg1={_sfmt(br.get('m_R_box_over_m_gamma1'), '.4f')}, "
        f"kap1_L={_sfmt(dr.get('kappa1_L'), '+.4f')}, kap1_R={_sfmt(dr.get('kappa1_R'), '+.4f')}"
    )

    sf = p42b.get("self_force_and_reversibility") if isinstance(p42b.get("self_force_and_reversibility"), dict) else {}
    g0 = p42b.get("pure_0pn_gravity") if isinstance(p42b.get("pure_0pn_gravity"), dict) else {}
    cm = p42b.get("coulomb_and_millikan_hover") if isinstance(p42b.get("coulomb_and_millikan_hover"), dict) else {}
    gm = p42b.get("live_gravitomag_vs_magnetism") if isinstance(p42b.get("live_gravitomag_vs_magnetism"), dict) else {}
    bl = p42b.get("live_5d_bilayer_kk_and_breathing") if isinstance(p42b.get("live_5d_bilayer_kk_and_breathing"), dict) else {}
    ct = p42b.get("controls_must_fail") if isinstance(p42b.get("controls_must_fail"), dict) else {}
    lines.append("[P42B] Live Self-Sourced 3+1D Coupled Scalar-Body PDE (48x48x96, Open-Space FFT + Dynamical KG chi_R):")
    lines.append(
        f"  0PN Gravity: F1/FN={_sfmt(g0.get('F1_over_FN_14'), '.4f')}, -F2/FN={_sfmt(g0.get('negF2_over_FN_14'), '.4f')}, "
        f"a1/aN={_sfmt(g0.get('a1_over_a1N_14'), '.4f')}, p_R={_sfmt(g0.get('r_scaling_eff_power'), '.4f')} | "
        f"dt_diff={_sfmt(g0.get('dt_refinement_rel_diff'), '.2e')}, samebox_h_diff={_sfmt(g0.get('spatial_samebox_refinement_rel_diff'), '.2e')}, "
        f"rev6={_sfmt(sf.get('two_body_reversibility_rel_err'), '.2e')}"
    )
    lines.append(
        f"  3C Coulomb & Millikan Hover: like={_sfmt(cm.get('coulomb_like_F2_over_FN'), '.4f')}, "
        f"opp={_sfmt(cm.get('coulomb_opp_F1_over_FN'), '.4f')} | "
        f"Hover F1/FN={_sfmt(cm.get('hover_F1_over_FN'), '+.4f')}, F2/FN={_sfmt(cm.get('hover_F2_over_FN'), '+.4f')}, "
        f"a1/aN={_sfmt(cm.get('hover_a1_over_a1N'), '+.4f')}"
    )
    lines.append(
        f"  Live GM vs 3C Mag (pp-ap): v=0.20 Mag={_sfmt(gm.get('mag_iso_F2_over_FN_v2'), '+.4f')}, "
        f"GM={_sfmt(gm.get('gm_iso_F2_over_FN_gam2_v2'), '+.4f')}, GM/Mag={_sfmt(gm.get('gm_over_mag_ratio'), '+.4f')} "
        f"({_sfmt(gm.get('gm_over_mag_expected'), '+.4f')}) | v=0.10 GM/Mag={_sfmt(gm.get('gm_over_mag_ratio_low'), '+.4f')} | "
        f"null={_sfmt(gm.get('null_iso_F2_over_FN_v2'), '+.2e')}, recip_pp={_sfmt(gm.get('both_pp_reciprocity_rel_diff'), '.2e')}"
    )
    lines.append(
        f"  5D Bilayer & Dyn KG Breathing: macro_split={_sfmt(bl.get('macro_chiral_split_over_2FC'), '.2e')} | "
        f"close_split={_sfmt(bl.get('close_chiral_split_live'), '.4f')} vs {_sfmt(bl.get('close_chiral_split_pred'), '.4f')} "
        f"(err={_sfmt(bl.get('close_chiral_split_rel_err'), '.2e')}), mix5050_diff={_sfmt(bl.get('close_mix5050_vs_avg_diff'), '+.2e')} | "
        f"breath={_sfmt(bl.get('close_breathing_shift_live'), '+.4f')} vs {_sfmt(bl.get('close_breathing_shift_pred'), '+.4f')} "
        f"(chi_drift={_sfmt(bl.get('close_chi_R_rel_drift_LL'), '.2e')})"
    )
    k1 = ct.get("kill_type2_c3_plus1") if isinstance(ct.get("kill_type2_c3_plus1"), dict) else {}
    k2 = ct.get("kill_unrelaxed_virial") if isinstance(ct.get("kill_unrelaxed_virial"), dict) else {}
    k3 = ct.get("kill_wrong_spin_gravitomag") if isinstance(ct.get("kill_wrong_spin_gravitomag"), dict) else {}
    k4 = ct.get("kill_unconfined_4d_photon") if isinstance(ct.get("kill_unconfined_4d_photon"), dict) else {}
    k5 = ct.get("kill_massless_breathing") if isinstance(ct.get("kill_massless_breathing"), dict) else {}
    lines.append(
        f"  Controls (MUST-FAIL): Type2={_sfmt(k1.get('F1_over_FN'), '.4f')}x | "
        f"Stress_comp={_sfmt(k2.get('comp_ruler_only_F1_over_FN'), '+.4f')} (eq={_sfmt(k2.get('eq_ruler_only_F1_over_FN'), '+.4f')}) | "
        f"WrongGM/Mag={_sfmt(k3.get('wgm_over_mag_ratio'), '+.3f')} | "
        f"Flat4D p={_sfmt(k4.get('eff_power'), '.3f')} | "
        f"MasslessBreath={_sfmt(k5.get('incremental_shift_F2_over_FN'), '+.4f')}"
    )

    mat = p42c.get("step3_dynamics_matrix") if isinstance(p42c.get("step3_dynamics_matrix"), dict) else {}
    lines.append(
        f"[P42C] Matrix: viable={_sint(mat.get('n_viable'))}, killed={_sint(mat.get('n_killed'))}, unresolved={_sint(mat.get('n_unresolved'))}"
    )
    rows = mat.get("rows") if isinstance(mat.get("rows"), list) else []
    for row in rows:
        if isinstance(row, dict):
            lines.append(f"  - {_sstr(row.get('mechanism'))}: {_sstr(row.get('overall_status'))}")

    lines.append(f"SCRIPT_SHA256: {_sstr(payload.get('script_sha256'))}")
    lines.append(f"PAYLOAD_SHA256: {_sstr(payload.get('payload_sha256'))}")
    lines.append(f"MODULES_PASSED: {passed}/{total}")
    lines.append(f"RUN_VALID: {ok}")
    return "\n".join(lines) + "\n"


def _atomic_write_text(dest: pathlib.Path, content: str) -> None:
    tmp = dest.with_name(f".{dest.name}.tmp.{os.getpid()}")
    tmp.write_text(content, encoding="utf-8")
    os.replace(tmp, dest)


def main() -> int:
    t0 = time.monotonic()
    cache: Dict[str, Any] = {}
    p42a = _run_p42a(cache)
    p42b = _run_p42b(p42a, cache)
    p42c = _run_p42c(p42a, p42b)
    elapsed = float(time.monotonic() - t0)

    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "script_sha256": compute_script_sha256(),
        "payload_sha256": "",
        "runtime_s": elapsed,
        "modules": {
            "P42A": p42a,
            "P42B": p42b,
            "P42C": p42c,
        },
    }
    payload["payload_sha256"] = compute_payload_sha256(payload)
    ok, passed, total = validate_results(payload, verify_digest=True)
    report = format_stdout(payload, verify_digest=True)

    # Fail-safe atomic persistence (R2 M8): NEVER overwrite canonical outputs on an invalid run!
    if ok and passed == total:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        _atomic_write_text(JSON_OUT, json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n")
        _atomic_write_text(STDOUT_OUT, report)
    sys.stdout.write(report)
    return 0 if (ok and passed == total) else 1


if __name__ == "__main__":
    raise SystemExit(main())
