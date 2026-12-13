#!/usr/bin/env python3
"""
Probe 35 (Stage 3, Kill-Test KT-5) — Dynamical Resting-Medium Weight Across
Cosmological Phase Transitions: Head-to-Head Kill-Tests of Candidates 5A, 5B, 5C
=================================================================================

Context (Step 1 of the 4-Step Gravity + EM Core Finish Plan):
  Probe 23 (6e1684ee9) proved that Volovik Gibbs-Duhem equilibrium cleanly cancels
  static bare UV resting-medium energy on a rigid Planck-thin slab, while killing
  slab-thickness radion flexing (Probe 22 / Eot-Wash), closed 4-form, unimodular
  TEGR, fixed-mu bulk exchange (all retain exact Weinberg slope 1.000 and hit AdS
  turnaround across an electroweak Higgs roll), and light kinetic scalars. Probe 23's
  hand-prescribed open-pressure relaxation law passed hot FLRW but crashed cold
  radiation negative.

  Probe 35 tests the three surviving physical candidate mechanisms for dynamical
  resting-medium weight across phase transitions head-to-head on our committed
  Hybrid 1C + 3C + Path A assembly (pinned to Probe 26's single consistent
  calibration F = C_eff / (96 pi^2), Lambda_grain / M_Pl_red = 9.559698927763987):

  - Module P35A (Candidate 5A — Finite-Speed 1+1D (t, w) Bulk Acoustic Venting):
      Couples the rigid-slab 4-form chemical potential to a live 1+1D (t, w)
      inviscid bulk acoustic wave PDE at a matched short length Lw = 1.5
      (exercising the far boundary after first arrival t = Lw/c_b = 0.75) for
      BOTH outgoing Sommerfeld and reflecting rigid-box MUST-FAIL controls,
      evolving S = 3 H^2 directly (zero 1/H singularity):
        * 5A-1 (Conservative chemical-potential exchange, rho_b v_w = -q_dot,
          C^1 turn-on ramp joined at t = 0): verifies exact first-law split,
          matches exact closed-form outgoing q(t), transmits >80% wave energy
          through the far Sommerfeld boundary (vs. giant echo in the reflecting
          control), yet retains exact Weinberg slope 1.000 (regular turnaround
          for J=0 unperturbed; expanding-branch loss for J>0 perturbed).
        * 5A-2 (Steady-wind DC acoustic closure: rho_vac = rho_bare + H0 dP_b,
          Q_rad = -H0 dP_b_dot - J_bulk): decomposes the radiation sink into
          valve-shift work vs. outgoing acoustic flux, records pre-positivity-
          failure cancellation at t_neg_rad (cold bath still retains >25% of
          the drop when rho_r crosses 0), loses the expanding branch in both
          hot and cold baths, and reports constant-terminal-wind grain-column
          evaporation extrapolation. (Scoped explicitly to this closure; non-
          radiative static bulk stresses require separate constitutive & gravity
          equations.)

  - Module P35B (Candidate 5B — 5D Product-Metric Continuity & Probe 26 NJL Gap):
        * 5B-1 (Exact 5D nabla_M T^{MN} = 0 on flat product metric ds_5^2 =
          -dt^2 + a^2 dx^2 + dw^2): derives integrated 4D continuity with boundary
          flux -[J_w(+L) - J_w(-L)], proving conservation of stationary w = -1
          wall-brane tension when J_w(+-L) = 0 (contrasted with w = 1/3 reheating;
          warped 5D junction conditions and non-minimal bulk-brane couplings
          explicitly left open).
        * 5B-2 (Exact Probe 26 P26C NJL gap shift v_* vs. induced G(v)): uses
          Probe 26's single pinned calibration F = C_eff/(96 pi^2) and
          Lambda_grain = 2.328131e19 GeV. Additive Higgs gives dv_* == 0;
          Planck-heavy multiplicative (v/v_*)^beta absorbs O(10^-66). Under the
          stipulated Jordan-frame metric action (F R/2 - Z_v (dv)^2/2), softening
          m_v -> 0 crashes Cassini (gamma_obs - 1 = +2.1e-5 +/- 2.3e-5) and LLR
          ((7.1 +/- 7.6)e-14 yr^-1 via full Cavendish G_Cav(v) including omega'(v)
          for assumed roll rate v_dot/v = +H_0).

  - Module P35C (Candidate 5C — Teleparallel & Horndeski Self-Tuning + 8x5 Matrix):
        * 5C-1 (Algebraic F(T, q)): exact coupled (T, q) Friedmann & q-EOM across
          analytic regular fixed-mu, b(q) sqrt(T), sublinear 0 < alpha < 1/2, and
          positive-coefficient singular +T^{-1/2} (-2 F_T = +T^{-3/2} > 0,
          G_eff -> 0^+). 3+1D f(T) wave spectrum explicitly marked OPEN_UNTESTED.
        * 5C-2 (Fab-Four John): live DOP853/RK4 FLRW self-tuning (rho_r > 0),
          killed by exact 4x4 TT GW K_GW = (M2/2)(1 - y_J), c_GW^2 = (1+y_J)/(1-y_J)
          and radiation screening q_dec -> 2.
        * 5C-3a (Teleparallel torsion-vector c_K (2X)(T^mu d_mu s)/3 in Weitzenbock
          gauge omega^a_{b mu} = 0): exact luminal massless TT GWs (c_GW^2 == 1,
          m_GW^2 == 0, verified vs. linear TT + EL_a == 0), YET killed by:
          (i) full 5x5 Hermitian metric+boost+scalar (Phi, Psi, B, b, ds) flat-
          background dispersion determinant yielding exact 1D time-diff nullspace
          and gauge-invariant tachyon omega^2 = -c_K^2 sd0^6 / (4 M2^2) < 0 across
          all three valid gauges (Phi=0, B=0, ds=0); and (ii) exact 3D Cartesian
          matched static star equations forcing Phi == Psi == 0 (zero Newtonian
          gravity) with free Weitzenbock boost, or gamma_PPN = 1/2 (21,740 Cassini
          uncertainties) with frozen boost b = 0. (Covariant spin-connection
          extensions explicitly left open.)
        * 5C-3b (Pure shift-symmetric Cubic Galileon / KGB -alpha X^n Box s,
          zero canonical c_2 X): live DOP853/RK4 FLRW self-tuning with rho_r > 0
          and settled final Higgs (0.5 phidot^2 / rho_r < 1e-8), killed by exact
          raw 2-fluid ADM (Galileon + radiation P(Y)=Y^2) eigenmodes {1/3,
          (16 Om_r - x^2 + 16 x + 8)/(3(x+4)^2)} (vacuum ceiling x_max(0) = 8 +
          6 sqrt(2); radiation-present ceiling x_max(Om_r) = 8 + sqrt(72 + 16 Om_r)),
          general-n vacuum limits q_dec -> 6n + 2 (n > 0; = 8 at n=1, >= 8 for
          integer n >= 1) and c_s^2 -> -1/3 < 0.
        * Honest 8-mechanism x 5-gate matrix with strictly affirmative expected
          cell verification and zero fabricated-pass loopholes.

100% deterministic: 0 AST asserts, 0 direct RNG calls, 0 warnings.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize as spo
from scipy import special as spsp
from scipy.integrate import solve_ivp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe35_3d_stage3_kt5_dynamical_resting_weight_results.json"
STDOUT_TXT = RESULTS_DIR / "probe35_3d_stage3_kt5_dynamical_resting_weight_stdout.txt"

PROBE_VERSION = "probe35_v3"

# Shared Probe 23 FLRW + quenched zero-T Higgs parameters (8*pi*G = 1, M_Pl_red = 1)
P35_LAM_PHI = 36.0
P35_V_EW = 0.5
P35_DELTA_V_EW = 0.25 * P35_LAM_PHI * (P35_V_EW ** 4)  # 0.5625
P35_GAMMA_PHI = 1.5
P35_PHI0 = 0.20 * P35_V_EW  # 0.10 -> V_init = 0.5184
P35_V_INIT = 0.25 * P35_LAM_PHI * ((P35_PHI0 ** 2 - P35_V_EW ** 2) ** 2)  # 0.5184
P35_RHO_R0_HOT = 10.0
P35_RHO_R0_COLD = 0.05
P35_EPS_UV = 12.0
P35_P_BULK_H0 = 3.0
P35_KAPPA_Q = 2.0
P35_Q_STAR = 1.0
P35_GAMMA_WALL = 6.0
P35_T_MAX = 12.0
P35_DQ_PERT = 0.30

# P35A 1+1D bulk acoustic waveguide parameters (matched short Lw=1.5 exercises far BC at t=0.75!)
P35A_H0_SLAB = 1.0
P35A_C_B = 2.0
P35A_RHO_B = 1.5
P35A_Z_B = P35A_RHO_B * P35A_C_B  # 3.0
P35A_LW_MATCHED = 1.5             # First arrival at far wall t = Lw/c_b = 0.75 < t_end!
P35A_NZ_COARSE = 120              # dz = 1.5/120 = 0.0125
P35A_DT_COARSE = 5.0e-4           # cfl = 0.08 -> max Friedmann resid < 1e-13 across all 7 cases!
P35A_NZ_FINE = 240                # dz = 1.5/240 = 0.00625
P35A_DT_FINE = 2.5e-4             # cfl = 0.08
P35A_T_RAMP = 0.20                # C^1 valve turn-on when joined to closed valve on t < 0

# P35B Probe 26 single consistent Hybrid 1C calibration (exact analytic fixed-g4 grain weight = 16;
# Probe 26 numerical integral gave 16.00000000155562 -> lam/M_Pl = 9.559698927763987 vs analytic 9.559698928481179, rel diff 7.5e-11)
P35B_G4_FIXED = (math.pi ** 2) / 2.0
P35B_C_QED_SLAB = -5.632296975750524        # Probe 26 P26A ref_qed_1plus1
P35B_C_EFF_P26 = 16.0 + P35B_C_QED_SLAB     # 10.367703024249476 (analytic 2*N_chi*W(v*^2)=16 + c_qed)
P35B_M_PL_RED_GEV = 2.43536e18              # Reduced Planck mass in GeV
P35B_LAM_OVER_MPL_P26 = math.sqrt(96.0 * (math.pi ** 2) / P35B_C_EFF_P26)  # 9.559698928481179 (analytic P26 calibration)
P35B_LAM_GRAIN_P26_GEV = P35B_LAM_OVER_MPL_P26 * P35B_M_PL_RED_GEV         # 2.3281308382465925e19 GeV
P35B_DV_EW_GEV4 = 1.1859633996286048e8      # Probe 23 P23A dV_EW_GeV4
# Real experimental central values & 1-sigma uncertainties:
P35B_CASSINI_MEAN = 2.1e-5                  # Bertotti et al. (2003), gamma - 1 = (+2.1 +/- 2.3)e-5
P35B_CASSINI_SIGMA = 2.3e-5
P35B_H0_PER_YR = 6.9e-11                    # Assumed cosmic roll rate v_dot/v = +H_0 (~67.4 km/s/Mpc)
P35B_LLR_MEAN = 7.1e-14                     # Hofmann & Muller (2018), dotG/G = (+7.1 +/- 7.6)e-14 yr^-1
P35B_LLR_SIGMA = 7.6e-14
P35B_EPS_TEST = 1.0e-7                      # Small-perturbation nonlinear brentq cross-check (<< V_cond=1.53e-4)

# P35C live FLRW self-tuning initial dimensionless couplings
P35C_X0_GAL = 0.02
P35C_Y0_JOHN = 0.02
P35C_DT_RK4 = 1.0e-3
P35C_GW170817_BOUND = 1.0e-15

MATRIX_MECHANISMS = (
    "5A1_acoustic_exchange",
    "5A2_steady_wind_dc",
    "5B1_5d_boundary_norad",
    "5B2_njl_gap_shift",
    "5C1_alg_fTq_regular",
    "5C2_fab_four_john",
    "5C3a_tegr_tvec_lorentz",
    "5C3b_cubic_galileon_kgb",
)

MATRIX_GATES = (
    "G1_Dynamic_dV_Cancel",
    "G2_Energy_Positivity",
    "G3_Normal_Cosmology",
    "G4_Luminal_Stable_Waves",
    "G5_Solar_System_PPN_dG",
)

# Canonical pinned scope statements (prevents appended false-scope tampering, closes Codex M4!)
EXPECTED_SCOPE_PROVES = (
    "All 8 tested local/dynamical single-medium closures across Candidates 5A "
    "(finite-speed acoustic venting & bath-payer DC wind), 5B (flat product-metric "
    "stationary w=-1 continuity & Probe 26 NJL gap), and 5C (regular analytic & "
    "b(q)sqrt(T) fixed-mu F(T,q), Fab-Four John, Weitzenbock torsion-vector, and "
    "pure G_3~X^n Cubic Galileon/KGB) fail at least one hard gate across a cosmological "
    "Higgs transition."
)
EXPECTED_SCOPE_OPEN = (
    "Global spacetime-averaged sequestering (Kaloper-Padilla), warped 5D junction "
    "conditions A(w) and non-minimal bulk-brane curvature couplings, non-radiative "
    "static bulk constitutive stresses, non-analytic sublinear f(T,q) branches such as "
    "-T^{1/4} (nonlinear background T~16 V_h^4 with divergent -2F_T; sourced weak-field "
    "force law open), covariant Teleparallel spin-connection extensions, general "
    "Horndeski G_2(X)+G_3(X) kinetic terms, 3+1D f(T,q) wave spectra, and nonlinear "
    "spherical Vainshtein screening."
)

# Affirmative expected gate outcomes for the verified probe35_v3 physics
EXPECTED_MATRIX_STATUSES: Dict[str, Dict[str, str]] = {
    "5A1_acoustic_exchange": {
        "G1_Dynamic_dV_Cancel": "FAIL_KILLED",
        "G2_Energy_Positivity": "PASS_LIVE",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "OPEN_UNTESTED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
    "5A2_steady_wind_dc": {
        "G1_Dynamic_dV_Cancel": "FAIL_KILLED",
        "G2_Energy_Positivity": "FAIL_KILLED",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "OPEN_UNTESTED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
    "5B1_5d_boundary_norad": {
        "G1_Dynamic_dV_Cancel": "FAIL_KILLED",
        "G2_Energy_Positivity": "OPEN_UNTESTED",
        "G3_Normal_Cosmology": "OPEN_UNTESTED",
        "G4_Luminal_Stable_Waves": "OPEN_UNTESTED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
    "5B2_njl_gap_shift": {
        "G1_Dynamic_dV_Cancel": "FAIL_KILLED",
        "G2_Energy_Positivity": "OPEN_UNTESTED",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "OPEN_UNTESTED",
        "G5_Solar_System_PPN_dG": "FAIL_KILLED",
    },
    "5C1_alg_fTq_regular": {
        "G1_Dynamic_dV_Cancel": "FAIL_KILLED",
        "G2_Energy_Positivity": "OPEN_UNTESTED",
        "G3_Normal_Cosmology": "OPEN_UNTESTED",
        "G4_Luminal_Stable_Waves": "OPEN_UNTESTED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
    "5C2_fab_four_john": {
        "G1_Dynamic_dV_Cancel": "PASS_LIVE",
        "G2_Energy_Positivity": "PASS_LIVE",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "FAIL_KILLED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
    "5C3a_tegr_tvec_lorentz": {
        "G1_Dynamic_dV_Cancel": "PASS_LIVE",
        "G2_Energy_Positivity": "PASS_LIVE",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "FAIL_KILLED",
        "G5_Solar_System_PPN_dG": "FAIL_KILLED",
    },
    "5C3b_cubic_galileon_kgb": {
        "G1_Dynamic_dV_Cancel": "PASS_LIVE",
        "G2_Energy_Positivity": "PASS_LIVE",
        "G3_Normal_Cosmology": "FAIL_KILLED",
        "G4_Luminal_Stable_Waves": "FAIL_KILLED",
        "G5_Solar_System_PPN_dG": "OPEN_UNTESTED",
    },
}

ALLOWED_CELL_STATUSES = ("PASS_LIVE", "FAIL_KILLED", "OPEN_UNTESTED")
ALLOWED_EVIDENCE_KINDS = ("live_pde", "live_ode", "symbolic_exact", "numeric_root_fd", "untested_scope")


def compute_script_sha256(path: Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_finite_real(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if not isinstance(val, (int, float)):
        return False
    try:
        fv = float(val)
    except OverflowError:
        return False
    return math.isfinite(fv)


def _is_plain_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _in_range(val: Any, lo: float, hi: float) -> bool:
    if not _is_finite_real(val):
        return False
    fv = float(val)
    return lo <= fv <= hi


def _trapz_uniform(arr: np.ndarray, dx: float) -> float:
    if arr.size < 2:
        return 0.0
    return float(0.5 * dx * (float(arr[0]) + float(arr[-1]) + 2.0 * float(np.sum(arr[1:-1]))))


# =============================================================================
# SHARED PROBE 23 HIGGS & VOLOVIK HELPERS
# =============================================================================

def _higgs_V(phi: float) -> float:
    return 0.25 * P35_LAM_PHI * ((phi * phi - P35_V_EW * P35_V_EW) ** 2)


def _higgs_dV(phi: float) -> float:
    return P35_LAM_PHI * phi * (phi * phi - P35_V_EW * P35_V_EW)


def _higgs_V_shift(phi: float) -> float:
    return _higgs_V(phi) - P35_V_INIT


def _eps_q_val(q: float) -> float:
    return P35_EPS_UV + 0.5 * P35_KAPPA_Q * ((q - P35_Q_STAR) ** 2)


def _eps_q_prime(q: float) -> float:
    return P35_KAPPA_Q * (q - P35_Q_STAR)


def _solve_q0_equilibrium(extra_vac: float) -> Tuple[float, float]:
    q0 = math.sqrt(
        P35_Q_STAR ** 2
        + 2.0 * (P35_EPS_UV + P35_P_BULK_H0 + extra_vac) / P35_KAPPA_Q
    )
    return q0, _eps_q_prime(q0)


def _exact_5a1_outgoing_q(t_val: float, q0_pre: float, dq0: float) -> float:
    """
    Exact closed-form outgoing solution for 5A-1 with C^1 turn-on ramp:
      q_dot = -Gam*tanh^2(t/tr)*kappa_q*(q - q0) / (1 + Gam*tanh^2(t/tr)*c_b/rho_b)
    With Gam=6, kappa_q=2, c_b=2, rho_b=1.5 => Gam*c_b/rho_b = 8, Gam*kappa_q = 12:
      q(t) = q0 + dq0 * exp(-(4/3) * (t - (tr/sqrt(8))*atan(sqrt(8)*tanh(t/tr))))
    """
    s8 = math.sqrt(8.0)
    integ = (4.0 / 3.0) * (t_val - (P35A_T_RAMP / s8) * math.atan(s8 * math.tanh(t_val / P35A_T_RAMP)))
    return q0_pre + dq0 * math.exp(-integ)


# =============================================================================
# MODULE P35A: CANDIDATE 5A — FINITE-SPEED 1+1D (t, w) BULK ACOUSTIC VENTING
# =============================================================================

def _p35a_sympy_identities() -> Dict[str, bool]:
    """
    Raw SymPy proofs for Candidate 5A (5/5):
      1. Exact 1+1D acoustic Riemann-invariant factorization (R_+- = p +- Z_b v).
      2. Exact 1+1D acoustic energy conservation & Riemann decomposition.
      3. Exact first-law thermodynamic split under mass-flux conservation rho_b v_w = -q_dot,
         plus vanishing outgoing pressure at rest (v_w = 0, R_- = 0 => dP_b = 0).
      4. Exact steady-wind DC power & constant-wind grain-evaporation identities.
      5. Exact closed-form outgoing 5A-1 q(t) integral identity (partial-fraction derivative).
    """
    t_s, z_s = sp.symbols("t_s z_s", real=True)
    rho_b, c_b = sp.symbols("rho_b c_b", positive=True)
    Gam, mu_inf, Rm0, q_dot = sp.symbols("Gam mu_inf Rm0 q_dot", real=True)
    H0_s, dV_s, q0_s, tr_s = sp.symbols("H0_s dV_s q0_s tr_s", positive=True)

    p = sp.Function("p")(t_s, z_s)
    v = sp.Function("v")(t_s, z_s)
    Rp = p + rho_b * c_b * v
    Rm = p - rho_b * c_b * v

    eq_cont = sp.diff(p, t_s) + rho_b * c_b**2 * sp.diff(v, z_s)
    eq_euler = sp.diff(v, t_s) + sp.diff(p, z_s) / rho_b

    lhs_Rp = sp.diff(Rp, t_s) + c_b * sp.diff(Rp, z_s)
    lhs_Rm = sp.diff(Rm, t_s) - c_b * sp.diff(Rm, z_s)
    riemann_exact = (
        sp.simplify(lhs_Rp - (eq_cont + rho_b * c_b * eq_euler)) == 0
        and sp.simplify(lhs_Rm - (eq_cont - rho_b * c_b * eq_euler)) == 0
    )

    e_phys = p**2 / (2 * rho_b * c_b**2) + sp.Rational(1, 2) * rho_b * v**2
    e_riem = (Rp**2 + Rm**2) / (4 * rho_b * c_b**2)
    j_phys = p * v
    j_riem = (Rp**2 - Rm**2) / (4 * rho_b * c_b)
    de_dt_plus_dj_dz = sp.diff(e_phys, t_s) + sp.diff(j_phys, z_s)
    energy_cons_exact = (
        sp.simplify(e_phys - e_riem) == 0
        and sp.simplify(j_phys - j_riem) == 0
        and sp.simplify(de_dt_plus_dj_dz - (p / (rho_b * c_b**2) * eq_cont + rho_b * v * eq_euler)) == 0
    )

    v_w = -q_dot / rho_b
    dP_b = Rm0 + rho_b * c_b * v_w
    mu_b = mu_inf + dP_b / rho_b
    eps_p_sol = mu_b - q_dot / Gam
    lhs_first_law = -(eps_p_sol - mu_inf) * q_dot
    rhs_first_law = q_dot**2 / Gam + dP_b * v_w
    first_law_exact = (
        sp.simplify(lhs_first_law - rhs_first_law) == 0
        and sp.simplify(dP_b.subs({Rm0: 0, q_dot: 0})) == 0
    )

    dP_star = dV_s / H0_s
    vw_star = dP_star / (rho_b * c_b)
    J_star = sp.simplify(dP_star * vw_star)
    t_evap = sp.simplify(q0_s / (rho_b * vw_star))
    dc_wind_exact = (
        sp.simplify(J_star - dV_s**2 / (rho_b * c_b * H0_s**2)) == 0
        and sp.simplify(t_evap - q0_s * c_b * H0_s / dV_s) == 0
    )

    # Exact closed-form outgoing 5A-1 integral identity for Gam=6, kappa=2, c_b=2, rho_b=1.5
    F_int = sp.Rational(4, 3) * (t_s - (tr_s / sp.sqrt(8)) * sp.atan(sp.sqrt(8) * sp.tanh(t_s / tr_s)))
    rate_exp = 12 * sp.tanh(t_s / tr_s) ** 2 / (1 + 8 * sp.tanh(t_s / tr_s) ** 2)
    closed_form_q_exact = sp.simplify(sp.diff(F_int, t_s) - rate_exp) == 0

    return {
        "riemann_factorization_exact": bool(riemann_exact),
        "acoustic_energy_conservation_exact": bool(energy_cons_exact),
        "first_law_mass_flux_exact": bool(first_law_exact),
        "dc_steady_wind_identities_exact": bool(dc_wind_exact),
        "outgoing_q_closed_form_exact": bool(closed_form_q_exact),
    }


def _integrate_5a_coupled_pde(
    mode: str,
    rho_r0: float,
    q_pert: float,
    Lw: float,
    Nz: int,
    dt: float,
    t_max: float = P35_T_MAX,
) -> Dict[str, Any]:
    """
    Live coupled 1+1D (t, z) bulk acoustic wave PDE + Probe 23 FLRW/Higgs ODE
    evolving S = 3 H^2 directly (zero 1/H division anywhere in the RHS!).
    Classical RK4 method-of-lines with 2nd-order characteristic advection.
    """
    dz = Lw / float(Nz)
    cfl = P35A_C_B * dt / dz
    q0_pre, mu_inf = _solve_q0_equilibrium(P35_V_INIT)
    kv = 1.0 / P35A_RHO_B  # exact mass-flux conservation rho_b * v_w = -q_dot

    Rp = np.zeros(Nz + 1, dtype=np.float64)
    Rm = np.zeros(Nz + 1, dtype=np.float64)

    if mode in ("5A1_sommerfeld", "5A1_reflecting"):
        q_init = q0_pre + q_pert
        rho_vac0 = _eps_q_val(q_init) + P35_P_BULK_H0 + P35_V_INIT - mu_inf * q_init
        aux0 = q_init
        q_col0 = q_init
    elif mode == "5A2_dc_wind":
        rho_vac0 = _eps_q_val(q0_pre) + P35_P_BULK_H0 + P35_V_INIT - mu_inf * q0_pre
        aux0 = 0.0  # slot 5 stores v_w(t)
        q_col0 = q0_pre
    else:
        raise ValueError(f"Unknown 5A mode: {mode}")

    S0 = max(rho_vac0 + rho_r0, 0.0)
    H0 = math.sqrt(S0 / 3.0)
    # State vector y = [lna, S (=3H^2), phi, phidot, rho_r, aux, q_col]
    y = np.array([0.0, S0, P35_PHI0, 0.0, rho_r0, aux0, q_col0], dtype=np.float64)

    def eval_rhs(
        t_val: float, y_st: np.ndarray, Rp_st: np.ndarray, Rm_st: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float, float, float, float, float]:
        _, S_val, phi, phidot, rho_r, aux, _ = y_st
        H = math.sqrt(max(float(S_val), 0.0) / 3.0)
        Rm0 = float(Rm_st[0])
        if mode in ("5A1_sommerfeld", "5A1_reflecting"):
            q = float(aux)
            gam_t = P35_GAMMA_WALL * (math.tanh(t_val / P35A_T_RAMP) ** 2)
            q_dot = (
                -gam_t * (_eps_q_prime(q) - mu_inf - Rm0 / P35A_RHO_B)
                / (1.0 + gam_t * P35A_C_B * kv)
            )
            v_w = -kv * q_dot
            dP_b = Rm0 + P35A_Z_B * v_w
            mu_b = mu_inf + dP_b / P35A_RHO_B
            rho_vac = _eps_q_val(q) + P35_P_BULK_H0 + _higgs_V(phi) - mu_inf * q
            Q_rad = gam_t * ((_eps_q_prime(q) - mu_b) ** 2)
            Q_valve_work = 0.0
            J_bulk = dP_b * v_w
            # Exact nonsingular evolution of S = 3 H^2: dS/dt = -3 H (rho_tot + p_tot) - J_bulk
            S_dot = -3.0 * H * (phidot * phidot + (4.0 / 3.0) * rho_r) - J_bulk
            aux_dot = q_dot
            q_col_dot = q_dot
        else:
            rho_bare_rem = _eps_q_val(q0_pre) + P35_P_BULK_H0 + _higgs_V(phi) - mu_inf * q0_pre
            v_w = float(aux)
            dP_b = Rm0 + P35A_Z_B * v_w
            rho_vac = rho_bare_rem + P35A_H0_SLAB * dP_b
            aux_dot = -P35_GAMMA_WALL * rho_vac / (P35A_H0_SLAB * P35A_Z_B)
            J_bulk = dP_b * v_w
            # Exact energy balance under this closure: brane radiation pays valve shift work + outgoing flux
            Q_valve_work = -P35A_H0_SLAB * P35A_Z_B * aux_dot
            Q_rad = Q_valve_work - J_bulk
            S_dot = -3.0 * H * (phidot * phidot + (4.0 / 3.0) * rho_r) - J_bulk
            q_col_dot = -P35A_RHO_B * v_w

        dy = np.array(
            [
                H,
                S_dot,
                phidot,
                -(3.0 * H + P35_GAMMA_PHI) * phidot - _higgs_dV(phi),
                -4.0 * H * rho_r + P35_GAMMA_PHI * phidot * phidot + Q_rad,
                aux_dot,
                q_col_dot,
            ],
            dtype=np.float64,
        )

        Rp_bc = Rp_st.copy()
        Rm_bc = Rm_st.copy()
        Rp_bc[0] = Rm_bc[0] + 2.0 * P35A_Z_B * v_w
        Rm_bc[Nz] = Rp_bc[Nz] if mode == "5A1_reflecting" else 0.0

        dRp = np.zeros_like(Rp_st)
        dRm = np.zeros_like(Rm_st)
        dRp[1] = -P35A_C_B * (Rp_bc[2] - Rp_bc[0]) / (2.0 * dz)
        dRp[2:] = -P35A_C_B * (3.0 * Rp_bc[2:] - 4.0 * Rp_bc[1:-1] + Rp_bc[:-2]) / (2.0 * dz)
        dRm[Nz - 1] = P35A_C_B * (Rm_bc[Nz] - Rm_bc[Nz - 2]) / (2.0 * dz)
        dRm[:-2] = P35A_C_B * (-3.0 * Rm_bc[:-2] + 4.0 * Rm_bc[1:-1] - Rm_bc[2:]) / (2.0 * dz)

        J_out_right = (float(Rp_bc[Nz]) ** 2 - float(Rm_bc[Nz]) ** 2) / (4.0 * P35A_Z_B)
        return dy, dRp, dRm, v_w, dP_b, J_bulk, rho_vac, Q_rad, Q_valve_work, J_out_right

    n_steps = int(round(t_max / dt))
    E_bulk_in = 0.0
    E_bulk_out = 0.0
    E_heat_brane = 0.0
    E_valve_work = 0.0
    max_f_res = 0.0
    max_Rm_wall = 0.0
    min_rho_r = float(rho_r0)
    hit_S_zero = False
    t_cur = 0.0
    t_neg_rad: Optional[float] = None
    rho_vac_at_t_neg: Optional[float] = None
    dV_actual_at_t_neg: Optional[float] = None
    weinberg_deficit_at_t_neg: Optional[float] = None
    E_bulk_in_at_t_neg: Optional[float] = None
    E_valve_work_at_t_neg: Optional[float] = None

    for _ in range(n_steps):
        k1y, k1p, k1m, vw1, dP1, J1, rv1, Q1, Qv1, Jo1 = eval_rhs(t_cur, y, Rp, Rm)
        rho_tot1 = rv1 + 0.5 * float(y[3]) ** 2 + float(y[4])
        # Check Friedmann constraint |S - rho_tot| across ALL steps down to S = 0 (no exclusion!)
        f_res = abs(float(y[1]) - rho_tot1)
        if f_res > max_f_res:
            max_f_res = f_res
        if abs(float(Rm[0])) > max_Rm_wall:
            max_Rm_wall = abs(float(Rm[0]))

        k2y, k2p, k2m, _, _, J2, _, Q2, Qv2, Jo2 = eval_rhs(
            t_cur + 0.5 * dt, y + 0.5 * dt * k1y, Rp + 0.5 * dt * k1p, Rm + 0.5 * dt * k1m
        )
        k3y, k3p, k3m, _, _, J3, _, Q3, Qv3, Jo3 = eval_rhs(
            t_cur + 0.5 * dt, y + 0.5 * dt * k2y, Rp + 0.5 * dt * k2p, Rm + 0.5 * dt * k2m
        )
        k4y, k4p, k4m, _, _, J4, _, Q4, Qv4, Jo4 = eval_rhs(
            t_cur + dt, y + dt * k3y, Rp + dt * k3p, Rm + dt * k3m
        )

        y_next = y + (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        Rp_next = Rp + (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        Rm_next = Rm + (dt / 6.0) * (k1m + 2.0 * k2m + 2.0 * k3m + k4m)
        Rm_next[Nz] = Rp_next[Nz] if mode == "5A1_reflecting" else 0.0

        dE_in = (dt / 6.0) * (J1 + 2.0 * J2 + 2.0 * J3 + J4)
        dE_out = (dt / 6.0) * (Jo1 + 2.0 * Jo2 + 2.0 * Jo3 + Jo4)
        dE_heat = (dt / 6.0) * (Q1 + 2.0 * Q2 + 2.0 * Q3 + Q4)
        dE_vw = (dt / 6.0) * (Qv1 + 2.0 * Qv2 + 2.0 * Qv3 + Qv4)

        def _rk4_substep(
            h_s: float,
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float, float, float]:
            s1y, s1p, s1m, _, _, sj1, _, sq1, sqv1, sjo1 = eval_rhs(t_cur, y, Rp, Rm)
            s2y, s2p, s2m, _, _, sj2, _, sq2, sqv2, sjo2 = eval_rhs(
                t_cur + 0.5 * h_s, y + 0.5 * h_s * s1y, Rp + 0.5 * h_s * s1p, Rm + 0.5 * h_s * s1m
            )
            s3y, s3p, s3m, _, _, sj3, _, sq3, sqv3, sjo3 = eval_rhs(
                t_cur + 0.5 * h_s, y + 0.5 * h_s * s2y, Rp + 0.5 * h_s * s2p, Rm + 0.5 * h_s * s2m
            )
            s4y, s4p, s4m, _, _, sj4, _, sq4, sqv4, sjo4 = eval_rhs(
                t_cur + h_s, y + h_s * s3y, Rp + h_s * s3p, Rm + h_s * s3m
            )
            y_s = y + (h_s / 6.0) * (s1y + 2.0 * s2y + 2.0 * s3y + s4y)
            Rp_s = Rp + (h_s / 6.0) * (s1p + 2.0 * s2p + 2.0 * s3p + s4p)
            Rm_s = Rm + (h_s / 6.0) * (s1m + 2.0 * s2m + 2.0 * s3m + s4m)
            Rm_s[Nz] = Rp_s[Nz] if mode == "5A1_reflecting" else 0.0
            _, _, _, vw_s, _, _, _, _, _, _ = eval_rhs(t_cur + h_s, y_s, Rp_s, Rm_s)
            Rp_s[0] = Rm_s[0] + 2.0 * P35A_Z_B * vw_s
            de_in_s = (h_s / 6.0) * (sj1 + 2.0 * sj2 + 2.0 * sj3 + sj4)
            de_out_s = (h_s / 6.0) * (sjo1 + 2.0 * sjo2 + 2.0 * sjo3 + sjo4)
            de_h_s = (h_s / 6.0) * (sq1 + 2.0 * sq2 + 2.0 * sq3 + sq4)
            de_vw_s = (h_s / 6.0) * (sqv1 + 2.0 * sqv2 + 2.0 * sqv3 + sqv4)
            return y_s, Rp_s, Rm_s, de_in_s, de_out_s, de_h_s, de_vw_s

        # Determine exact RK4-bisected S = 0 truncation fraction FIRST (if S crosses 0 in this step!)
        s_zero_in_step = float(y_next[1]) <= 0.0
        s_frac_end = 1.0
        if s_zero_in_step:
            lo_f, hi_f = 0.0, 1.0
            for _ in range(44):
                mid_f = 0.5 * (lo_f + hi_f)
                y_mid, _, _, _, _, _, _ = _rk4_substep(mid_f * dt)
                if float(y_mid[1]) > 0.0:
                    lo_f = mid_f
                else:
                    hi_f = mid_f
            s_frac_end = lo_f

        # Exact RK4-bisected rho_r = 0 event snapshot ONLY if crossing precedes S = 0 truncation!
        if t_neg_rad is None and float(y[4]) >= 0.0:
            y_check = _rk4_substep(s_frac_end * dt)[0] if s_zero_in_step else y_next
            if float(y_check[4]) < 0.0:
                lo_n, hi_n = 0.0, s_frac_end
                for _ in range(44):
                    mid_n = 0.5 * (lo_n + hi_n)
                    y_mn, _, _, _, _, _, _ = _rk4_substep(mid_n * dt)
                    if float(y_mn[4]) >= 0.0:
                        lo_n = mid_n
                    else:
                        hi_n = mid_n
                h_neg = 0.5 * (lo_n + hi_n) * dt
                y_neg, Rp_neg, Rm_neg, de_in_n, _, _, de_vw_n = _rk4_substep(h_neg)
                t_neg_rad = t_cur + h_neg
                _, _, _, _, _, _, rv_n, _, _, _ = eval_rhs(t_neg_rad, y_neg, Rp_neg, Rm_neg)
                dV_n = P35_V_INIT - _higgs_V(float(y_neg[2]))
                rho_vac_at_t_neg = float(rv_n)
                dV_actual_at_t_neg = float(dV_n)
                weinberg_deficit_at_t_neg = float(-rv_n / dV_n) if abs(dV_n) > 1.0e-12 else 0.0
                E_bulk_in_at_t_neg = float(E_bulk_in + de_in_n)
                E_valve_work_at_t_neg = float(E_valve_work + de_vw_n)

        if s_zero_in_step:
            h_sub = s_frac_end * dt
            y, Rp, Rm, de_in_e, de_out_e, de_h_e, de_vw_e = _rk4_substep(h_sub)
            t_cur += h_sub
            if float(y[1]) < 0.0:
                y[1] = 0.0
            E_bulk_in += de_in_e
            E_bulk_out += de_out_e
            E_heat_brane += de_h_e
            E_valve_work += de_vw_e
            if float(y[4]) < min_rho_r:
                min_rho_r = float(y[4])
            hit_S_zero = True
            break

        _, _, _, vw_n, _, _, _, _, _, _ = eval_rhs(t_cur + dt, y_next, Rp_next, Rm_next)
        Rp_next[0] = Rm_next[0] + 2.0 * P35A_Z_B * vw_n

        E_bulk_in += dE_in
        E_bulk_out += dE_out
        E_heat_brane += dE_heat
        E_valve_work += dE_vw
        y = y_next
        Rp = Rp_next
        Rm = Rm_next
        t_cur += dt
        if float(y[4]) < min_rho_r:
            min_rho_r = float(y[4])

    e_dens = (Rp * Rp + Rm * Rm) / (4.0 * P35A_Z_B * P35A_C_B)
    E_grid = _trapz_uniform(e_dens, dz)
    _, _, _, vw_f, dP_f, J_f, rv_f, _, _, _ = eval_rhs(t_cur, y, Rp, Rm)
    # Check final Friedmann constraint at S = 0 too
    f_res_end = abs(float(y[1]) - (rv_f + 0.5 * float(y[3]) ** 2 + float(y[4])))
    if f_res_end > max_f_res:
        max_f_res = f_res_end

    dV_actual = P35_V_INIT - _higgs_V(float(y[2]))
    weinberg_deficit = -rv_f / dV_actual if abs(dV_actual) > 1.0e-12 else 0.0
    pde_energy_resid = abs(E_bulk_in - (E_grid + E_bulk_out))
    pde_energy_rel = pde_energy_resid / max(abs(E_bulk_in), 1.0e-12) if abs(E_bulk_in) > 1.0e-12 else pde_energy_resid

    # Honest event classification (Codex H2):
    # Only J_bulk == 0 is a regular turnaround; J_bulk != 0 at S = 0 is loss of the expanding branch!
    if not hit_S_zero:
        event_type = "completed_t_max"
    elif abs(J_f) < 1.0e-12 and abs(E_bulk_in) < 1.0e-12:
        event_type = "regular_turnaround"
    else:
        event_type = "expanding_branch_lost"

    q_exact_err: Optional[float] = None
    if mode == "5A1_sommerfeld":
        q_exact_end = _exact_5a1_outgoing_q(t_cur, q0_pre, q_pert)
        q_exact_err = abs(float(y[6]) - q_exact_end)

    return {
        "mode": mode,
        "rho_r0": float(rho_r0),
        "q_pert": float(q_pert),
        "Lw": float(Lw),
        "Nz": int(Nz),
        "dt": float(dt),
        "cfl": float(cfl),
        "hit_S_zero": bool(hit_S_zero),
        "event_type": event_type,
        "t_end": float(t_cur),
        "S_init": float(S0),
        "S_end": float(y[1]),
        "H_init": float(H0),
        "H_end": float(math.sqrt(max(float(y[1]), 0.0) / 3.0)),
        "phi_end": float(y[2]),
        "phidot_end": float(y[3]),
        "rho_r_end": float(y[4]),
        "min_rho_r": float(min_rho_r),
        "t_neg_rad": None if t_neg_rad is None else float(t_neg_rad),
        "rho_vac_at_t_neg": rho_vac_at_t_neg,
        "dV_actual_at_t_neg": dV_actual_at_t_neg,
        "weinberg_deficit_at_t_neg": weinberg_deficit_at_t_neg,
        "E_bulk_in_at_t_neg": E_bulk_in_at_t_neg,
        "E_valve_work_at_t_neg": E_valve_work_at_t_neg,
        "rho_vac_init": float(rho_vac0),
        "rho_vac_end": float(rv_f),
        "dV_actual": float(dV_actual),
        "weinberg_deficit": float(weinberg_deficit),
        "q_col_init": float(q_col0),
        "q_col_end": float(y[6]),
        "q_exact_err": q_exact_err,
        "v_w_end": float(vw_f),
        "dP_b_end": float(dP_f),
        "J_bulk_end": float(J_f),
        "E_bulk_in": float(E_bulk_in),
        "E_bulk_grid": float(E_grid),
        "E_bulk_out": float(E_bulk_out),
        "E_heat_brane": float(E_heat_brane),
        "E_valve_work": float(E_valve_work),
        "pde_energy_resid": float(pde_energy_resid),
        "pde_energy_rel": float(pde_energy_rel),
        "max_Rm_wall": float(max_Rm_wall),
        "max_friedmann_resid": float(max_f_res),
    }


def run_p35a() -> Dict[str, Any]:
    sym = _p35a_sympy_identities()
    q0_pre, mu_inf = _solve_q0_equilibrium(P35_V_INIT)

    dP_star = P35_V_INIT / P35A_H0_SLAB
    vw_star = dP_star / P35A_Z_B
    J_bulk_star = (P35_V_INIT ** 2) / (P35A_Z_B * (P35A_H0_SLAB ** 2))
    t_evap_const_wind_extrap = q0_pre / (P35A_RHO_B * vw_star)

    # All runs use matched short length Lw = 1.5 so first arrival t = Lw/c_b = 0.75 exercises far BC!
    c_5a1_unpert = _integrate_5a_coupled_pde(
        "5A1_sommerfeld", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE
    )
    c_5a1_pert_coarse = _integrate_5a_coupled_pde(
        "5A1_sommerfeld", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE
    )
    c_5a1_pert_fine = _integrate_5a_coupled_pde(
        "5A1_sommerfeld", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_FINE, P35A_DT_FINE
    )
    c_5a1_refl = _integrate_5a_coupled_pde(
        "5A1_reflecting", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE
    )
    c_5a2_hot_coarse = _integrate_5a_coupled_pde(
        "5A2_dc_wind", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE
    )
    c_5a2_hot_fine = _integrate_5a_coupled_pde(
        "5A2_dc_wind", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_FINE, P35A_DT_FINE
    )
    c_5a2_cold = _integrate_5a_coupled_pde(
        "5A2_dc_wind", P35_RHO_R0_COLD, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE
    )

    conv_5a1_t_rel = abs(c_5a1_pert_fine["t_end"] - c_5a1_pert_coarse["t_end"]) / c_5a1_pert_fine["t_end"]
    conv_5a1_E_rel = abs(c_5a1_pert_fine["E_bulk_in"] - c_5a1_pert_coarse["E_bulk_in"]) / c_5a1_pert_fine["E_bulk_in"]
    conv_5a2_t_rel = abs(c_5a2_hot_fine["t_end"] - c_5a2_hot_coarse["t_end"]) / c_5a2_hot_fine["t_end"]
    conv_5a2_E_rel = abs(c_5a2_hot_fine["E_bulk_in"] - c_5a2_hot_coarse["E_bulk_in"]) / c_5a2_hot_fine["E_bulk_in"]
    pert_init_excess = 0.5 * P35_KAPPA_Q * (P35_DQ_PERT ** 2)  # 0.09
    pert_accounted_frac = (c_5a1_pert_fine["E_bulk_in"] + c_5a1_pert_fine["E_heat_brane"]) / pert_init_excess
    far_boundary_transmitted_frac = c_5a1_pert_fine["E_bulk_out"] / c_5a1_pert_fine["E_bulk_in"]

    res: Dict[str, Any] = {
        "module": "P35A",
        "sympy": sym,
        "q0_pre": float(q0_pre),
        "mu_inf": float(mu_inf),
        "far_wall_arrival_time": float(P35A_LW_MATCHED / P35A_C_B),
        "steady_wind_analytic": {
            "dP_star": float(dP_star),
            "v_w_star": float(vw_star),
            "J_bulk_star": float(J_bulk_star),
            "t_evap_const_wind_extrap": float(t_evap_const_wind_extrap),
        },
        "cases": {
            "5A1_sommerfeld_unpert": c_5a1_unpert,
            "5A1_sommerfeld_pert_coarse": c_5a1_pert_coarse,
            "5A1_sommerfeld_pert_fine": c_5a1_pert_fine,
            "5A1_reflecting_mustfail": c_5a1_refl,
            "5A2_dc_wind_hot_coarse": c_5a2_hot_coarse,
            "5A2_dc_wind_hot_fine": c_5a2_hot_fine,
            "5A2_dc_wind_cold": c_5a2_cold,
        },
        "conv_5a1_t_rel": float(conv_5a1_t_rel),
        "conv_5a1_E_rel": float(conv_5a1_E_rel),
        "conv_5a2_t_rel": float(conv_5a2_t_rel),
        "conv_5a2_E_rel": float(conv_5a2_E_rel),
        "pert_init_excess": float(pert_init_excess),
        "pert_accounted_frac": float(pert_accounted_frac),
        "far_boundary_transmitted_frac": float(far_boundary_transmitted_frac),
    }
    res["passed"] = _check_p35a(res)
    return res


# =============================================================================
# MODULE P35B: CANDIDATE 5B — 5D PRODUCT-METRIC CONTINUITY & PROBE 26 NJL GAP
# =============================================================================

def _p35b_sympy_proofs() -> Dict[str, bool]:
    """
    Raw SymPy proofs for Candidate 5B (4/4):
      1. Exact 5D covariant conservation nabla_M T^{MN} = 0 on flat product metric
         ds_5^2 = -dt^2 + a(t)^2 dx^2 + dw^2.
      2. Stationary w = -1 (p_par = -rho5) internal wall-brane continuity identity:
         integrating d_t(rho5) + 3H(rho5 + p_par) + d_w(Jw) = 0 with p_par = -rho5
         gives d_t(rho_4D_vac) == -[Jw(+L) - Jw(-L)] (zero if Jw(+-L) = 0; contrasted
         explicitly with w = 1/3 radiation where d_t(a^4 rho_rad) = 0).
      3. NJL gap perturbation theorem (additive dv_* == 0 vs multiplicative absorption).
      4. Jordan-frame metric-action Brans-Dicke conformal mapping & full Cavendish
         G_Cav(v) = (1/F) * (2*omega + 4)/(2*omega + 3) logarithmic derivative
         including omega'(v).
    """
    t_s, x_s, y_s, z_s, w_s = sp.symbols("t_s x_s y_s z_s w_s", real=True)
    a = sp.Function("a")(t_s)
    g5 = sp.diag(-1, a**2, a**2, a**2, 1)
    g5i = g5.inv()
    coords5 = [t_s, x_s, y_s, z_s, w_s]
    Gam5 = [
        [
            [
                sp.Rational(1, 2)
                * sum(
                    g5i[L, R]
                    * (
                        sp.diff(g5[R, M], coords5[N])
                        + sp.diff(g5[R, N], coords5[M])
                        - sp.diff(g5[M, N], coords5[R])
                    )
                    for R in range(5)
                )
                for N in range(5)
            ]
            for M in range(5)
        ]
        for L in range(5)
    ]

    rho5 = sp.Function("rho5")(t_s, w_s)
    p_par = sp.Function("p_par")(t_s, w_s)
    p_w = sp.Function("p_w")(t_s, w_s)
    Jw = sp.Function("Jw")(t_s, w_s)
    Tup = sp.Matrix(
        [
            [rho5, 0, 0, 0, Jw],
            [0, p_par / a**2, 0, 0, 0],
            [0, 0, p_par / a**2, 0, 0],
            [0, 0, 0, p_par / a**2, 0],
            [Jw, 0, 0, 0, p_w],
        ]
    )
    divT = []
    for N in range(5):
        val = sum(sp.diff(Tup[M, N], coords5[M]) for M in range(5))
        val += sum(
            Gam5[M][M][L] * Tup[L, N] + Gam5[N][M][L] * Tup[M, L]
            for M in range(5)
            for L in range(5)
        )
        divT.append(sp.simplify(val))

    H_s = sp.diff(a, t_s) / a
    eq0_exp = sp.diff(rho5, t_s) + 3 * H_s * (rho5 + p_par) + sp.diff(Jw, w_s)
    eq4_exp = sp.diff(Jw, t_s) + 3 * H_s * Jw + sp.diff(p_w, w_s)
    cov5d_exact = (
        sp.simplify(divT[0] - eq0_exp) == 0
        and sp.simplify(divT[4] - eq4_exp) == 0
        and all(sp.simplify(divT[i]) == 0 for i in (1, 2, 3))
    )

    # Stationary w=-1 (p_par = -rho5) continuity gives d_t(rho5) + d_w(Jw) = 0,
    # whereas radiation (p_par = rho5/3, d_w(Jw)=0) gives d_t(a^4 rho5) = 0!
    eq0_vac = sp.simplify(divT[0].subs(p_par, -rho5))
    eq0_rad = sp.simplify(a**4 * divT[0].subs({p_par: rho5 / 3, Jw: 0}) - sp.diff(a**4 * rho5, t_s))
    stationary_eos_exact = (
        sp.simplify(eq0_vac - (sp.diff(rho5, t_s) + sp.diff(Jw, w_s))) == 0
        and eq0_rad == 0
    )

    dv = sp.Symbol("dv", real=True)
    v_st, Vpp, bet, eps_s = sp.symbols("v_st Vpp bet eps_s", positive=True)
    V_add = sp.Rational(1, 2) * Vpp * dv**2 + eps_s
    dv_add = sp.solve(sp.diff(V_add, dv), dv)[0]
    V_mult_quad = sp.Rational(1, 2) * Vpp * dv**2 + eps_s * (1 + bet * dv / v_st)
    dv_mult = sp.solve(sp.diff(V_mult_quad, dv), dv)[0]
    V_mult_min = sp.simplify(V_mult_quad.subs(dv, dv_mult))
    frac_abs = sp.simplify((eps_s - V_mult_min) / eps_s)
    njl_pert_exact = (
        dv_add == 0
        and sp.simplify(dv_mult + bet * eps_s / (v_st * Vpp)) == 0
        and sp.simplify(frac_abs - bet**2 * eps_s / (2 * v_st**2 * Vpp)) == 0
    )

    # Jordan-frame metric-action BD gamma_PPN and full Cavendish G_Cav(v) derivative
    v_sym = sp.Symbol("v_sym", positive=True)
    F_f = sp.Function("F_f")(v_sym)
    om_f = sp.Function("om_f")(v_sym)
    F_s, Fp_s, Zv_s = sp.symbols("F_s Fp_s Zv_s", positive=True)
    om_bd = F_s * Zv_s / Fp_s**2
    alpha_E_sq = 1 / (2 * om_bd + 3)
    gamma_from_alpha = sp.simplify((1 - alpha_E_sq) / (1 + alpha_E_sq))
    gamma_bd_std = (1 + om_bd) / (2 + om_bd)
    Gcav_expr = (1 / F_f) * (2 * om_f + 4) / (2 * om_f + 3)
    dlnGcav_dv = sp.simplify(sp.diff(sp.log(Gcav_expr), v_sym))
    dlnGcav_target = -sp.diff(F_f, v_sym) / F_f - 2 * sp.diff(om_f, v_sym) / ((2 * om_f + 4) * (2 * om_f + 3))
    bd_conformal_exact = (
        sp.simplify(gamma_from_alpha - gamma_bd_std) == 0
        and sp.simplify(dlnGcav_dv - dlnGcav_target) == 0
    )

    return {
        "covariant_5d_divT_exact": bool(cov5d_exact),
        "stationary_w_minus1_vs_rad_exact": bool(stationary_eos_exact),
        "njl_additive_and_mult_exact": bool(njl_pert_exact),
        "jordan_bd_gamma_and_Gcav_exact": bool(bd_conformal_exact),
    }


def _schwinger_W(x: float) -> float:
    if x < 1.0e-14:
        return 1.0
    return math.exp(-x) - x * float(spsp.exp1(x))


def _njl_V_eff(v: float, n_chi: int) -> float:
    x = v * v
    if x < 1.0e-14:
        vf = (1.0 - 2.0 * x) / (16.0 * (math.pi ** 2))
    else:
        vf = (math.exp(-x) * (1.0 - x) + x * x * float(spsp.exp1(x))) / (16.0 * (math.pi ** 2))
    return 0.5 * x / P35B_G4_FIXED + float(n_chi) * vf


def _njl_dV(v: float, n_chi: int) -> float:
    return v * (1.0 / P35B_G4_FIXED - (float(n_chi) / (4.0 * (math.pi ** 2))) * _schwinger_W(v * v))


def _njl_d2V(v: float, n_chi: int) -> float:
    x = v * v
    W_v = _schwinger_W(x)
    dW_dx = -float(spsp.exp1(x)) if x > 1.0e-14 else 0.0
    return 1.0 / P35B_G4_FIXED - (float(n_chi) / (4.0 * (math.pi ** 2))) * (W_v + 2.0 * x * dW_dx)


def _njl_p26_F_and_Gcav(v: float, n_chi: int) -> Tuple[float, float, float, float, float]:
    """
    Return (F, Fp, Z_v, omega_BD, G_cav_rel) using Probe 26's EXACT calibration:
      F(v) = M_Pl_red^2(v) / Lambda_grain^2 = C_eff(v) / (96 pi^2),
      C_eff(v) = 2 * N_chi * W(v^2) + c_QED_slab.
    """
    u = v * v
    e1u = float(spsp.exp1(u))
    C = 2.0 * float(n_chi) * _schwinger_W(u) + P35B_C_QED_SLAB
    dC = -4.0 * float(n_chi) * v * e1u
    F = C / (96.0 * (math.pi ** 2))
    Fp = dC / (96.0 * (math.pi ** 2))
    Z_v = (float(n_chi) / (8.0 * (math.pi ** 2))) * (e1u - (2.0 / 3.0) * math.exp(-u))
    om = (F * Z_v) / (Fp * Fp)
    G_cav_rel = (1.0 / F) * (2.0 * om + 4.0) / (2.0 * om + 3.0)
    return F, Fp, Z_v, om, G_cav_rel


def _compute_p35b_branch_witnesses(v_star: float, n_chi: int) -> Tuple[float, float, float]:
    """
    Compute independent numerical FD & nonlinear brentq witnesses used in BOTH
    producer and offline validator (closes Codex H7-B completely!).
    Returns (Vpp_fd_rel_err, dlnGcav_fd_rel_err, frac_abs_test_live_brentq).
    """
    V_star = _njl_V_eff(v_star, n_chi)
    Vpp = _njl_d2V(v_star, n_chi)
    hv = 1.0e-3
    Vpp_fd = (
        -_njl_V_eff(v_star + 2.0 * hv, n_chi)
        + 16.0 * _njl_V_eff(v_star + hv, n_chi)
        - 30.0 * V_star
        + 16.0 * _njl_V_eff(v_star - hv, n_chi)
        - _njl_V_eff(v_star - 2.0 * hv, n_chi)
    ) / (12.0 * hv * hv)
    Vpp_fd_rel_err = abs(Vpp - Vpp_fd) / abs(Vpp)

    # Analytic dlnGcav/dlnv including omega_BD'(v)
    u = v_star * v_star
    e1u = float(spsp.exp1(u))
    F, Fp, Z_v, om, _ = _njl_p26_F_and_Gcav(v_star, n_chi)
    Fpp = (-4.0 * float(n_chi) / (96.0 * (math.pi ** 2))) * (e1u - 2.0 * math.exp(-u))
    Zvp = (float(n_chi) / (8.0 * (math.pi ** 2))) * (-2.0 * math.exp(-u) / v_star + (4.0 / 3.0) * v_star * math.exp(-u))
    omp = om * (Fp / F + Zvp / Z_v - 2.0 * Fpp / Fp)
    dlnGcav_an = v_star * (-Fp / F - 2.0 * omp / ((2.0 * om + 4.0) * (2.0 * om + 3.0)))

    hc = 1.0e-4
    dlnGcav_fd = v_star * (
        math.log(_njl_p26_F_and_Gcav(v_star - 2.0 * hc, n_chi)[4])
        - 8.0 * math.log(_njl_p26_F_and_Gcav(v_star - hc, n_chi)[4])
        + 8.0 * math.log(_njl_p26_F_and_Gcav(v_star + hc, n_chi)[4])
        - math.log(_njl_p26_F_and_Gcav(v_star + 2.0 * hc, n_chi)[4])
    ) / (12.0 * hc)
    dlnGcav_fd_rel_err = abs(dlnGcav_an - dlnGcav_fd) / abs(dlnGcav_an)

    def dV_mult_test(v: float) -> float:
        return _njl_dV(v, n_chi) + 4.0 * P35B_EPS_TEST * ((v / v_star) ** 3) / v_star

    v_mult = float(spo.brentq(dV_mult_test, 1.0e-6, 5.0, xtol=1.0e-14, rtol=1.0e-14))
    V_mult_at_v = _njl_V_eff(v_mult, n_chi) + P35B_EPS_TEST * ((v_mult / v_star) ** 4)
    frac_abs_test_live = ((V_star + P35B_EPS_TEST) - V_mult_at_v) / P35B_EPS_TEST
    return float(Vpp_fd_rel_err), float(dlnGcav_fd_rel_err), float(frac_abs_test_live)


def _analyze_p35b_njl_branch(n_chi: int) -> Dict[str, Any]:
    v_star = float(spo.brentq(lambda v: _njl_dV(v, n_chi), 1.0e-6, 5.0, xtol=1.0e-14, rtol=1.0e-14))
    gap_resid = abs(_njl_dV(v_star, n_chi))
    V_star = _njl_V_eff(v_star, n_chi)
    Vpp = _njl_d2V(v_star, n_chi)

    u = v_star * v_star
    e1u = float(spsp.exp1(u))
    C_eff = 2.0 * float(n_chi) * _schwinger_W(u) + P35B_C_QED_SLAB
    F0, Fp, Z_v, omega_BD, _ = _njl_p26_F_and_Gcav(v_star, n_chi)
    dlnFinv_dlnv = -v_star * (Fp / F0)

    Fpp = (-4.0 * float(n_chi) / (96.0 * (math.pi ** 2))) * (e1u - 2.0 * math.exp(-u))
    Zvp = (float(n_chi) / (8.0 * (math.pi ** 2))) * (-2.0 * math.exp(-u) / v_star + (4.0 / 3.0) * v_star * math.exp(-u))
    omp = omega_BD * (Fp / F0 + Zvp / Z_v - 2.0 * Fpp / Fp)
    dlnGcav_dlnv = v_star * (-Fp / F0 - 2.0 * omp / ((2.0 * omega_BD + 4.0) * (2.0 * omega_BD + 3.0)))

    gamma_PPN_light = (1.0 + omega_BD) / (2.0 + omega_BD)
    cassini_dist_uncert = abs((gamma_PPN_light - 1.0) - P35B_CASSINI_MEAN) / P35B_CASSINI_SIGMA

    # Assumed cosmic roll rate v_dot / v = +H_0 compared against Hofmann & Muller (2018) (7.1 +/- 7.6)e-14 yr^-1
    dGcav_over_G_yr_at_H0 = dlnGcav_dlnv * P35B_H0_PER_YR
    llr_dist_uncert_at_H0 = abs(dGcav_over_G_yr_at_H0 - P35B_LLR_MEAN) / P35B_LLR_SIGMA

    v_add = float(spo.brentq(lambda v: _njl_dV(v, n_chi), 1.0e-6, 5.0, xtol=1.0e-14, rtol=1.0e-14))
    dv_additive = abs(v_add - v_star)

    # Probe 26 pinned cutoff Lambda_grain = 2.328131e19 GeV
    eps_ew = P35B_DV_EW_GEV4 / (P35B_LAM_GRAIN_P26_GEV ** 4)
    frac_abs_ew_b2 = (4.0 / (2.0 * (v_star ** 2) * Vpp)) * eps_ew
    frac_abs_ew_b4 = (16.0 / (2.0 * (v_star ** 2) * Vpp)) * eps_ew

    Vpp_fd_rel_err, dlnGcav_fd_rel_err, frac_abs_test_live = _compute_p35b_branch_witnesses(v_star, n_chi)
    frac_abs_test_analytic = (16.0 / (2.0 * (v_star ** 2) * Vpp)) * P35B_EPS_TEST
    frac_abs_test_rel_err = abs(frac_abs_test_live - frac_abs_test_analytic) / frac_abs_test_analytic

    return {
        "N_chi": int(n_chi),
        "v_star": float(v_star),
        "gap_resid": float(gap_resid),
        "V_star": float(V_star),
        "Vpp_star": float(Vpp),
        "Vpp_fd_rel_err": float(Vpp_fd_rel_err),
        "C_eff": float(C_eff),
        "F0_p26": float(F0),
        "Z_v": float(Z_v),
        "dlnFinv_dlnv": float(dlnFinv_dlnv),
        "dlnGcav_dlnv": float(dlnGcav_dlnv),
        "dlnGcav_fd_rel_err": float(dlnGcav_fd_rel_err),
        "omega_BD_if_light": float(omega_BD),
        "gamma_PPN_if_light": float(gamma_PPN_light),
        "cassini_dist_uncert_if_light": float(cassini_dist_uncert),
        "dGcav_over_G_yr_if_light_at_H0": float(dGcav_over_G_yr_at_H0),
        "llr_dist_uncert_if_light_at_H0": float(llr_dist_uncert_at_H0),
        "dv_additive": float(dv_additive),
        "eps_ew_over_lam4_p26": float(eps_ew),
        "frac_abs_ew_beta2": float(frac_abs_ew_b2),
        "frac_abs_ew_beta4": float(frac_abs_ew_b4),
        "small_pert_eps_test": float(P35B_EPS_TEST),
        "frac_abs_test_live_brentq": float(frac_abs_test_live),
        "frac_abs_test_analytic": float(frac_abs_test_analytic),
        "frac_abs_test_rel_err": float(frac_abs_test_rel_err),
    }


def run_p35b() -> Dict[str, Any]:
    sym = _p35b_sympy_proofs()
    br_n9 = _analyze_p35b_njl_branch(9)
    br_n12 = _analyze_p35b_njl_branch(12)
    res: Dict[str, Any] = {
        "module": "P35B",
        "sympy": sym,
        "p26_calibration": {
            "C_eff": float(P35B_C_EFF_P26),
            "F0_eq_C_over_96pi2": float(P35B_C_EFF_P26 / (96.0 * (math.pi ** 2))),
            "lam_grain_over_Mpl_red": float(P35B_LAM_OVER_MPL_P26),
            "lam_grain_GeV": float(P35B_LAM_GRAIN_P26_GEV),
        },
        "N9_branch": br_n9,
        "N12_branch": br_n12,
    }
    res["passed"] = _check_p35b(res)
    return res


# =============================================================================
# MODULE P35C: CANDIDATE 5C — TELEPARALLEL & HORNDESKI SELF-TUNING + 8x5 MATRIX
# =============================================================================

def _teleparallel_series(
    e_mat: sp.Matrix, coords: List[sp.Symbol], eps_sym: sp.Symbol, order: int = 2
) -> Tuple[sp.Expr, sp.Matrix, sp.Matrix, List[sp.Expr], List[sp.Expr], sp.Expr]:
    eta = sp.diag(-1, 1, 1, 1)
    e0 = e_mat.subs(eps_sym, 0)
    e0_inv = e0.inv()
    delta = sp.expand(e_mat - e0)
    M = sp.expand(e0_inv * delta)
    M2m = sp.expand(M * M)

    def trunc(ex: sp.Expr) -> sp.Expr:
        return sp.expand(sp.series(ex, eps_sym, 0, order + 1).removeO())

    E_inv = ((sp.eye(4) - M + M2m) * e0_inv).applyfunc(trunc)
    g = (e_mat.T * eta * e_mat).applyfunc(trunc)
    g_inv = (E_inv * eta * E_inv.T).applyfunc(trunc)
    det_e = trunc(e_mat.det())

    Ta = [
        [
            [trunc(sp.diff(e_mat[A, nu], coords[mu]) - sp.diff(e_mat[A, mu], coords[nu])) for nu in range(4)]
            for mu in range(4)
        ]
        for A in range(4)
    ]
    Tlam = [
        [
            [trunc(sum(E_inv[lam, A] * Ta[A][mu][nu] for A in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for lam in range(4)
    ]
    Tv_dn = [trunc(sum(Tlam[nu][nu][mu] for nu in range(4))) for mu in range(4)]
    Tv_up = [trunc(sum(g_inv[mu, nu] * Tv_dn[nu] for nu in range(4))) for mu in range(4)]
    T_ddd = [
        [
            [trunc(sum(g[rho, lam] * Tlam[lam][mu][nu] for lam in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    T_uuu = [
        [
            [
                trunc(
                    sum(
                        g_inv[mu, al] * g_inv[nu, be] * Tlam[rho][al][be]
                        for al in range(4)
                        for be in range(4)
                    )
                )
                for nu in range(4)
            ]
            for mu in range(4)
        ]
        for rho in range(4)
    ]
    t1 = sp.Rational(1, 4) * sum(
        T_uuu[r][m][n] * T_ddd[r][m][n] for r in range(4) for m in range(4) for n in range(4)
    )
    t2 = sp.Rational(1, 2) * sum(
        T_uuu[r][m][n] * T_ddd[n][m][r] for r in range(4) for m in range(4) for n in range(4)
    )
    t3 = -sum(Tv_dn[m] * Tv_up[m] for m in range(4))
    return det_e, g, g_inv, Tv_dn, Tv_up, trunc(t1 + t2 + t3)


def _einstein_tensor_series(
    g: sp.Matrix, coords: List[sp.Symbol], eps_sym: sp.Symbol, order: int = 2
) -> Tuple[sp.Expr, sp.Matrix, sp.Expr, sp.Matrix]:
    g0 = g.subs(eps_sym, 0)
    g0_inv = g0.inv()
    dg = sp.expand(g - g0)
    M = sp.expand(g0_inv * dg)
    M2m = sp.expand(M * M)

    def trunc(ex: sp.Expr) -> sp.Expr:
        return sp.expand(sp.series(ex, eps_sym, 0, order + 1).removeO())

    ginv = ((sp.eye(4) - M + M2m) * g0_inv).applyfunc(trunc)
    det_g = trunc(-g.det())
    sqrt_mg = trunc(sp.sqrt(det_g))

    Gam = [
        [
            [
                trunc(
                    sp.Rational(1, 2)
                    * sum(
                        ginv[lam, rh]
                        * (
                            sp.diff(g[rh, mu], coords[nu])
                            + sp.diff(g[rh, nu], coords[mu])
                            - sp.diff(g[mu, nu], coords[rh])
                        )
                        for rh in range(4)
                    )
                )
                for nu in range(4)
            ]
            for mu in range(4)
        ]
        for lam in range(4)
    ]

    Ric = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(mu, 4):
            val = sum(
                sp.diff(Gam[rh][mu][nu], coords[rh]) - sp.diff(Gam[rh][mu][rh], coords[nu])
                for rh in range(4)
            )
            val += sum(
                Gam[rh][rh][si] * Gam[si][mu][nu] - Gam[rh][nu][si] * Gam[si][mu][rh]
                for rh in range(4)
                for si in range(4)
            )
            val = trunc(val)
            Ric[mu, nu] = val
            Ric[nu, mu] = val

    R_sc = trunc(sum(ginv[m, n] * Ric[m, n] for m in range(4) for n in range(4)))
    G_dn = (Ric - sp.Rational(1, 2) * R_sc * g).applyfunc(trunc)
    G_up = (ginv * G_dn * ginv).applyfunc(trunc)
    return sqrt_mg, ginv, R_sc, G_up


def _p35c_sympy_proofs() -> Dict[str, Any]:
    """
    Complete raw SymPy derivation suite for Candidate 5C (18 boolean proofs + exact constants):
      5C-1 (Algebraic F(T, q)): coupled (T, q) Friedmann F - 2 T F_T and EL_q F_q = mu;
            b(q) sqrt(T) drops from Friedmann & vanishes in EL_q at T=0;
            sublinear 0 < alpha < 1/2 vanishes in Friedmann while -2 F_T diverges;
            positive-coeff singular +T^{-1/2} has -2 F_T = +T^{-3/2} > 0 and G_eff(T->0^+) == 0.
      5C-2 (Fab-Four John): Friedmann, q_dec -> 2, exact 4x4 TT K_GW=(M2/2)(1-y_J), c_GW^2=(1+y_J)/(1-y_J).
      5C-3a (Teleparallel torsion-vector in Weitzenbock gauge):
            Exact luminal massless TT GWs (exp vs linear + EL_a == 0);
            FULL 5x5 Hermitian metric+boost+scalar (Phi, Psi, B, b, ds) flat-background matrix:
              zero quadratic b^2 terms, exact 1D time-diff nullspace (rank 4), AND identical
              gauge-invariant tachyon pole omega^2 = -c_K^2 sd0^6 / (4 M2^2) < 0 across ALL
              three valid gauge fixings (Phi=0, B=0, ds=0)!
            EXACT 3D Cartesian (x, y, z) static weak-field star with 3D boost vec_b(x,y,z):
              free boost forces lap_Phi == lap_Psi == 0 (zero Newtonian gravity!),
              frozen boost b=0 forces lap_Phi = 2 rho_m/(3 M2), lap_Psi = rho_m/(3 M2) => gamma_PPN == 1/2!
      5C-3b (Pure shift-symmetric Cubic Galileon / KGB -alpha X^n Box s):
            Exact FLRW IBP match to 5C-3a, exact raw 2-fluid ADM eigenmodes {1/3,
            (16 Om_r - x^2 + 16 x + 8)/(3(x+4)^2)}, exact radiation-present ceiling
            x_max(Om_r) = 8 + sqrt(72 + 16 Om_r) & vacuum ceiling x_max(0) = 8 + 6 sqrt(2),
            and general-n > 0 vacuum limits q_dec -> 6n + 2 & c_s^2 -> -1/3.
    """
    t, x_c, y_c, z_c, eps = sp.symbols("t x_c y_c z_c eps", real=True)
    k = sp.Symbol("k", positive=True)
    M2, cK, cJ, c3, dV = sp.symbols("M2 cK cJ c3 dV", positive=True)
    H, Hd, sd, sdd, x_s, y_j, Om, w = sp.symbols("H Hd sd sdd x_s y_j Om w", real=True)
    a = sp.Function("a")(t)
    N = sp.Function("N")(t)
    s = sp.Function("s")(t)
    hp = sp.Function("hp")(t, z_c)
    hx = sp.Function("hx")(t, z_c)

    # --- 5C-1: Coupled Algebraic Teleparallel F(T, q) ---
    T_s, q_s, mu_s, Vh_s = sp.symbols("T_s q_s mu_s Vh_s", real=True)
    T_pos = sp.Symbol("T_pos", positive=True)
    F_fn = sp.Function("F")(T_s, q_s)
    b_fn_q = sp.Function("b_fn_q")(q_s)
    T_flrw = 6 * sp.diff(a, t) ** 2 / (N ** 2 * a ** 2)
    L_fTq = N * a ** 3 * (F_fn.subs(T_s, T_flrw) - mu_s * q_s - Vh_s)
    EL_N_fTq = sp.simplify(
        sp.diff(L_fTq, N).subs(N, 1).subs(sp.diff(a, t) ** 2, T_s * a ** 2 / 6).doit() / a ** 3
    )
    EL_q_fTq = sp.simplify(
        sp.diff(L_fTq, q_s).subs(N, 1).subs(sp.diff(a, t) ** 2, T_s * a ** 2 / 6).doit() / a ** 3
    )
    fTq_coupled_exact = (
        sp.simplify(EL_N_fTq - (F_fn - 2 * T_s * sp.diff(F_fn, T_s) - mu_s * q_s - Vh_s)) == 0
        and sp.simplify(EL_q_fTq - (sp.diff(F_fn, q_s) - mu_s)) == 0
    )
    # b(q)*sqrt(T): drops identically from Friedmann AND vanishes in EL_q at T -> 0^+
    F_sqrt = b_fn_q * sp.sqrt(T_pos)
    sqrt_T_drops_out = (
        sp.simplify(F_sqrt - 2 * T_pos * sp.diff(F_sqrt, T_pos)) == 0
        and sp.limit(sp.diff(F_sqrt, q_s), T_pos, 0, "+") == 0
    )
    # Sublinear non-analytic counterexample (Codex R2): F = mu*q + (q-1)^2/2 - T/2 - T^{1/4}
    # Gives q=1 and V_h = (T - T^{1/4})/2 => small negative load admits nonlinear T ~ 16 V_h^4
    # with positive divergent -2 F_T = 1 + (1/2) T^{-3/4} > 0 (weak-field force law remains open!)
    eps_t = sp.Symbol("eps_t", positive=True)
    F_sub = mu_s * q_s + sp.Rational(1, 2) * (q_s - 1) ** 2 - sp.Rational(1, 2) * T_pos - T_pos ** sp.Rational(1, 4)
    elq_sub = sp.simplify(sp.diff(F_sub, q_s) - mu_s)
    lapse_sub = sp.simplify((F_sub - 2 * T_pos * sp.diff(F_sub, T_pos) - mu_s * q_s).subs({q_s: 1, T_pos: eps_t ** 4}))
    neg2FT_sub = sp.simplify((-2 * sp.diff(F_sub, T_pos)).subs(T_pos, eps_t ** 4))
    sublin_counterexample_exact = (
        sp.simplify(elq_sub - (q_s - 1)) == 0
        and sp.simplify(lapse_sub - (eps_t ** 4 - eps_t) / 2) == 0
        and sp.simplify(neg2FT_sub - (1 + 1 / (2 * eps_t ** 3))) == 0
    )
    # Positive-coeff singular F = +T^{-1/2}: -2 F_T = +T^{-3/2} > 0, inverse background coeff T^{3/2} -> 0^+
    F_sing = +T_pos ** (-sp.Rational(1, 2))
    neg2FT_sing = sp.simplify(-2 * sp.diff(F_sing, T_pos))
    inv_neg2FT_sing = sp.simplify(1 / neg2FT_sing)
    sing_inv_FT_vanishes = (
        sp.simplify(neg2FT_sing - T_pos ** (-sp.Rational(3, 2))) == 0
        and sp.limit(inv_neg2FT_sing, T_pos, 0, "+") == 0
    )

    # --- 5C-2: Fab-Four John ---
    L_john = (
        -3 * M2 * a * sp.diff(a, t) ** 2 / N
        + 3 * cJ * a * sp.diff(a, t) ** 2 * sp.diff(s, t) ** 2 / N ** 3
        - N * a ** 3 * dV
    )
    EL_N_j = sp.simplify(sp.diff(L_john, N).subs(N, 1) / a ** 3)
    john_fried_exact = (
        sp.simplify(
            EL_N_j.subs({sp.diff(a, t): a * H, cJ * sp.diff(s, t) ** 2: M2 * y_j})
            - (3 * M2 * H ** 2 * (1 - 3 * y_j) - dV)
        )
        == 0
    )
    sdd_j = -sd * (3 * H ** 2 + 2 * Hd) / H
    ray_j = (
        6 * M2 * (Hd + H ** 2) + 3 * M2 * H ** 2
        - 6 * cJ * sd ** 2 * (Hd + H ** 2) - 3 * cJ * sd ** 2 * H ** 2 - 12 * cJ * H * sd * sdd_j
        - (9 * M2 * H ** 2 - 27 * cJ * H ** 2 * sd ** 2 - 9 * M2 * H ** 2 * Om)
        + 9 * M2 * H ** 2 * Om * w
    )
    Hd_j = sp.simplify(sp.solve(ray_j.subs(cJ * sd ** 2, M2 * y_j), Hd)[0])
    q_dec_j = sp.factor(-1 - Hd_j / H ** 2)
    john_qdec_lim_2 = sp.simplify(sp.limit(q_dec_j, y_j, sp.oo) - 2) == 0

    H2_tt = sp.Matrix([[hp, hx], [hx, -hp]])
    G2_exp = sp.eye(2) + eps * H2_tt + sp.Rational(1, 2) * eps ** 2 * (hp ** 2 + hx ** 2) * sp.eye(2)
    g_tt = sp.Matrix(
        [
            [-1, 0, 0, 0],
            [0, a ** 2 * G2_exp[0, 0], a ** 2 * G2_exp[0, 1], 0],
            [0, a ** 2 * G2_exp[1, 0], a ** 2 * G2_exp[1, 1], 0],
            [0, 0, 0, a ** 2],
        ]
    )
    sg_tt, _, R_tt, Gup_tt = _einstein_tensor_series(g_tt, [t, x_c, y_c, z_c], eps, order=2)
    L_j_tt = sg_tt * ((M2 / 2) * R_tt + cJ * Gup_tt[0, 0] * sp.diff(s, t) ** 2 - dV)
    L2_j_tt = sp.expand(sp.series(L_j_tt, eps, 0, 3).removeO().coeff(eps, 2))
    EL_hp = sp.expand(
        sp.diff(L2_j_tt, hp)
        - sp.diff(sp.diff(L2_j_tt, sp.diff(hp, t)), t)
        - sp.diff(sp.diff(L2_j_tt, sp.diff(hp, z_c)), z_c)
        + sp.diff(sp.diff(L2_j_tt, sp.diff(hp, t, 2)), t, 2)
        + sp.diff(sp.diff(L2_j_tt, sp.diff(hp, z_c, 2)), z_c, 2)
    )
    c_hptt = sp.simplify(EL_hp.coeff(sp.diff(hp, t, 2)))
    c_hpzz = sp.simplify(EL_hp.coeff(sp.diff(hp, z_c, 2)))
    a_pos = sp.Symbol("a_pos", positive=True)
    c_GW2_john = sp.simplify((-c_hpzz * a ** 2 / c_hptt).subs({cJ * sp.diff(s, t) ** 2: M2 * y_j, a: a_pos}))
    K_GW_john_rel = sp.simplify((-2 * c_hptt / (M2 * a ** 3)).subs({cJ * sp.diff(s, t) ** 2: M2 * y_j, a: a_pos}))
    john_tt_exact = (
        sp.simplify(c_GW2_john - (1 + y_j) / (1 - y_j)) == 0
        and sp.simplify(K_GW_john_rel - (1 - y_j)) == 0
    )

    # --- 5C-3a: Teleparallel Torsion-Vector (Weitzenbock gauge) ---
    # (i) Exact exponential TT tetrad vs linear TT + background EL_a
    U_exp = sp.eye(2) + (eps / 2) * H2_tt + (eps ** 2 / 8) * (hp ** 2 + hx ** 2) * sp.eye(2)
    e_tt_exp = sp.Matrix(
        [
            [1, 0, 0, 0],
            [0, a * U_exp[0, 0], a * U_exp[0, 1], 0],
            [0, a * U_exp[1, 0], a * U_exp[1, 1], 0],
            [0, 0, 0, a],
        ]
    )
    det_e, _, _, _, Tv_up_e, T_sc_e = _teleparallel_series(e_tt_exp, [t, x_c, y_c, z_c], eps, order=2)
    L_tvec_exp = det_e * (-M2 / 2 * T_sc_e + cK * (sp.diff(s, t) ** 2) * (Tv_up_e[0] * sp.diff(s, t)) / 3 - dV)
    L2_tvec_exp = sp.expand(sp.series(L_tvec_exp, eps, 0, 3).removeO().coeff(eps, 2))
    L2_tegr_target = (M2 * a / 4) * (
        a ** 2 * (sp.diff(hp, t) ** 2 + sp.diff(hx, t) ** 2) - (sp.diff(hp, z_c) ** 2 + sp.diff(hx, z_c) ** 2)
    )
    tvec_tt_luminal_exact = sp.simplify(L2_tvec_exp - L2_tegr_target) == 0

    e_tt_lin = sp.Matrix(
        [
            [1, 0, 0, 0],
            [0, a * (1 + eps * hp / 2), a * (eps * hx / 2), 0],
            [0, a * (eps * hx / 2), a * (1 - eps * hp / 2), 0],
            [0, 0, 0, a],
        ]
    )
    det_l, _, _, _, Tv_up_l, T_sc_l = _teleparallel_series(e_tt_lin, [t, x_c, y_c, z_c], eps, order=2)
    L_tvec_lin = det_l * (-M2 / 2 * T_sc_l + cK * (sp.diff(s, t) ** 2) * (Tv_up_l[0] * sp.diff(s, t)) / 3 - dV)
    L2_tvec_lin = sp.expand(sp.series(L_tvec_lin, eps, 0, 3).removeO().coeff(eps, 2))
    L0_bg = sp.expand(L_tvec_exp.subs(eps, 0))
    EL_a_bg = sp.diff(L0_bg, a) - sp.diff(sp.diff(L0_bg, sp.diff(a, t)), t)
    da_eff = -a * (hp ** 2 + hx ** 2) / 12
    tvec_lin_vs_exp_exact = (
        sp.simplify((L2_tvec_lin - L2_tvec_exp) - (da_eff * EL_a_bg + sp.diff(da_eff * sp.diff(L0_bg, sp.diff(a, t)), t)))
        == 0
    )

    # (ii) FULL 5x5 Hermitian metric+boost+scalar (Phi, Psi, B, b, ds) flat-background dispersion matrix!
    sd0_s, om_s, rho_m_s = sp.symbols("sd0_s om_s rho_m_s", real=True)
    Phi_f = sp.Function("Phi_f")(t, z_c)
    Psi_f = sp.Function("Psi_f")(t, z_c)
    B_f = sp.Function("B_f")(t, z_c)
    b_f = sp.Function("b_f")(t, z_c)
    ds_f = sp.Function("ds_f")(t, z_c)
    L_bt = sp.Matrix(
        [
            [1 + eps ** 2 * b_f ** 2 / 2, 0, 0, eps * b_f],
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [eps * b_f, 0, 0, 1 + eps ** 2 * b_f ** 2 / 2],
        ]
    )
    e_m5 = sp.Matrix(
        [
            [1 + eps * Phi_f, 0, 0, eps * B_f],
            [0, 1 - eps * Psi_f, 0, 0],
            [0, 0, 1 - eps * Psi_f, 0],
            [0, 0, 0, 1 - eps * Psi_f],
        ]
    )
    e_tot5 = (L_bt * e_m5).applyfunc(lambda ex: sp.expand(sp.series(ex, eps, 0, 3).removeO()))
    coords4 = [t, x_c, y_c, z_c]
    det5, _, ginv5, _, Tvu5, Tsc5 = _teleparallel_series(e_tot5, coords4, eps, order=2)
    s_t5 = sd0_s * t + eps * ds_f
    X2_5 = sp.expand(
        sp.series(
            -sum(ginv5[m, n] * sp.diff(s_t5, coords4[m]) * sp.diff(s_t5, coords4[n]) for m in range(4) for n in range(4)),
            eps, 0, 3,
        ).removeO()
    )
    Tds_5 = sp.expand(
        sp.series(sum(Tvu5[m] * sp.diff(s_t5, coords4[m]) for m in range(4)), eps, 0, 3).removeO()
    )
    L2_5 = sp.expand(
        sp.series(det5 * (-M2 / 2 * Tsc5 + cK * X2_5 * Tds_5 / 3), eps, 0, 3).removeO().coeff(eps, 2)
    )
    boost_zero_quad_full = all(
        sp.diff(L2_5, u, v) == 0
        for u in (b_f, sp.diff(b_f, t), sp.diff(b_f, z_c))
        for v in (b_f, sp.diff(b_f, t), sp.diff(b_f, z_c))
    )
    fields5 = [Phi_f, Psi_f, B_f, b_f, ds_f]
    amps5 = sp.symbols("P0 S0 B0 b0 D0")
    M5 = sp.zeros(5, 5)
    for row_i, ff in enumerate(fields5):
        el5 = (
            sp.diff(L2_5, ff)
            - sp.diff(sp.diff(L2_5, sp.diff(ff, t)), t)
            - sp.diff(sp.diff(L2_5, sp.diff(ff, z_c)), z_c)
        )
        sub5 = {}
        for g_f, aa in zip(fields5, amps5):
            sub5[sp.diff(g_f, t, 2)] = -(om_s ** 2) * aa
            sub5[sp.diff(g_f, z_c, 2)] = -(k ** 2) * aa
            sub5[sp.diff(g_f, t, z_c)] = om_s * k * aa
            sub5[sp.diff(g_f, t)] = -sp.I * om_s * aa
            sub5[sp.diff(g_f, z_c)] = sp.I * k * aa
            sub5[g_f] = aa
        el5_k = sp.expand(el5.subs(sub5))
        for col_j, aa in enumerate(amps5):
            M5[row_i, col_j] = sp.simplify(el5_k.coeff(aa))
    m5_hermitian = sp.simplify(M5 - M5.H) == sp.zeros(5, 5)
    null5 = M5.nullspace()
    # Check exact time-diffeomorphism null vector [-I*om/sd0, 0, I*k/sd0, 0, 1]
    tvec_5x5_rank4_diff_null = (
        len(null5) == 1
        and sp.simplify(M5 * sp.Matrix([-sp.I * om_s / sd0_s, 0, sp.I * k / sd0_s, 0, 1])) == sp.zeros(5, 1)
    )
    # Check all three valid gauge fixings (drop 0: Phi=0, drop 2: B=0, drop 4: ds=0) give IDENTICAL tachyon pole!
    tach_fac = 4 * M2 ** 2 * om_s ** 2 + cK ** 2 * sd0_s ** 6
    d_drop0 = sp.simplify(M5.extract([1, 2, 3, 4], [1, 2, 3, 4]).det() - sp.Rational(4, 9) * cK ** 2 * k ** 4 * om_s ** 2 * sd0_s ** 4 * tach_fac)
    d_drop2 = sp.simplify(M5.extract([0, 1, 3, 4], [0, 1, 3, 4]).det() - sp.Rational(4, 9) * cK ** 2 * k ** 6 * sd0_s ** 4 * tach_fac)
    d_drop4 = sp.simplify(M5.extract([0, 1, 2, 3], [0, 1, 2, 3]).det() - sp.Rational(4, 9) * cK ** 2 * k ** 4 * sd0_s ** 6 * tach_fac)
    tvec_5x5_gauge_inv_tachyon = (
        m5_hermitian and boost_zero_quad_full and tvec_5x5_rank4_diff_null
        and d_drop0 == 0 and d_drop2 == 0 and d_drop4 == 0
    )

    # (iii) Exact 3D Cartesian (x, y, z) static weak-field star with 3D Weitzenbock boost vec_b(x,y,z)
    Phi3 = sp.Function("Phi3")(x_c, y_c, z_c)
    Psi3 = sp.Function("Psi3")(x_c, y_c, z_c)
    bx3 = sp.Function("bx3")(x_c, y_c, z_c)
    by3 = sp.Function("by3")(x_c, y_c, z_c)
    bz3 = sp.Function("bz3")(x_c, y_c, z_c)
    ds3 = sp.Function("ds3")(x_c, y_c, z_c)
    bv3 = [bx3, by3, bz3]
    b2_3 = bx3 ** 2 + by3 ** 2 + bz3 ** 2
    L_b3 = sp.Matrix(
        4, 4,
        lambda i, j: (1 + eps ** 2 * b2_3 / 2)
        if (i == 0 and j == 0)
        else (eps * bv3[j - 1])
        if (i == 0 and j > 0)
        else (eps * bv3[i - 1])
        if (i > 0 and j == 0)
        else ((1 if i == j else 0) + eps ** 2 * bv3[i - 1] * bv3[j - 1] / 2),
    )
    e_diag3 = sp.diag(1 + eps * Phi3, 1 - eps * Psi3, 1 - eps * Psi3, 1 - eps * Psi3)
    e_3d = (L_b3 * e_diag3).applyfunc(lambda ex: sp.expand(sp.series(ex, eps, 0, 3).removeO()))
    # Fast Neumann inverse & Tv_up only (TEGR -M2/2 T_sc is boost-invariant = -2 M2 grad Phi.grad Psi + M2 |grad Psi|^2)
    M3m = sp.expand(e_3d - sp.eye(4))
    trunc2 = lambda ex: sp.expand(sp.series(ex, eps, 0, 3).removeO())
    E3i = (sp.eye(4) - M3m + M3m * M3m).applyfunc(trunc2)
    eta4 = sp.diag(-1, 1, 1, 1)
    gi3 = (E3i * eta4 * E3i.T).applyfunc(trunc2)
    de3 = trunc2(e_3d.det())
    Ta3 = [
        [
            [trunc2(sp.diff(e_3d[A, nu], coords4[mu]) - sp.diff(e_3d[A, mu], coords4[nu])) for nu in range(4)]
            for mu in range(4)
        ]
        for A in range(4)
    ]
    Tlam3 = [
        [
            [trunc2(sum(E3i[lam, A] * Ta3[A][mu][nu] for A in range(4))) for nu in range(4)]
            for mu in range(4)
        ]
        for lam in range(4)
    ]
    Tvd3 = [trunc2(sum(Tlam3[nu][nu][mu] for nu in range(4))) for mu in range(4)]
    Tvu3 = [trunc2(sum(gi3[mu, nu] * Tvd3[nu] for nu in range(4))) for mu in range(4)]
    s3_tot = sd0_s * t + eps * ds3
    X2_3 = trunc2(-sum(gi3[m, n] * sp.diff(s3_tot, coords4[m]) * sp.diff(s3_tot, coords4[n]) for m in range(4) for n in range(4)))
    Tds_3 = trunc2(sum(Tvu3[m] * sp.diff(s3_tot, coords4[m]) for m in range(4)))
    L2_3_tvec = sp.expand(trunc2(de3 * cK * X2_3 * Tds_3 / 3).coeff(eps, 2))
    L2_3_tegr = sum(
        -2 * M2 * sp.diff(Phi3, c) * sp.diff(Psi3, c) + M2 * sp.diff(Psi3, c) ** 2
        for c in (x_c, y_c, z_c)
    )
    L2_3_tot = L2_3_tegr + L2_3_tvec - rho_m_s * Phi3

    def el3d(L_ex: sp.Expr, f_ex: sp.Expr) -> sp.Expr:
        v_el = sp.diff(L_ex, f_ex)
        for c_var in (x_c, y_c, z_c):
            v_el -= sp.diff(sp.diff(L_ex, sp.diff(f_ex, c_var)), c_var)
        return sp.simplify(v_el)

    lap_P = sum(sp.diff(Phi3, c, 2) for c in (x_c, y_c, z_c))
    lap_S = sum(sp.diff(Psi3, c, 2) for c in (x_c, y_c, z_c))
    lap_D = sum(sp.diff(ds3, c, 2) for c in (x_c, y_c, z_c))
    div_B = sp.diff(bx3, x_c) + sp.diff(by3, y_c) + sp.diff(bz3, z_c)

    el3_bx = el3d(L2_3_tot, bx3)
    el3_by = el3d(L2_3_tot, by3)
    el3_bz = el3d(L2_3_tot, bz3)
    el3_ds = el3d(L2_3_tot, ds3)
    el3_Phi = el3d(L2_3_tot, Phi3)
    el3_Psi = el3d(L2_3_tot, Psi3)

    # Verify exact 3D matched star linear system & BOTH solutions (free boost vs frozen boost b=0)
    lp_s, ls_s, db_s, ld_s = sp.symbols("lp_s ls_s db_s ld_s", real=True)
    eq_P_lin = 2 * M2 * ls_s + sp.Rational(2, 3) * cK * sd0_s ** 3 * db_s + sp.Rational(1, 3) * cK * sd0_s ** 2 * ld_s - rho_m_s
    eq_S_lin = 2 * M2 * (lp_s - ls_s) + sp.Rational(2, 3) * cK * sd0_s ** 3 * db_s - sp.Rational(2, 3) * cK * sd0_s ** 2 * ld_s
    sol3_free = sp.solve([eq_P_lin, eq_S_lin, lp_s + ls_s, lp_s - 2 * ls_s], [lp_s, ls_s, db_s, ld_s])
    sol3_b0 = sp.solve([eq_P_lin.subs(db_s, 0), eq_S_lin.subs(db_s, 0), lp_s - 2 * ls_s], [lp_s, ls_s, ld_s])
    tvec_3d_star_exact = (
        sp.simplify(el3_bx + 2 * cK * sd0_s ** 3 * (sp.diff(Phi3, x_c) + sp.diff(Psi3, x_c)) / 3) == 0
        and sp.simplify(el3_by + 2 * cK * sd0_s ** 3 * (sp.diff(Phi3, y_c) + sp.diff(Psi3, y_c)) / 3) == 0
        and sp.simplify(el3_bz + 2 * cK * sd0_s ** 3 * (sp.diff(Phi3, z_c) + sp.diff(Psi3, z_c)) / 3) == 0
        and sp.simplify(el3_ds - cK * sd0_s ** 2 * (lap_P - 2 * lap_S) / 3) == 0
        and sp.simplify(el3_Phi - (2 * M2 * lap_S + sp.Rational(2, 3) * cK * sd0_s ** 3 * div_B + sp.Rational(1, 3) * cK * sd0_s ** 2 * lap_D - rho_m_s)) == 0
        and sp.simplify(el3_Psi - (2 * M2 * (lap_P - lap_S) + sp.Rational(2, 3) * cK * sd0_s ** 3 * div_B - sp.Rational(2, 3) * cK * sd0_s ** 2 * lap_D)) == 0
        and sol3_free.get(lp_s) == 0
        and sol3_free.get(ls_s) == 0
        and sp.simplify(sol3_b0[ls_s] / sol3_b0[lp_s] - sp.Rational(1, 2)) == 0
    )

    # --- 5C-3b: Pure Shift-Symmetric Cubic Galileon / KGB (-alpha X^n Box s, zero c_2 X) ---
    sd_t = sp.diff(s, t)
    ad_t = sp.diff(a, t)
    X_flrw = sd_t ** 2 / (2 * N ** 2)
    Box_flrw = -(1 / (N * a ** 3)) * sp.diff(a ** 3 * sd_t / N, t)
    L3_raw = N * a ** 3 * (-c3 * X_flrw * Box_flrw)
    L3_first = c3 * a ** 2 * ad_t * sd_t ** 3 / N ** 3
    gal_ibp_exact = sp.simplify(L3_raw - L3_first - sp.diff(c3 * a ** 3 * sd_t ** 3 / (6 * N ** 3), t)) == 0

    # Exact raw 2-fluid ADM (Cubic Galileon + radiation fluid P(Y) = al_r Y^2, w = 1/3)
    al_r, sigd_s = sp.symbols("al_r sigd_s", positive=True)
    sig = sp.Function("sig")(t)
    Phi_a = sp.Function("Phi_a")(t, z_c)
    zeta_a = sp.Function("zeta_a")(t, z_c)
    chi_a = sp.Function("chi_a")(t, z_c)
    dsig_a = sp.Function("dsig_a")(t, z_c)

    N_adm = 1 + eps * Phi_a
    gam_f = a ** 2 * (1 + 2 * eps * zeta_a + 2 * eps ** 2 * zeta_a ** 2)
    sqrt_g = a ** 3 * (1 + 3 * eps * zeta_a + sp.Rational(9, 2) * eps ** 2 * zeta_a ** 2)
    Nz = eps * sp.diff(chi_a, z_c) / a ** 2
    N_z_dn = gam_f * Nz
    D1N1 = eps * sp.diff(zeta_a, z_c) * N_z_dn
    D3N3 = sp.diff(N_z_dn, z_c) - eps * sp.diff(zeta_a, z_c) * N_z_dn
    dt_gam = sp.diff(gam_f, t)
    K1u = (dt_gam - 2 * D1N1) / (2 * N_adm * gam_f)
    K3u = (dt_gam - 2 * D3N3) / (2 * N_adm * gam_f)
    K_tr = 2 * K1u + K3u
    KijKij = 2 * K1u ** 2 + K3u ** 2
    R3 = -2 / gam_f * (2 * eps * sp.diff(zeta_a, z_c, 2) + eps ** 2 * sp.diff(zeta_a, z_c) ** 2)
    n_dot_f = (1 / N_adm) * sp.diff(sd_t / N_adm, t) - (Nz / N_adm) * sp.diff(sd_t / N_adm, z_c)
    Box_adm = -n_dot_f - (sd_t / N_adm) * K_tr

    sig_tot = sig + eps * dsig_a
    sig_t = sp.diff(sig_tot, t)
    sig_z = sp.diff(sig_tot, z_c)
    Y_adm = (sig_t - Nz * sig_z) ** 2 / (2 * N_adm ** 2) - sig_z ** 2 / (2 * gam_f)
    L_2f = N_adm * sqrt_g * (
        (M2 / 2) * (R3 + KijKij - K_tr ** 2)
        - c3 * (sd_t ** 2 / (2 * N_adm ** 2)) * Box_adm
        - dV
        + al_r * Y_adm ** 2
    )
    L2_2f = sp.expand(sp.series(L_2f, eps, 0, 3).removeO().coeff(eps, 2))
    fPhi = sp.Function("fPhi")(t)
    fze = sp.Function("fze")(t)
    fch = sp.Function("fch")(t)
    fds = sp.Function("fds")(t)
    L2_cos = L2_2f.subs(
        {
            Phi_a: fPhi * sp.cos(k * z_c),
            zeta_a: fze * sp.cos(k * z_c),
            chi_a: fch * sp.cos(k * z_c),
            dsig_a: fds * sp.cos(k * z_c),
        }
    ).doit()
    L2_avg = sp.expand(2 * sp.integrate(L2_cos, (z_c, 0, 2 * sp.pi / k)) * k / (2 * sp.pi))
    c_PP = sp.diff(L2_avg, sp.diff(fPhi, t), fPhi)
    c_zP = sp.diff(L2_avg, sp.diff(fPhi, t), fze)
    c_dP = sp.diff(L2_avg, sp.diff(fPhi, t), fds)
    L2_ibp = sp.expand(
        L2_avg - sp.diff(sp.Rational(1, 2) * c_PP * fPhi ** 2 + c_zP * fze * fPhi + c_dP * fds * fPhi, t)
    )
    Hd_2f = -H ** 2 * (8 * Om + 9 * x_s) / (x_s + 4)
    subs_2f = {
        sp.diff(a, t, 2): a * (Hd_2f + H ** 2),
        sp.diff(a, t): a * H,
        sp.diff(s, t, 2): -sd * (3 * H ** 2 + Hd_2f) / (2 * H),
        sp.diff(s, t): sd,
        sp.diff(sig, t, 2): -H * sigd_s,
        sp.diff(sig, t): sigd_s,
        dV: 3 * M2 * H ** 2 * (1 - x_s - Om),
    }
    L2_bg = sp.simplify(
        L2_ibp.subs(subs_2f).subs({al_r: 4 * M2 * H ** 2 * Om / sigd_s ** 4, c3: M2 * H * x_s / sd ** 3})
    )
    sol_2f = sp.solve([sp.diff(L2_bg, fch), sp.diff(L2_bg, fPhi)], [fPhi, fch])
    L2_red = sp.simplify(L2_bg.subs(sol_2f))
    fzed = sp.diff(fze, t)
    fdsd = sp.diff(fds, t)
    K11 = sp.simplify(sp.diff(L2_red, fzed, 2) / (2 * a ** 3))
    K12 = sp.simplify(sp.diff(L2_red, fzed, fdsd) / (2 * a ** 3))
    K22 = sp.simplify(sp.diff(L2_red, fdsd, 2) / (2 * a ** 3))
    c_zz_k2 = sp.simplify(sp.limit((sp.diff(L2_red, fze, 2) / 2) / k ** 2, k, sp.oo))
    c_dd_k2 = sp.simplify(sp.limit((sp.diff(L2_red, fds, 2) / 2) / k ** 2, k, sp.oo))
    c_zd_k2 = sp.simplify(sp.limit(sp.diff(L2_red, fze, fds) / k ** 2, k, sp.oo))
    c_z_zd_k2 = sp.simplify(sp.limit(sp.diff(L2_red, fze, fzed) / k ** 2, k, sp.oo))
    dx_2f = sp.simplify(x_s * (-(9 * H ** 2 + 5 * Hd_2f) / (2 * H)))
    g_cr = sp.simplify(c_z_zd_k2 / a)
    dt_g_cr_over_a = sp.simplify(H * g_cr + sp.diff(g_cr, H) * Hd_2f + sp.diff(g_cr, x_s) * dx_2f)
    G11 = sp.simplify(sp.Rational(1, 2) * dt_g_cr_over_a - c_zz_k2 / a)
    G22 = sp.simplify(-c_dd_k2 / a)
    G12 = sp.simplify(-c_zd_k2 / (2 * a))
    cs2_sym = sp.Symbol("cs2_sym", real=True)
    Kmat = sp.Matrix([[K11, K12], [K12, K22]])
    Gmat = sp.Matrix([[G11, G12], [G12, G22]])
    eigs_2f = [sp.factor(r) for r in sp.solve((cs2_sym * Kmat - Gmat).det(), cs2_sym)]
    target_rad = sp.Rational(1, 3)
    target_gal = (16 * Om - x_s ** 2 + 16 * x_s + 8) / (3 * (x_s + 4) ** 2)
    adm_2fluid_exact = len(eigs_2f) == 2 and (
        (sp.simplify(eigs_2f[0] - target_rad) == 0 and sp.simplify(eigs_2f[1] - target_gal) == 0)
        or (sp.simplify(eigs_2f[1] - target_rad) == 0 and sp.simplify(eigs_2f[0] - target_gal) == 0)
    )

    # Exact radiation-present stability root x_max(Om_r) = 8 + sqrt(72 + 16 Om_r) and vacuum root 8 + 6*sqrt(2)
    Om_pos = sp.Symbol("Om_pos", nonnegative=True)
    roots_om = sp.solve(x_s ** 2 - 16 * x_s - 8 - 16 * Om_pos, x_s)
    rad_ceiling_exact = any(sp.simplify(r - (8 + sp.sqrt(72 + 16 * Om_pos))) == 0 for r in roots_om)
    x_max_vac_val = 8.0 + 6.0 * math.sqrt(2.0)

    # General power n > 0 vacuum limits: q_dec -> 6n + 2, c_s^2 -> -1/3
    n_pos = sp.Symbol("n_pos", positive=True)
    al_n, X_sym = sp.symbols("al_n X_sym", positive=True)
    Hd_n = sp.solve(
        2 * M2 * Hd + 3 * M2 * H ** 2 * Om * (1 + w) + 3 * M2 * H ** 2 * x_s + M2 * x_s * (3 * H ** 2 + Hd) / (2 * n_pos),
        Hd,
    )[0]
    q_dec_n = sp.factor(-1 - Hd_n / H ** 2)
    q_dec_n_lim_exact = sp.simplify(sp.limit(q_dec_n, x_s, sp.oo) - (6 * n_pos + 2)) == 0

    G3_n = al_n * X_sym ** n_pos
    G3_X = sp.diff(G3_n, X_sym)
    G3_XX = sp.diff(G3_X, X_sym)
    sub_al = {al_n: M2 * H * x_s / (2 * n_pos * sd * X_sym ** n_pos)}
    Theta_n = sp.simplify((-sd * X_sym * G3_X + M2 * H).subs(sub_al))
    Sigma_n = sp.simplify((12 * H * sd * X_sym * G3_X + 6 * H * sd * X_sym ** 2 * G3_XX - 3 * M2 * H ** 2).subs(sub_al))
    G_S_n = sp.factor((Sigma_n / Theta_n ** 2) * M2 ** 2 + 3 * M2)
    Hd_n_vac = sp.simplify(Hd_n.subs(Om, 0))
    dx_n_vac = sp.simplify(x_s * ((2 * n_pos + 1) * (-(3 * H ** 2 + Hd_n_vac) / (2 * n_pos * H)) - Hd_n_vac / H))
    f_n = M2 ** 2 / Theta_n
    F_S_n = sp.factor(H * f_n + sp.diff(f_n, H) * Hd_n_vac + sp.diff(f_n, x_s) * dx_n_vac - M2)
    cs2_n = sp.factor(F_S_n / G_S_n)
    cs2_n_lim_exact = (
        sp.simplify(sp.limit(cs2_n, x_s, sp.oo) + sp.Rational(1, 3)) == 0
        and sp.simplify(sp.limit(cs2_n, x_s, -sp.oo) + sp.Rational(1, 3)) == 0
    )

    return {
        "c51_fTq_coupled_exact": bool(fTq_coupled_exact),
        "c51_sqrtT_drops_out": bool(sqrt_T_drops_out),
        "c51_sublin_counterexample_exact": bool(sublin_counterexample_exact),
        "c51_singular_inv_FT_vanishes": bool(sing_inv_FT_vanishes),
        "c52_john_friedmann_exact": bool(john_fried_exact),
        "c52_john_qdec_lim_2": bool(john_qdec_lim_2),
        "c52_john_tt_speed_and_ghost_exact": bool(john_tt_exact),
        "c53a_tvec_tt_luminal_exact": bool(tvec_tt_luminal_exact),
        "c53a_tvec_lin_vs_exp_exact": bool(tvec_lin_vs_exp_exact),
        "c53a_5x5_gauge_inv_tachyon_exact": bool(tvec_5x5_gauge_inv_tachyon),
        "c53a_3d_star_exact": bool(tvec_3d_star_exact),
        "c53b_gal_ibp_flrw_exact": bool(gal_ibp_exact),
        "c53b_adm_2fluid_eigenmodes_exact": bool(adm_2fluid_exact),
        "c53b_rad_ceiling_formula_exact": bool(rad_ceiling_exact),
        "c53b_gen_n_qdec_lim_6n2_exact": bool(q_dec_n_lim_exact),
        "c53b_gen_n_cs2_lim_minus_third_exact": bool(cs2_n_lim_exact),
        "c53b_n1_x_max_vac_val": float(x_max_vac_val),
    }


def _recompute_5c_q_dec(
    model: str, H: float, phidot: float, rho_r: float, coup: float
) -> float:
    rho_plus_p = phidot * phidot + (4.0 / 3.0) * rho_r
    if model == "5C2_john":
        Hd = -(0.5 * rho_plus_p + 9.0 * H * H * coup) / (1.0 + 3.0 * coup)
    else:
        Hd = -(9.0 * H * H * coup + 2.0 * rho_plus_p) / (coup + 4.0)
    return float(-1.0 - Hd / (H * H))


def _integrate_5c_flrw(model: str, rho_r0: float, t_max: float = P35_T_MAX) -> Dict[str, Any]:
    if model == "5C2_john":
        y0_c = P35C_Y0_JOHN
        H0 = math.sqrt(rho_r0 / (3.0 * (1.0 - 3.0 * y0_c)))
        sd0 = math.sqrt(y0_c)

        def rhs(_t: float, y: np.ndarray) -> np.ndarray:
            _, H, phi, phidot, rho_r, sd = y
            yj = sd * sd
            rho_plus_p = phidot * phidot + (4.0 / 3.0) * rho_r
            Hd = -(0.5 * rho_plus_p + 9.0 * H * H * yj) / (1.0 + 3.0 * yj)
            sdd = -sd * (3.0 * H * H + 2.0 * Hd) / H
            return np.array(
                [
                    H, Hd, phidot,
                    -(3.0 * H + P35_GAMMA_PHI) * phidot - _higgs_dV(phi),
                    -4.0 * H * rho_r + P35_GAMMA_PHI * phidot * phidot,
                    sdd,
                ],
                dtype=np.float64,
            )

    elif model == "5C3b_galileon":
        x0_c = P35C_X0_GAL
        H0 = math.sqrt(rho_r0 / (3.0 * (1.0 - x0_c)))
        sd0 = (x0_c * H0) ** (1.0 / 3.0)

        def rhs(_t: float, y: np.ndarray) -> np.ndarray:
            _, H, phi, phidot, rho_r, sd = y
            xv = (sd ** 3) / H
            rho_plus_p = phidot * phidot + (4.0 / 3.0) * rho_r
            Hd = -(9.0 * H * H * xv + 2.0 * rho_plus_p) / (xv + 4.0)
            sdd = -sd * (3.0 * H * H + Hd) / (2.0 * H)
            return np.array(
                [
                    H, Hd, phidot,
                    -(3.0 * H + P35_GAMMA_PHI) * phidot - _higgs_dV(phi),
                    -4.0 * H * rho_r + P35_GAMMA_PHI * phidot * phidot,
                    sdd,
                ],
                dtype=np.float64,
            )

    else:
        raise ValueError(f"Unknown 5C model: {model}")

    y0 = np.array([0.0, H0, P35_PHI0, 0.0, rho_r0, sd0], dtype=np.float64)
    sol = solve_ivp(rhs, (0.0, t_max), y0, method="DOP853", rtol=1.0e-12, atol=1.0e-14, max_step=0.05)

    dt = P35C_DT_RK4
    n_steps = int(round(t_max / dt))
    y_rk = y0.copy()
    max_f_rk = 0.0
    for _ in range(n_steps):
        k1 = rhs(0.0, y_rk)
        k2 = rhs(0.0, y_rk + 0.5 * dt * k1)
        k3 = rhs(0.0, y_rk + 0.5 * dt * k2)
        k4 = rhs(0.0, y_rk + dt * k3)
        y_rk = y_rk + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        _, Hr, phir, phidr, rhor, sdr = y_rk
        rm = rhor + 0.5 * phidr * phidr + _higgs_V_shift(phir)
        if model == "5C2_john":
            fr = abs(3.0 * Hr * Hr * (1.0 - 3.0 * sdr * sdr) - rm)
        else:
            fr = abs(3.0 * Hr * Hr * (1.0 - (sdr ** 3) / Hr) - rm)
        if fr > max_f_rk:
            max_f_rk = fr

    lna, H_a, phi_a, phid_a, rhor_a, sd_a = sol.y
    Vsh_a = np.array([_higgs_V_shift(float(p)) for p in phi_a], dtype=np.float64)
    rho_m_a = rhor_a + 0.5 * phid_a * phid_a + Vsh_a
    y_end = sol.y[:, -1]
    dop_vs_rk4_rel = float(np.linalg.norm(y_end - y_rk) / max(float(np.linalg.norm(y_end)), 1.0e-12))

    H_end = float(H_a[-1])
    phid_end = float(phid_a[-1])
    rho_r_end = float(rhor_a[-1])
    V_shift_end = float(Vsh_a[-1])
    higgs_kin_over_rhor = (0.5 * phid_end * phid_end) / max(rho_r_end, 1.0e-30)

    if model == "5C2_john":
        coup_a = sd_a * sd_a
        f_res_dop = float(np.max(np.abs(3.0 * H_a * H_a * (1.0 - 3.0 * coup_a) - rho_m_a)))
        pi_a = 6.0 * np.exp(3.0 * lna) * (H_a ** 2) * sd_a
        yj_end = float(coup_a[-1])
        q_init = _recompute_5c_q_dec(model, float(H_a[0]), float(phid_a[0]), float(rhor_a[0]), float(coup_a[0]))
        q_end = _recompute_5c_q_dec(model, H_end, phid_end, rho_r_end, yj_end)
        K_gw_end = 1.0 - yj_end
        c_gw2_end = (1.0 + yj_end) / (1.0 - yj_end)
        cs2_2f_end = None
        x_max_rad_end = None
    else:
        coup_a = (sd_a ** 3) / H_a
        f_res_dop = float(np.max(np.abs(3.0 * H_a * H_a * (1.0 - coup_a) - rho_m_a)))
        pi_a = 3.0 * np.exp(3.0 * lna) * H_a * (sd_a ** 2)
        x_end = float(coup_a[-1])
        q_init = _recompute_5c_q_dec(model, float(H_a[0]), float(phid_a[0]), float(rhor_a[0]), float(coup_a[0]))
        q_end = _recompute_5c_q_dec(model, H_end, phid_end, rho_r_end, x_end)
        Om_r_end = rho_r_end / (3.0 * H_end * H_end)
        cs2_2f_end = (16.0 * Om_r_end - x_end * x_end + 16.0 * x_end + 8.0) / (3.0 * ((x_end + 4.0) ** 2))
        x_max_rad_end = 8.0 + math.sqrt(72.0 + 16.0 * Om_r_end)
        K_gw_end = 1.0
        c_gw2_end = 1.0

    pi_rel_drift = float(np.max(np.abs(pi_a - pi_a[0])) / abs(float(pi_a[0])))
    selftune_ratio = (3.0 * H_end * H_end) / abs(V_shift_end)
    rad_grav_ratio = (3.0 * H_end * H_end) / max(rho_r_end, 1.0e-30)

    return {
        "model": model,
        "rho_r0": float(rho_r0),
        "sol_success": bool(sol.success),
        "t_end": float(sol.t[-1]),
        "H_init": float(H_a[0]),
        "H_end": float(H_end),
        "min_H": float(np.min(H_a)),
        "phi_end": float(phi_a[-1]),
        "phidot_end": float(phid_end),
        "higgs_kin_over_rho_r_end": float(higgs_kin_over_rhor),
        "V_shift_end": float(V_shift_end),
        "rho_r_end": float(rho_r_end),
        "min_rho_r": float(np.min(rhor_a)),
        "coupling_init": float(coup_a[0]),
        "coupling_end": float(coup_a[-1]),
        "q_dec_init": float(q_init),
        "q_dec_end": float(q_end),
        "selftune_3H2_over_abs_dV": float(selftune_ratio),
        "rad_grav_3H2_over_rho_r": float(rad_grav_ratio),
        "K_gw_rel_end": float(K_gw_end),
        "c_gw2_end": float(c_gw2_end),
        "cs2_2fluid_end": None if cs2_2f_end is None else float(cs2_2f_end),
        "x_max_rad_end": None if x_max_rad_end is None else float(x_max_rad_end),
        "max_friedmann_resid_dop853": float(f_res_dop),
        "max_friedmann_resid_rk4": float(max_f_rk),
        "pi_s_rel_drift": float(pi_rel_drift),
        "dop853_vs_rk4_rel_diff": float(dop_vs_rk4_rel),
    }


def _fmt_opt_float(val: Optional[float], fmt: str = ".3f") -> str:
    if val is None or not _is_finite_real(val):
        return "none"
    return format(float(val), fmt)


def _build_p35c_matrix(
    p35a: Dict[str, Any],
    p35b: Dict[str, Any],
    sym_c: Dict[str, Any],
    cases_c: Dict[str, Any],
) -> Dict[str, Dict[str, Dict[str, str]]]:
    ca = p35a["cases"]
    sw = p35a["steady_wind_analytic"]
    b9 = p35b["N9_branch"]
    b12 = p35b["N12_branch"]
    cj_h = cases_c["5C2_john_hot"]
    cj_c = cases_c["5C2_john_cold"]
    cg_h = cases_c["5C3b_galileon_hot"]
    cg_c = cases_c["5C3b_galileon_cold"]

    def cell(status: str, kind: str, basis: str) -> Dict[str, str]:
        return {"status": status, "evidence_kind": kind, "basis": basis}

    a1_un = ca["5A1_sommerfeld_unpert"]
    a1_pf = ca["5A1_sommerfeld_pert_fine"]
    a2_hf = ca["5A2_dc_wind_hot_fine"]
    a2_cd = ca["5A2_dc_wind_cold"]

    tvec_cassini_b0 = abs((0.5 - 1.0) - P35B_CASSINI_MEAN) / P35B_CASSINI_SIGMA  # 21,740.04 uncertainties

    cold_def_tn = a2_cd.get("weinberg_deficit_at_t_neg")
    hot_def_tn = a2_hf.get("weinberg_deficit_at_t_neg")
    a2_g1_kill = (
        cold_def_tn is not None
        and _is_finite_real(cold_def_tn)
        and float(cold_def_tn) > 0.20
    )

    hot_neg = _is_finite_real(a2_hf.get("min_rho_r")) and float(a2_hf["min_rho_r"]) < 0.0
    cold_neg = _is_finite_real(a2_cd.get("min_rho_r")) and float(a2_cd["min_rho_r"]) < 0.0
    a2_g2_kill = hot_neg or cold_neg
    if hot_neg and cold_neg:
        a2_g2_which = "BOTH hot & cold baths drain negative"
    elif hot_neg:
        a2_g2_which = "hot bath drains negative (cold stays positive)"
    elif cold_neg:
        a2_g2_which = "cold bath drains negative (hot stays positive)"
    else:
        a2_g2_which = "both hot & cold baths stay positive"

    m: Dict[str, Dict[str, Dict[str, str]]] = {
        "5A1_acoustic_exchange": {
            "G1_Dynamic_dV_Cancel": cell(
                "FAIL_KILLED" if (a1_un["hit_S_zero"] and abs(a1_un["weinberg_deficit"] - 1.0) < 1.0e-3) else "OPEN_UNTESTED",
                "live_pde",
                f"5A-1 finite-speed outgoing Sommerfeld dP_b=Z_b*v_w->0 at rest: unpert {a1_un['event_type']} t={a1_un['t_end']:.4f}, "
                f"Weinberg deficit={a1_un['weinberg_deficit']:.6f}; pert E_in={a1_pf['E_bulk_in']:.4f}, far-wall E_out={a1_pf['E_bulk_out']:.4f}, t={a1_pf['t_end']:.4f}",
            ),
            "G2_Energy_Positivity": cell(
                "PASS_LIVE" if (a1_un["min_rho_r"] > 0.0 and a1_pf["min_rho_r"] > 0.0 and p35a["sympy"]["first_law_mass_flux_exact"]) else "FAIL_KILLED",
                "live_pde",
                f"Exact first-law split Q_heat>=0, J_bulk>=0; min_rho_r={a1_un['min_rho_r']:.5f} (unpert) / {a1_pf['min_rho_r']:.5f} (pert) > 0",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if a1_un["hit_S_zero"] else "OPEN_UNTESTED",
                "live_pde",
                f"{a1_un['event_type']} at t={a1_un['t_end']:.4f} terminates post-EW radiation era (rho_vac_end={a1_un['rho_vac_end']:.5f})",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "TEGR tensor sector unmodified; 3+1D coupled bulk-acoustic metric perturbation mixing not simulated",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Rigid H0 (alpha_w=0) inherits Probe 23 static 4-form gamma=1; spherical bulk-acoustic halo not simulated",
            ),
        },
        "5A2_steady_wind_dc": {
            "G1_Dynamic_dV_Cancel": cell(
                "FAIL_KILLED" if a2_g1_kill else "OPEN_UNTESTED",
                "live_pde",
                f"Under this acoustic-impedance+bath-payer closure, cold bath retains deficit={_fmt_opt_float(cold_def_tn, '.4f')} (>25%) when rho_r hits 0 at t={_fmt_opt_float(a2_cd['t_neg_rad'])}; "
                f"hot bath reaches deficit={_fmt_opt_float(hot_def_tn, '.5f')} at t={_fmt_opt_float(a2_hf['t_neg_rad'])} right before bath drains",
            ),
            "G2_Energy_Positivity": cell(
                "FAIL_KILLED" if a2_g2_kill else "PASS_LIVE",
                "live_pde",
                f"Under this closure, {a2_g2_which}: hot min_rho_r={_fmt_opt_float(a2_hf['min_rho_r'], '.5f')} (t_neg={_fmt_opt_float(a2_hf['t_neg_rad'])}), "
                f"cold min_rho_r={_fmt_opt_float(a2_cd['min_rho_r'], '.5f')} (t_neg={_fmt_opt_float(a2_cd['t_neg_rad'])}, valve_work={_fmt_opt_float(a2_cd['E_valve_work'], '.4f')}, E_bulk={_fmt_opt_float(a2_cd['E_bulk_in'], '.4f')}); const-wind extrap t_evap={sw['t_evap_const_wind_extrap']:.2f}",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if (a2_hf["event_type"] == "expanding_branch_lost" and a2_cd["event_type"] == "expanding_branch_lost") else "OPEN_UNTESTED",
                "live_pde",
                f"Expanding branch lost (S->0 with J_bulk>0) at t={a2_hf['t_end']:.4f} (hot) and t={a2_cd['t_end']:.4f} (cold)",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Already killed on G1-G3 under this closure; 3+1D perturbation spectrum on steady-wind bulk not simulated",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Already killed on G1-G3 under this closure; static spherical star on non-radiative bulk constitutive laws remains open",
            ),
        },
        "5B1_5d_boundary_norad": {
            "G1_Dynamic_dV_Cancel": cell(
                "FAIL_KILLED" if (p35b["sympy"]["covariant_5d_divT_exact"] and p35b["sympy"]["stationary_w_minus1_vs_rad_exact"]) else "OPEN_UNTESTED",
                "symbolic_exact",
                "Flat product-metric 5D divT=0 proves stationary w=-1 (p_par=-rho5) wall-brane tension with J_w(+-L)=0 is conserved (d_t rho_4D_vac=0); warped A(w) & nonminimal couplings open",
            ),
            "G2_Energy_Positivity": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Flat product-metric closed continuity only (no separate 5D fluid PDE run); inherits Probe 23 closed_4form positivity until turnaround",
            ),
            "G3_Normal_Cosmology": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Product-metric continuity alone does not fix the 4D Friedmann projection (crunch is conditional on Probe 23 inherited 4D TEGR Friedmann law & preparation; warped 5D junctions open)",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Standard 4D TEGR tensors unmodified at rigid H0; 5D wall-profile perturbation spectrum not simulated",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Flat product-metric static spherical wall-tension profile and warped 5D junction conditions not simulated",
            ),
        },
        "5B2_njl_gap_shift": {
            "G1_Dynamic_dV_Cancel": cell(
                "FAIL_KILLED" if (b9["dv_additive"] == 0.0 and b9["frac_abs_ew_beta4"] < 1.0e-60 and b12["frac_abs_ew_beta4"] < 1.0e-60) else "OPEN_UNTESTED",
                "numeric_root_fd",
                f"Probe 26 calibration (F=C/96pi^2, Lam=2.33e19 GeV): additive dv_*=0; heavy mult(beta=4) absorbs only {b9['frac_abs_ew_beta4']:.2e} (N9) / {b12['frac_abs_ew_beta4']:.2e} (N12)",
            ),
            "G2_Energy_Positivity": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Static gap-shift & Jordan-frame metric-action PPN analysis only; no dynamic NJL-rad FLRW ODE run",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if (b9["frac_abs_ew_beta4"] < 1.0e-60 and b12["dlnFinv_dlnv"] > 0.5) else "OPEN_UNTESTED",
                "numeric_root_fd",
                f"Heavy branch fails to absorb dV_EW; O(1) shift shifts Newton F^-1 by dlnF^-1/dlnv={b9['dlnFinv_dlnv']:+.4f} (N9) / {b12['dlnFinv_dlnv']:+.4f} (N12)",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Stipulated metric-action radial scalar leaves spin-2 c_GW=1; variable-coefficient torsion boundary coupling open",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "FAIL_KILLED" if (b9["cassini_dist_uncert_if_light"] > 1000.0 and b12["cassini_dist_uncert_if_light"] > 1000.0) else "OPEN_UNTESTED",
                "numeric_root_fd",
                f"Heavy branch passes G5 trivially; softened light branch (Jordan metric action) crashes Cassini: N9 om_BD={b9['omega_BD_if_light']:.3f}, gam={b9['gamma_PPN_if_light']:.5f} ({b9['cassini_dist_uncert_if_light']:.0f} sig), "
                f"N12 om_BD={b12['omega_BD_if_light']:.3f}, gam={b12['gamma_PPN_if_light']:.5f} ({b12['cassini_dist_uncert_if_light']:.0f} sig) & LLR G_Cav@H0 ({b9['llr_dist_uncert_if_light_at_H0']:.0f}/{b12['llr_dist_uncert_if_light_at_H0']:.0f} sig)",
            ),
        },
        "5C1_alg_fTq_regular": {
            "G1_Dynamic_dV_Cancel": cell(
                "FAIL_KILLED" if (sym_c["c51_fTq_coupled_exact"] and sym_c["c51_sqrtT_drops_out"] and sym_c["c51_sublin_counterexample_exact"]) else "OPEN_UNTESTED",
                "symbolic_exact",
                "Coupled (T,q) F-2TF_T=mu*q+V_h & F_q=mu: regular analytic fixed-mu F -> Weinberg 1.000 & b(q)sqrt(T) drops from Friedmann/vanishes in EL_q at T=0 (non-analytic -T^{1/4} admits nonlinear T~16 V_h^4 with divergent -2F_T; open)",
            ),
            "G2_Energy_Positivity": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Algebraic F(T,q) background analysis only; no dynamic radiation-bath ODE run",
            ),
            "G3_Normal_Cosmology": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "No live f(T,q) radiation-cosmology ODE run; non-analytic sublinear -T^{1/4} nonlinear background branches remain open",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "3+1D f(T,q) tensor/scalar strong-coupling perturbation spectrum not computed in Probe 35 (only background -2F_T checked)",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Sourced weak-field spherical star force law not solved for f(T,q) (background (-2F_T)^{-1}=T^{3/2}->0 for +T^{-1/2} is not a sourced PPN derivation)",
            ),
        },
        "5C2_fab_four_john": {
            "G1_Dynamic_dV_Cancel": cell(
                "PASS_LIVE" if (cj_h["selftune_3H2_over_abs_dV"] < 1.0e-2 and cj_c["selftune_3H2_over_abs_dV"] < 1.0e-2) else "FAIL_KILLED",
                "live_ode",
                f"Avoids AdS crunch: 3H^2/|dV|={cj_h['selftune_3H2_over_abs_dV']:.2e} (hot) / {cj_c['selftune_3H2_over_abs_dV']:.2e} (cold)",
            ),
            "G2_Energy_Positivity": cell(
                "PASS_LIVE" if (cj_h["min_rho_r"] > 0.0 and cj_c["min_rho_r"] > 0.0) else "FAIL_KILLED",
                "live_ode",
                f"Positive radiation bath throughout: min_rho_r={cj_h['min_rho_r']:.4f} (hot) / {cj_c['min_rho_r']:.4f} (cold) > 0",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if (sym_c["c52_john_qdec_lim_2"] and cj_h["q_dec_end"] > 2.0 and cj_c["q_dec_end"] > 2.0) else "OPEN_UNTESTED",
                "live_ode",
                f"Screens radiation gravity: fixed-Om limit q_dec->2.0; live q_dec={cj_h['q_dec_end']:.3f} (hot) / {cj_c['q_dec_end']:.3f} (cold), 3H^2/rho_r={cj_h['rad_grav_3H2_over_rho_r']:.4f}",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "FAIL_KILLED" if (sym_c["c52_john_tt_speed_and_ghost_exact"] and cj_h["K_gw_rel_end"] < 0.0 and cj_h["c_gw2_end"] < 0.0) else "OPEN_UNTESTED",
                "live_ode",
                f"Exact c_GW^2=(1+y_J)/(1-y_J), K_GW=(M2/2)(1-y_J): GW170817 |y_J|<1e-15; live y_J={cj_h['coupling_end']:.2f}->K_GW_rel={cj_h['K_gw_rel_end']:.2f} ghost, c_GW^2={cj_h['c_gw2_end']:.4f}",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Already double-killed on G3+G4; nonlinear spherical Vainshtein screening not simulated",
            ),
        },
        "5C3a_tegr_tvec_lorentz": {
            "G1_Dynamic_dV_Cancel": cell(
                "PASS_LIVE" if (sym_c["c53b_gal_ibp_flrw_exact"] and cg_h["selftune_3H2_over_abs_dV"] < 1.0e-4) else "FAIL_KILLED",
                "live_ode",
                f"Identical FLRW background to 5C-3b: 3H^2/|dV|={cg_h['selftune_3H2_over_abs_dV']:.2e} (hot) / {cg_c['selftune_3H2_over_abs_dV']:.2e} (cold)",
            ),
            "G2_Energy_Positivity": cell(
                "PASS_LIVE" if (cg_h["min_rho_r"] > 0.0 and cg_c["min_rho_r"] > 0.0) else "FAIL_KILLED",
                "live_ode",
                f"Positive radiation bath throughout: min_rho_r={cg_h['min_rho_r']:.4f} (hot) / {cg_c['min_rho_r']:.4f} (cold) > 0",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if (sym_c["c53b_gen_n_qdec_lim_6n2_exact"] and cg_h["q_dec_end"] > 10.0) else "OPEN_UNTESTED",
                "live_ode",
                f"Screens radiation gravity: n=1 fixed-Om limit q_dec->8.0; live q_dec={cg_h['q_dec_end']:.2f} (hot) / {cg_c['q_dec_end']:.2f} (cold), 3H^2/rho_r={cg_h['rad_grav_3H2_over_rho_r']:.2e}",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "FAIL_KILLED" if (sym_c["c53a_tvec_tt_luminal_exact"] and sym_c["c53a_5x5_gauge_inv_tachyon_exact"]) else "OPEN_UNTESTED",
                "symbolic_exact",
                "Weitzenbock TT GWs pass c_GW^2=1, m_GW^2=0, BUT full 5x5 (Phi,Psi,B,b,ds) matrix has gauge-invariant tachyon omega^2=-c_K^2 sd0^6/(4 M2^2)<0 across Phi=0, B=0, ds=0 gauges (covariant spin-connection open)",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "FAIL_KILLED" if sym_c["c53a_3d_star_exact"] else "OPEN_UNTESTED",
                "symbolic_exact",
                f"Weitzenbock 3D matched star: free boost forces lap_Phi=lap_Psi=0 (zero Newtonian gravity!); frozen b=0 forces gamma_PPN=1/2 ({tvec_cassini_b0:.0f} Cassini sig) (covariant spin-connection open)",
            ),
        },
        "5C3b_cubic_galileon_kgb": {
            "G1_Dynamic_dV_Cancel": cell(
                "PASS_LIVE" if (cg_h["selftune_3H2_over_abs_dV"] < 1.0e-4 and cg_c["selftune_3H2_over_abs_dV"] < 1.0e-6) else "FAIL_KILLED",
                "live_ode",
                f"Avoids AdS crunch: 3H^2/|dV|={cg_h['selftune_3H2_over_abs_dV']:.2e} (hot) / {cg_c['selftune_3H2_over_abs_dV']:.2e} (cold)",
            ),
            "G2_Energy_Positivity": cell(
                "PASS_LIVE" if (cg_h["min_rho_r"] > 0.0 and cg_c["min_rho_r"] > 0.0) else "FAIL_KILLED",
                "live_ode",
                f"Positive radiation bath throughout: min_rho_r={cg_h['min_rho_r']:.4f} (hot) / {cg_c['min_rho_r']:.4f} (cold) > 0",
            ),
            "G3_Normal_Cosmology": cell(
                "FAIL_KILLED" if (sym_c["c53b_gen_n_qdec_lim_6n2_exact"] and cg_h["q_dec_end"] > 10.0) else "OPEN_UNTESTED",
                "live_ode",
                f"Pure G_3~X^n (c_2=0) fixed-Om limit q_dec->6n+2 (n=1: 8.0); live q_dec={cg_h['q_dec_end']:.2f} (hot) / {cg_c['q_dec_end']:.2f} (cold), 3H^2/rho_r={cg_h['rad_grav_3H2_over_rho_r']:.2e}",
            ),
            "G4_Luminal_Stable_Waves": cell(
                "FAIL_KILLED" if (sym_c["c53b_adm_2fluid_eigenmodes_exact"] and sym_c["c53b_gen_n_cs2_lim_minus_third_exact"] and cg_h["cs2_2fluid_end"] < -0.25) else "OPEN_UNTESTED",
                "live_ode",
                f"Tensors c_GW^2=1, BUT pure G_3~X^n (c_2=0) 2-fluid ADM c_s^2->-1/3 (vac x_max={sym_c['c53b_n1_x_max_vac_val']:.4f}, live rad x_max(Om_r)={cg_h['x_max_rad_end']:.1f} << x={cg_h['coupling_end']:.1f}) -> c_s^2={cg_h['cs2_2fluid_end']:.4f} (settled Higgs kin/rho_r={cg_h['higgs_kin_over_rho_r_end']:.1e})",
            ),
            "G5_Solar_System_PPN_dG": cell(
                "OPEN_UNTESTED",
                "untested_scope",
                "Already double-killed on G3+G4; nonlinear spherical Vainshtein screening not simulated",
            ),
        },
    }
    return m


def run_p35c(p35a: Dict[str, Any], p35b: Dict[str, Any]) -> Dict[str, Any]:
    sym_c = _p35c_sympy_proofs()
    cases_c = {
        "5C2_john_hot": _integrate_5c_flrw("5C2_john", P35_RHO_R0_HOT),
        "5C2_john_cold": _integrate_5c_flrw("5C2_john", P35_RHO_R0_COLD),
        "5C3b_galileon_hot": _integrate_5c_flrw("5C3b_galileon", P35_RHO_R0_HOT),
        "5C3b_galileon_cold": _integrate_5c_flrw("5C3b_galileon", P35_RHO_R0_COLD),
    }
    matrix = _build_p35c_matrix(p35a, p35b, sym_c, cases_c)
    survivors = [
        mech
        for mech in MATRIX_MECHANISMS
        if all(matrix[mech][g]["status"] != "FAIL_KILLED" for g in MATRIX_GATES)
    ]
    res: Dict[str, Any] = {
        "module": "P35C",
        "sympy": sym_c,
        "cases": cases_c,
        "matrix_mechanisms": list(MATRIX_MECHANISMS),
        "matrix_gates": list(MATRIX_GATES),
        "matrix": matrix,
        "n_mechanisms_tested": len(MATRIX_MECHANISMS),
        "n_survivors_no_kill": len(survivors),
        "survivors_no_kill": survivors,
        "scope_notes": {
            "what_probe35_proves": EXPECTED_SCOPE_PROVES,
            "what_remains_open": EXPECTED_SCOPE_OPEN,
            "tested_closures_list": list(MATRIX_MECHANISMS),
            "excluded_universal_claim": False,
        },
    }
    res["passed"] = _check_p35c(res, p35a, p35b)
    return res


# =============================================================================
# HARDENED OFFLINE VALIDATORS (0 ASSERTS, TYPE-SAFE, ANTI-FORGING)
# =============================================================================

def _check_5a_case_schema(
    case: Any, exp_mode: str, exp_rho_r0: float, exp_qp: float, exp_Lw: float, exp_Nz: int, exp_dt: float
) -> bool:
    if not isinstance(case, dict):
        return False
    req_keys = {
        "mode", "rho_r0", "q_pert", "Lw", "Nz", "dt", "cfl", "hit_S_zero", "event_type",
        "t_end", "S_init", "S_end", "H_init", "H_end", "phi_end", "phidot_end",
        "rho_r_end", "min_rho_r", "t_neg_rad", "rho_vac_at_t_neg", "dV_actual_at_t_neg",
        "weinberg_deficit_at_t_neg", "E_bulk_in_at_t_neg", "E_valve_work_at_t_neg",
        "rho_vac_init", "rho_vac_end", "dV_actual", "weinberg_deficit",
        "q_col_init", "q_col_end", "q_exact_err", "v_w_end", "dP_b_end", "J_bulk_end",
        "E_bulk_in", "E_bulk_grid", "E_bulk_out", "E_heat_brane", "E_valve_work",
        "pde_energy_resid", "pde_energy_rel", "max_Rm_wall", "max_friedmann_resid",
    }
    if not req_keys.issubset(case.keys()):
        return False
    if case["mode"] != exp_mode:
        return False
    if not (_is_plain_int(case["Nz"]) and case["Nz"] == exp_Nz):
        return False
    if not isinstance(case["hit_S_zero"], bool):
        return False
    if case["event_type"] not in ("completed_t_max", "regular_turnaround", "expanding_branch_lost"):
        return False
    num_req = (
        "rho_r0", "q_pert", "Lw", "dt", "cfl", "t_end", "S_init", "S_end",
        "H_init", "H_end", "phi_end", "phidot_end", "rho_r_end", "min_rho_r",
        "rho_vac_init", "rho_vac_end", "dV_actual", "weinberg_deficit",
        "q_col_init", "q_col_end", "v_w_end", "dP_b_end", "J_bulk_end",
        "E_bulk_in", "E_bulk_grid", "E_bulk_out", "E_heat_brane", "E_valve_work",
        "pde_energy_resid", "pde_energy_rel", "max_Rm_wall", "max_friedmann_resid",
    )
    for k in num_req:
        if not _is_finite_real(case[k]):
            return False
    opt_neg_keys = (
        "t_neg_rad", "rho_vac_at_t_neg", "dV_actual_at_t_neg",
        "weinberg_deficit_at_t_neg", "E_bulk_in_at_t_neg", "E_valve_work_at_t_neg",
    )
    if case["t_neg_rad"] is None:
        if any(case[k] is not None for k in opt_neg_keys):
            return False
    else:
        if any(not _is_finite_real(case[k]) for k in opt_neg_keys):
            return False
        if not _in_range(case["t_neg_rad"], 1.0e-6, float(case["t_end"]) + 1.0e-12):
            return False
        if not _in_range(case["dV_actual_at_t_neg"], 1.0e-4, P35_V_INIT + 1.0e-9):
            return False
        if not _in_range(case["rho_vac_at_t_neg"], -P35_V_INIT - 1.0e-9, 1.0e-6):
            return False
        if not _in_range(case["E_bulk_in_at_t_neg"], 1.0e-6, float(case["E_bulk_in"]) + 1.0e-12):
            return False
        if not _in_range(case["E_valve_work_at_t_neg"], float(case["E_valve_work"]) - 1.0e-12, -1.0e-4):
            return False
        exp_wd_n = -float(case["rho_vac_at_t_neg"]) / float(case["dV_actual_at_t_neg"])
        if abs(float(case["weinberg_deficit_at_t_neg"]) - exp_wd_n) > 1.0e-11:
            return False

    if exp_mode == "5A1_sommerfeld":
        if not _is_finite_real(case["q_exact_err"]) or float(case["q_exact_err"]) < 0.0:
            return False
    else:
        if case["q_exact_err"] is not None:
            return False

    if abs(float(case["rho_r0"]) - exp_rho_r0) > 1.0e-12:
        return False
    if abs(float(case["q_pert"]) - exp_qp) > 1.0e-12:
        return False
    if abs(float(case["Lw"]) - exp_Lw) > 1.0e-12:
        return False
    if abs(float(case["dt"]) - exp_dt) > 1.0e-12:
        return False
    exp_cfl = P35A_C_B * exp_dt / (exp_Lw / float(exp_Nz))
    if abs(float(case["cfl"]) - exp_cfl) > 1.0e-12:
        return False

    q0_pre_e, mu_inf_e = _solve_q0_equilibrium(P35_V_INIT)
    if exp_mode in ("5A1_sommerfeld", "5A1_reflecting"):
        q_init_e = q0_pre_e + exp_qp
        rv0_e = _eps_q_val(q_init_e) + P35_P_BULK_H0 + P35_V_INIT - mu_inf_e * q_init_e
        qcol0_e = q_init_e
    else:
        rv0_e = _eps_q_val(q0_pre_e) + P35_P_BULK_H0 + P35_V_INIT - mu_inf_e * q0_pre_e
        qcol0_e = q0_pre_e
    S0_e = max(rv0_e + exp_rho_r0, 0.0)
    H0_e = math.sqrt(S0_e / 3.0)
    if abs(float(case["rho_vac_init"]) - rv0_e) > 1.0e-12:
        return False
    if abs(float(case["S_init"]) - S0_e) > 1.0e-12 or abs(float(case["H_init"]) - H0_e) > 1.0e-12:
        return False
    if abs(float(case["q_col_init"]) - qcol0_e) > 1.0e-12:
        return False
    if case["hit_S_zero"] and not (_in_range(case["S_end"], 0.0, 1.0e-12) and abs(float(case["H_end"]) - math.sqrt(max(float(case["S_end"]), 0.0) / 3.0)) <= 1.0e-14):
        return False
    if not _in_range(case["phi_end"], 0.10, 1.0) or not _in_range(case["phidot_end"], -5.0, 5.0):
        return False
    if not _in_range(case["q_col_end"], 0.0, 10.0):
        return False
    if not _in_range(case["rho_r_end"], -1.0, exp_rho_r0 + P35_V_INIT + 1.0e-9):
        return False
    if float(case["min_rho_r"]) > float(case["rho_r_end"]) + 1.0e-12 or float(case["min_rho_r"]) > exp_rho_r0 + 1.0e-12:
        return False
    if float(case["E_bulk_grid"]) < 0.0 or float(case["E_bulk_out"]) < 0.0 or float(case["E_bulk_in"]) < -1.0e-12:
        return False
    if float(case["max_Rm_wall"]) < 0.0 or float(case["max_friedmann_resid"]) < 0.0:
        return False

    # Exact endpoint Friedmann consistency |S_end - (rho_vac_end + 0.5*phidot_end^2 + rho_r_end)| <= max_friedmann_resid + tol
    end_f_res = abs(float(case["S_end"]) - (float(case["rho_vac_end"]) + 0.5 * float(case["phidot_end"]) ** 2 + float(case["rho_r_end"])))
    if end_f_res > float(case["max_friedmann_resid"]) + 1.0e-10:
        return False

    if abs(float(case["J_bulk_end"]) - float(case["dP_b_end"]) * float(case["v_w_end"])) > 1.0e-12:
        return False
    exp_res = abs(float(case["E_bulk_in"]) - (float(case["E_bulk_grid"]) + float(case["E_bulk_out"])))
    if abs(float(case["pde_energy_resid"]) - exp_res) > 1.0e-12:
        return False
    exp_rel = exp_res / max(abs(float(case["E_bulk_in"])), 1.0e-12) if abs(float(case["E_bulk_in"])) > 1.0e-12 else exp_res
    if abs(float(case["pde_energy_rel"]) - exp_rel) > 1.0e-12:
        return False
    exp_dV = P35_V_INIT - _higgs_V(float(case["phi_end"]))
    if abs(float(case["dV_actual"]) - exp_dV) > 1.0e-12:
        return False
    if abs(exp_dV) > 1.0e-12:
        exp_wd = -float(case["rho_vac_end"]) / exp_dV
        if abs(float(case["weinberg_deficit"]) - exp_wd) > 1.0e-12:
            return False

    if not _in_range(case["t_end"], 0.0, P35_T_MAX + 1.0e-9):
        return False
    # Independent closed-form q(t) AND exact terminal outgoing velocity/pressure/flux check (closes Codex H7!)
    if exp_mode == "5A1_sommerfeld":
        q_ex = _exact_5a1_outgoing_q(float(case["t_end"]), q0_pre_e, exp_qp)
        err_ex = abs(float(case["q_col_end"]) - q_ex)
        if abs(float(case["q_exact_err"]) - err_ex) > 1.0e-15 or err_ex > 1.0e-5:
            return False
        gam_end = P35_GAMMA_WALL * (math.tanh(float(case["t_end"]) / P35A_T_RAMP) ** 2)
        kv_e = 1.0 / P35A_RHO_B
        qdot_end_e = -gam_end * (_eps_q_prime(float(case["q_col_end"])) - mu_inf_e) / (1.0 + gam_end * P35A_C_B * kv_e)
        vw_end_e = -kv_e * qdot_end_e
        dP_end_e = P35A_Z_B * vw_end_e
        J_end_e = dP_end_e * vw_end_e
        if abs(float(case["v_w_end"]) - vw_end_e) > 1.0e-10 or abs(float(case["dP_b_end"]) - dP_end_e) > 1.0e-10 or abs(float(case["J_bulk_end"]) - J_end_e) > 1.0e-10:
            return False
    elif exp_mode == "5A2_dc_wind":
        # Exact analytical valve-work identities E_valve_work == -H0 * dP_b_end (since Rm0=0, v_w(0)=0)
        # and at t_neg: E_valve_work_at_t_neg == -(rho_vac_at_t_neg + dV_actual_at_t_neg)! (Closes Codex H7!)
        if abs(float(case["E_valve_work"]) + P35A_H0_SLAB * float(case["dP_b_end"])) > 1.0e-10:
            return False
        if case["t_neg_rad"] is not None:
            exp_evw_neg = -(float(case["rho_vac_at_t_neg"]) + float(case["dV_actual_at_t_neg"]))
            if abs(float(case["E_valve_work_at_t_neg"]) - exp_evw_neg) > 1.0e-10:
                return False
    return True


def _check_p35a(d: Any) -> bool:
    if not isinstance(d, dict) or d.get("module") != "P35A":
        return False
    sym = d.get("sympy")
    if not isinstance(sym, dict):
        return False
    for k in (
        "riemann_factorization_exact",
        "acoustic_energy_conservation_exact",
        "first_law_mass_flux_exact",
        "dc_steady_wind_identities_exact",
        "outgoing_q_closed_form_exact",
    ):
        if sym.get(k) is not True:
            return False

    q0_exp, mu_exp = _solve_q0_equilibrium(P35_V_INIT)
    if not (_is_finite_real(d.get("q0_pre")) and abs(float(d["q0_pre"]) - q0_exp) < 1.0e-12):
        return False
    if not (_is_finite_real(d.get("mu_inf")) and abs(float(d["mu_inf"]) - mu_exp) < 1.0e-12):
        return False
    if not (_is_finite_real(d.get("far_wall_arrival_time")) and abs(float(d["far_wall_arrival_time"]) - P35A_LW_MATCHED / P35A_C_B) < 1.0e-12):
        return False

    sw = d.get("steady_wind_analytic")
    if not isinstance(sw, dict):
        return False
    dP_exp = P35_V_INIT / P35A_H0_SLAB
    vw_exp = dP_exp / P35A_Z_B
    J_exp = (P35_V_INIT ** 2) / (P35A_Z_B * (P35A_H0_SLAB ** 2))
    te_exp = q0_exp / (P35A_RHO_B * vw_exp)
    for k, target in (
        ("dP_star", dP_exp),
        ("v_w_star", vw_exp),
        ("J_bulk_star", J_exp),
        ("t_evap_const_wind_extrap", te_exp),
    ):
        if not (_is_finite_real(sw.get(k)) and abs(float(sw[k]) - target) < 1.0e-12):
            return False

    cases = d.get("cases")
    if not isinstance(cases, dict):
        return False
    specs = {
        "5A1_sommerfeld_unpert": ("5A1_sommerfeld", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE),
        "5A1_sommerfeld_pert_coarse": ("5A1_sommerfeld", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE),
        "5A1_sommerfeld_pert_fine": ("5A1_sommerfeld", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_FINE, P35A_DT_FINE),
        "5A1_reflecting_mustfail": ("5A1_reflecting", P35_RHO_R0_HOT, P35_DQ_PERT, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE),
        "5A2_dc_wind_hot_coarse": ("5A2_dc_wind", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE),
        "5A2_dc_wind_hot_fine": ("5A2_dc_wind", P35_RHO_R0_HOT, 0.0, P35A_LW_MATCHED, P35A_NZ_FINE, P35A_DT_FINE),
        "5A2_dc_wind_cold": ("5A2_dc_wind", P35_RHO_R0_COLD, 0.0, P35A_LW_MATCHED, P35A_NZ_COARSE, P35A_DT_COARSE),
    }
    if set(cases.keys()) != set(specs.keys()):
        return False
    for name, sp_t in specs.items():
        if not _check_5a_case_schema(cases[name], *sp_t):
            return False

    u = cases["5A1_sommerfeld_unpert"]
    pc = cases["5A1_sommerfeld_pert_coarse"]
    pf = cases["5A1_sommerfeld_pert_fine"]
    rf = cases["5A1_reflecting_mustfail"]
    hc = cases["5A2_dc_wind_hot_coarse"]
    hf = cases["5A2_dc_wind_hot_fine"]
    cd = cases["5A2_dc_wind_cold"]

    # 1. Unperturbed 5A-1: exact zero-source conservation (closes Codex H7-A!) & regular turnaround
    if not (u["hit_S_zero"] and u["event_type"] == "regular_turnaround" and _in_range(u["t_end"], 1.815, 1.822)):
        return False
    if not (_in_range(u["weinberg_deficit"], 0.9999, 1.0001) and _in_range(u["min_rho_r"], 0.45, 0.50) and _in_range(u["rho_r_end"], 0.45, 0.50) and u["t_neg_rad"] is None):
        return False
    if not (
        abs(u["E_bulk_in"]) < 1.0e-12 and abs(u["E_bulk_grid"]) < 1.0e-12
        and abs(u["E_bulk_out"]) < 1.0e-12 and abs(u["pde_energy_resid"]) < 1.0e-12
        and abs(u["pde_energy_rel"]) < 1.0e-12 and abs(u["E_heat_brane"]) < 1.0e-12
        and abs(u["E_valve_work"]) < 1.0e-12 and abs(u["dP_b_end"]) < 1.0e-12 and abs(u["v_w_end"]) < 1.0e-12
    ):
        return False
    if not (abs(u["q_col_end"] - u["q_col_init"]) < 1.0e-12 and u["max_Rm_wall"] < 1.0e-12 and u["max_friedmann_resid"] < 1.0e-11):
        return False

    # 2. Perturbed 5A-1 at matched Lw=1.5: exercises far boundary (E_bulk_out > 0.05!) & matches exact q(t)
    for c_p in (pc, pf):
        if not (c_p["hit_S_zero"] and c_p["event_type"] == "expanding_branch_lost" and _in_range(c_p["t_end"], 1.79, 1.81)):
            return False
        if not (_in_range(c_p["E_bulk_in"], 0.068, 0.085) and c_p["E_bulk_out"] > 0.055 and _in_range(c_p["E_heat_brane"], 0.010, 0.025) and abs(c_p["E_valve_work"]) < 1.0e-12):
            return False
        if not (c_p["max_Rm_wall"] < 1.0e-12 and c_p["pde_energy_rel"] < 5.0e-3 and c_p["max_friedmann_resid"] < 1.0e-11):
            return False
        if not (_in_range(c_p["min_rho_r"], 0.45, 0.50) and _in_range(c_p["rho_r_end"], 0.45, 0.50) and c_p["t_neg_rad"] is None and c_p["rho_vac_end"] < -0.45):
            return False
        if abs(c_p["dP_b_end"] - P35A_Z_B * c_p["v_w_end"]) > 1.0e-12:
            return False

    # 3. Reflecting box MUST-FAIL at SAME Lw=1.5: zero far-wall outflow, giant echo Rm_wall > 1.0
    if not (rf["hit_S_zero"] and rf["event_type"] == "expanding_branch_lost" and _in_range(rf["max_Rm_wall"], 1.0, 3.0) and _in_range(rf["t_end"], 2.15, 2.40) and rf["t_end"] > pf["t_end"] + 0.25):
        return False
    if not (_in_range(rf["E_bulk_in"], 0.010, 0.035) and rf["E_bulk_in"] < 0.5 * pf["E_bulk_in"] and _in_range(rf["E_heat_brane"], 0.015, 0.045) and abs(rf["E_valve_work"]) < 1.0e-12):
        return False
    if not (abs(rf["E_bulk_out"]) < 1.0e-12 and rf["pde_energy_rel"] < 5.0e-3 and rf["max_friedmann_resid"] < 1.0e-11):
        return False
    if not (_in_range(rf["min_rho_r"], 0.38, 0.50) and _in_range(rf["rho_r_end"], 0.38, 0.50) and rf["t_neg_rad"] is None and _in_range(rf["q_col_end"], q0_exp + 0.10, q0_exp + 0.35)):
        return False

    # 4. 5A-2 Steady-wind DC balance (hot & cold) at matched Lw=1.5
    for c_h in (hc, hf):
        if not (c_h["hit_S_zero"] and c_h["event_type"] == "expanding_branch_lost" and _in_range(c_h["t_end"], 2.55, 2.75)):
            return False
        if not (abs(c_h["rho_vac_end"]) < 0.02 * P35_V_INIT and _in_range(c_h["min_rho_r"], -0.05, -1.0e-4) and _in_range(c_h["rho_r_end"], -0.05, -1.0e-4)):
            return False
        if not (c_h["t_neg_rad"] is not None and _in_range(c_h["t_neg_rad"], 2.4, 2.7) and _in_range(c_h["weinberg_deficit_at_t_neg"], 0.0, 0.02)):
            return False
        if not (_in_range(c_h["q_col_end"], 3.0, c_h["q_col_init"] - 0.35) and _in_range(c_h["E_bulk_in"], 0.10, 0.20) and c_h["E_bulk_out"] > 0.05):
            return False
        if abs(c_h["E_heat_brane"] - (c_h["E_valve_work"] - c_h["E_bulk_in"])) > 1.0e-10:
            return False
        if not (_in_range(c_h["E_valve_work"], -0.60, -0.45) and c_h["max_Rm_wall"] < 1.0e-12 and c_h["pde_energy_rel"] < 5.0e-3 and c_h["max_friedmann_resid"] < 1.0e-11):
            return False
        if abs(c_h["dP_b_end"] - P35A_Z_B * c_h["v_w_end"]) > 1.0e-12:
            return False

    if not (cd["hit_S_zero"] and cd["event_type"] == "expanding_branch_lost" and _in_range(cd["t_end"], 0.90, 1.05)):
        return False
    if not (_in_range(cd["min_rho_r"], -0.15, -0.05) and _in_range(cd["rho_r_end"], -0.15, -0.05) and cd["t_neg_rad"] is not None and _in_range(cd["t_neg_rad"], 0.55, 0.70)):
        return False
    # Cold pre-positivity-failure cancellation fails (>25% deficit remaining when rho_r hits 0!)
    if not (_in_range(cd["weinberg_deficit_at_t_neg"], 0.25, 0.85)):
        return False
    if abs(cd["E_heat_brane"] - (cd["E_valve_work"] - cd["E_bulk_in"])) > 1.0e-10:
        return False
    if not (_in_range(cd["q_col_end"], 3.8, cd["q_col_init"] - 0.02) and _in_range(cd["E_valve_work"], -0.45, -0.30) and cd["max_Rm_wall"] < 1.0e-12 and cd["pde_energy_rel"] < 5.0e-3 and cd["max_friedmann_resid"] < 1.0e-11):
        return False
    if abs(cd["dP_b_end"] - P35A_Z_B * cd["v_w_end"]) > 1.0e-12:
        return False

    # 5. Refinement, excess accounting, and far-boundary transmission checks
    exp_c1t = abs(pf["t_end"] - pc["t_end"]) / pf["t_end"]
    exp_c1e = abs(pf["E_bulk_in"] - pc["E_bulk_in"]) / pf["E_bulk_in"]
    exp_c2t = abs(hf["t_end"] - hc["t_end"]) / hf["t_end"]
    exp_c2e = abs(hf["E_bulk_in"] - hc["E_bulk_in"]) / hf["E_bulk_in"]
    exp_exc = 0.5 * P35_KAPPA_Q * (P35_DQ_PERT ** 2)
    exp_acc = (pf["E_bulk_in"] + pf["E_heat_brane"]) / exp_exc
    exp_trans = pf["E_bulk_out"] / pf["E_bulk_in"]
    for k, target, lim in (
        ("conv_5a1_t_rel", exp_c1t, 1.0e-3),
        ("conv_5a1_E_rel", exp_c1e, 1.0e-3),
        ("conv_5a2_t_rel", exp_c2t, 1.0e-3),
        ("conv_5a2_E_rel", exp_c2e, 1.0e-3),
    ):
        if not (_is_finite_real(d.get(k)) and abs(float(d[k]) - target) < 1.0e-12 and target < lim):
            return False
    if not (_is_finite_real(d.get("pert_init_excess")) and abs(float(d["pert_init_excess"]) - exp_exc) < 1.0e-12):
        return False
    if not (_is_finite_real(d.get("pert_accounted_frac")) and abs(float(d["pert_accounted_frac"]) - exp_acc) < 1.0e-12 and _in_range(exp_acc, 0.98, 1.001)):
        return False
    if not (_is_finite_real(d.get("far_boundary_transmitted_frac")) and abs(float(d["far_boundary_transmitted_frac"]) - exp_trans) < 1.0e-12 and exp_trans > 0.80):
        return False
    return True


def _check_p35b_branch(br: Any, exp_n_chi: int) -> bool:
    if not isinstance(br, dict):
        return False
    if not (_is_plain_int(br.get("N_chi")) and br["N_chi"] == exp_n_chi):
        return False
    req_f = (
        "v_star", "gap_resid", "V_star", "Vpp_star", "Vpp_fd_rel_err",
        "C_eff", "F0_p26", "Z_v", "dlnFinv_dlnv", "dlnGcav_dlnv", "dlnGcav_fd_rel_err",
        "omega_BD_if_light", "gamma_PPN_if_light", "cassini_dist_uncert_if_light",
        "dGcav_over_G_yr_if_light_at_H0", "llr_dist_uncert_if_light_at_H0",
        "dv_additive", "eps_ew_over_lam4_p26", "frac_abs_ew_beta2", "frac_abs_ew_beta4",
        "small_pert_eps_test", "frac_abs_test_live_brentq", "frac_abs_test_analytic",
        "frac_abs_test_rel_err",
    )
    for k in req_f:
        if not _is_finite_real(br.get(k)):
            return False

    v_s = float(br["v_star"])
    gap_e = abs(_njl_dV(v_s, exp_n_chi))
    if not (_in_range(v_s, 0.10, 0.50) and gap_e < 1.0e-12 and float(br["gap_resid"]) >= 0.0 and abs(float(br["gap_resid"]) - gap_e) <= 1.0e-12 * gap_e + 1.0e-19):
        return False
    if abs(float(br["V_star"]) - _njl_V_eff(v_s, exp_n_chi)) > 1.0e-12:
        return False
    Vpp_exp = _njl_d2V(v_s, exp_n_chi)
    if not (Vpp_exp > 0.01 and abs(float(br["Vpp_star"]) - Vpp_exp) < 1.0e-12):
        return False

    # Recompute exact Probe 26 calibration F0 = C_eff/(96 pi^2), Z_v, omega_BD, gamma_PPN, G_Cav drift
    u = v_s * v_s
    e1u = float(spsp.exp1(u))
    C_exp = 2.0 * float(exp_n_chi) * _schwinger_W(u) + P35B_C_QED_SLAB
    F0, Fp, Zv_exp, om_exp, _ = _njl_p26_F_and_Gcav(v_s, exp_n_chi)
    dlnF_exp = -v_s * (Fp / F0)
    Fpp = (-4.0 * float(exp_n_chi) / (96.0 * (math.pi ** 2))) * (e1u - 2.0 * math.exp(-u))
    Zvp = (float(exp_n_chi) / (8.0 * (math.pi ** 2))) * (-2.0 * math.exp(-u) / v_s + (4.0 / 3.0) * v_s * math.exp(-u))
    omp = om_exp * (Fp / F0 + Zvp / Zv_exp - 2.0 * Fpp / Fp)
    dlnGcav_exp = v_s * (-Fp / F0 - 2.0 * omp / ((2.0 * om_exp + 4.0) * (2.0 * om_exp + 3.0)))
    gam_exp = (1.0 + om_exp) / (2.0 + om_exp)
    csig_exp = abs((gam_exp - 1.0) - P35B_CASSINI_MEAN) / P35B_CASSINI_SIGMA
    dGcav_yr_exp = dlnGcav_exp * P35B_H0_PER_YR
    llr_exp = abs(dGcav_yr_exp - P35B_LLR_MEAN) / P35B_LLR_SIGMA

    eps_ew_exp = P35B_DV_EW_GEV4 / (P35B_LAM_GRAIN_P26_GEV ** 4)
    fb2_exp = (4.0 / (2.0 * (v_s ** 2) * Vpp_exp)) * eps_ew_exp
    fb4_exp = (16.0 / (2.0 * (v_s ** 2) * Vpp_exp)) * eps_ew_exp
    ft_an_exp = (16.0 / (2.0 * (v_s ** 2) * Vpp_exp)) * P35B_EPS_TEST

    # Independent live recomputation of FD & nonlinear brentq witnesses (closes Codex H7-B completely!)
    vpp_fd_exp, gcav_fd_exp, live_brentq_exp = _compute_p35b_branch_witnesses(v_s, exp_n_chi)
    rel_t_exp = abs(live_brentq_exp - ft_an_exp) / ft_an_exp

    checks = (
        ("C_eff", C_exp, 1.0e-11),
        ("F0_p26", F0, 1.0e-12),
        ("Z_v", Zv_exp, 1.0e-12),
        ("dlnFinv_dlnv", dlnF_exp, 1.0e-12),
        ("dlnGcav_dlnv", dlnGcav_exp, 1.0e-12),
        ("omega_BD_if_light", om_exp, 1.0e-10),
        ("gamma_PPN_if_light", gam_exp, 1.0e-12),
        ("cassini_dist_uncert_if_light", csig_exp, 1.0e-6),
        ("dGcav_over_G_yr_if_light_at_H0", dGcav_yr_exp, 1.0e-20),
        ("llr_dist_uncert_if_light_at_H0", llr_exp, 1.0e-6),
        ("eps_ew_over_lam4_p26", eps_ew_exp, 1.0e-80),
        ("frac_abs_ew_beta2", fb2_exp, 1.0e-75),
        ("frac_abs_ew_beta4", fb4_exp, 1.0e-75),
        ("small_pert_eps_test", P35B_EPS_TEST, 1.0e-18),
        ("frac_abs_test_analytic", ft_an_exp, 1.0e-12),
        ("frac_abs_test_live_brentq", live_brentq_exp, 1.0e-12),
        ("frac_abs_test_rel_err", rel_t_exp, 1.0e-12 * rel_t_exp + 1.0e-16),
        ("Vpp_fd_rel_err", vpp_fd_exp, 1.0e-12 * vpp_fd_exp + 1.0e-16),
        ("dlnGcav_fd_rel_err", gcav_fd_exp, 1.0e-12 * gcav_fd_exp + 1.0e-16),
    )
    for k, tgt, tol in checks:
        if abs(float(br[k]) - tgt) > tol:
            return False
    if float(br["Vpp_fd_rel_err"]) < 0.0 or float(br["dlnGcav_fd_rel_err"]) < 0.0 or float(br["frac_abs_test_rel_err"]) < 0.0:
        return False
    if float(br["dv_additive"]) != 0.0:
        return False
    if not (_in_range(vpp_fd_exp, 0.0, 1.0e-9) and _in_range(gcav_fd_exp, 0.0, 1.0e-10) and _in_range(rel_t_exp, 0.0, 5.0e-3)):
        return False
    if not (fb4_exp < 1.0e-64 and csig_exp > 3000.0 and llr_exp > 200.0):
        return False
    return True


def _check_p35b(d: Any) -> bool:
    if not isinstance(d, dict) or d.get("module") != "P35B":
        return False
    sym = d.get("sympy")
    if not isinstance(sym, dict):
        return False
    for k in (
        "covariant_5d_divT_exact",
        "stationary_w_minus1_vs_rad_exact",
        "njl_additive_and_mult_exact",
        "jordan_bd_gamma_and_Gcav_exact",
    ):
        if sym.get(k) is not True:
            return False
    cal = d.get("p26_calibration")
    if not isinstance(cal, dict):
        return False
    for k, tgt in (
        ("C_eff", P35B_C_EFF_P26),
        ("F0_eq_C_over_96pi2", P35B_C_EFF_P26 / (96.0 * (math.pi ** 2))),
        ("lam_grain_over_Mpl_red", P35B_LAM_OVER_MPL_P26),
        ("lam_grain_GeV", P35B_LAM_GRAIN_P26_GEV),
    ):
        if not (_is_finite_real(cal.get(k)) and abs(float(cal[k]) - tgt) <= 1.0e-11 * max(1.0, abs(tgt))):
            return False
    if not _check_p35b_branch(d.get("N9_branch"), 9):
        return False
    if not _check_p35b_branch(d.get("N12_branch"), 12):
        return False
    return True


def _check_5c_case(case: Any, exp_model: str, exp_rho_r0: float) -> bool:
    if not isinstance(case, dict):
        return False
    req_keys = {
        "model", "rho_r0", "sol_success", "t_end", "H_init", "H_end", "min_H",
        "phi_end", "phidot_end", "higgs_kin_over_rho_r_end", "V_shift_end",
        "rho_r_end", "min_rho_r", "coupling_init", "coupling_end", "q_dec_init",
        "q_dec_end", "selftune_3H2_over_abs_dV", "rad_grav_3H2_over_rho_r",
        "K_gw_rel_end", "c_gw2_end", "cs2_2fluid_end", "x_max_rad_end",
        "max_friedmann_resid_dop853", "max_friedmann_resid_rk4", "pi_s_rel_drift",
        "dop853_vs_rk4_rel_diff",
    }
    if not req_keys.issubset(case.keys()):
        return False
    if case["model"] != exp_model or case["sol_success"] is not True:
        return False
    for k in req_keys - {"model", "sol_success", "cs2_2fluid_end", "x_max_rad_end"}:
        if not _is_finite_real(case[k]):
            return False
    if abs(float(case["rho_r0"]) - exp_rho_r0) > 1.0e-12:
        return False
    if abs(float(case["t_end"]) - P35_T_MAX) > 1.0e-12:
        return False

    if exp_model == "5C2_john":
        H0_e = math.sqrt(exp_rho_r0 / (3.0 * (1.0 - 3.0 * P35C_Y0_JOHN)))
        q0_e = _recompute_5c_q_dec(exp_model, H0_e, 0.0, exp_rho_r0, P35C_Y0_JOHN)
    else:
        H0_e = math.sqrt(exp_rho_r0 / (3.0 * (1.0 - P35C_X0_GAL)))
        q0_e = _recompute_5c_q_dec(exp_model, H0_e, 0.0, exp_rho_r0, P35C_X0_GAL)
    if abs(float(case["H_init"]) - H0_e) > 1.0e-12 or abs(float(case["q_dec_init"]) - q0_e) > 1.0e-12:
        return False
    if not _in_range(case["H_end"], 1.0e-8, H0_e):
        return False
    # Since Hd < 0 everywhere on positive-bath John (y_J>0) & Galileon (x>0), H(t) decreases monotonically -> min_H == H_end! (Closes Codex H7!)
    if abs(float(case["min_H"]) - float(case["H_end"])) > 1.0e-12:
        return False
    if not (_in_range(case["min_rho_r"], 1.0e-6, float(case["rho_r_end"]) + 1.0e-12) and float(case["min_rho_r"]) <= exp_rho_r0 + 1.0e-12 and float(case["rho_r_end"]) <= exp_rho_r0 + P35_V_INIT + 1.0e-9):
        return False
    if not (_in_range(case["phi_end"], 0.45, 0.55) and _in_range(case["phidot_end"], -1.0e-3, 1.0e-3)):
        return False
    exp_vsh = _higgs_V_shift(float(case["phi_end"]))
    if abs(float(case["V_shift_end"]) - exp_vsh) > 1.0e-12 or exp_vsh > -0.50:
        return False
    H_end = float(case["H_end"])
    phid_end = float(case["phidot_end"])
    rhor_end = float(case["rho_r_end"])
    exp_hk = (0.5 * phid_end * phid_end) / max(rhor_end, 1.0e-30)
    if abs(float(case["higgs_kin_over_rho_r_end"]) - exp_hk) > 1.0e-12 or exp_hk > 1.0e-7:
        return False
    exp_st = (3.0 * H_end * H_end) / abs(exp_vsh)
    exp_rg = (3.0 * H_end * H_end) / max(rhor_end, 1.0e-30)
    if abs(float(case["selftune_3H2_over_abs_dV"]) - exp_st) > 1.0e-12:
        return False
    if abs(float(case["rad_grav_3H2_over_rho_r"]) - exp_rg) > 1.0e-10:
        return False
    if not _in_range(case["max_friedmann_resid_dop853"], 0.0, 1.0e-10):
        return False
    if not _in_range(case["max_friedmann_resid_rk4"], 0.0, 1.0e-8):
        return False
    if not _in_range(case["pi_s_rel_drift"], 0.0, 1.0e-10):
        return False
    if not _in_range(case["dop853_vs_rk4_rel_diff"], 0.0, 1.0e-8):
        return False

    # Recompute exact Friedmann & q_dec_end from endpoint state (closes Codex H7-C!)
    if exp_model == "5C2_john":
        if case["cs2_2fluid_end"] is not None or case["x_max_rad_end"] is not None:
            return False
        if abs(float(case["coupling_init"]) - P35C_Y0_JOHN) > 1.0e-12:
            return False
        if not _in_range(case["coupling_end"], 50.0, 1.0e6):
            return False
        yj = float(case["coupling_end"])
        f_end = abs(3.0 * H_end * H_end * (1.0 - 3.0 * yj) - (rhor_end + 0.5 * phid_end * phid_end + exp_vsh))
        if f_end > float(case["max_friedmann_resid_dop853"]) + 1.0e-10:
            return False
        q_end_exp = _recompute_5c_q_dec(exp_model, H_end, phid_end, rhor_end, yj)
        if abs(float(case["q_dec_end"]) - q_end_exp) > 1.0e-10:
            return False
        if abs(float(case["K_gw_rel_end"]) - (1.0 - yj)) > 1.0e-10:
            return False
        if abs(float(case["c_gw2_end"]) - (1.0 + yj) / (1.0 - yj)) > 1.0e-10:
            return False
        if not (_in_range(q_end_exp, 2.0, 20.0) and exp_st < 1.0e-2):
            return False
    else:
        if not (_is_finite_real(case["cs2_2fluid_end"]) and _is_finite_real(case["x_max_rad_end"])):
            return False
        if abs(float(case["coupling_init"]) - P35C_X0_GAL) > 1.0e-12:
            return False
        if not _in_range(case["coupling_end"], 1000.0, 1.0e8):
            return False
        xv = float(case["coupling_end"])
        f_end = abs(3.0 * H_end * H_end * (1.0 - xv) - (rhor_end + 0.5 * phid_end * phid_end + exp_vsh))
        if f_end > float(case["max_friedmann_resid_dop853"]) + 1.0e-10:
            return False
        q_end_exp = _recompute_5c_q_dec(exp_model, H_end, phid_end, rhor_end, xv)
        if abs(float(case["q_dec_end"]) - q_end_exp) > 1.0e-10:
            return False
        Om_r = rhor_end / (3.0 * H_end * H_end)
        exp_cs2 = (16.0 * Om_r - xv * xv + 16.0 * xv + 8.0) / (3.0 * ((xv + 4.0) ** 2))
        exp_xmax_r = 8.0 + math.sqrt(72.0 + 16.0 * Om_r)
        if abs(float(case["cs2_2fluid_end"]) - exp_cs2) > 1.0e-10:
            return False
        if abs(float(case["x_max_rad_end"]) - exp_xmax_r) > 1.0e-10:
            return False
        if not (xv > exp_xmax_r and exp_cs2 < -0.30 and _in_range(q_end_exp, 20.0, 1.0e4)):
            return False
        if not (abs(float(case["K_gw_rel_end"]) - 1.0) < 1.0e-12 and abs(float(case["c_gw2_end"]) - 1.0) < 1.0e-12):
            return False
        if not (exp_st < 1.0e-4 and exp_rg < 1.0e-3):
            return False
    return True


def _check_p35c(d: Any, p35a: Any, p35b: Any) -> bool:
    if not isinstance(d, dict) or d.get("module") != "P35C":
        return False
    if not (_check_p35a(p35a) and _check_p35b(p35b)):
        return False
    sym = d.get("sympy")
    if not isinstance(sym, dict):
        return False
    bool_keys = (
        "c51_fTq_coupled_exact",
        "c51_sqrtT_drops_out",
        "c51_sublin_counterexample_exact",
        "c51_singular_inv_FT_vanishes",
        "c52_john_friedmann_exact",
        "c52_john_qdec_lim_2",
        "c52_john_tt_speed_and_ghost_exact",
        "c53a_tvec_tt_luminal_exact",
        "c53a_tvec_lin_vs_exp_exact",
        "c53a_5x5_gauge_inv_tachyon_exact",
        "c53a_3d_star_exact",
        "c53b_gal_ibp_flrw_exact",
        "c53b_adm_2fluid_eigenmodes_exact",
        "c53b_rad_ceiling_formula_exact",
        "c53b_gen_n_qdec_lim_6n2_exact",
        "c53b_gen_n_cs2_lim_minus_third_exact",
    )
    for k in bool_keys:
        if sym.get(k) is not True:
            return False
    x_max_exp = 8.0 + 6.0 * math.sqrt(2.0)
    if not (_is_finite_real(sym.get("c53b_n1_x_max_vac_val")) and abs(float(sym["c53b_n1_x_max_vac_val"]) - x_max_exp) < 1.0e-12):
        return False

    cases = d.get("cases")
    if not isinstance(cases, dict):
        return False
    c_specs = {
        "5C2_john_hot": ("5C2_john", P35_RHO_R0_HOT),
        "5C2_john_cold": ("5C2_john", P35_RHO_R0_COLD),
        "5C3b_galileon_hot": ("5C3b_galileon", P35_RHO_R0_HOT),
        "5C3b_galileon_cold": ("5C3b_galileon", P35_RHO_R0_COLD),
    }
    if set(cases.keys()) != set(c_specs.keys()):
        return False
    for cname, sp_t in c_specs.items():
        if not _check_5c_case(cases[cname], *sp_t):
            return False

    if d.get("matrix_mechanisms") != list(MATRIX_MECHANISMS):
        return False
    if d.get("matrix_gates") != list(MATRIX_GATES):
        return False
    mat = d.get("matrix")
    if not isinstance(mat, dict) or set(mat.keys()) != set(MATRIX_MECHANISMS):
        return False
    exp_mat = _build_p35c_matrix(p35a, p35b, sym, cases)
    for mech in MATRIX_MECHANISMS:
        row = mat.get(mech)
        if not isinstance(row, dict) or set(row.keys()) != set(MATRIX_GATES):
            return False
        for gate in MATRIX_GATES:
            cell = row.get(gate)
            exp_cell = exp_mat[mech][gate]
            if not isinstance(cell, dict) or set(cell.keys()) != {"status", "evidence_kind", "basis"}:
                return False
            if cell["status"] not in ALLOWED_CELL_STATUSES or cell["evidence_kind"] not in ALLOWED_EVIDENCE_KINDS:
                return False
            # Affirmative status check against EXPECTED_MATRIX_STATUSES + exact rebuilt cell match (closes Codex H7-C!)
            if cell["status"] != EXPECTED_MATRIX_STATUSES[mech][gate]:
                return False
            if cell != exp_cell:
                return False

    if not (_is_plain_int(d.get("n_mechanisms_tested")) and d["n_mechanisms_tested"] == len(MATRIX_MECHANISMS)):
        return False
    if not (_is_plain_int(d.get("n_survivors_no_kill")) and d["n_survivors_no_kill"] == 0):
        return False
    if d.get("survivors_no_kill") != []:
        return False

    # Exact canonical scope-notes validation (prevents appended false-scope tampering, closes Codex M4!)
    sn = d.get("scope_notes")
    if not isinstance(sn, dict):
        return False
    if set(sn.keys()) != {"what_probe35_proves", "what_remains_open", "tested_closures_list", "excluded_universal_claim"}:
        return False
    if sn.get("tested_closures_list") != list(MATRIX_MECHANISMS):
        return False
    if sn.get("excluded_universal_claim") is not False:
        return False
    if sn.get("what_probe35_proves") != EXPECTED_SCOPE_PROVES:
        return False
    if sn.get("what_remains_open") != EXPECTED_SCOPE_OPEN:
        return False
    return True


def _has_execution_structure(p35a: Any, p35b: Any, p35c: Any) -> bool:
    """
    Verify genuine typed execution evidence across all three modules independently
    of physics pass flags (rejects None-padded stubs, closes Codex M4!).
    """
    if not (isinstance(p35a, dict) and isinstance(p35b, dict) and isinstance(p35c, dict)):
        return False
    if p35a.get("module") != "P35A" or p35b.get("module") != "P35B" or p35c.get("module") != "P35C":
        return False

    # P35A typed execution evidence
    sa = p35a.get("sympy")
    ca = p35a.get("cases")
    if not (isinstance(sa, dict) and len(sa) == 5 and all(isinstance(v, bool) for v in sa.values())):
        return False
    if not (isinstance(ca, dict) and len(ca) == 7):
        return False
    for c in ca.values():
        if not (
            isinstance(c, dict)
            and isinstance(c.get("mode"), str)
            and _is_plain_int(c.get("Nz"))
            and _is_finite_real(c.get("t_end"))
            and _is_finite_real(c.get("S_end"))
            and _is_finite_real(c.get("min_rho_r"))
            and _is_finite_real(c.get("max_friedmann_resid"))
        ):
            return False

    # P35B typed execution evidence
    sb = p35b.get("sympy")
    if not (isinstance(sb, dict) and len(sb) == 4 and all(isinstance(v, bool) for v in sb.values())):
        return False
    for bk in ("N9_branch", "N12_branch"):
        br = p35b.get(bk)
        if not (
            isinstance(br, dict)
            and _is_plain_int(br.get("N_chi"))
            and _is_finite_real(br.get("v_star"))
            and _is_finite_real(br.get("omega_BD_if_light"))
            and _is_finite_real(br.get("gamma_PPN_if_light"))
            and _is_finite_real(br.get("frac_abs_test_live_brentq"))
        ):
            return False

    # P35C typed execution evidence
    sc = p35c.get("sympy")
    cc = p35c.get("cases")
    mat = p35c.get("matrix")
    if not (isinstance(sc, dict) and len(sc) == 17):
        return False
    if sum(1 for v in sc.values() if isinstance(v, bool)) != 16 or not _is_finite_real(sc.get("c53b_n1_x_max_vac_val")):
        return False
    if not (isinstance(cc, dict) and len(cc) == 4):
        return False
    for c in cc.values():
        if not (
            isinstance(c, dict)
            and isinstance(c.get("model"), str)
            and isinstance(c.get("sol_success"), bool)
            and _is_finite_real(c.get("H_end"))
            and _is_finite_real(c.get("q_dec_end"))
            and _is_finite_real(c.get("dop853_vs_rk4_rel_diff"))
        ):
            return False
    if not (isinstance(mat, dict) and set(mat.keys()) == set(MATRIX_MECHANISMS)):
        return False
    for mech in MATRIX_MECHANISMS:
        row = mat.get(mech)
        if not (isinstance(row, dict) and set(row.keys()) == set(MATRIX_GATES)):
            return False
        for gate in MATRIX_GATES:
            cell = row.get(gate)
            if not (
                isinstance(cell, dict)
                and cell.get("status") in ALLOWED_CELL_STATUSES
                and cell.get("evidence_kind") in ALLOWED_EVIDENCE_KINDS
                and isinstance(cell.get("basis"), str)
                and len(cell["basis"]) > 0
            ):
                return False
    return True


def validate_results_dict(data: Any) -> Tuple[bool, bool]:
    """
    Hardened offline JSON validator returning (ok_exec, ok_all).
    Never raises on arbitrary malformed JSON (including 401-digit integers);
    requires live script file presence for SHA-256 verification, full typed
    execution evidence, exact algebraic & numerical witnesses, canonical scope
    notes, and all 40 affirmative matrix cells.
    """
    if not isinstance(data, dict):
        return False, False
    req_top = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if not req_top.issubset(data.keys()):
        return False, False
    if data.get("probe_version") != PROBE_VERSION:
        return False, False
    sha = data.get("script_sha256")
    if not (isinstance(sha, str) and len(sha) == 64 and all(c in "0123456789abcdef" for c in sha)):
        return False, False
    if not SCRIPT_PATH.is_file() or sha != compute_script_sha256(SCRIPT_PATH):
        return False, False
    if not (_is_finite_real(data.get("elapsed_seconds")) and float(data["elapsed_seconds"]) >= 0.0):
        return False, False
    if not (_is_plain_int(data.get("warnings_count")) and data["warnings_count"] == 0):
        return False, False
    if not (isinstance(data.get("all_modules_executed_ok"), bool) and isinstance(data.get("run_valid"), bool)):
        return False, False
    if not (_is_plain_int(data.get("n_passed")) and _is_plain_int(data.get("n_total")) and data["n_total"] == 3):
        return False, False

    mods = data.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P35A", "P35B", "P35C"}:
        return False, False
    p35a, p35b, p35c = mods["P35A"], mods["P35B"], mods["P35C"]
    if not _has_execution_structure(p35a, p35b, p35c):
        return False, False
    if not (isinstance(p35a.get("passed"), bool) and isinstance(p35b.get("passed"), bool) and isinstance(p35c.get("passed"), bool)):
        return False, False

    ok_a = _check_p35a(p35a)
    ok_b = _check_p35b(p35b)
    ok_c = _check_p35c(p35c, p35a, p35b)

    exp_n_passed = int(ok_a) + int(ok_b) + int(ok_c)
    exp_run_valid = bool(ok_a and ok_b and ok_c and data["all_modules_executed_ok"] is True and data["warnings_count"] == 0)
    flags_match = (
        p35a["passed"] is ok_a
        and p35b["passed"] is ok_b
        and p35c["passed"] is ok_c
        and data["n_passed"] == exp_n_passed
        and data["run_valid"] is exp_run_valid
    )
    ok_exec = (
        data["all_modules_executed_ok"] is True
        and data["warnings_count"] == 0
        and flags_match
    )
    ok_all = ok_exec and ok_a and ok_b and ok_c and (data["run_valid"] is True)
    return ok_exec, ok_all


# =============================================================================
# MAIN EXECUTION & DETERMINISTIC STDOUT REPORT
# =============================================================================

def format_stdout_report(data: Dict[str, Any]) -> str:
    p35a = data["modules"]["P35A"]
    p35b = data["modules"]["P35B"]
    p35c = data["modules"]["P35C"]
    ca = p35a["cases"]
    sw = p35a["steady_wind_analytic"]
    b9 = p35b["N9_branch"]
    b12 = p35b["N12_branch"]
    cal = p35b["p26_calibration"]
    cc = p35c["cases"]
    sc = p35c["sympy"]
    mat = p35c["matrix"]

    n_sa_ok = sum(1 for v in p35a["sympy"].values() if v is True)
    n_sa_tot = sum(1 for v in p35a["sympy"].values() if isinstance(v, bool))
    n_sb_ok = sum(1 for v in p35b["sympy"].values() if v is True)
    n_sb_tot = sum(1 for v in p35b["sympy"].values() if isinstance(v, bool))
    n_sc_ok = sum(1 for v in sc.values() if v is True)
    n_sc_tot = sum(1 for v in sc.values() if isinstance(v, bool))

    short = {"PASS_LIVE": "PASS", "FAIL_KILLED": "KILL", "OPEN_UNTESTED": "OPEN"}
    a1_un = ca["5A1_sommerfeld_unpert"]
    a1_pf = ca["5A1_sommerfeld_pert_fine"]
    a1_rf = ca["5A1_reflecting_mustfail"]
    a2_hf = ca["5A2_dc_wind_hot_fine"]
    a2_cd = ca["5A2_dc_wind_cold"]

    lines: List[str] = [
        f"Probe 35 ({data['probe_version']}) — Stage 3 KT-5: Dynamical Resting-Medium Weight (5A / 5B / 5C)",
        f"  status: {data['n_passed']}/{data['n_total']} PASS | run_valid={data['run_valid']} | warnings={data['warnings_count']} | sha256={data['script_sha256'][:16]}",
        "",
        f"[P35A] Candidate 5A — Finite-Speed 1+1D Bulk Acoustic Venting ({'PASS' if p35a['passed'] else 'FAIL'}):",
        f"  SymPy {n_sa_ok}/{n_sa_tot} exact (Riemann, acoustic energy, first-law mass-flux, DC wind, closed-form outgoing q(t))",
        f"  5A-1 unpert Sommerfeld (Lw={P35A_LW_MATCHED}): {a1_un['event_type']} t={a1_un['t_end']:.5f} weinberg={a1_un['weinberg_deficit']:.6f} min_r={a1_un['min_rho_r']:.5f}",
        f"  5A-1 pert (fine Nz={P35A_NZ_FINE}, Lw={P35A_LW_MATCHED}): {a1_pf['event_type']} t={a1_pf['t_end']:.5f} E_in={a1_pf['E_bulk_in']:.5f} E_out={a1_pf['E_bulk_out']:.5f} ({p35a['far_boundary_transmitted_frac']*100:.1f}%) q_err={a1_pf['q_exact_err']:.2e} pde_rel={a1_pf['pde_energy_rel']:.2e}",
        f"  5A-1 reflecting MUST-FAIL (same Lw={P35A_LW_MATCHED}): {a1_rf['event_type']} t={a1_rf['t_end']:.5f} maxRm={a1_rf['max_Rm_wall']:.3f} E_in={a1_rf['E_bulk_in']:.5f} E_out={a1_rf['E_bulk_out']:.1e}",
        f"  5A-2 DC closure (v*={sw['v_w_star']:.4f}, J*={sw['J_bulk_star']:.5f}, const-wind extrap t_evap={sw['t_evap_const_wind_extrap']:.2f}): hot min_r={a2_hf['min_rho_r']:+.5f} (t_neg={_fmt_opt_float(a2_hf['t_neg_rad'])}, def@neg={_fmt_opt_float(a2_hf['weinberg_deficit_at_t_neg'], '.4f')}, S=0@{a2_hf['t_end']:.4f}), cold min_r={a2_cd['min_rho_r']:+.5f} (t_neg={_fmt_opt_float(a2_cd['t_neg_rad'])}, def@neg={_fmt_opt_float(a2_cd['weinberg_deficit_at_t_neg'], '.4f')}, S=0@{a2_cd['t_end']:.4f})",
        f"  Refinement (Nz {P35A_NZ_COARSE}->{P35A_NZ_FINE}): 5A1 dt_rel={p35a['conv_5a1_t_rel']:.2e} dE_rel={p35a['conv_5a1_E_rel']:.2e} | 5A2 dt_rel={p35a['conv_5a2_t_rel']:.2e} dE_rel={p35a['conv_5a2_E_rel']:.2e}",
        "",
        f"[P35B] Candidate 5B — 5D Product-Metric Continuity & Probe 26 NJL Gap ({'PASS' if p35b['passed'] else 'FAIL'}):",
        f"  SymPy {n_sb_ok}/{n_sb_tot} exact | Probe 26 calibration: F0=C/96pi^2={cal['F0_eq_C_over_96pi2']:.6f}, Lam={cal['lam_grain_GeV']:.3e} GeV",
        f"  N_chi=9  (v*={b9['v_star']:.6f}): add dv={b9['dv_additive']:.3g} | heavy b4 abs={b9['frac_abs_ew_beta4']:.2e} | light om_BD={b9['omega_BD_if_light']:.3f}, gam={b9['gamma_PPN_if_light']:.5f} ({b9['cassini_dist_uncert_if_light']:.0f} sig), dGcav/G@H0={b9['dGcav_over_G_yr_if_light_at_H0']:.2e} ({b9['llr_dist_uncert_if_light_at_H0']:.0f} sig)",
        f"  N_chi=12 (v*={b12['v_star']:.6f}): add dv={b12['dv_additive']:.3g} | heavy b4 abs={b12['frac_abs_ew_beta4']:.2e} | light om_BD={b12['omega_BD_if_light']:.3f}, gam={b12['gamma_PPN_if_light']:.5f} ({b12['cassini_dist_uncert_if_light']:.0f} sig), dGcav/G@H0={b12['dGcav_over_G_yr_if_light_at_H0']:.2e} ({b12['llr_dist_uncert_if_light_at_H0']:.0f} sig)",
        "",
        f"[P35C] Candidate 5C — Teleparallel/Horndeski Self-Tuning & 8x5 Matrix ({'PASS' if p35c['passed'] else 'FAIL'}):",
        f"  SymPy {n_sc_ok}/{n_sc_tot} exact (5C-1 coupled F(T,q), 5C-2 John TT/q_dec, 5C-3a luminal TT + 5x5 tachyon + 3D star, 5C-3b 2-fluid ADM & gen-n cs2->-1/3, vac x_max={sc['c53b_n1_x_max_vac_val']:.4f})",
        f"  5C-2 Fab-Four John hot/cold: 3H^2/|dV|={cc['5C2_john_hot']['selftune_3H2_over_abs_dV']:.2e}/{cc['5C2_john_cold']['selftune_3H2_over_abs_dV']:.2e}, min_r={cc['5C2_john_hot']['min_rho_r']:.4f}/{cc['5C2_john_cold']['min_rho_r']:.4f}, q_dec={cc['5C2_john_hot']['q_dec_end']:.3f}/{cc['5C2_john_cold']['q_dec_end']:.3f}, y_J={cc['5C2_john_hot']['coupling_end']:.2f}, K_GW_rel={cc['5C2_john_hot']['K_gw_rel_end']:.2f}, c_GW^2={cc['5C2_john_hot']['c_gw2_end']:.4f}",
        f"  5C-3b Cubic Galileon hot/cold: 3H^2/|dV|={cc['5C3b_galileon_hot']['selftune_3H2_over_abs_dV']:.2e}/{cc['5C3b_galileon_cold']['selftune_3H2_over_abs_dV']:.2e}, min_r={cc['5C3b_galileon_hot']['min_rho_r']:.4f}/{cc['5C3b_galileon_cold']['min_rho_r']:.4f}, q_dec={cc['5C3b_galileon_hot']['q_dec_end']:.2f}/{cc['5C3b_galileon_cold']['q_dec_end']:.2f}, x={cc['5C3b_galileon_hot']['coupling_end']:.1f} (rad_max={cc['5C3b_galileon_hot']['x_max_rad_end']:.1f}), cs2_2f={cc['5C3b_galileon_hot']['cs2_2fluid_end']:.4f}",
        f"  Honest 8x5 Matrix [G1_dV / G2_Pos / G3_Cosm / G4_Wave / G5_PPN] (survivors={p35c['n_survivors_no_kill']}/{p35c['n_mechanisms_tested']}):",
    ]
    for mech in MATRIX_MECHANISMS:
        tags = "/".join(short[mat[mech][g]["status"]] for g in MATRIX_GATES)
        lines.append(f"    {mech:24s}: [{tags}]")
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p35a = run_p35a()
        p35b = run_p35b()
        p35c = run_p35c(p35a, p35b)
    elapsed = time.perf_counter() - t0
    n_passed = int(p35a["passed"]) + int(p35b["passed"]) + int(p35c["passed"])

    data: Dict[str, Any] = {
        "probe_version": PROBE_VERSION,
        "script_sha256": compute_script_sha256(),
        "elapsed_seconds": float(elapsed),
        "warnings_count": int(len(caught)),
        "all_modules_executed_ok": True,
        "n_passed": int(n_passed),
        "n_total": 3,
        "run_valid": bool(p35a["passed"] and p35b["passed"] and p35c["passed"] and len(caught) == 0),
        "modules": {
            "P35A": p35a,
            "P35B": p35b,
            "P35C": p35c,
        },
    }
    ok_exec_final, ok_all_final = validate_results_dict(data)
    if not (ok_exec_final and ok_all_final):
        data["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    report = format_stdout_report(data)
    STDOUT_TXT.write_text(report, encoding="utf-8")
    print(report, end="")
    return 0 if data["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
