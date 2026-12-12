#!/usr/bin/env python3
"""
Probe 30 (Stage 3, Mystery #3, Part 3 — Questions 3 & 4 / KT-1 & KT-2, v3):
Bimetallic-Strip Bending W(x) Under Symmetric vs. Asymmetric 3C Bulk Walls &
Electric-Charge WEP (beta_alpha = d ln alpha_EM / d ln H) + Direct Radion
Screening Recomputed at Path A's Planck-Thin N_lay = 6..10 Grain Layers.

Scope note: Conditional worldvolume EFT, 1D-w pressure-balanced double-well
monopole-condensate BVP, 3D-r biharmonic/Yukawa plate bending BVP, 5D compact
U(1) inhomogeneous mean-field lattice stretching, 2-loop QED RG sensitivity, and
bulk-subtracted 1D-w SUSY heat-kernel radion screening importing Hybrid 1C's
grain scale Lam_grain = sqrt(6) * pi * M_Pl_red = 1.873805e19 GeV (c_grain = 16),
Probe 27's Geometry-3 bulk-subtracted trace operator (N_lay = Lam*H_0 sets the
continuum cutoff ratio, not a 6..10-site lattice), Probe 28's 3C wall profile
and sharp-wall residue H_eff = H + 2/M_b, and Probe 29's Path A (N_lay = 6..10)
and Path B (10 TeV) benchmarks.

Explicit limitations & open items:
  - P30A's worldvolume Volovik theorem establishes Sigma_mech == Lambda_eff =
    eps(q) - q eps'(q) for a worldvolume 3-form potential on a 4D worldvolume;
    it forces Sigma_mech = 0 only when Lambda_eff = 0 is selected. Bulk forms,
    independent interface stress, or dynamical selection of Lambda_eff = 0
    require separate treatment. The 1D-w pressure-balanced walls impose zero
    integrated tension via a fitted uniform core Volovik counter-pressure; the
    unbalanced pressure control is an algebraic bulk potential mismatch (no
    unbalanced BVP solved). As shown explicitly here, the second moment
    I_2(a) = int (w - a)^2 sigma_tot dw is coordinate-shift dependent when
    M_bimet != 0 and multiplies the intrinsic combination (K^2 - K_ij K^ij)/2
    in flat ambient space (Carter & Gregory, hep-th/9410095), so it does NOT
    determine an independent Helfrich bending rigidity D_eff. Minimizing the
    local Helfrich energy density f(K) = Sigma - M_bimet K + (1/2) D_eff K^2
    over local mean curvature K gives a preferred local spontaneous curvature
    K_* = 3/R_* = |M_bimet|/D_eff (a closed round S^3 of fixed area A = 2 pi^2 R^3
    has no independent radius variation and realizes K_* only at compatible
    material area, while a free variable-area S^3 at Sigma = 0 has a sole
    positive stationary point at R = 3 D_eff/(4|M_bimet|) that is a local
    MAXIMUM, hence no finite minimum). Parametric R_curl = 3 D_eff / |M_bimet|
    values reported at D_eff = Sigma_wall * H_s^2 (c_D = 1) remain strictly
    conditional pending an independently matched microscopic bending modulus.
  - P30B's Path A beta_alpha uses the inhomogeneous 1D-w product mean-field
    ansatz under two stipulated microscopic stretching laws (continuum-matched
    anisotropic beta_par = beta_in*(1+sig), beta_perp = beta_in/(1+sig), and
    locked-plaquette RG-only beta_in = const). The locked-plaquette cutoff-RG
    term assumes fixed SM fermion thresholds m_f (co-dilating thresholds m_f ~
    mu_UV give zero d ln(mu_UV/m_f)); EW N=9,10 rows use unit bare Jacobian +
    1-loop QED cutoff proxy. Non-perturbative 5D compact U(1) Monte Carlo
    helicity-modulus derivatives & embedded photon multiplicity (KT-3) and
    non-Abelian SU(2)_L x U(1)_Y / SU(3)_c localization (KT-4) remain OPEN.
  - P30C recomputes Probe 27's continuum Geo-3 bulk-subtracted photon + bilayer
    fermion trace at N_lay = Lam*H_0 in {6, 7, 9, 10, 32} (joint convergence
    <= 0.11%; separation derivative changes by up to 5.95% on box enlargement
    with sign preserved) and evaluates radion radial-gradient acceleration &
    central dense-matter shifts under BOTH canonical Planck stiffness
    (K_H = M_Pl_red^2) and Probe 27's thick-brane bare stiffness (K_H = m_H^2)
    with exact all-x uniform-sphere form factors. Experimental geometry notes:
    Eot-Wash 2020 (PRL 124, 101101) set a 95% CL Yukawa range bound
    lambda < 38.6 um for gravitational-strength coupling at closest plate
    separation d = 52 um; MICROSCOPE 2022 (PRL 129, 121102) measured orbital
    free fall at h = 710 km using Ti/Pt alloys with eta = (-1.5 +- 2.3_stat +-
    1.5_syst) x 10^-15 (here 1.5e-15 is a chosen benchmark target). The
    massless neutron-star central shift (~0.464) is a linear-response
    diagnostic (compactness 2GM/(Rc^2) = 0.622 and |sigma(0)| = 0.941 lie
    outside weak-field perturbation theory). Microscopic crystal radion
    stiffness and breathing gap, common material response, nonlinear stellar
    response, dynamical Volovik q (KT-5), link origin, zero-parameter G and
    alpha_EM, and 0PN two-mouth free fall (KT-6) remain OPEN.

Modules and paired PASS / MUST-FAIL controls:

  P30A — KT-1 (Question 3): Bimetallic-Strip Bending W(x) & Volovik Tension Collapse:
    1. Raw SymPy derivations (5 exact identities):
       - Worldvolume Volovik 3-form identity: Sigma_mech == Lambda_eff =
         eps(q) - q eps'(q) identically from det(delta_ij + W_i W_j).
       - Shift invariance of M_bimet = int (w - a) sigma_tot dw at T = 0, exact
         shift dependence I_2(a) = I_2(0) - 2 a M_0 when M_0 != 0, and Carter-
         Gregory parallel-surface Jacobian det(delta_i^j - w K_i^j) = 1 - w K +
         (w^2/2)(K^2 - K_ij K^ij) + O(w^3) (vanishing for a cylinder while K^2>0).
       - Local Helfrich spontaneous curvature K_* = 3/R_* = |M|/D_eff (df =
         -M^2/(2 D_eff) < 0) for postulated D_eff > 0 vs. free variable-area
         S^3 total energy E_tot(R) = 2 pi^2 R^3 f(3/R) having a local MAXIMUM
         at R = 3 D_eff/(4|M|) and no finite minimum.
       - Exact k^4 / k^4 = 1 trace-curvature contact cancellation for nonzero
         Fourier modes of a linear translation-invariant tensionless plate (D>0)
         and Yukawa decomposition at Sigma > 0.
       - Exact coupled operator factorization (nabla^2 - kappa^2)(D nabla^2 W + M).
    2. Live nonlinear 1D-w 3C monopole-condensate wall BVP (L=24 vs 36, N=801
       vs 1201; quarter-point off-knot ODE defect ~1.6e-10):
       - Symmetric bulk walls (v_- = v_+ = 1.0): exact Delta_P = 0, M_bimet = 0.
       - Algebraic unbalanced bulk pressure control (v_- = 1.25, v_+ = 1.0 at
         fixed lam = 1): Delta_P = +0.3603515625 != 0 (no flat equilibrium).
       - Pressure-balanced asymmetric walls (P_- == P_+, condensate fluctuation
         mass ratio m_phi,L/m_phi,R = v_+/v_- = 1.25x and 2.0x; Probe 28
         dual-photon mass 2*phi scales inversely as v_-/v_+ = 0.8x and 0.5x):
         exact shift-invariant M_bimet = +0.360315 and +0.820858 (shift err <
         1e-13), while I_2(a) flips sign on the 2.0x wall (+4.394 -> -3.815 at
         a = 5). Parametric local-curvature scaling at D_eff = Sigma_wall * H_s^2
         (c_D = 1) gives R_*/H_s = 168.60 (1.25x) and 70.74 (2.0x).
    3. Live 3D-r static plate-bending BVPs (N = 1200 vs 2400, R_max = 30 vs 45):
       - Tensioned bimetallic (Sigma > 0, F_w = 0): exponential Yukawa decay.
       - Tensionless bimetallic (Sigma = 0, F_w = 0): 1/r bending tail W(r) yet
         disjoint-body curvature |nabla^2 W(10)| = exp(-50) = 1.93e-22 (contact
         cancellation) and harmless solar metric distortion (W'(R_sun))^2 = 1.31e-103.
       - Tensioned normal-push MUST-FAIL (Sigma > 0, F_w != 0): 1/r fifth force.

  P30B — KT-2 Part 1 (Question 4): Electric-Charge WEP beta_alpha (Path A vs B):
    1. Raw SymPy continuum 3C beta_alpha derivation (exact positive cutoff sign
       at fixed fermion thresholds).
    2. Separate 2-loop QED UV-to-IR Jacobians at Lam_grain (J = 0.99865460) and
       10 TeV (J = 0.99984235), plus locked-plaquette RG-only beta_alpha = +0.01240.
    3. Continuum 3C Path B (10 TeV) evaluated with J_10TeV: flat QED = -0.86729,
       sharp-3H QED = -0.28083; EW flat = -0.90016, sharp-3H = -0.29180.
    4. Live Path A discrete anisotropic MF slab (N = 6, 7 QED; N = 9, 10 EW;
       step-halving h = 1e-3 vs 5e-4), reporting BOTH observed-IR matched
       (-0.49359, -0.57468) and slab-self-consistent-IR QED (-0.52371, -0.57008).
    5. Factorized hybr-polished delamination MUST-FAIL wall at N=6 (exact
       sig_delam = 2.896645): verified coherent at 0.95x (u_t = 0.2628), 0.9999x
       (u_t = 0.011894, dF = -2.50e-8), and 0.999995x (u_t = 0.002660, dF =
       -6.24e-11), cleanly delaminated at 1.0001x and 1.05x (u_t = 0).
    6. Damour-Donoghue full Eq. 69 (F_A = 1, Ti-48/Pt-195 Delta Q_e = 0.00200263)
       and Coulomb-only (0.714/931.5, 0.00204116) nuclear EM contrasts & gradient-
       ratio ceilings |sigma'/Phi'|_max for benchmark eta = 1.5e-15.

  P30C — KT-2 Part 2: Probe 27 Bulk-Subtracted xi_H at N = 6..10 & Consistent Screening:
    1. Direct Probe 27 Geo-3 bulk-subtracted trace at N = Lam*H_0 in {6,7,9,10,32}:
       reproduces Probe 27 at N = 32 (-0.065964, sep -3.667e-5) and finds sign flip
       at N = 6..10 (+0.01606, +0.01679, +0.01884, +0.01805; joint conv <= 0.11%).
    2. Live 3D Yukawa uniform-sphere BVP calibration (grid-aligned R/h = 100:
       center 3.5e-9, surface 5.0e-5, ext3 1.2e-4, exterior surface radial
       gradient 3.7e-4; all < 5e-4) plus exact all-x f_surf(1.0) = 3 exp(-2) =
       0.40600585 unit verification.
    3. Consistent radial-gradient Eotvos & central dense-matter screening table:
       - Canonical K_H = M_Pl_red^2: BOTH Path A (N=6: eta_0gap = 4.89e-33,
         N=9: 1.19e-32, 0.1x soft: 4.89e-32; nuc/NS shifts 8.53e-78 / 3.71e-77)
         AND Path B 10 TeV (eta_0gap = 2.66e-18; nuc/NS shifts 1.45e-48 /
         6.30e-48) beat 1.5e-15 even at idealized zero-gap 38.6 um (and vanish
         at actual 52 um Eot-Wash separation & 710 km MICROSCOPE orbit), while
         Path A still improves on Path B by ~5.4e14x on surface acceleration
         and ~1.7e29x on interior nuclear/NS shifts.
       - Probe 27 thick-brane K_H = m_H^2 at 10 TeV (5.93e28x softer stiffness):
         crashes idealized zero-gap 38.6 um surface (|s'/P'| = 5.84e13, two-body
         eta_full = 1.73e-3 >> 1.5e-15; benchmark crossover ~2.08e-18 m),
         suppressed to 0 at actual 52 um separation (and >= 1 fm).
       - Unscreened massless radion MUST-FAIL (m_H = 0, K_H = M_Pl_red^2, Path A N=6):
         crashes MICROSCOPE orbit (eta_full = 6.56e-4, eta_metric = 1.96e-3 >>
         1.5e-15) and gives linear-response NS central shift ~0.464!
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import re
import time
import warnings
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.linalg as spl
import scipy.optimize as spo
import scipy.sparse as sps
import scipy.sparse.linalg as spsl
import scipy.special as spsp
import sympy as sp

PROBE_VERSION = "probe30_v3"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe30_3d_stage3_bimetallic_bending_and_charge_wep_results.json"
STDOUT_TXT = RESULTS_DIR / "probe30_3d_stage3_bimetallic_bending_and_charge_wep_stdout.txt"

# =============================================================================
# SHARED PHYSICAL CONSTANTS (PDG 2024 + PROBES 26–29)
# =============================================================================
P30_ALPHA_EM_INV_0 = 137.035999084
P30_MPL_RED_GEV = 2.435e18
P30_LAM_GRAIN_OVER_MPL = math.sqrt(6.0) * math.pi
P30_LAM_GRAIN_GEV = P30_LAM_GRAIN_OVER_MPL * P30_MPL_RED_GEV  # 1.8738053018664833e19 GeV
P30_HBARC_GEV_M = 1.973269804e-16
P30_KG_M3_TO_GEV4 = 5.609588603e26 * (P30_HBARC_GEV_M ** 3)  # 1 kg/m^3 in GeV^4
P30_RHO_NUC_KG_M3 = 2.3e17
P30_RHO_NS_KG_M3 = 1.0e18
P30_RHO_NUC_GEV4 = P30_RHO_NUC_KG_M3 * P30_KG_M3_TO_GEV4  # 9.9133e-4 GeV^4
P30_RHO_NS_GEV4 = P30_RHO_NS_KG_M3 * P30_KG_M3_TO_GEV4     # 4.3101e-3 GeV^4
P30_R_NUC_M = 7.0e-15   # Heavy nucleus radius (~1.2 * A^(1/3) fm for Pt-195 / Pb-208)
P30_R_NS_M = 1.0e4      # Canonical 10 km neutron star radius

P30_EOTWASH_RANGE_M = 38.6e-6  # Lee et al. PRL 124 (2020) 101101 95% CL Yukawa range bound
P30_EOTWASH_GAP_M = 52.0e-6    # Lee et al. PRL 124 (2020) 101101 closest plate separation
P30_EARTH_RADIUS_M = 6.371e6
P30_MICROSCOPE_ALT_M = 7.10e5
P30_ETA_TARGET_BENCHMARK = 1.5e-15  # Target scale motivated by MICROSCOPE PRL 129 (2022) 121102
P30_SUN_RS_M = 2953.25
P30_SUN_R_M = 6.957e8
P30_L_PL_M = P30_HBARC_GEV_M / P30_MPL_RED_GEV

# Damour-Donoghue (PRD 82 (2010) 084033) Coulomb-only benchmark a_C = 0.714 / 931.5
P30_DD_AC_COULOMB = 0.714 / 931.5

# SM charged Dirac fermions (matching Probe 29 v3 exact thresholds)
P30_SM_FERMIONS: Tuple[Tuple[str, float, int, float], ...] = (
    ("e", 0.00051099895, 1, 1.0),
    ("u", 0.300, 3, 2.0 / 3.0),
    ("d", 0.300, 3, 1.0 / 3.0),
    ("mu", 0.1056583755, 1, 1.0),
    ("s", 0.500, 3, 1.0 / 3.0),
    ("c", 1.27, 3, 2.0 / 3.0),
    ("tau", 1.77686, 1, 1.0),
    ("b", 4.18, 3, 1.0 / 3.0),
    ("t", 172.76, 3, 2.0 / 3.0),
)

# Probe 29 benchmarks (exact verified inputs)
P30_INV_A_QED_10TEV = 120.56805309396586
P30_INV_A_EW_10TEV = 125.05251109640854
P30_INV_A_QED_LAMG = 60.767341781606866
P30_INV_A_EW_LAMG = 103.98016949255847
P30_PATHB_INV_H0_GEV = 1.0e4
P30_PATHB_XIH_JOINT_10TEV = -4.94e-15  # Probe 27 10 TeV joint-dilation xi_H

# Probe 29 lattice MF slab parameters
P30_MF_L = 32
P30_MF_BETA_BULK = 0.40
P30_MF_BETA_QED = 1.02
P30_MF_BETA_EW = 1.10

# Probe 27 exact Geometry-3 bulk-subtracted induced-gravity constants
P30_C_GRAIN_1C = 16.0
P30_GEO3_H0 = 2.0
P30_GEO3_DW = 0.20
P30_GEO3_M_BULK = 2.6
P30_GEO3_HSLAB = 3.2
P30_GEO3_EDGEW = 0.12
P30_GEO3_ASYMW = 0.35
P30_GEO3_ZBULK = 1.0e-3
P30_LDOM_PH_BASE = 32.0
P30_LDOM_PH_WIDE = 48.0
P30_NSL_BASE = 3200
P30_NSL_FINE = 4800
P30_LDOM_F_BASE = 8.0
P30_LDOM_F_WIDE = 10.0
P30_NF_BASE = 441
P30_NF_FINE = 521
P30_DH_REL = 0.01
P30_NLAY_SCAN_P30C = (6, 7, 9, 10, 32)


# =============================================================================
# UTILITY HELPERS (ZERO WARNINGS, 10**400 SAFE, TIGHT NON-ERASABLE TOLERANCES)
# =============================================================================

def compute_script_sha256() -> str:
    return hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()


def _trapz_clean(y: np.ndarray, x: np.ndarray) -> float:
    return float(np.sum(0.5 * (y[:-1] + y[1:]) * np.diff(x)))


def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _is_bool(val: Any, expected: bool) -> bool:
    return isinstance(val, bool) and val is expected


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_rel(val: Any, ref: float, rtol: float = 1.0e-8) -> bool:
    """Strict pure-relative match for nonzero deterministic quantities (rejects loose atol slip)."""
    if not _is_finite_real(val):
        return False
    fv = float(val)
    if ref == 0.0:
        return fv == 0.0
    return abs(fv - ref) <= rtol * abs(ref)


def _match_diag_strict(val: Any, ref: float, upper: float, rtol: float = 1.0e-4) -> bool:
    """Strict pure-relative check for deterministic nonzero positive residuals/convergence diagnostics."""
    if not _in_range(val, 0.0, upper):
        return False
    fv = float(val)
    if ref == 0.0:
        return fv == 0.0
    return fv > 0.0 and abs(fv - ref) <= rtol * abs(ref)


# =============================================================================
# MODULE P30A: KT-1 (Q3) — BIMETALLIC-STRIP BENDING W(x) & VOLOVIK TENSION
# =============================================================================

def _solve_3c_wall_bvp(hs: float, v_minus: float, v_plus: float, l_dom: float = 24.0, n_pts: int = 801) -> Dict[str, Any]:
    """
    Live nonlinear 1D-w 3C monopole-condensate BVP with exact bulk pressure balance
    (lam(w) * v(w)^4 = 1 => U_bulk = -1/4 on both sides) AND a fitted uniform core
    Volovik counter-pressure so total integrated tangential tension vanishes identically.
    Note: v_minus sets condensate fluctuation mass ratio m_phi,L/m_phi,R = v_plus/v_minus
    (with m_phi,L = sqrt(2)/v_minus, m_phi,R = sqrt(2)/v_plus; Probe 28's dual-photon mass
    M_b = 2*phi scales inversely as v_minus/v_plus at fixed gauge coupling).
    """
    w = np.linspace(-l_dom, l_dom, n_pts, dtype=np.float64)

    def _profs(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        s_out = 0.5 * (1.0 + np.tanh(2.0 * (np.abs(x) - 0.5 * hs)))
        sr = 0.5 * (1.0 + np.tanh(2.0 * x))
        v_t = v_minus * (1.0 - sr) + v_plus * sr
        lam_t = 1.0 / (v_t ** 4)
        return s_out, v_t, lam_t

    def _ode(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        s_out, v_t, lam_t = _profs(x)
        phi, dphi = y[0], y[1]
        dU = (1.0 - s_out) * phi + s_out * lam_t * phi * (phi ** 2 - v_t ** 2)
        return np.vstack([dphi, dU])

    def _bc(ya: np.ndarray, yb: np.ndarray) -> np.ndarray:
        return np.array([ya[0] - v_minus, yb[0] - v_plus], dtype=np.float64)

    s_init, v_init, _ = _profs(w)
    sol = spi.solve_bvp(_ode, _bc, w, np.vstack([v_init * s_init, np.zeros_like(w)]), tol=1.0e-10, max_nodes=25000)
    if not sol.success:
        raise RuntimeError(f"3C wall BVP failed: {sol.message}")

    # True off-knot ODE defect at Lobatto-interval quarter-points (strictly avoiding knots AND midpoints!)
    xq1 = sol.x[:-1] + 0.25 * (sol.x[1:] - sol.x[:-1])
    xq3 = sol.x[:-1] + 0.75 * (sol.x[1:] - sol.x[:-1])
    xq = np.concatenate([xq1, xq3])
    bvp_defect_offknot = float(np.max(np.abs(sol.sol(xq, 1) - _ode(xq, sol.sol(xq)))))

    phi = sol.sol(w)[0]
    dphi = sol.sol(w)[1]
    s_out, v_t, lam_t = _profs(w)

    # Bulk-subtracted positive wall + melted-core energy density (both bulk sides sit at U_bulk = -0.25)
    eps_rel = 0.5 * (dphi ** 2) + 0.5 * (1.0 - s_out) * (phi ** 2) + 0.25 * s_out * lam_t * ((phi ** 2 - v_t ** 2) ** 2) + 0.25 * (1.0 - s_out)
    sigma_wall = _trapz_clean(eps_rel, w)
    core_mask = 1.0 - s_out
    h_core_eff = _trapz_clean(core_mask, w)

    # Impose zero net mechanical tension by subtracting fitted uniform core counter-pressure
    sigma_tot = eps_rel - (sigma_wall / h_core_eff) * core_mask
    net_tension = _trapz_clean(sigma_tot, w)

    # Shift-invariant first moment M_bimet = int (w - a) sigma_tot(w) dw
    m_bimet_0 = _trapz_clean(w * sigma_tot, w)
    m_bimet_shift5 = _trapz_clean((w - 5.0) * sigma_tot, w)
    shift_inv_err = abs(m_bimet_shift5 - m_bimet_0)

    # Coordinate-shift-dependent second moment I_2(a) = int (w - a)^2 sigma_tot(w) dw
    # Explicitly recorded at a = 0 and a = 5 to demonstrate non-invariance when M_bimet != 0!
    i2_w0 = _trapz_clean((w ** 2) * sigma_tot, w)
    i2_shift5 = _trapz_clean(((w - 5.0) ** 2) * sigma_tot, w)
    sig_left = _trapz_clean(eps_rel[w <= 0.0], w[w <= 0.0])
    sig_right = _trapz_clean(eps_rel[w >= 0.0], w[w >= 0.0])

    # Parametric fixed-area Helfrich/Stoney scaling at stipulated D_eff = c_D * sigma_wall * H_s^2 (c_D = 1):
    # R_curl / H_s = 3 * (c_D * sigma_wall * H_s^2) / (|M_bimet| * H_s) = 3 * sigma_wall * H_s / |M_bimet|
    r_curl_hs_param_cd1 = (3.0 * sigma_wall * hs / abs(m_bimet_0)) if abs(m_bimet_0) > 1.0e-10 else -1.0

    return {
        "m_phi_ratio_left_over_right": float(v_plus / v_minus),
        "dual_photon_mass_ratio_left_over_right": float(v_minus / v_plus),
        "sigma_wall_unbalanced": float(sigma_wall),
        "sigma_left": float(sig_left),
        "sigma_right": float(sig_right),
        "net_tension_volovik": float(net_tension),
        "m_bimet": float(m_bimet_0),
        "m_bimet_shift5_err": float(shift_inv_err),
        "i2_w0": float(i2_w0),
        "i2_shift5": float(i2_shift5),
        "r_curl_over_hs_param_cd1": float(r_curl_hs_param_cd1),
        "phi_center": float(phi[n_pts // 2]),
        "bvp_max_resid_offknot": float(bvp_defect_offknot),
    }


def _solve_3d_radial_bending(
    d_bend: float, sigma_mech: float, m0: float, f0: float, r0: float = 1.0, r_max: float = 30.0, n_grid: int = 1200,
) -> Dict[str, Any]:
    """
    Exact second-order coupled radial solver for the 3D static thin-plate equation:
        D * nabla^4 W - Sigma_mech * nabla^2 W = F_w(r) - nabla^2 M_bimet(r)
    using exact auxiliary variable Y = D * nabla^2 W + M_bimet:
        (1) (nabla^2 - kappa^2) Y = F_w - kappa^2 * M_bimet,   kappa^2 = Sigma_mech / D
        (2) nabla^2 W = (Y - M_bimet) / D
    """
    r = np.linspace(0.0, r_max, n_grid + 1, dtype=np.float64)
    h = float(r[1] - r[0])
    ri = r[1:-1]
    m_arr = m0 * np.exp(-0.5 * ((ri / r0) ** 2))
    f_arr = f0 * np.exp(-0.5 * ((ri / r0) ** 2))
    kap2 = sigma_mech / d_bend
    kap = math.sqrt(kap2)
    n_in = len(ri)

    off = np.full(n_in - 1, 1.0 / (h * h), dtype=np.float64)
    main_y = np.full(n_in, -2.0 / (h * h) - kap2, dtype=np.float64)
    main_y[-1] += math.exp(-kap * h) / (h * h)
    a_y = sps.diags([off, main_y, off], [-1, 0, 1], format="csc")
    rhs_y = ri * (f_arr - kap2 * m_arr)
    g_y = spsl.spsolve(a_y, rhs_y)
    y_arr = g_y / ri

    main_w = np.full(n_in, -2.0 / (h * h), dtype=np.float64)
    main_w[-1] += 1.0 / (h * h)
    a_w = sps.diags([off, main_w, off], [-1, 0, 1], format="csc")
    lap_w = (y_arr - m_arr) / d_bend
    g_w = spsl.spsolve(a_w, ri * lap_w)
    w_arr = g_w / ri

    idx10 = int(round(10.0 / h)) - 1
    idx20 = int(round(20.0 / h)) - 1
    q_m = m0 * ((2.0 * math.pi) ** 1.5) * (r0 ** 3)
    q_f = f0 * ((2.0 * math.pi) ** 1.5) * (r0 ** 3)
    p_slope = float(math.log(abs(w_arr[idx20] / w_arr[idx10])) / math.log(ri[idx20] / ri[idx10]))

    def _yukawa_gauss(rv: float, kv: float) -> float:
        a_arg = (kv * r0 - rv / r0) / math.sqrt(2.0)
        b_arg = (kv * r0 + rv / r0) / math.sqrt(2.0)
        g_gauss = math.exp(-0.5 * ((rv / r0) ** 2))
        term1 = g_gauss * float(spsp.erfcx(a_arg))
        term2 = g_gauss * float(spsp.erfcx(b_arg))
        return float(math.sqrt(math.pi / 2.0) * (r0 ** 3) / (2.0 * rv) * (term1 - term2))

    if sigma_mech > 0.0 and f0 == 0.0 and m0 != 0.0:
        w10_an = (m0 / d_bend) * _yukawa_gauss(float(ri[idx10]), kap)
        w10_err = abs(float(w_arr[idx10]) - w10_an) / abs(w10_an)
    elif sigma_mech == 0.0 and f0 == 0.0 and m0 != 0.0:
        w10_an = (q_m / (4.0 * math.pi * d_bend * float(ri[idx10]))) * math.erf(float(ri[idx10]) / (math.sqrt(2.0) * r0))
        w10_err = abs(float(w_arr[idx10]) - w10_an) / abs(w10_an)
    elif sigma_mech > 0.0 and m0 == 0.0 and f0 != 0.0:
        w_pois = (q_f / (4.0 * math.pi * sigma_mech * float(ri[idx10]))) * math.erf(float(ri[idx10]) / (math.sqrt(2.0) * r0))
        w_yuk = (f0 / sigma_mech) * _yukawa_gauss(float(ri[idx10]), kap)
        w10_an = w_pois - w_yuk
        w10_err = abs(float(w_arr[idx10]) - w10_an) / abs(w10_an)
    else:
        w10_an = 0.0
        w10_err = 0.0

    disjoint_lap_w_10 = float(abs(lap_w[idx10]))
    # O(h^2) extrapolation to r = 0 for even radial solution W(r) = W(0) + c2 r^2
    w_origin_extrap = float((4.0 * w_arr[0] - w_arr[1]) / 3.0)

    return {
        "w_origin": w_origin_extrap,
        "w_r10": float(w_arr[idx10]),
        "w_r20": float(w_arr[idx20]),
        "w_r10_analytic": float(w10_an),
        "w_r10_rel_err": float(w10_err),
        "tail_slope_10_20": float(p_slope),
        "disjoint_abs_lap_w_r10": float(disjoint_lap_w_10),
    }


def _compute_p30a_bimetallic_bending() -> Dict[str, Any]:
    # --- 1. Raw SymPy Derivations (5 Exact Identities) ---
    Wx, Wy, Wz, F_flux = sp.symbols("Wx Wy Wz F_flux", real=True)
    eps_fn = sp.Function("eps")
    h_mat = sp.Matrix([
        [1 + Wx ** 2, Wx * Wy, Wx * Wz],
        [Wx * Wy, 1 + Wy ** 2, Wy * Wz],
        [Wx * Wz, Wy * Wz, 1 + Wz ** 2],
    ])
    g_det = sp.simplify(h_mat.det())
    q_expr = F_flux / sp.sqrt(g_det)
    l_vol = -sp.sqrt(g_det) * eps_fn(q_expr)
    sigma_mech_sym = sp.simplify((-sp.diff(l_vol, Wx, 2)).subs({Wx: 0, Wy: 0, Wz: 0}))
    lam_eff_sym = eps_fn(F_flux) - F_flux * sp.diff(eps_fn(F_flux), F_flux)
    sympy_volovik_tension_collapse = bool(
        sp.simplify(g_det - (1 + Wx ** 2 + Wy ** 2 + Wz ** 2)) == 0
        and sp.simplify(sigma_mech_sym - lam_eff_sym) == 0
    )

    # Shift invariance of M_bimet, shift dependence of I_2(a) = I_2(0) - 2 a M_0 at T = 0,
    # AND Carter-Gregory parallel-surface Jacobian det(I - w K) = 1 - w K + (w^2/2)(K^2 - K_ij K^ij) + O(w^3)
    H_s, sp_s, sm_s, w_s, a_s, k1, k2, k3 = sp.symbols("H_s sp_s sm_s w_s a_s k1 k2 k3", real=True)
    m_b_expr = sp.simplify((H_s / 2 - a_s) * sp_s + (-H_s / 2 - a_s) * sm_s - sp.integrate((w_s - a_s) * (sp_s + sm_s) / H_s, (w_s, -H_s / 2, H_s / 2)))
    i2_expr = sp.simplify((H_s / 2 - a_s) ** 2 * sp_s + (-H_s / 2 - a_s) ** 2 * sm_s - sp.integrate(((w_s - a_s) ** 2) * (sp_s + sm_s) / H_s, (w_s, -H_s / 2, H_s / 2)))
    i2_at_0 = sp.simplify(i2_expr.subs(a_s, 0))
    j_par = sp.expand((1 - w_s * k1) * (1 - w_s * k2) * (1 - w_s * k3))
    k_tr = k1 + k2 + k3
    k2_sq = k1 ** 2 + k2 ** 2 + k3 ** 2
    sympy_moment_shift_and_carter_gregory = bool(
        sp.simplify(sp.diff(m_b_expr, a_s)) == 0
        and sp.simplify(m_b_expr - (H_s / 2) * (sp_s - sm_s)) == 0
        and sp.simplify(i2_expr - (i2_at_0 - 2 * a_s * m_b_expr)) == 0
        and sp.simplify(j_par.coeff(w_s, 1) + k_tr) == 0
        and sp.simplify(j_par.coeff(w_s, 2) - sp.Rational(1, 2) * (k_tr ** 2 - k2_sq)) == 0
        and sp.simplify(j_par.coeff(w_s, 2).subs({k2: 0, k3: 0})) == 0
        and sp.simplify((k_tr ** 2).subs({k2: 0, k3: 0}) - k1 ** 2) == 0
    )

    # Local Helfrich energy density f(K) = Sigma - M_b K + (1/2) D_eff K^2 minimized over local mean curvature K:
    # K_* = M_b / D_eff (locally spherical radius R_* = 3/K_* = 3 D_eff / M_b, df = -M_b^2/(2 D_eff) < 0).
    # By contrast, a closed round S^3 of fixed area A = 2 pi^2 R^3 has no independent radius variation, and a
    # free variable-area S^3 at Sigma = 0 has E_tot(R) = 2 pi^2 R^3 f(3/R) with a sole positive stationary point
    # (local MAXIMUM, E'' = -12 pi^2 M_b < 0) at R = 3 D_eff / (4 M_b), hence no finite minimum!
    Sig_s, Mb_s, De_s, K_s, R_s = sp.symbols("Sig_s Mb_s De_s K_s R_s", positive=True)
    f_loc_K = Sig_s - Mb_s * K_s + sp.Rational(1, 2) * De_s * (K_s ** 2)
    k_star = sp.solve(sp.diff(f_loc_K, K_s), K_s)[0]
    df_loc_min = sp.simplify(f_loc_K.subs(K_s, k_star) - Sig_s)
    d2f_loc_min = sp.simplify(sp.diff(f_loc_K, K_s, 2))
    r_star_patch = sp.simplify(3 / k_star)
    e_free_s3 = sp.expand(2 * (sp.pi ** 2) * (R_s ** 3) * f_loc_K.subs({Sig_s: 0, K_s: 3 / R_s}))
    r_free_crit = sp.solve(sp.diff(e_free_s3, R_s), R_s)[0]
    d2e_free_crit = sp.simplify(sp.diff(e_free_s3, R_s, 2).subs(R_s, r_free_crit))
    sympy_local_curv_vs_free_s3 = bool(
        sp.simplify(k_star - Mb_s / De_s) == 0
        and sp.simplify(r_star_patch - 3 * De_s / Mb_s) == 0
        and sp.simplify(df_loc_min + (Mb_s ** 2) / (2 * De_s)) == 0
        and sp.simplify(d2f_loc_min - De_s) == 0
        and sp.simplify(r_free_crit - 3 * De_s / (4 * Mb_s)) == 0
        and sp.simplify(d2e_free_crit + 12 * (sp.pi ** 2) * Mb_s) == 0
    )

    # Exact k^4 / k^4 = 1 disjoint-lump contact cancellation (Sigma = 0) & tensioned Yukawa screening (Sigma > 0)
    k_s, D_s, M1_s, M2_s, F1_s = sp.symbols("k_s D_s M1_s M2_s F1_s", positive=True)
    e_int_tensionless = sp.simplify(-((-k_s ** 2) * M1_s) * ((-k_s ** 2) * M2_s) / (D_s * k_s ** 4))
    e_int_tensioned = sp.simplify(-((-k_s ** 2) * M1_s) * ((-k_s ** 2) * M2_s) / (D_s * k_s ** 4 + Sig_s * k_s ** 2))
    e_int_tensioned_decomp = sp.simplify(-M1_s * M2_s / D_s + (Sig_s / D_s) * M1_s * M2_s / (D_s * k_s ** 2 + Sig_s))
    sympy_contact_cancellation = bool(
        sp.simplify(e_int_tensionless + M1_s * M2_s / D_s) == 0
        and sp.simplify(e_int_tensioned - e_int_tensioned_decomp) == 0
    )

    # Exact operator factorization: (nabla^2 - kap^2)(D nabla^2 W + M) = D nabla^4 W - Sigma nabla^2 W + nabla^2 M - kap^2 M
    W4, W2, M2, M0_s = sp.symbols("W4 W2 M2 M0_s", real=True)
    kap2_s = Sig_s / D_s
    lhs_fact = sp.expand((D_s * W4 + M2) - kap2_s * (D_s * W2 + M0_s) - (F1_s - kap2_s * M0_s))
    lhs_orig = sp.expand(D_s * W4 - Sig_s * W2 - (F1_s - M2))
    sympy_operator_factorization = bool(sp.simplify(lhs_fact - lhs_orig) == 0)

    # --- 2. Live Nonlinear 1D-w 3C Monopole-Condensate Walls (Symmetric vs Asymmetric) ---
    hs_ref = 8.0
    wall_sym = _solve_3c_wall_bvp(hs_ref, 1.0, 1.0, l_dom=24.0, n_pts=801)
    wall_asym25_b = _solve_3c_wall_bvp(hs_ref, 0.8, 1.0, l_dom=24.0, n_pts=801)
    wall_asym25_f = _solve_3c_wall_bvp(hs_ref, 0.8, 1.0, l_dom=24.0, n_pts=1201)
    wall_asym25_w = _solve_3c_wall_bvp(hs_ref, 0.8, 1.0, l_dom=36.0, n_pts=1201)
    wall_asym2x = _solve_3c_wall_bvp(hs_ref, 0.5, 1.0, l_dom=24.0, n_pts=801)

    asym25_grid_conv = abs(wall_asym25_b["m_bimet"] - wall_asym25_f["m_bimet"]) / abs(wall_asym25_b["m_bimet"])
    asym25_box_conv = abs(wall_asym25_b["m_bimet"] - wall_asym25_w["m_bimet"]) / abs(wall_asym25_b["m_bimet"])

    # Algebraic unbalanced bulk pressure control (fixed lam = 1, v_- = 1.25 vs v_+ = 1.0 -> Delta_P = (v_-^4 - v_+^4)/4)
    delta_p_unbalanced_algebraic = 0.25 * ((1.25 ** 4) - (1.0 ** 4))

    # Parametric Path A (N_lay = 6) fixed-area Stoney scaling at stipulated D_eff = c_D * sigma_wall * H_s^2 (c_D = 1)
    h0_patha_n6_m = 6.0 * P30_HBARC_GEV_M / P30_LAM_GRAIN_GEV
    r_curl_param_cd1_patha_m = wall_asym25_b["r_curl_over_hs_param_cd1"] * h0_patha_n6_m

    # --- 3. Live 3D-r Static Plate-Bending BVPs ---
    bvp_tens_bimet_b = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=30.0, n_grid=1200)
    bvp_tens_bimet_f = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=30.0, n_grid=2400)
    bvp_tens_bimet_w = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=45.0, n_grid=1800)
    bvp_tless_bimet_b = _solve_3d_radial_bending(1.0, 0.0, 1.0, 0.0, r_max=30.0, n_grid=1200)
    bvp_tless_bimet_f = _solve_3d_radial_bending(1.0, 0.0, 1.0, 0.0, r_max=30.0, n_grid=2400)
    bvp_push_mustfail_b = _solve_3d_radial_bending(1.0, 1.0, 0.0, 1.0, r_max=30.0, n_grid=1200)
    bvp_push_mustfail_f = _solve_3d_radial_bending(1.0, 1.0, 0.0, 1.0, r_max=30.0, n_grid=2400)

    tens_grid_conv = abs(bvp_tens_bimet_b["w_r10"] - bvp_tens_bimet_f["w_r10"]) / abs(bvp_tens_bimet_b["w_r10"])
    tens_box_conv = abs(bvp_tens_bimet_b["w_r10"] - bvp_tens_bimet_w["w_r10"]) / abs(bvp_tens_bimet_b["w_r10"])
    tless_origin_grid_conv = abs(bvp_tless_bimet_b["w_origin"] - bvp_tless_bimet_f["w_origin"]) / abs(bvp_tless_bimet_b["w_origin"])
    push_grid_conv = abs(bvp_push_mustfail_b["w_r10"] - bvp_push_mustfail_f["w_r10"]) / abs(bvp_push_mustfail_b["w_r10"])

    # Physical nonlinear metric distortion magnitude |W'(R_sun)| and (W'(R_sun))^2 for imposed Q_M = H_0 M_sun,
    # D_plate = (N^3 / 12) Lam_grain^2 (signed derivative for positive Q_M is -|W'|)
    abs_wprime_sun_tensionless = (12.0 / (6.0 ** 2)) * ((1.0 / P30_LAM_GRAIN_OVER_MPL) ** 3) * (P30_SUN_RS_M * P30_L_PL_M / (P30_SUN_R_M ** 2))
    hrr_shift_sun_tensionless = abs_wprime_sun_tensionless ** 2

    return {
        "sympy_bimetallic_identities": {
            "volovik_tension_collapse_exact": sympy_volovik_tension_collapse,
            "moment_shift_and_carter_gregory_exact": sympy_moment_shift_and_carter_gregory,
            "local_spontaneous_curvature_vs_free_s3_exact": sympy_local_curv_vs_free_s3,
            "contact_cancellation_exact": sympy_contact_cancellation,
            "operator_factorization_exact": sympy_operator_factorization,
        },
        "wall_1d_3c_bvp": {
            "symmetric_pass": wall_sym,
            "asym_mphi1p25_pressure_balanced_base": wall_asym25_b,
            "asym_mphi1p25_grid_conv_rel": float(asym25_grid_conv),
            "asym_mphi1p25_box_conv_rel": float(asym25_box_conv),
            "asym_mphi2p0_pressure_balanced": wall_asym2x,
            "unbalanced_pressure_delta_p_algebraic_mustfail": float(delta_p_unbalanced_algebraic),
            "r_curl_param_cd1_asym1p25_patha_n6_m": float(r_curl_param_cd1_patha_m),
        },
        "radial_3d_bending_bvp": {
            "tensioned_bimetallic_pass": bvp_tens_bimet_b,
            "tensioned_grid_conv_rel": float(tens_grid_conv),
            "tensioned_box_conv_rel": float(tens_box_conv),
            "tensionless_bimetallic_contact": bvp_tless_bimet_b,
            "tensionless_origin_grid_conv_rel": float(tless_origin_grid_conv),
            "tensioned_normal_push_mustfail": bvp_push_mustfail_b,
            "push_grid_conv_rel": float(push_grid_conv),
            "sun_abs_wprime_tensionless_patha": float(abs_wprime_sun_tensionless),
            "sun_hrr_distortion_tensionless_patha": float(hrr_shift_sun_tensionless),
        },
    }


def _check_p30a(a: Dict[str, Any]) -> bool:
    exp_top = {"sympy_bimetallic_identities", "wall_1d_3c_bvp", "radial_3d_bending_bvp", "passed"}
    if not isinstance(a, dict) or set(a.keys()) != exp_top:
        return False
    sy, wl, rd = a["sympy_bimetallic_identities"], a["wall_1d_3c_bvp"], a["radial_3d_bending_bvp"]
    if not all(isinstance(x, dict) for x in (sy, wl, rd)):
        return False

    exp_sy = {
        "volovik_tension_collapse_exact", "moment_shift_and_carter_gregory_exact",
        "local_spontaneous_curvature_vs_free_s3_exact", "contact_cancellation_exact", "operator_factorization_exact",
    }
    if set(sy.keys()) != exp_sy or not all(_is_bool(sy[k], True) for k in exp_sy):
        return False

    exp_wl = {
        "symmetric_pass", "asym_mphi1p25_pressure_balanced_base", "asym_mphi1p25_grid_conv_rel",
        "asym_mphi1p25_box_conv_rel", "asym_mphi2p0_pressure_balanced",
        "unbalanced_pressure_delta_p_algebraic_mustfail", "r_curl_param_cd1_asym1p25_patha_n6_m",
    }
    if set(wl.keys()) != exp_wl:
        return False
    exp_wrow = {
        "m_phi_ratio_left_over_right", "dual_photon_mass_ratio_left_over_right",
        "sigma_wall_unbalanced", "sigma_left", "sigma_right", "net_tension_volovik",
        "m_bimet", "m_bimet_shift5_err", "i2_w0", "i2_shift5", "r_curl_over_hs_param_cd1",
        "phi_center", "bvp_max_resid_offknot",
    }

    def _chk_wrow(row: Any, ref: Dict[str, Any], expect_sym: bool) -> bool:
        if not isinstance(row, dict) or set(row.keys()) != exp_wrow:
            return False
        if not all(_is_finite_real(row[k]) for k in exp_wrow):
            return False
        for fk in (
            "m_phi_ratio_left_over_right", "dual_photon_mass_ratio_left_over_right",
            "sigma_wall_unbalanced", "sigma_left", "sigma_right", "i2_w0", "i2_shift5", "phi_center",
        ):
            if not _close_rel(row[fk], ref[fk], 1.0e-8):
                return False
        # Direct internal consistency check of I_2(5) == I_2(0) - 10 * M_bimet (for T == 0)
        if abs(float(row["i2_shift5"]) - (float(row["i2_w0"]) - 10.0 * float(row["m_bimet"]))) > 1.0e-11:
            return False
        # Strict off-knot defect match (deterministic ~1.61e-10, pure relative!)
        if not _match_diag_strict(row["bvp_max_resid_offknot"], ref["bvp_max_resid_offknot"], 1.0e-7, 1.0e-4):
            return False
        if not (_in_range(abs(float(row["net_tension_volovik"])), 0.0, 1.0e-12) and _close_rel(row["net_tension_volovik"], ref["net_tension_volovik"], 1.0e-4)):
            return False
        if not _match_diag_strict(row["m_bimet_shift5_err"], ref["m_bimet_shift5_err"], 1.0e-12, 1.0e-4):
            return False
        if expect_sym:
            return (
                _close_rel(row["m_bimet"], ref["m_bimet"], 1.0e-4)
                and abs(float(row["m_bimet"])) < 1.0e-12
                and float(row["r_curl_over_hs_param_cd1"]) == -1.0
                and abs(float(row["sigma_left"]) - float(row["sigma_right"])) < 1.0e-10
            )
        return (
            _close_rel(row["m_bimet"], ref["m_bimet"], 1.0e-8)
            and abs(float(row["m_bimet"])) > 0.1
            and _close_rel(row["r_curl_over_hs_param_cd1"], ref["r_curl_over_hs_param_cd1"], 1.0e-8)
            and _in_range(row["r_curl_over_hs_param_cd1"], 10.0, 500.0)
        )

    ws_ref = _solve_3c_wall_bvp(8.0, 1.0, 1.0, 24.0, 801)
    wa25_b = _solve_3c_wall_bvp(8.0, 0.8, 1.0, 24.0, 801)
    wa25_f = _solve_3c_wall_bvp(8.0, 0.8, 1.0, 24.0, 1201)
    wa25_w = _solve_3c_wall_bvp(8.0, 0.8, 1.0, 36.0, 1201)
    wa2x_ref = _solve_3c_wall_bvp(8.0, 0.5, 1.0, 24.0, 801)
    ag_e = abs(wa25_b["m_bimet"] - wa25_f["m_bimet"]) / abs(wa25_b["m_bimet"])
    ab_e = abs(wa25_b["m_bimet"] - wa25_w["m_bimet"]) / abs(wa25_b["m_bimet"])
    dp_e = 0.25 * ((1.25 ** 4) - 1.0)
    rc_m_e = wa25_b["r_curl_over_hs_param_cd1"] * (6.0 * P30_HBARC_GEV_M / P30_LAM_GRAIN_GEV)
    if not (_chk_wrow(wl["symmetric_pass"], ws_ref, True)
            and _chk_wrow(wl["asym_mphi1p25_pressure_balanced_base"], wa25_b, False)
            and _chk_wrow(wl["asym_mphi2p0_pressure_balanced"], wa2x_ref, False)
            and float(wl["asym_mphi2p0_pressure_balanced"]["i2_w0"]) > 0.0
            and float(wl["asym_mphi2p0_pressure_balanced"]["i2_shift5"]) < 0.0
            and _match_diag_strict(wl["asym_mphi1p25_grid_conv_rel"], ag_e, 1.0e-4, 1.0e-3)
            and _match_diag_strict(wl["asym_mphi1p25_box_conv_rel"], ab_e, 1.0e-4, 1.0e-3)
            and _close_rel(wl["unbalanced_pressure_delta_p_algebraic_mustfail"], dp_e, 1.0e-12)
            and float(wl["unbalanced_pressure_delta_p_algebraic_mustfail"]) > 0.2
            and _close_rel(wl["r_curl_param_cd1_asym1p25_patha_n6_m"], rc_m_e, 1.0e-8)):
        return False

    exp_rd = {
        "tensioned_bimetallic_pass", "tensioned_grid_conv_rel", "tensioned_box_conv_rel",
        "tensionless_bimetallic_contact", "tensionless_origin_grid_conv_rel",
        "tensioned_normal_push_mustfail", "push_grid_conv_rel",
        "sun_abs_wprime_tensionless_patha", "sun_hrr_distortion_tensionless_patha",
    }
    if set(rd.keys()) != exp_rd:
        return False
    exp_rrow = {"w_origin", "w_r10", "w_r20", "w_r10_analytic", "w_r10_rel_err", "tail_slope_10_20", "disjoint_abs_lap_w_r10"}

    def _chk_rrow(row: Any, ref: Dict[str, Any], exact_lap_r10: float | None = None) -> bool:
        if not isinstance(row, dict) or set(row.keys()) != exp_rrow:
            return False
        if not all(_is_finite_real(row[k]) for k in exp_rrow):
            return False
        # Pure relative tolerance on every nonzero solution field (closes the 1.004x w_r20 gap!)
        for fk in ("w_origin", "w_r10", "w_r20", "w_r10_analytic", "tail_slope_10_20"):
            if not _close_rel(row[fk], ref[fk], 1.0e-8):
                return False
        # Direct cross-check of tail_slope_10_20 against recorded w_r10 and w_r20!
        slope_self = math.log(abs(float(row["w_r20"]) / float(row["w_r10"]))) / math.log(2.0)
        if abs(float(row["tail_slope_10_20"]) - slope_self) > 1.0e-12:
            return False
        # Direct cross-check of w_r10_rel_err against recorded w_r10 and w_r10_analytic!
        rel_self = abs(float(row["w_r10"]) - float(row["w_r10_analytic"])) / abs(float(row["w_r10_analytic"]))
        if abs(float(row["w_r10_rel_err"]) - rel_self) > 1.0e-12 * max(1.0, rel_self):
            return False
        if not _match_diag_strict(row["w_r10_rel_err"], ref["w_r10_rel_err"], 1.0e-2, 1.0e-4):
            return False
        if exact_lap_r10 is not None:
            if not _match_diag_strict(row["disjoint_abs_lap_w_r10"], exact_lap_r10, 1.0, 1.0e-6):
                return False
        else:
            if not _match_diag_strict(row["disjoint_abs_lap_w_r10"], ref["disjoint_abs_lap_w_r10"], 1.0, 1.0e-5):
                return False
        return True

    rt_b = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=30.0, n_grid=1200)
    rt_f = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=30.0, n_grid=2400)
    rt_w = _solve_3d_radial_bending(1.0, 1.0, 1.0, 0.0, r_max=45.0, n_grid=1800)
    rl_b = _solve_3d_radial_bending(1.0, 0.0, 1.0, 0.0, r_max=30.0, n_grid=1200)
    rl_f = _solve_3d_radial_bending(1.0, 0.0, 1.0, 0.0, r_max=30.0, n_grid=2400)
    rp_b = _solve_3d_radial_bending(1.0, 1.0, 0.0, 1.0, r_max=30.0, n_grid=1200)
    rp_f = _solve_3d_radial_bending(1.0, 1.0, 0.0, 1.0, r_max=30.0, n_grid=2400)
    tg_e = abs(rt_b["w_r10"] - rt_f["w_r10"]) / abs(rt_b["w_r10"])
    tb_e = abs(rt_b["w_r10"] - rt_w["w_r10"]) / abs(rt_b["w_r10"])
    lg_e = abs(rl_b["w_origin"] - rl_f["w_origin"]) / abs(rl_b["w_origin"])
    pg_e = abs(rp_b["w_r10"] - rp_f["w_r10"]) / abs(rp_b["w_r10"])
    wp_e = (12.0 / 36.0) * ((1.0 / P30_LAM_GRAIN_OVER_MPL) ** 3) * (P30_SUN_RS_M * P30_L_PL_M / (P30_SUN_R_M ** 2))
    hrr_e = wp_e ** 2

    if not (_chk_rrow(rd["tensioned_bimetallic_pass"], rt_b)
            and float(rd["tensioned_bimetallic_pass"]["tail_slope_10_20"]) < -10.0
            and _chk_rrow(rd["tensionless_bimetallic_contact"], rl_b, exact_lap_r10=math.exp(-50.0))
            and abs(float(rd["tensionless_bimetallic_contact"]["tail_slope_10_20"]) + 1.0) < 1.0e-4
            and float(rd["tensionless_bimetallic_contact"]["disjoint_abs_lap_w_r10"]) < 1.0e-18
            and _chk_rrow(rd["tensioned_normal_push_mustfail"], rp_b)
            and abs(float(rd["tensioned_normal_push_mustfail"]["tail_slope_10_20"]) + 1.0) < 1.0e-3
            and _match_diag_strict(rd["tensioned_grid_conv_rel"], tg_e, 1.0e-2, 1.0e-4)
            and _match_diag_strict(rd["tensioned_box_conv_rel"], tb_e, 1.0e-5, 1.0e-3)
            and _match_diag_strict(rd["tensionless_origin_grid_conv_rel"], lg_e, 1.0e-3, 1.0e-4)
            and _match_diag_strict(rd["push_grid_conv_rel"], pg_e, 1.0e-4, 1.0e-3)
            and _close_rel(rd["sun_abs_wprime_tensionless_patha"], wp_e, 1.0e-10)
            and _close_rel(rd["sun_hrr_distortion_tensionless_patha"], hrr_e, 1.0e-10)
            and float(rd["sun_hrr_distortion_tensionless_patha"]) < 1.0e-90):
        return False
    return True


def run_p30a() -> Dict[str, Any]:
    res = _compute_p30a_bimetallic_bending()
    res["passed"] = False
    res["passed"] = _check_p30a(res)
    return res


# =============================================================================
# MODULE P30B: KT-2 PART 1 (Q4) — ELECTRIC-CHARGE WEP beta_alpha (PATH A vs B)
# =============================================================================

def _run_qed_rg_downward(inv_a_uv: float, mu_start: float, rtol: float = 1.0e-13) -> float:
    """Exact downward 2-loop QED RG integration from mu_start to m_e across all 9 SM fermion thresholds."""
    thresholds = sorted(set([m for _, m, _, _ in P30_SM_FERMIONS if m < mu_start] + [mu_start]), reverse=True)
    inv_a = float(inv_a_uv)
    for i in range(len(thresholds) - 1):
        m_hi, m_lo = thresholds[i], thresholds[i + 1]
        if m_hi <= m_lo:
            continue
        s2 = sum(nc * (q ** 2) for _, m, nc, q in P30_SM_FERMIONS if m <= m_lo + 1.0e-12)
        s4 = sum(nc * (q ** 4) for _, m, nc, q in P30_SM_FERMIONS if m <= m_lo + 1.0e-12)
        c1 = 2.0 * s2 / (3.0 * math.pi)
        c2 = s4 / (2.0 * (math.pi ** 2))

        def rhs(_t: float, y: np.ndarray) -> List[float]:
            return [-c1 - c2 / y[0]]

        sol = spi.solve_ivp(
            rhs, [math.log(m_hi), math.log(m_lo)], [inv_a],
            method="DOP853", rtol=rtol, atol=1.0e-15,
        )
        if not sol.success:
            raise RuntimeError(f"Downward QED RG failed on [{m_hi}, {m_lo}]")
        inv_a = float(sol.y[0, -1])
    return float(inv_a)


def _solve_aniso_slab_mf(l_sites: int, n_lay: int, beta_in: float, beta_bulk: float, stretch_sig: float) -> Dict[str, Any]:
    """
    Inhomogeneous 1D-w 5D compact U(1) MF solver under transverse lattice stretch a_w -> a_w*(1 + sig):
      beta_par_slab = beta_in * (1 + sig),   beta_perp_slab = beta_in / (1 + sig).
    Uses Picard iteration plus factorized hybr root polishing and exact decoupled-branch linear
    stability (max_lin_gain = max(4 * bt * u_par_i * u_par_{i+1})) so slow near-pitchfork coherent
    branches (even at 0.999995x..0.999999x sig_delam) converge cleanly to residual < 1e-14 without
    ever mis-selecting the linearly unstable decoupled saddle.
    """
    i0 = (l_sites - n_lay) // 2
    i1 = i0 + n_lay
    bp = np.full(l_sites, beta_bulk, dtype=np.float64)
    bp[i0:i1] = beta_in * (1.0 + stretch_sig)
    bt = np.full(l_sites - 1, beta_bulk, dtype=np.float64)
    if n_lay > 1:
        bt[i0:i1 - 1] = beta_in / (1.0 + stretch_sig)

    def _mf_map(up: np.ndarray, ut: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        hp = 6.0 * bp * (up ** 3)
        hp[:-1] += bt * up[1:] * (ut ** 2)
        hp[1:] += bt * up[:-1] * (ut ** 2)
        ht = 8.0 * bt * up[:-1] * up[1:] * ut
        return spsp.i1e(hp) / spsp.i0e(hp), spsp.i1e(ht) / spsp.i0e(ht), hp, ht

    def _free_energy_and_resid(up: np.ndarray, ut: np.ndarray) -> Tuple[float, float]:
        up_n, ut_n, hp, ht = _mf_map(up, ut)
        resid = max(float(np.max(np.abs(up_n - up))), float(np.max(np.abs(ut_n - ut))))
        f_tot = float(
            -np.sum(6.0 * bp * (up ** 4))
            - np.sum(4.0 * bt * up[:-1] * up[1:] * (ut ** 2))
            + np.sum(4.0 * (hp * up - (np.log(spsp.i0e(hp)) + np.abs(hp))))
            + np.sum(ht * ut - (np.log(spsp.i0e(ht)) + np.abs(ht)))
        )
        return f_tot, resid

    def _polish_hybr(
        up: np.ndarray, ut: np.ndarray, coherent: bool, factorize_internal: bool = False,
    ) -> Tuple[np.ndarray, np.ndarray, float, float]:
        def _res_vec(x: np.ndarray) -> np.ndarray:
            u_p = np.abs(x[:l_sites])
            u_t = np.abs(x[l_sites:]) if coherent else np.zeros(l_sites - 1, dtype=np.float64)
            up_n, ut_n, _, ht = _mf_map(u_p, u_t)
            if not coherent:
                return u_p - up_n
            r_t = u_t - ut_n
            if factorize_internal and n_lay > 1:
                # Factor out the trivial u_t = 0 root on internal slab links:
                #   1 - I1(ht)/(I0(ht)*u_t) -> 1 - 4*bt*u_par_i*u_par_{i+1} as u_t -> 0
                sl = slice(i0, i1 - 1)
                ht_s = ht[sl]
                ut_s = u_t[sl]
                gain = 4.0 * bt[sl] * u_p[i0:i1 - 1] * u_p[i0 + 1:i1]
                ratio = np.where(
                    ut_s > 1.0e-12,
                    ut_n[sl] / np.maximum(ut_s, 1.0e-300),
                    gain * (1.0 - 0.125 * (ht_s ** 2)),
                )
                r_t[sl] = 1.0 - ratio
            return np.concatenate([u_p - up_n, r_t])

        x0 = np.concatenate([up, ut]) if coherent else up.copy()
        sol = spo.root(_res_vec, x0, method="hybr", tol=1.0e-14)
        u_p = np.abs(sol.x[:l_sites])
        u_t = np.abs(sol.x[l_sites:]) if coherent else np.zeros(l_sites - 1, dtype=np.float64)
        f_tot, resid = _free_energy_and_resid(u_p, u_t)
        return u_p, u_t, f_tot, resid

    def _run_branch(up0: np.ndarray, ut0: np.ndarray, coherent: bool) -> Tuple[np.ndarray, np.ndarray, float, float]:
        up, ut = up0.copy(), ut0.copy()
        for _ in range(4000):
            up_n, ut_n, _, _ = _mf_map(up, ut)
            resid = max(float(np.max(np.abs(up_n - up))), float(np.max(np.abs(ut_n - ut))))
            up, ut = up_n, ut_n
            if resid < 1.0e-13:
                break
        f_tot, resid = _free_energy_and_resid(up, ut)
        if resid >= 1.0e-13:
            up2, ut2, f2, r2 = _polish_hybr(up, ut, coherent=coherent)
            if r2 < resid:
                up, ut, f_tot, resid = up2, ut2, f2, r2
        return up, ut, f_tot, resid

    up_s0 = np.zeros(l_sites, dtype=np.float64)
    up_s0[i0:i1] = 0.92
    ut_s0 = np.zeros(l_sites - 1, dtype=np.float64)
    if n_lay > 1:
        ut_s0[i0:i1 - 1] = 0.92

    c_dec = _run_branch(up_s0, np.zeros(l_sites - 1, dtype=np.float64), coherent=False)
    max_lin_gain = (
        float(np.max(4.0 * bt[i0:i1 - 1] * c_dec[0][i0:i1 - 1] * c_dec[0][i0 + 1:i1]))
        if n_lay > 1
        else 0.0
    )

    cands: List[Tuple[np.ndarray, np.ndarray, float, float]] = [
        _run_branch(up_s0, ut_s0, coherent=True),
    ]
    if n_lay > 1 and max_lin_gain > 1.0:
        ut_seed = np.zeros(l_sites - 1, dtype=np.float64)
        ut_seed[i0:i1 - 1] = min(0.2, max(1.0e-5, math.sqrt(2.0 * (max_lin_gain - 1.0))))
        cands.append(_polish_hybr(c_dec[0], ut_seed, coherent=True, factorize_internal=True))

    # Start from trivial confined branch; promote decoupled if converged.
    # If max_lin_gain > 1.0, the decoupled branch is a linearly UNSTABLE saddle point, so any
    # converged nontrivial coherent root with F <= F_dec + 1e-13 strictly wins!
    best: Tuple[np.ndarray, np.ndarray, float, float] = (np.zeros(l_sites), np.zeros(l_sites - 1), 0.0, 0.0)
    if c_dec[3] < 1.0e-12 and c_dec[2] < best[2]:
        best = c_dec
    if max_lin_gain > 1.0:
        for cand in cands:
            if cand[3] < 1.0e-12 and float(np.max(cand[1][i0:i1 - 1])) > 1.0e-10 and cand[2] <= c_dec[2] + 1.0e-13:
                if best is c_dec or cand[2] < best[2]:
                    best = cand
    else:
        f_tie_tol = 1.0e-12 * max(1.0, abs(best[2]))
        for cand in cands:
            if cand[3] < 1.0e-12 and cand[2] < best[2] - f_tie_tol:
                best = cand
    up_gl, ut_gl, f_gl, r_gl = best
    if n_lay > 1 and max_lin_gain <= 1.0 and float(np.max(np.abs(ut_gl[i0:i1 - 1]))) < 1.0e-11:
        ut_gl[i0:i1 - 1] = 0.0

    ia_raw = float(4.0 * math.pi * np.sum(bp[i0:i1]))
    ia_tad = float(4.0 * math.pi * np.sum(bp[i0:i1] * (up_gl[i0:i1] ** 4)))
    u_perp_int = float(ut_gl[(i0 + i1 - 1) // 2]) if n_lay > 1 else 0.0
    return {
        "inv_alpha_raw": ia_raw,
        "inv_alpha_tadpole": ia_tad,
        "u_par_center": float(up_gl[(i0 + i1) // 2]),
        "u_perp_internal": u_perp_int,
        "f_min": float(f_gl),
        "f_decoupled": float(c_dec[2]),
        "resid": float(r_gl),
    }


def _dd_f_em_coulomb(z_val: int, a_val: int) -> float:
    """Coulomb-only electrostatic mass fraction benchmark a_C = 0.714/931.5."""
    return float(P30_DD_AC_COULOMB * z_val * (z_val - 1) / (float(a_val) ** (4.0 / 3.0)))


def _dd_qe_full_eq69(z_val: int, a_val: int) -> float:
    """Damour-Donoghue PRD 82 (2010) 084033 Eq. 69 full EM dilatonic charge Q_e (F_A = 1)."""
    return float((-1.4 + 8.2 * (float(z_val) / float(a_val)) + 7.7 * z_val * (z_val - 1) / (float(a_val) ** (4.0 / 3.0))) * 1.0e-4)


def _compute_p30b_charge_wep_beta_alpha() -> Dict[str, Any]:
    # --- 1. Raw SymPy Continuum 3C beta_alpha = d ln alpha_EM(0) / d ln H ---
    H_s, Mb_s, g5_s, S2_s, c_uv, mf_s = sp.symbols("H_s Mb_s g5_s S2_s c_uv mf_s", positive=True)
    ia_bare = 4 * sp.pi * (H_s + 2 / Mb_s) / g5_s
    ia_rg = (2 * S2_s / (3 * sp.pi)) * sp.log((c_uv / H_s) / mf_s)
    ia_0 = ia_bare + ia_rg
    beta_a_sym = sp.simplify(-(H_s / ia_0) * sp.diff(ia_0, H_s))
    beta_a_expected = sp.simplify(-(ia_bare / ia_0) * (H_s / (H_s + 2 / Mb_s)) + (2 * S2_s / (3 * sp.pi)) / ia_0)
    sympy_beta_alpha_exact = bool(sp.simplify(beta_a_sym - beta_a_expected) == 0)

    # Exact 2-loop QED UV-to-IR Jacobians & locked-plaquette cutoff-RG sensitivities at BOTH Lam_grain and 10 TeV!
    sum_nc_q2 = float(sum(nc * (q ** 2) for _, _, nc, q in P30_SM_FERMIONS))
    dh_rg = 1.0e-3

    # (a) Grain scale Lam_grain
    ia_ir_lamg = _run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV)
    d_ir_duv_lamg = (
        _run_qed_rg_downward(P30_INV_A_QED_LAMG + 1.0e-3, P30_LAM_GRAIN_GEV)
        - _run_qed_rg_downward(P30_INV_A_QED_LAMG - 1.0e-3, P30_LAM_GRAIN_GEV)
    ) / 2.0e-3
    ba_rg_2l_lamg = -(
        (_run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV / (1.0 + dh_rg))
         - _run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV / (1.0 - dh_rg)))
        / (2.0 * dh_rg)
    ) / ia_ir_lamg

    # (b) 10 TeV thick-brane scale (fixes Codex R1 Major #4!)
    ia_ir_10t = _run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV)
    d_ir_duv_10t = (
        _run_qed_rg_downward(P30_INV_A_QED_10TEV + 1.0e-3, P30_PATHB_INV_H0_GEV)
        - _run_qed_rg_downward(P30_INV_A_QED_10TEV - 1.0e-3, P30_PATHB_INV_H0_GEV)
    ) / 2.0e-3
    ba_rg_2l_10t = -(
        (_run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV / (1.0 + dh_rg))
         - _run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV / (1.0 - dh_rg)))
        / (2.0 * dh_rg)
    ) / ia_ir_10t
    ba_rg_1l = (2.0 * sum_nc_q2 / (3.0 * math.pi)) / P30_ALPHA_EM_INV_0

    # --- 2. Continuum 3C Path B Benchmarks (10 TeV, using exact J_10TeV!) ---
    b_a_pb_flat_qed = -(P30_INV_A_QED_10TEV / P30_ALPHA_EM_INV_0) * d_ir_duv_10t + ba_rg_2l_10t
    b_a_pb_sharp3h_qed = -(P30_INV_A_QED_10TEV / P30_ALPHA_EM_INV_0) * (1.0 / 3.0) * d_ir_duv_10t + ba_rg_2l_10t
    b_a_pb_flat_ew = -(P30_INV_A_EW_10TEV / P30_ALPHA_EM_INV_0) + ba_rg_1l
    b_a_pb_sharp3h_ew = -(P30_INV_A_EW_10TEV / P30_ALPHA_EM_INV_0) * (1.0 / 3.0) + ba_rg_1l

    # --- 3. Live Path A Inhomogeneous 1D-w Anisotropic MF beta_alpha (N = 6, 7 QED; N = 9, 10 EW) ---
    def _eval_patha_beta_alpha(n_lay: int, beta_in: float, h_step: float, is_qed: bool) -> Dict[str, Any]:
        s0 = _solve_aniso_slab_mf(P30_MF_L, n_lay, beta_in, P30_MF_BETA_BULK, 0.0)
        sp_ = _solve_aniso_slab_mf(P30_MF_L, n_lay, beta_in, P30_MF_BETA_BULK, +h_step)
        sm_ = _solve_aniso_slab_mf(P30_MF_L, n_lay, beta_in, P30_MF_BETA_BULK, -h_step)
        d_raw = (sp_["inv_alpha_raw"] - sm_["inv_alpha_raw"]) / (2.0 * h_step)
        d_tad = (sp_["inv_alpha_tadpole"] - sm_["inv_alpha_tadpole"]) / (2.0 * h_step)
        dln_tad = d_tad / s0["inv_alpha_tadpole"]
        jac = d_ir_duv_lamg if is_qed else 1.0
        rg_term = ba_rg_2l_lamg if is_qed else ba_rg_1l
        ba_raw = -(d_raw * jac) / P30_ALPHA_EM_INV_0 + rg_term
        ba_tad_obs = -(d_tad * jac) / P30_ALPHA_EM_INV_0 + rg_term

        # For QED slabs, ALSO run each slab's ACTUAL MF bare inv_alpha_tadpole down to its own self-consistent IR value!
        if is_qed:
            ir0 = _run_qed_rg_downward(s0["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV)
            irp = _run_qed_rg_downward(sp_["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV / (1.0 + h_step))
            irm = _run_qed_rg_downward(sm_["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV / (1.0 - h_step))
            ba_tad_self_ir = -((irp - irm) / (2.0 * h_step)) / ir0
        else:
            ir0 = -1.0
            ba_tad_self_ir = ba_tad_obs

        return {
            "n_lay": int(n_lay),
            "inv_alpha_tad0": float(s0["inv_alpha_tadpole"]),
            "inv_alpha_ir_self_consistent": float(ir0),
            "dln_tad_dsig": float(dln_tad),
            "beta_alpha_raw": float(ba_raw),
            "beta_alpha_tadpole": float(ba_tad_obs),
            "beta_alpha_tadpole_self_ir": float(ba_tad_self_ir),
            "u_perp_internal_0": float(s0["u_perp_internal"]),
        }

    pa_n6_b = _eval_patha_beta_alpha(6, P30_MF_BETA_QED, 1.0e-3, True)
    pa_n6_f = _eval_patha_beta_alpha(6, P30_MF_BETA_QED, 5.0e-4, True)
    pa_n7_b = _eval_patha_beta_alpha(7, P30_MF_BETA_QED, 1.0e-3, True)
    pa_n9_b = _eval_patha_beta_alpha(9, P30_MF_BETA_EW, 1.0e-3, False)
    pa_n9_f = _eval_patha_beta_alpha(9, P30_MF_BETA_EW, 5.0e-4, False)
    pa_n10_b = _eval_patha_beta_alpha(10, P30_MF_BETA_EW, 1.0e-3, False)

    n6_fd_conv = abs(pa_n6_b["beta_alpha_tadpole"] - pa_n6_f["beta_alpha_tadpole"]) / abs(pa_n6_b["beta_alpha_tadpole"])
    n9_fd_conv = abs(pa_n9_b["beta_alpha_tadpole"] - pa_n9_f["beta_alpha_tadpole"]) / abs(pa_n9_b["beta_alpha_tadpole"])

    # Large-stretch delamination MUST-FAIL wall (N=6, beta_in=1.02) — verified at 0.95x, 0.9999x, 1.0001x, 1.05x!
    def _delam_indicator(sig_v: float) -> float:
        bp_s = P30_MF_BETA_QED * (1.0 + sig_v)
        bt_s = P30_MF_BETA_QED / (1.0 + sig_v)
        up_l = 0.95
        for _ in range(500):
            hp_l = 6.0 * bp_s * (up_l ** 3)
            up_n = float(spsp.i1e(hp_l) / spsp.i0e(hp_l))
            if abs(up_n - up_l) < 1.0e-14:
                up_l = up_n
                break
            up_l = up_n
        return 4.0 * bt_s * (up_l ** 2) - 1.0

    sig_delam_exact = float(spo.brentq(_delam_indicator, 1.5, 4.0, xtol=1.0e-12, rtol=1.0e-12))
    delam_0p95 = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.95 * sig_delam_exact)
    delam_0p9999 = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.9999 * sig_delam_exact)
    delam_0p999995 = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.999995 * sig_delam_exact)
    delam_1p0001 = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 1.0001 * sig_delam_exact)
    delam_1p05 = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 1.05 * sig_delam_exact)

    # --- 4. Damour-Donoghue Full Eq. 69 & Coulomb-Only Nuclear EM Contrasts + Gradient-Ratio Ceilings ---
    f_coul_ti = _dd_f_em_coulomb(22, 48)
    f_coul_pt = _dd_f_em_coulomb(78, 195)
    f_coul_be = _dd_f_em_coulomb(4, 9)
    df_coul_ti_pt = abs(f_coul_pt - f_coul_ti)
    df_coul_be_ti = abs(f_coul_ti - f_coul_be)

    qe_dd_ti = _dd_qe_full_eq69(22, 48)
    qe_dd_pt = _dd_qe_full_eq69(78, 195)
    qe_dd_be = _dd_qe_full_eq69(4, 9)
    dqe_dd_ti_pt = abs(qe_dd_pt - qe_dd_ti)
    dqe_dd_be_ti = abs(qe_dd_ti - qe_dd_be)
    mean_qe_dd_ti_pt = 0.5 * (qe_dd_ti + qe_dd_pt)

    # Gradient-ratio ceilings |sigma'/Phi'|_max for benchmark eta = 1.5e-15 (using full Damour-Donoghue Eq. 69 Ti-Pt)
    max_sg_patha_n6 = P30_ETA_TARGET_BENCHMARK / (dqe_dd_ti_pt * abs(pa_n6_b["beta_alpha_tadpole"]))
    max_sg_patha_n9 = P30_ETA_TARGET_BENCHMARK / (dqe_dd_ti_pt * abs(pa_n9_b["beta_alpha_tadpole"]))
    max_sg_rg_only = P30_ETA_TARGET_BENCHMARK / (dqe_dd_ti_pt * abs(ba_rg_2l_lamg))

    return {
        "sympy_beta_alpha_exact": sympy_beta_alpha_exact,
        "rg_jacobian_and_locked_crystal": {
            "d_inva_ir_over_duv_2l_lamg": float(d_ir_duv_lamg),
            "d_inva_ir_over_duv_2l_10tev": float(d_ir_duv_10t),
            "beta_alpha_rg_only_1l": float(ba_rg_1l),
            "beta_alpha_rg_only_2l_lamg": float(ba_rg_2l_lamg),
            "beta_alpha_rg_only_2l_10tev": float(ba_rg_2l_10t),
        },
        "path_b_continuum_3c": {
            "beta_alpha_flat_qed": float(b_a_pb_flat_qed),
            "beta_alpha_sharp3h_qed": float(b_a_pb_sharp3h_qed),
            "beta_alpha_flat_ew": float(b_a_pb_flat_ew),
            "beta_alpha_sharp3h_ew": float(b_a_pb_sharp3h_ew),
        },
        "path_a_anisotropic_mf_slab": {
            "qed_N6": pa_n6_b,
            "qed_N6_fd_conv_rel": float(n6_fd_conv),
            "qed_N7": pa_n7_b,
            "ew_N9": pa_n9_b,
            "ew_N9_fd_conv_rel": float(n9_fd_conv),
            "ew_N10": pa_n10_b,
        },
        "delamination_mustfail_wall": {
            "sig_delam_exact_n6": float(sig_delam_exact),
            "u_perp_at_0p95_delam": float(delam_0p95["u_perp_internal"]),
            "u_perp_at_0p9999_delam": float(delam_0p9999["u_perp_internal"]),
            "df_coherent_minus_decoupled_0p9999": float(delam_0p9999["f_min"] - delam_0p9999["f_decoupled"]),
            "u_perp_at_0p999995_delam": float(delam_0p999995["u_perp_internal"]),
            "df_coherent_minus_decoupled_0p999995": float(delam_0p999995["f_min"] - delam_0p999995["f_decoupled"]),
            "u_perp_at_1p0001_delam_mustfail": float(delam_1p0001["u_perp_internal"]),
            "u_perp_at_1p05_delam_mustfail": float(delam_1p05["u_perp_internal"]),
            "u_par_at_1p05_delam": float(delam_1p05["u_par_center"]),
        },
        "composition_wep_benchmarks": {
            "f_coulomb_ti48": float(f_coul_ti),
            "f_coulomb_pt195": float(f_coul_pt),
            "f_coulomb_be9": float(f_coul_be),
            "delta_f_coulomb_ti_pt": float(df_coul_ti_pt),
            "delta_f_coulomb_be_ti": float(df_coul_be_ti),
            "qe_dd_full_ti48": float(qe_dd_ti),
            "qe_dd_full_pt195": float(qe_dd_pt),
            "qe_dd_full_be9": float(qe_dd_be),
            "delta_qe_dd_full_ti_pt": float(dqe_dd_ti_pt),
            "delta_qe_dd_full_be_ti": float(dqe_dd_be_ti),
            "mean_qe_dd_full_ti_pt": float(mean_qe_dd_ti_pt),
            "max_sig_prime_over_phi_prime_patha_n6": float(max_sg_patha_n6),
            "max_sig_prime_over_phi_prime_patha_n9": float(max_sg_patha_n9),
            "max_sig_prime_over_phi_prime_rg_only": float(max_sg_rg_only),
        },
    }


def _check_p30b(b: Dict[str, Any]) -> bool:
    exp_top = {
        "sympy_beta_alpha_exact", "rg_jacobian_and_locked_crystal",
        "path_b_continuum_3c", "path_a_anisotropic_mf_slab",
        "delamination_mustfail_wall", "composition_wep_benchmarks", "passed",
    }
    if not isinstance(b, dict) or set(b.keys()) != exp_top:
        return False
    if not _is_bool(b["sympy_beta_alpha_exact"], True):
        return False
    rg, pb, pa, dl, mc = (
        b["rg_jacobian_and_locked_crystal"], b["path_b_continuum_3c"],
        b["path_a_anisotropic_mf_slab"], b["delamination_mustfail_wall"],
        b["composition_wep_benchmarks"],
    )
    if not all(isinstance(x, dict) for x in (rg, pb, pa, dl, mc)):
        return False

    sum_nc_q2 = float(sum(nc * (q ** 2) for _, _, nc, q in P30_SM_FERMIONS))
    ia_ir_lg = _run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV)
    d_lg_e = (_run_qed_rg_downward(P30_INV_A_QED_LAMG + 1.0e-3, P30_LAM_GRAIN_GEV) - _run_qed_rg_downward(P30_INV_A_QED_LAMG - 1.0e-3, P30_LAM_GRAIN_GEV)) / 2.0e-3
    ba_rg2_lg_e = -((_run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV / 1.001) - _run_qed_rg_downward(P30_INV_A_QED_LAMG, P30_LAM_GRAIN_GEV / 0.999)) / 2.0e-3) / ia_ir_lg

    ia_ir_10 = _run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV)
    d_10_e = (_run_qed_rg_downward(P30_INV_A_QED_10TEV + 1.0e-3, P30_PATHB_INV_H0_GEV) - _run_qed_rg_downward(P30_INV_A_QED_10TEV - 1.0e-3, P30_PATHB_INV_H0_GEV)) / 2.0e-3
    ba_rg2_10_e = -((_run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV / 1.001) - _run_qed_rg_downward(P30_INV_A_QED_10TEV, P30_PATHB_INV_H0_GEV / 0.999)) / 2.0e-3) / ia_ir_10
    ba_rg1_e = (2.0 * sum_nc_q2 / (3.0 * math.pi)) / P30_ALPHA_EM_INV_0

    exp_rg = {
        "d_inva_ir_over_duv_2l_lamg", "d_inva_ir_over_duv_2l_10tev",
        "beta_alpha_rg_only_1l", "beta_alpha_rg_only_2l_lamg", "beta_alpha_rg_only_2l_10tev",
    }
    if set(rg.keys()) != exp_rg or not all(_is_finite_real(rg[k]) for k in exp_rg):
        return False
    if not (_close_rel(rg["d_inva_ir_over_duv_2l_lamg"], d_lg_e, 1.0e-9)
            and _close_rel(rg["d_inva_ir_over_duv_2l_10tev"], d_10_e, 1.0e-9)
            and _close_rel(rg["beta_alpha_rg_only_1l"], ba_rg1_e, 1.0e-12)
            and _close_rel(rg["beta_alpha_rg_only_2l_lamg"], ba_rg2_lg_e, 1.0e-9)
            and _close_rel(rg["beta_alpha_rg_only_2l_10tev"], ba_rg2_10_e, 1.0e-9)
            and _in_range(rg["beta_alpha_rg_only_2l_lamg"], 0.010, 0.015)):
        return False

    exp_pb = {"beta_alpha_flat_qed", "beta_alpha_sharp3h_qed", "beta_alpha_flat_ew", "beta_alpha_sharp3h_ew"}
    if set(pb.keys()) != exp_pb or not all(_is_finite_real(pb[k]) for k in exp_pb):
        return False
    if not (_close_rel(pb["beta_alpha_flat_qed"], -(P30_INV_A_QED_10TEV / P30_ALPHA_EM_INV_0) * d_10_e + ba_rg2_10_e, 1.0e-9)
            and _close_rel(pb["beta_alpha_sharp3h_qed"], -(P30_INV_A_QED_10TEV / P30_ALPHA_EM_INV_0) * (1.0 / 3.0) * d_10_e + ba_rg2_10_e, 1.0e-9)
            and _close_rel(pb["beta_alpha_flat_ew"], -(P30_INV_A_EW_10TEV / P30_ALPHA_EM_INV_0) + ba_rg1_e, 1.0e-11)
            and _close_rel(pb["beta_alpha_sharp3h_ew"], -(P30_INV_A_EW_10TEV / P30_ALPHA_EM_INV_0) * (1.0 / 3.0) + ba_rg1_e, 1.0e-11)):
        return False

    exp_pa = {"qed_N6", "qed_N6_fd_conv_rel", "qed_N7", "ew_N9", "ew_N9_fd_conv_rel", "ew_N10"}
    if set(pa.keys()) != exp_pa:
        return False
    exp_parow = {
        "n_lay", "inv_alpha_tad0", "inv_alpha_ir_self_consistent", "dln_tad_dsig",
        "beta_alpha_raw", "beta_alpha_tadpole", "beta_alpha_tadpole_self_ir", "u_perp_internal_0",
    }

    def _ref_pa(nl: int, bin0: float, h_s: float, is_q: bool) -> Dict[str, Any]:
        s0 = _solve_aniso_slab_mf(P30_MF_L, nl, bin0, P30_MF_BETA_BULK, 0.0)
        sp_ = _solve_aniso_slab_mf(P30_MF_L, nl, bin0, P30_MF_BETA_BULK, +h_s)
        sm_ = _solve_aniso_slab_mf(P30_MF_L, nl, bin0, P30_MF_BETA_BULK, -h_s)
        dr = (sp_["inv_alpha_raw"] - sm_["inv_alpha_raw"]) / (2.0 * h_s)
        dt = (sp_["inv_alpha_tadpole"] - sm_["inv_alpha_tadpole"]) / (2.0 * h_s)
        j = d_lg_e if is_q else 1.0
        rgt = ba_rg2_lg_e if is_q else ba_rg1_e
        ba_obs = -(dt * j) / P30_ALPHA_EM_INV_0 + rgt
        if is_q:
            ir0 = _run_qed_rg_downward(s0["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV)
            irp = _run_qed_rg_downward(sp_["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV / (1.0 + h_s))
            irm = _run_qed_rg_downward(sm_["inv_alpha_tadpole"], P30_LAM_GRAIN_GEV / (1.0 - h_s))
            ba_self = -((irp - irm) / (2.0 * h_s)) / ir0
        else:
            ir0 = -1.0
            ba_self = ba_obs
        return {
            "n_lay": nl,
            "inv_alpha_tad0": s0["inv_alpha_tadpole"],
            "inv_alpha_ir_self_consistent": ir0,
            "dln_tad_dsig": dt / s0["inv_alpha_tadpole"],
            "beta_alpha_raw": -(dr * j) / P30_ALPHA_EM_INV_0 + rgt,
            "beta_alpha_tadpole": ba_obs,
            "beta_alpha_tadpole_self_ir": ba_self,
            "u_perp_internal_0": s0["u_perp_internal"],
        }

    refs_pa = {
        "qed_N6": _ref_pa(6, P30_MF_BETA_QED, 1.0e-3, True),
        "qed_N7": _ref_pa(7, P30_MF_BETA_QED, 1.0e-3, True),
        "ew_N9": _ref_pa(9, P30_MF_BETA_EW, 1.0e-3, False),
        "ew_N10": _ref_pa(10, P30_MF_BETA_EW, 1.0e-3, False),
    }
    for pk, ref in refs_pa.items():
        row = pa[pk]
        if not isinstance(row, dict) or set(row.keys()) != exp_parow:
            return False
        if not (type(row["n_lay"]) is int and row["n_lay"] == ref["n_lay"]):
            return False
        for fk in exp_parow:
            if fk == "n_lay":
                continue
            if not _close_rel(row[fk], ref[fk], 1.0e-10):
                return False
        if not (float(row["dln_tad_dsig"]) > 1.15 and float(row["beta_alpha_tadpole"]) < -0.4):
            return False
    n6_f_e = _ref_pa(6, P30_MF_BETA_QED, 5.0e-4, True)
    n9_f_e = _ref_pa(9, P30_MF_BETA_EW, 5.0e-4, False)
    c6_e = abs(refs_pa["qed_N6"]["beta_alpha_tadpole"] - n6_f_e["beta_alpha_tadpole"]) / abs(refs_pa["qed_N6"]["beta_alpha_tadpole"])
    c9_e = abs(refs_pa["ew_N9"]["beta_alpha_tadpole"] - n9_f_e["beta_alpha_tadpole"]) / abs(refs_pa["ew_N9"]["beta_alpha_tadpole"])
    if not (_match_diag_strict(pa["qed_N6_fd_conv_rel"], c6_e, 1.0e-5, 1.0e-3)
            and _match_diag_strict(pa["ew_N9_fd_conv_rel"], c9_e, 1.0e-5, 1.0e-3)):
        return False

    exp_dl = {
        "sig_delam_exact_n6", "u_perp_at_0p95_delam", "u_perp_at_0p9999_delam",
        "df_coherent_minus_decoupled_0p9999", "u_perp_at_0p999995_delam",
        "df_coherent_minus_decoupled_0p999995", "u_perp_at_1p0001_delam_mustfail",
        "u_perp_at_1p05_delam_mustfail", "u_par_at_1p05_delam",
    }
    if set(dl.keys()) != exp_dl or not all(_is_finite_real(dl[k]) for k in exp_dl):
        return False

    def _delam_ind(sig_v: float) -> float:
        bp_s = P30_MF_BETA_QED * (1.0 + sig_v)
        bt_s = P30_MF_BETA_QED / (1.0 + sig_v)
        up_l = 0.95
        for _ in range(500):
            up_n = float(spsp.i1e(6.0 * bp_s * (up_l ** 3)) / spsp.i0e(6.0 * bp_s * (up_l ** 3)))
            if abs(up_n - up_l) < 1.0e-14:
                up_l = up_n
                break
            up_l = up_n
        return 4.0 * bt_s * (up_l ** 2) - 1.0

    sd_e = float(spo.brentq(_delam_ind, 1.5, 4.0, xtol=1.0e-12, rtol=1.0e-12))
    d95_e = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.95 * sd_e)
    d9999_e = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.9999 * sd_e)
    d999995_e = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 0.999995 * sd_e)
    d10001_e = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 1.0001 * sd_e)
    d105_e = _solve_aniso_slab_mf(P30_MF_L, 6, P30_MF_BETA_QED, P30_MF_BETA_BULK, 1.05 * sd_e)
    df9999_e = d9999_e["f_min"] - d9999_e["f_decoupled"]
    df999995_e = d999995_e["f_min"] - d999995_e["f_decoupled"]
    if not (_close_rel(dl["sig_delam_exact_n6"], sd_e, 1.0e-9)
            and _in_range(dl["sig_delam_exact_n6"], 2.0, 3.5)
            and _close_rel(dl["u_perp_at_0p95_delam"], d95_e["u_perp_internal"], 1.0e-8)
            and float(dl["u_perp_at_0p95_delam"]) > 0.2
            and _close_rel(dl["u_perp_at_0p9999_delam"], d9999_e["u_perp_internal"], 1.0e-7)
            and float(dl["u_perp_at_0p9999_delam"]) > 0.01
            and _close_rel(dl["df_coherent_minus_decoupled_0p9999"], df9999_e, 1.0e-5)
            and float(dl["df_coherent_minus_decoupled_0p9999"]) < -1.0e-9
            and _close_rel(dl["u_perp_at_0p999995_delam"], d999995_e["u_perp_internal"], 1.0e-6)
            and float(dl["u_perp_at_0p999995_delam"]) > 2.0e-3
            and _close_rel(dl["df_coherent_minus_decoupled_0p999995"], df999995_e, 1.0e-3)
            and float(dl["df_coherent_minus_decoupled_0p999995"]) < -1.0e-11
            and float(dl["u_perp_at_1p0001_delam_mustfail"]) == 0.0 and d10001_e["u_perp_internal"] == 0.0
            and float(dl["u_perp_at_1p05_delam_mustfail"]) == 0.0 and d105_e["u_perp_internal"] == 0.0
            and _close_rel(dl["u_par_at_1p05_delam"], d105_e["u_par_center"], 1.0e-9)):
        return False

    exp_mc = {
        "f_coulomb_ti48", "f_coulomb_pt195", "f_coulomb_be9", "delta_f_coulomb_ti_pt", "delta_f_coulomb_be_ti",
        "qe_dd_full_ti48", "qe_dd_full_pt195", "qe_dd_full_be9", "delta_qe_dd_full_ti_pt", "delta_qe_dd_full_be_ti",
        "mean_qe_dd_full_ti_pt",
        "max_sig_prime_over_phi_prime_patha_n6", "max_sig_prime_over_phi_prime_patha_n9",
        "max_sig_prime_over_phi_prime_rg_only",
    }
    if set(mc.keys()) != exp_mc or not all(_is_finite_real(mc[k]) for k in exp_mc):
        return False
    fct, fcp, fcb = _dd_f_em_coulomb(22, 48), _dd_f_em_coulomb(78, 195), _dd_f_em_coulomb(4, 9)
    qdt, qdp, qdb = _dd_qe_full_eq69(22, 48), _dd_qe_full_eq69(78, 195), _dd_qe_full_eq69(4, 9)
    dqm = abs(qdp - qdt)
    if not (_close_rel(mc["f_coulomb_ti48"], fct, 1.0e-12)
            and _close_rel(mc["f_coulomb_pt195"], fcp, 1.0e-12)
            and _close_rel(mc["f_coulomb_be9"], fcb, 1.0e-12)
            and _close_rel(mc["delta_f_coulomb_ti_pt"], abs(fcp - fct), 1.0e-12)
            and _close_rel(mc["delta_f_coulomb_be_ti"], abs(fct - fcb), 1.0e-12)
            and _close_rel(mc["qe_dd_full_ti48"], qdt, 1.0e-12)
            and _close_rel(mc["qe_dd_full_pt195"], qdp, 1.0e-12)
            and _close_rel(mc["qe_dd_full_be9"], qdb, 1.0e-12)
            and _close_rel(mc["delta_qe_dd_full_ti_pt"], dqm, 1.0e-12)
            and _close_rel(mc["delta_qe_dd_full_be_ti"], abs(qdt - qdb), 1.0e-12)
            and _close_rel(mc["mean_qe_dd_full_ti_pt"], 0.5 * (qdt + qdp), 1.0e-12)
            and _close_rel(mc["max_sig_prime_over_phi_prime_patha_n6"], P30_ETA_TARGET_BENCHMARK / (dqm * abs(refs_pa["qed_N6"]["beta_alpha_tadpole"])), 1.0e-8)
            and _close_rel(mc["max_sig_prime_over_phi_prime_patha_n9"], P30_ETA_TARGET_BENCHMARK / (dqm * abs(refs_pa["ew_N9"]["beta_alpha_tadpole"])), 1.0e-8)
            and _close_rel(mc["max_sig_prime_over_phi_prime_rg_only"], P30_ETA_TARGET_BENCHMARK / (dqm * abs(ba_rg2_lg_e)), 1.0e-8)):
        return False
    return True


def run_p30b() -> Dict[str, Any]:
    res = _compute_p30b_charge_wep_beta_alpha()
    res["passed"] = False
    res["passed"] = _check_p30b(res)
    return res


# =============================================================================
# MODULE P30C: KT-2 PART 2 — PROBE 27 RADION SCREENING AT PATH A N = 6..10
# =============================================================================

def _schwinger_w(x: np.ndarray) -> np.ndarray:
    x_safe = np.maximum(np.asarray(x, dtype=np.float64), 0.0)
    out = np.empty_like(x_safe)
    small = x_safe < 1.0e-12
    xs = x_safe[small]
    out[small] = 1.0 + xs * (np.log(np.maximum(xs, 1.0e-300)) + 0.5772156649015329 - 1.0)
    xl = x_safe[~small]
    out[~small] = np.exp(-xl) - xl * spsp.exp1(xl)
    return out


def _slab_envelope(w: np.ndarray, h_slab: float, edge_w: float) -> np.ndarray:
    return 0.5 * (np.tanh((w + 0.5 * h_slab) / edge_w) - np.tanh((w - 0.5 * h_slab) / edge_w))


def _solve_geo3_photon_susy(
    l_dom: float, n_grid: int,
    h_slab: float = P30_GEO3_HSLAB, edge_w: float = P30_GEO3_EDGEW, asym_w: float = P30_GEO3_ASYMW,
    uniform_bulk: bool = False,
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact Probe 27 1D-w Geo-3 photon SUSY pair eigenvalues (H_A, H_w = H_A[1:])."""
    h = l_dom / float(n_grid)
    w_c = -0.5 * l_dom + (np.arange(n_grid, dtype=np.float64) + 0.5) * h
    if uniform_bulk:
        z_c = np.full(n_grid, P30_GEO3_ZBULK, dtype=np.float64)
        z_e = np.full(n_grid - 1, P30_GEO3_ZBULK, dtype=np.float64)
    else:
        w_e = -0.5 * l_dom + np.arange(1, n_grid, dtype=np.float64) * h
        z_c = P30_GEO3_ZBULK + ((1.0 + 0.5 * np.tanh(w_c / asym_w)) - P30_GEO3_ZBULK) * _slab_envelope(w_c, h_slab, edge_w)
        z_e = P30_GEO3_ZBULK + ((1.0 + 0.5 * np.tanh(w_e / asym_w)) - P30_GEO3_ZBULK) * _slab_envelope(w_e, h_slab, edge_w)
    inv_h2 = 1.0 / (h * h)
    s_zc = np.sqrt(z_c)
    d_a = np.zeros(n_grid, dtype=np.float64)
    d_a[:-1] += z_e * inv_h2 / z_c[:-1]
    d_a[1:] += z_e * inv_h2 / z_c[1:]
    off_a = -z_e * inv_h2 / (s_zc[:-1] * s_zc[1:])
    ev_a = np.maximum(spl.eigvalsh_tridiagonal(d_a, off_a), 0.0)
    return ev_a, ev_a[1:]


def _fourier_diff_matrix_odd(n_pts: int, l_dom: float) -> Tuple[np.ndarray, np.ndarray]:
    w_grid = -0.5 * l_dom + (np.arange(n_pts, dtype=np.float64) + 0.5) * (l_dom / float(n_pts))
    dw = l_dom / float(n_pts)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_pts, d=dw)
    f_mat = np.fft.fft(np.eye(n_pts, dtype=np.complex128), axis=0) / math.sqrt(float(n_pts))
    d_w = np.real(f_mat.conj().T @ np.diag(1j * k_grid) @ f_mat)
    return w_grid, d_w


def _solve_geo3_fermion_susy(
    l_dom: float, n_grid: int,
    h0: float = P30_GEO3_H0, dw: float = P30_GEO3_DW, m_bulk: float = P30_GEO3_M_BULK,
    uniform_bulk: bool = False,
) -> np.ndarray:
    """Exact Probe 27 odd-grid spectral Fourier SUSY 5D bilayer fermion squared-Dirac spectrum (zero doubling)."""
    n_odd = n_grid if (n_grid % 2 == 1) else (n_grid + 1)
    w_f, d_w = _fourier_diff_matrix_odd(n_odd, l_dom)
    if uniform_bulk:
        m_w = np.full(n_odd, -m_bulk, dtype=np.float64)
    else:
        m_w = m_bulk * (np.tanh((w_f + 0.5 * h0) / dw) - np.tanh((w_f - 0.5 * h0) / dw) - 1.0)
    a_op = d_w + np.diag(m_w)
    ev_l = spl.eigvalsh(a_op.T @ a_op)
    return np.maximum(ev_l, 0.0)


def _eval_bulk_sub_xih_set(l_ph: float, n_ph: int, l_f: float, n_f: int) -> Dict[int, Dict[str, float]]:
    """Evaluate bulk-subtracted Geo-3 c_tot, xiH_joint, and xiH_sep directly at N_lay = Lam*H0 in {6,7,9,10,32}."""
    evA0, evw0 = _solve_geo3_photon_susy(l_ph, n_ph, uniform_bulk=True)
    evA, evw = _solve_geo3_photon_susy(l_ph, n_ph, uniform_bulk=False)
    evf0 = _solve_geo3_fermion_susy(l_f, n_f, uniform_bulk=True)
    evf = _solve_geo3_fermion_susy(l_f, n_f, uniform_bulk=False)

    def _pair(hs: float, mode: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if mode == "joint":
            eA, ew = _solve_geo3_photon_susy(
                l_ph, n_ph, h_slab=P30_GEO3_HSLAB * hs, edge_w=P30_GEO3_EDGEW * hs, asym_w=P30_GEO3_ASYMW * hs, uniform_bulk=False,
            )
            ef = _solve_geo3_fermion_susy(l_f, n_f, h0=P30_GEO3_H0 * hs, dw=P30_GEO3_DW * hs, m_bulk=P30_GEO3_M_BULK / hs, uniform_bulk=False)
            ef0 = _solve_geo3_fermion_susy(l_f, n_f, m_bulk=P30_GEO3_M_BULK / hs, uniform_bulk=True)
        else:
            eA, ew = _solve_geo3_photon_susy(
                l_ph, n_ph, h_slab=P30_GEO3_HSLAB * hs, edge_w=P30_GEO3_EDGEW, asym_w=P30_GEO3_ASYMW, uniform_bulk=False,
            )
            ef = _solve_geo3_fermion_susy(l_f, n_f, h0=P30_GEO3_H0 * hs, dw=P30_GEO3_DW, m_bulk=P30_GEO3_M_BULK, uniform_bulk=False)
            ef0 = evf0
        return eA, ew, ef, ef0

    jp = _pair(1.0 + P30_DH_REL, "joint")
    jm = _pair(1.0 - P30_DH_REL, "joint")
    sp_ = _pair(1.0 + P30_DH_REL, "sep")
    sm_ = _pair(1.0 - P30_DH_REL, "sep")

    def _c_eval(eA: np.ndarray, ew: np.ndarray, ef: np.ndarray, ef0: np.ndarray, lam: float) -> Tuple[float, float]:
        l2 = lam * lam
        dA = float(np.sum(_schwinger_w(eA / l2)) - np.sum(_schwinger_w(evA0 / l2)))
        dw_ = float(np.sum(_schwinger_w(ew / l2)) - np.sum(_schwinger_w(evw0 / l2)))
        df = 2.0 * float(np.sum(_schwinger_w(ef / l2)) - np.sum(_schwinger_w(ef0 / l2)))
        return -4.0 * dA + dw_, df

    out: Dict[int, Dict[str, float]] = {}
    for nl in P30_NLAY_SCAN_P30C:
        lam = float(nl) / P30_GEO3_H0
        cph0, cf0 = _c_eval(evA, evw, evf, evf0, lam)
        ctot_1c = P30_C_GRAIN_1C + cph0 + cf0
        cjp = sum(_c_eval(*jp, lam))
        cjm = sum(_c_eval(*jm, lam))
        csp = sum(_c_eval(*sp_, lam))
        csm = sum(_c_eval(*sm_, lam))
        xi_j = (cjp - cjm) / (2.0 * P30_DH_REL * ctot_1c)
        xi_s = (csp - csm) / (2.0 * P30_DH_REL * ctot_1c)
        out[nl] = {
            "n_lay": int(nl),
            "lam_code": float(lam),
            "dc_ph_sub": float(cph0),
            "dc_f1_sub": float(cf0),
            "c_tot_1c": float(ctot_1c),
            "xiH_joint": float(xi_j),
            "xiH_sep": float(xi_s),
        }
    return out


def _f_surf_uniform_sphere_exact(x: float) -> float:
    """
    Exact all-x uniform-sphere Yukawa surface form factor: 3 * [(x - 1) + (x + 1) exp(-2x)] / (2 x^3).
    Uses a 19-term exact alternating Taylor series for x < 0.25 (continuous to ~5e-15 at x = 0.25,
    strictly <= 1 for all x >= 0) and overflow-free factored scaling for x > 350 (accurate to x = 1e155+).
    """
    if x <= 0.0:
        return 1.0
    if x < 0.25:
        s = 0.0
        term = 1.0
        for m in range(19):
            s += term
            term *= (-2.0 * x) * (m + 2.0) / ((m + 1.0) * (m + 4.0))
        return s
    if x > 350.0:
        return (1.5 / x) * ((1.0 - 1.0 / x) / x)
    return 1.5 * ((x - 1.0) + (x + 1.0) * math.exp(-2.0 * x)) / (x * x * x)


def _log_f_surf_uniform_sphere_exact(x: float) -> float:
    """Overflow/underflow-safe ln(f_surf(x)) for arbitrary x >= 0."""
    if x <= 350.0:
        return math.log(_f_surf_uniform_sphere_exact(x))
    return math.log(1.5) + math.log1p(-1.0 / x) - 2.0 * math.log(x)


def _g_center_over_x2_exact(x: float) -> float:
    """
    Exact all-x uniform-sphere central Yukawa factor: [1 - (1 + x) exp(-x)] / x^2 -> 1/2 as x -> 0.
    Uses an 18-term exact alternating Taylor series for x < 0.25 (continuous to < 1e-15 at x = 0.25)
    and overflow-free factored (1/x)/x for x > 700 (accurate to x = 1e155+).
    """
    if x <= 0.0:
        return 0.5
    if x < 0.25:
        s = 0.0
        term = 0.5
        for m in range(18):
            s += term
            term *= (-x) * (m + 2.0) / ((m + 1.0) * (m + 3.0))
        return s
    if x > 700.0:
        return (1.0 / x) / x
    return (1.0 - (1.0 + x) * math.exp(-x)) / (x * x)


def _solve_3d_yukawa_sphere_bvp(m_h: float, r_src: float = 1.0, r_max: float = 20.0, n_grid: int = 2000) -> Dict[str, float]:
    """
    Live 3D radial Yukawa BVP for a uniform density sphere (rho = 1 for r <= r_src, 0 outside):
        sigma'' + (2/r) sigma' - m_h^2 sigma = -rho(r)
    Cross-checked against exact closed-form interior, surface, exterior, AND surface radial-gradient
    solutions (< 5e-4 rel err for grid-aligned R/h in Z, e.g. R=1.0, h=0.01), plus exact finite-x
    form factor f_surf(1.0) == 3 * exp(-2). Overflow-free for large m_h*r_src and valid at m_h = 0.
    """
    r = np.linspace(0.0, r_max, n_grid + 1, dtype=np.float64)
    h = float(r[1] - r[0])
    ri = r[1:-1]
    rho = np.where(ri < r_src - 1.0e-12, 1.0, np.where(ri <= r_src + 1.0e-12, 0.5, 0.0))
    n_in = len(ri)
    m_pos = max(float(m_h), 0.0)
    off = np.full(n_in - 1, 1.0 / (h * h), dtype=np.float64)
    main = np.full(n_in, -2.0 / (h * h) - (m_pos * m_pos), dtype=np.float64)
    main[-1] += math.exp(-m_pos * h) / (h * h)
    a_mat = sps.diags([off, main, off], [-1, 0, 1], format="csc")
    g_sig = spsl.spsolve(a_mat, -ri * rho)
    sig = g_sig / ri

    x_s = m_pos * r_src
    idx_s = int(round(r_src / h)) - 1
    idx_e = int(round(3.0 * r_src / h)) - 1
    r_e = float(ri[idx_e])

    sig_0_an = (r_src * r_src) * _g_center_over_x2_exact(x_s)
    sig_s_an = (r_src * r_src / 3.0) * _f_surf_uniform_sphere_exact(x_s)
    dsig_s_an = -((1.0 + x_s) / r_src) * sig_s_an
    log_sig_e = math.log((r_src ** 3) / (3.0 * r_e)) + _log_f_surf_uniform_sphere_exact(x_s) - m_pos * (r_e - r_src)
    sig_e_an = math.exp(log_sig_e) if log_sig_e > -745.0 else 0.0

    sig_0_num = float((4.0 * sig[0] - sig[1]) / 3.0)
    dsig_s_num = float((-3.0 * sig[idx_s] + 4.0 * sig[idx_s + 1] - sig[idx_s + 2]) / (2.0 * h))
    fsurf_x1 = _f_surf_uniform_sphere_exact(1.0)
    ext3_rel = abs(float(sig[idx_e]) - sig_e_an) / abs(sig_e_an) if sig_e_an != 0.0 else abs(float(sig[idx_e]))
    return {
        "sig_center_num": sig_0_num,
        "sig_center_an": float(sig_0_an),
        "sig_center_rel_err": float(abs(sig_0_num - sig_0_an) / abs(sig_0_an)),
        "sig_surf_num": float(sig[idx_s]),
        "sig_surf_an": float(sig_s_an),
        "sig_surf_rel_err": float(abs(float(sig[idx_s]) - sig_s_an) / abs(sig_s_an)),
        "dsig_dr_surf_num": dsig_s_num,
        "dsig_dr_surf_an": float(dsig_s_an),
        "dsig_dr_surf_rel_err": float(abs(dsig_s_num - dsig_s_an) / abs(dsig_s_an)),
        "sig_ext3_num": float(sig[idx_e]),
        "sig_ext3_an": float(sig_e_an),
        "sig_ext3_rel_err": float(ext3_rel),
        "f_surf_x1_exact_check": float(fsurf_x1),
    }


def _physical_radion_metrics(
    beta_m: float, xi_h: float, beta_alpha: float, m_h_gev: float, k_h_gev2: float,
    delta_qe: float, mean_qe: float,
) -> Dict[str, float]:
    """
    Consistent physical radion observables using a SINGLE radion kinetic coefficient k_h_gev2
    across exterior potential, exterior radial-gradient acceleration (metric-normalized AND full
    two-material Eotvos), orbital attenuation, actual 52 um Eot-Wash separation, and exact all-x
    interior uniform-sphere central shifts (heavy nucleus R=7 fm & neutron star R=10 km):
      K_eff = K_H + (3/2) * xi_H^2 * M_Pl_red^2,   m_eff = m_H * sqrt(K_H / K_eff).
    Uses log-space gap attenuation (preserving representable subnormals down to exp(-745)) and
    cancellation-free two-body Eotvos normalization (regular even if 1 - xi_H * q_g / 2 == 0).
    """
    mpl2 = P30_MPL_RED_GEV ** 2
    keff_gev2 = k_h_gev2 + 1.5 * (xi_h ** 2) * mpl2
    meff_gev = (m_h_gev * math.sqrt(k_h_gev2 / keff_gev2)) if m_h_gev > 0.0 else 0.0

    def _ext_observables(radius_m: float, gap_m: float) -> Tuple[float, float, float, float]:
        r_eval = radius_m + gap_m
        x_R = meff_gev * radius_m / P30_HBARC_GEV_M
        x_r = meff_gev * r_eval / P30_HBARC_GEV_M
        x_d = meff_gev * gap_m / P30_HBARC_GEV_M
        pref = (2.0 * beta_m - xi_h) * (mpl2 / keff_gev2)
        if pref == 0.0:
            return 0.0, 0.0, 0.0, 0.0
        sgn = 1.0 if pref > 0.0 else -1.0
        log_q_pot = math.log(abs(pref)) + _log_f_surf_uniform_sphere_exact(x_R) - x_d
        q_pot = (sgn * math.exp(log_q_pot)) if log_q_pot > -745.0 else 0.0
        log_q_grad = log_q_pot + math.log1p(x_r)
        q_grad = (sgn * math.exp(log_q_grad)) if log_q_grad > -745.0 else 0.0

        denom_j_pot = 1.0 - 0.5 * xi_h * q_pot
        denom_j_grad = 1.0 - 0.5 * xi_h * q_grad
        s_pot = (q_pot / denom_j_pot) if denom_j_pot != 0.0 else (math.inf if q_pot != 0.0 else 0.0)
        s_grad = (q_grad / denom_j_grad) if denom_j_grad != 0.0 else (math.inf if q_grad != 0.0 else 0.0)
        eta_metric = abs(delta_qe * beta_alpha * s_grad) if math.isfinite(s_grad) else (math.inf if delta_qe * beta_alpha != 0.0 else 0.0)
        num_full = abs(delta_qe * beta_alpha * q_grad)
        den_full = abs(denom_j_grad + (beta_m + mean_qe * beta_alpha) * q_grad)
        eta_full = (num_full / den_full) if den_full != 0.0 else (math.inf if num_full != 0.0 else 0.0)
        return abs(s_pot), abs(s_grad), eta_metric, eta_full

    sp_0g, sg_0g, eta_m_0g, eta_f_0g = _ext_observables(P30_EOTWASH_RANGE_M, 0.0)
    _, _, _, eta_f_52um = _ext_observables(P30_EOTWASH_RANGE_M, P30_EOTWASH_GAP_M)
    _, _, eta_m_orb, eta_f_orb = _ext_observables(P30_EARTH_RADIUS_M, P30_MICROSCOPE_ALT_M)

    x_alt = meff_gev * P30_MICROSCOPE_ALT_M / P30_HBARC_GEV_M
    log10_orb_supp = (-x_alt / math.log(10.0)) if m_h_gev > 0.0 else 0.0

    def _center_alpha_shift(rho_gev4: float, rad_m: float) -> float:
        rad_inv_gev = rad_m / P30_HBARC_GEV_M
        x_c = meff_gev * rad_inv_gev
        sig_0 = abs(beta_m - 0.5 * xi_h) * rho_gev4 * (rad_inv_gev ** 2) / keff_gev2 * _g_center_over_x2_exact(x_c)
        return float(abs(beta_alpha) * sig_0)

    return {
        "m_h_gev": float(m_h_gev),
        "k_h_over_mpl2": float(k_h_gev2 / mpl2),
        "m_eff_gev": float(meff_gev),
        "abs_sig_over_phi_38p6um_0gap": float(sp_0g),
        "abs_sig_prime_over_phi_prime_38p6um_0gap": float(sg_0g),
        "eta_em_38p6um_0gap_metric": float(eta_m_0g),
        "eta_em_38p6um_0gap_full": float(eta_f_0g),
        "eta_em_52um_gap_full": float(eta_f_52um),
        "eta_em_microscope_orbit_metric": float(eta_m_orb),
        "eta_em_microscope_orbit_full": float(eta_f_orb),
        "log10_microscope_orbit_suppression": float(log10_orb_supp),
        "delta_alpha_over_alpha_nuc_center": _center_alpha_shift(P30_RHO_NUC_GEV4, P30_R_NUC_M),
        "delta_alpha_over_alpha_ns_center": _center_alpha_shift(P30_RHO_NS_GEV4, P30_R_NS_M),
    }


def _compute_p30c_scorecard(p30a: Dict[str, Any], p30b: Dict[str, Any], pt: Dict[str, Dict[str, float]]) -> Dict[str, bool]:
    wl = p30a["wall_1d_3c_bvp"]
    rd = p30a["radial_3d_bending_bvp"]
    dl = p30b["delamination_mustfail_wall"]
    return {
        "kt1_volovik_sigma_equals_lambda_eff": bool(p30a["sympy_bimetallic_identities"]["volovik_tension_collapse_exact"]),
        "kt1_sym_3c_walls_flat_no_moment": bool(
            abs(float(wl["symmetric_pass"]["m_bimet"])) < 1.0e-12
            and float(wl["symmetric_pass"]["r_curl_over_hs_param_cd1"]) == -1.0
        ),
        "kt1_asym_3c_walls_nonzero_shift_inv_moment": bool(
            abs(float(wl["asym_mphi1p25_pressure_balanced_base"]["m_bimet"])) > 0.3
            and float(wl["asym_mphi1p25_pressure_balanced_base"]["m_bimet_shift5_err"]) < 1.0e-12
            and float(wl["asym_mphi2p0_pressure_balanced"]["i2_w0"]) > 0.0
            and float(wl["asym_mphi2p0_pressure_balanced"]["i2_shift5"]) < 0.0
        ),
        "kt1_tensionless_bimetallic_contact_only": bool(
            float(rd["tensionless_bimetallic_contact"]["disjoint_abs_lap_w_r10"]) < 1.0e-18
            and float(rd["sun_hrr_distortion_tensionless_patha"]) < 1.0e-90
        ),
        "kt2_canonical_patha_beats_benchmark_0gap": bool(
            float(pt["path_a_n6_qed_canonical_pass"]["eta_em_38p6um_0gap_full"]) < 1.0e-30
            and float(pt["path_a_n9_ew_canonical_pass"]["eta_em_38p6um_0gap_full"]) < 1.0e-30
            and float(pt["path_a_n6_soft0p1_canonical_pass"]["eta_em_38p6um_0gap_full"]) < 1.0e-30
        ),
        "kt2_canonical_patha_nuc_ns_shift_negligible": bool(
            float(pt["path_a_n6_qed_canonical_pass"]["delta_alpha_over_alpha_nuc_center"]) < 1.0e-70
            and float(pt["path_a_n9_ew_canonical_pass"]["delta_alpha_over_alpha_ns_center"]) < 1.0e-70
        ),
        "kt2_canonical_pathb_also_below_benchmark_0gap": bool(
            float(pt["path_b_10tev_canonical_pass"]["eta_em_38p6um_0gap_full"]) < P30_ETA_TARGET_BENCHMARK
            and float(pt["path_b_10tev_canonical_pass"]["eta_em_52um_gap_full"]) == 0.0
        ),
        "kt2_thick_kh_mh2_pathb_crashes_0gap_suppressed_52um": bool(
            float(pt["path_b_10tev_thick_kh_mh2_stress"]["eta_em_38p6um_0gap_full"]) > 1.0e-4
            and float(pt["path_b_10tev_thick_kh_mh2_stress"]["eta_em_52um_gap_full"]) == 0.0
        ),
        "kt2_massless_radion_crashes_orbit_and_lin_ns": bool(
            float(pt["massless_radion_mustfail"]["eta_em_microscope_orbit_full"]) > 1.0e-4
            and float(pt["massless_radion_mustfail"]["delta_alpha_over_alpha_ns_center"]) > 0.1
        ),
        "kt2_large_stretch_delaminates_slab": bool(
            float(dl["u_perp_at_0p9999_delam"]) > 0.01
            and float(dl["df_coherent_minus_decoupled_0p9999"]) < -1.0e-9
            and float(dl["u_perp_at_0p999995_delam"]) > 2.0e-3
            and float(dl["df_coherent_minus_decoupled_0p999995"]) < -1.0e-11
            and float(dl["u_perp_at_1p0001_delam_mustfail"]) == 0.0
            and float(dl["u_perp_at_1p05_delam_mustfail"]) == 0.0
        ),
    }


def _compute_p30c_radion_and_scorecard(p30a: Dict[str, Any], p30b: Dict[str, Any]) -> Dict[str, Any]:
    # --- 1. Recompute Probe 27 Bulk-Subtracted xi_H Directly at N_lay = 6, 7, 9, 10, 32 ---
    xih_base = _eval_bulk_sub_xih_set(P30_LDOM_PH_BASE, P30_NSL_BASE, P30_LDOM_F_BASE, P30_NF_BASE)
    xih_fine = _eval_bulk_sub_xih_set(P30_LDOM_PH_BASE, P30_NSL_FINE, P30_LDOM_F_BASE, P30_NF_FINE)
    n_sl_w = int(round(P30_NSL_BASE * (P30_LDOM_PH_WIDE / P30_LDOM_PH_BASE)))
    n_f_w = int(round(P30_NF_BASE * (P30_LDOM_F_WIDE / P30_LDOM_F_BASE)))
    xih_wide = _eval_bulk_sub_xih_set(P30_LDOM_PH_WIDE, n_sl_w, P30_LDOM_F_WIDE, n_f_w)

    n6_grid_conv = abs(xih_base[6]["xiH_joint"] - xih_fine[6]["xiH_joint"]) / abs(xih_base[6]["xiH_joint"])
    n6_box_conv = abs(xih_base[6]["xiH_joint"] - xih_wide[6]["xiH_joint"]) / abs(xih_base[6]["xiH_joint"])
    n9_grid_conv = abs(xih_base[9]["xiH_joint"] - xih_fine[9]["xiH_joint"]) / abs(xih_base[9]["xiH_joint"])
    n9_box_conv = abs(xih_base[9]["xiH_joint"] - xih_wide[9]["xiH_joint"]) / abs(xih_base[9]["xiH_joint"])

    # --- 2. Live 3D Yukawa Uniform-Sphere BVP Calibration ---
    bvp_yuk = _solve_3d_yukawa_sphere_bvp(m_h=2.0, r_src=1.0, r_max=20.0, n_grid=2000)

    # --- 3. Consistent Physical Charge-WEP & Dense-Matter Screening Table ---
    dqe_dd = float(p30b["composition_wep_benchmarks"]["delta_qe_dd_full_ti_pt"])
    mqe_dd = float(p30b["composition_wep_benchmarks"]["mean_qe_dd_full_ti_pt"])
    ba_n6 = float(p30b["path_a_anisotropic_mf_slab"]["qed_N6"]["beta_alpha_tadpole"])
    ba_n9 = float(p30b["path_a_anisotropic_mf_slab"]["ew_N9"]["beta_alpha_tadpole"])
    ba_pb = float(p30b["path_b_continuum_3c"]["beta_alpha_flat_qed"])

    bm_joint = -1.0
    mpl2 = P30_MPL_RED_GEV ** 2
    phys_table = {
        "path_a_n6_qed_canonical_pass": _physical_radion_metrics(
            bm_joint, xih_base[6]["xiH_joint"], ba_n6, P30_LAM_GRAIN_GEV / 6.0, mpl2, dqe_dd, mqe_dd,
        ),
        "path_a_n6_soft0p1_canonical_pass": _physical_radion_metrics(
            bm_joint, xih_base[6]["xiH_joint"], ba_n6, 0.1 * P30_LAM_GRAIN_GEV / 6.0, mpl2, dqe_dd, mqe_dd,
        ),
        "path_a_n9_ew_canonical_pass": _physical_radion_metrics(
            bm_joint, xih_base[9]["xiH_joint"], ba_n9, P30_LAM_GRAIN_GEV / 9.0, mpl2, dqe_dd, mqe_dd,
        ),
        "path_b_10tev_canonical_pass": _physical_radion_metrics(
            bm_joint, P30_PATHB_XIH_JOINT_10TEV, ba_pb, P30_PATHB_INV_H0_GEV, mpl2, dqe_dd, mqe_dd,
        ),
        "path_b_10tev_thick_kh_mh2_stress": _physical_radion_metrics(
            bm_joint, P30_PATHB_XIH_JOINT_10TEV, ba_pb, P30_PATHB_INV_H0_GEV, P30_PATHB_INV_H0_GEV ** 2, dqe_dd, mqe_dd,
        ),
        "massless_radion_mustfail": _physical_radion_metrics(
            bm_joint, xih_base[6]["xiH_joint"], ba_n6, 0.0, mpl2, dqe_dd, mqe_dd,
        ),
    }
    scorecard = _compute_p30c_scorecard(p30a, p30b, phys_table)

    return {
        "bulk_subtracted_xih_scan": {f"N_{nl}": xih_base[nl] for nl in P30_NLAY_SCAN_P30C},
        "xih_convergence": {
            "n6_joint_grid_conv_rel": float(n6_grid_conv),
            "n6_joint_box_conv_rel": float(n6_box_conv),
            "n9_joint_grid_conv_rel": float(n9_grid_conv),
            "n9_joint_box_conv_rel": float(n9_box_conv),
        },
        "yukawa_sphere_bvp_calibration": bvp_yuk,
        "physical_screening_table": phys_table,
        "kt1_kt2_scorecard": scorecard,
    }


def _check_p30c(c: Dict[str, Any], p30a: Dict[str, Any], p30b: Dict[str, Any]) -> bool:
    exp_top = {
        "bulk_subtracted_xih_scan", "xih_convergence", "yukawa_sphere_bvp_calibration",
        "physical_screening_table", "kt1_kt2_scorecard", "passed",
    }
    if not isinstance(c, dict) or set(c.keys()) != exp_top:
        return False
    xs, xc, yb, pt, sc = (
        c["bulk_subtracted_xih_scan"], c["xih_convergence"], c["yukawa_sphere_bvp_calibration"],
        c["physical_screening_table"], c["kt1_kt2_scorecard"],
    )
    if not all(isinstance(x, dict) for x in (xs, xc, yb, pt, sc)):
        return False

    ref_b = _eval_bulk_sub_xih_set(P30_LDOM_PH_BASE, P30_NSL_BASE, P30_LDOM_F_BASE, P30_NF_BASE)
    ref_f = _eval_bulk_sub_xih_set(P30_LDOM_PH_BASE, P30_NSL_FINE, P30_LDOM_F_BASE, P30_NF_FINE)
    n_sl_w = int(round(P30_NSL_BASE * (P30_LDOM_PH_WIDE / P30_LDOM_PH_BASE)))
    n_f_w = int(round(P30_NF_BASE * (P30_LDOM_F_WIDE / P30_LDOM_F_BASE)))
    ref_w = _eval_bulk_sub_xih_set(P30_LDOM_PH_WIDE, n_sl_w, P30_LDOM_F_WIDE, n_f_w)

    if set(xs.keys()) != {f"N_{nl}" for nl in P30_NLAY_SCAN_P30C}:
        return False
    exp_xrow = {"n_lay", "lam_code", "dc_ph_sub", "dc_f1_sub", "c_tot_1c", "xiH_joint", "xiH_sep"}
    for nl in P30_NLAY_SCAN_P30C:
        row = xs[f"N_{nl}"]
        ref = ref_b[nl]
        if not isinstance(row, dict) or set(row.keys()) != exp_xrow:
            return False
        if not (type(row["n_lay"]) is int and row["n_lay"] == nl):
            return False
        for fk in exp_xrow:
            if fk == "n_lay":
                continue
            rt = 1.0e-5 if fk == "xiH_sep" else (1.0e-7 if fk == "xiH_joint" else 1.0e-9)
            if not _close_rel(row[fk], ref[fk], rt):
                return False
    if not (_in_range(xs["N_32"]["xiH_joint"], -0.070, -0.062)
            and _in_range(xs["N_32"]["xiH_sep"], -4.0e-5, -3.3e-5)
            and _in_range(xs["N_6"]["xiH_joint"], 0.010, 0.025)
            and _in_range(xs["N_9"]["xiH_joint"], 0.010, 0.025)):
        return False

    exp_xc = {"n6_joint_grid_conv_rel", "n6_joint_box_conv_rel", "n9_joint_grid_conv_rel", "n9_joint_box_conv_rel"}
    if set(xc.keys()) != exp_xc:
        return False
    c6g_e = abs(ref_b[6]["xiH_joint"] - ref_f[6]["xiH_joint"]) / abs(ref_b[6]["xiH_joint"])
    c6b_e = abs(ref_b[6]["xiH_joint"] - ref_w[6]["xiH_joint"]) / abs(ref_b[6]["xiH_joint"])
    c9g_e = abs(ref_b[9]["xiH_joint"] - ref_f[9]["xiH_joint"]) / abs(ref_b[9]["xiH_joint"])
    c9b_e = abs(ref_b[9]["xiH_joint"] - ref_w[9]["xiH_joint"]) / abs(ref_b[9]["xiH_joint"])
    if not (_match_diag_strict(xc["n6_joint_grid_conv_rel"], c6g_e, 1.0e-2, 1.0e-3)
            and _match_diag_strict(xc["n6_joint_box_conv_rel"], c6b_e, 1.0e-2, 1.0e-3)
            and _match_diag_strict(xc["n9_joint_grid_conv_rel"], c9g_e, 1.0e-2, 1.0e-3)
            and _match_diag_strict(xc["n9_joint_box_conv_rel"], c9b_e, 1.0e-2, 1.0e-3)):
        return False

    exp_yb = {
        "sig_center_num", "sig_center_an", "sig_center_rel_err",
        "sig_surf_num", "sig_surf_an", "sig_surf_rel_err",
        "dsig_dr_surf_num", "dsig_dr_surf_an", "dsig_dr_surf_rel_err",
        "sig_ext3_num", "sig_ext3_an", "sig_ext3_rel_err",
        "f_surf_x1_exact_check",
    }
    if set(yb.keys()) != exp_yb or not all(_is_finite_real(yb[k]) for k in exp_yb):
        return False
    yb_e = _solve_3d_yukawa_sphere_bvp(2.0, 1.0, 20.0, 2000)
    for fk in (
        "sig_center_num", "sig_center_an", "sig_surf_num", "sig_surf_an",
        "dsig_dr_surf_num", "dsig_dr_surf_an", "sig_ext3_num", "sig_ext3_an",
    ):
        if not _close_rel(yb[fk], yb_e[fk], 1.0e-9):
            return False
    # Direct self-consistency checks of relative errors against recorded num/an values!
    for num_k, an_k, err_k in (
        ("sig_center_num", "sig_center_an", "sig_center_rel_err"),
        ("sig_surf_num", "sig_surf_an", "sig_surf_rel_err"),
        ("dsig_dr_surf_num", "dsig_dr_surf_an", "dsig_dr_surf_rel_err"),
        ("sig_ext3_num", "sig_ext3_an", "sig_ext3_rel_err"),
    ):
        r_self = abs(float(yb[num_k]) - float(yb[an_k])) / abs(float(yb[an_k]))
        if abs(float(yb[err_k]) - r_self) > 1.0e-12 * max(1.0, r_self):
            return False
        if not _match_diag_strict(yb[err_k], yb_e[err_k], 5.0e-4, 1.0e-4):
            return False
    if not _close_rel(yb["f_surf_x1_exact_check"], 3.0 * math.exp(-2.0), 1.0e-12):
        return False

    exp_pt = {
        "path_a_n6_qed_canonical_pass", "path_a_n6_soft0p1_canonical_pass", "path_a_n9_ew_canonical_pass",
        "path_b_10tev_canonical_pass", "path_b_10tev_thick_kh_mh2_stress", "massless_radion_mustfail",
    }
    if set(pt.keys()) != exp_pt:
        return False
    dqe = float(p30b["composition_wep_benchmarks"]["delta_qe_dd_full_ti_pt"])
    mqe = float(p30b["composition_wep_benchmarks"]["mean_qe_dd_full_ti_pt"])
    ba_n6 = float(p30b["path_a_anisotropic_mf_slab"]["qed_N6"]["beta_alpha_tadpole"])
    ba_n9 = float(p30b["path_a_anisotropic_mf_slab"]["ew_N9"]["beta_alpha_tadpole"])
    ba_pb = float(p30b["path_b_continuum_3c"]["beta_alpha_flat_qed"])
    mpl2 = P30_MPL_RED_GEV ** 2
    refs_pt = {
        "path_a_n6_qed_canonical_pass": _physical_radion_metrics(-1.0, float(xs["N_6"]["xiH_joint"]), ba_n6, P30_LAM_GRAIN_GEV / 6.0, mpl2, dqe, mqe),
        "path_a_n6_soft0p1_canonical_pass": _physical_radion_metrics(-1.0, float(xs["N_6"]["xiH_joint"]), ba_n6, 0.1 * P30_LAM_GRAIN_GEV / 6.0, mpl2, dqe, mqe),
        "path_a_n9_ew_canonical_pass": _physical_radion_metrics(-1.0, float(xs["N_9"]["xiH_joint"]), ba_n9, P30_LAM_GRAIN_GEV / 9.0, mpl2, dqe, mqe),
        "path_b_10tev_canonical_pass": _physical_radion_metrics(-1.0, P30_PATHB_XIH_JOINT_10TEV, ba_pb, P30_PATHB_INV_H0_GEV, mpl2, dqe, mqe),
        "path_b_10tev_thick_kh_mh2_stress": _physical_radion_metrics(-1.0, P30_PATHB_XIH_JOINT_10TEV, ba_pb, P30_PATHB_INV_H0_GEV, P30_PATHB_INV_H0_GEV ** 2, dqe, mqe),
        "massless_radion_mustfail": _physical_radion_metrics(-1.0, float(xs["N_6"]["xiH_joint"]), ba_n6, 0.0, mpl2, dqe, mqe),
    }
    exp_prow = {
        "m_h_gev", "k_h_over_mpl2", "m_eff_gev",
        "abs_sig_over_phi_38p6um_0gap", "abs_sig_prime_over_phi_prime_38p6um_0gap",
        "eta_em_38p6um_0gap_metric", "eta_em_38p6um_0gap_full", "eta_em_52um_gap_full",
        "eta_em_microscope_orbit_metric", "eta_em_microscope_orbit_full",
        "log10_microscope_orbit_suppression",
        "delta_alpha_over_alpha_nuc_center", "delta_alpha_over_alpha_ns_center",
    }
    for pk, ref in refs_pt.items():
        row = pt[pk]
        if not isinstance(row, dict) or set(row.keys()) != exp_prow:
            return False
        if not all(_is_finite_real(row[k]) for k in exp_prow):
            return False
        for fk in exp_prow:
            if not _close_rel(row[fk], ref[fk], 1.0e-9):
                return False

    sc_ref = _compute_p30c_scorecard(p30a, p30b, pt)
    if set(sc.keys()) != set(sc_ref.keys()):
        return False
    if not all(_is_bool(sc[k], True) and sc_ref[k] is True for k in sc_ref):
        return False
    return True


def run_p30c(p30a: Dict[str, Any], p30b: Dict[str, Any]) -> Dict[str, Any]:
    res = _compute_p30c_radion_and_scorecard(p30a, p30b)
    res["passed"] = False
    res["passed"] = _check_p30c(res, p30a, p30b)
    return res


# =============================================================================
# SHARED OFFLINE VALIDATOR & RECORD EVALUATION
# =============================================================================

def validate_results(p30a: Dict[str, Any], p30b: Dict[str, Any], p30c: Dict[str, Any]) -> bool:
    if not _check_p30a(p30a):
        return False
    if not _check_p30b(p30b):
        return False
    if not _check_p30c(p30c, p30a, p30b):
        return False
    if not (_is_bool(p30a.get("passed"), True) and _is_bool(p30b.get("passed"), True) and _is_bool(p30c.get("passed"), True)):
        return False
    return True


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    exp_rec = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if not isinstance(record, dict) or set(record.keys()) != exp_rec:
        return False
    if record.get("probe_version") != PROBE_VERSION:
        return False
    sha = record.get("script_sha256")
    if not (isinstance(sha, str) and re.fullmatch(r"[0-9a-f]{64}", sha) is not None and sha == compute_script_sha256()):
        return False
    elapsed = record.get("elapsed_seconds")
    if not (_is_finite_real(elapsed) and float(elapsed) >= 0.0):
        return False
    if not (type(record.get("warnings_count")) is int and record["warnings_count"] == 0):
        return False
    if not _is_bool(record.get("all_modules_executed_ok"), True):
        return False
    if not (type(record.get("n_passed")) is int and record["n_passed"] == 3):
        return False
    if not (type(record.get("n_total")) is int and record["n_total"] == 3):
        return False
    if not _is_bool(record.get("run_valid"), True):
        return False
    mods = record.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P30A", "P30B", "P30C"}:
        return False
    return validate_results(mods["P30A"], mods["P30B"], mods["P30C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a, b, c = record["modules"]["P30A"], record["modules"]["P30B"], record["modules"]["P30C"]
    wl, rd = a["wall_1d_3c_bvp"], a["radial_3d_bending_bvp"]
    rg, pb, pa, dl, mc = (
        b["rg_jacobian_and_locked_crystal"], b["path_b_continuum_3c"],
        b["path_a_anisotropic_mf_slab"], b["delamination_mustfail_wall"],
        b["composition_wep_benchmarks"],
    )
    xs, xc, yb, pt = (
        c["bulk_subtracted_xih_scan"], c["xih_convergence"],
        c["yukawa_sphere_bvp_calibration"], c["physical_screening_table"],
    )

    lines: List[str] = [
        "=== PROBE 30 (STAGE 3, MYSTERY #3 PART 3 — KT-1 Q3 & KT-2 Q4, v3): BIMETALLIC BENDING W(x) & ELECTRIC-CHARGE WEP ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: conditional worldvolume EFT, 1D-w 3C monopole BVP, 3D-r bending BVP, inhomogeneous 1D-w U(1) MF stretching, 2L QED RG, & Probe 27 Geo-3 bulk-subtracted trace at N=6..10 (BOTH K_H=M_Pl^2 canonical & K_H=m_H^2 thick-brane). Open: microscopic bending modulus D_eff, radion stiffness/gap, nonlinear stellar response, KT-3 5D MC embedded m_gamma=0 & helicity modulus, KT-4 SU(2)xU(1)/SU(3), KT-5 dynamical Volovik q, & KT-6 link origin/G/0PN free fall.",
        "",
        f"[P30A] PASS={a['passed']} | KT-1 Bimetallic Bending (SymPy 5/5={all(a['sympy_bimetallic_identities'].values())}: Volovik Sigma_mech==Lam_eff, shift-inv M & I2/Carter-Gregory, local K_* vs free S^3, k^4/k^4 contact): Sym 3C wall M_bimet={wl['symmetric_pass']['m_bimet']:+.1e} (defect={wl['symmetric_pass']['bvp_max_resid_offknot']:.2e}) vs P-bal m_phi=1.25x M_bimet={wl['asym_mphi1p25_pressure_balanced_base']['m_bimet']:+.4f} (shift_err={wl['asym_mphi1p25_pressure_balanced_base']['m_bimet_shift5_err']:.1e}, param c_D=1 R_*={wl['asym_mphi1p25_pressure_balanced_base']['r_curl_over_hs_param_cd1']:.2f}*Hs) & 2.0x I2(0->5)={wl['asym_mphi2p0_pressure_balanced']['i2_w0']:+.2f}->{wl['asym_mphi2p0_pressure_balanced']['i2_shift5']:+.2f} | Alg unbal dP={wl['unbalanced_pressure_delta_p_algebraic_mustfail']:+.4f}",
        f"  3D-r Static Bending BVP: Tensioned bimet PASS slope={rd['tensioned_bimetallic_pass']['tail_slope_10_20']:.2f} (W20={rd['tensioned_bimetallic_pass']['w_r20']:.2e}) | Tensionless bimet CONTACT slope={rd['tensionless_bimetallic_contact']['tail_slope_10_20']:.5f} (|lapW(10)|={rd['tensionless_bimetallic_contact']['disjoint_abs_lap_w_r10']:.2e}, Sun (W')^2={rd['sun_hrr_distortion_tensionless_patha']:.2e}) | Normal-push MUST-FAIL slope={rd['tensioned_normal_push_mustfail']['tail_slope_10_20']:.5f} (1/r fifth force!)",
        "",
        f"[P30B] PASS={b['passed']} | KT-2 Electric-Charge WEP beta_alpha (SymPy={b['sympy_beta_alpha_exact']}): Path B 10TeV QED (J_10T={rg['d_inva_ir_over_duv_2l_10tev']:.6f}) flat={pb['beta_alpha_flat_qed']:+.5f} / sharp-3H={pb['beta_alpha_sharp3h_qed']:+.5f} | Path A MF aniso slab: N=6 QED obs={pa['qed_N6']['beta_alpha_tadpole']:+.5f} / self-IR={pa['qed_N6']['beta_alpha_tadpole_self_ir']:+.5f} (dln={pa['qed_N6']['dln_tad_dsig']:.3f}, fd={pa['qed_N6_fd_conv_rel']:.1e}), N=9 EW={pa['ew_N9']['beta_alpha_tadpole']:+.5f} | Locked crystal RG-only={rg['beta_alpha_rg_only_2l_lamg']:+.5f}",
        f"  Delamination MUST-FAIL (N=6): sig_delam={dl['sig_delam_exact_n6']:.6f} (0.95x u_t={dl['u_perp_at_0p95_delam']:.4f}, 0.9999x u_t={dl['u_perp_at_0p9999_delam']:.6f}, 0.999995x u_t={dl['u_perp_at_0p999995_delam']:.6f} dF={dl['df_coherent_minus_decoupled_0p999995']:.2e} -> 1.0001x/1.05x u_t={dl['u_perp_at_1p0001_delam_mustfail']:.1f}/{dl['u_perp_at_1p05_delam_mustfail']:.1f}) | DD Eq69 Ti-Pt dQ_e={mc['delta_qe_dd_full_ti_pt']:.5e} (Coul={mc['delta_f_coulomb_ti_pt']:.5e}) -> req |s'/P'| < ({mc['max_sig_prime_over_phi_prime_patha_n6']:.2e} N6, {mc['max_sig_prime_over_phi_prime_patha_n9']:.2e} N9, {mc['max_sig_prime_over_phi_prime_rg_only']:.2e} RG)",
        "",
        f"[P30C] PASS={c['passed']} | KT-2 Probe 27 Geo-3 xi_H at N=(6,7,9,10) vs Calib N=32: xiH_joint=({xs['N_6']['xiH_joint']:+.5f}, {xs['N_7']['xiH_joint']:+.5f}, {xs['N_9']['xiH_joint']:+.5f}, {xs['N_10']['xiH_joint']:+.5f}) vs N=32 ({xs['N_32']['xiH_joint']:+.5f}, sep={xs['N_32']['xiH_sep']:+.3e}) [N6 joint conv g={xc['n6_joint_grid_conv_rel']:.1e}, b={xc['n6_joint_box_conv_rel']:.1e}; Yukawa err surf={yb['sig_surf_rel_err']:.1e}, grad={yb['dsig_dr_surf_rel_err']:.1e}]",
        f"  Screening (full Eotvos grad): Canonical K_H=M_Pl^2 -> Path A N=6 0-gap eta={pt['path_a_n6_qed_canonical_pass']['eta_em_38p6um_0gap_full']:.2e} (0.1x={pt['path_a_n6_soft0p1_canonical_pass']['eta_em_38p6um_0gap_full']:.2e}, N=9={pt['path_a_n9_ew_canonical_pass']['eta_em_38p6um_0gap_full']:.2e}; nuc/NS={pt['path_a_n6_qed_canonical_pass']['delta_alpha_over_alpha_nuc_center']:.2e}/{pt['path_a_n6_qed_canonical_pass']['delta_alpha_over_alpha_ns_center']:.2e}) & Path B 10TeV 0-gap eta={pt['path_b_10tev_canonical_pass']['eta_em_38p6um_0gap_full']:.2e} (nuc/NS={pt['path_b_10tev_canonical_pass']['delta_alpha_over_alpha_nuc_center']:.2e}/{pt['path_b_10tev_canonical_pass']['delta_alpha_over_alpha_ns_center']:.2e}) | Thick K_H=m_H^2 Path B 0-gap eta={pt['path_b_10tev_thick_kh_mh2_stress']['eta_em_38p6um_0gap_full']:.2e} (52um={pt['path_b_10tev_thick_kh_mh2_stress']['eta_em_52um_gap_full']:.1e}) | Massless MUST-FAIL orbit eta={pt['massless_radion_mustfail']['eta_em_microscope_orbit_full']:.2e} & lin-NS |da/a|={pt['massless_radion_mustfail']['delta_alpha_over_alpha_ns_center']:.2f}!",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p30a = run_p30a()
        p30b = run_p30b()
        p30c = run_p30c(p30a, p30b)
        valid_modules = bool(validate_results(p30a, p30b, p30c))
        elapsed = time.perf_counter() - t0
        n_passed = sum(1 for m in (p30a, p30b, p30c) if m.get("passed") is True)
        record: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": compute_script_sha256(),
            "elapsed_seconds": float(elapsed),
            "warnings_count": int(len(caught_warnings)),
            "all_modules_executed_ok": True,
            "n_passed": int(n_passed),
            "n_total": 3,
            "run_valid": False,
            "modules": {
                "P30A": p30a,
                "P30B": p30b,
                "P30C": p30c,
            },
        }
        record["run_valid"] = bool(valid_modules and len(caught_warnings) == 0)
        if not evaluate_record_valid(record):
            record["run_valid"] = False
        if len(caught_warnings) != record["warnings_count"]:
            record["warnings_count"] = int(len(caught_warnings))
            record["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    summary = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
