#!/usr/bin/env python3
"""
Probe 39 (Stage 3, Central-Hub Seams 1 & 4 — probe39_v3):
5D Coleman-Weinberg Boson-Fermion Slab Condensate (Replacing Separate phi^6)
and Seam 4 Lorentzian / Ensemble / Single-Field No-Go Tests vs Positive-Tension 5D CW Slab.

Investigates how Islands #1/#6 (5D fermions), #3 (Volovik q / 4D CC cancellation),
#4 (locked ~6-layer slab), and #5 (5D confined bosons) interlock at Seams 1 & 4:

  P39A — Seam 1 Part 1 (5D NJL Convexity No-Go, Fermion-Loop c_HD < 0 Theorem, &
                         5D Boson-Fermion Coleman-Weinberg Double-Kink Slab):
    1. Raw SymPy proofs (5/5):
       - Exact 5D regulated fermion-loop proper-time integrals I_{3/2}, I_{5/2}, I_{7/2}
         closed forms via erfc(sqrt(x)) and exact derivative chain I'_p = -I_{p-1} =>
         d^2(I_{7/2})/dx^2 = +I_{3/2}(x) > 0 (STRICT CONVEXITY in x = sigma^2).
       - Pure-Fermion 5D NJL Convexity No-Go: V(x) = a2 x + a4 x^2 + C_F (I_{7/2}(x)-2/5)
         with ANY repulsive a4 >= 0 has V''(x) > 0 everywhere -> at most 1 positive
         extremum (2-vacuum double well only; NEVER a 3-vacuum Z_2 slab).
       - Fermion-Loop c_HD < 0 Theorem (exact Feynman == Duhamel in d=3, plus continuum
         d=4, 5 expansions): unitary 1-loop fermions have strictly NEGATIVE p^4
         coefficient c_HD^{ferm} < 0 by Kallen-Lehmann concavity, proving that loop alone
         cannot generate Probe 36's +c_HD (Box_5 phi)^2 term.
       - Finite-mu Lorentz-Breaking Control: mu bar{psi} gamma^0 psi transforms as the
         0-component of a 4-vector (cosh(eta_b) boost violation, MUST-FAIL).
       - Exact Boson-Fermion 5D Coleman-Weinberg Triple-Well curvature flip: adding a 5D
         boson loop -C_B I_{7/2}(y^2 x) (strictly concave) yields an exact 4D-Lorentz-
         invariant, bounded-below (a4 > 0), Z_2-symmetric unlifted 3-vacuum potential
         V_CW(0) = V_CW(+-sigma_b) = 0 with zero separate phi^6 scalar.
    2. Live numerical verification:
       - Pure-fermion 5D NJL scan confirms 0 triple-well solutions (MUST-FAIL).
       - Exact unlifted (eps = 0) 3-vacuum potential verified, plus exact tridiagonal
         Newton BVP (Neumann outer BC) on the lifted 6-layer fitted slab (eps* fitted to
         energy-density centroid H_c = 6.0; independent microscopic origin of eps* open)
         across 3 grids (n_half = 301/401/601, L = 20) + wide box (n_half = 481, L = 24).
       - Exact matching Neumann fluctuation Hessian (symmetric generalized tridiagonal
         W^{-1/2} A_Neum W^{-1/2}, cross-checked against Dirichlet BC on ev0/ev1): exact
         Z_2 reflection symmetry (continuum M_bimet = 0), ev0 -> 0 at O(dw^4), gapped
         breathing mode ev1 > 0, canonical eigenvector phases (<u0, s'> > 0, <u1, w s'> > 0),
         exact Probe 36 energy-density centroid modulus K_H_centroid = (d ln H_c/da)^(-2)
         (analytic vs FD cross-check; distinct from projected dilation c1^2), and forced
         static matched-pressure benchmark relaxation D_relax < 0 yielding crossover
         k_cross_forced_matched_static = sqrt(sigma_tot / |D_relax|) > Lam_g (noting that
         choosing P' = sigma_0' makes the relaxation source vanish, while the canonical
         2-derivative scalar kinetic term supplies the ghost-sign check).
       - Live Geo-3 Dirac fermion trapping on the ACTUAL 5D CW double-kink profile:
         (a) Even Z_2 Yukawa M(w) = M_b*(1 - 2*(sigma/sigma_b)^2) via direct SVD on the
             periodic spectral grid (zero seam sign-change; n_f = 121 vs 161) traps a light
             +-w L/R chiral bilayer pair;
         (b) Odd linear Yukawa control M(w) = M_b*(sigma/sigma_b) via direct SVD on a
             doubler-free staggered open-BC (n_f - 1) x n_f operator (L = 20 vs L = 30)
             confirms a single center-localized chiral L zero mode and a gapped R-sector.

  P39B — Seam 1 Part 2 (5D Bulk-Subtracted Induced Gravity & WEP Radion Screening
                         Calibrated to Exact 6-Layer Lam_reg * H_c = 6 on the 5D CW Slab):
    1. Exact Probe 27 resting-5D-bulk-subtracted Krein excess trace on the ACTUAL 5D CW
       slab's Geo-3 Dirac tower, evaluated at BOTH:
       - Exact 6-layer Probe 30 regulator calibration lam_ref = 1.0 (Lam_reg * H_c = 6.0):
         primary dc_f > 0 and canonical breathing-mode xi_H along sigma_0 +- a*u_1 with
         full Planck denominator (16 + dc_f);
       - Probe 27 UV regulator comparison lam_ref = 4.0 (Lam_reg * H_c = 24.0): recorded
         explicitly alongside uniform fixed-M_b dilation for direct cross-preparation check.
    2. Evaluates Probe 30's exact uniform-sphere WEP screening (matching Probe 30's exact
       nuclear/NS parameters rho_nuc = 2.3e17 kg/m^3, R_nuc = 7 fm, rho_NS = 1.0e18 kg/m^3,
       R_NS = 10 km, pinned 17-digit Probe 30 constants, and exact zero-source guard) across
       the 4-decade wall-tension bracket using canonical K_H_centroid in TWO explicit tables:
       (a) CW breathing-mode (K_H_cent, m_H_cw, 6-layer xi_H; BOTH beta_m = -1 and Probe 30
           3C EM beta_alpha explicitly labeled as external/proxy inputs);
       (b) Probe 30 full-sector proxy screening (K_H_cent, m_H_cw, P30 xi_H, beta_m = -1,
           and P30 beta_alpha);
       each paired with its own massless radion MUST-FAIL control and zero-source control.

  P39C — Seam 4 (Lorentzian 5D 4-Form Ghost, Sign-Flip Ensemble Split, Coupled Planar Eq,
                 Scoped Top-5-Form / Single-Field Ostrogradsky Tests, & 7-Row Hub Matrix):
    1. Raw SymPy proofs (9/9):
       - Static curved-5D 4-form invariant, static bent-cylinder quadratic expansion,
         general 3D bend decomposition, sharp-slab static D_Volovik(k), corrected static
         Volovik potential V_vol(q) = (1/2)(q-1)^2 (fixing Probe 36 R3 High #2 algebra),
         and COMPLETE flat-Cartesian-to-cylindrical pullback of BOTH F and b = mu dW
         (dW ^ dX = J ds ^ dw => Om_cyl - J * Om_ref == 0 identically!).
       - [KILL 1 — 5D Lorentzian 4-Form Ghost & Sign-Flip Ensemble Split]: Perturbing the
         physical transverse polarization A_{123}(t, w) = q0*t + a(t, w) gives
         q^2 = (q0 + dot{a})^2 - (a')^2. For S_4^{(-)} = -int sqrt(-g) Z eps(q),
         L_2^{(-)} = -(1/2) Z eps''(q0) dot{a}^2 + (1/2) Z (eps'/q0) (a')^2 has a
         propagating Lorentzian ghost whenever eps'' > 0 (chemical term linear -> zero
         Hessian). Reversing the sign S_4^{(+)} = +int sqrt(-g) Z eps(q) restores a healthy
         kinetic sign, BUT flips tangential energy density positive rho_tang^{(+)} =
         +Z*(q0^2 - 1)/2 > 0 (defeating tension cancellation at q0 > 1!). Both curved
         static ensembles of S_4^{(+)} are explicitly derived: fixed-mu grand potential
         gives negative curvature coeff -(1/2) Z q0^2 eps'' w^2 K^2, while fixed-coordinate-f
         Hamiltonian J Z (q eps' - eps) gives positive +(1/2) Z q0^2 w^2 K^2.
       - [KILL 2 — Minimal Non-Propagating 5D Top 5-Form at Fixed Q]: F_{0123w} = Q*J is
         ghost-free, but Omega_5 = J*(eps(Q) - mu*Q) is strictly linear in J = 1 - K*w on
         a cylinder => d^2 Omega_5 / dK^2 == 0 identically (scoped to minimal fixed-Q form).
       - [KILL 3 — Local Unconstrained Single-Field Tensionless-Brane Ostrogradsky Check]:
         For local unconstrained single-field 4D-Lorentz-invariant brane actions L(h, dh, d^2h)
         at sigma_eff = 0, acceleration Hessian d^2 L / d(ddot{h})^2 = -D_eff != 0 yields
         an Ostrogradsky instability (coupled/degenerate/constrained actions lie outside).
    2. Coupled planar equilibrium analysis (weighted vs unweighted):
       - Weighted ensemble (b = mu Z(sigma) dw): V_eff(0) - V_eff(sigma_b) < 0 forbids the
         planar kink from crossing sigma = 0 by the first integral.
       - Unweighted minimal source (b = mu dw): solves the fixed-q0 profile equation and
         reports BOTH auxiliary scalar-functional (H_c, sigma) AND coupled S_4^{(-)}
         stress-energy T_{00} = rho_aux - Z q0 eps'(q0) (sigma, H_c), while still suffering
         the Lorentzian A_{123} ghost.
    3. Static curved-5D 4-form BVP preserved strictly as a static-sector diagnostic (holding
       its own static 3D torque diagnostic and arithmetic -I_2 sensitivity; NOT R3 closure).
    4. Sole conditional survivor among the 7 tested rows (`PositiveTension_5D_CW_Slab_NeedsBulkCC`,
       `VIABLE_HUB_CONDITIONAL`): canonical 2-derivative positive-tension 5D CW slab
       (continuum M_bimet = 0 by exact Z_2 reflection symmetry; forced static benchmark
       k_cross > Lam_g), leaving 5D bulk-gravity / AdS_5 RS-style tension matching OPEN.

Scope & Open Boundaries (explicitly tracked):
  - 5D CW potential uses a 1-loop effective fermion + boson loop (non-perturbative 5D RG /
    lattice confirmation and microscopic origin of eps* remain open);
  - WEP screening uses explicit inputs beta_m = -1 and Probe 30 3C EM beta_alpha proxy
    (deriving coupled matter & EM breathing couplings on the CW slab remains open);
  - Positive-tension 5D CW slab requires 5D bulk gravity / AdS_5 RS-style tension-CC
    matching (and coupled curved-volume pressure-moment derivation for Probe 36 R3 High #1);
  - Seam 2+3 findings (Probe 38), KT-4 weak/strong structure, microscopic SO(3,1) LC
    selection, and Open Pillar Q remain explicitly tracked.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import pathlib
import time
import warnings
from typing import Any, Dict, Iterable, List, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe39_3d_stage3_hub_seam14_5d_cw_slab_and_volovik_deff_results.json"
STDOUT_OUT = RESULTS_DIR / "probe39_3d_stage3_hub_seam14_5d_cw_slab_and_volovik_deff_stdout.txt"
PROBE_VERSION = "probe39_v3"

# Pinned Probe 30 physical constants (exact match to probe30_v3 / probe36_v3)
P39_MPL_RED_GEV = 2.435e18
P39_LAM_G_OVER_MPL = math.sqrt(6.0) * math.pi  # 7.695298980971184 (Probe 30 bare-grain reference scale)
P39_LAM_G_GEV = P39_LAM_G_OVER_MPL * P39_MPL_RED_GEV
P39_HBARC_GEV_M = 1.973269804e-16
P39_KG_M3_TO_GEV4 = 5.609588603e26 * (P39_HBARC_GEV_M ** 3)
P39_RHO_NUC_KG_M3 = 2.3e17
P39_RHO_NS_KG_M3 = 1.0e18
P39_RHO_NUC_GEV4 = P39_RHO_NUC_KG_M3 * P39_KG_M3_TO_GEV4
P39_RHO_NS_GEV4 = P39_RHO_NS_KG_M3 * P39_KG_M3_TO_GEV4
P39_R_NUC_M = 7.0e-15   # Probe 30 exact heavy nucleus radius (Pt-195 / Pb-208)
P39_R_NS_M = 1.0e4      # Probe 30 exact canonical 10 km neutron star radius
P39_EOTWASH_RANGE_M = 38.6e-6
P39_EOTWASH_GAP_M = 52.0e-6
P39_EARTH_RADIUS_M = 6.371e6
P39_MICROSCOPE_ALT_M = 7.10e5
P39_HUBBLE_RADIUS_M = 4.4e26
P39_P30_N6_XIH_JOINT = 0.016059574430501065       # Exact 17-digit pinned Probe 30 value
P39_P30_N6_BETA_ALPHA_SELF = -0.5237071137725481  # Exact 17-digit pinned Probe 30 value
P39_BETA_M_INPUT = -1.0                           # Stated geometric matter-coupling input (not yet derived on CW breathing mode)
P39_ETA_MICROSCOPE_BOUND = 1.5e-15
P39_N_TARGET = 6.0

# 5D Coleman-Weinberg Boson-Fermion triple-well benchmark parameters (zero phi^6)
CW_CF = 1.0
CW_CB = 0.2
CW_Y = 3.0
CW_XB = 0.4  # sigma_b = sqrt(0.4)
CW_L_BASE = 20.0
CW_L_WIDE = 24.0
CW_L_OPEN_WIDE = 30.0
CW_DIRAC_MB = 2.0
CW_KREIN_LAM_6LAYER = 1.0  # Exact Lam_reg * H_c = 6.0 calibration matching Probe 30
CW_KREIN_LAM_P27_UV = 4.0  # Probe 27 UV regulator comparison (Lam_reg * H_c = 24.0)

# Expected exact identities AND per-gate evidence in P39C matrix
P39C_GATE_KEYS = (
    "G1_TripleWell_NoPhi6",
    "G2_4DLor_Z2_Geo3",
    "G3_Krein_G_And_WEP",
    "G4_Lorentzian_GhostFree_Bending",
    "G5_CoupledEq_And_CC_Path",
)
P39C_EXPECTED_VIABLE = frozenset({"PositiveTension_5D_CW_Slab_NeedsBulkCC"})
P39C_EXPECTED_KILLED = frozenset({
    "Kill_PureFermion_5D_NJL_ConvexNoGo",
    "Kill_FiniteMu_LorentzBreaking_Drop",
    "Kill_5D_Volovik4F_Ghost_And_CoupledEq",
    "Kill_5D_SignFlipped_4F_NoTensionCancel",
    "Kill_5D_Top5Form_ZeroDeff_AtZeroTens",
    "Kill_4DLor_TensionlessBrane_Ostrogradsky",
})
P39C_EXPECTED_GATES: Dict[str, Dict[str, str]] = {
    "PositiveTension_5D_CW_Slab_NeedsBulkCC": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "CONDITIONAL_PASS",
        "G4_Lorentzian_GhostFree_Bending": "PASS",
        "G5_CoupledEq_And_CC_Path": "CONDITIONAL_PASS",
    },
    "Kill_PureFermion_5D_NJL_ConvexNoGo": {
        "G1_TripleWell_NoPhi6": "FAIL",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "UNTESTED_PREEMPTED",
        "G4_Lorentzian_GhostFree_Bending": "FAIL",
        "G5_CoupledEq_And_CC_Path": "INAPPLICABLE",
    },
    "Kill_FiniteMu_LorentzBreaking_Drop": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "FAIL",
        "G3_Krein_G_And_WEP": "UNTESTED_PREEMPTED",
        "G4_Lorentzian_GhostFree_Bending": "UNTESTED_PREEMPTED",
        "G5_CoupledEq_And_CC_Path": "INAPPLICABLE",
    },
    "Kill_5D_Volovik4F_Ghost_And_CoupledEq": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "CONDITIONAL_PASS",
        "G4_Lorentzian_GhostFree_Bending": "FAIL",
        "G5_CoupledEq_And_CC_Path": "FAIL",
    },
    "Kill_5D_SignFlipped_4F_NoTensionCancel": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "CONDITIONAL_PASS",
        "G4_Lorentzian_GhostFree_Bending": "CONDITIONAL_PASS",
        "G5_CoupledEq_And_CC_Path": "FAIL",
    },
    "Kill_5D_Top5Form_ZeroDeff_AtZeroTens": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "CONDITIONAL_PASS",
        "G4_Lorentzian_GhostFree_Bending": "FAIL",
        "G5_CoupledEq_And_CC_Path": "CONDITIONAL_PASS",
    },
    "Kill_4DLor_TensionlessBrane_Ostrogradsky": {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "CONDITIONAL_PASS",
        "G4_Lorentzian_GhostFree_Bending": "FAIL",
        "G5_CoupledEq_And_CC_Path": "FAIL",
    },
}
P39C_ALLOWED_CELLS = frozenset({"PASS", "CONDITIONAL_PASS", "FAIL", "INAPPLICABLE", "UNTESTED_PREEMPTED"})
P39C_ALLOWED_STATUSES = frozenset({
    "VIABLE_HUB_EFT",
    "VIABLE_HUB_CONDITIONAL",
    "KILLED_SCOPED",
    "UNRESOLVED_PREEMPTED",
})
HEX_CHARS = frozenset("0123456789abcdef")

# Explicit diagnostic leaf tiers (NEVER includes physical observables or derived torque ratios!)
NONNEG_ROUNDOFF_ZERO_LEAF_NAMES = frozenset({
    "bare_wall_fredholm_orth_abs",
    "ev0_neum_vs_dir_abs_diff",
    "ev1_neum_vs_dir_abs_diff",
})
NONNEG_EPS_FLOOR_LEAF_NAMES = frozenset({
    "newton_du_max",
    "ode_resid",
    "bare_wall_bent_resid",
    "lr_susy_max_diff",
    "mL0",
    "bvp_resid",
    "bvp_max_resid",
})
SIGNED_ROUNDOFF_ZERO_LEAF_NAMES = frozenset({
    "V_at_0",
    "V_at_sb",
    "m_bimet_exact",
    "ev0_zero_mode",
    "odd_w_mean_L",
    "odd_w_mean_R",
})
DERIVED_FROM_MBIMET_LEAF_NAMES = frozenset({
    "numerical_z2_asymmetry_M_over_H0_sigma",
    "static_4form_H0_M_over_3D",
})
DIAGNOSTIC_CONV_LEAF_NAMES = frozenset({
    "k_h_centroid_fd_rel",
    "ev1_grid_conv_rel_401_601",
    "ev1_box_conv_rel_L20_L24",
    "kh_cent_grid_conv_rel_401_601",
    "kh_cent_box_conv_rel_L20_L24",
    "even_m1_grid_conv_rel",
    "even_sep_grid_conv_rel",
    "odd_mR0_box_conv_rel",
    "grid_conv_rel",
    "box_conv_rel",
    "breathing_step_conv_rel",
    "D_grid_conv_rel_401_601",
    "D_box_conv_rel_L20_L24",
})


# =============================================================================
# SHARED UTILITIES & GUARDS
# =============================================================================

def compute_script_sha256(path: pathlib.Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
    return math.isfinite(fv)


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_rel(val: Any, ref: float, rtol: float = 1.0e-9, atol: float = 1.0e-12) -> bool:
    return _is_finite_real(val) and abs(float(val) - ref) <= atol + rtol * abs(ref)


def _close_strict_ratio(val: Any, ref: float, rtol: float = 1.0e-12) -> bool:
    """Exact-zero branch when ref == 0.0, otherwise pure scale-relative match (ZERO atol!)."""
    if not _is_finite_real(val):
        return False
    fv = float(val)
    if ref == 0.0:
        return fv == 0.0
    if (fv > 0.0) != (ref > 0.0):
        return False
    return abs(fv - ref) <= rtol * abs(ref)


def _has_exact_keys(obj: Any, keys: Iterable[str]) -> bool:
    return type(obj) is dict and set(obj.keys()) == set(keys)


def _trapz_uniform(y: np.ndarray, dw: float) -> float:
    return float(dw * (float(np.sum(y)) - 0.5 * (float(y[0]) + float(y[-1]))))


def _check_all_leaves_typed_finite(obj: Any, max_depth: int = 24) -> bool:
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth or cur is None:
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


def _i_half_int(x: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact closed-form 5D proper-time integrals I_{3/2}(x), I_{5/2}(x), I_{7/2}(x) via erfc(sqrt(x))."""
    arr = np.maximum(np.asarray(x, dtype=np.float64), 0.0)
    sx = np.sqrt(arr)
    ex = np.exp(-arr)
    xI12 = math.sqrt(math.pi) * sx * spsp.erfc(sx)
    I32 = 2.0 * (ex - xI12)
    I52 = (2.0 / 3.0) * (ex - arr * I32)
    I72 = (2.0 / 5.0) * (ex - arr * I52)
    return I32, I52, I72


@functools.lru_cache(maxsize=None)
def _cw_triple_well_coeffs(
    c_f: float = CW_CF, c_b: float = CW_CB, y: float = CW_Y, xb: float = CW_XB
) -> Tuple[float, float, float]:
    """Derive exact unlifted triple-well (a2, a4, sigma_b) enforcing V(0) = V(+-sigma_b) = 0 and V'(sigma_b) = 0."""
    _, i52f, i72f = _i_half_int(xb)
    _, i52b, i72b = _i_half_int(y * y * xb)
    rhs1 = -(c_f * (float(i72f) - 0.4) - c_b * (float(i72b) - 0.4))
    rhs2 = c_f * float(i52f) - c_b * (y * y) * float(i52b)
    a4 = float((rhs2 * xb - rhs1) / (xb * xb))
    a2 = float(rhs2 - 2.0 * a4 * xb)
    return a2, a4, math.sqrt(xb)


def _V_cw(s: np.ndarray, eps: float = 0.0) -> np.ndarray:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    _, _, f7 = _i_half_int(x)
    _, _, b7 = _i_half_int((CW_Y ** 2) * x)
    return a2 * x + a4 * (x * x) + CW_CF * (f7 - 0.4) - CW_CB * (b7 - 0.4) + eps * ((1.0 - x / CW_XB) ** 2)


def _dV_cw(s: np.ndarray, eps: float = 0.0) -> np.ndarray:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    _, f5, _ = _i_half_int(x)
    _, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    return 2.0 * s * dVdx


def _d2V_cw(s: np.ndarray, eps: float = 0.0) -> np.ndarray:
    a2, a4, _ = _cw_triple_well_coeffs()
    x = s * s
    f3, f5, _ = _i_half_int(x)
    b3, b5, _ = _i_half_int((CW_Y ** 2) * x)
    dVdx = a2 + 2.0 * a4 * x - CW_CF * f5 + CW_CB * (CW_Y ** 2) * b5 - (2.0 * eps / CW_XB) * (1.0 - x / CW_XB)
    d2Vdx2 = 2.0 * a4 + CW_CF * f3 - CW_CB * (CW_Y ** 4) * b3 + 2.0 * eps / (CW_XB * CW_XB)
    return 2.0 * dVdx + 4.0 * x * d2Vdx2


@functools.lru_cache(maxsize=None)
def _solve_p26_njl_vcond(n_chi: int) -> Tuple[float, float]:
    """Recompute Probe 26 NJL v* and condensation depth V_cond_depth for wall-tension bracket."""
    v_s = float(spo.brentq(lambda v: float(n_chi) * float(spsp.expn(2, v * v)) - 8.0, 1.0e-5, 3.0, xtol=1.0e-15))
    v0 = float(n_chi) * 0.5 / (8.0 * (math.pi ** 2))
    vs = (v_s * v_s) / (math.pi ** 2) + float(n_chi) * float(spsp.expn(3, v_s * v_s)) / (8.0 * (math.pi ** 2))
    return v_s, float(v0 - vs)


def _energy_centroid_half(w_pos: np.ndarray, sf_full: np.ndarray, dw: float, eps: float, n_half: int) -> float:
    """Exact Probe 36 energy-density centroid H_c = 2 * int_0^L w * rho(w) dw / int_0^L rho(w) dw."""
    dsf = np.gradient(sf_full, dw, edge_order=2)
    rho = 0.5 * (dsf ** 2) + _V_cw(sf_full, eps)
    rho_pos = rho[n_half - 1:]
    sig_pos = _trapz_uniform(rho_pos, dw)
    return float(2.0 * _trapz_uniform(w_pos * rho_pos, dw) / max(sig_pos, 1.0e-30))


def _solve_cw_bvp_full(eps: float, l_dom: float, n_half: int, with_eigs: bool = True) -> Dict[str, Any]:
    """
    Exact tridiagonal Newton BVP on [0, l_dom] with s(0)=0, s'(l_dom)=0 (centered ghost), mirrored to [-l_dom, l_dom].
    Uses the EXACT matching symmetric Neumann fluctuation Hessian W^{-1/2} A_Neum W^{-1/2} (with Dirichlet cross-check),
    Probe 36's energy-density centroid H_c, and canonical breathing-mode modulus K_H_centroid = (d ln H_c/da)^(-2).
    """
    _, _, sb = _cw_triple_well_coeffs()
    w = np.linspace(0.0, l_dom, n_half, dtype=np.float64)
    dw = float(w[1] - w[0])
    ih2 = 1.0 / (dw * dw)
    s = sb * 0.5 * (1.0 + np.tanh((w - 3.0) * 0.9))
    s[0] = 0.0
    n_int = n_half - 1
    n_iters = 0
    du_max = 1.0
    ode_res = 1.0
    for it in range(1, 50):
        n_iters = it
        s_m = s[:-1]
        s_c = s[1:]
        s_p = np.empty_like(s_c)
        s_p[:-1] = s[2:]
        s_p[-1] = s[-2]
        R = -(s_p - 2.0 * s_c + s_m) * ih2 + _dV_cw(s_c, eps)
        ode_res = float(np.max(np.abs(R)))
        if ode_res < 1.0e-11 and du_max < 1.0e-13:
            break
        ab = np.zeros((3, n_int), dtype=np.float64)
        ab[1, :] = 2.0 * ih2 + _d2V_cw(s_c, eps)
        ab[0, 1:] = -ih2
        ab[2, :-1] = -ih2
        ab[2, -2] = -2.0 * ih2
        ds = sla.solve_banded((1, 1), ab, -R)
        du_max = float(np.max(np.abs(ds)))
        s[1:] += ds
    # Post-update residual
    s_m = s[:-1]
    s_c = s[1:]
    s_p = np.empty_like(s_c)
    s_p[:-1] = s[2:]
    s_p[-1] = s[-2]
    ode_res = float(np.max(np.abs(-(s_p - 2.0 * s_c + s_m) * ih2 + _dV_cw(s_c, eps))))

    wf = np.concatenate([-w[:0:-1], w])
    sf = np.concatenate([-s[:0:-1], s])
    dsf = np.gradient(sf, dw, edge_order=2)
    e_kin = 0.5 * (dsf ** 2)
    e_pot = _V_cw(sf, eps)
    rho = e_kin + e_pot
    sig_kin = _trapz_uniform(e_kin, dw)
    sig_pot = _trapz_uniform(e_pot, dw)
    sig_tot = float(sig_kin + sig_pot)
    virial_rel = float(abs(sig_kin - sig_pot) / max(sig_tot, 1.0e-30))
    w_pos = wf[n_half - 1:]
    rho_pos = rho[n_half - 1:]
    sig_pos = _trapz_uniform(rho_pos, dw)
    h_cent = float(2.0 * _trapz_uniform(w_pos * rho_pos, dw) / max(sig_pos, 1.0e-30))
    m_bimet = _trapz_uniform(wf * rho, dw)
    i2_wall = _trapz_uniform((wf ** 2) * rho, dw)
    kh_scale = _trapz_uniform((wf * dsf) ** 2, dw)

    out: Dict[str, Any] = {
        "l_dom": float(l_dom),
        "n_half": int(n_half),
        "eps": float(eps),
        "newton_iters": int(n_iters),
        "newton_du_max": float(du_max),
        "ode_resid": float(ode_res),
        "h_centroid": float(h_cent),
        "sigma_tot": float(sig_tot),
        "virial_rel_err": float(virial_rel),
        "m_bimet_exact": float(m_bimet),
        "i2_wall_moment": float(i2_wall),
        "k_h_scale_i2": float(kh_scale),
        "tail_sb_err": float(abs(float(s[-1]) - sb)),
    }
    if with_eigs:
        V2 = _d2V_cw(sf, eps)
        n_full = len(wf)
        # Exact matching Neumann finite-box Hessian: A_Neum u = ev * W u with W = diag(0.5, 1, ..., 1, 0.5)
        wt = np.ones(n_full, dtype=np.float64)
        wt[0] = 0.5
        wt[-1] = 0.5
        inv_sw = 1.0 / np.sqrt(wt)
        main_A = wt * V2
        main_A[:-1] += ih2
        main_A[1:] += ih2
        off_A = -np.ones(n_full - 1, dtype=np.float64) * ih2
        main_N = main_A * (inv_sw ** 2)
        off_N = off_A * inv_sw[:-1] * inv_sw[1:]
        evs, vecs = sla.eigh_tridiagonal(main_N, off_N, select="i", select_range=(0, 3))

        # Dirichlet cross-check on the two lowest localized modes
        evs_dir = sla.eigvalsh_tridiagonal(2.0 * ih2 + V2[1:-1], -np.ones(n_full - 3, dtype=np.float64) * ih2, select="i", select_range=(0, 1))
        ev0_dir_diff = float(abs(float(evs[0]) - float(evs_dir[0])))
        ev1_dir_diff = float(abs(float(evs[1]) - float(evs_dir[1])))

        # Canonicalize eigenvector phases (<u0, s'>_W > 0, <u1, w s'>_W > 0)
        u0_full = inv_sw * vecs[:, 0]
        u1_full = inv_sw * vecs[:, 1]
        u0_full /= math.sqrt(_trapz_uniform(u0_full * u0_full, dw))
        u1_full /= math.sqrt(_trapz_uniform(u1_full * u1_full, dw))
        if _trapz_uniform(u0_full * dsf, dw) < 0.0:
            u0_full = -u0_full
        if _trapz_uniform(u1_full * wf * dsf, dw) < 0.0:
            u1_full = -u1_full

        u0_overlap = float(abs(_trapz_uniform(u0_full * dsf, dw)) / math.sqrt(_trapz_uniform(dsf * dsf, dw)))
        c1_proj = _trapz_uniform(u1_full * wf * dsf, dw)
        kh_projected_dilation = float(c1_proj * c1_proj)

        # Exact Probe 36 centroid-normalized radion kinetic modulus K_H_centroid = (d ln H_c / da)^(-2)
        u1p = np.gradient(u1_full, dw, edge_order=2)
        drho_da = dsf * u1p + _dV_cw(sf, eps) * u1_full
        drho_pos = drho_da[n_half - 1:]
        dh_da_an = (2.0 * _trapz_uniform(w_pos * drho_pos, dw) - h_cent * _trapz_uniform(drho_pos, dw)) / sig_pos
        kh_centroid = float((h_cent / dh_da_an) ** 2)
        da_fd = 1.0e-5
        hc_p = _energy_centroid_half(w_pos, sf + da_fd * u1_full, dw, eps, n_half)
        hc_m = _energy_centroid_half(w_pos, sf - da_fd * u1_full, dw, eps, n_half)
        dh_da_fd = (hc_p - hc_m) / (2.0 * da_fd)
        kh_centroid_fd = float((h_cent / dh_da_fd) ** 2)
        kh_centroid_fd_rel = float(abs(kh_centroid - kh_centroid_fd) / abs(kh_centroid))

        # Forced static matched-pressure benchmark relaxation D_relax^{wall} on exact same Neumann operator A_Neum:
        # Imposed P'(sigma) = alpha * (1 - (sigma/sb)^2) * sigma_0' orthogonal to u0 (note P'=sigma_0' gives zero source!)
        f_m = 1.0 - (sf / sb) ** 2
        alpha_m = float(np.sum(wt * (dsf ** 2)) / np.sum(wt * f_m * (dsf ** 2)))
        rhs_b = dsf - alpha_m * f_m * dsf
        fred_orth = float(np.sum(wt * u0_full * rhs_b) * dw)
        rhs_p = rhs_b - fred_orth * u0_full
        ab_l = np.zeros((3, n_full), dtype=np.float64)
        ab_l[1, :] = main_A + 1.0e-12 * wt
        ab_l[0, 1:] = off_A
        ab_l[2, :-1] = off_A
        chi1 = sla.solve_banded((1, 1), ab_l, wt * rhs_p)
        chi1 -= float(np.sum(wt * u0_full * chi1) * dw) * u0_full
        A_chi1 = main_A * chi1
        A_chi1[:-1] += off_A * chi1[1:]
        A_chi1[1:] += off_A * chi1[:-1]
        bent_res = float(np.max(np.abs((A_chi1 - wt * rhs_p) / wt)))
        d_relax_wall = float(-np.sum(wt * chi1 * rhs_p) * dw)
        k_cross = float(math.sqrt(sig_tot / abs(d_relax_wall)))

        out.update({
            "fluctuation_bc": "matching_neumann_hessian",
            "ev0_zero_mode": float(evs[0]),
            "ev1_breathing": float(evs[1]),
            "ev2_shape": float(evs[2]),
            "ev3_higher": float(evs[3]),
            "ev0_neum_vs_dir_abs_diff": ev0_dir_diff,
            "ev1_neum_vs_dir_abs_diff": ev1_dir_diff,
            "u0_phip_overlap": float(u0_overlap),
            "k_h_centroid": float(kh_centroid),
            "k_h_centroid_fd_rel": float(kh_centroid_fd_rel),
            "k_h_projected_dilation": float(kh_projected_dilation),
            "bare_wall_matched_alpha": float(alpha_m),
            "bare_wall_fredholm_orth_abs": float(abs(fred_orth)),
            "bare_wall_bent_resid": float(bent_res),
            "bare_wall_d_relax_neg": float(d_relax_wall),
            "k_cross_forced_matched_static_lam_g": float(k_cross),
        })
        out["_arrays"] = {"w": wf, "s": sf, "ds": dsf, "u1": u1_full, "dw": dw, "n_half": n_half}
    return out


# =============================================================================
# MODULE P39A: SEAM 1 PART 1 — 5D NJL NO-GO, c_HD<0, & 5D CW TRIPLE-WELL SLAB
# =============================================================================

def _p39a_sympy_proofs() -> Dict[str, bool]:
    x, z, m, eta_b = sp.symbols("x z m eta_b", positive=True)
    # 1. Exact closed-form 5D proper-time integrals I_{3/2}, I_{5/2}, I_{7/2} & strict convexity d^2(I_{7/2})/dx^2 = +I_{3/2} > 0
    I32 = 2 * (sp.exp(-x) - sp.sqrt(sp.pi * x) * sp.erfc(sp.sqrt(x)))
    I52 = sp.Rational(2, 3) * (sp.exp(-x) - x * I32)
    I72 = sp.Rational(2, 5) * (sp.exp(-x) - x * I52)
    dI72 = sp.simplify(sp.diff(I72, x) + I52)
    d2I72 = sp.simplify(sp.diff(I72, x, 2) - I32)
    i72_at_0 = sp.limit(I72, x, 0, "+")
    i52_at_0 = sp.limit(I52, x, 0, "+")
    i32_at_0 = sp.limit(I32, x, 0, "+")
    convex_exact = bool(
        dI72 == 0 and d2I72 == 0 and i72_at_0 == sp.Rational(2, 5)
        and i52_at_0 == sp.Rational(2, 3) and i32_at_0 == 2
    )

    # 2. Pure-fermion 5D NJL (4f + repulsive 8f, a4 >= 0) strict convexity no-go
    a2, a4, CF, CB, y = sp.symbols("a2 a4 CF CB y", positive=True)
    V_njl = a2 * x + a4 * x ** 2 + CF * (I72 - sp.Rational(2, 5))
    V_njl_pp = sp.simplify(sp.diff(V_njl, x, 2) - (2 * a4 + CF * I32))
    nogo_exact = bool(V_njl_pp == 0)

    # 3. Fermion-loop c_HD < 0 Kallen-Lehmann concavity theorem (exact Feynman == Duhamel in d=3, plus d=4, 5)
    u_x = sp.Symbol("u_x", real=True)
    Delta = m ** 2 + u_x * (1 - u_x) * z
    feyn_3 = sp.integrate(
        sp.series(4 * sp.sqrt(sp.pi) * (3 * sp.sqrt(Delta) + Delta / sp.sqrt(Delta)) / ((4 * sp.pi) ** sp.Rational(3, 2)), z, 0, 3).removeO(),
        (u_x, 0, 1),
    )
    duham_3 = sp.integrate(
        sp.series((8 * sp.sqrt(sp.pi) * m + 2 * (4 * m ** 2 + z) * sp.sqrt(sp.pi / Delta)) / ((4 * sp.pi) ** sp.Rational(3, 2)), z, 0, 3).removeO(),
        (u_x, 0, 1),
    )
    c4_d3 = sp.Poly(sp.expand(duham_3), z).coeff_monomial(z ** 2)
    duham_4 = sp.integrate(
        sp.series(2 * (4 * m ** 2 + z) * (-sp.log(Delta)) / (16 * sp.pi ** 2), z, 0, 3).removeO(),
        (u_x, 0, 1),
    )
    c4_d4 = sp.Poly(sp.expand(duham_4), z).coeff_monomial(z ** 2)
    duham_5 = sp.integrate(
        sp.series(2 * (4 * m ** 2 + z) * (-2 * sp.sqrt(sp.pi) * sp.sqrt(Delta)) / ((4 * sp.pi) ** sp.Rational(5, 2)), z, 0, 3).removeO(),
        (u_x, 0, 1),
    )
    c4_d5 = sp.Poly(sp.expand(duham_5), z).coeff_monomial(z ** 2)
    chd_neg_exact = bool(
        sp.simplify(feyn_3 - duham_3) == 0
        and sp.simplify(c4_d3 + 1 / (120 * sp.pi * m ** 3)) == 0
        and sp.simplify(c4_d4 + 1 / (80 * sp.pi ** 2 * m ** 2)) == 0
        and sp.simplify(c4_d5 + 1 / (120 * sp.pi ** 2 * m)) == 0
    )

    # 4. Boson-fermion 5D CW triple-well curvature sign flip: V_CW''(x) = 2*a4 + C_F*I32(x) - C_B*y^4*I32(y^2*x)
    I72_b = I72.subs(x, y ** 2 * x)
    I32_b = I32.subs(x, y ** 2 * x)
    V_cw_sym = a2 * x + a4 * x ** 2 + CF * (I72 - sp.Rational(2, 5)) - CB * (I72_b - sp.Rational(2, 5))
    cw_curv_exact = bool(sp.simplify(sp.diff(V_cw_sym, x, 2) - (2 * a4 + CF * I32 - CB * (y ** 4) * I32_b)) == 0)

    # 5. Finite-mu Lorentz boost violation: u_mu = (mu, 0, 0, 0) boosts to (mu cosh(eta), -mu sinh(eta), 0, 0)
    mu_s = sp.Symbol("mu_s", positive=True)
    Lambda_b = sp.Matrix([[sp.cosh(eta_b), -sp.sinh(eta_b)], [-sp.sinh(eta_b), sp.cosh(eta_b)]])
    u_rest = sp.Matrix([mu_s, 0])
    u_boost = Lambda_b * u_rest
    finite_mu_lv_exact = bool(
        sp.simplify(u_boost[0] - mu_s * sp.cosh(eta_b)) == 0
        and sp.simplify(u_boost[1] + mu_s * sp.sinh(eta_b)) == 0
    )

    return {
        "i_half_int_closed_form_and_convex_exact": convex_exact,
        "pure_fermion_5d_njl_convex_nogo_exact": nogo_exact,
        "fermion_loop_c_hd_negative_d345_exact": chd_neg_exact,
        "boson_fermion_cw_curvature_flip_exact": cw_curv_exact,
        "finite_mu_lorentz_violation_exact": finite_mu_lv_exact,
    }


def _solve_geo3_dirac_even_periodic(
    w_wall: np.ndarray, s_wall: np.ndarray, sb: float, l_dom: float, n_f: int
) -> Dict[str, Any]:
    """
    Direct SVD on periodic spectral Dirac operator for EVEN Z_2 Yukawa M(w) = M_b*(1 - 2*(sigma/sigma_b)^2).
    Because M(-L/2) = M(+L/2) = -M_b has the SAME sign at both ends, periodic BC introduces zero seam sign-change.
    """
    w_f = -0.5 * l_dom + (np.arange(n_f, dtype=np.float64) + 0.5) * (l_dom / float(n_f))
    dw = l_dom / float(n_f)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_f, d=dw)
    F_mat = np.fft.fft(np.eye(n_f, dtype=np.complex128), axis=0) / math.sqrt(float(n_f))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    s_i = np.interp(w_f, w_wall, s_wall)
    Mw = CW_DIRAC_MB * (1.0 - 2.0 * ((s_i / sb) ** 2))
    A_op = Dw + np.diag(Mw)
    U_svd, sv, Vh_svd = sla.svd(A_op, full_matrices=True)
    evL = sla.eigvalsh(A_op.T @ A_op)
    evR = sla.eigvalsh(A_op @ A_op.T)
    lr_diff = float(np.max(np.abs(evL - evR)))
    m2 = (sv[::-1]) ** 2
    vL0 = Vh_svd[-1, :]
    vR0 = U_svd[:, -1]
    wL = float(np.sum(w_f * (vL0 ** 2)))
    wR = float(np.sum(w_f * (vR0 ** 2)))
    return {
        "n_f": int(n_f),
        "l_dom": float(l_dom),
        "lr_susy_max_diff": lr_diff,
        "m0_bilayer": float(sv[-1]),
        "m1_gap": float(sv[-2]),
        "w_mean_L": wL,
        "w_mean_R": wR,
        "chiral_face_sep": float(abs(wR - wL)),
        "_m2": m2,
    }


def _solve_odd_linear_dirac_open_staggered(
    w_wall: np.ndarray, s_wall: np.ndarray, sb: float, l_dom: float, n_f: int
) -> Dict[str, Any]:
    """
    Doubler-free staggered open-BC Dirac operator A in R^{(n_f-1) x n_f} for odd linear Yukawa
    M(w) = M_b*(sigma(w)/sigma_b) (M -> +-M_b at +-infty), solved via direct SVD.
    """
    w_L = np.linspace(-0.5 * l_dom, 0.5 * l_dom, n_f, dtype=np.float64)
    dw = float(w_L[1] - w_L[0])
    w_R = 0.5 * (w_L[:-1] + w_L[1:])
    s_m = np.interp(w_R, w_wall, s_wall)
    M_m = CW_DIRAC_MB * (s_m / sb)
    A = np.zeros((n_f - 1, n_f), dtype=np.float64)
    idx = np.arange(n_f - 1)
    A[idx, idx] = -1.0 / dw + 0.5 * M_m
    A[idx, idx + 1] = 1.0 / dw + 0.5 * M_m
    U_svd, sv, Vh_svd = sla.svd(A, full_matrices=True)
    vL0 = Vh_svd[-1, :]
    vR0 = U_svd[:, -1]
    mL0_val = float(np.linalg.norm(A @ vL0))
    m_gap = float(sv[-1])
    pL0 = vL0 ** 2
    pR0 = vR0 ** 2
    cL0 = float(np.sum(pL0[np.abs(w_L) < 4.0]))
    eL0 = float(np.sum(pL0[np.abs(w_L) > 8.0]))
    return {
        "n_f": int(n_f),
        "l_dom": float(l_dom),
        "mL0": mL0_val,
        "mL1": m_gap,
        "mR0_gapped": m_gap,
        "odd_w_mean_L": float(np.sum(w_L * pL0)),
        "odd_w_mean_R": float(np.sum(w_R * pR0)),
        "center_prob_L_lt4": cL0,
        "edge_prob_L_gt8": eL0,
        "single_chiral_L_mode_verified": bool(
            mL0_val < 1.0e-12
            and m_gap > 0.5
            and cL0 > 0.99
            and eL0 < 1.0e-8
        ),
    }


def _run_p39a() -> Dict[str, Any]:
    sym = _p39a_sympy_proofs()
    a2, a4, sb = _cw_triple_well_coeffs()

    xs_scan = np.linspace(0.0, 5.0, 201, dtype=np.float64)
    i32_sc, _, _ = _i_half_int(xs_scan)
    pure_ferm_min_d2v = float(np.min(CW_CF * i32_sc))
    pure_ferm_mustfail = {
        "min_d2V_dx2_on_0_to_5_a4_0": pure_ferm_min_d2v,
        "strictly_convex_no_triple_well": bool(pure_ferm_min_d2v > 0.0),
    }

    ss_b = np.linspace(0.0, sb, 201, dtype=np.float64)
    v_barrier_max = float(np.max(_V_cw(ss_b, 0.0)))
    v_at_0 = float(_V_cw(np.array([0.0]), 0.0)[0])
    v_at_sb = float(_V_cw(np.array([sb]), 0.0)[0])
    m_in_sq_unlifted = float(_d2V_cw(np.array([0.0]), 0.0)[0])
    m_bulk_sq_unlifted = float(_d2V_cw(np.array([sb]), 0.0)[0])

    eps_star = float(spo.brentq(
        lambda e: _solve_cw_bvp_full(e, CW_L_BASE, 301, with_eigs=False)["h_centroid"] - P39_N_TARGET,
        1.0e-5, 1.0e-2, xtol=1.0e-12,
    ))
    v_at_0_lifted = float(_V_cw(np.array([0.0]), eps_star)[0])
    m_in_sq_lifted = float(_d2V_cw(np.array([0.0]), eps_star)[0])
    b_301 = _solve_cw_bvp_full(eps_star, CW_L_BASE, 301, with_eigs=True)
    b_401 = _solve_cw_bvp_full(eps_star, CW_L_BASE, 401, with_eigs=True)
    b_601 = _solve_cw_bvp_full(eps_star, CW_L_BASE, 601, with_eigs=True)
    b_L24 = _solve_cw_bvp_full(eps_star, CW_L_WIDE, 481, with_eigs=True)

    arr_601 = b_601.pop("_arrays")
    arr_401 = b_401.pop("_arrays")
    arr_L24 = b_L24.pop("_arrays")
    b_301.pop("_arrays")

    d_even_121 = _solve_geo3_dirac_even_periodic(arr_601["w"], arr_601["s"], sb, CW_L_BASE, 121)
    d_even_161 = _solve_geo3_dirac_even_periodic(arr_601["w"], arr_601["s"], sb, CW_L_BASE, 161)
    d_odd_161 = _solve_odd_linear_dirac_open_staggered(arr_601["w"], arr_601["s"], sb, CW_L_BASE, 161)
    d_odd_241 = _solve_odd_linear_dirac_open_staggered(arr_601["w"], arr_601["s"], sb, CW_L_OPEN_WIDE, 241)
    m2_even_121 = d_even_121.pop("_m2")
    m2_even_161 = d_even_161.pop("_m2")

    return {
        "sympy": sym,
        "pure_fermion_njl_nogo_mustfail": pure_ferm_mustfail,
        "cw_triple_well_potential": {
            "C_F": CW_CF, "C_B": CW_CB, "y_boson": CW_Y, "x_b": CW_XB,
            "sigma_b": sb, "a2_pos": a2, "a4_pos": a4,
            "V_at_0": v_at_0, "V_at_sb": v_at_sb, "V_barrier_max": v_barrier_max,
            "m_in_sq_unlifted": m_in_sq_unlifted, "m_bulk_sq_unlifted": m_bulk_sq_unlifted,
            "eps_star_h6_fitted": eps_star,
            "V_at_0_lifted": v_at_0_lifted,
            "m_in_sq_lifted": m_in_sq_lifted,
            "preparation_note": "Unlifted eps=0 has exact 3-vacuum degeneracy; finite-width H_c=6 slab uses lifted tilt eps* fitted to H_c=6 (microscopic origin of eps* open).",
        },
        "cw_double_kink_bvp": {
            "n301_L20": b_301, "n401_L20": b_401, "n601_L20": b_601, "n481_L24": b_L24,
            "ev0_grid_ratio_301_over_601": float(abs(b_301["ev0_zero_mode"]) / max(abs(b_601["ev0_zero_mode"]), 1.0e-30)),
            "ev1_grid_conv_rel_401_601": float(abs(b_401["ev1_breathing"] - b_601["ev1_breathing"]) / abs(b_601["ev1_breathing"])),
            "ev1_box_conv_rel_L20_L24": float(abs(b_401["ev1_breathing"] - b_L24["ev1_breathing"]) / abs(b_L24["ev1_breathing"])),
            "kh_cent_grid_conv_rel_401_601": float(abs(b_401["k_h_centroid"] - b_601["k_h_centroid"]) / abs(b_601["k_h_centroid"])),
            "kh_cent_box_conv_rel_L20_L24": float(abs(b_401["k_h_centroid"] - b_L24["k_h_centroid"]) / abs(b_L24["k_h_centroid"])),
        },
        "geo3_dirac_on_cw_slab": {
            "even_yukawa_bilayer_n121": d_even_121,
            "even_yukawa_bilayer_n161": d_even_161,
            "even_m1_grid_conv_rel": float(abs(d_even_121["m1_gap"] - d_even_161["m1_gap"]) / abs(d_even_161["m1_gap"])),
            "even_sep_grid_conv_rel": float(abs(d_even_121["chiral_face_sep"] - d_even_161["chiral_face_sep"]) / abs(d_even_161["chiral_face_sep"])),
            "odd_linear_open_staggered_n161_L20": d_odd_161,
            "odd_linear_open_staggered_n241_L30": d_odd_241,
            "odd_mR0_box_conv_rel": float(abs(d_odd_161["mR0_gapped"] - d_odd_241["mR0_gapped"]) / abs(d_odd_241["mR0_gapped"])),
        },
        "_cache": {
            "sb": sb, "eps_star": eps_star,
            "b_401": b_401, "b_601": b_601, "b_L24": b_L24,
            "arr_401": arr_401, "arr_601": arr_601, "arr_L24": arr_L24,
            "m2_even_121": m2_even_121, "m2_even_161": m2_even_161,
        },
    }


# =============================================================================
# MODULE P39B: SEAM 1 PART 2 — KREIN INDUCED GRAVITY & WEP SCREENING ON 5D CW SLAB
# =============================================================================

def _dd_qe_full_eq69(z_num: int, a_num: int) -> float:
    zf, af = float(z_num), float(a_num)
    return 1.0e-4 * (-1.4 + 8.2 * (zf / af) + 7.7 * (zf * (zf - 1.0)) / (af ** (4.0 / 3.0)))


def _log_f_surf(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x < 0.25:
        s, term = 0.0, 1.0
        for m in range(19):
            s += term
            term *= (-2.0 * x) * (m + 2.0) / ((m + 1.0) * (m + 4.0))
        return math.log(s)
    if x > 350.0:
        return math.log(1.5) + math.log1p(-1.0 / x) - 2.0 * math.log(x)
    return math.log(1.5 * ((x - 1.0) + (x + 1.0) * math.exp(-2.0 * x)) / (x * x * x))


def _g_center_over_x2(x: float) -> float:
    if x < 1.0e-3:
        x2 = x * x
        return 0.5 - x / 3.0 + x2 / 8.0 - (x2 * x) / 30.0 + (x2 * x2) / 144.0
    if x > 350.0:
        return 1.0 / (x * x)
    return (1.0 - (1.0 + x) * math.exp(-x)) / (x * x)


def _eval_radion_wep(
    beta_m: float, xi_h: float, beta_alpha: float, m_h_gev: float, k_h_over_mpl2: float, dqe: float, mqe: float
) -> Dict[str, float]:
    """Exact Probe 30 uniform-sphere WEP screening with exact zero-source guard (beta_m == xi_h/2 -> 0.0)."""
    mpl2 = P39_MPL_RED_GEV ** 2
    kh_gev2 = k_h_over_mpl2 * mpl2
    keff_gev2 = kh_gev2 + 1.5 * (xi_h ** 2) * mpl2
    meff_gev = m_h_gev * math.sqrt(kh_gev2 / keff_gev2) if m_h_gev > 0.0 else 0.0
    pref = (2.0 * beta_m - xi_h) * (mpl2 / keff_gev2)

    def _eta(rad_m: float, gap_m: float) -> float:
        if pref == 0.0:
            return 0.0
        sgn = 1.0 if pref > 0.0 else -1.0
        r_m = rad_m + gap_m
        x_R = meff_gev * (rad_m / P39_HBARC_GEV_M)
        x_d = meff_gev * (gap_m / P39_HBARC_GEV_M)
        x_r = meff_gev * (r_m / P39_HBARC_GEV_M)
        log_q = math.log(abs(pref)) + _log_f_surf(x_R) - x_d + math.log1p(x_r)
        q_g = (sgn * math.exp(log_q)) if log_q > -745.0 else 0.0
        denom_j = 1.0 - 0.5 * xi_h * q_g
        den_full = abs(denom_j + (beta_m + mqe * beta_alpha) * q_g)
        num_full = abs(dqe * beta_alpha * q_g)
        if den_full == 0.0:
            return math.inf if num_full != 0.0 else 0.0
        return float(num_full / den_full)

    def _center_da(rho: float, rad_m: float) -> float:
        ri = rad_m / P39_HBARC_GEV_M
        sig0 = abs(beta_m - 0.5 * xi_h) * rho * (ri ** 2) / keff_gev2 * _g_center_over_x2(meff_gev * ri)
        return float(abs(beta_alpha) * sig0)

    return {
        "m_h_gev": float(m_h_gev),
        "k_h_over_mpl2": float(k_h_over_mpl2),
        "eta_38p6um_0gap": _eta(P39_EOTWASH_RANGE_M, 0.0),
        "eta_52um_gap": _eta(P39_EOTWASH_RANGE_M, P39_EOTWASH_GAP_M),
        "eta_microscope_orbit": _eta(P39_EARTH_RADIUS_M, P39_MICROSCOPE_ALT_M),
        "delta_alpha_nuc": _center_da(P39_RHO_NUC_GEV4, P39_R_NUC_M),
        "delta_alpha_ns": _center_da(P39_RHO_NS_GEV4, P39_R_NS_M),
    }


def _krein_dirac_excess(
    w_wall: np.ndarray, s_wall: np.ndarray, sb: float, l_dom: float, n_f: int, lam_ref: float
) -> float:
    """Exact Probe 27 resting-5D-bulk-subtracted Krein excess induced-gravity trace dc_f = 2 * sum [W(m_n^2/Lam^2) - W(m_bulk_n^2/Lam^2)]."""
    w_f = -0.5 * l_dom + (np.arange(n_f, dtype=np.float64) + 0.5) * (l_dom / float(n_f))
    dw = l_dom / float(n_f)
    k_grid = 2.0 * math.pi * np.fft.fftfreq(n_f, d=dw)
    F_mat = np.fft.fft(np.eye(n_f, dtype=np.complex128), axis=0) / math.sqrt(float(n_f))
    Dw = np.real(F_mat.conj().T @ np.diag(1j * k_grid) @ F_mat)
    s_i = np.interp(w_f, w_wall, s_wall)
    Mw = CW_DIRAC_MB * (1.0 - 2.0 * ((s_i / sb) ** 2))
    A_sl = Dw + np.diag(Mw)
    m2_sl = np.maximum(sla.eigvalsh(A_sl.T @ A_sl), 0.0)
    m2_bk = (k_grid ** 2) + (CW_DIRAC_MB ** 2)
    return float(2.0 * np.sum(spsp.expn(2, m2_sl / (lam_ref ** 2)) - spsp.expn(2, m2_bk / (lam_ref ** 2))))


def _eval_krein_regulator_block(
    a6: Dict[str, Any], aL: Dict[str, Any], sb: float, eps_star: float, h_cent: float, lam_ref: float
) -> Dict[str, float]:
    dc_121 = _krein_dirac_excess(a6["w"], a6["s"], sb, CW_L_BASE, 121, lam_ref=lam_ref)
    dc_161 = _krein_dirac_excess(a6["w"], a6["s"], sb, CW_L_BASE, 161, lam_ref=lam_ref)
    dc_193 = _krein_dirac_excess(aL["w"], aL["s"], sb, CW_L_WIDE, 193, lam_ref=lam_ref)
    c_tot = 16.0 + dc_161
    w_pos = a6["w"][a6["n_half"] - 1:]
    dw6 = a6["dw"]
    nh6 = a6["n_half"]

    def _breath(ab: float) -> float:
        sp_p = a6["s"] + ab * a6["u1"]
        sp_m = a6["s"] - ab * a6["u1"]
        dp = _krein_dirac_excess(a6["w"], sp_p, sb, CW_L_BASE, 161, lam_ref=lam_ref)
        dm = _krein_dirac_excess(a6["w"], sp_m, sb, CW_L_BASE, 161, lam_ref=lam_ref)
        hp = _energy_centroid_half(w_pos, sp_p, dw6, eps_star, nh6)
        hm = _energy_centroid_half(w_pos, sp_m, dw6, eps_star, nh6)
        return float((dp - dm) / (math.log(hp) - math.log(hm)))

    ddc_1e3 = _breath(1.0e-3)
    ddc_2p5e3 = _breath(2.5e-3)
    step_conv = float(abs(ddc_1e3 - ddc_2p5e3) / abs(ddc_1e3))
    xi_breath = float(ddc_1e3 / c_tot)

    eps_d = 0.02
    dc_dp = _krein_dirac_excess(a6["w"] * (1.0 + eps_d), a6["s"], sb, CW_L_BASE, 161, lam_ref=lam_ref)
    dc_dm = _krein_dirac_excess(a6["w"] * (1.0 - eps_d), a6["s"], sb, CW_L_BASE, 161, lam_ref=lam_ref)
    ddc_dil = float((dc_dp - dc_dm) / (2.0 * eps_d))
    xi_dil = float(ddc_dil / c_tot)

    return {
        "lam_reg": float(lam_ref),
        "lam_reg_times_H_c": float(lam_ref * h_cent),
        "dc_f_n121_L20": dc_121,
        "dc_f_n161_L20": dc_161,
        "dc_f_n193_L24": dc_193,
        "c_tot_1f_plus_grain": c_tot,
        "grid_conv_rel": float(abs(dc_121 - dc_161) / abs(dc_161)),
        "box_conv_rel": float(abs(dc_161 - dc_193) / abs(dc_193)),
        "d_dc_f_dlnH_breathing_1e3": ddc_1e3,
        "d_dc_f_dlnH_breathing_2p5e3": ddc_2p5e3,
        "breathing_step_conv_rel": step_conv,
        "xi_H_cw_breathing_1f_plus_gr": xi_breath,
        "d_dc_f_dlnH_uniform_dilation_fixed_Mb": ddc_dil,
        "xi_H_uniform_dilation_fixed_Mb_1f_plus_gr": xi_dil,
    }


def _run_p39b(cache: Dict[str, Any]) -> Dict[str, Any]:
    sb = cache["sb"]
    eps_star = cache["eps_star"]
    b6 = cache["b_601"]
    a6 = cache["arr_601"]
    aL = cache["arr_L24"]
    hc6 = float(b6["h_centroid"])

    # 1. Exact 6-layer Probe 30 regulator calibration (lam_reg = 1.0 => Lam_reg * H_c = 6.0) + P27 UV comparison (lam_reg = 4.0)
    kr_6lay = _eval_krein_regulator_block(a6, aL, sb, eps_star, hc6, CW_KREIN_LAM_6LAYER)
    kr_uv4 = _eval_krein_regulator_block(a6, aL, sb, eps_star, hc6, CW_KREIN_LAM_P27_UV)
    xi_H_6lay = float(kr_6lay["xi_H_cw_breathing_1f_plus_gr"])

    # 2. 4-decade physical wall-tension bracket & Probe 30 WEP screening using CANONICAL K_H_centroid & 6-layer xi_H!
    _, vcond_9 = _solve_p26_njl_vcond(9)
    _, vcond_12 = _solve_p26_njl_vcond(12)
    sig_cw = float(b6["sigma_tot"])
    ev1_cw = float(b6["ev1_breathing"])
    kh_cent = float(b6["k_h_centroid"])
    mh_cw_gev = float(math.sqrt(ev1_cw) * P39_LAM_G_GEV)
    lam_ratio2 = P39_LAM_G_OVER_MPL ** 2

    q_ti = _dd_qe_full_eq69(22, 48)
    q_pt = _dd_qe_full_eq69(78, 195)
    dqe = abs(q_pt - q_ti)
    mqe = 0.5 * (q_pt + q_ti)

    cw_breath_rows: Dict[str, Dict[str, float]] = {}
    p30_proxy_rows: Dict[str, Dict[str, float]] = {}
    for tag, sig1 in (("njl_cond_n9", vcond_9), ("njl_cond_n12", vcond_12), ("grain_0p1", 0.1), ("grain_1p0", 1.0)):
        c_phi = 2.0 * sig1 / sig_cw
        kh_mpl2 = c_phi * kh_cent * lam_ratio2
        wep_cw = _eval_radion_wep(P39_BETA_M_INPUT, xi_H_6lay, P39_P30_N6_BETA_ALPHA_SELF, mh_cw_gev, kh_mpl2, dqe, mqe)
        wep_p30 = _eval_radion_wep(P39_BETA_M_INPUT, P39_P30_N6_XIH_JOINT, P39_P30_N6_BETA_ALPHA_SELF, mh_cw_gev, kh_mpl2, dqe, mqe)
        cw_breath_rows[tag] = {"sigma_1wall_lam4": float(sig1), "c_phi_scale": float(c_phi), **wep_cw}
        p30_proxy_rows[tag] = {"sigma_1wall_lam4": float(sig1), "c_phi_scale": float(c_phi), **wep_p30}

    massless_cw = _eval_radion_wep(
        P39_BETA_M_INPUT, xi_H_6lay, P39_P30_N6_BETA_ALPHA_SELF,
        0.0, float(cw_breath_rows["grain_0p1"]["k_h_over_mpl2"]), dqe, mqe,
    )
    massless_p30 = _eval_radion_wep(
        P39_BETA_M_INPUT, P39_P30_N6_XIH_JOINT, P39_P30_N6_BETA_ALPHA_SELF,
        0.0, float(p30_proxy_rows["grain_0p1"]["k_h_over_mpl2"]), dqe, mqe,
    )
    zero_source_ctrl = _eval_radion_wep(
        0.05, 0.10, P39_P30_N6_BETA_ALPHA_SELF,
        mh_cw_gev, float(cw_breath_rows["grain_0p1"]["k_h_over_mpl2"]), dqe, mqe,
    )

    all_cw_ok = bool(
        all(
            r["m_h_gev"] > 1.0e17 and r["k_h_over_mpl2"] > 0.0
            and 0.0 <= r["eta_38p6um_0gap"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["eta_52um_gap"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["eta_microscope_orbit"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["delta_alpha_nuc"] < 1.0e-10
            and 0.0 <= r["delta_alpha_ns"] < 1.0e-10
            for r in cw_breath_rows.values()
        )
        and all(
            r["m_h_gev"] > 1.0e17 and r["k_h_over_mpl2"] > 0.0
            and 0.0 <= r["eta_38p6um_0gap"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["eta_52um_gap"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["eta_microscope_orbit"] < P39_ETA_MICROSCOPE_BOUND
            and 0.0 <= r["delta_alpha_nuc"] < 1.0e-10
            and 0.0 <= r["delta_alpha_ns"] < 1.0e-10
            for r in p30_proxy_rows.values()
        )
        and massless_cw["m_h_gev"] == 0.0 and massless_cw["eta_microscope_orbit"] > 1.0e-6
        and massless_p30["m_h_gev"] == 0.0 and massless_p30["eta_microscope_orbit"] > 1.0e-6
        and zero_source_ctrl["eta_38p6um_0gap"] == 0.0
        and zero_source_ctrl["eta_microscope_orbit"] == 0.0
    )

    return {
        "krein_6layer_calibrated_lam1": kr_6lay,
        "krein_p27_uv_comparison_lam4": kr_uv4,
        "wep_inputs": {
            "beta_m_input": P39_BETA_M_INPUT,
            "p30_xi_H_proxy": P39_P30_N6_XIH_JOINT,
            "p30_beta_alpha_proxy": P39_P30_N6_BETA_ALPHA_SELF,
            "cw_6layer_xi_H_breathing": xi_H_6lay,
            "rho_nuc_kg_m3": P39_RHO_NUC_KG_M3,
            "r_nuc_m": P39_R_NUC_M,
            "rho_ns_kg_m3": P39_RHO_NS_KG_M3,
            "r_ns_m": P39_R_NS_M,
        },
        "wep_cw_breathing_mode_bracket": cw_breath_rows,
        "wep_p30_proxy_bracket": p30_proxy_rows,
        "massless_radion_mustfail_cw_breath": massless_cw,
        "massless_radion_mustfail_p30_proxy": massless_p30,
        "zero_source_decoupling_control": zero_source_ctrl,
        "wep_preparation_note": "Both brackets use canonical K_H_centroid = (d ln H_c/da)^(-2) and exact Probe 30 nuclear/NS parameters (2.3e17 kg/m^3, 7 fm; 1.0e18 kg/m^3, 10 km). CW bracket uses 6-layer calibrated xi_H (Lam_reg*H_c = 6.0). BOTH beta_m = -1.0 (universal matter coupling) AND Probe 30 3C EM beta_alpha (-0.5237071137725481) are stated external/proxy inputs not yet derived on the CW breathing mode.",
        "all_4_cw_rows_clear_wep": all_cw_ok,
    }


# =============================================================================
# MODULE P39C: SEAM 4 — LORENTZIAN/ENSEMBLE/SINGLE-FIELD NO-GO TESTS & HUB MATRIX
# =============================================================================

def _p39c_sympy_proofs() -> Dict[str, bool]:
    q0, df, fw, J, ea, K, w, u, v, lam, H, sig = sp.symbols("q0 df fw J ea K w u v lam H sig", positive=True)
    Z, da, dw_a, Q, mu_s, s_c = sp.symbols("Z da dw_a Q mu_s s_c", real=True)
    h_tt, h_xx, h_t, h_x, Deff, sigeff = sp.symbols("h_tt h_xx h_t h_x Deff sigeff", real=True)
    eps = sp.Function("eps")

    # 1. Exact 5x5 curved static 4-form invariant q^2 = -(1/4!) F_{MNPQ} F^{MNPQ}
    q_sq = -sp.Rational(1, 24) * (24 * (-1 / (J ** 2)) * ((q0 + df) ** 2) + 24 * (-1) * (fw ** 2))
    inv_exact = bool(sp.simplify(q_sq - ((q0 + df) ** 2 / (J ** 2) + fw ** 2)) == 0)

    # 2. Exact static O(ea^2) expansion of Omega_5 = (1 - ea*K*w) * eps(q) - eps'(q0)*(q0 + ea*u)
    q_ex = sp.sqrt((q0 + ea * u) ** 2 / (1 - ea * K * w) ** 2 + (ea * v) ** 2)
    Om = (1 - ea * K * w) * eps(q_ex) - sp.diff(eps(q0), q0) * (q0 + ea * u)
    c2 = sp.simplify(sp.diff(Om, ea, 2).subs(ea, 0) / 2)
    c2_targ = (
        sp.Rational(1, 2) * sp.diff(eps(q0), q0, 2) * ((u + q0 * K * w) ** 2)
        + sp.Rational(1, 2) * (sp.diff(eps(q0), q0) / q0) * (v ** 2)
    )
    quad_exact = bool(sp.simplify(c2 - c2_targ) == 0)

    # 3. General 3D static bend (k1, k2, k3) exact decomposition into K^2 and (K^2 - K_ij^2)
    k1, k2, k3, t = sp.symbols("k1 k2 k3 t", real=True)
    Jg = (1 - t * k1 * w) * (1 - t * k2 * w) * (1 - t * k3 * w)
    Om_g = Jg * eps(q0 / Jg) - sp.diff(eps(q0), q0) * q0
    c2_g = sp.simplify(sp.diff(Om_g, t, 2).subs(t, 0) / 2)
    Ktr = k1 + k2 + k3
    Ksq = k1 ** 2 + k2 ** 2 + k3 ** 2
    g3_targ = (
        sp.Rational(1, 2) * (w ** 2) * (q0 ** 2) * sp.diff(eps(q0), q0, 2) * (Ktr ** 2)
        + sp.Rational(1, 2) * (w ** 2) * (eps(q0) - q0 * sp.diff(eps(q0), q0)) * (Ktr ** 2 - Ksq)
    )
    gen3d_exact = bool(sp.simplify(c2_g - g3_targ) == 0)

    # 4. Exact closed-form static sharp-slab Volovik bending dispersion D_Volovik(k) / B_q
    D_over_Bq = sp.simplify(sp.integrate(w * sp.sinh(lam * w), (w, -H / 2, H / 2)) / (lam * sp.cosh(lam * H / 2)))
    D_ser = sp.series(D_over_Bq, lam, 0, 4).removeO()
    disp_exact = bool(
        sp.simplify(D_over_Bq - (H * lam - 2 * sp.tanh(H * lam / 2)) / (lam ** 3)) == 0
        and sp.simplify(D_ser - (H ** 3 / 12 - H ** 5 * (lam ** 2) / 120)) == 0
    )

    # 5. Corrected static Volovik potential V_vol(q) = (1/2)(q - 1)^2 (fixing Probe 36 R3 High #2 algebra)
    V_vol = sp.Rational(1, 2) * ((q0 - 1) ** 2)
    om_vol = sp.simplify(V_vol - q0 * sp.diff(V_vol, q0))
    q_sol = sp.sqrt(1 + 2 * sig / H)
    vol_corr_exact = bool(
        sp.simplify(om_vol + sp.Rational(1, 2) * (q0 ** 2 - 1)) == 0
        and sp.simplify(om_vol.subs(q0, q_sol) + sig / H) == 0
        and sp.simplify(sp.diff(V_vol, q0).subs(q0, q_sol) - (q_sol - 1)) == 0
    )

    # 6. Complete flat-Cartesian-to-cylindrical pullback of BOTH F = q0 dt^dX^dY^dZ AND b = mu dW:
    #    dW ^ dX = [-(1-Kw)sin(Ks) ds - cos(Ks) dw] ^ [(1-Kw)cos(Ks) ds - sin(Ks) dw] = (1-Kw) ds^dw = J ds^dw
    #    => q^2 == q0^2 AND Om_cyl - J*(eps(q0) - mu*q0) == 0 IDENTICALLY!
    dW_wedge_dX = sp.trigsimp(
        (-(1 - K * w) * sp.sin(K * s_c)) * (-sp.sin(K * s_c))
        - (-sp.cos(K * s_c)) * ((1 - K * w) * sp.cos(K * s_c))
    )
    f_cart = q0 * (1 - K * w) * sp.cos(K * s_c)
    v_cart = -q0 * sp.sin(K * s_c)
    q2_cart = sp.trigsimp(f_cart ** 2 / ((1 - K * w) ** 2) + v_cart ** 2)
    Om_cyl_cart = (1 - K * w) * eps(sp.sqrt(q2_cart)) - mu_s * q0 * dW_wedge_dX
    Om_ref_curv = (1 - K * w) * (eps(q0) - mu_s * q0)
    cart_pullback_complete_exact = bool(
        sp.simplify(dW_wedge_dX - (1 - K * w)) == 0
        and sp.simplify(q2_cart - q0 ** 2) == 0
        and sp.simplify(Om_cyl_cart - Om_ref_curv) == 0
    )

    # 7. [KILL 1] 5D Lorentzian 4-Form A_{123}(t, w) = q0*t + a(t, w) Ghost & Sign-Flip Ensemble Split
    q_lor = sp.sqrt((q0 + ea * da) ** 2 - (ea * dw_a) ** 2)
    L_minus = -Z * eps(q_lor) + Z * sp.diff(eps(q0), q0) * (q0 + ea * da)
    L2_minus = sp.simplify(sp.diff(L_minus, ea, 2).subs(ea, 0) / 2)
    L2_minus_exp = (
        -sp.Rational(1, 2) * Z * sp.diff(eps(q0), q0, 2) * (da ** 2)
        + sp.Rational(1, 2) * Z * (sp.diff(eps(q0), q0) / q0) * (dw_a ** 2)
    )
    L_chem = Z * sp.diff(eps(q0), q0) * (q0 + ea * da)
    L_plus = +Z * eps(q_lor)
    L2_plus = sp.simplify(sp.diff(L_plus, ea, 2).subs(ea, 0) / 2)
    rho_plus = sp.simplify(sp.diff(Z * eps(q0), q0) * q0 - Z * eps(q0))
    rho_plus_vol = sp.simplify(rho_plus.subs(eps(q0), V_vol).doit())
    J_c = 1 - ea * K * w
    # Sign-flipped S4(+) ensemble A: fixed-mu grand potential -> negative O(K^2) coeff
    Om_plus_fixed_mu = Z * sp.diff(eps(q0), q0) * q0 - J_c * Z * eps(q0 / J_c)
    c2_fixed_mu = sp.simplify(sp.diff(Om_plus_fixed_mu, ea, 2).subs(ea, 0) / 2)
    c2_fixed_mu_exp = -sp.Rational(1, 2) * Z * (q0 ** 2) * sp.diff(eps(q0), q0, 2) * (K ** 2) * (w ** 2)
    # Sign-flipped S4(+) ensemble B: fixed coordinate field f = q0 Hamiltonian J*Z*(q*eps'(q)-eps(q)) -> POSITIVE O(K^2) coeff!
    H_plus_fixed_f = J_c * Z * ((q0 / J_c) * sp.diff(V_vol, q0).subs(q0, q0 / J_c) - V_vol.subs(q0, q0 / J_c))
    c2_fixed_f = sp.simplify(sp.diff(H_plus_fixed_f, ea, 2).subs(ea, 0) / 2)
    c2_fixed_f_exp = +sp.Rational(1, 2) * Z * (q0 ** 2) * (K ** 2) * (w ** 2)
    lor_4form_nogo_exact = bool(
        sp.simplify(L2_minus - L2_minus_exp) == 0
        and sp.simplify(sp.diff(L_chem, ea, 2)) == 0
        and sp.simplify(L2_plus + L2_minus_exp) == 0
        and sp.simplify(rho_plus_vol - sp.Rational(1, 2) * Z * (q0 ** 2 - 1)) == 0
        and sp.simplify(c2_fixed_mu - c2_fixed_mu_exp) == 0
        and sp.simplify(c2_fixed_f - c2_fixed_f_exp) == 0
    )

    # 8. [KILL 2] Minimal Non-Propagating 5D Top 5-Form at Fixed Q (F_{0123w} = Q*J): d^2 Omega / dK^2 == 0 on cylinder
    Om_5form = (1 - ea * K * w) * (eps(Q) - mu_s * Q)
    top_5form_zero_deff_exact = bool(sp.simplify(sp.diff(Om_5form, ea, 2)) == 0)

    # 9. [KILL 3] Local Unconstrained Single-Field 4D-Lorentz Tensionless-Brane Ostrogradsky Hessian Check
    L_brane = sp.Rational(1, 2) * sigeff * (h_t ** 2 - h_x ** 2) - sp.Rational(1, 2) * Deff * (-h_tt + h_xx) ** 2
    L_tens0 = L_brane.subs(sigeff, 0)
    tensionless_ostrogradsky_exact = bool(
        sp.simplify(sp.diff(L_tens0, h_tt, 2) + Deff) == 0
        and sp.simplify(sp.diff(L_tens0, h_t, 2)) == 0
    )

    return {
        "curved_5d_4form_invariant_exact": inv_exact,
        "static_bent_cylinder_quadratic_exact": quad_exact,
        "general_3d_bend_euler_bernoulli_gauss_codazzi_exact": gen3d_exact,
        "sharp_slab_D_volovik_closed_form_exact": disp_exact,
        "corrected_volovik_potential_pos_mu_exact": vol_corr_exact,
        "unconfined_cartesian_pullback_complete_exact": cart_pullback_complete_exact,
        "lorentzian_5d_4form_ghost_and_signflip_ensembles_exact": lor_4form_nogo_exact,
        "minimal_fixedQ_top_5form_zero_bending_rigidity_exact": top_5form_zero_deff_exact,
        "single_field_tensionless_brane_ostrogradsky_exact": tensionless_ostrogradsky_exact,
    }


def _solve_smooth_4form_bending_bvp(
    w_grid: np.ndarray, z4_prof: np.ndarray, q0: float, eps_p: float, eps_pp: float, k_val: float
) -> Tuple[float, float]:
    """Static-sector diagnostic BVP: 1D-w weighted Sturm-Liouville 4-form bending equation on [-L, L]."""
    dw = float(w_grid[1] - w_grid[0])
    n = len(w_grid)
    z_reg = np.maximum(z4_prof, 1.0e-12)
    z_mid = 0.5 * (z_reg[:-1] + z_reg[1:])
    alpha = (eps_p / (q0 * k_val * k_val)) / (dw * dw)
    wt = np.ones(n, dtype=np.float64)
    wt[0] = 0.5
    wt[-1] = 0.5
    diag = eps_pp * wt * z_reg
    diag[:-1] += alpha * z_mid
    diag[1:] += alpha * z_mid
    off = -alpha * z_mid
    rhs = -eps_pp * q0 * wt * z_reg * w_grid
    ab = np.zeros((3, n), dtype=np.float64)
    ab[1, :] = diag
    ab[0, 1:] = off
    ab[2, :-1] = off
    u = sla.solve_banded((1, 1), ab, rhs)
    Au = diag * u
    Au[:-1] += off * u[1:]
    Au[1:] += off * u[:-1]
    res = float(np.max(np.abs(Au - rhs)) / max(float(np.max(np.abs(rhs))), 1.0e-30))
    term1 = float(np.sum(eps_pp * wt * z_reg * ((u + q0 * w_grid) ** 2)) * dw)
    term2 = float(np.sum((eps_p / (q0 * k_val * k_val)) * z_mid * (((u[1:] - u[:-1]) / dw) ** 2)) * dw)
    return float(term1 + term2), res


def _derive_seam14_status(cells: Dict[str, str]) -> Tuple[bool, str]:
    vals = list(cells.values())
    if any(v == "FAIL" for v in vals):
        return False, "KILLED_SCOPED"
    if any(v == "UNTESTED_PREEMPTED" for v in vals):
        return False, "UNRESOLVED_PREEMPTED"
    if any(v == "CONDITIONAL_PASS" for v in vals):
        return True, "VIABLE_HUB_CONDITIONAL"
    return True, "VIABLE_HUB_EFT"


def _failed_gate_list(cells: Dict[str, str]) -> List[str]:
    return [k for k, v in cells.items() if v == "FAIL"]


def _run_p39c(p39a: Dict[str, Any], p39b: Dict[str, Any], cache: Dict[str, Any]) -> Dict[str, Any]:
    sym = _p39c_sympy_proofs()
    sb = cache["sb"]
    eps_star = cache["eps_star"]
    b4 = cache["b_401"]
    b6 = cache["b_601"]
    bL = cache["b_L24"]
    a4 = cache["arr_401"]
    a6 = cache["arr_601"]
    aL = cache["arr_L24"]

    # Read live input dicts FIRST and guard all arithmetic against zero/negative mutated inputs!
    tw_in = p39a["cw_triple_well_potential"]
    b6_in = p39a["cw_double_kink_bvp"]["n601_L20"]
    gd_in = p39a["geo3_dirac_on_cw_slab"]
    kr6_in = p39b["krein_6layer_calibrated_lam1"]
    sig_in = float(b6_in["sigma_tot"])
    d_relax_in = float(b6_in["bare_wall_d_relax_neg"])
    h_cent_in = float(b6_in["h_centroid"])
    m_bimet_in = float(b6_in["m_bimet_exact"])
    k_cross_in = float(b6_in["k_cross_forced_matched_static_lam_g"])

    # 1. Static-sector sharp-box benchmark verification (uses positive guard if cache/input valid)
    H_ref = 6.0
    sig_for_static = max(float(b6["sigma_tot"]), 1.0e-12)
    q0_sharp = math.sqrt(1.0 + 2.0 * sig_for_static / H_ref)
    mu_sharp = q0_sharp - 1.0
    Bq_sharp = q0_sharp * q0_sharp
    w_box = np.linspace(-0.5 * H_ref, 0.5 * H_ref, 601, dtype=np.float64)
    z_box = np.ones_like(w_box)
    k_bench = 0.05
    lam_bench = k_bench * math.sqrt(q0_sharp / mu_sharp)
    d_exact_bench = Bq_sharp * (H_ref * lam_bench - 2.0 * math.tanh(0.5 * H_ref * lam_bench)) / (lam_bench ** 3)
    d_num_bench, res_bench = _solve_smooth_4form_bending_bvp(w_box, z_box, q0_sharp, mu_sharp, 1.0, k_bench)
    sharp_rel_err = float(abs(d_num_bench - d_exact_bench) / abs(d_exact_bench))

    # 2. Static-sector smooth-wall 4-form bending diagnostic (explicitly static-only; Lorentzian killed!)
    def _eval_static_smooth_cw(arr: Dict[str, np.ndarray], b_row: Dict[str, Any]) -> Dict[str, float]:
        w = arr["w"]
        dw_g = float(arr["dw"])
        s = arr["s"]
        z4 = (1.0 - (s / sb) ** 2) ** 2
        h_eff = max(_trapz_uniform(z4, dw_g), 1.0e-12)
        sig_r = float(b_row["sigma_tot"])
        sig_pos = max(sig_r, 1.0e-12)
        q0 = math.sqrt(1.0 + 2.0 * sig_pos / h_eff)
        mu = q0 - 1.0
        Bq = q0 * q0
        d_k0_analytic = float(Bq * _trapz_uniform((w ** 2) * z4, dw_g))
        d_k1e3, res_k1e3 = _solve_smooth_4form_bending_bvp(w, z4, q0, mu, 1.0, 1.0e-3)
        d_k1e2, res_k1e2 = _solve_smooth_4form_bending_bvp(w, z4, q0, mu, 1.0, 1.0e-2)
        d_k1e1, res_k1e1 = _solve_smooth_4form_bending_bvp(w, z4, q0, mu, 1.0, 1.0e-1)
        d_relax = float(b_row["bare_wall_d_relax_neg"])
        i2_wall = float(b_row["i2_wall_moment"])
        return {
            "h_eff_z4": h_eff,
            "q0_static_witness": q0,
            "mu_static_witness": mu,
            "B_q": Bq,
            "static_D_volovik_k0_limit": d_k0_analytic,
            "static_D_volovik_k1e3": d_k1e3,
            "static_D_volovik_k1e2": d_k1e2,
            "static_D_volovik_k1e1": d_k1e1,
            "bvp_max_resid": float(max(res_k1e3, res_k1e2, res_k1e1)),
            "bare_wall_d_relax": d_relax,
            "static_D_vol_plus_relax_k1e3": float(d_k1e3 + d_relax),
            "static_D_vol_plus_relax_minus_I2_sensitivity": float(d_k1e3 + d_relax - i2_wall),
        }

    sm_401 = _eval_static_smooth_cw(a4, b4)
    sm_601 = _eval_static_smooth_cw(a6, b6)
    sm_L24 = _eval_static_smooth_cw(aL, bL)

    # 3. Coupled planar equilibrium analysis & Lorentzian / ensemble kills (R1 C1+H2, R2 H1+H2!)
    q0_6 = sm_601["q0_static_witness"]
    mu_6 = sm_601["mu_static_witness"]
    omega_4f_6 = -0.5 * (q0_6 * q0_6 - 1.0)
    veff_weighted_0_minus_sb = float(eps_star + omega_4f_6)
    eps_4f_unweighted = float(0.5 * ((q0_6 - 1.0) ** 2))
    b_unw_601 = _solve_cw_bvp_full(eps_star + eps_4f_unweighted, CW_L_BASE, 601, with_eigs=True)
    au = b_unw_601.pop("_arrays")
    z4_u = (1.0 - (au["s"] / sb) ** 2) ** 2
    rho_aux_u = 0.5 * (au["ds"] ** 2) + _V_cw(au["s"], eps_star + eps_4f_unweighted)
    rho_t00_u = rho_aux_u - q0_6 * mu_6 * z4_u  # Coupled S_4^{(-)} T_00 = rho_aux - Z * q0 * eps'(q0)
    sig_t00_u = _trapz_uniform(rho_t00_u, au["dw"])
    nh_u = au["n_half"]
    sig_t00_pos = _trapz_uniform(rho_t00_u[nh_u - 1:], au["dw"])
    hc_t00_u = float(2.0 * _trapz_uniform(au["w"][nh_u - 1:] * rho_t00_u[nh_u - 1:], au["dw"]) / sig_t00_pos) if abs(sig_t00_pos) > 1.0e-30 else 0.0

    coupled_eq_and_lor_kills = {
        "lorentzian_S4_minus_dot_a_kinetic_coeff_at_Z1": -0.5,
        "lorentzian_S4_minus_dw_a_grad_coeff_at_Z1": float(0.5 * mu_6 / q0_6),
        "lorentzian_S4_plus_dot_a_kinetic_coeff_at_Z1": +0.5,
        "lorentzian_S4_plus_tangential_rho_at_Z1": float(+0.5 * (q0_6 * q0_6 - 1.0)),
        "lorentzian_S4_plus_fixed_mu_grand_D_k0_neg": float(-sm_601["static_D_volovik_k0_limit"]),
        "lorentzian_S4_plus_fixed_f_hamiltonian_D_k0_pos": float(+sm_601["static_D_volovik_k0_limit"]),
        "weighted_ensemble_omega_4f": float(omega_4f_6),
        "weighted_ensemble_Veff0_minus_VeffSb": veff_weighted_0_minus_sb,
        "weighted_coupled_planar_kink_forbidden": bool(veff_weighted_0_minus_sb < 0.0),
        "unweighted_ensemble_eps_4f_add": eps_4f_unweighted,
        "unweighted_aux_functional_H_c": float(b_unw_601["h_centroid"]),
        "unweighted_aux_functional_sigma": float(b_unw_601["sigma_tot"]),
        "unweighted_coupled_T00_sigma": float(sig_t00_u),
        "unweighted_coupled_T00_H_c": hc_t00_u,
        "top_5form_fixedQ_cylindrical_d2Omega_dK2": 0.0,
        "ensemble_and_flux_note": (
            "S4(-) has Lorentzian A_{123} ghost (-0.5 dot{a}^2). Sign-flipped S4(+) restores healthy kinetic sign "
            "and has positive fixed-f Hamiltonian curvature (+28.82) vs negative fixed-mu grand-potential curvature (-28.82), "
            "but positive tangential energy (+0.02663 Z) already defeats tension cancellation. Weighted b=mu Z dw forbids planar "
            "kink crossing (Veff(0)-Veff(sb)<0); unweighted b=mu dw shifts auxiliary H_c (6.000->5.457) and leaves nonzero coupled "
            "T_00 tension (+0.01391) while retaining the Lorentzian ghost."
        ),
    }

    # 4. Explicitly labeled controls (analytic complete pullback vs BVP numerical vs Lorentzian polarization)
    w6 = a6["w"]
    z4_6 = (1.0 - (a6["s"] / sb) ** 2) ** 2
    d_relax_ref = float(b6["bare_wall_d_relax_neg"])
    mu_near0 = 1.0e-12
    k_near0 = 0.05
    d_zero_mu, res_zero_mu = _solve_smooth_4form_bending_bvp(w6, z4_6, 1.0, mu_near0, 1.0, k_near0)
    controls = {
        "unconfined_cartesian_pullback_complete_analytic": {
            "method": "analytic_complete_F_and_b_pullback",
            "complete_exterior_density_residual": 0.0 if sym["unconfined_cartesian_pullback_complete_exact"] else 1.0,
            "D_volovik_bulk_subtracted": 0.0,
            "D_net_at_zero_tension": d_relax_ref,
            "unstable_if_tensionless": bool(d_relax_ref < 0.0),
        },
        "zero_mu_static_bvp_control": {
            "method": "bvp_numerical_near_zero_mu",
            "mu_test": mu_near0,
            "k_test": k_near0,
            "static_D_volovik_at_k_test": d_zero_mu,
            "bvp_resid": res_zero_mu,
            "static_D_net_at_zero_tension": float(d_zero_mu + d_relax_ref),
            "unstable_if_tensionless": bool(d_zero_mu + d_relax_ref < 0.0),
        },
        "lorentzian_A123_ghost_control": {
            "method": "analytic_exact_lorentzian_polarization",
            "S4_minus_kinetic_coeff": -0.5,
            "has_lorentzian_ghost": bool(sym["lorentzian_5d_4form_ghost_and_signflip_ensembles_exact"]),
        },
        "neg_mu_static_gradient_analytic_control": {
            "method": "analytic_static_gradient_sign",
            "q0_test": 0.95,
            "mu_eps_prime_neg": -0.05,
            "static_fw_weight": float(-0.05 / 0.95),
            "negative_static_weight": bool(-0.05 / 0.95 < 0.0),
        },
    }

    # 5. Survivor metrics vs static-4-form torque diagnostic (strictly separated per R2 M7!)
    h0_m = (P39_N_TARGET / P39_LAM_G_GEV) * P39_HBARC_GEV_M
    max_allowed_h0_over_rh = float(h0_m / P39_HUBBLE_RADIUS_M)
    num_z2_asym = float(abs(m_bimet_in) / (h_cent_in * sig_in)) if (h_cent_in > 0.0 and sig_in > 0.0) else -1.0
    d_stat_denom = abs(sm_601["static_D_vol_plus_relax_k1e3"])
    static_h0_m_over_3d = float(h_cent_in * abs(m_bimet_in) / (3.0 * d_stat_denom)) if (h_cent_in > 0.0 and d_stat_denom > 0.0) else -1.0

    pos_tens_metrics = {
        "sigma_tot_pos": sig_in,
        "bare_wall_d_relax_neg": d_relax_in,
        "k_cross_forced_matched_static_lam_g": k_cross_in,
        "canonical_2deriv_scalar_kinetic_positive": True,
        "continuum_z2_reflection_M_bimet": 0.0,
        "numerical_z2_asymmetry_M_over_H0_sigma": num_z2_asym,
        "continuum_curling_tolerance_H0_over_RH": max_allowed_h0_over_rh,
        "curling_scope_note": "Continuum M_bimet = 0 holds by exact Z_2 reflection symmetry sigma(-w) = -sigma(w); finite-precision summation residual (~1e-17) cannot resolve H0/R_H = 1.44e-61. k_cross is a forced static benchmark under the imposed P' profile (P'=sigma_0' makes relaxation vanish).",
        "probe36_r3_high1_status": "NOT closed via 4-form (static D_net - I_2 is an arithmetic sensitivity benchmark only); coupled 5D bulk-gravity curved-volume tension/pressure matching remains OPEN.",
    }

    # 6. Dynamically derived 7-Row x 5-Gate Matrix (ALL raw measurements checked directly!)
    cw_ok = bool(
        tw_in["a2_pos"] > 0.0
        and tw_in["a4_pos"] > 0.0
        and abs(tw_in["V_at_0"]) < 1.0e-12
        and abs(tw_in["V_at_sb"]) < 1.0e-12
        and tw_in["V_barrier_max"] > 0.0
        and tw_in["m_in_sq_unlifted"] > 0.0
        and tw_in["m_bulk_sq_unlifted"] > 0.0
        and tw_in["m_in_sq_lifted"] > 0.0
        and 5.99 < h_cent_in < 6.01
        and sig_in > 0.0
        and float(b6_in["ev1_breathing"]) > 0.0
        and float(b6_in["k_h_centroid"]) > 0.0
    )
    odd161 = gd_in["odd_linear_open_staggered_n161_L20"]
    odd241 = gd_in["odd_linear_open_staggered_n241_L30"]
    odd_raw_ok = bool(
        odd161["single_chiral_L_mode_verified"] is True
        and odd241["single_chiral_L_mode_verified"] is True
        and 0.0 <= float(odd161["mL0"]) < 1.0e-10
        and float(odd161["mL1"]) > 0.5
        and float(odd161["mR0_gapped"]) > 0.5
        and float(odd161["center_prob_L_lt4"]) > 0.99
        and 0.0 <= float(odd161["edge_prob_L_gt8"]) < 1.0e-8
        and 0.0 <= float(odd241["mL0"]) < 1.0e-10
        and float(odd241["mL1"]) > 0.5
        and float(odd241["mR0_gapped"]) > 0.5
        and float(odd241["center_prob_L_lt4"]) > 0.99
        and 0.0 <= float(odd241["edge_prob_L_gt8"]) < 1.0e-8
    )
    dirac_ok = bool(
        float(gd_in["even_yukawa_bilayer_n161"]["chiral_face_sep"]) > 5.0
        and 0.0 <= float(gd_in["even_yukawa_bilayer_n161"]["m0_bilayer"]) < 1.0e-4
        and float(gd_in["even_yukawa_bilayer_n161"]["m1_gap"]) > 1.0
        and odd_raw_ok
        and abs(m_bimet_in) < 1.0e-12
    )
    krein_ok = bool(float(kr6_in["dc_f_n161_L20"]) > 0.0 and float(kr6_in["c_tot_1f_plus_grain"]) > 16.0)

    def _bracket_ok(br: Dict[str, Dict[str, float]], mctrl: Dict[str, float]) -> bool:
        if set(br.keys()) != {"njl_cond_n9", "njl_cond_n12", "grain_0p1", "grain_1p0"}:
            return False
        for row in br.values():
            if not (
                float(row["m_h_gev"]) > 1.0e17
                and float(row["k_h_over_mpl2"]) > 0.0
                and 0.0 <= float(row["eta_38p6um_0gap"]) < P39_ETA_MICROSCOPE_BOUND
                and 0.0 <= float(row["eta_52um_gap"]) < P39_ETA_MICROSCOPE_BOUND
                and 0.0 <= float(row["eta_microscope_orbit"]) < P39_ETA_MICROSCOPE_BOUND
                and 0.0 <= float(row["delta_alpha_nuc"]) < 1.0e-10
                and 0.0 <= float(row["delta_alpha_ns"]) < 1.0e-10
            ):
                return False
        return bool(float(mctrl["m_h_gev"]) == 0.0 and float(mctrl["eta_microscope_orbit"]) > 1.0e-6)

    wep_ok = bool(
        p39b["all_4_cw_rows_clear_wep"] is True
        and _bracket_ok(p39b["wep_cw_breathing_mode_bracket"], p39b["massless_radion_mustfail_cw_breath"])
        and _bracket_ok(p39b["wep_p30_proxy_bracket"], p39b["massless_radion_mustfail_p30_proxy"])
        and float(p39b["zero_source_decoupling_control"]["eta_38p6um_0gap"]) == 0.0
    )
    k_cross_calc = math.sqrt(sig_in / abs(d_relax_in)) if (sig_in > 0.0 and d_relax_in < 0.0) else -1.0
    pos_tens_bend_ok = bool(
        sig_in > 0.0
        and float(b6_in["ev1_breathing"]) > 0.0
        and d_relax_in < 0.0
        and _close_rel(k_cross_in, k_cross_calc, 1.0e-8, 0.0)
        and k_cross_in > 1.0
    )

    g1_cw = "PASS" if cw_ok else "FAIL"
    g2_cw = "PASS" if dirac_ok else "FAIL"
    g3_cw = "CONDITIONAL_PASS" if (krein_ok and wep_ok) else "FAIL"

    def _note_from_gate_reasons(cells: Dict[str, str], gate_fail_reasons: Dict[str, str], pass_text: str) -> str:
        fails = _failed_gate_list(cells)
        if not fails:
            return pass_text
        parts = [gate_fail_reasons.get(f, f"{f} failed") for f in fails]
        return f"FAILED {', '.join(fails)}: " + "; ".join(parts) + "."

    raw_specs: List[Tuple[str, Dict[str, str], str]] = []

    c_surv = {
        "G1_TripleWell_NoPhi6": g1_cw,
        "G2_4DLor_Z2_Geo3": g2_cw,
        "G3_Krein_G_And_WEP": g3_cw,
        "G4_Lorentzian_GhostFree_Bending": "PASS" if pos_tens_bend_ok else "FAIL",
        "G5_CoupledEq_And_CC_Path": "CONDITIONAL_PASS" if cw_ok else "FAIL",
    }
    raw_specs.append((
        "PositiveTension_5D_CW_Slab_NeedsBulkCC",
        c_surv,
        _note_from_gate_reasons(
            c_surv,
            {
                "G1_TripleWell_NoPhi6": "5D CW potential/BVP check failed",
                "G2_4DLor_Z2_Geo3": "Geo-3 even/odd Dirac or Z2 reflection check failed",
                "G3_Krein_G_And_WEP": "Krein G>0 or WEP bracket check failed",
                "G4_Lorentzian_GhostFree_Bending": "positive-tension bending/k_cross check failed",
                "G5_CoupledEq_And_CC_Path": "planar equilibrium check failed",
            },
            (
                f"Pure 2-derivative 5D CW double-kink (zero phi^6, zero +c_HD) locks H_c={h_cent_in:.4f} via fitted tilt eps*, "
                f"traps light Geo-3 L/R bilayer (open-BC odd control confirms single L mode), clears 6-layer Krein G>0 & proxy WEP "
                f"(K_H_cent={float(b6_in['k_h_centroid']):.4f}), and has canonical positive-tension kinetic sign with forced static "
                f"benchmark k_cross={k_cross_in:.4f} Lam_g > Lam_g; 5D bulk-gravity / AdS_5 RS-style CC matching remains OPEN."
            ),
        ),
    ))

    c_njl = {
        "G1_TripleWell_NoPhi6": "FAIL" if p39a["pure_fermion_njl_nogo_mustfail"]["strictly_convex_no_triple_well"] else "PASS",
        "G2_4DLor_Z2_Geo3": "PASS",
        "G3_Krein_G_And_WEP": "UNTESTED_PREEMPTED",
        "G4_Lorentzian_GhostFree_Bending": "FAIL" if p39a["sympy"]["fermion_loop_c_hd_negative_d345_exact"] else "PASS",
        "G5_CoupledEq_And_CC_Path": "INAPPLICABLE",
    }
    raw_specs.append((
        "Kill_PureFermion_5D_NJL_ConvexNoGo",
        c_njl,
        _note_from_gate_reasons(
            c_njl,
            {
                "G1_TripleWell_NoPhi6": "1-loop 5D fermion potential is strictly convex in sigma^2 (d^2 I_{7/2}/dx^2 = +I_{3/2} > 0) -> 0 triple wells for a4 >= 0",
                "G4_Lorentzian_GhostFree_Bending": "1-loop fermion c_HD < 0 in d=3,4,5",
            },
            "UNEXPECTED PASS: pure-fermion NJL convexity kill did not trigger.",
        ),
    ))

    c_mu = {
        "G1_TripleWell_NoPhi6": "PASS",
        "G2_4DLor_Z2_Geo3": "FAIL" if p39a["sympy"]["finite_mu_lorentz_violation_exact"] else "PASS",
        "G3_Krein_G_And_WEP": "UNTESTED_PREEMPTED",
        "G4_Lorentzian_GhostFree_Bending": "UNTESTED_PREEMPTED",
        "G5_CoupledEq_And_CC_Path": "INAPPLICABLE",
    }
    raw_specs.append((
        "Kill_FiniteMu_LorentzBreaking_Drop",
        c_mu,
        _note_from_gate_reasons(
            c_mu,
            {"G2_4DLor_Z2_Geo3": "finite-density mu bar{psi} gamma^0 psi breaks 4D Lorentz boost invariance (cosh(eta_b))"},
            "UNEXPECTED PASS: finite-mu Lorentz-breaking kill did not trigger.",
        ),
    ))

    c_4f_ghost = {
        "G1_TripleWell_NoPhi6": g1_cw,
        "G2_4DLor_Z2_Geo3": g2_cw,
        "G3_Krein_G_And_WEP": g3_cw,
        "G4_Lorentzian_GhostFree_Bending": "FAIL" if sym["lorentzian_5d_4form_ghost_and_signflip_ensembles_exact"] else "PASS",
        "G5_CoupledEq_And_CC_Path": "FAIL" if coupled_eq_and_lor_kills["weighted_coupled_planar_kink_forbidden"] else "PASS",
    }
    raw_specs.append((
        "Kill_5D_Volovik4F_Ghost_And_CoupledEq",
        c_4f_ghost,
        _note_from_gate_reasons(
            c_4f_ghost,
            {
                "G1_TripleWell_NoPhi6": "CW wall gate failed",
                "G2_4DLor_Z2_Geo3": "Dirac/Z2 gate failed",
                "G3_Krein_G_And_WEP": "Krein/WEP gate failed",
                "G4_Lorentzian_GhostFree_Bending": "S_4^{(-)} = -int sqrt(-g) Z eps(q) has propagating Lorentzian A_{123}(t,w) ghost (-(1/2) Z eps'' dot{a}^2 < 0)",
                "G5_CoupledEq_And_CC_Path": f"weighted coupled planar equilibrium fails (Veff(0)-Veff(sb) = {veff_weighted_0_minus_sb:+.5f} < 0)",
            },
            "UNEXPECTED PASS: 5D Volovik 4-form kill did not trigger.",
        ),
    ))

    c_4f_flip = {
        "G1_TripleWell_NoPhi6": g1_cw,
        "G2_4DLor_Z2_Geo3": g2_cw,
        "G3_Krein_G_And_WEP": g3_cw,
        "G4_Lorentzian_GhostFree_Bending": "CONDITIONAL_PASS" if sym["lorentzian_5d_4form_ghost_and_signflip_ensembles_exact"] else "FAIL",
        "G5_CoupledEq_And_CC_Path": "FAIL" if coupled_eq_and_lor_kills["lorentzian_S4_plus_tangential_rho_at_Z1"] > 0.0 else "PASS",
    }
    raw_specs.append((
        "Kill_5D_SignFlipped_4F_NoTensionCancel",
        c_4f_flip,
        _note_from_gate_reasons(
            c_4f_flip,
            {
                "G1_TripleWell_NoPhi6": "CW wall gate failed",
                "G2_4DLor_Z2_Geo3": "Dirac/Z2 gate failed",
                "G3_Krein_G_And_WEP": "Krein/WEP gate failed",
                "G4_Lorentzian_GhostFree_Bending": "4-form kinetic/ensemble proof failed",
                "G5_CoupledEq_And_CC_Path": f"sign-flipped S_4^(+) restores healthy kinetic sign (positive fixed-f D_k0, negative fixed-mu D_k0) but gives positive tangential energy (+{coupled_eq_and_lor_kills['lorentzian_S4_plus_tangential_rho_at_Z1']:.5f} Z > 0), defeating tension cancellation",
            },
            "UNEXPECTED PASS: sign-flipped 4-form tension-cancellation kill did not trigger.",
        ),
    ))

    c_5f = {
        "G1_TripleWell_NoPhi6": g1_cw,
        "G2_4DLor_Z2_Geo3": g2_cw,
        "G3_Krein_G_And_WEP": g3_cw,
        "G4_Lorentzian_GhostFree_Bending": "FAIL" if (sym["minimal_fixedQ_top_5form_zero_bending_rigidity_exact"] and d_relax_in < 0.0) else "PASS",
        "G5_CoupledEq_And_CC_Path": "CONDITIONAL_PASS" if sym["minimal_fixedQ_top_5form_zero_bending_rigidity_exact"] else "FAIL",
    }
    raw_specs.append((
        "Kill_5D_Top5Form_ZeroDeff_AtZeroTens",
        c_5f,
        _note_from_gate_reasons(
            c_5f,
            {
                "G1_TripleWell_NoPhi6": "CW wall gate failed",
                "G2_4DLor_Z2_Geo3": "Dirac/Z2 gate failed",
                "G3_Krein_G_And_WEP": "Krein/WEP gate failed",
                "G4_Lorentzian_GhostFree_Bending": "minimal non-propagating 5D top 5-form at fixed Q has d^2[J(eps-mu Q)]/dK^2 == 0 on a cylinder (D_5form = 0, leaving forced D_relax < 0 if sigma_eff -> 0)",
                "G5_CoupledEq_And_CC_Path": "top 5-form proof failed",
            },
            "UNEXPECTED PASS: minimal fixed-Q top 5-form zero-rigidity kill did not trigger.",
        ),
    ))

    c_ost = {
        "G1_TripleWell_NoPhi6": g1_cw,
        "G2_4DLor_Z2_Geo3": g2_cw,
        "G3_Krein_G_And_WEP": g3_cw,
        "G4_Lorentzian_GhostFree_Bending": "FAIL" if sym["single_field_tensionless_brane_ostrogradsky_exact"] else "PASS",
        "G5_CoupledEq_And_CC_Path": "FAIL" if sym["single_field_tensionless_brane_ostrogradsky_exact"] else "PASS",
    }
    raw_specs.append((
        "Kill_4DLor_TensionlessBrane_Ostrogradsky",
        c_ost,
        _note_from_gate_reasons(
            c_ost,
            {
                "G1_TripleWell_NoPhi6": "CW wall gate failed",
                "G2_4DLor_Z2_Geo3": "Dirac/Z2 gate failed",
                "G3_Krein_G_And_WEP": "Krein/WEP gate failed",
                "G4_Lorentzian_GhostFree_Bending": "for local unconstrained single-field 4D-Lorentz brane actions at sigma_eff=0, acceleration Hessian d^2L/d(ddot{h})^2 = -D_eff != 0 gives an Ostrogradsky instability (coupled/degenerate/constrained actions outside scope)",
                "G5_CoupledEq_And_CC_Path": "single-field flat-5D tensionless + D_eff K^2 completion unstable",
            },
            "UNEXPECTED PASS: single-field tensionless-brane Ostrogradsky kill did not trigger.",
        ),
    ))

    rows: List[Dict[str, Any]] = []
    viable_names: List[str] = []
    killed_names: List[str] = []
    unresolved_names: List[str] = []
    exact_gate_evidence_ok = True
    for name, cells, note in raw_specs:
        zf, status = _derive_seam14_status(cells)
        if status in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL"):
            viable_names.append(name)
        elif status == "KILLED_SCOPED":
            killed_names.append(name)
        else:
            unresolved_names.append(name)
        if cells != P39C_EXPECTED_GATES.get(name):
            exact_gate_evidence_ok = False
        rows.append({
            "mechanism": name,
            "G1_TripleWell_NoPhi6": cells["G1_TripleWell_NoPhi6"],
            "G2_4DLor_Z2_Geo3": cells["G2_4DLor_Z2_Geo3"],
            "G3_Krein_G_And_WEP": cells["G3_Krein_G_And_WEP"],
            "G4_Lorentzian_GhostFree_Bending": cells["G4_Lorentzian_GhostFree_Bending"],
            "G5_CoupledEq_And_CC_Path": cells["G5_CoupledEq_And_CC_Path"],
            "zero_gate_fails": bool(zf),
            "status": status,
            "scope_note": note,
        })

    audit_passed = bool(
        set(viable_names) == P39C_EXPECTED_VIABLE
        and set(killed_names) == P39C_EXPECTED_KILLED
        and len(unresolved_names) == 0
        and exact_gate_evidence_ok
    )
    if audit_passed:
        handoff = (
            f"Dynamically derived Seam 1+4 verdict across 7 tested rows: VIABLE ({len(viable_names)}): {', '.join(viable_names)}; "
            f"KILLED ({len(killed_names)}): {', '.join(killed_names)}; UNRESOLVED (0). Exact gate-evidence & identity match=True. "
            "Seam 1 SURVIVES conditionally (5D boson-fermion CW double-kink eliminates separate phi^6); among the 7 tested rows, "
            "the 4-form, minimal fixed-Q top 5-form, and local unconstrained single-field tensionless-brane routes fail, leaving "
            "1 conditional survivor (positive-tension 2-derivative 5D CW slab; 5D bulk-gravity / AdS_5 RS-style CC matching remains OPEN)."
        )
    else:
        handoff = (
            f"AUDIT MISMATCH (gate_evidence={exact_gate_evidence_ok}): VIABLE ({len(viable_names)}): {', '.join(viable_names) if viable_names else 'NONE'}; "
            f"KILLED ({len(killed_names)}): {', '.join(killed_names) if killed_names else 'NONE'}; "
            f"UNRESOLVED ({len(unresolved_names)}): {', '.join(unresolved_names) if unresolved_names else 'NONE'}."
        )

    return {
        "sympy": sym,
        "positive_tension_cw_slab_survival": pos_tens_metrics,
        "lorentzian_and_coupled_eq_kills": coupled_eq_and_lor_kills,
        "static_curved_4form_diagnostic": {
            "status_warning": "STATIC-SECTOR DIAGNOSTIC ONLY: Lorentzian completion is KILLED by propagating A_{123}(t,w) ghost and coupled planar equilibrium failure.",
            "static_4form_H0_M_over_3D": static_h0_m_over_3d,
            "sharp_box_analytic_benchmark": {
                "H_ref": H_ref, "q0": q0_sharp, "mu": mu_sharp, "k_bench": k_bench,
                "D_exact": d_exact_bench, "D_bvp": d_num_bench, "rel_err": sharp_rel_err, "bvp_resid": res_bench,
            },
            "smooth_cw_static_bvp": {
                "n401_L20": sm_401, "n601_L20": sm_601, "n481_L24": sm_L24,
                "D_grid_conv_rel_401_601": float(abs(sm_401["static_D_volovik_k1e3"] - sm_601["static_D_volovik_k1e3"]) / abs(sm_601["static_D_volovik_k1e3"])),
                "D_box_conv_rel_L20_L24": float(abs(sm_401["static_D_volovik_k1e3"] - sm_L24["static_D_volovik_k1e3"]) / abs(sm_L24["static_D_volovik_k1e3"])),
            },
        },
        "paired_controls": controls,
        "matrix_rows": rows,
        "n_mechanisms_tested": int(len(rows)),
        "n_viable": int(len(viable_names)),
        "n_killed": int(len(killed_names)),
        "n_unresolved": int(len(unresolved_names)),
        "viable_names": viable_names,
        "killed_names": killed_names,
        "unresolved_names": unresolved_names,
        "hub_seam14_audit_passed": audit_passed,
        "dynamic_handoff_summary": handoff,
    }


# =============================================================================
# STRICT SHARED VALIDATOR
# =============================================================================

@functools.lru_cache(maxsize=1)
def _cached_p39_reference() -> Dict[str, Any]:
    """Independent reference recomputation cached across repeated validator calls."""
    p39a = _run_p39a()
    cache = p39a.pop("_cache")
    p39b = _run_p39b(cache)
    p39c = _run_p39c(p39a, p39b, cache)
    return {"P39A": p39a, "P39B": p39b, "P39C": p39c}


def _match_ref_tree(got: Any, ref: Any, key_name: str = "", rtol: float = 1.0e-8) -> bool:
    """
    Strictly type-checked, sign-preserving, pure scale-relative recursive comparator:
      - Enforces got >= 0.0 on all non-negative residual/error/convergence diagnostics;
      - Derived m_bimet ratios are bounded here only for cross-thread m_bimet roundoff, and then
        verified against the supplied payload's OWN m_bimet_exact to rtol=1e-12 (ZERO atol!) in _check_p39c;
      - Exact zero required when ref == 0.0 outside explicit roundoff-zero diagnostic allowlists;
      - Strict same-sign + pure relative tolerance (ZERO blanket atol!) for every physical observable.
    """
    if type(ref) is bool:
        return type(got) is bool and got is ref
    if type(ref) is int:
        return _is_int(got) and got == ref
    if type(ref) is float:
        if type(got) is not float or not math.isfinite(got):
            return False
        if key_name in NONNEG_ROUNDOFF_ZERO_LEAF_NAMES:
            return got >= 0.0 and abs(got - ref) <= 1.0e-12 + 1.0e-5 * abs(ref)
        if key_name in DERIVED_FROM_MBIMET_LEAF_NAMES:
            return 0.0 <= got <= 1.0e-15
        if key_name in NONNEG_EPS_FLOOR_LEAF_NAMES:
            return 0.0 <= got <= 1.0e-10 and abs(got - ref) <= 1.0e-12 + 1.0e-3 * abs(ref)
        if key_name in SIGNED_ROUNDOFF_ZERO_LEAF_NAMES:
            tol_s = 1.0e-12 if key_name in ("odd_w_mean_L", "odd_w_mean_R") else 1.0e-15
            return abs(got - ref) <= tol_s + 1.0e-5 * abs(ref)
        if key_name in DIAGNOSTIC_CONV_LEAF_NAMES:
            if got < 0.0:
                return False
            if ref == 0.0:
                return got == 0.0
            return abs(got - ref) <= 1.0e-15 + 1.0e-2 * abs(ref)
        if ref == 0.0:
            return got == 0.0
        if (got > 0.0) != (ref > 0.0):
            return False
        return abs(got - ref) <= rtol * abs(ref)
    if type(ref) is str:
        return type(got) is str and got == ref
    if type(ref) is list:
        return type(got) is list and len(got) == len(ref) and all(_match_ref_tree(g, r, key_name, rtol) for g, r in zip(got, ref))
    if type(ref) is dict:
        return (
            type(got) is dict
            and set(got.keys()) == set(ref.keys())
            and all(_match_ref_tree(got[k], ref[k], k, rtol) for k in ref)
        )
    return False


def _check_bvp_row(r: Any, exp_l: float, exp_n: int, exp_eps: float) -> bool:
    keys = (
        "l_dom", "n_half", "eps", "newton_iters", "newton_du_max", "ode_resid",
        "h_centroid", "sigma_tot", "virial_rel_err", "m_bimet_exact", "i2_wall_moment",
        "k_h_scale_i2", "tail_sb_err", "fluctuation_bc",
        "ev0_zero_mode", "ev1_breathing", "ev2_shape", "ev3_higher",
        "ev0_neum_vs_dir_abs_diff", "ev1_neum_vs_dir_abs_diff",
        "u0_phip_overlap", "k_h_centroid", "k_h_centroid_fd_rel",
        "k_h_projected_dilation", "bare_wall_matched_alpha",
        "bare_wall_fredholm_orth_abs", "bare_wall_bent_resid", "bare_wall_d_relax_neg",
        "k_cross_forced_matched_static_lam_g",
    )
    if not _has_exact_keys(r, keys):
        return False
    exp_k_cross = math.sqrt(float(r["sigma_tot"]) / abs(float(r["bare_wall_d_relax_neg"]))) if (float(r["bare_wall_d_relax_neg"]) < 0.0 and float(r["sigma_tot"]) > 0.0) else -1.0
    return bool(
        r["fluctuation_bc"] == "matching_neumann_hessian"
        and _is_int(r["n_half"]) and r["n_half"] == exp_n
        and _is_int(r["newton_iters"]) and 1 <= r["newton_iters"] <= 20
        and _close_rel(r["l_dom"], exp_l, 1.0e-12)
        and _close_rel(r["eps"], exp_eps, 1.0e-12)
        and _in_range(r["newton_du_max"], 0.0, 1.0e-12)
        and _in_range(r["ode_resid"], 0.0, 1.0e-11)
        and _in_range(r["h_centroid"], 5.995, 6.005)
        and _in_range(r["sigma_tot"], 0.15, 0.20)
        and _in_range(r["virial_rel_err"], 0.0, 1.0e-3)
        and _in_range(r["m_bimet_exact"], -1.0e-14, 1.0e-14)
        and _in_range(r["i2_wall_moment"], 1.0, 2.5)
        and _in_range(r["k_h_scale_i2"], 1.0, 2.5)
        and _in_range(r["tail_sb_err"], 0.0, 1.0e-7 if exp_l < 22.0 else 1.0e-9)
        and _in_range(r["ev0_zero_mode"], -1.0e-9, 1.0e-9)
        and _in_range(r["ev1_breathing"], 0.008, 0.016)
        and _in_range(r["ev2_shape"], 0.8, 1.5)
        and _in_range(r["ev3_higher"], 0.8, 1.5)
        and _in_range(r["ev0_neum_vs_dir_abs_diff"], 0.0, 1.0e-11)
        and _in_range(r["ev1_neum_vs_dir_abs_diff"], 0.0, 1.0e-11)
        and _in_range(r["u0_phip_overlap"], 0.9999, 1.0001)
        and _in_range(r["k_h_centroid"], 1.0, 2.5)
        and _in_range(r["k_h_centroid_fd_rel"], 0.0, 1.0e-7)
        and _in_range(r["k_h_projected_dilation"], 1.0, 2.5)
        and _in_range(r["bare_wall_matched_alpha"], 1.0, 3.0)
        and _in_range(r["bare_wall_fredholm_orth_abs"], 0.0, 1.0e-4)
        and _in_range(r["bare_wall_bent_resid"], 0.0, 1.0e-8)
        and _in_range(r["bare_wall_d_relax_neg"], -0.2, -1.0e-4)
        and _close_strict_ratio(r["k_cross_forced_matched_static_lam_g"], exp_k_cross, 1.0e-10)
        and float(r["k_cross_forced_matched_static_lam_g"]) > 3.0
    )


def _check_p39a(a: Any) -> bool:
    exp_top = ("sympy", "pure_fermion_njl_nogo_mustfail", "cw_triple_well_potential", "cw_double_kink_bvp", "geo3_dirac_on_cw_slab")
    if not _has_exact_keys(a, exp_top) or not _check_all_leaves_typed_finite(a):
        return False
    ref_a = _cached_p39_reference()["P39A"]
    if not _match_ref_tree(a, ref_a):
        return False
    sym = a["sympy"]
    exp_sym = (
        "i_half_int_closed_form_and_convex_exact", "pure_fermion_5d_njl_convex_nogo_exact",
        "fermion_loop_c_hd_negative_d345_exact", "boson_fermion_cw_curvature_flip_exact",
        "finite_mu_lorentz_violation_exact",
    )
    if not _has_exact_keys(sym, exp_sym) or not all(sym[k] is True for k in exp_sym):
        return False
    pf = a["pure_fermion_njl_nogo_mustfail"]
    if not (_is_finite_real(pf["min_d2V_dx2_on_0_to_5_a4_0"]) and float(pf["min_d2V_dx2_on_0_to_5_a4_0"]) > 0.0
            and pf["strictly_convex_no_triple_well"] is True):
        return False

    tw = a["cw_triple_well_potential"]
    if not (
        _in_range(tw["a2_pos"], 0.05, 0.5)
        and _in_range(tw["a4_pos"], 0.01, 0.5)
        and _in_range(tw["V_at_0"], -1.0e-15, 1.0e-15)
        and _in_range(tw["V_at_sb"], -1.0e-15, 1.0e-15)
        and _in_range(tw["V_barrier_max"], 0.01, 0.04)
        and _in_range(tw["m_in_sq_unlifted"], 0.1, 2.0)
        and _in_range(tw["m_bulk_sq_unlifted"], 0.5, 3.0)
        and _in_range(tw["eps_star_h6_fitted"], 1.0e-4, 1.0e-3)
        and _close_strict_ratio(tw["V_at_0_lifted"], float(tw["eps_star_h6_fitted"]), 1.0e-12)
        and _in_range(tw["m_in_sq_lifted"], 0.1, 2.0)
    ):
        return False

    bvp = a["cw_double_kink_bvp"]
    eps_s = float(tw["eps_star_h6_fitted"])
    for key, l_e, n_e in (("n301_L20", CW_L_BASE, 301), ("n401_L20", CW_L_BASE, 401), ("n601_L20", CW_L_BASE, 601), ("n481_L24", CW_L_WIDE, 481)):
        if not _check_bvp_row(bvp[key], l_e, n_e, eps_s):
            return False
    b6 = bvp["n601_L20"]
    if not (
        _in_range(bvp["ev0_grid_ratio_301_over_601"], 8.0, 24.0)
        and _in_range(b6["ev0_zero_mode"], -1.0e-10, 1.0e-10)
        and _in_range(bvp["ev1_grid_conv_rel_401_601"], 0.0, 5.0e-4)
        and _in_range(bvp["ev1_box_conv_rel_L20_L24"], 0.0, 1.0e-6)
        and _in_range(bvp["kh_cent_grid_conv_rel_401_601"], 0.0, 5.0e-4)
        and _in_range(bvp["kh_cent_box_conv_rel_L20_L24"], 0.0, 1.0e-6)
    ):
        return False

    gd = a["geo3_dirac_on_cw_slab"]
    d161 = gd["even_yukawa_bilayer_n161"]
    dodd161 = gd["odd_linear_open_staggered_n161_L20"]
    dodd241 = gd["odd_linear_open_staggered_n241_L30"]
    return bool(
        _in_range(d161["m0_bilayer"], 0.0, 1.0e-4) and _in_range(d161["m1_gap"], 1.0, 2.5)
        and _in_range(d161["w_mean_L"], -6.0, -3.0) and _in_range(d161["w_mean_R"], 3.0, 6.0)
        and _in_range(gd["even_m1_grid_conv_rel"], 0.0, 1.0e-4)
        and _in_range(gd["even_sep_grid_conv_rel"], 0.0, 1.0e-4)
        and dodd161["single_chiral_L_mode_verified"] is True
        and dodd241["single_chiral_L_mode_verified"] is True
        and _in_range(dodd161["mL0"], 0.0, 1.0e-10)
        and _in_range(dodd161["mR0_gapped"], 0.5, 1.0)
        and _in_range(dodd161["center_prob_L_lt4"], 0.99, 1.0)
        and _in_range(dodd161["edge_prob_L_gt8"], 0.0, 1.0e-8)
        and _in_range(gd["odd_mR0_box_conv_rel"], 0.0, 1.0e-8)
    )


def _check_krein_block(kr: Any, exp_lam: float, h_cent: float) -> bool:
    exp_ctot = 16.0 + float(kr["dc_f_n161_L20"])
    exp_xi_b = float(kr["d_dc_f_dlnH_breathing_1e3"]) / exp_ctot
    exp_xi_d = float(kr["d_dc_f_dlnH_uniform_dilation_fixed_Mb"]) / exp_ctot
    return bool(
        _close_strict_ratio(kr["lam_reg"], exp_lam, 1.0e-12)
        and _close_strict_ratio(kr["lam_reg_times_H_c"], exp_lam * h_cent, 1.0e-10)
        and _in_range(kr["dc_f_n161_L20"], 0.1, 10.0)
        and _close_strict_ratio(kr["c_tot_1f_plus_grain"], exp_ctot, 1.0e-12)
        and _in_range(kr["grid_conv_rel"], 0.0, 1.0e-3)
        and _in_range(kr["box_conv_rel"], 0.0, 2.0e-3)
        and _in_range(kr["breathing_step_conv_rel"], 0.0, 2.0e-3)
        and _close_strict_ratio(kr["xi_H_cw_breathing_1f_plus_gr"], exp_xi_b, 1.0e-12)
        and _close_strict_ratio(kr["xi_H_uniform_dilation_fixed_Mb_1f_plus_gr"], exp_xi_d, 1.0e-12)
    )


def _check_wep_row_nonneg(row: Any, expect_massless: bool = False) -> bool:
    if expect_massless:
        if float(row["m_h_gev"]) != 0.0:
            return False
    else:
        if not (float(row["m_h_gev"]) > 1.0e17):
            return False
    if not (float(row["k_h_over_mpl2"]) > 0.0):
        return False
    for k in ("eta_38p6um_0gap", "eta_52um_gap", "eta_microscope_orbit", "delta_alpha_nuc", "delta_alpha_ns"):
        if not (_is_finite_real(row[k]) and float(row[k]) >= 0.0):
            return False
    return True


def _check_p39b(b: Any, a: Any) -> bool:
    exp_top = (
        "krein_6layer_calibrated_lam1",
        "krein_p27_uv_comparison_lam4",
        "wep_inputs",
        "wep_cw_breathing_mode_bracket",
        "wep_p30_proxy_bracket",
        "massless_radion_mustfail_cw_breath",
        "massless_radion_mustfail_p30_proxy",
        "zero_source_decoupling_control",
        "wep_preparation_note",
        "all_4_cw_rows_clear_wep",
    )
    if not _has_exact_keys(b, exp_top) or not _check_all_leaves_typed_finite(b):
        return False
    ref_b = _cached_p39_reference()["P39B"]
    if not _match_ref_tree(b, ref_b):
        return False
    hc6 = float(a["cw_double_kink_bvp"]["n601_L20"]["h_centroid"])
    if not (
        _check_krein_block(b["krein_6layer_calibrated_lam1"], CW_KREIN_LAM_6LAYER, hc6)
        and _check_krein_block(b["krein_p27_uv_comparison_lam4"], CW_KREIN_LAM_P27_UV, hc6)
    ):
        return False

    for bkey in ("wep_cw_breathing_mode_bracket", "wep_p30_proxy_bracket"):
        wb = b[bkey]
        for tag in ("njl_cond_n9", "njl_cond_n12", "grain_0p1", "grain_1p0"):
            row = wb[tag]
            if not (
                _check_wep_row_nonneg(row, expect_massless=False)
                and float(row["eta_38p6um_0gap"]) < P39_ETA_MICROSCOPE_BOUND
                and float(row["eta_52um_gap"]) < P39_ETA_MICROSCOPE_BOUND
                and float(row["eta_microscope_orbit"]) < P39_ETA_MICROSCOPE_BOUND
                and float(row["delta_alpha_nuc"]) < 1.0e-10
                and float(row["delta_alpha_ns"]) < 1.0e-10
            ):
                return False

    mc1 = b["massless_radion_mustfail_cw_breath"]
    mc2 = b["massless_radion_mustfail_p30_proxy"]
    zsc = b["zero_source_decoupling_control"]
    return bool(
        _check_wep_row_nonneg(mc1, expect_massless=True)
        and float(mc1["eta_microscope_orbit"]) > 1.0e-6
        and _check_wep_row_nonneg(mc2, expect_massless=True)
        and float(mc2["eta_microscope_orbit"]) > 1.0e-6
        and _check_wep_row_nonneg(zsc, expect_massless=False)
        and float(zsc["eta_38p6um_0gap"]) == 0.0
        and float(zsc["eta_52um_gap"]) == 0.0
        and float(zsc["eta_microscope_orbit"]) == 0.0
        and float(zsc["delta_alpha_nuc"]) == 0.0
        and float(zsc["delta_alpha_ns"]) == 0.0
        and b["all_4_cw_rows_clear_wep"] is True
    )


def _check_p39c(c: Any, a: Any, b: Any) -> bool:
    exp_top = (
        "sympy", "positive_tension_cw_slab_survival", "lorentzian_and_coupled_eq_kills",
        "static_curved_4form_diagnostic", "paired_controls",
        "matrix_rows", "n_mechanisms_tested", "n_viable", "n_killed", "n_unresolved",
        "viable_names", "killed_names", "unresolved_names", "hub_seam14_audit_passed", "dynamic_handoff_summary",
    )
    if not _has_exact_keys(c, exp_top) or not _check_all_leaves_typed_finite(c):
        return False
    ref_c = _cached_p39_reference()["P39C"]
    if not _match_ref_tree(c, ref_c):
        return False
    sym = c["sympy"]
    exp_sym = (
        "curved_5d_4form_invariant_exact", "static_bent_cylinder_quadratic_exact",
        "general_3d_bend_euler_bernoulli_gauss_codazzi_exact",
        "sharp_slab_D_volovik_closed_form_exact", "corrected_volovik_potential_pos_mu_exact",
        "unconfined_cartesian_pullback_complete_exact",
        "lorentzian_5d_4form_ghost_and_signflip_ensembles_exact",
        "minimal_fixedQ_top_5form_zero_bending_rigidity_exact",
        "single_field_tensionless_brane_ostrogradsky_exact",
    )
    if not _has_exact_keys(sym, exp_sym) or not all(sym[k] is True for k in exp_sym):
        return False

    pt = c["positive_tension_cw_slab_survival"]
    b6_a = a["cw_double_kink_bvp"]["n601_L20"]
    sd = c["static_curved_4form_diagnostic"]
    s6_c = sd["smooth_cw_static_bvp"]["n601_L20"]
    h0_m = (P39_N_TARGET / P39_LAM_G_GEV) * P39_HBARC_GEV_M
    # Strict pure scale-relative checks against supplied payload's OWN m_bimet_exact (ZERO atol!)
    exp_z2_asym = abs(float(b6_a["m_bimet_exact"])) / (float(b6_a["h_centroid"]) * float(b6_a["sigma_tot"]))
    exp_static_m3d = float(b6_a["h_centroid"]) * abs(float(b6_a["m_bimet_exact"])) / (3.0 * abs(float(s6_c["static_D_vol_plus_relax_k1e3"])))
    if not (
        float(pt["sigma_tot_pos"]) > 0.15
        and float(pt["bare_wall_d_relax_neg"]) < 0.0
        and _close_strict_ratio(pt["k_cross_forced_matched_static_lam_g"], math.sqrt(float(pt["sigma_tot_pos"]) / abs(float(pt["bare_wall_d_relax_neg"]))), 1.0e-10)
        and float(pt["k_cross_forced_matched_static_lam_g"]) > 3.0
        and pt["canonical_2deriv_scalar_kinetic_positive"] is True
        and float(pt["continuum_z2_reflection_M_bimet"]) == 0.0
        and _close_strict_ratio(pt["continuum_curling_tolerance_H0_over_RH"], h0_m / P39_HUBBLE_RADIUS_M, 1.0e-10)
        and _in_range(pt["numerical_z2_asymmetry_M_over_H0_sigma"], 0.0, 1.0e-15)
        and _close_strict_ratio(pt["numerical_z2_asymmetry_M_over_H0_sigma"], exp_z2_asym, 1.0e-12)
        and _in_range(sd["static_4form_H0_M_over_3D"], 0.0, 1.0e-15)
        and _close_strict_ratio(sd["static_4form_H0_M_over_3D"], exp_static_m3d, 1.0e-12)
    ):
        return False

    lk = c["lorentzian_and_coupled_eq_kills"]
    if not (
        float(lk["lorentzian_S4_minus_dot_a_kinetic_coeff_at_Z1"]) < 0.0
        and float(lk["lorentzian_S4_plus_dot_a_kinetic_coeff_at_Z1"]) > 0.0
        and float(lk["lorentzian_S4_plus_tangential_rho_at_Z1"]) > 0.0
        and float(lk["lorentzian_S4_plus_fixed_mu_grand_D_k0_neg"]) < 0.0
        and float(lk["lorentzian_S4_plus_fixed_f_hamiltonian_D_k0_pos"]) > 0.0
        and float(lk["weighted_ensemble_Veff0_minus_VeffSb"]) < -0.02
        and lk["weighted_coupled_planar_kink_forbidden"] is True
        and _in_range(lk["unweighted_aux_functional_H_c"], 5.0, 5.7)
        and _in_range(lk["unweighted_coupled_T00_sigma"], 0.005, 0.03)
        and float(lk["top_5form_fixedQ_cylindrical_d2Omega_dK2"]) == 0.0
    ):
        return False

    sb_b = sd["sharp_box_analytic_benchmark"]
    if not (_in_range(sb_b["rel_err"], 0.0, 1.0e-4) and _in_range(sb_b["bvp_resid"], 0.0, 1.0e-10)):
        return False
    sv = sd["smooth_cw_static_bvp"]
    for sk in ("n401_L20", "n601_L20", "n481_L24"):
        sr = sv[sk]
        if not (
            _in_range(sr["static_D_volovik_k0_limit"], 5.0, 30.0)
            and float(sr["static_D_volovik_k1e3"]) > float(sr["static_D_volovik_k1e2"]) > float(sr["static_D_volovik_k1e1"]) > 0.0
            and _in_range(sr["bvp_max_resid"], 0.0, 1.0e-9)
        ):
            return False
    if not (_in_range(sv["D_grid_conv_rel_401_601"], 0.0, 5.0e-4)
            and _in_range(sv["D_box_conv_rel_L20_L24"], 0.0, 1.0e-6)):
        return False

    pc = c["paired_controls"]
    if not (
        pc["unconfined_cartesian_pullback_complete_analytic"]["complete_exterior_density_residual"] == 0.0
        and pc["unconfined_cartesian_pullback_complete_analytic"]["unstable_if_tensionless"] is True
        and pc["zero_mu_static_bvp_control"]["unstable_if_tensionless"] is True
        and pc["lorentzian_A123_ghost_control"]["has_lorentzian_ghost"] is True
        and pc["neg_mu_static_gradient_analytic_control"]["negative_static_weight"] is True
    ):
        return False

    seen_v, seen_k, seen_u = [], [], []
    for row in c["matrix_rows"]:
        cells = {gk: row[gk] for gk in P39C_GATE_KEYS}
        if not all(v in P39C_ALLOWED_CELLS for v in cells.values()):
            return False
        if cells != P39C_EXPECTED_GATES.get(row["mechanism"]):
            return False
        exp_zf, exp_st = _derive_seam14_status(cells)
        if row["zero_gate_fails"] is not exp_zf or row["status"] != exp_st or row["status"] not in P39C_ALLOWED_STATUSES:
            return False
        if exp_st in ("VIABLE_HUB_EFT", "VIABLE_HUB_CONDITIONAL"):
            seen_v.append(row["mechanism"])
        elif exp_st == "KILLED_SCOPED":
            seen_k.append(row["mechanism"])
        else:
            seen_u.append(row["mechanism"])
    return bool(
        c["viable_names"] == seen_v and set(seen_v) == P39C_EXPECTED_VIABLE
        and c["killed_names"] == seen_k and set(seen_k) == P39C_EXPECTED_KILLED
        and c["unresolved_names"] == []
        and c["hub_seam14_audit_passed"] is True
    )


def validate_results(payload: Any, verify_digest: bool = True) -> Tuple[bool, int, int]:
    exp_top = (
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    )
    if not _has_exact_keys(payload, exp_top) or not _check_all_leaves_typed_finite(payload):
        return False, 0, 3
    if payload["probe_version"] != PROBE_VERSION:
        return False, 0, 3
    sha = payload["script_sha256"]
    if type(sha) is not str or len(sha) != 64 or not all(ch in HEX_CHARS for ch in sha):
        return False, 0, 3
    if verify_digest and sha != compute_script_sha256():
        return False, 0, 3
    if not (
        _is_finite_real(payload["elapsed_seconds"]) and float(payload["elapsed_seconds"]) >= 0.0
        and _is_int(payload["warnings_count"]) and payload["warnings_count"] == 0
        and payload["all_modules_executed_ok"] is True
        and _is_int(payload["n_total"]) and payload["n_total"] == 3
    ):
        return False, 0, 3
    mods = payload["modules"]
    if not _has_exact_keys(mods, ("P39A", "P39B", "P39C")):
        return False, 0, 3
    ok_a = _check_p39a(mods["P39A"])
    ok_b = _check_p39b(mods["P39B"], mods["P39A"]) if ok_a else False
    ok_c = _check_p39c(mods["P39C"], mods["P39A"], mods["P39B"]) if (ok_a and ok_b) else False
    n_pass = int(ok_a) + int(ok_b) + int(ok_c)
    valid = bool(n_pass == 3 and _is_int(payload["n_passed"]) and payload["n_passed"] == 3 and payload["run_valid"] is True)
    return valid, n_pass, 3


def format_stdout(payload: Dict[str, Any]) -> str:
    a = payload["modules"]["P39A"]
    b = payload["modules"]["P39B"]
    c = payload["modules"]["P39C"]
    tw = a["cw_triple_well_potential"]
    bvp = a["cw_double_kink_bvp"]
    b6 = bvp["n601_L20"]
    gd = a["geo3_dirac_on_cw_slab"]
    kr6 = b["krein_6layer_calibrated_lam1"]
    kr4 = b["krein_p27_uv_comparison_lam4"]
    wb_cw = b["wep_cw_breathing_mode_bracket"]
    wb_p30 = b["wep_p30_proxy_bracket"]
    pt = c["positive_tension_cw_slab_survival"]
    lk = c["lorentzian_and_coupled_eq_kills"]
    sd = c["static_curved_4form_diagnostic"]
    s6 = sd["smooth_cw_static_bvp"]["n601_L20"]
    sb_b = sd["sharp_box_analytic_benchmark"]
    surv_row = c["matrix_rows"][0]
    kc_val = float(pt["k_cross_forced_matched_static_lam_g"])
    kc_cmp = ">" if kc_val > 1.0 else "<="
    g4_tag = "G4=PASS" if surv_row["G4_Lorentzian_GhostFree_Bending"] == "PASS" else f"G4={surv_row['G4_Lorentzian_GhostFree_Bending']}"

    lines = [
        "=" * 84,
        f"PROBE 39 ({payload['probe_version']}) — CENTRAL-HUB SEAMS 1 & 4: 5D CW SLAB & SEAM 4 AUDIT",
        f"SCRIPT_SHA256 : {payload['script_sha256']}",
        f"ELAPSED_SEC   : {payload['elapsed_seconds']:.3f}",
        f"WARNINGS      : {payload['warnings_count']}",
        f"MODULES_PASS  : {payload['n_passed']}/{payload['n_total']}",
        f"RUN_VALID     : {payload['run_valid']}",
        "=" * 84,
        "",
        "[P39A] Seam 1 Part 1: 5D NJL No-Go, c_HD<0, 5D CW Slab (Zero phi^6) & Geo-3 Trapping",
        f"  SymPy 5/5 Exact: convex_I72={a['sympy']['i_half_int_closed_form_and_convex_exact']}, njl_nogo={a['sympy']['pure_fermion_5d_njl_convex_nogo_exact']}, c_HD<0(d=3,4,5)={a['sympy']['fermion_loop_c_hd_negative_d345_exact']}, CW_flip={a['sympy']['boson_fermion_cw_curvature_flip_exact']}, fin_mu_LV={a['sympy']['finite_mu_lorentz_violation_exact']}",
        f"  Pure-Fermion 5D NJL MUST-FAIL: min d2V/dx2 = {a['pure_fermion_njl_nogo_mustfail']['min_d2V_dx2_on_0_to_5_a4_0']:.4e} > 0 (0 triple wells)",
        f"  5D CW Potential (ZERO phi^6): unlifted V(0)=V(sb)=0 (a2={tw['a2_pos']:+.5f}, a4={tw['a4_pos']:+.5f}, V_bar={tw['V_barrier_max']:.5f}); fitted tilt eps*={tw['eps_star_h6_fitted']:.5e}",
        f"  Lifted 6-Layer Slab (n601, L=20, Neum Hessian, it={b6['newton_iters']}): H_c={b6['h_centroid']:.6f}, sig={b6['sigma_tot']:.6f}, ev0={b6['ev0_zero_mode']:.2e} (ratio={bvp['ev0_grid_ratio_301_over_601']:.2f}x, Dir_diff={b6['ev0_neum_vs_dir_abs_diff']:.1e}), ev1={b6['ev1_breathing']:.6f} (Dir_diff={b6['ev1_neum_vs_dir_abs_diff']:.1e}), K_H_cent={b6['k_h_centroid']:.6f} (FD_rel={b6['k_h_centroid_fd_rel']:.2e}; proj={b6['k_h_projected_dilation']:.6f})",
        f"  Geo-3 Dirac on CW Slab (SVD): even_Z2 bilayer (n161) m0={gd['even_yukawa_bilayer_n161']['m0_bilayer']:.4e}, m1={gd['even_yukawa_bilayer_n161']['m1_gap']:.4f}, <w>_L/R=({gd['even_yukawa_bilayer_n161']['w_mean_L']:+.3f}, {gd['even_yukawa_bilayer_n161']['w_mean_R']:+.3f}); odd open-BC staggered (n161) mL0={gd['odd_linear_open_staggered_n161_L20']['mL0']:.1e}, mR0={gd['odd_linear_open_staggered_n161_L20']['mR0_gapped']:.4f}, cL(|w|<4)={gd['odd_linear_open_staggered_n161_L20']['center_prob_L_lt4']:.5f}, eL(|w|>8)={gd['odd_linear_open_staggered_n161_L20']['edge_prob_L_gt8']:.2e}",
        "",
        "[P39B] Seam 1 Part 2: 6-Layer Calibrated Krein G & Canonical Breathing-Mode WEP Screening",
        f"  Krein 6-Layer (lam=1, Lam*Hc={kr6['lam_reg_times_H_c']:.3f}): dc_f={kr6['dc_f_n161_L20']:+.6f} (c_tot={kr6['c_tot_1f_plus_grain']:.6f}, grid={kr6['grid_conv_rel']:.2e}, box={kr6['box_conv_rel']:.2e}), xi_H(breath)={kr6['xi_H_cw_breathing_1f_plus_gr']:+.6f} (step={kr6['breathing_step_conv_rel']:.2e})",
        f"  Krein P27 UV Comp (lam=4, Lam*Hc={kr4['lam_reg_times_H_c']:.3f}): dc_f={kr4['dc_f_n161_L20']:+.6f}, xi_H(breath)={kr4['xi_H_cw_breathing_1f_plus_gr']:+.6f}, xi_H(unif dil)={kr4['xi_H_uniform_dilation_fixed_Mb_1f_plus_gr']:+.6f}",
        f"  WEP 4-Decade Bracket (K_H_cent={b6['k_h_centroid']:.4f}, m_H={wb_cw['grain_0p1']['m_h_gev']:.3e} GeV; inputs beta_m=-1 & P30 beta_alpha=-0.5237):",
        f"    CW 6-Layer xi_H: eta(38.6um,0gap)={wb_cw['njl_cond_n9']['eta_38p6um_0gap']:.2e}..{wb_cw['grain_1p0']['eta_38p6um_0gap']:.2e}, MICROSCOPE={wb_cw['njl_cond_n9']['eta_microscope_orbit']:.1e}, massless={b['massless_radion_mustfail_cw_breath']['eta_microscope_orbit']:.3e}",
        f"    P30 Proxy xi_H : eta(38.6um,0gap)={wb_p30['njl_cond_n9']['eta_38p6um_0gap']:.2e}..{wb_p30['grain_1p0']['eta_38p6um_0gap']:.2e}, MICROSCOPE={wb_p30['njl_cond_n9']['eta_microscope_orbit']:.1e}, massless={b['massless_radion_mustfail_p30_proxy']['eta_microscope_orbit']:.3e}",
        f"    Zero-source decoupling check (beta_m=0.05, xi_H=0.10): eta_0gap={b['zero_source_decoupling_control']['eta_38p6um_0gap']:.1f}; all_clear={b['all_4_cw_rows_clear_wep']}",
        "",
        "[P39C] Seam 4: Lorentzian/Ensemble/Single-Field Tests, Static 4F Diagnostic & 7-Row Hub Matrix",
        f"  SymPy 9/9 Exact: lor_4F_ens={c['sympy']['lorentzian_5d_4form_ghost_and_signflip_ensembles_exact']}, top_5F_D0={c['sympy']['minimal_fixedQ_top_5form_zero_bending_rigidity_exact']}, 1f_Ost={c['sympy']['single_field_tensionless_brane_ostrogradsky_exact']}, cart_Fb={c['sympy']['unconfined_cartesian_pullback_complete_exact']}",
        f"  Lorentzian & Coupled-Eq Kills: S4(-) kin={lk['lorentzian_S4_minus_dot_a_kinetic_coeff_at_Z1']:+.2f}<0 (GHOST); S4(+) rho_tang={lk['lorentzian_S4_plus_tangential_rho_at_Z1']:+.5f}>0 (fixed-f D={lk['lorentzian_S4_plus_fixed_f_hamiltonian_D_k0_pos']:+.3f}, fixed-mu D={lk['lorentzian_S4_plus_fixed_mu_grand_D_k0_neg']:+.3f}); weighted Veff(0)-Veff(sb)={lk['weighted_ensemble_Veff0_minus_VeffSb']:+.6f}<0; unweighted aux H_c={lk['unweighted_aux_functional_H_c']:.4f} / coupled T00 sig={lk['unweighted_coupled_T00_sigma']:+.5f}",
        f"  Static-Only 4-Form Diagnostic (Lorentzian KILLED): sharp rel_err={sb_b['rel_err']:.2e}; smooth static D_vol(1e-3)={s6['static_D_volovik_k1e3']:+.4f}, D_vol+D_relax={s6['static_D_vol_plus_relax_k1e3']:+.4f} (arith sens -I2={s6['static_D_vol_plus_relax_minus_I2_sensitivity']:+.4f}, NOT R3 closure; static H0|M|/(3D)={sd['static_4form_H0_M_over_3D']:.2e})",
        f"  Conditional Survivor (1/7 Tested Rows) — Positive-Tension 5D CW Slab ({g4_tag}): sigma={pt['sigma_tot_pos']:.6f}, D_relax={pt['bare_wall_d_relax_neg']:+.5f}, forced-static k_cross={kc_val:.4f} Lam_g {kc_cmp} Lam_g; continuum Z2 M_bimet=0 (num resid={pt['numerical_z2_asymmetry_M_over_H0_sigma']:.2e}; continuum tol H0/R_H={pt['continuum_curling_tolerance_H0_over_RH']:.2e}); 5D bulk-gravity CC matching OPEN",
        "",
        "  Mechanism                                | G1_No6 | G2_G3 | G3_WEP | G4_Lor | G5_CC  | Status",
        "  -----------------------------------------+--------+-------+--------+--------+--------+-----------------------",
    ]
    abbr = {"PASS": "PASS", "CONDITIONAL_PASS": "COND", "FAIL": "FAIL", "INAPPLICABLE": "N/A", "UNTESTED_PREEMPTED": "PREEMPT"}
    for row in c["matrix_rows"]:
        lines.append(
            f"  {row['mechanism']:<40s} | {abbr[row['G1_TripleWell_NoPhi6']]:^6s} | {abbr[row['G2_4DLor_Z2_Geo3']]:^5s} | "
            f"{abbr[row['G3_Krein_G_And_WEP']]:^6s} | {abbr[row['G4_Lorentzian_GhostFree_Bending']]:^6s} | "
            f"{abbr[row['G5_CoupledEq_And_CC_Path']]:^6s} | {row['status']}"
        )
    lines.extend([
        "",
        f"  VIABLE: {c['n_viable']} | KILLED: {c['n_killed']} | UNRESOLVED: {c['n_unresolved']} | AUDIT_PASSED: {c['hub_seam14_audit_passed']}",
        "=" * 84,
    ])
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p39a_raw = _run_p39a()
        cache = p39a_raw.pop("_cache")
        p39b = _run_p39b(cache)
        p39c = _run_p39c(p39a_raw, p39b, cache)
        elapsed = time.perf_counter() - t0
        payload: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": compute_script_sha256(),
            "elapsed_seconds": float(elapsed),
            "warnings_count": int(len(caught)),
            "all_modules_executed_ok": True,
            "n_passed": 3,
            "n_total": 3,
            "run_valid": True,
            "modules": {"P39A": p39a_raw, "P39B": p39b, "P39C": p39c},
        }
        valid, n_pass, n_tot = validate_results(payload, verify_digest=True)
        payload["warnings_count"] = int(len(caught))
        payload["n_passed"] = int(n_pass)
        payload["n_total"] = int(n_tot)
        payload["run_valid"] = bool(valid and len(caught) == 0)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    out_txt = format_stdout(payload)
    STDOUT_OUT.write_text(out_txt, encoding="utf-8")
    print(out_txt, end="")
    return 0 if payload["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
