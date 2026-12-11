#!/usr/bin/env python3
"""
Probe 25 (Stage 2, v3): Unified Four-Sector Macroscopic Master Action & Emergent
Multi-Force Verification on a Flat Rigid-Slab (W = 0, alpha_w = 0) Brane.

Verifies the cross-sector consistency and emergent multi-force laws of all four
surviving macroscopic sectors from Probes 19-24 on a flat rigid-slab (W = 0,
alpha_w = 0) brane:
  1. Gravity: Flat rigid-slab (W = 0, alpha_w = 0) Teleparallel TEGR (kap = 0,
     or Stage 1's tiny kap > 0 << 1e-30 m^2) with Levi-Civita spin connection
     (xi = 1) for exact local Lorentz invariance and Dirac self-adjointness.
  2. Electromagnetism: 5D smooth dual-Meissner (PMC-confined) U(1) gauge field
     A_M(x, w) on the asymmetric Geometry-3 slab Z(w).
  3. Fermionic & Charged Matter: 5D bilayer +/-w spin-1/2 chiral Dirac fermions
     and relativistic U(1)-charged self-bound 3D Q-ball knots minimally coupled
     to the SAME coframe e^a_mu and SAME gauge field A_M.
  4. Resting-Medium Compensation: Algebraic 4-form Volovik q-condensate canceling
     static UV resting-medium + bulk-pressure weight (Lambda_bare < 0) via free
     integration constant q_* = sqrt(-2 Lambda_bare) at zero fifth-force leakage.

Explicit macroscopic-EFT inputs (NOT derived from 4D-grain microphysics in Stage 2;
microscopic derivation belongs to Stage 3):
  - Gravitational constant G, elementary U(1) gauge coupling q_e (or alpha_EM),
    and the 4-form integration constant / boundary value q_* = sqrt(-2 Lambda_bare)
    (local 4-form EoM enforces q = const without dynamically forcing q = q_*).

Scope & standing rules enforced:
  1. Coupled sector derivations & coupling hand-off: P25A constructs one coupled
     curved spherical matter + Maxwell + 4-form Lagrangian L_sph, derives J^0,
     curved Gauss law, charged scalar EoM, 4-form constancy, AND T_mat, T_EM, T_4f
     directly by metric differentiation dL/d(A_m, B_m, C_m), proving ON-SHELL
     covariant Lorentz force nabla_mu T^mu_r(mat) = F_{r0} J^0 and total stress-
     energy conservation with zero identical-term cancellation. Linearized 4D
     TEGR + Maxwell + linear scalar coupling derives the weak-field Poisson &
     gravitomagnetic couplings and passes them directly into P25B. The 4D/5D
     Dirac sector is verified separately in P25A Part 3 and P25C.
  2. Full densitized 3-tetrad local-Lorentz proof on an arbitrary spatially varying
     4-spinor chi(x,y,z) at O(eps), plus exact stationary rotation-symmetric ZAMO
     potential A_0 = g_{0i} A_i (canceling E_loc through O(eps) in this shift
     geometry, not a general gauge transformation) yielding H = alpha.Pi + beta m
     + (B_g/2)(L_z + xi S_z) used in P25C.
  3. Paired PASS and MUST-FAIL broken controls run through the exact same solvers
     (c3=+1 Type-2 teleparallel & kinetic-q alpha_c=0.25 at fixed bare G, flexing
     slab alpha_w=1, xi=0 spin-connection disabled WITH full orbital metric shift
     retained, and altered bulk-Higgs broken-dual-Meissner photon Sturm-Liouville).
  4. Zero AST Assert statements, zero unread named locals, zero standalone
     `_ = ...` assignments, zero direct RNG calls, zero NumPy/SciPy runtime RNG
     calls, and zero Python runtime warnings captured during execution.
  5. Single shared acceptance predicate between production pass checks and strict
     offline JSON validation.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import numpy as np
import numpy.polynomial.chebyshev as np_cheb
import scipy.integrate as spi
import scipy.linalg as sla
import scipy.special as spsp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe25_3d_unified_master_action_forces_results.json"
STDOUT_TXT = RESULTS_DIR / "probe25_3d_unified_master_action_forces_stdout.txt"

PROBE_VERSION = "probe25_v3"

# Shared constants for P25B (Two-body coupled TEGR + Maxwell Q-balls & Landau-gauge wavepacket)
P25B_G_TWOBODY = 2.0e-5
P25B_R0 = 14.0
P25B_R0_ALT = 12.0
P25B_W1 = 0.85
P25B_W2 = 0.78
P25B_DT_PAIR = 0.06
P25B_NSTEPS_PAIR = 120
P25B_ALPHA_C_KILL = 0.25

P25B_LG_M = 1.0
P25B_LG_Q = 1.0
P25B_LG_KY = 0.75
P25B_LG_BZ = 0.005
P25B_LG_SIGMA = 5.0
P25B_LG_SIGMA_WIDE = 7.0
P25B_LG_L = 64.0
P25B_LG_NX = 256
P25B_LG_TEND = 5.0

# Shared constants for P25C (5D Geometry-3 KK-photon force & live 5D bilayer Dirac hover/precession)
P25C_NW_GEO3 = 55
P25C_NW_GEO3_FINE = 91
P25C_LW_GEO3 = 6.0
P25C_H0_GEO3 = 2.0
P25C_DW_GEO3 = 0.20
P25C_H_SLAB = 3.2
P25C_NSL_BASE = 320
P25C_NSL_FINE = 640
P25C_LEP_LAMBDA_TEV = 10.0
P25C_BROKEN_MEISSNER_MBULK2 = 200.0

P25C_W_SCALE_MILL = 80.0
P25C_NW_MILL = 55
P25C_NZ_MILL = 141
P25C_LZ_MILL = 44.0
P25C_SIG_Z_MILL = 4.5
P25C_G_MILL = 2.0e-3
P25C_DT_MILL = 0.01
P25C_NSTEPS_MILL = 400

P25C_QB_PREC_WEAK = 2.0e-5
P25C_QB_PREC_REL = 2.0e-4
P25C_T_PREC = 2000.0
P25C_NFOCK_PREC = 7
P25C_NFOCK_PREC_FINE = 10


def compute_script_sha256() -> str:
    return hashlib.sha256(SCRIPT_PATH.read_bytes()).hexdigest()


def _is_bool(val: Any) -> bool:
    return isinstance(val, bool)


def _is_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def _sym_zero(expr: sp.Expr) -> bool:
    return sp.simplify(expr) == 0


# =============================================================================
# MODULE P25A: RAW FOUR-SECTOR UNIFIED MASTER ACTION DERIVATION (SYMPY)
# =============================================================================

def run_p25a() -> Dict[str, Any]:
    """
    Derive all four surviving sectors and their coupled force laws from raw
    SymPy Lagrangians and matrices (explicit EFT inputs: G, q_e, Lambda_bare):
      1. Coupled curved spherical 4-sector Lagrangian L_master = L_EM + L_mat + L_4form:
         derives J^0 = (1/sqrt(-g)) dL_mat/dA_0, curved Gauss law EL(A_0) = 0,
         charged scalar PDE EL(R) = 0, algebraic 4-form constancy d_r(q) = 0
         (noting q_* is a constant integration/boundary choice), and proves ON-SHELL
         (substituting EL(R) = 0 and EL(A_0) = 0, ZERO identical-term cancellation!)
         both nabla_mu T^mu_r(mat) = F_{r0} J^0 and nabla_mu (T_mat + T_EM + T_4f)^mu_r = 0.
      2. Linearized 4x4 TEGR + gravitomagnetic h_{0i} + Maxwell + broken controls
         (c3 = +1 Type-2, kinetic-q Brans-Dicke alpha_c = 1/4) sourced by the SAME
         scalar stress-energy density derived from dL_mat/dPhi, dL_mat/dPsi,
         exporting exact derived Poisson coefficients directly into P25B.
      3. Full densitized 3-tetrad local-Lorentz-invariance proof on an arbitrary
         spatially varying 4-spinor chi(x, y, z) with BOTH static gravity gz*z AND
         gravitomagnetic shift g_{0x} = +(Bgz/2)y, g_{0y} = -(Bgz/2)x: proves
         Hermiticity of W and C^j, formal self-adjointness at xi = 1 (and broken
         self-adjointness at xi = 0), and EXACT term-for-term equality of
         H_canon chi(x,y,z) across all three tetrads at xi = 1 (with g_grav = 1,
         orbital +(Bgz/2) L_z, static +m gz z, and Weyl redshift {gz z, alpha.p}),
         vs. frame-dependent g_grav in {0, 1, 2} at xi = 0.
      4. Exact ZAMO zero-local-electric-field gauge potential A_0 = g_{0i} A_i
         proving F_{hat0 hati} = 0, e_0^mu A_mu = 0, and exact Landau ladder
         identity L_z = x p_y - y p_x = b^dag b - a^dag a; plus exact Pauli-square
         g_EM = 2, Millikan hover E_hover = m g / q_e, and Landau v x B vs v x B_g.
    """
    t, x, y, z, r = sp.symbols("t x y z r", real=True)
    G, eps, qe, m, w_s = sp.symbols("G eps qe m w_s", positive=True)
    c3_s = sp.Symbol("c3_s", real=True)
    coords = [t, x, y, z]
    eta = sp.diag(-1, 1, 1, 1)

    # --- 1. Single coupled curved spherical Lagrangian L_sph = L_EM + L_mat + L_4form ---
    # Metric: ds^2 = -A_m(r) dt^2 + B_m(r) dr^2 + C_m(r) (dtheta^2 + sin^2(theta) dphi^2),
    # keeping C_m(r) free during metric variation dL/d(A_m, B_m, C_m) and setting C_m = r^2 after!
    A_m = sp.Function("A_m")(r)
    B_m = sp.Function("B_m")(r)
    C_m = sp.Function("C_m")(r)
    A0_r = sp.Function("A0_r")(r)  # A_0 = -phi_E(r)
    R_r = sp.Function("R_r")(r)    # Phi_s(t, r) = R(r) exp(-i w_s t)
    U_fn = sp.Function("U_fn")     # Arbitrary nonlinear Q-ball potential U(|Phi_s|^2)
    C4_r = sp.Function("C4_r")(r)  # 4-form gauge potential C_{t theta phi}(r) -> F_{r t theta phi} = d_r C4
    Lam_b = sp.Symbol("Lam_b", negative=True)  # Negative bare vacuum tension -> real 4-form root q_* = sqrt(-2 Lam_b) > 0

    sqrt_mg_c = sp.sqrt(A_m * B_m) * C_m
    sqrt_mg_s = sp.sqrt(A_m * B_m) * (r ** 2)
    dR = sp.diff(R_r, r)
    dA0 = sp.diff(A0_r, r)
    dC4 = sp.diff(C4_r, r)

    # Raw sector Lagrangians on the SAME curved spherical metric:
    L_mat_c = sqrt_mg_c * (((w_s + qe * A0_r) ** 2) * (R_r ** 2) / A_m - (dR ** 2) / B_m - U_fn(R_r ** 2))
    L_em_c = sp.Rational(1, 2) * sqrt_mg_c * (dA0 ** 2) / (A_m * B_m)
    L_4f_c = sqrt_mg_c * (-Lam_b + sp.Rational(1, 2) * ((dC4 / sqrt_mg_c) ** 2))

    # Derive T^0_0, T^r_r, T^th_th DIRECTLY by metric variation of each sector in L_sph = L_mat + L_EM + L_4f:
    # In (-,+,+,+): T^mu_nu = +(2 / sqrt(-g)) g_{nu alpha} dL / d g_{mu alpha}
    # For g_{00} = -A_m, g_{rr} = B_m, g_{th th} = C_m, g_{ph ph} = C_m sin^2(th):
    #   T^0_0 = +(2 A_m / sqrt(-g)) dL/dA_m, T^r_r = +(2 B_m / sqrt(-g)) dL/dB_m, T^th_th = +(C_m / sqrt(-g)) dL/dC_m.
    def _T_mix_from_metric_var(L_c: sp.Expr) -> Tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (
            sp.simplify((2 * A_m / sqrt_mg_c) * sp.diff(L_c, A_m)).subs(C_m, r ** 2),
            sp.simplify((2 * B_m / sqrt_mg_c) * sp.diff(L_c, B_m)).subs(C_m, r ** 2),
            sp.simplify((C_m / sqrt_mg_c) * sp.diff(L_c, C_m)).subs(C_m, r ** 2),
        )

    Tmat_00_m, Tmat_rr_m, Tmat_tt_m = _T_mix_from_metric_var(L_mat_c)
    Tem_00_m, Tem_rr_m, Tem_tt_m = _T_mix_from_metric_var(L_em_c)
    T4f_00_raw, T4f_rr_raw, T4f_tt_raw = _T_mix_from_metric_var(L_4f_c)

    # Set C_m = r^2 for radial Euler-Lagrange variations of L_sph = L_em + L_mat + L_4f:
    L_mat_sph = L_mat_c.subs(C_m, r ** 2)
    L_em_sph = L_em_c.subs(C_m, r ** 2)
    L_4f_sph = L_4f_c.subs(C_m, r ** 2)
    L_master_sph = L_em_sph + L_mat_sph + L_4f_sph

    J0_up_sph = sp.simplify(sp.diff(L_mat_sph, A0_r) / sqrt_mg_s)
    EL_A0_sph = sp.simplify((sp.diff(L_master_sph, A0_r) - sp.diff(sp.diff(L_master_sph, dA0), r)) / sqrt_mg_s)
    EL_R_sph = sp.simplify((sp.diff(L_master_sph, R_r) - sp.diff(sp.diff(L_master_sph, dR), r)) / sqrt_mg_s)
    EL_C4_sph = sp.simplify(sp.diff(L_master_sph, C4_r) - sp.diff(sp.diff(L_master_sph, dC4), r))
    q_field_expr = dC4 / sqrt_mg_s
    four_form_eom_const_exact = _sym_zero(EL_C4_sph + sp.diff(q_field_expr, r))

    # Substitute constant on-shell 4-form q_field = q_c > 0 into metric-varied T4f:
    q_c = sp.Symbol("q_c", positive=True)
    T4f_00_m = sp.simplify(T4f_00_raw.subs(dC4, q_c * sqrt_mg_s))
    T4f_rr_m = sp.simplify(T4f_rr_raw.subs(dC4, q_c * sqrt_mg_s))
    T4f_tt_m = sp.simplify(T4f_tt_raw.subs(dC4, q_c * sqrt_mg_s))
    rho_4f_expr = sp.simplify(-T4f_00_m)
    q_star_root = sp.sqrt(-2 * Lam_b)
    four_form_zero_contamination_exact = bool(
        four_form_eom_const_exact
        and q_star_root.is_real is True
        and _sym_zero(T4f_00_m - T4f_rr_m)
        and _sym_zero(T4f_00_m - T4f_tt_m)
        and _sym_zero(rho_4f_expr - (Lam_b + sp.Rational(1, 2) * (q_c ** 2)))
        and _sym_zero(rho_4f_expr.subs(q_c, q_star_root))
    )

    # Exact covariant divergence nabla_mu T^mu_r on static spherical metric (ZERO hand cancellation!):
    dA_m = sp.diff(A_m, r)
    def _cov_div_r_mix(T00: sp.Expr, Trr: sp.Expr, Ttt: sp.Expr) -> sp.Expr:
        return sp.simplify(
            sp.diff(Trr, r) + (dA_m / (2 * A_m) + 2 / r) * Trr - (dA_m / (2 * A_m)) * T00 - (2 / r) * Ttt
        )

    div_mat_r = _cov_div_r_mix(Tmat_00_m, Tmat_rr_m, Tmat_tt_m)
    div_em_r = _cov_div_r_mix(Tem_00_m, Tem_rr_m, Tem_tt_m)
    div_4f_r = _cov_div_r_mix(T4f_00_m, T4f_rr_m, T4f_tt_m)

    # Substitute ON-SHELL scalar EoM (EL_R_sph = 0 -> R'') and Maxwell Gauss law (EL_A0_sph = 0 -> A0''):
    R_rr_sol = sp.solve(EL_R_sph, sp.diff(R_r, r, 2))[0]
    A0_rr_sol = sp.solve(EL_A0_sph, sp.diff(A0_r, r, 2))[0]
    div_mat_onshell = sp.simplify(div_mat_r.subs(sp.diff(R_r, r, 2), R_rr_sol))
    div_em_onshell = sp.simplify(div_em_r.subs(sp.diff(A0_r, r, 2), A0_rr_sol))
    F_r0_sph = dA0
    lorentz_force_cov_r = sp.simplify(F_r0_sph * J0_up_sph)
    curved_4sector_lorentz_exact = bool(
        _sym_zero(div_4f_r)
        and _sym_zero(div_mat_onshell - lorentz_force_cov_r)
        and _sym_zero(div_em_onshell + lorentz_force_cov_r)
        and _sym_zero(div_mat_onshell + div_em_onshell + div_4f_r)
    )

    # Verify weak-field linear matter coupling emerges directly from L_mat_sph under
    # A_m = 1 + 2 eps Ph_0, B_m = 1 - 2 eps Ps_0, r_phys = (1 - eps Ps_0) r (so sqrt(-g) = (1 + eps Ph_0 - 3 eps Ps_0) r^2):
    Ph_0, Ps_0 = sp.symbols("Ph_0 Ps_0", real=True)
    L_mat_wf = (
        (1 + eps * Ph_0 - 3 * eps * Ps_0)
        * (((w_s + qe * A0_r) ** 2) * (R_r ** 2) / (1 + 2 * eps * Ph_0) - (dR ** 2) / (1 - 2 * eps * Ps_0) - U_fn(R_r ** 2))
    )
    L_mat_wf_1 = sp.expand(sp.series(L_mat_wf, eps, 0, 2).removeO()).coeff(eps, 1)
    T00_flat_derived = sp.expand(((w_s + qe * A0_r) ** 2) * (R_r ** 2) + dR ** 2 + U_fn(R_r ** 2))
    Tii_flat_derived = sp.expand(3 * ((w_s + qe * A0_r) ** 2) * (R_r ** 2) - dR ** 2 - 3 * U_fn(R_r ** 2))
    # Linearized scalar coupling MUST equal -Ph_0 * T00_flat_derived - Ps_0 * Tii_flat_derived identically!
    matter_linear_coupling_exact = _sym_zero(L_mat_wf_1 - (-Ph_0 * T00_flat_derived - Ps_0 * Tii_flat_derived))

    # --- 2. Raw 4x4 linearized TEGR + gravitomagnetic + Maxwell + broken controls ---
    Ph = sp.Function("Ph")(x, y)
    Ps = sp.Function("Ps")(x, y)
    hx = sp.Function("hx")(x, y)
    hy = sp.Function("hy")(x, y)
    phiE = sp.Function("phiE")(x, y)
    Ax = sp.Function("Ax")(x, y)
    Ay = sp.Function("Ay")(x, y)

    e_lin = sp.Matrix([
        [1 + eps * Ph, 0, 0, 0],
        [-eps * hx, 1 - eps * Ps, 0, 0],
        [-eps * hy, 0, 1 - eps * Ps, 0],
        [0, 0, 0, 1 - eps * Ps],
    ])
    T_lmn = [
        [
            [
                eta[l, l] * (sp.diff(e_lin[l, n_i], coords[m_i]) - sp.diff(e_lin[l, m_i], coords[n_i]))
                for n_i in range(4)
            ]
            for m_i in range(4)
        ]
        for l in range(4)
    ]
    T_quad_1 = sp.Integer(0)
    T_quad_2 = sp.Integer(0)
    for l in range(4):
        for m_i in range(4):
            for n_i in range(4):
                wt = eta[l, l] * eta[m_i, m_i] * eta[n_i, n_i]
                T_quad_1 += wt * (T_lmn[l][m_i][n_i] ** 2)
                T_quad_2 += wt * T_lmn[l][m_i][n_i] * T_lmn[n_i][m_i][l]
    T_vec_sq = sp.Integer(0)
    for m_i in range(4):
        v_m = sum(eta[l, l] * T_lmn[l][l][m_i] for l in range(4))
        T_vec_sq += eta[m_i, m_i] * (v_m ** 2)

    T_c3 = sp.Rational(1, 4) * T_quad_1 + sp.Rational(1, 2) * T_quad_2 + c3_s * T_vec_sq
    L_grav_c3 = sp.expand(-T_c3 / (16 * sp.pi * G)).coeff(eps, 2)
    L_tegr = sp.expand(L_grav_c3.subs(c3_s, -1))
    L_c3pos = sp.expand(L_grav_c3.subs(c3_s, +1))

    A_vec = [-phiE, Ax, Ay, sp.Integer(0)]
    L_em = sp.Integer(0)
    for m_i in range(4):
        for n_i in range(4):
            Fmn = sp.diff(A_vec[n_i], coords[m_i]) - sp.diff(A_vec[m_i], coords[n_i])
            L_em += -sp.Rational(1, 4) * eta[m_i, m_i] * eta[n_i, n_i] * (Fmn ** 2)
    L_em = sp.expand(L_em)

    def _el2d(Lag: sp.Expr, fn: sp.Expr) -> sp.Expr:
        return sp.simplify(
            sp.diff(Lag, fn)
            - sp.diff(sp.diff(Lag, sp.diff(fn, x)), x)
            - sp.diff(sp.diff(Lag, sp.diff(fn, y)), y)
        )

    def _lap2d(fn: sp.Expr) -> sp.Expr:
        return sp.diff(fn, x, 2) + sp.diff(fn, y, 2)

    # Combine gravity + EM + linear matter coupling (-Ph T00 - Ps Tii - hx T0x - hy T0y - phiE rhoe + Ax Jx + Ay Jy)
    # where (-Ph T00 - Ps Tii) was just derived from L_mat_wf_1 above!
    T00_s, Tii_s, T0x_s, rhoe_s, Jx_s = sp.symbols("T00_s Tii_s T0x_s rhoe_s Jx_s", real=True)
    L_int_lin = -Ph * T00_s - Ps * Tii_s - hx * T0x_s - phiE * rhoe_s + Ax * Jx_s
    L_tot_tegr = L_tegr + L_em + L_int_lin
    L_tot_c3pos = L_c3pos + L_em + L_int_lin

    lp_Ph, lp_Ps = sp.symbols("lp_Ph lp_Ps", real=True)
    sol_tegr_po = sp.solve(
        [
            _el2d(L_tot_tegr, Ph).subs({sp.diff(Ps, x, 2): lp_Ps - sp.diff(Ps, y, 2)}),
            _el2d(L_tot_tegr, Ps).subs({sp.diff(Ph, x, 2): lp_Ph - sp.diff(Ph, y, 2), sp.diff(Ps, x, 2): lp_Ps - sp.diff(Ps, y, 2)}),
        ],
        [lp_Ph, lp_Ps],
    )
    tegr_poisson_exact = bool(
        matter_linear_coupling_exact
        and _sym_zero(sol_tegr_po[lp_Ps] - 4 * sp.pi * G * T00_s)
        and _sym_zero(sol_tegr_po[lp_Ph] - 4 * sp.pi * G * (T00_s + Tii_s))
    )
    tegr_poisson_coeff = float(sp.simplify(sol_tegr_po[lp_Ps] / (G * T00_s)))

    EL_tegr_hx = _el2d(L_tot_tegr, hx)
    EL_tegr_hy = _el2d(L_tot_tegr, hy)
    gm_hx_coul = sp.simplify(EL_tegr_hx.subs(sp.diff(hy, x, y), -sp.diff(hx, x, 2)))
    gm_hy_coul = sp.simplify(EL_tegr_hy.subs(sp.diff(hx, x, y), -sp.diff(hy, y, 2)))
    lap_hx_s = sp.Symbol("lap_hx_s", real=True)
    gm_sol = sp.solve(gm_hx_coul.subs(sp.diff(hx, x, 2), lap_hx_s - sp.diff(hx, y, 2)), lap_hx_s)[0]

    lap_Ax_s = sp.Symbol("lap_Ax_s", real=True)
    em_Ax_coul = sp.simplify(_el2d(L_tot_tegr, Ax).subs(sp.diff(Ay, x, y), -sp.diff(Ax, x, 2)))
    em_Ax_sol = sp.solve(em_Ax_coul.subs(sp.diff(Ax, x, 2), lap_Ax_s - sp.diff(Ax, y, 2)), lap_Ax_s)[0]
    lap_phiE_s = sp.Symbol("lap_phiE_s", real=True)
    em_phi_sol = sp.solve(_el2d(L_tot_tegr, phiE).subs(sp.diff(phiE, x, 2), lap_phiE_s - sp.diff(phiE, y, 2)), lap_phiE_s)[0]
    maxwell_poisson_coeff = float(sp.simplify(-em_phi_sol / rhoe_s))

    gm_and_maxwell_exact = bool(
        _sym_zero(gm_sol - (-16 * sp.pi * G * T0x_s))
        and _sym_zero(gm_hy_coul + _lap2d(hy) / (16 * sp.pi * G))
        and _sym_zero(em_phi_sol - (-rhoe_s))
        and _sym_zero(em_Ax_sol - (-Jx_s))
        and _sym_zero(_el2d(L_tot_tegr, Ay).subs(sp.diff(Ax, x, y), -sp.diff(Ay, y, 2)) - _lap2d(Ay))
    )

    sol_c3_po = sp.solve(
        [
            _el2d(L_tot_c3pos, Ph).subs({sp.diff(Ph, x, 2): lp_Ph - sp.diff(Ph, y, 2), sp.diff(Ps, x, 2): lp_Ps - sp.diff(Ps, y, 2)}),
            _el2d(L_tot_c3pos, Ps).subs({sp.diff(Ph, x, 2): lp_Ph - sp.diff(Ph, y, 2), sp.diff(Ps, x, 2): lp_Ps - sp.diff(Ps, y, 2)}),
        ],
        [lp_Ph, lp_Ps],
    )
    c3_pos_poisson_exact = bool(
        _sym_zero(sol_c3_po[lp_Ph] - 4 * sp.pi * G * (sp.Rational(3, 2) * T00_s + sp.Rational(1, 2) * Tii_s))
        and _sym_zero(sol_c3_po[lp_Ps] - 4 * sp.pi * G * (sp.Rational(1, 2) * T00_s + sp.Rational(1, 2) * Tii_s))
    )
    c3_pos_newton_boost = float(sp.simplify(sol_c3_po[lp_Ph].subs(Tii_s, 0) / (4 * sp.pi * G * T00_s)))
    c3_pos_tii_coeff = float(sp.simplify(sol_c3_po[lp_Ph].subs(T00_s, 0) / (4 * sp.pi * G * Tii_s)))
    c3_pos_psi_t00_coeff = float(sp.simplify(sol_c3_po[lp_Ps].subs(Tii_s, 0) / (4 * sp.pi * G * T00_s)))
    c3_pos_psi_tii_coeff = float(sp.simplify(sol_c3_po[lp_Ps].subs(T00_s, 0) / (4 * sp.pi * G * Tii_s)))

    # Massless kinetic-q scalar Brans-Dicke control (postulated Jordan conformal coupling at alpha_c = 1/4):
    ac_s = sp.Symbol("ac_s", positive=True)
    s_f = sp.Function("s_f")(x, y)
    L_s_bd = -(sp.diff(s_f, x) ** 2 + sp.diff(s_f, y) ** 2) / (4 * sp.pi * G * ac_s) - s_f * (T00_s - Tii_s)
    lp_s = sp.Symbol("lp_s", real=True)
    sol_s_bd = sp.solve(_el2d(L_s_bd, s_f).subs(sp.diff(s_f, x, 2), lp_s - sp.diff(s_f, y, 2)), lp_s)[0]
    lp_Phi_J = sp.simplify(sol_tegr_po[lp_Ph] + sol_s_bd)
    lp_Psi_J = sp.simplify(sol_tegr_po[lp_Ps] - sol_s_bd)
    bd_boost_expr = sp.simplify(lp_Phi_J.subs(Tii_s, 0) / (4 * sp.pi * G * T00_s))
    bd_gamma_expr = sp.simplify(lp_Psi_J.subs(Tii_s, 0) / lp_Phi_J.subs(Tii_s, 0))
    kinetic_q_bd_exact = bool(
        _sym_zero(bd_boost_expr - (1 + ac_s / 2))
        and _sym_zero(bd_gamma_expr - (1 - ac_s / 2) / (1 + ac_s / 2))
    )
    kinetic_q_boost_val = float(bd_boost_expr.subs(ac_s, sp.Rational(1, 4)))
    kinetic_q_gamma_val = float(bd_gamma_expr.subs(ac_s, sp.Rational(1, 4)))
    kinetic_q_phi_tii_coeff = float(sp.simplify(lp_Phi_J.subs(T00_s, 0) / (4 * sp.pi * G * Tii_s)).subs(ac_s, sp.Rational(1, 4)))
    kinetic_q_psi_t00_coeff = float(sp.simplify(lp_Psi_J.subs(Tii_s, 0) / (4 * sp.pi * G * T00_s)).subs(ac_s, sp.Rational(1, 4)))
    kinetic_q_psi_tii_coeff = float(sp.simplify(lp_Psi_J.subs(T00_s, 0) / (4 * sp.pi * G * Tii_s)).subs(ac_s, sp.Rational(1, 4)))

    # --- 3. Full Densitized 3-Tetrad Proof on Spatially Varying Spinor chi(x, y, z) ---
    gz, Ez, Bz, Bgz, xi = sp.symbols("gz Ez Bz Bgz xi", real=True)
    Ph_u = gz * z
    g0x_u = +sp.Rational(1, 2) * Bgz * y
    g0y_u = -sp.Rational(1, 2) * Bgz * x

    I2, Z2 = sp.eye(2), sp.zeros(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    gam = [
        sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, sx), sp.Matrix.hstack(-sx, Z2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, sy), sp.Matrix.hstack(-sy, Z2)),
        sp.Matrix.vstack(sp.Matrix.hstack(Z2, sz), sp.Matrix.hstack(-sz, Z2)),
    ]
    gam_low = [eta[a, a] * gam[a] for a in range(4)]
    Sig_z = sp.Matrix.vstack(sp.Matrix.hstack(sz, Z2), sp.Matrix.hstack(Z2, sz))

    # Three gauge-equivalent tetrads e^a_mu giving the EXACT SAME metric
    # ds^2 = -(1 + 2 eps gz z) dt^2 + 2 eps g0x dx dt + 2 eps g0y dy dt + (1 - 2 eps gz z) dvec(x)^2:
    tetrads = {
        "schwinger_time_gauge": sp.Matrix([
            [1 + eps * Ph_u, 0, 0, 0],
            [eps * g0x_u, 1 - eps * Ph_u, 0, 0],
            [eps * g0y_u, 0, 1 - eps * Ph_u, 0],
            [0, 0, 0, 1 - eps * Ph_u],
        ]),
        "symmetric_tetrad": sp.Matrix([
            [1 + eps * Ph_u, -sp.Rational(1, 2) * eps * g0x_u, -sp.Rational(1, 2) * eps * g0y_u, 0],
            [sp.Rational(1, 2) * eps * g0x_u, 1 - eps * Ph_u, 0, 0],
            [sp.Rational(1, 2) * eps * g0y_u, 0, 1 - eps * Ph_u, 0],
            [0, 0, 0, 1 - eps * Ph_u],
        ]),
        "shift_in_e0": sp.Matrix([
            [1 + eps * Ph_u, -eps * g0x_u, -eps * g0y_u, 0],
            [0, 1 - eps * Ph_u, 0, 0],
            [0, 0, 1 - eps * Ph_u, 0],
            [0, 0, 0, 1 - eps * Ph_u],
        ]),
    }

    g_target = sp.Matrix([
        [-(1 + 2 * eps * Ph_u), eps * g0x_u, eps * g0y_u, 0],
        [eps * g0x_u, 1 - 2 * eps * Ph_u, 0, 0],
        [eps * g0y_u, 0, 1 - 2 * eps * Ph_u, 0],
        [0, 0, 0, 1 - 2 * eps * Ph_u],
    ])
    g_t_inv = sp.Matrix(4, 4, lambda i, j: sp.series(g_target.inv()[i, j], eps, 0, 2).removeO())
    chr_t = [[[sp.Integer(0)] * 4 for _ in range(4)] for _ in range(4)]
    for ia in range(4):
        for ib in range(4):
            for ic in range(ib, 4):
                vc = sp.Rational(1, 2) * sum(
                    g_t_inv[ia, id_]
                    * (
                        sp.diff(g_target[id_, ib], coords[ic])
                        + sp.diff(g_target[id_, ic], coords[ib])
                        - sp.diff(g_target[ib, ic], coords[id_])
                    )
                    for id_ in range(4)
                )
                chr_t[ia][ib][ic] = chr_t[ia][ic][ib] = sp.series(vc, eps, 0, 2).removeO()

    chi_vec = sp.Matrix([sp.Function(f"chi_{k}")(x, y, z) for k in range(4)])
    H_flat_chi = (
        -sp.I * (gam[0] * gam[1]) * chi_vec.diff(x)
        - sp.I * (gam[0] * gam[2]) * chi_vec.diff(y)
        - sp.I * (gam[0] * gam[3]) * chi_vec.diff(z)
        + gam[0] * m * chi_vec
    )
    # Expected full canonical O(eps) Hamiltonian on arbitrary chi(x,y,z) at xi=1:
    #   dH = (Bgz/2) L_z + (Bgz/4) Sig_z + gz m z beta + 2 gz z (-i alpha.grad) - i gz alpha_z
    a1_m, a2_m, a3_m = gam[0] * gam[1], gam[0] * gam[2], gam[0] * gam[3]
    Lz_chi = x * (-sp.I * chi_vec.diff(y)) - y * (-sp.I * chi_vec.diff(x))
    dH_expected_xi1 = sp.expand(
        sp.Rational(1, 2) * Bgz * Lz_chi
        + sp.Rational(1, 4) * Bgz * (Sig_z * chi_vec)
        + gz * z * m * (gam[0] * chi_vec)
        + 2 * gz * z * (-sp.I * a1_m * chi_vec.diff(x) - sp.I * a2_m * chi_vec.diff(y) - sp.I * a3_m * chi_vec.diff(z))
        - sp.I * gz * (a3_m * chi_vec)
    )

    tetrad_g_grav_xi1: Dict[str, float] = {}
    tetrad_g_grav_xi0: Dict[str, float] = {}
    all_metrics_same = True
    all_cov_const = True
    all_herm_and_self_adj_xi1 = True
    all_self_adj_broken_xi0 = True
    H_canon_xi1: Dict[str, sp.Matrix] = {}
    H_canon_xi0: Dict[str, sp.Matrix] = {}

    for tname, e_cov in tetrads.items():
        g_chk = sp.Matrix(4, 4, lambda i, j: sp.series((e_cov.T * eta * e_cov)[i, j], eps, 0, 2).removeO())
        if sp.simplify(g_chk - g_target) != sp.zeros(4):
            all_metrics_same = False
        e_inv_t = sp.Matrix(4, 4, lambda i, j: sp.series(e_cov.inv()[i, j], eps, 0, 2).removeO())
        sqrt_mg_t = sp.series(sp.det(e_cov), eps, 0, 2).removeO()
        e_up_t = sp.Matrix(4, 4, lambda a, mu: sum(eta[a, b] * e_inv_t[mu, b] for b in range(4)))

        G_sp_lc: List[sp.Matrix] = []
        for mu in range(4):
            M_sp = sp.zeros(4)
            for a in range(4):
                for b in range(4):
                    om_ab = sp.Integer(0)
                    for nu in range(4):
                        t1 = sp.diff(e_up_t[b, nu], coords[mu])
                        t2 = sum(chr_t[nu][mu][lam] * e_up_t[b, lam] for lam in range(4))
                        om_ab += e_cov[a, nu] * (t1 + t2)
                    om_ab = sp.series(om_ab, eps, 0, 2).removeO()
                    M_sp += -sp.Rational(1, 8) * om_ab * (gam_low[a] * gam_low[b] - gam_low[b] * gam_low[a])
            G_sp_lc.append(M_sp.applyfunc(lambda v: sp.series(v, eps, 0, 2).removeO()))

        Gam_u = [sum((e_inv_t[mu, a] * gam[a] for a in range(4)), sp.zeros(4)) for mu in range(4)]
        for mu in range(4):
            for nu in range(4):
                res_cc = (
                    sp.diff(Gam_u[nu], coords[mu])
                    + sum((chr_t[nu][mu][lam] * Gam_u[lam] for lam in range(4)), sp.zeros(4))
                    + (G_sp_lc[mu] * Gam_u[nu] - Gam_u[nu] * G_sp_lc[mu])
                ).applyfunc(lambda v: sp.series(v, eps, 0, 2).removeO())
                if res_cc != sp.zeros(4):
                    all_cov_const = False

        # Full densitized operator: W = sqrt(-g) gam^0 Gamma^0, C^j = sqrt(-g) gam^0 Gamma^j
        W_mat = (sqrt_mg_t * gam[0] * Gam_u[0]).applyfunc(lambda v: sp.series(v, eps, 0, 2).removeO())
        C_mats = [(sqrt_mg_t * gam[0] * Gam_u[j]).applyfunc(lambda v: sp.series(v, eps, 0, 2).removeO()) for j in range(1, 4)]
        S_conn = (-sp.I * xi * sqrt_mg_t * gam[0] * sum((Gam_u[mu] * G_sp_lc[mu] for mu in range(4)), sp.zeros(4))).applyfunc(
            lambda v: sp.series(v, eps, 0, 2).removeO()
        )
        dC_sum = sum((sp.diff(C_mats[j], coords[j + 1]) for j in range(3)), sp.zeros(4))
        if W_mat != W_mat.H or not all(cm == cm.H for cm in C_mats):
            all_herm_and_self_adj_xi1 = False
        if sp.simplify((S_conn - S_conn.H + sp.I * dC_sum).subs(xi, 1)) != sp.zeros(4):
            all_herm_and_self_adj_xi1 = False
        if sp.simplify((S_conn - S_conn.H + sp.I * dC_sum).subs(xi, 0)) == sp.zeros(4):
            all_self_adj_broken_xi0 = False

        # Canonical L^2(d^3x) spinor transformation chi = W^{1/2} psi on arbitrary spatially varying chi(x,y,z)
        dW = sp.simplify((W_mat - sp.eye(4)) / eps)
        W_mh = sp.eye(4) - sp.Rational(1, 2) * eps * dW
        psi_c = W_mh * chi_vec
        H_raw_psi = (
            sum((-sp.I * C_mats[j] * psi_c.applyfunc(lambda v: sp.diff(v, coords[j + 1])) for j in range(3)), sp.zeros(4, 1))
            + S_conn * psi_c
            + (sqrt_mg_t * gam[0] * m) * psi_c
        )
        H_can_chi = (W_mh * H_raw_psi).applyfunc(lambda v: sp.expand(sp.series(v, eps, 0, 2).removeO()))
        H_canon_xi1[tname] = H_can_chi.subs(xi, 1)
        H_canon_xi0[tname] = H_can_chi.subs(xi, 0)

        # Extract spin coefficient g_grav at gz = 0 from the algebraic (zero-derivative) Sig_z part of H_can_chi:
        const_subs = {sp.diff(chi_vec[k], v): 0 for k in range(4) for v in (x, y, z)}
        const_subs.update({gz: 0, m: 0, chi_vec[0]: 1, chi_vec[1]: 0, chi_vec[2]: 0, chi_vec[3]: 0})
        g_grav_expr = sp.simplify(H_can_chi[0].subs(const_subs) / (sp.Rational(1, 4) * eps * Bgz))
        tetrad_g_grav_xi1[tname] = float(g_grav_expr.subs(xi, 1))
        tetrad_g_grav_xi0[tname] = float(g_grav_expr.subs(xi, 0))

    # Verify EXACT term-for-term equality of H_canon chi(x,y,z) across ALL 3 tetrads at xi=1 (and breakdown at xi=0)
    all_tetrads_full_op_eq_xi1 = bool(
        sp.simplify((H_canon_xi1["schwinger_time_gauge"] - H_flat_chi) / eps - dH_expected_xi1) == sp.zeros(4, 1)
        and sp.simplify(H_canon_xi1["symmetric_tetrad"] - H_canon_xi1["schwinger_time_gauge"]) == sp.zeros(4, 1)
        and sp.simplify(H_canon_xi1["shift_in_e0"] - H_canon_xi1["schwinger_time_gauge"]) == sp.zeros(4, 1)
    )
    tetrads_break_xi0 = bool(
        sp.simplify(H_canon_xi0["symmetric_tetrad"] - H_canon_xi0["schwinger_time_gauge"]) != sp.zeros(4, 1)
        and sp.simplify(H_canon_xi0["shift_in_e0"] - H_canon_xi0["schwinger_time_gauge"]) != sp.zeros(4, 1)
    )

    # --- 4. Exact ZAMO E_loc = 0 proof, Landau L_z ladder identity, Pauli g_EM = 2, Millikan hover ---
    Ax_sym = -sp.Rational(1, 2) * Bz * y
    Ay_sym = +sp.Rational(1, 2) * Bz * x
    A0_zamo = sp.simplify(g0x_u * Ax_sym + g0y_u * Ay_sym)  # -(1/4) Bz Bgz (x^2 + y^2)
    A_zamo_cov = [eps * A0_zamo, Ax_sym, Ay_sym, sp.Integer(0)]
    F_zamo_cov = sp.Matrix(4, 4, lambda mu, nu: sp.diff(A_zamo_cov[nu], coords[mu]) - sp.diff(A_zamo_cov[mu], coords[nu]))
    e_sch_inv_gm = sp.Matrix([
        [1, 0, 0, 0],
        [-eps * g0x_u, 1, 0, 0],
        [-eps * g0y_u, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    F_zamo_loc = sp.Matrix(4, 4, lambda a, b: sp.series((e_sch_inv_gm.T * F_zamo_cov * e_sch_inv_gm)[a, b], eps, 0, 2).removeO())
    e0_dot_A_zamo = sp.simplify(sum(e_sch_inv_gm[mu, 0] * A_zamo_cov[mu] for mu in range(4)))
    # Verify exact Landau guiding-center identity L_z = x p_y - y p_x = b^dag b - a^dag a:
    px_s, py_s, qB_p = sp.symbols("px_s py_s qB_p", real=True, positive=True)
    Pix_s = px_s + sp.Rational(1, 2) * qB_p * y
    Piy_s = py_s - sp.Rational(1, 2) * qB_p * x
    Xg_s = sp.Rational(1, 2) * x + py_s / qB_p
    Yg_s = sp.Rational(1, 2) * y - px_s / qB_p
    Lz_ladder_diff = sp.simplify(sp.Rational(1, 2) * qB_p * (Xg_s ** 2 + Yg_s ** 2) - (Pix_s ** 2 + Piy_s ** 2) / (2 * qB_p) - (x * py_s - y * px_s))
    zamo_eloc_and_ladder_exact = bool(
        F_zamo_loc == sp.Matrix([[0, 0, 0, 0], [0, 0, Bz, 0], [0, -Bz, 0, 0], [0, 0, 0, 0]])
        and _sym_zero(e0_dot_A_zamo)
        and _sym_zero(Lz_ladder_diff)
    )

    # Exact Pauli square -> g_EM = 2 and Millikan hover E_hover = m g / q_e:
    psi_f = sp.Function("psi_f")(x, y)
    def _apply_pauli_pi(vec: sp.Matrix) -> sp.Matrix:
        dx_v = vec.applyfunc(lambda v: -sp.I * sp.diff(v, x))
        dy_v = vec.applyfunc(lambda v: -sp.I * sp.diff(v, y) - qe * Bz * x * v)
        return sp.expand(sx * dx_v + sy * dy_v)

    sq_up = sp.simplify(_apply_pauli_pi(_apply_pauli_pi(sp.Matrix([psi_f, 0]))))
    sq_dn = sp.simplify(_apply_pauli_pi(_apply_pauli_pi(sp.Matrix([0, psi_f]))))
    em_spin_diff = sp.simplify((sq_up[0] - sq_dn[1]) / (2 * m * psi_f))
    g_em_derived = sp.simplify(-em_spin_diff / (qe * Bz / (2 * m)))
    E_hover_sol = sp.solve(sp.diff(m * gz * z - qe * Ez * z, z), Ez)[0]
    dirac_3tetrad_and_em_exact = bool(
        all_metrics_same
        and all_cov_const
        and all_herm_and_self_adj_xi1
        and all_self_adj_broken_xi0
        and all_tetrads_full_op_eq_xi1
        and tetrads_break_xi0
        and zamo_eloc_and_ladder_exact
        and all(abs(v - 1.0) < 1.0e-14 for v in tetrad_g_grav_xi1.values())
        and abs(tetrad_g_grav_xi0["schwinger_time_gauge"] - 0.0) < 1.0e-14
        and abs(tetrad_g_grav_xi0["symmetric_tetrad"] - 1.0) < 1.0e-14
        and abs(tetrad_g_grav_xi0["shift_in_e0"] - 2.0) < 1.0e-14
        and _sym_zero(g_em_derived - 2)
        and _sym_zero(E_hover_sol - m * gz / qe)
    )

    # --- 5. Exact Landau-gauge relativistic charged scalar v x B vs. v x B_g law ---
    kx_s, ky_s, om_s = sp.symbols("kx_s ky_s om_s", real=True)
    hy_lg = eps * Bgz * x
    Ay_lg = Bz * x
    g_lg = sp.Matrix([[-1, 0, -hy_lg], [0, 1, 0], [-hy_lg, 0, 1]])
    gi_lg = g_lg.inv().applyfunc(lambda v: sp.series(v, eps, 0, 2).removeO())
    k_cov = sp.Matrix([-om_s, kx_s, ky_s - qe * Ay_lg])
    disp_lg = sp.expand(-(k_cov.T * gi_lg * k_cov)[0, 0] - m ** 2)
    om_roots = sp.solve(disp_lg, om_s)
    om_pos_r = om_roots[1] if sp.simplify(om_roots[1].subs({x: 0, eps: 0, kx_s: 0, ky_s: 0}) - m) == 0 else om_roots[0]
    om_neg_r = om_roots[0] if om_pos_r == om_roots[1] else om_roots[1]
    E_plus_lg = sp.simplify(sp.series(om_pos_r, eps, 0, 2).removeO())
    E_anti_lg = sp.simplify(sp.series((-om_neg_r).subs({kx_s: -kx_s, ky_s: -ky_s}), eps, 0, 2).removeO())
    E0_lg = sp.sqrt(ky_s ** 2 + m ** 2)
    Fx_plus_lg = sp.simplify(-sp.diff(E_plus_lg, x).subs({x: 0, kx_s: 0}))
    Fx_anti_lg = sp.simplify(-sp.diff(E_anti_lg, x).subs({x: 0, kx_s: 0}))
    landau_vxb_vxbg_exact = bool(
        _sym_zero(Fx_plus_lg / E0_lg - ((qe / E0_lg) * (ky_s / E0_lg) * Bz - eps * (ky_s / E0_lg) * Bgz))
        and _sym_zero(Fx_anti_lg / E0_lg - (-(qe / E0_lg) * (ky_s / E0_lg) * Bz - eps * (ky_s / E0_lg) * Bgz))
    )

    out: Dict[str, Any] = {
        "module": "P25A",
        "passed": False,
        "sympy": {
            "tegr_poisson_exact": tegr_poisson_exact,
            "gm_and_maxwell_exact": gm_and_maxwell_exact,
            "c3_pos_poisson_exact": c3_pos_poisson_exact,
            "four_form_zero_contamination_exact": four_form_zero_contamination_exact,
            "kinetic_q_bd_exact": kinetic_q_bd_exact,
            "curved_4sector_lorentz_exact": curved_4sector_lorentz_exact,
            "dirac_3tetrad_and_em_exact": dirac_3tetrad_and_em_exact,
            "landau_vxb_vxbg_exact": landau_vxb_vxbg_exact,
        },
        "derived_couplings": {
            "tegr_poisson_coeff": tegr_poisson_coeff,
            "maxwell_poisson_coeff": maxwell_poisson_coeff,
            "c3_pos_newton_boost": c3_pos_newton_boost,
            "c3_pos_tii_coeff": c3_pos_tii_coeff,
            "c3_pos_psi_t00_coeff": c3_pos_psi_t00_coeff,
            "c3_pos_psi_tii_coeff": c3_pos_psi_tii_coeff,
            "kinetic_q_boost_val": kinetic_q_boost_val,
            "kinetic_q_gamma_val": kinetic_q_gamma_val,
            "kinetic_q_phi_tii_coeff": kinetic_q_phi_tii_coeff,
            "kinetic_q_psi_t00_coeff": kinetic_q_psi_t00_coeff,
            "kinetic_q_psi_tii_coeff": kinetic_q_psi_tii_coeff,
        },
        "g_em_derived": float(g_em_derived),
        "tetrad_g_grav_xi1": tetrad_g_grav_xi1,
        "tetrad_g_grav_xi0": tetrad_g_grav_xi0,
    }
    out["passed"] = _check_p25a_acceptance(out)
    return out


# =============================================================================
# MODULE P25B: LIVE COUPLED TWO-BODY GRAVITY + EM + MAGNETIC/GM WAVEPACKET LAB
# =============================================================================

def _solve_3d_qballs_chebyshev(
    r_grid: np.ndarray, r_max: float = 35.0, n_even: int = 160, alpha: float = 2.4
) -> Dict[float, Tuple[float, float, np.ndarray, np.ndarray]]:
    """
    Pure-NumPy global C^inf even-Chebyshev collocation solver for 3D Q-ball knots
    f'' + (2/r) f' + (w^2 - 1) f + 2 f^3 - f^5 = 0 on [0, r_max].
    """
    n_full = 2 * n_even
    k = np.arange(n_full + 1, dtype=np.float64)
    u_full = -np.cos(math.pi * k / n_full)
    c = np.ones(n_full + 1, dtype=np.float64)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** k
    X = np.tile(u_full[:, None], (1, n_full + 1))
    dX = X - X.T
    D_full = (c[:, None] / c[None, :]) / (dX + np.eye(n_full + 1))
    D_full -= np.diag(np.sum(D_full, axis=1))
    D2_full = D_full @ D_full

    pos_idx = np.arange(n_even, n_full + 1)
    u = u_full[pos_idx]
    du1 = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
    du2 = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
    du1[:, 0] = D_full[pos_idx, n_even]
    du2[:, 0] = D2_full[pos_idx, n_even]
    for j in range(1, n_even + 1):
        du1[:, j] = D_full[pos_idx, n_even + j] + D_full[pos_idx, n_even - j]
        du2[:, j] = D2_full[pos_idx, n_even + j] + D2_full[pos_idx, n_even - j]

    sh_a = math.sinh(alpha)
    r = r_max * np.sinh(alpha * u) / sh_a
    ru = (r_max * alpha / sh_a) * np.cosh(alpha * u)
    ruu = (r_max * alpha * alpha / sh_a) * np.sinh(alpha * u)
    D1 = du1 / ru[:, None]
    D2 = (du2 - (ruu / ru)[:, None] * du1) / ((ru * ru)[:, None])

    u_grid = np.arcsinh(sh_a * r_grid / r_max) / alpha
    ru_grid = (r_max * alpha / sh_a) * np.cosh(alpha * u_grid)

    kap0 = math.sqrt(1.0 - 0.85 * 0.85)
    f_cur = math.sqrt(1.85) * 0.95 / (1.0 + np.exp(np.clip((r - 2.0) * kap0, -60.0, 60.0)))
    out: Dict[float, Tuple[float, float, np.ndarray, np.ndarray]] = {}
    for wv in (0.85, 0.78):
        kap = math.sqrt(1.0 - wv * wv)
        L = np.zeros((n_even + 1, n_even + 1), dtype=np.float64)
        L[0, :] = 3.0 * D2[0, :]
        L[0, 0] += (wv * wv - 1.0)
        L[1:n_even, :] = D2[1:n_even, :] + (2.0 / r[1:n_even, None]) * D1[1:n_even, :]
        L[1:n_even, 1:n_even] += (wv * wv - 1.0) * np.eye(n_even - 1)
        L[n_even, :] = D1[n_even, :]
        L[n_even, n_even] += (kap + 1.0 / r_max)

        def _res(fv: np.ndarray) -> np.ndarray:
            F = L @ fv
            F[:n_even] += 2.0 * (fv[:n_even] ** 3) - (fv[:n_even] ** 5)
            return F

        for _ in range(30):
            F = _res(f_cur)
            if float(np.max(np.abs(F))) < 1.0e-13:
                break
            J = L.copy()
            J[:n_even, :n_even] += np.diag(6.0 * (f_cur[:n_even] ** 2) - 5.0 * (f_cur[:n_even] ** 4))
            df = np.linalg.solve(J, -F)
            step = 1.0
            n0 = float(np.linalg.norm(F))
            while step > 1.0e-4:
                f_try = f_cur + step * df
                if f_try[0] > 0.3 and float(np.linalg.norm(_res(f_try))) < n0:
                    f_cur = f_try
                    break
                step *= 0.5
            else:
                f_cur = f_cur + df

        f_full = np.concatenate([f_cur[::-1], f_cur[1:]])
        v_ext = np.concatenate([f_full, f_full[-2:0:-1]])
        coeffs = np.fft.rfft(v_ext).real / n_full
        coeffs[0] *= 0.5
        coeffs[-1] *= 0.5
        coeffs[1::2] = 0.0
        c1 = np_cheb.chebder(coeffs, m=1)
        c2 = np_cheb.chebder(coeffs, m=2)
        f_g = np_cheb.chebval(u_grid, coeffs)
        fp_g = np_cheb.chebval(u_grid, c1) / ru_grid
        ruu_g = (r_max * alpha * alpha / sh_a) * np.sinh(alpha * u_grid)
        fpp_g = (np_cheb.chebval(u_grid, c2) - (ruu_g / ru_grid) * np_cheb.chebval(u_grid, c1)) / (ru_grid * ru_grid)
        res_g = np.empty_like(r_grid)
        res_g[0] = 3.0 * fpp_g[0] + (wv * wv - 1.0) * f_g[0] + 2.0 * (f_g[0] ** 3) - (f_g[0] ** 5)
        res_g[1:] = fpp_g[1:] + (2.0 / r_grid[1:]) * fp_g[1:] + (wv * wv - 1.0) * f_g[1:] + 2.0 * (f_g[1:] ** 3) - (f_g[1:] ** 5)
        out[wv] = (float(f_g[0]), float(np.max(np.abs(res_g))), f_g, fp_g)
    return out


def _dst1_axis1(arr: np.ndarray) -> np.ndarray:
    k_rows, m_cols = arr.shape
    n2 = 2 * (m_cols + 1)
    buf = np.zeros((k_rows, n2), dtype=np.float64)
    buf[:, 1:m_cols + 1] = arr
    buf[:, m_cols + 2:] = -arr[:, ::-1]
    return -0.5 * np.fft.rfft(buf, axis=1)[:, 1:m_cols + 1].imag


def _run_p25b_two_body_coupled(couplings: Dict[str, float]) -> Dict[str, Any]:
    """
    Live 3+1D axisymmetric two-body coupled TEGR Gravity + Maxwell EM wave-knot
    evolution using Poisson source coefficients exported directly from P25A
    (weak-field quasi-static Poisson scope; omits O(G phi_E'^2) EM self-gravity):
      - Proper-radius + redshifted curved initialization holds BOTH integrated
        conserved Noether particle numbers (N1, N2) AND charges (Q1, Q2) identically
        matched across all preparations (removing coordinate-volume charge drift!).
      - Pure gravity (G > 0, q = 0), pure Coulomb repel (+Q1,+Q2) & attract (+Q1,-Q2),
        tuned Newton-Coulomb balance hover, opposite-charge 2x addition,
        independent coupling sweep (0.5x q -> +0.75, 1.5x q -> -1.25),
        second separation R0_alt = 12.0 inverse-square scaling test (p ~ -2.00),
        paired MUST-FAIL controls (c3=+1 Type-2, kinetic-q alpha_c=0.25),
        and matched-time dt/2 convergence check on BOTH bodies.
    """
    tegr_c = couplings["tegr_poisson_coeff"] / (4.0 * math.pi)  # 1.0 from P25A
    maxw_c = couplings["maxwell_poisson_coeff"] / (4.0 * math.pi)  # 1/(4 pi) from P25A
    c3_phi_t00 = couplings["c3_pos_newton_boost"]
    c3_phi_tii = couplings["c3_pos_tii_coeff"]
    c3_psi_t00 = couplings["c3_pos_psi_t00_coeff"]
    c3_psi_tii = couplings["c3_pos_psi_tii_coeff"]
    kq_phi_t00 = couplings["kinetic_q_boost_val"]
    kq_phi_tii = couplings["kinetic_q_phi_tii_coeff"]
    kq_psi_t00 = couplings["kinetic_q_psi_t00_coeff"]
    kq_psi_tii = couplings["kinetic_q_psi_tii_coeff"]

    r_tab = np.linspace(0.0, 35.0, 3501)
    qballs = _solve_3d_qballs_chebyshev(r_tab)
    _, res_q1, f_q1, _ = qballs[P25B_W1]
    _, res_q2, f_q2, _ = qballs[P25B_W2]

    dr = 0.30
    dz = 0.30
    Nr = 44
    Nz = 180
    r = (np.arange(Nr) + 0.5) * dr
    z = (np.arange(Nz) - 0.5 * (Nz - 1)) * dz
    RR, ZZ = np.meshgrid(r, z, indexing="ij")
    V = np.broadcast_to((2.0 * math.pi * r[:, None]) * (dr * dz), (Nr, Nz)).copy()
    r_face = (np.arange(Nr - 1) + 1.0) * dr

    Nr_in = Nr - 1
    M_z = Nz - 2
    m_idx = np.arange(1, M_z + 1, dtype=np.float64)
    lam_z = -(4.0 / (dz * dz)) * (np.sin(0.5 * math.pi * m_idx / (M_z + 1)) ** 2)
    c_plus = (r[:Nr_in] + 0.5 * dr) / (r[:Nr_in] * dr * dr)
    c_minus = np.zeros(Nr_in, dtype=np.float64)
    c_minus[1:] = (r[1:Nr_in] - 0.5 * dr) / (r[1:Nr_in] * dr * dr)
    diag_r = -(c_plus + c_minus)

    b_inv = np.empty((Nr_in, M_z), dtype=np.float64)
    l_fac = np.zeros((Nr_in, M_z), dtype=np.float64)
    b_cur = diag_r[0] + lam_z
    b_inv[0, :] = 1.0 / b_cur
    for j in range(1, Nr_in):
        lf = c_minus[j] * b_inv[j - 1, :]
        l_fac[j, :] = lf
        b_cur = (diag_r[j] + lam_z) - lf * c_plus[j - 1]
        b_inv[j, :] = 1.0 / b_cur

    bmask = np.zeros((Nr, Nz), dtype=bool)
    bmask[Nr - 1, :] = True
    bmask[:, 0] = True
    bmask[:, Nz - 1] = True
    b_idx = np.flatnonzero(bmask.ravel())
    rb = RR.ravel()[b_idx][:, None]
    zb = ZZ.ravel()[b_idx][:, None]
    rs = RR.ravel()[None, :]
    zs = ZZ.ravel()[None, :]
    denom_b = np.sqrt((rb + rs) ** 2 + (zb - zs) ** 2)
    m_b = np.minimum((4.0 * rb * rs) / (denom_b ** 2 + 1.0e-30), 1.0 - 1.0e-12)
    G_bmat = -(2.0 / math.pi) * spsp.ellipk(m_b) / np.maximum(denom_b, 1.0e-12) * V.ravel()[None, :]
    G_bmat[:, b_idx] = 0.0

    def solve_poisson_unit(src_2d: np.ndarray, coeff_4pi: float) -> np.ndarray:
        """Solve lap(phi) = 4 pi * coeff_4pi * src_2d with exact exterior ring-Green BCs."""
        if abs(coeff_4pi) < 1.0e-30:
            return np.zeros((Nr, Nz), dtype=np.float64)
        src_flat = src_2d.ravel()
        b_vals = coeff_4pi * np.sum(G_bmat * src_flat[None, :], axis=1)
        phi = np.zeros((Nr, Nz), dtype=np.float64)
        phi.ravel()[b_idx] = b_vals

        rhs_in = 4.0 * math.pi * coeff_4pi * src_2d[:Nr_in, 1:-1]
        rhs_in[:, 0] -= phi[:Nr_in, 0] / (dz * dz)
        rhs_in[:, -1] -= phi[:Nr_in, Nz - 1] / (dz * dz)
        rhs_in[Nr_in - 1, :] -= c_plus[Nr_in - 1] * phi[Nr - 1, 1:-1]

        fh = _dst1_axis1(rhs_in)
        for j in range(1, Nr_in):
            fh[j, :] -= l_fac[j, :] * fh[j - 1, :]
        xh = np.empty_like(fh)
        xh[Nr_in - 1, :] = fh[Nr_in - 1, :] * b_inv[Nr_in - 1, :]
        for j in range(Nr_in - 2, -1, -1):
            xh[j, :] = (fh[j, :] - c_plus[j] * xh[j + 1, :]) * b_inv[j, :]
        phi[:Nr_in, 1:-1] = (2.0 / (M_z + 1)) * _dst1_axis1(xh)
        return phi

    # Independent direct discrete-Laplacian verification of DST-I + Thomas solver
    test_src = np.exp(-0.25 * (RR ** 2 + ZZ ** 2))
    test_phi = solve_poisson_unit(test_src, 1.0)
    lap_fd = np.zeros((Nr_in, M_z), dtype=np.float64)
    lap_fd[0, :] = c_plus[0] * (test_phi[1, 1:-1] - test_phi[0, 1:-1]) + (test_phi[0, 2:] - 2.0 * test_phi[0, 1:-1] + test_phi[0, :-2]) / (dz * dz)
    lap_fd[1:, :] = (
        c_plus[1:, None] * test_phi[2:, 1:-1]
        + c_minus[1:, None] * test_phi[:Nr_in - 1, 1:-1]
        + diag_r[1:, None] * test_phi[1:Nr_in, 1:-1]
        + (test_phi[1:Nr_in, 2:] - 2.0 * test_phi[1:Nr_in, 1:-1] + test_phi[1:Nr_in, :-2]) / (dz * dz)
    )
    rhs_ref = 4.0 * math.pi * test_src[:Nr_in, 1:-1]
    poisson_fd_rel_resid = float(np.max(np.abs(lap_fd - rhs_ref)) / np.max(np.abs(rhs_ref)))

    def _flat_T00_Tii(u_: np.ndarray, v_: np.ndarray, pu_: np.ndarray, pv_: np.ndarray, alpha_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        s_ = u_ * u_ + v_ * v_
        U_val = 0.5 * s_ - 0.5 * s_ * s_ + (1.0 / 6.0) * (s_ ** 3)
        kin = 0.5 * (pu_ * pu_ + pv_ * pv_) / (alpha_ * alpha_)
        gr = np.zeros_like(u_)
        er = 0.5 * (((u_[1:, :] - u_[:-1, :]) / dr) ** 2 + ((v_[1:, :] - v_[:-1, :]) / dr) ** 2)
        gr[:-1, :] += 0.5 * (r_face[:, None] / r[:-1, None]) * er
        gr[1:, :] += 0.5 * (r_face[:, None] / r[1:, None]) * er
        ez = 0.5 * (((u_[:, 1:] - u_[:, :-1]) / dz) ** 2 + ((v_[:, 1:] - v_[:, :-1]) / dz) ** 2)
        gr[:, :-1] += 0.5 * ez
        gr[:, 1:] += 0.5 * ez
        return kin + gr + U_val, 3.0 * kin - gr - 3.0 * U_val

    ones = np.ones_like(RR)
    f1_base = np.interp(np.sqrt(RR ** 2 + (ZZ + 0.5 * P25B_R0) ** 2), r_tab, f_q1, right=0.0)
    f2_base = np.interp(np.sqrt(RR ** 2 + (ZZ - 0.5 * P25B_R0) ** 2), r_tab, f_q2, right=0.0)
    T00_1_bare, _ = _flat_T00_Tii(f1_base, np.zeros_like(RR), np.zeros_like(RR), -P25B_W1 * f1_base, ones)
    T00_2_bare, _ = _flat_T00_Tii(f2_base, np.zeros_like(RR), np.zeros_like(RR), -P25B_W2 * f2_base, ones)
    M1_bare = float(np.sum(V * T00_1_bare))
    M2_bare = float(np.sum(V * T00_2_bare))
    N1_bare = float(np.sum(V * P25B_W1 * (f1_base ** 2)))
    N2_bare = float(np.sum(V * P25B_W2 * (f2_base ** 2)))

    # Tuned Newton-Coulomb balance couplings: q_s = sqrt(4 pi G) * M_s / N_s => Q_s = q_s N_s = sqrt(4 pi G) M_s
    q1_bal = math.sqrt(4.0 * math.pi * P25B_G_TWOBODY) * (M1_bare / N1_bare)
    q2_bal = math.sqrt(4.0 * math.pi * P25B_G_TWOBODY) * (M2_bare / N2_bare)

    iso_cache: Dict[Tuple[Any, ...], Dict[str, float]] = {}

    def _run_coupled_sim(
        mode: str,
        grav_mode: str,
        use_em: bool,
        w2_sign: float,
        q_scale: float = 1.0,
        R_sep: float = P25B_R0,
        dt: float = P25B_DT_PAIR,
        n_steps: int = P25B_NSTEPS_PAIR,
        sample_stride: int = 10,
    ) -> Dict[str, float]:
        q1_v = (q_scale * q1_bal) if use_em else 0.0
        q2_v = (q_scale * q2_bal) if use_em else 0.0
        if mode in ("only1", "only2"):
            ckey = (mode, grav_mode, use_em, float(w2_sign if mode == "only2" else 1.0), float(q_scale), float(R_sep), float(dt), int(n_steps), int(sample_stride))
            if ckey in iso_cache:
                return iso_cache[ckey]

        z1_c = -0.5 * R_sep
        z2_c = +0.5 * R_sep
        r1_d = np.sqrt(RR ** 2 + (ZZ - z1_c) ** 2)
        r2_d = np.sqrt(RR ** 2 + (ZZ - z2_c) ** 2)
        u1 = np.interp(r1_d, r_tab, f_q1, right=0.0) if mode in ("both", "only1") else np.zeros_like(RR)
        v1 = np.zeros_like(RR)
        u2 = np.interp(r2_d, r_tab, f_q2, right=0.0) if mode in ("both", "only2") else np.zeros_like(RR)
        v2 = np.zeros_like(RR)
        pu1 = np.zeros_like(RR)
        pv1 = -P25B_W1 * u1
        pu2 = np.zeros_like(RR)
        pv2 = -(w2_sign * P25B_W2) * u2
        G_v = P25B_G_TWOBODY if grav_mode != "none" else 0.0

        def solve_all_fields(
            u1_: np.ndarray, v1_: np.ndarray, pu1_: np.ndarray, pv1_: np.ndarray,
            u2_: np.ndarray, v2_: np.ndarray, pu2_: np.ndarray, pv2_: np.ndarray,
            alpha_old: np.ndarray,
        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
            T00_1_, Tii_1_ = _flat_T00_Tii(u1_, v1_, pu1_, pv1_, alpha_old)
            T00_2_, Tii_2_ = _flat_T00_Tii(u2_, v2_, pu2_, pv2_, alpha_old)
            tot_T00 = T00_1_ + T00_2_
            tot_Tii = Tii_1_ + Tii_2_
            step_rim = float(np.sum((V * tot_T00)[bmask]) / np.sum(V * tot_T00))
            if grav_mode == "none":
                Phi_ = np.zeros_like(RR)
                Psi_ = np.zeros_like(RR)
            elif grav_mode == "tegr":
                Psi_ = solve_poisson_unit(tot_T00, tegr_c * G_v)
                Phi_ = solve_poisson_unit(tot_T00 + tot_Tii, tegr_c * G_v)
            elif grav_mode == "pos_c3":
                Psi_ = solve_poisson_unit(c3_psi_t00 * tot_T00 + c3_psi_tii * tot_Tii, tegr_c * G_v)
                Phi_ = solve_poisson_unit(c3_phi_t00 * tot_T00 + c3_phi_tii * tot_Tii, tegr_c * G_v)
            elif grav_mode == "kinetic_q":
                Phi_ = solve_poisson_unit(kq_phi_t00 * tot_T00 + kq_phi_tii * tot_Tii, tegr_c * G_v)
                Psi_ = solve_poisson_unit(kq_psi_t00 * tot_T00 + kq_psi_tii * tot_Tii, tegr_c * G_v)
            else:
                raise ValueError(f"Unknown grav_mode {grav_mode}")

            if use_em:
                rho_e = q1_v * (pu1_ * v1_ - pv1_ * u1_) + q2_v * (pu2_ * v2_ - pv2_ * u2_)
                phiE_ = solve_poisson_unit(rho_e, -maxw_c)
            else:
                phiE_ = np.zeros_like(RR)

            a_ = ((1.0 - 2.0 * Psi_) ** 1.5) / np.sqrt(1.0 + 2.0 * Phi_)
            b_ = np.sqrt((1.0 + 2.0 * Phi_) * (1.0 - 2.0 * Psi_))
            gU_ = np.sqrt(1.0 + 2.0 * Phi_) * ((1.0 - 2.0 * Psi_) ** 1.5)
            br_ = 0.5 * (b_[:-1, :] + b_[1:, :])
            bz_ = 0.5 * (b_[:, :-1] + b_[:, 1:])
            return a_, br_, bz_, gU_, phiE_, Phi_, Psi_, step_rim, T00_1_, T00_2_

        def f_one(u_: np.ndarray, v_: np.ndarray, br_: np.ndarray, bz_: np.ndarray, gU_: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            fu = np.zeros_like(u_)
            fv = np.zeros_like(v_)
            fr_u = (r_face[:, None] * br_) * (u_[1:, :] - u_[:-1, :]) / dr
            fr_v = (r_face[:, None] * br_) * (v_[1:, :] - v_[:-1, :]) / dr
            fu[:-1, :] += fr_u / (r[:-1, None] * dr)
            fu[1:, :] -= fr_u / (r[1:, None] * dr)
            fv[:-1, :] += fr_v / (r[:-1, None] * dr)
            fv[1:, :] -= fr_v / (r[1:, None] * dr)
            fz_u = bz_ * (u_[:, 1:] - u_[:, :-1]) / dz
            fz_v = bz_ * (v_[:, 1:] - v_[:, :-1]) / dz
            fu[:, :-1] += fz_u / dz
            fu[:, 1:] -= fz_u / dz
            fv[:, :-1] += fz_v / dz
            fv[:, 1:] -= fz_v / dz
            s_ = u_ * u_ + v_ * v_
            dU = 1.0 - 2.0 * s_ + s_ * s_
            return fu - gU_ * dU * u_, fv - gU_ * dU * v_

        def rot_em_phase(u_: np.ndarray, v_: np.ndarray, pu_: np.ndarray, pv_: np.ndarray, q_s: float, phiE_: np.ndarray, h_dt: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
            if q_s == 0.0:
                return u_, v_, pu_, pv_
            th_ = q_s * phiE_ * h_dt
            cs_ = np.cos(th_)
            sn_ = np.sin(th_)
            return (
                u_ * cs_ + v_ * sn_,
                -u_ * sn_ + v_ * cs_,
                pu_ * cs_ + pv_ * sn_,
                -pu_ * sn_ + pv_ * cs_,
            )

        # Proper-radius & redshifted curved-space initialization:
        # Placing f(r_prop) with r_prop = sqrt(1 - 2 Psi_loc) * r_coord and canonical momentum
        # pv = -(1 - 2 Psi)^{3/2} w u preserves BOTH radial equilibrium AND exact conserved
        # Noether particle numbers (N1, N2) and integrated electric charges (Q1, Q2) across
        # flat (pure EM) and curved (gravity + EM) preparations!
        alpha, br, bz, gU, phiE, _, Psi_0, _, _, _ = solve_all_fields(u1, v1, pu1, pv1, u2, v2, pu2, pv2, ones)
        if grav_mode != "none":
            if mode in ("both", "only1"):
                w_m1 = u1 * u1
                psi1_loc = float(np.sum(V * w_m1 * Psi_0) / np.sum(V * w_m1))
                u1 = np.interp(r1_d * math.sqrt(1.0 - 2.0 * psi1_loc), r_tab, f_q1, right=0.0)
                pv1 = -((1.0 - 2.0 * Psi_0) ** 1.5) * P25B_W1 * u1
                N1_tmp = float(np.sum(V * (-pv1 * u1)))
                pv1 *= (N1_bare / N1_tmp)
            if mode in ("both", "only2"):
                w_m2 = u2 * u2
                psi2_loc = float(np.sum(V * w_m2 * Psi_0) / np.sum(V * w_m2))
                u2 = np.interp(r2_d * math.sqrt(1.0 - 2.0 * psi2_loc), r_tab, f_q2, right=0.0)
                pv2 = -((1.0 - 2.0 * Psi_0) ** 1.5) * (w2_sign * P25B_W2) * u2
                N2_tmp = float(np.sum(V * (-pv2 * u2)))
                pv2 *= (w2_sign * N2_bare / N2_tmp)
        else:
            if mode in ("both", "only1"):
                N1_tmp = float(np.sum(V * (-pv1 * u1)))
                pv1 *= (N1_bare / N1_tmp)
            if mode in ("both", "only2"):
                N2_tmp = float(np.sum(V * (-pv2 * u2)))
                pv2 *= (w2_sign * N2_bare / N2_tmp)

        alpha, br, bz, gU, phiE, _, _, max_rim, T00_1_0, T00_2_0 = solve_all_fields(u1, v1, pu1, pv1, u2, v2, pu2, pv2, alpha)
        M1_0 = float(np.sum(V * T00_1_0))
        M2_0 = float(np.sum(V * T00_2_0))
        N1_0 = float(np.sum(V * (pu1 * v1 - pv1 * u1))) if M1_0 > 0.0 else 0.0
        N2_0 = float(np.sum(V * (pu2 * v2 - pv2 * u2))) if M2_0 > 0.0 else 0.0
        Q1_0 = q1_v * N1_0
        Q2_0 = q2_v * N2_0

        ts = [0.0]
        z1s = [float(np.sum(V * T00_1_0 * ZZ) / M1_0) if M1_0 > 0.0 else 0.0]
        z2s = [float(np.sum(V * T00_2_0 * ZZ) / M2_0) if M2_0 > 0.0 else 0.0]
        max_dN1 = 0.0
        max_dN2 = 0.0
        max_dQ1 = 0.0
        max_dQ2 = 0.0

        for st in range(1, n_steps + 1):
            u1, v1, pu1, pv1 = rot_em_phase(u1, v1, pu1, pv1, q1_v, phiE, 0.5 * dt)
            u2, v2, pu2, pv2 = rot_em_phase(u2, v2, pu2, pv2, q2_v, phiE, 0.5 * dt)
            f1u, f1v = f_one(u1, v1, br, bz, gU)
            f2u, f2v = f_one(u2, v2, br, bz, gU)
            pu1 += 0.5 * dt * f1u
            pv1 += 0.5 * dt * f1v
            pu2 += 0.5 * dt * f2u
            pv2 += 0.5 * dt * f2v
            u1 += dt * pu1 / alpha
            v1 += dt * pv1 / alpha
            u2 += dt * pu2 / alpha
            v2 += dt * pv2 / alpha

            f1u_p, f1v_p = f_one(u1, v1, br, bz, gU)
            f2u_p, f2v_p = f_one(u2, v2, br, bz, gU)
            pu1_p = pu1 + 0.5 * dt * f1u_p
            pv1_p = pv1 + 0.5 * dt * f1v_p
            pu2_p = pu2 + 0.5 * dt * f2u_p
            pv2_p = pv2 + 0.5 * dt * f2v_p
            alpha, br, bz, gU, phiE, _, _, step_rim, _, _ = solve_all_fields(u1, v1, pu1_p, pv1_p, u2, v2, pu2_p, pv2_p, alpha)
            if step_rim > max_rim:
                max_rim = step_rim
            f1u, f1v = f_one(u1, v1, br, bz, gU)
            f2u, f2v = f_one(u2, v2, br, bz, gU)
            pu1 += 0.5 * dt * f1u
            pv1 += 0.5 * dt * f1v
            pu2 += 0.5 * dt * f2u
            pv2 += 0.5 * dt * f2v
            u1, v1, pu1, pv1 = rot_em_phase(u1, v1, pu1, pv1, q1_v, phiE, 0.5 * dt)
            u2, v2, pu2, pv2 = rot_em_phase(u2, v2, pu2, pv2, q2_v, phiE, 0.5 * dt)

            if st % sample_stride == 0:
                ts.append(st * dt)
                if M1_0 > 0.0:
                    T00_1_s, _ = _flat_T00_Tii(u1, v1, pu1, pv1, alpha)
                    z1s.append(float(np.sum(V * T00_1_s * ZZ) / np.sum(V * T00_1_s)))
                    N1_t = float(np.sum(V * (pu1 * v1 - pv1 * u1)))
                    max_dN1 = max(max_dN1, abs(N1_t - N1_0) / abs(N1_0))
                    if abs(Q1_0) > 0.0:
                        max_dQ1 = max(max_dQ1, abs(q1_v * N1_t - Q1_0) / abs(Q1_0))
                if M2_0 > 0.0:
                    T00_2_s, _ = _flat_T00_Tii(u2, v2, pu2, pv2, alpha)
                    z2s.append(float(np.sum(V * T00_2_s * ZZ) / np.sum(V * T00_2_s)))
                    N2_t = float(np.sum(V * (pu2 * v2 - pv2 * u2)))
                    max_dN2 = max(max_dN2, abs(N2_t - N2_0) / abs(N2_0))
                    if abs(Q2_0) > 0.0:
                        max_dQ2 = max(max_dQ2, abs(q2_v * N2_t - Q2_0) / abs(Q2_0))

        ts_a = np.array(ts, dtype=np.float64)
        a1 = 2.0 * float(np.polyfit(ts_a, np.array(z1s, dtype=np.float64), 2)[0]) if M1_0 > 0.0 else 0.0
        a2 = 2.0 * float(np.polyfit(ts_a, np.array(z2s, dtype=np.float64), 2)[0]) if M2_0 > 0.0 else 0.0
        res = {
            "M1": M1_0, "M2": M2_0, "N1": N1_0, "N2": N2_0, "Q1": Q1_0, "Q2": Q2_0,
            "a1": a1, "a2": a2,
            "max_dN_rel": max(max_dN1, max_dN2),
            "max_dQ_rel": max(max_dQ1, max_dQ2),
            "max_rim_frac": max_rim,
        }
        if mode in ("only1", "only2"):
            iso_cache[ckey] = res
        return res

    a1_newt_ref = +P25B_G_TWOBODY * M2_bare / (P25B_R0 ** 2)
    a2_newt_ref = -P25B_G_TWOBODY * M1_bare / (P25B_R0 ** 2)

    # Core 7 preparations + 2 independent coupling-sweep preparations at R0 = 14.0
    specs = [
        ("pure_gravity_tegr", "tegr", False, +1.0, 1.0, +1.0),
        ("pure_coulomb_repel", "none", True, +1.0, 1.0, -1.0),
        ("pure_coulomb_attract", "none", True, -1.0, 1.0, +1.0),
        ("unified_balance_hover", "tegr", True, +1.0, 1.0, 0.0),
        ("unified_opposite_2x", "tegr", True, -1.0, 1.0, +2.0),
        ("sweep_half_q", "tegr", True, +1.0, 0.5, +0.75),
        ("sweep_1p5_q", "tegr", True, +1.0, 1.5, -1.25),
        ("mustfail_c3_pos_balance_break", "pos_c3", True, +1.0, 1.0, +0.5),
        ("mustfail_kinetic_q_balance_break", "kinetic_q", True, +1.0, 1.0, +0.125),
    ]
    pair_cases: Dict[str, Any] = {}
    for cname, gmode, uem, w2s, qsc, exp_ratio in specs:
        r_both = _run_coupled_sim("both", gmode, uem, w2s, q_scale=qsc)
        r_s1 = _run_coupled_sim("only1", gmode, uem, w2s, q_scale=qsc)
        r_s2 = _run_coupled_sim("only2", gmode, uem, w2s, q_scale=qsc)
        a1_mut = r_both["a1"] - r_s1["a1"]
        a2_mut = r_both["a2"] - r_s2["a2"]
        pair_cases[cname] = {
            "grav_mode": gmode,
            "use_em": uem,
            "w2_sign": float(w2s),
            "q_scale": float(qsc),
            "expected_ratio_over_newt": float(exp_ratio),
            "M1": r_both["M1"],
            "M2": r_both["M2"],
            "N1": r_both["N1"],
            "N2": r_both["N2"],
            "Q1": r_both["Q1"],
            "Q2": r_both["Q2"],
            "a1_raw": r_both["a1"],
            "a2_raw": r_both["a2"],
            "a1_iso": r_s1["a1"],
            "a2_iso": r_s2["a2"],
            "a1_mut": a1_mut,
            "a2_mut": a2_mut,
            "a1_mut_over_newt": a1_mut / a1_newt_ref,
            "a2_mut_over_newt": a2_mut / a2_newt_ref,
            "max_dN_rel": r_both["max_dN_rel"],
            "max_dQ_rel": r_both["max_dQ_rel"],
            "max_rim_frac": r_both["max_rim_frac"],
            "max_dN_rel_iso": max(r_s1["max_dN_rel"], r_s2["max_dN_rel"]),
            "max_dQ_rel_iso": max(r_s1["max_dQ_rel"], r_s2["max_dQ_rel"]),
            "max_rim_frac_iso": max(r_s1["max_rim_frac"], r_s2["max_rim_frac"]),
        }

    # Verify exact conserved charge product matching across pure_coulomb_repel & unified_balance_hover
    Q_prod_coul = pair_cases["pure_coulomb_repel"]["Q1"] * pair_cases["pure_coulomb_repel"]["Q2"]
    Q_prod_hover = pair_cases["unified_balance_hover"]["Q1"] * pair_cases["unified_balance_hover"]["Q2"]
    charge_match_rel_diff = abs(Q_prod_hover - Q_prod_coul) / abs(Q_prod_coul)

    # Second separation R0_alt = 12.0 inverse-square scaling test (pure gravity & pure Coulomb)
    r_g12_b = _run_coupled_sim("both", "tegr", False, +1.0, R_sep=P25B_R0_ALT)
    r_g12_1 = _run_coupled_sim("only1", "tegr", False, +1.0, R_sep=P25B_R0_ALT)
    r_g12_2 = _run_coupled_sim("only2", "tegr", False, +1.0, R_sep=P25B_R0_ALT)
    a1_g12 = r_g12_b["a1"] - r_g12_1["a1"]
    a2_g12 = r_g12_b["a2"] - r_g12_2["a2"]

    r_c12_b = _run_coupled_sim("both", "none", True, +1.0, R_sep=P25B_R0_ALT)
    r_c12_1 = _run_coupled_sim("only1", "none", True, +1.0, R_sep=P25B_R0_ALT)
    r_c12_2 = _run_coupled_sim("only2", "none", True, +1.0, R_sep=P25B_R0_ALT)
    a1_c12 = r_c12_b["a1"] - r_c12_1["a1"]
    a2_c12 = r_c12_b["a2"] - r_c12_2["a2"]

    log_R = math.log(P25B_R0_ALT / P25B_R0)
    p_grav_1 = math.log(abs(a1_g12 / pair_cases["pure_gravity_tegr"]["a1_mut"])) / log_R
    p_grav_2 = math.log(abs(a2_g12 / pair_cases["pure_gravity_tegr"]["a2_mut"])) / log_R
    p_coul_1 = math.log(abs(a1_c12 / pair_cases["pure_coulomb_repel"]["a1_mut"])) / log_R
    p_coul_2 = math.log(abs(a2_c12 / pair_cases["pure_coulomb_repel"]["a2_mut"])) / log_R

    # Matched-time dt/2 convergence check on BOTH bodies of unified_balance_hover
    # (sample_stride = 20 at dt/2 samples the EXACT SAME physical times as sample_stride = 10 at dt!)
    r_h_dt2_b = _run_coupled_sim("both", "tegr", True, +1.0, dt=0.5 * P25B_DT_PAIR, n_steps=2 * P25B_NSTEPS_PAIR, sample_stride=20)
    r_h_dt2_1 = _run_coupled_sim("only1", "tegr", True, +1.0, dt=0.5 * P25B_DT_PAIR, n_steps=2 * P25B_NSTEPS_PAIR, sample_stride=20)
    r_h_dt2_2 = _run_coupled_sim("only2", "tegr", True, +1.0, dt=0.5 * P25B_DT_PAIR, n_steps=2 * P25B_NSTEPS_PAIR, sample_stride=20)
    hover_dt2_ratio1 = (r_h_dt2_b["a1"] - r_h_dt2_1["a1"]) / a1_newt_ref
    hover_dt2_ratio2 = (r_h_dt2_b["a2"] - r_h_dt2_2["a2"]) / a2_newt_ref
    hover_dt_vs_dt2_diff = max(
        abs(hover_dt2_ratio1 - pair_cases["unified_balance_hover"]["a1_mut_over_newt"]),
        abs(hover_dt2_ratio2 - pair_cases["unified_balance_hover"]["a2_mut_over_newt"]),
    )

    return {
        "qball_max_ode_res": max(res_q1, res_q2),
        "poisson_fd_rel_resid": poisson_fd_rel_resid,
        "M1_bare": M1_bare,
        "M2_bare": M2_bare,
        "N1_bare": N1_bare,
        "N2_bare": N2_bare,
        "q1_bal": q1_bal,
        "q2_bal": q2_bal,
        "charge_match_rel_diff": float(charge_match_rel_diff),
        "a1_newt_ref": a1_newt_ref,
        "a2_newt_ref": a2_newt_ref,
        "inv_sq_scaling": {
            "R0_alt": P25B_R0_ALT,
            "a1_grav_R12": float(a1_g12),
            "a2_grav_R12": float(a2_g12),
            "a1_coul_R12": float(a1_c12),
            "a2_coul_R12": float(a2_c12),
            "p_grav_1": float(p_grav_1),
            "p_grav_2": float(p_grav_2),
            "p_coul_1": float(p_coul_1),
            "p_coul_2": float(p_coul_2),
        },
        "hover_dt2_ratio1": float(hover_dt2_ratio1),
        "hover_dt2_ratio2": float(hover_dt2_ratio2),
        "hover_dt_vs_dt2_diff": float(hover_dt_vs_dt2_diff),
        "cases": pair_cases,
    }


def _run_p25b_landau_vxb_vxbg() -> Dict[str, Any]:
    """
    Live relativistic charged wavepacket deflection in Landau-gauge magnetic
    Ay(x) = Bz * x AND gravitomagnetic hy(x) = Bgz * x derived from P25A
    (DOP853 + independent fixed-step RK4, ZERO imposed Lorentz formula!).

    Exact energy-centroid acceleration formula including the covariant shift-flux
    correction (+<kx^2 / om_k> from J_E = -2 Re(d_t psi^* d_x psi)):
      a_x_pred = [ cs*vs*q*Bz*ky0 - vs*Bgz*ky0*(<om_k> - <kx^2 / om_k>) ] / <om_k^2>
    Also cross-checks exact t=0 flux derivative a_x_flux_t0 AND bandwidth scaling
    (sigma = 5.0 vs sigma = 7.0) confirming the positive-charge filter residual
    has the exact predicted positive sign and shrinks as 1/sigma^2.
    """
    N = P25B_LG_NX
    L = P25B_LG_L
    dx = L / N
    x = (np.arange(N, dtype=np.float64) - 0.5 * N) * dx
    kx = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    kx2 = kx * kx

    m_v = P25B_LG_M
    q_v = P25B_LG_Q
    ky0 = P25B_LG_KY
    E0 = math.sqrt(m_v * m_v + ky0 * ky0)
    vy0 = ky0 / E0
    Bz0 = P25B_LG_BZ
    Bgz0 = q_v * Bz0 / E0

    def _evolve_lg(
        charge_sign: float, vy_sign: float, Bz_v: float, Bgz_v: float, sigma_x: float = P25B_LG_SIGMA, n_rk4: int = 800
    ) -> Dict[str, float]:
        ky_phys = vy_sign * ky0
        ky_phi = charge_sign * ky_phys
        k_eff = ky_phi - q_v * Bz_v * x
        hy_arr = Bgz_v * x

        env = np.exp(-0.5 * (x / sigma_x) ** 2)
        env = env / math.sqrt(float(np.sum(np.abs(env) ** 2) * dx))
        psi0 = env.astype(np.complex128)
        psi_k = np.fft.fft(psi0)
        om_k = np.sqrt(m_v * m_v + kx2 + ky_phi * ky_phi)
        d_t_psi0 = np.fft.ifft(-1j * charge_sign * om_k * psi_k)
        pi0 = d_t_psi0 + 1j * hy_arr * k_eff * psi0
        y0 = np.concatenate([psi0.real, psi0.imag, pi0.real, pi0.imag])

        def _unpack(y_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            p_ = y_vec[:N] + 1j * y_vec[N:2 * N]
            pi_ = y_vec[2 * N:3 * N] + 1j * y_vec[3 * N:4 * N]
            return p_, pi_

        def _rhs(_t: float, y_vec: np.ndarray) -> np.ndarray:
            p_, pi_ = _unpack(y_vec)
            d2p = np.fft.ifft(-kx2 * np.fft.fft(p_))
            dp_dt = pi_ - 1j * hy_arr * k_eff * p_
            dpi_dt = d2p - (k_eff * k_eff + m_v * m_v) * p_ - 1j * hy_arr * k_eff * pi_
            return np.concatenate([dp_dt.real, dp_dt.imag, dpi_dt.real, dpi_dt.imag])

        def _obs(y_vec: np.ndarray) -> Tuple[float, float, float]:
            p_, pi_ = _unpack(y_vec)
            dxp = np.fft.ifft(1j * kx * np.fft.fft(p_))
            Dy_p = 1j * k_eff * p_
            h_dens = (
                np.abs(pi_) ** 2
                - 2.0 * hy_arr * np.real(np.conj(pi_) * Dy_p)
                + np.abs(dxp) ** 2
                + np.abs(Dy_p) ** 2
                + (m_v * m_v) * (np.abs(p_) ** 2)
            )
            H_tot = float(np.sum(h_dens) * dx)
            q_dens = 2.0 * np.imag(np.conj(pi_) * p_)
            Q_tot = float(np.sum(q_dens) * dx)
            x_cm = float(np.sum(x * h_dens) * dx / H_tot)
            return H_tot, Q_tot, x_cm

        t_eval = np.linspace(0.0, P25B_LG_TEND, 26)
        sol = spi.solve_ivp(_rhs, (0.0, P25B_LG_TEND), y0, method="DOP853", t_eval=t_eval, rtol=1.0e-11, atol=1.0e-13)

        h_rk = P25B_LG_TEND / n_rk4
        yrk = y0.copy()
        for _ in range(n_rk4):
            k1 = _rhs(0.0, yrk)
            k2 = _rhs(0.0, yrk + 0.5 * h_rk * k1)
            k3 = _rhs(0.0, yrk + 0.5 * h_rk * k2)
            k4 = _rhs(0.0, yrk + h_rk * k3)
            yrk = yrk + (h_rk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        dop_vs_rk4 = float(np.linalg.norm(yrk - sol.y[:, -1]) / max(1.0, float(np.linalg.norm(sol.y[:, -1]))))

        H0, Q0, _ = _obs(y0)
        xs = np.zeros(len(t_eval), dtype=np.float64)
        max_dH = 0.0
        max_dQ = 0.0
        for idx in range(len(t_eval)):
            Ht, Qt, xt = _obs(sol.y[:, idx])
            xs[idx] = xt
            max_dH = max(max_dH, abs(Ht - H0) / H0)
            max_dQ = max(max_dQ, abs(Qt - Q0) / abs(Q0))
        a_x = 2.0 * float(np.polyfit(t_eval, xs, 2)[0])

        # Exact closed-form O(B, Bg) energy-centroid acceleration with shift-flux correction (+<kx^2 / om_k>):
        w_k = np.abs(psi_k) ** 2
        w_k /= np.sum(w_k)
        mean_om = float(np.sum(w_k * om_k))
        mean_om2 = float(np.sum(w_k * (om_k ** 2)))
        mean_kx2_over_om = float(np.sum(w_k * (kx2 / om_k)))
        a_x_pred = float((charge_sign * ky_phys * q_v * Bz_v - ky_phys * Bgz_v * (mean_om - mean_kx2_over_om)) / mean_om2)

        # Exact t = 0 energy-flux derivative d/dt(int J_E dx) / H0 directly from the discrete PDE RHS:
        dy0 = _rhs(0.0, y0)
        dp0, _ = _unpack(dy0)
        d2p0, _ = _unpack(_rhs(0.0, dy0))
        dxp0 = np.fft.ifft(1j * kx * np.fft.fft(psi0))
        dxdp0 = np.fft.ifft(1j * kx * np.fft.fft(dp0))
        a_x_flux_t0 = float(np.sum(-2.0 * np.real(np.conj(d2p0) * dxp0 + np.conj(dp0) * dxdp0)) * dx / H0)

        return {
            "charge_sign": float(charge_sign),
            "vy_sign": float(vy_sign),
            "Bz": float(Bz_v),
            "Bgz": float(Bgz_v),
            "sol_success": bool(sol.success),
            "a_x": a_x,
            "a_x_pred": a_x_pred,
            "a_x_flux_t0": a_x_flux_t0,
            "Q0": Q0,
            "max_dH_rel": max_dH,
            "max_dQ_rel": max_dQ,
            "dop853_vs_rk4_rel_diff": dop_vs_rk4,
        }

    lg_cases = {
        "pure_B_posQ": _evolve_lg(+1.0, +1.0, Bz0, 0.0),
        "pure_B_negQ": _evolve_lg(-1.0, +1.0, Bz0, 0.0),
        "pure_Bg_posQ": _evolve_lg(+1.0, +1.0, 0.0, Bgz0),
        "pure_Bg_negQ": _evolve_lg(-1.0, +1.0, 0.0, Bgz0),
        "pure_Bg_posQ_revV": _evolve_lg(+1.0, -1.0, 0.0, Bgz0),
        "both_filter_posQ_straight": _evolve_lg(+1.0, +1.0, Bz0, Bgz0),
        "both_filter_negQ_2x_deflect": _evolve_lg(-1.0, +1.0, Bz0, Bgz0),
        "both_filter_posQ_sig7": _evolve_lg(+1.0, +1.0, Bz0, Bgz0, sigma_x=P25B_LG_SIGMA_WIDE),
    }
    a_B_ref = lg_cases["pure_B_posQ"]["a_x"]
    return {
        "E0": E0,
        "vy0": vy0,
        "Bz": Bz0,
        "Bgz": Bgz0,
        "a_B_point_pred": float((q_v / E0) * vy0 * Bz0),
        "a_Bg_point_pred": float(-vy0 * Bgz0),
        "B_charge_flip_ratio": float(lg_cases["pure_B_negQ"]["a_x"] / a_B_ref),
        "Bg_charge_flip_ratio": float(lg_cases["pure_Bg_negQ"]["a_x"] / lg_cases["pure_Bg_posQ"]["a_x"]),
        "Bg_vel_flip_ratio": float(lg_cases["pure_Bg_posQ_revV"]["a_x"] / lg_cases["pure_Bg_posQ"]["a_x"]),
        "filter_posQ_over_aB": float(lg_cases["both_filter_posQ_straight"]["a_x"] / a_B_ref),
        "filter_negQ_over_aB": float(lg_cases["both_filter_negQ_2x_deflect"]["a_x"] / a_B_ref),
        "filter_posQ_sig7_over_sig5": float(lg_cases["both_filter_posQ_sig7"]["a_x"] / lg_cases["both_filter_posQ_straight"]["a_x"]),
        "cases": lg_cases,
    }


def run_p25b(couplings: Dict[str, float]) -> Dict[str, Any]:
    two_body = _run_p25b_two_body_coupled(couplings)
    landau = _run_p25b_landau_vxb_vxbg()
    out: Dict[str, Any] = {
        "module": "P25B",
        "passed": False,
        "two_body_coupled": two_body,
        "landau_vxb_vxbg": landau,
    }
    out["passed"] = _check_p25b_acceptance(out)
    return out


# =============================================================================
# MODULE P25C: 5D GEOMETRY-3 KK-PHOTON FORCE, 5D MILLIKAN HOVER, & ZAMO SPIN SCAN
# =============================================================================

def _build_clifford_numpy() -> Dict[str, np.ndarray]:
    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    beta = np.block([[I2, Z2], [Z2, -I2]])
    a1 = np.block([[Z2, sx], [sx, Z2]])
    a2 = np.block([[Z2, sy], [sy, Z2]])
    a3 = np.block([[Z2, sz], [sz, Z2]])
    g5 = np.block([[Z2, I2], [I2, Z2]])
    bG4 = beta @ g5
    Sig_x = np.block([[sx, Z2], [Z2, sx]])
    Sig_y = np.block([[sy, Z2], [Z2, sy]])
    Sig_z = np.block([[sz, Z2], [Z2, sz]])
    return {"beta": beta, "a1": a1, "a2": a2, "a3": a3, "g5": g5, "bG4": bG4, "Sig_x": Sig_x, "Sig_y": Sig_y, "Sig_z": Sig_z}


def _fourier_diff_matrix_odd(N: int, L: float) -> Tuple[np.ndarray, np.ndarray]:
    x = -0.5 * L + (np.arange(N, dtype=np.float64) + 0.5) * (L / N)
    dx = L / N
    k = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    D = np.zeros((N, N), dtype=np.float64)
    for j in range(N):
        ej = np.zeros(N, dtype=np.float64)
        ej[j] = 1.0
        D[:, j] = np.real(np.fft.ifft(1j * k * np.fft.fft(ej)))
    return x, D


def _two_wall_mass_profile(w: np.ndarray, M0: float, H0: float, delta: float, M_asym: float = 0.0) -> np.ndarray:
    base = M0 * (1.0 - np.tanh((w + 0.5 * H0) / delta) + np.tanh((w - 0.5 * H0) / delta))
    if M_asym == 0.0:
        return base
    return base + M_asym * np.exp(-((w - 0.5 * H0) / (1.8 * delta)) ** 2)


def _build_1d_w_dirac_hamiltonian(Dw: np.ndarray, M_w: np.ndarray) -> np.ndarray:
    cl = _build_clifford_numpy()
    return np.kron(cl["bG4"], Dw) + np.kron(cl["beta"], np.diag(M_w))


def _extract_ground_bilayer_modes(Hw: np.ndarray, w: np.ndarray) -> Dict[str, Any]:
    Nw = len(w)
    cl = _build_clifford_numpy()
    evals, evecs = sla.eigh(Hw)
    pos_idx = np.where(evals > 0.0)[0]
    i0, i1 = int(pos_idx[0]), int(pos_idx[1])
    V2 = evecs[:, [i0, i1]]
    Sz_op = np.kron(0.5 * cl["Sig_z"], np.eye(Nw))
    Sz_2 = V2.conj().T @ Sz_op @ V2
    s_evals, s_vecs = sla.eigh(Sz_2)
    v_dn = V2 @ s_vecs[:, 0]
    v_up = V2 @ s_vecs[:, 1]
    P_L = np.kron(0.5 * (np.eye(4) - cl["g5"]), np.eye(Nw))
    P_R = np.kron(0.5 * (np.eye(4) + cl["g5"]), np.eye(Nw))
    uL = P_L @ v_up
    uR = P_R @ v_up
    rhoL = np.sum(np.abs(uL.reshape(4, Nw)) ** 2, axis=0)
    rhoR = np.sum(np.abs(uR.reshape(4, Nw)) ** 2, axis=0)
    rhoL /= np.sum(rhoL)
    rhoR /= np.sum(rhoR)
    return {
        "m_eff": float(0.5 * (evals[i0] + evals[i1])),
        "doublet_split": float(abs(evals[i1] - evals[i0])),
        "v_up": v_up,
        "v_dn": v_dn,
        "rhoL": rhoL,
        "rhoR": rhoR,
        "w_mean_L": float(np.sum(w * rhoL)),
        "w_mean_R": float(np.sum(w * rhoR)),
        "sz_up": float(s_evals[1]),
        "sz_dn": float(s_evals[0]),
    }


def _solve_pmc_sturm_liouville(
    L_dom: float, N_sl: int, Z_func: Callable[[np.ndarray], np.ndarray], bulk_mass_func: Callable[[np.ndarray], np.ndarray] | None = None
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Cell-centered finite-volume Sturm-Liouville solver on [-L_dom/2, +L_dom/2]:
      -(d/dw)(Z(w) d phi / dw) + m_bulk^2(w) Z(w) phi = M^2 Z(w) phi, with zero-flux PMC Neumann BCs.
    """
    dw = L_dom / float(N_sl)
    w_c = -0.5 * L_dom + (np.arange(N_sl, dtype=np.float64) + 0.5) * dw
    w_f = -0.5 * L_dom + np.arange(1, N_sl, dtype=np.float64) * dw
    Z_c = Z_func(w_c)
    Z_f = Z_func(w_f)
    K = np.zeros((N_sl, N_sl), dtype=np.float64)
    for i in range(N_sl - 1):
        c_val = float(Z_f[i]) / (dw * dw)
        K[i, i] += c_val
        K[i + 1, i + 1] += c_val
        K[i, i + 1] -= c_val
        K[i + 1, i] -= c_val
    if bulk_mass_func is not None:
        K += np.diag(bulk_mass_func(w_c) * Z_c)
    M_mat = np.diag(Z_c)
    evals, evecs = sla.eigh(K, M_mat)
    Z_int = float(np.sum(Z_c) * dw)
    modes = np.empty_like(evecs)
    for n in range(N_sl):
        v = evecs[:, n]
        norm_sq = float(np.sum(Z_c * v * v) * dw)
        v = v * math.sqrt(Z_int / norm_sq)
        if n == 0 and np.mean(v) < 0.0:
            v = -v
        modes[:, n] = v
    return w_c, Z_c, evals, modes, K, M_mat, Z_int


def _solve_vertex_fd_bvp(
    L_dom: float, N_v: int, Z_func: Callable[[np.ndarray], np.ndarray], k_val: float,
    src_A: np.ndarray, src_B: np.ndarray, w_src: np.ndarray
) -> float:
    """
    Independent vertex-centered 2nd-order finite-difference + trapezoidal BVP solver
    on w_nodes = linspace(-L/2, +L/2, N_v+1) with exact ghost-eliminated Neumann BCs:
      -(Z(w) u')' + k^2 Z(w) u = Z_int * rho_B(w), returning int rho_A(w) u(w) dw.
    Uses a completely different grid alignment and quadrature from the cell-centered FV matrix!
    """
    h = L_dom / float(N_v)
    w_n = np.linspace(-0.5 * L_dom, 0.5 * L_dom, N_v + 1)
    w_mid = 0.5 * (w_n[:-1] + w_n[1:])
    Z_n = Z_func(w_n)
    Z_mid = Z_func(w_mid)
    wt = np.full(N_v + 1, h, dtype=np.float64)
    wt[0] = 0.5 * h
    wt[-1] = 0.5 * h
    Z_int = float(np.sum(wt * Z_n))

    rA = np.interp(w_n, w_src, src_A, left=0.0, right=0.0)
    rB = np.interp(w_n, w_src, src_B, left=0.0, right=0.0)
    rA /= float(np.sum(wt * rA))
    rB /= float(np.sum(wt * rB))

    A_mat = np.zeros((N_v + 1, N_v + 1), dtype=np.float64)
    for i in range(N_v):
        c_val = float(Z_mid[i]) / h
        A_mat[i, i] += c_val
        A_mat[i + 1, i + 1] += c_val
        A_mat[i, i + 1] -= c_val
        A_mat[i + 1, i] -= c_val
    A_mat += np.diag((k_val ** 2) * wt * Z_n)
    rhs = Z_int * wt * rB
    u_sol = sla.solve(A_mat, rhs)
    return float(np.sum(wt * rA * u_sol))


def _run_p25c_geo3_kk_photon_force() -> Dict[str, Any]:
    """
    Assembly-unique 5D Geometry-3 cross-sector prediction:
    Full 3-channel (LL, RR, LR) inter-fermion potential V_AB(r) / V_Coul(r) across
    photon-grid refinement (N_sl = 320 vs 640), independent fermion-grid refinement
    (Nw_f = 55 vs 91), independent vertex-centered FD BVP cross-check, analytic
    constant-Z continuum Green's function benchmark, genuine altered bulk-Higgs
    broken-dual-Meissner Sturm-Liouville MUST-FAIL control, and honest conditional
    contact-EFT scale conversion at Lambda = 10 TeV (reporting toy fermion mass!).
    """
    def _Z_geo3(ww: np.ndarray) -> np.ndarray:
        env = 0.5 * (np.tanh((ww + 0.5 * P25C_H_SLAB) / 0.12) - np.tanh((ww - 0.5 * P25C_H_SLAB) / 0.12))
        asym = 1.0 + 0.5 * np.tanh(ww / 0.35)
        return 1.0e-3 + (asym - 1.0e-3) * env

    def _get_fermion(nw_f: int) -> Tuple[np.ndarray, Dict[str, Any]]:
        wf, Dwf = _fourier_diff_matrix_odd(nw_f, P25C_LW_GEO3)
        M_g = _two_wall_mass_profile(wf, M0=2.6, H0=P25C_H0_GEO3, delta=P25C_DW_GEO3, M_asym=2.6)
        return wf, _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(Dwf, M_g), wf)

    w_f, modes_geo3 = _get_fermion(P25C_NW_GEO3)
    w_f_fine, modes_geo3_fine = _get_fermion(P25C_NW_GEO3_FINE)

    # Analytic uniform-Z = 1 continuum benchmark at k = 1.5 with two Delta-like sources at w_a = -1.0, w_b = +0.9:
    # Exact Neumann Green's function on [-L/2, +L/2]:
    #   G_N(w, w') = cosh(k (w_< + L/2)) cosh(k (L/2 - w_>)) / (k sinh(k L)) * L  (since Z_int = L)
    # Check cell-centered SL modal sum against exact continuum analytic formula!
    k_bench = 1.5
    w_bm, _, ev_bm, phi_bm, _, _, _ = _solve_pmc_sturm_liouville(P25C_LW_GEO3, P25C_NSL_BASE, lambda ww: np.ones_like(ww))
    i_a = int(np.argmin(np.abs(w_bm - (-1.0))))
    i_b = int(np.argmin(np.abs(w_bm - (+0.9))))
    wa_b, wb_b = float(w_bm[i_a]), float(w_bm[i_b])
    g_a = phi_bm[i_a, :]
    g_b = phi_bm[i_b, :]
    G_sl_bench = float(np.sum((g_a * g_b) / (k_bench ** 2 + ev_bm)))
    G_exact_bench = (
        P25C_LW_GEO3
        * math.cosh(k_bench * (wa_b + 0.5 * P25C_LW_GEO3))
        * math.cosh(k_bench * (0.5 * P25C_LW_GEO3 - wb_b))
        / (k_bench * math.sinh(k_bench * P25C_LW_GEO3))
    )
    continuum_bench_rel_err = abs(G_sl_bench - G_exact_bench) / G_exact_bench

    def _eval_kk_tower(n_sl: int, wf_in: np.ndarray, rhoL_in: np.ndarray, rhoR_in: np.ndarray) -> Dict[str, Any]:
        w_sl, _, ev, phi_m, _, _, _ = _solve_pmc_sturm_liouville(P25C_LW_GEO3, n_sl, _Z_geo3)
        dw_sl = P25C_LW_GEO3 / float(n_sl)
        # Explicit zero-mode & excited-mode positivity check BEFORE taking square roots (zero silent clipping!)
        ev0_abs = float(abs(ev[0]))
        ev1_min = float(np.min(ev[1:]))
        if ev0_abs >= 1.0e-11 or ev1_min <= 0.1:
            raise RuntimeError(f"Unexpected PMC spectrum: ev0={ev[0]}, min_ev1={ev1_min}")
        M_exc = np.sqrt(ev[1:])

        rL_sl = np.interp(w_sl, wf_in, rhoL_in, left=0.0, right=0.0)
        rR_sl = np.interp(w_sl, wf_in, rhoR_in, left=0.0, right=0.0)
        rL_sl /= float(np.sum(rL_sl) * dw_sl)
        rR_sl /= float(np.sum(rR_sl) * dw_sl)

        gL = (rL_sl * dw_sl) @ phi_m
        gR = (rR_sl * dw_sl) @ phi_m

        def _v_ratio(gA: np.ndarray, gB: np.ndarray, r_val: float) -> float:
            # Exact static KK potential ratio V_AB(r) / V_Coul(r)
            return float(gA[0] * gB[0] + np.sum(gA[1:] * gB[1:] * np.exp(-M_exc * r_val)))

        def _f_ratio(gA: np.ndarray, gB: np.ndarray, r_val: float) -> float:
            # Exact static KK force ratio F_AB(r) / F_Coul(r) = (-dV_AB/dr) / (1/r^2) includes (1 + M_n r) factor!
            return float(gA[0] * gB[0] + np.sum(gA[1:] * gB[1:] * (1.0 + M_exc * r_val) * np.exp(-M_exc * r_val)))

        # Independent vertex-centered 2nd-order FD BVP cross-check at k_test = 1.5 (different grid & stencil!)
        k_test = 1.5
        Gk_LL_vfd = _solve_vertex_fd_bvp(P25C_LW_GEO3, n_sl, _Z_geo3, k_test, rhoL_in, rhoL_in, wf_in)
        Gk_RR_vfd = _solve_vertex_fd_bvp(P25C_LW_GEO3, n_sl, _Z_geo3, k_test, rhoR_in, rhoR_in, wf_in)
        Gk_LR_vfd = _solve_vertex_fd_bvp(P25C_LW_GEO3, n_sl, _Z_geo3, k_test, rhoL_in, rhoR_in, wf_in)
        Gk_LL_kk = float((gL[0] * gL[0]) / (k_test ** 2) + np.sum((gL[1:] * gL[1:]) / (k_test ** 2 + ev[1:])))
        Gk_RR_kk = float((gR[0] * gR[0]) / (k_test ** 2) + np.sum((gR[1:] * gR[1:]) / (k_test ** 2 + ev[1:])))
        Gk_LR_kk = float((gL[0] * gR[0]) / (k_test ** 2) + np.sum((gL[1:] * gR[1:]) / (k_test ** 2 + ev[1:])))
        vertex_bvp_vs_kk_max_rel = max(
            abs(Gk_LL_vfd - Gk_LL_kk) / Gk_LL_vfd,
            abs(Gk_RR_vfd - Gk_RR_kk) / Gk_RR_vfd,
            abs(Gk_LR_vfd - Gk_LR_kk) / Gk_LR_vfd,
        )

        C_LL = float(np.sum((gL[1:] * gL[1:]) / ev[1:]))
        C_RR = float(np.sum((gR[1:] * gR[1:]) / ev[1:]))
        C_LR = float(np.sum((gL[1:] * gR[1:]) / ev[1:]))

        r_short = 0.5 * P25C_H0_GEO3
        r_long = 10.0 * P25C_H0_GEO3
        return {
            "ev0_abs": ev0_abs,
            "g0_L": float(gL[0]),
            "g0_R": float(gR[0]),
            "M1": float(M_exc[0]),
            "V_LL_short_ratio": _v_ratio(gL, gL, r_short),
            "V_RR_short_ratio": _v_ratio(gR, gR, r_short),
            "V_LR_short_ratio": _v_ratio(gL, gR, r_short),
            "F_LL_short_ratio": _f_ratio(gL, gL, r_short),
            "F_RR_short_ratio": _f_ratio(gR, gR, r_short),
            "F_LR_short_ratio": _f_ratio(gL, gR, r_short),
            "V_LL_long_ratio": _v_ratio(gL, gL, r_long),
            "V_RR_long_ratio": _v_ratio(gR, gR, r_long),
            "V_LR_long_ratio": _v_ratio(gL, gR, r_long),
            "C_LL_contact": C_LL,
            "C_RR_contact": C_RR,
            "C_LR_contact": C_LR,
            "vertex_bvp_vs_kk_max_rel_err": float(vertex_bvp_vs_kk_max_rel),
        }

    kk_320 = _eval_kk_tower(P25C_NSL_BASE, w_f, modes_geo3["rhoL"], modes_geo3["rhoR"])
    kk_640 = _eval_kk_tower(P25C_NSL_FINE, w_f, modes_geo3["rhoL"], modes_geo3["rhoR"])
    kk_f91 = _eval_kk_tower(P25C_NSL_BASE, w_f_fine, modes_geo3_fine["rhoL"], modes_geo3_fine["rhoR"])

    # Full 3-channel (LL, RR, AND LR!) refinement convergence across BOTH photon and fermion grids!
    grid_conv_short_rel = max(
        abs(kk_320["V_LL_short_ratio"] - kk_640["V_LL_short_ratio"]) / abs(kk_640["V_LL_short_ratio"]),
        abs(kk_320["V_RR_short_ratio"] - kk_640["V_RR_short_ratio"]) / abs(kk_640["V_RR_short_ratio"]),
        abs(kk_320["V_LR_short_ratio"] - kk_640["V_LR_short_ratio"]) / abs(kk_640["V_LR_short_ratio"]),
    )
    fermion_grid_conv_short_rel = max(
        abs(kk_320["V_LL_short_ratio"] - kk_f91["V_LL_short_ratio"]) / abs(kk_f91["V_LL_short_ratio"]),
        abs(kk_320["V_RR_short_ratio"] - kk_f91["V_RR_short_ratio"]) / abs(kk_f91["V_RR_short_ratio"]),
        abs(kk_320["V_LR_short_ratio"] - kk_f91["V_LR_short_ratio"]) / abs(kk_f91["V_LR_short_ratio"]),
    )

    # Genuine altered-operator MUST-FAIL control: broken dual-Meissner bulk-Higgs photon mass
    # m_bulk^2(w) = 200 * (1 - env(w)) solved directly on the EXACT SAME full domain [-L/2, +L/2]!
    def _bulk_higgs_m2(ww: np.ndarray) -> np.ndarray:
        env = 0.5 * (np.tanh((ww + 0.5 * P25C_H_SLAB) / 0.12) - np.tanh((ww - 0.5 * P25C_H_SLAB) / 0.12))
        return P25C_BROKEN_MEISSNER_MBULK2 * (1.0 - env)

    w_bm2, _, ev_bh, phi_bh, _, _, _ = _solve_pmc_sturm_liouville(P25C_LW_GEO3, P25C_NSL_BASE, _Z_geo3, bulk_mass_func=_bulk_higgs_m2)
    dw_bh = P25C_LW_GEO3 / float(P25C_NSL_BASE)
    rL_bh = np.interp(w_bm2, w_f, modes_geo3["rhoL"], left=0.0, right=0.0)
    rR_bh = np.interp(w_bm2, w_f, modes_geo3["rhoR"], left=0.0, right=0.0)
    rL_bh /= float(np.sum(rL_bh) * dw_bh)
    rR_bh /= float(np.sum(rR_bh) * dw_bh)
    g0_L_broken = float(np.sum(rL_bh * phi_bh[:, 0]) * dw_bh)
    g0_R_broken = float(np.sum(rR_bh * phi_bh[:, 0]) * dw_bh)
    M0_broken_meissner = float(math.sqrt(ev_bh[0]))
    broken_meissner_V_LL_over_RR = (g0_L_broken ** 2) / (g0_R_broken ** 2)

    # Honest conditional contact-EFT scale conversion (same-chirality convention e^2 c_hat H0^2 / 2 = 2 pi / Lambda^2):
    # Reports BOTH H0_eft_10TeV_m AND the toy-geometry fermion mass m_phys = 2 * m_eff * hbar*c / H0_eft_10TeV_m (~54.4 GeV),
    # explicitly noting that matching a 0.511 MeV Bhabha electron requires a deeper wall separation M_w H0!
    alpha_em = 1.0 / 137.035999
    hbar_c_tev_m = 1.9732698e-19
    c_hat_LL = kk_320["C_LL_contact"] / (P25C_H0_GEO3 ** 2)
    c_hat_RR = kk_320["C_RR_contact"] / (P25C_H0_GEO3 ** 2)
    c_hat_LR = kk_320["C_LR_contact"] / (P25C_H0_GEO3 ** 2)
    c_hat_max = max(abs(c_hat_LL), abs(c_hat_RR), abs(c_hat_LR))
    H0_eft_10TeV_m = (hbar_c_tev_m / P25C_LEP_LAMBDA_TEV) / math.sqrt(alpha_em * c_hat_max)
    toy_fermion_mass_at_H0_eft_GeV = 1000.0 * (P25C_H0_GEO3 * modes_geo3["m_eff"] * hbar_c_tev_m / H0_eft_10TeV_m)
    gram_psd_ratio = (kk_320["C_LR_contact"] ** 2) / (kk_320["C_LL_contact"] * kk_320["C_RR_contact"])

    return {
        "m_eff_geo3": modes_geo3["m_eff"],
        "w_mean_L": modes_geo3["w_mean_L"],
        "w_mean_R": modes_geo3["w_mean_R"],
        "continuum_bench_rel_err": float(continuum_bench_rel_err),
        "kk_320": kk_320,
        "kk_640_V_LL_short": kk_640["V_LL_short_ratio"],
        "kk_640_V_RR_short": kk_640["V_RR_short_ratio"],
        "kk_640_V_LR_short": kk_640["V_LR_short_ratio"],
        "kk_640_F_LL_short": kk_640["F_LL_short_ratio"],
        "kk_640_F_RR_short": kk_640["F_RR_short_ratio"],
        "kk_640_F_LR_short": kk_640["F_LR_short_ratio"],
        "kk_640_C_LL": kk_640["C_LL_contact"],
        "kk_640_C_RR": kk_640["C_RR_contact"],
        "kk_640_C_LR": kk_640["C_LR_contact"],
        "kk_f91_V_LL_short": kk_f91["V_LL_short_ratio"],
        "kk_f91_V_RR_short": kk_f91["V_RR_short_ratio"],
        "kk_f91_V_LR_short": kk_f91["V_LR_short_ratio"],
        "grid_conv_short_rel": float(grid_conv_short_rel),
        "fermion_grid_conv_short_rel": float(fermion_grid_conv_short_rel),
        "short_range_chiral_split": float(abs(kk_320["V_LL_short_ratio"] - kk_320["V_RR_short_ratio"])),
        "long_range_universality_err": float(max(
            abs(kk_320["V_LL_long_ratio"] - 1.0),
            abs(kk_320["V_RR_long_ratio"] - 1.0),
            abs(kk_320["V_LR_long_ratio"] - 1.0),
        )),
        "gram_psd_ratio": float(gram_psd_ratio),
        "broken_meissner_M0": M0_broken_meissner,
        "broken_meissner_g0_L": g0_L_broken,
        "broken_meissner_g0_R": g0_R_broken,
        "broken_meissner_ground_residue_V_LL_over_RR": float(broken_meissner_V_LL_over_RR),
        "conditional_eft_scale_conversion": {
            "c_hat_LL": float(c_hat_LL),
            "c_hat_RR": float(c_hat_RR),
            "c_hat_LR": float(c_hat_LR),
            "c_hat_max": float(c_hat_max),
            "H0_eft_10TeV_m": float(H0_eft_10TeV_m),
            "toy_fermion_mass_at_H0_eft_GeV": float(toy_fermion_mass_at_H0_eft_GeV),
        },
    }


def _run_p25c_5d_millikan_and_spin_precession() -> Dict[str, Any]:
    """
    1. Live 2+1D (t, z, w) 5D Symmetric-Bilayer Dirac Relativistic Quantum Millikan Hover:
       Uses exact spectral FFT Dz for BOTH initial positive-energy projection AND
       time evolution (zero FD-vs-FFT projection mismatch!), directly measures
       negative-energy interband occupation P_neg(0) & P_neg(T) and instantaneous
       Heisenberg commutator forces <i[H, p_z]>, plus FULL-DURATION (T = 4.0) dt/2
       refinement on BOTH alpha_w = 0 (PASS) and alpha_w = 1 (MUST-FAIL >400% crash),
       and short-time Chebyshev unsplit 2nd-order Strang check.
    2. Live 5D Asymmetric Geometry-3 Full Metric-Coupled ZAMO Spin Precession Scan:
       Uses the exact ZAMO Hamiltonian derived in P25A for qB > 0:
         H_ZAMO = H_w + alpha_x Pi_x + alpha_y Pi_y + (Bgz/2) * [ (m_L - n_op) I_4 + xi * Sig_z/2 ]
       Verifies |[H_L, J_z]| = 0 on n < Nf-1, m_L-invariance (m_L=0 vs 2), and Fock-cutoff
       convergence (Nf=7 vs 10); numerically SCANS Bgz to extract the exact all-orders
       relativistic zero-crossing Bgz_zero = 2(sqrt(m^2 + 2 qB) - m) at TWO distinct field
       strengths (weak qB1 = 2e-5 and relativistic qB2 = 2e-4 with -7.43% shift from NR!),
       extracting true Rayleigh-quotient eigenvalues v^H H v without cluster collapse.
       Rest-frame (p_perp = 0, qB = 0) pure-GM precession (prec_gm_rest_xi1) is evolved
       on the rest-frame 4*Nw_g bilayer doublet directly, while simultaneous qB > 0 runs
       (prec_em, prec_both_xi1_pass, prec_both_xi0_mustfail) evolve the identical finite-qB
       Landau-Fock spin state with full orbital metric shift retained in BOTH xi=1 and xi=0,
       verified at full T=2000 via independent sla.expm and at T=2 via RK4!
    3. Stage 1 (Probe 24) parametric small-kap/sig^2 scale estimates (honestly scoped).
    """
    cl = _build_clifford_numpy()

    # --- Part A: Live 5D Symmetric-Bilayer Dirac Millikan Hover (Exact Spectral FFT Dz!) ---
    w_scale = P25C_W_SCALE_MILL
    Nw = P25C_NW_MILL
    Lw = 8.0 / w_scale
    w_grid, Dw = _fourier_diff_matrix_odd(Nw, Lw)
    H0_m = 2.0 / w_scale
    dw_m = 0.22 / w_scale
    M_sp1 = _two_wall_mass_profile(w_grid, M0=2.4 * w_scale, H0=H0_m, delta=dw_m)
    Hw_flat = _build_1d_w_dirac_hamiltonian(Dw, M_sp1)
    modes_sp1 = _extract_ground_bilayer_modes(Hw_flat, w_grid)
    m_eff = modes_sp1["m_eff"]

    # Exact odd-grid spectral FFT Dz matrix — identical operator for free projection AND evolution!
    Nz = P25C_NZ_MILL
    z_grid, Dz = _fourier_diff_matrix_odd(Nz, P25C_LZ_MILL)
    dz_m = float(z_grid[1] - z_grid[0])
    sig_z = P25C_SIG_Z_MILL
    kz_grid = 2.0 * math.pi * np.fft.fftfreq(Nz, d=dz_m)
    env_z = np.exp(-0.5 * (z_grid / sig_z) ** 2)
    env_k = np.fft.fft(env_z)

    # Exact discrete free-Hamiltonian positive-energy state (and negative-energy projector Pi_-^disc!)
    ev_w_all, V_w_all = sla.eigh(Hw_flat)
    v_up_0 = modes_sp1["v_up"].reshape(4, Nw)
    pkt_k = np.zeros((4, Nz, Nw), dtype=np.complex128)
    v2_num = 0.0
    v2_den = 0.0
    for ik in range(Nz):
        if abs(env_k[ik]) < 1.0e-14 * float(np.max(np.abs(env_k))):
            continue
        kz_v = float(kz_grid[ik])
        E_k = math.sqrt(m_eff * m_eff + kz_v * kz_v)
        boosted = ((E_k + m_eff) * v_up_0 + kz_v * (cl["a3"] @ v_up_0)) / math.sqrt(2.0 * E_k * (E_k + m_eff))
        pkt_k[:, ik, :] = env_k[ik] * boosted
        wt = float(abs(env_k[ik]) ** 2)
        v2_num += wt * (kz_v * kz_v) / (E_k * E_k)
        v2_den += wt
    pkt_init = np.fft.ifft(pkt_k, axis=1)
    pkt_init /= np.linalg.norm(pkt_init)
    v2_avg = v2_num / v2_den

    # Exact discrete negative-energy occupation P_neg(psi) using the EXACT discrete free Hamiltonian H_0(kz) = Hw_flat + kz * a3!
    # In (kz) Fourier space, H_0(kz) is diagonal in kz, and (H_0(kz))^2 = Hw_flat^2 + kz^2 I, so the exact
    # negative-energy projector for each kz is Pi_-(kz) = (1/2) * (I - H_0(kz) / sqrt(Hw_flat^2 + kz^2))!
    # Since Hw_flat and a3 anticommute? Wait: check {Hw_flat, a3} = {beta*g5 Dw + beta M, a3} = 0 identically!
    # Therefore H_0(kz)^2 = Hw_flat^2 + kz^2 I EXACTLY, so |H_0(kz)| = V_w_all diag(sqrt(ev_w_all^2 + kz^2)) V_w_all^H!
    def _measure_p_neg(psi_4zw: np.ndarray) -> float:
        pk = np.fft.fft(psi_4zw, axis=1) / math.sqrt(float(Nz))
        # Apply H_0(kz) / |H_0(kz)| per kz mode via V_w_all basis:
        p_neg_tot = 0.0
        for ik in range(Nz):
            blk = pk[:, ik, :].reshape(4 * Nw)
            nrm2 = float(np.real(np.vdot(blk, blk)))
            if nrm2 < 1.0e-28:
                continue
            kz_v = float(kz_grid[ik])
            c_w = V_w_all.conj().T @ blk
            E_abs = np.sqrt(ev_w_all * ev_w_all + kz_v * kz_v)
            # H_0(kz) blk = Hw_flat blk + kz (a3 @ blk)
            H0_blk = V_w_all @ (ev_w_all * c_w) + kz_v * (cl["a3"] @ pk[:, ik, :]).reshape(4 * Nw)
            inv_E_H0 = V_w_all @ ((V_w_all.conj().T @ H0_blk) / E_abs)
            # <Pi_-> = 0.5 * (<psi|psi> - <psi| H0/|H0| |psi>) — raw unclipped value!
            p_neg_tot += 0.5 * (nrm2 - float(np.real(np.vdot(blk, inv_E_H0))))
        return float(p_neg_tot)

    def _evolve_5d_millikan(
        g_grav: float, qE_val: float, alpha_w: float, dt: float = P25C_DT_MILL, n_steps: int = P25C_NSTEPS_MILL, do_rev: bool = False
    ) -> Dict[str, Any]:
        Phi_z = g_grav * z_grid
        Psi_z = g_grav * z_grid
        N_z = 1.0 + Phi_z
        S_z = 1.0 - Psi_z
        W_z = 1.0 - alpha_w * Psi_z
        V_em_z = -qE_val * z_grid

        ev_a3, V_a3 = sla.eigh(cl["a3"])
        V_a3_H = V_a3.conj().T
        Uw_half = np.empty((Nz, 4 * Nw, 4 * Nw), dtype=np.complex128)
        if alpha_w == 0.0:
            for iz in range(Nz):
                Uw_half[iz] = (V_w_all * np.exp(-0.5j * dt * (N_z[iz] * ev_w_all + V_em_z[iz]))) @ V_w_all.conj().T
        else:
            for iz in range(Nz):
                f_w = N_z[iz] / W_z[iz]
                Hw = np.kron(cl["bG4"], f_w * Dw) + np.kron(cl["beta"], np.diag(N_z[iz] * M_sp1)) + V_em_z[iz] * np.eye(4 * Nw)
                ev_w, V_w = sla.eigh(Hw)
                Uw_half[iz] = (V_w * np.exp(-0.5j * dt * ev_w)) @ V_w.conj().T

        f_z = N_z / S_z
        H_dz = -1j * 0.5 * (f_z[:, None] * Dz + Dz * f_z[None, :])
        ev_d, V_d = sla.eigh(H_dz)
        Uz = np.array([(V_d * np.exp(-1.0j * dt * ev_a3[m_i] * ev_d)) @ V_d.conj().T for m_i in range(4)])

        # Exact unsplit Hamiltonian application for Heisenberg commutator <i[H, p_z]> = -<dH/dz> diagnostic
        def _apply_H_unsplit(p_arr: np.ndarray) -> np.ndarray:
            tmp = np.transpose(p_arr, (1, 0, 2)).reshape(Nz, 4 * Nw)
            if alpha_w == 0.0:
                hw_p = (tmp @ Hw_flat.T) * N_z[:, None] + tmp * V_em_z[:, None]
            else:
                hw_p = np.empty_like(tmp)
                for iz in range(Nz):
                    f_w = N_z[iz] / W_z[iz]
                    Hw = np.kron(cl["bG4"], f_w * Dw) + np.kron(cl["beta"], np.diag(N_z[iz] * M_sp1)) + V_em_z[iz] * np.eye(4 * Nw)
                    hw_p[iz] = Hw @ tmp[iz]
            out_ = np.transpose(hw_p.reshape(Nz, 4, Nw), (1, 0, 2))
            hz_p = np.einsum("ij,sjw->siw", H_dz, p_arr, optimize=True)
            return out_ + np.einsum("rs,szw->rzw", cl["a3"], hz_p, optimize=True)

        def _comm_dpdt(p_arr: np.ndarray) -> float:
            # Exact discrete Heisenberg commutator <i[H, p_z]> = i (<H p_z> - <p_z H>) = -2 Im(<H psi | p_z psi>)
            Hp = _apply_H_unsplit(p_arr)
            pz_p = -1j * np.einsum("ij,sjw->siw", Dz, p_arr, optimize=True)
            return float(-2.0 * np.imag(np.sum(np.conj(Hp) * pz_p)))

        def _step(p_arr: np.ndarray, Uw: np.ndarray, Uz_op: np.ndarray) -> np.ndarray:
            tmp = np.transpose(p_arr, (1, 0, 2)).reshape(Nz, 4 * Nw, 1)
            tmp = (Uw @ tmp).reshape(Nz, 4, Nw)
            p_m = np.transpose(tmp, (1, 0, 2))
            ps_a = np.einsum("ms,szw->mzw", V_a3_H, p_m, optimize=True)
            ps_a = Uz_op @ ps_a
            p_m2 = np.einsum("sm,mzw->szw", V_a3, ps_a, optimize=True)
            tmp3 = np.transpose(p_m2, (1, 0, 2)).reshape(Nz, 4 * Nw, 1)
            tmp3 = (Uw @ tmp3).reshape(Nz, 4, Nw)
            return np.transpose(tmp3, (1, 0, 2))

        psi = pkt_init.copy()
        t_h = np.zeros(n_steps + 1, dtype=np.float64)
        z_h = np.zeros(n_steps + 1, dtype=np.float64)
        p_h = np.zeros(n_steps + 1, dtype=np.float64)
        prob0 = np.sum(np.abs(psi) ** 2, axis=(0, 2))
        z_h[0] = float(np.sum(z_grid * prob0) / np.sum(prob0))
        p_h[0] = float(np.real(np.sum(np.conj(psi) * (-1j * np.einsum("ij,sjw->siw", Dz, psi, optimize=True)))))
        comm_dpdt_t0 = _comm_dpdt(psi)
        max_nerr = 0.0
        for st in range(1, n_steps + 1):
            psi = _step(psi, Uw_half, Uz)
            t_h[st] = st * dt
            pr = np.sum(np.abs(psi) ** 2, axis=(0, 2))
            nrm = float(np.sum(pr))
            z_h[st] = float(np.sum(z_grid * pr) / nrm)
            p_h[st] = float(np.real(np.sum(np.conj(psi) * (-1j * np.einsum("ij,sjw->siw", Dz, psi, optimize=True)))) / nrm)
            max_nerr = max(max_nerr, abs(nrm - 1.0))

        a_z = 2.0 * float(np.polyfit(t_h, z_h, 2)[0])
        dp_dt = float(np.polyfit(t_h, p_h, 1)[0])
        rev_err = 0.0
        if do_rev:
            Uw_b = np.conj(np.transpose(Uw_half, (0, 2, 1)))
            Uz_b = np.conj(np.transpose(Uz, (0, 2, 1)))
            pb = psi.copy()
            for _ in range(n_steps):
                pb = _step(pb, Uw_b, Uz_b)
            rev_err = float(np.linalg.norm(pb - pkt_init))
        return {
            "a_z": a_z, "dp_dt": dp_dt, "comm_dpdt_t0": comm_dpdt_t0,
            "max_norm_err": max_nerr, "rev_err": rev_err, "psi_end": psi,
        }

    g0 = P25C_G_MILL
    qE_hover = m_eff * g0
    P_neg_hover_t0 = _measure_p_neg(pkt_init)
    r_grav = _evolve_5d_millikan(g0, 0.0, 0.0)
    r_em = _evolve_5d_millikan(0.0, qE_hover, 0.0)
    r_hover_aw0 = _evolve_5d_millikan(g0, qE_hover, 0.0, do_rev=True)
    r_hover_aw1 = _evolve_5d_millikan(g0, qE_hover, 1.0)
    P_neg_hover_tend = _measure_p_neg(r_hover_aw0["psi_end"])

    # Full-duration (T = 4.0) dt/2 refinement check on BOTH aw=0 hover AND aw=1 MUST-FAIL!
    r_hover_aw0_dt2 = _evolve_5d_millikan(g0, qE_hover, 0.0, dt=0.5 * P25C_DT_MILL, n_steps=2 * P25C_NSTEPS_MILL)
    r_hover_aw1_dt2 = _evolve_5d_millikan(g0, qE_hover, 1.0, dt=0.5 * P25C_DT_MILL, n_steps=2 * P25C_NSTEPS_MILL)
    full_T_dt2_a_hover_diff = abs(r_hover_aw0_dt2["a_z"] - r_hover_aw0["a_z"]) / g0
    full_T_dt2_dpdt_hover_diff = abs(r_hover_aw0_dt2["dp_dt"] - r_hover_aw0["dp_dt"]) / (m_eff * g0)
    full_T_dt2_aw1_diff = abs(r_hover_aw1_dt2["a_z"] - r_hover_aw1["a_z"]) / g0

    # Short-time deterministic Chebyshev unsplit verifier (T_ch = 0.04) confirming 2nd-order Strang scaling ~4.0
    n_ch = 4
    T_ch = n_ch * P25C_DT_MILL
    Phi_ch = g0 * z_grid
    N_ch = 1.0 + Phi_ch
    S_ch = 1.0 - Phi_ch
    f_ch = N_ch / S_ch
    H_dz_ch = -1j * 0.5 * (f_ch[:, None] * Dz + Dz * f_ch[None, :])
    V_em_ch = -qE_hover * z_grid
    def _apply_H_ch(p_4zw: np.ndarray) -> np.ndarray:
        tmp = np.transpose(p_4zw, (1, 0, 2)).reshape(Nz, 4 * Nw)
        hw_p = (tmp @ Hw_flat.T) * N_ch[:, None] + tmp * V_em_ch[:, None]
        out_ = np.transpose(hw_p.reshape(Nz, 4, Nw), (1, 0, 2))
        hz_p = np.einsum("ij,sjw->siw", H_dz_ch, p_4zw, optimize=True)
        return out_ + np.einsum("rs,szw->rzw", cl["a3"], hz_p, optimize=True)

    spec_bound = 1.15 * (
        float(np.max(np.abs(ev_w_all))) * float(np.max(N_ch))
        + float(np.max(np.abs(sla.eigvalsh(H_dz_ch))))
        + float(np.max(np.abs(V_em_ch)))
    )
    tau_ch = spec_bound * T_ch
    m_terms = int(math.ceil(tau_ch + 32.0))
    T0 = pkt_init.copy()
    T1 = _apply_H_ch(pkt_init) / spec_bound
    psi_cheb = spsp.jv(0, tau_ch) * T0 + 2.0 * (-1j) * spsp.jv(1, tau_ch) * T1
    for kk in range(2, m_terms + 1):
        T2 = 2.0 * (_apply_H_ch(T1) / spec_bound) - T0
        psi_cheb = psi_cheb + 2.0 * ((-1j) ** kk) * spsp.jv(kk, tau_ch) * T2
        T0, T1 = T1, T2
    r_ch_k1 = _evolve_5d_millikan(g0, qE_hover, 0.0, dt=P25C_DT_MILL, n_steps=n_ch)
    r_ch_k2 = _evolve_5d_millikan(g0, qE_hover, 0.0, dt=0.5 * P25C_DT_MILL, n_steps=2 * n_ch)
    cheb_vs_strang_l2 = float(np.linalg.norm(psi_cheb - r_ch_k1["psi_end"]))
    cheb_vs_strang_dt2_l2 = float(np.linalg.norm(psi_cheb - r_ch_k2["psi_end"]))
    strang_order_ratio = cheb_vs_strang_l2 / max(cheb_vs_strang_dt2_l2, 1.0e-16)

    # --- Part B: Live 5D Geometry-3 Full Metric-Coupled ZAMO Spin Precession Scan ---
    w_g, Dw_g = _fourier_diff_matrix_odd(P25C_NW_GEO3, P25C_LW_GEO3)
    M_geo3 = _two_wall_mass_profile(w_g, M0=2.6, H0=P25C_H0_GEO3, delta=P25C_DW_GEO3, M_asym=2.6)
    Hw_g = _build_1d_w_dirac_hamiltonian(Dw_g, M_geo3)
    modes_g3 = _extract_ground_bilayer_modes(Hw_g, w_g)
    m_g3 = modes_g3["m_eff"]
    Nw_g = P25C_NW_GEO3

    def _build_5d_zamo_hamiltonian(qB_v: float, Bgz_v: float, xi_v: float, nf: int = P25C_NFOCK_PREC, m_L: int = 0) -> np.ndarray:
        """
        Exact full metric-coupled 5D Geometry-3 ZAMO Dirac Hamiltonian derived in P25A:
          H_ZAMO = H_w + alpha_x Pi_x + alpha_y Pi_y + (Bgz/2) * [ (m_L - n_op) I_4 + xi * (1/2) Sig_z ]
        Notice the orbital metric shift +(Bgz/2)(m_L - n_op) is ALWAYS active (even at xi = 0!).
        """
        if qB_v < 0.0:
            raise ValueError(f"qB_v must be non-negative, got {qB_v}")
        a_op = np.zeros((nf, nf), dtype=np.complex128)
        for n_i in range(1, nf):
            a_op[n_i - 1, n_i] = math.sqrt(float(n_i))
        ad_op = a_op.conj().T
        n_op = np.diag(np.arange(nf, dtype=np.float64))
        I_f = np.eye(nf, dtype=np.complex128)
        I_w = np.eye(Nw_g, dtype=np.complex128)
        I_4w = np.eye(4 * Nw_g, dtype=np.complex128)
        H_tot = np.kron(I_f, Hw_g)
        if qB_v > 0.0:
            Pix = math.sqrt(0.5 * qB_v) * (a_op + ad_op)
            Piy = -1j * math.sqrt(0.5 * qB_v) * (a_op - ad_op)
            H_tot = H_tot + np.kron(Pix, np.kron(cl["a1"], I_w)) + np.kron(Piy, np.kron(cl["a2"], I_w))
        if Bgz_v != 0.0:
            # FULL orbital metric-shift coupling +(Bgz/2)*(m_L - n_op) active for ALL xi!
            H_tot = H_tot + (0.5 * Bgz_v) * np.kron(m_L * I_f - n_op, I_4w)
            if xi_v != 0.0:
                H_tot = H_tot + (0.25 * xi_v * Bgz_v) * np.kron(I_f, np.kron(cl["Sig_z"], I_w))
        return H_tot

    def _find_n0_spin_doublet(H_mat: np.ndarray, qB_v: float, Bgz_v: float, nf: int = P25C_NFOCK_PREC, m_L: int = 0) -> Tuple[float, float, np.ndarray, np.ndarray]:
        ev, vc = sla.eigh(H_mat)
        n_op_f = np.kron(np.diag(np.arange(nf, dtype=np.float64)), np.eye(4 * Nw_g, dtype=np.complex128))
        Sz_f = np.kron(np.eye(nf, dtype=np.complex128), np.kron(0.5 * cl["Sig_z"], np.eye(Nw_g, dtype=np.complex128)))
        e_hi = math.sqrt(m_g3 * m_g3 + 4.0 * qB_v) + 0.5 * abs(Bgz_v) * (abs(m_L) + 2) + 0.05
        e_lo = max(1.0e-6, 0.4 * m_g3 + 0.5 * Bgz_v * (m_L - 1) - 0.02)
        phys_idx = [i for i in range(len(ev)) if e_lo < ev[i] < e_hi]
        clusters: List[List[int]] = []
        for idx in phys_idx:
            if not clusters or abs(ev[idx] - ev[clusters[-1][0]]) > 1.0e-9:
                clusters.append([idx])
            else:
                clusters[-1].append(idx)
        ups: List[Tuple[float, np.ndarray]] = []
        dns: List[Tuple[float, np.ndarray]] = []
        sep_op = n_op_f + 0.25 * Sz_f
        for cl_idx in clusters:
            V_cl = vc[:, cl_idx]
            if len(cl_idx) > 1:
                _, U_cl = sla.eigh(V_cl.conj().T @ sep_op @ V_cl)
                V_cl = V_cl @ U_cl
            for j in range(V_cl.shape[1]):
                v = V_cl[:, j]
                if float(np.real(np.vdot(v, n_op_f @ v))) < 0.65:
                    sz_exp = float(np.real(np.vdot(v, Sz_f @ v)))
                    # True Rayleigh-quotient eigenvalue v^H H v (NEVER collapse cluster energies to ev[cl_idx[0]]!)
                    e_true = float(np.real(np.vdot(v, H_mat @ v)))
                    if sz_exp > 0.2:
                        ups.append((e_true, v))
                    elif sz_exp < -0.2:
                        dns.append((e_true, v))
        ups.sort(key=lambda c: c[0])
        dns.sort(key=lambda c: c[0])
        return ups[0][0], dns[0][0], ups[0][1], dns[0][1]

    # Exact symmetry & truncation verification: |[H_Landau, J_z]| == 0 on interior Fock subspace (n < Nf - 1)
    Nf = P25C_NFOCK_PREC
    I_fw_Sz = np.kron(np.eye(Nf, dtype=np.complex128), np.kron(0.5 * cl["Sig_z"], np.eye(Nw_g, dtype=np.complex128)))
    I_fw_Sx = np.kron(np.eye(Nf, dtype=np.complex128), np.kron(0.5 * cl["Sig_x"], np.eye(Nw_g, dtype=np.complex128)))
    I_fw_Sy = np.kron(np.eye(Nf, dtype=np.complex128), np.kron(0.5 * cl["Sig_y"], np.eye(Nw_g, dtype=np.complex128)))
    n_op_fw = np.kron(np.diag(np.arange(Nf, dtype=np.float64)), np.eye(4 * Nw_g, dtype=np.complex128))
    H_L_chk = _build_5d_zamo_hamiltonian(P25C_QB_PREC_REL, 0.0, 1.0, nf=Nf, m_L=0)
    Jz_op = -n_op_fw + I_fw_Sz
    sub_int = np.diag(n_op_fw) < (Nf - 1)
    comm_HL_Jz_interior = float(np.max(np.abs((H_L_chk @ Jz_op - Jz_op @ H_L_chk)[np.ix_(sub_int, sub_int)])))

    # Numerical Bgz scan & secant zero-crossing extraction at TWO distinct magnetic field strengths
    # (weak qB1 = 2e-5 and relativistic qB2 = 2e-4 where exact crossing is -7.43% below NR 2*qB/m!):
    def _scan_bgz_crossing(qB_v: float, nf: int = Nf, m_L: int = 0) -> Dict[str, Any]:
        H_em = _build_5d_zamo_hamiltonian(qB_v, 0.0, 1.0, nf=nf, m_L=m_L)
        E_eu, E_ed, v_eu, v_ed = _find_n0_spin_doublet(H_em, qB_v, 0.0, nf=nf, m_L=m_L)
        gap_em = E_eu - E_ed
        g_em_m = float((E_ed ** 2 - E_eu ** 2) / qB_v)

        # Bracket using rough NR scale Bg_nr = 2 qB / m_g3: scan at 0.4 * Bg_nr and 1.2 * Bg_nr (NO exact answer plugged in!)
        Bg_nr = 2.0 * qB_v / m_g3
        Bg_a = 0.4 * Bg_nr
        Bg_b = 1.2 * Bg_nr
        Eu_a, Ed_a, _, _ = _find_n0_spin_doublet(_build_5d_zamo_hamiltonian(qB_v, Bg_a, 1.0, nf=nf, m_L=m_L), qB_v, Bg_a, nf=nf, m_L=m_L)
        Eu_b, Ed_b, _, _ = _find_n0_spin_doublet(_build_5d_zamo_hamiltonian(qB_v, Bg_b, 1.0, nf=nf, m_L=m_L), qB_v, Bg_b, nf=nf, m_L=m_L)
        gap_a = Eu_a - Ed_a
        gap_b = Eu_b - Ed_b
        # Secant root extraction from the two scanned points!
        Bg_zero = Bg_a + (Bg_b - Bg_a) * (-gap_a) / (gap_b - gap_a)
        Eu_z, Ed_z, _, _ = _find_n0_spin_doublet(_build_5d_zamo_hamiltonian(qB_v, Bg_zero, 1.0, nf=nf, m_L=m_L), qB_v, Bg_zero, nf=nf, m_L=m_L)
        gap_at_zero = Eu_z - Ed_z

        # Measure xi=0 MUST-FAIL at scanned Bg_zero WITH FULL ORBITAL METRIC SHIFT RETAINED!
        Eu_0, Ed_0, _, _ = _find_n0_spin_doublet(_build_5d_zamo_hamiltonian(qB_v, Bg_zero, 0.0, nf=nf, m_L=m_L), qB_v, Bg_zero, nf=nf, m_L=m_L)
        gap_xi0 = Eu_0 - Ed_0

        Bg_exact_all_orders = 2.0 * (math.sqrt(m_g3 * m_g3 + 2.0 * qB_v) - m_g3)
        return {
            "qB": qB_v,
            "Bg_nr_approx": Bg_nr,
            "Bg_exact_all_orders": Bg_exact_all_orders,
            "Bg_zero_scanned": float(Bg_zero),
            "Bg_scan_vs_exact_rel_err": float(abs(Bg_zero - Bg_exact_all_orders) / Bg_exact_all_orders),
            "rel_shift_vs_nr": float(Bg_zero / Bg_nr - 1.0),
            "gap_em": float(gap_em),
            "gap_scan_lo": float(gap_a),
            "gap_scan_hi": float(gap_b),
            "gap_at_zero_xi1": float(gap_at_zero),
            "gap_at_zero_xi0_mustfail": float(gap_xi0),
            "signed_ratio_xi0_over_em": float(gap_xi0 / gap_em),
            "g_em_meas": g_em_m,
            "v_em_up": v_eu,
            "v_em_dn": v_ed,
        }

    scan_weak = _scan_bgz_crossing(P25C_QB_PREC_WEAK, nf=Nf, m_L=0)
    scan_rel = _scan_bgz_crossing(P25C_QB_PREC_REL, nf=Nf, m_L=0)
    # Verify m_L-invariance (m_L = 2 vs m_L = 0) and Fock-cutoff stability (Nf = 10 vs Nf = 7) on relativistic qB2!
    Eu_m2, Ed_m2, _, _ = _find_n0_spin_doublet(
        _build_5d_zamo_hamiltonian(P25C_QB_PREC_REL, scan_rel["Bg_zero_scanned"], 1.0, nf=Nf, m_L=2),
        P25C_QB_PREC_REL, scan_rel["Bg_zero_scanned"], nf=Nf, m_L=2,
    )
    mL_invariance_err = abs((Eu_m2 - Ed_m2) - scan_rel["gap_at_zero_xi1"])
    Eu_f10, Ed_f10, _, _ = _find_n0_spin_doublet(
        _build_5d_zamo_hamiltonian(P25C_QB_PREC_REL, scan_rel["Bg_zero_scanned"], 0.0, nf=P25C_NFOCK_PREC_FINE, m_L=0),
        P25C_QB_PREC_REL, scan_rel["Bg_zero_scanned"], nf=P25C_NFOCK_PREC_FINE, m_L=0,
    )
    fock_cutoff_conv_err = abs((Eu_f10 - Ed_f10) - scan_rel["gap_at_zero_xi0_mustfail"]) / abs(scan_rel["gap_at_zero_xi0_mustfail"])

    # Rest-frame (qB = 0, p_perp = 0) pure-GM 4*Nw_g bilayer measurement (NO unused Fock ladder!):
    Bg_w = scan_weak["Bg_zero_scanned"]
    I_w_only = np.eye(Nw_g, dtype=np.complex128)
    Sx_rest = np.kron(0.5 * cl["Sig_x"], I_w_only)
    Sy_rest = np.kron(0.5 * cl["Sig_y"], I_w_only)
    H_gm_rest_xi1 = Hw_g + (0.25 * Bg_w) * np.kron(cl["Sig_z"], I_w_only)
    H_gm_rest_xi0 = Hw_g.copy()
    v_rest_up = modes_g3["v_up"]
    v_rest_dn = modes_g3["v_dn"]
    g_grav_xi1_meas = float(2.0 * (np.real(np.vdot(v_rest_up, H_gm_rest_xi1 @ v_rest_up)) - np.real(np.vdot(v_rest_dn, H_gm_rest_xi1 @ v_rest_dn))) / Bg_w)
    g_grav_xi0_meas = float(2.0 * (np.real(np.vdot(v_rest_up, H_gm_rest_xi0 @ v_rest_up)) - np.real(np.vdot(v_rest_dn, H_gm_rest_xi0 @ v_rest_dn))) / Bg_w)
    sx_rest_off = np.vdot(v_rest_up, Sx_rest @ v_rest_dn)
    psi_rest_sx0 = (v_rest_up + (np.conj(sx_rest_off) / abs(sx_rest_off)) * v_rest_dn) / math.sqrt(2.0)

    # Prepare live transverse spin state in the physical finite-qB Landau n=0 subspace (aligned to +x: <S_y(0)> = 0;
    # exact relativistic Foldy-Wouthuysen <S_x(0)> = (1/2) * sqrt((E_dn + m_g3)/(2 E_dn)) ~ 0.49788 < 0.5!)
    v_em_up = scan_weak["v_em_up"]
    v_em_dn = scan_weak["v_em_dn"]
    sx_off = np.vdot(v_em_up, I_fw_Sx @ v_em_dn)
    phase_align = np.conj(sx_off) / abs(sx_off)
    psi_sx0 = (v_em_up + phase_align * v_em_dn) / math.sqrt(2.0)

    def _evolve_live_precession(
        H_mat: np.ndarray, psi_0: np.ndarray, Sx_op: np.ndarray, Sy_op: np.ndarray,
        do_rk4_check: bool = False, do_expm_full_T: bool = False
    ) -> Dict[str, float]:
        ev, vc = sla.eigh(H_mat)
        c0 = vc.conj().T @ psi_0
        ts_p = np.linspace(0.0, P25C_T_PREC, 41)
        sx_t = np.zeros(len(ts_p), dtype=np.float64)
        sy_t = np.zeros(len(ts_p), dtype=np.float64)
        for i_t, tv in enumerate(ts_p):
            psi_t = vc @ (c0 * np.exp(-1j * ev * tv))
            sx_t[i_t] = float(np.real(np.vdot(psi_t, Sx_op @ psi_t)))
            sy_t[i_t] = float(np.real(np.vdot(psi_t, Sy_op @ psi_t)))
        ang = np.unwrap(np.arctan2(sy_t, sx_t))
        slope, intercept = np.polyfit(ts_p, ang, 1)
        max_phase_fit_resid = float(np.max(np.abs(ang - (slope * ts_p + intercept))))
        out: Dict[str, float] = {
            "omega_spin": float(slope),
            "sx_0": float(sx_t[0]),
            "sx_end": float(sx_t[-1]),
            "sy_end": float(sy_t[-1]),
            "max_phase_fit_resid": max_phase_fit_resid,
        }
        if do_rk4_check:
            T_chk = 2.0
            n_rk = 2000
            h_rk = T_chk / n_rk
            p_rk = psi_0.copy()
            for _ in range(n_rk):
                k1 = -1j * (H_mat @ p_rk)
                k2 = -1j * (H_mat @ (p_rk + 0.5 * h_rk * k1))
                k3 = -1j * (H_mat @ (p_rk + 0.5 * h_rk * k2))
                k4 = -1j * (H_mat @ (p_rk + h_rk * k3))
                p_rk = p_rk + (h_rk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            p_exact = vc @ (c0 * np.exp(-1j * ev * T_chk))
            out["eigh_vs_rk4_l2"] = float(np.linalg.norm(p_rk - p_exact))
        if do_expm_full_T:
            # Independent full-interval T = 2000 matrix-exponential propagator check (no eigendecomposition!)
            p_expm = sla.expm(-1j * H_mat * P25C_T_PREC) @ psi_0
            p_end_eig = vc @ (c0 * np.exp(-1j * ev * P25C_T_PREC))
            out["eigh_vs_expm_T2000_l2"] = float(np.linalg.norm(p_expm - p_end_eig))
        return out

    prec_em = _evolve_live_precession(_build_5d_zamo_hamiltonian(P25C_QB_PREC_WEAK, 0.0, 1.0, nf=Nf), psi_sx0, I_fw_Sx, I_fw_Sy)
    prec_gm_rest_xi1 = _evolve_live_precession(H_gm_rest_xi1, psi_rest_sx0, Sx_rest, Sy_rest)
    prec_both_xi1 = _evolve_live_precession(
        _build_5d_zamo_hamiltonian(P25C_QB_PREC_WEAK, Bg_w, 1.0, nf=Nf), psi_sx0, I_fw_Sx, I_fw_Sy,
        do_rk4_check=True, do_expm_full_T=True,
    )
    prec_both_xi0 = _evolve_live_precession(
        _build_5d_zamo_hamiltonian(P25C_QB_PREC_WEAK, Bg_w, 0.0, nf=Nf), psi_sx0, I_fw_Sx, I_fw_Sy,
        do_rk4_check=True,
    )

    # Strip large eigenvectors from scan dicts before serialization
    scan_weak_clean = {k: v for k, v in scan_weak.items() if k not in ("v_em_up", "v_em_dn")}
    scan_rel_clean = {k: v for k, v in scan_rel.items() if k not in ("v_em_up", "v_em_dn")}

    # --- Part C: Stage 1 (Probe 24) parametric small-kap/sig^2 scale estimates (imported scaling, NOT live kap solve) ---
    a_bohr_m = 5.2917721e-11
    ell_nuc_m = 1.0e-15
    kap_safe_m2 = 1.0e-32
    kap_planck_m2 = 1.616255e-35 ** 2
    bohr_shift_kap_safe = 1.5 * kap_safe_m2 / (a_bohr_m ** 2)
    nuc_shift_kap_safe = 1.5 * kap_safe_m2 / (ell_nuc_m ** 2)
    nuc_shift_kap_planck = 1.5 * kap_planck_m2 / (ell_nuc_m ** 2)

    return {
        "millikan_5d_bilayer": {
            "m_eff": m_eff,
            "v2_band_avg": v2_avg,
            "g0": g0,
            "qE_hover": qE_hover,
            "P_neg_hover_t0": P_neg_hover_t0,
            "P_neg_hover_tend": P_neg_hover_tend,
            "a_grav_over_g": float(r_grav["a_z"] / g0),
            "a_em_over_g": float(r_em["a_z"] / g0),
            "a_hover_aw0_over_g": float(r_hover_aw0["a_z"] / g0),
            "a_hover_aw1_mustfail_over_g": float(r_hover_aw1["a_z"] / g0),
            "dpdt_grav_over_mg": float(r_grav["dp_dt"] / (m_eff * g0)),
            "dpdt_em_over_mg": float(r_em["dp_dt"] / (m_eff * g0)),
            "dpdt_hover_aw0_over_mg": float(r_hover_aw0["dp_dt"] / (m_eff * g0)),
            "dpdt_hover_aw1_mustfail_over_mg": float(r_hover_aw1["dp_dt"] / (m_eff * g0)),
            "comm_dpdt_grav_over_mg": float(r_grav["comm_dpdt_t0"] / (m_eff * g0)),
            "comm_dpdt_em_over_mg": float(r_em["comm_dpdt_t0"] / (m_eff * g0)),
            "comm_dpdt_hover_over_mg": float(r_hover_aw0["comm_dpdt_t0"] / (m_eff * g0)),
            "hover_ehrenfest_pred_over_mg": float(-1.5 * v2_avg),
            "full_T_dt2_a_hover_diff": float(full_T_dt2_a_hover_diff),
            "full_T_dt2_dpdt_hover_diff": float(full_T_dt2_dpdt_hover_diff),
            "full_T_dt2_aw1_diff": float(full_T_dt2_aw1_diff),
            "hover_rev_err": float(r_hover_aw0["rev_err"]),
            "max_norm_err": float(max(r_grav["max_norm_err"], r_em["max_norm_err"], r_hover_aw0["max_norm_err"], r_hover_aw1["max_norm_err"])),
            "cheb_vs_strang_l2": cheb_vs_strang_l2,
            "cheb_vs_strang_dt2_l2": cheb_vs_strang_dt2_l2,
            "strang_order_ratio": strang_order_ratio,
        },
        "spin_precession_5d_geo3": {
            "m_eff_geo3": m_g3,
            "comm_HL_Jz_interior": comm_HL_Jz_interior,
            "mL_invariance_err": float(mL_invariance_err),
            "fock_cutoff_conv_err": float(fock_cutoff_conv_err),
            "g_em_5d_meas": scan_weak["g_em_meas"],
            "g_grav_xi1_meas": g_grav_xi1_meas,
            "g_grav_xi0_meas": g_grav_xi0_meas,
            "g_ratio_em_over_grav_xi1": float(scan_weak["g_em_meas"] / g_grav_xi1_meas),
            "scan_weak_qB1": scan_weak_clean,
            "scan_rel_qB2": scan_rel_clean,
            "prec_em": prec_em,
            "prec_gm_rest_xi1": prec_gm_rest_xi1,
            "prec_both_xi1_pass": prec_both_xi1,
            "prec_both_xi0_mustfail": prec_both_xi0,
            "signed_cancel_ratio_xi1": float(prec_both_xi1["omega_spin"] / prec_em["omega_spin"]),
            "signed_mustfail_ratio_xi0": float(prec_both_xi0["omega_spin"] / prec_em["omega_spin"]),
        },
        "stage1_kap_scale_estimates": {
            "kap_safe_m2": kap_safe_m2,
            "kap_planck_m2": kap_planck_m2,
            "bohr_shift_at_kap_safe": bohr_shift_kap_safe,
            "nuc_shift_at_kap_safe": nuc_shift_kap_safe,
            "nuc_shift_at_kap_planck": nuc_shift_kap_planck,
        },
    }


def run_p25c() -> Dict[str, Any]:
    kk = _run_p25c_geo3_kk_photon_force()
    dirac = _run_p25c_5d_millikan_and_spin_precession()
    out: Dict[str, Any] = {
        "module": "P25C",
        "passed": False,
        "geo3_kk_photon_force": kk,
        "millikan_5d_bilayer": dirac["millikan_5d_bilayer"],
        "spin_precession_5d_geo3": dirac["spin_precession_5d_geo3"],
        "stage1_kap_scale_estimates": dirac["stage1_kap_scale_estimates"],
    }
    out["passed"] = _check_p25c_acceptance(out)
    return out


# =============================================================================
# SINGLE SHARED ACCEPTANCE PREDICATES & STRICT OFFLINE SCHEMA VALIDATOR
# =============================================================================

def _check_p25a_acceptance(p25a: Dict[str, Any]) -> bool:
    try:
        req_a = {"module", "passed", "sympy", "derived_couplings", "g_em_derived", "tetrad_g_grav_xi1", "tetrad_g_grav_xi0"}
        if not isinstance(p25a, dict) or set(p25a.keys()) != req_a or p25a["module"] != "P25A":
            return False
        sym_a = p25a["sympy"]
        req_sa = {
            "tegr_poisson_exact", "gm_and_maxwell_exact", "c3_pos_poisson_exact",
            "four_form_zero_contamination_exact", "kinetic_q_bd_exact",
            "curved_4sector_lorentz_exact", "dirac_3tetrad_and_em_exact",
            "landau_vxb_vxbg_exact",
        }
        if not isinstance(sym_a, dict) or set(sym_a.keys()) != req_sa or not all(_is_bool(sym_a[k]) and sym_a[k] is True for k in req_sa):
            return False
        dc = p25a["derived_couplings"]
        dc_exp = {
            "tegr_poisson_coeff": 4.0 * math.pi,
            "maxwell_poisson_coeff": 1.0,
            "c3_pos_newton_boost": 1.5,
            "c3_pos_tii_coeff": 0.5,
            "c3_pos_psi_t00_coeff": 0.5,
            "c3_pos_psi_tii_coeff": 0.5,
            "kinetic_q_boost_val": 1.125,
            "kinetic_q_gamma_val": 7.0 / 9.0,
            "kinetic_q_phi_tii_coeff": 0.875,
            "kinetic_q_psi_t00_coeff": 0.875,
            "kinetic_q_psi_tii_coeff": 0.125,
        }
        if not isinstance(dc, dict) or set(dc.keys()) != set(dc_exp.keys()):
            return False
        for dk, dv in dc_exp.items():
            if not (_is_finite_real(dc[dk]) and abs(float(dc[dk]) - dv) < 1.0e-13):
                return False
        if not (_is_finite_real(p25a["g_em_derived"]) and abs(float(p25a["g_em_derived"]) - 2.0) < 1.0e-14):
            return False
        t1, t0 = p25a["tetrad_g_grav_xi1"], p25a["tetrad_g_grav_xi0"]
        t_names = {"schwinger_time_gauge", "symmetric_tetrad", "shift_in_e0"}
        if not (isinstance(t1, dict) and isinstance(t0, dict) and set(t1.keys()) == t_names and set(t0.keys()) == t_names):
            return False
        for tn in t_names:
            if not (_is_finite_real(t1[tn]) and abs(float(t1[tn]) - 1.0) < 1.0e-14):
                return False
        for tn, ev in [("schwinger_time_gauge", 0.0), ("symmetric_tetrad", 1.0), ("shift_in_e0", 2.0)]:
            if not (_is_finite_real(t0[tn]) and abs(float(t0[tn]) - ev) < 1.0e-14):
                return False
        return True
    except Exception:
        return False


def _check_p25b_acceptance(p25b: Dict[str, Any]) -> bool:
    try:
        req_b = {"module", "passed", "two_body_coupled", "landau_vxb_vxbg"}
        if not isinstance(p25b, dict) or set(p25b.keys()) != req_b or p25b["module"] != "P25B":
            return False

        tb = p25b["two_body_coupled"]
        req_tb = {
            "qball_max_ode_res", "poisson_fd_rel_resid", "M1_bare", "M2_bare",
            "N1_bare", "N2_bare", "q1_bal", "q2_bal", "charge_match_rel_diff",
            "a1_newt_ref", "a2_newt_ref", "inv_sq_scaling",
            "hover_dt2_ratio1", "hover_dt2_ratio2", "hover_dt_vs_dt2_diff", "cases",
        }
        if not isinstance(tb, dict) or set(tb.keys()) != req_tb:
            return False
        for fk in req_tb - {"cases", "inv_sq_scaling"}:
            if not _is_finite_real(tb[fk]):
                return False
        if not (0.0 <= tb["qball_max_ode_res"] < 1.0e-8 and 0.0 <= tb["poisson_fd_rel_resid"] < 1.0e-12):
            return False
        if not (50.0 < tb["M1_bare"] < 80.0 and 80.0 < tb["M2_bare"] < 130.0 and 40.0 < tb["N1_bare"] < 90.0 and 80.0 < tb["N2_bare"] < 160.0):
            return False
        q1_e = math.sqrt(4.0 * math.pi * P25B_G_TWOBODY) * (tb["M1_bare"] / tb["N1_bare"])
        q2_e = math.sqrt(4.0 * math.pi * P25B_G_TWOBODY) * (tb["M2_bare"] / tb["N2_bare"])
        a1_ref_e = +P25B_G_TWOBODY * tb["M2_bare"] / (P25B_R0 ** 2)
        a2_ref_e = -P25B_G_TWOBODY * tb["M1_bare"] / (P25B_R0 ** 2)
        if abs(tb["q1_bal"] - q1_e) >= 1.0e-14 or abs(tb["q2_bal"] - q2_e) >= 1.0e-14:
            return False
        if abs(tb["a1_newt_ref"] - a1_ref_e) >= 1.0e-16 or abs(tb["a2_newt_ref"] - a2_ref_e) >= 1.0e-16:
            return False

        tc = tb["cases"]
        tc_specs = {
            "pure_gravity_tegr": ("tegr", False, +1.0, 1.0, +1.0, 0.015),
            "pure_coulomb_repel": ("none", True, +1.0, 1.0, -1.0, 0.015),
            "pure_coulomb_attract": ("none", True, -1.0, 1.0, +1.0, 0.015),
            "unified_balance_hover": ("tegr", True, +1.0, 1.0, 0.0, 0.01),
            "unified_opposite_2x": ("tegr", True, -1.0, 1.0, +2.0, 0.025),
            "sweep_half_q": ("tegr", True, +1.0, 0.5, +0.75, 0.02),
            "sweep_1p5_q": ("tegr", True, +1.0, 1.5, -1.25, 0.025),
            "mustfail_c3_pos_balance_break": ("pos_c3", True, +1.0, 1.0, +0.5, 0.02),
            "mustfail_kinetic_q_balance_break": ("kinetic_q", True, +1.0, 1.0, +0.125, 0.015),
        }
        req_tce = {
            "grav_mode", "use_em", "w2_sign", "q_scale", "expected_ratio_over_newt",
            "M1", "M2", "N1", "N2", "Q1", "Q2",
            "a1_raw", "a2_raw", "a1_iso", "a2_iso", "a1_mut", "a2_mut",
            "a1_mut_over_newt", "a2_mut_over_newt",
            "max_dN_rel", "max_dQ_rel", "max_rim_frac",
            "max_dN_rel_iso", "max_dQ_rel_iso", "max_rim_frac_iso",
        }
        if not isinstance(tc, dict) or set(tc.keys()) != set(tc_specs.keys()):
            return False
        for ck, (gm_e, uem_e, w2s_e, qsc_e, exp_r, tol_r) in tc_specs.items():
            c = tc[ck]
            if not isinstance(c, dict) or set(c.keys()) != req_tce:
                return False
            if c["grav_mode"] != gm_e or not (_is_bool(c["use_em"]) and c["use_em"] is uem_e):
                return False
            for fk in req_tce - {"grav_mode", "use_em"}:
                if not _is_finite_real(c[fk]):
                    return False
            if abs(c["w2_sign"] - w2s_e) >= 1.0e-14 or abs(c["q_scale"] - qsc_e) >= 1.0e-14 or abs(c["expected_ratio_over_newt"] - exp_r) >= 1.0e-14:
                return False
            if abs(c["M1"] - tb["M1_bare"]) >= 5.0e-3 * tb["M1_bare"] or abs(c["M2"] - tb["M2_bare"]) >= 5.0e-3 * tb["M2_bare"]:
                return False
            if abs(c["N1"] - tb["N1_bare"]) >= 1.0e-12 * tb["N1_bare"] or abs(c["N2"] - w2s_e * tb["N2_bare"]) >= 1.0e-12 * tb["N2_bare"]:
                return False
            if abs(c["a1_mut"] - (c["a1_raw"] - c["a1_iso"])) >= 1.0e-15 or abs(c["a2_mut"] - (c["a2_raw"] - c["a2_iso"])) >= 1.0e-15:
                return False
            if abs(c["a1_iso"]) >= 1.0e-7 or abs(c["a2_iso"]) >= 1.0e-7:
                return False
            if abs(c["a1_mut_over_newt"] - c["a1_mut"] / a1_ref_e) >= 1.0e-12 or abs(c["a2_mut_over_newt"] - c["a2_mut"] / a2_ref_e) >= 1.0e-12:
                return False
            if abs(c["a1_mut_over_newt"] - exp_r) >= tol_r or abs(c["a2_mut_over_newt"] - exp_r) >= tol_r:
                return False
            if uem_e:
                if abs(c["Q1"] - qsc_e * q1_e * c["N1"]) >= 1.0e-12 or abs(c["Q2"] - qsc_e * q2_e * c["N2"]) >= 1.0e-12:
                    return False
            else:
                if abs(c["Q1"]) >= 1.0e-15 or abs(c["Q2"]) >= 1.0e-15:
                    return False
            if not (0.0 <= c["max_dN_rel"] < 1.0e-11 and 0.0 <= c["max_dQ_rel"] < 1.0e-11 and 0.0 <= c["max_rim_frac"] < 1.0e-5):
                return False
            if not (0.0 <= c["max_dN_rel_iso"] < 1.0e-11 and 0.0 <= c["max_dQ_rel_iso"] < 1.0e-11 and 0.0 <= c["max_rim_frac_iso"] < 1.0e-5):
                return False

        # Verify exact conserved charge match across pure_coulomb_repel & unified_balance_hover (strictly nonnegative!)
        qp_c = tc["pure_coulomb_repel"]["Q1"] * tc["pure_coulomb_repel"]["Q2"]
        qp_h = tc["unified_balance_hover"]["Q1"] * tc["unified_balance_hover"]["Q2"]
        cm_e = abs(qp_h - qp_c) / abs(qp_c)
        if not (0.0 <= tb["charge_match_rel_diff"] < 1.0e-11) or abs(tb["charge_match_rel_diff"] - cm_e) >= 1.0e-14:
            return False

        # Verify inverse-square scaling at R0_alt = 12.0
        inv = tb["inv_sq_scaling"]
        req_inv = {"R0_alt", "a1_grav_R12", "a2_grav_R12", "a1_coul_R12", "a2_coul_R12", "p_grav_1", "p_grav_2", "p_coul_1", "p_coul_2"}
        if not isinstance(inv, dict) or set(inv.keys()) != req_inv or not all(_is_finite_real(inv[k]) for k in req_inv):
            return False
        if abs(inv["R0_alt"] - P25B_R0_ALT) >= 1.0e-14:
            return False
        log_R = math.log(P25B_R0_ALT / P25B_R0)
        for pk, a_alt, a_base in [
            ("p_grav_1", inv["a1_grav_R12"], tc["pure_gravity_tegr"]["a1_mut"]),
            ("p_grav_2", inv["a2_grav_R12"], tc["pure_gravity_tegr"]["a2_mut"]),
            ("p_coul_1", inv["a1_coul_R12"], tc["pure_coulomb_repel"]["a1_mut"]),
            ("p_coul_2", inv["a2_coul_R12"], tc["pure_coulomb_repel"]["a2_mut"]),
        ]:
            if a_alt * a_base <= 0.0:
                return False
            p_e = math.log(abs(a_alt / a_base)) / log_R
            if abs(inv[pk] - p_e) >= 1.0e-12 or abs(p_e + 2.0) >= 0.05:
                return False

        dt2_e = max(
            abs(tb["hover_dt2_ratio1"] - tc["unified_balance_hover"]["a1_mut_over_newt"]),
            abs(tb["hover_dt2_ratio2"] - tc["unified_balance_hover"]["a2_mut_over_newt"]),
        )
        if abs(tb["hover_dt_vs_dt2_diff"] - dt2_e) >= 1.0e-14 or dt2_e >= 1.0e-3:
            return False

        # Validate Landau-gauge v x B vs v x B_g (weak-field clean regime Bz = 0.005)
        lg = p25b["landau_vxb_vxbg"]
        req_lg = {
            "E0", "vy0", "Bz", "Bgz", "a_B_point_pred", "a_Bg_point_pred",
            "B_charge_flip_ratio", "Bg_charge_flip_ratio", "Bg_vel_flip_ratio",
            "filter_posQ_over_aB", "filter_negQ_over_aB",
            "filter_posQ_sig7_over_sig5", "cases",
        }
        if not isinstance(lg, dict) or set(lg.keys()) != req_lg:
            return False
        E0_e = math.sqrt(P25B_LG_M ** 2 + P25B_LG_KY ** 2)
        vy0_e = P25B_LG_KY / E0_e
        Bgz_e = P25B_LG_Q * P25B_LG_BZ / E0_e
        for fk, ev in [
            ("E0", E0_e), ("vy0", vy0_e), ("Bz", P25B_LG_BZ), ("Bgz", Bgz_e),
            ("a_B_point_pred", (P25B_LG_Q / E0_e) * vy0_e * P25B_LG_BZ),
            ("a_Bg_point_pred", -vy0_e * Bgz_e),
        ]:
            if not (_is_finite_real(lg[fk]) and abs(float(lg[fk]) - ev) < 1.0e-14):
                return False
        lgc = lg["cases"]
        lg_specs = {
            "pure_B_posQ": (+1.0, +1.0, P25B_LG_BZ, 0.0),
            "pure_B_negQ": (-1.0, +1.0, P25B_LG_BZ, 0.0),
            "pure_Bg_posQ": (+1.0, +1.0, 0.0, Bgz_e),
            "pure_Bg_negQ": (-1.0, +1.0, 0.0, Bgz_e),
            "pure_Bg_posQ_revV": (+1.0, -1.0, 0.0, Bgz_e),
            "both_filter_posQ_straight": (+1.0, +1.0, P25B_LG_BZ, Bgz_e),
            "both_filter_negQ_2x_deflect": (-1.0, +1.0, P25B_LG_BZ, Bgz_e),
            "both_filter_posQ_sig7": (+1.0, +1.0, P25B_LG_BZ, Bgz_e),
        }
        req_lge = {"charge_sign", "vy_sign", "Bz", "Bgz", "sol_success", "a_x", "a_x_pred", "a_x_flux_t0", "Q0", "max_dH_rel", "max_dQ_rel", "dop853_vs_rk4_rel_diff"}
        if not isinstance(lgc, dict) or set(lgc.keys()) != set(lg_specs.keys()):
            return False
        for lk, (cs_e, vs_e, bz_e, bg_e) in lg_specs.items():
            lc = lgc[lk]
            if not isinstance(lc, dict) or set(lc.keys()) != req_lge or lc["sol_success"] is not True:
                return False
            for fk in req_lge - {"sol_success"}:
                if not _is_finite_real(lc[fk]):
                    return False
            for fk, ev in [("charge_sign", cs_e), ("vy_sign", vs_e), ("Bz", bz_e), ("Bgz", bg_e)]:
                if abs(lc[fk] - ev) >= 1.0e-14:
                    return False
            if abs(cs_e * lc["Q0"] - 2.0 * E0_e) >= 0.1:
                return False
            if not (0.0 <= lc["max_dH_rel"] < 1.0e-9 and 0.0 <= lc["max_dQ_rel"] < 1.0e-9 and 0.0 <= lc["dop853_vs_rk4_rel_diff"] < 1.0e-8):
                return False
            ax_pt = (cs_e * P25B_LG_Q / E0_e) * (vs_e * vy0_e) * bz_e - (vs_e * vy0_e) * bg_e
            if abs(lc["a_x_pred"] - ax_pt) >= 1.0e-4 or abs(lc["a_x_flux_t0"] - ax_pt) >= 1.0e-4:
                return False
            if abs(lc["a_x"] - lc["a_x_pred"]) >= 2.0e-5 or abs(lc["a_x_pred"] - lc["a_x_flux_t0"]) >= 1.5e-5:
                return False
        # Strict sign, relative-accuracy, and 1/sigma^2 bandwidth scaling checks on positive-charge filter!
        fpos = lgc["both_filter_posQ_straight"]
        fsig7 = lgc["both_filter_posQ_sig7"]
        if not (fpos["a_x"] > 0.0 and fpos["a_x_pred"] > 0.0 and fpos["a_x_flux_t0"] > 0.0):
            return False
        if not (fsig7["a_x"] > 0.0 and fsig7["a_x_pred"] > 0.0 and fsig7["a_x_flux_t0"] > 0.0):
            return False
        if abs(fpos["a_x"] - fpos["a_x_pred"]) / fpos["a_x_pred"] >= 0.10:
            return False
        if abs(fpos["a_x_flux_t0"] - fpos["a_x_pred"]) / fpos["a_x_pred"] >= 0.15:
            return False
        if abs(fsig7["a_x"] - fsig7["a_x_pred"]) / fsig7["a_x_pred"] >= 0.18:
            return False
        rat_75_e = fsig7["a_x"] / fpos["a_x"]
        if not (_is_finite_real(lg["filter_posQ_sig7_over_sig5"]) and abs(lg["filter_posQ_sig7_over_sig5"] - rat_75_e) < 1.0e-12):
            return False
        if not (0.38 < rat_75_e < 0.62):
            return False

        aB_r = lgc["pure_B_posQ"]["a_x"]
        if aB_r <= 0.0 or lgc["pure_Bg_posQ"]["a_x"] >= 0.0:
            return False
        for fk, ev, tgt, lim in [
            ("B_charge_flip_ratio", lgc["pure_B_negQ"]["a_x"] / aB_r, -1.0, 1.0e-5),
            ("Bg_charge_flip_ratio", lgc["pure_Bg_negQ"]["a_x"] / lgc["pure_Bg_posQ"]["a_x"], +1.0, 1.0e-5),
            ("Bg_vel_flip_ratio", lgc["pure_Bg_posQ_revV"]["a_x"] / lgc["pure_Bg_posQ"]["a_x"], -1.0, 1.0e-5),
            ("filter_posQ_over_aB", fpos["a_x"] / aB_r, 0.0, 0.015),
            ("filter_negQ_over_aB", lgc["both_filter_negQ_2x_deflect"]["a_x"] / aB_r, -2.0, 0.02),
        ]:
            if not (_is_finite_real(lg[fk]) and abs(float(lg[fk]) - ev) < 1.0e-12 and abs(float(lg[fk]) - tgt) < lim):
                return False
        return True
    except Exception:
        return False


def _check_p25c_acceptance(p25c: Dict[str, Any]) -> bool:
    try:
        req_c = {"module", "passed", "geo3_kk_photon_force", "millikan_5d_bilayer", "spin_precession_5d_geo3", "stage1_kap_scale_estimates"}
        if not isinstance(p25c, dict) or set(p25c.keys()) != req_c or p25c["module"] != "P25C":
            return False

        # --- 1. Validate Geo-3 KK-Photon Potential & Force ---
        kk = p25c["geo3_kk_photon_force"]
        req_kk = {
            "m_eff_geo3", "w_mean_L", "w_mean_R", "continuum_bench_rel_err",
            "kk_320", "kk_640_V_LL_short", "kk_640_V_RR_short", "kk_640_V_LR_short",
            "kk_640_F_LL_short", "kk_640_F_RR_short", "kk_640_F_LR_short",
            "kk_640_C_LL", "kk_640_C_RR", "kk_640_C_LR",
            "kk_f91_V_LL_short", "kk_f91_V_RR_short", "kk_f91_V_LR_short",
            "grid_conv_short_rel", "fermion_grid_conv_short_rel",
            "short_range_chiral_split", "long_range_universality_err", "gram_psd_ratio",
            "broken_meissner_M0", "broken_meissner_g0_L", "broken_meissner_g0_R", "broken_meissner_ground_residue_V_LL_over_RR",
            "conditional_eft_scale_conversion",
        }
        req_k320 = {
            "ev0_abs", "g0_L", "g0_R", "M1",
            "V_LL_short_ratio", "V_RR_short_ratio", "V_LR_short_ratio",
            "F_LL_short_ratio", "F_RR_short_ratio", "F_LR_short_ratio",
            "V_LL_long_ratio", "V_RR_long_ratio", "V_LR_long_ratio",
            "C_LL_contact", "C_RR_contact", "C_LR_contact", "vertex_bvp_vs_kk_max_rel_err",
        }
        req_eft = {"c_hat_LL", "c_hat_RR", "c_hat_LR", "c_hat_max", "H0_eft_10TeV_m", "toy_fermion_mass_at_H0_eft_GeV"}
        if not isinstance(kk, dict) or set(kk.keys()) != req_kk:
            return False
        if not isinstance(kk["kk_320"], dict) or set(kk["kk_320"].keys()) != req_k320:
            return False
        if not isinstance(kk["conditional_eft_scale_conversion"], dict) or set(kk["conditional_eft_scale_conversion"].keys()) != req_eft:
            return False
        for fk in req_kk - {"kk_320", "conditional_eft_scale_conversion"}:
            if not _is_finite_real(kk[fk]):
                return False
        k3 = kk["kk_320"]
        eft = kk["conditional_eft_scale_conversion"]
        if not all(_is_finite_real(k3[k]) for k in req_k320) or not all(_is_finite_real(eft[k]) for k in req_eft):
            return False
        if not (0.005 < kk["m_eff_geo3"] < 0.2 and -1.5 < kk["w_mean_L"] < -0.5 and 0.5 < kk["w_mean_R"] < 1.5):
            return False
        if not (0.0 <= kk["continuum_bench_rel_err"] < 1.0e-4 and 0.0 <= k3["ev0_abs"] < 1.0e-11):
            return False
        if not (abs(k3["g0_L"] - 1.0) < 1.0e-10 and abs(k3["g0_R"] - 1.0) < 1.0e-10 and 0.5 < k3["M1"] < 2.0):
            return False
        if not (0.0 <= k3["vertex_bvp_vs_kk_max_rel_err"] < 2.0e-4):
            return False
        if not (k3["V_LL_short_ratio"] > k3["V_RR_short_ratio"] > 1.0 > k3["V_LR_short_ratio"] > 0.2):
            return False
        if not (kk["kk_640_V_LL_short"] > kk["kk_640_V_RR_short"] > 1.0 > kk["kk_640_V_LR_short"] > 0.2):
            return False
        if not (kk["kk_f91_V_LL_short"] > kk["kk_f91_V_RR_short"] > 1.0 > kk["kk_f91_V_LR_short"] > 0.2):
            return False
        if not (k3["F_LL_short_ratio"] > k3["V_LL_short_ratio"] and k3["F_RR_short_ratio"] > k3["V_RR_short_ratio"] and 0.0 < k3["F_LR_short_ratio"] < k3["V_LR_short_ratio"]):
            return False
        if not (kk["kk_640_F_LL_short"] > kk["kk_640_V_LL_short"] and kk["kk_640_F_RR_short"] > kk["kk_640_V_RR_short"] and 0.0 < kk["kk_640_F_LR_short"] < kk["kk_640_V_LR_short"]):
            return False
        # Excited-mode short-range Gram matrix PSD check: (X_LR - g0L g0R)^2 <= (X_LL - g0L^2)(X_RR - g0R^2)
        g0L2, g0R2, g0LR = k3["g0_L"] ** 2, k3["g0_R"] ** 2, k3["g0_L"] * k3["g0_R"]
        for xLL, xRR, xLR in [
            (k3["V_LL_short_ratio"], k3["V_RR_short_ratio"], k3["V_LR_short_ratio"]),
            (kk["kk_640_V_LL_short"], kk["kk_640_V_RR_short"], kk["kk_640_V_LR_short"]),
            (kk["kk_f91_V_LL_short"], kk["kk_f91_V_RR_short"], kk["kk_f91_V_LR_short"]),
            (k3["F_LL_short_ratio"], k3["F_RR_short_ratio"], k3["F_LR_short_ratio"]),
            (kk["kk_640_F_LL_short"], kk["kk_640_F_RR_short"], kk["kk_640_F_LR_short"]),
        ]:
            dLL, dRR, dLR = xLL - g0L2, xRR - g0R2, xLR - g0LR
            if dLL <= 0.0 or dRR <= 0.0 or (dLR * dLR) > dLL * dRR * (1.0 + 1.0e-12):
                return False
        if not (k3["C_LL_contact"] > k3["C_RR_contact"] > 0.0 > k3["C_LR_contact"]):
            return False
        if not (kk["kk_640_C_LL"] > kk["kk_640_C_RR"] > 0.0 > kk["kk_640_C_LR"]):
            return False
        # Contact modal Gram PSD Cauchy-Schwarz inequality: C_LR^2 <= C_LL * C_RR
        gram_e = (k3["C_LR_contact"] ** 2) / (k3["C_LL_contact"] * k3["C_RR_contact"])
        if abs(kk["gram_psd_ratio"] - gram_e) >= 1.0e-12 or not (0.0 < gram_e <= 1.0 + 1.0e-12):
            return False
        if (kk["kk_640_C_LR"] ** 2) > kk["kk_640_C_LL"] * kk["kk_640_C_RR"] * (1.0 + 1.0e-12):
            return False
        if abs(k3["C_LL_contact"] - kk["kk_640_C_LL"]) / kk["kk_640_C_LL"] >= 5.0e-4:
            return False
        if abs(k3["C_RR_contact"] - kk["kk_640_C_RR"]) / kk["kk_640_C_RR"] >= 5.0e-4:
            return False
        if abs(k3["C_LR_contact"] - kk["kk_640_C_LR"]) / abs(kk["kk_640_C_LR"]) >= 5.0e-4:
            return False
        if abs(k3["F_LL_short_ratio"] - kk["kk_640_F_LL_short"]) / kk["kk_640_F_LL_short"] >= 5.0e-4:
            return False
        if abs(k3["F_RR_short_ratio"] - kk["kk_640_F_RR_short"]) / kk["kk_640_F_RR_short"] >= 5.0e-4:
            return False
        if abs(k3["F_LR_short_ratio"] - kk["kk_640_F_LR_short"]) / abs(kk["kk_640_F_LR_short"]) >= 1.0e-3:
            return False
        if abs(kk["short_range_chiral_split"] - abs(k3["V_LL_short_ratio"] - k3["V_RR_short_ratio"])) >= 1.0e-14 or kk["short_range_chiral_split"] <= 0.5:
            return False
        lerr_e = max(abs(k3["V_LL_long_ratio"] - 1.0), abs(k3["V_RR_long_ratio"] - 1.0), abs(k3["V_LR_long_ratio"] - 1.0))
        if abs(kk["long_range_universality_err"] - lerr_e) >= 1.0e-14 or not (0.0 <= lerr_e < 1.0e-7):
            return False
        gconv_e = max(
            abs(k3["V_LL_short_ratio"] - kk["kk_640_V_LL_short"]) / abs(kk["kk_640_V_LL_short"]),
            abs(k3["V_RR_short_ratio"] - kk["kk_640_V_RR_short"]) / abs(kk["kk_640_V_RR_short"]),
            abs(k3["V_LR_short_ratio"] - kk["kk_640_V_LR_short"]) / abs(kk["kk_640_V_LR_short"]),
        )
        if abs(kk["grid_conv_short_rel"] - gconv_e) >= 1.0e-14 or not (0.0 <= gconv_e < 2.0e-4):
            return False
        fconv_e = max(
            abs(k3["V_LL_short_ratio"] - kk["kk_f91_V_LL_short"]) / abs(kk["kk_f91_V_LL_short"]),
            abs(k3["V_RR_short_ratio"] - kk["kk_f91_V_RR_short"]) / abs(kk["kk_f91_V_RR_short"]),
            abs(k3["V_LR_short_ratio"] - kk["kk_f91_V_LR_short"]) / abs(kk["kk_f91_V_LR_short"]),
        )
        if abs(kk["fermion_grid_conv_short_rel"] - fconv_e) >= 1.0e-14 or not (0.0 <= fconv_e < 2.0e-3):
            return False
        # Broken dual-Meissner bulk-Higgs control checks (signed ordering: g0_L < g0_R since Z(w) is larger on w > 0!)
        if not (0.5 < kk["broken_meissner_M0"] < 3.0 and 0.4 < kk["broken_meissner_g0_L"] < kk["broken_meissner_g0_R"] < 1.2):
            return False
        bm_r = (kk["broken_meissner_g0_L"] ** 2) / (kk["broken_meissner_g0_R"] ** 2)
        if abs(kk["broken_meissner_ground_residue_V_LL_over_RR"] - bm_r) >= 1.0e-14 or not (0.4 < bm_r < 0.90):
            return False
        # Conditional EFT conversion checks
        cLL_e = k3["C_LL_contact"] / (P25C_H0_GEO3 ** 2)
        cRR_e = k3["C_RR_contact"] / (P25C_H0_GEO3 ** 2)
        cLR_e = k3["C_LR_contact"] / (P25C_H0_GEO3 ** 2)
        cmax_e = max(abs(cLL_e), abs(cRR_e), abs(cLR_e))
        h0_e = (1.9732698e-19 / P25C_LEP_LAMBDA_TEV) / math.sqrt((1.0 / 137.035999) * cmax_e)
        m_toy_e = 1000.0 * (P25C_H0_GEO3 * kk["m_eff_geo3"] * 1.9732698e-19 / h0_e)
        if abs(eft["c_hat_LL"] - cLL_e) >= 1.0e-14 or abs(eft["c_hat_RR"] - cRR_e) >= 1.0e-14 or abs(eft["c_hat_LR"] - cLR_e) >= 1.0e-14:
            return False
        if abs(eft["c_hat_max"] - cmax_e) >= 1.0e-14 or abs(eft["H0_eft_10TeV_m"] - h0_e) >= 1.0e-12 * h0_e:
            return False
        if not (1.0e-20 < h0_e < 5.0e-18) or abs(eft["toy_fermion_mass_at_H0_eft_GeV"] - m_toy_e) >= 1.0e-9 * m_toy_e:
            return False

        # --- 2. Validate 5D Bilayer Millikan Hover ---
        mk = p25c["millikan_5d_bilayer"]
        req_mk = {
            "m_eff", "v2_band_avg", "g0", "qE_hover", "P_neg_hover_t0", "P_neg_hover_tend",
            "a_grav_over_g", "a_em_over_g", "a_hover_aw0_over_g", "a_hover_aw1_mustfail_over_g",
            "dpdt_grav_over_mg", "dpdt_em_over_mg", "dpdt_hover_aw0_over_mg", "dpdt_hover_aw1_mustfail_over_mg",
            "comm_dpdt_grav_over_mg", "comm_dpdt_em_over_mg", "comm_dpdt_hover_over_mg",
            "hover_ehrenfest_pred_over_mg",
            "full_T_dt2_a_hover_diff", "full_T_dt2_dpdt_hover_diff", "full_T_dt2_aw1_diff",
            "hover_rev_err", "max_norm_err", "cheb_vs_strang_l2", "cheb_vs_strang_dt2_l2", "strang_order_ratio",
        }
        if not isinstance(mk, dict) or set(mk.keys()) != req_mk or not all(_is_finite_real(mk[k]) for k in req_mk):
            return False
        if not (0.5 < mk["m_eff"] < 3.0 and 0.0 < mk["v2_band_avg"] < 0.05):
            return False
        if abs(mk["g0"] - P25C_G_MILL) >= 1.0e-15 or abs(mk["qE_hover"] - mk["m_eff"] * P25C_G_MILL) >= 1.0e-14:
            return False
        if not (abs(mk["P_neg_hover_t0"]) < 1.0e-12 and 0.0 < mk["P_neg_hover_tend"] < 1.0e-4):
            return False
        if abs(mk["hover_ehrenfest_pred_over_mg"] + 1.5 * mk["v2_band_avg"]) >= 1.0e-14:
            return False
        if not (abs(mk["a_grav_over_g"] + (1.0 - 3.0 * mk["v2_band_avg"])) < 0.005 and abs(mk["a_em_over_g"] - 1.0) < 0.025):
            return False
        if not (abs(mk["a_hover_aw0_over_g"]) < 0.01 and -5.5 < mk["a_hover_aw1_mustfail_over_g"] < -3.5):
            return False
        if not (abs(mk["dpdt_grav_over_mg"] + (1.0 + 1.5 * mk["v2_band_avg"])) < 0.002 and abs(mk["dpdt_em_over_mg"] - 1.0) < 0.001):
            return False
        if not (abs(mk["dpdt_hover_aw0_over_mg"] - mk["hover_ehrenfest_pred_over_mg"]) < 0.002 and -5.5 < mk["dpdt_hover_aw1_mustfail_over_mg"] < -3.5):
            return False
        if not (abs(mk["comm_dpdt_grav_over_mg"] - mk["dpdt_grav_over_mg"]) < 0.005 and abs(mk["comm_dpdt_em_over_mg"] - 1.0) < 0.001 and abs(mk["comm_dpdt_hover_over_mg"] - mk["dpdt_hover_aw0_over_mg"]) < 0.005):
            return False
        if not (0.0 <= mk["full_T_dt2_a_hover_diff"] < 5.0e-4 and 0.0 <= mk["full_T_dt2_dpdt_hover_diff"] < 1.0e-5 and 0.0 <= mk["full_T_dt2_aw1_diff"] < 1.0e-3):
            return False
        if not (0.0 <= mk["hover_rev_err"] < 1.0e-10 and 0.0 <= mk["max_norm_err"] < 1.0e-10 and 0.0 < mk["cheb_vs_strang_l2"] < 1.0e-5):
            return False
        if abs(mk["strang_order_ratio"] - mk["cheb_vs_strang_l2"] / mk["cheb_vs_strang_dt2_l2"]) >= 1.0e-12 or not (3.8 < mk["strang_order_ratio"] < 4.2):
            return False

        # --- 3. Validate Full Metric-Coupled ZAMO 5D Spin Precession ---
        sp_p = p25c["spin_precession_5d_geo3"]
        req_sp = {
            "m_eff_geo3", "comm_HL_Jz_interior", "mL_invariance_err", "fock_cutoff_conv_err",
            "g_em_5d_meas", "g_grav_xi1_meas", "g_grav_xi0_meas", "g_ratio_em_over_grav_xi1",
            "scan_weak_qB1", "scan_rel_qB2",
            "prec_em", "prec_gm_rest_xi1", "prec_both_xi1_pass", "prec_both_xi0_mustfail",
            "signed_cancel_ratio_xi1", "signed_mustfail_ratio_xi0",
        }
        if not isinstance(sp_p, dict) or set(sp_p.keys()) != req_sp:
            return False
        for fk in ("m_eff_geo3", "comm_HL_Jz_interior", "mL_invariance_err", "fock_cutoff_conv_err", "g_em_5d_meas", "g_grav_xi1_meas", "g_grav_xi0_meas", "g_ratio_em_over_grav_xi1", "signed_cancel_ratio_xi1", "signed_mustfail_ratio_xi0"):
            if not _is_finite_real(sp_p[fk]):
                return False
        if abs(sp_p["m_eff_geo3"] - kk["m_eff_geo3"]) >= 1.0e-14:
            return False
        if not (0.0 <= sp_p["comm_HL_Jz_interior"] < 1.0e-13 and 0.0 <= sp_p["mL_invariance_err"] < 1.0e-12 and 0.0 <= sp_p["fock_cutoff_conv_err"] < 1.0e-9):
            return False
        if not (abs(sp_p["g_em_5d_meas"] - 2.0) < 1.0e-6 and abs(sp_p["g_grav_xi1_meas"] - 1.0) < 1.0e-6 and abs(sp_p["g_grav_xi0_meas"]) < 1.0e-12):
            return False
        if abs(sp_p["g_ratio_em_over_grav_xi1"] - sp_p["g_em_5d_meas"] / sp_p["g_grav_xi1_meas"]) >= 1.0e-12:
            return False

        req_sc = {
            "qB", "Bg_nr_approx", "Bg_exact_all_orders", "Bg_zero_scanned",
            "Bg_scan_vs_exact_rel_err", "rel_shift_vs_nr",
            "gap_em", "gap_scan_lo", "gap_scan_hi", "gap_at_zero_xi1",
            "gap_at_zero_xi0_mustfail", "signed_ratio_xi0_over_em", "g_em_meas",
        }
        m_g = sp_p["m_eff_geo3"]
        for sc_k, qB_e, xi0_lo, xi0_hi, nr_shift_min in [
            ("scan_weak_qB1", P25C_QB_PREC_WEAK, 0.94, 0.996, 0.005),
            ("scan_rel_qB2", P25C_QB_PREC_REL, 0.85, 0.96, 0.05),
        ]:
            sc = sp_p[sc_k]
            if not isinstance(sc, dict) or set(sc.keys()) != req_sc or not all(_is_finite_real(sc[k]) for k in req_sc):
                return False
            if abs(sc["qB"] - qB_e) >= 1.0e-15:
                return False
            bg_nr_e = 2.0 * qB_e / m_g
            bg_ex_e = 2.0 * (math.sqrt(m_g * m_g + 2.0 * qB_e) - m_g)
            gap_em_e = m_g - math.sqrt(m_g * m_g + 2.0 * qB_e)
            if abs(sc["Bg_nr_approx"] - bg_nr_e) >= 1.0e-14 or abs(sc["Bg_exact_all_orders"] - bg_ex_e) >= 1.0e-14:
                return False
            if abs(sc["gap_em"] - gap_em_e) >= 1.0e-8 or abs(sc["g_em_meas"] - 2.0) >= 1.0e-6:
                return False
            # Exact secant reconstruction & bracket physics checks (rejects tampered scan endpoints!)
            bg_a_e = 0.4 * bg_nr_e
            bg_b_e = 1.2 * bg_nr_e
            if abs(sc["gap_scan_lo"] - (sc["gap_em"] + 0.5 * bg_a_e)) >= 1.0e-7:
                return False
            if abs(sc["gap_scan_hi"] - (sc["gap_em"] + 0.5 * bg_b_e)) >= 1.0e-7:
                return False
            bg_sec_e = bg_a_e + (bg_b_e - bg_a_e) * (-sc["gap_scan_lo"]) / (sc["gap_scan_hi"] - sc["gap_scan_lo"])
            if abs(sc["Bg_zero_scanned"] - bg_sec_e) >= 1.0e-12:
                return False
            rel_sc_e = abs(sc["Bg_zero_scanned"] - bg_ex_e) / bg_ex_e
            if abs(sc["Bg_scan_vs_exact_rel_err"] - rel_sc_e) >= 1.0e-14 or not (0.0 <= rel_sc_e < 1.0e-7):
                return False
            rsh_e = sc["Bg_zero_scanned"] / bg_nr_e - 1.0
            if abs(sc["rel_shift_vs_nr"] - rsh_e) >= 1.0e-14 or rsh_e > -nr_shift_min:
                return False
            if not (sc["gap_scan_lo"] < -1.0e-5 and sc["gap_scan_hi"] > 1.0e-5 and abs(sc["gap_at_zero_xi1"]) < 1.0e-10):
                return False
            srat_e = sc["gap_at_zero_xi0_mustfail"] / sc["gap_em"]
            if abs(sc["signed_ratio_xi0_over_em"] - srat_e) >= 1.0e-12 or not (xi0_lo < srat_e < xi0_hi):
                return False

        # Live precession trajectories + STRICT spin-1/2 physical bound & endpoint phase consistency!
        E_dn_e = math.sqrt(m_g * m_g + 2.0 * P25C_QB_PREC_WEAK)
        sx0_rel_e = 0.5 * math.sqrt((E_dn_e + m_g) / (2.0 * E_dn_e))
        for pk_n, sx0_exp, has_rk, has_expm in [
            ("prec_em", sx0_rel_e, False, False),
            ("prec_gm_rest_xi1", 0.5, False, False),
            ("prec_both_xi1_pass", sx0_rel_e, True, True),
            ("prec_both_xi0_mustfail", sx0_rel_e, True, False),
        ]:
            pd = sp_p[pk_n]
            req_pd = {"omega_spin", "sx_0", "sx_end", "sy_end", "max_phase_fit_resid"}
            if has_rk:
                req_pd.add("eigh_vs_rk4_l2")
            if has_expm:
                req_pd.add("eigh_vs_expm_T2000_l2")
            if not isinstance(pd, dict) or set(pd.keys()) != req_pd or not all(_is_finite_real(pd[k]) for k in req_pd):
                return False
            if abs(pd["sx_0"] - sx0_exp) >= 1.0e-5 or not (0.0 <= pd["max_phase_fit_resid"] < 1.0e-4):
                return False
            # Strict spin-1/2 operator bound |<S_perp>| <= 1/2 (rejects sx_end > 0.5!)
            if (pd["sx_end"] ** 2 + pd["sy_end"] ** 2) > 0.25 + 1.0e-9 or abs(pd["sx_end"]) > 0.5 + 1.0e-9 or abs(pd["sy_end"]) > 0.5 + 1.0e-9:
                return False
            th_end = pd["omega_spin"] * P25C_T_PREC
            if abs(pd["sx_end"] - pd["sx_0"] * math.cos(th_end)) >= 5.0e-4 or abs(pd["sy_end"] - pd["sx_0"] * math.sin(th_end)) >= 5.0e-4:
                return False
            if has_rk and not (0.0 <= pd["eigh_vs_rk4_l2"] < 1.0e-8):
                return False
            if has_expm and not (0.0 <= pd["eigh_vs_expm_T2000_l2"] < 1.0e-8):
                return False

        sc_w = sp_p["scan_weak_qB1"]
        if abs(sp_p["prec_em"]["omega_spin"] - sc_w["gap_em"]) >= 1.0e-6:
            return False
        if abs(sp_p["prec_gm_rest_xi1"]["omega_spin"] - 0.5 * sc_w["Bg_zero_scanned"]) >= 1.0e-6:
            return False
        if abs(sp_p["prec_both_xi0_mustfail"]["omega_spin"] - sc_w["gap_at_zero_xi0_mustfail"]) >= 1.0e-6:
            return False
        cr1_e = sp_p["prec_both_xi1_pass"]["omega_spin"] / sp_p["prec_em"]["omega_spin"]
        cr0_e = sp_p["prec_both_xi0_mustfail"]["omega_spin"] / sp_p["prec_em"]["omega_spin"]
        if abs(sp_p["signed_cancel_ratio_xi1"] - cr1_e) >= 1.0e-14 or abs(cr1_e) >= 1.0e-6:
            return False
        if abs(sp_p["signed_mustfail_ratio_xi0"] - cr0_e) >= 1.0e-14 or not (0.94 < cr0_e < 0.996):
            return False

        # --- 4. Validate Stage 1 parametric scale estimates ---
        s1 = p25c["stage1_kap_scale_estimates"]
        req_s1 = {"kap_safe_m2", "kap_planck_m2", "bohr_shift_at_kap_safe", "nuc_shift_at_kap_safe", "nuc_shift_at_kap_planck"}
        if not isinstance(s1, dict) or set(s1.keys()) != req_s1 or not all(_is_finite_real(s1[k]) for k in req_s1):
            return False
        if abs(s1["kap_safe_m2"] - 1.0e-32) >= 1.0e-46 or abs(s1["kap_planck_m2"] - (1.616255e-35 ** 2)) >= 1.0e-82:
            return False
        if abs(s1["bohr_shift_at_kap_safe"] - 1.5 * s1["kap_safe_m2"] / (5.2917721e-11 ** 2)) >= 1.0e-22:
            return False
        if abs(s1["nuc_shift_at_kap_safe"] - 1.5 * s1["kap_safe_m2"] / (1.0e-15 ** 2)) >= 1.0e-14:
            return False
        if abs(s1["nuc_shift_at_kap_planck"] - 1.5 * s1["kap_planck_m2"] / (1.0e-15 ** 2)) >= 1.0e-50:
            return False
        return True
    except Exception:
        return False


def validate_results(p25a: Dict[str, Any], p25b: Dict[str, Any], p25c: Dict[str, Any]) -> bool:
    """
    Strict O(1)-time offline schema & physical-identity validator sharing the EXACT
    same acceptance predicates as production runs (zero production/offline drift!).
    """
    if not (isinstance(p25a, dict) and isinstance(p25b, dict) and isinstance(p25c, dict)):
        return False
    if not (p25a.get("passed") is True and p25b.get("passed") is True and p25c.get("passed") is True):
        return False
    return bool(_check_p25a_acceptance(p25a) and _check_p25b_acceptance(p25b) and _check_p25c_acceptance(p25c))


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    if not isinstance(record, dict):
        return False
    req_top = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if set(record.keys()) != req_top:
        return False
    if record["probe_version"] != PROBE_VERSION or record["script_sha256"] != compute_script_sha256():
        return False
    if not _is_finite_real(record["elapsed_seconds"]) or float(record["elapsed_seconds"]) <= 0.0:
        return False
    if not (_is_int(record["warnings_count"]) and record["warnings_count"] == 0):
        return False
    if not (_is_bool(record["all_modules_executed_ok"]) and record["all_modules_executed_ok"] is True):
        return False
    if not (_is_int(record["n_passed"]) and _is_int(record["n_total"]) and record["n_total"] == 3 and record["n_passed"] == 3):
        return False
    if not (_is_bool(record["run_valid"]) and record["run_valid"] is True):
        return False
    mods = record.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P25A", "P25B", "P25C"}:
        return False
    return validate_results(mods["P25A"], mods["P25B"], mods["P25C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a = record["modules"]["P25A"]
    b = record["modules"]["P25B"]
    c = record["modules"]["P25C"]
    dc = a["derived_couplings"]
    tb = b["two_body_coupled"]
    tc = tb["cases"]
    inv = tb["inv_sq_scaling"]
    lg = b["landau_vxb_vxbg"]
    kk = c["geo3_kk_photon_force"]
    eft = kk["conditional_eft_scale_conversion"]
    mk = c["millikan_5d_bilayer"]
    sp_p = c["spin_precession_5d_geo3"]
    sc_w = sp_p["scan_weak_qB1"]
    sc_r = sp_p["scan_rel_qB2"]
    s1 = c["stage1_kap_scale_estimates"]

    lines: List[str] = [
        "=== PROBE 25 (STAGE 2, v3): UNIFIED 4-SECTOR MASTER ACTION & EMERGENT MULTI-FORCE VERIFICATION ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "",
        f"[P25A] PASS={a['passed']} | Coupled L_sph metric-var + TEGR+GM+EM={a['sympy']['tegr_poisson_exact'] and a['sympy']['gm_and_maxwell_exact']} "
        f"4-form_eom+bc={a['sympy']['four_form_zero_contamination_exact']} onshell_Lorentz={a['sympy']['curved_4sector_lorentz_exact']}",
        f"  Full 3-Tetrad chi(x,y,z) + ZAMO: xi=1 self_adj & op_eq, g_grav=({a['tetrad_g_grav_xi1']['schwinger_time_gauge']:.1f}, "
        f"{a['tetrad_g_grav_xi1']['symmetric_tetrad']:.1f}, {a['tetrad_g_grav_xi1']['shift_in_e0']:.1f}), g_EM={a['g_em_derived']:.1f} | "
        f"xi=0 MUST-FAIL non-self-adj g_grav=({a['tetrad_g_grav_xi0']['schwinger_time_gauge']:.1f}, "
        f"{a['tetrad_g_grav_xi0']['symmetric_tetrad']:.1f}, {a['tetrad_g_grav_xi0']['shift_in_e0']:.1f})",
        f"  Derived Poisson boosts handed to P25B: c3=+1 -> {dc['c3_pos_newton_boost']:.3f}x | kinetic-q (ac=0.25) -> {dc['kinetic_q_boost_val']:.3f}x (gamma={dc['kinetic_q_gamma_val']:.4f})",
        "",
        f"[P25B] PASS={b['passed']} | 3D coupled Q-balls (M1={tb['M1_bare']:.2f}, M2={tb['M2_bare']:.2f}, Q_match_diff={tb['charge_match_rel_diff']:.2e}, Pois_FD={tb['poisson_fd_rel_resid']:.2e})",
        f"  Live 2-body (a1_mut/Newt, a2_mut/Newt): Grav=({tc['pure_gravity_tegr']['a1_mut_over_newt']:+.4f}, {tc['pure_gravity_tegr']['a2_mut_over_newt']:+.4f}) | "
        f"Coul(+Q,+Q)=({tc['pure_coulomb_repel']['a1_mut_over_newt']:+.4f}, {tc['pure_coulomb_repel']['a2_mut_over_newt']:+.4f}) | "
        f"Coul(+Q,-Q)=({tc['pure_coulomb_attract']['a1_mut_over_newt']:+.4f}, {tc['pure_coulomb_attract']['a2_mut_over_newt']:+.4f})",
        f"  Tuned Balance & Sweep: hover=({tc['unified_balance_hover']['a1_mut_over_newt']:+.5f}, {tc['unified_balance_hover']['a2_mut_over_newt']:+.5f}, dt/2={tb['hover_dt_vs_dt2_diff']:.2e}) | "
        f"Opp_2x=({tc['unified_opposite_2x']['a1_mut_over_newt']:+.4f}, {tc['unified_opposite_2x']['a2_mut_over_newt']:+.4f}) | "
        f"0.5q=({tc['sweep_half_q']['a1_mut_over_newt']:+.4f}) 1.5q=({tc['sweep_1p5_q']['a1_mut_over_newt']:+.4f})",
        f"  Inv-sq (R=12 vs 14): p_grav=({inv['p_grav_1']:.3f}, {inv['p_grav_2']:.3f}) p_coul=({inv['p_coul_1']:.3f}, {inv['p_coul_2']:.3f}) | "
        f"MUST-FAIL: c3=+1=({tc['mustfail_c3_pos_balance_break']['a1_mut_over_newt']:+.4f}) kinetic_q=({tc['mustfail_kinetic_q_balance_break']['a1_mut_over_newt']:+.4f})",
        f"  Live Landau v x B vs v x Bg (Bz={lg['Bz']:.3f}): B(q->-q)={lg['B_charge_flip_ratio']:+.5f} Bg(q->-q)={lg['Bg_charge_flip_ratio']:+.5f} Bg(v->-v)={lg['Bg_vel_flip_ratio']:+.5f} | "
        f"filter(+Q)={lg['filter_posQ_over_aB']:+.5f} (sig7/sig5={lg['filter_posQ_sig7_over_sig5']:+.3f}), filter(-Q)={lg['filter_negQ_over_aB']:+.5f}",
        "",
        f"[P25C] PASS={c['passed']} | 5D Geo-3 KK-photon (vertexBVP={kk['kk_320']['vertex_bvp_vs_kk_max_rel_err']:.2e}, bench={kk['continuum_bench_rel_err']:.2e}, "
        f"3ch_N640={kk['grid_conv_short_rel']:.2e}, ferm_N91={kk['fermion_grid_conv_short_rel']:.2e})",
        f"  Long (10 H0): V_LL={kk['kk_320']['V_LL_long_ratio']:.8f} V_RR={kk['kk_320']['V_RR_long_ratio']:.8f} V_LR={kk['kk_320']['V_LR_long_ratio']:.8f} | "
        f"Broken-Meissner SL MUST-FAIL: M0={kk['broken_meissner_M0']:.4f} g0L^2/g0R^2={kk['broken_meissner_ground_residue_V_LL_over_RR']:.5f}",
        f"  Short (0.5 H0): V=({kk['kk_320']['V_LL_short_ratio']:.4f}, {kk['kk_320']['V_RR_short_ratio']:.4f}, {kk['kk_320']['V_LR_short_ratio']:.4f}) "
        f"F=({kk['kk_320']['F_LL_short_ratio']:.4f}, {kk['kk_320']['F_RR_short_ratio']:.4f}, {kk['kk_320']['F_LR_short_ratio']:.4f}) (Gram={kk['gram_psd_ratio']:.4f}) | "
        f"Cond. EFT (10 TeV): H0={eft['H0_eft_10TeV_m']:.2e} m (m_toy={eft['toy_fermion_mass_at_H0_eft_GeV']:.1f} GeV)",
        f"  5D Bilayer Millikan (FFT Dz): a_grav={mk['a_grav_over_g']:+.5f}g a_em={mk['a_em_over_g']:+.5f}g | "
        f"hover(aw=0) a={mk['a_hover_aw0_over_g']:+.5f}g dp/dt={mk['dpdt_hover_aw0_over_mg']:+.5f}mg (comm={mk['comm_dpdt_hover_over_mg']:+.5f}, Pneg0={mk['P_neg_hover_t0']:+.1e}, PnegT={mk['P_neg_hover_tend']:.2e}, T4_dt2={mk['full_T_dt2_a_hover_diff']:.2e}, Strang={mk['strang_order_ratio']:.3f}) | "
        f"aw=1 MUST-FAIL={mk['a_hover_aw1_mustfail_over_g']:+.4f}g",
        f"  5D Geo-3 ZAMO Spin Scan (orbital shift retained): g_EM={sp_p['g_em_5d_meas']:.6f} g_grav_rest(xi=1)={sp_p['g_grav_xi1_meas']:.6f} (ratio={sp_p['g_ratio_em_over_grav_xi1']:.6f}) | "
        f"qB1 scan err={sc_w['Bg_scan_vs_exact_rel_err']:.2e} (NR{sc_w['rel_shift_vs_nr']*100:+.2f}%), qB2 rel err={sc_r['Bg_scan_vs_exact_rel_err']:.2e} (NR{sc_r['rel_shift_vs_nr']*100:+.2f}%) | "
        f"cancel(xi=1)={sp_p['signed_cancel_ratio_xi1']:+.2e} (expmT2000={sp_p['prec_both_xi1_pass']['eigh_vs_expm_T2000_l2']:.2e}) | "
        f"MUST-FAIL(xi=0) qB1={sp_p['signed_mustfail_ratio_xi0']:+.5f} qB2={sc_r['signed_ratio_xi0_over_em']:+.5f}",
        f"  Stage1 kap>=0 parametric scale estimates: Bohr(1e-32)={s1['bohr_shift_at_kap_safe']:.2e} Nuc(1e-32)={s1['nuc_shift_at_kap_safe']:.3f} Nuc(Pl)={s1['nuc_shift_at_kap_planck']:.2e}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p25a = run_p25a()
        p25b = run_p25b(p25a["derived_couplings"])
        p25c = run_p25c()
    elapsed = time.perf_counter() - t0
    warnings_count = len(caught_warnings)

    n_passed = sum(1 for m in (p25a, p25b, p25c) if m.get("passed") is True)
    record: Dict[str, Any] = {
        "probe_version": PROBE_VERSION,
        "script_sha256": compute_script_sha256(),
        "elapsed_seconds": float(elapsed),
        "warnings_count": int(warnings_count),
        "all_modules_executed_ok": True,
        "n_passed": int(n_passed),
        "n_total": 3,
        "run_valid": False,
        "modules": {
            "P25A": p25a,
            "P25B": p25b,
            "P25C": p25c,
        },
    }
    record["run_valid"] = bool(validate_results(p25a, p25b, p25c) and warnings_count == 0)
    if not evaluate_record_valid(record):
        record["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    summary = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
