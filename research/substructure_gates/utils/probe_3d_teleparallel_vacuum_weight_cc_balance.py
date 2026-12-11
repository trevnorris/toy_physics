#!/usr/bin/env python3
"""
Probe 23 (Step 2 Item 4): Resting-Medium Weight, Cosmological-Constant Balance,
Bulk-Pressure Sandwich vs. Probe 22's Rigid-Slab Law, Live Teleparallel FLRW
Electroweak Phase-Transition Dynamics, and Cross-Sector Compatibility.

Standing rules enforced throughout:
  - 10 Dec 2026 Novel-Focus Rule: attack open questions unique to our flat
    (W = 0) 3D Teleparallel brane + near-incompressible 4D bulk + Geometry-3
    bilayer fermion/dual-Meissner photon assembly (using known textbook limits
    only as brief calibration checks).
  - 11 Dec 2026 Verification & Anti-Hardcoding Rule:
      (1) Derive all symbolic and numerical equations directly from raw
          first-principles actions/operators with zero hardcoded target
          constants or hand-substituted effective formulas.
      (2) Run paired passing and must-fail broken controls through the exact
          same symbolic and numerical solvers.
      (3) Zero AST assert nodes, zero direct RNG calls, zero observed
          NumPy/SciPy runtime RNG calls (note: SymPy's internal assumptions
          engine uses a private stdlib random.Random shuffle during symbolic
          simplification with deterministic exact algebraic output), and strict
          independent recomputation inside validate_results.

Conventions (matching Probes 19-22):
  - Metric signature: (-, +, +, +), eta = diag(-1, +1, +1, +1).
  - Coframe (tetrad) e^a_mu, e = det(e^a_mu) > 0, g_{mu nu} = eta_{ab} e^a_mu e^b_nu.
  - Weitzenbock torsion T^lam_{mu nu} = e_a^lam (d_mu e^a_nu - d_nu e^a_mu).
  - TEGR scalar T = (1/4) T^{rho mu nu} T_{rho mu nu}
                  + (1/2) T^{rho mu nu} T_{nu mu rho}
                  - T^rho_{mu rho} T^{nu mu}_nu,
    yielding R_LC = -T + B_div and S_TEGR = int d^4x e (-T / (16 pi G)).
  - On flat FLRW e^a_mu = diag(N(t), a(t), a(t), a(t)), T = +6 H^2 with
    H = dot(a) / (N a).

Modules & Explicit Scope:
  P23A - First-Principles Teleparallel Thermodynamics of the Bulk-Sandwiched
         Brane (assuming the bulk work term P_bulk H gravitates in the 4D slab
         action), Quadratic Small-Displacement Envelope/Weinberg Collision with
         Probe 22's Rigid-Slab Law (|alpha_w| < 1e-16) + Conditional Late-Time
         Oklo / 10 TeV Benchmarks, and Raw Covariant 4-Form Volovik q-Theory
         with Dynamical H(t) (showing separable q-cancellation leaves H_eq
         strictly unchanged under zero-pressure boundary condition, while fixed
         mu retains Weinberg slope +1).
  P23B - Live Coupled Flat-Brane Teleparallel FLRW + Quenched Zero-Temperature
         Higgs Toy Roll (phi_0 = 0.20 v, V_i = 0.5184 < V(0) = 0.5625) across 9
         preparations (DOP853 + independent RK4, exact Friedmann constraint &
         homogeneous energy conservation; terminating at downward H=0 turnaround):
         bare frozen brane, closed 4-form, unimodular TEGR (integration constant
         fixed by initial Hubble condition H_init = sqrt(rho_r0/3)), open
         fixed-mu exchange (equilibrium & actively relaxing dq_0 = +0.30,
         reporting BOTH full secant slope and endpoint Higgs-deficit ratio),
         prescribed phenomenological open bulk-pressure relaxation (hot bath,
         cold negative-bath MUST-FAIL, AND un-retuned +5.0 UV-shift test with
         fixed initial mu_0!), plus genuine two-epoch global Kaloper-Padilla
         variation (derived from summed 2-epoch action, scoped to stipulated
         finite 4-volumes without solving a global finite-volume history).
  P23C - Cross-Sector Anti-Violation & Compatibility Audit:
         (1) Full 16-component linearized Unimodular TEGR (det e = 1 -> h^mu_mu = 0)
             Hessian, radial spherical Bianchi identity, exterior trace-free
             gamma_PPN = 1 lock with free cosmological constant;
         (2) Localized spherical Gaussian clump BVP (Chebyshev + FD, both
             exterior potential AND radial force ratios): pure 4-form algebraic
             contact response (consistent to leading O(G rho), with exact
             O(rho^2 / chi_vac_inv) induced self-energy/pressure derived and
             quantified) vs. MUST-FAIL massless & Yukawa kinetic conformal
             scalar controls (exact Brans-Dicke gamma_PPN = (1-2a^2)/(1+2a^2));
         (3) Raw 4x4 Palatini EiBI (Probe 21 survivor) + 4-form q-equilibrium:
             exact nondegenerate real-branch existence domain D_EiBI > 0 (passing
             real witness AND must-fail counterexample with D_EiBI < 0; note D = 0
             solves the flat algebraic equation at q_0 = 0 with degenerate zero
             inverse compressibility) plus full 4x4 matrix verification with
             general spatial pressure p_exc = w rho_exc preserving Probe 21's
             kap < 0, x = -1 finite-proper-time bounce for separately conserved
             dust/radiation on a real constant-q0 branch.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe23_3d_teleparallel_vacuum_weight_cc_balance_results.json"
STDOUT_TXT = RESULTS_DIR / "probe23_3d_teleparallel_vacuum_weight_cc_balance_stdout.txt"

PROBE_VERSION = "probe23_v4"

# Shared physics parameters for P23B live FLRW + zero-T Higgs roll
# Units: 8*pi*G = 1 (so 3*H^2 = rho_tot, M_Pl_red = 1).
P23B_LAM_PHI = 36.0
P23B_V_EW = 0.5
P23B_DELTA_V_EW = 0.25 * P23B_LAM_PHI * (P23B_V_EW ** 4)  # 0.5625
P23B_GAMMA_PHI = 1.5
P23B_PHI0 = 0.20 * P23B_V_EW  # 0.10 -> V_init = 0.5184
P23B_RHO_R0_HOT = 10.0
P23B_RHO_R0_COLD = 0.05
P23B_EPS_UV = 12.0
P23B_P_BULK_H0 = 3.0
P23B_KAPPA_Q = 2.0
P23B_Q_STAR = 1.0
P23B_GAMMA_BULK = 6.0
P23B_T_MAX = 12.0
P23B_UV_SHIFT = 5.0
P23B_DQ_PERT = 0.30

# Shared physics parameters for P23C spherical clump BVP
P23C_R_MAX = 24.0
P23C_N_CHEB = 72
P23C_N_FD = 601
P23C_SIGMA_SRC = 1.5
P23C_M_CLUMP = 1.0
P23C_G_NEWTON = 1.0e-3
P23C_ALPHA_C = 0.25
P23C_M_SCALAR_LIGHT = 0.0
P23C_M_SCALAR_YUKAWA = 0.4
P23C_BETA_Q_CLUMP = 1.0


def compute_script_sha256(path: Path = SCRIPT_PATH) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (OverflowError, ValueError, TypeError):
        return False


def _is_bool(val: Any) -> bool:
    return isinstance(val, bool)


def _is_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _sym_zero(expr: sp.Expr) -> bool:
    return sp.simplify(sp.expand(expr)) == 0


def _compute_torsion_scalar_flrw_sympy() -> Tuple[sp.Expr, sp.Expr, sp.Expr, Dict[str, sp.Symbol]]:
    """
    Derive the exact FLRW TEGR torsion scalar T, boundary divergence B_div,
    and Levi-Civita Ricci scalar R_LC from raw tetrad components
    e^a_mu = diag(N(t), a(t), a(t), a(t)) in signature (-, +, +, +).
    """
    t = sp.Symbol("t", real=True)
    N = sp.Function("N")(t)
    a = sp.Function("a")(t)
    eta = sp.diag(-1, 1, 1, 1)
    e_mat = sp.diag(N, a, a, a)
    e_inv = e_mat.inv()
    g_mat = e_mat.T * eta * e_mat
    g_inv = g_mat.inv()
    e_det = N * a ** 3

    coords = [t, sp.Symbol("x"), sp.Symbol("y"), sp.Symbol("z")]
    T_udd = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                s = sp.Integer(0)
                for aa in range(4):
                    s += e_inv[lam, aa] * (
                        sp.diff(e_mat[aa, nu], coords[mu])
                        - sp.diff(e_mat[aa, mu], coords[nu])
                    )
                T_udd[lam][mu][nu] = sp.simplify(s)

    T_ddd = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    T_uuu = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for rho in range(4):
        for mu in range(4):
            for nu in range(4):
                T_ddd[rho][mu][nu] = sp.simplify(
                    sum(g_mat[rho, lam] * T_udd[lam][mu][nu] for lam in range(4))
                )
                T_uuu[rho][mu][nu] = sp.simplify(
                    sum(
                        g_inv[mu, al] * g_inv[nu, be] * T_udd[rho][al][be]
                        for al in range(4)
                        for be in range(4)
                    )
                )

    I1 = sp.Integer(0)
    I2 = sp.Integer(0)
    for rho in range(4):
        for mu in range(4):
            for nu in range(4):
                I1 += T_uuu[rho][mu][nu] * T_ddd[rho][mu][nu]
                I2 += T_uuu[rho][mu][nu] * T_ddd[nu][mu][rho]

    v_d = [
        sp.simplify(sum(T_udd[rho][mu][rho] for rho in range(4)))
        for mu in range(4)
    ]
    v_u = [
        sp.simplify(sum(g_inv[mu, nu] * v_d[nu] for nu in range(4)))
        for mu in range(4)
    ]
    I3 = sp.simplify(sum(v_d[mu] * v_u[mu] for mu in range(4)))

    T_scalar = sp.simplify(sp.Rational(1, 4) * I1 + sp.Rational(1, 2) * I2 - I3)
    B_div = sp.simplify(
        -(sp.Integer(2) / e_det) * sum(sp.diff(e_det * v_u[mu], coords[mu]) for mu in range(4))
    )

    Gamma = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                s = sp.Integer(0)
                for sig in range(4):
                    s += sp.Rational(1, 2) * g_inv[lam, sig] * (
                        sp.diff(g_mat[sig, mu], coords[nu])
                        + sp.diff(g_mat[sig, nu], coords[mu])
                        - sp.diff(g_mat[mu, nu], coords[sig])
                    )
                Gamma[lam][mu][nu] = sp.simplify(s)

    Ric = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            s = sp.Integer(0)
            for lam in range(4):
                s += sp.diff(Gamma[lam][mu][nu], coords[lam]) - sp.diff(Gamma[lam][mu][lam], coords[nu])
                for sig in range(4):
                    s += Gamma[lam][lam][sig] * Gamma[sig][mu][nu] - Gamma[lam][nu][sig] * Gamma[sig][mu][lam]
            Ric[mu][nu] = sp.simplify(s)
    R_LC = sp.simplify(sum(g_inv[mu, nu] * Ric[mu][nu] for mu in range(4) for nu in range(4)))

    return T_scalar, B_div, R_LC, {"t": t, "N": N, "a": a}


def _derive_static_tegr_quad_sympy(
    x: sp.Symbol, Phi_f: sp.Expr, Psi_f: sp.Expr
) -> sp.Expr:
    """
    Derive the exact O(eps^2) static linearized TEGR torsion scalar T_quad
    directly from the raw static diagonal tetrad
      e^a_mu = diag(1 + eps Phi(x), 1 - eps Psi(x), 1 - eps Psi(x), 1 - eps Psi(x))
    so L_TEGR = -T_quad / (16 pi G) with zero hand-written gravity kernels.
    """
    t_d, y_d, z_d, eps_lin = sp.symbols("t_d y_d z_d eps_lin", real=True)
    e_stat = sp.diag(
        1 + eps_lin * Phi_f,
        1 - eps_lin * Psi_f,
        1 - eps_lin * Psi_f,
        1 - eps_lin * Psi_f,
    )
    e_stat_inv = e_stat.inv()
    eta = sp.diag(-1, 1, 1, 1)
    coords_x = [t_d, x, y_d, z_d]
    T_s_udd = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                val = sp.Integer(0)
                for aa in range(4):
                    val += e_stat_inv[lam, aa] * (
                        sp.diff(e_stat[aa, nu], coords_x[mu])
                        - sp.diff(e_stat[aa, mu], coords_x[nu])
                    )
                if val != 0:
                    T_s_udd[lam][mu][nu] = sp.series(val, eps_lin, 0, 2).removeO()
    I1_s = sp.Integer(0)
    I2_s = sp.Integer(0)
    for rho in range(4):
        for mu in range(4):
            for nu in range(4):
                t_rmn = T_s_udd[rho][mu][nu]
                if t_rmn != 0:
                    t_dn = eta[rho, rho] * t_rmn
                    t_up = eta[mu, mu] * eta[nu, nu] * t_rmn
                    I1_s += t_up * t_dn
                    t_nmr_dn = eta[nu, nu] * T_s_udd[nu][mu][rho]
                    I2_s += t_up * t_nmr_dn
    v_s_d = [sum(T_s_udd[rho][mu][rho] for rho in range(4)) for mu in range(4)]
    I3_s = sum(eta[mu, mu] * v_s_d[mu] ** 2 for mu in range(4))
    T_stat_quad = sp.expand(sp.Rational(1, 4) * I1_s + sp.Rational(1, 2) * I2_s - I3_s)
    return sp.expand(T_stat_quad.coeff(eps_lin, 2))


# =============================================================================
# MODULE P23A: RAW TELEPARALLEL THERMODYNAMICS, SANDWICH COLLISION & 4-FORM q
# =============================================================================

def run_p23a() -> Dict[str, Any]:
    """
    Derive from raw SymPy actions:
      1. Exact FLRW TEGR identity R_LC = -T + B_div with T = +6 (dot(a)/(N a))^2.
      2. Bulk-pressure-sandwiched brane slab U_eff(H, phi) = eps_brane(H, phi) + P_bulk H
         (under the assumption that P_bulk H gravitates in the 4D slab action):
         - Vary wrt (N, a, H): rho_grav = U_eff, p_grav = -U_eff, EL_H = a^3(d eps/dH + P_bulk).
         - Casimir + wall-tension + P_bulk balance yields U_eq = sig_w + (1+p) C_cas / H^p > 0
           with positive stiffness.
         - Quadratic small-displacement envelope slope dU_eq/d(dV)|_{dV=0} = +1 and exact
           finite ratio |dU_relax / dV| = (1/2) |c_H| |dH/H_0| (for purely additive shift
           c_H = 0, slope is +1 identically at all dV).
      3. Static linearized TEGR + radion fifth force derived from raw diagonal tetrad:
         - alpha_w_rad = beta_A / (4 pi G K_H H_0^2), alpha_rad_AB = beta_B alpha_w_rad.
         - Benchmarks using Probe 22B Yukawa/sp1/sp2 sensitivities (-3.0764, -4.3831, -2.9772):
           conditional small-shift Oklo benchmark (|dH/H_0| < 1e-6 -> max relax 5e-7; note Oklo
           constrains late-time drift rather than EW-era excursion), natural 10 TeV stiff-brane
           EW shift (1.186e-8), light-radion K_H H_0^2 / M_Pl_red^2 > 6.153e16, and quadratic
           O(1)-displacement order-of-magnitude scaling estimate (m_rad ~ 4.47e-15 GeV, 4.41 cm).
      4. Raw covariant 4-form Volovik q-theory WITH DYNAMICAL H(t) in flat-brane TEGR:
         - Varying wrt (A_123, H, N, a) proves simultaneously:
             (i) Pi_A = -eps_q'(q) = -mu (integration constant),
             (ii) exact Gibbs-Duhem rho_grav = eps_q(q) + eps_H(H) + P_bulk H + V_h - mu q,
             (iii) separable thickness EL_H = a^3(eps_H'(H) + P_bulk) is strictly independent
                   of q and eps_UV (so zero-pressure boundary selection of q_0 absorbs UV +
                   P_bulk H_eq with ZERO shift to H_eq!),
             (iv) positive vacuum compressibility chi_vac_inv = kap_q q_0^2 > 0 on the real
                  branch q_star^2 + 2(eps_UV + eps_H + P_bulk H)/kap_q > 0, and
             (v) at fixed mu (closed 4-form), additive shift retains Weinberg slope +1.
    """
    T_sc, B_div, R_LC, syms = _compute_torsion_scalar_flrw_sympy()
    t = syms["t"]
    N = syms["N"]
    a = syms["a"]
    adot = sp.diff(a, t)
    addot = sp.diff(a, t, 2)
    Ndot = sp.diff(N, t)

    T_check_zero = _sym_zero(T_sc - 6 * (adot / (N * a)) ** 2)
    R_eq_minusT_plusB = _sym_zero(R_LC - (-T_sc + B_div))

    # --- 1. Bulk-pressure-sandwiched brane slab action (raw N, a, H variation) ---
    G = sp.Symbol("G", positive=True)
    H_f = sp.Function("H_slab")(t)
    phi_f = sp.Function("phi")(t)
    P_bulk = sp.Symbol("P_bulk", positive=True)
    K_H = sp.Symbol("K_H", positive=True)
    dV = sp.Symbol("dV", real=True)
    c_H = sp.Symbol("c_H", real=True)
    H0 = sp.Symbol("H0", positive=True)
    sig_w = sp.Symbol("sig_w", nonnegative=True)
    C_cas = sp.Symbol("C_cas", positive=True)
    p_pow = sp.Symbol("p_pow", positive=True)

    eps_brane_gen = sp.Function("eps_brane")(H_f, phi_f)
    U_gen = eps_brane_gen + P_bulk * H_f

    e_det = N * a ** 3
    L_sand = e_det * (
        -T_sc / (16 * sp.pi * G)
        + sp.Rational(1, 2) * K_H * sp.diff(H_f, t) ** 2 / N ** 2
        + sp.Rational(1, 2) * sp.diff(phi_f, t) ** 2 / N ** 2
        - U_gen
    )

    EL_N_sand = sp.diff(L_sand, N)
    EL_a_sand = sp.diff(sp.diff(L_sand, adot), t) - sp.diff(L_sand, a)
    EL_H_sand = sp.diff(sp.diff(L_sand, sp.diff(H_f, t)), t) - sp.diff(L_sand, H_f)

    static_subs = {
        sp.diff(H_f, t): 0,
        sp.diff(H_f, t, 2): 0,
        sp.diff(phi_f, t): 0,
        sp.diff(phi_f, t, 2): 0,
        N: 1,
        Ndot: 0,
    }
    rho_grav_sand = sp.simplify(
        (3 * a * adot ** 2 / (8 * sp.pi * G) - EL_N_sand.subs(static_subs)) / a ** 3
    )
    p_grav_sand = sp.simplify(
        -(EL_a_sand.subs(static_subs) + 3 * (2 * a * addot + adot ** 2) / (8 * sp.pi * G))
        / (3 * a ** 2)
    )
    sand_rho_matches_U = _sym_zero(rho_grav_sand - U_gen)
    sand_eos_minus1 = _sym_zero(p_grav_sand + rho_grav_sand)
    sand_radion_tadpole_exact = _sym_zero(
        EL_H_sand.subs(static_subs) - a ** 3 * (sp.diff(eps_brane_gen, H_f) + P_bulk)
    )

    # Casimir + wall-tension + bulk-pressure sandwich
    H_s = sp.Symbol("H_s", positive=True)
    eps_cas = sig_w + C_cas / (H_s ** p_pow)
    U_cas = eps_cas + P_bulk * H_s
    H_eq_sym = sp.Symbol("H_eq", positive=True)
    P_bulk_eq = sp.solve(sp.Eq(sp.diff(U_cas, H_s).subs(H_s, H_eq_sym), 0), P_bulk)[0]
    U_cas_at_eq = sp.simplify(U_cas.subs({H_s: H_eq_sym, P_bulk: P_bulk_eq}))
    U_cas_second_deriv = sp.simplify(sp.diff(U_cas, H_s, 2).subs({H_s: H_eq_sym, P_bulk: P_bulk_eq}))
    cas_weight_amplification_exact = _sym_zero(
        U_cas_at_eq - (sig_w + (1 + p_pow) * C_cas / (H_eq_sym ** p_pow))
    )
    cas_stiffness_positive = _sym_zero(
        U_cas_second_deriv - p_pow * (p_pow + 1) * C_cas / (H_eq_sym ** (p_pow + 2))
    )

    # Quadratic small-displacement envelope / Weinberg expansion around H0:
    m_rad = sp.Symbol("m_rad", positive=True)
    U0_val = sp.Symbol("U0_val", real=True)
    dh = sp.Symbol("dh", real=True)
    U_pert = (
        U0_val
        + sp.Rational(1, 2) * K_H * (H0 ** 2) * (m_rad ** 2) * (dh ** 2)
        + dV * (1 + c_H * dh)
    )
    dh_eq = sp.solve(sp.Eq(sp.diff(U_pert, dh), 0), dh)[0]
    U_pert_at_eq = sp.expand(U_pert.subs(dh, dh_eq))
    weinberg_slope_sandwich = sp.simplify(sp.diff(U_pert_at_eq, dV).subs(dV, 0))
    dU_relax = sp.simplify(U_pert_at_eq - (U0_val + dV))
    relax_fraction_identity = _sym_zero(
        dU_relax / dV - sp.Rational(1, 2) * c_H * dh_eq
    )

    # --- 2. Raw static linearized TEGR + radion fifth force & Probe 22 collision ---
    x = sp.Symbol("x", real=True)
    Phi_f = sp.Function("Phi")(x)
    Psi_f = sp.Function("Psi")(x)
    dh_f = sp.Function("dh_x")(x)
    rho_A = sp.Symbol("rho_A", real=True)
    beta_A = sp.Symbol("beta_A", real=True)
    beta_B = sp.Symbol("beta_B", real=True)

    T_stat_quad_c2 = _derive_static_tegr_quad_sympy(x, Phi_f, Psi_f)
    L_stat_total = (
        -T_stat_quad_c2 / (16 * sp.pi * G)
        - sp.Rational(1, 2) * K_H * (H0 ** 2) * sp.diff(dh_f, x) ** 2
        - sp.Rational(1, 2) * K_H * (H0 ** 2) * (m_rad ** 2) * dh_f ** 2
        - rho_A * Phi_f
        - beta_A * rho_A * dh_f
    )
    EL_Phi = sp.expand(sp.diff(sp.diff(L_stat_total, sp.diff(Phi_f, x)), x) - sp.diff(L_stat_total, Phi_f))
    EL_Psi = sp.expand(sp.diff(sp.diff(L_stat_total, sp.diff(Psi_f, x)), x) - sp.diff(L_stat_total, Psi_f))
    EL_dh = sp.expand(sp.diff(sp.diff(L_stat_total, sp.diff(dh_f, x)), x) - sp.diff(L_stat_total, dh_f))

    lap_Phi, lap_Psi, lap_dh = sp.symbols("lap_Phi lap_Psi lap_dh", real=True)
    subs_lap = {
        sp.diff(Phi_f, x, 2): lap_Phi,
        sp.diff(Psi_f, x, 2): lap_Psi,
        sp.diff(dh_f, x, 2): lap_dh,
    }
    sol_grav = sp.solve([EL_Phi.subs(subs_lap), EL_Psi.subs(subs_lap)], [lap_Phi, lap_Psi])
    sol_rad = sp.solve(EL_dh.subs(subs_lap), lap_dh)[0]

    tegr_poisson_phi_exact = _sym_zero(sol_grav[lap_Phi] - 4 * sp.pi * G * rho_A)
    tegr_poisson_psi_exact = _sym_zero(sol_grav[lap_Psi] - 4 * sp.pi * G * rho_A)
    rad_helmholtz_exact = _sym_zero(
        sol_rad - (m_rad ** 2 * dh_f + beta_A * rho_A / (K_H * H0 ** 2))
    )

    alpha_w_rad_sym = sp.simplify(sol_rad.subs(m_rad, 0) / sol_grav[lap_Phi])
    alpha_rad_AB_sym = sp.simplify(beta_B * alpha_w_rad_sym)
    alpha_w_rad_exact = _sym_zero(alpha_w_rad_sym - beta_A / (4 * sp.pi * G * K_H * H0 ** 2))
    alpha_rad_AB_exact = _sym_zero(alpha_rad_AB_sym - beta_A * beta_B / (4 * sp.pi * G * K_H * H0 ** 2))

    # Quantitative collision benchmarks using pinned Probe 22B fermion sensitivities
    M_Pl_red_GeV = 2.435e18
    v_EW_GeV = 246.22
    m_h_GeV = 125.1
    dV_EW_GeV4 = 0.125 * (m_h_GeV ** 2) * (v_EW_GeV ** 2)
    beta_p22_yukawa = -3.0764
    beta_p22_sp1 = -4.3831
    beta_p22_sp2 = -2.9772
    # Conditional small-displacement benchmark (|dH/H0| < 1e-6, e.g. late-time Oklo/quasar scale)
    cond_small_dH_limit = 1.0e-6
    max_relax_frac_at_1e6_dH = 0.5 * 1.0 * cond_small_dH_limit
    # Light-radion stiffness bound on K_H * H0^2 / M_Pl_red^2 from Probe 22 |alpha_w| < 1e-16
    kh_H0sq_min_light_radion_over_MPl2 = 2.0 * abs(beta_p22_yukawa) / 1.0e-16
    # Natural 10 TeV stiff-brane EW shift (K_H H0^2 = M_brane^2, m_rad = M_brane, c_H = 1)
    M_brane_GeV = 1.0e4
    dH_over_H0_10TeV_brane = dV_EW_GeV4 / (M_brane_GeV ** 4)
    ew_relax_frac_10TeV_brane = 0.5 * dH_over_H0_10TeV_brane
    # Quadratic order-of-magnitude scaling estimate for O(1) EW displacement at K_H H0^2 = M_Pl_red^2
    m_rad_quad_O1_est_GeV = math.sqrt(dV_EW_GeV4) / M_Pl_red_GeV
    hbar_c_GeV_m = 1.973269804e-16
    range_quad_O1_est_m = hbar_c_GeV_m / m_rad_quad_O1_est_GeV
    alpha_rad_p22_sp1_sp2_at_MPl = 2.0 * abs(beta_p22_sp1 * beta_p22_sp2)

    # --- 3. Raw Covariant 4-Form Volovik q-Theory WITH DYNAMICAL H(t) in Flat-Brane TEGR ---
    # Separable resting medium: eps_total(q, H, V_h) = eps_q(q) + eps_H(H) + P_bulk H + V_h
    A_f = sp.Function("A_3form")(t)
    Adot = sp.diff(A_f, t)
    q_expr = Adot / (N * a ** 3)
    q_sym = sp.Symbol("q", real=True)
    mu_sym = sp.Symbol("mu", real=True)
    eps_q_fn = sp.Function("eps_q")(q_expr)
    eps_q_s = sp.Function("eps_q")(q_sym)
    eps_H_fn = sp.Function("eps_H")(H_f)
    V_h_const = sp.Symbol("V_h", real=True)

    L_4form = e_det * (
        -T_sc / (16 * sp.pi * G)
        + sp.Rational(1, 2) * K_H * sp.diff(H_f, t) ** 2 / N ** 2
        - (eps_q_fn + eps_H_fn + P_bulk * H_f + V_h_const)
    )
    Pi_A = sp.simplify(sp.diff(L_4form, Adot))
    pi_A_is_minus_eps_prime = _sym_zero(
        Pi_A.subs(q_expr, q_sym) + sp.diff(eps_q_s, q_sym)
    )

    EL_H_4form = sp.diff(sp.diff(L_4form, sp.diff(H_f, t)), t) - sp.diff(L_4form, H_f)
    EL_H_4form_static = sp.simplify(EL_H_4form.subs(static_subs))
    # Prove directly that separable thickness equilibrium is completely decoupled from q and V_h!
    four_form_H_decoupled_from_q_and_Vh = bool(
        _sym_zero(EL_H_4form_static - a ** 3 * (sp.diff(eps_H_fn, H_f) + P_bulk))
        and _sym_zero(sp.diff(EL_H_4form_static, Adot))
        and _sym_zero(sp.diff(EL_H_4form_static, V_h_const))
    )

    EL_N_4form = sp.simplify(sp.diff(L_4form, N))
    EL_a_4form = sp.simplify(sp.diff(sp.diff(L_4form, adot), t) - sp.diff(L_4form, a))

    rho_grav_4form = sp.simplify(
        (3 * a * adot ** 2 / (8 * sp.pi * G) - EL_N_4form.subs(static_subs)) / a ** 3
    )
    rho_grav_4form = sp.simplify(rho_grav_4form.subs(Adot, q_sym * a ** 3))
    rho_grav_4form = sp.simplify(rho_grav_4form.subs(sp.diff(eps_q_s, q_sym), mu_sym))
    p_grav_4form = sp.simplify(
        -(EL_a_4form.subs(static_subs) + 3 * (2 * a * addot + adot ** 2) / (8 * sp.pi * G))
        / (3 * a ** 2)
    )
    p_grav_4form = sp.simplify(p_grav_4form.subs(Adot, q_sym * a ** 3))
    p_grav_4form = sp.simplify(p_grav_4form.subs(sp.diff(eps_q_s, q_sym), mu_sym))

    gibbs_duhem_rho_exact = _sym_zero(
        rho_grav_4form - (eps_q_s + eps_H_fn + P_bulk * H_f + V_h_const - mu_sym * q_sym)
    )
    gibbs_duhem_eos_minus1 = _sym_zero(p_grav_4form + rho_grav_4form)

    # Concrete microscopic condensate EoS: eps_q(q) = eps_UV + (1/2) kap_q (q - q_star)^2
    # At mechanical thickness equilibrium H_f = H0 (absorb eps_H(H0) into eps_UV):
    eps_UV = sp.Symbol("eps_UV", positive=True)
    kap_q = sp.Symbol("kap_q", positive=True)
    q_star = sp.Symbol("q_star", positive=True)
    eps_cond = eps_UV + sp.Rational(1, 2) * kap_q * (q_sym - q_star) ** 2
    mu_cond = sp.diff(eps_cond, q_sym)
    rho_cond_eq_expr = sp.expand(eps_cond + P_bulk * H0 - q_sym * mu_cond)
    q0_sols = sp.solve(sp.Eq(rho_cond_eq_expr, 0), q_sym)
    q0_pos = [s for s in q0_sols if s.subs({q_star: 1, eps_UV: 12, P_bulk: 3, H0: 1, kap_q: 2}) > 0][0]
    rho_at_q0 = sp.simplify(rho_cond_eq_expr.subs(q_sym, q0_pos))
    chi_vac_inv = sp.simplify((q_sym ** 2 * sp.diff(eps_cond, q_sym, 2)).subs(q_sym, q0_pos))
    q0_exact_formula = _sym_zero(
        q0_pos ** 2 - (q_star ** 2 + 2 * (eps_UV + P_bulk * H0) / kap_q)
    )
    uv_cancellation_exact = _sym_zero(rho_at_q0)

    # Fixed-mu Weinberg slope under additive V_h_const shift:
    q_at_fixed_mu = sp.solve(sp.Eq(mu_cond, mu_sym), q_sym)[0]
    rho_fixed_mu = sp.expand(
        (eps_cond + P_bulk * H0 + V_h_const - mu_sym * q_sym).subs(q_sym, q_at_fixed_mu)
    )
    weinberg_slope_4form_fixed_mu = sp.simplify(sp.diff(rho_fixed_mu, V_h_const))

    # Numerical witness at P23B parameters (zero-pressure boundary condition selects q0, mu0)
    q0_num = float(q0_pos.subs({
        q_star: P23B_Q_STAR,
        eps_UV: P23B_EPS_UV,
        P_bulk: P23B_P_BULK_H0,
        H0: 1.0,
        kap_q: P23B_KAPPA_Q,
    }))
    mu0_num = float(mu_cond.subs({
        q_sym: q0_num,
        q_star: P23B_Q_STAR,
        kap_q: P23B_KAPPA_Q,
    }))
    rho_bare_num = float(
        (eps_cond + P_bulk * H0).subs({
            q_sym: q0_num,
            q_star: P23B_Q_STAR,
            eps_UV: P23B_EPS_UV,
            P_bulk: P23B_P_BULK_H0,
            H0: 1.0,
            kap_q: P23B_KAPPA_Q,
        })
    )
    rho_cancelled_num = float(rho_bare_num - mu0_num * q0_num)
    chi_vac_inv_num = float(
        chi_vac_inv.subs({
            q_star: P23B_Q_STAR,
            eps_UV: P23B_EPS_UV,
            P_bulk: P23B_P_BULK_H0,
            H0: 1.0,
            kap_q: P23B_KAPPA_Q,
        })
    )

    passed = bool(
        T_check_zero
        and R_eq_minusT_plusB
        and sand_rho_matches_U
        and sand_eos_minus1
        and sand_radion_tadpole_exact
        and cas_weight_amplification_exact
        and cas_stiffness_positive
        and _sym_zero(weinberg_slope_sandwich - 1)
        and relax_fraction_identity
        and tegr_poisson_phi_exact
        and tegr_poisson_psi_exact
        and rad_helmholtz_exact
        and alpha_w_rad_exact
        and alpha_rad_AB_exact
        and pi_A_is_minus_eps_prime
        and four_form_H_decoupled_from_q_and_Vh
        and gibbs_duhem_rho_exact
        and gibbs_duhem_eos_minus1
        and q0_exact_formula
        and uv_cancellation_exact
        and _sym_zero(weinberg_slope_4form_fixed_mu - 1)
        and abs(rho_cancelled_num) < 1.0e-13
        and rho_bare_num > 10.0
        and chi_vac_inv_num > 0.0
    )

    return {
        "module": "P23A",
        "passed": passed,
        "flrw_tegr_T_eq_6H2": T_check_zero,
        "flrw_tegr_R_eq_minusT_plusB": R_eq_minusT_plusB,
        "sandwich_rho_matches_Ueff": sand_rho_matches_U,
        "sandwich_eos_w_eq_minus1": sand_eos_minus1,
        "sandwich_radion_tadpole_exact": sand_radion_tadpole_exact,
        "casimir_bulk_pressure_amplification_exact": cas_weight_amplification_exact,
        "casimir_radion_stiffness_positive": cas_stiffness_positive,
        "weinberg_slope_sandwich": float(weinberg_slope_sandwich),
        "relax_fraction_identity_exact": relax_fraction_identity,
        "tegr_poisson_phi_exact": tegr_poisson_phi_exact,
        "tegr_poisson_psi_exact": tegr_poisson_psi_exact,
        "radion_helmholtz_exact": rad_helmholtz_exact,
        "alpha_w_rad_formula_exact": alpha_w_rad_exact,
        "alpha_rad_AB_formula_exact": alpha_rad_AB_exact,
        "dV_EW_GeV4": float(dV_EW_GeV4),
        "max_relax_frac_at_1e6_dH_cond": float(max_relax_frac_at_1e6_dH),
        "kh_H0sq_min_light_radion_over_MPl2_for_p22": float(kh_H0sq_min_light_radion_over_MPl2),
        "dH_over_H0_10TeV_brane": float(dH_over_H0_10TeV_brane),
        "ew_relax_frac_10TeV_brane": float(ew_relax_frac_10TeV_brane),
        "m_rad_quad_O1_est_GeV_at_MPl": float(m_rad_quad_O1_est_GeV),
        "range_quad_O1_est_m_at_MPl": float(range_quad_O1_est_m),
        "alpha_rad_p22_sp1_sp2_at_MPl": float(alpha_rad_p22_sp1_sp2_at_MPl),
        "four_form_pi_A_is_minus_eps_prime": pi_A_is_minus_eps_prime,
        "four_form_H_decoupled_from_q_and_Vh": four_form_H_decoupled_from_q_and_Vh,
        "gibbs_duhem_rho_exact": gibbs_duhem_rho_exact,
        "gibbs_duhem_eos_w_eq_minus1": gibbs_duhem_eos_minus1,
        "q0_exact_formula": q0_exact_formula,
        "uv_and_bulk_pressure_cancellation_exact": uv_cancellation_exact,
        "weinberg_slope_4form_fixed_mu": float(weinberg_slope_4form_fixed_mu),
        "witness_q0": float(q0_num),
        "witness_mu0": float(mu0_num),
        "witness_rho_bare": float(rho_bare_num),
        "witness_rho_cancelled": float(rho_cancelled_num),
        "witness_chi_vac_inv": float(chi_vac_inv_num),
    }


# =============================================================================
# MODULE P23B: LIVE TELEPARALLEL FLRW + QUENCHED HIGGS PHASE TRANSITION LAB
# =============================================================================

def _higgs_V(phi: float) -> float:
    return 0.25 * P23B_LAM_PHI * ((phi * phi - P23B_V_EW * P23B_V_EW) ** 2)


def _higgs_dV(phi: float) -> float:
    return P23B_LAM_PHI * phi * (phi * phi - P23B_V_EW * P23B_V_EW)


def _eps_q_val(q: float) -> float:
    return P23B_EPS_UV + 0.5 * P23B_KAPPA_Q * ((q - P23B_Q_STAR) ** 2)


def _eps_q_prime(q: float) -> float:
    return P23B_KAPPA_Q * (q - P23B_Q_STAR)


def _solve_q0_equilibrium(extra_vac: float) -> Tuple[float, float]:
    """
    Solve exact Gibbs-Duhem zero-weight boundary condition:
      eps_q(q0) + P_bulk H0 + extra_vac - q0 eps_q'(q0) = 0
    for q0 > 0, returning (q0, mu0 = eps_q'(q0)).
    """
    q0 = math.sqrt(
        P23B_Q_STAR ** 2
        + 2.0 * (P23B_EPS_UV + P23B_P_BULK_H0 + extra_vac) / P23B_KAPPA_Q
    )
    mu0 = _eps_q_prime(q0)
    return q0, mu0


def _integrate_flrw_scenario(
    mode: str,
    rho_r0: float,
    t_max: float = P23B_T_MAX,
    dt_rk4: float = 1.0e-3,
    extra_V_shift: float = 0.0,
    q_init_offset: float = 0.0,
    retune_aux_for_shift: bool = True,
) -> Dict[str, Any]:
    """
    Integrate the coupled flat-brane TEGR FLRW + quenched zero-temperature Higgs
    roll phi(t) + radiation bath rho_r(t) + vacuum variable using BOTH DOP853
    and an independent fixed-step classical RK4 solver (100% deterministic, 0 RNG).

    Terminates at the downward H = 0 turnaround (does not integrate into any
    post-turnaround singular crunch).

    Units: 8*pi*G = 1:
      Friedmann constraint:   3 H^2 = rho_tot
      Raychaudhuri / a EL:    dot(H) = -(1/2) (rho_tot + p_tot)
      Higgs EL:               ddot(phi) + (3 H + Gamma_phi) dot(phi) + V'(phi) = 0
      Radiation conservation: dot(rho_r) + 4 H rho_r = Gamma_phi dot(phi)^2 + Q_bulk

    Modes:
      - 'bare_frozen':         rho_vac = rho_bare_bg + V(phi) (no cancellation)
      - 'closed_4form':        dot(mu) = 0 (pre-tuned to V_init)
      - 'unimodular_tegr':     Lambda_uni = const fixed by initial Hubble
                               boundary condition 3 H_init^2 = rho_r0
      - 'open_fixed_mu':       dot(q) = -Gamma_bulk (eps'(q) - mu_bulk), fixed mu_bulk
      - 'open_pressure_relax': prescribed phenomenological open-reservoir relaxation
                               dot(mu) = +(Gamma_bulk / q) rho_vac, Q_bulk = +q dot(mu)
                               (conserves homogeneous total energy; NOT derived from a
                               single-copy conservative Lagrangian). When
                               retune_aux_for_shift=False, keeps the unshifted mu0_base
                               so an additive UV shift +5.0 enters UN-RETUNED at t=0!
    """
    phi0 = P23B_PHI0
    phidot0 = 0.0
    V_base = _higgs_V(phi0)
    V_init = V_base + extra_V_shift
    q0_base, mu0_base = _solve_q0_equilibrium(V_base)
    q0_pre, mu0_pre = _solve_q0_equilibrium(V_init)
    rho_bare_bg = _eps_q_val(q0_base) + P23B_P_BULK_H0

    if mode == "bare_frozen":
        aux0 = 0.0
    elif mode == "closed_4form":
        aux0 = mu0_pre if retune_aux_for_shift else mu0_base
    elif mode == "unimodular_tegr":
        # Fixed by initial Hubble boundary condition 3 H_init^2 = rho_r0 => rho_vac(0) = 0
        aux0 = rho_bare_bg + V_init
    elif mode == "open_fixed_mu":
        aux0 = (q0_pre if retune_aux_for_shift else q0_base) + q_init_offset
    elif mode == "open_pressure_relax":
        aux0 = mu0_pre if retune_aux_for_shift else mu0_base
    else:
        raise ValueError(f"Unknown mode: {mode}")

    mu_bulk_ref = mu0_pre if retune_aux_for_shift else mu0_base

    def eval_thermo(y: np.ndarray) -> Tuple[float, float, float, float, float]:
        """Return (rho_vac_eff, rho_tot, p_tot, d_aux, Q_bulk)."""
        _, _, phi, phidot, rho_r, aux = y
        V_phi = _higgs_V(phi) + extra_V_shift
        rho_phi_kin = 0.5 * phidot * phidot
        p_phi_kin = 0.5 * phidot * phidot

        if mode == "bare_frozen":
            rho_vac = rho_bare_bg + V_phi
            d_aux = 0.0
            Q_bulk = 0.0
        elif mode == "closed_4form":
            mu = aux
            q = P23B_Q_STAR + mu / P23B_KAPPA_Q
            rho_vac = _eps_q_val(q) + P23B_P_BULK_H0 + V_phi - mu * q
            d_aux = 0.0
            Q_bulk = 0.0
        elif mode == "unimodular_tegr":
            lam_uni = aux
            rho_vac = rho_bare_bg + V_phi - lam_uni
            d_aux = 0.0
            Q_bulk = 0.0
        elif mode == "open_fixed_mu":
            q = aux
            rho_vac = _eps_q_val(q) + P23B_P_BULK_H0 + V_phi - mu_bulk_ref * q
            d_aux = -P23B_GAMMA_BULK * (_eps_q_prime(q) - mu_bulk_ref)
            Q_bulk = -(_eps_q_prime(q) - mu_bulk_ref) * d_aux
        elif mode == "open_pressure_relax":
            mu = aux
            q = P23B_Q_STAR + mu / P23B_KAPPA_Q
            rho_vac = _eps_q_val(q) + P23B_P_BULK_H0 + V_phi - mu * q
            d_aux = (P23B_GAMMA_BULK / q) * rho_vac
            Q_bulk = q * d_aux
        else:
            raise ValueError(mode)

        rho_tot = rho_vac + rho_phi_kin + rho_r
        p_tot = -rho_vac + p_phi_kin + (rho_r / 3.0)
        return rho_vac, rho_tot, p_tot, d_aux, Q_bulk

    y0 = np.array([0.0, 0.0, phi0, phidot0, rho_r0, aux0], dtype=np.float64)
    rho_vac0, rho_tot0, _, _, _ = eval_thermo(y0)
    H0_val = math.sqrt(max(rho_tot0, 0.0) / 3.0)
    y0[1] = H0_val

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        _, H, phi, phidot, rho_r, _ = y
        _, rho_tot, p_tot, d_aux, Q_bulk = eval_thermo(y)
        d_lna = H
        d_H = -0.5 * (rho_tot + p_tot)
        d_phi = phidot
        d_phidot = -(3.0 * H + P23B_GAMMA_PHI) * phidot - _higgs_dV(phi)
        d_rho_r = -4.0 * H * rho_r + P23B_GAMMA_PHI * phidot * phidot + Q_bulk
        return np.array([d_lna, d_H, d_phi, d_phidot, d_rho_r, d_aux], dtype=np.float64)

    def event_turnaround(_t: float, y: np.ndarray) -> float:
        return float(y[1])

    event_turnaround.terminal = True  # type: ignore[attr-defined]
    event_turnaround.direction = -1.0  # type: ignore[attr-defined]

    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        y0,
        method="DOP853",
        rtol=1.0e-12,
        atol=1.0e-14,
        events=event_turnaround,
        max_step=0.05,
    )

    sol_success = bool(sol.success)
    hit_turnaround = bool(len(sol.t_events[0]) > 0)
    t_end = float(sol.t[-1])
    y_end = sol.y[:, -1]

    max_friedmann_resid = 0.0
    min_rho_r = float("inf")
    for idx in range(sol.y.shape[1]):
        yi = sol.y[:, idx]
        _, rt_i, _, _, _ = eval_thermo(yi)
        resid = abs(3.0 * (yi[1] ** 2) - rt_i) / max(1.0, abs(rt_i))
        if resid > max_friedmann_resid:
            max_friedmann_resid = resid
        if yi[4] < min_rho_r:
            min_rho_r = float(yi[4])

    rho_vac_end, rho_tot_end, p_tot_end, _, _ = eval_thermo(y_end)
    if (not hit_turnaround) and y_end[1] > 1.0e-9 and rho_tot_end > 1.0e-12:
        q_decel_end = float(0.5 * (rho_tot_end + 3.0 * p_tot_end) / rho_tot_end)
    else:
        q_decel_end = None

    # Independent classical fixed-step RK4 cross-check over [0, t_end]
    t_rk4_end = min(t_end, t_max)
    n_steps = max(1, int(round(t_rk4_end / dt_rk4)))
    h_step = t_rk4_end / n_steps
    y_rk = y0.copy()
    max_friedmann_rk4 = 0.0
    for step in range(n_steps):
        k1 = rhs(step * h_step, y_rk)
        k2 = rhs((step + 0.5) * h_step, y_rk + 0.5 * h_step * k1)
        k3 = rhs((step + 0.5) * h_step, y_rk + 0.5 * h_step * k2)
        k4 = rhs((step + 1.0) * h_step, y_rk + h_step * k3)
        y_rk = y_rk + (h_step / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        _, rt_rk, _, _, _ = eval_thermo(y_rk)
        r_rk = abs(3.0 * (y_rk[1] ** 2) - rt_rk) / max(1.0, abs(rt_rk))
        if r_rk > max_friedmann_rk4:
            max_friedmann_rk4 = r_rk

    rk4_rel_diff = float(
        np.linalg.norm(y_rk - y_end) / max(1.0, float(np.linalg.norm(y_end)))
    )

    return {
        "mode": mode,
        "sol_success": sol_success,
        "rho_r0": float(rho_r0),
        "extra_V_shift": float(extra_V_shift),
        "q_init_offset": float(q_init_offset),
        "retune_aux_for_shift": bool(retune_aux_for_shift),
        "hit_turnaround": hit_turnaround,
        "t_end": t_end,
        "ln_a_end": float(y_end[0]),
        "H_init": float(H0_val),
        "H_end": float(y_end[1]),
        "phi_end": float(y_end[2]),
        "phidot_end": float(y_end[3]),
        "aux_init": float(aux0),
        "aux_end": float(y_end[5]),
        "rho_r_end": float(y_end[4]),
        "min_rho_r": float(min_rho_r),
        "rho_vac_init": float(rho_vac0),
        "rho_vac_end": float(rho_vac_end),
        "q_decel_end": q_decel_end,
        "max_friedmann_resid_dop853": float(max_friedmann_resid),
        "max_friedmann_resid_rk4": float(max_friedmann_rk4),
        "dop853_vs_rk4_rel_diff": rk4_rel_diff,
    }


def _derive_global_sequestering_sympy() -> Dict[str, Any]:
    """
    Derive raw Kaloper-Padilla global spacetime-averaged sequestering DIRECTLY
    from a genuine TWO-EPOCH summed global action (no one-cell proxy and no
    hand-inserted two-epoch average):
      I_global = sum_{k=1}^{2} [ e_k Lam_g + L_{m,k}(lam_g) ] + sigma(Lam_g / lam_g^4)
    where epoch k has physical rescaled lapse/scale factor (lam_g N_k, lam_g a_k),
    4-volume weight e_k = N_k a_k^3 dt_k, scalar kinetic, radiation, dust, and
    vacuum potential V_k. Scoped to stipulated finite epoch 4-volumes (no global
    finite-volume cosmological history is solved).
    """
    Lam_g, lam_g = sp.symbols("Lam_g lam_g", positive=True)
    sig_p = sp.Symbol("sig_p", real=True)

    # Epoch 1 (pre-transition) and Epoch 2 (post-transition) symbols
    dt1, N1, a1, pd1, V1, rr1, rd1 = sp.symbols("dt1 N1 a1 pd1 V1 rr1 rd1", positive=True)
    dt2, N2, a2, pd2, V2, rr2, rd2 = sp.symbols("dt2 N2 a2 pd2 V2 rr2 rd2", positive=True)

    def epoch_Lm(dt_k: sp.Symbol, N_k: sp.Symbol, a_k: sp.Symbol,
                 pd_k: sp.Symbol, V_k: sp.Symbol, rr_k: sp.Symbol, rd_k: sp.Symbol) -> sp.Expr:
        N_p = lam_g * N_k
        a_p = lam_g * a_k
        return dt_k * (
            N_p * a_p ** 3 * (pd_k ** 2 / (2 * N_p ** 2) - V_k)
            - N_p * a_p ** 3 * (rr_k / a_p ** 4)
            - N_p * a_p ** 3 * (rd_k / a_p ** 3)
        )

    e1 = dt1 * N1 * a1 ** 3
    e2 = dt2 * N2 * a2 ** 3
    Lm1 = epoch_Lm(dt1, N1, a1, pd1, V1, rr1, rd1)
    Lm2 = epoch_Lm(dt2, N2, a2, pd2, V2, rr2, rd2)

    # Raw variation of I_global wrt Lam_g: (e1 + e2) + sig_p / lam_g^4 = 0
    sig_p_sol = sp.solve(sp.Eq((e1 + e2) + sig_p / lam_g ** 4, 0), sig_p)[0]
    # Raw variation of I_global wrt lam_g: d(Lm1 + Lm2)/d(lam_g) - 4 Lam_g sig_p / lam_g^5 = 0
    eq_lam = sp.simplify(
        (sp.diff(Lm1 + Lm2, lam_g) - 4 * Lam_g * sig_p / lam_g ** 5).subs(sig_p, sig_p_sol)
    )
    Lam_g_sol = sp.simplify(sp.solve(sp.Eq(eq_lam, 0), Lam_g)[0])
    Lam_g_at_1 = sp.simplify(Lam_g_sol.subs({lam_g: 1, N1: 1, N2: 1}))

    # Derive physical (rho_k, p_k) directly from each epoch's Lm_k at lam_g=1, N_k=1
    rho1 = sp.simplify(-sp.diff(Lm1, N1).subs({lam_g: 1, N1: 1}) / (dt1 * a1 ** 3))
    p1 = sp.simplify(sp.diff(Lm1, a1).subs({lam_g: 1, N1: 1}) / (3 * dt1 * a1 ** 2))
    rho2 = sp.simplify(-sp.diff(Lm2, N2).subs({lam_g: 1, N2: 1}) / (dt2 * a2 ** 3))
    p2 = sp.simplify(sp.diff(Lm2, a2).subs({lam_g: 1, N2: 1}) / (3 * dt2 * a2 ** 2))

    V_pre = e1.subs(N1, 1)
    V_post = e2.subs(N2, 1)
    trace_avg_quarter = sp.simplify(
        sp.Rational(1, 4) * (V_pre * (rho1 - 3 * p1) + V_post * (rho2 - 3 * p2)) / (V_pre + V_post)
    )
    kp_two_epoch_trace_identity = _sym_zero(Lam_g_at_1 - trace_avg_quarter)
    # Radiation drops out identically in BOTH epochs
    kp_blind_to_rad = bool(
        _sym_zero(sp.diff(Lam_g_at_1, rr1)) and _sym_zero(sp.diff(Lam_g_at_1, rr2))
    )
    # Dust enters at exactly 1/4 of its 4-volume-weighted average
    kp_dust_quarter = bool(
        _sym_zero(sp.diff(Lam_g_at_1, rd1) - sp.Rational(1, 4) * dt1 / (V_pre + V_post))
        and _sym_zero(sp.diff(Lam_g_at_1, rd2) - sp.Rational(1, 4) * dt2 / (V_pre + V_post))
    )
    # Pure vacuum two-epoch phase transition (pd=0, rd=0, V1 = eps_u + dV_ew, V2 = eps_u):
    # Derived DIRECTLY from Lam_g_at_1 without hand-inserting any average!
    eps_u, dV_ew = sp.symbols("eps_u dV_ew", positive=True)
    Lam_pure_vac = sp.simplify(
        Lam_g_at_1.subs({pd1: 0, pd2: 0, rd1: 0, rd2: 0, V1: eps_u + dV_ew, V2: eps_u})
    )
    rho_post_eff = sp.simplify(eps_u - Lam_pure_vac)
    kp_uv_drops_out = _sym_zero(sp.diff(rho_post_eff, eps_u))
    kp_post_residual_exact = _sym_zero(rho_post_eff + dV_ew * V_pre / (V_pre + V_post))

    return {
        "kp_two_epoch_trace_identity_exact": kp_two_epoch_trace_identity,
        "kp_blind_to_rad_exact": kp_blind_to_rad,
        "kp_dust_quarter_exact": kp_dust_quarter,
        "kp_two_epoch_uv_drops_out": kp_uv_drops_out,
        "kp_two_epoch_post_residual_exact": kp_post_residual_exact,
    }


def run_p23b() -> Dict[str, Any]:
    """
    Run all 9 FLRW + zero-T Higgs phase-transition preparations plus the raw
    two-epoch Kaloper-Padilla global sequestering derivation.

    Key R1 upgrade: open_pressure_relax_uv_unretuned adds +5.0 bare UV shift
    WITH retune_aux_for_shift=False (keeping the UNSHIFTED initial mu0_base so
    rho_vac_init = +5.0 enters genuinely un-retuned!), verifying dynamical
    relaxation of BOTH +5.0 UV mismatch AND -Delta V_EW down to 0!
    """
    c_bare = _integrate_flrw_scenario("bare_frozen", P23B_RHO_R0_HOT)
    c_4form = _integrate_flrw_scenario("closed_4form", P23B_RHO_R0_HOT)
    c_uni = _integrate_flrw_scenario("unimodular_tegr", P23B_RHO_R0_HOT)
    c_open_mu = _integrate_flrw_scenario("open_fixed_mu", P23B_RHO_R0_HOT)
    c_open_mu_pert = _integrate_flrw_scenario(
        "open_fixed_mu", P23B_RHO_R0_HOT, q_init_offset=P23B_DQ_PERT
    )
    c_relax_hot = _integrate_flrw_scenario("open_pressure_relax", P23B_RHO_R0_HOT)
    c_relax_cold = _integrate_flrw_scenario("open_pressure_relax", P23B_RHO_R0_COLD)

    # Unimodular TEGR static UV-shift test (initial Hubble condition H_init = sqrt(rho_r0/3)
    # sets Lambda_uni automatically, decoupling +5.0 statically while failing the dynamic roll)
    c_uni_shifted = _integrate_flrw_scenario(
        "unimodular_tegr", P23B_RHO_R0_HOT, extra_V_shift=P23B_UV_SHIFT, retune_aux_for_shift=True
    )
    # GENUINELY UN-RETUNED open pressure relaxation test: keep unshifted initial mu0_base
    # so rho_vac_init = +5.0 enters dynamically un-cancelled at t = 0!
    c_relax_unretuned = _integrate_flrw_scenario(
        "open_pressure_relax", P23B_RHO_R0_HOT, extra_V_shift=P23B_UV_SHIFT, retune_aux_for_shift=False
    )

    V_init = _higgs_V(P23B_PHI0)

    def _endpoint_ratio_and_frac(case_rec: Dict[str, Any]) -> Tuple[float, float]:
        dV_act = V_init - _higgs_V(case_rec["phi_end"])
        return float(-case_rec["rho_vac_end"] / dV_act), float(dV_act / V_init)

    slope_dyn_4form, frac_4form = _endpoint_ratio_and_frac(c_4form)
    slope_dyn_uni, frac_uni = _endpoint_ratio_and_frac(c_uni)
    slope_dyn_open_mu, frac_open_mu = _endpoint_ratio_and_frac(c_open_mu)
    endpoint_deficit_open_mu_pert, frac_open_mu_pert = _endpoint_ratio_and_frac(c_open_mu_pert)
    # True start-to-end secant slope for perturbed fixed-mu run (includes initial +0.09 q-excess!):
    dV_act_pert = V_init - _higgs_V(c_open_mu_pert["phi_end"])
    secant_slope_open_mu_pert = float(
        -(c_open_mu_pert["rho_vac_end"] - c_open_mu_pert["rho_vac_init"]) / dV_act_pert
    )
    slope_dyn_relax_hot, frac_relax_hot = _endpoint_ratio_and_frac(c_relax_hot)
    endpoint_deficit_relax_unretuned, frac_relax_unretuned = _endpoint_ratio_and_frac(c_relax_unretuned)
    dV_act_unretuned = V_init - _higgs_V(c_relax_unretuned["phi_end"])
    secant_slope_relax_unretuned = float(
        -(c_relax_unretuned["rho_vac_end"] - c_relax_unretuned["rho_vac_init"]) / dV_act_unretuned
    )

    # Static UV-shift endpoint sensitivities (per +5.0 UV shift)
    slope_static_uni_fixed_H0 = float((c_uni_shifted["rho_vac_end"] - c_uni["rho_vac_end"]) / P23B_UV_SHIFT)
    endpoint_diff_over_dUV_relax_unretuned = float(
        (c_relax_unretuned["rho_vac_end"] - c_relax_hot["rho_vac_end"]) / P23B_UV_SHIFT
    )

    uni_vs_4form_t_diff = abs(c_uni["t_end"] - c_4form["t_end"])
    uni_vs_4form_rhovac_diff = abs(c_uni["rho_vac_end"] - c_4form["rho_vac_end"])

    kp_res = _derive_global_sequestering_sympy()

    all_runs = [
        c_bare, c_4form, c_uni, c_open_mu, c_open_mu_pert, c_relax_hot,
        c_relax_cold, c_uni_shifted, c_relax_unretuned,
    ]
    all_sol_ok = all(r["sol_success"] for r in all_runs)
    max_friedmann_all = max(r["max_friedmann_resid_dop853"] for r in all_runs)
    max_friedmann_rk4_all = max(r["max_friedmann_resid_rk4"] for r in all_runs)
    max_rk4_diff_all = max(r["dop853_vs_rk4_rel_diff"] for r in all_runs)

    q0_pre, mu0_pre = _solve_q0_equilibrium(V_init)
    _, mu0_true_vac = _solve_q0_equilibrium(0.0)
    _, mu0_shifted_true = _solve_q0_equilibrium(P23B_UV_SHIFT)
    rho_bare_bg = _eps_q_val(q0_pre) + P23B_P_BULK_H0
    H_bare_dS = math.sqrt(rho_bare_bg / 3.0)

    open_mu_pert_q_resid = abs(c_open_mu_pert["aux_end"] - q0_pre)
    # Exact analytical grain-relaxation prediction q(t) - q0 = dq0 * exp(-kap_q * Gamma_bulk * t)
    open_mu_pert_q_analytic_err = abs(
        (c_open_mu_pert["aux_end"] - q0_pre)
        - P23B_DQ_PERT * math.exp(-P23B_KAPPA_Q * P23B_GAMMA_BULK * c_open_mu_pert["t_end"])
    )
    relax_hot_mu_final_err = abs(c_relax_hot["aux_end"] - mu0_true_vac)
    relax_unretuned_mu_final_err = abs(c_relax_unretuned["aux_end"] - mu0_shifted_true)

    passed = bool(
        all_sol_ok
        and max_friedmann_all < 1.0e-11
        and max_friedmann_rk4_all < 1.0e-9
        and max_rk4_diff_all < 1.0e-8
        # MUST-FAIL 1 (bare frozen brane): runaway UV de Sitter inflation
        and (not c_bare["hit_turnaround"])
        and c_bare["min_rho_r"] > 0.0
        and abs(c_bare["H_end"] - H_bare_dS) / H_bare_dS < 1.0e-6
        and c_bare["q_decel_end"] is not None
        and abs(c_bare["q_decel_end"] - (-1.0)) < 1.0e-6
        # MUST-FAIL 2 (closed 4-form): Weinberg slope = +1, downward H=0 turnaround
        and c_4form["hit_turnaround"]
        and 1.0 < c_4form["t_end"] < P23B_T_MAX
        and frac_4form > 0.97
        and abs(slope_dyn_4form - 1.0) < 1.0e-12
        # MUST-FAIL 3 (Unimodular TEGR): static fixed-H0 UV slope = 0, dynamic roll slope = +1
        and c_uni["hit_turnaround"]
        and frac_uni > 0.97
        and abs(slope_static_uni_fixed_H0) < 1.0e-12
        and abs(slope_dyn_uni - 1.0) < 1.0e-12
        and uni_vs_4form_t_diff < 1.0e-10
        and uni_vs_4form_rhovac_diff < 1.0e-12
        # MUST-FAIL 4 (open fixed-mu, equilibrium & actively relaxing dq0=+0.30)
        and c_open_mu["hit_turnaround"]
        and frac_open_mu > 0.97
        and abs(slope_dyn_open_mu - 1.0) < 1.0e-12
        and c_open_mu_pert["hit_turnaround"]
        and frac_open_mu_pert > 0.97
        and abs(c_open_mu_pert["rho_vac_init"] - 0.5 * P23B_KAPPA_Q * (P23B_DQ_PERT ** 2)) < 1.0e-14
        and open_mu_pert_q_resid < 1.0e-9
        and open_mu_pert_q_analytic_err < 1.0e-12
        and abs(endpoint_deficit_open_mu_pert - 1.0) < 1.0e-9
        and secant_slope_open_mu_pert > 1.15
        # PASSING 5A (prescribed open pressure relaxation, hot bath + genuinely UN-RETUNED +5.0 UV shift!)
        and (not c_relax_hot["hit_turnaround"])
        and relax_hot_mu_final_err < 1.0e-8
        and c_relax_hot["min_rho_r"] > 0.0
        and frac_relax_hot > 0.999999
        and abs(slope_dyn_relax_hot) < 1.0e-8
        and c_relax_hot["q_decel_end"] is not None
        and abs(c_relax_hot["q_decel_end"] - 1.0) < 1.0e-5
        # Un-retuned +5.0 UV shift starts at rho_vac_init == +5.0 and dynamically relaxes mu -> mu0_shifted_true!
        and (not c_relax_unretuned["hit_turnaround"])
        and abs(c_relax_unretuned["rho_vac_init"] - P23B_UV_SHIFT) < 1.0e-14
        and abs(c_relax_unretuned["aux_init"] - mu0_pre) < 1.0e-14
        and relax_unretuned_mu_final_err < 1.0e-8
        and c_relax_unretuned["min_rho_r"] > 0.0
        and frac_relax_unretuned > 0.999999
        and abs(endpoint_deficit_relax_unretuned) < 1.0e-8
        and secant_slope_relax_unretuned > 9.0
        and abs(endpoint_diff_over_dUV_relax_unretuned) < 1.0e-9
        and c_relax_unretuned["q_decel_end"] is not None
        and abs(c_relax_unretuned["q_decel_end"] - 1.0) < 1.0e-5
        # MUST-FAIL 5A-cold (cold bath drains rho_r negative within energy budget [-V_init, -0.05] AND hits turnaround!)
        and c_relax_cold["hit_turnaround"]
        and (-V_init < c_relax_cold["min_rho_r"] < -0.05)
        # PASSING 5B (genuine two-epoch Kaloper-Padilla global variation)
        and all(kp_res.values())
    )

    return {
        "module": "P23B",
        "passed": passed,
        "H_bare_dS_analytic": float(H_bare_dS),
        "rho_bare_bg": float(rho_bare_bg),
        "V_init_EW": float(V_init),
        "delta_V_EW": float(P23B_DELTA_V_EW),
        "q0_pre": float(q0_pre),
        "mu0_pre": float(mu0_pre),
        "mu0_true_vac": float(mu0_true_vac),
        "mu0_uv_shifted_true": float(mu0_shifted_true),
        "open_mu_pert_q_resid": float(open_mu_pert_q_resid),
        "open_mu_pert_q_analytic_err": float(open_mu_pert_q_analytic_err),
        "relax_hot_mu_final_err": float(relax_hot_mu_final_err),
        "relax_unretuned_mu_final_err": float(relax_unretuned_mu_final_err),
        "cases": {
            "bare_frozen": c_bare,
            "closed_4form": c_4form,
            "unimodular_tegr": c_uni,
            "open_fixed_mu": c_open_mu,
            "open_fixed_mu_perturbed": c_open_mu_pert,
            "open_pressure_relax_hot": c_relax_hot,
            "open_pressure_relax_cold": c_relax_cold,
            "unimodular_tegr_uv_shifted": c_uni_shifted,
            "open_pressure_relax_uv_unretuned": c_relax_unretuned,
        },
        "slopes": {
            "dyn_closed_4form": slope_dyn_4form,
            "dyn_unimodular_tegr": slope_dyn_uni,
            "dyn_open_fixed_mu": slope_dyn_open_mu,
            "endpoint_deficit_open_fixed_mu_perturbed": endpoint_deficit_open_mu_pert,
            "secant_slope_open_fixed_mu_perturbed": secant_slope_open_mu_pert,
            "dyn_open_pressure_relax_hot": slope_dyn_relax_hot,
            "endpoint_deficit_open_pressure_relax_uv_unretuned": endpoint_deficit_relax_unretuned,
            "secant_slope_open_pressure_relax_uv_unretuned": secant_slope_relax_unretuned,
            "static_unimodular_tegr_fixed_H0": slope_static_uni_fixed_H0,
            "endpoint_diff_over_dUV_relax_unretuned": endpoint_diff_over_dUV_relax_unretuned,
        },
        "transition_completed_frac": {
            "closed_4form": frac_4form,
            "unimodular_tegr": frac_uni,
            "open_fixed_mu": frac_open_mu,
            "open_fixed_mu_perturbed": frac_open_mu_pert,
            "open_pressure_relax_hot": frac_relax_hot,
            "open_pressure_relax_uv_unretuned": frac_relax_unretuned,
        },
        "uni_vs_4form_t_diff": float(uni_vs_4form_t_diff),
        "uni_vs_4form_rhovac_diff": float(uni_vs_4form_rhovac_diff),
        "max_friedmann_resid_dop853_all": float(max_friedmann_all),
        "max_friedmann_resid_rk4_all": float(max_friedmann_rk4_all),
        "max_dop853_vs_rk4_rel_diff_all": float(max_rk4_diff_all),
        "global_sequestering": kp_res,
    }


# =============================================================================
# MODULE P23C: CROSS-SECTOR COMPATIBILITY (UNIMODULAR 16-COMP, CLUMP BVP, EiBI)
# =============================================================================

def _check_unimodular_tegr_16comp_sympy() -> Dict[str, Any]:
    """
    Derive full 16-component linearized Unimodular TEGR (det(e) = 1 -> h^mu_mu = 0)
    directly from the raw quadratic TEGR Lagrangian L_TEGR = -(1/4 I1 + 1/2 I2 - I3)
    in momentum space k = (k0, 0, 0, k3) AND verify:
      1. All 6 antisymmetric local grain rotations w_{a mu} drop out identically.
      2. Spin-2 +/x tensor waves retain healthy positive kinetic coefficient +1/2
         in this normalization ((1/2)(k0^2 - k3^2)(h_+^2 + h_12^2)) and speed c^2 = 1.
      3. Vector blocks have rank 1 (0 propagating DOFs); scalar 3x3 block has rank 2
         with null vector [0, 2 k0 k3, k0^2 + k3^2] (transverse diffeomorphism) and
         h03=0 gauge-fixed determinant -(k0^2 + k3^2)^2 < 0 (0 propagating scalar DOFs).
      4. Linearized spherical exterior trace-free equations E^TF = 0 in isotropic
         coordinates (with full Gam*Gam Christoffel terms) satisfy exact radial Bianchi
         nabla_mu G^mu_r = 0 and lock gamma_PPN = +1, cP = -2 cS with free cosmological
         constant G^mu_mu = -48 cS lam_c (scoped to the exterior trace-free ansatz).
    """
    eta = [-1, 1, 1, 1]
    k0, k3 = sp.symbols("k0 k3", real=True)
    k = [k0, sp.Integer(0), sp.Integer(0), k3]

    h33 = sp.Symbol("h33", real=True)
    h01, h02, h03 = sp.symbols("h01 h02 h03", real=True)
    h12, h13, h23 = sp.symbols("h12 h13 h23", real=True)
    w01, w02, w03 = sp.symbols("w01 w02 w03", real=True)
    w12, w13, w23 = sp.symbols("w12 w13 w23", real=True)

    h_plus, h_tr = sp.symbols("h_plus h_tr", real=True)
    h11_e = h_tr + h_plus
    h22_e = h_tr - h_plus
    h00_e = h11_e + h22_e + h33  # enforces eta^{mu nu} h_{mu nu} = 0 identically

    h_mat = [
        [h00_e, h01, h02, h03],
        [h01, h11_e, h12, h13],
        [h02, h12, h22_e, h23],
        [h03, h13, h23, h33],
    ]
    w_mat = [
        [sp.Integer(0), w01, w02, w03],
        [-w01, sp.Integer(0), w12, w13],
        [-w02, -w12, sp.Integer(0), w23],
        [-w03, -w13, -w23, sp.Integer(0)],
    ]
    phi = [
        [sp.Rational(1, 2) * h_mat[a][m] + w_mat[a][m] for m in range(4)]
        for a in range(4)
    ]

    # Real plane wave phi ~ cos(k.x): L_TEGR = -(1/4 I1 + 1/2 I2 - I3) -> +(1/2)(k0^2 - k3^2)(h_+^2 + h_12^2)
    T_f = [
        [[k[mu] * phi[a][nu] - k[nu] * phi[a][mu] for nu in range(4)] for mu in range(4)]
        for a in range(4)
    ]
    I1 = sp.Integer(0)
    I2 = sp.Integer(0)
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                t_amn = T_f[a][mu][nu]
                if t_amn != 0:
                    wt = eta[a] * eta[mu] * eta[nu]
                    I1 += wt * t_amn * t_amn
                    I2 += wt * t_amn * T_f[nu][mu][a]
    v_f = [sum(eta[a] * T_f[a][mu][a] for a in range(4)) for mu in range(4)]
    I3 = sum(eta[mu] * v_f[mu] * v_f[mu] for mu in range(4))
    L_uni_k = sp.expand(-(sp.Rational(1, 4) * I1 + sp.Rational(1, 2) * I2 - I3))

    # Check 1: All 6 antisymmetric w_{a mu} drop out identically
    w_vars = [w01, w02, w03, w12, w13, w23]
    all_6_lorentz_zero = all(_sym_zero(sp.diff(L_uni_k, wv)) for wv in w_vars)

    # Check 2: Tensor (+, x) block
    L_tensor = sp.expand(L_uni_k.subs({
        h_tr: 0, h33: 0, h01: 0, h02: 0, h03: 0, h13: 0, h23: 0,
        w01: 0, w02: 0, w03: 0, w12: 0, w13: 0, w23: 0,
    }))
    c_plus_k0 = sp.expand(L_tensor).coeff(h_plus, 2).coeff(k0, 2)
    c_plus_k3 = sp.expand(L_tensor).coeff(h_plus, 2).coeff(k3, 2)
    c_cross_k0 = sp.expand(L_tensor).coeff(h12, 2).coeff(k0, 2)
    c_cross_k3 = sp.expand(L_tensor).coeff(h12, 2).coeff(k3, 2)
    gw_plus_speed_sq = sp.simplify(-c_plus_k3 / c_plus_k0)
    gw_cross_speed_sq = sp.simplify(-c_cross_k3 / c_cross_k0)
    gw_healthy_luminal = bool(
        _sym_zero(c_plus_k0 - sp.Rational(1, 2))
        and _sym_zero(c_cross_k0 - sp.Rational(1, 2))
        and _sym_zero(gw_plus_speed_sq - 1)
        and _sym_zero(gw_cross_speed_sq - 1)
    )

    # Check 3: Full 9x9 symmetric unimodular Hessian decoupling & rank
    sym_vars = [h_plus, h12, h01, h13, h02, h23, h_tr, h33, h03]
    H9 = sp.hessian(L_uni_k, sym_vars)
    blocks = [(0, 2), (2, 4), (4, 6), (6, 9)]
    block_decoupled = True
    for i in range(9):
        bi = next(idx for idx, (a0, b0) in enumerate(blocks) if a0 <= i < b0)
        for j in range(9):
            bj = next(idx for idx, (a0, b0) in enumerate(blocks) if a0 <= j < b0)
            if bi != bj and not _sym_zero(H9[i, j]):
                block_decoupled = False

    H_vecX = H9[2:4, 2:4]
    H_vecY = H9[4:6, 4:6]
    vecX_det_zero = _sym_zero(H_vecX.det())
    vecY_det_zero = _sym_zero(H_vecY.det())
    vec_rank_1 = (H_vecX.rank() == 1 and H_vecY.rank() == 1)

    # Scalar 3x3 block (h_tr, h33, h03):
    # Both h33 and h03 enter purely as Lagrange multipliers:
    #   dL/dh33 = -h_tr * (k0^2 + k3^2),  dL/dh03 = +2 * h_tr * k0 * k3,
    # forcing h_tr == 0 for all real nonzero (k0, k3). Null vector is the transverse
    # diffeomorphism v_tdiff = [0, 2 k0 k3, k0^2 + k3^2]^T, and h03=0 minor has
    # exact det = -(k0^2 + k3^2)^2 < 0 -> zero propagating scalar DOFs.
    H_sc3 = H9[6:9, 6:9]
    sc3_det_zero = _sym_zero(H_sc3.det())
    sc3_rank = H_sc3.rank()
    v_tdiff = sp.Matrix([0, 2 * k0 * k3, k0 ** 2 + k3 ** 2])
    scalar_null_is_tdiff_gauge = all(_sym_zero(x) for x in (H_sc3 * v_tdiff))
    H_sc2 = H_sc3[:2, :2]
    det_H_sc2 = sp.factor(H_sc2.det())
    scalar_zero_propagating_dofs = bool(
        _sym_zero(det_H_sc2 + (k0 ** 2 + k3 ** 2) ** 2)
        and _sym_zero(sp.diff(L_uni_k, h33) + h_tr * (k0 ** 2 + k3 ** 2))
        and _sym_zero(sp.diff(L_uni_k, h03) - 2 * h_tr * k0 * k3)
    )

    # Check 4: Linearized spherical exterior trace-free equations E^TF = 0 & radial Bianchi
    # From G_{mu nu} - (1/4) g_{mu nu} G = 8 pi G (T_{mu nu} - (1/4) g_{mu nu} T) with
    # nabla^mu G_{mu nu} = 0 and nabla^mu T_{mu nu} = 0 => d_nu (G - 8 pi G T) = 0.
    r = sp.Symbol("r", positive=True)
    Phi_r = sp.Function("Phi_r")(r)
    Psi_r = sp.Function("Psi_r")(r)
    th, ph = sp.symbols("th ph", real=True)
    eps = sp.Symbol("eps", real=True)
    g_sph = sp.diag(
        -(1 + 2 * eps * Phi_r),
        (1 - 2 * eps * Psi_r),
        (1 - 2 * eps * Psi_r) * r ** 2,
        (1 - 2 * eps * Psi_r) * r ** 2 * sp.sin(th) ** 2,
    )
    g_sph_inv = sp.diag(*[sp.series(1 / g_sph[i, i], eps, 0, 2).removeO() for i in range(4)])
    cs = [sp.Symbol("t_s"), r, th, ph]
    Gam = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for lam in range(4):
        for mu in range(4):
            for nu in range(4):
                s = sp.Integer(0)
                for sig in range(4):
                    s += sp.Rational(1, 2) * g_sph_inv[lam, sig] * (
                        sp.diff(g_sph[sig, mu], cs[nu])
                        + sp.diff(g_sph[sig, nu], cs[mu])
                        - sp.diff(g_sph[mu, nu], cs[sig])
                    )
                if s != 0:
                    Gam[lam][mu][nu] = sp.expand(sp.series(s, eps, 0, 2).removeO())
    Ric_s = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            s = sp.Integer(0)
            for lam in range(4):
                s += sp.diff(Gam[lam][mu][nu], cs[lam]) - sp.diff(Gam[lam][mu][lam], cs[nu])
                for sig in range(4):
                    s += Gam[lam][lam][sig] * Gam[sig][mu][nu] - Gam[lam][nu][sig] * Gam[sig][mu][lam]
            if s != 0:
                Ric_s[mu][nu] = sp.simplify(sp.series(s, eps, 0, 2).removeO())
    R_s = sp.simplify(sp.series(sum(g_sph_inv[m, m] * Ric_s[m][m] for m in range(4)), eps, 0, 2).removeO())
    G_diag = [
        sp.simplify(sp.series(Ric_s[m][m] - sp.Rational(1, 2) * g_sph[m, m] * R_s, eps, 0, 2).removeO()).coeff(eps, 1)
        for m in range(4)
    ]
    G_mix = [
        sp.simplify((-1 if m == 0 else (1 if m == 1 else (1 / r ** 2 if m == 2 else 1 / (r ** 2 * sp.sin(th) ** 2)))) * G_diag[m])
        for m in range(4)
    ]
    bianchi_radial_zero = _sym_zero(
        sp.diff(G_mix[1], r) + (sp.Integer(2) / r) * (G_mix[1] - G_mix[2])
    )
    G_tr = sp.simplify(sum(G_mix))
    E_TF_mix = [sp.simplify(G_mix[m] - sp.Rational(1, 4) * G_tr) for m in range(4)]

    GM, gam_p, lam_c, cP, cS = sp.symbols("GM gam_p lam_c cP cS", real=True)
    Phi_test = -GM / r + cP * lam_c * r ** 2
    Psi_test = -gam_p * GM / r + cS * lam_c * r ** 2
    E_TF_on_test = [sp.simplify(e_m.subs({Phi_r: Phi_test, Psi_r: Psi_test}).doit()) for e_m in E_TF_mix]
    sol_tf = sp.solve([sp.Eq(expr, 0) for expr in E_TF_on_test], [gam_p, cP])
    unimodular_locks_gamma_1_with_free_lambda = bool(
        isinstance(sol_tf, dict)
        and gam_p in sol_tf
        and cP in sol_tf
        and _sym_zero(sol_tf[gam_p] - 1)
        and _sym_zero(sol_tf[cP] + 2 * cS)
    )
    G_tr_on_sol = sp.simplify(
        G_tr.subs({Phi_r: Phi_test, Psi_r: Psi_test}).doit().subs(sol_tf)
    )
    unimodular_trace_gives_free_cc = bool(
        _sym_zero(G_tr_on_sol + 48 * cS * lam_c)
        and _sym_zero(G_tr_on_sol.subs(cS, sp.Rational(1, 12)) + 4 * lam_c)
    )

    return {
        "all_6_lorentz_modes_zero": all_6_lorentz_zero,
        "gw_healthy_luminal": gw_healthy_luminal,
        "gw_plus_speed_sq": float(gw_plus_speed_sq),
        "gw_cross_speed_sq": float(gw_cross_speed_sq),
        "block_decoupled_9x9": block_decoupled,
        "vec_rank_1_zero_dofs": bool(vecX_det_zero and vecY_det_zero and vec_rank_1),
        "scalar_rank_2": bool(sc3_det_zero and sc3_rank == 2),
        "scalar_null_is_tdiff_gauge": scalar_null_is_tdiff_gauge,
        "scalar_zero_propagating_dofs": scalar_zero_propagating_dofs,
        "unimodular_locks_gamma_1_with_free_lambda": unimodular_locks_gamma_1_with_free_lambda,
        "unimodular_trace_gives_free_cc": unimodular_trace_gives_free_cc,
        "bianchi_radial_zero": bianchi_radial_zero,
    }


def _chebyshev_diff_matrix(n: int, r_max: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Standard Chebyshev-Gauss-Lobatto nodes on [0, r_max] (ascending 0..r_max)
    with exact 1st and 2nd derivative matrices D1, D2 (100% deterministic, 0 RNG).
    """
    k = np.arange(n + 1, dtype=np.float64)
    x_desc = np.cos(math.pi * k / n)
    c = np.ones(n + 1, dtype=np.float64)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** k
    X = np.tile(x_desc, (n + 1, 1))
    dX = X.T - X
    D_x = np.outer(c, 1.0 / c) / (dX + np.eye(n + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    r = 0.5 * r_max * (1.0 - x_desc)
    scale = -2.0 / r_max
    D1 = scale * D_x
    D2 = D1 @ D1
    return r, D1, D2


def _gaussian_yukawa_potential_exact(r: float, sig: float, m: float) -> float:
    """
    Exact analytic radial Green's convolution for (nabla^2 - m^2) f = +rho_Gauss(r)
    with normalized Gaussian rho(r) = (2 pi sig^2)^{-3/2} exp(-r^2/(2 sig^2)):
      f(r) = -(1/(8 pi r)) exp(m^2 sig^2 / 2)
             * [ exp(-m r) erfc((m sig^2 - r)/(sqrt(2) sig))
               - exp(+m r) erfc((m sig^2 + r)/(sqrt(2) sig)) ]
    (reduces to -erf(r/(sqrt(2) sig)) / (4 pi r) at m = 0).
    """
    if m == 0.0:
        return -math.erf(r / (math.sqrt(2.0) * sig)) / (4.0 * math.pi * r)
    s2 = sig * sig
    s_root2 = math.sqrt(2.0) * sig
    pref = math.exp(0.5 * m * m * s2)
    term1 = math.exp(-m * r) * math.erfc((m * s2 - r) / s_root2)
    # Use erfcx for numerical stability of exp(+m r) * erfc((m sig^2 + r)/(sqrt(2) sig))
    z2 = (m * s2 + r) / s_root2
    # exp(m r) * erfc(z2) = exp(m r - z2^2) * erfcx(z2); note erfcx(z2) ~ 1/(sqrt(pi) z2)
    # At r=18, sig=1.5, m=0.4: z2 = (0.9+18)/2.1213 = 8.91 -> z2^2 = 79.4 >> m r = 7.2
    term2 = math.exp(m * r) * math.erfc(z2)
    return -(pref / (8.0 * math.pi * r)) * (term1 - term2)


def _solve_clump_bvp_cheb_and_fd(
    alpha_c: float,
    m_sc: float,
    kinetic_on: bool,
) -> Dict[str, Any]:
    """
    Solve the linearized static spherical TEGR + scalar/4-form system around a
    smooth normalized Gaussian mass clump rho(r) = M / (2 pi sig^2)^(3/2) exp(-r^2/(2 sig^2)),
    reporting BOTH exterior potential ratios AND exterior radial force ratios
    (via Chebyshev D1), cross-checked against a 2nd-order finite-difference solver.

    Scope for pure 4-form clump (kinetic_on=False): solves leading O(G rho) metric
    equations + exact algebraic contact shift delta_q(r) = -(beta_q/(q0 kap_q)) rho(r);
    the next-order induced local self-energy/pressure correction
    Delta_rho_2 = -beta_q^2 rho^2 / (2 kap_q q0^2) is computed and reported explicitly
    (strictly compact/Gaussian with zero 1/r tail).
    """
    R_max = P23C_R_MAX
    sig = P23C_SIGMA_SRC
    M = P23C_M_CLUMP
    G = P23C_G_NEWTON
    norm_rho = M / ((2.0 * math.pi * sig * sig) ** 1.5)
    c_sc = alpha_c * math.sqrt(8.0 * math.pi * G)

    def rho_fn(r_arr: np.ndarray) -> np.ndarray:
        return norm_rho * np.exp(-0.5 * (r_arr / sig) ** 2)

    r_c, D1, D2 = _chebyshev_diff_matrix(P23C_N_CHEB, R_max)
    n_c = len(r_c)

    def solve_helmholtz_cheb(rhs_vals: np.ndarray, mass: float) -> Tuple[np.ndarray, float]:
        A = np.zeros((n_c, n_c), dtype=np.float64)
        b = np.zeros(n_c, dtype=np.float64)
        A[0, :] = D1[0, :]
        b[0] = 0.0
        for i in range(1, n_c - 1):
            A[i, :] = D2[i, :] + (2.0 / r_c[i]) * D1[i, :]
            A[i, i] -= mass * mass
            b[i] = rhs_vals[i]
        A[-1, :] = R_max * D1[-1, :]
        A[-1, -1] += 1.0 + mass * R_max
        b[-1] = 0.0
        sol = np.linalg.solve(A, b)
        res_int = np.max(np.abs(
            (D2[1:-1, :] @ sol) + (2.0 / r_c[1:-1]) * (D1[1:-1, :] @ sol)
            - (mass ** 2) * sol[1:-1] - rhs_vals[1:-1]
        ))
        res_0 = abs(3.0 * float(D2[0, :] @ sol) - (mass ** 2) * sol[0] - rhs_vals[0])
        res_bc = abs(float(R_max * (D1[-1, :] @ sol) + (1.0 + mass * R_max) * sol[-1]))
        scale_rhs = max(1.0e-12, float(np.max(np.abs(rhs_vals))))
        return sol, float(max(res_int, res_0, res_bc) / scale_rhs)

    rho_c = rho_fn(r_c)
    Phi_g_c, res_phi_c = solve_helmholtz_cheb(4.0 * math.pi * G * rho_c, 0.0)
    Psi_g_c = Phi_g_c.copy()

    if kinetic_on:
        varphi_c, res_sc_c = solve_helmholtz_cheb(c_sc * rho_c, m_sc)
        shift_c = c_sc * varphi_c
        induced_O_rho2_mass_frac = 0.0
    else:
        q0_w = math.sqrt(P23B_Q_STAR ** 2 + 2.0 * (P23B_EPS_UV + P23B_P_BULK_H0) / P23B_KAPPA_Q)
        beta_q_w = P23C_BETA_Q_CLUMP
        delta_q_c = -(beta_q_w / (q0_w * P23B_KAPPA_Q)) * rho_c
        shift_c = (beta_q_w / q0_w) * delta_q_c
        res_sc_c = float(
            np.max(np.abs(P23B_KAPPA_Q * q0_w * delta_q_c + beta_q_w * rho_c))
            / max(1.0e-12, float(np.max(np.abs(rho_c))))
        )
        # Next-order induced contact self-energy fraction:
        # Delta_M_2 / M = -(beta_q^2 / (2 kap_q q0^2)) * int rho^2 d^3x / M
        #               = -(beta_q^2 M) / (2 kap_q q0^2 (4 pi sig^2)^(3/2))
        induced_O_rho2_mass_frac = float(
            -(beta_q_w ** 2) * M / (2.0 * P23B_KAPPA_Q * (q0_w ** 2) * ((4.0 * math.pi * sig * sig) ** 1.5))
        )

    # Independent 2nd-order finite-difference solver on uniform grid
    r_fd = np.linspace(0.0, R_max, P23C_N_FD)
    dr = r_fd[1] - r_fd[0]
    rho_fd = rho_fn(r_fd)

    def solve_helmholtz_fd(rhs_vals: np.ndarray, mass: float) -> np.ndarray:
        n_f = len(r_fd)
        A = np.zeros((n_f, n_f), dtype=np.float64)
        b = np.zeros(n_f, dtype=np.float64)
        A[0, 0] = -6.0 / (dr * dr) - mass * mass
        A[0, 1] = 6.0 / (dr * dr)
        b[0] = rhs_vals[0]
        for i in range(1, n_f - 1):
            ri = r_fd[i]
            A[i, i - 1] = (1.0 - dr / ri) / (dr * dr)
            A[i, i] = -2.0 / (dr * dr) - mass * mass
            A[i, i + 1] = (1.0 + dr / ri) / (dr * dr)
            b[i] = rhs_vals[i]
        A[-1, -3] = R_max / (2.0 * dr)
        A[-1, -2] = -2.0 * R_max / dr
        A[-1, -1] = 1.5 * R_max / dr + (1.0 + mass * R_max)
        b[-1] = 0.0
        return np.linalg.solve(A, b)

    Phi_g_fd = solve_helmholtz_fd(4.0 * math.pi * G * rho_fd, 0.0)
    if kinetic_on:
        varphi_fd = solve_helmholtz_fd(c_sc * rho_fd, m_sc)
        shift_fd = c_sc * varphi_fd
    else:
        q0_w = math.sqrt(P23B_Q_STAR ** 2 + 2.0 * (P23B_EPS_UV + P23B_P_BULK_H0) / P23B_KAPPA_Q)
        shift_fd = -((P23C_BETA_Q_CLUMP ** 2) / (P23B_KAPPA_Q * (q0_w ** 2))) * rho_fd

    Phi_phys_c = Phi_g_c + shift_c
    Psi_phys_c = Psi_g_c - shift_c
    dPhi_g_c = D1 @ Phi_g_c
    dPhi_phys_c = D1 @ Phi_phys_c

    idx_ext = int(np.argmin(np.abs(r_c - 18.0)))
    r_ext = float(r_c[idx_ext])
    Phi_phys_ext = float(Phi_phys_c[idx_ext])
    Psi_phys_ext = float(Psi_phys_c[idx_ext])
    G_eff_pot_over_G_ext = float(-r_ext * Phi_phys_ext / (G * M))
    force_ratio_ext = float(dPhi_phys_c[idx_ext] / dPhi_g_c[idx_ext])
    light_bend_over_GR_ext = float(-r_ext * (Phi_phys_ext + Psi_phys_ext) / (2.0 * G * M))
    gamma_PPN_ext = float(Psi_phys_ext / Phi_phys_ext)
    scalar_halo_ratio_ext = float(abs(shift_c[idx_ext]) / abs(Phi_g_c[idx_ext]))
    scalar_core_ratio = float(abs(shift_c[0]) / abs(Phi_g_c[0]))

    Phi_phys_fd_ext = float(np.interp(r_ext, r_fd, Phi_g_fd + shift_fd))
    cheb_vs_fd_rel_diff = abs(Phi_phys_fd_ext - Phi_phys_ext) / max(1.0e-15, abs(Phi_phys_ext))
    # Independent 2nd-order central FD exterior radial force comparison
    Phi_phys_fd = Phi_g_fd + shift_fd
    dPhi_phys_fd = np.gradient(Phi_phys_fd, dr, edge_order=2)
    dPhi_phys_fd_ext = float(np.interp(r_ext, r_fd, dPhi_phys_fd))
    cheb_vs_fd_force_rel_diff = abs(dPhi_phys_fd_ext - float(dPhi_phys_c[idx_ext])) / max(1.0e-15, abs(float(dPhi_phys_c[idx_ext])))

    return {
        "kinetic_on": bool(kinetic_on),
        "alpha_c": float(alpha_c),
        "m_sc": float(m_sc),
        "r_ext": r_ext,
        "G_eff_pot_over_G_ext": G_eff_pot_over_G_ext,
        "force_ratio_ext": force_ratio_ext,
        "light_bend_over_GR_ext": light_bend_over_GR_ext,
        "gamma_PPN_ext": gamma_PPN_ext,
        "scalar_halo_ratio_ext": scalar_halo_ratio_ext,
        "scalar_core_ratio": scalar_core_ratio,
        "induced_O_rho2_mass_frac": float(induced_O_rho2_mass_frac),
        "cheb_res_phi": float(res_phi_c),
        "cheb_res_scalar": float(res_sc_c),
        "cheb_vs_fd_rel_diff": float(cheb_vs_fd_rel_diff),
        "cheb_vs_fd_force_rel_diff": float(cheb_vs_fd_force_rel_diff),
    }


def _check_brans_dicke_and_eibi_q_sympy() -> Dict[str, Any]:
    """
    1. Derive exact conformal-scalar Brans-Dicke G_eff/G = 1+2a^2, gamma = (1-2a^2)/(1+2a^2),
       light conformal invariance = 1 directly from raw static tetrad.
    2. Derive raw 4-form algebraic clump response delta_q = -(beta_q/(q0 kap_q)) rho_m
       AND its exact second-order O(rho_m^2) on-shell energy & pressure correction
       Delta_rho_2 = Delta_p_2 = -beta_q^2 rho_m^2 / (2 kap_q q0^2).
    3. Derive raw 4x4 Palatini EiBI + 4-form q-vacuum equilibrium:
       - Exact nondegenerate real-branch existence domain D_EiBI > 0 (D_EiBI = 0, e.g.
         lam_E = 17 for these parameters, gives the degenerate real root q_0 = 0 with
         zero inverse compressibility chi_vac^{-1} = kappa_q q_0^2 = 0), verified by
         BOTH a passing nondegenerate real witness kap=-1, lam_E=2 -> D_EiBI=+15 > 0
         AND a must-fail counterexample witness kap=-1, lam_E=20 -> D_EiBI=-3 < 0
         proving arbitrary lam_E is NOT always real!
       - Full 4x4 matrix verification with general perfect-fluid excitations
         T_exc^{mu nu} = diag(rho_exc, p_exc, p_exc, p_exc) (p_exc = w rho_exc):
         proving ALL FOUR diagonal entries reduce identically to the Probe 21 lam_eff = 1
         branch diag(-(1+x), 1-w x, 1-w x, 1-w x) -> (0, 1, 1, 1) for dust and
         (0, 4/3, 4/3, 4/3) for radiation at x = 8 pi G kap rho_exc = -1, preserving
         Probe 21's kap < 0 finite-proper-time bounce for separately conserved matter
         on any real constant-q0 background!
    """
    # --- 1. Raw conformal-scalar Brans-Dicke derivation ---
    G, alpha_c, rho_m = sp.symbols("G alpha_c rho_m", positive=True)
    x = sp.Symbol("x", real=True)
    Phi_g = sp.Function("Phi_g")(x)
    Psi_g = sp.Function("Psi_g")(x)
    vp = sp.Function("vp")(x)
    c_sc = alpha_c * sp.sqrt(8 * sp.pi * G)
    T_bd_quad = _derive_static_tegr_quad_sympy(x, Phi_g, Psi_g)
    L_bd = (
        -T_bd_quad / (16 * sp.pi * G)
        - sp.Rational(1, 2) * sp.diff(vp, x) ** 2
        - rho_m * (Phi_g + c_sc * vp)
    )
    lP, lS, lv = sp.symbols("lP lS lv", real=True)
    subs_l = {sp.diff(Phi_g, x, 2): lP, sp.diff(Psi_g, x, 2): lS, sp.diff(vp, x, 2): lv}
    eqP = (sp.diff(sp.diff(L_bd, sp.diff(Phi_g, x)), x) - sp.diff(L_bd, Phi_g)).subs(subs_l)
    eqS = (sp.diff(sp.diff(L_bd, sp.diff(Psi_g, x)), x) - sp.diff(L_bd, Psi_g)).subs(subs_l)
    eqV = (sp.diff(sp.diff(L_bd, sp.diff(vp, x)), x) - sp.diff(L_bd, vp)).subs(subs_l)
    sol = sp.solve([eqP, eqS, eqV], [lP, lS, lv])
    lap_Phi_J = sp.simplify(sol[lP] + c_sc * sol[lv])
    lap_Psi_J = sp.simplify(sol[lS] - c_sc * sol[lv])
    G_eff_ratio = sp.simplify(lap_Phi_J / (4 * sp.pi * G * rho_m))
    gamma_bd = sp.simplify(lap_Psi_J / lap_Phi_J)
    light_sum_ratio = sp.simplify((lap_Phi_J + lap_Psi_J) / (8 * sp.pi * G * rho_m))

    bd_Geff_exact = _sym_zero(G_eff_ratio - (1 + 2 * alpha_c ** 2))
    bd_gamma_exact = _sym_zero(gamma_bd - (1 - 2 * alpha_c ** 2) / (1 + 2 * alpha_c ** 2))
    bd_light_conformal_exact = _sym_zero(light_sum_ratio - 1)

    # --- 2. Raw 4-form algebraic clump response + exact O(rho_m^2) induced stress ---
    eps_UV, kap_q, q_star, P_bH = sp.symbols("eps_UV kap_q q_star P_bH", positive=True)
    q0_bg, beta_q_s = sp.symbols("q0_bg beta_q_s", positive=True)
    dq_s = sp.Symbol("dq_s", real=True)
    mu0_bg = kap_q * (q0_bg - q_star)
    # Effective static energy density U_qm(dq) = eps(q0+dq) + (1 + beta_q dq/q0) rho_m - mu0 (q0+dq)
    U_qm = (
        eps_UV + sp.Rational(1, 2) * kap_q * (q0_bg + dq_s - q_star) ** 2
        + (1 + beta_q_s * dq_s / q0_bg) * rho_m
        - mu0_bg * (q0_bg + dq_s)
    )
    dq_sol = sp.solve(sp.Eq(sp.diff(U_qm, dq_s), 0), dq_s)[0]
    four_form_algebraic_contact_exact = _sym_zero(
        dq_sol + beta_q_s * rho_m / (q0_bg * kap_q)
    )
    # On-shell induced O(rho_m^2) energy density shift Delta_rho_2 = U_qm(dq_sol) - U_qm(0) - rho_m:
    U_qm_onshell = sp.expand(U_qm.subs(dq_s, dq_sol))
    U_qm_bg = sp.expand(U_qm.subs({dq_s: 0, rho_m: 0}))
    Delta_rho_2 = sp.simplify(U_qm_onshell - U_qm_bg - rho_m)
    # For conserved rest-particle number density n (rho_m = m n), thermodynamic pressure is
    # p_eff = n d(rho_eff)/dn - rho_eff = rho_m d(Delta_rho_2)/d(rho_m) - Delta_rho_2:
    Delta_p_2 = sp.simplify(rho_m * sp.diff(Delta_rho_2, rho_m) - Delta_rho_2)
    four_form_O_rho2_stress_exact = bool(
        _sym_zero(Delta_rho_2 + beta_q_s ** 2 * rho_m ** 2 / (2 * kap_q * q0_bg ** 2))
        and _sym_zero(Delta_p_2 + beta_q_s ** 2 * rho_m ** 2 / (2 * kap_q * q0_bg ** 2))
    )

    # --- 3. Raw 4x4 Palatini EiBI + 4-form q-vacuum real-branch domain & full 4x4 bounce ---
    kap = sp.Symbol("kap", real=True, nonzero=True)
    lam_E = sp.Symbol("lam_E", positive=True)
    c0 = sp.Symbol("c0", positive=True)
    rho_q = sp.Symbol("rho_q", real=True)
    eta_m = sp.diag(-1, 1, 1, 1)
    q_m = c0 * eta_m
    T_q_uu = -rho_q * eta_m  # T_q^{mu nu} = -rho_q g^{mu nu} = diag(+rho_q, -rho_q, -rho_q, -rho_q)
    sqrt_mg = sp.sqrt(-eta_m.det())
    sqrt_mq = sp.sqrt(-q_m.det())

    E_eibi = sp.simplify(
        sqrt_mq * q_m.inv() - (lam_E * sqrt_mg * eta_m.inv() - 8 * sp.pi * G * kap * sqrt_mg * T_q_uu)
    )
    E_mink = E_eibi.subs(c0, 1)
    rho_q_sols = [sp.solve(sp.Eq(E_mink[i, i], 0), rho_q)[0] for i in range(4)]
    all_4_agree = all(_sym_zero(s - rho_q_sols[0]) for s in rho_q_sols)
    rho_q_req = sp.simplify(rho_q_sols[0])
    eibi_rho_req_exact = _sym_zero(rho_q_req + (lam_E - 1) / (8 * sp.pi * G * kap))

    # Exact nondegenerate real-branch discriminant D_EiBI = q0^2 > 0 from eps(q) + P_bH - q eps'(q) = rho_q_req
    # (D_EiBI = 0 gives the degenerate real root q0 = 0 with zero inverse compressibility chi_vac^{-1} = kappa_q q0^2 = 0):
    q_s, Q2_sym = sp.symbols("q_s Q2_sym", real=True)
    eps_c = eps_UV + sp.Rational(1, 2) * kap_q * (q_s - q_star) ** 2
    eq_q_eibi_exp = sp.expand(eps_c + P_bH - q_s * sp.diff(eps_c, q_s) - rho_q_req)
    D_eibi_expr = sp.simplify(sp.solve(sp.Eq(eq_q_eibi_exp.subs(q_s ** 2, Q2_sym), 0), Q2_sym)[0])
    D_eibi_expected = q_star ** 2 + 2 * (eps_UV + P_bH + (lam_E - 1) / (8 * sp.pi * G * kap)) / kap_q
    eibi_real_branch_domain_exact = _sym_zero(D_eibi_expr - D_eibi_expected)

    # Paired passing (nondegenerate real, D_EiBI > 0) vs MUST-FAIL (no real branch, D_EiBI < 0) EiBI witnesses (8*pi*G = 1):
    # Base parameters: kap = -1, q_star = 1, kap_q = 2, eps_UV = 12, P_bH = 3 => nondegenerate real domain lam_E < 17
    # (lam_E = 17 is the degenerate real boundary D_EiBI = 0, q0 = 0 with zero inverse compressibility)!
    G_unit = 1 / (8 * sp.pi)
    D_witness_real = float(D_eibi_expr.subs({
        G: G_unit, kap: -1, lam_E: 2, q_star: 1, kap_q: 2, eps_UV: 12, P_bH: 3
    }))  # +15.0 > 0 -> real q0 = sqrt(15)
    D_witness_no_real = float(D_eibi_expr.subs({
        G: G_unit, kap: -1, lam_E: 20, q_star: 1, kap_q: 2, eps_UV: 12, P_bH: 3
    }))  # -3.0 < 0 -> NO real q0!

    # Full 4x4 matrix verification with separately conserved perfect-fluid excitation
    # T_exc^{mu nu} = diag(rho_exc, p_exc, p_exc, p_exc), p_exc = w_eos * rho_exc:
    rho_exc = sp.Symbol("rho_exc", positive=True)
    w_eos = sp.Symbol("w_eos", real=True)
    p_exc = w_eos * rho_exc
    T_exc_uu = sp.diag(rho_exc, p_exc, p_exc, p_exc)
    # Full 4x4 EiBI RHS matrix M_rhs = lam_E * eta^{-1} - 8 pi G kap * (T_q_uu(rho_q_req) + T_exc_uu)
    M_rhs_full = sp.simplify(
        lam_E * eta_m.inv() - 8 * sp.pi * G * kap * (T_q_uu.subs(rho_q, rho_q_req) + T_exc_uu)
    )
    x_eibi = 8 * sp.pi * G * kap * rho_exc
    M_lam1_target = sp.diag(-(1 + x_eibi), 1 - w_eos * x_eibi, 1 - w_eos * x_eibi, 1 - w_eos * x_eibi)
    eibi_full_4x4_lam1_reduction = all(
        _sym_zero(M_rhs_full[i, j] - M_lam1_target[i, j]) for i in range(4) for j in range(4)
    )
    # Verify exact bounce matrix at x_eibi = -1 for dust (w=0 -> diag(0,1,1,1)) & rad (w=1/3 -> diag(0,4/3,4/3,4/3)):
    M_at_bounce = M_rhs_full.subs(rho_exc, -1 / (8 * sp.pi * G * kap))
    eibi_bounce_dust_and_rad_exact = bool(
        all(_sym_zero(M_at_bounce.subs(w_eos, 0)[i, i] - (0 if i == 0 else 1)) for i in range(4))
        and all(_sym_zero(M_at_bounce.subs(w_eos, sp.Rational(1, 3))[i, i] - (0 if i == 0 else sp.Rational(4, 3))) for i in range(4))
    )

    return {
        "bd_Geff_exact": bd_Geff_exact,
        "bd_gamma_exact": bd_gamma_exact,
        "bd_light_conformal_exact": bd_light_conformal_exact,
        "four_form_algebraic_contact_exact": four_form_algebraic_contact_exact,
        "four_form_O_rho2_stress_exact": four_form_O_rho2_stress_exact,
        "eibi_all_4_components_agree": all_4_agree,
        "eibi_rho_req_exact": eibi_rho_req_exact,
        "eibi_real_branch_domain_exact": eibi_real_branch_domain_exact,
        "eibi_D_witness_real": D_witness_real,
        "eibi_D_witness_no_real_branch": D_witness_no_real,
        "eibi_full_4x4_lam1_reduction_exact": eibi_full_4x4_lam1_reduction,
        "eibi_bounce_dust_and_rad_exact": eibi_bounce_dust_and_rad_exact,
    }


def run_p23c() -> Dict[str, Any]:
    """
    Execute all 3 cross-sector anti-violation checks:
      1. 16-component Unimodular TEGR Hessian + radial Bianchi + exterior gamma_PPN = 1.
      2. Localized spherical Gaussian clump BVP (potential + force ratios): pure 4-form
         algebraic contact vs. massless & Yukawa kinetic conformal scalar controls.
      3. Raw Brans-Dicke, O(rho^2) contact stress, & Palatini EiBI real-branch domain +
         full 4x4 dust/radiation bounce preservation.
    """
    uni16 = _check_unimodular_tegr_16comp_sympy()
    bd_eibi = _check_brans_dicke_and_eibi_q_sympy()

    bvp_4form = _solve_clump_bvp_cheb_and_fd(P23C_ALPHA_C, 0.0, kinetic_on=False)
    bvp_kin_massless = _solve_clump_bvp_cheb_and_fd(P23C_ALPHA_C, P23C_M_SCALAR_LIGHT, kinetic_on=True)
    bvp_kin_yukawa = _solve_clump_bvp_cheb_and_fd(P23C_ALPHA_C, P23C_M_SCALAR_YUKAWA, kinetic_on=True)

    Geff_bd_pred = 1.0 + 2.0 * (P23C_ALPHA_C ** 2)
    gamma_bd_pred = (1.0 - 2.0 * (P23C_ALPHA_C ** 2)) / (1.0 + 2.0 * (P23C_ALPHA_C ** 2))
    cassini_sigma = 2.3e-5
    cassini_violation_sigma = abs(bvp_kin_massless["gamma_PPN_ext"] - 1.0) / cassini_sigma

    # Independent analytic Gaussian-Yukawa exterior halo & central core ratios
    r_ext = bvp_kin_yukawa["r_ext"]
    phi_g_exact = 4.0 * math.pi * P23C_G_NEWTON * P23C_M_CLUMP * _gaussian_yukawa_potential_exact(r_ext, P23C_SIGMA_SRC, 0.0)
    shift_yuk_exact = (8.0 * math.pi * P23C_G_NEWTON * (P23C_ALPHA_C ** 2)) * P23C_M_CLUMP * _gaussian_yukawa_potential_exact(r_ext, P23C_SIGMA_SRC, P23C_M_SCALAR_YUKAWA)
    yukawa_halo_analytic = abs(shift_yuk_exact) / abs(phi_g_exact)
    f0_0 = math.sqrt(2.0 / math.pi) / P23C_SIGMA_SRC
    f0_m = f0_0 - P23C_M_SCALAR_YUKAWA * math.exp(0.5 * (P23C_M_SCALAR_YUKAWA * P23C_SIGMA_SRC) ** 2) * math.erfc(P23C_M_SCALAR_YUKAWA * P23C_SIGMA_SRC / math.sqrt(2.0))
    yukawa_core_analytic = (2.0 * (P23C_ALPHA_C ** 2)) * (f0_m / f0_0)

    passed = bool(
        all(uni16[k] for k in [
            "all_6_lorentz_modes_zero",
            "gw_healthy_luminal",
            "block_decoupled_9x9",
            "vec_rank_1_zero_dofs",
            "scalar_rank_2",
            "scalar_null_is_tdiff_gauge",
            "scalar_zero_propagating_dofs",
            "unimodular_locks_gamma_1_with_free_lambda",
            "unimodular_trace_gives_free_cc",
            "bianchi_radial_zero",
        ])
        and all(bd_eibi[k] for k in [
            "bd_Geff_exact",
            "bd_gamma_exact",
            "bd_light_conformal_exact",
            "four_form_algebraic_contact_exact",
            "four_form_O_rho2_stress_exact",
            "eibi_all_4_components_agree",
            "eibi_rho_req_exact",
            "eibi_real_branch_domain_exact",
            "eibi_full_4x4_lam1_reduction_exact",
            "eibi_bounce_dust_and_rad_exact",
        ])
        and bd_eibi["eibi_D_witness_real"] > 0.0
        and bd_eibi["eibi_D_witness_no_real_branch"] < 0.0
        # Pure 4-form clump BVP
        and 0.0 <= bvp_4form["cheb_res_phi"] < 1.0e-9
        and 0.0 <= bvp_4form["cheb_res_scalar"] < 1.0e-14
        and 0.0 <= bvp_4form["cheb_vs_fd_rel_diff"] < 1.0e-4
        and 0.0 <= bvp_4form["cheb_vs_fd_force_rel_diff"] < 1.0e-4
        and bvp_4form["scalar_core_ratio"] > 0.5
        and bvp_4form["scalar_halo_ratio_ext"] < 1.0e-20
        and abs(bvp_4form["gamma_PPN_ext"] - 1.0) < 1.0e-12
        and abs(bvp_4form["G_eff_pot_over_G_ext"] - 1.0) < 1.0e-12
        and abs(bvp_4form["force_ratio_ext"] - 1.0) < 1.0e-12
        # MUST-FAIL massless kinetic scalar
        and 0.0 <= bvp_kin_massless["cheb_res_phi"] < 1.0e-9
        and 0.0 <= bvp_kin_massless["cheb_res_scalar"] < 1.0e-9
        and 0.0 <= bvp_kin_massless["cheb_vs_fd_rel_diff"] < 1.0e-4
        and 0.0 <= bvp_kin_massless["cheb_vs_fd_force_rel_diff"] < 1.0e-4
        and abs(bvp_kin_massless["G_eff_pot_over_G_ext"] - Geff_bd_pred) < 1.0e-8
        and abs(bvp_kin_massless["force_ratio_ext"] - Geff_bd_pred) < 1.0e-8
        and abs(bvp_kin_massless["gamma_PPN_ext"] - gamma_bd_pred) < 1.0e-8
        and abs(bvp_kin_massless["light_bend_over_GR_ext"] - 1.0) < 1.0e-8
        and cassini_violation_sigma > 9000.0
        # Screened Yukawa kinetic scalar (tight match to exact Gaussian-Yukawa core, halo & source-free exterior force;
        # Gaussian tail at r=18=12*sigma contributes O(1e-32) to force!)
        and 0.0 <= bvp_kin_yukawa["cheb_res_phi"] < 1.0e-9
        and 0.0 <= bvp_kin_yukawa["cheb_res_scalar"] < 1.0e-9
        and 0.0 <= bvp_kin_yukawa["cheb_vs_fd_rel_diff"] < 1.0e-4
        and 0.0 <= bvp_kin_yukawa["cheb_vs_fd_force_rel_diff"] < 1.0e-4
        and abs(bvp_kin_yukawa["scalar_core_ratio"] - yukawa_core_analytic) / yukawa_core_analytic < 1.0e-5
        and abs(bvp_kin_yukawa["scalar_halo_ratio_ext"] - yukawa_halo_analytic) / yukawa_halo_analytic < 1.0e-5
        and abs(bvp_kin_yukawa["force_ratio_ext"] - (1.0 + (1.0 + P23C_M_SCALAR_YUKAWA * r_ext) * yukawa_halo_analytic)) < 1.0e-6
    )

    return {
        "module": "P23C",
        "passed": passed,
        "unimodular_16comp": uni16,
        "brans_dicke_and_eibi_sympy": bd_eibi,
        "clump_bvp": {
            "pure_4form_q": bvp_4form,
            "kinetic_massless_mustfail": bvp_kin_massless,
            "kinetic_yukawa_screened": bvp_kin_yukawa,
        },
        "bd_analytic_Geff_over_G": float(Geff_bd_pred),
        "bd_analytic_gamma_PPN": float(gamma_bd_pred),
        "yukawa_analytic_core_ratio": float(yukawa_core_analytic),
        "yukawa_analytic_halo_ratio_ext": float(yukawa_halo_analytic),
        "kinetic_massless_cassini_sigma": float(cassini_violation_sigma),
    }


# =============================================================================
# STRICT INDEPENDENT VALIDATOR & DETERMINISTIC RECORD FORMATTER
# =============================================================================

def validate_results(p23a: Dict[str, Any], p23b: Dict[str, Any], p23c: Dict[str, Any]) -> bool:
    """
    Offline schema + physical-invariant validator (O(1) time; full trajectory &
    underdamped-oscillator phase certification comes from deterministic reproduction
    of the script itself):
      - Enforces exact key sets at EVERY nesting level (0 missing/renamed/surplus keys).
      - Checks finite real / bool / exact-string types on EVERY leaf (0 NaN, 0 OverflowError).
      - Recomputes every derived constant, witness consistency, Friedmann endpoint,
        reverse-triangle-inequality RK4 residual floor, log-space radiation conservation,
        exact Raychaudhuri + variation-of-parameters H_end & Cauchy-Schwarz ln(a) bounds,
        exact analytic radiation+AdS turnaround window, exact analytical grain relaxation,
        un-retuned UV relaxation, exact Gaussian & Gaussian-Yukawa clump potentials & forces,
        and strict open-interval bounds.
    """
    try:
        if not (isinstance(p23a, dict) and isinstance(p23b, dict) and isinstance(p23c, dict)):
            return False

        # ===================== 1. VALIDATE P23A =====================
        req_a_keys = {
            "module", "passed",
            "flrw_tegr_T_eq_6H2", "flrw_tegr_R_eq_minusT_plusB",
            "sandwich_rho_matches_Ueff", "sandwich_eos_w_eq_minus1",
            "sandwich_radion_tadpole_exact",
            "casimir_bulk_pressure_amplification_exact", "casimir_radion_stiffness_positive",
            "weinberg_slope_sandwich", "relax_fraction_identity_exact",
            "tegr_poisson_phi_exact", "tegr_poisson_psi_exact", "radion_helmholtz_exact",
            "alpha_w_rad_formula_exact", "alpha_rad_AB_formula_exact",
            "dV_EW_GeV4", "max_relax_frac_at_1e6_dH_cond",
            "kh_H0sq_min_light_radion_over_MPl2_for_p22",
            "dH_over_H0_10TeV_brane", "ew_relax_frac_10TeV_brane",
            "m_rad_quad_O1_est_GeV_at_MPl", "range_quad_O1_est_m_at_MPl",
            "alpha_rad_p22_sp1_sp2_at_MPl",
            "four_form_pi_A_is_minus_eps_prime", "four_form_H_decoupled_from_q_and_Vh",
            "gibbs_duhem_rho_exact", "gibbs_duhem_eos_w_eq_minus1",
            "q0_exact_formula", "uv_and_bulk_pressure_cancellation_exact",
            "weinberg_slope_4form_fixed_mu",
            "witness_q0", "witness_mu0", "witness_rho_bare",
            "witness_rho_cancelled", "witness_chi_vac_inv",
        }
        if set(p23a.keys()) != req_a_keys or p23a["module"] != "P23A":
            return False

        a_bool_keys = [
            "passed", "flrw_tegr_T_eq_6H2", "flrw_tegr_R_eq_minusT_plusB",
            "sandwich_rho_matches_Ueff", "sandwich_eos_w_eq_minus1",
            "sandwich_radion_tadpole_exact",
            "casimir_bulk_pressure_amplification_exact", "casimir_radion_stiffness_positive",
            "relax_fraction_identity_exact",
            "tegr_poisson_phi_exact", "tegr_poisson_psi_exact", "radion_helmholtz_exact",
            "alpha_w_rad_formula_exact", "alpha_rad_AB_formula_exact",
            "four_form_pi_A_is_minus_eps_prime", "four_form_H_decoupled_from_q_and_Vh",
            "gibbs_duhem_rho_exact", "gibbs_duhem_eos_w_eq_minus1",
            "q0_exact_formula", "uv_and_bulk_pressure_cancellation_exact",
        ]
        if not all(_is_bool(p23a[k]) and p23a[k] is True for k in a_bool_keys):
            return False

        M_Pl = 2.435e18
        dV_exp = 0.125 * (125.1 ** 2) * (246.22 ** 2)
        dH_TeV_exp = dV_exp / (1.0e4 ** 4)
        kh_exp = 2.0 * 3.0764 / 1.0e-16
        m_rad_exp = math.sqrt(dV_exp) / M_Pl
        rng_exp = 1.973269804e-16 / m_rad_exp
        alpha_o1_exp = 2.0 * 4.3831 * 2.9772
        q0_exp = math.sqrt(P23B_Q_STAR ** 2 + 2.0 * (P23B_EPS_UV + P23B_P_BULK_H0) / P23B_KAPPA_Q)
        mu0_exp = P23B_KAPPA_Q * (q0_exp - P23B_Q_STAR)
        rho_bare_exp = P23B_EPS_UV + 0.5 * P23B_KAPPA_Q * (q0_exp - P23B_Q_STAR) ** 2 + P23B_P_BULK_H0
        chi_inv_exp = P23B_KAPPA_Q * (q0_exp ** 2)

        a_exact_checks = [
            ("weinberg_slope_sandwich", 1.0, 1.0e-12),
            ("weinberg_slope_4form_fixed_mu", 1.0, 1.0e-12),
            ("dV_EW_GeV4", dV_exp, 1.0e-12 * dV_exp),
            ("max_relax_frac_at_1e6_dH_cond", 5.0e-7, 1.0e-15),
            ("kh_H0sq_min_light_radion_over_MPl2_for_p22", kh_exp, 1.0e-12 * kh_exp),
            ("dH_over_H0_10TeV_brane", dH_TeV_exp, 1.0e-12 * dH_TeV_exp),
            ("ew_relax_frac_10TeV_brane", 0.5 * dH_TeV_exp, 1.0e-12 * 0.5 * dH_TeV_exp),
            ("m_rad_quad_O1_est_GeV_at_MPl", m_rad_exp, 1.0e-12 * m_rad_exp),
            ("range_quad_O1_est_m_at_MPl", rng_exp, 1.0e-12 * rng_exp),
            ("alpha_rad_p22_sp1_sp2_at_MPl", alpha_o1_exp, 1.0e-12 * alpha_o1_exp),
            ("witness_q0", q0_exp, 1.0e-12),
            ("witness_mu0", mu0_exp, 1.0e-12),
            ("witness_rho_bare", rho_bare_exp, 1.0e-12),
            ("witness_chi_vac_inv", chi_inv_exp, 1.0e-12),
        ]
        for k, exp_v, tol in a_exact_checks:
            if not _is_finite_real(p23a[k]) or abs(p23a[k] - exp_v) >= tol:
                return False
        # Strict < 1e-13 AND exact binary64 consistency with witness_rho_bare - witness_mu0 * witness_q0!
        if not _is_finite_real(p23a["witness_rho_cancelled"]):
            return False
        if not (abs(p23a["witness_rho_cancelled"]) < 1.0e-13):
            return False
        wit_diff = (p23a["witness_rho_bare"] - p23a["witness_mu0"] * p23a["witness_q0"]) - p23a["witness_rho_cancelled"]
        if not (_is_finite_real(wit_diff) and abs(wit_diff) < 1.0e-14):
            return False

        # ===================== 2. VALIDATE P23B =====================
        req_b_keys = {
            "module", "passed", "H_bare_dS_analytic", "rho_bare_bg",
            "V_init_EW", "delta_V_EW", "q0_pre", "mu0_pre", "mu0_true_vac",
            "mu0_uv_shifted_true", "open_mu_pert_q_resid", "open_mu_pert_q_analytic_err",
            "relax_hot_mu_final_err", "relax_unretuned_mu_final_err",
            "cases", "slopes", "transition_completed_frac",
            "uni_vs_4form_t_diff", "uni_vs_4form_rhovac_diff",
            "max_friedmann_resid_dop853_all", "max_friedmann_resid_rk4_all",
            "max_dop853_vs_rk4_rel_diff_all", "global_sequestering",
        }
        if set(p23b.keys()) != req_b_keys or p23b["module"] != "P23B":
            return False
        if not (_is_bool(p23b["passed"]) and p23b["passed"] is True):
            return False

        cases = p23b["cases"]
        slopes = p23b["slopes"]
        fracs = p23b["transition_completed_frac"]
        kp = p23b["global_sequestering"]
        if not (isinstance(cases, dict) and isinstance(slopes, dict)
                and isinstance(fracs, dict) and isinstance(kp, dict)):
            return False

        req_kp_keys = {
            "kp_two_epoch_trace_identity_exact",
            "kp_blind_to_rad_exact",
            "kp_dust_quarter_exact",
            "kp_two_epoch_uv_drops_out",
            "kp_two_epoch_post_residual_exact",
        }
        if set(kp.keys()) != req_kp_keys:
            return False
        if not all(_is_bool(kp[k]) and kp[k] is True for k in req_kp_keys):
            return False

        V_init_e = _higgs_V(P23B_PHI0)
        q0_pre_e, mu0_pre_e = _solve_q0_equilibrium(V_init_e)
        _, mu0_true_vac_e = _solve_q0_equilibrium(0.0)
        _, mu0_shifted_true_e = _solve_q0_equilibrium(P23B_UV_SHIFT)
        rho_bare_e = _eps_q_val(q0_pre_e) + P23B_P_BULK_H0
        H_dS_e = math.sqrt(rho_bare_e / 3.0)

        for bk, exp_v, tol in [
            ("V_init_EW", V_init_e, 1.0e-15),
            ("delta_V_EW", P23B_DELTA_V_EW, 1.0e-15),
            ("q0_pre", q0_pre_e, 1.0e-12),
            ("mu0_pre", mu0_pre_e, 1.0e-12),
            ("mu0_true_vac", mu0_true_vac_e, 1.0e-12),
            ("mu0_uv_shifted_true", mu0_shifted_true_e, 1.0e-12),
            ("rho_bare_bg", rho_bare_e, 1.0e-12),
            ("H_bare_dS_analytic", H_dS_e, 1.0e-12),
        ]:
            if not (_is_finite_real(p23b[bk]) and abs(p23b[bk] - exp_v) < tol):
                return False

        case_specs = {
            "bare_frozen": ("bare_frozen", P23B_RHO_R0_HOT, 0.0, 0.0, True),
            "closed_4form": ("closed_4form", P23B_RHO_R0_HOT, 0.0, 0.0, True),
            "unimodular_tegr": ("unimodular_tegr", P23B_RHO_R0_HOT, 0.0, 0.0, True),
            "open_fixed_mu": ("open_fixed_mu", P23B_RHO_R0_HOT, 0.0, 0.0, True),
            "open_fixed_mu_perturbed": ("open_fixed_mu", P23B_RHO_R0_HOT, 0.0, P23B_DQ_PERT, True),
            "open_pressure_relax_hot": ("open_pressure_relax", P23B_RHO_R0_HOT, 0.0, 0.0, True),
            "open_pressure_relax_cold": ("open_pressure_relax", P23B_RHO_R0_COLD, 0.0, 0.0, True),
            "unimodular_tegr_uv_shifted": ("unimodular_tegr", P23B_RHO_R0_HOT, P23B_UV_SHIFT, 0.0, True),
            "open_pressure_relax_uv_unretuned": ("open_pressure_relax", P23B_RHO_R0_HOT, P23B_UV_SHIFT, 0.0, False),
        }
        if set(cases.keys()) != set(case_specs.keys()):
            return False

        req_case_keys = {
            "mode", "sol_success", "rho_r0", "extra_V_shift", "q_init_offset",
            "retune_aux_for_shift", "hit_turnaround", "t_end", "ln_a_end",
            "H_init", "H_end", "phi_end", "phidot_end", "aux_init", "aux_end",
            "rho_r_end", "min_rho_r", "rho_vac_init", "rho_vac_end", "q_decel_end",
            "max_friedmann_resid_dop853", "max_friedmann_resid_rk4",
            "dop853_vs_rk4_rel_diff",
        }
        for ck, (exp_mode, exp_rr0, exp_sh, exp_dq, exp_retune) in case_specs.items():
            c = cases[ck]
            if not isinstance(c, dict) or set(c.keys()) != req_case_keys:
                return False
            if c["mode"] != exp_mode:
                return False
            if not (_is_bool(c["sol_success"]) and c["sol_success"] is True):
                return False
            if not (_is_bool(c["retune_aux_for_shift"]) and c["retune_aux_for_shift"] is exp_retune):
                return False
            if not _is_bool(c["hit_turnaround"]):
                return False
            for fk in [
                "rho_r0", "extra_V_shift", "q_init_offset", "t_end", "ln_a_end",
                "H_init", "H_end", "phi_end", "phidot_end", "aux_init", "aux_end",
                "rho_r_end", "min_rho_r", "rho_vac_init", "rho_vac_end",
                "max_friedmann_resid_dop853", "max_friedmann_resid_rk4",
                "dop853_vs_rk4_rel_diff",
            ]:
                if not _is_finite_real(c[fk]):
                    return False
            if not (abs(c["rho_r0"] - exp_rr0) < 1.0e-14):
                return False
            if not (abs(c["extra_V_shift"] - exp_sh) < 1.0e-14):
                return False
            if not (abs(c["q_init_offset"] - exp_dq) < 1.0e-14):
                return False
            # Positive ODE error bounds (non-trivial integrations cannot report negative or bogus zero RK4/diff errors!)
            if not (0.0 <= c["max_friedmann_resid_dop853"] < 1.0e-11):
                return False
            if not (0.0 < c["max_friedmann_resid_rk4"] < 1.0e-9):
                return False
            if not (0.0 < c["dop853_vs_rk4_rel_diff"] < 1.0e-8):
                return False
            # Physical branch & bounded magnitudes (prevents float overflow to inf/NaN!)
            if not (0.0 < c["phi_end"] < 10.0 and abs(c["phidot_end"]) < 1.0e6 and abs(c["rho_r_end"]) < 1.0e6):
                return False
            if not (c["ln_a_end"] > 0.0 and c["t_end"] > 0.0):
                return False
            if not (c["min_rho_r"] <= c["rho_r0"] + 1.0e-15 and c["min_rho_r"] <= c["rho_r_end"] + 1.0e-15):
                return False
            # Exact initial aux0, rho_vac_init, and H_init from raw model equations (tight 1e-14 cuts!)
            V_i_c = V_init_e + exp_sh
            if exp_mode == "bare_frozen":
                exp_aux0 = 0.0
                exp_rv0 = rho_bare_e + V_i_c
            elif exp_mode == "closed_4form":
                exp_aux0 = mu0_pre_e
                exp_rv0 = 0.0
            elif exp_mode == "unimodular_tegr":
                exp_aux0 = rho_bare_e + V_i_c
                exp_rv0 = 0.0
            elif exp_mode == "open_fixed_mu":
                exp_aux0 = q0_pre_e + exp_dq
                exp_rv0 = 0.5 * P23B_KAPPA_Q * (exp_dq ** 2)
            elif exp_mode == "open_pressure_relax":
                exp_aux0 = mu0_pre_e
                exp_rv0 = exp_sh if (not exp_retune) else 0.0
            else:
                return False
            exp_H_init = math.sqrt((exp_rv0 + exp_rr0) / 3.0)
            if not (abs(c["aux_init"] - exp_aux0) < 1.0e-14):
                return False
            if not (abs(c["rho_vac_init"] - exp_rv0) < 1.0e-14):
                return False
            if not (abs(c["H_init"] - exp_H_init) < 1.0e-12):
                return False
            # Exact positive-q branch and endpoint rho_vac_end recomputation (plus exact d(rho_tot)/d(aux) for RK4 floor)
            V_end_c = _higgs_V(c["phi_end"]) + exp_sh
            if exp_mode == "bare_frozen":
                if not (abs(c["aux_end"]) < 1.0e-15):
                    return False
                rv_end_recomp = rho_bare_e + V_end_c
                d_aux_g = 0.0
            elif exp_mode == "closed_4form":
                if not (abs(c["aux_end"] - c["aux_init"]) < 1.0e-14):
                    return False
                q_e = P23B_Q_STAR + c["aux_end"] / P23B_KAPPA_Q
                if not (q_e > P23B_Q_STAR):
                    return False
                rv_end_recomp = _eps_q_val(q_e) + P23B_P_BULK_H0 + V_end_c - c["aux_end"] * q_e
                d_aux_g = abs(q_e)
            elif exp_mode == "unimodular_tegr":
                if not (abs(c["aux_end"] - c["aux_init"]) < 1.0e-14):
                    return False
                rv_end_recomp = rho_bare_e + V_end_c - c["aux_end"]
                d_aux_g = 1.0
            elif exp_mode == "open_fixed_mu":
                q_e = c["aux_end"]
                if not (q_e > P23B_Q_STAR):
                    return False
                rv_end_recomp = _eps_q_val(q_e) + P23B_P_BULK_H0 + V_end_c - mu0_pre_e * q_e
                d_aux_g = abs(_eps_q_prime(q_e) - mu0_pre_e)
            elif exp_mode == "open_pressure_relax":
                q_e = P23B_Q_STAR + c["aux_end"] / P23B_KAPPA_Q
                # Positive-q equilibrium branch requires mu > 0 (q > q_star = 1)
                if not (c["aux_end"] > 0.0 and q_e > P23B_Q_STAR):
                    return False
                rv_end_recomp = _eps_q_val(q_e) + P23B_P_BULK_H0 + V_end_c - c["aux_end"] * q_e
                d_aux_g = abs(q_e)
            else:
                return False
            if not (_is_finite_real(rv_end_recomp) and abs(c["rho_vac_end"] - rv_end_recomp) < 1.0e-11):
                return False
            # Overflow-safe Friedmann constraint at t_end AND consistency with reported DOP853 & RK4 residuals!
            rt_end = c["rho_vac_end"] + 0.5 * (c["phidot_end"] ** 2) + c["rho_r_end"]
            pt_end = -c["rho_vac_end"] + 0.5 * (c["phidot_end"] ** 2) + (c["rho_r_end"] / 3.0)
            if not (_is_finite_real(rt_end) and _is_finite_real(pt_end)):
                return False
            fried_end = abs(3.0 * (c["H_end"] ** 2) - rt_end) / max(1.0, abs(rt_end))
            if not (_is_finite_real(fried_end) and fried_end < 1.0e-10):
                return False
            if not (c["max_friedmann_resid_dop853"] >= fried_end - 1.0e-15):
                return False
            # Reverse-triangle-inequality RK4 residual floor from endpoint Friedmann residual & DOP853-RK4 rel diff
            norm_y_end = math.sqrt(
                c["ln_a_end"] ** 2 + c["H_end"] ** 2 + c["phi_end"] ** 2
                + c["phidot_end"] ** 2 + c["rho_r_end"] ** 2 + c["aux_end"] ** 2
            )
            delta_rk = c["dop853_vs_rk4_rel_diff"] * max(1.0, norm_y_end)
            grad_g_norm = math.sqrt(
                (6.0 * c["H_end"]) ** 2 + (_higgs_dV(c["phi_end"]) ** 2)
                + (c["phidot_end"] ** 2) + 1.0 + (d_aux_g ** 2)
            )
            delta_f_max = 2.0 * (grad_g_norm + 1.0) * delta_rk / max(1.0, abs(rt_end)) + 1.0e-15
            if not (_is_finite_real(delta_f_max) and c["max_friedmann_resid_rk4"] >= fried_end - delta_f_max):
                return False
            # Exact log-space radiation conservation: d(a^4 rho_r)/dt = a^4 (Gamma_phi phidot^2 + Q_bulk) >= 0
            # holds identically on all 6 modes with Q_bulk >= 0 (every mode except open_pressure_relax).
            if exp_mode != "open_pressure_relax":
                if not (
                    c["rho_r_end"] > 0.0
                    and 4.0 * c["ln_a_end"] + math.log(c["rho_r_end"]) >= math.log(c["rho_r0"]) - 1.0e-11
                ):
                    return False
            # Raychaudhuri monotonicity theorem: dot(H) = -(1/2)(phidot^2 + 4/3 rho_r) <= 0 whenever rho_r >= 0!
            # Guarantees 0 <= H_end <= H_init AND H_end * t_end <= ln_a_end <= H_init * t_end on all non-cold cases!
            if ck != "open_pressure_relax_cold":
                if not (c["H_end"] <= c["H_init"] + 1.0e-12):
                    return False
                if not (c["H_end"] * c["t_end"] - 1.0e-10 <= c["ln_a_end"] <= c["H_init"] * c["t_end"] + 1.0e-10):
                    return False
            else:
                if not (0.0 < c["ln_a_end"] <= c["H_init"] * c["t_end"] + 0.1):
                    return False
            # Exact dot(H) <= -2 H^2 bound on the 4 zero-initial-rho_vac non-relaxing controls:
            if ck in ("closed_4form", "unimodular_tegr", "unimodular_tegr_uv_shifted", "open_fixed_mu"):
                if not (c["ln_a_end"] <= 0.5 * math.log(1.0 + 2.0 * c["H_init"] * c["t_end"]) + 1.0e-10):
                    return False
            # Exact ODE bounds for positive-radiation open_pressure_relax (hot & unretuned +5 UV):
            # 1. Variation of parameters + integration by parts gives rho_vac(t) <= P(t) >= 0 with
            #    int_0^{t_end} P(t) dt <= J = rho_vac(0)/Gamma_bulk + V_init/(2 Gamma_phi);
            #    d(-1/H)/dt = dot(H)/H^2 <= -2 + (2/3) P(t)/H_end^2 then forces
            #    (2 t_end + 1/H_init) H_end^2 - H_end - (2/3) J <= 0.
            # 2. Exact identity int_0^{t_end} rho_vac dt = (Y(0) - Y(t_end))/Gamma_bulk (Y = rho_vac - V_higgs)
            #    plus Cauchy-Schwarz ln(a_end)^2 <= t_end int H^2 dt forces
            #    ln(a_end)^2 <= (t_end / 2) * (H_init - H_end + (2/3) (Y(0) - Y(t_end)) / Gamma_bulk).
            if ck in ("open_pressure_relax_hot", "open_pressure_relax_uv_unretuned"):
                J_vac_int = (c["rho_vac_init"] / P23B_GAMMA_BULK) + (V_init_e / (2.0 * P23B_GAMMA_PHI))
                if not (
                    (2.0 * c["t_end"] + 1.0 / c["H_init"]) * (c["H_end"] ** 2)
                    - c["H_end"] - (2.0 / 3.0) * J_vac_int <= 1.0e-10
                ):
                    return False
                Y_init_c = c["rho_vac_init"] - V_init_e
                Y_end_c = c["rho_vac_end"] - _higgs_V(c["phi_end"])
                lna_sq_cap = 0.5 * c["t_end"] * (
                    c["H_init"] - c["H_end"] + (2.0 / 3.0) * (Y_init_c - Y_end_c) / P23B_GAMMA_BULK
                )
                if not (lna_sq_cap > 0.0 and (c["ln_a_end"] ** 2) <= lna_sq_cap + 1.0e-10):
                    return False
            # Turnaround vs continuing endpoint contract & overflow-safe q_decel_end recomputation
            if c["hit_turnaround"]:
                if c["q_decel_end"] is not None:
                    return False
                if not (1.0 < c["t_end"] < P23B_T_MAX and abs(c["H_end"]) < 1.0e-12):
                    return False
            else:
                if not (abs(c["t_end"] - P23B_T_MAX) < 1.0e-12 and c["H_end"] > 0.0):
                    return False
                if not (_is_finite_real(c["q_decel_end"]) and rt_end > 1.0e-12):
                    return False
                qd_recomp = 0.5 * (rt_end + 3.0 * pt_end) / rt_end
                if not (_is_finite_real(qd_recomp) and abs(c["q_decel_end"] - qd_recomp) < 1.0e-10):
                    return False

        # Strict aggregate residuals (strictly positive & strictly below producer bounds)
        max_f_dop = max(cases[ck]["max_friedmann_resid_dop853"] for ck in case_specs)
        max_f_rk4 = max(cases[ck]["max_friedmann_resid_rk4"] for ck in case_specs)
        max_rk_diff = max(cases[ck]["dop853_vs_rk4_rel_diff"] for ck in case_specs)
        for ak, aval, upper in [
            ("max_friedmann_resid_dop853_all", max_f_dop, 1.0e-11),
            ("max_friedmann_resid_rk4_all", max_f_rk4, 1.0e-9),
            ("max_dop853_vs_rk4_rel_diff_all", max_rk_diff, 1.0e-8),
        ]:
            if not (_is_finite_real(p23b[ak]) and 0.0 < p23b[ak] < upper and abs(p23b[ak] - aval) < 1.0e-15):
                return False

        # Exact active grain-relaxation verification on open_fixed_mu_perturbed (and anti-fabrication timing!)
        c_omp = cases["open_fixed_mu_perturbed"]
        c_om = cases["open_fixed_mu"]
        q_pert_res_e = abs(c_omp["aux_end"] - q0_pre_e)
        q_pert_an_err_e = abs(
            (c_omp["aux_end"] - q0_pre_e)
            - P23B_DQ_PERT * math.exp(-P23B_KAPPA_Q * P23B_GAMMA_BULK * c_omp["t_end"])
        )
        if not (_is_finite_real(p23b["open_mu_pert_q_resid"]) and 0.0 <= p23b["open_mu_pert_q_resid"] < 1.0e-9 and abs(p23b["open_mu_pert_q_resid"] - q_pert_res_e) < 1.0e-14):
            return False
        if not (_is_finite_real(p23b["open_mu_pert_q_analytic_err"]) and 0.0 <= p23b["open_mu_pert_q_analytic_err"] < 1.0e-12 and abs(p23b["open_mu_pert_q_analytic_err"] - q_pert_an_err_e) < 1.0e-14):
            return False
        # Equilibrium open_fixed_mu matches closed_4form identically; perturbed (+0.09 excess) delays turnaround slightly!
        if not (abs(c_om["t_end"] - cases["closed_4form"]["t_end"]) < 1.0e-10):
            return False
        if not (1.0e-4 < (c_omp["t_end"] - c_om["t_end"]) < 0.05 and abs(c_omp["ln_a_end"] - c_om["ln_a_end"]) < 0.05):
            return False

        # Exact mu relaxation verification on BOTH hot & un-retuned +5 UV runs
        mu_hot_err_e = abs(cases["open_pressure_relax_hot"]["aux_end"] - mu0_true_vac_e)
        mu_unret_err_e = abs(cases["open_pressure_relax_uv_unretuned"]["aux_end"] - mu0_shifted_true_e)
        if not (_is_finite_real(p23b["relax_hot_mu_final_err"]) and 0.0 <= p23b["relax_hot_mu_final_err"] < 1.0e-8 and abs(p23b["relax_hot_mu_final_err"] - mu_hot_err_e) < 1.0e-14):
            return False
        if not (_is_finite_real(p23b["relax_unretuned_mu_final_err"]) and 0.0 <= p23b["relax_unretuned_mu_final_err"] < 1.0e-8 and abs(p23b["relax_unretuned_mu_final_err"] - mu_unret_err_e) < 1.0e-14):
            return False
        # Un-retuned +5 UV run MUST show strictly larger early-time expansion & reheated radiation than unshifted hot run!
        c_hot = cases["open_pressure_relax_hot"]
        c_unret = cases["open_pressure_relax_uv_unretuned"]
        if not (c_unret["ln_a_end"] > c_hot["ln_a_end"] + 0.20 and c_unret["H_end"] > c_hot["H_end"] + 5.0e-4 and c_unret["rho_r_end"] > c_hot["rho_r_end"] + 1.0e-4):
            return False

        # Transition completion fractions
        req_frac_keys = {
            "closed_4form", "unimodular_tegr", "open_fixed_mu",
            "open_fixed_mu_perturbed", "open_pressure_relax_hot",
            "open_pressure_relax_uv_unretuned",
        }
        if set(fracs.keys()) != req_frac_keys:
            return False
        dV_act_map: Dict[str, float] = {}
        for fk_case, min_frac in [
            ("closed_4form", 0.97),
            ("unimodular_tegr", 0.97),
            ("open_fixed_mu", 0.97),
            ("open_fixed_mu_perturbed", 0.97),
            ("open_pressure_relax_hot", 0.999999),
            ("open_pressure_relax_uv_unretuned", 0.999999),
        ]:
            dV_act = V_init_e - _higgs_V(cases[fk_case]["phi_end"])
            if not (_is_finite_real(dV_act) and dV_act > 0.0):
                return False
            frac_recomp = dV_act / V_init_e
            if not (_is_finite_real(fracs[fk_case]) and abs(fracs[fk_case] - frac_recomp) < 1.0e-12 and frac_recomp > min_frac):
                return False
            dV_act_map[fk_case] = dV_act

        # Exact slopes / endpoint deficits / secant slopes
        req_slope_keys = {
            "dyn_closed_4form",
            "dyn_unimodular_tegr",
            "dyn_open_fixed_mu",
            "endpoint_deficit_open_fixed_mu_perturbed",
            "secant_slope_open_fixed_mu_perturbed",
            "dyn_open_pressure_relax_hot",
            "endpoint_deficit_open_pressure_relax_uv_unretuned",
            "secant_slope_open_pressure_relax_uv_unretuned",
            "static_unimodular_tegr_fixed_H0",
            "endpoint_diff_over_dUV_relax_unretuned",
        }
        if set(slopes.keys()) != req_slope_keys:
            return False
        secant_pert_recomp = -(c_omp["rho_vac_end"] - c_omp["rho_vac_init"]) / dV_act_map["open_fixed_mu_perturbed"]
        secant_unret_recomp = -(c_unret["rho_vac_end"] - c_unret["rho_vac_init"]) / dV_act_map["open_pressure_relax_uv_unretuned"]
        slope_checks = [
            ("dyn_closed_4form", -cases["closed_4form"]["rho_vac_end"] / dV_act_map["closed_4form"], 1.0, 1.0e-12),
            ("dyn_unimodular_tegr", -cases["unimodular_tegr"]["rho_vac_end"] / dV_act_map["unimodular_tegr"], 1.0, 1.0e-12),
            ("dyn_open_fixed_mu", -c_om["rho_vac_end"] / dV_act_map["open_fixed_mu"], 1.0, 1.0e-12),
            ("endpoint_deficit_open_fixed_mu_perturbed", -c_omp["rho_vac_end"] / dV_act_map["open_fixed_mu_perturbed"], 1.0, 1.0e-9),
            ("dyn_open_pressure_relax_hot", -c_hot["rho_vac_end"] / dV_act_map["open_pressure_relax_hot"], 0.0, 1.0e-8),
            ("endpoint_deficit_open_pressure_relax_uv_unretuned", -c_unret["rho_vac_end"] / dV_act_map["open_pressure_relax_uv_unretuned"], 0.0, 1.0e-8),
            ("static_unimodular_tegr_fixed_H0", (cases["unimodular_tegr_uv_shifted"]["rho_vac_end"] - cases["unimodular_tegr"]["rho_vac_end"]) / P23B_UV_SHIFT, 0.0, 1.0e-12),
            ("endpoint_diff_over_dUV_relax_unretuned", (c_unret["rho_vac_end"] - c_hot["rho_vac_end"]) / P23B_UV_SHIFT, 0.0, 1.0e-9),
        ]
        for sk, recomp, target, tol in slope_checks:
            if not (_is_finite_real(slopes[sk]) and _is_finite_real(recomp) and abs(slopes[sk] - recomp) < 1.0e-14 and abs(recomp - target) < tol):
                return False
        if not (_is_finite_real(slopes["secant_slope_open_fixed_mu_perturbed"]) and abs(slopes["secant_slope_open_fixed_mu_perturbed"] - secant_pert_recomp) < 1.0e-14 and secant_pert_recomp > 1.15):
            return False
        if not (_is_finite_real(slopes["secant_slope_open_pressure_relax_uv_unretuned"]) and abs(slopes["secant_slope_open_pressure_relax_uv_unretuned"] - secant_unret_recomp) < 1.0e-14 and secant_unret_recomp > 9.0):
            return False

        # Specific physical outcome checks per case
        c_b = cases["bare_frozen"]
        if c_b["hit_turnaround"] or not (abs(c_b["H_end"] - H_dS_e) / H_dS_e < 1.0e-6):
            return False
        if not (abs(c_b["q_decel_end"] + 1.0) < 1.0e-6 and abs(c_b["phi_end"] - P23B_V_EW) < 1.0e-4 and c_b["ln_a_end"] > 30.0):
            return False
        # Overdamped Higgs roll on bare_frozen (3 H_end + Gamma_phi > 2 m_H = 2 sqrt(2 lam) v): monotonic approach from below
        if not (c_b["phi_end"] < P23B_V_EW and c_b["phidot_end"] > 0.0):
            return False
        if not (c_b["min_rho_r"] > 0.0 and c_b["rho_r_end"] > 0.0):
            return False
        # Exact analytic instantaneous-drop radiation+AdS turnaround lower bound + tight turnaround window
        # (binds closed_4form and via t_end consistency ties all 5 turnaround controls against clock substitution):
        t_turn_rad_lb = math.sqrt(3.0 / (4.0 * V_init_e)) * math.acos(math.sqrt(V_init_e / P23B_RHO_R0_HOT))
        if not (t_turn_rad_lb < cases["closed_4form"]["t_end"] < t_turn_rad_lb + 0.50):
            return False
        for ck_turn in ["closed_4form", "unimodular_tegr", "open_fixed_mu", "open_fixed_mu_perturbed", "unimodular_tegr_uv_shifted"]:
            if not (cases[ck_turn]["hit_turnaround"] and cases[ck_turn]["min_rho_r"] > 0.0):
                return False
        t_diff_recomp = abs(cases["unimodular_tegr"]["t_end"] - cases["closed_4form"]["t_end"])
        rv_diff_recomp = abs(cases["unimodular_tegr"]["rho_vac_end"] - cases["closed_4form"]["rho_vac_end"])
        if not (_is_finite_real(p23b["uni_vs_4form_t_diff"]) and 0.0 <= p23b["uni_vs_4form_t_diff"] < 1.0e-10 and abs(p23b["uni_vs_4form_t_diff"] - t_diff_recomp) < 1.0e-14):
            return False
        if not (_is_finite_real(p23b["uni_vs_4form_rhovac_diff"]) and 0.0 <= p23b["uni_vs_4form_rhovac_diff"] < 1.0e-12 and abs(p23b["uni_vs_4form_rhovac_diff"] - rv_diff_recomp) < 1.0e-14):
            return False
        if not (abs(cases["unimodular_tegr_uv_shifted"]["t_end"] - cases["unimodular_tegr"]["t_end"]) < 1.0e-10):
            return False
        for ok_key in ["open_pressure_relax_hot", "open_pressure_relax_uv_unretuned"]:
            if cases[ok_key]["hit_turnaround"] or not (cases[ok_key]["min_rho_r"] > 0.0 and cases[ok_key]["rho_r_end"] > 0.0):
                return False
            if not (abs(cases[ok_key]["q_decel_end"] - 1.0) < 1.0e-5):
                return False
        c_cold = cases["open_pressure_relax_cold"]
        if not (c_cold["hit_turnaround"] and (-V_init_e < c_cold["min_rho_r"] < -0.05) and c_cold["rho_r_end"] < 0.0 and c_cold["rho_vac_end"] < 0.0):
            return False

        # ===================== 3. VALIDATE P23C =====================
        req_c_keys = {
            "module", "passed", "unimodular_16comp", "brans_dicke_and_eibi_sympy",
            "clump_bvp", "bd_analytic_Geff_over_G", "bd_analytic_gamma_PPN",
            "yukawa_analytic_core_ratio", "yukawa_analytic_halo_ratio_ext",
            "kinetic_massless_cassini_sigma",
        }
        if set(p23c.keys()) != req_c_keys or p23c["module"] != "P23C":
            return False
        if not (_is_bool(p23c["passed"]) and p23c["passed"] is True):
            return False

        uni16 = p23c["unimodular_16comp"]
        bd_eibi = p23c["brans_dicke_and_eibi_sympy"]
        cbvp = p23c["clump_bvp"]
        if not (isinstance(uni16, dict) and isinstance(bd_eibi, dict) and isinstance(cbvp, dict)):
            return False

        req_uni16_keys = {
            "all_6_lorentz_modes_zero", "gw_healthy_luminal",
            "gw_plus_speed_sq", "gw_cross_speed_sq",
            "block_decoupled_9x9", "vec_rank_1_zero_dofs",
            "scalar_rank_2", "scalar_null_is_tdiff_gauge", "scalar_zero_propagating_dofs",
            "unimodular_locks_gamma_1_with_free_lambda", "unimodular_trace_gives_free_cc",
            "bianchi_radial_zero",
        }
        if set(uni16.keys()) != req_uni16_keys:
            return False
        for k in req_uni16_keys - {"gw_plus_speed_sq", "gw_cross_speed_sq"}:
            if not (_is_bool(uni16[k]) and uni16[k] is True):
                return False
        for gk in ["gw_plus_speed_sq", "gw_cross_speed_sq"]:
            if not (_is_finite_real(uni16[gk]) and abs(uni16[gk] - 1.0) < 1.0e-15):
                return False

        req_bdeibi_keys = {
            "bd_Geff_exact", "bd_gamma_exact", "bd_light_conformal_exact",
            "four_form_algebraic_contact_exact", "four_form_O_rho2_stress_exact",
            "eibi_all_4_components_agree", "eibi_rho_req_exact",
            "eibi_real_branch_domain_exact", "eibi_D_witness_real",
            "eibi_D_witness_no_real_branch", "eibi_full_4x4_lam1_reduction_exact",
            "eibi_bounce_dust_and_rad_exact",
        }
        if set(bd_eibi.keys()) != req_bdeibi_keys:
            return False
        for k in req_bdeibi_keys - {"eibi_D_witness_real", "eibi_D_witness_no_real_branch"}:
            if not (_is_bool(bd_eibi[k]) and bd_eibi[k] is True):
                return False
        if not (_is_finite_real(bd_eibi["eibi_D_witness_real"]) and abs(bd_eibi["eibi_D_witness_real"] - 15.0) < 1.0e-12):
            return False
        if not (_is_finite_real(bd_eibi["eibi_D_witness_no_real_branch"]) and abs(bd_eibi["eibi_D_witness_no_real_branch"] - (-3.0)) < 1.0e-12):
            return False

        r_cheb_nodes, _, _ = _chebyshev_diff_matrix(P23C_N_CHEB, P23C_R_MAX)
        r_ext_exp = float(r_cheb_nodes[int(np.argmin(np.abs(r_cheb_nodes - 18.0)))])

        Geff_e = 1.0 + 2.0 * (P23C_ALPHA_C ** 2)
        gam_e = (1.0 - 2.0 * (P23C_ALPHA_C ** 2)) / (1.0 + 2.0 * (P23C_ALPHA_C ** 2))
        phi_g_ext_an = 4.0 * math.pi * P23C_G_NEWTON * P23C_M_CLUMP * _gaussian_yukawa_potential_exact(r_ext_exp, P23C_SIGMA_SRC, 0.0)
        shift_yuk_an = (8.0 * math.pi * P23C_G_NEWTON * (P23C_ALPHA_C ** 2)) * P23C_M_CLUMP * _gaussian_yukawa_potential_exact(r_ext_exp, P23C_SIGMA_SRC, P23C_M_SCALAR_YUKAWA)
        yuk_halo_an = abs(shift_yuk_an) / abs(phi_g_ext_an)
        f0_0_an = math.sqrt(2.0 / math.pi) / P23C_SIGMA_SRC
        f0_m_an = f0_0_an - P23C_M_SCALAR_YUKAWA * math.exp(0.5 * (P23C_M_SCALAR_YUKAWA * P23C_SIGMA_SRC) ** 2) * math.erfc(P23C_M_SCALAR_YUKAWA * P23C_SIGMA_SRC / math.sqrt(2.0))
        yuk_core_an = (2.0 * (P23C_ALPHA_C ** 2)) * (f0_m_an / f0_0_an)

        for ck, exp_v, tol in [
            ("bd_analytic_Geff_over_G", Geff_e, 1.0e-15),
            ("bd_analytic_gamma_PPN", gam_e, 1.0e-15),
            ("yukawa_analytic_core_ratio", yuk_core_an, 1.0e-12),
            ("yukawa_analytic_halo_ratio_ext", yuk_halo_an, 1.0e-12),
        ]:
            if not (_is_finite_real(p23c[ck]) and abs(p23c[ck] - exp_v) < tol):
                return False

        clump_specs = {
            "pure_4form_q": (False, P23C_ALPHA_C, 0.0),
            "kinetic_massless_mustfail": (True, P23C_ALPHA_C, P23C_M_SCALAR_LIGHT),
            "kinetic_yukawa_screened": (True, P23C_ALPHA_C, P23C_M_SCALAR_YUKAWA),
        }
        if set(cbvp.keys()) != set(clump_specs.keys()):
            return False

        req_clump_keys = {
            "kinetic_on", "alpha_c", "m_sc", "r_ext",
            "G_eff_pot_over_G_ext", "force_ratio_ext", "light_bend_over_GR_ext",
            "gamma_PPN_ext", "scalar_halo_ratio_ext", "scalar_core_ratio",
            "induced_O_rho2_mass_frac", "cheb_res_phi", "cheb_res_scalar",
            "cheb_vs_fd_rel_diff", "cheb_vs_fd_force_rel_diff",
        }
        for cname, (exp_kin, exp_ac, exp_msc) in clump_specs.items():
            bd = cbvp[cname]
            if not isinstance(bd, dict) or set(bd.keys()) != req_clump_keys:
                return False
            if not (_is_bool(bd["kinetic_on"]) and bd["kinetic_on"] is exp_kin):
                return False
            for fk in req_clump_keys - {"kinetic_on"}:
                if not _is_finite_real(bd[fk]):
                    return False
            if not (abs(bd["alpha_c"] - exp_ac) < 1.0e-15 and abs(bd["m_sc"] - exp_msc) < 1.0e-15):
                return False
            if not (abs(bd["r_ext"] - r_ext_exp) < 1.0e-14):
                return False
            if not (0.0 <= bd["cheb_res_phi"] < 1.0e-9):
                return False
            if not (0.0 <= bd["cheb_res_scalar"] < 1.0e-9):
                return False
            if not (0.0 <= bd["cheb_vs_fd_rel_diff"] < 1.0e-4):
                return False
            if not (0.0 <= bd["cheb_vs_fd_force_rel_diff"] < 1.0e-4):
                return False
            if not (bd["scalar_core_ratio"] > 0.0 and bd["scalar_halo_ratio_ext"] >= 0.0):
                return False
            lb_recomp = 0.5 * bd["G_eff_pot_over_G_ext"] * (1.0 + bd["gamma_PPN_ext"])
            if not (_is_finite_real(lb_recomp) and abs(bd["light_bend_over_GR_ext"] - lb_recomp) < 1.0e-12):
                return False

        norm_rho_e = P23C_M_CLUMP / ((2.0 * math.pi * (P23C_SIGMA_SRC ** 2)) ** 1.5)
        phi_g_0_an = -P23C_G_NEWTON * P23C_M_CLUMP * math.sqrt(2.0 / math.pi) / P23C_SIGMA_SRC
        b4 = cbvp["pure_4form_q"]
        bm = cbvp["kinetic_massless_mustfail"]
        by = cbvp["kinetic_yukawa_screened"]

        # 1. Pure 4-form clump
        core_4f_an = ((P23C_BETA_Q_CLUMP ** 2 / chi_inv_exp) * norm_rho_e) / abs(phi_g_0_an)
        halo_4f_an = ((P23C_BETA_Q_CLUMP ** 2 / chi_inv_exp) * norm_rho_e * math.exp(-0.5 * (r_ext_exp / P23C_SIGMA_SRC) ** 2)) / abs(phi_g_ext_an)
        m2_frac_an = -(P23C_BETA_Q_CLUMP ** 2) * P23C_M_CLUMP / (2.0 * chi_inv_exp * ((4.0 * math.pi * (P23C_SIGMA_SRC ** 2)) ** 1.5))
        if not (0.0 <= b4["cheb_res_scalar"] < 1.0e-14):
            return False
        if not (abs(b4["scalar_core_ratio"] - core_4f_an) / core_4f_an < 1.0e-4):
            return False
        if not (abs(b4["scalar_halo_ratio_ext"] - halo_4f_an) / halo_4f_an < 1.0e-4):
            return False
        if not (abs(b4["induced_O_rho2_mass_frac"] - m2_frac_an) < 1.0e-12):
            return False
        if not (abs(b4["gamma_PPN_ext"] - 1.0) < 1.0e-12 and abs(b4["G_eff_pot_over_G_ext"] - 1.0) < 1.0e-12 and abs(b4["force_ratio_ext"] - 1.0) < 1.0e-12):
            return False

        # 2. Massless kinetic conformal scalar (MUST-FAIL Brans-Dicke)
        if not (abs(bm["induced_O_rho2_mass_frac"]) < 1.0e-15):
            return False
        if not (abs(bm["scalar_core_ratio"] - 2.0 * (P23C_ALPHA_C ** 2)) < 1.0e-8):
            return False
        if not (abs(bm["scalar_halo_ratio_ext"] - 2.0 * (P23C_ALPHA_C ** 2)) < 1.0e-8):
            return False
        if not (abs(bm["G_eff_pot_over_G_ext"] - Geff_e) < 1.0e-8 and abs(bm["force_ratio_ext"] - Geff_e) < 1.0e-8):
            return False
        if not (abs(bm["gamma_PPN_ext"] - gam_e) < 1.0e-8 and abs(bm["light_bend_over_GR_ext"] - 1.0) < 1.0e-8):
            return False
        cas_recomp = abs(bm["gamma_PPN_ext"] - 1.0) / 2.3e-5
        if not (_is_finite_real(p23c["kinetic_massless_cassini_sigma"]) and abs(p23c["kinetic_massless_cassini_sigma"] - cas_recomp) < 1.0e-8 and cas_recomp > 9000.0):
            return False

        # 3. Screened Yukawa kinetic scalar (tight exact analytic core, halo, potential, slip & force!)
        if not (abs(by["induced_O_rho2_mass_frac"]) < 1.0e-15):
            return False
        if not (abs(by["scalar_core_ratio"] - yuk_core_an) / yuk_core_an < 1.0e-5):
            return False
        if not (abs(by["scalar_halo_ratio_ext"] - yuk_halo_an) / yuk_halo_an < 1.0e-5):
            return False
        if not (abs(by["G_eff_pot_over_G_ext"] - (1.0 + yuk_halo_an)) < 1.0e-7):
            return False
        gam_yuk_an = (1.0 - yuk_halo_an) / (1.0 + yuk_halo_an)
        if not (abs(by["gamma_PPN_ext"] - gam_yuk_an) < 1.0e-7):
            return False
        if not (abs(by["light_bend_over_GR_ext"] - 1.0) < 1.0e-7):
            return False
        force_yuk_an = 1.0 + (1.0 + P23C_M_SCALAR_YUKAWA * r_ext_exp) * yuk_halo_an
        if not (abs(by["force_ratio_ext"] - force_yuk_an) < 1.0e-6):
            return False

        return True
    except Exception:
        return False


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    """Validate complete serialized Probe 23 record including exact SHA-256."""
    if not isinstance(record, dict):
        return False
    req_top = {
        "probe_version",
        "script_sha256",
        "elapsed_seconds",
        "all_modules_executed_ok",
        "n_passed",
        "n_total",
        "run_valid",
        "modules",
    }
    if set(record.keys()) != req_top:
        return False
    if record["probe_version"] != PROBE_VERSION:
        return False
    if record["script_sha256"] != compute_script_sha256():
        return False
    if not _is_finite_real(record["elapsed_seconds"]) or float(record["elapsed_seconds"]) <= 0.0:
        return False
    if not (_is_bool(record["all_modules_executed_ok"]) and record["all_modules_executed_ok"] is True):
        return False
    if not (_is_int(record["n_passed"]) and _is_int(record["n_total"])):
        return False
    if record["n_total"] != 3 or record["n_passed"] != 3:
        return False
    if not (_is_bool(record["run_valid"]) and record["run_valid"] is True):
        return False
    mods = record.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P23A", "P23B", "P23C"}:
        return False
    return validate_results(mods["P23A"], mods["P23B"], mods["P23C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    """Deterministic human-readable stdout report reconstructed strictly from record."""
    a = record["modules"]["P23A"]
    b = record["modules"]["P23B"]
    c = record["modules"]["P23C"]
    bc = b["cases"]
    bs = b["slopes"]
    cb = c["clump_bvp"]
    be = c["brans_dicke_and_eibi_sympy"]

    lines: List[str] = [
        "=== PROBE 23: RESTING-MEDIUM WEIGHT, CC BALANCE & RIGID-SLAB COLLISION ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | "
        f"passed={record['n_passed']}/{record['n_total']} | "
        f"all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "",
        f"[P23A] PASS={a['passed']} | TEGR FLRW T=6H^2={a['flrw_tegr_T_eq_6H2']} "
        f"R=-T+B={a['flrw_tegr_R_eq_minusT_plusB']}",
        f"  Sandwich kill: rho=U_eff={a['sandwich_rho_matches_Ueff']} "
        f"w=-1={a['sandwich_eos_w_eq_minus1']} tadpole={a['sandwich_radion_tadpole_exact']} "
        f"bulk_amp={a['casimir_bulk_pressure_amplification_exact']} "
        f"Weinberg_slope={a['weinberg_slope_sandwich']:.6f} "
        f"relax_id={a['relax_fraction_identity_exact']}",
        f"  Rigid-slab collision: dV_EW={a['dV_EW_GeV4']:.4e} GeV^4 | "
        f"cond_1e-6_dH_max_relax={a['max_relax_frac_at_1e6_dH_cond']:.2e} | "
        f"10TeV_dH/H0={a['dH_over_H0_10TeV_brane']:.3e} "
        f"relax={a['ew_relax_frac_10TeV_brane']:.3e}",
        f"  quad_O(1)_est_at_MPl -> m_rad={a['m_rad_quad_O1_est_GeV_at_MPl']:.3e} GeV "
        f"range={a['range_quad_O1_est_m_at_MPl']*100.0:.2f} cm "
        f"alpha_p22={a['alpha_rad_p22_sp1_sp2_at_MPl']:.2f} | "
        f"light_rad_KH_H0sq_min/MPl^2={a['kh_H0sq_min_light_radion_over_MPl2_for_p22']:.3e}",
        f"  4-Form q-theory (dynamical H): H_decoupled={a['four_form_H_decoupled_from_q_and_Vh']} "
        f"Gibbs-Duhem={a['gibbs_duhem_rho_exact']} "
        f"UV+Pbulk_cancel={a['uv_and_bulk_pressure_cancellation_exact']} "
        f"fixed_mu_slope={a['weinberg_slope_4form_fixed_mu']:.6f} | "
        f"witness q0={a['witness_q0']:.6f} bare={a['witness_rho_bare']:.4f} "
        f"cancelled={a['witness_rho_cancelled']:.2e}",
        "",
        f"[P23B] PASS={b['passed']} | max_Friedmann_DOP853={b['max_friedmann_resid_dop853_all']:.2e} "
        f"RK4={b['max_friedmann_resid_rk4_all']:.2e} "
        f"DOP_vs_RK4={b['max_dop853_vs_rk4_rel_diff_all']:.2e}",
        f"  Bare frozen (MUST-FAIL): turnaround={bc['bare_frozen']['hit_turnaround']} "
        f"H_end={bc['bare_frozen']['H_end']:.6f} (dS={b['H_bare_dS_analytic']:.6f}) "
        f"q_dec={bc['bare_frozen']['q_decel_end']:.6f}",
        f"  Closed 4-form (MUST-FAIL): turnaround={bc['closed_4form']['hit_turnaround']} "
        f"t_turn={bc['closed_4form']['t_end']:.6f} "
        f"dyn_slope={bs['dyn_closed_4form']:.6f}",
        f"  Unimodular TEGR: static_fixed_H0_slope={bs['static_unimodular_tegr_fixed_H0']:.2e} | "
        f"dyn_turn={bc['unimodular_tegr']['hit_turnaround']} "
        f"t_turn={bc['unimodular_tegr']['t_end']:.6f} "
        f"dyn_slope={bs['dyn_unimodular_tegr']:.6f} "
        f"(vs_4form dt={b['uni_vs_4form_t_diff']:.2e})",
        f"  Open fixed-mu (MUST-FAIL): t_turn={bc['open_fixed_mu']['t_end']:.6f} "
        f"dyn_slope={bs['dyn_open_fixed_mu']:.6f} | "
        f"pert(dq0=+0.30, rv0={bc['open_fixed_mu_perturbed']['rho_vac_init']:.2f}): "
        f"q_resid={b['open_mu_pert_q_resid']:.2e} t_turn={bc['open_fixed_mu_perturbed']['t_end']:.6f} "
        f"secant={bs['secant_slope_open_fixed_mu_perturbed']:.6f} "
        f"end_def={bs['endpoint_deficit_open_fixed_mu_perturbed']:.6f}",
        f"  Open pressure-relax HOT (PASS): turnaround={bc['open_pressure_relax_hot']['hit_turnaround']} "
        f"min_rho_r={bc['open_pressure_relax_hot']['min_rho_r']:.6f} "
        f"dyn_slope={bs['dyn_open_pressure_relax_hot']:.2e} "
        f"q_dec={bc['open_pressure_relax_hot']['q_decel_end']:.6f}",
        f"  Open pressure-relax UN-RETUNED +5 UV (PASS): rv0={bc['open_pressure_relax_uv_unretuned']['rho_vac_init']:.2f} "
        f"mu_err={b['relax_unretuned_mu_final_err']:.2e} "
        f"min_rho_r={bc['open_pressure_relax_uv_unretuned']['min_rho_r']:.6f} "
        f"secant={bs['secant_slope_open_pressure_relax_uv_unretuned']:.6f} "
        f"end_def={bs['endpoint_deficit_open_pressure_relax_uv_unretuned']:.2e} "
        f"diff/dUV={bs['endpoint_diff_over_dUV_relax_unretuned']:.2e} "
        f"q_dec={bc['open_pressure_relax_uv_unretuned']['q_decel_end']:.6f}",
        f"  Open pressure-relax COLD (MUST-FAIL): turnaround={bc['open_pressure_relax_cold']['hit_turnaround']} "
        f"min_rho_r={bc['open_pressure_relax_cold']['min_rho_r']:.6f}",
        f"  Global sequestering (2-epoch KP): trace_id={b['global_sequestering']['kp_two_epoch_trace_identity_exact']} "
        f"rad_blind={b['global_sequestering']['kp_blind_to_rad_exact']} "
        f"dust_1/4={b['global_sequestering']['kp_dust_quarter_exact']} "
        f"uv_drops={b['global_sequestering']['kp_two_epoch_uv_drops_out']}",
        "",
        f"[P23C] PASS={c['passed']} | Unimodular 16-comp: 6_Lorentz=0={c['unimodular_16comp']['all_6_lorentz_modes_zero']} "
        f"GW_c2=({c['unimodular_16comp']['gw_plus_speed_sq']:.1f},{c['unimodular_16comp']['gw_cross_speed_sq']:.1f}) "
        f"0_vec={c['unimodular_16comp']['vec_rank_1_zero_dofs']} "
        f"0_sc={c['unimodular_16comp']['scalar_zero_propagating_dofs']} "
        f"bianchi={c['unimodular_16comp']['bianchi_radial_zero']} "
        f"gamma=1_free_CC={c['unimodular_16comp']['unimodular_locks_gamma_1_with_free_lambda']}",
        f"  Clump BVP (r_ext={cb['pure_4form_q']['r_ext']:.4f}):",
        f"    Pure 4-form q (PASS, O(G rho)): halo={cb['pure_4form_q']['scalar_halo_ratio_ext']:.2e} "
        f"pot/G={cb['pure_4form_q']['G_eff_pot_over_G_ext']:.10f} "
        f"force/G={cb['pure_4form_q']['force_ratio_ext']:.10f} "
        f"gamma={cb['pure_4form_q']['gamma_PPN_ext']:.10f} "
        f"dM2/M={cb['pure_4form_q']['induced_O_rho2_mass_frac']:.3e}",
        f"    Kinetic massless (MUST-FAIL): pot/G={cb['kinetic_massless_mustfail']['G_eff_pot_over_G_ext']:.8f} "
        f"force/G={cb['kinetic_massless_mustfail']['force_ratio_ext']:.8f} "
        f"gamma={cb['kinetic_massless_mustfail']['gamma_PPN_ext']:.8f} "
        f"(BD={c['bd_analytic_gamma_PPN']:.8f}) "
        f"light/GR={cb['kinetic_massless_mustfail']['light_bend_over_GR_ext']:.8f} "
        f"Cassini={c['kinetic_massless_cassini_sigma']:.1f}sig",
        f"    Kinetic Yukawa (m=0.4): halo={cb['kinetic_yukawa_screened']['scalar_halo_ratio_ext']:.6e} "
        f"pot/G={cb['kinetic_yukawa_screened']['G_eff_pot_over_G_ext']:.8f} "
        f"force/G={cb['kinetic_yukawa_screened']['force_ratio_ext']:.8f} "
        f"gamma={cb['kinetic_yukawa_screened']['gamma_PPN_ext']:.8f}",
        f"  Palatini EiBI + 4-form q: real_domain={be['eibi_real_branch_domain_exact']} "
        f"D_real={be['eibi_D_witness_real']:+.1f} D_fail={be['eibi_D_witness_no_real_branch']:+.1f} "
        f"full_4x4_lam1={be['eibi_full_4x4_lam1_reduction_exact']} "
        f"bounce_dust_rad={be['eibi_bounce_dust_and_rad_exact']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    p23a = run_p23a()
    p23b = run_p23b()
    p23c = run_p23c()
    elapsed = time.perf_counter() - t0

    mods = {"P23A": p23a, "P23B": p23b, "P23C": p23c}
    n_passed = sum(1 for m in mods.values() if m.get("passed") is True)
    val_ok = validate_results(p23a, p23b, p23c)

    record: Dict[str, Any] = {
        "probe_version": PROBE_VERSION,
        "script_sha256": compute_script_sha256(),
        "elapsed_seconds": float(elapsed),
        "all_modules_executed_ok": True,
        "n_passed": int(n_passed),
        "n_total": 3,
        "run_valid": bool(val_ok and n_passed == 3),
        "modules": mods,
    }
    record["run_valid"] = evaluate_record_valid(record)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    summary_text = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary_text, encoding="utf-8")
    print(summary_text, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
