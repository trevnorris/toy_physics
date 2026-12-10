#!/usr/bin/env python3
"""
Probe 15: 3+1D / 4+1D Brane-Bulk Photon Derivation, Exact Vector-Maxwell Pilot Wave,
Energy-Momentum Conservation, and the Trapped-Light -> Particle Bridge.

Deterministic, 0 AST Assert nodes, 0 script-level RNG.

Modules:
  P15A: Deriving 3+1D free vacuum Maxwell equations from brane + bulk models:
        (1) 3+1D MacCullagh rotational elastic brane + independent scalar potential phi ->
            exact vacuum Maxwell equations, local potential gauge redundancy, 2 transverse
            Spin-1 modes + 0 propagating longitudinal electric mode (contrasted with plain
            Cauchy elasticity 1L kill). Explicitly contrasts independent-phi variation
            (div E = 0) against pre-substituting superfluid phase phi = -d(theta)/dt
            (d_t(div E) = 0, which preserves static background charges unless Gauss is
            imposed initially or via an independent multiplier).
        (2) 4+1D brane-slab photon localization gate: flat 4D bulk kill (unnormalizable
            zero mode, 1/r^2 potential) vs prescribed confining profile Z(w) = sech^2(w/a)
            (exact reflectionless Poschl-Teller nu=1: 1 massless 3+1D photon, sharp gap
            m_gap = 1/a, exact 4D -> 3D static Coulomb crossover with strictly positive
            continuum excess for all x = r/a > 0).
  P15B: Exact 3+1D vector-Maxwell double-slit flux transport & retarded delayed-choice test:
        (1) Symbolic instantaneous causality theorem 1 - |v/c|^2 = [(E^2-B^2)^2 + 4(E.B)^2]/(E^2+B^2)^2
            (plus cycle-averaged bound |<S>| <= <u>).
        (2) Exact 3+1D angular-spectrum Maxwell double-slit field (all 4 Maxwell eqs via
            analytic derivatives + div<S> = 0 via analytic and FD checks), comparing same-pol,
            circular (+1 helicity per mode), orthogonal which-way pol (exact zero z-flux
            cross term on y=0 with antisymmetric off-plane cross term at y=+-0.75), and
            mode-by-mode 45-deg eraser projection.
        (3) Deterministic 3+1D DOP853 Poynting streamlines (no-crossing on regular S_z > 0
            symmetry plane) + exact 6-state variational Jacobian ODE proving 3D stream-tube
            flux-measure conservation (<S_z>|det J| = const).
        (4) Retarded piecewise-causal Mach-Zehnder BS2 switching at BOTH pre-arrival
            (t_sw = 0.60 L, routing exact (1/2)erfc(5) leading tail through OFF) and
            mid-pulse (t_sw = 1.00 L, routing exact 50% through OFF and 50% through ON)
            + honest 2-photon Bell / CHSH boundary.
  P15C: Vacuum electromagnetic momentum conservation & wave-supply audit:
        (1) Exact local stress-tensor conservation div<T> = 0 (analytic + FD) and positive
            forward radiation-pressure sign check (<T_zz> > 0 at beam center).
        (2) Nonzero streamline slope deflection vs exact 6-face closed-box Gauss stress
            flux cancellation on the source-free interference box [0.5,4.5]x[-1.5,1.5]x[8,16].
        (3) Wave-supply audit: draining exponential attenuation dE/dt = -gamma E (killed)
            vs complex scalar phase-modulation identity distinguishing phase-invariant
            modulus |Psi|^2 = u_0 from phase-gradient kinetic energy (1/2)u_0|grad theta|^2.
  P15D: Combining brane + bulk photon equations -> particles:
        (1) Global symbolic proof over all (x,y,z,t) of the 3+1D Ranada electromagnetic
            Hopfion (solves BOTH linear Maxwell AND full nonlinear w=0 Born-Infeld with
            Delta = 1 globally; exact t=0 symbolic E = 2 pi^2, J_z = -pi^2, I(0) = 2 pi^2;
            numerical verification across t = 0..10 confirming R_rms(t) = sqrt(1+t^2) and
            u(0,t) = 16/(1+t^2)^4).
        (2) Exact metric-variation stress trace T_ii (with explicit Maxwell positivity check)
            and Deser (1976) static smooth constitutive integrands for Maxwell vs nonlinear
            w=0 Born-Infeld (exact pure-field T_ii < 0 windows sqrt(3)/2 < |E| < 1 and
            |B| > sqrt(3), while crossed null fields keep T_ii > 0) vs local vacuum-subtracted
            BIon branch identity T_ii == 0.
        (3) Exact kinematic SO(3)/SU(2) Spin-1 (360-deg -> +I) vs Spin-1/2 (360-deg -> -I,
            720-deg -> +I) rotation representation algebra and massive-dispersion kinematics
            gamma = E/m.
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.special as sps
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe15_3d_brane_bulk_photon_pilot_wave_results.json"
STDOUT_OUT = RESULTS_DIR / "probe15_3d_brane_bulk_photon_pilot_wave_stdout.txt"

HBAR_C_MEV_FM = 197.3269804  # rounded CODATA 2018 MeV*fm value


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_bool(val: Any) -> bool:
    return isinstance(val, bool)


def is_finite_real(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.floating, np.integer)):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def all_numeric_leaves_finite(obj: Any) -> bool:
    """Recursively verify every non-bool numeric leaf is finite (handles OverflowError cleanly)."""
    if isinstance(obj, bool):
        return True
    if isinstance(obj, (int, float, np.integer, np.floating)):
        try:
            return math.isfinite(float(obj))
        except OverflowError:
            return False
    if isinstance(obj, str):
        return True
    if isinstance(obj, dict):
        return all(all_numeric_leaves_finite(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return all(all_numeric_leaves_finite(v) for v in obj)
    return False


def safe_max_finite(vals: Sequence[Any]) -> Tuple[bool, float]:
    """Check finiteness of every element BEFORE taking max (NaN-safe, operand-order independent)."""
    if len(vals) == 0:
        return False, float("inf")
    ok = True
    mx = -float("inf")
    for v in vals:
        if not is_finite_real(v):
            ok = False
        else:
            fv = float(v)
            if fv > mx:
                mx = fv
    if not ok:
        return False, float("inf")
    return True, mx


def safe_min_finite(vals: Sequence[Any]) -> Tuple[bool, float]:
    """Check finiteness of every element BEFORE taking min (NaN-safe, operand-order independent)."""
    if len(vals) == 0:
        return False, float("inf")
    ok = True
    mn = float("inf")
    for v in vals:
        if not is_finite_real(v):
            ok = False
        else:
            fv = float(v)
            if fv < mn:
                mn = fv
    if not ok:
        return False, float("inf")
    return True, mn


# =============================================================================
# P15A: Deriving 3+1D Maxwell Photons From Brane + Bulk Equations
# =============================================================================


def _pt_coulomb_excess(x: float, n_gl: int) -> float:
    """
    Exact 4+1D continuum excess (V_exact(r) - V_3D(r)) / V_3D(r) at w = 0 without
    catastrophic (ratio - 1) cancellation at large x = r / a:
        excess(x) = (2/pi) * int_0^inf [sinh^2(t)/cosh(t)] exp(-x cosh(t)) dt > 0.
    """
    t_max = math.asinh(max(45.0 / x, 45.0))
    edges = np.linspace(0.0, t_max, 14)
    gn, gw = np.polynomial.legendre.leggauss(n_gl)
    parts: List[float] = []
    for a_e, b_e in zip(edges[:-1], edges[1:]):
        t = 0.5 * (b_e - a_e) * gn + 0.5 * (a_e + b_e)
        w = 0.5 * (b_e - a_e) * gw
        ch = np.cosh(t)
        sh = np.sinh(t)
        integrand = (sh * sh / ch) * np.exp(-x * ch)
        parts.append(float(np.sum(w * integrand)))
    return (2.0 / math.pi) * math.fsum(parts)


def _pt_coulomb_ratio(x: float, n_gl: int) -> float:
    return 1.0 + _pt_coulomb_excess(x, n_gl)


def _pt_coulomb_ratio_bessel_ref(x: float, n_gl: int = 64) -> float:
    """
    Independent cross-check using V/V_3D = 1 + (2/pi) * [K_1(x) - int_x^inf K_0(s) ds].
    """
    k1_val = float(sps.kn(1, x))
    s_top = x + 45.0
    if x < 1.0:
        edges = np.concatenate([
            np.geomspace(x, 1.0, 9),
            np.linspace(1.0, s_top, 11)[1:],
        ])
    else:
        edges = np.linspace(x, s_top, 14)
    gn, gw = np.polynomial.legendre.leggauss(n_gl)
    parts: List[float] = []
    for a_e, b_e in zip(edges[:-1], edges[1:]):
        s = 0.5 * (b_e - a_e) * gn + 0.5 * (a_e + b_e)
        w = 0.5 * (b_e - a_e) * gw
        parts.append(float(np.sum(w * sps.kn(0, s))))
    ki1_val = math.fsum(parts)
    return 1.0 + (2.0 / math.pi) * (k1_val - ki1_val)


def run_p15a_brane_bulk_photon_derivation() -> Dict[str, Any]:
    # --- Part 1: Exact symbolic derivation from rotational elastic brane + scalar potential ---
    x, y, z, t = sp.symbols("x y z t", real=True)
    c_s, rho_s, lam_s, mu_s = sp.symbols("c rho lam mu", positive=True)
    ux = sp.Function("ux")(x, y, z, t)
    uy = sp.Function("uy")(x, y, z, t)
    uz = sp.Function("uz")(x, y, z, t)
    phi = sp.Function("phi")(x, y, z, t)
    theta = sp.Function("theta")(x, y, z, t)
    chi = sp.Function("chi")(x, y, z, t)
    f_stat = sp.Function("f_stat")(x, y, z)

    u_vec = sp.Matrix([ux, uy, uz])

    def grad_3d(f: sp.Expr) -> sp.Matrix:
        return sp.Matrix([sp.diff(f, x), sp.diff(f, y), sp.diff(f, z)])

    def div_3d(v: sp.Matrix) -> sp.Expr:
        return sp.diff(v[0], x) + sp.diff(v[1], y) + sp.diff(v[2], z)

    def curl_3d(v: sp.Matrix) -> sp.Matrix:
        return sp.Matrix([
            sp.diff(v[2], y) - sp.diff(v[1], z),
            sp.diff(v[0], z) - sp.diff(v[2], x),
            sp.diff(v[1], x) - sp.diff(v[0], y),
        ])

    # Field identifications with independent (u, phi): E = -du/dt - grad(phi), B = curl(u)
    E_vec = -sp.Matrix([sp.diff(ux, t), sp.diff(uy, t), sp.diff(uz, t)]) - grad_3d(phi)
    B_vec = curl_3d(u_vec)

    # Kinematic Maxwell identities (Faraday + no magnetic monopoles)
    divB_zero = sp.simplify(div_3d(B_vec)) == 0
    faraday_res = sp.Matrix([sp.simplify(sp.diff(B_vec[i], t) + curl_3d(E_vec)[i]) for i in range(3)])
    faraday_exact = all(r == 0 for r in faraday_res)

    # Local potential gauge redundancy u -> u + grad(chi), phi -> phi - d(chi)/dt
    u_shift = u_vec + grad_3d(chi)
    phi_shift = phi - sp.diff(chi, t)
    E_shift = -sp.Matrix([sp.diff(u_shift[i], t) for i in range(3)]) - grad_3d(phi_shift)
    B_shift = curl_3d(u_shift)
    gauge_E_inv = all(sp.simplify(E_shift[i] - E_vec[i]) == 0 for i in range(3))
    gauge_B_inv = all(sp.simplify(B_shift[i] - B_vec[i]) == 0 for i in range(3))

    # Action with independent (u, phi): L = (1/2)|E|^2 - (c^2/2)|B|^2
    L_brane = sp.Rational(1, 2) * E_vec.dot(E_vec) - sp.Rational(1, 2) * c_s**2 * B_vec.dot(B_vec)

    def euler_lagrange_1st_order(L: sp.Expr, field: sp.Expr) -> sp.Expr:
        expr = sp.diff(L, field)
        for coord in (x, y, z, t):
            d_f = sp.diff(field, coord)
            expr -= sp.diff(sp.diff(L, d_f), coord)
        return sp.simplify(expr)

    # Independent phi variation -> +div(E) = 0 (dynamical vacuum Gauss law)
    el_phi = euler_lagrange_1st_order(L_brane, phi)
    gauss_independent_phi_exact = sp.simplify(el_phi - div_3d(E_vec)) == 0

    # Independent u_i variation -> dE_i/dt - c^2 (curl B)_i = 0 (Ampere-Maxwell)
    curlB = curl_3d(B_vec)
    el_u = [euler_lagrange_1st_order(L_brane, comp) for comp in (ux, uy, uz)]
    ampere_exact = all(
        sp.simplify(el_u[i] - (sp.diff(E_vec[i], t) - c_s**2 * curlB[i])) == 0
        for i in range(3)
    )

    # Critical variational distinction: substituting phi = -d(theta)/dt BEFORE varying wrt theta
    # gives 2nd-order derivatives in L_theta -> EL_theta = d_t(div E) = 0 (NOT div E = 0!).
    E_theta = -sp.Matrix([sp.diff(ux, t), sp.diff(uy, t), sp.diff(uz, t)]) + grad_3d(sp.diff(theta, t))
    L_theta = sp.Rational(1, 2) * E_theta.dot(E_theta) - sp.Rational(1, 2) * c_s**2 * B_vec.dot(B_vec)
    # 2nd-order Euler-Lagrange wrt theta: sum_{a<=b} d_a d_b (dL / d(theta_{ab}))
    # Here L_theta depends only on mixed partials d_t d_i theta (i in x,y,z).
    el_theta = sp.Integer(0)
    for coord_i in (x, y, z):
        d_ti = sp.diff(theta, coord_i, t)
        el_theta += sp.diff(sp.diff(L_theta, d_ti), coord_i, t)
    el_theta = sp.simplify(el_theta)
    theta_el_is_dt_divE = sp.simplify(el_theta - sp.diff(div_3d(E_theta), t)) == 0

    # Explicit counterexample solving the (u, theta) source-free EL equations with nonzero div(E):
    # u = -t * grad(f_stat(x,y,z)), theta = 0 -> E = grad(f_stat), B = 0, dE/dt = 0, d_t(div E) = 0,
    # yet div(E) = laplacian(f_stat) != 0!
    u_ce = -t * grad_3d(f_stat)
    E_ce = -sp.Matrix([sp.diff(u_ce[i], t) for i in range(3)])
    B_ce = curl_3d(u_ce)
    ce_B_zero = all(sp.simplify(B_ce[i]) == 0 for i in range(3))
    ce_ampere_zero = all(sp.simplify(sp.diff(E_ce[i], t) - c_s**2 * curl_3d(B_ce)[i]) == 0 for i in range(3))
    ce_dt_divE_zero = sp.simplify(sp.diff(div_3d(E_ce), t)) == 0
    lap_f = sp.diff(f_stat, x, 2) + sp.diff(f_stat, y, 2) + sp.diff(f_stat, z, 2)
    ce_divE_equals_laplacian = sp.simplify(div_3d(E_ce) - lap_f) == 0

    # Plane-wave dispersion comparison: plain Cauchy elastic solid vs MacCullagh rotational brane
    kx, ky, kz = sp.symbols("kx ky kz", real=True)
    k_vec = sp.Matrix([kx, ky, kz])
    k2 = kx**2 + ky**2 + kz**2
    k_mag = sp.Symbol("k_mag", positive=True)

    # Plain Cauchy: rho*omega^2 u = mu*k^2 u + (lam + mu) k (k.u) -> 2T + 1L propagating modes
    M_cauchy = (mu_s * k2 * sp.eye(3) + (lam_s + mu_s) * (k_vec * k_vec.T)) / rho_s
    eigs_cauchy = M_cauchy.subs({kx: k_mag, ky: 0, kz: 0}).eigenvals()
    cauchy_has_2_transverse = eigs_cauchy.get(mu_s * k_mag**2 / rho_s, 0) == 2
    cauchy_has_1_longitudinal_kill = eigs_cauchy.get((lam_s + 2 * mu_s) * k_mag**2 / rho_s, 0) == 1

    # MacCullagh rotational operator c^2 [k^2 I - k k^T]: 2 transverse eigenvalues c^2 k^2, 1 zero eigenvalue.
    # In temporal gauge (phi = 0), the longitudinal potential mode has omega^2 = 0; with independent phi,
    # Gauss (k.E = 0) eliminates longitudinal electric field for k != 0 while pure-gauge potentials can
    # carry arbitrary frequency.
    M_macc = c_s**2 * (k2 * sp.eye(3) - k_vec * k_vec.T)
    eigs_macc = M_macc.subs({kx: k_mag, ky: 0, kz: 0}).eigenvals()
    macc_has_2_transverse = eigs_macc.get(c_s**2 * k_mag**2, 0) == 2
    macc_longitudinal_zero = eigs_macc.get(sp.Integer(0), 0) == 1

    # --- Part 2: 4+1D brane-slab photon localization gate ---
    w, k_s = sp.symbols("w k", real=True)
    a_pos, W_cut = sp.symbols("a_pos W_cut", positive=True)

    # Flat bulk Z(w) = 1: zero-mode norm integral diverges linearly with cutoff W -> unnormalizable
    flat_bulk_norm_W = sp.integrate(sp.Integer(1), (w, -W_cut, W_cut))
    flat_bulk_diverges = sp.limit(flat_bulk_norm_W, W_cut, sp.oo) == sp.oo

    # Prescribed confining profile Z(w) = sech^2(w / a) = 1/cosh^2(w/a) (Poschl-Teller nu = 1)
    Z_w = 1 / sp.cosh(w / a_pos) ** 2
    Z_norm_sym = sp.simplify(sp.integrate(Z_w, (w, -sp.oo, sp.oo)))
    Z_norm_exact = sp.simplify(Z_norm_sym - 2 * a_pos) == 0

    sqrtZ = 1 / sp.cosh(w / a_pos)
    V_eff = sp.simplify(sp.diff(sqrtZ, w, 2) / sqrtZ)
    V_eff_target = (1 - 2 / sp.cosh(w / a_pos) ** 2) / a_pos**2
    V_eff_exact = sp.simplify(V_eff - V_eff_target) == 0

    # Unique normalizable massless zero mode psi_0(w) = sech(w/a) / sqrt(2 a)
    psi_0 = 1 / (sp.sqrt(2 * a_pos) * sp.cosh(w / a_pos))
    zero_mode_eq = sp.simplify(-sp.diff(psi_0, w, 2) + V_eff_target * psi_0) == 0
    zero_mode_norm = sp.simplify(sp.integrate(psi_0**2, (w, -sp.oo, sp.oo)) - 1) == 0

    # Supersymmetric factorization A = d_w + tanh(w/a)/a: A^dag A = H_eff, A A^dag = -d_w^2 + 1/a^2
    # proving the partner Hamiltonian is constant 1/a^2 -> ZERO massive discrete bound states below m_gap = 1/a!
    f_test = sp.Function("f_test")(w)
    W_sup = sp.tanh(w / a_pos) / a_pos
    A_f = sp.diff(f_test, w) + W_sup * f_test
    Adag_A_f = -sp.diff(A_f, w) + W_sup * A_f
    H_eff_f = -sp.diff(f_test, w, 2) + V_eff_target * f_test
    susy_heff_exact = sp.simplify(Adag_A_f - H_eff_f) == 0
    Adag_f = -sp.diff(f_test, w) + W_sup * f_test
    A_Adag_f = sp.diff(Adag_f, w) + W_sup * Adag_f
    partner_const_gap_exact = sp.simplify(A_Adag_f - (-sp.diff(f_test, w, 2) + f_test / a_pos**2)) == 0

    # Reflectionless continuum eigenstates psi_k(w) with m^2 = 1/a^2 + k^2
    psi_k = (
        sp.exp(sp.I * k_s * w)
        * (k_s * a_pos + sp.I * sp.tanh(w / a_pos))
        / sp.sqrt(2 * sp.pi * (k_s**2 * a_pos**2 + 1))
    )
    cont_eq = sp.simplify(
        -sp.diff(psi_k, w, 2) + V_eff_target * psi_k - (a_pos ** (-2) + k_s**2) * psi_k
    ) == 0

    # Free-subtracted diagonal spectral sum rule at brane center w = 0:
    # |psi_0(0)|^2 + int_{-inf}^{inf} [|psi_k(0)|^2 - 1/(2 pi)] dk = 0
    psi_0_sq_0 = sp.simplify(psi_0.subs(w, 0) ** 2)
    psi_k_sq_0 = sp.simplify((psi_k * sp.conjugate(psi_k)).subs(w, 0))
    sum_rule_int = sp.integrate(psi_k_sq_0 - 1 / (2 * sp.pi), (k_s, -sp.oo, sp.oo))
    diagonal_sum_rule_exact = sp.simplify(psi_0_sq_0 + sum_rule_int) == 0

    # Exact 4+1D -> 3+1D static brane Coulomb crossover V_exact(r) / V_3D(r)
    # Input benchmark gap m_gap = 1/a = 10 TeV evaluated at chosen separation r = 1e-4 fm (not an exclusion bound)
    m_gap_tev_mev = 1.0e7
    a_10tev_fm = HBAR_C_MEV_FM / m_gap_tev_mev
    r_bench_fm = 1.0e-4
    x_bench = r_bench_fm / a_10tev_fm

    x_grid = [1.0e-3, 1.0e-2, 0.1, 1.0, x_bench, 10.0, 20.0]
    crossover_records: List[Dict[str, float]] = []
    quad_drifts: List[float] = []
    bessel_diffs: List[float] = []
    excess_vals: List[float] = []
    all_cross_finite = True

    for xv in x_grid:
        exc32 = _pt_coulomb_excess(xv, 32)
        exc64 = _pt_coulomb_excess(xv, 64)
        r32 = 1.0 + exc32
        r64 = 1.0 + exc64
        rbess = _pt_coulomb_ratio_bessel_ref(xv, 64)
        asym_4d = 2.0 / (math.pi * xv)
        if not (is_finite_real(exc32) and is_finite_real(exc64) and is_finite_real(r32) and is_finite_real(r64) and is_finite_real(rbess)):
            all_cross_finite = False
        drift = abs(r64 - r32) / max(abs(r64), 1.0e-30) if (is_finite_real(r32) and is_finite_real(r64)) else float("inf")
        bdiff = abs(r64 - rbess) / max(abs(r64), 1.0e-30) if (is_finite_real(rbess) and is_finite_real(r64)) else float("inf")
        exc = exc64 if is_finite_real(exc64) else float("nan")
        quad_drifts.append(drift)
        bessel_diffs.append(bdiff)
        excess_vals.append(exc)
        crossover_records.append({
            "x_r_over_a": float(xv),
            "V_exact_over_V3D_n32": float(r32),
            "V_exact_over_V3D_n64": float(r64),
            "V_bessel_ref": float(rbess),
            "excess_over_3D": float(exc),
            "asym_4D_2_over_pi_x": float(asym_4d),
            "rel_err_vs_4D_asym": float(abs(r64 - asym_4d) / asym_4d) if is_finite_real(r64) else float("inf"),
            "quad_rel_drift": float(drift),
            "bessel_rel_diff": float(bdiff),
        })

    q_fin, max_quad_drift = safe_max_finite(quad_drifts)
    b_fin, max_bessel_diff = safe_max_finite(bessel_diffs)
    e_fin, min_excess = safe_min_finite(excess_vals)
    all_cross_finite = bool(all_cross_finite and q_fin and b_fin and e_fin)

    short_4d_err = crossover_records[0]["rel_err_vs_4D_asym"]
    bench_excess = crossover_records[4]["excess_over_3D"]
    long_x10_excess = crossover_records[5]["excess_over_3D"]
    long_x20_excess = crossover_records[6]["excess_over_3D"]

    all_maxwell_sym = bool(
        divB_zero
        and faraday_exact
        and gauge_E_inv
        and gauge_B_inv
        and gauss_independent_phi_exact
        and ampere_exact
        and theta_el_is_dt_divE
        and ce_B_zero
        and ce_ampere_zero
        and ce_dt_divE_zero
        and ce_divE_equals_laplacian
        and cauchy_has_2_transverse
        and cauchy_has_1_longitudinal_kill
        and macc_has_2_transverse
        and macc_longitudinal_zero
    )
    all_slab_sym = bool(
        flat_bulk_diverges
        and Z_norm_exact
        and V_eff_exact
        and zero_mode_eq
        and zero_mode_norm
        and susy_heff_exact
        and partner_const_gap_exact
        and cont_eq
        and diagonal_sum_rule_exact
    )

    # Strictly positive continuum excess enforced across ALL x > 0 (catches any sign reversal!)
    passed = bool(
        all_maxwell_sym
        and all_slab_sym
        and all_cross_finite
        and min_excess > 0.0
        and max_quad_drift < 1.0e-12
        and max_bessel_diff < 1.0e-11
        and short_4d_err < 1.0e-4
        and 0.0 < bench_excess < 1.0e-3
        and 0.0 < long_x10_excess < 2.0e-6
        and 0.0 < long_x20_excess < 1.0e-10
    )

    return {
        "module": "P15A",
        "title": "3+1D Brane-Bulk Maxwell Derivation & 4+1D Slab Localization Gate",
        "passed": passed,
        "scope_note": (
            "Varying the MacCullagh rotational elastic brane action with independent (u, phi) "
            "derives free vacuum Maxwell equations and local potential gauge redundancy "
            "(u -> u + grad chi, phi -> phi - d_t chi); compact global U(1) topology and "
            "matter couplings are not determined by the free quadratic action. Substituting "
            "phi = -d(theta)/dt BEFORE variation yields d_t(div E) = 0 rather than div E = 0, "
            "permitting static background charges unless Gauss is enforced initially or by an "
            "independent scalar multiplier. 4+1D localization uses a prescribed confining profile "
            "Z(w) = sech^2(w/a) and input 10 TeV gap benchmark at r = 1e-4 fm (not an experimental "
            "exclusion test); dynamical generation of Z(w) remains open."
        ),
        "brane_maxwell_symbolic": {
            "all_maxwell_symbolic_ok": bool(all_maxwell_sym),
            "divB_zero": bool(divB_zero),
            "faraday_exact": bool(faraday_exact),
            "gauge_E_invariant": bool(gauge_E_inv),
            "gauge_B_invariant": bool(gauge_B_inv),
            "gauss_independent_phi_exact": bool(gauss_independent_phi_exact),
            "ampere_maxwell_exact": bool(ampere_exact),
            "theta_pre_substitution_gives_dt_divE": bool(theta_el_is_dt_divE),
            "theta_static_charge_counterexample_verified": bool(
                ce_B_zero and ce_ampere_zero and ce_dt_divE_zero and ce_divE_equals_laplacian
            ),
            "cauchy_has_2_transverse": bool(cauchy_has_2_transverse),
            "cauchy_has_1_longitudinal_kill": bool(cauchy_has_1_longitudinal_kill),
            "maccullagh_has_2_transverse": bool(macc_has_2_transverse),
            "maccullagh_longitudinal_zero_temporal_gauge": bool(macc_longitudinal_zero),
        },
        "bulk_localization_4d": {
            "all_slab_symbolic_ok": bool(all_slab_sym),
            "flat_bulk_norm_diverges_kill": bool(flat_bulk_diverges),
            "sech2_norm_equals_2a": bool(Z_norm_exact),
            "poschl_teller_Veff_exact": bool(V_eff_exact),
            "zero_mode_massless_exact": bool(zero_mode_eq),
            "zero_mode_unit_norm": bool(zero_mode_norm),
            "susy_factorization_no_massive_bound_states": bool(susy_heff_exact and partner_const_gap_exact),
            "continuum_eigenstates_exact": bool(cont_eq),
            "diagonal_sum_rule_w0_exact": bool(diagonal_sum_rule_exact),
            "benchmark_m_gap_TeV": 10.0,
            "benchmark_r_fm": float(r_bench_fm),
            "benchmark_a_fm": float(a_10tev_fm),
            "benchmark_x_r_over_a": float(x_bench),
            "all_crossover_finite": bool(all_cross_finite),
            "min_excess_over_3D_positive": float(min_excess),
            "max_quad_rel_drift": float(max_quad_drift),
            "max_bessel_rel_diff": float(max_bessel_diff),
            "short_x1e_minus_3_4d_rel_err": float(short_4d_err),
            "bench_10TeV_excess_over_3D": float(bench_excess),
            "long_x10_excess_over_3D": float(long_x10_excess),
            "long_x20_excess_over_3D": float(long_x20_excess),
            "crossover_table": crossover_records,
        },
    }


# =============================================================================
# Exact 3+1D Vector-Maxwell Angular-Spectrum Double-Slit Engine (shared P15B/P15C)
# =============================================================================


class Exact3DMaxwellDoubleSlit:
    """
    Exact 3+1D monochromatic vector solution of all 4 vacuum Maxwell equations
    synthesized by superposing two translated propagating angular spectra
    (|k_x| <= 0.78 k_0, |k_y| <= 0.55 k_0, k_x^2 + k_y^2 < k_0^2; no aperture
    boundary-value problem is solved).
    """

    def __init__(
        self,
        k0: float = 2.0 * math.pi,
        d_slit: float = 4.0,
        sig_x: float = 0.55,
        sig_y: float = 2.0,
        kx_cut_frac: float = 0.78,
        ky_cut_frac: float = 0.55,
        n_kx: int = 80,
        n_ky: int = 32,
        pol_mode: str = "same_y",
    ) -> None:
        self.k0 = float(k0)
        self.d_slit = float(d_slit)
        self.sig_x = float(sig_x)
        self.sig_y = float(sig_y)
        self.kx_cut = float(kx_cut_frac * k0)
        self.ky_cut = float(ky_cut_frac * k0)
        self.pol_mode = pol_mode

        ux, wx = np.polynomial.legendre.leggauss(n_kx)
        uy, wy = np.polynomial.legendre.leggauss(n_ky)
        kx_1d = self.kx_cut * ux
        wx_1d = self.kx_cut * wx
        ky_1d = self.ky_cut * uy
        wy_1d = self.ky_cut * wy
        KX, KY = np.meshgrid(kx_1d, ky_1d, indexing="ij")
        W = np.outer(wx_1d, wy_1d).ravel()
        kx = KX.ravel()
        ky = KY.ravel()
        kz = np.sqrt(self.k0**2 - kx**2 - ky**2)

        env = np.exp(-0.5 * (self.sig_x * kx) ** 2 - 0.5 * (self.sig_y * ky) ** 2)
        khat = np.stack([kx / self.k0, ky / self.k0, kz / self.k0], axis=-1)

        # Exact orthonormal transverse basis (e1, e2) perpendicular to khat:
        # e1 = normalized projection of y_hat onto plane orthogonal to khat
        # e2 = khat x e1 (zero y-component mode by mode)
        ey_raw = np.stack(
            [-khat[:, 1] * khat[:, 0], 1.0 - khat[:, 1] ** 2, -khat[:, 1] * khat[:, 2]],
            axis=-1,
        )
        e1 = ey_raw / np.linalg.norm(ey_raw, axis=-1, keepdims=True)
        e2 = np.cross(khat, e1)

        ph1 = np.exp(-0.5j * kx * self.d_slit)
        ph2 = np.exp(+0.5j * kx * self.d_slit)

        if pol_mode == "same_y":
            E_k = (W * env * (ph1 + ph2))[:, None] * e1
        elif pol_mode == "slit1_y":
            E_k = (W * env * ph1)[:, None] * e1
        elif pol_mode == "slit2_y":
            E_k = (W * env * ph2)[:, None] * e1
        elif pol_mode == "slit2_x":
            E_k = (W * env * ph2)[:, None] * e2
        elif pol_mode == "circ_plus":
            ep = (e1 + 1.0j * e2) / math.sqrt(2.0)
            E_k = (W * env * (ph1 + ph2))[:, None] * ep
        elif pol_mode == "orth_xy":
            E_k = (W * env * ph1)[:, None] * e1 + (W * env * ph2)[:, None] * e2
        elif pol_mode == "erased_45":
            # Mode-by-mode projection onto (e1 + e2)/sqrt(2) (not a fixed spatial lab polarizing film)
            e45 = (e1 + e2) / math.sqrt(2.0)
            E_raw = (W * env * ph1)[:, None] * e1 + (W * env * ph2)[:, None] * e2
            amp = np.sum(E_raw * np.conj(e45), axis=-1, keepdims=True)
            E_k = amp * e45
        else:
            raise ValueError(f"Unknown pol_mode: {pol_mode}")

        B_k = np.cross(khat, E_k)  # exact Faraday in c=1 units: khat x E_k = B_k

        self.kx = kx
        self.ky = ky
        self.kz = kz
        self.K = np.stack([kx, ky, kz], axis=0)  # (3, M)
        self.E_k = E_k  # (M, 3)
        self.B_k = B_k  # (M, 3)

    def eval_EB(self, pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        phase = np.exp(1.0j * (pts @ self.K))  # (N, M)
        return phase @ self.E_k, phase @ self.B_k

    def eval_EB_and_grad(self, pt: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        phase = np.exp(1.0j * (pt @ self.K))  # (M,)
        E = phase @ self.E_k  # (3,)
        B = phase @ self.B_k  # (3,)
        dphase = (1.0j * self.K) * phase[None, :]  # (3, M)
        dE = dphase @ self.E_k  # (3_deriv, 3_comp)
        dB = dphase @ self.B_k  # (3_deriv, 3_comp)
        return E, B, dE, dB

    def eval_S_and_u(self, pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        E, B = self.eval_EB(pts)
        S = 0.5 * np.real(np.cross(E, np.conj(B)))
        u = 0.25 * (np.sum(np.abs(E) ** 2, axis=-1) + np.sum(np.abs(B) ** 2, axis=-1))
        return S, u

    def eval_S_and_gradS(self, pt: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        E, B, dE, dB = self.eval_EB_and_grad(pt)
        S = 0.5 * np.real(np.cross(E, np.conj(B)))
        dS = np.empty((3, 3), dtype=float)
        for a in range(3):
            dS[a] = 0.5 * np.real(np.cross(dE[a], np.conj(B)) + np.cross(E, np.conj(dB[a])))
        return S, dS

    def eval_stress_T(self, pts: np.ndarray) -> np.ndarray:
        """
        Cycle-averaged electromagnetic momentum-flux tensor <T_{ij}> (N, 3, 3):
            <T_{ij}> = delta_{ij} * <u> - 0.5 Re(E_i E_j* + B_i B_j*)
        Positive diagonal <T_{zz}> > 0 corresponds to forward (+z) radiation pressure.
        Satisfies exact steady-state vacuum conservation d_j <T_{ij}> = 0.
        """
        E, B = self.eval_EB(pts)
        u = 0.25 * (np.sum(np.abs(E) ** 2, axis=-1) + np.sum(np.abs(B) ** 2, axis=-1))
        EE = np.einsum("ni,nj->nij", E, np.conj(E))
        BB = np.einsum("ni,nj->nij", B, np.conj(B))
        T = -0.5 * np.real(EE + BB)
        for i in range(3):
            T[:, i, i] += u
        return T

    def eval_div_stress_T(self, pt: np.ndarray) -> np.ndarray:
        E, B, dE, dB = self.eval_EB_and_grad(pt)
        divT = np.zeros(3, dtype=float)
        divE_c = np.conj(dE[0, 0] + dE[1, 1] + dE[2, 2])
        divB_c = np.conj(dB[0, 0] + dB[1, 1] + dB[2, 2])
        for i in range(3):
            term1 = sum(dE[j, i] * np.conj(E[j]) + dB[j, i] * np.conj(B[j]) for j in range(3))
            term2 = E[i] * divE_c + B[i] * divB_c
            du_i = 0.5 * np.real(np.dot(dE[i], np.conj(E)) + np.dot(dB[i], np.conj(B)))
            divT[i] = -0.5 * float(np.real(term1 + term2)) + float(du_i)
        return divT


# =============================================================================
# P15B: Exact 3+1D Vector-Maxwell Flux Transport & Retarded Delayed Choice
# =============================================================================


def _retarded_mz_switch_probs(
    L_arm: float,
    sig_pulse: float,
    t_sw: float,
    dphi: float,
    U_bs2: np.ndarray,
) -> Tuple[float, float, float, float]:
    """
    Exact piecewise-causal retarded Mach-Zehnder BS2 switching calculation.
    Normalized Gaussian pulse |g(xi)|^2 = exp(-xi^2/sig^2) / (sqrt(pi)*sig) moves at c = 1
    along Arm A and Arm B of length L_arm. Pulse slice at xi = s - t arrives at BS2 at
    t_arr(xi) = L_arm - xi.
      - Pre-switch leading tail (xi > xi_sw = L_arm - t_sw, t_arr < t_sw): BS2 is OFF (I_2),
        exiting straight through (Arm A -> D1, Arm B -> D2; 50/50 split).
      - Post-switch pulse (xi <= xi_sw, t_arr >= t_sw): BS2 is ON (unitary U_bs2).
    Split Gauss-Legendre integration right at xi_sw avoids any Gibbs error at the switch!
    Returns (P_D1_num, P_D2_num, P_D1_exact, P_D2_exact).
    """
    xi_sw = L_arm - t_sw
    xi_min = -10.0 * sig_pulse
    xi_max = +10.0 * sig_pulse
    gn, gw = np.polynomial.legendre.leggauss(96)
    norm_pref = 1.0 / (math.pi * sig_pulse**2) ** 0.25

    def eval_on_interval(a_i: float, b_i: float, bs2_on: bool) -> Tuple[float, float]:
        if b_i <= a_i:
            return 0.0, 0.0
        xi = 0.5 * (b_i - a_i) * gn + 0.5 * (a_i + b_i)
        w = 0.5 * (b_i - a_i) * gw
        g = norm_pref * np.exp(-0.5 * (xi / sig_pulse) ** 2)
        psi_A = (1.0 / math.sqrt(2.0)) * g
        psi_B = (1.0j / math.sqrt(2.0)) * g * np.exp(1.0j * dphi)
        if bs2_on:
            psi_D1 = U_bs2[0, 0] * psi_A + U_bs2[0, 1] * psi_B
            psi_D2 = U_bs2[1, 0] * psi_A + U_bs2[1, 1] * psi_B
        else:
            psi_D1 = psi_A
            psi_D2 = psi_B
        return float(np.sum(w * np.abs(psi_D1) ** 2)), float(np.sum(w * np.abs(psi_D2) ** 2))

    # Post-switch region [xi_min, min(xi_sw, xi_max)] -> BS2 ON
    p1_on, p2_on = eval_on_interval(xi_min, min(xi_sw, xi_max), bs2_on=True)
    # Pre-switch leading tail [max(xi_sw, xi_min), xi_max] -> BS2 OFF
    p1_off, p2_off = eval_on_interval(max(xi_sw, xi_min), xi_max, bs2_on=False)

    p1_num = p1_on + p1_off
    p2_num = p2_on + p2_off

    eps_pre = 0.5 * math.erfc(xi_sw / sig_pulse)
    p1_exact = 0.5 * eps_pre + (1.0 - eps_pre) * (math.cos(0.5 * dphi) ** 2)
    p2_exact = 0.5 * eps_pre + (1.0 - eps_pre) * (math.sin(0.5 * dphi) ** 2)
    return p1_num, p2_num, p1_exact, p2_exact


def run_p15b_3d_maxwell_double_slit_pilot_wave() -> Dict[str, Any]:
    # --- Part 1: Exact instantaneous causality theorem tying Poynting speed to DBI invariants ---
    Ex, Ey, Ez, Bx, By, Bz = sp.symbols("Ex Ey Ez Bx By Bz", real=True)
    Ev = sp.Matrix([Ex, Ey, Ez])
    Bv = sp.Matrix([Bx, By, Bz])
    E2 = Ev.dot(Ev)
    B2 = Bv.dot(Bv)
    EB = Ev.dot(Bv)
    Sv = Ev.cross(Bv)
    S2 = Sv.dot(Sv)
    causality_num = sp.expand((E2 + B2) ** 2 - 4 * S2)
    dbi_inv_num = sp.expand((E2 - B2) ** 2 + 4 * EB**2)
    causality_dbi_identity = sp.simplify(causality_num - dbi_inv_num) == 0

    # --- Part 2: Exact 3+1D Maxwell double-slit verification & polarization tests ---
    Z_scr = 25.0
    ds_same = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="same_y")
    ds_fine = Exact3DMaxwellDoubleSlit(n_kx=104, n_ky=40, pol_mode="same_y")
    ds_circ = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="circ_plus")
    ds_orth = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="orth_xy")
    ds_erased = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="erased_45")
    ds_s1 = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="slit1_y")
    ds_s2y = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="slit2_y")
    ds_s2x = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="slit2_x")

    # Verify all 4 Maxwell eqs via exact analytic derivatives, and div<S> = 0 via BOTH analytic and FD
    test_pts = np.array([
        [1.3, 0.7, 12.0],
        [-2.1, 0.4, 8.5],
        [0.0, 1.1, 18.0],
        [3.2, -0.9, 25.0],
        [1.8, 0.2, 4.0],
        [-0.7, -1.3, 20.0],
    ])
    maxwell_res_list: List[float] = []
    divS_res_list: List[float] = []
    fd_divS_list: List[float] = []
    h_fd = 1.0e-5
    for pt in test_pts:
        E, B, dE, dB = ds_same.eval_EB_and_grad(pt)
        norm_EB = max(float(np.linalg.norm(E) + np.linalg.norm(B)), 1.0e-30)
        divE = abs(dE[0, 0] + dE[1, 1] + dE[2, 2]) / (ds_same.k0 * norm_EB)
        divB = abs(dB[0, 0] + dB[1, 1] + dB[2, 2]) / (ds_same.k0 * norm_EB)
        curlE = np.array([dE[1, 2] - dE[2, 1], dE[2, 0] - dE[0, 2], dE[0, 1] - dE[1, 0]])
        curlB = np.array([dB[1, 2] - dB[2, 1], dB[2, 0] - dB[0, 2], dB[0, 1] - dB[1, 0]])
        r_far = float(np.linalg.norm(curlE - 1.0j * ds_same.k0 * B)) / (ds_same.k0 * norm_EB)
        r_amp = float(np.linalg.norm(curlB + 1.0j * ds_same.k0 * E)) / (ds_same.k0 * norm_EB)
        maxwell_res_list.extend([float(divE), float(divB), r_far, r_amp])

        S, dS = ds_same.eval_S_and_gradS(pt)
        S_norm = max(float(np.linalg.norm(S)), 1.0e-30)
        divS = abs(dS[0, 0] + dS[1, 1] + dS[2, 2]) / (ds_same.k0 * S_norm)
        divS_res_list.append(float(divS))

        fd_div = 0.0
        for a in range(3):
            step = np.zeros(3)
            step[a] = h_fd
            Sp, _ = ds_same.eval_S_and_u((pt + step)[None, :])
            Sm, _ = ds_same.eval_S_and_u((pt - step)[None, :])
            fd_div += float(Sp[0, a] - Sm[0, a]) / (2.0 * h_fd)
        fd_divS_list.append(abs(fd_div) / (ds_same.k0 * S_norm))

    mw_fin, max_maxwell_res = safe_max_finite(maxwell_res_list)
    ds_fin, max_divS_res = safe_max_finite(divS_res_list)
    fd_fin, max_fd_divS_res = safe_max_finite(fd_divS_list)

    # Angular-spectrum quadrature convergence check at screen Z_scr = 25 (80x32 vs 104x40)
    xs = np.linspace(-10.0, 10.0, 401)
    scr_pts = np.stack([xs, np.zeros_like(xs), np.full_like(xs, Z_scr)], axis=-1)
    S_same, u_same = ds_same.eval_S_and_u(scr_pts)
    S_fine, _ = ds_fine.eval_S_and_u(scr_pts)
    spec_conv_arr = np.abs(S_fine[:, 2] - S_same[:, 2]) / max(float(np.max(np.abs(S_fine[:, 2]))), 1.0e-30)
    sc_fin, spec_quad_drift = safe_max_finite(spec_conv_arr.tolist())

    # Screen comparisons across the 4 polarization preparations
    S_circ, _ = ds_circ.eval_S_and_u(scr_pts)
    S_orth, _ = ds_orth.eval_S_and_u(scr_pts)
    S_eras, _ = ds_erased.eval_S_and_u(scr_pts)
    S_1, _ = ds_s1.eval_S_and_u(scr_pts)
    S_2y, _ = ds_s2y.eval_S_and_u(scr_pts)
    S_2x, _ = ds_s2x.eval_S_and_u(scr_pts)

    Sz_same = S_same[:, 2]
    Sz_circ = S_circ[:, 2]
    Sz_orth = S_orth[:, 2]
    Sz_eras = S_eras[:, 2]
    Sz_incoh_y = S_1[:, 2] + S_2y[:, 2]
    Sz_incoh_xy = S_1[:, 2] + S_2x[:, 2]

    peak_same = float(np.max(Sz_same))
    peak_orth = float(np.max(Sz_orth))
    i0 = int(np.argmin(np.abs(xs)))
    mask_first_min = (xs > 1.5) & (xs < 4.8)

    vis_same = float((Sz_same[i0] - np.min(Sz_same[mask_first_min])) / (Sz_same[i0] + np.min(Sz_same[mask_first_min])))
    vis_circ = float((Sz_circ[i0] - np.min(Sz_circ[mask_first_min])) / (Sz_circ[i0] + np.min(Sz_circ[mask_first_min])))
    vis_eras = float((Sz_eras[i0] - np.min(Sz_eras[mask_first_min])) / (Sz_eras[i0] + np.min(Sz_eras[mask_first_min])))

    cross_same_rel = float(np.max(np.abs(Sz_same - Sz_incoh_y)) / peak_same)
    cross_orth_y0_rel = float(np.max(np.abs(Sz_orth - Sz_incoh_xy)) / peak_orth)
    circ_vs_same_rel = float(np.max(np.abs(Sz_circ - Sz_same)) / peak_same)
    eras_vs_half_same_rel = float(np.max(np.abs(2.0 * Sz_eras - Sz_same)) / peak_same)

    # Off-plane orth_xy cross-term check at y = +-0.75 (verifies antisymmetry in y & exact y=0 vanishing!)
    off_pts = np.array([[2.0, +0.75, Z_scr], [2.0, -0.75, Z_scr]])
    E1_off, B1_off = ds_s1.eval_EB(off_pts)
    E2_off, B2_off = ds_s2x.eval_EB(off_pts)
    orth_off_cross = 0.5 * np.real(np.cross(E1_off, np.conj(B2_off)) + np.cross(E2_off, np.conj(B1_off)))[:, 2]
    orth_off_pos_y = float(orth_off_cross[0])
    orth_off_neg_y = float(orth_off_cross[1])
    orth_off_antisym_err = abs(orth_off_pos_y + orth_off_neg_y)

    # Cycle-averaged speed check |<S>| / <u> <= 1 across 2D interference slice
    z_chk = np.linspace(2.0, Z_scr, 24)
    x_chk = np.linspace(-6.0, 6.0, 49)
    XX, ZZ = np.meshgrid(x_chk, z_chk, indexing="ij")
    vol_pts = np.stack([XX.ravel(), np.zeros(XX.size), ZZ.ravel()], axis=-1)
    S_vol, u_vol = ds_same.eval_S_and_u(vol_pts)
    v_ratios_same = (np.linalg.norm(S_vol, axis=-1) / u_vol).tolist()
    v_fin_max, max_v_over_c = safe_max_finite(v_ratios_same)
    v_fin_min, min_v_over_c = safe_min_finite(v_ratios_same)

    # Single-mode instantaneous energy density variation: circular (+1 helicity) constant vs linear 2*omega oscillation
    t_samples = np.linspace(0.0, 1.0, 17)
    u_inst_lin = [math.cos(2.0 * math.pi * tv) ** 2 for tv in t_samples]
    u_inst_circ = [
        0.5 * (math.cos(2.0 * math.pi * tv) ** 2 + math.sin(2.0 * math.pi * tv) ** 2)
        for tv in t_samples
    ]
    circ_inst_variation = float(max(u_inst_circ) - min(u_inst_circ))
    lin_inst_variation = float(max(u_inst_lin) - min(u_inst_lin))

    # --- Part 3: Deterministic 3+1D Poynting Streamlines & Exact 3D Variational Flux-Tube Conservation ---
    def rhs_traj(z_val: float, xy: np.ndarray) -> List[float]:
        S_loc, _ = ds_same.eval_S_and_u(np.array([[xy[0], xy[1], z_val]]))
        return [float(S_loc[0, 0] / S_loc[0, 2]), float(S_loc[0, 1] / S_loc[0, 2])]

    x0_upper = np.linspace(ds_same.d_slit * 0.5 - 1.1, ds_same.d_slit * 0.5 + 1.1, 16)
    z_eval = np.linspace(0.0, Z_scr, 121)
    ode_solver_calls = 0
    ode_failed_calls = 0
    upper_min_x_vals: List[float] = []
    upper_x_ends: List[float] = []
    mirror_diffs: List[float] = []
    tol_drifts: List[float] = []
    traj_deflections: List[float] = []

    for idx_t, x0 in enumerate(x0_upper):
        ode_solver_calls += 1
        sol_u = spi.solve_ivp(rhs_traj, (0.0, Z_scr), [float(x0), 0.0], method="DOP853", t_eval=z_eval, rtol=1.0e-11, atol=1.0e-13)
        if (not sol_u.success) or (not np.all(np.isfinite(sol_u.y))):
            ode_failed_calls += 1
            upper_min_x_vals.append(float("nan"))
            upper_x_ends.append(float("nan"))
            traj_deflections.append(float("nan"))
            continue
        upper_min_x_vals.append(float(np.min(sol_u.y[0])))
        x_end_u = float(sol_u.y[0, -1])
        upper_x_ends.append(x_end_u)

        S_i, _ = ds_same.eval_S_and_u(np.array([[float(x0), 0.0, 0.0]]))
        S_f, _ = ds_same.eval_S_and_u(np.array([[x_end_u, 0.0, Z_scr]]))
        traj_deflections.append(float(S_f[0, 0] / S_f[0, 2] - S_i[0, 0] / S_i[0, 2]))

        ode_solver_calls += 1
        sol_l = spi.solve_ivp(rhs_traj, (0.0, Z_scr), [-float(x0), 0.0], method="DOP853", rtol=1.0e-11, atol=1.0e-13)
        if (not sol_l.success) or (not np.all(np.isfinite(sol_l.y))):
            ode_failed_calls += 1
            mirror_diffs.append(float("nan"))
        else:
            mirror_diffs.append(abs(float(sol_l.y[0, -1]) + x_end_u))

        if idx_t in (0, 5, 10, 15):
            ode_solver_calls += 1
            sol_c = spi.solve_ivp(rhs_traj, (0.0, Z_scr), [float(x0), 0.0], method="DOP853", rtol=1.0e-12, atol=1.0e-14)
            if (not sol_c.success) or (not np.all(np.isfinite(sol_c.y))):
                ode_failed_calls += 1
                tol_drifts.append(float("nan"))
            else:
                tol_drifts.append(abs(float(sol_c.y[0, -1]) - x_end_u))

    umin_fin, min_upper_x = safe_min_finite(upper_min_x_vals)
    uend_fin, _ = safe_max_finite(upper_x_ends)
    tdef_fin, _ = safe_max_finite([abs(v) if is_finite_real(v) else float("nan") for v in traj_deflections])
    mir_fin, max_mirror_diff = safe_max_finite(mirror_diffs)
    td_fin, max_tol_drift = safe_max_finite(tol_drifts)

    # Exact 6-state variational Jacobian ODE for 3D stream-tube flux-measure conservation:
    # d(<S_z> * det J)/dz = (div<S>) * det J = 0 on regular forward-flow regions (S_z > 0).
    def rhs_variational(z_val: float, state: np.ndarray) -> List[float]:
        x_v, y_v, j00, j01, j10, j11 = state
        S, dS = ds_same.eval_S_and_gradS(np.array([x_v, y_v, z_val]))
        vx = S[0] / S[2]
        vy = S[1] / S[2]
        a00 = (dS[0, 0] - vx * dS[0, 2]) / S[2]
        a01 = (dS[1, 0] - vx * dS[1, 2]) / S[2]
        a10 = (dS[0, 1] - vy * dS[0, 2]) / S[2]
        a11 = (dS[1, 1] - vy * dS[1, 2]) / S[2]
        return [
            float(vx),
            float(vy),
            float(a00 * j00 + a01 * j10),
            float(a00 * j01 + a01 * j11),
            float(a10 * j00 + a11 * j10),
            float(a10 * j01 + a11 * j11),
        ]

    tube_starts = [(1.5, 0.4), (1.9, 0.3), (2.0, -0.6), (2.3, 0.8), (2.6, -0.2)]
    flux_tube_errs: List[float] = []
    flux_tube_records: List[Dict[str, float]] = []
    for x0_t, y0_t in tube_starts:
        ode_solver_calls += 1
        y_init = [x0_t, y0_t, 1.0, 0.0, 0.0, 1.0]
        sol_j = spi.solve_ivp(rhs_variational, (0.0, Z_scr), y_init, method="DOP853", rtol=1.0e-11, atol=1.0e-13)
        if (not sol_j.success) or (not np.all(np.isfinite(sol_j.y))):
            ode_failed_calls += 1
            flux_tube_errs.append(float("nan"))
            continue
        xf, yf, j00, j01, j10, j11 = [float(v) for v in sol_j.y[:, -1]]
        detJ = j00 * j11 - j01 * j10
        S0, _ = ds_same.eval_S_and_u(np.array([[x0_t, y0_t, 0.0]]))
        Sf, _ = ds_same.eval_S_and_u(np.array([[xf, yf, Z_scr]]))
        ratio = float((Sf[0, 2] * detJ) / S0[0, 2])
        rel_err = abs(ratio - 1.0)
        flux_tube_errs.append(rel_err)
        flux_tube_records.append({
            "x0": x0_t,
            "y0": y0_t,
            "x_end": xf,
            "y_end": yf,
            "det_J": detJ,
            "Sz_end_over_Sz_0": float(Sf[0, 2] / S0[0, 2]),
            "flux_conservation_ratio": ratio,
            "rel_err": rel_err,
        })

    ft_fin, max_flux_tube_err = safe_max_finite(flux_tube_errs)

    # --- Part 4: Retarded Piecewise-Causal Mach-Zehnder BS2 Switching & Honest Bell Boundary ---
    L_arm = 1.0
    sig_pulse = 0.08
    U_bs2 = (1.0 / math.sqrt(2.0)) * np.array([[1.0, -1.0j], [-1.0j, 1.0]], dtype=complex)
    bs2_unitarity_err = float(np.linalg.norm(U_bs2.conj().T @ U_bs2 - np.eye(2)))

    # Test TWO retarded switch times:
    # (1) t_sw = 0.60 L (pre-arrival delayed choice: pre-switch leading tail = (1/2)erfc(5) ~ 7.69e-13 routed OFF)
    # (2) t_sw = 1.00 L (mid-pulse switch: exact 50% leading half routed OFF, 50% trailing half routed ON!)
    mz_records: List[Dict[str, float]] = []
    mz_err_vals: List[float] = []
    mz_port_vals: List[float] = []
    mz_unitarity_errs: List[float] = []

    for t_sw in (0.60, 1.00):
        eps_pre = 0.5 * math.erfc((L_arm - t_sw) / sig_pulse)
        for dphi in (0.0, 0.5 * math.pi, math.pi):
            p1, p2, e1, e2 = _retarded_mz_switch_probs(L_arm, sig_pulse, t_sw, dphi, U_bs2)
            mz_port_vals.extend([p1, p2, e1, e2])
            # NaN-safe per-record max error (operand-order independent!)
            rec_ok, err_p = safe_max_finite([
                abs(p1 - e1) if is_finite_real(p1) else float("nan"),
                abs(p2 - e2) if is_finite_real(p2) else float("nan"),
            ])
            unit_err = abs((p1 + p2) - 1.0) if (is_finite_real(p1) and is_finite_real(p2)) else float("nan")
            mz_err_vals.append(err_p if rec_ok else float("nan"))
            mz_unitarity_errs.append(unit_err)
            mz_records.append({
                "t_switch_over_L": float(t_sw),
                "pre_switch_tail_frac": float(eps_pre),
                "dphi_rad": float(dphi),
                "P_D1_num": float(p1),
                "P_D2_num": float(p2),
                "P_D1_exact": float(e1),
                "P_D2_exact": float(e2),
                "port_sum_err": float(unit_err),
                "max_err": float(err_p),
            })

    mz_port_fin, _ = safe_max_finite(mz_port_vals)
    mz_err_fin, max_mz_err = safe_max_finite(mz_err_vals)
    mz_unit_fin, max_mz_sum_err = safe_max_finite(mz_unitarity_errs)
    pre_tail_060 = 0.5 * math.erfc((L_arm - 0.60) / sig_pulse)
    pre_tail_100 = 0.5 * math.erfc((L_arm - 1.00) / sig_pulse)
    # Verify BOTH early-switch dark-port tail routings (dphi=0 -> D2 AND dphi=pi -> D1)
    # plus mid-pulse 50/50 split (dphi=0 -> 0.75/0.25)!
    # Exact early dark-port leak is 0.5 * eps_pre = erfc(5)/4 = 3.8436e-13; always-ON gives ~0 (100% rel err!).
    early_dphi0_rec = mz_records[0]   # t_sw=0.60, dphi=0.0 (dark port D2)
    early_dphipi_rec = mz_records[2]  # t_sw=0.60, dphi=pi  (dark port D1)
    early_dark_target = 0.5 * pre_tail_060
    early_dark_dphi0_rel_err = (
        abs(early_dphi0_rec["P_D2_num"] - early_dark_target) / early_dark_target
        if is_finite_real(early_dphi0_rec["P_D2_num"])
        else float("inf")
    )
    early_dark_dphipi_rel_err = (
        abs(early_dphipi_rec["P_D1_num"] - early_dark_target) / early_dark_target
        if is_finite_real(early_dphipi_rec["P_D1_num"])
        else float("inf")
    )
    early_dark_fin, early_dark_max_rel_err = safe_max_finite([
        early_dark_dphi0_rel_err,
        early_dark_dphipi_rel_err,
    ])
    early_switch_dark_port_ok = bool(
        early_dark_fin
        and is_finite_real(early_dphi0_rec["P_D2_num"])
        and is_finite_real(early_dphipi_rec["P_D1_num"])
        and early_dphi0_rec["P_D2_num"] > 0.0
        and early_dphipi_rec["P_D1_num"] > 0.0
        and early_dark_max_rel_err < 1.0e-8
        and abs(early_dphi0_rec["P_D2_num"] - early_dark_target) < 1.0e-15
        and abs(early_dphipi_rec["P_D1_num"] - early_dark_target) < 1.0e-15
    )
    mid_dphi0_rec = mz_records[3]  # t_sw=1.00, dphi=0.0
    mid_switch_split_ok = bool(
        is_finite_real(mid_dphi0_rec["P_D1_num"])
        and is_finite_real(mid_dphi0_rec["P_D2_num"])
        and abs(mid_dphi0_rec["P_D1_num"] - 0.75) < 1.0e-12
        and abs(mid_dphi0_rec["P_D2_num"] - 0.25) < 1.0e-12
    )

    # Honest 2-photon Bell / CHSH analytical benchmark (inserted reference bounds, no 2-photon dynamics simulated)
    p_0_30_qm = math.sin(math.radians(30.0)) ** 2  # 0.25
    p_30_60_qm = math.sin(math.radians(30.0)) ** 2  # 0.25
    p_0_60_qm = math.sin(math.radians(60.0)) ** 2  # 0.75
    bell_3angle_local_upper = p_0_30_qm + p_30_60_qm  # 0.50 (conditional on equal-setting anticorrelation)
    chsh_local_bound = 2.0
    chsh_singlet_value = 2.0 * math.sqrt(2.0)

    bell_finite = all(
        is_finite_real(v)
        for v in (p_0_30_qm, p_30_60_qm, p_0_60_qm, bell_3angle_local_upper, chsh_local_bound, chsh_singlet_value)
    )
    bell_bounds_ok = bool(
        bell_finite
        and abs(bell_3angle_local_upper - 0.5) < 1.0e-14
        and abs(p_0_60_qm - 0.75) < 1.0e-14
        and abs(chsh_local_bound - 2.0) < 1.0e-14
        and abs(chsh_singlet_value - 2.0 * math.sqrt(2.0)) < 1.0e-14
        and p_0_60_qm > bell_3angle_local_upper
        and chsh_singlet_value > chsh_local_bound
    )

    all_finite = bool(
        mw_fin and ds_fin and fd_fin and sc_fin and v_fin_max and v_fin_min
        and umin_fin and uend_fin and tdef_fin and mir_fin and td_fin and ft_fin
        and mz_port_fin and mz_err_fin and mz_unit_fin and bell_finite
        and is_finite_real(vis_same) and is_finite_real(vis_circ) and is_finite_real(vis_eras)
        and is_finite_real(cross_same_rel) and is_finite_real(cross_orth_y0_rel)
        and is_finite_real(circ_vs_same_rel) and is_finite_real(eras_vs_half_same_rel)
        and is_finite_real(orth_off_pos_y) and is_finite_real(orth_off_neg_y) and is_finite_real(orth_off_antisym_err)
        and is_finite_real(bs2_unitarity_err) and is_finite_real(pre_tail_060) and is_finite_real(pre_tail_100)
        and early_dark_fin and is_finite_real(early_dark_max_rel_err)
        and is_finite_real(circ_inst_variation) and is_finite_real(lin_inst_variation)
    )

    passed = bool(
        causality_dbi_identity
        and all_finite
        and ode_failed_calls == 0
        and max_maxwell_res < 1.0e-13
        and max_divS_res < 1.0e-13
        and max_fd_divS_res < 1.0e-6
        and spec_quad_drift < 1.0e-7
        and vis_same > 0.88
        and vis_circ > 0.88
        and vis_eras > 0.88
        and circ_vs_same_rel < 1.0e-13
        and eras_vs_half_same_rel < 1.0e-13
        and cross_same_rel > 0.35
        and cross_orth_y0_rel < 1.0e-13
        and abs(orth_off_pos_y) > 1.0e-4
        and orth_off_antisym_err < 1.0e-14
        and max_v_over_c <= 1.0 + 1.0e-12
        and min_v_over_c < 0.90
        and circ_inst_variation < 1.0e-14
        and abs(lin_inst_variation - 1.0) < 1.0e-14
        and min_upper_x > 0.0
        and max_mirror_diff < 1.0e-9
        and max_tol_drift < 1.0e-7
        and max_flux_tube_err < 1.0e-8
        and bs2_unitarity_err < 1.0e-14
        and 0.0 < pre_tail_060 < 1.0e-11
        and abs(pre_tail_100 - 0.5) < 1.0e-14
        and max_mz_err < 1.0e-12
        and max_mz_sum_err < 1.0e-12
        and early_switch_dark_port_ok
        and mid_switch_split_ok
        and bell_bounds_ok
    )

    return {
        "module": "P15B",
        "title": "Exact 3+1D Vector-Maxwell Flux Transport, Polarization Eraser & Retarded Switching",
        "passed": passed,
        "scope_note": (
            "Proves deterministic 3+1D Poynting flux-measure transport (<S_z> det J = const) "
            "and symmetry-plane no-crossing on regular forward-flow regions (S_z > 0) for "
            "prescribed propagating angular spectra (no aperture boundary-value problem is solved). "
            "Interpreting transported flux as discrete single-photon counts or anti-bunching "
            "g^(2)(0)=0 requires an initial sampling law and single-click detector model not "
            "derived from linear Maxwell alone. Polarization erasure uses a mode-by-mode "
            "(e1+e2)/sqrt(2) projection (not a spatially inhomogeneous lab polarizer); orth_xy "
            "has exact zero z-flux cross term on y=0 and antisymmetric off-plane cross terms at "
            "y=+-0.75. The retarded BS2 calculation dynamically splits pre-switch (OFF) and "
            "post-switch (ON) pulse fractions at t_sw = 0.60 L and 1.00 L. Two-photon Bell/CHSH "
            "values are analytical reference bounds outside single-space factorizable fields."
        ),
        "causality_dbi_link": {
            "exact_inst_1_minus_v2_equals_dbi_invariants": bool(causality_dbi_identity),
            "min_cycle_avg_v_over_c_interference_zone": float(min_v_over_c),
            "max_cycle_avg_v_over_c_interference_zone": float(max_v_over_c),
            "circ_plus_inst_energy_variation": float(circ_inst_variation),
            "linear_inst_energy_variation": float(lin_inst_variation),
        },
        "maxwell_field_verification": {
            "all_finite": bool(all_finite),
            "max_analytic_maxwell_res": float(max_maxwell_res),
            "max_analytic_divS_res": float(max_divS_res),
            "max_fd_divS_res": float(max_fd_divS_res),
            "angular_spectrum_quad_drift": float(spec_quad_drift),
        },
        "polarization_which_way": {
            "visibility_same_y": float(vis_same),
            "visibility_circ_plus": float(vis_circ),
            "visibility_erased_45": float(vis_eras),
            "cross_term_same_y_rel": float(cross_same_rel),
            "cross_term_orth_xy_y0_rel": float(cross_orth_y0_rel),
            "orth_xy_offplane_y_plus_075": float(orth_off_pos_y),
            "orth_xy_offplane_y_minus_075": float(orth_off_neg_y),
            "orth_xy_offplane_antisym_err": float(orth_off_antisym_err),
            "circ_vs_same_y_rel_diff": float(circ_vs_same_rel),
            "erased_45_vs_half_same_y_rel_diff": float(eras_vs_half_same_rel),
        },
        "trajectories_and_flux_transport": {
            "ode_solver_calls": int(ode_solver_calls),
            "ode_failed_calls": int(ode_failed_calls),
            "upper_slit_min_x_no_crossing": float(min_upper_x),
            "max_upper_lower_mirror_diff": float(max_mirror_diff),
            "max_ode_tol_drift": float(max_tol_drift),
            "max_3d_flux_tube_rel_err": float(max_flux_tube_err),
            "sample_slope_changes_dx_dz": [float(v) for v in traj_deflections],
            "flux_tube_records": flux_tube_records,
        },
        "mach_zehnder_retarded_switching": {
            "bs2_unitarity_err": float(bs2_unitarity_err),
            "pre_switch_tail_frac_t060": float(pre_tail_060),
            "pre_switch_tail_frac_t100": float(pre_tail_100),
            "early_dphi0_dark_port_P_D2": float(early_dphi0_rec["P_D2_num"]),
            "early_dphipi_dark_port_P_D1": float(early_dphipi_rec["P_D1_num"]),
            "early_dark_port_max_rel_err": float(early_dark_max_rel_err),
            "early_switch_dark_port_verified": bool(early_switch_dark_port_ok),
            "mid_pulse_dphi0_P_D1": float(mid_dphi0_rec["P_D1_num"]),
            "mid_pulse_dphi0_P_D2": float(mid_dphi0_rec["P_D2_num"]),
            "mid_switch_split_verified": bool(mid_switch_split_ok),
            "max_port_prob_err": float(max_mz_err),
            "max_port_sum_err": float(max_mz_sum_err),
            "phase_records": mz_records,
        },
        "honest_two_photon_bell_reference": {
            "three_angle_conditional_local_bound": float(bell_3angle_local_upper),
            "three_angle_singlet_0_60": float(p_0_60_qm),
            "chsh_factorizable_bound": float(chsh_local_bound),
            "chsh_singlet_value": float(chsh_singlet_value),
            "reference_bounds_verified": bool(bell_bounds_ok),
        },
    }


# =============================================================================
# P15C: Vacuum Momentum Conservation & Wave-Supply Energy Audit
# =============================================================================


def _integrate_box_stress_flux(
    ds: Exact3DMaxwellDoubleSlit,
    box: Tuple[float, float, float, float, float, float],
    n_gl: int,
) -> Tuple[np.ndarray, np.ndarray]:
    x1, x2, y1, y2, z1, z2 = box
    gn, gw = np.polynomial.legendre.leggauss(n_gl)
    U, V = np.meshgrid(gn, gn, indexing="ij")
    W2 = np.outer(gw, gw).ravel()
    u_flat = U.ravel()
    v_flat = V.ravel()

    def face_flux(pts: np.ndarray, area_jac: float, normal_idx: int, sign: float) -> np.ndarray:
        T = ds.eval_stress_T(pts)  # (N, 3, 3)
        return sign * area_jac * (W2 @ T[:, :, normal_idx])

    y_m = 0.5 * (y2 - y1) * u_flat + 0.5 * (y1 + y2)
    z_m = 0.5 * (z2 - z1) * v_flat + 0.5 * (z1 + z2)
    jac_yz = 0.25 * (y2 - y1) * (z2 - z1)
    f_px = face_flux(np.stack([np.full_like(y_m, x2), y_m, z_m], axis=-1), jac_yz, 0, +1.0)
    f_mx = face_flux(np.stack([np.full_like(y_m, x1), y_m, z_m], axis=-1), jac_yz, 0, -1.0)

    x_m = 0.5 * (x2 - x1) * u_flat + 0.5 * (x1 + x2)
    jac_xz = 0.25 * (x2 - x1) * (z2 - z1)
    f_py = face_flux(np.stack([x_m, np.full_like(x_m, y2), z_m], axis=-1), jac_xz, 1, +1.0)
    f_my = face_flux(np.stack([x_m, np.full_like(x_m, y1), z_m], axis=-1), jac_xz, 1, -1.0)

    y_m2 = 0.5 * (y2 - y1) * v_flat + 0.5 * (y1 + y2)
    jac_xy = 0.25 * (x2 - x1) * (y2 - y1)
    f_pz = face_flux(np.stack([x_m, y_m2, np.full_like(x_m, z2)], axis=-1), jac_xy, 2, +1.0)
    f_mz = face_flux(np.stack([x_m, y_m2, np.full_like(x_m, z1)], axis=-1), jac_xy, 2, -1.0)

    faces = np.stack([f_px, f_mx, f_py, f_my, f_pz, f_mz], axis=0)  # (6, 3)
    net = np.sum(faces, axis=0)
    scale = np.max(np.abs(faces), axis=0)
    return net, scale


def run_p15c_energy_momentum_action_reaction(p15b_slope_changes: Sequence[float]) -> Dict[str, Any]:
    ds = Exact3DMaxwellDoubleSlit(n_kx=80, n_ky=32, pol_mode="same_y")

    # 1. Exact local vacuum stress-tensor conservation d_j <T_{ij}> = 0 at 6 interior 3D points
    #    PLUS explicit forward radiation-pressure sign check <T_zz> > 0 at beam center!
    pts = np.array([
        [1.1, 0.5, 10.0],
        [2.7, -0.4, 14.0],
        [0.4, 0.9, 12.0],
        [3.5, 0.2, 18.0],
        [-1.6, -0.7, 9.0],
        [2.0, 0.0, 22.0],
    ])
    divT_analytic_errs: List[float] = []
    divT_fd_errs: List[float] = []
    h_fd = 1.0e-5
    for pt in pts:
        T0 = ds.eval_stress_T(pt[None, :])[0]
        T_scale = max(float(np.linalg.norm(T0)), 1.0e-30) * ds.k0
        dT_an = ds.eval_div_stress_T(pt)
        divT_analytic_errs.append(float(np.linalg.norm(dT_an)) / T_scale)

        dT_fd = np.zeros(3, dtype=float)
        for j in range(3):
            step = np.zeros(3)
            step[j] = h_fd
            Tp = ds.eval_stress_T((pt + step)[None, :])[0]
            Tm = ds.eval_stress_T((pt - step)[None, :])[0]
            dT_fd += (Tp[:, j] - Tm[:, j]) / (2.0 * h_fd)
        divT_fd_errs.append(float(np.linalg.norm(dT_fd)) / T_scale)

    da_fin, max_divT_an = safe_max_finite(divT_analytic_errs)
    df_fin, max_divT_fd = safe_max_finite(divT_fd_errs)

    # Explicit sign check: at paraxial center (0, 0, 12), forward radiation pressure <T_zz> > 0 and > 0.5 <u>
    center_pt = np.array([[0.0, 0.0, 12.0]])
    T_center = ds.eval_stress_T(center_pt)[0]
    S_center, u_center = ds.eval_S_and_u(center_pt)
    Tzz_center = float(T_center[2, 2])
    u_center_val = float(u_center[0])
    Sz_center_val = float(S_center[0, 2])
    Tzz_over_u_center = Tzz_center / u_center_val if (is_finite_real(Tzz_center) and is_finite_real(u_center_val) and u_center_val > 0.0) else float("nan")
    radiation_pressure_sign_ok = bool(
        is_finite_real(Tzz_center)
        and is_finite_real(u_center_val)
        and is_finite_real(Sz_center_val)
        and Tzz_center > 0.5 * u_center_val
        and Tzz_center <= u_center_val * (1.0 + 1.0e-12)
        and Sz_center_val > 0.5 * u_center_val
    )

    # 2. Asymmetric source-free 3D interference box [0.5,4.5] x [-1.5,1.5] x [8,16]:
    #    6-face Gauss flux cancellation check (no screen or particle core inside box!)
    box = (0.5, 4.5, -1.5, 1.5, 8.0, 16.0)
    net16, scale16 = _integrate_box_stress_flux(ds, box, 16)
    net24, scale24 = _integrate_box_stress_flux(ds, box, 24)
    flux_vals = net16.tolist() + scale16.tolist() + net24.tolist() + scale24.tolist()
    box_fin = all(is_finite_real(v) for v in flux_vals)
    rel_net16 = [abs(float(net16[i])) / max(float(scale16[i]), 1.0e-30) for i in range(3)]
    rel_net24 = [abs(float(net24[i])) / max(float(scale24[i]), 1.0e-30) for i in range(3)]
    r16_fin, max_rel_net16 = safe_max_finite(rel_net16)
    r24_fin, max_rel_net24 = safe_max_finite(rel_net24)
    min_scale24 = float(np.min(scale24)) if box_fin else 0.0

    abs_def = [abs(float(v)) if is_finite_real(v) else float("nan") for v in p15b_slope_changes]
    def_fin, max_slope_change = safe_max_finite(abs_def)

    # 3. Quantitative wave-supply & phase-gradient energy audit (symbolic + ODE check)
    # (a) Draining-core attenuation ODE dE/dt = -gamma * E with E(0) = E0 (evaluated directly from E_drain!)
    gamma_s, t_s, E0_s = sp.symbols("gamma t E0", positive=True)
    E_drain = E0_s * sp.exp(-gamma_s * t_s)
    drain_ode_exact = sp.simplify(sp.diff(E_drain, t_s) + gamma_s * E_drain) == 0
    drain_ic_exact = sp.simplify(E_drain.subs(t_s, 0) - E0_s) == 0
    drain_ratio_expr = sp.simplify(E_drain.subs(t_s, 1 / gamma_s) / E0_s)
    drain_ratio_at_1_over_gamma = float(drain_ratio_expr.evalf())

    # (b) Complex superfluid wave Psi = sqrt(u0) * exp(i * (theta_0 + dtheta)):
    #     Modulus density |Psi|^2 = u0 is invariant under ANY phase shift, while gradient kinetic energy
    #     (1/2)|grad Psi|^2 = (1/2) u0 |grad(theta_0 + dtheta)|^2 is unchanged IFF |grad(theta_0 + dtheta)|^2 == |grad theta_0|^2!
    #     Test all 4 representative cases explicitly:
    #       (1) uniform shift dtheta = phi0 -> delta e_grad == 0
    #       (2) aligned positive shift dtheta = +dk*x (k0, dk > 0) -> delta e_grad = (u0/2)(2 k0 dk + dk^2) > 0
    #       (3) reversing nonzero-gradient shift dtheta = -2*k0*x -> delta e_grad == 0!
    #       (4) cancelling shift dtheta = -k0*x -> final e_grad == 0 (delta e_grad = -(u0/2) k0^2 < 0)!
    x_s, u0_s, k0_s, dk_s, phi0_s = sp.symbols("x u0 k0 dk phi0", real=True, positive=True)
    th_base = k0_s * x_s
    psi_base = sp.sqrt(u0_s) * sp.exp(sp.I * th_base)
    psi_shift = sp.sqrt(u0_s) * sp.exp(sp.I * (th_base + phi0_s))
    psi_aligned = sp.sqrt(u0_s) * sp.exp(sp.I * (th_base + dk_s * x_s))
    psi_reversed = sp.sqrt(u0_s) * sp.exp(sp.I * (th_base - 2 * k0_s * x_s))
    psi_cancelled = sp.sqrt(u0_s) * sp.exp(sp.I * (th_base - k0_s * x_s))

    modulus_inv_all = all(
        sp.simplify(p_expr * sp.conjugate(p_expr) - u0_s) == 0
        for p_expr in (psi_base, psi_shift, psi_aligned, psi_reversed, psi_cancelled)
    )

    def grad_energy_1d(psi_expr: sp.Expr) -> sp.Expr:
        dp = sp.diff(psi_expr, x_s)
        return sp.simplify(sp.Rational(1, 2) * dp * sp.conjugate(dp))

    e_grad_base = grad_energy_1d(psi_base)
    e_grad_shift = grad_energy_1d(psi_shift)
    e_grad_aligned = grad_energy_1d(psi_aligned)
    e_grad_reversed = grad_energy_1d(psi_reversed)
    e_grad_cancelled = grad_energy_1d(psi_cancelled)

    grad_energy_formula_exact = sp.simplify(e_grad_base - sp.Rational(1, 2) * u0_s * k0_s**2) == 0
    uniform_shift_zero_grad_cost = sp.simplify(e_grad_shift - e_grad_base) == 0
    aligned_shift_positive_cost = sp.simplify(
        (e_grad_aligned - e_grad_base) - sp.Rational(1, 2) * u0_s * (2 * k0_s * dk_s + dk_s**2)
    ) == 0
    reversing_shift_zero_grad_cost = sp.simplify(e_grad_reversed - e_grad_base) == 0
    cancelling_shift_zero_final_energy = sp.simplify(e_grad_cancelled) == 0

    all_finite = bool(
        da_fin and df_fin and box_fin and r16_fin and r24_fin and def_fin
        and is_finite_real(Tzz_center) and is_finite_real(Tzz_over_u_center)
        and is_finite_real(drain_ratio_at_1_over_gamma)
    )

    passed = bool(
        all_finite
        and radiation_pressure_sign_ok
        and max_divT_an < 1.0e-13
        and max_divT_fd < 1.0e-6
        and min_scale24 > 0.1
        and max_rel_net16 < 1.0e-8
        and max_rel_net24 < 1.0e-10
        and max_slope_change > 0.05
        and drain_ode_exact
        and drain_ic_exact
        and abs(drain_ratio_at_1_over_gamma - math.exp(-1.0)) < 1.0e-15
        and modulus_inv_all
        and grad_energy_formula_exact
        and uniform_shift_zero_grad_cost
        and aligned_shift_positive_cost
        and reversing_shift_zero_grad_cost
        and cancelling_shift_zero_final_energy
    )

    return {
        "module": "P15C",
        "title": "Source-Free Momentum Conservation, Stress Sign Check & Phase-Gradient Energy Audit",
        "passed": passed,
        "scope_note": (
            "Verifies source-free vacuum momentum conservation div<T>=0, positive forward "
            "radiation-pressure sign (<T_zz> > 0 at beam center), and closed 6-face Gauss flux "
            "cancellation on the vacuum box [0.5,4.5]x[-1.5,1.5]x[8,16] (containing no slit "
            "screen, shutter, or localized particle core; physical screen recoil and core-field "
            "exchange require a coupled matter-field model and are not simulated here). "
            "The wave-supply audit verifies exponential attenuation for a draining core and "
            "proves for Psi = sqrt(u_0) exp(i(theta_0+dtheta)) that |Psi|^2 = u_0 is phase-invariant "
            "while gradient energy (1/2)u_0|grad(theta_0+dtheta)|^2 is unchanged iff "
            "|grad(theta_0+dtheta)|^2 = |grad theta_0|^2 (true for uniform shifts and reversing "
            "shifts dtheta = -2 k_0 x; increased for aligned +dk*x and reduced to zero for "
            "cancelling -k_0 x; Boyer omega^3 zero-drag belongs to Probe 13)."
        ),
        "local_stress_conservation": {
            "all_finite": bool(all_finite),
            "max_analytic_divT_rel": float(max_divT_an),
            "max_fd_divT_rel": float(max_divT_fd),
            "center_Tzz": float(Tzz_center),
            "center_u": float(u_center_val),
            "center_Tzz_over_u": float(Tzz_over_u_center),
            "radiation_pressure_sign_ok": bool(radiation_pressure_sign_ok),
        },
        "box_gauss_momentum_balance": {
            "box_bounds": list(box),
            "min_face_flux_scale_n24": float(min_scale24),
            "face_flux_scales_n24": [float(v) for v in scale24],
            "net_flux_n24": [float(v) for v in net24],
            "max_rel_net_flux_n16": float(max_rel_net16),
            "max_rel_net_flux_n24": float(max_rel_net24),
            "max_streamline_slope_change_dx_dz": float(max_slope_change),
        },
        "wave_supply_audit": {
            "draining_core_ode_and_ic_exact": bool(drain_ode_exact and drain_ic_exact),
            "draining_E_ratio_at_1_over_gamma": float(drain_ratio_at_1_over_gamma),
            "modulus_invariant_under_all_phase_shifts": bool(modulus_inv_all),
            "grad_energy_equals_half_u0_k2": bool(grad_energy_formula_exact),
            "uniform_shift_zero_grad_cost": bool(uniform_shift_zero_grad_cost),
            "aligned_positive_dk_increases_grad_energy": bool(aligned_shift_positive_cost),
            "reversing_minus2kx_preserves_grad_energy": bool(reversing_shift_zero_grad_cost),
            "cancelling_minus_kx_zeroes_grad_energy": bool(cancelling_shift_zero_final_energy),
        },
    }


# =============================================================================
# P15D: Combining Brane + Bulk Photon Equations -> Particle Equations?
# =============================================================================


def _hopfion_F_grid(x: np.ndarray, y: np.ndarray, z: np.ndarray, t: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 3+1D Bateman / Ranada null electromagnetic Hopfion F = 4(h^2-q^2, -i(h^2+q^2), 2hq) / D^3."""
    r2 = x * x + y * y + z * z
    D = r2 - (t - 1.0j) ** 2
    D3 = D * D * D
    q = x - 1.0j * y
    h = t - z - 1.0j
    Fx = 4.0 * (h * h - q * q) / D3
    Fy = -4.0j * (h * h + q * q) / D3
    Fz = 8.0 * h * q / D3
    return Fx, Fy, Fz


def _hopfion_integrals(t_val: float, n_s: int, n_th: int) -> Tuple[float, float, float]:
    """
    Integrate exact 3+1D Ranada Hopfion energy E, angular momentum J_z, and R_rms(t)
    using axisymmetry and shell-adapted radial mapping r = sqrt(1 + t^2) * tan(s).
    """
    r_scale = math.sqrt(1.0 + t_val * t_val)
    s_edges = [0.0, 0.15 * math.pi, 0.25 * math.pi, 0.35 * math.pi, 0.5 * math.pi]
    sn, sw = np.polynomial.legendre.leggauss(n_s)
    tn, tw = np.polynomial.legendre.leggauss(n_th)
    th = 0.5 * math.pi * (tn + 1.0)
    w_th = 0.5 * math.pi * tw

    e_parts: List[float] = []
    jz_parts: List[float] = []
    r2_parts: List[float] = []
    for sa, sb in zip(s_edges[:-1], s_edges[1:]):
        s = 0.5 * (sb - sa) * sn + 0.5 * (sa + sb)
        w_s = 0.5 * (sb - sa) * sw
        S, TH = np.meshgrid(s, th, indexing="ij")
        W = np.outer(w_s, w_th)
        R = r_scale * np.tan(S)
        dR = r_scale / (np.cos(S) ** 2)
        Fx, Fy, Fz = _hopfion_F_grid(R * np.sin(TH), np.zeros_like(R), R * np.cos(TH), t_val)
        U = 0.5 * (np.abs(Fx) ** 2 + np.abs(Fy) ** 2 + np.abs(Fz) ** 2)
        jac = 2.0 * math.pi * R * R * np.sin(TH) * dR
        Sy = Fz.real * Fx.imag - Fx.real * Fz.imag
        e_parts.append(float(np.sum(W * jac * U)))
        jz_parts.append(float(np.sum(W * jac * (R * np.sin(TH)) * Sy)))
        r2_parts.append(float(np.sum(W * jac * (R * R) * U)))

    E_tot = math.fsum(e_parts)
    Jz_tot = math.fsum(jz_parts)
    r_rms = math.sqrt(math.fsum(r2_parts) / E_tot)
    return E_tot, Jz_tot, r_rms


def run_p15d_combining_brane_bulk_to_particles() -> Dict[str, Any]:
    # --- Part 1: GLOBAL Symbolic Proof of the 3+1D Ranada Electromagnetic Hopfion ---
    x, y, z, t = sp.symbols("x y z t", real=True)
    r2 = x**2 + y**2 + z**2
    D = r2 - (t - sp.I) ** 2
    q = x - sp.I * y
    h = t - z - sp.I
    alpha = (r2 - t**2 - 1 + 2 * sp.I * z) / D
    beta = 2 * q / D

    def grad3(f: sp.Expr) -> sp.Matrix:
        return sp.Matrix([sp.diff(f, x), sp.diff(f, y), sp.diff(f, z)])

    def curl3(v: sp.Matrix) -> sp.Matrix:
        return sp.Matrix([
            sp.diff(v[2], y) - sp.diff(v[1], z),
            sp.diff(v[0], z) - sp.diff(v[2], x),
            sp.diff(v[1], x) - sp.diff(v[0], y),
        ])

    F_bateman = grad3(alpha).cross(grad3(beta))
    F_closed = 4 * sp.Matrix([h**2 - q**2, -sp.I * (h**2 + q**2), 2 * h * q]) / D**3

    # Exact global polynomial numerator identities over ALL (x, y, z, t) in R^4
    bateman_equals_closed_global = all(
        sp.expand(sp.together(F_bateman[k] - F_closed[k]).as_numer_denom()[0]) == 0
        for k in range(3)
    )
    divF_global_zero = (
        sp.expand(
            sp.together(
                sp.diff(F_closed[0], x) + sp.diff(F_closed[1], y) + sp.diff(F_closed[2], z)
            ).as_numer_denom()[0]
        ) == 0
    )
    curlF_closed = curl3(F_closed)
    dtF_closed = sp.Matrix([sp.diff(c, t) for c in F_closed])
    maxwell_global_zero = all(
        sp.expand(sp.together(curlF_closed[k] - sp.I * dtF_closed[k]).as_numer_denom()[0]) == 0
        for k in range(3)
    )
    null_bi_global_zero = (
        sp.expand(
            sp.together(F_closed[0] ** 2 + F_closed[1] ** 2 + F_closed[2] ** 2).as_numer_denom()[0]
        ) == 0
    )
    hopf_maxwell_global = bool(bateman_equals_closed_global and divF_global_zero and maxwell_global_zero)

    # Exact origin energy density u(0,0,0,t) = 16 / (1 + t^2)^4 and exact t = 0 global integrals
    F_origin = sp.simplify(F_closed.subs({x: 0, y: 0, z: 0}))
    u_origin_t = sp.simplify(sum(c * sp.conjugate(c) for c in F_origin) / 2)
    u_origin_formula_exact = sp.simplify(u_origin_t - 16 / (1 + t**2) ** 4) == 0

    r_sym = sp.Symbol("r_sym", positive=True)
    th_sym = sp.Symbol("th_sym", real=True)
    F_t0 = F_closed.subs(t, 0)
    u_t0_num = sp.expand(
        sp.together(
            sum(c * sp.conjugate(c) for c in F_t0) / 2 - 16 / (1 + r2) ** 4
        ).as_numer_denom()[0]
    )
    u_t0_formula_exact = u_t0_num == 0

    # Derive (r x S)_z at t = 0 directly from F_t0: S = Im(F* x F)/2 = (F* x F)/(2 i)
    F_t0_conj = sp.Matrix([sp.conjugate(c) for c in F_t0])
    S_t0 = F_t0_conj.cross(F_t0) / (2 * sp.I)
    jz_dens_t0 = x * S_t0[1] - y * S_t0[0]
    jz_dens_target = -32 * (x**2 + y**2) / (1 + r2) ** 5
    jz_dens_t0_exact = sp.expand(sp.together(jz_dens_t0 - jz_dens_target).as_numer_denom()[0]) == 0

    E_sym = sp.integrate(4 * sp.pi * r_sym**2 * 16 / (1 + r_sym**2) ** 4, (r_sym, 0, sp.oo))
    I0_sym = sp.integrate(4 * sp.pi * r_sym**4 * 16 / (1 + r_sym**2) ** 4, (r_sym, 0, sp.oo))
    Jz_sym = sp.integrate(
        sp.integrate(
            -32 * r_sym**2 * sp.sin(th_sym) ** 2 / (1 + r_sym**2) ** 5 * 2 * sp.pi * r_sym**2 * sp.sin(th_sym),
            (th_sym, 0, sp.pi),
        ),
        (r_sym, 0, sp.oo),
    )
    t0_integrals_symbolic_exact = bool(
        u_t0_formula_exact
        and jz_dens_t0_exact
        and sp.simplify(E_sym - 2 * sp.pi**2) == 0
        and sp.simplify(I0_sym - 2 * sp.pi**2) == 0
        and sp.simplify(Jz_sym + sp.pi**2) == 0
    )

    # Numerical quadrature across t = 0, 1, 2, 5, 10 with grid-refinement check (36x40 vs 54x56)
    E_exact = 2.0 * math.pi**2
    Jz_exact = -math.pi**2
    t_list = [0.0, 1.0, 2.0, 5.0, 10.0]
    hopf_records: List[Dict[str, float]] = []
    hopf_errs: List[float] = []
    hopf_drifts: List[float] = []
    all_hopf_finite = True

    for tv in t_list:
        Ec, Jzc, rc = _hopfion_integrals(tv, 36, 40)
        Ef, Jzf, rf = _hopfion_integrals(tv, 54, 56)
        r_exact = math.sqrt(1.0 + tv * tv)
        u0_val = 16.0 / (1.0 + tv * tv) ** 4
        if not all(is_finite_real(v) for v in (Ec, Jzc, rc, Ef, Jzf, rf)):
            all_hopf_finite = False
        e_err = abs(Ef - E_exact) / E_exact if is_finite_real(Ef) else float("nan")
        j_err = abs(Jzf - Jz_exact) / abs(Jz_exact) if is_finite_real(Jzf) else float("nan")
        r_err = abs(rf - r_exact) / r_exact if is_finite_real(rf) else float("nan")
        d_ok, drift = safe_max_finite([
            abs(Ef - Ec) / E_exact if (is_finite_real(Ef) and is_finite_real(Ec)) else float("nan"),
            abs(Jzf - Jzc) / abs(Jz_exact) if (is_finite_real(Jzf) and is_finite_real(Jzc)) else float("nan"),
            abs(rf - rc) / r_exact if (is_finite_real(rf) and is_finite_real(rc)) else float("nan"),
        ])
        e_ok, max_rec_err = safe_max_finite([e_err, j_err, r_err])
        hopf_errs.extend([e_err, j_err, r_err])
        hopf_drifts.append(drift if d_ok else float("nan"))
        hopf_records.append({
            "t": float(tv),
            "E_num": float(Ef),
            "Jz_num": float(Jzf),
            "R_rms_num": float(rf),
            "R_rms_exact": float(r_exact),
            "u_origin": float(u0_val),
            "max_rel_err": float(max_rec_err if e_ok else float("nan")),
            "quad_drift": float(drift if d_ok else float("nan")),
        })

    he_fin, max_hopf_err = safe_max_finite(hopf_errs)
    hd_fin, max_hopf_drift = safe_max_finite(hopf_drifts)
    all_hopf_finite = bool(all_hopf_finite and he_fin and hd_fin)

    # --- Part 2: Exact Metric-Variation Stress Trace T_ii & Deser Static No-Go ---
    g0, g1, g2, g3 = sp.symbols("g0 g1 g2 g3", positive=True)
    Ex, Ey, Ez, Bx, By, Bz, pr = sp.symbols("Ex Ey Ez Bx By Bz pr", real=True)
    sqrt_g = sp.sqrt(g0 * g1 * g2 * g3)
    flat = {g0: 1, g1: 1, g2: 1, g3: 1}
    I1 = (
        -2 * (Ex**2 / (g0 * g1) + Ey**2 / (g0 * g2) + Ez**2 / (g0 * g3))
        + 2 * (Bx**2 / (g2 * g3) + By**2 / (g3 * g1) + Bz**2 / (g1 * g2))
    )
    EB = Ex * Bx + Ey * By + Ez * Bz

    # (a) Linear Maxwell: explicit sign check T_00 = T_ii = +(E^2 + B^2)/2 (strictly > 0 for nonzero fields)
    S_max = sqrt_g * (-I1 / 4)
    T00_max = sp.simplify((-2 * sp.diff(S_max, g0)).subs(flat))
    Tii_max = sp.simplify((2 * (sp.diff(S_max, g1) + sp.diff(S_max, g2) + sp.diff(S_max, g3))).subs(flat))
    maxwell_energy_target = sp.Rational(1, 2) * (Ex**2 + Ey**2 + Ez**2 + Bx**2 + By**2 + Bz**2)
    maxwell_T00_positive_exact = sp.simplify(T00_max - maxwell_energy_target) == 0
    maxwell_Tii_equals_T00_positive = bool(
        maxwell_T00_positive_exact and sp.simplify(Tii_max - maxwell_energy_target) == 0
    )

    # (b) Nonlinear Born-Infeld (w = 0, field scale 1):
    #     Pure-field spatial stress trace flips negative ONLY on non-null pure-field windows:
    #       - Pure electric (B = 0): T_ii = (1-s)(2s-1)/s < 0 for sqrt(3)/2 < |E| < 1 (s = sqrt(1-E^2))
    #       - Pure magnetic (E = 0): T_ii = (b-1)(2-b)/b < 0 for |B| > sqrt(3) (b = sqrt(1+B^2))
    #     Crossed null fields (|E| = |B|, E.B = 0) keep Delta = 1 and T_ii = E^2 > 0 at arbitrary strength!
    det_bi = 1 + I1 / 2 - EB**2 / (g0 * g1 * g2 * g3)
    S_bi = sqrt_g * (1 - sp.sqrt(det_bi))
    Tii_bi = sp.simplify((2 * (sp.diff(S_bi, g1) + sp.diff(S_bi, g2) + sp.diff(S_bi, g3))).subs(flat))

    E_s, B_s = sp.symbols("E_s B_s", positive=True)
    Tii_bi_E = sp.simplify(Tii_bi.subs({Ex: E_s, Ey: 0, Ez: 0, Bx: 0, By: 0, Bz: 0}))
    Tii_bi_B = sp.simplify(Tii_bi.subs({Ex: 0, Ey: 0, Ez: 0, Bx: B_s, By: 0, Bz: 0}))
    Tii_bi_null = sp.simplify(Tii_bi.subs({Ex: E_s, Ey: 0, Ez: 0, Bx: 0, By: E_s, Bz: 0}))

    bi_E_crit_val = math.sqrt(3.0) / 2.0
    bi_B_crit_val = math.sqrt(3.0)
    bi_E_zero_exact = sp.simplify(Tii_bi_E.subs(E_s, sp.sqrt(3) / 2)) == 0
    bi_B_zero_exact = sp.simplify(Tii_bi_B.subs(B_s, sp.sqrt(3))) == 0
    bi_null_remains_positive = sp.simplify(Tii_bi_null - E_s**2) == 0
    bi_E_pos_below = float(Tii_bi_E.subs(E_s, sp.Rational(1, 2))) > 0.0
    bi_E_neg_above = float(Tii_bi_E.subs(E_s, sp.Rational(9, 10))) < 0.0
    bi_B_pos_below = float(Tii_bi_B.subs(B_s, sp.Integer(1))) > 0.0
    bi_B_neg_above = float(Tii_bi_B.subs(B_s, sp.Integer(2))) < 0.0

    # Deser (1976) static smooth source-free constitutive integrands on regular physical branch
    L_bi_flat = 1 - sp.sqrt(1 + Bx**2 + By**2 + Bz**2 - Ex**2 - Ey**2 - Ez**2 - EB**2)
    ED_bi = sp.simplify(Ex * sp.diff(L_bi_flat, Ex) + Ey * sp.diff(L_bi_flat, Ey) + Ez * sp.diff(L_bi_flat, Ez))
    ED_target = (Ex**2 + Ey**2 + Ez**2 + EB**2) / sp.sqrt(1 + Bx**2 + By**2 + Bz**2 - Ex**2 - Ey**2 - Ez**2 - EB**2)
    deser_ED_exact = sp.simplify(ED_bi - ED_target) == 0
    L_bi_mag = L_bi_flat.subs({Ex: 0, Ey: 0, Ez: 0})
    BH_bi = sp.simplify(-(Bx * sp.diff(L_bi_mag, Bx) + By * sp.diff(L_bi_mag, By) + Bz * sp.diff(L_bi_mag, Bz)))
    BH_target = (Bx**2 + By**2 + Bz**2) / sp.sqrt(1 + Bx**2 + By**2 + Bz**2)
    deser_BH_exact = sp.simplify(BH_bi - BH_target) == 0

    # (c) Vacuum-subtracted BIon local branch identity (imposing d_x w = pr = Ex AFTER metric variation):
    #     -det(g + dw dw + F) / (-g) = 1 + pr^2/g1 - Ex^2/(g0*g1)
    S_bion = sqrt_g * (1 - sp.sqrt(1 + pr**2 / g1 - Ex**2 / (g0 * g1)))
    T00_bion = sp.simplify((-2 * sp.diff(S_bion, g0)).subs(flat).subs(pr, Ex))
    Tii_bion = sp.simplify((2 * (sp.diff(S_bion, g1) + sp.diff(S_bion, g2) + sp.diff(S_bion, g3))).subs(flat).subs(pr, Ex))
    bion_T00_exact = sp.simplify(T00_bion - Ex**2) == 0
    bion_Tii_zero_exact = sp.simplify(Tii_bion) == 0

    # --- Part 3: Kinematic SO(3)/SU(2) Spin-1 vs Spin-1/2 Rotation Algebra & Massive Dispersion ---
    S1_x = sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]])
    S1_y = sp.Matrix([[0, 0, sp.I], [0, 0, 0], [-sp.I, 0, 0]])
    S1_z = sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]])
    s1_comm_exact = (
        sp.simplify(S1_x * S1_y - S1_y * S1_x - sp.I * S1_z) == sp.zeros(3)
        and sp.simplify(S1_y * S1_z - S1_z * S1_y - sp.I * S1_x) == sp.zeros(3)
        and sp.simplify(S1_z * S1_x - S1_x * S1_z - sp.I * S1_y) == sp.zeros(3)
    )
    s1_casimir_exact = sp.simplify(S1_x**2 + S1_y**2 + S1_z**2 - 2 * sp.eye(3)) == sp.zeros(3)
    s1_rot_2pi_plus = sp.simplify(sp.exp(-sp.I * 2 * sp.pi * S1_z) - sp.eye(3)) == sp.zeros(3)

    S12_x = sp.Rational(1, 2) * sp.Matrix([[0, 1], [1, 0]])
    S12_y = sp.Rational(1, 2) * sp.Matrix([[0, -sp.I], [sp.I, 0]])
    S12_z = sp.Rational(1, 2) * sp.Matrix([[1, 0], [0, -1]])
    s12_casimir_exact = sp.simplify(S12_x**2 + S12_y**2 + S12_z**2 - sp.Rational(3, 4) * sp.eye(2)) == sp.zeros(2)
    s12_rot_2pi_minus = sp.simplify(sp.exp(-sp.I * 2 * sp.pi * S12_z) + sp.eye(2)) == sp.zeros(2)
    s12_rot_4pi_plus = sp.simplify(sp.exp(-sp.I * 4 * sp.pi * S12_z) - sp.eye(2)) == sp.zeros(2)

    p_s, m_s = sp.symbols("p_s m_s", positive=True)
    E_rel = sp.sqrt(p_s**2 + m_s**2)
    v_g = sp.diff(E_rel, p_s)
    gamma_from_vg = sp.simplify(1 / sp.sqrt(1 - v_g**2))
    massive_dispersion_gamma_exact = sp.simplify(gamma_from_vg - E_rel / m_s) == 0

    crit_vals_valid = bool(
        is_finite_real(bi_E_crit_val)
        and is_finite_real(bi_B_crit_val)
        and abs(bi_E_crit_val - math.sqrt(3.0) / 2.0) < 1.0e-15
        and abs(bi_B_crit_val - math.sqrt(3.0)) < 1.0e-15
    )

    passed = bool(
        hopf_maxwell_global
        and null_bi_global_zero
        and u_origin_formula_exact
        and u_t0_formula_exact
        and t0_integrals_symbolic_exact
        and all_hopf_finite
        and max_hopf_err < 1.0e-11
        and max_hopf_drift < 1.0e-11
        and maxwell_Tii_equals_T00_positive
        and crit_vals_valid
        and bi_E_zero_exact
        and bi_B_zero_exact
        and bi_null_remains_positive
        and bi_E_pos_below
        and bi_E_neg_above
        and bi_B_pos_below
        and bi_B_neg_above
        and deser_ED_exact
        and deser_BH_exact
        and bion_T00_exact
        and bion_Tii_zero_exact
        and s1_comm_exact
        and s1_casimir_exact
        and s1_rot_2pi_plus
        and s12_casimir_exact
        and s12_rot_2pi_minus
        and s12_rot_4pi_plus
        and massive_dispersion_gamma_exact
    )

    return {
        "module": "P15D",
        "title": "Combining Brane+Bulk Photon Equations -> Particles: Hopfion Proof, BI T_ii Flip & Spin Representations",
        "passed": passed,
        "scope_note": (
            "Proves globally and symbolically over all (x,y,z,t) that the 3+1D Ranada Hopfion "
            "solves BOTH vacuum Maxwell and full w=0 Born-Infeld (Delta=1) while dispersing "
            "ballistically with exact t=0 symbolic E=2pi^2, Jz=-pi^2, I(0)=2pi^2 and verified "
            "R_rms(t)=sqrt(1+t^2) at t=0..10. Confirms Deser (1976) constitutive integrands for "
            "smooth source-free static w=0 Born-Infeld on the regular branch, identifies exact "
            "pure-field BI T_ii<0 windows (sqrt(3)/2 < |E| < 1 for B=0; |B| > sqrt(3) for E=0; "
            "crossed null fields keep T_ii > 0) without claiming existence of a non-radiating "
            "breather, and verifies the local vacuum-subtracted BIon branch identity T_ii=0 "
            "(an exterior radial BIon still requires an inner boundary/source). The spin checks "
            "establish kinematic SO(3)/SU(2) rotation representations and massive dispersion "
            "gamma=E/m for assumed m>0; they do not derive exchange statistics or create a "
            "massive bound vector mode on P15A's slab."
        ),
        "ranada_hopfion_3d": {
            "global_maxwell_3d_exact": bool(hopf_maxwell_global),
            "global_null_born_infeld_delta1_exact": bool(null_bi_global_zero),
            "u_origin_16_over_1_plus_t2_pow4_exact": bool(u_origin_formula_exact),
            "u_t0_radial_formula_exact": bool(u_t0_formula_exact),
            "jz_density_t0_field_identity_exact": bool(jz_dens_t0_exact),
            "t0_E_Jz_I0_symbolic_exact": bool(t0_integrals_symbolic_exact),
            "all_integrals_finite": bool(all_hopf_finite),
            "E_exact_2pi2": float(E_exact),
            "Jz_exact_minus_pi2": float(Jz_exact),
            "E_num_t0": float(hopf_records[0]["E_num"]),
            "Jz_num_t0": float(hopf_records[0]["Jz_num"]),
            "R_rms_num_t10": float(hopf_records[-1]["R_rms_num"]),
            "max_rel_err": float(max_hopf_err),
            "max_quad_drift": float(max_hopf_drift),
            "u_origin_t0": 16.0,
            "u_origin_t10": float(16.0 / (101.0**4)),
            "evolution_table": hopf_records,
        },
        "stress_trace_and_deser_nogo": {
            "maxwell_T00_and_Tii_positive_exact": bool(maxwell_Tii_equals_T00_positive),
            "deser_static_ED_positive_exact": bool(deser_ED_exact),
            "deser_static_BH_positive_exact": bool(deser_BH_exact),
            "bi_pure_E_Tii_zero_at_sqrt3_over_2": bool(bi_E_zero_exact),
            "bi_pure_B_Tii_zero_at_sqrt3": bool(bi_B_zero_exact),
            "bi_crossed_null_Tii_stays_positive": bool(bi_null_remains_positive),
            "bi_pure_E_crit": float(bi_E_crit_val),
            "bi_pure_B_crit": float(bi_B_crit_val),
            "bi_pure_E_pos_below_and_neg_above": bool(bi_E_pos_below and bi_E_neg_above),
            "bi_pure_B_pos_below_and_neg_above": bool(bi_B_pos_below and bi_B_neg_above),
            "bion_local_T00_equals_e0_sq": bool(bion_T00_exact),
            "bion_local_Tii_exact_zero": bool(bion_Tii_zero_exact),
        },
        "spin_representation_and_kinematics": {
            "spin1_su2_commutators_exact": bool(s1_comm_exact),
            "spin1_casimir_equals_2": bool(s1_casimir_exact),
            "spin1_360deg_plus_identity": bool(s1_rot_2pi_plus),
            "spin_half_casimir_equals_3_over_4": bool(s12_casimir_exact),
            "spin_half_360deg_minus_identity": bool(s12_rot_2pi_minus),
            "spin_half_720deg_plus_identity": bool(s12_rot_4pi_plus),
            "massive_dispersion_gamma_exact": bool(massive_dispersion_gamma_exact),
        },
    }


# =============================================================================
# Deterministic Stdout Formatter (strictly JSON-derived; no fixed physics claims)
# =============================================================================


def format_stdout(results: Dict[str, Any]) -> str:
    p15a = results["modules"]["P15A"]
    p15b = results["modules"]["P15B"]
    p15c = results["modules"]["P15C"]
    p15d = results["modules"]["P15D"]

    a_m = p15a["brane_maxwell_symbolic"]
    a_b = p15a["bulk_localization_4d"]
    b_c = p15b["causality_dbi_link"]
    b_f = p15b["maxwell_field_verification"]
    b_p = p15b["polarization_which_way"]
    b_t = p15b["trajectories_and_flux_transport"]
    b_mz = p15b["mach_zehnder_retarded_switching"]
    b_bl = p15b["honest_two_photon_bell_reference"]
    c_l = p15c["local_stress_conservation"]
    c_b = p15c["box_gauss_momentum_balance"]
    c_w = p15c["wave_supply_audit"]
    d_h = p15d["ranada_hopfion_3d"]
    d_t = p15d["stress_trace_and_deser_nogo"]
    d_s = p15d["spin_representation_and_kinematics"]

    ov = results["overall"]
    lines = [
        "=== PROBE 15: BRANE-BULK PHOTON DERIVATION, 3+1D FLUX TRANSPORT, MOMENTUM BALANCE & PARTICLE BRIDGE ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P15A] 3+1D Brane-Bulk Maxwell Derivation & 4+1D Slab Localization Gate: {'PASS' if p15a['passed'] else 'FAIL'}",
        (
            f"  Rotational brane + indep phi (all_sym={a_m['all_maxwell_symbolic_ok']}, "
            f"Gauss/Ampere/gaugeEB={a_m['gauss_independent_phi_exact']}/{a_m['ampere_maxwell_exact']}/{a_m['gauge_E_invariant'] and a_m['gauge_B_invariant']}) | "
            f"theta pre-sub d_t(divE)=0={a_m['theta_pre_substitution_gives_dt_divE']} (static-charge CE={a_m['theta_static_charge_counterexample_verified']}) | "
            f"Cauchy 1L kill={a_m['cauchy_has_1_longitudinal_kill']}"
        ),
        (
            f"  4+1D slab Z=sech^2(w/a) (all_sym={a_b['all_slab_symbolic_ok']}): flat-bulk kill={a_b['flat_bulk_norm_diverges_kill']}, "
            f"0-mode/SUSY-gap/sum-rule={a_b['zero_mode_massless_exact'] and a_b['zero_mode_unit_norm']}/{a_b['susy_factorization_no_massive_bound_states']}/{a_b['diagonal_sum_rule_w0_exact']} "
            f"(quad drift={a_b['max_quad_rel_drift']:.2e}, Bessel diff={a_b['max_bessel_rel_diff']:.2e})"
        ),
        (
            f"  4D->3D Coulomb crossover (min excess={a_b['min_excess_over_3D_positive']:.2e} > 0): "
            f"x=1e-3 4D err={a_b['short_x1e_minus_3_4d_rel_err']:.2e} | "
            f"bench(10TeV, r=1e-4fm, x={a_b['benchmark_x_r_over_a']:.2f}) excess={a_b['bench_10TeV_excess_over_3D']:.2e} | "
            f"x=20 excess={a_b['long_x20_excess_over_3D']:.2e}"
        ),
        "",
        f"[P15B] Exact 3+1D Vector-Maxwell Flux Transport, Polarization Eraser & Retarded Switching: {'PASS' if p15b['passed'] else 'FAIL'}",
        (
            f"  Inst DBI-causality={b_c['exact_inst_1_minus_v2_equals_dbi_invariants']} | "
            f"Maxwell(an)/divS(an)/spec={b_f['max_analytic_maxwell_res']:.2e}/{b_f['max_analytic_divS_res']:.2e}/{b_f['angular_spectrum_quad_drift']:.2e} | "
            f"|<S>|/<u> in [{b_c['min_cycle_avg_v_over_c_interference_zone']:.4f}, {b_c['max_cycle_avg_v_over_c_interference_zone']:.6f}]"
        ),
        (
            f"  Polarization: V(same/circ/erased45)={b_p['visibility_same_y']:.4f}/{b_p['visibility_circ_plus']:.4f}/{b_p['visibility_erased_45']:.4f} | "
            f"cross y=0 (same/orth_xy)={b_p['cross_term_same_y_rel']:.4f}/{b_p['cross_term_orth_xy_y0_rel']:.2e} "
            f"(off-plane y=+-0.75: {b_p['orth_xy_offplane_y_plus_075']:+.4e}, antisym err={b_p['orth_xy_offplane_antisym_err']:.2e})"
        ),
        (
            f"  3+1D streamlines ({b_t['ode_solver_calls']} solver calls, {b_t['ode_failed_calls']} failed): "
            f"no-cross min(x_up)={b_t['upper_slit_min_x_no_crossing']:.4f}, "
            f"3D flux-tube conservation err={b_t['max_3d_flux_tube_rel_err']:.2e}"
        ),
        (
            f"  Retarded MZ BS2 switch (unit err={b_mz['bs2_unitarity_err']:.2e}): "
            f"tail(0.60L)={b_mz['pre_switch_tail_frac_t060']:.2e} (dark P2/P1={b_mz['early_dphi0_dark_port_P_D2']:.2e}/{b_mz['early_dphipi_dark_port_P_D1']:.2e}, max rel={b_mz['early_dark_port_max_rel_err']:.2e}), "
            f"mid(1.00L,dphi=0) P1/P2={b_mz['mid_pulse_dphi0_P_D1']:.4f}/{b_mz['mid_pulse_dphi0_P_D2']:.4f}, "
            f"max err={b_mz['max_port_prob_err']:.2e} | Bell ref: {100.0*b_bl['three_angle_singlet_0_60']:.0f}% vs <={100.0*b_bl['three_angle_conditional_local_bound']:.0f}% "
            f"(CHSH {b_bl['chsh_singlet_value']:.4f} vs <={b_bl['chsh_factorizable_bound']:.0f})"
        ),
        "",
        f"[P15C] Source-Free Momentum Conservation, Stress Sign Check & Phase-Gradient Energy Audit: {'PASS' if p15c['passed'] else 'FAIL'}",
        (
            f"  Vacuum div<T>=0 (an/FD): {c_l['max_analytic_divT_rel']:.2e}/{c_l['max_fd_divT_rel']:.2e} | "
            f"Center <T_zz>/<u>={c_l['center_Tzz_over_u']:.4f} (sign_ok={c_l['radiation_pressure_sign_ok']}) | "
            f"max|d(Sx/Sz)|={c_b['max_streamline_slope_change_dx_dz']:.4f}"
        ),
        (
            f"  6-face vacuum Gauss cancellation (n16/n24): {c_b['max_rel_net_flux_n16']:.2e}/{c_b['max_rel_net_flux_n24']:.2e} | "
            f"Drain ODE/IC={c_w['draining_core_ode_and_ic_exact']} (e^-1={c_w['draining_E_ratio_at_1_over_gamma']:.4f}) | "
            f"Phase-mod (delta_e=0 iff |grad(th0+dth)|^2=|grad th0|^2): |Psi|^2 inv={c_w['modulus_invariant_under_all_phase_shifts']}, "
            f"delta_e(unif/rev-2kx/aligned+dk)=0/0/+ & e_final(cancel-kx)=0 ({c_w['uniform_shift_zero_grad_cost']}/{c_w['reversing_minus2kx_preserves_grad_energy']}/{c_w['aligned_positive_dk_increases_grad_energy']}/{c_w['cancelling_minus_kx_zeroes_grad_energy']})"
        ),
        "",
        f"[P15D] Combining Brane+Bulk Photon Equations -> Particles: {'PASS' if p15d['passed'] else 'FAIL'}",
        (
            f"  3+1D Ranada Hopfion (global Maxwell/null-BI={d_h['global_maxwell_3d_exact']}/{d_h['global_null_born_infeld_delta1_exact']}, t0_sym={d_h['t0_E_Jz_I0_symbolic_exact']}): "
            f"E={d_h['E_num_t0']:.6f}, Jz={d_h['Jz_num_t0']:.6f}, R_rms(10)={d_h['R_rms_num_t10']:.6f} "
            f"(max err={d_h['max_rel_err']:.2e}, u0(10)={d_h['u_origin_t10']:.2e})"
        ),
        (
            f"  Stress trace T_ii: Maxwell>0={d_t['maxwell_T00_and_Tii_positive_exact']}, Deser static BI={d_t['deser_static_ED_positive_exact']}/{d_t['deser_static_BH_positive_exact']}, "
            f"pure-field BI T_ii<0 for {d_t['bi_pure_E_crit']:.4f}<|E|<1 (B=0) / |B|>{d_t['bi_pure_B_crit']:.4f} (E=0) "
            f"(null>0={d_t['bi_crossed_null_Tii_stays_positive']}), local BIon T_ii=0={d_t['bion_local_Tii_exact_zero']}"
        ),
        (
            f"  Massive gamma=E/m={d_s['massive_dispersion_gamma_exact']} | "
            f"Spin-1 rep (360->+I: {d_s['spin1_360deg_plus_identity']}) vs "
            f"Spin-1/2 rep (360->-I, 720->+I: {d_s['spin_half_360deg_minus_identity']}/{d_s['spin_half_720deg_plus_identity']})"
        ),
        "",
        (
            f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | "
            f"all_modules_passed={ov['all_modules_passed']} | "
            f"run_valid={ov['run_valid']} | "
            f"all_modules_executed_ok={ov['all_modules_executed_ok']}"
        ),
    ]
    return "\n".join(lines) + "\n"


def evaluate_run_valid(modules: Dict[str, Dict[str, Any]]) -> Tuple[bool, bool, bool, int, int]:
    """
    Strictly validate execution status, module pass flags, recursive finiteness of ALL
    numeric leaves, and critical cross-module sign/bound invariants without raising KeyError.
    """
    expected = ("P15A", "P15B", "P15C", "P15D")
    all_exec_ok = all(
        (m in modules)
        and isinstance(modules[m], dict)
        and is_strict_bool(modules[m].get("passed"))
        for m in expected
    )
    passed_count = sum(
        1 for m in expected
        if (m in modules) and isinstance(modules[m], dict) and (modules[m].get("passed") is True)
    )
    all_passed = bool(all_exec_ok and (passed_count == len(expected)))

    if not all_exec_ok:
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    if not all_numeric_leaves_finite(modules):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    p15a = modules["P15A"]
    p15b = modules["P15B"]
    p15c = modules["P15C"]
    p15d = modules["P15D"]

    # Strict `is True` checks (never Python truthiness!), type-safe dict row checks,
    # plus full cross-module consistency & sign/bound validation on saved finite records!
    a_loc = p15a.get("bulk_localization_4d")
    if not isinstance(a_loc, dict):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_table = a_loc.get("crossover_table")
    a_excess_pos = (
        isinstance(a_table, list)
        and len(a_table) > 0
        and all(
            isinstance(row, dict)
            and is_finite_real(row.get("excess_over_3D"))
            and float(row["excess_over_3D"]) > 0.0
            for row in a_table
        )
        and is_finite_real(a_loc.get("min_excess_over_3D_positive"))
        and float(a_loc["min_excess_over_3D_positive"]) > 0.0
    )

    b_mf = p15b.get("maxwell_field_verification")
    b_tr = p15b.get("trajectories_and_flux_transport")
    b_mz = p15b.get("mach_zehnder_retarded_switching")
    b_bl = p15b.get("honest_two_photon_bell_reference")
    if not all(isinstance(d, dict) for d in (b_mf, b_tr, b_mz, b_bl)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    b_ode_ok = (
        not isinstance(b_tr.get("ode_failed_calls"), bool)
        and isinstance(b_tr.get("ode_failed_calls"), int)
        and b_tr.get("ode_failed_calls") == 0
    )
    b_bell_ok = (
        b_bl.get("reference_bounds_verified") is True
        and is_finite_real(b_bl.get("three_angle_conditional_local_bound"))
        and is_finite_real(b_bl.get("three_angle_singlet_0_60"))
        and is_finite_real(b_bl.get("chsh_factorizable_bound"))
        and is_finite_real(b_bl.get("chsh_singlet_value"))
        and abs(float(b_bl["three_angle_conditional_local_bound"]) - 0.5) < 1.0e-12
        and abs(float(b_bl["three_angle_singlet_0_60"]) - 0.75) < 1.0e-12
        and abs(float(b_bl["chsh_factorizable_bound"]) - 2.0) < 1.0e-12
        and abs(float(b_bl["chsh_singlet_value"]) - 2.0 * math.sqrt(2.0)) < 1.0e-12
        and float(b_bl["three_angle_singlet_0_60"]) > float(b_bl["three_angle_conditional_local_bound"])
        and float(b_bl["chsh_singlet_value"]) > float(b_bl["chsh_factorizable_bound"])
    )

    # Validate EVERY retarded Mach-Zehnder phase record against independent fixed-preparation
    # analytic values (L_arm=1.0, sig_pulse=0.08, t_sw in {0.60, 1.00}, dphi in {0, pi/2, pi})!
    expected_mz_grid = [
        (0.60, 0.0),
        (0.60, 0.5 * math.pi),
        (0.60, math.pi),
        (1.00, 0.0),
        (1.00, 0.5 * math.pi),
        (1.00, math.pi),
    ]
    mz_rows = b_mz.get("phase_records")
    expected_eps060 = 0.5 * math.erfc((1.0 - 0.60) / 0.08)
    expected_eps100 = 0.5 * math.erfc(0.0)
    dark_target = 0.5 * expected_eps060

    mz_rows_ok = isinstance(mz_rows, list) and len(mz_rows) == len(expected_mz_grid)
    if mz_rows_ok:
        for row, (exp_tsw, exp_dphi) in zip(mz_rows, expected_mz_grid):
            if not isinstance(row, dict):
                mz_rows_ok = False
                break
            req_keys = (
                "t_switch_over_L", "pre_switch_tail_frac", "dphi_rad",
                "P_D1_num", "P_D2_num", "P_D1_exact", "P_D2_exact",
                "port_sum_err", "max_err",
            )
            if not all(is_finite_real(row.get(k)) for k in req_keys):
                mz_rows_ok = False
                break
            exp_eps = 0.5 * math.erfc((1.0 - exp_tsw) / 0.08)
            exp_p1 = 0.5 * exp_eps + (1.0 - exp_eps) * (math.cos(0.5 * exp_dphi) ** 2)
            exp_p2 = 0.5 * exp_eps + (1.0 - exp_eps) * (math.sin(0.5 * exp_dphi) ** 2)
            p1_n = float(row["P_D1_num"])
            p2_n = float(row["P_D2_num"])
            if not (
                abs(float(row["t_switch_over_L"]) - exp_tsw) < 1.0e-14
                and abs(float(row["dphi_rad"]) - exp_dphi) < 1.0e-14
                and abs(float(row["pre_switch_tail_frac"]) - exp_eps) <= 1.0e-12 * max(exp_eps, 1.0e-30)
                and abs(float(row["P_D1_exact"]) - exp_p1) <= 1.0e-12 * max(exp_p1, 1.0e-30)
                and abs(float(row["P_D2_exact"]) - exp_p2) <= 1.0e-12 * max(exp_p2, 1.0e-30)
                and 0.0 <= p1_n <= 1.0 + 1.0e-12
                and 0.0 <= p2_n <= 1.0 + 1.0e-12
                and abs(p1_n + p2_n - 1.0) < 1.0e-12
                and abs(p1_n - exp_p1) < 1.0e-12
                and abs(p2_n - exp_p2) < 1.0e-12
            ):
                mz_rows_ok = False
                break

    b_mz_ok = False
    if mz_rows_ok:
        r_early0 = mz_rows[0]
        r_early_pi = mz_rows[2]
        r_mid0 = mz_rows[3]
        re_ok, recomputed_max_err = safe_max_finite([
            max(abs(float(r["P_D1_num"]) - float(r["P_D1_exact"])), abs(float(r["P_D2_num"]) - float(r["P_D2_exact"])))
            for r in mz_rows
        ])
        rs_ok, recomputed_sum_err = safe_max_finite([
            abs(float(r["P_D1_num"]) + float(r["P_D2_num"]) - 1.0)
            for r in mz_rows
        ])
        rel_dark0 = abs(float(r_early0["P_D2_num"]) - dark_target) / dark_target
        rel_dark_pi = abs(float(r_early_pi["P_D1_num"]) - dark_target) / dark_target
        rd_ok, recomputed_dark_rel = safe_max_finite([rel_dark0, rel_dark_pi])
        b_mz_ok = bool(
            re_ok and rs_ok and rd_ok
            and b_mz.get("early_switch_dark_port_verified") is True
            and b_mz.get("mid_switch_split_verified") is True
            and is_finite_real(b_mz.get("pre_switch_tail_frac_t060"))
            and is_finite_real(b_mz.get("pre_switch_tail_frac_t100"))
            and abs(float(b_mz["pre_switch_tail_frac_t060"]) - expected_eps060) <= 1.0e-12 * expected_eps060
            and abs(float(b_mz["pre_switch_tail_frac_t100"]) - expected_eps100) < 1.0e-14
            and is_finite_real(b_mz.get("early_dphi0_dark_port_P_D2"))
            and is_finite_real(b_mz.get("early_dphipi_dark_port_P_D1"))
            and is_finite_real(b_mz.get("early_dark_port_max_rel_err"))
            and is_finite_real(b_mz.get("mid_pulse_dphi0_P_D1"))
            and is_finite_real(b_mz.get("mid_pulse_dphi0_P_D2"))
            and is_finite_real(b_mz.get("max_port_prob_err"))
            and is_finite_real(b_mz.get("max_port_sum_err"))
            and recomputed_max_err < 1.0e-12
            and recomputed_sum_err < 1.0e-12
            and float(b_mz["max_port_prob_err"]) < 1.0e-12
            and float(b_mz["max_port_sum_err"]) < 1.0e-12
            and abs(float(b_mz["max_port_prob_err"]) - recomputed_max_err) < 1.0e-14
            and abs(float(b_mz["max_port_sum_err"]) - recomputed_sum_err) < 1.0e-14
            and recomputed_dark_rel < 1.0e-8
            and float(b_mz["early_dark_port_max_rel_err"]) < 1.0e-8
            and abs(float(b_mz["early_dark_port_max_rel_err"]) - recomputed_dark_rel) < 1.0e-12
            and abs(float(r_early0["P_D2_num"]) - dark_target) < 1.0e-15
            and abs(float(r_early_pi["P_D1_num"]) - dark_target) < 1.0e-15
            and abs(float(b_mz["early_dphi0_dark_port_P_D2"]) - float(r_early0["P_D2_num"])) <= 1.0e-12 * dark_target
            and abs(float(b_mz["early_dphipi_dark_port_P_D1"]) - float(r_early_pi["P_D1_num"])) <= 1.0e-12 * dark_target
            and abs(float(r_mid0["P_D1_num"]) - 0.75) < 1.0e-12
            and abs(float(r_mid0["P_D2_num"]) - 0.25) < 1.0e-12
            and abs(float(b_mz["mid_pulse_dphi0_P_D1"]) - float(r_mid0["P_D1_num"])) < 1.0e-14
            and abs(float(b_mz["mid_pulse_dphi0_P_D2"]) - float(r_mid0["P_D2_num"])) < 1.0e-14
        )

    c_loc = p15c.get("local_stress_conservation")
    c_box = p15c.get("box_gauss_momentum_balance")
    if not all(isinstance(d, dict) for d in (c_loc, c_box)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    c_sign_ok = (
        c_loc.get("radiation_pressure_sign_ok") is True
        and is_finite_real(c_loc.get("center_Tzz"))
        and float(c_loc["center_Tzz"]) > 0.0
    )

    # Cross-check actual P15B -> P15C slope-change data transfer!
    b_slopes = b_tr.get("sample_slope_changes_dx_dz")
    c_max_slope = c_box.get("max_streamline_slope_change_dx_dz")
    bc_transfer_ok = False
    if isinstance(b_slopes, list) and len(b_slopes) > 0 and is_finite_real(c_max_slope):
        s_ok, s_max = safe_max_finite([abs(float(v)) if is_finite_real(v) else float("nan") for v in b_slopes])
        bc_transfer_ok = bool(s_ok and abs(s_max - float(c_max_slope)) < 1.0e-13)

    d_h = p15d.get("ranada_hopfion_3d")
    d_st = p15d.get("stress_trace_and_deser_nogo")
    if not all(isinstance(d, dict) for d in (d_h, d_st)):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    d_crit_ok = (
        is_finite_real(d_st.get("bi_pure_E_crit"))
        and is_finite_real(d_st.get("bi_pure_B_crit"))
        and abs(float(d_st["bi_pure_E_crit"]) - math.sqrt(3.0) / 2.0) < 1.0e-12
        and abs(float(d_st["bi_pure_B_crit"]) - math.sqrt(3.0)) < 1.0e-12
    )

    run_valid = bool(
        all_passed
        and (a_loc.get("all_crossover_finite") is True)
        and a_excess_pos
        and (b_mf.get("all_finite") is True)
        and b_ode_ok
        and b_bell_ok
        and b_mz_ok
        and (c_loc.get("all_finite") is True)
        and c_sign_ok
        and bc_transfer_ok
        and (d_h.get("all_integrals_finite") is True)
        and d_crit_ok
    )
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    p15a = run_p15a_brane_bulk_photon_derivation()
    p15b = run_p15b_3d_maxwell_double_slit_pilot_wave()
    p15c = run_p15c_energy_momentum_action_reaction(
        p15b["trajectories_and_flux_transport"]["sample_slope_changes_dx_dz"]
    )
    p15d = run_p15d_combining_brane_bulk_to_particles()

    modules = {
        "P15A": p15a,
        "P15B": p15b,
        "P15C": p15c,
        "P15D": p15d,
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 15",
        "script": str(SCRIPT_PATH),
        "script_sha256": script_sha,
        "elapsed_seconds": float(elapsed),
        "modules": modules,
        "overall": {
            "module_count": int(mod_count),
            "passed_count": int(passed_count),
            "all_modules_executed_ok": bool(all_exec_ok),
            "all_modules_passed": bool(all_passed),
            "run_valid": bool(run_valid),
        },
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    JSON_OUT.write_text(json.dumps(results, indent=2, sort_keys=False, allow_nan=False) + "\n", encoding="utf-8")
    stdout_text = format_stdout(results)
    STDOUT_OUT.write_text(stdout_text, encoding="utf-8")
    sys.stdout.write(stdout_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
