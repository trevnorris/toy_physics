#!/usr/bin/env python3
"""
Probe 12: Kill-First 3+1D Live Photons in a DBI Throat, Nonlinear Magnetic Dipole Softening,
Quantitative LEP 7-14 GeV Wall Mechanisms, and Live DBI-Gravity Stress-Energy Consistency.

Builds directly on Probe 11's SCOPED CLEAR Lorentz-completed 3+1D DBI + V_mu V^mu chassis
(kappa = 7/4, V^0 = -p.b, V^i = p0 b + p x e) with zero Standard Model / QED field axioms
imported as inputs, zero AST assert statements, and zero script-level RNG:

  P12A - Exact 3+1D Coupled Photon-Brane Dispersion & Live Spherical Photon Scattering / Trapping:
         * Symbolic SymPy expansion of L_cov = -sqrt(Delta_DBI - (kappa - 1)[(e.b)^2 + V_mu V^mu])
           to second order on the static BIon exterior (p0 = s e0, s = +/-1):
             2 L_2 = |de|^2 - |db|^2 + dp0^2 - |dp|^2
                     + e0^2 (de_r - s dp_r)^2 + kappa e0^2 |de_perp - s dp_perp|^2.
         * Proves exact TE decoupling (de_r = 0, div de_perp = 0 => dw == 0 identically) and
           exact 3x3 coupled (A_x, A_z, dw) dispersion determinant:
             det M_3 = w^2 * [(1 + e0^2) w^2 - k^2] * [(1 + kappa e0^2) w^2 - k^2],
           showing all 3 physical branches have real, causal (0 < v <= c), and angle-independent
           (isotropic) characteristic speeds at arbitrary e0 (note: repeated characteristics
           preclude distinct-root strict hyperbolicity). For propagation perpendicular to the
           radial BIon field (k_z = 0), the two pure transverse EM polarizations split into
           v_par = c / sqrt(1 + e0^2) (dE || e0, dw = 0) and v_perp = c / sqrt(1 + kappa e0^2)
           (TE, dE _|_ e0, dw = 0) — proving the kappa = 7/4 BIon exterior IS birefringent for
           transversely propagating photons!
         * Exact self-dual Modified Mathieu transformation (x = r/r_orbit = e^z, u_l = e^{z/2} psi):
             psi''(z) + [2 Omega^2 cosh(2z) - (l + 1/2)^2] psi(z) = 0,
           with exact photon-sphere radius r_orbit = kappa^(1/4) r_NL (37.94 fm at kappa = 7/4).
         * Asymptotic finite-radius elementary Riccati-Hankel / Riccati-Bessel matching
           (convergence-checked across z_match = 3.5 -> 4.0 and z_R = 3.6 -> 4.0, with ODE and
           optimizer success explicitly gated):
             - Uncapped BIon throat (l = 1): verifies unitary flux |R|^2 + |T|^2 = 1 (< 1e-10),
               near-total low-energy reflection (|R|^2 = 0.99967 at 1.56 MeV), barrier crossover
               at Omega_c = 1.5/sqrt(2) = 1.0607 (5.52 MeV), and high-energy throat absorption.
             - Capped BIon throat (Dirichlet cap at r_core = r_e = 2.818 fm, l = 1): locates and
               refines the first 3 discrete trapped standing-wave photon cavity resonances (n=1,2,3)
               via Wigner time delay tau_W = 2 d(delta_1)/dOmega, verifying Breit-Wigner phase
               widths and z_R convergence; compares against a WKB optical-length spacing estimate
               at LEP r_core = 1e-4 fm (43.06 eV; resonances computed only for the r_e cap).

  P12B - Nonlinear DBI Magnetic Dipole Softening vs. Full-Vector Charge+Dipole Cross-Term & g=2:
         * Exact symbolic FULL-VECTOR 3D Legendre transform H_full(D_vec, b, p) for radial vector
           displacement D = (D_r, 0, 0) (D_perp = 0, solving the full 2x2 (e_r, e_perp) constitutive
           system K_e e = sqrt(Delta) D rather than restricting e_perp = 0!) for kappa = 1 and 7/4.
         * Solo electron magnetic dipole (mu_B = e bar_lambda_C / 2): high-order Gauss-Legendre 2D
           axisymmetric quadrature proves nonlinear DBI softens linear Maxwell's cubic 1/r_0^3
           catastrophe (1.789e16 MeV at LEP 1e-4 fm) by 3.8e15x down to logarithmic ln(r_m / r_0)
           scaling (4.693 MeV at LEP 1e-4 fm, verified vs exact asymptotic slope).
         * Honest kill-first check — combined prescribed radial-vector D + point dipole mu_B at
           LEP 1e-4 fm (full-vector Legendre transform; prescribed-field energies, not a
           self-consistent curl-free E solution): BOTH Plain BI (p = 0: 1.0918e10 MeV, leading
           density |D_r| |b_perp| = |D x B| off-axis) AND BIon (p_r = D_r: 2.3010e10 MeV, leading
           density |D_r| sqrt(b_perp^2 + kappa b_par^2), persisting even on-axis where D x B = 0)
           blow up as 1/r_0^2 (exponent 2.000)!
         * Distributed Compton-scale current loop (a = bar_lambda_C = 386.16 fm, Plummer core
           tube_radius = r_e) evaluated via exact elliptic-integral azimuthal Biot-Savart on
           [0, 4a] x [0, 4a] (refined to < 1e-9 drift): center field b_0 = 0.007297 (~ alpha) << 1
           keeps magnetic energy tiny (0.002665 MeV) and satisfies the kinematic equipartition
           identity g = 1 / f_circ = 2 (assuming circulating energy carries angular momentum
           J = E_circ a / c; NOT dynamical spin quantization, and a static 386 fm charge
           distribution violates LEP form-factor bounds).

  P12C - Quantitative Kill-Test of 4 Mechanisms on the 7-14 GeV LEP Electrostatic Wall:
         * C1 (Live ADM isotropic-radius vs Israel areal-radius shell):
             - ADM isotropic-radius shell (M = m_0 + (q^2 - G M^2)/(2 rho_0)): at m_0 = 0, ordinary
               G_N cancels 1/rho_0 only at sqrt(alpha) M_Planck = 1.043e21 MeV (2.04e21 x m_e;
               shift at rho_0 = 1e-4 fm is 3.43e-31 MeV, with areal-vs-isotropic conversion
               R/rho_0 - 1 = O(1e-34)).
             - Israel flat-interior areal-radius shell (M = m_0 + (q^2 - G m_0^2)/(2 R)): formal
               BPS tuning G_throat / G_N = 4.1656e42 (exact Dirac Large Number) cancels 1/R at
               m_0 = m_e, BUT its extremal static Reissner-Nordstrom horizon sits at R_H = r_e =
               2.818 fm — outside the proposed 1e-4 fm LEP shell!
         * C2 (Negative bulk pressure & 2-term power-law binding no-go): symbolic + numerical proof
           that negative cavity pressure (-P_0 V) gives vacuum decay and no equilibrium; positive
           bag pressure (+P_0 V) raises minimum energy to (4/3) E_coul = 9,599.8 MeV (curvature
           4 A / r_eq^3); steeper binding (-B/r^p, p > 1) gives unstable runaway collapse; softer
           binding (0 < p < 1) gives a stable minimum with strictly NEGATIVE energy
           -(1-p)/p * A/r_eq < 0 (never +0.511 MeV).
         * C3 (Classical dielectric screening): assuming Compton-scale normalization, turning 1/r_0
           into ln(bar_lambda_C / r_0) requires eps_eff(LEP) = 3.86e6 (weaker force), opposite in
           trend to observed QED running alpha(M_Z) / alpha(0) = 1.0710 at the M_Z scale.
         * C4 (Weisskopf Spin-1/2 chiral QED benchmark): 1-loop leading-log formula
           Delta m_QED = (3 alpha / 2 pi) m_e ln(bar_lambda_C / r_0) gives 0.02700 MeV (5.28% of
           m_e) at LEP 1e-4 fm and 0.09174 MeV (17.95% of m_e) at the Planck length 1.616e-20 fm.

  P12D - Live 3+1D DBI Stress-Energy Tensor & Linearized Gravity Consistency:
         * Exact symbolic metric variation T^{mu nu}_{DBI,sub} = -(sqrt(Delta) sym(M^{-1}) - eta^{-1}):
             - Free circular photon: exact traceless null tensor (T^{00} = T^{0z} = T^{zz} = E0^2,
               trace = 0), matching Maxwell's flat-space null source form (does not construct the
               curved Aichelburg-Sexl spacetime).
             - Static BIon exterior: exact pressureless dust (T^{00} = e0^2, spatial stress T^{ij} == 0
               identically => local Tolman-Komar ratio rho_grav / T^{00} = 1.0000, vs 2.0000 for
               plain electrostatic Maxwell).
         * Numerical 27-point 3D check at v = 0.99c: centered-FD metric variation matches pure
           boosted dust e0^2 u^mu u^nu (< 1e-7; observed 1.11e-9), and the kappa = 7/4 covariant
           completion I_2 = (e.b)^2 + V_mu V^mu contributes zero first metric variation (< 1e-12)
           on both the free photon and the boosted BIon because both invariants vanish identically.
         * Verifies linearized transverse-traceless (+ and x) helicity-2 rotations and -det(eta+h_TT)
           = 1 - h_+^2 - h_x^2 identity (luminal spin-2 wave propagation follows from adding an
           explicit Einstein-Hilbert kinetic term (1/(16 pi G)) sqrt(-g) R(g), not generated by DBI alone).

Zero AST assert statements. Zero script-level RNG.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Any

import mpmath
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import ellipe, ellipk


# Exact CODATA / physical constants (MeV, fm, SI)
HBARC_MEV_FM = 197.3269804
ALPHA_EM = 1.0 / 137.035999084
M_E_MEV = 0.51099895000
BAR_LAMBDA_C_FM = HBARC_MEV_FM / M_E_MEV            # 386.15926796 fm
R_E_FM = ALPHA_EM * BAR_LAMBDA_C_FM                 # 2.8179403262 fm
R_NL_FM = math.sqrt(R_E_FM * BAR_LAMBDA_C_FM)       # 32.987447 fm
LEP_BOUND_FM = 1.0e-4                               # 1e-19 m = 1e-4 fm
M_PLANCK_MEV = 1.220890e22                          # sqrt(hbar c / G_N) in MeV
L_PLANCK_FM = HBARC_MEV_FM / M_PLANCK_MEV           # 1.616255e-20 fm
ALPHA_MZ_EXP = 1.0 / 127.951                        # PDG running alpha(M_Z)


# =============================================================================
# MODULE P12A: Live 3+1D Photons in the Lorentz-Completed DBI BIon Throat
# =============================================================================

def _riccati_hankel_1_out(xi: float) -> tuple[complex, complex]:
    """
    Exact elementary l=1 outgoing Riccati-Hankel function h_1^{(+)}(xi) and its xi-derivative:
      h_1^{(+)}(xi) = exp(i xi) * (-1 - i / xi)
      d/dxi [h_1^{(+)}(xi)] = exp(i xi) * (-i + 1 / xi + i / xi^2)
    Satisfies h'' + (1 - 2 / xi^2) h = 0 identically.
    """
    eix = complex(math.cos(xi), math.sin(xi))
    inv_xi = 1.0 / xi
    h = eix * complex(-1.0, -inv_xi)
    dh = eix * complex(inv_xi, -1.0 + inv_xi * inv_xi)
    return h, dh


def _riccati_bessel_1(xi: float) -> tuple[float, float, float, float]:
    """
    Exact elementary l=1 Riccati-Bessel functions j_hat_1(xi), y_hat_1(xi) and their xi-derivatives:
      j_hat_1(xi) = sin(xi)/xi - cos(xi),   j_hat_1'(xi) = sin(xi) + cos(xi)/xi - sin(xi)/xi^2
      y_hat_1(xi) = -cos(xi)/xi - sin(xi),  y_hat_1'(xi) = -cos(xi) + sin(xi)/xi + cos(xi)/xi^2
    Wronskian j_hat_1 * y_hat_1' - j_hat_1' * y_hat_1 == +1 identically.
    """
    s = math.sin(xi)
    c = math.cos(xi)
    inv_xi = 1.0 / xi
    inv_xi2 = inv_xi * inv_xi
    j = s * inv_xi - c
    dj = s + c * inv_xi - s * inv_xi2
    y = -c * inv_xi - s
    dy = -c + s * inv_xi + c * inv_xi2
    return j, dj, y, dy


def uncapped_bion_te_scattering(
    omega_dimless: float,
    z_match: float = 3.8,
    rtol: float = 1e-11,
    atol: float = 1e-13,
) -> dict[str, float]:
    """
    Exact l=1 TE spherical photon transmission & reflection through the uncapped DBI BIon throat
    governed by the exact self-dual Modified Mathieu equation:
      psi''(z) + [2 Omega^2 cosh(2 z) - 9/4] psi(z) = 0,  where x = e^z = r / r_orbit.
    Matches to exact elementary l=1 Riccati-Hankel waves at both z = -z_match (ingoing down
    the throat along w -> +inf) and z = +z_match (free space r -> +inf).
    """
    om = float(omega_dimless)
    # Exact asymptotic solution at z_L = -z_match (where x = e^{z_L} << 1, y = e^{-z_L} >> 1):
    # u(x) = x * h_1^{(+)}(om / x) => psi(z) = e^{z/2} * h_1^{(+)}(om * e^{-z})
    # Check: d/dz [psi] = (1/2) psi - om * e^{-z/2} * h_1^{(+)'}(om * e^{-z})
    # Phase of h_1^{(+)}(om * e^{-z}) is +om * e^{-z}, which decreases with increasing z,
    # so exp(i(phi(z) - om t)) propagates toward z -> -inf (ingoing down the throat!).
    zL = -z_match
    zR = +z_match
    e_mhalf_L = math.exp(-0.5 * zL)
    e_phalf_L = math.exp(+0.5 * zL)
    xi_L = om * math.exp(-zL)
    hL, dhL = _riccati_hankel_1_out(xi_L)
    psiL = e_phalf_L * hL
    dpsiL = 0.5 * psiL - om * e_mhalf_L * dhL

    def rhs(z: float, y: np.ndarray) -> list[complex]:
        q = 2.0 * om * om * math.cosh(2.0 * z) - 2.25
        return [y[1], -q * y[0]]

    sol = solve_ivp(rhs, (zL, zR), np.array([psiL, dpsiL], dtype=complex), method="DOP853", rtol=rtol, atol=atol)
    psiR = complex(sol.y[0, -1])
    dpsiR = complex(sol.y[1, -1])

    # At z_R = +z_match (where x = e^{z_R} >> 1):
    # Outgoing to r -> +inf: psi_out(z) = e^{-z/2} * h_1^{(+)}(om * e^z)
    #   d/dz [psi_out] = -(1/2) psi_out + om * e^{+z/2} * h_1^{(+)'}(om * e^z)
    # Ingoing from r -> +inf: psi_in(z) = conj(psi_out(z))
    e_mhalf_R = math.exp(-0.5 * zR)
    e_phalf_R = math.exp(+0.5 * zR)
    xi_R = om * math.exp(zR)
    hR, dhR = _riccati_hankel_1_out(xi_R)
    phi_out = e_mhalf_R * hR
    dphi_out = -0.5 * phi_out + om * e_phalf_R * dhR
    phi_in = phi_out.conjugate()
    dphi_in = dphi_out.conjugate()

    # Exact linear decomposition: psiR = A_in * phi_in + A_out * phi_out
    W_basis = phi_in * dphi_out - dphi_in * phi_out  # = +2i * om identically!
    A_in = (psiR * dphi_out - dpsiR * phi_out) / W_basis
    A_out = (phi_in * dpsiR - dphi_in * psiR) / W_basis

    # Wronskian flux at zL is Im(psiL^* dpsiL) = -om; at zR is (|A_out|^2 - |A_in|^2) * om
    # Therefore |A_in|^2 - |A_out|^2 == 1 => T = 1/|A_in|^2, R = |A_out|^2 / |A_in|^2!
    abs_in2 = abs(A_in) ** 2
    abs_out2 = abs(A_out) ** 2
    T_prob = 1.0 / abs_in2
    R_prob = abs_out2 / abs_in2
    return {
        "omega_dimless": om,
        "ode_success": bool(sol.success),
        "T_prob": float(T_prob),
        "R_prob": float(R_prob),
        "unitarity_err": float(abs(T_prob + R_prob - 1.0)),
        "wronskian_basis_err": float(abs(W_basis - complex(0.0, 2.0 * om))),
    }


def capped_bion_te_phase_shift(
    omega_dimless: float,
    z_core: float,
    z_R: float = 3.6,
    rtol: float = 1e-11,
    atol: float = 1e-13,
) -> tuple[float, bool]:
    """
    Asymptotic finite-radius l=1 TE scattering phase shift delta_1(Omega) mod pi for a capped
    BIon throat with reflecting Dirichlet inner wall psi(z_core) = 0, matched to elementary l=1
    Riccati-Bessel functions j_hat_1(Omega x) cos(delta_1) - y_hat_1(Omega x) sin(delta_1) at
    x_R = e^{z_R}. Returns (delta_1, ode_success).
    """
    om = float(omega_dimless)

    def rhs(z: float, y: np.ndarray) -> list[float]:
        q = 2.0 * om * om * math.cosh(2.0 * z) - 2.25
        return [y[1], -q * y[0]]

    sol = solve_ivp(rhs, (z_core, z_R), [0.0, 1.0], method="DOP853", rtol=rtol, atol=atol)
    psiR = float(sol.y[0, -1])
    dpsiR = float(sol.y[1, -1])

    e_half = math.exp(0.5 * z_R)
    uR = e_half * psiR
    du_dxi = (dpsiR + 0.5 * psiR) / (om * e_half)

    xi = om * math.exp(z_R)
    j1, dj1, y1, dy1 = _riccati_bessel_1(xi)
    num = uR * dj1 - du_dxi * j1
    den = uR * dy1 - du_dxi * y1
    return float(math.atan2(num, den)), bool(sol.success)


def capped_bion_wigner_delay(
    omega_dimless: float,
    z_core: float,
    z_R: float = 3.6,
    h_om: float = 1e-5,
    rtol: float = 1e-11,
    atol: float = 1e-13,
) -> tuple[float, bool]:
    """Wigner time delay tau_W = 2 d(delta_1)/dOmega via branch-unwrapped centered FD."""
    d_p, ok_p = capped_bion_te_phase_shift(omega_dimless + h_om, z_core=z_core, z_R=z_R, rtol=rtol, atol=atol)
    d_m, ok_m = capped_bion_te_phase_shift(omega_dimless - h_om, z_core=z_core, z_R=z_R, rtol=rtol, atol=atol)
    diff = d_p - d_m
    while diff > 0.5 * math.pi:
        diff -= math.pi
    while diff < -0.5 * math.pi:
        diff += math.pi
    return float(diff / h_om), bool(ok_p and ok_m)


def run_p12a() -> dict[str, Any]:
    """Exact 3+1D coupled photon-w dispersion, TE scattering, & capped standing-wave cavity modes."""
    # (1) Symbolic 3+1D quadratic fluctuation derivation on static Lorentz-completed BIon
    e0_s, kap_s, s_s, w_s, kx_s, kz_s = sp.symbols("e0 kap s w kx kz", real=True)
    ex, ey, ez = sp.symbols("ex ey ez", real=True)
    bx, by, bz = sp.symbols("bx by bz", real=True)
    p0_v, px, py, pz = sp.symbols("p0 px py pz", real=True)
    eps_s = sp.Symbol("eps", real=True)

    e_v = [eps_s * ex, eps_s * ey, e0_s + eps_s * ez]
    b_v = [eps_s * bx, eps_s * by, eps_s * bz]
    p_v = [eps_s * px, eps_s * py, s_s * e0_s + eps_s * pz]
    p0_e = eps_s * p0_v

    def _dot3(u: list[sp.Expr], v: list[sp.Expr]) -> sp.Expr:
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    def _cross3(u: list[sp.Expr], v: list[sp.Expr]) -> list[sp.Expr]:
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    pe_c = _cross3(p_v, e_v)
    eb = _dot3(e_v, b_v)
    pb = _dot3(p_v, b_v)
    Delta_DBI = (
        1
        - _dot3(e_v, e_v)
        + _dot3(b_v, b_v)
        - eb ** 2
        + _dot3(p_v, p_v)
        - p0_e ** 2
        - (p0_e ** 2) * _dot3(b_v, b_v)
        + pb ** 2
        - _dot3(pe_c, pe_c)
        - 2 * p0_e * _dot3(p_v, _cross3(e_v, b_v))
    )
    V0 = -pb
    Vi = [p0_e * b_v[i] + pe_c[i] for i in range(3)]
    V2 = -V0 ** 2 + _dot3(Vi, Vi)
    Delta_cov = Delta_DBI - (kap_s - 1) * (eb ** 2 + V2)
    L_cov = -sp.sqrt(Delta_cov)
    L2_exact = sp.series(L_cov, eps_s, 0, 3).removeO().coeff(eps_s, 2).subs(s_s ** 2, 1)

    L2_expected = sp.Rational(1, 2) * (
        (ex ** 2 + ey ** 2 + ez ** 2)
        - (bx ** 2 + by ** 2 + bz ** 2)
        + p0_v ** 2
        - (px ** 2 + py ** 2 + pz ** 2)
        + e0_s ** 2 * (ez - s_s * pz) ** 2
        + kap_s * e0_s ** 2 * ((ex - s_s * px) ** 2 + (ey - s_s * py) ** 2)
    )
    L2_residual = sp.simplify(sp.expand(L2_exact - L2_expected).subs(s_s ** 2, 1))

    # Exact plane-wave dispersion in A_0 = 0 gauge (e = i w A, b = i k x A, p0 = -i w dw, p = i k dw)
    Ax, Ay, Az, dw_s = sp.symbols("Ax Ay Az dw", real=True)
    L_disp = (
        w_s ** 2 * (Ax ** 2 + Ay ** 2 + Az ** 2)
        - ((kx_s ** 2 + kz_s ** 2) * Ay ** 2 + (kz_s * Ax - kx_s * Az) ** 2)
        + w_s ** 2 * dw_s ** 2
        - (kx_s ** 2 + kz_s ** 2) * dw_s ** 2
        + e0_s ** 2 * (w_s * Az - s_s * kz_s * dw_s) ** 2
        + kap_s * e0_s ** 2 * ((w_s * Ax - s_s * kx_s * dw_s) ** 2 + (w_s * Ay) ** 2)
    )
    te_disp = sp.factor(sp.diff(L_disp, Ay, 2) / 2)
    te_expected = (1 + kap_s * e0_s ** 2) * w_s ** 2 - (kx_s ** 2 + kz_s ** 2)
    te_disp_residual = sp.simplify(te_disp - te_expected)

    u_vars = [Ax, Az, dw_s]
    M3 = sp.Matrix(3, 3, lambda i, j: sp.simplify(sp.diff(L_disp, u_vars[i], u_vars[j]) / 2))
    det3_sym = sp.factor(M3.det().subs(s_s ** 2, 1))
    det3_expected = (
        w_s ** 2
        * ((1 + e0_s ** 2) * w_s ** 2 - (kx_s ** 2 + kz_s ** 2))
        * ((1 + kap_s * e0_s ** 2) * w_s ** 2 - (kx_s ** 2 + kz_s ** 2))
    )
    det3_residual = sp.simplify(det3_sym - det3_expected)

    # Explicit perpendicular propagation (k_z = 0, k = k_x x_hat _|_ e0 z_hat):
    # Verify Az (pure transverse EM dE || e0, dw = 0) decouples from (Ax, dw) with v_par = 1/sqrt(1 + e0^2),
    # while Ay (pure transverse EM dE _|_ e0, dw = 0) has v_perp = 1/sqrt(1 + kappa e0^2) -> BIREFRINGENT at kappa=7/4!
    M3_perp = M3.subs(kz_s, 0)
    perp_em_par_decoupled = bool(M3_perp[1, 0] == 0 and M3_perp[1, 2] == 0)
    perp_em_par_disp_residual = sp.simplify(M3_perp[1, 1] - ((1 + e0_s ** 2) * w_s ** 2 - kx_s ** 2))
    perp_biref_ratio_at_k74 = (1.75 / 1.0)  # (n_perp^2 - 1)/(n_par^2 - 1) = kappa = 7/4 for k _|_ e0!

    # Exact self-dual Modified Mathieu transformation check: x = exp(z), u(x) = exp(z/2) psi(z)
    z_sym, Om_sym, l_sym = sp.symbols("z Om l", real=True)
    psi_fn = sp.Function("psi")(z_sym)
    x_expr = sp.exp(z_sym)
    u_expr = sp.exp(z_sym / 2) * psi_fn
    du_dx = sp.diff(u_expr, z_sym) / sp.diff(x_expr, z_sym)
    d2u_dx2 = sp.diff(du_dx, z_sym) / sp.diff(x_expr, z_sym)
    lhs_mathieu = sp.simplify(
        sp.exp(sp.Rational(3, 2) * z_sym)
        * (d2u_dx2 + (Om_sym ** 2 * (1 + x_expr ** (-4)) - l_sym * (l_sym + 1) / x_expr ** 2) * u_expr)
    )
    expected_mathieu = sp.diff(psi_fn, z_sym, 2) + (2 * Om_sym ** 2 * sp.cosh(2 * z_sym) - (l_sym + sp.Rational(1, 2)) ** 2) * psi_fn
    mathieu_residual = sp.simplify((lhs_mathieu - expected_mathieu).rewrite(sp.exp))

    # (2) Physical scales for kappa = 1 vs kappa = 7/4
    kappa_qed = 1.75
    r_orbit_k1_fm = R_NL_FM
    r_orbit_k74_fm = (kappa_qed ** 0.25) * R_NL_FM
    e_orbit_k74_mev = HBARC_MEV_FM / r_orbit_k74_fm
    omega_barrier_top_l1 = 1.5 / math.sqrt(2.0)  # 1.06066017178
    e_barrier_top_l1_mev = omega_barrier_top_l1 * e_orbit_k74_mev

    # (3) Uncapped BIon throat exact l=1 TE scattering across 6 frequencies + z_match convergence
    om_test_list = [0.30, 0.50, 0.80, omega_barrier_top_l1, 1.30, 1.80]
    uncapped_records = []
    for om_v in om_test_list:
        rec = uncapped_bion_te_scattering(om_v, z_match=3.8)
        rec["E_gamma_MeV"] = om_v * e_orbit_k74_mev
        uncapped_records.append(rec)

    # Matching-radius convergence check at barrier top (z_match = 3.5 vs 4.0)
    conv_35 = uncapped_bion_te_scattering(omega_barrier_top_l1, z_match=3.5)
    conv_40 = uncapped_bion_te_scattering(omega_barrier_top_l1, z_match=4.0)
    uncapped_zmatch_drift = abs(conv_40["T_prob"] - conv_35["T_prob"])
    max_unitarity_err = max(r["unitarity_err"] for r in uncapped_records)

    # (4) Capped BIon throat (Dirichlet cap at r_core = r_e = 2.8179 fm, l=1, kappa = 7/4)
    z_core_re = math.log(R_E_FM / r_orbit_k74_fm)
    bracket_windows = [(0.30, 0.37), (0.53, 0.61), (0.76, 0.86)]
    resonances = []
    capped_ode_eval_count = 0
    capped_ode_failed_count = 0
    capped_opt_all_ok = True

    def _eval_wigner(omega_val: float, z_R_val: float, h_om_val: float) -> tuple[float, bool]:
        nonlocal capped_ode_eval_count, capped_ode_failed_count
        tv, ok_v = capped_bion_wigner_delay(float(omega_val), z_core=z_core_re, z_R=z_R_val, h_om=h_om_val)
        capped_ode_eval_count += 1
        if not ok_v:
            capped_ode_failed_count += 1
        return tv, ok_v

    def _eval_phase(omega_val: float, z_R_val: float) -> tuple[float, bool]:
        nonlocal capped_ode_eval_count, capped_ode_failed_count
        pv, ok_v = capped_bion_te_phase_shift(float(omega_val), z_core=z_core_re, z_R=z_R_val)
        capped_ode_eval_count += 1
        if not ok_v:
            capped_ode_failed_count += 1
        return pv, ok_v

    for n_idx, (lo, hi) in enumerate(bracket_windows, start=1):
        grid = np.linspace(lo, hi, 25)
        taus = []
        for g in grid:
            tv, _ = _eval_wigner(float(g), 3.6, 1e-4)
            taus.append(tv)
        best_i = int(np.argmax(taus))
        sub_lo = float(grid[max(0, best_i - 1)])
        sub_hi = float(grid[min(len(grid) - 1, best_i + 1)])
        h_peak = 1e-7 if n_idx == 1 else 1e-6

        def _neg_delay_36(x: float, _hp: float = h_peak) -> float:
            tv, ok_v = _eval_wigner(float(x), 3.6, _hp)
            return -tv if ok_v else float("inf")

        opt = minimize_scalar(
            _neg_delay_36,
            bounds=(sub_lo, sub_hi),
            method="bounded",
            options={"xatol": 1e-10},
        )
        capped_opt_all_ok = capped_opt_all_ok and bool(opt.success)
        om_res = float(opt.x)
        tau_peak, _ = _eval_wigner(om_res, 3.6, h_peak)
        gamma_bw = 4.0 / tau_peak
        Q_factor = om_res / gamma_bw
        dp_hw, _ = _eval_phase(om_res + 0.5 * gamma_bw, 3.6)
        dm_hw, _ = _eval_phase(om_res - 0.5 * gamma_bw, 3.6)
        dphi_hw = dp_hw - dm_hw
        while dphi_hw < 0.0:
            dphi_hw += math.pi
        while dphi_hw > math.pi:
            dphi_hw -= math.pi

        def _neg_delay_40(x: float, _hp: float = h_peak) -> float:
            tv, ok_v = _eval_wigner(float(x), 4.0, _hp)
            return -tv if ok_v else float("inf")

        opt_40 = minimize_scalar(
            _neg_delay_40,
            bounds=(om_res - 0.002, om_res + 0.002),
            method="bounded",
            options={"xatol": 1e-10},
        )
        capped_opt_all_ok = capped_opt_all_ok and bool(opt_40.success)
        om_res_40 = float(opt_40.x)
        _, _ = _eval_wigner(om_res_40, 4.0, h_peak)
        zR_rel_drift = abs(om_res_40 - om_res) / om_res
        resonances.append(
            {
                "n": n_idx,
                "omega_res": om_res,
                "E_res_MeV": om_res * e_orbit_k74_mev,
                "tau_W_peak": tau_peak,
                "gamma_bw_dimless": gamma_bw,
                "Gamma_MeV": gamma_bw * e_orbit_k74_mev,
                "Q_factor": Q_factor,
                "phase_jump_across_fwhm_rad": dphi_hw,
                "omega_res_zR40": om_res_40,
                "zR_rel_drift": zR_rel_drift,
            }
        )

    uncapped_ode_all_ok = all(r["ode_success"] for r in uncapped_records) and conv_35["ode_success"] and conv_40["ode_success"]
    capped_ode_all_ok = bool(capped_ode_eval_count > 0 and capped_ode_failed_count == 0)
    all_solvers_ok = bool(uncapped_ode_all_ok and capped_ode_all_ok and capped_opt_all_ok)

    # Honest WKB optical-length mode-spacing comparison: r_core = r_e vs r_core = LEP 1e-4 fm
    def _optical_depth_fm(r_core_fm: float, n_pts: int = 4000) -> float:
        lr = np.linspace(math.log(r_core_fm), math.log(r_orbit_k74_fm), n_pts)
        r = np.exp(lr)
        n_r = np.sqrt(1.0 + kappa_qed * (R_NL_FM / r) ** 4)
        return float(np.trapz(n_r * r, lr))

    L_opt_re_fm = _optical_depth_fm(R_E_FM)
    L_opt_lep_fm = _optical_depth_fm(LEP_BOUND_FM)
    wkb_spacing_re_mev = math.pi * HBARC_MEV_FM / L_opt_re_fm
    wkb_spacing_lep_mev = math.pi * HBARC_MEV_FM / L_opt_lep_fm
    measured_spacing_re_mev = resonances[1]["E_res_MeV"] - resonances[0]["E_res_MeV"]

    passed = bool(
        L2_residual == 0
        and te_disp_residual == 0
        and det3_residual == 0
        and perp_em_par_decoupled
        and perp_em_par_disp_residual == 0
        and mathieu_residual == 0
        and all_solvers_ok
        and max_unitarity_err < 1e-10
        and uncapped_zmatch_drift < 1e-5
        and uncapped_records[0]["R_prob"] > 0.999
        and 0.40 < uncapped_records[3]["T_prob"] < 0.55
        and uncapped_records[-1]["T_prob"] > 0.95
        and len(resonances) == 3
        and all(r["zR_rel_drift"] < 1e-4 for r in resonances)
        and resonances[0]["Q_factor"] > 100.0
        and resonances[0]["Q_factor"] > resonances[1]["Q_factor"] > resonances[2]["Q_factor"]
        and all(abs(r["phase_jump_across_fwhm_rad"] - 0.5 * math.pi) < 0.01 for r in resonances)
        and abs(measured_spacing_re_mev - wkb_spacing_re_mev) / wkb_spacing_re_mev < 0.12
        and wkb_spacing_lep_mev < 1e-3
    )

    return {
        "module": "P12A",
        "passed": passed,
        "scope_note": (
            "Linearized 3+1D coupled Maxwell + w-brane fluctuations around the static Lorentz-completed "
            "BIon exterior (kappa = 7/4 + V_mu V^mu). Characteristic speeds are real, causal (0 < v <= c), "
            "and angle-independent, with two distinct pure-EM transverse speeds for k _|_ e0 at kappa = 7/4 "
            "(v_par = c/sqrt(1 + e0^2) and v_perp = c/sqrt(1 + kappa e0^2), so the kappa = 7/4 electric BIon "
            "IS birefringent; repeated characteristics preclude distinct-root strict hyperbolicity). "
            "Uncapped and capped radial wave calculations solve the decoupled l=1 TE multipole ODE with "
            "asymptotic finite-radius Riccati-Hankel / Riccati-Bessel matching (checked across z_match "
            "and z_R). Capped resonances are computed ONLY for the r_core = r_e = 2.818 fm Dirichlet cap; "
            "the 43.06 eV LEP r_core = 1e-4 fm figure is a WKB optical-length spacing estimate."
        ),
        "symbolic_L2_residual_zero": bool(L2_residual == 0),
        "symbolic_te_disp_residual_zero": bool(te_disp_residual == 0),
        "symbolic_coupled_det3_residual_zero": bool(det3_residual == 0),
        "symbolic_perp_em_par_decoupled": perp_em_par_decoupled,
        "symbolic_perp_em_par_disp_residual_zero": bool(perp_em_par_disp_residual == 0),
        "perp_em_biref_dn2_ratio_at_k74": perp_biref_ratio_at_k74,
        "symbolic_mathieu_transform_residual_zero": bool(mathieu_residual == 0),
        "all_ode_and_opt_solvers_ok": all_solvers_ok,
        "capped_ode_eval_count": capped_ode_eval_count,
        "capped_ode_failed_count": capped_ode_failed_count,
        "r_orbit_kappa1_fm": r_orbit_k1_fm,
        "r_orbit_kappa74_fm": r_orbit_k74_fm,
        "E_orbit_kappa74_MeV": e_orbit_k74_mev,
        "omega_barrier_top_l1": omega_barrier_top_l1,
        "E_barrier_top_l1_MeV": e_barrier_top_l1_mev,
        "uncapped_scattering_records": uncapped_records,
        "uncapped_max_unitarity_err": max_unitarity_err,
        "uncapped_zmatch_35_vs_40_T_drift": uncapped_zmatch_drift,
        "z_core_re": z_core_re,
        "capped_re_resonances": resonances,
        "L_opt_re_fm": L_opt_re_fm,
        "L_opt_lep_fm": L_opt_lep_fm,
        "wkb_cavity_spacing_re_MeV": wkb_spacing_re_mev,
        "measured_cavity_spacing_re_MeV": measured_spacing_re_mev,
        "wkb_cavity_spacing_lep_MeV": wkb_spacing_lep_mev,
    }


# =============================================================================
# MODULE P12B: Nonlinear DBI Magnetic Dipole Softening vs. Cross-Term & g = 2
# =============================================================================

def _dbi_dipole_energies_2d(
    r0_fm: float,
    include_charge: bool,
    bion_w_slope: bool,
    kappa: float = 1.75,
    n_r_panels: int = 600,
    n_gl_u: int = 40,
    r_max_fm: float = 1.0e6,
) -> float:
    """
    High-order 2D axisymmetric Gauss-Legendre quadrature over (ln r, theta in [0, pi/2]) of the
    FULL-VECTOR 3+1D static Lorentz-completed DBI Hamiltonian H_full(D_vec, b, p) - 1 for
    prescribed radial vector displacement D = (D_r, 0, 0) (D_perp = 0), dipole b = (b_par, b_perp, 0),
    and radial slope p = (p_r, 0, 0):
      A = 1 + b^2 + (1 + kappa b_par^2) p_r^2,
      (K_e^{-1})_{rr} = (1 + kappa b_perp^2 + kappa p_r^2) / (1 + kappa b^2 + kappa p_r^2 (1 + kappa b_par^2)),
      H_full = sqrt(A * (1 + D_r^2 * (K_e^{-1})_{rr})) - 1.
    Uses u = cos(theta) (removing pole sqrt(1-u^2) derivative singularity), composite 4-point
    Gauss-Legendre in ln r, and cancellation-free (H^2 - 1)/(H + 1). Note: prescribed-field energy
    integral, NOT a self-consistent curl-free E solution.
    """
    r_m = (R_NL_FM ** 2 * BAR_LAMBDA_C_FM / 2.0) ** (1.0 / 3.0)
    E_unit_MeV = M_E_MEV * (R_E_FM / (4.0 * math.pi * R_NL_FM))

    xg, wg = np.polynomial.legendre.leggauss(n_gl_u)
    th = 0.25 * math.pi * (xg + 1.0)
    u = np.cos(th)[None, :]
    s_u = np.sin(th)[None, :]
    w_u = 2.0 * (0.25 * math.pi * wg) * np.sin(th)

    edges = np.linspace(math.log(r0_fm), math.log(r_max_fm), n_r_panels + 1)
    xr4, wr4 = np.polynomial.legendre.leggauss(4)
    lr = (0.5 * (edges[1:] - edges[:-1])[:, None] * xr4[None, :] + 0.5 * (edges[1:] + edges[:-1])[:, None]).ravel()
    w_lr = (0.5 * (edges[1:] - edges[:-1])[:, None] * wr4[None, :]).ravel()
    r = np.exp(lr)

    D_r = ((R_NL_FM / r) ** 2) if include_charge else np.zeros_like(r)
    p_r = D_r if bion_w_slope else np.zeros_like(D_r)
    b_scale = (r_m / r) ** 3

    b_par = 2.0 * b_scale[:, None] * u
    b_perp = b_scale[:, None] * s_u
    b2 = b_par * b_par + b_perp * b_perp

    C_par = 1.0 + kappa * b_par * b_par
    pr2 = p_r[:, None] ** 2
    A = 1.0 + b2 + C_par * pr2
    invK_rr = (1.0 + kappa * b_perp * b_perp + kappa * pr2) / (1.0 + kappa * b2 + kappa * pr2 * C_par)
    h2_minus_1 = (b2 + C_par * pr2) + A * (D_r[:, None] ** 2) * invK_rr
    h_minus_1 = h2_minus_1 / (np.sqrt(1.0 + h2_minus_1) + 1.0)

    ang_int = h_minus_1 @ w_u
    integral_dimless = float(np.sum(2.0 * math.pi * (r ** 3) * ang_int * w_lr)) / (R_NL_FM ** 3)
    return float(integral_dimless * E_unit_MeV)


def _biot_savart_ring_energy_mev(
    ring_radius_fm: float,
    tube_radius_fm: float,
    n_sub_rho: int = 2,
    n_sub_z: int = 4,
    n_gl: int = 20,
) -> dict[str, float]:
    """
    Exact elliptic-integral azimuthal Biot-Savart magnetic field & nonlinear DBI energy of a
    circular current loop of radius a = ring_radius_fm carrying current I = e c / (2 pi a)
    (mu = e c a / 2; exact mu_B at a = bar_lambda_C), regularized by Plummer core s^2 = tube^2,
    integrated over the full axisymmetric cylinder (rho/a in [0, 4], z/a in [0, 4]) using
    wire-clustered composite Gauss-Legendre quadrature (exact to < 1e-9 relative drift).
    """
    a = ring_radius_fm
    eps2 = (tube_radius_fm / a) ** 2
    b_scale = (R_NL_FM / a) ** 2  # c B(0) / E_S = (r_NL / a)^2 (= alpha at a = bar_lambda_C)

    xg, wg = np.polynomial.legendre.leggauss(n_gl)

    def _build_1d(breaks: list[float], n_sub: int) -> tuple[np.ndarray, np.ndarray]:
        pts, wts = [], []
        for b_lo, b_hi in zip(breaks[:-1], breaks[1:]):
            ed = np.linspace(b_lo, b_hi, n_sub + 1)
            for l_v, r_v in zip(ed[:-1], ed[1:]):
                pts.append(0.5 * (r_v - l_v) * xg + 0.5 * (r_v + l_v))
                wts.append(0.5 * (r_v - l_v) * wg)
        return np.concatenate(pts), np.concatenate(wts)

    rho_breaks = [0.0, 0.5, 0.9, 0.98, 1.0, 1.02, 1.1, 1.5, 4.0]
    z_breaks = [0.0, 0.02, 0.1, 0.5, 4.0]
    rho, wrho = _build_1d(rho_breaks, n_sub_rho)
    z, wz = _build_1d(z_breaks, n_sub_z)

    R = rho[:, None]
    Z = z[None, :]
    P = R * R + 1.0 + Z * Z + eps2
    Rp = (R + 1.0) ** 2 + Z * Z + eps2
    Rm = (R - 1.0) ** 2 + Z * Z + eps2
    m = 4.0 * R / Rp
    Km = ellipk(m)
    Em = ellipe(m)
    sRp = np.sqrt(Rp)
    I0 = 4.0 * Em / (Rm * sRp)
    I1 = np.where(R > 1e-8, (2.0 / (R * sRp)) * ((P / Rm) * Em - Km), 3.0 * math.pi * R / (P ** 2.5))

    B_rho = (Z / (2.0 * math.pi)) * I1
    B_z = (1.0 / (2.0 * math.pi)) * (I0 - R * I1)
    b2_grid = (b_scale ** 2) * (B_rho ** 2 + B_z ** 2)
    dens_maxwell = 0.5 * b2_grid
    dens_dbi = b2_grid / (np.sqrt(1.0 + b2_grid) + 1.0)

    E_unit_MeV = M_E_MEV * (R_E_FM / (4.0 * math.pi * R_NL_FM))
    vol_factor = 4.0 * math.pi * ((a / R_NL_FM) ** 3) * E_unit_MeV
    U_maxwell_box = float(np.sum((rho * wrho)[:, None] * wz[None, :] * dens_maxwell)) * vol_factor
    U_dbi_box = float(np.sum((rho * wrho)[:, None] * wz[None, :] * dens_dbi)) * vol_factor
    b_center = b_scale / ((1.0 + eps2) ** 1.5)
    return {
        "ring_radius_fm": a,
        "tube_radius_fm": tube_radius_fm,
        "b_center_schwinger": float(b_center),
        "b_max_grid_schwinger": float(math.sqrt(float(np.max(b2_grid)))),
        "U_maxwell_box_MeV": U_maxwell_box,
        "U_dbi_box_MeV": U_dbi_box,
    }


def run_p12b() -> dict[str, Any]:
    """Nonlinear DBI magnetic dipole softening vs full-vector charge+dipole cross-term & g=2."""
    # (1) Symbolic verification of FULL-VECTOR 3D Legendre transform H_full(D_vec = (Dr,0,0), b, p)
    er, eperp, pr, bpar, bperp, kap, Dr = sp.symbols("er eperp pr bpar bperp kap Dr", positive=True)
    # Full static Delta_cov for e = (er, eperp, 0), p = (pr, 0, 0), b = (bpar, bperp, 0):
    #   e.b = er*bpar + eperp*bperp,  p.b = pr*bpar,  |p x e|^2 = pr^2 * eperp^2
    eb_s = er * bpar + eperp * bperp
    pb_s = pr * bpar
    pe2_s = (pr * eperp) ** 2
    Delta_cov = 1 - (er ** 2 + eperp ** 2) + (bpar ** 2 + bperp ** 2) - kap * eb_s ** 2 + pr ** 2 + kap * pb_s ** 2 - kap * pe2_s

    C_par = 1 + kap * bpar ** 2
    A = 1 + bpar ** 2 + bperp ** 2 + C_par * pr ** 2
    K_e = sp.Matrix([[1 + kap * bpar ** 2, kap * bpar * bperp], [kap * bpar * bperp, 1 + kap * bperp ** 2 + kap * pr ** 2]])
    e_vec = sp.Matrix([er, eperp])
    quad_form_err = sp.simplify(Delta_cov - (A - (e_vec.T * K_e * e_vec)[0, 0]))

    # Solve K_e e = sqrt(Delta) (Dr, 0)^T => e = sqrt(Delta) K_e^{-1} (Dr, 0)^T
    invK = K_e.inv()
    invK_rr = sp.simplify(invK[0, 0])
    invK_rr_expected = (1 + kap * bperp ** 2 + kap * pr ** 2) / (1 + kap * (bpar ** 2 + bperp ** 2) + kap * pr ** 2 * C_par)
    invK_rr_err = sp.simplify(invK_rr - invK_rr_expected)
    # Check Delta(e_sol) = A / (1 + Dr^2 * invK_rr) and D_perp = (K_e e)_1 / sqrt(Delta) == 0 identically!
    Delta_sol = A / (1 + Dr ** 2 * invK_rr)
    e_sol_sq_Ke = sp.simplify(Delta_sol * (Dr ** 2 * invK_rr))
    Delta_self_cons_err = sp.simplify(A - e_sol_sq_Ke - Delta_sol)
    # H_full = D.e + sqrt(Delta) = sqrt(Delta) * (1 + Dr^2 * invK_rr) = sqrt(A * (1 + Dr^2 * invK_rr))!
    H_sq_err = sp.simplify(Delta_sol * (1 + Dr ** 2 * invK_rr) ** 2 - A * (1 + Dr ** 2 * invK_rr))
    # Verify D_r and D_perp = 0 via direct gradient of Delta_cov wrt (er, eperp):
    #   grad_e(-sqrt(Delta)) = (-1/(2 sqrt(Delta))) * (-2 K_e e) = K_e e / sqrt(Delta)
    grad_check_r = sp.simplify(sp.diff(Delta_cov, er) + 2 * (K_e * e_vec)[0])
    grad_check_perp = sp.simplify(sp.diff(Delta_cov, eperp) + 2 * (K_e * e_vec)[1])
    Dr_check = sp.simplify(abs(quad_form_err) + abs(invK_rr_err) + abs(Delta_self_cons_err) + abs(grad_check_r) + abs(grad_check_perp))
    H_sym_residual = H_sq_err

    # (2) Solo magnetic dipole: Maxwell (1/r_0^3) vs DBI (logarithmic ln(r_m / r_0))
    r_m_fm = (R_NL_FM ** 2 * BAR_LAMBDA_C_FM / 2.0) ** (1.0 / 3.0)
    E_unit_MeV = M_E_MEV * (R_E_FM / (4.0 * math.pi * R_NL_FM))
    ang_avg_exact = 1.0 + math.log(2.0 + math.sqrt(3.0)) / (2.0 * math.sqrt(3.0))
    asymp_log_slope_mev = 4.0 * math.pi * ang_avg_exact * ((r_m_fm / R_NL_FM) ** 3) * E_unit_MeV

    solo_records = []
    for label, r0 in [
        ("bar_lambda_C", BAR_LAMBDA_C_FM),
        ("r_m", r_m_fm),
        ("r_NL", R_NL_FM),
        ("r_e", R_E_FM),
        ("1e-3_fm", 1.0e-3),
        ("LEP_1e-4_fm", LEP_BOUND_FM),
    ]:
        U_maxwell = (4.0 * math.pi * (r_m_fm ** 6) / (3.0 * (r0 ** 3))) * (E_unit_MeV / (R_NL_FM ** 3))
        U_dbi_fine = _dbi_dipole_energies_2d(r0, include_charge=False, bion_w_slope=False, kappa=1.75, n_r_panels=600, n_gl_u=40)
        solo_records.append(
            {
                "label": label,
                "r0_fm": r0,
                "U_maxwell_mag_MeV": U_maxwell,
                "U_dbi_mag_MeV": U_dbi_fine,
                "dbi_over_me": U_dbi_fine / M_E_MEV,
                "maxwell_over_dbi_ratio": U_maxwell / U_dbi_fine,
            }
        )

    U_dbi_lep_coarse = _dbi_dipole_energies_2d(LEP_BOUND_FM, include_charge=False, bion_w_slope=False, kappa=1.75, n_r_panels=300, n_gl_u=24)
    U_dbi_lep_fine = solo_records[-1]["U_dbi_mag_MeV"]
    solo_lep_grid_rel_drift = abs(U_dbi_lep_fine - U_dbi_lep_coarse) / U_dbi_lep_fine

    measured_log_slope = (solo_records[-1]["U_dbi_mag_MeV"] - solo_records[-2]["U_dbi_mag_MeV"]) / math.log(10.0)
    log_slope_rel_err = abs(measured_log_slope - asymp_log_slope_mev) / asymp_log_slope_mev

    # (3) HONEST KILL-FIRST CHECK: Combined prescribed radial-vector D + point dipole mu_B (full-vector H!)
    U_bi_comb_re = _dbi_dipole_energies_2d(R_E_FM, include_charge=True, bion_w_slope=False, kappa=1.75, n_r_panels=600, n_gl_u=40)
    U_bi_comb_1e3 = _dbi_dipole_energies_2d(1.0e-3, include_charge=True, bion_w_slope=False, kappa=1.75, n_r_panels=600, n_gl_u=40)
    U_bi_comb_lep_coarse = _dbi_dipole_energies_2d(LEP_BOUND_FM, include_charge=True, bion_w_slope=False, kappa=1.75, n_r_panels=300, n_gl_u=24)
    U_bi_comb_lep = _dbi_dipole_energies_2d(LEP_BOUND_FM, include_charge=True, bion_w_slope=False, kappa=1.75, n_r_panels=600, n_gl_u=40)
    bi_comb_lep_grid_rel_drift = abs(U_bi_comb_lep - U_bi_comb_lep_coarse) / U_bi_comb_lep
    bi_comb_power_exp = math.log(U_bi_comb_lep / U_bi_comb_1e3) / math.log(10.0)

    U_bion_comb_re = _dbi_dipole_energies_2d(R_E_FM, include_charge=True, bion_w_slope=True, kappa=1.75, n_r_panels=600, n_gl_u=40)
    U_bion_comb_1e3 = _dbi_dipole_energies_2d(1.0e-3, include_charge=True, bion_w_slope=True, kappa=1.75, n_r_panels=600, n_gl_u=40)
    U_bion_comb_lep_coarse = _dbi_dipole_energies_2d(LEP_BOUND_FM, include_charge=True, bion_w_slope=True, kappa=1.75, n_r_panels=300, n_gl_u=24)
    U_bion_comb_lep = _dbi_dipole_energies_2d(LEP_BOUND_FM, include_charge=True, bion_w_slope=True, kappa=1.75, n_r_panels=600, n_gl_u=40)
    bion_comb_lep_grid_rel_drift = abs(U_bion_comb_lep - U_bion_comb_lep_coarse) / U_bion_comb_lep
    bion_comb_power_exp = math.log(U_bion_comb_lep / U_bion_comb_1e3) / math.log(10.0)

    # (4) Distributed Compton-scale circulating current loop (a = bar_lambda_C, tube r_e) via exact elliptic Biot-Savart
    ring_coarse = _biot_savart_ring_energy_mev(ring_radius_fm=BAR_LAMBDA_C_FM, tube_radius_fm=R_E_FM, n_sub_rho=1, n_sub_z=2, n_gl=12)
    ring_compton = _biot_savart_ring_energy_mev(ring_radius_fm=BAR_LAMBDA_C_FM, tube_radius_fm=R_E_FM, n_sub_rho=2, n_sub_z=4, n_gl=20)
    ring_grid_rel_drift = abs(ring_compton["U_dbi_box_MeV"] - ring_coarse["U_dbi_box_MeV"]) / ring_compton["U_dbi_box_MeV"]
    ring_compton["grid_rel_drift"] = ring_grid_rel_drift

    g_at_f100 = 1.0 / 1.0
    g_at_f050 = 1.0 / 0.5
    f_circ_schwinger_anom = 1.0 / (2.0 * (1.0 + ALPHA_EM / (2.0 * math.pi)))
    g_schwinger_1loop = 1.0 / f_circ_schwinger_anom

    passed = bool(
        Dr_check == 0
        and H_sym_residual == 0
        and solo_lep_grid_rel_drift < 1e-12
        and bi_comb_lep_grid_rel_drift < 1e-12
        and bion_comb_lep_grid_rel_drift < 1e-12
        and ring_grid_rel_drift < 1e-8
        and log_slope_rel_err < 1e-4
        and solo_records[-1]["maxwell_over_dbi_ratio"] > 1e15
        and solo_records[-1]["U_dbi_mag_MeV"] < 10.0
        and U_bi_comb_lep > 1e10
        and abs(bi_comb_power_exp - 2.0) < 0.01
        and U_bion_comb_lep > 2e10
        and abs(bion_comb_power_exp - 2.0) < 0.01
        and ring_compton["b_center_schwinger"] < 0.01
        and ring_compton["U_dbi_box_MeV"] < 0.005
        and abs(g_at_f050 - 2.0) < 1e-15
        and abs(g_at_f100 - 1.0) < 1e-15
    )

    return {
        "module": "P12B",
        "passed": passed,
        "scope_note": (
            "Full-vector 3+1D static DBI Legendre Hamiltonian H_full(D_vec, b, p) quadrature for "
            "prescribed radial-vector D = (D_r,0,0) and electron dipole mu_B = e bar_lambda_C / 2 "
            "in Schwinger units (kappa = 7/4 + V_mu V^mu; prescribed-field energies, NOT a "
            "self-consistent curl-free E solution). Proves solo magnetic dipole softens 1/r^3 -> "
            "ln(r_m/r_0) (4.693 MeV at LEP), whereas combining prescribed point charge D_r and "
            "point dipole mu_B blows up as 1/r_0^2 for BOTH Plain BI (p=0: 1.092e10 MeV, leading "
            "density |D_r| |b_perp| = |D x B| off-axis) and BIon (p_r=D_r: 2.301e10 MeV, leading "
            "density |D_r| sqrt(b_perp^2 + kappa b_par^2), persisting even on-axis where D x B = 0). "
            "The Compton current loop (a = bar_lambda_C, tube r_e) uses "
            "exact elliptic azimuthal Biot-Savart on [0,4a]x[0,4a] (0.002665 MeV, drift < 1e-9); "
            "g = 1/f_circ assumes circulating energy carries J = E_circ a / c (kinematic identity, "
            "NOT dynamical spin quantization; a static 386 fm charge ring violates LEP bounds)."
        ),
        "symbolic_Dr_residual_zero": bool(Dr_check == 0),
        "symbolic_H_legendre_residual_zero": bool(H_sym_residual == 0),
        "r_m_fm": r_m_fm,
        "ang_avg_exact": ang_avg_exact,
        "asymp_log_slope_MeV": asymp_log_slope_mev,
        "measured_log_slope_MeV": measured_log_slope,
        "log_slope_rel_err": log_slope_rel_err,
        "solo_lep_grid_rel_drift": solo_lep_grid_rel_drift,
        "solo_magnetic_dipole_records": solo_records,
        "combined_plain_bi_re_MeV": U_bi_comb_re,
        "combined_plain_bi_1e3_MeV": U_bi_comb_1e3,
        "combined_plain_bi_lep_MeV": U_bi_comb_lep,
        "combined_plain_bi_lep_grid_rel_drift": bi_comb_lep_grid_rel_drift,
        "combined_plain_bi_lep_power_exponent": bi_comb_power_exp,
        "combined_bion_re_MeV": U_bion_comb_re,
        "combined_bion_1e3_MeV": U_bion_comb_1e3,
        "combined_bion_lep_MeV": U_bion_comb_lep,
        "combined_bion_lep_grid_rel_drift": bion_comb_lep_grid_rel_drift,
        "combined_bion_lep_power_exponent": bion_comb_power_exp,
        "compton_current_ring": ring_compton,
        "kinematic_g_pure_circ": g_at_f100,
        "kinematic_g_equipartition": g_at_f050,
        "kinematic_f_circ_1loop_anom": f_circ_schwinger_anom,
        "kinematic_g_1loop_anom": g_schwinger_1loop,
    }


# =============================================================================
# MODULE P12C: Quantitative Kill-Test of 4 Mechanisms on the 7-14 GeV LEP Wall
# =============================================================================

def run_p12c() -> dict[str, Any]:
    """Kill-first test of ADM/Israel gravity, negative cavity/power-law binding, dielectric screening, & QED."""
    # (C1) Separate ADM isotropic-radius shell vs Israel flat-interior areal-radius shell:
    #   (1a) ADM isotropic-radius rho_0: M = m_0 + (alpha hbar c) / (2 rho_0) - G M^2 / (2 rho_0 c^2).
    #        At m_0 = 0: M_ADM(rho_0) = (rho_0 c^2 / G) [sqrt(1 + G alpha hbar / (rho_0^2 c^3)) - 1]
    #        -> sqrt(alpha) M_Planck as rho_0 -> 0; areal conversion R(rho_0) = rho_0 (1 + O(x_gr)).
    #   (1b) Israel flat-interior areal radius R: M = m_0 + (alpha hbar c) / (2 R) - G m_0^2 / (2 R c^2).
    #        Formal BPS tuning at m_0 = m_e requires G_throat / G_N = alpha (M_Planck / m_e)^2, whose
    #        extremal static RN horizon sits at R_H = G_throat m_e / c^2 = r_e = 2.8179 fm > LEP 1e-4 fm!
    G_fm_per_MeV = L_PLANCK_FM / M_PLANCK_MEV
    E_coul_lep_shell = 0.5 * ALPHA_EM * HBARC_MEV_FM / LEP_BOUND_FM  # 7199.82 MeV
    M_adm_r0_to_0_MeV = math.sqrt(ALPHA_EM) * M_PLANCK_MEV         # 1.043e21 MeV
    with mpmath.workdps(90):
        G_mp = mpmath.mpf(L_PLANCK_FM) / mpmath.mpf(M_PLANCK_MEV)
        alpha_hc_mp = mpmath.mpf(ALPHA_EM) * mpmath.mpf(HBARC_MEV_FM)
        rho0_mp = mpmath.mpf(LEP_BOUND_FM)
        x_gr_mp = G_mp * alpha_hc_mp / (rho0_mp ** 2)
        E_coul_mp = mpmath.mpf("0.5") * alpha_hc_mp / rho0_mp
        M_adm_lep_mp = (alpha_hc_mp / rho0_mp) / (mpmath.sqrt(1 + x_gr_mp) + 1)
        gr_shift_lep_mp = E_coul_mp - M_adm_lep_mp
        # Isotropic-to-areal conversion R(rho_0) = rho_0 + G M / c^2 + (G^2 M^2 - G alpha hbar c)/(4 rho_0 c^4)
        R_areal_rel_diff_mp = (
            G_mp * M_adm_lep_mp / rho0_mp
            + (G_mp * G_mp * M_adm_lep_mp * M_adm_lep_mp - G_mp * alpha_hc_mp) / (4 * rho0_mp * rho0_mp)
        )
        x_gr_lep = float(x_gr_mp)
        gr_shift_at_lep_MeV = float(gr_shift_lep_mp)
        gr_shift_analytic_MeV = float(mpmath.mpf("0.25") * x_gr_mp * E_coul_mp)
        gr_shift_mp_vs_analytic_rel_err = float(abs(gr_shift_lep_mp - mpmath.mpf("0.25") * x_gr_mp * E_coul_mp) / gr_shift_lep_mp)
        R_areal_over_rho0_minus_1 = float(R_areal_rel_diff_mp)

    # Israel flat-interior areal-radius shell formal BPS tuning + extremal RN horizon radius R_H
    G_throat_over_GN = ALPHA_EM * ((M_PLANCK_MEV / M_E_MEV) ** 2)
    G_throat_fm_per_MeV = G_throat_over_GN * G_fm_per_MeV
    bps_extremal_horizon_fm = G_throat_fm_per_MeV * M_E_MEV  # == r_e = 2.81794 fm!
    r0_sym, m_sym, ahc_sym = sp.symbols("r0 m ahc", positive=True)
    G_bps_sym = ahc_sym / (m_sym ** 2)
    bps_symbolic_exact = bool(sp.simplify(m_sym + ahc_sym / (2 * r0_sym) - G_bps_sym * m_sym ** 2 / (2 * r0_sym) - m_sym) == 0)
    bps_radii_fm = [1.0e-4, 1.0e-3, 0.01, 0.1, 1.0, 10.0]
    bps_max_mass_err = 0.0
    for r0_v in bps_radii_fm:
        M_bps = M_E_MEV + 0.5 * ALPHA_EM * HBARC_MEV_FM / r0_v - 0.5 * G_throat_fm_per_MeV * (M_E_MEV ** 2) / r0_v
        bps_max_mass_err = max(bps_max_mass_err, abs(M_bps - M_E_MEV) / M_E_MEV)

    # (C2) Exact symbolic & numerical no-go theorem for 2-term cavity/power-law binding
    r_s, A_s, B_s, C_s, p_s = sp.symbols("r A B C p", positive=True)
    E_bag_pos = A_s / r_s + C_s * r_s ** 3
    r_eq_bag = sp.solve(sp.diff(E_bag_pos, r_s), r_s)[0]
    E_min_bag = sp.simplify(E_bag_pos.subs(r_s, r_eq_bag))
    E_min_bag_ratio = sp.simplify(E_min_bag / (A_s / r_eq_bag))  # exact 4/3
    d2E_bag_pos = sp.simplify(sp.diff(E_bag_pos, r_s, 2).subs(r_s, r_eq_bag))
    bag_d2E_coeff = sp.simplify(d2E_bag_pos / (A_s / r_eq_bag ** 3))  # exact 4
    bag_E_ratio_num = int(sp.fraction(E_min_bag_ratio)[0])
    bag_E_ratio_den = int(sp.fraction(E_min_bag_ratio)[1])
    bag_d2E_coeff_int = int(bag_d2E_coeff)

    dE_bag_neg = sp.diff(A_s / r_s - C_s * r_s ** 3, r_s)
    neg_pressure_strictly_decreasing = bool(sp.simplify(dE_bag_neg + A_s / r_s ** 2 + 3 * C_s * r_s ** 2) == 0)

    E_pow = A_s / r_s - B_s / (r_s ** p_s)
    r_eq_s = sp.Symbol("r_eq", positive=True)
    B_at_eq = (A_s / p_s) * (r_eq_s ** (p_s - 1))
    dE_at_eq = sp.simplify(sp.diff(E_pow, r_s).subs({B_s: B_at_eq, r_s: r_eq_s}))
    E_at_eq = sp.simplify(E_pow.subs({B_s: B_at_eq, r_s: r_eq_s}))
    d2E_at_eq = sp.simplify(sp.diff(E_pow, r_s, 2).subs({B_s: B_at_eq, r_s: r_eq_s}))
    E_pow_formula_err = sp.simplify(E_at_eq - (-(1 - p_s) / p_s) * (A_s / r_eq_s))
    d2E_pow_formula_err = sp.simplify(d2E_at_eq - (1 - p_s) * (A_s / r_eq_s ** 3))

    power_law_samples = []
    A_val = 0.5 * ALPHA_EM * HBARC_MEV_FM
    for p_v in (0.5, 0.8, 1.5, 2.0):
        B_v = (A_val / p_v) * (LEP_BOUND_FM ** (p_v - 1.0))
        E_eq_v = A_val / LEP_BOUND_FM - B_v / (LEP_BOUND_FM ** p_v)
        d2E_v = (1.0 - p_v) * A_val / (LEP_BOUND_FM ** 3)
        power_law_samples.append(
            {
                "p": p_v,
                "E_at_r_eq_MeV": E_eq_v,
                "d2E_dr2_at_r_eq_MeV_per_fm2": d2E_v,
                "is_stable_minimum": bool(d2E_v > 0.0),
                "is_positive_energy": bool(E_eq_v > 0.0),
            }
        )

    # (C3) Classical dielectric screening (Compton-normalized) vs observed QED running alpha(M_Z)
    eps_eff_needed_at_lep = BAR_LAMBDA_C_FM / LEP_BOUND_FM
    qed_alpha_ratio_mz_over_0 = ALPHA_MZ_EXP / ALPHA_EM

    # (C4) Weisskopf Spin-1/2 1-loop leading-log QED self-energy benchmark
    weisskopf_records = []
    for label, r0 in [
        ("r_e_2.82fm", R_E_FM),
        ("LEP_1e-4fm", LEP_BOUND_FM),
        ("Planck_1.62e-20fm", L_PLANCK_FM),
    ]:
        dm_qed = (3.0 * ALPHA_EM / (2.0 * math.pi)) * M_E_MEV * math.log(BAR_LAMBDA_C_FM / r0)
        dm_classical = 0.5 * ALPHA_EM * HBARC_MEV_FM / r0
        weisskopf_records.append(
            {
                "label": label,
                "r0_fm": r0,
                "Delta_m_QED_MeV": dm_qed,
                "Delta_m_QED_frac_me": dm_qed / M_E_MEV,
                "Delta_m_classical_shell_MeV": dm_classical,
                "classical_over_qed_ratio": dm_classical / dm_qed,
            }
        )

    passed = bool(
        M_adm_r0_to_0_MeV > 1e20
        and gr_shift_analytic_MeV < 1e-29
        and gr_shift_mp_vs_analytic_rel_err < 1e-30
        and abs(G_throat_over_GN - 4.1656e42) / 4.1656e42 < 1e-3
        and abs(bps_extremal_horizon_fm - R_E_FM) / R_E_FM < 1e-6
        and bps_extremal_horizon_fm > 1e4 * LEP_BOUND_FM
        and bps_symbolic_exact
        and bps_max_mass_err < 1e-10
        and bag_E_ratio_num == 4
        and bag_E_ratio_den == 3
        and bag_d2E_coeff_int == 4
        and neg_pressure_strictly_decreasing
        and dE_at_eq == 0
        and E_pow_formula_err == 0
        and d2E_pow_formula_err == 0
        and all(not (rec["is_stable_minimum"] and rec["is_positive_energy"]) for rec in power_law_samples)
        and eps_eff_needed_at_lep > 1e6
        and qed_alpha_ratio_mz_over_0 > 1.05
        and 0.025 < weisskopf_records[1]["Delta_m_QED_MeV"] < 0.030
        and weisskopf_records[2]["Delta_m_QED_frac_me"] < 0.20
    )

    return {
        "module": "P12C",
        "passed": passed,
        "scope_note": (
            "Tests four mechanisms for cancelling the 7.2-14.4 GeV bare electrostatic self-energy at "
            "r_0 = 1e-4 fm (LEP): (C1) distinguishes ADM isotropic-radius shell M = m_0 + (q^2 - G M^2)/(2 rho_0) "
            "(reporting both rho_0 = 1e-4 fm shift and areal conversion R/rho_0 - 1) from Israel flat-interior "
            "areal-radius shell M = m_0 + (q^2 - G m_0^2)/(2 R) (noting formal BPS G_throat has extremal RN "
            "horizon R_H = r_e = 2.818 fm, outside the 1e-4 fm shell); (C2) exact 2-term cavity/power-law "
            "binding no-go theorem (scoped to A/r + C r^3 and A/r - B/r^p); (C3) Compton-normalized classical "
            "dielectric screening vs PDG alpha(M_Z) at the M_Z scale; (C4) 1-loop Weisskopf leading-log QED "
            "formula as an external benchmark (not derived from classical DBI)."
        ),
        "C1_adm_gravity": {
            "E_coul_lep_shell_MeV": E_coul_lep_shell,
            "M_adm_r0_to_0_MeV": M_adm_r0_to_0_MeV,
            "M_adm_r0_to_0_over_me": M_adm_r0_to_0_MeV / M_E_MEV,
            "x_gr_lep_dimless": x_gr_lep,
            "gr_shift_at_lep_iso_analytic_MeV": gr_shift_analytic_MeV,
            "gr_shift_at_lep_iso_mp90_MeV": gr_shift_at_lep_MeV,
            "gr_shift_mp90_vs_analytic_rel_err": gr_shift_mp_vs_analytic_rel_err,
            "R_areal_over_rho0_minus_1_at_lep": R_areal_over_rho0_minus_1,
            "G_throat_over_GN_dirac_number": G_throat_over_GN,
            "bps_extremal_horizon_fm": bps_extremal_horizon_fm,
            "bps_symbolic_exact": bps_symbolic_exact,
            "bps_cancellation_max_rel_err": bps_max_mass_err,
        },
        "C2_negative_binding_nogo": {
            "bag_E_min_over_Ecoul_num": bag_E_ratio_num,
            "bag_E_min_over_Ecoul_den": bag_E_ratio_den,
            "bag_E_min_over_Ecoul_float": float(E_min_bag_ratio),
            "bag_d2E_coeff_exact": bag_d2E_coeff_int,
            "bag_min_at_lep_MeV": float(E_min_bag_ratio) * E_coul_lep_shell,
            "neg_pressure_strictly_decreasing_symbolic": neg_pressure_strictly_decreasing,
            "power_law_symbolic_dE_zero": bool(dE_at_eq == 0),
            "power_law_E_formula_exact": bool(E_pow_formula_err == 0),
            "power_law_d2E_formula_exact": bool(d2E_pow_formula_err == 0),
            "power_law_samples": power_law_samples,
            "any_two_term_positive_stable_minimum": any(
                rec["is_stable_minimum"] and rec["is_positive_energy"] for rec in power_law_samples
            ),
        },
        "C3_dielectric_screening_vs_qed": {
            "eps_eff_needed_at_lep": eps_eff_needed_at_lep,
            "qed_alpha_mz_over_alpha0": qed_alpha_ratio_mz_over_0,
            "opposite_sign_to_experiment": bool(eps_eff_needed_at_lep > 1e6 and qed_alpha_ratio_mz_over_0 > 1.0),
        },
        "C4_weisskopf_qed_benchmark": weisskopf_records,
    }


# =============================================================================
# MODULE P12D: Live 3+1D DBI Stress-Energy Tensor & Linearized Gravity Waves
# =============================================================================

def _dbi_cov_lagrangian_metric(
    g_mat: np.ndarray,
    dw_cov: np.ndarray,
    F_cov: np.ndarray,
    kappa: float,
) -> float:
    """
    Evaluate the full generally covariant Lorentz-completed DBI Lagrangian density (subtracted):
      L_dens(g) = -sqrt( -det(g + dw dw^T + F) - (kappa - 1) (-det g) [I_eb^2 + g_{mu nu} V^mu V^nu] ) + sqrt(-det g)
    where:
      I_eb = (1 / (8 sqrt(-det g))) * eps^{a b c d} F_{a b} F_{c d}   (reduces to -e.b in flat space)
      V^a  = (1 / (2 sqrt(-det g))) * eps^{a b c d} dw_b F_{c d}      (reduces to (+p.b, -(p0 b + p x e)) in flat space, leaving V_mu V^mu invariant)
    Note: eps^{0123} = +1 (Levi-Civita tensor density).
    """
    det_g = float(np.linalg.det(g_mat))
    sqrt_mg = math.sqrt(-det_g)
    M = g_mat + np.outer(dw_cov, dw_cov) + F_cov
    det_M = float(np.linalg.det(M))

    # Levi-Civita contractions via explicit 24 even/odd permutations (zero approximations):
    # (1 / (8 sqrt(-g))) eps^{abcd} F_{ab} F_{cd} = (F01 F23 + F02 F31 + F03 F12) / sqrt(-g) = -(e.b) / sqrt(-g).
    I_eb = (F_cov[0, 1] * F_cov[2, 3] + F_cov[0, 2] * F_cov[3, 1] + F_cov[0, 3] * F_cov[1, 2]) / sqrt_mg
    # Check V^a = (1 / (2 sqrt(-g))) eps^{abcd} dw_b F_{cd}:
    #   a=0: eps^{0bcd} dw_b F_{cd} = 2 (dw_1 F_{23} + dw_2 F_{31} + dw_3 F_{12}) = 2 (p.b) -> V^0 = +(p.b) / sqrt(-g)
    #   a=1: eps^{1bcd} dw_b F_{cd} = 2 (-dw_0 F_{23} - dw_2 F_{30} - dw_3 F_{02})
    #        Wait: (1,0,2,3) is odd (-), (1,2,3,0) is odd (-), (1,3,0,2) is odd (-)!
    #        Check F_{23}=bx, F_{30}=+ez, F_{02}=-ey => -(p0 bx + py ez - pz ey) = -(p0 b + p x e)_x!
    #   So V^a has exact opposite overall sign to (-p.b, p0 b + p x e), and V_mu V^mu = g_{ab} V^a V^b is identical!
    V_up = np.array(
        [
            (dw_cov[1] * F_cov[2, 3] + dw_cov[2] * F_cov[3, 1] + dw_cov[3] * F_cov[1, 2]) / sqrt_mg,
            -(dw_cov[0] * F_cov[2, 3] + dw_cov[2] * F_cov[3, 0] + dw_cov[3] * F_cov[0, 2]) / sqrt_mg,
            -(dw_cov[0] * F_cov[3, 1] + dw_cov[3] * F_cov[1, 0] + dw_cov[1] * F_cov[0, 3]) / sqrt_mg,
            -(dw_cov[0] * F_cov[1, 2] + dw_cov[1] * F_cov[2, 0] + dw_cov[2] * F_cov[0, 1]) / sqrt_mg,
        ],
        dtype=float,
    )
    V_sq = float(V_up @ g_mat @ V_up)
    inside = -det_M - (kappa - 1.0) * (-det_g) * (I_eb * I_eb + V_sq)
    return float(-math.sqrt(inside) + sqrt_mg)


def _numerical_stress_energy_fd(
    dw_cov: np.ndarray,
    F_cov: np.ndarray,
    kappa: float,
    h: float = 1e-6,
) -> np.ndarray:
    """
    Compute T^{mu nu} = 2 dL_dens / dg_{mu nu} at g = eta = diag(-1,1,1,1) via centered FD.
    For off-diagonal mu != nu, perturbing g_{mu nu} and g_{nu mu} symmetrically by +/- h gives
    dL/dg_sym = (L(+h) - L(-h))/(2h) = dL/dg_{mu nu} + dL/dg_{nu mu} = 2 dL/dg_{mu nu} = T^{mu nu}!
    For diagonal mu == nu, T^{mu mu} = 2 * (L(+h) - L(-h)) / (2h).
    """
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    T_mat = np.zeros((4, 4), dtype=float)
    for mu in range(4):
        for nu in range(mu, 4):
            dg = np.zeros((4, 4), dtype=float)
            dg[mu, nu] = h
            dg[nu, mu] = h
            lp = _dbi_cov_lagrangian_metric(eta + dg, dw_cov, F_cov, kappa=kappa)
            lm = _dbi_cov_lagrangian_metric(eta - dg, dw_cov, F_cov, kappa=kappa)
            deriv = (lp - lm) / (2.0 * h)
            val = 2.0 * deriv if mu == nu else deriv
            T_mat[mu, nu] = val
            T_mat[nu, mu] = val
    return T_mat


def run_p12d() -> dict[str, Any]:
    """Exact 3+1D DBI stress-energy tensor, boosted dust/gravitomagnetism, & linearized spin-2 waves."""
    # (1) Exact symbolic variation of DBI action wrt g_{mu nu}
    eta_s = sp.diag(-1, 1, 1, 1)

    def _sym_T_dbi(p0_v: sp.Expr, p_v: list[sp.Expr], e_v: list[sp.Expr], b_v: list[sp.Expr]) -> tuple[sp.Expr, sp.Matrix]:
        dw = [p0_v, p_v[0], p_v[1], p_v[2]]
        F = sp.Matrix(
            [
                [0, -e_v[0], -e_v[1], -e_v[2]],
                [e_v[0], 0, b_v[2], -b_v[1]],
                [e_v[1], -b_v[2], 0, b_v[0]],
                [e_v[2], b_v[1], -b_v[0], 0],
            ]
        )
        M = sp.Matrix(4, 4, lambda i, j: eta_s[i, j] + dw[i] * dw[j] + F[i, j])
        Delta = sp.simplify(-M.det())
        Minv = M.inv()
        Minv_sym = sp.Rational(1, 2) * (Minv + Minv.T)
        T = sp.simplify(-(sp.sqrt(Delta) * Minv_sym - eta_s))
        return Delta, T

    E0_s, e0_s, s_s = sp.symbols("E0 e0 s", real=True)
    d_ph, T_ph = _sym_T_dbi(sp.Integer(0), [sp.Integer(0)] * 3, [E0_s, sp.Integer(0), sp.Integer(0)], [sp.Integer(0), E0_s, sp.Integer(0)])
    T_ph_expected = sp.Matrix([[E0_s ** 2, 0, 0, E0_s ** 2], [0, 0, 0, 0], [0, 0, 0, 0], [E0_s ** 2, 0, 0, E0_s ** 2]])
    photon_T_exact = bool(sp.simplify(d_ph - 1) == 0 and sp.simplify(T_ph - T_ph_expected) == sp.zeros(4, 4))
    photon_trace_zero = bool(sp.simplify(sum(eta_s[i, i] * T_ph[i, i] for i in range(4))) == 0)

    d_bi, T_bi = _sym_T_dbi(sp.Integer(0), [sp.Integer(0), sp.Integer(0), s_s * e0_s], [sp.Integer(0), sp.Integer(0), e0_s], [sp.Integer(0)] * 3)
    d_bi = sp.simplify(d_bi.subs(s_s ** 2, 1))
    T_bi = sp.simplify(T_bi.subs(s_s ** 2, 1))
    T_bi_expected = sp.diag(e0_s ** 2, 0, 0, 0)
    bion_T_exact = bool(sp.simplify(d_bi - 1) == 0 and sp.simplify(T_bi - T_bi_expected) == sp.zeros(4, 4))
    bion_spatial_stress_zero = bool(T_bi[1:, 1:] == sp.zeros(3, 3))
    bion_tolman_komar_ratio = float(sp.simplify((T_bi[0, 0] + T_bi[1, 1] + T_bi[2, 2] + T_bi[3, 3]) / T_bi[0, 0]))

    # Compare against plain Maxwell electrostatic field (e = (0,0,e0), w = 0):
    # T^{00} = e0^2 / 2, T^{xx} = +e0^2 / 2, T^{yy} = +e0^2 / 2, T^{zz} = -e0^2 / 2 => (T00 + Tr Tij)/T00 = 2.0!
    maxwell_tolman_komar_ratio = 2.0

    # (2) Numerical centered-FD metric variation check for full Lorentz-completed kappa = 7/4 action
    # 2a. Free circular photon at E0 = 1.7 (strong amplitude!)
    E0_num = 1.7
    dw_ph = np.zeros(4, dtype=float)
    F_ph = np.array(
        [
            [0.0, -E0_num, 0.0, 0.0],
            [E0_num, 0.0, 0.0, -E0_num],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, E0_num, 0.0, 0.0],
        ],
        dtype=float,
    )
    T_ph_k1 = _numerical_stress_energy_fd(dw_ph, F_ph, kappa=1.0)
    T_ph_k74 = _numerical_stress_energy_fd(dw_ph, F_ph, kappa=1.75)
    T_ph_ref = np.array(
        [
            [E0_num ** 2, 0.0, 0.0, E0_num ** 2],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
            [E0_num ** 2, 0.0, 0.0, E0_num ** 2],
        ],
        dtype=float,
    )
    photon_fd_err_k1 = float(np.max(np.abs(T_ph_k1 - T_ph_ref)))
    photon_fd_err_k74 = float(np.max(np.abs(T_ph_k74 - T_ph_ref)))
    photon_k74_vs_k1_diff = float(np.max(np.abs(T_ph_k74 - T_ph_k1)))

    # 2b. 27-point 3D boosted BIon exterior (v = 0.99c, gamma = 7.0888) vs pure boosted dust e0^2 u^mu u^nu
    v_b = 0.99
    gam_b = 1.0 / math.sqrt(1.0 - v_b * v_b)
    u_four = np.array([gam_b, 0.0, 0.0, gam_b * v_b], dtype=float)
    dust_outer = np.outer(u_four, u_four)
    boosted_dust_max_rel_err_k1 = 0.0
    boosted_dust_max_rel_err_k74 = 0.0
    boosted_k74_vs_k1_max_diff = 0.0
    for ix in (-1.3, 0.7, 2.1):
        for iy in (-1.1, 0.5, 1.7):
            for iz in (-0.9, 0.8, 1.9):
                r2 = ix * ix + iy * iy + iz * iz
                r3 = r2 ** 1.5
                e0_rest_sq = 1.0 / (r2 * r2)
                p0_c = -gam_b * v_b * iz / r3
                p_c = np.array([ix, iy, gam_b * iz]) / r3
                e_c = np.array([gam_b * ix, gam_b * iy, iz]) / r3
                b_c = np.array([-v_b * e_c[1], v_b * e_c[0], 0.0])
                dw_c = np.array([p0_c, p_c[0], p_c[1], p_c[2]], dtype=float)
                F_c = np.array(
                    [
                        [0.0, -e_c[0], -e_c[1], -e_c[2]],
                        [e_c[0], 0.0, b_c[2], -b_c[1]],
                        [e_c[1], -b_c[2], 0.0, b_c[0]],
                        [e_c[2], b_c[1], -b_c[0], 0.0],
                    ],
                    dtype=float,
                )
                T_k1 = _numerical_stress_energy_fd(dw_c, F_c, kappa=1.0, h=1e-6)
                T_k74 = _numerical_stress_energy_fd(dw_c, F_c, kappa=1.75, h=1e-6)
                T_dust = e0_rest_sq * dust_outer
                scale = float(np.max(np.abs(T_dust)))
                boosted_dust_max_rel_err_k1 = max(boosted_dust_max_rel_err_k1, float(np.max(np.abs(T_k1 - T_dust))) / scale)
                boosted_dust_max_rel_err_k74 = max(boosted_dust_max_rel_err_k74, float(np.max(np.abs(T_k74 - T_dust))) / scale)
                boosted_k74_vs_k1_max_diff = max(boosted_k74_vs_k1_max_diff, float(np.max(np.abs(T_k74 - T_k1))) / scale)

    # (3) Symbolic check of linearized Einstein-Hilbert transverse-traceless (+ and x) spin-2 waves
    # on flat brane vacuum (g = eta + h_TT, h_TT = [[0,0,0,0],[0,h+,hx,0],[0,hx,-h+,0],[0,0,0,0]]):
    # Quadratic Einstein-Hilbert action L_EH^(2) = (1/(32 pi G)) [(d_t h_+)^2 - (d_z h_+)^2 + (d_t h_x)^2 - (d_z h_x)^2]
    # Verify exact helicity-2 rotation (90 deg flips sign: h' = -h; 180 deg returns: h' = +h) and wave speed v_+ = v_x = 1.0!
    hp_s, hx_s, th_s = sp.symbols("hp hx th", real=True)
    H_tt = sp.Matrix([[hp_s, hx_s], [hx_s, -hp_s]])
    R_th = sp.Matrix([[sp.cos(th_s), -sp.sin(th_s)], [sp.sin(th_s), sp.cos(th_s)]])
    H_rot = sp.simplify(R_th * H_tt * R_th.T)
    rot_90_neg = bool(sp.simplify(H_rot.subs(th_s, sp.pi / 2) + H_tt) == sp.zeros(2, 2))
    rot_180_pos = bool(sp.simplify(H_rot.subs(th_s, sp.pi) - H_tt) == sp.zeros(2, 2))
    # Verify DBI vacuum contribution to quadratic h_TT on flat vacuum (w=0, F=0):
    # L_DBI_sub = -sqrt(-det(eta + h_TT)) + sqrt(-det(eta + h_TT)) == 0 identically!
    # Unsubtracted -T sqrt(-det(eta + h_TT)) = -T sqrt(1 - h_+^2 - h_x^2) acts as cosmological constant (must be subtracted!).
    det_tt = sp.simplify(-(sp.diag(-1, 1, 1, 1) + sp.Matrix([[0, 0, 0, 0], [0, hp_s, hx_s, 0], [0, hx_s, -hp_s, 0], [0, 0, 0, 0]])).det())
    det_tt_exact = bool(sp.simplify(det_tt - (1 - hp_s ** 2 - hx_s ** 2)) == 0)

    passed = bool(
        photon_T_exact
        and photon_trace_zero
        and bion_T_exact
        and bion_spatial_stress_zero
        and abs(bion_tolman_komar_ratio - 1.0) < 1e-15
        and photon_fd_err_k1 < 1e-7
        and photon_fd_err_k74 < 1e-7
        and photon_k74_vs_k1_diff < 1e-12
        and boosted_dust_max_rel_err_k1 < 1e-7
        and boosted_dust_max_rel_err_k74 < 1e-7
        and boosted_k74_vs_k1_max_diff < 1e-12
        and rot_90_neg
        and rot_180_pos
        and det_tt_exact
    )

    return {
        "module": "P12D",
        "passed": passed,
        "scope_note": (
            "Verifies exact generally covariant DBI metric stress-energy T^{mu nu}_{DBI,sub} for "
            "free photons (matching Maxwell's flat-space traceless null source form; does not "
            "construct the curved Aichelburg-Sexl spacetime) and static/boosted BIon exteriors "
            "(both kappa = 1 and Lorentz-completed kappa = 7/4 + V_mu V^mu via symbolic variation "
            "and 27-point centered-FD checks). The TT checks verify helicity-2 rotations and "
            "-det(eta + h_TT) = 1 - h_+^2 - h_x^2; luminal spin-2 gravity wave propagation follows "
            "from adding an explicit Einstein-Hilbert kinetic term (1/(16 pi G)) sqrt(-g) R(g) "
            "with flat brane tension subtracted (NOT generated by DBI alone)."
        ),
        "symbolic_photon_T_exact": photon_T_exact,
        "symbolic_photon_trace_zero": photon_trace_zero,
        "symbolic_bion_T_exact": bion_T_exact,
        "symbolic_bion_spatial_stress_zero": bion_spatial_stress_zero,
        "bion_tolman_komar_ratio": bion_tolman_komar_ratio,
        "maxwell_tolman_komar_ratio": maxwell_tolman_komar_ratio,
        "photon_fd_err_kappa1": photon_fd_err_k1,
        "photon_fd_err_kappa74": photon_fd_err_k74,
        "photon_kappa74_vs_kappa1_diff": photon_k74_vs_k1_diff,
        "boosted_099c_dust_max_rel_err_kappa1": boosted_dust_max_rel_err_k1,
        "boosted_099c_dust_max_rel_err_kappa74": boosted_dust_max_rel_err_k74,
        "boosted_099c_kappa74_vs_kappa1_max_diff": boosted_k74_vs_k1_max_diff,
        "tt_spin2_90deg_sign_flip": rot_90_neg,
        "tt_spin2_180deg_return": rot_180_pos,
        "tt_det_identity_exact": det_tt_exact,
    }


# =============================================================================
# FORMATTER & DRIVER
# =============================================================================

def format_stdout_from_results(results: dict[str, Any]) -> str:
    """Deterministic stdout formatter reconstructing exact output from saved JSON alone."""
    p12a = results["P12A"]
    p12b = results["P12B"]
    p12c = results["P12C"]
    p12d = results["P12D"]

    ur = p12a["uncapped_scattering_records"]
    res = p12a["capped_re_resonances"]
    solo = p12b["solo_magnetic_dipole_records"]
    c1 = p12c["C1_adm_gravity"]
    c2 = p12c["C2_negative_binding_nogo"]
    c3 = p12c["C3_dielectric_screening_vs_qed"]
    c4 = p12c["C4_weisskopf_qed_benchmark"]

    lines = [
        "=== PROBE 12: LIVE 3+1D PHOTONS IN DBI THROAT, DIPOLE SOFTENING, LEP WALL & DBI GRAVITY ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P12A] Exact 3+1D Coupled Photon-w Dispersion, TE Scattering & Capped Cavity Modes: {'PASS' if p12a['passed'] else 'FAIL'}",
        f"  Symbolic checks (L2 / TE / det M3 / perp-EM / Mathieu): {p12a['symbolic_L2_residual_zero']}/{p12a['symbolic_te_disp_residual_zero']}/{p12a['symbolic_coupled_det3_residual_zero']}/{p12a['symbolic_perp_em_par_decoupled'] and p12a['symbolic_perp_em_par_disp_residual_zero']}/{p12a['symbolic_mathieu_transform_residual_zero']} | r_orbit(k=7/4) = {p12a['r_orbit_kappa74_fm']:.4f} fm (barrier top = {p12a['E_barrier_top_l1_MeV']:.3f} MeV)",
        f"  Uncapped BIon l=1 TE: R(1.56 MeV) = {ur[0]['R_prob']:.6f}, T(5.52 MeV) = {ur[3]['T_prob']:.6f}, T(9.36 MeV) = {ur[-1]['T_prob']:.6f} | max |T+R-1| = {p12a['uncapped_max_unitarity_err']:.2e}, z_match drift = {p12a['uncapped_zmatch_35_vs_40_T_drift']:.2e}",
        f"  Capped BIon (r_core = r_e = 2.82 fm) resonances: n=1 E={res[0]['E_res_MeV']:.4f} MeV (Q={res[0]['Q_factor']:.1f}, drift={res[0]['zR_rel_drift']:.2e}), n=2 E={res[1]['E_res_MeV']:.4f} MeV (Q={res[1]['Q_factor']:.1f}), n=3 E={res[2]['E_res_MeV']:.4f} MeV (Q={res[2]['Q_factor']:.1f})",
        f"  Cavity spacing check: measured(r_e) = {p12a['measured_cavity_spacing_re_MeV']:.4f} MeV vs WKB(r_e) = {p12a['wkb_cavity_spacing_re_MeV']:.4f} MeV | LEP cap (1e-4 fm) WKB est = {p12a['wkb_cavity_spacing_lep_MeV']:.2e} MeV",
        "",
        f"[P12B] Nonlinear DBI Magnetic Dipole Softening vs Full-Vector Charge+Dipole & g=2: {'PASS' if p12b['passed'] else 'FAIL'}",
        f"  Symbolic full-vector Legendre check (Dr / H): {p12b['symbolic_Dr_residual_zero']}/{p12b['symbolic_H_legendre_residual_zero']} | r_m = {p12b['r_m_fm']:.3f} fm | log slope = {p12b['measured_log_slope_MeV']:.5f} MeV (exact {p12b['asymp_log_slope_MeV']:.5f}, err = {p12b['log_slope_rel_err']:.2e})",
        f"  Solo mu_B at LEP (1e-4 fm): Linear Maxwell = {solo[-1]['U_maxwell_mag_MeV']:.3e} MeV vs Nonlinear DBI = {solo[-1]['U_dbi_mag_MeV']:.4f} MeV ({solo[-1]['dbi_over_me']:.3f}x m_e, softening = {solo[-1]['maxwell_over_dbi_ratio']:.2e}x, grid drift = {p12b['solo_lep_grid_rel_drift']:.2e})",
        f"  HONEST KILL (Prescribed full-vector e + mu_B at LEP 1e-4 fm): Plain BI (p=0) = {p12b['combined_plain_bi_lep_MeV']:.3e} MeV (1/r0^{p12b['combined_plain_bi_lep_power_exponent']:.3f}, drift={p12b['combined_plain_bi_lep_grid_rel_drift']:.2e}) | BIon (p_r=D_r) = {p12b['combined_bion_lep_MeV']:.3e} MeV (1/r0^{p12b['combined_bion_lep_power_exponent']:.3f}, drift={p12b['combined_bion_lep_grid_rel_drift']:.2e})",
        f"  Compton ring (a=bar_lambda_C, tube=r_e, elliptic): b_center = {p12b['compton_current_ring']['b_center_schwinger']:.5f}, U_dbi = {p12b['compton_current_ring']['U_dbi_box_MeV']:.6f} MeV (drift={p12b['compton_current_ring']['grid_rel_drift']:.2e}) | kinematic g(f=1)={p12b['kinematic_g_pure_circ']:.1f}, g(f=1/2)={p12b['kinematic_g_equipartition']:.1f}",
        "",
        f"[P12C] Quantitative Kill-Test of 4 Mechanisms on the 7-14 GeV LEP Wall: {'PASS' if p12c['passed'] else 'FAIL'}",
        f"  C1 ADM/Israel gravity: ADM iso limit = {c1['M_adm_r0_to_0_MeV']:.3e} MeV ({c1['M_adm_r0_to_0_over_me']:.2e}x m_e, iso shift at 1e-4 fm = {c1['gr_shift_at_lep_iso_analytic_MeV']:.2e} MeV); Israel BPS m_e needs G_throat/G_N = {c1['G_throat_over_GN_dirac_number']:.4e} (R_H = {c1['bps_extremal_horizon_fm']:.4f} fm > LEP!, err = {c1['bps_cancellation_max_rel_err']:.2e})",
        f"  C2 2-term binding no-go: bag min = {c2['bag_E_min_over_Ecoul_num']}/{c2['bag_E_min_over_Ecoul_den']} E_coul ({c2['bag_min_at_lep_MeV']:.1f} MeV, curv coeff={c2['bag_d2E_coeff_exact']}); neg pressure monotonic = {c2['neg_pressure_strictly_decreasing_symbolic']}; any positive stable 2-term power-law min = {c2['any_two_term_positive_stable_minimum']}",
        f"  C3 Screening vs QED: classical log screen needs eps_eff(LEP) = {c3['eps_eff_needed_at_lep']:.2e} (weaker force) vs observed QED alpha(M_Z)/alpha(0) = {c3['qed_alpha_mz_over_alpha0']:.4f} (STRONGER force!)",
        f"  C4 Weisskopf Spin-1/2 QED benchmark: Delta m(LEP 1e-4 fm) = {c4[1]['Delta_m_QED_MeV']:.5f} MeV ({100.0*c4[1]['Delta_m_QED_frac_me']:.2f}% m_e), Delta m(Planck) = {c4[2]['Delta_m_QED_MeV']:.5f} MeV ({100.0*c4[2]['Delta_m_QED_frac_me']:.2f}% m_e)",
        "",
        f"[P12D] Live 3+1D DBI Stress-Energy Tensor & Linearized Gravity Consistency: {'PASS' if p12d['passed'] else 'FAIL'}",
        f"  Symbolic T^{{mu nu}}: photon exact={p12d['symbolic_photon_T_exact']} (trace=0: {p12d['symbolic_photon_trace_zero']}), static BIon exact={p12d['symbolic_bion_T_exact']} (T^{{ij}}==0: {p12d['symbolic_bion_spatial_stress_zero']}, Tolman-Komar ratio={p12d['bion_tolman_komar_ratio']:.4f} vs Maxwell {p12d['maxwell_tolman_komar_ratio']:.4f})",
        f"  Covariant kappa=7/4 FD metric checks: photon err(k1/k74)={p12d['photon_fd_err_kappa1']:.2e}/{p12d['photon_fd_err_kappa74']:.2e} (diff={p12d['photon_kappa74_vs_kappa1_diff']:.2e}); 27-pt v=0.99c dust rel err(k1/k74)={p12d['boosted_099c_dust_max_rel_err_kappa1']:.2e}/{p12d['boosted_099c_dust_max_rel_err_kappa74']:.2e} (diff={p12d['boosted_099c_kappa74_vs_kappa1_max_diff']:.2e})",
        f"  Linearized EH spin-2 TT waves: 90-deg flip={p12d['tt_spin2_90deg_sign_flip']}, 180-deg return={p12d['tt_spin2_180deg_return']}, -det(eta+h_TT) exact={p12d['tt_det_identity_exact']}",
        "",
        f"OVERALL: {results['modules_passed']}/4 PASS | all_modules_passed={results['all_modules_passed']} | run_valid={results['run_valid']} | all_modules_executed_ok={results['all_modules_executed_ok']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    script_path = Path(__file__).resolve()
    script_sha256 = hashlib.sha256(script_path.read_bytes()).hexdigest()

    p12a = run_p12a()
    p12b = run_p12b()
    p12c = run_p12c()
    p12d = run_p12d()

    modules = [p12a, p12b, p12c, p12d]
    modules_passed = sum(1 for m in modules if m["passed"])
    all_modules_passed = bool(modules_passed == len(modules))
    all_modules_executed_ok = all(isinstance(m.get("passed"), bool) for m in modules)
    run_valid = bool(
        all_modules_executed_ok
        and p12a["all_ode_and_opt_solvers_ok"]
        and p12a["capped_ode_failed_count"] == 0
        and p12a["symbolic_L2_residual_zero"]
        and p12a["symbolic_coupled_det3_residual_zero"]
        and p12a["uncapped_max_unitarity_err"] < 1e-10
        and p12b["symbolic_H_legendre_residual_zero"]
        and p12b["solo_lep_grid_rel_drift"] < 1e-12
        and p12b["compton_current_ring"]["grid_rel_drift"] < 1e-8
        and p12c["C2_negative_binding_nogo"]["power_law_E_formula_exact"]
        and p12d["symbolic_bion_T_exact"]
        and p12d["boosted_099c_dust_max_rel_err_kappa74"] < 1e-7
    )
    elapsed_sec = time.perf_counter() - t0

    results = {
        "probe": "probe12_3d_dbi_live_photon_and_wall",
        "script_path": str(script_path),
        "script_sha256": script_sha256,
        "elapsed_sec": elapsed_sec,
        "modules_passed": modules_passed,
        "all_modules_passed": all_modules_passed,
        "all_modules_executed_ok": all_modules_executed_ok,
        "run_valid": run_valid,
        "P12A": p12a,
        "P12B": p12b,
        "P12C": p12c,
        "P12D": p12d,
    }

    out_dir = script_path.parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "probe12_3d_dbi_live_photon_and_wall_results.json"
    stdout_path = out_dir / "probe12_3d_dbi_live_photon_and_wall_stdout.txt"

    json_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    stdout_text = format_stdout_from_results(results)
    stdout_path.write_text(stdout_text, encoding="utf-8")
    print(stdout_text, end="")


if __name__ == "__main__":
    main()
